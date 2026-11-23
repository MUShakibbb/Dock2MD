"""Part of the dock2md CLI -- see cli/__init__.py."""

from __future__ import annotations

import argparse
import logging
import sys
from pathlib import Path
from typing import Callable, Optional

from ..chembl_client import ChemblClient
from ..chembl_config import ChemblConfigError, load_chembl_config
from ..chembl_curation import curate_activities, validate_target_identity, write_metadata_csv
from ..chembl_provenance import capture_chembl_retrieval_provenance
from ..chemistry import LigandComparator
from ..complex_preparation import prepare_complex
from ..constants import DEFAULT_VALIDATION_OUTPUT_DIR
from ..dependency_tracking import format_used_dependencies_summary, reset_dependency_tracking
from ..engine import BuildEngine
from ..exceptions import Dock2MDError
from ..fingerprint_engine import FingerprintEngine
from ..interactions_engine import InteractionsEngine
from ..ligand_preparer import write_batch_sdf
from ..md_project_init import (
    DEFAULT_MD_TEMPLATE,
    MD_TEMPLATE_NAMES,
    MDProjectInitConfig,
    MDProjectInitializer,
)
from ..parser import ComplexLigandParser
from ..receptor_ligand_extraction import (
    extract_and_clean_receptor,
    identify_receptor_bound_ligand,
)
from ..redocking_validation import RedockingValidator, ValidationConfig
from ..docking_runner import DockingBox
from ..reference_box import DEFAULT_AUTOBOX_PADDING, _box_from_coordinates
from ..project_init import (
    DEFAULT_TEMPLATE,
    ProjectInitConfig,
    ProjectInitializer,
    TEMPLATE_NAMES,
)
from ..ranking import (
    STRATEGY_LEXICOGRAPHIC,
    STRATEGY_RANK_SUM,
    STRATEGY_SINGLE,
    STRATEGY_WEIGHTED_RANK_SUM,
)
from ..rank_engine import RankConfig, RankEngine, RankError, load_rank_config
from ..run_engine import RunEngine
from ..screen_engine import ScreenEngine

# F-Y4: RunConfig.embedding_seed's default (utils.py), pinned by tests/unit/test_dd365_embedding_seed_yaml.py.
_DEFAULT_EMBEDDING_SEED = 42

_VALID_RANKING_STRATEGIES = frozenset({
    STRATEGY_SINGLE, STRATEGY_LEXICOGRAPHIC, STRATEGY_RANK_SUM, STRATEGY_WEIGHTED_RANK_SUM,
})
from ..validation import RESUME_MODES
from ..utils import (
    BuildConfig,
    AutoDiscovery,
    EXECUTION_ENGINES,
    FingerprintConfig,
    GNINA_SCORE_CHOICES,
    InteractionsConfig,
    POSE_SOURCE_ENGINES,
    RunConfig,
    ScreenConfig,
    SUPPORTED_ENGINES,
    resolve_feature_policy,
    resolve_feature_requirement,
)


class _SharedArgsMixin:
    def _add_feature_policy_arguments(self, parser) -> None:
        """
        Shared by `fingerprint` and `screen` -- identical flags, so both
        commands resolve equivalent filter definitions identically (one
        shared `FeaturePolicy` abstraction, not two parallel ones).

        Analysis-question-dependent, not a scientific-superiority claim:
        restricting the fingerprint feature universe answers a different
        question than the full, default fingerprint -- neither is
        universally "better" or more biologically relevant; the right
        choice depends on what the analysis is asking.
        """
        parser.add_argument(
            "--interaction-types", nargs="+", action="extend", default=None,
            metavar="TYPE",
            help="Restrict the fingerprint feature universe to only these "
                 "interaction types (e.g. hydrogen_bond pi_stacking). "
                 "Mutually exclusive with --exclude-interaction-types. "
                 "Repeatable and/or space-separated in one invocation; "
                 "case-insensitive; duplicates silently deduplicated. "
                 "Default: unrestricted (all known interaction types).",
        )
        parser.add_argument(
            "--exclude-interaction-types", nargs="+", action="extend", default=None,
            metavar="TYPE",
            help="Exclude these interaction types from the fingerprint "
                 "feature universe; every other known type remains "
                 "allowed. Mutually exclusive with --interaction-types.",
        )
        parser.add_argument(
            "--residues", nargs="+", action="extend", default=None,
            metavar="CHAIN:RESNAME_RESNUM",
            help="Restrict the fingerprint feature universe to only these "
                 "residues (e.g. A:PHE295 A:TRP286). Mutually exclusive "
                 "with --exclude-residues. Case-insensitive; a residue "
                 "name is required (e.g. 'A:PHE295', not the ambiguous "
                 "'A:295'). Default: unrestricted.",
        )
        parser.add_argument(
            "--exclude-residues", nargs="+", action="extend", default=None,
            metavar="CHAIN:RESNAME_RESNUM",
            help="Exclude these residues from the fingerprint feature "
                 "universe; every other residue remains allowed. "
                 "Mutually exclusive with --residues.",
        )

    def _add_requirement_arguments(self, parser) -> None:
        """
        Shared by `fingerprint` and `screen` -- identical flags, mirroring
        `_add_feature_policy_arguments`. A required feature is a
        screening-qualification concept, not a fingerprint-construction
        one -- it never changes which features exist in a fingerprint
        (that's FeaturePolicy's job, see above); it only judges whether
        an already-built query fingerprint retains specific, named
        features. `required_feature_pass` is a syntactic/geometric
        judgment about interaction retention, never a claim about
        biological activity, "hit" status, or pharmacological relevance.
        """
        parser.add_argument(
            "--require-features", nargs="+", action="extend", default=None,
            metavar="FEATURE",
            help="Exact canonical feature(s) (e.g. A:PHE295:hydrogen_bond) "
                 "a query fingerprint must retain to satisfy the "
                 "requirement, evaluated independently per (identifier, "
                 "pose) -- has no effect unless --screening/"
                 "--retention-detail is also requested. Repeatable and/or "
                 "space-separated in one invocation; duplicates silently "
                 "deduplicated. Each feature must be representable inside "
                 "the active --interaction-types/--residues policy, or "
                 "configuration is rejected before any output is written. "
                 "Default: no requirement configured.",
        )
        parser.add_argument(
            "--require-mode", choices=["all", "any"], default="all",
            help="'all' (default): every listed feature must be present. "
                 "'any': at least one listed feature must be present. "
                 "Has no effect unless --require-features is also given.",
        )

    # ------------------------------------------------------

    #
    # DD-142: THE table mapping parsed CLI arguments to workflow-config
    # override keys. Both `dock --config` and `run --config` drive from
    # this one list; neither maintains its own any more.
    #
    # Two hand-maintained copies had already diverged: `run` forwarded
    # DD-130's allow_salts/optimize_existing_3d/include_hetatm/validate/
    # embedding_seed and `dock` did not, so `dock --config wf.yaml
    # --include-hetatm` accepted the flag and silently discarded it.
    # DD-141 then added smiles_column/id_column/sheet to the parser
    # without either command forwarding them. Three occurrences of one
    # defect is a missing owner, not three mistakes.
    #
    # Each entry is (argparse attribute, override key, rule):
    #   "scalar"    -- forward when not None (an unset scalar is None)
    #   "flag"      -- forward ONLY when true. An omitted store_true is
    #                  False, and forwarding that False would override a
    #                  YAML `true` (DD-054D's rule, now applied once
    #                  rather than restated at each site).
    #   "inverted"  -- forward `False` when the flag is set; --no-validate
    #                  is the only flag whose name negates its key.
    #
    _WORKFLOW_OVERRIDE_TABLE = (
        ("receptor", "receptor", "scalar"),
        ("ligands", "ligands", "scalar"),
        # DD-142: found by the single-owner property test, not by
        # inspection -- a FOURTH instance of the same defect. Under
        # `--config`, --ligand-reference reached RunConfig on the
        # flags-only paths and was silently dropped on the workflow path.
        ("ligand_reference", "ligand_reference", "scalar"),
        ("score_threshold", "score_threshold", "scalar"),
        ("engine", "engine", "scalar"),
        ("gnina_score", "gnina_score", "scalar"),
        # Box definition (exclusivity owned by validation.py, DD-132).
        ("box_padding", "box_padding", "scalar"),
        ("autobox_ligand", "autobox_ligand", "scalar"),
        ("autobox_receptor_ligand", "autobox_receptor_ligand", "scalar"),
        ("autobox_residues", "autobox_residues", "scalar"),
        ("autobox_receptor", "autobox_receptor", "flag"),
        # Ligand input + preparation (DD-141).
        ("smiles_column", "smiles_column", "scalar"),
        ("id_column", "id_column", "scalar"),
        ("sheet", "sheet", "scalar"),
        ("n_conformers", "n_conformers", "scalar"),
        ("embedding_seed", "embedding_seed", "scalar"),
        ("allow_salts", "allow_salts", "flag"),
        ("optimize_existing_3d", "optimize_existing_3d", "flag"),
        ("undefined_stereo", "undefined_stereo", "scalar"),
        # Complex reconstruction (DD-141).
        ("include_hetatm", "include_hetatm", "flag"),
        ("no_validate", "validate", "inverted"),
        # Execution + analysis.
        ("workers", "workers", "scalar"),
        ("poses_per_compound", "poses_per_compound", "scalar"),
        ("prepare_batch_size", "prepare_batch_size", "scalar"),
        ("resume", "resume", "scalar"),
        ("keep_complexes", "keep_complexes", "scalar"),
        ("keep_raw_docking_output", "keep_raw_docking_output", "scalar"),
        ("keep_prepared_inputs", "keep_prepared_inputs", "scalar"),
        ("keep_ligand_structures", "keep_ligand_structures", "scalar"),
    )

    def _collect_workflow_overrides(self, args) -> dict:
        """
        DD-142: build `cli_overrides` from a parsed namespace, once.

        Reads attributes defensively (`getattr(..., None)`) because the
        table is shared by commands whose parsers do not define every
        flag -- an absent attribute is simply "this command has no such
        flag", never an error.

        `box_center`/`box_size` are handled separately below: they are
        lists from argparse and must reach the parser as tuples.
        """

        overrides: dict = {}
        for attr, key, rule in self._WORKFLOW_OVERRIDE_TABLE:
            value = getattr(args, attr, None)
            if rule == "scalar":
                if value is not None:
                    overrides[key] = value
            elif rule == "flag":
                if value:
                    overrides[key] = True
            elif rule == "inverted":
                if value:
                    overrides[key] = False
        if getattr(args, "box_center", None) is not None:
            overrides["box_center"] = tuple(args.box_center)
        if getattr(args, "box_size", None) is not None:
            overrides["box_size"] = tuple(args.box_size)
        return overrides

    def _add_docking_target_args(self, parser):
        """Docking-TARGET args shared by `run` and `dock`: receptor,
        ligand library (+ table column/sheet/reference resolution), and
        the docking box (explicit / autobox-ligand / autobox-receptor).
        Single source of truth -- both the fused pipeline and the
        standalone docking capability define these identically."""
        parser.add_argument("-r", "--receptor", required=False, type=Path,
                            help="Receptor PDB/PDBQT (required unless --config supplies it).")
        parser.add_argument(
            "--ligands", required=False,
            help="Ligand-library source: a CSV/TSV/XLSX table, a .smi/"
                 ".smiles file, a direct SDF/MOL2 file, an annotated "
                 "ligand PDBQT (REMARK SMILES only -- see DD-043), a "
                 "FOLDER of per-molecule ligand files loaded as one "
                 "combined library (DD-091), or a single literal SMILES "
                 "string (used directly if the given value is not an "
                 "existing path).",
        )
        parser.add_argument(
            "--smiles-column", default=None,
            help="Explicit SMILES column name for a CSV/TSV/XLSX table. "
                 "Auto-detected only from the safe allowlist "
                 "{smiles, canonical_smiles, isomeric_smiles} "
                 "(case-insensitive, exact match) -- ambiguous or absent "
                 "auto-detection is a hard error, never a guess (DD-044).",
        )
        parser.add_argument(
            "--id-column", default=None,
            help="Explicit identifier column name for a CSV/TSV/XLSX "
                 "table. Auto-detected only from the safe allowlist "
                 "{id, cid, compound_id}. A table with no identifiable ID "
                 "column falls back to a synthetic row_<n> identity "
                 "(DD-044) -- never a guessed column.",
        )
        parser.add_argument(
            "--sheet", default=None,
            help="Explicit sheet name for a multi-sheet XLSX table. "
                 "Required if the workbook has more than one sheet.",
        )
        parser.add_argument(
            "--ligand-reference", type=Path, default=None,
            help="Companion SDF/MOL2 chemistry source for an UNANNOTATED "
                 "ligand PDBQT --ligands input (DD-043) -- the PDBQT "
                 "supplies real, docking-ready geometry/atom-types; this "
                 "file supplies trusted chemistry (bond order/aromaticity/"
                 "stereochemistry), reconciled via the same AtomMapper/"
                 "CoordinateTransfer machinery reconstruction already uses. "
                 "Ignored for every --ligands input other than a single "
                 "unannotated PDBQT. An already-REMARK-SMILES-annotated "
                 "PDBQT needs no reference at all; an unannotated PDBQT "
                 "with no reference is rejected outright, unchanged.",
        )
        parser.add_argument(
            "--box-center", type=float, nargs=3, default=None, metavar=("X", "Y", "Z"),
            help="Docking-box center (Angstrom). One box mode is REQUIRED: this, "
                 "--autobox-ligand, --autobox-receptor or --autobox-residues; "
                 "a run with none is refused (DD-464), there is no default "
                 "box. Mutually exclusive with the autobox modes.",
        )
        parser.add_argument(
            "--box-size", type=float, nargs=3, default=None, metavar=("X", "Y", "Z"),
            help="Docking-box size (Angstrom). Default: 20x20x20. Ignored "
                 "when --autobox-ligand/--autobox-receptor is given (a real "
                 "autobox always derives its own size). With --config, an "
                 "explicitly-given value overrides docking.box.size in the "
                 "YAML (DD-051 §2); omitted, the YAML/default value is used "
                 "unchanged.",
        )
        parser.add_argument(
            "--autobox-ligand", type=Path, default=None,
            help="Compute the docking box directly from a real reference "
                 "ligand's own 3D coordinates (SDF/MOL2/PDB/PDBQT, "
                 "including an unannotated PDBQT -- coordinates only, no "
                 "chemistry needed) instead of an explicit --box-center "
                 "(DD-048). Center = per-axis coordinate-extrema midpoint "
                 "(never the centroid); size = per-axis extent + "
                 "2*--box-padding. All atoms, including hydrogens, are "
                 "used -- confirmed to numerically match real Smina "
                 "--autobox_ligand and Meeko --box_enveloping output. "
                 "Rejected outright: multi-record references, salts/"
                 "disconnected structures, missing/non-finite coordinates, "
                 "and SMILES/2D-only references (a conformer is never "
                 "freshly embedded to invent binding-site coordinates). "
                 "Mutually exclusive with --box-center/--autobox-receptor.",
        )
        parser.add_argument(
            "--box-padding", type=float, default=None,
            help="Padding (Angstrom) added to each side of every axis "
                 "when --autobox-ligand or --autobox-receptor is given. "
                 "Default: 4.0 (matches Smina's own real --autobox_add "
                 "default). Ignored otherwise. With --config, an "
                 "explicitly-given value overrides docking.box.padding in "
                 "the YAML (DD-051 §2); omitted, the YAML/default value is "
                 "used unchanged.",
        )
        parser.add_argument(
            "--autobox-receptor", action="store_true", default=False,
            help="Compute the docking box from the RECEPTOR's own "
                 "co-crystallized ligand instead of a separate reference "
                 "file (DD-054D): automatically identifies the receptor's "
                 "bound small-molecule ligand, removes ONLY that ligand "
                 "into a cleaned receptor (protein/waters/ions/other "
                 "cofactors all preserved, original file never modified), "
                 "and uses the same autobox algorithm --autobox-ligand "
                 "uses. Requires exactly one unambiguous, non-covalent "
                 "ligand candidate to remain after excluding water, "
                 "PLIP's own curated crystallization-artifact/metal-ion "
                 "lists, and anything covalently connected to the protein "
                 "(modified residues, glycans, covalent inhibitors, "
                 "coordinated cofactors -- none of these are automatically "
                 "selected). Multiple candidates fail with a clear error "
                 "listing every candidate -- see --autobox-receptor-ligand "
                 "to disambiguate. Mutually exclusive with --box-center/"
                 "--autobox-ligand. The cleaned receptor is always written "
                 "to receptor_autobox_cleaned.pdb next to the interactions "
                 "CSV, regardless of --keep-* retention flags.",
        )
        parser.add_argument(
            "--autobox-receptor-ligand", type=str, default=None,
            help="Disambiguate which receptor-embedded ligand to use with "
                 "--autobox-receptor, when more than one candidate is "
                 "found. Two forms: a bare residue name (e.g. 'E20'), "
                 "matched against candidates that already survived "
                 "automatic exclusion -- errors if that's zero or more "
                 "than one; or the fully-qualified "
                 "'CHAIN:RESNAME:RESNUM' (e.g. 'A:E20:604', or chainless "
                 "'RESNAME:RESNUM' if unambiguous), which overrides "
                 "exclusion entirely and is matched against every HETATM "
                 "residue. Deliberately NOT the flexible_docking/"
                 "eligibility/key_contacts 'CHAIN:RESNAMENUM' grammar -- "
                 "that format is genuinely ambiguous for ligand HETIDs "
                 "ending in a digit (e.g. 'E20604' could be 'E20'+604 or "
                 "'E2060'+4). Refused without --autobox-receptor (DD-408); "
                 "with --config, name the ligand in the YAML's "
                 "docking.box.autobox_receptor.ligand instead.",
        )
        parser.add_argument(
            "--autobox-residues", type=str, nargs="+", default=None,
            metavar="CHAIN:RESIDUE",
            help="DD-128: derive the search box from named binding-site "
                 "residues -- the fourth box mode, alongside --box-center, "
                 "--autobox-ligand and --autobox-receptor, and mutually "
                 "exclusive with all of them (and with a YAML docking.box). "
                 "Tokens are chain-qualified ('A:41' or 'A:HIS41') or a "
                 "chainless name found in exactly one chain ('HIS41', "
                 "DD-128A); a bare number is rejected because it exists in "
                 "every chain, and a residue absent from the receptor is "
                 "refused. The box encloses the residues' coordinate extrema "
                 "plus --box-padding, never a centroid.",
        )

    def _cli_embedding_seed(self, args) -> int:
        """F-Y4: the ETKDGv3 seed for the no-`--config` path of `dock`/`run`.
        `--embedding-seed` defaults to None so that, under `--config`, an
        unset flag cannot override the YAML's own `embedding_seed`; the
        flags-only path, which has no YAML, applies RunConfig's default."""
        if args.embedding_seed is None:
            return _DEFAULT_EMBEDDING_SEED
        return args.embedding_seed

    def _cli_autobox_residues(self, args):
        """F-5: resolve `--autobox-residues` for the no-`--config` path
        of `dock`/`run` (DD-128A, same as the YAML key). Returns None when
        the flag is absent; a bad selector is a parser error, before any
        docking starts, never a silent fall-back to the default box."""
        if args.autobox_residues is None:
            return None
        from ..workflow_config import WorkflowConfigError, resolve_cli_autobox_residues

        try:
            return resolve_cli_autobox_residues(args.receptor, args.autobox_residues)
        except WorkflowConfigError as exc:
            self.parser.error(str(exc))

    def _cli_autobox_receptor_ligand(self, args):
        """DD-408 (F-32): `--autobox-receptor-ligand` for the no-`--config`
        path of `dock`/`run`. A lone selector (no `--autobox-receptor`) is
        a parser error naming both flags, the same refusal the `--config`
        loader gives -- not the bare ValueError and traceback that
        RunConfig.__post_init__ used to be the first to raise."""
        from ..workflow_config import (
            WorkflowConfigError,
            check_receptor_ligand_selector,
            refuse_lone_receptor_ligand,
        )

        selector = args.autobox_receptor_ligand
        try:
            refuse_lone_receptor_ligand(selector, bool(args.autobox_receptor))
            # DD-410: the grammar and emptiness check the `--config` loader applies
            # (DD-295) runs here too, so a malformed selector is a parser error and
            # not an engine failure after the receptor was read.
            if selector is not None:
                check_receptor_ligand_selector("--autobox-receptor-ligand", selector)
        except WorkflowConfigError as exc:
            self.parser.error(str(exc))
        return selector

    def _cli_execution_kwargs(self, args, *, dock_only: bool) -> dict:
        """F-6: `--workers`/`--poses-per-compound` for the no-`--config`
        path of `dock`/`run`, which builds RunConfig directly. Same rules
        as the loader (validation.py owns them), errors named by flag.
        Omitted flags are left out so RunConfig's defaults apply."""
        from ..validation import refuse_dock_poses_per_compound, require_positive_int

        kwargs = {}
        try:
            if args.workers is not None:
                kwargs["workers"] = require_positive_int(
                    "--workers", args.workers, allow_none=False)
            if args.poses_per_compound is not None:
                kwargs["poses_per_compound"] = require_positive_int(
                    "--poses-per-compound", args.poses_per_compound, allow_none=False)
                if dock_only:
                    refuse_dock_poses_per_compound(args.poses_per_compound)
        except ValueError as exc:
            self.parser.error(str(exc))
        return kwargs

    def _add_docking_engine_args(self, parser):
        """Docking-ENGINE args shared by `run` and `dock`: engine choice,
        gnina score term, conformer generation, and reconstruction-input
        hygiene flags. Single source of truth for both commands."""
        parser.add_argument(
            "--engine", choices=EXECUTION_ENGINES, default=None,
            help="Docking engine to RUN (not merely read output from). "
                 "One of vina/autodock4/smina/gnina/rdock. Default: vina. "
                 "'gnina' has been run end to end with real GNINA binaries "
                 "(v1.1 on CPU, v1.3.3 CUDA on a GPU; see "
                 "docs/EVIDENCE_LEDGER.md EV-RUN-009 and DD-195). "
                 "With --config, an explicitly-given value overrides "
                 "docking.engine in the YAML (DD-051 §2); omitted, the "
                 "YAML/default value is used unchanged.",
        )
        #
        # DD-126: hidden (help=SUPPRESS) on purpose. Ligand-preparation
        # batching is an internal scheduling optimization whose outputs
        # are byte-identical at every value, so a user has nothing to
        # decide and is not asked to. This exists for benchmarking,
        # for bisecting a suspected regression, and for reproducing a
        # historical run: `--prepare-batch-size 1` is COMPATIBILITY
        # MODE, restoring exact pre-DD-126 one-process-per-ligand
        # behaviour. There is deliberately no YAML counterpart.
        #
        parser.add_argument(
            "--prepare-batch-size", type=int, default=None, metavar="N",
            help=argparse.SUPPRESS,
        )
        parser.add_argument(
            "--workers", type=int, default=None,
            help="DD-058D: number of parallel worker processes "
                 "(`execution.workers`). 1 = fully sequential. Worker count "
                 "never affects scientific results (DD-058C).",
        )
        parser.add_argument(
            "--poses-per-compound", type=int, default=None,
            help="DD-134: how many of each compound's docked poses are "
                 "reconstructed and analyzed "
                 "(`interactions.poses_per_compound`). 1 (default) analyzes "
                 "the representative pose only. Larger values add pose-level "
                 "output -- interactions.csv rows and retained complexes -- "
                 "and never change what one row of final_ranking.csv means. "
                 "`dock` refuses values above 1 (it analyzes no pose).",
        )
        parser.add_argument(
            "--gnina-score", choices=GNINA_SCORE_CHOICES, default=None,
            help="Only used with --engine gnina (identical semantics to "
                 "`interactions --gnina-score`). Default: cnnscore. With "
                 "--config, an explicitly-given value overrides "
                 "docking.gnina_score in the YAML (DD-051 §2); omitted, "
                 "the YAML/default value is used unchanged.",
        )
        parser.add_argument(
            "--n-conformers", type=int, default=None,
            help="ETKDGv3 conformer count for SMILES/no-3D ligand input "
                 "(DD-041). Ignored for input that already carries valid "
                 "3D coordinates (preserved by default, DD-039). Default: "
                 "15. With --config, an explicitly-given value overrides "
                 "ligand_preparation.n_conformers in the YAML "
                 "(DD-051 §2).",
        )
        parser.add_argument(
            "--embedding-seed", type=int, default=None,
            help="Random seed for ETKDGv3 embedding -- deterministic by default "
                 "(42). With --config, an explicitly-given value overrides the "
                 "YAML's ligand_preparation.embedding_seed; left unset, the "
                 "YAML value (or 42) is used.",
        )
        parser.add_argument(
            "--optimize-existing-3d", action="store_true",
            help="Opt-in: re-optimize (MMFF94/UFF) a ligand's ALREADY-"
                 "valid input 3D conformer in place, instead of preserving "
                 "it as-is (DD-039's default). A real benchmark found this "
                 "moves heavy atoms ~0.4 A even when nothing was wrong "
                 "with the input -- off by default for a reason.",
        )
        parser.add_argument(
            "--allow-salts", action="store_true",
            help="Opt-in: accept a multi-fragment (salt) SMILES/structure "
                 "and keep only its largest fragment. Default: rejected "
                 "outright (DD-045) -- no silent auto-desalting.",
        )
        parser.add_argument(
            "--undefined-stereo", choices=("warn", "refuse"), default=None,
            help="How to handle 2-D/SMILES inputs that leave tetrahedral "
                 "stereocentres or E/Z double bonds unspecified before 3-D "
                 "embedding (DD-480/DD-500). 'warn' (default): embed one "
                 "isomer arbitrarily and log a warning. 'refuse': reject "
                 "unspecified-stereo inputs instead of inventing an isomer.",
        )
        parser.add_argument(
            "--include-hetatm", action="store_true",
            help="Retain HETATM records (crystallographic waters, metal "
                 "ions, cofactors) instead of discarding them during "
                 "parsing (the default). Required for PLIP to detect "
                 "water_bridge or metal_complex interactions -- both are "
                 "structurally impossible when this is unset, since PLIP "
                 "is never given the water/metal atoms to analyze.",
        )
        parser.add_argument(
            "--no-validate", action="store_true",
            help="Skip complex validation after reconstruction. NOT "
                 "recommended for normal use.",
        )

    def _add_execution_arguments(self, parser, *, config_flag: str) -> None:
        """
        DD-143's three dispatch flags, DD-144: shared by `run` and `md
        run` rather than written out twice.

        The duplication this avoids is not hypothetical -- DD-142
        exists because two commands each maintained their own copy of
        an override list and the copies diverged, so one command
        silently discarded flags the other honoured. Help text is the
        same kind of thing: two copies drift, and the one nobody reads
        is the one that goes stale.

        `config_flag` is the only real difference between the two
        commands here: `run` names its workflow file with `--config`,
        `md run` takes it as a positional argument.
        """
        #
        # Every run goes through DispatchEngine; these three flags only
        # change WHICH backend it uses and whether it waits. Omitting
        # all three selects the attached local backend, which calls the
        # engine in this process -- the pre-DD-143 behaviour, unchanged.
        #
        parser.add_argument(
            "--execution", type=Path, default=None, metavar="PROFILE.yaml",
            help="Execution profile (DD-143): WHERE and HOW to run -- "
                 "backend, scheduler, connection, transfer, resources. "
                 "Contains no scientific parameters; the workflow YAML is "
                 "unchanged and unaware of it. Requires a workflow file "
                 f"({config_flag}), since a dispatch stages that file's own "
                 "directory and runs the ordinary command inside it. Omit "
                 "for local execution.",
        )
        parser.add_argument(
            "--execution-dry-run", action="store_true",
            help="Print the resolved execution plan -- workspace, upload/"
                 "download filters, the exact command, and the generated job "
                 "script -- then exit without connecting to anything or "
                 "running the workflow. The way to debug a cluster profile "
                 "without spending a queue slot.",
        )
        parser.add_argument(
            "--detach", action="store_true",
            help="Submit the run and exit instead of waiting for it, "
                 "printing the job id and workspace. Requires --execution. "
                 "Results are NOT retrieved automatically; fetch them once "
                 "the job finishes.",
        )

