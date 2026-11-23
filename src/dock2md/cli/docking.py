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
    describe_ranking_recipe,
    STRATEGY_LEXICOGRAPHIC,
    STRATEGY_RANK_SUM,
    STRATEGY_SINGLE,
    STRATEGY_WEIGHTED_RANK_SUM,
)
from ..rank_engine import RankConfig, RankEngine, RankError, load_rank_config
from ..run_engine import RunEngine
from ..screen_engine import ScreenEngine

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



def _cli_ns():
    """Lazy import of the dock2md.cli package namespace.

    Deferred (not a top-level import) to avoid a circular import --
    dock2md.cli.__init__ imports this module during package init.
    Resolved through the package rather than bound directly so that
    `monkeypatch.setattr(dock2md.cli, "RunEngine", Fake)` in tests
    is honored regardless of which submodule the call site lives in.
    """
    from dock2md import cli
    return cli

class _DockingMixin:
    def _validate_config_command(self, subparsers):
        parser = subparsers.add_parser(
            "validate-config",
            help="Explicitly check a `run --config` workflow YAML before "
                 "committing to a docking run -- `run`/`interactions --config` "
                 "already run this SAME check automatically, silently, "
                 "before docking/PLIP begins (DD-183 item 5); this command "
                 "is the standalone diagnostic form, useful for checking an "
                 "overnight job's config ahead of time.",
            description=(
                "Two tiers: (1) the same cheap, PLIP-free config validation "
                "`run --config` already does at load time (schema, "
                "strategy/metric compatibility, weights, GNINA-only-metric "
                "checks, output-path collisions, receptor-residue "
                "resolution); (2) if that passes AND a `reference_compound."
                "pose` reference is configured, ONE real PLIP call against "
                "that one pose, proving it resolves to a non-empty "
                "fingerprint. `run`/`interactions --config` call the exact "
                "same tier-2 function (`validate_config.resolve_reference_"
                "preflight`) automatically before docking/PLIP begins and "
                "cache its result for the ranking pass, so a normal run "
                "never pays for this check twice -- this command exists for "
                "checking a config WITHOUT running the workflow at all. "
                "Reports both tiers together; never runs docking."
            ),
        )
        parser.add_argument("config", type=Path, help="The `run --config` workflow YAML or `md run` MD YAML to check.")
        parser.add_argument(
            "--kind", choices=("auto", "workflow", "md", "md-batch", "interactions"), default="auto",
            help="Which YAML this is (DD-249, DD-336). `auto` (default) decides from "
                 "the top-level keys and refuses if they fit more than one kind or "
                 "none. An MD or MD-batch YAML gets the load-time check `md run` or "
                 "`md batch` makes first; `interactions` is the existing-docking "
                 "YAML of `interactions --config`; nothing is built.",
        )
        # DD-335: this command's output is all `print`, so say what the
        # flag actually does here rather than describe log levels it has
        # none of. Warnings and errors are never suppressed.
        parser.add_argument(
            "--quiet", action="store_true",
            help="Suppress the 'OK: ... is a valid ... config.' line, leaving "
                 "any warnings, any errors and the exit code unchanged.",
        )

    def _rank_command(self, subparsers):
        parser = subparsers.add_parser(
            "rank",
            help="Rank compounds from an existing interactions.csv, producing "
                 "final_ranking.csv -- cheaply rerunnable with new criteria.",
            description=(
                "The standalone RANKING capability. Consumes the persisted "
                "interaction artifacts (interactions.csv + its companion "
                ".summary.csv) that `interactions`/`run` produce, and writes "
                "final_ranking.csv using the SAME ranking engine and the SAME "
                "ranking-config grammar as `run` -- byte-equivalent output. "
                "Because it reads already-finished interaction analysis, you "
                "can change ranking criteria and rerun ONLY this stage, "
                "without repeating docking, complex reconstruction, or PLIP. "
                "The ranking spec comes from a --config YAML's `ranking:` "
                "section, or from the inline --strategy/--metric flags. A "
                "binding_requirements / complex_requirements section in the "
                "--config YAML is applied as in `run` (it needs --receptor)."
            ),
        )
        parser.add_argument(
            "--config", type=Path, default=None,
            help="YAML supplying interactions_csv/final_ranking_csv/engine/"
                 "receptor and a `ranking:` section (identical grammar to "
                 "`run --config`'s ranking:). CLI --interactions/--output "
                 "override the YAML's paths.",
        )
        parser.add_argument(
            "--interactions", type=Path, default=None,
            help="interactions.csv to rank (its companion .summary.csv is "
                 "found automatically). Required unless --config supplies it.",
        )
        parser.add_argument(
            "--summary", type=Path, default=None,
            help="Override the companion summary CSV path (default: derived "
                 "from --interactions as <name>.summary.csv).",
        )
        parser.add_argument(
            "-o", "--output", type=Path, default=None,
            help="Output final_ranking.csv path. Required unless --config "
                 "supplies final_ranking_csv.",
        )
        parser.add_argument(
            "--pose-level-ranking-csv", type=Path, default=None,
            help="DD-186: also write a separate pose-level ranking -- one "
                 "row per (compound, pose) that has its own row in the "
                 "summary CSV, ranked independently and never mixed into "
                 "final_ranking.csv (which is always one row per compound). "
                 "`interactions --pose 1-N` and `screen` write a summary row "
                 "per pose; a `run` with poses_per_compound above 1 writes "
                 "one per compound (the representative pose), so on its "
                 "output this file has one row per compound. Omit to skip it "
                 "entirely -- nothing is computed or written unless a path "
                 "is given here or via --config's pose_level_ranking_csv.",
        )
        parser.add_argument(
            "--strategy", choices=sorted(_VALID_RANKING_STRATEGIES), default=None,
            help="Inline ranking strategy (alternative to a --config "
                 "ranking: section). Multi-metric strategies (rank_sum/"
                 "lexicographic/weighted_rank_sum) need >=2 --metric values.",
        )
        parser.add_argument(
            "--metric", action="append", default=None, dest="metrics",
            help="A ranking metric (repeatable), e.g. --metric docking_score "
                 "--metric docking_score_per_heavy_atom. Inline alternative "
                 "to a --config ranking.metrics section.",
        )
        parser.add_argument(
            "--primary-metric", default=None,
            help="Representative-pose selector metric (default: docking_score).",
        )
        parser.add_argument(
            # Read-side list (SUPPORTED_ENGINES), like `interactions`:
            # ranking reads scores that already exist, so Glide/GOLD
            # output is rankable even though Dock2MD cannot RUN them.
            # The value only gates GNINA-only metrics
            # (workflow_config/ranking.py); each compound's engine and
            # score direction come from the persisted CSV columns.
            "--engine", choices=SUPPORTED_ENGINES, default=None,
            help="Docking engine that produced the scores (default: vina) -- "
                 "gates the GNINA-only metrics. Score direction is read "
                 "from each compound's persisted score_direction column.",
        )
        parser.add_argument(
            "--receptor", type=Path, default=None,
            help="Receptor PDB/PDBQT, only needed when a ranking metric "
                 "references key contacts / important residues / a binding "
                 "site (for chain-qualified residue resolution).",
        )
        parser.add_argument(
            "--overwrite", action="store_true",
            help="Replace an existing final_ranking.csv (expected when "
                 "re-ranking with different criteria).",
        )
        parser.add_argument(
            "--quiet", action="store_true",
            help="Suppress INFO-level log messages.",
        )

    def _dock_command(self, subparsers):
        parser = subparsers.add_parser(
            "dock",
            help="Docking only: prepare a ligand library and run a real "
                 "docking engine, producing raw docking poses.",
            description=(
                "The standalone DOCKING capability: ligand-library "
                "preparation (SDF/MOL2/SMILES/.smi/CSV/TSV/XLSX) -> engine-"
                "native preparation -> a real docking engine subprocess -> "
                "an absolute, engine-aware score-threshold gate -> raw "
                "docking poses written to an output directory. Stops there: "
                "NO reconstruction, PLIP, or ranking (those are the separate "
                "`batch`, `interactions`, and `rank` capabilities that "
                "consume these poses). Use `run` instead for the full fused "
                "pipeline in one command. A run can be stopped after this "
                "stage and resumed later from the saved poses -- docking is "
                "a genuinely independent step. 'glide'/'gold' are not "
                "supported (Dock2MD cannot execute Schrodinger's or CCDC's "
                "commercial software)."
            ),
        )
        parser.add_argument(
            "--config", type=Path, default=None,
            help="Workflow YAML supplying receptor/ligands/docking box/engine/"
                 "score gate (the same docking section `run --config` reads). "
                 "Any ranking/interactions sections are ignored here -- `dock` "
                 "only docks. An explicitly-passed CLI scalar overrides its "
                 "YAML value.",
        )
        parser.add_argument(
            "--filter-config", type=Path, default=None,
            help="Optional YAML (DD-160) supplying 'property_filter'/"
                 "'admet_filter' out-of-line, under 'physicochemical'/'admet'. "
                 "Only valid together with --config. Error if the same "
                 "section is also present in --config's workflow YAML.",
        )
        self._add_docking_target_args(parser)
        parser.add_argument(
            "--score-threshold", "--score-cutoff", dest="score_threshold",
            required=False, default=None, type=float,
            help="Absolute, engine-aware score cutoff (DD-024) -- a "
                 "candidate's best pose must satisfy this to be kept. "
                 "Required unless --config is given; with --config and no "
                 "active score_gate.threshold, every pose passes.",
        )
        parser.add_argument(
            "-o", "--output", required=False, default=None, type=Path,
            help="Output DIRECTORY: <dir>/poses/ (the raw docking poses, one "
                 "file per compound), <dir>/ligands/ (each ligand's 3-D SDF, "
                 "which the poses need to be re-analysed) and a "
                 "<dir>/docking_summary.csv listing what docked. Required unless "
                 "--config supplies output.keep_raw_docking_output.",
        )
        self._add_docking_engine_args(parser)
        parser.add_argument(
            "--overwrite", action="store_true",
            help="Allow writing into an output directory that already "
                 "exists. A previous run's pose subdirectories there "
                 "(NNNN/<index>_<id>/) are removed first; anything else in "
                 "the directory is left alone. Default: fail before writing "
                 "anything if it exists.",
        )
        parser.add_argument(
            "--overwrite-manifest", action="store_true",
            help="Allow replacing a run_manifest.json that documents a "
                 "DIFFERENT run's outputs (issue #179). --overwrite does not "
                 "cover this: it replaces this run's own outputs, not another "
                 "run's provenance. Default: refuse before any work starts.",
        )
        parser.add_argument(
            "--strict", action="store_true",
            help="Exit 1 when any compound failed, or when no compound "
                 "passed (every one failed, was removed by the score gate or a compound filter, "
                 "or none was found). Default: exit 0 unless every compound "
                 "failed (DD-372); the failures are then only warnings and "
                 "'failed' rows in the summary CSV. Not judged on a resumed run.",
        )
        parser.add_argument(
            "--resume", nargs="?", choices=RESUME_MODES, const="always",
            default=None,
            help="How to treat an interrupted `dock` run's outputs at the same "
                 "paths (the same switch as `run --resume`). 'auto' (default) "
                 "continues a resumable checkpoint and starts fresh when "
                 "nothing has been written yet; 'always' requires a resumable "
                 "checkpoint and fails if there is none; 'never' ignores "
                 "checkpoints entirely. The bare flag means 'always'. A `dock` "
                 "checkpoint is only resumed by `dock`, never by `run` (DD-494). "
                 "Also settable as 'execution: {resume: auto|always|never}' "
                 "with --config; an explicit flag wins over the YAML.",
        )
        parser.add_argument(
            "--quiet", action="store_true",
            help="Suppress INFO-level log messages. Warnings and errors "
                 "are still shown.",
        )

    def _validate_docking_command(self, subparsers):
        parser = subparsers.add_parser(
            "validate-docking",
            help="Validate a docking protocol by redocking the crystallographic "
                 "ligand and computing pose RMSD.",
            description=(
                "The standalone DOCKING-PROTOCOL-VALIDATION capability (DD-097, "
                "DD-113): dock a ligand back into a receptor, using an autobox "
                "computed from the crystal ligand's own coordinates (the same "
                "algorithm --autobox-ligand uses) -> run a real docking engine "
                "-> reconstruct EVERY returned pose -> compute heavy-atom RMSD "
                "against the crystal pose for each one -> write "
                "docking_results.sdf/complex_all_poses.pdb/validation_report."
                "txt/.json, plus a superimposed crystal-vs-docked-pose PNG "
                "(one, or two if the top-scored and best-RMSD poses differ; "
                "--no-figure to skip; silently skipped either way if PyMOL "
                "isn't installed) to one output directory. Three input modes, "
                "minimum to maximum: (1) AUTOMATIC -- just --complex; receptor "
                "and ligand chemistry are both extracted/perceived from the "
                "complex itself (Open Babel geometry perception for the "
                "ligand -- no template needed). (2) SEMI-AUTOMATIC -- --complex "
                "+ --reference-ligand; receptor still auto-extracted, but "
                "ligand chemistry comes from the authoritative "
                "--reference-ligand template instead of geometry perception. "
                "(3) EXPERT (original DD-097 interface, unchanged) -- explicit "
                "--receptor + --crystal-ligand + --dock-ligand, no --complex "
                "at all. An explicit --receptor, in ANY mode, always wins over "
                "automatic extraction. Deliberately independent of `dock`/"
                "`run`/the master workflow YAML -- this is an occasional "
                "scientific QC task (redocking validation), not a virtual "
                "screen, so it takes no --config file, ever. Validation status "
                "is judged from the TOP-SCORED pose's RMSD, never the lowest "
                "RMSD across all poses (that would be optimistically biased -- "
                "a real screen never gets to cherry-pick the crystal-closest "
                "pose); the lowest-RMSD pose is still reported, but only as an "
                "informational best-case figure. See docs/USAGE.md for the "
                "full scientific rationale, the RMSD symmetry-correction "
                "caveat, and the geometry-perception reliability evidence."
            ),
        )
        parser.add_argument(
            "--receptor", type=Path, default=None,
            help="Prepared receptor structure (PDB/PDBQT). Always required "
                 "unless --complex is given (in which case it's optional -- "
                 "omit it to auto-extract a protein-only receptor from the "
                 "complex itself, DD-113). An explicit --receptor always wins "
                 "over automatic extraction, whether or not --complex is also "
                 "given.",
        )
        parser.add_argument(
            "--crystal-ligand", type=Path, default=None,
            help="Experimentally observed ligand (SDF/.sd/MOL2/PDBQT). "
                 "Its own coordinates are TRUSTED DIRECTLY -- must be the "
                 "real binding pose (extracted from the real complex or a "
                 "deposited crystal structure), not a chemistry-only "
                 "template with arbitrary/origin-centered coordinates. "
                 "Defines the native binding pose, the autobox search "
                 "space, and the RMSD reference. Rejected outright (same "
                 "validation --autobox-ligand already applies): more than "
                 "one molecule in the file, a disconnected/salt structure, "
                 "or missing/non-finite coordinates -- a non-crystallographic "
                 "but otherwise well-formed reference is NOT rejected, it "
                 "just produces a real docking run against the wrong region "
                 "of the receptor and an honestly poor RMSD (see "
                 "docs/USAGE.md). Required unless --complex is given instead "
                 "(cannot be combined with --complex).",
        )
        parser.add_argument(
            "--dock-ligand", type=Path, default=None,
            help="Ligand to dock (SDF/.sd/MOL2/PDBQT, exactly one molecule). "
                 "For redocking this is usually identical to "
                 "--crystal-ligand; kept as a separate input so cross-"
                 "docking (a different ligand into the same crystal site) "
                 "works the same way without a different command. Required "
                 "unless --complex is given instead (cannot be combined with "
                 "--complex).",
        )
        parser.add_argument(
            "--complex", type=Path, default=None,
            help="DD-106/DD-113: an existing protein-ligand complex PDB, as "
                 "an alternative to pre-preparing --receptor/--crystal-ligand "
                 "yourself -- the same starting point `dock2md prepare-complex` "
                 "accepts. The crystal/dock ligand is always derived from the "
                 "complex's own coordinates -- via --reference-ligand's bond "
                 "orders if given (semi-automatic), otherwise via Open Babel "
                 "geometry perception (fully automatic, DD-113; see "
                 "docs/USAGE.md for reliability evidence/caveats). The "
                 "receptor is auto-extracted (ligand/waters stripped, "
                 "DD-111-supported metal ions kept) unless --receptor is also "
                 "given explicitly. Cannot be combined with --crystal-ligand/"
                 "--dock-ligand.",
        )
        parser.add_argument(
            "--reference-ligand", type=Path, default=None,
            help="Only used with --complex: bond-order/formal-charge template "
                 "for the complex's own ligand (PDB records never carry bond "
                 "orders themselves) -- same role as prepare-complex's "
                 "--reference-ligand. Optional (DD-113): when omitted, ligand "
                 "chemistry is instead perceived from the complex's own "
                 "geometry via Open Babel -- reliable for a real, "
                 "well-resolved crystal pose (see docs/USAGE.md), but not a "
                 "substitute for an authoritative template when precise "
                 "protonation/stereochemistry/tautomer control matters. "
                 "Supplying it is recommended whenever that level of "
                 "assurance is needed.",
        )
        parser.add_argument(
            "--ligand-resname", default=None,
            help="Only used with --complex: override the complex's "
                 "auto-detected ligand residue name -- required only when "
                 "the complex has more than one non-water, non-standard-"
                 "residue HETATM candidate (see prepare-complex). Also used "
                 "to auto-extract the receptor when --receptor is omitted.",
        )
        parser.add_argument(
            "--engine", choices=EXECUTION_ENGINES, default="vina",
            help="Docking engine to RUN -- Dock2MD must be able to execute "
                 "it itself (vina/smina/gnina/autodock4/rdock); 'glide'/"
                 "'gold' are read-only-output engines elsewhere in Dock2MD "
                 "and are not valid here. Default: vina.",
        )
        parser.add_argument(
            "--exhaustiveness", type=int, default=None,
            help="Vina/Smina/GNINA search exhaustiveness. Only valid with "
                 "--engine vina/smina/gnina -- given alongside autodock4/"
                 "rdock, this is rejected rather than silently ignored. "
                 "Default: 8.",
        )
        parser.add_argument(
            "--num-modes", type=int, default=None, dest="num_modes",
            help="Vina/Smina/GNINA requested pose count. Only valid with "
                 "--engine vina/smina/gnina -- same rejection policy as "
                 "--exhaustiveness. Default: 9.",
        )
        parser.add_argument(
            "--seed", type=int, default=None,
            help="Vina/Smina/GNINA random seed. Only valid with --engine "
                 "vina/smina/gnina -- same rejection policy as "
                 "--exhaustiveness. Default: the engine's own random seed.",
        )
        parser.add_argument(
            "--cpu", "--threads", dest="cpu", type=int, default=None,
            help="Vina/Smina/GNINA --cpu throttle (`--threads` is the same flag). Only valid with --engine "
                 "vina/smina/gnina -- same rejection policy as "
                 "--exhaustiveness. Default: the engine's own auto-detection.",
        )
        parser.add_argument(
            "--default-altloc", default=None, dest="default_altloc",
            help="DD-114: single-character alternate-location ('altLoc') "
                 "code to use when the receptor (explicit --receptor, or "
                 "one auto-extracted from --complex) carries residues with "
                 "more than one crystallographic conformer -- e.g. 'A'. "
                 "Relayed verbatim to Meeko's own --default_altloc. "
                 "Optional (DD-121): when omitted and the receptor has "
                 "altloc residues, Dock2MD auto-defaults to 'A' itself "
                 "(real occupancy data shows these conformer pairs are "
                 "typically tied 50/50, so this is a deterministic "
                 "tie-break, not a guess) -- logged via a WARNING naming "
                 "every affected residue, never silent. Pass this flag to "
                 "choose a different one explicitly. Only valid with "
                 "--engine vina/smina/gnina -- same rejection policy as "
                 "--exhaustiveness.",
        )
        parser.add_argument(
            "-o", "--output", type=Path, default=None,
            help=f"Output directory. Default: '{DEFAULT_VALIDATION_OUTPUT_DIR}' "
                 "in the current directory.",
        )
        parser.add_argument(
            "--keep-pose-complexes", action="store_true",
            help="Also write one complex PDB per pose to <output>/complexes/ "
                 "(same ComplexWriter `build`/`batch` already use). Default: "
                 "only the fixed docking_results.sdf/complex_all_poses.pdb/"
                 "validation_report.txt/.json output.",
        )
        parser.add_argument(
            "--figure", action="store_true",
            help="No effect (DD-118): figure rendering is on by default now. "
                 "Kept only so an existing --figure invocation doesn't break. "
                 "Use --no-figure to opt out instead.",
        )
        parser.add_argument(
            "--no-figure", action="store_true", dest="no_figure",
            help="DD-118: skip the overlay figure(s) entirely -- by default, "
                 "one figure (crystal ligand, yellow, vs. the top-scored docked "
                 "pose, cyan, with receptor pocket context) is rendered, or TWO "
                 "if the top-scored pose and the lowest-RMSD pose differ (a "
                 "second figure for the best-RMSD pose, clearly labeled). "
                 "Rendering needs PyMOL ('pip install pymol-open-source' or "
                 "'pip install \"dock2md[figure]\"') -- if it isn't installed, "
                 "figures are silently skipped (an INFO log line, never an "
                 "error); every other validate-docking output is unaffected "
                 "either way. Publication-resolution PNG (3000x2250 px, 300 dpi).",
        )
        parser.add_argument(
            "--overwrite", action="store_true",
            help="Allow replacing existing validation output files. "
                 "Default: fail before writing anything if any already exist.",
        )
        parser.add_argument(
            "--allow-unaligned-reference", action="store_true", dest="allow_unaligned_reference",
            help="WR-G02 / DD-256: bypass the spatial alignment sanity checks "
                 "between crystal ligand and receptor coordinates (including "
                 "the box/receptor overlap refusal). Intended for synthetic "
                 "test fixtures only.",
        )
        parser.add_argument(
            "--quiet", action="store_true",
            help="Suppress INFO-level log messages. Warnings and errors "
                 "are still shown.",
        )

    def _run_rank(self, args: argparse.Namespace) -> int:
        """
        `dock2md rank` -- the standalone ranking capability. Resolves a
        ranking spec (from a --config `ranking:` section or inline
        --strategy/--metric flags) through the SHARED ranking-config
        parser, then drives the SAME ranking engine `run` uses, over
        `CompoundRankingRow`s rebuilt from persisted interaction
        artifacts. Byte-equivalent to `run`'s own final_ranking.csv.
        """
        import yaml

        interactions_csv = args.interactions
        final_ranking_csv = args.output
        pose_level_ranking_csv = args.pose_level_ranking_csv
        engine = args.engine or "vina"
        receptor = args.receptor
        ranking_dict = None
        requirements_dict = None  # F-37: binding_requirements / complex_requirements, from --config

        if args.config is not None:
            cfg_path = Path(args.config)
            if not cfg_path.exists():
                self.parser.error(f"rank --config: '{cfg_path}' does not exist.")
                return 2
            if cfg_path.is_dir():
                self.parser.error(f"rank --config: '{cfg_path}' is a directory, not a YAML file.")
                return 2
            try:
                doc = yaml.safe_load(cfg_path.read_text(encoding="utf-8")) or {}
            except (OSError, UnicodeDecodeError, yaml.YAMLError) as exc:
                self.parser.error(f"rank --config: {exc}")
                return 2  # unreachable
            if not isinstance(doc, dict):
                self.parser.error("rank --config: top level must be a mapping.")
            ranking_dict = doc.get("ranking")
            if ranking_dict is not None and not isinstance(ranking_dict, dict):
                self.parser.error(
                    f"rank --config: 'ranking' must be a mapping, got {type(ranking_dict).__name__}."
                )
            requirements_dict = {
                k: doc[k] for k in ("binding_requirements", "complex_requirements", "eligibility") if k in doc
            }
            # DD-502: accept both flat rank configs (`interactions_csv`, `final_ranking_csv`,
            # `engine`) and shipped workflow/existing-docking YAMLs (`output.interactions_csv`,
            # `output.final_ranking_csv`, `docking.engine`, `docking.receptor`, and the
            # `interactions_csv: {enabled, path}` block of `workflow_existing_docking.yaml`).
            output_section = doc.get("output")
            if output_section is not None and not isinstance(output_section, dict):
                self.parser.error(
                    f"rank --config: 'output' must be a mapping, got {type(output_section).__name__}."
                )
            output_section = output_section or {}
            docking_section = doc.get("docking")
            if docking_section is not None and not isinstance(docking_section, dict):
                self.parser.error(
                    f"rank --config: 'docking' must be a mapping, got {type(docking_section).__name__}."
                )
            docking_section = docking_section or {}

            def _path_field(field_name: str, raw: object) -> Optional[Path]:
                if raw is None or raw == "":
                    return None
                if isinstance(raw, (str, Path)):
                    return Path(raw)
                self.parser.error(
                    f"rank --config: '{field_name}' must be a path string, got {type(raw).__name__}."
                )
                return None  # unreachable

            if interactions_csv is None:
                top_ic = doc.get("interactions_csv")
                if isinstance(top_ic, dict):
                    enabled_val = top_ic.get("enabled", True)
                    if not isinstance(enabled_val, bool):
                        self.parser.error(
                            f"rank --config: 'interactions_csv.enabled' must be a boolean, got {enabled_val!r}."
                        )
                    if enabled_val and top_ic.get("path"):
                        interactions_csv = _path_field("interactions_csv.path", top_ic.get("path"))
                    if interactions_csv is None:
                        interactions_csv = _path_field(
                            "output.interactions_csv", output_section.get("interactions_csv"),
                        )
                elif top_ic is not None:
                    interactions_csv = _path_field("interactions_csv", top_ic)
                else:
                    interactions_csv = _path_field(
                        "output.interactions_csv", output_section.get("interactions_csv"),
                    )

            if final_ranking_csv is None:
                raw_fr = doc.get("final_ranking_csv")
                if raw_fr is not None:
                    final_ranking_csv = _path_field("final_ranking_csv", raw_fr)
                else:
                    final_ranking_csv = _path_field(
                        "output.final_ranking_csv", output_section.get("final_ranking_csv"),
                    )

            if pose_level_ranking_csv is None:
                raw_pr = doc.get("pose_level_ranking_csv")
                if raw_pr is not None:
                    pose_level_ranking_csv = _path_field("pose_level_ranking_csv", raw_pr)
                else:
                    pose_level_ranking_csv = _path_field(
                        "output.pose_level_ranking_csv", output_section.get("pose_level_ranking_csv"),
                    )

            docking_enabled = docking_section.get("enabled", True)
            if not isinstance(docking_enabled, bool):
                self.parser.error(
                    f"rank --config: 'docking.enabled' must be a boolean, got {docking_enabled!r}."
                )

            if args.engine is None:
                raw_engine = doc.get("engine")
                if raw_engine is None and docking_enabled:
                    raw_engine = docking_section.get("engine")
                if raw_engine is not None:
                    if not isinstance(raw_engine, str):
                        self.parser.error(
                            f"rank --config: 'engine' must be a string, got {type(raw_engine).__name__}."
                        )
                    engine = raw_engine

            if receptor is None:
                raw_receptor = doc.get("receptor")
                if raw_receptor is None and docking_enabled:
                    raw_receptor = docking_section.get("receptor")
                receptor = _path_field("receptor", raw_receptor)

        # Inline --strategy/--metric build (or override) the ranking spec,
        # in the same dict shape `run --config`'s ranking: section uses --
        # so the shared parser is the single source of truth either way.
        if args.strategy is not None or args.metrics:
            if args.strategy is None:
                self.parser.error("rank: --metric requires --strategy.")
            ranking_dict = {
                "strategy": args.strategy,
                "metrics": {m: {} for m in (args.metrics or [])},
            }
            if args.primary_metric is not None:
                ranking_dict["primary_metric"] = args.primary_metric

        if ranking_dict is None:
            self.parser.error(
                "rank: provide a ranking spec via --config (a ranking: "
                "section) or inline --strategy/--metric."
            )
        if "enabled" in ranking_dict:
            enabled_flag = ranking_dict["enabled"]
            if not isinstance(enabled_flag, bool):
                self.parser.error(
                    f"rank --config: 'ranking.enabled' must be a boolean, got {enabled_flag!r}."
                )
            if not enabled_flag:
                self.parser.error(
                    "rank --config: 'ranking.enabled' is false -- enable ranking in the "
                    "config or pass inline --strategy/--metric."
                )
            ranking_dict = {k: v for k, v in ranking_dict.items() if k != "enabled"}
        if interactions_csv is None or final_ranking_csv is None:
            self.parser.error(
                "rank: --interactions and --output are required unless "
                "--config supplies interactions_csv/final_ranking_csv."
            )

        from ..workflow_config import WorkflowConfigError

        try:
            config, warnings = load_rank_config(
                interactions_csv=interactions_csv, final_ranking_csv=final_ranking_csv,
                ranking_dict=ranking_dict, engine=engine, receptor=receptor,
                summary_csv=args.summary, pose_level_ranking_csv=pose_level_ranking_csv,
                overwrite=args.overwrite, quiet=args.quiet,
                requirements_dict=requirements_dict,
            )
        except WorkflowConfigError as exc:
            self.parser.error(f"ranking config: {exc}")
            return 2  # unreachable (parser.error exits), kept for clarity
        for warning in warnings:
            print(f"Warning: {warning}")
        _cli_ns().RankEngine(config).run()  # RankError (Dock2MDError) reported cleanly by main()
        return 0

    def _run_validate_config(self, args: argparse.Namespace) -> int:
        """`dock2md validate-config` -- see DD-183 item 5 / validate_config.py."""

        from ..validate_config import validate_config_file

        kind, report = validate_config_file(args.config, kind=args.kind)
        for warning in report.warnings:
            print(f"Warning: {warning}")
        if report.ok:
            #
            # DD-335: `--quiet` is declared on this command as "suppress
            # INFO-level log messages", but this handler emits no log
            # records at all -- every line is `print` -- so the flag was
            # advertised and did nothing: byte-identical output with and
            # without it. Rather than drop a documented flag, it now means
            # here what it means everywhere else in the package (`cli/
            # __init__.py` raises the root logger to WARNING): the purely
            # informational line goes, the warnings and errors above and
            # below stay, and the exit code is untouched -- which is the
            # whole output a script actually wants.
            #
            if not getattr(args, "quiet", False):
                print(f"OK: '{args.config}' is a valid {kind} config.")
            return 0
        for error in report.errors:
            print(f"Error: {error}")
        return 1

    def _run_dock(self, args: argparse.Namespace) -> int:
        """
        `dock2md dock` -- the standalone docking capability. Reuses the
        exact docking-execution engine (`RunEngine`) via the internal
        `RunConfig.dock_only` primitive, so docking behaves identically
        whether invoked here or as the first phase of the fused `run`.
        The poses ARE the deliverable: `-o` is the run folder, holding
        `poses/` (keep_raw_docking_output) and `ligands/` (the 3-D
        structures a pose needs to be analysed later), and an auxiliary
        docking_summary.csv records what docked.
        """
        if args.filter_config is not None and args.config is None:
            self.parser.error("--filter-config requires --config.")

        if args.config is not None:
            from ..workflow_config import WorkflowConfigError, load_workflow_config

            #
            # DD-142: one shared collector. `dock_only` and the --output
            # mapping stay here because they are what `dock` IS, not
            # overrides it shares with `run`.
            #
            overrides = self._collect_workflow_overrides(args)
            overrides["overwrite"] = args.overwrite
            overrides["overwrite_manifest"] = args.overwrite_manifest
            overrides["strict"] = args.strict
            overrides["dock_only"] = True
            if args.output is not None:
                # DD-297: `-o X` is the run folder -- poses and ligand
                # structures each get their own folder inside it.
                overrides["keep_raw_docking_output"] = args.output / "poses"
                overrides["keep_ligand_structures"] = args.output / "ligands"

            try:
                workflow = load_workflow_config(
                    args.config, cli_overrides=overrides, filter_config=args.filter_config,
                )
            except WorkflowConfigError as exc:
                self.parser.error(f"workflow config: {exc}")
                return 2  # unreachable (parser.error exits), kept for clarity
            for warning in workflow.deprecation_warnings:
                print(f"Warning: {warning}")
            if getattr(workflow, "ranking_spec", None) is not None and not getattr(args, "quiet", False):
                print(describe_ranking_recipe(workflow.ranking_spec))
            engine = _cli_ns().RunEngine(workflow.run_config, workflow=workflow)
            engine.run()
            return self._dock_exit_code(engine)

        if (args.receptor is None or args.ligands is None
                or args.output is None or args.score_threshold is None):
            self.parser.error(
                "--receptor, --ligands, --output, and --score-threshold are "
                "required unless --config is given."
            )

        config_kwargs = dict(
            receptor=args.receptor,
            ligands=args.ligands,
            # The poses are the deliverable (keep_raw_docking_output); the
            # interactions CSV is a header-only artifact in dock-only mode,
            # repurposed here as an auxiliary "what docked" summary.
            csv_output=args.output / "docking_summary.csv",
            keep_raw_docking_output=args.output / "poses",
            # DD-297: a pose needs its ligand's 3-D structure to be re-analysed
            # later, and `dock -o X` produces nothing but X.
            keep_ligand_structures=args.output / "ligands",
            dock_only=True,
            score_threshold=args.score_threshold,
            smiles_column=args.smiles_column,
            id_column=args.id_column,
            sheet=args.sheet,
            ligand_reference=args.ligand_reference,
            box_center=tuple(args.box_center) if args.box_center else None,
            autobox_ligand=args.autobox_ligand,
            autobox_receptor=args.autobox_receptor,
            autobox_receptor_ligand=self._cli_autobox_receptor_ligand(args),
            autobox_residues=self._cli_autobox_residues(args),
            embedding_seed=self._cli_embedding_seed(args),
            optimize_existing_3d=args.optimize_existing_3d,
            allow_salts=args.allow_salts,
            undefined_stereo=args.undefined_stereo or "warn",
            include_hetatm=args.include_hetatm,
            validate=not args.no_validate,
            overwrite=args.overwrite,
            overwrite_manifest=args.overwrite_manifest,
            strict=args.strict,
            # DD-133: `None` is "flag not given"; this path has no YAML to fall
            # back to, so it lands on the default here, as in `run`.
            resume=args.resume or "auto",
            quiet=args.quiet,
            **self._cli_execution_kwargs(args, dock_only=True),
        )
        if args.box_size is not None:
            config_kwargs["box_size"] = tuple(args.box_size)
        if args.box_padding is not None:
            config_kwargs["box_padding"] = args.box_padding
        if args.engine is not None:
            config_kwargs["engine"] = args.engine
        if args.gnina_score is not None:
            config_kwargs["gnina_score"] = args.gnina_score
        if args.n_conformers is not None:
            config_kwargs["n_conformers"] = args.n_conformers
        if args.prepare_batch_size is not None:
            config_kwargs["prepare_batch_size"] = args.prepare_batch_size

        try:
            run_config = RunConfig(**config_kwargs)
        except ValueError as exc:
            # DD-464: e.g. no box mode given -- a usage error, not a traceback.
            self.parser.error(str(exc))
        # F7: the workflow-file path prints this from the loader; here the threshold came from flags.
        from ..workflow_config.loader import score_threshold_sign_warning

        sign_warning = score_threshold_sign_warning(
            run_config.engine, run_config.gnina_score, run_config.score_threshold,
        )
        if sign_warning:
            print(f"Warning: {sign_warning}")
        engine = _cli_ns().RunEngine(run_config)
        engine.run()
        return self._dock_exit_code(engine)

    @staticmethod
    def _dock_exit_code(engine) -> int:
        """
        `dock` must not report success when every ligand failed to dock.
        `selected_compound_count` is the funnel's "passed the score gate"
        count -- incremented at dock-only's own stop point (see
        `_execute_candidate_pipeline`), so it is exactly "docked" for this
        command regardless of the --config vs flags path taken above. A
        library that discovered zero candidates is left alone: that is an
        input/config problem already surfaced elsewhere (or a legitimate
        --config-driven empty run), not a "nothing docked" one.
        """
        funnel = engine.funnel
        discovered = funnel.discovered_compound_count or 0
        selected = funnel.selected_compound_count or 0
        if discovered > 0 and selected == 0:
            print(
                f"Error: dock: 0 of {discovered} ligand(s) were successfully "
                "docked -- see docking_summary.csv for per-ligand failures.",
                file=sys.stderr,
            )
            return 1
        return 0

    def _run_validate_docking(self, args: argparse.Namespace) -> int:
        given_scoring_flags = [
            flag for flag, value in (
                ("--exhaustiveness", args.exhaustiveness), ("--num-modes", args.num_modes),
                ("--seed", args.seed), ("--cpu", args.cpu),
                ("--default-altloc", args.default_altloc),
            ) if value is not None
        ]
        if args.engine not in ("vina", "smina", "gnina") and given_scoring_flags:
            self.parser.error(
                f"{', '.join(given_scoring_flags)} only apply to --engine "
                f"vina/smina/gnina, not '{args.engine}'."
            )

        config = ValidationConfig(
            receptor=args.receptor,
            crystal_ligand=args.crystal_ligand,
            dock_ligand=args.dock_ligand,
            complex=args.complex,
            reference_ligand=args.reference_ligand,
            ligand_resname=args.ligand_resname,
            engine=args.engine,
            exhaustiveness=args.exhaustiveness if args.exhaustiveness is not None else 8,
            num_modes=args.num_modes if args.num_modes is not None else 9,
            seed=args.seed,
            cpu=args.cpu,
            default_altloc=args.default_altloc,
            output=args.output if args.output is not None else Path(DEFAULT_VALIDATION_OUTPUT_DIR),
            keep_pose_complexes=args.keep_pose_complexes,
            figure=not args.no_figure,
            overwrite=args.overwrite,
            quiet=args.quiet,
            check_spatial_alignment=not getattr(args, "allow_unaligned_reference", False),
        )

        report = RedockingValidator(config).run()

        print(f"Engine:            {report.engine}")
        print(f"Number of poses:   {report.num_poses}")
        if report.failed_poses:
            print(
                f"Poses left out:    {', '.join(str(p.pose) for p in report.failed_poses)} "
                "(could not be reconstructed; see the report)"
            )
            print(f"Sampling status:   {report.sampling_status}")
        print(
            f"Top-scored pose:   {report.top_scored_pose} "
            f"(score={report.top_scored_score:.4f}, RMSD={report.top_scored_rmsd:.2f} A)"
        )
        print(f"Lowest RMSD:       pose {report.best_rmsd_pose} ({report.best_rmsd:.2f} A)")
        print(f"Validation status: {report.status}")
        figure_files = [f for f in report.generated_files if f.endswith(".png")]
        for figure_file in figure_files:
            print(f"Overlay figure:    {config.output / figure_file}")
        print(f"Reports written to: {config.output}")
        return 0

    #
    # DD-143: execution dispatch
    # ------------------------------------------------------------------
    # One entry point for both `run` forms. The scientific work is
    # already fully decided by the time anything here is called -- a
    # loaded `RunConfig`/`WorkflowConfig` and a callable that runs it.
    # Nothing below reads a scientific parameter, and nothing in
    # `dock2md.dispatch` imports `workflow_config`.
    #

