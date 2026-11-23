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


class _AnalysisMixin:
    def _interactions_command(self, subparsers):
        parser = subparsers.add_parser(
            "interactions",
            help="Run transient PLIP interaction analysis and stream results to CSV.",
            description=(
                "Reconstruct one compound (or an entire docking directory) "
                "and analyze protein-ligand interactions with PLIP. "
                "Reconstructed complexes are transient by default -- "
                "nothing permanent is written unless --keep-complexes "
                "is given. -d may be a single docking file or a directory "
                "of them; results are always streamed to one CSV as they "
                "are produced, one compound at a time."
            ),
        )
        parser.add_argument(
            "--config", type=Path, default=None,
            help="Minimal existing-docking-analysis workflow YAML (DD-053 "
                 "Part A): receptor/docking/ligand(_dir)/pose/output/"
                 "selection (threshold|top_percent|top_n, mutually "
                 "exclusive -- population-aware selection is meaningful "
                 "here specifically because this command reads already-"
                 "complete docking output, unlike `run`'s streaming "
                 "pipeline). When given, every other flag below except "
                 "--overwrite/--overwrite-manifest/--quiet is refused, because the "
                 "YAML supplies those fields -- see docs/USAGE.md.",
        )
        parser.add_argument(
            "-r", "--receptor", required=False, type=Path,
            help="Required with --docking (PLIP reconstructs against it). Not "
                 "needed with --complex-dir (each file already IS the "
                 "complex) or --interactions-csv-input (no analysis runs).",
        )
        parser.add_argument(
            "-d", "--docking", required=False, type=Path,
            help="A single docking-output file matching --engine's format, "
                 "or a directory of them. Exactly one of --docking/"
                 "--complex-dir/--interactions-csv-input is required "
                 "unless --config supplies one.",
        )
        parser.add_argument(
            "--complex-dir", type=Path, default=None,
            help="DD-183: a directory of already-reconstructed complex "
                 "PDBs (one file per compound, already-selected pose) -- "
                 "skips reconstruction, still runs PLIP directly on each "
                 "file. Filename stem is the identifier. Alternative to "
                 "--docking; cannot be combined with ranking (an already-"
                 "built complex carries no docking score).",
        )
        parser.add_argument(
            "--ligand-resname", default=None,
            help="With --complex-dir only (DD-276): the residue name of the "
                 "ligand in each complex file. Needed only when a file holds "
                 "several non-protein residues (a cofactor, metal ions, a "
                 "second hetero group) and automatic detection is ambiguous; "
                 "only that residue's PLIP site is scored.",
        )
        parser.add_argument(
            "--interactions-csv-input", type=Path, default=None,
            help="DD-183: an already-finished interactions.csv (+ its "
                 "companion .summary.csv), schema-equivalent to what this "
                 "command itself produces -- skips reconstruction AND "
                 "PLIP entirely, just validates and copies it to --output. "
                 "Alternative to --docking/--complex-dir; does not require "
                 "--receptor.",
        )
        parser.add_argument(
            "-l", "--ligand", type=Path, default=None,
            help="Reference ligand for a single docking file.",
        )
        parser.add_argument(
            "--ligand-dir", type=Path, default=None,
            help="Directory of reference ligands, matched by identifier "
                 "(same matching used by `batch`), for a docking directory.",
        )
        parser.add_argument(
            "--pose", default="1",
            help="Pose expression (e.g. '1', '1-3', '1,2,4', '1-3,7'). "
                 "With --config, use the YAML's own 'pose:' field instead "
                 "(same syntax, stricter validation -- see DD-053).",
        )
        parser.add_argument(
            "-o", "--output", required=False, type=Path,
            help="Master interaction CSV path. A companion "
                 "'<name>.summary.csv' and the interaction coordinates, "
                 "'<name>.coordinates.csv', are written alongside it. "
                 "Required unless --config supplies output.interactions_csv.",
        )
        parser.add_argument(
            "--mode", choices=["auto", "md", "visualization"], default="md",
            help="Reconstruction mode. Only 'md' is accepted here (default) "
                 "-- reference-ligand chemistry with optimized explicit "
                 "hydrogens. 'auto' and 'visualization' are both rejected "
                 "with an explanatory error: PLIP can technically process "
                 "heavy-atom-only input, but empirical testing found that "
                 "visualization mode's inferred chemistry can produce "
                 "different, chemistry-sensitive PLIP interactions for the "
                 "same pose -- use `build`/`batch` for visualization or "
                 "auto-mode structural inspection instead.",
        )
        parser.add_argument(
            "--engine", choices=SUPPORTED_ENGINES, default="vina",
            help="Docking-output format to read. 'vina' (default): "
                 "Vina-compatible PDBQT. 'rdock': rDock/rxDock multi-record "
                 "SD/SDF output, using its own native chemistry for "
                 "reconstruction when no -l/--ligand-dir reference is given "
                 "(validated on one real system -- see docs/USAGE.md). "
                 "'smina'/'gnina': Smina/GNINA PDBQT output (same atom "
                 "grammar as Vina; PDBQT chemistry is untrusted for these "
                 "two, same as Vina -- a reference ligand is still "
                 "required). 'glide': Schrodinger Glide _pv.maegz "
                 "pose-viewer output, using its own native Maestro "
                 "chemistry for reconstruction (see docs/USAGE.md) -- -d "
                 "may be a single container file or a directory of them; "
                 "every compound inside is discovered automatically (-l is "
                 "never applied, even for a single container file -- see "
                 "docs/USAGE.md). 'autodock4': AutoDock4 .dlg output -- each "
                 "of the N independent GA runs (never the fewer clustered "
                 "representatives) is a pose, explicitly ranked by Estimated "
                 "Free Energy of Binding (real .dlg run order is confirmed "
                 "NOT rank order); PDBQT chemistry is untrusted, same as "
                 "Vina -- a reference ligand is still required. See "
                 "docs/USAGE.md. 'gold': CCDC GOLD gold_soln_*.sdf output, "
                 "using its own native SDF chemistry for reconstruction -- "
                 "one pose per physical file, cross-file ranking by each "
                 "file's own Gold.<X>.Fitness score (raw filename/solution "
                 "order is confirmed NOT rank order); scoring function "
                 "(ChemPLP/GoldScore/ChemScore/ASP/...) discovered "
                 "automatically, never assumed. Never auto-detected.",
        )
        parser.add_argument(
            "--gnina-score", choices=GNINA_SCORE_CHOICES, default="cnnscore",
            help="Only used with --engine gnina: which of GNINA's three "
                 "real score terms (CNNscore/CNNaffinity/minimizedAffinity) "
                 "Dock2MD ranks and selects on -- see §9a of docs/USAGE.md. "
                 "'cnnscore' (default) matches GNINA's own default pose "
                 "ordering (raw output is confirmed, empirically, NOT "
                 "ordered by minimizedAffinity). The other two score terms "
                 "are still preserved per-candidate in --scores-output's "
                 "raw_scores column, never discarded.",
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
        parser.add_argument(
            "--fetch-pubchem", action="store_true",
            help="Allow PubChem retrieval for compounds with no local "
                 "reference ligand match, when an explicit CID marker "
                 "(e.g. 'CID_1234', 'COMPOUND_CID_1234', 'PUBCHEM_1234') "
                 "is present in the docking filename. A bare numeric "
                 "filename with no such marker is never treated as a CID "
                 "under this flag alone -- see --identifier-source for "
                 "that looser policy.",
        )
        parser.add_argument(
            "--identifier-source", choices=["auto", "pubchem"], default="auto",
            help="'pubchem': treat a bare numeric docking identifier "
                 "directly as a PubChem CID, with no marker required (a "
                 "looser policy than --fetch-pubchem's explicit-marker "
                 "requirement). 'auto' (default): only --fetch-pubchem's "
                 "explicit-marker policy applies.",
        )
        parser.add_argument(
            "--keep-complexes", type=Path, default=None,
            help="Directory to permanently save each reconstructed complex "
                 "PDB (collision-safe {identifier}_pose{N}_complex.pdb "
                 "naming, same as `build`/`batch`). Default: transient, "
                 "nothing is kept.",
        )
        parser.add_argument(
            "--keep-plip-output", type=Path, default=None,
            help="Directory to permanently save PLIP's own generated "
                 "artifacts (e.g. its protonated-structure PDB) per "
                 "compound/pose. Default: transient, nothing is kept.",
        )
        parser.add_argument(
            "--scores-input", type=Path, default=None,
            help="Precomputed docking-score manifest CSV (columns: "
                 "identifier, docking_file, pose, score_value). When given, "
                 "PDBQT files are never scanned for scores -- only "
                 "manifest-listed (identifier, pose) jobs are eligible, "
                 "and each selected job's docking_file is resolved by "
                 "basename against the files discovered under -d/--docking.",
        )
        parser.add_argument(
            "--scores-output", type=Path, default=None,
            help="Docking-score selection/provenance audit CSV -- every "
                 "normalized score record surviving --pose restriction, "
                 "selected and rejected alike. Distinct from "
                 "--scores-input (a separate, generated file).",
        )
        parser.add_argument(
            "--score-cutoff", "--score-threshold", dest="score_cutoff",
            type=float, default=None,
            help="Absolute docking-score cutoff, in the selected engine's "
                 "own score units and direction (e.g. kcal/mol, "
                 "lower-is-better for Vina/Smina/AutoDock4/Glide; "
                 "unitless, higher-is-better for GOLD's fitness score or "
                 "GNINA's CNN scores -- see --engine and each engine's own "
                 "docs section for its ScoreDirection). Mutually exclusive "
                 "with --top-percent/--top-n.",
        )
        parser.add_argument(
            "--top-percent", type=float, default=None,
            help="Keep the best ceil(N * percent / 100) candidates ranked "
                 "by the selected engine's own docking score (direction "
                 "engine-dependent, see --score-cutoff), 0 < percent <= "
                 "100. Mutually exclusive with --score-cutoff/--top-n.",
        )
        parser.add_argument(
            "--top-n", type=int, default=None,
            help="Keep exactly the best N candidates ranked by the "
                 "selected engine's own docking score (direction "
                 "engine-dependent, see --score-cutoff; ties are not "
                 "expanded). Mutually exclusive with "
                 "--score-cutoff/--top-percent.",
        )
        parser.add_argument(
            "--selection-unit", choices=["compound", "pose"], default="compound",
            help="Whether an active score-selection policy (--score-cutoff/"
                 "--top-percent/--top-n) ranks whole compounds (each "
                 "represented by its single best-scoring eligible pose) or "
                 "every pose independently. Only affects behavior when a "
                 "policy is active. Default: compound.",
        )
        parser.add_argument(
            "--run-manifest", type=Path, default=None,
            help="Write a structured run_manifest.json (discovered/"
                 "eligible/selected/reconstruction/PLIP counts, chemistry-"
                 "basis distribution, failure-reason counts, stage "
                 "timings). Opt-in -- no new file is written unless this "
                 "is given.",
        )
        parser.add_argument(
            "--overwrite", action="store_true",
            help="Allow replacing an existing interactions CSV and/or its "
                 "companion summary CSV. Default: fail before writing "
                 "anything if either already exists.",
        )
        parser.add_argument(
            "--overwrite-manifest", action="store_true",
            help="Allow replacing a run_manifest.json that documents a "
                 "DIFFERENT run's outputs (issue #179). --overwrite does not "
                 "cover this: it replaces this run's own outputs, not another "
                 "run's provenance. Default: refuse before any work starts.",
        )
        parser.add_argument(
            "--quiet", action="store_true",
            help="Suppress INFO-level log messages. Warnings and errors "
                 "are still shown.",
        )

    def _fingerprint_command(self, subparsers):
        parser = subparsers.add_parser(
            "fingerprint",
            help="Build residue-interaction fingerprints from a finished interaction dataset.",
            description=(
                "Convert interactions.csv (+ its companion "
                "interactions.summary.csv) into deterministic, "
                "residue-level interaction fingerprints -- one per "
                "compound/pose, deduplicated by "
                "chain:residue:interaction_type. Does not re-run PLIP, "
                "PubChem, or reconstruction; this is a downstream "
                "analysis step over an already-finished dataset."
            ),
        )
        parser.add_argument(
            "-i", "--interactions", required=True, type=Path,
            help="Path to interactions.csv.",
        )
        parser.add_argument(
            "-s", "--summary", required=True, type=Path,
            help="Path to the companion interactions.summary.csv.",
        )
        parser.add_argument(
            "-o", "--output", required=True, type=Path,
            help="Sparse fingerprint CSV output path.",
        )
        parser.add_argument(
            "--matrix", type=Path, default=None,
            help="Optional dense binary feature-matrix CSV output path.",
        )
        parser.add_argument(
            "--reference-id", default=None,
            help="Reference compound identifier, for --comparison. Must "
                 "be given together with --reference-pose and --comparison.",
        )
        parser.add_argument(
            "--reference-pose", type=int, default=None,
            help="Reference compound pose, for --comparison.",
        )
        parser.add_argument(
            "--comparison", type=Path, default=None,
            help="Reference-comparison CSV output path: every valid "
                 "fingerprint's Jaccard similarity against the selected "
                 "reference.",
        )
        parser.add_argument(
            "--pairwise", type=Path, default=None,
            help="Optional all-vs-all Jaccard similarity matrix CSV. "
                 "O(n^2) -- explicit opt-in, not run automatically.",
        )
        parser.add_argument(
            "--screening", type=Path, default=None,
            help="Compact reference-retention screening CSV (scalar "
                 "counts/fractions only -- exact-feature, residue, and "
                 "per-interaction-type retention against the selected "
                 "reference). Requires --reference-id/--reference-pose.",
        )
        parser.add_argument(
            "--retention-detail", type=Path, default=None,
            help="Detailed reference-retention CSV: the same rows as "
                 "--screening plus the shared/lost/gained feature and "
                 "residue lists explaining each comparison. Requires "
                 "--reference-id/--reference-pose.",
        )
        parser.add_argument(
            "--feature-schema-input", type=Path, default=None,
            help="Apply an existing, frozen feature-schema CSV (from a "
                 "previous --feature-schema-output) as --matrix's column "
                 "vocabulary (FIXED feature-space mode), instead of the "
                 "default OBSERVED vocabulary derived from this dataset. "
                 "A schema feature absent from this dataset still gets an "
                 "explicit zero-valued column; a feature observed in this "
                 "dataset but outside the schema is excluded from the "
                 "matrix (never silently added) and logged. Requires "
                 "--matrix. Mutually exclusive with --feature-schema-output.",
        )
        parser.add_argument(
            "--feature-schema-output", type=Path, default=None,
            help="Derive this run's OBSERVED feature vocabulary and save "
                 "it as a feature-schema CSV, reusable later via "
                 "--feature-schema-input against a different dataset (e.g. "
                 "a validation/external set) for a stable, comparable "
                 "feature space. Requires --matrix. Mutually exclusive "
                 "with --feature-schema-input.",
        )
        parser.add_argument(
            "--summary-bundle", type=Path, default=None,
            help="Directory to write a generic, study-agnostic descriptive "
                 "analysis bundle: fingerprint_summary.csv, "
                 "feature_prevalence.csv, residue_prevalence.csv, "
                 "interaction_type_prevalence.csv. Computed entirely from "
                 "already-built fingerprints -- never hard-codes any "
                 "residue or biological interpretation. Pairwise "
                 "similarity summary statistics are computed in memory for "
                 "fingerprint_summary.csv without requiring the separate, "
                 "O(n^2) --pairwise dense CSV to be written.",
        )
        parser.add_argument(
            "--run-manifest", type=Path, default=None,
            help="Write a structured run_manifest.json (fingerprint counts, "
                 "feature-policy/schema provenance, stage timings). Opt-in "
                 "-- no new file is written unless this is given.",
        )
        self._add_feature_policy_arguments(parser)
        self._add_requirement_arguments(parser)
        parser.add_argument(
            "--overwrite", action="store_true",
            help="Allow replacing existing output files. Default: fail "
                 "before writing anything if any requested output already "
                 "exists. Never permits two requested outputs to target "
                 "the same path -- that always fails, regardless of this "
                 "flag.",
        )
        parser.add_argument(
            "--quiet", action="store_true",
            help="Suppress INFO-level log messages. Warnings and errors "
                 "are still shown.",
        )

    def _export_dataset_command(self, subparsers):
        parser = subparsers.add_parser(
            "export-dataset",
            help="Export a finished interaction dataset as a model-ready bundle "
                 "(labels, feature matrices, pharmacophore points, dataset card).",
            description=(
                "DD-362: join what earlier commands already wrote into one "
                "directory a model builder can load directly: compounds.csv "
                "(one row per compound/pose, with docking score and, when "
                "activity files are given, the activity label), a binary and a "
                "geometry-graded interaction-feature matrix on one column "
                "schema, typed 3D pharmacophore points, a manifest and a "
                "dataset card. Does not re-run docking or PLIP, and trains "
                "nothing."
            ),
        )
        parser.add_argument(
            "--config", type=Path, default=None,
            help="DD-404: a model_dataset.yaml (see templates/model_dataset.yaml) "
                 "takes the run from the input files to the dataset: it docks "
                 "(or reads a finished run), optionally simulates the top "
                 "compounds, then exports. Only --overwrite (dock again) and "
                 "--quiet go with it. DD-402: an older export_dataset.yaml (an 'export_dataset:' "
                 "block whose keys are these flags) is still read, and a flag "
                 "typed here wins over it.",
        )
        parser.add_argument(
            "--write-template", type=Path, default=None, metavar="PATH",
            help="DD-404: write a copy of the shipped model_dataset.yaml to PATH "
                 "(e.g. model_dataset.yaml) to edit, and exit. --overwrite "
                 "replaces an existing file.",
        )
        parser.add_argument(
            "-i", "--interactions", type=Path, default=None,
            help="Path to interactions.csv (required, here or in --config). Its "
                 "companions are found next to it: '<name>.summary.csv' "
                 "(required) and '<name>.coordinates.csv' (used for "
                 "pharmacophore points when present).",
        )
        parser.add_argument(
            "-o", "--output", type=Path, default=None,
            help="Directory to write the bundle into (required, here or in --config).",
        )
        parser.add_argument(
            "--actives", type=Path, default=None,
            help="Activity metadata CSV for active compounds (e.g. "
                 "'*_chembl_metadata.csv' from `dock2md chembl retrieve`, or a "
                 "custom assay CSV). Joined exactly on compound identifier "
                 "(auto-detects 'molecule_chembl_id' then 'identifier', or pass "
                 "--label-id-column).",
        )
        parser.add_argument(
            "--inactives", type=Path, default=None,
            help="Activity metadata CSV for inactive compounds (e.g. "
                 "'*_chembl_inactives_metadata.csv' from `dock2md chembl retrieve`, "
                 "or a custom CSV). A compound in both files is labelled 'conflict'.",
        )
        parser.add_argument(
            "--label-id-column", type=str, default=None,
            help="Column in --actives / --inactives holding compound identifiers "
                 "(default: auto-detect 'molecule_chembl_id', then 'identifier'). "
                 "Use for non-ChEMBL assay or benchmark label CSVs.",
        )
        parser.add_argument(
            "--feature-schema-input", type=Path, default=None,
            help="Use an existing feature-schema CSV (this command's own "
                 "feature_schema.csv from another dataset, or `fingerprint "
                 "--feature-schema-output`) as the matrix columns, so two "
                 "datasets share one column set. A schema feature absent "
                 "here is an all-zero column; a feature observed here but "
                 "outside the schema is left out and reported.",
        )
        parser.add_argument(
            "--md-runs", type=Path, default=None,
            help="DD-384: join MD interaction occupancy. A CSV with columns "
                 "identifier,pose,workspace: one row per `dock2md md run` "
                 "workspace (or replica folder) that simulated that docked "
                 "pose; relative paths are read from the CSV's folder. "
                 "Writes md_occupancy.csv and features_md_occupancy.csv. The "
                 "mapping is yours; it is refused where the workspace "
                 "contradicts it. DD-401: or a FOLDER of MD runs (e.g. an `md "
                 "batch` output): each run is matched to its docked pose by the "
                 "SHA-256 of the complex it started from against the docking "
                 "run's kept complexes/, and the mapping is written as "
                 "md_runs_resolved.csv.",
        )
        parser.add_argument(
            "--pharmacophore", action="store_true", default=None,
            help="DD-385 (experimental; DD-424/EV-BENCH-272): also write "
                 "pharmacophore.json (a Pharmit query of consensus features from "
                 "pose 1 of the actives, or of every compound when no activity "
                 "file is given) and pharmacophore_features.csv. Needs "
                 "interaction coordinates.",
        )
        parser.add_argument(
            "--pharmacophore-min-support", type=float, default=None,
            help="Share of the compounds a feature must be found in to be "
                 "written (default 0.5).",
        )
        parser.add_argument(
            "--pharmacophore-max-enabled", type=int, default=None,
            help="How many of the best-supported features are switched on in "
                 "pharmacophore.json; the rest are written switched off "
                 "(default 5). Pharmit requires every switched-on feature "
                 "to match.",
        )
        parser.add_argument(
            "--overwrite", action="store_true",
            help="Allow replacing existing files in the output directory. "
                 "Default: fail before writing anything if any of them "
                 "already exists.",
        )
        parser.add_argument(
            "--quiet", action="store_true",
            help="Suppress INFO-level log messages. Warnings and errors "
                 "are still shown.",
        )

    def _screen_command(self, subparsers):
        parser = subparsers.add_parser(
            "screen",
            help="Run the full docking -> interactions -> fingerprint -> retention screening workflow.",
            description=(
                "Orchestrates the existing `interactions` and "
                "`fingerprint` engines behind one command: reconstruct "
                "+ analyze with PLIP, then build fingerprints and "
                "compare every compound/pose against one explicitly "
                "selected reference. Writes a fixed set of files into "
                "one output directory -- interactions.csv, "
                "interactions.summary.csv, fingerprints.csv, "
                "comparison.csv, screening.csv, retention_detail.csv. "
                "Introduces no new scientific calculation: everything "
                "here is exactly what `interactions`/`fingerprint` "
                "already compute. Does not generate the dense feature "
                "matrix or the O(n^2) pairwise similarity matrix -- run "
                "`fingerprint` directly for those."
            ),
        )
        parser.add_argument(
            "-r", "--receptor", required=True, type=Path,
            help="Receptor structure (PDB) the docking poses are analysed against.",
        )
        parser.add_argument(
            "-d", "--docking", required=True, type=Path,
            help="A single docking-output file matching --engine's format, or a directory of them.",
        )
        parser.add_argument(
            "-l", "--ligand", type=Path, default=None,
            help="Reference ligand for a single docking file.",
        )
        parser.add_argument(
            "--ligand-dir", type=Path, default=None,
            help="Directory of reference ligands, matched by identifier "
                 "(same matching used by `batch`/`interactions`), for a "
                 "docking directory.",
        )
        parser.add_argument(
            "--pose", default="1",
            help="Pose(s) to use from each docking output, 1-based: a number, a range or a comma list (for example 1, 1-3, 1,3-5). Default: 1.",
        )
        parser.add_argument(
            "--mode", choices=["auto", "md", "visualization"], default="md",
            help="Reconstruction mode -- identical policy to `interactions`: "
                 "only 'md' is accepted (default). Both 'auto' and "
                 "'visualization' are rejected with an explanatory error "
                 "(chemistry-sensitive PLIP interactions were empirically "
                 "found to differ under visualization-mode reconstruction). "
                 "Use `build`/`batch` for visualization or auto-mode "
                 "structural inspection instead.",
        )
        parser.add_argument(
            "--engine", choices=SUPPORTED_ENGINES, default="vina",
            help="Docking-output format to read (identical semantics to "
                 "`interactions --engine`). Never auto-detected.",
        )
        parser.add_argument(
            "--gnina-score", choices=GNINA_SCORE_CHOICES, default="cnnscore",
            help="Only used with --engine gnina (identical semantics to "
                 "`interactions --gnina-score`).",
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
        parser.add_argument(
            "--fetch-pubchem", action="store_true",
            help="Allow PubChem retrieval for compounds with no local "
                 "reference ligand match (identical semantics to "
                 "`interactions --fetch-pubchem`).",
        )
        parser.add_argument(
            "--identifier-source", choices=["auto", "pubchem"], default="auto",
            help="Whether a bare numeric docking identifier may be treated "
                 "as a PubChem CID (identical semantics to `interactions "
                 "--identifier-source`).",
        )
        parser.add_argument(
            "--reference-id", required=True,
            help="Reference compound identifier for retention screening. "
                 "Required -- a reference is never auto-selected.",
        )
        parser.add_argument(
            "--reference-pose", required=True, type=int,
            help="Reference compound pose for retention screening. "
                 "Required -- a reference is never auto-selected.",
        )
        parser.add_argument(
            "-o", "--output", required=True, type=Path,
            help="Output directory. Writes interactions.csv, "
                 "interactions.summary.csv, fingerprints.csv, "
                 "comparison.csv, screening.csv, retention_detail.csv "
                 "inside it.",
        )
        parser.add_argument(
            "--keep-complexes", action="store_true",
            help="Permanently save each reconstructed complex PDB under "
                 "<output>/complexes/. Default: transient, nothing kept.",
        )
        parser.add_argument(
            "--keep-plip-output", action="store_true",
            help="Permanently save PLIP's own generated artifacts under "
                 "<output>/plip_output/<identifier>_pose<N>/. Default: "
                 "transient, nothing kept.",
        )
        parser.add_argument(
            "--scores-input", type=Path, default=None,
            help="Precomputed docking-score manifest CSV (identical "
                 "semantics to `interactions --scores-input`).",
        )
        parser.add_argument(
            "--scores-output", action="store_true",
            help="Write the docking-score selection/provenance audit CSV "
                 "to <output>/docking_scores.csv. Default: not written.",
        )
        parser.add_argument(
            "--score-cutoff", "--score-threshold", dest="score_cutoff",
            type=float, default=None,
            help="Absolute docking-score cutoff (identical semantics to "
                 "`interactions --score-cutoff`). Mutually exclusive with "
                 "--top-percent/--top-n.",
        )
        parser.add_argument(
            "--top-percent", type=float, default=None,
            help="Keep the best ceil(N * percent / 100) candidates "
                 "(identical semantics to `interactions --top-percent`).",
        )
        parser.add_argument(
            "--top-n", type=int, default=None,
            help="Keep exactly the best N candidates (identical semantics "
                 "to `interactions --top-n`).",
        )
        parser.add_argument(
            "--selection-unit", choices=["compound", "pose"], default="compound",
            help="compound (default) or pose -- identical semantics to "
                 "`interactions --selection-unit`.",
        )
        self._add_feature_policy_arguments(parser)
        self._add_requirement_arguments(parser)
        parser.add_argument(
            "--feature-schema-input", type=Path, default=None,
            help="Apply an existing, frozen feature-schema CSV (identical "
                 "semantics to `fingerprint --feature-schema-input`). Note: "
                 "screen does not write a dense matrix itself, so this only "
                 "affects a --feature-schema-output written by this same run.",
        )
        parser.add_argument(
            "--feature-schema-output", action="store_true",
            help="Write this run's observed feature-schema CSV to "
                 "<output>/feature_schema.csv, reusable later via "
                 "--feature-schema-input. Default: not written.",
        )
        parser.add_argument(
            "--summary-bundle", action="store_true",
            help="Write the generic fingerprint analysis bundle "
                 "(fingerprint_summary.csv, feature_prevalence.csv, "
                 "residue_prevalence.csv, interaction_type_prevalence.csv) "
                 "to <output>/summary/. Default: not written.",
        )
        parser.add_argument(
            "--run-manifest", action="store_true",
            help="Write a structured run_manifest.json to "
                 "<output>/run_manifest.json, combining both stages' "
                 "provenance (discovered/eligible/selected/reconstruction/"
                 "PLIP counts, fingerprint/schema provenance, stage "
                 "timings). Default: not written.",
        )
        parser.add_argument(
            "--overwrite", action="store_true",
            help="Allow replacing existing screen-owned output files. "
                 "Default: fail before any processing starts if any "
                 "output already exists. Never permits two output roles "
                 "to collide -- that always fails regardless of this flag.",
        )
        parser.add_argument(
            "--quiet", action="store_true",
            help="Suppress INFO-level log messages. Warnings and errors "
                 "are still shown.",
        )
    def _run_interactions(self, args: argparse.Namespace) -> int:
        if args.config is not None:
            return self._run_interactions_config(args)

        if args.output is None:
            self.parser.error("--output is required unless --config is given.")
        _input_modes = [
            m for m in (args.docking, args.complex_dir, args.interactions_csv_input) if m
        ]
        if len(_input_modes) != 1:
            self.parser.error(
                "exactly one of --docking/--complex-dir/--interactions-csv-input "
                "is required unless --config supplies one."
            )
        if args.docking is not None and args.receptor is None:
            self.parser.error("--receptor is required when --docking is given.")
        if args.ligand_resname is not None and args.complex_dir is None:
            self.parser.error("--ligand-resname applies only with --complex-dir.")

        config = InteractionsConfig(
            receptor=args.receptor,
            docking=args.docking,
            complex_directory=args.complex_dir,
            complex_ligand_resname=args.ligand_resname,
            interactions_csv_input=args.interactions_csv_input,
            csv_output=args.output,
            ligand=args.ligand,
            ligand_dir=args.ligand_dir,
            poses=args.pose,
            mode=args.mode,
            include_hetatm=args.include_hetatm,
            validate=not args.no_validate,
            fetch_pubchem=args.fetch_pubchem,
            identifier_source=args.identifier_source,
            keep_complexes=args.keep_complexes,
            keep_plip_output=args.keep_plip_output,
            scores_input=args.scores_input,
            scores_output=args.scores_output,
            score_cutoff=args.score_cutoff,
            top_percent=args.top_percent,
            top_n=args.top_n,
            selection_unit=args.selection_unit,
            run_manifest=args.run_manifest,
            overwrite=args.overwrite,
            overwrite_manifest=args.overwrite_manifest,
            quiet=args.quiet,
            engine=args.engine,
            gnina_score=args.gnina_score,
        )
        InteractionsEngine(config).run()
        return 0

    def _run_interactions_config(self, args: argparse.Namespace) -> int:
        """
        `dock2md interactions --config workflow.yaml` -- the minimal
        existing-docking-analysis workflow (DD-053 Part A). v1/minimum-
        architecture scope: the YAML supplies every field except
        --overwrite/--quiet; unlike `run --config`, there is no
        per-scalar CLI > YAML override merge yet (a natural future
        enhancement, not required here).
        """

        from ..analysis_workflow_config import (
            AnalysisWorkflowConfigError, load_existing_docking_config,
        )

        ignored = self._interactions_flags_ignored_by_config(args)
        if ignored:
            self.parser.error(
                f"interactions --config: {', '.join(ignored)} would be ignored (the YAML "
                "supplies every field except --overwrite, --overwrite-manifest and --quiet), "
                "so the run would not do what the command line says. Set the value in the "
                "YAML, or drop the flag."
            )

        try:
            workflow = load_existing_docking_config(
                args.config,
                cli_overrides={"overwrite": args.overwrite, "quiet": args.quiet,
                               "overwrite_manifest": args.overwrite_manifest},
            )
        except AnalysisWorkflowConfigError as exc:
            self.parser.error(f"existing-docking config: {exc}")
            return 2  # unreachable (parser.error exits), kept for clarity

        if getattr(workflow, "ranking_spec", None) is not None and not args.quiet:
            from ..ranking import describe_ranking_recipe
            print(describe_ranking_recipe(workflow.ranking_spec))
        InteractionsEngine(workflow.interactions_config, workflow=workflow).run()
        return 0

    _INTERACTIONS_CONFIG_HONOURED = frozenset({
        "command", "config", "overwrite", "quiet", "overwrite_manifest",
    })

    def _interactions_flags_ignored_by_config(self, args: argparse.Namespace) -> list:
        """
        F-Y2: the flags given alongside `interactions --config` that the config path does not read.
        Dropping `-o other.csv`, `--run-manifest`, `--pose`, `--engine` or `--include-hetatm` without
        a word writes the result somewhere the user did not ask for, or analyses other poses than the
        ones asked for.

        A flag counts as given when it is PRESENT on the command line, not when its value differs from
        the parser's default: the config path reads the YAML, never the parser defaults, so
        `--engine vina` over a YAML that says `engine: gnina` is ignored all the same. Presence is
        found by re-parsing the original arguments (`args.raw_argv`, kept by `parse`) with every
        interactions flag's default swapped for a sentinel.
        """

        interactions_parser = self.parser._subparsers._group_actions[0].choices["interactions"]
        actions = [
            action for action in interactions_parser._actions
            if action.option_strings and action.dest not in self._INTERACTIONS_CONFIG_HONOURED
            and action.dest != "help"
        ]
        unset = object()
        saved = [action.default for action in actions]
        try:
            for action in actions:
                action.default = unset
            parsed = self.parser.parse_args(list(args.raw_argv))
        finally:
            for action, default in zip(actions, saved):
                action.default = default
        return sorted(
            max(action.option_strings, key=len)
            for action in actions if getattr(parsed, action.dest, unset) is not unset
        )

    @staticmethod
    def _resolve_feature_policy_from_args(args: argparse.Namespace):
        return resolve_feature_policy(
            include_types=frozenset(args.interaction_types) if args.interaction_types else None,
            exclude_types=frozenset(args.exclude_interaction_types) if args.exclude_interaction_types else None,
            include_residues=frozenset(args.residues) if args.residues else None,
            exclude_residues=frozenset(args.exclude_residues) if args.exclude_residues else None,
        )

    @staticmethod
    def _resolve_feature_requirement_from_args(args: argparse.Namespace):
        return resolve_feature_requirement(
            require_features=frozenset(args.require_features) if args.require_features else None,
            require_mode=args.require_mode,
        )

    def _run_fingerprint(self, args: argparse.Namespace) -> int:
        config = FingerprintConfig(
            interactions_csv=args.interactions,
            summary_csv=args.summary,
            output=args.output,
            matrix=args.matrix,
            reference_id=args.reference_id,
            reference_pose=args.reference_pose,
            comparison=args.comparison,
            pairwise=args.pairwise,
            screening=args.screening,
            retention_detail=args.retention_detail,
            feature_schema_input=args.feature_schema_input,
            feature_schema_output=args.feature_schema_output,
            summary_bundle=args.summary_bundle,
            run_manifest=args.run_manifest,
            feature_policy=self._resolve_feature_policy_from_args(args),
            requirement=self._resolve_feature_requirement_from_args(args),
            overwrite=args.overwrite,
            quiet=args.quiet,
        )
        FingerprintEngine(config).run()
        return 0

    def _run_export_dataset(self, args: argparse.Namespace) -> int:
        from ..exceptions import ModelDatasetError
        from ..export_dataset_config import KEYS, load_export_dataset_config, merge_with_flags
        from ..model_dataset import export_model_dataset

        if args.write_template is not None:
            return _write_model_dataset_template(args.write_template, args.overwrite)
        flags = {key: getattr(args, key) for key in KEYS}
        if args.config is not None and _is_model_dataset_template(args.config):
            return self._run_model_dataset_template(args, flags)
        # DD-402: the file supplies what the command line leaves out; a typed
        # flag (not None) wins. Defaults apply only after both were read.
        options = merge_with_flags(load_export_dataset_config(args.config) if args.config else {}, flags)
        missing = [f"--{key}" for key in ("interactions", "output") if options.get(key) is None]
        if missing:
            raise ModelDatasetError(
                f"export-dataset needs {' and '.join(missing)}, on the command line or in --config."
            )
        result = export_model_dataset(
            options["interactions"],
            options["output"],
            actives=options.get("actives"),
            inactives=options.get("inactives"),
            label_id_column=options.get("label_id_column"),
            feature_schema_input=options.get("feature_schema_input"),
            overwrite=args.overwrite,
            md_runs=options.get("md_runs"),
            pharmacophore=bool(options.get("pharmacophore", False)),
            pharmacophore_min_support=options.get("pharmacophore_min_support", 0.5),
            pharmacophore_max_enabled=options.get("pharmacophore_max_enabled", 5),
            config_file=args.config,
        )
        _print_export_summary(result)
        return 0

    def _run_model_dataset_template(self, args: argparse.Namespace, flags: dict) -> int:
        """DD-404: `export-dataset --config model_dataset.yaml`, docking to dataset."""

        from ..exceptions import ModelDatasetError
        from ..model_dataset_template import load_model_dataset_config, run_model_dataset

        typed = sorted(f"--{key.replace('_', '-')}" for key, value in flags.items() if value is not None)
        if typed:
            raise ModelDatasetError(
                f"{typed} cannot be combined with a model_dataset.yaml; set them in the file "
                "(the dataset: block, or docking/md_simulation). Only --overwrite and --quiet go with it."
            )
        plan = load_model_dataset_config(args.config)
        result = run_model_dataset(plan, overwrite=args.overwrite)
        _print_export_summary(result)
        return 0

    def _run_screen(self, args: argparse.Namespace) -> int:
        config = ScreenConfig(
            receptor=args.receptor,
            docking=args.docking,
            output_directory=args.output,
            reference_id=args.reference_id,
            reference_pose=args.reference_pose,
            ligand=args.ligand,
            ligand_dir=args.ligand_dir,
            poses=args.pose,
            mode=args.mode,
            include_hetatm=args.include_hetatm,
            validate=not args.no_validate,
            fetch_pubchem=args.fetch_pubchem,
            identifier_source=args.identifier_source,
            keep_complexes=args.keep_complexes,
            keep_plip_output=args.keep_plip_output,
            scores_input=args.scores_input,
            scores_output=args.scores_output,
            score_cutoff=args.score_cutoff,
            top_percent=args.top_percent,
            top_n=args.top_n,
            selection_unit=args.selection_unit,
            feature_policy=self._resolve_feature_policy_from_args(args),
            requirement=self._resolve_feature_requirement_from_args(args),
            feature_schema_input=args.feature_schema_input,
            feature_schema_output=args.feature_schema_output,
            summary_bundle=args.summary_bundle,
            run_manifest=args.run_manifest,
            overwrite=args.overwrite,
            quiet=args.quiet,
            engine=args.engine,
            gnina_score=args.gnina_score,
        )
        result = ScreenEngine(config).run()

        print(f"Output directory:            {result.output_directory}")
        print(f"Reference:                   {result.reference_id} (pose {result.reference_pose})")
        print(f"Discovered compound/pose jobs: {result.discovered_jobs}")
        print(f"Successful:                  {result.successful_jobs}")
        print(f"Zero-interaction:            {result.zero_interaction_jobs}")
        print(f"Failed:                      {result.failed_jobs}")
        print(f"Normalized interaction rows: {result.normalized_interaction_rows}")
        print(f"Fingerprints:                {result.fingerprint_count}")
        print(f"Screening rows:              {result.screening_row_count}")

        return 0


def _is_model_dataset_template(path: Path) -> bool:
    """DD-404: a `model_dataset:` file, told apart from a DD-402 `export_dataset:` one."""

    import yaml

    from ..model_dataset_template import is_model_dataset_document

    try:
        document = yaml.safe_load(Path(path).read_text(encoding="utf-8"))
    except (OSError, UnicodeDecodeError, yaml.YAMLError):
        return False                  # the DD-402 loader reports it
    return is_model_dataset_document(document)


def _print_export_summary(result) -> None:
    print(f"Model-ready dataset written to {result.output_directory}")
    print(f"  compound/pose rows:   {result.compounds}")
    print(f"  rows in the matrices: {result.in_matrix}")
    print(f"  feature columns:      {result.features}")
    if result.labelled is not None:
        print(f"  identifiers labelled: {result.labelled}")
    if result.points is None:
        print("  pharmacophore points: not written (no interactions.coordinates.csv)")
    else:
        print(f"  pharmacophore points: {result.points}")
    if result.md_simulated is not None:
        print(f"  MD-simulated poses:   {result.md_simulated}")
    if result.pharmacophore_features is not None:
        print(
            f"  pharmacophore query:  {result.pharmacophore_features} feature(s), "
            f"{result.pharmacophore_enabled} switched on"
        )
    print(f"  read {result.files['card'].name} before using the data")



def _write_model_dataset_template(target: Path, overwrite: bool) -> int:
    """DD-404: the shipped model_dataset.yaml, copied for editing."""

    import importlib.resources

    from ..exceptions import ModelDatasetError

    target = Path(target)
    if target.exists() and not overwrite:
        raise ModelDatasetError(f"'{target}' already exists.", fix_suggestion="Pass --overwrite to replace it.")
    text = importlib.resources.files("dock2md").joinpath("templates", "model_dataset.yaml").read_text(
        encoding="utf-8")
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text(text, encoding="utf-8")
    print(f"Wrote {target}. Edit it, then run: dock2md export-dataset --config {target}")
    return 0
