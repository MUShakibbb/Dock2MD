"""Part of the dock2md CLI -- see cli/__init__.py."""

from __future__ import annotations

import argparse
import logging
import shutil
import sys
import tempfile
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
from ..fingerprint import FeaturePolicy
from ..fingerprint_dataset import (
    build_fingerprints,
    read_interaction_rows,
    read_summary_rows,
)
from ..interaction_dataset import InteractionDatasetWriter
from ..interaction_profile import write_interaction_profile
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


class _ReconstructionMixin:
    def _build_command(self, subparsers):
        parser = subparsers.add_parser("build", help="Generate one protein–ligand complex.")
        parser.add_argument(
            "-r", "--receptor", required=True, type=Path,
            help="Receptor structure (PDB) the docked ligand pose is combined with.",
        )
        parser.add_argument(
            "-d", "--docking", required=True, type=Path,
            help="A single docking-output pose FILE (e.g. one Vina/GNINA "
                 "PDBQT) -- not a directory. For a whole directory of "
                 "docking outputs, use `batch`'s -d/--docking-dir instead.",
        )
        parser.add_argument(
            "-l", "--ligand", type=Path, default=None,
            help="Reference ligand (SDF/MOL2) supplying trustworthy "
                 "chemistry for MD mode. With --mode md and no -l, the "
                 "compound's own <ID>.sdf/.mol2 beside the docking file or in "
                 "its chemistry/ folder (what `dock` writes) is used; without "
                 "either, md refuses. "
                 "Without -l, --mode auto falls back to visualization mode.",
        )
        parser.add_argument(
            "--pose", default="1",
            help="Pose(s) to use from each docking output, 1-based: a number, a range or a comma list (for example 1, 1-3, 1,3-5). Default: 1.",
        )
        parser.add_argument(
            "-o", "--output", default=Path("."), type=Path,
            help="Output directory for the reconstructed complex. Default: "
                 "the current directory.",
        )
        parser.add_argument(
            "--mode", choices=["auto", "md", "visualization"], default="auto",
            help="'md': reference-ligand-based reconstruction with preserved "
                 "ligand chemistry and optimized explicit hydrogens. "
                 "'visualization': heavy-atom docking-pose reconstruction for "
                 "structural inspection, no reference ligand required. "
                 "'auto' (default): md if a ligand was given, visualization "
                 "otherwise.",
        )
        parser.add_argument(
            "--engine", choices=POSE_SOURCE_ENGINES, default="vina",
            help="Docking-output format to read. 'vina' (default): "
                 "Vina-compatible PDBQT. 'rdock': rDock/rxDock multi-record "
                 "SD/SDF output -- see docs/USAGE.md for its native-"
                 "chemistry and scope limitations. 'smina'/'gnina': "
                 "Smina/GNINA PDBQT output (same atom grammar as Vina). "
                 "'glide': Schrodinger Glide _pv.maegz pose-viewer output -- "
                 "NOT supported by `build` (it is always a multi-compound "
                 "container, never one named compound; use `interactions`/"
                 "`screen` instead, see docs/USAGE.md). 'autodock4': AutoDock4 "
                 ".dlg output -- each of the N independent GA runs is a pose, "
                 "ranked by Estimated Free Energy of Binding (raw run order is "
                 "not rank order); PDBQT chemistry is untrusted, same as Vina. "
                 "'gold': CCDC GOLD gold_soln_*.sdf output -- one pose per "
                 "physical file, scoring function discovered automatically "
                 "from each file's own Gold.<X>.Fitness tag (never assumed "
                 "ChemPLP); native SDF chemistry trusted. 'generic' (DD-102): "
                 "a pose with NO docking-engine provenance at all -- a "
                 "co-crystallized ligand, a PyMOL/ChimeraX/MOE/Maestro "
                 "export, an MD-snapshot ligand, a manually edited pose. "
                 "Accepts .pdb (always coordinates-only -- pass -l/--ligand "
                 "for chemistry) or .sdf/.mol2 (used directly if the file "
                 "declares real bonds, otherwise same as .pdb). Only pose 1 "
                 "is supported -- 'generic' is only valid for `build`/`batch`, "
                 "not `interactions`/`screen`/`rank`/`dock` (a generic pose "
                 "has no score to rank or gate on). Never auto-detected.",
        )
        parser.add_argument(
            "--gnina-score", choices=GNINA_SCORE_CHOICES, default="cnnscore",
            help="Only used with --engine gnina: which of GNINA's three "
                 "real score terms Dock2MD ranks/selects on. 'cnnscore' "
                 "(default) matches GNINA's own default pose ordering. "
                 "The other two terms are still preserved per-candidate "
                 "in --scores-output's raw_scores column.",
        )
        parser.add_argument(
            "--ligand-resname", default=None,
            help="Only used with --engine generic's .pdb pose path: "
                 "override the auto-detected ligand residue. Default: "
                 "auto-detect (the complex's one non-water, non-standard-"
                 "residue, non-BioLiP-artifact HETATM residue, if exactly "
                 "one exists). Required when detection finds none or more "
                 "than one candidate. IMPORTANT: if the intended ligand is "
                 "itself in PLIP's biolip_list (a real case -- e.g. folic "
                 "acid is both a common crystallization additive elsewhere "
                 "AND a genuine validation ligand in PDB 1RA2) it is "
                 "excluded outright and a bare resname will not match it "
                 "-- use the fully-qualified CHAIN:RESNAME:RESNUM form "
                 "instead (e.g. 'A:FOL:161'), which bypasses that exclusion "
                 "as a deliberate override. Same override mechanism "
                 "--autobox-receptor-ligand already uses.",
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
            "--overwrite", action="store_true",
            help="Replace an existing output file instead of refusing to run.",
        )
        parser.add_argument(
            "--no-validate", action="store_true",
            help="Skip complex validation after reconstruction. NOT "
                 "recommended for normal MD-complex generation -- intended "
                 "for debugging and advanced workflows only.",
        )
        parser.add_argument(
            "--quiet", action="store_true",
            help="Suppress INFO-level log messages. Warnings and errors "
                 "are still shown.",
        )

    def _prepare_complex_command(self, subparsers):
        parser = subparsers.add_parser(
            "prepare-complex",
            help="Restore ligand chemistry onto an existing protein-ligand complex.",
            description=(
                "Restores trustworthy ligand chemistry (bond order, aromaticity, "
                "explicit hydrogens) onto an existing protein-ligand complex's own "
                "real coordinates, from a reference ligand file -- for complexes "
                "that already have a correct binding pose (a co-crystal structure, "
                "a manually built model, another tool's output) and only need "
                "chemically complete ligand chemistry, not pose reconstruction. "
                "Uses RDKit's AssignBondOrdersFromTemplate (the same mechanism "
                "'dock2md md run' already uses internally for its complex mode) "
                "-- NOT the AtomMapper reconciliation 'build' uses, and does not "
                "invoke or require a docking engine."
            ),
        )
        parser.add_argument(
            "-c", "--complex", required=True, type=Path,
            help="Existing protein-ligand complex PDB (protein + ligand in one file).",
        )
        parser.add_argument(
            "-l", "--reference-ligand", required=True, type=Path,
            help="Chemically complete reference ligand (SDF) -- same compound as "
                 "the complex's own ligand, supplies bond orders/formal charges.",
        )
        parser.add_argument(
            "-o", "--output", required=True, type=Path,
            help="Path to write the prepared, MD-standard complex PDB. "
                 "Unlike `build`/`batch`/`dock`, this always overwrites an "
                 "existing file at this path -- there is no --overwrite "
                 "flag and no refuse-by-default collision check.",
        )
        parser.add_argument(
            "--write-ligand", default=None, type=Path,
            help="Also write the reconstructed LIGAND on its own to this path "
                 "(.sdf recommended). The same molecule that goes into the "
                 "complex, for external parameterization -- so what you "
                 "parameterize and what you simulate cannot diverge.",
        )
        parser.add_argument(
            "--ligand-resname", default=None,
            help="The complex's ligand residue name. Default: auto-detected -- "
                 "the complex's one non-water, non-standard-residue HETATM "
                 "residue, if exactly one exists (waters/amino acids/common "
                 "metals/cofactors are excluded automatically). Required when "
                 "auto-detection finds none or more than one candidate, or when "
                 "the ligand is written as plain ATOM records instead of HETATM "
                 "(e.g. a CHARMM-GUI PDB Reader export, which auto-detection "
                 "does not scan for).",
        )

    def _batch_command(self, subparsers):
        parser = subparsers.add_parser("batch", help="Process an entire docking folder.")
        parser.add_argument(
            "-r", "--receptor", type=Path, default=None,
            help="Receptor file. If omitted, auto-discovered from --project-dir.",
        )
        parser.add_argument(
            "-d", "--docking-dir", type=Path, default=None,
            help="Directory of docking output files matching --engine's format "
                 "(PDBQT for 'vina', SD/SDF for 'rdock'). If omitted, "
                 "auto-discovered from --project-dir.",
        )
        parser.add_argument(
            "-l", "--ligand-dir", type=Path, default=None,
            help="Directory of reference ligand files named <ID>.sdf or "
                 "<ID>.mol2, matched to each docking file's identifier "
                 "(searched recursively). A single file is refused -- use "
                 "`build -l` for one compound. If omitted, auto-discovered "
                 "from --project-dir; with --mode md, each compound's own "
                 "<ID>.sdf/.mol2 beside its docking file or in its chemistry/ "
                 "folder (what `dock` writes) is used instead. `batch` exits 1 if it builds "
                 "nothing.",
        )
        parser.add_argument(
            "--project-dir", type=Path, default=None,
            help="Root directory to auto-discover the receptor / docking "
                 "directory / ligand directory from, for any of the three "
                 "not given explicitly.",
        )
        parser.add_argument(
            "--pose", default="1",
            help="Pose(s) to use from each docking output, 1-based: a number, a range or a comma list (for example 1, 1-3, 1,3-5). Default: 1.",
        )
        parser.add_argument(
            "-o", "--output", required=True, type=Path,
            help="Output directory for the reconstructed complexes (required).",
        )
        parser.add_argument(
            "--mode", choices=["auto", "md", "visualization"], default="auto",
            help="'md': reference-ligand-based reconstruction with preserved "
                 "ligand chemistry and optimized explicit hydrogens. "
                 "'visualization': heavy-atom docking-pose reconstruction for "
                 "structural inspection, no reference ligand required. "
                 "'auto' (default): decided per-compound from ligand "
                 "availability, applied uniformly across the batch.",
        )
        parser.add_argument(
            "--engine", choices=POSE_SOURCE_ENGINES, default="vina",
            help="Docking-output format to read. 'vina' (default): "
                 "Vina-compatible PDBQT. 'rdock': rDock/rxDock multi-record "
                 "SD/SDF output. 'smina'/'gnina': Smina/GNINA PDBQT output "
                 "(same atom grammar as Vina). 'glide': Schrodinger Glide "
                 "_pv.maegz pose-viewer output -- -d/--docking-dir may be a "
                 "single container file (the common real case) or a "
                 "directory of them; every compound inside is discovered "
                 "automatically. 'autodock4': AutoDock4 .dlg output -- each "
                 "of the N independent GA runs is a pose, ranked by "
                 "Estimated Free Energy of Binding. 'gold': CCDC GOLD "
                 "gold_soln_*.sdf output -- one pose per physical file, "
                 "scoring function discovered automatically from each "
                 "file's own Gold.<X>.Fitness tag. 'generic' (DD-102): "
                 "poses with no docking-engine provenance (co-crystallized "
                 "ligands, PyMOL/ChimeraX/MOE/Maestro exports, MD "
                 "snapshots) -- .pdb/.sdf/.mol2, only pose 1 per file, "
                 "`build`/`batch` only. Never auto-detected.",
        )
        parser.add_argument(
            "--gnina-score", choices=GNINA_SCORE_CHOICES, default="cnnscore",
            help="Only used with --engine gnina -- see `interactions "
                 "--help` for the full explanation.",
        )
        parser.add_argument(
            "--ligand-resname", default=None,
            help="Only used with --engine generic's .pdb pose path -- see "
                 "`build --help` for the full explanation (auto-detection, "
                 "the biolip_list/fully-qualified-override caveat).",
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
            "--overwrite", action="store_true",
            help="Replace existing output files instead of skipping them.",
        )
        parser.add_argument(
            "--no-validate", action="store_true",
            help="Skip complex validation after reconstruction. NOT "
                 "recommended for normal MD-complex generation -- intended "
                 "for debugging and advanced workflows only.",
        )
        parser.add_argument(
            "--quiet", action="store_true",
            help="Suppress INFO-level log messages. Warnings and errors "
                 "are still shown.",
        )

    def _box_command(self, subparsers):
        parser = subparsers.add_parser(
            "box",
            help="Compute a docking box from a complex's own co-crystallized ligand.",
            description=(
                "Auto-identify the receptor-embedded ligand in a bound "
                "complex (same detection used by `run`/`md run`/"
                "`prepare-complex`'s autobox_receptor mode -- HETATM scan, "
                "water/metal/BioLiP-artifact/covalent-link exclusion, loud "
                "ambiguity errors) and print the box its coordinates imply: "
                "center = per-axis extrema midpoint, size = extent + "
                "2*padding, matched against real Smina/Meeko autobox "
                "behavior. No files are written; this only prints numbers."
            ),
        )
        parser.add_argument(
            "--complex", dest="complex_path", required=True, type=Path,
            help="Bound complex PDB file (receptor + co-crystallized ligand).",
        )
        parser.add_argument(
            "--padding", "--box-padding", dest="padding", type=float,
            default=DEFAULT_AUTOBOX_PADDING,
            help=f"Padding added to each side of each axis, Angstrom "
                 f"(default {DEFAULT_AUTOBOX_PADDING}).",
        )
        parser.add_argument(
            "--ligand-resname", default=None,
            help="Disambiguate when more than one ligand candidate "
                 "survives auto-detection: a bare residue name (e.g. "
                 "'E20') or a fully-qualified CHAIN:RESNAME:RESNUM "
                 "(e.g. 'A:E20:604').",
        )
        parser.add_argument(
            "--format", choices=["plain", "vina", "json"], default="plain",
            help="Output format. 'plain': human-readable. 'vina': "
                 "Vina config-file syntax ('center_x = ...' etc, one per "
                 "line), pasteable directly into a --config file; the "
                 "exclusion audit trail goes to stderr so stdout stays a "
                 "clean config. 'json': machine-readable, audit trail "
                 "included as the 'audit' array.",
        )

    def _detect_ligand_command(self, subparsers):
        parser = subparsers.add_parser(
            "detect-ligand",
            help="Auto-identify a complex's own co-crystallized ligand.",
            description=(
                "Run the same receptor-embedded ligand detector `run`/"
                "`md run`/`prepare-complex`'s autobox_receptor mode uses "
                "(HETATM scan, water/metal/BioLiP-artifact/covalent-link "
                "exclusion) and print the selected residue plus every "
                "other HETATM group considered and why it was excluded. "
                "Zero or multiple surviving candidates is a loud error "
                "naming the choices, never a silent guess."
            ),
        )
        parser.add_argument("complex_path", type=Path, help="Bound complex PDB file.")
        parser.add_argument(
            "--ligand-resname", default=None,
            help="Disambiguate when more than one ligand candidate "
                 "survives auto-detection: a bare residue name (e.g. "
                 "'E20') or a fully-qualified CHAIN:RESNAME:RESNUM "
                 "(e.g. 'A:E20:604').",
        )

    def _compare_command(self, subparsers):
        parser = subparsers.add_parser(
            "compare",
            help="Compare two complexes using ligand RMSD.",
            description=(
                "Compute heavy-atom RMSD between the ligand in two "
                "finished complex PDB files -- e.g. Dock2MD's own "
                "output vs. a complex built by another pipeline for "
                "the same compound in the same binding pocket. The "
                "ligand residue in each file is auto-detected (the "
                "largest non-protein, non-solvent HETATM group). "
                "Comparison is always heavy-atom RMSD; hydrogens are "
                "not compared. Atoms are paired by name when every name "
                "matches, otherwise by connectivity perceived from the "
                "geometry (printed as 'method'); the value is not "
                "corrected for symmetry-equivalent atoms, so it is an "
                "upper bound for a symmetric ligand. For a "
                "symmetry-corrected value use `validate-docking`."
            ),
        )
        parser.add_argument("reference", type=Path, help="Reference complex PDB file.")
        parser.add_argument("target", type=Path, help="Target complex PDB file.")

    def _run_build(self, args: argparse.Namespace) -> int:
        config = BuildConfig(
            receptor=args.receptor,
            docking=args.docking,
            ligand=args.ligand,
            output_directory=args.output,
            poses=args.pose,
            mode=args.mode,
            include_hetatm=args.include_hetatm,
            overwrite=args.overwrite,
            validate=not args.no_validate,
            quiet=args.quiet,
            engine=args.engine,
            gnina_score=args.gnina_score,
            generic_ligand_resname=args.ligand_resname,
        )
        BuildEngine(config).run()
        return 0

    def _run_prepare_complex(self, args: argparse.Namespace) -> int:
        write_ligand = getattr(args, "write_ligand", None)
        if write_ligand is not None:
            from ..complex_preparation import _validate_reconstructed_ligand_suffix

            _validate_reconstructed_ligand_suffix(write_ligand)

        output_path = prepare_complex(
            complex_path=args.complex,
            reference_ligand_path=args.reference_ligand,
            output_path=args.output,
            ligand_resname=args.ligand_resname,
        )
        print(f"Prepared complex written to: {output_path}")

        if write_ligand is not None:
            from ..complex_preparation import (
                reconstruct_ligand,
                write_reconstructed_ligand,
            )

            ligand_path = write_reconstructed_ligand(
                reconstruct_ligand(
                    args.complex, args.reference_ligand, args.ligand_resname,
                ),
                write_ligand,
            )
            print(f"Reconstructed ligand written to: {ligand_path}")
        return 0

    def _reconstruct_ligand_command(self, subparsers):
        from ..complex_preparation import SUPPORTED_POSE_ENGINES

        parser = subparsers.add_parser(
            "reconstruct-ligand",
            help="Write the reconstructed LIGAND alone, for external "
                 "parameterization.",
            description=(
                "Restores trustworthy ligand chemistry (bond order, "
                "aromaticity, formal charge, explicit hydrogens) onto a "
                "real ligand pose -- either inside a complex PDB (`-c`) OR "
                "directly from a single- or multi-pose docking file (`-d` / "
                "`--pose-file`) without needing a protein receptor (DD-504) -- "
                "and writes the LIGAND BY ITSELF for external parameterization "
                "(CGenFF, CHARMM-GUI, ACPYPE, OpenFF servers, or outside MD "
                "workflows). Nothing is inferred from 3D geometry, so the "
                "protonation state is whatever the reference file declares."
            ),
        )
        source_group = parser.add_mutually_exclusive_group(required=True)
        source_group.add_argument(
            "-c", "--complex", type=Path, default=None,
            help="Protein-ligand complex PDB supplying the ligand's real pose.",
        )
        source_group.add_argument(
            "-d", "--docking", "--pose-file", dest="docking", type=Path, default=None,
            help="Single- or multi-pose docked ligand file (.pdbqt, .sdf/.sd, "
                 ".mol, .mol2, .pdb, .dlg) supplying pose coordinates directly "
                 "without needing a receptor complex (DD-504).",
        )
        parser.add_argument(
            "-l", "--reference-ligand", required=True, type=Path,
            help="Chemically complete reference ligand (.sdf/.mol/.mol2/.pdbqt) "
                 "-- supplies bond orders, formal charges, and stereochemistry.",
        )
        parser.add_argument(
            "-o", "--output", required=True, type=Path,
            help="Where to write the reconstructed ligand. Use .sdf "
                 "(recommended -- keeps bond orders and formal charges), "
                 ".mol, or .pdb for inspection only.",
        )
        parser.add_argument(
            "--pose", type=int, default=None,
            help="Only with -d/--docking/--pose-file: 1-based pose index to "
                 "reconstruct from a multi-pose file (default: 1).",
        )
        parser.add_argument(
            "--engine", choices=SUPPORTED_POSE_ENGINES, default=None,
            help="Only with -d/--docking/--pose-file: docking output format "
                 "parser (default: auto).",
        )
        parser.add_argument(
            "--ligand-resname", default=None,
            help="Only with -c/--complex: the complex's ligand residue name. "
                 "Default: auto-detected, same rule as `prepare-complex`.",
        )

    def _run_reconstruct_ligand(self, args: argparse.Namespace) -> int:
        from rdkit import Chem

        from ..complex_preparation import (
            ComplexPreparationError,
            _validate_reconstructed_ligand_suffix,
            count_poses_in_file,
            reconstruct_ligand,
            reconstruct_ligand_from_pose,
            write_reconstructed_ligand,
        )

        _validate_reconstructed_ligand_suffix(args.output)

        if args.complex is not None:
            if args.pose is not None:
                raise ComplexPreparationError(
                    "--pose applies only to -d/--docking/--pose-file inputs, not -c/--complex.",
                    expected="-d <pose_file> --pose <N> or omit --pose with -c <complex.pdb>",
                    found=f"-c {args.complex} --pose {args.pose}",
                    fix_suggestion="Omit --pose when reconstructing from a complex PDB, or pass the pose file via -d/--pose-file.",
                )
            if args.engine is not None:
                raise ComplexPreparationError(
                    "--engine applies only to -d/--docking/--pose-file inputs, not -c/--complex.",
                    expected="-d <pose_file> --engine <name> or omit --engine with -c <complex.pdb>",
                    found=f"-c {args.complex} --engine {args.engine}",
                    fix_suggestion="Omit --engine when reconstructing from a complex PDB.",
                )
            mol = reconstruct_ligand(
                args.complex, args.reference_ligand, args.ligand_resname,
            )
            pose_line = None
        else:
            if args.ligand_resname is not None:
                raise ComplexPreparationError(
                    "--ligand-resname applies only to -c/--complex inputs, not -d/--docking/--pose-file.",
                    expected="-c <complex.pdb> --ligand-resname <RES> or omit --ligand-resname with -d <pose_file>",
                    found=f"-d {args.docking} --ligand-resname {args.ligand_resname}",
                    fix_suggestion="Omit --ligand-resname when reconstructing directly from a ligand pose file.",
                )
            pose_num = 1 if args.pose is None else args.pose
            engine_name = "auto" if args.engine is None else args.engine
            total_poses = count_poses_in_file(args.docking, engine=engine_name)
            mol = reconstruct_ligand_from_pose(
                args.docking, args.reference_ligand, pose=pose_num, engine=engine_name,
            )
            pose_line = f"  pose: {pose_num} of {total_poses}"

        path = write_reconstructed_ligand(mol, args.output)
        heavy = sum(1 for a in mol.GetAtoms() if a.GetAtomicNum() != 1)
        print(f"Reconstructed ligand written to: {path}")
        if pose_line is not None:
            print(pose_line)
        print(f"  atoms: {mol.GetNumAtoms()} ({heavy} heavy)")
        print(f"  net formal charge: {Chem.GetFormalCharge(mol):+d}")
        return 0

    def _profile_template_command(self, subparsers):
        parser = subparsers.add_parser(
            "profile-template",
            help="Generate a curated interaction-profile CSV template from a complex (DD-205).",
            description=(
                "Reconstruct a protein-ligand complex (receptor + docking pose) or "
                "analyze an already-built complex (a co-crystal), run PLIP on it, "
                "and write the PLIP-derived contacts as a curated interaction-profile "
                "CSV template -- the `profile_csv:` reference form for "
                "`ranking.reference_compound` with the `interaction_similarity` metric "
                "(DD-205). Edit the generated file to keep only the interactions a "
                "candidate should form; contacts the reference ligand happens not to "
                "make can be added by hand."
            ),
        )
        parser.add_argument(
            "-r", "--receptor", type=Path, default=None,
            help="Receptor PDB. Required with --docking (PLIP reconstructs against "
                 "it). Not needed with --complex (an already-built complex carries "
                 "its own receptor).",
        )
        parser.add_argument(
            "-d", "--docking", type=Path, default=None,
            help="A single docking-output pose FILE (receptor+docking mode). "
             "Mutually exclusive with --complex.",
        )
        parser.add_argument(
            "-c", "--complex", type=Path, default=None,
            help="An already-built protein-ligand complex PDB (co-crystal or "
                 "pre-built) -- skip reconstruction, run PLIP directly on it. "
                 "Mutually exclusive with --docking. When this is the input, no "
                 "receptor is needed.",
        )
        parser.add_argument(
            "-l", "--ligand", type=Path, default=None,
            help="Reference ligand (SDF/MOL2) supplying trustworthy chemistry for "
                 "receptor+docking mode.",
        )
        parser.add_argument(
            "--pose", default="1",
            help="Pose number to analyze (receptor+docking mode).",
        )
        parser.add_argument(
            "--mode", choices=["auto", "md", "visualization"], default="md",
            help="'md' (default): reference-ligand-based reconstruction with "
                 "preserved ligand chemistry. 'visualization': heavy-atom "
                 "docking-pose reconstruction. 'auto': md if a ligand was given, "
                 "visualization otherwise.",
        )
        parser.add_argument(
            "--engine", choices=POSE_SOURCE_ENGINES, default="vina",
            help="Docking-output format to read (receptor+docking mode). See "
                 "`build --help` for the full explanation.",
        )
        parser.add_argument(
            "--include-hetatm", action="store_true",
            help="Retain HETATM records (waters, metals, cofactors) so PLIP can "
                 "detect water_bridge / metal_complex interactions -- both are "
                 "structurally impossible when this is unset.",
        )
        parser.add_argument(
            "-o", "--output", required=True, type=Path,
            help="Path to write the curated interaction-profile CSV template.",
        )
        parser.add_argument(
            "--overwrite", action="store_true",
            help="Replace an existing output file instead of refusing to run.",
        )
        parser.add_argument(
            "--quiet", action="store_true",
            help="Suppress INFO-level log messages. Warnings and errors are still shown.",
        )

    def _run_profile_template(self, args: argparse.Namespace) -> int:
        #
        # DD-205: the supplementary CLI for the curated-profile feature.
        # It reuses the EXACT PLIP pipeline `dock2md interactions` runs --
        # `InteractionsEngine` -- so the template records the same
        # contacts scoring would later compare against, never a second
        # interaction model. The only new logic is the tail: turn the
        # produced interactions.csv (+ summary) into one canonical
        # feature set and hand it to `write_interaction_profile`.
        #
        if args.docking is not None and args.complex is not None:
            self.parser.error("--docking and --complex are mutually exclusive.")
        if args.docking is None and args.complex is None:
            self.parser.error("Provide --docking (with --receptor) or --complex.")
        if args.docking is not None and args.receptor is None:
            self.parser.error("--receptor is required with --docking.")

        tmp_complex = None
        complex_directory = None
        if args.complex is not None:
            from ..complex_preparation import ComplexPreparationError

            complex_path = Path(args.complex)
            if not complex_path.exists():
                raise ComplexPreparationError(
                    f"Complex file not found: '{complex_path}'.",
                    expected="an existing PDB file",
                    found="no such file",
                    fix_suggestion="Check the path passed to --complex.",
                )
            if complex_path.is_dir():
                raise ComplexPreparationError(
                    f"--complex path is a directory, not a file: '{complex_path}'.",
                    expected="an existing PDB file",
                    found="a directory",
                    fix_suggestion="Point --complex at a single complex PDB file.",
                )
            #
            # `InteractionsEngine` takes a DIRECTORY of already-built
            # complexes (`complex_directory`), not a single file. Wrap the
            # one co-crystal in a temp directory so the single-file case
            # reuses the same proven path with no special-casing.
            #
            tmp_complex = tempfile.TemporaryDirectory(prefix="dock2md_profiletmpl_")
            dest = Path(tmp_complex.name) / complex_path.name
            shutil.copy2(complex_path, dest)
            complex_directory = Path(tmp_complex.name)

        try:
            with tempfile.TemporaryDirectory(prefix="dock2md_profiletmpl_int_") as int_dir:
                interactions_csv = Path(int_dir) / "interactions.csv"
                config = InteractionsConfig(
                    csv_output=interactions_csv,
                    receptor=args.receptor,
                    docking=args.docking,
                    complex_directory=complex_directory,
                    ligand=args.ligand,
                    poses=args.pose,
                    mode=args.mode,
                    include_hetatm=args.include_hetatm,
                    overwrite=True,
                    quiet=args.quiet,
                    engine=args.engine,
                )
                InteractionsEngine(config).run()

                summary_csv = InteractionDatasetWriter.derive_summary_path(interactions_csv)
                interaction_rows = read_interaction_rows(interactions_csv)
                summary_rows = read_summary_rows(summary_csv)
                fingerprints, _failed = build_fingerprints(
                    interaction_rows, summary_rows, feature_policy=FeaturePolicy.default(),
                )

            features = set()
            for fp in fingerprints:
                features.update(fp.features)

            if not features:
                print(
                    "No interactions detected -- the generated profile would be "
                    "empty, so no template was written. Try --include-hetatm, or "
                    "check that the complex actually contains coordinated contacts.",
                    file=sys.stderr,
                )
                return 1

            if args.output.exists() and not args.overwrite:
                print(
                    f"Refusing to overwrite existing '{args.output}' (use --overwrite).",
                    file=sys.stderr,
                )
                return 1

            source = str(args.docking or args.complex or "complex")
            n = write_interaction_profile(args.output, sorted(features), source=source)
            print(
                f"Wrote interaction-profile template with {n} interaction(s) to: "
                f"{args.output}"
            )
            print("Edit it to keep only the interactions a candidate should form.")
            return 0
        finally:
            if tmp_complex is not None:
                tmp_complex.cleanup()

    def _expand_assembly_command(self, subparsers):
        parser = subparsers.add_parser(
            "expand-assembly",
            help="Build a deposited structure's biological assembly (DD-203).",
            description=(
                "Applies a structure's own REMARK 350 BIOMT operators to build "
                "its biological assembly, giving every generated copy a unique "
                "chain ID, and keeps only the chains you name. For entries "
                "whose biological unit is load-bearing -- an active site at a "
                "protomer interface, an obligate oligomer -- where building "
                "from the asymmetric unit would silently produce a different "
                "system. Nothing here is automatic: the assembly is named and "
                "the chains are listed, never inferred from proximity to a "
                "ligand."
            ),
        )
        parser.add_argument(
            "-r", "--receptor", required=True, type=Path,
            help="Deposited structure (the plain entry, NOT a downloaded "
                 "'-assembly'/'.pdb1' file -- those are already expanded and "
                 "reuse one chain ID across copies).",
        )
        parser.add_argument(
            "-o", "--output", required=True, type=Path,
            help="Path to write the expanded assembly PDB.",
        )
        parser.add_argument(
            "--keep-chains", default=None,
            help="Comma-separated generated chain IDs to keep, e.g. 'A,B'. "
                 "Default: every generated chain. Run without it once to see "
                 "the chain map the structure produces.",
        )
        parser.add_argument(
            "--assembly-id", default=None,
            help="Which BIOMOLECULE to build. Required only when the entry "
                 "declares more than one -- never guessed.",
        )

    def _run_expand_assembly(self, args: argparse.Namespace) -> int:
        from ..biological_assembly import expand_biological_assembly

        keep = None
        if args.keep_chains is not None:
            keep = [c.strip() for c in args.keep_chains.split(",") if c.strip()]

        result = expand_biological_assembly(
            args.receptor, args.output,
            keep_chains=keep, assembly_id=args.assembly_id,
        )
        print(f"Assembly {result.plan.assembly_id} of {args.receptor}")
        print(f"  chain map: {result.plan.describe()}")
        print(f"  kept: {', '.join(result.kept_chains)}")
        print(f"  atoms written: {result.atom_count}")
        print(f"Expanded assembly written to: {result.path}")
        return 0

    def _run_batch(self, args: argparse.Namespace) -> int:
        receptor = args.receptor
        docking_dir = args.docking_dir
        ligand_dir = args.ligand_dir

        if args.project_dir is not None:
            if receptor is None:
                receptor = AutoDiscovery.find_receptor(args.project_dir)
            if docking_dir is None:
                docking_dir = AutoDiscovery.find_docking_directory(args.project_dir)
            if ligand_dir is None:
                ligand_dir = AutoDiscovery.find_ligand_directory(args.project_dir)

        if receptor is None:
            self.parser.error(
                "No receptor specified and none could be auto-discovered. "
                "Use -r/--receptor or --project-dir."
            )
        if docking_dir is None:
            self.parser.error(
                "No docking directory specified and none could be "
                "auto-discovered. Use -d/--docking-dir or --project-dir."
            )
        if ligand_dir is not None and not ligand_dir.is_dir():
            #
            # F-7: `batch` takes a FOLDER of per-compound reference files
            # (`<id>.sdf`/`.mol2`), unlike `build -l`'s single file; a file
            # here used to produce only per-compound skip warnings.
            #
            self.parser.error(
                f"-l/--ligand-dir must be a directory of per-compound "
                f"reference ligands named <ID>.sdf or <ID>.mol2 (e.g. "
                f"'JZ4.sdf'; searched recursively), and '{ligand_dir}' is not "
                f"a directory. For one compound and one reference file, use "
                f"`dock2md build -l <file>`."
            )

        config = BuildConfig(
            receptor=receptor,
            docking=docking_dir,
            ligand=ligand_dir,
            output_directory=args.output,
            poses=args.pose,
            mode=args.mode,
            include_hetatm=args.include_hetatm,
            overwrite=args.overwrite,
            validate=not args.no_validate,
            quiet=args.quiet,
            engine=args.engine,
            gnina_score=args.gnina_score,
            generic_ligand_resname=args.ligand_resname,
        )
        outcome = BuildEngine(config).run_batch()
        self._report_batch_outcome(outcome)
        if not outcome.built:
            #
            # DD-263 / F-7 (DD-278): every compound skipped or failed is a
            # failed command, not a success with an empty output folder.
            #
            raise Dock2MDError(
                f"batch: no complexes were built -- 0 of {outcome.attempted} "
                "job(s) built; every compound was skipped or failed (see the "
                "reasons above)."
            )
        return 0

    @staticmethod
    def _report_batch_outcome(outcome) -> None:
        """
        DD-278: print the count line and one reason per skipped or failed
        job -- otherwise visible only as log warnings. Always printed, to
        stderr when nothing was built.

        DD-341: jobs sharing a reason are grouped. A batch usually fails
        for one reason -- fourteen compounds with no `-l/--ligand-dir`
        produced the same sentence fourteen times here, on top of the
        fourteen live warnings `BatchLoader` had already streamed, so one
        root cause cost ~2.3 near-identical lines per compound. The live
        warnings are left alone: they are a feed, and per-item is right for
        a feed. This is the end-of-run report, where repetition is just
        length. Nothing is dropped -- every name and the full reason are
        still printed -- and a group of one is formatted exactly as before,
        which is both the common case and what DD-278's tests pin.
        """
        built = len(outcome.built)
        print(
            f"batch: {built} of {outcome.attempted} job(s) built"
            f" ({len(outcome.skipped)} skipped, {len(outcome.failed)} failed).",
            file=sys.stderr if not built else sys.stdout,
        )
        _ReconstructionMixin._print_outcome_group("skipped", outcome.skipped)
        _ReconstructionMixin._print_outcome_group("failed ", outcome.failed)

    @staticmethod
    def _print_outcome_group(label: str, entries) -> None:
        """
        DD-341: one line per distinct reason; see `_report_batch_outcome`.

        An entry is `(name, reason)` or `(name, reason, detail)`. `reason`
        is what groups; `detail` is the per-compound wording and is what a
        group of one prints, so a single skipped job reads exactly as it
        did before this change instead of showing the groupable reason's
        `<identifier>` placeholder. `failed` entries carry no detail and
        fall back to `reason`, which for them is already per-compound.
        """

        grouped: dict[str, list[tuple[str, str]]] = {}
        for entry in entries:
            name, reason = entry[0], entry[1]
            detail = entry[2] if len(entry) > 2 else reason
            grouped.setdefault(reason, []).append((name, detail))

        for reason, members in grouped.items():
            if len(members) == 1:
                name, detail = members[0]
                print(f"  {label} {name}: {detail}", file=sys.stderr)
                continue
            print(f"  {label} {len(members)} jobs, same reason: {reason}", file=sys.stderr)
            print(f"    {', '.join(name for name, _ in members)}", file=sys.stderr)

    _LIGAND_RESNAME_OVERRIDE_HINT = (
        "Pass --ligand-resname explicitly, e.g. a bare residue name "
        "('E20') or CHAIN:RESNAME:RESNUM ('A:E20:604')."
    )

    def _run_box(self, args: argparse.Namespace) -> int:
        candidate, audit_lines = identify_receptor_bound_ligand(
            args.complex_path, explicit_id=args.ligand_resname,
            override_hint=self._LIGAND_RESNAME_OVERRIDE_HINT,
        )
        ligand_coords, _cleaned_text = extract_and_clean_receptor(args.complex_path, candidate)
        center, size = _box_from_coordinates(ligand_coords, padding=args.padding)
        # Validates size against the same [MIN_BOX_DIMENSION, MAX_BOX_DIMENSION]
        # bounds every other box in Dock2MD is held to -- never silently clamped.
        DockingBox(center=center, size=size)

        if args.format == "json":
            import json
            # Audit trail lives INSIDE the JSON object -- stdout must stay
            # single-document-parseable even when exclusions exist (a
            # trailing "excluded: ..." line here would break `json.loads`
            # on any real structure with waters/BioLiP artifacts/etc.).
            print(json.dumps({
                "receptor_ligand_id": candidate.canonical_id,
                "heavy_atom_count": candidate.heavy_atom_count,
                "padding": args.padding,
                "center": {"x": center[0], "y": center[1], "z": center[2]},
                "size": {"x": size[0], "y": size[1], "z": size[2]},
                "audit": list(audit_lines),
            }, indent=2))
        elif args.format == "vina":
            # Vina CONFIG-FILE syntax (`key = value`, one per line) --
            # not CLI flags -- so this is directly pasteable into a
            # `--config` file. The audit trail goes to stderr, not
            # interleaved into stdout, so stdout stays a clean config.
            print(f"center_x = {center[0]:.3f}")
            print(f"center_y = {center[1]:.3f}")
            print(f"center_z = {center[2]:.3f}")
            print(f"size_x = {size[0]:.3f}")
            print(f"size_y = {size[1]:.3f}")
            print(f"size_z = {size[2]:.3f}")
            for line in audit_lines:
                print(f"excluded: {line}", file=sys.stderr)
            return 0
        else:
            print(f"ligand:  {candidate.canonical_id} ({candidate.heavy_atom_count} heavy atoms)")
            print(f"center:  {center[0]:.3f}  {center[1]:.3f}  {center[2]:.3f}")
            print(f"size:    {size[0]:.3f}  {size[1]:.3f}  {size[2]:.3f}  (padding {args.padding})")
            for line in audit_lines:
                print(f"excluded: {line}")

        return 0

    def _run_detect_ligand(self, args: argparse.Namespace) -> int:
        candidate, audit_lines = identify_receptor_bound_ligand(
            args.complex_path, explicit_id=args.ligand_resname,
            override_hint=self._LIGAND_RESNAME_OVERRIDE_HINT,
        )
        print(f"{candidate.canonical_id}   ({candidate.heavy_atom_count} heavy atoms)")
        for line in audit_lines:
            print(f"excluded: {line}")
        return 0

    def _run_compare(self, args: argparse.Namespace) -> int:
        reference_atoms = ComplexLigandParser().parse(args.reference)
        target_atoms = ComplexLigandParser().parse(args.target)

        result = LigandComparator.compare(reference_atoms, target_atoms)
        verdict = self._rmsd_verdict(result.rmsd)

        print(f"Reference: {args.reference} ({result.reference_atom_count} heavy atoms)")
        print(f"Target:    {args.target} ({result.target_atom_count} heavy atoms)")
        print(f"Matched:   {result.matched_atoms} atoms (method: {result.method})")
        print(f"RMSD:      {result.rmsd:.4f} Å  [{verdict}]")

        for warning in result.warnings:
            print(f"Warning: {warning}")

        return 0

    @staticmethod
    def _rmsd_verdict(rmsd: float) -> str:
        #
        # Thresholds for heavy-atom ligand-pose RMSD between two
        # independently-built complexes of the same compound/pocket --
        # not a generic docking-accuracy scale.
        #
        if rmsd < 0.1:
            return "essentially exact pose preservation"
        if rmsd < 0.5:
            return "very good"
        if rmsd < 1.0:
            return "inspect"
        return "mapping/reconstruction concern"

