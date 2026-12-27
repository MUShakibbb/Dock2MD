"""Part of the dock2md CLI -- see cli/__init__.py."""

from __future__ import annotations

import argparse
import logging
import sys
from pathlib import Path
from typing import Callable, Optional

from ..analysis_figures import FIGURES_DIRNAME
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
from ..md_replicas import replica_workspaces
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


class _MdMixin:
    def _md_command(self, subparsers):
        """
        DD-069: `dock2md md ...` -- a command GROUP with its own nested
        sub-action (today: `run` only), the same `add_subparsers`
        nesting pattern the top-level parser itself already uses. Left
        as a group (not a flat `dock2md md-run`) deliberately, so a
        future MD sub-action (e.g. a real `.cpt`-continuation status
        check) has a natural home without a new top-level command.
        """

        parser = subparsers.add_parser(
            "md", help="Run molecular dynamics (parameterize -> prepare -> simulate -> analyze).",
        )
        md_subparsers = parser.add_subparsers(dest="md_command", required=True)
        self._md_run_command(md_subparsers)
        self._md_extend_command(md_subparsers)
        self._md_prepare_command(md_subparsers)
        self._md_init_command(md_subparsers)
        self._md_progress_command(md_subparsers)
        self._md_batch_command(md_subparsers)
        self._md_plot_command(md_subparsers)

    def _md_run_command(self, subparsers):
        parser = subparsers.add_parser(
            "run",
            help="Run the full MD workflow (protein-ligand complex, or protein-only/apo) from a YAML config.",
            description=(
                "Runs DD-063's full MD pipeline (DD-069, apo mode DD-070): "
                "in 'complex' mode (default), ligand parameterization "
                "(ACPYPE/GAFF2, CGenFF/CHARMM36, or OpenFF/SMIRNOFF) -> system preparation "
                "(topology merge, solvation, neutralization) -> a "
                "validated execution plan -> real GROMACS "
                "em/nvt/npt/production -> trajectory analysis "
                "(RMSD/RMSF/Rg/SASA, PLIP interaction persistence) -> a "
                "RunManifest + human-readable report. In 'apo' "
                "(protein-only, set via the YAML's 'system.mode: apo') "
                "mode, the same pipeline runs with no ligand: no "
                "parameterization stage, and only ligand-independent "
                "analyses (RMSD/RMSF/radius of gyration) are available -- "
                "SASA and interaction persistence require a ligand and are "
                "refused in apo mode. GAFF2/amber14sb, CGenFF/CHARMM36, and "
                "OpenFF/amber14sb receptor force fields are all fully "
                "supported in either mode. Single receptor (+ ligand, in complex "
                "mode) per invocation -- see examples/protein-ligand-basic/ "
                "and examples/protein-only-apo/ for complete, runnable "
                "examples.\n\n"
                "Quick MD CLI: for a standard protein-ligand complex run, "
                "a YAML config is not required at all -- pass --complex/"
                "--ligand (and --forcefield charmm36's own --str/--mol2/"
                "--ff-dir) directly. Everything not passed on the CLI "
                "gets the exact same defaults a YAML config would (300 K, "
                "10 ns production, ...). Example:\n"
                "  dock2md md run --complex complex.pdb --ligand ligand.sdf "
                "--forcefield gaff2 --time 100\n"
                "Apo runs and per-capability analysis selection still "
                "require a YAML config (see 'dock2md md init')."
            ),
            formatter_class=argparse.RawDescriptionHelpFormatter,
        )
        parser.add_argument(
            "config", type=Path, nargs="?", default=None,
            help="MD workflow YAML config (see docs/USAGE.md). Omit this "
                 "and pass --complex/--ligand instead for the Quick MD CLI.",
        )
        parser.add_argument(
            "--complex", type=Path, default=None,
            help="Quick MD CLI: receptor+ligand complex PDB (DD-075's "
                 "complex-only input mode). Required if 'config' is omitted.",
        )
        parser.add_argument(
            "--ligand", type=Path, default=None,
            help="Quick MD CLI: ligand reference chemistry file (bond-order/"
                 "formal-charge template, e.g. the SDF you docked from). "
                 "Required if 'config' is omitted, for either force field.",
        )
        parser.add_argument(
            "--forcefield", type=str.lower, choices=["charmm36", "gaff2", "openff"], default=None,
            help="Quick MD CLI: 'gaff2' (default, fully automated end to "
                 "end), 'charmm36' (needs --str/--mol2/--ff-dir too), or "
                 "'openff' (fully automated end to end, optional --offxml).",
        )
        parser.add_argument(
            "--str", type=Path, default=None, dest="str_path",
            help="Quick MD CLI, --forcefield charmm36 only: CGenFF web-service .str output.",
        )
        parser.add_argument(
            "--mol2", type=Path, default=None, dest="mol2_path",
            help="Quick MD CLI, --forcefield charmm36 only: CGenFF web-service .mol2 output.",
        )
        parser.add_argument(
            "--ff-dir", type=Path, default=None,
            help="Quick MD CLI, --forcefield charmm36 only: local CHARMM36+CGenFF GROMACS force-field "
                 "port directory (external, obtained yourself -- no auto-discovery exists for this).",
        )
        parser.add_argument(
            "--offxml", type=str, default=None,
            help="Quick MD CLI, --forcefield openff only: requested SMIRNOFF force field identifier "
                 "(e.g. 'openff-2.2.0.offxml'). Default: Dock2MD's own currently-shipped default (Sage 2.2.0).",
        )
        parser.add_argument(
            "--identifier", default=None,
            help="Quick MD CLI: short, GROMACS-safe compound name. Default: 'LIG'.",
        )
        parser.add_argument(
            "--ligand-resname", default=None,
            help="Quick MD CLI: explicit override for which residue in "
                 "--complex is the ligand (DD-107's auto-detection is "
                 "used otherwise -- the same policy 'ligand.resname' "
                 "provides in a full YAML config, DD-110). Needed when "
                 "auto-detection is ambiguous or wrongly excludes the "
                 "real ligand (e.g. a PLIP biolip_list crystallization "
                 "artifact that is also the deliberate ligand here).",
        )
        parser.add_argument(
            "--time", type=float, default=None, dest="time_ns",
            help="Quick MD CLI: production MD length, nanoseconds. Default: Dock2MD's own 10.0 ns.",
        )
        parser.add_argument(
            "--temperature", type=float, default=None, dest="temperature_k",
            help="Quick MD CLI: simulation temperature, Kelvin. Default: 300.0 K.",
        )
        parser.add_argument(
            "--workspace", default=None,
            help="Override output.workspace from the YAML, or (Quick MD CLI) the output directory. "
                 "Default in Quick MD CLI mode: 'run_output'.",
        )
        parser.add_argument(
            "--resume", default=None, action="store_true",
            help="DD-069/DD-076: resume a previous, interrupted MD run "
                 "against the same workspace -- already-completed "
                 "simulation stages (em/nvt/npt/production), read from the "
                 "real per-compound MD ledger, are skipped, not re-run. "
                 "Refuses to resume if this invocation's config/Dock2MD "
                 "version doesn't match the run that produced the existing "
                 "ledger. If no prior output exists yet, behaves exactly "
                 "like a fresh run. A stage that was interrupted mid-run "
                 "(e.g. a production run killed partway to its target "
                 "length) automatically attempts a true GROMACS `mdrun "
                 "-cpi` continuation from its own last checkpoint, rather "
                 "than restarting from its own beginning -- falling back "
                 "to a full stage restart only if that checkpoint turns "
                 "out unusable. See docs/USAGE.md's Resume section.",
        )
        parser.add_argument(
            "--engine", choices=["gromacs", "openmm"], default=None,
            help="DD-078/DD-088: simulation engine -- overrides 'engine:' "
                 "from the YAML, or (Quick MD CLI) Dock2MD's own default. "
                 "Default: 'gromacs'. 'openmm' supports apo and complex "
                 "(protein-ligand) runs for GAFF2/OpenFF ligands via this "
                 "Quick MD CLI's own --forcefield flag -- --forcefield "
                 "charmm36 (CGenFF's .str/.mol2 form) is refused with "
                 "'openmm' here. CHARMM36/CGenFF chemistry IS supported "
                 "under 'openmm', but via a real CHARMM-GUI project "
                 "directory (DD-090), which needs a YAML config -- not "
                 "reachable from this Quick MD CLI. See "
                 "docs/MD_FEATURE_INVENTORY.md for the current "
                 "GROMACS/OpenMM capability matrix.",
        )
        parser.add_argument(
            "--gmx-bin", default=None,
            help="Override execution.gmx_bin from the YAML (an explicit gmx binary path).",
        )
        parser.add_argument(
            "--nt", type=int, default=None,
            help="Deprecated alias for --threads, retained for backward "
                 "compatibility. Cannot be combined with --threads.",
        )
        parser.add_argument(
            "--threads", type=int, default=None,
            help="Override execution.nt from the YAML -- passed directly as "
                 "GROMACS mdrun's own '-nt' thread count. This is your own "
                 "machine's preference, never a Dock2MD default -- omit it "
                 "to let mdrun choose its own thread count.",
        )
        parser.add_argument(
            "--device", choices=["auto", "cpu", "gpu"], default="auto",
            help="DD-085: execution device preference, CLI-only -- never "
                 "part of the workflow YAML. 'auto' (default) passes no "
                 "device flags at all, since GROMACS's own mdrun already "
                 "defaults every device-selection flag to 'auto' and picks "
                 "GPU when available and compatible with zero flags "
                 "needed. 'cpu' forces CPU-only execution. 'gpu' requires "
                 "a GPU-capable GROMACS build (checked via 'gmx --version' "
                 "before any subprocess runs) -- refuses cleanly, rather "
                 "than raising a raw GROMACS error, if the installed build "
                 "doesn't support it. For engine openmm (DD-261): auto -> "
                 "first usable CUDA/HIP platform, then OpenCL, else CPU; "
                 "gpu requires CUDA or HIP and refuses before preparation "
                 "without one; cpu -> CPU platform.",
        )
        self._add_execution_arguments(parser, config_flag="the positional config argument")
        self._add_quiet_argument(parser)

    @staticmethod
    def _add_quiet_argument(parser) -> None:
        """
        DD-338: `--quiet` for the two longest-running commands.

        `md run` and `md prepare` had no `--quiet` at all, which is exactly
        backwards: they are the most verbose commands in the package and
        the ones most likely tee'd to a file for a multi-day job.
        `cli/__init__.py` already raises the root logger to WARNING for any
        command carrying the flag, so adding it here gains the INFO
        suppression for free; `progress.set_quiet` covers the stage lines,
        which are `print` by design and out of the logging module's reach.
        """

        parser.add_argument(
            "--quiet", action="store_true",
            help="Suppress the per-stage progress lines and INFO messages. "
                 "Warnings, errors and the final manifest/report/provenance "
                 "paths are always printed.",
        )

    def _md_extend_command(self, subparsers):
        parser = subparsers.add_parser(
            "extend",
            help="Extend a completed MD trajectory (GROMACS v1/v2 or OpenMM), or export manual continuation files.",
            description=(
                "DD-512: extend a completed Dock2MD MD trajectory cleanly in place "
                "(e.g. 50 ns -> 100 ns, and repeatedly 100 -> 150 -> 200 ns) across "
                "GROMACS (Protocol v1 and v2) and OpenMM, then atomically re-run "
                "trajectory analysis and update run_manifest.json / PROVENANCE.md.\n\n"
                "Examples:\n"
                "  dock2md md extend +50                      # add 50 ns in current directory\n"
                "  dock2md md extend +50 ./run_output         # add 50 ns to ./run_output\n"
                "  dock2md md extend --by 50 ./run_output     # explicit additive form\n"
                "  dock2md md extend --to 100 ./run_output    # extend to 100 ns total\n"
                "  dock2md md extend +50 --replicas 1,3 .     # extend specific replicas\n"
                "  dock2md md extend --resume ./run_output    # finish an interrupted extension\n"
                "  dock2md md extend +50 --print-commands .   # print exact manual commands\n"
                "  dock2md md extend +50 --export-handoff ./handoff ./run_output\n\n"
                "Bare unsigned numbers (e.g. `dock2md md extend 50`) are intentionally "
                "refused to avoid confusing additive (+50 ns) with total (--to 50 ns)."
            ),
            formatter_class=argparse.RawDescriptionHelpFormatter,
        )
        parser.add_argument(
            "positionals",
            nargs="*",
            metavar="[+NS] [WORKSPACE]",
            help="Optional `+NS` additive duration (e.g. `+50`) and/or target MD workspace "
                 "(defaults to current directory `.`; accepts workspace root, `sim/`, "
                 "multi-replica root, or `md batch` root).",
        )
        parser.add_argument(
            "--by", type=float, default=None, dest="by_ns", metavar="NS",
            help="Add NS nanoseconds beyond the currently completed simulation length.",
        )
        parser.add_argument(
            "--to", type=float, default=None, dest="to_ns", metavar="NS",
            help="Extend to a target TOTAL length of NS nanoseconds (must exceed current length).",
        )
        parser.add_argument(
            "--resume", action="store_true",
            help="Resume an interrupted or failed extension leg from its checkpoint using its "
                 "recorded target length (no duration needed).",
        )
        parser.add_argument(
            "--replicas", default=None, metavar="LIST",
            help="Comma-separated replica indices or labels (e.g. `1,3` or `replica_01,replica_03`) "
                 "when targeting a multi-replica workspace.",
        )
        parser.add_argument(
            "--items", default=None, metavar="LIST",
            help="Comma-separated batch item IDs or indices when targeting an `md batch` root.",
        )
        parser.add_argument(
            "--no-analyze", action="store_true",
            help="Extend the trajectory without re-running `AnalysisEngine`, figures, or `report.md`.",
        )
        parser.add_argument(
            "--analyze-only", action="store_true",
            help="Re-run trajectory analysis and refresh manifest/provenance on an already-extended "
                 "workspace without running MD.",
        )
        parser.add_argument(
            "--dry-run", action="store_true",
            help="Preflight workspace and print the planned continuation without modifying any files.",
        )
        parser.add_argument(
            "--print-commands", action="store_true",
            help="Print exact manual continuation commands for this workspace without running MD.",
        )
        parser.add_argument(
            "--export-handoff", type=Path, default=None, dest="export_handoff", metavar="DIR",
            help="Export minimal continuation files (`tpr`/`cpt`/`mdp` or `system.xml`/`system.pdb`/"
                 "`state.xml`), `CONTINUATION.json`, and a standalone manual script into DIR.",
        )
        parser.add_argument(
            "--device", choices=["auto", "cpu", "gpu"], default="auto",
            help="Execution device preference (`auto`, `cpu`, or `gpu`), matching `md run`.",
        )
        parser.add_argument(
            "--threads", type=int, default=None,
            help="GROMACS thread count (`-nt`) for this machine. Omit to let mdrun choose.",
        )
        parser.add_argument(
            "--nt", type=int, default=None,
            help="Deprecated alias for --threads. Cannot be combined with --threads.",
        )
        parser.add_argument(
            "--gmx-bin", default=None,
            help="Explicit `gmx` binary path override (GROMACS workspaces).",
        )
        self._add_quiet_argument(parser)

    def _run_md_extend(self, args: argparse.Namespace) -> int:
        from ..execution_preferences import DevicePreference
        from ..md_extend import _fmt_number, extend_md_workspace, parse_extend_arguments
        from ..progress import set_quiet

        set_quiet(getattr(args, "quiet", False))

        if args.threads is not None and args.nt is not None:
            self.parser.error("Cannot specify both --threads and --nt. Use only --threads.")
        effective_nt = args.threads if args.threads is not None else args.nt

        allow_unspecified = bool(args.print_commands or args.export_handoff is not None)
        spec, workspace = parse_extend_arguments(
            args.positionals,
            by_ns=args.by_ns,
            to_ns=args.to_ns,
            resume=args.resume,
            analyze_only=args.analyze_only,
            allow_unspecified=allow_unspecified,
        )

        outcomes = extend_md_workspace(
            workspace,
            spec,
            replicas=args.replicas,
            items=args.items,
            no_analyze=args.no_analyze,
            dry_run=args.dry_run,
            print_commands=args.print_commands,
            export_handoff_dir=args.export_handoff,
            device_preference=DevicePreference(args.device),
            nt=effective_nt,
            gmx_bin=args.gmx_bin,
        )

        for outcome in outcomes:
            label = f" [{outcome.target.display_label}]" if len(outcomes) > 1 else ""
            if args.export_handoff is not None and outcome.handoff_dir is not None:
                print(
                    f"Exported manual continuation bundle{label} ({outcome.engine}, "
                    f"{_fmt_number(outcome.from_ns)} ns): {outcome.handoff_dir}"
                )
            elif args.print_commands:
                print(
                    f"# Manual continuation commands{label} ({outcome.engine}, "
                    f"{outcome.production_stage}, current={_fmt_number(outcome.from_ns)} ns):"
                )
                for cmd in outcome.commands:
                    print(cmd)
            elif args.dry_run:
                print(
                    f"Dry run{label}: {outcome.engine} {outcome.production_stage} "
                    f"{_fmt_number(outcome.from_ns)} ns ({outcome.from_steps} steps) -> "
                    f"{_fmt_number(outcome.to_ns)} ns ({outcome.to_steps} steps) "
                    f"[{outcome.ext_stage}]"
                )
                for cmd in outcome.commands:
                    print(f"  cmd: {cmd}")
            elif spec.mode == "analyze_only":
                print(
                    f"Re-analysis complete{label} ({outcome.engine}, {_fmt_number(outcome.to_ns)} ns): "
                    f"{outcome.target.workspace / 'analysis' / 'report.md'}"
                )
            else:
                mode_bit = f" ({outcome.continuation_mode})" if outcome.continuation_mode else ""
                print(
                    f"MD extend complete{label}: {outcome.production_stage} "
                    f"{_fmt_number(outcome.from_ns)} -> {_fmt_number(outcome.to_ns)} ns "
                    f"[{outcome.ext_stage}{mode_bit}]"
                )
                if outcome.analyzed:
                    report_path = outcome.target.workspace / "analysis" / "report.md"
                    if report_path.exists():
                        print(f"  Analysis report: {report_path}")
                manifest_path = outcome.target.shared_root / "run_manifest.json"
                if manifest_path.exists():
                    print(f"  Manifest:        {manifest_path}")
                prov_path = outcome.target.shared_root / "PROVENANCE.md"
                if prov_path.exists():
                    print(f"  Provenance:      {prov_path}")
        return 0

    def _md_prepare_command(self, subparsers):
        parser = subparsers.add_parser(
            "prepare",
            help="Run only ligand parameterization + system preparation, then stop (no simulation).",
            description=(
                "Runs the SAME parameterization -> topology-merge -> "
                "solvation -> neutralization pipeline `dock2md md run` "
                "does, then stops -- no execution plan, no `gmx mdrun`, "
                "no analysis. Emits a ready-to-simulate topology (.top) "
                "and solvated/neutralized coordinates (.gro) under "
                "'<workspace>/prep/', for users who want Dock2MD's "
                "parameterization discipline but run production MD "
                "themselves (their own HPC cluster, their own mdrun "
                "invocation) -- the local, offline, scriptable "
                "equivalent of what CHARMM-GUI offers only as a queued "
                "web service.\n\n"
                "Accepts the exact same inputs as `md run`: a YAML "
                "config, or the Quick MD CLI (--complex/--ligand/"
                "--forcefield). 'apo' (protein-only, YAML "
                "'system.mode: apo') is supported; CHARMM-GUI-via-OpenMM "
                "is not yet -- use `md run` for that combination. "
                "Example:\n"
                "  dock2md md prepare --complex complex.pdb --ligand "
                "ligand.sdf --forcefield gaff2 --workspace prepared/"
            ),
            formatter_class=argparse.RawDescriptionHelpFormatter,
        )
        parser.add_argument(
            "config", type=Path, nargs="?", default=None,
            help="MD workflow YAML config. Omit this and pass --complex/"
                 "--ligand instead for the Quick MD CLI.",
        )
        parser.add_argument(
            "--complex", type=Path, default=None,
            help="Quick MD CLI: receptor+ligand complex PDB. Required if 'config' is omitted.",
        )
        parser.add_argument(
            "--ligand", type=Path, default=None,
            help="Quick MD CLI: ligand reference chemistry file (bond-order/"
                 "formal-charge template). Required if 'config' is omitted.",
        )
        parser.add_argument(
            "--forcefield", type=str.lower, choices=["charmm36", "gaff2", "openff"], default=None,
            help="Quick MD CLI: 'gaff2' (default), 'charmm36' (needs "
                 "--str/--mol2/--ff-dir too), or 'openff' (optional --offxml).",
        )
        parser.add_argument(
            "--str", type=Path, default=None, dest="str_path",
            help="Quick MD CLI, --forcefield charmm36 only: CGenFF web-service .str output.",
        )
        parser.add_argument(
            "--mol2", type=Path, default=None, dest="mol2_path",
            help="Quick MD CLI, --forcefield charmm36 only: CGenFF web-service .mol2 output.",
        )
        parser.add_argument(
            "--ff-dir", type=Path, default=None,
            help="Quick MD CLI, --forcefield charmm36 only: local CHARMM36+CGenFF GROMACS force-field port directory.",
        )
        parser.add_argument(
            "--offxml", type=str, default=None,
            help="Quick MD CLI, --forcefield openff only: requested SMIRNOFF force field identifier.",
        )
        parser.add_argument(
            "--identifier", default=None,
            help="Quick MD CLI: short, GROMACS-safe compound name. Default: 'LIG'.",
        )
        parser.add_argument(
            "--ligand-resname", default=None,
            help="Quick MD CLI: explicit override for which residue in --complex is the ligand.",
        )
        parser.add_argument(
            "--workspace", default=None,
            help="Override output.workspace from the YAML, or (Quick MD CLI) the output directory. "
                 "Default in Quick MD CLI mode: 'run_output'.",
        )
        parser.add_argument(
            "--engine", choices=["gromacs", "openmm"], default=None,
            help="Preparation backend -- overrides 'engine:' from the YAML, or "
                 "(Quick MD CLI) Dock2MD's own default ('gromacs').",
        )
        parser.add_argument(
            "--gmx-bin", default=None,
            help="Override execution.gmx_bin from the YAML (an explicit gmx binary path).",
        )
        self._add_quiet_argument(parser)

    def _md_init_command(self, subparsers):
        parser = subparsers.add_parser(
            "init",
            help="Copy a runnable MD workflow YAML template into a directory.",
            description=(
                "Copies one of the three shipped, real MD workflow "
                "templates (md_standard.yaml/md_apo.yaml/md_charmm.yaml) "
                "into a real directory -- no need to hunt through the "
                "installed package for these files by hand. Every key in "
                "every template is already commented with its real default "
                "(docs/USAGE.md section 8c has the full written "
                "explanation). Open the copied file in any text editor "
                "(VS Code, Notepad++, vim, ...), point it at your own "
                "receptor/ligand/complex files, then run "
                "`dock2md md run <file>`.\n\n"
                "Examples:\n"
                "  dock2md md init                    # md_standard.yaml in the current directory\n"
                "  dock2md md init --template apo my_project/\n"
                "  dock2md md init --template charmm  # CHARMM36/CGenFF route"
            ),
            formatter_class=argparse.RawDescriptionHelpFormatter,
        )
        parser.add_argument(
            "directory", nargs="?", type=Path, default=Path("."),
            help="Directory to write the template into. Default: the "
                 "current directory ('.', same as omitting this argument).",
        )
        parser.add_argument(
            "--template", choices=MD_TEMPLATE_NAMES, default=DEFAULT_MD_TEMPLATE,
            help=f"Which MD template to copy: 'standard' (the normal MD "
                 f"workflow for GAFF2/OpenFF -- sensible defaults for "
                 f"everything except your inputs and production duration; "
                 f"the recommended starting point, and doubles as the "
                 f"living schema reference), 'apo' (protein-only, no "
                 f"ligand), or 'charmm' (the CHARMM36/CGenFF route, its "
                 f"own separate three-download workflow). "
                 f"Default: '{DEFAULT_MD_TEMPLATE}'.",
        )
        parser.add_argument(
            "--overwrite", action="store_true",
            help="Allow replacing an existing copy of this template in "
                 "the target directory. Default: fail before writing "
                 "anything if it already exists.",
        )

    def _md_progress_command(self, subparsers):
        parser = subparsers.add_parser(
            "progress",
            help="Read-only: report the currently active stage's progress and ETA for an in-progress or completed `md run` workspace.",
            description=(
                "DD-069 amendment (2026-08-10): reports intra-stage "
                "progress (current simulation time / step vs. the "
                "stage's own planned extent) and an honest, "
                "confidence-labeled ETA, read directly from the "
                "workspace's existing `sim/*.log` and `sim/*.mdp` files. "
                "Out-of-process and read-only -- does not start, stop, "
                "resume, or otherwise interact with any running "
                "simulation, and is safe to run against a workspace "
                "another `dock2md md run` invocation is actively "
                "writing to. Works for both Protocol v1 and v2 "
                "workspaces (stage names differ; detected automatically "
                "unless --v2 is passed explicitly). GROMACS runs only: "
                "an OpenMM workspace (engine: openmm), which writes no "
                "`.log`/`.mdp`, is refused with exit 1 and pointed at "
                "md.ledger.csv and sim/<stage>.state.csv (DD-418)."
            ),
        )
        parser.add_argument(
            "workspace", type=Path,
            help="An `md run` output workspace (the directory containing 'sim/').",
        )
        parser.add_argument(
            "--v2", action="store_true",
            help="Force Protocol v2 stage-name detection instead of auto-detecting "
                 "(auto-detection tries v2's stage names first, then v1's).",
        )
        parser.add_argument(
            "--pid", type=int, default=None,
            help="Optional mdrun/dock2md process ID to check liveness against "
                 "(stdlib-only check, no new dependency). Omit to skip the check.",
        )

    def _md_batch_command(self, subparsers):
        parser = subparsers.add_parser(
            "batch",
            help="Run a sequential batch of MD workflows from one batch YAML spec.",
            description=(
                "A thin sequential orchestration layer over `dock2md md run`. "
                "A batch specification orchestrates multiple complete Dock2MD MD "
                "workflows: exactly one of multiple_ligands / parameter_sweep / "
                "custom_per_run_settings (deriving items from a shared "
                "'md_setup: md_standard.yaml' MD setup file with per-item "
                "overrides) or multiple_simulations (fully-independent, "
                "already-complete MD setup files) must have 'enabled: true'. "
                "Items run one after another into isolated item_NN/ workspaces. "
                "Resume skips completed items; completion is recorded in each "
                "item's run_manifest.json. Strictly sequential (no parallelism). "
                "See docs/USAGE.md's batch section."
            ),
            formatter_class=argparse.RawDescriptionHelpFormatter,
        )
        parser.add_argument(
            "config", type=Path,
            help="Batch specification YAML (see templates/md_batch.yaml).",
        )
        parser.add_argument(
            "--workspace-root", type=Path, default=None,
            help="Override the batch output root. Default: <md_batch.yaml dir>/batch_output.",
        )
        parser.add_argument(
            "--resume", action="store_true", default=None,
            help="Resume: skip completed items and continue interrupted ones.",
        )
        parser.add_argument(
            "--on-failure", choices=["stop", "continue"], default=None,
            help="Override the batch's on_failure policy (stop | continue).",
        )
        parser.add_argument(
            "--device", choices=["auto", "cpu", "gpu"], default="auto",
            help="DD-085: execution device preference, CLI-only -- passed to each run.",
        )
        return parser

    def _md_plot_command(self, subparsers):
        parser = subparsers.add_parser(
            "plot",
            help="Generate a Dock2MD comparison figure from existing analysis CSV(s).",
            description=(
                "Writes the same publication-style comparison figure `md batch`'s "
                "combined_results uses, from CSVs you already have -- one trajectory "
                "or several overlaid. Recognized input filenames (rmsd.csv / ligand_rmsd.csv / "
                "rmsf.csv / radius_of_gyration.csv / sasa.csv) auto-detect the metric; anything "
                "else needs --metric. Not a generic CSV plotter: input files must match "
                "the corresponding Dock2MD analysis CSV schema."
            ),
            formatter_class=argparse.RawDescriptionHelpFormatter,
        )
        parser.add_argument(
            "files", nargs="*", default=(),
            help="Analysis CSV file(s) to plot (each becomes one series, labeled by filename).",
        )
        parser.add_argument(
            "--series", action="append", default=[], metavar="FILE=LABEL",
            help="Add one labeled series explicitly (repeatable). '=' separates file from "
                 "label -- not ':', which collides with Windows drive paths.",
        )
        parser.add_argument(
            "--config", type=Path, default=None,
            help="A {metric, plots: [{label, file}, ...]} YAML spec, for larger comparisons.",
        )
        from ..md_plot import METRIC_REGISTRY as _md_plot_metrics

        parser.add_argument(
            "--metric", choices=sorted(_md_plot_metrics),
            default=None,
            help="Force the metric instead of inferring it from the filename; required for "
                 "unrecognized filenames.",
        )
        parser.add_argument(
            "--label", default=None,
            help="Series label, for a single input file/series only.",
        )
        parser.add_argument(
            "-o", "--output", "--out", dest="out", type=Path, required=True,
            help="Output directory for the comparison CSV + figure files.",
        )
        parser.add_argument(
            "--figure", default="tiff,svg",
            help="Comma-separated figure format(s) to write: tiff | svg | png. Default: tiff,svg.",
        )
        return parser

    def _run_md_plot(self, args: argparse.Namespace) -> int:
        from ..comparison_plots import VALID_FORMATS
        from ..md_plot import run_md_plot

        formats = tuple(f.strip().lower() for f in args.figure.split(",") if f.strip())
        for fmt in formats:
            if fmt not in VALID_FORMATS:
                self.parser.error(f"--figure: unsupported format {fmt!r}; choose from {VALID_FORMATS}")

        out_dir = run_md_plot(
            files=args.files,
            series_args=args.series,
            config=args.config,
            metric=args.metric,
            label=args.label,
            out_dir=args.out,
            formats=formats,
        )
        print(f"md plot: wrote comparison CSV + {'/'.join(formats)} figure(s) to {out_dir}/")
        return 0

    def _run_md_batch(self, args: argparse.Namespace) -> int:
        """
        `dock2md md batch <md_batch.yaml>` -- the sequential batch driver.

        Reuses `run_md_workflow` exactly as `md run` does; it only adds
        expansion (BatchSpec -> N MDWorkflowConfig), per-item isolation, a
        queue log, resume/completion detection, and a BatchManifest. The
        single execution path is preserved -- no second simulation engine.
        """
        from ..md_batch_config import load_batch_spec
        from ..md_batch_orchestrator import run_md_batch
        from ..execution_preferences import DevicePreference

        spec = load_batch_spec(Path(args.config))
        manifest = run_md_batch(
            spec,
            device_preference=DevicePreference(args.device),
            workspace_root=args.workspace_root,
            on_failure=args.on_failure,
            resume=args.resume,
        )
        print(f"MD batch {manifest.status.upper()}: "
              f"total={manifest.total} completed={manifest.completed} "
              f"failed={manifest.failed} skipped={manifest.skipped}")
        print(f"  manifest:   {manifest.workspace_root}/batch_manifest.json")
        print(f"  summary:    {manifest.workspace_root}/batch_summary.csv")
        if spec.mode == "multiple_ligands" and spec.combined_results:
            fmt_list = "/".join(spec.combined_results_formats)
            print(f"  combined:   {manifest.workspace_root}/combined/ "
                  f"(comparison CSVs + {fmt_list} figures)")
        print(f"  queue log:  {manifest.workspace_root}/batch_queue.log")
        # Exit non-zero if any item failed (stopped early, or continued past one).
        return 1 if manifest.failed else 0

    def _run_md(self, args: argparse.Namespace) -> int:
        if args.md_command == "run":
            return self._run_md_run(args)
        if args.md_command == "extend":
            return self._run_md_extend(args)
        if args.md_command == "prepare":
            return self._run_md_prepare(args)
        if args.md_command == "init":
            return self._run_md_init(args)
        if args.md_command == "progress":
            return self._run_md_progress(args)
        if args.md_command == "batch":
            return self._run_md_batch(args)
        if args.md_command == "plot":
            return self._run_md_plot(args)
        self.parser.error(f"Unknown 'md' subcommand: {args.md_command!r}")
        return 2  # unreachable (parser.error exits), kept for clarity

    def _run_md_prepare(self, args: argparse.Namespace) -> int:
        """
        `dock2md md prepare <config.yaml>` (YAML mode) or
        `dock2md md prepare --complex ... --ligand ...` (Quick MD CLI) --
        the same config-building `_run_md_run` uses, handed to
        `md_prepare_orchestrator.run_md_prepare` instead of
        `run_md_workflow`, so a config prepared this way and one run
        through `md run` resolve to an identical `PreparedSystem`.
        """

        from ..md_prepare_orchestrator import run_md_prepare
        from ..md_workflow_config import load_md_workflow_config
        from ..progress import set_quiet

        # DD-338: the stage lines are `print`, so the root-logger switch
        # `cli/__init__.py` already applied cannot reach them.
        set_quiet(getattr(args, "quiet", False))

        quick_flags_given = [
            cli_name for attr, cli_name in self._QUICK_MD_FLAG_TO_CLI_NAME.items()
            if attr not in ("time_ns", "temperature_k") and getattr(args, attr) is not None
        ]

        if args.config is not None:
            if quick_flags_given:
                self.parser.error(
                    "Cannot combine a YAML config file with Quick MD CLI "
                    f"flags ({', '.join(quick_flags_given)}). "
                    "Use one or the other: `dock2md md prepare <config.yaml>` "
                    "or `dock2md md prepare --complex ... --ligand ...`."
                )
            overrides = {
                "workspace": args.workspace, "gmx_bin": args.gmx_bin, "engine": args.engine,
            }
            config = load_md_workflow_config(args.config, cli_overrides=overrides)
        else:
            from ..md_quick_config import QuickMDInputs, build_quick_md_config

            inputs = QuickMDInputs(
                complex_path=args.complex, ligand_path=args.ligand, str_path=args.str_path,
                mol2_path=args.mol2_path, ff_dir=args.ff_dir, offxml=args.offxml, forcefield=args.forcefield,
                identifier=args.identifier, ligand_resname=args.ligand_resname,
                time_ns=None, temperature_k=None,
                workspace=Path(args.workspace) if args.workspace else None,
                resume=False, gmx_bin=args.gmx_bin, nt=None, engine=args.engine,
            )
            config = build_quick_md_config(inputs)
            print(
                f"Quick MD prepare: identifier={config.identifier!r}, "
                f"force_field={config.force_field_family}, workspace={config.workspace}"
            )

        result = run_md_prepare(config)
        prepared = result.prepared

        print(f"System prepared ({result.system_description}):")
        print(f"  topology:    {prepared.topology_path}")
        print(f"  coordinates: {prepared.coordinate_path}")
        print(f"  force field: {prepared.force_field_family}  (water model: {prepared.water_model})")
        print(
            f"  net charge:  declared {prepared.declared_net_charge:+.2f} e, "
            f"actual {prepared.actual_net_charge:+.2f} e (after neutralization)"
        )
        if prepared.provenance.ions_added:
            ions = ", ".join(f"{count} {ion}" for ion, count in prepared.provenance.ions_added.items())
            print(f"  ions added:  {ions}")
        print(
            "\nThis topology/coordinate pair is ready for your own mdrun "
            "invocation (or `dock2md md run` for Dock2MD's own em/nvt/npt/"
            "production pipeline against this same workspace)."
        )
        return 0

    def _run_md_progress(self, args: argparse.Namespace) -> int:
        """
        `dock2md md progress <workspace>` -- DD-069 amendment. Purely
        read-only: parses whatever `sim/*.log`/`sim/*.mdp` files
        already exist, never invokes a subprocess, never writes
        anything. See `md_progress.py`'s own docstring and the
        DD-069 amendment in docs/DESIGN_DECISIONS.md for why this is
        not the thing DD-069's original decision rejected.
        """

        from ..md_progress import (
            compute_stage_progress,
            detect_active_stage,
            format_stage_progress,
            openmm_workspace_evidence,
            read_extended_planned_steps,
        )
        from ..simulation_engine import _STAGE_ORDER, _STAGE_ORDER_V2

        sim_dir = args.workspace / "sim"
        if not sim_dir.is_dir():
            print(f"No 'sim/' directory found under {args.workspace} -- nothing to report.", file=sys.stderr)
            return 1

        # DD-418: an OpenMM run writes no `.log`/`.mdp`, so the detection
        # below would answer "nothing in progress" for a running job.
        openmm_evidence = openmm_workspace_evidence(
            args.workspace, sim_dir, tuple(_STAGE_ORDER) + tuple(_STAGE_ORDER_V2),
        )
        if openmm_evidence is not None:
            print(
                f"{args.workspace} is an OpenMM run ({openmm_evidence}). `md progress` reads the "
                "GROMACS stage files sim/<stage>.log and sim/<stage>.mdp, which the OpenMM engine "
                "does not write, so it cannot report this run. Per-stage status is in md.ledger.csv "
                "(a 'running' row when a stage starts, 'completed' when it ends); nvt, npt and "
                "production also append a row to sim/<stage>.state.csv every "
                "openmm.state_report_interval_steps steps (columns Step and Time (ps)).",
                file=sys.stderr,
            )
            return 1

        if args.v2:
            stage_order = _STAGE_ORDER_V2
        else:
            active_v2 = detect_active_stage(sim_dir, _STAGE_ORDER_V2)
            stage_order = _STAGE_ORDER_V2 if active_v2 is not None else _STAGE_ORDER

        active_stage = detect_active_stage(sim_dir, stage_order)
        if active_stage is None:
            print("No stage currently in progress (every known stage is either "
                  "finished or has not started yet).")
            return 0

        log_path = sim_dir / f"{active_stage}.log"
        mdp_path = sim_dir / f"{active_stage}.mdp"
        if not mdp_path.exists():
            print(f"Stage '{active_stage}' has a log but no '{mdp_path.name}' yet -- too early to report.")
            return 0

        extended_steps = read_extended_planned_steps(args.workspace, active_stage)
        progress = compute_stage_progress(
            active_stage, log_path.read_text(encoding="utf-8", errors="replace"), mdp_path.read_text(encoding="utf-8"),
            pid=args.pid,
            planned_steps_override=extended_steps,
        )
        print(format_stage_progress(progress))
        return 0

    _QUICK_MD_FLAG_TO_CLI_NAME = {
        "complex": "--complex", "ligand": "--ligand", "str_path": "--str",
        "mol2_path": "--mol2", "ff_dir": "--ff-dir", "offxml": "--offxml", "forcefield": "--forcefield",
        "identifier": "--identifier", "time_ns": "--time", "temperature_k": "--temperature",
        "ligand_resname": "--ligand-resname",
    }

    def _run_md_run(self, args: argparse.Namespace) -> int:
        """
        `dock2md md run <config.yaml>` (YAML mode) or `dock2md md run
        --complex ... --ligand ...` (Quick MD CLI, no YAML file at all).
        Exactly one of the two -- mixing a config file with Quick MD CLI
        flags is rejected as ambiguous, the same "explicit precedence,
        never silently pick one" discipline DD-075 already applies to
        'receptor'/'complex'. Both paths converge on the exact same
        `MDWorkflowConfig` -> `run_md_workflow` call below -- one
        execution path regardless of which produced the config.
        `MDWorkflowConfigError` is a real `Dock2MDError` subclass --
        letting it propagate to `main()`'s existing handler already
        produces the clean, no-traceback rendering (including the
        Expected/Found/Suggestion format); no local
        `self.parser.error(...)` wrapping is needed for it.
        """

        from ..execution_preferences import DevicePreference
        from ..md_run_orchestrator import run_md_workflow
        from ..md_workflow_config import load_md_workflow_config
        from ..progress import set_quiet

        # DD-338: the stage lines are `print`, so the root-logger switch
        # `cli/__init__.py` already applied cannot reach them.
        set_quiet(getattr(args, "quiet", False))

        # DD-085: --threads is the documented, engine-agnostic name;
        # --nt is a deprecated backward-compatible alias for the exact
        # same value (see _md_run_command's own help text). Both
        # together is refused as ambiguous, the same "explicit
        # precedence, never silently pick one" discipline DD-075
        # already applies to receptor/complex.
        # DD-144: refuse an undispatchable invocation BEFORE building
        # (and validating) a config it will never use -- see
        # `_require_dispatchable_config` for the confusing error this
        # ordering avoids.
        self._require_dispatchable_config(args)

        if args.threads is not None and args.nt is not None:
            self.parser.error("Cannot specify both --threads and --nt. Use only --threads.")
        effective_nt = args.threads if args.threads is not None else args.nt
        device_preference = DevicePreference(args.device)

        quick_flags_given = [
            cli_name for attr, cli_name in self._QUICK_MD_FLAG_TO_CLI_NAME.items() if getattr(args, attr) is not None
        ]

        if args.config is not None:
            if quick_flags_given:
                self.parser.error(
                    "Cannot combine a YAML config file with Quick MD CLI "
                    f"flags ({', '.join(quick_flags_given)}). "
                    "Use one or the other: `dock2md md run <config.yaml>` "
                    "or `dock2md md run --complex ... --ligand ...`."
                )
            overrides = {
                "workspace": args.workspace, "resume": args.resume,
                "gmx_bin": args.gmx_bin, "nt": effective_nt, "engine": args.engine,
            }
            config = load_md_workflow_config(args.config, cli_overrides=overrides)
        else:
            from ..md_quick_config import QuickMDInputs, build_quick_md_config

            inputs = QuickMDInputs(
                complex_path=args.complex, ligand_path=args.ligand, str_path=args.str_path,
                mol2_path=args.mol2_path, ff_dir=args.ff_dir, offxml=args.offxml, forcefield=args.forcefield,
                identifier=args.identifier, ligand_resname=args.ligand_resname,
                time_ns=args.time_ns, temperature_k=args.temperature_k,
                workspace=Path(args.workspace) if args.workspace else None,
                resume=args.resume, gmx_bin=args.gmx_bin, nt=effective_nt, engine=args.engine,
            )
            config = build_quick_md_config(inputs)
            print(
                f"Quick MD run: identifier={config.identifier!r}, "
                f"force_field={config.force_field_family}, workspace={config.workspace}"
            )

        def _report_artifacts() -> None:
            #
            # DD-144: unchanged text, unchanged order, moved so it runs
            # after RETRIEVAL rather than after execution. For an
            # attached local run those are the same instant. For a
            # dispatched run the files exist locally only once
            # `download` has happened, and for `--detach` they do not
            # exist locally at all -- printing a path then would be a
            # confident lie about a file that is on another machine.
            #
            print(f"MD run complete. Manifest: {config.workspace / 'run_manifest.json'}")
            # Phase D.3: analysis is skipped for engine=openmm this
            # checkpoint (no compatible trajectory format is written yet) --
            # only claim the report exists if `run_md_workflow` actually
            # wrote it, never an unconditional, potentially-false path.
            #
            # DD-310: with replicas > 1 each replica writes its own
            # report under `replica_NN/`, and no top-level one exists --
            # so the single path above was silently never printed.
            #
            replicas = getattr(config, "replicas", 1)
            for replica_dir in replica_workspaces(replicas, config.workspace):
                qualifier = "" if replicas == 1 else f" ({replica_dir.name})"
                report_path = replica_dir / "analysis" / "report.md"
                if report_path.exists():
                    print(f"Analysis report{qualifier}: {report_path}")
                # DD-313 draws these figures; they are named only when one is on disk, for the same
                # reason as the report above, so a dispatched or detached run never claims one.
                figures_dir = replica_dir / "analysis" / FIGURES_DIRNAME
                if any(figures_dir.glob("*.png")):
                    print(f"Analysis figures{qualifier}: {figures_dir}")
            # DD-098: best-effort secondary artifacts (see
            # md_run_orchestrator.run_md_workflow) -- only claim they exist
            # if writing them actually succeeded.
            provenance_path = config.workspace / "PROVENANCE.md"
            if provenance_path.exists():
                print(f"Methods/provenance summary: {provenance_path}")

        return self._dispatch_run(
            args,
            resolved_config=config,
            invoke=lambda: run_md_workflow(config, device_preference=device_preference),
            #
            # DD-144: the one command-aware default. For `md run` the
            # trajectory is the scientific result, not an intermediate
            # -- dispatching a 24-hour simulation and retrieving
            # everything except the trajectory would be a default that
            # was right for `run` and wrong here. A profile that says
            # `trajectories: false` explicitly still wins.
            #
            default_download_trajectories=True,
            after_retrieval=_report_artifacts,
        )

    def _run_md_init(self, args: argparse.Namespace) -> int:
        config = MDProjectInitConfig(
            directory=args.directory,
            template=args.template,
            overwrite=args.overwrite,
        )
        result = MDProjectInitializer(config).run()

        print(f"Copied MD workflow template ({result.template}) to:")
        print(f"  {result.workflow_yaml}")
        print(
            "Next: open it in a text editor (VS Code, Notepad++, vim, ...), "
            "point it at your own receptor/ligand/complex files, then run "
            f"`dock2md md run {result.workflow_yaml}`. See docs/USAGE.md "
            "section 8c for the full written explanation of every key."
        )
        return 0

