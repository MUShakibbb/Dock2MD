"""
cli.py

Command-line interface for Dock2MD.

Responsibilities
----------------
* Parse command-line arguments
* Validate user input
* Dispatch configurations to BuildEngine

Author
------
Md Misbah Uddin Shakib
"""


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
from ..plip_environment import ensure_win32_openbabel_datadir
from ..third_party_logging import install_third_party_log_filters
from ..matplotlib_environment import replace_unloadable_inherited_mplbackend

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


from .reconstruction import _ReconstructionMixin
from .analysis import _AnalysisMixin
from ._shared_args import _SharedArgsMixin
from .docking import _DockingMixin
from .filtering import _FilteringMixin
from .run_pipeline import _RunPipelineMixin
from .chembl import _ChemblMixin
from .md import _MdMixin
from .init import _InitMixin
from .doctor import _DoctorMixin

logger = logging.getLogger(__name__)

# ==========================================================
# CLI Builder
# ==========================================================


class CLI(
    _ReconstructionMixin,
    _AnalysisMixin,
    _SharedArgsMixin,
    _DockingMixin,
    _FilteringMixin,
    _RunPipelineMixin,
    _ChemblMixin,
    _MdMixin,
    _InitMixin,
    _DoctorMixin,
):
    """
    Dock2MD command-line interface.
    """

    def __init__(self):
        self.parser = argparse.ArgumentParser(
            prog="dock2md",
            description=(
                "Generate MD-ready or visualization-quality "
                "protein–ligand complexes."
            ),
        )
        self.parser.add_argument(
            "--version", action="store_true",
            help="Print the installed dock2md version and exit.",
        )
        self._build()

    def _build(self):
        # NOTE: `required=False` (not True) so a bare `dock2md --version`
        # parses: the flag is handled in parse() before dispatch, and
        # run() falls back to help text when no subcommand was given.
        subparsers = self.parser.add_subparsers(dest="command", required=False)
        self._build_command(subparsers)
        self._batch_command(subparsers)
        self._box_command(subparsers)
        self._detect_ligand_command(subparsers)
        self._compare_command(subparsers)
        self._interactions_command(subparsers)
        self._fingerprint_command(subparsers)
        self._export_dataset_command(subparsers)
        self._screen_command(subparsers)
        self._dock_command(subparsers)
        self._filter_command(subparsers)
        self._validate_docking_command(subparsers)
        self._rank_command(subparsers)
        self._validate_config_command(subparsers)
        self._run_command(subparsers)
        self._md_command(subparsers)
        self._chembl_command(subparsers)
        self._prepare_complex_command(subparsers)
        self._expand_assembly_command(subparsers)
        self._profile_template_command(subparsers)
        self._reconstruct_ligand_command(subparsers)
        self._init_command(subparsers)
        self._doctor_command(subparsers)

    def parse(self) -> argparse.Namespace:
        args = self.parser.parse_args()
        # F-Y2: `interactions --config` needs to know which flags were actually typed.
        args.raw_argv = list(sys.argv[1:])
        # `--version` is a top-level flag, not a subcommand: handle it
        # before the no-subcommand help fallback in run().
        if getattr(args, "version", False) and getattr(args, "command", None) is None:
            from ..constants import VERSION

            print(f"dock2md {VERSION}")
            raise SystemExit(0)
        return args


    def run(self) -> int:
        args = self.parse()

        #
        # `--quiet` only exists on `build`/`batch` -- `getattr` with a
        # default keeps `compare` (which has no such flag) from raising.
        # Raising the root logger's level (rather than reconfiguring
        # handlers) preserves warnings/errors, which must stay visible
        # even in quiet mode -- only INFO is meant to be suppressed.
        #
        if getattr(args, "quiet", False):
            logging.getLogger().setLevel(logging.WARNING)

        handlers: dict[str, Callable[[argparse.Namespace], int]] = {
            "build": self._run_build,
            "batch": self._run_batch,
            "box": self._run_box,
            "detect-ligand": self._run_detect_ligand,
            "compare": self._run_compare,
            "interactions": self._run_interactions,
            "fingerprint": self._run_fingerprint,
            "export-dataset": self._run_export_dataset,
            "screen": self._run_screen,
            "dock": self._run_dock,
            "filter": self._run_filter,
            "validate-docking": self._run_validate_docking,
            "rank": self._run_rank,
            "validate-config": self._run_validate_config,
            "run": self._run_run,
            "md": self._run_md,
            "chembl": self._run_chembl,
            "prepare-complex": self._run_prepare_complex,
            "expand-assembly": self._run_expand_assembly,
            "profile-template": self._run_profile_template,
            "reconstruct-ligand": self._run_reconstruct_ligand,
            "init": self._run_init,
            "doctor": self._run_doctor,
        }
        
        if args.command in handlers:
            #
            # DD-173: one process runs one command, so resetting here
            # (rather than inside every individual handler) is the
            # single choke point that guarantees a leftover dependency
            # event from an earlier in-process CLI() invocation (tests
            # that drive multiple commands in one process) can never
            # leak into this command's own report.
            #
            reset_dependency_tracking()
            result = handlers[args.command](args)
            #
            # 'run'/'md'/'dock' already print their own richer summary
            # (tied to the full CITATION.txt/PROVENANCE.md they write
            # via `RunEngine.run()`/`md_run_orchestrator`) --
            # 'interactions'/'screen' likewise print their own, tied to
            # their own opt-in run-manifest citation report. Printing
            # here too would duplicate that line. Every other command
            # has no citation-report machinery of its own, so this is
            # the only place their dependency use ever reaches the
            # user -- concise, and silent (no line at all) when the
            # command touched no scientifically relevant dependency.
            #
            if result == 0 and args.command not in (
                "run", "md", "dock", "interactions", "screen",
            ):
                summary = format_used_dependencies_summary()
                if summary:
                    print(summary)
            return result

        self.parser.print_help()
        return 1


def run() -> int:
    return CLI().run()


def main() -> int:
    """
    Execute the Dock2MD command-line interface.

    The one entry point shared by both invocation forms -- the
    `dock2md` console script (`[project.scripts]` in pyproject.toml)
    and `python -m dock2md` (via `__main__.py`, which just imports and
    calls this) -- so logging setup and interrupt/exception handling
    can never drift between the two.
    """

    logging.basicConfig(
        level=logging.INFO,
        format="%(levelname)s: %(message)s",
    )

    # DD-342: must run before the first `import MDAnalysis`, which every
    # analysis module does lazily -- see `third_party_logging`.
    install_third_party_log_filters()

    # DD-419: before the first matplotlib import, which a third-party chain
    # (openff -> torchmetrics) can trigger inside `md run`.
    replace_unloadable_inherited_mplbackend()

    # DD-513: on Windows PowerShell, conda activate omits Open Babel's .bat
    # env hook; resolve BABEL_DATADIR once at CLI startup so both in-process
    # PLIP/Open Babel and Windows `spawn` worker pools inherit it.
    ensure_win32_openbabel_datadir()

    # Prevent UnicodeEncodeError on legacy Windows cp1252/cp437 consoles when
    # output contains symbols such as Angstrom or em-dash.
    if sys.platform == "win32":
        for _stream in (sys.stdout, sys.stderr):
            reconfigure = getattr(_stream, "reconfigure", None)
            if callable(reconfigure):
                try:
                    reconfigure(errors="replace")
                except (OSError, ValueError):
                    pass

    try:
        code = run()
        #
        # DD-462 amendment: a handler that reports its own failure and
        # returns nonzero (rather than raising) gets a marker too, so every
        # nonzero exit prints exactly one DOCK2MD_OUTCOME line. The raising
        # paths below never reach here, so no run prints two.
        #
        if isinstance(code, int) and code != 0:
            print(f"DOCK2MD_OUTCOME: reported_failure exit_code={code}", file=sys.stderr)
        return code

    except SystemExit as exc:
        #
        # argparse exits through SystemExit(2) on a usage error (and
        # SystemExit(0) for --help). A nonzero code is marked and then
        # re-raised unchanged, so the process still exits with it.
        #
        if exc.code not in (None, 0):
            print(f"DOCK2MD_OUTCOME: exit_requested exit_code={exc.code}", file=sys.stderr)
        raise

    except KeyboardInterrupt:
        print(
            "\nDock2MD interrupted by user.",
            file=sys.stderr,
        )
        print("DOCK2MD_OUTCOME: interrupted", file=sys.stderr)
        return 130

    #
    # DD-060B: a `Dock2MDError` (and every subclass -- WriterError,
    # DockingRunnerError, FileMissingError, LigandPreparationError,
    # etc.) is already a clean, actionable, typed error by the time it
    # reaches here -- its own `__str__` already includes
    # `fix_suggestion` when one was given. Logging it via `.exception()`
    # (always attaches a full traceback) buried that clean message under
    # a wall of stack frames identical to what an actual, unexpected
    # internal bug would produce, giving a new user no way to tell "you
    # made a mistake, here's how to fix it" apart from "Dock2MD itself
    # broke". `.error()` (no traceback) is used here specifically
    # because these are EXPECTED failure modes with an already-complete
    # message -- genuinely unanticipated exceptions still fall through
    # to the `except Exception` branch below and keep their full
    # traceback, so a real internal bug is never silently hidden.
    #
    #
    # DD-462 (issue #484): both branches still return exit code 1, which
    # scripts already test for. Each now also prints ONE machine-readable
    # line to stderr -- with print(), not logging, so log configuration
    # cannot suppress it -- naming which branch ended the run and the
    # exception class. `typed_error` means Dock2MD stopped on a condition
    # it anticipates (a refusal, an input fault, a failed external tool);
    # the class says which, so a tally can separate a refusal from an
    # input fault. `unexpected_error` means an exception nobody anticipated
    # (a crash). It is not a verdict that the input was valid.
    #
    except Dock2MDError as exc:
        logging.getLogger(__name__).error("Dock2MD failed: %s", exc)
        print(f"DOCK2MD_OUTCOME: typed_error {type(exc).__name__}", file=sys.stderr)
        return 1

    except Exception as exc:
        logging.getLogger(__name__).exception(
            "Dock2MD failed: %s",
            exc,
        )
        print(f"DOCK2MD_OUTCOME: unexpected_error {type(exc).__name__}", file=sys.stderr)
        return 1
