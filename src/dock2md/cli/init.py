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
    RETIRED_TEMPLATE_NAMES,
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


def _template_name(value: str) -> str:
    """argparse `type=` for `init --template`: a retired name gets a pointer."""
    if value in RETIRED_TEMPLATE_NAMES:
        raise argparse.ArgumentTypeError(RETIRED_TEMPLATE_NAMES[value])
    return value


class _InitMixin:
    def _init_command(self, subparsers):
        parser = subparsers.add_parser(
            "init",
            help="Create a new Dock2MD project skeleton (workflow.yaml, "
                 "receptor/, ligands/, output/, README.md).",
            description=(
                "Scaffolds a complete Dock2MD project in one command\n"
                "(DD-052A): a workflow.yaml copied from a shipped\n"
                "template, empty receptor/ligands/output/ directories,\n"
                "and a short README.md with the next steps. Performs no\n"
                "docking, reconstruction, or analysis -- see `dock2md run\n"
                "--config workflow.yaml` for that, once the project is\n"
                "filled in.\n\n"
                "Examples:\n"
                "  dock2md init              # scaffold in the current directory\n"
                "  dock2md init .            # same as above, explicit\n"
                "  dock2md init my_project   # scaffold a new my_project/ directory"
            ),
            formatter_class=argparse.RawDescriptionHelpFormatter,
        )
        parser.add_argument(
            "directory", nargs="?", type=Path, default=Path("."),
            help="Project directory to create/fill in. Default: the "
                 "current directory ('.', same as omitting this argument). "
                 "A name that doesn't exist yet (e.g. 'my_project') is "
                 "created.",
        )
        parser.add_argument(
            "--template", type=_template_name, choices=TEMPLATE_NAMES,
            default=DEFAULT_TEMPLATE,
            help=f"Which workflow.yaml to start from: 'minimal' (docking "
                 f"only) or 'standard' (every stable, production-ready "
                 f"capability, doubling as the living schema reference -- "
                 f"experimental/provisional capabilities are deliberately "
                 f"never auto-exposed here). "
                 f"Default: '{DEFAULT_TEMPLATE}'.",
        )
        parser.add_argument(
            "--overwrite", action="store_true",
            help="Allow replacing an existing workflow.yaml/README.md in "
                 "the target directory. Default: fail before writing "
                 "anything if either already exists. The "
                 "receptor/ligands/output/ directories and their "
                 "contents are never touched either way -- it's always "
                 "safe to re-run dock2md init after adding your own "
                 "files to them.",
        )

    # ------------------------------------------------------
    # Handlers
    # ------------------------------------------------------

    def _run_init(self, args: argparse.Namespace) -> int:
        config = ProjectInitConfig(
            directory=args.directory,
            template=args.template,
            overwrite=args.overwrite,
        )
        result = ProjectInitializer(config).run()

        print(f"Created Dock2MD project ({result.template}) in '{result.directory}':")
        print(f"  {result.workflow_yaml}")
        print(f"  {result.receptor_dir}/")
        print(f"  {result.ligands_dir}/")
        print(f"  {result.output_dir}/")
        print(f"  {result.readme}")
        print(
            "Next: place your receptor/ligand files, edit workflow.yaml, "
            "then run `dock2md run --config "
            f"{result.workflow_yaml}`."
        )
        return 0

