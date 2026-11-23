"""
dock2md.cli.filtering -- the `filter` subcommand (standalone,
receptor-free library triage). See `library_filter.py` for why this is
its own capability and how it stays a thin wrapper over the pipeline's
own filtering stage rather than a second implementation of it.
"""

from __future__ import annotations

import argparse
from pathlib import Path


class _FilteringMixin:

    def _filter_command(self, subparsers):
        parser = subparsers.add_parser(
            "filter",
            help="Triage a compound library by descriptors/ADMET/structural "
                 "alerts -- no receptor, no docking.",
            description=(
                "Applies the SAME pre-docking compound filters `run`/`dock` "
                "apply (property_filter/druglikeness DD-055A, ADMET-AI "
                "endpoints DD-056, PAINS/BRENK/NIH/ZINC structural alerts "
                "DD-163) to a library on its own, so a vendor library can be "
                "cut down before a target is chosen. Reads the same "
                "filtering.yaml `--filter-config` supplies to `run`/`dock`, "
                "and reports every discarded compound with the descriptor, "
                "observed value and threshold that discarded it -- a "
                "compound is never silently dropped."
            ),
        )
        parser.add_argument(
            "--write-example-config", type=Path, default=None, metavar="PATH",
            help="Write the shipped, fully-commented templates/filtering.yaml "
                 "to PATH and exit -- ignores every other argument below. "
                 "The starting point for --filter-config, made available as "
                 "an actual command instead of 'locate it inside the "
                 "installed package and copy it yourself'.",
        )
        parser.add_argument(
            "--ligands", default=None,
            help="Ligand-library source: a CSV/TSV/XLSX table, a .smi/"
                 ".smiles file, a direct SDF/MOL2 file, a FOLDER of "
                 "per-molecule ligand files loaded as one combined library "
                 "(DD-091), or a single literal SMILES string. Required "
                 "unless --write-example-config is given.",
        )
        parser.add_argument(
            "--filter-config", default=None, type=Path,
            help="Filtering YAML (DD-160/DD-163) -- the same file "
                 "`run --filter-config`/`dock --filter-config` accepts, with "
                 "'physicochemical'/'druglikeness'/'structural_alerts'/"
                 "'toxicity'/'admet' sections. The shipped "
                 "templates/filtering.yaml is a commented starting point "
                 "(see --write-example-config). Required unless "
                 "--write-example-config is given.",
        )
        parser.add_argument(
            "-o", "--output", default=None, type=Path,
            help="Surviving-compound output. '.smi'/'.smiles' writes "
                 "'<SMILES>\\t<identifier>' lines, '.csv' an "
                 "identifier/smiles table, '.sdf' the original 3D records "
                 "with the coordinates they arrived with (possible only when "
                 "the input supplied them -- triage never invents "
                 "coordinates). Required unless --write-example-config is "
                 "given.",
        )
        parser.add_argument(
            "--summary", type=Path, default=None,
            help="Per-compound report CSV: one row per DISCOVERED compound "
                 "with status/failure_stage/message, using the same "
                 "failure_stage vocabulary a run's interactions.summary.csv "
                 "uses. Strongly recommended -- without it, a rejected "
                 "compound's reason is only in the printed funnel counts.",
        )
        parser.add_argument(
            "--smiles-column", default=None,
            help="Explicit SMILES column name for a CSV/TSV/XLSX table "
                 "(DD-044 auto-detection rules otherwise).",
        )
        parser.add_argument(
            "--id-column", default=None,
            help="Explicit identifier column name for a CSV/TSV/XLSX table.",
        )
        parser.add_argument(
            "--sheet", default=None,
            help="Explicit sheet name for a multi-sheet XLSX table.",
        )
        parser.add_argument(
            "--overwrite", action="store_true",
            help="Allow replacing existing output files. Default: fail "
                 "before reading the library if any requested output exists.",
        )
        parser.add_argument(
            "--quiet", action="store_true",
            help="Suppress INFO-level log messages. Warnings and errors "
                 "are still shown.",
        )

    def _run_filter(self, args: argparse.Namespace) -> int:
        """
        `dock2md filter` -- resolve the filtering YAML through the SHARED
        section parser (`parse_filter_sections`, which the workflow
        loader also calls), then run the shared filter functions over a
        discovered library. A filtering YAML that configures nothing is
        refused rather than silently copying the library, since "every
        compound passed" and "no filter was enabled" are answers a user
        must never have to tell apart.
        """

        from ..workflow_config import WorkflowConfigError
        from ..workflow_config.filter_config_merge import _merge_filter_config
        from ..workflow_config.filters import parse_filter_sections
        from ..library_filter import (
            LibraryFilterConfig,
            LibraryFilterEngine,
            LibraryFilterError,
            write_example_filter_config,
        )

        if args.write_example_config is not None:
            try:
                written = write_example_filter_config(
                    args.write_example_config, overwrite=args.overwrite,
                )
            except LibraryFilterError as exc:
                self.parser.error(f"filter: {exc}")
                return 2  # unreachable (parser.error exits), kept for clarity
            print(f"Example filter config written to: {written}")
            return 0

        if args.ligands is None or args.filter_config is None or args.output is None:
            self.parser.error(
                "filter: --ligands, --filter-config, and --output/-o are "
                "required unless --write-example-config is given."
            )

        try:
            # `_merge_filter_config` maps filtering.yaml's own section
            # names onto the workflow spellings the shared parser reads,
            # so both entry points validate byte-identical documents.
            document = _merge_filter_config({}, args.filter_config)
            filters = parse_filter_sections(document)
        except WorkflowConfigError as exc:
            self.parser.error(f"filter config: {exc}")
            return 2  # unreachable (parser.error exits), kept for clarity

        for warning in filters.deprecation_warnings:
            print(f"Warning: {warning}")

        if not filters.any_filter_configured:
            self.parser.error(
                f"filter config: '{args.filter_config}' enables no filter -- "
                "every section is absent or 'enabled: false', so this would "
                "copy the library unchanged."
            )

        config = LibraryFilterConfig(
            ligands=args.ligands, output=args.output, filters=filters,
            summary_csv=args.summary, smiles_column=args.smiles_column,
            id_column=args.id_column, sheet=args.sheet,
            overwrite=args.overwrite,
        )
        result = LibraryFilterEngine(config).run()  # Dock2MDError reported by main()
        if not args.quiet:
            print(result.format_funnel())
        return 0
