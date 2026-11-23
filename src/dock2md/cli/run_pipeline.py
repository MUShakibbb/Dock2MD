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

class _RunPipelineMixin:
    def _run_command(self, subparsers):
        parser = subparsers.add_parser(
            "run",
            help="Prepare a ligand library, run a real docking engine, and stream interactions.",
            description=(
                "Runs the full docking-EXECUTION pipeline (DD-047): "
                "ligand-library preparation (SDF/MOL2/SMILES/.smi/CSV/"
                "TSV/XLSX) -> engine-native preparation -> a real docking "
                "engine subprocess -> the EXISTING, unmodified docking-"
                "output adapter for that engine -> an absolute, engine-"
                "aware score-threshold gate (never --top-percent/--top-n, "
                "which need the full candidate population upfront -- see "
                "docs/DESIGN_DECISIONS.md DD-024) -> reconstruction -> "
                "PLIP -> normalized interactions.csv, streamed one ligand "
                "at a time. Prepared inputs and raw docking output are "
                "transient by default -- nothing is kept unless "
                "--keep-prepared-inputs/--keep-raw-docking-output is "
                "given. One ligand's failure at any stage never aborts "
                "the run. 'glide'/'gold' are not supported here (read-only-"
                "output only, see `interactions`/`screen` --engine "
                "glide/gold) -- Dock2MD cannot execute Schrodinger's or "
                "CCDC's commercial software. 'DD-nnn' in this help is a "
                "design-decision number recorded in docs/DESIGN_DECISIONS.md; "
                "you can ignore it when using the tool."
            ),
        )
        parser.add_argument(
            "--config", type=Path, default=None,
            help="Master workflow YAML (DD-049/DD-050): docking + optional "
                 "interaction-eligibility + optional compound-ranking, "
                 "producing final_ranking.csv. When given, receptor/ligands/"
                 "output/score-threshold and other settings come from the "
                 "YAML; an explicitly-passed CLI scalar overrides its YAML "
                 "value (CLI > YAML > native > defaults), except a physical "
                 "box, which is a hard conflict if defined in both places.",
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
                 "candidate's best pose must satisfy this cutoff "
                 "(direction resolved from the engine's own "
                 "ScoreDirection) to proceed to reconstruction/PLIP. "
                 "Required unless --config is given; with --config and no "
                 "active score_gate.threshold, every pose passes.",
        )
        parser.add_argument(
            "-o", "--output", required=False, default=None, type=Path,
            help="Master interaction CSV path: a FILE name ending in .csv, not a folder "
                 "(unlike build/batch/dock/screen, where -o is a folder). run_manifest.json, "
                 "PROVENANCE.md and CITATION.txt are written in the current directory "
                 "(output.run_manifest in the YAML moves them). A companion "
                 "'<name>.summary.csv' and the interaction coordinates, "
                 "'<name>.coordinates.csv', are written alongside it. Required "
                 "unless --config supplies output.interactions_csv.",
        )
        self._add_docking_engine_args(parser)
        #
        # DD-297: one folder per KIND of file, every compound's files side by
        # side. Each kind is its own switch, and each has an explicit OFF
        # (`--no-keep-*`) so a command line can turn off what a --config YAML
        # turned on -- the override table only forwards values that are not
        # None, and `--keep-complexes false` would be a folder named "false".
        #
        for flag, dest, folder, what in (
            ("--keep-complexes", "keep_complexes", "complexes",
             "each reconstructed protein+ligand complex PDB, one file per pose"),
            ("--keep-raw-docking-output", "keep_raw_docking_output", "poses",
             "each ligand's raw docking-engine pose file(s)"),
            ("--keep-ligand-structures", "keep_ligand_structures", "ligands",
             "the 3-D SDF of every docked ligand -- what a pose needs to be "
             "re-analysed or handed to MD. Default: ON whenever poses or complexes "
             "are kept; pass --no-keep-ligand-structures to turn it off"),
            ("--keep-prepared-inputs", "keep_prepared_inputs", "docking_inputs",
             "what each ligand was docked from (the engine's docking input), plus "
             "the prepared receptor under receptor/"),
        ):
            parser.add_argument(
                flag, nargs="?", type=Path, const=True, default=None, dest=dest,
                help=f"Permanently save {what}. Bare flag saves under "
                     f"<interactions_csv dir>/{folder}/ (all compounds' files "
                     "side by side); give a directory to choose the location. "
                     "Default: transient, nothing kept.",
            )
            parser.add_argument(
                "--no-" + flag[2:], action="store_const", const=False, default=None, dest=dest,
                help=f"Do not save these, even if the --config YAML turns {flag} on.",
            )
        parser.add_argument(
            "--overwrite", action="store_true",
            help="Allow replacing an existing interactions CSV and/or its "
                 "companion summary CSV. Default: fail before writing "
                 "anything if either already exists. Conflicts only with "
                 "--resume always (which requires the very checkpoint "
                 "--overwrite destroys); with the default --resume auto it "
                 "simply wins and the checkpoint is ignored. Also clears a "
                 "previous run's NNNN/<index>_<id>/ subdirectories under "
                 "each --keep-* directory.",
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
            help="How to treat an interrupted run's outputs at the same "
                 "paths. 'auto' (default) continues a resumable checkpoint "
                 "and starts fresh when nothing has been written yet; "
                 "'always' requires a resumable checkpoint and fails if "
                 "there is none; 'never' ignores checkpoints entirely. The "
                 "bare flag means 'always' -- if you typed --resume, you are "
                 "asserting there is something to resume. Already-completed "
                 "compounds (anything other than a genuine per-compound "
                 "failure) are skipped, not reprocessed, and a resume is "
                 "refused if this invocation's configuration/Dock2MD version "
                 "doesn't match the run that produced the existing outputs. "
                 "Same 'execution: {resume: auto|always|never}' key also "
                 "settable via --config YAML.",
        )
        parser.add_argument(
            "--quiet", action="store_true",
            help="Suppress INFO-level log messages. Warnings and errors "
                 "are still shown.",
        )
        self._add_execution_arguments(parser, config_flag="--config")

    def _require_dispatchable_config(self, args: argparse.Namespace) -> None:
        """
        `--execution` needs a workflow file, because a dispatch stages
        that file's own directory.

        One owner, two call sites, and the second one exists for a
        real reason found by testing: `md run`'s Quick MD path builds
        and VALIDATES its config before `_dispatch_run` is reached, so
        `md run --complex missing.pdb --execution p.yaml` reported
        "'--complex' does not point to a real file" -- true, and
        useless, because the run was never dispatchable at all. The
        check is therefore also made early, before any config is
        constructed. Duplicating the message at both sites instead
        would be exactly the divergence DD-142 removed.
        """
        if getattr(args, "execution", None) is None:
            return
        if getattr(args, "config", None) is not None:
            return
        #
        # `run` names its workflow file with --config and `md run`
        # takes it positionally, so the message names both spellings
        # rather than one command's.
        #
        self.parser.error(
            "--execution requires a workflow file. A dispatch stages that "
            "file's own directory and runs the ordinary command inside it on "
            "the far side, so there must be a file to stage and to name. Use "
            "`dock2md run --config <file>` or `dock2md md run <file>` -- the "
            "flag-only forms (--receptor/--ligands, or the Quick MD "
            "--complex/--ligand) cannot be dispatched."
        )

    def _dispatch_run(
        self,
        args: argparse.Namespace,
        *,
        resolved_config,
        invoke: Callable[[], None],
        default_download_trajectories: bool = False,
        after_retrieval: Optional[Callable[[], None]] = None,
    ) -> int:
        """
        Route a `run` invocation through `DispatchEngine`.

        With no `--execution` this resolves to the attached local
        backend, whose `submit` CALLS `invoke()` directly in this
        process -- the same call `cli.py` made before this layer
        existed. Tracebacks, exit codes, `KeyboardInterrupt` and the
        progress writer are therefore unchanged by construction, and a
        `RunEngine` exception propagates as itself rather than as a
        dispatch error.
        """
        from ..dispatch import build_staging_plan, load_execution_profile, resolve_backend
        from ..dispatch.backend import RunCommand
        from ..dispatch.engine import DispatchEngine
        from ..dispatch.profile import ExecutionProfile

        if args.execution is None:
            if args.detach or args.execution_dry_run:
                self.parser.error(
                    "--detach and --execution-dry-run require --execution: "
                    "there is nothing to detach from or preview without a "
                    "profile naming where the run should happen."
                )
            profile = ExecutionProfile.default_local()
        else:
            self._require_dispatchable_config(args)
            profile = load_execution_profile(args.execution)

        remote = profile.crosses_process_boundary
        plan = build_staging_plan(
            config_path=args.config,
            resolved_config=resolved_config,
            upload_exclude=profile.transfer.upload_exclude,
            download_results=profile.transfer.download_results,
            #
            # DD-144: the profile records "did not say" as None; the
            # COMMAND supplies the default. `run` produces no
            # trajectories, `md run`'s trajectory is the result. An
            # explicit value in the profile always wins.
            #
            download_trajectories=(
                default_download_trajectories
                if profile.transfer.download_trajectories is None
                else profile.transfer.download_trajectories
            ),
            download_logs=profile.transfer.download_logs,
            download_on_failure=profile.transfer.download_on_failure,
            #
            # Only a run that is genuinely relocated has to be
            # relocatable. Refusing an absolute receptor path for a
            # local run would break existing users for no reason at
            # all -- nothing is being moved.
            #
            enforce_portability=remote,
        )

        command = RunCommand(
            argv=self._remote_argv(args, plan),
            workdir_relative=".",
            in_process=invoke,
        )

        backend = resolve_backend(profile, detach=args.detach)

        if args.execution_dry_run:
            self._print_execution_plan(profile, plan, command, backend)
            return 0

        engine = DispatchEngine(
            backend, profile, detach=args.detach,
            # Progress narration only when a profile was supplied --
            # a bare `dock2md run` must not gain new output.
            emit=None if args.execution is None else (lambda msg: print(msg, file=sys.stderr)),
        )
        result = engine.run(plan, command)
        #
        # DD-144: artifact lines belong here rather than inside
        # `invoke`, because for a dispatched run the files only exist
        # locally once `download` has happened -- and for `--detach`
        # they do not exist locally at all, so claiming a path would be
        # a lie. For an attached local run this fires immediately after
        # the in-process call, in the same order and with the same text
        # as before this layer existed.
        #
        if after_retrieval is not None and result.succeeded and not result.detached and result.downloaded:
            after_retrieval()
        return 0 if (result.succeeded or result.detached) else 1

    @staticmethod
    def _remote_argv(args: argparse.Namespace, plan) -> tuple[str, ...]:
        """
        The command line to run on the far side, derived from the one
        the user actually typed (`sys.argv`) rather than rebuilt from
        parsed values.

        Reconstructing it field by field would mean maintaining a
        second, silently-drifting copy of every flag `run` accepts --
        the exact defect DD-142 removed for CLI-to-YAML overrides, and
        one whose failure mode here is a remote run that quietly omits
        a flag and produces different science. Taking the real argv
        cannot drift. Only two edits are applied: the dispatch-only
        flags are dropped (they describe this invocation, not the
        remote one), and `--config` is rewritten to its path relative
        to the staging root, since the local absolute path does not
        exist on the execution host.
        """
        argv = list(sys.argv[1:])
        out: list[str] = ["dock2md"]
        #
        # DD-144: the config file is named differently by the two
        # commands -- `run --config workflow.yaml` versus `md run
        # workflow.yaml` as a positional. Rather than special-casing
        # each spelling (and acquiring a third when a future command
        # invents one), any token that RESOLVES to the config file is
        # rewritten. That is spelling-agnostic by construction, and it
        # is the same reason this function reads sys.argv at all
        # instead of rebuilding a command from parsed values.
        #
        target = Path(args.config).resolve() if getattr(args, "config", None) else None

        skip_next = False
        for token in argv:
            if skip_next:
                skip_next = False
                continue
            if token == "--execution":
                skip_next = True
                continue
            if token.startswith("--execution=") or token in ("--execution-dry-run", "--detach"):
                continue
            if target is not None and token.startswith("--config="):
                out.append(f"--config={plan.config_relative}")
                continue
            if target is not None and not token.startswith("-"):
                try:
                    if Path(token).resolve() == target:
                        out.append(plan.config_relative)
                        continue
                except OSError:  # not a usable path; it was never the config
                    pass
            out.append(token)
        return tuple(out)

    def _print_execution_plan(self, profile, plan, command, backend) -> None:
        from ..dispatch.scheduler import DirectScheduler

        scheduler = getattr(backend, "scheduler", DirectScheduler())
        print("Execution plan (dry run -- nothing was created, copied, or submitted)")
        print(f"  profile        : {profile.source or '(built-in default: local, attached)'}")
        print(f"  backend        : {profile.backend}")
        print(f"  scheduler      : {profile.scheduler}")
        if profile.connection is not None:
            print(f"  destination    : {profile.connection.destination}")
            print(f"  remote workdir : {profile.remote_workdir}")
        print(f"  transfer       : {profile.transfer.method}")
        print(f"  staging root   : {plan.root}")
        print(f"  config (remote): {plan.config_relative or '(none -- flag-only invocation)'}")
        print(f"  upload exclude : {', '.join(plan.upload.exclude) or '(none)'}")
        print(f"  download       : {'enabled' if plan.download_enabled else 'disabled'}"
              f"{', on failure too' if plan.download_on_failure else ''}")
        print(f"  download skip  : {', '.join(plan.download.exclude) or '(nothing excluded)'}")
        print()
        print(f"  command        : {command.describe()}")
        if profile.crosses_process_boundary:
            print()
            print("  job script:")
            script = scheduler.render_script(command, profile.resources, profile.environment)
            for line in script.splitlines():
                print(f"    {line}")
        else:
            print()
            print("  (attached local run: called in this process, no job script)")

    def _run_run(self, args: argparse.Namespace) -> int:
        if args.config is not None:
            return self._run_run_workflow(args)

        if args.filter_config is not None:
            self.parser.error("--filter-config requires --config.")

        if (args.receptor is None or args.ligands is None
                or args.output is None or args.score_threshold is None):
            self.parser.error(
                "--receptor, --ligands, --output, and --score-threshold are "
                "required unless --config is given."
            )

        #
        # DD-051 §2: --engine/--gnina-score/--box-padding/--box-size/
        # --n-conformers default to `None` at the parser level (so
        # `--config` can tell "omitted" from "explicitly given", see
        # `_run_run_workflow`). For this legacy, no-`--config` path, a
        # `None` here means "use RunConfig's own field default" -- simply
        # omitting the kwarg lets the dataclass default apply, so this
        # path's effective defaults (vina/cnnscore/4.0/20x20x20/15) are
        # byte-for-byte unchanged from before this checkpoint.
        #
        from ..workflow_config import RETENTION_SUBDIRS, _resolve_ligand_structures, _resolve_retention

        keep_complexes = _resolve_retention(
            "keep_complexes", args.keep_complexes, RETENTION_SUBDIRS["keep_complexes"], args.output,
        )
        keep_raw_docking_output = _resolve_retention(
            "keep_raw_docking_output", args.keep_raw_docking_output,
            RETENTION_SUBDIRS["keep_raw_docking_output"], args.output,
        )

        config_kwargs = dict(
            receptor=args.receptor,
            ligands=args.ligands,
            csv_output=args.output,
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
            #
            # DD-131: this path constructs RunConfig DIRECTLY, bypassing
            # load_workflow_config's conversion boundary, so a bare
            # `--keep-complexes` (const=True) must be resolved here too.
            # Delegated to the same `_resolve_retention` the YAML layer
            # uses -- the derivation rule has exactly one owner, and
            # re-deriving it here would be the very duplication DD-132
            # exists to remove.
            #
            keep_complexes=keep_complexes,
            keep_prepared_inputs=_resolve_retention(
                "keep_prepared_inputs", args.keep_prepared_inputs,
                RETENTION_SUBDIRS["keep_prepared_inputs"], args.output,
            ),
            keep_raw_docking_output=keep_raw_docking_output,
            keep_ligand_structures=_resolve_ligand_structures(
                args.keep_ligand_structures, keep_complexes, keep_raw_docking_output, args.output,
            ),
            overwrite=args.overwrite,
            overwrite_manifest=args.overwrite_manifest,
            strict=args.strict,
            #
            # DD-133: `None` means the flag was not given, which is what
            # makes CLI-beats-YAML precedence expressible for a
            # three-valued option. This path has no YAML to fall back to,
            # so an omitted flag lands directly on the default -- named
            # here rather than left to RunConfig so the two spellings of
            # "not specified" resolve identically.
            #
            resume=args.resume or "auto",
            quiet=args.quiet,
            **self._cli_execution_kwargs(args, dock_only=False),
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
            config = RunConfig(**config_kwargs)
        except ValueError as exc:
            # DD-464: e.g. no box mode given -- a usage error, not a traceback.
            self.parser.error(str(exc))
        # F7: the workflow-file path prints this from the loader; here the threshold came from flags.
        from ..workflow_config.loader import score_threshold_sign_warning

        sign_warning = score_threshold_sign_warning(
            config.engine, config.gnina_score, config.score_threshold,
        )
        if sign_warning:
            print(f"Warning: {sign_warning}")
        return self._dispatch_run(
            args, resolved_config=config, invoke=lambda: _cli_ns().RunEngine(config).run(),
        )

    def _run_run_workflow(self, args: argparse.Namespace) -> int:
        """
        `dock2md run --config workflow.yaml` -- the master workflow path
        (DD-049/DD-050). Explicitly-passed CLI scalars override their YAML
        values (CLI > YAML > native > defaults); a physical box specified
        in both places is a hard conflict, not a precedence merge.

        DD-051 §2: `--engine`/`--gnina-score`/`--box-padding`/`--box-size`/
        `--n-conformers` now participate in this same precedence (all five
        default to `None` at the parser level so an omitted flag is
        distinguishable from an explicit one -- previously they were
        silently excluded from `overrides` entirely because their old,
        non-`None` argparse defaults made that distinction impossible).
        """

        from ..workflow_config import WorkflowConfigError, load_workflow_config

        # Only sentinels (default None / store_true) can be distinguished
        # from a real user override, so only those participate in precedence.
        #
        # DD-142: one shared collector, replacing this command's own
        # hand-maintained list. That list had already diverged from
        # `dock`'s -- it forwarded DD-130's preparation flags and `dock`'s
        # did not -- and neither forwarded DD-141's smiles_column/
        # id_column/sheet. The table is now the single owner.
        #
        # `--output` -> `csv_output` stays here: for `run` the output IS
        # the interactions CSV, while for `dock` the same flag means
        # keep_raw_docking_output. That difference is what each command
        # is, not an override they share.
        #
        overrides = self._collect_workflow_overrides(args)
        overrides["overwrite"] = args.overwrite
        overrides["overwrite_manifest"] = args.overwrite_manifest
        overrides["strict"] = args.strict
        if args.output is not None:
            overrides["csv_output"] = args.output

        try:
            workflow = load_workflow_config(
                args.config, cli_overrides=overrides, filter_config=args.filter_config,
            )
        except WorkflowConfigError as exc:
            self.parser.error(f"workflow config: {exc}")
            return 2  # unreachable (parser.error exits), kept for clarity

        # DD-074A: one deprecation warning per old-vocabulary key/shape
        # actually present (docs/RANKING_REDESIGN_PROPOSAL.md §8) -- never a
        # failure, mirrors the existing `Warning: {warning}` convention
        # `dock2md compare` already uses for LigandComparator's warnings.
        for warning in workflow.deprecation_warnings:
            print(f"Warning: {warning}")
        if getattr(workflow, "ranking_spec", None) is not None and not getattr(args, "quiet", False):
            print(describe_ranking_recipe(workflow.ranking_spec))

        #
        # DD-054B: 'flexible_docking' now has real receptor-preparation
        # support (vina/smina/gnina) -- the DD-054A CLI-level execution
        # refusal is gone. RunConfig.flexible_residues already carries
        # the resolved residue list (set by load_workflow_config above);
        # an unsupported engine (autodock4/rdock) is rejected inside its
        # own DockingRunner.prepare_receptor instead, mirroring every
        # other mandatory per-engine gate (DD-046).
        #
        return self._dispatch_run(
            args,
            resolved_config=workflow.run_config,
            invoke=lambda: _cli_ns().RunEngine(workflow.run_config, workflow=workflow).run(),
        )

