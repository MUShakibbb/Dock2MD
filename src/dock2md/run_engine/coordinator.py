from __future__ import annotations

import json
import logging
import multiprocessing
import tempfile
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait
from concurrent.futures.process import BrokenProcessPool
from dataclasses import field
from logging.handlers import QueueListener
from pathlib import Path
from typing import Any, Optional

from .. import __version__
from ..dependency_tracking import merge_dependency_events, reset_dependency_tracking
from ..docking_engine_adapter import get_engine_adapter
from ..docking_runner import BoxProvenance, DockingBox, get_docking_runner
from ..engine import BuildEngine
from ..exceptions import DockingRunnerError
from ..interaction_dataset import InteractionDatasetWriter, ProcessingSummaryRecord
from ..receptor_ligand_extraction import extract_and_clean_receptor, identify_receptor_bound_ligand
from .. import resume as resume_module
from ..reference_box import (
    _box_from_coordinates, compute_reference_autobox, compute_residue_autobox,
    require_box_encloses_receptor,
)
from ..ligand_preparer import (
    RUN_ENGINE_SALT_OPTION_HINT,
    RUN_ENGINE_UNDEFINED_STEREO_OPTION_HINT,
    LigandCandidate,
    LigandPreparer,
    apply_admet_filter,
    apply_property_filter,
    apply_structural_alert_filter,
    validate_duplicate_integrity,
)
from ..output_preflight import (
    check_existing_outputs, check_manifest_ownership, check_output_collisions, manifest_owner,
)
from ..validation import classify_checkpoint, resolve_resume_decision
from ..reference_resolution import ensure_reference_fingerprint
from ..validate_config import resolve_reference_preflight
from ..ranking import CompoundRankingRow, RankingError, metric_direction, rank_compounds, write_final_ranking_csv
from ..publication_provenance import format_dependency_summary_lines, write_citation_file, write_provenance_markdown
from ..run_manifest import (
    FunnelCounts,
    RunManifest,
    RunStageDetail,
    build_effective_configuration,
    capture_run_provenance,
    capture_run_user_input_digests,
)
from ..utils import BuildConfig, BuildMode, ChemistryBasis, RunConfig

from .pipeline import CompoundResult, _execute_candidate_pipeline
from .preparation import CandidatePreparation, _iter_chunks, _prepare_chunk
from .termination import descendant_pids, terminate_children_on_sigterm, terminate_descendants
from ..docking_reliability import FLAG_BROKEN_BOND, FLAG_SEPARATOR, summarise_flags
from .file_stems import with_file_stems
from .retention import (
    _check_retention_roots_apart, _clear_owned_retention_trees, _resolve_retention_layout,
)
from .workers import _apply_cpu_throttle, _init_worker_from_kwargs, _worker_execute_chunk, _worker_execute_one

logger = logging.getLogger(__name__)

# DD-297: AutoDock4 grid-map files in the receptor workspace; regenerable, not retained.
_RECEPTOR_GRID_SUFFIXES = frozenset({".map", ".fld", ".xyz", ".glg"})

# DD-297: the retained-output switches, one folder of files per kind.
_RETENTION_ROLES = (
    "keep_complexes", "keep_prepared_inputs", "keep_raw_docking_output", "keep_ligand_structures",
)

#
# DD-058D: a small, dedicated maximum on how many times a broken
# worker pool will be reconstructed-and-resubmitted before the run
# aborts -- see _run_candidates_parallel. Frozen at 1 by DD-058C's
# revised policy ("one controlled pool reconstruction attempt"), not
# YAML-exposed (an implementation constant, not a scientific/workflow
# parameter).
#
_MAX_POOL_RECONSTRUCTIONS = 1


#
# DD-126: the current value of the automatic ligand-preparation chunk
# size. An implementation detail, deliberately not frozen by DD-126
# itself and not user-configurable through YAML -- it may change as
# benchmarking improves, precisely because no scientific result depends
# on it (every DD-126 invariant holds at every value).
#
# Chosen from the measured amortization curve: engine preparation
# startup is ~1.55 s, so at 32 ligands the amortized share (~0.05 s) is
# already below the ~0.08 s marginal per-ligand cost. Larger chunks buy
# almost nothing while costing bounded memory, more work discarded on
# interruption, and coarser load balancing across workers.
#
_DEFAULT_PREPARE_BATCH_SIZE = 32

# F-R1/F-R3: with several workers the default chunk of 32 is also the unit of scheduling, progress and
# checkpointing, and a worker returns nothing until it has docked all 32. 100 compounds on 8 workers made
# 4 chunks, so 4 workers ran and the other 4 cores idled; the first rows reached the output only when some
# worker had docked 32 compounds in a row (a 22-minute run lost everything to a SIGTERM before one
# existed). The chunk is therefore sized so every worker gets about this many.
_CHUNKS_PER_WORKER = 4


def _parallel_chunk_size(configured: Any, default: int, candidates: int, workers: int) -> int:
    """
    The preparation chunk for a parallel run. An explicit `prepare_batch_size` is used as given. In the
    default (auto) case the chunk shrinks so there are about `_CHUNKS_PER_WORKER` per worker, never above
    the default of 32 and never below 1. Scheduling only: the same compounds, in the same order, with the
    same per-compound work (DD-126 invariants I-3/I-7/I-10), so no result changes.
    """

    if configured is not None:
        return int(configured)
    if workers <= 1 or candidates <= 0:
        return default
    return max(1, min(default, -(-candidates // (workers * _CHUNKS_PER_WORKER))))


def refuse_if_nothing_succeeded(writer: Any, *, resuming: bool) -> None:
    """
    F-D4 (DD-372): a `run`/`dock` in which every compound it processed failed ends with an error, not exit 0.

    `writer.summarized` and `writer.succeeded` are DD-331's tallies: a compound filtered before docking
    or one that analysed to "zero_interactions" is not a failure, so a run in which everything was
    filtered, or nothing was discovered, is not refused here. A RESUMED run is judged on nothing: its
    tally holds only the compounds this invocation re-attempted, and the earlier invocation's successes
    are in the file but not in the count.
    """

    if resuming or not writer.summarized or writer.succeeded:
        return
    raise DockingRunnerError(
        f"No compound was processed successfully -- 0 of {writer.summarized} processed "
        f"compound(s) produced a result; every one failed (see the warnings above and the 'failed' "
        f"rows in '{writer.summary_path.name}'). Every output was still written, and the run is recorded "
        "as complete, so running it again after fixing the cause needs --overwrite."
    )


def report_partial_failure(writer: Any, *, strict: bool, resuming: bool) -> None:
    """
    F4 (review of 2026-11-12): the exit status stays 0 unless every compound failed (DD-372), so a
    run in which SOME compounds failed, or in which none passed the score gate, looked like a clean
    success to a script. Without `--strict` that is one WARNING that names the counts and the flag; with
    `--strict` it is an error (exit 1). Called after `refuse_if_nothing_succeeded`, so every output is
    already written and only the exit status changes. A RESUMED run is judged on nothing, for the
    reason `refuse_if_nothing_succeeded` gives.
    """

    if resuming:
        return
    failed = writer.summarized - writer.succeeded
    passed = writer.succeeded - getattr(writer, "gated", 0) - getattr(writer, "filtered", 0)
    if failed == 0 and (passed > 0 or not strict):
        return
    if failed:
        problem = (
            f"{failed} of {writer.summarized} processed compound(s) failed (see the warnings above and "
            f"the 'failed' rows in '{writer.summary_path.name}')"
        )
    elif writer.summarized:
        problem = f"none of the {writer.summarized} processed compound(s) passed the score gate or the compound filters"
    else:
        problem = "no compound was processed"
    if strict:
        raise DockingRunnerError(
            f"--strict: {problem}. Every output was still written; without --strict this run exits 0."
        )
    logger.warning(
        "%s. Without --strict the exit status is 0 unless every compound failed (`dock` also exits 1 "
        "when none passed the score gate); pass --strict to make this an error.", problem[0].upper() + problem[1:],
    )


class RunEngine:
    """Runs the full ligand-library -> real docking execution -> interaction-analysis pipeline."""

    def __init__(self, config: RunConfig, *, workflow=None):
        self.config = config
        #
        # Optional master-workflow context (DD-049/DD-050). `None` for the
        # plain `dock2md run` CLI path -- in which case there is no
        # ranking pass and no final_ranking.csv (`_finalize_ranking` is
        # only reached when `workflow` is not `None`, `run()`).
        #
        # DD-135: the run MANIFEST is no longer part of that list.
        # `_write_run_manifest` is now gated on this run's own
        # `config.run_manifest`, so both entry points produce the same
        # reproducibility record -- gating it on workflow presence is
        # what made an optional artifact decide whether a finished run
        # could even be recognised as finished. This is
        # behaviorally, not byte-identically, backward-compatible: DD-050
        # §1 additively appends a `heavy_atom_count` trailing column to
        # every `interactions.summary.csv` this checkpoint writes,
        # regardless of `workflow` -- existing DictReader-based readers are
        # unaffected (unknown trailing columns are ignored), but the raw
        # CSV bytes differ from a pre-checkpoint run. When present, its
        # `run_config` IS `config` (the CLI builds them together).
        #
        self._workflow = workflow
        self._ranking_active = bool(workflow is not None and workflow.ranking_spec is not None)
        self._eligibility_active = bool(
            workflow is not None and getattr(workflow, "eligibility_expression", None) is not None
        )
        self._persist_ranking_state = self._ranking_active or self._eligibility_active
        #
        # Dock-only mode stops each candidate right after docking -- no
        # interaction records are ever produced. Ranking stays active: the
        # loader has already refused every metric that needs interaction
        # data or the reconstructed complex, so what is left ranks on the
        # docking score alone, and the dock-only stop point in
        # `pipeline.py` builds the row from the docked pose.
        #
        self._ranking_rows: list[CompoundRankingRow] = []
        #
        # DD-183 item 5 follow-up: cache for the automatic reference
        # preflight (`_run_reference_preflight`, called at the top of
        # `run()`, before any docking begins) -- `_finalize_ranking`
        # reuses this instead of resolving the reference a second time.
        # `_reference_preflight_done` distinguishes "not run yet" from
        # "ran and found no reference configured" (both leave
        # `_resolved_reference_fingerprint` as `None`).
        #
        self._reference_preflight_done: bool = False
        self._resolved_reference_fingerprint = None
        #
        # DD-058E: coordinator-owned ranking-state writer, opened
        # inside run() only when ranking is active; None otherwise --
        # initialized here so run()'s finally block always has a real
        # attribute to check, even if an exception is raised before
        # run() itself ever assigns a real value.
        #
        self._ranking_state_writer: Optional[resume_module.RankingStateWriter] = None
        self._resume_used: bool = False
        self._resumed_compound_count: Optional[int] = None
        # DD-133: the mode asked for and the checkpoint state actually
        # found, both recorded in the manifest so the resume decision is
        # reconstructible from it alone. Initialized here so the manifest
        # writer always has real attributes, same discipline as
        # `_ranking_state_writer` above.
        self._resume_mode: str = config.resume
        self._checkpoint_state: Optional[str] = None
        self._funnel = FunnelCounts(
            discovered_compound_count=0, property_filter_rejected_compound_count=0,
            admet_prediction_rejected_compound_count=0,
            selected_compound_count=0,
            rejected_compound_count=0, eligible_compound_count=0,
            ineligible_compound_count=0, reconstruction_success_count=0,
            reconstruction_failure_count=0, plip_success_count=0,
            plip_failure_count=0,
        )

        self._engine_adapter = get_engine_adapter(config.engine, gnina_score=config.gnina_score)
        self._runner = get_docking_runner(config.engine, **config.runner_kwargs)
        self._ligand_preparer = LigandPreparer(
            n_conformers=config.n_conformers, seed=config.embedding_seed,
            optimize_existing_3d=config.optimize_existing_3d, allow_salts=config.allow_salts,
            salt_option_hint=RUN_ENGINE_SALT_OPTION_HINT,
            undefined_stereo=config.undefined_stereo,
            undefined_stereo_option_hint=RUN_ENGINE_UNDEFINED_STEREO_OPTION_HINT,
        )
        self._prepare_batch_size = (
            _DEFAULT_PREPARE_BATCH_SIZE if config.prepare_batch_size is None
            else config.prepare_batch_size
        )

        #
        # DD-054D: receptor-embedded autobox mode identifies the ligand
        # and writes a cleaned receptor -- real file I/O that needs the
        # same collision/overwrite safety checks `run()` already applies
        # to interactions_csv/final_ranking_csv, so it's deferred to the
        # start of `run()` rather than done here. `self._box`/
        # `self._receptor_path` stay unresolved (None/original receptor)
        # until then. Every OTHER box mode (explicit center, separate-
        # file autobox, receptor-centroid default) is COMPLETELY
        # UNCHANGED -- resolved here exactly as before, so `self._box`
        # remains available immediately after construction for those
        # modes (real existing tests rely on this, e.g.
        # test_real_vina_autobox_execution).
        #
        self._receptor_path = config.receptor
        self._box = None if config.autobox_receptor else self._resolve_box(config)

        self._build_config = BuildConfig(
            receptor=self._receptor_path,
            docking=config.receptor,  # placeholder, overwritten per-candidate below
            ligand=None,
            output_directory=config.keep_complexes or Path(tempfile.gettempdir()),
            poses=str(1),
            mode=BuildMode.MD,
            include_hetatm=config.include_hetatm,
            overwrite=True,
            validate=config.validate,
            engine=config.engine,
            gnina_score=config.gnina_score,
        )
        self._build_engine = BuildEngine(self._build_config, engine_adapter=self._engine_adapter)

    # ------------------------------------------------------

    @property
    def funnel(self) -> FunnelCounts:
        """
        Read-only view of the identity-level lifecycle funnel (see
        `FunnelCounts`), fully populated once `run()` returns. Exposed so
        a caller (e.g. the `dock` CLI command) can tell "ran with no
        errors" apart from "ran, but nothing survived the pipeline"
        without reaching into the private `self._funnel` attribute.
        """
        return self._funnel

    @staticmethod
    def _resolve_box(config: RunConfig) -> DockingBox:
        """
        DD-048: reference-ligand autobox mode, mutually exclusive with
        an explicit `--box-center` (enforced at `RunConfig` construction
        already). Falls back to the existing, unchanged receptor-
        centroid default when neither is given.
        """

        if config.autobox_ligand is not None:
            return compute_reference_autobox(config.autobox_ligand, padding=config.box_padding)

        # DD-128: box from named binding-site residues of the receptor.
        # Same box arithmetic as the reference-ligand branch above -- only
        # the atom selection differs (see reference_box.py).
        if config.autobox_residues:
            return compute_residue_autobox(
                config.receptor, config.autobox_residues, padding=config.box_padding,
            )

        # DD-464 (#502): `RunConfig` refuses a run with no box mode, so only
        # an explicit center reaches here. The receptor-centroid fallback is
        # gone; the explicit box now carries provenance, so the manifest
        # records where the box came from and not just its numbers.
        if config.box_center is None:
            raise DockingRunnerError(
                "No docking box mode resolved (DD-464): RunConfig should have "
                "refused this configuration."
            )
        return DockingBox(
            center=config.box_center,
            size=config.box_size,
            provenance=BoxProvenance(
                mode="explicit",
                computed_center=tuple(config.box_center),
                computed_size=tuple(config.box_size),
            ),
        )

    def _describe_box_source(self) -> str:
        """F-20 / DD-256: human-readable origin of `self._box`, for the overlap refusal."""

        provenance = self._box.provenance
        if provenance is None or provenance.mode == "explicit":
            return "an explicit box center/size (--box-center / docking.box.center)"
        if provenance.receptor_ligand_id is not None:
            return (
                f"the receptor-embedded ligand {provenance.receptor_ligand_id} "
                "(--autobox-receptor)"
            )
        if provenance.mode == "binding_site_residues":
            residues = ", ".join(provenance.residues or ())
            return f"binding-site residues {residues} (docking.box.autobox_residues)"
        return f"reference ligand '{provenance.reference_path}' (--autobox-ligand)"

    # ------------------------------------------------------

    def run(self) -> None:
        # F-R2: a SIGTERM to this process ends the workers and the docking-engine processes below it
        # before it exits, instead of orphaning them (see `termination.py`).
        with terminate_children_on_sigterm():
            self._run_unguarded()

    def _run_unguarded(self) -> None:
        #
        # Re-imported from the package rather than using the
        # module-level names bound above: tests monkeypatch
        # `dock2md.run_engine.discover_ligand_candidates` /
        # `.ensure_admet_available` on the PACKAGE object, and a plain
        # module-level call here would keep resolving to this file's
        # own binding, silently ignoring the patch.
        #
        from dock2md.run_engine import discover_ligand_candidates, ensure_admet_available

        # DD-172: fresh per-invocation dependency-use tracking -- this
        # run's `CITATION.txt`/`PROVENANCE.md` must report only what
        # THIS run invokes, never carry over a prior run's events from
        # the same process (relevant for tests and any future
        # in-process multi-run driver).
        reset_dependency_tracking()

        #
        # DD-056B: fail fast on a missing `admet-ai` install -- checked
        # BEFORE any candidate discovery/receptor work, driven purely by
        # the master `admet_prediction.enabled` switch, independent of
        # whether any individual endpoint underneath (e.g. `bbb`) is
        # itself turned on. Never silently proceeds as if ADMET were
        # disabled just because the optional dependency is absent.
        #
        if self.config.admet_prediction_enabled:
            ensure_admet_available()

        #
        # DD-183 item 5 follow-up: the automatic, silent whole-workflow
        # preflight -- resolves a configured `interaction_similarity`
        # pose-form reference NOW (one real PLIP call, seconds), before
        # any candidate discovery/ligand prep/docking begins, exactly
        # like the admet-availability check just above it. Raises
        # (a Dock2MDError subclass) straight out of `run()` on failure --
        # no docking has started yet, so this is a genuine fail-fast, not
        # a wasted-hours-of-compute discovery. `dock2md validate-config`
        # runs the identical check (`validate_config.
        # resolve_reference_preflight`) as an explicit, standalone
        # diagnostic; this is that same function, called automatically.
        #
        self._run_reference_preflight()

        interactions_csv = self.config.csv_output
        summary_csv = InteractionDatasetWriter.derive_summary_path(interactions_csv)
        output_roles = {
            "interactions": interactions_csv,
            "summary": summary_csv,
            "interaction_coordinates": InteractionDatasetWriter.derive_coordinates_path(
                interactions_csv
            ),
        }

        #
        # DD-054D: the cleaned receptor is preprocessing PROVENANCE, not
        # an optional docking artifact -- always written, participating
        # in the same collision/overwrite safety checks as every other
        # output, regardless of --keep-* retention flags.
        #
        cleaned_receptor_path = interactions_csv.parent / "receptor_autobox_cleaned.pdb"
        if self.config.autobox_receptor:
            output_roles["cleaned_receptor"] = cleaned_receptor_path

        #
        # DD-058F2: --keep-* roots are outputs Dock2MD writes
        # automatically, exactly like interactions_csv/summary_csv --
        # they belong in the same collision/existing-output safety
        # checks, never a separate "silently merge into whatever is
        # already there" policy. A directory that already exists still
        # refuses (matching every other output role) unless
        # --overwrite/--resume is given -- accumulating retained output
        # across genuinely separate runs into the same directory is now
        # an explicit choice (--overwrite), not an implicit default.
        #
        if self.config.keep_complexes is not None:
            output_roles["keep_complexes"] = self.config.keep_complexes
        if self.config.keep_prepared_inputs is not None:
            output_roles["keep_prepared_inputs"] = self.config.keep_prepared_inputs
        if self.config.keep_raw_docking_output is not None:
            output_roles["keep_raw_docking_output"] = self.config.keep_raw_docking_output
        if self.config.keep_ligand_structures is not None:
            output_roles["keep_ligand_structures"] = self.config.keep_ligand_structures

        #
        # DD-133: the resume decision is made HERE, once, by delegating
        # to validation.py -- what state the output location is in, and
        # what the configured mode says to do about it. `is_resuming` is
        # the ONE flag that gates every resume-specific branch below;
        # `self.config.resume` is never consulted again after this point,
        # and no downstream layer re-decides.
        #
        # DD-135: whether the prior run FINISHED is now a fact this
        # layer establishes and the classifier consumes, rather than a
        # path the classifier stats. Telling a finished run from an
        # interrupted one is what lets 'auto' be the default without
        # appending to outputs that are already final -- and that
        # question must be answerable no matter how the run was invoked.
        #
        # #179: before the checkpoint is classified, so a manifest that
        # belongs to another run is refused as such rather than surfacing
        # as a confusing "completed run" resume error.
        check_manifest_ownership(
            self._resolved_manifest_path(), interactions_csv,
            allow_foreign=self.config.overwrite_manifest,
        )

        run_provenance_path = resume_module.run_provenance_path(interactions_csv)
        checkpoint_state, checkpoint_detail = classify_checkpoint(
            primary=interactions_csv,
            companion=summary_csv,
            provenance=run_provenance_path,
            completed=self._prior_run_completed(run_provenance_path),
        )
        try:
            is_resuming = resolve_resume_decision(
                self.config.resume, checkpoint_state,
                overwrite=self.config.overwrite, detail=checkpoint_detail,
            )
        except ValueError as exc:
            # DD-132/DD-133: the rule is shared, the error vocabulary is
            # this layer's own. Translated, never restated.
            raise DockingRunnerError(str(exc)) from exc
        #
        # Real reproducibility provenance for _write_run_manifest below
        # -- the mode asked for, the state found, and whether a resume
        # actually happened, so the decision is reconstructible from the
        # manifest alone. `_resumed_compound_count` is filled in once
        # `completed` is known, further down.
        #
        self._resume_mode = self.config.resume
        self._checkpoint_state = checkpoint_state
        self._resume_used = is_resuming
        self._resumed_compound_count: Optional[int] = None

        check_output_collisions(output_roles)
        # DD-297: each kind of retained file has its own folder; `true`
        # derives them as siblings, an explicit path must not overlap another
        # kind or the results folder.
        _check_retention_roots_apart(
            {role: output_roles.get(role) for role in _RETENTION_ROLES},
            self.config.csv_output.parent,
        )
        if not self.config.overwrite and not is_resuming:
            check_existing_outputs(output_roles)

        #
        # DD-255 (Colab F-10): --overwrite replaces this run's outputs, and
        # each --keep-* root's '<NNNN>/<index>_<id>/' tree is one. Left in
        # place, a previous run's shards sat beside this run's and a
        # recursive `interactions -d` analysed both. Never on a resume:
        # completed compounds' shards are the checkpoint. Placed before
        # the autobox cleaned receptor, the resume fingerprint and the
        # CSV writer, so a refusal here has written nothing.
        #
        if self.config.overwrite and not is_resuming:
            _clear_owned_retention_trees({
                role: output_roles.get(role) for role in _RETENTION_ROLES
            })
            # DD-493: the previous run's completion artifacts go with them.
            self._clear_prior_completion_artifacts(interactions_csv)

        #
        # DD-270 (Colab F-19): the retained-output layout this invocation
        # writes -- the configured one for a fresh run, the one already on
        # disk for a resume (never mixing flat and sharded in one root).
        #
        self._retention_layout = _resolve_retention_layout(
            self.config.retention_layout,
            {
                role: output_roles.get(role)
                for role in _RETENTION_ROLES
            },
            is_resuming=is_resuming,
        )

        if is_resuming:
            #
            # DD-058E decision 9: fail fast on the FIRST mismatch among
            # dock2md_version / effective RunConfig -- CSV/ranking-state
            # header/schema checks happen when those files are actually
            # opened below, same "refuse rather than silently misparse"
            # discipline. Distinct from checkpoint CLASSIFICATION above:
            # that asks which files are present, this asks whether their
            # contents were produced by a compatible invocation.
            #
            resume_module.RunProvenance.read(run_provenance_path).check_compatible(
                self.config, __version__,
            )
            logger.info(
                "resume: '%s' checkpoint accepted, compatibility verified "
                "against '%s'.", checkpoint_state, run_provenance_path,
            )

        if self.config.autobox_receptor:
            candidate, audit_lines = identify_receptor_bound_ligand(
                self.config.receptor, explicit_id=self.config.autobox_receptor_ligand,
            )
            logger.info(
                "Automatically identified receptor-embedded ligand '%s' "
                "(%d heavy atoms) for autobox.",
                candidate.canonical_id, candidate.heavy_atom_count,
            )
            for line in audit_lines:
                logger.info("Other HETATM group considered and excluded: %s", line)

            ligand_coords, cleaned_text = extract_and_clean_receptor(self.config.receptor, candidate)
            cleaned_receptor_path.parent.mkdir(parents=True, exist_ok=True)
            cleaned_receptor_path.write_text(cleaned_text, encoding="utf-8")
            logger.info(
                "Wrote cleaned receptor (ligand '%s' removed, everything "
                "else preserved): %s",
                candidate.canonical_id, cleaned_receptor_path,
            )

            center, size = _box_from_coordinates(ligand_coords, padding=self.config.box_padding)
            self._box = DockingBox(
                center=center, size=size,
                provenance=BoxProvenance(
                    mode="reference_ligand",
                    reference_path=self.config.receptor,
                    reference_format=self.config.receptor.suffix.lower(),
                    padding=self.config.box_padding,
                    atom_count=len(ligand_coords),
                    computed_center=center,
                    computed_size=size,
                    receptor_ligand_id=candidate.canonical_id,
                ),
            )
            # Both receptor PREPARATION and reconstruction/PLIP must use
            # the cleaned receptor -- never the original, which still
            # contains the extracted ligand (see this module's own
            # design notes: using the uncleaned file for reconstruction
            # risks the co-crystallized ligand leaking into the
            # complex/PLIP analysis when --include-hetatm is set).
            self._receptor_path = cleaned_receptor_path
            self._build_config.receptor = cleaned_receptor_path

        candidates = discover_ligand_candidates(
            self.config.ligands, smiles_column=self.config.smiles_column,
            id_column=self.config.id_column, sheet=self.config.sheet,
            chemistry_reference=self.config.ligand_reference,
            # Issue #118: library loading shares the run's docking.timeout.
            timeout=self.config.runner_kwargs.get("timeout"),
            # DD-092: the docking-only capability docks a ready PDBQT
            # as-is; the full pipeline still needs reconstructed
            # chemistry, so it keeps DD-043's bare-PDBQT rejection.
            allow_bare_pdbqt_passthrough=self.config.dock_only,
        )
        logger.info("Discovered %d ligand candidate(s).", len(candidates))
        self._funnel.discovered_compound_count = len(candidates)

        #
        # DD-045: a hard, whole-library error for duplicate-ID/
        # different-chemistry conflicts -- raised before any real
        # docking begins, mirroring read_score_csv's whole-manifest
        # integrity check.
        #
        duplicate_flags = validate_duplicate_integrity(candidates)
        # DD-297: every retained file of a compound shares one name, decided
        # once for the whole library (and refused if two would collide)
        # before any docking, so a flat folder never overwrites silently.
        candidates = with_file_stems(candidates)

        #
        # DD-055A: one whole-library, embedding-free filtering pass,
        # BEFORE receptor preparation and BEFORE any ligand preparation/
        # docking -- mirrors validate_duplicate_integrity's own shape.
        # `filtered_indices` are ORIGINAL `candidates` indices (never
        # re-enumerated), so `duplicate_flags` (also original-index-
        # keyed) stays correctly aligned below. `property_filter_rejections`
        # is flushed through the EXISTING ProcessingSummaryRecord/writer
        # mechanism once the writer opens -- never a second reporting
        # system (DD-055 PART 6/7).
        #
        filtered_indices, property_filter_rejections = apply_property_filter(
            candidates, self.config.property_filter,
        )
        self._funnel.property_filter_rejected_compound_count = len(property_filter_rejections)

        # DD-270/DD-297: flat puts every compound's file of one kind in one
        # folder; for very large libraries say how to bucket them. A hint,
        # never a refusal -- no wrong result can come of either layout.
        if (
            self._retention_layout == "flat" and len(candidates) > 10_000
            and any(getattr(self.config, role) for role in _RETENTION_ROLES)
        ):
            logger.info(
                "%d candidates with the flat retained-output layout: each --keep-* "
                "folder will hold one file per compound. Set "
                "'output.retention_layout: sharded' to bucket them by 1000.", len(candidates),
            )

        #
        # DD-056B: ADMET prediction runs immediately after property_filter,
        # on property_filter's SURVIVORS only (pipeline position: Property
        # filter -> BBB prediction -> Ligand preparation, DD-056A/DD-056B) --
        # same whole-library, embedding-free, before-receptor-preparation
        # shape as property_filter itself, one batched ADMET-AI call. Local
        # indices (into the property_filter-survivor sublist) are mapped
        # back to ORIGINAL `candidates` indices immediately, so
        # `filtered_indices` keeps meaning exactly what every downstream
        # consumer (duplicate_flags lookups, the summary-writing loop,
        # receptor-preparation-skip decision below) already expects: an
        # original-index list, never re-enumerated.
        #
        survivors = [candidates[index] for index in filtered_indices]
        admet_passed_local, admet_rejections_local = apply_admet_filter(
            survivors, self.config.admet_endpoint_thresholds,
        )
        admet_rejections = [
            (filtered_indices[local_index], message)
            for local_index, message in admet_rejections_local
        ]
        filtered_indices = [filtered_indices[local_index] for local_index in admet_passed_local]
        self._funnel.admet_prediction_rejected_compound_count = len(admet_rejections)

        #
        # DD-163: structural-alert (PAINS/BRENK/NIH/ZINC) pass, on
        # admet_prediction's SURVIVORS -- same whole-library,
        # embedding-free, before-receptor-preparation shape and local-
        # to-original-index remapping as property_filter/admet_prediction
        # immediately above.
        #
        alert_survivors = [candidates[index] for index in filtered_indices]
        alert_passed_local, alert_rejections_local = apply_structural_alert_filter(
            alert_survivors, self.config.structural_alert_catalogs,
        )
        alert_rejections = [
            (filtered_indices[local_index], message)
            for local_index, message in alert_rejections_local
        ]
        filtered_indices = [filtered_indices[local_index] for local_index in alert_passed_local]
        self._funnel.structural_alert_rejected_compound_count = len(alert_rejections)

        #
        # DD-058E decision 3: interactions.summary.csv IS the resume
        # ledger -- no separate checkpoint file. `completed` covers
        # every TERMINAL compound (ok/zero_interactions/gated/filtered)
        # from the prior invocation; `failed` rows are deliberately
        # excluded (decision 10: resume ALL non-terminal compounds).
        #
        ranking_state_path = resume_module.ranking_state_path(interactions_csv)
        resumed_ranking_state: dict[int, CompoundRankingRow] = {}
        if is_resuming:
            completed = resume_module.read_completed_candidates(summary_csv)
            resume_module.refuse_changed_library(completed, candidates)
            # DD-494: a `dock` checkpoint is not a `run` checkpoint (or the reverse).
            resume_module.refuse_mixed_dock_only_summary(
                completed, dock_only=self.config.dock_only, summary_csv_path=summary_csv,
            )
            self._resumed_compound_count = len(completed)
            if self._persist_ranking_state and completed:
                if not ranking_state_path.exists():
                    #
                    # ranking_state.jsonl is deleted after a run
                    # completes fully (it's served its purpose, see the
                    # cleanup in this method's own finally block below)
                    # -- if completed compounds exist but this file is
                    # gone, the prior run already finished successfully
                    # and there is nothing left to resume. Refusing
                    # loudly here is the alternative to silently
                    # finalizing an empty/wrong final_ranking.csv from
                    # an unrecoverable self._ranking_rows.
                    #
                    if self._prior_run_completed(run_provenance_path):
                        cause = (
                            "this usually means the prior run already finished successfully "
                            "(ranking_state.jsonl is removed once a run completes) and there "
                            "is nothing left to resume."
                        )
                    else:
                        #
                        # The prior run did NOT finish, so the file was not removed
                        # by completion: it was never written. That is a run started
                        # before ranking was active for its kind of run (a `dock`
                        # run's ranking, before DD-468), whose finished compounds
                        # carry no ranking row to recover.
                        #
                        cause = (
                            "the prior run did not finish, so the file was never written: "
                            "it was started by a version that did not rank this kind of "
                            "run, and its finished compounds have no ranking row to recover."
                        )
                    raise DockingRunnerError(
                        f"--resume: ranking is active and {len(completed)} compound(s) "
                        "are already complete, but "
                        f"'{ranking_state_path}' does not exist -- {cause} "
                        "Start a fresh run instead of --resume."
                    )
                resumed_ranking_state = resume_module.read_ranking_state(ranking_state_path)
                # DD-435: the summary and the ranking state must name the same
                # finished, ranked compounds, or the final ranking silently
                # drops or duplicates one.
                resume_module.refuse_inconsistent_ranking_state(
                    completed, resumed_ranking_state, summary_csv, ranking_state_path,
                )
            filtered_indices = [index for index in filtered_indices if index not in completed]
            property_filter_rejections = [
                (index, message) for index, message in property_filter_rejections
                if index not in completed
            ]
            admet_rejections = [
                (index, message) for index, message in admet_rejections
                if index not in completed
            ]
            alert_rejections = [
                (index, message) for index, message in alert_rejections
                if index not in completed
            ]
            self._ranking_rows.extend(resumed_ranking_state.values())
            resumed_deltas = resume_module.compute_resumed_funnel_deltas(
                completed, resumed_ranking_state,
            )
            for field_name, delta in resumed_deltas.items():
                setattr(self._funnel, field_name, getattr(self._funnel, field_name) + delta)
            logger.info(
                "--resume: %d compound(s) already complete, skipped; %d remaining.",
                len(completed), len(filtered_indices),
            )
        else:
            #
            # Written on every FRESH run (never on a genuine resume, and
            # never rewritten once written) so a LATER --resume attempt
            # always has something to validate against -- including a
            # run that crashes before ever reaching the end, which is
            # exactly the case resume exists for (unlike the end-of-run
            # RunManifest, which a crashed run never writes at all).
            #
            resume_module.RunProvenance.capture(self.config, __version__).write(run_provenance_path)

        receptor_workspace = Path(
            tempfile.mkdtemp(prefix="dock2md_run_receptor_")
        )
        run_completed_successfully = False
        try:
            #
            # DD-055A follow-up: if property filtering removed EVERY
            # discovered candidate, there is nothing left to dock --
            # receptor preparation (a real Meeko subprocess) is real,
            # non-trivial work that must never run for zero ligands.
            # Distinct from the pre-existing "ligand library was already
            # empty" case (`not candidates`, nothing to do with
            # property_filter): receptor preparation still runs there,
            # unchanged -- only "candidates existed but property_filter
            # rejected all of them" skips it. `receptor` stays `None`;
            # the per-candidate loop below is a no-op in this case
            # (empty `filtered_indices`), so `None` is never passed to
            # `_process_one_candidate`. `_write_run_manifest` already
            # only reads `receptor.site_mapper` via `getattr(..., None)`,
            # identical output to any receptor with no site mapper.
            #
            receptor = None
            if filtered_indices or not candidates:
                #
                # F-20 / DD-256: the one point where the FINAL box (every
                # source, including the autobox_receptor box built above)
                # meets the FINAL receptor (the cleaned one in
                # autobox_receptor mode). Refuse a box that does not
                # overlap it before any receptor preparation or docking.
                #
                n_enclosed = require_box_encloses_receptor(
                    self._box, self._receptor_path, source=self._describe_box_source(),
                )
                logger.info(
                    "Docking box encloses %d receptor heavy atoms.", n_enclosed,
                )
                receptor = self._runner.prepare_receptor(
                    self._receptor_path, receptor_workspace, self._box,
                    flexible_residues=self.config.flexible_residues,
                )
                logger.info("Receptor prepared and validated for '%s'.", self.config.engine)
            else:
                logger.info(
                    "All %d discovered candidate(s) were removed by pre-docking "
                    "filtering (property_filter/admet_prediction) before docking -- "
                    "skipping receptor preparation and docking entirely; nothing "
                    "to process.",
                    len(candidates),
                )

            #
            # DD-058E: coordinator-owned, same as `writer` -- opened
            # once here, appended to inside `_apply_result` only,
            # closed in this method's own `finally` block below. `None`
            # when ranking is inactive (the common case), matching
            # `ranking_state.jsonl` never existing for a non-ranking
            # run at all.
            #
            self._ranking_state_writer = (
                resume_module.RankingStateWriter(ranking_state_path, resume=is_resuming)
                if self._persist_ranking_state else None
            )

            with InteractionDatasetWriter(
                interactions_csv, overwrite=self.config.overwrite, resume=is_resuming,
            ) as writer:
                logger.info("Interactions CSV: %s", writer.csv_path)
                logger.info("Summary CSV: %s", writer.summary_path)
                if writer.coordinates_path is not None:
                    logger.info("Interaction coordinates CSV: %s", writer.coordinates_path)

                for index, message in property_filter_rejections:
                    logger.info(
                        "'%s' filtered out before docking: %s.",
                        candidates[index].identifier, message,
                    )
                    writer.write_summary(ProcessingSummaryRecord(
                        identifier=candidates[index].identifier, pose=None, cid=None,
                        ligand_source="none", status="filtered", interaction_count=0,
                        chemistry_basis=ChemistryBasis.REFERENCE_CHEMISTRY.value,
                        failure_stage="property_filter", message=message, candidate_index=index,
                    ))

                #
                # DD-056B: reported via the EXACT same existing
                # ProcessingSummaryRecord mechanism as property_filter --
                # never a second reporting system. The observed
                # probability and configured threshold live inside the
                # free-text `message` field, matching property_filter's
                # own convention exactly (no separate structured
                # value/threshold columns).
                #
                for index, message in admet_rejections:
                    logger.info(
                        "'%s' filtered out before docking: %s.",
                        candidates[index].identifier, message,
                    )
                    writer.write_summary(ProcessingSummaryRecord(
                        identifier=candidates[index].identifier, pose=None, cid=None,
                        ligand_source="none", status="filtered", interaction_count=0,
                        chemistry_basis=ChemistryBasis.REFERENCE_CHEMISTRY.value,
                        failure_stage="admet_prediction", message=message, candidate_index=index,
                    ))

                #
                # DD-163: reported via the EXACT same existing
                # ProcessingSummaryRecord mechanism, never a second
                # reporting system.
                #
                for index, message in alert_rejections:
                    logger.info(
                        "'%s' filtered out before docking: %s.",
                        candidates[index].identifier, message,
                    )
                    writer.write_summary(ProcessingSummaryRecord(
                        identifier=candidates[index].identifier, pose=None, cid=None,
                        ligand_source="none", status="filtered", interaction_count=0,
                        chemistry_basis=ChemistryBasis.REFERENCE_CHEMISTRY.value,
                        failure_stage="structural_alert_filter", message=message, candidate_index=index,
                    ))

                #
                # DD-126: one run-level line, never per chunk. Chunk
                # vocabulary appears nowhere else in user-facing output
                # -- per-compound progress reporting is unchanged
                # (invariant I-10).
                #
                logger.info(
                    "Ligand preparation: %d ligand(s) per preparation call%s.",
                    _parallel_chunk_size(
                        self.config.prepare_batch_size, self._prepare_batch_size,
                        len(filtered_indices), self.config.workers,
                    ),
                    " [auto]" if self.config.prepare_batch_size is None else "",
                )

                if self.config.workers <= 1:
                    #
                    # DD-058D: unchanged from before this checkpoint --
                    # every candidate processed in-process, in original
                    # discovery order, via _process_one_candidate.
                    # Byte-identical default behavior.
                    #
                    #
                    # DD-126: candidates are prepared a chunk at a time
                    # and then processed one at a time, in the same
                    # original discovery order as before -- the chunk
                    # changes only how many engine processes are
                    # launched, never the order, the per-candidate work,
                    # or when each result is applied.
                    #
                    for chunk in _iter_chunks(filtered_indices, self._prepare_batch_size):
                        preparations = _prepare_chunk(
                            [(index, candidates[index]) for index in chunk],
                            self._ligand_preparer, self._runner,
                        )
                        for index in chunk:
                            candidate = candidates[index]
                            dup_id_flag, dup_structure_flag = duplicate_flags.get(index, (None, False))
                            self._process_one_candidate(
                                writer, candidate, receptor, candidate_index=index,
                                dup_id_flag=dup_id_flag, dup_structure_flag=dup_structure_flag,
                                preparation=preparations[index],
                            )
                else:
                    self._run_candidates_parallel(
                        writer, filtered_indices, candidates, receptor, duplicate_flags,
                    )

            #
            # DD-049/DD-050: the ranking pass runs AFTER the full eligible
            # population is known (unlike the per-candidate streaming gate),
            # then writes final_ranking.csv. The run manifest (DD-050 §2),
            # plus its DD-062B publication-provenance siblings
            # (PROVENANCE.md/CITATION.txt) -- provenance for the whole
            # run, including the GNINA execution-vs-representative
            # distinction.
            # DD-062B made this unconditional rather than opt-in: unlike
            # `interactions`/`screen`/`fingerprint` (still opt-in,
            # unchanged), `run` executes an entire docking pipeline end
            # to end, so its own provenance is always worth recording.
            # DD-135 then removed the remaining workflow condition -- it
            # is written for EVERY `run`, whichever entry point drove it,
            # with the location resolved once by `RunConfig`.
            #
            if self._ranking_active:
                self._finalize_ranking()
            #
            # DD-135: gated on the resolved manifest path -- this run's
            # own config -- rather than on workflow presence, so both
            # entry points produce the same reproducibility record. This
            # was the second of two workflow gates that made provenance
            # depend on invocation style.
            #
            if self._resolved_manifest_path() is not None:
                #
                # DD-062B review fix: provenance/manifest generation must
                # NEVER turn an otherwise-successful docking run into a
                # reported failure -- `_write_run_manifest` runs (and
                # therefore this whole `try` block, including
                # `run_completed_successfully = True` below) BEFORE this
                # point only for a run that genuinely completed its real
                # scientific work (docking, reconstruction, interactions,
                # ranking). An unanticipated failure inside provenance
                # capture specifically -- not the real pipeline -- is
                # caught here and logged, never allowed to propagate and
                # mark a real, completed run as failed. This does NOT
                # weaken PROVENANCE.md/CITATION.txt's own "only exists
                # after a real completed run" guarantee: this whole block
                # is still only reached once the actual pipeline is done,
                # this only prevents the PROVENANCE step itself from
                # retroactively failing that already-completed run.
                #
                try:
                    self._write_run_manifest(receptor)
                except Exception:
                    logger.warning(
                        "Failed to write run_manifest.json/PROVENANCE.md/"
                        "CITATION.txt -- the docking run itself completed "
                        "successfully regardless.", exc_info=True,
                    )
            #
            # DD-135: stamp completion onto the resume fingerprint --
            # the artifact BOTH entry points always write. This, not the
            # manifest above, is what a later resume consults to tell a
            # finished run from an interrupted one. Written after the
            # manifest so that a run is only ever marked complete once
            # every output it promised has been produced.
            #
            resume_module.mark_run_completed(run_provenance_path)
            run_completed_successfully = True
            #
            # F-D4 (DD-372): every compound failed is a failed command, not a success with 0 ranked, as
            # DD-331 made `interactions` and DD-263/DD-278 made `batch`. Raised last, so every artifact
            # (both CSVs, the manifest, PROVENANCE.md, the resume fingerprint) is written exactly as
            # before and the summary CSV's `failed` rows stay the record; only the exit code changes.
            # The run is therefore still stamped complete, and re-running the same command needs
            # `overwrite` (as it did when this exited 0): a manifest counts as completion evidence in
            # `_prior_run_completed`, and changing that is resume machinery, not this finding.
            #
            refuse_if_nothing_succeeded(writer, resuming=is_resuming)
            report_partial_failure(writer, strict=self.config.strict, resuming=is_resuming)
        finally:
            if self._ranking_state_writer is not None:
                self._ranking_state_writer.close()
            #
            # DD-058E: ranking_state.jsonl is an internal checkpoint
            # artifact, not a public output (its own frozen scope rule)
            # -- once a run reaches the end successfully, it has served
            # its purpose and is removed, keeping the output directory
            # clean. Left in place on any failure/interruption (this
            # `finally` block also runs on an exception, but
            # `run_completed_successfully` only becomes `True` after
            # every real completion step above has already succeeded),
            # since a future --resume still needs it.
            #
            if run_completed_successfully and self._persist_ranking_state:
                ranking_state_path.unlink(missing_ok=True)
            #
            # DD-294: the receptor workspace is ALWAYS temporary. It was
            # left in $TMPDIR (and said to be "never copied elsewhere")
            # whenever a --keep-* flag was set. What the engine actually
            # docked against is a prepared input, so --keep-prepared-inputs
            # now copies its files into the results folder itself, before
            # the workspace goes (DD-297: one item per RUN lives in the main
            # folder, not in a sub-folder; `receptor.pdbqt` sits beside
            # `receptor_autobox_cleaned.pdb`). AutoDock4's grid maps are
            # regenerable intermediates, about ten files, and are not copied.
            #
            import shutil

            if self.config.keep_prepared_inputs is not None:
                try:
                    results_folder = self.config.csv_output.parent
                    results_folder.mkdir(parents=True, exist_ok=True)
                    for item in sorted(receptor_workspace.iterdir()):
                        if item.is_file() and item.suffix.lower() not in _RECEPTOR_GRID_SUFFIXES:
                            shutil.copy2(item, results_folder / item.name)
                except Exception:
                    logger.exception("Failed to retain the prepared receptor; continuing.")
            shutil.rmtree(receptor_workspace, ignore_errors=True)

    # ------------------------------------------------------

    def _docking_reliability_flag_counts(self) -> Optional[dict]:
        """
        DD-298: count the compounds `docking_reliability.py` flagged, over the
        whole summary CSV (so a resumed run includes what an earlier
        invocation docked), and say so ONCE in the log. Diagnostic only; any
        problem reading the file just means no counts, never a failed run.
        """

        import csv

        try:
            summary_path = InteractionDatasetWriter.derive_summary_path(self.config.csv_output)
            with Path(summary_path).open("r", encoding="utf-8", newline="") as handle:
                rows = list(csv.DictReader(handle))
        except Exception:
            return None
        assessed = [r for r in rows if (r.get("torsdof") or "").strip()]
        counts = summarise_flags(r.get("docking_reliability_flags") for r in assessed)
        if not counts:
            return None
        flagged_sets = [
            {f for f in (r.get("docking_reliability_flags") or "").split(FLAG_SEPARATOR) if f} for r in assessed
        ]
        flagged = sum(1 for fs in flagged_sets if fs)
        broken = sum(1 for fs in flagged_sets if FLAG_BROKEN_BOND in fs)
        # DD-478: a broken molecule is not an out-of-domain ligand; say which each flagged compound is.
        parts = []
        if any(fs - {FLAG_BROKEN_BOND} for fs in flagged_sets):
            parts.append("are outside the domain where %s is a reliable pose predictor" % self.config.engine)
        if broken:
            parts.append("have a docked pose whose molecule is broken (a bond far longer than a real one, usually "
                         "a macrocycle ring opened during ligand preparation)")
        reason = " or ".join(parts)
        logger.warning(
            "Docking reliability: %d of %d docked compound(s) %s (%s). Their poses and scores are "
            "real search output but less trustworthy; see the `docking_reliability_flags`, `torsdof` and "
            "`ligand_span_a` columns of %s. Nothing was refused or changed.",
            flagged, len(assessed), reason,
            ", ".join(f"{name}: {n}" for name, n in sorted(counts.items())), Path(summary_path).name,
        )
        return counts

    def _process_one_candidate(
        self, writer: InteractionDatasetWriter, candidate: LigandCandidate, receptor, *,
        candidate_index: int = -1,
        dup_id_flag: Optional[str], dup_structure_flag: bool,
        preparation: Optional[CandidatePreparation] = None,
    ) -> None:
        """
        Sequential (`workers == 1`, default) path: run the shared
        pipeline in-process with this `RunEngine`'s own dependencies,
        then apply the result immediately -- same net effect as before
        DD-058D, just computed via the now-shared pipeline function
        rather than duplicated inline. `dup_id_flag`/`dup_structure_flag`
        are accepted for interface stability (existing tests monkeypatch
        this exact signature) but, as before this checkpoint, are not
        yet consumed here. `candidate_index` defaults to `-1` so
        existing test doubles matching the pre-DD-058E signature (which
        never pass it) keep working -- real callers (`run()`) always
        pass the real original-library index, required since DD-058E
        for resume/ranking-state keying.
        """

        result = _execute_candidate_pipeline(
            preparation=preparation,
            candidate_index=candidate_index, candidate=candidate,
            receptor=receptor, box=self._box,
            ligand_preparer=self._ligand_preparer, runner=self._runner,
            engine_adapter=self._engine_adapter, build_engine=self._build_engine,
            score_threshold=self.config.score_threshold, ranking_active=self._ranking_active,
            ranking_primary_metric=(
                self._workflow.ranking_spec.primary_metric if self._ranking_active else None
            ),
            eligibility_expression=(
                self._workflow.eligibility_expression if self._workflow is not None else None
            ),
            engine_name=self.config.engine, gnina_score=self.config.gnina_score,
            keep_complexes=self.config.keep_complexes,
            keep_raw_docking_output=self.config.keep_raw_docking_output,
            keep_prepared_inputs=self.config.keep_prepared_inputs,
            keep_ligand_structures=self.config.keep_ligand_structures,
            dock_only=self.config.dock_only,
            retention_layout=self._retention_layout,
            poses_per_compound=self.config.poses_per_compound,
        )
        self._apply_result(writer, result)

    # ------------------------------------------------------

    def _apply_result(self, writer: InteractionDatasetWriter, result: CompoundResult) -> None:
        """
        The ONLY place that writes to `InteractionDatasetWriter`,
        `self._ranking_state_writer` (DD-058E), increments
        `self._funnel`, or appends to `self._ranking_rows`
        (DD-058C §5/§6) -- called once per compound, either immediately
        (sequential path) or from `_run_candidates_parallel`'s
        completion loop, reassembled into original discovery order
        first (DD-058C's frozen per-artifact ordering table).
        """

        if result.interaction_records:
            writer.write_records(list(result.interaction_records))
        writer.write_summary(result.summary_record)
        for field_name, delta in result.funnel_deltas.items():
            setattr(self._funnel, field_name, getattr(self._funnel, field_name) + delta)
        if result.ranking_row is not None:
            self._ranking_rows.append(result.ranking_row)
            if self._ranking_state_writer is not None:
                self._ranking_state_writer.append(result.candidate_index, result.ranking_row)

    # ------------------------------------------------------

    def _run_candidates_parallel(
        self,
        writer: InteractionDatasetWriter,
        filtered_indices: list[int],
        candidates: list[LigandCandidate],
        receptor,
        duplicate_flags: dict,
    ) -> None:
        """
        `workers > 1` coordinator (DD-058C/DD-058D). One
        `ProcessPoolExecutor` task per compound
        (`_worker_execute_one`); this method is the sole coordinator --
        it reassembles completions into original discovery order before
        every write (never completion order), applies funnel deltas,
        accumulates ranking rows, drains worker logs through a
        `QueueListener`, and implements DD-058C's revised
        `BrokenProcessPool` policy: one controlled pool reconstruction
        and resubmission of whatever was still in flight, then abort
        with a clear error if pool failures recur.
        """

        #
        # Re-imported from the package: tests monkeypatch
        # `dock2md.run_engine._worker_execute_chunk` to substitute a
        # fake worker body, and submitting the module-level name bound
        # above would keep resolving to workers.py's own binding.
        #
        from dock2md.run_engine import _worker_execute_chunk

        runner_kwargs = _apply_cpu_throttle(self.config.engine, self.config.runner_kwargs, self.config.workers)

        build_config_kwargs = dict(
            receptor=self._build_config.receptor,
            docking=self._build_config.receptor,  # placeholder, overwritten per-candidate
            ligand=None,
            output_directory=self._build_config.output_directory,
            poses=self._build_config.poses,
            mode=self._build_config.mode,
            include_hetatm=self._build_config.include_hetatm,
            overwrite=self._build_config.overwrite,
            validate=self._build_config.validate,
            engine=self._build_config.engine,
            gnina_score=self._build_config.gnina_score,
        )

        log_queue = multiprocessing.Queue()
        log_listener = QueueListener(
            log_queue, *logging.getLogger().handlers, respect_handler_level=True,
        )
        log_listener.start()

        all_pairs = list(enumerate(filtered_indices))  # (order_position, original_candidate_index)
        total = len(all_pairs)
        pending: dict[int, CompoundResult] = {}
        next_order_position = 0
        completed_count = 0
        to_submit = all_pairs
        reconstruction_count = 0

        #
        # `ProcessPoolExecutor.initargs` is positional-only in the
        # stdlib API -- init_kwargs is passed through as a single dict
        # argument (see `_init_worker_from_kwargs` below) rather than a
        # long, order-sensitive positional tuple.
        #
        init_kwargs = dict(
            engine_name=self.config.engine, runner_kwargs=runner_kwargs,
            gnina_score=self.config.gnina_score,
            n_conformers=self.config.n_conformers, embedding_seed=self.config.embedding_seed,
            optimize_existing_3d=self.config.optimize_existing_3d,
            allow_salts=self.config.allow_salts,
            undefined_stereo=self.config.undefined_stereo,
            build_config_kwargs=build_config_kwargs,
            receptor=receptor, box=self._box,
            score_threshold=self.config.score_threshold, ranking_active=self._ranking_active,
            ranking_primary_metric=(
                self._workflow.ranking_spec.primary_metric if self._ranking_active else None
            ),
            eligibility_expression=(
                self._workflow.eligibility_expression if self._workflow is not None else None
            ),
            keep_complexes=self.config.keep_complexes,
            keep_raw_docking_output=self.config.keep_raw_docking_output,
            keep_prepared_inputs=self.config.keep_prepared_inputs,
            keep_ligand_structures=self.config.keep_ligand_structures,
            dock_only=self.config.dock_only,
            retention_layout=self._retention_layout,
            poses_per_compound=self.config.poses_per_compound,
            log_queue=log_queue,
        )

        def _make_pool() -> ProcessPoolExecutor:
            return ProcessPoolExecutor(
                max_workers=self.config.workers,
                initializer=_init_worker_from_kwargs,
                initargs=(init_kwargs,),
            )

        completed_normally = False
        already_there = frozenset(descendant_pids())
        executor = _make_pool()
        max_in_flight = max(1, self.config.workers)
        try:
            while to_submit:
                chunk_size = _parallel_chunk_size(
                    self.config.prepare_batch_size, self._prepare_batch_size, len(to_submit), self.config.workers,
                )
                still_running = dict(to_submit)  # order_position -> original_candidate_index
                #
                # DD-126 / DD-497: one task per CHUNK of consecutive candidates,
                # submitted through a bounded window (`max_in_flight == workers`)
                # so excess chunks never pile up in ProcessPoolExecutor's queue
                # and Ctrl-C/SIGINT exits cleanly without draining a backlog.
                # `still_running` covers every unfinished candidate in this wave so
                # BrokenProcessPool recovery still resubmits all incomplete items.
                #
                chunk_iter = iter(_iter_chunks(to_submit, chunk_size))
                futures: dict = {}

                def _fill_window() -> None:
                    while len(futures) < max_in_flight:
                        chunk = next(chunk_iter, None)
                        if chunk is None:
                            break
                        fut = executor.submit(
                            _worker_execute_chunk,
                            [(original_index, candidates[original_index])
                             for _, original_index in chunk],
                        )
                        futures[fut] = tuple(order_position for order_position, _ in chunk)

                _fill_window()
                to_submit = []
                try:
                    while futures:
                        done, _ = wait(futures, return_when=FIRST_COMPLETED)
                        for future in done:
                            order_positions = futures.pop(future)
                            results = future.result()
                            if len(results) != len(order_positions):
                                raise DockingRunnerError(
                                    f"Internal error: a preparation chunk returned {len(results)} "
                                    f"result(s) for {len(order_positions)} candidate(s) -- results "
                                    "cannot be matched to candidates, so the run was stopped rather "
                                    "than risk attributing a result to the wrong compound."
                                )
                            #
                            # Applied per CANDIDATE, in original discovery
                            # order, exactly as before DD-126 -- the chunk
                            # is a scheduling unit only and ends here.
                            #
                            for order_position, result in zip(order_positions, results):
                                still_running.pop(order_position, None)
                                pending[order_position] = result
                                completed_count += 1
                                # What the worker process used (its accumulator is
                                # per process): merge it into this run's record.
                                merge_dependency_events(getattr(result, "dependency_events", ()))
                                #
                                # DD-058C addendum: progress reflects COMPLETED
                                # compounds, not submitted ones, and is monotonic
                                # regardless of worker count. DD-126 leaves the
                                # line and its counts identical; only its timing
                                # changes, since a chunk's completions now arrive
                                # together (invariant I-10).
                                #
                                logger.info("Progress: %d/%d compound(s) complete.", completed_count, total)
                                while next_order_position in pending:
                                    self._apply_result(writer, pending.pop(next_order_position))
                                    next_order_position += 1
                        _fill_window()
                except BrokenProcessPool as exc:
                    reconstruction_count += 1
                    unresolved = [
                        (order_position, original_index)
                        for order_position, original_index in still_running.items()
                    ]
                    if reconstruction_count > _MAX_POOL_RECONSTRUCTIONS:
                        raise DockingRunnerError(
                            f"Worker process pool failed {reconstruction_count} time(s) "
                            f"({exc}) -- the execution environment appears unstable. "
                            f"{len(unresolved)} compound(s) were not completed. "
                            "Aborting the run rather than retrying indefinitely."
                        ) from exc
                    logger.error(
                        "Worker process pool became invalid (%s) -- reconstructing the "
                        "pool and resubmitting %d unfinished compound(s) once.",
                        exc, len(unresolved),
                    )
                    try:
                        executor.shutdown(wait=False, cancel_futures=True)
                    except TypeError:  # pragma: no cover - Python < 3.9 fallback, unused here
                        executor.shutdown(wait=False)
                    executor = _make_pool()
                    to_submit = unresolved
            completed_normally = True
        finally:
            if completed_normally:
                executor.shutdown(wait=True)
            else:
                # Cancel unstarted futures and terminate worker/engine descendants
                # immediately before reaping the pool manager thread (DD-497).
                try:
                    executor.shutdown(wait=False, cancel_futures=True)
                except TypeError:  # pragma: no cover - Python < 3.9 fallback, unused here
                    executor.shutdown(wait=False)
                terminate_descendants(grace_seconds=2.0, keep=already_there)
                executor.shutdown(wait=True)
            log_listener.stop()

        #
        # Every submitted position must have been applied by now: the
        # resubmission loop above only exits once `to_submit` is empty,
        # and every completed future either got applied immediately or
        # sits in `pending` waiting on an earlier position that itself
        # must also have completed (it was part of the same or an
        # earlier submission batch). A non-empty `pending` here would
        # mean a position was silently lost -- fail loudly rather than
        # silently dropping a compound's result.
        #
        if pending:
            raise DockingRunnerError(
                f"Internal error: {len(pending)} compound result(s) were computed but "
                "never applied (positions "
                f"{sorted(pending)}) -- this indicates a gap in the parallel "
                "coordinator's bookkeeping, not a per-compound docking failure."
            )

    # ------------------------------------------------------

    def _run_reference_preflight(self) -> None:
        """
        DD-183 item 5 follow-up: resolve this workflow's
        `interaction_similarity` reference once, before docking begins
        (called from the top of `run()`), and cache the result for
        `_finalize_ranking` to reuse -- so the one real PLIP call this
        needs happens exactly once per run, not once here and once again
        at ranking time. A no-op (leaves the cache at `None`) when there
        is no workflow, no ranking, or no reference configured.
        """

        if self._workflow is not None and self._workflow.ranking_spec is not None:
            self._resolved_reference_fingerprint = resolve_reference_preflight(
                self._workflow, receptor=self.config.receptor, engine=self.config.engine,
            )
        self._reference_preflight_done = True

    def _finalize_ranking(self) -> None:
        """Rank the eligible population and write final_ranking.csv (DD-049)."""

        spec = self._workflow.ranking_spec
        # DD-183 item 5 follow-up: reuse the preflight's already-resolved
        # fingerprint (`run()` always calls `_run_reference_preflight`
        # before any docking/finalization work) rather than resolving
        # (and PLIP-ing) it a second time. The direct `ensure_reference_
        # fingerprint` call is kept as a defensive fallback ONLY for a
        # caller that reaches `_finalize_ranking` without going through
        # `run()` first (e.g. a future direct-call test) -- `run()`
        # itself never takes this branch.
        if self._reference_preflight_done:
            reference_fingerprint = self._resolved_reference_fingerprint
        else:
            # DD-179 §7c: a `pose:` reference is analysed HERE, not at
            # config load -- it needs this workflow's receptor, a complex
            # build and a PLIP run, through the same path every candidate
            # took.
            reference_fingerprint, _resolved_from = ensure_reference_fingerprint(
                self._workflow.reference_fingerprint,
                receptor=self.config.receptor,
                engine=self.config.engine,
            )
        try:
            ranked = rank_compounds(
                self._ranking_rows, spec,
                key_contacts=self._workflow.key_contacts,
                reference_fingerprint=reference_fingerprint,
                essential_residues=self._workflow.essential_residues,
                binding_site=self._workflow.binding_site,
            )
        except RankingError as exc:
            raise DockingRunnerError(f"Ranking failed: {exc}") from exc

        ineligible = [r for r in self._ranking_rows if not r.interaction_eligibility_pass]
        write_final_ranking_csv(ranked, ineligible, spec, self._workflow.final_ranking_csv)
        # A dock-only run builds no fingerprint.
        self._funnel.fingerprint_count = 0 if self.config.dock_only else len(self._ranking_rows)
        logger.info(
            "Wrote final_ranking.csv (%s): %d ranked, %d ineligible.",
            self._workflow.final_ranking_csv, len(ranked), len(ineligible),
        )

    def _prior_run_completed(self, run_provenance_path: Path) -> bool:
        """
        DD-135: did the run that wrote the outputs at this location
        finish successfully?

        The authoritative signal is `completed_at` in the resume
        fingerprint (`run_provenance.json`), which BOTH entry points
        write unconditionally on every fresh run -- which is exactly why
        completion moved there. Before DD-135 this question was answered
        by the existence of `run_manifest.json`, so a flags-only run
        could never answer "yes" and a finished one was indistinguishable
        from an interrupted one.

        An existing manifest is still accepted as completion evidence,
        and that clause is purely for continuity: a run finished under
        DD-134 or earlier has a manifest and no `completed_at`, and must
        keep classifying as `complete` rather than silently becoming
        resumable when the user upgrades. Resume correctness no longer
        DEPENDS on the manifest; a manifest is merely still honoured.
        """

        try:
            if resume_module.RunProvenance.read(run_provenance_path).completed_at:
                return True
        except Exception:
            # Unreadable/absent fingerprint is not a completion claim.
            # `classify_checkpoint` separately reports the location
            # unusable when the fingerprint is missing.
            pass

        legacy_manifest = self._resolved_manifest_path()
        if legacy_manifest is None or not legacy_manifest.exists():
            return False
        # #179: another run's manifest at a shared path says nothing about
        # whether THIS run finished.
        _, recorded = manifest_owner(legacy_manifest)
        return recorded is None or (
            Path(recorded).resolve() == Path(self.config.csv_output).resolve()
        )

    def _clear_prior_completion_artifacts(self, interactions_csv: Path) -> None:
        """
        DD-493: on a fresh `--overwrite` start, remove what the REPLACED run
        left behind that says "finished", before anything new is written.

        `--overwrite` rewrote the CSVs and `run_provenance.json` (whose
        `completed_at` is absent while a run is in flight) but left the
        previous run's `run_manifest.json`, `PROVENANCE.md`, `CITATION.txt`
        and `final_ranking.csv`. If the new run was then interrupted,
        `_prior_run_completed` still honoured the old manifest as completion
        evidence (the pre-DD-135 clause kept for upgraders), so
        `resume: auto` refused the new run's own checkpoint as "a completed
        run", and the leftover publication files described a run that no
        longer matched the CSVs beside them.

        `run_provenance.json` is deliberately NOT touched here: it is
        rewritten by `RunProvenance.capture(...).write(...)` a few lines
        later and legitimately omits `completed_at` while a run is in flight
        (the pre-DD-135 fixture in `test_invocation_independence.py` pins
        that). The manifest goes FIRST because it is the legacy completion
        marker: a failure part-way leaves the run looking unfinished, never
        finished.

        Ownership already passed `check_manifest_ownership`; it is restated
        so a manifest recorded for a DIFFERENT run is never deleted without
        `overwrite_manifest`. `ranking_state.jsonl` is removed too, so an
        earlier interrupted run's ranking state cannot leak into this run or
        confuse a later resume.
        """

        manifest_path = self._resolved_manifest_path()
        prior_ranking: Optional[str] = None
        if manifest_path is not None:
            can_clear = not manifest_path.exists()
            if manifest_path.exists():
                _, recorded = manifest_owner(manifest_path)
                owned = recorded is None or (
                    Path(recorded).resolve() == Path(self.config.csv_output).resolve()
                )
                can_clear = owned or self.config.overwrite_manifest
                if can_clear:
                    try:
                        payload = json.loads(manifest_path.read_text(encoding="utf-8"))
                        prior_ranking = (
                            ((payload.get("run_stage") or {}).get("output_paths") or {})
                            .get("final_ranking_csv")
                        )
                    except (OSError, ValueError, TypeError, AttributeError):
                        prior_ranking = None
                    manifest_path.unlink()
            if can_clear:
                (manifest_path.parent / "PROVENANCE.md").unlink(missing_ok=True)
                (manifest_path.parent / "CITATION.txt").unlink(missing_ok=True)
        if isinstance(prior_ranking, str) and prior_ranking:
            prior_ranking_path = Path(prior_ranking)
            owned_dirs = {interactions_csv.parent.resolve()}
            if manifest_path is not None:
                owned_dirs.add(manifest_path.parent.resolve())
            if prior_ranking_path.parent.resolve() in owned_dirs:
                prior_ranking_path.unlink(missing_ok=True)
        if self._workflow is not None and self._workflow.final_ranking_csv is not None:
            Path(self._workflow.final_ranking_csv).unlink(missing_ok=True)
        resume_module.ranking_state_path(interactions_csv).unlink(missing_ok=True)

    def _resolved_manifest_path(self) -> Optional[Path]:
        """
        Where `run_manifest.json` will be written, or `None` if this run
        will not write one.

        DD-135: read straight off `RunConfig`, which resolved the
        bool-or-path public form to one `Optional[Path]` in its own
        `__post_init__`. Before DD-135 this consulted `self._workflow`
        and returned `None` for the flags-only CLI path -- making
        `run_engine` the only engine that gated manifest writing on
        something other than its own config field, and (far worse)
        making an optional provenance artifact decide whether a finished
        run could be recognised as finished. Completion is now carried
        by `run_provenance.json` instead (see `_prior_run_completed`),
        so this method answers only "where does the manifest go".

        The YAML's `output.run_manifest` still wins when set; it now
        reaches `RunConfig` at construction rather than being read back
        out of the workflow here.
        """

        return self.config.run_manifest

    def _write_run_manifest(self, receptor) -> None:
        """
        Write the run manifest, reusing the RunManifest/stage-detail
        architecture (DD-050 §2), plus its two DD-062B publication-
        provenance siblings (PROVENANCE.md/CITATION.txt).
        """

        #
        # DD-135: a flags-only run has no workflow, and now still writes
        # a manifest. Every workflow-sourced field below degrades to
        # `None` in that case -- absent because the concept does not
        # apply (there is no ranking spec, no eligibility expression),
        # never because it went unrecorded. `effective_configuration` is
        # the one that must NOT degrade: it is the reproducibility
        # record this entry exists to make invocation-independent, so it
        # is built from `RunConfig` by the shared owner instead.
        #
        wf = self._workflow
        spec = wf.ranking_spec if wf is not None else None
        # Both branches route through the SAME owner: the workflow's copy
        # was built by `build_effective_configuration` at parse time, from
        # this very `run_config`. They cannot diverge because every
        # parser-side mutation of `run_config` happens BEFORE that call,
        # and `RunEngine` never mutates `self.config` -- an invariant
        # worth stating, since it is the only thing making the reuse safe.
        effective_configuration = (
            wf.effective_configuration if wf is not None
            else build_effective_configuration(
                # DD-494: a dock-only run stops after docking and analyses no
                # interaction; `True` here described `dock` as a full run.
                self.config, interactions_enabled=not self.config.dock_only,
            )
        )
        box = self._box

        #
        # DD-062B/DD-135: called for any `run`, whichever entry point
        # (no longer gated on the YAML explicitly setting
        # `output.run_manifest`) -- so a resolved path must exist even
        # when the YAML never set one. Defaults to a sibling of the
        # already-required `interactions_csv` output, mirroring how
        # `resume.py`'s `run_provenance_path` derives its own sibling
        # path from the same file.
        #
        manifest_path = self._resolved_manifest_path()

        box_provenance = None
        if box.provenance is not None:
            prov = box.provenance
            box_provenance = {
                "mode": prov.mode,
                "reference_path": str(prov.reference_path) if prov.reference_path else None,
                "reference_format": prov.reference_format,
                "padding": prov.padding,
                "atom_count": prov.atom_count,
                "computed_center": list(prov.computed_center) if prov.computed_center else None,
                "computed_size": list(prov.computed_size) if prov.computed_size else None,
                # DD-054D: set only when the autobox reference came from
                # the receptor's OWN co-crystallized ligand, not a
                # separate reference file -- absence (None, dropped by
                # _drop_none) means "external-file autobox", exactly
                # like every other optional provenance field here.
                "receptor_ligand_id": prov.receptor_ligand_id,
            }

        ranking_metrics = None
        ranking_strategy = None
        representative_primary = None
        weights = None
        written_weights = None
        if spec is not None:
            sample = self._ranking_rows[0].docking_score if self._ranking_rows else None
            ranking_metrics = []
            for metric in spec.metrics:
                direction = (
                    metric_direction(metric, sample).value if sample is not None else "engine_owned"
                )
                ranking_metrics.append({"name": metric, "direction": direction})
            ranking_strategy = spec.strategy
            representative_primary = spec.primary_metric
            weights = list(spec.weights) if spec.weights is not None else None
            # DD-183 item 4: only recorded when it actually differs from the
            # effective weights above (DD-178 renormalization did something)
            # -- see RunStageDetail.ranking_weights_written.
            if spec.written_weights is not None and spec.written_weights != spec.weights:
                written_weights = list(spec.written_weights)

        # DD-293: one engine per run means one native score name; derived from
        # the ranking rows so it matches `final_ranking.csv` by construction.
        # GNINA keeps its configured choice as the fallback when no row was
        # collected (ranking off), preserving the pre-DD-293 manifest value.
        execution_names = {
            r.execution_primary for r in self._ranking_rows if r.execution_primary
        }
        if len(execution_names) == 1:
            execution_primary_score = next(iter(execution_names))
        elif self.config.engine == "gnina" and not execution_names:
            execution_primary_score = self.config.gnina_score
        else:
            execution_primary_score = None

        run_stage = RunStageDetail(
            engine=self.config.engine,
            engine_version=self._runner.get_version_info(),
            effective_configuration=effective_configuration,
            execution_parameters=dict(self.config.runner_kwargs),
            box_center=list(box.center),
            box_size=list(box.size),
            box_provenance=box_provenance,
            receptor_site_mapper=getattr(receptor, "site_mapper", None),
            receptor_preparation=getattr(receptor, "receptor_preparation", None),
            ranking_strategy=ranking_strategy,
            ranking_metrics=ranking_metrics,
            ranking_weights=weights,
            ranking_weights_written=written_weights,
            representative_pose_primary_metric=representative_primary,
            execution_primary_score=execution_primary_score,
            interaction_eligibility_configured=(
                wf.eligibility_expression is not None if wf is not None else None
            ),
            interaction_eligibility_expression=(
                wf.eligibility_expression_text if wf is not None else None
            ),
            key_contact_expression=wf.key_contacts_text if wf is not None else None,
            fingerprint_reference=(
                wf.reference_fingerprint_source if wf is not None else None
            ),
            essential_residue_satisfaction_expression=(
                wf.essential_residues_text if wf is not None else None
            ),
            binding_site_expression=wf.binding_site_text if wf is not None else None,
            output_paths={
                "interactions_csv": str(self.config.csv_output),
                "final_ranking_csv": (
                    str(wf.final_ranking_csv)
                    if wf is not None and wf.final_ranking_csv else None
                ),
                "run_manifest": str(manifest_path),
                # --keep-complexes correction: the EFFECTIVE resolved
                # RunConfig value, never a parser default. `RunManifest.
                # write`'s existing `_drop_none` strips a None value
                # entirely (the same convention `final_ranking_csv` above
                # already follows when unset) -- so "disabled" is KEY
                # ABSENCE in the written JSON, "enabled" is the resolved
                # directory string; never a null.
                "keep_complexes": (
                    str(self.config.keep_complexes) if self.config.keep_complexes else None
                ),
                # DD-270: the effective retained-output layout, present only
                # when something was retained (absence means nothing kept).
                "retention_layout": (
                    getattr(self, "_retention_layout", self.config.retention_layout)
                    if any((self.config.keep_complexes, self.config.keep_prepared_inputs,
                            self.config.keep_raw_docking_output)) else None
                ),
                # DD-058F2: retained inputs/raw docking output are
                # outputs just as much as complexes are -- same
                # "absence means disabled, resolved path means enabled"
                # convention `keep_complexes` above already established;
                # this was a real gap (found by DD-058F2's own audit)
                # left over from before this checkpoint.
                "keep_prepared_inputs": (
                    str(self.config.keep_prepared_inputs) if self.config.keep_prepared_inputs else None
                ),
                "keep_raw_docking_output": (
                    str(self.config.keep_raw_docking_output) if self.config.keep_raw_docking_output else None
                ),
                "keep_ligand_structures": (
                    str(self.config.keep_ligand_structures) if self.config.keep_ligand_structures else None
                ),
                # DD-054D: always populated when autobox_receptor is
                # used (the file is always written); None (dropped)
                # otherwise, same "absence means disabled" convention.
                "cleaned_receptor": (
                    str(self._receptor_path)
                    if self.config.autobox_receptor else None
                ),
            },
            # DD-058E: real multi-invocation provenance -- `None`
            # (dropped by `_drop_none`) for every ordinary, non-resumed
            # run, matching every other optional field's "absence means
            # not applicable" convention.
            resume_used=self._resume_used or None,
            resumed_compound_count=self._resumed_compound_count,
            # DD-494: `None` (dropped by `_drop_none`) for a full run, so
            # existing manifests are unchanged; `True` for `dock`.
            dock_only=True if self.config.dock_only else None,
            # DD-133: always recorded -- 'never'/'auto' are decisions, not
            # absences, and the state is what makes the decision
            # reconstructible without the original command line.
            resume_mode=self._resume_mode,
            checkpoint_state=self._checkpoint_state,
            docking_reliability_flag_counts=self._docking_reliability_flag_counts(),
            input_provenance=(
                {"user_inputs": user_inputs}
                if (user_inputs := capture_run_user_input_digests(self.config))
                else None
            ),
        )

        manifest = RunManifest(
            # DD-494: the manifest used to say "run" for `dock` as well.
            command="dock" if self.config.dock_only else "run",
            dock2md_version=__version__, funnel=self._funnel, run_stage=run_stage,
            provenance=capture_run_provenance(),
            owner=str(Path(self.config.csv_output).resolve()),
        )
        manifest.write(manifest_path)
        logger.info("Wrote run manifest: %s", manifest_path)

        #
        # DD-062B: PROVENANCE.md/CITATION.txt are always written
        # alongside run_manifest.json, for every `run` (DD-135) --
        # best-effort, wrapped so a failure writing these SECONDARY,
        # human-readable artifacts never turns an otherwise-successful
        # `run` into a failure (the same "never let a provenance
        # concern block the primary deliverable" principle
        # `DockingRunner.get_version_info` already follows).
        #
        try:
            provenance_path = manifest_path.parent / "PROVENANCE.md"
            citation_path = manifest_path.parent / "CITATION.txt"
            write_citation_file(citation_path, manifest)
            write_provenance_markdown(
                provenance_path, manifest,
                receptor=self.config.receptor, ligands=self.config.ligands,
                citation_path=citation_path, run_manifest_path=manifest_path,
            )
            logger.info("Wrote publication provenance: %s, %s", provenance_path, citation_path)
            # DD-172 section 7: a concise, one-time summary of what THIS
            # run actually used -- never the full citation list, which
            # lives in citation_path.
            summary = format_dependency_summary_lines(manifest)
            if summary:
                logger.info(
                    "Dependencies used: %s (full citation list: %s)",
                    ", ".join(summary), citation_path,
                )
        except Exception:
            logger.warning(
                "Failed to write PROVENANCE.md/CITATION.txt -- run_manifest.json "
                "was written successfully regardless.", exc_info=True,
            )
