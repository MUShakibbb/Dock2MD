from __future__ import annotations

import json
import logging
import tempfile
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Optional, Sequence

from ..docking_reliability import FLAG_BROKEN_BOND, assess_docking_reliability, with_pose_check
from ..docking_runner import DockingBox
from ..engine import BuildEngine
from ..exceptions import DockingRunnerError, LigandPreparationError
from ..interaction_dataset import InteractionDatasetWriter, InteractionRecord, ProcessingSummaryRecord
from ..ligand_preparer import LigandCandidate, LigandPreparer, PreparedLigand
from ..models import DockingUnit, ScoreDirection
from ..plip_runner import (
    PLIPRunner, normalize_interactions, select_ligand_site, serialize_complex_for_plip,
)
from ..ranking import (
    METRIC_DOCKING_SCORE,
    CompoundRankingRow,
    RankingError,
    build_query_fingerprint as _build_query_fingerprint,
    select_pose_cohort,
)
from ..requirement_expression import evaluate_expression_detailed
from ..run_manifest import FunnelCounts
from ..utils import ChemistryBasis, RunConfig
from ..writer import sanitize_identifier_for_filesystem

from .preparation import CandidatePreparation, _stage_docking_ready_pdbqt
from .retention import _kind_dir, _retain_ligand_files

logger = logging.getLogger(__name__)

def _reliability_fields(reliability) -> dict:
    """The DD-298 summary columns for one compound (all blank when not assessed)."""

    if reliability is None:
        return {}
    return {
        "torsdof": reliability.torsdof, "ligand_span_a": reliability.ligand_span_a,
        "docking_reliability_flags": reliability.flags_text,
    }


def _file_stem(candidate, identifier: str) -> str:
    """
    The compound's file name in every kind folder (DD-297). `run` sets
    `candidate.file_stem` for the whole library; a candidate that never
    went through it (a direct `process_compound` call) falls back to the
    case-preserving sanitised identifier.
    """

    return getattr(candidate, "file_stem", None) or sanitize_identifier_for_filesystem(
        identifier, lowercase=False,
    )


def _retain_compound_files(
    *, candidate, workspace: Path, native_ligand_path: Path, raw_output: Path,
    keep_prepared_inputs: Optional[Path], keep_raw_docking_output: Optional[Path],
    keep_ligand_structures: Optional[Path],
    candidate_index: int, identifier: str, retention_layout: str,
) -> None:
    """
    DD-297: retain each role of this compound's workspace in the kind
    folder that owns it (see `_retain_ligand_files`). A kind whose switch
    is off (`None`) is simply not written; the workspace is deleted by the
    caller either way.
    """

    _retain_ligand_files(
        workspace=workspace, native_ligand_path=native_ligand_path, raw_output=raw_output,
        stem=_file_stem(candidate, identifier), candidate_index=candidate_index,
        layout=retention_layout,
        poses_root=keep_raw_docking_output, ligands_root=keep_ligand_structures,
        docking_inputs_root=keep_prepared_inputs,
    )


def _select_best_record(records):
    """
    The single best-scoring record among one ligand's real docking
    output -- the ONE candidate representative used for both the
    absolute-threshold gate decision and reconstruction (DD-024's
    streaming design evaluates one decision per arriving candidate;
    "compound-level" streaming, matching every other selection-unit
    default elsewhere in Dock2MD).
    """

    direction = records[0].score.direction
    sign = 1.0 if direction == ScoreDirection.LOWER_IS_BETTER else -1.0
    return min(records, key=lambda r: sign * r.score.value)


@dataclass(frozen=True, slots=True)
class CompoundResult:
    """
    One compound's fully-processed, immutable result. Returned by
    `_execute_candidate_pipeline` regardless of whether it ran inline
    (`workers == 1`) or inside a worker process (`workers > 1`) -- the
    SAME function produces it either way, so the two execution modes
    cannot silently drift apart. Reuses the existing
    `ProcessingSummaryRecord`/`InteractionRecord`/`CompoundRankingRow`
    dataclasses verbatim rather than inventing a parallel data model
    (DD-058C addendum item 2). Only `RunEngine._apply_result` (the
    coordinator) ever reads one of these to write/count/accumulate --
    a worker builds it and returns it, never touching
    `InteractionDatasetWriter`/`RunEngine._funnel`/
    `RunEngine._ranking_rows` directly.
    """

    candidate_index: int
    identifier: str
    #
    # Always populated: exactly one summary row is written per
    # candidate in every code path (failed/gated/ok/zero_interactions)
    # -- never None, matching _process_one_candidate's own invariant.
    #
    summary_record: ProcessingSummaryRecord
    interaction_records: tuple[InteractionRecord, ...]
    ranking_row: Optional[CompoundRankingRow]
    #
    # Keyed by FunnelCounts' own existing field names (DD-058C
    # addendum item 2) -- not a new vocabulary. The coordinator applies
    # each entry as `getattr(self._funnel, key) += value`.
    #
    funnel_deltas: dict[str, int] = field(default_factory=dict)
    #
    # Dependency use recorded in the worker process that produced this
    # result (a chunk's records ride on its first result). The accumulator in
    # `dependency_tracking` is per process, so without this the parent that
    # writes CITATION.txt and the manifest would never see what a worker used
    # (PLIP, RDKit, Open Babel). Empty for inline (`workers == 1`) results,
    # which record into the parent's own accumulator.
    #
    dependency_events: tuple = ()


def _log_and_build_failure(
    candidate_index: int, identifier: str, stage: str, exc: Exception,
) -> ProcessingSummaryRecord:
    """Shared by every failure branch below -- mirrors the pre-DD-058D `_record_failure`'s exact behavior."""

    logger.warning("Failed '%s' at stage '%s': %s: %s", identifier, stage, type(exc).__name__, exc)
    return ProcessingSummaryRecord(
        identifier=identifier, pose=None, cid=None, ligand_source="none",
        status="failed", interaction_count=0,
        chemistry_basis=ChemistryBasis.REFERENCE_CHEMISTRY.value,
        failure_stage=stage, exception_type=type(exc).__name__, message=str(exc),
        candidate_index=candidate_index,
    )


@dataclass
class _CohortAnalysis:
    """
    DD-134: the result of analyzing one compound's pose cohort.

    `representative_records` is the FIRST pose's interaction records --
    the ones the compound-level summary and ranking row describe.
    `all_records` is every analyzed pose's records, pose-labelled, and
    is what reaches `interactions.csv`. With `poses_per_compound: 1`
    the two are the same list.

    `failure_stage`/`failure_exc` are set only when the REPRESENTATIVE
    pose failed; a supplementary pose's failure is logged and leaves no
    trace here, because losing a supplementary pose is not losing the
    compound.
    """

    representative_records: list
    all_records: list
    representative_complex: Any = None
    failure_stage: Optional[str] = None
    failure_exc: Optional[Exception] = None


def _analyze_pose_cohort(
    *,
    cohort: Sequence[Any],
    build_engine: BuildEngine,
    identifier: str,
    candidate_index: int,
    keep_complexes: Optional[Path],
    retention_layout: str = "flat",
    file_stem: Optional[str] = None,
) -> _CohortAnalysis:
    """
    DD-134: the ONE place a compound's selected poses become
    reconstructed complexes, retained files and interaction records.
    `cohort` is already ordered best-first by `ranking.select_pose_cohort`
    -- the single owner of WHICH poses these are; this function owns only
    what happens to them, and never re-derives the selection.

    Per-pose failure policy follows the governing invariant: the
    processing unit is the compound, so a supplementary pose that fails
    reconstruction or PLIP is logged and skipped, while the same failure
    on the representative (`cohort[0]`) aborts the compound exactly as
    it did before this entry -- same stages, same messages.
    """

    all_records: list = []
    representative_records: list = []
    representative_complex = None

    for position, record in enumerate(cohort):
        is_representative = position == 0

        build_engine.config.container_entry = record.container_entry
        try:
            complex_obj = build_engine.reconstruct(record.pose)
        except Exception as exc:
            if is_representative:
                return _CohortAnalysis(
                    representative_records=[], all_records=[],
                    failure_stage="reconstruction", failure_exc=exc,
                )
            logger.warning(
                "'%s' pose %d: reconstruction failed (%s); the pose is "
                "skipped, the compound continues.",
                identifier, record.pose, exc,
            )
            continue

        if is_representative:
            representative_complex = complex_obj

        if keep_complexes is not None:
            #
            # DD-134: every analyzed pose is exported, not just the
            # representative -- writing one complex while having
            # analyzed five would read as data loss. Filenames already
            # carry the pose index (DD-058H), so no writer change was
            # needed. A write failure stays non-fatal for every pose,
            # exactly as it was for the single pose before.
            #
            try:
                build_engine.writer.write(
                    protein=complex_obj.protein,
                    ligand=complex_obj.ligand,
                    identifier=identifier,
                    pose=record.pose,
                    visualization=False,
                    destination_directory=_kind_dir(
                        keep_complexes, candidate_index, layout=retention_layout,
                    ),
                    file_stem=file_stem,
                )
            except Exception:
                logger.exception(
                    "Failed to preserve complex for '%s' pose %d "
                    "(--keep-complexes); continuing.",
                    identifier, record.pose,
                )

        with tempfile.TemporaryDirectory(prefix="dock2md_run_plip_") as tmp_dir:
            tmp_dir_path = Path(tmp_dir)
            try:
                pdb_path = serialize_complex_for_plip(complex_obj, tmp_dir_path)
                interaction_sets = PLIPRunner(tmp_dir_path).analyze(pdb_path)
            except Exception as exc:
                if is_representative:
                    return _CohortAnalysis(
                        representative_records=[], all_records=[],
                        representative_complex=complex_obj,
                        failure_stage="plip_analysis", failure_exc=exc,
                    )
                logger.warning(
                    "'%s' pose %d: PLIP analysis failed (%s); the pose is "
                    "skipped, the compound continues.",
                    identifier, record.pose, exc,
                )
                continue

            try:
                # DD-276: only the ligand's own PLIP site is scored; a
                # refusal lands in this stage, never as zero interactions.
                pose_records = normalize_interactions(
                    select_ligand_site(
                        interaction_sets, complex_obj,
                        context=f"'{identifier}' pose {record.pose}",
                    ),
                    identifier=identifier, pose=record.pose,
                    docking_score=record.score, ligand_source="explicit_ligand",
                    chemistry_basis=ChemistryBasis.REFERENCE_CHEMISTRY.value,
                )
            except Exception as exc:
                if is_representative:
                    return _CohortAnalysis(
                        representative_records=[], all_records=[],
                        representative_complex=complex_obj,
                        failure_stage="interaction_normalization", failure_exc=exc,
                    )
                logger.warning(
                    "'%s' pose %d: interaction normalization failed (%s); the "
                    "pose is skipped, the compound continues.",
                    identifier, record.pose, exc,
                )
                continue

        all_records.extend(pose_records)
        if is_representative:
            representative_records = list(pose_records)

    return _CohortAnalysis(
        representative_records=representative_records,
        all_records=all_records,
        representative_complex=representative_complex,
    )


def _execute_candidate_pipeline(
    *,
    candidate_index: int,
    candidate: LigandCandidate,
    receptor,
    box: DockingBox,
    ligand_preparer: LigandPreparer,
    runner,
    engine_adapter,
    build_engine: BuildEngine,
    score_threshold: float,
    ranking_active: bool,
    ranking_primary_metric: Optional[str],
    eligibility_expression,
    engine_name: str,
    gnina_score: str,
    keep_complexes: Optional[Path],
    keep_raw_docking_output: Optional[Path],
    keep_prepared_inputs: Optional[Path],
    dock_only: bool = False,
    poses_per_compound: int = 1,
    preparation: Optional["CandidatePreparation"] = None,
    retention_layout: str = "flat",
    keep_ligand_structures: Optional[Path] = None,
) -> CompoundResult:
    """
    The full per-compound pipeline (DD-047, unchanged science), now a
    free function of explicit dependencies rather than a `RunEngine`
    method reading `self.*` -- required so it is callable identically
    from the sequential path (dependencies = `self`'s own instances)
    and from inside a worker process (dependencies = that worker's own
    instances, constructed once by `_init_worker`). Returns a
    `CompoundResult` instead of writing/mutating -- every side effect
    below in the pre-DD-058D code (`writer.write_summary`/
    `writer.write_records`/`self._funnel.* += 1`/
    `self._ranking_rows.append`) is preserved as data on the returned
    object, applied later by exactly one place
    (`RunEngine._apply_result`). Workspace lifecycle
    (`tempfile.mkdtemp`/cleanup) and `--keep-raw-docking-output`/
    `--keep-prepared-inputs` preservation are filesystem-only,
    per-compound operations with no shared state (DD-058C additional
    finding) -- both remain here, unchanged in shape.

    DD-126: `preparation`, when supplied, is this candidate's already
    completed preparation -- its workspace, its `PreparedLigand` and
    its engine-native file, or the one failure that stopped it. It is
    produced by `_prepare_chunk`, which prepares a whole chunk of
    candidates with a single `mk_prepare_ligand.py` launch instead of
    one per ligand. Everything after preparation is byte-for-byte the
    same work in the same order either way; the parameter exists only
    so the pipeline can skip re-doing a step already done, never to
    change what that step produced. `None` (the default, and every
    pre-DD-126 caller) keeps the original inline behaviour exactly.
    """

    #
    # Deliberately re-imported from the package (not the module-level
    # names bound above) on every call: several tests monkeypatch
    # `dock2md.run_engine._select_best_record` /
    # `.passes_absolute_threshold` / `._preserve` on the PACKAGE object
    # to substitute fakes -- a plain module-level call here would keep
    # resolving to this file's own binding and silently ignore the
    # patch, exactly the failure mode the pre-split single-file module
    # never had (one shared global namespace, one thing to patch).
    #
    from dock2md.run_engine import _select_best_record, passes_absolute_threshold

    identifier = candidate.identifier
    if preparation is not None:
        workspace = preparation.workspace
    else:
        workspace = Path(tempfile.mkdtemp(prefix="dock2md_run_ligand_"))
    funnel_deltas: dict[str, int] = {}

    try:
        if preparation is not None:
            #
            # Preparation already ran (batched, elsewhere). A failure
            # recorded there is reported here in the ordinary
            # per-candidate way -- same stage name, same summary record
            # shape -- so a batched failure is indistinguishable
            # downstream from an unbatched one (DD-126 invariant I-6).
            #
            if preparation.failure is not None:
                return CompoundResult(
                    candidate_index=candidate_index, identifier=identifier,
                    summary_record=_log_and_build_failure(
                        candidate_index, identifier,
                        preparation.failure_stage, preparation.failure,
                    ),
                    interaction_records=(), ranking_row=None, funnel_deltas=funnel_deltas,
                )
            prepared = preparation.prepared
            native_ligand_path = preparation.native_ligand_path
        elif candidate.docking_ready_pdbqt is not None:
            #
            # DD-092: an already-minimized, docking-ready PDBQT is docked
            # AS-IS -- skip both RDKit preparation and Meeko conversion.
            # (Reached only in dock-only mode, which returns before any
            # step that would need the reconstructed chemistry `prepared`
            # would otherwise carry, so `prepared` stays None here.)
            #
            prepared = None
            try:
                native_ligand_path = _stage_docking_ready_pdbqt(
                    candidate.docking_ready_pdbqt, workspace, identifier,
                )
            except DockingRunnerError as exc:
                return CompoundResult(
                    candidate_index=candidate_index, identifier=identifier,
                    summary_record=_log_and_build_failure(candidate_index, identifier, "engine_native_preparation", exc),
                    interaction_records=(), ranking_row=None, funnel_deltas=funnel_deltas,
                )
        else:
            try:
                prepared = ligand_preparer.prepare(candidate)
            except LigandPreparationError as exc:
                return CompoundResult(
                    candidate_index=candidate_index, identifier=identifier,
                    summary_record=_log_and_build_failure(candidate_index, identifier, "ligand_preparation", exc),
                    interaction_records=(), ranking_row=None, funnel_deltas=funnel_deltas,
                )

            try:
                native_ligand_path = runner.prepare_ligand(prepared, workspace)
            except DockingRunnerError as exc:
                return CompoundResult(
                    candidate_index=candidate_index, identifier=identifier,
                    summary_record=_log_and_build_failure(candidate_index, identifier, "engine_native_preparation", exc),
                    interaction_records=(), ranking_row=None, funnel_deltas=funnel_deltas,
                )

        # DD-298: describe how far this ligand is from where the engine is
        # reliable, from the PDBQT it is about to be given. Diagnostic only.
        reliability = assess_docking_reliability(engine_name, native_ligand_path, box)
        if reliability is not None and reliability.flags:
            logger.info(
                "'%s': docking reliability flags: %s (TORSDOF=%s, span=%s A).",
                identifier, reliability.flags_text, reliability.torsdof, reliability.ligand_span_a,
            )

        try:
            raw_output = runner.execute(receptor, native_ligand_path, box, workspace)
        except DockingRunnerError as exc:
            return CompoundResult(
                candidate_index=candidate_index, identifier=identifier,
                summary_record=_log_and_build_failure(candidate_index, identifier, "docking_execution", exc),
                interaction_records=(), ranking_row=None, funnel_deltas=funnel_deltas,
            )

        unit = DockingUnit(path=raw_output)
        records, scan_failures = engine_adapter.scan_scores([unit])
        if scan_failures or not records:
            message = scan_failures[0].message if scan_failures else "no score records produced"
            return CompoundResult(
                candidate_index=candidate_index, identifier=identifier,
                summary_record=_log_and_build_failure(
                    candidate_index, identifier, "score_normalization", DockingRunnerError(message),
                ),
                interaction_records=(), ranking_row=None, funnel_deltas=funnel_deltas,
            )

        best = _select_best_record(records)
        base_reliability = reliability

        # DD-478 / DD-502: the reported pose must still be the molecule that was prepared (a macrocycle Meeko
        # opened can come back ring-opened, #523). Resolve the physical MODEL number (`model_number` when the
        # engine reorders models by score, e.g. GNINA) instead of indexing by score rank. Flag it; never refuse.
        best_model = getattr(best, "model_number", None)
        best_model = best_model if best_model is not None else best.pose
        reliability, longest_bond = with_pose_check(base_reliability, raw_output, best_model)
        if longest_bond is not None and reliability is not None and FLAG_BROKEN_BOND in reliability.flags:
            logger.warning(
                "'%s': the docked pose has a bond %.1f A long, so the molecule is broken (a macrocycle ring "
                "opened by ligand preparation is the usual cause). The pose is kept and flagged "
                "'%s'; do not trust its score or interactions (DD-478).",
                identifier, longest_bond, FLAG_BROKEN_BOND,
            )

        #
        # DD-024 streaming gate (unchanged): the ABSOLUTE, engine-aware
        # threshold is always evaluated against the native best pose's
        # DockingScore -- never the ranking layer's metric, never
        # --top-n/--top-percent. A gated compound never enters ranking.
        #
        if not passes_absolute_threshold(best.score, score_threshold):
            logger.info(
                "'%s' gated out: score %.4f does not pass threshold %.4f (%s).",
                identifier, best.score.value, score_threshold, best.score.direction.value,
            )
            funnel_deltas["rejected_compound_count"] = funnel_deltas.get("rejected_compound_count", 0) + 1
            return CompoundResult(
                candidate_index=candidate_index, identifier=identifier,
                summary_record=ProcessingSummaryRecord(
                    identifier=identifier, pose=best.pose, cid=None,
                    ligand_source="explicit_ligand", status="gated", interaction_count=0,
                    chemistry_basis=ChemistryBasis.REFERENCE_CHEMISTRY.value,
                    failure_stage="score_threshold",
                    message=f"score={best.score.value} threshold={score_threshold}",
                    candidate_index=candidate_index, **_reliability_fields(reliability),
                ),
                interaction_records=(), ranking_row=None, funnel_deltas=funnel_deltas,
            )

        #
        # DD-050 §8: the representative pose is chosen by the ranking
        # layer's declared PRIMARY metric (from the score records --
        # every pose's score is already available). For the default
        # `docking_score` primary this IS the native best pose, so a
        # non-ranking run reconstructs exactly the pose it always did.
        #
        # DD-134: the cohort is that same selection generalized from 1 to
        # N (`interactions.poses_per_compound`). `cohort[0]` IS the
        # representative -- ordering by the primary metric is what makes
        # that true by construction, and what makes a cohort of 1
        # byte-identical to the pre-DD-134 line this replaces. A
        # non-ranking run has no declared metric, so it orders by the
        # native docking score, which is what it always did.
        try:
            cohort = select_pose_cohort(
                records,
                ranking_primary_metric if ranking_active else METRIC_DOCKING_SCORE,
                poses_per_compound,
            )
        except RankingError as exc:
            return CompoundResult(
                candidate_index=candidate_index, identifier=identifier,
                summary_record=_log_and_build_failure(
                    candidate_index, identifier, "representative_pose_selection", exc,
                ),
                interaction_records=(), ranking_row=None, funnel_deltas=funnel_deltas,
            )
        representative = cohort[0]
        if representative.pose != best.pose:
            rep_model = getattr(representative, "model_number", None)
            rep_model = rep_model if rep_model is not None else representative.pose
            reliability, longest_bond = with_pose_check(base_reliability, raw_output, rep_model)
            if longest_bond is not None and reliability is not None and FLAG_BROKEN_BOND in reliability.flags:
                logger.warning(
                    "'%s': representative pose %d (MODEL %d) has a bond %.1f A long, so the molecule is "
                    "broken. The pose is kept and flagged '%s'; do not trust its score or interactions "
                    "(DD-478 / DD-502).",
                    identifier, representative.pose, rep_model, longest_bond, FLAG_BROKEN_BOND,
                )

        funnel_deltas["selected_compound_count"] = funnel_deltas.get("selected_compound_count", 0) + 1

        #
        # Dock-only stop point: the pose passed the score gate; the raw
        # docking output IS the deliverable. Preserve it and return
        # WITHOUT reconstruction/PLIP/ranking -- a later `batch`/
        # `interactions` stage consumes these poses. `keep_raw_docking_
        # output` is guaranteed non-None (RunConfig.__post_init__). The
        # "docked" status distinguishes these rows in the summary from a
        # full "ok"/"zero_interactions" run.
        #
        if dock_only:
            _retain_compound_files(
                candidate=candidate, workspace=workspace,
                native_ligand_path=native_ligand_path, raw_output=raw_output,
                keep_prepared_inputs=keep_prepared_inputs, keep_raw_docking_output=keep_raw_docking_output,
                keep_ligand_structures=keep_ligand_structures,
                candidate_index=candidate_index, identifier=identifier, retention_layout=retention_layout,
            )
            logger.info("'%s': docked (dock-only) -- pose preserved, analysis skipped.", identifier)
            #
            # A dock-only run can still rank on docking-derived metrics
            # (the loader refuses every metric that needs interaction data
            # or the reconstructed complex). The row carries no fingerprint
            # and no heavy-atom count, and is always eligible: eligibility
            # is an interaction requirement, refused for a dock-only run.
            #
            ranking_row = None
            if ranking_active:
                ranking_row = CompoundRankingRow(
                    compound_id=identifier,
                    representative_pose=representative.pose,
                    representative_pose_primary_metric=ranking_primary_metric,
                    docking_engine=representative.score.engine,
                    docking_score=representative.score,
                    heavy_atom_count=None,
                    raw_scores=representative.raw_scores,
                    query_fingerprint=None,
                )
                funnel_deltas["eligible_compound_count"] = funnel_deltas.get("eligible_compound_count", 0) + 1
            return CompoundResult(
                candidate_index=candidate_index, identifier=identifier,
                summary_record=ProcessingSummaryRecord(
                    identifier=identifier, pose=representative.pose, cid=None,
                    ligand_source="explicit_ligand", status="docked", interaction_count=0,
                    chemistry_basis=ChemistryBasis.REFERENCE_CHEMISTRY.value,
                    candidate_index=candidate_index, **_reliability_fields(reliability),
                ),
                interaction_records=(), ranking_row=ranking_row, funnel_deltas=funnel_deltas,
            )

        # DD-058H: sanitize before it becomes a workspace path component
        # -- same reasoning as VinaRunner.prepare_ligand and the other
        # engine adapters' own prepare_ligand.
        safe_identifier = sanitize_identifier_for_filesystem(identifier)
        reference_sdf = prepared.write_sdf(workspace / f"{safe_identifier}_reference.sdf")

        #
        # Reconstruction + PLIP + interaction normalization -- inlined
        # (formerly `_reconstruct_and_analyze`). `build_engine` is the
        # caller's own instance (self's for sequential, this worker's
        # own for parallel -- DD-058C's central fix: never shared).
        #
        build_engine.config.docking = raw_output
        build_engine.config.ligand = reference_sdf

        analysis = _analyze_pose_cohort(
            cohort=cohort, build_engine=build_engine, identifier=identifier,
            candidate_index=candidate_index, keep_complexes=keep_complexes,
            retention_layout=retention_layout, file_stem=_file_stem(candidate, identifier),
        )

        #
        # DD-134: the funnel keeps counting COMPOUNDS, never poses, so
        # the representative's outcome is the compound's outcome. A
        # supplementary pose that failed was already logged inside
        # `_analyze_pose_cohort` and deliberately leaves the counters
        # alone -- a `reconstruction_failure_count` that mixed compounds
        # and poses could not be read at a glance.
        #
        if analysis.failure_stage is not None:
            counter = (
                "reconstruction_failure_count"
                if analysis.failure_stage == "reconstruction"
                else "plip_failure_count"
            )
            if analysis.failure_stage != "reconstruction":
                funnel_deltas["reconstruction_success_count"] = (
                    funnel_deltas.get("reconstruction_success_count", 0) + 1
                )
            funnel_deltas[counter] = funnel_deltas.get(counter, 0) + 1
            summary_record = _log_and_build_failure(
                candidate_index, identifier, analysis.failure_stage, analysis.failure_exc,
            )
            if any(root is not None for root in (keep_raw_docking_output, keep_prepared_inputs, keep_ligand_structures)):
                _retain_compound_files(
                    candidate=candidate, workspace=workspace,
                    native_ligand_path=native_ligand_path, raw_output=raw_output,
                    keep_prepared_inputs=keep_prepared_inputs, keep_raw_docking_output=keep_raw_docking_output,
                    keep_ligand_structures=keep_ligand_structures,
                    candidate_index=candidate_index, identifier=identifier, retention_layout=retention_layout,
                )
            return CompoundResult(
                candidate_index=candidate_index, identifier=identifier,
                summary_record=summary_record, interaction_records=(), ranking_row=None,
                funnel_deltas=funnel_deltas,
            )

        funnel_deltas["reconstruction_success_count"] = (
            funnel_deltas.get("reconstruction_success_count", 0) + 1
        )
        funnel_deltas["plip_success_count"] = funnel_deltas.get("plip_success_count", 0) + 1

        complex_obj = analysis.representative_complex
        #
        # DD-134: the compound-level summary and ranking row describe the
        # REPRESENTATIVE pose only; `analysis.all_records` (every
        # analyzed pose, pose-labelled) is what reaches interactions.csv.
        # With poses_per_compound > 1 that file therefore legitimately
        # holds more rows than the summary's interaction_count totals --
        # the pose-level artifact carrying pose-level detail.
        #
        records = analysis.representative_records

        #
        # DD-050 §1: persist the reconstructed ligand's heavy-atom count
        # so a downstream ranking layer can compute the size-normalized
        # `docking_score_per_heavy_atom` from the run's own outputs.
        #
        heavy_atom_count = getattr(complex_obj.ligand, "heavy_atom_count", None) or None

        summary_record = ProcessingSummaryRecord(
            identifier=identifier, pose=representative.pose, cid=None, ligand_source="explicit_ligand",
            status="ok" if records else "zero_interactions", interaction_count=len(records),
            chemistry_basis=ChemistryBasis.REFERENCE_CHEMISTRY.value,
            heavy_atom_count=heavy_atom_count, candidate_index=candidate_index,
            **_reliability_fields(reliability),
            # M5: persist the representative pose's docking-score
            # provenance on every post-gate summary row (both "ok" and
            # "zero_interactions") so `dock2md rank` can rebuild the SAME
            # ranked population the fused pipeline ranks from memory --
            # zero-interaction compounds included. Everything comes from
            # the one `DockingScore` the DD-024 gate already evaluated,
            # so the persisted value is exactly what `run` ranked.
            docking_engine=representative.score.engine,
            score_name=representative.score.name,
            score_value=representative.score.value,
            score_direction=representative.score.direction.value,
            score_units=representative.score.units,
            raw_scores_json=(
                json.dumps(representative.raw_scores, sort_keys=True)
                if representative.raw_scores else None
            ),
        )
        if len(cohort) > 1:
            logger.info(
                "'%s': %d pose(s) analyzed, %d interaction(s) recorded "
                "(representative pose %d: %d).",
                identifier, len(cohort), len(analysis.all_records),
                representative.pose, len(records),
            )
        else:
            logger.info(
                "'%s' pose %d: %d interaction(s) recorded.",
                identifier, representative.pose, len(records),
            )

        ranking_row = None
        if ranking_active or eligibility_expression is not None:
            query_fp = _build_query_fingerprint(identifier, representative, records)
            eligibility_pass = True
            eligibility_reason = ""
            if eligibility_expression is not None:
                trace = evaluate_expression_detailed(eligibility_expression, query_fp)
                eligibility_pass = trace.passed
                eligibility_reason = trace.reason
                if eligibility_pass:
                    funnel_deltas["eligible_compound_count"] = (
                        funnel_deltas.get("eligible_compound_count", 0) + 1
                    )
                else:
                    funnel_deltas["ineligible_compound_count"] = (
                        funnel_deltas.get("ineligible_compound_count", 0) + 1
                    )
            else:
                funnel_deltas["eligible_compound_count"] = (
                    funnel_deltas.get("eligible_compound_count", 0) + 1
                )
            ranking_row = CompoundRankingRow(
                compound_id=identifier,
                representative_pose=representative.pose,
                representative_pose_primary_metric=(
                    ranking_primary_metric if ranking_active else None
                ),
                docking_engine=representative.score.engine,
                docking_score=representative.score,
                heavy_atom_count=heavy_atom_count,
                raw_scores=representative.raw_scores,
                query_fingerprint=query_fp,
                interaction_eligibility_pass=eligibility_pass,
                interaction_eligibility_failure_reason=eligibility_reason,
            )

        if any(root is not None for root in (keep_raw_docking_output, keep_prepared_inputs, keep_ligand_structures)):
            _retain_compound_files(
                candidate=candidate, workspace=workspace,
                native_ligand_path=native_ligand_path, raw_output=raw_output,
                keep_prepared_inputs=keep_prepared_inputs, keep_raw_docking_output=keep_raw_docking_output,
                keep_ligand_structures=keep_ligand_structures,
                candidate_index=candidate_index, identifier=identifier, retention_layout=retention_layout,
            )

        return CompoundResult(
            candidate_index=candidate_index, identifier=identifier,
            summary_record=summary_record,
            interaction_records=tuple(analysis.all_records),
            ranking_row=ranking_row, funnel_deltas=funnel_deltas,
        )
    finally:
        # DD-294: whatever was to be kept has already been copied out above,
        # so the workspace is ALWAYS temporary. It used to be left behind
        # in $TMPDIR whenever a --keep-* flag was set -- a second, hidden
        # copy of every retained file.
        import shutil

        shutil.rmtree(workspace, ignore_errors=True)
