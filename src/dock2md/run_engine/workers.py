from __future__ import annotations

import logging
import os
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
from concurrent.futures.process import BrokenProcessPool
from logging.handlers import QueueHandler
from pathlib import Path
from typing import Optional, Sequence

from ..dependency_tracking import reset_dependency_tracking, take_dependency_events
from ..docking_engine_adapter import get_engine_adapter
from ..docking_runner import DockingBox, get_docking_runner
from ..engine import BuildEngine
from ..ligand_preparer import (
    RUN_ENGINE_SALT_OPTION_HINT,
    RUN_ENGINE_UNDEFINED_STEREO_OPTION_HINT,
    LigandCandidate,
    LigandPreparer,
)
from ..utils import BuildConfig

from .pipeline import CompoundResult, _execute_candidate_pipeline
from .preparation import CandidatePreparation, _prepare_chunk

logger = logging.getLogger(__name__)

# Engines with a native --cpu flag (confirmed against each real binary's
# --help output during DD-058D) -- autodock4/rdock don't parallelize a
# single docking run internally the same way, so no throttle applies.
_CPU_THROTTLEABLE_ENGINES = ("vina", "smina", "gnina")


def _apply_cpu_throttle(engine: str, runner_kwargs: dict, workers: int) -> dict:
    """
    DD-058C's frozen non-oversubscription principle, implemented: when
    `workers > 1`, auto-limit engine-internal CPU usage for the three
    engines that support a native `--cpu` flag so the default
    configuration does not oversubscribe the machine. The exact
    allocation formula here is an implementation detail (DD-058C's own
    words) that may evolve without changing the public `workers:`
    interface -- never overrides an explicit user-supplied `cpu` in
    `runner_kwargs`. A no-op (returns `runner_kwargs` unchanged) for
    `workers <= 1`, autodock4/rdock, or when `cpu` is already set.
    """

    result = dict(runner_kwargs)
    if workers > 1 and engine in _CPU_THROTTLEABLE_ENGINES and "cpu" not in result:
        result["cpu"] = max(1, (os.cpu_count() or 1) // workers)
    return result


_worker_ligand_preparer: Optional[LigandPreparer] = None
_worker_runner = None
_worker_engine_adapter = None
_worker_build_engine: Optional[BuildEngine] = None
_worker_receptor = None
_worker_box: Optional[DockingBox] = None
_worker_score_threshold: float = 0.0
_worker_ranking_active: bool = False
_worker_ranking_primary_metric: Optional[str] = None
_worker_eligibility_expression = None
_worker_engine_name: str = ""
_worker_gnina_score: str = ""
_worker_keep_complexes: Optional[Path] = None
_worker_keep_raw_docking_output: Optional[Path] = None
_worker_keep_prepared_inputs: Optional[Path] = None
_worker_keep_ligand_structures: Optional[Path] = None
_worker_retention_layout: str = "flat"  # DD-270
_worker_dock_only: bool = False
_worker_poses_per_compound: int = 1


def _init_worker(
    *,
    engine_name: str,
    runner_kwargs: dict,
    gnina_score: str,
    n_conformers: int,
    embedding_seed: int,
    optimize_existing_3d: bool,
    allow_salts: bool,
    build_config_kwargs: dict,
    receptor,
    box: DockingBox,
    score_threshold: float,
    ranking_active: bool,
    ranking_primary_metric: Optional[str],
    eligibility_expression,
    keep_complexes: Optional[Path],
    keep_raw_docking_output: Optional[Path],
    keep_prepared_inputs: Optional[Path],
    dock_only: bool,
    poses_per_compound: int,
    log_queue,
    retention_layout: str = "flat",
    keep_ligand_structures: Optional[Path] = None,
    undefined_stereo: str = "warn",
) -> None:
    """
    Runs ONCE per worker process (`ProcessPoolExecutor(initializer=
    _init_worker, initargs=(...))`), never per compound. Reconstructs
    every dependency fresh, from plain scalar/picklable config -- the
    SAME `get_docking_runner(**kwargs)`/`get_engine_adapter(...)`
    reconstruction pattern already established elsewhere in this
    codebase (e.g. `RunEngine.__init__`) -- rather than pickling and
    sharing the coordinator's own already-built instances, so a
    worker's `BuildEngine` is always genuinely its own (DD-058C's
    central finding: never share a `BuildEngine`).
    """

    global _worker_ligand_preparer, _worker_runner, _worker_engine_adapter, _worker_build_engine
    global _worker_receptor, _worker_box, _worker_score_threshold, _worker_ranking_active
    global _worker_ranking_primary_metric, _worker_eligibility_expression, _worker_engine_name
    global _worker_gnina_score, _worker_keep_complexes, _worker_keep_raw_docking_output
    global _worker_keep_prepared_inputs, _worker_dock_only, _worker_poses_per_compound
    global _worker_keep_ligand_structures
    global _worker_retention_layout

    #
    # DD-058C §7: route every log call this worker process makes
    # through the shared queue rather than writing directly -- avoids
    # interleaving, preserves near-real-time visibility (no batching),
    # and every existing per-compound log message already embeds the
    # compound identifier as its own first argument, so no additional
    # prefixing is needed here.
    #
    root_logger = logging.getLogger()
    root_logger.handlers = []
    root_logger.addHandler(QueueHandler(log_queue))
    root_logger.setLevel(logging.INFO)

    # A forked worker inherits the parent's dependency-use records; start
    # from none so only this worker's own use is reported back.
    reset_dependency_tracking()

    _worker_engine_adapter = get_engine_adapter(engine_name, gnina_score=gnina_score)
    _worker_runner = get_docking_runner(engine_name, **runner_kwargs)
    _worker_ligand_preparer = LigandPreparer(
        n_conformers=n_conformers, seed=embedding_seed,
        optimize_existing_3d=optimize_existing_3d, allow_salts=allow_salts,
        salt_option_hint=RUN_ENGINE_SALT_OPTION_HINT,
        undefined_stereo=undefined_stereo,
        undefined_stereo_option_hint=RUN_ENGINE_UNDEFINED_STEREO_OPTION_HINT,
    )
    _worker_build_engine = BuildEngine(
        BuildConfig(**build_config_kwargs), engine_adapter=_worker_engine_adapter,
    )
    _worker_receptor = receptor
    _worker_box = box
    _worker_score_threshold = score_threshold
    _worker_ranking_active = ranking_active
    _worker_ranking_primary_metric = ranking_primary_metric
    _worker_eligibility_expression = eligibility_expression
    _worker_engine_name = engine_name
    _worker_gnina_score = gnina_score
    _worker_keep_complexes = keep_complexes
    _worker_keep_raw_docking_output = keep_raw_docking_output
    _worker_keep_prepared_inputs = keep_prepared_inputs
    _worker_keep_ligand_structures = keep_ligand_structures
    _worker_retention_layout = retention_layout
    _worker_dock_only = dock_only
    _worker_poses_per_compound = poses_per_compound


def _worker_execute_one(
    candidate_index: int, candidate: LigandCandidate,
    preparation: Optional[CandidatePreparation] = None,
) -> CompoundResult:
    """
    One compound's work inside a worker process. Deliberately tiny
    payload (just the things that vary per compound) -- everything else
    was already established once at worker startup by `_init_worker`,
    read here from the worker-process-local globals above.

    DD-126: `preparation` is this candidate's already-completed
    preparation, produced by `_worker_execute_chunk` for the whole
    chunk in one engine call. It is passed explicitly rather than
    stashed in a worker global: this is the most concurrency-sensitive
    path in the codebase, and correctness here should depend on
    arguments, not on invisible process-local state. `None` keeps the
    original per-candidate behaviour.
    """

    return _execute_candidate_pipeline(
        preparation=preparation,
        candidate_index=candidate_index, candidate=candidate,
        receptor=_worker_receptor, box=_worker_box,
        ligand_preparer=_worker_ligand_preparer, runner=_worker_runner,
        engine_adapter=_worker_engine_adapter, build_engine=_worker_build_engine,
        score_threshold=_worker_score_threshold, ranking_active=_worker_ranking_active,
        ranking_primary_metric=_worker_ranking_primary_metric,
        eligibility_expression=_worker_eligibility_expression,
        engine_name=_worker_engine_name, gnina_score=_worker_gnina_score,
        keep_complexes=_worker_keep_complexes,
        keep_raw_docking_output=_worker_keep_raw_docking_output,
        keep_prepared_inputs=_worker_keep_prepared_inputs,
        keep_ligand_structures=_worker_keep_ligand_structures,
        dock_only=_worker_dock_only,
        poses_per_compound=_worker_poses_per_compound,
        retention_layout=_worker_retention_layout,
    )


def _worker_execute_chunk(
    items: Sequence[tuple[int, LigandCandidate]],
) -> list[CompoundResult]:
    """
    DD-126: the actual per-task callable submitted to the pool. One
    task carries a CHUNK of candidates rather than a single one, purely
    so the chunk's ligand preparation costs one engine process launch
    instead of `len(items)` of them.

    The logical execution model is unchanged: preparation is followed
    by exactly the same per-candidate work, in the same order, and one
    `CompoundResult` is returned per candidate, positionally aligned
    with `items`. The coordinator applies those results per candidate,
    in original discovery order, exactly as before -- nothing about a
    chunk survives into any output.

    `_worker_execute_one` is looked up through the PACKAGE namespace
    (`dock2md.run_engine`, not this submodule's own binding) on every
    call, which is what lets the existing `BrokenProcessPool` tests
    keep substituting their own crashing implementation via
    `monkeypatch.setattr(run_engine_module, "_worker_execute_one", ...)`.
    """

    from dock2md.run_engine import _worker_execute_one

    preparations = _prepare_chunk(items, _worker_ligand_preparer, _worker_runner)
    results = [
        _worker_execute_one(candidate_index, candidate, preparations[candidate_index])
        for candidate_index, candidate in items
    ]
    #
    # The dependency-use accumulator is per process, so what this worker
    # used (PLIP, RDKit, Open Babel, ...) is invisible to the parent that
    # writes CITATION.txt and the manifest. Return this chunk's records on
    # its first result and let the coordinator merge them; taking them
    # also clears the worker's accumulator, so each chunk reports only its
    # own use. A chunk that crashes the pool contributes nothing, like its
    # results.
    #
    events = take_dependency_events()
    if events and results and isinstance(results[0], CompoundResult):
        results[0] = replace(results[0], dependency_events=events)
    return results


def _init_worker_from_kwargs(kwargs: dict) -> None:
    """
    `ProcessPoolExecutor.initargs` is positional-only in the stdlib API
    -- this one-argument shim lets `_run_candidates_parallel` pass a
    single, clearly-named kwargs dict through `initargs=(init_kwargs,)`
    rather than a long, order-sensitive positional tuple.
    """

    _init_worker(**kwargs)
