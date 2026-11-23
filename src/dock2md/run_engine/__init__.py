"""
run_engine -- Dock2MD's docking-EXECUTION orchestrator (DD-047).

Split (repo structure refactor) from the former single-file
`run_engine.py` into a package, by responsibility:

    box.py          -- receptor/box geometry helpers
    retention.py     -- filesystem retention helpers
    preparation.py   -- DD-126 chunked ligand preparation
    pipeline.py      -- per-compound pipeline (prep -> dock -> score-gate
                         -> reconstruct -> PLIP -> rank-row); the SAME
                         function the sequential path and worker
                         processes both call
    workers.py        -- ProcessPoolExecutor worker-process infra
    coordinator.py     -- `RunEngine`, the coordinator class

This `__init__.py` re-exports every name that was previously reachable
as `dock2md.run_engine.X` (including underscore-prefixed internals --
several test modules and `cli.py` import those directly) so the public
import surface is unchanged.
"""

from __future__ import annotations

import os  # noqa: F401  (dock2md.run_engine.os.cpu_count is monkeypatched by tests)
import tempfile  # noqa: F401  (dock2md.run_engine.tempfile.mkdtemp is monkeypatched by tests)

#
# Re-exported here (not just via the submodules that use them) purely
# so `monkeypatch.setattr(dock2md.run_engine, "X", fake)` has
# something to patch -- the submodules that call them re-import from
# THIS package at call time (see the "Re-imported from the package"
# comments in coordinator.py/pipeline.py/workers.py), so patching the
# attribute here is what actually takes effect.
#
from ..admet_backend import ensure_admet_available
from ..ligand_preparer import LigandPreparer, discover_ligand_candidates
from ..score_selection import passes_absolute_threshold

from .box import _compute_receptor_centroid, _require_readable_file
from .coordinator import _DEFAULT_PREPARE_BATCH_SIZE, _MAX_POOL_RECONSTRUCTIONS, RunEngine
from .pipeline import (
    CompoundResult,
    _CohortAnalysis,
    _analyze_pose_cohort,
    _build_query_fingerprint,
    _execute_candidate_pipeline,
    _log_and_build_failure,
    _select_best_record,
    logger,
)
from .preparation import CandidatePreparation, _iter_chunks, _prepare_chunk, _stage_docking_ready_pdbqt
from .retention import (
    RETENTION_LAYOUTS, _check_retention_roots_apart, _detect_retention_layout, _kind_dir, _preserve,
    _resolve_retention_layout, _retain_ligand_files, _split_ligand_workspace,
)
from .workers import (
    _CPU_THROTTLEABLE_ENGINES,
    _apply_cpu_throttle,
    _init_worker,
    _init_worker_from_kwargs,
    _worker_execute_chunk,
    _worker_execute_one,
)

__all__ = [
    "RunEngine",
    "CompoundResult",
    "CandidatePreparation",
    "ensure_admet_available",
    "discover_ligand_candidates",
    "passes_absolute_threshold",
    "LigandPreparer",
    "_MAX_POOL_RECONSTRUCTIONS",
    "_CPU_THROTTLEABLE_ENGINES",
    "_DEFAULT_PREPARE_BATCH_SIZE",
    "_apply_cpu_throttle",
    "_select_best_record",
    "_require_readable_file",
    "_compute_receptor_centroid",
    "_log_and_build_failure",
    "_stage_docking_ready_pdbqt",
    "_prepare_chunk",
    "_iter_chunks",
    "_CohortAnalysis",
    "_analyze_pose_cohort",
    "_execute_candidate_pipeline",
    "_preserve",
    "_retain_ligand_files",
    "_split_ligand_workspace",
    "_check_retention_roots_apart",
    "_kind_dir",
    "_detect_retention_layout",
    "_resolve_retention_layout",
    "RETENTION_LAYOUTS",
    "_init_worker",
    "_worker_execute_one",
    "_worker_execute_chunk",
    "_init_worker_from_kwargs",
    "_build_query_fingerprint",
]
