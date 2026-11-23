"""
F-R1/F-R3: with `workers > 1` the default preparation chunk of 32 is also the unit of scheduling, progress
and the resume checkpoint. A worker returns nothing until it has docked all 32 compounds, so on 100
compounds and 8 workers only 4 chunks existed: 4 workers ran, 4 cores idled, and the first rows reached the
output only after some worker had docked 32 in a row. The chunk now shrinks so each worker gets about four.
Scheduling only: an explicit `prepare_batch_size` is untouched and so is the sequential path.
"""

from __future__ import annotations

import pytest

from dock2md.run_engine.coordinator import _CHUNKS_PER_WORKER, _DEFAULT_PREPARE_BATCH_SIZE, _parallel_chunk_size


def _chunks(n: int, size: int) -> int:
    return -(-n // size)


def test_the_qualification_case_keeps_every_worker_busy():
    """100 compounds, 8 workers: the default 32 made 4 chunks (4 busy workers)."""
    assert _chunks(100, _DEFAULT_PREPARE_BATCH_SIZE) == 4
    size = _parallel_chunk_size(None, _DEFAULT_PREPARE_BATCH_SIZE, 100, 8)
    assert size == 4 and _chunks(100, size) >= 8 * 3


@pytest.mark.parametrize("candidates, workers", [(100, 8), (410, 8), (50, 4), (7, 8), (1, 8), (1000, 2)])
def test_at_least_as_many_chunks_as_workers_when_there_are_enough_compounds(candidates, workers):
    size = _parallel_chunk_size(None, _DEFAULT_PREPARE_BATCH_SIZE, candidates, workers)
    assert 1 <= size <= _DEFAULT_PREPARE_BATCH_SIZE
    assert _chunks(candidates, size) >= min(candidates, workers)


def test_a_large_library_keeps_the_amortised_default():
    assert _parallel_chunk_size(None, 32, 100_000, 8) == 32


def test_an_explicit_batch_size_is_used_as_given():
    assert _parallel_chunk_size(1, 32, 100, 8) == 1
    assert _parallel_chunk_size(64, 32, 100, 8) == 64


def test_one_worker_and_empty_inputs_keep_the_default():
    assert _parallel_chunk_size(None, 32, 100, 1) == 32
    assert _parallel_chunk_size(None, 32, 0, 8) == 32


def test_about_four_chunks_per_worker():
    assert _CHUNKS_PER_WORKER == 4


# ---- the parallel loop actually uses it (review of PR #407: the sizing function was tested, the wiring was not) ----

import os
from pathlib import Path

import dock2md.run_engine as run_engine_module
from dock2md.run_engine import RunEngine
from tests.unit.test_dd126_chunk_scheduling import (
    _base_config, _candidates, _fake_ok_result, _patch_receptor_prep,
)


def _recording_worker(items):
    #
    # One log per worker PROCESS, not one shared file: the workers are real
    # `ProcessPoolExecutor` processes, and on Windows several processes
    # appending to one file raises PermissionError. The env var carries the
    # shared base path; this process's pid makes it private.
    #
    log_path = f"{os.environ['DD395_CHUNK_LOG']}-{os.getpid()}"
    with open(log_path, "a", encoding="utf-8") as handle:
        handle.write(f"{len(items)}\n")
    return [_fake_ok_result(index, candidate) for index, candidate in items]


def _chunk_sizes(monkeypatch, tmp_path, *, compounds, **config_kwargs):
    # The receptor is a placeholder path that is never read (receptor preparation is faked), as in
    # test_dd126_chunk_scheduling; the overlap refusal has its own tests.
    monkeypatch.setattr("dock2md.run_engine.coordinator.require_box_encloses_receptor", lambda *a, **k: 0)
    log = tmp_path / "chunks.log"
    monkeypatch.setenv("DD395_CHUNK_LOG", str(log))
    monkeypatch.setattr(run_engine_module, "discover_ligand_candidates", lambda *a, **k: _candidates(compounds))
    monkeypatch.setattr(run_engine_module, "_worker_execute_chunk", _recording_worker)
    _patch_receptor_prep(monkeypatch)
    RunEngine(_base_config(tmp_path, **config_kwargs)).run()
    worker_logs = sorted(tmp_path.glob("chunks.log-*"))
    assert worker_logs, "no worker wrote a chunk log"
    sizes = [int(x) for worker_log in worker_logs for x in worker_log.read_text().split()]
    rows = [ln for ln in (tmp_path / "out.summary.csv").read_text().splitlines() if ln.strip()][1:]
    return sizes, [ln.split(",", 1)[0] for ln in rows]


def test_the_parallel_loop_submits_the_auto_sized_chunks_in_order(monkeypatch, tmp_path):
    sizes, identifiers = _chunk_sizes(monkeypatch, tmp_path, compounds=20, workers=2)
    assert sorted(sizes, reverse=True) == [3, 3, 3, 3, 3, 3, 2]
    assert identifiers == [c.identifier for c in _candidates(20)], "summary rows must keep discovery order"


def test_an_explicit_batch_size_is_still_the_only_chunk_in_the_parallel_loop(monkeypatch, tmp_path):
    sizes, identifiers = _chunk_sizes(monkeypatch, tmp_path, compounds=20, workers=2, prepare_batch_size=32)
    assert sizes == [20]
    assert identifiers == [c.identifier for c in _candidates(20)]


def test_few_compounds_on_many_workers_are_one_chunk_each(monkeypatch, tmp_path):
    sizes, _ = _chunk_sizes(monkeypatch, tmp_path, compounds=3, workers=8)
    assert sorted(sizes) == [1, 1, 1]
