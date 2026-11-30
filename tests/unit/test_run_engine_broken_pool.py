"""
test_run_engine_broken_pool.py

Real (not mocked) `BrokenProcessPool` recovery tests for DD-058D's
parallel coordinator, per the DD-058C addendum's own explicit
instruction: "needs real (not just mocked) testing." A worker is made
to call `os._exit(1)` -- a genuine, hard process termination that
`ProcessPoolExecutor` cannot distinguish from a real segfault -- which
is exactly what turns a `concurrent.futures.Future.result()` call into
`BrokenProcessPool`, not an ordinary Python exception. No real docking
binary is needed: `VinaRunner.prepare_receptor` and the per-compound
worker body are both replaced with lightweight, picklable, module-level
stand-ins so this test isolates the coordinator's own recovery logic
(DD-058C's revised policy: one controlled pool reconstruction +
resubmission attempt, then abort with a clear error on repeated
failures) from real docking-engine behavior.

Also covers the DD-058B x DD-058D interaction: an ORDINARY per-compound
failure (e.g. a real docking.timeout) is a fundamentally different
event from a worker process crash -- the worker stays alive and simply
returns a "failed" `CompoundResult`, never touching pool health at all
-- verified with a real multi-worker `ProcessPoolExecutor` run, not
just by code inspection, via `test_one_compound_timeout_does_not_affect_
other_workers_or_the_coordinator` below.
"""

from __future__ import annotations

from pathlib import Path
import sys

import pytest

import dock2md.run_engine as run_engine_module
from dock2md.docking_runner import PreparedReceptor
from dock2md.exceptions import DockingRunnerError
from dock2md.interaction_dataset import ProcessingSummaryRecord
from dock2md.ligand_preparer import LigandCandidate
from dock2md.run_engine import CompoundResult, RunEngine
from dock2md.utils import RunConfig
from dock2md.vina_runner import VinaRunner


@pytest.fixture(autouse=True)
def _skip_box_receptor_overlap_check(monkeypatch):
    """F-20 / DD-256: these tests use a placeholder receptor path that is
    never read (receptor preparation is faked); the box/receptor overlap
    refusal is covered by tests/unit/test_box_receptor_overlap.py."""
    monkeypatch.setattr(
        "dock2md.run_engine.coordinator.require_box_encloses_receptor",
        lambda *a, **k: 0,
    )


_CANDIDATES = [
    LigandCandidate(identifier=f"CMPD{i}", id_source="synthetic_row_index", original_format="smiles", smiles="CCO")
    for i in range(5)
]


def _patch_receptor_prep(monkeypatch):
    def fake_prepare_receptor(self, receptor_path, workspace, box, flexible_residues=()):
        return PreparedReceptor(path=workspace / "receptor.pdbqt")

    monkeypatch.setattr(VinaRunner, "prepare_receptor", fake_prepare_receptor)


def _base_config(tmp_path: Path, workers: int) -> RunConfig:
    return RunConfig(
        receptor=tmp_path / "receptor.pdb", ligands="unused.sdf",
        csv_output=tmp_path / "out.csv", score_threshold=-7.0,
        box_center=(0.0, 0.0, 0.0), engine="vina", overwrite=True,
        runner_kwargs={"vina_bin": sys.executable}, workers=workers,
    )


def _fake_ok_result(candidate_index: int, candidate: LigandCandidate) -> CompoundResult:
    return CompoundResult(
        candidate_index=candidate_index, identifier=candidate.identifier,
        summary_record=ProcessingSummaryRecord(
            identifier=candidate.identifier, pose=1, cid=None, ligand_source="explicit_ligand",
            status="ok", interaction_count=0, chemistry_basis="reference_chemistry",
        ),
        interaction_records=(), ranking_row=None, funnel_deltas={"selected_compound_count": 1},
    )


#
# DD-126: these stand in for `_worker_execute_one`, which now also
# receives its candidate's already-completed preparation. They accept
# and ignore any extra arguments (`*_args, **_kwargs`) so that what
# they assert stays pinned to BEHAVIOUR -- pool reconstruction happens
# once, no compound is lost or duplicated, repeated failure aborts --
# rather than to that internal helper's exact signature, which is an
# implementation detail and has now changed twice.
#
# These tests also became STRONGER under DD-126 rather than weaker:
# with candidates now dispatched a chunk at a time, a worker crash
# takes out a whole chunk, so the "no duplicates from the
# resubmission" assertion below now covers chunk replay -- several
# candidates resubmitted together after a partial completion -- not
# just the single-candidate case it originally exercised.
#
# Module-level (picklable-by-reference) worker stand-ins -- a nested
# function inside a test body cannot be pickled and sent to a real
# worker process; these must live here, at module scope. A flat file
# in tmp_path is the crash-tracking flag: separate worker PROCESSES
# (and, after pool reconstruction, an entirely NEW set of processes)
# share nothing in memory, so only a filesystem or IPC-based signal
# survives across the crash.
#
def _crash_once_then_succeed(
    candidate_index: int, candidate: LigandCandidate, *_args, **_kwargs,
) -> CompoundResult:
    import os

    flag_path = Path(os.environ["DD058D_TEST_CRASH_FLAG"])
    if candidate_index == 2 and not flag_path.exists():
        flag_path.write_text("crashed")
        os._exit(1)  # hard kill -- no Python exception, no cleanup, a real BrokenProcessPool trigger
    return _fake_ok_result(candidate_index, candidate)


def _always_crash(
    candidate_index: int, candidate: LigandCandidate, *_args, **_kwargs,
) -> CompoundResult:
    import os

    if candidate_index == 1:
        os._exit(1)
    return _fake_ok_result(candidate_index, candidate)


def _run_chunk_with_worker_one(items, worker_one) -> list[CompoundResult]:
    from dock2md.run_engine.workers import _worker_execute_chunk

    prev = run_engine_module._worker_execute_one
    run_engine_module._worker_execute_one = worker_one
    try:
        return _worker_execute_chunk(items)
    finally:
        run_engine_module._worker_execute_one = prev


def _chunk_crash_once_then_succeed(items) -> list[CompoundResult]:
    return _run_chunk_with_worker_one(items, _crash_once_then_succeed)


def _chunk_always_crash(items) -> list[CompoundResult]:
    return _run_chunk_with_worker_one(items, _always_crash)


def _chunk_fake_timeout_result(items) -> list[CompoundResult]:
    return _run_chunk_with_worker_one(items, _fake_timeout_result)


def test_broken_process_pool_reconstructs_and_resubmits_once(monkeypatch, tmp_path):
    """
    One worker crash mid-run: the coordinator must reconstruct the
    pool, resubmit only the compounds that were still in flight, and
    finish the run successfully -- every compound present exactly
    once, none lost, none duplicated (DD-058C's revised
    BrokenProcessPool policy, "continue" branch).
    """

    flag_path = tmp_path / "crashed_once"
    monkeypatch.setenv("DD058D_TEST_CRASH_FLAG", str(flag_path))
    monkeypatch.setattr(run_engine_module, "discover_ligand_candidates", lambda *a, **k: _CANDIDATES)
    monkeypatch.setattr(run_engine_module, "_worker_execute_chunk", _chunk_crash_once_then_succeed)
    _patch_receptor_prep(monkeypatch)

    config = _base_config(tmp_path, workers=2)
    RunEngine(config).run()

    summary_text = (tmp_path / "out.summary.csv").read_text()
    for i in range(5):
        assert f"CMPD{i}," in summary_text
    rows = [line for line in summary_text.splitlines() if line.strip()]
    assert len(rows) == 6  # header + 5, no duplicates from the resubmission
    assert flag_path.exists()  # confirms the crash genuinely happened, not a vacuous pass


def test_broken_process_pool_aborts_after_repeated_failures(monkeypatch, tmp_path):
    """
    A worker that keeps crashing on the same compound (a systemic
    problem, e.g. DD-058A's documented rDock segfault pattern) must
    not be silently retried forever -- after DD-058C's frozen
    threshold (one reconstruction attempt), the run aborts with a
    clear, actionable error rather than hanging or looping.
    """

    monkeypatch.setattr(run_engine_module, "discover_ligand_candidates", lambda *a, **k: _CANDIDATES)
    monkeypatch.setattr(run_engine_module, "_worker_execute_chunk", _chunk_always_crash)
    _patch_receptor_prep(monkeypatch)

    config = _base_config(tmp_path, workers=2)
    with pytest.raises(DockingRunnerError, match="execution environment appears unstable"):
        RunEngine(config).run()


def _fake_timeout_result(
    candidate_index: int, candidate: LigandCandidate, *_args, **_kwargs,
) -> CompoundResult:
    """
    An ORDINARY per-compound failure (not a process crash) shaped
    exactly like a real DD-058B docking.timeout failure -- the worker
    process itself stays alive and returns a normal CompoundResult, it
    just carries a "failed" summary. Deciding by `candidate_index`
    (passed explicitly to every worker task, unlike a module-level
    counter) is deterministic regardless of which physical worker
    process happens to handle which compound.
    """

    if candidate_index == 2:
        return CompoundResult(
            candidate_index=candidate_index, identifier=candidate.identifier,
            summary_record=ProcessingSummaryRecord(
                identifier=candidate.identifier, pose=None, cid=None, ligand_source="none",
                status="failed", interaction_count=0, chemistry_basis="reference_chemistry",
                failure_stage="docking_execution",
                message=f"Vina execution for '{candidate.identifier}' exceeded the configured timeout of 0.001s",
            ),
            interaction_records=(), ranking_row=None, funnel_deltas={},
        )
    return _fake_ok_result(candidate_index, candidate)


def test_one_compound_timeout_does_not_affect_other_workers_or_the_coordinator(monkeypatch, tmp_path):
    """
    DD-058B (docking.timeout) x DD-058D (parallel execution): one
    compound's real per-compound timeout failure, arising inside one
    worker, must never affect any other worker or the coordinator's
    own bookkeeping -- every OTHER compound in the same real
    multi-worker run still completes successfully, and the timed-out
    compound is recorded exactly like any other ordinary failure, not
    treated as a pool-level event (contrast with the BrokenProcessPool
    tests above, which use a genuine process crash, not an ordinary
    failure).
    """

    monkeypatch.setattr(run_engine_module, "discover_ligand_candidates", lambda *a, **k: _CANDIDATES)
    monkeypatch.setattr(run_engine_module, "_worker_execute_chunk", _chunk_fake_timeout_result)
    _patch_receptor_prep(monkeypatch)

    config = _base_config(tmp_path, workers=2)
    RunEngine(config).run()

    summary_text = (tmp_path / "out.summary.csv").read_text()
    rows = {line.split(",")[0]: line for line in summary_text.splitlines()[1:] if line.strip()}
    assert set(rows) == {f"CMPD{i}" for i in range(5)}
    assert ",failed," in rows["CMPD2"]
    assert "docking_execution" in rows["CMPD2"]
    assert "exceeded the configured timeout" in rows["CMPD2"]
    for identifier in ("CMPD0", "CMPD1", "CMPD3", "CMPD4"):
        assert ",ok," in rows[identifier]
