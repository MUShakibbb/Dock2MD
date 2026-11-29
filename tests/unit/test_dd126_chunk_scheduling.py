"""
test_dd126_chunk_scheduling.py

DD-126: the ligand-preparation chunk is a SCHEDULING unit and nothing
more. These tests pin the three claims that follow from that, none of
which any pre-DD-126 test could have made:

* **Batching actually batches** (invariant I-12). A specification test,
  not a benchmark: N ligands at chunk size k must cost exactly
  `ceil(N/k)` engine preparation calls -- never one per ligand, never a
  needlessly split chunk. Every scientific invariant would still hold
  if this regressed, which is precisely why it needs its own test: an
  accidental de-optimization would otherwise be completely silent.
* **Chunk replay is per candidate** (invariants I-3/I-6/I-7 x DD-058C/
  DD-058E). A worker crash takes out a whole chunk, so recovery has to
  resubmit exactly the candidates that had not completed, re-chunk
  them, and produce every compound exactly once, in order.
* **A miscounted chunk is fatal.** The coordinator zips a chunk's
  results onto its candidates; if those ever disagree in length, the
  run must stop rather than silently attribute one compound's result
  to another. Defensive by design and unreachable in production --
  which is exactly why it is pinned here, since nothing else would
  ever exercise it.

Real docking binaries are not involved: preparation and the
per-compound body are replaced with picklable module-level stand-ins,
so what is under test is the coordinator's own bookkeeping rather than
any engine's behaviour.
"""

from __future__ import annotations

import math
import sys
from pathlib import Path

import pytest

import dock2md.run_engine as run_engine_module
from dock2md.docking_runner import PreparedReceptor
from dock2md.exceptions import DockingRunnerError
from dock2md.interaction_dataset import ProcessingSummaryRecord
from dock2md.ligand_preparer import LigandCandidate
from dock2md.run_engine import (
    CompoundResult,
    RunEngine,
    _iter_chunks,
    _prepare_chunk,
)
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


def _candidates(count: int) -> list[LigandCandidate]:
    return [
        LigandCandidate(
            identifier=f"CMPD{i}", id_source="synthetic_row_index",
            original_format="smiles", smiles="CCO",
        )
        for i in range(count)
    ]


def _patch_receptor_prep(monkeypatch):
    def fake_prepare_receptor(self, receptor_path, workspace, box, flexible_residues=()):
        return PreparedReceptor(path=workspace / "receptor.pdbqt")

    monkeypatch.setattr(VinaRunner, "prepare_receptor", fake_prepare_receptor)


def _base_config(tmp_path: Path, **kwargs) -> RunConfig:
    return RunConfig(
        receptor=tmp_path / "receptor.pdb", ligands="unused.sdf",
        csv_output=tmp_path / "out.csv", score_threshold=-7.0,
        box_center=(0.0, 0.0, 0.0), engine="vina", overwrite=True,
        runner_kwargs={"vina_bin": sys.executable}, **kwargs,
    )


# ==========================================================
# I-12: performance monotonicity -- batching actually batches
# ==========================================================


class _CountingRunner:
    """
    Stands in for a real `DockingRunner`, counting how many times the
    engine's batch preparation entry point is called and how many
    ligands each call carried. Only `prepare_ligands` matters here.
    """

    engine_name = "counting"

    def __init__(self) -> None:
        self.call_sizes: list[int] = []

    def prepare_ligands(self, batch):
        self.call_sizes.append(len(batch))
        return {
            request.candidate_index: request.workspace / "prepared.pdbqt"
            for request in batch
        }


class _PassthroughPreparer:
    """Minimal `LigandPreparer` stand-in -- no RDKit work needed here."""

    def prepare(self, candidate):
        return candidate


@pytest.mark.parametrize(
    ("ligand_count", "chunk_size", "expected_calls"),
    [
        (5, 32, 1),     # fewer ligands than the chunk size -> one call, not five
        (32, 32, 1),    # exactly one full chunk
        (64, 32, 2),    # two full chunks
        (65, 32, 3),    # two full chunks plus a short trailing one
        (1, 32, 1),     # degenerate: a single ligand still costs one call
        (5, 1, 5),      # compatibility mode: exactly the pre-DD-126 behaviour
    ],
)
def test_preparation_call_count_is_exactly_ceil_n_over_k(
    ligand_count, chunk_size, expected_calls,
):
    """
    DD-126 invariant I-12. Stated as a specification, not a benchmark:
    the number of engine preparation calls is exactly `ceil(N/k)`, so a
    future change that re-launches per ligand inside a chunk, or splits
    a chunk needlessly, fails here rather than silently costing hours
    on a screening run.

    `chunk_size=1` is compatibility mode and must cost exactly one call
    per ligand -- the pre-DD-126 behaviour, reproduced on demand.
    """

    runner = _CountingRunner()
    candidates = _candidates(ligand_count)
    indexed = list(enumerate(candidates))

    for chunk in _iter_chunks(indexed, chunk_size):
        _prepare_chunk(chunk, _PassthroughPreparer(), runner)

    assert len(runner.call_sizes) == expected_calls
    assert len(runner.call_sizes) == math.ceil(ligand_count / chunk_size)
    # Never more calls than the unbatched route would have made.
    assert len(runner.call_sizes) <= ligand_count
    # Every ligand was carried by exactly one call, and no chunk was padded.
    assert sum(runner.call_sizes) == ligand_count
    assert all(size <= chunk_size for size in runner.call_sizes)


def test_short_final_chunk_is_never_padded():
    """
    `auto` is `min(32, remaining)`: a run never waits to fill a chunk,
    so a 65-ligand run's third call carries exactly one ligand.
    """

    runner = _CountingRunner()
    for chunk in _iter_chunks(list(enumerate(_candidates(65))), 32):
        _prepare_chunk(chunk, _PassthroughPreparer(), runner)

    assert runner.call_sizes == [32, 32, 1]


def test_chunking_preserves_order_and_membership():
    """
    Invariant I-3/I-4: chunking is a partition of the original order --
    every candidate appears exactly once, and consecutive order is
    preserved, so chunk boundaries cannot shift which candidate is
    which.
    """

    indexed = list(enumerate(_candidates(65)))
    flattened = [item for chunk in _iter_chunks(indexed, 32) for item in chunk]

    assert flattened == indexed


# ==========================================================
# Per-candidate failure isolation inside a batch
# ==========================================================


def test_one_failed_ligand_in_a_chunk_does_not_affect_the_others():
    """
    Invariant I-6: a batch never becomes all-or-nothing. The engine
    reports one ligand's failure as that ligand's own error; every
    other member of the same chunk is prepared normally.
    """

    class _OneFailureRunner(_CountingRunner):
        def prepare_ligands(self, batch):
            self.call_sizes.append(len(batch))
            results = {}
            for request in batch:
                if request.candidate_index == 2:
                    results[request.candidate_index] = DockingRunnerError("synthetic failure")
                else:
                    results[request.candidate_index] = request.workspace / "prepared.pdbqt"
            return results

    runner = _OneFailureRunner()
    preparations = _prepare_chunk(
        list(enumerate(_candidates(5))), _PassthroughPreparer(), runner,
    )

    assert runner.call_sizes == [5]  # still a single batched call
    failed = preparations[2]
    assert failed.failure is not None
    assert failed.failure_stage == "engine_native_preparation"
    assert failed.native_ligand_path is None
    for index in (0, 1, 3, 4):
        assert preparations[index].failure is None
        assert preparations[index].native_ligand_path is not None


def test_every_candidate_gets_its_own_workspace():
    """
    Invariant I-8: workspaces are never shared across a chunk, so
    `--keep-prepared-inputs` retains one candidate's files per
    candidate directory regardless of how preparation was scheduled.
    """

    preparations = _prepare_chunk(
        list(enumerate(_candidates(5))), _PassthroughPreparer(), _CountingRunner(),
    )
    workspaces = {prep.workspace for prep in preparations.values()}

    assert len(workspaces) == 5


# ==========================================================
# Chunk replay after a real worker crash (DD-126 x DD-058C x DD-058E)
# ==========================================================


def _fake_ok_result(candidate_index: int, candidate: LigandCandidate) -> CompoundResult:
    return CompoundResult(
        candidate_index=candidate_index, identifier=candidate.identifier,
        summary_record=ProcessingSummaryRecord(
            identifier=candidate.identifier, pose=1, cid=None,
            ligand_source="explicit_ligand", status="ok", interaction_count=0,
            chemistry_basis="reference_chemistry",
        ),
        interaction_records=(), ranking_row=None, funnel_deltas={"selected_compound_count": 1},
    )


def _crash_mid_chunk_once(
    candidate_index: int, candidate: LigandCandidate, *_args, **_kwargs,
) -> CompoundResult:
    """
    Crashes once, on the SECOND member of the second chunk -- after
    that chunk has already completed its first candidate. The chunk's
    task therefore dies with partial work done and returns nothing, so
    recovery must resubmit every candidate of that chunk, including the
    one whose work was silently lost.
    """

    import os

    flag_path = Path(os.environ["DD126_TEST_CRASH_FLAG"])
    if candidate_index == 3 and not flag_path.exists():
        flag_path.write_text("crashed")
        os._exit(1)  # hard kill -- a genuine BrokenProcessPool trigger
    return _fake_ok_result(candidate_index, candidate)


def _chunk_crash_mid_chunk_once(items) -> list[CompoundResult]:
    """Spawn-safe wrapper that delegates to the real `_worker_execute_chunk`
    with `_worker_execute_one` swapped inside the worker process."""
    from dock2md.run_engine.workers import _worker_execute_chunk

    prev = run_engine_module._worker_execute_one
    run_engine_module._worker_execute_one = _crash_mid_chunk_once
    try:
        return _worker_execute_chunk(items)
    finally:
        run_engine_module._worker_execute_one = prev


def test_chunk_replay_after_crash_yields_every_candidate_exactly_once(
    monkeypatch, tmp_path,
):
    """
    The interaction DD-126 introduces, which neither DD-058C nor
    DD-058E could previously exercise: a crash now destroys a whole
    chunk's task rather than a single candidate's.

    With 6 candidates at chunk size 2, the crash lands on candidate 3 --
    the second member of the second chunk, whose first member had
    already been processed inside the dead worker. Recovery must
    reconstruct the pool, resubmit the candidates that never completed,
    re-chunk them freely, and still produce every compound exactly
    once, in original discovery order, with no duplicate from the
    replayed work.
    """

    flag_path = tmp_path / "crashed_once"
    monkeypatch.setenv("DD126_TEST_CRASH_FLAG", str(flag_path))
    monkeypatch.setattr(
        run_engine_module, "discover_ligand_candidates", lambda *a, **k: _candidates(6),
    )
    monkeypatch.setattr(run_engine_module, "_worker_execute_chunk", _chunk_crash_mid_chunk_once)
    _patch_receptor_prep(monkeypatch)

    RunEngine(_base_config(tmp_path, workers=2, prepare_batch_size=2)).run()

    rows = [
        line for line in (tmp_path / "out.summary.csv").read_text().splitlines()
        if line.strip()
    ]
    identifiers = [line.split(",", 1)[0] for line in rows[1:]]

    assert flag_path.exists()  # the crash genuinely happened -- not a vacuous pass
    assert identifiers == [f"CMPD{i}" for i in range(6)]  # order preserved, none missing
    assert len(identifiers) == len(set(identifiers))  # no duplicate from the replay


# ==========================================================
# The defensive guard
# ==========================================================


def _return_too_few_results(items, *_args, **_kwargs) -> list[CompoundResult]:
    """A chunk task that loses a result -- must never be papered over."""

    return [_fake_ok_result(index, candidate) for index, candidate in items][:-1]


def test_chunk_returning_wrong_result_count_aborts_the_run(monkeypatch, tmp_path):
    """
    The coordinator pairs a chunk's results with its candidates
    positionally. If those lengths ever disagree, every subsequent
    pairing would be shifted by one -- silently reporting one
    compound's docking result under another compound's identity.

    Unreachable in production, and deliberately fatal rather than
    best-effort: a mismatched pairing is a scientific-integrity
    failure, not a degraded result.
    """

    monkeypatch.setattr(
        run_engine_module, "discover_ligand_candidates", lambda *a, **k: _candidates(4),
    )
    monkeypatch.setattr(run_engine_module, "_worker_execute_chunk", _return_too_few_results)
    _patch_receptor_prep(monkeypatch)

    with pytest.raises(DockingRunnerError, match="cannot be matched to candidates"):
        RunEngine(_base_config(tmp_path, workers=2, prepare_batch_size=4)).run()
