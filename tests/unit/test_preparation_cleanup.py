"""
Pre-0.5.0 P5: `_prepare_chunk` does not leak `dock2md_run_ligand_*` directories when it raises.

`_prepare_chunk` creates one temporary workspace per candidate and hands them
back inside the returned preparations, whose owner (the pipeline) removes each
one in its own `finally`. An exception that escaped the chunk part-way, from the
RDKit preparer or from the engine's batch preparation, returned nothing, so
every workspace made so far stayed in the temp directory for good. Over a large
library a repeated failure of that kind filled it.

The temp directory is redirected into `tmp_path` here so the count is exact and
nothing depends on (or touches) the real `/tmp`.
"""

from __future__ import annotations

import tempfile
from pathlib import Path

import pytest

import dock2md.run_engine.preparation as preparation_module
from dock2md.docking_runner import LigandBatchRequest
from dock2md.exceptions import LigandPreparationError
from dock2md.ligand_preparer import LigandCandidate
from dock2md.run_engine import _prepare_chunk


@pytest.fixture
def scratch(tmp_path, monkeypatch) -> Path:
    """Every `tempfile.mkdtemp()` without an explicit dir lands in here."""

    root = tmp_path / "tmp"
    root.mkdir()
    monkeypatch.setattr(tempfile, "tempdir", str(root))
    return root


def _leaked(scratch: Path) -> list[str]:
    return sorted(p.name for p in scratch.glob("dock2md_run_ligand_*"))


def _candidates(count: int, **kwargs) -> list[tuple[int, LigandCandidate]]:
    return [
        (
            index,
            LigandCandidate(
                identifier=f"CMPD{index}", id_source="synthetic_row_index",
                original_format="smiles", smiles="CCO", **kwargs,
            ),
        )
        for index in range(count)
    ]


class _Preparer:
    """A `LigandPreparer` stand-in whose `prepare` runs `behaviour(candidate)` for each call."""

    def __init__(self, behaviour=lambda candidate: candidate):
        self.behaviour = behaviour
        self.calls = 0

    def prepare(self, candidate):
        self.calls += 1
        return self.behaviour(candidate)


class _Runner:
    engine_name = "fake"

    def __init__(self, behaviour=None):
        self.behaviour = behaviour

    def prepare_ligands(self, batch: list[LigandBatchRequest]):
        if self.behaviour is not None:
            return self.behaviour(batch)
        return {r.candidate_index: r.workspace / "prepared.pdbqt" for r in batch}


# ---------------------------------------------------------------------------
# An unexpected exception mid-chunk leaves nothing behind
# ---------------------------------------------------------------------------


def test_an_unexpected_error_from_the_preparer_leaks_no_workspace(scratch):
    def explode_on_third(candidate):
        if candidate.identifier == "CMPD2":
            raise RuntimeError("unexpected RDKit failure")
        return candidate

    preparer = _Preparer(explode_on_third)

    with pytest.raises(RuntimeError, match="unexpected RDKit failure"):
        _prepare_chunk(_candidates(5), preparer, _Runner())

    assert preparer.calls == 3  # it really did get as far as creating three workspaces
    assert _leaked(scratch) == []


def test_an_error_from_the_engine_batch_preparation_leaks_no_workspace(scratch):
    def boom(batch):
        raise OSError("meeko subprocess could not be started")

    with pytest.raises(OSError, match="meeko subprocess"):
        _prepare_chunk(_candidates(4), _Preparer(), _Runner(boom))

    assert _leaked(scratch) == []


def test_an_interrupt_mid_chunk_leaks_no_workspace_and_is_re_raised(scratch):
    """`BaseException`: a Ctrl-C in a long chunk must not leave the directories either."""

    def interrupt(candidate):
        if candidate.identifier == "CMPD1":
            raise KeyboardInterrupt
        return candidate

    with pytest.raises(KeyboardInterrupt):
        _prepare_chunk(_candidates(3), _Preparer(interrupt), _Runner())

    assert _leaked(scratch) == []


def test_an_unexpected_error_while_staging_a_docking_ready_pdbqt_leaks_no_workspace(scratch, monkeypatch):
    def broken_copy(source, workspace, identifier):
        raise PermissionError("cannot copy into the workspace")

    monkeypatch.setattr(preparation_module, "_stage_docking_ready_pdbqt", broken_copy)
    items = [
        (0, LigandCandidate(identifier="PRE0", id_source="x", original_format="pdbqt",
                            docking_ready_pdbqt=Path("a.pdbqt"))),
        (1, LigandCandidate(identifier="PRE1", id_source="x", original_format="pdbqt",
                            docking_ready_pdbqt=Path("b.pdbqt"))),
    ]

    with pytest.raises(PermissionError):
        _prepare_chunk(items, _Preparer(), _Runner())

    assert _leaked(scratch) == []


def test_the_original_exception_is_what_the_caller_sees(scratch):
    """Cleanup must never mask the failure: same object, same type, same message."""

    original = ValueError("the real cause")

    def raise_original(candidate):
        raise original

    with pytest.raises(ValueError) as excinfo:
        _prepare_chunk(_candidates(2), _Preparer(raise_original), _Runner())

    assert excinfo.value is original
    assert _leaked(scratch) == []


def test_a_workspace_that_cannot_be_removed_does_not_replace_the_error(scratch, monkeypatch):
    """`ignore_errors=True`: a cleanup problem is not allowed to hide the failure that caused it."""

    def failing_rmtree(path, ignore_errors=False, **kwargs):
        if not ignore_errors:
            raise OSError("read-only file system")

    monkeypatch.setattr(preparation_module.shutil, "rmtree", failing_rmtree)

    def explode(candidate):
        raise RuntimeError("the real cause")

    with pytest.raises(RuntimeError, match="the real cause"):
        _prepare_chunk(_candidates(2), _Preparer(explode), _Runner())


# ---------------------------------------------------------------------------
# The paths that succeed are unchanged
# ---------------------------------------------------------------------------


def test_a_successful_chunk_keeps_every_workspace_for_its_owner(scratch):
    preparations = _prepare_chunk(_candidates(4), _Preparer(), _Runner())

    assert len(preparations) == 4
    assert len(_leaked(scratch)) == 4  # not removed here: the pipeline owns and removes them
    assert {p.workspace for p in preparations.values()} == {scratch / name for name in _leaked(scratch)}
    assert all(p.workspace.is_dir() for p in preparations.values())


def test_a_handled_per_candidate_failure_keeps_its_workspace_and_the_rest_of_the_chunk(scratch):
    """`LigandPreparationError` is the isolated, expected failure: it is recorded, not raised."""

    def fail_one(candidate):
        if candidate.identifier == "CMPD1":
            raise LigandPreparationError("bad ligand")
        return candidate

    preparations = _prepare_chunk(_candidates(3), _Preparer(fail_one), _Runner())

    assert preparations[1].failure_stage == "ligand_preparation"
    assert preparations[0].failure is None and preparations[2].failure is None
    assert len(_leaked(scratch)) == 3
    assert all(p.workspace.is_dir() for p in preparations.values())


def test_the_chunk_after_a_failed_one_is_not_affected(scratch):
    """Cleanup is per call: a failing chunk takes only its own workspaces with it."""

    survivors = _prepare_chunk(_candidates(2), _Preparer(), _Runner())
    assert len(_leaked(scratch)) == 2

    with pytest.raises(RuntimeError):
        _prepare_chunk(_candidates(3), _Preparer(lambda c: (_ for _ in ()).throw(RuntimeError("x"))), _Runner())

    assert sorted(p.workspace.name for p in survivors.values()) == _leaked(scratch)
    assert all(p.workspace.is_dir() for p in survivors.values())
