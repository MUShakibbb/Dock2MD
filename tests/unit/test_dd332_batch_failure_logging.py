"""
DD-332: a per-compound failure in `batch` must not print a Python
traceback when the error is an expected, already-typed data condition.

`BuildEngine.run_batch` caught bare `Exception` and called
`logger.exception`, so every failed compound cost ~26 lines -- 8 progress
lines, ~10 traceback frames each repeating the absolute checkout path
(leaking internal paths), and the summary row. A 1000-compound screen
with a 5% failure rate buried the results under ~500 stack traces for
what are ordinary input conditions, and trained users to ignore the
stack traces that do signal real defects. The clean one-liner the
summary block prints was already being appended, so the traceback added
nothing.

This mirrors the reasoning DD-060B already applied to the single-compound
`build` path, which deliberately re-raises a typed `Dock2MDError`
unchanged so the CLI reports it cleanly.

An *untyped* exception is the opposite case -- genuinely unexpected, a
real internal defect -- and keeps its traceback.
"""

from __future__ import annotations

import logging
import shutil
from pathlib import Path

import pytest

from dock2md.cli import CLI
from dock2md.engine import BuildEngine
from dock2md.exceptions import Dock2MDError, MissingHeavyAtomError

FIXTURE = Path(__file__).resolve().parents[1] / "fixtures" / "cid3152"
IDENTIFIER = "cid3152_docking"  # the Vina adapter's identity for the file below


@pytest.fixture
def dock_dir(tmp_path):
    path = tmp_path / "dock"
    path.mkdir()
    shutil.copy(FIXTURE / "cid3152_docking.pdbqt", path)
    return path


@pytest.fixture
def ligand_dir(tmp_path):
    path = tmp_path / "ligs"
    path.mkdir()
    shutil.copy(FIXTURE / "cid3152_ligand.sdf", path / f"{IDENTIFIER}.sdf")
    return path


def _run_batch_raising(monkeypatch, dock_dir, ligand_dir, out, exc):
    """Drive the real `_run_batch`/`run_batch` with one job that fails
    with `exc`. Building nothing then raises DD-263's own error, which
    is not what these tests are about -- they assert on what was logged
    on the way there."""

    def _boom(self, job):
        raise exc

    monkeypatch.setattr(BuildEngine, "_run_batch_job", _boom)
    cli = CLI()
    args = cli.parser.parse_args([
        "batch", "-r", str(FIXTURE / "receptor.pdb"), "-d", str(dock_dir),
        "-l", str(ligand_dir), "--pose", "1", "-o", str(out), "--overwrite",
    ])
    with pytest.raises(Dock2MDError, match=r"no complexes were built"):
        cli._run_batch(args)


def _failure_records(caplog):
    return [
        r for r in caplog.records
        if r.levelno == logging.ERROR and "Failed to process" in r.getMessage()
    ]


def test_typed_failure_logs_no_traceback(monkeypatch, dock_dir, ligand_dir, tmp_path, caplog):
    """The defect itself."""

    caplog.set_level(logging.DEBUG)
    _run_batch_raising(
        monkeypatch, dock_dir, ligand_dir, tmp_path / "out",
        MissingHeavyAtomError("Missing docking heavy atoms: C1, C2"),
    )

    records = _failure_records(caplog)
    assert len(records) == 1
    assert records[0].exc_info is None, "a typed per-compound error must not carry a traceback"


def test_typed_failure_keeps_the_actionable_detail(
    monkeypatch, dock_dir, ligand_dir, tmp_path, caplog,
):
    """Zero information loss: the exception text moves into the message,
    where it is now more visible than in a traceback's last line."""

    caplog.set_level(logging.DEBUG)
    _run_batch_raising(
        monkeypatch, dock_dir, ligand_dir, tmp_path / "out",
        MissingHeavyAtomError("Missing docking heavy atoms: C1, C2"),
    )

    message = _failure_records(caplog)[0].getMessage()
    assert "Missing docking heavy atoms: C1, C2" in message
    assert f"{IDENTIFIER}.pdbqt" in message
    assert "pose 1" in message


def test_untyped_failure_keeps_its_traceback(
    monkeypatch, dock_dir, ligand_dir, tmp_path, caplog,
):
    """The other half of the split: an unexpected error is a real defect,
    so the traceback is the diagnostic and must survive. A blanket
    conversion to `logger.error` would have destroyed this."""

    caplog.set_level(logging.DEBUG)
    _run_batch_raising(
        monkeypatch, dock_dir, ligand_dir, tmp_path / "out",
        RuntimeError("internal invariant violated"),
    )

    records = _failure_records(caplog)
    assert len(records) == 1
    assert records[0].exc_info is not None, "an unexpected error must keep its traceback"


@pytest.mark.parametrize(
    "exc",
    [
        MissingHeavyAtomError("Missing docking heavy atoms: C1"),
        RuntimeError("internal invariant violated"),
    ],
    ids=["typed", "untyped"],
)
def test_batch_isolation_and_reporting_are_unchanged(
    monkeypatch, dock_dir, ligand_dir, tmp_path, capsys, exc,
):
    """F-7/DD-278's outcome accounting must be identical for both
    branches: the job is still recorded as failed, and the summary block
    still prints its one reason."""

    _run_batch_raising(monkeypatch, dock_dir, ligand_dir, tmp_path / "out", exc)

    err = capsys.readouterr().err
    assert "0 of 1 job(s) built (0 skipped, 1 failed)" in err
    assert f"{IDENTIFIER}.pdbqt" in err
