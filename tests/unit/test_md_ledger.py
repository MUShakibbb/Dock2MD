"""
test_md_ledger.py

Real, pure-Python validation of the per-compound MD ledger (DD-067) --
mirrors `resume.read_completed_candidates`'s own real test discipline:
no mocking needed, this is plain file I/O.
"""

from __future__ import annotations

from pathlib import Path

from dock2md.md_ledger import MDLedgerWriter, read_completed_compound_stages, read_interrupted_stage


def test_write_row_then_read_back(tmp_path):
    path = tmp_path / "md.ledger.csv"
    with MDLedgerWriter(path) as ledger:
        ledger.write_row(
            compound_id="CID1", stage="em", status="completed",
            coordinate_path=tmp_path / "em.gro", checkpoint_path=None,
            wall_seconds=12.5, exit_code=0, timestamp_utc="2026-01-01T00:00:00+00:00",
        )
        ledger.write_row(
            compound_id="CID1", stage="nvt", status="completed",
            coordinate_path=tmp_path / "nvt.gro", checkpoint_path=tmp_path / "nvt.cpt",
            wall_seconds=6.0, exit_code=0, timestamp_utc="2026-01-01T00:01:00+00:00",
        )
    completed = read_completed_compound_stages(path)
    assert completed == {"CID1": {"em", "nvt"}}


def test_failed_rows_excluded_from_completed(tmp_path):
    path = tmp_path / "md.ledger.csv"
    with MDLedgerWriter(path) as ledger:
        ledger.write_row(
            compound_id="CID1", stage="em", status="completed",
            coordinate_path=Path("em.gro"), checkpoint_path=None,
            wall_seconds=1.0, exit_code=0, timestamp_utc="t",
        )
        ledger.write_row(
            compound_id="CID1", stage="nvt", status="failed",
            coordinate_path=None, checkpoint_path=None,
            wall_seconds=1.0, exit_code=1, timestamp_utc="t",
        )
    completed = read_completed_compound_stages(path)
    assert completed == {"CID1": {"em"}}  # nvt (failed) excluded


def test_missing_ledger_returns_empty_dict(tmp_path):
    assert read_completed_compound_stages(tmp_path / "does_not_exist.csv") == {}


def test_multiple_compounds_tracked_independently(tmp_path):
    path = tmp_path / "md.ledger.csv"
    with MDLedgerWriter(path) as ledger:
        ledger.write_row(
            compound_id="CID1", stage="em", status="completed",
            coordinate_path=Path("a.gro"), checkpoint_path=None,
            wall_seconds=1.0, exit_code=0, timestamp_utc="t",
        )
        ledger.write_row(
            compound_id="CID2", stage="em", status="completed",
            coordinate_path=Path("b.gro"), checkpoint_path=None,
            wall_seconds=1.0, exit_code=0, timestamp_utc="t",
        )
    completed = read_completed_compound_stages(path)
    assert completed == {"CID1": {"em"}, "CID2": {"em"}}


def test_writer_reopens_and_appends_without_duplicate_header(tmp_path):
    path = tmp_path / "md.ledger.csv"
    with MDLedgerWriter(path) as ledger:
        ledger.write_row(
            compound_id="CID1", stage="em", status="completed",
            coordinate_path=Path("a.gro"), checkpoint_path=None,
            wall_seconds=1.0, exit_code=0, timestamp_utc="t",
        )
    with MDLedgerWriter(path) as ledger:
        ledger.write_row(
            compound_id="CID1", stage="nvt", status="completed",
            coordinate_path=Path("b.gro"), checkpoint_path=Path("b.cpt"),
            wall_seconds=2.0, exit_code=0, timestamp_utc="t",
        )
    lines = path.read_text().splitlines()
    header_lines = [l for l in lines if l.startswith("compound_id,")]
    assert len(header_lines) == 1  # only one header, even after reopening
    assert read_completed_compound_stages(path) == {"CID1": {"em", "nvt"}}


# ==========================================================
# DD-076: "running" status + `read_interrupted_stage` -- the real
# signal an external kill (SIGKILL/walltime/OOM) leaves behind, since a
# killed process never reaches the "completed"/"failed" write paths.
# ==========================================================


def test_running_row_excluded_from_completed_stages(tmp_path):
    path = tmp_path / "md.ledger.csv"
    with MDLedgerWriter(path) as ledger:
        ledger.write_row(
            compound_id="CID1", stage="em", status="completed",
            coordinate_path=Path("em.gro"), checkpoint_path=None,
            wall_seconds=1.0, exit_code=0, timestamp_utc="t",
        )
        ledger.write_row(
            compound_id="CID1", stage="production", status="running",
            coordinate_path=None, checkpoint_path=None,
            wall_seconds=0.0, exit_code=-1, timestamp_utc="t",
        )
    assert read_completed_compound_stages(path) == {"CID1": {"em"}}


def test_read_interrupted_stage_finds_stage_whose_last_row_is_running(tmp_path):
    path = tmp_path / "md.ledger.csv"
    with MDLedgerWriter(path) as ledger:
        ledger.write_row(
            compound_id="CID1", stage="em", status="completed",
            coordinate_path=Path("em.gro"), checkpoint_path=None,
            wall_seconds=1.0, exit_code=0, timestamp_utc="t",
        )
        ledger.write_row(
            compound_id="CID1", stage="nvt", status="completed",
            coordinate_path=Path("nvt.gro"), checkpoint_path=Path("nvt.cpt"),
            wall_seconds=1.0, exit_code=0, timestamp_utc="t",
        )
        ledger.write_row(
            compound_id="CID1", stage="npt", status="completed",
            coordinate_path=Path("npt.gro"), checkpoint_path=Path("npt.cpt"),
            wall_seconds=1.0, exit_code=0, timestamp_utc="t",
        )
        ledger.write_row(
            compound_id="CID1", stage="production", status="running",
            coordinate_path=None, checkpoint_path=None,
            wall_seconds=0.0, exit_code=-1, timestamp_utc="t",
        )
    assert read_interrupted_stage(path, "CID1") == "production"


def test_read_interrupted_stage_none_when_every_stage_resolved(tmp_path):
    path = tmp_path / "md.ledger.csv"
    with MDLedgerWriter(path) as ledger:
        ledger.write_row(
            compound_id="CID1", stage="em", status="completed",
            coordinate_path=Path("em.gro"), checkpoint_path=None,
            wall_seconds=1.0, exit_code=0, timestamp_utc="t",
        )
    assert read_interrupted_stage(path, "CID1") is None


def test_read_interrupted_stage_none_for_empty_ledger(tmp_path):
    assert read_interrupted_stage(tmp_path / "does_not_exist.csv", "CID1") is None


def test_read_interrupted_stage_second_attempt_supersedes_first_running_row(tmp_path):
    """
    Repeated interruption (attempt 1 interrupted, attempt 2 also
    interrupted before resolving): the ledger accumulates TWO "running"
    rows for the same stage, never deleting the first -- the stage is
    still correctly reported as interrupted, not double-counted or lost.
    """

    path = tmp_path / "md.ledger.csv"
    with MDLedgerWriter(path) as ledger:
        ledger.write_row(
            compound_id="CID1", stage="production", status="running",
            coordinate_path=None, checkpoint_path=None,
            wall_seconds=0.0, exit_code=-1, timestamp_utc="attempt-1",
        )
        ledger.write_row(
            compound_id="CID1", stage="production", status="running",
            coordinate_path=None, checkpoint_path=None,
            wall_seconds=0.0, exit_code=-1, timestamp_utc="attempt-2",
        )
    assert read_interrupted_stage(path, "CID1") == "production"


def test_read_interrupted_stage_completed_after_running_is_not_interrupted(tmp_path):
    """A "running" row followed by that same stage's real "completed"
    row (the normal, successful path) must NOT be reported as interrupted."""

    path = tmp_path / "md.ledger.csv"
    with MDLedgerWriter(path) as ledger:
        ledger.write_row(
            compound_id="CID1", stage="production", status="running",
            coordinate_path=None, checkpoint_path=None,
            wall_seconds=0.0, exit_code=-1, timestamp_utc="t1",
        )
        ledger.write_row(
            compound_id="CID1", stage="production", status="completed",
            coordinate_path=Path("production.gro"), checkpoint_path=Path("production.cpt"),
            wall_seconds=5.0, exit_code=0, timestamp_utc="t2",
        )
    assert read_interrupted_stage(path, "CID1") is None


def test_read_interrupted_stage_scoped_per_compound(tmp_path):
    path = tmp_path / "md.ledger.csv"
    with MDLedgerWriter(path) as ledger:
        ledger.write_row(
            compound_id="CID1", stage="production", status="running",
            coordinate_path=None, checkpoint_path=None,
            wall_seconds=0.0, exit_code=-1, timestamp_utc="t",
        )
        ledger.write_row(
            compound_id="CID2", stage="em", status="completed",
            coordinate_path=Path("em.gro"), checkpoint_path=None,
            wall_seconds=1.0, exit_code=0, timestamp_utc="t",
        )
    assert read_interrupted_stage(path, "CID1") == "production"
    assert read_interrupted_stage(path, "CID2") is None
