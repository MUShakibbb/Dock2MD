"""
DD-331: `interactions` must not report success when every compound/pose
failed.

`InteractionsEngine.run()` returned `None` and `CLI._run_interactions`
returned a hardcoded `0`, so a run whose every unit failed exited 0
having written a header-only interactions CSV -- while the summary CSV
recorded `status=failed` for each one. `dock2md interactions ... &&
next_stage` therefore advanced on total failure, and the only signal was
a `WARNING`, the one level `--quiet` suppresses.

This is the rule DD-263/DD-278 already apply to `batch` ("no complexes
were built -- ... every compound was skipped or failed"), which this path
contradicted.

These tests drive the real parser and the real `InteractionsEngine` on
the committed CID 3152 Vina fixture. The all-failed case fails during
reconstruction, before PLIP, so no external binary is involved.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from dock2md.cli import CLI
from dock2md.exceptions import Dock2MDError
from dock2md.interaction_dataset import InteractionDatasetWriter, ProcessingSummaryRecord

FIXTURE = Path(__file__).resolve().parents[1] / "fixtures" / "cid3152"


def _interactions(out_csv, receptor, *extra):
    cli = CLI()
    args = cli.parser.parse_args([
        "interactions",
        "-r", str(receptor),
        "-d", str(FIXTURE / "cid3152_docking.pdbqt"),
        "-l", str(FIXTURE / "cid3152_ligand.sdf"),
        "-o", str(out_csv),
        "--overwrite",
        *extra,
    ])
    return cli._run_interactions(args)


def _summary(record_status: str) -> ProcessingSummaryRecord:
    return ProcessingSummaryRecord(
        identifier="x",
        pose=1,
        cid=None,
        ligand_source="explicit_ligand",
        status=record_status,
        interaction_count=0,
        chemistry_basis="reference_chemistry",
    )


# ---------------------------------------------------------------- engine


def test_every_unit_failing_is_an_error(tmp_path):
    """The defect itself: a missing receptor fails the only unit, and
    the command must refuse rather than exit 0."""

    out = tmp_path / "v.csv"
    with pytest.raises(
        Dock2MDError,
        match=r"no compound/pose was analyzed successfully -- 0 of 1",
    ):
        _interactions(out, tmp_path / "nope.pdbqt")


def test_artifacts_are_still_written_when_the_run_fails(tmp_path):
    """The guard is raised last, so the detailed record a user needs to
    diagnose the failure is still on disk -- only the exit code changed."""

    out = tmp_path / "v.csv"
    with pytest.raises(Dock2MDError):
        _interactions(out, tmp_path / "nope.pdbqt")

    summary = out.with_suffix(".summary.csv")
    assert out.exists(), "interactions CSV must still be written"
    assert summary.exists(), "summary CSV must still be written"

    rows = summary.read_text().splitlines()
    assert len(rows) == 2, "header plus the one failed unit"
    assert "failed" in rows[1]


# ---------------------------------------------------------------- writer


def test_counters_start_at_zero(tmp_path):
    with InteractionDatasetWriter(tmp_path / "a.csv") as writer:
        assert writer.summarized == 0
        assert writer.succeeded == 0


def test_failed_rows_are_not_counted_as_successes(tmp_path):
    with InteractionDatasetWriter(tmp_path / "b.csv") as writer:
        writer.write_summary(_summary("failed"))
        writer.write_summary(_summary("failed"))
        assert writer.summarized == 2
        assert writer.succeeded == 0


def test_zero_interactions_counts_as_a_success(tmp_path):
    """A valid PLIP run that legitimately found nothing is a result, not
    a failure -- the guard must not fire for it. Were this counted as a
    failure, a genuine "no interactions anywhere" dataset would start
    exiting 1."""

    with InteractionDatasetWriter(tmp_path / "c.csv") as writer:
        writer.write_summary(_summary("zero_interactions"))
        assert writer.summarized == 1
        assert writer.succeeded == 1


def test_partial_success_leaves_the_guard_closed(tmp_path):
    """One success among failures is still a successful command, exactly
    as `batch` treats a partially-built batch."""

    with InteractionDatasetWriter(tmp_path / "d.csv") as writer:
        writer.write_summary(_summary("failed"))
        writer.write_summary(_summary("ok"))
        writer.write_summary(_summary("failed"))
        assert writer.summarized == 3
        assert writer.succeeded == 1
        assert not (writer.summarized and not writer.succeeded)


@pytest.mark.parametrize("status", ["ok", "zero_interactions"])
def test_any_non_failed_status_is_a_success(tmp_path, status):
    with InteractionDatasetWriter(tmp_path / f"e_{status}.csv") as writer:
        writer.write_summary(_summary(status))
        assert writer.succeeded == 1
