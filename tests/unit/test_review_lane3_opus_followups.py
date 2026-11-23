"""Opus review of #578: follow-ups on --strict (DD-486) and the threshold sign warning (DD-487)."""

from __future__ import annotations

from pathlib import Path
from types import SimpleNamespace

import pytest

from dock2md.exceptions import DockingRunnerError
from dock2md.interaction_dataset import ProcessingSummaryRecord
from dock2md.run_engine.coordinator import report_partial_failure
from dock2md.workflow_config.loader import load_workflow_config

RECEPTOR = next(Path(__file__).resolve().parents[1].rglob("*.pdb"))


def test_compounds_removed_by_the_compound_filters_did_not_pass():
    """`filtered` rows are not failures, but they are not passes either."""
    writer = SimpleNamespace(
        summarized=3, succeeded=3, gated=0, filtered=3, summary_path=Path("out.summary.csv"),
    )
    with pytest.raises(DockingRunnerError, match="--strict"):
        report_partial_failure(writer, strict=True, resuming=False)
    writer.filtered = 2
    report_partial_failure(writer, strict=True, resuming=False)


def test_the_summary_writer_counts_filtered_rows_as_succeeded_and_filtered():
    from dock2md.interaction_dataset import InteractionDatasetWriter

    writer = InteractionDatasetWriter.__new__(InteractionDatasetWriter)
    writer.summarized = writer.succeeded = writer.gated = writer.filtered = 0
    writer._summary_writer = SimpleNamespace(writerow=lambda row: None)
    writer._summary_file = SimpleNamespace(flush=lambda: None)
    record = SimpleNamespace(status="filtered", to_row=lambda: [])
    writer.write_summary(record)
    assert (writer.summarized, writer.succeeded, writer.gated, writer.filtered) == (1, 1, 0, 1)


def _workflow(tmp_path: Path, threshold_line: str) -> Path:
    (tmp_path / "receptor.pdb").write_bytes(RECEPTOR.read_bytes())
    (tmp_path / "l.csv").write_text("name,smiles\nbz,c1ccccc1\n")
    path = tmp_path / "w.yaml"
    path.write_text(
        "receptor: receptor.pdb\nligands: l.csv\n"
        "docking:\n  engine: gnina\n  box:\n    center: [0, 0, 0]\n    size: [10, 10, 10]\n"
        f"{threshold_line}"
        "output:\n  interactions_csv: out.csv\n"
    )
    return path


FLAGS = {"gnina_score": "minimizedaffinity"}


def test_the_command_line_gnina_score_decides_the_direction_of_the_sign_check(tmp_path):
    right = load_workflow_config(_workflow(tmp_path, "score_gate:\n  threshold: -7.0\n"), cli_overrides=FLAGS)
    assert right.deprecation_warnings == ()
    wrong = load_workflow_config(_workflow(tmp_path, "score_gate:\n  threshold: 7.0\n"), cli_overrides=FLAGS)
    assert any("positive" in w for w in wrong.deprecation_warnings)


def test_the_permissive_threshold_follows_the_command_line_gnina_score(tmp_path):
    """A lower-is-better score with no gate must not get the -inf threshold of the file's default score."""
    workflow = load_workflow_config(_workflow(tmp_path, ""), cli_overrides=FLAGS)
    assert workflow.run_config.score_threshold > 0
