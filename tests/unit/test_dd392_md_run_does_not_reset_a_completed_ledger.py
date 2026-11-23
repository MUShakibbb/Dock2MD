"""
F-K4: `md run` with `resume: false` on a workspace whose ledger holds a completed
stage used to delete the ledger and start over, silently. Every shipped template
says `resume: false`, so re-running the same command in the same directory after
an interrupted job was enough. It now refuses, before anything is prepared.

Uses the same fake engines as the DD-325 gate test.
"""

from __future__ import annotations

from dataclasses import replace

import pytest

import dock2md.md_run_orchestrator as orch
from dock2md.exceptions import MDResumeError
from dock2md.md_ledger import MDLedgerWriter
from tests.unit.test_md_run_orchestrator_dispatch import _Recorder, _make_config, _patch_engines


def _write_ledger(config, *rows):
    ledger_path = config.workspace / "md.ledger.csv"
    config.workspace.mkdir(parents=True, exist_ok=True)
    with MDLedgerWriter(ledger_path) as ledger:
        for stage, status in rows:
            ledger.write_row(
                compound_id=config.identifier, stage=stage, status=status, coordinate_path=None,
                checkpoint_path=None, wall_seconds=1.0, exit_code=0 if status == "completed" else 1,
                timestamp_utc="2026-10-17T00:00:00+00:00",
            )
    return ledger_path


def test_a_workspace_with_a_completed_stage_is_not_silently_reset(monkeypatch, tmp_path):
    config = _make_config(tmp_path, mode="apo")
    ledger_path = _write_ledger(config, ("em", "completed"), ("nvt", "running"))
    recorder = _Recorder()
    _patch_engines(monkeypatch, recorder)
    with pytest.raises(MDResumeError, match="already holds a run that completed em"):
        orch.run_md_workflow(config)
    assert ledger_path.exists(), "the earlier run's ledger must survive the refusal"
    touched = [c for c in recorder.calls if c.startswith(("PreparationEngine", "SimulationEngine", "AnalysisEngine"))]
    assert touched == [], f"the refusal comes before preparation, simulation and analysis: {touched}"


def test_the_message_says_how_to_continue_and_how_to_start_over(monkeypatch, tmp_path):
    config = _make_config(tmp_path, mode="apo")
    _write_ledger(config, ("em", "completed"))
    _patch_engines(monkeypatch, _Recorder())
    with pytest.raises(MDResumeError) as err:
        orch.run_md_workflow(config)
    text = str(err.value)
    assert "--resume" in text and "output.workspace" in text and "md.ledger.csv" in text
    assert "run_provenance.json" in text


def test_a_resume_of_the_same_workspace_is_not_affected(monkeypatch, tmp_path):
    config = _make_config(tmp_path, mode="apo")
    _patch_engines(monkeypatch, _Recorder())
    orch.run_md_workflow(config)
    _write_ledger(config, ("em", "completed"))
    recorder = _Recorder()
    _patch_engines(monkeypatch, recorder)
    orch.run_md_workflow(replace(config, resume=True))
    assert any(c.startswith("SimulationEngine.run_all_stages") for c in recorder.calls)


def test_a_ledger_with_no_completed_row_is_still_replaced(monkeypatch, tmp_path):
    """A first attempt that failed in its first stage left nothing worth keeping."""
    config = _make_config(tmp_path, mode="apo")
    _write_ledger(config, ("em", "failed"))
    recorder = _Recorder()
    _patch_engines(monkeypatch, recorder)
    orch.run_md_workflow(config)
    assert any(c.startswith("SimulationEngine.run_all_stages") for c in recorder.calls)


def test_a_fresh_workspace_is_not_affected(monkeypatch, tmp_path):
    recorder = _Recorder()
    _patch_engines(monkeypatch, recorder)
    orch.run_md_workflow(_make_config(tmp_path, mode="apo"))
    assert any(c.startswith("SimulationEngine.run_all_stages") for c in recorder.calls)


def test_a_ledger_that_cannot_be_read_is_refused_not_deleted(monkeypatch, tmp_path):
    """Review of PR #405: a malformed non-final row raised a bare ValueError from the reader."""
    config = _make_config(tmp_path, mode="apo")
    ledger_path = _write_ledger(config, ("em", "completed"), ("nvt", "completed"))
    lines = ledger_path.read_text().splitlines()
    lines.insert(1, "LIG,em,completed")  # a short row that is not the last
    ledger_path.write_text("\n".join(lines) + "\n")
    _patch_engines(monkeypatch, _Recorder())
    with pytest.raises(MDResumeError, match="cannot be read"):
        orch.run_md_workflow(config)
    assert ledger_path.exists()


def test_a_changed_ligand_identifier_does_not_slip_past_the_gate(monkeypatch, tmp_path):
    config = _make_config(tmp_path, mode="apo")
    ledger_path = _write_ledger(config, ("em", "completed"))
    _patch_engines(monkeypatch, _Recorder())
    with pytest.raises(MDResumeError, match="already holds a run that completed em"):
        orch.run_md_workflow(replace(config, identifier="OTHER"))
    assert ledger_path.exists()
