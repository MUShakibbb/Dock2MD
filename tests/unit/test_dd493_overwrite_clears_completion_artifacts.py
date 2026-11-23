"""
DD-493: `--overwrite` removes the replaced run's completion artifacts when it starts.

Before this change `--overwrite` rewrote the CSVs and `run_provenance.json` (whose
`completed_at` is absent while a run is in flight) and left the previous run's
`run_manifest.json`, `PROVENANCE.md`, `CITATION.txt` and `final_ranking.csv`.
If the new run was then interrupted, `RunEngine._prior_run_completed` still
honoured the old manifest as completion evidence (the pre-DD-135 clause), so
`resume: auto` refused the new run's own checkpoint as "a completed run".
Shown with real Vina on the `4960afa6` tree: `_prior_run_completed -> True`,
checkpoint `complete`, exit 1, with Run A's manifest byte-identical (same
SHA-256) beside Run B's half-written CSVs.
"""

from __future__ import annotations

import csv
import json
from pathlib import Path

import pytest

from dock2md.exceptions import DockingRunnerError, WriterError
from dock2md.interaction_dataset import InteractionDatasetWriter
from dock2md.resume import ranking_state_path, run_provenance_path
from dock2md.run_manifest import build_effective_configuration
from dock2md.run_engine import RunEngine
from dock2md.validation import CHECKPOINT_COMPLETE, CHECKPOINT_RESUMABLE, classify_checkpoint
from dock2md.vina_runner import VinaRunner
from tests.unit.test_run_engine_resume_orchestration import (
    _DockOnlyRankingWorkflow, _base_config, _fake_dock_only_pipeline,
)

SCORES = {"AAA": -9.0, "BBB": -6.0, "CCC": -7.5}


class _Crash(BaseException):
    """A process dying mid-run (a BaseException, so no per-compound handler swallows it)."""


@pytest.fixture(autouse=True)
def _isolate(monkeypatch):
    monkeypatch.setattr(
        "dock2md.run_engine.coordinator.require_box_encloses_receptor", lambda *a, **k: 0,
    )
    monkeypatch.setattr(VinaRunner, "get_version_info", lambda self: "vina-test")


def _config(tmp_path: Path, **overrides):
    kwargs = dict(
        dock_only=True, keep_raw_docking_output=tmp_path / "poses", score_threshold=0.0,
        run_manifest=tmp_path / "run_manifest.json",  # the CLI always resolves one (DD-135)
    )
    kwargs.update(overrides)
    return _base_config(tmp_path, **kwargs)


def _workflow(tmp_path: Path):
    """The ranking workflow stub, carrying the effective configuration the loader would have built."""

    workflow = _DockOnlyRankingWorkflow(tmp_path)
    workflow.effective_configuration = build_effective_configuration(
        _config(tmp_path), interactions_enabled=False,
    )
    return workflow


def _completion_artifacts(tmp_path: Path) -> dict[str, Path]:
    return {
        "run_manifest.json": tmp_path / "run_manifest.json",
        "PROVENANCE.md": tmp_path / "PROVENANCE.md",
        "CITATION.txt": tmp_path / "CITATION.txt",
        "final_ranking.csv": tmp_path / "final_ranking.csv",
    }


def _completed_at(tmp_path: Path):
    return json.loads(run_provenance_path(tmp_path / "out.csv").read_text()).get("completed_at")


def _summary_ids(tmp_path: Path) -> list[str]:
    path = InteractionDatasetWriter.derive_summary_path(tmp_path / "out.csv")
    with path.open(newline="", encoding="utf-8") as handle:
        return [row["identifier"] for row in csv.DictReader(handle)]


def _crash_on_nth_dock(monkeypatch, n: int) -> None:
    """Wrap the faked `VinaRunner.execute` so the `n`-th docking call dies."""

    real_execute = VinaRunner.execute
    calls = {"count": 0}

    def execute(self, receptor, ligand_path, box, workspace):
        calls["count"] += 1
        if calls["count"] == n:
            raise _Crash()
        return real_execute(self, receptor, ligand_path, box, workspace)

    monkeypatch.setattr(VinaRunner, "execute", execute)


def test_overwrite_start_clears_the_completed_runs_artifacts_and_the_new_run_resumes(monkeypatch, tmp_path):
    _fake_dock_only_pipeline(monkeypatch, tmp_path, SCORES)
    csv_path = tmp_path / "out.csv"

    # Run A: complete. Everything that says "finished" exists.
    RunEngine(_config(tmp_path), workflow=_workflow(tmp_path)).run()
    artifacts = _completion_artifacts(tmp_path)
    assert all(path.exists() for path in artifacts.values()), {k: v.exists() for k, v in artifacts.items()}
    assert _completed_at(tmp_path)
    run_a_manifest = artifacts["run_manifest.json"].read_bytes()

    # Run B: --overwrite, dies while docking the second compound.
    _crash_on_nth_dock(monkeypatch, 2)
    with pytest.raises(_Crash):
        RunEngine(
            _config(tmp_path, overwrite=True), workflow=_workflow(tmp_path),
        ).run()

    for name, path in artifacts.items():
        assert not path.exists(), f"{name} of the replaced run survived --overwrite"
    assert _completed_at(tmp_path) is None
    assert _summary_ids(tmp_path) == ["AAA"]  # Run B's own first compound

    engine = RunEngine(_config(tmp_path, overwrite=False, resume="auto"), workflow=_workflow(tmp_path))
    provenance_path = run_provenance_path(csv_path)
    assert engine._prior_run_completed(provenance_path) is False
    state, _ = classify_checkpoint(
        primary=csv_path, companion=InteractionDatasetWriter.derive_summary_path(csv_path),
        provenance=provenance_path, completed=engine._prior_run_completed(provenance_path),
    )
    assert state == CHECKPOINT_RESUMABLE and state != CHECKPOINT_COMPLETE

    # Run C: resume: auto continues Run B instead of refusing it as "completed".
    monkeypatch.undo()  # drop the crashing wrapper; re-install the fakes below
    monkeypatch.setattr(
        "dock2md.run_engine.coordinator.require_box_encloses_receptor", lambda *a, **k: 0,
    )
    monkeypatch.setattr(VinaRunner, "get_version_info", lambda self: "vina-test")
    _fake_dock_only_pipeline(monkeypatch, tmp_path, SCORES)
    RunEngine(
        _config(tmp_path, overwrite=False, resume="auto"), workflow=_workflow(tmp_path),
    ).run()

    assert _summary_ids(tmp_path) == ["AAA", "BBB", "CCC"]
    assert _completed_at(tmp_path)
    assert artifacts["run_manifest.json"].read_bytes() != run_a_manifest  # Run C's own, not Run A's
    manifest = json.loads(artifacts["run_manifest.json"].read_text())
    assert manifest["run_stage"]["resume_used"] is True
    assert manifest["run_stage"]["resumed_compound_count"] == 1
    with artifacts["final_ranking.csv"].open(newline="") as handle:
        assert [row["compound_id"] for row in csv.DictReader(handle)] == ["AAA", "CCC", "BBB"]


def test_a_manifest_that_documents_another_run_refuses_before_anything_is_deleted(monkeypatch, tmp_path):
    _fake_dock_only_pipeline(monkeypatch, tmp_path, SCORES)
    artifacts = _completion_artifacts(tmp_path)
    foreign = {"command": "run", "owner": str(tmp_path / "elsewhere" / "other.csv")}
    artifacts["run_manifest.json"].write_text(json.dumps(foreign))
    artifacts["PROVENANCE.md"].write_text("# the other run\n")
    artifacts["CITATION.txt"].write_text("the other run\n")
    artifacts["final_ranking.csv"].write_text("compound_id\nother\n")
    state_path = ranking_state_path(tmp_path / "out.csv")
    state_path.write_text("")
    before = {name: path.read_bytes() for name, path in artifacts.items()}

    with pytest.raises(WriterError, match="belongs to the run that wrote"):
        RunEngine(
            _config(tmp_path, overwrite=True, overwrite_manifest=False),
            workflow=_workflow(tmp_path),
        ).run()

    assert {name: path.read_bytes() for name, path in artifacts.items()} == before
    assert state_path.exists()


def test_overwrite_manifest_replaces_another_runs_manifest(monkeypatch, tmp_path):
    _fake_dock_only_pipeline(monkeypatch, tmp_path, SCORES)
    manifest_path = tmp_path / "run_manifest.json"
    manifest_path.write_text(json.dumps({"command": "run", "owner": str(tmp_path / "other.csv")}))
    (tmp_path / "PROVENANCE.md").write_text("# the other run\n")

    RunEngine(
        _config(tmp_path, overwrite=True, overwrite_manifest=True),
        workflow=_workflow(tmp_path),
    ).run()

    assert json.loads(manifest_path.read_text())["owner"] == str((tmp_path / "out.csv").resolve())
    assert "the other run" not in (tmp_path / "PROVENANCE.md").read_text()


def test_overwrite_start_removes_a_stale_ranking_state(monkeypatch, tmp_path):
    """A `ranking_state.jsonl` left by an interrupted earlier run must not outlive a fresh --overwrite run."""

    _fake_dock_only_pipeline(monkeypatch, tmp_path, SCORES)
    csv_path = tmp_path / "out.csv"
    state_path = ranking_state_path(csv_path)
    state_path.write_text('{"stale": true}\n')

    RunEngine(_config(tmp_path, overwrite=True)).run()  # no ranking: nothing rewrites or removes the file

    assert not state_path.exists()
    assert _summary_ids(tmp_path) == ["AAA", "BBB", "CCC"]


def test_a_run_refused_for_existing_outputs_deletes_nothing(monkeypatch, tmp_path):
    """Without --overwrite there is nothing to clear: the usual preflight refuses and every file stays."""

    _fake_dock_only_pipeline(monkeypatch, tmp_path, SCORES)
    RunEngine(_config(tmp_path), workflow=_workflow(tmp_path)).run()
    artifacts = _completion_artifacts(tmp_path)
    before = {name: path.read_bytes() for name, path in artifacts.items()}

    with pytest.raises((WriterError, DockingRunnerError)):
        RunEngine(
            _config(tmp_path, overwrite=False, resume="never"), workflow=_workflow(tmp_path),
        ).run()

    assert {name: path.read_bytes() for name, path in artifacts.items()} == before


def test_overwrite_clears_orphan_provenance_and_citation_when_manifest_already_gone(monkeypatch, tmp_path):
    _fake_dock_only_pipeline(monkeypatch, tmp_path, SCORES)
    RunEngine(_config(tmp_path), workflow=_workflow(tmp_path)).run()
    artifacts = _completion_artifacts(tmp_path)
    artifacts["run_manifest.json"].unlink()

    _crash_on_nth_dock(monkeypatch, 2)
    with pytest.raises(_Crash):
        RunEngine(_config(tmp_path, overwrite=True), workflow=_workflow(tmp_path)).run()

    assert not artifacts["PROVENANCE.md"].exists()
    assert not artifacts["CITATION.txt"].exists()


def test_overwrite_without_ranking_removes_prior_final_ranking_recorded_in_manifest(monkeypatch, tmp_path):
    _fake_dock_only_pipeline(monkeypatch, tmp_path, SCORES)
    RunEngine(_config(tmp_path), workflow=_workflow(tmp_path)).run()
    final_ranking = tmp_path / "final_ranking.csv"
    assert final_ranking.exists()

    _crash_on_nth_dock(monkeypatch, 2)
    with pytest.raises(_Crash):
        RunEngine(_config(tmp_path, overwrite=True)).run()

    assert not final_ranking.exists()
