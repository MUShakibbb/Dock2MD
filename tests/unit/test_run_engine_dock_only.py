"""
test_run_engine_dock_only.py

Unit coverage for dock-only mode: `dock2md run --dock-only` stops the
per-candidate pipeline right after docking (raw pose written, absolute
score gate applied), skipping reconstruction, PLIP interaction analysis,
and ranking. Purpose-built so "docking" can be a genuinely separate
workflow stage from "analysis" -- a later `batch`/`interactions` step
consumes the preserved poses.

The full end-to-end proof (real Vina producing real poses) can only run
where a docking engine is installed; here we isolate the branch logic by
patching the module-level docking helpers, so the test needs no engine.
"""

from __future__ import annotations

from pathlib import Path
from types import SimpleNamespace
from unittest.mock import MagicMock

import pytest

from dock2md import run_engine
from dock2md.utils import RunConfig


def _drive_pipeline(monkeypatch, *, dock_only, keep_raw, tmp_path,
                    ranking_active=False, ranking_primary_metric=None, records=None):
    """Run `_execute_candidate_pipeline` with every real docking dependency
    replaced by a fake, so only the dock-only branch decision is exercised.
    Returns (result, build_engine_mock, preserved_roots)."""

    # A raw docking output file in its own workspace-like dir.
    raw_dir = tmp_path / "raw_ws"
    raw_dir.mkdir()
    raw_output = raw_dir / "pose.pdbqt"
    raw_output.write_text("REMARK fake pose\n")

    native_dir = tmp_path / "native_ws"
    native_dir.mkdir()
    native_ligand = native_dir / "lig.pdbqt"
    native_ligand.write_text("REMARK fake native\n")

    ligand_preparer = MagicMock()
    prepared = MagicMock()
    prepared.write_sdf.return_value = tmp_path / "ref.sdf"
    ligand_preparer.prepare.return_value = prepared

    runner = MagicMock()
    runner.prepare_ligand.return_value = native_ligand
    runner.execute.return_value = raw_output

    fake_record = SimpleNamespace(
        score=SimpleNamespace(value=-8.0, direction=SimpleNamespace(value="lower_is_better"),
                              engine="vina"),
        pose=1, container_entry=None, raw_scores={},
    )
    engine_adapter = MagicMock()
    engine_adapter.scan_scores.return_value = (records if records is not None else [fake_record], [])

    build_engine = MagicMock()
    build_engine.config = SimpleNamespace(docking=None, ligand=None, container_entry=None)

    # Isolate: gate always passes; best record is our fake; record what got preserved.
    monkeypatch.setattr(run_engine, "passes_absolute_threshold", lambda *a, **k: True)
    monkeypatch.setattr(run_engine, "_select_best_record", lambda records: records[0])
    preserved: list[Path] = []
    # DD-294: retention is per role now (`_retain_ligand_files`), not a
    # whole-workspace `_preserve`; the spy records the raw-docking leaf.
    from dock2md.run_engine import pipeline as pipeline_module

    monkeypatch.setattr(
        pipeline_module, "_retain_ligand_files",
        lambda **kw: preserved.append(kw["poses_root"]),
    )

    # A real LigandCandidate always carries docking_ready_pdbqt (DD-092);
    # None means "prepared from chemistry", the path this test exercises.
    candidate = SimpleNamespace(identifier="LIG1", docking_ready_pdbqt=None)

    result = run_engine._execute_candidate_pipeline(
        candidate_index=0, candidate=candidate,
        receptor="receptor.pdb", box=MagicMock(),
        ligand_preparer=ligand_preparer, runner=runner,
        engine_adapter=engine_adapter, build_engine=build_engine,
        score_threshold=0.0, ranking_active=ranking_active,
        ranking_primary_metric=ranking_primary_metric,
        eligibility_expression=None, engine_name="vina", gnina_score="cnnscore",
        keep_complexes=None, keep_raw_docking_output=keep_raw,
        keep_prepared_inputs=None, dock_only=dock_only,
    )
    return result, build_engine, preserved


def test_dock_only_skips_reconstruction_and_marks_docked(monkeypatch, tmp_path):
    keep_raw = tmp_path / "raw"
    result, build_engine, preserved = _drive_pipeline(
        monkeypatch, dock_only=True, keep_raw=keep_raw, tmp_path=tmp_path,
    )

    # Reconstruction / PLIP never happen in dock-only mode.
    build_engine.reconstruct.assert_not_called()
    # The candidate is recorded as docked, with no interactions and no ranking row.
    assert result.summary_record.status == "docked"
    assert result.summary_record.interaction_count == 0
    assert result.interaction_records == ()
    assert result.ranking_row is None
    # It counts as a selected (gate-passing) compound.
    assert result.funnel_deltas.get("selected_compound_count") == 1
    # The raw pose was preserved under keep_raw_docking_output.
    assert any(keep_raw in p.parents or keep_raw == p or str(keep_raw) in str(p)
               for p in preserved)


def test_full_run_still_reconstructs_when_not_dock_only(monkeypatch, tmp_path):
    # With dock_only=False the fake build_engine.reconstruct IS reached
    # (it will be called; we don't drive it to completion, only prove the
    # branch is not short-circuited). reconstruct raising is fine -- the
    # point is that it was invoked, unlike the dock-only path above.
    result, build_engine, _ = _drive_pipeline(
        monkeypatch, dock_only=False, keep_raw=None, tmp_path=tmp_path,
    )
    build_engine.reconstruct.assert_called_once()
    # Not the dock-only sentinel status.
    assert result.summary_record.status != "docked"


def test_dock_only_requires_keep_raw_docking_output():
    with pytest.raises(ValueError, match="dock_only requires keep_raw_docking_output"):
        RunConfig(receptor="r.pdb", ligands="l.sdf", csv_output="o.csv",
                  score_threshold=-6.0, dock_only=True)


def test_dock_only_with_ranking_active_builds_a_docking_only_ranking_row(monkeypatch, tmp_path):
    """A dock-only run that ranks hands back a row built from the docked pose
    alone: no fingerprint, no heavy-atom count, eligible by construction."""
    from dock2md.run_engine import pipeline as pipeline_module

    captured = {}

    def fake_select(records, metric, n):
        captured["metric"] = metric
        return list(records)[:n]

    monkeypatch.setattr(pipeline_module, "select_pose_cohort", fake_select)
    result, build_engine, _ = _drive_pipeline(
        monkeypatch, dock_only=True, keep_raw=tmp_path / "raw", tmp_path=tmp_path,
        ranking_active=True, ranking_primary_metric="docking_score",
    )
    build_engine.reconstruct.assert_not_called()
    assert captured["metric"] == "docking_score"
    row = result.ranking_row
    assert row is not None
    assert row.compound_id == "LIG1"
    assert row.representative_pose == 1
    assert row.docking_score.value == -8.0
    assert row.query_fingerprint is None
    assert row.heavy_atom_count is None
    assert row.interaction_eligibility_pass is True
    assert result.summary_record.status == "docked"
    assert result.funnel_deltas.get("eligible_compound_count") == 1


def test_dock_only_summary_records_the_representative_pose_not_the_native_best(monkeypatch, tmp_path):
    """When the ranking's primary metric picks a pose other than the native
    best (GNINA `cnn_score`), the summary row and the ranking row name the
    same pose, as in a full run."""
    from dock2md.run_engine import pipeline as pipeline_module

    def record(pose, value):
        return SimpleNamespace(
            score=SimpleNamespace(value=value, direction=SimpleNamespace(value="lower_is_better"),
                                  engine="gnina"),
            pose=pose, container_entry=None, raw_scores={"cnn_score": 0.9 if pose == 2 else 0.1},
        )

    native_best, cnn_best = record(1, -9.0), record(2, -7.0)
    monkeypatch.setattr(
        pipeline_module, "select_pose_cohort",
        lambda records, metric, n: [cnn_best if metric == "cnn_score" else native_best][:n],
    )
    result, _, _ = _drive_pipeline(
        monkeypatch, dock_only=True, keep_raw=tmp_path / "raw", tmp_path=tmp_path,
        ranking_active=True, ranking_primary_metric="cnn_score", records=[native_best, cnn_best],
    )
    assert result.ranking_row.representative_pose == 2
    assert result.summary_record.pose == 2
    assert result.ranking_row.raw_scores == {"cnn_score": 0.9}
