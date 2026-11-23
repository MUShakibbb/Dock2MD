"""
test_run_engine_parallel_helpers.py

Unit coverage for DD-058D's parallel-execution building blocks that
don't need a real docking engine: the --cpu auto-throttle formula
(_apply_cpu_throttle), the shared per-compound pipeline function
(_execute_candidate_pipeline) across its failure/success branches, and
the coordinator's result-application (_apply_result). Real, mocked-
dependency-only execution -- no subprocess, no RDKit, no PLIP. See
tests/integration/test_run_engine_parallel.py for the real,
end-to-end, real-Vina determinism proof this unit layer cannot provide
on its own.
"""

from __future__ import annotations

from pathlib import Path
from unittest.mock import MagicMock

import pytest

from dock2md.docking_runner import DockingBox, PreparedReceptor
from dock2md.exceptions import DockingRunnerError, LigandPreparationError
from dock2md.interaction_dataset import InteractionRecord, ProcessingSummaryRecord
from dock2md.ligand_preparer import LigandCandidate
from dock2md.models import DockingScore, ScoreDirection
from dock2md.run_engine import (
    CompoundResult,
    RunEngine,
    _apply_cpu_throttle,
    _execute_candidate_pipeline,
)
from dock2md.run_manifest import FunnelCounts
from dock2md.utils import RunConfig

_BOX = DockingBox(center=(0.0, 0.0, 0.0), size=(20.0, 20.0, 20.0))


# ---------- _apply_cpu_throttle ----------


def test_cpu_throttle_noop_for_single_worker():
    kwargs = {"exhaustiveness": 8}
    assert _apply_cpu_throttle("vina", kwargs, 1) == kwargs


def test_cpu_throttle_noop_for_autodock4_and_rdock():
    assert _apply_cpu_throttle("autodock4", {}, 4) == {}
    assert _apply_cpu_throttle("rdock", {}, 4) == {}


def test_cpu_throttle_injects_cpu_for_vina_smina_gnina(monkeypatch):
    monkeypatch.setattr("dock2md.run_engine.os.cpu_count", lambda: 8)
    for engine in ("vina", "smina", "gnina"):
        result = _apply_cpu_throttle(engine, {}, 4)
        assert result["cpu"] == 2


def test_cpu_throttle_never_overrides_explicit_cpu(monkeypatch):
    monkeypatch.setattr("dock2md.run_engine.os.cpu_count", lambda: 8)
    result = _apply_cpu_throttle("vina", {"cpu": 6}, 4)
    assert result["cpu"] == 6


def test_cpu_throttle_at_least_one(monkeypatch):
    monkeypatch.setattr("dock2md.run_engine.os.cpu_count", lambda: 2)
    result = _apply_cpu_throttle("vina", {}, 16)
    assert result["cpu"] == 1


def test_cpu_throttle_handles_cpu_count_none(monkeypatch):
    monkeypatch.setattr("dock2md.run_engine.os.cpu_count", lambda: None)
    result = _apply_cpu_throttle("vina", {}, 4)
    assert result["cpu"] == 1


def test_cpu_throttle_does_not_mutate_input():
    kwargs = {"exhaustiveness": 8}
    _apply_cpu_throttle("vina", kwargs, 4)
    assert "cpu" not in kwargs


# ---------- _execute_candidate_pipeline ----------


def _candidate(identifier="CMPD1"):
    return LigandCandidate(
        identifier=identifier, id_source="synthetic_row_index",
        original_format="smiles", smiles="CCO",
    )


def _make_common_kwargs(**overrides):
    kwargs = dict(
        candidate_index=0, candidate=_candidate(),
        receptor=PreparedReceptor(path=Path("/fake/receptor.pdbqt")),
        box=_BOX,
        ligand_preparer=MagicMock(),
        runner=MagicMock(),
        engine_adapter=MagicMock(),
        build_engine=MagicMock(),
        score_threshold=0.0,
        ranking_active=False,
        ranking_primary_metric=None,
        eligibility_expression=None,
        engine_name="vina",
        gnina_score="cnnscore",
        keep_complexes=None,
        keep_raw_docking_output=None,
        keep_prepared_inputs=None,
    )
    kwargs.update(overrides)
    return kwargs


def test_pipeline_ligand_preparation_failure_returns_failed_result(monkeypatch, tmp_path):
    ligand_preparer = MagicMock()
    ligand_preparer.prepare.side_effect = LigandPreparationError("bad SMILES")
    kwargs = _make_common_kwargs(ligand_preparer=ligand_preparer)

    result = _execute_candidate_pipeline(**kwargs)

    assert isinstance(result, CompoundResult)
    assert result.summary_record.status == "failed"
    assert result.summary_record.failure_stage == "ligand_preparation"
    assert result.interaction_records == ()
    assert result.ranking_row is None
    assert result.funnel_deltas == {}


def test_pipeline_engine_native_preparation_failure(monkeypatch):
    ligand_preparer = MagicMock()
    prepared = MagicMock()
    ligand_preparer.prepare.return_value = prepared
    runner = MagicMock()
    runner.prepare_ligand.side_effect = DockingRunnerError("meeko failed")
    kwargs = _make_common_kwargs(ligand_preparer=ligand_preparer, runner=runner)

    result = _execute_candidate_pipeline(**kwargs)

    assert result.summary_record.failure_stage == "engine_native_preparation"
    assert result.funnel_deltas == {}


def test_pipeline_docking_execution_failure(monkeypatch):
    ligand_preparer = MagicMock()
    ligand_preparer.prepare.return_value = MagicMock()
    runner = MagicMock()
    runner.prepare_ligand.return_value = Path("/fake/ligand.pdbqt")
    runner.execute.side_effect = DockingRunnerError("vina crashed")
    kwargs = _make_common_kwargs(ligand_preparer=ligand_preparer, runner=runner)

    result = _execute_candidate_pipeline(**kwargs)

    assert result.summary_record.failure_stage == "docking_execution"
    assert result.funnel_deltas == {}


def _score(value=-7.0, direction=ScoreDirection.LOWER_IS_BETTER):
    return DockingScore(
        engine="vina", name="docking_score", value=value, direction=direction, units="kcal/mol",
    )


def _fake_record(pose=1, value=-7.0, container_entry=None):
    record = MagicMock()
    record.pose = pose
    record.score = _score(value)
    record.container_entry = container_entry
    record.raw_scores = None
    return record


def test_pipeline_gated_compound_never_reaches_reconstruction(monkeypatch):
    ligand_preparer = MagicMock()
    ligand_preparer.prepare.return_value = MagicMock()
    runner = MagicMock()
    runner.prepare_ligand.return_value = Path("/fake/ligand.pdbqt")
    runner.execute.return_value = Path("/fake/out.pdbqt")
    engine_adapter = MagicMock()
    engine_adapter.scan_scores.return_value = ([_fake_record(value=-1.0)], [])
    build_engine = MagicMock()

    kwargs = _make_common_kwargs(
        ligand_preparer=ligand_preparer, runner=runner, engine_adapter=engine_adapter,
        build_engine=build_engine, score_threshold=-100.0,  # unreachable -> gated
    )

    result = _execute_candidate_pipeline(**kwargs)

    assert result.summary_record.status == "gated"
    assert result.summary_record.failure_stage == "score_threshold"
    assert result.funnel_deltas == {"rejected_compound_count": 1}
    build_engine.reconstruct.assert_not_called()


def test_pipeline_reconstruction_failure_still_sets_selected_and_failure_deltas(monkeypatch, tmp_path):
    ligand_preparer = MagicMock()
    prepared = MagicMock()
    ref_sdf = tmp_path / "ref.sdf"
    ref_sdf.write_text("")
    prepared.write_sdf.return_value = ref_sdf
    ligand_preparer.prepare.return_value = prepared
    runner = MagicMock()
    runner.prepare_ligand.return_value = Path("/fake/ligand.pdbqt")
    runner.execute.return_value = tmp_path / "out.pdbqt"
    engine_adapter = MagicMock()
    engine_adapter.scan_scores.return_value = ([_fake_record(value=-7.0)], [])
    build_engine = MagicMock()
    build_engine.reconstruct.side_effect = RuntimeError("reconstruction blew up")

    kwargs = _make_common_kwargs(
        ligand_preparer=ligand_preparer, runner=runner, engine_adapter=engine_adapter,
        build_engine=build_engine, score_threshold=0.0,
    )

    result = _execute_candidate_pipeline(**kwargs)

    assert result.summary_record.failure_stage == "reconstruction"
    #
    # Real pre-DD-058D invariant, preserved: selected_compound_count
    # increments as soon as the score gate passes, REGARDLESS of
    # whether reconstruction later succeeds -- never conflated with
    # reconstruction_success_count.
    #
    assert result.funnel_deltas == {
        "selected_compound_count": 1, "reconstruction_failure_count": 1,
    }


def test_apply_result_writes_and_increments_funnel_deltas():
    config = RunConfig(
        receptor=Path("unused.pdb"), ligands="unused",
        csv_output=Path("unused.csv"), score_threshold=0.0, box_center=(0.0, 0.0, 0.0),
    )
    engine = RunEngine.__new__(RunEngine)  # bypass __init__'s real construction
    engine._funnel = FunnelCounts(
        discovered_compound_count=0, selected_compound_count=0,
        reconstruction_success_count=0, reconstruction_failure_count=0,
    )
    engine._ranking_rows = []

    writer = MagicMock()
    record = InteractionRecord(
        identifier="CMPD1", pose=1, docking_engine="vina", score_name="docking_score",
        score_value=-7.0, score_direction="lower_is_better", score_units="kcal/mol",
        protein_chain="A", protein_resname="ASP", protein_resnum=123,
        ligand_chain="L", ligand_resname="LIG", ligand_resnum=1,
        interaction_type="hbond", protein_atom_ids="1", ligand_atom_ids="2",
        distance=3.0, angle=None, chemistry_basis="reference_chemistry",
    )
    summary = ProcessingSummaryRecord(
        identifier="CMPD1", pose=1, cid=None, ligand_source="explicit_ligand",
        status="ok", interaction_count=1, chemistry_basis="reference_chemistry",
    )
    result = CompoundResult(
        candidate_index=0, identifier="CMPD1", summary_record=summary,
        interaction_records=(record,), ranking_row=None,
        funnel_deltas={"selected_compound_count": 1, "reconstruction_success_count": 1},
    )

    engine._apply_result(writer, result)

    writer.write_records.assert_called_once_with([record])
    writer.write_summary.assert_called_once_with(summary)
    assert engine._funnel.selected_compound_count == 1
    assert engine._funnel.reconstruction_success_count == 1
    assert engine._funnel.reconstruction_failure_count == 0


def test_apply_result_skips_write_records_when_no_interactions():
    engine = RunEngine.__new__(RunEngine)
    engine._funnel = FunnelCounts()
    engine._ranking_rows = []
    writer = MagicMock()
    summary = ProcessingSummaryRecord(
        identifier="CMPD1", pose=None, cid=None, ligand_source="none",
        status="failed", interaction_count=0, chemistry_basis="reference_chemistry",
        failure_stage="ligand_preparation",
    )
    result = CompoundResult(
        candidate_index=0, identifier="CMPD1", summary_record=summary,
        interaction_records=(), ranking_row=None, funnel_deltas={},
    )

    engine._apply_result(writer, result)

    writer.write_records.assert_not_called()
    writer.write_summary.assert_called_once_with(summary)
