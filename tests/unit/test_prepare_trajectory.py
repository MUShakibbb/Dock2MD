"""
test_prepare_trajectory.py

DD-068: pure-Python validation of `trajectory_preparation.prepare_trajectory`'s
early refusal paths -- no GROMACS/ACPYPE run needed, since these checks
happen entirely before any subprocess is invoked. The real, full
subprocess pipeline (`gmx make_ndx`/`trjconv`) is separately verified
against a real trajectory in `tests/integration/test_analysis_engine_real.py`.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from dock2md.exceptions import AnalysisError
from dock2md.simulation_engine import AuthoritativeState, SimulationRun
from dock2md.trajectory_preparation import prepare_trajectory


def _dummy_prepared_system():
    from types import SimpleNamespace
    return SimpleNamespace(
        provenance=SimpleNamespace(ligand_topology=SimpleNamespace(itp_path=Path("unused.itp"))),
    )


def test_prepare_trajectory_refuses_incomplete_production_stage(tmp_path):
    sim_run = SimulationRun(
        authoritative_state=AuthoritativeState(coordinate_path=tmp_path / "npt.gro"),
        stage_status={"em": "completed", "nvt": "completed", "npt": "completed"},
    )

    with pytest.raises(AnalysisError, match="'production' stage did not complete"):
        prepare_trajectory(_dummy_prepared_system(), sim_run, tmp_path / "out")


def test_prepare_trajectory_refuses_failed_production_stage(tmp_path):
    sim_run = SimulationRun(
        authoritative_state=AuthoritativeState(coordinate_path=tmp_path / "npt.gro"),
        stage_status={"em": "completed", "nvt": "completed", "npt": "completed", "production": "failed"},
    )

    with pytest.raises(AnalysisError, match="'production' stage did not complete"):
        prepare_trajectory(_dummy_prepared_system(), sim_run, tmp_path / "out")


def test_prepare_trajectory_refuses_missing_authoritative_state(tmp_path):
    sim_run = SimulationRun(
        authoritative_state=None,
        stage_status={"production": "completed"},
    )

    with pytest.raises(AnalysisError, match="no authoritative_state"):
        prepare_trajectory(_dummy_prepared_system(), sim_run, tmp_path / "out")


def test_prepare_trajectory_refuses_missing_xtc(tmp_path):
    """
    A real, reachable condition -- e.g. a hand-built `ExecutionPlan`
    that bypassed `ExecutionPolicy`'s own real default (which always
    configures `trajectory_interval_ps` for production, see
    `execution_policy.py`), or a production `.tpr` present without its
    `.xtc` for any other reason -- must be reported clearly, not
    silently treated as an empty trajectory.
    """

    sim_dir = tmp_path / "sim"
    sim_dir.mkdir()
    (sim_dir / "production.gro").write_text("placeholder\n")
    (sim_dir / "production.tpr").write_bytes(b"placeholder")
    # deliberately no production.xtc

    sim_run = SimulationRun(
        authoritative_state=AuthoritativeState(coordinate_path=sim_dir / "production.gro"),
        stage_status={"em": "completed", "nvt": "completed", "npt": "completed", "production": "completed"},
    )

    with pytest.raises(AnalysisError, match="No production trajectory found") as err:
        prepare_trajectory(_dummy_prepared_system(), sim_run, tmp_path / "out")
    # F-G2: a removed file was reported as a missing setting. Both causes are named.
    assert "recorded as completed" in str(err.value)
    assert "removed or moved" in str(err.value)
    assert "trajectory_interval_ps" in str(err.value)


def test_prepare_trajectory_refuses_missing_tpr(tmp_path):
    sim_dir = tmp_path / "sim"
    sim_dir.mkdir()
    (sim_dir / "production.gro").write_text("placeholder\n")
    (sim_dir / "production.xtc").write_bytes(b"placeholder")
    # deliberately no production.tpr

    sim_run = SimulationRun(
        authoritative_state=AuthoritativeState(coordinate_path=sim_dir / "production.gro"),
        stage_status={"em": "completed", "nvt": "completed", "npt": "completed", "production": "completed"},
    )

    with pytest.raises(AnalysisError, match="No production '.tpr' found"):
        prepare_trajectory(_dummy_prepared_system(), sim_run, tmp_path / "out")
