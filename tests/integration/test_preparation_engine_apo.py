"""
test_preparation_engine_apo.py

DD-070: real, end-to-end protein-only (apo) MD validation -- no ligand
anywhere in this file. Nothing mocked at the subprocess boundary: real
`gmx pdb2gmx`/`editconf`/`solvate`/`genion`/`grompp`/`mdrun`, real
receptor. Manually verified by hand (a Python script exercising the
exact same real call chain) before `PreparationEngine.prepare_apo` was
written -- see `docs/DESIGN_DECISIONS.md` DD-070.

Uses `examples/protein-only-apo/receptor.pdb` -- the same real, public-
domain, already-verified 3HTB receptor the shipped apo example uses
(tracked in the repo, so this test needs no untracked project-local
fixture the way `real_receptor_pdb` does).
"""

from __future__ import annotations

from pathlib import Path

import pytest

from dock2md.analysis_engine import DEFAULT_APO_CAPABILITIES, AnalysisEngine
from dock2md.exceptions import AnalysisError
from dock2md.execution_policy import ExecutionPolicy
from dock2md.preparation_engine import PreparationEngine, PreparedSystem
from dock2md.simulation_engine import SimulationEngine

# DD-086: both tests here run a real full apo em/nvt/npt/production
# pipeline -- real wall time, excluded from the fast, every-push CI job.
pytestmark = pytest.mark.slow

REPO_ROOT = Path(__file__).parent.parent.parent
APO_RECEPTOR_PDB = REPO_ROOT / "examples" / "protein-only-apo" / "receptor.pdb"

_PROTOCOL = {
    "temperature_k": 300.0, "pressure_bar": 1.0, "timestep_fs": 2.0,
    "constraints": "h-bonds", "tcoupl": "v-rescale", "pcoupl": "c-rescale",
    "pcoupltype": "isotropic", "em_nsteps": 5000, "nvt_length_ps": 2.0,
    "npt_length_ps": 2.0, "production_length_ns": 0.002, "trajectory_interval_ps": 0.2,
}


def _skip_if_missing(real_gmx_bin):
    if real_gmx_bin is None:
        pytest.skip("real gmx binary not available")
    if not APO_RECEPTOR_PDB.exists():
        pytest.skip(f"shipped apo example receptor not found at {APO_RECEPTOR_PDB}")


def test_prepare_apo_end_to_end(tmp_path, real_gmx_bin):
    _skip_if_missing(real_gmx_bin)

    engine = PreparationEngine(gmx_bin=str(real_gmx_bin), timeout=300.0)
    prepared = engine.prepare_apo(APO_RECEPTOR_PDB, "GAFF2", tmp_path / "prep")

    assert isinstance(prepared, PreparedSystem)
    assert prepared.has_ligand is False
    assert prepared.provenance.ligand_topology is None
    assert prepared.topology_path.exists()
    assert prepared.coordinate_path.exists()
    assert prepared.force_field_family == "GAFF2"
    assert prepared.water_model == "tip3p"

    # Real, known net charge of this receptor (confirmed via direct
    # pdb2gmx inspection during manual verification): +6 e.
    assert prepared.declared_net_charge == 6.0
    assert prepared.actual_net_charge == 0.0
    assert prepared.provenance.ions_added["CL"] == 6
    assert prepared.provenance.ions_added["NA"] == 0


def test_apo_full_pipeline_analysis_excludes_ligand_capabilities(tmp_path, real_gmx_bin):
    """
    The full real chain: PreparationEngine.prepare_apo -> ExecutionPolicy
    -> SimulationEngine (em/nvt/npt/production) -> AnalysisEngine with
    DEFAULT_APO_CAPABILITIES. Confirms RMSD/RMSF/radius-of-gyration all
    populate for real, and that SASA/interaction_persistence are refused
    (real AnalysisError, not a mock) when explicitly requested against
    this real apo trajectory.
    """

    _skip_if_missing(real_gmx_bin)

    engine = PreparationEngine(gmx_bin=str(real_gmx_bin), timeout=300.0)
    prepared = engine.prepare_apo(APO_RECEPTOR_PDB, "GAFF2", tmp_path / "prep")
    plan = ExecutionPolicy().build_gromacs_plan(prepared, _PROTOCOL)

    sim_engine = SimulationEngine(gmx_bin=str(real_gmx_bin), timeout=300.0, nt_override=8)
    sim_run = sim_engine.run_all_stages(prepared, plan, tmp_path / "sim", compound_id="3HTB_apo_test")
    assert sim_run.stage_status == {
        "em": "completed", "nvt": "completed", "npt": "completed", "production": "completed",
    }

    analysis_engine = AnalysisEngine(gmx_bin=str(real_gmx_bin), timeout=300.0)
    result = analysis_engine.run(
        prepared, sim_run, tmp_path / "analysis",
        identifier="3HTB_apo_test", capabilities=DEFAULT_APO_CAPABILITIES,
    )

    assert result.prepared_trajectory.ligand_residue_name is None
    assert result.rmsd is not None and len(result.rmsd.values_nm) > 0
    assert result.rmsf is not None and len(result.rmsf.values_nm) > 0
    assert result.radius_of_gyration is not None
    assert result.radius_of_gyration.selection == "protein"
    assert result.sasa is None
    assert result.interactions is None

    from dock2md.analysis_report import render_analysis_report
    report = render_analysis_report(result)
    assert "Ligand residue" not in report
    assert "protein-only (apo)" in report

    with pytest.raises(AnalysisError, match="require a ligand"):
        analysis_engine.run(
            prepared, sim_run, tmp_path / "analysis_sasa",
            identifier="3HTB_apo_test", capabilities=frozenset({"sasa"}),
        )
