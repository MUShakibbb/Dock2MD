"""
test_analysis_engine_real.py

DD-068: real, end-to-end `AnalysisEngine` validation -- nothing mocked
at the subprocess/library boundary. One real ACPYPE parameterization +
`PreparationEngine.prepare` + `ExecutionPolicy.build_plan` +
`SimulationEngine.run_all_stages` (with `trajectory_interval_ps` set,
DD-068's own real, confirmed prerequisite fix) runs ONCE per test
session (module-scoped fixture -- the full real pipeline takes minutes,
matching this project's own "tiny system, few steps" strategy but
still too expensive to repeat per test function), producing one real,
short production trajectory every test in this file analyzes.

Real, GAFF2/ACPYPE only (not CGenFF) for this file: DD-068's own
trajectory_preparation.py/structural_analysis.py/trajectory_interactions.py
are backend-neutral (never branch on force_field_family), so exercising
one real backend end-to-end here is sufficient to validate the
analysis layer itself -- CGenFF-vs-ACPYPE parameterization differences
are already covered by DD-065/066/067's own tests.
"""

from __future__ import annotations

from pathlib import Path

import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from dock2md.acpype_backend import ACPYPEBackend
from dock2md.analysis_engine import AnalysisEngine, AnalysisResult
from dock2md.analysis_report import render_analysis_report
from dock2md.exceptions import AnalysisError
from dock2md.execution_policy import ExecutionPolicy
from dock2md.preparation_engine import PreparationEngine
from dock2md.simulation_engine import SimulationEngine
from dock2md.trajectory_interactions import TrajectoryInteractionAnalyzer
from dock2md.trajectory_preparation import prepare_trajectory

# DD-086: every test in this file depends on `real_simulated_system`,
# which runs a real full em/nvt/npt/production pipeline -- real wall
# time, excluded from the fast, every-push CI job.
pytestmark = pytest.mark.slow

FIXTURES_DIR = Path(__file__).parent.parent / "fixtures"
REPO_ROOT = Path(__file__).parent.parent.parent

# `trajectory_interval_ps` is production-only, and `ExecutionPolicy`
# always defaults it to 10.0 ps when the caller's protocol omits it
# (real, intentional design -- a production run with no trajectory at
# all is never a sensible default; see execution_policy.py's own
# `_stage_settings`). There is therefore no protocol-level way to
# reproduce "production completed but wrote no .xtc" -- `prepare_
# trajectory`'s refusal for that real (but now only externally-
# reachable, e.g. a hand-edited protocol bypassing ExecutionPolicy)
# condition is covered by a fast, pure-Python unit test instead (see
# tests/unit/test_prepare_trajectory.py), not a second expensive real
# pipeline run here.
_PROTOCOL_WITH_TRAJECTORY = {
    "temperature_k": 300.0, "pressure_bar": 1.0, "timestep_fs": 2.0,
    "constraints": "h-bonds", "tcoupl": "v-rescale", "pcoupl": "c-rescale",
    "pcoupltype": "isotropic", "production_length_ns": 0.0004,
    "nvt_length_ps": 0.1, "npt_length_ps": 0.1, "em_nsteps": 3000,
    "trajectory_interval_ps": 0.02,
}


def _real_gmx_bin() -> Path | None:
    import shutil
    resolved = shutil.which("gmx")
    return Path(resolved) if resolved else None


def _real_acpype_bin() -> Path | None:
    import shutil
    resolved = shutil.which("acpype")
    if resolved:
        return Path(resolved)
    for env in ("dock2md",):
        candidate = Path.home() / "miniconda3" / "envs" / env / "bin" / "acpype"
        if candidate.is_file():
            return candidate
    return None


def _skip_if_missing():
    if _real_gmx_bin() is None:
        pytest.skip("real gmx binary not available")
    if _real_acpype_bin() is None:
        pytest.skip("real acpype binary not available")
    if not (REPO_ROOT / "Final_receptor.pdb").exists():
        pytest.skip("real receptor PDB not available")
    if not (REPO_ROOT / "test_md_3152" / "3152_pose1_complex.pdb").exists():
        pytest.skip("real docked complex PDB not available")


def _docked_ligand_mol():
    template = next(iter(Chem.SDMolSupplier(
        str(FIXTURES_DIR / "cid3152" / "cid3152_ligand.sdf"), removeHs=False,
    )))
    complex_pdb = REPO_ROOT / "test_md_3152" / "3152_pose1_complex.pdb"
    het_lines = [line for line in open(complex_pdb) if line.startswith("HETATM")]
    raw_mol = Chem.MolFromPDBBlock("".join(het_lines), sanitize=False, removeHs=False)
    mol = AllChem.AssignBondOrdersFromTemplate(template, raw_mol)
    Chem.SanitizeMol(mol)
    return mol


def _run_pipeline(workspace: Path, protocol: dict):
    gmx_bin = _real_gmx_bin()
    acpype_bin = _real_acpype_bin()
    receptor = REPO_ROOT / "Final_receptor.pdb"

    backend = ACPYPEBackend(acpype_bin=str(acpype_bin), timeout=300.0)
    native = backend.parameterize(_docked_ligand_mol(), workspace / "param")
    ligand_topology = backend.to_gromacs_topology(native)

    prep_engine = PreparationEngine(gmx_bin=str(gmx_bin), timeout=300.0)
    prepared = prep_engine.prepare(receptor, ligand_topology, _docked_ligand_mol(), workspace / "prep")

    plan = ExecutionPolicy().build_gromacs_plan(prepared, protocol)

    sim_engine = SimulationEngine(gmx_bin=str(gmx_bin), timeout=300.0, nt_override=8)
    sim_run = sim_engine.run_all_stages(prepared, plan, workspace / "sim")

    return prepared, sim_run


@pytest.fixture(scope="module")
def real_simulated_system(tmp_path_factory):
    _skip_if_missing()
    workspace = tmp_path_factory.mktemp("dd068_analysis_engine")
    prepared, sim_run = _run_pipeline(workspace, _PROTOCOL_WITH_TRAJECTORY)
    assert sim_run.stage_status["production"] == "completed"
    return prepared, sim_run, workspace


def test_prepare_trajectory_produces_pbc_whole_complex(real_simulated_system):
    prepared, sim_run, workspace = real_simulated_system

    prepared_trajectory = prepare_trajectory(
        prepared, sim_run, workspace / "trajectory_only", timeout=300.0,
    )

    assert prepared_trajectory.structure_path.exists()
    assert prepared_trajectory.trajectory_path.exists()
    assert prepared_trajectory.ligand_residue_name == "MOL"
    assert prepared_trajectory.protein_selection == "protein"
    assert prepared_trajectory.ligand_selection == "resname MOL"
    # protein (real receptor, 542 residues, no waters/ions) + 57 real ligand atoms
    assert prepared_trajectory.n_atoms == 8212


def test_analysis_engine_runs_default_capabilities(real_simulated_system):
    prepared, sim_run, workspace = real_simulated_system

    engine = AnalysisEngine(timeout=300.0)
    result = engine.run(
        prepared, sim_run, workspace / "full_analysis",
        identifier="cid3152", chemistry_basis="reference_chemistry", ligand_source="docked",
    )

    assert isinstance(result, AnalysisResult)
    assert result.rmsd is not None and len(result.rmsd.values_nm) == 21
    assert result.rmsf is not None and len(result.rmsf.values_nm) == 530
    assert result.radius_of_gyration is not None and len(result.radius_of_gyration.values_nm) == 21
    assert result.sasa is not None and len(result.sasa.surface_values_nm2) == 21
    assert result.interactions is not None and len(result.interactions.frame_indices) == 21

    # DD-100 Slice 1: real, GROMACS-only thermodynamics + derived
    # occupancy tables, both now default-on alongside the DD-068 set.
    assert result.thermodynamics is not None
    assert "Temperature" in result.thermodynamics.terms
    assert len(result.thermodynamics.times_ps) == len(result.thermodynamics.values["Temperature"])
    # Real values must not be degenerate/constant across the trajectory.
    assert len(set(round(v, 3) for v in result.thermodynamics.values["Temperature"])) > 1
    assert result.interaction_occupancy is not None

    # DD-100 Slice 2: real PCA/covariance/DCCM, default-on, ligand-independent.
    assert result.pca is not None
    assert result.pca.n_components_reported >= 1
    assert len(result.pca.projection_nm) == 21
    assert 0.0 < result.pca.cumulated_variance[-1] <= 1.0 + 1e-9
    assert result.covariance is not None
    n_residues = len(result.covariance.residue_ids)
    assert n_residues == 530  # same real receptor as the RMSF assertion above
    assert result.dccm is not None
    # Diagonal must be exactly 1.0 (Ichiye/Karplus normalization) for real data too.
    assert result.dccm.matrix[0][0] == pytest.approx(1.0)
    assert all(-1.0 - 1e-9 <= v <= 1.0 + 1e-9 for row in result.dccm.matrix for v in row)

    # DD-100 Slice 3: real ligand COM displacement, default-on, ligand-required.
    assert result.ligand_com is not None
    assert len(result.ligand_com.displacement_nm) == 21
    assert result.ligand_com.displacement_nm[0] == pytest.approx(0.0, abs=1e-6)

    # DD-100 Slice 4: real DSSP secondary-structure classification.
    assert result.dssp is not None
    assert len(result.dssp.times_ps) == 21
    assert len(result.dssp.residue_ids) == 530
    real_codes = {code for frame_codes in result.dssp.codes for code in frame_codes}
    assert real_codes  # real, non-empty set of DSSP codes
    assert real_codes <= {"H", "E", "-", "T", "G", "B", "I", "P", "S"}

    # DSSP selection guard, exercised against the same real trajectory
    # rather than a synthetic/incomplete PreparedTrajectory.
    from dock2md.dssp_analysis import DSSPAnalyzer

    prepared_trajectory = prepare_trajectory(prepared, sim_run, workspace / "dssp_guard", timeout=300.0)
    with pytest.raises(AnalysisError, match="matched no atoms"):
        DSSPAnalyzer().run(prepared_trajectory, selection="resname NONEXISTENT")

    # DD-100 Slice 5: clustering is opt-in, not part of the default
    # capability set (result.clustering must stay None above unless
    # explicitly requested).
    assert result.clustering is None

    # Real values must not be degenerate/constant across the trajectory.
    assert len(set(round(v, 6) for v in result.rmsd.values_nm)) > 1
    assert result.rmsd.values_nm[0] == pytest.approx(0.0, abs=1e-4)

    for name in (
        "rmsd.csv", "rmsf.csv", "radius_of_gyration.csv", "sasa.csv",
        "frame_interactions.csv", "retention.csv", "thermodynamics.csv",
        "interaction_occupancy.csv", "pca_projection.csv", "pca_variance.csv",
        "covariance.csv", "dccm.csv", "ligand_com.csv", "dssp.csv", "dssp_summary.csv",
    ):
        path = workspace / "full_analysis" / name
        assert path.exists()
        assert len(path.read_text().splitlines()) > 1

    report = render_analysis_report(result)
    assert "# MD Trajectory Analysis: cid3152" in report
    assert "## Interaction Persistence (PLIP, per frame)" in report
    assert "## Thermodynamics (GROMACS `.edr`, DD-100)" in report
    assert "## PCA (Essential Dynamics, DD-100)" in report
    assert "## Dynamic Cross-Correlation Matrix (DCCM, DD-100)" in report
    assert "## Ligand Center-of-Mass Displacement (DD-100)" in report
    assert "## DSSP Secondary Structure (DD-100)" in report
    assert "## Summary" in report
    # The summary must appear before the detailed per-metric sections.
    assert report.index("## Summary") < report.index("## RMSD")


def test_analysis_engine_deferred_capability_raises(real_simulated_system):
    prepared, sim_run, workspace = real_simulated_system
    engine = AnalysisEngine(timeout=300.0)

    # DD-100 Slice 4 moved "dssp" out of the deferred set, and Slice 5
    # moved "clustering" out too (opt-in, not deferred) -- "mmpbsa" is
    # the one remaining real, still-deferred capability.
    with pytest.raises(AnalysisError, match="deferred"):
        engine.run(
            prepared, sim_run, workspace / "deferred_check",
            identifier="cid3152", chemistry_basis="reference_chemistry",
            capabilities=frozenset({"mmpbsa"}),
        )


def test_analysis_engine_selective_capabilities(real_simulated_system):
    prepared, sim_run, workspace = real_simulated_system
    engine = AnalysisEngine(timeout=300.0)

    result = engine.run(
        prepared, sim_run, workspace / "rmsd_only",
        identifier="cid3152", chemistry_basis="reference_chemistry",
        capabilities=frozenset({"rmsd"}),
    )

    assert result.rmsd is not None
    assert result.rmsf is None
    assert result.radius_of_gyration is None
    assert result.sasa is None
    assert result.interactions is None
    assert result.thermodynamics is None
    assert result.interaction_occupancy is None
    assert result.pca is None
    assert result.covariance is None
    assert result.dccm is None
    assert result.ligand_com is None
    assert result.dssp is None
    assert not (workspace / "rmsd_only" / "rmsf.csv").exists()
    assert not (workspace / "rmsd_only" / "thermodynamics.csv").exists()
    assert not (workspace / "rmsd_only" / "pca_projection.csv").exists()
    assert not (workspace / "rmsd_only" / "ligand_com.csv").exists()
    assert not (workspace / "rmsd_only" / "dssp.csv").exists()


def test_analysis_engine_clustering_capability(real_simulated_system):
    """DD-100 Slice 5: real hierarchical RMSD clustering -- opt-in, requested explicitly."""

    prepared, sim_run, workspace = real_simulated_system
    engine = AnalysisEngine(timeout=300.0)

    result = engine.run(
        prepared, sim_run, workspace / "clustering_run",
        identifier="cid3152", chemistry_basis="reference_chemistry",
        capabilities=frozenset({"clustering"}),
        clustering_rmsd_cutoff_nm=0.15,
    )

    assert result.clustering is not None
    clustering = result.clustering
    assert len(clustering.members) == 21
    assert sum(c.population for c in clustering.clusters) == 21
    # Every representative frame index must be a real, in-range frame.
    assert all(0 <= c.representative_frame_index < 21 for c in clustering.clusters)
    # Clusters are sorted largest-first.
    populations = [c.population for c in clustering.clusters]
    assert populations == sorted(populations, reverse=True)

    for name in ("cluster_assignments.csv", "cluster_summary.csv"):
        path = workspace / "clustering_run" / name
        assert path.exists()
        assert len(path.read_text().splitlines()) > 1

    representatives_dir = workspace / "clustering_run" / "cluster_representatives"
    representative_pdbs = list(representatives_dir.glob("cluster_*_representative.pdb"))
    assert len(representative_pdbs) == len(clustering.clusters)

    report = render_analysis_report(result)
    assert "## Hierarchical RMSD Clustering (DD-100)" in report


def test_interaction_persistence_reference_frame_is_self_identical(real_simulated_system):
    """The reference frame compared against itself must be perfect retention (DD-068 sanity check)."""

    prepared, sim_run, workspace = real_simulated_system
    prepared_trajectory = prepare_trajectory(
        prepared, sim_run, workspace / "trajectory_for_interactions", timeout=300.0,
    )

    result = TrajectoryInteractionAnalyzer().run(
        prepared_trajectory, workspace / "interactions_only",
        identifier="cid3152", chemistry_basis="reference_chemistry", ligand_source="docked",
        reference_frame=0,
    )

    ref_comparison = result.retention_by_frame[0]
    assert ref_comparison.jaccard_similarity == pytest.approx(1.0)
    assert ref_comparison.reference_retention_fraction == pytest.approx(1.0)
    assert ref_comparison.lost_reference_features == frozenset()
    assert ref_comparison.gained_query_features == frozenset()
