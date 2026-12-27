"""
test_analysis_report.py

DD-068: pure-Python validation of `analysis_report.render_analysis_report`
-- constructed `AnalysisResult`/analyzer dataclasses in memory, no
GROMACS/MDAnalysis/PLIP needed (the real analyzers producing these
structures are separately verified against real trajectories in
`tests/integration/test_analysis_engine_real.py`). This file only
checks the rendering layer restates the structured numbers correctly.
"""

from __future__ import annotations

from dock2md.analysis_engine import AnalysisResult
from dock2md.analysis_report import render_analysis_report
from dock2md.fingerprint import FeaturePolicy, InteractionFingerprint
from dock2md.retention import compute_retention
from dock2md.structural_analysis import RadiusOfGyrationSeries, RMSDSeries, RMSFProfile, SASASeries
from dock2md.trajectory_interactions import TrajectoryInteractionResult
from dock2md.trajectory_preparation import PreparedTrajectory


def _prepared_trajectory(tmp_path):
    return PreparedTrajectory(
        structure_path=tmp_path / "whole.gro", trajectory_path=tmp_path / "whole.xtc",
        ligand_residue_name="MOL", protein_selection="protein", ligand_selection="resname MOL",
        n_atoms=8212,
    )


def test_render_analysis_report_includes_all_requested_sections(tmp_path):
    rmsd = RMSDSeries(
        selection="protein and backbone", reference_frame=0,
        times_ps=(0.0, 1.0, 2.0), values_nm=(0.0, 0.05, 0.06),
    )
    rmsf = RMSFProfile(
        selection="protein and name CA", alignment_reference_frame=0,
        residue_ids=(1, 2, 3), values_nm=(0.01, 0.05, 0.02),
    )
    rg = RadiusOfGyrationSeries(
        selection="resname MOL", times_ps=(0.0, 1.0, 2.0), values_nm=(0.55, 0.56, 0.57),
    )
    sasa = SASASeries(
        surface_selection="group 0 (complex)", output_selection="group 13 (MOL)",
        times_ps=(0.0, 1.0, 2.0), surface_values_nm2=(195.0, 198.0, 200.0),
        output_values_nm2=(0.6, 0.8, 1.0),
    )

    policy = FeaturePolicy.default()
    ref_fp = InteractionFingerprint(
        identifier="cid3152", pose=0, score_value=None,
        features=frozenset({"A:PHE295:hydrogen_bond", "A:TRP86:hydrophobic"}),
        chemistry_basis="reference_chemistry", ligand_source="docked",
        feature_policy_id=policy.policy_id, feature_policy=policy.policy_string,
    )
    query_fp = InteractionFingerprint(
        identifier="cid3152", pose=1, score_value=None,
        features=frozenset({"A:PHE295:hydrogen_bond"}),
        chemistry_basis="reference_chemistry", ligand_source="docked",
        feature_policy_id=policy.policy_id, feature_policy=policy.policy_string,
    )
    interactions = TrajectoryInteractionResult(
        identifier="cid3152", reference_frame=0, frame_indices=(0, 1), times_ps=(0.0, 1.0),
        fingerprints={0: ref_fp, 1: query_fp},
        retention_by_frame={
            0: compute_retention(ref_fp, ref_fp),
            1: compute_retention(query_fp, ref_fp),
        },
    )

    result = AnalysisResult(
        identifier="cid3152", prepared_trajectory=_prepared_trajectory(tmp_path),
        rmsd=rmsd, rmsf=rmsf, radius_of_gyration=rg, sasa=sasa, interactions=interactions,
    )

    report = render_analysis_report(result)

    assert "# MD Trajectory Analysis: cid3152" in report
    assert "## RMSD" in report
    assert "## RMSF" in report
    assert "## Radius of Gyration" in report
    assert "## Solvent-Accessible Surface Area" in report
    assert "## Interaction Persistence (PLIP, per frame)" in report
    assert "residue 2 (0.050 nm)" in report  # most-mobile residue restated correctly
    assert "0.500" in report  # 1/2 reference-retention fraction, final frame


def test_render_analysis_report_omits_unrequested_sections(tmp_path):
    result = AnalysisResult(identifier="cid3152", prepared_trajectory=_prepared_trajectory(tmp_path))
    report = render_analysis_report(result)

    assert "# MD Trajectory Analysis: cid3152" in report
    assert "## RMSD" not in report
    assert "## RMSF" not in report
    assert "## Radius of Gyration" not in report
    assert "## Solvent-Accessible Surface Area" not in report
    assert "## Interaction Persistence" not in report
    assert "## Structured Water Site" not in report


def test_render_analysis_report_includes_water_site_section_separating_occupancy_and_retention(tmp_path):
    from dock2md.water_analysis import WaterSiteSeries

    series = WaterSiteSeries(
        times_ps=[0.0, 1.0, 2.0, 3.0],
        site_occupied=[True, True, True, False],
        occupant_resid=[900, 901, 901, None],
        occupant_distance_nm=[0.18, 0.22, 0.25, 0.60],
        reference_present=[True, False, False, False],
        reference_distance_nm=[0.18, 1.10, 1.50, 2.00],
        anchor_atom_count=6,
        cutoff_nm=0.35,
    )
    result = AnalysisResult(
        identifier="cid3152",
        prepared_trajectory=_prepared_trajectory(tmp_path),
        water_site=series,
    )
    report = render_analysis_report(result)

    assert "## Summary" in report
    assert "## Structured Water Site (DD-224)" in report
    assert "75.0%" in report  # site occupancy: 3/4 frames
    assert "25.0%" in report  # reference retention: 1/4 frames (kept separate from site occupancy)
    assert "6 anchor atom(s)" in report
    assert "0.350 nm" in report
    assert "2 distinct occupant(s)" in report
    assert "1 exchange event(s)" in report
    assert "3/4 frames" in report
    assert "1/4 frames" in report
