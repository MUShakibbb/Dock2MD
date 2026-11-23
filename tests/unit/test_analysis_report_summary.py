"""
test_analysis_report_summary.py

DD-100 closing work: pure-Python correctness checks for the
observational "## Summary" section (`_render_observational_summary`,
`_stability_note`) -- confirms it's modular (omits lines for
capabilities not run) and that the stability heuristic's wording
matches its own disclosed, explicit cutoff.
"""

from __future__ import annotations

from dock2md.analysis_engine import AnalysisResult
from dock2md.analysis_report import _render_observational_summary, _stability_note
from dock2md.trajectory_preparation import PreparedTrajectory


def _fake_trajectory(ligand_residue_name=None):
    return PreparedTrajectory(
        structure_path="whole.gro", trajectory_path="whole.xtc",
        ligand_residue_name=ligand_residue_name, protein_selection="protein",
        ligand_selection="resname MOL" if ligand_residue_name else None, n_atoms=100,
    )


def test_stability_note_detects_a_settled_second_half():
    values = (1.0, 0.9, 0.8, 0.5, 0.51, 0.49, 0.50, 0.50)
    note = _stability_note("Protein RMSD", values, "nm")
    assert "stabilized" in note
    assert "did not show" not in note


def test_stability_note_detects_no_plateau():
    values = (0.1, 0.9, 0.2, 0.8, 0.1, 0.9, 0.2, 0.8)
    note = _stability_note("Protein RMSD", values, "nm")
    assert "did not show a clear plateau" in note


def test_summary_omits_lines_for_capabilities_not_run():
    """An apo, RMSD-only result must not mention thermodynamics, clustering, ligand COM, or interactions."""

    result = AnalysisResult(
        identifier="apo1", prepared_trajectory=_fake_trajectory(),
    )
    summary = _render_observational_summary(result)
    assert summary == []


def test_summary_includes_only_what_was_computed():
    from dock2md.structural_analysis import RMSDSeries

    rmsd = RMSDSeries(
        selection="protein and backbone", reference_frame=0,
        times_ps=(0.0, 2.0, 4.0), values_nm=(0.0, 0.05, 0.06),
    )
    result = AnalysisResult(identifier="apo1", prepared_trajectory=_fake_trajectory(), rmsd=rmsd)
    summary = _render_observational_summary(result)
    assert len(summary) == 1
    assert "Protein RMSD" in summary[0]


def test_radius_of_gyration_summary_line_names_its_selection():
    """The default selection is the ligand when there is one, else the protein (DD-070);
    the summary line must say which, not read as the whole system's."""
    from dock2md.structural_analysis import RadiusOfGyrationSeries

    for selection in ("resname MOL", "protein"):
        rg = RadiusOfGyrationSeries(
            selection=selection, times_ps=(0.0, 2.0, 4.0), values_nm=(0.2, 0.2, 0.2),
        )
        result = AnalysisResult(
            identifier="x", prepared_trajectory=_fake_trajectory("MOL"), radius_of_gyration=rg,
        )
        (line,) = _render_observational_summary(result)
        assert f"Radius of gyration of `{selection}`" in line
