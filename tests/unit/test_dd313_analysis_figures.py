"""
DD-313: `md run` draws a figure for each analysis CSV it wrote.

Synthetic CSVs in exactly the columns the writers in `structural_analysis.py`
and `trajectory_interactions.py` produce (one real VAL-010 run was also drawn
by hand; see the DD). No GROMACS, OpenMM or MDAnalysis is involved.
"""

from __future__ import annotations

import csv
from pathlib import Path

import pytest

pytest.importorskip("matplotlib")

from dock2md.analysis_figures import FIGURES_DIRNAME, write_analysis_figures  # noqa: E402
from dock2md.analysis_report import render_analysis_report  # noqa: E402


def _csv(path: Path, header, rows) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(header)
        writer.writerows(rows)


def _full_analysis_dir(root: Path) -> Path:
    d = root / "analysis"
    d.mkdir()
    times = [0.0, 10.0, 20.0, 30.0]
    _csv(d / "rmsd.csv", ["time_ps", "rmsd_nm"], [(t, 0.01 * i) for i, t in enumerate(times)])
    _csv(d / "ligand_rmsd.csv", ["time_ps", "rmsd_nm"], [(t, 0.02 * i) for i, t in enumerate(times)])
    _csv(d / "radius_of_gyration.csv", ["time_ps", "radius_of_gyration_nm"], [(t, 1.5) for t in times])
    _csv(d / "sasa.csv", ["time_ps", "complex_sasa_nm2", "ligand_sasa_nm2"], [(t, 200.0, 0.5) for t in times])
    _csv(d / "rmsf.csv", ["residue_id", "rmsf_nm"], [(i, 0.05) for i in range(1, 6)])
    _csv(d / "pca_projection.csv", ["time_ps", "PC1_nm", "PC2_nm", "PC3_nm"],
         [(t, 0.1 * i, -0.1 * i, 0.0) for i, t in enumerate(times)])
    _csv(d / "pca_variance.csv", ["component", "variance_nm2", "cumulated_variance"],
         [(1, 0.4, 0.4), (2, 0.2, 0.6), (3, 0.1, 0.7)])
    _csv(d / "dssp.csv", ["time_ps", "1", "2", "3", "4"],
         [(t, "H", "H", "E", "-") for t in times])
    _csv(d / "interaction_occupancy.csv", ["residue", "interaction_type", "frame_count", "occupancy_fraction"],
         [("A:PHE295", "hydrogen_bond", 4, 1.0), ("A:TRP86", "hydrophobic", 2, 0.5)])
    return d


def test_every_recognised_csv_gets_a_png(tmp_path):
    d = _full_analysis_dir(tmp_path)
    written, failed = write_analysis_figures(d)
    assert failed == {}
    assert set(written) == {"rmsd", "ligand_rmsd", "radius_of_gyration", "sasa", "rmsf", "pca", "dssp", "interactions"}
    for stem, path in written.items():
        assert path == d / FIGURES_DIRNAME / f"{stem}.png"
        assert path.read_bytes()[:8] == b"\x89PNG\r\n\x1a\n", stem


def test_an_absent_csv_is_not_drawn_and_not_a_failure(tmp_path):
    d = tmp_path / "analysis"
    d.mkdir()
    _csv(d / "rmsd.csv", ["time_ps", "rmsd_nm"], [(0.0, 0.0), (10.0, 0.1)])
    written, failed = write_analysis_figures(d)
    assert set(written) == {"rmsd"} and failed == {}


def test_no_csv_means_no_figures_directory(tmp_path):
    d = tmp_path / "analysis"
    d.mkdir()
    assert write_analysis_figures(d) == ({}, {})
    assert not (d / FIGURES_DIRNAME).exists()


def test_a_csv_with_the_wrong_columns_is_reported_and_leaves_no_figure(tmp_path):
    d = tmp_path / "analysis"
    d.mkdir()
    _csv(d / "rmsd.csv", ["frame", "value"], [(0, 0.1)])
    _csv(d / "rmsf.csv", ["residue_id", "rmsf_nm"], [(1, 0.05), (2, 0.06)])
    written, failed = write_analysis_figures(d)
    assert set(written) == {"rmsf"}  # one bad file does not stop the others
    assert "rmsd" in failed and "expected ['time_ps', 'rmsd_nm']" in failed["rmsd"]
    assert not (d / FIGURES_DIRNAME / "rmsd.png").exists()


def test_a_header_only_csv_is_a_failure_not_an_empty_figure(tmp_path):
    d = tmp_path / "analysis"
    d.mkdir()
    _csv(d / "sasa.csv", ["time_ps", "complex_sasa_nm2", "ligand_sasa_nm2"], [])
    written, failed = write_analysis_figures(d)
    assert written == {} and "no rows" in failed["sasa"]


def test_an_unreadable_variance_file_only_costs_the_axis_percentages(tmp_path):
    d = _full_analysis_dir(tmp_path)
    (d / "pca_variance.csv").write_text("component,oops\n1,2\n", encoding="utf-8")
    written, failed = write_analysis_figures(d)
    assert "pca" in written and "pca" not in failed


def test_the_report_lists_figures_only_when_given_any(tmp_path):
    from dock2md.analysis_engine import AnalysisResult
    from dock2md.trajectory_preparation import PreparedTrajectory

    result = AnalysisResult(
        identifier="x",
        prepared_trajectory=PreparedTrajectory(
            structure_path=tmp_path / "s.gro", trajectory_path=tmp_path / "t.xtc",
            ligand_residue_name=None, protein_selection="protein", ligand_selection=None, n_atoms=10,
        ),
    )
    assert "## Figures" not in render_analysis_report(result)
    assert "## Figures" not in render_analysis_report(result, figures=[])
    report = render_analysis_report(result, figures=["figures/rmsd.png", "figures/pca.png"])
    assert "## Figures\n\n- [figures/rmsd.png](figures/rmsd.png)\n- [figures/pca.png](figures/pca.png)\n" in report
