"""
test_dd173_package_wide_dependency_tracking.py

DD-173: extends DD-172's "installed != used" fix from MD-only coverage
to every Dock2MD feature that can invoke a citable external dependency.
Covers the specific gaps DD-172 itself documented as open (the five
MDAnalysis-consuming analysis modules that construct their own
`mda.Universe` instead of going through `structural_analysis.
_load_universe`, and the second, separate RDKit invocation boundary
`ligand_chemistry_restoration.py`/`engine.py` use for complex
generation -- distinct from `ligand_preparer.py`'s RDKit use, which
DD-172 already covered), plus the CLI-summary/YAML-report generalization
(`dependency_tracking.format_used_dependencies_summary`, the CLI()
dispatcher's generic print, `InteractionsEngine`/`ScreenEngine` writing
CITATION.txt/PROVENANCE.md for their own `--config`/`--run-manifest`
paths).
"""

from __future__ import annotations

from pathlib import Path

import pytest

from dock2md.dependency_tracking import (
    format_used_dependencies_summary,
    get_used_dependencies,
    reset_dependency_tracking,
)

FIXTURES_DIR = Path(__file__).resolve().parent.parent / "fixtures"


@pytest.fixture(autouse=True)
def _clean_dependency_tracking():
    reset_dependency_tracking()
    yield
    reset_dependency_tracking()


# ==========================================================
# format_used_dependencies_summary -- the standalone CLI-only helper
# ==========================================================


def test_summary_is_none_when_nothing_was_used():
    # No feature invoked anything real this "run" -- the summary must
    # be silent, never an empty "Dependencies used: " line.
    assert format_used_dependencies_summary() is None


def test_summary_lists_only_what_was_recorded():
    from dock2md.dependency_tracking import record_use

    record_use("rdkit", detail="complex generation")
    summary = format_used_dependencies_summary()
    assert summary is not None
    assert "RDKit" in summary
    assert "PLIP" not in summary
    assert "Meeko" not in summary


def test_summary_marks_a_failed_but_used_dependency():
    from dock2md.dependency_tracking import record_use

    record_use("plip", status="failed", detail="complex interaction analysis")
    summary = format_used_dependencies_summary()
    assert "PLIP" in summary
    assert "[FAILED]" in summary


# ==========================================================
# The second, separate RDKit boundary: complex-generation bond-order
# restoration (`build`/`prepare-complex`/`batch`/`validate-docking`) --
# distinct from ligand_preparer.py's RDKit use, which DD-172 already
# instrumented. This is a real gap DD-172 missed.
# ==========================================================


def test_restore_ligand_chemistry_from_complex_records_rdkit():
    from dock2md.ligand_chemistry_restoration import restore_ligand_chemistry_from_complex

    complex_path = FIXTURES_DIR / "cid3152" / "expected_complex.pdb"
    reference_ligand_path = FIXTURES_DIR / "cid3152" / "cid3152_ligand.sdf"
    assert complex_path.exists() and reference_ligand_path.exists()

    assert "rdkit" not in get_used_dependencies()
    restore_ligand_chemistry_from_complex(complex_path, reference_ligand_path, "LIG")
    assert "rdkit" in get_used_dependencies()


# ==========================================================
# The five MDAnalysis-consuming analysis modules DD-172 left as an
# explicit open gap. Each constructs its own `mda.Universe` rather than
# going through `structural_analysis._load_universe` -- the real
# per-module fix is to record use at THAT construction point, before
# the (here, deliberately nonexistent-file) Universe build fails. A
# real trajectory is not needed to prove the recording boundary is
# reached: the same "real execution, fails naturally afterward for an
# unrelated reason" pattern tests/unit/test_clustering_analysis.py
# already uses for capability-registry coverage.
# ==========================================================


def _fake_prepared_trajectory(tmp_path):
    from dock2md.trajectory_preparation import PreparedTrajectory

    return PreparedTrajectory(
        structure_path=tmp_path / "nonexistent.gro",
        trajectory_path=tmp_path / "nonexistent.xtc",
        ligand_residue_name="LIG",
        protein_selection="protein",
        ligand_selection="resname LIG",
        n_atoms=100,
    )


def test_dynamics_analysis_records_mdanalysis_before_failing(tmp_path):
    from dock2md.dynamics_analysis import _aligned_universe

    trajectory = _fake_prepared_trajectory(tmp_path)
    with pytest.raises(Exception):
        _aligned_universe(trajectory, selection="protein", alignment_reference_frame=0)
    assert "mdanalysis" in get_used_dependencies()


def test_clustering_analysis_records_mdanalysis_before_failing(tmp_path):
    from dock2md.clustering_analysis import ClusteringAnalyzer

    trajectory = _fake_prepared_trajectory(tmp_path)
    with pytest.raises(Exception):
        ClusteringAnalyzer().run(trajectory)
    assert "mdanalysis" in get_used_dependencies()


def test_trajectory_interactions_records_mdanalysis_before_failing(tmp_path):
    from dock2md.trajectory_interactions import TrajectoryInteractionAnalyzer

    trajectory = _fake_prepared_trajectory(tmp_path)
    with pytest.raises(Exception):
        TrajectoryInteractionAnalyzer().run(
            trajectory, tmp_path / "workspace", identifier="x", chemistry_basis="template",
        )
    assert "mdanalysis" in get_used_dependencies()


def test_ligand_dynamics_records_mdanalysis_before_failing(tmp_path):
    from dock2md.ligand_dynamics import LigandCOMAnalyzer

    trajectory = _fake_prepared_trajectory(tmp_path)
    with pytest.raises(Exception):
        LigandCOMAnalyzer().run(trajectory)
    assert "mdanalysis" in get_used_dependencies()


def test_dssp_analysis_records_mdanalysis_before_failing(tmp_path):
    from dock2md.dssp_analysis import DSSPAnalyzer

    trajectory = _fake_prepared_trajectory(tmp_path)
    with pytest.raises(Exception):
        DSSPAnalyzer().run(trajectory)
    assert "mdanalysis" in get_used_dependencies()


def test_water_site_analysis_records_mdanalysis_before_failing(tmp_path):
    from dock2md.water_analysis import WaterSiteAnalyzer

    with pytest.raises(Exception):
        WaterSiteAnalyzer().run(
            tmp_path / "nonexistent.gro",
            tmp_path / "nonexistent.xtc",
            reference_water_selection="resname SOL and resid 900",
        )
    assert "mdanalysis" in get_used_dependencies()


# ==========================================================
# CLI dispatcher: every command lacking its own citation-report infra
# gets the generic summary print; 'run'/'md'/'dock'/'interactions'/
# 'screen' are excluded because they print their own (tied to a real
# CITATION.txt) and must never double-print.
# ==========================================================


def test_cli_excludes_commands_with_their_own_summary():
    import inspect

    from dock2md.cli import CLI

    # Structural guard, not a behavior test: if a future edit removes
    # one of these from the exclusion set, this test's failure is the
    # signal to check whether that command still owns its own print --
    # every one of them writes a real CITATION.txt and logs its own
    # "Dependencies used" line; the generic dispatcher print must never
    # duplicate that.
    source = inspect.getsource(CLI.run)
    for command in ("run", "md", "dock", "interactions", "screen"):
        assert f'"{command}"' in source


# ==========================================================
# YAML-driven, non-MD workflow: `interactions --config` writes the
# same CITATION.txt/PROVENANCE.md siblings `run`/`md run` already do,
# from real PLIP execution (never mocked) -- reusing DD-098's real
# CID-3152 fixtures the way tests/integration's own orchestration
# tests already do.
# ==========================================================


def test_interactions_engine_writes_citation_report_for_real_run(
    cid3152_receptor, cid3152_docking, cid3152_ligand, tmp_path,
):
    from dock2md.interactions_engine import InteractionsEngine
    from dock2md.utils import InteractionsConfig

    run_manifest_path = tmp_path / "run_manifest.json"
    InteractionsEngine(InteractionsConfig(
        receptor=cid3152_receptor,
        docking=cid3152_docking,
        ligand=cid3152_ligand,
        csv_output=tmp_path / "interactions.csv",
        poses="1",
        run_manifest=run_manifest_path,
    )).run()

    citation_path = tmp_path / "CITATION.txt"
    provenance_path = tmp_path / "PROVENANCE.md"
    assert citation_path.exists()
    assert provenance_path.exists()
    citation_text = citation_path.read_text()
    # Real PLIP analysis ran (interactions engine's whole job) --
    # must be cited. MDAnalysis/ADMET-AI were never touched by this
    # command and must not be fabricated into the report.
    assert "PLIP" in citation_text
    assert "MDAnalysis" not in citation_text
    assert "ADMET-AI" not in citation_text
