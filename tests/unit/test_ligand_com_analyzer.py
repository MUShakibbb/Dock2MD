"""
test_ligand_com_analyzer.py

DD-100 Slice 3: pure-Python guard checks for `LigandCOMAnalyzer` -- the
real, MDAnalysis-backed alignment + COM-extraction path is validated
end-to-end against a real production trajectory in
tests/integration/test_analysis_engine_real.py.
"""

from __future__ import annotations

import pytest

from dock2md.exceptions import AnalysisError
from dock2md.ligand_dynamics import LigandCOMAnalyzer
from dock2md.trajectory_preparation import PreparedTrajectory


def test_refuses_apo_trajectory(tmp_path):
    apo_trajectory = PreparedTrajectory(
        structure_path=tmp_path / "whole.gro",
        trajectory_path=tmp_path / "whole.xtc",
        ligand_residue_name=None,
        protein_selection="protein",
        ligand_selection=None,
        n_atoms=100,
    )
    with pytest.raises(AnalysisError, match="requires a ligand"):
        LigandCOMAnalyzer().run(apo_trajectory)
