"""
test_analysis_engine_apo_guard.py

DD-070: pure-Python validation of `AnalysisEngine.run()`'s ligand-
required-capability guard. `prepare_trajectory` (a real GROMACS
subprocess call) is monkeypatched to return a hand-built, apo
`PreparedTrajectory` -- this test exercises only the guard logic
itself, not GROMACS. The real, full apo pipeline (real
`PreparationEngine.prepare_apo` + `SimulationEngine` + `AnalysisEngine`
against a real apo trajectory) is separately verified in
tests/integration/test_preparation_engine.py.
"""

from __future__ import annotations

import pytest

import dock2md.analysis_engine as analysis_engine_module
from dock2md.analysis_engine import AnalysisEngine
from dock2md.exceptions import AnalysisError
from dock2md.trajectory_preparation import PreparedTrajectory


def _apo_trajectory(tmp_path):
    return PreparedTrajectory(
        structure_path=tmp_path / "whole.gro",
        trajectory_path=tmp_path / "whole.xtc",
        ligand_residue_name=None,
        protein_selection="protein",
        ligand_selection=None,
        n_atoms=100,
    )


def _patch_prepare_trajectory(monkeypatch, tmp_path):
    monkeypatch.setattr(
        analysis_engine_module, "prepare_trajectory",
        lambda *args, **kwargs: _apo_trajectory(tmp_path),
    )


def test_apo_trajectory_rejects_sasa(tmp_path, monkeypatch):
    _patch_prepare_trajectory(monkeypatch, tmp_path)
    with pytest.raises(AnalysisError, match="require a ligand"):
        AnalysisEngine().run(
            prepared_system=object(), simulation_run=object(), workspace=tmp_path / "out",
            identifier="apo_run", capabilities=frozenset({"sasa"}),
        )


def test_apo_trajectory_rejects_interaction_persistence(tmp_path, monkeypatch):
    _patch_prepare_trajectory(monkeypatch, tmp_path)
    with pytest.raises(AnalysisError, match="require a ligand"):
        AnalysisEngine().run(
            prepared_system=object(), simulation_run=object(), workspace=tmp_path / "out",
            identifier="apo_run", capabilities=frozenset({"interaction_persistence"}),
        )


def test_apo_trajectory_does_not_guard_ligand_independent_capabilities(tmp_path, monkeypatch):
    """No requested capabilities at all -- the guard must not fire for an apo trajectory by itself."""

    _patch_prepare_trajectory(monkeypatch, tmp_path)
    result = AnalysisEngine().run(
        prepared_system=object(), simulation_run=object(), workspace=tmp_path / "out",
        identifier="apo_run", capabilities=frozenset(),
    )
    assert result.rmsd is None
    assert result.sasa is None
    assert result.interactions is None
