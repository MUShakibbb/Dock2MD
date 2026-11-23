"""
test_clustering_analysis.py

DD-100 Slice 5: pure-Python correctness checks for `ClusteringAnalyzer`'s
capability-registry treatment (opt-in only, unknown-vs-known checks).
The real, scipy/MDAnalysis-backed clustering math is validated
end-to-end against a real production trajectory in
tests/integration/test_analysis_engine_real.py.
"""

from __future__ import annotations

import pytest

from dock2md.analysis_engine import AnalysisEngine, DEFAULT_CAPABILITIES
from dock2md.exceptions import AnalysisError


def test_clustering_not_in_default_capabilities():
    """rmsd_cutoff is a genuine methodological choice -- must never be silently default-on."""

    assert "clustering" not in DEFAULT_CAPABILITIES


def test_clustering_is_a_known_capability_not_deferred(tmp_path, monkeypatch):
    """
    Requesting "clustering" alone must not raise "unknown capability" or
    "deferred capability" -- it should reach real execution (and fail
    naturally on the fake prepared_trajectory/simulation_run below for
    an unrelated reason, proving it passed both capability-registry
    checks).
    """

    import dock2md.analysis_engine as analysis_engine_module
    from dock2md.trajectory_preparation import PreparedTrajectory

    fake_trajectory = PreparedTrajectory(
        structure_path=tmp_path / "whole.gro",
        trajectory_path=tmp_path / "whole.xtc",
        ligand_residue_name=None,
        protein_selection="protein",
        ligand_selection=None,
        n_atoms=100,
    )
    monkeypatch.setattr(
        analysis_engine_module, "prepare_trajectory",
        lambda *args, **kwargs: fake_trajectory,
    )

    # Any exception here comes from real execution against a
    # nonexistent file (MDAnalysis's own Universe construction, not
    # this project's AnalysisError) -- proving "clustering" passed both
    # the "unknown capability" and "deferred capability" checks.
    with pytest.raises(Exception) as exc_info:
        AnalysisEngine().run(
            prepared_system=object(), simulation_run=object(), workspace=tmp_path / "out",
            identifier="clustering_check", capabilities=frozenset({"clustering"}),
        )
    message = str(exc_info.value)
    assert "unknown analysis capability" not in message.lower()
    assert "are deferred" not in message.lower()
