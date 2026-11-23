"""No-risk UX slice 2: MDAnalysis guards carry fix suggestions.

Same one-line `fix_suggestion` pattern as #126 (`_require_rdkit`) and
#127 (meeko/openpyxl): the two read-only MDAnalysis import guards that
block trajectory analysis when the optional MD stack is absent now name
the exact install command. Exception TYPES and message texts are
unchanged -- only the hint string is added, rendered through DD-060B's
existing 'Suggested fix' path.

Deliberately NOT touched here (frozen / live-campaign load-bearing):
`simulation_engine.py`'s own MDAnalysis guard (DD-151 v2 gate inside a
running campaign -- hint-only edits wait until the campaign lands),
`openff_backend`/`cgenff_backend`/`acpype_backend`/`reference_box`
guards (next slice), `chemistry.py`'s warning-only fallback and
`docking_figure.py`'s boolean probe (no error to hint on).
"""

from __future__ import annotations

import builtins

import pytest

from dock2md import structural_analysis, trajectory_interactions
from dock2md.exceptions import AnalysisError


def _block_imports(monkeypatch, prefix: str):
    real_import = builtins.__import__

    def fake_import(name, *args, **kwargs):
        if name == prefix or name.startswith(prefix + "."):
            raise ImportError(f"No module named '{prefix}'")
        return real_import(name, *args, **kwargs)

    monkeypatch.setattr(builtins, "__import__", fake_import)


def test_load_universe_guard_carries_fix_suggestion(monkeypatch):
    _block_imports(monkeypatch, "MDAnalysis")

    class _FakeTraj:
        structure_path = "s.pdb"
        trajectory_path = "t.xtc"

    with pytest.raises(AnalysisError) as exc:
        structural_analysis._load_universe(_FakeTraj())
    assert exc.value.fix_suggestion is not None
    assert "pip install MDAnalysis==2.10.0" in exc.value.fix_suggestion
    assert "environment-md-gromacs.yml" in exc.value.fix_suggestion
    assert "Suggested fix" in str(exc.value)


def test_trajectory_interactions_guard_carries_fix_suggestion(monkeypatch, tmp_path):
    _block_imports(monkeypatch, "MDAnalysis")
    from dock2md.trajectory_interactions import TrajectoryInteractionAnalyzer

    analyzer = TrajectoryInteractionAnalyzer()
    with pytest.raises(AnalysisError) as exc:
        analyzer.run(
            prepared_trajectory=object(),
            workspace=tmp_path / "w",
            identifier="x",
            chemistry_basis="reference_chemistry",
        )
    assert exc.value.fix_suggestion is not None
    assert "pip install MDAnalysis==2.10.0" in exc.value.fix_suggestion
    assert "Suggested fix" in str(exc.value)
