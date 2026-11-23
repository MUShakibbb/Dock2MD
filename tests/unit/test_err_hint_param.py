"""No-risk UX slice 3: parameterization guards carry fix suggestions.

Same one-line `fix_suggestion` pattern as #126 (`_require_rdkit`),
#127 (meeko/openpyxl) and #128 (MDAnalysis): the four remaining
no-risk ImportError guards now name the exact install command.
Exception TYPES and message texts are unchanged -- only the hint
string is added, rendered through DD-060B's existing 'Suggested fix'
path.

Deliberately NOT touched here (see PR body): `simulation_engine.py`'s
own MDAnalysis guard (frozen, live-campaign load-bearing),
`chemistry.py`'s warning-only fallback, `docking_figure.py`'s boolean
probe, and the core-dep PyYAML guards (install-story decision).
"""

from __future__ import annotations

import builtins

import pytest

from dock2md import acpype_backend, cgenff_backend, openff_backend, reference_box
from dock2md.exceptions import DockingRunnerError, ParameterizationError


def _block_imports(monkeypatch, *prefixes: str):
    real_import = builtins.__import__

    def fake_import(name, *args, **kwargs):
        if any(name == p or name.startswith(p + ".") for p in prefixes):
            raise ImportError(f"No module named '{name}'")
        return real_import(name, *args, **kwargs)

    monkeypatch.setattr(builtins, "__import__", fake_import)


def test_openff_guard_carries_fix_suggestion(monkeypatch):
    _block_imports(monkeypatch, "openff")
    with pytest.raises(ParameterizationError) as exc:
        openff_backend._require_openff()
    assert exc.value.fix_suggestion is not None
    assert "openff-toolkit=0.18.1" in exc.value.fix_suggestion
    assert "Suggested fix" in str(exc.value)


def test_cgenff_rdkit_guard_carries_fix_suggestion(monkeypatch):
    _block_imports(monkeypatch, "rdkit")
    with pytest.raises(ParameterizationError) as exc:
        cgenff_backend._require_rdkit()
    assert exc.value.fix_suggestion is not None
    assert "conda install -c conda-forge rdkit" in exc.value.fix_suggestion
    assert "Suggested fix" in str(exc.value)


def test_acpype_rdkit_guard_carries_fix_suggestion(monkeypatch):
    _block_imports(monkeypatch, "rdkit")
    with pytest.raises(ParameterizationError) as exc:
        acpype_backend._require_rdkit()
    assert exc.value.fix_suggestion is not None
    assert "conda install -c conda-forge rdkit" in exc.value.fix_suggestion
    assert "Suggested fix" in str(exc.value)


def test_reference_box_rdkit_guard_carries_fix_suggestion(monkeypatch):
    _block_imports(monkeypatch, "rdkit")
    with pytest.raises(DockingRunnerError) as exc:
        reference_box._require_rdkit()
    assert exc.value.fix_suggestion is not None
    assert "conda install -c conda-forge rdkit" in exc.value.fix_suggestion
    assert "environment-docking.yml" in exc.value.fix_suggestion
    assert "Suggested fix" in str(exc.value)
