"""No-risk UX slice 2: meeko/openpyxl guards carry fix suggestions.

Covers the two `ligand_preparer.py` ImportError guards PR #126's
transient appendix named (openpyxl XLSX reader, meeko annotated-PDBQT
path): same `fix_suggestion` pattern as #126's `_require_rdkit` fix.
Exception types and messages are unchanged -- only the hint string is
added, rendered through DD-060B's existing 'Suggested fix' path.
"""

from __future__ import annotations

import builtins

import pytest

from dock2md import ligand_preparer
from dock2md.exceptions import LigandPreparationError


def _block_imports(monkeypatch, prefix: str):
    real_import = builtins.__import__

    def fake_import(name, *args, **kwargs):
        if name == prefix or name.startswith(prefix + "."):
            raise ImportError(f"No module named '{prefix}'")
        return real_import(name, *args, **kwargs)

    monkeypatch.setattr(builtins, "__import__", fake_import)


def _load_xlsx_fn():
    return ligand_preparer.load_xlsx_ligand_library


def _annotated_pdbqt_fn():
    return ligand_preparer.load_pdbqt_ligand_source


def test_openpyxl_guard_carries_fix_suggestion(monkeypatch, tmp_path):
    _block_imports(monkeypatch, "openpyxl")
    fn = _load_xlsx_fn()
    with pytest.raises(LigandPreparationError) as exc:
        fn(tmp_path / "lib.xlsx")
    assert exc.value.fix_suggestion is not None
    assert "pip install openpyxl==3.1.5" in exc.value.fix_suggestion
    assert "Suggested fix" in str(exc.value)


def test_meeko_guard_carries_fix_suggestion(monkeypatch, tmp_path):
    _block_imports(monkeypatch, "meeko")
    fn = _annotated_pdbqt_fn()
    probe = tmp_path / "lig.pdbqt"
    probe.write_text("REMARK SMILES CCO\n")
    with pytest.raises(LigandPreparationError) as exc:
        fn(probe)
    assert exc.value.fix_suggestion is not None
    assert "pip install meeko==0.7.1" in exc.value.fix_suggestion
    assert "Suggested fix" in str(exc.value)
