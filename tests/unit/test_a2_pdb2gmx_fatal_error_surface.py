"""
Unit tests for A2: hoist GROMACS `pdb2gmx` `Fatal error:` summary onto line 1
of `PreparationError` instead of burying it beneath full stdout/stderr.
"""

from __future__ import annotations

import subprocess
from pathlib import Path

import pytest

from dock2md.exceptions import PreparationError
from dock2md.force_field_policy import get_receptor_policy
from dock2md.preparation_engine import PreparationEngine, _extract_gmx_fatal_error, _select_charmm_termini

_REAL_MISSING_ATOM_STDERR = """\
-------------------------------------------------------
Program:     gmx pdb2gmx, version 2026.3
Source file: src/gromacs/gmxpreprocess/pgutil.cpp (line 156)

Fatal error:
Residue 32 named MET of a molecule in the input file was mapped
to an entry in the topology database, but the atom CG used in
that entry is not found in the input file. Perhaps your atom
and/or residue naming needs to be fixed.

For more information and tips for troubleshooting, please check the GROMACS
website at https://manual.gromacs.org/current/user-guide/run-time-errors.html
-------------------------------------------------------
"""


def _write_minimal_receptor(path: Path) -> Path:
    path.write_text(
        "ATOM      1  N   MET A  32      10.000  10.000  10.000  1.00 20.00           N\nEND\n",
        encoding="utf-8",
    )
    return path


def test_extract_gmx_fatal_error_parses_multiline_and_inline():
    summary = _extract_gmx_fatal_error(_REAL_MISSING_ATOM_STDERR)
    assert summary is not None
    assert "Residue 32 named MET" in summary
    assert "atom CG" in summary
    assert "not found in the input file" in summary
    assert "For more information" not in summary

    inline = _extract_gmx_fatal_error("Fatal error: Unknown residue XYZ\n---\n")
    assert inline == "Unknown residue XYZ"
    assert _extract_gmx_fatal_error("ordinary warning only\n") is None


def test_prepare_receptor_hoists_missing_atom_fatal_error_to_line_one(monkeypatch, tmp_path):
    receptor = _write_minimal_receptor(tmp_path / "receptor.pdb")
    workspace = tmp_path / "prep"
    workspace.mkdir()
    policy = get_receptor_policy("GAFF2")
    long_stdout = "\n".join(f"disulfide distance line {i}" for i in range(60))

    monkeypatch.setattr(
        subprocess,
        "run",
        lambda *a, **kw: subprocess.CompletedProcess(
            a[0], 1, stdout=long_stdout, stderr=_REAL_MISSING_ATOM_STDERR,
        ),
    )

    with pytest.raises(PreparationError) as caught:
        PreparationEngine(gmx_bin="gmx")._prepare_receptor(
            "/usr/bin/gmx", receptor, workspace, policy, "GAFF2",
        )

    msg = str(caught.value)
    first_line = msg.splitlines()[0]
    assert first_line.startswith("gmx pdb2gmx exited 1: ")
    assert "Residue 32 named MET" in first_line
    assert "atom CG" in first_line
    assert "not found in the input file" in first_line
    # Full stdout and stderr remain preserved below line 1 for debugging.
    assert "disulfide distance line 59" in msg
    assert "pgutil.cpp" in msg
    assert caught.value.fix_suggestion is not None
    assert "missing receptor heavy atoms" in caught.value.fix_suggestion


def test_prepare_receptor_without_fatal_error_block_falls_back_cleanly(monkeypatch, tmp_path):
    receptor = _write_minimal_receptor(tmp_path / "receptor.pdb")
    workspace = tmp_path / "prep"
    workspace.mkdir()
    policy = get_receptor_policy("GAFF2")

    monkeypatch.setattr(
        subprocess,
        "run",
        lambda *a, **kw: subprocess.CompletedProcess(
            a[0], 2, stdout="some output\n", stderr="unexpected failure without header\n",
        ),
    )

    with pytest.raises(PreparationError) as caught:
        PreparationEngine(gmx_bin="gmx")._prepare_receptor(
            "/usr/bin/gmx", receptor, workspace, policy, "GAFF2",
        )

    msg = str(caught.value)
    assert msg.splitlines()[0] == "gmx pdb2gmx exited 2."
    assert "unexpected failure without header" in msg
    assert caught.value.fix_suggestion is None


def test_charmm_terminus_probe_surfaces_fatal_error_when_menus_absent(monkeypatch, tmp_path):
    receptor = _write_minimal_receptor(tmp_path / "receptor.pdb")
    workspace = tmp_path / "prep"
    workspace.mkdir()

    monkeypatch.setattr(
        subprocess,
        "run",
        lambda *a, **kw: subprocess.CompletedProcess(
            a[0], 1, stdout="Reading coordinate file...\n", stderr=_REAL_MISSING_ATOM_STDERR,
        ),
    )

    with pytest.raises(PreparationError) as caught:
        _select_charmm_termini("/usr/bin/gmx", receptor, "charmm36-jul2022", "tip3p", workspace, 30.0)

    first_line = str(caught.value).splitlines()[0]
    assert "DD-123 terminus probe" in first_line
    assert "Residue 32 named MET" in first_line
    assert "atom CG" in first_line
