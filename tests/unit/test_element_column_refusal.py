"""
Issue #187: a present-but-wrong PDB element column (77-78) is refused,
never coerced. A receptor written back from PDBQT carries AutoDock atom
types there ('A', 'OA', 'HD', ...), and some of those spell real elements
('NA' = sodium or nitrogen acceptor), so any mapping would silently change
the chemistry. Blank columns are still inferred (DD-093).
"""

from __future__ import annotations

from pathlib import Path

import pytest

from dock2md.docking_runner import ensure_pdb_has_elements
from dock2md.exceptions import DockingRunnerError


def _atom(serial, name, resname, resnum, element, record="ATOM"):
    line = (f"{record:<6}{serial:>5} {name:<4} {resname:>3} A{resnum:>4}    "
            f"{1.0:>8.3f}{2.0:>8.3f}{3.0:>8.3f}{1.0:>6.2f}{0.0:>6.2f}          ")
    return line[:76] + f"{element:>2}"


def _write(tmp_path: Path, lines: list[str]) -> Path:
    path = tmp_path / "receptor.pdb"
    path.write_text("\n".join(lines) + "\nEND\n", encoding="utf-8")
    return path


def test_autodock_types_in_the_element_column_are_refused(tmp_path):
    rec = _write(tmp_path, [
        _atom(1, "CZ", "PHE", 10, "A"),
        _atom(2, "OG", "SER", 11, "OA"),
        _atom(3, "HG", "SER", 11, "HD"),
    ])
    with pytest.raises(DockingRunnerError) as exc:
        ensure_pdb_has_elements(rec, tmp_path)
    msg = str(exc.value)
    assert "columns 77-78" in msg and "A, HD, OA" in msg
    assert not list(tmp_path.glob("*_elements.pdb")), "nothing may be written"


def test_na_on_a_protein_residue_is_the_autodock_acceptor_and_is_refused(tmp_path):
    """'NA' is a real element symbol, so a symbol check alone would accept it."""
    rec = _write(tmp_path, [_atom(1, "NE", "ARG", 5, "N"), _atom(2, "NH1", "ARG", 5, "NA")])
    with pytest.raises(DockingRunnerError, match="NA"):
        ensure_pdb_has_elements(rec, tmp_path)


def test_a_real_sodium_ion_is_accepted_unchanged(tmp_path):
    rec = _write(tmp_path, [
        _atom(1, "CA", "ALA", 1, "C"),
        _atom(2, "NA", "NA", 901, "NA", record="HETATM"),
    ])
    assert ensure_pdb_has_elements(rec, tmp_path) == rec


def test_sodium_inside_a_ligand_residue_is_accepted(tmp_path):
    rec = _write(tmp_path, [_atom(1, "NA1", "LIG", 300, "NA", record="HETATM")])
    assert ensure_pdb_has_elements(rec, tmp_path) == rec


def test_a_valid_pdb_is_returned_unchanged(tmp_path):
    rec = _write(tmp_path, [_atom(1, "N", "ALA", 1, "N"), _atom(2, "CA", "ALA", 1, "C"),
                            _atom(3, "SG", "CYS", 2, "S"), _atom(4, "ZN", "ZN", 900, "ZN", "HETATM")])
    assert ensure_pdb_has_elements(rec, tmp_path) == rec


def test_blank_elements_are_still_inferred(tmp_path):
    rec = _write(tmp_path, [_atom(1, "CA", "ALA", 1, "C")[:76]])
    out = ensure_pdb_has_elements(rec, tmp_path)
    assert out != rec and out.read_text().splitlines()[0][76:78] == " C"
