"""
test_dd283_example_receptor_termini.py

DD-283 / Colab finding F-16: the shipped ``examples/protein-ligand-basic``
receptor lacked its C-terminal ``OXT``, so OpenMM's stricter residue-template
matching rejected it. The example data (not the package) was repaired; these
tests pin that the repair is present, is exactly one atom, and is identical in
the receptor and in the receptor half of ``docked_complex.pdb``.
"""

from __future__ import annotations

from pathlib import Path

import pytest

EXAMPLE_DIR = Path(__file__).parent.parent.parent / "examples" / "protein-ligand-basic"
RECEPTOR = EXAMPLE_DIR / "receptor.pdb"
COMPLEX = EXAMPLE_DIR / "docked_complex.pdb"


def _atom_lines(path: Path) -> list[str]:
    return [line for line in path.read_text().splitlines() if line.startswith("ATOM  ")]


@pytest.mark.parametrize("path", [RECEPTOR, COMPLEX], ids=lambda p: p.name)
def test_last_residue_has_c_terminal_oxt(path):
    lines = _atom_lines(path)
    last_residue = lines[-1][17:27]  # resname, chain, resseq, icode
    last_names = [ln[12:16].strip() for ln in lines if ln[17:27] == last_residue]
    assert last_names[-1] == "OXT", f"{path.name}: last residue {last_residue!r} atoms {last_names}"
    assert last_names.count("OXT") == 1


def test_oxt_line_is_identical_in_receptor_and_complex():
    receptor_oxt = [ln for ln in _atom_lines(RECEPTOR) if ln[12:16].strip() == "OXT"]
    complex_oxt = [ln for ln in _atom_lines(COMPLEX) if ln[12:16].strip() == "OXT"]
    assert receptor_oxt == complex_oxt
    assert len(receptor_oxt) == 1


def test_ter_record_follows_oxt_with_next_serial():
    for path in (RECEPTOR, COMPLEX):
        lines = path.read_text().splitlines()
        oxt_idx = next(i for i, ln in enumerate(lines) if ln.startswith("ATOM  ") and ln[12:16].strip() == "OXT")
        oxt_serial = int(lines[oxt_idx][6:11])
        ter = lines[oxt_idx + 1]
        assert ter.startswith("TER   "), f"{path.name}: no TER after OXT"
        assert int(ter[6:11]) == oxt_serial + 1


def test_atom_serials_are_unique_across_the_complex():
    serials = [
        int(ln[6:11]) for ln in COMPLEX.read_text().splitlines()
        if ln.startswith(("ATOM  ", "HETATM", "TER   "))
    ]
    assert len(serials) == len(set(serials))
