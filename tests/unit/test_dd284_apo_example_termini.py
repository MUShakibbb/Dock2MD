"""
test_dd284_apo_example_termini.py

DD-284: ``examples/protein-only-apo/receptor.pdb`` was the same file as
``examples/protein-ligand-basic/receptor.pdb`` and had the same missing
C-terminal ``OXT`` (Colab finding F-16, DD-283). It gets the identical repair,
and the two files stay byte-identical so they cannot drift apart again.
"""

from __future__ import annotations

from pathlib import Path

EXAMPLES = Path(__file__).parent.parent.parent / "examples"
APO = EXAMPLES / "protein-only-apo" / "receptor.pdb"
BASIC = EXAMPLES / "protein-ligand-basic" / "receptor.pdb"


def test_apo_receptor_last_residue_has_oxt():
    lines = [ln for ln in APO.read_text().splitlines() if ln.startswith("ATOM  ")]
    last = lines[-1][17:27]
    names = [ln[12:16].strip() for ln in lines if ln[17:27] == last]
    assert names[-1] == "OXT" and names.count("OXT") == 1


def test_apo_and_complex_example_receptors_are_byte_identical():
    assert APO.read_bytes() == BASIC.read_bytes()
