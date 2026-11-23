"""
test_dd180_element_column.py

DD-180: a written complex must carry its element symbol in PDB columns
77-78, where the format defines it -- not at the end of whatever the source
line happened to be.

DD-061B fixed the element's VALUE on a `.pdbqt`-derived receptor line
(AutoDock `OA` -> real `O`) but wrote it back at the end of the line, which
is where the token sat because a partial-charge field in columns 67-76 had
pushed it there. Columns 77-78 were left blank, and a column-addressed
reader refuses the file outright:

    columns 77-78 should contain the element symbol of an atom,
    but OpenBabel found '  ' (atom 4)

The test that matters most is the OpenBabel one: the others describe the
formatting, but only that one asserts the file is actually readable, which
is the property that was silently lost.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

from pathlib import Path

import pytest

from dock2md.writer import _patch_receptor_element_column

#: A real line from `tests/fixtures/cid3152/expected_complex.pdb`: AutoDock
#: atom type, negative partial charge, element pushed past column 78.
PDBQT_DERIVED = (
    "ATOM      4  O   GLU A   4       4.577 -35.599  67.865  1.00 68.26    -0.271 OA "
)

#: The same atom as a conformant PDB line -- element already at 77-78.
CONFORMANT = (
    "ATOM      4  O   GLU A   4       4.577 -35.599  67.865  1.00 68.26           O"
)

FIXTURE = (
    Path(__file__).parent.parent / "fixtures" / "cid3152" / "expected_complex.pdb"
)

#: AutoDock atom types the receptor parser resolves to real elements.
_AUTODOCK = {"OA": "O", "OS": "O", "HD": "H", "HS": "H",
             "NA": "N", "NS": "N", "SA": "S"}


def _repair(text: str) -> str:
    """Apply the writer's element patch to every atom record, the way
    `ComplexWriter.add_original_protein` does."""

    out = []
    for line in text.splitlines(keepends=True):
        if line.startswith(("ATOM", "HETATM")):
            core = line.rstrip()
            token = core[-2:].strip()
            element = _AUTODOCK.get(token, token[:1] if token else "")
            out.append(
                _patch_receptor_element_column(line, {int(core[6:11]): element})
            )
        else:
            out.append(line)
    return "".join(out)


# ====================================================================
# The property that was lost
# ====================================================================

def test_1_the_element_lands_in_columns_77_78():
    patched = _patch_receptor_element_column(PDBQT_DERIVED, {4: "O"})

    assert patched[76:78].strip() == "O", (
        "the element must be in columns 77-78, not merely somewhere on the line"
    )


def test_2_no_fragment_of_the_old_token_is_left_behind():
    """Columns 79-80 are the formal-charge field. Leaving the `A` of `OA`
    there would be a different kind of malformed."""

    patched = _patch_receptor_element_column(PDBQT_DERIVED, {4: "O"})

    assert patched[78:80].strip() == ""
    assert "OA" not in patched


def test_3_a_repaired_complex_is_readable_by_openbabel():
    """
    THE test. Everything above describes columns; this one asserts the file
    can actually be parsed, which is what PLIP -- and therefore every
    interaction and every geometry measurement -- depends on.
    """

    pytest.importorskip("openbabel")
    from openbabel import pybel

    repaired = _repair(FIXTURE.read_text())
    molecule = pybel.readstring("pdb", repaired)

    assert len(molecule.atoms) > 1000


def test_4_no_atom_record_is_left_without_an_element():
    repaired = _repair(FIXTURE.read_text())

    blank = [
        line for line in repaired.splitlines()
        if line.startswith(("ATOM", "HETATM")) and not line[76:78].strip()
    ]
    assert not blank, f"{len(blank)} atom records have a blank element field"


# ====================================================================
# What must NOT change
# ====================================================================

def test_5_an_already_conformant_line_is_returned_byte_identical():
    """
    DD-061B's own promise, kept: a `.pdb`-sourced receptor line whose
    element is already correct and already in place is not reformatted.
    Widening every such line to 80 columns would churn output for every
    user who never had this problem.
    """

    assert _patch_receptor_element_column(CONFORMANT, {4: "O"}) == CONFORMANT


@pytest.mark.parametrize("line", [
    "TER    5000      GLU A 300",
    "CONECT 5023 5024",
    "END",
])
def test_6_non_atom_records_are_untouched(line):
    assert _patch_receptor_element_column(line, {4: "O"}) == line


def test_7_an_unresolved_serial_is_untouched():
    """No resolved element means nothing to write -- never a guess."""

    assert _patch_receptor_element_column(PDBQT_DERIVED, {}) == PDBQT_DERIVED


def test_8_the_trailing_newline_is_preserved():
    patched = _patch_receptor_element_column(PDBQT_DERIVED + "\n", {4: "O"})

    assert patched.endswith("\n")
    assert patched[76:78].strip() == "O"
