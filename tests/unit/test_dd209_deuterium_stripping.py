"""
test_dd209_deuterium_stripping.py

DD-209: `Chem.RemoveHs` does not strip deuterium, so the "heavy-atom
only" normalisation that `AssignBondOrdersFromTemplate` depends on was
not actually heavy-atom only for a ligand from a neutron structure.

The tests are ordered by what they establish. Test 1 pins the
third-party behaviour the whole defect rests on -- if a future RDKit
changes it, that test fails first and explains why the rest exist. Test
2 is the invariant DD-087 always intended and DD-209 found broken. Test
3 is the safety property that makes the fix applicable unconditionally:
on input with no isotopic hydrogen, nothing changes. Test 4 is the real
entry point, end to end. Test 5 pins that the loss is reported rather
than silent.
"""

from __future__ import annotations

import logging

import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from dock2md.ligand_chemistry_restoration import (
    _strip_hydrogens_for_template_match,
    restore_ligand_chemistry_from_complex,
)

# A deuterated ligand in real PDB format: element column "D", which is
# how a neutron deposit such as 4N3M writes it. Ethanol, with the
# hydroxyl H and one methyl H deuterated.
DEUTERATED_LIGAND_LINES = """\
HETATM    1  C1  LIG L   1       0.000   0.000   0.000  1.00  0.00           C
HETATM    2  C2  LIG L   1       1.520   0.000   0.000  1.00  0.00           C
HETATM    3  O1  LIG L   1       2.030   1.320   0.000  1.00  0.00           O
HETATM    4  D1  LIG L   1       2.990   1.330   0.000  1.00  0.00           D
HETATM    5  H1  LIG L   1      -0.380  -1.020   0.000  1.00  0.00           H
HETATM    6  D2  LIG L   1      -0.380   0.510   0.890  1.00  0.00           D
HETATM    7  H2  LIG L   1      -0.380   0.510  -0.890  1.00  0.00           H
HETATM    8  H3  LIG L   1       1.900  -0.510   0.890  1.00  0.00           H
HETATM    9  H4  LIG L   1       1.900  -0.510  -0.890  1.00  0.00           H
"""

PLAIN_LIGAND_LINES = DEUTERATED_LIGAND_LINES.replace(
    "           D\n", "           H\n",
).replace(" D1  LIG", " H5  LIG").replace(" D2  LIG", " H6  LIG")

RECEPTOR_LINE = (
    "ATOM      1  CA  ALA A   1      10.000  10.000  10.000"
    "  1.00  0.00           C\n"
)


def _complex_text(ligand_lines: str) -> str:
    return RECEPTOR_LINE + ligand_lines + "END\n"


def _write_reference(tmp_path):
    """The chemically complete reference SDF, with explicit hydrogens --
    the role DD-083 describes. Ordinary hydrogens, no isotopes: a
    reference is not what carries the neutron structure's labelling."""
    mol = Chem.AddHs(Chem.MolFromSmiles("CCO"))
    AllChem.EmbedMolecule(mol, randomSeed=0xD209)
    path = tmp_path / "reference.sdf"
    writer = Chem.SDWriter(str(path))
    writer.write(mol)
    writer.close()
    return path


def _isotopic_hydrogens(mol) -> list:
    return [
        a for a in mol.GetAtoms()
        if a.GetAtomicNum() == 1 and a.GetIsotope() != 0
    ]


# ---------------------------------------------------------------------
# 1. The third-party behaviour the defect rests on
# ---------------------------------------------------------------------

def test_rdkit_removehs_preserves_deuterium_read_from_a_real_pdb_block():
    """DD-209's root cause, pinned against RDKit itself.

    RDKit reads a PDB element-column "D" as atomic number 1 with
    isotope 2, and `RemoveHs` deliberately keeps isotopically labelled
    hydrogens. Both halves are reasonable in general and together they
    are what made a "heavy-atom only" graph carry two deuteriums.
    """

    mol = Chem.MolFromPDBBlock(
        DEUTERATED_LIGAND_LINES, sanitize=False, removeHs=False,
    )

    assert mol is not None
    assert len(_isotopic_hydrogens(mol)) == 2, (
        "the fixture must actually be deuterated for this suite to mean "
        "anything"
    )

    survived = Chem.RemoveHs(mol, sanitize=False)

    # 3 heavy atoms + 2 deuteriums that should not be here
    assert survived.GetNumAtoms() == 5
    assert len(_isotopic_hydrogens(survived)) == 2


# ---------------------------------------------------------------------
# 2. The invariant DD-087 intended
# ---------------------------------------------------------------------

def test_normalisation_is_actually_heavy_atom_only():
    """The fix. Whatever the isotopic labelling, nothing with atomic
    number 1 survives the normalisation -- which is what the DD-087
    comment already claimed the step did."""

    mol = Chem.MolFromPDBBlock(
        DEUTERATED_LIGAND_LINES, sanitize=False, removeHs=False,
    )

    stripped = _strip_hydrogens_for_template_match(mol, source="test")

    assert stripped.GetNumAtoms() == 3
    assert [a.GetAtomicNum() for a in stripped.GetAtoms()] == [6, 6, 8]
    assert _isotopic_hydrogens(stripped) == []


# ---------------------------------------------------------------------
# 3. The safety property that makes it unconditional
# ---------------------------------------------------------------------

def test_normalisation_is_unchanged_for_non_deuterated_input():
    """`RemoveAllHs` is applied to every input, not only deuterated
    ones, so it must be indistinguishable from the previous `RemoveHs`
    on input carrying no isotopic hydrogen. That is the property that
    makes this a safe change to a path three entry points share, rather
    than one gated behind a deuterium check."""

    mol = Chem.MolFromPDBBlock(
        PLAIN_LIGAND_LINES, sanitize=False, removeHs=False,
    )
    assert _isotopic_hydrogens(mol) == [], "control must not be deuterated"

    previous = Chem.RemoveHs(Chem.Mol(mol), sanitize=False)
    current = _strip_hydrogens_for_template_match(Chem.Mol(mol), source="test")

    assert current.GetNumAtoms() == previous.GetNumAtoms()
    assert (
        [a.GetAtomicNum() for a in current.GetAtoms()]
        == [a.GetAtomicNum() for a in previous.GetAtoms()]
    )


# ---------------------------------------------------------------------
# 4. The real entry point, end to end
# ---------------------------------------------------------------------

def test_deuterated_complex_reconstructs_through_the_real_entry_point(tmp_path):
    """The failure DD-209 reported, through the function all three
    affected commands share -- not through a reimplementation of it.

    Before the fix this raised `AtomValenceException` because bond-order
    transfer put a bond order onto an atom that still carried a D.
    """

    complex_path = tmp_path / "complex.pdb"
    complex_path.write_text(_complex_text(DEUTERATED_LIGAND_LINES))
    reference_path = _write_reference(tmp_path)

    mol = restore_ligand_chemistry_from_complex(
        complex_path, reference_path, ligand_resname="LIG",
    )

    assert mol is not None
    assert _isotopic_hydrogens(mol) == []
    # heavy-atom chemistry is the point: bond orders came from the
    # template, coordinates from the complex
    assert Chem.MolToSmiles(Chem.RemoveAllHs(mol)) == "CCO"


def test_non_deuterated_complex_still_reconstructs(tmp_path):
    """The control for the test above: the ordinary, overwhelmingly
    common input must be unaffected."""

    complex_path = tmp_path / "complex.pdb"
    complex_path.write_text(_complex_text(PLAIN_LIGAND_LINES))
    reference_path = _write_reference(tmp_path)

    mol = restore_ligand_chemistry_from_complex(
        complex_path, reference_path, ligand_resname="LIG",
    )

    assert Chem.MolToSmiles(Chem.RemoveAllHs(mol)) == "CCO"


# ---------------------------------------------------------------------
# 5. The loss is reported, not silent
# ---------------------------------------------------------------------

def test_the_deuterium_drop_is_reported_not_silent(caplog):
    """DD-209's own concern: a neutron structure is the one experiment
    that OBSERVES protonation, so flattening D to H without saying so is
    the part worth objecting to. The strip is unavoidable -- no force
    field this package targets names deuterium -- but it must not be
    silent."""

    mol = Chem.MolFromPDBBlock(
        DEUTERATED_LIGAND_LINES, sanitize=False, removeHs=False,
    )

    with caplog.at_level(logging.WARNING,
                         logger="dock2md.ligand_chemistry_restoration"):
        _strip_hydrogens_for_template_match(mol, source="complex-derived ligand")

    assert "DD-209" in caplog.text
    assert "2 isotope-2 hydrogens" in caplog.text
    assert "complex-derived ligand" in caplog.text


def test_no_report_when_there_is_nothing_to_report(caplog):
    """A warning that fires on every ordinary ligand would be noise, and
    would train a reader to ignore the one case that matters."""

    mol = Chem.MolFromPDBBlock(
        PLAIN_LIGAND_LINES, sanitize=False, removeHs=False,
    )

    with caplog.at_level(logging.WARNING,
                         logger="dock2md.ligand_chemistry_restoration"):
        _strip_hydrogens_for_template_match(mol, source="complex-derived ligand")

    assert "DD-209" not in caplog.text
