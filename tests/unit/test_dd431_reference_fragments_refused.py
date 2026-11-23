"""
test_dd431_reference_fragments_refused.py

DD-431 (found by negative control NEG-001, DD-430): a chemistry reference whose bond block was empty
read as separate atoms, and `restore_ligand_chemistry_from_complex` restored benzene as six methanes
with exit 0. A reference holding more than one molecule is now refused when it is read.
"""

from __future__ import annotations

import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from dock2md.ligand_chemistry_restoration import (
    LigandDetectionError,
    load_reference_chemistry,
    restore_ligand_chemistry_from_complex,
)


def _write(path, mol):
    writer = Chem.SDWriter(str(path))
    writer.write(mol)
    writer.close()
    return path


def _embedded(smiles):
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    assert AllChem.EmbedMolecule(mol, randomSeed=7) == 0
    return mol


def _without_bonds(mol):
    editable = Chem.RWMol(mol)
    for bond in list(editable.GetBonds()):
        editable.RemoveBond(bond.GetBeginAtomIdx(), bond.GetEndAtomIdx())
    return editable.GetMol()


def test_a_reference_with_an_empty_bond_block_is_refused(tmp_path):
    heavy = Chem.RemoveHs(_embedded("c1ccccc1"))
    path = tmp_path / "no_bonds.sdf"
    path.write_text(Chem.MolToMolBlock(_without_bonds(heavy), kekulize=False) + "$$$$\n")
    with pytest.raises(LigandDetectionError) as exc:
        load_reference_chemistry(path)
    message = str(exc.value)
    assert "no_bonds.sdf" in message and "6 separate molecules" in message
    assert "bond block" in message


def test_a_reference_missing_one_bond_is_refused(tmp_path):
    heavy = Chem.RemoveHs(_embedded("CCOC(=O)c1ccccc1"))
    editable = Chem.RWMol(heavy)
    editable.RemoveBond(1, 2)
    path = _write(tmp_path / "broken.sdf", editable.GetMol())
    with pytest.raises(LigandDetectionError) as exc:
        load_reference_chemistry(path)
    assert "2 separate molecules" in str(exc.value)


def test_a_salt_reference_is_refused_with_the_counter_ion_named_in_the_fix(tmp_path):
    path = _write(tmp_path / "salt.sdf", _embedded("C[NH3+].[Cl-]"))
    with pytest.raises(LigandDetectionError) as exc:
        load_reference_chemistry(path)
    assert "counter-ion" in str(exc.value)


@pytest.mark.parametrize("smiles", ["[Na+]", "CC(=O)Oc1ccccc1C(=O)O", "c1ccc2ccccc2c1"])
def test_one_molecule_still_loads(tmp_path, smiles):
    mol = _embedded(smiles) if len(smiles) > 5 else Chem.MolFromMolBlock(
        "Na\n  t\n\n  1  0  0  0  0  0  0  0  0  0999 V2000\n"
        "    0.0000    0.0000    0.1000 Na  0  3  0  0  0  0  0  0  0  0  0  0\nM  CHG  1   1   1\nM  END\n"
    )
    loaded = load_reference_chemistry(_write(tmp_path / "one.sdf", mol))
    assert len(Chem.GetMolFrags(loaded)) == 1


def test_the_negative_control_case_no_longer_restores_six_methanes(tmp_path):
    heavy = Chem.RemoveHs(_embedded("c1ccccc1"))
    conformer = heavy.GetConformer()
    het = "".join(
        f"HETATM{i + 1:5d}  C{i + 1:<2} LIG B   1    "
        f"{conformer.GetAtomPosition(i).x:8.3f}{conformer.GetAtomPosition(i).y:8.3f}"
        f"{conformer.GetAtomPosition(i).z:8.3f}  1.00  0.00           C\n"
        for i in range(heavy.GetNumAtoms())
    )
    complex_path = tmp_path / "complex.pdb"
    complex_path.write_text(
        "ATOM      1  CA  ALA A   1      10.000   0.000   0.000  1.00  0.00           C\nTER\n" + het + "END\n"
    )
    reference = tmp_path / "ref.sdf"
    reference.write_text(Chem.MolToMolBlock(_without_bonds(heavy), kekulize=False) + "$$$$\n")
    with pytest.raises(LigandDetectionError):
        restore_ligand_chemistry_from_complex(complex_path, reference, "LIG")

    intact = _write(tmp_path / "intact.sdf", heavy)
    restored = restore_ligand_chemistry_from_complex(complex_path, intact, "LIG")
    assert Chem.MolToSmiles(restored) == "c1ccccc1"
