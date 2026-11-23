"""
test_dd368_flat_reference_refused.py

DD-368 (finding F-C2 of the 0142946 qualification): a reference SDF with two-dimensional coordinates
was accepted and gave impossible ligand hydrogen positions and an inverted stereo parity, with exit 0.
It is now refused when the reference is read.
"""

from __future__ import annotations

import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from dock2md.ligand_chemistry_restoration import LigandDetectionError, load_reference_chemistry

SMILES = "C[C@H](N)C(=O)O"


def _write(path, mol):
    writer = Chem.SDWriter(str(path))
    writer.write(mol)
    writer.close()
    return path


def _flat(smiles=SMILES, with_hs=False):
    mol = Chem.MolFromSmiles(smiles)
    if with_hs:
        mol = Chem.AddHs(mol)
    AllChem.Compute2DCoords(mol)
    return mol


def _embedded(smiles=SMILES):
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    assert AllChem.EmbedMolecule(mol, randomSeed=7) == 0
    return mol


@pytest.mark.parametrize("with_hs", [False, True])
def test_a_2d_reference_is_refused(tmp_path, with_hs):
    path = _write(tmp_path / "flat.sdf", _flat(with_hs=with_hs))
    with pytest.raises(LigandDetectionError) as exc:
        load_reference_chemistry(path)
    assert "two-dimensional" in str(exc.value) and "flat.sdf" in str(exc.value)


def test_a_2d_reference_is_refused_even_when_the_file_claims_3d(tmp_path):
    mol = _flat()
    path = tmp_path / "mislabelled.sdf"
    block = Chem.MolToMolBlock(mol).replace("2D", "3D", 1)
    path.write_text(block + "$$$$\n")
    with pytest.raises(LigandDetectionError):
        load_reference_chemistry(path)


def test_a_3d_reference_loads_with_and_without_hydrogens(tmp_path):
    with_h = _embedded()
    assert load_reference_chemistry(_write(tmp_path / "h.sdf", with_h)).GetNumAtoms() == with_h.GetNumAtoms()
    heavy = Chem.RemoveHs(with_h)
    assert load_reference_chemistry(_write(tmp_path / "heavy.sdf", heavy)).GetNumAtoms() == heavy.GetNumAtoms()
