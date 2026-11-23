"""
DD-479: a MOL2 reference ligand must keep its tetrahedral stereo through
`CoordinateTransfer`, so the stereo gate (DD-242) can refuse an inverted pose.

The package's own MOL2 parser returns no RDKit mol, and `to_rdkit` only
sanitises, so before DD-479 a MOL2 reference carried no chiral tag and the
gate returned early: a mirrored pose was accepted with exit 0, where the same
molecule given as an SDF reference was refused.
"""

from __future__ import annotations

import shutil
import subprocess

import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from dock2md.chemistry import CoordinateTransfer
from dock2md.exceptions import ChiralInversionError
from dock2md.models import Atom, AtomMapping
from dock2md.parser import LigandParser

pytestmark = pytest.mark.skipif(
    shutil.which("obabel") is None, reason="Open Babel is needed to write the MOL2 fixture"
)


def _mol2_reference(tmp_path, smiles):
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    assert AllChem.EmbedMolecule(mol, randomSeed=7) == 0
    sdf = tmp_path / "ref.sdf"
    writer = Chem.SDWriter(str(sdf))
    writer.write(mol)
    writer.close()
    mol2 = tmp_path / "ref.mol2"
    subprocess.run(["obabel", str(sdf), "-O", str(mol2)], check=True, capture_output=True)
    return LigandParser().parse(mol2)


def _mappings(ref, *, mirror):
    out = []
    for atom in ref.atoms:
        if atom.element == "H":
            continue
        pose = Atom(
            index=atom.index, name=atom.name, element=atom.element,
            residue_name="LIG", residue_index=1, chain_id="L",
            x=-atom.x if mirror else atom.x, y=atom.y, z=atom.z,
        )
        out.append(AtomMapping(reference_atom=atom, docking_atom=pose))
    return out


def test_mol2_reference_has_no_rdkit_mol_of_its_own(tmp_path):
    """Pins the premise: this is the path that used to lose the stereo."""
    ref = _mol2_reference(tmp_path, "C[C@H](N)C(=O)O")
    assert ref.rdkit_mol is None


def test_same_pose_from_a_mol2_reference_transfers(tmp_path):
    ref = _mol2_reference(tmp_path, "C[C@H](N)C(=O)O")
    CoordinateTransfer(ref, _mappings(ref, mirror=False)).transfer()


def test_mirrored_pose_from_a_mol2_reference_is_refused(tmp_path):
    ref = _mol2_reference(tmp_path, "C[C@H](N)C(=O)O")
    with pytest.raises(ChiralInversionError, match="invert 1 stereo element"):
        CoordinateTransfer(ref, _mappings(ref, mirror=True)).transfer()


# ---------------------------------------------- double bonds and 2-D references
# DD-479 also lets the E/Z check run on a MOL2 reference (AssignStereochemistryFrom3D assigns
# double-bond stereo as well). These tests pin that, and the behaviour for a flat reference.

def _mol2_reference_from_mol(tmp_path, mol):
    sdf = tmp_path / "ref.sdf"
    writer = Chem.SDWriter(str(sdf))
    writer.write(mol)
    writer.close()
    mol2 = tmp_path / "ref.mol2"
    subprocess.run(["obabel", str(sdf), "-O", str(mol2)], check=True, capture_output=True)
    return LigandParser().parse(mol2)


def _pose_from_smiles(ref, smiles):
    """Map the reference's heavy atoms onto an independently embedded molecule of the same atom order."""
    other = Chem.AddHs(Chem.MolFromSmiles(smiles))
    assert AllChem.EmbedMolecule(other, randomSeed=11) == 0
    conf = other.GetConformer()
    out = []
    for i, atom in enumerate(ref.atoms):
        if atom.element == "H":
            continue
        p = conf.GetAtomPosition(i)
        out.append(AtomMapping(reference_atom=atom, docking_atom=Atom(
            index=atom.index, name=atom.name, element=atom.element, residue_name="LIG",
            residue_index=1, chain_id="L", x=float(p.x), y=float(p.y), z=float(p.z))))
    return out


def _embedded(smiles):
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    assert AllChem.EmbedMolecule(mol, randomSeed=7) == 0
    return mol


def _flat(smiles):
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    AllChem.Compute2DCoords(mol)
    return mol


def test_the_same_double_bond_isomer_from_a_mol2_reference_transfers(tmp_path):
    ref = _mol2_reference_from_mol(tmp_path, _embedded("C/C=C/C(=O)O"))
    CoordinateTransfer(ref, _pose_from_smiles(ref, "C/C=C/C(=O)O")).transfer()


def test_a_flipped_double_bond_from_a_mol2_reference_is_refused(tmp_path):
    """A mirror image cannot test E/Z (reflection preserves it), so the pose is the other isomer."""
    ref = _mol2_reference_from_mol(tmp_path, _embedded("C/C=C/C(=O)O"))
    with pytest.raises(ChiralInversionError, match="invert 1 stereo element"):
        CoordinateTransfer(ref, _pose_from_smiles(ref, "C/C=C\\C(=O)O")).transfer()


def test_a_flat_mol2_reference_does_not_refuse_a_pose_of_the_same_isomer(tmp_path):
    """No spurious refusal from a 2-D reference: E/Z is read from the drawing and the pose agrees."""
    ref = _mol2_reference_from_mol(tmp_path, _flat("C/C=C/C(=O)O"))
    CoordinateTransfer(ref, _pose_from_smiles(ref, "C/C=C/C(=O)O")).transfer()


def test_a_flat_mol2_reference_still_judges_the_double_bond(tmp_path):
    """A 2-D drawing keeps E/Z, so the other isomer's pose is refused (a flat sp3 centre carries
    no handedness and stays unjudged, as before DD-479)."""
    ref = _mol2_reference_from_mol(tmp_path, _flat("C/C=C/C(=O)O"))
    with pytest.raises(ChiralInversionError):
        CoordinateTransfer(ref, _pose_from_smiles(ref, "C/C=C\\C(=O)O")).transfer()
