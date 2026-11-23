"""
F-C1: CoordinateTransfer must not carry the reference conformer's hydrogen
coordinates into the pose frame.

Mapped heavy atoms take the pose coordinates; hydrogens are unmapped and used
to keep the reference conformer's coordinates, which belong to a different
frame. With a pose that is a different conformer of the same molecule, the
hydrogens at stereocentres landed inside the heavy-atom tripod (qualification
C-03, 9/9 docked RIT poses).
"""

from __future__ import annotations

import numpy as np
import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from dock2md.chemistry import CoordinateTransfer, verify_hydrogen_geometry
from dock2md.exceptions import CoordinateTransferError
from dock2md.models import Atom, AtomMapping, Ligand

# Several stereocentres, rings and a methyl, so a stale-frame hydrogen shows up.
SMILES = "C[C@H]1CC[C@@H](O)[C@H](N)C1"


def _atoms(mol, conf):
    out = []
    for i, a in enumerate(mol.GetAtoms()):
        p = conf.GetAtomPosition(i)
        out.append(Atom(
            index=i + 1, name=f"{a.GetSymbol()}{i + 1}", element=a.GetSymbol(),
            residue_name="LIG", residue_index=1, chain_id="L",
            x=float(p.x), y=float(p.y), z=float(p.z),
        ))
    return out


def _case():
    mol = Chem.AddHs(Chem.MolFromSmiles(SMILES))
    ids = AllChem.EmbedMultipleConfs(mol, 2, randomSeed=11)
    assert len(ids) == 2
    ref_conf, pose_conf = mol.GetConformer(ids[0]), mol.GetConformer(ids[1])
    ref_mol = Chem.Mol(mol, confId=ids[0]) if False else Chem.Mol(mol)
    ref_mol.RemoveAllConformers()
    ref_mol.AddConformer(Chem.Conformer(ref_conf), assignId=True)
    ref = Ligand(
        filename="ref.sdf", name="ref", rdkit_mol=ref_mol,
        atoms=_atoms(mol, ref_conf), bonds=[],
        heavy_atom_count=mol.GetNumHeavyAtoms(), total_atom_count=mol.GetNumAtoms(),
    )
    pose_atoms = _atoms(mol, pose_conf)
    maps = [
        AtomMapping(reference_atom=r, docking_atom=p)
        for r, p in zip(ref.atoms, pose_atoms) if r.element != "H"
    ]
    return ref, maps


def _min_nonparent_heavy_distance(ligand, rd_index):
    mol = ligand.rdkit_mol
    pos = mol.GetConformer().GetPositions()
    parent = mol.GetAtomWithIdx(rd_index).GetNeighbors()[0].GetIdx()
    best = 99.0
    for a in mol.GetAtoms():
        if a.GetAtomicNum() == 1 or a.GetIdx() == parent:
            continue
        best = min(best, float(np.linalg.norm(pos[rd_index] - pos[a.GetIdx()])))
    return best


def test_transferred_hydrogens_follow_the_pose_not_the_reference_frame():
    ref, maps = _case()
    out = CoordinateTransfer(ref, maps).transfer()
    mol = out.rdkit_mol
    pos = mol.GetConformer().GetPositions()
    for a in mol.GetAtoms():
        if a.GetAtomicNum() != 1:
            continue
        parent = a.GetNeighbors()[0].GetIdx()
        bond = float(np.linalg.norm(pos[a.GetIdx()] - pos[parent]))
        assert 0.9 < bond < 1.2, f"H{a.GetIdx()} bond {bond:.2f} A"
        assert _min_nonparent_heavy_distance(out, a.GetIdx()) > 1.8


def test_atom_order_and_names_are_kept():
    ref, maps = _case()
    out = CoordinateTransfer(ref, maps).transfer()
    assert [(a.index, a.name) for a in out.atoms] == [(a.index, a.name) for a in ref.atoms]
    # ligand.atoms carries the same coordinates as the mol
    pos = out.rdkit_mol.GetConformer().GetPositions()
    for i, a in enumerate(out.atoms):
        assert np.allclose([a.x, a.y, a.z], pos[i], atol=1e-6)


def test_heavy_atoms_stay_exactly_on_the_pose():
    ref, maps = _case()
    out = CoordinateTransfer(ref, maps).transfer()
    for m in maps:
        a = out.atoms[m.reference_atom.index - 1]
        assert (a.x, a.y, a.z) == pytest.approx(
            (m.docking_atom.x, m.docking_atom.y, m.docking_atom.z))


def test_hydrogen_geometry_check_refuses_a_hydrogen_inside_the_tripod():
    ref, _ = _case()
    mol = Chem.Mol(ref.rdkit_mol)
    conf = mol.GetConformer()
    h = next(a for a in mol.GetAtoms() if a.GetAtomicNum() == 1)
    other = next(a for a in mol.GetAtoms()
                 if a.GetAtomicNum() > 1 and a.GetIdx() != h.GetNeighbors()[0].GetIdx())
    conf.SetAtomPosition(h.GetIdx(), conf.GetAtomPosition(other.GetIdx()))
    with pytest.raises(CoordinateTransferError, match="misplaced"):
        verify_hydrogen_geometry(mol)


def test_hydrogen_geometry_check_passes_a_sound_molecule():
    ref, _ = _case()
    verify_hydrogen_geometry(ref.rdkit_mol)


def test_a_rigidly_moved_pose_keeps_each_hydrogen_on_its_reference_side():
    """
    The pose is the reference conformer rotated and shifted as a whole, so
    every hydrogen has one right place: the reference's, moved the same way.
    That includes the two hydrogens of a CH2, which the rebuild must not
    exchange. (Hydrogens on an atom with one heavy neighbour, a methyl or an amine,
    are left out: they are equivalent by rotation about that bond.)
    """

    from scipy.spatial.transform import Rotation

    ref, _ = _case()
    rot = Rotation.from_euler("xyz", [37, -61, 112], degrees=True).as_matrix()
    shift = np.array([5.0, -3.0, 9.0])
    pos = ref.rdkit_mol.GetConformer().GetPositions()
    moved = pos @ rot.T + shift
    maps = []
    for r in ref.atoms:
        if r.element == "H":
            continue
        x, y, z = moved[r.index - 1]
        maps.append(AtomMapping(
            reference_atom=r,
            docking_atom=Atom(
                index=r.index, name=r.name, element=r.element, residue_name="LIG",
                residue_index=1, chain_id="L", x=float(x), y=float(y), z=float(z)),
        ))
    out = CoordinateTransfer(ref, maps).transfer()
    new = out.rdkit_mol.GetConformer().GetPositions()
    mol = out.rdkit_mol
    checked = 0
    for a in mol.GetAtoms():
        if a.GetAtomicNum() != 1:
            continue
        parent = a.GetNeighbors()[0]
        siblings = [n for n in parent.GetNeighbors() if n.GetAtomicNum() == 1]
        heavy = [n for n in parent.GetNeighbors() if n.GetAtomicNum() > 1]
        if len(heavy) < 2:               # methyl, amine: equivalent by rotation
            continue
        assert np.linalg.norm(new[a.GetIdx()] - moved[a.GetIdx()]) < 0.45, (
            f"H{a.GetIdx()} on {parent.GetSymbol()}{parent.GetIdx()} "
            f"({len(siblings)} H, {len(heavy)} heavy) is not on its reference side")
        checked += 1
    assert checked >= 8


@pytest.mark.parametrize("smiles", [
    "c1ccc2[nH]ccc2c1",            # indole: aromatic N-H, no implicit H by valence
    "O=c1cc[nH]cc1",               # 4-pyridone
    "c1nnn[nH]1",                  # tetrazole
    "O=c1cc[nH]c(=O)[nH]1",        # uracil
])
def test_an_aromatic_nh_is_rebuilt_not_skipped(smiles):
    """
    A neutral aromatic nitrogen with two ring bonds has no implicit hydrogen
    by valence, so a rebuild that relied on RDKit's implicit count gave back
    none, skipped the N-H and left it in the reference frame, 20 A away, and
    the clash check let it through.
    """
    from scipy.spatial.transform import Rotation

    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    assert AllChem.EmbedMolecule(mol, randomSeed=3) == 0
    conf = mol.GetConformer()
    ref = Ligand(
        filename="r.sdf", name="r", rdkit_mol=mol, atoms=_atoms(mol, conf), bonds=[],
        heavy_atom_count=mol.GetNumHeavyAtoms(), total_atom_count=mol.GetNumAtoms(),
    )
    rot = Rotation.from_euler("xyz", [40, 70, -20], degrees=True).as_matrix()
    moved = conf.GetPositions() @ rot.T + np.array([20.0, -15.0, 8.0])
    maps = [
        AtomMapping(reference_atom=r, docking_atom=Atom(
            index=r.index, name=r.name, element=r.element, residue_name="LIG",
            residue_index=1, chain_id="L", x=float(moved[r.index - 1][0]),
            y=float(moved[r.index - 1][1]), z=float(moved[r.index - 1][2])))
        for r in ref.atoms if r.element != "H"
    ]
    out = CoordinateTransfer(ref, maps).transfer()
    pos = out.rdkit_mol.GetConformer().GetPositions()
    for a in out.rdkit_mol.GetAtoms():
        if a.GetAtomicNum() == 1:
            parent = a.GetNeighbors()[0].GetIdx()
            assert 0.9 < np.linalg.norm(pos[a.GetIdx()] - pos[parent]) < 1.2


def test_the_geometry_check_refuses_a_hydrogen_far_from_its_parent():
    ref, _ = _case()
    mol = Chem.Mol(ref.rdkit_mol)
    h = next(a for a in mol.GetAtoms() if a.GetAtomicNum() == 1)
    mol.GetConformer().SetAtomPosition(h.GetIdx(), (50.0, 50.0, 50.0))
    with pytest.raises(CoordinateTransferError, match="misplaced"):
        verify_hydrogen_geometry(mol)
