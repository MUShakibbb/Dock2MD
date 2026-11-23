"""
Issue #582: `CoordinateTransfer(..., rebuild_hydrogens=False)`.

The crystal ligand of `validate-docking` is an observed structure whose file
carries no hydrogens and whose verdict is a heavy-atom RMSD. Rebuilding its
hydrogens made the F-C1 guard refuse two Astex systems (1S3V_TQD: the dock
ligand's chemistry calls a planar atom sp3; 1XOQ_ROF: a distorted cyclopropyl
in the crystal) for atoms the comparison never uses. With the flag off the
unmapped hydrogens are left out of the result instead of being rebuilt, and
nothing else about the transfer changes.
"""

from __future__ import annotations

import numpy as np
import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

import dock2md.chemistry as chemistry
from dock2md.chemistry import CoordinateTransfer
from dock2md.exceptions import CoordinateTransferError
from dock2md.models import Atom, AtomMapping, Ligand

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


def _case(map_hydrogens: bool = False):
    mol = Chem.AddHs(Chem.MolFromSmiles(SMILES))
    ids = AllChem.EmbedMultipleConfs(mol, 2, randomSeed=11)
    ref_conf, pose_conf = mol.GetConformer(ids[0]), mol.GetConformer(ids[1])
    ref_mol = Chem.Mol(mol)
    ref_mol.RemoveAllConformers()
    ref_mol.AddConformer(Chem.Conformer(ref_conf), assignId=True)
    bonds = [
        (b.GetBeginAtomIdx() + 1, b.GetEndAtomIdx() + 1, int(b.GetBondTypeAsDouble()))
        for b in mol.GetBonds()
    ]
    ref = Ligand(
        filename="ref.sdf", name="ref", rdkit_mol=ref_mol,
        atoms=_atoms(mol, ref_conf), bonds=bonds,
        heavy_atom_count=mol.GetNumHeavyAtoms(), total_atom_count=mol.GetNumAtoms(),
    )
    pose_atoms = _atoms(mol, pose_conf)
    maps = [
        AtomMapping(reference_atom=r, docking_atom=p)
        for r, p in zip(ref.atoms, pose_atoms)
        if map_hydrogens or r.element != "H"
    ]
    return ref, maps, pose_atoms


def test_unmapped_hydrogens_are_left_out_and_heavy_atoms_keep_the_pose():
    ref, maps, pose_atoms = _case()
    out = CoordinateTransfer(ref, maps, rebuild_hydrogens=False).transfer()

    heavy_ref = [a for a in ref.atoms if a.element != "H"]
    assert [a.element for a in out.atoms] == [a.element for a in heavy_ref]
    assert out.rdkit_mol.GetNumAtoms() == len(heavy_ref)
    assert out.total_atom_count == len(heavy_ref)
    pose_by_index = {a.index: a for a in pose_atoms}
    for atom in out.atoms:
        p = pose_by_index[atom.index]
        assert (atom.x, atom.y, atom.z) == pytest.approx((p.x, p.y, p.z), abs=1e-9)


def test_bonds_refer_only_to_kept_atoms():
    ref, maps, _ = _case()
    out = CoordinateTransfer(ref, maps, rebuild_hydrogens=False).transfer()
    kept = {a.index for a in out.atoms}
    assert out.bonds, "the heavy-atom bonds must survive"
    assert all(a in kept and b in kept for a, b, _ in out.bonds)
    assert len(out.bonds) == out.rdkit_mol.GetNumBonds()


def test_the_returned_molecule_has_ring_information_and_the_same_stereochemistry():
    # Review of #594: RWMol.RemoveAtom leaves RingInfo uninitialised.
    ref, maps, _ = _case()
    out = CoordinateTransfer(ref, maps, rebuild_hydrogens=False).transfer()
    assert out.rdkit_mol.GetRingInfo().NumRings() == 1
    expected = Chem.MolToSmiles(Chem.RemoveAllHs(Chem.Mol(ref.rdkit_mol)))
    got = Chem.Mol(out.rdkit_mol)
    Chem.AssignStereochemistryFrom3D(got)
    assert Chem.MolToSmiles(got) == expected


def test_a_hydrogen_the_pose_does_carry_is_kept():
    ref, maps, pose_atoms = _case(map_hydrogens=True)
    out = CoordinateTransfer(ref, maps, rebuild_hydrogens=False).transfer()
    assert len(out.atoms) == len(ref.atoms)
    assert out.rdkit_mol.GetNumAtoms() == len(ref.atoms)


def test_the_hydrogen_guard_is_not_applied_without_the_rebuild(monkeypatch):
    ref, maps, _ = _case()

    def _refuse(*args, **kwargs):
        raise CoordinateTransferError("1 hydrogen(s) are misplaced (F-C1)")

    monkeypatch.setattr(chemistry, "verify_hydrogen_geometry", _refuse)

    with pytest.raises(CoordinateTransferError, match="F-C1"):
        CoordinateTransfer(ref, maps).transfer()  # default: the guard still applies

    out = CoordinateTransfer(ref, maps, rebuild_hydrogens=False).transfer()
    assert all(a.element != "H" for a in out.atoms)


def test_default_behaviour_is_unchanged():
    ref, maps, _ = _case()
    out = CoordinateTransfer(ref, maps).transfer()
    assert len(out.atoms) == len(ref.atoms)
    assert out.rdkit_mol.GetNumAtoms() == len(ref.atoms)
    assert np.isfinite([a.x for a in out.atoms]).all()
