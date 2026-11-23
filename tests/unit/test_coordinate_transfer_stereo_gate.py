"""
DD-242: CoordinateTransfer must refuse a pose whose geometry inverts a
stereocentre the reference chemistry declares (issue #171).

Each test builds a reference from a stereo-explicit SMILES, then transfers
either the reference's own heavy-atom coordinates (same stereoisomer) or
their mirror image (every centre inverted) through the real
`CoordinateTransfer.transfer()`.
"""

from __future__ import annotations

import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from dock2md.chemistry import CoordinateTransfer
from dock2md.exceptions import (
    ChiralInversionError,
    CoordinateTransferError,
    StereochemicalAmbiguityError,
)
from dock2md.models import Atom, AtomMapping, Ligand


def _reference(smiles: str) -> Ligand:
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    assert AllChem.EmbedMolecule(mol, randomSeed=7) == 0
    conf = mol.GetConformer()
    atoms = []
    for i, a in enumerate(mol.GetAtoms()):
        p = conf.GetAtomPosition(i)
        atoms.append(Atom(
            index=i + 1, name=f"{a.GetSymbol()}{i + 1}", element=a.GetSymbol(),
            residue_name="LIG", residue_index=1, chain_id="L",
            x=float(p.x), y=float(p.y), z=float(p.z),
        ))
    return Ligand(
        filename="ref.sdf", name="ref", rdkit_mol=mol, atoms=atoms, bonds=[],
        heavy_atom_count=mol.GetNumHeavyAtoms(), total_atom_count=mol.GetNumAtoms(),
    )


def _mappings(ref: Ligand, *, mirror: bool, skip: frozenset = frozenset(),
              move: dict | None = None) -> list[AtomMapping]:
    move = move or {}
    out = []
    for i, atom in enumerate(ref.atoms):
        if atom.element == "H" or i in skip:
            continue
        x, y, z = move.get(i, (atom.x, atom.y, atom.z))
        pose = Atom(
            index=atom.index, name=atom.name, element=atom.element,
            residue_name="LIG", residue_index=1, chain_id="L",
            x=-x if mirror else x, y=y, z=z,
        )
        out.append(AtomMapping(reference_atom=atom, docking_atom=pose))
    return out


def test_same_stereoisomer_transfers():
    ref = _reference("C[C@H](N)C(=O)O")            # L-alanine
    CoordinateTransfer(ref, _mappings(ref, mirror=False)).transfer()


def test_mirrored_pose_is_refused():
    """The issue #171 shape: the declared centre, the other configuration in 3D."""
    ref = _reference("C[C@H](N)C(=O)O")
    with pytest.raises(ChiralInversionError, match="invert 1 stereo element"):
        CoordinateTransfer(ref, _mappings(ref, mirror=True)).transfer()


def test_refusal_is_a_coordinate_transfer_error():
    """Every caller already handles CoordinateTransferError per compound."""
    ref = _reference("C[C@H](N)C(=O)O")
    with pytest.raises(CoordinateTransferError):
        CoordinateTransfer(ref, _mappings(ref, mirror=True)).transfer()


def test_every_inverted_centre_is_counted():
    ref = _reference("C[C@H](O)[C@@H](N)C")
    with pytest.raises(ChiralInversionError, match="invert 2 stereo element"):
        CoordinateTransfer(ref, _mappings(ref, mirror=True)).transfer()


def test_symmetric_phosphate_centre_is_not_judged():
    """DD-217 invariant 4: P(=O)(O-) with two terminal oxygens is achiral, so a
    'tag' on it only records which oxygen was drawn double-bonded. This was
    the false positive behind issue #171's 7X4T_2KH example."""
    ref = _reference("CCO[P@](=O)([O-])OC")
    tagged = [a for a in ref.rdkit_mol.GetAtoms()
              if a.GetSymbol() == "P"
              and a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED]
    assert tagged, "fixture must carry a declared tag on P to test the rule"
    CoordinateTransfer(ref, _mappings(ref, mirror=True)).transfer()


def test_a_real_chiral_phosphorus_is_still_judged():
    """One terminal oxygen: a genuine P stereocentre, still refused when inverted."""
    ref = _reference("CO[P@](=O)(C)CC")
    with pytest.raises(ChiralInversionError):
        CoordinateTransfer(ref, _mappings(ref, mirror=True)).transfer()


def test_an_unmapped_centre_is_not_judged():
    """An unmapped atom keeps reference coordinates; no pose reading exists."""
    ref = _reference("C[C@H](N)C(=O)O")
    centre = next(a.GetIdx() for a in ref.rdkit_mol.GetAtoms()
                  if a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED)
    CoordinateTransfer(
        ref, _mappings(ref, mirror=True, skip=frozenset({centre}))).transfer()


def test_a_flattened_centre_is_ambiguous_not_guessed():
    ref = _reference("C[C@H](N)C(=O)O")
    mol = ref.rdkit_mol
    centre = next(a for a in mol.GetAtoms()
                  if a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED)
    heavy_nbrs = [n.GetIdx() for n in centre.GetNeighbors() if n.GetAtomicNum() > 1]
    pts = [ref.atoms[i] for i in heavy_nbrs]
    flat = (sum(p.x for p in pts) / 3, sum(p.y for p in pts) / 3,
            sum(p.z for p in pts) / 3)
    with pytest.raises(StereochemicalAmbiguityError):
        CoordinateTransfer(
            ref, _mappings(ref, mirror=False, move={centre.GetIdx(): flat})).transfer()


def test_no_declared_centre_is_a_no_op():
    ref = _reference("CC(=O)Oc1ccccc1C(=O)O")      # aspirin, no stereocentre
    CoordinateTransfer(ref, _mappings(ref, mirror=True)).transfer()


def test_a_protonated_amine_nitrogen_is_not_judged():
    """N+-H swaps configuration by proton exchange: no stable configuration to
    violate (the 8SWQ_DIH false positive in the discrepancy-registry rerun)."""
    ref = _reference("C[N@@H+](CC)CCC")
    tagged = [a for a in ref.rdkit_mol.GetAtoms()
              if a.GetSymbol() == "N"
              and a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED]
    assert tagged, "fixture must carry a declared tag on N to test the rule"
    CoordinateTransfer(ref, _mappings(ref, mirror=True)).transfer()


def test_a_quaternary_ammonium_is_still_judged():
    ref = _reference("C[N@+](CC)(CCC)Cc1ccccc1")
    with pytest.raises(ChiralInversionError):
        CoordinateTransfer(ref, _mappings(ref, mirror=True)).transfer()


def test_a_sulfonium_is_still_judged():
    """SAM's sulfonium S+ is configurationally stable (8JZG_SAM, 8VCW_SAM)."""
    ref = _reference("C[S@+](CC)CCC(N)C(=O)O")
    with pytest.raises(ChiralInversionError):
        CoordinateTransfer(ref, _mappings(ref, mirror=True)).transfer()


# ------------------------------------------------ double-bond E/Z (DD-242)

def _pose_from(ref: Ligand, other_smiles: str) -> list[AtomMapping]:
    """Map `ref` heavy atoms onto an independently embedded molecule with the
    same atom order (a different stereoisomer written the same way)."""
    other = Chem.AddHs(Chem.MolFromSmiles(other_smiles))
    assert AllChem.EmbedMolecule(other, randomSeed=11) == 0
    conf = other.GetConformer()
    out = []
    for i, atom in enumerate(ref.atoms):
        if atom.element == "H":
            continue
        p = conf.GetAtomPosition(i)
        out.append(AtomMapping(reference_atom=atom, docking_atom=Atom(
            index=atom.index, name=atom.name, element=atom.element,
            residue_name="LIG", residue_index=1, chain_id="L",
            x=float(p.x), y=float(p.y), z=float(p.z))))
    return out


def test_same_double_bond_geometry_transfers():
    ref = _reference("C/C=C/C(=O)O")                   # (E)-crotonic acid
    CoordinateTransfer(ref, _pose_from(ref, "C/C=C/C(=O)O")).transfer()


def test_a_flipped_double_bond_is_refused():
    """The registry's second silent class: 8KGB_GST, 9G97_LOP and others
    built with the other E/Z isomer's geometry. A mirror image cannot test
    this (reflection preserves E/Z), so the pose is the Z isomer."""
    ref = _reference("C/C=C/C(=O)O")
    with pytest.raises(ChiralInversionError, match="invert 1 stereo element"):
        CoordinateTransfer(ref, _pose_from(ref, "C/C=C\\C(=O)O")).transfer()


def test_a_twisted_double_bond_is_ambiguous_not_guessed():
    from rdkit.Chem import rdMolTransforms
    ref = _reference("C/C=C/C(=O)O")
    twisted = Chem.Mol(ref.rdkit_mol)
    conf = twisted.GetConformer()
    rdMolTransforms.SetDihedralDeg(conf, 0, 1, 2, 3, 90.0)
    move = {i: tuple(conf.GetAtomPosition(i)) for i in range(twisted.GetNumAtoms())}
    with pytest.raises(StereochemicalAmbiguityError):
        CoordinateTransfer(ref, _mappings(ref, mirror=False, move=move)).transfer()


def test_an_undeclared_double_bond_is_not_judged():
    ref = _reference("CC=CC(=O)O")                     # E/Z not specified
    ref.rdkit_mol.GetBondBetweenAtoms(1, 2).SetStereo(Chem.BondStereo.STEREONONE)
    CoordinateTransfer(ref, _pose_from(ref, "C/C=C\\C(=O)O")).transfer()


# ------------------------------------------- graph symmetry and metals (DD-242)

def test_a_symmetry_permuted_mapping_of_the_declared_isomer_transfers():
    """meso-2,3-butanediol mapped through its mirror automorphism: every
    index disagrees with its tag, yet the pose is the declared stereoisomer
    (the 8FIK_IHP / 9N58_IHP false positives in the Population B rerun)."""
    ref = _reference("C[C@@H](O)[C@H](C)O")
    # atom order: C0 C1 O2 C3 C4 O5 -> the automorphism swaps 0<->4, 1<->3, 2<->5
    partner = {0: 4, 1: 3, 2: 5, 3: 1, 4: 0, 5: 2}
    atoms = ref.atoms
    move = {i: (atoms[j].x, atoms[j].y, atoms[j].z) for i, j in partner.items()}
    CoordinateTransfer(ref, _mappings(ref, mirror=False, move=move)).transfer()


def test_a_different_diastereomer_is_still_refused_with_symmetry_rule():
    """The symmetry exemption compares stereoisomers, not labels: a pose of the
    (R,R) diol against a declared meso diol is refused."""
    ref = _reference("C[C@@H](O)[C@H](C)O")
    with pytest.raises(ChiralInversionError):
        CoordinateTransfer(ref, _pose_from(ref, "C[C@@H](O)[C@@H](C)O")).transfer()


def test_a_metal_centre_is_not_judged():
    """A porphyrin Mg is planar by construction; a perceived tag on a metal is
    not a declared tetrahedral centre (7Z8D_BCL, 8C87_BCL)."""
    ref = _reference("C[Mg@](N)(O)Cl")
    tagged = [a for a in ref.rdkit_mol.GetAtoms()
              if a.GetSymbol() == "Mg"
              and a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED]
    assert tagged, "fixture must carry a declared tag on Mg to test the rule"
    CoordinateTransfer(ref, _mappings(ref, mirror=True)).transfer()


def test_a_hydrogen_that_defines_double_bond_stereo_does_not_break_the_gate():
    """RemoveHs keeps an H that defines C=N stereo ([H]/N=C, a benzamidine),
    which made the heavy-atom bookkeeping check refuse every such ligand
    (thrombin's DEKOIS reference; DD-232 reference-path check)."""
    ref = _reference("[H]/N=C(\\N)c1ccc(C[C@H](N)C(=O)O)cc1")
    CoordinateTransfer(ref, _mappings(ref, mirror=False)).transfer()
    with pytest.raises(ChiralInversionError):
        CoordinateTransfer(ref, _mappings(ref, mirror=True)).transfer()
