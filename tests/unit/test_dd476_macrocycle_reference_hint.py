"""
DD-476: when a docked pose is refused at reconstruction because the bonds perceived from it
are not the bonds of the reference, and the reference is a macrocycle, the message says that
an open ring is a likely reason.

Measured 2026-11-09 (rapamycin through `dock2md run`, Meeko 0.7.1, Vina 1.2.5, seed 101): the
open-ring pose is refused (`MissingHeavyAtomError`, compound failed at `reconstruction`, no
complex written) but the message never mentioned the macrocycle. The refusal is unchanged; only
its text gains a sentence, and only for a reference with a ring of 12 or more atoms.
"""

from __future__ import annotations

from pathlib import Path

import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from dock2md.chemistry import AtomMapper
from dock2md.exceptions import MissingHeavyAtomError
from dock2md.macrocycle_check import MACROCYCLE_MIN_RING_SIZE, macrocycle_reference_hint
from dock2md.models import Atom, DockingPose, MappingResult
from dock2md.parser import LigandParser

LACTONE16 = "O=C1CCCCCCCCCCCCCCO1"   # a 16-membered ring
BENZENE = "c1ccccc1"
HINT_MARKERS = ("a macrocycle", "Meeko", "likely reason", "Macrocycle ligands")


def _mol(smiles: str, *, sanitize: bool = True):
    return Chem.MolFromSmiles(smiles, sanitize=sanitize)


# ---- the helper ----------------------------------------------------------------------------------


def test_a_sixteen_membered_reference_gets_the_hint():
    hint = macrocycle_reference_hint(_mol(LACTONE16))
    assert "ring of 16 atoms" in hint
    assert all(marker in hint for marker in HINT_MARKERS)
    assert hint.startswith(" ")  # appended to a sentence that already ends with a full stop


def test_the_threshold_is_the_one_the_dd470_warning_uses():
    ring = lambda n: "C1" + "C" * (n - 1) + "1"
    assert macrocycle_reference_hint(_mol(ring(MACROCYCLE_MIN_RING_SIZE))) != ""
    assert macrocycle_reference_hint(_mol(ring(MACROCYCLE_MIN_RING_SIZE - 1))) == ""


@pytest.mark.parametrize("reference", [_mol(BENZENE), _mol("CCO"), None, object()])
def test_no_hint_without_a_macrocycle_or_without_a_molecule(reference):
    assert macrocycle_reference_hint(reference) == ""


def test_an_unsanitised_molecule_still_gets_the_hint():
    # RDKit raises "RingInfo not initialized" for a molecule that was never sanitised.
    assert "ring of 16 atoms" in macrocycle_reference_hint(_mol(LACTONE16, sanitize=False))


def test_a_molecule_that_raises_gives_no_hint_and_does_not_raise():
    class Broken:
        def GetRingInfo(self):
            raise ValueError("boom")

    assert macrocycle_reference_hint(Broken()) == ""


# ---- the mapper's two messages -------------------------------------------------------------------


def _atom(i: int) -> Atom:
    return Atom(index=i, name=f"C{i}", element="C", residue_name="LIG", residue_index=1, chain_id="A",
                x=float(i), y=0.0, z=0.0)


def _mapper(result: MappingResult, *, reference=None, with_ligand=True) -> AtomMapper:
    mapper = object.__new__(AtomMapper)
    mapper.pose = type("P", (), {"atoms": [_atom(i) for i in range(4)]})()
    if with_ligand:
        mapper.ligand = type("L", (), {"rdkit_mol": reference})()
    mapper.map_with_status = lambda: result  # type: ignore[method-assign]
    return mapper


def _full_count_partial() -> MappingResult:
    # every atom can be paired, but the perceived bonds differ (DN-046): the first message
    return MappingResult(mapping_status="partial", reference_heavy_count=4, matched_count=4, unmatched_reference_atoms=[])


def _with_unplaced_atom() -> MappingResult:
    # an atom could not be placed, the pose has as many heavy atoms: the second message
    return MappingResult(mapping_status="partial", reference_heavy_count=4, matched_count=3,
                         unmatched_reference_atoms=[_atom(9)])


@pytest.mark.parametrize("result", [_full_count_partial, _with_unplaced_atom], ids=["bonds-differ", "unplaced-atom"])
def test_both_messages_carry_the_hint_for_a_macrocycle_reference(result):
    with pytest.raises(MissingHeavyAtomError) as caught:
        _mapper(result(), reference=_mol(LACTONE16)).map()
    text = str(caught.value)
    assert all(marker in text for marker in HINT_MARKERS)
    assert "ring of 16 atoms" in text


@pytest.mark.parametrize("result", [_full_count_partial, _with_unplaced_atom], ids=["bonds-differ", "unplaced-atom"])
def test_the_message_is_unchanged_for_a_non_macrocycle_or_a_mapper_without_a_ligand(result):
    for reference, with_ligand in [(_mol(BENZENE), True), (None, True), (None, False)]:
        with pytest.raises(MissingHeavyAtomError) as caught:
            _mapper(result(), reference=reference, with_ligand=with_ligand).map()
        assert not any(marker in str(caught.value) for marker in ("a macrocycle", "Meeko", "likely reason"))


# ---- a real refusal ------------------------------------------------------------------------------


def _reference_and_pose(tmp_path: Path, smiles: str, *, open_ring: bool):
    mol = Chem.AddHs(_mol(smiles))
    AllChem.EmbedMolecule(mol, randomSeed=7)
    AllChem.MMFFOptimizeMolecule(mol)
    heavy = Chem.RemoveHs(mol)
    sdf = tmp_path / "reference.sdf"
    writer = Chem.SDWriter(str(sdf))
    writer.write(heavy)
    writer.close()
    ligand = LigandParser().parse(sdf)

    conf = heavy.GetConformer()
    coords = [list(conf.GetAtomPosition(i)) for i in range(heavy.GetNumAtoms())]
    if open_ring:
        # Carry a contiguous arc of ring atoms 8 A out of the ring's plane: the two bonds at the
        # ends of the arc stretch far past any bonding distance, as in an open-ring docked pose.
        ring = max(heavy.GetRingInfo().AtomRings(), key=len)
        arc = list(ring)[len(ring) // 4: 3 * len(ring) // 4]
        for index in arc:
            coords[index][2] += 8.0
    atoms = [
        Atom(index=i, name=a.GetSymbol(), element=a.GetSymbol(), residue_name="LIG", residue_index=1,
             chain_id="A", x=coords[i][0], y=coords[i][1], z=coords[i][2])
        for i, a in enumerate(heavy.GetAtoms())
    ]
    return ligand, DockingPose(pose_number=1, atoms=atoms)


def test_an_open_ring_pose_of_a_macrocycle_is_refused_with_the_hint(tmp_path):
    ligand, pose = _reference_and_pose(tmp_path, LACTONE16, open_ring=True)
    with pytest.raises(MissingHeavyAtomError) as caught:
        AtomMapper(ligand, pose).map()
    assert "ring of 16 atoms" in str(caught.value)


def test_the_same_pose_with_the_ring_closed_is_mapped(tmp_path):
    ligand, pose = _reference_and_pose(tmp_path, LACTONE16, open_ring=False)
    assert len(AtomMapper(ligand, pose).map()) == ligand.heavy_atom_count


def test_a_non_macrocycle_mismatch_is_refused_without_the_hint(tmp_path):
    # An ordinary ring pulled apart: refused as before, and nothing says "macrocycle".
    ligand, pose = _reference_and_pose(tmp_path, "C1CCCCC1CCCCC", open_ring=True)
    with pytest.raises(MissingHeavyAtomError) as caught:
        AtomMapper(ligand, pose).map()
    assert "a macrocycle" not in str(caught.value)
