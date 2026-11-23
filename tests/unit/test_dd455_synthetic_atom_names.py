"""
DD-455 / DD-458: atom names that Dock2MD generates itself from the element and
a running index (an SDF carries no atom names) are not evidence of identity.

Taken as a name match they refused a correct pose (DD-455: `C5` is the fifth
atom overall in a reference that interleaves its hydrogens, the fifth heavy
atom in a heavy-atom-only pose) and, the other way, reported `complete` for a
constitutional isomer or for a pose whose coordinates were exchanged without
consulting the graph (DD-458). The mapper now uses no name evidence when
either side's names are generated, so the connectivity strategies decide.
"""

import numpy as np
import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from dock2md.chemistry import AtomMapper
from dock2md.exceptions import MappingError
from dock2md.models import Atom, DockingPose, Ligand
from dock2md.parser import LigandParser

PENTANOIC = "CCCCC(=O)O"
METHYLBUTANOIC = "CCC(C)C(=O)O"


def _embedded(smiles: str, seed: int = 7) -> Chem.Mol:
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    assert AllChem.EmbedMolecule(mol, randomSeed=seed) == 0
    return mol


def _interleave_hydrogens(mol: Chem.Mol) -> Chem.Mol:
    """Order atoms heavy, its hydrogens, next heavy, ... like a CCD ideal SDF."""
    order = []
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() == 1:
            continue
        order.append(atom.GetIdx())
        order.extend(n.GetIdx() for n in atom.GetNeighbors() if n.GetAtomicNum() == 1)
    assert sorted(order) == list(range(mol.GetNumAtoms()))
    return Chem.RenumberAtoms(mol, order)


def _write(mol: Chem.Mol, path):
    writer = Chem.SDWriter(str(path))
    writer.write(mol)
    writer.close()
    return path


def _reference(mol, tmp_path) -> Ligand:
    return LigandParser().parse(_write(_interleave_hydrogens(mol), tmp_path / "reference.sdf"))


def _pose_from(mol, tmp_path, name="pose.sdf", exchange=None) -> DockingPose:
    heavy = Chem.RemoveHs(mol)
    if exchange is not None:
        conformer = heavy.GetConformer()
        i, j = exchange
        pi, pj = conformer.GetAtomPosition(i), conformer.GetAtomPosition(j)
        conformer.SetAtomPosition(i, pj)
        conformer.SetAtomPosition(j, pi)
    ligand = LigandParser().parse(_write(heavy, tmp_path / name))
    return DockingPose(pose_number=1, atoms=ligand.atoms)


def _xyz(atom: Atom) -> np.ndarray:
    return np.array([atom.x, atom.y, atom.z])


def test_the_sdf_reader_marks_the_names_it_generates():
    mol = _embedded(PENTANOIC)
    import tempfile
    from pathlib import Path
    with tempfile.TemporaryDirectory() as tmp:
        ligand = LigandParser().parse(_write(mol, Path(tmp) / "ligand.sdf"))
    assert ligand.atoms and all(atom.name_is_synthetic for atom in ligand.atoms)


def test_an_atom_built_by_hand_has_a_real_name_by_default():
    atom = Atom(index=1, name="CA", element="C", residue_name="LIG", residue_index=1,
                chain_id="A", x=0.0, y=0.0, z=0.0)
    assert atom.name_is_synthetic is False


def test_dd455_a_correct_pose_is_mapped_when_the_reference_interleaves_hydrogens(tmp_path):
    mol = _embedded(PENTANOIC)
    reference = _reference(mol, tmp_path)
    pose = _pose_from(mol, tmp_path)

    result = AtomMapper(reference, pose).map_with_status()

    assert result.mapping_status == "complete"
    assert result.matched_count == 7
    for mapping in result.mappings:
        assert mapping.reference_atom.element == mapping.docking_atom.element
        if mapping.reference_atom.element == "C":  # the two carboxyl oxygens are interchangeable
            assert np.allclose(_xyz(mapping.reference_atom), _xyz(mapping.docking_atom), atol=1e-3)


def test_control_an_identical_pair_still_maps_completely(tmp_path):
    mol = _embedded(PENTANOIC)
    reference = LigandParser().parse(_write(mol, tmp_path / "reference.sdf"))
    pose = _pose_from(mol, tmp_path)
    result = AtomMapper(reference, pose).map_with_status()
    assert result.mapping_status == "complete"
    assert result.matched_count == 7


def _heavy_first_reference(mol, tmp_path) -> Ligand:
    """Hydrogens last, so heavy-atom running indices equal the pose's (DD-458's trigger)."""
    return LigandParser().parse(_write(mol, tmp_path / "reference_h_last.sdf"))


def test_dd458_a_constitutional_isomer_is_not_reported_complete(tmp_path):
    reference = _heavy_first_reference(_embedded(PENTANOIC), tmp_path)
    pose = _pose_from(_embedded(METHYLBUTANOIC), tmp_path)

    try:
        result = AtomMapper(reference, pose).map_with_status()
    except MappingError:
        return  # a loud refusal is the other acceptable outcome
    assert result.mapping_status != "complete"


def test_dd458_exchanged_coordinates_are_mapped_by_geometry_not_by_label(tmp_path):
    mol = _embedded(PENTANOIC)
    reference = _heavy_first_reference(mol, tmp_path)
    pose = _pose_from(mol, tmp_path, exchange=(0, 3))

    result = AtomMapper(reference, pose).map_with_status()

    assert result.mapping_status == "complete"
    for mapping in result.mappings:
        if mapping.reference_atom.element == "C":
            assert np.allclose(_xyz(mapping.reference_atom), _xyz(mapping.docking_atom), atol=1e-3)


def test_real_atom_names_are_still_matched_by_name():
    names = ["CA", "CB", "NG", "OD"]
    elements = ["C", "C", "N", "O"]

    def atoms(shift):
        return [Atom(index=i, name=names[i], element=elements[i], residue_name="LIG", residue_index=1,
                     chain_id="A", x=i * 1.5 + shift, y=0.0, z=0.0) for i in range(4)]

    ligand = Ligand(filename="ref.sdf", name="ref", rdkit_mol=None, atoms=atoms(0.0),
                    bonds=[(i, i + 1, 1) for i in range(3)], heavy_atom_count=4, total_atom_count=4)
    result = AtomMapper(ligand, DockingPose(pose_number=1, atoms=atoms(0.1))).map_with_status()

    assert result.mapping_status == "complete"
    assert [m.docking_atom.name for m in result.mappings] == names


def test_synthetic_names_are_detected_per_side_and_empty_is_not_synthetic():
    synthetic = Atom(index=1, name="C1", element="C", residue_name="LIG", residue_index=1,
                     chain_id="L", x=0.0, y=0.0, z=0.0, name_is_synthetic=True)
    real = Atom(index=2, name="C2", element="C", residue_name="LIG", residue_index=1,
                chain_id="L", x=1.5, y=0.0, z=0.0)
    assert AtomMapper._synthetic_names([synthetic])
    assert not AtomMapper._synthetic_names([synthetic, real])
    assert not AtomMapper._synthetic_names([])


@pytest.mark.parametrize("smiles", ["c1ccccc1Cl", "CC(C)Cc1ccc(cc1)C(C)C(=O)O"])
def test_symmetric_and_chlorinated_ligands_still_map_completely(tmp_path, smiles):
    mol = _embedded(smiles)
    reference = _reference(mol, tmp_path)
    pose = _pose_from(mol, tmp_path)
    result = AtomMapper(reference, pose).map_with_status()
    assert result.mapping_status == "complete"
    assert result.matched_count == Chem.RemoveHs(mol).GetNumAtoms()


# ---- review additions (Opus review of PR #476) -------------------------------------------------


def _parsed(smiles, tmp_path, name="ligand.sdf") -> Ligand:
    return LigandParser().parse(_write(_embedded(smiles), tmp_path / name))


def test_rdock_and_gold_pose_readers_mark_the_names_they_generate():
    from dock2md import gold_parser, rdock_parser

    mol = _embedded(PENTANOIC)
    for module in (rdock_parser, gold_parser):
        atoms = module._atoms_from_mol(mol)
        assert atoms and all(atom.name_is_synthetic for atom in atoms), module.__name__


def test_extract_atoms_marks_a_generated_name_but_not_a_real_one():
    from dock2md.rdkit_utils import RDKitTopologyExtractor

    mol = _embedded("CCO")
    atoms = RDKitTopologyExtractor.extract_atoms(mol)
    assert all(atom.name_is_synthetic for atom in atoms)

    named = Chem.Mol(mol)
    for rd_atom in named.GetAtoms():
        rd_atom.SetProp("name", f"A{rd_atom.GetIdx()}")
    atoms = RDKitTopologyExtractor.extract_atoms(named)
    assert not any(atom.name_is_synthetic for atom in atoms)
    assert [atom.name for atom in atoms] == [f"A{i}" for i in range(named.GetNumAtoms())]


def test_the_flag_survives_a_round_trip_through_rdkit(tmp_path):
    import dataclasses

    from dock2md.rdkit_utils import RDKitTopologyExtractor

    ligand = _parsed(PENTANOIC, tmp_path)
    again = RDKitTopologyExtractor.extract_atoms(RDKitTopologyExtractor.to_rdkit(ligand))
    assert all(atom.name_is_synthetic for atom in again)
    assert [atom.name for atom in again] == [atom.name for atom in ligand.atoms]

    real = dataclasses.replace(
        ligand,
        atoms=[dataclasses.replace(a, name=f"Q{a.index}", name_is_synthetic=False) for a in ligand.atoms],
    )
    again = RDKitTopologyExtractor.extract_atoms(RDKitTopologyExtractor.to_rdkit(real))
    assert not any(atom.name_is_synthetic for atom in again)
    assert [atom.name for atom in again] == [f"Q{i + 1}" for i in range(len(again))]


def test_no_name_evidence_is_used_when_one_side_is_real_and_the_other_synthetic(tmp_path):
    import dataclasses

    mol = _embedded(PENTANOIC)
    synthetic_reference = _heavy_first_reference(mol, tmp_path)
    # a reference whose names are real but coincide with the pose's generated `C5` style
    real_reference = dataclasses.replace(
        synthetic_reference,
        atoms=[dataclasses.replace(a, name_is_synthetic=False) for a in synthetic_reference.atoms],
    )
    pose = _pose_from(mol, tmp_path)

    result = AtomMapper(real_reference, pose).map_with_status()

    assert result.mapping_status == "complete"
    assert result.name_evidence_used is False


def test_mapping_result_records_whether_name_evidence_was_used(tmp_path):
    mol = _embedded(PENTANOIC)
    synthetic = AtomMapper(_reference(mol, tmp_path), _pose_from(mol, tmp_path)).map_with_status()
    assert synthetic.name_evidence_used is False
    assert synthetic.ambiguous_pose_names == frozenset()  # the names were unique; the flag is what says they were not used


def test_real_names_keep_name_evidence_used_true():
    names = ["CA", "CB", "NG", "OD"]
    elements = ["C", "C", "N", "O"]

    def atoms(shift):
        return [Atom(index=i, name=names[i], element=elements[i], residue_name="LIG", residue_index=1,
                     chain_id="A", x=i * 1.5 + shift, y=0.0, z=0.0) for i in range(4)]

    ligand = Ligand(filename="ref.sdf", name="ref", rdkit_mol=None, atoms=atoms(0.0),
                    bonds=[(i, i + 1, 1) for i in range(3)], heavy_atom_count=4, total_atom_count=4)
    result = AtomMapper(ligand, DockingPose(pose_number=1, atoms=atoms(0.1))).map_with_status()
    assert result.name_evidence_used is True


def test_map_still_returns_a_complete_mapping_for_synthetic_names(tmp_path):
    mol = _embedded(PENTANOIC)
    mappings = AtomMapper(_reference(mol, tmp_path), _pose_from(mol, tmp_path)).map()
    assert len(mappings) == 7


@pytest.mark.parametrize("smiles", ["OC1C(O)C(O)C(O)C(O)C1O", "C[C@H]1CCCC[C@@H]1C"])
def test_shuffled_symmetric_poses_still_map_completely(tmp_path, smiles):
    import dataclasses
    import random

    mol = _embedded(smiles)
    reference = _heavy_first_reference(mol, tmp_path)
    pose = _pose_from(mol, tmp_path)
    rng = random.Random(3)
    for _ in range(5):
        order = list(pose.atoms)
        rng.shuffle(order)
        shuffled = DockingPose(
            pose_number=1,
            atoms=[dataclasses.replace(a, index=i + 1, name=f"{a.element}{i + 1}") for i, a in enumerate(order)],
        )
        result = AtomMapper(reference, shuffled).map_with_status()
        assert result.mapping_status == "complete"
        assert result.matched_count == len(order)
