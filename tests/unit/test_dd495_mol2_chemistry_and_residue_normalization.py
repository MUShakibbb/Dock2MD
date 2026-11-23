"""
DD-495 (#599, #600): Tripos MOL2 parsing must normalize substructure names to a
single `LIG` residue, preserve `@<TRIPOS>UNITY_ATOM_ATTR` formal charges,
localize SYBYL `O.co2` aromatic carboxylate bonds, and align
`load_reference_chemistry` with `LigandParser`.
"""

from __future__ import annotations

import shutil
from pathlib import Path

import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from dock2md.chemistry import CoordinateTransfer, HydrogenOptimizer
from dock2md.exceptions import CoordinateTransferError, FileParsingError
from dock2md.ligand_chemistry_restoration import (
    LigandDetectionError,
    detect_ligand_residue,
    load_reference_chemistry,
)
from dock2md.models import Atom, AtomMapping, Protein
from dock2md.parser import LigandParser
from dock2md.rdkit_utils import RDKitTopologyExtractor
from dock2md.writer import ComplexWriter

_MULTI_SUBSTRUCTURE_MOL2 = """\
@<TRIPOS>MOLECULE
SPLIT_LIG
 4 3 2 0 0
SMALL
NO_CHARGES

@<TRIPOS>ATOM
      1 C1          1.0000    0.0000    0.0000 C.3     1  SUB1       0.0000
      2 C2          2.5000    0.0000    0.0000 C.2     1  SUB1       0.0000
      3 O1          3.1000    1.1000    0.0000 O.2     2  TRP2       0.0000
      4 O2          3.1000   -1.1000    0.0000 O.3     2  TRP2       0.0000
@<TRIPOS>BOND
     1     1     2    1
     2     2     3    2
     3     2     4    1
"""


_PYRIDINIUM_CARBOXYLATE_UNITY_MOL2 = """\
@<TRIPOS>MOLECULE
PYR_ZWIT
 14 14 1 0 0
SMALL
GASTEIGER

@<TRIPOS>ATOM
      1 C1          1.2100    0.0000    0.0000 C.ar    1  UNL1       0.0000
      2 C2          0.6050    1.0480    0.0000 C.ar    1  UNL1       0.0000
      3 N1         -0.6050    1.0480    0.0000 N.ar    1  UNL1       1.0000
      4 C3         -1.2100    0.0000    0.0000 C.ar    1  UNL1       0.0000
      5 C4         -0.6050   -1.0480    0.0000 C.ar    1  UNL1       0.0000
      6 C5          0.6050   -1.0480    0.0000 C.ar    1  UNL1       0.0000
      7 C6         -1.3500    2.3200    0.2500 C.3     1  UNL1       0.0000
      8 C7          2.7100    0.0000    0.1500 C.2     1  UNL1       0.0000
      9 O1          3.3300    1.0800    0.4500 O.co2   1  UNL1       0.0000
     10 O2          3.3300   -1.0800   -0.2500 O.co2   1  UNL1      -1.0000
     11 H1          1.0800    1.9500    0.0000 H       1  UNL1       0.0000
     12 H2         -2.2800    0.0000    0.0000 H       1  UNL1       0.0000
     13 H3         -1.0800   -1.9500    0.0000 H       1  UNL1       0.0000
     14 H4          1.0800   -1.9500    0.0000 H       1  UNL1       0.0000
@<TRIPOS>UNITY_ATOM_ATTR
3 1
charge 1
10 1
charge -1
@<TRIPOS>BOND
     1     1     2   ar
     2     2     3   ar
     3     3     4   ar
     4     4     5   ar
     5     5     6   ar
     6     6     1   ar
     7     3     7    1
     8     1     8    1
     9     8     9   ar
    10     8    10   ar
    11     2    11    1
    12     4    12    1
    13     5    13    1
    14     6    14    1
"""


_DIANION_PHOSPHATE_UNITY_MOL2 = """\
@<TRIPOS>MOLECULE
METHYL_PHOSPHATE_2_MINUS
 9 8 1 0 0
SMALL
GASTEIGER

@<TRIPOS>ATOM
      1 C1         -2.2000    0.0000    0.0000 C.3     1  UNL1       0.0000
      2 O1         -0.8000    0.0000    0.0000 O.3     1  UNL1       0.0000
      3 P1          0.7000    0.0000    0.0000 P.3     1  UNL1       0.0000
      4 O2          1.3000    1.3000    0.0000 O.2     1  UNL1       0.0000
      5 O3          1.3000   -1.3000    0.2000 O.co2   1  UNL1      -1.0000
      6 O4          1.3000    0.0000   -1.3000 O.co2   1  UNL1      -1.0000
      7 H1         -2.5500    0.9000    0.4000 H       1  UNL1       0.0000
      8 H2         -2.5500   -0.9000    0.4000 H       1  UNL1       0.0000
      9 H3         -2.5500    0.0000   -1.0000 H       1  UNL1       0.0000
@<TRIPOS>UNITY_ATOM_ATTR
5 1
charge -1
6 1
charge -1
@<TRIPOS>BOND
     1     1     2    1
     2     2     3    1
     3     3     4    2
     4     3     5    1
     5     3     6    1
     6     1     7    1
     7     1     8    1
     8     1     9    1
"""


_CARBOXYLATE_SYBYL_NO_UNITY_MOL2 = """\
@<TRIPOS>MOLECULE
ACETATE
 7 6 1 0 0
SMALL
NO_CHARGES

@<TRIPOS>ATOM
      1 C1         -1.5000    0.0000    0.0000 C.3     1  ACE        0.0000
      2 C2          0.0000    0.0000    0.1000 C.2     1  ACE        0.0000
      3 O1          0.6500    1.0500    0.2000 O.co2   1  ACE        0.0000
      4 O2          0.6500   -1.0500   -0.1000 O.co2   1  ACE        0.0000
      5 H1         -1.9000    0.9000    0.4000 H       1  ACE        0.0000
      6 H2         -1.9000   -0.9000    0.4000 H       1  ACE        0.0000
      7 H3         -1.9000    0.0000   -1.0000 H       1  ACE        0.0000
@<TRIPOS>BOND
     1     1     2    1
     2     2     3   ar
     3     2     4   ar
     4     1     5    1
     5     1     6    1
     6     1     7    1
"""


def test_parse_mol2_normalizes_multi_substructure_residues_to_lig(tmp_path: Path):
    """Issue #599: multi-substructure MOL2 files must collapse to a single LIG residue."""
    mol2_path = tmp_path / "split.mol2"
    mol2_path.write_text(_MULTI_SUBSTRUCTURE_MOL2, encoding="utf-8")

    ligand = LigandParser().parse(mol2_path)
    assert {(a.residue_name, a.residue_index, a.chain_id) for a in ligand.atoms} == {("LIG", 1, "L")}

    protein = Protein(
        filename="rec.pdb",
        atoms=[Atom(
            index=1, name="CA", element="C", residue_name="ALA", residue_index=1,
            chain_id="A", x=20.0, y=20.0, z=20.0, record_type="ATOM",
        )],
        pdb_lines=["ATOM      1  CA  ALA A   1      20.000  20.000  20.000  1.00  0.00           C\n"],
        chain_ids=["A"],
        segment_count=1,
    )
    lig_mol = RDKitTopologyExtractor.to_rdkit(ligand)
    ligand.rdkit_mol = lig_mol
    pdb_out = ComplexWriter(tmp_path, overwrite=True).write(protein, ligand, "split", 1).output_file
    assert detect_ligand_residue(pdb_out) == ("LIG", "L", 1)


def test_parse_mol2_and_reference_reader_preserve_unity_charges_and_oco2(tmp_path: Path):
    """Issue #600: UNITY_ATOM_ATTR formal charges and O.co2 ar resonance localize cleanly."""
    mol2_path = tmp_path / "zwit.mol2"
    mol2_path.write_text(_PYRIDINIUM_CARBOXYLATE_UNITY_MOL2, encoding="utf-8")

    ligand = LigandParser().parse(mol2_path)
    assert ligand.formal_charge == 0
    assert ligand.atoms[2].charge == pytest.approx(1.0)
    assert ligand.atoms[9].charge == pytest.approx(-1.0)
    bond_orders = {(min(u, v), max(u, v)): o for u, v, o in ligand.bonds}
    assert {bond_orders[(8, 9)], bond_orders[(8, 10)]} == {1, 2}

    rd_mol = RDKitTopologyExtractor.to_rdkit(ligand)
    assert Chem.GetFormalCharge(rd_mol) == 0
    assert rd_mol.GetAtomWithIdx(2).GetFormalCharge() == 1
    assert rd_mol.GetAtomWithIdx(9).GetFormalCharge() == -1

    ref_mol = load_reference_chemistry(mol2_path)
    assert Chem.GetFormalCharge(ref_mol) == 0
    assert ref_mol.GetAtomWithIdx(2).GetFormalCharge() == 1
    assert ref_mol.GetAtomWithIdx(9).GetFormalCharge() == -1
    assert Chem.MolToInchi(rd_mol) == Chem.MolToInchi(ref_mol)


def test_dianion_unity_atom_attr_is_not_silently_neutralized(tmp_path: Path):
    """Regression: Chem.MolFromMol2File turned UNITY -1 O.co2 atoms into neutral -OH/O(1)."""
    mol2_path = tmp_path / "dianion.mol2"
    mol2_path.write_text(_DIANION_PHOSPHATE_UNITY_MOL2, encoding="utf-8")

    ligand = LigandParser().parse(mol2_path)
    assert ligand.formal_charge == -2
    assert ligand.atoms[4].charge == pytest.approx(-1.0)
    assert ligand.atoms[5].charge == pytest.approx(-1.0)

    ref_mol = load_reference_chemistry(mol2_path)
    assert Chem.GetFormalCharge(ref_mol) == -2
    assert all(a.GetNumImplicitHs() == 0 for a in ref_mol.GetAtoms())


def test_sybyl_oco2_without_unity_attr_localizes_deterministically(tmp_path: Path):
    mol2_path = tmp_path / "acetate.mol2"
    mol2_path.write_text(_CARBOXYLATE_SYBYL_NO_UNITY_MOL2, encoding="utf-8")

    ligand = LigandParser().parse(mol2_path)
    assert ligand.formal_charge == -1
    rd_mol = RDKitTopologyExtractor.to_rdkit(ligand)
    assert Chem.GetFormalCharge(rd_mol) == -1
    assert Chem.MolToInchi(load_reference_chemistry(mol2_path)) == Chem.MolToInchi(rd_mol)


@pytest.mark.skipif(shutil.which("obabel") is None, reason="Open Babel needed to export pyridinium MOL2")
def test_obabel_pyridinium_coordinate_transfer_and_stereo_roundtrip(tmp_path: Path):
    mol = Chem.AddHs(Chem.MolFromSmiles("C[C@@H](C(=O)O)[n+]1ccccc1"))
    assert AllChem.EmbedMolecule(mol, randomSeed=5) == 0
    sdf_path = tmp_path / "pyr.sdf"
    writer = Chem.SDWriter(str(sdf_path))
    writer.write(mol)
    writer.close()

    mol2_path = tmp_path / "pyr.mol2"
    import subprocess
    subprocess.run(["obabel", str(sdf_path), "-O", str(mol2_path)], check=True, capture_output=True)

    ref = LigandParser().parse(mol2_path)
    assert ref.formal_charge == 1
    mappings = [
        AtomMapping(reference_atom=atom, docking_atom=Atom(
            index=atom.index, name=atom.name, element=atom.element,
            residue_name="LIG", residue_index=1, chain_id="L",
            x=atom.x, y=atom.y, z=atom.z,
        ))
        for atom in ref.atoms if atom.element.upper() != "H"
    ]
    rebuilt = HydrogenOptimizer(CoordinateTransfer(ref, mappings).transfer()).optimize()
    assert rebuilt.rdkit_mol is not None
    assert Chem.MolToInchi(rebuilt.rdkit_mol) == Chem.MolToInchi(mol)


def test_dummy_du_atom_in_mol2_raises_file_parsing_error_not_runtime_error(tmp_path: Path):
    du_mol2 = """\
@<TRIPOS>MOLECULE
DUMMY
 2 1 0 0 0
SMALL
NO_CHARGES

@<TRIPOS>ATOM
      1 *           0.0000    0.0000    0.0000 Du      1  UNL1       0.0000
      2 C1          1.5000    0.0000    0.0000 C.3     1  UNL1       0.0000
@<TRIPOS>BOND
     1     1     2    1
"""
    p = tmp_path / "du.mol2"
    p.write_text(du_mol2, encoding="utf-8")
    ligand = LigandParser().parse(p)
    with pytest.raises(FileParsingError, match="construct ligand topology"):
        RDKitTopologyExtractor.to_rdkit(ligand)
    with pytest.raises(LigandDetectionError):
        load_reference_chemistry(p)


def test_zero_coord_mol2_reference_raises_typed_error_not_runtime_error(tmp_path: Path):
    # A 3-connected chiral stereocentre (e.g. sulfoxide or boronate like XR3) at
    # all-zero coordinates triggers RDKit's "Cannot normalize a zero length vector"
    # in Chem.AssignStereochemistryFrom3D unless caught by DD-495 guards.
    zero_mol2 = """\
@<TRIPOS>MOLECULE
ZERO_XR3
 4 3 0 0 0
SMALL
GASTEIGER

@<TRIPOS>ATOM
      1 S1          0.0000    0.0000    0.0000 S.o     1  UNL1        0.0000
      2 O1          0.0000    0.0000    0.0000 O.2     1  UNL1        0.0000
      3 C1          0.0000    0.0000    0.0000 C.3     1  UNL1        0.0000
      4 N1          0.0000    0.0000    0.0000 N.3     1  UNL1        0.0000
@<TRIPOS>UNITY_ATOM_ATTR
@<TRIPOS>BOND
     1     1     2    2
     2     1     3    1
     3     1     4    1
"""
    p = tmp_path / "zero.mol2"
    p.write_text(zero_mol2, encoding="utf-8")
    with pytest.raises(LigandDetectionError, match="two-dimensional coordinates"):
        load_reference_chemistry(p)

    ref = LigandParser().parse(p)
    coords = [
        (0.0, 0.0, 0.0),
        (1.5, 0.0, 0.0),
        (-0.5, 1.3, 0.0),
        (-0.5, -0.7, 1.1),
    ]
    mappings = [
        AtomMapping(reference_atom=atom, docking_atom=Atom(
            index=atom.index, name=atom.name, element=atom.element,
            residue_name="LIG", residue_index=1, chain_id="L",
            x=coords[i][0], y=coords[i][1], z=coords[i][2],
        ))
        for i, atom in enumerate(ref.atoms)
    ]
    with pytest.raises(CoordinateTransferError, match="degenerate 3D coordinates"):
        CoordinateTransfer(ref, mappings).transfer()
