"""
Unit tests for `LigandParser`'s PDBQT-native reference-ligand path:
building chemically-real topology from a `.pdbqt` file's embedded
`REMARK SMILES` / `REMARK SMILES IDX` annotations (never from
geometry-based bond-order inference).

`toy_ligand.pdbqt` is a small, programmatically-generated (not
hand-typed) acetic-acid fixture -- 4 heavy atoms, an identity
SMILES-IDX mapping -- chosen for fast, easily hand-verified coverage
of the mechanism itself. Broader real-dataset validation (1,557/1,557
real matched compounds, zero failures) is reported separately, not
duplicated here as a slow test.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from dock2md.exceptions import FileParsingError
from dock2md.parser import LigandParser
from dock2md.utils import ChemistryBasis

FIXTURES_DIR = Path(__file__).parent.parent / "fixtures" / "pdbqt_reference"


def test_pdbqt_reference_parses_via_embedded_smiles():
    ligand = LigandParser().parse(FIXTURES_DIR / "toy_ligand.pdbqt")

    assert ligand.rdkit_mol is not None
    assert ligand.heavy_atom_count == 4
    assert ligand.formal_charge == 0


def test_pdbqt_reference_heavy_atom_coordinates_match_file_exactly():
    ligand = LigandParser().parse(FIXTURES_DIR / "toy_ligand.pdbqt")

    heavy_atoms = [a for a in ligand.atoms if a.element != "H"]
    assert len(heavy_atoms) == 4

    expected = [
        (-0.934, -0.060, -0.230),
        (0.494, 0.279, 0.047),
        (1.033, 1.357, -0.136),
        (1.181, -0.764, 0.546),
    ]
    for atom, (x, y, z) in zip(heavy_atoms, expected):
        assert atom.x == pytest.approx(x, abs=1e-3)
        assert atom.y == pytest.approx(y, abs=1e-3)
        assert atom.z == pytest.approx(z, abs=1e-3)


def test_pdbqt_reference_bond_orders_from_smiles_not_inferred():
    ligand = LigandParser().parse(FIXTURES_DIR / "toy_ligand.pdbqt")

    # Acetic acid CC(=O)O: C1-C2 single, C2=O3 double, C2-O4 single.
    heavy_bonds = {(b[0], b[1]): b[2] for b in ligand.bonds if b[0] <= 4 and b[1] <= 4}
    assert heavy_bonds.get((1, 2)) == 1
    assert heavy_bonds.get((2, 3)) == 2
    assert heavy_bonds.get((2, 4)) == 1


def test_pdbqt_reference_hydrogens_added_and_placed_non_degenerate():
    ligand = LigandParser().parse(FIXTURES_DIR / "toy_ligand.pdbqt")

    hydrogens = [a for a in ligand.atoms if a.element == "H"]
    assert len(hydrogens) == 4  # acetic acid: CH3 (3) + carboxylic OH (1)
    for atom in hydrogens:
        assert (abs(atom.x), abs(atom.y), abs(atom.z)) != (0.0, 0.0, 0.0)


def test_pdbqt_reference_missing_smiles_raises(tmp_path):
    bad_file = tmp_path / "no_smiles.pdbqt"
    bad_file.write_text(
        "ROOT\n"
        "ATOM      1  C   LIG L   1       0.000   0.000   0.000  1.00  0.00     0.000 C\n"
        "ENDROOT\n"
        "TORSDOF 0\n",
        encoding="utf-8",
    )

    with pytest.raises(FileParsingError):
        LigandParser().parse(bad_file)


def test_pdbqt_reference_unparseable_smiles_raises(tmp_path):
    bad_file = tmp_path / "bad_smiles.pdbqt"
    bad_file.write_text(
        "REMARK SMILES not_a_valid_smiles(((\n"
        "REMARK SMILES IDX 1 1\n"
        "ROOT\n"
        "ATOM      1  C   LIG L   1       0.000   0.000   0.000  1.00  0.00     0.000 C\n"
        "ENDROOT\n"
        "TORSDOF 0\n",
        encoding="utf-8",
    )

    with pytest.raises(FileParsingError):
        LigandParser().parse(bad_file)


def test_pdbqt_reference_missing_idx_raises(tmp_path):
    bad_file = tmp_path / "no_idx.pdbqt"
    bad_file.write_text(
        "REMARK SMILES CC(=O)O\n"
        "ROOT\n"
        "ATOM      1  C   LIG L   1       0.000   0.000   0.000  1.00  0.00     0.000 C\n"
        "ATOM      2  C   LIG L   1       1.500   0.000   0.000  1.00  0.00     0.000 C\n"
        "ATOM      3  O   LIG L   1       2.000   1.000   0.000  1.00  0.00     0.000 OA\n"
        "ATOM      4  O   LIG L   1       2.000  -1.000   0.000  1.00  0.00     0.000 OA\n"
        "ENDROOT\n"
        "TORSDOF 1\n",
        encoding="utf-8",
    )

    with pytest.raises(FileParsingError):
        LigandParser().parse(bad_file)


def test_pdbqt_reference_idx_atom_count_mismatch_raises(tmp_path):
    # SMILES has 4 heavy atoms but IDX only maps 3 -- refuse to guess.
    bad_file = tmp_path / "idx_mismatch.pdbqt"
    bad_file.write_text(
        "REMARK SMILES CC(=O)O\n"
        "REMARK SMILES IDX 1 1 2 2 3 3\n"
        "ROOT\n"
        "ATOM      1  C   LIG L   1       0.000   0.000   0.000  1.00  0.00     0.000 C\n"
        "ATOM      2  C   LIG L   1       1.500   0.000   0.000  1.00  0.00     0.000 C\n"
        "ATOM      3  O   LIG L   1       2.000   1.000   0.000  1.00  0.00     0.000 OA\n"
        "ATOM      4  O   LIG L   1       2.000  -1.000   0.000  1.00  0.00     0.000 OA\n"
        "ENDROOT\n"
        "TORSDOF 1\n",
        encoding="utf-8",
    )

    with pytest.raises(FileParsingError):
        LigandParser().parse(bad_file)


def test_pdbqt_reference_idx_serial_not_covered_raises(tmp_path):
    # IDX omits heavy-atom serial 4 entirely -- refuse to guess.
    bad_file = tmp_path / "idx_gap.pdbqt"
    bad_file.write_text(
        "REMARK SMILES CC(=O)O\n"
        "REMARK SMILES IDX 1 1 2 2 3 3 4 5\n"
        "ROOT\n"
        "ATOM      1  C   LIG L   1       0.000   0.000   0.000  1.00  0.00     0.000 C\n"
        "ATOM      2  C   LIG L   1       1.500   0.000   0.000  1.00  0.00     0.000 C\n"
        "ATOM      3  O   LIG L   1       2.000   1.000   0.000  1.00  0.00     0.000 OA\n"
        "ATOM      4  O   LIG L   1       2.000  -1.000   0.000  1.00  0.00     0.000 OA\n"
        "ENDROOT\n"
        "TORSDOF 1\n",
        encoding="utf-8",
    )

    with pytest.raises(FileParsingError):
        LigandParser().parse(bad_file)


def test_pdbqt_reference_idx_non_bijective_smiles_side_raises(tmp_path):
    # Two different pdbqt heavy-atom serials (1 and 2) both claim
    # smiles_idx 1 -- same pair count as heavy atoms (4), so the
    # atom-count check alone would not catch this; only an explicit
    # bijection check does. Refuse to guess which one is correct.
    bad_file = tmp_path / "idx_non_bijective.pdbqt"
    bad_file.write_text(
        "REMARK SMILES CC(=O)O\n"
        "REMARK SMILES IDX 1 1 1 2 3 3 4 4\n"
        "ROOT\n"
        "ATOM      1  C   LIG L   1       0.000   0.000   0.000  1.00  0.00     0.000 C\n"
        "ATOM      2  C   LIG L   1       1.500   0.000   0.000  1.00  0.00     0.000 C\n"
        "ATOM      3  O   LIG L   1       2.000   1.000   0.000  1.00  0.00     0.000 OA\n"
        "ATOM      4  O   LIG L   1       2.000  -1.000   0.000  1.00  0.00     0.000 OA\n"
        "ENDROOT\n"
        "TORSDOF 1\n",
        encoding="utf-8",
    )

    with pytest.raises(FileParsingError):
        LigandParser().parse(bad_file)


def test_pdbqt_extension_now_accepted_by_ligand_parser():
    from dock2md.constants import PDBQT_EXTENSION
    assert PDBQT_EXTENSION in LigandParser.SUPPORTED_EXTENSIONS


def test_chemistry_basis_enum_has_pdbqt_embedded_smiles_value():
    assert ChemistryBasis.PDBQT_EMBEDDED_SMILES.value == "pdbqt_embedded_smiles"
