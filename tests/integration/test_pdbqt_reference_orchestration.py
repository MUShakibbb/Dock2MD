"""
Integration coverage for the PDBQT-native, embedded-SMILES reference-
ligand chemistry path through the real `InteractionsEngine` (real
reconstruction, real PLIP -- never mocked).

Uses the small, programmatically-generated `toy_ligand.pdbqt` /
`toy_ligand_out.pdbqt` fixture pair (acetic acid, 4 heavy atoms)
against the real, already-committed CID 3152 receptor fixture. The
purpose here is mechanism verification (does the pipeline run
end-to-end, is `chemistry_basis` correctly distinguished, are
docking-pose heavy-atom coordinates preserved exactly) -- not a claim
about this specific small molecule's biology.
"""

from __future__ import annotations

import csv

import pytest

from dock2md.interactions_engine import InteractionsEngine
from dock2md.utils import InteractionsConfig

TOY_LIGAND_HEAVY_COORDS = [
    (2.0 - 0.934, 1.0 - 0.060, 0.5 - 0.230),
    (2.0 + 0.494, 1.0 + 0.279, 0.5 + 0.047),
    (2.0 + 1.033, 1.0 + 1.357, 0.5 - 0.136),
    (2.0 + 1.181, 1.0 - 0.764, 0.5 + 0.546),
]


def test_pdbqt_reference_reconstruction_reports_pdbqt_embedded_smiles_basis(
    cid3152_receptor, tmp_path, request,
):
    fixtures_dir = request.path.parent.parent / "fixtures" / "pdbqt_reference"
    docking_file = fixtures_dir / "toy_ligand_out.pdbqt"
    ligand_file = fixtures_dir / "toy_ligand.pdbqt"

    csv_output = tmp_path / "interactions.csv"
    InteractionsEngine(InteractionsConfig(
        receptor=cid3152_receptor,
        docking=docking_file,
        ligand=ligand_file,
        csv_output=csv_output,
        poses="1",
    )).run()

    summary_csv = tmp_path / "interactions.summary.csv"
    with summary_csv.open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))

    assert len(rows) == 1
    # "zero_interactions" is an accepted, non-error outcome (this toy
    # molecule's coordinates aren't placed to guarantee a real contact
    # with the receptor) -- the point here is that reconstruction/PLIP/
    # normalization all ran without failing, and provenance is correct.
    assert rows[0]["status"] in ("ok", "zero_interactions")
    assert rows[0]["chemistry_basis"] == "pdbqt_embedded_smiles"


def test_pdbqt_reference_preserves_docking_pose_heavy_atom_coordinates_exactly(
    cid3152_receptor, tmp_path, request,
):
    fixtures_dir = request.path.parent.parent / "fixtures" / "pdbqt_reference"
    docking_file = fixtures_dir / "toy_ligand_out.pdbqt"
    ligand_file = fixtures_dir / "toy_ligand.pdbqt"

    csv_output = tmp_path / "interactions.csv"
    complexes_dir = tmp_path / "complexes"
    InteractionsEngine(InteractionsConfig(
        receptor=cid3152_receptor,
        docking=docking_file,
        ligand=ligand_file,
        csv_output=csv_output,
        poses="1",
        keep_complexes=complexes_dir,
    )).run()

    complex_files = list(complexes_dir.glob("*_complex.pdb"))
    assert len(complex_files) == 1

    heavy_lines = [
        line for line in complex_files[0].read_text().splitlines()
        if line.startswith("HETATM") and line[76:78].strip() != "H"
    ]
    assert len(heavy_lines) == 4

    for line, (ex, ey, ez) in zip(heavy_lines, TOY_LIGAND_HEAVY_COORDS):
        x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
        assert x == pytest.approx(ex, abs=1e-3)
        assert y == pytest.approx(ey, abs=1e-3)
        assert z == pytest.approx(ez, abs=1e-3)


def test_sdf_reference_still_reports_reference_chemistry_basis_unchanged(
    cid3152_receptor, cid3152_docking, cid3152_ligand, tmp_path,
):
    csv_output = tmp_path / "interactions.csv"
    InteractionsEngine(InteractionsConfig(
        receptor=cid3152_receptor,
        docking=cid3152_docking,
        ligand=cid3152_ligand,
        csv_output=csv_output,
        poses="1",
    )).run()

    summary_csv = tmp_path / "interactions.summary.csv"
    with summary_csv.open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))

    assert rows[0]["chemistry_basis"] == "reference_chemistry"
