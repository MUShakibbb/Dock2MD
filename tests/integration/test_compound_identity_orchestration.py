"""
Integration test: a realistic dataset-native compound identifier
(e.g. 'rank_1_Mol_0') flows unmodified through the full real pipeline
-- docking/reference-ligand matching, interactions.csv, fingerprints.csv,
and screen's screening.csv -- using the real CID 3152 fixture (real
PLIP, never mocked) copied under a dataset-native filename pair.

This is identity/orchestration coverage, not a new chemistry result:
the underlying compound/PLIP behavior is the already-established CID
3152 baseline; only the identifier strings differ from the other
CID-3152-based tests.
"""

from __future__ import annotations

import csv
import shutil

from dock2md.fingerprint_dataset import build_fingerprints, read_interaction_rows, read_summary_rows
from dock2md.interactions_engine import InteractionsEngine
from dock2md.screen_engine import ScreenEngine
from dock2md.utils import InteractionsConfig, ScreenConfig


def _stage_dataset_native_fixture(cid3152_docking, cid3152_ligand, docking_dir, ligand_dir):
    docking_dir.mkdir(parents=True, exist_ok=True)
    ligand_dir.mkdir(parents=True, exist_ok=True)
    shutil.copy2(cid3152_docking, docking_dir / "rank_1_Mol_0_out.pdbqt")
    shutil.copy2(cid3152_ligand, ligand_dir / "rank_1_Mol_0.sdf")


def test_realistic_string_identifier_through_interactions_and_fingerprints(
    cid3152_receptor, cid3152_docking, cid3152_ligand, tmp_path,
):
    docking_dir = tmp_path / "docking_results"
    ligand_dir = tmp_path / "Ligands"
    _stage_dataset_native_fixture(cid3152_docking, cid3152_ligand, docking_dir, ligand_dir)

    interactions_csv = tmp_path / "interactions.csv"
    InteractionsEngine(InteractionsConfig(
        receptor=cid3152_receptor,
        docking=docking_dir,
        csv_output=interactions_csv,
        ligand_dir=ligand_dir,
        poses="1",
    )).run()

    interaction_rows = read_interaction_rows(interactions_csv)
    assert interaction_rows
    assert all(row["identifier"] == "rank_1_Mol_0" for row in interaction_rows)
    assert len(interaction_rows) == 12  # established CID 3152 breakdown, unchanged

    summary_csv = tmp_path / "interactions.summary.csv"
    summary_rows = read_summary_rows(summary_csv)
    assert all(row["identifier"] == "rank_1_Mol_0" for row in summary_rows)

    fingerprints, failed = build_fingerprints(interaction_rows, summary_rows)
    assert not failed
    assert len(fingerprints) == 1
    assert fingerprints[0].identifier == "rank_1_Mol_0"
    assert fingerprints[0].feature_count == 8  # established CID 3152 fingerprint, unchanged


def test_realistic_string_identifier_through_screen(
    cid3152_receptor, cid3152_docking, cid3152_ligand, tmp_path,
):
    docking_dir = tmp_path / "docking_results"
    ligand_dir = tmp_path / "Ligands"
    _stage_dataset_native_fixture(cid3152_docking, cid3152_ligand, docking_dir, ligand_dir)

    out_dir = tmp_path / "out"
    ScreenEngine(ScreenConfig(
        receptor=cid3152_receptor,
        docking=docking_dir,
        output_directory=out_dir,
        ligand_dir=ligand_dir,
        reference_id="rank_1_Mol_0",
        reference_pose=1,
        poses="1",
    )).run()

    with (out_dir / "screening.csv").open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))

    assert len(rows) == 1
    assert rows[0]["identifier"] == "rank_1_Mol_0"
    assert rows[0]["reference_identifier"] == "rank_1_Mol_0"
    assert rows[0]["jaccard_similarity"] == "1.0"
