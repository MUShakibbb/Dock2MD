"""
Unit tests for candidate_eligibility.py -- the ELIGIBILITY stage
between DISCOVER and SELECT.

Real-world motivation (DHODH top-20% benchmark): --top-percent must
never rank a compound that has no resolvable reference-chemistry
source, since it could never proceed past reconstruction. These tests
prove eligibility is decided correctly, per compound identity (not
per pose), before any score-selection ranking happens.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from dock2md.candidate_eligibility import (
    ELIGIBLE_EXPLICIT_LIGAND,
    ELIGIBLE_LIGAND_DIRECTORY,
    ELIGIBLE_NO_REFERENCE_REQUIRED,
    ELIGIBLE_PUBCHEM_CID,
    INELIGIBLE_NO_REFERENCE_MATCH,
    resolve_candidate_eligibility,
)
from dock2md.docking_scores import DockingScoreRecord
from dock2md.models import DockingScore, ScoreDirection
from dock2md.parser import DirectoryMatcher


def _record(identifier: str, pose: int, score: float, docking_file: Path) -> DockingScoreRecord:
    return DockingScoreRecord(
        identifier=identifier, docking_file=docking_file,
        pose=pose,
        score=DockingScore(
            engine="vina", name="vina_affinity", value=score,
            direction=ScoreDirection.LOWER_IS_BETTER, units="kcal/mol",
        ),
        score_source="pdbqt",
    )


def test_explicit_ligand_makes_every_candidate_eligible(tmp_path):
    records = [
        _record("compound_a", 1, -8.0, tmp_path / "compound_a_out.pdbqt"),
        _record("compound_a", 2, -7.0, tmp_path / "compound_a_out.pdbqt"),
    ]

    results = resolve_candidate_eligibility(
        records, directory_matcher=None, explicit_ligand=tmp_path / "explicit.sdf",
    )

    assert all(r.eligible for r in results)
    assert all(r.reason == ELIGIBLE_EXPLICIT_LIGAND for r in results)


def test_no_reference_mechanism_configured_makes_every_candidate_eligible(tmp_path):
    records = [_record("compound_a", 1, -8.0, tmp_path / "compound_a_out.pdbqt")]

    results = resolve_candidate_eligibility(records, directory_matcher=None, explicit_ligand=None)

    assert results[0].eligible
    assert results[0].reason == ELIGIBLE_NO_REFERENCE_REQUIRED


def test_directory_matcher_marks_matched_compound_eligible(tmp_path):
    ligand_dir = tmp_path / "Ligands"
    ligand_dir.mkdir()
    (ligand_dir / "rank_1_Mol_0.sdf").write_text("dummy", encoding="utf-8")

    dock_file = tmp_path / "rank_1_Mol_0_out.pdbqt"
    records = [_record("rank_1_Mol_0", 1, -8.0, dock_file)]

    matcher = DirectoryMatcher(ligand_dir)
    results = resolve_candidate_eligibility(records, directory_matcher=matcher, explicit_ligand=None)

    assert results[0].eligible
    assert results[0].reason == ELIGIBLE_LIGAND_DIRECTORY
    assert results[0].reference_ligand == ligand_dir / "rank_1_Mol_0.sdf"


def test_directory_matcher_marks_unmatched_compound_ineligible(tmp_path):
    ligand_dir = tmp_path / "Ligands"
    ligand_dir.mkdir()
    # No matching ligand file for this compound.

    dock_file = tmp_path / "rank_2_Mol_1_out.pdbqt"
    records = [_record("rank_2_Mol_1", 1, -8.0, dock_file)]

    matcher = DirectoryMatcher(ligand_dir)
    results = resolve_candidate_eligibility(records, directory_matcher=matcher, explicit_ligand=None)

    assert not results[0].eligible
    assert results[0].reason == INELIGIBLE_NO_REFERENCE_MATCH
    assert results[0].reference_ligand is None


def test_eligibility_decided_once_per_identity_not_per_pose(tmp_path):
    ligand_dir = tmp_path / "Ligands"
    ligand_dir.mkdir()
    (ligand_dir / "compound_a.sdf").write_text("dummy", encoding="utf-8")

    dock_file = tmp_path / "compound_a_out.pdbqt"
    records = [
        _record("compound_a", 1, -8.0, dock_file),
        _record("compound_a", 2, -7.5, dock_file),
        _record("compound_a", 3, -7.0, dock_file),
    ]

    matcher = DirectoryMatcher(ligand_dir)
    results = resolve_candidate_eligibility(records, directory_matcher=matcher, explicit_ligand=None)

    assert len(results) == 3
    assert all(r.eligible for r in results)
    assert all(r.reason == ELIGIBLE_LIGAND_DIRECTORY for r in results)


def test_pubchem_explicit_marker_makes_unmatched_compound_eligible(tmp_path):
    ligand_dir = tmp_path / "Ligands"
    ligand_dir.mkdir()
    # No local ligand match -- must fall through to the PubChem check.

    dock_file = tmp_path / "CID_3152_out.pdbqt"
    records = [_record("3152", 1, -8.0, dock_file)]

    matcher = DirectoryMatcher(ligand_dir)
    results = resolve_candidate_eligibility(
        records, directory_matcher=matcher, explicit_ligand=None, fetch_pubchem=True,
    )

    assert results[0].eligible
    assert results[0].reason == ELIGIBLE_PUBCHEM_CID


def test_bare_numeric_filename_not_eligible_under_fetch_pubchem_alone(tmp_path):
    ligand_dir = tmp_path / "Ligands"
    ligand_dir.mkdir()

    dock_file = tmp_path / "1771653_out.pdbqt"
    records = [_record("1771653", 1, -8.0, dock_file)]

    matcher = DirectoryMatcher(ligand_dir)
    results = resolve_candidate_eligibility(
        records, directory_matcher=matcher, explicit_ligand=None, fetch_pubchem=True,
    )

    # --fetch-pubchem alone requires an explicit marker -- a bare
    # numeric filename is never treated as a CID under this flag.
    assert not results[0].eligible
    assert results[0].reason == INELIGIBLE_NO_REFERENCE_MATCH


def test_bare_numeric_filename_eligible_under_identifier_source_pubchem(tmp_path):
    ligand_dir = tmp_path / "Ligands"
    ligand_dir.mkdir()

    dock_file = tmp_path / "1771653_out.pdbqt"
    records = [_record("1771653", 1, -8.0, dock_file)]

    matcher = DirectoryMatcher(ligand_dir)
    results = resolve_candidate_eligibility(
        records, directory_matcher=matcher, explicit_ligand=None,
        identifier_source="pubchem",
    )

    assert results[0].eligible
    assert results[0].reason == ELIGIBLE_PUBCHEM_CID


def test_mixed_eligible_and_ineligible_population(tmp_path):
    ligand_dir = tmp_path / "Ligands"
    ligand_dir.mkdir()
    (ligand_dir / "rank_1_Mol_0.sdf").write_text("dummy", encoding="utf-8")

    records = [
        _record("rank_1_Mol_0", 1, -10.0, tmp_path / "rank_1_Mol_0_out.pdbqt"),
        _record("rank_2_Mol_1", 1, -9.0, tmp_path / "rank_2_Mol_1_out.pdbqt"),
    ]

    matcher = DirectoryMatcher(ligand_dir)
    results = resolve_candidate_eligibility(records, directory_matcher=matcher, explicit_ligand=None)

    eligible = [r for r in results if r.eligible]
    ineligible = [r for r in results if not r.eligible]
    assert len(eligible) == 1
    assert len(ineligible) == 1
    assert eligible[0].record.identifier == "rank_1_Mol_0"
    assert ineligible[0].record.identifier == "rank_2_Mol_1"
