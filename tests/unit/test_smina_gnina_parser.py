"""
Unit tests for smina_parser.py/gnina_parser.py: real-fixture regression
(real Smina 2020.12.10, real GNINA v1.1, both self-run against the
established CID 3152 fixture) plus synthetic mechanism tests for edge
cases no single real fixture demonstrates.
"""

from __future__ import annotations

import pytest
from rdkit import Chem  # noqa: F401  -- ensures rdkit import errors surface here, not mid-test

from dock2md.docking_scores import ScoreScanFailure
from dock2md.exceptions import DockingScoreError, FileParsingError
from dock2md.models import ScoreDirection
from dock2md.smina_parser import (
    discover_smina_files,
    identify_smina_file,
    parse_smina_pose,
    scan_smina_scores,
)
from dock2md.gnina_parser import (
    DEFAULT_GNINA_PRIMARY_SCORE,
    discover_gnina_files,
    identify_gnina_file,
    parse_gnina_pose,
    scan_gnina_scores,
)

# ==========================================================
# Smina -- real fixture
# ==========================================================


def test_smina_discover_finds_real_file(tmp_path, smina_cid3152_docking):
    import shutil
    shutil.copy(smina_cid3152_docking, tmp_path / "x_out.pdbqt")
    assert discover_smina_files(tmp_path) == [tmp_path / "x_out.pdbqt"]


def test_smina_all_five_modes_discovered(smina_cid3152_docking):
    records, failures = scan_smina_scores([smina_cid3152_docking])
    assert failures == []
    assert len(records) == 5
    assert {r.pose for r in records} == {1, 2, 3, 4, 5}


def test_smina_raw_order_already_is_rank_order(smina_cid3152_docking):
    """Empirically confirmed on the real fixture -- unlike rDock/GNINA,
    Smina's own MODEL order is already descending by score."""

    records, _ = scan_smina_scores([smina_cid3152_docking])
    by_pose = {r.pose: r.score.value for r in records}
    values_in_file_order = [by_pose[i] for i in range(1, 6)]
    assert values_in_file_order == sorted(values_in_file_order)
    assert values_in_file_order[0] == pytest.approx(-11.75319)


def test_smina_score_family_and_direction(smina_cid3152_docking):
    records, _ = scan_smina_scores([smina_cid3152_docking])
    for r in records:
        assert r.score.engine == "smina"
        assert r.score.name == "minimizedAffinity"
        assert r.score.direction == ScoreDirection.LOWER_IS_BETTER
        assert r.score.units == "kcal/mol"
        assert r.raw_scores is None


def test_smina_pose_parsing_reuses_atom_grammar(smina_cid3152_docking):
    pose = parse_smina_pose(smina_cid3152_docking, 1)
    assert pose.atom_count == 28
    assert pose.score.value == pytest.approx(-11.75319)
    assert pose.chemistry is None  # PDBQT chemistry untrusted, same as Vina


def test_smina_reproduces_known_real_vina_score_closely(smina_cid3152_docking):
    """Mode 1's real Smina redocking score should closely reproduce the
    established real Vina score for this exact compound (-11.8)."""

    records, _ = scan_smina_scores([smina_cid3152_docking])
    best = min(r.score.value for r in records)
    assert best == pytest.approx(-11.8, abs=0.5)


def test_smina_identity_is_filename_based(smina_cid3152_docking):
    # CID-prefix detection wins first (same reuse as Vina's own
    # CompoundIdentity/IdentifierResolver), consistent with the
    # established cid3152_docking.pdbqt -> "3152" convention.
    assert identify_smina_file(smina_cid3152_docking) == "3152"


# ==========================================================
# GNINA -- real fixture
# ==========================================================


def test_gnina_all_five_modes_discovered(gnina_cid3152_docking):
    records, failures = scan_gnina_scores([gnina_cid3152_docking])
    assert failures == []
    assert len(records) == 5


def test_gnina_default_primary_is_cnnscore():
    assert DEFAULT_GNINA_PRIMARY_SCORE == "CNNscore"


def test_gnina_raw_order_matches_cnnscore_not_affinity(gnina_cid3152_docking):
    """The critical empirical finding: raw MODEL order follows CNNscore
    rank, NOT minimizedAffinity rank -- these two orderings genuinely
    disagree on the real fixture."""

    cnn_records, _ = scan_gnina_scores([gnina_cid3152_docking], primary_score="CNNscore")
    cnn_by_pose = {r.pose: r.score.value for r in cnn_records}
    cnn_values_in_rank_order = [cnn_by_pose[i] for i in range(1, 6)]
    assert cnn_values_in_rank_order == sorted(cnn_values_in_rank_order, reverse=True)

    aff_records, _ = scan_gnina_scores([gnina_cid3152_docking], primary_score="minimizedAffinity")
    aff_by_pose = {r.pose: r.score.value for r in aff_records}
    aff_values_in_rank_order = [aff_by_pose[i] for i in range(1, 6)]
    assert aff_values_in_rank_order == sorted(aff_values_in_rank_order)

    # The pose-1 winner differs between the two rankings -- concrete
    # proof the two orderings are NOT the same permutation: the best
    # CNNscore pose's own minimizedAffinity value is NOT the best
    # (most negative) minimizedAffinity value among all 5 poses.
    cnn_pose1 = next(r for r in cnn_records if r.pose == 1)
    assert cnn_pose1.raw_scores["minimizedAffinity"] != aff_by_pose[1]


def test_gnina_score_directions_and_units(gnina_cid3152_docking):
    cnn_records, _ = scan_gnina_scores([gnina_cid3152_docking], primary_score="CNNscore")
    for r in cnn_records:
        assert r.score.engine == "gnina"
        assert r.score.direction == ScoreDirection.HIGHER_IS_BETTER
        assert r.score.units is None

    aff_records, _ = scan_gnina_scores([gnina_cid3152_docking], primary_score="minimizedAffinity")
    for r in aff_records:
        assert r.score.direction == ScoreDirection.LOWER_IS_BETTER
        assert r.score.units == "kcal/mol"


def test_gnina_raw_scores_preserve_non_primary_terms(gnina_cid3152_docking):
    records, _ = scan_gnina_scores([gnina_cid3152_docking], primary_score="CNNscore")
    for r in records:
        assert set(r.raw_scores.keys()) == {"minimizedAffinity", "CNNaffinity"}


def test_gnina_pose_parsing_consistent_with_scan_ranking(gnina_cid3152_docking):
    records, _ = scan_gnina_scores([gnina_cid3152_docking], primary_score="minimizedAffinity")
    by_pose = {r.pose: r.score.value for r in records}

    for pose_number, expected in by_pose.items():
        pose = parse_gnina_pose(gnina_cid3152_docking, pose_number, primary_score="minimizedAffinity")
        assert pose.score.value == expected
        assert pose.chemistry is None


def test_gnina_pose_ranking_changes_with_primary_score(gnina_cid3152_docking):
    """Pose 1's underlying MODEL must differ between the two primary-
    score choices -- proving --gnina-score actually changes which real
    pose '--pose 1' refers to, not just which number is reported."""

    pose1_cnn = parse_gnina_pose(gnina_cid3152_docking, 1, primary_score="CNNscore")
    pose1_aff = parse_gnina_pose(gnina_cid3152_docking, 1, primary_score="minimizedAffinity")
    assert pose1_cnn.score.name == "CNNscore"
    assert pose1_aff.score.name == "minimizedAffinity"
    # Different underlying docked coordinates -- concrete proof these
    # are two genuinely different MODELs, not the same one relabeled.
    assert pose1_cnn.atoms[0].x != pose1_aff.atoms[0].x


def test_gnina_identity_is_filename_based(gnina_cid3152_docking):
    assert identify_gnina_file(gnina_cid3152_docking) == "3152"


# ==========================================================
# Synthetic mechanism tests -- edge cases no real fixture
# demonstrates.
# ==========================================================


def _pdbqt_model(model_num: int, score_line: str, atom_line: str = None) -> str:
    atom = atom_line or "ATOM      1  C   UNL     1       0.000   0.000   0.000  0.00  0.00    +0.000 C\n"
    return f"MODEL {model_num}\n{score_line}{atom}ENDMDL\n"


def test_smina_missing_score_rejected(tmp_path):
    path = tmp_path / "broken.pdbqt"
    path.write_text(_pdbqt_model(1, ""))
    records, failures = scan_smina_scores([path])
    assert records == []
    assert len(failures) == 1


def test_gnina_missing_all_scores_rejected(tmp_path):
    path = tmp_path / "broken.pdbqt"
    path.write_text(_pdbqt_model(1, ""))
    records, failures = scan_gnina_scores([path])
    assert records == []
    assert len(failures) == 1


def test_gnina_missing_selected_primary_rejected(tmp_path):
    """CNN scoring disabled (--cnn_scoring none) leaves only
    minimizedAffinity -- selecting CNNscore as primary must raise, not
    silently fall back."""

    path = tmp_path / "no_cnn.pdbqt"
    path.write_text(_pdbqt_model(1, "REMARK minimizedAffinity -9.0\n"))
    records, failures = scan_gnina_scores([path], primary_score="CNNscore")
    assert records == []
    assert "not found" in failures[0].message


def test_gnina_invalid_primary_score_rejected(gnina_cid3152_docking):
    with pytest.raises(ValueError, match="gnina primary score must be one of"):
        scan_gnina_scores([gnina_cid3152_docking], primary_score="bogus")


def test_smina_missing_pose_number_raises(smina_cid3152_docking):
    with pytest.raises(FileParsingError):
        parse_smina_pose(smina_cid3152_docking, 99)


def test_gnina_missing_pose_number_raises(gnina_cid3152_docking):
    with pytest.raises(FileParsingError, match="not found"):
        parse_gnina_pose(gnina_cid3152_docking, 99)


# ==========================================================
# Issue #566: an unparseable score REMARK is reported, not dropped silently
# ==========================================================


def test_gnina_unparseable_secondary_score_is_reported_and_left_out(tmp_path, caplog):
    import logging

    path = tmp_path / "bad_secondary.pdbqt"
    path.write_text(_pdbqt_model(
        1, "REMARK minimizedAffinity -9.0\nREMARK CNNscore 0.8\nREMARK CNNaffinity not_a_number\n"))
    with caplog.at_level(logging.WARNING, logger="dock2md.gnina_parser"):
        records, failures = scan_gnina_scores([path], primary_score="CNNscore")
    assert failures == [] and len(records) == 1
    assert "CNNaffinity" not in records[0].raw_scores  # left out, as before ...
    assert "CNNaffinity" in caplog.text and "not a number" in caplog.text  # ... but no longer silently


def test_gnina_unparseable_primary_score_refusal_points_at_the_value(tmp_path, caplog):
    import logging

    path = tmp_path / "bad_primary.pdbqt"
    path.write_text(_pdbqt_model(1, "REMARK minimizedAffinity -9.0\nREMARK CNNscore oops\n"))
    with caplog.at_level(logging.WARNING, logger="dock2md.gnina_parser"):
        records, failures = scan_gnina_scores([path], primary_score="CNNscore")
    assert records == [] and len(failures) == 1
    assert "did not parse as a number" in failures[0].message  # not only the CNN-scoring-disabled hint
    assert "CNNscore" in caplog.text and "oops" in caplog.text
