"""
Unit tests for docking_scores.py's PDBQT score scanner: the real
six-pose fixture's exact scores, malformed/edge-case handling, and
the scan+select combination that decides which poses survive
--score-cutoff. No receptor, no ligand, no RDKit/PLIP -- score
scanning is deliberately receptor- and ligand-independent.
"""

from __future__ import annotations

import pytest

from dock2md.docking_scores import (
    DockingScoreError,
    scan_pdbqt_file_scores,
    scan_pdbqt_scores,
)
from dock2md.score_selection import select_records


# ==========================================================
# Real fixture: exact scores
# ==========================================================


def test_six_pose_fixture_exact_scores(six_pose_docking_file):
    records = scan_pdbqt_file_scores(six_pose_docking_file)

    scores_by_pose = {r.pose: r.score.value for r in records}

    assert scores_by_pose == {
        1: -11.1, 2: -10.9, 3: -10.6, 4: -10.2, 5: -10.0, 6: -8.7,
    }
    assert all(r.identifier == "1771653" for r in records)
    assert all(r.score_source == "pdbqt" for r in records)


def test_six_pose_fixture_cutoff_selects_poses_1_2_3(six_pose_docking_file):
    records = scan_pdbqt_file_scores(six_pose_docking_file)

    selections = select_records(records, selection_unit="pose", cutoff=-10.5)
    selected_poses = sorted(s.record.pose for s in selections if s.selected)

    assert selected_poses == [1, 2, 3]


# ==========================================================
# Malformed / edge cases
# ==========================================================


def test_missing_vina_result_is_scan_failure(tmp_path):
    path = tmp_path / "no_score.pdbqt"
    path.write_text(
        "MODEL 1\n"
        "ATOM      1  C   LIG A   1       0.000   0.000   0.000  1.00  0.00     0.000 C\n"
        "ENDMDL\n"
    )

    with pytest.raises(DockingScoreError, match="No parseable Vina score"):
        scan_pdbqt_file_scores(path)


def test_malformed_score_is_scan_failure(tmp_path):
    path = tmp_path / "bad_score.pdbqt"
    path.write_text(
        "MODEL 1\n"
        "REMARK VINA RESULT:     not_a_number      0.000      0.000\n"
        "ATOM      1  C   LIG A   1       0.000   0.000   0.000  1.00  0.00     0.000 C\n"
        "ENDMDL\n"
    )

    with pytest.raises(DockingScoreError, match="No parseable Vina score"):
        scan_pdbqt_file_scores(path)


def test_score_outside_model_is_ignored(tmp_path):
    #
    # A REMARK VINA RESULT line appearing before any MODEL is attached
    # to the implicit pose (current_pose starts at 1) -- but a line
    # appearing AFTER a pose's ENDMDL, outside any MODEL block, must
    # not silently attach to the wrong pose. This file has a stray
    # REMARK after ENDMDL with no following MODEL -- it's simply never
    # read as a new pose's score since there's no new MODEL to flush.
    #
    path = tmp_path / "score_after_endmdl.pdbqt"
    path.write_text(
        "MODEL 1\n"
        "REMARK VINA RESULT:     -9.0      0.000      0.000\n"
        "ATOM      1  C   LIG A   1       0.000   0.000   0.000  1.00  0.00     0.000 C\n"
        "ENDMDL\n"
        "REMARK VINA RESULT:     -5.0      0.000      0.000\n"
    )

    records = scan_pdbqt_file_scores(path)

    assert len(records) == 1
    assert records[0].score.value == -9.0


def test_duplicate_model_number_does_not_crash(tmp_path):
    #
    # Two MODEL blocks both declaring "MODEL 1" -- both are still
    # scanned (one record per MODEL block encountered, keyed by
    # whatever pose number that block declares); this is a real-world
    # malformed-file shape, not something the scanner should silently
    # merge or drop.
    #
    path = tmp_path / "duplicate_model.pdbqt"
    path.write_text(
        "MODEL 1\n"
        "REMARK VINA RESULT:     -9.0      0.000      0.000\n"
        "ATOM      1  C   LIG A   1       0.000   0.000   0.000  1.00  0.00     0.000 C\n"
        "ENDMDL\n"
        "MODEL 1\n"
        "REMARK VINA RESULT:     -8.0      0.000      0.000\n"
        "ATOM      1  C   LIG A   1       0.000   0.000   0.000  1.00  0.00     0.000 C\n"
        "ENDMDL\n"
    )

    records = scan_pdbqt_file_scores(path)

    assert [r.score.value for r in records] == [-9.0, -8.0]
    assert [r.pose for r in records] == [1, 1]


def test_non_finite_score_rejected(tmp_path):
    path = tmp_path / "nan_score.pdbqt"
    path.write_text(
        "MODEL 1\n"
        "REMARK VINA RESULT:     nan      0.000      0.000\n"
        "ATOM      1  C   LIG A   1       0.000   0.000   0.000  1.00  0.00     0.000 C\n"
        "ENDMDL\n"
    )

    with pytest.raises(DockingScoreError, match="Non-finite"):
        scan_pdbqt_file_scores(path)


def test_batch_scan_isolates_per_file_failure(tmp_path, six_pose_docking_file):
    bad_file = tmp_path / "malformed.pdbqt"
    bad_file.write_text(
        "MODEL 1\n"
        "ATOM      1  C   LIG A   1       0.000   0.000   0.000  1.00  0.00     0.000 C\n"
        "ENDMDL\n"
    )

    records, failures = scan_pdbqt_scores([six_pose_docking_file, bad_file])

    assert len(records) == 6  # the valid six-pose file, unaffected
    assert len(failures) == 1
    assert failures[0].docking_file == bad_file
