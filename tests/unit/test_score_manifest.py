"""
Unit tests for docking_scores.py's read_score_csv: the strict
score-manifest reader. Every malformed-manifest case invalidates the
whole manifest (raised immediately), per the documented policy.
"""

from __future__ import annotations

import pytest

from dock2md.docking_scores import DockingScoreError, read_score_csv


def _write(tmp_path, content: str):
    path = tmp_path / "scores.csv"
    path.write_text(content)
    return path


def test_valid_manifest_reads_cleanly(tmp_path):
    path = _write(tmp_path, (
        "identifier,docking_file,pose,score_value\n"
        "1771653,1771653_out.pdbqt,1,-11.1\n"
        "1771653,1771653_out.pdbqt,2,-10.9\n"
    ))

    records = read_score_csv(path)

    assert len(records) == 2
    assert records[0].identifier == "1771653"
    assert records[0].score.value == -11.1
    assert records[0].score_source == "csv"


def test_extra_columns_recognized_and_ignored(tmp_path):
    #
    # A previously-written --scores-output CSV, reused as
    # --scores-input, carries score_source/selection_unit/selected/
    # selection_reason -- all ignored, never causing a schema error.
    #
    path = _write(tmp_path, (
        "identifier,docking_file,pose,score_value,score_source,selection_unit,selected,selection_reason\n"
        "1771653,1771653_out.pdbqt,1,-11.1,pdbqt,pose,True,selected_cutoff\n"
    ))

    records = read_score_csv(path)

    assert len(records) == 1
    assert records[0].score.value == -11.1


def test_optional_source_file_like_extra_column_ignored(tmp_path):
    path = _write(tmp_path, (
        "identifier,docking_file,pose,score_value,source_file\n"
        "1771653,1771653_out.pdbqt,1,-11.1,some/other/path.pdbqt\n"
    ))

    records = read_score_csv(path)
    assert len(records) == 1


def test_duplicate_identifier_pose_rejected(tmp_path):
    path = _write(tmp_path, (
        "identifier,docking_file,pose,score_value\n"
        "1771653,1771653_out.pdbqt,1,-11.1\n"
        "1771653,1771653_out.pdbqt,1,-11.1\n"
    ))
    with pytest.raises(DockingScoreError, match="Duplicate"):
        read_score_csv(path)


def test_conflicting_duplicate_identifier_pose_rejected(tmp_path):
    path = _write(tmp_path, (
        "identifier,docking_file,pose,score_value\n"
        "1771653,1771653_out.pdbqt,1,-11.1\n"
        "1771653,1771653_out.pdbqt,1,-9.0\n"
    ))
    with pytest.raises(DockingScoreError, match="Conflicting"):
        read_score_csv(path)


def test_malformed_pose_rejected(tmp_path):
    path = _write(tmp_path, (
        "identifier,docking_file,pose,score_value\n"
        "1771653,1771653_out.pdbqt,not_a_pose,-11.1\n"
    ))
    with pytest.raises(DockingScoreError, match="Malformed pose"):
        read_score_csv(path)


def test_non_finite_score_rejected(tmp_path):
    path = _write(tmp_path, (
        "identifier,docking_file,pose,score_value\n"
        "1771653,1771653_out.pdbqt,1,inf\n"
    ))
    with pytest.raises(DockingScoreError, match="Non-finite"):
        read_score_csv(path)


def test_missing_required_column_rejected(tmp_path):
    path = _write(tmp_path, (
        "identifier,docking_file,pose\n"
        "1771653,1771653_out.pdbqt,1\n"
    ))
    with pytest.raises(DockingScoreError, match="missing required column"):
        read_score_csv(path)


def test_empty_manifest_reads_as_no_records(tmp_path):
    path = _write(tmp_path, "identifier,docking_file,pose,score_value\n")
    records = read_score_csv(path)
    assert records == []


def test_realistic_string_identifier_round_trips(tmp_path):
    #
    # Dataset-native compound identifiers (e.g. 'rank_1_Mol_0') round
    # trip through the manifest exactly as any other string -- never
    # coerced to int, never required to be numeric.
    #
    path = _write(tmp_path, (
        "identifier,docking_file,pose,score_value\n"
        "rank_1_Mol_0,rank_1_Mol_0_out.pdbqt,1,-11.1\n"
    ))

    records = read_score_csv(path)

    assert len(records) == 1
    assert records[0].identifier == "rank_1_Mol_0"
