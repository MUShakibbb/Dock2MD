"""
Unit tests for fingerprint_dataset.py's build_fingerprints
cross-validation rules -- every documented dataset-integrity failure
mode, each raising FingerprintDatasetError with the affected
identifier/pose named where applicable. Pure in-memory row dicts, no
files.
"""

from __future__ import annotations

import pytest

from dock2md.exceptions import FingerprintDatasetError
from dock2md.fingerprint_dataset import build_fingerprints


def _summary_row(identifier="1", pose="1", status="ok", count="1", **overrides) -> dict:
    row = {
        "identifier": identifier, "pose": pose, "cid": "",
        "ligand_source": "explicit_ligand", "status": status,
        "interaction_count": count, "failure_stage": "",
        "exception_type": "", "message": "",
    }
    row.update(overrides)
    return row


def _interaction_row(identifier="1", pose="1", score_value="-10.0", **overrides) -> dict:
    row = {
        "identifier": identifier, "pose": pose, "score_value": score_value,
        "protein_chain": "A", "protein_resname": "PHE", "protein_resnum": "100",
        "ligand_chain": "L", "ligand_resname": "LIG", "ligand_resnum": "1",
        "interaction_type": "hydrogen_bond", "protein_atom_ids": "1",
        "ligand_atom_ids": "2", "distance": "3.0", "angle": "",
        "source": "PLIP", "ligand_source": "explicit_ligand", "details": "",
    }
    row.update(overrides)
    return row


def test_duplicate_summary_identity_rejected():
    summary = [_summary_row("1", "1"), _summary_row("1", "1")]
    with pytest.raises(FingerprintDatasetError, match="Duplicate summary entry.*'1'.*1"):
        build_fingerprints([], summary)


def test_interaction_row_without_summary_entry_rejected():
    rows = [_interaction_row("1", "1")]
    with pytest.raises(FingerprintDatasetError, match="identifier '1'.*pose 1"):
        build_fingerprints(rows, [])


def test_ok_status_with_missing_interaction_rows_rejected():
    summary = [_summary_row("1", "1", status="ok", count="1")]
    with pytest.raises(FingerprintDatasetError, match="no interaction rows exist"):
        build_fingerprints([], summary)


def test_interaction_count_mismatch_rejected():
    rows = [_interaction_row("1", "1"), _interaction_row("1", "1", protein_resnum="200")]
    summary = [_summary_row("1", "1", status="ok", count="1")]  # declares 1, actually 2
    with pytest.raises(FingerprintDatasetError, match="interaction_count=1.*2 interaction"):
        build_fingerprints(rows, summary)


def test_zero_interactions_with_interaction_rows_rejected():
    rows = [_interaction_row("1", "1")]
    summary = [_summary_row("1", "1", status="zero_interactions", count="0")]
    with pytest.raises(FingerprintDatasetError, match="zero_interactions.*1.*interaction row"):
        build_fingerprints(rows, summary)


def test_failed_status_with_interaction_rows_rejected():
    rows = [_interaction_row("1", "1")]
    summary = [_summary_row("1", "1", status="failed", count="0")]
    with pytest.raises(FingerprintDatasetError, match="'failed'.*1.*interaction row"):
        build_fingerprints(rows, summary)


def test_unknown_status_rejected():
    summary = [_summary_row("1", "1", status="mystery_status")]
    with pytest.raises(FingerprintDatasetError, match="Unrecognized status"):
        build_fingerprints([], summary)


def test_conflicting_score_value_rejected():
    rows = [
        _interaction_row("1", "1", score_value="-10.0"),
        _interaction_row("1", "1", score_value="-9.0", protein_resnum="200"),
    ]
    summary = [_summary_row("1", "1", status="ok", count="2")]
    with pytest.raises(FingerprintDatasetError, match="Conflicting score provenance"):
        build_fingerprints(rows, summary)


def test_malformed_pose_rejected():
    summary = [_summary_row("1", "abc")]
    with pytest.raises(FingerprintDatasetError, match="Malformed pose"):
        build_fingerprints([], summary)


def test_malformed_interaction_count_rejected():
    rows = [_interaction_row("1", "1")]
    summary = [_summary_row("1", "1", status="ok", count="not_a_number")]
    with pytest.raises(FingerprintDatasetError, match="Malformed interaction_count"):
        build_fingerprints(rows, summary)


def test_unknown_interaction_type_rejected():
    rows = [_interaction_row("1", "1", interaction_type="not_a_real_type")]
    summary = [_summary_row("1", "1", status="ok", count="1")]
    with pytest.raises(FingerprintDatasetError, match="Unrecognized interaction_type"):
        build_fingerprints(rows, summary)


def test_valid_dataset_builds_cleanly():
    rows = [_interaction_row("1", "1")]
    summary = [_summary_row("1", "1", status="ok", count="1")]

    fingerprints, failed = build_fingerprints(rows, summary)

    assert len(fingerprints) == 1
    assert not failed
    assert fingerprints[0].features == frozenset({"A:PHE100:hydrogen_bond"})


def test_failed_compound_excluded_not_all_zero_fingerprint():
    summary = [_summary_row("1", "1", status="failed", count="0", failure_stage="reconstruction")]

    fingerprints, failed = build_fingerprints([], summary)

    assert not fingerprints
    assert len(failed) == 1
    assert failed[0]["identifier"] == "1"
