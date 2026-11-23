"""
DD-369: `build_fingerprints` must read the summary rows `run`/`dock`
actually write. A compound that never produced a pose -- a per-compound
failure (`run_engine/pipeline.py` `_log_and_build_failure`) or a
pre-docking filter rejection (`run_engine/coordinator.py`) -- is written
with `pose=None`, i.e. a blank `pose` cell. Before DD-369 every such row
made `fingerprint` (and everything built on it) abort with "Malformed
pose value ''", so one failed compound in a screen made the whole
dataset unreadable. Pure in-memory row dicts, no files.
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


def _run_failure_row(identifier: str, stage: str = "docking_execution") -> dict:
    """The shape `_log_and_build_failure` writes: no pose, no score."""
    return _summary_row(
        identifier, pose="", status="failed", count="0", ligand_source="none",
        failure_stage=stage, exception_type="DockingRunnerError", message="vina failed",
    )


def test_failed_row_without_pose_is_reported_not_fatal():
    rows = [_interaction_row("ok1", "1")]
    summary = [_summary_row("ok1", "1", status="ok", count="1"), _run_failure_row("bad1")]

    fingerprints, failed = build_fingerprints(rows, summary)

    assert [fp.identifier for fp in fingerprints] == ["ok1"]
    assert [row["identifier"] for row in failed] == ["bad1"]


def test_filtered_row_without_pose_is_reported_not_fatal():
    summary = [
        _summary_row("ok1", "1", status="zero_interactions", count="0"),
        _summary_row("f1", pose="", status="filtered", count="0",
                     failure_stage="property_filter", message="MW 612 > 500"),
    ]

    fingerprints, failed = build_fingerprints([], summary)

    assert [fp.identifier for fp in fingerprints] == ["ok1"]
    assert [row["identifier"] for row in failed] == ["f1"]


def test_poseless_rows_keep_summary_order_among_failures():
    summary = [
        _run_failure_row("a"),
        _summary_row("b", "1", status="failed", count="0"),
        _run_failure_row("c"),
    ]

    _, failed = build_fingerprints([], summary)

    assert [row["identifier"] for row in failed] == ["a", "b", "c"]


def test_whitespace_only_pose_counts_as_blank():
    _, failed = build_fingerprints([], [_summary_row("x", pose="  ", status="failed", count="0")])

    assert [row["identifier"] for row in failed] == ["x"]


def test_two_poseless_failures_for_one_identifier_are_both_reported():
    # A library may carry one identifier twice (DD-045 flags it, never
    # drops it); each candidate gets its own summary row. Without a pose
    # there is no (identifier, pose) identity to collide on.
    summary = [_run_failure_row("dup"), _run_failure_row("dup", stage="ligand_preparation")]

    _, failed = build_fingerprints([], summary)

    assert [row["failure_stage"] for row in failed] == ["docking_execution", "ligand_preparation"]


@pytest.mark.parametrize("status", ["ok", "zero_interactions"])
def test_blank_pose_still_refused_where_a_pose_must_exist(status):
    summary = [_summary_row("x", pose="", status=status, count="0")]

    with pytest.raises(FingerprintDatasetError, match="Malformed pose value '' for identifier 'x'"):
        build_fingerprints([], summary)


def test_blank_pose_with_unknown_status_still_refused():
    with pytest.raises(FingerprintDatasetError, match="Malformed pose value"):
        build_fingerprints([], [_summary_row("x", pose="", status="mystery", count="0")])


def test_interaction_rows_for_a_poseless_failure_are_still_refused():
    # The failure row has no pose, so an interaction row for that
    # compound has no summary entry to belong to -- refused exactly as
    # an orphan interaction row always was.
    rows = [_interaction_row("bad1", "1")]

    with pytest.raises(FingerprintDatasetError, match="no matching entry exists in the summary CSV"):
        build_fingerprints(rows, [_run_failure_row("bad1")])


def test_poseless_gated_row_carrying_a_score_is_still_refused():
    summary = [_summary_row(
        "g", pose="", status="gated", count="0",
        docking_engine="vina", score_name="vina_affinity", score_value="-5.0",
        score_direction="lower_is_better", score_units="kcal/mol",
    )]

    with pytest.raises(FingerprintDatasetError, match="docking-score provenance.*'g'"):
        build_fingerprints([], summary)
