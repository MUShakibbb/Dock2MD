"""
DD-378: `run --resume` re-attempts every `failed` compound (DD-058E
decision 10) and appends its new outcome to `interactions.summary.csv`,
which is also the resume ledger and is never rewritten. The earlier
`failed` row stays, so before DD-378 every reader of the summary listed a
compound that failed and then docked as both failed and ok, and counted
a compound that failed twice as two failures. Found live: a 410-compound
AChE run resumed after a stop had 416 summary rows, and `export-dataset`
reported 17 failed where 11 compounds had failed. Pure row dicts plus one
CSV round trip; no `run`.
"""

from __future__ import annotations

import csv

from dock2md.fingerprint_dataset import (
    build_fingerprints,
    drop_superseded_failures,
    read_summary_rows,
)
from dock2md.interaction_dataset import ProcessingSummaryRecord


def _row(identifier, status, candidate_index, pose="1", count="1") -> dict:
    return {
        "identifier": identifier, "pose": "" if status == "failed" else pose,
        "status": status, "interaction_count": "0" if status == "failed" else count,
        "candidate_index": candidate_index, "ligand_source": "explicit_ligand",
        "failure_stage": "docking_execution" if status == "failed" else "",
    }


def _interaction(identifier) -> dict:
    return {
        "identifier": identifier, "pose": "1", "score_value": "-9.0",
        "protein_chain": "A", "protein_resname": "TRP", "protein_resnum": "86",
        "ligand_chain": "L", "ligand_resname": "LIG", "ligand_resnum": "1",
        "interaction_type": "hydrophobic", "protein_atom_ids": "1",
        "ligand_atom_ids": "2", "distance": "3.6", "angle": "",
        "source": "PLIP", "ligand_source": "explicit_ligand", "details": "",
    }


def test_a_failure_retried_successfully_is_listed_once_as_ok():
    rows = [_row("A", "failed", "0"), _row("B", "ok", "1"), _row("A", "ok", "0")]

    kept = drop_superseded_failures(rows)

    assert [(r["identifier"], r["status"]) for r in kept] == [("B", "ok"), ("A", "ok")]


def test_a_compound_that_failed_twice_is_one_failure_the_last_one():
    first, second = _row("A", "failed", "0"), _row("A", "failed", "0")
    second["failure_stage"] = "engine_native_preparation"

    kept = drop_superseded_failures([first, _row("B", "ok", "1"), second])

    assert [r["status"] for r in kept] == ["ok", "failed"]
    assert kept[1]["failure_stage"] == "engine_native_preparation"


def test_every_pose_of_a_compound_is_kept():
    rows = [_row("A", "ok", "0", pose="1"), _row("A", "ok", "0", pose="2")]

    assert drop_superseded_failures(rows) == rows


def test_same_identifier_different_candidates_are_not_merged():
    # DD-045: identifiers need not be unique; candidate_index is the key.
    rows = [_row("A", "failed", "0"), _row("A", "ok", "1")]

    assert drop_superseded_failures(rows) == rows


def test_rows_without_candidate_index_are_never_dropped():
    # `interactions` writes no candidate_index.
    rows = [_row("A", "failed", ""), _row("A", "ok", "")]

    assert drop_superseded_failures(rows) == rows


def test_a_non_failed_row_is_never_superseded():
    rows = [_row("A", "filtered", "0", pose=""), _row("A", "ok", "0")]

    assert drop_superseded_failures(rows) == rows


def test_read_summary_rows_applies_it_and_build_fingerprints_counts_compounds(tmp_path):
    path = tmp_path / "interactions.summary.csv"
    rows = [
        _row("A", "failed", "0"), _row("B", "failed", "1"), _row("C", "ok", "2"),
        _row("A", "ok", "0"), _row("B", "failed", "1"),
    ]
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=ProcessingSummaryRecord.FIELDNAMES)
        writer.writeheader()
        for row in rows:
            writer.writerow({name: row.get(name, "") for name in ProcessingSummaryRecord.FIELDNAMES})

    summary = read_summary_rows(path)
    fingerprints, failed = build_fingerprints([_interaction("C"), _interaction("A")], summary)

    assert sorted(fp.identifier for fp in fingerprints) == ["A", "C"]
    assert [r["identifier"] for r in failed] == ["B"]
