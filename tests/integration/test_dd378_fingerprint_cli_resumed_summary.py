"""
DD-378, through the real CLI: `dock2md fingerprint` over the summary shape
a resumed `run` leaves -- a compound's first-pass `failed` row followed by
its successful retry, and a compound that failed on both passes. Before
DD-378 the retried compound was also reported as excluded (failed) and the
twice-failed one counted twice. Column sets come from the package's own
record classes, so the files are the shape `run` writes.
"""

from __future__ import annotations

import csv
import subprocess
import sys

from dock2md.interaction_dataset import InteractionRecord, ProcessingSummaryRecord


def _write(path, fieldnames, rows):
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            writer.writerow({name: row.get(name, "") for name in fieldnames})


def _interaction(identifier: str) -> dict:
    return {
        "identifier": identifier, "pose": "1", "ligand_source": "explicit_ligand",
        "chemistry_basis": "reference_chemistry",
        "docking_engine": "vina", "score_name": "vina_affinity", "score_value": "-9.1",
        "score_direction": "lower_is_better", "score_units": "kcal/mol",
        "protein_chain": "A", "protein_resname": "TRP", "protein_resnum": "86",
        "ligand_chain": "L", "ligand_resname": "LIG", "ligand_resnum": "1",
        "interaction_type": "hydrophobic", "protein_atom_ids": "10",
        "ligand_atom_ids": "3", "distance": "3.6", "source": "PLIP",
    }


def _summary(identifier: str, status: str, candidate_index: str) -> dict:
    failed = status == "failed"
    return {
        "identifier": identifier, "pose": "" if failed else "1", "status": status,
        "interaction_count": "0" if failed else "1", "candidate_index": candidate_index,
        "chemistry_basis": "reference_chemistry",
        "ligand_source": "none" if failed else "explicit_ligand",
        "failure_stage": "docking_execution" if failed else "",
        "message": "Vina execution exceeded the configured timeout" if failed else "",
    }


def test_fingerprint_reports_the_outcome_of_the_resumed_attempt(tmp_path):
    interactions = tmp_path / "interactions.csv"
    summary = tmp_path / "interactions.summary.csv"
    _write(interactions, InteractionRecord.FIELDNAMES, [_interaction("CHEMBL1"), _interaction("CHEMBL3")])
    _write(summary, ProcessingSummaryRecord.FIELDNAMES, [
        # first invocation, stopped part-way
        _summary("CHEMBL1", "failed", "0"),
        _summary("CHEMBL2", "failed", "1"),
        # `--resume` re-attempts both failures, then the remaining compound
        _summary("CHEMBL1", "ok", "0"),
        _summary("CHEMBL2", "failed", "1"),
        _summary("CHEMBL3", "ok", "2"),
    ])
    output = tmp_path / "fp.csv"

    result = subprocess.run(
        [sys.executable, "-m", "dock2md", "fingerprint",
         "-i", str(interactions), "-s", str(summary), "-o", str(output)],
        capture_output=True, text=True,
    )

    assert result.returncode == 0, result.stderr
    with output.open(newline="", encoding="utf-8") as handle:
        assert [row["identifier"] for row in csv.DictReader(handle)] == ["CHEMBL1", "CHEMBL3"]
    log = result.stdout + result.stderr
    assert "Built 2 fingerprint(s) (1 failed compound/pose skipped)." in log
    assert "identifier 'CHEMBL1'" not in log.split("Built 2 fingerprint(s)")[1]
