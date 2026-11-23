"""
DD-369, through the real CLI: `dock2md fingerprint` over a dataset whose
summary carries the poseless rows `run` writes (a docking failure and a
filter rejection, both `pose` blank). Before DD-369 this exited 1 with
"Malformed pose value ''" -- reproduced live on a 100-compound AChE run
with one failed compound. Column sets come from the package's own record
classes, so the files are the shape `run` writes.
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


def _interaction(identifier: str, resnum: str) -> dict:
    return {
        "identifier": identifier, "pose": "1", "ligand_source": "explicit_ligand",
        "chemistry_basis": "reference_chemistry",
        "docking_engine": "vina", "score_name": "vina_affinity", "score_value": "-9.1",
        "score_direction": "lower_is_better", "score_units": "kcal/mol",
        "protein_chain": "A", "protein_resname": "TRP", "protein_resnum": resnum,
        "ligand_chain": "L", "ligand_resname": "LIG", "ligand_resnum": "1",
        "interaction_type": "hydrophobic", "protein_atom_ids": "10",
        "ligand_atom_ids": "3", "distance": "3.6", "source": "PLIP",
    }


def _summary(identifier: str, pose: str, status: str, count: str, **extra) -> dict:
    row = {
        "identifier": identifier, "pose": pose, "status": status,
        "interaction_count": count, "chemistry_basis": "reference_chemistry",
        "ligand_source": "explicit_ligand" if pose else "none",
    }
    row.update(extra)
    return row


def _dataset(tmp_path, *, duplicate_reference_failure: bool):
    interactions = tmp_path / "interactions.csv"
    summary = tmp_path / "interactions.summary.csv"
    _write(interactions, InteractionRecord.FIELDNAMES, [
        _interaction("CHEMBL1", "86"), _interaction("CHEMBL1", "286"),
        _interaction("CHEMBL2", "86"),
    ])
    summary_rows = [
        _summary("CHEMBL1", "1", "ok", "2"),
        _summary("CHEMBL2", "1", "ok", "1"),
        _summary("CHEMBL3", "", "failed", "0", failure_stage="docking_execution",
                 exception_type="DockingRunnerError", message="Vina execution failed"),
        _summary("CHEMBL4", "", "filtered", "0", failure_stage="property_filter",
                 message="MW 640 > 500"),
    ]
    if duplicate_reference_failure:
        # The reference identifier appears a second time as a poseless
        # failure (a duplicated library entry), BEFORE its posed row, so
        # the reference-status lookup meets the blank pose first.
        summary_rows.insert(0, _summary("CHEMBL1", "", "failed", "0",
                                        failure_stage="ligand_preparation", message="embed failed"))
    _write(summary, ProcessingSummaryRecord.FIELDNAMES, summary_rows)
    return interactions, summary


def _fingerprint(*args):
    return subprocess.run(
        [sys.executable, "-m", "dock2md", "fingerprint", *args],
        capture_output=True, text=True,
    )


def test_fingerprint_reads_a_run_dataset_with_poseless_failures(tmp_path):
    interactions, summary = _dataset(tmp_path, duplicate_reference_failure=False)
    output = tmp_path / "fp.csv"

    result = _fingerprint("-i", str(interactions), "-s", str(summary), "-o", str(output))

    assert result.returncode == 0, result.stderr
    with output.open(newline="", encoding="utf-8") as handle:
        identifiers = [row["identifier"] for row in csv.DictReader(handle)]
    assert identifiers == ["CHEMBL1", "CHEMBL2"]


def test_reference_lookup_skips_a_poseless_row_with_the_same_identifier(tmp_path):
    interactions, summary = _dataset(tmp_path, duplicate_reference_failure=True)

    result = _fingerprint(
        "-i", str(interactions), "-s", str(summary), "-o", str(tmp_path / "fp.csv"),
        "--reference-id", "CHEMBL1", "--reference-pose", "1",
        "--comparison", str(tmp_path / "cmp.csv"),
    )

    assert result.returncode == 0, result.stderr
    with (tmp_path / "cmp.csv").open(newline="", encoding="utf-8") as handle:
        rows = {row["identifier"]: row for row in csv.DictReader(handle)}
    assert float(rows["CHEMBL2"]["jaccard_similarity"]) == 0.5
