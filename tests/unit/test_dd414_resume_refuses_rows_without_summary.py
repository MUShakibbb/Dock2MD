"""
DD-414: a resume refuses when a compound has interaction rows but no summary row.

A run killed after a compound's rows reached `interactions.csv` and
`interactions.coordinates.csv` but before its summary row was resumed with that
compound's rows written twice in both files, and nothing said so (shown with the
real writer and `read_completed_candidates` before this change: 2 -> 3 rows,
`C0, C1, C1`). The writer now stops before appending anything.
"""

from __future__ import annotations

import csv
from pathlib import Path

import pytest

from dock2md.exceptions import WriterError
from dock2md.interaction_dataset import (
    InteractionDatasetWriter, InteractionRecord, ProcessingSummaryRecord,
)
from dock2md.resume import read_completed_candidates


def _record(identifier: str, pose: int = 1) -> InteractionRecord:
    return InteractionRecord(
        identifier=identifier, pose=pose, docking_engine="vina", score_name="vina",
        score_value=-8.0, score_direction="lower_is_better", score_units="kcal/mol",
        protein_chain="A", protein_resname="TRP", protein_resnum=86,
        ligand_chain="X", ligand_resname="LIG", ligand_resnum=1,
        interaction_type="hydrophobic", protein_atom_ids="1", ligand_atom_ids="2",
        distance=3.5, angle=None, chemistry_basis="reference_smiles",
        ligand_coords=(1.0, 2.0, 3.0), protein_coords=(1.5, 2.5, 3.5),
    )


def _summary(identifier: str, index: int, status: str = "ok", pose: int = 1) -> ProcessingSummaryRecord:
    return ProcessingSummaryRecord(
        identifier=identifier, pose=pose, cid=None, ligand_source="x", status=status,
        interaction_count=1 if status == "ok" else 0, chemistry_basis="reference_smiles",
        candidate_index=index,
    )


def _bytes(paths) -> list[bytes]:
    return [Path(p).read_bytes() for p in paths]


def _outputs(csv_path: Path) -> list[Path]:
    return [
        csv_path,
        InteractionDatasetWriter.derive_summary_path(csv_path),
        InteractionDatasetWriter.derive_coordinates_path(csv_path),
    ]


def test_a_compound_killed_before_its_summary_row_is_refused_on_resume(tmp_path):
    csv_path = tmp_path / "interactions.csv"
    writer = InteractionDatasetWriter(csv_path, overwrite=True)
    writer.write_records([_record("C0")])
    writer.write_summary(_summary("C0", 0))
    writer.write_records([_record("C1")])  # killed here: no summary row for C1
    writer.close()
    assert sorted(read_completed_candidates(_outputs(csv_path)[1])) == [0]
    before = _bytes(_outputs(csv_path))

    with pytest.raises(WriterError) as excinfo:
        InteractionDatasetWriter(csv_path, resume=True)

    message = str(excinfo.value)
    assert "'C1' (1 row(s))" in message
    assert "write their rows twice" in message
    assert "resume: 'never'" in message
    assert _bytes(_outputs(csv_path)) == before  # nothing appended, nothing rewritten


def test_a_cleanly_stopped_run_still_resumes(tmp_path):
    """Every compound with rows has a summary row: the ordinary resume is unchanged."""

    csv_path = tmp_path / "interactions.csv"
    writer = InteractionDatasetWriter(csv_path, overwrite=True)
    writer.write_records([_record("C0"), _record("C0")])
    writer.write_summary(_summary("C0", 0))
    writer.write_summary(_summary("C1", 1, status="failed"))  # a failure leaves no rows
    writer.write_summary(_summary("C2", 2, status="zero_interactions"))
    writer.close()

    writer = InteractionDatasetWriter(csv_path, resume=True)
    writer.write_records([_record("C1")])
    writer.write_summary(_summary("C1", 1))
    writer.close()
    with csv_path.open(newline="", encoding="utf-8") as handle:
        assert [row["identifier"] for row in csv.DictReader(handle)] == ["C0", "C0", "C1"]


def test_a_multi_pose_run_still_resumes(tmp_path):
    """
    `run` with poses_per_compound > 1 writes every analysed pose's rows and ONE summary row, for the
    representative pose (DD-134, `run_engine/pipeline.py`). The first version of this check matched on
    (identifier, pose) and refused this ordinary resume; the review of PR #440 caught it.
    """

    csv_path = tmp_path / "interactions.csv"
    writer = InteractionDatasetWriter(csv_path, overwrite=True)
    writer.write_records([_record("C0", pose=3), _record("C0", pose=1), _record("C0", pose=2)])
    writer.write_summary(_summary("C0", 0, pose=3))  # representative pose only
    writer.close()

    InteractionDatasetWriter(csv_path, resume=True).close()


def test_rows_of_a_retried_compound_whose_only_summary_is_failed_are_refused(tmp_path):
    """A failed compound writes no rows; rows under its identifier come from a later, cut-off attempt."""

    csv_path = tmp_path / "interactions.csv"
    writer = InteractionDatasetWriter(csv_path, overwrite=True)
    writer.write_summary(_summary("C0", 0, status="failed"))
    writer.write_records([_record("C0")])  # retried on a resume, killed before its summary row
    writer.close()

    with pytest.raises(WriterError, match=r"'C0' \(1 row\(s\)\)"):
        InteractionDatasetWriter(csv_path, resume=True)
