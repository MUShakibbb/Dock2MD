"""
DD-469 / issue #514: the three dataset files carry their header on disk as soon
as the writer is opened, not at the first interaction row.

A run killed before any compound produced an interaction row (a dock-only run
never does) used to leave a zero-byte `interactions.csv`, and resume refused it
as a header mismatch.
"""

from __future__ import annotations

from dock2md.interaction_dataset import (
    InteractionDatasetWriter,
    InteractionRecord,
    ProcessingSummaryRecord,
)


def test_headers_are_on_disk_before_the_writer_is_closed(tmp_path):
    csv_path = tmp_path / "interactions.csv"
    writer = InteractionDatasetWriter(csv_path)  # never closed: a killed run
    try:
        paths = [
            csv_path,
            InteractionDatasetWriter.derive_summary_path(csv_path),
            InteractionDatasetWriter.derive_coordinates_path(csv_path),
        ]
        for path in paths:
            assert path.stat().st_size > 0, f"{path.name} is empty"
        header = csv_path.read_text(encoding="utf-8").splitlines()[0]
        assert header.split(",") == list(InteractionRecord.FIELDNAMES)
    finally:
        writer.close()


def test_a_killed_run_with_no_interaction_rows_can_be_resumed(tmp_path):
    csv_path = tmp_path / "interactions.csv"
    first = InteractionDatasetWriter(csv_path)  # never closed: a killed run
    try:
        # What a dock-only run writes per compound: a summary row, no interactions.
        first.write_summary(ProcessingSummaryRecord(
            identifier="C1", pose=1, cid=None, ligand_source="explicit_ligand",
            status="docked", interaction_count=0, chemistry_basis="reference_chemistry",
            candidate_index=0,
        ))
        resumed = InteractionDatasetWriter(csv_path, resume=True)
        resumed.close()
    finally:
        first.close()
