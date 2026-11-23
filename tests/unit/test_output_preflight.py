"""
Unit tests for output_preflight.py, and integration-level output-
safety tests for InteractionDatasetWriter / FingerprintEngine's
preflight ordering. All use tmp_path -- no fixed /tmp paths, no
network, no RDKit/PLIP.
"""

from __future__ import annotations

import pytest

from dock2md.exceptions import WriterError
from dock2md.fingerprint_engine import FingerprintEngine
from dock2md.interaction_dataset import InteractionDatasetWriter
from dock2md.output_preflight import (
    check_existing_outputs,
    check_output_collisions,
    preflight_outputs,
)
from dock2md.utils import FingerprintConfig


# ==========================================================
# output_preflight.py primitives
# ==========================================================


def test_collision_rejected_same_path(tmp_path):
    path = tmp_path / "same.csv"
    with pytest.raises(WriterError, match="collision"):
        check_output_collisions({"a": path, "b": path})


def test_collision_rejected_dot_dot_equivalent_path(tmp_path):
    (tmp_path / "sub").mkdir()
    direct = tmp_path / "results.csv"
    via_dotdot = tmp_path / "sub" / ".." / "results.csv"
    with pytest.raises(WriterError, match="collision"):
        check_output_collisions({"a": direct, "b": via_dotdot})


def test_no_collision_for_distinct_paths(tmp_path):
    check_output_collisions({"a": tmp_path / "a.csv", "b": tmp_path / "b.csv"})


def test_existing_output_blocks_without_overwrite(tmp_path):
    existing = tmp_path / "out.csv"
    existing.write_text("pre-existing")
    with pytest.raises(WriterError, match="already exist"):
        check_existing_outputs({"out": existing})


def test_existing_output_allowed_with_overwrite(tmp_path):
    existing = tmp_path / "out.csv"
    existing.write_text("pre-existing")
    preflight_outputs({"out": existing}, overwrite=True)  # must not raise


def test_collision_still_rejected_with_overwrite_true(tmp_path):
    path = tmp_path / "same.csv"
    with pytest.raises(WriterError, match="collision"):
        preflight_outputs({"a": path, "b": path}, overwrite=True)


def test_unrelated_files_untouched_by_preflight(tmp_path):
    unrelated = tmp_path / "notes.txt"
    unrelated.write_text("keep me")
    check_output_collisions({"a": tmp_path / "a.csv"})
    assert unrelated.read_text() == "keep me"


# ==========================================================
# InteractionDatasetWriter preflight ordering
# ==========================================================


def test_existing_interactions_csv_blocks_before_summary_written(tmp_path):
    csv_path = tmp_path / "interactions.csv"
    csv_path.write_text("PRE-EXISTING")

    with pytest.raises(WriterError):
        InteractionDatasetWriter(csv_path, overwrite=False)

    summary_path = InteractionDatasetWriter.derive_summary_path(csv_path)
    assert not summary_path.exists()
    assert csv_path.read_text() == "PRE-EXISTING"


def test_existing_summary_csv_blocks_before_interactions_csv_created(tmp_path):
    csv_path = tmp_path / "interactions.csv"
    summary_path = InteractionDatasetWriter.derive_summary_path(csv_path)
    summary_path.write_text("PRE-EXISTING SUMMARY")

    with pytest.raises(WriterError):
        InteractionDatasetWriter(csv_path, overwrite=False)

    assert not csv_path.exists()
    assert summary_path.read_text() == "PRE-EXISTING SUMMARY"


def test_overwrite_replaces_both_planned_outputs(tmp_path):
    csv_path = tmp_path / "interactions.csv"
    summary_path = InteractionDatasetWriter.derive_summary_path(csv_path)
    csv_path.write_text("OLD MAIN")
    summary_path.write_text("OLD SUMMARY")

    writer = InteractionDatasetWriter(csv_path, overwrite=True)
    writer.close()

    assert csv_path.exists()
    assert summary_path.exists()
    assert csv_path.read_text() != "OLD MAIN"


# ==========================================================
# FingerprintEngine preflight ordering
# ==========================================================


def test_fingerprint_later_output_conflict_blocks_before_sparse_csv(tmp_path):
    interactions_csv = tmp_path / "interactions.csv"
    summary_csv = tmp_path / "interactions.summary.csv"
    interactions_csv.write_text(
        "identifier,pose,score_value,protein_chain,protein_resname,protein_resnum,"
        "ligand_chain,ligand_resname,ligand_resnum,interaction_type,protein_atom_ids,"
        "ligand_atom_ids,distance,angle,source,ligand_source,details\n"
    )
    summary_csv.write_text(
        "identifier,pose,cid,ligand_source,status,interaction_count,"
        "failure_stage,exception_type,message\n"
    )

    sparse_output = tmp_path / "fingerprints.csv"
    matrix_output = tmp_path / "matrix.csv"
    matrix_output.write_text("PRE-EXISTING MATRIX")  # the LATER-requested output

    config = FingerprintConfig(
        interactions_csv=interactions_csv,
        summary_csv=summary_csv,
        output=sparse_output,
        matrix=matrix_output,
    )

    with pytest.raises(WriterError, match="already exist"):
        FingerprintEngine(config).run()

    assert not sparse_output.exists()  # never created, despite being listed first
    assert matrix_output.read_text() == "PRE-EXISTING MATRIX"
