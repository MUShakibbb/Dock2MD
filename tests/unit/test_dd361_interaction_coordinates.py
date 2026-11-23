"""
DD-361: interaction coordinates are kept and written to a row-aligned
sidecar, `interactions.coordinates.csv`, without changing interactions.csv.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import csv
import logging

import pytest

from dock2md.exceptions import WriterError
from dock2md.interaction_dataset import (
    InteractionDatasetWriter,
    InteractionRecord,
    ProcessingSummaryRecord,
    normalize_coordinate,
)


def _record(identifier="cpd1", resnum=10, **overrides) -> InteractionRecord:
    fields = dict(
        identifier=identifier, pose=1,
        docking_engine=None, score_name=None, score_value=None,
        score_direction=None, score_units=None,
        protein_chain="A", protein_resname="ASP", protein_resnum=resnum,
        ligand_chain="L", ligand_resname="LIG", ligand_resnum=1,
        interaction_type="hydrogen_bond",
        protein_atom_ids="12", ligand_atom_ids="900",
        distance=2.9, angle=160.0, chemistry_basis="test",
        ligand_coords=(1.0, 2.0, 3.0), protein_coords=(4.0, 5.0, 6.0),
    )
    fields.update(overrides)
    return InteractionRecord(**fields)


def _summary(identifier="cpd1", count=1) -> ProcessingSummaryRecord:
    return ProcessingSummaryRecord(
        identifier=identifier, pose=1, cid=None, ligand_source="test",
        status="ok", interaction_count=count, chemistry_basis="test",
    )


def _rows(path):
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


# ----------------------------------------------------------------------
# normalize_coordinate
# ----------------------------------------------------------------------


def test_group_centre_float_noise_is_rounded_to_file_precision():
    # The literal values real PLIP 3.0.0 returned for a carboxylate centre.
    assert normalize_coordinate((40.248, 45.873000000000005, 7.221500000000001)) == (
        40.248, 45.873, 7.222,
    )


def test_absent_point_stays_absent():
    assert normalize_coordinate(None) is None


@pytest.mark.parametrize("bad", [(1.0, 2.0), (1.0, 2.0, 3.0, 4.0), ("a", 1.0, 2.0), 5.0,
                                 (1.0, float("nan"), 2.0), (1.0, float("inf"), 2.0)])
def test_a_present_but_malformed_point_is_refused(bad):
    with pytest.raises(WriterError):
        normalize_coordinate(bad)


# ----------------------------------------------------------------------
# Schema: interactions.csv is untouched
# ----------------------------------------------------------------------


def test_coordinates_are_not_interaction_csv_columns():
    assert not any("coord" in name or name.endswith(("_x", "_y", "_z"))
                   for name in InteractionRecord.FIELDNAMES)
    assert set(_record().to_row()) == set(InteractionRecord.FIELDNAMES)


def test_coordinate_row_repeats_the_identifying_columns():
    row = _record().to_coordinate_row()
    assert tuple(row) == InteractionRecord.COORDINATE_FIELDNAMES
    assert (row["ligand_x"], row["ligand_y"], row["ligand_z"]) == (1.0, 2.0, 3.0)
    assert (row["protein_x"], row["protein_y"], row["protein_z"]) == (4.0, 5.0, 6.0)
    assert (row["water_x"], row["water_y"], row["water_z"]) == ("", "", "")
    assert row["identifier"] == "cpd1" and row["protein_atom_ids"] == "12"


def test_a_record_without_points_writes_blanks_not_zeros():
    row = _record(ligand_coords=None, protein_coords=None).to_coordinate_row()
    assert {row[f"{side}_{axis}"] for side in ("ligand", "protein", "water") for axis in "xyz"} == {""}


# ----------------------------------------------------------------------
# Writer
# ----------------------------------------------------------------------


def test_naming_rule():
    from pathlib import Path
    assert InteractionDatasetWriter.derive_coordinates_path(Path("out/interactions.csv")) == Path(
        "out/interactions.coordinates.csv"
    )


def test_sidecar_is_row_aligned_with_interactions_csv(tmp_path):
    csv_path = tmp_path / "interactions.csv"
    with InteractionDatasetWriter(csv_path) as writer:
        writer.write_records([_record(resnum=10), _record(resnum=11, water_coords=(7.0, 8.0, 9.0))])
        writer.write_summary(_summary(count=2))
        writer.write_records([])  # a zero-interaction compound adds no rows
        writer.write_records([_record(identifier="cpd2", resnum=12)])
        coordinates_path = writer.coordinates_path

    interactions, coordinates = _rows(csv_path), _rows(coordinates_path)
    assert len(interactions) == len(coordinates) == 3
    for left, right in zip(interactions, coordinates):
        for key in InteractionRecord.COORDINATE_KEY_FIELDNAMES:
            assert left[key] == right[key]
    assert coordinates[1]["water_z"] == "9.0"
    assert list(interactions[0]) == list(InteractionRecord.FIELDNAMES)


def test_a_malformed_point_leaves_both_files_without_the_compound(tmp_path):
    csv_path = tmp_path / "interactions.csv"
    with InteractionDatasetWriter(csv_path) as writer:
        with pytest.raises(WriterError):
            writer.write_records([_record(), _record(ligand_coords=(1.0, 2.0))])
        coordinates_path = writer.coordinates_path
    assert _rows(csv_path) == [] and _rows(coordinates_path) == []


def test_an_existing_coordinates_file_is_not_silently_replaced(tmp_path):
    csv_path = tmp_path / "interactions.csv"
    stale = InteractionDatasetWriter.derive_coordinates_path(csv_path)
    stale.write_text("stale\n", encoding="utf-8")
    with pytest.raises(Exception) as raised:
        InteractionDatasetWriter(csv_path)
    assert stale.name in str(raised.value)
    assert stale.read_text(encoding="utf-8") == "stale\n"
    assert not csv_path.exists()

    with InteractionDatasetWriter(csv_path, overwrite=True) as writer:
        writer.write_records([_record()])
    assert len(_rows(stale)) == 1


def test_resume_appends_to_an_existing_coordinates_file(tmp_path):
    csv_path = tmp_path / "interactions.csv"
    with InteractionDatasetWriter(csv_path) as writer:
        writer.write_records([_record()])
        writer.write_summary(_summary())
    with InteractionDatasetWriter(csv_path, resume=True) as writer:
        writer.write_records([_record(identifier="cpd2")])
        writer.write_summary(_summary("cpd2"))
        coordinates_path = writer.coordinates_path

    assert [row["identifier"] for row in _rows(coordinates_path)] == ["cpd1", "cpd2"]
    assert [row["identifier"] for row in _rows(csv_path)] == ["cpd1", "cpd2"]


def test_resume_of_a_dataset_without_coordinates_starts_no_partial_file(tmp_path, caplog):
    csv_path = tmp_path / "interactions.csv"
    with InteractionDatasetWriter(csv_path) as writer:
        writer.write_records([_record()])
        writer.write_summary(_summary())
    sidecar = InteractionDatasetWriter.derive_coordinates_path(csv_path)
    sidecar.unlink()  # as written before DD-361

    with caplog.at_level(logging.WARNING, logger="dock2md.interaction_dataset"):
        with InteractionDatasetWriter(csv_path, resume=True) as writer:
            writer.write_records([_record(identifier="cpd2")])
            writer.write_summary(_summary("cpd2"))
            assert writer.coordinates_path is None

    assert not sidecar.exists()
    assert "no coordinates file" in caplog.text
    assert [row["identifier"] for row in _rows(csv_path)] == ["cpd1", "cpd2"]


def test_resume_refuses_a_coordinates_file_with_another_schema(tmp_path):
    csv_path = tmp_path / "interactions.csv"
    with InteractionDatasetWriter(csv_path) as writer:
        writer.write_records([_record()])
        writer.write_summary(_summary())
    sidecar = InteractionDatasetWriter.derive_coordinates_path(csv_path)
    sidecar.write_text("identifier,pose,x,y,z\n", encoding="utf-8")
    with pytest.raises(WriterError):
        InteractionDatasetWriter(csv_path, resume=True)


# ----------------------------------------------------------------------
# --interactions-csv-input: the coordinates file travels with the dataset
# ----------------------------------------------------------------------


def _finished_dataset(directory):
    csv_path = directory / "interactions.csv"
    directory.mkdir(parents=True)
    with InteractionDatasetWriter(csv_path) as writer:
        writer.write_records([_record()])
        writer.write_summary(_summary())
    return csv_path


def test_csv_input_mode_copies_the_coordinates_file_when_the_source_has_one(tmp_path):
    from dock2md.interactions_engine import InteractionsConfig, InteractionsEngine

    source = _finished_dataset(tmp_path / "source")
    output = tmp_path / "out" / "interactions.csv"
    InteractionsEngine(InteractionsConfig(interactions_csv_input=source, csv_output=output)).run()

    copied = InteractionDatasetWriter.derive_coordinates_path(output)
    assert copied.read_text(encoding="utf-8") == (
        InteractionDatasetWriter.derive_coordinates_path(source).read_text(encoding="utf-8")
    )


def test_csv_input_mode_accepts_a_source_written_before_coordinates_existed(tmp_path):
    from dock2md.interactions_engine import InteractionsConfig, InteractionsEngine

    source = _finished_dataset(tmp_path / "source")
    InteractionDatasetWriter.derive_coordinates_path(source).unlink()
    output = tmp_path / "out" / "interactions.csv"
    InteractionsEngine(InteractionsConfig(interactions_csv_input=source, csv_output=output)).run()

    assert output.exists()
    assert not InteractionDatasetWriter.derive_coordinates_path(output).exists()


def test_an_existing_coordinates_file_stops_a_run_before_any_work(tmp_path):
    from dock2md.interactions_engine import InteractionsConfig, InteractionsEngine

    source = _finished_dataset(tmp_path / "source")
    output = tmp_path / "out" / "interactions.csv"
    output.parent.mkdir()
    stale = InteractionDatasetWriter.derive_coordinates_path(output)
    stale.write_text("stale\n", encoding="utf-8")

    with pytest.raises(Exception) as raised:
        InteractionsEngine(InteractionsConfig(interactions_csv_input=source, csv_output=output)).run()
    assert stale.name in str(raised.value)
    assert not output.exists()
    assert stale.read_text(encoding="utf-8") == "stale\n"
