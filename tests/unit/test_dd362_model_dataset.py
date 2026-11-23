"""
DD-362: `dock2md export-dataset` -- a finished interaction dataset as a
model-ready bundle (labels, feature matrices, pharmacophore points, card).

The interaction datasets here are written by the package's own
`InteractionDatasetWriter`, so the export is tested on files of exactly
the shape `interactions`/`run`/`screen` produce.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import csv
import json

import pytest

from dock2md.exceptions import ModelDatasetError, WriterError
from dock2md.interaction_dataset import (
    InteractionDatasetWriter,
    InteractionRecord,
    ProcessingSummaryRecord,
)
from dock2md.model_dataset import OUTPUT_FILES, export_model_dataset


def _record(identifier, resname, resnum, interaction_type, *, pose=1, distance=3.0,
            details="", feature="hydrophobic", ligand=(1.0, 2.0, 3.0), protein=(4.0, 5.0, 6.0)):
    return InteractionRecord(
        identifier=identifier, pose=pose,
        docking_engine="vina", score_name="vina_affinity", score_value=-9.0,
        score_direction="lower_is_better", score_units="kcal/mol",
        protein_chain="A", protein_resname=resname, protein_resnum=resnum,
        ligand_chain="L", ligand_resname="LIG", ligand_resnum=1,
        interaction_type=interaction_type,
        protein_atom_ids="12", ligand_atom_ids="900",
        distance=distance, angle=None, details=details, chemistry_basis="test",
        ligand_source="test",
        ligand_coords=ligand, protein_coords=protein, ligand_feature=feature,
    )


def _summary(identifier, status, count, pose=1, **extra):
    return ProcessingSummaryRecord(
        identifier=identifier, pose=pose, cid=None, ligand_source="test",
        status=status, interaction_count=count, chemistry_basis="test", **extra,
    )


@pytest.fixture
def dataset(tmp_path):
    """Four compounds: two with interactions, one with none, one failed."""
    csv_path = tmp_path / "run" / "interactions.csv"
    csv_path.parent.mkdir()
    with InteractionDatasetWriter(csv_path) as writer:
        writer.write_records([
            # A good hydrogen bond (donor-acceptor 2.9 A) and a stretched one.
            _record("CHEMBL1", "ASP", 10, "hydrogen_bond", distance=1.9,
                    details="dist_d_a=2.9;protisdon=True", feature="acceptor"),
            _record("CHEMBL1", "PHE", 20, "hydrophobic"),
        ])
        writer.write_summary(_summary("CHEMBL1", "ok", 2))
        writer.write_records([
            _record("CHEMBL2", "ASP", 10, "hydrogen_bond", distance=2.9,
                    details="dist_d_a=3.9;protisdon=False", feature="donor",
                    ligand=(7.0, 8.0, 9.0)),
        ])
        writer.write_summary(_summary("CHEMBL2", "ok", 1))
        writer.write_summary(_summary("CHEMBL3", "zero_interactions", 0))
        writer.write_summary(_summary(
            "CHEMBL4", "failed", 0, failure_stage="plip_analysis",
            exception_type="PLIPError", message="boom",
        ))
    return csv_path


_LABEL_HEADER = (
    "molecule_chembl_id,canonical_smiles,activity_type,pchembl_value,"
    "assay_chembl_id,document_chembl_id\n"
)


def _labels(path, rows):
    path.write_text(_LABEL_HEADER + "".join(row + "\n" for row in rows), encoding="utf-8")
    return path


def _rows(path):
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


# ----------------------------------------------------------------------
# Files and rows
# ----------------------------------------------------------------------


def test_writes_the_seven_files(dataset, tmp_path):
    result = export_model_dataset(dataset, tmp_path / "bundle")
    assert {path.name for path in (tmp_path / "bundle").iterdir()} == set(OUTPUT_FILES.values())
    assert (result.compounds, result.in_matrix, result.features, result.points) == (4, 3, 2, 3)
    assert result.labelled is None


def test_every_processed_compound_is_listed_and_failed_ones_are_not_rows_of_zeros(dataset, tmp_path):
    export_model_dataset(dataset, tmp_path / "bundle")
    compounds = {row["identifier"]: row for row in _rows(tmp_path / "bundle" / "compounds.csv")}
    assert set(compounds) == {"CHEMBL1", "CHEMBL2", "CHEMBL3", "CHEMBL4"}
    assert [compounds[c]["in_feature_matrix"] for c in sorted(compounds)] == ["1", "1", "1", "0"]
    assert compounds["CHEMBL4"]["status"] == "failed"
    assert compounds["CHEMBL1"]["score_value"] == "-9.0"

    matrix = {row["identifier"]: row for row in _rows(tmp_path / "bundle" / "features_binary.csv")}
    assert set(matrix) == {"CHEMBL1", "CHEMBL2", "CHEMBL3"}
    assert matrix["CHEMBL3"]["A:ASP10:hydrogen_bond"] == "0"
    assert matrix["CHEMBL3"]["A:PHE20:hydrophobic"] == "0"


def test_a_compound_that_never_docked_is_listed_without_a_pose(tmp_path):
    # `run` writes a docking failure or a filter rejection with pose=None
    # (DD-369). The 2026-10-14 live AChE export failed on exactly this row.
    csv_path = tmp_path / "run" / "interactions.csv"
    csv_path.parent.mkdir()
    with InteractionDatasetWriter(csv_path) as writer:
        writer.write_records([_record("CHEMBL1", "PHE", 20, "hydrophobic")])
        writer.write_summary(_summary("CHEMBL1", "ok", 1))
        writer.write_summary(_summary(
            "CHEMBL9", "failed", 0, pose=None, failure_stage="docking_execution",
            exception_type="DockingRunnerError", message="Vina execution failed",
        ))
        writer.write_summary(_summary(
            "CHEMBL8", "filtered", 0, pose=None, failure_stage="property_filter",
            message="MW 640 > 500",
        ))
    actives = _labels(tmp_path / "act.csv", [
        "CHEMBL1,C,IC50,8.0,A1,D1", "CHEMBL9,CC,IC50,9.0,A2,D2",
    ])

    result = export_model_dataset(csv_path, tmp_path / "bundle", actives=actives)

    compounds = {row["identifier"]: row for row in _rows(tmp_path / "bundle" / "compounds.csv")}
    assert (result.compounds, result.in_matrix) == (3, 1)
    assert compounds["CHEMBL9"]["pose"] == ""
    assert compounds["CHEMBL9"]["status"] == "failed"
    assert compounds["CHEMBL9"]["in_feature_matrix"] == "0"
    assert compounds["CHEMBL9"]["activity_class"] == "active"
    assert compounds["CHEMBL8"]["status"] == "filtered"
    assert {row["identifier"] for row in _rows(tmp_path / "bundle" / "features_binary.csv")} == {"CHEMBL1"}


def test_the_two_matrices_share_rows_and_columns_and_differ_only_in_grade(dataset, tmp_path):
    export_model_dataset(dataset, tmp_path / "bundle")
    binary = _rows(tmp_path / "bundle" / "features_binary.csv")
    quality = _rows(tmp_path / "bundle" / "features_quality.csv")
    assert [list(row) for row in binary] == [list(row) for row in quality]
    assert [row["identifier"] for row in binary] == [row["identifier"] for row in quality]

    by_id = {row["identifier"]: row for row in quality}
    hbond = "A:ASP10:hydrogen_bond"
    # Graded on the donor-acceptor distance in `details`, not on the
    # hydrogen-acceptor `distance` column: 2.9 A is ideal, 3.9 A is not.
    assert float(by_id["CHEMBL1"][hbond]) == 1.0
    assert 0.0 < float(by_id["CHEMBL2"][hbond]) < 1.0
    assert float(by_id["CHEMBL3"][hbond]) == 0.0
    # Present in both, so the binary matrix cannot tell them apart.
    assert {row["identifier"]: row[hbond] for row in binary} == {
        "CHEMBL1": "1", "CHEMBL2": "1", "CHEMBL3": "0",
    }


def test_an_interaction_at_the_detection_cutoff_is_present_but_graded_zero(tmp_path):
    """DD-428: a hydrogen bond at donor-acceptor 4.1 A (the cutoff) is in the binary matrix and grades 0,
    so the quality matrix alone cannot tell it from an absent one; the card says to read the binary one."""
    csv_path = tmp_path / "run" / "interactions.csv"
    csv_path.parent.mkdir()
    with InteractionDatasetWriter(csv_path) as writer:
        writer.write_records([
            _record("CHEMBL1", "ASP", 10, "hydrogen_bond", distance=3.4,
                    details="dist_d_a=4.10;protisdon=True", feature="acceptor"),
            _record("CHEMBL1", "PHE", 20, "hydrophobic"),
        ])
        writer.write_summary(_summary("CHEMBL1", "ok", 2))

    export_model_dataset(csv_path, tmp_path / "bundle")

    hbond = "A:ASP10:hydrogen_bond"
    assert _rows(tmp_path / "bundle" / "features_binary.csv")[0][hbond] == "1"
    assert float(_rows(tmp_path / "bundle" / "features_quality.csv")[0][hbond]) == 0.0
    card = (tmp_path / "bundle" / "DATASET_CARD.md").read_text()
    assert "present exactly at the detection cutoff" in card and "take presence from `features_binary.csv`" in card


# ----------------------------------------------------------------------
# Feature schema
# ----------------------------------------------------------------------


def test_the_written_schema_gives_another_dataset_the_same_columns(dataset, tmp_path):
    export_model_dataset(dataset, tmp_path / "train")

    other = tmp_path / "other" / "interactions.csv"
    other.parent.mkdir()
    with InteractionDatasetWriter(other) as writer:
        writer.write_records([_record("X1", "TRP", 30, "pi_stacking", feature="aromatic"),
                              _record("X1", "PHE", 20, "hydrophobic")])
        writer.write_summary(_summary("X1", "ok", 2))

    export_model_dataset(
        other, tmp_path / "test",
        feature_schema_input=tmp_path / "train" / "feature_schema.csv",
    )
    train = _rows(tmp_path / "train" / "features_binary.csv")
    test = _rows(tmp_path / "test" / "features_binary.csv")
    assert list(test[0]) == list(train[0])
    assert test[0]["A:PHE20:hydrophobic"] == "1"
    assert test[0]["A:ASP10:hydrogen_bond"] == "0"

    manifest = json.loads((tmp_path / "test" / "dataset_manifest.json").read_text())
    assert manifest["features"]["mode"] == "fixed"
    assert manifest["features"]["observed_outside_schema"] == ["A:TRP30:pi_stacking"]


def test_a_dataset_with_no_feature_at_all_is_refused(tmp_path):
    csv_path = tmp_path / "interactions.csv"
    with InteractionDatasetWriter(csv_path) as writer:
        writer.write_summary(_summary("C1", "zero_interactions", 0))
    with pytest.raises(ModelDatasetError, match="no interaction feature"):
        export_model_dataset(csv_path, tmp_path / "bundle")
    assert not (tmp_path / "bundle").exists()


# ----------------------------------------------------------------------
# Activity labels
# ----------------------------------------------------------------------


def test_labels_are_one_row_per_compound_with_the_spread_beside_the_median(dataset, tmp_path):
    actives = _labels(tmp_path / "actives.csv", [
        "CHEMBL1,CCO,IC50,8.0,A1,D1",
        "CHEMBL1,CCO,Ki,7.0,A2,D1",
        "CHEMBL1,CCO,IC50,6.0,A3,D2",
        "CHEMBL1,CCO,IC50,,A4,D2",      # censored: no pChEMBL from ChEMBL
        "CHEMBL9,CCC,IC50,9.0,A1,D1",   # not in the dataset
    ])
    inactives = _labels(tmp_path / "inactives.csv", ["CHEMBL2,CCN,IC50,,A1,D1"])
    result = export_model_dataset(dataset, tmp_path / "bundle", actives=actives, inactives=inactives)
    assert result.labelled == 2

    compounds = {row["identifier"]: row for row in _rows(tmp_path / "bundle" / "compounds.csv")}
    one = compounds["CHEMBL1"]
    assert one["activity_class"] == "active"
    assert (one["pchembl_median"], one["pchembl_min"], one["pchembl_max"]) == ("7.0", "6.0", "8.0")
    assert (one["n_activity_records"], one["n_pchembl_values"]) == ("4", "3")
    assert (one["activity_types"], one["n_assays"], one["n_documents"]) == ("IC50;Ki", "4", "2")
    assert one["canonical_smiles"] == "CCO"

    two = compounds["CHEMBL2"]
    assert two["activity_class"] == "inactive"
    assert two["pchembl_median"] == "" and two["n_pchembl_values"] == "0"

    assert compounds["CHEMBL3"]["activity_class"] == ""

    manifest = json.loads((tmp_path / "bundle" / "dataset_manifest.json").read_text())
    assert manifest["labels"]["identifiers_matched"] == 2
    assert manifest["labels"]["identifiers_unmatched"] == 2
    assert manifest["labels"]["activity_molecules_not_in_dataset"] == 1


def test_a_compound_in_both_files_is_a_conflict_not_a_choice(dataset, tmp_path):
    actives = _labels(tmp_path / "actives.csv", ["CHEMBL1,CCO,IC50,8.0,A1,D1"])
    inactives = _labels(tmp_path / "inactives.csv", ["CHEMBL1,CCO,IC50,,A2,D1"])
    export_model_dataset(dataset, tmp_path / "bundle", actives=actives, inactives=inactives)
    compounds = {row["identifier"]: row for row in _rows(tmp_path / "bundle" / "compounds.csv")}
    assert compounds["CHEMBL1"]["activity_class"] == "conflict"


def test_an_activity_file_that_labels_nothing_is_refused(dataset, tmp_path):
    actives = _labels(tmp_path / "actives.csv", ["chembl1,CCO,IC50,8.0,A1,D1"])  # wrong case
    with pytest.raises(ModelDatasetError, match="no compound would be labelled"):
        export_model_dataset(dataset, tmp_path / "bundle", actives=actives)
    assert not (tmp_path / "bundle").exists()


def test_an_activity_file_without_the_id_column_is_refused(dataset, tmp_path):
    bad = tmp_path / "bad.csv"
    bad.write_text("name,pchembl_value\nCHEMBL1,8.0\n", encoding="utf-8")
    with pytest.raises(ModelDatasetError, match="molecule_chembl_id"):
        export_model_dataset(dataset, tmp_path / "bundle", actives=bad)


def test_a_non_numeric_pchembl_is_refused(dataset, tmp_path):
    actives = _labels(tmp_path / "actives.csv", ["CHEMBL1,CCO,IC50,high,A1,D1"])
    with pytest.raises(ModelDatasetError, match="not a number"):
        export_model_dataset(dataset, tmp_path / "bundle", actives=actives)


# ----------------------------------------------------------------------
# Pharmacophore points
# ----------------------------------------------------------------------


def test_points_carry_the_ligand_role_position_and_feature_column(dataset, tmp_path):
    export_model_dataset(dataset, tmp_path / "bundle")
    points = _rows(tmp_path / "bundle" / "pharmacophore_points.csv")
    assert [(p["identifier"], p["feature_type"]) for p in points] == [
        ("CHEMBL1", "acceptor"), ("CHEMBL1", "hydrophobic"), ("CHEMBL2", "donor"),
    ]
    donor = points[2]
    assert (donor["x"], donor["y"], donor["z"]) == ("7.0", "8.0", "9.0")
    assert (donor["partner_x"], donor["partner_y"], donor["partner_z"]) == ("4.0", "5.0", "6.0")
    assert donor["feature_key"] == "A:ASP10:hydrogen_bond"
    # The donor-acceptor distance, as in the matrices.
    assert donor["distance"] == "3.9"
    columns = set(_rows(tmp_path / "bundle" / "features_binary.csv")[0])
    assert {p["feature_key"] for p in points} <= columns


def test_a_dataset_without_coordinates_exports_without_points(dataset, tmp_path):
    InteractionDatasetWriter.derive_coordinates_path(dataset).unlink()
    result = export_model_dataset(dataset, tmp_path / "bundle")
    assert result.points is None
    assert not (tmp_path / "bundle" / "pharmacophore_points.csv").exists()
    assert "No `pharmacophore_points.csv`" in (tmp_path / "bundle" / "DATASET_CARD.md").read_text()


def test_a_coordinates_file_that_does_not_line_up_is_refused(dataset, tmp_path):
    sidecar = InteractionDatasetWriter.derive_coordinates_path(dataset)
    lines = sidecar.read_text(encoding="utf-8").splitlines()

    sidecar.write_text("\n".join(lines[:-1]) + "\n", encoding="utf-8")
    with pytest.raises(ModelDatasetError, match="row for row"):
        export_model_dataset(dataset, tmp_path / "bundle")

    sidecar.write_text("\n".join([lines[0], lines[2], lines[1], lines[3]]) + "\n", encoding="utf-8")
    with pytest.raises(ModelDatasetError, match="same interaction"):
        export_model_dataset(dataset, tmp_path / "bundle")
    assert not (tmp_path / "bundle").exists()


# ----------------------------------------------------------------------
# Safety and determinism
# ----------------------------------------------------------------------


def test_existing_files_are_not_replaced_without_overwrite(dataset, tmp_path):
    export_model_dataset(dataset, tmp_path / "bundle")
    card = tmp_path / "bundle" / "DATASET_CARD.md"
    card.write_text("mine\n", encoding="utf-8")
    with pytest.raises(WriterError):
        export_model_dataset(dataset, tmp_path / "bundle")
    assert card.read_text(encoding="utf-8") == "mine\n"
    export_model_dataset(dataset, tmp_path / "bundle", overwrite=True)
    assert card.read_text(encoding="utf-8") != "mine\n"


def test_the_inputs_are_not_modified_and_the_export_is_deterministic(dataset, tmp_path):
    inputs = sorted(dataset.parent.iterdir())
    before = {path: path.read_bytes() for path in inputs}
    export_model_dataset(dataset, tmp_path / "a")
    export_model_dataset(dataset, tmp_path / "b")
    assert {path: path.read_bytes() for path in sorted(dataset.parent.iterdir())} == before
    for name in OUTPUT_FILES.values():
        assert (tmp_path / "a" / name).read_bytes() == (tmp_path / "b" / name).read_bytes(), name


def test_the_manifest_pins_every_input_by_checksum(dataset, tmp_path):
    import hashlib

    export_model_dataset(dataset, tmp_path / "bundle")
    manifest = json.loads((tmp_path / "bundle" / "dataset_manifest.json").read_text())
    assert set(manifest["inputs"]) == {"interactions", "summary", "interaction_coordinates"}
    assert manifest["inputs"]["interactions"]["sha256"] == hashlib.sha256(
        dataset.read_bytes()
    ).hexdigest()
    assert manifest["rows"]["status"] == {"failed": 1, "ok": 2, "zero_interactions": 1}


def test_cli_command(dataset, tmp_path, monkeypatch, capsys):
    import sys

    from dock2md.cli import main

    monkeypatch.setattr(sys, "argv", [
        "dock2md", "export-dataset", "-i", str(dataset), "-o", str(tmp_path / "bundle"),
    ])
    assert main() == 0
    out = capsys.readouterr().out
    assert "compound/pose rows:   4" in out
    assert "pharmacophore points: 3" in out
    assert (tmp_path / "bundle" / "DATASET_CARD.md").exists()


def _write_3d_sdf(path, smiles, seed=7):
    from rdkit import Chem
    from rdkit.Chem import AllChem

    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    assert AllChem.EmbedMolecule(mol, randomSeed=seed) == 0
    writer = Chem.SDWriter(str(path))
    writer.write(mol)
    writer.close()


def test_smiles_come_from_the_activity_file_first_then_the_runs_ligand_sdf(tmp_path, dataset):
    from rdkit import Chem

    ligands = tmp_path / "run" / "ligands"
    ligands.mkdir()
    _write_3d_sdf(ligands / "CHEMBL1.sdf", "CCCO")       # loses to the activity file's SMILES
    _write_3d_sdf(ligands / "CHEMBL2.sdf", "C[C@H](N)O")  # no label: SMILES from the docked 3-D structure
    actives = _labels(tmp_path / "actives.csv", ["CHEMBL1,CCO,IC50,7.0,A1,D1"])

    export_model_dataset(dataset, tmp_path / "bundle", actives=actives)

    compounds = {row["identifier"]: row for row in _rows(tmp_path / "bundle" / "compounds.csv")}
    assert (compounds["CHEMBL1"]["canonical_smiles"], compounds["CHEMBL1"]["smiles_source"]) == ("CCO", "activity_file")
    expected = Chem.MolToSmiles(Chem.MolFromSmiles("C[C@H](N)O"))
    assert (compounds["CHEMBL2"]["canonical_smiles"], compounds["CHEMBL2"]["smiles_source"]) == (expected, "ligand_sdf")
    assert (compounds["CHEMBL3"]["canonical_smiles"], compounds["CHEMBL3"]["smiles_source"]) == ("", "")
    manifest = json.loads((tmp_path / "bundle" / "dataset_manifest.json").read_text())
    assert manifest["rows"]["smiles_source"] == {"activity_file": 1, "ligand_sdf": 1, "none": 2}
    assert "smiles_source = ligand_sdf" in (tmp_path / "bundle" / "DATASET_CARD.md").read_text()
