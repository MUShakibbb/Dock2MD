"""
DD-503: generalize `export-dataset` activity label ID column resolution
(`molecule_chembl_id` default, `identifier` auto-detection, explicit
`--label-id-column` override) and align the shipped `model_dataset.yaml`
`pharmacophore: false` default with Experimental status.
"""

from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import pytest
import yaml

from dock2md import model_dataset_template as template_module
from dock2md.cli import CLI
from dock2md.exceptions import ModelDatasetError
from dock2md.interaction_dataset import (
    InteractionDatasetWriter,
    InteractionRecord,
    ProcessingSummaryRecord,
)
from dock2md.model_dataset import export_model_dataset
from dock2md.model_dataset_template import load_model_dataset_config

TEMPLATES = Path(__file__).resolve().parents[2] / "src" / "dock2md" / "templates"


def _rows(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def _record(identifier: str, resname: str = "ASP", resnum: int = 10) -> InteractionRecord:
    return InteractionRecord(
        identifier=identifier, pose=1,
        docking_engine="vina", score_name="vina_affinity", score_value=-8.5,
        score_direction="lower_is_better", score_units="kcal/mol",
        protein_chain="A", protein_resname=resname, protein_resnum=resnum,
        ligand_chain="L", ligand_resname="LIG", ligand_resnum=1,
        interaction_type="hydrophobic",
        protein_atom_ids="12", ligand_atom_ids="900",
        distance=3.5, angle=None, details="", chemistry_basis="test",
        ligand_source="test",
        ligand_coords=(1.0, 2.0, 3.0), protein_coords=(4.0, 5.0, 6.0),
        ligand_feature="hydrophobic",
    )


def _summary(identifier: str, status: str = "ok", count: int = 1) -> ProcessingSummaryRecord:
    return ProcessingSummaryRecord(
        identifier=identifier, pose=1, cid=None, ligand_source="test",
        status=status, interaction_count=count, chemistry_basis="test",
    )


@pytest.fixture
def dataset(tmp_path: Path) -> Path:
    csv_path = tmp_path / "run" / "interactions.csv"
    csv_path.parent.mkdir()
    with InteractionDatasetWriter(csv_path) as writer:
        writer.write_records([_record("BDB1"), _record("BDB2"), _record("BDB3")])
        writer.write_summary(_summary("BDB1"))
        writer.write_summary(_summary("BDB2"))
        writer.write_summary(_summary("BDB3"))
        writer.write_summary(_summary("BDB4", status="zero_interactions", count=0))
    return csv_path


def test_auto_detects_identifier_column_for_non_chembl_csvs(dataset: Path, tmp_path: Path) -> None:
    actives = tmp_path / "actives.csv"
    decoys = tmp_path / "decoys.csv"
    actives.write_text("identifier,activity\nBDB1,1\nBDB3,1\n", encoding="utf-8")
    decoys.write_text("identifier,activity\nBDB2,0\nBDB3,0\n", encoding="utf-8")

    result = export_model_dataset(dataset, tmp_path / "bundle", actives=actives, inactives=decoys)
    assert result.labelled == 3

    compounds = {row["identifier"]: row for row in _rows(tmp_path / "bundle" / "compounds.csv")}
    assert compounds["BDB1"]["activity_class"] == "active"
    assert compounds["BDB2"]["activity_class"] == "inactive"
    assert compounds["BDB3"]["activity_class"] == "conflict"
    assert compounds["BDB4"]["activity_class"] == ""

    manifest = json.loads((tmp_path / "bundle" / "dataset_manifest.json").read_text(encoding="utf-8"))
    assert manifest["labels"]["id_column"] == "identifier"
    assert manifest["labels"]["identifiers_matched"] == 3
    assert manifest["labels"]["identifiers_unmatched"] == 1


def test_prefers_molecule_chembl_id_over_identifier_when_both_exist(dataset: Path, tmp_path: Path) -> None:
    actives = tmp_path / "both.csv"
    actives.write_text("molecule_chembl_id,identifier\nBDB1,WRONG\n", encoding="utf-8")

    export_model_dataset(dataset, tmp_path / "bundle", actives=actives)
    compounds = {row["identifier"]: row for row in _rows(tmp_path / "bundle" / "compounds.csv")}
    assert compounds["BDB1"]["activity_class"] == "active"
    manifest = json.loads((tmp_path / "bundle" / "dataset_manifest.json").read_text(encoding="utf-8"))
    assert manifest["labels"]["id_column"] == "molecule_chembl_id"


def test_explicit_label_id_column_via_api_and_cli(dataset: Path, tmp_path: Path, monkeypatch) -> None:
    from dock2md.cli import main

    actives = tmp_path / "custom_act.csv"
    inactives = tmp_path / "custom_inact.csv"
    actives.write_text("dekois_id,potency\nBDB1,1\n", encoding="utf-8")
    inactives.write_text("dekois_id,potency\nBDB2,0\n", encoding="utf-8")

    # API with leading/trailing whitespace trimmed
    export_model_dataset(
        dataset, tmp_path / "api_bundle",
        actives=actives, inactives=inactives, label_id_column=" dekois_id ",
    )
    api_manifest = json.loads((tmp_path / "api_bundle" / "dataset_manifest.json").read_text(encoding="utf-8"))
    assert api_manifest["labels"]["id_column"] == "dekois_id"

    # CLI execution
    monkeypatch.setattr(sys, "argv", [
        "dock2md", "export-dataset",
        "-i", str(dataset),
        "-o", str(tmp_path / "cli_bundle"),
        "--actives", str(actives),
        "--inactives", str(inactives),
        "--label-id-column", "dekois_id",
    ])
    assert main() == 0
    for name in ("compounds.csv", "features_binary.csv", "features_quality.csv"):
        assert (tmp_path / "cli_bundle" / name).read_bytes() == (tmp_path / "api_bundle" / name).read_bytes()


def test_mixed_auto_detected_id_columns_recorded_per_role(dataset: Path, tmp_path: Path) -> None:
    actives = tmp_path / "act.csv"
    inactives = tmp_path / "inact.csv"
    actives.write_text("molecule_chembl_id\nBDB1\n", encoding="utf-8")
    inactives.write_text("identifier\nBDB2\n", encoding="utf-8")

    export_model_dataset(dataset, tmp_path / "bundle", actives=actives, inactives=inactives)
    manifest = json.loads((tmp_path / "bundle" / "dataset_manifest.json").read_text(encoding="utf-8"))
    assert manifest["labels"]["id_column"] == {
        "actives": "molecule_chembl_id",
        "inactives": "identifier",
    }


def test_mixed_auto_detected_columns_and_one_sided_zero_match_warn(
    dataset: Path, tmp_path: Path, caplog
) -> None:
    import logging

    actives = tmp_path / "act.csv"
    inactives = tmp_path / "inact.csv"
    actives.write_text("molecule_chembl_id\nNO_MATCH\n", encoding="utf-8")
    inactives.write_text("identifier\nBDB2\n", encoding="utf-8")

    with caplog.at_level(logging.WARNING, logger="dock2md.model_dataset"):
        export_model_dataset(dataset, tmp_path / "bundle", actives=actives, inactives=inactives)

    messages = "\n".join(rec.getMessage() for rec in caplog.records)
    assert "resolved different ID columns" in messages
    assert "None of the 1 identifier(s) in --actives" in messages


def test_bom_and_header_whitespace_supported_and_duplicate_stripped_refused(
    dataset: Path, tmp_path: Path
) -> None:
    actives = tmp_path / "bom_ws.csv"
    actives.write_bytes(
        "\ufeff identifier , potency \nBDB1,1\n".encode("utf-8")
    )
    export_model_dataset(dataset, tmp_path / "bundle_ok", actives=actives)
    compounds = {row["identifier"]: row for row in _rows(tmp_path / "bundle_ok" / "compounds.csv")}
    assert compounds["BDB1"]["activity_class"] == "active"

    dup = tmp_path / "dup_hdr.csv"
    dup.write_text("identifier, identifier \nBDB1,BDB2\n", encoding="utf-8")
    with pytest.raises(ModelDatasetError, match="duplicate column name"):
        export_model_dataset(dataset, tmp_path / "bundle_dup", actives=dup)


def test_refuses_directories_missing_files_and_dock2md_tables(
    dataset: Path, tmp_path: Path
) -> None:
    from dock2md.model_dataset import read_activity_labels

    # Directories passed instead of regular files refuse cleanly (never IsADirectoryError)
    with pytest.raises(ModelDatasetError, match="directory"):
        export_model_dataset(dataset, tmp_path / "out_dir_act", actives=tmp_path)
    with pytest.raises(ModelDatasetError, match="directory"):
        export_model_dataset(tmp_path, tmp_path / "out_dir_int")
    with pytest.raises(ModelDatasetError, match="does not exist"):
        read_activity_labels(tmp_path / "missing.csv", None)

    # Auto-detect refuses Dock2MD pose/dataset tables by default, unless explicit
    summary = dataset.with_name("interactions.summary.csv")
    with pytest.raises(ModelDatasetError, match="Dock2MD pose/dataset table"):
        export_model_dataset(dataset, tmp_path / "out_tbl", actives=summary)
    export_model_dataset(
        dataset, tmp_path / "out_tbl_ok", actives=summary, label_id_column="identifier",
    )
    assert (tmp_path / "out_tbl_ok" / "compounds.csv").is_file()


def test_config_loaders_preflight_dataset_paths_headers_and_bounds(
    dataset: Path, tmp_path: Path
) -> None:
    from dock2md.export_dataset_config import load_export_dataset_config
    from dock2md.validate_config import validate_config_file

    # v1 loader rejects out-of-range pharmacophore bounds
    v1_bad = tmp_path / "v1_bad.yaml"
    v1_bad.write_text(yaml.safe_dump({
        "meta": {"version": 1},
        "export_dataset": {"interactions": "run/interactions.csv", "pharmacophore_min_support": 1.5},
    }), encoding="utf-8")
    with pytest.raises(ModelDatasetError, match="pharmacophore_min_support"):
        load_export_dataset_config(v1_bad)

    # v2 loader / validate-config catches missing actives & bad ID header before docking
    doc = yaml.safe_load((TEMPLATES / "model_dataset.yaml").read_text(encoding="utf-8"))
    doc["model_dataset"]["docking"]["basic_settings"]["enabled"] = False
    doc["model_dataset"]["docking"]["finished_run"].update({
        "enabled": True, "interactions": "run/interactions.csv",
    })
    doc["model_dataset"]["dataset"]["actives"] = "nonexistent_actives.csv"
    cfg = tmp_path / "v2_missing.yaml"
    cfg.write_text(yaml.safe_dump(doc, sort_keys=False), encoding="utf-8")
    kind, report = validate_config_file(cfg)
    assert kind == "model-dataset" and not report.ok and "does not exist" in report.errors[0]

    bad_hdr = tmp_path / "act.csv"
    bad_hdr.write_text("other_col\nBDB1\n", encoding="utf-8")
    doc["model_dataset"]["dataset"].update({
        "actives": "act.csv", "label_id_column": "wrong_col",
    })
    cfg.write_text(yaml.safe_dump(doc, sort_keys=False), encoding="utf-8")
    kind, report = validate_config_file(cfg)
    assert kind == "model-dataset" and not report.ok and "has no 'wrong_col' column" in report.errors[0]


def test_v1_config_supports_label_id_column_and_cli_overrides_it(dataset: Path, tmp_path: Path) -> None:
    actives = tmp_path / "act.csv"
    actives.write_text("yaml_col,cli_col\nWRONG,BDB1\n", encoding="utf-8")
    cfg = tmp_path / "export_dataset.yaml"
    cfg.write_text(yaml.safe_dump({
        "meta": {"version": 1},
        "export_dataset": {
            "interactions": str(dataset),
            "output": "out_bundle",
            "actives": "act.csv",
            "label_id_column": "yaml_col",
        },
    }), encoding="utf-8")

    cli = CLI()
    args = cli.parser.parse_args([
        "export-dataset", "--config", str(cfg), "--label-id-column", "cli_col",
    ])
    assert cli._run_export_dataset(args) == 0
    compounds = {row["identifier"]: row for row in _rows(tmp_path / "out_bundle" / "compounds.csv")}
    assert compounds["BDB1"]["activity_class"] == "active"
    manifest = json.loads((tmp_path / "out_bundle" / "dataset_manifest.json").read_text(encoding="utf-8"))
    assert manifest["labels"]["id_column"] == "cli_col"


def test_v2_model_dataset_template_uses_label_id_column_for_md_and_export(dataset: Path, tmp_path: Path) -> None:
    actives = tmp_path / "act.csv"
    actives.write_text("ext_id\nBDB1\n", encoding="utf-8")

    doc = yaml.safe_load((TEMPLATES / "model_dataset.yaml").read_text(encoding="utf-8"))
    doc["model_dataset"]["docking"]["basic_settings"]["enabled"] = False
    doc["model_dataset"]["docking"]["finished_run"].update({
        "enabled": True, "interactions": "run/interactions.csv",
    })
    doc["model_dataset"]["dataset"].update({
        "actives": "act.csv", "label_id_column": "ext_id",
    })
    cfg = tmp_path / "model_dataset.yaml"
    cfg.write_text(yaml.safe_dump(doc, sort_keys=False), encoding="utf-8")

    plan = load_model_dataset_config(cfg)
    assert plan.dataset_options["label_id_column"] == "ext_id"
    assert template_module._actives(plan) == {"BDB1"}

    template_module.run_model_dataset(plan)
    manifest = json.loads(
        (tmp_path / "output" / "model_dataset" / "dataset_manifest.json").read_text(encoding="utf-8")
    )
    assert manifest["labels"]["id_column"] == "ext_id"

    cli = CLI()
    args = cli.parser.parse_args(["export-dataset", "--config", str(cfg), "--label-id-column", "other"])
    with pytest.raises(ModelDatasetError, match="--label-id-column"):
        cli._run_export_dataset(args)


def test_refuses_missing_blank_and_unaccompanied_label_id_column(dataset: Path, tmp_path: Path) -> None:
    actives = tmp_path / "act.csv"
    actives.write_text("compound_key\nBDB1\n", encoding="utf-8")

    with pytest.raises(ModelDatasetError, match="has no 'wrong_col' column"):
        export_model_dataset(dataset, tmp_path / "out1", actives=actives, label_id_column="wrong_col")

    with pytest.raises(ModelDatasetError, match="non-empty column name"):
        export_model_dataset(dataset, tmp_path / "out2", actives=actives, label_id_column="   ")

    with pytest.raises(ModelDatasetError, match="requires --actives and/or --inactives"):
        export_model_dataset(dataset, tmp_path / "out3", label_id_column="compound_key")

    blank_row = tmp_path / "blank.csv"
    blank_row.write_text("identifier,activity\n,1\n", encoding="utf-8")
    with pytest.raises(ModelDatasetError, match="blank 'identifier'"):
        export_model_dataset(dataset, tmp_path / "out4", actives=blank_row)

    # v2 config refuses label_id_column with neither actives nor inactives
    doc = yaml.safe_load((TEMPLATES / "model_dataset.yaml").read_text(encoding="utf-8"))
    doc["model_dataset"]["docking"]["basic_settings"]["enabled"] = False
    doc["model_dataset"]["docking"]["finished_run"].update({
        "enabled": True, "interactions": "run/interactions.csv",
    })
    doc["model_dataset"]["dataset"]["label_id_column"] = "compound_key"
    cfg = tmp_path / "bad_v2.yaml"
    cfg.write_text(yaml.safe_dump(doc, sort_keys=False), encoding="utf-8")
    with pytest.raises(ModelDatasetError, match="requires dataset.actives"):
        load_model_dataset_config(cfg)


def test_shipped_model_dataset_template_defaults() -> None:
    doc = yaml.safe_load((TEMPLATES / "model_dataset.yaml").read_text(encoding="utf-8"))
    ds = doc["model_dataset"]["dataset"]
    assert ds["pharmacophore"] is False
    assert ds["label_id_column"] is None
