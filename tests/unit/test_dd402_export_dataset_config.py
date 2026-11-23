"""
DD-402: `export-dataset --config export_dataset.yaml`. The file's keys are the
command's flags with underscores; a typed flag wins; relative paths are read
from the file's folder; unknown keys, wrong types and placeholders are refused.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

from pathlib import Path

import pytest
import yaml

from dock2md.cli import CLI
from dock2md.exceptions import Dock2MDError, ModelDatasetError
from dock2md.export_dataset_config import KEYS, load_export_dataset_config, merge_with_flags

# DD-404 replaced the shipped export_dataset.yaml with model_dataset.yaml; a
# version-1 file a user copied earlier is still read. This is that template's
# block as it shipped.
SHIPPED_V1 = {
    "interactions": "output/interactions.csv", "output": "model_dataset",
    "actives": None, "inactives": None, "feature_schema_input": None, "md_runs": None,
    "pharmacophore": True, "pharmacophore_min_support": 0.5, "pharmacophore_max_enabled": 5,
}


def _write(path, block, meta=None):
    path.write_text(yaml.safe_dump({"meta": meta or {"version": 1}, "export_dataset": block}))
    return path


def _parser():
    return CLI().parser


def test_a_version_1_file_still_loads_and_reads_from_its_own_folder(tmp_path):
    values = load_export_dataset_config(_write(tmp_path / "export_dataset.yaml", SHIPPED_V1))
    assert values["interactions"] == tmp_path / "output" / "interactions.csv"
    assert values["output"] == tmp_path / "model_dataset"
    assert values["pharmacophore"] is True
    assert (values["pharmacophore_min_support"], values["pharmacophore_max_enabled"]) == (0.5, 5)
    assert "md_runs" not in values and "actives" not in values  # null = not given


def test_every_version_1_key_is_a_flag_of_the_command():
    assert set(SHIPPED_V1) <= set(KEYS)
    args = _parser().parse_args(["export-dataset"])
    assert set(KEYS) <= set(vars(args))


def test_a_typed_flag_wins_over_the_file(tmp_path):
    config = load_export_dataset_config(_write(tmp_path / "e.yaml", {
        "interactions": "run/interactions.csv", "output": "out", "pharmacophore_min_support": 0.3,
    }))
    merged = merge_with_flags(config, {"output": Path("/elsewhere"), "pharmacophore_min_support": None})
    assert merged["output"] == Path("/elsewhere")
    assert merged["pharmacophore_min_support"] == 0.3
    assert merged["interactions"] == tmp_path / "run" / "interactions.csv"


def test_absent_flags_parse_to_none_so_they_cannot_shadow_the_file():
    args = _parser().parse_args(["export-dataset", "--config", "e.yaml"])
    assert all(getattr(args, key) is None for key in KEYS)


@pytest.mark.parametrize("block, meta, match", [
    ({"interactions": "a.csv", "outptu": "x"}, None, "unknown key"),
    ({"interactions": "a.csv", "label_id_column": ""}, None, "non-empty string"),
    ({"interactions": "a.csv", "label_id_column": 123}, None, "non-empty string"),
    ({"interactions": "a.csv", "pharmacophore": "yes"}, None, "true or false"),
    ({"interactions": "a.csv", "pharmacophore_max_enabled": 2.5}, None, "integer"),
    ({"interactions": 5}, None, "must be a path"),
    ({"interactions": "a.csv"}, {"version": 2}, "meta.version"),
])
def test_bad_values_are_refused(tmp_path, block, meta, match):
    with pytest.raises(ModelDatasetError, match=match):
        load_export_dataset_config(_write(tmp_path / "e.yaml", block, meta))


def test_a_placeholder_is_refused(tmp_path):
    with pytest.raises(Dock2MDError, match="placeholder|\\*\\*\\*"):
        load_export_dataset_config(_write(tmp_path / "e.yaml", {"interactions": "out_***/interactions.csv"}))


def test_the_manifest_records_the_config_file_and_a_typed_flag_overrides_it(tmp_path):
    import json
    from dock2md.interaction_dataset import InteractionDatasetWriter, InteractionRecord, ProcessingSummaryRecord

    run = tmp_path / "run" / "interactions.csv"
    run.parent.mkdir()
    with InteractionDatasetWriter(run) as writer:
        writer.write_records([InteractionRecord(
            identifier="C1", pose=1, docking_engine="vina", score_name="vina_affinity", score_value=-9.0,
            score_direction="lower_is_better", score_units="kcal/mol", protein_chain="A",
            protein_resname="TRP", protein_resnum=86, ligand_chain="L", ligand_resname="LIG",
            ligand_resnum=1, interaction_type="hydrophobic", protein_atom_ids="1", ligand_atom_ids="2",
            distance=3.5, angle=None, details="", chemistry_basis="test", ligand_source="test",
            ligand_coords=(1.0, 2.0, 3.0), protein_coords=(4.0, 5.0, 6.0), ligand_feature="hydrophobic",
        )])
        writer.write_summary(ProcessingSummaryRecord(
            identifier="C1", pose=1, cid=None, ligand_source="test", status="ok",
            interaction_count=1, chemistry_basis="test",
        ))
    config = _write(tmp_path / "e.yaml", {"interactions": "run/interactions.csv", "output": "from_file"})

    args = _parser().parse_args(["export-dataset", "--config", str(config), "-o", str(tmp_path / "typed")])
    assert CLI()._run_export_dataset(args) == 0

    assert not (tmp_path / "from_file").exists()
    manifest = json.loads((tmp_path / "typed" / "dataset_manifest.json").read_text())
    assert manifest["inputs"]["config"]["path"] == str(config)


def test_without_interactions_or_output_the_command_refuses(tmp_path):
    config = _write(tmp_path / "e.yaml", {"output": "out"})
    args = _parser().parse_args(["export-dataset", "--config", str(config)])
    with pytest.raises(ModelDatasetError, match="--interactions"):
        CLI()._run_export_dataset(args)
