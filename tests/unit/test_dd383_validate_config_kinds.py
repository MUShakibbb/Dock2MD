"""
F-Y1 / F-Y3: `validate-config` named the existing-docking YAML of
`interactions --config` nowhere (no kind accepted it), and took the filtering,
ChEMBL and execution-profile YAML, which share `meta` with the workflow YAML,
for workflow files: "Unknown key(s) in 'workflow' section" sent the reader to
fix a file that was not wrong.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from dock2md.validate_config import validate_config_file

_REPO_ROOT = Path(__file__).resolve().parents[2]


def test_the_existing_docking_template_has_its_own_kind():
    """F-Y3: `interactions --config`'s YAML is a different schema and no kind accepted it."""
    from dock2md.validate_config import CONFIG_KINDS, detect_config_kind

    template = _REPO_ROOT / "src" / "dock2md" / "templates" / "workflow_existing_docking.yaml"
    assert "interactions" in CONFIG_KINDS
    assert detect_config_kind(template) == "interactions"
    kind, report = validate_config_file(template)
    assert kind == "interactions"
    # The template names files the user has not supplied, so it reports those, not unknown keys.
    assert "Unknown key" not in " ".join(report.errors)


def test_a_bad_interactions_config_is_reported(tmp_path):
    config = tmp_path / "x.yaml"
    config.write_text("pose: 1\nnot_a_key: 1\n")
    kind, report = validate_config_file(config, kind="interactions")
    assert not report.ok and "not_a_key" in " ".join(report.errors)


def test_the_unknown_kind_message_no_longer_points_at_the_wrong_schema(tmp_path):
    config = tmp_path / "filtering.yaml"
    config.write_text("meta:\n  version: 1\nphysicochemical:\n  enabled: true\n")
    _, report = validate_config_file(config)
    text = " ".join(report.errors)
    assert not report.ok and "Unknown key" not in text and "filtering" in text


@pytest.mark.parametrize("template, word", [
    ("filtering.yaml", "filtering"), ("chembl.yaml", "ChEMBL"),
    ("execution_local.yaml", "execution-profile"), ("execution_hpc_slurm.yaml", "execution-profile"),
])
def test_the_shipped_other_yaml_is_named_not_called_a_bad_workflow(template, word):
    path = _REPO_ROOT / "src" / "dock2md" / "templates" / template
    _, report = validate_config_file(path)
    text = " ".join(report.errors)
    assert not report.ok and word in text and "Unknown key" not in text


def test_a_version_1_export_dataset_file_is_named_not_called_a_bad_workflow(tmp_path):
    """DD-402's file is no longer shipped (DD-404) but is still read; the
    version-2 model_dataset.yaml is validated by its own loader instead."""
    config = tmp_path / "export_dataset.yaml"
    config.write_text("meta:\n  version: 1\nexport_dataset:\n  interactions: i.csv\n")
    _, report = validate_config_file(config)
    text = " ".join(report.errors)
    assert not report.ok and "model-dataset export" in text and "Unknown key" not in text


@pytest.mark.parametrize("template", [
    "workflow_minimal.yaml", "workflow_standard.yaml",
    "workflow_existing_docking.yaml", "md_standard.yaml", "md_apo.yaml", "md_batch.yaml",
])
def test_no_shipped_template_of_a_known_kind_is_taken_for_other_yaml(template):
    from dock2md.validate_config import _other_yaml_kind

    assert _other_yaml_kind(_REPO_ROOT / "src" / "dock2md" / "templates" / template) is None


def test_a_workflow_with_a_stray_filtering_key_is_still_reported_as_a_workflow(tmp_path):
    """`toxicity:` for `toxicity_filter:` in a real workflow file: the loader's own message, not 'looks like a filtering YAML'."""
    config = tmp_path / "wf.yaml"
    config.write_text(
        "receptor: r.pdb\nligands: l.smi\ndocking:\n  engine: vina\ntoxicity:\n  enabled: true\n")
    kind, report = validate_config_file(config)
    assert kind == "workflow" and not report.ok
    text = " ".join(report.errors)
    assert "toxicity" in text and "looks like" not in text


def test_a_workflow_with_only_keys_the_two_schemas_share_is_still_a_workflow(tmp_path):
    """`docking`/`ranking` are in the workflow and the existing-docking schemas: not 'could not tell'."""
    from dock2md.validate_config import detect_config_kind

    config = tmp_path / "wf.yaml"
    config.write_text("docking:\n  engine: vina\nranking:\n  strategy: score\n")
    assert detect_config_kind(config) == "workflow"


def test_a_file_with_an_existing_docking_key_is_not_called_a_workflow(tmp_path):
    from dock2md.validate_config import detect_config_kind

    config = tmp_path / "x.yaml"
    config.write_text("pose: 1\ndocking:\n  enabled: true\n")
    assert detect_config_kind(config) == "interactions"
