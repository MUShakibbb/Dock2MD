"""
Issue #509: a path-valued key of the existing-docking config that is not a path
(notably `output.keep_complexes: true`, which `dock2md run` accepts) ended as a
raw TypeError from `Path(True)`. It is now refused by name.
"""

from __future__ import annotations

from pathlib import Path

import pytest
import yaml

from dock2md.analysis_workflow_config import (
    AnalysisWorkflowConfigError,
    load_existing_docking_config,
)


def _config(tmp_path: Path, output: dict | None = None, extra: dict | None = None) -> Path:
    receptor = tmp_path / "receptor.pdbqt"
    receptor.touch()
    docking_dir = tmp_path / "docking"
    docking_dir.mkdir(exist_ok=True)
    document = {
        "docking": {"enabled": True, "receptor": str(receptor), "path": str(docking_dir)},
        "output": {"interactions_csv": str(tmp_path / "out.csv"), **(output or {})},
        **(extra or {}),
    }
    path = tmp_path / "existing_docking.yaml"
    path.write_text(yaml.safe_dump(document))
    return path


OUTPUT_PATH_KEYS = ["keep_complexes", "keep_plip_output", "scores_output", "run_manifest"]


@pytest.mark.parametrize("key", OUTPUT_PATH_KEYS)
@pytest.mark.parametrize("value", [None, False, ""])
def test_unset_values_still_mean_not_set(tmp_path, key, value):
    cfg = load_existing_docking_config(_config(tmp_path, {key: value}), cli_overrides={})
    assert getattr(cfg.interactions_config, key) is None


@pytest.mark.parametrize("key", OUTPUT_PATH_KEYS)
def test_a_string_is_a_path(tmp_path, key):
    cfg = load_existing_docking_config(_config(tmp_path, {key: "kept/here"}), cli_overrides={})
    assert getattr(cfg.interactions_config, key) == Path("kept/here")


@pytest.mark.parametrize("key", OUTPUT_PATH_KEYS)
@pytest.mark.parametrize("value", [True, 7, ["a"], {"a": 1}])
def test_a_non_path_value_is_refused_by_name_not_a_typeerror(tmp_path, key, value):
    with pytest.raises(AnalysisWorkflowConfigError, match=f"output.{key} must be a path"):
        load_existing_docking_config(_config(tmp_path, {key: value}), cli_overrides={})


def test_keep_complexes_true_says_how_it_differs_from_run(tmp_path):
    with pytest.raises(AnalysisWorkflowConfigError, match="Unlike `dock2md run`"):
        load_existing_docking_config(_config(tmp_path, {"keep_complexes": True}), cli_overrides={})


def test_true_for_another_path_key_gets_no_run_hint(tmp_path):
    with pytest.raises(AnalysisWorkflowConfigError) as excinfo:
        load_existing_docking_config(_config(tmp_path, {"scores_output": True}), cli_overrides={})
    assert "Unlike" not in str(excinfo.value)


def test_a_non_path_interactions_csv_is_refused(tmp_path):
    with pytest.raises(AnalysisWorkflowConfigError, match="output.interactions_csv must be a path"):
        load_existing_docking_config(_config(tmp_path, {"interactions_csv": True}), cli_overrides={})


def test_a_non_path_scores_input_is_refused(tmp_path):
    with pytest.raises(AnalysisWorkflowConfigError, match="scores_input must be a path"):
        load_existing_docking_config(_config(tmp_path, extra={"scores_input": 3}), cli_overrides={})
