"""
`validate-config --kind md-batch` loaded the batch document and its `md_setup`
but never built the items, so a bad value inside a `parameter_sweep` run or a
`custom_per_run_settings` item passed. `md batch` builds each item as it
reaches it, so the same file failed hours into an overnight job, after the
items before it had run.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from dock2md.validate_config import validate_config_file

_REPO_ROOT = Path(__file__).resolve().parents[2]


def _setup(tmp_path):
    receptor = _REPO_ROOT / "examples" / "protein-ligand-basic" / "receptor.pdb"
    (tmp_path / "receptor.pdb").write_bytes(receptor.read_bytes())
    (tmp_path / "md_one.yaml").write_text(
        "engine: gromacs\n"
        "force_field:\n  gaff2:\n    enabled: true\n"
        "input:\n  apo:\n    file: receptor.pdb\n    identifier: probe\n"
        "output:\n  workspace: run_output\n"
    )


def _sweep(tmp_path, runs: str):
    _setup(tmp_path)
    batch = tmp_path / "batch.yaml"
    batch.write_text(
        "parameter_sweep:\n  enabled: true\n  md_setup: md_one.yaml\n  runs:\n" + runs
    )
    return batch


def test_a_good_sweep_passes(tmp_path):
    batch = _sweep(tmp_path, "    - {name: a, protocol: {seed: 1}}\n    - {name: b, protocol: {seed: 2}}\n")
    kind, report = validate_config_file(batch)
    assert kind == "md-batch" and report.ok, report.errors


def test_a_bad_value_in_the_second_sweep_run_is_reported_with_its_item(tmp_path):
    batch = _sweep(
        tmp_path,
        "    - {name: good, protocol: {seed: 1}}\n"
        "    - {name: bad, protocol: {production_length_ns: -1.0}}\n",
    )
    kind, report = validate_config_file(batch)
    assert not report.ok
    text = " ".join(report.errors)
    assert "item #2" in text and "'bad'" in text and "production_length_ns" in text
    assert "item #1" not in text


def test_every_bad_item_is_reported_not_only_the_first(tmp_path):
    batch = _sweep(
        tmp_path,
        "    - {name: bad1, protocol: {production_length_ns: -1.0}}\n"
        "    - {name: ok, protocol: {seed: 3}}\n"
        "    - {name: bad2, protocol: {timestep_fs: 0}}\n",
    )
    _, report = validate_config_file(batch)
    text = " ".join(report.errors)
    assert "item #1" in text and "item #3" in text and "item #2" not in text


def test_custom_per_run_settings_items_are_checked_too(tmp_path):
    _setup(tmp_path)
    batch = tmp_path / "batch.yaml"
    batch.write_text(
        "custom_per_run_settings:\n  enabled: true\n  md_setup: md_one.yaml\n  runs:\n"
        "    - {name: bad, settings: {protocol: {temperature_k: -5}}}\n"
    )
    _, report = validate_config_file(batch)
    assert not report.ok and "item #1" in " ".join(report.errors)


def test_validating_writes_nothing_beside_the_batch_file(tmp_path):
    batch = _sweep(tmp_path, "    - {name: a, protocol: {seed: 1}}\n")
    before = sorted(p.name for p in tmp_path.iterdir())
    validate_config_file(batch)
    assert sorted(p.name for p in tmp_path.iterdir()) == before


def test_md_batch_refuses_before_running_any_item(tmp_path, monkeypatch):
    """The real command: item 1 is fine, item 2 is bad, nothing runs and no workspace is made."""
    from dock2md import md_batch_orchestrator as orch
    from dock2md.md_batch_config import BatchConfigError

    batch = _sweep(
        tmp_path,
        "    - {name: good, protocol: {seed: 1}}\n"
        "    - {name: bad, protocol: {production_length_ns: -1.0}}\n",
    )
    called = []
    monkeypatch.setattr(orch, "run_md_workflow", lambda *a, **k: called.append(1))
    root = tmp_path / "out"
    with pytest.raises(BatchConfigError, match="item #2 'bad'"):
        orch.run_md_batch(batch, workspace_root=root)
    assert called == [] and not root.exists()


def test_a_resumed_batch_does_not_check_an_item_it_will_skip(tmp_path, monkeypatch):
    """
    Item 1 finished earlier; its config is no longer loadable (a file deleted,
    a loader tightened). `md batch --resume` skips it without loading it, so the
    pre-run check must not refuse the items that are left to run because of it.
    """
    import json

    from dock2md import md_batch_orchestrator as orch

    batch = _sweep(
        tmp_path,
        "    - {name: finished, protocol: {production_length_ns: -1.0}}\n"
        "    - {name: pending, protocol: {seed: 2}}\n",
    )
    root = tmp_path / "out"
    (root / "item_01").mkdir(parents=True)
    (root / "item_01" / "run_manifest.json").write_text(
        json.dumps({"md_stage": {"stage_status": {"production": "completed"}}}))
    ran = []

    def fake_run(config, *, device_preference=None):
        ran.append(Path(config.workspace).name)
        (Path(config.workspace) / "run_manifest.json").write_text(
            json.dumps({"md_stage": {"stage_status": {"production": "completed"}}}))

    monkeypatch.setattr(orch, "run_md_workflow", fake_run)
    manifest = orch.run_md_batch(batch, workspace_root=root, resume=True)
    assert ran == ["item_02"] and manifest.skipped == 1 and manifest.completed == 1


def test_the_same_bad_item_is_refused_when_it_is_not_finished(tmp_path, monkeypatch):
    from dock2md import md_batch_orchestrator as orch
    from dock2md.md_batch_config import BatchConfigError

    batch = _sweep(tmp_path, "    - {name: bad, protocol: {production_length_ns: -1.0}}\n")
    monkeypatch.setattr(orch, "run_md_workflow", lambda *a, **k: None)
    with pytest.raises(BatchConfigError, match="item #1 'bad'"):
        orch.run_md_batch(batch, workspace_root=tmp_path / "out", resume=True)
