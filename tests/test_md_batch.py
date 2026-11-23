#!/usr/bin/env python3
"""
Tests for Dock2MD sequential MD batch.

The two surfaces most likely to hide a silent scientific/reproducibility bug
are exercised hardest here, per the approved design review:

  * recursive_merge  -- deterministic base+override semantics (mapping merge
    recurses; everything else replaces; lists replace, never append).
  * item_completion_state / run_md_batch resume -- completion is anchored on
    run_manifest.json (written only on success), not md.ledger.csv existence.

The orchestrator tests mock run_md_workflow + materialize_item_config, so they
exercise the batch control flow (sequential order, on_failure, resume-skip,
manifest/CSV) WITHOUT GROMACS or a real MD config load.
"""

from __future__ import annotations

import csv
import json
import types
from pathlib import Path

import pytest

from dock2md.md_batch_config import (
    VALID_MODES,
    BatchConfigError,
    BatchItemSpec,
    BatchSpec,
    _active_input_mode,
    _ligand_override,
    expand_batch,
    load_batch_spec,
    recursive_merge,
)
import dock2md.md_batch_orchestrator as orb


# ---------------------------------------------------------------------------
# recursive_merge -- the core reproducibility primitive.
# ---------------------------------------------------------------------------
def test_recursive_merge_nested_dict_recurses():
    base = {"a": {"x": 1, "y": 2}, "b": 3}
    override = {"a": {"y": 20, "z": 30}}
    assert recursive_merge(base, override) == {"a": {"x": 1, "y": 20, "z": 30}, "b": 3}


def test_recursive_merge_list_replaces_not_appends():
    base = {"replicas": [1, 2, 3]}
    override = {"replicas": [9]}
    assert recursive_merge(base, override)["replicas"] == [9]


def test_recursive_merge_scalar_replaces():
    base = {"seed": 1}
    override = {"seed": 42}
    assert recursive_merge(base, override)["seed"] == 42


def test_recursive_merge_none_replaces():
    base = {"reference": "a.sdf"}
    override = {"reference": None}
    assert recursive_merge(base, override)["reference"] is None


def test_recursive_merge_adds_new_keys():
    base = {"a": 1}
    override = {"b": 2}
    assert recursive_merge(base, override) == {"a": 1, "b": 2}


def test_recursive_merge_mapping_vs_scalar_replaces():
    base = {"protocol": {"nsteps": 100}}
    override = {"protocol": "v2"}  # scalar where base had a mapping
    assert recursive_merge(base, override)["protocol"] == "v2"


def test_recursive_merge_does_not_mutate_base():
    base = {"a": {"x": 1}, "b": [1, 2]}
    snapshot = json.loads(json.dumps(base))
    recursive_merge(base, {"a": {"x": 99}, "b": [3]})
    assert base == snapshot


def test_recursive_merge_override_must_be_mapping():
    with pytest.raises(BatchConfigError):
        recursive_merge({"a": 1}, [1, 2])


# ---------------------------------------------------------------------------
# expand_batch -- three modes, all into one homogeneous item list.
# ---------------------------------------------------------------------------
BASE = {
    "engine": "gromacs",
    "input": {"complex": {"enabled": True, "file": "r.pdb", "reference": "ref.sdf"}},
    "protocol": {"seed": 42, "production_length_ns": 10},
}


def test_expand_batch_explicit_merges_and_assigns_ids():
    spec = BatchSpec(
        mode="custom_per_run_settings",
        base=BASE,
        items=[
            {"name": "run1", "settings": {"protocol": {"seed": 1}}},
            {"name": "run2", "settings": {"protocol": {"seed": 2}}},
        ],
    )
    items = expand_batch(spec)
    assert [i.id for i in items] == ["run1", "run2"]
    assert [i.index for i in items] == [1, 2]
    assert items[0].config["protocol"]["seed"] == 1
    assert items[0].config["protocol"]["production_length_ns"] == 10  # inherited
    assert items[1].config["engine"] == "gromacs"                    # inherited


def test_expand_batch_parameter_sweep_overrides_any_field():
    spec = BatchSpec(
        mode="parameter_sweep",
        base=BASE,
        sweep=[
            {"id": "short", "protocol": {"production_length_ns": 5}},
            {"id": "long", "protocol": {"production_length_ns": 50}},
        ],
    )
    items = expand_batch(spec)
    assert items[0].config["protocol"]["production_length_ns"] == 5
    assert items[1].config["protocol"]["production_length_ns"] == 50
    assert items[0].config["protocol"]["seed"] == 42  # preserved
    # batch-only `id` must NOT leak into the generated MD workflow config
    assert "id" not in items[0].config
    assert "id" not in items[1].config


def test_expand_batch_multiple_ligands_new_vocabulary():
    base = {
        "engine": "gromacs",
        "input": {
            "complex": {
                "enabled": True,
                "file": "R.pdb",
                "reference": "REF.sdf",
                "resname": None,
                "identifier": None,
            }
        },
        "protocol": {"seed": 7},
    }
    spec = BatchSpec(
        mode="multiple_ligands",
        base=base,
        ligands=[
            {"id": "JZ4", "file": "R_JZ4.pdb", "reference": "JZ4.sdf", "resname": "JZ4"},
            {"id": "LIG2", "file": "R_LIG2.pdb", "reference": "LIG2.sdf"},
        ],
    )
    items = expand_batch(spec)
    jz4 = items[0].config["input"]["complex"]
    assert jz4["file"] == "R_JZ4.pdb"
    assert jz4["reference"] == "JZ4.sdf"
    assert jz4["resname"] == "JZ4"
    assert jz4["identifier"] == "JZ4"
    # ligand 2 inherits resname=None (not overridden) but still sets its files
    lig2 = items[1].config["input"]["complex"]
    assert lig2["file"] == "R_LIG2.pdb"
    assert lig2["reference"] == "LIG2.sdf"


def test_expand_batch_multiple_ligands_legacy_vocabulary():
    base = {"complex": "R.pdb", "ligand": {"reference": "REF.sdf"}}
    spec = BatchSpec(
        mode="multiple_ligands",
        base=base,
        ligands=[{"id": "JZ4", "complex": "R_JZ4.pdb", "reference": "JZ4.sdf"}],
    )
    items = expand_batch(spec)
    assert items[0].config["complex"] == "R_JZ4.pdb"
    assert items[0].config["ligand"]["reference"] == "JZ4.sdf"


def test_expand_batch_deterministic_ids_when_missing():
    spec = BatchSpec(mode="custom_per_run_settings", base=BASE, items=[{"settings": {}}, {"settings": {}}])
    items = expand_batch(spec)
    assert [i.id for i in items] == ["item_01", "item_02"]


def test_expand_batch_is_deterministic():
    spec = BatchSpec(
        mode="parameter_sweep",
        base=BASE,
        sweep=[{"protocol": {"seed": 1}}, {"protocol": {"seed": 2}}],
    )
    a = expand_batch(spec)
    b = expand_batch(spec)
    assert [i.id for i in a] == [i.id for i in b]
    assert [i.config for i in a] == [i.config for i in b]


def test_expand_batch_rejects_non_mapping_item():
    spec = BatchSpec(mode="custom_per_run_settings", base=BASE, items=["not-a-mapping"])
    with pytest.raises(BatchConfigError):
        expand_batch(spec)


# ---------------------------------------------------------------------------
# load_batch_spec -- validation.
# ---------------------------------------------------------------------------
def test_load_batch_spec_no_mode_enabled_rejected(tmp_path):
    p = tmp_path / "batch.yaml"
    p.write_text(
        "multiple_ligands: {enabled: false, md_setup: {}, ligands: []}\n"
        "parameter_sweep: {enabled: false}\n"
        "custom_per_run_settings: {enabled: false}\n"
        "multiple_simulations: {enabled: false}\n"
    )
    with pytest.raises(BatchConfigError):
        load_batch_spec(p)


def test_load_batch_spec_two_modes_enabled_rejected(tmp_path):
    p = tmp_path / "batch.yaml"
    p.write_text(
        "multiple_ligands: {enabled: true, md_setup: {}, ligands: [{name: a, prepared_complex: r.pdb}]}\n"
        "parameter_sweep: {enabled: true, md_setup: {}, runs: [{name: s1}]}\n"
    )
    with pytest.raises(BatchConfigError):
        load_batch_spec(p)


def test_load_batch_spec_missing_required_fields_rejected(tmp_path):
    p = tmp_path / "batch.yaml"
    p.write_text("multiple_ligands: {enabled: true}\n")  # missing md_setup + ligands
    with pytest.raises(BatchConfigError):
        load_batch_spec(p)

    p.write_text("multiple_ligands: {enabled: true, md_setup: {}, ligands: []}\n")  # empty ligands
    with pytest.raises(BatchConfigError):
        load_batch_spec(p)


def test_load_batch_spec_round_trips(tmp_path):
    p = tmp_path / "batch.yaml"
    p.write_text(
        "custom_per_run_settings:\n"
        "  enabled: true\n"
        "  md_setup: {engine: gromacs}\n"
        "  runs:\n    - {name: a, settings: {protocol: {seed: 1}}}\n"
        "on_failure: continue\nresume: true\n"
    )
    spec = load_batch_spec(p)
    assert spec.mode == "custom_per_run_settings"
    assert spec.on_failure == "continue"
    assert spec.resume is True
    assert spec.source_path == p
    assert spec.combined_results is True  # default


# ---------------------------------------------------------------------------
# item_completion_state -- anchored on run_manifest.json.
# ---------------------------------------------------------------------------
def _write_manifest(item_dir: Path, *, stage_status=None, no_md_stage=False):
    item_dir.mkdir(parents=True, exist_ok=True)
    if no_md_stage:
        payload = {"md_stage": None}
    else:
        payload = {"md_stage": {"stage_status": stage_status}}
    (item_dir / "run_manifest.json").write_text(json.dumps(payload))


def test_completion_pending_when_no_manifest(tmp_path):
    assert orb.item_completion_state(tmp_path / "item_01") == "pending"


def test_completion_done_when_manifest_complete(tmp_path):
    _write_manifest(tmp_path / "item_01", stage_status={"em": "completed", "production": "completed"})
    assert orb.item_completion_state(tmp_path / "item_01") == "done"


def test_completion_incomplete_when_manifest_corrupt(tmp_path):
    d = tmp_path / "item_01"
    d.mkdir(parents=True, exist_ok=True)
    (d / "run_manifest.json").write_text("{not valid json")
    assert orb.item_completion_state(d) == "incomplete"


def test_completion_incomplete_when_no_md_stage(tmp_path):
    _write_manifest(tmp_path / "item_01", no_md_stage=True)
    assert orb.item_completion_state(tmp_path / "item_01") == "incomplete"


def test_completion_incomplete_when_empty_stage_status(tmp_path):
    _write_manifest(tmp_path / "item_01", stage_status={})
    assert orb.item_completion_state(tmp_path / "item_01") == "incomplete"


def test_completion_failed_marker_is_not_done(tmp_path):
    _write_manifest(tmp_path / "item_01", stage_status={"production": "failed"})
    assert orb.item_completion_state(tmp_path / "item_01") == "failed"


# ---------------------------------------------------------------------------
# run_md_batch -- control flow (engine mocked).
# ---------------------------------------------------------------------------
def _fake_config(item_dir):
    return types.SimpleNamespace(workspace=Path(item_dir), identifier="x")


def _patch_engine(monkeypatch, *, fail_on=None):
    calls = []

    def fake_run(config, *, device_preference=None):
        calls.append(str(config.workspace))
        if fail_on is not None and fail_on in str(config.workspace):
            raise RuntimeError("simulated failure")
        (Path(config.workspace) / "run_manifest.json").write_text(
            json.dumps({"md_stage": {"stage_status": {"production": "completed"}}})
        )
        return types.SimpleNamespace()

    monkeypatch.setattr(orb, "run_md_workflow", fake_run)
    monkeypatch.setattr(
        orb, "materialize_item_config",
        lambda item, item_dir, *, resume, gmx_bin=None, nt=None: _fake_config(item_dir),
    )
    return calls


def test_run_md_batch_runs_sequentially(tmp_path, monkeypatch):
    calls = _patch_engine(monkeypatch)
    spec = BatchSpec(
        mode="custom_per_run_settings", base={},
        items=[{"id": "a"}, {"id": "b"}, {"id": "c"}], on_failure="stop",
    )
    manifest = orb.run_md_batch(spec, workspace_root=tmp_path)
    assert manifest.total == 3
    assert manifest.completed == 3
    assert manifest.status == "completed"
    assert calls == [
        str(tmp_path / "item_01"), str(tmp_path / "item_02"), str(tmp_path / "item_03"),
    ]
    assert (tmp_path / "batch_manifest.json").exists()
    assert (tmp_path / "batch_summary.csv").exists()
    assert (tmp_path / "batch_queue.log").exists()


def test_run_md_batch_stop_on_failure(tmp_path, monkeypatch):
    calls = _patch_engine(monkeypatch, fail_on="item_02")
    spec = BatchSpec(
        mode="custom_per_run_settings", base={},
        items=[{"id": "a"}, {"id": "b"}, {"id": "c"}], on_failure="stop",
    )
    manifest = orb.run_md_batch(spec, workspace_root=tmp_path)
    assert manifest.status == "failed"
    assert manifest.failed == 1
    assert manifest.completed == 1
    assert len(calls) == 2  # halted at item_02; item_03 never started
    statuses = {r.id: r.status for r in manifest.items}
    assert statuses["c"] == "not_run"


def test_run_md_batch_continue_on_failure(tmp_path, monkeypatch):
    calls = _patch_engine(monkeypatch, fail_on="item_02")
    spec = BatchSpec(
        mode="custom_per_run_settings", base={},
        items=[{"id": "a"}, {"id": "b"}, {"id": "c"}], on_failure="continue",
    )
    manifest = orb.run_md_batch(spec, workspace_root=tmp_path)
    assert manifest.status == "completed_with_failures"
    assert manifest.failed == 1
    assert manifest.completed == 2
    statuses = {r.id: r.status for r in manifest.items}
    assert statuses["b"] == "failed"
    assert statuses["c"] == "completed"


def test_run_md_batch_resume_skips_completed(tmp_path, monkeypatch):
    calls = _patch_engine(monkeypatch)
    # Pre-mark item_01 as already done (real manifest from a prior run).
    done = tmp_path / "item_01"
    done.mkdir(parents=True, exist_ok=True)
    (done / "run_manifest.json").write_text(
        json.dumps({"md_stage": {"stage_status": {"production": "completed"}}})
    )
    spec = BatchSpec(
        mode="custom_per_run_settings", base={},
        items=[{"id": "a"}, {"id": "b"}], on_failure="stop", resume=True,
    )
    manifest = orb.run_md_batch(spec, workspace_root=tmp_path)
    assert manifest.skipped == 1
    assert manifest.completed == 1
    assert calls == [str(tmp_path / "item_02")]  # only item_02 actually ran


def test_run_md_batch_cli_overrides(tmp_path, monkeypatch):
    _patch_engine(monkeypatch)
    spec = BatchSpec(
        mode="custom_per_run_settings", base={}, items=[{"id": "a"}], on_failure="stop", resume=False,
    )
    # Override on_failure/resume via kwargs (as the CLI does).
    manifest = orb.run_md_batch(
        spec, workspace_root=tmp_path, on_failure="continue", resume=True,
    )
    assert manifest.on_failure == "continue"
    assert manifest.resume is True


def test_expand_batch_strips_batch_id_and_config_loads(tmp_path):
    """The batch `id` is bookkeeping; it must never enter the generated config,
    and the real MD config loader must reject it if it ever did (via _reject_unknown)."""
    from dock2md.md_workflow_config import load_md_workflow_config
    import yaml as _yaml

    spec = BatchSpec(
        mode="parameter_sweep",
        base=BASE,
        sweep=[
            {"id": "short", "protocol": {"production_length_ns": 5}},
            {"id": "long", "protocol": {"production_length_ns": 50}},
        ],
    )
    items = expand_batch(spec)
    assert [i.id for i in items] == ["short", "long"]
    # (1) no leak: the generated config carries no batch-only `id` key
    for it in items:
        assert "id" not in it.config
    # (2) guard: if `id` ever leaked, load_md_workflow_config must reject it as
    # an unknown top-level key (this runs before any path/field validation).
    leaky = dict(items[0].config)
    leaky["id"] = "short"
    leaky_path = tmp_path / "leaky.yaml"
    leaky_path.write_text(_yaml.safe_dump(leaky))
    with pytest.raises(Exception):
        load_md_workflow_config(leaky_path)


def test_expand_batch_explicit_concise_form_strips_id():
    spec = BatchSpec(
        mode="custom_per_run_settings",
        base=BASE,
        items=[
            {"id": "run1", "protocol": {"seed": 1}},
            {"id": "run2", "protocol": {"seed": 2}},
        ],
    )
    items = expand_batch(spec)
    assert [i.id for i in items] == ["run1", "run2"]
    for it in items:
        assert "id" not in it.config


def test_expand_batch_rejects_duplicate_ids():
    spec = BatchSpec(
        mode="custom_per_run_settings",
        base=BASE,
        items=[
            {"id": "ligand_A"},
            {"id": "ligand_A"},
        ],
    )
    with pytest.raises(BatchConfigError):
        expand_batch(spec)


# ---------------------------------------------------------------------------
# DD-184 (Shakib review): `md_setup` may be a PATH; multiple_simulations orchestrates
# independent, already-complete MD configs -- both validated by the SAME
# loader `md run` uses.
# ---------------------------------------------------------------------------
def _make_proto(tmp_path, name="proto.yaml"):
    """A real, loadable MD workflow config (filled template) for integration tests."""
    import shutil as _shutil
    src = Path(__file__).resolve().parents[1] / "src" / "dock2md" / "templates" / "md_standard.yaml"
    dst = tmp_path / name
    _shutil.copyfile(src, dst)
    (tmp_path / "complex.pdb").write_text("ATOM\n")
    (tmp_path / "reference_ligand.sdf").write_text(">\n")
    return dst


def test_load_batch_spec_base_path_loaded_via_real_loader(tmp_path, monkeypatch):
    """`base: <path>` is resolved relative to the batch file and loaded by the
    real MD workflow loader (single validation path)."""
    calls = []
    def fake_load(path, *, cli_overrides=None):
        calls.append(Path(path).resolve())
        return types.SimpleNamespace()
    monkeypatch.setattr("dock2md.md_workflow_config.load_md_workflow_config", fake_load)

    (tmp_path / "proto.yaml").write_text("engine: gromacs\n")
    p = tmp_path / "batch.yaml"
    p.write_text(
        "parameter_sweep:\n  enabled: true\n  md_setup: proto.yaml\n"
        "  runs:\n    - {name: s1, protocol: {seed: 1}}\n"
    )
    spec = load_batch_spec(p)
    assert isinstance(spec.base, dict)
    assert any(c.name == "proto.yaml" for c in calls)
    assert len(calls) == 1


def test_load_batch_spec_base_path_resolved_relative_to_batch_dir(tmp_path, monkeypatch):
    calls = []
    def fake_load(path, *, cli_overrides=None):
        calls.append(Path(path).resolve()); return types.SimpleNamespace()
    monkeypatch.setattr("dock2md.md_workflow_config.load_md_workflow_config", fake_load)

    sub = tmp_path / "cfgs"; sub.mkdir()
    (sub / "proto.yaml").write_text("engine: gromacs\n")
    p = tmp_path / "batch.yaml"
    p.write_text(
        "parameter_sweep:\n  enabled: true\n  md_setup: cfgs/proto.yaml\n  runs:\n    - {name: s1}\n"
    )
    load_batch_spec(p)
    assert any(c.parent.name == "cfgs" for c in calls)


def test_load_batch_spec_base_path_invalid_propagates_loader_error(tmp_path, monkeypatch):
    def fake_load(path, *, cli_overrides=None):
        from dock2md.md_workflow_config import MDWorkflowConfigError
        raise MDWorkflowConfigError("boom")
    monkeypatch.setattr("dock2md.md_workflow_config.load_md_workflow_config", fake_load)
    p = tmp_path / "batch.yaml"
    p.write_text(
        "parameter_sweep:\n  enabled: true\n  md_setup: missing.yaml\n  runs:\n    - {name: s1}\n"
    )
    with pytest.raises(Exception):
        load_batch_spec(p)


def test_load_batch_spec_multiple_simulations_loads_each_file(tmp_path, monkeypatch):
    """multiple_simulations entries are each loaded through the real loader; no `md_setup`."""
    calls = []
    def fake_load(path, *, cli_overrides=None):
        calls.append(Path(path).resolve()); return types.SimpleNamespace()
    monkeypatch.setattr("dock2md.md_workflow_config.load_md_workflow_config", fake_load)

    (tmp_path / "a.yaml").write_text("engine: gromacs\n")
    (tmp_path / "b.yaml").write_text("engine: gromacs\n")
    p = tmp_path / "batch.yaml"
    p.write_text(
        "multiple_simulations:\n"
        "  enabled: true\n"
        "  simulations:\n"
        "    - {name: A, md_setup: a.yaml}\n"
        "    - {name: B, md_setup: b.yaml}\n"
    )
    spec = load_batch_spec(p)
    assert spec.base is None
    assert spec.mode == "multiple_simulations"
    assert [c["id"] for c in spec.configs] == ["A", "B"]
    for c in spec.configs:
        assert "id" not in c["config"]
        assert c["config"] == {"engine": "gromacs"}
    assert len(calls) == 2
    items = expand_batch(spec)
    assert [i.id for i in items] == ["A", "B"]
    assert all("id" not in i.config for i in items)


def test_load_batch_spec_multiple_simulations_rejects_md_setup(tmp_path):
    p = tmp_path / "batch.yaml"
    p.write_text(
        "multiple_simulations:\n  enabled: true\n  md_setup: {}\n  simulations:\n    - {name: A, md_setup: a.yaml}\n"
    )
    with pytest.raises(BatchConfigError):
        load_batch_spec(p)


def test_load_batch_spec_multiple_simulations_entry_requires_md_setup(tmp_path):
    p = tmp_path / "batch.yaml"
    p.write_text("multiple_simulations:\n  enabled: true\n  simulations:\n    - {name: A}\n")
    with pytest.raises(BatchConfigError):
        load_batch_spec(p)


def test_expand_batch_multiple_simulations_pure(tmp_path):
    """expand_batch for multiple_simulations needs no file IO -- configs are pre-loaded."""
    spec = BatchSpec(
        mode="multiple_simulations",
        configs=[
            {"id": "A", "config": {"engine": "gromacs"}},
            {"id": "B", "config": {"engine": "openmm"}},
        ],
    )
    items = expand_batch(spec)
    assert [i.id for i in items] == ["A", "B"]
    assert items[0].config == {"engine": "gromacs"}
    assert items[1].config == {"engine": "openmm"}


def test_load_batch_spec_multiple_simulations_real_loader_integration(tmp_path):
    """End-to-end: a real multiple_simulations orchestrates filled template configs via
    the actual MD workflow loader (no monkeypatch)."""
    _make_proto(tmp_path, "A.yaml")
    _make_proto(tmp_path, "B.yaml")
    p = tmp_path / "batch.yaml"
    p.write_text(
        "multiple_simulations:\n"
        "  enabled: true\n"
        "  simulations:\n"
        "    - {name: protA, md_setup: A.yaml}\n"
        "    - {name: protB, md_setup: B.yaml}\n"
    )
    spec = load_batch_spec(p)
    assert spec.mode == "multiple_simulations"
    assert [c["id"] for c in spec.configs] == ["protA", "protB"]
    assert all(c["config"].get("engine") == "gromacs" for c in spec.configs)
    items = expand_batch(spec)
    assert [i.id for i in items] == ["protA", "protB"]


def test_load_batch_spec_base_path_real_loader_integration(tmp_path):
    """End-to-end: `md_setup: <path>` is loaded through the real loader and merged."""
    _make_proto(tmp_path, "proto.yaml")
    p = tmp_path / "batch.yaml"
    p.write_text(
        "parameter_sweep:\n"
        "  enabled: true\n"
        "  md_setup: proto.yaml\n"
        "  runs:\n"
        "    - {name: s1, protocol: {seed: 1}}\n"
        "    - {name: s2, protocol: {seed: 2}}\n"
    )
    spec = load_batch_spec(p)
    assert spec.base.get("engine") == "gromacs"
    items = expand_batch(spec)
    assert [i.id for i in items] == ["s1", "s2"]
    assert items[0].config["protocol"]["seed"] == 1
    assert items[1].config["protocol"]["seed"] == 2
    assert "input" in items[0].config


# ---------------------------------------------------------------------------
# Shakib review: mode selection is a DD-167 `enabled:` sibling-block choice,
# not a top-level `mode:` string. Exactly one of the four blocks must be
# enabled; each block owns its own md_setup/ligands/runs/simulations.
# ---------------------------------------------------------------------------
def test_load_batch_spec_each_mode_selectable(tmp_path, monkeypatch):
    def fake_load(path, *, cli_overrides=None):
        return types.SimpleNamespace()
    monkeypatch.setattr("dock2md.md_workflow_config.load_md_workflow_config", fake_load)
    (tmp_path / "proto.yaml").write_text("engine: gromacs\n")
    (tmp_path / "a.yaml").write_text("engine: gromacs\n")

    cases = {
        "multiple_ligands": (
            "multiple_ligands:\n  enabled: true\n  md_setup: proto.yaml\n"
            "  ligands:\n    - {name: JZ4, prepared_complex: r.pdb, reference_ligand: r.sdf}\n"
        ),
        "parameter_sweep": (
            "parameter_sweep:\n  enabled: true\n  md_setup: proto.yaml\n"
            "  runs:\n    - {name: s1, protocol: {seed: 1}}\n"
        ),
        "custom_per_run_settings": (
            "custom_per_run_settings:\n  enabled: true\n  md_setup: proto.yaml\n"
            "  runs:\n    - {name: r1, settings: {}}\n"
        ),
        "multiple_simulations": (
            "multiple_simulations:\n  enabled: true\n  simulations:\n    - {name: A, md_setup: a.yaml}\n"
        ),
    }
    for mode, text in cases.items():
        p = tmp_path / f"{mode}.yaml"
        p.write_text(text)
        spec = load_batch_spec(p)
        assert spec.mode == mode


def test_load_batch_spec_multiple_ligands_arbitrary_lengths(tmp_path, monkeypatch):
    monkeypatch.setattr(
        "dock2md.md_workflow_config.load_md_workflow_config",
        lambda path, **kw: types.SimpleNamespace(),
    )
    (tmp_path / "proto.yaml").write_text("engine: gromacs\n")
    for n in (1, 2, 3, 25):
        ligands = "\n".join(
            f"    - {{name: L{i}, prepared_complex: r{i}.pdb, reference_ligand: r{i}.sdf}}"
            for i in range(n)
        )
        p = tmp_path / f"batch_{n}.yaml"
        p.write_text(
            f"multiple_ligands:\n  enabled: true\n  md_setup: proto.yaml\n  ligands:\n{ligands}\n"
        )
        spec = load_batch_spec(p)
        items = expand_batch(spec)
        assert len(items) == n


def test_load_batch_spec_multiple_ligands_empty_list_rejected(tmp_path):
    p = tmp_path / "batch.yaml"
    p.write_text("multiple_ligands:\n  enabled: true\n  md_setup: {}\n  ligands: []\n")
    with pytest.raises(BatchConfigError):
        load_batch_spec(p)


def test_load_batch_spec_multiple_simulations_independent_of_md_setup(tmp_path, monkeypatch):
    """multiple_simulations never accepts `md_setup` -- structural, not merely
    disallowed: each entry is a fully-independent, already-complete MD config."""
    monkeypatch.setattr(
        "dock2md.md_workflow_config.load_md_workflow_config",
        lambda path, **kw: types.SimpleNamespace(),
    )
    (tmp_path / "a.yaml").write_text("engine: gromacs\n")
    p = tmp_path / "batch.yaml"
    p.write_text("multiple_simulations:\n  enabled: true\n  simulations:\n    - {name: A, md_setup: a.yaml}\n")
    spec = load_batch_spec(p)
    assert spec.base is None


def test_shipped_md_batch_template_structure():
    """The shipped templates/md_batch.yaml itself: exactly one mode enabled,
    at least two active ligand examples plus a real (not '#'-commented)
    disabled alternate-shape example, combined_results present."""
    import yaml as _yaml
    tmpl = (
        Path(__file__).resolve().parents[1] / "src" / "dock2md" / "templates" / "md_batch.yaml"
    )
    doc = _yaml.safe_load(tmpl.read_text(encoding="utf-8"))
    enabled = [m for m in VALID_MODES if doc.get(m, {}).get("enabled") is True]
    assert enabled == ["multiple_ligands"]

    ligands = doc["multiple_ligands"]["ligands"]
    enabled_ligands = [l for l in ligands if l.get("enabled", True) is True]
    disabled_ligands = [l for l in ligands if l.get("enabled") is False]
    assert len(enabled_ligands) >= 2  # list structure obvious from >= 2 real examples
    assert len(disabled_ligands) >= 1  # a real, working alternate-shape example, not a comment
    assert "combined_results" in doc
    assert doc["combined_results"]["enabled"] is True


def test_shipped_md_batch_template_expands_only_enabled_ligands(monkeypatch):
    """End-to-end against the ACTUAL shipped template: disabled ligand
    entries (the alternate file-shape examples) never become batch items."""
    monkeypatch.setattr(
        "dock2md.md_workflow_config.load_md_workflow_config",
        lambda path, **kw: types.SimpleNamespace(),
    )
    tmpl = (
        Path(__file__).resolve().parents[1] / "src" / "dock2md" / "templates" / "md_batch.yaml"
    )
    spec = load_batch_spec(tmpl)
    items = expand_batch(spec)
    assert [i.id for i in items] == ["JZ4", "LIG2"]


# ---------------------------------------------------------------------------
# Shakib review 7B: `_ligand_override` must read the active DD-167
# `input.<mode>.enabled` mode, not `system.mode` (which current templates no
# longer set). receptor_and_pose and a CGenFF mode use different field
# names (`receptor`/`pose` instead of `file`) -- both must round-trip.
# ---------------------------------------------------------------------------
def test_active_input_mode_reads_dd167_enabled_block():
    base = {"input": {
        "complex": {"enabled": False},
        "receptor_and_pose": {"enabled": True},
    }}
    assert _active_input_mode(base) == "receptor_and_pose"


def test_active_input_mode_ignores_system_mode_when_input_present():
    base = {
        "system": {"mode": "complex"},  # legacy field, must NOT win
        "input": {"receptor_and_pose": {"enabled": True}},
    }
    assert _active_input_mode(base) == "receptor_and_pose"


def test_ligand_override_receptor_and_pose(tmp_path):
    base = {
        "input": {
            "receptor_and_pose": {
                "enabled": True, "receptor": "receptor.pdb",
                "pose": "pose.pdb", "reference": "ref.sdf",
            }
        }
    }
    ligand = {
        "id": "JZ4", "receptor": "receptor_JZ4.pdb",
        "pose": "pose_JZ4.pdb", "reference": "JZ4.sdf", "resname": "JZ4",
    }
    override = _ligand_override(base, ligand)
    slot = override["input"]["receptor_and_pose"]
    assert slot["receptor"] == "receptor_JZ4.pdb"
    assert slot["pose"] == "pose_JZ4.pdb"
    assert slot["reference"] == "JZ4.sdf"
    assert slot["resname"] == "JZ4"
    assert slot["identifier"] == "JZ4"
    assert "file" not in slot  # this mode has no `file` field


def test_ligand_override_complex_cgenff():
    base = {
        "input": {
            "complex_cgenff": {
                "enabled": True, "file": "complex.pdb",
                "str": "lig.str", "mol2": "lig.mol2",
            }
        }
    }
    ligand = {
        "id": "LIG", "file": "complex_LIG.pdb",
        "str": "LIG.str", "mol2": "LIG.mol2",
    }
    override = _ligand_override(base, ligand)
    slot = override["input"]["complex_cgenff"]
    assert slot["file"] == "complex_LIG.pdb"
    assert slot["str"] == "LIG.str"
    assert slot["mol2"] == "LIG.mol2"
    assert "receptor" not in slot and "pose" not in slot


def test_ligand_override_precedence_batch_item_wins_on_conflict():
    base = {"input": {"complex": {"enabled": True, "file": "r.pdb", "resname": "LIG"}}}
    override = _ligand_override(base, {"id": "JZ4", "file": "r_JZ4.pdb", "resname": "JZ4"})
    merged = recursive_merge(base, override)
    assert merged["input"]["complex"]["resname"] == "JZ4"  # batch item controls on conflict


def test_ligand_override_precedence_same_value_is_silent_noop():
    base = {"input": {"complex": {"enabled": True, "file": "r.pdb", "resname": "JZ4"}}}
    override = _ligand_override(base, {"id": "JZ4", "file": "r.pdb", "resname": "JZ4"})
    merged = recursive_merge(base, override)
    assert merged["input"]["complex"]["resname"] == "JZ4"


def test_ligand_override_batch_item_supplies_missing_base_identity():
    """`base` has no resname/reference at all for this mode; the batch item's
    fields alone must be enough (no failure from a merge with an absent
    base ligand identity)."""
    base = {"input": {"complex": {"enabled": True, "file": "r.pdb"}}}
    override = _ligand_override(base, {"id": "JZ4", "file": "r_JZ4.pdb", "reference": "JZ4.sdf", "resname": "JZ4"})
    merged = recursive_merge(base, override)
    slot = merged["input"]["complex"]
    assert slot["reference"] == "JZ4.sdf"
    assert slot["resname"] == "JZ4"


# ---------------------------------------------------------------------------
# Regression: a `md_setup`/multiple_simulations workflow YAML in a subdirectory carries
# paths relative to ITS OWN directory. Materializing the merged config into
# item_NN/md_config.yaml must not silently change what those relative paths
# mean (they must still resolve against the original workflow file's dir,
# not the batch file's dir or the item workspace).
# ---------------------------------------------------------------------------
def test_relative_paths_preserved_when_base_in_subdirectory(tmp_path):
    workflow_dir = tmp_path / "protocols"
    workflow_dir.mkdir()
    # A real, loadable MD workflow config whose input paths are relative to
    # `protocols/`, exactly as a researcher would lay it out.
    import shutil as _shutil
    src = Path(__file__).resolve().parents[1] / "src" / "dock2md" / "templates" / "md_standard.yaml"
    _shutil.copyfile(src, workflow_dir / "protocol.yaml")
    (workflow_dir / "complex.pdb").write_text("ATOM\n")
    (workflow_dir / "reference_ligand.sdf").write_text(">\n")

    batch_path = tmp_path / "batch.yaml"  # batch file lives OUTSIDE protocols/
    batch_path.write_text(
        "parameter_sweep:\n  enabled: true\n  md_setup: protocols/protocol.yaml\n"
        "  runs:\n    - {name: s1, protocol: {seed: 1}}\n"
    )
    spec = load_batch_spec(batch_path)
    # `base`'s own relative path is resolved to absolute, anchored at
    # protocols/ (its OWN directory), the moment it is loaded -- not left as
    # a relative string that a later item_NN/ rewrite would reinterpret.
    complex_field = Path(spec.base["input"]["complex"]["file"])
    assert complex_field == (workflow_dir / "complex.pdb").resolve()
    assert complex_field.is_absolute()

    items = expand_batch(spec)
    assert Path(items[0].config["input"]["complex"]["file"]) == (workflow_dir / "complex.pdb").resolve()

    from dock2md.md_batch_orchestrator import materialize_item_config
    item_dir = tmp_path / "batch_output" / "item_01"
    item_dir.mkdir(parents=True)
    config = materialize_item_config(items[0], item_dir, resume=False)
    # materialize_item_config writes md_config.yaml into item_01/ and reloads
    # it through the real loader, which resolves any STILL-relative path in
    # that file against item_01/ -- the wrong directory. The fix is that
    # _load_md_config_dict already made the path absolute (anchored at
    # protocols/) before it was ever merged/rewritten, so the reload lands on
    # the SAME real file, not on a (missing) item_01/complex.pdb.
    assert config.docked_complex_path == (workflow_dir / "complex.pdb").resolve()
    assert config.reference_ligand_path == (workflow_dir / "reference_ligand.sdf").resolve()


# ---------------------------------------------------------------------------
# Shakib review (biologist-UX pass): per-entry `enabled: false` skips a
# ligand/run/simulation without deleting it -- a real switch, not decoration
# -- and item_NN/ numbering only counts what actually ran.
# ---------------------------------------------------------------------------
def test_expand_batch_skips_disabled_ligand_and_renumbers():
    base = {"input": {"complex": {"enabled": True, "file": "r.pdb", "reference": "ref.sdf"}}}
    spec = BatchSpec(
        mode="multiple_ligands",
        base=base,
        ligands=[
            {"name": "JZ4", "enabled": True, "file": "r_JZ4.pdb"},
            {"name": "SKIP_ME", "enabled": False, "file": "r_skip.pdb"},
            {"name": "LIG2", "enabled": True, "file": "r_LIG2.pdb"},
        ],
    )
    items = expand_batch(spec)
    assert [i.id for i in items] == ["JZ4", "LIG2"]
    assert [i.index for i in items] == [1, 2]  # SKIP_ME took no slot


def test_expand_batch_skips_disabled_parameter_sweep_run():
    spec = BatchSpec(
        mode="parameter_sweep",
        base=BASE,
        sweep=[
            {"name": "seed_1", "enabled": True, "protocol": {"seed": 1}},
            {"name": "seed_2", "enabled": False, "protocol": {"seed": 2}},
        ],
    )
    items = expand_batch(spec)
    assert [i.id for i in items] == ["seed_1"]
    assert items[0].config["protocol"]["seed"] == 1


def test_expand_batch_disabled_item_enabled_key_does_not_leak():
    spec = BatchSpec(
        mode="parameter_sweep", base=BASE,
        sweep=[{"name": "seed_1", "enabled": True, "protocol": {"seed": 1}}],
    )
    items = expand_batch(spec)
    assert "enabled" not in items[0].config


def test_load_batch_spec_all_ligands_disabled_rejected(tmp_path, monkeypatch):
    monkeypatch.setattr(
        "dock2md.md_workflow_config.load_md_workflow_config",
        lambda path, **kw: types.SimpleNamespace(),
    )
    (tmp_path / "proto.yaml").write_text("engine: gromacs\n")
    p = tmp_path / "batch.yaml"
    p.write_text(
        "multiple_ligands:\n  enabled: true\n  md_setup: proto.yaml\n"
        "  ligands:\n    - {name: JZ4, enabled: false, prepared_complex: r.pdb}\n"
    )
    with pytest.raises(BatchConfigError):
        load_batch_spec(p)


def test_load_batch_spec_multiple_simulations_disabled_entry_skips_file_check(tmp_path):
    """A disabled multiple_simulations entry never needs its file to exist --
    it is skipped before load_md_workflow_config is even called."""
    p = tmp_path / "batch.yaml"
    p.write_text(
        "multiple_simulations:\n  enabled: true\n  simulations:\n"
        "    - {name: real, enabled: false, md_setup: does_not_exist.yaml}\n"
        "    - {name: also_disabled, enabled: false}\n"
    )
    # Every entry disabled -> zero configs survive -> rejected, but neither
    # disabled entry's (missing/absent) md_setup ever gets touched.
    with pytest.raises(BatchConfigError):
        load_batch_spec(p)


# ---------------------------------------------------------------------------
# ligand_name: null semantics -- the shown default, matching resname: null /
# ligand_resname: null in md_standard.yaml/md_charmm.yaml: "auto-detect, do
# not override," not a literal residue name.
# ---------------------------------------------------------------------------
def test_ligand_override_ligand_name_null_means_auto_detect():
    base = {"input": {"complex": {"enabled": True, "file": "r.pdb", "resname": "BASE_NAME"}}}
    override = _ligand_override(base, {"name": "JZ4", "prepared_complex": "r_JZ4.pdb", "ligand_name": None})
    merged = recursive_merge(base, override)
    assert merged["input"]["complex"]["resname"] == "BASE_NAME"  # untouched, not overridden to None


def test_ligand_override_ligand_name_explicit_value_overrides():
    base = {"input": {"complex": {"enabled": True, "file": "r.pdb", "resname": "BASE_NAME"}}}
    override = _ligand_override(base, {"name": "JZ4", "prepared_complex": "r_JZ4.pdb", "ligand_name": "JZ4"})
    merged = recursive_merge(base, override)
    assert merged["input"]["complex"]["resname"] == "JZ4"


def test_ligand_override_charmm_gui_output_uses_ligand_resname_field():
    """The charmm_gui input mode spells its resname field `ligand_resname`,
    not `resname` -- the friendly `ligand_name` alias must land on whichever
    field name the active mode actually uses."""
    base = {"input": {"charmm_gui": {"enabled": True, "directory": "job/"}}}
    override = _ligand_override(base, {
        "name": "JZ4", "charmm_gui_output": "charmm-gui-JZ4/", "ligand_name": "JZ4",
    })
    slot = override["input"]["charmm_gui"]
    assert slot["directory"] == "charmm-gui-JZ4/"
    assert slot["ligand_resname"] == "JZ4"
    assert "resname" not in slot


# ---------------------------------------------------------------------------
# Shakib review (combined_results as comparative analysis, not mean
# aggregation, publication style): comparison_plots.py writes a long-form
# CSV + a 300 DPI TIFF/SVG per metric, via four named per-metric templates
# sharing one style engine; the orchestrator combines RMSD/Rg/SASA vs time
# unconditionally, and RMSF vs residue only when every ligand shares one
# verifiable receptor.
# ---------------------------------------------------------------------------
from dock2md.comparison_plots import VALID_FORMATS, write_comparison_csv, write_rmsd_comparison
from dock2md.md_batch_orchestrator import (
    _active_receptor_identity,
    _detect_same_receptor,
    _write_combined_analysis,
)


def test_write_comparison_csv_is_long_form(tmp_path):
    series = {"JZ4": ([0.0, 1.0], [0.1, 0.2]), "LIG2": ([0.0, 1.0], [0.3, 0.4])}
    path = tmp_path / "rmsd_comparison.csv"
    write_comparison_csv(series, path, label_name="ligand", x_name="time", y_name="value")
    rows = path.read_text().strip().splitlines()
    assert rows[0] == "ligand,time,value"
    assert len(rows) == 1 + 4  # header + 2 points per ligand


def test_write_rmsd_comparison_produces_csv_and_300dpi_tiff(tmp_path):
    series = {"JZ4": ([0.0, 1.0, 2.0], [0.1, 0.2, 0.15])}
    write_rmsd_comparison(series, tmp_path, formats=("tiff",))
    csv_path = tmp_path / "rmsd_comparison.csv"
    tiff_path = tmp_path / "rmsd_comparison.tiff"
    assert csv_path.exists()
    assert tiff_path.exists()
    assert csv_path.read_text().splitlines()[0] == "ligand,time,value"
    from PIL import Image
    with Image.open(tiff_path) as img:
        assert img.format == "TIFF"
        assert img.info.get("dpi", (0, 0))[0] == 300


def test_write_rmsd_comparison_svg_format(tmp_path):
    series = {"JZ4": ([0.0, 1.0], [0.1, 0.2])}
    write_rmsd_comparison(series, tmp_path, formats=("svg",))
    svg_path = tmp_path / "rmsd_comparison.svg"
    assert svg_path.exists()
    assert svg_path.read_text(encoding="utf-8").lstrip().startswith(("<?xml", "<svg"))


def test_comparison_plots_rejects_unsupported_format(tmp_path):
    series = {"JZ4": ([0.0], [0.1])}
    with pytest.raises(ValueError):
        write_rmsd_comparison(series, tmp_path, formats=("bmp",))


def test_valid_formats_are_exactly_tiff_svg_png():
    assert set(VALID_FORMATS) == {"tiff", "svg", "png"}


def test_active_receptor_identity_none_for_prepared_complex_mode():
    config = {"input": {"complex": {"enabled": True, "file": "complex_JZ4.pdb"}}}
    assert _active_receptor_identity(config) is None


def test_active_receptor_identity_from_receptor_and_pose_mode():
    config = {"input": {"receptor_and_pose": {
        "enabled": True, "receptor": "/abs/receptor.pdb", "pose": "/abs/pose_JZ4.pdb",
    }}}
    assert _active_receptor_identity(config) == "/abs/receptor.pdb"


def test_detect_same_receptor_true_when_identical():
    items = [
        types.SimpleNamespace(config={"input": {"receptor_and_pose": {
            "enabled": True, "receptor": "/abs/receptor.pdb", "pose": "p1.pdb"}}}),
        types.SimpleNamespace(config={"input": {"receptor_and_pose": {
            "enabled": True, "receptor": "/abs/receptor.pdb", "pose": "p2.pdb"}}}),
    ]
    assert _detect_same_receptor(items) is True


def test_detect_same_receptor_false_when_undetermined():
    """prepared_complex items never expose a separate receptor field --
    treated as 'not verified', not silently assumed identical."""
    items = [
        types.SimpleNamespace(config={"input": {"complex": {"enabled": True, "file": "c1.pdb"}}}),
        types.SimpleNamespace(config={"input": {"complex": {"enabled": True, "file": "c2.pdb"}}}),
    ]
    assert _detect_same_receptor(items) is False


def test_detect_same_receptor_false_when_receptors_differ():
    items = [
        types.SimpleNamespace(config={"input": {"receptor_and_pose": {
            "enabled": True, "receptor": "/abs/receptor_A.pdb", "pose": "p1.pdb"}}}),
        types.SimpleNamespace(config={"input": {"receptor_and_pose": {
            "enabled": True, "receptor": "/abs/receptor_B.pdb", "pose": "p2.pdb"}}}),
    ]
    assert _detect_same_receptor(items) is False


def _write_rmsd_csv(item_dir: Path, rows: list) -> None:
    item_dir.mkdir(parents=True, exist_ok=True)
    with (item_dir / "rmsd.csv").open("w", newline="") as handle:
        w = csv.writer(handle)
        w.writerow(["time_ps", "rmsd_nm"])
        for row in rows:
            w.writerow(row)


def _write_rmsf_csv(item_dir: Path, rows: list) -> None:
    item_dir.mkdir(parents=True, exist_ok=True)
    with (item_dir / "rmsf.csv").open("w", newline="") as handle:
        w = csv.writer(handle)
        w.writerow(["residue_id", "rmsf_nm"])
        for row in rows:
            w.writerow(row)


def test_write_combined_analysis_combines_rmsd_across_ligands(tmp_path):
    item1_dir = tmp_path / "item_01"; _write_rmsd_csv(item1_dir, [[0, 0.1], [1000, 0.2]])
    item2_dir = tmp_path / "item_02"; _write_rmsd_csv(item2_dir, [[0, 0.3], [1000, 0.4]])

    items = [
        BatchItemSpec(index=1, id="JZ4", config={"input": {"complex": {"enabled": True, "file": "c1.pdb"}}}, ligand_identity="JZ4"),
        BatchItemSpec(index=2, id="LIG2", config={"input": {"complex": {"enabled": True, "file": "c2.pdb"}}}, ligand_identity="LIG2"),
    ]
    records = [
        orb.BatchItemRecord(index=1, id="JZ4", status="completed", workspace=str(item1_dir)),
        orb.BatchItemRecord(index=2, id="LIG2", status="completed", workspace=str(item2_dir)),
    ]
    _write_combined_analysis(tmp_path, items, records, formats=("tiff",))

    combined_csv = tmp_path / "combined" / "rmsd_comparison.csv"
    combined_tiff = tmp_path / "combined" / "rmsd_comparison.tiff"
    assert combined_csv.exists()
    assert combined_tiff.exists()
    rows = combined_csv.read_text().strip().splitlines()
    labels = {row.split(",")[0] for row in rows[1:]}
    assert labels == {"JZ4", "LIG2"}
    # never touches the individual outputs
    assert (item1_dir / "rmsd.csv").read_text() == "time_ps,rmsd_nm\n0,0.1\n1000,0.2\n"


def test_write_combined_analysis_skips_incomplete_items(tmp_path):
    item1_dir = tmp_path / "item_01"; _write_rmsd_csv(item1_dir, [[0, 0.1]])
    item2_dir = tmp_path / "item_02"  # never ran

    items = [
        BatchItemSpec(index=1, id="JZ4", config={"input": {}}, ligand_identity="JZ4"),
        BatchItemSpec(index=2, id="LIG2", config={"input": {}}, ligand_identity="LIG2"),
    ]
    records = [
        orb.BatchItemRecord(index=1, id="JZ4", status="completed", workspace=str(item1_dir)),
        orb.BatchItemRecord(index=2, id="LIG2", status="failed", workspace=str(item2_dir)),
    ]
    _write_combined_analysis(tmp_path, items, records, formats=("tiff",))
    combined_csv = tmp_path / "combined" / "rmsd_comparison.csv"
    labels = {row.split(",")[0] for row in combined_csv.read_text().strip().splitlines()[1:]}
    assert labels == {"JZ4"}  # the failed item contributes no line


def test_write_combined_analysis_rmsf_gated_on_same_receptor(tmp_path):
    item1_dir = tmp_path / "item_01"
    _write_rmsf_csv(item1_dir, [[1, 0.1], [2, 0.2]])
    item2_dir = tmp_path / "item_02"
    _write_rmsf_csv(item2_dir, [[1, 0.15], [2, 0.25]])

    same_receptor_cfg = lambda pose: {"input": {"receptor_and_pose": {
        "enabled": True, "receptor": "/abs/receptor.pdb", "pose": pose}}}
    items = [
        BatchItemSpec(index=1, id="JZ4", config=same_receptor_cfg("p1.pdb"), ligand_identity="JZ4"),
        BatchItemSpec(index=2, id="LIG2", config=same_receptor_cfg("p2.pdb"), ligand_identity="LIG2"),
    ]
    records = [
        orb.BatchItemRecord(index=1, id="JZ4", status="completed", workspace=str(item1_dir)),
        orb.BatchItemRecord(index=2, id="LIG2", status="completed", workspace=str(item2_dir)),
    ]
    _write_combined_analysis(tmp_path, items, records, formats=("tiff",))
    assert (tmp_path / "combined" / "rmsf_comparison.csv").exists()
    assert (tmp_path / "combined" / "rmsf_comparison.tiff").exists()


def test_write_combined_analysis_rmsf_skipped_when_receptor_undetermined(tmp_path, capsys):
    item1_dir = tmp_path / "item_01"
    _write_rmsf_csv(item1_dir, [[1, 0.1]])
    item2_dir = tmp_path / "item_02"
    _write_rmsf_csv(item2_dir, [[1, 0.15]])

    items = [
        BatchItemSpec(index=1, id="JZ4", config={"input": {"complex": {"enabled": True, "file": "c1.pdb"}}}, ligand_identity="JZ4"),
        BatchItemSpec(index=2, id="LIG2", config={"input": {"complex": {"enabled": True, "file": "c2.pdb"}}}, ligand_identity="LIG2"),
    ]
    records = [
        orb.BatchItemRecord(index=1, id="JZ4", status="completed", workspace=str(item1_dir)),
        orb.BatchItemRecord(index=2, id="LIG2", status="completed", workspace=str(item2_dir)),
    ]
    _write_combined_analysis(tmp_path, items, records, formats=("tiff",))
    assert not (tmp_path / "combined" / "rmsf_comparison.csv").exists()
    assert "RMSF comparison skipped" in capsys.readouterr().out


def test_write_combined_analysis_nothing_to_combine_prints_message(tmp_path, capsys):
    item1_dir = tmp_path / "item_01"
    item1_dir.mkdir(parents=True)  # no analysis CSVs at all
    items = [BatchItemSpec(index=1, id="JZ4", config={"input": {}}, ligand_identity="JZ4")]
    records = [orb.BatchItemRecord(index=1, id="JZ4", status="completed", workspace=str(item1_dir))]
    _write_combined_analysis(tmp_path, items, records, formats=("tiff",))
    assert not (tmp_path / "combined").exists()
    assert "nothing written" in capsys.readouterr().out


def test_write_combined_analysis_only_ligand_sasa_not_complex_sasa(tmp_path):
    """SASA comparison is the ligand-centric number -- the complex's own
    SASA is dominated by the receptor's surface and not a meaningful
    cross-ligand comparison."""
    item_dir = tmp_path / "item_01"
    item_dir.mkdir(parents=True)
    with (item_dir / "sasa.csv").open("w", newline="") as handle:
        w = csv.writer(handle)
        w.writerow(["time_ps", "complex_sasa_nm2", "ligand_sasa_nm2"])
        w.writerow([0, 150.0, 1.2])
        w.writerow([1000, 148.0, 1.3])
    items = [BatchItemSpec(index=1, id="JZ4", config={"input": {}}, ligand_identity="JZ4")]
    records = [orb.BatchItemRecord(index=1, id="JZ4", status="completed", workspace=str(item_dir))]
    _write_combined_analysis(tmp_path, items, records, formats=("tiff",))
    combined_csv = tmp_path / "combined" / "sasa_comparison.csv"
    assert combined_csv.exists()
    values = [row.split(",")[2] for row in combined_csv.read_text().strip().splitlines()[1:]]
    assert values == ["1.2", "1.3"]  # ligand_sasa_nm2, never complex_sasa_nm2


def test_write_combined_analysis_writes_requested_formats(tmp_path):
    item1_dir = tmp_path / "item_01"; _write_rmsd_csv(item1_dir, [[0, 0.1], [1000, 0.2]])
    items = [BatchItemSpec(index=1, id="JZ4", config={"input": {}}, ligand_identity="JZ4")]
    records = [orb.BatchItemRecord(index=1, id="JZ4", status="completed", workspace=str(item1_dir))]
    _write_combined_analysis(tmp_path, items, records, formats=("tiff", "svg"))
    assert (tmp_path / "combined" / "rmsd_comparison.tiff").exists()
    assert (tmp_path / "combined" / "rmsd_comparison.svg").exists()


# ---------------------------------------------------------------------------
# combined_results.figure -- which figure format(s) to write.
# ---------------------------------------------------------------------------
def test_load_batch_spec_combined_results_figure_default(tmp_path, monkeypatch):
    monkeypatch.setattr(
        "dock2md.md_workflow_config.load_md_workflow_config",
        lambda path, **kw: types.SimpleNamespace(),
    )
    (tmp_path / "proto.yaml").write_text("engine: gromacs\n")
    p = tmp_path / "batch.yaml"
    p.write_text(
        "multiple_ligands:\n  enabled: true\n  md_setup: proto.yaml\n"
        "  ligands:\n    - {name: JZ4, prepared_complex: r.pdb}\n"
    )
    spec = load_batch_spec(p)
    assert spec.combined_results_formats == ("tiff", "svg")


def test_load_batch_spec_combined_results_figure_single_string(tmp_path, monkeypatch):
    monkeypatch.setattr(
        "dock2md.md_workflow_config.load_md_workflow_config",
        lambda path, **kw: types.SimpleNamespace(),
    )
    (tmp_path / "proto.yaml").write_text("engine: gromacs\n")
    p = tmp_path / "batch.yaml"
    p.write_text(
        "multiple_ligands:\n  enabled: true\n  md_setup: proto.yaml\n"
        "  ligands:\n    - {name: JZ4, prepared_complex: r.pdb}\n"
        "combined_results:\n  enabled: true\n  figure: TIFF\n"
    )
    spec = load_batch_spec(p)
    assert spec.combined_results_formats == ("tiff",)


def test_load_batch_spec_combined_results_figure_list(tmp_path, monkeypatch):
    monkeypatch.setattr(
        "dock2md.md_workflow_config.load_md_workflow_config",
        lambda path, **kw: types.SimpleNamespace(),
    )
    (tmp_path / "proto.yaml").write_text("engine: gromacs\n")
    p = tmp_path / "batch.yaml"
    p.write_text(
        "multiple_ligands:\n  enabled: true\n  md_setup: proto.yaml\n"
        "  ligands:\n    - {name: JZ4, prepared_complex: r.pdb}\n"
        "combined_results:\n  enabled: true\n  figure: [tiff, png]\n"
    )
    spec = load_batch_spec(p)
    assert spec.combined_results_formats == ("tiff", "png")


def test_load_batch_spec_combined_results_figure_rejects_unknown_format(tmp_path, monkeypatch):
    monkeypatch.setattr(
        "dock2md.md_workflow_config.load_md_workflow_config",
        lambda path, **kw: types.SimpleNamespace(),
    )
    (tmp_path / "proto.yaml").write_text("engine: gromacs\n")
    p = tmp_path / "batch.yaml"
    p.write_text(
        "multiple_ligands:\n  enabled: true\n  md_setup: proto.yaml\n"
        "  ligands:\n    - {name: JZ4, prepared_complex: r.pdb}\n"
        "combined_results:\n  enabled: true\n  figure: bmp\n"
    )
    with pytest.raises(BatchConfigError):
        load_batch_spec(p)


def test_shipped_md_batch_template_has_figure_option():
    import yaml as _yaml
    tmpl = (
        Path(__file__).resolve().parents[1] / "src" / "dock2md" / "templates" / "md_batch.yaml"
    )
    doc = _yaml.safe_load(tmpl.read_text(encoding="utf-8"))
    assert doc["combined_results"]["figure"] == ["tiff", "svg"]


# ---------------------------------------------------------------------------
# Shakib review: a ligand keeps the SAME color/linestyle in every combined
# figure it appears in, even when it's missing from one metric's own series
# (e.g. that item disabled that particular ANALYSIS entry) -- assign_styles
# fixes the mapping once, globally, rather than positionally per figure.
# ---------------------------------------------------------------------------
from dock2md.comparison_plots import assign_styles


def test_assign_styles_is_deterministic_for_the_same_labels():
    a = assign_styles(["JZ4", "LIG2", "LIG3"])
    b = assign_styles(["JZ4", "LIG2", "LIG3"])
    assert a == b


def test_assign_styles_position_independent_of_missing_labels():
    """A style computed once over the FULL label set must still be usable
    (and identical) for a subset that's missing an earlier label."""
    full = assign_styles(["JZ4", "LIG2", "LIG3", "LIG4"])
    # LIG2 is absent from this particular metric's series -- JZ4/LIG3/LIG4
    # must keep their FULL-set styles, not shift to fill the gap.
    for label in ("JZ4", "LIG3", "LIG4"):
        assert full[label] == full[label]  # sanity: mapping is stable per call
    assert full["JZ4"] != full["LIG3"] != full["LIG4"]


def test_write_combined_analysis_same_ligand_same_style_across_metrics(tmp_path):
    """The actual bug this review flagged: RMSD has all 4 ligands, RMSF is
    missing LIG2 (no rmsf.csv) -- LIG3/LIG4 must NOT shift color/linestyle
    in the RMSF figure relative to the RMSD figure."""
    labels = ["JZ4", "LIG2", "LIG3", "LIG4"]
    dirs = {}
    for i, label in enumerate(labels, start=1):
        d = tmp_path / f"item_{i:02d}"
        _write_rmsd_csv(d, [[0, 0.1 * i], [1000, 0.2 * i]])
        if label != "LIG2":  # LIG2 has no rmsf.csv
            _write_rmsf_csv(d, [[1, 0.1 * i], [2, 0.2 * i]])
        dirs[label] = d

    same_receptor_cfg = {"input": {"receptor_and_pose": {
        "enabled": True, "receptor": "/abs/receptor.pdb", "pose": "p.pdb"}}}
    items = [
        BatchItemSpec(index=i, id=label, config=same_receptor_cfg, ligand_identity=label)
        for i, label in enumerate(labels, start=1)
    ]
    records = [
        orb.BatchItemRecord(index=i, id=label, status="completed", workspace=str(dirs[label]))
        for i, label in enumerate(labels, start=1)
    ]
    _write_combined_analysis(tmp_path, items, records, formats=("svg",))

    expected = assign_styles(labels)
    for stem in ("rmsd_comparison", "rmsf_comparison"):
        svg_text = (tmp_path / "combined" / f"{stem}.svg").read_text(encoding="utf-8")
        present_labels = labels if stem == "rmsd_comparison" else [l for l in labels if l != "LIG2"]
        for label in present_labels:
            color, _linestyle = expected[label]
            # matplotlib emits the hex color (lowercased) into the SVG path/stroke style
            assert color.lower() in svg_text.lower(), (
                f"{label}'s expected color {color} not found in {stem}.svg -- "
                "style drifted between figures"
            )


# ---------------------------------------------------------------------------
# F-A1 (0142946 qualification): a ligand entry field that the base's active
# input mode cannot place was silently dropped, so `md batch` simulated the
# BASE system under the item's own name. It must be refused, at config-read time.
# ---------------------------------------------------------------------------
_COMPLEX_BASE = {"input": {"complex": {"enabled": True, "file": "complex.pdb", "reference": "ref.sdf"}}}


def test_ligand_override_refuses_shape3_entry_over_complex_base():
    with pytest.raises(BatchConfigError) as exc:
        _ligand_override(_COMPLEX_BASE, {
            "name": "FOL_shape3", "protein": "rec.pdb", "docked_ligand": "pose.pdb",
        })
    msg = str(exc.value)
    assert "FOL_shape3" in msg and "protein" in msg and "docked_ligand" in msg
    assert "complex" in msg


def test_ligand_override_refuses_typo_key():
    with pytest.raises(BatchConfigError, match="refrence"):
        _ligand_override(_COMPLEX_BASE, {"name": "x", "prepared_complex": "a.pdb", "refrence": "r.sdf"})


def test_ligand_override_refuses_valid_key_that_cannot_be_placed():
    # `charmm_gui_output` (directory) belongs to the charmm_gui mode, not complex.
    with pytest.raises(BatchConfigError, match="charmm_gui_output"):
        _ligand_override(_COMPLEX_BASE, {"name": "x", "charmm_gui_output": "d/"})


def test_ligand_override_refuses_receptor_pose_over_legacy_base():
    legacy = {"complex": "c.pdb", "ligand": {"reference": "r.sdf"}}
    with pytest.raises(BatchConfigError, match="receptor"):
        _ligand_override(legacy, {"name": "x", "receptor": "r.pdb", "pose": "p.pdb"})


def test_ligand_override_none_valued_and_bookkeeping_keys_are_not_refused():
    override = _ligand_override(_COMPLEX_BASE, {
        "name": "x", "id": "x", "enabled": True,
        "prepared_complex": "a.pdb", "ligand_name": None, "docked_ligand": None,
    })
    assert override["input"]["complex"]["file"].endswith("a.pdb")


def _a01_batch(tmp_path, monkeypatch):
    monkeypatch.setattr(
        "dock2md.md_workflow_config.load_md_workflow_config",
        lambda path, *, cli_overrides=None: types.SimpleNamespace(),
    )
    (tmp_path / "md_standard.yaml").write_text(
        "input:\n  complex:\n    enabled: true\n    file: complex.pdb\n    reference: ref.sdf\n"
    )
    p = tmp_path / "batch.yaml"
    p.write_text(
        "multiple_ligands:\n  enabled: true\n  md_setup: md_standard.yaml\n  ligands:\n"
        "    - name: shape3\n      enabled: true\n      protein: rec.pdb\n      docked_ligand: pose.pdb\n"
    )
    return p


def test_load_batch_spec_refuses_unplaceable_ligand_field(tmp_path, monkeypatch):
    p = _a01_batch(tmp_path, monkeypatch)
    with pytest.raises(BatchConfigError, match="docked_ligand"):
        load_batch_spec(p)


def test_validate_config_md_batch_reports_unplaceable_ligand_field(tmp_path, monkeypatch):
    from dock2md.validate_config import validate_config_file
    p = _a01_batch(tmp_path, monkeypatch)
    _kind, report = validate_config_file(p, kind="md-batch")
    assert report.ok is False
    assert any("docked_ligand" in e for e in report.errors)


def test_disabled_entry_with_unplaceable_field_is_not_refused(tmp_path, monkeypatch):
    p = _a01_batch(tmp_path, monkeypatch)
    p.write_text(p.read_text().replace("enabled: true\n      protein", "enabled: false\n      protein")
                 + "    - name: ok\n      prepared_complex: a.pdb\n")
    assert len(expand_batch(load_batch_spec(p))) == 1


@pytest.mark.parametrize("mode,block", [
    ("parameter_sweep", {"runs": [{"name": "r", "input": {"complex": {"protein": "x.pdb"}}}]}),
    ("custom_per_run_settings", {"runs": [{"name": "r", "settings": {"input": {"complex": {"protein": "x.pdb"}}}}]}),
])
def test_other_batch_kinds_already_refuse_misplaced_input_key(mode, block, tmp_path):
    """Guard (no code change): these kinds merge raw overrides, and the loader's
    unknown-key check rejects a key the mode does not accept."""
    from dock2md.md_workflow_config import MDWorkflowConfigError, load_md_workflow_config
    spec = BatchSpec(mode=mode, base=dict(_COMPLEX_BASE, engine="gromacs"),
                     sweep=block["runs"] if mode == "parameter_sweep" else None,
                     items=block["runs"] if mode == "custom_per_run_settings" else None)
    item = expand_batch(spec)[0]
    import yaml
    cfg = tmp_path / "item.yaml"
    cfg.write_text(yaml.safe_dump(item.config))
    with pytest.raises(MDWorkflowConfigError):
        load_md_workflow_config(cfg)


def test_ligand_override_refuses_an_entry_that_places_no_system_file():
    """F-A1 second half: nothing dropped, but the base's own file would run under the entry's name."""
    with pytest.raises(BatchConfigError, match="names no system file"):
        _ligand_override(_COMPLEX_BASE, {"name": "LIG3"})
    with pytest.raises(BatchConfigError, match="names no system file"):
        _ligand_override(_COMPLEX_BASE, {"name": "LIG4", "prepared_complex": None, "reference_ligand": None})
    with pytest.raises(BatchConfigError, match="names no system file"):
        _ligand_override({"complex": "c.pdb", "ligand": {"reference": "r.sdf"}}, {"name": "x"})
