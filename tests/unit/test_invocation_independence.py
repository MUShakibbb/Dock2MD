"""
DD-135: reproducibility and checkpoint detection are independent of
invocation style.

`dock2md run` has two entry points -- a workflow YAML and CLI flags --
and until DD-135 they produced different kinds of run. The YAML path
wrote a manifest, PROVENANCE.md and CITATION.txt; the flags path wrote
none of them. That was not only a provenance gap: the manifest was also
what `classify_checkpoint` was given as its completion marker, so a
FINISHED flags-only run could never be recognised as finished, and
DD-133's `auto` default resumed it.

Each test below pins one of the four claims the DD makes, and the last
one fails against the pre-DD-135 code.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from dock2md.resume import RunProvenance, mark_run_completed, run_provenance_path
from dock2md.run_manifest import build_effective_configuration
from dock2md.utils import RunConfig
from dock2md.validation import (
    CHECKPOINT_COMPLETE,
    CHECKPOINT_RESUMABLE,
    classify_checkpoint,
)
from dock2md.workflow_config import load_workflow_config


def _flags_config(tmp_path: Path, **overrides) -> RunConfig:
    kwargs = dict(
        receptor=tmp_path / "receptor.pdb", ligands="library.sdf",
        csv_output=tmp_path / "out.csv", score_threshold=-7.0,
        box_center=(1.0, 2.0, 3.0), box_size=(20.0, 20.0, 20.0), engine="vina",
    )
    kwargs.update(overrides)
    return RunConfig(**kwargs)


# ---------- Claim 1: equivalent reproducibility metadata ----------


def test_workflow_and_flags_only_runs_build_the_same_effective_configuration(tmp_path):
    """
    The claim stated as an equality, not as a spot check of chosen keys:
    for the same inputs, the flags-only path's effective configuration
    must be indistinguishable from the workflow loader's own.

    This is what makes the two entry points equally reproducible, and it
    is only true because DD-135 moved the builder to a shared owner
    instead of giving the flags path a second copy.
    """
    receptor = tmp_path / "receptor.pdb"
    receptor.write_text("ATOM\n", encoding="utf-8")
    ligands = tmp_path / "library.smi"
    ligands.write_text("CCO ethanol\n", encoding="utf-8")
    csv_output = tmp_path / "interactions.csv"

    document = f"""
meta:
  schema_version: 2
receptor: {receptor}
ligands: {ligands}
docking:
  engine: vina
  box:
    center: [1.0, 2.0, 3.0]
    size: [20.0, 20.0, 20.0]
output:
  interactions_csv: {csv_output}
"""
    workflow_path = tmp_path / "workflow.yaml"
    workflow_path.write_text(document, encoding="utf-8")

    workflow = load_workflow_config(str(workflow_path))
    from_flags = build_effective_configuration(workflow.run_config)

    assert from_flags == workflow.effective_configuration


def test_effective_configuration_is_a_pure_function_of_run_config(tmp_path):
    """
    The builder must not consult anything but the config it is handed --
    that is what lets a path with no workflow call it at all.
    """
    config = _flags_config(tmp_path, allow_salts=True, n_conformers=7, embedding_seed=99)
    built = build_effective_configuration(config)

    assert built["allow_salts"] is True
    assert built["n_conformers"] == 7
    assert built["embedding_seed"] == 99
    assert built["engine"] == "vina"
    # The one value with no RunConfig field, defaulted for the flags path.
    assert built["interactions_enabled"] is True


# ---------- Claim 2: completion recognised regardless of invocation ----------


def test_completed_run_is_recognised_with_no_manifest_present(tmp_path):
    """
    The exact configuration that previously misclassified: a finished
    run whose outputs and fingerprint exist, with NO manifest anywhere.

    Before DD-135 this was `resumable`, and `auto` resumed it -- silently
    appending to a run that was already final.
    """
    primary = tmp_path / "out.csv"
    companion = tmp_path / "out.summary.csv"
    primary.write_text("x\n", encoding="utf-8")
    companion.write_text("y\n", encoding="utf-8")

    provenance = run_provenance_path(primary)
    RunProvenance.capture(_flags_config(tmp_path), "1.0.0").write(provenance)
    mark_run_completed(provenance)

    assert not (tmp_path / "run_manifest.json").exists()
    completed = RunProvenance.read(provenance).completed_at is not None
    assert completed

    state, detail = classify_checkpoint(
        primary=primary, companion=companion, provenance=provenance, completed=completed,
    )
    assert state == CHECKPOINT_COMPLETE
    assert "finished successfully" in detail


def test_an_interrupted_run_has_no_completion_stamp(tmp_path):
    """The other half: a fingerprint written but never stamped is resumable."""
    primary = tmp_path / "out.csv"
    companion = tmp_path / "out.summary.csv"
    primary.write_text("x\n", encoding="utf-8")
    companion.write_text("y\n", encoding="utf-8")

    provenance = run_provenance_path(primary)
    RunProvenance.capture(_flags_config(tmp_path), "1.0.0").write(provenance)

    assert RunProvenance.read(provenance).completed_at is None
    state, _ = classify_checkpoint(
        primary=primary, companion=companion, provenance=provenance, completed=False,
    )
    assert state == CHECKPOINT_RESUMABLE


def test_completion_stamp_preserves_the_fingerprint(tmp_path):
    """
    Marking completion must not re-derive the fingerprint. A run has to
    be judged against the configuration it STARTED with; recomputing at
    the end would silently bless a config that changed mid-run.
    """
    provenance = run_provenance_path(tmp_path / "out.csv")
    original = RunProvenance.capture(_flags_config(tmp_path, allow_salts=True), "1.0.0")
    original.write(provenance)

    mark_run_completed(provenance)

    reloaded = RunProvenance.read(provenance)
    assert reloaded.effective_config == original.effective_config
    assert reloaded.dock2md_version == "1.0.0"
    assert reloaded.completed_at is not None


def test_marking_completion_never_raises_when_the_fingerprint_is_missing(tmp_path):
    """
    Best-effort by contract: failing to record completion must never turn
    a successful run into a failed one.
    """
    mark_run_completed(tmp_path / "does_not_exist.json")  # must not raise


# ---------- Claim 3: legacy checkpoints keep working ----------


def test_pre_dd135_checkpoint_with_only_a_manifest_still_counts_as_complete(tmp_path):
    """
    Continuity. A run finished under DD-134 or earlier has a manifest and
    no `completed_at`. It must keep classifying as `complete` rather than
    silently becoming resumable when the user upgrades -- which would
    reintroduce the very append-to-final-output hazard DD-135 removes.

    The caller ORs the two signals; this pins the legacy half.
    """
    primary = tmp_path / "out.csv"
    companion = tmp_path / "out.summary.csv"
    primary.write_text("x\n", encoding="utf-8")
    companion.write_text("y\n", encoding="utf-8")
    provenance = run_provenance_path(primary)
    RunProvenance.capture(_flags_config(tmp_path), "1.0.0").write(provenance)

    legacy_manifest = tmp_path / "run_manifest.json"
    legacy_manifest.write_text("{}", encoding="utf-8")

    assert RunProvenance.read(provenance).completed_at is None
    legacy_completed = legacy_manifest.exists()

    state, _ = classify_checkpoint(
        primary=primary, companion=companion, provenance=provenance,
        completed=legacy_completed,
    )
    assert state == CHECKPOINT_COMPLETE


# ---------- Claim 4: the property this entry exists to establish ----------


def test_completion_detection_does_not_depend_on_manifest_generation(tmp_path):
    """
    THE regression test. The same finished run must be classified
    identically whether or not a manifest was produced.

    This fails against the pre-DD-135 code, where the manifest WAS the
    completion marker: without one, the run classified `resumable`.
    Coupling them is how an opt-in publication artifact came to decide a
    correctness property.
    """
    from dock2md.run_engine import RunEngine

    def _classify(directory: Path, *, write_manifest: bool) -> str:
        directory.mkdir(parents=True, exist_ok=True)
        primary = directory / "out.csv"
        companion = directory / "out.summary.csv"
        primary.write_text("x\n", encoding="utf-8")
        companion.write_text("y\n", encoding="utf-8")

        provenance = run_provenance_path(primary)
        config = _flags_config(directory)
        RunProvenance.capture(config, "1.0.0").write(provenance)
        mark_run_completed(provenance)

        if write_manifest:
            (directory / "run_manifest.json").write_text("{}", encoding="utf-8")

        # The REAL caller decides completion -- not a reimplementation of
        # its rule here, which would let the two drift apart silently.
        completed = RunEngine(config)._prior_run_completed(provenance)
        state, _ = classify_checkpoint(
            primary=primary, companion=companion, provenance=provenance, completed=completed,
        )
        return state

    with_manifest = _classify(tmp_path / "with", write_manifest=True)
    without_manifest = _classify(tmp_path / "without", write_manifest=False)

    assert with_manifest == without_manifest == CHECKPOINT_COMPLETE


# ---------- Decision 3: the run_manifest public shape ----------


def test_run_manifest_defaults_to_a_sibling_of_the_csv_output(tmp_path):
    config = _flags_config(tmp_path)
    assert config.run_manifest == tmp_path / "run_manifest.json"


def test_run_manifest_accepts_bool_and_path_and_normalizes_to_one_shape(tmp_path):
    """DD-131's pattern, applied at the RunConfig boundary so both entry points share it."""
    assert _flags_config(tmp_path, run_manifest=False).run_manifest is None
    assert _flags_config(tmp_path, run_manifest=None).run_manifest is None
    assert _flags_config(tmp_path, run_manifest=True).run_manifest == tmp_path / "run_manifest.json"

    explicit = tmp_path / "elsewhere" / "m.json"
    assert _flags_config(tmp_path, run_manifest=explicit).run_manifest == explicit
    # Normalized to Path even when handed a string.
    assert _flags_config(tmp_path, run_manifest=str(explicit)).run_manifest == explicit


def test_workflow_output_run_manifest_reaches_run_config(tmp_path):
    """
    The YAML key still wins, but now by flowing INTO RunConfig at
    construction rather than being read back out of the workflow by
    RunEngine -- which is what removed run_engine's workflow-based gate.
    """
    receptor = tmp_path / "receptor.pdb"
    receptor.write_text("ATOM\n", encoding="utf-8")
    ligands = tmp_path / "library.smi"
    ligands.write_text("CCO ethanol\n", encoding="utf-8")
    chosen = tmp_path / "custom_manifest.json"

    document = f"""
meta:
  schema_version: 2
receptor: {receptor}
ligands: {ligands}
docking:
  engine: vina
  box:
    center: [0.0, 0.0, 0.0]
    size: [20.0, 20.0, 20.0]
output:
  interactions_csv: {tmp_path / "interactions.csv"}
  run_manifest: {chosen}
"""
    path = tmp_path / "workflow.yaml"
    path.write_text(document, encoding="utf-8")

    workflow = load_workflow_config(str(path))
    assert workflow.run_config.run_manifest == chosen


def test_workflow_without_run_manifest_still_gets_one(tmp_path):
    """DD-062B's always-written behaviour for workflow runs is preserved exactly."""
    receptor = tmp_path / "receptor.pdb"
    receptor.write_text("ATOM\n", encoding="utf-8")
    ligands = tmp_path / "library.smi"
    ligands.write_text("CCO ethanol\n", encoding="utf-8")
    csv_output = tmp_path / "interactions.csv"

    document = f"""
meta:
  schema_version: 2
receptor: {receptor}
ligands: {ligands}
docking:
  engine: vina
  box:
    center: [0.0, 0.0, 0.0]
    size: [20.0, 20.0, 20.0]
output:
  interactions_csv: {csv_output}
"""
    path = tmp_path / "workflow.yaml"
    path.write_text(document, encoding="utf-8")

    workflow = load_workflow_config(str(path))
    assert workflow.run_config.run_manifest == csv_output.parent / "run_manifest.json"
