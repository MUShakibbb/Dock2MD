"""
test_dd327_resume_disclosure.py

DD-327 (b): a resumed `md run` says so, in the manifest and in `PROVENANCE.md`, and says
which stages the sections cover.

Probed before the change: `md run --resume` rebuilt the manifest and PROVENANCE.md from the
stages it re-ran. Resuming a finished GROMACS run dropped "Effective simulation parameters",
"Equilibration evidence" and "Commands executed" (20 headings to 17) and the stage wall times;
an interrupted-then-resumed run kept only the `production` column -- and nothing in the
document said the rest was missing.

What must not change: a run that was NOT resumed has no `resume` key and no trace of this in
its documents.
"""

from __future__ import annotations

import json
from dataclasses import replace
from pathlib import Path

import dock2md.md_run_orchestrator as orch
from dock2md.md_ledger import MDLedgerWriter
from dock2md.md_resume import MDRunProvenance, md_run_provenance_path
from dock2md.publication_provenance import write_provenance_markdown
from dock2md.run_manifest import MDStageDetail, RunManifest
from dock2md.simulation_engine import AuthoritativeState, ResumePoint, SimulationRun
from tests.unit.test_md_run_orchestrator_dispatch import _Recorder, _make_config, _patch_engines

STAGES = {"em": "completed", "nvt": "completed", "npt": "completed", "production": "completed"}


def _resume_point(completed, interrupted=None) -> ResumePoint:
    return ResumePoint(
        completed_stages=frozenset(completed),
        authoritative_state=AuthoritativeState(coordinate_path=Path("x.gro"), checkpoint_path=None),
        interrupted_stage=interrupted,
    )


# ---- the record -------------------------------------------------------------


def test_a_run_that_was_not_resumed_has_no_record():
    assert orch._resume_record(None, STAGES) is None


def test_an_interrupted_resume_records_what_was_reused_and_what_ran():
    record = orch._resume_record(_resume_point({"em", "nvt", "npt"}, interrupted="production"), STAGES)
    assert record == {
        "resumed": True, "stages_reused": ["em", "nvt", "npt"],
        "stages_executed": ["production"], "interrupted_stage": "production",
    }


def test_resuming_a_finished_run_executes_nothing():
    record = orch._resume_record(_resume_point(set(STAGES)), STAGES)
    assert record["stages_reused"] == ["em", "nvt", "npt", "production"]
    assert record["stages_executed"] == []
    assert "interrupted_stage" not in record


def test_stage_order_follows_the_run_not_the_alphabet():
    record = orch._resume_record(_resume_point({"npt", "em", "nvt"}), STAGES)
    assert record["stages_reused"] == ["em", "nvt", "npt"]


def test_stage_order_does_not_depend_on_the_order_stage_status_arrived_in():
    """Probed: after resuming a finished run the stage_status keys came back as nvt, em, production, npt."""

    scrambled = {"nvt": "completed", "em": "completed", "production": "completed", "npt": "completed"}
    record = orch._resume_record(_resume_point(set(scrambled)), scrambled)
    assert record["stages_reused"] == ["em", "nvt", "npt", "production"]
    interrupted = orch._resume_record(_resume_point({"npt", "nvt", "em"}, interrupted="production"), scrambled)
    assert interrupted["stages_reused"] == ["em", "nvt", "npt"]
    assert interrupted["stages_executed"] == ["production"]


def test_protocol_v2_stages_are_ordered_too():
    """Review finding: only v1's four names were ranked, so v2's reused stages stayed in set-iteration order."""

    import random

    from dock2md.execution_policy import _STAGES_V2_CANONICAL

    canonical = list(_STAGES_V2_CANONICAL)
    for seed in range(5):
        scrambled = canonical[:]
        random.Random(seed).shuffle(scrambled)
        status = {stage: "completed" for stage in scrambled}
        record = orch._resume_record(_resume_point(set(canonical[:5]), interrupted=canonical[5]), status)
        assert record["stages_reused"] == canonical[:5], seed
        assert record["stages_executed"] == canonical[5:], seed


def test_the_five_stage_v2_fallback_is_ordered_too():
    fallback = ["minimize", "solvent_relax_thermalize", "density_relax", "restraint_release_w1",
                "restraint_release_w2", "restraint_release_w3", "production_v2"]
    status = {stage: "completed" for stage in reversed(fallback)}
    record = orch._resume_record(_resume_point(set(fallback[:4])), status)
    assert record["stages_reused"] == fallback[:4]


def test_stages_continued_is_absent_when_none_of_them_are_in_the_run():
    record = orch._resume_record(_resume_point({"em"}), STAGES, ["not_a_stage"])
    assert "stages_continued" not in record


def test_a_stage_outside_the_known_sequence_keeps_its_place_after_it():
    status = {"em": "completed", "production_v2": "completed", "nvt": "completed"}
    record = orch._resume_record(_resume_point({"em", "nvt"}), status)
    assert record["stages_reused"] == ["em", "nvt"]
    assert record["stages_executed"] == ["production_v2"]


# ---- manifest ---------------------------------------------------------------


def _manifest(stage: MDStageDetail) -> RunManifest:
    return RunManifest(command="md_run", dock2md_version="0.3.0rc2", md_stage=stage)


def test_the_record_survives_a_manifest_round_trip(tmp_path):
    record = {"resumed": True, "stages_reused": ["em"], "stages_executed": ["nvt"]}
    path = tmp_path / "run_manifest.json"
    _manifest(MDStageDetail(force_field_family="GAFF2", resume=record)).write(path)
    assert json.loads(path.read_text())["md_stage"]["resume"] == record
    assert RunManifest.from_dict(json.loads(path.read_text())).md_stage.resume == record


def test_a_run_that_was_not_resumed_writes_no_resume_key(tmp_path):
    path = tmp_path / "run_manifest.json"
    _manifest(MDStageDetail(force_field_family="GAFF2")).write(path)
    assert "resume" not in json.loads(path.read_text())["md_stage"]


# ---- PROVENANCE.md ----------------------------------------------------------


def _provenance(tmp_path, stage) -> str:
    path = tmp_path / "PROVENANCE.md"
    write_provenance_markdown(
        path, _manifest(stage), run_manifest_path=tmp_path / "run_manifest.json",
        citation_path=tmp_path / "CITATION.txt",
    )
    return path.read_text()


def test_a_resumed_run_says_so_and_what_the_sections_cover(tmp_path):
    stage = MDStageDetail(
        force_field_family="GAFF2", stage_status=dict(STAGES),
        resume={"resumed": True, "stages_reused": ["em", "nvt", "npt"], "stages_executed": ["production"],
                "interrupted_stage": "production"},
    )
    text = _provenance(tmp_path, stage)
    assert "### Resumed run" in text
    assert "The stage(s) em, nvt, npt were completed by an earlier invocation and were not run again" in text
    assert "this invocation executed: production (the interrupted stage `production` was run again from its start)" in text
    assert "cover only the stage(s) this invocation executed" in text
    assert "were overwritten by this one" in text
    methods = text.split("## Methods summary")[1]
    assert "resumed after the stage(s) em, nvt, npt" in methods


def test_an_interrupted_stage_is_called_continued_only_when_it_really_was(tmp_path):
    """No checkpoint -> the stage restarted. `stages_continued` is the record of a real -cpi continuation."""

    base = {"resumed": True, "stages_reused": ["em", "nvt", "npt"], "stages_executed": ["production"],
            "interrupted_stage": "production"}
    continued = MDStageDetail(force_field_family="GAFF2", stage_status=dict(STAGES),
                              resume={**base, "stages_continued": ["production"]})
    assert "was continued from its checkpoint" in _provenance(tmp_path, continued)
    restarted = MDStageDetail(force_field_family="GAFF2", stage_status=dict(STAGES), resume=base)
    text = _provenance(tmp_path, restarted)
    assert "was run again from its start" in text and "continued from its checkpoint" not in text


def test_the_record_carries_stages_continued_only_when_there_were_some():
    assert "stages_continued" not in orch._resume_record(_resume_point({"em"}, interrupted="nvt"), STAGES)
    record = orch._resume_record(_resume_point({"em"}, interrupted="nvt"), STAGES, ["nvt"])
    assert record["stages_continued"] == ["nvt"]


def test_resuming_a_finished_run_says_nothing_was_executed(tmp_path):
    stage = MDStageDetail(
        force_field_family="GAFF2", stage_status=dict(STAGES),
        resume={"resumed": True, "stages_reused": list(STAGES), "stages_executed": []},
    )
    assert "this invocation executed: none." in _provenance(tmp_path, stage)


def test_a_run_that_was_not_resumed_has_no_trace_of_it(tmp_path):
    text = _provenance(tmp_path, MDStageDetail(force_field_family="GAFF2", stage_status=dict(STAGES)))
    assert "Resumed run" not in text and "resumed" not in text.lower()


# ---- end to end through the orchestrator (fake engines) ---------------------


def test_the_orchestrator_records_a_resume_in_the_manifest_and_the_document(monkeypatch, tmp_path):
    recorder = _Recorder()
    _patch_engines(monkeypatch, recorder)
    config = _make_config(tmp_path, mode="apo", resume=True)
    config.workspace.mkdir(parents=True)
    ledger_path = config.workspace / "md.ledger.csv"
    with MDLedgerWriter(ledger_path) as ledger:
        for stage in ("em", "nvt", "npt"):
            ledger.write_row(
                compound_id=config.identifier, stage=stage, status="completed",
                coordinate_path=tmp_path / f"{stage}.gro", checkpoint_path=None,
                wall_seconds=1.0, exit_code=0, timestamp_utc="2026-01-01T00:00:00Z",
            )
    MDRunProvenance.capture(config).write(md_run_provenance_path(ledger_path))

    class FakeSimulationEngine:
        def run_all_stages(self, prepared, plan, workspace, *, compound_id, ledger, resume_from):
            recorder.resume_from = resume_from
            return SimulationRun(stage_status=dict(STAGES))

    monkeypatch.setattr(orch, "_build_simulation_backend", lambda config, resolved_execution: FakeSimulationEngine())

    manifest = orch.run_md_workflow(config)

    assert recorder.resume_from is not None
    assert manifest.md_stage.resume == {
        "resumed": True, "stages_reused": ["em", "nvt", "npt"], "stages_executed": ["production"],
    }
    assert "### Resumed run" in (config.workspace / "PROVENANCE.md").read_text()


def test_the_orchestrator_adds_nothing_to_a_run_that_was_not_resumed(monkeypatch, tmp_path):
    recorder = _Recorder()
    _patch_engines(monkeypatch, recorder)
    manifest = orch.run_md_workflow(_make_config(tmp_path, mode="apo", resume=False))
    assert manifest.md_stage.resume is None
    assert "resume" not in json.loads((tmp_path / "run_output" / "run_manifest.json").read_text())["md_stage"]


# ---- multi-replica runs ------------------------------------------------------

REUSED_ALL = {"resumed": True, "stages_reused": ["em", "nvt", "npt", "production"], "stages_executed": []}
INTERRUPTED = {"resumed": True, "stages_reused": ["em", "nvt", "npt"], "stages_executed": ["production"],
               "interrupted_stage": "production"}


def _replica_stage(first, second) -> MDStageDetail:
    entries = []
    for index, resume in enumerate((first, second), start=1):
        entry = {"index": index, "label": f"replica_{index:02d}", "seed": 41 + index, "workspace": f"/w/{index}",
                 "stage_status": dict(STAGES)}
        if resume is not None:
            entry["resume"] = resume
        entries.append(entry)
    return MDStageDetail(force_field_family="GAFF2", stage_status=dict(STAGES), resume=first, replicas=entries)


def test_a_multi_replica_resume_describes_every_replica_not_just_the_first(tmp_path):
    """Probed by review: replica 1 finished, replica 2 interrupted -> a replica-1-only note said 'executed: none'."""

    text = _provenance(tmp_path, _replica_stage(REUSED_ALL, INTERRUPTED))
    section = text.split("### Resumed run")[1].split("\n### ")[0]
    assert "- replica_01: The stage(s) em, nvt, npt, production were completed" in section
    assert "this invocation executed: none." in section
    assert "- replica_02: The stage(s) em, nvt, npt were completed" in section
    assert "this invocation executed: production (the interrupted stage `production` was run again from its start)" in section
    # the tables are replica_01's, and the section says so
    assert "per-stage detail in this document is that of the first replica (replica_01)" in section
    assert "cover only the stage(s) replica_01 executed in this invocation (none)" in section


def test_a_replica_that_was_not_resumed_is_listed_as_such(tmp_path):
    text = _provenance(tmp_path, _replica_stage(None, INTERRUPTED))
    section = text.split("### Resumed run")[1].split("\n### ")[0]
    assert "- replica_01: not resumed; this invocation ran every stage." in section
    assert "which was not resumed, so its tables cover all of its stages" in section


def test_the_methods_sentence_names_each_replica(tmp_path):
    methods = _provenance(tmp_path, _replica_stage(REUSED_ALL, INTERRUPTED)).split("## Methods summary")[1]
    assert "replica_01: after the stage(s) em, nvt, npt, production" in methods
    assert "replica_02: after the stage(s) em, nvt, npt" in methods


def test_a_multi_replica_run_that_was_not_resumed_has_no_resume_keys(monkeypatch, tmp_path):
    """Review finding: `_drop_none` does not recurse into lists, so a None here became `"resume": null`."""

    _patch_engines(monkeypatch, _Recorder())
    config = replace(_make_config(tmp_path, mode="apo"), replicas=2, protocol={"seed": 42})
    orch.run_md_workflow(config)

    manifest = json.loads((config.workspace / "run_manifest.json").read_text())
    assert [sorted(r) for r in manifest["md_stage"]["replicas"]] == [
        ["index", "label", "seed", "stage_status", "workspace"],
    ] * 2
    assert "resume" not in manifest["md_stage"]
    assert "Resumed run" not in (config.workspace / "PROVENANCE.md").read_text()


def test_the_orchestrator_records_each_replicas_own_resume(monkeypatch, tmp_path):
    recorder = _Recorder()
    _patch_engines(monkeypatch, recorder)
    config = replace(_make_config(tmp_path, mode="apo", resume=True), replicas=2, protocol={"seed": 42})
    for index, finished in ((1, True), (2, False)):
        workspace = config.workspace / f"replica_{index:02d}"
        workspace.mkdir(parents=True)
        ledger_path = workspace / "md.ledger.csv"
        with MDLedgerWriter(ledger_path) as ledger:
            for stage in ("em", "nvt", "npt") + (("production",) if finished else ()):
                ledger.write_row(
                    compound_id=config.identifier, stage=stage, status="completed",
                    coordinate_path=tmp_path / f"{stage}.gro", checkpoint_path=None,
                    wall_seconds=1.0, exit_code=0, timestamp_utc="2026-01-01T00:00:00Z",
                )
            if not finished:  # started, never resolved: the signature of an external kill
                ledger.write_row(
                    compound_id=config.identifier, stage="production", status="running",
                    coordinate_path=None, checkpoint_path=None, wall_seconds=0.0, exit_code=-1,
                    timestamp_utc="2026-01-01T00:02:00Z",
                )
        MDRunProvenance.capture(config).write(md_run_provenance_path(ledger_path))

    class FakeSimulationEngine:
        def run_all_stages(self, prepared, plan, workspace, *, compound_id, ledger, resume_from):
            return SimulationRun(stage_status=dict(STAGES))

    monkeypatch.setattr(orch, "_build_simulation_backend", lambda config, resolved_execution: FakeSimulationEngine())
    manifest = orch.run_md_workflow(config)

    first, second = manifest.md_stage.replicas
    assert first["resume"]["stages_executed"] == [] and "interrupted_stage" not in first["resume"]
    assert second["resume"]["stages_executed"] == ["production"]
    assert second["resume"]["interrupted_stage"] == "production"
    text = (config.workspace / "PROVENANCE.md").read_text()
    assert "- replica_01:" in text and "- replica_02:" in text
