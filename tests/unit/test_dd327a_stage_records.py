"""
test_dd327a_stage_records.py

DD-327 (a): each completed stage writes what it captured while it ran (DD-137's effective
`.mdp`, DD-150's equilibration evidence, its commands and their wall times) to
`stage_records/<stage>.json`, and a `--resume` that skips the stage reads it back, so the
resumed run's manifest and `PROVENANCE.md` describe all of the stages and not only the ones
that invocation executed.

Probed before the change (EV-BENCH-235): resuming a finished run dropped three sections from
`PROVENANCE.md` and the capture keys from `run_manifest.json`.

What must not change: a run that restores nothing keeps the DD-327 (b) wording and record, and
a stage with no readable record is simply absent, as it always was.
"""

from __future__ import annotations

import json
from pathlib import Path
from types import SimpleNamespace

import pytest

import dock2md.md_run_orchestrator as orch
from dock2md.publication_provenance import write_provenance_markdown
from dock2md.run_manifest import MDStageDetail, RunManifest
from dock2md.simulation_engine import (
    AuthoritativeState, ResumePoint, SimulationEngine, SimulationRun, SimulationRunV2, StageExecutionRecord,
    _STAGE_ORDER, _STAGE_ORDER_V2, _discard_stage_record, _in_run_order, _restore_stage_records, _stage_record_path,
    _write_stage_record,
)
from dock2md.md_ledger import MDLedgerWriter, read_last_completed_timestamps
from tests.unit.test_dd327_resume_disclosure import STAGES, _manifest, _provenance, _resume_point


def _ran(run: SimulationRun, stage: str, *, continued: bool = False) -> None:
    """What a stage leaves in the run while it executes."""

    run.effective_mdp[stage] = {"integrator": "md", "ref-t": "300", "tau-t": f"{stage}-tau"}
    run.equilibration_evidence[stage] = {"stage": stage, "verdict": "converged"}
    run.commands_executed.append(StageExecutionRecord(stage, "grompp", f"gmx grompp -f {stage}.mdp", 0, 1.5))
    run.commands_executed.append(StageExecutionRecord(stage, "mdrun", f"gmx mdrun -deffnm {stage}", 0, 10.0))
    if continued:
        run.continued_stages.append(stage)


COMPOUND = "X"
_RANK = {stage: i for i, stage in enumerate((*_STAGE_ORDER, *_STAGE_ORDER_V2))}


def _stamp(stage: str, run_id: int = 1) -> str:
    return f"2026-10-05T0{run_id}:00:{_RANK.get(stage, 0):02d}+00:00"


def _ledger(workspace: Path) -> Path:
    return Path(workspace) / "md.ledger.csv"


def _complete(workspace: Path, stage: str, run, *, run_id: int = 1) -> str:
    """What the stage runner does at completion: one timestamp into the ledger row and into the record."""

    stamp = _stamp(stage, run_id)
    with MDLedgerWriter(_ledger(workspace)) as ledger:
        ledger.write_row(
            compound_id=COMPOUND, stage=stage, status="completed", coordinate_path=None, checkpoint_path=None,
            wall_seconds=1.0, exit_code=0, timestamp_utc=stamp,
        )
    _write_stage_record(workspace, stage, run, stamp)
    return stamp


def _finished(workspace: Path, stages=_STAGE_ORDER, *, continued=(), run_id: int = 1) -> SimulationRun:
    run = SimulationRun()
    for stage in stages:
        _ran(run, stage, continued=stage in continued)
        _complete(workspace, stage, run, run_id=run_id)
    return run


def _restore(run, workspace, completed, order=_STAGE_ORDER, *, ledger=True) -> None:
    _restore_stage_records(
        run, workspace, frozenset(completed), order, _ledger(workspace) if ledger else None, COMPOUND if ledger else None,
    )


# ---- writing ----------------------------------------------------------------


def test_a_completed_stage_writes_its_record(tmp_path):
    run = SimulationRun()
    _ran(run, "nvt", continued=True)
    _write_stage_record(tmp_path, "nvt", run, "2026-10-05T01:00:00+00:00")
    payload = json.loads(_stage_record_path(tmp_path, "nvt").read_text())
    assert payload["stage"] == "nvt" and payload["schema"] == 1 and payload["continued"] is True
    assert payload["completed_at"] == "2026-10-05T01:00:00+00:00"
    assert payload["effective_mdp"]["tau-t"] == "nvt-tau"
    assert [c["label"] for c in payload["commands_executed"]] == ["grompp", "mdrun"]
    assert not list((tmp_path / "stage_records").glob("*.tmp"))


def test_a_record_holds_only_its_own_stage(tmp_path):
    run = _finished(tmp_path, ("em", "nvt"))
    payload = json.loads(_stage_record_path(tmp_path, "em").read_text())
    assert {c["stage"] for c in payload["commands_executed"]} == {"em"}
    assert run.effective_mdp.keys() == {"em", "nvt"}


def test_failing_to_write_a_record_never_raises(tmp_path):
    blocker = tmp_path / "workspace"
    blocker.write_text("a file where the directory should be")
    run = SimulationRun()
    _ran(run, "em")
    _write_stage_record(blocker, "em", run, "2026-10-05T01:00:00+00:00")  # must not raise


def test_a_stale_record_is_discarded_when_a_stage_starts(tmp_path):
    _finished(tmp_path, ("em",))
    assert _stage_record_path(tmp_path, "em").exists()
    _discard_stage_record(tmp_path, "em")
    assert not _stage_record_path(tmp_path, "em").exists()
    _discard_stage_record(tmp_path, "em")  # absent is fine


class _FakeEngine(SimulationEngine):
    """The real `_run_stage` and `run_all_stages`, with the gmx work replaced by what a stage leaves behind."""

    def __init__(self, *, fail_on=None):
        super().__init__()
        self.fail_on = fail_on
        self.started: list[str] = []

    def _resolve_gmx(self):
        return "gmx"

    def _run_stage_unguarded(self, gmx, stage, plan, prepared_system, state, run, workspace, attempt_continuation=False):
        self.started.append(stage)
        if stage == self.fail_on:
            from dock2md.exceptions import SimulationError
            raise SimulationError(f"{stage} failed")
        _ran(run, stage)
        return AuthoritativeState(coordinate_path=Path(workspace) / f"{stage}.gro")


def test_the_real_stage_runner_writes_the_record_after_a_stage_and_not_after_a_failure(tmp_path):
    engine = _FakeEngine(fail_on="nvt")
    run = SimulationRun()
    state = AuthoritativeState(coordinate_path=tmp_path / "x.gro")
    engine._run_stage("gmx", "em", None, None, state, run, tmp_path, compound_id=None, ledger=None)
    assert _stage_record_path(tmp_path, "em").exists()
    from dock2md.exceptions import SimulationError
    with pytest.raises(SimulationError):
        engine._run_stage("gmx", "nvt", None, None, state, run, tmp_path, compound_id=None, ledger=None)
    assert not _stage_record_path(tmp_path, "nvt").exists()


def test_a_rerun_of_a_stage_replaces_its_record_and_a_failed_rerun_leaves_none(tmp_path):
    engine = _FakeEngine()
    state = AuthoritativeState(coordinate_path=tmp_path / "x.gro")
    first = SimulationRun()
    engine._run_stage("gmx", "em", None, None, state, first, tmp_path, compound_id=None, ledger=None)
    before = _stage_record_path(tmp_path, "em").read_text()
    engine.fail_on = "em"
    from dock2md.exceptions import SimulationError
    with pytest.raises(SimulationError):
        engine._run_stage("gmx", "em", None, None, state, SimulationRun(), tmp_path, compound_id=None, ledger=None)
    assert before and not _stage_record_path(tmp_path, "em").exists()  # never a stale record


# ---- restoring --------------------------------------------------------------


def test_a_resume_restores_every_completed_stage_in_run_order(tmp_path):
    _finished(tmp_path)
    run = SimulationRun()
    _restore(run, tmp_path, {"production", "em", "npt", "nvt"}, _STAGE_ORDER)
    assert run.stages_restored == ["em", "nvt", "npt", "production"]
    assert list(run.effective_mdp) == ["em", "nvt", "npt", "production"]
    assert [c.stage for c in run.commands_executed] == [s for s in _STAGE_ORDER for _ in (0, 1)]
    assert run.effective_mdp["npt"]["tau-t"] == "npt-tau"
    assert run.equilibration_evidence["nvt"]["verdict"] == "converged"
    assert sum(c.wall_seconds for c in run.commands_executed if c.stage == "em") == 11.5


@pytest.mark.parametrize("order", [("production", "em", "npt", "nvt"), ("nvt", "production", "npt", "em")])
def test_restoration_does_not_depend_on_the_iteration_order_of_the_set(tmp_path, order):
    """`stage_status` keys of a resume came back as nvt, em, production, npt; a frozenset has no run order."""

    _finished(tmp_path)
    run = SimulationRun()
    _restore(run, tmp_path, order, _STAGE_ORDER)
    assert run.stages_restored == ["em", "nvt", "npt", "production"]


def test_only_the_completed_stages_are_restored(tmp_path):
    _finished(tmp_path)
    run = SimulationRun()
    _restore(run, tmp_path, {"em", "nvt"}, _STAGE_ORDER)
    assert run.stages_restored == ["em", "nvt"] and "npt" not in run.effective_mdp


def test_a_stage_without_a_record_is_left_absent_and_not_listed(tmp_path):
    _finished(tmp_path, ("em", "npt"))
    run = SimulationRun()
    _restore(run, tmp_path, {"em", "nvt", "npt"}, _STAGE_ORDER)
    assert run.stages_restored == ["em", "npt"] and "nvt" not in run.effective_mdp


@pytest.mark.parametrize("damage", [
    lambda p: p.write_text("{not json"),
    lambda p: p.write_text(json.dumps({"schema": 99, "stage": "em", "commands_executed": []})),
    lambda p: p.write_text(json.dumps({"schema": 1, "stage": "nvt", "commands_executed": []})),
    lambda p: p.write_text(json.dumps({"schema": 1, "stage": "em", "completed_at": _stamp("em"), "commands_executed": [{"bogus": 1}], "effective_mdp": {}})),
    lambda p: p.write_text(json.dumps({"schema": 1, "stage": "em", "completed_at": _stamp("em"), "commands_executed": [], "effective_mdp": "text"})),
], ids=["not-json", "other-schema", "other-stage", "malformed-command", "malformed-mdp"])
def test_an_unreadable_or_foreign_record_is_not_restored(tmp_path, damage):
    _finished(tmp_path, ("em",))
    damage(_stage_record_path(tmp_path, "em"))
    run = SimulationRun()
    _restore(run, tmp_path, {"em"}, _STAGE_ORDER)
    assert run.stages_restored == [] and run.commands_executed == [] and run.effective_mdp == {}


def test_an_earlier_continuation_is_restored_with_its_stage(tmp_path):
    _finished(tmp_path, continued=("production",))
    run = SimulationRun()
    _restore(run, tmp_path, _STAGE_ORDER, _STAGE_ORDER)
    assert run.continued_stages == ["production"]


def test_a_restored_stage_keeps_the_key_order_of_its_effective_mdp(tmp_path):
    """The parameter table lists keys as they arrive; a sorted record reordered its rows (found on a real resume)."""

    run = SimulationRun()
    _ran(run, "em")
    run.effective_mdp["em"] = {"integrator": "steep", "nsteps": "50000", "DispCorr": "EnerPres", "comm-mode": "Linear"}
    _complete(tmp_path, "em", run)
    restored = SimulationRun()
    _restore(restored, tmp_path, {"em"}, _STAGE_ORDER)
    assert list(restored.effective_mdp["em"]) == ["integrator", "nsteps", "DispCorr", "comm-mode"]


@pytest.mark.parametrize("seed", ["0", "1", "2", "3"])
def test_the_stage_status_of_a_resumed_run_is_in_run_order_whatever_the_hash_seed(tmp_path, seed):
    """Probed: after resuming a finished run, `Stage status` listed nvt, npt, em, production."""

    import subprocess, sys
    code = (
        "from pathlib import Path\n"
        "from types import SimpleNamespace\n"
        "from dock2md.simulation_engine import ResumePoint, AuthoritativeState, SimulationEngine\n"
        "class E(SimulationEngine):\n"
        "    def _resolve_gmx(self): return 'gmx'\n"
        "    def _run_stage(self, *a, **k): raise SystemExit('no stage should run')\n"
        "rp = ResumePoint(completed_stages=frozenset({'production','npt','nvt','em'}),"
        " authoritative_state=AuthoritativeState(coordinate_path=Path('x.gro')), interrupted_stage=None)\n"
        "run = E().run_all_stages(SimpleNamespace(coordinate_path=Path('x.gro')), None, Path(r'%s'), resume_from=rp)\n"
        "print(','.join(run.stage_status))\n" % tmp_path
    )
    out = subprocess.run(
        [sys.executable, "-c", code], capture_output=True, text=True, check=True,
        env={**__import__("os").environ, "PYTHONHASHSEED": seed},
    ).stdout.strip()
    assert out == "em,nvt,npt,production"


def test_in_run_order_puts_unknown_stages_after_the_known_sequence():
    assert _in_run_order({"zzz", "npt", "em", "aaa"}, _STAGE_ORDER) == ["em", "npt", "aaa", "zzz"]


def test_the_v2_sequence_restores_in_its_own_order(tmp_path):
    run = SimulationRunV2()
    for stage in _STAGE_ORDER_V2:
        _ran(run, stage)
        _complete(tmp_path, stage, run)
    restored = SimulationRunV2()
    _restore(restored, tmp_path, reversed(_STAGE_ORDER_V2[:5]), _STAGE_ORDER_V2)
    assert restored.stages_restored == list(_STAGE_ORDER_V2[:5])


def test_run_all_stages_restores_the_skipped_stages_then_runs_the_rest(tmp_path):
    _finished(tmp_path, ("em", "nvt", "npt"))
    # The stage that runs next starts from this file (a resume that cannot start refuses, DD-391).
    (tmp_path / "x.gro").write_text("gro")
    engine = _FakeEngine()
    resume = _resume_point({"em", "nvt", "npt"}, interrupted="production")
    resume.authoritative_state.coordinate_path = tmp_path / "x.gro"
    with MDLedgerWriter(_ledger(tmp_path)) as ledger:
        run = engine.run_all_stages(
            SimpleNamespace(coordinate_path=tmp_path / "x.gro"), None, tmp_path,
            compound_id=COMPOUND, ledger=ledger, resume_from=resume,
        )
    assert engine.started == ["production"]
    assert run.stages_restored == ["em", "nvt", "npt"]
    assert list(run.effective_mdp) == ["em", "nvt", "npt", "production"]
    assert [c.stage for c in run.commands_executed][:2] == ["em", "em"] and run.commands_executed[-1].stage == "production"
    assert run.stage_status["em"] == "completed"


def test_the_stage_runner_writes_one_timestamp_into_the_ledger_row_and_the_record(tmp_path):
    engine = _FakeEngine()
    state = AuthoritativeState(coordinate_path=tmp_path / "x.gro")
    with MDLedgerWriter(_ledger(tmp_path)) as ledger:
        engine._run_stage("gmx", "em", None, None, state, SimulationRun(), tmp_path, compound_id=COMPOUND, ledger=ledger)
    record = json.loads(_stage_record_path(tmp_path, "em").read_text())
    assert record["completed_at"] == read_last_completed_timestamps(_ledger(tmp_path), COMPOUND)["em"]


def test_a_fresh_run_restores_nothing(tmp_path):
    engine = _FakeEngine()
    run = engine.run_all_stages(SimpleNamespace(coordinate_path=tmp_path / "x.gro"), None, tmp_path)
    assert run.stages_restored == [] and engine.started == list(_STAGE_ORDER)


# ---- the manifest record ----------------------------------------------------


def test_the_resume_record_lists_restored_and_unrestored_stages():
    record = orch._resume_record(_resume_point({"em", "nvt", "npt"}, interrupted="production"), STAGES, [], ["em", "npt"])
    assert record["stages_restored"] == ["em", "npt"] and record["stages_not_restored"] == ["nvt"]


def test_nothing_restored_writes_the_dd327_b_record_unchanged():
    assert "stages_restored" not in orch._resume_record(_resume_point({"em"}), STAGES, [], [])
    assert "stages_restored" not in orch._resume_record(_resume_point({"em"}), STAGES, [], None)


def test_a_continuation_by_an_earlier_invocation_is_not_this_invocations():
    record = orch._resume_record(
        _resume_point({"em", "nvt", "npt"}, interrupted="production"), STAGES, ["npt", "production"], ["npt"],
    )
    assert record["stages_continued"] == ["production"]


# ---- the document -----------------------------------------------------------


def _resumed(**extra) -> MDStageDetail:
    return MDStageDetail(
        force_field_family="GAFF2", stage_status=dict(STAGES),
        resume={"resumed": True, "stages_reused": ["em", "nvt", "npt"], "stages_executed": ["production"], **extra},
    )


def test_a_fully_restored_resume_says_the_tables_cover_every_stage(tmp_path):
    text = _provenance(tmp_path, _resumed(stages_restored=["em", "nvt", "npt"], stages_not_restored=[]))
    assert "described from the records written when they ran (`stage_records/`)" in text
    assert "cover only the stage(s)" not in text and "no such record exists" not in text
    methods = text.split("## Methods summary")[1]
    assert "are taken from the records written when they ran" in methods
    assert "not restated here" not in methods


def test_a_partly_restored_resume_names_what_is_still_missing(tmp_path):
    text = _provenance(tmp_path, _resumed(stages_restored=["em", "npt"], stages_not_restored=["nvt"]))
    assert "The stage(s) em, npt, completed by an earlier invocation, are described from the records" in text
    assert "For the stage(s) nvt no usable record exists" in text
    assert "not restated here" in text.split("## Methods summary")[1]


def test_a_resume_that_restored_nothing_keeps_the_dd327_b_wording(tmp_path):
    text = _provenance(tmp_path, _resumed())
    assert "cover only the stage(s) this invocation executed; for the others they are absent" in text
    assert "stage_records" not in text


def test_a_multi_replica_resume_names_the_first_replicas_restoration(tmp_path):
    def entry(label, **extra):
        return {"label": label, "resume": {"resumed": True, "stages_reused": ["em", "nvt"],
                                           "stages_executed": ["npt", "production"], **extra}}

    stage = MDStageDetail(
        force_field_family="GAFF2", stage_status=dict(STAGES),
        replicas=[entry("replica_01", stages_restored=["em", "nvt"], stages_not_restored=[]), entry("replica_02")],
    )
    text = _provenance(tmp_path, stage)
    assert "that of the first replica (replica_01). The stage(s) em, nvt, completed by an earlier invocation" in text
    assert "as well as the stage(s) replica_01 executed in this invocation (npt, production)" in text


# ---- a record must belong to the run the ledger describes (review of 2026-10-05) -------------


def test_a_record_left_by_another_run_of_the_stage_is_not_restored(tmp_path):
    """
    Run 1 completed em and nvt. A later run into the same workspace (an older checkout that does not
    clear the records, or a failed unlink) completed them again and wrote a new ledger, then was
    killed. The records still say run 1.
    """

    _finished(tmp_path, ("em", "nvt"), run_id=1)
    _ledger(tmp_path).unlink()
    for stage in ("em", "nvt"):  # run 2: ledger rows with run 2's timestamps, records not rewritten
        with MDLedgerWriter(_ledger(tmp_path)) as ledger:
            ledger.write_row(
                compound_id=COMPOUND, stage=stage, status="completed", coordinate_path=None, checkpoint_path=None,
                wall_seconds=1.0, exit_code=0, timestamp_utc=_stamp(stage, run_id=2),
            )
    run = SimulationRun()
    _restore(run, tmp_path, {"em", "nvt"})
    assert run.stages_restored == [] and run.effective_mdp == {} and run.commands_executed == []


def test_the_latest_completed_row_of_a_stage_is_the_one_a_record_must_match(tmp_path):
    """A stage completed twice in one ledger (a re-run): only the record of the last completion counts."""

    _finished(tmp_path, ("em",), run_id=1)
    _finished(tmp_path, ("em",), run_id=2)  # appends a row and rewrites the record with run 2's stamp
    run = SimulationRun()
    _restore(run, tmp_path, {"em"})
    assert run.stages_restored == ["em"]


def test_with_no_ledger_to_check_against_nothing_is_restored(tmp_path):
    _finished(tmp_path, ("em",))
    run = SimulationRun()
    _restore(run, tmp_path, {"em"}, ledger=False)
    assert run.stages_restored == []
    _ledger(tmp_path).unlink()
    _restore(run, tmp_path, {"em"})
    assert run.stages_restored == []


def test_a_stage_finished_by_a_checkpoint_continuation_has_no_parameters_and_is_not_restored(tmp_path):
    """No grompp ran in the invocation that finished it, so its record has no effective .mdp and only the continuation's commands."""

    run = SimulationRun()
    run.commands_executed.append(StageExecutionRecord("production", "mdrun", "gmx mdrun -cpi", 0, 5.0))
    run.continued_stages.append("production")
    _complete(tmp_path, "production", run)
    restored = SimulationRun()
    _restore(restored, tmp_path, {"production"})
    assert restored.stages_restored == [] and restored.commands_executed == [] and restored.continued_stages == []


def test_a_stage_whose_evidence_could_not_be_captured_is_still_restored_as_a_fresh_run_would_show_it(tmp_path):
    run = SimulationRun()
    _ran(run, "em")
    del run.equilibration_evidence["em"]
    _complete(tmp_path, "em", run)
    restored = SimulationRun()
    _restore(restored, tmp_path, {"em"})
    assert restored.stages_restored == ["em"] and "em" not in restored.equilibration_evidence


def test_the_last_completed_timestamps_ignore_failed_rows_and_other_compounds(tmp_path):
    path = _ledger(tmp_path)
    with MDLedgerWriter(path) as ledger:
        for compound, stage, status, stamp in (
            ("X", "em", "completed", "t1"), ("X", "em", "completed", "t2"), ("X", "nvt", "failed", "t3"),
            ("Y", "em", "completed", "t4"), ("X", "npt", "running", "t5"),
        ):
            ledger.write_row(
                compound_id=compound, stage=stage, status=status, coordinate_path=None, checkpoint_path=None,
                wall_seconds=0.0, exit_code=0, timestamp_utc=stamp,
            )
    assert read_last_completed_timestamps(path, "X") == {"em": "t2"}
    assert read_last_completed_timestamps(tmp_path / "missing.csv", "X") == {}


def test_a_fully_restored_finished_run_does_not_mention_an_executed_none(tmp_path):
    text = _provenance(tmp_path, MDStageDetail(
        force_field_family="GAFF2", stage_status=dict(STAGES),
        resume={"resumed": True, "stages_reused": ["em", "nvt", "npt", "production"], "stages_executed": [],
                "stages_restored": ["em", "nvt", "npt", "production"], "stages_not_restored": []},
    ))
    assert "cover them." in text and "(none)" not in text.split("### Resumed run")[1].split("###")[0]


def test_the_missing_stage_wording_does_not_claim_the_run_wrote_no_record(tmp_path):
    text = _provenance(tmp_path, _resumed(stages_restored=["em"], stages_not_restored=["nvt", "npt"]))
    assert "no usable record exists" in text and "did not write one" not in text


def test_a_multi_replica_methods_sentence_needs_every_resumed_replica_restored(tmp_path):
    def entry(label, **extra):
        return {"label": label, "resume": {"resumed": True, "stages_reused": ["em"], "stages_executed": ["nvt"], **extra}}

    whole = MDStageDetail(force_field_family="GAFF2", stage_status=dict(STAGES), replicas=[
        entry("replica_01", stages_restored=["em"], stages_not_restored=[]),
        entry("replica_02", stages_restored=["em"], stages_not_restored=[]),
    ])
    partial = MDStageDetail(force_field_family="GAFF2", stage_status=dict(STAGES), replicas=[
        entry("replica_01", stages_restored=["em"], stages_not_restored=[]),
        entry("replica_02", stages_restored=["em"], stages_not_restored=["npt"]),
    ])
    assert "are taken from the records written when they ran" in _provenance(tmp_path, whole).split("## Methods summary")[1]
    assert "not restated here" in _provenance(tmp_path, partial).split("## Methods summary")[1]
