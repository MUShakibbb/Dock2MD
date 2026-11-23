"""
F-G4: when only `mdrun` is killed by a signal (an out-of-memory kill is SIGKILL) and `dock2md` stays alive to
see it, the ledger said `failed` with a negative exit code and `--resume` restarted the stage from its first
step, ignoring a valid checkpoint: 16 minutes of an 80 ns-class production discarded in the qualification
(G-04a). `dock2md` itself being killed left a `running` row and was already continued from the checkpoint
(DD-076, G-04b). The two now behave alike.
"""

from __future__ import annotations

import subprocess
from pathlib import Path

import pytest

from dock2md.md_ledger import MDLedgerWriter, read_interrupted_stage
from dock2md.md_resume import build_resume_point

COMPOUND = "LIG"


def _ledger(tmp_path, *rows):
    path = tmp_path / "md.ledger.csv"
    with MDLedgerWriter(path) as ledger:
        for stage, status, code in rows:
            done = status == "completed"
            ledger.write_row(
                compound_id=COMPOUND, stage=stage, status=status,
                coordinate_path=tmp_path / f"{stage}.gro" if done else None,
                checkpoint_path=tmp_path / f"{stage}.cpt" if done and stage != "em" else None,
                wall_seconds=1.0, exit_code=code, timestamp_utc="2026-10-17T00:00:00+00:00",
            )
    return path


FINISHED = [("em", "running", -1), ("em", "completed", 0), ("nvt", "running", -1), ("nvt", "completed", 0),
            ("npt", "running", -1), ("npt", "completed", 0)]


def test_a_stage_whose_mdrun_was_killed_by_a_signal_is_a_stage_to_continue(tmp_path):
    path = _ledger(tmp_path, *FINISHED, ("production", "running", -1), ("production", "failed", -9))
    assert read_interrupted_stage(path, COMPOUND) == "production"


def test_the_original_case_a_running_row_is_still_found(tmp_path):
    path = _ledger(tmp_path, *FINISHED, ("production", "running", -1))
    assert read_interrupted_stage(path, COMPOUND) == "production"


@pytest.mark.parametrize("code", [1, 2, 11, -1])
def test_a_failure_mdrun_reported_itself_stays_a_failure(tmp_path, code):
    """
    A positive exit code includes mdrun's graceful stop after SIGTERM (exit 1) and real errors. -1 is the
    ledger's placeholder for "no exit code": OpenMM runs in-process and writes `failed,-1` for every failure
    (NaN, a missing file, the DD-371 continuity refusals), and a GROMACS stage that failed before any command
    ran (a missing binary) gets it too. Continuing those would replay a failure no checkpoint can recover
    from, and an OpenMM resume would repeat it forever (review of PR #408).
    """
    path = _ledger(tmp_path, *FINISHED, ("production", "running", -1), ("production", "failed", code))
    assert read_interrupted_stage(path, COMPOUND) is None


def test_a_killed_stage_that_was_then_finished_is_not_interrupted_any_more(tmp_path):
    path = _ledger(tmp_path, *FINISHED, ("production", "running", -1), ("production", "failed", -9),
                   ("production", "running", -1), ("production", "completed", 0))
    assert read_interrupted_stage(path, COMPOUND) is None


def test_a_killed_stage_that_failed_again_for_its_own_reason_is_a_failure(tmp_path):
    path = _ledger(tmp_path, *FINISHED, ("production", "running", -1), ("production", "failed", -9),
                   ("production", "running", -1), ("production", "failed", 1))
    assert read_interrupted_stage(path, COMPOUND) is None


def test_the_resume_point_carries_the_killed_stage(tmp_path):
    path = _ledger(tmp_path, *FINISHED, ("production", "running", -1), ("production", "failed", -9))
    point = build_resume_point(path, COMPOUND)
    assert point is not None
    assert point.interrupted_stage == "production"
    assert point.completed_stages == frozenset({"em", "nvt", "npt"})


def test_the_engine_continues_a_killed_stage_from_its_checkpoint(tmp_path, monkeypatch):
    """Through the engine: the resume runs `mdrun -cpi`, not grompp + a fresh mdrun."""
    from dock2md.execution_policy import ExecutionPolicy
    from dock2md.simulation_engine import AuthoritativeState, SimulationEngine
    from tests.unit.test_dd391_stage_outputs_checked import _engine_writing, _prepared

    engine, commands = _engine_writing(monkeypatch)
    prep = tmp_path / "prep"
    prep.mkdir()
    prepared = _prepared(prep)
    plan = ExecutionPolicy().build_gromacs_plan(prepared, {})
    workspace = tmp_path / "sim"
    workspace.mkdir()
    (workspace / "production.tpr").write_text("tpr")
    (workspace / "production.cpt").write_text("cpt")
    path = _ledger(workspace, *FINISHED, ("production", "running", -1), ("production", "failed", -9))
    point = build_resume_point(path, COMPOUND)
    run = engine.run_all_stages(prepared, plan, workspace, resume_from=point)
    assert run.stage_status["production"] == "completed"
    assert [c[1] for c in commands] == ["mdrun"] and "-cpi" in commands[0]
    assert run.continued_stages == ["production"]


def test_sigkill_and_other_signals_below_minus_one_are_continued(tmp_path):
    for code in (-9, -15, -6, -11):
        path = tmp_path / f"l{-code}"
        path.mkdir()
        led = _ledger(path, *FINISHED, ("production", "running", -1), ("production", "failed", code))
        assert read_interrupted_stage(led, COMPOUND) == "production", code


def test_a_failed_minus_one_stage_with_no_checkpoint_restarts_cleanly(tmp_path, monkeypatch):
    """A GROMACS stage that failed before any command: no .tpr/.cpt, so a plain restart through grompp."""
    from dock2md.execution_policy import ExecutionPolicy
    from tests.unit.test_dd391_stage_outputs_checked import _engine_writing, _prepared

    engine, commands = _engine_writing(monkeypatch)
    prep = tmp_path / "prep"
    prep.mkdir()
    prepared = _prepared(prep)
    plan = ExecutionPolicy().build_gromacs_plan(prepared, {})
    workspace = tmp_path / "sim"
    workspace.mkdir()
    path = _ledger(workspace, *FINISHED, ("production", "running", -1), ("production", "failed", -1))
    point = build_resume_point(path, COMPOUND)
    assert point.interrupted_stage is None
    (workspace / "npt.gro").write_text("gro")
    (workspace / "npt.cpt").write_text("cpt")
    run = engine.run_all_stages(prepared, plan, workspace, resume_from=point)
    assert run.stage_status["production"] == "completed"
    assert [c[1] for c in commands] == ["grompp", "mdrun"] and "-cpi" not in commands[1]


def test_a_failed_continuation_falls_back_to_a_fresh_stage(tmp_path, monkeypatch):
    """`mdrun -cpi` exits non-zero (a torn or mismatched checkpoint): grompp plus a fresh mdrun follow."""
    import subprocess

    from dock2md.execution_policy import ExecutionPolicy
    from dock2md.simulation_engine import SimulationEngine
    from tests.unit.test_dd391_stage_outputs_checked import _engine_writing, _prepared

    engine, commands = _engine_writing(monkeypatch)
    real = SimulationEngine._run_command

    def refuse_cpi(self, stage, label, cmd, workspace, run):
        if "-cpi" in cmd:
            from dock2md.exceptions import SimulationError

            commands.append(list(cmd))
            run.stage_status[stage] = "failed"
            raise SimulationError("mdrun -cpi exited 1")
        return real(self, stage, label, cmd, workspace, run)

    monkeypatch.setattr(SimulationEngine, "_run_command", refuse_cpi)
    prep = tmp_path / "prep"
    prep.mkdir()
    prepared = _prepared(prep)
    plan = ExecutionPolicy().build_gromacs_plan(prepared, {})
    workspace = tmp_path / "sim"
    workspace.mkdir()
    (workspace / "production.tpr").write_text("tpr")
    (workspace / "production.cpt").write_text("cpt")
    path = _ledger(workspace, *FINISHED, ("production", "running", -1), ("production", "failed", -9))
    point = build_resume_point(path, COMPOUND)
    run = engine.run_all_stages(prepared, plan, workspace, resume_from=point)
    assert run.stage_status["production"] == "completed"
    kinds = [("cpi" if "-cpi" in c else c[1]) for c in commands]
    assert kinds == ["cpi", "grompp", "mdrun"]
    assert run.continued_stages == []
