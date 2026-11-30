"""
DD-445: `dock2md` forwards SIGTERM/SIGINT to `mdrun` once, so `mdrun` writes its checkpoint, and records the stage
with the negative signal number, which DD-396's `read_interrupted_stage` reads as an interruption.

The child here is a shell script that behaves like the real `mdrun` did on the VM when it was signalled: it traps
TERM, writes `production.cpt` and exits 1. No GROMACS is needed.
"""

from __future__ import annotations

import os
import signal
import subprocess
import sys
import textwrap
import threading
import time
from pathlib import Path

import pytest

from dock2md.exceptions import SimulationError
from dock2md.md_ledger import MDLedgerWriter, read_interrupted_stage
from dock2md.simulation_engine import SimulationEngine, SimulationRun

SRC = Path(__file__).resolve().parents[2] / "src"

pytestmark = pytest.mark.skipif(sys.platform == "win32", reason="POSIX bash/SIGTERM signal forwarding")

FAKE_MDRUN = textwrap.dedent("""\
    #!/usr/bin/env bash
    echo started > started.flag
    trap 'echo term >> term.log; echo cpt > production.cpt; exit 1' TERM INT
    for i in $(seq 1 300); do sleep 0.1; done
    exit 0
""")


def _fake(tmp_path: Path, body: str = FAKE_MDRUN) -> Path:
    script = tmp_path / "fake_mdrun.sh"
    script.write_text(body)
    script.chmod(0o755)
    return script


def _wait_for(path: Path, seconds: float = 10.0) -> None:
    deadline = time.monotonic() + seconds
    while not path.exists():
        assert time.monotonic() < deadline, f"{path} never appeared"
        time.sleep(0.05)


def test_a_sigterm_during_mdrun_is_forwarded_once_and_recorded_as_minus_15(tmp_path):
    engine = SimulationEngine(gmx_bin="gmx", timeout=60.0)
    run = SimulationRun()
    before = signal.getsignal(signal.SIGTERM)

    def send():
        _wait_for(tmp_path / "started.flag")
        os.kill(os.getpid(), signal.SIGTERM)

    sender = threading.Thread(target=send)
    sender.start()
    with pytest.raises(SimulationError, match="interrupted by signal 15"):
        engine._run_command("production", "mdrun", [str(_fake(tmp_path))], tmp_path, run)
    sender.join()

    assert run.commands_executed[-1].exit_code == -15          # not the 1 that mdrun itself returned
    assert run.stage_status["production"] == "failed"
    assert (tmp_path / "production.cpt").exists()               # mdrun got to write its checkpoint
    assert (tmp_path / "term.log").read_text().splitlines() == ["term"]   # exactly one signal reached it
    assert signal.getsignal(signal.SIGTERM) is before           # the previous handler is back


def test_a_failure_that_is_not_a_signal_keeps_mdrun_s_own_exit_code(tmp_path):
    engine = SimulationEngine(gmx_bin="gmx", timeout=60.0)
    run = SimulationRun()
    script = _fake(tmp_path, "#!/usr/bin/env bash\necho boom >&2\nexit 3\n")
    with pytest.raises(SimulationError, match="exited 3"):
        engine._run_command("production", "mdrun", [str(script)], tmp_path, run)
    assert run.commands_executed[-1].exit_code == 3             # DD-396: an ordinary failure stays one


def test_a_successful_mdrun_is_unchanged_and_restores_the_handlers(tmp_path):
    engine = SimulationEngine(gmx_bin="gmx", timeout=60.0)
    run = SimulationRun()
    before = (signal.getsignal(signal.SIGTERM), signal.getsignal(signal.SIGINT))
    script = _fake(tmp_path, "#!/usr/bin/env bash\necho out\nexit 0\n")
    result = engine._run_command("production", "mdrun", [str(script)], tmp_path, run)
    assert result.returncode == 0 and result.stdout.strip() == "out"
    assert run.commands_executed[-1].exit_code == 0
    assert (signal.getsignal(signal.SIGTERM), signal.getsignal(signal.SIGINT)) == before


def test_only_mdrun_is_forwarded_to_a_grompp_is_run_as_before(tmp_path):
    engine = SimulationEngine(gmx_bin="gmx", timeout=60.0)
    run = SimulationRun()
    seen = {}
    # A grompp-labelled command must not install the forwarding handler: the handler in force while it runs is
    # the one that was there before.
    before = signal.getsignal(signal.SIGTERM)
    script = _fake(tmp_path, "#!/usr/bin/env bash\nexit 0\n")
    original = subprocess.run

    def spy(*args, **kwargs):
        seen["handler"] = signal.getsignal(signal.SIGTERM)
        return original(*args, **kwargs)

    import dock2md.simulation_engine as module
    module.subprocess.run = spy
    try:
        engine._run_command("production", "grompp", [str(script)], tmp_path, run)
    finally:
        module.subprocess.run = original
    assert seen["handler"] is before


def test_the_negative_signal_code_is_read_as_an_interruption_by_the_resume_rule(tmp_path):
    ledger = tmp_path / "md.ledger.csv"
    with MDLedgerWriter(ledger) as writer:
        writer.write_row(compound_id="C", stage="production", status="running", coordinate_path=None,
                         checkpoint_path=None, wall_seconds=0.0, exit_code=-1, timestamp_utc="t")
        writer.write_row(compound_id="C", stage="production", status="failed", coordinate_path=None,
                         checkpoint_path=None, wall_seconds=35.0, exit_code=-15, timestamp_utc="t")
    assert read_interrupted_stage(ledger, "C") == "production"


def test_a_sigterm_to_the_whole_process_group_gives_mdrun_exactly_one_signal_and_its_checkpoint(tmp_path):
    """What a VM stop does: SIGTERM to every process of the group, `dock2md` included."""
    script = _fake(tmp_path)
    runner = tmp_path / "runner.py"
    runner.write_text(textwrap.dedent(f"""\
        import sys
        from pathlib import Path
        from dock2md.exceptions import SimulationError
        from dock2md.simulation_engine import SimulationEngine, SimulationRun
        run = SimulationRun()
        try:
            SimulationEngine(gmx_bin="gmx", timeout=60.0)._run_command(
                "production", "mdrun", [{str(script)!r}], Path({str(tmp_path)!r}), run)
        except SimulationError as exc:
            print("INTERRUPTED", run.commands_executed[-1].exit_code, flush=True)
            sys.exit(0)
        print("NOT INTERRUPTED", flush=True)
        sys.exit(2)
    """))
    env = dict(os.environ, PYTHONPATH=str(SRC), PYTHONNOUSERSITE="1")
    process = subprocess.Popen([sys.executable, str(runner)], env=env, cwd=tmp_path,
                               stdout=subprocess.PIPE, text=True, start_new_session=True)
    try:
        _wait_for(tmp_path / "started.flag", 30.0)
        os.killpg(process.pid, signal.SIGTERM)
        out, _ = process.communicate(timeout=30)
    finally:
        if process.poll() is None:
            process.kill()
    assert process.returncode == 0 and out.strip() == "INTERRUPTED -15"
    assert (tmp_path / "production.cpt").exists()
    assert (tmp_path / "term.log").read_text().splitlines() == ["term"]


def test_a_signal_after_mdrun_already_exited_is_not_recorded(tmp_path):
    """The handler runs after `mdrun` finished: nothing was stopped, so the stage keeps its real exit code."""
    engine = SimulationEngine(gmx_bin="gmx", timeout=60.0)
    run = SimulationRun()
    forwarded: list[int] = []
    script = _fake(tmp_path, "#!/usr/bin/env bash\nexit 0\n")
    real_communicate = subprocess.Popen.communicate

    def communicate_then_signal(self, *args, **kwargs):
        out = real_communicate(self, *args, **kwargs)
        os.kill(os.getpid(), signal.SIGTERM)       # mdrun is gone; our handler is still installed
        return out

    with pytest.MonkeyPatch.context() as mp:
        mp.setattr(subprocess.Popen, "communicate", communicate_then_signal)
        engine._run_command("production", "mdrun", [str(script)], tmp_path, run)
    assert forwarded == []
    assert run.commands_executed[-1].exit_code == 0
    assert run.stage_status.get("production") != "failed"


def test_a_stop_signal_during_a_continuation_is_not_swallowed_into_a_restart(tmp_path, monkeypatch):
    """DD-445: the `-cpi` fallback catches a torn checkpoint; it must not turn a stop signal into a restart."""
    from dock2md.execution_policy import ExecutionPolicy
    from dock2md.exceptions import SimulationInterrupted
    from dock2md.md_resume import build_resume_point
    from tests.unit.test_dd391_stage_outputs_checked import _engine_writing, _prepared
    from tests.unit.test_dd396_resume_after_killed_mdrun import COMPOUND, FINISHED, _ledger

    engine, commands = _engine_writing(monkeypatch)

    def interrupted_cpi(self, stage, label, cmd, workspace, run):
        commands.append(list(cmd))
        run.stage_status[stage] = "failed"
        raise SimulationInterrupted("mdrun -cpi interrupted by signal 15")

    monkeypatch.setattr(SimulationEngine, "_run_command", interrupted_cpi)
    prep = tmp_path / "prep"
    prep.mkdir()
    prepared = _prepared(prep)
    plan = ExecutionPolicy().build_gromacs_plan(prepared, {})
    workspace = tmp_path / "sim"
    workspace.mkdir()
    (workspace / "production.tpr").write_text("tpr")
    (workspace / "production.cpt").write_text("cpt")
    path = _ledger(workspace, *FINISHED, ("production", "running", -1), ("production", "failed", -15))
    point = build_resume_point(path, COMPOUND)
    with pytest.raises(SimulationInterrupted):
        engine.run_all_stages(prepared, plan, workspace, resume_from=point)
    assert len(commands) == 1 and "-cpi" in commands[0]      # no grompp, no fresh mdrun


@pytest.mark.parametrize("on_failure", ["stop", "continue"])
def test_a_stop_signal_ends_a_batch_even_with_on_failure_continue(tmp_path, monkeypatch, on_failure):
    from types import SimpleNamespace

    from dock2md import md_batch_orchestrator as orch
    from dock2md.exceptions import SimulationInterrupted
    from dock2md.md_batch_config import BatchSpec

    items = [SimpleNamespace(index=k, id=f"i{k}", ligand_identity=None) for k in (1, 2, 3)]
    ran: list[str] = []

    def fake_workflow(config, device_preference=None):
        ran.append(config)
        raise SimulationInterrupted("interrupted by signal 15")

    monkeypatch.setattr(orch, "expand_batch", lambda spec: items)
    monkeypatch.setattr(orch, "batch_item_errors", lambda to_run, build: [])
    monkeypatch.setattr(orch, "materialize_item_config", lambda item, d, **kw: item.id)
    monkeypatch.setattr(orch, "run_md_workflow", fake_workflow)
    spec = BatchSpec(mode="multiple_ligands", on_failure=on_failure, workspace_root=str(tmp_path / "ws"),
                     combined_results=False)
    manifest = orch.run_md_batch(spec)
    assert ran == ["i1"]                                       # items 2 and 3 never started
    assert manifest.status == "failed"
    assert [r.status for r in manifest.items] == ["failed", "not_run", "not_run"]
