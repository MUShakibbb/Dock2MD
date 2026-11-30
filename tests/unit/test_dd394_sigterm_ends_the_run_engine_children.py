"""
F-R2: a SIGTERM to `dock2md run` exited it (143) and left its worker processes, and the engine
processes those started, running. `kill <pid>`, a supervisor or a wrapper that signals only the main
process were enough. These tests use real processes: a script that stands in for the run starts a
child that starts a grandchild, is sent SIGTERM, and must exit 143 with both gone.
"""

from __future__ import annotations

import contextlib
import os
import signal
import subprocess
import sys
import textwrap
import time
from pathlib import Path

import pytest

from dock2md.run_engine.termination import descendant_pids, terminate_children_on_sigterm, terminate_descendants

_SRC = str(Path(__file__).resolve().parents[2] / "src")

pytestmark = pytest.mark.skipif(sys.platform == "win32", reason="POSIX signals")


def _alive(pid: int) -> bool:
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return False
    # a zombie that nobody has reaped still answers kill(0); count it as gone
    proc_stat = Path(f"/proc/{pid}/stat")
    if proc_stat.is_file():
        try:
            state = proc_stat.read_text(encoding="utf-8", errors="replace").split(")")[-1].split()[0]
            return state != "Z"
        except OSError:
            return False
    try:
        out = subprocess.run(
            ["ps", "-o", "stat=", "-p", str(pid)], capture_output=True, text=True, timeout=5, check=False,
        ).stdout.strip()
        return bool(out) and not out.startswith("Z")
    except OSError:
        return True


def test_descendants_found_and_terminated(tmp_path):
    child = subprocess.Popen(
        [sys.executable, "-c",
         "import subprocess,sys,time; g=subprocess.Popen([sys.executable,'-c','import time; time.sleep(60)']);"
         "print(g.pid, flush=True); time.sleep(60)"],
        stdout=subprocess.PIPE, text=True,
    )
    grandchild = int(child.stdout.readline())
    try:
        assert {child.pid, grandchild} <= set(descendant_pids())
        found = terminate_descendants(grace_seconds=5)
        child.wait(timeout=10)
        assert found >= 2
        time.sleep(0.3)
        assert not _alive(grandchild)
    finally:
        child.kill()


_RUN_STANDIN = textwrap.dedent("""
    import subprocess, sys, time
    sys.path.insert(0, {src!r})
    from dock2md.run_engine.termination import terminate_children_on_sigterm
    cleaned = []
    with terminate_children_on_sigterm(grace_seconds=5):
        try:
            child = subprocess.Popen([sys.executable, "-c",
                "import subprocess,sys,time; g=subprocess.Popen([sys.executable,'-c','import time; time.sleep(60)']);"
                "print(g.pid, flush=True); time.sleep(60)"], stdout=subprocess.PIPE, text=True)
            print(child.pid, child.stdout.readline().strip(), flush=True)
            time.sleep(60)
        finally:
            print("cleanup ran", flush=True)
""")


def test_sigterm_ends_the_children_and_exits_143_after_running_cleanup():
    proc = subprocess.Popen(
        [sys.executable, "-c", _RUN_STANDIN.format(src=_SRC)], stdout=subprocess.PIPE, text=True,
    )
    child_pid, grandchild_pid = (int(x) for x in proc.stdout.readline().split())
    assert _alive(child_pid) and _alive(grandchild_pid)
    proc.send_signal(signal.SIGTERM)
    out = proc.stdout.read()
    assert proc.wait(timeout=30) == 143
    assert "cleanup ran" in out
    time.sleep(0.5)
    assert not _alive(child_pid), "the child the run started is still running"
    assert not _alive(grandchild_pid), "the engine process the child started is still running"


def test_the_handler_is_removed_afterwards_and_not_installed_off_the_main_thread():
    import threading

    before = signal.getsignal(signal.SIGTERM)
    with terminate_children_on_sigterm():
        assert signal.getsignal(signal.SIGTERM) is not before
    assert signal.getsignal(signal.SIGTERM) is before

    seen = []

    def in_thread():
        with terminate_children_on_sigterm():
            seen.append(signal.getsignal(signal.SIGTERM))

    worker = threading.Thread(target=in_thread)
    worker.start()
    worker.join()
    assert seen == [before]


def test_run_engine_run_goes_through_the_handler():
    """The engine's `run` wraps the real work in the handler (a source-level check; the behaviour is above)."""
    import inspect

    from dock2md.run_engine.coordinator import RunEngine

    source = inspect.getsource(RunEngine.run)
    assert "terminate_children_on_sigterm()" in source and "_run_unguarded" in source


# ---- found by the review of PR #406 ----------------------------------------------------------------

_BROKEN_POOL = textwrap.dedent("""
    import os, signal, subprocess, sys, time
    sys.path.insert(0, {src!r})
    from concurrent.futures import ProcessPoolExecutor, as_completed
    from concurrent.futures.process import BrokenProcessPool
    from dock2md.run_engine.termination import terminate_children_on_sigterm

    def die():
        os.kill(os.getpid(), signal.SIGKILL)

    def work():
        subprocess.run(["sleep", "6"])
        return "done"

    if __name__ == "__main__":
        with terminate_children_on_sigterm():
            ex = ProcessPoolExecutor(max_workers=2)
            futures = [ex.submit(work), ex.submit(die)]
            try:
                for f in as_completed(futures):
                    f.result()
            except BrokenProcessPool:
                pass
            ex.shutdown(wait=False, cancel_futures=True)
        print("recovered", flush=True)
""")


def test_a_worker_crash_does_not_hang_the_pool_recovery_under_the_handler(tmp_path):
    """
    The first version made every forked worker run the handler. When a worker died, the standard library
    SIGTERMs the others while it recovers the pool; a busy worker swallowed the signal, ignored every later
    one and the recovery blocked forever (DD-058C's recovery path, with no signal sent by anyone).
    """
    driver = tmp_path / "broken_pool_driver.py"
    driver.write_text(_BROKEN_POOL.format(src=_SRC), encoding="utf-8")
    proc = subprocess.run(
        [sys.executable, str(driver)], capture_output=True, text=True, timeout=90,
    )
    assert proc.returncode == 0, proc.stderr[-800:]
    assert "recovered" in proc.stdout


_SWALLOW = textwrap.dedent("""
    import subprocess, sys, time
    sys.path.insert(0, {src!r})
    from dock2md.run_engine.termination import terminate_children_on_sigterm
    with terminate_children_on_sigterm(grace_seconds=2):
        try:
            print("ready", flush=True)
            time.sleep(60)
        except (Exception, SystemExit):      # what plip_runner.analyze does around a PLIP call
            print("swallowed", flush=True)
        time.sleep(3)
        print("kept running", flush=True)
""")


def test_a_broad_except_around_a_compound_cannot_swallow_the_sigterm():
    proc = subprocess.Popen([sys.executable, "-c", _SWALLOW.format(src=_SRC)], stdout=subprocess.PIPE, text=True)
    assert proc.stdout.readline().strip() == "ready"
    proc.send_signal(signal.SIGTERM)
    out = proc.stdout.read()
    assert proc.wait(timeout=30) == 143
    assert "swallowed" not in out and "kept running" not in out


_PREEXISTING = textwrap.dedent("""
    import subprocess, sys, time
    sys.path.insert(0, {src!r})
    from dock2md.run_engine.termination import terminate_children_on_sigterm
    earlier = subprocess.Popen(["sleep", "60"])            # e.g. a notebook cell's background job
    print(earlier.pid, flush=True)
    with terminate_children_on_sigterm(grace_seconds=2):
        started = subprocess.Popen(["sleep", "60"])
        print(started.pid, flush=True)
        time.sleep(60)
""")


def test_only_what_the_run_started_is_killed():
    proc = subprocess.Popen([sys.executable, "-c", _PREEXISTING.format(src=_SRC)], stdout=subprocess.PIPE, text=True)
    earlier, started = int(proc.stdout.readline()), int(proc.stdout.readline())
    try:
        proc.send_signal(signal.SIGTERM)
        assert proc.wait(timeout=30) == 143
        time.sleep(0.5)
        assert not _alive(started), "the process the run started is still running"
        assert _alive(earlier), "a process that was there before the run was killed"
    finally:
        with contextlib.suppress(ProcessLookupError):
            os.kill(earlier, signal.SIGKILL)


def test_a_sigterm_handler_that_cannot_be_restored_is_left_alone(monkeypatch):
    """`signal.getsignal` is None for a handler not installed from Python; `signal.signal(..., None)` raises."""
    installed = []
    monkeypatch.setattr(signal, "getsignal", lambda signum: None)
    monkeypatch.setattr(signal, "signal", lambda signum, handler: installed.append(handler))
    with terminate_children_on_sigterm():
        pass
    assert installed == []


def test_without_ps_the_process_table_comes_from_proc(monkeypatch):
    from dock2md.run_engine import termination

    def no_ps(*args, **kwargs):
        raise FileNotFoundError("ps")

    monkeypatch.setattr(termination.subprocess, "run", no_ps)
    child = subprocess.Popen(["sleep", "30"])
    try:
        if not Path("/proc").is_dir():
            pytest.skip("no /proc on this platform")
        assert child.pid in descendant_pids()
    finally:
        child.kill()
        child.wait()
