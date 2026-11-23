"""
Unit tests for the DD-143 dispatch lifecycle and the local backend.

Two things are pinned here, and the first is the whole backward-
compatibility story:

1. An ATTACHED local dispatch calls the run entry point IN THIS
   PROCESS. No subprocess, and therefore no change to tracebacks,
   exit codes, signal handling or the progress writer -- and a
   RunEngine exception propagates as ITSELF rather than becoming a
   JobFailedError.
2. `DispatchEngine` holds no backend-specific knowledge. It is
   exercised here through a fake backend that never touches a
   filesystem, which is only possible because there is no `if backend
   == ...` anywhere in it.
"""

from __future__ import annotations

import os
from pathlib import Path

import pytest

from dock2md.dispatch.backend import (
    JobHandle,
    JobState,
    JobStatus,
    RunCommand,
    Workspace,
)
from dock2md.dispatch.engine import UNKNOWN_TOLERANCE_POLLS, DispatchEngine
from dock2md.dispatch.local_backend import LocalBackend
from dock2md.dispatch.profile import ExecutionProfile, Monitor, TransferSpec
from dock2md.dispatch.staging import build_staging_plan
from dock2md.exceptions import JobFailedError, JobTimeoutError, SubmissionError


class _ScienceFailed(Exception):
    """Stands in for a real Dock2MDError raised from inside RunEngine."""


def _plan(tmp_path):
    config_path = tmp_path / "workflow.yaml"
    config_path.write_text("x: 1\n", encoding="utf-8")
    return build_staging_plan(
        config_path=config_path, resolved_config=None, enforce_portability=False,
    )


def _command(fn=None):
    return RunCommand(argv=("dock2md", "run", "--config", "workflow.yaml"), in_process=fn)


# ==========================================================
# The invariant everything rests on
# ==========================================================


def test_attached_local_runs_in_this_process(tmp_path):
    seen = {}

    def invoke():
        seen["pid"] = os.getpid()

    profile = ExecutionProfile.default_local()
    engine = DispatchEngine(LocalBackend(profile), profile)
    result = engine.run(_plan(tmp_path), _command(invoke))

    assert seen["pid"] == os.getpid()
    assert result.succeeded


def test_attached_local_lets_the_original_exception_propagate(tmp_path):
    """
    The corollary of running in-process, and the reason it matters:
    a precise, actionable Dock2MDError must never be replaced by an
    exit code. `JobFailedError` exists only for a run that genuinely
    crossed a process boundary and lost the exception.
    """
    def invoke():
        raise _ScienceFailed("ligand preparation failed")

    profile = ExecutionProfile.default_local()
    engine = DispatchEngine(LocalBackend(profile), profile)

    with pytest.raises(_ScienceFailed, match="ligand preparation failed"):
        engine.run(_plan(tmp_path), _command(invoke))


def test_attached_local_emits_nothing_by_default(tmp_path, capsys):
    """
    A bare `dock2md run` now goes through this layer, so any
    unconditional progress line here would be new output on a command
    whose observable behaviour must not change.
    """
    profile = ExecutionProfile.default_local()
    engine = DispatchEngine(LocalBackend(profile), profile)
    engine.run(_plan(tmp_path), _command(lambda: None))

    captured = capsys.readouterr()
    assert captured.out == ""
    assert captured.err == ""


def test_attached_local_refuses_to_substitute_a_subprocess(tmp_path):
    """
    With no in-process form the backend fails loudly rather than
    re-invoking dock2md as a subprocess, which would silently change
    exit codes and tracebacks.
    """
    profile = ExecutionProfile.default_local()
    engine = DispatchEngine(LocalBackend(profile), profile)
    with pytest.raises(SubmissionError, match="in-process form"):
        engine.run(_plan(tmp_path), _command(None))


def test_local_upload_and_download_are_identity_not_skips(tmp_path):
    """
    The workspace IS the project directory, so "copy it into the
    workspace" is a copy from a directory to itself. Doing nothing is
    the correct implementation of that phase, not a carve-out.
    """
    profile = ExecutionProfile.default_local()
    backend = LocalBackend(profile)
    plan = _plan(tmp_path)
    workspace = backend.prepare(plan)

    assert Path(workspace.root) == tmp_path.resolve()
    before = sorted(p.name for p in tmp_path.iterdir())
    backend.upload(plan, workspace)
    backend.download(plan, workspace)
    assert sorted(p.name for p in tmp_path.iterdir()) == before


def test_local_cleanup_never_removes_the_users_project(tmp_path):
    profile = ExecutionProfile(cleanup="remove", transfer=TransferSpec())
    backend = LocalBackend(profile)
    plan = _plan(tmp_path)
    workspace = backend.prepare(plan)
    assert workspace.created is False
    backend.cleanup(workspace)
    assert tmp_path.is_dir()


# ==========================================================
# The lifecycle, through a backend that touches nothing
# ==========================================================


class _FakeBackend:
    """Records the phase order; no filesystem, no network."""

    name = "fake"

    def __init__(self, statuses):
        self.statuses = list(statuses)
        self.calls: list[str] = []
        self.cancelled = False

    def preflight(self):
        self.calls.append("preflight")

    def prepare(self, plan):
        self.calls.append("prepare")
        return Workspace(root="/remote/ws", log_path="/remote/ws/job.out", created=True, host="hpc")

    def upload(self, plan, workspace):
        self.calls.append("upload")

    def submit(self, command, workspace):
        self.calls.append("submit")
        return JobHandle(backend=self.name, scheduler="slurm", job_id="4242", workspace=workspace)

    def poll(self, handle):
        self.calls.append("poll")
        return self.statuses.pop(0) if self.statuses else JobStatus(JobState.COMPLETED, 0)

    def tail_log(self, handle, offset):
        return "", offset

    def download(self, plan, workspace):
        self.calls.append("download")

    def cancel(self, handle):
        self.cancelled = True

    def cleanup(self, workspace):
        self.calls.append("cleanup")


def _remote_profile(**monitor):
    return ExecutionProfile(
        backend="ssh", scheduler="slurm", remote_workdir="~/r",
        monitor=Monitor(poll_interval=0, **monitor),
    )


def test_lifecycle_phase_order_is_fixed(tmp_path):
    backend = _FakeBackend([JobStatus(JobState.RUNNING), JobStatus(JobState.COMPLETED, 0)])
    engine = DispatchEngine(backend, _remote_profile())
    engine.run(_plan(tmp_path), _command())

    ordered = [c for c in backend.calls if c != "poll"]
    assert ordered == ["preflight", "prepare", "upload", "submit", "download", "cleanup"]


def test_a_failed_job_still_downloads_its_output(tmp_path):
    """
    The default that matters most: a 24-hour simulation killed at its
    walltime must still return what it produced, or the framework is
    worse than no framework.
    """
    backend = _FakeBackend([JobStatus(JobState.FAILED, 1, "TIMEOUT")])
    engine = DispatchEngine(backend, _remote_profile())

    with pytest.raises(JobFailedError, match="TIMEOUT"):
        engine.run(_plan(tmp_path), _command())

    assert "download" in backend.calls


def test_a_failed_job_is_never_cleaned_up(tmp_path):
    """`cleanup: remove` means "tidy after success", never "destroy the evidence"."""
    backend = _FakeBackend([JobStatus(JobState.FAILED, 1, "OUT_OF_MEMORY")])
    profile = ExecutionProfile(
        backend="ssh", scheduler="slurm", remote_workdir="~/r",
        cleanup="remove", monitor=Monitor(poll_interval=0),
    )
    engine = DispatchEngine(backend, profile)

    with pytest.raises(JobFailedError):
        engine.run(_plan(tmp_path), _command())

    assert "cleanup" not in backend.calls


def test_a_single_unknown_poll_does_not_kill_the_run(tmp_path):
    """
    UNKNOWN is a real transient state -- the gap between a Slurm job
    leaving squeue and reaching sacct, or one flaky network poll.
    Killing a 20-hour simulation over it would be unforgivable.
    """
    backend = _FakeBackend([
        JobStatus(JobState.UNKNOWN, None, "sacct not ready"),
        JobStatus(JobState.RUNNING),
        JobStatus(JobState.COMPLETED, 0),
    ])
    engine = DispatchEngine(backend, _remote_profile())
    assert engine.run(_plan(tmp_path), _command()).succeeded


def test_a_persistently_unknown_job_eventually_fails(tmp_path):
    backend = _FakeBackend([JobStatus(JobState.UNKNOWN, None, "gone")] * (UNKNOWN_TOLERANCE_POLLS + 1))
    engine = DispatchEngine(backend, _remote_profile())
    with pytest.raises(JobFailedError, match="consecutive polls"):
        engine.run(_plan(tmp_path), _command())


def test_timeout_cancels_and_raises(tmp_path, monkeypatch):
    """
    Driven by a fake clock rather than real sleeping: a monitoring
    test that actually waits is a slow test that will one day be
    flaky on a loaded machine.
    """
    import dock2md.dispatch.engine as engine_module

    ticks = iter([0.0, 10.0, 20.0, 5000.0, 5000.0])
    monkeypatch.setattr(engine_module.time, "monotonic", lambda: next(ticks))

    backend = _FakeBackend([JobStatus(JobState.RUNNING)] * 50)
    engine = DispatchEngine(backend, _remote_profile(timeout=3600))

    with pytest.raises(JobTimeoutError, match="monitor.timeout"):
        engine.run(_plan(tmp_path), _command())
    assert backend.cancelled


def test_detached_returns_the_handle_without_downloading(tmp_path):
    backend = _FakeBackend([])
    engine = DispatchEngine(backend, _remote_profile(), detach=True)
    result = engine.run(_plan(tmp_path), _command())

    assert result.detached
    assert result.handle.job_id == "4242"
    assert "download" not in backend.calls
    assert "poll" not in backend.calls
