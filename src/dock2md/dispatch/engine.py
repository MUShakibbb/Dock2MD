"""
engine.py

DD-143: `DispatchEngine` -- the one place the execution lifecycle is
written down.

Backends never control ordering. They implement verbs; this class
calls them in a fixed sequence:

    preflight -> prepare -> upload -> submit -> monitor -> download -> cleanup

Every `dock2md run` goes through it, including a bare invocation with
no `--execution` profile. That is the point: logging, provenance,
cancellation, retrieval-on-failure and progress reporting are written
once here and are automatically true for every backend that will ever
be added -- rather than being implemented for SSH, forgotten for
Docker, and half-implemented for whatever comes after.

The cost of a single path is one asymmetry, stated plainly rather than
hidden. An ATTACHED local run raises the original `Dock2MDError` out
of `submit`, and this class lets it propagate untouched. Anything that
crossed a process boundary can only be reported as `JobFailedError`
carrying an exit code and a log tail, because a live Python exception
cannot survive that boundary. One path, two truthful error
vocabularies -- not one path and one pretend vocabulary.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import time
from dataclasses import dataclass
from typing import Callable, Optional

from ..exceptions import DispatchError, JobFailedError, JobTimeoutError
from .backend import ExecutionBackend, JobHandle, JobState, JobStatus, RunCommand, Workspace
from .profile import ExecutionProfile
from .staging import StagingPlan

#
# How long a job may sit in UNKNOWN before it is called a failure.
# UNKNOWN is a real, transient state -- the gap between a Slurm job
# leaving `squeue` and appearing in `sacct`, or a poll that raced a
# filesystem sync -- and treating the first occurrence as failure
# would abort successful runs. Expressed in consecutive polls rather
# than seconds so it scales with whatever `poll_interval` the user set.
#
UNKNOWN_TOLERANCE_POLLS = 5


@dataclass(frozen=True)
class DispatchResult:
    """What a dispatch produced, independent of which backend produced it."""

    status: JobStatus
    handle: Optional[JobHandle]
    workspace: Optional[Workspace]
    downloaded: bool
    detached: bool = False

    @property
    def succeeded(self) -> bool:
        return self.status.state is JobState.COMPLETED


class DispatchEngine:
    """
    Owns the lifecycle. Holds no backend-specific knowledge whatsoever
    -- if a line here needs an `if backend == ...`, the abstraction is
    wrong and the fix belongs in the backend, not in a branch here.
    """

    def __init__(
        self,
        backend: ExecutionBackend,
        profile: ExecutionProfile,
        *,
        detach: bool = False,
        emit: Optional[Callable[[str], None]] = None,
    ):
        self.backend = backend
        self.profile = profile
        self.detach = detach
        #
        # Silent by default, and that is load-bearing rather than
        # tidy. A bare `dock2md run` now goes through this class, so
        # any unconditional progress line here -- "workspace: ...",
        # "job in-process: completed" -- would be new output on a
        # command whose observable behaviour must not change. The CLI
        # supplies a real emitter only when an --execution profile was
        # given, which is exactly when a user has asked to be told
        # where their run is happening.
        #
        self._emit = emit if emit is not None else (lambda msg: None)

    # ------------------------------------------------------------------
    # Lifecycle
    # ------------------------------------------------------------------

    def run(self, plan: StagingPlan, command: RunCommand) -> DispatchResult:
        self.backend.preflight()

        workspace = self.backend.prepare(plan)
        self._note(f"workspace: {workspace.host}:{workspace.root}")

        self.backend.upload(plan, workspace)

        try:
            handle = self.backend.submit(command, workspace)
        except DispatchError:
            #
            # Submission failed with the workspace already populated.
            # Deliberately NOT cleaned up: an uploaded, unsubmitted
            # workspace is the single most useful thing to have when
            # debugging a rejected scheduler request.
            #
            raise

        if self.detach:
            self._note(
                f"detached: {handle.scheduler} job {handle.job_id} in "
                f"{workspace.host}:{workspace.root}"
            )
            return DispatchResult(
                status=JobStatus(JobState.RUNNING, None, "detached"),
                handle=handle, workspace=workspace, downloaded=False, detached=True,
            )

        status = self._monitor(handle)

        downloaded = self._retrieve(plan, workspace, status)

        if status.state is JobState.COMPLETED:
            self.backend.cleanup(workspace)
        else:
            #
            # A failed workspace is evidence. Cleanup is skipped
            # regardless of policy, because `cleanup: remove` means
            # "tidy up after a successful run", never "destroy the
            # only record of why this failed".
            #
            self._note(f"workspace kept for inspection: {workspace.host}:{workspace.root}")

        self._raise_for_status(status, handle)
        return DispatchResult(status=status, handle=handle, workspace=workspace, downloaded=downloaded)

    # ------------------------------------------------------------------
    # Monitoring
    # ------------------------------------------------------------------

    def _monitor(self, handle: JobHandle) -> JobStatus:
        interval = self.profile.monitor.poll_interval
        timeout = self.profile.monitor.timeout
        started = time.monotonic()
        offset = 0
        unknown_streak = 0
        last = JobStatus(JobState.PENDING, None, "not yet polled")

        while True:
            status = self.backend.poll(handle)

            if self.profile.monitor.stream_logs:
                text, offset = self.backend.tail_log(handle, offset)
                if text:
                    self._emit(text.rstrip("\n"))

            if status.state is JobState.UNKNOWN:
                unknown_streak += 1
                if unknown_streak >= UNKNOWN_TOLERANCE_POLLS:
                    return JobStatus(
                        JobState.FAILED, status.exit_code,
                        f"state unknown for {unknown_streak} consecutive polls: {status.detail}",
                    )
            else:
                unknown_streak = 0
                if status.state != last.state:
                    self._note(f"job {handle.job_id}: {status.state.value}")
                last = status

            if status.state.terminal:
                # One final read, so the tail of the log is never lost
                # to the race between the last poll and the job's own
                # last write.
                if self.profile.monitor.stream_logs:
                    text, offset = self.backend.tail_log(handle, offset)
                    if text:
                        self._emit(text.rstrip("\n"))
                return status

            if timeout is not None and (time.monotonic() - started) > timeout:
                self.backend.cancel(handle)
                raise JobTimeoutError(
                    f"The dispatched job exceeded monitor.timeout ({timeout}s) and was cancelled.",
                    "Raise 'monitor.timeout', or remove it to wait "
                    "indefinitely. Any output produced before the timeout is "
                    "still retrieved.",
                    expected=f"completion within {timeout}s",
                    found=f"still {status.state.value} after {int(time.monotonic() - started)}s",
                )

            if interval:
                time.sleep(interval)

    # ------------------------------------------------------------------
    # Retrieval and reporting
    # ------------------------------------------------------------------

    def _retrieve(self, plan: StagingPlan, workspace: Workspace, status: JobStatus) -> bool:
        if not plan.download_enabled:
            return False
        if status.state is not JobState.COMPLETED and not plan.download_on_failure:
            self._note("job did not complete; results left in place (download.on_failure: false)")
            return False
        if status.state is not JobState.COMPLETED:
            self._note("job did not complete; retrieving whatever output exists")
        self.backend.download(plan, workspace)
        return True

    def _raise_for_status(self, status: JobStatus, handle: JobHandle) -> None:
        if status.state is JobState.COMPLETED:
            return
        #
        # Only reachable for a run that crossed a process boundary.
        # An attached local failure never gets here: its exception
        # propagated out of `submit` several frames ago, as itself.
        #
        raise JobFailedError(
            f"The dispatched run finished as {status.state.value}.",
            "The workspace was kept; its job log holds the run's own output. "
            "Any results produced before the failure have already been "
            "retrieved.",
            expected="a completed run",
            found=(
                f"{status.state.value}"
                + (f", exit code {status.exit_code}" if status.exit_code is not None else "")
                + (f" ({status.detail})" if status.detail else "")
                + f" -- {handle.workspace.host}:{handle.workspace.log_path}"
            ),
        )

    def _note(self, message: str) -> None:
        self._emit(f"dock2md: {message}")
