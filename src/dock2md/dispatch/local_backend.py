"""
local_backend.py

DD-143: the backend every `dock2md run` uses unless told otherwise --
and the one that carries this checkpoint's entire backward-
compatibility guarantee.

Two modes, one class
--------------------
ATTACHED (the default, and what a bare `dock2md run` gets): `submit`
CALLS the run entry point directly, in this interpreter. There is no
subprocess, no serialization, no argv round trip. Tracebacks,
`KeyboardInterrupt`, exit codes, the progress writer and `--quiet` all
behave exactly as they did before this layer existed, because the call
is literally the same one `cli.py` made before -- behaviour is
preserved by construction, not by testing for it afterwards.

The direct consequence, and it is the important one: a `RunEngine`
failure propagates as ITSELF. `DockingRunnerError` stays
`DockingRunnerError`. It is never wrapped in `JobFailedError`, because
nothing was lost -- there was no process boundary for it to be lost
across.

DETACHED (`--detach`): the run becomes a real background process via
`DirectScheduler`, and the exit-code file is the only thing that can
be known about it afterwards. This mode is genuinely different, and
users opt into it.

`upload` and `download` are identity operations here, not skipped
phases: the workspace IS the project directory, so "copy the project
directory into the workspace" is a copy from a directory to itself,
and doing nothing is the correct implementation of it rather than a
special case carved out of the lifecycle.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import shutil
import subprocess
from pathlib import Path
from typing import ClassVar, Optional

from ..exceptions import SubmissionError, WorkspaceError
from .backend import JobHandle, JobState, JobStatus, RunCommand, Workspace
from .profile import ExecutionProfile
from .scheduler import JOB_LOG_FILE, JOB_SCRIPT_FILE, Scheduler, build_scheduler
from .staging import StagingPlan


class LocalBackend:
    """Run on this machine. Attached (in-process) by default; detached on request."""

    name: ClassVar[str] = "local"

    def __init__(self, profile: ExecutionProfile, *, detach: bool = False,
                 scheduler: Optional[Scheduler] = None):
        self.profile = profile
        self.detach = detach or profile.scheduler != "none"
        #
        # DD-143 phase 5: this line used to read `or DirectScheduler()`,
        # which meant `backend: local, scheduler: slurm` -- submitting
        # from a login node you are already sitting on, the case used
        # to justify separating transport from job control in the first
        # place -- silently ignored the scheduler and ran the job
        # directly on that node. Found by implementing Slurm, not by
        # review.
        #
        self.scheduler: Scheduler = scheduler or build_scheduler(profile)
        self._status: Optional[JobStatus] = None

    @property
    def attached(self) -> bool:
        """
        True when the run happens in THIS process. The single predicate
        the whole backward-compatibility story turns on.
        """
        return not self.detach

    def preflight(self) -> None:
        from ..exceptions import BackendUnavailableError

        if self.detach and shutil.which("bash") is None:
            raise BackendUnavailableError(
                "A detached local run needs 'bash' on PATH.",
                "Drop --detach to run in this process instead, which needs "
                "no external shell.",
                expected="bash on PATH", found="not found",
            )
        #
        # DD-143 phase 5: a scheduler is only usable from a host that
        # can submit to it. `backend: local, scheduler: slurm` on a
        # machine with no `sbatch` is a profile mistake worth catching
        # before a workspace exists -- the same check `SSHBackend`
        # already made remotely, asked here of this machine.
        #
        if self.scheduler.name != "none":
            submit_binary = self.scheduler.submit_argv("x")[0]
            if shutil.which(submit_binary) is None:
                raise BackendUnavailableError(
                    f"'scheduler: {self.scheduler.name}' needs {submit_binary!r}, "
                    "which is not on this machine's PATH.",
                    "Run this from a submission host (a cluster login node "
                    "rather than your laptop), use 'backend: ssh' to reach "
                    "one, or set 'scheduler: none'.",
                    expected=f"{submit_binary} on PATH", found="not found",
                )

    def prepare(self, plan: StagingPlan) -> Workspace:
        root = Path(plan.root)
        if not root.is_dir():
            raise WorkspaceError(
                "The project directory does not exist.",
                "Check the path to the workflow config file -- its own "
                "directory is the working directory a run executes in.",
                expected="an existing directory", found=str(root),
            )
        return Workspace(
            root=str(root),
            log_path=str(root / JOB_LOG_FILE),
            #
            # Never `created=True`: this directory is the user's own
            # project, which is what makes `cleanup: remove` safe to
            # implement literally -- it removes only what a dispatch
            # itself created, and locally that is nothing.
            #
            created=False,
        )

    def upload(self, plan: StagingPlan, workspace: Workspace) -> None:
        """Identity: the workspace and the project directory are the same directory."""

    def download(self, plan: StagingPlan, workspace: Workspace) -> None:
        """Identity: outputs were written straight into the project directory."""

    def submit(self, command: RunCommand, workspace: Workspace) -> JobHandle:
        if self.attached:
            return self._submit_in_process(command, workspace)
        return self._submit_detached(command, workspace)

    def _submit_in_process(self, command: RunCommand, workspace: Workspace) -> JobHandle:
        if command.in_process is None:
            raise SubmissionError(
                "An attached local dispatch needs an in-process form of the "
                "command, and none was supplied.",
                "This is an internal wiring error rather than a "
                "configuration problem: re-invoking Dock2MD as a subprocess "
                "instead would silently change exit codes, tracebacks and "
                "signal handling, so it is refused rather than substituted.",
                expected="RunCommand.in_process", found="None",
            )
        #
        # Deliberately unguarded. An exception here is the SCIENCE
        # failing, and it must reach the CLI's existing handler as
        # itself -- catching it to build a JobStatus would replace a
        # precise, actionable Dock2MDError with an exit code, which is
        # the exact regression this whole design exists to avoid.
        #
        command.in_process()
        self._status = JobStatus(JobState.COMPLETED, 0, "completed in-process")
        return JobHandle(backend=self.name, scheduler="in-process",
                         job_id="in-process", workspace=workspace)

    def _submit_detached(self, command: RunCommand, workspace: Workspace) -> JobHandle:
        root = Path(workspace.root)
        script_path = root / JOB_SCRIPT_FILE
        script_path.write_text(
            self.scheduler.render_script(command, self.profile.resources, self.profile.environment),
            encoding="utf-8",
        )
        script_path.chmod(0o755)

        completed = subprocess.run(
            self.scheduler.submit_argv(JOB_SCRIPT_FILE),
            cwd=root, capture_output=True, text=True,
        )
        if completed.returncode != 0:
            raise SubmissionError(
                "The detached local run could not be started.",
                "The job script was written and left in place for "
                f"inspection: {script_path}",
                expected="a launcher exit code of 0",
                found=f"exit {completed.returncode}: {completed.stderr.strip()[:400]}",
            )
        try:
            job_id = self.scheduler.parse_job_id(completed.stdout)
        except ValueError as exc:
            raise SubmissionError(
                "The detached local run started but reported no usable job id.",
                "Without a job id the run cannot be monitored or cancelled. "
                f"The job script is at {script_path}.",
                expected="a job id on stdout", found=str(exc),
            ) from exc

        return JobHandle(backend=self.name, scheduler=self.scheduler.name,
                         job_id=job_id, workspace=workspace)

    def poll(self, handle: JobHandle) -> JobStatus:
        if self._status is not None:
            #
            # Attached runs are already over by the time `submit`
            # returns, so polling is degenerate here. Named rather
            # than disguised: it is the ordinary shape of a
            # synchronous executor, and pretending otherwise would
            # mean inventing a PENDING state that never existed.
            #
            return self._status
        completed = subprocess.run(
            self.scheduler.poll_argv(handle.job_id),
            cwd=handle.workspace.root, capture_output=True, text=True,
        )
        return self.scheduler.parse_state(completed.stdout, completed.stderr, completed.returncode)

    def tail_log(self, handle: JobHandle, offset: int) -> tuple[str, int]:
        if self.attached:
            # Output already went to the user's terminal as it happened.
            return "", offset
        log = Path(handle.workspace.log_path)
        if not log.is_file():
            return "", offset
        with log.open("rb") as fh:
            fh.seek(offset)
            chunk = fh.read()
        return chunk.decode("utf-8", errors="replace"), offset + len(chunk)

    def cancel(self, handle: JobHandle) -> None:
        if self.attached:
            return
        subprocess.run(self.scheduler.cancel_argv(handle.job_id),
                       cwd=handle.workspace.root, capture_output=True, text=True)

    def cleanup(self, workspace: Workspace) -> None:
        """
        Nothing to remove. `cleanup: remove` deletes only a workspace
        this dispatch created, and locally the workspace is the user's
        own project directory -- which is exactly why that rule is
        stated as "created by this dispatch" and not "the workspace".
        """
