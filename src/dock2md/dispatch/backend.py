"""
backend.py

DD-143: the `ExecutionBackend` seam and the small vocabulary of value
types the dispatch lifecycle is written in.

An `ExecutionBackend` is a TRANSPORT -- it answers "how does Dock2MD
reach the machine that will run this command, put files there, start
it, watch it, and bring results back". It does NOT answer "how is the
command queued": that is a `Scheduler` (see `scheduler.py`), a
separate axis a backend composes rather than inherits.

Backends never control ordering. `DispatchEngine` owns the fixed
seven-phase lifecycle and calls each verb below exactly once (except
`poll`/`tail_log`, which are the monitoring loop). A backend that
needs a phase to do nothing implements it as a real identity
operation, not as a skip -- `LocalBackend.upload` copies nothing
because its source and destination directory are genuinely the same
directory, which is a different statement from "local is special".

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

from dataclasses import dataclass, field
from enum import Enum
from typing import Callable, ClassVar, Optional, Protocol, runtime_checkable

from .staging import StagingPlan


class JobState(Enum):
    """
    The states every backend must map its native vocabulary onto.

    Deliberately small. A scheduler reports far more (Slurm alone has
    ~20), but a dispatch caller can only act on four distinctions:
    not started yet, running, finished well, finished badly. `UNKNOWN`
    is the honest answer for a real, transient gap -- notably the
    window after a Slurm job leaves `squeue` but before `sacct` has
    its accounting record -- and is never treated as failure by the
    monitoring loop.
    """

    PENDING = "pending"
    RUNNING = "running"
    COMPLETED = "completed"
    FAILED = "failed"
    CANCELLED = "cancelled"
    UNKNOWN = "unknown"

    @property
    def terminal(self) -> bool:
        return self in (JobState.COMPLETED, JobState.FAILED, JobState.CANCELLED)


@dataclass(frozen=True)
class JobStatus:
    """
    One observation of a job's state.

    `detail` carries the scheduler's or backend's OWN words verbatim
    (e.g. Slurm's `OUT_OF_MEMORY`, `TIMEOUT`, `CANCELLED by 1001`).
    Dock2MD never paraphrases it into an invented explanation: the
    native string is what a user will find in their cluster's
    documentation and support tickets.
    """

    state: JobState
    exit_code: Optional[int] = None
    detail: str = ""


@dataclass(frozen=True)
class Workspace:
    """
    The directory a dispatched run executes in, ON THE EXECUTION HOST.

    `root` is a plain `str`, not a `Path`, whenever the host is not
    this machine -- a remote POSIX path is not a local filesystem
    object and typing it as `Path` would invite `.exists()` calls that
    silently answer about the wrong machine. `LocalBackend` converts to
    `Path` at its own boundary, where doing so is meaningful.

    `created` records whether THIS dispatch created the directory,
    which is what makes `cleanup: remove` safe: a workspace Dock2MD
    did not create is never removed.
    """

    root: str
    log_path: str
    created: bool
    host: str = "localhost"


@dataclass(frozen=True)
class RunCommand:
    """
    One Dock2MD invocation, expressed in the two forms the two classes
    of backend genuinely need.

    `argv` is the process form: what a backend that crosses a process
    boundary (SSH, a detached local run, a scheduler) must send. It is
    a real, reproducible `dock2md ...` command line a user could paste
    into their own shell -- which is exactly the property DD-141/DD-142
    made achievable by giving the workflow file, and then a single
    override collector, the ability to express a complete run.

    `in_process` is the direct form: a zero-argument callable that
    performs the run in THIS interpreter. It exists so an attached
    local dispatch is a plain function call and not a subprocess --
    the invariant the whole backward-compatibility story rests on (see
    the package docstring). It is `None` when the caller has no
    in-process form to offer, in which case an attached local backend
    refuses rather than silently falling back to `argv` and changing
    the user's error/exit-code experience.

    A callable obviously cannot cross a process boundary, and `argv`
    obviously cannot preserve a live exception. That asymmetry is the
    real shape of the problem, not a leaky abstraction: each backend
    uses the representation its own transport can actually carry.
    """

    argv: tuple[str, ...]
    workdir_relative: str = "."
    in_process: Optional[Callable[[], None]] = field(default=None, compare=False, repr=False)

    def describe(self) -> str:
        """The `argv` form as a copy-pasteable shell string, for logs and `--execution-dry-run`."""
        import shlex

        return " ".join(shlex.quote(part) for part in self.argv)


@dataclass(frozen=True)
class JobHandle:
    """
    A reference to a started job, sufficient to poll, tail, and cancel
    it -- and deliberately sufficient to do so from a LATER process,
    so `--detach` today and a `--status` follow-up later need no new
    state mechanism.

    `job_id` is whatever the scheduler that started it calls a job: a
    PID for a direct launch, an `sbatch` job id under Slurm. Dock2MD
    never parses it beyond passing it back to the same scheduler.
    """

    backend: str
    scheduler: str
    job_id: str
    workspace: Workspace


@runtime_checkable
class ExecutionBackend(Protocol):
    """
    DD-143: the seam a transport must satisfy to run Dock2MD anywhere.

    Adding a backend means implementing these nine methods and
    registering the class -- no existing module changes, which is the
    concrete form of this checkpoint's extensibility claim. A backend
    that needs job control composes a `Scheduler`; it does not
    subclass one.
    """

    name: ClassVar[str]

    def preflight(self) -> None:
        """
        Fail early, before anything is created, copied, or submitted:
        is the host reachable, is the required tooling present, is the
        profile's scheduler actually available there? Raises
        `BackendUnavailableError`/`RemoteConnectionError`.
        """
        ...

    def prepare(self, plan: StagingPlan) -> Workspace:
        """Create (or adopt) the per-dispatch working directory. Raises `WorkspaceError`."""
        ...

    def upload(self, plan: StagingPlan, workspace: Workspace) -> None:
        """Place the staged project directory in the workspace. Raises `TransferError`."""
        ...

    def submit(self, command: RunCommand, workspace: Workspace) -> JobHandle:
        """Start the run. Raises `SubmissionError`."""
        ...

    def poll(self, handle: JobHandle) -> JobStatus:
        """One observation of the job's state. Never raises for a merely-unknown state."""
        ...

    def tail_log(self, handle: JobHandle, offset: int) -> tuple[str, int]:
        """
        Return `(new_text, new_offset)` from the job log starting at
        `offset` bytes. Incremental by design so progress reporting
        costs one small read per poll rather than re-fetching a log
        that, for a long MD run, grows without bound.
        """
        ...

    def download(self, plan: StagingPlan, workspace: Workspace) -> None:
        """Retrieve results per the plan's download selection. Raises `TransferError`."""
        ...

    def cancel(self, handle: JobHandle) -> None:
        """Stop a running job. Best-effort; never raises for an already-finished job."""
        ...

    def cleanup(self, workspace: Workspace) -> None:
        """Apply the profile's cleanup policy. Never removes a workspace this dispatch did not create."""
        ...
