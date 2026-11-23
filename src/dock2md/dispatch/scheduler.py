"""
scheduler.py

DD-143: job control, as an axis SEPARATE from transport.

A `Scheduler` answers "how is this command queued and watched once we
can reach the machine", and nothing else. Every method below either
renders a string or parses one -- no scheduler performs I/O, opens a
connection, or knows whether it is being used locally or over SSH.
That is what makes `backend x scheduler` a genuine product rather
than a combinatorial explosion of classes: `SlurmScheduler` works
unchanged whether the `sbatch` runs on this machine or at the end of
an SSH pipe, and a future `PBSScheduler` is six string methods with no
transport code in it at all.

The refusal this design encodes: Slurm is NOT a sibling of SSH. A
`SlurmBackend` next to an `SSHBackend` would have to reimplement
connection handling, and `PBSBackend` would have to reimplement it a
third time -- while still being unable to express `backend: local,
scheduler: slurm`, which is what you have when you are already sitting
on a login node.

`DirectScheduler` is the no-scheduler conformer, and it is a real
implementation rather than a null object: launching a detached process
that survives the SSH connection closing, and reliably learning its
exit code afterwards, is genuine work.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import shlex
from typing import TYPE_CHECKING, ClassVar, Protocol, Sequence, runtime_checkable

from .backend import JobState, JobStatus, RunCommand
from .profile import Environment, Resources

if TYPE_CHECKING:
    from .profile import ExecutionProfile

#
# Written by the job script after the payload command exits. Its
# existence is the ONLY reliable "this job is over" signal for a
# detached process: a PID vanishes identically whether the run
# finished, crashed, or was killed, and PIDs are reused. The file
# turns three indistinguishable situations into one recorded number.
#
EXIT_CODE_FILE = "dock2md_job.rc"
JOB_SCRIPT_FILE = "dock2md_job.sh"
JOB_LOG_FILE = "dock2md_job.out"


def _render_body(
    command: RunCommand,
    environment: Environment,
    directives: Sequence[str] = (),
) -> str:
    """
    The part of every job script that is identical across schedulers:
    make the tools findable, enter the workspace, run the command,
    record the exit code.

    `directives` are scheduler comment lines (`#SBATCH ...`, `#PBS
    ...`). They must sit between the shebang and the first executable
    line, because every batch scheduler stops scanning for them at the
    first command -- a directive placed one line too late is not an
    error, it is silently ignored, which is the worst of the two
    outcomes. This helper owns that placement so no scheduler has to
    remember it. (DD-143 phase 5: added when Slurm arrived, and
    deliberately a parameter of the shared helper rather than a
    reimplementation of the body inside `SlurmScheduler` -- the two
    scripts differ by a header, not by their structure.)

    `set -o pipefail` but deliberately NOT `set -e`: the script must
    survive the payload failing, because recording a failure's exit
    code is precisely its job. `trap`-free for the same reason -- the
    single `rc=$?` line after the command is easier to verify by
    reading than a trap handler, and this file is going to be read by
    users debugging cluster problems.
    """
    lines = ["#!/bin/bash"]
    if directives:
        lines.extend(directives)
        lines.append("")
    lines += [
        "set -u -o pipefail",
        "",
        "# --- environment (a non-interactive shell sources no profile) ---",
    ]
    lines.extend(environment.as_shell_lines() or ["# (none declared)"])
    lines += [
        "",
        "# --- workspace ---",
        f"cd {shlex.quote(command.workdir_relative)} || exit 127",
        "",
        "# --- payload ---",
        'echo "dock2md: starting on $(hostname) at $(date -Is)"',
        command.describe(),
        "rc=$?",
        'echo "dock2md: finished at $(date -Is) with exit code $rc"',
        f"echo $rc > {shlex.quote(EXIT_CODE_FILE)}",
        "exit $rc",
    ]
    return "\n".join(lines) + "\n"


@runtime_checkable
class Scheduler(Protocol):
    """Six string-producing methods. Implementing them is the entire cost of a new scheduler."""

    name: ClassVar[str]

    def render_script(self, command: RunCommand, resources: Resources, environment: Environment) -> str: ...
    def submit_argv(self, script_path: str) -> list[str]: ...
    def parse_job_id(self, stdout: str) -> str: ...
    def poll_argv(self, job_id: str) -> list[str]: ...
    def parse_state(self, stdout: str, stderr: str, returncode: int) -> JobStatus: ...
    def cancel_argv(self, job_id: str) -> list[str]: ...


class DirectScheduler:
    """
    No scheduler: run the job script detached, in the background, and
    watch the PID.

    `setsid` + `nohup` + full redirection is not superstition. Without
    `setsid` the job shares the SSH session's process group and dies
    with `SIGHUP` when the connection drops -- which, for a run long
    enough to be worth dispatching, it will. Without redirecting all
    three streams to a file, `ssh` refuses to return until they close,
    so "detached" would block anyway.
    """

    name: ClassVar[str] = "none"

    def render_script(self, command: RunCommand, resources: Resources, environment: Environment) -> str:
        # `resources` is unused, and that is enforced upstream rather
        # than ignored here: `profile.py` refuses a document that
        # declares `resources:` without a scheduler, so this parameter
        # is always empty by the time it arrives.
        return _render_body(command, environment)

    def submit_argv(self, script_path: str) -> list[str]:
        quoted = shlex.quote(script_path)
        return [
            "bash", "-lc",
            f"setsid nohup bash {quoted} > {shlex.quote(JOB_LOG_FILE)} 2>&1 < /dev/null & echo $!",
        ]

    def parse_job_id(self, stdout: str) -> str:
        for line in reversed(stdout.strip().splitlines()):
            token = line.strip()
            if token.isdigit():
                return token
        raise ValueError(f"no PID in launcher output: {stdout!r}")

    def poll_argv(self, job_id: str) -> list[str]:
        #
        # One round trip answers both questions, in the order that
        # makes the answer unambiguous: read the recorded exit code
        # if it exists (authoritative, survives PID reuse), otherwise
        # ask whether the PID is still alive.
        #
        rc = shlex.quote(EXIT_CODE_FILE)
        return [
            "bash", "-lc",
            f'if [ -f {rc} ]; then echo "EXITED $(cat {rc})"; '
            f'elif kill -0 {shlex.quote(job_id)} 2>/dev/null; then echo RUNNING; '
            f'else echo VANISHED; fi',
        ]

    def parse_state(self, stdout: str, stderr: str, returncode: int) -> JobStatus:
        text = stdout.strip()
        if text.startswith("EXITED"):
            parts = text.split()
            code = int(parts[1]) if len(parts) > 1 and parts[1].lstrip("-").isdigit() else None
            if code == 0:
                return JobStatus(JobState.COMPLETED, 0, "exited cleanly")
            return JobStatus(JobState.FAILED, code, f"exited with code {code}")
        if text == "RUNNING":
            return JobStatus(JobState.RUNNING, None, "process alive")
        if text == "VANISHED":
            #
            # The PID is gone and no exit code was recorded. Truthfully
            # UNKNOWN, not FAILED: an external kill (`scancel`, OOM
            # killer, a rebooted node) and a job script that never got
            # far enough to write its own trailer look identical from
            # here, and the monitoring loop -- not this parser -- owns
            # the decision about how long to tolerate that.
            #
            return JobStatus(JobState.UNKNOWN, None, "process gone, no exit code recorded")
        return JobStatus(JobState.UNKNOWN, None, (stderr or stdout).strip()[:200])

    def cancel_argv(self, job_id: str) -> list[str]:
        return ["bash", "-lc", f"kill -TERM -{shlex.quote(job_id)} 2>/dev/null || kill -TERM {shlex.quote(job_id)}"]


def build_scheduler(profile: "ExecutionProfile") -> Scheduler:
    """
    The single owner of "which scheduler does this profile mean".

    Added in DD-143 phase 5 to fix a real defect the Slurm work
    surfaced immediately: `SSHBackend` had its own private
    `_build_scheduler`, and `LocalBackend` had none at all -- it
    hardcoded `DirectScheduler()`. So `backend: local, scheduler:
    slurm`, the very case used to justify separating transport from
    job control, would have silently ignored the scheduler and run the
    job directly on the login node.

    The bug was in a backend, not in the factoring -- but it is
    exactly the kind of duplication that makes a factoring look wrong
    later, so the derivation now has one owner and both backends call
    it. Imported lazily so resolving a scheduler-free profile never
    pays to import a scheduler it will not use.
    """
    if profile.scheduler == "slurm":
        from .slurm import SlurmScheduler

        return SlurmScheduler()
    return DirectScheduler()
