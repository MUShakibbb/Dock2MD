"""
slurm.py

DD-143 phase 5: Slurm, as a thin layer.

This module is the falsification test of DD-143's central claim -- that
job control and transport are separate axes, and that adding a
scheduler therefore costs one class and no changes anywhere else. It
implements the six `Scheduler` methods and nothing more. It opens no
connection, performs no I/O, imports no backend, and does not know
whether its `sbatch` will run on this machine or at the end of an SSH
pipe. `DispatchEngine`, the `ExecutionBackend` protocol, the
`Scheduler` protocol, `LocalBackend` and `SSHBackend` are all unchanged
by its arrival.

The one genuinely hard part: knowing when a job ended, and why
-------------------------------------------------------------
Slurm makes this harder than it looks, and getting it wrong is
expensive in both directions -- a false "failed" aborts a healthy
twenty-hour run, and a false "running" waits forever.

`squeue` is authoritative while a job is queued or running, and then
the job LEAVES `squeue` entirely, usually within a minute. `sacct` has
the final state, but only where Slurm's accounting database is
configured -- and even there, an entry can lag the job's exit by
seconds. Neither alone is sufficient.

So the poll is three-tiered, ordered by how much each source can be
trusted, in one round trip:

1. **`squeue`** -- if the job is still there, its state is the truth.
2. **The exit-code file** the job script already writes (`_render_body`
   is shared with `DirectScheduler`). If it exists, the payload ran to
   completion and recorded its own status. This works on clusters with
   no accounting database at all, and it is immune to `sacct` lag.
3. **`sacct`** -- reached only when the job left the queue WITHOUT
   writing an exit code, which is precisely the interesting case: it
   was killed. `TIMEOUT`, `OUT_OF_MEMORY`, `NODE_FAIL` and `CANCELLED`
   are distinguishable only here, and they are the four a user most
   needs named correctly.

If all three are silent the answer is `UNKNOWN`, never `FAILED` --
`DispatchEngine` owns the tolerance window for that, and this parser
does not get to decide that a lagging accounting database means a dead
job.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import re
import shlex
from typing import ClassVar

from .backend import JobState, JobStatus, RunCommand
from .profile import Environment, Resources
from .scheduler import EXIT_CODE_FILE, JOB_LOG_FILE, _render_body

JOB_NAME = "dock2md"

#
# Slurm reports roughly twenty states; a dispatch caller can act on
# four. Mapped explicitly rather than by prefix matching, so a state
# this table has never seen becomes UNKNOWN (and is tolerated) instead
# of being silently miscategorised as a failure.
#
# The failure states are listed individually on purpose. TIMEOUT and
# OUT_OF_MEMORY are the two a user most needs to see named, because
# they are the two whose fix is a profile change (`walltime`, `memory`)
# rather than a science change.
#
_STATES = {
    "PENDING": JobState.PENDING,
    "CONFIGURING": JobState.PENDING,
    "REQUEUED": JobState.PENDING,
    "RESIZING": JobState.PENDING,
    "SUSPENDED": JobState.PENDING,
    "RUNNING": JobState.RUNNING,
    "COMPLETING": JobState.RUNNING,
    "COMPLETED": JobState.COMPLETED,
    "FAILED": JobState.FAILED,
    "TIMEOUT": JobState.FAILED,
    "OUT_OF_MEMORY": JobState.FAILED,
    "NODE_FAIL": JobState.FAILED,
    "BOOT_FAIL": JobState.FAILED,
    "DEADLINE": JobState.FAILED,
    "PREEMPTED": JobState.FAILED,
    "CANCELLED": JobState.CANCELLED,
    "REVOKED": JobState.CANCELLED,
}

_SUBMITTED_RE = re.compile(r"Submitted batch job (\d+)")


class SlurmScheduler:
    """Slurm job control. Six methods, all of them string in / string out."""

    name: ClassVar[str] = "slurm"

    # ------------------------------------------------------------------
    # Submission
    # ------------------------------------------------------------------

    def directives(self, resources: Resources) -> list[str]:
        """
        `#SBATCH` lines, one per declared resource. Nothing is emitted
        for an undeclared field -- a default Dock2MD invented here
        would be a resource request the user never made, and on a
        shared cluster that is someone else's job not starting.
        """
        lines = [
            f"#SBATCH --job-name={JOB_NAME}",
            #
            # Both streams to the same file the backend already tails.
            # Without this Slurm writes `slurm-<jobid>.out`, whose name
            # the client cannot know until after submission -- so log
            # streaming would either not work or need a second round
            # trip to discover the filename.
            #
            f"#SBATCH --output={JOB_LOG_FILE}",
            "#SBATCH --error=" + JOB_LOG_FILE,
        ]
        #
        # Dock2MD runs ONE process that may use many cores; it is not
        # an MPI job. `--ntasks=1` with `--cpus-per-task=N` is the
        # request that means that. Asking for `--ntasks=N` instead
        # would start N independent copies of the same run, each
        # overwriting the others' output.
        #
        if resources.cpus is not None:
            lines.append("#SBATCH --ntasks=1")
            lines.append(f"#SBATCH --cpus-per-task={resources.cpus}")
        if resources.memory:
            lines.append(f"#SBATCH --mem={resources.memory}")
        if resources.gpus is not None:
            lines.append(f"#SBATCH --gres=gpu:{resources.gpus}")
        if resources.walltime:
            lines.append(f"#SBATCH --time={resources.walltime}")
        if resources.partition:
            lines.append(f"#SBATCH --partition={resources.partition}")
        if resources.account:
            lines.append(f"#SBATCH --account={resources.account}")
        #
        # Escape hatch for the site-specific directives no schema can
        # anticipate (`--qos`, `--constraint`, `--exclusive`,
        # `--mail-user`). Passed through verbatim, with `#SBATCH `
        # prefixed only when the user did not write it themselves --
        # both spellings appear in real cluster documentation.
        #
        for extra in resources.extra_directives:
            text = extra.strip()
            lines.append(text if text.startswith("#SBATCH") else f"#SBATCH {text}")
        return lines

    def render_script(self, command: RunCommand, resources: Resources, environment: Environment) -> str:
        return _render_body(command, environment, directives=self.directives(resources))

    def submit_argv(self, script_path: str) -> list[str]:
        #
        # `--parsable` makes sbatch print the bare job id (optionally
        # `id;cluster`) instead of the English sentence. `parse_job_id`
        # still accepts the sentence, because a site wrapper script
        # named `sbatch` may not support the flag.
        #
        return ["sbatch", "--parsable", script_path]

    def parse_job_id(self, stdout: str) -> str:
        text = stdout.strip()
        match = _SUBMITTED_RE.search(text)
        if match:
            return match.group(1)
        for line in reversed(text.splitlines()):
            # `--parsable` on a federated cluster prints "12345;cluster".
            token = line.strip().split(";")[0]
            if token.isdigit():
                return token
        raise ValueError(f"no Slurm job id in sbatch output: {stdout!r}")

    # ------------------------------------------------------------------
    # Monitoring
    # ------------------------------------------------------------------

    def poll_argv(self, job_id: str) -> list[str]:
        job = shlex.quote(job_id)
        rc = shlex.quote(EXIT_CODE_FILE)
        #
        # One round trip, three tiers, most-trustworthy first. See this
        # module's docstring for why none of the three is sufficient
        # alone. `2>/dev/null` on both scheduler calls because a
        # cluster without an accounting database makes `sacct` fail
        # noisily, and that is a supported configuration, not an error.
        #
        return [
            "bash", "-lc",
            f'q=$(squeue -h -j {job} -o "%T" 2>/dev/null | head -1); '
            f'if [ -n "$q" ]; then echo "QUEUE $q"; '
            f'elif [ -f {rc} ]; then echo "EXITED $(cat {rc})"; '
            f'else a=$(sacct -n -P -X -j {job} -o State,ExitCode 2>/dev/null | head -1); '
            f'if [ -n "$a" ]; then echo "ACCT $a"; else echo NOTFOUND; fi; fi',
        ]

    def parse_state(self, stdout: str, stderr: str, returncode: int) -> JobStatus:
        text = stdout.strip()

        if text.startswith("QUEUE "):
            raw = text[len("QUEUE "):].strip()
            return JobStatus(_STATES.get(raw, JobState.UNKNOWN), None, raw)

        if text.startswith("EXITED "):
            token = text[len("EXITED "):].strip()
            code = int(token) if token.lstrip("-").isdigit() else None
            if code == 0:
                return JobStatus(JobState.COMPLETED, 0, "payload exited cleanly")
            return JobStatus(JobState.FAILED, code, f"payload exited with code {code}")

        if text.startswith("ACCT "):
            #
            # `State|ExitCode`, e.g. `TIMEOUT|0:15` or
            # `CANCELLED by 1001|0:15`. The state can carry trailing
            # words and a trailing `+` on a truncated field, so only
            # the first token is looked up -- and the full string is
            # preserved as `detail`, because "CANCELLED by 1001" tells
            # a user something "CANCELLED" alone does not.
            #
            body = text[len("ACCT "):].strip()
            state_text, _, exit_text = body.partition("|")
            state_text = state_text.strip()
            head = state_text.split()[0].rstrip("+") if state_text else ""
            state = _STATES.get(head, JobState.UNKNOWN)
            code = None
            if exit_text:
                # Slurm's ExitCode is `code:signal`.
                first = exit_text.strip().split(":")[0]
                if first.lstrip("-").isdigit():
                    code = int(first)
            return JobStatus(state, code, state_text or body)

        if text == "NOTFOUND":
            #
            # Left the queue, wrote no exit code, and has no accounting
            # record. Almost always the seconds-long gap before `sacct`
            # catches up -- so UNKNOWN, and the engine's tolerance
            # window decides when a persistent silence becomes failure.
            # Calling this FAILED here would abort healthy runs on
            # every cluster with a slow accounting database.
            #
            return JobStatus(JobState.UNKNOWN, None, "not in squeue, no exit code, no accounting record yet")

        return JobStatus(JobState.UNKNOWN, None, (stderr or stdout).strip()[:200])

    def cancel_argv(self, job_id: str) -> list[str]:
        return ["scancel", shlex.quote(job_id)]
