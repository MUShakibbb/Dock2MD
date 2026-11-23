"""
ssh_backend.py

DD-143: run on another Linux machine over SSH.

Reached through `subprocess` and the system `ssh`/`rsync`, not a
Python SSH library. That is this project's established pattern for
every external tool it drives -- `gmx`, `smina`, `plip`, `acpype`,
`cgenff_charmm2gmx.py` all go through `resolve_binary` + `subprocess`
-- and here it also buys `~/.ssh/config`, `ProxyJump`, agent
forwarding, Kerberos/GSSAPI and `ControlMaster` multiplexing for free,
adds no dependency to a package that pins its dependencies hard, and
keeps every action reproducible by hand. For a tool whose entire
premise is reproducibility, "you can paste this command yourself" is
worth more than typed exception classes. A `paramiko`/SFTP conformer
can still be added behind `FileTransfer` without touching this file.

Three details that are not stylistic
------------------------------------
`BatchMode=yes` on every invocation. Without it, a host-key prompt or
a password prompt turns a detached 24-hour run into a process blocked
forever on stdin that nobody is watching. A clear immediate failure is
strictly better, and a test asserts the option is always present.

`ControlMaster` multiplexing. A dispatch opens several connections
(preflight, mkdir, upload, submit, then one per poll for hours). On a
cluster that rate-limits authentications -- most of them -- unmultiplexed
polling will get the user's IP banned. One shared connection avoids
that entirely.

A per-dispatch subdirectory under `remote_workdir`, always. Two runs
sharing a working directory would interleave outputs and each other's
checkpoints, and the failure is silent and scientifically
catastrophic. The directory name carries a timestamp plus a short
digest of the project path, so a rerun is identifiable rather than
opaque.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import hashlib
import shlex
import shutil
import subprocess
import time
from pathlib import Path
from typing import ClassVar, Optional

from ..exceptions import (
    BackendUnavailableError,
    RemoteConnectionError,
    SubmissionError,
    WorkspaceError,
)
from .backend import JobHandle, JobState, JobStatus, RunCommand, Workspace
from .profile import ExecutionProfile
from .scheduler import JOB_LOG_FILE, JOB_SCRIPT_FILE, Scheduler, build_scheduler
from .staging import StagingPlan
from .transfer import build_transfer


def _remote_path(path: str) -> str:
    """
    A remote path as shell text, with a leading `~` left for the remote shell
    to expand (DD-483). `shlex.quote` alone would quote the tilde and so
    defeat the expansion; `"$HOME"` is expanded by every POSIX shell, and the
    rest of the path is still quoted. `~user/...` is not supported and is
    quoted as written.
    """
    if path == "~" or path.startswith("~/"):
        return '"$HOME"' + shlex.quote(path[1:])
    return shlex.quote(path)

#
# ssh exit code 255 is "ssh itself failed" (connection, auth, host
# key) as opposed to "the remote command failed with this status".
# It is the one code that must never be reported as a job failure.
#
SSH_FAILURE = 255


class SSHBackend:
    """Transport over SSH. Composes a `Scheduler`; it does not inherit one."""

    name: ClassVar[str] = "ssh"

    def __init__(self, profile: ExecutionProfile, *, detach: bool = False,
                 scheduler: Optional[Scheduler] = None,
                 runner=subprocess.run):
        if profile.connection is None:
            raise BackendUnavailableError(
                "The SSH backend needs a 'connection:' section.",
                "Add 'connection:' with a 'host:' key to the execution profile.",
                expected="a connection section", found="none",
            )
        self.profile = profile
        self.connection = profile.connection
        self.detach = detach
        self.scheduler: Scheduler = scheduler or build_scheduler(profile)
        #
        # Injected so every test in this module runs with no network,
        # no SSH daemon and no fixtures -- the argv a backend builds
        # is the thing worth testing, and it is fully observable this
        # way.
        #
        self._run = runner
        self._control_path: Optional[str] = None
        self._transfer = build_transfer(
            profile.transfer.method, self.connection.destination, self._ssh_argv(),
        )

    # ------------------------------------------------------------------
    # Connection plumbing
    # ------------------------------------------------------------------

    def _ssh_argv(self) -> list[str]:
        argv = ["ssh", "-o", "BatchMode=yes", "-o", "StrictHostKeyChecking=accept-new"]
        if self._control_path:
            argv += [
                "-o", "ControlMaster=auto",
                "-o", f"ControlPath={self._control_path}",
                "-o", "ControlPersist=300",
            ]
        if self.connection.port:
            argv += ["-p", str(self.connection.port)]
        if self.connection.identity_file:
            argv += ["-i", str(Path(self.connection.identity_file).expanduser())]
        argv += list(self.connection.ssh_options)
        return argv

    @staticmethod
    def _shell_payload(argv: list[str]) -> str:
        """
        A `Scheduler` returns argv wrapped for a local `subprocess`
        call (`bash -lc "..."`). Over SSH there is already a remote
        shell, so the wrapper is unwrapped rather than nested -- a
        nested one would need a second round of quoting and is where
        remote-execution quoting bugs come from. Unwrapping in one
        named place means the three call sites cannot disagree about
        how it is done.
        """
        if len(argv) >= 3 and argv[0] == "bash" and argv[1] in ("-lc", "-c"):
            return argv[2]
        return " ".join(shlex.quote(part) for part in argv)

    def _remote(self, command: str, *, cwd: Optional[str] = None):
        """Run one shell command on the remote host. Returns the CompletedProcess untouched."""
        payload = f"cd {shlex.quote(cwd)} && {command}" if cwd else command
        argv = self._ssh_argv() + [self.connection.destination, payload]
        completed = self._run(argv, capture_output=True, text=True)
        if completed.returncode == SSH_FAILURE:
            raise RemoteConnectionError(
                f"Could not reach {self.connection.destination} over SSH.",
                "Check the host, port and key in the profile's 'connection:' "
                "section, and that the key is loaded (ssh-add -l). Dock2MD "
                "always connects with BatchMode=yes, so an interactive "
                "password or host-key prompt fails immediately instead of "
                "hanging a long run forever.",
                expected="an SSH connection",
                found=completed.stderr.strip()[:400] or "ssh exited 255",
            )
        return completed

    # ------------------------------------------------------------------
    # Lifecycle
    # ------------------------------------------------------------------

    def preflight(self) -> None:
        if shutil.which("ssh") is None:
            raise BackendUnavailableError(
                "'ssh' was not found on PATH.",
                "Install an OpenSSH client. Dock2MD drives the system ssh "
                "rather than embedding an SSH library, so ~/.ssh/config, "
                "ProxyJump and agent forwarding all apply unchanged.",
                expected="ssh on PATH", found="not found",
            )
        if self.profile.transfer.method == "rsync" and shutil.which("rsync") is None:
            raise BackendUnavailableError(
                "'transfer.method: rsync' was selected but rsync is not on this machine's PATH.",
                "Install rsync, or set 'transfer.method: tar' -- the tar "
                "fallback needs only a shell and tar on both ends.",
                expected="rsync on PATH", found="not found",
            )

        self._control_path = f"/tmp/dock2md-ssh-{int(time.time())}-%r@%h:%p"
        self._transfer = build_transfer(
            self.profile.transfer.method, self.connection.destination, self._ssh_argv(),
        )

        probe = self._remote("echo dock2md-ok")
        if probe.returncode != 0 or "dock2md-ok" not in probe.stdout:
            raise RemoteConnectionError(
                f"Connected to {self.connection.destination}, but the remote shell did not respond as expected.",
                "A login banner or an interactive-only shell profile can "
                "cause this. Dock2MD runs commands in a non-interactive "
                "shell, which sources no login profile -- declare modules "
                "and conda under 'environment:' rather than relying on "
                "~/.bashrc.",
                expected="dock2md-ok on stdout",
                found=(probe.stdout or probe.stderr).strip()[:400],
            )

        if self.profile.transfer.method == "rsync":
            if self._remote("command -v rsync").returncode != 0:
                raise BackendUnavailableError(
                    f"The remote host {self.connection.host} has no rsync.",
                    "Set 'transfer.method: tar'. It streams over this same "
                    "SSH connection and needs only tar, which the host "
                    "already has.",
                    expected="rsync on the remote PATH", found="not found",
                )

        if self.scheduler.name != "none":
            submit_binary = self.scheduler.submit_argv("x")[0]
            if self._remote(f"command -v {shlex.quote(submit_binary)}").returncode != 0:
                raise BackendUnavailableError(
                    f"The remote host has no {submit_binary!r}, which "
                    f"'scheduler: {self.scheduler.name}' requires.",
                    "Check that you are on a submission host (a login node "
                    "rather than a compute node), or set 'scheduler: none' "
                    "to run directly.",
                    expected=f"{submit_binary} on the remote PATH", found="not found",
                )

    def prepare(self, plan: StagingPlan) -> Workspace:
        root = self._workspace_path(plan)
        # DD-483: `shlex.quote("~/x")` is `'~/x'`, which the remote shell does
        # not tilde-expand, so `remote_workdir: ~/dock2md/runs` (the shipped
        # template's value and the code's own default) created a directory
        # literally named "~" under the home directory.
        target = _remote_path(root)
        created = self._remote(f"mkdir -p {target} && cd {target} && pwd")
        if created.returncode != 0:
            raise WorkspaceError(
                f"Could not create the remote workspace under {self.profile.remote_workdir!r}.",
                "Check that the directory is writable and the filesystem is "
                "not full or read-only. On many clusters the home directory "
                "has a quota that a trajectory will exceed -- a scratch "
                "filesystem is usually the right 'remote_workdir'.",
                expected=f"a writable directory at {root}",
                found=created.stderr.strip()[:400],
            )
        # `pwd` resolves "~" server-side; the client must never guess
        # a remote home directory, and rsync/tar need the real path.
        resolved = created.stdout.strip().splitlines()[-1] if created.stdout.strip() else root
        return Workspace(
            root=resolved,
            log_path=f"{resolved}/{JOB_LOG_FILE}",
            created=True,
            host=self.connection.host,
        )

    def _workspace_path(self, plan: StagingPlan) -> str:
        digest = hashlib.sha256(str(plan.root).encode("utf-8")).hexdigest()[:8]
        stamp = time.strftime("%Y%m%dT%H%M%S")
        base = (self.profile.remote_workdir or "~/dock2md").rstrip("/")
        return f"{base}/{plan.root.name}-{stamp}-{digest}"

    def upload(self, plan: StagingPlan, workspace: Workspace) -> None:
        self._transfer.push(plan.root, workspace.root, plan.upload)

    def download(self, plan: StagingPlan, workspace: Workspace) -> None:
        self._transfer.pull(workspace.root, plan.root, plan.download)

    def submit(self, command: RunCommand, workspace: Workspace) -> JobHandle:
        script = self.scheduler.render_script(command, self.profile.resources, self.profile.environment)
        written = self._remote(
            f"cat > {shlex.quote(JOB_SCRIPT_FILE)} <<'DOCK2MD_EOF'\n{script}DOCK2MD_EOF\n"
            f"chmod +x {shlex.quote(JOB_SCRIPT_FILE)}",
            cwd=workspace.root,
        )
        if written.returncode != 0:
            raise SubmissionError(
                "The job script could not be written to the remote workspace.",
                f"The workspace {workspace.root} was created and populated; "
                "it is left in place for inspection.",
                expected="a writable workspace",
                found=written.stderr.strip()[:400],
            )

        launched = self._remote(
            self._shell_payload(self.scheduler.submit_argv(JOB_SCRIPT_FILE)),
            cwd=workspace.root,
        )
        if launched.returncode != 0:
            raise SubmissionError(
                f"{self.scheduler.name!r} refused the job.",
                "The scheduler's own message is below -- a rejected "
                "partition, account or walltime is the usual cause. The "
                "populated workspace is kept so the request can be retried "
                "without re-uploading.",
                expected="a successful submission",
                found=(launched.stderr or launched.stdout).strip()[:400],
            )
        try:
            job_id = self.scheduler.parse_job_id(launched.stdout)
        except ValueError as exc:
            raise SubmissionError(
                "The job was submitted but no job id could be read from the response.",
                "Without a job id the run cannot be monitored, retrieved or "
                "cancelled by Dock2MD. It may still be running on the remote "
                "host -- check by hand before resubmitting.",
                expected="a job id on stdout", found=str(exc),
            ) from exc

        return JobHandle(backend=self.name, scheduler=self.scheduler.name,
                         job_id=job_id, workspace=workspace)

    def poll(self, handle: JobHandle) -> JobStatus:
        payload = self._shell_payload(self.scheduler.poll_argv(handle.job_id))
        try:
            completed = self._remote(payload, cwd=handle.workspace.root)
        except RemoteConnectionError as exc:
            #
            # A dropped connection during monitoring says nothing at
            # all about the job, which is running detached on the far
            # side. UNKNOWN, and the engine's tolerance window decides
            # when a persistent outage becomes a failure -- killing a
            # 20-hour simulation because of one flaky poll would be
            # unforgivable.
            #
            return JobStatus(JobState.UNKNOWN, None, f"poll failed: {exc.message}")
        return self.scheduler.parse_state(completed.stdout, completed.stderr, completed.returncode)

    def tail_log(self, handle: JobHandle, offset: int) -> tuple[str, int]:
        completed = self._remote(
            f"tail -c +{offset + 1} {shlex.quote(handle.workspace.log_path)} 2>/dev/null || true"
        )
        text = completed.stdout or ""
        return text, offset + len(text.encode("utf-8"))

    def cancel(self, handle: JobHandle) -> None:
        payload = self._shell_payload(self.scheduler.cancel_argv(handle.job_id))
        try:
            self._remote(payload, cwd=handle.workspace.root)
        except RemoteConnectionError:
            # Best effort by contract: a cancel that cannot reach the
            # host has not failed to cancel, it has failed to ask.
            pass

    def cleanup(self, workspace: Workspace) -> None:
        if self.profile.cleanup != "remove" or not workspace.created:
            return
        self._remote(f"rm -rf {shlex.quote(workspace.root)}")
