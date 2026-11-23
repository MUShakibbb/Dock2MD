"""
transfer.py

DD-143: file movement, abstracted so the layer above it never learns
which tool moved the bytes.

Two real conformers ship in v1, which is what justifies the protocol
existing at all under this project's "abstract only after the pattern
repeats" rule (DD-080/DD-084A): `rsync` where it is available, and
`tar` streamed over the same SSH connection where it is not -- and it
genuinely is not, on a surprising number of clusters and inside most
minimal containers. A future SFTP or S3 conformer plugs in here and
changes no backend code.

Both conformers share one contract worth stating: a transfer moves the
CONTENTS of a directory, not the directory itself. `rsync` encodes
that as a trailing slash; `tar` encodes it as `-C dir .`. Getting this
wrong produces a nested `project/project/` on the far side, which is
the classic remote-execution bug and is therefore pinned by a test
rather than left to reviewer attention.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import shlex
import subprocess
from dataclasses import dataclass
from pathlib import Path
from typing import ClassVar, Protocol, Sequence, runtime_checkable

from ..exceptions import TransferError
from .staging import Selection

#
# rsync's own documented exit codes for the failures worth naming.
# 23/24 are the partial-transfer codes: some files did not make it,
# which for a results download is a very different situation from
# "the connection died" and must not be reported as the same thing.
#
_RSYNC_MESSAGES = {
    12: "protocol mismatch -- the remote host has no rsync, or a different major version",
    23: "partial transfer: some files could not be transferred (permissions, or vanished mid-copy)",
    24: "partial transfer: some source files vanished while being copied",
    30: "timed out waiting for data",
    255: "the SSH connection itself failed",
}


@dataclass(frozen=True)
class TransferStats:
    """What actually moved. Reported, never estimated -- the tool's own exit code and output."""

    method: str
    direction: str
    returncode: int
    detail: str = ""


@runtime_checkable
class FileTransfer(Protocol):
    """The seam a transfer implementation satisfies. Two methods; no state that outlives a call."""

    method: ClassVar[str]

    def push(self, local_root: Path, remote_root: str, selection: Selection) -> TransferStats: ...
    def pull(self, remote_root: str, local_root: Path, selection: Selection) -> TransferStats: ...


class _SSHAware:
    """
    Shared plumbing: both conformers reach the far side through the
    same `ssh` invocation the backend already built, so connection
    options (port, identity file, `BatchMode`) are declared once and
    cannot drift between "how we run commands" and "how we copy
    files" -- a drift that shows up as a transfer that hangs on a
    password prompt long after the command path stopped doing so.
    """

    def __init__(self, destination: str, ssh_argv: Sequence[str]):
        self.destination = destination
        self.ssh_argv = tuple(ssh_argv)

    @property
    def _ssh_command(self) -> str:
        return " ".join(shlex.quote(part) for part in self.ssh_argv)


class RsyncTransfer(_SSHAware):
    """Preferred: incremental, resumable (`--partial`), and reports partial failure distinctly."""

    method: ClassVar[str] = "rsync"

    def _run(self, argv: list[str], direction: str) -> TransferStats:
        completed = subprocess.run(argv, capture_output=True, text=True)
        if completed.returncode != 0:
            hint = _RSYNC_MESSAGES.get(completed.returncode, "")
            raise TransferError(
                f"rsync failed while {direction}ing files.",
                "Partial transfers can be retried safely -- rsync resumes "
                "rather than restarting. If the remote host has no rsync, "
                "set 'transfer.method: tar'.",
                expected="rsync exit code 0",
                found=(f"exit {completed.returncode}"
                       + (f" ({hint})" if hint else "")
                       + f": {completed.stderr.strip()[:400]}"),
            )
        return TransferStats(self.method, direction, 0, completed.stdout.strip()[-400:])

    def _base(self, selection: Selection) -> list[str]:
        argv = ["rsync", "-a", "--partial", "-e", self._ssh_command]
        for pattern in selection.include:
            argv += ["--include", pattern]
        for pattern in selection.exclude:
            argv += ["--exclude", pattern]
        return argv

    def push(self, local_root: Path, remote_root: str, selection: Selection) -> TransferStats:
        # Trailing "/" on the source: copy the directory's CONTENTS.
        argv = self._base(selection) + [f"{Path(local_root)}/", f"{self.destination}:{remote_root}/"]
        return self._run(argv, "upload")

    def pull(self, remote_root: str, local_root: Path, selection: Selection) -> TransferStats:
        argv = self._base(selection) + [f"{self.destination}:{remote_root}/", f"{Path(local_root)}/"]
        return self._run(argv, "download")


class TarTransfer(_SSHAware):
    """
    Portable fallback: `tar` piped through the existing SSH
    connection. Needs nothing on the remote host but `tar` and a
    shell, which is the reason it exists -- `rsync` is absent from
    plenty of compute nodes and from nearly every minimal container.

    Not incremental: every call moves everything the selection
    admits. That is a genuine downside relative to rsync and the
    reason rsync stays the default, not something to paper over.
    """

    method: ClassVar[str] = "tar"

    @staticmethod
    def _excludes(selection: Selection) -> str:
        return " ".join(f"--exclude={shlex.quote(p)}" for p in selection.exclude)

    def _run(self, argv: list[str], direction: str, *, shell_cmd: str) -> TransferStats:
        completed = subprocess.run(argv, capture_output=True, text=True)
        if completed.returncode != 0:
            raise TransferError(
                f"tar-over-ssh failed while {direction}ing files.",
                "Unlike rsync this transfer is not resumable -- a retry "
                "re-sends everything. If the remote host has rsync, "
                "'transfer.method: rsync' is both faster and restartable.",
                expected="exit code 0",
                found=(f"exit {completed.returncode}: {completed.stderr.strip()[:400]}\n"
                       f"command: {shell_cmd[:200]}"),
            )
        return TransferStats(self.method, direction, 0)

    def push(self, local_root: Path, remote_root: str, selection: Selection) -> TransferStats:
        remote = f"mkdir -p {shlex.quote(remote_root)} && tar -xzf - -C {shlex.quote(remote_root)}"
        cmd = (
            f"tar -czf - {self._excludes(selection)} -C {shlex.quote(str(local_root))} . "
            f"| {self._ssh_command} {shlex.quote(self.destination)} {shlex.quote(remote)}"
        )
        return self._run(["bash", "-c", cmd], "upload", shell_cmd=cmd)

    def pull(self, remote_root: str, local_root: Path, selection: Selection) -> TransferStats:
        remote = f"tar -czf - {self._excludes(selection)} -C {shlex.quote(remote_root)} ."
        cmd = (
            f"{self._ssh_command} {shlex.quote(self.destination)} {shlex.quote(remote)} "
            f"| tar -xzf - -C {shlex.quote(str(local_root))}"
        )
        return self._run(["bash", "-c", cmd], "download", shell_cmd=cmd)


def build_transfer(method: str, destination: str, ssh_argv: Sequence[str]) -> FileTransfer:
    """Factory. `method` has already passed the profile loader's closed vocabulary."""
    if method == "tar":
        return TarTransfer(destination, ssh_argv)
    return RsyncTransfer(destination, ssh_argv)
