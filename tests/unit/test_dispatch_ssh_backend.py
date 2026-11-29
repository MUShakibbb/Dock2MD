"""
Unit tests for the DD-143 SSH backend and transfer layer.

Every test here runs with no network, no SSH daemon and no fixtures:
`SSHBackend` takes its subprocess runner by injection, so the argv it
builds -- which is the thing worth testing -- is fully observable.

The properties pinned below are the ones whose absence produces
failures that are silent, expensive, or both: a batch run hanging
forever on a password prompt nobody is watching, a rate-limit ban from
unmultiplexed polling, two dispatches interleaving their outputs in one
directory, or a nested `project/project/` from a missing trailing
slash.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import pytest

from dock2md.dispatch.backend import JobHandle, JobState, RunCommand, Workspace
from dock2md.dispatch.profile import Connection, Environment, ExecutionProfile, Resources, TransferSpec
from dock2md.dispatch.scheduler import EXIT_CODE_FILE, DirectScheduler
from dock2md.dispatch.ssh_backend import SSHBackend
from dock2md.dispatch.staging import Selection, build_staging_plan
from dock2md.dispatch.transfer import RsyncTransfer, TarTransfer
from dock2md.exceptions import RemoteConnectionError, SubmissionError


@dataclass
class _Result:
    returncode: int = 0
    stdout: str = ""
    stderr: str = ""


class _Recorder:
    """Stands in for `subprocess.run`; records argv, returns canned results."""

    def __init__(self, results=None):
        self.calls: list[list[str]] = []
        self.results = list(results or [])

    def __call__(self, argv, **kwargs):
        self.calls.append(list(argv))
        return self.results.pop(0) if self.results else _Result(0, "dock2md-ok\n")

    @property
    def payloads(self) -> list[str]:
        """The remote-side shell string of each ssh call."""
        return [c[-1] for c in self.calls]


def _profile(**kwargs):
    base = dict(
        backend="ssh",
        connection=Connection(host="hpc.edu", username="user"),
        remote_workdir="/scratch/user/dock2md",
    )
    base.update(kwargs)
    return ExecutionProfile(**base)


def _plan(tmp_path):
    config_path = tmp_path / "workflow.yaml"
    config_path.write_text("x: 1\n", encoding="utf-8")
    return build_staging_plan(
        config_path=config_path, resolved_config=None, enforce_portability=False,
    )


# ==========================================================
# The two options that are not stylistic
# ==========================================================


def test_batch_mode_is_always_set():
    """
    Without it, a host-key or password prompt turns a detached
    24-hour run into a process blocked forever on stdin that nobody
    is watching. Immediate failure is strictly better.
    """
    backend = SSHBackend(_profile(), runner=_Recorder())
    argv = backend._ssh_argv()
    assert "BatchMode=yes" in argv


def test_polling_multiplexes_over_one_connection(monkeypatch):
    """
    A dispatch opens one connection per poll for hours. Most clusters
    rate-limit authentications; unmultiplexed polling gets the user's
    IP banned.
    """
    monkeypatch.setattr("dock2md.dispatch.ssh_backend.shutil.which", lambda name: f"/mock/{name}")
    backend = SSHBackend(_profile(), runner=_Recorder())
    backend.preflight()
    argv = backend._ssh_argv()
    assert "ControlMaster=auto" in argv
    assert any(a.startswith("ControlPath=") for a in argv)


def test_port_and_identity_file_reach_the_ssh_argv():
    profile = _profile(connection=Connection(
        host="hpc.edu", username="user", port=2222, identity_file="~/.ssh/id_ed25519",
    ))
    argv = SSHBackend(profile, runner=_Recorder())._ssh_argv()
    assert "-p" in argv and "2222" in argv
    assert "-i" in argv
    assert not any("~" in a for a in argv), "the identity path must be expanded client-side"


# ==========================================================
# Workspace isolation
# ==========================================================


def test_each_dispatch_gets_its_own_subdirectory(tmp_path):
    """
    Two runs sharing a working directory would interleave outputs and
    each other's checkpoints, silently and scientifically
    catastrophically.
    """
    recorder = _Recorder()
    backend = SSHBackend(_profile(), runner=recorder)
    plan = _plan(tmp_path)
    path = backend._workspace_path(plan)

    assert path.startswith("/scratch/user/dock2md/")
    assert path != "/scratch/user/dock2md"
    assert plan.root.name in path


def test_the_remote_home_directory_is_resolved_server_side(tmp_path):
    """
    `~` must be expanded by the remote shell, never guessed here --
    rsync and tar both need the real path, and the client has no way
    to know it.
    """
    recorder = _Recorder([_Result(0, "/home/user/runs/project-x\n")])
    backend = SSHBackend(_profile(remote_workdir="~/runs"), runner=recorder)
    workspace = backend.prepare(_plan(tmp_path))

    assert workspace.root == "/home/user/runs/project-x"
    assert workspace.created is True
    assert workspace.host == "hpc.edu"
    assert "pwd" in recorder.payloads[0]


# ==========================================================
# Failure classification
# ==========================================================


def test_ssh_exit_255_is_a_connection_error_not_a_job_failure(tmp_path):
    recorder = _Recorder([_Result(255, "", "Permission denied (publickey).")])
    backend = SSHBackend(_profile(), runner=recorder)

    with pytest.raises(RemoteConnectionError, match="Permission denied"):
        backend.prepare(_plan(tmp_path))


def test_a_dropped_connection_while_polling_is_unknown_not_failed(tmp_path):
    """
    A poll that cannot reach the host says nothing about a job running
    detached on the far side. Reporting it as FAILED would abort a
    healthy 20-hour simulation over one flaky network moment.
    """
    recorder = _Recorder([_Result(255, "", "connection reset")])
    backend = SSHBackend(_profile(), runner=recorder)
    handle = JobHandle("ssh", "none", "123", Workspace("/ws", "/ws/out", True, "hpc.edu"))

    assert backend.poll(handle).state is JobState.UNKNOWN


def test_a_rejected_submission_keeps_the_populated_workspace(tmp_path):
    recorder = _Recorder([
        _Result(0),                                            # write job script
        _Result(1, "", "sbatch: error: invalid partition"),     # submit
    ])
    backend = SSHBackend(_profile(), runner=recorder)
    workspace = Workspace("/ws", "/ws/out", True, "hpc.edu")

    with pytest.raises(SubmissionError, match="invalid partition") as excinfo:
        backend.submit(RunCommand(argv=("dock2md", "run")), workspace)
    assert "kept" in str(excinfo.value)


# ==========================================================
# Direct scheduler
# ==========================================================


def test_detached_launch_survives_the_connection_closing():
    """
    Without `setsid` the job shares the SSH session's process group and
    dies with SIGHUP when the connection drops -- which, for a run long
    enough to be worth dispatching, it will.
    """
    argv = DirectScheduler().submit_argv("job.sh")
    payload = argv[2]
    assert "setsid" in payload
    assert "nohup" in payload
    assert "< /dev/null" in payload, "ssh will not return until stdin is closed"


def test_exit_code_is_recorded_rather_than_inferred_from_the_pid():
    """
    A PID vanishes identically whether the run finished, crashed, or
    was killed -- and PIDs are reused. The recorded exit code turns
    three indistinguishable situations into one number.
    """
    script = DirectScheduler().render_script(
        RunCommand(argv=("dock2md", "run", "--config", "w.yaml")),
        Resources(), Environment(),
    )
    assert EXIT_CODE_FILE in script
    assert "rc=$?" in script
    # `set -e` would abort before the exit code could be recorded.
    assert "set -e\n" not in script


def test_environment_lines_precede_the_payload():
    script = DirectScheduler().render_script(
        RunCommand(argv=("dock2md", "run")),
        Resources(),
        Environment(modules=("gromacs/2024.3",), conda_env="dock2md"),
    )
    assert script.index("module load gromacs/2024.3") < script.index("dock2md run")
    assert script.index("conda activate dock2md") < script.index("dock2md run")


@pytest.mark.parametrize("stdout,expected,code", [
    ("EXITED 0", JobState.COMPLETED, 0),
    ("EXITED 1", JobState.FAILED, 1),
    ("RUNNING", JobState.RUNNING, None),
    ("VANISHED", JobState.UNKNOWN, None),
])
def test_direct_scheduler_state_parsing(stdout, expected, code):
    status = DirectScheduler().parse_state(stdout, "", 0)
    assert status.state is expected
    assert status.exit_code == code


def test_a_vanished_process_is_unknown_not_failed():
    """
    An external kill, an OOM, a rebooted node and a script that never
    got far enough to write its trailer look identical from here. The
    monitoring loop -- not this parser -- owns how long to tolerate it.
    """
    assert DirectScheduler().parse_state("VANISHED", "", 0).state is JobState.UNKNOWN


# ==========================================================
# Transfer
# ==========================================================


def test_rsync_copies_directory_contents_not_the_directory(tmp_path):
    """
    The trailing slash. Getting it wrong produces a nested
    `project/project/` on the far side -- the classic remote-execution
    bug, and silent.
    """
    calls = []

    class _T(RsyncTransfer):
        def _run(self, argv, direction):
            calls.append(argv)
            from dock2md.dispatch.transfer import TransferStats
            return TransferStats("rsync", direction, 0)

    _T("user@h", ["ssh", "-o", "BatchMode=yes"]).push(
        tmp_path, "/remote/ws", Selection(exclude=(".git/",)),
    )
    argv = calls[0]
    assert argv[-2].endswith("/")
    assert argv[-1] == "user@h:/remote/ws/"
    assert "--exclude" in argv and ".git/" in argv
    assert "--partial" in argv, "an interrupted upload must resume, not restart"


def test_rsync_carries_the_same_ssh_options_as_the_command_path(tmp_path):
    """
    Declared once. Drift shows up as a transfer that hangs on a
    password prompt long after the command path stopped doing so.
    """
    backend = SSHBackend(_profile(), runner=_Recorder())
    assert "BatchMode=yes" in backend._transfer._ssh_command


def test_tar_transfer_honours_exclusions(tmp_path):
    """The whole reason `tar` exists here and `scp` is refused."""
    calls = []

    class _T(TarTransfer):
        def _run(self, argv, direction, *, shell_cmd):
            calls.append(shell_cmd)
            from dock2md.dispatch.transfer import TransferStats
            return TransferStats("tar", direction, 0)

    _T("user@h", ["ssh"]).push(tmp_path, "/remote/ws", Selection(exclude=(".git/", "*.xtc")))
    cmd = calls[0]
    assert "--exclude='.git/'" in cmd or "--exclude=.git/" in cmd
    assert "*.xtc" in cmd
    assert "-C" in cmd, "tar must copy the directory's contents, not the directory"


def test_a_leading_tilde_is_left_for_the_remote_shell_to_expand(tmp_path):
    """
    DD-483. `shlex.quote("~/runs/x")` is `'~/runs/x'`, which the remote shell
    does not tilde-expand: the shipped template's `remote_workdir: ~/dock2md/runs`
    made a directory literally named "~" (found on a live VM, EV-BENCH-298).
    The test above checks that `pwd` is asked for; this one checks that the
    tilde reaches the shell unquoted.
    """
    recorder = _Recorder([_Result(0, "/home/user/runs/project-x\n")])
    backend = SSHBackend(_profile(remote_workdir="~/runs"), runner=recorder)
    backend.prepare(_plan(tmp_path))

    payload = recorder.payloads[0]
    assert '"$HOME"' in payload
    assert "'~" not in payload


def test_remote_path_leaves_other_paths_quoted():
    from dock2md.dispatch.ssh_backend import _remote_path

    assert _remote_path("/scratch/user/dock2md/x") == "/scratch/user/dock2md/x"
    assert _remote_path("/scratch/a b/x") == "'/scratch/a b/x'"
    assert _remote_path("~") == '"$HOME"' + "''"
    assert _remote_path("~/a b/x") == '"$HOME"' + "'/a b/x'"
    assert _remote_path("~other/x") == "'~other/x'"
