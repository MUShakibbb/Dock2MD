"""
DD-143 CLI wiring, and the backward-compatibility guarantee.

Exercises the REAL argparse parser and the REAL `_run_run`/
`_run_run_workflow`/`_dispatch_run` methods, with `load_workflow_config`
and `RunEngine` monkeypatched to capture inputs instead of docking
anything -- the same approach `test_cli_workflow_overrides.py` already
uses.

The first section is the one that matters. Every `dock2md run` now
passes through `DispatchEngine`, and the promise is that a user who
never types `--execution` cannot tell.
"""

from __future__ import annotations

import os
from pathlib import Path

import pytest

import dock2md.cli as cli_module
from dock2md.cli import CLI
from dock2md.utils import RunConfig


class _FakeWorkflowConfig:
    def __init__(self, run_config):
        self.run_config = run_config
        self.flexible_docking_enabled = False
        self.deprecation_warnings: tuple = ()


class _FakeRunEngine:
    """Records that it ran, in which process, and never docks anything."""

    calls: list = []

    def __init__(self, config, workflow=None):
        self.config = config
        self.workflow = workflow

    def run(self):
        _FakeRunEngine.calls.append({"pid": os.getpid(), "config": self.config})


class _ExplodingRunEngine(_FakeRunEngine):
    def run(self):
        raise cli_module.Dock2MDError("ligand preparation failed", "check the SDF")


@pytest.fixture
def project(tmp_path):
    (tmp_path / "receptor").mkdir()
    (tmp_path / "ligands").mkdir()
    receptor = tmp_path / "receptor" / "r.pdb"
    ligands = tmp_path / "ligands" / "lib.sdf"
    receptor.write_text("ATOM\n", encoding="utf-8")
    ligands.write_text("\n", encoding="utf-8")
    config = tmp_path / "workflow.yaml"
    config.write_text("receptor: receptor/r.pdb\nligands: ligands/lib.sdf\n", encoding="utf-8")
    return tmp_path, config, receptor, ligands


@pytest.fixture
def patched(monkeypatch, project):
    tmp_path, config, receptor, ligands = project
    _FakeRunEngine.calls = []

    run_config = RunConfig(
        receptor=receptor, ligands=ligands,
        csv_output=tmp_path / "interactions.csv", score_threshold=-8.0, box_center=(0.0, 0.0, 0.0),
    )
    monkeypatch.setattr(
        cli_module, "RunEngine", _FakeRunEngine,
    )
    monkeypatch.setattr(
        "dock2md.workflow_config.load_workflow_config",
        lambda path, cli_overrides=None, filter_config=None: _FakeWorkflowConfig(run_config),
    )
    return tmp_path, config


# ==========================================================
# Backward compatibility -- the promise
# ==========================================================


def test_a_bare_run_still_executes_in_this_process(patched, monkeypatch):
    """
    The invariant the universal dispatch path rests on. A subprocess
    boundary here would change tracebacks, exit codes and signal
    handling -- all user-visible.
    """
    tmp_path, config = patched
    monkeypatch.setattr("sys.argv", ["dock2md", "run", "--config", str(config)])

    assert CLI().run() == 0
    assert len(_FakeRunEngine.calls) == 1
    assert _FakeRunEngine.calls[0]["pid"] == os.getpid()


def test_a_bare_run_produces_no_new_output(patched, monkeypatch, capsys):
    tmp_path, config = patched
    monkeypatch.setattr("sys.argv", ["dock2md", "run", "--config", str(config)])

    CLI().run()
    captured = capsys.readouterr()
    assert captured.out == ""
    assert captured.err == ""


def test_a_run_failure_keeps_its_own_exception_type(patched, monkeypatch):
    """
    A precise, actionable Dock2MDError must never be flattened into a
    JobFailedError carrying an exit code. Locally there was no process
    boundary, so nothing was lost and nothing should be replaced.
    """
    tmp_path, config = patched
    monkeypatch.setattr(cli_module, "RunEngine", _ExplodingRunEngine)
    monkeypatch.setattr("sys.argv", ["dock2md", "run", "--config", str(config)])

    with pytest.raises(cli_module.Dock2MDError, match="ligand preparation failed"):
        CLI().run()


def test_an_absolute_input_path_is_still_fine_locally(patched, monkeypatch, tmp_path):
    """
    Portability is enforced only for a run that is genuinely
    relocated. Refusing an absolute receptor path locally would break
    existing users for no reason at all.
    """
    _, config = patched
    outside = tmp_path.parent / "outside.pdb"
    outside.write_text("ATOM\n", encoding="utf-8")
    monkeypatch.setattr(
        "dock2md.workflow_config.load_workflow_config",
        lambda path, cli_overrides=None, filter_config=None: _FakeWorkflowConfig(
            RunConfig(receptor=outside, ligands=outside,
                      csv_output=tmp_path / "out.csv", score_threshold=-8.0, box_center=(0.0, 0.0, 0.0))
        ),
    )
    monkeypatch.setattr("sys.argv", ["dock2md", "run", "--config", str(config)])
    assert CLI().run() == 0


# ==========================================================
# The new flags
# ==========================================================


def test_execution_requires_config(patched, monkeypatch, tmp_path):
    profile = tmp_path / "exec.yaml"
    profile.write_text("backend: local\n", encoding="utf-8")
    monkeypatch.setattr("sys.argv", [
        "dock2md", "run", "--receptor", "r.pdb", "--ligands", "l.sdf",
        "-o", "out.csv", "--score-threshold", "-8", "--execution", str(profile),
    ])
    with pytest.raises(SystemExit):
        CLI().run()


def test_detach_without_execution_is_refused(patched, monkeypatch):
    _, config = patched
    monkeypatch.setattr("sys.argv", ["dock2md", "run", "--config", str(config), "--detach"])
    with pytest.raises(SystemExit):
        CLI().run()


def test_dry_run_previews_without_running_anything(patched, monkeypatch, capsys, tmp_path):
    _, config = patched
    profile = tmp_path / "exec.yaml"
    profile.write_text(
        "backend: ssh\nconnection: {host: hpc.edu, username: user}\n"
        "remote_workdir: /scratch/user\nscheduler: none\n",
        encoding="utf-8",
    )
    monkeypatch.setattr("sys.argv", [
        "dock2md", "run", "--config", str(config), "--execution", str(profile),
        "--execution-dry-run",
    ])

    assert CLI().run() == 0
    out = capsys.readouterr().out
    assert "user@hpc.edu" in out
    assert "job script:" in out
    assert _FakeRunEngine.calls == [], "a dry run must not execute the workflow"


def test_the_remote_command_names_the_config_relatively(patched, monkeypatch, capsys, tmp_path):
    """
    The local absolute path does not exist on the execution host. This
    single rewrite is the only edit made to the user's own argv.
    """
    _, config = patched
    profile = tmp_path / "exec.yaml"
    profile.write_text(
        "backend: ssh\nconnection: {host: h}\nremote_workdir: /scratch\n", encoding="utf-8",
    )
    monkeypatch.setattr("sys.argv", [
        "dock2md", "run", "--config", str(config), "--execution", str(profile),
        "--execution-dry-run",
    ])
    CLI().run()
    out = capsys.readouterr().out

    assert "--config workflow.yaml" in out
    assert str(config) not in out.split("command        :")[1].split("\n")[0]


def test_dispatch_only_flags_are_stripped_from_the_remote_command(patched, monkeypatch, capsys, tmp_path):
    """
    `--execution`/`--detach`/`--execution-dry-run` describe THIS
    invocation, not the remote one. Leaving them in would make the
    remote dock2md try to dispatch again.
    """
    _, config = patched
    profile = tmp_path / "exec.yaml"
    profile.write_text(
        "backend: ssh\nconnection: {host: h}\nremote_workdir: /scratch\n", encoding="utf-8",
    )
    monkeypatch.setattr("sys.argv", [
        "dock2md", "run", "--config", str(config), "--quiet",
        "--execution", str(profile), "--execution-dry-run",
    ])
    CLI().run()
    command_line = capsys.readouterr().out.split("command        :")[1].split("\n")[0]

    assert "--execution" not in command_line
    assert "--detach" not in command_line
    # Everything the user actually typed for the SCIENCE survives.
    assert "--quiet" in command_line


def test_a_non_portable_workflow_is_refused_for_remote_execution(patched, monkeypatch, tmp_path):
    _, config = patched
    outside = tmp_path.parent / "shared.sdf"
    outside.write_text("\n", encoding="utf-8")
    monkeypatch.setattr(
        "dock2md.workflow_config.load_workflow_config",
        lambda path, cli_overrides=None, filter_config=None: _FakeWorkflowConfig(
            RunConfig(receptor=outside, ligands=outside,
                      csv_output=tmp_path / "o.csv", score_threshold=-8.0, box_center=(0.0, 0.0, 0.0))
        ),
    )
    profile = tmp_path / "exec.yaml"
    profile.write_text(
        "backend: ssh\nconnection: {host: h}\nremote_workdir: /scratch\n", encoding="utf-8",
    )
    monkeypatch.setattr("sys.argv", [
        "dock2md", "run", "--config", str(config), "--execution", str(profile),
        "--execution-dry-run",
    ])
    from dock2md.exceptions import ExecutionProfileError

    with pytest.raises(ExecutionProfileError, match="outside the project directory"):
        CLI().run()


def test_local_profile_still_runs_in_process(patched, monkeypatch, tmp_path):
    """`backend: local` is a real, selectable backend -- not a bypass."""
    _, config = patched
    profile = tmp_path / "exec.yaml"
    profile.write_text("backend: local\n", encoding="utf-8")
    monkeypatch.setattr("sys.argv", [
        "dock2md", "run", "--config", str(config), "--execution", str(profile),
    ])

    assert CLI().run() == 0
    assert _FakeRunEngine.calls[0]["pid"] == os.getpid()
