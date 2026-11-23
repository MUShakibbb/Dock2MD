"""
DD-144: `dock2md md run --execution`.

The acceptance criterion is architectural rather than behavioural: MD
dispatch must reuse DD-143's layer without changing `DispatchEngine`,
the `ExecutionBackend` protocol, or the `Scheduler` protocol. Those
three are asserted unchanged by `test_dispatch_interfaces_frozen.py`;
this file tests the plumbing that sits on top of them.

`run_md_workflow` is monkeypatched throughout -- these tests start no
GROMACS, and the MD path is deliberately not exercised for real here
(the project's own standing rule: real MD belongs in a marked slow
test or a validation run, never in the default suite).
"""

from __future__ import annotations

import os
from pathlib import Path

import pytest

import dock2md.cli as cli_module
from dock2md.cli import CLI


class _Recorder:
    calls: list = []

    def __call__(self, config, device_preference=None):
        _Recorder.calls.append({"pid": os.getpid(), "config": config})


@pytest.fixture
def md_project(tmp_path, monkeypatch):
    """A minimal, self-contained MD project directory."""
    _Recorder.calls = []
    complex_pdb = tmp_path / "complex.pdb"
    ligand_sdf = tmp_path / "ligand.sdf"
    complex_pdb.write_text("ATOM\n", encoding="utf-8")
    ligand_sdf.write_text("\n", encoding="utf-8")
    config = tmp_path / "md.yaml"
    config.write_text("system: {}\n", encoding="utf-8")

    class _Config:
        """Stands in for MDWorkflowConfig -- Path fields are what staging inspects."""

        def __init__(self):
            self.docked_complex_path = complex_pdb
            self.reference_ligand_path = ligand_sdf
            self.workspace = tmp_path / "run_output"
            self.identifier = "test"
            self.force_field_family = "gaff2"

    import dataclasses

    resolved = dataclasses.make_dataclass(
        "FakeMDConfig",
        [("docked_complex_path", Path), ("reference_ligand_path", Path),
         ("workspace", Path), ("identifier", str), ("force_field_family", str)],
    )(complex_pdb, ligand_sdf, tmp_path / "run_output", "test", "gaff2")

    monkeypatch.setattr("dock2md.md_run_orchestrator.run_md_workflow", _Recorder())
    monkeypatch.setattr(
        "dock2md.md_workflow_config.load_md_workflow_config",
        lambda path, cli_overrides=None: resolved,
    )
    return tmp_path, config, resolved


# ==========================================================
# Backward compatibility
# ==========================================================


def test_a_bare_md_run_still_executes_in_this_process(md_project, monkeypatch):
    tmp_path, config, _ = md_project
    monkeypatch.setattr("sys.argv", ["dock2md", "md", "run", str(config)])

    assert CLI().run() == 0
    assert len(_Recorder.calls) == 1
    assert _Recorder.calls[0]["pid"] == os.getpid()


def test_a_bare_md_run_reports_its_artifacts_exactly_as_before(md_project, monkeypatch, capsys):
    """
    The artifact lines moved from "after execution" to "after
    retrieval". For an attached local run those are the same instant,
    and the output must be identical.
    """
    tmp_path, config, _ = md_project
    monkeypatch.setattr("sys.argv", ["dock2md", "md", "run", str(config)])

    CLI().run()
    out = capsys.readouterr().out
    assert "MD run complete. Manifest:" in out
    assert str(tmp_path / "run_output" / "run_manifest.json") in out


def test_an_md_failure_keeps_its_own_exception_type(md_project, monkeypatch):
    tmp_path, config, _ = md_project

    def _boom(config, device_preference=None):
        raise cli_module.Dock2MDError("ligand parameterization failed")

    monkeypatch.setattr("dock2md.md_run_orchestrator.run_md_workflow", _boom)
    monkeypatch.setattr("sys.argv", ["dock2md", "md", "run", str(config)])

    with pytest.raises(cli_module.Dock2MDError, match="ligand parameterization failed"):
        CLI().run()


# ==========================================================
# The command-aware trajectory default -- DD-144's one real decision
# ==========================================================


def _dry_run_output(config, profile, monkeypatch, capsys, command):
    monkeypatch.setattr("sys.argv", command)
    CLI().run()
    return capsys.readouterr().out


def test_md_run_downloads_trajectories_by_default(md_project, monkeypatch, capsys, tmp_path):
    """
    For `md run` the trajectory IS the scientific result. Dispatching a
    24-hour simulation and retrieving everything except the trajectory
    would be a default that was correct one command over.
    """
    _, config, _ = md_project
    profile = tmp_path / "exec.yaml"
    profile.write_text(
        "backend: ssh\nconnection: {host: h}\nremote_workdir: /scratch\n", encoding="utf-8",
    )
    out = _dry_run_output(config, profile, monkeypatch, capsys, [
        "dock2md", "md", "run", str(config), "--execution", str(profile), "--execution-dry-run",
    ])
    assert "download skip  : (nothing excluded)" in out


def test_docking_run_still_excludes_trajectories_by_default(tmp_path, monkeypatch, capsys):
    """The DD-143 default is unchanged for the command it was chosen for."""
    from dock2md.utils import RunConfig

    receptor = tmp_path / "r.pdb"
    ligands = tmp_path / "l.sdf"
    receptor.write_text("ATOM\n", encoding="utf-8")
    ligands.write_text("\n", encoding="utf-8")
    config = tmp_path / "workflow.yaml"
    config.write_text("receptor: r.pdb\n", encoding="utf-8")

    class _FakeWorkflow:
        run_config = RunConfig(receptor=receptor, ligands=ligands,
                               csv_output=tmp_path / "o.csv", score_threshold=-8.0, box_center=(0.0, 0.0, 0.0))
        flexible_docking_enabled = False
        deprecation_warnings: tuple = ()

    monkeypatch.setattr(
        "dock2md.workflow_config.load_workflow_config",
        lambda path, cli_overrides=None, filter_config=None: _FakeWorkflow(),
    )
    profile = tmp_path / "exec.yaml"
    profile.write_text(
        "backend: ssh\nconnection: {host: h}\nremote_workdir: /scratch\n", encoding="utf-8",
    )
    monkeypatch.setattr("sys.argv", [
        "dock2md", "run", "--config", str(config), "--execution", str(profile),
        "--execution-dry-run",
    ])
    CLI().run()
    assert "*.xtc" in capsys.readouterr().out


def test_an_explicit_profile_choice_overrides_the_command_default(md_project, monkeypatch, capsys, tmp_path):
    """
    The reason the profile field is tri-state. A user who writes
    `trajectories: false` for an MD run means it, and a command default
    must never silently overrule an explicit instruction.
    """
    _, config, _ = md_project
    profile = tmp_path / "exec.yaml"
    profile.write_text(
        "backend: ssh\nconnection: {host: h}\nremote_workdir: /scratch\n"
        "transfer:\n  download:\n    trajectories: false\n",
        encoding="utf-8",
    )
    out = _dry_run_output(config, profile, monkeypatch, capsys, [
        "dock2md", "md", "run", str(config), "--execution", str(profile), "--execution-dry-run",
    ])
    assert "*.xtc" in out


# ==========================================================
# Plumbing
# ==========================================================


def test_the_positional_config_is_rewritten_relatively(md_project, monkeypatch, capsys, tmp_path):
    """
    `md run` names its workflow file positionally, `run` uses --config.
    Both must reach the far side as a path relative to the staging
    root, since the local absolute path does not exist there.
    """
    _, config, _ = md_project
    profile = tmp_path / "exec.yaml"
    profile.write_text(
        "backend: ssh\nconnection: {host: h}\nremote_workdir: /scratch\n", encoding="utf-8",
    )
    out = _dry_run_output(config, profile, monkeypatch, capsys, [
        "dock2md", "md", "run", str(config), "--execution", str(profile), "--execution-dry-run",
    ])
    command_line = out.split("command        :")[1].split("\n")[0]
    assert command_line.strip() == "dock2md md run md.yaml"
    assert str(tmp_path) not in command_line


def test_md_specific_flags_survive_into_the_remote_command(md_project, monkeypatch, capsys, tmp_path):
    _, config, _ = md_project
    profile = tmp_path / "exec.yaml"
    profile.write_text(
        "backend: ssh\nconnection: {host: h}\nremote_workdir: /scratch\n", encoding="utf-8",
    )
    out = _dry_run_output(config, profile, monkeypatch, capsys, [
        "dock2md", "md", "run", str(config), "--threads", "16", "--device", "gpu",
        "--execution", str(profile), "--execution-dry-run",
    ])
    command_line = out.split("command        :")[1].split("\n")[0]
    assert "--threads 16" in command_line
    assert "--device gpu" in command_line
    assert "--execution" not in command_line


def test_the_quick_md_cli_cannot_be_dispatched(md_project, monkeypatch, tmp_path):
    """
    `md run --complex ... --ligand ...` has no workflow file, and a
    dispatch stages a workflow file's own directory. Refused with a
    message that names both commands' spellings.
    """
    profile = tmp_path / "exec.yaml"
    profile.write_text("backend: local\n", encoding="utf-8")
    monkeypatch.setattr("sys.argv", [
        "dock2md", "md", "run", "--complex", "c.pdb", "--ligand", "l.sdf",
        "--execution", str(profile),
    ])
    with pytest.raises(SystemExit):
        CLI().run()


def test_a_non_portable_md_workflow_is_refused_for_remote_execution(md_project, monkeypatch, tmp_path):
    """
    The portability preflight is structural, so it covers
    `MDWorkflowConfig`'s Path fields with no MD-specific code at all --
    the property DD-143 claimed and DD-144 is the first test of.
    """
    import dataclasses

    _, config, _ = md_project
    outside = tmp_path.parent / "elsewhere.pdb"
    outside.write_text("ATOM\n", encoding="utf-8")
    resolved = dataclasses.make_dataclass(
        "FakeMDConfig", [("docked_complex_path", Path), ("workspace", Path)],
    )(outside, tmp_path / "run_output")
    monkeypatch.setattr(
        "dock2md.md_workflow_config.load_md_workflow_config",
        lambda path, cli_overrides=None: resolved,
    )
    profile = tmp_path / "exec.yaml"
    profile.write_text(
        "backend: ssh\nconnection: {host: h}\nremote_workdir: /scratch\n", encoding="utf-8",
    )
    monkeypatch.setattr("sys.argv", [
        "dock2md", "md", "run", str(config), "--execution", str(profile), "--execution-dry-run",
    ])
    from dock2md.exceptions import ExecutionProfileError

    with pytest.raises(ExecutionProfileError, match="outside the project directory"):
        CLI().run()


def test_a_detached_md_run_claims_no_local_artifacts(md_project, monkeypatch, capsys, tmp_path):
    """
    With `--detach` nothing is downloaded, so the files are on another
    machine. Printing "MD run complete. Manifest: <local path>" would
    be a confident lie about a file that does not exist here.
    """
    from dock2md.dispatch.backend import JobHandle, JobState, JobStatus, Workspace
    import dock2md.dispatch.registry as registry

    _, config, _ = md_project

    class _FakeBackend:
        name = "ssh"

        def __init__(self, profile, detach=False):
            pass

        def preflight(self): pass

        def prepare(self, plan):
            return Workspace("/remote/ws", "/remote/ws/job.out", True, "hpc")

        def upload(self, plan, ws): pass

        def submit(self, cmd, ws):
            return JobHandle("ssh", "slurm", "777", ws)

        def poll(self, handle): return JobStatus(JobState.RUNNING)
        def tail_log(self, handle, offset): return "", offset
        def download(self, plan, ws): raise AssertionError("detached must not download")
        def cancel(self, handle): pass
        def cleanup(self, ws): pass

    registry.register_backend("ssh", lambda profile, detach: _FakeBackend(profile, detach))
    try:
        profile = tmp_path / "exec.yaml"
        profile.write_text(
            "backend: ssh\nconnection: {host: h}\nremote_workdir: /scratch\n", encoding="utf-8",
        )
        monkeypatch.setattr("sys.argv", [
            "dock2md", "md", "run", str(config), "--execution", str(profile), "--detach",
        ])
        assert CLI().run() == 0
        out = capsys.readouterr()
        assert "MD run complete" not in out.out
        assert "777" in out.err
    finally:
        registry._REGISTRY.pop("ssh", None)


# ==========================================================
# DD-310: reports of a multi-replica run
# ==========================================================


def _write_report(directory: Path) -> Path:
    report = directory / "analysis" / "report.md"
    report.parent.mkdir(parents=True)
    report.write_text("# report\n", encoding="utf-8")
    return report


def test_a_multi_replica_md_run_announces_each_replicas_report(md_project, monkeypatch, capsys):
    """Fails on main: with replicas > 1 only `<workspace>/analysis/report.md` was looked for, and none exists."""

    tmp_path, config, resolved = md_project
    resolved.replicas = 2
    reports = [_write_report(tmp_path / "run_output" / f"replica_0{i}") for i in (1, 2)]
    monkeypatch.setattr("sys.argv", ["dock2md", "md", "run", str(config)])

    CLI().run()
    out = capsys.readouterr().out
    for label, report in zip(("replica_01", "replica_02"), reports):
        assert f"Analysis report ({label}): {report}" in out


def test_a_multi_replica_md_run_does_not_claim_a_top_level_report(md_project, monkeypatch, capsys):
    tmp_path, config, resolved = md_project
    resolved.replicas = 2
    _write_report(tmp_path / "run_output" / "replica_01")  # replica_02 wrote none
    monkeypatch.setattr("sys.argv", ["dock2md", "md", "run", str(config)])

    CLI().run()
    out = capsys.readouterr().out
    assert out.count("Analysis report") == 1
    assert "replica_02" not in out


def test_a_single_replica_md_run_announces_its_report_exactly_as_before(md_project, monkeypatch, capsys):
    tmp_path, config, resolved = md_project
    resolved.replicas = 1
    report = _write_report(tmp_path / "run_output")
    monkeypatch.setattr("sys.argv", ["dock2md", "md", "run", str(config)])

    CLI().run()
    assert f"Analysis report: {report}\n" in capsys.readouterr().out


def _write_figures(directory: Path, names=("rmsd.png", "rmsf.png")) -> Path:
    figures = directory / "analysis" / "figures"
    figures.mkdir(parents=True, exist_ok=True)
    for name in names:
        (figures / name).write_bytes(b"\x89PNG\r\n")
    return figures


def test_a_single_replica_md_run_announces_its_figures_directory(md_project, monkeypatch, capsys):
    """DD-313 wrote `analysis/figures/` but `md run` never said where it was."""

    tmp_path, config, resolved = md_project
    resolved.replicas = 1
    _write_report(tmp_path / "run_output")
    figures = _write_figures(tmp_path / "run_output")
    monkeypatch.setattr("sys.argv", ["dock2md", "md", "run", str(config)])

    CLI().run()
    out = capsys.readouterr().out
    assert f"Analysis figures: {figures}\n" in out
    assert out.index("Analysis report") < out.index("Analysis figures")


def test_a_multi_replica_md_run_announces_each_replicas_figures(md_project, monkeypatch, capsys):
    tmp_path, config, resolved = md_project
    resolved.replicas = 2
    figures = {}
    for i in (1, 2):
        replica = tmp_path / "run_output" / f"replica_0{i}"
        _write_report(replica)
        figures[f"replica_0{i}"] = _write_figures(replica)
    monkeypatch.setattr("sys.argv", ["dock2md", "md", "run", str(config)])

    CLI().run()
    out = capsys.readouterr().out
    for label, directory in figures.items():
        assert f"Analysis figures ({label}): {directory}" in out


def test_figures_are_not_claimed_when_none_were_drawn(md_project, monkeypatch, capsys):
    """No `figures/` folder, or one with no PNG (every figure failed or the run was dispatched): say nothing."""

    tmp_path, config, resolved = md_project
    resolved.replicas = 2
    _write_report(tmp_path / "run_output" / "replica_01")                   # no figures folder
    _write_report(tmp_path / "run_output" / "replica_02")
    empty = _write_figures(tmp_path / "run_output" / "replica_02", names=())  # folder, no PNG
    (empty / "note.txt").write_text("not a figure", encoding="utf-8")
    monkeypatch.setattr("sys.argv", ["dock2md", "md", "run", str(config)])

    CLI().run()
    out = capsys.readouterr().out
    assert "Analysis figures" not in out
    assert out.count("Analysis report") == 2


def test_replica_workspaces_is_the_layout_build_replica_plan_uses(tmp_path):
    from dock2md.md_replicas import build_replica_plan, replica_workspaces

    for replicas in (1, 3):
        planned = [spec.workspace for spec in build_replica_plan(replicas, 7, tmp_path)]
        assert replica_workspaces(replicas, tmp_path) == planned
