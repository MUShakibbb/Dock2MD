"""
test_cli_md_dispatch.py

Fast, pure-Python coverage for `CLI._run_md`/`_run_md_run`'s own
wiring (DD-069) -- does argparse produce the `overrides` dict
`load_md_workflow_config` actually receives, and does the loaded
config actually reach `run_md_workflow`. No GROMACS, no real YAML
file, no real MD pipeline -- both `load_md_workflow_config` and
`run_md_workflow` are monkeypatched at their DEFINING module (the
local `from .X import Y` inside `_run_md_run` re-resolves the current
module attribute on every call, so patching there is equivalent to
patching what the CLI method actually calls).

Real end-to-end `dock2md md run <config>` CLI behavior (real GROMACS,
real subprocess) lives in `tests/integration/test_md_cli_contract.py`.
"""

from __future__ import annotations

from pathlib import Path

import pytest

import dock2md.md_run_orchestrator as md_run_orchestrator
import dock2md.md_workflow_config as md_workflow_config
from dock2md.cli import CLI
from dock2md.execution_preferences import DevicePreference


class _FakeConfig:
    workspace = Path("/nonexistent/run_output")


def test_run_md_run_wires_cli_flags_into_config_loader_overrides(monkeypatch, tmp_path):
    fake_config = _FakeConfig()
    load_calls = []

    def fake_load(path, *, cli_overrides=None):
        load_calls.append((path, cli_overrides))
        return fake_config

    run_calls = []
    monkeypatch.setattr(md_workflow_config, "load_md_workflow_config", fake_load)
    monkeypatch.setattr(md_run_orchestrator, "run_md_workflow", lambda config, **_: run_calls.append(config))

    cli = CLI()
    args = cli.parser.parse_args([
        "md", "run", "project.yaml",
        "--workspace", "custom_ws", "--resume", "--gmx-bin", "/opt/gmx/bin/gmx", "--nt", "8",
    ])

    exit_code = cli._run_md_run(args)

    assert exit_code == 0
    assert len(load_calls) == 1
    path, overrides = load_calls[0]
    assert path == Path("project.yaml")
    assert overrides == {
        "workspace": "custom_ws", "resume": True, "gmx_bin": "/opt/gmx/bin/gmx", "nt": 8, "engine": None,
    }
    assert run_calls == [fake_config]


def test_run_md_run_wires_engine_flag_into_config_loader_overrides(monkeypatch, tmp_path):
    fake_config = _FakeConfig()
    load_calls = []
    monkeypatch.setattr(
        md_workflow_config, "load_md_workflow_config",
        lambda path, *, cli_overrides=None: load_calls.append(cli_overrides) or fake_config,
    )
    monkeypatch.setattr(md_run_orchestrator, "run_md_workflow", lambda config, **_: None)

    cli = CLI()
    args = cli.parser.parse_args(["md", "run", "project.yaml", "--engine", "openmm"])
    exit_code = cli._run_md_run(args)

    assert exit_code == 0
    assert load_calls[0]["engine"] == "openmm"


def test_run_md_run_overrides_default_to_none_or_false_when_no_flags_passed(monkeypatch, tmp_path):
    fake_config = _FakeConfig()
    load_calls = []

    monkeypatch.setattr(
        md_workflow_config, "load_md_workflow_config",
        lambda path, *, cli_overrides=None: load_calls.append(cli_overrides) or fake_config,
    )
    monkeypatch.setattr(md_run_orchestrator, "run_md_workflow", lambda config, **_: None)

    cli = CLI()
    args = cli.parser.parse_args(["md", "run", "project.yaml"])
    exit_code = cli._run_md_run(args)

    assert exit_code == 0
    assert load_calls == [{"workspace": None, "resume": None, "gmx_bin": None, "nt": None, "engine": None}]
    # An absent `--resume` must be None and NOT False. This assertion
    # previously read `False`, which pinned a real defect rather than a
    # decision: `load_md_workflow_config` treats any non-None CLI value
    # as an explicit override (`md_workflow_config.py`, "resume" is
    # taken from `cli_overrides` when it `is not None`), and
    # `False is not None`, so an unpassed flag silently shadowed
    # `execution: {resume: true}` in the YAML. The cost was not an
    # error message: `md_run_orchestrator` deletes the ledger and
    # restarts from energy minimization on a non-resume run, and
    # VAL-003 lost 484 ps of production to it twice. `store_true`
    # alone cannot express "not specified", so the flag carries
    # `default=None`; this line is what keeps it that way.
    assert load_calls[0]["resume"] is not False


def test_run_md_run_prints_manifest_and_report_paths(monkeypatch, tmp_path, capsys):
    class _FakeConfig:
        workspace = tmp_path / "run_output"

    def fake_run_md_workflow(config, **_):
        # Phase D.3: the CLI only prints the report path if it actually
        # exists (never an unconditional, potentially-false claim) --
        # a real run would have written it by this point.
        report_dir = config.workspace / "analysis"
        report_dir.mkdir(parents=True, exist_ok=True)
        (report_dir / "report.md").write_text("fake report\n")

    monkeypatch.setattr(md_workflow_config, "load_md_workflow_config", lambda path, **kw: _FakeConfig())
    monkeypatch.setattr(md_run_orchestrator, "run_md_workflow", fake_run_md_workflow)

    cli = CLI()
    args = cli.parser.parse_args(["md", "run", "project.yaml"])
    exit_code = cli._run_md_run(args)

    out = capsys.readouterr().out
    assert exit_code == 0
    assert str(tmp_path / "run_output" / "run_manifest.json") in out
    assert str(tmp_path / "run_output" / "analysis" / "report.md") in out


def test_run_md_run_omits_analysis_report_line_when_report_was_not_written(monkeypatch, tmp_path, capsys):
    """engine=openmm skips analysis this checkpoint -- the CLI must not print a path to a file that doesn't exist."""

    class _FakeConfig:
        workspace = tmp_path / "run_output"

    monkeypatch.setattr(md_workflow_config, "load_md_workflow_config", lambda path, **kw: _FakeConfig())
    monkeypatch.setattr(md_run_orchestrator, "run_md_workflow", lambda config, **_: None)

    cli = CLI()
    args = cli.parser.parse_args(["md", "run", "project.yaml"])
    exit_code = cli._run_md_run(args)

    out = capsys.readouterr().out
    assert exit_code == 0
    assert str(tmp_path / "run_output" / "run_manifest.json") in out
    assert "Analysis report:" not in out


def test_run_md_dispatches_run_subcommand():
    """`_run_md` itself is a one-line dispatcher -- pin that 'run' -> `_run_md_run`, not silently no-op'd."""

    import argparse

    cli = CLI()
    calls = []
    cli._run_md_run = lambda args: calls.append(args) or 0  # type: ignore[method-assign]

    result = cli._run_md(argparse.Namespace(md_command="run"))

    assert result == 0
    assert len(calls) == 1


# ==========================================================
# DD-085: --device / --threads / --nt
# ==========================================================


def test_device_defaults_to_auto_and_reaches_run_md_workflow(monkeypatch, tmp_path):
    fake_config = _FakeConfig()
    monkeypatch.setattr(md_workflow_config, "load_md_workflow_config", lambda path, **kw: fake_config)
    device_calls = []
    monkeypatch.setattr(
        md_run_orchestrator, "run_md_workflow",
        lambda config, *, device_preference=None: device_calls.append(device_preference),
    )

    cli = CLI()
    args = cli.parser.parse_args(["md", "run", "project.yaml"])
    exit_code = cli._run_md_run(args)

    assert exit_code == 0
    assert device_calls == [DevicePreference.AUTO]


def test_explicit_device_flag_reaches_run_md_workflow(monkeypatch, tmp_path):
    fake_config = _FakeConfig()
    monkeypatch.setattr(md_workflow_config, "load_md_workflow_config", lambda path, **kw: fake_config)
    device_calls = []
    monkeypatch.setattr(
        md_run_orchestrator, "run_md_workflow",
        lambda config, *, device_preference=None: device_calls.append(device_preference),
    )

    cli = CLI()
    args = cli.parser.parse_args(["md", "run", "project.yaml", "--device", "cpu"])
    cli._run_md_run(args)

    assert device_calls == [DevicePreference.CPU]


def test_threads_flag_is_used_as_the_effective_nt_override(monkeypatch, tmp_path):
    fake_config = _FakeConfig()
    load_calls = []
    monkeypatch.setattr(
        md_workflow_config, "load_md_workflow_config",
        lambda path, *, cli_overrides=None: load_calls.append(cli_overrides) or fake_config,
    )
    monkeypatch.setattr(md_run_orchestrator, "run_md_workflow", lambda config, **_: None)

    cli = CLI()
    args = cli.parser.parse_args(["md", "run", "project.yaml", "--threads", "16"])
    cli._run_md_run(args)

    assert load_calls[0]["nt"] == 16


def test_deprecated_nt_flag_still_works_as_the_effective_nt_override(monkeypatch, tmp_path):
    """Backward compatibility (DD-085): --nt alone, with no --threads, behaves exactly as before."""

    fake_config = _FakeConfig()
    load_calls = []
    monkeypatch.setattr(
        md_workflow_config, "load_md_workflow_config",
        lambda path, *, cli_overrides=None: load_calls.append(cli_overrides) or fake_config,
    )
    monkeypatch.setattr(md_run_orchestrator, "run_md_workflow", lambda config, **_: None)

    cli = CLI()
    args = cli.parser.parse_args(["md", "run", "project.yaml", "--nt", "8"])
    cli._run_md_run(args)

    assert load_calls[0]["nt"] == 8


def test_threads_and_nt_together_is_rejected(monkeypatch, tmp_path):
    monkeypatch.setattr(md_workflow_config, "load_md_workflow_config", lambda path, **kw: _FakeConfig())
    monkeypatch.setattr(md_run_orchestrator, "run_md_workflow", lambda config, **_: None)

    cli = CLI()
    args = cli.parser.parse_args(["md", "run", "project.yaml", "--threads", "16", "--nt", "8"])

    with pytest.raises(SystemExit):
        cli._run_md_run(args)
