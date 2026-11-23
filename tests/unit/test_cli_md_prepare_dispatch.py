"""
test_cli_md_prepare_dispatch.py

Fast, pure-Python coverage for `CLI._run_md_prepare`'s own wiring
(MICRO_FEATURE_AUDIT.md item 3) -- does argparse produce the
`overrides` dict `load_md_workflow_config`/`build_quick_md_config`
actually receive, does YAML vs. Quick MD CLI mode dispatch correctly,
is mixing the two rejected, and does the loaded config actually reach
`run_md_prepare`. No GROMACS, no real YAML file, no real MD pipeline --
mirrors `test_cli_md_dispatch.py`'s own monkeypatching pattern.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import pytest

import dock2md.md_prepare_orchestrator as md_prepare_orchestrator
import dock2md.md_quick_config as md_quick_config
import dock2md.md_workflow_config as md_workflow_config
from dock2md.cli import CLI


class _FakeConfig:
    workspace = Path("/nonexistent/prep_output")
    identifier = "LIG"
    force_field_family = "GAFF2"


@dataclass
class _FakePreparedSystem:
    topology_path: Path = Path("/nonexistent/system.top")
    coordinate_path: Path = Path("/nonexistent/system.gro")
    force_field_family: str = "GAFF2"
    water_model: str = "tip3p"
    declared_net_charge: float = -2.0
    actual_net_charge: float = 0.0


class _FakeProvenance:
    ions_added = {"NA": 3, "CL": 1}


class _FakeResult:
    def __init__(self, config):
        self.prepared = _FakePreparedSystem()
        self.prepared.provenance = _FakeProvenance()
        self.workspace = config.workspace
        self.system_description = "complex `complex.pdb`, chemistry from `ligand.sdf`"


def test_run_md_prepare_yaml_mode_wires_cli_flags_into_config_loader_overrides(monkeypatch):
    fake_config = _FakeConfig()
    load_calls = []

    def fake_load(path, *, cli_overrides=None):
        load_calls.append((path, cli_overrides))
        return fake_config

    prepare_calls = []
    monkeypatch.setattr(md_workflow_config, "load_md_workflow_config", fake_load)
    monkeypatch.setattr(
        md_prepare_orchestrator, "run_md_prepare",
        lambda config: prepare_calls.append(config) or _FakeResult(config),
    )

    cli = CLI()
    args = cli.parser.parse_args([
        "md", "prepare", "project.yaml",
        "--workspace", "custom_ws", "--gmx-bin", "/opt/gmx/bin/gmx", "--engine", "gromacs",
    ])

    exit_code = cli._run_md_prepare(args)

    assert exit_code == 0
    assert len(load_calls) == 1
    path, overrides = load_calls[0]
    assert path == Path("project.yaml")
    assert overrides == {"workspace": "custom_ws", "gmx_bin": "/opt/gmx/bin/gmx", "engine": "gromacs"}
    assert prepare_calls == [fake_config]


def test_run_md_prepare_rejects_yaml_config_combined_with_quick_flags(monkeypatch, capsys):
    monkeypatch.setattr(md_workflow_config, "load_md_workflow_config", lambda *a, **k: _FakeConfig())
    monkeypatch.setattr(md_prepare_orchestrator, "run_md_prepare", lambda config: _FakeResult(config))

    cli = CLI()
    args = cli.parser.parse_args([
        "md", "prepare", "project.yaml", "--complex", "complex.pdb", "--ligand", "ligand.sdf",
    ])

    with pytest.raises(SystemExit):
        cli._run_md_prepare(args)

    err = capsys.readouterr().err
    assert "Cannot combine a YAML config file with Quick MD CLI flags" in err


def test_run_md_prepare_quick_cli_mode_builds_config_and_calls_run_md_prepare(monkeypatch, tmp_path):
    complex_path = tmp_path / "complex.pdb"
    ligand_path = tmp_path / "ligand.sdf"
    complex_path.write_text("dummy\n")
    ligand_path.write_text("dummy\n")

    build_calls = []

    def fake_build(inputs):
        build_calls.append(inputs)
        return _FakeConfig()

    prepare_calls = []
    monkeypatch.setattr(md_quick_config, "build_quick_md_config", fake_build)
    monkeypatch.setattr(
        md_prepare_orchestrator, "run_md_prepare",
        lambda config: prepare_calls.append(config) or _FakeResult(config),
    )

    cli = CLI()
    args = cli.parser.parse_args([
        "md", "prepare", "--complex", str(complex_path), "--ligand", str(ligand_path),
        "--forcefield", "gaff2", "--workspace", "prepared",
    ])

    exit_code = cli._run_md_prepare(args)

    assert exit_code == 0
    assert len(build_calls) == 1
    inputs = build_calls[0]
    assert inputs.complex_path == complex_path
    assert inputs.ligand_path == ligand_path
    assert inputs.forcefield == "gaff2"
    assert inputs.workspace == Path("prepared")
    # `md prepare` never runs an execution plan, so these must always be
    # inert -- passed through as their harmless defaults, not surfaced
    # as flags a user could set here.
    assert inputs.time_ns is None
    assert inputs.temperature_k is None
    assert inputs.resume is False
    assert len(prepare_calls) == 1


def test_run_md_prepare_prints_prepared_system_summary(monkeypatch, tmp_path, capsys):
    complex_path = tmp_path / "complex.pdb"
    ligand_path = tmp_path / "ligand.sdf"
    complex_path.write_text("dummy\n")
    ligand_path.write_text("dummy\n")

    monkeypatch.setattr(md_quick_config, "build_quick_md_config", lambda inputs: _FakeConfig())
    monkeypatch.setattr(md_prepare_orchestrator, "run_md_prepare", lambda config: _FakeResult(config))

    cli = CLI()
    args = cli.parser.parse_args([
        "md", "prepare", "--complex", str(complex_path), "--ligand", str(ligand_path),
    ])
    exit_code = cli._run_md_prepare(args)

    assert exit_code == 0
    out = capsys.readouterr().out
    assert "system.top" in out
    assert "system.gro" in out
    assert "GAFF2" in out
    assert "3 NA, 1 CL" in out
