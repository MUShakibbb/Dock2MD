"""
Unit tests for the standalone `dock2md dock` capability.

`dock` is the canonical docking-only command: it reuses the exact
docking-execution engine (`RunEngine`) via the internal
`RunConfig.dock_only` primitive, producing raw poses and skipping
reconstruction/PLIP/ranking. These tests exercise the REAL argparse
parser and the REAL `_run_dock` method, monkeypatching `RunEngine` /
`load_workflow_config` so no real docking engine is needed -- they only
prove the command wires a dock-only `RunConfig` correctly.
"""

from __future__ import annotations

from pathlib import Path

import dock2md.cli as cli_module
import dock2md.workflow_config as workflow_config_module
from dock2md.cli import CLI
from dock2md.utils import RunConfig


class _FakeWorkflowConfig:
    def __init__(self, run_config):
        self.run_config = run_config
        self.deprecation_warnings: tuple = ()


class _FakeFunnel:
    def __init__(self, discovered_compound_count=0, selected_compound_count=0):
        self.discovered_compound_count = discovered_compound_count
        self.selected_compound_count = selected_compound_count


class _FakeRunEngine:
    captured: list = []
    # Every ligand discovered is treated as successfully docked by
    # default, so tests that don't care about the exit code (they only
    # check the RunConfig `dock` was built with) keep seeing rc=0.
    next_funnel = _FakeFunnel(discovered_compound_count=1, selected_compound_count=1)

    def __init__(self, config, workflow=None):
        self.config = config
        self.workflow = workflow
        self.funnel = _FakeRunEngine.next_funnel
        _FakeRunEngine.captured.append((config, workflow))

    def run(self):
        pass


def _patch_run_engine(monkeypatch, funnel=None):
    _FakeRunEngine.captured = []
    _FakeRunEngine.next_funnel = funnel or _FakeFunnel(
        discovered_compound_count=1, selected_compound_count=1,
    )
    monkeypatch.setattr(cli_module, "RunEngine", _FakeRunEngine)
    return _FakeRunEngine


def _parse_dock(args):
    return CLI().parser.parse_args(["dock"] + args)


# ---------- top-level registration ----------


def test_dock_is_a_registered_subcommand():
    # Parses without error and dispatches to the dock command.
    args = _parse_dock(["-r", "r.pdb", "--ligands", "CCO", "-o", "poses",
                        "--score-threshold", "-7.0"])
    assert args.command == "dock"


# ---------- no --config: builds a dock-only RunConfig ----------


def test_dock_builds_dock_only_runconfig_with_poses_dir(monkeypatch, tmp_path):
    fake_engine = _patch_run_engine(monkeypatch)
    out_dir = tmp_path / "poses"
    args = _parse_dock([
        "-r", "receptor.pdb", "--ligands", "lib.sdf", "--box-center", "0", "0", "0",  # DD-464
        "-o", str(out_dir), "--score-threshold", "-6.5",
        "--box-center", "1", "2", "3", "--engine", "smina",
    ])
    CLI()._run_dock(args)

    config = fake_engine.captured[0][0]
    assert isinstance(config, RunConfig)
    assert config.dock_only is True
    # DD-297: `-o` is the run folder; the poses and the ligand structures a
    # pose needs to be re-analysed each get their own folder inside it.
    assert config.keep_raw_docking_output == out_dir / "poses"
    assert config.keep_ligand_structures == out_dir / "ligands"
    # The auxiliary "what docked" summary sits in the run folder itself.
    assert config.csv_output == out_dir / "docking_summary.csv"
    assert config.score_threshold == -6.5
    assert config.engine == "smina"
    assert tuple(config.box_center) == (1.0, 2.0, 3.0)
    # No ranking workflow attached -> the fused ranking path is never taken.
    assert fake_engine.captured[0][1] is None


def test_dock_without_output_or_threshold_errors(monkeypatch):
    _patch_run_engine(monkeypatch)
    args = _parse_dock(["-r", "r.pdb", "--ligands", "CCO"])
    # parser.error raises SystemExit for the missing-required-args case.
    import pytest
    with pytest.raises(SystemExit):
        CLI()._run_dock(args)


# ---------- --config path: dock_only + poses dir forced into overrides ----------


def test_dock_config_forces_dock_only_and_keep_raw_override(monkeypatch, tmp_path):
    captured: dict = {}

    def fake_load(config_path, cli_overrides=None, filter_config=None):
        captured["cli_overrides"] = dict(cli_overrides or {})
        return _FakeWorkflowConfig(RunConfig(
            receptor=Path("r.pdb"), ligands="l.sdf",
            csv_output=Path("out.csv"), score_threshold=-7.0,
            dock_only=True, keep_raw_docking_output=Path("poses"), box_center=(0.0, 0.0, 0.0),
        ))

    monkeypatch.setattr(workflow_config_module, "load_workflow_config", fake_load)
    fake_engine = _patch_run_engine(monkeypatch)

    out_dir = tmp_path / "poses"
    args = _parse_dock(["--config", str(tmp_path / "wf.yaml"), "-o", str(out_dir)])
    CLI()._run_dock(args)

    assert captured["cli_overrides"]["dock_only"] is True
    assert captured["cli_overrides"]["keep_raw_docking_output"] == out_dir / "poses"
    assert captured["cli_overrides"]["keep_ligand_structures"] == out_dir / "ligands"
    assert fake_engine.captured[0][0].dock_only is True


# ---------- exit code reflects whether anything actually docked ----------


def test_dock_returns_nonzero_when_zero_of_n_ligands_docked(monkeypatch, tmp_path):
    _patch_run_engine(
        monkeypatch,
        funnel=_FakeFunnel(discovered_compound_count=5, selected_compound_count=0),
    )
    args = _parse_dock([
        "-r", "receptor.pdb", "--ligands", "lib.sdf", "--box-center", "0", "0", "0",  # DD-464
        "-o", str(tmp_path / "poses"), "--score-threshold", "-6.5",
    ])
    assert CLI()._run_dock(args) == 1


def test_dock_returns_zero_when_some_ligands_docked(monkeypatch, tmp_path):
    _patch_run_engine(
        monkeypatch,
        funnel=_FakeFunnel(discovered_compound_count=5, selected_compound_count=3),
    )
    args = _parse_dock([
        "-r", "receptor.pdb", "--ligands", "lib.sdf", "--box-center", "0", "0", "0",  # DD-464
        "-o", str(tmp_path / "poses"), "--score-threshold", "-6.5",
    ])
    assert CLI()._run_dock(args) == 0


def test_dock_returns_zero_when_nothing_was_discovered(monkeypatch, tmp_path):
    # An empty/no-candidate run is a separate (already-surfaced) input
    # problem, not "docking failed" -- must not be conflated with it.
    _patch_run_engine(
        monkeypatch,
        funnel=_FakeFunnel(discovered_compound_count=0, selected_compound_count=0),
    )
    args = _parse_dock([
        "-r", "receptor.pdb", "--ligands", "lib.sdf", "--box-center", "0", "0", "0",  # DD-464
        "-o", str(tmp_path / "poses"), "--score-threshold", "-6.5",
    ])
    assert CLI()._run_dock(args) == 0


def test_dock_config_path_returns_nonzero_when_zero_ligands_docked(monkeypatch, tmp_path):
    def fake_load(config_path, cli_overrides=None, filter_config=None):
        return _FakeWorkflowConfig(RunConfig(
            receptor=Path("r.pdb"), ligands="l.sdf",
            csv_output=Path("out.csv"), score_threshold=-7.0,
            dock_only=True, keep_raw_docking_output=Path("poses"), box_center=(0.0, 0.0, 0.0),
        ))

    monkeypatch.setattr(workflow_config_module, "load_workflow_config", fake_load)
    _patch_run_engine(
        monkeypatch,
        funnel=_FakeFunnel(discovered_compound_count=2, selected_compound_count=0),
    )

    out_dir = tmp_path / "poses"
    args = _parse_dock(["--config", str(tmp_path / "wf.yaml"), "-o", str(out_dir)])
    assert CLI()._run_dock(args) == 1
