"""
F-6 (colab FINDINGS): `--workers` and `--poses-per-compound` must reach
the RunConfig on `dock` and `run`, with and without `--config`.

Both flags were collected into `cli_overrides` but never applied: the
loader read `execution.workers` / `interactions.poses_per_compound` only,
and the no-`--config` paths never read the flags. Every invocation got
`workers=1, poses_per_compound=1` with exit 0. These tests drive the real
parser, the real `_run_dock` / `_run_run` entry points and (for --config)
the real `load_workflow_config`; only `RunEngine` construction is
captured.
"""

from __future__ import annotations

from pathlib import Path

import pytest
import yaml

import dock2md.cli as cli_module
from dock2md.cli import CLI

REPO = Path(__file__).resolve().parents[2]
EXAMPLE = REPO / "examples" / "protein-ligand-basic"


class _Captured(Exception):
    pass


class _CapturingRunEngine:
    config = None

    def __init__(self, config, workflow=None):
        _CapturingRunEngine.config = config

    def run(self):
        raise _Captured


def _entry(cli, command):
    return cli._run_dock if command == "dock" else cli._run_run


def _run_cli(monkeypatch, argv):
    _CapturingRunEngine.config = None
    monkeypatch.setattr(cli_module, "RunEngine", _CapturingRunEngine)
    cli = CLI()
    with pytest.raises(_Captured):
        _entry(cli, argv[0])(cli.parser.parse_args(argv))
    return _CapturingRunEngine.config


def _refused(monkeypatch, argv):
    monkeypatch.setattr(cli_module, "RunEngine", _CapturingRunEngine)
    cli = CLI()
    with pytest.raises(SystemExit) as exc:
        _entry(cli, argv[0])(cli.parser.parse_args(argv))
    assert exc.value.code == 2


def _argv(command, path, tmp_path, yaml_extra=None):
    if path == "no_config":
        output = tmp_path / ("poses" if command == "dock" else "out.csv")
        return [command, "-r", str(EXAMPLE / "docked_complex.pdb"),
                "--ligands", str(EXAMPLE / "reference_ligand.sdf"),
                "-o", str(output), "--score-threshold", "-6",
                "--box-center", "0", "0", "0"]  # DD-464: a box is required
    doc = {
        "receptor": str(EXAMPLE / "docked_complex.pdb"),
        "ligands": str(EXAMPLE / "reference_ligand.sdf"),
        "output": {"interactions_csv": str(tmp_path / "o.csv")},
        "docking": {"engine": "vina", "box": {"center": [0.0, 0.0, 0.0]}},  # DD-464
        **(yaml_extra or {}),
    }
    cfg = tmp_path / "wf.yaml"
    cfg.write_text(yaml.safe_dump(doc))
    argv = [command, "--config", str(cfg)]
    return argv + (["-o", str(tmp_path / "poses")] if command == "dock" else [])


COMMANDS = pytest.mark.parametrize("command", ["dock", "run"])
PATHS = pytest.mark.parametrize("path", ["no_config", "config"])


@COMMANDS
@PATHS
def test_workers_reaches_run_config(monkeypatch, tmp_path, command, path):
    config = _run_cli(monkeypatch, _argv(command, path, tmp_path) + ["--workers", "3"])
    assert config.workers == 3


@PATHS
def test_poses_per_compound_reaches_run_config_on_run(monkeypatch, tmp_path, path):
    config = _run_cli(monkeypatch, _argv("run", path, tmp_path) + ["--poses-per-compound", "2"])
    assert config.poses_per_compound == 2


@COMMANDS
@PATHS
def test_both_flags_together(monkeypatch, tmp_path, command, path):
    """The exact F-6 invocation shape. `dock` refuses poses > 1 (it
    analyzes no pose), so it gets `--poses-per-compound 1` here."""
    poses = "2" if command == "run" else "1"
    config = _run_cli(monkeypatch, _argv(command, path, tmp_path)
                      + ["--workers", "3", "--poses-per-compound", poses])
    assert (config.workers, config.poses_per_compound) == (3, int(poses))


@COMMANDS
def test_cli_wins_over_yaml(monkeypatch, tmp_path, command):
    yaml_extra = {"execution": {"workers": 2}}
    if command == "run":
        yaml_extra["interactions"] = {"poses_per_compound": 4}
    argv = _argv(command, "config", tmp_path, yaml_extra) + ["--workers", "5"]
    if command == "run":
        argv += ["--poses-per-compound", "3"]
    config = _run_cli(monkeypatch, argv)
    assert config.workers == 5
    if command == "run":
        assert config.poses_per_compound == 3


@COMMANDS
def test_yaml_alone_still_applies(monkeypatch, tmp_path, command):
    """F-6's control row: YAML execution.workers already worked."""
    config = _run_cli(monkeypatch, _argv(command, "config", tmp_path,
                                         {"execution": {"workers": 3}}))
    assert config.workers == 3


@COMMANDS
@PATHS
@pytest.mark.parametrize("flag", ["--workers", "--poses-per-compound"])
@pytest.mark.parametrize("value", ["0", "-2"])
def test_non_positive_values_refused(monkeypatch, tmp_path, command, path, flag, value):
    _refused(monkeypatch, _argv(command, path, tmp_path) + [flag, value])


def _interactions_disabled(tmp_path):
    # interactions.enabled: false needs somewhere to put the raw poses.
    return {
        "interactions": {"enabled": False},
        "output": {"interactions_csv": str(tmp_path / "o.csv"),
                   "keep_raw_docking_output": str(tmp_path / "raw")},
    }


def test_cli_poses_with_interactions_disabled_refused(monkeypatch, tmp_path, capsys):
    """DD-134's refusal holds when the pose count comes from the CLI."""
    argv = _argv("run", "config", tmp_path, _interactions_disabled(tmp_path))
    _refused(monkeypatch, argv + ["--poses-per-compound", "2"])
    err = capsys.readouterr().err
    assert "--poses-per-compound requests analysis of 2 poses" in err
    assert "interactions.enabled is false" in err


def test_cli_poses_one_with_interactions_disabled_allowed(monkeypatch, tmp_path):
    argv = _argv("run", "config", tmp_path, _interactions_disabled(tmp_path))
    assert _run_cli(monkeypatch, argv + ["--poses-per-compound", "1"]).poses_per_compound == 1


@PATHS
def test_dock_refuses_poses_per_compound_above_one(monkeypatch, tmp_path, path, capsys):
    """`dock` reconstructs and analyzes no pose; the flag would be a
    silent no-op there, which is the defect class being fixed."""
    _refused(monkeypatch, _argv("dock", path, tmp_path) + ["--poses-per-compound", "2"])
    assert "has no effect on `dock`" in capsys.readouterr().err
