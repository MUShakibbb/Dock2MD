"""
DD-464 (#502): a run that gives no docking box is refused; there is no
receptor-centroid fallback, and an explicit box carries provenance.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

from pathlib import Path

import pytest
import yaml

from dock2md import cli as cli_module
from dock2md.cli import CLI
from dock2md.run_engine import RunEngine
from dock2md.utils import RunConfig
from dock2md.workflow_config import WorkflowConfigError, load_workflow_config

_REFUSAL = "No docking box was given"
_TEMPLATES = Path(__file__).parent.parent.parent / "src" / "dock2md" / "templates"


def _config(**overrides):
    kwargs = dict(
        receptor=Path("r.pdb"), ligands="l.sdf", csv_output=Path("o.csv"), score_threshold=-7.0,
    )
    kwargs.update(overrides)
    return RunConfig(**kwargs)


def _load_yaml(tmp_path, docking):
    receptor = tmp_path / "receptor.pdb"
    receptor.write_text(
        "ATOM      1  CA  ASP A 123       0.000   0.000   0.000  1.00  0.00           C\n"
    )
    path = tmp_path / "workflow.yaml"
    path.write_text(yaml.safe_dump({
        "receptor": str(receptor),
        "ligands": str(tmp_path / "ligs.sdf"),
        "output": {"interactions_csv": str(tmp_path / "out.csv")},
        "docking": docking,
    }))
    return load_workflow_config(path)


# ---------- RunConfig: the one place the rule lives ----------


def test_runconfig_without_a_box_mode_is_refused():
    with pytest.raises(ValueError, match=_REFUSAL) as exc:
        _config()
    # The message names every way out and the decision, so the fix is in the error.
    for named in ("--box-center", "--autobox-ligand", "--autobox-receptor", "--autobox-residues", "DD-464"):
        assert named in str(exc.value)


def test_a_box_size_alone_is_not_a_box():
    with pytest.raises(ValueError, match="A size alone does not define a box"):
        _config(box_size=(30.0, 30.0, 30.0))


@pytest.mark.parametrize("mode", [
    {"box_center": (1.0, 2.0, 3.0)},
    {"autobox_ligand": Path("ref.sdf")},
    {"autobox_residues": ("A:41",)},
    {"autobox_receptor": True},
])
def test_each_box_mode_is_accepted(mode):
    assert _config(**mode)


# ---------- YAML: five shapes used to reach the centroid in silence ----------


@pytest.mark.parametrize("docking", [
    {"engine": "vina"},
    {"engine": "vina", "box": {}},
    {"engine": "vina", "box": {"center": {"enabled": False, "coordinates": [1.0, 2.0, 3.0]}}},
    {"engine": "vina", "box": {"autobox_receptor": False}},
    # The size was dropped and the run docked in a 20 A cube.
    {"engine": "vina", "box": {"size": [30.0, 30.0, 30.0]}},
], ids=["no-box", "empty-box", "disabled-center", "autobox-receptor-false", "size-alone"])
def test_yaml_shapes_that_define_no_box_are_refused(tmp_path, docking):
    with pytest.raises(WorkflowConfigError, match=_REFUSAL):
        _load_yaml(tmp_path, docking)


def test_yaml_explicit_center_and_size_is_accepted(tmp_path):
    cfg = _load_yaml(tmp_path, {"engine": "vina", "box": {
        "center": [1.0, 2.0, 3.0], "size": [30.0, 30.0, 30.0],
    }})
    assert cfg.run_config.box_center == (1.0, 2.0, 3.0)
    assert cfg.run_config.box_size == (30.0, 30.0, 30.0)


# ---------- flags only: a usage error, not a traceback ----------


class _NeverBuilt:
    def __init__(self, *args, **kwargs):
        raise AssertionError("RunEngine must not be built for a refused configuration")


@pytest.mark.parametrize("command", ["run", "dock"])
def test_flags_only_run_and_dock_without_a_box_exit_2(monkeypatch, tmp_path, capsys, command):
    monkeypatch.setattr(cli_module, "RunEngine", _NeverBuilt)
    cli = CLI()
    argv = [command, "-r", "r.pdb", "--ligands", "l.sdf", "-o", str(tmp_path / "out"),
            "--score-threshold", "-6"]
    args = cli.parser.parse_args(argv)
    method = cli._run_dock if command == "dock" else cli._run_run
    with pytest.raises(SystemExit) as exc:
        method(args)
    assert exc.value.code == 2
    assert _REFUSAL in capsys.readouterr().err


# ---------- an explicit box now carries provenance ----------


def test_explicit_box_records_its_provenance():
    box = RunEngine._resolve_box(_config(box_center=(1.0, 2.0, 3.0), box_size=(22.0, 22.0, 22.0)))
    assert box.center == (1.0, 2.0, 3.0)
    assert box.provenance is not None
    assert box.provenance.mode == "explicit"
    assert box.provenance.computed_center == (1.0, 2.0, 3.0)
    assert box.provenance.computed_size == (22.0, 22.0, 22.0)


# ---------- the shipped template that used to reach the fallback ----------


def test_minimal_template_ships_an_explicit_box():
    doc = yaml.safe_load((_TEMPLATES / "workflow_minimal.yaml").read_text())
    box = doc["docking"]["box"]
    assert len(box["center"]) == 3 and len(box["size"]) == 3
