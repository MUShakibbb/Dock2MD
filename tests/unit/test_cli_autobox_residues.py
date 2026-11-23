"""
F-5 (colab FINDINGS): `--autobox-residues` must actually move the box.

The flag was parsed and forwarded into `cli_overrides`, and the existing
consistency test (test_cli_yaml_consistency.py) checked exactly that --
but nothing consumed it. `dock`/`run` docked in the default box, exited
0, and wrote `autobox_residues: null` into provenance; a nonexistent
residue also exited 0. These tests follow the value past the override
dict to the RESOLVED box, through the real parser, the real `_run_dock`/`_run_run`
entry points, and (for --config) the real `load_workflow_config`.
Only `RunEngine` is replaced, to capture its RunConfig; the box is then
computed by the real `RunEngine._resolve_box`.
"""

from __future__ import annotations

from pathlib import Path

import pytest
import yaml

import dock2md.cli as cli_module
from dock2md.cli import CLI
from dock2md.run_engine import RunEngine

REPO = Path(__file__).resolve().parents[2]


def _atom(serial, name, resname, chain, resseq, x, y, z, element="C"):
    return (
        f"ATOM  {serial:>5} {name:<4} {resname:>3} {chain}{resseq:>4}    "
        f"{x:>8.3f}{y:>8.3f}{z:>8.3f}  1.00  0.00          {element:>2}"
    )


@pytest.fixture
def receptor(tmp_path):
    """Chain A site around the origin; chain B decoys far away, so a
    chain-handling bug inflates the box instead of passing quietly.
    TRP99 exists only in chain A (chainless-resolvable), HIS41 in both."""
    lines = [
        _atom(1, "CA", "HIS", "A", 41, 0.0, 0.0, 0.0),
        _atom(2, "CA", "TRP", "A", 99, 4.0, 0.0, 0.0),
        _atom(3, "CA", "GLU", "A", 166, 0.0, 4.0, 6.0),
        _atom(4, "CA", "HIS", "B", 41, 90.0, 90.0, 90.0),
        _atom(5, "CA", "ALA", "B", 200, 95.0, 95.0, 95.0),
    ]
    path = tmp_path / "receptor.pdb"
    path.write_text("\n".join(lines) + "\nEND\n")
    return path


class _Captured(Exception):
    pass


class _CapturingRunEngine:
    config = None

    def __init__(self, config, workflow=None):
        _CapturingRunEngine.config = config

    def run(self):
        raise _Captured


def _run_cli(monkeypatch, argv):
    """Real parser + real command method; returns the RunConfig it built."""
    _CapturingRunEngine.config = None
    monkeypatch.setattr(cli_module, "RunEngine", _CapturingRunEngine)
    cli = CLI()
    args = cli.parser.parse_args(argv)
    method = cli._run_dock if argv[0] == "dock" else cli._run_run
    with pytest.raises(_Captured):
        method(args)
    return _CapturingRunEngine.config


def _no_config_argv(command, receptor, tmp_path, *extra):
    output = tmp_path / ("poses" if command == "dock" else "out.csv")
    return [command, "-r", str(receptor), "--ligands", "l.sdf", "-o", str(output),
            "--score-threshold", "-6", *extra]


def _config_argv(command, receptor, tmp_path, box, *extra):
    doc = {
        "receptor": str(receptor),
        "ligands": "l.sdf",
        "output": {"interactions_csv": str(tmp_path / "o.csv")},
        "docking": {"engine": "vina", **({"box": box} if box else {})},
    }
    cfg = tmp_path / "wf.yaml"
    cfg.write_text(yaml.safe_dump(doc))
    argv = [command, "--config", str(cfg)]
    if command == "dock":
        argv += ["-o", str(tmp_path / "poses")]
    return argv + list(extra)


_BUILDERS = {
    "no_config": lambda cmd, rec, tmp: _no_config_argv(cmd, rec, tmp),
    "config": lambda cmd, rec, tmp: _config_argv(cmd, rec, tmp, None),
}


@pytest.mark.parametrize("command", ["dock", "run"])
@pytest.mark.parametrize("path", ["no_config", "config"])
def test_flag_moves_the_resolved_box(monkeypatch, tmp_path, receptor, command, path):
    argv = _BUILDERS[path](command, receptor, tmp_path) + [
        "--autobox-residues", "A:41", "A:TRP99", "A:166", "--box-padding", "2",
    ]
    config = _run_cli(monkeypatch, argv)

    assert config.autobox_residues == ("A:41", "A:TRP99", "A:166")
    box = RunEngine._resolve_box(config)
    # Extrema of the three chain-A atoms, not the receptor centroid
    # (which chain B's decoys drag toward ~(38, 38, 40)).
    assert box.center == pytest.approx((2.0, 2.0, 3.0))
    assert box.size == pytest.approx((8.0, 8.0, 10.0))


@pytest.mark.parametrize("command", ["dock", "run"])
@pytest.mark.parametrize("path", ["no_config", "config"])
def test_chainless_selector_resolved_like_the_yaml_key(monkeypatch, tmp_path, receptor, command, path):
    """DD-128A applies to the flag too: TRP99 is unique, so it resolves."""
    argv = _BUILDERS[path](command, receptor, tmp_path) + ["--autobox-residues", "TRP99", "A:41"]
    assert _run_cli(monkeypatch, argv).autobox_residues == ("A:TRP99", "A:41")


@pytest.mark.parametrize("command", ["dock", "run"])
@pytest.mark.parametrize("path", ["no_config", "config"])
@pytest.mark.parametrize("selector", ["HIS41", "41"])
def test_ambiguous_or_bare_selector_refused(monkeypatch, tmp_path, receptor, command, path, selector):
    argv = _BUILDERS[path](command, receptor, tmp_path) + ["--autobox-residues", selector]
    monkeypatch.setattr(cli_module, "RunEngine", _CapturingRunEngine)
    cli = CLI()
    args = cli.parser.parse_args(argv)
    method = cli._run_dock if command == "dock" else cli._run_run
    with pytest.raises(SystemExit):
        method(args)


@pytest.mark.parametrize("command", ["dock", "run"])
@pytest.mark.parametrize("path", ["no_config", "config"])
def test_nonexistent_residue_refused_before_docking(monkeypatch, tmp_path, receptor, command, path, capsys):
    """F-5's B:TRP999 case exited 0. Since DD-353 a chain-qualified residue the
    receptor lacks is refused at config load (exit 2), earlier than the box
    computation that used to be the first place it was caught."""
    argv = _BUILDERS[path](command, receptor, tmp_path) + ["--autobox-residues", "B:TRP999"]
    monkeypatch.setattr(cli_module, "RunEngine", _CapturingRunEngine)
    cli = CLI()
    args = cli.parser.parse_args(argv)
    method = cli._run_dock if command == "dock" else cli._run_run
    with pytest.raises(SystemExit):
        method(args)
    assert "B:TRP999" in capsys.readouterr().err


@pytest.mark.parametrize("command", ["dock", "run"])
def test_yaml_box_plus_flag_is_a_conflict(monkeypatch, tmp_path, receptor, command):
    argv = _config_argv(command, receptor, tmp_path, {"center": [0, 0, 0]},
                        "--autobox-residues", "A:41")
    cli = CLI()
    args = cli.parser.parse_args(argv)
    method = cli._run_dock if command == "dock" else cli._run_run
    with pytest.raises(SystemExit):
        method(args)


@pytest.mark.parametrize("command", ["dock", "run"])
@pytest.mark.parametrize("path", ["no_config", "config"])
def test_flag_plus_another_cli_box_mode_is_refused(monkeypatch, tmp_path, receptor, command, path, capsys):
    """Refused before RunEngine exists. The two paths refuse at different
    layers: --config in the loader, no-config in RunConfig.__post_init__;
    both end as a parser error (exit 2). Since DD-464 the no-config path
    reports the ValueError as a usage error and no longer as a traceback."""
    argv = _BUILDERS[path](command, receptor, tmp_path) + [
        "--autobox-residues", "A:41", "--box-center", "1", "2", "3",
    ]
    _CapturingRunEngine.config = None
    monkeypatch.setattr(cli_module, "RunEngine", _CapturingRunEngine)
    cli = CLI()
    args = cli.parser.parse_args(argv)
    method = cli._run_dock if command == "dock" else cli._run_run
    with pytest.raises(SystemExit) as exc:
        method(args)
    assert exc.value.code == 2
    if path == "no_config":
        err = capsys.readouterr().err
        assert "box_center" in err and "autobox_residues" in err
    assert _CapturingRunEngine.config is None


def test_f5_repro_on_the_shipped_example(monkeypatch, tmp_path):
    """The exact F-5 invocation. The flag's box must equal the YAML
    route's ([22.21, -25.80, -1.98], 23.0 x 18.9 x 18.2), not the
    default box F-5 observed ([22.42, -16.68, -9.30], 20^3)."""
    receptor = REPO / "examples" / "protein-ligand-basic" / "docked_complex.pdb"
    residues = ["A:LEU84", "A:ALA99", "A:VAL111", "A:LEU118", "A:PHE153"]
    config = _run_cli(monkeypatch, _no_config_argv("dock", receptor, tmp_path,
                                                   "--autobox-residues", *residues))
    box = RunEngine._resolve_box(config)
    assert box.center == pytest.approx((22.211, -25.797, -1.9835), abs=1e-3)
    assert box.size == pytest.approx((23.024, 18.914, 18.207), abs=1e-3)
