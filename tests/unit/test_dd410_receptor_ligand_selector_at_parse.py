"""
DD-410: `--autobox-receptor-ligand` is checked when the command line is READ,
on the flags-only path as well as under `--config`.

DD-295 made the `--config` loader refuse a malformed selector (`A:SB2`) at
load, so `validate-config` could not certify a value that was guaranteed to
crash the run. The flags-only path of `dock`/`run` never called that check:
a malformed selector got through argument parsing and failed inside the
engine (exit 1, after the receptor was read). An empty or blank selector was
not checked on either path: `--autobox-receptor --autobox-receptor-ligand ""`
passed the loader (the grammar check only reads colon-delimited tokens) and
failed at run time with the YAML key's name for a CLI flag.

Real parser, real `_run_dock`/`_run_run`, real `load_workflow_config`; only
`RunEngine` is replaced, to capture the RunConfig it would have run.
"""

from __future__ import annotations

import pytest
import yaml

import dock2md.cli as cli_module
from dock2md.cli import CLI


def _atom(serial, name, resname, chain, resseq, x, y, z, element="C"):
    return (
        f"ATOM  {serial:>5} {name:<4} {resname:>3} {chain}{resseq:>4}    "
        f"{x:>8.3f}{y:>8.3f}{z:>8.3f}  1.00  0.00          {element:>2}"
    )


@pytest.fixture
def receptor(tmp_path):
    path = tmp_path / "receptor.pdb"
    path.write_text(
        "\n".join([_atom(1, "CA", "HIS", "A", 41, 0.0, 0.0, 0.0),
                   _atom(2, "CA", "TRP", "A", 99, 4.0, 0.0, 0.0)]) + "\nEND\n"
    )
    return path


class _Captured(Exception):
    pass


class _CapturingRunEngine:
    config = None

    def __init__(self, config, workflow=None):
        _CapturingRunEngine.config = config

    def run(self):
        raise _Captured


def _method(cli, command):
    return cli._run_dock if command == "dock" else cli._run_run


def _no_config_argv(command, receptor, tmp_path, *extra):
    output = tmp_path / ("poses" if command == "dock" else "out.csv")
    return [command, "-r", str(receptor), "--ligands", "l.sdf", "-o", str(output),
            "--score-threshold", "-6", *extra]


def _config_argv(command, receptor, tmp_path, *extra):
    doc = {
        "receptor": str(receptor),
        "ligands": "l.sdf",
        "output": {"interactions_csv": str(tmp_path / "o.csv")},
        "docking": {"engine": "vina"},
    }
    cfg = tmp_path / "wf.yaml"
    cfg.write_text(yaml.safe_dump(doc))
    argv = [command, "--config", str(cfg)]
    if command == "dock":
        argv += ["-o", str(tmp_path / "poses")]
    return argv + list(extra)


_BUILDERS = {"no_config": _no_config_argv, "config": _config_argv}


def _refused(monkeypatch, argv, command, capsys):
    """Refused at parse/load: a parser error (exit 2), and no engine built."""
    _CapturingRunEngine.config = None
    monkeypatch.setattr(cli_module, "RunEngine", _CapturingRunEngine)
    cli = CLI()
    args = cli.parser.parse_args(argv)
    with pytest.raises(SystemExit) as exc:
        _method(cli, command)(args)
    assert exc.value.code == 2
    assert _CapturingRunEngine.config is None
    return capsys.readouterr().err


def _accepted(monkeypatch, argv, command):
    _CapturingRunEngine.config = None
    monkeypatch.setattr(cli_module, "RunEngine", _CapturingRunEngine)
    cli = CLI()
    args = cli.parser.parse_args(argv)
    with pytest.raises(_Captured):
        _method(cli, command)(args)
    return _CapturingRunEngine.config


@pytest.mark.parametrize("command", ["dock", "run"])
@pytest.mark.parametrize("path", ["no_config", "config"])
@pytest.mark.parametrize("selector", ["", "   "])
def test_empty_selector_is_refused_when_read(monkeypatch, tmp_path, receptor, command, path, selector, capsys):
    argv = _BUILDERS[path](command, receptor, tmp_path,
                           "--autobox-receptor", "--autobox-receptor-ligand", selector)
    err = _refused(monkeypatch, argv, command, capsys)
    assert "non-empty" in err
    # The flag is named, not the YAML key the old run-time message used.
    assert "--autobox-receptor-ligand" in err


@pytest.mark.parametrize("command", ["dock", "run"])
@pytest.mark.parametrize("path", ["no_config", "config"])
def test_malformed_qualified_selector_is_refused_when_read(monkeypatch, tmp_path, receptor, command, path, capsys):
    """`A:SB2` is chain-and-name with no residue number. --config refused it already (DD-295);
    flags-only reached the engine, which refused it with exit 1."""
    argv = _BUILDERS[path](command, receptor, tmp_path,
                           "--autobox-receptor", "--autobox-receptor-ligand", "A:SB2")
    err = _refused(monkeypatch, argv, command, capsys)
    assert "SB2" in err and "not an integer" in err


@pytest.mark.parametrize("command", ["dock", "run"])
@pytest.mark.parametrize("path", ["no_config", "config"])
@pytest.mark.parametrize("selector", ["A:E20:604", "E20:604", "E20"])
def test_well_formed_selectors_are_unchanged(monkeypatch, tmp_path, receptor, command, path, selector):
    """The chain-qualified, chainless-qualified and bare-name forms all still reach the engine."""
    argv = _BUILDERS[path](command, receptor, tmp_path,
                           "--autobox-receptor", "--autobox-receptor-ligand", selector)
    config = _accepted(monkeypatch, argv, command)
    assert config.autobox_receptor is True
    assert config.autobox_receptor_ligand == selector


@pytest.mark.parametrize("command", ["dock", "run"])
def test_no_selector_is_unaffected(monkeypatch, tmp_path, receptor, command):
    for path in ("no_config", "config"):
        argv = _BUILDERS[path](command, receptor, tmp_path, "--autobox-receptor")
        config = _accepted(monkeypatch, argv, command)
        assert config.autobox_receptor is True
        assert config.autobox_receptor_ligand is None
