"""
DD-408 (colab FINDINGS F-32): a lone `--autobox-receptor-ligand` is refused
on both paths, never silently dropped.

`--autobox-receptor-ligand` only means something together with
`--autobox-receptor`. Under `--config` the selector was read only inside
`if cli_autobox_receptor:`, so a lone one vanished and docking used the
receptor-centroid box with exit 0 -- a wrong search box that nothing
reported. The flags-only path already refused the same input, but through
`RunConfig.__post_init__` as a bare ValueError followed by a traceback.

These tests drive the real parser, the real `_run_dock`/`_run_run` and (for
--config) the real `load_workflow_config`; only `RunEngine` is replaced, to
capture the RunConfig it would have run.
"""

from __future__ import annotations

import pytest
import yaml

import dock2md.cli as cli_module
from dock2md.cli import CLI

SELECTOR = "A:E20:604"
# "--autobox-receptor" is a substring of "--autobox-receptor-ligand", so naming both flags
# cannot be asserted flag by flag; this phrase is the refusal's own, and names both.
_REFUSAL = "--autobox-receptor-ligand only chooses which ligand --autobox-receptor boxes around"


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


def _refused(monkeypatch, argv, command, capsys):
    """Run to the refusal: a parser error (SystemExit 2), no engine built."""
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
def test_config_lone_selector_is_refused(monkeypatch, tmp_path, receptor, command, capsys):
    """F-32 as filed: --config plus a lone selector used to exit 0 on the centroid box."""
    argv = _config_argv(command, receptor, tmp_path, None, "--autobox-receptor-ligand", SELECTOR)
    err = _refused(monkeypatch, argv, command, capsys)
    assert _REFUSAL in err


@pytest.mark.parametrize("command", ["dock", "run"])
def test_config_lone_selector_is_refused_even_when_the_yaml_enables_autobox_receptor(
    monkeypatch, tmp_path, receptor, command, capsys,
):
    """A box is never merged across the YAML and the CLI by precedence: the
    selector belongs in the YAML's `docking.box.autobox_receptor.ligand`."""
    argv = _config_argv(command, receptor, tmp_path, {"autobox_receptor": True},
                        "--autobox-receptor-ligand", SELECTOR)
    err = _refused(monkeypatch, argv, command, capsys)
    assert _REFUSAL in err


@pytest.mark.parametrize("command", ["dock", "run"])
def test_flags_only_lone_selector_is_a_clean_refusal(monkeypatch, tmp_path, receptor, command, capsys):
    """Same input, flags-only: a parser error naming both flags, not a bare ValueError."""
    argv = _no_config_argv(command, receptor, tmp_path, "--autobox-receptor-ligand", SELECTOR)
    err = _refused(monkeypatch, argv, command, capsys)
    assert _REFUSAL in err


@pytest.mark.parametrize("command", ["dock", "run"])
def test_flags_only_selector_with_autobox_receptor_is_accepted(monkeypatch, tmp_path, receptor, command):
    argv = _no_config_argv(command, receptor, tmp_path, "--autobox-receptor",
                           "--autobox-receptor-ligand", SELECTOR)
    config = _accepted(monkeypatch, argv, command)
    assert config.autobox_receptor is True
    assert config.autobox_receptor_ligand == SELECTOR


@pytest.mark.parametrize("command", ["dock", "run"])
def test_config_selector_with_autobox_receptor_is_accepted(monkeypatch, tmp_path, receptor, command):
    argv = _config_argv(command, receptor, tmp_path, None,
                        "--autobox-receptor", "--autobox-receptor-ligand", SELECTOR)
    config = _accepted(monkeypatch, argv, command)
    assert config.autobox_receptor is True
    assert config.autobox_receptor_ligand == SELECTOR


@pytest.mark.parametrize("command", ["dock", "run"])
def test_yaml_nested_selector_is_unchanged(monkeypatch, tmp_path, receptor, command):
    """The supported way to name the ligand under --config."""
    argv = _config_argv(command, receptor, tmp_path,
                        {"autobox_receptor": {"enabled": True, "ligand": SELECTOR}})
    config = _accepted(monkeypatch, argv, command)
    assert config.autobox_receptor is True
    assert config.autobox_receptor_ligand == SELECTOR


@pytest.mark.parametrize("command", ["dock", "run"])
def test_no_selector_anywhere_is_unaffected(monkeypatch, tmp_path, receptor, command):
    # DD-464: a box is required, so both routes carry an explicit one.
    for argv in (_no_config_argv(command, receptor, tmp_path, "--box-center", "0", "0", "0"),
                 _config_argv(command, receptor, tmp_path, {"center": [0, 0, 0]})):
        config = _accepted(monkeypatch, argv, command)
        assert config.autobox_receptor_ligand is None
