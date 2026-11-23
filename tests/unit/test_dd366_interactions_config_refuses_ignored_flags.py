"""
test_dd366_interactions_config_refuses_ignored_flags.py

DD-366 (finding F-Y2 of the 0142946 qualification): `interactions --config` read only the YAML plus
`--overwrite`, `--overwrite-manifest` and `--quiet`. `-o`, `--run-manifest`, `--include-hetatm`,
`--pose` and `--engine` were accepted and dropped, so the CSV landed at the YAML's path, not the one on
the command line. They are now refused, naming each flag, before anything runs.
"""

from __future__ import annotations

import pytest

from dock2md.cli import CLI


def _run(monkeypatch, tmp_path, *flags):
    calls = []
    monkeypatch.setattr(
        "dock2md.analysis_workflow_config.load_existing_docking_config",
        lambda path, cli_overrides=None: calls.append(("load", cli_overrides)) or type(
            "W", (), {"interactions_config": object()},
        )(),
    )
    monkeypatch.setattr(
        "dock2md.cli.analysis.InteractionsEngine",
        lambda config, workflow=None: type("E", (), {"run": lambda self: calls.append(("run",))})(),
    )
    cli = CLI()
    argv = ["interactions", "--config", str(tmp_path / "wf.yaml"), *flags]
    args = cli.parser.parse_args(argv)
    args.raw_argv = argv  # what `CLI.parse` records
    return cli, args, calls


@pytest.mark.parametrize("flags, named", [
    (("-o", "elsewhere.csv"), "--output"),
    (("--run-manifest", "m.json"), "--run-manifest"),
    (("--include-hetatm",), "--include-hetatm"),
    (("--pose", "1-3"), "--pose"),
    (("--engine", "smina"), "--engine"),
])
def test_a_flag_the_config_path_does_not_read_is_refused(monkeypatch, tmp_path, capsys, flags, named):
    cli, args, calls = _run(monkeypatch, tmp_path, *flags)
    with pytest.raises(SystemExit) as exc:
        cli._run_interactions_config(args)
    assert exc.value.code == 2
    assert named in capsys.readouterr().err
    assert calls == []  # refused before the YAML was loaded or anything ran


def test_every_ignored_flag_is_named_in_one_message(monkeypatch, tmp_path, capsys):
    cli, args, _ = _run(monkeypatch, tmp_path, "-o", "x.csv", "--pose", "2", "--engine", "gnina")
    with pytest.raises(SystemExit):
        cli._run_interactions_config(args)
    err = capsys.readouterr().err
    assert all(flag in err for flag in ("--output", "--pose", "--engine"))


@pytest.mark.parametrize("flags", [(), ("--overwrite",), ("--quiet",), ("--overwrite-manifest",)])
def test_the_honoured_flags_and_a_bare_config_still_run(monkeypatch, tmp_path, flags):
    cli, args, calls = _run(monkeypatch, tmp_path, *flags)
    assert cli._run_interactions_config(args) == 0
    assert [c[0] for c in calls] == ["load", "run"]


@pytest.mark.parametrize("flags, named", [
    (("--engine", "vina"), "--engine"),
    (("--pose", "1"), "--pose"),
    (("--mode", "md"), "--mode"),
    (("--gnina-score", "cnnscore"), "--gnina-score"),
])
def test_a_flag_given_with_the_parsers_default_value_is_refused_too(monkeypatch, tmp_path, capsys, flags, named):
    """The config path reads the YAML, not the parser defaults, so `--engine vina` over a YAML that says
    `engine: gnina` is ignored all the same; presence, not difference, is what counts."""
    cli, args, calls = _run(monkeypatch, tmp_path, *flags)
    with pytest.raises(SystemExit):
        cli._run_interactions_config(args)
    assert named in capsys.readouterr().err
    assert calls == []
