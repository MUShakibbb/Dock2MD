"""
Pre-0.5.0 Lane 2, Q3: non-breaking flag aliases, `dock --resume`, and a help string on every option.

The same quantity was spelled differently across commands (`--score-threshold`
on `dock`/`run`, `--score-cutoff` on `interactions`/`screen`; `--padding` on
`box`, `--box-padding` elsewhere; `--out` on `md plot`, `--out-dir` on `chembl
retrieve`, `-o/--output` everywhere else; `--cpu` on `validate-docking`,
`--threads` on `md`). Each spelling stays; the other one is added as an
alias on the same `dest`, so no script breaks and no new behaviour exists to
validate beyond "the two spellings parse to the same value".

`dock` also gains `--resume`, which `run` always had: `dock` shares `run`'s
engine, checkpoint and resume machinery (DD-494), so the missing flag meant a
`dock --config` run could only resume through the YAML.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import pytest
import yaml

import dock2md.cli as cli_module
from dock2md.cli import CLI


@pytest.fixture(scope="module")
def parser() -> argparse.ArgumentParser:
    return CLI().parser


def _subparsers(parser: argparse.ArgumentParser, path=()):
    """Every (command path, subparser) in the tree, depth first."""

    for action in parser._actions:
        if isinstance(action, argparse._SubParsersAction):
            for name, sub in action.choices.items():
                yield (*path, name), sub
                yield from _subparsers(sub, (*path, name))


def _option_actions(parser: argparse.ArgumentParser):
    for action in parser._actions:
        if action.option_strings and not isinstance(action, argparse._HelpAction):
            yield action


# ---------------------------------------------------------------------------
# Aliases: both spellings, same dest, same value
# ---------------------------------------------------------------------------

SCREEN_REQUIRED = [
    "-r", "r.pdb", "-d", "d", "--reference-id", "X", "--reference-pose", "1", "-o", "out.csv",
]

ALIASES = [
    # (command, argv prefix, spelling A, spelling B, dest, value as typed, parsed value)
    ("dock", ["dock"], "--score-threshold", "--score-cutoff", "score_threshold", "-5.5", -5.5),
    ("run", ["run"], "--score-threshold", "--score-cutoff", "score_threshold", "-5.5", -5.5),
    ("interactions", ["interactions"], "--score-cutoff", "--score-threshold", "score_cutoff", "-5.5", -5.5),
    ("screen", ["screen", *SCREEN_REQUIRED], "--score-cutoff", "--score-threshold", "score_cutoff", "-5.5", -5.5),
    ("box", ["box", "--complex", "c.pdb"], "--padding", "--box-padding", "padding", "3.5", 3.5),
    ("md plot -o", ["md", "plot"], "--out", "--output", "out", "d", Path("d")),
    ("md plot --out/-o", ["md", "plot"], "--out", "-o", "out", "d", Path("d")),
    ("chembl retrieve", ["chembl", "retrieve", "c.yaml"], "--out-dir", "--output", "out_dir", "d", Path("d")),
    ("chembl retrieve -o", ["chembl", "retrieve", "c.yaml"], "--out-dir", "-o", "out_dir", "d", Path("d")),
    ("validate-docking", ["validate-docking"], "--cpu", "--threads", "cpu", "3", 3),
]


@pytest.mark.parametrize(
    "label,prefix,spelling_a,spelling_b,dest,typed,expected", ALIASES, ids=[a[0] for a in ALIASES],
)
def test_both_spellings_set_the_same_dest(parser, label, prefix, spelling_a, spelling_b, dest, typed, expected):
    first = parser.parse_args([*prefix, spelling_a, typed])
    second = parser.parse_args([*prefix, spelling_b, typed])

    assert getattr(first, dest) == getattr(second, dest) == expected


@pytest.mark.parametrize(
    "command_path,flags",
    [
        (("dock",), {"--score-threshold", "--score-cutoff"}),
        (("run",), {"--score-threshold", "--score-cutoff"}),
        (("interactions",), {"--score-cutoff", "--score-threshold"}),
        (("screen",), {"--score-cutoff", "--score-threshold"}),
        (("box",), {"--padding", "--box-padding"}),
        (("md", "plot"), {"-o", "--output", "--out"}),
        (("chembl", "retrieve"), {"-o", "--output", "--out-dir"}),
        (("validate-docking",), {"--cpu", "--threads"}),
    ],
)
def test_each_alias_pair_is_one_action_not_two(parser, command_path, flags):
    """An alias is another option string on the SAME action. Two actions would let both be given."""

    subparser = dict(_subparsers(parser))[command_path]
    owners = {id(action) for action in _option_actions(subparser) if flags & set(action.option_strings)}

    assert len(owners) == 1


def test_the_old_spellings_still_exist_with_their_old_meaning(parser):
    """Aliases are additions: nothing that parsed before parses differently."""

    assert parser.parse_args(["dock", "--score-threshold", "-3"]).score_threshold == -3.0
    assert parser.parse_args(["interactions", "--score-cutoff", "-3"]).score_cutoff == -3.0
    assert parser.parse_args(["box", "--complex", "c.pdb", "--padding", "2"]).padding == 2.0
    assert parser.parse_args(["md", "plot", "--out", "d"]).out == Path("d")
    assert parser.parse_args(["chembl", "retrieve", "c.yaml", "--out-dir", "d"]).out_dir == Path("d")
    assert parser.parse_args(["validate-docking", "--cpu", "2"]).cpu == 2


def test_aliases_did_not_collide_with_another_option_on_any_parser(parser):
    """argparse refuses a duplicate option string at definition time; this pins that the tree still builds
    and that no option string is claimed by two actions of one parser."""

    for command_path, subparser in _subparsers(parser):
        seen: dict[str, str] = {}
        for action in _option_actions(subparser):
            for option in action.option_strings:
                assert option not in seen, (command_path, option, seen[option], action.dest)
                seen[option] = action.dest


def test_no_exact_option_string_is_swallowed_by_a_longer_alias(parser):
    """`--out` must stay `--out` on `md plot` even though `--output` shares its prefix: argparse takes an
    exact match before it considers abbreviations."""

    subparser = dict(_subparsers(parser))[("md", "plot")]
    assert subparser.parse_args(["--out", "a"]).out == Path("a")
    assert subparser.parse_args(["--output", "b"]).out == Path("b")
    box = dict(_subparsers(parser))[("box",)]
    assert box.parse_args(["--complex", "c.pdb", "--padding", "1"]).padding == 1.0
    assert box.parse_args(["--complex", "c.pdb", "--box-padding", "2"]).padding == 2.0


def test_reference_ligand_flags_are_not_aliased_to_each_other(parser):
    """`--ligand`, `--reference-ligand`, `--ligand-reference` and `--crystal-ligand` play different roles."""

    subparsers = dict(_subparsers(parser))
    vd = {o for a in _option_actions(subparsers[("validate-docking",)]) for o in a.option_strings}
    assert {"--crystal-ligand", "--reference-ligand"} <= vd
    for name in ("--crystal-ligand", "--reference-ligand"):
        owners = [a for a in _option_actions(subparsers[("validate-docking",)]) if name in a.option_strings]
        assert len(owners) == 1 and owners[0].option_strings == [name]
    dock = [a for a in _option_actions(subparsers[("dock",)]) if "--ligand-reference" in a.option_strings]
    assert len(dock) == 1 and dock[0].option_strings == ["--ligand-reference"]
    build = [a for a in _option_actions(subparsers[("build",)]) if "--ligand" in a.option_strings]
    assert len(build) == 1 and build[0].option_strings == ["-l", "--ligand"]


# ---------------------------------------------------------------------------
# Every option has a help string
# ---------------------------------------------------------------------------


def test_every_option_of_every_command_has_a_help_string(parser):
    missing = [
        (" ".join(path), action.option_strings or [action.dest])
        for path, subparser in _subparsers(parser)
        for action in subparser._actions
        if not isinstance(action, (argparse._HelpAction, argparse._SubParsersAction)) and not action.help
    ]

    assert missing == []


@pytest.mark.parametrize(
    "command,option",
    [
        ("build", "--receptor"), ("build", "--pose"), ("build", "--output"),
        ("batch", "--pose"), ("batch", "--output"),
        ("screen", "--receptor"), ("screen", "--pose"),
    ],
)
def test_the_seven_options_that_had_no_help_now_say_what_they_take(parser, command, option):
    subparser = dict(_subparsers(parser))[(command,)]
    action = next(a for a in _option_actions(subparser) if option in a.option_strings)

    assert action.help and len(action.help.split()) >= 4
    if option == "--pose":
        assert "1-based" in action.help


# ---------------------------------------------------------------------------
# dock --resume
# ---------------------------------------------------------------------------


class _Captured(Exception):
    pass


class _CapturingRunEngine:
    config = None

    def __init__(self, config, workflow=None):
        _CapturingRunEngine.config = config

    def run(self):
        raise _Captured


def _run_dock(monkeypatch, argv):
    """Real parser, real `_run_dock`; returns the RunConfig it would have handed to RunEngine."""

    _CapturingRunEngine.config = None
    monkeypatch.setattr(cli_module, "RunEngine", _CapturingRunEngine)
    cli = CLI()
    args = cli.parser.parse_args(argv)
    with pytest.raises(_Captured):
        cli._run_dock(args)
    return _CapturingRunEngine.config


@pytest.fixture
def receptor(tmp_path):
    path = tmp_path / "receptor.pdb"
    path.write_text("ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00  0.00           C\nEND\n")
    return path


def _flags_argv(receptor, tmp_path, *extra):
    return [
        "dock", "-r", str(receptor), "--ligands", "l.sdf", "-o", str(tmp_path / "poses"),
        "--score-threshold", "-6", "--box-center", "0", "0", "0", "--box-size", "20", "20", "20", *extra,
    ]


def _config_argv(receptor, tmp_path, *extra, yaml_resume=None):
    document = {
        "receptor": str(receptor),
        "ligands": "l.sdf",
        "output": {"interactions_csv": str(tmp_path / "o.csv")},
        "docking": {"engine": "vina", "box": {"center": [0.0, 0.0, 0.0], "size": [20.0, 20.0, 20.0]}},
    }
    if yaml_resume is not None:
        document["execution"] = {"resume": yaml_resume}
    config = tmp_path / "wf.yaml"
    config.write_text(yaml.safe_dump(document))
    return ["dock", "--config", str(config), "-o", str(tmp_path / "poses"), *extra]


@pytest.mark.parametrize("mode", ["never", "always", "auto"])
def test_dock_resume_mode_reaches_the_run_config_flags_only(monkeypatch, tmp_path, receptor, mode):
    config = _run_dock(monkeypatch, _flags_argv(receptor, tmp_path, "--resume", mode))

    assert config.resume == mode


@pytest.mark.parametrize("mode", ["never", "always", "auto"])
def test_dock_resume_mode_reaches_the_run_config_with_config(monkeypatch, tmp_path, receptor, mode):
    config = _run_dock(monkeypatch, _config_argv(receptor, tmp_path, "--resume", mode))

    assert config.resume == mode


def test_bare_dock_resume_means_always(monkeypatch, tmp_path, receptor):
    assert _run_dock(monkeypatch, _flags_argv(receptor, tmp_path, "--resume")).resume == "always"
    assert _run_dock(monkeypatch, _config_argv(receptor, tmp_path, "--resume")).resume == "always"


def test_omitted_dock_resume_is_auto_without_a_yaml(monkeypatch, tmp_path, receptor):
    assert _run_dock(monkeypatch, _flags_argv(receptor, tmp_path)).resume == "auto"
    assert _run_dock(monkeypatch, _config_argv(receptor, tmp_path)).resume == "auto"


def test_omitted_flag_leaves_the_yaml_resume_alone_and_a_given_flag_wins(monkeypatch, tmp_path, receptor):
    """CLI beats YAML (DD-133); an omitted flag never overrides it."""

    assert _run_dock(monkeypatch, _config_argv(receptor, tmp_path, yaml_resume="never")).resume == "never"
    assert _run_dock(
        monkeypatch, _config_argv(receptor, tmp_path, "--resume", "always", yaml_resume="never"),
    ).resume == "always"


def test_dock_resume_rejects_an_unknown_mode(parser):
    with pytest.raises(SystemExit):
        parser.parse_args(["dock", "--resume", "sometimes"])


def test_dock_resume_has_the_same_choices_as_run(parser):
    subparsers = dict(_subparsers(parser))

    def resume_action(command):
        return next(a for a in _option_actions(subparsers[(command,)]) if "--resume" in a.option_strings)

    assert resume_action("dock").choices == resume_action("run").choices
    assert resume_action("dock").const == resume_action("run").const == "always"
    assert resume_action("dock").nargs == resume_action("run").nargs == "?"
