"""
DD-335: `validate-config --quiet` was an advertised flag that did nothing.

`cli/docking.py` declared `--quiet` with the help "Suppress INFO-level log
messages", but `_run_validate_config` emits no log records at all --
every line is `print` -- and never read `args.quiet`. Output was
byte-identical with and without the flag, on both passing and failing
configs.

That is worse than the sixteen commands with no `--quiet`: there the
absence is honest. Here the contract was published and unimplemented.

It now means on this command what it means everywhere else (`cli/
__init__.py` raises the root logger to WARNING): the informational line
goes, warnings and errors stay, the exit code is untouched.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from dock2md.cli import CLI

TEMPLATES = Path(__file__).resolve().parents[2] / "src" / "dock2md" / "templates"
VALID = TEMPLATES / "workflow_minimal.yaml"
# Not a run/md workflow YAML at all, so validate-config correctly refuses
# it -- used here only as a config whose report carries errors.
INVALID = TEMPLATES / "filtering.yaml"


def _validate(config: Path, *extra: str):
    cli = CLI()
    args = cli.parser.parse_args(["validate-config", str(config), *extra])
    return cli._run_validate_config(args)


def test_quiet_suppresses_the_ok_line(capsys):
    assert _validate(VALID, "--quiet") == 0
    assert capsys.readouterr().out == "", "nothing but the exit code"


def test_without_quiet_the_ok_line_is_printed(capsys):
    assert _validate(VALID) == 0
    assert "is a valid" in capsys.readouterr().out


def test_the_flag_actually_changes_something(capsys):
    """The defect itself: output used to be byte-identical."""

    _validate(VALID)
    loud = capsys.readouterr().out
    _validate(VALID, "--quiet")
    quiet = capsys.readouterr().out
    assert loud != quiet


def test_quiet_never_suppresses_errors(capsys):
    assert _validate(INVALID, "--quiet") == 1
    assert "Error:" in capsys.readouterr().out


def test_quiet_does_not_change_the_exit_code(capsys):
    assert _validate(VALID) == _validate(VALID, "--quiet") == 0
    assert _validate(INVALID) == _validate(INVALID, "--quiet") == 1
    capsys.readouterr()
