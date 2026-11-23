"""
DD-338: `--quiet` for `md run` and `md prepare`.

These two were the only commands in the package with no `--quiet`, which
is exactly backwards: they are the longest-running and most verbose, and
the ones a user tees to a file for a multi-day job. (`doctor`, `init` and
the other flagless commands print a short fixed report and have no need
of one -- their absence is correct, and this does not change them.)

The stage lines are `print`, deliberately (see `progress.py`'s docstring),
so `cli/__init__.py`'s root-logger switch cannot reach them and they need
their own gate. It lives in `progress.py` rather than in the two
orchestrators that build every `StageProgress`, because those are frozen
infrastructure and this is a purely presentational change.
"""

from __future__ import annotations

import io

import pytest

from dock2md.cli import CLI
from dock2md import progress
from dock2md.progress import StageProgress, is_quiet, set_quiet


@pytest.fixture(autouse=True)
def _restore_quiet():
    """`_QUIET` is process-wide."""

    previous = is_quiet()
    yield
    set_quiet(previous)


@pytest.mark.parametrize("command", ["run", "prepare"])
def test_the_flag_exists(command):
    """The gap itself: neither command had `--quiet`."""

    cli = CLI()
    args = cli.parser.parse_args(["md", command, "--quiet", "some.yaml"])
    assert args.quiet is True


@pytest.mark.parametrize("command", ["run", "prepare"])
def test_the_flag_defaults_off(command):
    cli = CLI()
    args = cli.parser.parse_args(["md", command, "some.yaml"])
    assert args.quiet is False


def test_stage_lines_are_printed_by_default():
    set_quiet(False)
    stream = io.StringIO()
    with StageProgress("[1/2] Doing a thing", stream=stream):
        pass
    text = stream.getvalue()
    assert "[1/2] Doing a thing..." in text
    assert "done" in text


def test_stage_lines_are_silenced_when_quiet():
    set_quiet(True)
    stream = io.StringIO()
    with StageProgress("[1/2] Doing a thing", stream=stream):
        pass
    assert stream.getvalue() == ""


def test_a_failing_stage_is_also_silenced_but_still_propagates():
    """`--quiet` withholds the announcement, never the failure: the
    exception still leaves the context manager, so the command still
    fails and `main()` still reports it."""

    set_quiet(True)
    stream = io.StringIO()
    with pytest.raises(RuntimeError):
        with StageProgress("[1/2] Doing a thing", stream=stream):
            raise RuntimeError("boom")
    assert stream.getvalue() == ""


def test_timing_is_still_measured_while_quiet():
    """Nothing downstream that reads a stage's elapsed time changes
    behaviour with the flag set."""

    set_quiet(True)
    stream = io.StringIO()
    with StageProgress("[1/1] thing", stream=stream) as stage:
        pass
    assert stage._start is not None


@pytest.mark.parametrize("command", ["run", "prepare"])
def test_the_handler_actually_applies_the_flag(monkeypatch, tmp_path, command):
    """
    Pins the wiring, not just the flag and the gate. A review found that
    deleting both `set_quiet(...)` calls in `cli/md.py` left every other
    test in this file green: the flag existed, the gate worked, and
    nothing connected them.

    The handler is driven only as far as the `set_quiet` call; it is
    expected to fail immediately afterwards on the nonexistent config,
    which is enough and keeps this a unit test.
    """

    set_quiet(False)
    cli = CLI()
    missing = tmp_path / "nope.yaml"
    args = cli.parser.parse_args(["md", command, "--quiet", str(missing)])

    handler = cli._run_md_run if command == "run" else cli._run_md_prepare
    try:
        handler(args)
    except BaseException:
        # A missing config, a parser.error SystemExit -- either is fine.
        pass

    assert is_quiet() is True, "the handler never called set_quiet()"


@pytest.mark.parametrize("command", ["run", "prepare"])
def test_the_handler_clears_the_flag_when_not_given(monkeypatch, tmp_path, command):
    """The switch is process-wide, so a later non-quiet run must reset it
    rather than inherit an earlier invocation's silence."""

    set_quiet(True)
    cli = CLI()
    args = cli.parser.parse_args(["md", command, str(tmp_path / "nope.yaml")])

    handler = cli._run_md_run if command == "run" else cli._run_md_prepare
    try:
        handler(args)
    except BaseException:
        pass

    assert is_quiet() is False


def test_set_quiet_round_trips():
    set_quiet(True)
    assert is_quiet() is True
    set_quiet(False)
    assert is_quiet() is False
    assert progress._QUIET is False
