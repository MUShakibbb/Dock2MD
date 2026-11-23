"""
DD-462 (issue #484): the CLI tells a typed Dock2MD error from an unexpected
one with one machine-readable stderr line, without changing exit codes.

What is pinned: exit codes stay 1 / 130 (scripts test for them), the marker
is a single `DOCK2MD_OUTCOME:` line on stderr, `typed_error` carries the
exception class so a tally can tell a refusal from an input fault, and
`unexpected_error` marks a crash. A successful run prints no marker.
"""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import pytest

from dock2md import cli
from dock2md.exceptions import Dock2MDError


class _Refusal(Dock2MDError):
    pass


def _markers(text: str) -> list[str]:
    return [line for line in text.splitlines() if line.startswith("DOCK2MD_OUTCOME:")]


def test_typed_error_keeps_exit_1_and_names_its_class(monkeypatch, capsys):
    def boom():
        raise _Refusal("a refusal")

    monkeypatch.setattr(cli, "run", boom)
    assert cli.main() == 1
    assert _markers(capsys.readouterr().err) == ["DOCK2MD_OUTCOME: typed_error _Refusal"]


def test_unexpected_error_keeps_exit_1_and_is_marked_as_a_crash(monkeypatch, capsys):
    def boom():
        raise ZeroDivisionError("a bug")

    monkeypatch.setattr(cli, "run", boom)
    assert cli.main() == 1
    assert _markers(capsys.readouterr().err) == [
        "DOCK2MD_OUTCOME: unexpected_error ZeroDivisionError"
    ]


def test_interrupt_keeps_exit_130_and_is_marked(monkeypatch, capsys):
    def boom():
        raise KeyboardInterrupt

    monkeypatch.setattr(cli, "run", boom)
    assert cli.main() == 130
    assert _markers(capsys.readouterr().err) == ["DOCK2MD_OUTCOME: interrupted"]


def test_success_prints_no_marker(monkeypatch, capsys):
    monkeypatch.setattr(cli, "run", lambda: 0)
    assert cli.main() == 0
    assert _markers(capsys.readouterr().err) == []


def test_a_handler_that_returns_nonzero_without_raising_is_marked(monkeypatch, capsys):
    monkeypatch.setattr(cli, "run", lambda: 1)
    assert cli.main() == 1
    assert _markers(capsys.readouterr().err) == ["DOCK2MD_OUTCOME: reported_failure exit_code=1"]


def test_argparse_style_exit_is_marked_and_still_exits_with_its_code(monkeypatch, capsys):
    def usage_error():
        raise SystemExit(2)

    monkeypatch.setattr(cli, "run", usage_error)
    with pytest.raises(SystemExit) as excinfo:
        cli.main()
    assert excinfo.value.code == 2
    assert _markers(capsys.readouterr().err) == ["DOCK2MD_OUTCOME: exit_requested exit_code=2"]


def test_exit_zero_from_help_prints_no_marker(monkeypatch, capsys):
    def help_exit():
        raise SystemExit(0)

    monkeypatch.setattr(cli, "run", help_exit)
    with pytest.raises(SystemExit) as excinfo:
        cli.main()
    assert excinfo.value.code == 0
    assert _markers(capsys.readouterr().err) == []


def test_marker_agrees_with_the_log_text_rule_the_validation_tallies_used(monkeypatch, capsys, caplog):
    """
    Every earlier failure tally (validation/run_population_c.py,
    rerun_population_b_*) split typed from unexpected failures by log text:
    'Dock2MD failed' WITHOUT a traceback is typed; WITH 'Traceback' it is
    unexpected. The marker must say the same thing for the same exception,
    so counts made from log text and counts made from the marker agree.
    """
    def typed():
        raise _Refusal("typed")

    def unexpected():
        raise ZeroDivisionError("bug")

    for raiser, marker_kind, has_traceback in (
        (typed, "typed_error", False),
        (unexpected, "unexpected_error", True),
    ):
        caplog.clear()
        monkeypatch.setattr(cli, "run", raiser)
        assert cli.main() == 1
        marker = _markers(capsys.readouterr().err)
        assert len(marker) == 1 and marker[0].split()[1] == marker_kind
        log_text = "\n".join(
            r.getMessage() + ("\nTraceback (most recent call last)" if r.exc_info else "")
            for r in caplog.records
        )
        assert "Dock2MD failed" in log_text
        assert ("Traceback (most recent call last)" in log_text) is has_traceback


def _run_cli(*args: str) -> subprocess.CompletedProcess:
    return subprocess.run(
        [sys.executable, "-m", "dock2md", *args],
        capture_output=True, text=True, timeout=120,
    )


def test_real_usage_error_exits_2_with_one_marker():
    done = _run_cli("build", "--no-such-flag")
    assert done.returncode == 2
    assert _markers(done.stderr) == ["DOCK2MD_OUTCOME: exit_requested exit_code=2"]


def test_real_no_command_returns_1_with_one_marker():
    done = _run_cli()
    assert done.returncode == 1
    assert _markers(done.stderr) == ["DOCK2MD_OUTCOME: reported_failure exit_code=1"]


def test_real_help_and_version_print_no_marker():
    for flags in (["--help"], ["build", "--help"]):
        done = _run_cli(*flags)
        assert done.returncode == 0
        assert _markers(done.stderr) == []


def test_a_real_command_with_a_missing_reference_is_a_typed_error(tmp_path: Path):
    """The #480 scenario end to end, as a subprocess: exit 1 plus the marker."""
    complex_pdb = tmp_path / "complex.pdb"
    complex_pdb.write_text(
        "HETATM    1  C1  LIG A   1       0.000   0.000   0.000  1.00  0.00           C\nEND\n",
        encoding="utf-8",
    )
    done = subprocess.run(
        [
            sys.executable, "-m", "dock2md", "reconstruct-ligand",
            "-c", str(complex_pdb), "-l", str(tmp_path / "missing.sdf"),
            "-o", str(tmp_path / "out.sdf"),
        ],
        capture_output=True, text=True, timeout=120,
    )
    assert done.returncode == 1
    assert _markers(done.stderr) == ["DOCK2MD_OUTCOME: typed_error LigandDetectionError"]
    assert "Traceback" not in done.stderr
