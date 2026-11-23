"""
Review of 2026-11-12, finding F4: `run`/`dock` exit 0 unless EVERY compound failed (DD-372), so a run
in which some compounds failed, or in which the score gate removed them all, looked like a clean
success to a script; the only trace was WARNING lines and `failed` rows in the summary CSV.

Decision (the default is unchanged): without `--strict` a partial failure still exits 0 but ends
with one WARNING that names the counts and the flag; with `--strict` it exits 1 (the same code as a
total failure; DD-462 rejected a new code), also when no compound passed the gate or none was found.
A resumed run is not judged. Command line only, deliberately not a YAML key.

Pattern: `test_dd372_run_exit_code_when_all_fail.py`, whose helpers are reused.
"""

from __future__ import annotations

import importlib.util
import logging
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest

from dock2md.exceptions import DockingRunnerError
from dock2md.run_engine import RunEngine
from dock2md.run_engine.coordinator import report_partial_failure

_spec = importlib.util.spec_from_file_location(
    "dd372_helpers", Path(__file__).with_name("test_dd372_run_exit_code_when_all_fail.py"),
)
dd372 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(dd372)


@pytest.fixture(autouse=True)
def _skip_box_receptor_overlap_check(monkeypatch):
    monkeypatch.setattr("dock2md.run_engine.coordinator.require_box_encloses_receptor", lambda *a, **k: 0)


def _writer(summarized, succeeded, gated=0):
    return SimpleNamespace(
        summarized=summarized, succeeded=succeeded, gated=gated, summary_path=Path("out.summary.csv"),
    )


# ---- the decision, on tallies -----------------------------------------------------------------


@pytest.mark.parametrize("writer, strict, outcome", [
    (_writer(4, 4), False, "silent"),
    (_writer(4, 4), True, "silent"),
    (_writer(4, 3), False, "warn"),
    (_writer(4, 3), True, "error"),
    (_writer(4, 4, gated=4), False, "silent"),
    (_writer(4, 4, gated=4), True, "error"),       # none passed the gate
    (_writer(4, 4, gated=3), True, "silent"),      # one passed
    (_writer(0, 0), False, "silent"),
    (_writer(0, 0), True, "error"),                # nothing was processed
])
def test_the_outcome_follows_the_tallies_and_the_flag(writer, strict, outcome, caplog):
    caplog.set_level(logging.WARNING)
    if outcome == "error":
        with pytest.raises(DockingRunnerError, match="--strict"):
            report_partial_failure(writer, strict=strict, resuming=False)
        return
    report_partial_failure(writer, strict=strict, resuming=False)
    warned = [r for r in caplog.records if "--strict" in r.getMessage()]
    assert bool(warned) is (outcome == "warn")


def test_a_resumed_run_is_judged_on_nothing():
    report_partial_failure(_writer(4, 0), strict=True, resuming=True)


def test_the_error_names_the_counts_and_the_summary_file():
    with pytest.raises(DockingRunnerError, match=r"1 of 4 processed compound\(s\) failed.*out\.summary\.csv"):
        report_partial_failure(_writer(4, 3), strict=True, resuming=False)


# ---- through a real RunEngine ----------------------------------------------------------------


def test_partial_failure_without_strict_exits_normally_with_one_warning(monkeypatch, tmp_path, caplog):
    caplog.set_level(logging.WARNING)
    dd372._fake_run(monkeypatch, tmp_path, {"A": "fail", "B": "gated"})
    RunEngine(dd372._config(tmp_path)).run()
    assert [r for r in caplog.records if "pass --strict" in r.getMessage()]


def test_partial_failure_with_strict_is_an_error_after_writing_every_output(monkeypatch, tmp_path):
    dd372._fake_run(monkeypatch, tmp_path, {"A": "fail", "B": "gated"})
    config = dd372._config(tmp_path)
    config.strict = True
    with pytest.raises(DockingRunnerError, match=r"--strict: 1 of 2 processed compound\(s\) failed"):
        RunEngine(config).run()
    assert (tmp_path / "out.summary.csv").read_text().count(",failed,") == 1


def test_everything_gated_with_strict_is_an_error_without_it_is_not(monkeypatch, tmp_path):
    dd372._fake_run(monkeypatch, tmp_path, {"A": "gated", "B": "gated"})
    RunEngine(dd372._config(tmp_path)).run()
    config = dd372._config(tmp_path)
    config.strict = True
    with pytest.raises(DockingRunnerError, match="none of the 2 processed compound"):
        RunEngine(config).run()


# ---- the command line ---------------------------------------------------------------------


@pytest.mark.parametrize("command", ["run", "dock"])
def test_the_flag_exists_on_run_and_dock_and_says_what_it_does(command):
    result = subprocess.run(
        [sys.executable, "-m", "dock2md", command, "--help"], capture_output=True, text=True, timeout=120,
    )
    assert result.returncode == 0
    assert "--strict" in result.stdout and "Exit 1 when any compound failed" in " ".join(result.stdout.split())
