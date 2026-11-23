"""Meeko's intermittent hydrogen-placement failure is repeated, nothing else is (issue #569, DD-489).

The failure was measured on 18 Astex receptors that build a residue template: 7 of 360 sequential runs, on two FAD
receptors; every successful run of a receptor gave byte-identical output, so a repeat cannot change a result
(EV-BENCH-305). The captured failure text is shortened from the real output."""

from __future__ import annotations

import logging
from types import SimpleNamespace

import pytest

from dock2md import docking_runner
from dock2md.docking_runner import (
    MEEKO_RECEPTOR_MAX_ATTEMPTS,
    DockingRunnerError,
    _run_meeko_receptor_command,
)

H_ERROR = (
    "/env/lib/python3.12/site-packages/meeko/polymer.py:856: RuntimeWarning: Input residues "
    "{'A:434': 'FAD', 'B:433': 'FAD'} not in residue_templates\n\n"
    "Traceback (most recent call last):\n"
    "  File \"/env/lib/python3.12/site-packages/meeko/polymer.py\", line 1400, in _build_rdkit_mol\n"
    "RuntimeError: Updated 28 H positions but deleted 31\n"
)
OTHER_ERROR = "Traceback (most recent call last):\n  File \"/env/bin/mk_prepare_receptor.py\", line 6, in <module>\nValueError: not this one\n"
OFFLINE = "RuntimeError: Max retries reached. Could not download CIF file for FAD. Error: <urlopen error [Errno 111] Connection refused>\n"


def _result(returncode: int, stderr: str = ""):
    return SimpleNamespace(returncode=returncode, stderr=stderr, stdout="")


def _scripted(monkeypatch, results):
    """Replace the subprocess call by a script of results; returns the list of calls made."""

    calls = []

    def fake_run_bounded(run, cmd, *, timeout, what, **kwargs):
        calls.append(cmd)
        return results[min(len(calls), len(results)) - 1]

    monkeypatch.setattr(docking_runner, "run_bounded", fake_run_bounded)
    return calls


def test_the_hydrogen_placement_error_is_repeated_until_it_succeeds(monkeypatch, caplog):
    calls = _scripted(monkeypatch, [_result(1, H_ERROR), _result(1, H_ERROR), _result(0)])
    with caplog.at_level(logging.WARNING, logger=docking_runner.logger.name):
        result, attempts = _run_meeko_receptor_command(["mk"], timeout=None, what="Meeko receptor preparation of 'x.pdb'")
    assert result.returncode == 0 and attempts == 3 == len(calls)
    assert caplog.text.count("attempt") == 2 and "intermittent hydrogen-placement error" in caplog.text  # each failed attempt is logged
    assert "Updated 28 H positions but deleted 31" in caplog.text


def test_it_stops_after_the_maximum_number_of_attempts(monkeypatch):
    calls = _scripted(monkeypatch, [_result(1, H_ERROR)])
    result, attempts = _run_meeko_receptor_command(["mk"], timeout=None, what="x")
    assert result.returncode == 1 and attempts == MEEKO_RECEPTOR_MAX_ATTEMPTS == len(calls) == 3


@pytest.mark.parametrize("stderr", [OTHER_ERROR, OFFLINE, "Error: Creation of data structure for receptor failed.\n"])
def test_no_other_failure_is_repeated(monkeypatch, stderr):
    calls = _scripted(monkeypatch, [_result(1, stderr)])
    result, attempts = _run_meeko_receptor_command(["mk"], timeout=None, what="x")
    assert result.returncode == 1 and attempts == 1 == len(calls)


def test_a_first_attempt_success_is_not_repeated_and_not_logged(monkeypatch, caplog):
    calls = _scripted(monkeypatch, [_result(0)])
    with caplog.at_level(logging.WARNING, logger=docking_runner.logger.name):
        _, attempts = _run_meeko_receptor_command(["mk"], timeout=None, what="x")
    assert attempts == 1 == len(calls) and caplog.text == ""


def test_the_warning_in_the_output_alone_does_not_trigger_a_repeat(monkeypatch):
    """Meeko prints the template warning on every run; only the terminal exception counts."""

    warning_only = H_ERROR.split("Traceback")[0]  # the template warning, no traceback, no exception
    calls = _scripted(monkeypatch, [_result(1, warning_only)])
    _, attempts = _run_meeko_receptor_command(["mk"], timeout=None, what="x")
    assert attempts == 1 == len(calls)


def _receptor_with_fake_meeko(monkeypatch, tmp_path, results):
    receptor = tmp_path / "receptor.pdb"
    receptor.write_text("ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00  0.00           N\nEND\n")
    out_basename = tmp_path / "rec"
    monkeypatch.setattr(docking_runner, "resolve_binary", lambda name: "mk_prepare_receptor.py")
    uses = []
    monkeypatch.setattr(docking_runner, "record_use", lambda name, status, detail="": uses.append((name, status, detail)))
    calls = []

    def fake_run_bounded(run, cmd, *, timeout, what, **kwargs):
        calls.append(cmd)
        result = results[min(len(calls), len(results)) - 1]
        if result.returncode == 0:
            out_basename.with_suffix(".pdbqt").write_text("REMARK fake receptor\n")
        return result

    monkeypatch.setattr(docking_runner, "run_bounded", fake_run_bounded)
    return receptor, out_basename, calls, uses


def test_the_receptor_is_prepared_after_a_repeat_and_the_dependency_record_says_how_many_attempts(monkeypatch, tmp_path):
    receptor, out, calls, uses = _receptor_with_fake_meeko(monkeypatch, tmp_path, [_result(1, H_ERROR), _result(0)])
    path = docking_runner._meeko_prepare_receptor_pdbqt(receptor, out)
    assert path.exists() and len(calls) == 2
    assert uses == [("meeko", "executed", "receptor PDBQT preparation (succeeded on attempt 2 of 3)")]


def test_when_every_attempt_fails_the_refusal_names_the_cause_and_the_number_of_attempts(monkeypatch, tmp_path):
    receptor, out, calls, uses = _receptor_with_fake_meeko(monkeypatch, tmp_path, [_result(1, H_ERROR)])
    with pytest.raises(DockingRunnerError) as excinfo:
        docking_runner._meeko_prepare_receptor_pdbqt(receptor, out)
    assert len(calls) == 3
    assert "placing hydrogens" in str(excinfo.value) and "It was tried 3 times." in str(excinfo.value)
    assert uses == [("meeko", "failed", "receptor PDBQT preparation (failed after 3 attempts)")]


def test_an_unrelated_failure_is_refused_at_once_with_no_attempt_note(monkeypatch, tmp_path):
    receptor, out, calls, uses = _receptor_with_fake_meeko(monkeypatch, tmp_path, [_result(1, OTHER_ERROR)])
    with pytest.raises(DockingRunnerError) as excinfo:
        docking_runner._meeko_prepare_receptor_pdbqt(receptor, out)
    assert len(calls) == 1 and "was tried" not in str(excinfo.value)
    assert uses == [("meeko", "failed", "receptor PDBQT preparation")]
