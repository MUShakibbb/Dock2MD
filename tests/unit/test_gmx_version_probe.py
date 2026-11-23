"""`gmx_version` still returns "unknown" when it cannot read the version, but
now logs the exact reason."""

from __future__ import annotations

import logging
import subprocess

from dock2md.preparation_engine import gmx_version


def _run_returning(stdout, code=0):
    def fake(*a, **k):
        return subprocess.CompletedProcess(a[0], code, stdout=stdout, stderr="")

    return fake


def test_reads_the_version(monkeypatch, caplog):
    monkeypatch.setattr(subprocess, "run", _run_returning("GROMACS version:    2026.3\n"))
    assert gmx_version("gmx", None) == "2026.3"
    assert "not recorded" not in caplog.text


def test_missing_binary_logs_the_reason(monkeypatch, caplog):
    def boom(*a, **k):
        raise FileNotFoundError("no such file")

    monkeypatch.setattr(subprocess, "run", boom)
    with caplog.at_level(logging.WARNING, logger="dock2md.preparation_engine"):
        assert gmx_version("/x/gmx", None) == "unknown"
    assert "could not run '/x/gmx --version'" in caplog.text


def test_timeout_logs_the_reason(monkeypatch, caplog):
    def slow(*a, **k):
        raise subprocess.TimeoutExpired("gmx", 5)

    monkeypatch.setattr(subprocess, "run", slow)
    with caplog.at_level(logging.WARNING, logger="dock2md.preparation_engine"):
        assert gmx_version("gmx", 5) == "unknown"
    assert "did not finish within 5 s" in caplog.text


def test_unexpected_output_logs_the_reason(monkeypatch, caplog):
    monkeypatch.setattr(subprocess, "run", _run_returning("error while loading shared libraries\n", 127))
    with caplog.at_level(logging.WARNING, logger="dock2md.preparation_engine"):
        assert gmx_version("gmx", None) == "unknown"
    assert "exited 127" in caplog.text
