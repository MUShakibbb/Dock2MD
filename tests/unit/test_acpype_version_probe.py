"""The AmberTools version probe finds the environment that owns `acpype`
(issue #563) and, when it finds nothing, logs the exact reason."""

from __future__ import annotations

import json
import logging
import subprocess
import sys

from dock2md.acpype_backend import ACPYPEBackend


def _fake_env(root, version="24.8"):
    (root / "bin").mkdir(parents=True)
    (root / "conda-meta").mkdir()
    exe = root / "bin" / "acpype"
    exe.write_text("#!/bin/sh\n")
    if version is not None:
        (root / "conda-meta" / f"ambertools-{version}-build_0.json").write_text(
            json.dumps({"name": "ambertools", "version": version})
        )
    return exe


def _no_conda(monkeypatch):
    def boom(*a, **k):
        raise FileNotFoundError("conda")

    monkeypatch.setattr(subprocess, "run", boom)


def test_version_comes_from_the_environment_that_owns_acpype(tmp_path, monkeypatch):
    exe = _fake_env(tmp_path / "env")
    _no_conda(monkeypatch)
    monkeypatch.setattr(sys, "prefix", str(tmp_path / "elsewhere"))
    assert ACPYPEBackend()._probe_ambertools_version(str(exe)) == "24.8"


def test_not_activated_environment_still_gives_the_version(tmp_path, monkeypatch):
    # The failure of issue #563: conda looks at base, which has no ambertools.
    exe = _fake_env(tmp_path / "env")
    monkeypatch.delenv("CONDA_PREFIX", raising=False)
    monkeypatch.setattr(sys, "prefix", str(tmp_path / "base"))

    def conda_in_base(*a, **k):
        return subprocess.CompletedProcess(a[0], 1, stdout="{}", stderr="")

    monkeypatch.setattr(subprocess, "run", conda_in_base)
    assert ACPYPEBackend()._probe_ambertools_version(str(exe)) == "24.8"


def test_unknown_logs_the_reason(tmp_path, monkeypatch, caplog):
    exe = _fake_env(tmp_path / "env", version=None)
    monkeypatch.delenv("CONDA_PREFIX", raising=False)
    monkeypatch.setattr(sys, "prefix", str(tmp_path / "base"))
    _no_conda(monkeypatch)
    with caplog.at_level(logging.WARNING, logger="dock2md.acpype_backend"):
        assert ACPYPEBackend()._probe_ambertools_version(str(exe)) == "unknown"
    text = caplog.text
    assert "no ambertools package is installed in" in text
    assert "'conda' is not on PATH" in text
    assert "conda activate" in text


def test_conda_list_is_the_fallback(tmp_path, monkeypatch):
    base = tmp_path / "base"
    base.mkdir()
    monkeypatch.setattr(sys, "prefix", str(base))

    def conda_ok(*a, **k):
        return subprocess.CompletedProcess(
            a[0], 0, stdout=json.dumps([{"version": "23.6"}]), stderr=""
        )

    monkeypatch.setattr(subprocess, "run", conda_ok)
    assert ACPYPEBackend()._probe_ambertools_version(None) == "23.6"
