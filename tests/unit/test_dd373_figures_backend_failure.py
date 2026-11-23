"""
test_dd373_figures_backend_failure.py

DD-373 (finding F-K2 of the 0142946 qualification): `write_analysis_figures` imported matplotlib and chose
its backend outside any guard for anything but ImportError, so an unusable plotting backend aborted a run
(rc 1) after the simulation and the analysis CSVs had completed. Figures are best-effort; the failure is
now reported through the `failed` mapping the caller already logs.
"""

from __future__ import annotations

import pytest

from dock2md.analysis_figures import write_analysis_figures


def test_an_unusable_backend_is_reported_not_raised(tmp_path, monkeypatch):
    matplotlib = pytest.importorskip("matplotlib")

    def broken_use(*args, **kwargs):
        raise RuntimeError("backend exploded")

    monkeypatch.setattr(matplotlib, "use", broken_use)
    written, failed = write_analysis_figures(tmp_path)
    assert written == {}
    assert "backend exploded" in failed["figures"]


def test_a_missing_matplotlib_is_still_silent(tmp_path, monkeypatch):
    import builtins

    real_import = builtins.__import__

    def no_matplotlib(name, *args, **kwargs):
        if name.startswith("matplotlib"):
            raise ImportError("no matplotlib")
        return real_import(name, *args, **kwargs)

    monkeypatch.setattr(builtins, "__import__", no_matplotlib)
    assert write_analysis_figures(tmp_path) == ({}, {})
