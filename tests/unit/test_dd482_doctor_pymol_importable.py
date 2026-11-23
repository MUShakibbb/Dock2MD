"""
DD-482: `dock2md doctor` must not report `pymol2` as present when it cannot be imported.

Found on a fresh Ubuntu VM built from the lock files: `pymol2` was installed, `find_spec` found it, `doctor` printed
`[OK] python: pymol2`, but `import pymol2` raised `ImportError: libGL.so.1: cannot open shared object file` and the
docking overlay figure was silently skipped by the runtime check (`docking_figure.is_pymol_available`).
"""

from __future__ import annotations

import importlib
import importlib.util

import pytest

from dock2md.cli import doctor


def _present_on_disk(monkeypatch):
    monkeypatch.setattr(importlib.util, "find_spec", lambda name: object())


def test_an_installed_but_unimportable_pymol_is_not_reported_present(monkeypatch):
    _present_on_disk(monkeypatch)

    def broken(name, *a, **k):
        raise ImportError("libGL.so.1: cannot open shared object file: No such file or directory")

    monkeypatch.setattr(doctor.importlib, "import_module", broken)
    assert doctor._is_available("python", "pymol2") is False


def test_an_importable_pymol_is_reported_present(monkeypatch):
    _present_on_disk(monkeypatch)
    monkeypatch.setattr(doctor.importlib, "import_module", lambda name, *a, **k: object())
    assert doctor._is_available("python", "pymol2") is True


def test_other_packages_are_still_only_located_not_imported(monkeypatch):
    """The import is for the packages listed in _MUST_IMPORT only: importing RDKit or OpenMM here would be slow."""
    _present_on_disk(monkeypatch)

    def must_not_be_called(name, *a, **k):
        raise AssertionError(f"doctor imported {name}")

    monkeypatch.setattr(doctor.importlib, "import_module", must_not_be_called)
    assert doctor._is_available("python", "rdkit") is True
    assert doctor._MUST_IMPORT == frozenset({"pymol2"})


def test_an_unimportable_pymol_shows_off_and_never_fails_the_run(monkeypatch, capsys):
    monkeypatch.setattr(doctor, "_is_available", lambda kind, name: name != "pymol2")
    assert doctor.run_doctor() == 0
    out = capsys.readouterr().out
    assert "[OFF    ] python: pymol2 (optional: docking overlay figures)" in out


def test_the_hint_names_libgl():
    hint = next(h for _l, _k, n, _f, h in doctor._OPTIONAL_CHECKS if n == "pymol2")
    assert "libGL" in hint and "pymol-open-source" in hint
