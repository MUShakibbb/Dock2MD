"""
test_dd169_cgenff_converter_resolution.py

DD-169: the CGenFF -> GROMACS converter may be given as the script itself
OR as the directory containing it.

The converter is a separate download from Lemkul Lab
(github.com/Lemkul-Lab/cgenff_charmm2gmx) -- not part of the CGenFF
parameters, and not inside the CHARMM36 force-field port. Users clone it,
which puts nothing on `PATH` and leaves them holding a directory, so
demanding the exact `.py` filename was friction with no safety value.

The property that must never regress is the *refusal*: legacy variants
target different Python/NetworkX generations, so when the canonical
script is absent and several legacy candidates exist, Dock2MD must stop
and name them rather than pick one that happens to import.

No GROMACS, no CGenFF, no subprocess -- resolution is pure path logic.
"""

from __future__ import annotations

import os
import sys
from pathlib import Path

import pytest

from dock2md.cgenff_backend import CGenFFBackend
from dock2md.exceptions import ParameterExportError

_resolve = CGenFFBackend._resolve_cgenff_charmm2gmx_script


@pytest.fixture(autouse=True)
def _clear_binary_cache():
    """
    `resolve_binary` is `lru_cache`d on `(name, override, require_executable)`
    and deliberately NOT on `PATH` -- correct in production, where `PATH` is
    fixed for one invocation, but it leaks between tests that each rewrite
    `PATH`. Clear it around every test so each one resolves for real.
    """

    from dock2md.docking_runner import resolve_binary

    resolve_binary.cache_clear()
    yield
    resolve_binary.cache_clear()


def _script(path: Path) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("#!/usr/bin/env python3\n# converter\n")
    return path


# --------------------------------------------------------------------
# 1. Explicit file -- the pre-DD-169 form, which must keep working
# --------------------------------------------------------------------

def test_an_explicit_script_file_still_resolves(tmp_path):
    script = _script(tmp_path / "cgenff_charmm2gmx.py")
    assert Path(_resolve(str(script))) == script


def test_an_explicit_file_under_any_name_resolves(tmp_path):
    """A user who renamed their copy, or kept a legacy filename, is
    naming the file explicitly -- that is not a guess, so it is allowed."""

    script = _script(tmp_path / "cgenff_charmm2gmx_py3_nx2.py")
    assert Path(_resolve(str(script))) == script


def test_an_execute_bit_is_not_required(tmp_path):
    """A plain `git clone` leaves the script non-executable, and Dock2MD
    always invokes it as `[python, script, ...]` (DD-073)."""

    script = _script(tmp_path / "cgenff_charmm2gmx.py")
    script.chmod(0o644)
    assert Path(_resolve(str(script))) == script


# --------------------------------------------------------------------
# 2. A directory -- what cloning the repo actually leaves you holding
# --------------------------------------------------------------------

def test_a_directory_resolves_to_the_canonical_script(tmp_path):
    clone = tmp_path / "cgenff_charmm2gmx"
    canonical = _script(clone / "cgenff_charmm2gmx.py")
    _script(clone / "legacy_scripts" / "cgenff_charmm2gmx_py2.py")
    _script(clone / "legacy_scripts" / "cgenff_charmm2gmx_py3_nx1.py")

    # The canonical script wins outright -- the presence of legacy
    # variants beside it is the NORMAL upstream layout, not an ambiguity.
    assert Path(_resolve(str(clone))) == canonical


def test_a_directory_with_one_legacy_script_and_no_canonical_resolves(tmp_path):
    clone = tmp_path / "converter"
    only = _script(clone / "legacy_scripts" / "cgenff_charmm2gmx_py3_nx2.py")
    assert Path(_resolve(str(clone))) == only


def test_several_legacy_variants_are_refused_never_guessed(tmp_path):
    """
    The property this whole design exists to protect. These variants
    target different NetworkX generations, so picking by filename could
    fail at import in a way that looks like a Dock2MD bug.
    """

    clone = tmp_path / "converter"
    _script(clone / "legacy_scripts" / "cgenff_charmm2gmx_py2.py")
    _script(clone / "legacy_scripts" / "cgenff_charmm2gmx_py3_nx1.py")
    _script(clone / "legacy_scripts" / "cgenff_charmm2gmx_py3_nx2.py")

    with pytest.raises(ParameterExportError) as excinfo:
        _resolve(str(clone))

    message = str(excinfo.value)
    assert "will not guess" in message
    # The user is told exactly what to choose between.
    for name in ("cgenff_charmm2gmx_py2.py", "cgenff_charmm2gmx_py3_nx1.py",
                 "cgenff_charmm2gmx_py3_nx2.py"):
        assert name in message


def test_a_directory_with_no_converter_is_refused_with_the_source(tmp_path):
    empty = tmp_path / "not_the_converter"
    empty.mkdir()

    with pytest.raises(ParameterExportError, match="contains no CGenFF converter"):
        _resolve(str(empty))


# --------------------------------------------------------------------
# 3. Path expansion -- routinely present in a hand-written config
# --------------------------------------------------------------------

def test_tilde_is_expanded(tmp_path, monkeypatch):
    monkeypatch.setenv("HOME", str(tmp_path))
    monkeypatch.setenv("USERPROFILE", str(tmp_path))
    script = _script(tmp_path / "tools" / "cgenff_charmm2gmx.py")
    assert Path(_resolve("~/tools/cgenff_charmm2gmx.py")) == script


def test_an_environment_variable_is_expanded(tmp_path, monkeypatch):
    monkeypatch.setenv("CGENFF_HOME", str(tmp_path / "tools"))
    script = _script(tmp_path / "tools" / "cgenff_charmm2gmx.py")
    assert Path(_resolve("$CGENFF_HOME/cgenff_charmm2gmx.py")) == script


def test_a_tilde_directory_is_expanded_and_searched(tmp_path, monkeypatch):
    monkeypatch.setenv("HOME", str(tmp_path))
    monkeypatch.setenv("USERPROFILE", str(tmp_path))
    canonical = _script(tmp_path / "clone" / "cgenff_charmm2gmx.py")
    assert Path(_resolve("~/clone")) == canonical


# --------------------------------------------------------------------
# 4. PATH fallback, and the error when nothing resolves
# --------------------------------------------------------------------

def test_no_override_falls_back_to_path(tmp_path, monkeypatch):
    script = _script(tmp_path / "cgenff_charmm2gmx.py")
    if sys.platform != "win32":
        script.chmod(0o755)
    else:
        monkeypatch.setenv("PATHEXT", ".COM;.EXE;.BAT;.CMD;.PY")
    monkeypatch.setenv("PATH", str(tmp_path))
    assert Path(_resolve(None)).name == "cgenff_charmm2gmx.py"


def test_nothing_anywhere_raises_a_parameter_export_error(tmp_path, monkeypatch):
    monkeypatch.setenv("PATH", str(tmp_path))
    with pytest.raises(ParameterExportError):
        _resolve(None)


def test_a_nonexistent_explicit_path_is_refused(tmp_path):
    with pytest.raises(ParameterExportError):
        _resolve(str(tmp_path / "nope" / "cgenff_charmm2gmx.py"))
