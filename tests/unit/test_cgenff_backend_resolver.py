"""
test_cgenff_backend_resolver.py

Pure-Python coverage for `CGenFFBackend`'s DD-073 resolver wiring --
`cgenff_charmm2gmx.py` resolved through the exact same shared
`resolve_binary()` policy every other external tool uses, never a
special CGenFF-only resolver. No real CGenFF `.str`/`.mol2` files or
real `cgenff_charmm2gmx.py` execution needed -- the real, live
subprocess pathway is already covered by
`tests/integration/test_cgenff_backend.py`'s
`test_real_cgenff_to_gromacs_topology_end_to_end` (re-run and confirmed
passing against the real script after this checkpoint's changes).
"""

from __future__ import annotations

from pathlib import Path

import pytest

from dock2md.cgenff_backend import CGenFFBackend
from dock2md.docking_runner import resolve_binary
from dock2md.exceptions import ParameterExportError


def test_resolve_script_explicit_override_works(tmp_path):
    """The real, common case: a user-supplied path to their own local `cgenff_charmm2gmx.py` copy."""

    script = tmp_path / "cgenff_charmm2gmx.py"
    script.write_text("#!/usr/bin/env python3\n")
    script.chmod(0o644)  # NOT chmod +x -- the real, common state of a fresh git clone

    resolve_binary.cache_clear()
    try:
        resolved = CGenFFBackend._resolve_cgenff_charmm2gmx_script(str(script))
        assert resolved == str(script)
    finally:
        resolve_binary.cache_clear()


def test_resolve_script_missing_override_raises_structured_error():
    """A clear, structured error -- never a raw `FileNotFoundError`/traceback -- when the declared script doesn't exist."""

    resolve_binary.cache_clear()
    try:
        with pytest.raises(ParameterExportError, match="not.*found"):
            CGenFFBackend._resolve_cgenff_charmm2gmx_script("/definitely/not/a/real/cgenff_charmm2gmx.py")
    finally:
        resolve_binary.cache_clear()


def test_resolve_script_no_override_and_not_on_path_raises_structured_error():
    """Omitted entirely (no override) and not discoverable on PATH -- the real "unavailable" case Part B asks for."""

    resolve_binary.cache_clear()
    try:
        with pytest.raises(ParameterExportError, match="PATH"):
            CGenFFBackend._resolve_cgenff_charmm2gmx_script(None)
    finally:
        resolve_binary.cache_clear()


def test_resolve_script_goes_through_the_shared_resolve_binary_function(monkeypatch, tmp_path):
    """
    Structural confirmation, not just behavioral: the resolution
    literally calls the same shared `resolve_binary` every other
    external tool (gmx/acpype/vina/...) uses -- never a special,
    CGenFF-only resolver function.
    """

    calls = []
    script = tmp_path / "cgenff_charmm2gmx.py"
    script.write_text("#!/usr/bin/env python3\n")

    def _fake_resolve_binary(name, *, override=None, require_executable=True):
        calls.append((name, override, require_executable))
        return str(script)

    monkeypatch.setattr("dock2md.cgenff_backend.resolve_binary", _fake_resolve_binary)

    resolved = CGenFFBackend._resolve_cgenff_charmm2gmx_script("some_override")

    assert resolved == str(script)
    assert calls == [("cgenff_charmm2gmx.py", "some_override", False)]


def test_constructor_accepts_omitted_script_without_raising():
    """
    Optional now (DD-073, mirrors `acpype_bin`) -- constructing a
    `CGenFFBackend` with no `cgenff_charmm2gmx_script` at all must not
    raise; resolution is deferred to first real use
    (`to_gromacs_topology`), not construction.
    """

    backend = CGenFFBackend(
        str_path=Path("/nonexistent.str"),
        mol2_path=Path("/nonexistent.mol2"),
        resname="LIG",
        ff_dir=Path("/nonexistent.ff"),
    )
    assert backend._cgenff_charmm2gmx_script_override is None
