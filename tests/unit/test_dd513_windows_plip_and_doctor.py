"""
DD-513: Windows PowerShell BABEL_DATADIR auto-resolution and non-NVIDIA GPU
OpenMM diagnostic in `dock2md doctor`.

Covers:
1. `_is_openbabel_datadir`, `resolve_win32_openbabel_datadir`, and
   `ensure_win32_openbabel_datadir` across non-win32 no-op, existing valid
   `BABEL_DATADIR`, unset/invalid `BABEL_DATADIR` fallback ordering
   (`sys.prefix` -> `CONDA_PREFIX` -> `sys.executable` parent), deduplication,
   single DEBUG log latch, and missing-datadir handling.
2. Call-boundary integration in `_openbabel_backend`, `probe_plip_environment`,
   `PLIPRunner.analyze`, `plip_id_to_file_serial`, `ligand_preparer._run_obabel_bounded`,
   and `doctor._openbabel_backend_row`.
3. `doctor._openmm_gpu_row` distinguishing missing CUDA hardware (CUDA error
   801 / 100 / no CUDA-capable device -> `INFO`, with OpenCL fallback probe)
   from toolkit/driver mismatches (PTX 222 / insufficient driver -> `BROKEN`).
"""

from __future__ import annotations

import logging
import os
import subprocess
import sys
import types
from pathlib import Path

import pytest

from dock2md import ligand_preparer, plip_environment as pe, plip_runner
from dock2md.cli import doctor
from dock2md.exceptions import PLIPError


@pytest.fixture(autouse=True)
def _isolate_babel_datadir_env():
    """Restore BABEL_DATADIR and the DEBUG log latch after every test."""
    had_key = "BABEL_DATADIR" in os.environ
    original_value = os.environ.get("BABEL_DATADIR")
    original_logged = pe._WIN32_BABEL_DATADIR_LOGGED
    try:
        yield
    finally:
        if had_key and original_value is not None:
            os.environ["BABEL_DATADIR"] = original_value
        else:
            os.environ.pop("BABEL_DATADIR", None)
        pe._WIN32_BABEL_DATADIR_LOGGED = original_logged


def _make_openbabel_datadir(env_root: Path, *, under_library: bool = False) -> Path:
    datadir = (
        env_root / "Library" / "share" / "openbabel"
        if under_library
        else env_root / "share" / "openbabel"
    )
    datadir.mkdir(parents=True, exist_ok=True)
    (datadir / "atomtyp.txt").write_text("# atomtyp\n", encoding="utf-8")
    (datadir / "bondtyp.txt").write_text("# bondtyp\n", encoding="utf-8")
    return datadir


def _install_fake_openbabel(monkeypatch, tmp_path: Path, *, version: str | None) -> None:
    if version is None:
        monkeypatch.setitem(sys.modules, "openbabel", None)
        monkeypatch.setitem(sys.modules, "openbabel.openbabel", None)
        return
    ob_sub = types.ModuleType("openbabel.openbabel")
    ob_sub.__file__ = str(tmp_path / "openbabel.py")
    ob_sub.OBReleaseVersion = lambda: version
    ob_pkg = types.ModuleType("openbabel")
    ob_pkg.openbabel = ob_sub
    monkeypatch.setitem(sys.modules, "openbabel", ob_pkg)
    monkeypatch.setitem(sys.modules, "openbabel.openbabel", ob_sub)


def _fake_openmm(
    *,
    registered: list[str],
    platform_errors: dict[str, str] | None = None,
    devices: dict[str, str] | None = None,
    property_errors: set[str] | None = None,
):
    errors = platform_errors or {}
    device_map = devices or {}
    prop_errors = property_errors or set()

    class _Platform:
        def __init__(self, name: str):
            self._name = name

        def getName(self) -> str:
            return self._name

        def getPropertyValue(self, context, key: str) -> str:
            if self._name in prop_errors:
                raise RuntimeError("property unavailable")
            return device_map.get(self._name, "Generic Device")

        @staticmethod
        def getNumPlatforms() -> int:
            return len(registered)

        @staticmethod
        def getPlatform(i: int) -> "_Platform":
            return _Platform(registered[i])

        @staticmethod
        def getPlatformByName(name: str) -> "_Platform":
            return _Platform(name)

    class _Context:
        def __init__(self, system, integrator, platform):
            name = platform.getName()
            if name in errors:
                raise Exception(errors[name])

    module = types.ModuleType("openmm")
    module.Platform = _Platform
    module.System = type("System", (), {"addParticle": lambda self, m: None})
    module.VerletIntegrator = lambda step: object()
    module.Context = _Context
    return module


# ---------------------------------------------------------------------
# 1. _is_openbabel_datadir & resolve_win32_openbabel_datadir
# ---------------------------------------------------------------------


def test_is_openbabel_datadir_requires_both_data_tables(tmp_path: Path):
    valid = _make_openbabel_datadir(tmp_path / "valid")
    assert pe._is_openbabel_datadir(valid) is True

    assert pe._is_openbabel_datadir(tmp_path / "missing") is False

    a_file = tmp_path / "not_a_dir.txt"
    a_file.write_text("x", encoding="utf-8")
    assert pe._is_openbabel_datadir(a_file) is False

    empty = tmp_path / "empty"
    empty.mkdir()
    assert pe._is_openbabel_datadir(empty) is False

    only_atom = tmp_path / "only_atom"
    only_atom.mkdir()
    (only_atom / "atomtyp.txt").write_text("# atomtyp\n", encoding="utf-8")
    assert pe._is_openbabel_datadir(only_atom) is False

    only_bond = tmp_path / "only_bond"
    only_bond.mkdir()
    (only_bond / "bondtyp.txt").write_text("# bondtyp\n", encoding="utf-8")
    assert pe._is_openbabel_datadir(only_bond) is False

    subdir_atom = tmp_path / "subdir_atom"
    (subdir_atom / "atomtyp.txt").mkdir(parents=True)
    (subdir_atom / "bondtyp.txt").write_text("# bondtyp\n", encoding="utf-8")
    assert pe._is_openbabel_datadir(subdir_atom) is False


def test_resolve_win32_openbabel_datadir_from_sys_prefix(tmp_path: Path):
    prefix_env = tmp_path / "sys_env"
    expected = _make_openbabel_datadir(prefix_env)
    found = pe.resolve_win32_openbabel_datadir(
        env={},
        sys_prefix=str(prefix_env),
        sys_executable=str(tmp_path / "other" / "python.exe"),
    )
    assert found == expected


def test_resolve_win32_openbabel_datadir_falls_back_to_conda_prefix(tmp_path: Path):
    conda_env = tmp_path / "conda_env"
    expected = _make_openbabel_datadir(conda_env)
    found = pe.resolve_win32_openbabel_datadir(
        env={"CONDA_PREFIX": str(conda_env)},
        sys_prefix=str(tmp_path / "empty_prefix"),
        sys_executable=str(tmp_path / "empty_exec" / "python.exe"),
    )
    assert found == expected


def test_resolve_win32_openbabel_datadir_falls_back_to_executable_parent(tmp_path: Path):
    exec_env = (tmp_path / "exec_env").resolve()
    expected = _make_openbabel_datadir(exec_env)
    found = pe.resolve_win32_openbabel_datadir(
        env={"CONDA_PREFIX": str(tmp_path / "empty_conda")},
        sys_prefix=str(tmp_path / "empty_prefix"),
        sys_executable=str(exec_env / "python.exe"),
    )
    assert found is not None and found.resolve() == expected.resolve()


def test_resolve_win32_openbabel_datadir_prefers_sys_prefix_over_conda_prefix(tmp_path: Path):
    prefix_env = tmp_path / "prefix_env"
    conda_env = tmp_path / "conda_env"
    expected = _make_openbabel_datadir(prefix_env)
    _make_openbabel_datadir(conda_env)
    found = pe.resolve_win32_openbabel_datadir(
        env={"CONDA_PREFIX": str(conda_env)},
        sys_prefix=str(prefix_env),
        sys_executable=str(tmp_path / "other" / "python.exe"),
    )
    assert found == expected


def test_resolve_win32_openbabel_datadir_returns_none_when_absent(tmp_path: Path):
    found = pe.resolve_win32_openbabel_datadir(
        env={"CONDA_PREFIX": str(tmp_path / "missing_conda")},
        sys_prefix=str(tmp_path / "missing_prefix"),
        sys_executable=str(tmp_path / "missing_exec" / "python.exe"),
    )
    assert found is None


def test_resolve_win32_openbabel_datadir_library_share_fallback(tmp_path: Path):
    prefix_env = tmp_path / "prefix_lib"
    lib_datadir = _make_openbabel_datadir(prefix_env, under_library=True)
    found = pe.resolve_win32_openbabel_datadir(
        env={},
        sys_prefix=str(prefix_env),
        sys_executable=str(tmp_path / "other" / "python.exe"),
    )
    assert found == lib_datadir

    # share/openbabel takes precedence over Library/share/openbabel in the same root
    direct_datadir = _make_openbabel_datadir(prefix_env, under_library=False)
    found_direct = pe.resolve_win32_openbabel_datadir(
        env={},
        sys_prefix=str(prefix_env),
        sys_executable=str(tmp_path / "other" / "python.exe"),
    )
    assert found_direct == direct_datadir

    # CONDA_PREFIX Library/share/openbabel fallback
    conda_env = tmp_path / "conda_lib"
    conda_lib_datadir = _make_openbabel_datadir(conda_env, under_library=True)
    found_conda = pe.resolve_win32_openbabel_datadir(
        env={"CONDA_PREFIX": str(conda_env)},
        sys_prefix=str(tmp_path / "empty_prefix"),
        sys_executable=str(tmp_path / "empty_exec" / "python.exe"),
    )
    assert found_conda == conda_lib_datadir

    # sys_executable parent Library/share/openbabel fallback
    exec_env = (tmp_path / "exec_lib").resolve()
    exec_lib_datadir = _make_openbabel_datadir(exec_env, under_library=True)
    found_exec = pe.resolve_win32_openbabel_datadir(
        env={},
        sys_prefix=str(tmp_path / "empty_prefix"),
        sys_executable=str(exec_env / "python.exe"),
    )
    assert found_exec is not None and found_exec.resolve() == exec_lib_datadir.resolve()


def test_resolve_win32_openbabel_datadir_deduplicates_candidates(tmp_path: Path, monkeypatch):
    same_env = tmp_path.resolve() / "same_env"
    calls: list[Path] = []

    def spy(path: Path) -> bool:
        calls.append(path)
        return False

    monkeypatch.setattr(pe, "_is_openbabel_datadir", spy)
    found = pe.resolve_win32_openbabel_datadir(
        env={"CONDA_PREFIX": str(same_env)},
        sys_prefix=str(same_env),
        sys_executable=str(same_env / "python.exe"),
    )
    assert found is None
    assert calls == [
        same_env / "share" / "openbabel",
        same_env / "Library" / "share" / "openbabel",
    ]


# ---------------------------------------------------------------------
# 2. ensure_win32_openbabel_datadir
# ---------------------------------------------------------------------


@pytest.mark.parametrize("platform_name", ["linux", "darwin"])
def test_ensure_win32_openbabel_datadir_is_noop_off_windows(
    tmp_path: Path, monkeypatch, platform_name: str,
):
    prefix_env = tmp_path / "env"
    _make_openbabel_datadir(prefix_env)
    monkeypatch.setattr(sys, "platform", platform_name)
    monkeypatch.setattr(sys, "prefix", str(prefix_env))
    monkeypatch.setattr(sys, "executable", str(prefix_env / "python"))
    monkeypatch.delenv("BABEL_DATADIR", raising=False)
    monkeypatch.delenv("CONDA_PREFIX", raising=False)

    assert pe.ensure_win32_openbabel_datadir() is None
    assert "BABEL_DATADIR" not in os.environ


def test_ensure_win32_openbabel_datadir_preserves_valid_existing(tmp_path: Path, monkeypatch):
    existing = _make_openbabel_datadir(tmp_path / "custom")
    prefix_env = tmp_path / "prefix"
    _make_openbabel_datadir(prefix_env)

    monkeypatch.setattr(sys, "platform", "win32")
    monkeypatch.setattr(sys, "prefix", str(prefix_env))
    monkeypatch.setattr(sys, "executable", str(prefix_env / "python.exe"))
    monkeypatch.setenv("BABEL_DATADIR", str(existing))

    result = pe.ensure_win32_openbabel_datadir()
    assert result == str(existing)
    assert os.environ["BABEL_DATADIR"] == str(existing)


def test_ensure_win32_openbabel_datadir_resolves_unset_from_sys_prefix_and_logs_once(
    tmp_path: Path, monkeypatch, caplog,
):
    prefix_env = tmp_path / "prefix"
    expected = _make_openbabel_datadir(prefix_env)

    monkeypatch.setattr(sys, "platform", "win32")
    monkeypatch.setattr(sys, "prefix", str(prefix_env))
    monkeypatch.setattr(sys, "executable", str(tmp_path / "other" / "python.exe"))
    monkeypatch.delenv("BABEL_DATADIR", raising=False)
    monkeypatch.delenv("CONDA_PREFIX", raising=False)
    monkeypatch.setattr(pe, "_WIN32_BABEL_DATADIR_LOGGED", False)

    with caplog.at_level(logging.DEBUG, logger="dock2md.plip_environment"):
        first = pe.ensure_win32_openbabel_datadir()
        second = pe.ensure_win32_openbabel_datadir()
        os.environ.pop("BABEL_DATADIR", None)
        third = pe.ensure_win32_openbabel_datadir()

    assert first == str(expected)
    assert second == str(expected)
    assert third == str(expected)
    assert os.environ["BABEL_DATADIR"] == str(expected)
    dd513_logs = [r for r in caplog.records if "DD-513" in r.message and r.levelno == logging.DEBUG]
    assert len(dd513_logs) == 1


@pytest.mark.parametrize("bad_value", ["__missing__", "__empty_dir__", "", "   "])
def test_ensure_win32_openbabel_datadir_replaces_invalid_from_conda_prefix(
    tmp_path: Path, monkeypatch, bad_value: str,
):
    if bad_value == "__missing__":
        initial = str(tmp_path / "does_not_exist")
    elif bad_value == "__empty_dir__":
        empty_dir = tmp_path / "empty_dir"
        empty_dir.mkdir()
        initial = str(empty_dir)
    else:
        initial = bad_value

    conda_env = tmp_path / "conda_env"
    expected = _make_openbabel_datadir(conda_env)

    monkeypatch.setattr(sys, "platform", "win32")
    monkeypatch.setattr(sys, "prefix", str(tmp_path / "empty_prefix"))
    monkeypatch.setattr(sys, "executable", str(tmp_path / "empty_exec" / "python.exe"))
    monkeypatch.setenv("CONDA_PREFIX", str(conda_env))
    monkeypatch.setenv("BABEL_DATADIR", initial)
    monkeypatch.setattr(pe, "_WIN32_BABEL_DATADIR_LOGGED", False)

    result = pe.ensure_win32_openbabel_datadir()
    assert result == str(expected)
    assert os.environ["BABEL_DATADIR"] == str(expected)


def test_ensure_win32_openbabel_datadir_returns_none_when_unresolvable(tmp_path: Path, monkeypatch):
    monkeypatch.setattr(sys, "platform", "win32")
    monkeypatch.setattr(sys, "prefix", str(tmp_path / "empty_prefix"))
    monkeypatch.setattr(sys, "executable", str(tmp_path / "empty_exec" / "python.exe"))
    monkeypatch.delenv("CONDA_PREFIX", raising=False)
    monkeypatch.delenv("BABEL_DATADIR", raising=False)

    assert pe.ensure_win32_openbabel_datadir() is None
    assert "BABEL_DATADIR" not in os.environ


# ---------------------------------------------------------------------
# 3. Probe & call-boundary integration
# ---------------------------------------------------------------------


def test_openbabel_backend_calls_ensure_before_openbabel_import(monkeypatch):
    calls: list[str] = []
    monkeypatch.setattr(pe, "ensure_win32_openbabel_datadir", lambda: calls.append("ensure"))
    monkeypatch.setitem(sys.modules, "openbabel", None)
    monkeypatch.setitem(sys.modules, "openbabel.openbabel", None)

    version, path, notes = pe._openbabel_backend()
    assert version is None
    assert path is None
    assert calls == ["ensure"]
    assert any("openbabel backend not importable" in note for note in notes)


def test_probe_plip_environment_notes_missing_babel_datadir_on_win32(tmp_path: Path, monkeypatch):
    monkeypatch.setattr(sys, "platform", "win32")
    monkeypatch.setattr(sys, "prefix", str(tmp_path / "empty_prefix"))
    monkeypatch.setattr(sys, "executable", str(tmp_path / "empty_exec" / "python.exe"))
    monkeypatch.delenv("CONDA_PREFIX", raising=False)
    monkeypatch.delenv("BABEL_DATADIR", raising=False)
    monkeypatch.setattr(pe, "_plip_version", lambda: ("3.0.0", []))
    _install_fake_openbabel(monkeypatch, tmp_path, version=pe.OPENBABEL_DECLARED_SELF_REPORT)

    env = pe.probe_plip_environment()
    assert env.openbabel_version == pe.OPENBABEL_DECLARED_SELF_REPORT
    assert any("BABEL_DATADIR" in note and "DD-513" in note for note in env.notes)


def test_probe_plip_environment_has_no_babel_datadir_note_when_resolved_on_win32(
    tmp_path: Path, monkeypatch,
):
    prefix_env = tmp_path / "prefix"
    expected = _make_openbabel_datadir(prefix_env)
    monkeypatch.setattr(sys, "platform", "win32")
    monkeypatch.setattr(sys, "prefix", str(prefix_env))
    monkeypatch.setattr(sys, "executable", str(tmp_path / "empty_exec" / "python.exe"))
    monkeypatch.delenv("CONDA_PREFIX", raising=False)
    monkeypatch.delenv("BABEL_DATADIR", raising=False)
    monkeypatch.setattr(pe, "_plip_version", lambda: ("3.0.0", []))
    _install_fake_openbabel(monkeypatch, tmp_path, version=pe.OPENBABEL_DECLARED_SELF_REPORT)

    env = pe.probe_plip_environment()
    assert os.environ.get("BABEL_DATADIR") == str(expected)
    assert not any("BABEL_DATADIR" in note for note in env.notes)


def test_probe_plip_environment_has_no_babel_datadir_note_on_linux(tmp_path: Path, monkeypatch):
    monkeypatch.setattr(sys, "platform", "linux")
    monkeypatch.delenv("BABEL_DATADIR", raising=False)
    monkeypatch.setattr(pe, "_plip_version", lambda: ("3.0.0", []))
    _install_fake_openbabel(monkeypatch, tmp_path, version=pe.OPENBABEL_DECLARED_SELF_REPORT)

    env = pe.probe_plip_environment()
    assert not any("BABEL_DATADIR" in note for note in env.notes)


def test_plip_runner_analyze_calls_ensure_before_plip_import(tmp_path: Path, monkeypatch):
    calls: list[str] = []
    monkeypatch.setattr(plip_runner, "ensure_win32_openbabel_datadir", lambda: calls.append("ensure"))
    monkeypatch.setitem(sys.modules, "plip", None)
    monkeypatch.setitem(sys.modules, "plip.structure", None)
    monkeypatch.setitem(sys.modules, "plip.structure.preparation", None)

    with pytest.raises(PLIPError):
        plip_runner.PLIPRunner(tmp_path).analyze(tmp_path / "dummy.pdb")

    assert calls == ["ensure"]


def test_plip_id_to_file_serial_calls_ensure_before_plip_import(tmp_path: Path, monkeypatch):
    calls: list[str] = []
    monkeypatch.setattr(plip_runner, "ensure_win32_openbabel_datadir", lambda: calls.append("ensure"))
    monkeypatch.setitem(sys.modules, "plip", None)
    monkeypatch.setitem(sys.modules, "plip.structure", None)
    monkeypatch.setitem(sys.modules, "plip.structure.preparation", None)

    with pytest.raises(PLIPError):
        plip_runner.plip_id_to_file_serial(tmp_path / "dummy.pdb")

    assert calls == ["ensure"]


def test_plip_runner_normalize_interactions_calls_ensure_before_plip_import(monkeypatch):
    calls: list[str] = []
    monkeypatch.setattr(plip_runner, "ensure_win32_openbabel_datadir", lambda: calls.append("ensure"))
    monkeypatch.setitem(sys.modules, "plip", None)
    monkeypatch.setitem(sys.modules, "plip.exchange", None)
    monkeypatch.setitem(sys.modules, "plip.exchange.report", None)

    with pytest.raises(PLIPError):
        plip_runner.normalize_interactions(
            {},
            identifier="lig1",
            pose=1,
            docking_score=None,
            ligand_source="test",
            chemistry_basis="test",
        )

    assert calls == ["ensure"]


def test_receptor_ligand_extraction_calls_ensure_before_plip_import(monkeypatch):
    from dock2md import receptor_ligand_extraction as rle

    calls: list[str] = []
    monkeypatch.setattr(pe, "ensure_win32_openbabel_datadir", lambda: calls.append("ensure"))
    monkeypatch.setitem(sys.modules, "plip", None)
    monkeypatch.setitem(sys.modules, "plip.basic", None)

    with pytest.raises(rle._PlipNotInstalledError):
        rle._biolip_exclusion_sets()

    assert calls == ["ensure"]


def test_cli_main_calls_ensure_win32_openbabel_datadir_before_run(monkeypatch):
    from dock2md import cli as cli_module

    calls: list[str] = []
    monkeypatch.setattr(cli_module, "install_third_party_log_filters", lambda: None)
    monkeypatch.setattr(cli_module, "replace_unloadable_inherited_mplbackend", lambda: None)
    monkeypatch.setattr(
        cli_module,
        "ensure_win32_openbabel_datadir",
        lambda: calls.append("ensure"),
    )

    def fake_run() -> int:
        calls.append("run")
        return 0

    monkeypatch.setattr(cli_module, "run", fake_run)

    assert cli_module.main() == 0
    assert calls == ["ensure", "run"]


def test_probe_binary_version_strips_in_process_openbabel_env(monkeypatch):
    from dock2md import docking_runner

    monkeypatch.setenv("BABEL_DATADIR", "/fake/babel/data")
    monkeypatch.setenv("BABEL_LIBDIR", "/fake/babel/lib")
    monkeypatch.setenv("DOCK2MD_PROBE_KEEP", "keep_value")

    captured_env: list[dict[str, str] | None] = []

    def fake_run(cmd, **kwargs):
        captured_env.append(kwargs.get("env"))
        return subprocess.CompletedProcess(cmd, 0, stdout="smina 2020.12.10\n", stderr="")

    monkeypatch.setattr(subprocess, "run", fake_run)

    version = docking_runner.probe_binary_version("smina")
    assert version == "smina 2020.12.10"
    assert len(captured_env) == 1
    env_passed = captured_env[0]
    assert env_passed is not None
    assert "BABEL_DATADIR" not in env_passed
    assert "BABEL_LIBDIR" not in env_passed
    assert env_passed.get("DOCK2MD_PROBE_KEEP") == "keep_value"


def test_ligand_preparer_run_obabel_bounded_resolves_babel_datadir_before_spawn(
    tmp_path: Path, monkeypatch,
):
    prefix_env = tmp_path / "prefix"
    expected = _make_openbabel_datadir(prefix_env)
    monkeypatch.setattr(sys, "platform", "win32")
    monkeypatch.setattr(sys, "prefix", str(prefix_env))
    monkeypatch.setattr(sys, "executable", str(tmp_path / "empty_exec" / "python.exe"))
    monkeypatch.delenv("CONDA_PREFIX", raising=False)
    monkeypatch.delenv("BABEL_DATADIR", raising=False)

    seen_babel_datadir: list[str | None] = []

    def fake_run(cmd, **kwargs):
        seen_babel_datadir.append(os.environ.get("BABEL_DATADIR"))
        return subprocess.CompletedProcess(cmd, 0, stdout="", stderr="")

    monkeypatch.setattr(subprocess, "run", fake_run)

    result = ligand_preparer._run_obabel_bounded(["obabel", "-V"], timeout=10.0, what="test")
    assert result.returncode == 0
    assert seen_babel_datadir == [str(expected)]


# ---------------------------------------------------------------------
# 4. doctor._openbabel_backend_row (DD-513)
# ---------------------------------------------------------------------


def test_doctor_openbabel_row_calls_ensure_before_backend(monkeypatch):
    calls: list[str] = []
    monkeypatch.setattr(sys, "platform", "linux")
    monkeypatch.setattr(pe, "ensure_win32_openbabel_datadir", lambda: calls.append("ensure"))

    def fake_backend():
        calls.append("backend")
        return pe.OPENBABEL_DECLARED_SELF_REPORT, "/fake/openbabel.py", []

    monkeypatch.setattr(pe, "_openbabel_backend", fake_backend)

    status, _detail = doctor._openbabel_backend_row()
    assert status == "OK"
    assert calls == ["ensure", "backend"]


def test_doctor_openbabel_row_auto_resolves_on_win32_without_warning(tmp_path: Path, monkeypatch):
    prefix_env = tmp_path / "prefix"
    expected = _make_openbabel_datadir(prefix_env)
    monkeypatch.setattr(sys, "platform", "win32")
    monkeypatch.setattr(sys, "prefix", str(prefix_env))
    monkeypatch.setattr(sys, "executable", str(tmp_path / "empty_exec" / "python.exe"))
    monkeypatch.delenv("CONDA_PREFIX", raising=False)
    monkeypatch.delenv("BABEL_DATADIR", raising=False)
    _install_fake_openbabel(monkeypatch, tmp_path, version=pe.OPENBABEL_DECLARED_SELF_REPORT)

    status, detail = doctor._openbabel_backend_row()
    assert status == "OK"
    assert os.environ.get("BABEL_DATADIR") == str(expected)
    assert "BABEL_DATADIR" not in detail


@pytest.mark.parametrize(
    ("ob_version", "expected_status"),
    [
        (pe.OPENBABEL_DECLARED_SELF_REPORT, "OK"),
        ("3.2.1", "DIFFERS"),
    ],
)
def test_doctor_openbabel_row_warns_on_win32_when_babel_datadir_unresolvable(
    tmp_path: Path, monkeypatch, ob_version: str, expected_status: str,
):
    monkeypatch.setattr(sys, "platform", "win32")
    monkeypatch.setattr(sys, "prefix", str(tmp_path / "empty_prefix"))
    monkeypatch.setattr(sys, "executable", str(tmp_path / "empty_exec" / "python.exe"))
    monkeypatch.delenv("CONDA_PREFIX", raising=False)
    monkeypatch.delenv("BABEL_DATADIR", raising=False)
    _install_fake_openbabel(monkeypatch, tmp_path, version=ob_version)

    status, detail = doctor._openbabel_backend_row()
    assert status == expected_status
    assert "BABEL_DATADIR" in detail
    assert "DD-513" in detail


def test_doctor_openbabel_row_no_warning_when_unimportable_on_win32(tmp_path: Path, monkeypatch):
    monkeypatch.setattr(sys, "platform", "win32")
    monkeypatch.setattr(sys, "prefix", str(tmp_path / "empty_prefix"))
    monkeypatch.setattr(sys, "executable", str(tmp_path / "empty_exec" / "python.exe"))
    monkeypatch.delenv("CONDA_PREFIX", raising=False)
    monkeypatch.delenv("BABEL_DATADIR", raising=False)
    _install_fake_openbabel(monkeypatch, tmp_path, version=None)

    status, detail = doctor._openbabel_backend_row()
    assert status == "UNKNOWN"
    assert "BABEL_DATADIR" not in detail


def test_doctor_openbabel_row_no_warning_on_linux(tmp_path: Path, monkeypatch):
    monkeypatch.setattr(sys, "platform", "linux")
    monkeypatch.delenv("BABEL_DATADIR", raising=False)
    _install_fake_openbabel(monkeypatch, tmp_path, version=pe.OPENBABEL_DECLARED_SELF_REPORT)

    status, detail = doctor._openbabel_backend_row()
    assert status == "OK"
    assert "BABEL_DATADIR" not in detail


def test_run_doctor_non_verbose_prints_dd513_warning_on_win32_when_version_matches(
    tmp_path: Path, monkeypatch, capsys,
):
    monkeypatch.setattr(sys, "platform", "win32")
    monkeypatch.setattr(sys, "prefix", str(tmp_path / "empty_prefix"))
    monkeypatch.setattr(sys, "executable", str(tmp_path / "empty_exec" / "python.exe"))
    monkeypatch.delenv("CONDA_PREFIX", raising=False)
    monkeypatch.delenv("BABEL_DATADIR", raising=False)
    _install_fake_openbabel(monkeypatch, tmp_path, version=pe.OPENBABEL_DECLARED_SELF_REPORT)
    monkeypatch.setattr(doctor, "_is_available", lambda kind, name: True)
    monkeypatch.setattr(doctor, "_openmm_gpu_row", lambda: None)

    assert doctor.run_doctor(verbose=False) == 0
    out = capsys.readouterr().out
    assert "[OK     ] env: PLIP's Open Babel backend is the declared version (DN-014)" in out
    assert "WARNING (DD-513):" in out
    assert "BABEL_DATADIR" in out


# ---------------------------------------------------------------------
# 5. doctor._openmm_gpu_row non-NVIDIA GPU diagnostic (DD-513)
# ---------------------------------------------------------------------


def test_openmm_gpu_row_cuda_801_with_working_opencl_reports_info(monkeypatch):
    monkeypatch.setitem(
        sys.modules,
        "openmm",
        _fake_openmm(
            registered=["Reference", "CPU", "CUDA", "OpenCL"],
            platform_errors={
                "CUDA": "Error initializing CUDA: CUDA error (801): operation not supported",
            },
            devices={"OpenCL": "Intel(R) Iris(R) Xe Graphics"},
        ),
    )

    status, detail = doctor._openmm_gpu_row()
    assert status == "INFO"
    assert "No CUDA/HIP GPU detected" in detail
    assert "CUDA error (801)" in detail
    assert "OpenCL platform usable (Intel(R) Iris(R) Xe Graphics)" in detail
    assert "--device auto" in detail
    assert "pocl" in detail
    assert "not accepted for `--device gpu`" in detail
    assert "verify driver/WSL2/container GPU visibility" in detail
    assert "--device cpu" in detail
    assert "nvidia-smi" not in detail
    assert "cuda-version" not in detail


def test_openmm_gpu_row_cuda_801_with_opencl_device_name_unavailable(monkeypatch):
    monkeypatch.setitem(
        sys.modules,
        "openmm",
        _fake_openmm(
            registered=["Reference", "CPU", "CUDA", "OpenCL"],
            platform_errors={"CUDA": "CUDA error (801): operation not supported"},
            property_errors={"OpenCL"},
        ),
    )

    status, detail = doctor._openmm_gpu_row()
    assert status == "INFO"
    assert "OpenCL platform usable (device name unavailable)" in detail
    assert "--device auto" in detail


@pytest.mark.parametrize(
    ("registered", "platform_errors"),
    [
        (
            ["Reference", "CPU", "CUDA"],
            {"CUDA": "Error initializing CUDA: CUDA error (801): operation not supported"},
        ),
        (
            ["Reference", "CPU", "CUDA", "OpenCL"],
            {
                "CUDA": "Error initializing CUDA: CUDA error (801): operation not supported",
                "OpenCL": "Error initializing OpenCL: no OpenCL platforms found",
            },
        ),
    ],
)
def test_openmm_gpu_row_cuda_801_without_working_opencl_reports_info_cpu(
    monkeypatch, registered: list[str], platform_errors: dict[str, str],
):
    monkeypatch.setitem(
        sys.modules,
        "openmm",
        _fake_openmm(registered=registered, platform_errors=platform_errors),
    )

    status, detail = doctor._openmm_gpu_row()
    assert status == "INFO"
    assert "No CUDA/HIP GPU detected" in detail
    assert "verify driver/WSL2/container GPU visibility" in detail
    assert "--device cpu" in detail
    assert "OpenCL platform usable" not in detail
    assert "--device auto" not in detail


@pytest.mark.parametrize(
    ("platform_name", "error_msg"),
    [
        ("CUDA", "Error initializing CUDA: CUDA error (100): no CUDA-capable device is detected"),
        ("CUDA", "Error initializing CUDA: CUDA error (100)"),
        ("CUDA", "no CUDA-capable device is detected"),
        ("CUDA", "CUDA_ERROR_NO_DEVICE"),
        ("CUDA", "CUDA_ERROR_NOT_SUPPORTED"),
        ("HIP", "Error initializing HIP: HIP error (100): no HIP-capable device is detected"),
        ("HIP", "hipErrorNoDevice"),
        ("HIP", "no HIP-capable device is detected"),
    ],
)
def test_openmm_gpu_row_no_cuda_device_markers_report_info(
    monkeypatch, platform_name: str, error_msg: str,
):
    monkeypatch.setitem(
        sys.modules,
        "openmm",
        _fake_openmm(
            registered=["Reference", "CPU", platform_name],
            platform_errors={platform_name: error_msg},
        ),
    )

    status, detail = doctor._openmm_gpu_row()
    assert status == "INFO"
    assert "No CUDA/HIP GPU detected" in detail
    assert "verify driver/WSL2/container GPU visibility" in detail
    assert "--device cpu" in detail


@pytest.mark.parametrize(
    ("platform_name", "error_msg"),
    [
        ("CUDA", "Error loading CUDA module: CUDA_ERROR_UNSUPPORTED_PTX_VERSION (222)"),
        ("CUDA", "Error loading CUDA module: CUDA error (222)"),
        ("CUDA", "CUDA driver version is insufficient for CUDA runtime version"),
        ("HIP", "hipErrorInvalidDeviceFunction"),
    ],
)
def test_openmm_gpu_row_ptx_and_driver_errors_stay_broken(
    monkeypatch, platform_name: str, error_msg: str,
):
    monkeypatch.setitem(
        sys.modules,
        "openmm",
        _fake_openmm(
            registered=["Reference", "CPU", platform_name, "OpenCL"],
            platform_errors={platform_name: error_msg},
            devices={"OpenCL": "Intel(R) UHD Graphics"},
        ),
    )

    status, detail = doctor._openmm_gpu_row()
    assert status == "BROKEN"
    assert "nvidia-smi" in detail
    assert "cuda-version" in detail
    assert "--device cpu" in detail


def test_openmm_gpu_row_mixed_no_device_and_broken_hip_stays_broken(monkeypatch):
    monkeypatch.setitem(
        sys.modules,
        "openmm",
        _fake_openmm(
            registered=["Reference", "CPU", "CUDA", "HIP", "OpenCL"],
            platform_errors={
                "CUDA": "CUDA error (801): operation not supported",
                "HIP": "hipErrorInvalidDeviceFunction",
            },
            devices={"OpenCL": "AMD Radeon Graphics"},
        ),
    )

    status, detail = doctor._openmm_gpu_row()
    assert status == "BROKEN"
    assert "nvidia-smi" in detail
    assert "cuda-version" in detail


def test_run_doctor_prints_info_row_and_exits_zero_for_non_nvidia_host(monkeypatch, capsys):
    monkeypatch.setitem(
        sys.modules,
        "openmm",
        _fake_openmm(
            registered=["Reference", "CPU", "CUDA", "OpenCL"],
            platform_errors={"CUDA": "CUDA error (801): operation not supported"},
            devices={"OpenCL": "AMD Radeon Graphics"},
        ),
    )
    monkeypatch.setattr(doctor, "_is_available", lambda kind, name: True)
    monkeypatch.setattr(doctor, "_openbabel_backend_row", lambda: ("OK", "ok"))

    assert doctor.run_doctor() == 0
    out = capsys.readouterr().out
    assert "[INFO   ] openmm: GPU platform (CUDA/HIP) can create a context" in out
    assert "AMD Radeon Graphics" in out
    assert "--device auto" in out
