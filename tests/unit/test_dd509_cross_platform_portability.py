"""
Cross-platform (macOS + native Windows CLI) portability unit tests (DD-509).

Verifies non-frozen portability invariants on every OS:
- Windows reserved device names (`CON`, `PRN`, `AUX`, `NUL`, `COM1`-`COM9`,
  `LPT1`-`LPT9`) are safely disambiguated by `sanitize_identifier_for_filesystem`.
- `is_process_alive` and `termination` helpers stay safe on Windows (no
  `SIGKILL` AttributeError, cycle-safe descendant walk).
- `dock2md doctor` emits platform-accurate fix hints for `win32` and `darwin`
  without breaking `_CHECKS`/`_OPTIONAL_CHECKS` contracts.
- `environment.yml` keeps `pymol-open-source` under pip (avoiding the
  conda-forge linux-64 qt-main/libpq conflict with rdkit 2025.09.5) while
  `environment-windows.yml` uses conda-forge `pymol-open-source`, preserves
  DD-245 / DD-280 conda-only `plip=3.0.0` + `openbabel=3.1.1` pins, and omits
  the three upstream `ambertools`-blocked packages.
- `openmm_backend` imports cleanly without `openmmforcefields` (enabling native
  Windows OpenMM apo / simulation / resume) and raises an actionable
  `DependencyMissingError` when `SystemGenerator` is requested without it.
- `.gitattributes` enforces LF line endings on checksummed text assets across
  platforms.
"""

from __future__ import annotations

import os
import re
import signal
import sys
from pathlib import Path

import pytest
import yaml

from dock2md.cli import doctor
from dock2md.md_progress import is_process_alive
from dock2md.run_engine import termination
from dock2md.writer import sanitize_identifier_for_filesystem

REPO = Path(__file__).resolve().parents[2]


@pytest.mark.parametrize("raw", [
    "CON", "con", "PRN", "AUX", "NUL", "COM1", "com9", "LPT1", "lpt9",
])
def test_sanitize_identifier_guards_windows_reserved_device_names(raw):
    lower = sanitize_identifier_for_filesystem(raw)
    preserved = sanitize_identifier_for_filesystem(raw, lowercase=False)
    assert lower == f"{raw.lower()}_"
    assert preserved == f"{raw}_"


def test_sanitize_identifier_leaves_ordinary_ids_unchanged():
    assert sanitize_identifier_for_filesystem("CHEMBL12345") == "chembl12345"
    assert sanitize_identifier_for_filesystem("COM10") == "com10"
    assert sanitize_identifier_for_filesystem("CON_1") == "con_1"


def test_termination_force_kill_signal_exists_and_descendant_walk_handles_cycles(monkeypatch):
    expected_force_signal = signal.SIGTERM if sys.platform == "win32" else signal.SIGKILL
    assert termination._FORCE_KILL_SIGNAL == expected_force_signal
    # Guard against a synthetic cycle in a process table.
    monkeypatch.setattr(termination, "_process_table", lambda: {10: [20], 20: [30], 30: [10, 20]})
    assert sorted(termination.descendant_pids(10)) == [20, 30]


def test_is_process_alive_for_self_and_invalid_pid():
    assert is_process_alive(os.getpid()) is True
    assert is_process_alive(2**30) is False


def test_descendant_pids_and_is_process_alive_observe_real_child_process():
    """Live process-table verification across Linux (`ps`/`/proc`), macOS (`ps`),
    and Windows (`kernel32` Toolhelp snapshot + `OpenProcess`)."""
    import subprocess

    proc = subprocess.Popen(
        [sys.executable, "-c", "import time; time.sleep(30)"],
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
    )
    try:
        assert is_process_alive(proc.pid) is True
        assert proc.pid in termination.descendant_pids()
    finally:
        proc.terminate()
        try:
            proc.wait(timeout=10)
        except subprocess.TimeoutExpired:
            proc.kill()
            proc.wait(timeout=10)
    assert is_process_alive(proc.pid) is False


def test_doctor_platform_hints_cover_windows_and_macos():
    win_vina = doctor._platform_hint("vina", "default", platform_key="win32")
    assert "vina_*_win.exe" in win_vina
    win_smina = doctor._platform_hint("smina", "default", platform_key="win32")
    assert "dock2md-smina" in win_smina
    win_acpype = doctor._platform_hint("acpype", "default", platform_key="win32")
    assert "WSL2" in win_acpype
    win_ad4 = doctor._platform_hint("autodock4", "default", platform_key="win32")
    assert "WSL2" in win_ad4
    win_pymol = doctor._platform_hint("pymol2", "default", platform_key="win32")
    assert "conda-forge pymol-open-source" in win_pymol

    mac_gnina = doctor._platform_hint("gnina", "default", platform_key="darwin")
    assert "not available on macOS" in mac_gnina
    mac_ad4 = doctor._platform_hint("autodock4", "default", platform_key="darwin")
    assert "osx-arm64" in mac_ad4
    mac_vina = doctor._platform_hint("vina", "default", platform_key="darwin")
    assert "dock2md-docking" in mac_vina
    mac_gmx = doctor._platform_hint("gmx", "default", platform_key="darwin")
    assert "dock2md-gromacs" in mac_gmx
    mac_pymol = doctor._platform_hint("pymol2", "default", platform_key="darwin")
    assert "pip install pymol-open-source" in mac_pymol

    # Linux keeps the default hint untouched.
    assert doctor._platform_hint("vina", "default-linux", platform_key="linux") == "default-linux"


def _split_env_deps(path: Path) -> tuple[list[str], list[str]]:
    doc = yaml.safe_load(path.read_text(encoding="utf-8"))
    conda_deps = [d for d in doc["dependencies"] if isinstance(d, str)]
    pip_deps = next((d["pip"] for d in doc["dependencies"] if isinstance(d, dict)), [])
    return conda_deps, pip_deps


def _pkg_names(specs: list[str]) -> set[str]:
    return {re.split(r"[\s\[<>=!~;]", s.strip(), maxsplit=1)[0].lower() for s in specs}


def test_environment_yml_and_windows_preserve_expected_pymol_sources():
    conda_deps, pip_deps = _split_env_deps(REPO / "environment.yml")
    assert "pymol-open-source" in _pkg_names(pip_deps)
    assert "pymol-open-source" not in _pkg_names(conda_deps)


def test_environment_windows_yml_preserves_pins_and_omits_ambertools_chain():
    env_path = REPO / "environment-windows.yml"
    assert env_path.is_file()
    conda_deps, pip_deps = _split_env_deps(env_path)
    conda_names = _pkg_names(conda_deps)
    pip_names = _pkg_names(pip_deps)

    assert "plip=3.0.0" in conda_deps
    assert "openbabel=3.1.1" in conda_deps
    assert "rdkit=2025.09.5" in conda_deps
    assert "pymol-open-source" in conda_names
    assert not (pip_names & {"plip", "openbabel", "pymol-open-source"})
    assert not (conda_names & {"ambertools", "acpype", "openmmforcefields"})
    for required_pip in ("meeko", "mdanalysis", "openpyxl", "spyrmsd", "gemmi", "scipy"):
        assert required_pip in pip_names


def test_openmm_backend_imports_cleanly_without_openmmforcefields():
    import subprocess

    pytest.importorskip("openmm")

    script = (
        "import sys\n"
        "sys.modules['openmmforcefields'] = None\n"
        "sys.modules['openmmforcefields.generators'] = None\n"
        "from dock2md import openmm_backend as mod\n"
        "from dock2md.exceptions import DependencyMissingError\n"
        "assert hasattr(mod, 'OpenMMPreparationBackend')\n"
        "assert hasattr(mod, 'OpenMMSimulationBackend')\n"
        "try:\n"
        "    mod._import_system_generator()\n"
        "except DependencyMissingError as exc:\n"
        "    assert 'openmmforcefields' in exc.message\n"
        "    assert 'WSL2' in (exc.fix_suggestion or '')\n"
        "else:\n"
        "    raise AssertionError('expected DependencyMissingError')\n"
    )
    completed = subprocess.run(
        [sys.executable, "-c", script],
        capture_output=True, text=True, encoding="utf-8", errors="replace",
        check=False,
    )
    assert completed.returncode == 0, completed.stderr or completed.stdout


def test_gitattributes_enforces_lf_for_checksummed_assets():
    text = (REPO / ".gitattributes").read_text(encoding="utf-8")
    for pattern in ("* text=auto eol=lf", "*.pdb text=auto eol=lf", "*.sdf text=auto eol=lf",
                    "*.yaml text=auto eol=lf", "*.json text=auto eol=lf", "*.md text=auto eol=lf"):
        assert pattern in text
    # Bare `text eol=lf` dirties pre-existing CRLF-stored blobs on fresh clones.
    non_comment = [ln.strip() for ln in text.splitlines() if ln.strip() and not ln.lstrip().startswith("#")]
    assert not any(" text eol=lf" in ln for ln in non_comment)
