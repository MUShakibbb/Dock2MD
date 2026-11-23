"""
DD-312: `dock2md doctor --profile`.

`doctor` counts every tool as a failure when it is missing, so a COMPLETE
install of one profile (`md-openmm`: no `gmx`, no docking engine) exited 1.
That is by design for the default `all`; a profile asks only about what that
profile installs.
"""

from __future__ import annotations

import re
from pathlib import Path

import pytest
import yaml

from dock2md.cli import CLI
from dock2md.cli import doctor as doctor_module
from dock2md.cli.doctor import (
    _CHECKS, _DOCKING_ENGINE_GROUPS, _PROFILE_REQUIRED, PROFILES, run_doctor,
)

_REPO = Path(__file__).resolve().parents[2]
_ALL_NAMES = {name for _label, _kind, name, _hint in _CHECKS}
_DOCKING_BINARIES = {name for group in _DOCKING_ENGINE_GROUPS for name in group}


def _available(monkeypatch, present: set) -> None:
    monkeypatch.setattr(doctor_module, "_is_available", lambda kind, name: name in present)


def _everything_but(*absent: str) -> set:
    return _ALL_NAMES - set(absent)


def test_a_complete_md_openmm_install_passes_its_profile_and_fails_all(monkeypatch, capsys):
    """Fails on main (no `profile` argument): this is the exit-1 surprise."""

    present = _everything_but("gmx", *_DOCKING_BINARIES, "meeko", "openpyxl")
    _available(monkeypatch, present)
    assert run_doctor() == 1
    capsys.readouterr()
    assert run_doctor(profile="md-openmm") == 0
    out = capsys.readouterr().out
    assert "All checks passed for profile 'md-openmm'." in out
    assert "MISSING" not in out


def test_a_complete_md_gromacs_install_does_not_need_openmm(monkeypatch):
    _available(monkeypatch, _everything_but("openmm", "openmmforcefields", "openff.toolkit", *_DOCKING_BINARIES))
    assert run_doctor(profile="md-gromacs") == 0


@pytest.mark.parametrize("profile", sorted(_PROFILE_REQUIRED))
def test_a_missing_tool_the_profile_needs_fails_it_with_a_fix_hint(profile, monkeypatch, capsys):
    needed = sorted(_PROFILE_REQUIRED[profile])[0]
    _available(monkeypatch, _everything_but(needed))
    assert run_doctor(profile=profile) == 1
    out = capsys.readouterr().out
    assert "MISSING" in out and "fix:" in out
    assert f"failed for profile '{profile}'" in out


def test_tools_outside_the_profile_are_shown_as_absent_not_missing(monkeypatch, capsys):
    _available(monkeypatch, _everything_but("gmx", "vina"))
    assert run_doctor(profile="md-openmm") == 0
    out = capsys.readouterr().out
    assert "[ABSENT ] binary: gmx" in out
    assert "MISSING" not in out


def test_the_docking_profile_needs_one_complete_engine_not_all_five(monkeypatch, capsys):
    only_vina = _everything_but(*(_DOCKING_BINARIES - {"vina"}), "gmx", "openmm")
    _available(monkeypatch, only_vina)
    assert run_doctor(profile="docking") == 0

    # rDock is two binaries: one of them alone is not an engine.
    half_rdock = _everything_but(*(_DOCKING_BINARIES - {"rbdock"}))
    _available(monkeypatch, half_rdock)
    capsys.readouterr()
    assert run_doctor(profile="docking") == 1
    assert "docking engine: none is complete" in capsys.readouterr().out


def test_the_default_profile_output_and_exit_are_unchanged(monkeypatch, capsys):
    _available(monkeypatch, _ALL_NAMES)
    assert run_doctor() == 0
    assert "All checks passed.\n" in capsys.readouterr().out
    _available(monkeypatch, set())
    assert run_doctor() == 1
    out = capsys.readouterr().out
    assert "ABSENT" not in out and "check(s) failed -- see the fix hint(s) above." in out


def test_an_unknown_profile_is_refused():
    with pytest.raises(ValueError, match="unknown doctor profile"):
        run_doctor(profile="md-everything")


def test_the_profile_flag_is_wired_through_the_cli(monkeypatch, capsys):
    _available(monkeypatch, _everything_but("gmx", *_DOCKING_BINARIES))
    args = CLI().parser.parse_args(["doctor", "--profile", "md-openmm"])
    assert CLI()._run_doctor(args) == 0
    assert CLI().parser.parse_args(["doctor"]).profile == "all"
    with pytest.raises(SystemExit):
        CLI().parser.parse_args(["doctor", "--profile", "nonsense"])


def test_profile_tables_only_name_real_checks():
    for profile, names in _PROFILE_REQUIRED.items():
        assert set(names) <= _ALL_NAMES, f"{profile}: {sorted(set(names) - _ALL_NAMES)}"
    assert _DOCKING_BINARIES <= _ALL_NAMES
    assert PROFILES[0] == "all"


# The profile tables restate what the shipped environment files install (DD-159).
# These pin the restatement to the files, so a package dropped from or added to
# an environment cannot leave doctor asking for something that profile never has.
_CHECK_NAME_TO_ENV_PACKAGE = {
    "rdkit": "rdkit", "yaml": "pyyaml", "plip": "plip", "openbabel": "openbabel", "obabel": "openbabel",
    "meeko": "meeko", "openpyxl": "openpyxl", "spyrmsd": "spyrmsd", "MDAnalysis": "mdanalysis", "acpype": "acpype",
    "openmm": "openmm", "openmmforcefields": "openmmforcefields", "openff.toolkit": "openff-toolkit",
}


def _env_packages(path: Path) -> set:
    packages = set()
    for entry in yaml.safe_load(path.read_text(encoding="utf-8"))["dependencies"]:
        entries = entry["pip"] if isinstance(entry, dict) else [entry]
        for item in entries:
            packages.add(re.split(r"[=<>!~ ]", item, maxsplit=1)[0].lower())
    return packages


@pytest.mark.parametrize("profile", sorted(_PROFILE_REQUIRED))
def test_every_tool_a_profile_requires_is_installed_by_that_profiles_environment(profile):
    packages = _env_packages(_REPO / f"environment-{profile}.yml")
    for name in _PROFILE_REQUIRED[profile]:
        if name == "gmx":
            continue  # GROMACS is installed separately (docs/INSTALL.md)
        assert _CHECK_NAME_TO_ENV_PACKAGE[name] in packages, (
            f"{profile} requires {name!r} but environment-{profile}.yml does not install it"
        )


def test_the_docking_profile_requires_spyrmsd():
    """DD-381 (F-P4): `validate-docking` refuses without it, so the profile that promises docking must ask for it."""
    assert "spyrmsd" in _PROFILE_REQUIRED["docking"]
