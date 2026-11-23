"""No-risk UX tests: `--version`, `doctor`, and actionable RDKit errors.

Additive-only coverage for the no-risk UX branch: no existing test,
fixture, or behavior is modified here.
"""

from __future__ import annotations

import pytest

from dock2md.cli import CLI
from dock2md.cli.doctor import _CHECKS, run_doctor
from dock2md.constants import VERSION
from dock2md.exceptions import LigandPreparationError


def test_parse_version_prints_and_exits_zero(capsys, monkeypatch):
    monkeypatch.setattr("sys.argv", ["dock2md", "--version"])
    with pytest.raises(SystemExit) as exc:
        CLI().parse()
    assert exc.value.code == 0
    out = capsys.readouterr().out
    assert f"dock2md {VERSION}" in out


def test_doctor_is_registered_subcommand():
    args = CLI().parser.parse_args(["doctor"])
    assert args.command == "doctor"


def test_doctor_runs_read_only_and_returns_int(capsys):
    rc = CLI()._run_doctor(CLI().parser.parse_args(["doctor"]))
    assert rc in (0, 1)
    out = capsys.readouterr().out
    assert "[OK" in out or "[MISSING" in out


def test_doctor_checks_table_is_nonempty():
    assert len(_CHECKS) >= 5
    for label, kind, name, hint in _CHECKS:
        assert label and kind in ("python", "binary", "shadow") and name and hint


def test_run_doctor_reports_all_present(monkeypatch, capsys):
    monkeypatch.setattr("dock2md.cli.doctor._is_available", lambda kind, name: True)
    assert run_doctor() == 0
    assert "All checks passed." in capsys.readouterr().out


def test_run_doctor_reports_missing_with_fix_hint(monkeypatch, capsys):
    monkeypatch.setattr("dock2md.cli.doctor._is_available", lambda kind, name: False)
    assert run_doctor() == 1
    out = capsys.readouterr().out
    assert "MISSING" in out
    assert "fix:" in out


def test_doctor_checks_every_executable_docking_engine_and_md_backend():
    from dock2md.utils import EXECUTION_ENGINES

    names = {name for _label, _kind, name, _hint in _CHECKS}
    # engine -> the binaries `dock --engine <engine>` actually invokes.
    engine_binaries = {
        "vina": {"vina"}, "smina": {"smina"}, "gnina": {"gnina"},
        "rdock": {"rbdock", "rbcavity"}, "autodock4": {"autodock4", "autogrid4"},
    }
    assert set(engine_binaries) == set(EXECUTION_ENGINES)
    for engine, binaries in engine_binaries.items():
        assert binaries <= names, f"doctor misses {engine}: {binaries - names}"
    assert {"gmx", "openmm", "openmmforcefields", "openff.toolkit"} <= names


def test_doctor_footer_names_are_real_checks(monkeypatch, capsys):
    from dock2md.cli.doctor import _DOCKING_ENGINES, _MD_ONLY

    names = {name for _label, _kind, name, _hint in _CHECKS}
    assert set(_MD_ONLY) <= names and set(_DOCKING_ENGINES) <= names
    monkeypatch.setattr("dock2md.cli.doctor._is_available", lambda kind, name: False)
    run_doctor()
    out = capsys.readouterr().out
    assert "rbdock" in out.split("check(s) failed")[1]
    assert "openff.toolkit" in out.split("check(s) failed")[1]


def test_doctor_missing_dotted_parent_reports_missing_not_crash():
    from dock2md.cli.doctor import _is_available

    assert _is_available("python", "dock2md_no_such_parent.toolkit") is False


# DD-245 / colab F-4: a PyPI openbabel wheel installed over conda's.
class _FakeDist:
    def __init__(self, installer):
        self._installer = installer

    def read_text(self, name):
        return self._installer if name == "INSTALLER" else None


@pytest.mark.parametrize("conda_env,installer,shadowed", [
    (False, "pip\n", False),   # plain venv: a PyPI openbabel is the only one
    (True, None, False),       # conda env, no pip metadata = conda-forge's own
    (True, "pip\n", True),     # conda env + pip-written metadata = shadowed
    (True, "conda\n", False),  # metadata written by conda itself
])
def test_openbabel_shadow_detection(monkeypatch, tmp_path, conda_env, installer, shadowed):
    import importlib.metadata

    from dock2md.cli import doctor

    if conda_env:
        (tmp_path / "conda-meta").mkdir()
    monkeypatch.setattr(doctor.sys, "prefix", str(tmp_path))

    def fake_distribution(name):
        if installer is None:
            raise importlib.metadata.PackageNotFoundError(name)
        return _FakeDist(installer)

    monkeypatch.setattr(doctor.importlib.metadata, "distribution", fake_distribution)
    assert doctor._pypi_wheel_shadows_conda("openbabel") is shadowed
    assert doctor._is_available("shadow", "openbabel") is (not shadowed)


def test_doctor_reports_shadowed_openbabel_as_broken(monkeypatch, capsys):
    monkeypatch.setattr("dock2md.cli.doctor._is_available",
                        lambda kind, name: kind != "shadow")
    assert run_doctor() == 1
    out = capsys.readouterr().out
    assert "[BROKEN ] env: Open Babel not shadowed" in out
    assert "pip uninstall -y openbabel" in out


def test_require_rdkit_error_carries_fix_suggestion(monkeypatch):
    import builtins

    real_import = builtins.__import__

    def fake_import(name, *args, **kwargs):
        if name == "rdkit" or name.startswith("rdkit."):
            raise ImportError("No module named 'rdkit'")
        return real_import(name, *args, **kwargs)

    monkeypatch.setattr(builtins, "__import__", fake_import)
    from dock2md import ligand_preparer

    with pytest.raises(LigandPreparationError) as exc:
        ligand_preparer._require_rdkit()
    assert exc.value.fix_suggestion is not None
    assert "conda install -c conda-forge rdkit" in exc.value.fix_suggestion
    assert "Suggested fix" in str(exc.value)
