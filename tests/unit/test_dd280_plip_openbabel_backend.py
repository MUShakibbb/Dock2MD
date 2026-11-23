"""
DD-280 (DN-014 option c): PLIP's Open Babel backend version reaches the
run's dependency record -- run_manifest.json, PROVENANCE.md, CITATION.txt
-- under its OWN key, `plip_openbabel_backend`, never the "openbabel" key
DD-221 reserved for Dock2MD's `obabel` subprocess. `doctor` reports a
backend other than the declared one without failing on it.
"""

from __future__ import annotations

import re
from pathlib import Path

import pytest

import dock2md.plip_environment as pe
import dock2md.plip_runner as pr
from dock2md.cli import doctor
from dock2md.dependency_tracking import (
    DEPENDENCY_REGISTRY,
    get_used_dependencies,
    record_use,
    reset_dependency_tracking,
)

REPO = Path(__file__).resolve().parents[2]


@pytest.fixture(autouse=True)
def _clean_tracking():
    reset_dependency_tracking()
    yield
    reset_dependency_tracking()


def _env(version):
    return pe.PLIPEnvironment(
        plip_version="3.0.0", plip_module_path=None,
        openbabel_version=version, openbabel_module_path=None,
        contract_satisfied=pe.CONTRACT_TRUE, declared_plip_pin="3.0.0",
        probe_scope="in_process", probe_pid=0, probe_executable="python",
    )


def test_the_declared_openbabel_matches_every_env_file_pin():
    pins = []
    for env_file in sorted(REPO.glob("environment*.yml")):
        pins += re.findall(r"^\s*-\s*openbabel=([0-9][^\s#]*)",
                           env_file.read_text(encoding="utf-8"), re.M)
    assert pins, "no openbabel pin found in environment*.yml"
    assert set(pins) == {pe.OPENBABEL_DECLARED_VERSION}


def test_backend_is_recorded_under_its_own_key_not_openbabel():
    record_use("openbabel", detail="obabel subprocess")  # Dock2MD's own obabel
    pr._record_plip_openbabel_backend(_env("3.2.1"))

    events = get_used_dependencies()
    assert events["plip_openbabel_backend"].version == "3.2.1"
    assert "differs from declared openbabel=3.1.1" in events["plip_openbabel_backend"].detail
    # DD-221's key is untouched: still the subprocess record, not 3.2.1
    assert events["openbabel"].detail == "obabel subprocess"
    assert events["openbabel"].count == 1


def test_the_declared_package_self_report_is_recorded_as_matching():
    pr._record_plip_openbabel_backend(_env(pe.OPENBABEL_DECLARED_SELF_REPORT))
    detail = get_used_dependencies()["plip_openbabel_backend"].detail
    assert "matches declared openbabel=3.1.1, which reports itself as 3.1.0" in detail


def test_an_unreadable_backend_is_recorded_as_unknown_not_dropped():
    pr._record_plip_openbabel_backend(_env(None))
    event = get_used_dependencies()["plip_openbabel_backend"]
    assert event.version is None
    assert "version unreadable" in event.detail


def test_manifest_and_provenance_carry_the_backend_separately():
    from dock2md.publication_provenance import (
        _DEPENDENCY_DISPLAY_NAMES,
        _DEPENDENCY_RENDER_ORDER,
        _ordered_dependency_items,
    )
    from dock2md.run_manifest import _detect_dependency_versions

    pr._record_plip_openbabel_backend(_env("3.2.1"))
    versions = _detect_dependency_versions()
    assert versions["plip_openbabel_backend"] == "3.2.1"
    assert "openbabel" not in versions  # no obabel subprocess ran here

    assert DEPENDENCY_REGISTRY["plip_openbabel_backend"].display_name == "Open Babel (PLIP backend)"
    assert _DEPENDENCY_DISPLAY_NAMES["plip_openbabel_backend"] == "Open Babel (PLIP backend)"
    order = [k for k, _ in _ordered_dependency_items({"openbabel": "x", "plip": "y",
                                                      "plip_openbabel_backend": "z"})]
    assert order == ["plip", "plip_openbabel_backend", "openbabel"]
    assert "plip_openbabel_backend" in _DEPENDENCY_RENDER_ORDER


@pytest.mark.parametrize("version,status", [
    ("3.1.0", "OK"),       # what the declared conda-forge 3.1.1 package reports
    ("3.2.1", "DIFFERS"),  # Python 3.13 / Colab, or a PyPI wheel
    (None, "UNKNOWN"),
])
def test_doctor_row_reports_the_backend_without_failing_on_it(monkeypatch, capsys, version, status):
    monkeypatch.setattr(pe, "_openbabel_backend", lambda: (version, None, []))
    monkeypatch.setattr(doctor, "_is_available", lambda kind, name: True)

    assert doctor.run_doctor() == 0  # a different backend never fails doctor
    out = capsys.readouterr().out
    assert f"[{status:<7}] env: PLIP's Open Babel backend is the declared version (DN-014)" in out
