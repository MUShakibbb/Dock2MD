"""
test_backend_protocols.py

DD-079, realized: pure-Python structural coverage for the
`PreparationBackend`/`SimulationBackend` Protocol seam and its
registry -- no GROMACS/OpenMM execution needed here (each conformer's
own real behavior is covered separately, in
`test_gromacs_backend.py`/`test_openmm_backend.py`).
"""

from __future__ import annotations

import sys

import pytest

from dock2md.backend_protocols import get_preparation_backend, get_simulation_backend
from dock2md.exceptions import DependencyMissingError
from dock2md.gromacs_backend import GROMACSPreparationBackend, GROMACSSimulationBackend
from dock2md.openmm_backend import OpenMMPreparationBackend, OpenMMSimulationBackend


def test_get_preparation_backend_resolves_gromacs_and_openmm():
    assert get_preparation_backend("gromacs") is GROMACSPreparationBackend
    assert get_preparation_backend("openmm") is OpenMMPreparationBackend


def test_get_simulation_backend_resolves_gromacs_and_openmm():
    assert get_simulation_backend("gromacs") is GROMACSSimulationBackend
    assert get_simulation_backend("openmm") is OpenMMSimulationBackend


def test_get_preparation_backend_unknown_engine_raises():
    with pytest.raises(ValueError, match="Unknown engine"):
        get_preparation_backend("lammps")


def test_get_simulation_backend_unknown_engine_raises():
    with pytest.raises(ValueError, match="Unknown engine"):
        get_simulation_backend("lammps")


@pytest.mark.parametrize("cls", [GROMACSPreparationBackend, OpenMMPreparationBackend])
def test_preparation_backends_declare_identity_and_methods(cls):
    assert isinstance(cls.backend_identity, str)
    assert hasattr(cls, "prepare")
    assert hasattr(cls, "prepare_apo")


@pytest.mark.parametrize("cls", [GROMACSSimulationBackend, OpenMMSimulationBackend])
def test_simulation_backends_declare_identity_and_methods(cls):
    assert isinstance(cls.backend_identity, str)
    assert hasattr(cls, "run_all_stages")


def test_gromacs_and_openmm_backend_identities_are_distinct():
    assert GROMACSPreparationBackend.backend_identity == "gromacs"
    assert OpenMMPreparationBackend.backend_identity == "openmm"
    assert GROMACSSimulationBackend.backend_identity == "gromacs"
    assert OpenMMSimulationBackend.backend_identity == "openmm"


# --------------------------------------------------------------------
# DD-266 (F-14) -- only the selected engine's backend is imported
# --------------------------------------------------------------------

def _make_openmm_unimportable(monkeypatch):
    # `None` in sys.modules makes `import X` raise ImportError (name=X).
    for name in ("openmm", "openmm.app", "openmm.unit", "openmmforcefields",
                 "openmmforcefields.generators"):
        monkeypatch.setitem(sys.modules, name, None)
    # Force a fresh import attempt of the backend module; monkeypatch
    # restores the real entry afterwards so later tests are unaffected.
    monkeypatch.delitem(sys.modules, "dock2md.openmm_backend", raising=False)


def test_gromacs_backends_resolve_without_openmm_installed(monkeypatch):
    """F-14: the documented GROMACS env has no openmm/openmmforcefields."""

    _make_openmm_unimportable(monkeypatch)
    assert get_preparation_backend("gromacs") is GROMACSPreparationBackend
    assert get_simulation_backend("gromacs") is GROMACSSimulationBackend
    assert "dock2md.openmm_backend" not in sys.modules


def test_openmm_backend_without_openmm_is_a_clean_dependency_error(monkeypatch):
    _make_openmm_unimportable(monkeypatch)
    with pytest.raises(DependencyMissingError, match="engine 'openmm' is unavailable"):
        get_preparation_backend("openmm")
    with pytest.raises(DependencyMissingError):
        get_simulation_backend("openmm")


def test_import_error_inside_dock2md_is_not_disguised_as_missing_dependency(monkeypatch):
    import dock2md.backend_protocols as bp

    def boom(name, package=None):
        raise ImportError("synthetic", name="dock2md.some_internal_module")

    monkeypatch.setattr(bp.importlib, "import_module", boom)
    with pytest.raises(ImportError) as info:
        bp.get_preparation_backend("gromacs")
    assert not isinstance(info.value, DependencyMissingError)
