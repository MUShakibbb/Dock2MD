"""
test_openff_backend.py

Real end-to-end `OpenFFBackend` validation (DD-064B/DD-081) against the
real, installed OpenFF Toolkit/Interchange stack and the real CID 3152
fixture -- skipped gracefully if `openff.toolkit`/`openff.interchange`
are not importable, nothing mocked at the AM1-BCC-assignment or
Interchange-export boundary, per this project's existing discipline for
every other backend (`test_acpype_backend.py`/`test_cgenff_backend.py`'s
own pattern, mirrored here).

Real, measured numbers this file pins as regression baselines (from the
2026-07-19 DD-081 implementation's own manual re-verification, not
assumed): 28 heavy / 57 total atoms, AM1-BCC assignment takes ~150s
(real semi-empirical QM, not mocked -- these tests are consequently
slow, matching every other real-tool integration test in this suite).
"""

from __future__ import annotations

from pathlib import Path

import pytest
from rdkit import Chem

from dock2md.exceptions import ParameterExportError, ParameterizationError
from dock2md.openff_backend import OpenFFBackend
from dock2md.parameterization_backend import (
    GromacsLigandTopology,
    NativeLigandParameters,
    ParameterSource,
)

FIXTURES_DIR = Path(__file__).parent.parent / "fixtures"


@pytest.fixture
def cid3152_rdkit_mol():
    path = FIXTURES_DIR / "cid3152" / "cid3152_ligand.sdf"
    mol = next(Chem.SDMolSupplier(str(path), removeHs=False))
    assert mol is not None
    return mol


def _skip_if_missing(real_openff_available):
    if not real_openff_available:
        pytest.skip("openff.toolkit/openff.interchange not importable")


# ==========================================================
# parameterize() -- real AM1-BCC assignment + Amber-native export
# ==========================================================


@pytest.mark.slow
def test_real_openff_parameterization_end_to_end(tmp_path, cid3152_rdkit_mol, real_openff_available):
    _skip_if_missing(real_openff_available)

    backend = OpenFFBackend()
    result = backend.parameterize(cid3152_rdkit_mol, tmp_path)

    assert isinstance(result, NativeLigandParameters)
    assert result.backend_identity == "openff"
    assert result.force_field_family == "OpenFF"
    assert result.force_field_version == "openff-2.2.0.offxml"
    assert result.charge_method == "AM1BCC"
    assert result.atom_typing_method == "SMIRNOFF"
    assert result.source is ParameterSource.GENERATED
    assert result.net_charge == 0.0

    # Real files, not just claimed paths.
    assert result.topology_path.exists()
    assert result.coordinate_path.exists()
    assert result.topology_path.suffix == ".prmtop"
    assert result.coordinate_path.suffix == ".inpcrd"

    # Real, known atom count for this ligand (DD-064A/DD-064A-R's own
    # established baseline, confirmed again here for a third, structurally
    # different parameterization ecosystem).
    natom_line = None
    lines = result.topology_path.read_text().splitlines()
    for i, line in enumerate(lines):
        if line.startswith("%FLAG POINTERS"):
            natom_line = lines[i + 2]
            break
    assert natom_line is not None
    assert int(natom_line.split()[0]) == 57

    assert "openff.toolkit" in result.backend_run_diagnostics
    assert "openff.interchange" in result.backend_run_diagnostics


@pytest.mark.slow
def test_real_openff_parameterization_with_custom_offxml(tmp_path, cid3152_rdkit_mol, real_openff_available):
    _skip_if_missing(real_openff_available)

    backend = OpenFFBackend(offxml="openff-2.1.0.offxml")
    result = backend.parameterize(cid3152_rdkit_mol, tmp_path)

    assert result.force_field_version == "openff-2.1.0.offxml"


@pytest.mark.slow
def test_openff_parameterize_raises_on_unknown_offxml(tmp_path, cid3152_rdkit_mol, real_openff_available):
    _skip_if_missing(real_openff_available)

    backend = OpenFFBackend(offxml="not-a-real-force-field.offxml")
    with pytest.raises(ParameterizationError):
        backend.parameterize(cid3152_rdkit_mol, tmp_path)


# ==========================================================
# to_gromacs_topology() -- real Interchange.to_top()/.to_gro() export
# ==========================================================


@pytest.mark.slow
def test_real_openff_to_gromacs_topology_end_to_end(tmp_path, cid3152_rdkit_mol, real_openff_available):
    _skip_if_missing(real_openff_available)

    backend = OpenFFBackend()
    native = backend.parameterize(cid3152_rdkit_mol, tmp_path)
    topology = backend.to_gromacs_topology(native)

    assert isinstance(topology, GromacsLigandTopology)
    assert topology.itp_path.exists()
    assert topology.coordinate_path.exists()
    assert topology.exporter_identity == "openff_interchange_direct"
    assert topology.exporter_tool_identity == "openff.interchange"
    assert topology.native_parameters is native

    # Real DD-063B Invariant 5 confirmation: exported .gro atom count
    # matches the native prmtop's own NATOM.
    gro_lines = topology.coordinate_path.read_text().splitlines()
    assert int(gro_lines[1].strip()) == 57

    top_text = topology.itp_path.read_text()
    assert "[ atomtypes ]" in top_text
    assert "[ moleculetype ]" in top_text or "[ molecules ]" in top_text


def test_to_gromacs_topology_raises_without_cached_interchange(tmp_path):
    """
    `to_gromacs_topology` must be called with a `NativeLigandParameters`
    produced by THIS backend's own `parameterize()` (which caches the
    real Interchange state alongside the prmtop/inpcrd) -- a
    hand-constructed one with no cached `interchange.json` must raise a
    clear, structured error, never crash on a missing-file exception.
    """

    fake_native = NativeLigandParameters(
        backend_identity="openff", backend_tool_version="0.0", force_field_family="OpenFF",
        force_field_version="openff-2.2.0.offxml", charge_method="AM1BCC", atom_typing_method="SMIRNOFF",
        source=ParameterSource.GENERATED,
        topology_path=tmp_path / "ligand.prmtop", coordinate_path=tmp_path / "ligand.inpcrd",
        parameter_quality_notes=(), backend_run_diagnostics="fake", net_charge=0.0,
    )
    (tmp_path / "ligand.prmtop").write_text("fake\n")

    backend = OpenFFBackend()
    with pytest.raises(ParameterizationError, match="interchange.json"):
        backend.to_gromacs_topology(fake_native)
