"""
test_acpype_backend.py

Real end-to-end `ACPYPEBackend` validation against the established real
CID 3152 ligand fixture and the real ACPYPE 2023.10.27 install (skipped
if unavailable) -- nothing mocked at the subprocess boundary, per this
project's existing discipline for every other engine adapter/runner.

DD-064A-R: replaces `test_gaff2_backend.py`/`test_amber_to_gromacs_exporter.py`
(GAFF2Backend + AmberToGromacsExporter, both removed). Test bodies below
are the ORIGINAL DD-064A assertions, adapted only where the underlying
tool genuinely differs (backend_identity, diagnostics format,
exporter_identity) -- per explicit instruction, the strongest evidence
the contract survived the implementation swap is that the same
assertions still hold, not a rewritten suite. New tests are added only
for genuinely new ACPYPE-specific behavior (charge rebalancing, ACPYPE's
own version capture), never as a replacement for the originals.
"""

from __future__ import annotations

from pathlib import Path

import pytest
from rdkit import Chem

from dock2md.acpype_backend import ACPYPEBackend
from dock2md.exceptions import ParameterExportError, ParameterizationError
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


# ==========================================================
# Adapted, unchanged in substance, from test_gaff2_backend.py
# ==========================================================


@pytest.mark.slow
def test_real_acpype_parameterization_end_to_end(
    tmp_path, cid3152_rdkit_mol, real_acpype_bin,
):
    if real_acpype_bin is None:
        pytest.skip("real acpype binary not available")

    backend = ACPYPEBackend(acpype_bin=str(real_acpype_bin), timeout=600.0)
    result = backend.parameterize(cid3152_rdkit_mol, tmp_path)

    assert isinstance(result, NativeLigandParameters)
    assert result.backend_identity == "acpype_gaff2"
    assert result.force_field_family == "GAFF2"
    assert result.charge_method == "AM1-BCC"
    assert result.atom_typing_method == "GAFF2"
    assert result.source is ParameterSource.GENERATED
    assert result.net_charge == 0.0

    # Real files, not just claimed paths.
    assert result.topology_path.exists()
    assert result.coordinate_path.exists()
    assert result.topology_path.suffix == ".prmtop"
    assert result.coordinate_path.suffix == ".inpcrd"

    # Provenance is never a bare None/omission.
    assert result.backend_tool_version != "unknown"
    assert result.force_field_version != "unknown"
    assert "2.2.20" in result.force_field_version

    # tleap's own real summary line, parsed from acpype's leap.log --
    # ACPYPE's own top-level acpype.log does NOT preserve this line
    # (confirmed by direct inspection, DD-064A-R); leap.log does.
    assert "Errors=0" in result.backend_run_diagnostics

    prmtop_text = result.topology_path.read_text()
    assert "%FLAG POINTERS" in prmtop_text


@pytest.mark.slow
def test_real_acpype_parameterization_reports_no_penalty_for_this_ligand(
    tmp_path, cid3152_rdkit_mol, real_acpype_bin,
):
    """
    Same real-evidence regression pin as the original GAFF2Backend
    test: the CID 3152 fixture has two non-zero-penalty improper-
    dihedral terms (penalty score = 6.0). Cross-validated identical
    between GAFF2Backend and ACPYPEBackend during DD-064A-R's
    head-to-head comparison -- both call the same underlying
    antechamber/parmchk2.
    """

    if real_acpype_bin is None:
        pytest.skip("real acpype binary not available")

    backend = ACPYPEBackend(acpype_bin=str(real_acpype_bin), timeout=600.0)
    result = backend.parameterize(cid3152_rdkit_mol, tmp_path)

    assert len(result.parameter_quality_notes) >= 1
    assert all("penalty score=" in line for line in result.parameter_quality_notes)


def test_acpype_backend_raises_parameterization_error_on_missing_binary(
    tmp_path, cid3152_rdkit_mol,
):
    backend = ACPYPEBackend(acpype_bin="/nonexistent/acpype")
    with pytest.raises(ParameterizationError):
        backend.parameterize(cid3152_rdkit_mol, tmp_path)


# ==========================================================
# Adapted, unchanged in substance, from test_amber_to_gromacs_exporter.py
# ==========================================================


@pytest.mark.slow
def test_real_acpype_to_gromacs_topology_end_to_end(
    tmp_path, cid3152_rdkit_mol, real_acpype_bin,
):
    if real_acpype_bin is None:
        pytest.skip("real acpype binary not available")

    backend = ACPYPEBackend(acpype_bin=str(real_acpype_bin), timeout=600.0)
    native = backend.parameterize(cid3152_rdkit_mol, tmp_path)
    topology = backend.to_gromacs_topology(native)

    assert isinstance(topology, GromacsLigandTopology)
    assert topology.itp_path.exists()
    assert topology.coordinate_path.exists()
    assert topology.exporter_identity == "acpype_direct"
    assert topology.exporter_tool_identity == "acpype"
    assert topology.exporter_tool_version != "unknown"

    # Provenance chain stays intact through export.
    assert topology.native_parameters is native
    assert topology.native_parameters.backend_identity == "acpype_gaff2"

    itp_text = topology.itp_path.read_text()
    assert "[ moleculetype ]" in itp_text
    assert "[ atoms ]" in itp_text
    assert "[ atomtypes ]" in itp_text

    gro_lines = topology.coordinate_path.read_text().splitlines()
    assert int(gro_lines[1].strip()) == 57  # real, known atom count for this fixture


@pytest.mark.slow
def test_to_gromacs_topology_raises_on_atom_count_mismatch(
    tmp_path, cid3152_rdkit_mol, real_acpype_bin, monkeypatch,
):
    """
    DD-063B Invariant 5, enforced here by reading the native prmtop's
    own %FLAG POINTERS section directly (no ParmEd dependency, unlike
    the original AmberToGromacsExporter -- same check, less code).
    """

    if real_acpype_bin is None:
        pytest.skip("real acpype binary not available")

    backend = ACPYPEBackend(acpype_bin=str(real_acpype_bin), timeout=600.0)
    native = backend.parameterize(cid3152_rdkit_mol, tmp_path)

    import dock2md.acpype_backend as mod

    monkeypatch.setattr(
        mod.ACPYPEBackend, "_read_prmtop_atom_count", staticmethod(lambda p: 999),
    )

    with pytest.raises(ParameterExportError, match="Invariant 5"):
        backend.to_gromacs_topology(native)


# ==========================================================
# New, ACPYPE-specific -- genuinely new capability, not a
# replacement for anything the original suite already covered
# ==========================================================


@pytest.mark.slow
def test_real_acpype_rebalances_am1bcc_charge_to_exact_neutrality(
    tmp_path, cid3152_rdkit_mol, real_acpype_bin,
):
    """
    Real, measured finding from DD-064A-R's comparison: ACPYPE
    explicitly redistributes AM1-BCC's small residual charge drift
    (observed: 0.0009999984) to exact neutrality (0.0000000000) --
    GAFF2Backend never did this (a real DD-063B Invariant 6 gap the
    comparison surfaced, not present in the original suite because the
    original implementation didn't have this behavior to test).
    """

    if real_acpype_bin is None:
        pytest.skip("real acpype binary not available")

    backend = ACPYPEBackend(acpype_bin=str(real_acpype_bin), timeout=600.0)
    result = backend.parameterize(cid3152_rdkit_mol, tmp_path)

    assert "charge rebalanced" in result.backend_run_diagnostics
    assert "0.0000000000" in result.backend_run_diagnostics


@pytest.mark.slow
def test_real_acpype_version_captured_in_diagnostics(
    tmp_path, cid3152_rdkit_mol, real_acpype_bin,
):
    """
    ACPYPE self-reports its own version cleanly (unlike AmberTools
    itself, which has no working --version flag) -- captured in BOTH
    `backend_tool_version` alongside AmberTools (DD-496 / #602) and
    `backend_run_diagnostics`.
    """

    if real_acpype_bin is None:
        pytest.skip("real acpype binary not available")

    backend = ACPYPEBackend(acpype_bin=str(real_acpype_bin), timeout=600.0)
    result = backend.parameterize(cid3152_rdkit_mol, tmp_path)

    assert "acpype 2023.10" in result.backend_run_diagnostics
    assert "2023.10" in result.backend_tool_version
    assert "AmberTools " in result.backend_tool_version
