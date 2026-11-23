"""
test_cgenff_backend.py

Real end-to-end `CGenFFBackend` validation (DD-064D) against the real
donepezil (PubChem CID 3152) `.str`/`.mol2`/`.err` files obtained during
DD-064C's empirical verification, the real, actively-maintained
`Lemkul-Lab/cgenff_charmm2gmx` converter, and the real
`charmm36-feb2026_cgenff-5.0.ff` GROMACS force-field port -- all three
skipped gracefully if unavailable, nothing mocked at the subprocess
boundary, per this project's existing discipline for every other
backend/runner (`test_acpype_backend.py`'s own pattern, mirrored here).

`CGenFFBackend` is `ParameterSource.PROVIDED`-only (DD-064C Q1: no
freely-installable local path exists to generate a `.str` -- Dock2MD
never submits to ParamChem/the CGenFF web service itself), so unlike
`ACPYPEBackend`, there is no "missing binary" failure mode to test --
instead, missing/invalid *input files* (the real analog) are tested.
"""

from __future__ import annotations

from pathlib import Path

import pytest
from rdkit import Chem

from dock2md.cgenff_backend import CGenFFBackend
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


def _make_backend(donepezil_files, ff_dir, script, *, resname="DPZ", timeout=120.0):
    return CGenFFBackend(
        str_path=donepezil_files["str_path"],
        mol2_path=donepezil_files["mol2_path"],
        resname=resname,
        ff_dir=ff_dir,
        cgenff_charmm2gmx_script=script,
        err_path=donepezil_files["err_path"],
        timeout=timeout,
    )


def _skip_if_missing(real_donepezil_cgenff_files, real_cgenff_ff_dir, real_cgenff_charmm2gmx_script):
    if real_donepezil_cgenff_files is None:
        pytest.skip("real donepezil CGenFF .str/.mol2 files not available")
    if real_cgenff_ff_dir is None:
        pytest.skip("real charmm36-feb2026_cgenff-5.0.ff force-field port not available")
    if real_cgenff_charmm2gmx_script is None:
        pytest.skip("real cgenff_charmm2gmx.py script not available")


# ==========================================================
# parameterize() -- native CGenFF state
# ==========================================================


def test_real_cgenff_parameterization_end_to_end(
    tmp_path, cid3152_rdkit_mol,
    real_donepezil_cgenff_files, real_cgenff_ff_dir, real_cgenff_charmm2gmx_script,
):
    _skip_if_missing(real_donepezil_cgenff_files, real_cgenff_ff_dir, real_cgenff_charmm2gmx_script)

    backend = _make_backend(real_donepezil_cgenff_files, real_cgenff_ff_dir, real_cgenff_charmm2gmx_script)
    result = backend.parameterize(cid3152_rdkit_mol, tmp_path)

    assert isinstance(result, NativeLigandParameters)
    assert result.backend_identity == "cgenff_charmm36"
    assert result.force_field_family == "CGenFF"
    assert result.atom_typing_method == "CGenFF"
    assert result.source is ParameterSource.PROVIDED
    assert result.net_charge == 0.0

    # Real files, not just claimed paths.
    assert result.topology_path.exists()
    assert result.coordinate_path.exists()
    assert result.topology_path.suffix == ".str"
    assert result.coordinate_path.suffix == ".mol2"

    # Provenance is never a bare omission -- real .str header values.
    assert result.backend_tool_version == "4.0"
    assert result.force_field_version == "5.0"


def test_real_cgenff_parameterization_captures_both_penalty_guidance_sources(
    tmp_path, cid3152_rdkit_mol,
    real_donepezil_cgenff_files, real_cgenff_ff_dir, real_cgenff_charmm2gmx_script,
):
    """
    DD-064C Q5, made concrete: donepezil's real aggregate penalties
    (param penalty=64.500; charge penalty=22.662, both real, measured,
    top-tier values) AND CGenFF's own in-file penalty-interpretation
    guidance text must both be surfaced verbatim, unreconciled with any
    other source -- never classified, thresholded, or reworded here.
    """

    _skip_if_missing(real_donepezil_cgenff_files, real_cgenff_ff_dir, real_cgenff_charmm2gmx_script)

    backend = _make_backend(real_donepezil_cgenff_files, real_cgenff_ff_dir, real_cgenff_charmm2gmx_script)
    result = backend.parameterize(cid3152_rdkit_mol, tmp_path)

    assert "param penalty=64.500" in result.backend_run_diagnostics
    assert "charge penalty=22.662" in result.backend_run_diagnostics
    assert "mandate extensive validation/optimization" in result.backend_run_diagnostics

    # Real, non-trivial regression pin: 18 non-zero per-parameter
    # penalty lines for this real ligand (confirmed via manual
    # verification before this test was written).
    assert len(result.parameter_quality_notes) == 18
    assert all("penalty=" in line for line in result.parameter_quality_notes)
    # The RESI header line's own aggregate penalties must NOT leak into
    # this tuple (real bug found and fixed while building this backend).
    assert not any(line.startswith("RESI") for line in result.parameter_quality_notes)


def test_real_cgenff_parameterization_preserves_original_identifier(
    tmp_path, cid3152_rdkit_mol,
    real_donepezil_cgenff_files, real_cgenff_ff_dir, real_cgenff_charmm2gmx_script,
):
    """
    DD-064C's residue-name normalization invariant: the original,
    CGenFF-auto-derived mol2 MOLECULE identifier (`pubchem:3152` for
    the real donepezil upload) must never be silently discarded, even
    though it is replaced with a clean, GROMACS-safe name before any
    conversion happens.
    """

    _skip_if_missing(real_donepezil_cgenff_files, real_cgenff_ff_dir, real_cgenff_charmm2gmx_script)

    backend = _make_backend(real_donepezil_cgenff_files, real_cgenff_ff_dir, real_cgenff_charmm2gmx_script)
    result = backend.parameterize(cid3152_rdkit_mol, tmp_path)

    assert "original_mol2_identifier='pubchem:3152'" in result.backend_run_diagnostics
    assert "normalized_to='DPZ'" in result.backend_run_diagnostics

    # The sanitized copy handed back as coordinate_path really has the
    # clean name, not the original one, in its own MOLECULE field.
    sanitized_text = result.coordinate_path.read_text()
    lines = sanitized_text.splitlines()
    molecule_idx = next(i for i, l in enumerate(lines) if l.strip() == "@<TRIPOS>MOLECULE")
    assert lines[molecule_idx + 1].strip() == "DPZ"


def test_real_cgenff_parameterization_captures_err_warnings_when_provided(
    tmp_path, cid3152_rdkit_mol,
    real_donepezil_cgenff_files, real_cgenff_ff_dir, real_cgenff_charmm2gmx_script,
):
    _skip_if_missing(real_donepezil_cgenff_files, real_cgenff_ff_dir, real_cgenff_charmm2gmx_script)

    backend = _make_backend(real_donepezil_cgenff_files, real_cgenff_ff_dir, real_cgenff_charmm2gmx_script)
    result = backend.parameterize(cid3152_rdkit_mol, tmp_path)

    assert ".err warnings:" in result.backend_run_diagnostics
    assert "IMPROPER parameter not in canonical format" in result.backend_run_diagnostics


def test_cgenff_backend_rejects_unsafe_resname(
    real_donepezil_cgenff_files, real_cgenff_ff_dir, real_cgenff_charmm2gmx_script,
):
    """
    No real subprocess/file access needed -- this validation happens
    at construction time, catching the exact bug class this backend's
    design was built around (a residue name that would silently
    truncate/mismatch downstream) before it can ever occur.
    """

    if real_donepezil_cgenff_files is None:
        pytest.skip("real donepezil CGenFF .str/.mol2 files not available")

    with pytest.raises(ParameterizationError, match="GROMACS-safe"):
        CGenFFBackend(
            str_path=real_donepezil_cgenff_files["str_path"],
            mol2_path=real_donepezil_cgenff_files["mol2_path"],
            resname="TOOLONGNAME",
            ff_dir=Path("/nonexistent"),
            cgenff_charmm2gmx_script=Path("/nonexistent/script.py"),
        )


def test_cgenff_backend_raises_on_missing_str_file(tmp_path, cid3152_rdkit_mol):
    backend = CGenFFBackend(
        str_path=Path("/nonexistent/ligand.str"),
        mol2_path=Path("/nonexistent/ligand.mol2"),
        resname="DPZ",
        ff_dir=Path("/nonexistent"),
        cgenff_charmm2gmx_script=Path("/nonexistent/script.py"),
    )
    with pytest.raises(ParameterizationError, match="does not exist"):
        backend.parameterize(cid3152_rdkit_mol, tmp_path)


def test_cgenff_backend_raises_on_heavy_atom_mismatch(
    tmp_path, real_donepezil_cgenff_files, real_cgenff_ff_dir, real_cgenff_charmm2gmx_script,
):
    """
    Consistency check, not chemistry re-derivation (DD-063A): a
    deliberately WRONG rdkit_mol (benzene, 6 heavy atoms) must be
    rejected against the real donepezil .str/.mol2 pair (57 atoms, 31
    heavy) before any subprocess is even invoked.
    """

    if real_donepezil_cgenff_files is None:
        pytest.skip("real donepezil CGenFF .str/.mol2 files not available")

    wrong_mol = Chem.AddHs(Chem.MolFromSmiles("c1ccccc1"))
    backend = CGenFFBackend(
        str_path=real_donepezil_cgenff_files["str_path"],
        mol2_path=real_donepezil_cgenff_files["mol2_path"],
        resname="DPZ",
        ff_dir=real_cgenff_ff_dir or Path("/nonexistent"),
        cgenff_charmm2gmx_script=real_cgenff_charmm2gmx_script or Path("/nonexistent/script.py"),
    )
    with pytest.raises(ParameterizationError, match="does not appear to correspond"):
        backend.parameterize(wrong_mol, tmp_path)


# ==========================================================
# to_gromacs_topology() -- real cgenff_charmm2gmx.py execution
# ==========================================================


def test_real_cgenff_to_gromacs_topology_end_to_end(
    tmp_path, cid3152_rdkit_mol,
    real_donepezil_cgenff_files, real_cgenff_ff_dir, real_cgenff_charmm2gmx_script,
):
    _skip_if_missing(real_donepezil_cgenff_files, real_cgenff_ff_dir, real_cgenff_charmm2gmx_script)

    backend = _make_backend(real_donepezil_cgenff_files, real_cgenff_ff_dir, real_cgenff_charmm2gmx_script)
    native = backend.parameterize(cid3152_rdkit_mol, tmp_path)
    topology = backend.to_gromacs_topology(native)

    assert isinstance(topology, GromacsLigandTopology)
    assert topology.itp_path.exists()
    assert topology.coordinate_path.exists()
    assert topology.exporter_identity == "cgenff_charmm2gmx"
    assert "Lemkul-Lab/cgenff_charmm2gmx" in topology.exporter_tool_identity

    assert topology.native_parameters is native
    assert topology.native_parameters.backend_identity == "cgenff_charmm36"

    # Output files use the caller's clean resname, never the real .str's
    # own RESI token verbatim (a confirmed-unsafe filename in the real
    # data: "pubchem:", colon included).
    assert topology.itp_path.name == "dpz.itp"
    assert topology.coordinate_path.name == "dpz_ini.pdb"

    itp_text = topology.itp_path.read_text()
    assert "[ moleculetype ]" in itp_text
    assert "[ atoms ]" in itp_text
    assert "DPZ" in itp_text
    assert "pubchem" not in itp_text.lower()

    pdb_lines = topology.coordinate_path.read_text().splitlines()
    atom_lines = [l for l in pdb_lines if l.startswith("ATOM") or l.startswith("HETATM")]
    assert len(atom_lines) == 57  # real, known atom count for this ligand
    assert all(" DPZ " in l for l in atom_lines)


def test_to_gromacs_topology_raises_on_atom_count_mismatch(
    tmp_path, cid3152_rdkit_mol,
    real_donepezil_cgenff_files, real_cgenff_ff_dir, real_cgenff_charmm2gmx_script,
    monkeypatch,
):
    """
    DD-063B Invariant 5, enforced by comparing the real .str's own
    RESI-block ATOM-line count against the generated .pdb's real atom
    count -- same shape as ACPYPEBackend's prmtop-vs-.gro cross-check.
    """

    _skip_if_missing(real_donepezil_cgenff_files, real_cgenff_ff_dir, real_cgenff_charmm2gmx_script)

    backend = _make_backend(real_donepezil_cgenff_files, real_cgenff_ff_dir, real_cgenff_charmm2gmx_script)
    native = backend.parameterize(cid3152_rdkit_mol, tmp_path)

    import dock2md.cgenff_backend as mod

    monkeypatch.setattr(mod, "_count_str_atom_lines", lambda *args, **kwargs: 999)

    with pytest.raises(ParameterExportError, match="Invariant 5"):
        backend.to_gromacs_topology(native)
