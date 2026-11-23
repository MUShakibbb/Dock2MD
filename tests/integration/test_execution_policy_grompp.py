"""
test_execution_policy_grompp.py

Real, end-to-end proof that `ExecutionPolicy`/`mdp_generator.py`'s
output is genuinely valid GROMACS input (DD-066) -- not merely
well-formed text. `ExecutionPolicy` and `mdp_generator.generate_mdp`
themselves never invoke GROMACS -- confirmed directly: neither module
imports `subprocess` at all. The real `gmx grompp` call in this file
is made by the TEST itself, exactly mirroring how DD-066's own manual
verification was performed, keeping the "ExecutionPolicy must not
invoke GROMACS" boundary intact while still validating the real output
against the real tool.

Reuses `test_preparation_engine.py`'s exact `docked_ligand_mol`
construction (same real complex, same template-based bond-order
assignment) and both real backend paths, so results are directly
comparable to DD-065's own real, established findings.
"""

from __future__ import annotations

import subprocess
from pathlib import Path

import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from dock2md.acpype_backend import ACPYPEBackend
from dock2md.cgenff_backend import CGenFFBackend
from dock2md.execution_policy import ExecutionPolicy
from dock2md.mdp_generator import generate_mdp, resolve_stage_settings
from dock2md.preparation_engine import PreparationEngine

# DD-086: both tests here run a real grompp pass for every stage --
# real wall time, excluded from the fast, every-push CI job.
pytestmark = pytest.mark.slow

FIXTURES_DIR = Path(__file__).parent.parent / "fixtures"
_PROTOCOL = {
    "temperature_k": 300.0, "pressure_bar": 1.0, "timestep_fs": 2.0,
    "constraints": "h-bonds", "tcoupl": "v-rescale", "pcoupl": "c-rescale",
    "pcoupltype": "isotropic", "production_length_ns": 0.1,
    "nvt_length_ps": 10.0, "npt_length_ps": 10.0, "em_nsteps": 2000,
}


@pytest.fixture
def docked_ligand_mol(real_docked_complex_pdb):
    if real_docked_complex_pdb is None:
        pytest.skip("real docked complex PDB not available")

    template = next(iter(Chem.SDMolSupplier(
        str(FIXTURES_DIR / "cid3152" / "cid3152_ligand.sdf"), removeHs=False,
    )))
    het_lines = [line for line in open(real_docked_complex_pdb) if line.startswith("HETATM")]
    raw_mol = Chem.MolFromPDBBlock("".join(het_lines), sanitize=False, removeHs=False)
    mol = AllChem.AssignBondOrdersFromTemplate(template, raw_mol)
    Chem.SanitizeMol(mol)
    return mol


def _grompp_ok(gmx_bin: Path, mdp_path: Path, coord_path: Path, top_path: Path, workspace: Path, out_name: str) -> bool:
    cmd = [
        str(gmx_bin), "grompp", "-f", str(mdp_path), "-c", str(coord_path),
        "-p", str(top_path), "-o", str(workspace / out_name), "-maxwarn", "5",
    ]
    result = subprocess.run(cmd, cwd=workspace, capture_output=True, text=True, timeout=120)
    if result.returncode != 0:
        print(result.stdout[-2000:])
        print(result.stderr[-2000:])
    return result.returncode == 0


def test_real_acpype_execution_plan_all_stages_pass_grompp(
    tmp_path, docked_ligand_mol, real_gmx_bin, real_receptor_pdb, real_acpype_bin,
):
    if real_gmx_bin is None:
        pytest.skip("real gmx binary not available")
    if real_receptor_pdb is None:
        pytest.skip("real receptor PDB not available")
    if real_acpype_bin is None:
        pytest.skip("real acpype binary not available")

    backend = ACPYPEBackend(acpype_bin=str(real_acpype_bin), timeout=300.0)
    native = backend.parameterize(docked_ligand_mol, tmp_path / "param")
    ligand_topology = backend.to_gromacs_topology(native)

    engine = PreparationEngine(gmx_bin=str(real_gmx_bin), timeout=300.0)
    prepared = engine.prepare(real_receptor_pdb, ligand_topology, docked_ligand_mol, tmp_path / "prep")

    plan = ExecutionPolicy().build_gromacs_plan(prepared, _PROTOCOL)
    assert len(plan.plan.validation_outcomes) > 0

    mdp_ws = tmp_path / "mdp"
    mdp_ws.mkdir()
    for stage in ("em", "nvt", "npt", "production"):
        mdp_text = generate_mdp(stage, resolve_stage_settings(plan, stage))
        mdp_path = mdp_ws / f"{stage}.mdp"
        mdp_path.write_text(mdp_text)
        assert _grompp_ok(
            real_gmx_bin, mdp_path, prepared.coordinate_path, prepared.topology_path,
            mdp_ws, f"{stage}.tpr",
        ), f"gmx grompp failed for real GAFF2/ACPYPE stage '{stage}'"


def test_real_cgenff_execution_plan_all_stages_pass_grompp(
    tmp_path, docked_ligand_mol, real_gmx_bin, real_receptor_pdb,
    real_donepezil_cgenff_files, real_cgenff_ff_dir, real_cgenff_charmm2gmx_script,
):
    if real_gmx_bin is None:
        pytest.skip("real gmx binary not available")
    if real_receptor_pdb is None:
        pytest.skip("real receptor PDB not available")
    if real_donepezil_cgenff_files is None:
        pytest.skip("real donepezil CGenFF .str/.mol2 files not available")
    if real_cgenff_ff_dir is None:
        pytest.skip("real charmm36-feb2026_cgenff-5.0.ff force-field port not available")
    if real_cgenff_charmm2gmx_script is None:
        pytest.skip("real cgenff_charmm2gmx.py script not available")

    backend = CGenFFBackend(
        str_path=real_donepezil_cgenff_files["str_path"],
        mol2_path=real_donepezil_cgenff_files["mol2_path"],
        resname="DPZ", ff_dir=real_cgenff_ff_dir,
        cgenff_charmm2gmx_script=real_cgenff_charmm2gmx_script,
        err_path=real_donepezil_cgenff_files["err_path"], timeout=120.0,
    )
    native = backend.parameterize(docked_ligand_mol, tmp_path / "param")
    ligand_topology = backend.to_gromacs_topology(native)

    engine = PreparationEngine(
        gmx_bin=str(real_gmx_bin), timeout=300.0,
        ff_dir_overrides={"CGenFF": real_cgenff_ff_dir},
    )
    prepared = engine.prepare(real_receptor_pdb, ligand_topology, docked_ligand_mol, tmp_path / "prep")

    plan = ExecutionPolicy().build_gromacs_plan(prepared, _PROTOCOL)

    # Real, family-specific confirmation: CHARMM36's own documented
    # convention (Force-switch + rvdw-switch, no dispersion correction)
    # is actually what got planned, not GAFF2's.
    nvt_settings = resolve_stage_settings(plan, "nvt")
    assert nvt_settings["vdw_modifier"] == "Force-switch"
    assert nvt_settings["rvdw_switch_nm"] == 1.0

    mdp_ws = tmp_path / "mdp"
    mdp_ws.mkdir()
    for stage in ("em", "nvt", "npt", "production"):
        mdp_text = generate_mdp(stage, resolve_stage_settings(plan, stage))
        mdp_path = mdp_ws / f"{stage}.mdp"
        mdp_path.write_text(mdp_text)
        assert "rvdw-switch             = 1.0" in mdp_text
        assert _grompp_ok(
            real_gmx_bin, mdp_path, prepared.coordinate_path, prepared.topology_path,
            mdp_ws, f"{stage}.tpr",
        ), f"gmx grompp failed for real CGenFF/CHARMM36 stage '{stage}'"
