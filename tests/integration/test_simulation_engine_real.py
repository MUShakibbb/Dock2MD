"""
test_simulation_engine_real.py

Real, end-to-end `SimulationEngine` validation (DD-067) -- nothing
mocked at the subprocess boundary: real `gmx grompp`/`mdrun` for all
four stages (em/nvt/npt/production), for BOTH real backend paths
(ACPYPE/GAFF2, CGenFF/CHARMM36), with real, deliberately short
protocol settings to keep wall-clock time reasonable while still
exercising a genuine `mdrun` per stage (DD-063E's own stated test
strategy: "tiny system, few steps").

Also verifies the full downstream chain: `build_md_stage_detail` ->
`RunManifest.md_stage` -> JSON round-trip -> markdown rendering --
confirming the whole DD-067 provenance chain, not just simulation
execution in isolation.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from dock2md.acpype_backend import ACPYPEBackend
from dock2md.cgenff_backend import CGenFFBackend
from dock2md.execution_policy import ExecutionPolicy
from dock2md.md_ledger import MDLedgerWriter, read_completed_compound_stages
from dock2md.preparation_engine import PreparationEngine
from dock2md.publication_provenance import write_provenance_markdown
from dock2md.run_manifest import RunManifest
from dock2md.simulation_engine import SimulationEngine, build_md_stage_detail

# DD-086: every test here runs a real em/nvt/npt/production pipeline --
# real wall time, excluded from the fast, every-push CI job.
pytestmark = pytest.mark.slow

FIXTURES_DIR = Path(__file__).parent.parent / "fixtures"
_SHORT_PROTOCOL = {
    "temperature_k": 300.0, "pressure_bar": 1.0, "timestep_fs": 2.0,
    "constraints": "h-bonds", "tcoupl": "v-rescale", "pcoupl": "c-rescale",
    "pcoupltype": "isotropic", "production_length_ns": 0.0002,
    "nvt_length_ps": 0.1, "npt_length_ps": 0.1, "em_nsteps": 3000,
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


def _assert_full_chain(prepared, plan, sim_run, tmp_path, gmx_bin, expected_family):
    assert sim_run.stage_status == {
        "em": "completed", "nvt": "completed", "npt": "completed", "production": "completed",
    }
    assert sim_run.authoritative_state.checkpoint_path is not None
    assert len(sim_run.checkpoint_lineage) == 3  # nvt, npt, production (not em)
    assert len(sim_run.commands_executed) == 8  # grompp+mdrun x 4 stages

    md_stage = build_md_stage_detail(prepared, plan, sim_run, gmx_bin=str(gmx_bin), timeout=60.0)
    assert md_stage.force_field_family == expected_family
    assert md_stage.gromacs_version not in (None, "unknown")
    assert len(md_stage.validation_history) > 0
    assert len(md_stage.commands_executed) == 8
    assert md_stage.declared_net_charge == prepared.declared_net_charge
    assert md_stage.actual_net_charge == 0.0

    # Readiness-review finding: ACPYPE/CGenFF's own real tool version
    # and force-field DATA version were computed by NativeLigandParameters
    # but silently dropped before reaching the manifest -- confirmed here
    # against REAL backend output, not a fabricated fixture value.
    assert md_stage.ligand_parameterization is not None
    real_native = prepared.provenance.ligand_topology.native_parameters
    assert md_stage.ligand_parameterization["backend_tool_version"] == real_native.backend_tool_version
    assert md_stage.ligand_parameterization["force_field_version"] == real_native.force_field_version
    assert md_stage.ligand_parameterization["backend_tool_version"]  # real tools always report a real version
    assert md_stage.ligand_parameterization["force_field_version"]

    manifest = RunManifest(command="md_simulate", md_stage=md_stage)
    manifest_path = tmp_path / "run_manifest.json"
    manifest.write(manifest_path)

    payload = json.loads(manifest_path.read_text())
    assert payload["md_stage"]["force_field_family"] == expected_family

    reloaded = RunManifest.from_dict(payload)
    assert reloaded.md_stage.stage_status == md_stage.stage_status
    assert reloaded.md_stage.force_field_family == expected_family

    md_text = tmp_path / "PROVENANCE.md"
    write_provenance_markdown(
        md_text, reloaded, receptor=Path("receptor.pdb"), ligands="CID3152",
        citation_path=tmp_path / "CITATION.txt", run_manifest_path=manifest_path,
    )
    rendered = md_text.read_text()
    assert "## Molecular Dynamics" in rendered
    assert expected_family in rendered
    assert "### Validation history" in rendered
    assert "### Commands executed" in rendered
    assert "Ligand parameterization:" in rendered
    assert reloaded.md_stage.ligand_parameterization["backend_tool_version"] in rendered


def test_real_acpype_simulation_end_to_end(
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

    prep_engine = PreparationEngine(gmx_bin=str(real_gmx_bin), timeout=300.0)
    prepared = prep_engine.prepare(real_receptor_pdb, ligand_topology, docked_ligand_mol, tmp_path / "prep")

    plan = ExecutionPolicy().build_gromacs_plan(prepared, _SHORT_PROTOCOL)

    sim_engine = SimulationEngine(gmx_bin=str(real_gmx_bin), timeout=300.0, nt_override=8)
    ledger_path = tmp_path / "md.ledger.csv"
    with MDLedgerWriter(ledger_path) as ledger:
        sim_run = sim_engine.run_all_stages(
            prepared, plan, tmp_path / "sim", compound_id="CID3152", ledger=ledger,
        )

    assert read_completed_compound_stages(ledger_path) == {
        "CID3152": {"em", "nvt", "npt", "production"},
    }
    _assert_full_chain(prepared, plan, sim_run, tmp_path, real_gmx_bin, "GAFF2")


def test_real_cgenff_simulation_end_to_end(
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

    prep_engine = PreparationEngine(
        gmx_bin=str(real_gmx_bin), timeout=300.0,
        ff_dir_overrides={"CGenFF": real_cgenff_ff_dir},
    )
    prepared = prep_engine.prepare(real_receptor_pdb, ligand_topology, docked_ligand_mol, tmp_path / "prep")

    plan = ExecutionPolicy().build_gromacs_plan(prepared, _SHORT_PROTOCOL)

    sim_engine = SimulationEngine(gmx_bin=str(real_gmx_bin), timeout=300.0, nt_override=8)
    ledger_path = tmp_path / "md.ledger.csv"
    with MDLedgerWriter(ledger_path) as ledger:
        sim_run = sim_engine.run_all_stages(
            prepared, plan, tmp_path / "sim", compound_id="CID3152", ledger=ledger,
        )

    assert read_completed_compound_stages(ledger_path) == {
        "CID3152": {"em", "nvt", "npt", "production"},
    }
    _assert_full_chain(prepared, plan, sim_run, tmp_path, real_gmx_bin, "CGenFF")


def test_em_non_convergence_refuses_to_progress(
    tmp_path, docked_ligand_mol, real_gmx_bin, real_receptor_pdb, real_acpype_bin,
):
    """
    Real, decisive negative-path test: an EM budget too small to
    converge must refuse to progress to NVT -- never silently continue
    with an unconverged system (DD-063C's stage-progression gating).
    """

    if real_gmx_bin is None:
        pytest.skip("real gmx binary not available")
    if real_receptor_pdb is None:
        pytest.skip("real receptor PDB not available")
    if real_acpype_bin is None:
        pytest.skip("real acpype binary not available")

    backend = ACPYPEBackend(acpype_bin=str(real_acpype_bin), timeout=300.0)
    native = backend.parameterize(docked_ligand_mol, tmp_path / "param")
    ligand_topology = backend.to_gromacs_topology(native)

    prep_engine = PreparationEngine(gmx_bin=str(real_gmx_bin), timeout=300.0)
    prepared = prep_engine.prepare(real_receptor_pdb, ligand_topology, docked_ligand_mol, tmp_path / "prep")

    protocol = {**_SHORT_PROTOCOL, "em_nsteps": 5}  # deliberately too few to converge
    plan = ExecutionPolicy().build_gromacs_plan(prepared, protocol)

    from dock2md.exceptions import SimulationError

    sim_engine = SimulationEngine(gmx_bin=str(real_gmx_bin), timeout=60.0, nt_override=8)
    with pytest.raises(SimulationError, match="did not converge"):
        sim_engine.run_all_stages(prepared, plan, tmp_path / "sim_fail")
