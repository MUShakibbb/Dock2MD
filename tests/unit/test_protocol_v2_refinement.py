"""
Unit tests for Protocol v2 refinements:
1. Receptor-aligned, PBC-unwrapped `_ligand_heavy_atom_rmsd_nm` gate.
2. `solvent_relax` 100 K cold start + `thermalize` continuation & linear annealing ramp.
3. CHARMM-GUI / GROMACS-consensus restraint force-constant ladder (1000 -> 400 -> 100 -> 0).
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

from dock2md.execution_policy import ExecutionPolicy
from dock2md.mdp_generator import generate_mdp_v2, resolve_stage_settings_v2
from dock2md.parameterization_backend import (
    GromacsLigandTopology,
    NativeLigandParameters,
    ParameterSource,
)
from dock2md.preparation_engine import PreparationProvenance, PreparedSystem
from dock2md.simulation_engine import _ligand_heavy_atom_rmsd_nm


def _fake_prepared_system() -> PreparedSystem:
    native = NativeLigandParameters(
        backend_identity="fake",
        backend_tool_version="1.0",
        force_field_family="GAFF2",
        force_field_version="1.0",
        charge_method="fake",
        atom_typing_method="fake",
        source=ParameterSource.GENERATED,
        topology_path=Path("/nonexistent.top"),
        coordinate_path=Path("/nonexistent.gro"),
        parameter_quality_notes=(),
        backend_run_diagnostics="fake",
        net_charge=0.0,
    )
    topology = GromacsLigandTopology(
        itp_path=Path("/nonexistent.itp"),
        coordinate_path=Path("/nonexistent.gro"),
        exporter_identity="fake",
        exporter_tool_identity="fake",
        exporter_tool_version="1.0",
        native_parameters=native,
    )
    provenance = PreparationProvenance(
        ligand_topology=topology,
        receptor_source_path=Path("/nonexistent.pdb"),
        receptor_force_field="fake",
        ions_added={"NA": 0, "CL": 0},
        gmx_version="fake",
    )
    return PreparedSystem(
        topology_path=Path("/nonexistent/system.top"),
        coordinate_path=Path("/nonexistent/system.gro"),
        force_field_family="GAFF2",
        water_model="tip3p",
        declared_net_charge=0.0,
        actual_net_charge=0.0,
        provenance=provenance,
    )


def _write_gro(
    path: Path,
    protein_ca_nm: np.ndarray,
    ligand_heavy_nm: np.ndarray,
    box_nm: tuple[float, float, float] = (8.0, 8.0, 8.0),
) -> None:
    lines = ["synthetic complex", f"{len(protein_ca_nm) + len(ligand_heavy_nm):5d}"]
    atom_id = 1
    for i, xyz in enumerate(protein_ca_nm, start=1):
        lines.append(
            f"{i:5d}{'ALA':<5s}{'CA':>5s}{atom_id:5d}{xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}"
        )
        atom_id += 1
    lig_resid = len(protein_ca_nm) + 1
    for j, xyz in enumerate(ligand_heavy_nm, start=1):
        lines.append(
            f"{lig_resid:5d}{'MOL':<5s}{f'C{j}':>5s}{atom_id:5d}{xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}"
        )
        atom_id += 1
    lines.append(f"   {box_nm[0]:.5f}   {box_nm[1]:.5f}   {box_nm[2]:.5f}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def test_rmsd_gate_ignores_whole_complex_rigid_translation_and_rotation(tmp_path):
    prot = np.array([
        [2.0, 2.0, 2.0],
        [2.38, 2.0, 2.0],
        [2.38, 2.38, 2.0],
        [2.0, 2.38, 2.38],
    ])
    lig = np.array([
        [2.2, 2.2, 2.5],
        [2.35, 2.2, 2.5],
        [2.2, 2.35, 2.5],
    ])
    rot_90_z = np.array([[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]])
    shift = np.array([2.0, 1.5, 1.0])
    prot_cur = prot @ rot_90_z.T + shift
    lig_cur = lig @ rot_90_z.T + shift

    ref_gro = tmp_path / "ref.gro"
    cur_gro = tmp_path / "cur.gro"
    _write_gro(ref_gro, prot, lig)
    _write_gro(cur_gro, prot_cur, lig_cur)

    assert _ligand_heavy_atom_rmsd_nm(ref_gro, cur_gro, "MOL") < 1e-3


def test_rmsd_gate_handles_ligand_wrapped_across_periodic_boundary(tmp_path):
    box_l = 8.0
    prot = np.array([
        [0.5, 4.0, 4.0],
        [0.88, 4.0, 4.0],
        [0.88, 4.38, 4.0],
        [0.5, 4.38, 4.38],
    ])
    lig = np.array([
        [0.7, 4.1, 4.1],
        [0.85, 4.1, 4.1],
        [0.7, 4.25, 4.1],
    ])
    lig_wrapped = lig.copy()
    lig_wrapped[:, 0] += box_l  # ligand jumped +box_L across PBC relative to receptor

    ref_gro = tmp_path / "ref_pbc.gro"
    cur_gro = tmp_path / "cur_pbc.gro"
    _write_gro(ref_gro, prot, lig, box_nm=(box_l, box_l, box_l))
    _write_gro(cur_gro, prot, lig_wrapped, box_nm=(box_l, box_l, box_l))

    assert _ligand_heavy_atom_rmsd_nm(ref_gro, cur_gro, "MOL") < 1e-4


def test_rmsd_gate_catches_real_ligand_displacement_relative_to_pocket(tmp_path):
    prot = np.array([
        [3.0, 3.0, 3.0],
        [3.38, 3.0, 3.0],
        [3.38, 3.38, 3.0],
        [3.0, 3.38, 3.38],
    ])
    lig = np.array([
        [3.2, 3.2, 3.4],
        [3.35, 3.2, 3.4],
        [3.2, 3.35, 3.4],
    ])
    lig_escaped = lig + np.array([0.50, 0.0, 0.0])

    ref_gro = tmp_path / "ref_disp.gro"
    cur_gro = tmp_path / "cur_disp.gro"
    _write_gro(ref_gro, prot, lig)
    _write_gro(cur_gro, prot, lig_escaped)

    assert _ligand_heavy_atom_rmsd_nm(ref_gro, cur_gro, "MOL") == pytest.approx(0.50, abs=1e-3)


def test_rmsd_gate_falls_back_cleanly_for_ligand_only_gro(tmp_path):
    lig = np.array([
        [1.0, 1.0, 1.0],
        [1.15, 1.0, 1.0],
        [1.0, 1.15, 1.0],
    ])
    ref_gro = tmp_path / "lig_ref.gro"
    cur_gro = tmp_path / "lig_cur.gro"
    _write_gro(ref_gro, np.empty((0, 3)), lig)
    _write_gro(cur_gro, np.empty((0, 3)), lig + np.array([0.1, 0.0, 0.0]))

    assert _ligand_heavy_atom_rmsd_nm(ref_gro, cur_gro, "MOL") == pytest.approx(0.10, abs=1e-3)


def test_rmsd_gate_handles_multichain_dimer_near_half_box_without_flip(tmp_path):
    # Reproduces the half-box COM hazard in a 6.0 nm box: chain B sits > L/2
    # (3.14 nm) past the ligand while still in contact with chain A (0.86 nm gap,
    # > 0.8 nm split threshold), and wraps across +box_l in cur. Nearest-contact
    # cluster linking must preserve exact complex geometry without an L/2 flip.
    box_l = 6.0
    chain_a = np.array([
        [1.0, 2.0, 2.0],
        [1.38, 2.0, 2.0],
        [1.76, 2.0, 2.0],
        [2.14, 2.0, 2.0],
    ])
    chain_b = np.array([
        [3.00, 2.0, 2.0],
        [3.38, 2.0, 2.0],
        [3.76, 2.0, 2.0],
        [4.14, 2.0, 2.0],
        [4.52, 2.0, 2.0],
        [4.90, 2.0, 2.0],
        [5.28, 2.0, 2.0],
    ])
    lig = np.array([
        [0.95, 2.2, 2.2],
        [1.10, 2.2, 2.2],
        [0.95, 2.35, 2.2],
    ])
    prot_ref = np.vstack([chain_a, chain_b])
    prot_cur = np.vstack([chain_a, chain_b + np.array([box_l, 0.0, 0.0])])

    ref_gro = tmp_path / "dimer_ref.gro"
    cur_gro = tmp_path / "dimer_cur.gro"
    _write_gro(ref_gro, prot_ref, lig, box_nm=(box_l, box_l, box_l))
    _write_gro(cur_gro, prot_cur, lig, box_nm=(box_l, box_l, box_l))

    assert _ligand_heavy_atom_rmsd_nm(ref_gro, cur_gro, "MOL") < 1e-4


def test_rmsd_gate_handles_zero_box_gro_cleanly(tmp_path):
    prot = np.array([
        [2.0, 2.0, 2.0],
        [2.38, 2.0, 2.0],
        [2.38, 2.38, 2.0],
    ])
    lig = np.array([
        [2.2, 2.2, 2.3],
        [2.35, 2.2, 2.3],
        [2.2, 2.35, 2.3],
    ])
    ref_gro = tmp_path / "zerobox_ref.gro"
    cur_gro = tmp_path / "zerobox_cur.gro"
    _write_gro(ref_gro, prot, lig, box_nm=(0.0, 0.0, 0.0))
    _write_gro(cur_gro, prot + np.array([1.0, 0.0, 0.0]), lig + np.array([1.0, 0.0, 0.0]), box_nm=(0.0, 0.0, 0.0))

    assert _ligand_heavy_atom_rmsd_nm(ref_gro, cur_gro, "MOL") < 1e-4


def test_solvent_relax_starts_at_100k_and_clamps_for_cold_targets():
    plan_300 = ExecutionPolicy().build_gromacs_plan_v2(_fake_prepared_system(), {"temperature_k": 300.0})
    mdp_300 = generate_mdp_v2("solvent_relax", resolve_stage_settings_v2(plan_300, "solvent_relax"))
    assert "ref-t                   = 100.0 100.0" in mdp_300
    assert "gen-temp                = 100.0" in mdp_300
    assert "gen-vel                 = yes" in mdp_300
    assert "continuation            = no" in mdp_300
    assert "annealing" not in mdp_300

    plan_50 = ExecutionPolicy().build_gromacs_plan_v2(_fake_prepared_system(), {"temperature_k": 50.0})
    mdp_50 = generate_mdp_v2("solvent_relax", resolve_stage_settings_v2(plan_50, "solvent_relax"))
    assert "ref-t                   = 50.0 50.0" in mdp_50
    assert "gen-temp                = 50.0" in mdp_50


def test_thermalize_continues_and_ramps_linearly_to_target_temperature():
    plan = ExecutionPolicy().build_gromacs_plan_v2(_fake_prepared_system(), {"temperature_k": 300.0})
    mdp = generate_mdp_v2("thermalize", resolve_stage_settings_v2(plan, "thermalize"))
    assert "gen-vel                 = no" in mdp
    assert "continuation            = yes" in mdp
    assert "ref-t                   = 300.0 300.0" in mdp
    assert "annealing               = single single" in mdp
    assert "annealing-npoints       = 3 3" in mdp
    assert "annealing-time          = 0 200.0 250.0 0 200.0 250.0" in mdp
    assert "annealing-temp          = 100.0 300.0 300.0 100.0 300.0 300.0" in mdp

    plan_80 = ExecutionPolicy().build_gromacs_plan_v2(_fake_prepared_system(), {"temperature_k": 80.0})
    mdp_80 = generate_mdp_v2("thermalize", resolve_stage_settings_v2(plan_80, "thermalize"))
    assert "annealing" not in mdp_80


@pytest.mark.parametrize("stage", ["density_relax", "restraint_release_w1", "restraint_release_w2", "restraint_release_w3", "production_v2"])
def test_post_thermalize_stages_never_emit_annealing_or_gen_vel(stage):
    plan = ExecutionPolicy().build_gromacs_plan_v2(_fake_prepared_system(), {"temperature_k": 300.0})
    mdp = generate_mdp_v2(stage, resolve_stage_settings_v2(plan, stage))
    assert "annealing" not in mdp
    assert "gen-vel                 = yes" not in mdp
