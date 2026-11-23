"""
test_protocol_v2_shape.py

Pure-Python (no GROMACS binary) shape/behavior tests for Protocol v2
(DD-151/DD-157): the restraint ladder, the `define` block, the 3-window
restraint-release chain, and `simulation_engine.py`'s v2-only helper
functions. Deliberately a NEW, separate file from
`test_protocol_v1_frozen.py` -- v1's frozen pins are never touched or
extended here (their own docstring says a failing pin means revert or
promote to a new protocol generation, never edit the expected string).
"""

from __future__ import annotations

from pathlib import Path

import pytest

from dock2md.execution_policy import (
    ExecutionPolicy,
    ExecutionPolicyV2ScopeError,
    _STAGES_V2_CANONICAL,
    _STAGES_V2_FALLBACK_5,
)
from dock2md.mdp_generator import generate_mdp_v2, resolve_stage_settings_v2
from dock2md.parameterization_backend import GromacsLigandTopology, NativeLigandParameters, ParameterSource
from dock2md.preparation_engine import PreparationProvenance, PreparedSystem
from dock2md.simulation_engine import _check_em_convergence_v2, _v2_force_constant_for_stage, SimulationRunV2


def _fake_prepared_system(force_field_family: str = "GAFF2", *, with_ligand: bool = True) -> PreparedSystem:
    if with_ligand:
        native = NativeLigandParameters(
            backend_identity="fake", backend_tool_version="1.0",
            force_field_family=force_field_family, force_field_version="1.0",
            charge_method="fake", atom_typing_method="fake",
            source=ParameterSource.GENERATED,
            topology_path=Path("/nonexistent.top"), coordinate_path=Path("/nonexistent.gro"),
            parameter_quality_notes=(), backend_run_diagnostics="fake", net_charge=0.0,
        )
        topology = GromacsLigandTopology(
            itp_path=Path("/nonexistent.itp"), coordinate_path=Path("/nonexistent.gro"),
            exporter_identity="fake", exporter_tool_identity="fake", exporter_tool_version="1.0",
            native_parameters=native,
        )
    else:
        topology = None
    provenance = PreparationProvenance(
        ligand_topology=topology, receptor_source_path=Path("/nonexistent.pdb"),
        receptor_force_field="fake", ions_added={"NA": 0, "CL": 0}, gmx_version="fake",
    )
    return PreparedSystem(
        topology_path=Path("/nonexistent/system.top"), coordinate_path=Path("/nonexistent/system.gro"),
        force_field_family=force_field_family, water_model="tip3p",
        declared_net_charge=0.0, actual_net_charge=0.0, provenance=provenance,
    )


def _v2_plan():
    return ExecutionPolicy().build_gromacs_plan_v2(_fake_prepared_system(), {})


def test_canonical_stage_order_is_eight_invocations():
    assert _STAGES_V2_CANONICAL == (
        "minimize", "solvent_relax", "thermalize", "density_relax",
        "restraint_release_w1", "restraint_release_w2", "restraint_release_w3",
        "production_v2",
    )


def test_fallback_five_stage_sequence_exists_but_is_a_separate_constant():
    """DD-157's cost-fallback stays representable, never silently chosen."""

    assert _STAGES_V2_FALLBACK_5 != _STAGES_V2_CANONICAL
    assert len(_STAGES_V2_FALLBACK_5) == 7
    assert "solvent_relax_thermalize" in _STAGES_V2_FALLBACK_5


def test_build_plan_v2_refuses_apo_systems():
    apo = _fake_prepared_system(with_ligand=False)
    with pytest.raises(ExecutionPolicyV2ScopeError, match="complex"):
        ExecutionPolicy().build_plan_v2(apo, {})


def test_restraint_release_ladder_is_monotonic_decreasing():
    plan = _v2_plan()
    ks = [w.force_constant_kj_mol_nm2 for w in plan.plan.restraint_release]
    assert ks == sorted(ks, reverse=True)
    assert ks == [2000.0, 1000.0, 0.0]


def test_opening_force_constant_is_the_cross_package_consensus():
    plan = _v2_plan()
    assert plan.plan.minimize.force_constant_kj_mol_nm2 == 4000.0
    assert plan.plan.solvent_relax.force_constant_kj_mol_nm2 == 4000.0
    assert plan.plan.thermalize.force_constant_kj_mol_nm2 == 4000.0
    assert plan.plan.density_relax.force_constant_kj_mol_nm2 == 4000.0


@pytest.mark.parametrize("stage", ["minimize", "solvent_relax", "thermalize", "density_relax",
                                    "restraint_release_w1", "restraint_release_w2", "restraint_release_w3"])
def test_define_block_present_for_every_restrained_stage(stage):
    plan = _v2_plan()
    text = generate_mdp_v2(stage, resolve_stage_settings_v2(plan, stage))
    assert "define                  = -DPOSRES -DPOSRES_LIG" in text


def test_define_block_retained_at_w3_zero_force_constant():
    """DD-157 §5: define stays constant through stage 0-4 even at k=0 (w3)."""

    plan = _v2_plan()
    settings = resolve_stage_settings_v2(plan, "restraint_release_w3")
    assert settings["force_constant_kj_mol_nm2"] == 0.0
    text = generate_mdp_v2("restraint_release_w3", settings)
    assert "define" in text


def test_define_block_absent_for_production():
    plan = _v2_plan()
    text = generate_mdp_v2("production_v2", resolve_stage_settings_v2(plan, "production_v2"))
    assert "define" not in text


@pytest.mark.parametrize("stage", ["solvent_relax", "thermalize"])
def test_gen_vel_stages_generate_initial_velocities(stage):
    """
    DD-157 amendment (2026-08-10): solvent_relax now generates initial
    velocities too, not just thermalize -- real DD-151 campaign finding
    (VAL-002's first real v2 run failed solvent_relax with a LINCS
    blow-up under the original gen-vel=no cold-start recipe; an
    isolated diagnostic confirmed gen-vel=yes alone rescues it, and a
    second diagnostic on a chemically/topologically distinct system
    confirmed the change doesn't disturb one that was already stable).
    See docs/DESIGN_DECISIONS.md's DD-157 amendment addendum for the
    full evidence.
    """
    plan = _v2_plan()
    text = generate_mdp_v2(stage, resolve_stage_settings_v2(plan, stage))
    assert "gen-vel                 = yes" in text


@pytest.mark.parametrize("stage", [
    "minimize", "density_relax",
    "restraint_release_w1", "restraint_release_w2", "restraint_release_w3", "production_v2",
])
def test_gen_vel_stays_no_for_every_other_stage(stage):
    """The amendment is scoped to solvent_relax alone -- every other
    stage's gen-vel handling is unchanged (minimize/production_v2 never
    had a gen-vel line at all; the restrained NPT stages stay gen-vel=no,
    inheriting velocities from the prior stage as before)."""
    plan = _v2_plan()
    text = generate_mdp_v2(stage, resolve_stage_settings_v2(plan, stage))
    assert "gen-vel                 = yes" not in text


def test_v1_stage_names_are_rejected_by_v2_functions():
    plan = _v2_plan()
    with pytest.raises(ValueError, match="Unknown v2 stage"):
        resolve_stage_settings_v2(plan, "nvt")
    with pytest.raises(ValueError, match="Unknown v2 stage"):
        generate_mdp_v2("nvt", {})


def test_v2_force_constant_for_stage_matches_the_plan():
    plan = _v2_plan()
    assert _v2_force_constant_for_stage(plan, "minimize") == 4000.0
    assert _v2_force_constant_for_stage(plan, "restraint_release_w2") == 1000.0
    assert _v2_force_constant_for_stage(plan, "production_v2") == 0.0


def test_check_em_convergence_v2_passes_on_real_converged_text():
    run = SimulationRunV2()
    _check_em_convergence_v2("minimize", "Steepest Descents converged to Fmax < 1000 in 1547 steps", run)
    assert "minimize" not in run.stage_status


def test_check_em_convergence_v2_refuses_and_names_solvent_relax_not_nvt():
    run = SimulationRunV2()
    with pytest.raises(Exception, match="solvent_relax"):
        _check_em_convergence_v2(
            "minimize", "Steepest Descents did not converge to Fmax < 1000 in 201 steps.", run,
        )
    assert run.stage_status["minimize"] == "failed"


@pytest.mark.parametrize("stage", [
    "density_relax", "restraint_release_w1", "restraint_release_w2", "restraint_release_w3",
])
def test_refcoord_scaling_com_for_restrained_pressure_coupled_stages(stage):
    """
    DD-157 amendment (2026-08-26, ported to `main` 2026-08-31): every v2
    stage combining active position restraints with pressure coupling
    scales the restraint reference coordinates with the box.

    Real DD-151 campaign finding, not a design preference. VAL-010's
    `density_relax` failed reproducibly (3/3 attempts) with a LINCS
    blow-up preceded by a `Position Rest.` energy runaway while the box
    compressed ~15% under `refcoord-scaling`'s unset/`no` default.
    Controlled single-variable diagnostics with `gmx dump -s`-verified
    active restraints on all five corpus systems then showed reduced
    restraint-energy instability in every case. See
    docs/DESIGN_DECISIONS.md's DD-157 addendum (2026-08-31).
    """
    plan = _v2_plan()
    text = generate_mdp_v2(stage, resolve_stage_settings_v2(plan, stage))
    assert "refcoord-scaling        = com" in text


@pytest.mark.parametrize("stage", ["minimize", "solvent_relax", "thermalize", "production_v2"])
def test_refcoord_scaling_absent_for_every_other_stage(stage):
    """
    The amendment is scoped to stages that actually combine restraints
    with pressure coupling, and this test is what keeps that scope
    honest. `minimize` and `production_v2` never had `pcoupl`;
    `solvent_relax`/`thermalize` (DD-157's `gen-vel` stages) are
    NVT-only -- pressure coupling first turns on at `density_relax`.
    """
    plan = _v2_plan()
    text = generate_mdp_v2(stage, resolve_stage_settings_v2(plan, stage))
    assert "refcoord-scaling" not in text
