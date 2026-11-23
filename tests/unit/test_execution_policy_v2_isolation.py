"""
test_execution_policy_v2_isolation.py

Proves v1's own build methods (`ExecutionPolicy.build_plan`/
`build_gromacs_plan`) never misinterpret Protocol v2 keys -- since
`_stage_settings` reads only specific named keys, a `protocol["v2"]`
sub-dict or `protocol["version"]` string is simply never touched by
the v1 path. Locks that down explicitly rather than leaving it
implicit, per the implementation plan's isolation mandate.
"""

from __future__ import annotations

from pathlib import Path

from dock2md.execution_policy import EMProtocol, ExecutionPlan, ExecutionPolicy, MDStageProtocol
from dock2md.parameterization_backend import GromacsLigandTopology, NativeLigandParameters, ParameterSource
from dock2md.preparation_engine import PreparationProvenance, PreparedSystem


def _fake_prepared_system(force_field_family: str = "GAFF2") -> PreparedSystem:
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
    provenance = PreparationProvenance(
        ligand_topology=topology, receptor_source_path=Path("/nonexistent.pdb"),
        receptor_force_field="fake", ions_added={"NA": 0, "CL": 0}, gmx_version="fake",
    )
    return PreparedSystem(
        topology_path=Path("/nonexistent/system.top"), coordinate_path=Path("/nonexistent/system.gro"),
        force_field_family=force_field_family, water_model="tip3p",
        declared_net_charge=0.0, actual_net_charge=0.0, provenance=provenance,
    )


def test_v1_build_plan_produces_identical_output_regardless_of_v2_keys():
    """A `protocol["version"]`/`protocol["v2"]` sub-dict, however it is
    populated, must never change v1's own regenerated plan -- v1's
    `_stage_settings` reads only its own named keys and never inspects
    either one."""

    prepared = _fake_prepared_system()
    plan_without_v2_keys = ExecutionPolicy().build_plan(prepared, {})
    plan_with_v2_keys = ExecutionPolicy().build_plan(prepared, {
        "version": "v2",
        "v2": {"opening_force_constant_kj_mol_nm2": 5000.0, "restraint_release_ks": [2000.0, 1000.0, 0.0]},
    })

    assert plan_without_v2_keys == plan_with_v2_keys


def test_v1_build_gromacs_plan_produces_identical_output_regardless_of_v2_keys():
    prepared = _fake_prepared_system()
    plan_without_v2_keys = ExecutionPolicy().build_gromacs_plan(prepared, {})
    plan_with_v2_keys = ExecutionPolicy().build_gromacs_plan(prepared, {
        "version": "v2",
        "v2": {"stage_sequence": "5stage_fallback"},
    })

    assert plan_without_v2_keys == plan_with_v2_keys


def test_v1_execution_plan_never_gains_a_restraint_field():
    """`ExecutionPlan` (v1) has exactly the four DD-080 stage fields --
    no restraint/force-constant field exists on it at all, confirming
    v2's dataclasses were added as NEW, separate classes rather than
    fields bolted onto this one."""

    field_names = {f.name for f in ExecutionPlan.__dataclass_fields__.values()}
    assert field_names == {
        "force_field_family", "em", "nvt", "npt", "production",
        "validation_outcomes", "stage_progression_criteria",
    }
    assert not any("restraint" in name or "posres" in name for name in field_names)


def test_v1_stage_protocol_dataclasses_carry_no_restraint_fields():
    em_fields = {f.name for f in EMProtocol.__dataclass_fields__.values()}
    md_fields = {f.name for f in MDStageProtocol.__dataclass_fields__.values()}
    assert not any("restraint" in name or "force_constant" in name or "posres" in name for name in em_fields)
    assert not any("restraint" in name or "force_constant" in name or "posres" in name for name in md_fields)
