"""
test_simulation_engine_manifest.py

Pure-Python coverage for `build_md_stage_detail`'s provenance capture
of `protocol.seed` -- no GROMACS binary needed. Real end-to-end
provenance (against actual `SimulationEngine` runs) is separately
covered by `tests/integration/test_simulation_engine_real.py`.

Closes the specific concern raised when `protocol.seed` was added: the
effective seed actually used -- whether the user declared one or
`ExecutionPolicy` fell back to GROMACS's own -1 "randomize per run"
default -- must be traceable in `RunManifest.md_stage`, not left
ambiguous. `derived_parameters`/`validation_history` are built from
`mdp_generator.resolve_stage_settings`'s reassembled per-stage dict
(DD-080: the neutral `ExecutionPlan` plus its GROMACS realization
companion) and `GromacsExecutionPlan.plan.validation_outcomes` (no
per-field allowlist in `simulation_engine.py` itself), so `seed` was
already covered by that existing architecture without further code
changes -- these tests pin that down explicitly.
"""

from __future__ import annotations

from pathlib import Path

from dock2md.execution_policy import ExecutionPolicy
from dock2md.parameterization_backend import (
    GromacsLigandTopology,
    NativeLigandParameters,
    ParameterSource,
)
from dock2md.preparation_engine import PreparationProvenance, PreparedSystem
from dock2md.simulation_engine import SimulationRun, build_md_stage_detail


def _fake_prepared_system() -> PreparedSystem:
    native = NativeLigandParameters(
        backend_identity="fake", backend_tool_version="1.0",
        force_field_family="GAFF2", force_field_version="1.0",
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
        force_field_family="GAFF2", water_model="tip3p",
        declared_net_charge=0.0, actual_net_charge=0.0, provenance=provenance,
    )


def test_manifest_records_default_seed_sentinel_when_not_declared():
    """No `protocol.seed` -> the manifest must show -1 (GROMACS's own
    randomize-per-run default), not omit the field or leave it implicit."""

    prepared = _fake_prepared_system()
    plan = ExecutionPolicy().build_gromacs_plan(prepared, {})
    run = SimulationRun()

    detail = build_md_stage_detail(prepared, plan, run, gmx_bin="/nonexistent/gmx")

    assert detail.derived_parameters["nvt"]["user_declared"]["seed"] == -1.0
    assert detail.derived_parameters["npt"]["user_declared"]["seed"] == -1.0
    assert detail.derived_parameters["production"]["user_declared"]["seed"] == -1.0

    seed_outcomes = [o for o in detail.validation_history if o["field_name"] == "seed"]
    assert {o["stage"] for o in seed_outcomes} == {"nvt", "npt", "production"}
    assert all(o["message"] == "seed=-1: preserved as declared." for o in seed_outcomes)


def test_manifest_records_user_declared_seed():
    """An explicit `protocol.seed` must show up verbatim, not just implied by its absence."""

    prepared = _fake_prepared_system()
    plan = ExecutionPolicy().build_gromacs_plan(prepared, {"seed": 12345})
    run = SimulationRun()

    detail = build_md_stage_detail(prepared, plan, run, gmx_bin="/nonexistent/gmx")

    assert detail.derived_parameters["nvt"]["user_declared"]["seed"] == 12345
    seed_outcome = next(o for o in detail.validation_history if o["field_name"] == "seed" and o["stage"] == "nvt")
    assert seed_outcome["message"] == "seed=12345: preserved as declared."
    assert seed_outcome["authority"] == "user_declared_protocol"


def test_manifest_seed_is_never_classified_as_dock2md_derived():
    """`seed` is the scientist's own declared value (or its documented
    default) -- it must land in `user_declared`, never `dock2md_derived`
    (which is reserved for force-field-policy-table lookups like
    `vdw_modifier`)."""

    prepared = _fake_prepared_system()
    plan = ExecutionPolicy().build_gromacs_plan(prepared, {"seed": 7})
    run = SimulationRun()

    detail = build_md_stage_detail(prepared, plan, run, gmx_bin="/nonexistent/gmx")

    assert "seed" not in detail.derived_parameters["nvt"]["dock2md_derived"]


# ==========================================================
# ligand_parameterization -- ACPYPE/CGenFF tool version + force-field
# DATA version provenance (readiness-review finding: these were
# already computed by NativeLigandParameters but silently dropped
# before reaching the manifest -- a methods section could previously
# report "GAFF2" but not which ACPYPE version parameterized the
# ligand).
# ==========================================================


def _fake_apo_prepared_system() -> PreparedSystem:
    provenance = PreparationProvenance(
        ligand_topology=None, receptor_source_path=Path("/nonexistent.pdb"),
        receptor_force_field="fake", ions_added={"NA": 0, "CL": 0}, gmx_version="fake",
    )
    return PreparedSystem(
        topology_path=Path("/nonexistent/system.top"), coordinate_path=Path("/nonexistent/system.gro"),
        force_field_family="GAFF2", water_model="tip3p",
        declared_net_charge=0.0, actual_net_charge=0.0, provenance=provenance,
    )


def test_manifest_records_ligand_parameterization_tool_and_ff_version():
    prepared = _fake_prepared_system()
    plan = ExecutionPolicy().build_gromacs_plan(prepared, {})
    run = SimulationRun()

    detail = build_md_stage_detail(prepared, plan, run, gmx_bin="/nonexistent/gmx")

    assert detail.ligand_parameterization == {
        "backend_identity": "fake",
        "backend_tool_version": "1.0",
        "force_field_version": "1.0",
        "charge_method": "fake",
        "atom_typing_method": "fake",
        "source": "generated",
        "parameter_quality_notes": [],
    }


def test_manifest_ligand_parameterization_is_none_in_apo_mode():
    """Apo mode never parameterizes a ligand -- `None`, never a placeholder/empty dict."""

    prepared = _fake_apo_prepared_system()
    plan = ExecutionPolicy().build_gromacs_plan(prepared, {})
    run = SimulationRun()

    detail = build_md_stage_detail(prepared, plan, run, gmx_bin="/nonexistent/gmx")

    assert detail.ligand_parameterization is None


# ==========================================================
# solvation -- the resolved, effective solvation configuration plus
# real ion counts, both threaded into the manifest (readiness-review
# follow-up: "the RunManifest should contain the effective solvation
# configuration actually used").
# ==========================================================


def _fake_prepared_system_with_solvation(resolved_solvation: dict) -> PreparedSystem:
    native = NativeLigandParameters(
        backend_identity="fake", backend_tool_version="1.0",
        force_field_family="GAFF2", force_field_version="1.0",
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
        receptor_force_field="fake", ions_added={"NA": 9, "CL": 3}, gmx_version="fake",
        resolved_solvation=resolved_solvation,
    )
    return PreparedSystem(
        topology_path=Path("/nonexistent/system.top"), coordinate_path=Path("/nonexistent/system.gro"),
        force_field_family="GAFF2", water_model="tip3p",
        declared_net_charge=0.0, actual_net_charge=0.0, provenance=provenance,
    )


def test_manifest_records_resolved_solvation_and_real_ion_counts():
    resolved = {
        "box_type": "dodecahedron", "box_distance_nm": 1.5, "water_model": "tip3p",
        "ion_concentration_m": 0.15, "ion_positive": "NA", "ion_negative": "CL",
    }
    prepared = _fake_prepared_system_with_solvation(resolved)
    plan = ExecutionPolicy().build_gromacs_plan(prepared, {})
    run = SimulationRun()

    detail = build_md_stage_detail(prepared, plan, run, gmx_bin="/nonexistent/gmx")

    assert detail.solvation == {**resolved, "ions_added": {"NA": 9, "CL": 3}}


def test_manifest_solvation_is_none_for_a_prepared_system_not_built_by_preparation_engine():
    """A hand-built `PreparedSystem` fixture (`resolved_solvation` never set) -> `None`, not a placeholder."""

    prepared = _fake_prepared_system()
    plan = ExecutionPolicy().build_gromacs_plan(prepared, {})
    run = SimulationRun()

    detail = build_md_stage_detail(prepared, plan, run, gmx_bin="/nonexistent/gmx")

    assert detail.solvation is None


# ==========================================================
# DD-076: `continued_stages` -- real provenance for whether a stage
# reached completion via `mdrun -cpi` continuation or a fresh
# grompp+mdrun.
# ==========================================================


def test_manifest_continued_stages_empty_list_when_nothing_continued():
    prepared = _fake_prepared_system()
    plan = ExecutionPolicy().build_gromacs_plan(prepared, {})
    run = SimulationRun()

    detail = build_md_stage_detail(prepared, plan, run, gmx_bin="/nonexistent/gmx")

    assert detail.continued_stages == []


def test_manifest_records_which_stages_were_continued_via_cpi():
    prepared = _fake_prepared_system()
    plan = ExecutionPolicy().build_gromacs_plan(prepared, {})
    run = SimulationRun()
    run.continued_stages.append("production")

    detail = build_md_stage_detail(prepared, plan, run, gmx_bin="/nonexistent/gmx")

    assert detail.continued_stages == ["production"]


# ==========================================================
# DD-136 addendum / DD-137: authorship classification
# ==========================================================


def test_every_force_field_policy_field_is_classified_as_dock2md_derived():
    """
    The authorship split must never attribute a force-field-derived
    value to the scientist.

    Asserted against `ForceFieldPolicy`'s own fields rather than a
    literal list, because a literal list is precisely what failed:
    the previous hand-written set named three keys, DD-136 added
    `cutoff_nm`, and nothing broke -- the new key silently fell to the
    `user_declared` side and PROVENANCE.md began reporting a
    force-field-derived cutoff as a user choice. A test that pinned the
    old three names would have kept passing through that regression.
    """

    import dataclasses

    from dock2md.force_field_policy import ForceFieldPolicy
    from dock2md.simulation_engine import _DOCK2MD_DERIVED_KEYS

    for field_def in dataclasses.fields(ForceFieldPolicy):
        assert field_def.name in _DOCK2MD_DERIVED_KEYS, (
            f"{field_def.name} is supplied by ForceFieldPolicy but would be "
            "reported as user-specified"
        )


def test_cutoff_is_reported_as_derived_not_user_specified():
    """The concrete instance of the above, stated for the record."""

    from dock2md.simulation_engine import _DOCK2MD_DERIVED_KEYS

    assert "cutoff_nm" in _DOCK2MD_DERIVED_KEYS


# ==========================================================
# DD-138: advanced parameters reach provenance with correct authorship
# ==========================================================


def test_advanced_overrides_are_reported_as_user_specified():
    prepared = _fake_prepared_system()
    plan = ExecutionPolicy().build_gromacs_plan(prepared, {"advanced": {
        "tau_t_ps": 0.5, "tau_p_ps": 5.0, "energy_output_interval_ps": 4.0,
    }})
    detail = build_md_stage_detail(prepared, plan, SimulationRun(), gmx_bin="/nonexistent/gmx")
    declared = detail.derived_parameters["production"]["user_declared"]
    assert declared["tau_t_ps"] == 0.5
    assert declared["tau_p_ps"] == 5.0
    assert declared["energy_output_interval_ps"] == 4.0


def test_cutoff_authorship_follows_who_actually_chose_it():
    """
    The cutoff is the only settings key whose authorship is not fixed.
    Reporting a user-chosen cutoff as Dock2MD-derived is the same class
    of misattribution DD-137 fixed in the opposite direction, so both
    directions are pinned here.
    """

    prepared = _fake_prepared_system()

    default_plan = ExecutionPolicy().build_gromacs_plan(prepared, {})
    default_detail = build_md_stage_detail(
        prepared, default_plan, SimulationRun(), gmx_bin="/nonexistent/gmx",
    )
    default_split = default_detail.derived_parameters["production"]
    assert "cutoff_nm" in default_split["dock2md_derived"]
    assert "cutoff_nm" not in default_split["user_declared"]

    override_plan = ExecutionPolicy().build_gromacs_plan(
        prepared, {"advanced": {"cutoff_nm": 1.4}},
    )
    override_detail = build_md_stage_detail(
        prepared, override_plan, SimulationRun(), gmx_bin="/nonexistent/gmx",
    )
    override_split = override_detail.derived_parameters["production"]
    assert override_split["user_declared"]["cutoff_nm"] == 1.4
    assert "cutoff_nm" not in override_split["dock2md_derived"]


def test_internal_override_bookkeeping_is_not_reported():
    """
    `cutoff_override_nm` exists only to carry authorship between
    layers. It must not appear in provenance as if it were a second,
    separate parameter a reader has to reconcile with `cutoff_nm`.
    """

    prepared = _fake_prepared_system()
    plan = ExecutionPolicy().build_gromacs_plan(prepared, {"advanced": {"cutoff_nm": 1.4}})
    detail = build_md_stage_detail(prepared, plan, SimulationRun(), gmx_bin="/nonexistent/gmx")
    for split in detail.derived_parameters.values():
        assert "cutoff_override_nm" not in split["user_declared"]
        assert "cutoff_override_nm" not in split["dock2md_derived"]
