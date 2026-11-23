"""
test_execution_policy.py

Real, pure-Python validation of `ExecutionPolicy`/`ScientificValidator`/
`ValidationOutcome` (DD-066) -- no GROMACS binary needed, matching
DD-063E's own stated test strategy for this layer ("Pure-Python unit
tests, no GROMACS binary needed -- Type A/C/D enforcement"). The
generated `.mdp` output itself is verified against a real `gmx grompp`
run separately, in `tests/integration/test_execution_policy_grompp.py`.

DD-080 coverage: `ExecutionPlan` is engine-neutral (no GROMACS-specific
value lives on it); `GromacsCouplingRealization`/`GromacsExecutionPlan`
are the separate, composed GROMACS realization objects. Coverage that
used to assert directly on `plan.per_stage_mdp_settings` (vdw_modifier/
dispersion_correction/tcoupl/pcoupl) now asserts on the merged dict
`mdp_generator.resolve_stage_settings` reassembles from these pieces --
the layer that value actually belongs to since this refactor.
"""

from __future__ import annotations

import dataclasses

import pytest

from dock2md.execution_policy import (
    EMProtocol,
    ExecutionPlan,
    ExecutionPolicy,
    GromacsCouplingRealization,
    GromacsExecutionPlan,
    MDStageProtocol,
    ScientificValidator,
    ValidationAuthority,
    ValidationOutcome,
    ValidationType,
)
from dock2md.exceptions import ExecutionPolicyError
from dock2md.force_field_policy import ForceFieldPolicy
from dock2md.mdp_generator import resolve_stage_settings


# ==========================================================
# ValidationOutcome's structural citation gate (DD-063C)
# ==========================================================


def test_type_c_outcome_requires_citation():
    with pytest.raises(ExecutionPolicyError, match="citation gate"):
        ValidationOutcome(
            validation_type=ValidationType.C,
            authority=ValidationAuthority.PUBLISHED_SCIENTIFIC_CONSENSUS,
            stage="production", field_name="tcoupl", message="x",
        )


def test_non_type_c_outcome_forbids_citation():
    with pytest.raises(ExecutionPolicyError, match="Only Type C"):
        ValidationOutcome(
            validation_type=ValidationType.B,
            authority=ValidationAuthority.USER_DECLARED_PROTOCOL,
            stage="production", field_name="temperature_k", message="x",
            citation="some paper",
        )


def test_type_c_outcome_with_citation_constructs_cleanly():
    outcome = ValidationOutcome(
        validation_type=ValidationType.C,
        authority=ValidationAuthority.PUBLISHED_SCIENTIFIC_CONSENSUS,
        stage="production", field_name="tcoupl", message="x", citation="a real paper",
    )
    assert outcome.citation == "a real paper"


# ==========================================================
# Type A -- internally inconsistent, refuse
# ==========================================================


def test_timestep_beyond_2fs_with_hbonds_only_is_refused():
    validator = ScientificValidator()
    with pytest.raises(ExecutionPolicyError, match="Type A refusal"):
        validator.validate_stage("production", {"timestep_fs": 4.0, "constraints": "h-bonds"})


def test_timestep_beyond_2fs_with_all_bonds_is_accepted():
    validator = ScientificValidator()
    outcomes = validator.validate_stage("production", {"timestep_fs": 4.0, "constraints": "all-bonds"})
    assert outcomes[0].validation_type is ValidationType.B


def test_timestep_at_2fs_with_hbonds_is_accepted():
    validator = ScientificValidator()
    outcomes = validator.validate_stage("nvt", {"timestep_fs": 2.0, "constraints": "h-bonds"})
    assert outcomes[0].validation_type is ValidationType.B


# ==========================================================
# Type D -- outside declared scope, refuse
# ==========================================================


@pytest.mark.parametrize("pcoupltype", ["semiisotropic", "surface-tension", "anisotropic"])
def test_membrane_pcoupltype_is_refused(pcoupltype):
    validator = ScientificValidator()
    with pytest.raises(ExecutionPolicyError, match="Type D refusal"):
        validator.validate_stage("npt", {"pcoupltype": pcoupltype})


def test_isotropic_pcoupltype_is_accepted():
    validator = ScientificValidator()
    outcomes = validator.validate_stage("npt", {"pcoupltype": "isotropic"})
    assert outcomes[0].validation_type is ValidationType.B


# ==========================================================
# Type C -- disclose, citation-gated, stage-scoped
# ==========================================================


def test_berendsen_in_production_is_type_c_with_citation():
    validator = ScientificValidator()
    outcomes = validator.validate_stage("production", {"tcoupl": "berendsen"})
    assert outcomes[0].validation_type is ValidationType.C
    assert outcomes[0].authority is ValidationAuthority.PUBLISHED_SCIENTIFIC_CONSENSUS
    assert "Basconi" in outcomes[0].citation


def test_berendsen_in_equilibration_is_not_type_c():
    """
    Real, deliberate stage-scoping: Berendsen is a real, uncontroversial
    choice for equilibration (ensemble correctness matters far less
    while relaxing toward target conditions) -- only flagged when used
    for PRODUCTION specifically.
    """

    validator = ScientificValidator()
    for stage in ("nvt", "npt"):
        outcomes = validator.validate_stage(stage, {"tcoupl": "berendsen"})
        assert outcomes[0].validation_type is ValidationType.B


def test_non_berendsen_thermostat_is_type_b_everywhere():
    validator = ScientificValidator()
    outcomes = validator.validate_stage("production", {"tcoupl": "v-rescale"})
    assert outcomes[0].validation_type is ValidationType.B


# ==========================================================
# ExecutionPolicy.build_plan -- orchestration, structure
# ==========================================================


def _fake_prepared_system(force_field_family: str):
    from pathlib import Path

    from dock2md.preparation_engine import PreparationProvenance, PreparedSystem
    from dock2md.acpype_backend import ACPYPEBackend
    from dock2md.parameterization_backend import (
        GromacsLigandTopology,
        NativeLigandParameters,
        ParameterSource,
    )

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


def test_build_plan_covers_all_four_stages():
    prepared = _fake_prepared_system("GAFF2")
    plan = ExecutionPolicy().build_plan(prepared, {})
    assert isinstance(plan, ExecutionPlan)
    assert isinstance(plan.em, EMProtocol)
    assert isinstance(plan.nvt, MDStageProtocol)
    assert isinstance(plan.npt, MDStageProtocol)
    assert isinstance(plan.production, MDStageProtocol)
    assert set(plan.stage_progression_criteria.keys()) == {"em", "nvt", "npt", "production"}


def test_execution_plan_em_protocol_carries_no_integrator_concept():
    """
    Energy minimization is not an MD integrator step (DD-063C) --
    `EMProtocol` structurally has no timestep/constraints/thermostat
    field to carry one, unlike `MDStageProtocol`.
    """

    field_names = {f.name for f in dataclasses.fields(EMProtocol)}
    # DD-138 widened this set deliberately. The invariant is that EM
    # carries no INTEGRATOR concept -- no thermostat, no barostat, no
    # timestep -- not that it carries exactly one field. `emtol` is a
    # minimizer convergence criterion and `cutoff_override_nm` a
    # non-bonded distance; neither implies an integrator, so both are
    # admissible here while the three named above remain forbidden.
    assert field_names == {"em_nsteps", "emtol", "cutoff_override_nm"}
    assert not field_names & {"timestep_fs", "tcoupl", "pcoupl", "temperature_k"}


def test_execution_plan_is_engine_neutral_by_construction():
    """
    DD-080: no GROMACS-specific field (tcoupl/pcoupl/vdw_modifier/
    dispersion_correction/rvdw_switch_nm) may live on `ExecutionPlan`
    or its per-stage protocol objects -- structurally enforced here,
    not just by convention.

    DD-136 adds `cutoff_nm` to the forbidden set. A guard listing
    field names by hand only enforces the decision for the fields it
    already knows about, so every NEW force-field-derived value has to
    be added here deliberately -- otherwise the invariant keeps
    passing while quietly covering less than it claims.
    """

    forbidden = {
        "tcoupl", "pcoupl", "vdw_modifier", "dispersion_correction", "rvdw_switch_nm",
        "cutoff_nm",
    }
    plan_fields = {f.name for f in dataclasses.fields(ExecutionPlan)}
    stage_fields = {f.name for f in dataclasses.fields(MDStageProtocol)}
    em_fields = {f.name for f in dataclasses.fields(EMProtocol)}
    assert not forbidden & plan_fields
    assert not forbidden & stage_fields
    assert not forbidden & em_fields


def test_build_plan_unknown_force_field_family_raises():
    prepared = _fake_prepared_system("SomeUnknownFamily")
    with pytest.raises(Exception):  # PreparationError, from force_field_policy
        ExecutionPolicy().build_plan(prepared, {})


def test_build_plan_refuses_on_type_a_protocol():
    prepared = _fake_prepared_system("GAFF2")
    with pytest.raises(ExecutionPolicyError, match="Type A refusal"):
        ExecutionPolicy().build_plan(prepared, {"timestep_fs": 4.0, "constraints": "h-bonds"})


def test_build_plan_nvt_npt_duration_flows_into_both_settings_and_progression_criteria():
    """
    Real, deliberate consistency check: `nvt_length_ps` must be the SAME
    value on `plan.nvt` (which `mdp_generator.py` uses to compute
    `nsteps`) and `stage_progression_criteria` -- caught as a real
    design inconsistency during implementation before this test existed.
    """

    prepared = _fake_prepared_system("GAFF2")
    plan = ExecutionPolicy().build_plan(prepared, {"nvt_length_ps": 250.0})
    assert plan.nvt.stage_length_ps == 250.0
    assert plan.stage_progression_criteria["nvt"]["duration_ps"] == 250.0


def test_build_plan_production_defaults_trajectory_interval():
    """
    DD-068: production always gets a real, sensible default
    (`trajectory_interval_ps=10.0`) even when the caller's protocol
    never mentions it -- a production run with no trajectory at all is
    never a useful default (`AnalysisEngine` has nothing to analyze).
    """

    prepared = _fake_prepared_system("GAFF2")
    plan = ExecutionPolicy().build_plan(prepared, {})
    assert plan.production.trajectory_interval_ps == 10.0


def test_build_plan_production_trajectory_interval_override():
    prepared = _fake_prepared_system("GAFF2")
    plan = ExecutionPolicy().build_plan(prepared, {"trajectory_interval_ps": 0.02})
    assert plan.production.trajectory_interval_ps == 0.02


def test_build_plan_only_production_gets_trajectory_interval():
    prepared = _fake_prepared_system("GAFF2")
    plan = ExecutionPolicy().build_plan(prepared, {})
    assert plan.nvt.trajectory_interval_ps is None
    assert plan.npt.trajectory_interval_ps is None


# ==========================================================
# protocol.seed -- reproducibility (DD-063B Invariant 4)
# ==========================================================


def test_build_plan_seed_defaults_to_none_neutral_randomize():
    """
    No `protocol.seed` declared -> `None`, the engine-neutral form of
    "randomize" (DD-080) -- GROMACS's own `-1` sentinel is a realization
    detail, reconstructed later by `resolve_stage_settings`, not stored
    on the neutral plan.
    """

    prepared = _fake_prepared_system("GAFF2")
    plan = ExecutionPolicy().build_plan(prepared, {})
    assert plan.nvt.seed is None
    assert plan.npt.seed is None
    assert plan.production.seed is None


def test_build_plan_seed_is_transcribed_as_declared():
    prepared = _fake_prepared_system("GAFF2")
    plan = ExecutionPolicy().build_plan(prepared, {"seed": 42})
    assert plan.nvt.seed == 42
    outcome = next(o for o in plan.validation_outcomes if o.field_name == "seed" and o.stage == "nvt")
    assert outcome.validation_type is ValidationType.B
    assert outcome.authority is ValidationAuthority.USER_DECLARED_PROTOCOL


def test_build_plan_explicit_gromacs_randomize_sentinel_also_maps_to_none():
    """A user who explicitly declares `seed=-1` means the same thing GROMACS's own default sentinel means: randomize."""

    prepared = _fake_prepared_system("GAFF2")
    plan = ExecutionPolicy().build_plan(prepared, {"seed": -1})
    assert plan.nvt.seed is None


def test_build_plan_refuses_fractional_seed():
    """
    A stochastic seed has no fractional meaning -- refused (Type A),
    never silently truncated (this project's no-silent-coercion
    discipline, DD-045, extended to this field).
    """

    prepared = _fake_prepared_system("GAFF2")
    with pytest.raises(ExecutionPolicyError, match="Type A refusal"):
        ExecutionPolicy().build_plan(prepared, {"seed": 3.5})


# ==========================================================
# GromacsCouplingRealization / GromacsExecutionPlan (DD-080) --
# GROMACS's own realization, composed alongside the neutral plan,
# never embedded inside it.
# ==========================================================


def test_build_gromacs_coupling_covers_thermostat_and_barostat_stages():
    prepared = _fake_prepared_system("GAFF2")
    coupling = ExecutionPolicy().build_gromacs_coupling(prepared, {})
    assert isinstance(coupling, GromacsCouplingRealization)
    assert "tcoupl" in coupling.per_stage["nvt"]
    assert "pcoupl" not in coupling.per_stage["nvt"]  # no barostat at NVT
    assert "tcoupl" in coupling.per_stage["npt"] and "pcoupl" in coupling.per_stage["npt"]
    assert "em" not in coupling.per_stage  # EM has no coupling algorithm at all


def test_build_gromacs_coupling_defaults_match_prior_behavior():
    prepared = _fake_prepared_system("GAFF2")
    coupling = ExecutionPolicy().build_gromacs_coupling(prepared, {})
    assert coupling.per_stage["nvt"]["tcoupl"] == "v-rescale"
    assert coupling.per_stage["npt"]["pcoupl"] == "c-rescale"


def test_build_gromacs_coupling_transcribes_user_declared_algorithm():
    prepared = _fake_prepared_system("GAFF2")
    coupling = ExecutionPolicy().build_gromacs_coupling(prepared, {"tcoupl": "berendsen"})
    assert coupling.per_stage["production"]["tcoupl"] == "berendsen"


def test_build_gromacs_coupling_still_refuses_type_a_and_type_d():
    """The GROMACS-specific coupling object is validated by the same gatekeeper -- refusals are not bypassed by asking for it separately."""

    prepared = _fake_prepared_system("GAFF2")
    with pytest.raises(ExecutionPolicyError, match="Type A refusal"):
        ExecutionPolicy().build_gromacs_coupling(prepared, {"timestep_fs": 4.0, "constraints": "h-bonds"})
    with pytest.raises(ExecutionPolicyError, match="Type D refusal"):
        ExecutionPolicy().build_gromacs_coupling(prepared, {"pcoupltype": "anisotropic"})


def test_build_gromacs_plan_composes_neutral_plan_and_coupling():
    prepared = _fake_prepared_system("GAFF2")
    gromacs_plan = ExecutionPolicy().build_gromacs_plan(prepared, {"seed": 99})
    assert isinstance(gromacs_plan, GromacsExecutionPlan)
    assert isinstance(gromacs_plan.plan, ExecutionPlan)
    assert isinstance(gromacs_plan.coupling, GromacsCouplingRealization)
    assert gromacs_plan.plan.nvt.seed == 99
    assert gromacs_plan.coupling.per_stage["nvt"]["tcoupl"] == "v-rescale"


# ==========================================================
# mdp_generator.resolve_stage_settings -- the GROMACS realization step
# that reassembles the flat dict `generate_mdp` expects, including this
# force field's own derived, non-bonded treatment (moved out of
# `ExecutionPlan` by this same refactor).
# ==========================================================


def test_resolve_stage_settings_gaff2_uses_potential_shift_no_rvdw_switch():
    prepared = _fake_prepared_system("GAFF2")
    gromacs_plan = ExecutionPolicy().build_gromacs_plan(prepared, {})
    settings = resolve_stage_settings(gromacs_plan, "nvt")
    assert settings["vdw_modifier"] == "Potential-shift-Verlet"
    assert settings["dispersion_correction"] == "EnerPres"
    assert "rvdw_switch_nm" not in settings
    # DD-136 (revert): 1.2 nm, and deliberately NOT AMBER's own
    # published 8-10 A range. DD-136 first set 1.0 nm from that
    # literature; a seed-matched VAL-006 pair then measured the Asp29
    # catalytic H-bond collapsing 0.960 -> 0.119 at 1.0 nm. This is a
    # default chosen to preserve the validation corpus, with
    # `protocol.advanced.cutoff_nm` (DD-138) available for anyone
    # reproducing a published AMBER protocol at 1.0 nm.
    assert settings["cutoff_nm"] == 1.2


def test_resolve_stage_settings_cgenff_uses_force_switch_with_rvdw_switch():
    prepared = _fake_prepared_system("CGenFF")
    gromacs_plan = ExecutionPolicy().build_gromacs_plan(prepared, {})
    settings = resolve_stage_settings(gromacs_plan, "nvt")
    assert settings["vdw_modifier"] == "Force-switch"
    assert settings["dispersion_correction"] == "no"
    assert settings["rvdw_switch_nm"] == 1.0
    # DD-136: CHARMM36's 1.2 nm is unchanged -- this family was the
    # one the old hardcoded value happened to be correct for.
    assert settings["cutoff_nm"] == 1.2


def test_resolve_stage_settings_em_stage_has_no_thermostat_settings():
    prepared = _fake_prepared_system("GAFF2")
    gromacs_plan = ExecutionPolicy().build_gromacs_plan(prepared, {})
    em_settings = resolve_stage_settings(gromacs_plan, "em")
    assert "timestep_fs" not in em_settings
    assert "constraints" not in em_settings
    assert "tcoupl" not in em_settings


def test_resolve_stage_settings_pcoupltype_is_hardcoded_isotropic():
    """Never stored anywhere -- GROMACS's own realization step is the one place this constant belongs (DD-080)."""

    prepared = _fake_prepared_system("GAFF2")
    gromacs_plan = ExecutionPolicy().build_gromacs_plan(prepared, {})
    assert resolve_stage_settings(gromacs_plan, "npt")["pcoupltype"] == "isotropic"


def test_resolve_stage_settings_seed_none_becomes_gromacs_sentinel():
    prepared = _fake_prepared_system("GAFF2")
    gromacs_plan = ExecutionPolicy().build_gromacs_plan(prepared, {})
    assert resolve_stage_settings(gromacs_plan, "nvt")["seed"] == -1


def test_resolve_stage_settings_declared_seed_is_transcribed():
    prepared = _fake_prepared_system("GAFF2")
    gromacs_plan = ExecutionPolicy().build_gromacs_plan(prepared, {"seed": 42})
    assert resolve_stage_settings(gromacs_plan, "nvt")["seed"] == 42


# ==========================================================
# DD-136: force-field-specific non-bonded cutoff
# ==========================================================


def test_every_force_field_policy_declares_a_usable_cutoff():
    """
    A table-wide invariant rather than four per-family assertions: any
    family added later is covered automatically.

    The `rvdw_switch_nm < cutoff_nm` half is the one that matters. The
    switch point is only meaningful relative to the cutoff, and a
    switch at or beyond the cutoff is a hard `gmx grompp` error -- the
    exact failure that would have occurred had DD-136 moved OpenFF's
    cutoff to 0.9 nm while leaving DD-081's 1.1 nm switch behind.
    """

    from dock2md.force_field_policy import _POLICY_TABLE

    assert _POLICY_TABLE, "policy table must not be empty"
    for family, policy in _POLICY_TABLE.items():
        assert policy.cutoff_nm > 0, f"{family}: cutoff must be positive"
        if policy.rvdw_switch_nm is not None:
            assert policy.rvdw_switch_nm < policy.cutoff_nm, (
                f"{family}: rvdw-switch ({policy.rvdw_switch_nm}) must lie inside "
                f"the cutoff ({policy.cutoff_nm})"
            )


def test_openff_cutoff_and_switch_both_follow_sage():
    """
    DD-081 recorded Sage's own declared `cutoff = 9.0 A` and
    `switch_width = 1.0 A`, but could only implement the switch,
    subtracting from the then-hardcoded 1.2 nm to get 1.1 nm and
    flagging that explicitly as inherited, deferred debt. Both values
    now come from Sage.
    """

    prepared = _fake_prepared_system("OpenFF")
    gromacs_plan = ExecutionPolicy().build_gromacs_plan(prepared, {})
    settings = resolve_stage_settings(gromacs_plan, "nvt")
    assert settings["cutoff_nm"] == 0.9
    assert settings["rvdw_switch_nm"] == 0.8


# ==========================================================
# DD-138: protocol.advanced
# ==========================================================


_ADVANCED_DEFAULTS = {
    "tau_t_ps": 0.1, "tau_p_ps": 2.0, "compressibility_bar": 4.5e-5, "emtol": 1000.0,
}


def test_omitting_advanced_reproduces_every_previous_default():
    """
    DD-138's central promise, asserted rather than described: a config
    with no `advanced:` block must produce exactly the values that were
    hardcoded before the block existed.
    """

    prepared = _fake_prepared_system("GAFF2")
    plan = ExecutionPolicy().build_gromacs_plan(prepared, {})

    em = resolve_stage_settings(plan, "em")
    assert em["emtol"] == 1000.0

    for stage in ("nvt", "npt", "production"):
        settings = resolve_stage_settings(plan, stage)
        assert settings["tau_t_ps"] == 0.1
        # The energy-output interval has NO default: Dock2MD never wrote
        # nstenergy/nstlog, so inventing one would change the .edr/.log
        # cadence of every existing configuration.
        assert "energy_output_interval_ps" not in settings

    for stage in ("npt", "production"):
        settings = resolve_stage_settings(plan, stage)
        assert settings["tau_p_ps"] == 2.0
        assert settings["compressibility_bar"] == 4.5e-5

    # NVT has no barostat, so it must carry no barostat coupling values.
    nvt = resolve_stage_settings(plan, "nvt")
    assert nvt.get("tau_p_ps") is None
    assert nvt.get("compressibility_bar") is None


def test_advanced_overrides_reach_the_stages_that_use_them():
    prepared = _fake_prepared_system("GAFF2")
    plan = ExecutionPolicy().build_gromacs_plan(prepared, {"advanced": {
        "tau_t_ps": 0.5, "tau_p_ps": 5.0, "compressibility_bar": 5.0e-5,
        "emtol": 250.0, "emtol_kj_mol_nm": 250.0,
        "energy_output_interval_ps": 4.0, "cutoff_nm": 1.4,
    }})
    assert resolve_stage_settings(plan, "em")["emtol"] == 250.0
    production = resolve_stage_settings(plan, "production")
    assert production["tau_t_ps"] == 0.5
    assert production["tau_p_ps"] == 5.0
    assert production["compressibility_bar"] == 5.0e-5
    assert production["energy_output_interval_ps"] == 4.0
    assert production["cutoff_nm"] == 1.4


def test_cutoff_override_shadows_the_force_field_value_at_every_stage():
    """
    The cutoff is the one advanced key that shadows a
    `ForceFieldPolicy` value rather than a bare constant, so it is
    checked on every stage -- a partial override would produce a run
    whose EM and production used different cutoffs.
    """

    prepared = _fake_prepared_system("CGenFF")
    plan = ExecutionPolicy().build_gromacs_plan(prepared, {"advanced": {"cutoff_nm": 0.95}})
    for stage in ("em", "nvt", "npt", "production"):
        assert resolve_stage_settings(plan, stage)["cutoff_nm"] == 0.95


def test_cutoff_without_an_override_still_comes_from_the_force_field():
    prepared = _fake_prepared_system("CGenFF")
    plan = ExecutionPolicy().build_gromacs_plan(prepared, {})
    assert resolve_stage_settings(plan, "production")["cutoff_nm"] == 1.2
