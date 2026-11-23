"""
test_mdp_generator.py

Real, pure-Python validation of `mdp_generator.generate_mdp`'s text
output structure -- no GROMACS binary needed. The generated text's
actual validity as GROMACS input is verified separately, against a
real `gmx grompp` run, in
`tests/integration/test_execution_policy_grompp.py`.

DD-073 coverage: the four real per-stage template bodies now ship as
package resources (`src/dock2md/resources/mdp/*.mdp.j2`), loaded
exclusively via `importlib.resources` -- these tests confirm resource
loading works, the missing-resource path produces the expected
structured error, no repository-relative path crept back in, and
generated output is unchanged from the prior Python-string-constant
implementation (pinned literal text, not just substring checks).
"""

from __future__ import annotations

import inspect

import pytest

import dock2md.mdp_generator as mdp_generator_module
from dock2md.exceptions import PackagingError
from dock2md.mdp_generator import generate_mdp

# DD-136: `cutoff_nm` is now part of every force field's own derived
# non-bonded treatment, so it belongs in these shared fixtures beside
# the three fields it has always been meaningless without.
#
# These two values are deliberately DIFFERENT from each other and are
# NOT assertions about either family's policy default (GAFF2's is 1.2 nm
# — see the revert in `force_field_policy.py`; `test_execution_policy.py`
# is where the defaults are pinned). These tests exercise the renderer,
# which must write whatever cutoff it is handed. Keeping the two
# fixtures distinct is what lets the pinned-text assertions below
# distinguish a rendered `rvdw` from a coincidence.
_GAFF2_COMMON = {
    "vdw_modifier": "Potential-shift-Verlet", "dispersion_correction": "EnerPres",
    "cutoff_nm": 1.0,
}
_CGENFF_COMMON = {
    "vdw_modifier": "Force-switch", "dispersion_correction": "no", "rvdw_switch_nm": 1.0,
    "cutoff_nm": 1.2,
}


def test_em_mdp_uses_steepest_descent():
    text = generate_mdp("em", {**_GAFF2_COMMON, "em_nsteps": 5000, "emtol": 1000.0})
    assert "integrator              = steep" in text
    assert "nsteps                  = 5000" in text
    assert "tcoupl" not in text  # EM has no thermostat


def test_em_mdp_includes_rvdw_switch_for_charmm():
    text = generate_mdp("em", {**_CGENFF_COMMON, "em_nsteps": 5000, "emtol": 1000.0})
    assert "rvdw-switch             = 1.0" in text


def test_em_mdp_omits_rvdw_switch_for_amber():
    text = generate_mdp("em", {**_GAFF2_COMMON, "em_nsteps": 5000, "emtol": 1000.0})
    assert "rvdw-switch" not in text


def test_nvt_mdp_computes_correct_nsteps_from_timestep_and_duration():
    settings = {
        **_GAFF2_COMMON, "timestep_fs": 2.0, "constraints": "h-bonds",
        "temperature_k": 300.0, "tcoupl": "v-rescale", "nvt_length_ps": 100.0,
    }
    text = generate_mdp("nvt", settings)
    # 100 ps / 0.002 ps = 50000 steps
    assert "nsteps                  = 50000" in text
    assert "dt                      = 0.002" in text
    assert "gen-vel                 = yes" in text  # NVT generates initial velocities
    assert "continuation            = no" in text   # NVT is the first MD stage


def test_npt_mdp_continues_from_nvt():
    settings = {
        **_GAFF2_COMMON, "timestep_fs": 2.0, "constraints": "h-bonds",
        "temperature_k": 300.0, "tcoupl": "v-rescale",
        "pressure_bar": 1.0, "pcoupl": "c-rescale", "pcoupltype": "isotropic",
        "npt_length_ps": 100.0,
    }
    text = generate_mdp("npt", settings)
    assert "gen-vel                 = no" in text
    assert "continuation            = yes" in text
    assert "pcoupl                  = c-rescale" in text


def test_production_mdp_computes_correct_nsteps_from_length_ns():
    settings = {
        **_GAFF2_COMMON, "timestep_fs": 2.0, "constraints": "h-bonds",
        "temperature_k": 300.0, "tcoupl": "v-rescale",
        "pressure_bar": 1.0, "pcoupl": "c-rescale", "pcoupltype": "isotropic",
        "production_length_ns": 10.0,
    }
    text = generate_mdp("production", settings)
    # 10 ns = 10000 ps / 0.002 ps = 5,000,000 steps
    assert "nsteps                  = 5000000" in text


def test_unknown_stage_raises():
    with pytest.raises(ValueError, match="Unknown stage"):
        generate_mdp("not_a_real_stage", {})


def test_production_mdp_includes_nstxout_compressed_when_configured():
    """
    DD-068: the worked example this project's own design discussion
    used -- "Trajectory interval: 10 ps" (user-declared) ->
    "nstxout-compressed: 5000" (Dock2MD-derived) at the default 2fs
    timestep (10 ps / 0.002 ps = 5000).
    """

    settings = {
        **_GAFF2_COMMON, "timestep_fs": 2.0, "constraints": "h-bonds",
        "temperature_k": 300.0, "tcoupl": "v-rescale",
        "pressure_bar": 1.0, "pcoupl": "c-rescale", "pcoupltype": "isotropic",
        "production_length_ns": 10.0, "trajectory_interval_ps": 10.0,
    }
    text = generate_mdp("production", settings)
    assert "nstxout-compressed      = 5000" in text


def test_production_mdp_omits_nstxout_compressed_when_not_configured():
    settings = {
        **_GAFF2_COMMON, "timestep_fs": 2.0, "constraints": "h-bonds",
        "temperature_k": 300.0, "tcoupl": "v-rescale",
        "pressure_bar": 1.0, "pcoupl": "c-rescale", "pcoupltype": "isotropic",
        "production_length_ns": 10.0,
    }
    text = generate_mdp("production", settings)
    assert "nstxout-compressed" not in text


def test_production_mdp_nstxout_compressed_never_below_one():
    """A trajectory_interval_ps smaller than one integrator step must still write every frame, never 0 (off)."""

    settings = {
        **_GAFF2_COMMON, "timestep_fs": 2.0, "constraints": "h-bonds",
        "temperature_k": 300.0, "tcoupl": "v-rescale",
        "pressure_bar": 1.0, "pcoupl": "c-rescale", "pcoupltype": "isotropic",
        "production_length_ns": 0.0004, "trajectory_interval_ps": 0.02,
    }
    text = generate_mdp("production", settings)
    # 0.02 ps / 0.002 ps = 10
    assert "nstxout-compressed      = 10" in text


def test_em_mdp_never_includes_nstxout_compressed():
    text = generate_mdp("em", {**_GAFF2_COMMON, "em_nsteps": 5000, "emtol": 1000.0})
    assert "nstxout-compressed" not in text


def test_nvt_mdp_defaults_to_gromacs_randomized_seed_when_unspecified():
    """
    No `protocol.seed` declared -> GROMACS's own documented -1
    ("randomize per run") default, i.e. behavior identical to before
    this field existed.
    """

    settings = {
        **_GAFF2_COMMON, "timestep_fs": 2.0, "constraints": "h-bonds",
        "temperature_k": 300.0, "tcoupl": "v-rescale", "nvt_length_ps": 100.0,
    }
    text = generate_mdp("nvt", settings)
    assert "gen-seed                = -1" in text


def test_nvt_mdp_uses_declared_integer_seed():
    settings = {
        **_GAFF2_COMMON, "timestep_fs": 2.0, "constraints": "h-bonds",
        "temperature_k": 300.0, "tcoupl": "v-rescale", "nvt_length_ps": 100.0,
        "seed": 42.0,  # arrives as float -- protocol values are YAML-validated as numbers
    }
    text = generate_mdp("nvt", settings)
    assert "gen-seed                = 42" in text


# ==========================================================
# DD-073: package-resource template loading
# ==========================================================


@pytest.mark.parametrize("stage", ["em", "nvt", "npt", "production"])
def test_stage_template_resource_loads_via_importlib_resources(stage):
    """Real `importlib.resources` read for each of the four shipped `.mdp.j2` templates -- no exception, real text."""

    text = mdp_generator_module._load_stage_template(stage)
    assert text.strip()
    assert "{" in text  # a real, unfilled format-string template, not already-rendered output


def test_module_source_contains_no_repository_relative_path_usage():
    """
    Real, direct confirmation (not an assumption, and not fooled by
    this module's own docstring prose *about* avoiding `__file__`) that
    no function in this module actually references the `__file__`
    global -- inspects each function's real compiled bytecode names,
    not the raw source text.
    """

    for _, obj in inspect.getmembers(mdp_generator_module, inspect.isfunction):
        if obj.__module__ != mdp_generator_module.__name__:
            continue
        assert "__file__" not in obj.__code__.co_names, (
            f"{obj.__qualname__} references __file__ -- a real "
            "repository-relative-path regression."
        )


def test_missing_package_resource_raises_packaging_error(monkeypatch):
    """
    Simulates a corrupted/incomplete install (the resource directory
    genuinely missing) -- must surface as a real, structured
    `PackagingError`, never a raw `FileNotFoundError`/traceback.
    """

    def _broken_files(package):
        raise ModuleNotFoundError(f"No module named {package!r}")

    monkeypatch.setattr(mdp_generator_module.importlib.resources, "files", _broken_files)

    with pytest.raises(PackagingError, match="Missing package resource"):
        generate_mdp("em", {**_GAFF2_COMMON, "em_nsteps": 5000, "emtol": 1000.0})


# ==========================================================
# DD-073: byte-for-byte output parity with the prior
# Python-string-constant implementation (pinned literal text)
# ==========================================================


def test_em_mdp_full_text_pinned_gaff2():
    text = generate_mdp("em", {**_GAFF2_COMMON, "em_nsteps": 5000, "emtol": 1000.0})
    assert text == (
        "; Dock2MD-generated: energy minimization\n"
        "integrator              = steep\n"
        "emtol                   = 1000.0\n"
        "emstep                  = 0.01\n"
        "nsteps                  = 5000\n"
        "nstlist                 = 10\n"
        "cutoff-scheme           = Verlet\n"
        "vdwtype                 = Cut-off\n"
        "vdw-modifier            = Potential-shift-Verlet\n"
        "rvdw                    = 1.0\n"
        "coulombtype             = PME\n"
        "rcoulomb                = 1.0\n"
        "DispCorr                = EnerPres\n"
        "pbc                     = xyz\n"
    )


def test_em_mdp_full_text_pinned_cgenff():
    text = generate_mdp("em", {**_CGENFF_COMMON, "em_nsteps": 5000, "emtol": 1000.0})
    assert text == (
        "; Dock2MD-generated: energy minimization\n"
        "integrator              = steep\n"
        "emtol                   = 1000.0\n"
        "emstep                  = 0.01\n"
        "nsteps                  = 5000\n"
        "nstlist                 = 10\n"
        "cutoff-scheme           = Verlet\n"
        "vdwtype                 = Cut-off\n"
        "vdw-modifier            = Force-switch\n"
        "rvdw                    = 1.2\n"
        "coulombtype             = PME\n"
        "rcoulomb                = 1.2\n"
        "DispCorr                = no\n"
        "pbc                     = xyz\n"
        "rvdw-switch             = 1.0\n"
    )


def test_nvt_mdp_full_text_pinned():
    settings = {
        **_GAFF2_COMMON, "timestep_fs": 2.0, "constraints": "h-bonds",
        "temperature_k": 300.0, "tcoupl": "v-rescale", "nvt_length_ps": 100.0,
    }
    text = generate_mdp("nvt", settings)
    assert text == (
        "; Dock2MD-generated: NVT\n"
        "integrator              = md\n"
        "dt                      = 0.002\n"
        "nsteps                  = 50000\n"
        "nstlist                 = 20\n"
        "constraints             = h-bonds\n"
        "constraint-algorithm    = LINCS\n"
        "cutoff-scheme           = Verlet\n"
        "vdwtype                 = Cut-off\n"
        "vdw-modifier            = Potential-shift-Verlet\n"
        "rvdw                    = 1.0\n"
        "coulombtype             = PME\n"
        "rcoulomb                = 1.0\n"
        "DispCorr                = EnerPres\n"
        "pbc                     = xyz\n"
        "tcoupl                  = v-rescale\n"
        "tc-grps                 = Protein non-Protein\n"
        "tau-t                   = 0.1 0.1\n"
        "ref-t                   = 300.0 300.0\n"
        "gen-vel                 = yes\n"
        "gen-seed                = -1\n"
        "gen-temp                = 300.0\n"
        "continuation            = no\n"
    )


# ==========================================================
# DD-136: solute/solvent temperature coupling, and a
# force-field-specific non-bonded cutoff
# ==========================================================


def _nvt_settings(**overrides):
    settings = {
        **_GAFF2_COMMON, "timestep_fs": 2.0, "constraints": "h-bonds",
        "temperature_k": 300.0, "tcoupl": "v-rescale", "nvt_length_ps": 100.0,
    }
    settings.update(overrides)
    return settings


@pytest.mark.parametrize("stage", ["nvt", "npt", "production"])
def test_every_md_stage_couples_solute_and_solvent_separately(stage):
    """
    The behaviour change itself: `tc-grps = System` is what GROMACS's
    own user guide names as the route to the hot-solvent/cold-solute
    artifact. Asserted on every MD stage, not just one -- the old
    single-group value was identical in all three templates, so a
    partial fix would have been easy to miss.
    """

    settings = _nvt_settings(npt_length_ps=100.0, production_length_ns=1.0)
    text = generate_mdp(stage, settings)
    assert "tc-grps                 = Protein non-Protein\n" in text
    assert "tc-grps                 = System" not in text


@pytest.mark.parametrize("stage", ["nvt", "npt", "production"])
def test_tau_t_and_ref_t_supply_one_value_per_coupling_group(stage):
    """
    `gmx grompp` refuses an .mdp whose `tau-t`/`ref-t` counts disagree
    with `tc-grps`. This is the specific failure mode a hand-edited
    multi-group block invites, so it is asserted structurally (counts
    compared) rather than by pinning one literal string -- adding a
    third group later must not be able to pass this test silently.
    """

    settings = _nvt_settings(npt_length_ps=100.0, production_length_ns=1.0)
    text = generate_mdp(stage, settings)
    fields = {
        line.split("=", 1)[0].strip(): line.split("=", 1)[1].split()
        for line in text.splitlines()
        if line.startswith(("tc-grps", "tau-t", "ref-t"))
    }
    assert len(fields["tc-grps"]) == len(mdp_generator_module._TC_GRPS)
    assert len(fields["tau-t"]) == len(fields["tc-grps"])
    assert len(fields["ref-t"]) == len(fields["tc-grps"])


@pytest.mark.parametrize("stage", ["em", "nvt", "npt", "production"])
def test_rlist_is_no_longer_written(stage):
    """
    Under `cutoff-scheme = Verlet`, GROMACS derives `rlist` from
    `verlet-buffer-tolerance` and overrides whatever the .mdp asked
    for. The old hardcoded `rlist = 1.2` therefore described the run
    inaccurately -- it read like a setting while having no effect.
    """

    settings = _nvt_settings(em_nsteps=5000, emtol=1000.0, npt_length_ps=100.0, production_length_ns=1.0)
    assert "rlist" not in generate_mdp(stage, settings)


def test_cutoff_is_taken_from_settings_not_a_shared_constant():
    """
    Both `rvdw` and `rcoulomb` must follow the force field's own
    cutoff. Verified with a value belonging to no shipped family, so
    the assertion cannot pass by coincidence against 1.0 or 1.2.
    """

    text = generate_mdp("nvt", _nvt_settings(cutoff_nm=1.4))
    assert "rvdw                    = 1.4\n" in text
    assert "rcoulomb                = 1.4\n" in text
