"""
mdp_generator.py

DD-066/DD-080: translates one stage's already-validated settings into
real, literal GROMACS `.mdp` file text. Since DD-080, this happens in
two steps, kept deliberately separate: `resolve_stage_settings` is this
module's own GROMACS realization step -- it reassembles the flat
settings dict from a `GromacsExecutionPlan` (engine-neutral
`ExecutionPlan` plus GROMACS's own thermostat/barostat coupling
realization, Type A/D refusals already raised, Type B/C outcomes
already recorded by `ExecutionPolicy`), including this force field's
own derived non-bonded treatment, looked up fresh here. `generate_mdp`
itself is unaware this split exists -- pure string generation from a
flat dict, unchanged by DD-080. No subprocess, no GROMACS invocation
anywhere in this module (the same constraint `execution_policy.py`
observes); `SimulationEngine` is the layer that actually writes these
strings to disk and runs `grompp`/`mdrun`.

Real, verified settings, not guessed
-------------------------------------------
Every `.mdp` key/value pair produced here was cross-checked against
real, hands-on GROMACS usage already exercised throughout this
project's own DD-064C/DD-064D/DD-065 manual verification (the same
`cutoff-scheme = Verlet`, `coulombtype = PME`, `rvdw`/`rcoulomb`/`rlist`
values already used successfully in every real `gmx grompp` run this
project has performed), extended here with the stage-specific
integrator/coupling/constraint settings DD-063C's blueprint describes.
Each stage's generated `.mdp` was verified directly against a real
`gmx grompp` run (against DD-065's own real `PreparedSystem` fixtures,
both force-field families) before this module was considered complete
-- not assumed correct from having valid syntax alone.

Template resources (DD-073)
----------------------------
The four real per-stage template bodies (`em`/`nvt`/`npt`/`production`)
are shipped as real package resources under
`src/dock2md/resources/mdp/*.mdp.j2`, read at runtime exclusively via
`importlib.resources` (never `Path(__file__)`, never a repository-
relative path, never an editable-install assumption -- works
identically from an editable install, a built wheel, or a normal `pip
install`). This is a packaging-robustness/organizational change only
(DD-073) -- the prior version of this module held the identical
template text as Python string constants, which already had zero file
I/O and zero repository-relative-path dependency of its own; moving
the literal `.mdp` text into dedicated files does not fix a defect,
it separates the scientific template content from Python source, the
same real precedent `project_init.py` already set for the docking
workflow YAML templates (`src/dock2md/templates/*.yaml`). The `.j2`
extension is a naming convention only (matching the requested resource
layout) -- these are NOT real Jinja2 templates; they use the exact
same `str.format()`-style `{placeholder}` syntax this module has
always used, deliberately not converted to a new templating engine
(no new dependency introduced). Every stage's generated `.mdp` text is
required to remain byte-for-byte identical to the prior, Python-
string-constant version -- confirmed directly
(`tests/unit/test_mdp_generator.py`), not merely assumed from moving
files around.

Two small sub-fragments (`pressure_block`/`trajectory_block`) remain
Python string constants below, not separate resource files -- they are
not standalone, real GROMACS `.mdp` files in their own right (a
`pcoupl`/`nstxout-compressed` block only ever appears spliced inside
one of the four real per-stage files above), so packaging them
separately would not reflect any real GROMACS artifact.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import importlib.resources
from typing import Any

from .exceptions import PackagingError
from .execution_policy import GromacsExecutionPlan, GromacsExecutionPlanV2, _STAGES_V2_CANONICAL
from .force_field_policy import get_receptor_policy

_RESOURCE_PACKAGE = "dock2md"
_RESOURCE_SUBPATH = ("resources", "mdp")

# Keyed by the real `stage` values `generate_mdp` accepts -- the same
# four real GROMACS run types DD-063C's blueprint names.
_STAGE_RESOURCE_NAMES: dict[str, str] = {
    "em": "em.mdp.j2",
    "nvt": "nvt.mdp.j2",
    "npt": "npt.mdp.j2",
    "production": "production.mdp.j2",
}

_PRESSURE_BLOCK_TEMPLATE = """\
pcoupl                  = {pcoupl}
pcoupltype              = {pcoupltype}
tau-p                   = {tau_p}
ref-p                   = {pressure_bar}
compressibility         = {compressibility}
"""

# DD-138: written ONLY when the scientist declared an interval.
# Dock2MD has never emitted `nstenergy`/`nstlog`, so every run so far
# inherited GROMACS's defaults; emitting them unconditionally now would
# silently change the .edr/.log cadence of every existing configuration.
_ENERGY_OUTPUT_BLOCK_TEMPLATE = """\
nstenergy               = {nstenergy}
nstlog                  = {nstenergy}
"""

_TRAJECTORY_BLOCK_TEMPLATE = """\
nstxout-compressed      = {nstxout_compressed}
"""


def _load_stage_template(stage: str) -> str:
    """
    Reads one real per-stage `.mdp` template body from this package's
    own shipped resources -- `importlib.resources.files(...)` resolves
    correctly against an editable install, a built wheel, or a normal
    `pip install` alike, since it asks the active import system for
    the resource rather than assuming any particular on-disk repo
    layout.
    """

    filename = _STAGE_RESOURCE_NAMES[stage]
    try:
        resource = importlib.resources.files(_RESOURCE_PACKAGE).joinpath(*_RESOURCE_SUBPATH, filename)
        return resource.read_text(encoding="utf-8")
    except (FileNotFoundError, ModuleNotFoundError, OSError) as exc:
        subpath = "/".join(_RESOURCE_SUBPATH)
        raise PackagingError(
            f"Missing package resource 'dock2md/{subpath}/{filename}' -- "
            "this Dock2MD installation appears incomplete or corrupted.",
            fix_suggestion=(
                "Reinstall Dock2MD (`pip install -e . --no-deps`, see "
                "docs/INSTALL.md), then retry."
            ),
        ) from exc


def _format_mdp_number(value: Any) -> str:
    """
    DD-138: renders a float the way the `.mdp` templates rendered it
    when it was a literal.

    Python's own repr writes `4.5e-05` where the template carried
    `4.5e-5`. GROMACS parses both identically, so this is not a
    correctness issue -- it is the difference between DD-138 being a
    provably behaviour-preserving change and one that merely looks like
    it. Keeping default output byte-identical is what lets the pinned
    template tests stay meaningful.
    """

    if isinstance(value, float):
        text = repr(value)
        return text.replace("e-0", "e-").replace("e+0", "e+")
    return str(value)


def _rvdw_switch_line(settings: dict[str, Any]) -> str:
    if "rvdw_switch_nm" in settings:
        return f"rvdw-switch             = {settings['rvdw_switch_nm']}\n"
    return ""


# DD-136: the real temperature-coupling groups, replacing a hardcoded
# `tc-grps = System`. GROMACS's own user guide names `System` as the
# route to the hot-solvent/cold-solute artifact (Lingenheil et al.,
# 2008) and states plainly that "for a protein simulation, using
# `tc-grps = Protein Non-Protein` is usually best" -- solute and
# solvent exchange energy with the cutoff differently, so coupling
# them as one group lets the solvent run hot while the solute runs
# cold.
#
# `Protein` and `non-Protein` specifically, and no finer split, for
# two independent reasons. (1) They are GROMACS's own DEFAULT index
# groups: grompp generates both from the topology alone, so this needs
# no `.ndx` file and no `gmx make_ndx` step -- Dock2MD builds no index
# file anywhere, and adding one to split ligand from solvent would be
# a new pipeline stage, not a coupling fix. (2) The same guide warns
# against over-splitting ("do not use separate thermostats for every
# component"; "do not couple ions in aqueous solvent in a separate
# group from that solvent") -- a single small-molecule ligand has far
# too few degrees of freedom to justify its own thermostat, so folding
# it into `non-Protein` with the solvent is the recommended treatment,
# not a compromise.
#
# Both groups are non-empty for every system shape Dock2MD produces:
# `Protein` because every supported run (complex and apo alike) is
# built around a receptor, `non-Protein` because every run is solvated.
_TC_GRPS: tuple[str, ...] = ("Protein", "non-Protein")

# The per-group thermostat coupling constant, in ps. Unchanged in
# value from the single hardcoded `tau-t = 0.1` this replaces -- DD-136
# changes WHICH groups are coupled, deliberately not how tightly, so
# the two effects stay separable in the before/after validation
# evidence. A later DD makes this user-settable; it remains one value
# applied to every group (per-group tau-t values are an expert-only
# control with no use case in this system class).
_DEFAULT_TAU_T_PS = 0.1


def _coupling_group_fields(settings: dict[str, Any]) -> dict[str, str]:
    """
    Renders the three `.mdp` fields that must agree in cardinality:
    `tc-grps`, `tau-t` and `ref-t` each take one entry PER GROUP, and
    `gmx grompp` refuses the file outright if their counts differ.
    Building all three from one `_TC_GRPS` tuple makes that agreement
    structural rather than something three separate literals have to
    remember -- the specific defect that made the old single-group
    `System` value look self-consistent.
    """

    tau_t = settings.get("tau_t_ps", _DEFAULT_TAU_T_PS)
    temperature_k = settings["temperature_k"]
    return {
        "tc_grps": " ".join(_TC_GRPS),
        "tau_t": " ".join(str(tau_t) for _ in _TC_GRPS),
        "ref_t": " ".join(str(temperature_k) for _ in _TC_GRPS),
    }


_MD_STAGE_PROTOCOLS = ("nvt", "npt", "production")


def resolve_stage_settings(gromacs_plan: GromacsExecutionPlan, stage: str) -> dict[str, Any]:
    """
    DD-080's GROMACS realization step: reassembles the flat settings
    dict `generate_mdp` has always consumed, from three sources that
    are now kept separate everywhere upstream of this function --
    (1) the engine-neutral protocol (`ExecutionPlan`'s `Intent` fields),
    (2) GROMACS's own thermostat/barostat algorithm identity
    (`GromacsCouplingRealization` -- DD-080: Realization, not
    vocabulary, so it never lived on `ExecutionPlan`), and (3) this
    force field's own derived non-bonded treatment, looked up fresh
    here rather than pre-baked into the plan (DD-080: "Derived, not
    vocabulary"). `generate_mdp` itself is unaware any of this split
    exists -- it remains pure text formatting, unchanged, and its
    output is unaffected by this refactor (`test_mdp_generator.py`'s
    pinned literal-text assertions require no changes).

    `pcoupltype` is hardcoded to `"isotropic"` here, not read from
    anywhere -- Dock2MD's declared scope (DD-063A) refuses every other
    value before a plan can even be built, so GROMACS's own translator
    is the one place that constant belongs, rather than storing a
    value with only one possible outcome.
    """

    plan = gromacs_plan.plan
    ff_policy = get_receptor_policy(plan.force_field_family, require_ff_dir=False)
    common: dict[str, Any] = {
        "vdw_modifier": ff_policy.vdw_modifier,
        "dispersion_correction": ff_policy.dispersion_correction,
        # DD-138: the force field's own value unless the scientist
        # declared an override. Resolved here rather than baked into
        # the plan, keeping DD-080's "derived, not vocabulary" split
        # intact -- the plan carries only the override.
        "cutoff_nm": ff_policy.cutoff_nm,
    }
    cutoff_override = getattr(getattr(plan, stage, None), "cutoff_override_nm", None)
    if cutoff_override is not None:
        common["cutoff_nm"] = cutoff_override
        # Carried through so the provenance authorship split can see
        # that this cutoff was a user choice. `generate_mdp` ignores it
        # (it writes `cutoff_nm`), and `build_md_stage_detail` strips it
        # before reporting -- it is a signal, not a parameter.
        common["cutoff_override_nm"] = cutoff_override
    if ff_policy.rvdw_switch_nm is not None:
        common["rvdw_switch_nm"] = ff_policy.rvdw_switch_nm

    if stage == "em":
        return {**common, "em_nsteps": plan.em.em_nsteps, "emtol": plan.em.emtol}

    if stage not in _MD_STAGE_PROTOCOLS:
        raise ValueError(f"Unknown stage {stage!r} -- expected em/nvt/npt/production.")

    stage_protocol = getattr(plan, stage)
    coupling = gromacs_plan.coupling.per_stage.get(stage, {})

    settings: dict[str, Any] = {
        **common,
        **coupling,
        "timestep_fs": stage_protocol.timestep_fs,
        "constraints": stage_protocol.constraints,
        "temperature_k": stage_protocol.temperature_k,
        "seed": -1 if stage_protocol.seed is None else stage_protocol.seed,
        "tau_t_ps": stage_protocol.tau_t_ps,
    }
    if stage_protocol.energy_output_interval_ps is not None:
        settings["energy_output_interval_ps"] = stage_protocol.energy_output_interval_ps
    if stage_protocol.pressure_bar is not None:
        settings["pressure_bar"] = stage_protocol.pressure_bar
        settings["pcoupltype"] = "isotropic"
        settings["tau_p_ps"] = stage_protocol.tau_p_ps
        settings["compressibility_bar"] = stage_protocol.compressibility_bar
    if stage == "nvt":
        settings["nvt_length_ps"] = stage_protocol.stage_length_ps
    elif stage == "npt":
        settings["npt_length_ps"] = stage_protocol.stage_length_ps
    elif stage == "production":
        settings["production_length_ns"] = stage_protocol.production_length_ns
        if stage_protocol.trajectory_interval_ps is not None:
            settings["trajectory_interval_ps"] = stage_protocol.trajectory_interval_ps

    return settings


def generate_mdp(stage: str, settings: dict[str, Any]) -> str:
    """
    Produces real `.mdp` text for exactly one stage. `settings` is one
    entry of `ExecutionPlan.per_stage_mdp_settings` -- already
    validated by `ScientificValidator`; this function performs no
    further scientific judgment, only formatting.
    """

    if stage == "em":
        template = _load_stage_template("em")
        return template.format(rvdw_switch_line=_rvdw_switch_line(settings), **settings)

    if stage not in ("nvt", "npt", "production"):
        raise ValueError(f"Unknown stage {stage!r} -- expected em/nvt/npt/production.")

    dt_ps = settings["timestep_fs"] / 1000.0
    if stage == "nvt":
        nsteps = int(round(settings["nvt_length_ps"] / dt_ps))
        continuation = "no"
        gen_vel = "yes"
    elif stage == "npt":
        nsteps = int(round(settings["npt_length_ps"] / dt_ps))
        continuation = "yes"
        gen_vel = "no"
    else:  # production
        nsteps = int(round(settings.get("production_length_ns", 10.0) * 1000.0 / dt_ps))
        continuation = "yes"
        gen_vel = "no"

    pressure_block = ""
    if "pcoupl" in settings:
        pressure_block = _PRESSURE_BLOCK_TEMPLATE.format(
            pcoupl=settings["pcoupl"],
            pcoupltype=settings["pcoupltype"],
            pressure_bar=settings["pressure_bar"],
            tau_p=_format_mdp_number(settings.get("tau_p_ps") or 2.0),
            compressibility=_format_mdp_number(
                settings.get("compressibility_bar") or 4.5e-5
            ),
        )

    trajectory_block = ""
    if "trajectory_interval_ps" in settings:
        # Real, confirmed prerequisite gap (DD-068): without this, no
        # stage ever wrote a real .xtc trajectory (verified directly --
        # only EM's own .trr existed after a real DD-067 run, no
        # MD-stage trajectory at all). At least 1 frame -- never 0,
        # which would silently produce an empty/absent trajectory for
        # a very short run (e.g. this project's own tiny real test
        # protocols).
        nstxout_compressed = max(1, int(round(settings["trajectory_interval_ps"] / dt_ps)))
        trajectory_block = _TRAJECTORY_BLOCK_TEMPLATE.format(nstxout_compressed=nstxout_compressed)

    # DD-063B Invariant 4 (reproducibility means "given the same seed",
    # not "always identical output"): GROMACS's own `gen-seed` default
    # is -1 (randomize per run), so writing -1 when the user declared
    # no `protocol.seed` reproduces today's exact prior behavior
    # unchanged; a user-declared integer seed makes NVT's velocity
    # generation reproducible.
    #
    # DD-347 (comment only; no code in this file changed): that is NOT
    # the only stochastic step. The v-rescale / c-rescale coupling the
    # shipped templates use is seeded by GROMACS's `ld-seed`, which this
    # pipeline never writes, so GROMACS draws a new one on every run
    # (measured: two identical runs differ; DN-026). A declared seed
    # therefore reproduces the starting velocities, not the dynamics.
    gen_seed = int(settings.get("seed", -1))

    energy_output_block = ""
    if "energy_output_interval_ps" in settings:
        # At least one step, for the same reason `nstxout-compressed`
        # clamps: a very short test protocol must not round to 0, which
        # GROMACS reads as "never write".
        nstenergy = max(1, int(round(settings["energy_output_interval_ps"] / dt_ps)))
        energy_output_block = _ENERGY_OUTPUT_BLOCK_TEMPLATE.format(nstenergy=nstenergy)

    template = _load_stage_template(stage)
    return template.format(
        stage_label=stage.upper(),
        energy_output_block=energy_output_block,
        dt_ps=dt_ps,
        nsteps=nsteps,
        constraints=settings["constraints"],
        vdw_modifier=settings["vdw_modifier"],
        dispersion_correction=settings["dispersion_correction"],
        tcoupl=settings["tcoupl"],
        temperature_k=settings["temperature_k"],
        cutoff_nm=settings["cutoff_nm"],
        **_coupling_group_fields(settings),
        pressure_block=pressure_block,
        trajectory_block=trajectory_block,
        gen_vel=gen_vel,
        gen_seed=gen_seed,
        continuation=continuation,
        rvdw_switch_line=_rvdw_switch_line(settings),
    )


#
# Protocol v2 (DD-151/DD-157, authorized 2026-08-09 for the controlled
# v1-vs-v2 experiment only). Everything below is additive: new
# functions, added alongside `resolve_stage_settings`/`generate_mdp`
# above without changing a single line of them. Deliberately NOT
# implemented as a `{define_block}` placeholder in the shipped
# `.mdp.j2` templates -- that would force every existing caller of
# `template.format(...)` (including v1's own `generate_mdp`) to supply
# a new kwarg. Instead `generate_mdp_v2` loads the same shipped
# template text via its own loader and renders it exactly as v1 does,
# then splices a `define = ...` line into the rendered text as a
# string operation, after the `pbc = xyz` line every template body
# has. This keeps the shipped `.mdp.j2` files and `generate_mdp`
# completely unchanged -- confirmed by `tests/unit/test_mdp_generator.py`
# and `tests/unit/test_protocol_v1_frozen.py` requiring no edits.
#

_STAGE_RESOURCE_NAMES_V2: dict[str, str] = {
    "minimize": "em.mdp.j2",
    "solvent_relax": "nvt.mdp.j2",
    "thermalize": "nvt.mdp.j2",
    "density_relax": "npt.mdp.j2",
    "restraint_release_w1": "npt.mdp.j2",
    "restraint_release_w2": "npt.mdp.j2",
    "restraint_release_w3": "npt.mdp.j2",
    # DD-153: named `production_v2`, never bare `production` -- see
    # execution_policy.py's `_STAGES_V2_CANONICAL` for why this is a
    # real fix (a v1/v2 filename collision was found and confirmed by
    # this implementation's own tests), not naming preference. The
    # template FILE reused is still `production.mdp.j2` (template body
    # identity is irrelevant to the collision; only the stage KEY/
    # output filename mattered).
    "production_v2": "production.mdp.j2",
}

_PBC_LINE = "pbc                     = xyz\n"
_DEFINE_LINE_TEMPLATE = "define                  = {flags}\n"

# `solvent_relax` generates initial velocities at 100 K (capped at target
# temperature) so cold post-EM atoms thermalize smoothly without LINCS blow-up,
# and `thermalize` preserves those velocities (`continuation=yes`, `gen-vel=no`)
# while ramping temperature linearly via GROMACS simulated annealing over 80% of
# the stage before holding a 20% plateau at the target temperature.
_V2_GEN_VEL_STAGES = frozenset({"solvent_relax"})
_V2_CONTINUATION_NO_STAGES = frozenset({"solvent_relax"})
_V2_SOLVENT_RELAX_START_TEMP_K = 100.0


def _load_stage_template_v2(stage: str) -> str:
    """v2's own template loader -- same `importlib.resources` mechanism
    as `_load_stage_template`, keyed by `_STAGE_RESOURCE_NAMES_V2`
    instead, so v1's loader/dict are never touched."""

    filename = _STAGE_RESOURCE_NAMES_V2[stage]
    try:
        resource = importlib.resources.files(_RESOURCE_PACKAGE).joinpath(*_RESOURCE_SUBPATH, filename)
        return resource.read_text(encoding="utf-8")
    except (FileNotFoundError, ModuleNotFoundError, OSError) as exc:
        subpath = "/".join(_RESOURCE_SUBPATH)
        raise PackagingError(
            f"Missing package resource 'dock2md/{subpath}/{filename}' -- "
            "this Dock2MD installation appears incomplete or corrupted.",
            fix_suggestion=(
                "Reinstall Dock2MD (`pip install -e . --no-deps`, see "
                "docs/INSTALL.md), then retry."
            ),
        ) from exc


def resolve_stage_settings_v2(gromacs_plan: GromacsExecutionPlanV2, stage: str) -> dict[str, Any]:
    """v2 analog of `resolve_stage_settings` -- same three-source
    reassembly (engine-neutral plan, GROMACS coupling realization,
    force-field-derived non-bonded treatment), extended with the
    per-stage restraint force constant and `posres_lig` flag DD-157
    requires. `restraint_release_w{1,2,3}` reads
    `plan.restraint_release[i-1]` (the 3-tuple field, DD-157 §5)."""

    if stage not in _STAGES_V2_CANONICAL:
        raise ValueError(
            f"Unknown v2 stage {stage!r} -- expected one of {_STAGES_V2_CANONICAL}.",
        )

    plan = gromacs_plan.plan
    ff_policy = get_receptor_policy(plan.force_field_family, require_ff_dir=False)
    common: dict[str, Any] = {
        "vdw_modifier": ff_policy.vdw_modifier,
        "dispersion_correction": ff_policy.dispersion_correction,
        "cutoff_nm": ff_policy.cutoff_nm,
    }

    if stage == "minimize":
        cutoff_override = plan.minimize.cutoff_override_nm
        if cutoff_override is not None:
            common["cutoff_nm"] = cutoff_override
            common["cutoff_override_nm"] = cutoff_override
        if ff_policy.rvdw_switch_nm is not None:
            common["rvdw_switch_nm"] = ff_policy.rvdw_switch_nm
        return {
            **common,
            "em_nsteps": plan.minimize.em_nsteps,
            "emtol": plan.minimize.emtol,
            "force_constant_kj_mol_nm2": plan.minimize.force_constant_kj_mol_nm2,
            "posres_lig": plan.minimize.posres_lig,
        }

    if stage.startswith("restraint_release_w"):
        window_index = int(stage[-1]) - 1
        stage_protocol = plan.restraint_release[window_index]
    elif stage == "production_v2":
        # `ExecutionPlanV2.production` is the dataclass FIELD name
        # (reuses v1's `MDStageProtocol` shape unchanged); the stage
        # STRING is `production_v2` (DD-153 collision fix, see
        # execution_policy.py) -- the two are deliberately different
        # spellings of the same role.
        stage_protocol = plan.production
    else:
        stage_protocol = getattr(plan, stage)

    cutoff_override = stage_protocol.cutoff_override_nm
    if cutoff_override is not None:
        common["cutoff_nm"] = cutoff_override
        common["cutoff_override_nm"] = cutoff_override
    if ff_policy.rvdw_switch_nm is not None:
        common["rvdw_switch_nm"] = ff_policy.rvdw_switch_nm

    coupling = gromacs_plan.coupling.per_stage.get(stage, {})

    # `production` reuses v1's own unrestrained `MDStageProtocol` (DD-157:
    # "production reuses the existing v1 dataclass unchanged"), which has
    # no restraint fields -- production is always force_constant=0,
    # posres_lig=False by definition, never read off the object.
    if stage == "production_v2":
        force_constant_kj_mol_nm2 = 0.0
        posres_lig = False
    else:
        force_constant_kj_mol_nm2 = stage_protocol.force_constant_kj_mol_nm2
        posres_lig = stage_protocol.posres_lig

    settings: dict[str, Any] = {
        **common,
        **coupling,
        "timestep_fs": stage_protocol.timestep_fs,
        "constraints": stage_protocol.constraints,
        "temperature_k": stage_protocol.temperature_k,
        "seed": -1 if stage_protocol.seed is None else stage_protocol.seed,
        "tau_t_ps": stage_protocol.tau_t_ps,
        "force_constant_kj_mol_nm2": force_constant_kj_mol_nm2,
        "posres_lig": posres_lig,
    }
    if stage_protocol.energy_output_interval_ps is not None:
        settings["energy_output_interval_ps"] = stage_protocol.energy_output_interval_ps
    if stage_protocol.pressure_bar is not None:
        settings["pressure_bar"] = stage_protocol.pressure_bar
        settings["pcoupltype"] = "isotropic"
        settings["tau_p_ps"] = stage_protocol.tau_p_ps
        settings["compressibility_bar"] = stage_protocol.compressibility_bar

    if stage == "production_v2":
        settings["production_length_ns"] = stage_protocol.production_length_ns
        if stage_protocol.trajectory_interval_ps is not None:
            settings["trajectory_interval_ps"] = stage_protocol.trajectory_interval_ps
    else:
        settings["stage_length_ps"] = stage_protocol.stage_length_ps

    return settings


def generate_mdp_v2(stage: str, settings: dict[str, Any]) -> str:
    """
    v2 analog of `generate_mdp`. Renders the same shipped template
    body v1 uses via its own loader (`_load_stage_template_v2`), then
    splices a `define = -DPOSRES[-DPOSRES_LIG]` line into the result
    when `settings["force_constant_kj_mol_nm2"] > 0` (stages 1-5);
    production (`force_constant_kj_mol_nm2 == 0`) gets no `define`
    line at all, matching DD-157 exactly. `generate_mdp` itself is
    never called and never edited.
    """

    if stage not in _STAGE_RESOURCE_NAMES_V2:
        raise ValueError(
            f"Unknown v2 stage {stage!r} -- expected one of {tuple(_STAGE_RESOURCE_NAMES_V2)}.",
        )

    if stage == "minimize":
        template = _load_stage_template_v2("minimize")
        text = template.format(rvdw_switch_line=_rvdw_switch_line(settings), **{
            k: v for k, v in settings.items() if k not in ("force_constant_kj_mol_nm2", "posres_lig", "cutoff_override_nm")
        })
        return _splice_define_line(text, stage, settings)

    dt_ps = settings["timestep_fs"] / 1000.0
    if stage in ("solvent_relax", "thermalize", "density_relax") or stage.startswith("restraint_release_w"):
        nsteps = int(round(settings["stage_length_ps"] / dt_ps))
    else:  # production
        nsteps = int(round(settings.get("production_length_ns", 10.0) * 1000.0 / dt_ps))

    continuation = "no" if stage in _V2_CONTINUATION_NO_STAGES else "yes"
    gen_vel = "yes" if stage in _V2_GEN_VEL_STAGES else "no"

    pressure_block = ""
    if "pcoupl" in settings:
        pressure_block = _PRESSURE_BLOCK_TEMPLATE.format(
            pcoupl=settings["pcoupl"],
            pcoupltype=settings["pcoupltype"],
            pressure_bar=settings["pressure_bar"],
            tau_p=_format_mdp_number(settings.get("tau_p_ps") or 2.0),
            compressibility=_format_mdp_number(settings.get("compressibility_bar") or 4.5e-5),
        )

    trajectory_block = ""
    if "trajectory_interval_ps" in settings:
        nstxout_compressed = max(1, int(round(settings["trajectory_interval_ps"] / dt_ps)))
        trajectory_block = _TRAJECTORY_BLOCK_TEMPLATE.format(nstxout_compressed=nstxout_compressed)

    energy_output_block = ""
    if "energy_output_interval_ps" in settings:
        nstenergy = max(1, int(round(settings["energy_output_interval_ps"] / dt_ps)))
        energy_output_block = _ENERGY_OUTPUT_BLOCK_TEMPLATE.format(nstenergy=nstenergy)

    gen_seed = int(settings.get("seed", -1))
    effective_temp_k = (
        min(_V2_SOLVENT_RELAX_START_TEMP_K, float(settings["temperature_k"]))
        if stage == "solvent_relax"
        else settings["temperature_k"]
    )
    coupling_settings = (
        {**settings, "temperature_k": effective_temp_k}
        if stage == "solvent_relax"
        else settings
    )

    template = _load_stage_template_v2(stage)
    text = template.format(
        stage_label=stage.upper(),
        energy_output_block=energy_output_block,
        dt_ps=dt_ps,
        nsteps=nsteps,
        constraints=settings["constraints"],
        vdw_modifier=settings["vdw_modifier"],
        dispersion_correction=settings["dispersion_correction"],
        tcoupl=settings["tcoupl"],
        temperature_k=effective_temp_k,
        cutoff_nm=settings["cutoff_nm"],
        **_coupling_group_fields(coupling_settings),
        pressure_block=pressure_block,
        trajectory_block=trajectory_block,
        gen_vel=gen_vel,
        gen_seed=gen_seed,
        continuation=continuation,
        rvdw_switch_line=_rvdw_switch_line(settings),
    )
    text = _splice_define_line(text, stage, settings)
    text = _splice_annealing_block(text, stage, settings)
    return _splice_refcoord_scaling_line(text, stage)


# DD-157 §5: "define = -DPOSRES -DPOSRES_LIG stays constant through
# stages 0-4; only the included posre file's fc changes between
# windows" -- `define` is retained even at restraint_release_w3's k=0
# (the posre file is written empty there, making inclusion a no-op).
# Only `production` drops `define` entirely. So whether the line is
# emitted is a STAGE-IDENTITY decision, never derived from the numeric
# force constant (which legitimately reaches 0 at w3 while `define`
# must still be present).
_V2_NO_DEFINE_STAGES = frozenset({"production_v2"})


def _splice_define_line(text: str, stage: str, settings: dict[str, Any]) -> str:
    if stage in _V2_NO_DEFINE_STAGES:
        return text
    flags = "-DPOSRES -DPOSRES_LIG" if settings.get("posres_lig") else "-DPOSRES"
    define_line = _DEFINE_LINE_TEMPLATE.format(flags=flags)
    if _PBC_LINE not in text:
        raise PackagingError(
            f"v2 template for this stage does not contain the expected "
            f"{_PBC_LINE.strip()!r} splice point -- cannot insert `define`.",
        )
    return text.replace(_PBC_LINE, _PBC_LINE + define_line, 1)


# DD-157 amendment (2026-08-26, ported to `main` 2026-08-31): emit
# `refcoord-scaling = com` for every v2 stage that combines active
# position restraints with pressure coupling.
#
# This is a real DD-151 campaign finding, not a design preference.
# VAL-010's `density_relax` failed reproducibly (3/3 attempts, three
# different rupture residues -- consistent with chaotic trajectory
# divergence rather than one fixed defect) with a LINCS blow-up preceded
# by a smooth-then-exponential `Position Rest.` runaway (2 -> 14.9M
# kJ/mol over ~0.8 ps) while the box compressed ~15% under the
# newly-active `c-rescale` barostat. Root cause: `refcoord-scaling` was
# unset (GROMACS default `no`), so the barostat rescales restrained
# atoms' coordinates with the box while each stage's `posre.itp`
# reference coordinates stay fixed -- a documented GROMACS interaction,
# not a novel one.
#
# Controlled single-variable diagnostics with `gmx dump -s`-verified
# active restraints were subsequently run on all five corpus systems and
# showed reduced restraint-energy instability in every case. The
# parameter is therefore REQUIRED for these stages, not optional; see
# docs/DESIGN_DECISIONS.md's DD-157 addendum (2026-08-31) for the full
# evidence trail, and note that it explicitly does NOT bear on whether
# Protocol v2 becomes the default -- that decision remains open in
# DD-151.
#
# Scope: exactly the four v2 stages sharing the restraint +
# `pcoupl=c-rescale` combination. `restraint_release_w1-3` were never
# independently observed to fail but carry the identical exposure, and
# are included deliberately rather than left as an unverified gap.
# `minimize` (no pressure coupling), `solvent_relax`/`thermalize` (no
# pressure coupling yet -- DD-157's `gen-vel` stages) and `production_v2`
# (`define` dropped entirely, so no active restraints for a reference to
# drift from) are unaffected; none carry this combination.
_V2_REFCOORD_SCALING_COM_STAGES = frozenset({
    "density_relax",
    "restraint_release_w1",
    "restraint_release_w2",
    "restraint_release_w3",
})
_REFCOORD_SCALING_LINE = "refcoord-scaling        = com\n"


def _splice_annealing_block(text: str, stage: str, settings: dict[str, Any]) -> str:
    if stage != "thermalize":
        return text
    end_t = float(settings["temperature_k"])
    start_t = _V2_SOLVENT_RELAX_START_TEMP_K
    if end_t <= start_t:
        return text
    if _PBC_LINE not in text:
        raise PackagingError(
            f"v2 template for this stage does not contain the expected "
            f"{_PBC_LINE.strip()!r} splice point -- cannot insert annealing block.",
        )
    stage_len = float(settings["stage_length_ps"])
    ramp_end = round(0.8 * stage_len, 6)
    n_grps = len(_TC_GRPS)
    time_pts = f"0 {_format_mdp_number(ramp_end)} {_format_mdp_number(stage_len)}"
    temp_pts = f"{_format_mdp_number(start_t)} {_format_mdp_number(end_t)} {_format_mdp_number(end_t)}"
    anneal_lines = (
        f"annealing               = {' '.join('single' for _ in range(n_grps))}\n"
        f"annealing-npoints       = {' '.join('3' for _ in range(n_grps))}\n"
        f"annealing-time          = {' '.join(time_pts for _ in range(n_grps))}\n"
        f"annealing-temp          = {' '.join(temp_pts for _ in range(n_grps))}\n"
    )
    return text.replace(_PBC_LINE, _PBC_LINE + anneal_lines, 1)


def _splice_refcoord_scaling_line(text: str, stage: str) -> str:
    if stage not in _V2_REFCOORD_SCALING_COM_STAGES:
        return text
    if _PBC_LINE not in text:
        raise PackagingError(
            f"v2 template for this stage does not contain the expected "
            f"{_PBC_LINE.strip()!r} splice point -- cannot insert "
            f"`refcoord-scaling`.",
        )
    return text.replace(_PBC_LINE, _PBC_LINE + _REFCOORD_SCALING_LINE, 1)
