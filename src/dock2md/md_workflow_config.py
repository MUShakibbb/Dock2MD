"""
md_workflow_config.py

DD-069: the MD-workflow YAML config, mirroring `workflow_config.py`'s
own real, established style exactly -- inline dict validation (never
nested per-section dataclasses), `_reject_unknown`, typed getters,
hard errors on unknown keys, CLI > YAML > defaults precedence. Flat,
single-compound scope (`dock2md md run` runs ONE receptor+ligand
through the pipeline; batch MD orchestration is a future checkpoint's
decision, not implied here).

Why these validators are NOT imported from `workflow_config.py`
-------------------------------------------------------------
`workflow_config.py`'s own `_require_string`/`_require_number`/etc.
are real, well-tested, and would be the natural reuse target (DD-067's
own precedent: reuse a small shared probe rather than duplicate it).
But they raise `WorkflowConfigError` internally, hardcoded, and
`WorkflowConfigError` predates `Dock2MDError` and is not one of its
subclasses -- importing them here would make every MD config error
surface as a docking-flavored `WorkflowConfigError`, which is simply
the wrong exception identity for this module. `MDWorkflowConfigError`
(below) is a real `Dock2MDError` subclass instead, gaining the new
structured `expected`/`found` rendering (DD-069, `exceptions.py`) that
`WorkflowConfigError` -- being a plain `Exception` -- cannot. The ~8
validators below are therefore small, deliberate, parameterized
duplicates, not an oversight.

Scientific validation is never duplicated here
-------------------------------------------------------------
The `protocol:` section is validated for TYPE correctness only
(numbers are numbers, strings are strings, unknown keys rejected) --
its actual scientific meaning (Type A/B/C/D outcomes, timestep/
constraint consistency, etc.) is `ScientificValidator`'s job alone
(`execution_policy.py`, already built, already tested). This module
passes the validated dict straight to `ExecutionPolicy.build_plan`
unchanged.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Optional

from .analysis_engine import (
    _DEFERRED_CAPABILITIES,
    DEFAULT_APO_CAPABILITIES,
    DEFAULT_CAPABILITIES,
    DEFAULT_OPENMM_CAPABILITIES,
    GROMACS_ONLY_CAPABILITIES,
    KNOWN_CAPABILITIES,
    LIGAND_REQUIRED_CAPABILITIES,
)
from .ligand_chemistry_restoration import SUPPORTED_REFERENCE_FORMATS
from .charmm_gui_project import CharmmGuiProject, resolve_charmm_gui_project, resolve_charmm_gui_split_project
from .exceptions import Dock2MDError
from .force_field_policy import get_receptor_policy
from .ligand_selector import LigandSelectorSyntaxError, parse_qualified_ligand_selector

# DD-249: analysis_engine.py's own set, not a second list. This used to
# be derived as DEFAULT - DEFAULT_APO, which covers only the default
# capabilities and so let an apo config request the opt-in
# `reference_interactions` without a load-time refusal.
_LIGAND_REQUIRED_CAPABILITIES = LIGAND_REQUIRED_CAPABILITIES

# DD-124: same derivation discipline as `_LIGAND_REQUIRED_CAPABILITIES`
# above -- analysis_engine.py's own public set, not a second independently
# maintained list of GROMACS-subprocess-bound capabilities.
#
# DD-346: this was `DEFAULT_CAPABILITIES - DEFAULT_OPENMM_CAPABILITIES`, which
# can only ever name a DEFAULT capability, so `water_site` (opt-in, and as
# GROMACS-bound as the other two) was never refused for `engine: openmm` here.
_GROMACS_ONLY_CAPABILITIES = GROMACS_ONLY_CAPABILITIES


class MDWorkflowConfigError(Dock2MDError):
    """An MD workflow YAML config failed validation -- never a raw KeyError/TypeError reaching the caller."""


_TOP_LEVEL_KEYS = {
    "system", "receptor", "complex", "ligand", "force_field", "protocol", "solvation", "analysis", "output", "execution",
    "engine", "openmm", "charmm_gui",
    # DD-201: `metal_site.policy` -- what to do when a ligand-coordinating
    # metal site is detected and the metal model in force cannot
    # represent it. Absent means the default, `refuse`.
    "metal_site",
    # DD-475: `heteroatoms.policy` -- what to do when the receptor derived from a
    # complex would lose a non-water heteroatom residue (a cofactor, a buffer,
    # a sugar; DD-210). Absent means the default, `strip` (the pre-DD-475
    # behaviour, logged).
    "heteroatoms",
    # DD-498: `steric_clash.policy` -- what to do when a ligand heavy atom
    # overlaps a protein heavy atom below 0.75 * sum(r_vdW). Absent means `refuse`.
    "steric_clash",
    # DD-167's own top-level section. Every other name above is the
    # pre-DD-167 spelling, kept permanently -- see _normalize_dd167_*.
    "input",
}

#
# DD-167: the `input:`/`force_field:` `enabled:` vocabulary.
#
# The pre-DD-167 spelling scatters one decision across several top-level
# keys -- `complex:`/`receptor:`/`ligand:`/`system.mode`/`charmm_gui:`
# all encode "which shape of input is this," and `force_field.family:`
# encodes a choice whose companion keys live beside it rather than under
# it. Both are mutually-exclusive-shape problems, which is exactly what
# an `enabled:` block expresses well -- the same shape
# `docking.box`'s four modes already use in `workflow_standard.yaml`.
# This is NOT a fake switch added for syntax highlighting
# (docs/YAML_DESIGN_PRINCIPLES.md principle 2): each mode carries its own
# companion keys, and "which one is on" is otherwise inferable only by
# noticing which top-level keys happen to be present.
#
# Implemented as a NORMALIZATION layer, deliberately, not as a second
# parser: `_normalize_dd167_vocabulary` rewrites a new-spelling document
# into the exact pre-DD-167 shape and everything below runs unchanged.
# One validation path, not two that can drift -- the same reason
# `md_run_orchestrator.normalize_charmm_gui_for_gromacs` is a
# preprocessing layer rather than a second execution branch.
#
# The old spelling keeps parsing forever (principle 5), not for one
# deprecation window. Mixing the two in one document is a hard,
# clearly-worded error, never a merge or a last-one-wins.
#
#
# `str`/`mol2` live here, not under `force_field`, because they are FILES
# THE USER SUPPLIES describing their own molecule -- the same category as
# `file`/`reference`/`directory`. The CHARMM-GUI job directory (mode 4)
# is the other route to exactly these parameters and was always an input;
# splitting the two routes across two sections was the inconsistency this
# fixes. What stays under `force_field.charmm36` is `ligand_name`, which
# is not a file at all but a rename target (see DN-005).
#
#
# The modes are the real FILE SETS the machinery consumes, one per
# combination -- not one shape with optional extras hanging off it. A
# user matches the files on their disk to a mode, and the mode's own
# banner names the force fields and engines that can consume it.
#
# The `_cgenff` variants exist because their file set genuinely differs:
# they carry `.str`/`.mol2` and, per DD-168, need no `reference` at all,
# since the `.mol2` already IS the authoritative ligand chemistry.
#
_INPUT_MODE_KEYS = {
    "complex": {
        "enabled", "file", "reference", "identifier", "resname",
        "chemistry_basis", "ligand_source",
    },
    "complex_cgenff": {
        "enabled", "file", "str", "mol2", "reference", "identifier", "resname",
        "chemistry_basis", "ligand_source",
    },
    "receptor_and_pose": {
        "enabled", "receptor", "pose", "reference", "identifier", "resname",
        "chemistry_basis", "ligand_source",
    },
    "receptor_and_pose_cgenff": {
        "enabled", "receptor", "pose", "str", "mol2", "reference", "identifier", "resname",
        "chemistry_basis", "ligand_source",
    },
    "apo": {"enabled", "file", "receptor", "identifier"},
    "charmm_gui": {"enabled", "directory", "identifier", "ligand_resname"},
    "charmm_gui_split": {
        "enabled", "receptor_directory", "ligand_directory", "pose", "reference",
        "ligand_mol2", "identifier", "ligand_resname",
    },
}
# DD-249: every mode that takes a `reference` also takes DD-227's
# `ligand_chemistry` spelling of it (resolved in the `input:` translation).
for _mode_keys in _INPUT_MODE_KEYS.values():
    if "reference" in _mode_keys:
        _mode_keys.add("ligand_chemistry")
del _mode_keys
# Required keys per mode, checked against the NEW spelling so the error
# names the key the user actually wrote. `identifier` is deliberately
# absent from every mode -- see `_derive_identifier`. `reference` is
# absent from the `_cgenff` modes -- see DD-168.
_INPUT_MODE_REQUIRED = {
    "complex": ("file", "reference"),
    "complex_cgenff": ("file", "reference", "str", "mol2"),
    "receptor_and_pose": ("receptor", "pose", "reference"),
    "receptor_and_pose_cgenff": ("receptor", "pose", "reference", "str", "mol2"),
    "apo": (),          # `file` (or its `receptor` alias) checked separately
    "charmm_gui": ("directory",),
    "charmm_gui_split": ("receptor_directory", "ligand_directory", "pose"),
}
# Modes whose file set only makes sense with `force_field.charmm36`.
_CGENFF_INPUT_MODES = frozenset({"complex_cgenff", "receptor_and_pose_cgenff"})
# The `_cgenff` twin of each ligand-bearing mode that lacks `.str`/`.mol2`.
# An explicit map, never an f-string, so a refusal can only ever suggest a
# mode that exists (F-18: `input.apo_cgenff` was suggested, and exists nowhere).
_CGENFF_TWIN_MODE = {"complex": "complex_cgenff", "receptor_and_pose": "receptor_and_pose_cgenff"}
# Ligand-parameterization keys of `force_field.charmm36`: meaningless in apo
# mode, which has no ligand (DD-070).
_CHARMM36_LIGAND_KEYS = ("ligand_name", "resname", "cgenff_charmm2gmx_script", "err_path")

# DD-171: derived from the reader itself, never a second hand-kept list.
_SUPPORTED_REFERENCE_SUFFIXES = frozenset(
    f".{fmt}" for fmt in SUPPORTED_REFERENCE_FORMATS
)
# DD-167: `identifier` is a bookkeeping label -- the ledger's compound_id,
# the resume key, the provenance and manifest name. It never builds a
# filesystem path, and the ledger it keys is workspace-scoped
# (`replica_spec.workspace / "md.ledger.csv"`), so it cannot collide
# across runs that do not already share a workspace. Requiring the user
# to restate an identity their input file already carries is friction
# with no safety value, so it is optional everywhere and derived when
# omitted.
#
# Ligand-bearing modes derive `LIG`, the same default the Quick MD CLI
# already uses. Ligand-free modes have no ligand name to borrow, so they
# take the stem of whatever the user pointed at. Deliberately NOT a fixed
# "apo" string: every apo run would then share one ledger identity.
#
# This is NOT the case DN-005 rejected. That value is written into
# topology and coordinate files and is constrained to 1-4 alphanumeric
# characters; this one is a label that cannot change a result.
_DEFAULT_LIGAND_IDENTIFIER = "LIG"
# DD-167's merge: `CGenFF` and `CHARMM` were never two force fields.
# force_field_policy.py's two entries are field-for-field identical
# (charmm36-feb2026_cgenff-5.0, tip3p, Force-switch, rvdw-switch 1.0,
# cutoff 1.2), and on GROMACS `normalize_charmm_gui_for_gromacs` converts
# the CHARMM-GUI route INTO the CGenFF route before anything runs. They
# are one force field reached by two provenance routes, so the user picks
# `charmm36:` and the route follows from which input mode is on.
_FORCE_FIELD_BLOCK_KEYS = {
    "gaff2": {"enabled", "acpype_bin"},
    # `ligand_name` is DD-167's name for what the pre-DD-167 schema called
    # `force_field.resname`. Both are accepted; supplying both is an
    # error. The rename exists because `resname` already meant something
    # unrelated one block away (`input.<mode>.resname` selects WHICH
    # residue is the ligand), while this value is the clean 1-4
    # alphanumeric name Dock2MD RENAMES CGenFF's output to -- it is
    # expected to differ from the identifier inside the supplied files.
    # See DN-005 for why it can never be inferred from them.
    #
    # It stays under `force_field` rather than becoming a general
    # `ligand.name`: source-traced, `ACPYPEBackend` and `OpenFFBackend`
    # have no such parameter at all -- only `CGenFFBackend` takes it, and
    # only because the external `cgenff_charmm2gmx.py` derives its output
    # filenames from an arbitrary token in the `.str`.
    "charmm36": {"enabled", "ligand_name", "resname", "ff_dir", "cgenff_charmm2gmx_script", "err_path"},
    "openff": {"enabled", "offxml"},
}
# New block name -> the internal `force_field.family` string it becomes.
# `charmm36` is resolved per-route in `_normalize_dd167_vocabulary`.
_FORCE_FIELD_BLOCK_FAMILY = {"gaff2": "GAFF2", "openff": "OpenFF"}
# Old top-level keys that encode the same decision `input:` now owns.
_DD167_SUPERSEDED_TOP_LEVEL = ("system", "receptor", "complex", "ligand", "charmm_gui")
# DD-078's own target shape (`engine: gromacs # future: openmm`), Phase
# D.3: matches `backend_protocols.py`'s registry keys exactly -- kept
# as a plain local literal, not derived from that module, so validating
# this one string never requires importing `openmm_backend.py` (and
# therefore the real `openmm` package) just to check a config file.
_VALID_ENGINES = {"gromacs", "openmm"}
_DEFAULT_ENGINE = "gromacs"
#
# DD-070: `system.mode` ("complex" | "apo", default "complex" -- every
# pre-DD-070 YAML/test is unaffected) is the ONE place this module
# reads user-declared intent about ligand presence. Every downstream
# module asks `PreparedSystem.has_ligand`/`PreparedTrajectory.
# ligand_residue_name is not None` instead -- `mode` never propagates
# past `md_run_orchestrator.py`'s own top-level branch.
#
_SYSTEM_KEYS = {"mode", "identifier"}
_LIGAND_KEYS = {"identifier", "docked_complex", "reference", "chemistry_basis", "ligand_source", "resname"}
_FORCE_FIELD_COMMON_KEYS = {"family"}
_FORCE_FIELD_GAFF2_KEYS = _FORCE_FIELD_COMMON_KEYS | {"acpype_bin"}
_FORCE_FIELD_CGENFF_KEYS = _FORCE_FIELD_COMMON_KEYS | {
    "str_path", "mol2_path", "resname", "ff_dir", "cgenff_charmm2gmx_script", "err_path",
}
# DD-081: OpenFF's only real, family-specific input is the requested
# OFFXML force-field identifier itself (DD-064B Q4's own finding: its
# semantic version is not introspectable from a loaded `ForceField`
# object, so the request string IS the provenance record) -- optional,
# defaulting to `openff_backend.py`'s own `openff-2.2.0.offxml` (Sage).
_FORCE_FIELD_OPENFF_KEYS = _FORCE_FIELD_COMMON_KEYS | {"offxml"}
# DD-070: apo mode has no ligand to parameterize -- only the keys that
# select the RECEPTOR's own force field are meaningful (`family`
# itself, plus `ff_dir` for CGenFF, which has no GROMACS-bundled
# equivalent -- see `force_field_policy.py`). `str_path`/`mol2_path`/
# `resname`/`cgenff_charmm2gmx_script`/`err_path` all parameterize a
# ligand that does not exist in apo mode and are rejected as unknown.
_FORCE_FIELD_APO_GAFF2_KEYS = _FORCE_FIELD_COMMON_KEYS
_FORCE_FIELD_APO_CGENFF_KEYS = _FORCE_FIELD_COMMON_KEYS | {"ff_dir"}
# DD-081: apo mode + OpenFF is scientifically meaningful (there is no
# ligand to parameterize either way, so `family` here only selects the
# RECEPTOR's own protein force field via force_field_policy.py, exactly
# like GAFF2's apo case) -- `offxml` is rejected as unknown in apo mode,
# since it configures ligand parameterization that does not happen.
_FORCE_FIELD_APO_OPENFF_KEYS = _FORCE_FIELD_COMMON_KEYS
# DD-090: family: CHARMM takes no file-path keys of its own under
# force_field: at all -- every real input path comes from
# charmm_gui.directory instead (a single, auto-discovered project
# directory, not individually-named keys -- see charmm_gui_project.py).
# This holds for engine: openmm (openmmforcefields' bundled
# charmm/charmm36.xml needs no local force-field directory). engine:
# gromacs is the one exception: GROMACS has no bundled CHARMM36/
# CGenFF-5.0 equivalent (force_field_policy.py's own "CHARMM" entry,
# same as the manual "CGenFF" family's requirement), so it needs the
# same explicit force_field.ff_dir the manual CGenFF/GROMACS workflow
# already requires.
_FORCE_FIELD_CHARMM_KEYS = _FORCE_FIELD_COMMON_KEYS
# DD-251 (F-24): on GROMACS the CHARMM-GUI route is normalized INTO the
# CGenFF route (`normalize_charmm_gui_for_gromacs`), which runs the external
# converter -- so the converter override is as meaningful here as there.
_FORCE_FIELD_CHARMM_GROMACS_KEYS = _FORCE_FIELD_COMMON_KEYS | {"ff_dir", "cgenff_charmm2gmx_script"}
_CHARMM_GUI_KEYS = {
    "directory", "ligand_resname",
    # DD-174: split-directory alternative to `directory` -- see
    # `resolve_charmm_gui_split_project`.
    "receptor_directory", "ligand_directory", "pose", "reference", "mol2",
}
# DD-174: the split-mode keys required together, as an alternative to
# `directory` -- never mixed with it, never partially supplied.
_CHARMM_GUI_SPLIT_KEYS = frozenset({"receptor_directory", "ligand_directory", "pose", "reference", "mol2"})
# `reference`/`mol2` are optional overrides (auto-detected from
# `ligand_directory` when omitted) -- only these three are required
# together to select the split shape at all.
_CHARMM_GUI_SPLIT_REQUIRED_KEYS = frozenset({"receptor_directory", "ligand_directory", "pose"})
#
# DD-204: `expected_interactions` names an EXTERNAL YAML declaring which
# interactions the experiment supports. It is a path, deliberately, not
# an inline list -- the declaration is a scientific claim that belongs in
# version control on its own, readable beside the document that argued
# for it, and reusable across every run and arm that shares it.
#
#
# DD-346: `water_site` (DD-224) is read by the loader below and consumed by
# the orchestrator, but was never added here, so a config that declared the
# block the capability's own refusal asks for was refused as an unknown key.
#
_ANALYSIS_KEYS = {"capabilities", "expected_interactions", "water_site"}
_WATER_SITE_KEYS = {"reference", "site_atoms", "cutoff_nm"}
_OUTPUT_KEYS = {"workspace"}
_EXECUTION_KEYS = {"resume", "gmx_bin", "nt", "replicas"}
# DD-138: the closed key set of `protocol.advanced:`. Six parameters,
# each selected because the publication-reporting literature treats it
# as Essential or Commonly-reported AND researchers genuinely adjust
# it -- never merely because GROMACS accepts it. Everything else the
# audit surfaced stays internal (auto-tuned, or expert-only with no use
# case in this system class) or force-field-controlled (`vdw_modifier`,
# `dispersion_correction`, `rvdw_switch_nm`, the water model -- a
# coupled set that only stays scientifically consistent if chosen
# together, which is why it is chosen for you).
_PROTOCOL_ADVANCED_KEYS = {
    "tau_t_ps", "tau_p_ps", "compressibility_bar",
    "emtol_kj_mol_nm", "energy_output_interval_ps", "cutoff_nm",
}
# DD-322: protocol keys in GROMACS vocabulary that `engine: openmm` accepts and never reads. OpenMM
# thermostats with a `LangevinMiddleIntegrator`, couples pressure with an isotropic
# `MonteCarloBarostat` and minimises with its own default tolerance, so none of these has any effect
# there, yet the plan used to carry them and the provenance to call them "preserved as declared".
# Each entry is the package default (what the shipped templates declare, so those still load) and
# what OpenMM does instead. A value other than the default is refused for `engine: openmm`; `None`
# means the key has no default, so any value is a non-default. Pinned to `ExecutionPolicy`'s own
# defaults by `tests/unit/test_dd322_openmm_protocol_keys.py`.
_OPENMM_UNUSED_FLAT_KEYS: dict[str, tuple[Any, str]] = {
    "tcoupl": ("v-rescale", "OpenMM thermostats with a LangevinMiddleIntegrator; `openmm.friction_per_ps` sets its coupling"),
    "pcoupl": ("c-rescale", "OpenMM couples pressure with a MonteCarloBarostat"),
    "pcoupltype": ("isotropic", "OpenMM's MonteCarloBarostat is isotropic"),
}
_OPENMM_UNUSED_ADVANCED_KEYS: dict[str, tuple[Any, str]] = {
    "tau_t_ps": (0.1, "`openmm.friction_per_ps` is the Langevin friction, a different quantity, and no conversion is made"),
    "tau_p_ps": (2.0, "the MonteCarloBarostat has no relaxation time"),
    "compressibility_bar": (4.5e-5, "the MonteCarloBarostat has no compressibility setting"),
    "emtol_kj_mol_nm": (1000.0, "OpenMM minimises with its default tolerance"),
    "energy_output_interval_ps": (None, "use `openmm.state_report_interval_steps`, in steps"),
}

# DD-249: the flat `protocol:` keys, closed. Each one is read by
# `ExecutionPolicy` (or `seed` by the replica planner, `version` by the
# orchestrator). Before this set existed a misspelt key such as
# `temperture_k` loaded without complaint, and the run used the default
# temperature -- a wrong result that looks right.
_PROTOCOL_FLAT_KEYS = {
    "version", "temperature_k", "pressure_bar", "timestep_fs", "constraints",
    "tcoupl", "pcoupl", "pcoupltype", "seed", "em_nsteps", "nvt_length_ps",
    "npt_length_ps", "production_length_ns", "trajectory_interval_ps",
}

# DD-356 (DN-036): the production must leave at least this many trajectory frames after t = 0.
# Two is the floor the fluctuation analyses need (RMSF, PCA, covariance, DCCM): one frame gives an
# RMSF of exactly 0.0 for every residue and no covariance at all. The three defaults are
# `ExecutionPolicy`'s own (`_stage_settings`), pinned by `tests/unit/test_dd356_production_frame_floor.py`,
# because the count must be made from the values the run will actually use.
MIN_PRODUCTION_FRAMES = 2
DEFAULT_TIMESTEP_FS = 2.0
DEFAULT_CONSTRAINTS = "h-bonds"  # what the run uses when `protocol.constraints` is unset
DEFAULT_PRODUCTION_LENGTH_NS = 10.0
DEFAULT_TRAJECTORY_INTERVAL_PS = 10.0


# F-Y5/F-Y6 (0142946 qualification): the numeric `protocol:` keys and what each may be. The loop that
# reads `protocol:` checks type only, and treats a string as acceptable for every key, so
# `production_length_ns: -1.0` produced `nsteps = -500000` (which `mdrun` reads as "run until killed"),
# `timestep_fs: 0` a `ZeroDivisionError` after the system was built, and `timestep_fs: "ten"` a
# `TypeError` after the same 49 s. (key -> (kind, lowest allowed, whether the lowest value itself is allowed))
_PROTOCOL_NUMERIC_RULES = {
    "production_length_ns": ("number", 0.0, False),
    "timestep_fs": ("number", 0.0, False),
    "temperature_k": ("number", 0.0, False),
    "trajectory_interval_ps": ("number", 0.0, False),
    "nvt_length_ps": ("number", 0.0, True),
    "npt_length_ps": ("number", 0.0, True),
    "pressure_bar": ("number", 0.0, True),
    "em_nsteps": ("integer", 0, True),
    "seed": ("integer", None, True),
}


def validate_protocol_numbers(protocol: dict) -> None:
    """
    F-Y5/F-Y6: refuse a numeric `protocol:` value that is the wrong type, not finite, or outside the
    range in which it means anything. Runs wherever the protocol is read (the loader and the
    `md quick` path), before any `gmx` call and before anything is built; it does not touch
    `mdp_generator.py`. `mdrun` treats a negative step count as unlimited, which is why a negative
    length is refused here rather than left to the engine.
    """

    for key, (kind, lowest, lowest_allowed) in _PROTOCOL_NUMERIC_RULES.items():
        if key not in protocol:
            continue
        value = protocol[key]
        path = f"protocol.{key}"
        if kind == "integer":
            _require_int(path, value)
        else:
            _require_number(path, value)
        if lowest is None:
            continue
        if value < lowest or (value == lowest and not lowest_allowed):
            bound = f">= {lowest:g}" if lowest_allowed else f"> {lowest:g}"
            raise MDWorkflowConfigError(
                f"'{path}' is {value!r}, which is outside the range in which it means anything.",
                expected=f"a {kind} {bound}",
                found=f"{value!r}",
                fix_suggestion=f"Set {path} to a value {bound}.",
            )


def production_frame_count(protocol: dict) -> Optional[int]:
    """
    DD-356: the number of trajectory frames the production writes after t = 0, or `None` when an
    input is missing a usable positive number (the type and range validators report that).

    The step arithmetic is the backends' own: `nsteps = max(1, round(production_ps / dt_ps))`
    (`openmm_backend.py`; `mdp_generator.py` without the `max`) and `interval = max(1,
    round(trajectory_interval_ps / dt_ps))` (both). OpenMM's `DCDReporter` reports at every full
    interval and never at step 0, so it writes `nsteps // interval` frames; a production shorter
    than one interval leaves a 0-byte `production.dcd`. GROMACS (`nstxout-compressed`) also writes
    step 0, the production's starting structure, which is not production dynamics, so the count
    after t = 0 is the same `nsteps // interval` on both engines. Measured for DD-356 on OpenMM
    8.5.2 and GROMACS 2026.3 (EV-BENCH-260).
    """

    values = []
    for key, default in (
        ("timestep_fs", DEFAULT_TIMESTEP_FS),
        ("production_length_ns", DEFAULT_PRODUCTION_LENGTH_NS),
        ("trajectory_interval_ps", DEFAULT_TRAJECTORY_INTERVAL_PS),
    ):
        value = protocol.get(key, default)
        if isinstance(value, bool) or not isinstance(value, (int, float)) or not value > 0:
            return None
        values.append(float(value))
    timestep_fs, production_length_ns, trajectory_interval_ps = values
    dt_ps = timestep_fs / 1000.0
    nsteps = max(1, int(round(production_length_ns * 1000.0 / dt_ps)))
    interval = max(1, int(round(trajectory_interval_ps / dt_ps)))
    return nsteps // interval


def refuse_inconsistent_timestep_constraints(protocol: dict) -> None:
    """
    Review of 2026-11-12 (F3): refuse, when the config is read, a time step beyond 2 fs paired with
    constraints other than `all-bonds`. That is DD-063C's own Type A example; it was enforced only
    when `md run` reached the NVT stage, so `validate-config` and `md prepare` accepted a config that
    `md run` then refused after the system was built. The rule is not copied: this calls the same
    function `execution_policy` runs at execution (one rule, two layers), with the defaults the
    run itself uses, and the runtime check stays for configs built in Python.
    """

    from .exceptions import ExecutionPolicyError
    from .execution_policy import _validate_timestep_constraints

    timestep_fs = protocol.get("timestep_fs", DEFAULT_TIMESTEP_FS)
    constraints = protocol.get("constraints", DEFAULT_CONSTRAINTS)
    if isinstance(timestep_fs, bool) or not isinstance(timestep_fs, (int, float)):
        return  # a wrong type is refused by `validate_protocol_numbers`, with its own message
    try:
        _validate_timestep_constraints("config", float(timestep_fs), constraints)
    except ExecutionPolicyError as exc:
        raise MDWorkflowConfigError(
            f"'protocol.timestep_fs' is {timestep_fs!r} fs with 'protocol.constraints' "
            f"{constraints!r}: a time step beyond 2 fs requires constraints 'all-bonds'.",
            expected="timestep_fs <= 2.0, or constraints: all-bonds",
            found=f"timestep_fs={timestep_fs!r}, constraints={constraints!r}",
            fix_suggestion="Set protocol.timestep_fs to 2.0 or less, or set protocol.constraints to "
                           "'all-bonds'.",
        ) from exc


def refuse_short_production(
    protocol: dict, *, production_key: str = "protocol.production_length_ns", interval_settable: bool = True,
) -> None:
    """
    DD-356 (DN-036): refuse a protocol whose production leaves fewer than `MIN_PRODUCTION_FRAMES`
    trajectory frames after t = 0. Refused, not warned: with fewer than two frames the run either
    fails at analysis after the whole simulation (and resume repeats the failure), or, with the
    fluctuation analyses left out, finishes with exit 0 and an RMSF of 0.0 everywhere.

    `production_key` names the setting as the user wrote it (`--time` on the `md quick` path), and
    `interval_settable=False` drops the advice to change the interval where no flag can (`md quick`).
    """

    frames = production_frame_count(protocol)
    if frames is None or frames >= MIN_PRODUCTION_FRAMES:
        return
    timestep_fs = float(protocol.get("timestep_fs", DEFAULT_TIMESTEP_FS))
    length_ns = float(protocol.get("production_length_ns", DEFAULT_PRODUCTION_LENGTH_NS))
    interval_ps = float(protocol.get("trajectory_interval_ps", DEFAULT_TRAJECTORY_INTERVAL_PS))
    interval_source = (
        "protocol.trajectory_interval_ps" if "trajectory_interval_ps" in protocol
        else "protocol.trajectory_interval_ps (not set; the default)"
    )
    minimum_length_ns = MIN_PRODUCTION_FRAMES * interval_ps / 1000.0
    maximum_interval_ps = length_ns * 1000.0 / MIN_PRODUCTION_FRAMES
    raise MDWorkflowConfigError(
        f"The production would write {frames} frame(s) of trajectory after t = 0; analysis needs at "
        f"least {MIN_PRODUCTION_FRAMES}. {production_key} = {length_ns:g} ns is shorter than "
        f"{MIN_PRODUCTION_FRAMES} x {interval_source} = {interval_ps:g} ps.",
        expected=(
            f"{production_key} >= {MIN_PRODUCTION_FRAMES} x protocol.trajectory_interval_ps "
            f"(frames after t = 0 = floor(production steps / interval steps), at timestep "
            f"{timestep_fs:g} fs)"
        ),
        found=f"{production_key} = {length_ns:g} ns, protocol.trajectory_interval_ps = {interval_ps:g} ps",
        fix_suggestion=(
            (
                f"Set {production_key} to at least {minimum_length_ns:g} ns, or set "
                f"protocol.trajectory_interval_ps to at most {maximum_interval_ps:g} ps. "
                if interval_settable else
                f"Set {production_key} to at least {minimum_length_ns:g} ns. This path always uses "
                f"the {interval_ps:g} ps default interval; a shorter interval needs a YAML config "
                "(protocol.trajectory_interval_ps). "
            )
            + "A production shorter than one interval writes no frame at all on OpenMM and only the "
            "starting structure on GROMACS."
        ),
    )


# Protocol v2 (DD-151/DD-157, authorized 2026-08-09 for the controlled
# v1-vs-v2 experiment only). A NEW, separate closed key set -- never
# merged into `_PROTOCOL_ADVANCED_KEYS` above. That set's own rationale
# (DD-138: every member maps to exactly one v1 `.mdp` field, chosen
# because the publication-reporting literature treats it as Essential/
# Commonly-reported for v1's four-stage protocol specifically) does not
# extend to v2's different scientific vocabulary (a restraint ladder,
# RMSD gates, per-stage lengths) -- folding the two together would
# corrupt `advanced`'s closed-set meaning for v1 users who never touch
# v2.
_PROTOCOL_V2_KEYS = {
    "opening_force_constant_kj_mol_nm2",
    "restraint_release_ks",
    "rmsd_tolerance_nm",
    "stage_sequence",
    "solvent_relax_length_ps",
    "thermalize_length_ps",
    "density_relax_length_ps",
    "restraint_release_window_ps",
}

_PROTOCOL_VERSIONS = {"v1", "v2"}
_DEFAULT_PROTOCOL_VERSION = "v1"
_PROTOCOL_V2_STAGE_SEQUENCES = {"6stage_canonical", "5stage_fallback"}

_SOLVATION_KEYS = {"box", "ions"}
_SOLVATION_BOX_KEYS = {"type", "distance_nm"}
_SOLVATION_IONS_KEYS = {"concentration_m", "positive", "negative"}
# One YAML schema, `engine:`-dispatched (DD-078/079/080) -- these keys
# have no GROMACS equivalent at all (execution platform, integrator
# friction, OpenMM's own checkpoint/state-report cadence, force-field
# XML selection) and are simply unused when engine != "openmm", the
# same precedent `execution.gmx_bin`/`execution.nt` already set for the
# reverse case. Never a second, parallel YAML file (see
# docs/ENGINEERING_ROADMAP.md's own "two parallel configuration
# systems" caution).
_OPENMM_KEYS = {
    "platform", "friction_per_ps", "checkpoint_interval_steps", "state_report_interval_steps",
    "small_molecule_forcefield", "protein_forcefield_files",
}


# ==========================================================
# Small, parameterized validators (see module docstring for why these
# are not imported from workflow_config.py)
# ==========================================================


def _reject_unknown(section: str, mapping: dict, allowed: set) -> None:
    unknown = set(mapping) - allowed
    if unknown:
        raise MDWorkflowConfigError(
            f"Unknown key(s) {sorted(unknown)} in '{section}' section.",
            expected=f"one of: {sorted(allowed)}",
            found=f"{sorted(unknown)}",
        )


# DD-167's `force_field.<block>` layout is translated into the older
# `force_field.family` shape before validation, so a key refused AFTER that
# translation was reported against the older layout's section and key set
# ("... in 'force_field' section. Expected one of: ['family']") to a user who
# never wrote `family` (DD-309; DD-300 fixed the null-vs-omission half). `family` is
# spelled `enabled` in a mode block, `resname` is `ligand_name`, and the CGenFF
# parameter files live under `input.<mode>`, not in the force-field block.
_FORCE_FIELD_TRANSLATED_TO_BLOCK_KEY = {
    "family": "enabled", "resname": "ligand_name", "str_path": None, "mol2_path": None,
}
_FORCE_FIELD_FAMILY_BLOCK = {"GAFF2": "gaff2", "OpenFF": "openff", "CGenFF": "charmm36", "CHARMM": "charmm36"}


def _reject_unknown_force_field(
    ff_section: dict, allowed: set, *, family: str, new_layout: bool,
) -> None:
    """`_reject_unknown` for `force_field`, naming the layout the user wrote."""

    if not new_layout:
        _reject_unknown("force_field", ff_section, allowed)
        return
    unknown = set(ff_section) - allowed
    if unknown:
        block = _FORCE_FIELD_FAMILY_BLOCK[family]
        valid = sorted(
            _FORCE_FIELD_TRANSLATED_TO_BLOCK_KEY.get(key, key) for key in allowed
            if _FORCE_FIELD_TRANSLATED_TO_BLOCK_KEY.get(key, key) is not None
        )
        raise MDWorkflowConfigError(
            f"Unknown key(s) {sorted(unknown)} in 'force_field.{block}' section.",
            expected=f"one of: {valid} (the keys that apply to this input mode and engine)",
            found=f"{sorted(unknown)}",
            fix_suggestion="Remove the key (or set it to null): it has no effect here.",
        )


def _validate_protocol_v2_block(v2_section: dict) -> None:
    """
    Protocol v2's own config validator -- parallel to, never merged
    into, the `advanced:` handling above. Called only when
    `protocol.version == "v2"`; a v1 config never reaches this
    function.
    """

    _reject_unknown("protocol.v2", v2_section, _PROTOCOL_V2_KEYS)

    for key in (
        "opening_force_constant_kj_mol_nm2", "solvent_relax_length_ps",
        "thermalize_length_ps", "density_relax_length_ps", "restraint_release_window_ps",
    ):
        if key in v2_section:
            value = v2_section[key]
            _require_number(f"protocol.v2.{key}", value)
            if value <= 0:
                raise MDWorkflowConfigError(
                    f"'protocol.v2.{key}' must be positive.",
                    expected="a positive number", found=f"{value!r}",
                )

    if "restraint_release_ks" in v2_section:
        ladder = v2_section["restraint_release_ks"]
        if not isinstance(ladder, list) or len(ladder) != 3:
            raise MDWorkflowConfigError(
                "'protocol.v2.restraint_release_ks' must be a 3-element list "
                "(DD-157 §5: W1/W2/W3).",
                expected="a 3-element list of numbers", found=f"{ladder!r}",
            )
        for i, value in enumerate(ladder):
            _require_number(f"protocol.v2.restraint_release_ks[{i}]", value)
            if value < 0:
                raise MDWorkflowConfigError(
                    f"'protocol.v2.restraint_release_ks[{i}]' must be non-negative.",
                    expected="a non-negative number", found=f"{value!r}",
                )
        if list(ladder) != sorted(ladder, reverse=True):
            raise MDWorkflowConfigError(
                "'protocol.v2.restraint_release_ks' must be monotonic "
                "decreasing (DD-157 §5: the release ladder only ever relaxes).",
                expected="a monotonic-decreasing 3-element list", found=f"{ladder!r}",
            )

    if "rmsd_tolerance_nm" in v2_section:
        tolerance = v2_section["rmsd_tolerance_nm"]
        if not isinstance(tolerance, list) or len(tolerance) != 2:
            raise MDWorkflowConfigError(
                "'protocol.v2.rmsd_tolerance_nm' must be a 2-element [min, max] list.",
                expected="a 2-element list of numbers", found=f"{tolerance!r}",
            )
        for i, value in enumerate(tolerance):
            _require_number(f"protocol.v2.rmsd_tolerance_nm[{i}]", value)
        if not (0 <= tolerance[0] <= tolerance[1]):
            raise MDWorkflowConfigError(
                "'protocol.v2.rmsd_tolerance_nm' must satisfy 0 <= min <= max.",
                expected="[min, max] with 0 <= min <= max", found=f"{tolerance!r}",
            )

    if "stage_sequence" in v2_section:
        sequence = v2_section["stage_sequence"]
        if sequence not in _PROTOCOL_V2_STAGE_SEQUENCES:
            raise MDWorkflowConfigError(
                f"'protocol.v2.stage_sequence' must be one of "
                f"{sorted(_PROTOCOL_V2_STAGE_SEQUENCES)}.",
                expected=f"one of: {sorted(_PROTOCOL_V2_STAGE_SEQUENCES)}",
                found=f"{sequence!r}",
            )


def _require_mapping(section: str, value: Any) -> dict:
    if not isinstance(value, dict):
        raise MDWorkflowConfigError(
            f"'{section}' must be a mapping.",
            expected="a YAML mapping (key: value pairs)",
            found=f"{type(value).__name__}",
        )
    return value


def _require_optional_mapping(document: dict, key: str) -> dict:
    if key not in document:
        return {}
    return _require_mapping(key, document[key])


def _require_string(path: str, value: Any) -> str:
    if not isinstance(value, str) or not value.strip():
        raise MDWorkflowConfigError(
            f"'{path}' must be a non-empty string.",
            expected="a non-empty string",
            found=f"{value!r} ({type(value).__name__})",
        )
    return value


def _require_optional_string(path: str, value: Any) -> Optional[str]:
    if value is None:
        return None
    return _require_string(path, value)


def _require_bool(path: str, value: Any, *, default: bool) -> bool:
    if value is None:
        return default
    if not isinstance(value, bool):
        raise MDWorkflowConfigError(
            f"'{path}' must be a boolean (true/false).",
            expected="true or false",
            found=f"{value!r} ({type(value).__name__})",
        )
    return value


def _require_number(path: str, value: Any) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise MDWorkflowConfigError(
            f"'{path}' must be a number.",
            expected="a YAML number",
            found=f"{value!r} ({type(value).__name__})",
        )
    if math.isnan(value) or math.isinf(value):
        raise MDWorkflowConfigError(f"'{path}' must be finite.", expected="a finite number", found=f"{value!r}")
    return float(value)


def _require_int(path: str, value: Any) -> int:
    if isinstance(value, bool) or not isinstance(value, int):
        raise MDWorkflowConfigError(
            f"'{path}' must be an integer.",
            expected="a YAML integer",
            found=f"{value!r} ({type(value).__name__})",
        )
    return value


def _require_path(path: str, value: Any, *, base_dir: Path) -> Path:
    """Every path in an MD config is resolved relative to the config file's own directory, never the CLI's cwd."""

    raw = _require_string(path, value)
    resolved = (base_dir / raw).resolve() if not Path(raw).is_absolute() else Path(raw)
    if not resolved.exists():
        raise MDWorkflowConfigError(
            f"'{path}' does not point to a real file.",
            expected=str(resolved),
            found="no such file",
            fix_suggestion=f"Check the '{path}' entry in your MD workflow YAML.",
        )
    return resolved


# ==========================================================
# Config Model
# ==========================================================


@dataclass(frozen=True, slots=True)
class MDWorkflowConfig:
    """Flat, single-compound MD run config -- everything `md_run_orchestrator.run_md_workflow` needs."""

    # DD-078/Phase D.3: "gromacs" (default) or "openmm" -- selects which
    # `PreparationBackend`/`SimulationBackend` conformer
    # `md_run_orchestrator.py` dispatches to (`backend_protocols.py`).
    engine: str
    mode: str
    # DD-075: `None` in the "complex-only" input mode -- the real signal
    # `md_run_orchestrator.py` uses to derive a protein-only receptor
    # from `docked_complex_path` (`md_receptor_extraction.py`) instead
    # of using a separately-supplied file. Always a real `Path` in apo
    # mode and in the legacy separate-receptor complex-mode form.
    receptor_path: Optional[Path]
    identifier: str
    docked_complex_path: Optional[Path]
    reference_ligand_path: Optional[Path]
    chemistry_basis: Optional[str]
    ligand_source: Optional[str]
    force_field_family: str
    acpype_bin: Optional[str]
    cgenff_str_path: Optional[Path]
    cgenff_mol2_path: Optional[Path]
    cgenff_resname: Optional[str]
    cgenff_ff_dir: Optional[Path]
    cgenff_charmm2gmx_script: Optional[str]
    cgenff_err_path: Optional[Path]
    openff_offxml: Optional[str]
    protocol: dict[str, Any]
    solvation: dict[str, Any]
    analysis_capabilities: frozenset[str]
    workspace: Path
    resume: bool
    gmx_bin: Optional[str]
    nt: Optional[int]
    # DD-139: how many independent simulations to run from this one
    # prepared system. `1` is the default and reproduces every prior
    # run exactly, including the output layout.
    replicas: int = 1
    # `openmm:` section (optional) -- `None`/empty means "use
    # `OpenMMPreparationBackend`/`OpenMMSimulationBackend`'s own
    # built-in defaults", exactly like `gmx_bin`/`nt` above do for
    # GROMACS. Ignored entirely when `engine != "openmm"`.
    openmm_platform: Optional[str] = None
    openmm_friction_per_ps: Optional[float] = None
    openmm_checkpoint_interval_steps: Optional[int] = None
    openmm_state_report_interval_steps: Optional[int] = None
    openmm_small_molecule_forcefield_overrides: dict[str, str] = field(default_factory=dict)
    openmm_protein_forcefield_files: Optional[tuple[str, ...]] = None
    # DD-090: resolved only when force_field.family == "CHARMM" -- the
    # one real object `OpenMMPreparationBackend`'s CHARMM code path
    # consumes; `None` for every other family. Already validated (every
    # path exists, the layout matches) by the time config loading
    # returns -- fails fast, before any real preparation/simulation work.
    charmm_gui_project: Optional[CharmmGuiProject] = None
    # Set only by `md_run_orchestrator.normalize_charmm_gui_for_gromacs`
    # (never by config loading itself) when a CHARMM-GUI project is
    # being run through the GROMACS engine -- `_load_docked_mol`'s own
    # ligand-record selector reads this instead of ever learning a
    # CHARMM-GUI directory was involved. `None` (the default) preserves
    # every other path's existing HETATM-based behavior unchanged.
    charmm_gui_ligand_resname: Optional[str] = None
    # DD-110: user-settable via 'ligand.resname' in the YAML itself,
    # for the general (non-CHARMM-GUI) complex-mode path -- unlike
    # `charmm_gui_ligand_resname` above (set only by
    # `normalize_charmm_gui_for_gromacs`, never by config loading), a
    # plain complex+reference workflow had NO override at all when
    # DD-105's auto-detection either finds nothing or (a real,
    # practically-encountered case, VAL-004/1RA2's folic acid) excludes
    # the deliberate target because it also happens to be a PLIP
    # `biolip_list` artifact elsewhere.
    ligand_resname_override: Optional[str] = None
    # DD-201: "refuse" (default) or "acknowledge". Governs only what
    # happens when a metal site whose first shell CONTAINS A LIGAND ATOM
    # is detected and the metal model in force cannot represent it. A
    # system with no metal, or with a metal that does not coordinate the
    # ligand, never consults this key and is unaffected.
    metal_site_policy: str = "refuse"
    # DD-475: "strip" (default) or "refuse". Governs only a non-water heteroatom
    # residue (cofactor, buffer, additive, sugar; not the ligand, not a kept
    # metal, not a monatomic ion) that the receptor derivation would strip from
    # a complex-only input (DD-210). "strip" is the pre-DD-475 behaviour;
    # "refuse" raises `UnsupportedHeteroatomError` before the receptor is derived.
    heteroatom_policy: str = "strip"
    # DD-498: "refuse" (default) or "acknowledge". Governs heavy-atom ligand-protein
    # steric overlaps below 0.75 * sum(r_vdW).
    steric_clash_policy: str = "refuse"
    #
    # DD-204: path to an EXTERNAL YAML declaring the experimentally
    # supported interaction set. Defaulted to None and placed last so
    # that adding it cannot break any existing construction site -- the
    # same additive discipline DD-204 applied to
    # TrajectoryInteractionResult.
    #
    analysis_expected_interactions: Optional[Path] = None
    # DD-224: the water site is a scientific declaration, never
    # defaulted -- see the load-time refusal below.
    analysis_water_site_reference: Optional[str] = None
    analysis_water_site_atoms: Optional[str] = None
    analysis_water_site_cutoff_nm: Optional[float] = None


def _is_the_default(value: Any, default: Any) -> bool:
    """
    A string default is compared as GROMACS and `ScientificValidator` read the algorithm names: without
    regard to case or surrounding space (`V-rescale`, the spelling of the GROMACS manual, is the default
    too). Anything else is compared as it is.
    """

    if isinstance(default, str):
        return isinstance(value, str) and value.strip().lower() == default
    return value == default


def openmm_nonbonded_cutoff(config: "MDWorkflowConfig") -> tuple[float, str]:
    """
    DD-330: the non-bonded cutoff of an OpenMM run, and where it came from.

    `protocol.advanced.cutoff_nm` when declared (DD-301); otherwise the force field's own value from
    `ForceFieldPolicy.cutoff_nm` (DD-136), which is what `engine: gromacs` has always used. OpenMM
    built every system at 1.0 nm before this, and recorded nothing about it. Lives here, beside the
    config, because the orchestrator (which builds the backend and the record) and the resume
    fingerprint both need the same answer.
    """

    declared = (config.protocol.get("advanced") or {}).get("cutoff_nm")
    if declared is not None:
        return float(declared), "protocol.advanced.cutoff_nm"
    policy = get_receptor_policy(config.force_field_family, require_ff_dir=False)
    return float(policy.cutoff_nm), "force-field policy (DD-136)"


def _refuse_unused_openmm_protocol_keys(protocol: dict) -> None:
    """DD-322: `engine: openmm` reads none of these; a non-default value would run as if it were the default."""

    offenders: list[tuple[str, Any, Any, str]] = []
    for key, (default, instead) in _OPENMM_UNUSED_FLAT_KEYS.items():
        # `None` is left to the generic type check below, which says what is wrong with it.
        if key in protocol and protocol[key] is not None and not _is_the_default(protocol[key], default):
            offenders.append((f"protocol.{key}", protocol[key], default, instead))
    for key, (default, instead) in _OPENMM_UNUSED_ADVANCED_KEYS.items():
        advanced = protocol.get("advanced") or {}
        if key in advanced and (default is None or not _is_the_default(advanced[key], default)):
            offenders.append((f"protocol.advanced.{key}", advanced[key], default, instead))
    if not offenders:
        return
    raise MDWorkflowConfigError(
        "engine: openmm does not read " + ", ".join(f"'{path}'" for path, *_ in offenders)
        + "; the run would ignore the value and the record would not show it.",
        expected="the package default, or the key omitted, for each of: "
                 + "; ".join(
                     f"{path} ({'no default: omit it' if default is None else f'default {default!r}'}; {instead})"
                     for path, _, default, instead in offenders
                 ),
        found="; ".join(f"{path} = {value!r}" for path, value, _, _ in offenders),
        fix_suggestion=(
            "Remove the key (or set it to its default), or run with engine: gromacs, which honours it. "
            "OpenMM's own settings are under the `openmm:` section (friction_per_ps, state_report_interval_steps)."
        ),
    )


def _exactly_one_enabled(section: str, block: dict, known: dict) -> str:
    """
    Returns the single enabled mode name in a DD-167 `enabled:` block, or
    raises. `enabled:` is required to be a real bool -- a string "true"
    silently selecting a mode is exactly the class of error this
    vocabulary exists to remove.
    """

    _reject_unknown(section, block, set(known))
    # A block offering exactly ONE mode is not a choice, so `enabled:`
    # there would be a fake switch (docs/YAML_DESIGN_PRINCIPLES.md
    # principle 2) -- `md_apo.yaml`'s input is the real case: apo mode
    # takes one receptor file and nothing else. Presence alone enables
    # it. An explicit `enabled: false` on a sole mode is still honored,
    # and still refused below, so turning it off says so out loud rather
    # than silently resolving to nothing.
    sole_mode = len(block) == 1
    enabled = []
    for name in sorted(block):
        mode = _require_mapping(f"{section}.{name}", block[name])
        _reject_unknown(f"{section}.{name}", mode, known[name])
        flag = mode.get("enabled", sole_mode)
        if not isinstance(flag, bool):
            raise MDWorkflowConfigError(
                f"'{section}.{name}.enabled' must be true or false.",
                expected="a YAML boolean (true/false)",
                found=f"{type(flag).__name__}: {flag!r}",
            )
        if flag:
            enabled.append(name)

    if len(enabled) == 1:
        return enabled[0]
    if not enabled:
        raise MDWorkflowConfigError(
            f"No '{section}' mode is enabled -- exactly one is required.",
            expected=f"exactly one of {sorted(known)} with 'enabled: true'",
            found="every mode is 'enabled: false' or absent",
            fix_suggestion=f"Set 'enabled: true' on the one {section} mode you want.",
        )
    raise MDWorkflowConfigError(
        f"More than one '{section}' mode is enabled -- exactly one is allowed.",
        expected=f"exactly one of {sorted(known)} with 'enabled: true'",
        found=f"enabled: {enabled}",
        fix_suggestion="Set 'enabled: false' on all but the one you want.",
    )


def _copy_present(source: dict, target: dict, mapping: dict) -> None:
    """Copies only keys actually present, preserving an explicit `null`."""

    for new_name, old_name in mapping.items():
        if new_name in source:
            target[old_name] = source[new_name]


def _derive_identifier(mode: str, chosen: dict) -> str:
    """
    DD-167: `input.<mode>.identifier` is optional. An explicit value is
    always authoritative; otherwise it is derived from the input the user
    already pointed at, rather than asking them to restate an identity
    their own file carries.

    Ligand-bearing modes fall back to `LIG` (the Quick MD CLI's existing
    default). Ligand-free modes take the stem of their input, so
    `carbonic_anhydrase.pdb` names the run `carbonic_anhydrase`.
    """

    explicit = chosen.get("identifier")
    if explicit is not None:
        return _require_string(f"input.{mode}.identifier", explicit)

    if mode == "apo":
        source = chosen.get("file") or chosen.get("receptor")
        derived = Path(_require_string(f"input.{mode}.file", source)).stem
    elif mode == "charmm_gui":
        derived = Path(str(chosen["directory"]).rstrip("/\\")).name
    else:
        derived = _DEFAULT_LIGAND_IDENTIFIER

    if not derived:
        raise MDWorkflowConfigError(
            f"'input.{mode}.identifier' could not be derived from the input path.",
            expected="a non-empty run identifier",
            found=f"nothing usable in {chosen.get('file') or chosen.get('directory')!r}",
            fix_suggestion=f"Set 'input.{mode}.identifier' explicitly.",
        )
    return derived


def _normalize_dd167_vocabulary(document: dict) -> dict:
    """
    DD-167: rewrites the `input:`/`force_field:` `enabled:` spelling into
    the pre-DD-167 document shape, so exactly one validation path exists.

    A pure no-op for any document not using the new spelling -- every
    config written before DD-167 reaches the parser byte-identical to how
    it always did, which is what makes the compatibility permanent rather
    than a deprecation window.
    """

    ff_section = document.get("force_field")
    ff_blocks_present = (
        isinstance(ff_section, dict) and any(name in ff_section for name in _FORCE_FIELD_BLOCK_KEYS)
    )
    if "input" not in document and not ff_blocks_present:
        return document

    document = dict(document)

    # ---- Conflict: the same decision expressed in both spellings ------
    if "input" in document:
        clashing = [key for key in _DD167_SUPERSEDED_TOP_LEVEL if key in document]
        if clashing:
            raise MDWorkflowConfigError(
                f"'input:' and the older top-level {clashing} both describe this run's input -- "
                "define it in exactly one place.",
                expected="either 'input:' alone, or the older top-level keys alone",
                found=f"'input:' together with {clashing}",
                fix_suggestion=f"Remove {clashing}, or remove 'input:' and keep the older spelling.",
            )
    if ff_blocks_present and "family" in ff_section:
        raise MDWorkflowConfigError(
            "'force_field.family' and the newer 'force_field' mode blocks both select a force "
            "field -- define it in exactly one place.",
            expected="either 'force_field.family:' alone, or the mode blocks alone",
            found=f"'family' together with {sorted(set(ff_section) & set(_FORCE_FIELD_BLOCK_KEYS))}",
            fix_suggestion="Remove 'family:', or remove the mode blocks.",
        )

    # ---- input: -------------------------------------------------------
    mode = None
    parameter_files: dict = {}
    if "input" in document:
        input_block = _require_mapping("input", document.pop("input"))
        mode = _exactly_one_enabled("input", input_block, _INPUT_MODE_KEYS)
        chosen = input_block[mode]

        # DD-249: DD-227's `ligand_chemistry` spelling of the chemistry
        # authority, accepted here wherever `reference` is, so the word
        # a user learned from the docking YAML means the same thing in
        # the MD YAML. Both at once is refused: whichever one lost would
        # be a silently ignored statement about the run's chemistry.
        if "ligand_chemistry" in chosen:
            if "reference" in chosen:
                raise MDWorkflowConfigError(
                    f"'input.{mode}.ligand_chemistry' and 'input.{mode}.reference' both name "
                    "the chemistry authority -- define it once.",
                    expected="either 'ligand_chemistry' or 'reference', not both",
                    found=f"ligand_chemistry={chosen['ligand_chemistry']!r}, "
                          f"reference={chosen['reference']!r}",
                    fix_suggestion="Remove one of the two keys.",
                )
            chosen = {k: v for k, v in chosen.items() if k != "ligand_chemistry"}
            chosen["reference"] = input_block[mode]["ligand_chemistry"]

        for key in _INPUT_MODE_REQUIRED[mode]:
            if chosen.get(key) is None:
                raise MDWorkflowConfigError(
                    f"'input.{mode}.{key}' is required when 'input.{mode}' is enabled.",
                    expected=f"a value for 'input.{mode}.{key}'",
                    found="missing",
                )

        if mode == "apo" and chosen.get("file") is None and chosen.get("receptor") is None:
            raise MDWorkflowConfigError(
                "'input.apo.file' is required when 'input.apo' is enabled.",
                expected="a value for 'input.apo.file'",
                found="missing",
            )

        identifier = _derive_identifier(mode, chosen)
        ligand: dict = {"identifier": identifier}

        if mode in ("complex", "complex_cgenff"):
            document["complex"] = chosen["file"]
            _copy_present(chosen, ligand, {
                "reference": "reference", "resname": "resname",
                "chemistry_basis": "chemistry_basis", "ligand_source": "ligand_source",
            })
            document["ligand"] = ligand
        elif mode in ("receptor_and_pose", "receptor_and_pose_cgenff"):
            document["receptor"] = chosen["receptor"]
            _copy_present(chosen, ligand, {
                "reference": "reference", "resname": "resname", "pose": "docked_complex",
                "chemistry_basis": "chemistry_basis", "ligand_source": "ligand_source",
            })
            document["ligand"] = ligand
        elif mode == "apo":
            document["receptor"] = chosen.get("file") or chosen.get("receptor")
            document["system"] = {"mode": "apo", "identifier": identifier}
        elif mode == "charmm_gui":
            document["system"] = {"identifier": identifier}
            charmm_gui: dict = {"directory": chosen["directory"]}
            _copy_present(chosen, charmm_gui, {"ligand_resname": "ligand_resname"})
            document["charmm_gui"] = charmm_gui
        else:  # charmm_gui_split (DD-174)
            document["system"] = {"identifier": identifier}
            charmm_gui = {
                "receptor_directory": chosen["receptor_directory"],
                "ligand_directory": chosen["ligand_directory"],
                "pose": chosen["pose"],
            }
            # `reference`/`mol2` are optional overrides -- `None` (the
            # default) auto-detects from `ligand_directory`, same as
            # `ligand_resname` already does.
            _copy_present(chosen, charmm_gui, {
                "reference": "reference", "ligand_mol2": "mol2", "ligand_resname": "ligand_resname",
            })
            document["charmm_gui"] = charmm_gui

        # `.str`/`.mol2` are supplied under the input mode but consumed as
        # force-field parameters, so they are routed here rather than
        # asking the user to write them beside a force-field selector.
        parameter_files.update({k: chosen[k] for k in ("str", "mol2") if k in chosen})

    # ---- force_field: -------------------------------------------------
    if ff_blocks_present:
        block = _require_mapping("force_field", ff_section)
        family_block = _exactly_one_enabled("force_field", block, _FORCE_FIELD_BLOCK_KEYS)
        chosen = block[family_block]
        translated: dict = {}

        if family_block in _FORCE_FIELD_BLOCK_FAMILY:
            if parameter_files:
                raise MDWorkflowConfigError(
                    f"{sorted(parameter_files)} are CGenFF parameter files and are only used "
                    "with 'force_field.charmm36', which is not the enabled force field.",
                    expected="'force_field.charmm36.enabled: true'",
                    found=f"{sorted(parameter_files)} with force_field.{family_block}",
                    fix_suggestion="Enable force_field.charmm36, or remove these keys.",
                )
            translated["family"] = _FORCE_FIELD_BLOCK_FAMILY[family_block]
            # DD-314: non-null, not presence (DD-167 section 8). `md_standard.yaml`
            # ships `acpype_bin: null`, and in apo mode the loader refuses the
            # mere PRESENCE of a ligand-parameterization key, so a preserved
            # null made a template-style block fail where omission loads. In
            # complex mode a null and an absent key already resolve alike
            # (`_require_optional_string`), so nothing else changes.
            for key in ("acpype_bin", "offxml"):
                if chosen.get(key) is not None:
                    translated[key] = chosen[key]
        else:
            # `charmm36:` is one force field with three provenance routes;
            # which one is in play follows from the enabled input mode, so
            # the user never states it twice. `mode is None` means the older
            # input spelling is in use -- infer the route from the keys it
            # would have set.
            via_charmm_gui = (
                mode in ("charmm_gui", "charmm_gui_split") if mode is not None else "charmm_gui" in document
            )
            # DD-250 (F-18): apo has no ligand, so charmm36 there selects
            # only the RECEPTOR's force field -- the pre-DD-167
            # `system.mode: apo` + `family: CGenFF` + `ff_dir` shape, which
            # has always loaded (`_FORCE_FIELD_APO_CGENFF_KEYS`). DD-168
            # decided apo keeps ONE input mode; there is no `apo_cgenff`.
            if mode is not None:
                receptor_only = mode == "apo"
            else:
                legacy_system = document.get("system")
                receptor_only = isinstance(legacy_system, dict) and legacy_system.get("mode") == "apo"

            if mode is not None and not via_charmm_gui and not receptor_only \
                    and mode not in _CGENFF_INPUT_MODES:
                twin = _CGENFF_TWIN_MODE[mode]
                raise MDWorkflowConfigError(
                    f"'force_field.charmm36' needs CGenFF parameter files, which "
                    f"'input.{mode}' does not carry.",
                    expected=(
                        f"one of {sorted(_CGENFF_INPUT_MODES | {'charmm_gui', 'charmm_gui_split'})}, "
                        "or 'apo' (no ligand)"
                    ),
                    found=f"input.{mode}",
                    fix_suggestion=f"Enable 'input.{twin}' instead, which takes .str/.mol2.",
                )

            if "ligand_name" in chosen and "resname" in chosen:
                raise MDWorkflowConfigError(
                    "'force_field.charmm36' carries both 'ligand_name' and its older spelling "
                    "'resname' -- define it in exactly one place.",
                    expected="either 'ligand_name' or 'resname'",
                    found="both",
                    fix_suggestion="Remove 'resname'; 'ligand_name' is the current name.",
                )

            if receptor_only:
                # Non-null, not presence: templates show optional keys as a
                # visible `null`, which must equal omission (DD-167 section 8).
                offenders = sorted(k for k in _CHARMM36_LIGAND_KEYS if chosen.get(k) is not None)
                if offenders:
                    raise MDWorkflowConfigError(
                        f"{offenders} parameterize a ligand, and an apo run has none -- in apo "
                        "mode 'force_field.charmm36' selects only the receptor's CHARMM36 force field.",
                        expected="'force_field.charmm36' with 'ff_dir' only",
                        found=f"{offenders}",
                        fix_suggestion="Remove them (or set them to null), or use md_charmm.yaml "
                                       "for a protein-ligand run.",
                    )
                translated["family"] = "CGenFF"
                _copy_present(chosen, translated, {"ff_dir": "ff_dir"})
            elif via_charmm_gui:
                # Non-null, not presence (DD-167 section 8): md_charmm.yaml
                # shows these keys, and switching its input to a CHARMM-GUI
                # mode must work once they are set to null (DD-251, N3).
                # `err_path` is CGenFF's report for a user-supplied ParamChem
                # .str; here the .str is synthesized from the job's own
                # lig.rtf/lig.prm, so a supplied report would describe a
                # different stream (DD-251, F-24).
                offenders = sorted(
                    {k for k in ("ligand_name", "resname", "err_path") if chosen.get(k) is not None}
                    | set(parameter_files)
                )
                if offenders:
                    raise MDWorkflowConfigError(
                        f"{offenders} must not be supplied when the CHARMM-GUI input mode is "
                        "enabled -- the job directory already supplies the ligand parameters "
                        "and its own residue name ('input.charmm_gui.ligand_resname').",
                        expected="'force_field.charmm36' with 'ff_dir' (and, on engine: gromacs, "
                                 "optionally 'cgenff_charmm2gmx_script') only",
                        found=f"{offenders}",
                        fix_suggestion="Delete them or set them to null (md_charmm.yaml's "
                                       "'ligand_name' is for the complex_cgenff / "
                                       "receptor_and_pose_cgenff inputs), or enable one of those "
                                       "inputs instead.",
                    )
                translated["family"] = "CHARMM"
                # A visible `ff_dir: null` must equal omission (DD-167 section 8),
                # like every other key above. `_copy_present` keeps an explicit
                # null, and on engine: openmm the loader then rejects the mere
                # PRESENCE of `ff_dir` (it has no use there), with an error that
                # lists only `family` (DD-300, campaign finding F-1). On
                # engine: gromacs an absent key still reaches the "ff_dir is
                # required" refusal.
                if chosen.get("ff_dir") is not None:
                    translated["ff_dir"] = chosen["ff_dir"]
                # DD-251 (F-24): on engine: gromacs this route is normalized
                # INTO the CGenFF route (`normalize_charmm_gui_for_gromacs`),
                # which runs the converter. Passed through here; the loader
                # decides per engine (engine may still come from a CLI override).
                if chosen.get("cgenff_charmm2gmx_script") is not None:
                    translated["cgenff_charmm2gmx_script"] = chosen["cgenff_charmm2gmx_script"]
            else:
                translated["family"] = "CGenFF"
                _copy_present(chosen, translated, {"ff_dir": "ff_dir"})
                _copy_present(chosen, translated, {
                    "cgenff_charmm2gmx_script": "cgenff_charmm2gmx_script", "err_path": "err_path",
                })
                for new_name in ("ligand_name", "resname"):
                    if new_name in chosen:
                        translated["resname"] = chosen[new_name]
                if "str" in parameter_files:
                    translated["str_path"] = parameter_files["str"]
                if "mol2" in parameter_files:
                    translated["mol2_path"] = parameter_files["mol2"]
        document["force_field"] = translated

    elif parameter_files:
        raise MDWorkflowConfigError(
            f"{sorted(parameter_files)} are CGenFF parameter files and are only used with "
            "'force_field.charmm36', which is not enabled.",
            expected="'force_field.charmm36.enabled: true'",
            found=f"{sorted(parameter_files)} with a different force field",
            fix_suggestion="Enable force_field.charmm36, or remove these keys.",
        )

    return document


def load_md_workflow_config(
    path: Path, *, cli_overrides: Optional[dict[str, Any]] = None,
) -> MDWorkflowConfig:
    """
    Loads and validates one MD workflow YAML config. `cli_overrides`
    (a dict of already-parsed CLI flag values, `None` entries meaning
    "not passed on the CLI") follows the exact CLI > YAML > defaults
    precedence `workflow_config.py`'s own `load_workflow_config`
    already established, e.g. `cli_overrides.get("resume") or
    document.get("execution", {}).get("resume")`.
    """

    try:
        import yaml
    except ImportError as exc:
        raise MDWorkflowConfigError(
            "PyYAML is not installed in the active Python environment.",
            fix_suggestion="Install PyYAML (it is a core Dock2MD dependency; reinstall with `pip install -e .`).",
        ) from exc

    path = Path(path)
    if not path.exists():
        raise MDWorkflowConfigError(
            "MD workflow config file not found.",
            expected=str(path),
            found="no such file",
        )
    if path.is_dir():
        raise MDWorkflowConfigError(
            "MD workflow config path is a directory, not a YAML file.",
            expected="a YAML file path",
            found=f"directory '{path}'",
        )

    cli_overrides = cli_overrides or {}
    base_dir = path.parent

    try:
        with path.open("r", encoding="utf-8") as handle:
            document = yaml.safe_load(handle)
    except (OSError, UnicodeDecodeError) as exc:
        raise MDWorkflowConfigError(
            f"Could not read MD workflow config '{path}': {exc}",
            expected="a readable UTF-8 YAML file",
            found=str(exc),
        ) from exc
    except yaml.YAMLError as exc:
        raise MDWorkflowConfigError(
            f"Could not read YAML in MD workflow config '{path}': {exc}",
            expected="valid YAML syntax",
            found=str(exc),
        ) from exc

    document = _require_mapping("md", document or {})
    _reject_unknown("md", document, _TOP_LEVEL_KEYS)
    # DD-167: a no-op unless the new `input:`/`force_field:` mode-block
    # spelling is used; every pre-DD-167 document passes through
    # untouched. Runs before anything below reads a key, so exactly one
    # validation path exists rather than two that can drift.
    raw_force_field = document.get("force_field")
    new_force_field_layout = isinstance(raw_force_field, dict) and any(
        name in raw_force_field for name in _FORCE_FIELD_BLOCK_KEYS
    )
    document = _normalize_dd167_vocabulary(document)

    engine_raw = cli_overrides.get("engine") or document.get("engine", _DEFAULT_ENGINE)
    engine = _require_string("engine", engine_raw)
    if engine not in _VALID_ENGINES:
        raise MDWorkflowConfigError(
            "'engine' is not a known simulation engine.",
            expected=f"one of: {sorted(_VALID_ENGINES)}",
            found=repr(engine),
        )

    system_section = _require_optional_mapping(document, "system")
    _reject_unknown("system", system_section, _SYSTEM_KEYS)
    mode = _require_string("system.mode", system_section.get("mode", "complex"))
    if mode not in ("complex", "apo"):
        raise MDWorkflowConfigError(
            "'system.mode' is not a known system mode.",
            expected="'complex' or 'apo'",
            found=repr(mode),
        )

    # DD-090: a cheap, unvalidated peek at force_field.family -- purely
    # to pick the right branch below. The real, validated read happens
    # later at its own established location; reading it twice is a
    # smaller, more local change than moving the entire receptor/
    # complex/ligand block after force_field's own parsing would be.
    ff_section_peek = document.get("force_field")
    is_charmm = isinstance(ff_section_peek, dict) and ff_section_peek.get("family") == "CHARMM"

    if is_charmm:
        # DD-090: charmm_gui.directory supplies the receptor+ligand
        # structure directly (CHARMM-GUI's own patched PDB/SDF -- proven
        # necessary, not optional: a plain receptor.pdb fails against
        # CHARMM36's own terminal-patch template requirements). The
        # normal receptor/complex/ligand input keys are therefore
        # meaningless here, not merely unused -- rejected the same way
        # apo mode already rejects 'complex'/'ligand'.
        if mode == "apo":
            raise MDWorkflowConfigError(
                "'force_field.family: CHARMM' is not yet supported in apo mode (DD-090).",
                expected="system.mode: complex (the default -- may be omitted)",
                found="system.mode: apo",
            )
        forbidden_keys_present = [key for key in ("receptor", "complex", "ligand") if key in document]
        if forbidden_keys_present:
            raise MDWorkflowConfigError(
                "'receptor', 'complex', and 'ligand' cannot be used when force_field.family is "
                "'CHARMM' -- charmm_gui.directory is the canonical structural input for this "
                "workflow (DD-090): it already supplies the receptor and ligand structure "
                "(CHARMM-GUI's own N-/C-terminal-patched PDB and the ligand's chemically-complete "
                "SDF), and allowing both would leave which one is authoritative ambiguous.",
                expected="none of 'receptor'/'complex'/'ligand'",
                found=f"{sorted(forbidden_keys_present)} present",
                fix_suggestion=f"Remove {sorted(forbidden_keys_present)} -- charmm_gui.directory already supplies this.",
            )
        identifier = _require_string("system.identifier", system_section.get("identifier"))
        receptor_path = docked_complex_path = reference_ligand_path = None
        chemistry_basis = ligand_source = ligand_resname_override = None
    elif mode == "apo":
        # DD-075: apo mode has no ligand/complex at all -- 'complex' is
        # as meaningless here as 'ligand' already is, rejected the same way.
        if "complex" in document:
            raise MDWorkflowConfigError(
                "'complex' is not allowed when system.mode is 'apo' -- an "
                "apo (protein-only) run has no ligand/complex to describe.",
                expected="no 'complex' key",
                found="'complex' was present",
                fix_suggestion="Remove 'complex', or set system.mode to 'complex'.",
            )
        if "ligand" in document:
            raise MDWorkflowConfigError(
                "'ligand' section is not allowed when system.mode is 'apo' "
                "-- an apo (protein-only) run has no ligand to describe.",
                expected="no 'ligand' section",
                found="a 'ligand' section was present",
                fix_suggestion="Remove the 'ligand' section, or set system.mode to 'complex'.",
            )
        receptor_path = _require_path("receptor", document.get("receptor"), base_dir=base_dir)
        identifier = _require_string("system.identifier", system_section.get("identifier"))
        docked_complex_path = reference_ligand_path = None
        chemistry_basis = ligand_source = ligand_resname_override = None
    else:
        if "identifier" in system_section:
            raise MDWorkflowConfigError(
                "'system.identifier' is only used in apo mode -- in "
                "'complex' mode, 'ligand.identifier' is the run identifier.",
                expected="no 'system.identifier' in complex mode",
                found="'system.identifier' was present",
                fix_suggestion="Move the identifier to 'ligand.identifier', or remove it from 'system'.",
            )

        # DD-075: 'receptor' (paired with 'ligand.docked_complex', the
        # form every pre-DD-075 config uses, unchanged) and 'complex'
        # (the new complex-only mode) are mutually exclusive real input
        # SHAPES, not additive options -- an explicit, deterministic
        # precedence rule (project-owner requirement) rather than a
        # silent "one wins" default.
        has_receptor = "receptor" in document
        has_complex = "complex" in document
        if has_receptor and has_complex:
            raise MDWorkflowConfigError(
                "'receptor' and 'complex' were both supplied -- these are "
                "two mutually-exclusive input modes (DD-075), not additive.",
                expected="exactly one of 'receptor' (paired with "
                         "'ligand.docked_complex') or 'complex' (a single "
                         "receptor+ligand file, with 'ligand.docked_complex' omitted)",
                found="both 'receptor' and 'complex' were present",
                fix_suggestion=(
                    "Remove 'receptor' to use the complex-only input mode, "
                    "or remove 'complex' to use the separate "
                    "receptor+docked_complex form."
                ),
            )
        if not has_receptor and not has_complex:
            raise MDWorkflowConfigError(
                "Neither 'receptor' nor 'complex' was supplied -- exactly "
                "one input mode is required in 'complex' system mode.",
                expected="'receptor' (paired with 'ligand.docked_complex') "
                         "or 'complex' (a single receptor+ligand file)",
                found="neither key was present",
                fix_suggestion="Add either a 'receptor' entry or a 'complex' entry.",
            )

        ligand_section = _require_mapping("ligand", document.get("ligand", {}))
        _reject_unknown("ligand", ligand_section, _LIGAND_KEYS)
        identifier = _require_string("ligand.identifier", ligand_section.get("identifier"))
        # An independent chemistry reference is required for EVERY family.
        # DD-168 briefly made it optional for CGenFF, treating the `.mol2`
        # as authoritative; that was withdrawn -- see DD-168's own
        # "withdrawn" section for the real counterexample.
        #
        # DD-171: the user DESIGNATES this file as the chemistry source.
        # Its format is checked here, at load time, so an unsupported one
        # costs a second rather than surfacing during parameterization.
        # A parameterization input (`mol2:`/`str:`) is never promoted to
        # this role -- the designation is the whole point.
        reference_ligand_path = _require_path(
            "ligand.reference", ligand_section.get("reference"), base_dir=base_dir,
        )
        if reference_ligand_path.suffix.lower() not in _SUPPORTED_REFERENCE_SUFFIXES:
            raise MDWorkflowConfigError(
                f"'ligand.reference' is not a supported chemistry-reference format.",
                expected=f"one of: {', '.join(sorted(_SUPPORTED_REFERENCE_SUFFIXES))}",
                found=f"{reference_ligand_path.name} ({reference_ligand_path.suffix or 'no suffix'})",
                fix_suggestion=(
                    "Point 'reference' at a chemically complete ligand file in a supported "
                    "format. It designates the chemistry Dock2MD will preserve -- see DD-171."
                    + (
                        " A PDB file carries no bond orders or formal charges, so it "
                        "cannot designate ligand chemistry; supply an SDF or MOL2 with "
                        "bond orders (for a PDB ligand, the wwPDB ideal SDF for its "
                        "residue name)."
                        if reference_ligand_path.suffix.lower() in (".pdb", ".ent")
                        else ""
                    )
                ),
            )
        chemistry_basis = _require_string(
            "ligand.chemistry_basis", ligand_section.get("chemistry_basis", "reference_chemistry"),
        )
        ligand_source = _require_optional_string(
            "ligand.ligand_source", ligand_section.get("ligand_source", "docked"),
        )
        ligand_resname_override = _require_optional_string(
            "ligand.resname", ligand_section.get("resname"),
        )
        # DD-295: a colon-delimited selector is checked now, not when the
        # ligand is first looked for in the complex.
        if ligand_resname_override is not None and ":" in ligand_resname_override:
            try:
                parse_qualified_ligand_selector(ligand_resname_override)
            except LigandSelectorSyntaxError as exc:
                raise MDWorkflowConfigError(
                    f"'ligand.resname': {exc}",
                    expected="'CHAIN:RESNAME:RESNUM', 'RESNAME:RESNUM' or a bare residue name",
                    found=repr(ligand_resname_override),
                ) from None

        if has_complex:
            # DD-075's preferred, complex-only mode: one real file
            # serves both roles. `receptor_path` stays `None` -- the
            # real signal `md_run_orchestrator.py` uses to derive a
            # protein-only receptor from this same file
            # (`md_receptor_extraction.py`) instead of using a
            # separately-supplied one. `docked_complex_path` is set to
            # the SAME resolved path, so `_load_docked_mol`'s existing
            # HETATM-line filter needs no change at all -- it already
            # does exactly this half of the split (DD-075 proposal §3).
            if "docked_complex" in ligand_section:
                raise MDWorkflowConfigError(
                    "'ligand.docked_complex' was supplied alongside "
                    "top-level 'complex' -- redundant and ambiguous about "
                    "which file is authoritative (DD-075).",
                    expected="'ligand.docked_complex' omitted when "
                             "top-level 'complex' is used",
                    found="both were present",
                    fix_suggestion=(
                        "Remove 'ligand.docked_complex' -- the top-level "
                        "'complex' file already supplies the docked "
                        "ligand pose."
                    ),
                )
            receptor_path = None
            docked_complex_path = _require_path("complex", document.get("complex"), base_dir=base_dir)
        else:
            receptor_path = _require_path("receptor", document.get("receptor"), base_dir=base_dir)
            docked_complex_path = _require_path(
                "ligand.docked_complex", ligand_section.get("docked_complex"), base_dir=base_dir,
            )

    ff_section = _require_mapping("force_field", document.get("force_field", {}))
    family = _require_string("force_field.family", ff_section.get("family"))
    if family not in ("GAFF2", "CGenFF", "OpenFF", "CHARMM"):
        raise MDWorkflowConfigError(
            "'force_field.family' is not a known force-field family.",
            expected="'GAFF2', 'CGenFF', 'OpenFF', or 'CHARMM'",
            found=repr(family),
        )
    if family != "CHARMM" and "charmm_gui" in document:
        raise MDWorkflowConfigError(
            "'charmm_gui' section is only meaningful when force_field.family is 'CHARMM' (DD-090).",
            expected="'charmm_gui' omitted, or force_field.family: CHARMM",
            found=f"'charmm_gui' present with force_field.family: {family!r}",
            fix_suggestion="Remove the 'charmm_gui' section, or set force_field.family to 'CHARMM'.",
        )

    acpype_bin = None
    cgenff_str_path = cgenff_mol2_path = cgenff_resname = None
    cgenff_ff_dir = cgenff_charmm2gmx_script = cgenff_err_path = None
    openff_offxml = None
    charmm_gui_project = None

    if family == "CHARMM":
        # DD-090: mode == "apo" is already refused above (is_charmm
        # branch), so this is always complex mode. `engine` is already
        # constrained to {"gromacs", "openmm"} above, so this if/elif
        # is exhaustive -- GROMACS's own CHARMM36/CGenFF path
        # (cgenff_charmm2gmx.py, same mechanism the manual "CGenFF"
        # family already uses) needs an explicit local force-field
        # directory; OpenMM's path does not (openmmforcefields' own
        # bundled charmm/charmm36.xml).
        if engine == "openmm":
            # DD-251 (F-24): OpenMM consumes the job's own rtf/prm natively
            # and never runs the converter -- a supplied path would be
            # silently unused.
            if ff_section.get("cgenff_charmm2gmx_script") is not None:
                raise MDWorkflowConfigError(
                    "'force_field.charmm36.cgenff_charmm2gmx_script' is only used on engine: "
                    "gromacs -- on engine: openmm the CHARMM-GUI job's parameters are read "
                    "natively and the converter never runs.",
                    expected="no converter path with engine: openmm",
                    found=f"cgenff_charmm2gmx_script: {ff_section['cgenff_charmm2gmx_script']!r}",
                    fix_suggestion="Remove it (or set it to null), or set engine: gromacs.",
                )
            _reject_unknown_force_field(ff_section, _FORCE_FIELD_CHARMM_KEYS, family=family, new_layout=new_force_field_layout)
        else:
            _reject_unknown_force_field(ff_section, _FORCE_FIELD_CHARMM_GROMACS_KEYS, family=family, new_layout=new_force_field_layout)
            cgenff_ff_dir = _require_path("force_field.ff_dir", ff_section.get("ff_dir"), base_dir=base_dir)
            # DD-251 (F-24): same field, same semantics as the CGenFF branch
            # (DD-073/DD-169: optional, PATH fallback, resolved lazily by
            # CGenFFBackend; a relative value resolves against cwd).
            cgenff_charmm2gmx_script = _require_optional_string(
                "force_field.cgenff_charmm2gmx_script", ff_section.get("cgenff_charmm2gmx_script"),
            )
        charmm_gui_section = _require_mapping("charmm_gui", document.get("charmm_gui", {}))
        _reject_unknown("charmm_gui", charmm_gui_section, _CHARMM_GUI_KEYS)
        # DD-122: an explicit override for `_find_ligand_directory`'s
        # auto-detection (charmm_gui_project.py), the same "auto-detect
        # by default, explicit override always wins" precedence
        # `ligand.resname` (DD-110, below) already established.
        charmm_gui_ligand_dir_resname = _require_optional_string(
            "charmm_gui.ligand_resname", charmm_gui_section.get("ligand_resname"),
        )
        # DD-174: `directory` (one combined CHARMM-GUI job) and the split
        # receptor_directory/ligand_directory/pose/reference/mol2 keys (two
        # independent jobs) are mutually exclusive alternatives -- never
        # mixed, never partially supplied.
        split_keys_present = _CHARMM_GUI_SPLIT_KEYS & set(charmm_gui_section)
        if "directory" in charmm_gui_section and split_keys_present:
            raise MDWorkflowConfigError(
                "'charmm_gui.directory' and the split receptor_directory/ligand_directory/pose/"
                "reference/mol2 keys both describe this run's CHARMM-GUI input -- define it in "
                "exactly one place.",
                expected="either 'charmm_gui.directory' alone, or the split keys alone",
                found=f"'directory' together with {sorted(split_keys_present)}",
                fix_suggestion="Remove 'directory', or remove the split keys.",
            )
        if split_keys_present:
            missing_split = _CHARMM_GUI_SPLIT_REQUIRED_KEYS - split_keys_present
            if missing_split:
                raise MDWorkflowConfigError(
                    f"'charmm_gui' split input needs {sorted(_CHARMM_GUI_SPLIT_REQUIRED_KEYS)} together -- "
                    f"missing {sorted(missing_split)}.",
                    expected=f"all of {sorted(_CHARMM_GUI_SPLIT_REQUIRED_KEYS)}",
                    found=f"missing {sorted(missing_split)}",
                )
            # `reference`/`mol2` are optional overrides -- `None` (the
            # default, when omitted from the YAML entirely) auto-detects
            # from `ligand_directory` inside the resolver itself.
            charmm_gui_reference = charmm_gui_section.get("reference")
            if charmm_gui_reference is not None:
                charmm_gui_reference = _require_path("charmm_gui.reference", charmm_gui_reference, base_dir=base_dir)
            charmm_gui_mol2 = charmm_gui_section.get("mol2")
            if charmm_gui_mol2 is not None:
                charmm_gui_mol2 = _require_path("charmm_gui.mol2", charmm_gui_mol2, base_dir=base_dir)

            charmm_gui_project = resolve_charmm_gui_split_project(
                _require_path(
                    "charmm_gui.receptor_directory", charmm_gui_section.get("receptor_directory"),
                    base_dir=base_dir,
                ),
                _require_path(
                    "charmm_gui.ligand_directory", charmm_gui_section.get("ligand_directory"),
                    base_dir=base_dir,
                ),
                _require_path("charmm_gui.pose", charmm_gui_section.get("pose"), base_dir=base_dir),
                reference=charmm_gui_reference,
                mol2=charmm_gui_mol2,
                ligand_resname=charmm_gui_ligand_dir_resname,
            )
        else:
            charmm_gui_directory = _require_path(
                "charmm_gui.directory", charmm_gui_section.get("directory"), base_dir=base_dir,
            )
            charmm_gui_project = resolve_charmm_gui_project(
                charmm_gui_directory, ligand_resname=charmm_gui_ligand_dir_resname,
            )
    elif mode == "apo":
        # DD-070/DD-081: apo mode's own force_field key set -- `family`
        # picks the RECEPTOR's own force field (GAFF2/amber14sb,
        # CGenFF's local CHARMM36 port, or OpenFF's own amber14sb
        # pairing via force_field_policy.py -- all three fully
        # supported identically in apo mode); no ligand-parameterization
        # keys are meaningful.
        if family == "GAFF2":
            _reject_unknown_force_field(ff_section, _FORCE_FIELD_APO_GAFF2_KEYS, family=family, new_layout=new_force_field_layout)
        elif family == "OpenFF":
            _reject_unknown_force_field(ff_section, _FORCE_FIELD_APO_OPENFF_KEYS, family=family, new_layout=new_force_field_layout)
        else:
            _reject_unknown_force_field(ff_section, _FORCE_FIELD_APO_CGENFF_KEYS, family=family, new_layout=new_force_field_layout)
            # DD-250 (F-18): OpenMM's `prepare_apo` builds the receptor from
            # `openmm.protein_forcefield_files` (amber14 by default) and never
            # reads `ff_dir`, while the run is still labelled CGenFF and gets
            # CHARMM's non-bonded policy -- an amber14 run that looks like a
            # CHARMM36 one. Refused rather than warned.
            if engine == "openmm":
                raise MDWorkflowConfigError(
                    "CHARMM36 apo runs are GROMACS-only: on engine: openmm the receptor would be "
                    "built from 'openmm.protein_forcefield_files' (amber14 by default), not from "
                    "'ff_dir', while the run would still be recorded as CHARMM36/CGenFF.",
                    expected="engine: gromacs with force_field.charmm36 "
                             "(older spelling: force_field.family: CGenFF)",
                    found="engine: openmm",
                    fix_suggestion="Set engine: gromacs, or enable gaff2/openff for an OpenMM apo run.",
                )
            cgenff_ff_dir = _require_path("force_field.ff_dir", ff_section.get("ff_dir"), base_dir=base_dir)
    elif family == "GAFF2":
        _reject_unknown_force_field(ff_section, _FORCE_FIELD_GAFF2_KEYS, family=family, new_layout=new_force_field_layout)
        acpype_bin = _require_optional_string("force_field.acpype_bin", ff_section.get("acpype_bin"))
    elif family == "OpenFF":
        _reject_unknown_force_field(ff_section, _FORCE_FIELD_OPENFF_KEYS, family=family, new_layout=new_force_field_layout)
        openff_offxml = _require_optional_string("force_field.offxml", ff_section.get("offxml"))
    else:
        _reject_unknown_force_field(ff_section, _FORCE_FIELD_CGENFF_KEYS, family=family, new_layout=new_force_field_layout)
        if engine == "openmm":
            raise MDWorkflowConfigError(
                "Manual CGenFF (.str/.mol2) ligand parameterization is GROMACS-only: "
                "OpenMM does not consume manual CGenFF .str/.mol2 files (DD-088 / DD-502).",
                expected="engine: gromacs with force_field.family: CGenFF, or the CHARMM-GUI route with engine: openmm",
                found="engine: openmm with force_field.family: CGenFF",
                fix_suggestion="Set engine: gromacs, use gaff2/openff on OpenMM, or supply a CHARMM-GUI project (input.charmm_gui).",
            )
        cgenff_str_path = _require_path("force_field.str_path", ff_section.get("str_path"), base_dir=base_dir)
        cgenff_mol2_path = _require_path("force_field.mol2_path", ff_section.get("mol2_path"), base_dir=base_dir)
        cgenff_resname = _require_string("force_field.resname", ff_section.get("resname"))
        cgenff_ff_dir = _require_path("force_field.ff_dir", ff_section.get("ff_dir"), base_dir=base_dir)
        # DD-073: optional now, like force_field.acpype_bin/execution.gmx_bin
        # -- cgenff_charmm2gmx.py is external, third-party software (never
        # bundled/redistributed by Dock2MD), resolved through the same
        # shared resolve_binary() PATH-lookup/override policy every other
        # external tool uses, deferred to first real use
        # (CGenFFBackend.to_gromacs_topology), not checked eagerly here.
        # Real behavior note, not silently glossed over: unlike str_path/
        # mol2_path/ff_dir above, a RELATIVE value here resolves against
        # the current working directory at run time (resolve_binary's own
        # PATH-lookup semantics), not this YAML file's own directory --
        # identical, deliberate precedent to acpype_bin/gmx_bin, which
        # already work this way. An absolute path (this project's own
        # real example) is unaffected either way.
        cgenff_charmm2gmx_script = _require_optional_string(
            "force_field.cgenff_charmm2gmx_script", ff_section.get("cgenff_charmm2gmx_script"),
        )
        err_path_raw = ff_section.get("err_path")
        cgenff_err_path = (
            _require_path("force_field.err_path", err_path_raw, base_dir=base_dir)
            if err_path_raw is not None else None
        )

    protocol = _require_mapping("protocol", document.get("protocol", {}))
    _reject_unknown("protocol", protocol, _PROTOCOL_FLAT_KEYS | {"advanced", "v2"})
    # DD-138: `protocol.advanced:` is the one nested mapping this
    # section accepts. It is validated here for type and membership
    # only -- unlike the flat keys above, its key set IS closed, because
    # every member maps to exactly one `.mdp` field and a typo would
    # otherwise be silently ignored rather than surfacing as the
    # mistake it is.
    # `advanced:` with every key commented out parses as `None`, which
    # is the shipped template's own resting state -- it must load, not
    # raise. Treated as "no overrides", identical to omitting the block.
    if protocol.get("advanced") is None:
        protocol.pop("advanced", None)
    if "advanced" in protocol:
        advanced = _require_mapping("protocol.advanced", protocol["advanced"])
        _reject_unknown("protocol.advanced", advanced, _PROTOCOL_ADVANCED_KEYS)
        for key, value in advanced.items():
            if isinstance(value, bool) or not isinstance(value, (int, float)):
                raise MDWorkflowConfigError(
                    f"'protocol.advanced.{key}' must be a number.",
                    expected="a positive number",
                    found=f"{value!r}",
                )
            _require_number(f"protocol.advanced.{key}", value)
            if value <= 0:
                raise MDWorkflowConfigError(
                    f"'protocol.advanced.{key}' must be positive.",
                    expected="a positive number",
                    found=f"{value!r}",
                )

    # DD-322: refuse, at config-read time, a GROMACS-vocabulary key that `engine: openmm` would
    # silently ignore. The shipped defaults still load.
    if engine == "openmm":
        _refuse_unused_openmm_protocol_keys(protocol)

    # Protocol v2 (DD-151/DD-157, authorized 2026-08-09, controlled
    # experiment only). `protocol.v2:` is the NEW nested mapping this
    # section accepts, parallel to `advanced:` above and validated the
    # same way -- never merged into it (see `_PROTOCOL_V2_KEYS`'s own
    # comment for why). Omitted/`None` (the shipped v1 templates never
    # carry this block) means "v2 defaults", identical in spirit to an
    # omitted `advanced:` meaning "no overrides".
    if protocol.get("v2") is None:
        protocol.pop("v2", None)
    if "v2" in protocol:
        v2_section = _require_mapping("protocol.v2", protocol["v2"])
        _validate_protocol_v2_block(v2_section)

    # DD-157: `protocol.version` selects v1 (default, unchanged
    # behavior for every existing config that never mentions it) or v2
    # (opt-in only). Validated as a closed enum here, in addition to
    # the generic string check the flat-key loop below already applies
    # -- an unrecognized value is a hard error, the same discipline
    # every other closed enum in this module already uses (e.g.
    # `engine:`), never a silent fallback to v1.
    if "version" in protocol:
        version = protocol["version"]
        if version not in _PROTOCOL_VERSIONS:
            raise MDWorkflowConfigError(
                f"'protocol.version' must be one of {sorted(_PROTOCOL_VERSIONS)}.",
                expected=f"one of: {sorted(_PROTOCOL_VERSIONS)}",
                found=f"{version!r}",
            )
        # DD-157 is GROMACS-only (never mentions OpenMM) -- refused
        # here, at config-load time, as an explicit scope boundary
        # (same shape as `_validate_pcoupltype`'s membrane refusal in
        # `execution_policy.py`: a capability-boundary refusal, not a
        # scientific-validity judgement), never silently downgraded to
        # v1.
        if version == "v2" and engine != "gromacs":
            raise MDWorkflowConfigError(
                f"'protocol.version: v2' requires 'engine: gromacs' -- "
                f"Protocol v2 (DD-157) is GROMACS-only; got 'engine: {engine}'.",
                expected="engine: gromacs", found=f"engine: {engine!r}",
            )
        # v2 targets complex (docked/co-crystallized) systems only in
        # this implementation -- apo restraint/gating semantics are
        # undocumented in DD-157 and are explicitly out of scope (same
        # scope refusal `ExecutionPolicy.build_plan_v2` enforces at
        # runtime; caught here too, earlier and with a clearer message).
        if version == "v2" and mode == "apo":
            raise MDWorkflowConfigError(
                "'protocol.version: v2' requires a complex (docked/"
                "co-crystallized) system -- Protocol v2 targets complex "
                "systems only in this implementation; got 'system.mode: apo'.",
                expected="system.mode: complex", found="system.mode: apo",
            )

    # DD-200 (revised semantics, 2026-08-31): `protocol.version` is the
    # SOLE protocol selector. A `protocol.v2:` block is data, never a
    # selector -- its presence does not activate v2, and under
    # `version: v1` it is simply not read.
    #
    # An earlier revision of DD-200 refused a `v2:` block whenever v2 was
    # not selected, on the reasoning that silently discarding a restraint
    # ladder is worse than a loud refusal. That refusal is deliberately
    # NOT present: the shipped templates now carry a live `v2:` block at
    # its tested defaults alongside `version: v1`, so refusing that
    # combination would make Dock2MD's own default template fail to load.
    # The two cannot coexist, and the visible block is the one chosen --
    # it lets a user prepare a v2 configuration while still running v1.
    #
    # What replaces the refusal is not nothing. The block's own
    # validation above (`_validate_protocol_v2_block`) runs whenever a
    # `v2:` block is present, regardless of the selected version, so
    # typos, wrong types and a non-monotonic release ladder are still
    # hard errors. Only the "present but not selected" case is allowed,
    # and the templates state that dependency directly above the block.

    for key, value in protocol.items():
        if key in ("advanced", "v2"):
            continue
        if isinstance(value, str):
            _require_string(f"protocol.{key}", value)
        elif isinstance(value, bool):
            raise MDWorkflowConfigError(
                f"'protocol.{key}' must not be a boolean.",
                expected="a number or string",
                found=f"{value!r}",
            )
        elif isinstance(value, (int, float)):
            _require_number(f"protocol.{key}", value)
        else:
            raise MDWorkflowConfigError(
                f"'protocol.{key}' has an unsupported type.",
                expected="a number or string",
                found=f"{value!r} ({type(value).__name__})",
            )

    # DD-356 (DN-036): refuse a production shorter than two trajectory intervals, on either
    # engine and either protocol version (`production_v2` uses the same two keys and arithmetic).
    validate_protocol_numbers(protocol)
    refuse_short_production(protocol)
    refuse_inconsistent_timestep_constraints(protocol)

    # DD-071: TYPE correctness only (numbers are numbers, strings are
    # strings, unknown keys rejected), same split of responsibility as
    # `protocol:` above -- the actual scientific meaning (real GROMACS
    # box-type enum membership, positive distance, non-negative
    # concentration, distinct ion names) is `solvation.
    # resolve_solvation_config`'s job alone, mirroring how
    # `ScientificValidator` owns `protocol:`'s scientific meaning. This
    # module passes the validated dict straight through, unresolved.
    # DD-201: `metal_site:` -- one key, and only consulted when a
    # ligand-coordinating metal site is actually detected.
    metal_site_section = _require_optional_mapping(document, "metal_site")
    _reject_unknown("metal_site", metal_site_section, {"policy"})
    metal_site_policy = "refuse"
    if "policy" in metal_site_section:
        metal_site_policy = _require_string("metal_site.policy", metal_site_section["policy"])
        if metal_site_policy not in ("refuse", "acknowledge"):
            raise MDWorkflowConfigError(
                f"'metal_site.policy' must be 'refuse' or 'acknowledge', got "
                f"'{metal_site_policy}'.",
                fix_suggestion=(
                    "Use 'refuse' (the default: stop rather than build a system whose "
                    "ligand-metal coordination cannot form) or 'acknowledge' (proceed "
                    "under the nonbonded model, recorded in provenance)."
                ),
            )

    # DD-475: `heteroatoms:` -- one key. Default `strip`, which is the behaviour
    # before this key existed, so a config without it is unchanged.
    heteroatoms_section = _require_optional_mapping(document, "heteroatoms")
    _reject_unknown("heteroatoms", heteroatoms_section, {"policy"})
    heteroatom_policy = "strip"
    if "policy" in heteroatoms_section:
        heteroatom_policy = _require_string("heteroatoms.policy", heteroatoms_section["policy"])
        if heteroatom_policy not in ("strip", "refuse"):
            raise MDWorkflowConfigError(
                f"'heteroatoms.policy' must be 'strip' or 'refuse', got '{heteroatom_policy}'.",
                fix_suggestion=(
                    "Use 'strip' (the default: remove cofactors, buffers and other non-water "
                    "heteroatom residues from the derived receptor and log them) or 'refuse' "
                    "(stop instead of preparing a system that may not represent the holo form)."
                ),
            )

    # DD-498: `steric_clash:` -- one key. Default `refuse`.
    steric_clash_section = _require_optional_mapping(document, "steric_clash")
    _reject_unknown("steric_clash", steric_clash_section, {"policy"})
    steric_clash_policy = "refuse"
    if "policy" in steric_clash_section:
        steric_clash_policy = _require_string("steric_clash.policy", steric_clash_section["policy"])
        if steric_clash_policy not in ("refuse", "acknowledge"):
            raise MDWorkflowConfigError(
                f"'steric_clash.policy' must be 'refuse' or 'acknowledge', got "
                f"'{steric_clash_policy}'.",
                fix_suggestion=(
                    "Use 'refuse' (the default: stop when a ligand heavy atom overlaps a "
                    "protein heavy atom below 0.75 * sum(r_vdW)) or 'acknowledge' "
                    "(proceed with an explicit warning, and record the override in structure_triage when using `md run`)."
                ),
            )

    solvation_section = _require_optional_mapping(document, "solvation")
    _reject_unknown("solvation", solvation_section, _SOLVATION_KEYS)
    solvation: dict[str, Any] = {}
    if "box" in solvation_section:
        box_section = _require_mapping("solvation.box", solvation_section["box"])
        _reject_unknown("solvation.box", box_section, _SOLVATION_BOX_KEYS)
        box: dict[str, Any] = {}
        if "type" in box_section:
            box["type"] = _require_string("solvation.box.type", box_section["type"])
        if "distance_nm" in box_section:
            box["distance_nm"] = _require_number("solvation.box.distance_nm", box_section["distance_nm"])
        solvation["box"] = box
    if "ions" in solvation_section:
        ions_section = _require_mapping("solvation.ions", solvation_section["ions"])
        _reject_unknown("solvation.ions", ions_section, _SOLVATION_IONS_KEYS)
        ions: dict[str, Any] = {}
        if "concentration_m" in ions_section:
            ions["concentration_m"] = _require_number(
                "solvation.ions.concentration_m", ions_section["concentration_m"],
            )
        if "positive" in ions_section:
            ions["positive"] = _require_string("solvation.ions.positive", ions_section["positive"])
        if "negative" in ions_section:
            ions["negative"] = _require_string("solvation.ions.negative", ions_section["negative"])
        solvation["ions"] = ions
    if engine == "openmm":
        # F-22 / DD-267: refused at load time, not after ligand
        # parameterisation -- a declared box/ion choice OpenMM cannot build
        # faithfully would otherwise be silently replaced. Local import:
        # `solvation` pulls in `docking_runner`, not needed for gromacs configs.
        from .exceptions import PreparationError
        from .solvation import resolve_openmm_solvation, resolve_solvation_config

        try:
            resolve_openmm_solvation(resolve_solvation_config(solvation))
        except PreparationError as exc:
            raise MDWorkflowConfigError(
                exc.message, exc.fix_suggestion, expected=exc.expected, found=exc.found,
            ) from exc

    analysis_section = _require_mapping("analysis", document.get("analysis", {}))
    _reject_unknown("analysis", analysis_section, _ANALYSIS_KEYS)
    capabilities_raw = analysis_section.get("capabilities")
    default_capabilities = DEFAULT_APO_CAPABILITIES if mode == "apo" else DEFAULT_CAPABILITIES
    if engine == "openmm":
        # DD-124: `thermodynamics`/`sasa` orchestrate a real GROMACS
        # subprocess directly -- no OpenMM-native implementation exists
        # yet. Applied to whichever default (apo or complex) was
        # already selected above, the same "derived, not a second
        # independently maintained list" discipline as
        # `DEFAULT_APO_CAPABILITIES` itself.
        default_capabilities = default_capabilities - _GROMACS_ONLY_CAPABILITIES
    if capabilities_raw is None:
        analysis_capabilities = default_capabilities
    else:
        if not isinstance(capabilities_raw, list):
            raise MDWorkflowConfigError(
                "'analysis.capabilities' must be a list.",
                expected="a YAML list of capability names",
                found=f"{type(capabilities_raw).__name__}",
            )
        analysis_capabilities = frozenset(
            _require_string(f"analysis.capabilities[{i}]", v) for i, v in enumerate(capabilities_raw)
        )
        # DD-249: refused here, not by `run_analysis` after hours of MD.
        unknown_capabilities = analysis_capabilities - KNOWN_CAPABILITIES
        if unknown_capabilities:
            raise MDWorkflowConfigError(
                f"Unknown analysis capability/capabilities: {sorted(unknown_capabilities)}.",
                expected=f"one of: {sorted(KNOWN_CAPABILITIES - _DEFERRED_CAPABILITIES)}",
                found=f"{sorted(unknown_capabilities)}",
            )
        deferred_capabilities = analysis_capabilities & _DEFERRED_CAPABILITIES
        if deferred_capabilities:
            raise MDWorkflowConfigError(
                f"Analysis capability/capabilities {sorted(deferred_capabilities)} are "
                "deferred (DD-068) -- no analyzer is registered for them yet.",
                expected=f"implemented capabilities from: {sorted(KNOWN_CAPABILITIES - _DEFERRED_CAPABILITIES)}",
                found=f"{sorted(deferred_capabilities)}",
                fix_suggestion="Remove deferred capability names from 'analysis.capabilities'.",
            )

    #
    # DD-204. Resolved and existence-checked HERE rather than at analysis
    # time: a missing file should fail in under a second, not after a
    # real multi-hour simulation has already run.
    #
    expected_raw = analysis_section.get("expected_interactions")
    analysis_expected_interactions = None
    if expected_raw is not None:
        analysis_expected_interactions = _require_path(
            "analysis.expected_interactions", expected_raw, base_dir=base_dir,
        )
    if "reference_interactions" in analysis_capabilities and analysis_expected_interactions is None:
        raise MDWorkflowConfigError(
            "Capability 'reference_interactions' needs "
            "'analysis.expected_interactions' -- the expected set is an "
            "external, version-controlled claim about the experiment and is "
            "never defaulted.",
            expected="analysis.expected_interactions: <path to a YAML set>",
            found="the capability enabled with no set declared",
        )

    analysis_section = document.get("analysis") or {}
    if not isinstance(analysis_section, dict):
        analysis_section = {}
    water_site_raw = analysis_section.get("water_site") or {}
    if not isinstance(water_site_raw, dict):
        raise MDWorkflowConfigError(
            "'analysis.water_site' must be a mapping.",
            expected="analysis.water_site: {reference: '<selection>'}",
            found=repr(water_site_raw),
        )
    _reject_unknown("analysis.water_site", water_site_raw, _WATER_SITE_KEYS)
    analysis_water_site_reference = _require_optional_string(
        "analysis.water_site.reference", water_site_raw.get("reference"),
    )
    analysis_water_site_atoms = _require_optional_string(
        "analysis.water_site.site_atoms", water_site_raw.get("site_atoms"),
    )
    analysis_water_site_cutoff_nm = None
    if water_site_raw.get("cutoff_nm") is not None:
        analysis_water_site_cutoff_nm = _require_number(
            "analysis.water_site.cutoff_nm", water_site_raw.get("cutoff_nm"),
        )
        if analysis_water_site_cutoff_nm <= 0:
            raise MDWorkflowConfigError(
                "'analysis.water_site.cutoff_nm' must be positive.",
                expected="a distance in nm greater than 0, e.g. 0.35",
                found=repr(analysis_water_site_cutoff_nm),
            )

    # DD-224: refuse at config-READ time, not after the simulation. A
    # water site is a scientific declaration about which water matters;
    # defaulting one would invent the question being asked.
    if "water_site" in analysis_capabilities and not analysis_water_site_reference:
        raise MDWorkflowConfigError(
            "Capability 'water_site' needs 'analysis.water_site.reference' -- "
            "an MDAnalysis selection naming exactly one water. Which water is "
            "structurally meaningful is a scientific claim about the system "
            "and is never defaulted.",
            expected="analysis.water_site: {reference: \"resname HOH and resid 900\"}",
            found="the capability enabled with no reference water declared",
        )

    if mode == "apo":
        # Fail here, in under a second -- not after a real, potentially
        # hours-long `mdrun` -- when an apo config asks for a capability
        # that is scientifically undefined with no ligand present.
        ligand_required_requested = analysis_capabilities & _LIGAND_REQUIRED_CAPABILITIES
        if ligand_required_requested:
            raise MDWorkflowConfigError(
                f"'analysis.capabilities' requested "
                f"{sorted(ligand_required_requested)}, which require a "
                "ligand -- this is an apo (protein-only) run.",
                expected=f"capabilities compatible with apo mode: {sorted(DEFAULT_APO_CAPABILITIES)}",
                found=f"{sorted(ligand_required_requested)}",
                fix_suggestion=(
                    "Remove the ligand-requiring capability/capabilities, "
                    "or set system.mode to 'complex'."
                ),
            )

    if "reference_interactions" in analysis_capabilities and "interaction_persistence" not in analysis_capabilities:
        raise MDWorkflowConfigError(
            "Capability 'reference_interactions' requires "
            "'interaction_persistence', which produces the per-frame "
            "observations it scores.",
            expected="'interaction_persistence' listed alongside 'reference_interactions' in analysis.capabilities",
            found=f"analysis.capabilities={sorted(analysis_capabilities)}",
            fix_suggestion="Add 'interaction_persistence' to 'analysis.capabilities'.",
        )

    if engine == "openmm":
        gromacs_only_requested = analysis_capabilities & _GROMACS_ONLY_CAPABILITIES
        if gromacs_only_requested:
            raise MDWorkflowConfigError(
                f"'analysis.capabilities' requested {sorted(gromacs_only_requested)}, which "
                "orchestrate a real GROMACS subprocess directly (gmx energy/gmx sasa, or the "
                "production .tpr/.xtc that `water_site` is built from) -- no "
                "OpenMM-native implementation exists yet (DD-124, DD-346).",
                expected=f"capabilities compatible with engine: openmm: {sorted(DEFAULT_OPENMM_CAPABILITIES)}",
                found=f"{sorted(gromacs_only_requested)}",
                fix_suggestion="Remove the GROMACS-only capability/capabilities, or set engine to 'gromacs'.",
            )

    output_section = _require_mapping("output", document.get("output", {}))
    _reject_unknown("output", output_section, _OUTPUT_KEYS)
    workspace_raw = cli_overrides.get("workspace") or output_section.get("workspace")
    workspace = _require_string("output.workspace", workspace_raw)
    workspace_path = Path(workspace)
    if not workspace_path.is_absolute():
        workspace_path = (base_dir / workspace_path).resolve()

    execution_section = _require_optional_mapping(document, "execution")
    _reject_unknown("execution", execution_section, _EXECUTION_KEYS)
    resume = _require_bool(
        "execution.resume",
        cli_overrides.get("resume") if cli_overrides.get("resume") is not None else execution_section.get("resume"),
        default=False,
    )
    gmx_bin = _require_optional_string(
        "execution.gmx_bin", cli_overrides.get("gmx_bin") or execution_section.get("gmx_bin"),
    )
    nt_raw = cli_overrides.get("nt") if cli_overrides.get("nt") is not None else execution_section.get("nt")
    nt = _require_int("execution.nt", nt_raw) if nt_raw is not None else None

    # DD-139: JCIM's reporting guidelines require at least three replica
    # simulations for a study to be publishable. Validated as a positive
    # integer only -- Dock2MD states the requirement in its own docs and
    # records what was run, but does not refuse a single-replica run:
    # exploratory and method-development runs are legitimate, and
    # enforcing a journal's submission policy at the tool level would be
    # exactly the authority over scientific validity DD-063A forbids.
    replicas_raw = execution_section.get("replicas")
    replicas = _require_int("execution.replicas", replicas_raw) if replicas_raw is not None else 1
    if replicas < 1:
        raise MDWorkflowConfigError(
            "'execution.replicas' must be at least 1.",
            expected="a positive integer (3 or more for publication; see docs/USAGE.md)",
            found=f"{replicas_raw!r}",
        )

    openmm_section = _require_optional_mapping(document, "openmm")
    _reject_unknown("openmm", openmm_section, _OPENMM_KEYS)
    openmm_platform = _require_optional_string("openmm.platform", openmm_section.get("platform"))
    friction_raw = openmm_section.get("friction_per_ps")
    openmm_friction_per_ps = _require_number("openmm.friction_per_ps", friction_raw) if friction_raw is not None else None
    checkpoint_raw = openmm_section.get("checkpoint_interval_steps")
    openmm_checkpoint_interval_steps = (
        _require_int("openmm.checkpoint_interval_steps", checkpoint_raw) if checkpoint_raw is not None else None
    )
    state_report_raw = openmm_section.get("state_report_interval_steps")
    openmm_state_report_interval_steps = (
        _require_int("openmm.state_report_interval_steps", state_report_raw) if state_report_raw is not None else None
    )
    small_molecule_ff_raw = _require_mapping(
        "openmm.small_molecule_forcefield", openmm_section.get("small_molecule_forcefield", {}),
    )
    openmm_small_molecule_forcefield_overrides = {
        _require_string("openmm.small_molecule_forcefield (key)", family): _require_string(
            f"openmm.small_molecule_forcefield.{family}", identifier,
        )
        for family, identifier in small_molecule_ff_raw.items()
    }
    protein_ff_files_raw = openmm_section.get("protein_forcefield_files")
    if protein_ff_files_raw is None:
        openmm_protein_forcefield_files = None
    elif not isinstance(protein_ff_files_raw, list) or not protein_ff_files_raw:
        raise MDWorkflowConfigError(
            "'openmm.protein_forcefield_files' must be a non-empty list of strings.",
            expected="a YAML list of OpenMM force-field XML filenames",
            found=f"{protein_ff_files_raw!r}",
        )
    else:
        openmm_protein_forcefield_files = tuple(
            _require_string(f"openmm.protein_forcefield_files[{i}]", entry)
            for i, entry in enumerate(protein_ff_files_raw)
        )

    return MDWorkflowConfig(
        engine=engine,
        mode=mode,
        receptor_path=receptor_path,
        identifier=identifier,
        docked_complex_path=docked_complex_path,
        reference_ligand_path=reference_ligand_path,
        chemistry_basis=chemistry_basis,
        ligand_source=ligand_source,
        ligand_resname_override=ligand_resname_override,
        metal_site_policy=metal_site_policy,
        heteroatom_policy=heteroatom_policy,
        steric_clash_policy=steric_clash_policy,
        force_field_family=family,
        acpype_bin=acpype_bin,
        cgenff_str_path=cgenff_str_path,
        cgenff_mol2_path=cgenff_mol2_path,
        cgenff_resname=cgenff_resname,
        cgenff_ff_dir=cgenff_ff_dir,
        cgenff_charmm2gmx_script=cgenff_charmm2gmx_script,
        cgenff_err_path=cgenff_err_path,
        openff_offxml=openff_offxml,
        protocol=protocol,
        solvation=solvation,
        analysis_capabilities=analysis_capabilities,
        analysis_expected_interactions=analysis_expected_interactions,
        analysis_water_site_reference=analysis_water_site_reference,
        analysis_water_site_atoms=analysis_water_site_atoms,
        analysis_water_site_cutoff_nm=analysis_water_site_cutoff_nm,
        workspace=workspace_path,
        resume=resume,
        gmx_bin=gmx_bin,
        nt=nt,
        replicas=replicas,
        openmm_platform=openmm_platform,
        openmm_friction_per_ps=openmm_friction_per_ps,
        openmm_checkpoint_interval_steps=openmm_checkpoint_interval_steps,
        openmm_state_report_interval_steps=openmm_state_report_interval_steps,
        openmm_small_molecule_forcefield_overrides=openmm_small_molecule_forcefield_overrides,
        openmm_protein_forcefield_files=openmm_protein_forcefield_files,
        charmm_gui_project=charmm_gui_project,
    )
