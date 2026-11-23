"""
force_field_policy.py

DD-065: the shared force-field-family -> receptor-preparation-policy
table DD-063E's blueprint named. A real, concrete requirement, not
speculative: `ACPYPEBackend` (GAFF2, AMBER-family) and `CGenFFBackend`
(CHARMM36) produce ligand topologies from genuinely incompatible
protein force-field families (DD-063B Invariant 1) -- a receptor
prepared with the wrong family would not be a chemistry error GROMACS
itself detects at `grompp` time (mismatched atom types across
independently-generated `.itp` files can still coincidentally parse),
so Dock2MD must select the correct receptor force field itself, from
the ligand's own declared `force_field_family`, not guess or default.

Real, verified choices (both confirmed via a real `gmx pdb2gmx` run
against the same receptor fixture, same atom count and net charge
either way -- DD-065's manual verification, not assumed):

* GAFF2 -> `amber14sb` (GROMACS's own bundled AMBER-family protein
  force field -- confirmed present via `gmx pdb2gmx -h`'s own listed
  force fields; no separate download needed).
* CGenFF -> the same local, untracked `charmm36-feb2026_cgenff-5.0.ff`
  port already used for ligand parameterization (DD-064C/DD-064D) --
  GROMACS's own bundled `charmm27.ff` is a materially older CHARMM
  release, not CHARMM36, and would not be a compatible pairing with
  CGenFF 5.0-parameterized ligand output.

Both policies use `tip3p` water, matching the water model already
implicit in each ligand ecosystem's own real output (ACPYPE's
`_GMX.itp`/`.gro` and CGenFF's own `.str` header both assume TIP3P;
neither backend expresses this as an explicit provenance field today,
recorded here as a known, real, currently-implicit assumption -- not
silently invented by this module).

DD-066: this table is EXTENDED here (per DD-063E's own blueprint --
`ExecutionPolicy` reuses `force_field_policy.py`, "the same table", not
a second one) with the non-bonded-interaction treatment each family's
own force-field developers document and expect, rather than one
Dock2MD-invented default applied uniformly:

* AMBER-family (GAFF2/amber14sb): plain cutoff van der Waals with
  `DispCorr = EnerPres` -- the standard, widely-documented AMBER/GROMACS
  practice for a truncated-cutoff simulation (isotropic long-range
  dispersion pressure/energy correction).
  Reference: Amber/GROMACS user manuals' own long-standing
  recommendation for Cut-off/Verlet-scheme non-bonded treatment.
* CHARMM36 (CGenFF): `vdw-modifier = Force-switch`,
  `rvdw-switch = 1.0 nm`, `DispCorr = no` -- CHARMM36's own documented,
  widely-used convention (force-switching between `rvdw-switch` and
  `rvdw`), explicitly NOT combined with a long-range dispersion
  correction (the two corrections are not meant to be stacked).
  Reference: Huang & MacKerell, "CHARMM36 all-atom additive protein
  force field: Validation based on comparison to NMR data", J. Comput.
  Chem. 2013, 34, 2135-2145 -- and the same convention CHARMM-GUI's own
  publicly documented GROMACS `.mdp` templates use.

These are real, citable, family-specific scientific conventions (DD-063C:
"Dock2MD-authored, force-field-family-derived consistency settings"),
not a single Dock2MD-invented default -- exactly the kind of value
`ExecutionPolicy`'s Type A/C validation and `mdp_generator.py` consume,
never re-derive.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from pathlib import Path
from typing import Optional

from .exceptions import PreparationError


@dataclass(frozen=True, slots=True)
class ForceFieldPolicy:
    """
    Everything `PreparationEngine` needs to run `gmx pdb2gmx` on a
    receptor compatibly with a ligand from one `force_field_family`,
    plus (DD-066) everything `mdp_generator.py` needs to write a
    non-bonded-interaction treatment that family's own developers
    actually document and expect.

    `ff_dir` is `None` for a GROMACS-bundled force field (resolved by
    name alone, via `-ff <pdb2gmx_ff_name>`, GROMACS's own installed
    share directory); set to a real local path for a family (CGenFF)
    that requires an explicit, untracked, project-provided force-field
    directory instead.

    DD-136: `cutoff_nm` completes this object. Before it existed, this
    policy owned `vdw_modifier`/`dispersion_correction`/
    `rvdw_switch_nm` -- the treatment applied AT a cutoff -- while
    `mdp_generator.py` hardcoded the cutoff itself to 1.2 nm for every
    family. That split was internally inconsistent by construction:
    `rvdw_switch_nm` is only meaningful relative to `rvdw`, so a policy
    that owned one but not the other could not express any family's
    real non-bonded convention except CHARMM36's. `cutoff_nm` is the
    single value written to BOTH `rvdw` and `rcoulomb` -- they are
    never independently settable, matching every family convention
    below (all four use a single non-bonded cutoff, none of them a
    split vdW/Coulomb one).
    """

    pdb2gmx_ff_name: str
    water_model: str
    vdw_modifier: str
    dispersion_correction: str
    cutoff_nm: float
    ff_dir: Optional[Path] = None
    rvdw_switch_nm: Optional[float] = None


#
# Keyed by `NativeLigandParameters.force_field_family` exactly --
# real, confirmed values: "GAFF2" (ACPYPEBackend), "CGenFF"
# (CGenFFBackend), "OpenFF" (OpenFFBackend, DD-081).
#
# `ff_dir=None` for "CGenFF" is deliberate, not an oversight: the real
# `charmm36-feb2026_cgenff-5.0.ff` port is untracked, project-local
# data with no fixed, portable absolute path this module could safely
# hardcode (confirmed real bug, found by actually running this code: a
# first attempt hardcoded a bare relative `Path("charmm36-...ff")`,
# which resolved against whatever the calling process's CWD happened
# to be, not the repo root). This mirrors `CGenFFBackend`'s own
# established contract exactly (DD-064D): the caller supplies real
# external paths explicitly; this module never guesses one.
#
# DD-081, a genuine, LOAD-BEARING scientific judgment call, flagged
# explicitly for review rather than silently decided: OpenFF's own
# `openff-2.2.0.offxml` (Sage) vdW handler was inspected directly
# (`ForceField('openff-2.2.0.offxml').get_parameter_handler('vdW').
# to_dict()`), not assumed or copied from GAFF2's entry. Its real,
# documented values: `potential=Lennard-Jones-12-6`,
# `combining_rules=Lorentz-Berthelot` (both identical to GAFF2/AMBER's
# own convention -- these two fields are NOT the open question),
# `periodic_method=cutoff`, `cutoff=9.0 angstrom` (0.9 nm),
# `switch_width=1.0 angstrom` (0.1 nm). The `switch_width` is the real
# finding: Sage specifies a POTENTIAL switching function near its
# cutoff -- neither GAFF2/AMBER's plain-cutoff-plus-dispersion-
# correction convention nor CHARMM36's force-switch convention exactly
# matches this. GROMACS's own `vdw-modifier = Potential-switch` is the
# closer native match (switches the LJ potential smoothly to zero,
# the same mathematical operation Sage's own `switch_width` performs
# -- CHARMM's `Force-switch` switches the FORCE instead, a materially
# different operation). `rvdw_switch_nm=1.1` is derived from Sage's own
# ABSOLUTE switch_width (0.1 nm) subtracted from `mdp_generator.py`'s
# existing hardcoded `rvdw=1.2 nm` (1.2 - 0.1 = 1.1) -- not a
# proportional rescaling, to stay as directly traceable to Sage's own
# real number as possible. This inherits, rather than introduces, the
# SAME pre-existing DD-071 limitation already accepted for GAFF2 and
# CHARMM36 (`mdp_generator.py`'s `rvdw`/`rcoulomb` are hardcoded to
# 1.2 nm regardless of family, not Sage's own 0.9 nm) -- deferred to
# that same not-yet-scheduled checkpoint, not silently worked around
# here. This entry should be reviewed and, if a stronger scientific
# case emerges, revised -- flagged explicitly, not treated as settled
# by the mere fact that it now exists in this table.
#
# ^ DD-136 IS that checkpoint, and the review DD-081 asked for has now
# happened: the cutoff is no longer hardcoded, so `rvdw_switch_nm` no
# longer has to be derived from a number that did not belong to Sage.
# The value above moved 1.1 -> 0.8 and `cutoff_nm` is 0.9. Read the
# DD-081 paragraph for the reasoning that selected `Potential-switch`
# (unchanged and still correct); read the table below for the two
# numbers actually in force today.
#
# DD-136, the per-family `cutoff_nm` values and why each one is that
# number -- every entry traceable to its own force field's published
# convention, never to "what Dock2MD happened to already write":
#
#   GAFF2/amber14sb -- 1.2 nm. DD-136 originally set this to 1.0 nm,
#     on the reasoning that AMBER's protein force fields were
#     parameterized and validated with an 8-10 A non-bonded cutoff
#     (ff14SB at 8 A; ff19SB/lipid21 testing at 10 A), combined with
#     a plain cutoff plus an analytical long-range dispersion
#     correction -- exactly this entry's own `Potential-shift-Verlet`
#     + `DispCorr=EnerPres` pair -- with 1.0 nm the upper, more
#     conservative end of that published range. That reasoning is
#     still correct as literature. It was REVERTED anyway, by
#     measurement: a seed-matched pair on VAL-006 (1HXW/ritonavir),
#     identical in every respect but this number, found that 1.0 nm
#     destroys the Asp29 catalytic hydrogen bond (occupancy 0.960 at
#     1.2 nm, 0.119 at 1.0 nm) in an otherwise healthy trajectory
#     (300.1 K, backbone RMSD 0.087 nm, ligand COM drift 0.056 nm).
#     See DD-136's isolation section for the full table.
#
#     So this entry is deliberately NOT the literature-standard value.
#     It is the value that preserves the validation corpus this
#     project's evidence rests on, chosen as a DEFAULT rather than as
#     a claim about which cutoff is physically correct -- DD-138's
#     `protocol.advanced.cutoff_nm` puts 1.0 nm one line of YAML away
#     for anyone reproducing a published AMBER protocol. A larger vdW
#     cutoff paired with `DispCorr` is not itself harmful, and with
#     PME `rcoulomb` sets only the real-space/reciprocal split (the
#     accuracy is fixed by `ewald-rtol`), so the conservative
#     direction costs runtime (~1.35x on VAL-006's equilibration) and
#     nothing else.
#
#   CGenFF/CHARMM -- 1.2 nm, UNCHANGED. This is CHARMM36's own
#     documented GROMACS convention (`vdwtype=cutoff`,
#     `vdw-modifier=force-switch`, `rvdw-switch=1.0`, `rvdw=1.2`,
#     `rcoulomb=1.2`, `DispCorr=no`; Huang et al., Nat. Methods 14:71,
#     2017 and the CHARMM36 GROMACS port's own release notes). The
#     old hardcoded 1.2 nm was right for exactly this family -- which
#     is why the defect went unnoticed: every CHARMM run was already
#     correct.
#
#   OpenFF -- 0.9 nm, with `rvdw_switch_nm` moving 1.1 -> 0.8. Sage's
#     own vdW handler declares `cutoff = 9.0 angstrom` and
#     `switch_width = 1.0 angstrom` (read directly off
#     `openff-2.2.0.offxml`, recorded in DD-081 above). The switch
#     point is Sage's absolute switch width subtracted from Sage's own
#     cutoff (0.9 - 0.1 = 0.8), not from Dock2MD's. DD-081 derived
#     1.1 nm ONLY because it was forced to subtract from the hardcoded
#     1.2 nm it could not change, and flagged that explicitly as an
#     inherited limitation deferred to a later checkpoint. This is
#     that checkpoint. The two values are not independent: a cutoff of
#     0.9 nm with a switch at 1.1 nm is not merely inconsistent, it is
#     a `gmx grompp` error (switch beyond cutoff), so completing this
#     policy REQUIRES moving both together.
#
#     UNTESTED, and deliberately not swept along with the GAFF2 revert
#     above. The VAL-006 measurement says nothing about OpenFF: no
#     corpus system uses this family (the only OpenFF config in the
#     repo is `experiments/cross_ecosystem_donepezil/openff.yaml`), so
#     no validated finding is at risk here, and unlike GAFF2's 1.0 --
#     a point Dock2MD picked out of a published range -- 0.9 nm is
#     declared by the force field's own `.offxml`. Overriding a force
#     field's own stated cutoff needs a stronger warrant than
#     "the neighbouring family's number moved". If an OpenFF system
#     ever enters the validation corpus, run the same seed-matched
#     isolation before trusting this row.
#
_POLICY_TABLE: dict[str, ForceFieldPolicy] = {
    "GAFF2": ForceFieldPolicy(
        pdb2gmx_ff_name="amber14sb", water_model="tip3p",
        vdw_modifier="Potential-shift-Verlet", dispersion_correction="EnerPres",
        cutoff_nm=1.2,
    ),
    "CGenFF": ForceFieldPolicy(
        pdb2gmx_ff_name="charmm36-feb2026_cgenff-5.0",
        water_model="tip3p",
        vdw_modifier="Force-switch", dispersion_correction="no", rvdw_switch_nm=1.0,
        cutoff_nm=1.2,
        ff_dir=None,
    ),
    "OpenFF": ForceFieldPolicy(
        pdb2gmx_ff_name="amber14sb", water_model="tip3p",
        vdw_modifier="Potential-switch", dispersion_correction="no", rvdw_switch_nm=0.8,
        cutoff_nm=0.9,
    ),
    # DD-090: OpenMM's native CHARMM/CGenFF path (via a CHARMM-GUI
    # project directory) -- the SAME underlying CHARMM36/CGenFF science
    # as the "CGenFF" entry above, just a different Dock2MD-internal
    # pipeline (native OpenMM, never `pdb2gmx`). Reuses "CGenFF"'s own
    # real, citable non-bonded convention verbatim, not a separately
    # re-derived one. `ExecutionPolicy.build_plan` (`engine: openmm`)
    # consumes `vdw_modifier`/`dispersion_correction`/`rvdw_switch_nm`
    # here; DD-099 activated `pdb2gmx_ff_name`/`ff_dir` too --
    # `engine: gromacs` + `family: CHARMM` now runs a real `pdb2gmx`
    # against this exact entry (`md_run_orchestrator.
    # normalize_charmm_gui_for_gromacs` + `md_workflow_config.py`'s
    # `force_field.ff_dir` requirement for that combination), not
    # refused at config load anymore.
    "CHARMM": ForceFieldPolicy(
        pdb2gmx_ff_name="charmm36-feb2026_cgenff-5.0",
        water_model="tip3p",
        vdw_modifier="Force-switch", dispersion_correction="no", rvdw_switch_nm=1.0,
        cutoff_nm=1.2,
        ff_dir=None,
    ),
}

# Families whose policy REQUIRES an explicit `ff_dir` -- there is no
# GROMACS-bundled equivalent (confirmed: GROMACS only ships the
# materially older `charmm27.ff`, not CHARMM36/CGenFF 5.0).
_REQUIRES_EXPLICIT_FF_DIR = {"CGenFF", "CHARMM"}


def get_receptor_policy(
    force_field_family: str, *,
    ff_dir_override: Optional[Path] = None,
    require_ff_dir: bool = True,
) -> ForceFieldPolicy:
    """
    Raises `PreparationError` for any unmapped family -- DD-063B
    Invariant 1 (force-field compatibility) requires an explicit,
    verified pairing; there is no scientifically defensible "default"
    receptor force field to silently fall back to.

    Also raises if a family requiring an explicit local force-field
    directory (currently: CGenFF) was not given one via
    `ff_dir_override` -- never silently proceeds with a guessed path --
    UNLESS the caller explicitly passes `require_ff_dir=False`. Found
    to be a real, legitimate need, not scope creep: `ExecutionPolicy`
    (DD-066) calls this function purely for the non-bonded-treatment
    fields (`vdw_modifier`/`dispersion_correction`/`rvdw_switch_nm`) --
    it never invokes `pdb2gmx` and never touches `ff_dir` at all, so
    forcing every `ExecutionPolicy` caller to supply a real, unused
    filesystem path would be pure friction with no safety benefit.
    `PreparationEngine` (DD-065) never passes this flag, preserving the
    original strict default exactly.
    """

    policy = _POLICY_TABLE.get(force_field_family)
    if policy is None:
        raise PreparationError(
            f"No receptor force-field policy for ligand force_field_family "
            f"{force_field_family!r}. Known families: "
            f"{sorted(_POLICY_TABLE)}. Add a real, verified policy to "
            "force_field_policy.py before using this family with "
            "PreparationEngine -- never silently default to one.",
        )

    if ff_dir_override is not None:
        # `dataclasses.replace` (not a manual field-by-field
        # reconstruction) deliberately: DD-065's original version of
        # this function reconstructed the dataclass manually, which
        # would have silently dropped DD-066's newly-added fields
        # (`vdw_modifier`, `dispersion_correction`, `rvdw_switch_nm`)
        # for every call that supplies an override -- caught while
        # extending the schema here, before it could actually happen.
        # `replace` cannot repeat that failure mode as the dataclass
        # grows further.
        policy = replace(policy, ff_dir=Path(ff_dir_override))
    elif require_ff_dir and force_field_family in _REQUIRES_EXPLICIT_FF_DIR:
        raise PreparationError(
            f"force_field_family {force_field_family!r} requires an "
            "explicit local force-field directory (no GROMACS-bundled "
            "equivalent exists) -- pass ff_dir_override "
            "(PreparationEngine's cgenff_ff_dir constructor argument).",
        )

    return policy
