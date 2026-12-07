"""
execution_policy.py

DD-066: `ExecutionPolicy`, the scientific gatekeeper between
`PreparationEngine` and `SimulationEngine` (DD-063C/DD-063E). Its
primary job is not writing `.mdp` files -- that is `mdp_generator.py`'s
narrower, separate job -- it is deciding, for a given `PreparedSystem`
and a user-declared simulation protocol, whether each proposed stage is
scientifically executable at all (DD-063C's four-type validation
taxonomy), before any `ExecutionPlan` is produced.

Per explicit instruction: `ExecutionPolicy` never invokes GROMACS. No
subprocess call exists anywhere in this module -- it produces
decisions and plans, not execution (matching DD-063E's own blueprint:
"Pure-Python unit tests, no GROMACS binary needed -- Type A/C/D
enforcement"). `SimulationEngine` (DD-067, `simulation_engine.py`) is the
layer that writes files to disk and invokes `grompp`/`mdrun`.

DD-063C's four-type taxonomy, applied concretely (not left abstract)
--------------------------------------------------------------
Every `ValidationOutcome` records an explicit `authority` field --
DD-063C: "every validation outcome must make explicit whose authority
it is reporting... as a structural attribution, not merely as
wording." Four real, concrete checks are implemented, not a framework
with no content:

* **Type A (internally inconsistent -> refuse).** DD-063C's own named
  example, implemented directly: a timestep greater than 2 fs paired
  with `constraints=h-bonds` (rather than `all-bonds`) is an
  internally inconsistent, coupled declaration -- `h-bonds`-only
  constraints do not remove the heavy-atom bond vibrations that make a
  timestep beyond ~2 fs numerically unstable; `all-bonds` (or an
  equivalent heavy-atom constraint scheme) is required for a longer
  timestep. Refused, not silently transcribed.
* **Type B (user's declared protocol -> preserve).** Temperature,
  pressure, timestep (when internally consistent), production length --
  transcribed as declared, never second-guessed, recorded with
  authority "the user's declared scientific protocol", reusing
  `effective_configuration`'s existing plain-dict provenance shape
  (`workflow_config.py`) rather than inventing new provenance
  vocabulary (DD-063C's explicit decision).
* **Type C (supported, field-level-consensus limitation -> disclose,
  citation-gated at the rule level).** The Berendsen thermostat/
  barostat used in the PRODUCTION stage specifically (equilibration
  stages are a different, uncontroversial use) is well-documented to
  not sample the correct canonical/isothermal-isobaric ensemble.
  Citation (on the rule, not per-instance, per DD-063C):
  Basconi, J.E.; Shirts, M.R. "Effects of Temperature Control
  Algorithms on Transport Properties and Kinetics in Molecular
  Dynamics Simulations." J. Chem. Theory Comput. 2013, 9, 2887-2899.
  Disclosed, never worded as "Dock2MD discourages Berendsen" (DD-063A's
  own no-authority-over-scientific-validity invariant).
* **Type D (outside Dock2MD's declared scope -> refuse).** A
  semi-isotropic, surface-tension, or anisotropic pressure-coupling
  type is a membrane-simulation concept -- outside Dock2MD's declared
  scope (DD-063A: protein + small-molecule ligand + explicit solvent +
  standard ions only, no membranes). Refused with scope-boundary
  authority, not a scientific-validity judgment about membrane
  simulations themselves.

Force-field-family-derived settings (DD-063C item (b): "Dock2MD-
authored, force-field-family-derived consistency settings") are read
directly from `force_field_policy.py`'s existing table -- extended
there for this purpose (DD-066), not duplicated into a second table,
per DD-063E's own explicit instruction ("force_field_policy.py from
PreparationEngine -- same table").

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

from dataclasses import dataclass
from enum import Enum
from typing import Any, Optional

from .exceptions import ExecutionPolicyError
from .force_field_policy import ForceFieldPolicy, get_receptor_policy
from .preparation_engine import PreparedSystem

_BERENDSEN_CITATION = (
    "Basconi, J.E.; Shirts, M.R. \"Effects of Temperature Control "
    "Algorithms on Transport Properties and Kinetics in Molecular "
    "Dynamics Simulations.\" J. Chem. Theory Comput. 2013, 9, 2887-2899."
)

_MEMBRANE_PCOUPLTYPES = frozenset({"semiisotropic", "surface-tension", "anisotropic"})

_STAGES = ("em", "nvt", "npt", "production")


class ValidationType(Enum):
    """DD-063C's four-type validation taxonomy, unchanged from the frozen design."""

    A = "A"  # internally inconsistent within supported science -> refuse
    B = "B"  # user's declared scientific protocol -> preserve
    C = "C"  # published, field-level-consensus limitation -> disclose
    D = "D"  # outside Dock2MD's declared scientific scope -> refuse


class ValidationAuthority(Enum):
    """
    Structural authority attribution (DD-063C) -- every `ValidationOutcome`
    carries one of these, never left implicit in wording alone.
    """

    DOCK2MD_CONSISTENCY_RULE = "dock2md_consistency_rule"       # Type A
    USER_DECLARED_PROTOCOL = "user_declared_protocol"           # Type B
    PUBLISHED_SCIENTIFIC_CONSENSUS = "published_scientific_consensus"  # Type C
    DOCK2MD_DECLARED_SCOPE_BOUNDARY = "dock2md_declared_scope_boundary"  # Type D


@dataclass(frozen=True, slots=True)
class ValidationOutcome:
    """
    One real validation decision. `citation` is REQUIRED for Type C
    (DD-063C's rule-level citation gate -- "no citable, stable,
    field-level-consensus source, no Type C classification") and
    forbidden for the other three types, enforced structurally in
    `__post_init__` rather than left as a documentation convention --
    the same "unconstructable until valid" discipline `DockingBox`
    already uses.
    """

    validation_type: ValidationType
    authority: ValidationAuthority
    stage: str
    field_name: str
    message: str
    citation: Optional[str] = None

    def __post_init__(self) -> None:
        if self.validation_type is ValidationType.C and not self.citation:
            raise ExecutionPolicyError(
                f"Type C validation outcome for '{self.field_name}' at stage "
                f"'{self.stage}' has no citation -- DD-063C's rule-level "
                "citation gate requires one; falls back to Type B if none "
                "exists.",
            )
        if self.validation_type is not ValidationType.C and self.citation:
            raise ExecutionPolicyError(
                f"Only Type C outcomes carry a citation; "
                f"'{self.field_name}' at stage '{self.stage}' is Type "
                f"{self.validation_type.value}.",
            )


@dataclass(frozen=True, slots=True)
class EMProtocol:
    """Energy minimization is not an MD integrator step (DD-063C) -- no thermostat/barostat/timestep concept applies."""

    em_nsteps: int
    # DD-138: the convergence CRITERION, alongside the step ceiling that
    # was already here. Exposing the ceiling without the target was the
    # asymmetry the reporting audit flagged -- `emtol` is what a Methods
    # section actually states about minimization.
    emtol: float = 1000.0
    # DD-138: the user's explicit cutoff override, or `None` for "use
    # this force field's own value". Deliberately NOT named `cutoff_nm`:
    # DD-080's engine-neutrality test forbids force-field-DERIVED values
    # on this object, and that rule is intact -- what lives here is
    # user intent (a distance in nm, meaningful to any MD engine),
    # while the derived default stays in `ForceFieldPolicy` where
    # `mdp_generator` looks it up fresh.
    cutoff_override_nm: Optional[float] = None


@dataclass(frozen=True, slots=True)
class MDStageProtocol:
    """
    One integrator stage's (nvt/npt/production) engine-independent
    protocol values (DD-080's vocabulary table, "Intent" rows only).
    `seed=None` is the neutral form of "randomize" -- DD-063B Invariant
    4 already establishes GROMACS's own `-1` as that engine's realization
    of this concept, not a portable value in its own right, so no
    GROMACS-specific sentinel is stored here. `pressure_bar` is `None`
    for `nvt` (no barostat at that stage); `stage_length_ps` is `None`
    for `production` (which uses `production_length_ns` instead, kept
    separate rather than unit-converted to avoid introducing a
    conversion this refactor has no scientific reason to add).
    """

    timestep_fs: float
    constraints: str
    temperature_k: float
    seed: Optional[int]
    pressure_bar: Optional[float] = None
    stage_length_ps: Optional[float] = None
    production_length_ns: Optional[float] = None
    trajectory_interval_ps: Optional[float] = None
    # DD-138: coupling constants and output frequency. Engine-neutral
    # intent (a coupling time and an output interval are concepts any
    # MD engine has), so they belong here rather than on the GROMACS
    # realization -- the DD-080 test that forbids GROMACS-specific
    # fields on this object still passes unchanged.
    # `tau_p_ps`/`compressibility_bar` are `None` at `nvt` for the same
    # reason `pressure_bar` is: there is no barostat at that stage.
    tau_t_ps: float = 0.1
    tau_p_ps: Optional[float] = None
    compressibility_bar: Optional[float] = None
    energy_output_interval_ps: Optional[float] = None
    # DD-138: see `EMProtocol.cutoff_override_nm` -- same field, same
    # reason, carried per stage so every stage resolves identically.
    cutoff_override_nm: Optional[float] = None


@dataclass(frozen=True, slots=True)
class ExecutionPlan:
    """
    DD-080: engine-independent by construction -- every field here is
    an "Intent" row from DD-080's own frozen vocabulary table, never a
    backend-specific realization value. No GROMACS- or OpenMM-specific
    field belongs on this class, ever (per explicit project-owner
    review of this refactor); a future second backend composes its own
    realization object alongside this one (see `GromacsExecutionPlan`
    below for the GROMACS case) rather than this class growing a new
    field per backend.

    `force_field_family` travels with the plan so each backend's own
    realization step can look up its own derived, non-bonded treatment
    (DD-080: "Derived, not vocabulary") without `ExecutionPlan` itself
    pre-computing engine-specific values for it.
    """

    force_field_family: str
    em: EMProtocol
    nvt: MDStageProtocol
    npt: MDStageProtocol
    production: MDStageProtocol
    validation_outcomes: tuple[ValidationOutcome, ...]
    stage_progression_criteria: dict[str, dict[str, Any]]


@dataclass(frozen=True, slots=True)
class GromacsCouplingRealization:
    """
    GROMACS's own realization of thermostat/barostat algorithm identity
    -- DD-080 classifies this Realization, not vocabulary ("algorithms
    differ, no forced 1:1 mapping"), so it deliberately does not live on
    `ExecutionPlan`. Validated by the same `ScientificValidator`
    gatekeeper as everything else (DD-063C Type A/C/D, unchanged) --
    GROMACS is Dock2MD's only real backend today, so that validation
    stays centralized in `ExecutionPolicy`; a second backend earns its
    own realization object and, per DD-080's own deferred Non-goal, its
    own validation call, not a shared one, once it actually exists.
    `pcoupltype` is deliberately absent here -- today's declared scope
    (DD-063A) accepts only `isotropic`, so it carries no realization
    choice worth storing; GROMACS's own translator hardcodes it.
    """

    per_stage: dict[str, dict[str, str]]  # stage -> {"tcoupl": ..., "pcoupl": ...} (only the keys that apply to that stage)


@dataclass(frozen=True, slots=True)
class GromacsExecutionPlan:
    """
    Composition, not embedding (project-owner review of this refactor):
    keeps `ExecutionPlan` permanently backend-neutral. A future
    `OpenMMExecutionPlan` would compose the same `ExecutionPlan` with
    its own, unrelated realization object -- `ExecutionPlan` itself
    never gains a new field when a new backend appears.
    """

    plan: ExecutionPlan
    coupling: GromacsCouplingRealization


def _validate_timestep_constraints(
    stage: str, timestep_fs: float, constraints: str,
) -> ValidationOutcome:
    """DD-063C's own named Type A example, implemented directly."""

    if timestep_fs > 2.0 and constraints != "all-bonds":
        raise ExecutionPolicyError(
            f"Type A refusal at stage '{stage}': timestep={timestep_fs}fs "
            f"paired with constraints={constraints!r} is an internally "
            "inconsistent, coupled declaration -- a timestep beyond ~2fs "
            "requires constraints='all-bonds' (h-bonds-only constraints do "
            "not remove the heavy-atom bond vibrations that make a longer "
            "timestep numerically unstable). Not transcribed.",
        )
    return ValidationOutcome(
        validation_type=ValidationType.B,
        authority=ValidationAuthority.USER_DECLARED_PROTOCOL,
        stage=stage, field_name="timestep_fs/constraints",
        message=f"timestep={timestep_fs}fs, constraints={constraints!r}: internally consistent.",
    )


def _validate_seed(stage: str, seed: float) -> ValidationOutcome:
    """
    GROMACS's `gen-seed` is integer-valued -- a fractional seed has no
    meaning as a random-number-generator seed, so it is refused here
    (Type A) rather than silently truncated, matching this project's
    no-silent-coercion discipline (DD-045, extended to this field).
    """

    if seed != int(seed):
        raise ExecutionPolicyError(
            f"Type A refusal at stage '{stage}': seed={seed!r} is not an "
            "integer -- a stochastic seed has no fractional meaning. Not "
            "transcribed.",
        )
    return ValidationOutcome(
        validation_type=ValidationType.B,
        authority=ValidationAuthority.USER_DECLARED_PROTOCOL,
        stage=stage, field_name="seed",
        message=f"seed={int(seed)}: preserved as declared.",
    )


def _validate_pcoupltype(stage: str, pcoupltype: str) -> ValidationOutcome:
    """DD-063A's declared scope boundary: no membrane simulations."""

    if pcoupltype in _MEMBRANE_PCOUPLTYPES:
        raise ExecutionPolicyError(
            f"Type D refusal at stage '{stage}': pcoupltype={pcoupltype!r} "
            "is a membrane-simulation concept, outside Dock2MD's declared "
            "scientific scope (DD-063A: protein + small-molecule ligand + "
            "explicit solvent + standard ions only). This is a capability-"
            "boundary refusal, not a scientific-validity judgment about "
            "membrane simulations themselves.",
        )
    return ValidationOutcome(
        validation_type=ValidationType.B,
        authority=ValidationAuthority.USER_DECLARED_PROTOCOL,
        stage=stage, field_name="pcoupltype",
        message=f"pcoupltype={pcoupltype!r}: within declared scope.",
    )


def _validate_thermostat_barostat(stage: str, coupling_name: str, method: str) -> ValidationOutcome:
    """
    Type C for Berendsen in the production stage specifically --
    equilibration stages are a real, uncontroversial use of Berendsen
    (ensemble correctness matters far less while still relaxing the
    system toward target conditions), so this check is deliberately
    stage-scoped, not a blanket rule against Berendsen anywhere.
    """

    if stage == "production" and method.lower() == "berendsen":
        return ValidationOutcome(
            validation_type=ValidationType.C,
            authority=ValidationAuthority.PUBLISHED_SCIENTIFIC_CONSENSUS,
            stage=stage, field_name=coupling_name,
            message=(
                f"{coupling_name}='berendsen' in the production stage is "
                "well-documented not to sample the correct canonical/"
                "isothermal-isobaric ensemble."
            ),
            citation=_BERENDSEN_CITATION,
        )
    return ValidationOutcome(
        validation_type=ValidationType.B,
        authority=ValidationAuthority.USER_DECLARED_PROTOCOL,
        stage=stage, field_name=coupling_name,
        message=f"{coupling_name}={method!r}: preserved as declared.",
    )


class ScientificValidator:
    """
    Applies DD-063C's taxonomy to one stage's proposed settings.
    Raises `ExecutionPolicyError` immediately on the first Type A/D
    refusal encountered (never partially validates then silently
    proceeds); returns the real Type B/C outcomes otherwise.
    """

    def validate_stage(
        self, stage: str, settings: dict[str, Any], engine: str = "gromacs",
    ) -> list[ValidationOutcome]:
        """
        `engine` is "gromacs" unless the caller is building the plan of an OpenMM run (DD-322). OpenMM
        reads none of `pcoupltype`, `tcoupl` and `pcoupl`: it thermostats with a Langevin integrator and
        couples pressure with an isotropic Monte Carlo barostat. A "preserved as declared" outcome for
        them would state a protocol the run did not use, so none is produced; what OpenMM did use is
        recorded with the run (`md_stage.execution["realization"]`), not as a validation outcome,
        because the DD-063C taxonomy has no type for "the engine realised this differently".
        """

        outcomes: list[ValidationOutcome] = []
        gromacs_coupling = engine != "openmm"

        if "timestep_fs" in settings and "constraints" in settings:
            outcomes.append(_validate_timestep_constraints(
                stage, settings["timestep_fs"], settings["constraints"],
            ))

        if "pcoupltype" in settings:
            # The membrane refusal (Type D) holds whatever the engine, for a config that did not come
            # through the loader; only the "within declared scope" outcome is an OpenMM non-statement.
            outcome = _validate_pcoupltype(stage, settings["pcoupltype"])
            if gromacs_coupling:
                outcomes.append(outcome)

        if gromacs_coupling and "tcoupl" in settings:
            outcomes.append(_validate_thermostat_barostat(stage, "tcoupl", settings["tcoupl"]))
        if gromacs_coupling and "pcoupl" in settings:
            outcomes.append(_validate_thermostat_barostat(stage, "pcoupl", settings["pcoupl"]))

        for key in ("temperature_k", "pressure_bar", "production_length_ns", "trajectory_interval_ps"):
            if key in settings:
                outcomes.append(ValidationOutcome(
                    validation_type=ValidationType.B,
                    authority=ValidationAuthority.USER_DECLARED_PROTOCOL,
                    stage=stage, field_name=key,
                    message=f"{key}={settings[key]}: preserved as declared.",
                ))

        if "seed" in settings:
            outcomes.append(_validate_seed(stage, settings["seed"]))

        return outcomes


#
# Real, near-universal default (DD-063C: "near-universal criteria safe
# to freeze with a documented default -- EM/Fmax convergence is
# essentially field-universal practice").
#
_DEFAULT_EM_FMAX_THRESHOLD = 1000.0  # kJ/mol/nm, standard GROMACS EM convergence target


def _stage_progression_criteria(protocol: dict[str, Any]) -> dict[str, dict[str, Any]]:
    """
    DD-063C item (3): EM/Fmax convergence is frozen with a documented
    default (near-universal practice); NPT/production readiness stays
    simple/time-based rather than a pretended-universal statistical
    gate (no crisp, stable literature consensus exists on a single
    correct RMSD-plateau/density-stabilization threshold -- the same
    finding DD-063C already made explicitly).
    """

    return {
        "em": {"criterion": "fmax_convergence", "fmax_threshold": _DEFAULT_EM_FMAX_THRESHOLD},
        "nvt": {"criterion": "time_based", "duration_ps": protocol.get("nvt_length_ps", 100.0)},
        "npt": {"criterion": "time_based", "duration_ps": protocol.get("npt_length_ps", 100.0)},
        "production": {"criterion": "time_based", "duration_ns": protocol.get("production_length_ns", 10.0)},
    }


class ExecutionPolicy:
    """
    Orchestrates `ScientificValidator` across all four stages and
    builds the resulting `ExecutionPlan`. Never invokes GROMACS --
    every value here is either transcribed user judgment, a real,
    force-field-family-derived table lookup, or a validation decision;
    no subprocess call exists in this class.
    """

    def build_plan(
        self, prepared_system: PreparedSystem, protocol: dict[str, Any], engine: str = "gromacs",
    ) -> ExecutionPlan:
        """
        Returns the engine-neutral `ExecutionPlan` (DD-080) -- no
        GROMACS-specific value (thermostat/barostat algorithm identity,
        derived non-bonded treatment) is included. GROMACS-bound
        callers want `build_gromacs_plan` instead, which also validates
        and attaches the GROMACS-specific realization companion.
        """

        per_stage_settings, all_outcomes = self._validate_all_stages(prepared_system, protocol, engine)

        return ExecutionPlan(
            force_field_family=prepared_system.force_field_family,
            em=EMProtocol(
                em_nsteps=int(per_stage_settings["em"]["em_nsteps"]),
                emtol=float(per_stage_settings["em"]["emtol"]),
                cutoff_override_nm=per_stage_settings["em"].get("cutoff_override_nm"),
            ),
            nvt=self._mdstage_protocol(per_stage_settings["nvt"], length_key="nvt_length_ps"),
            npt=self._mdstage_protocol(per_stage_settings["npt"], length_key="npt_length_ps"),
            production=self._mdstage_protocol(per_stage_settings["production"], length_key=None),
            validation_outcomes=tuple(all_outcomes),
            stage_progression_criteria=_stage_progression_criteria(protocol),
        )

    def build_gromacs_coupling(
        self, prepared_system: PreparedSystem, protocol: dict[str, Any],
    ) -> GromacsCouplingRealization:
        """
        GROMACS's own realization of thermostat/barostat algorithm
        identity, validated the same way `build_plan` validates
        everything else (Type A/D refusals still raised here; Type B/C
        outcomes are not re-recorded -- `build_plan`'s own call already
        captured this run's full audit trail).
        """

        per_stage_settings, _ = self._validate_all_stages(prepared_system, protocol)
        per_stage: dict[str, dict[str, str]] = {}
        for stage in _STAGES:
            settings = per_stage_settings[stage]
            coupling = {k: settings[k] for k in ("tcoupl", "pcoupl") if k in settings}
            if coupling:
                per_stage[stage] = coupling
        return GromacsCouplingRealization(per_stage=per_stage)

    def build_gromacs_plan(
        self, prepared_system: PreparedSystem, protocol: dict[str, Any],
    ) -> GromacsExecutionPlan:
        """Convenience for GROMACS-bound callers: the neutral plan plus its GROMACS realization companion, in one call."""

        return GromacsExecutionPlan(
            plan=self.build_plan(prepared_system, protocol),
            coupling=self.build_gromacs_coupling(prepared_system, protocol),
        )

    def _validate_all_stages(
        self, prepared_system: PreparedSystem, protocol: dict[str, Any], engine: str = "gromacs",
    ) -> tuple[dict[str, dict[str, Any]], list[ValidationOutcome]]:
        # `require_ff_dir=False`: ExecutionPolicy only ever needs the
        # non-bonded-treatment fields from the policy table -- it never
        # invokes pdb2gmx and never touches the real filesystem
        # location of a local force-field directory (that is
        # PreparationEngine's exclusive concern).
        ff_policy = get_receptor_policy(
            prepared_system.force_field_family, require_ff_dir=False,
        )

        per_stage_settings: dict[str, dict[str, Any]] = {}
        all_outcomes: list[ValidationOutcome] = []
        validator = ScientificValidator()

        for stage in _STAGES:
            settings = self._stage_settings(stage, protocol, ff_policy)
            outcomes = validator.validate_stage(stage, settings, engine)
            all_outcomes.extend(outcomes)
            per_stage_settings[stage] = settings

        return per_stage_settings, all_outcomes

    @staticmethod
    def _mdstage_protocol(settings: dict[str, Any], *, length_key: Optional[str]) -> MDStageProtocol:
        raw_seed = settings.get("seed")
        seed = None if raw_seed is None or int(raw_seed) == -1 else int(raw_seed)
        return MDStageProtocol(
            timestep_fs=settings["timestep_fs"],
            constraints=settings["constraints"],
            temperature_k=settings["temperature_k"],
            seed=seed,
            pressure_bar=settings.get("pressure_bar"),
            stage_length_ps=settings.get(length_key) if length_key else None,
            production_length_ns=settings.get("production_length_ns"),
            trajectory_interval_ps=settings.get("trajectory_interval_ps"),
            tau_t_ps=settings["tau_t_ps"],
            tau_p_ps=settings.get("tau_p_ps"),
            compressibility_bar=settings.get("compressibility_bar"),
            energy_output_interval_ps=settings.get("energy_output_interval_ps"),
            cutoff_override_nm=settings.get("cutoff_override_nm"),
        )

    @staticmethod
    def _stage_settings(
        stage: str, protocol: dict[str, Any], ff_policy: ForceFieldPolicy,
    ) -> dict[str, Any]:
        """
        Real, per-stage settings -- (a) transcribed user judgment where
        the stage uses it, (b) the force-field-family policy's own
        non-bonded treatment (never re-derived per stage), (c) never a
        GROMACS late-stage preprocessing decision (DD-063C item (c)).
        EM deliberately carries no thermostat/barostat/timestep-
        coupling settings -- energy minimization is not an MD
        integrator step, so DD-063C's Type A timestep/constraints check
        does not apply to it (no `timestep_fs`/`constraints` key is
        added), matching `ScientificValidator.validate_stage`'s own
        conditional checks precisely (a key that is absent is never
        validated, never silently defaulted).
        """

        # DD-138: the six advanced overrides. Every default below is the
        # value that was previously hardcoded, so an omitted `advanced:`
        # block reproduces prior behaviour exactly -- asserted directly
        # in the tests rather than assumed from reading this code.
        advanced = protocol.get("advanced") or {}

        common = {
            "vdw_modifier": ff_policy.vdw_modifier,
            "dispersion_correction": ff_policy.dispersion_correction,
            # DD-136: the non-bonded cutoff is force-field-derived...
            # DD-138: ...unless the scientist overrides it deliberately,
            # which is the one advanced key that shadows a
            # `ForceFieldPolicy` value rather than a bare constant. The
            # override is offered because matching a specific published
            # protocol is a real need; the DEFAULT stays force-field-
            # derived, so nobody has to know the right number to get it.
            "cutoff_nm": advanced.get("cutoff_nm", ff_policy.cutoff_nm),
        }
        # Present ONLY when the scientist declared it. Its presence is
        # what tells the provenance split that this run's cutoff was a
        # user choice rather than a force-field default -- without it,
        # `cutoff_nm` matches a `ForceFieldPolicy` field name and would
        # be attributed to Dock2MD even when the user set it.
        if "cutoff_nm" in advanced:
            common["cutoff_override_nm"] = advanced["cutoff_nm"]
        if ff_policy.rvdw_switch_nm is not None:
            common["rvdw_switch_nm"] = ff_policy.rvdw_switch_nm

        if stage == "em":
            return {
                **common,
                "em_nsteps": protocol.get("em_nsteps", 50000),
                "emtol": advanced.get("emtol_kj_mol_nm", 1000.0),
            }

        settings = {
            **common,
            "timestep_fs": protocol.get("timestep_fs", 2.0),
            "constraints": protocol.get("constraints", "h-bonds"),
            "temperature_k": protocol.get("temperature_k", 300.0),
            "tcoupl": protocol.get("tcoupl", "v-rescale"),
            # DD-063B Invariant 4: -1 is GROMACS's own "randomize per
            # run" sentinel and its documented default, so an
            # unspecified `protocol.seed` reproduces prior behavior
            # exactly. Only NVT's `gen-vel=yes` actually consumes this
            # (mdp_generator.py) -- carried on every MD stage's
            # settings uniformly so a declared seed is visible in every
            # stage's own generated .mdp, not just NVT's.
            "seed": protocol.get("seed", -1.0),
            # DD-138: 0.1 ps is the value the `.mdp` templates carried
            # as a literal before this key existed.
            "tau_t_ps": advanced.get("tau_t_ps", 0.1),
        }
        # DD-138: energy/log output frequency is the one advanced key
        # with NO default value here, deliberately. Dock2MD has never
        # written `nstenergy`/`nstlog`, so every run so far inherited
        # GROMACS's own defaults; inventing a Dock2MD default now would
        # change behaviour for every existing configuration, which this
        # entry is required not to do. Absent means absent.
        if "energy_output_interval_ps" in advanced:
            settings["energy_output_interval_ps"] = advanced["energy_output_interval_ps"]
        if stage in ("npt", "production"):
            settings["pressure_bar"] = protocol.get("pressure_bar", 1.0)
            settings["pcoupl"] = protocol.get("pcoupl", "c-rescale")
            settings["pcoupltype"] = protocol.get("pcoupltype", "isotropic")
            settings["tau_p_ps"] = advanced.get("tau_p_ps", 2.0)
            settings["compressibility_bar"] = advanced.get("compressibility_bar", 4.5e-5)
        if stage == "production":
            settings["production_length_ns"] = protocol.get("production_length_ns", 10.0)
            # DD-068: real, confirmed prerequisite gap found before any
            # AnalysisEngine code was written -- neither `nstxout-
            # compressed` nor any other trajectory-writing frequency was
            # ever configured, so no real .xtc trajectory was produced
            # by any DD-067 stage (confirmed directly: only EM's own
            # `.trr` existed, no MD-stage trajectory at all). Exactly
            # the worked user-intent-vs-derived example already given
            # for this project: "Trajectory interval: 10 ps" (user) ->
            # "nstxout-compressed: 5000" (derived) -- see
            # `mdp_generator.py` for the derivation.
            settings["trajectory_interval_ps"] = protocol.get("trajectory_interval_ps", 10.0)
        elif stage == "nvt":
            # Same source of truth `_stage_progression_criteria` reads
            # from -- caught before verification: an earlier version
            # let `mdp_generator.py` hardcode its own 100ps default
            # independently, which would have silently diverged from a
            # user-declared `nvt_length_ps` reflected everywhere else.
            settings["nvt_length_ps"] = protocol.get("nvt_length_ps", 100.0)
        elif stage == "npt":
            settings["npt_length_ps"] = protocol.get("npt_length_ps", 100.0)

        return settings

    #
    # Protocol v2 (DD-151/DD-157, authorized 2026-08-09 for the
    # controlled v1-vs-v2 experiment only -- NOT for v2 default
    # adoption). Every method below this line is additive: new methods
    # added alongside the v1 methods above without changing a single
    # line of them. The isolation is deliberate (user's explicit
    # architectural mandate) -- Protocol v1 is scientifically frozen
    # with archived evidence and frozen tests, and generalizing
    # `ExecutionPlan` into a variable-length stage list would touch
    # code v1's own frozen tests exercise. Some duplication between the
    # v1 and v2 code paths is accepted as the cost of that isolation.
    # The v2 dataclasses/constants these methods use are declared at
    # module level below this class.
    #

    def build_plan_v2(self, prepared_system: PreparedSystem, protocol: dict[str, Any]) -> "ExecutionPlanV2":
        if not prepared_system.has_ligand:
            raise ExecutionPolicyV2ScopeError(
                "Protocol v2 targets complex (docked/co-crystallized) systems "
                "only in this implementation -- apo restraint/gating semantics "
                "are not specified by DD-157 and are explicitly out of scope. "
                "This prepared_system has no ligand.",
            )

        per_stage_settings, all_outcomes = self._validate_all_stages_v2(prepared_system, protocol)

        release_windows = tuple(
            self._restrained_stage_protocol(per_stage_settings[f"restraint_release_w{i}"])
            for i in (1, 2, 3)
        )

        return ExecutionPlanV2(
            force_field_family=prepared_system.force_field_family,
            minimize=EMProtocolV2(
                em_nsteps=int(per_stage_settings["minimize"]["em_nsteps"]),
                emtol=float(per_stage_settings["minimize"]["emtol"]),
                cutoff_override_nm=per_stage_settings["minimize"].get("cutoff_override_nm"),
                force_constant_kj_mol_nm2=per_stage_settings["minimize"]["force_constant_kj_mol_nm2"],
                posres_lig=per_stage_settings["minimize"]["posres_lig"],
            ),
            solvent_relax=self._restrained_stage_protocol(per_stage_settings["solvent_relax"]),
            thermalize=self._restrained_stage_protocol(per_stage_settings["thermalize"]),
            density_relax=self._restrained_stage_protocol(per_stage_settings["density_relax"]),
            restraint_release=release_windows,
            production=self._mdstage_protocol(per_stage_settings["production_v2"], length_key=None),
            validation_outcomes=tuple(all_outcomes),
            stage_progression_criteria=_stage_progression_criteria_v2(protocol),
        )

    def build_gromacs_plan_v2(self, prepared_system: PreparedSystem, protocol: dict[str, Any]) -> "GromacsExecutionPlanV2":
        plan = self.build_plan_v2(prepared_system, protocol)
        per_stage_settings, _ = self._validate_all_stages_v2(prepared_system, protocol)
        per_stage: dict[str, dict[str, str]] = {}
        for stage in _STAGES_V2_CANONICAL:
            settings = per_stage_settings[stage]
            coupling = {k: settings[k] for k in ("tcoupl", "pcoupl") if k in settings}
            if coupling:
                per_stage[stage] = coupling
        return GromacsExecutionPlanV2(plan=plan, coupling=GromacsCouplingRealization(per_stage=per_stage))

    def _validate_all_stages_v2(
        self, prepared_system: PreparedSystem, protocol: dict[str, Any],
    ) -> tuple[dict[str, dict[str, Any]], list[ValidationOutcome]]:
        ff_policy = get_receptor_policy(prepared_system.force_field_family, require_ff_dir=False)

        per_stage_settings: dict[str, dict[str, Any]] = {}
        all_outcomes: list[ValidationOutcome] = []
        validator = ScientificValidator()

        for stage in _STAGES_V2_CANONICAL:
            settings = self._stage_settings_v2(stage, protocol, ff_policy)
            outcomes = validator.validate_stage(stage, settings)
            all_outcomes.extend(outcomes)
            per_stage_settings[stage] = settings

        return per_stage_settings, all_outcomes

    @staticmethod
    def _restrained_stage_protocol(settings: dict[str, Any]) -> "RestrainedStageProtocol":
        raw_seed = settings.get("seed")
        seed = None if raw_seed is None or int(raw_seed) == -1 else int(raw_seed)
        return RestrainedStageProtocol(
            timestep_fs=settings["timestep_fs"],
            constraints=settings["constraints"],
            temperature_k=settings["temperature_k"],
            seed=seed,
            pressure_bar=settings.get("pressure_bar"),
            stage_length_ps=settings.get("stage_length_ps"),
            trajectory_interval_ps=settings.get("trajectory_interval_ps"),
            tau_t_ps=settings["tau_t_ps"],
            tau_p_ps=settings.get("tau_p_ps"),
            compressibility_bar=settings.get("compressibility_bar"),
            energy_output_interval_ps=settings.get("energy_output_interval_ps"),
            cutoff_override_nm=settings.get("cutoff_override_nm"),
            force_constant_kj_mol_nm2=settings["force_constant_kj_mol_nm2"],
            posres_lig=settings["posres_lig"],
        )

    @staticmethod
    def _stage_settings_v2(stage: str, protocol: dict[str, Any], ff_policy: ForceFieldPolicy) -> dict[str, Any]:
        """
        v2's per-stage settings, built the same way v1's `_stage_settings`
        is (transcribed user judgment + force-field-derived non-bonded
        treatment), extended with the DD-157 restraint ladder. Reuses
        `protocol`'s existing top-level keys for everything v1 already
        reads (temperature/timestep/constraints/etc.); v2-only knobs
        (opening force constant, release ladder, RMSD tolerance) come
        from the isolated `protocol["v2"]` sub-block only.
        """

        advanced = protocol.get("advanced") or {}
        v2 = protocol.get("v2") or {}

        opening_k = v2.get("opening_force_constant_kj_mol_nm2", _V2_DEFAULT_OPENING_K_KJ_MOL_NM2)
        ladder = tuple(v2.get("restraint_release_ks", _V2_DEFAULT_RELEASE_LADDER_KJ_MOL_NM2))

        common = {
            "vdw_modifier": ff_policy.vdw_modifier,
            "dispersion_correction": ff_policy.dispersion_correction,
            "cutoff_nm": advanced.get("cutoff_nm", ff_policy.cutoff_nm),
        }
        if "cutoff_nm" in advanced:
            common["cutoff_override_nm"] = advanced["cutoff_nm"]
        if ff_policy.rvdw_switch_nm is not None:
            common["rvdw_switch_nm"] = ff_policy.rvdw_switch_nm

        if stage == "minimize":
            return {
                **common,
                "em_nsteps": protocol.get("em_nsteps", 50000),
                "emtol": advanced.get("emtol_kj_mol_nm", 1000.0),
                "force_constant_kj_mol_nm2": opening_k,
                "posres_lig": True,
            }

        settings = {
            **common,
            "timestep_fs": protocol.get("timestep_fs", 2.0),
            "constraints": protocol.get("constraints", "h-bonds"),
            "temperature_k": protocol.get("temperature_k", 300.0),
            "tcoupl": protocol.get("tcoupl", "v-rescale"),
            "seed": protocol.get("seed", -1.0),
            "tau_t_ps": advanced.get("tau_t_ps", 0.1),
            "posres_lig": True,
        }
        if "energy_output_interval_ps" in advanced:
            settings["energy_output_interval_ps"] = advanced["energy_output_interval_ps"]

        if stage in ("density_relax", "restraint_release_w1", "restraint_release_w2", "restraint_release_w3", "production_v2"):
            settings["pressure_bar"] = protocol.get("pressure_bar", 1.0)
            settings["pcoupl"] = protocol.get("pcoupl", "c-rescale")
            settings["pcoupltype"] = protocol.get("pcoupltype", "isotropic")
            settings["tau_p_ps"] = advanced.get("tau_p_ps", 2.0)
            settings["compressibility_bar"] = advanced.get("compressibility_bar", 4.5e-5)

        if stage == "solvent_relax":
            settings["stage_length_ps"] = v2.get("solvent_relax_length_ps", 250.0)
            settings["force_constant_kj_mol_nm2"] = opening_k
        elif stage == "thermalize":
            settings["stage_length_ps"] = v2.get("thermalize_length_ps", 250.0)
            settings["force_constant_kj_mol_nm2"] = opening_k
        elif stage == "density_relax":
            settings["stage_length_ps"] = v2.get("density_relax_length_ps", 500.0)
            settings["force_constant_kj_mol_nm2"] = opening_k
        elif stage == "restraint_release_w1":
            settings["stage_length_ps"] = v2.get("restraint_release_window_ps", 200.0)
            settings["force_constant_kj_mol_nm2"] = ladder[0]
        elif stage == "restraint_release_w2":
            settings["stage_length_ps"] = v2.get("restraint_release_window_ps", 200.0)
            settings["force_constant_kj_mol_nm2"] = ladder[1]
        elif stage == "restraint_release_w3":
            # DD-157 §5: "W3: k=0 (free -- posre files written empty,
            # define retained, so inclusion is a no-op)". `define` stays
            # constant `-DPOSRES -DPOSRES_LIG` through stages 0-4 even
            # at k=0 -- posres_lig stays True here (the shared default
            # set above), only `production` drops it.
            settings["stage_length_ps"] = v2.get("restraint_release_window_ps", 200.0)
            settings["force_constant_kj_mol_nm2"] = ladder[2]
        elif stage == "production_v2":
            settings["production_length_ns"] = protocol.get("production_length_ns", 10.0)
            settings["trajectory_interval_ps"] = protocol.get("trajectory_interval_ps", 10.0)
            settings["force_constant_kj_mol_nm2"] = 0.0
            settings["posres_lig"] = False

        return settings


#
# Protocol v2 dataclasses and constants (module level -- referenced by
# the `ExecutionPolicy` v2 methods above; Python resolves these names
# at call time, so declaring them after the class that uses them is
# fine, and keeps this new material visually separate from v1's own
# classes above). Six scientific stages, eight actual grompp/mdrun
# invocations (the `restraint_release` ladder is three separate
# windows, each its own .tpr): minimize -> solvent_relax -> thermalize
# -> density_relax -> restraint_release (w1/w2/w3) -> production. v2
# targets complex (docked/co-crystallized) systems only in this
# implementation -- apo restraint/gating semantics are undocumented in
# DD-157 and are explicitly out of scope (see `build_plan_v2`'s scope
# refusal above), not guessed.
#

# DD-153's "protocol version lives in the type, not silently in
# parameters" -- realized literally here, not just as naming
# philosophy. The last stage is named `production_v2`, never bare
# `production`: a real check (this implementation's own test suite)
# found that reusing the literal name `production` would make v2's own
# unrestrained, v1-shaped production stage write a file
# (`production.mdp`) that v1's COMPLETELY UNMODIFIED
# `protocol_identity.py` would find, read, and -- because v2's
# production stage is deliberately byte-identical to v1's for the same
# declared protocol, and that module tolerates other stages being
# absent -- certify as `PROTOCOL_V1_VERIFIED`. A silent v1
# false-positive on a v2 run, the exact failure DD-153 exists to
# prevent. Renaming the stage identity removes the collision at its
# root: v2 never writes a file literally named `production.mdp` at
# all, so no v1 lookup can ever find one.
_STAGES_V2_CANONICAL = (
    "minimize",
    "solvent_relax",
    "thermalize",
    "density_relax",
    "restraint_release_w1",
    "restraint_release_w2",
    "restraint_release_w3",
    "production_v2",
)

# DD-157's documented cost-fallback (merges solvent_relax+thermalize into
# one NVT stage doing both jobs). Representable, never referenced by any
# default path -- selecting it is an explicit `protocol.v2.stage_sequence`
# config choice (`md_workflow_config.py`), never silently chosen here.
_STAGES_V2_FALLBACK_5 = (
    "minimize",
    "solvent_relax_thermalize",
    "density_relax",
    "restraint_release_w1",
    "restraint_release_w2",
    "restraint_release_w3",
    "production_v2",
)

# Opening backbone/ligand heavy-atom restraint strength (~1000 kJ/mol/nm^2,
# matching CHARMM-GUI/GROMACS restrained-equilibration consensus), followed
# by a gradual low-k release tail (400 -> 100 -> 0 kJ/mol/nm^2).
_V2_DEFAULT_OPENING_K_KJ_MOL_NM2 = 1000.0
_V2_DEFAULT_RELEASE_LADDER_KJ_MOL_NM2 = (400.0, 100.0, 0.0)
_V2_DEFAULT_RMSD_TOLERANCE_NM = (0.2, 0.3)


@dataclass(frozen=True, slots=True)
class RestraintWindow:
    """One restraint-release sub-window (DD-157 §5): a named force
    constant plus the ligand heavy-atom RMSD tolerance that gates it.
    A window outside tolerance "holds and flags" rather than raising --
    DD-157's own language, distinct from a Type A refusal."""

    name: str
    force_constant_kj_mol_nm2: float
    rmsd_tolerance_nm: tuple[float, float]


@dataclass(frozen=True, slots=True)
class RestrainedStageProtocol:
    """
    A restrained v2 stage's engine-neutral settings. Deliberately a
    separate dataclass from `MDStageProtocol`, not that class with
    optional restraint fields bolted on -- the isolation mandate is
    parallel structures, not a shared class with v2-only optionals.
    """

    timestep_fs: float
    constraints: str
    temperature_k: float
    seed: Optional[int]
    pressure_bar: Optional[float] = None
    stage_length_ps: Optional[float] = None
    trajectory_interval_ps: Optional[float] = None
    tau_t_ps: float = 0.1
    tau_p_ps: Optional[float] = None
    compressibility_bar: Optional[float] = None
    energy_output_interval_ps: Optional[float] = None
    cutoff_override_nm: Optional[float] = None
    force_constant_kj_mol_nm2: float = 0.0
    posres_lig: bool = True


@dataclass(frozen=True, slots=True)
class EMProtocolV2:
    """v2's minimize stage: `EMProtocol`'s fields plus the opening restraint."""

    em_nsteps: int
    emtol: float = 1000.0
    cutoff_override_nm: Optional[float] = None
    force_constant_kj_mol_nm2: float = _V2_DEFAULT_OPENING_K_KJ_MOL_NM2
    posres_lig: bool = True


@dataclass(frozen=True, slots=True)
class ExecutionPlanV2:
    """
    v2's engine-neutral plan. `restraint_release` is a 3-tuple field
    (one `RestrainedStageProtocol` per window), not three named fields,
    so the DD-157 open 5-vs-6-stage decision stays representable
    without reshaping this dataclass. `production` reuses v1's own
    `MDStageProtocol` unchanged -- production is unrestrained and
    identical in shape to v1's production stage.
    """

    force_field_family: str
    minimize: EMProtocolV2
    solvent_relax: RestrainedStageProtocol
    thermalize: RestrainedStageProtocol
    density_relax: RestrainedStageProtocol
    restraint_release: tuple[RestrainedStageProtocol, ...]
    production: MDStageProtocol
    validation_outcomes: tuple[ValidationOutcome, ...]
    stage_progression_criteria: dict[str, dict[str, Any]]


@dataclass(frozen=True, slots=True)
class GromacsExecutionPlanV2:
    """Composes `ExecutionPlanV2` with v1's own `GromacsCouplingRealization`
    unchanged -- that class's `per_stage: dict[str, dict[str, str]]` shape
    is already stage-name-keyed and works unmodified for v2 stage names."""

    plan: ExecutionPlanV2
    coupling: GromacsCouplingRealization


class ExecutionPolicyV2ScopeError(ExecutionPolicyError):
    """Raised when a v2 plan is requested outside this implementation's
    declared scope (apo systems -- see module docstring above)."""


def _stage_progression_criteria_v2(protocol: dict[str, Any]) -> dict[str, dict[str, Any]]:
    v2 = protocol.get("v2") or {}
    ladder = tuple(v2.get("restraint_release_ks", _V2_DEFAULT_RELEASE_LADDER_KJ_MOL_NM2))
    tolerance = tuple(v2.get("rmsd_tolerance_nm", _V2_DEFAULT_RMSD_TOLERANCE_NM))
    return {
        "minimize": {"criterion": "fmax_convergence", "fmax_threshold": _DEFAULT_EM_FMAX_THRESHOLD},
        "solvent_relax": {"criterion": "density_plateau"},
        "thermalize": {"criterion": "temperature_plateau"},
        "density_relax": {"criterion": "density_at_target"},
        "restraint_release_w1": {"criterion": "rmsd_gate", "force_constant_kj_mol_nm2": ladder[0], "rmsd_tolerance_nm": tolerance},
        "restraint_release_w2": {"criterion": "rmsd_gate", "force_constant_kj_mol_nm2": ladder[1], "rmsd_tolerance_nm": tolerance},
        "restraint_release_w3": {"criterion": "rmsd_gate", "force_constant_kj_mol_nm2": ladder[2], "rmsd_tolerance_nm": tolerance},
        "production_v2": {"criterion": "time_based", "duration_ns": protocol.get("production_length_ns", 10.0)},
    }


