"""
md_equilibration_evidence.py

DD-150: the evidence that equilibration was ACHIEVED, as distinct from
the record of what protocol ran.

Why this is a separate module
-----------------------------
`md_provenance_capture.py` states its own invariant plainly: pure
parsers, no subprocess, **no scientific judgment**. Deciding whether a
temperature has settled or a potential energy is still drifting is
judgment -- it needs thresholds, and a threshold is a scientific claim
someone has to defend. Putting that here keeps the parser module honest
and makes every threshold in this file reviewable in one place.

What gap this closes
--------------------
The 2026-08-04 literature study identified the reproducibility contract
as the Communications Biology checklist (Commun Biol 6, 2023;
PMC10014944). Its very first item asks:

    1a. "Is an evaluation presented in the text to show that the
         property being measured has equilibrated in the simulations
         (e.g., time-course analysis)?"

Dock2MD's `PROVENANCE.md` answered every *setup* question that checklist
asks (items 4a-4d, via DD-137) while answering 1a not at all. It said
what protocol ran; it never said why anyone should believe the system
equilibrated under it. Those are different claims, and only the second
is evidence.

What this module deliberately does NOT do
-----------------------------------------
It does not gate, block, or fail a run. A non-converged verdict is a
REPORTED FACT, not an error -- the run happened, the user owns the
scientific call, and a tool that silently refused to report an
inconvenient trajectory would be worse than one that never looked. This
mirrors DD-136's finding that honest evidence of a degraded result is
more valuable than a passing check.

It also does not assess DENSITY, and the reason is structural rather
than an oversight: density lives in the `.edr`, which needs `gmx energy`
to read, and the no-subprocess boundary is what keeps this testable
without a GROMACS install. The `.log` carries temperature, pressure and
the energy terms, and `Box-X/Y/Z` only as a whole-run average. Density
convergence is therefore explicitly reported as NOT ASSESSED rather than
inferred from a box volume and a reconstructed mass.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from statistics import fmean, pstdev
from typing import Any, Optional

from .md_provenance_capture import parse_log_averages, parse_log_energy_blocks

# --- Thresholds -----------------------------------------------------------
#
# Every number below is a scientific claim. Each is stated with what it
# is for, so a reviewer can disagree with the value without having to
# reverse-engineer the intent.

# A thermostat holds the mean temperature to its reference; the tolerance
# is on the MEAN of the settled portion, not on instantaneous values,
# which fluctuate by several K in any system this size. 1 K is tight
# enough to catch the DD-136 class of defect (the `tc-grps = System`
# solute/solvent split showed as a +4.17 K group offset) while being far
# looser than the noise on a single frame.
_TEMPERATURE_TOLERANCE_K = 1.0

# Drift test: compare the second half's mean against the first half's,
# expressed in units of the second half's own standard deviation. A
# quantity that has settled has halves whose means differ by less than
# its own scatter. Using the series' own spread rather than an absolute
# energy makes this system-size independent -- an absolute kJ/mol
# threshold would pass every small system and fail every large one.
_DRIFT_SIGMA_LIMIT = 1.0

# Below this many energy blocks a half-vs-half comparison is not
# meaningful, so the verdict is INSUFFICIENT_DATA rather than a
# confident pass computed from four points.
_MIN_BLOCKS_FOR_DRIFT = 10

VERDICT_CONVERGED = "converged"
VERDICT_DRIFTING = "drifting"
VERDICT_INSUFFICIENT_DATA = "insufficient_data"
VERDICT_NOT_ASSESSED = "not_assessed"

# --- Which quantity is a stage actually responsible for? -------------------
#
# This mapping exists because of a measurement, not a theory. The first
# implementation applied the same convergence test to every quantity in
# every stage, and NVT's potential energy came back DRIFTING on all five
# corpus systems that have real MD output (VAL-003/004/005/006/007), at
# 5.9-10.5 sigma. Those runs are not defective -- that verdict was.
#
# NVT's job is to bring the system to the reference temperature after
# minimization; while it does, the potential energy climbs as kinetic
# energy is introduced and the solvent reorganizes. It is SUPPOSED to
# still be moving. Judging NVT on potential-energy convergence is the
# same category error as judging energy minimization on temperature.
#
# A criterion that fires on 5 of 5 correct runs is not a strict
# criterion, it is a broken one -- it trains the reader to ignore the
# artifact, which is worse than not having it. So each stage declares
# what it is accountable for; everything else is still measured and
# still printed, but carries no verdict.
_STAGE_OBJECTIVES: dict[str, frozenset[str]] = {
    # Heating stage: temperature is the whole point.
    "nvt": frozenset({"temperature_k"}),
    # Density/volume equilibration under the barostat; by the end of NPT
    # the potential energy should have settled too.
    "npt": frozenset({"temperature_k", "potential_energy_kj_mol"}),
    # Nothing should still be equilibrating in production -- that is
    # what makes the frames analyzable.
    "production": frozenset({"temperature_k", "potential_energy_kj_mol"}),
    "production_v2": frozenset({"temperature_k", "potential_energy_kj_mol"}),
}

_NOT_ACCOUNTABLE_NOTE = (
    "measured and reported, but carries no verdict in this stage: {stage} is not "
    "accountable for this quantity's convergence"
)


@dataclass(frozen=True)
class SeriesAssessment:
    """One quantity's time-course verdict within one stage."""

    quantity: str
    verdict: str
    first_half_mean: Optional[float] = None
    second_half_mean: Optional[float] = None
    second_half_stdev: Optional[float] = None
    drift_in_sigma: Optional[float] = None
    reference: Optional[float] = None
    deviation_from_reference: Optional[float] = None
    note: str = ""

    def as_dict(self) -> dict[str, Any]:
        return {k: v for k, v in self.__dict__.items() if v not in (None, "")}


@dataclass(frozen=True)
class StageEvidence:
    """The equilibration evidence for a single simulation stage."""

    stage: str
    block_count: int
    duration_ps: Optional[float] = None
    series: list[SeriesAssessment] = field(default_factory=list)
    averages: dict[str, Any] = field(default_factory=dict)
    notes: list[str] = field(default_factory=list)

    @property
    def verdict(self) -> str:
        """
        The stage's overall verdict: the WORST of its series. A stage
        whose temperature settled but whose potential energy is still
        falling has not equilibrated, and reporting the optimistic half
        would defeat the purpose of the artifact.
        """

        verdicts = {s.verdict for s in self.series}
        for candidate in (VERDICT_DRIFTING, VERDICT_INSUFFICIENT_DATA, VERDICT_CONVERGED):
            if candidate in verdicts:
                return candidate
        return VERDICT_NOT_ASSESSED

    def as_dict(self) -> dict[str, Any]:
        return {
            "stage": self.stage,
            "verdict": self.verdict,
            "block_count": self.block_count,
            "duration_ps": self.duration_ps,
            "series": [s.as_dict() for s in self.series],
            "averages": self.averages,
            "notes": self.notes,
        }


def _assess_drift(quantity: str, values: list[float]) -> SeriesAssessment:
    """Half-vs-half drift test on one series."""

    if len(values) < _MIN_BLOCKS_FOR_DRIFT:
        return SeriesAssessment(
            quantity=quantity,
            verdict=VERDICT_INSUFFICIENT_DATA,
            note=(
                f"{len(values)} energy blocks is below the {_MIN_BLOCKS_FOR_DRIFT} "
                "needed for a half-vs-half comparison; raise "
                "`protocol.advanced.energy_output_interval_ps` resolution to assess this."
            ),
        )

    midpoint = len(values) // 2
    first_half, second_half = values[:midpoint], values[midpoint:]
    first_mean, second_mean = fmean(first_half), fmean(second_half)
    spread = pstdev(second_half)

    if spread == 0.0:
        # A perfectly flat series is converged by definition; dividing
        # by zero to prove it would be the only way to get this wrong.
        drift_sigma = 0.0
    else:
        drift_sigma = abs(second_mean - first_mean) / spread

    return SeriesAssessment(
        quantity=quantity,
        verdict=VERDICT_CONVERGED if drift_sigma <= _DRIFT_SIGMA_LIMIT else VERDICT_DRIFTING,
        first_half_mean=first_mean,
        second_half_mean=second_mean,
        second_half_stdev=spread,
        drift_in_sigma=drift_sigma,
    )


def _assess_temperature(values: list[float], reference_k: Optional[float]) -> SeriesAssessment:
    """
    Temperature gets the drift test AND, when the run's reference
    temperature is known, a check that it settled on the RIGHT value.
    A thermostat can hold a perfectly steady temperature that is not the
    one that was asked for -- drift alone would call that converged.
    """

    assessment = _assess_drift("temperature_k", values)
    if reference_k is None or assessment.second_half_mean is None:
        return assessment

    deviation = assessment.second_half_mean - reference_k
    off_reference = abs(deviation) > _TEMPERATURE_TOLERANCE_K
    verdict = VERDICT_DRIFTING if off_reference else assessment.verdict
    note = (
        f"settled {deviation:+.2f} K from the {reference_k:g} K reference, "
        f"outside the {_TEMPERATURE_TOLERANCE_K:g} K tolerance"
        if off_reference else ""
    )
    return SeriesAssessment(
        quantity=assessment.quantity,
        verdict=verdict,
        first_half_mean=assessment.first_half_mean,
        second_half_mean=assessment.second_half_mean,
        second_half_stdev=assessment.second_half_stdev,
        drift_in_sigma=assessment.drift_in_sigma,
        reference=reference_k,
        deviation_from_reference=deviation,
        note=note,
    )


def _apply_accountability(
    assessment: SeriesAssessment,
    stage: str,
    accountable: frozenset[str],
) -> SeriesAssessment:
    """
    Downgrades a verdict to NOT_ASSESSED when the stage is not
    accountable for that quantity, preserving every measured number.

    The measurement is kept deliberately: a reader who wants to see
    NVT's potential energy still climbing can, and that climb is itself
    evidence the heating stage did what it was for. Only the pass/fail
    claim is withdrawn, because only the claim was unwarranted.
    """

    if assessment.quantity in accountable:
        return assessment
    return SeriesAssessment(
        quantity=assessment.quantity,
        verdict=VERDICT_NOT_ASSESSED,
        first_half_mean=assessment.first_half_mean,
        second_half_mean=assessment.second_half_mean,
        second_half_stdev=assessment.second_half_stdev,
        drift_in_sigma=assessment.drift_in_sigma,
        reference=assessment.reference,
        deviation_from_reference=assessment.deviation_from_reference,
        note=_NOT_ACCOUNTABLE_NOTE.format(stage=stage),
    )


def assess_stage(
    log_path: Path,
    stage: str,
    reference_temperature_k: Optional[float] = None,
) -> Optional[StageEvidence]:
    """
    Builds the equilibration evidence for one stage from its `.log`.

    Returns `None` when the log holds no energy blocks at all -- an
    energy-minimization log, or a stage that died before its first
    report. Callers treat that as "nothing to say", never as failure.
    """

    blocks = parse_log_energy_blocks(log_path)
    if not blocks:
        return None

    notes: list[str] = [
        "Density is NOT assessed: it is absent from the GROMACS .log energy "
        "table and lives only in the .edr, which would require `gmx energy`. "
        "Only Box-X/Y/Z whole-run averages are available here."
    ]
    series: list[SeriesAssessment] = []

    accountable = _STAGE_OBJECTIVES.get(stage, frozenset())

    temperatures = [b["Temperature"] for b in blocks if "Temperature" in b]
    if temperatures:
        series.append(
            _apply_accountability(
                _assess_temperature(temperatures, reference_temperature_k),
                stage,
                accountable,
            )
        )

    potentials = [b["Potential"] for b in blocks if "Potential" in b]
    if potentials:
        series.append(
            _apply_accountability(
                _assess_drift("potential_energy_kj_mol", potentials),
                stage,
                accountable,
            )
        )

    # Pressure is PARSED AND REPORTED but never assessed. Instantaneous
    # pressure in a system this size fluctuates by hundreds of bar
    # around its mean; a drift test on it reports noise, and gating a
    # convergence verdict on it would produce confident nonsense. The
    # barostat's correctness shows up in volume and density, which this
    # module cannot see -- so the honest report is the average, with no
    # verdict attached.
    pressures = [b["Pressure (bar)"] for b in blocks if "Pressure (bar)" in b]
    if pressures:
        series.append(
            SeriesAssessment(
                quantity="pressure_bar",
                verdict=VERDICT_NOT_ASSESSED,
                second_half_mean=fmean(pressures[len(pressures) // 2:]),
                second_half_stdev=pstdev(pressures[len(pressures) // 2:]),
                note=(
                    "reported, not assessed -- instantaneous pressure fluctuates far "
                    "too widely for a convergence test to be meaningful"
                ),
            )
        )

    duration_ps = blocks[-1].get("time_ps") if blocks else None
    return StageEvidence(
        stage=stage,
        block_count=len(blocks),
        duration_ps=duration_ps,
        series=series,
        averages=parse_log_averages(log_path),
        notes=notes,
    )


def build_equilibration_evidence(
    simulation_dir: Path,
    reference_temperature_k: Optional[float] = None,
    stages: tuple[str, ...] = ("nvt", "npt", "production"),
) -> dict[str, Any]:
    """
    The whole artifact: one evidence record per stage that produced
    energy blocks, plus the checklist item it answers.

    `em` is not in the default stage list. Energy minimization has no
    temperature, no kinetic energy and no ensemble to converge to -- its
    success criterion is `emtol`, which grompp already records and
    DD-137 already captures. Asserting "equilibration" of a minimizer
    would be a category error.
    """

    per_stage: list[dict[str, Any]] = []
    for stage in stages:
        evidence = assess_stage(
            simulation_dir / f"{stage}.log",
            stage,
            reference_temperature_k=reference_temperature_k,
        )
        if evidence is not None:
            per_stage.append(evidence.as_dict())

    return {
        "answers_checklist_item": (
            "1a -- evaluation that the property being measured has equilibrated "
            "(Commun Biol 6, 2023; PMC10014944)"
        ),
        "method": (
            "Half-vs-half drift test on each stage's GROMACS .log energy blocks: a "
            "quantity is converged when its second-half mean differs from its "
            f"first-half mean by no more than {_DRIFT_SIGMA_LIMIT:g} of its own "
            "standard deviation. Temperature additionally must settle within "
            f"{_TEMPERATURE_TOLERANCE_K:g} K of the run's reference."
        ),
        "stages": per_stage,
    }
