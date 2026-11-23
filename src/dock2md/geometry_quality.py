"""
geometry_quality.py

DD-179: how good is a detected interaction's geometry, on a [0, 1] scale.

The ranking layer grades interactions by PRESENCE -- a hydrogen bond either
is or is not there. This module supplies the missing dimension: given an
interaction PLIP has already detected, how well-formed is it? A 2.8 A
hydrogen bond and a 4.0 A one are both real; only one of them is good.

Four properties hold for every function here, and they are the design, not
implementation detail:

1. **Bounded [0, 1].** These values multiply into metrics that must stay in
   [0, 1] and feed a weighted rank sum. Nothing here may be unbounded.
2. **Never `1/d`.** Closer is not better once an interaction has formed. The
   hydrogen-bond optimum is ~2.7-3.1 A, so a reciprocal would rank a
   physically impossible 2.0 A contact above a textbook one, and a
   clash-scale separation above everything. This is rejected as invalid, not
   as merely suboptimal.
3. **Zero slope at the optimum.** Docking poses are not crystal structures:
   Vina-family top-pose RMSD to crystal is ~1.5-3.0 A (Eberhardt et al.,
   *JCIM* 2021), which is the same magnitude as the WIDTH of the optimal
   ranges below. A kernel that is sharp compared with that error grades
   docking noise while looking like it grades chemistry. Both mappings are
   therefore flat where the geometry is good and fall off smoothly.
4. **Detection is PLIP's job.** An interaction PLIP did not report never
   reaches this module and scores 0 by absence. Dock2MD grades quality only
   INSIDE the range PLIP already accepted, and never re-detects.

Two paths, per DD-179 §1f:

* `quality_against_reference` -- the candidate's geometry compared with an
  OBSERVED reference geometry for the same residue and interaction type.
  Preferred whenever a reference supplies one, because it replaces a
  literature judgement call with a measurement.
* `quality_within_range` -- the fallback, grading against the
  interaction-specific literature optimum and PLIP's own detection cutoff.
  This is what makes the feature usable without a reference at all, which
  is the whole of `important_residue_coverage`'s normal use.

**The numeric constants below are provisional.** DD-179 §2 records every one
of them as pending calibration against the DEKOIS pilot, and they are
deliberately NOT exposed as YAML options -- shipping a tunable knob whose
default is a guess invites tuning against pose noise while looking
authoritative. They are internal until the benchmark justifies them.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import math
from typing import Optional

#: Provisional Gaussian width for the reference-anchored path, in Angstrom.
#: Chosen at the LOW end of DD-179 §2b's 1.5-2.0 A suggestion but still at or
#: above the pose error it has to survive. Pending calibration (DD-179 §2b).
_SIGMA_DISTANCE = 1.5

#: Provisional Gaussian width for the angle term, in degrees. Only ever used
#: when angle scoring is switched on, which it is not by default (DD-179 §2d).
_SIGMA_ANGLE = 20.0

#
# Per-interaction-type distance geometry, as (optimum_upper_bound,
# detection_cutoff) in Angstrom.
#
# `optimum` is the distance up to which the interaction is as good as it
# gets -- quality 1.0, flat. `cutoff` is PLIP's own detection boundary for
# that type, where quality reaches 0. Both come from the literature PLIP
# itself cites; the cutoffs are deliberately LOOSE (PLIP extends Barlow &
# Thornton's 4.0 A salt-bridge figure to 5.5 A "to account for low-quality
# structures", verbatim from its config), and that looseness is exactly what
# makes them the right upper boundary for a quality ramp rather than a
# tighter optimum would be.
#
# A type absent from this table has no distance-quality rule and scores a
# flat 1.0 when detected -- never 0. A missing rule means "we do not grade
# this", not "this is bad"; treating an ungraded interaction as poor would
# silently penalize poses for a gap in Dock2MD's knowledge.
#
_DISTANCE_GEOMETRY: dict[str, tuple[float, float]] = {
    # DONOR-ACCEPTOR distance. D...A <= 4.1 A (Hubbard & Haider 2001,
    # +0.6); optimum 2.7-3.1 A (Desiraju & Steiner 1999; Jeffrey 1997).
    #
    # Both numbers are D...A figures, so the quantity graded here must be
    # D...A too -- see `scoring_distance` below. `InteractionRecord.
    # distance` holds PLIP's H...acceptor distance for a hydrogen bond,
    # which runs about 1 A shorter; grading that against these thresholds
    # would compare two different quantities and flatter every bond.
    "hydrogen_bond": (3.1, 4.1),
    # Centre of charge <= 5.5 A (Barlow & Thornton 1983, +1.5); 3.0-4.0 A
    # ideal. Centrosymmetric -- no angle term is meaningful.
    "salt_bridge": (4.0, 5.5),
    # Charged atom...ring centroid <= 6.0 A (Gallivan & Dougherty 1999);
    # optimal 3.4-4.5 A (Ma & Dougherty 1997).
    "pi_cation": (4.5, 6.0),
    # X...A <= 4.0 A (Auffinger et al. 2004). Strongly directional: the
    # sigma-hole angle matters MORE than the distance here, so the
    # distance-only score is the weakest of the set until angle scoring is
    # calibrated (DD-179 §2d).
    "halogen_bond": (3.3, 4.0),
    # Metal...atom <= 3.0 A (Harding 2001). Real quality is coordination
    # geometry, not span -- graded on distance only, deliberately.
    "metal_complex": (2.4, 3.0),
    #
    # DELIBERATELY ABSENT. Two different reasons, kept distinct because
    # they have different futures -- see PRESENCE_ONLY_TYPES and
    # UNGRADED_TYPES below.
    #
    #   hydrophobic  -- PRESENCE-ONLY by decision (DD-182), not by
    #                   omission. PLIP defines the contact as any pair of
    #                   qualified CARBON atoms within 4.0 A, with no angle
    #                   criterion, and hydrophobic association is driven by
    #                   buried surface area rather than a preferred pair
    #                   distance (Kauzmann 1959; Chandler 2005). There is
    #                   no optimal C...C separation to grade against, so a
    #                   distance ramp measures the wrong quantity.
    #
    #                   The ramp this replaces (optimum 3.0 A, cutoff
    #                   4.0 A) was worse than merely unsupported: 3.0 A is
    #                   0.4 A INSIDE the C...C van der Waals contact
    #                   distance (2 x 1.70 A, Bondi 1964), so its
    #                   full-marks plateau described a steric clash.
    #                   Measured against 58 hydrophobic contacts in 8
    #                   experimental co-crystals of the validation corpus:
    #                   zero fell inside that plateau, 51 of 58 scored
    #                   below q=0.5, and none scored 1.0 -- it penalized
    #                   almost every experimentally observed contact.
    #
    #   pi_stacking  -- ring-centroid distance <= 5.5 A (McGaughey 1998) is
    #   water_bridge    recorded, but stacking QUALITY lives in the offset
    #                   and angular deviation, and a water bridge is a
    #                   two-distance, two-angle relay (Jiang et al. 2005).
    #                   NOT YET IMPLEMENTED, unlike hydrophobic above:
    #                   these have a real geometry we have not built, and
    #                   grading them on one distance would put a number on
    #                   the wrong quantity.
    #
}

#: The types this module can currently grade on distance. Public so tests and
#: provenance can state the scope without re-deriving it.
DISTANCE_GRADED_TYPES = frozenset(_DISTANCE_GEOMETRY)

#: Graded by PRESENCE, permanently, because the science does not support a
#: distance optimum for them (DD-182). Not a gap to be filled later: adding a
#: ramp here would need new evidence that an optimal separation exists, not
#: merely a better-placed guess at one.
#:
#: A steric-clash check is a real and separate idea -- if it is ever wanted it
#: belongs in a structural-quality feature of its own, not inside a score
#: called "hydrophobic geometry" (explicit project-owner decision).
PRESENCE_ONLY_TYPES = frozenset({"hydrophobic"})

#: Detected, gradeable in principle, NOT YET IMPLEMENTED -- their real quality
#: is an offset/angle or a multi-atom relay. Distinct from PRESENCE_ONLY_TYPES
#: above: these have a geometry worth grading that we have not built.
UNGRADED_TYPES = frozenset({"pi_stacking", "water_bridge"})


#: Interaction types whose geometry is graded on a distance OTHER than
#: `InteractionRecord.distance`, mapped to the key that carries it in the
#: record's `details` field. Only hydrogen bonds need this today.
_DETAILS_DISTANCE_KEY = {"hydrogen_bond": "dist_d_a"}


def scoring_distance(
    interaction_type: str,
    distance: Optional[float],
    details: Optional[str] = None,
) -> Optional[float]:
    """
    The distance the geometry model should grade for this interaction.

    For most types that is simply `InteractionRecord.distance`. A hydrogen
    bond is the exception, and it matters: `distance` holds PLIP's
    **H...acceptor** separation, while every literature optimum and cutoff
    for a hydrogen bond -- including the ones in the table above -- is a
    **donor...acceptor** figure. The two differ by roughly the length of the
    donor-hydrogen bond, so grading one against the other's thresholds is a
    category error that happens to look like success: measured over 80
    hydrogen bonds in nine experimental co-crystals, H...A distances cluster
    at 1.8-2.4 A and would sit comfortably inside a 3.1 A plateau built for
    D...A, scoring almost everything a perfect 1.0 regardless of quality.

    `plip_runner` already preserves the donor-acceptor distance verbatim in
    `details` as `dist_d_a=...`, so nothing new has to be measured and no
    conversion factor is introduced.

    Returns `None` when the required quantity is unavailable -- an older
    dataset written before `details` carried it, for instance. `None` means
    ungraded (quality 1.0), which is the honest outcome: falling back to the
    H...acceptor distance would silently reintroduce the exact mismatch this
    function exists to remove.
    """

    key = _DETAILS_DISTANCE_KEY.get(interaction_type)
    if key is None:
        return distance
    if not details:
        return None
    for field in details.split(";"):
        name, _, value = field.partition("=")
        if name.strip() == key:
            try:
                return float(value)
            except ValueError:
                return None
    return None


def quality_within_range(interaction_type: str, distance: Optional[float]) -> float:
    """
    Path B (DD-179 §1f fallback): grade a detected interaction against its
    own literature optimum and PLIP's detection cutoff.

        q = 1                                        d <= optimum
        q = 0.5 * (1 + cos(pi * (d - opt)/(cut - opt)))   optimum < d <= cutoff
        q = 0                                        d > cutoff

    The cosine ramp is flat at both ends by construction -- zero slope at the
    optimum (property 3) and zero value reached smoothly at the boundary, so
    a pose is never rewarded or punished for a fraction of an Angstrom near
    either edge.

    Returns 1.0 for an ungraded type or a missing distance: this function
    grades what it can and never invents a penalty from missing data.
    """

    geometry = _DISTANCE_GEOMETRY.get(interaction_type)
    if geometry is None or distance is None:
        return 1.0
    if not math.isfinite(distance):
        raise ValueError(f"Non-finite interaction distance {distance!r} for '{interaction_type}'.")

    optimum, cutoff = geometry
    if distance <= optimum:
        return 1.0
    if distance >= cutoff:
        # Practically unreachable: PLIP would not have reported it. Kept
        # explicit so the boundary is defined rather than implied.
        return 0.0
    ramp = (distance - optimum) / (cutoff - optimum)
    return 0.5 * (1.0 + math.cos(math.pi * ramp))


def quality_against_reference(
    candidate_distance: Optional[float],
    reference_distance: Optional[float],
    *,
    candidate_angle: Optional[float] = None,
    reference_angle: Optional[float] = None,
    interaction_type: Optional[str] = None,
    use_angle: bool = False,
) -> float:
    """
    Path A (DD-179 §1f primary): grade the candidate by how closely its
    geometry reproduces an OBSERVED reference geometry.

        q = exp(-(d_cand - d_ref)^2 / 2*sigma^2)   [ * the angle term ]

    A Gaussian centred on the reference measurement is flat at its peak
    (property 3) and bounded by 1 (property 1). `sigma` is wide relative to
    docking pose error on purpose -- see this module's docstring.

    Falls back to `quality_within_range` when the reference carries no
    distance for this feature. That case is real, not hypothetical: an older
    interactions dataset may predate the geometry columns, and DD-179's
    approved edge case is that such a reference degrades to the literature
    range rather than scoring 0. Scoring 0 would punish the candidate for a
    gap in the REFERENCE.

    The angle term is omitted entirely when either angle is absent -- an
    interaction with no angle concept (a hydrophobic contact has none) must
    not be treated as having a bad one.
    """

    if reference_distance is None or candidate_distance is None:
        return quality_within_range(interaction_type or "", candidate_distance)

    delta = candidate_distance - reference_distance
    quality = math.exp(-(delta * delta) / (2.0 * _SIGMA_DISTANCE * _SIGMA_DISTANCE))

    if use_angle and candidate_angle is not None and reference_angle is not None:
        delta_angle = candidate_angle - reference_angle
        quality *= math.exp(
            -(delta_angle * delta_angle) / (2.0 * _SIGMA_ANGLE * _SIGMA_ANGLE)
        )

    return quality


def best_quality_within_range(
    interaction_type: str, distances: tuple[Optional[float], ...]
) -> float:
    """
    The best quality among several interactions collapsing to one feature
    key -- two hydrogen bonds to the same residue, say.

    MAX, per DD-179's approved edge case, and the reason matters: grading a
    pose on its WORST incidental contact with a residue the user explicitly
    named would punish exactly the poses that engage that residue most. An
    empty set scores 0 (nothing was detected), not 1.
    """

    if not distances:
        return 0.0
    return max(quality_within_range(interaction_type, d) for d in distances)
