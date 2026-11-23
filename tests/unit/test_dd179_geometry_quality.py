"""
test_dd179_geometry_quality.py

DD-179: the four properties the geometric quality scale must have, pinned
as tests rather than left as prose in a design document.

These are scientific claims, so each test says which one it is defending and
what going wrong would look like. The most important is test 2: it is the
one that fails if someone ever "simplifies" the kernel into an inverse
distance, which is the single most likely wrong turn here because it is the
obvious thing to reach for.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import pytest

from dock2md.geometry_quality import (
    DISTANCE_GRADED_TYPES,
    PRESENCE_ONLY_TYPES,
    UNGRADED_TYPES,
    best_quality_within_range,
    quality_against_reference,
    quality_within_range,
)

# Every graded type, sampled across and beyond its range.
_SWEEP = [0.5, 1.0, 2.0, 2.5, 2.8, 3.0, 3.5, 4.0, 4.5, 5.0, 5.5, 6.0, 8.0, 20.0]


# ====================================================================
# PROPERTY 1 -- bounded [0, 1]
# ====================================================================

@pytest.mark.parametrize("interaction_type", sorted(DISTANCE_GRADED_TYPES))
def test_1_quality_is_bounded_for_every_graded_type_at_every_distance(interaction_type):
    """These values multiply into metrics that must stay in [0,1] and feed a
    weighted rank sum. An unbounded term would let one metric swamp every
    other one regardless of its weight."""

    for distance in _SWEEP:
        quality = quality_within_range(interaction_type, distance)
        assert 0.0 <= quality <= 1.0, f"{interaction_type} @ {distance} -> {quality}"


def test_1b_reference_anchored_quality_is_bounded_too():
    for candidate in _SWEEP:
        for reference in _SWEEP:
            quality = quality_against_reference(candidate, reference)
            assert 0.0 <= quality <= 1.0


# ====================================================================
# PROPERTY 2 -- never 1/d.  THE test to keep.
# ====================================================================

def test_2_a_compressed_hydrogen_bond_never_outscores_a_textbook_one():
    """
    The defining rejection of DD-179 §1b. A 2.0 A hydrogen bond is
    physically compressed, not excellent; 1/d would rank it ABOVE a
    textbook 2.8 A one, and would give a clash-scale 1.0 A contact the
    highest score in the entire library.

    If this test fails, the scale has been inverted into a reciprocal.
    """

    textbook = quality_within_range("hydrogen_bond", 2.8)
    compressed = quality_within_range("hydrogen_bond", 2.0)
    clash = quality_within_range("hydrogen_bond", 1.0)

    assert compressed <= textbook
    assert clash <= textbook
    assert clash <= 1.0, "a clash must never score above a real interaction"


def test_2b_quality_never_increases_as_distance_grows():
    """Monotone non-increasing across the whole sweep: past the optimum,
    further is never better."""

    for interaction_type in sorted(DISTANCE_GRADED_TYPES):
        qualities = [quality_within_range(interaction_type, d) for d in _SWEEP]
        for closer, farther in zip(qualities, qualities[1:]):
            assert farther <= closer + 1e-12, interaction_type


# ====================================================================
# PROPERTY 3 -- flat at the optimum, so pose noise is not graded
# ====================================================================

def test_3_the_scale_is_flat_across_the_optimal_range():
    """
    Docking pose error (~1.5-3.0 A RMSD) is the same magnitude as the width
    of the optimal ranges. A scale that moved sharply inside the good range
    would be grading docking error, not chemistry.
    """

    inside = [2.0, 2.4, 2.7, 2.9, 3.1]
    assert {quality_within_range("hydrogen_bond", d) for d in inside} == {1.0}


def test_3b_the_falloff_has_no_cliff_at_either_edge():
    """A cosine ramp, not a step: adjacent distances must differ by a little,
    never by everything. A cliff would make ranking flip on differences far
    below pose resolution."""

    step = 0.05
    distances = [3.1 + i * step for i in range(20)]
    qualities = [quality_within_range("hydrogen_bond", d) for d in distances]
    for a, b in zip(qualities, qualities[1:]):
        assert abs(a - b) < 0.25, "quality falls off too abruptly to be a ramp"


def test_3c_quality_reaches_zero_at_the_detection_cutoff():
    assert quality_within_range("hydrogen_bond", 4.1) == pytest.approx(0.0, abs=1e-9)
    assert quality_within_range("hydrogen_bond", 5.0) == 0.0


# ====================================================================
# PROPERTY 4 -- interaction-specific, never one rule for all
# ====================================================================

def test_4_the_same_distance_scores_differently_by_interaction_type():
    """
    DD-179 §1e. 4.0 A is a halogen bond's detection boundary but sits exactly
    at the top of a salt bridge's ideal range -- if these came out equal, a
    single global rule has been applied to types that measure different
    quantities between different objects.
    """

    assert quality_within_range("halogen_bond", 4.0) == 0.0
    assert quality_within_range("salt_bridge", 4.0) == 1.0


def test_4a_hydrophobic_is_presence_only_at_every_distance():
    """
    DD-182. PLIP's hydrophobic contact is any qualified carbon pair within
    4.0 A with no angle criterion, and the association is driven by buried
    surface area rather than a preferred separation -- there is no optimum to
    grade against, so geometry must not modify this metric at all.

    The removed 3.0/4.0 ramp had its full-marks plateau 0.4 A INSIDE the
    C...C van der Waals contact distance, i.e. describing a steric clash: of
    58 hydrophobic contacts measured in 8 experimental co-crystals, zero fell
    inside it and 51 scored below q=0.5.
    """

    for distance in (2.5, 3.0, 3.4, 3.75, 4.0, 5.0):
        assert quality_within_range("hydrophobic", distance) == 1.0

    assert "hydrophobic" in PRESENCE_ONLY_TYPES
    assert "hydrophobic" not in DISTANCE_GRADED_TYPES


def test_4a2_presence_only_and_not_yet_implemented_are_distinct():
    """
    Both score 1.0, for different reasons with different futures: hydrophobic
    is presence-only permanently (no optimum exists to grade), while
    pi_stacking and water_bridge have a real geometry that simply is not
    built yet. Collapsing them into one bucket would lose that.
    """

    assert PRESENCE_ONLY_TYPES.isdisjoint(UNGRADED_TYPES)
    assert PRESENCE_ONLY_TYPES.isdisjoint(DISTANCE_GRADED_TYPES)
    assert UNGRADED_TYPES.isdisjoint(DISTANCE_GRADED_TYPES)


def test_4b_an_ungraded_type_scores_one_not_zero():
    """
    pi-stacking and water bridges are not graded YET: their real quality is
    offset/angular deviation and a two-distance relay. A missing RULE must
    read as "not graded", never as "bad geometry" -- otherwise a pose is
    penalized for a gap in Dock2MD, and enabling the feature would silently
    down-rank every pi-stacking pose.
    """

    for interaction_type in sorted(UNGRADED_TYPES | PRESENCE_ONLY_TYPES):
        assert quality_within_range(interaction_type, 3.0) == 1.0
        assert quality_within_range(interaction_type, 99.0) == 1.0


def test_4c_an_unknown_type_and_a_missing_distance_both_score_one():
    assert quality_within_range("not_a_real_interaction", 3.0) == 1.0
    assert quality_within_range("hydrogen_bond", None) == 1.0


# ====================================================================
# The approved edge cases
# ====================================================================

def test_5_reference_anchored_peaks_when_the_candidate_matches_the_reference():
    assert quality_against_reference(2.8, 2.8) == pytest.approx(1.0)
    assert quality_against_reference(3.3, 2.8) < 1.0
    assert quality_against_reference(2.3, 2.8) == pytest.approx(
        quality_against_reference(3.3, 2.8)
    ), "the kernel must be symmetric about the reference geometry"


def test_6_a_reference_without_a_distance_falls_back_to_the_literature_range():
    """
    Approved edge case: an older dataset predating the geometry columns must
    degrade to Path B, not score 0. Scoring 0 would punish the candidate for
    a gap in the REFERENCE.
    """

    fallback = quality_against_reference(
        2.8, None, interaction_type="hydrogen_bond",
    )
    assert fallback == quality_within_range("hydrogen_bond", 2.8) == 1.0

    poor = quality_against_reference(3.9, None, interaction_type="hydrogen_bond")
    assert poor == quality_within_range("hydrogen_bond", 3.9)
    assert 0.0 < poor < 1.0


def test_7_the_angle_term_is_omitted_when_there_is_no_angle():
    """
    Approved edge case: a hydrophobic contact has no angle concept. A
    missing dimension must not read as a bad one -- multiplying in a
    penalty here would systematically down-rank every interaction type PLIP
    reports without an angle.
    """

    without = quality_against_reference(2.8, 2.8, use_angle=True)
    assert without == pytest.approx(1.0)

    with_matching_angle = quality_against_reference(
        2.8, 2.8, candidate_angle=160.0, reference_angle=160.0, use_angle=True,
    )
    assert with_matching_angle == pytest.approx(1.0)

    with_bad_angle = quality_against_reference(
        2.8, 2.8, candidate_angle=110.0, reference_angle=160.0, use_angle=True,
    )
    assert with_bad_angle < 1.0


def test_7b_angle_is_ignored_entirely_unless_switched_on():
    """Angle scoring is opt-in until calibrated (DD-179 §2d), so a bad angle
    must change nothing while it is off."""

    assert quality_against_reference(
        2.8, 2.8, candidate_angle=110.0, reference_angle=160.0, use_angle=False,
    ) == pytest.approx(1.0)


def test_8_several_interactions_on_one_feature_take_the_best(tmp_path):
    """
    Approved edge case: MAX, not min or mean. Grading a pose on its worst
    incidental contact with a residue the user explicitly named would
    punish precisely the poses that engage that residue most.
    """

    assert best_quality_within_range("hydrogen_bond", (3.9, 2.8)) == 1.0
    assert best_quality_within_range("hydrogen_bond", (3.9,)) < 1.0
    assert best_quality_within_range("hydrogen_bond", ()) == 0.0


def test_9_no_shipped_tunable_is_exposed_as_a_yaml_option():
    """
    DD-179 §2 / project-owner instruction: sigma, kernel shape and angle
    weighting stay INTERNAL until the benchmark justifies them. This pins
    that they are module-private, so exposing one later is a deliberate act
    rather than a drive-by rename.
    """

    import dock2md.geometry_quality as gq

    assert not hasattr(gq, "SIGMA_DISTANCE")
    assert not hasattr(gq, "SIGMA_ANGLE")
    assert gq._SIGMA_DISTANCE >= 1.5, (
        "sigma must stay at or above docking pose error, or the scale grades "
        "pose noise instead of chemistry"
    )
