"""
test_dd182_geometry_distance_definitions.py

DD-182: each interaction type's geometry is graded on the quantity its
literature thresholds are actually defined over — or not graded at all.

Two decisions are pinned here, and both came from measuring the validation
corpus rather than from reading the model:

* **hydrophobic is presence-only.** PLIP defines the contact as any pair of
  qualified carbon atoms within 4.0 A with no angle criterion, and the
  association is driven by buried surface area, not by a preferred pair
  separation. There is no optimum to grade against.
* **hydrogen bonds are graded on DONOR-ACCEPTOR distance**, because that is
  what the 2.7-3.1 A optimum and 4.1 A cutoff are figures for.
  `InteractionRecord.distance` holds the H...acceptor distance, ~1 A
  shorter.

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
    quality_within_range,
    scoring_distance,
)

#: A real hydrogen-bond `details` string as `plip_runner` writes it.
_HBOND_DETAILS = (
    "dist_d_a=2.85;donortype=Nam;acceptortype=O;sidechain=True;protisdon=False"
)


# ====================================================================
# Hydrogen bond: the graded quantity is donor-acceptor
# ====================================================================

def test_1_a_hydrogen_bond_is_graded_on_the_donor_acceptor_distance():
    """`distance` is H...acceptor; the thresholds are D...A. The graded
    value must come from `details`, not from `distance`."""

    graded = scoring_distance("hydrogen_bond", 1.90, _HBOND_DETAILS)

    assert graded == pytest.approx(2.85)
    assert graded != pytest.approx(1.90)


def test_2_the_mismatch_this_prevents_is_real_and_would_flatter_every_bond():
    """
    THE regression test. Grading the H...acceptor distance against D...A
    thresholds scores a mediocre bond as perfect: 1.90 A sits well inside a
    3.1 A plateau built for a different quantity. Measured over 80
    experimental hydrogen bonds, H...A clusters at 1.8-2.4 A -- so the
    mismatch would have scored almost everything 1.0 regardless of quality,
    and looked like the model working.
    """

    naive = quality_within_range("hydrogen_bond", 1.90)      # the bug
    correct = quality_within_range(
        "hydrogen_bond", scoring_distance("hydrogen_bond", 1.90, _HBOND_DETAILS)
    )

    assert naive == 1.0, "H...A would sit inside the D...A plateau"
    assert correct == 1.0, "2.85 A is a genuinely good D...A distance"

    # A poor bond separates the two: H...A still looks perfect, D...A does not.
    poor_details = "dist_d_a=3.85;donortype=Nam;acceptortype=O"
    assert quality_within_range("hydrogen_bond", 2.90) == 1.0
    assert quality_within_range(
        "hydrogen_bond", scoring_distance("hydrogen_bond", 2.90, poor_details)
    ) < 0.5


def test_3_a_missing_donor_acceptor_distance_is_ungraded_not_guessed():
    """
    An older dataset whose `details` predates this field cannot be graded
    correctly. `None` means ungraded (quality 1.0). Falling back to the
    H...acceptor value would silently reintroduce the mismatch -- the exact
    failure this function exists to remove.
    """

    assert scoring_distance("hydrogen_bond", 1.90, None) is None
    assert scoring_distance("hydrogen_bond", 1.90, "donortype=Nam") is None
    assert scoring_distance("hydrogen_bond", 1.90, "dist_d_a=notanumber") is None


def test_4_no_conversion_factor_is_applied_anywhere():
    """The project owner's explicit instruction: use the measurement PLIP
    already reports, never an H...A-to-D...A approximation."""

    for h_a in (1.7, 1.9, 2.4):
        details = f"dist_d_a=2.85;donortype=Nam"
        assert scoring_distance("hydrogen_bond", h_a, details) == pytest.approx(2.85), (
            "the graded value must be read verbatim from details, "
            "never derived from the H...acceptor distance"
        )


# ====================================================================
# Every other type grades its own recorded distance
# ====================================================================

@pytest.mark.parametrize("interaction_type", sorted(DISTANCE_GRADED_TYPES - {"hydrogen_bond"}))
def test_5_other_graded_types_use_the_recorded_distance_unchanged(interaction_type):
    assert scoring_distance(interaction_type, 3.42, "anything=1") == 3.42


def test_6_hydrophobic_is_presence_only_and_stays_that_way():
    assert "hydrophobic" in PRESENCE_ONLY_TYPES
    assert "hydrophobic" not in DISTANCE_GRADED_TYPES
    for distance in (2.5, 3.0, 3.4, 3.75, 4.0, 6.0):
        assert quality_within_range("hydrophobic", distance) == 1.0


def test_7_salt_bridge_keeps_its_conservative_literature_model():
    """
    13 contacts across 5 systems is not enough to fit an optimum, so 4.0/5.5
    stands unchanged -- literature-supported and explicitly uncalibrated.
    Pinned so a later "improvement" has to be a deliberate act.
    """

    assert quality_within_range("salt_bridge", 4.0) == 1.0
    assert quality_within_range("salt_bridge", 5.5) == 0.0
    assert 0.0 < quality_within_range("salt_bridge", 4.8) < 1.0


def test_8_the_three_categories_stay_distinct():
    """presence-only, not-yet-implemented, and graded are three different
    states with three different futures."""

    assert PRESENCE_ONLY_TYPES.isdisjoint(UNGRADED_TYPES)
    assert PRESENCE_ONLY_TYPES.isdisjoint(DISTANCE_GRADED_TYPES)
    assert UNGRADED_TYPES.isdisjoint(DISTANCE_GRADED_TYPES)
    assert PRESENCE_ONLY_TYPES == {"hydrophobic"}
    assert UNGRADED_TYPES == {"pi_stacking", "water_bridge"}
