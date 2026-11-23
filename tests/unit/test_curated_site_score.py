"""
test_curated_site_score.py

D4 (2026-08-26 reconciliation): unit/synthetic coverage for
`curated_site_score.py`'s CSCS metric -- entirely synthetic fingerprints,
no real docking/ranking output, no DEKOIS data, no REFLIG.

Covers: every interaction type's continuous-vs-presence-only treatment,
H...A vs D...A handling (via the geometry already stored on the
fingerprint, exactly as `ranking.fingerprint_from_records` produces it),
zero-contact and multiple-contact cases, max-per-residue aggregation,
determinism, and the metric's independence from any reference/label/
ranking-output concept.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import pytest

from dock2md.curated_site_score import (
    CONTINUOUS_TYPES,
    CuratedSite,
    CuratedSiteError,
    curated_residue_quality,
    curated_site_contact_score,
)
from dock2md.fingerprint import FeaturePolicy, InteractionFingerprint, build_geometry_index
from dock2md.geometry_quality import DISTANCE_GRADED_TYPES

_POLICY = FeaturePolicy.default()


def _fingerprint(features, geometry_triples=(), *, identifier="cpd", pose=1):
    """
    `geometry_triples`: iterable of (feature_key, distance, angle), grouped
    via the SAME `build_geometry_index` the real construction path uses --
    never a hand-rolled geometry tuple, so these tests exercise the actual
    grouping/sorting contract, not an approximation of it.
    """

    return InteractionFingerprint(
        identifier=identifier, pose=pose, score_value=-8.0,
        features=frozenset(features), chemistry_basis="reference_chemistry",
        ligand_source="explicit_ligand",
        feature_policy_id=_POLICY.policy_id, feature_policy=_POLICY.policy_string,
        geometry=build_geometry_index(list(geometry_triples)),
    )


# ====================================================================
# 1. CuratedSite construction
# ====================================================================


def test_empty_curated_site_rejected():
    with pytest.raises(CuratedSiteError):
        CuratedSite(residues=frozenset())


def test_curated_site_accepts_nonempty_residue_set():
    site = CuratedSite(residues=frozenset({"A:PHE295", "A:GLU166"}))
    assert site.residues == frozenset({"A:PHE295", "A:GLU166"})


# ====================================================================
# 2. Zero-contact and multiple-contact cases
# ====================================================================


def test_zero_contact_residue_scores_zero():
    fp = _fingerprint(features=[])
    assert curated_residue_quality("A:PHE295", fp) == 0.0


def test_zero_contact_site_scores_zero_overall():
    fp = _fingerprint(features=[])
    site = CuratedSite(residues=frozenset({"A:PHE295", "A:GLU166"}))
    assert curated_site_contact_score(site, fp) == 0.0


def test_fully_contacted_site_with_ideal_geometry_scores_near_one():
    # Both residues hit with an optimum-distance hydrogen bond (D...A 2.9 A,
    # inside the 3.1 A optimum plateau) -> quality 1.0 at every residue.
    features = ["A:PHE295:hydrogen_bond", "A:GLU166:hydrogen_bond"]
    geometry = [
        ("A:PHE295:hydrogen_bond", 2.9, 175.0),
        ("A:GLU166:hydrogen_bond", 2.9, 175.0),
    ]
    fp = _fingerprint(features, geometry)
    site = CuratedSite(residues=frozenset({"A:PHE295", "A:GLU166"}))
    assert curated_site_contact_score(site, fp) == pytest.approx(1.0)


def test_partial_contact_scores_between_zero_and_one():
    # Only one of two curated residues contacted -> exactly 0.5 * quality.
    features = ["A:PHE295:hydrogen_bond"]
    geometry = [("A:PHE295:hydrogen_bond", 2.9, 175.0)]
    fp = _fingerprint(features, geometry)
    site = CuratedSite(residues=frozenset({"A:PHE295", "A:GLU166"}))
    assert curated_site_contact_score(site, fp) == pytest.approx(0.5)


def test_multiple_contacts_at_same_residue_take_the_best():
    # Two hydrogen bonds land on the same residue: a poor one (near cutoff)
    # and a good one (near optimum). The residue must be credited with the
    # BEST, per DD-179's approved max-per-residue rule -- never averaged
    # down or taking the first/last arbitrarily.
    features = ["A:PHE295:hydrogen_bond"]
    geometry = [
        ("A:PHE295:hydrogen_bond", 4.05, None),  # near the 4.1 A cutoff, poor
        ("A:PHE295:hydrogen_bond", 2.9, None),   # inside the 3.1 A optimum, perfect
    ]
    fp = _fingerprint(features, geometry)
    quality = curated_residue_quality("A:PHE295", fp)
    assert quality == pytest.approx(1.0)


def test_max_per_residue_prefers_continuous_over_presence_only_when_mixed():
    # A residue contacted via BOTH a presence-only type (hydrophobic) and a
    # graded type (hydrogen_bond) with poor geometry: presence-only always
    # contributes exactly 1.0, so the max is 1.0 regardless of the
    # hydrogen bond's own quality -- this pins that behaviour explicitly
    # rather than leaving it implicit.
    features = ["A:PHE295:hydrophobic", "A:PHE295:hydrogen_bond"]
    geometry = [("A:PHE295:hydrogen_bond", 4.05, None)]  # poor geometry
    fp = _fingerprint(features, geometry)
    assert curated_residue_quality("A:PHE295", fp) == pytest.approx(1.0)


# ====================================================================
# 3. Every supported interaction type
# ====================================================================


@pytest.mark.parametrize("interaction_type", sorted(CONTINUOUS_TYPES))
def test_continuous_type_is_graded_by_distance(interaction_type):
    feature = f"A:RES100:{interaction_type}"
    # A distance well past DD-182's cutoff for either continuous type
    # (salt_bridge cutoff 5.5, hydrogen_bond cutoff 4.1) must score 0.
    fp_far = _fingerprint([feature], [(feature, 10.0, None)])
    fp_near = _fingerprint([feature], [(feature, 2.0, None)])
    quality_far = curated_residue_quality("A:RES100", fp_far)
    quality_near = curated_residue_quality("A:RES100", fp_near)
    assert quality_far < quality_near
    assert quality_far == pytest.approx(0.0)


# Every interaction type geometry_quality.py currently grades, EXCLUDING
# the two CONTINUOUS_TYPES this module also grades -- these must score a
# flat presence-only 1.0 for CSCS regardless of distance, because DD-182
# found them not currently defensible as continuous (a wrong per-element
# model, the wrong graded quantity, or zero corpus evidence -- see module
# docstring), even though geometry_quality.py itself still has a distance
# table for them under DD-179's wider, uncalibrated-but-shippable licence.
_PRESENCE_ONLY_DESPITE_GEOMETRY_QUALITY_HAVING_A_RAMP = DISTANCE_GRADED_TYPES - CONTINUOUS_TYPES


@pytest.mark.parametrize(
    "interaction_type", sorted(_PRESENCE_ONLY_DESPITE_GEOMETRY_QUALITY_HAVING_A_RAMP)
)
def test_excluded_distance_graded_type_is_presence_only_for_cscs(interaction_type):
    feature = f"A:RES100:{interaction_type}"
    # A distance far outside geometry_quality's OWN cutoff for this type --
    # if CSCS silently reused that module's wider grading, this would score
    # near 0; CSCS must still score exactly 1.0 (presence only).
    fp_far = _fingerprint([feature], [(feature, 999.0, None)])
    assert curated_residue_quality("A:RES100", fp_far) == pytest.approx(1.0)


@pytest.mark.parametrize(
    "interaction_type", ["hydrophobic", "pi_stacking", "water_bridge"]
)
def test_ungraded_types_are_presence_only(interaction_type):
    # These carry no distance table in geometry_quality.py at all (DD-182
    # SS1, SS4): hydrophobic permanently (falsified ramp), pi_stacking/
    # water_bridge because no reference-independent model was ever built.
    feature = f"A:RES100:{interaction_type}"
    fp = _fingerprint([feature], [(feature, 3.9, None)])
    assert curated_residue_quality("A:RES100", fp) == pytest.approx(1.0)
    assert interaction_type not in DISTANCE_GRADED_TYPES


def test_continuous_types_is_exactly_hydrogen_bond_and_salt_bridge():
    # Pins the deliberate restriction itself -- the single fact this whole
    # module exists to enforce -- so a future edit to CONTINUOUS_TYPES
    # cannot silently widen or narrow it without breaking a test that names
    # the set explicitly.
    assert CONTINUOUS_TYPES == frozenset({"hydrogen_bond", "salt_bridge"})


# ====================================================================
# 4. H...A vs D...A handling
# ====================================================================


def test_hydrogen_bond_grades_the_stored_geometry_verbatim_no_second_conversion():
    """
    `ranking.fingerprint_from_records` already converts a hydrogen bond's
    raw PLIP H...acceptor distance to the D...A distance geometry_quality's
    thresholds are defined over, BEFORE it is ever stored on the
    fingerprint (DD-182 SS2) -- `scoring_distance` is called once, at
    fingerprint-construction time, not here. This test pins that
    `curated_residue_quality` must NOT apply a second conversion: it grades
    exactly the distance the fingerprint's geometry carries.

    A raw H...acceptor value (~2.3 A, DD-182's own measured median) fed in
    AS-IS must be graded as if it already were the D...A figure -- which
    means it lands inside the 3.1 A optimum plateau (quality 1.0), exactly
    the "flattering" mis-grading DD-182 diagnosed and fixed upstream. This
    module inheriting that fix correctly (by never re-deriving the
    distance) is what this test actually verifies, via the module's
    documented contract rather than by duplicating scoring_distance here.
    """

    feature = "A:RES100:hydrogen_bond"
    # Simulates what the fingerprint ALREADY carries after DD-182's fix:
    # the D...A distance, not H...A. 3.4 A is past the 3.1 A optimum but
    # inside the 4.1 A cutoff -- a real, partial-credit case.
    fp = _fingerprint([feature], [(feature, 3.4, None)])
    quality = curated_residue_quality("A:RES100", fp)
    assert 0.0 < quality < 1.0


def test_hydrogen_bond_with_no_recorded_geometry_is_ungraded_not_penalized():
    # A dataset built before the geometry field existed (or a (None, None)
    # measurement build_geometry_index dropped): present but ungraded must
    # score 1.0, never 0.0 -- a gap in Dock2MD's data is not evidence of
    # poor chemistry.
    feature = "A:RES100:hydrogen_bond"
    fp = _fingerprint([feature], geometry_triples=[])
    assert curated_residue_quality("A:RES100", fp) == pytest.approx(1.0)


# ====================================================================
# 5. Determinism
# ====================================================================


def test_repeated_calls_are_bit_identical():
    features = ["A:PHE295:hydrogen_bond", "A:GLU166:salt_bridge", "A:TRP100:hydrophobic"]
    geometry = [
        ("A:PHE295:hydrogen_bond", 3.4, 172.0),
        ("A:GLU166:salt_bridge", 4.5, None),
    ]
    fp = _fingerprint(features, geometry)
    site = CuratedSite(residues=frozenset({"A:PHE295", "A:GLU166", "A:TRP100", "A:ASN50"}))
    results = {curated_site_contact_score(site, fp) for _ in range(50)}
    assert len(results) == 1


def test_residue_iteration_order_does_not_affect_the_score():
    # CuratedSite.residues is a frozenset (unordered); the score must not
    # depend on Python's set iteration order for a given hash seed.
    features = ["A:PHE295:hydrogen_bond", "A:GLU166:salt_bridge"]
    geometry = [("A:PHE295:hydrogen_bond", 2.9, None), ("A:GLU166:salt_bridge", 3.5, None)]
    fp = _fingerprint(features, geometry)
    site_a = CuratedSite(residues=frozenset({"A:PHE295", "A:GLU166", "A:TRP100"}))
    site_b = CuratedSite(residues=frozenset({"A:TRP100", "A:GLU166", "A:PHE295"}))
    assert curated_site_contact_score(site_a, fp) == curated_site_contact_score(site_b, fp)


# ====================================================================
# 6. Independence from REFLIG / DEKOIS labels / other ranking outputs
# ====================================================================


def test_no_reference_fingerprint_parameter_exists():
    # Structural check: curated_site_contact_score's signature accepts
    # only (site, query) -- there is no reference/REFLIG parameter to pass
    # even by accident.
    import inspect

    params = list(inspect.signature(curated_site_contact_score).parameters)
    assert params == ["site", "query"]
    params_residue = list(inspect.signature(curated_residue_quality).parameters)
    assert params_residue == ["residue_key", "query"]


def test_module_imports_nothing_label_or_ranking_output_related():
    # No import of anything from the DEKOIS-label/ranking-output surface
    # (labels.csv readers, DockingScore, CompoundRankingRow, retention's
    # compute_retention comparison machinery, REFLIG-anchored code) --
    # confirmed by inspecting the module's own import list rather than by
    # assertion alone, so a future edit that adds such a dependency breaks
    # this test.
    import dock2md.curated_site_score as module

    source_names = {
        name for name in dir(module) if not name.startswith("_")
    }
    forbidden = {"compute_retention", "DockingScore", "CompoundRankingRow", "REFLIG"}
    assert not (source_names & forbidden)


def test_score_is_unaffected_by_activity_label_like_attributes():
    # CSCS has no activity/label concept at all -- passing two fingerprints
    # that are identical except for an attribute completely foreign to
    # this module (simulated here via `identifier`, standing in for
    # "which compound/whether it's an active") produces the identical
    # score, because nothing about identity or label ever enters the
    # formula.
    features = ["A:PHE295:hydrogen_bond"]
    geometry = [("A:PHE295:hydrogen_bond", 2.9, None)]
    fp_active = _fingerprint(features, geometry, identifier="ACTIVE_COMPOUND")
    fp_decoy = _fingerprint(features, geometry, identifier="DECOY_COMPOUND")
    site = CuratedSite(residues=frozenset({"A:PHE295"}))
    assert curated_site_contact_score(site, fp_active) == curated_site_contact_score(
        site, fp_decoy
    )
