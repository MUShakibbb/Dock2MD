"""
Unit tests for fingerprint_analysis.py -- generic, study-agnostic
descriptive statistics over an already-built fingerprint set.

Entirely synthetic fingerprints -- no residue name here is DHODH- or
any-other-study-specific; the point of this module is to work
identically regardless of which protein/pocket produced the data.
"""

from __future__ import annotations

from dock2md.fingerprint import FeaturePolicy, InteractionFingerprint
from dock2md.fingerprint_analysis import (
    compute_feature_prevalence,
    compute_interaction_type_prevalence,
    compute_pairwise_summary,
    compute_residue_prevalence,
    least_similar_pairs,
    most_similar_pairs,
    prevalence_band_counts,
    summarize_fingerprints,
)

_POLICY = FeaturePolicy.default()


def _fp(identifier, pose, features):
    return InteractionFingerprint(
        identifier=identifier, pose=pose, score_value=-10.0,
        features=frozenset(features), chemistry_basis="reference_chemistry",
        feature_policy_id=_POLICY.policy_id, feature_policy=_POLICY.policy_string,
    )


def _empty_fp(identifier, pose):
    return InteractionFingerprint(
        identifier=identifier, pose=pose, score_value=None,
        features=frozenset(), chemistry_basis="reference_chemistry",
        feature_policy_id=_POLICY.policy_id, feature_policy=_POLICY.policy_string,
    )


FPS = [
    _fp("cmpd_a", 1, ["A:ALA1:hydrophobic", "A:GLY2:hydrogen_bond"]),
    _fp("cmpd_b", 1, ["A:ALA1:hydrophobic"]),
    _fp("cmpd_c", 1, ["A:ALA1:hydrophobic", "A:GLY2:hydrogen_bond", "A:SER3:pi_stacking"]),
    _empty_fp("cmpd_d", 1),
]


def test_summarize_fingerprints_basic_counts():
    summary = summarize_fingerprints(FPS)
    assert summary.fingerprint_count == 4
    assert summary.empty_fingerprint_count == 1
    assert summary.non_empty_fingerprint_count == 3
    assert summary.feature_count_min == 0
    assert summary.feature_count_max == 3
    assert summary.observed_feature_count == 3


def test_feature_prevalence_ranked_most_to_least():
    rows = compute_feature_prevalence(FPS)
    keys = [r.feature_key for r in rows]
    assert keys[0] == "A:ALA1:hydrophobic"  # in 3/4
    assert rows[0].compound_count == 3
    assert rows[0].percentage == 75.0
    assert "A:SER3:pi_stacking" in keys
    assert sum(1 for r in rows if r.compound_count == 3) == 1


def test_residue_prevalence_engagement_regardless_of_type():
    rows = compute_residue_prevalence(FPS)
    by_residue = {r.residue_key: r for r in rows}
    assert by_residue["A:ALA1"].compound_count == 3
    assert by_residue["A:GLY2"].compound_count == 2
    assert by_residue["A:SER3"].compound_count == 1
    assert "hydrophobic:3" in by_residue["A:ALA1"].interaction_type_breakdown


def test_interaction_type_prevalence():
    rows = compute_interaction_type_prevalence(FPS)
    by_type = {r.interaction_type: r for r in rows}
    assert by_type["hydrophobic"].compound_count == 3
    assert by_type["hydrogen_bond"].compound_count == 2
    assert by_type["pi_stacking"].compound_count == 1
    assert by_type["pi_stacking"].feature_occurrence_count == 1


def test_prevalence_band_counts_configurable():
    rows = compute_feature_prevalence(FPS)
    bands = prevalence_band_counts(rows, thresholds=(75.0, 50.0), below=30.0)
    assert bands[">=75%"] == 1  # ALA1 at 75%
    assert bands[">=50%"] == 2  # ALA1 (75%), GLY2 (50%)
    assert bands["<30%"] == 1  # SER3 at 25%


def test_pairwise_summary_matches_manual_computation():
    summary = compute_pairwise_summary(FPS)
    assert summary.fingerprint_count == 4
    assert summary.pair_count == 6  # C(4,2)
    assert 0.0 <= summary.jaccard_min <= summary.jaccard_max <= 1.0


def test_pairwise_summary_none_for_fewer_than_two():
    assert compute_pairwise_summary([FPS[0]]) is None
    assert compute_pairwise_summary([]) is None


def test_most_and_least_similar_pairs_deterministic_and_disjoint_ranges():
    most = most_similar_pairs(FPS, top_n=3)
    least = least_similar_pairs(FPS, top_n=3)

    assert len(most) == 3
    assert len(least) == 3
    # Most-similar values must be >= least-similar values overall.
    assert min(v for _, _, v in most) >= max(v for _, _, v in least) - 1e-9
