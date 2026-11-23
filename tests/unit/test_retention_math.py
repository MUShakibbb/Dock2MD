"""
Unit tests for retention.py's compute_retention: exact-feature
retention, residue retention, per-category retention, and the
empty-reference not-applicable policy. Pure in-memory
InteractionFingerprint objects -- no files, no RDKit, no PLIP.
"""

from __future__ import annotations

from dock2md.fingerprint import FeaturePolicy, InteractionFingerprint, canonical_feature_key as K
from dock2md.retention import compute_retention

_DEFAULT_POLICY = FeaturePolicy.default()


def _fp(identifier: str, features: frozenset[str]) -> InteractionFingerprint:
    return InteractionFingerprint(
        identifier=identifier, pose=1, score_value=-10.0, features=features,
        chemistry_basis="reference_chemistry",
        feature_policy_id=_DEFAULT_POLICY.policy_id,
        feature_policy=_DEFAULT_POLICY.policy_string,
    )


def test_reference_and_residue_retention_with_interaction_type_switch():
    #
    # reference: PHE100 hydrogen_bond, SER101 hydrogen_bond, TRP200 hydrophobic
    # query:     PHE100 hydrogen_bond,                       TRP200 pi_stacking
    #
    reference = _fp("REF", frozenset({
        K("A", "PHE", 100, "hydrogen_bond"),
        K("A", "SER", 101, "hydrogen_bond"),
        K("A", "TRP", 200, "hydrophobic"),
    }))
    query = _fp("QRY", frozenset({
        K("A", "PHE", 100, "hydrogen_bond"),
        K("A", "TRP", 200, "pi_stacking"),
    }))

    result = compute_retention(query, reference)

    # exact-feature retention: only PHE100 hydrogen_bond survives -> 1/3
    assert result.reference_retention_fraction == 1 / 3

    # residue retention: PHE100 and TRP200 residues both still engaged -> 2/3
    # (TRP200's residue counts as retained even though its interaction
    # type switched from hydrophobic to pi_stacking)
    assert result.residue_retention_fraction == 2 / 3

    categories = result.category_retention

    # hydrogen_bond: reference had 2 (PHE100, SER101), query kept 1 -> 1/2
    assert categories["hydrogen_bond"].reference_count == 2
    assert categories["hydrogen_bond"].shared_count == 1
    assert categories["hydrogen_bond"].retention == 0.5

    # hydrophobic: reference had 1 (TRP200), query kept 0 -> real 0.0,
    # not blank, since the reference DID have a hydrophobic feature.
    assert categories["hydrophobic"].reference_count == 1
    assert categories["hydrophobic"].shared_count == 0
    assert categories["hydrophobic"].retention == 0.0

    # pi_stacking: reference had ZERO pi_stacking features at all, even
    # though the query GAINED one -- not-applicable (None), not 0.0.
    assert categories["pi_stacking"].reference_count == 0
    assert categories["pi_stacking"].shared_count == 0
    assert categories["pi_stacking"].retention is None


def test_empty_reference_retention_is_not_applicable():
    reference = _fp("REF", frozenset())
    query = _fp("QRY", frozenset({K("A", "PHE", 100, "hydrogen_bond")}))

    result = compute_retention(query, reference)

    assert result.reference_feature_count == 0
    assert result.reference_retention_fraction is None
    assert result.residue_retention_fraction is None

    for category in result.category_retention.values():
        assert category.reference_count == 0
        assert category.retention is None


def test_empty_query_against_nonempty_reference_is_real_zero():
    #
    # Distinguishes "reference had nothing" (not-applicable, tested
    # above) from "reference had something and the query lost all of
    # it" (a real, meaningful 0.0).
    #
    reference = _fp("REF", frozenset({K("A", "PHE", 100, "hydrogen_bond")}))
    query = _fp("QRY", frozenset())

    result = compute_retention(query, reference)

    assert result.reference_retention_fraction == 0.0
    assert result.residue_retention_fraction == 0.0
    assert result.category_retention["hydrogen_bond"].retention == 0.0


def test_self_comparison_is_perfect_retention():
    fp = _fp("SELF", frozenset({
        K("A", "PHE", 295, "hydrogen_bond"),
        K("A", "TRP", 286, "pi_stacking"),
    }))

    result = compute_retention(fp, fp)

    assert result.jaccard_similarity == 1.0
    assert result.reference_retention_fraction == 1.0
    assert result.residue_retention_fraction == 1.0
