"""
Unit tests for requirement_expression.py -- the stable internal
composable requirement model (NOT wired to any CLI flag yet).

Proves:
1. The three motivating DHODH-benchmark rules the flat exact-feature
   ALL/ANY FeatureRequirement cannot express are all representable.
2. compile_flat_requirement() round-trips today's flat contract exactly
   (existing --require-features/--require-mode semantics preserved).
"""

from __future__ import annotations

import pytest

from dock2md.exceptions import FingerprintDatasetError
from dock2md.fingerprint import FeaturePolicy, InteractionFingerprint
from dock2md.requirement_expression import (
    AllOf,
    AnyOf,
    ExactFeaturePredicate,
    ResidueEngagementPredicate,
    compile_flat_requirement,
    evaluate_expression,
)

_POLICY = FeaturePolicy.default()


def _fp(features):
    return InteractionFingerprint(
        identifier="q", pose=1, score_value=-10.0, features=frozenset(features),
        chemistry_basis="reference_chemistry",
        feature_policy_id=_POLICY.policy_id, feature_policy=_POLICY.policy_string,
    )


def test_exact_feature_predicate():
    predicate = ExactFeaturePredicate("A:GLN47:hydrogen_bond")
    assert evaluate_expression(predicate, _fp(["A:GLN47:hydrogen_bond"]))
    assert not evaluate_expression(predicate, _fp(["A:GLN47:hydrophobic"]))


def test_exact_feature_predicate_rejects_malformed_feature():
    with pytest.raises(FingerprintDatasetError):
        ExactFeaturePredicate("not-a-feature")


def test_residue_engagement_predicate_any_interaction_type():
    predicate = ResidueEngagementPredicate("A:GLN47")
    assert evaluate_expression(predicate, _fp(["A:GLN47:hydrophobic"]))
    assert evaluate_expression(predicate, _fp(["A:GLN47:hydrogen_bond"]))
    assert not evaluate_expression(predicate, _fp(["A:ARG136:hydrogen_bond"]))


def test_residue_engagement_predicate_rejects_malformed_residue():
    with pytest.raises(FingerprintDatasetError):
        ResidueEngagementPredicate("not-a-residue")


def test_rule_1_gln47_and_arg136_or_tyr356():
    """GLN47 AND (ARG136 OR TYR356) -- unexpressable by flat ALL/ANY."""
    rule = AllOf((
        ResidueEngagementPredicate("A:GLN47"),
        AnyOf((
            ResidueEngagementPredicate("A:ARG136"),
            ResidueEngagementPredicate("A:TYR356"),
        )),
    ))

    assert evaluate_expression(rule, _fp(["A:GLN47:hydrogen_bond", "A:ARG136:salt_bridge"]))
    assert evaluate_expression(rule, _fp(["A:GLN47:hydrogen_bond", "A:TYR356:pi_stacking"]))
    assert not evaluate_expression(rule, _fp(["A:GLN47:hydrogen_bond"]))  # neither anchor
    assert not evaluate_expression(rule, _fp(["A:ARG136:salt_bridge"]))  # no GLN47


def test_rule_2_residue_engagement_regardless_of_type():
    """Residue engagement, any interaction type -- unexpressable by exact features alone."""
    rule = ResidueEngagementPredicate("A:PHE62")
    assert evaluate_expression(rule, _fp(["A:PHE62:pi_stacking"]))
    assert evaluate_expression(rule, _fp(["A:PHE62:hydrophobic"]))


def test_rule_3_polar_anchor_and_hydrophobic_tunnel():
    """polar-anchor engagement AND hydrophobic-tunnel engagement -- an AND of two OR groups."""
    rule = AllOf((
        AnyOf((
            ResidueEngagementPredicate("A:GLN47"),
            ResidueEngagementPredicate("A:ARG136"),
        )),
        AnyOf((
            ResidueEngagementPredicate("A:LEU46"),
            ResidueEngagementPredicate("A:ALA55"),
        )),
    ))

    assert evaluate_expression(rule, _fp(["A:GLN47:hydrogen_bond", "A:LEU46:hydrophobic"]))
    assert not evaluate_expression(rule, _fp(["A:GLN47:hydrogen_bond"]))  # no tunnel contact
    assert not evaluate_expression(rule, _fp(["A:LEU46:hydrophobic"]))  # no polar anchor


def test_compile_flat_requirement_all_mode_matches_existing_semantics():
    expr = compile_flat_requirement(frozenset({"A:GLN47:hydrogen_bond", "A:ARG136:salt_bridge"}), "all")
    assert isinstance(expr, AllOf)
    assert evaluate_expression(expr, _fp(["A:GLN47:hydrogen_bond", "A:ARG136:salt_bridge", "A:X1:hydrophobic"]))
    assert not evaluate_expression(expr, _fp(["A:GLN47:hydrogen_bond"]))  # missing one


def test_compile_flat_requirement_any_mode_matches_existing_semantics():
    expr = compile_flat_requirement(frozenset({"A:GLN47:hydrogen_bond", "A:ARG136:salt_bridge"}), "any")
    assert isinstance(expr, AnyOf)
    assert evaluate_expression(expr, _fp(["A:GLN47:hydrogen_bond"]))
    assert not evaluate_expression(expr, _fp(["A:X1:hydrophobic"]))


def test_compile_flat_requirement_rejects_invalid_mode():
    with pytest.raises(ValueError):
        compile_flat_requirement(frozenset({"A:GLN47:hydrogen_bond"}), "bogus")


def test_empty_allof_vacuously_true():
    assert evaluate_expression(AllOf(()), _fp([]))


def test_empty_anyof_never_true():
    assert not evaluate_expression(AnyOf(()), _fp([]))
