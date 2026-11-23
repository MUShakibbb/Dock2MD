"""
Unit tests for evaluate_expression_detailed (DD-050 §3).

Proves: the detailed trace never disagrees with the existing bare-bool
evaluate_expression, and produces a deterministic, explainable failure
reason using YAML vocabulary (never internal class names).
"""

from __future__ import annotations

from dock2md.fingerprint import FeaturePolicy, InteractionFingerprint
from dock2md.requirement_expression import (
    AllOf,
    AnyOf,
    ExactFeaturePredicate,
    ResidueEngagementPredicate,
    evaluate_expression,
    evaluate_expression_detailed,
)

_POLICY = FeaturePolicy.default()


def _fp(features):
    return InteractionFingerprint(
        identifier="q", pose=1, score_value=-10.0, features=frozenset(features),
        chemistry_basis="reference_chemistry",
        feature_policy_id=_POLICY.policy_id, feature_policy=_POLICY.policy_string,
    )


def test_detailed_agrees_with_bare_bool():
    rule = AllOf((
        ResidueEngagementPredicate("A:GLN47"),
        AnyOf((ResidueEngagementPredicate("A:ARG136"), ResidueEngagementPredicate("A:TYR356"))),
    ))
    for fp in (
        _fp(["A:GLN47:hydrogen_bond", "A:ARG136:salt_bridge"]),
        _fp(["A:GLN47:hydrogen_bond"]),
        _fp([]),
        _fp(["A:ARG136:salt_bridge"]),
    ):
        assert evaluate_expression_detailed(rule, fp).passed == evaluate_expression(rule, fp)


def test_pass_has_empty_reason():
    trace = evaluate_expression_detailed(
        ExactFeaturePredicate("A:ASP123:hydrogen_bond"), _fp(["A:ASP123:hydrogen_bond"])
    )
    assert trace.passed is True
    assert trace.reason == ""


def test_missing_exact_feature_reason():
    trace = evaluate_expression_detailed(
        ExactFeaturePredicate("A:ASP123:hydrogen_bond"), _fp(["A:ASP123:hydrophobic"])
    )
    assert trace.passed is False
    assert trace.reason == "missing feature A:ASP123:hydrogen_bond"


def test_missing_residue_reason():
    trace = evaluate_expression_detailed(ResidueEngagementPredicate("A:HIS57"), _fp(["A:ASP123:hydrogen_bond"]))
    assert trace.passed is False
    assert trace.reason == "missing residue A:HIS57 engaged"


def test_allof_reports_only_unmet_children_in_order():
    rule = AllOf((
        ResidueEngagementPredicate("A:GLN47"),      # satisfied
        ResidueEngagementPredicate("A:ARG136"),     # unmet
        ResidueEngagementPredicate("A:TYR356"),     # unmet
    ))
    trace = evaluate_expression_detailed(rule, _fp(["A:GLN47:hydrogen_bond"]))
    assert trace.passed is False
    # Deterministic, declared order, only the unmet ones.
    assert trace.reason == "missing residue A:ARG136 engaged; missing residue A:TYR356 engaged"


def test_anyof_failure_lists_all_options():
    rule = AnyOf((ResidueEngagementPredicate("A:ARG136"), ResidueEngagementPredicate("A:TYR356")))
    trace = evaluate_expression_detailed(rule, _fp(["A:GLN47:hydrogen_bond"]))
    assert trace.passed is False
    assert trace.reason == "none satisfied of: residue A:ARG136 engaged | residue A:TYR356 engaged"


def test_deterministic_repeated_evaluation():
    rule = AllOf((
        AnyOf((ResidueEngagementPredicate("A:GLN47"), ResidueEngagementPredicate("A:ARG136"))),
        ResidueEngagementPredicate("A:LEU46"),
    ))
    fp = _fp(["A:X1:hydrophobic"])
    reasons = {evaluate_expression_detailed(rule, fp).reason for _ in range(5)}
    assert len(reasons) == 1  # stable
