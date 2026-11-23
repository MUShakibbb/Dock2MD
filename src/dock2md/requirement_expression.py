"""
requirement_expression.py

A small, composable, typed internal requirement-expression model --
the stable abstraction underneath the current flat `FeatureRequirement`
(retention.py), NOT yet wired into any CLI flag or public config.

Why this exists
----------------
The real DHODH benchmark surfaced rules the current flat exact-feature
ALL/ANY `FeatureRequirement` cannot express: residue engagement
regardless of interaction type, "A AND (B OR C)", and "polar-anchor
engagement AND hydrophobic-tunnel engagement" (an AND of two OR
groups). Forcing today's `--require-features`/`--require-mode`
contract to represent that logic would mean either enumerating every
satisfying exact-feature combination (not equivalent to real Boolean
logic, and potentially combinatorially large) or breaking backward
compatibility.

Per the explicit checkpoint boundary: this establishes the stable
internal expression + evaluator, proven correct by tests, and leaves
richer user-facing syntax (a CLI grammar, a YAML profile shape) for a
later checkpoint once a second real use case demands it. Nothing here
changes `evaluate_requirement`, `--require-features`, or any existing
CSV output -- it is purely additive and currently unreferenced by any
production orchestration path.

Two predicate kinds
--------------------
* `ExactFeaturePredicate`: satisfied iff the query fingerprint contains
  one specific canonical feature -- equivalent to one element of
  today's `FeatureRequirement.features`.
* `ResidueEngagementPredicate`: satisfied iff the query fingerprint
  contains ANY feature at the named residue, regardless of interaction
  type -- the "residue engagement" concept the benchmark asked for,
  which today's exact-feature model cannot express at all.

Composition
-----------
* `AllOf(children)`: satisfied iff every child predicate/group is
  satisfied (empty `AllOf` is vacuously satisfied).
* `AnyOf(children)`: satisfied iff at least one child predicate/group
  is satisfied (empty `AnyOf` is never satisfied).

Nesting `AllOf`/`AnyOf` arbitrarily expresses exactly the three
motivating benchmark rules:
    AllOf([ExactFeaturePredicate("A:GLN47:hydrogen_bond")])
        -- equivalent to today's single-feature ALL requirement.
    AllOf([ResidueEngagementPredicate("A:GLN47"),
           AnyOf([ResidueEngagementPredicate("A:ARG136"),
                  ResidueEngagementPredicate("A:TYR356")])])
        -- "GLN47 engaged AND (ARG136 engaged OR TYR356 engaged)".
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Union

from .fingerprint import InteractionFingerprint, parse_residue_key
from .retention import parse_feature_key


@dataclass(frozen=True, slots=True)
class ExactFeaturePredicate:
    """Satisfied iff `feature` is present in the query's exact feature set."""

    feature: str

    def __post_init__(self) -> None:
        parse_feature_key(self.feature)  # validates format; raises if malformed

    def evaluate(self, query: InteractionFingerprint) -> bool:
        return self.feature in query.features


@dataclass(frozen=True, slots=True)
class ResidueEngagementPredicate:
    """
    Satisfied iff the query engages the named residue via ANY
    interaction type -- the residue-level concept
    `validate_requirement_within_policy`'s exact-feature model cannot
    express.
    """

    residue: str  # e.g. "A:GLN47"

    def __post_init__(self) -> None:
        parse_residue_key(self.residue)  # validates format; raises if malformed

    def evaluate(self, query: InteractionFingerprint) -> bool:
        target = parse_residue_key(self.residue)
        for feature in query.features:
            identity = parse_feature_key(feature)
            if (identity.chain, identity.resname, identity.resnum) == (
                target.chain, target.resname, target.resnum,
            ):
                return True
        return False


Predicate = Union[ExactFeaturePredicate, ResidueEngagementPredicate]
Expression = Union[Predicate, "AllOf", "AnyOf"]


@dataclass(frozen=True, slots=True)
class AllOf:
    """Satisfied iff every child expression is satisfied (vacuously true if empty)."""

    children: tuple[Expression, ...]

    def evaluate(self, query: InteractionFingerprint) -> bool:
        return all(child.evaluate(query) for child in self.children)


@dataclass(frozen=True, slots=True)
class AnyOf:
    """Satisfied iff at least one child expression is satisfied (never true if empty)."""

    children: tuple[Expression, ...]

    def evaluate(self, query: InteractionFingerprint) -> bool:
        return any(child.evaluate(query) for child in self.children)


def evaluate_expression(expression: Expression, query: InteractionFingerprint) -> bool:
    """The one evaluator entry point -- never re-implemented ad hoc at a call site."""
    return expression.evaluate(query)


# ==========================================================
# Detailed evaluation (additive -- DD-050 §3; does NOT change
# evaluate_expression's existing bare-bool contract)
# ==========================================================


@dataclass(frozen=True, slots=True)
class EligibilityTrace:
    """
    One expression's detailed evaluation outcome: whether it passed and,
    if not, a deterministic, human-readable reason suitable for the
    `interaction_eligibility_failure_reason` output column. `reason` is
    the empty string exactly when `passed` is `True`.
    """

    passed: bool
    reason: str


def describe_expression(expression: Expression) -> str:
    """
    A canonical, deterministic, YAML-vocabulary description of what an
    expression REQUIRES (never internal class names) -- used both to
    explain an unmet `any_of` group and as a stable label. Child order
    is the declared order (expressions are frozen tuples), so the string
    is deterministic.
    """

    if isinstance(expression, ExactFeaturePredicate):
        return f"feature {expression.feature}"
    if isinstance(expression, ResidueEngagementPredicate):
        return f"residue {expression.residue} engaged"
    if isinstance(expression, AllOf):
        return "all_of(" + ", ".join(describe_expression(c) for c in expression.children) + ")"
    if isinstance(expression, AnyOf):
        return "any_of(" + ", ".join(describe_expression(c) for c in expression.children) + ")"
    raise TypeError(f"Unknown expression type: {type(expression).__name__}")


def evaluate_expression_detailed(
    expression: Expression, query: InteractionFingerprint
) -> EligibilityTrace:
    """
    Evaluate `expression` against `query`, returning a structured
    `EligibilityTrace` with a deterministic failure reason. Reuses each
    node's own `evaluate` for the pass/fail decision (so this can never
    disagree with `evaluate_expression`), adding only the reason string.

    Reason grammar (deterministic, declared-child order):
      * unmet predicate       -> "missing <description>"
      * unmet all_of          -> the unmet children's reasons, joined by "; "
      * unmet any_of          -> "none satisfied of: <d1> | <d2> | ..."
    """

    if isinstance(expression, (ExactFeaturePredicate, ResidueEngagementPredicate)):
        passed = expression.evaluate(query)
        return EligibilityTrace(passed, "" if passed else f"missing {describe_expression(expression)}")

    if isinstance(expression, AllOf):
        child_traces = [evaluate_expression_detailed(c, query) for c in expression.children]
        unmet = [t.reason for t in child_traces if not t.passed]
        if not unmet:
            return EligibilityTrace(True, "")
        return EligibilityTrace(False, "; ".join(unmet))

    if isinstance(expression, AnyOf):
        child_traces = [evaluate_expression_detailed(c, query) for c in expression.children]
        if any(t.passed for t in child_traces):
            return EligibilityTrace(True, "")
        options = " | ".join(describe_expression(c) for c in expression.children)
        return EligibilityTrace(False, f"none satisfied of: {options}")

    raise TypeError(f"Unknown expression type: {type(expression).__name__}")


def compile_flat_requirement(features: frozenset[str], mode: str) -> Expression:
    """
    Compiles today's flat `FeatureRequirement` shape (a set of exact
    features + "all"/"any" mode) into this expression model --
    demonstrates that the existing, unmodified `--require-features`/
    `--require-mode` contract is a strict subset of what this model can
    express, so a future CLI/YAML surface could compile the current
    flags into this representation without changing their meaning.
    """
    predicates: tuple[Expression, ...] = tuple(ExactFeaturePredicate(f) for f in sorted(features))
    if mode == "all":
        return AllOf(predicates)
    if mode == "any":
        return AnyOf(predicates)
    raise ValueError(f"mode must be 'all' or 'any', got {mode!r}.")
