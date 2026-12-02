"""
ranking.py

Compound-level ranking layer for the master Dock2MD workflow
(DD-049 / DD-050). Pure math/model over already-computed per-compound
data -- no file I/O for scores/interactions, no engine execution, no
PLIP. Given one `CompoundRankingRow` per compound (assembled by
`RunEngine` from the existing docking-score, reconstruction, and PLIP
outputs), this module:

  * computes the frozen v1 ranking METRICS (DD-049 table), each with an
    engine-owned or fixed DIRECTION and an explicit missing-value rule;
  * selects a compound's REPRESENTATIVE physical pose by a declared,
    score-based primary metric -- generalizing `score_selection.py`'s
    existing compound-mode best-pose logic to a metric/direction rather
    than always the adapter's native `DockingScore` (DD-050 §8);
  * ranks the ELIGIBLE population by a named STRATEGY
    (`single`/`lexicographic`/`rank_sum`/`weighted_rank_sum`), never one
    opaque invented "Dock2MD score";
  * writes the explainable `final_ranking.csv` (one row per compound).

What this module deliberately does NOT do: invent a scoring function,
add energetic interaction bonuses, sum raw scores across incompatible
scales, or bypass the retention/fingerprint compatibility guards (it
reuses `retention.compute_retention`, DD-050 §6).

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import csv
import json
import math
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable, Optional

from .docking_scores import DockingScoreRecord
from .fingerprint import (
    FeaturePolicy,
    InteractionFingerprint,
    build_geometry_index,
    canonical_feature_key,
    parse_residue_key,
)
from .geometry_quality import (
    best_quality_within_range,
    quality_against_reference,
    scoring_distance,
)
from .gnina_parser import REMARK_CNNAFFINITY, REMARK_CNNSCORE, REMARK_MINIMIZED_AFFINITY
from .interaction_profile import curated_profile_coverage, is_curated_profile
from .models import DockingScore, ScoreDirection
from .requirement_expression import Expression, describe_expression
from .curated_site_score import CuratedSite, curated_site_contact_score
from .retention import RetentionComparison, compute_retention, parse_feature_key
from .utils import ChemistryBasis


class RankingError(Exception):
    """A ranking-layer configuration or data error (raised, never silently degraded)."""


# ==========================================================
# Metric vocabulary (frozen v1 -- DD-049)
# ==========================================================

METRIC_DOCKING_SCORE = "docking_score"
METRIC_DOCKING_SCORE_PER_HEAVY_ATOM = "docking_score_per_heavy_atom"
METRIC_KEY_CONTACT_SATISFACTION = "key_contact_satisfaction"
METRIC_FINGERPRINT_SIMILARITY = "fingerprint_similarity"
METRIC_CNN_SCORE = "cnn_score"
METRIC_CNN_AFFINITY = "cnn_affinity"
METRIC_MINIMIZED_AFFINITY = "minimized_affinity"
# DD-074B: 'binding_requirements.mode: penalize' (docs/RANKING_REDESIGN_PROPOSAL.md
# §6a) -- the fraction of configured essential residues a compound's
# representative pose actually satisfies. Reachable ONLY when
# `mode: penalize` is configured (workflow_config.py); has no meaning at
# all under the default `mode: filter`, where a failing compound is
# excluded before ranking runs instead. Same real formula
# `KeyContactSet.satisfaction` already computes for
# key_contact_satisfaction/important_residue_coverage (weighted mean of
# per-residue booleans, here with every weight fixed at 1.0) -- no new
# mathematical machinery, per explicit project-owner constraint.
METRIC_ESSENTIAL_RESIDUE_SATISFACTION = "essential_residue_satisfaction"
# DD-074C: the two genuinely new metrics from
# docs/RANKING_REDESIGN_PROPOSAL.md §1/§6 -- both cheap filters over
# `CompoundRankingRow.query_fingerprint.features`, already-present data.
# `hydrogen_bonds` is a real, single-pose COUNT of ':hydrogen_bond'-suffixed
# feature keys -- a specific, literature-characterized interaction type,
# deliberately distinct from DD-049's rejected generic `interaction_count`
# (§6: "more interactions of any kind" stays rejected; a named,
# specific interaction type is a different claim).
METRIC_HYDROGEN_BONDS = "hydrogen_bonds"
# `binding_site_coverage` is the unweighted fraction of a declared
# `ranking.binding_site.residues` list actually engaged (any interaction
# type) by the pose -- same real KeyContactSet.satisfaction formula as
# essential_residue_satisfaction/important_residue_coverage, every
# residue weight fixed at 1.0 (binding_site.residues carries no per-
# residue weight field, unlike important_residues).
METRIC_BINDING_SITE_COVERAGE = "binding_site_coverage"
# D4 (2026-08-26 reconciliation, curated_site_score.py): the curated-site
# contact score (CSCS) -- NOT part of DD-049's frozen v1 vocabulary. Its DD
# (DD-198) closed NEGATIVE: in its own specified test, adding it to CNNscore
# did not improve enrichment (13/19 targets worse). It stays wired only as
# the implementation of that frozen result; no template or YAML enables it.
# Reference-independent (unlike fingerprint_similarity) and restricted to
# the two interaction types
# DD-182 found defensible for continuous grading -- see
# curated_site_score.py's module docstring for the full rationale.
METRIC_CURATED_SITE_CONTACT_SCORE = "curated_site_contact_score"

# GNINA-only metrics -> the real REMARK term name each reads (gnina_parser).
GNINA_METRIC_TERMS: dict[str, str] = {
    METRIC_CNN_SCORE: REMARK_CNNSCORE,
    METRIC_CNN_AFFINITY: REMARK_CNNAFFINITY,
    METRIC_MINIMIZED_AFFINITY: REMARK_MINIMIZED_AFFINITY,
}

# Fixed directions for the non-native-docking-score metrics. `docking_score`
# and `docking_score_per_heavy_atom` are engine-owned (resolved per-row
# from the `DockingScore` itself), so they are intentionally absent here.
_FIXED_METRIC_DIRECTIONS: dict[str, ScoreDirection] = {
    METRIC_KEY_CONTACT_SATISFACTION: ScoreDirection.HIGHER_IS_BETTER,
    METRIC_FINGERPRINT_SIMILARITY: ScoreDirection.HIGHER_IS_BETTER,
    METRIC_CNN_SCORE: ScoreDirection.HIGHER_IS_BETTER,
    METRIC_CNN_AFFINITY: ScoreDirection.HIGHER_IS_BETTER,
    METRIC_MINIMIZED_AFFINITY: ScoreDirection.LOWER_IS_BETTER,
    METRIC_ESSENTIAL_RESIDUE_SATISFACTION: ScoreDirection.HIGHER_IS_BETTER,
    METRIC_HYDROGEN_BONDS: ScoreDirection.HIGHER_IS_BETTER,
    METRIC_BINDING_SITE_COVERAGE: ScoreDirection.HIGHER_IS_BETTER,
    METRIC_CURATED_SITE_CONTACT_SCORE: ScoreDirection.HIGHER_IS_BETTER,
}

GNINA_ONLY_METRICS = frozenset(GNINA_METRIC_TERMS)
INTERACTION_DERIVED_METRICS = frozenset(
    {METRIC_KEY_CONTACT_SATISFACTION, METRIC_FINGERPRINT_SIMILARITY,
     METRIC_ESSENTIAL_RESIDUE_SATISFACTION, METRIC_HYDROGEN_BONDS,
     METRIC_BINDING_SITE_COVERAGE, METRIC_CURATED_SITE_CONTACT_SCORE}
)
ALL_METRICS = frozenset(
    {
        METRIC_DOCKING_SCORE,
        METRIC_DOCKING_SCORE_PER_HEAVY_ATOM,
        METRIC_KEY_CONTACT_SATISFACTION,
        METRIC_FINGERPRINT_SIMILARITY,
        METRIC_ESSENTIAL_RESIDUE_SATISFACTION,
        METRIC_HYDROGEN_BONDS,
        METRIC_BINDING_SITE_COVERAGE,
        METRIC_CURATED_SITE_CONTACT_SCORE,
    }
    | GNINA_ONLY_METRICS
)

# Metrics eligible to be the representative-pose PRIMARY metric: they are
# computable per-pose from the score records alone, before any single pose
# is reconstructed/PLIP'd. Interaction-derived metrics cannot (they would
# require per-pose PLIP of every pose), so they are rejected as a primary
# metric at config-validation time (workflow_config.py).
POSE_SELECTABLE_METRICS = frozenset(ALL_METRICS - INTERACTION_DERIVED_METRICS)


# ==========================================================
# Key-contact set (reuses the requirement-expression predicate model)
# ==========================================================


@dataclass(frozen=True, slots=True)
class GeometryScoring:
    """
    DD-179: which metrics grade interaction GEOMETRY as well as presence.

    One object rather than two loose booleans threaded through every ranking
    signature, and its default is "off everywhere" -- so any call site that
    has not been taught about geometry keeps today's behaviour instead of
    silently opting in.
    """

    important_residues: bool = False
    interaction_similarity: bool = False

    @property
    def any_enabled(self) -> bool:
        return self.important_residues or self.interaction_similarity


#: The default everywhere. Named so call sites read as a deliberate "off".
GEOMETRY_OFF = GeometryScoring()


def _feature_pair_quality(
    feature_key: str,
    query: InteractionFingerprint,
    reference: InteractionFingerprint,
) -> float:
    """
    DD-179 Path A: how closely the query reproduces the REFERENCE's observed
    geometry for one shared feature, falling back to the literature range
    when the reference has no measurement for it.

    Best-over-pairs, for the same reason `_contact_geometry_quality` takes a
    max: either side can hold several measurements collapsing to one feature
    key, and the pose should be credited with its best reproduction of the
    reference rather than an arbitrary pairing.
    """

    query_measurements = query.geometry_for(feature_key)
    reference_measurements = reference.geometry_for(feature_key)
    interaction_type = parse_feature_key(feature_key).interaction_type

    if not query_measurements:
        # Shared, so it is present; we simply cannot grade it. Present but
        # ungraded must score as a full match, never as a poor one.
        return 1.0

    if not reference_measurements:
        # Approved edge case: a reference predating the geometry columns
        # degrades to the literature range rather than scoring 0 -- the gap
        # is in the REFERENCE, and the candidate must not pay for it.
        try:
            return best_quality_within_range(
                interaction_type, tuple(d for d, _a in query_measurements)
            )
        except ValueError as exc:
            raise RankingError(str(exc)) from exc

    return max(
        quality_against_reference(
            candidate_distance=q_distance,
            reference_distance=r_distance,
            interaction_type=interaction_type,
        )
        for q_distance, _q_angle in query_measurements
        for r_distance, _r_angle in reference_measurements
    )


def geometry_weighted_similarity(
    query: InteractionFingerprint,
    reference: InteractionFingerprint,
    *,
    use_geometry: bool = False,
) -> float:
    """
    `interaction_similarity`, optionally graded by geometry (DD-179).

    Off: exactly the Jaccard overlap `|Q ∩ R| / |Q ∪ R|` it has always been.
    On: the intersection is weighted by how well each shared feature
    reproduces the reference's geometry -- `Σ q(f) / |Q ∪ R|` over shared
    features.

    The shape is chosen so the two agree by construction: every `q(f) ≤ 1`,
    so the geometry-weighted value can only be lower, is still bounded by 1,
    and is IDENTICAL to Jaccard when every shared feature reproduces the
    reference perfectly. Features present on only one side contribute
    nothing to the numerator and still count in the denominator, exactly as
    before -- geometry grades the matches, it does not change what counts as
    a match.

    `compute_retention` is called either way, never bypassed: it is the
    guarded path that enforces matching chemistry basis and FeaturePolicy
    before two fingerprints are ever compared (DD-050 §6).
    """

    retention = compute_retention(query, reference)
    if not use_geometry:
        return retention.jaccard_similarity

    union = query.features | reference.features
    if not union:
        # Two empty fingerprints: keep whatever convention retention already
        # defines for that, rather than inventing a second answer here.
        return retention.jaccard_similarity

    shared = query.features & reference.features
    return sum(_feature_pair_quality(f, query, reference) for f in shared) / len(union)


def matched_feature_keys(predicate, query: InteractionFingerprint) -> tuple[str, ...]:
    """
    DD-179: which of the query's features actually satisfied this predicate.

    `Expression.evaluate` answers yes/no, which is all presence-based scoring
    ever needed. Grading geometry needs to know WHICH interaction was graded,
    and the two leaf predicates key contacts compile to answer that directly:
    an exact-feature predicate names one feature key, and a residue-engagement
    predicate matches every feature on that residue whatever its type.

    Deliberately shallow -- `all_of`/`any_of` nesting is a
    `complex_requirements` concept, not something `_compile_contact_expression`
    ever produces for a key contact. A nested predicate returns no keys, so
    geometry degrades to "ungraded" (quality 1.0) rather than guessing which
    branch of an AND/OR was responsible for the match.
    """

    feature = getattr(predicate, "feature", None)
    if feature is not None:
        return (feature,) if feature in query.features else ()

    # DD-507: ResidueEngagementPredicate stores its residue token on `.residue`
    # (not `.residue_key`). Match via parsed (chain, resname, resnum) tuples
    # exactly like `ResidueEngagementPredicate.evaluate` so both canonical YAML
    # tokens and non-canonical Python-API tokens (e.g. "A:ASP0123") agree.
    residue_token = getattr(predicate, "residue", None)
    if residue_token is not None:
        target = parse_residue_key(residue_token)
        target_tuple = (target.chain, target.resname, target.resnum)
        return tuple(
            sorted(
                f for f in query.features
                if (
                    (ident := parse_feature_key(f)).chain,
                    ident.resname,
                    ident.resnum,
                ) == target_tuple
            )
        )

    return ()


def _contact_geometry_quality(predicate, query: InteractionFingerprint) -> float:
    """
    Geometric quality in [0, 1] for one satisfied key contact.

    Takes the BEST quality among the features that satisfied the predicate
    (DD-179's approved rule): when a contact names a residue without naming
    an interaction type, several interactions can satisfy it, and grading the
    pose on its worst incidental contact with a residue the user explicitly
    asked about would punish exactly the poses that engage it most.

    Returns 1.0 when nothing can be graded -- an ungraded interaction type, a
    fingerprint with no geometry, a nested predicate. Ungraded must never read
    as "bad", or switching geometry on would silently down-rank every pose
    whose interactions Dock2MD cannot yet grade.
    """

    keys = matched_feature_keys(predicate, query)
    if not keys:
        return 1.0

    best = 0.0
    graded_anything = False
    for key in keys:
        measurements = query.geometry_for(key)
        if not measurements:
            # Present but unmeasured: it satisfied the contact, so it must not
            # score 0 for a gap in the DATA.
            best = max(best, 1.0)
            graded_anything = True
            continue
        interaction_type = parse_feature_key(key).interaction_type
        try:
            best = max(
                best,
                best_quality_within_range(
                    interaction_type, tuple(d for d, _angle in measurements)
                ),
            )
        except ValueError as exc:
            raise RankingError(str(exc)) from exc
        graded_anything = True

    return best if graded_anything else 1.0


@dataclass(frozen=True, slots=True)
class KeyContact:
    """One weighted key contact: an eligibility-style predicate + weight."""

    predicate: Expression
    weight: float = 1.0


@dataclass(frozen=True, slots=True)
class KeyContactSet:
    """
    A configured `key_contact_satisfaction` definition (DD-050 §4).

    Self-validating: a non-empty contact list, finite non-negative
    weights, and a strictly-positive total weight -- an empty set or a
    zero total weight is a hard configuration error, never a silent
    `0/0`.
    """

    contacts: tuple[KeyContact, ...]

    def __post_init__(self) -> None:
        if not self.contacts:
            raise RankingError(
                "key_contact_satisfaction requires at least one contact -- "
                "an empty key-contact set is rejected (never a 0/0 ratio)."
            )
        total = 0.0
        for contact in self.contacts:
            w = contact.weight
            if not isinstance(w, (int, float)) or math.isnan(w) or math.isinf(w):
                raise RankingError(f"key-contact weight must be finite, got {w!r}.")
            if w < 0:
                raise RankingError(f"key-contact weight must be non-negative, got {w!r}.")
            total += w
        if total <= 0:
            raise RankingError(
                "key-contact total weight must be > 0 (all weights summed to "
                f"{total})."
            )

    def satisfaction(
        self, query: InteractionFingerprint, *, use_geometry: bool = False,
    ) -> float:
        """
        Weighted satisfaction fraction in [0, 1]:
        `Σ(weightᵢ·satisfiedᵢ) / Σ(weightᵢ)` (unweighted is the special
        case where every weight is 1.0). Each contact is satisfied iff
        its predicate holds against the query fingerprint.

        DD-179, `use_geometry=True`: each satisfied contact is additionally
        scaled by how good its geometry is, giving
        `Σ(weightᵢ·satisfiedᵢ·qualityᵢ) / Σ(weightᵢ)`.

        Three properties make this safe to add to a shipped metric:

        * With `use_geometry=False`, `qualityᵢ` is never computed and the
          arithmetic is bit-identical to what it always was. This is the
          default and it is what every existing run gets.
        * An unsatisfied contact contributes 0 either way -- quality only
          ever scales a term that is already present, so "absent scores 0"
          needs no separate rule.
        * `qualityᵢ ≤ 1`, so the result stays in [0, 1] and the metric keeps
          its meaning and its range.

        Quality here is always the literature-range path: `important_
        residues` is the metric used WITHOUT a reference compound, so there
        is no observed geometry to anchor to. The reference-anchored path
        belongs to `interaction_similarity`.
        """

        total = sum(c.weight for c in self.contacts)
        satisfied = 0.0
        for contact in self.contacts:
            if not contact.predicate.evaluate(query):
                continue
            if use_geometry:
                satisfied += contact.weight * _contact_geometry_quality(
                    contact.predicate, query
                )
            else:
                satisfied += contact.weight
        return satisfied / total

    def details_json(self, query: Optional[InteractionFingerprint]) -> str:
        """
        `key_contact_details` (DD-051 §4): a compact, deterministic JSON
        array, one object per CONFIGURED contact in declared order, each
        `{"contact": <canonical YAML-vocabulary description>, "weight":
        <float>, "satisfied": <bool>}` -- reuses `describe_expression`
        (never an internal Python class name, matching the project's
        existing `eligibility`/`key_contacts_text` convention).

        `query is None` is a TECHNICAL fingerprint failure (reconstruction/
        PLIP never produced a query), never "every contact unsatisfied" --
        returns `""` (the same blank convention every other missing
        metric/derived column in `final_ranking.csv` already uses), so a
        reader can never mistake "we don't know" for "we checked and it
        failed everywhere".
        """

        if query is None:
            return ""
        entries = [
            {
                "contact": describe_expression(c.predicate),
                "weight": c.weight,
                "satisfied": c.predicate.evaluate(query),
            }
            for c in self.contacts
        ]
        return json.dumps(entries, separators=(",", ":"))


# ==========================================================
# Per-compound ranking row (input to the ranking pass)
# ==========================================================


def build_query_fingerprint(identifier, representative, interaction_records) -> InteractionFingerprint:
    """
    Build the in-memory query `InteractionFingerprint` for one
    compound's representative pose from its normalized interaction
    records -- reuses `canonical_feature_key` and the default
    `FeaturePolicy`, exactly the feature construction the offline
    `build_fingerprints` path uses (never a second definition). A pure
    function of its arguments (no caller-specific state) -- moved here
    from `run_engine.py` (DD-166) so `InteractionsEngine` can build the
    identical `CompoundRankingRow.query_fingerprint` `RunEngine` always
    has, from the same shared function, rather than a second copy.
    """

    score = representative.score
    return fingerprint_from_records(
        identifier, representative.pose, interaction_records,
        score_value=score.value, docking_engine=score.engine,
        score_name=score.name, score_direction=score.direction.value,
        score_units=score.units,
    )


def fingerprint_from_records(
    identifier: str,
    pose: int,
    interaction_records,
    *,
    score_value: Optional[float] = None,
    docking_engine: Optional[str] = None,
    score_name: Optional[str] = None,
    score_direction: Optional[str] = None,
    score_units: Optional[str] = None,
    chemistry_basis: str = ChemistryBasis.REFERENCE_CHEMISTRY.value,
) -> InteractionFingerprint:
    """
    The one place an `InteractionFingerprint` is built from interaction
    records -- feature keys, geometry and provenance together.

    Split out of `build_query_fingerprint` (DD-179) so a REFERENCE compound
    can be fingerprinted by the identical construction. A reference is a
    known binder, not a candidate: it has no docking score, and every score
    field here defaults to `None` rather than being faked, because a
    fabricated score would flow straight into provenance that other code
    reads as real.
    """

    policy = FeaturePolicy.default()
    keyed = [
        (
            canonical_feature_key(
                r.protein_chain, r.protein_resname, r.protein_resnum, r.interaction_type,
            ),
            r,
        )
        for r in interaction_records
    ]
    features = {key for key, _ in keyed}
    # DD-179: PLIP already measured a distance/angle for each of these; the
    # feature key alone discards it. Carried alongside so the geometry-aware
    # metrics have it, and ignored entirely while they are off.
    # DD-182: geometry grades `scoring_distance`, not `r.distance` -- for a
    # hydrogen bond those are different quantities (donor-acceptor versus
    # H...acceptor), and the thresholds are D...A figures.
    geometry = build_geometry_index([
        (key, scoring_distance(r.interaction_type, r.distance, r.details), r.angle)
        for key, r in keyed
    ])
    return InteractionFingerprint(
        identifier=identifier, pose=pose,
        score_value=score_value, features=frozenset(features),
        chemistry_basis=chemistry_basis,
        ligand_source="explicit_ligand",
        docking_engine=docking_engine, score_name=score_name,
        score_direction=score_direction, score_units=score_units,
        feature_policy_id=policy.policy_id, feature_policy=policy.policy_string,
        geometry=geometry,
    )


@dataclass(slots=True)
class CompoundRankingRow:
    """
    One compound's fully-assembled ranking input -- the representative
    pose already chosen (DD-050 §8), its native docking score, its
    heavy-atom count, the representative pose's `raw_scores` (GNINA's
    non-primary terms), the query interaction fingerprint (for
    interaction-derived metrics/eligibility), and the interaction-
    eligibility outcome.
    """

    compound_id: str
    representative_pose: int
    representative_pose_primary_metric: str
    docking_engine: str
    docking_score: Optional[DockingScore] = None
    heavy_atom_count: Optional[int] = None
    raw_scores: Optional[dict[str, float]] = None
    query_fingerprint: Optional[InteractionFingerprint] = None
    interaction_eligibility_pass: bool = True
    interaction_eligibility_failure_reason: str = ""
    # Filled by the ranking pass:
    final_rank: Optional[int] = None
    metric_values: dict[str, Optional[float]] = field(default_factory=dict)
    component_ranks: dict[str, Optional[float]] = field(default_factory=dict)
    aggregate_value: Optional[float] = None
    tie_break_reason: str = ""
    # DD-051 §4: per-contact `key_contact_satisfaction` explainability
    # (compact JSON, one object per CONFIGURED key contact, declared
    # order) -- empty string when `key_contact_satisfaction` was not
    # requested, or when the row's query fingerprint is a technical
    # failure (`None`); never a false "all unsatisfied" JSON in that case.
    key_contact_details: str = ""
    # DD-074B: identical explainability treatment for
    # `essential_residue_satisfaction` (`binding_requirements.mode:
    # penalize`) -- same gating rule as `key_contact_details` above, just
    # for the essential-residue set instead of the key-contact set.
    essential_residue_satisfaction_details: str = ""
    # DD-074C: identical explainability treatment for
    # `binding_site_coverage` -- same gating rule, just for the declared
    # `ranking.binding_site.residues` set.
    binding_site_coverage_details: str = ""
    # DD-183 items 1/2: the full `RetentionComparison` behind this row's
    # `interaction_similarity` value, stashed so `write_final_ranking_csv`
    # can emit the geometry-adjusted value and the matched/missed feature
    # breakdown alongside the binary value, without recomputing
    # `compute_retention` a second time. `None` whenever
    # `fingerprint_similarity`/`interaction_similarity` was not requested,
    # or the row's query fingerprint is a technical failure -- same gating
    # as every other `*_details` field above.
    reference_retention: Optional[RetentionComparison] = None
    # DD-188 (supersedes DD-183 item 2): the geometry-weighted value. When
    # geometry.interaction_similarity is on, this IS
    # `metric_values[METRIC_FINGERPRINT_SIMILARITY]` too -- the value
    # ranking actually sorts by -- kept here as well so
    # `write_final_ranking_csv` can emit it as its own explicit column
    # without re-deriving it from metric_values. `None` when geometry is
    # off for this metric, or the metric was not requested/computable --
    # written as an empty column in that case.
    interaction_similarity_geometry: Optional[float] = None
    # DD-183 item 6: True for the single row (if any) identified as the
    # configured reference compound resolved into this run's own ranked
    # population -- set by identity of the resolved reference, never by
    # string-matching a user-supplied identifier against compound_id.
    is_reference_compound: bool = False
    # DD-183 item 3: 0-100 normalized within-screen position, `None` for
    # `lexicographic` (no meaningful scalar) and for ineligible/unranked
    # rows -- see `_assign_dscore`.
    dscore: Optional[float] = None

    @property
    def execution_primary(self) -> Optional[str]:
        """
        DD-293 (DD-050 §8): the native per-pose score that governed
        execution-time pose numbering -- by definition the name of this
        row's own native `docking_score` (vina_affinity, minimizedAffinity,
        free_energy_of_binding, ...; for GNINA the `--gnina-score` choice,
        which is what `_gnina_score` stamps on every GNINA pose). Derived,
        not stored, so `run`, `interactions` and `rank` cannot disagree and
        no engine can be left blank by a forgotten gate.
        """

        if self.docking_score is None:
            return None
        return self.docking_score.name or None


# ==========================================================
# Metric value + direction resolution
# ==========================================================


def gnina_term_value(
    docking_score: DockingScore, raw_scores: Optional[dict[str, float]], term: str
) -> Optional[float]:
    """
    Recover one GNINA REMARK term's value for a pose, whichever of the
    three was selected as that pose's primary `DockingScore` (the other
    two live in `raw_scores`). `None` if the term is genuinely absent
    (e.g. CNN scoring disabled for the run), or if the stored raw value
    is boolean, non-numeric, non-finite, or outside float range. Invalid
    terms are treated as ABSENT, never coerced into scores.
    `DockingScore.value` itself is always
    finite (validated in `DockingScore.__post_init__`), but the
    non-primary `raw_scores` terms are parsed straight from engine output
    (`gnina_parser._scan_gnina_file_models`) with no finiteness guard, so
    a degenerate `REMARK CNNaffinity nan` line could otherwise silently
    drive representative-pose selection to an arbitrary pose (a NaN
    compares False against everything, so `min()` would keep insertion
    order). Treating it as missing routes it through the same
    null-not-silently-wrong path every other missing value uses (DD-050).
    """

    if docking_score.name == term:
        return docking_score.value  # always finite (DockingScore guard)
    if raw_scores and term in raw_scores:
        value = raw_scores[term]
        if isinstance(value, bool) or not isinstance(value, (int, float)):
            return None
        try:
            finite = math.isfinite(value)
        except OverflowError:
            return None
        if not finite:
            return None
        return value
    return None


def metric_direction(metric: str, docking_score: Optional[DockingScore]) -> ScoreDirection:
    """
    The direction a metric ranks by. `docking_score` and
    `docking_score_per_heavy_atom` inherit the engine-owned native
    direction (dividing by a positive heavy-atom count preserves
    orientation, DD-050 §1); every other metric has a fixed direction.

    M1: this stays the per-row resolution primitive -- the ranking
    strategies call it per row (via `_resolved_metric_directions`, which
    also enforces the homogeneous-engine population guard) rather than
    once from `rows[0]`.
    """

    if metric in (METRIC_DOCKING_SCORE, METRIC_DOCKING_SCORE_PER_HEAVY_ATOM):
        if docking_score is None:
            raise RankingError(
                f"Ranking metric {metric!r} requires a docking score to resolve "
                "its score direction, but this row has no docking score."
            )
        return docking_score.direction
    try:
        return _FIXED_METRIC_DIRECTIONS[metric]
    except KeyError:
        raise RankingError(f"Unknown ranking metric {metric!r}.")


def _resolved_metric_directions(
    rows: list[CompoundRankingRow], metrics: tuple[str, ...]
) -> dict[str, ScoreDirection]:
    """
    M1: resolve each declared metric's direction over the ranked
    population, and refuse a population whose engine-owned native
    directions DISAGREE.

    Why a guard rather than silent per-row direction: for a
    higher-is-better engine (GNINA CNN) mixed into a lower-is-better one
    (Vina), per-row direction-corrected ranks would place a *numerically
    larger* GNINA affinity at fractional rank 1 -- i.e. "best" -- while
    every Vina score sits at the bottom, purely because the two scales
    are incomparable. Per-row correctness here would still produce a
    scientifically meaningless ranking, just a symmetrically wrong one
    (ranking is a comparison of values on ONE scale, unlike the
    per-pose gate, which compares a pose only against its own compound's
    poses). A mixed-engine `interactions.csv` is a real possibility in a
    multi-engine campaign (DD-078), so this must be a loud refusal --
    never a silent mis-rank (the audited M1 defect), never a silent
    symmetric mis-rank either.

    Fixed-direction metrics (CNN terms, satisfaction fractions, counts)
    are exempt from the population check: their direction is a property
    of the metric, not of which engine scored the compound. The refusal
    fires only when the engine-owned native direction itself disagrees
    across rows.
    """

    directions: dict[str, ScoreDirection] = {}
    for metric in metrics:
        for row in rows:
            direction = metric_direction(metric, row.docking_score)
            if metric not in directions:
                directions[metric] = direction
            elif directions[metric] != direction:
                # Report EVERY engine in the ranked population (not just
                # the disagreeing tail): the diagnostic must name the
                # conflict fully, e.g. engines ['gnina', 'vina'], so the
                # user knows exactly which populations to split apart.
                engines = sorted({row.docking_score.engine for row in rows if row.docking_score is not None})
                first_direction = directions[metric].value
                raise RankingError(
                    f"Ranking metric {metric!r} resolves to more than one "
                    f"score direction across the ranked population "
                    f"({first_direction!r} vs {direction.value!r}, engines "
                    f"{engines!r}). Engine-native scores with opposing "
                    "orientations (e.g. Vina/Smina lower-is-better vs GNINA "
                    "CNN higher-is-better) are on incomparable scales and "
                    "cannot be ranked in one population -- split the "
                    "dataset by engine and rank each population "
                    "separately."
                )
    return directions


def compute_metric_value(
    metric: str,
    row: CompoundRankingRow,
    *,
    key_contacts: Optional[KeyContactSet] = None,
    reference_fingerprint: Optional[InteractionFingerprint] = None,
    essential_residues: Optional[KeyContactSet] = None,
    binding_site: Optional[KeyContactSet] = None,
    curated_site: Optional[CuratedSite] = None,
    geometry: GeometryScoring = GEOMETRY_OFF,
) -> Optional[float]:
    """
    One metric's value for one compound's representative pose, or `None`
    when it cannot be computed for THIS compound (missing heavy-atom
    count, unavailable interaction data, absent GNINA term) -- never a
    silent 0.0/1.0 sentinel.

    `geometry` (DD-179) defaults to off, so a caller that predates it gets
    exactly the values it always got.
    """

    if metric == METRIC_DOCKING_SCORE:
        if row.docking_score is None:
            return None
        return row.docking_score.value

    if metric == METRIC_DOCKING_SCORE_PER_HEAVY_ATOM:
        if row.docking_score is None:
            return None
        hac = row.heavy_atom_count
        if hac is None or hac <= 0:
            return None
        return row.docking_score.value / hac

    if metric == METRIC_KEY_CONTACT_SATISFACTION:
        if key_contacts is None:
            raise RankingError(
                "key_contact_satisfaction requested but no key-contact set "
                "was configured."
            )
        if row.query_fingerprint is None:
            # Technical interaction/fingerprint failure -> null, NEVER 0.0
            # (DD-050 §4): a failed PLIP is not biological non-satisfaction.
            return None
        return key_contacts.satisfaction(
            row.query_fingerprint, use_geometry=geometry.important_residues,
        )

    if metric == METRIC_ESSENTIAL_RESIDUE_SATISFACTION:
        # DD-074B: identical formula/gating to key_contact_satisfaction
        # above -- `essential_residues` is a KeyContactSet too (every
        # weight fixed at 1.0 by workflow_config.py, since essential
        # residues are not individually weighted), so this reuses
        # `KeyContactSet.satisfaction` verbatim rather than a parallel
        # computation. `essential_residues` is populated only when
        # `binding_requirements.mode: penalize` was configured -- a
        # workflow_config.py-level guarantee, not re-derived here.
        if essential_residues is None:
            raise RankingError(
                "essential_residue_satisfaction requested but no essential-"
                "residue set was configured ('binding_requirements.mode: "
                "penalize')."
            )
        if row.query_fingerprint is None:
            return None
        return essential_residues.satisfaction(row.query_fingerprint)

    if metric == METRIC_HYDROGEN_BONDS:
        # DD-074C: a real, single-pose COUNT of the pose's own hydrogen
        # bonds -- no configured set needed (unlike every other
        # interaction-derived metric here), since it reads the query
        # fingerprint's own features directly. Uses the centralized
        # `parse_feature_key` decoder (retention.py), never an ad hoc
        # `.endswith(":hydrogen_bond")` string check, per that function's
        # own "never ad hoc string parsing" discipline.
        if row.query_fingerprint is None:
            return None
        return float(sum(
            1 for feature in row.query_fingerprint.features
            if parse_feature_key(feature).interaction_type == "hydrogen_bond"
        ))

    if metric == METRIC_BINDING_SITE_COVERAGE:
        # DD-074C: identical formula/gating to
        # essential_residue_satisfaction/key_contact_satisfaction --
        # `binding_site` is a KeyContactSet too (every predicate weight
        # fixed at 1.0, since `ranking.binding_site.residues` carries no
        # per-residue weight field), reusing `KeyContactSet.satisfaction`
        # verbatim rather than a parallel computation.
        if binding_site is None:
            raise RankingError(
                "binding_site_coverage requested but no 'binding_site' was "
                "configured."
            )
        if row.query_fingerprint is None:
            return None
        return binding_site.satisfaction(row.query_fingerprint)

    if metric == METRIC_CURATED_SITE_CONTACT_SCORE:
        # D4: reference-independent by construction -- takes no reference
        # fingerprint, no DEKOIS label, no other ranking output, only this
        # row's own query fingerprint and the fixed, pre-registered
        # curated_site. See curated_site_score.py.
        if curated_site is None:
            raise RankingError(
                "curated_site_contact_score requested but no 'curated_site' "
                "was configured."
            )
        if row.query_fingerprint is None:
            return None
        return curated_site_contact_score(curated_site, row.query_fingerprint)

    if metric == METRIC_FINGERPRINT_SIMILARITY:
        if reference_fingerprint is None:
            raise RankingError(
                "fingerprint_similarity requested but no reference "
                "fingerprint was configured."
            )
        if row.query_fingerprint is None:
            return None
        #
        # DD-205: a CURATED profile reference scores DESIRED COVERAGE, not
        # Jaccard.
        #
        # Jaccard is `|Q n R| / |Q u R|`, so a candidate that forms every
        # configured interaction AND some others is penalised for the
        # extras. That is the right question for "is this candidate like
        # that molecule" (a `pose:`/`interactions_csv:` reference) and the
        # wrong one for "does this candidate form the interactions I asked
        # for" -- which is the whole point of letting a user declare a
        # profile instead of inheriting whatever contacts a standard
        # reference drug happens to make. Coverage -- `|Q n R| / |R|`,
        # already computed as `reference_retention_fraction` -- answers
        # that: every configured interaction present is 1.0, and extras
        # are neither rewarded nor punished.
        #
        # The chemistry-basis gate is lifted on this one path because a
        # profile is authored intent, not a measurement; see
        # `CURATED_PROFILE_CHEMISTRY_BASIS` for the reasoning. The
        # FEATURE-POLICY gate still applies (a profile is built under
        # `FeaturePolicy.default()`, the same policy candidates use), and
        # the full matched/missed breakdown is still produced, so
        # `fingerprint_similarity_details` keeps working exactly as it
        # does for a pose reference. Geometry grading is not reachable
        # here -- it needs the reference's own measured distances, which a
        # curated profile does not have. DD-206: config load now refuses
        # `geometry` on a curated profile outright, so this branch can only
        # be reached with geometry off. Before DD-206 that refusal did NOT
        # exist and this comment asserted it anyway -- the combination
        # loaded, set the flag True, and returned coverage from here
        # without ever reaching the geometry branch below: a silent
        # downgrade of exactly the answer the user had asked to upgrade.
        #
        if is_curated_profile(reference_fingerprint):
            row.reference_retention = compute_retention(
                row.query_fingerprint, reference_fingerprint,
                enforce_chemistry_basis=False,
            )
            # DD-207: a profile that declared acceptance BANDS is scored
            # with them applied as filters. `constraints` is empty for a
            # presence-only profile, so a DD-205-era reference takes the
            # original path and returns the identical number -- the band
            # code is not merely inert for it, it is never entered.
            if reference_fingerprint.constraints:
                return curated_profile_coverage(
                    row.query_fingerprint, reference_fingerprint,
                )
            # `None` only when the reference declares nothing at all,
            # which config load rejects -- never a silent 0.0 (DD-050).
            return row.reference_retention.reference_retention_fraction

        # Guarded path (DD-050 §6): compute_retention enforces matching
        # chemistry-basis and FeaturePolicy before comparing -- never the
        # bare jaccard_similarity primitive. DD-179 keeps that guard and
        # only weights the shared features by their geometry when asked.
        #
        # DD-188 (supersedes DD-183 item 2): compute_retention is called
        # here directly (cheap, pure set arithmetic -- no PLIP/IO) so the
        # row can keep BOTH the binary value AND the matched/missed feature
        # breakdown, rather than discarding everything
        # geometry_weighted_similarity computes except its one scalar.
        # DD-183 was right that the binary value and the breakdown must
        # never be silently lost -- both are still stashed on the row and
        # both are still written to their own columns
        # (fingerprint_similarity_binary, fingerprint_similarity_details).
        # DD-183 item 2 additionally made the metric's RETURNED value
        # unconditionally the binary Jaccard similarity, on the reasoning
        # that geometry must never "overwrite" it -- but that return value
        # is also what rank_compounds() sorts by, so that choice silently
        # severed interaction_similarity from DD-179's entire stated
        # purpose for this metric ("one change unlocks both
        # interaction_similarity and important_residue_coverage"):
        # important_residue_coverage's geometry genuinely changes ranking
        # (key_contacts.satisfaction(use_geometry=...)); interaction_
        # similarity's never did, from the moment DD-183 landed, with
        # nothing in that DD's own text flagging the side effect. DD-188
        # returns the geometry-weighted value when geometry is on -- so it
        # (and therefore ranking) reflects DD-179's intent -- while keeping
        # the binary value fully visible in its own column, so nothing
        # DD-183 fixed is lost either.
        row.reference_retention = compute_retention(row.query_fingerprint, reference_fingerprint)
        if geometry.interaction_similarity:
            row.interaction_similarity_geometry = geometry_weighted_similarity(
                row.query_fingerprint, reference_fingerprint, use_geometry=True,
            )
            return row.interaction_similarity_geometry
        return row.reference_retention.jaccard_similarity

    if metric in GNINA_METRIC_TERMS:
        if row.docking_score is None:
            return None
        return gnina_term_value(row.docking_score, row.raw_scores, GNINA_METRIC_TERMS[metric])

    raise RankingError(f"Unknown ranking metric {metric!r}.")


def _order_sign(direction: ScoreDirection) -> float:
    """+1 so ascending sort is best-first for lower_is_better; -1 for higher_is_better."""
    return 1.0 if direction == ScoreDirection.LOWER_IS_BETTER else -1.0


# ==========================================================
# Representative-pose selection (DD-050 §8) -- operates on score records
# ==========================================================


def _record_metric_value(record: DockingScoreRecord, primary_metric: str) -> Optional[float]:
    """
    A single score record's value under the representative-pose primary
    metric. `docking_score_per_heavy_atom` maps to `docking_score` here:
    within one compound the heavy-atom count is constant across poses, so
    dividing by it never changes which pose is best -- selecting the
    representative pose by per-heavy-atom is identical to selecting it by
    the raw docking score.
    """

    if primary_metric in (METRIC_DOCKING_SCORE, METRIC_DOCKING_SCORE_PER_HEAVY_ATOM):
        return record.score.value
    if primary_metric in GNINA_METRIC_TERMS:
        return gnina_term_value(record.score, record.raw_scores, GNINA_METRIC_TERMS[primary_metric])
    raise RankingError(
        f"Metric {primary_metric!r} cannot select a representative pose "
        "(interaction-derived metrics require per-pose PLIP)."
    )


def select_pose_cohort(
    records: list[DockingScoreRecord], primary_metric: str, count: int = 1
) -> list[DockingScoreRecord]:
    """
    DD-134: the `count` best poses for one compound, best first, ordered
    by the ranking layer's declared primary metric and that metric's
    direction -- generalizing `score_selection._best_pose_per_compound`'s
    existing native-`DockingScore` best-pose logic (DD-008/DD-050 §8)
    from one pose to N. Ties break deterministically by lowest pose
    number. All records must belong to one compound and share a native
    score direction.

    This is the SINGLE owner of "which poses does this compound
    contribute" (DD-132's discipline); `select_representative_record`
    below is a caller, not a second implementation. Ordering by the
    primary metric rather than by the raw docking score is what makes
    `count == 1` byte-identical to pre-DD-134 behaviour for EVERY
    primary metric, and what makes the representative always the
    cohort's first element rather than something to reconcile against
    it.

    The ordering is necessarily pre-analysis: `POSE_SELECTABLE_METRICS`
    admits only metrics known before reconstruction/PLIP. That
    restriction now survives on statistical rather than mechanical
    grounds -- see DD-134.

    `count` is clamped to the number of available records: asking for
    five poses from a three-pose docking output is a smaller cohort,
    never an error.
    """

    if not records:
        raise RankingError("No score records to select a representative pose from.")
    if count < 1:
        raise RankingError(f"Pose cohort size must be at least 1, got {count!r}.")

    # Validate the complete cohort before selecting a representative.  The
    # population-level M1 guard runs after pose reduction, so checking only
    # the first record here would make mixed-direction cohorts input-order
    # dependent and would hide the incompatible rows.
    if primary_metric in (METRIC_DOCKING_SCORE, METRIC_DOCKING_SCORE_PER_HEAVY_ATOM):
        directions = []
        for record in records:
            direction = record.score.direction
            if not any(direction == existing for existing in directions):
                directions.append(direction)
        if len(directions) > 1:
            rendered = ", ".join(
                sorted(str(getattr(direction, "value", direction)) for direction in directions)
            )
            raise RankingError(
                f"Compound '{records[0].identifier}' has mixed score directions "
                f"for metric {primary_metric!r}: {rendered}. "
                "Refusing to select a representative pose from an "
                "incomparable cohort."
            )

    direction = metric_direction(primary_metric, records[0].score)
    sign = _order_sign(direction)

    def key(record: DockingScoreRecord):
        value = _record_metric_value(record, primary_metric)
        # A pose missing the primary metric's term sorts last, deterministically.
        missing = value is None
        return (missing, sign * value if not missing else 0.0, record.pose)

    ordered = sorted(records, key=key)
    if _record_metric_value(ordered[0], primary_metric) is None:
        raise RankingError(
            f"No pose has a value for primary metric {primary_metric!r} "
            f"(compound '{records[0].identifier}')."
        )
    #
    # A pose with no value for the primary metric is unrankable, not
    # merely worst: it is excluded from the cohort rather than padding
    # it out. Only the leading run of valued poses is eligible.
    #
    cohort = [r for r in ordered if _record_metric_value(r, primary_metric) is not None]
    return cohort[:count]


def select_representative_record(
    records: list[DockingScoreRecord], primary_metric: str
) -> DockingScoreRecord:
    """
    The single representative pose for one compound (DD-050 §8) -- the
    first element of the DD-134 pose cohort. Kept as its own name
    because "the representative" is a distinct concept from "the poses
    analyzed", even when the cohort has one member.
    """

    return select_pose_cohort(records, primary_metric, 1)[0]


# ==========================================================
# Ranking strategies
# ==========================================================

STRATEGY_SINGLE = "single"
STRATEGY_LEXICOGRAPHIC = "lexicographic"
STRATEGY_RANK_SUM = "rank_sum"
STRATEGY_WEIGHTED_RANK_SUM = "weighted_rank_sum"

WEIGHT_SUM_TOLERANCE = 1e-6


def _fractional_ranks_of(
    rows: list[CompoundRankingRow], value_of: Callable[[CompoundRankingRow], Optional[float]],
    sign: float,
) -> dict[int, Optional[float]]:
    """
    Average/fractional ranks (scipy `rankdata` `method="average"`
    convention) over the eligible population for whatever scalar
    `value_of` extracts, `sign`-corrected so rank 1 is always best. Rows
    where `value_of` returns `None` are EXCLUDED from this rank pass only
    and map to `None`. Keyed by `id(row)`.

    Positions 1, 2, 2, 4 -> ranks 1, 2.5, 2.5, 4.

    Factored out of `_fractional_ranks` (DD-183 item 3) so DScore can rank
    `aggregate_value` itself the same tie-sharing way, without a second,
    hand-rolled implementation.
    """

    present = [(row, value_of(row)) for row in rows]
    scored = [(row, sign * value) for row, value in present if value is not None]
    scored.sort(key=lambda item: item[1])

    ranks: dict[int, Optional[float]] = {id(row): None for row in rows}

    i = 0
    n = len(scored)
    while i < n:
        j = i
        while j + 1 < n and scored[j + 1][1] == scored[i][1]:
            j += 1
        # positions i..j (0-based) are tied -> 1-based ranks i+1..j+1
        average_rank = (i + 1 + j + 1) / 2.0
        for k in range(i, j + 1):
            ranks[id(scored[k][0])] = average_rank
        i = j + 1

    return ranks


def _fractional_ranks(
    rows: list[CompoundRankingRow], metric: str, direction: ScoreDirection
) -> dict[int, Optional[float]]:
    """Average/fractional ranks for one declared metric -- see `_fractional_ranks_of`."""

    return _fractional_ranks_of(
        rows, lambda row: row.metric_values.get(metric), _order_sign(direction)
    )


def _dscore_from_rank(rank: Optional[float], n: int) -> Optional[float]:
    """
    DD-183 item 3: `DScore = 100 * (N - r) / (N - 1)`, `r` a fractional
    rank position (1 = best), `N` the eligible population size.

    `rank is None` (the row has no rank position for this computation --
    e.g. a `single`-strategy metric missing for this compound) -> `None`,
    never a fabricated 0/100. `N == 1` is defined as `100.0` (DD-183: the
    sole compound is the best in its run) rather than raising on the
    zero denominator. Ties naturally share an identical DScore, which can
    put even the best-ranked compound(s) below 100.0 when more than one
    shares rank 1 -- documented behaviour, not a bug (see the ranking
    docs / RANKING_SYSTEM.html).
    """

    if rank is None:
        return None
    if n <= 1:
        return 100.0
    return 100.0 * (n - rank) / (n - 1)


def _assign_dscore(rows: list[CompoundRankingRow], spec: RankingSpec) -> None:
    """
    Populate `row.dscore` for the eligible/ranked population, per strategy
    (DD-183 item 3):

    * `single` -- the metric's own fractional rank position (ties share
      a DScore, exactly like `_fractional_ranks` already gives every
      other rank-space consumer).
    * `rank_sum`/`weighted_rank_sum` -- the fractional rank POSITION of
      the already-computed `aggregate_value` (ascending = better, since
      aggregate_value already lives in rank space) -- deliberately NOT a
      second aggregate metric, just a rank position over the one that
      already determines `final_rank`.
    * `lexicographic` -- no meaningful scalar behind a lexicographic
      order; every row's `dscore` stays `None` (absent from the CSV).
    """

    if not rows:
        return
    n = len(rows)

    if spec.strategy == STRATEGY_SINGLE:
        metric = spec.metrics[0]
        # M1: per-population direction (homogeneity enforced), not rows[0].
        direction = _resolved_metric_directions(rows, (metric,))[metric]
        ranks = _fractional_ranks(rows, metric, direction)
    elif spec.strategy in (STRATEGY_RANK_SUM, STRATEGY_WEIGHTED_RANK_SUM):
        # aggregate_value is already ascending-is-better rank space.
        ranks = _fractional_ranks_of(rows, lambda r: r.aggregate_value, 1.0)
    else:
        return  # STRATEGY_LEXICOGRAPHIC: no DScore.

    for row in rows:
        row.dscore = _dscore_from_rank(ranks[id(row)], n)


def _compound_id_final_order(rows: list[CompoundRankingRow]) -> dict[int, int]:
    """Deterministic FINAL tie-break only: ascending compound_id -> ordinal."""
    ordered = sorted(rows, key=lambda r: r.compound_id)
    return {id(row): i for i, row in enumerate(ordered)}


def _assign_ranks_by_key(
    rows: list[CompoundRankingRow],
    primary_key: Callable[[CompoundRankingRow], tuple],
    *,
    tie_break_reason: str,
) -> None:
    """
    Assign `final_rank` (1-based, dense over the ordered list) using
    `primary_key`, breaking any residual ties ONLY by compound_id as the
    absolute last resort (DD-049: compound_id never perturbs a component
    rank, only the final order when everything scientific is tied).
    """

    cid_order = _compound_id_final_order(rows)

    def full_key(row: CompoundRankingRow):
        return (primary_key(row), cid_order[id(row)])

    ordered = sorted(rows, key=full_key)
    for position, row in enumerate(ordered, start=1):
        row.final_rank = position
        # Mark the tie-break reason only when a strictly-earlier row shares
        # this row's scientific key (i.e. compound_id actually decided it).
        row.tie_break_reason = ""
    # Detect where compound_id was the deciding factor, for explainability.
    for idx in range(1, len(ordered)):
        if primary_key(ordered[idx]) == primary_key(ordered[idx - 1]):
            ordered[idx].tie_break_reason = tie_break_reason
            if not ordered[idx - 1].tie_break_reason:
                ordered[idx - 1].tie_break_reason = tie_break_reason


@dataclass(frozen=True, slots=True)
class RankingSpec:
    """A validated ranking specification (produced by workflow_config)."""

    strategy: str
    metrics: tuple[str, ...]
    primary_metric: str
    weights: Optional[tuple[float, ...]] = None
    #
    # DD-179: which metrics grade geometry as well as presence. Carried on
    # the spec rather than threaded as its own argument, because it is part
    # of "what ranking was asked for" in exactly the way the strategy and
    # the weights are -- and because a second channel would be a second
    # thing to keep in sync with the resolved config.
    #
    geometry: GeometryScoring = GEOMETRY_OFF
    #
    # DD-183 item 4: the weighted_rank_sum weights EXACTLY as written in
    # the YAML, before DD-178 renormalization -- `None` whenever the
    # strategy isn't weighted_rank_sum, or the written weights already
    # summed to 1.0 (nothing to distinguish from `weights` in that case).
    # Carried on the spec, not recomputed downstream, so the run manifest
    # records the identical pair `_parse_weights` validated.
    #
    written_weights: Optional[tuple[float, ...]] = None


def describe_ranking_recipe(spec: RankingSpec) -> str:
    """One line naming the ranking a run will apply, for the run log (DD-465).

    A workflow whose ranking has some metrics switched off raises no
    renormalization warning (DD-178), so without this line a user who keeps the
    shipped weights is never told which combination ranks their compounds. The
    same facts are already in the run manifest (`ranking_strategy`,
    `ranking_metrics`, `ranking_weights`); this only puts them in front of the
    user before the run starts.
    """

    if spec.weights is not None:
        parts = ", ".join(f"{m} {w:.3g}" for m, w in zip(spec.metrics, spec.weights))
    else:
        parts = ", ".join(spec.metrics)
    return f"Ranking: {spec.strategy} over {parts} (as set in your workflow file)."


def _require_metric_has_population(
    rows: list[CompoundRankingRow], metric: str
) -> None:
    """
    DD-050 §1 generalized: a declared metric that is `None` for EVERY
    eligible compound can never contribute -- an explicit ranking error,
    never a silently all-null column masquerading as a computed metric.
    """

    if all(row.metric_values.get(metric) is None for row in rows):
        raise RankingError(
            f"Ranking metric {metric!r} is unavailable for the entire "
            "eligible population -- refusing to produce an all-null metric. "
            "Check that the required data (e.g. heavy_atom_count, GNINA "
            "terms, interaction/fingerprint data) is present."
        )


def rank_compounds(
    rows: list[CompoundRankingRow],
    spec: RankingSpec,
    *,
    key_contacts: Optional[KeyContactSet] = None,
    reference_fingerprint: Optional[InteractionFingerprint] = None,
    essential_residues: Optional[KeyContactSet] = None,
    binding_site: Optional[KeyContactSet] = None,
    curated_site: Optional[CuratedSite] = None,
) -> list[CompoundRankingRow]:
    """
    Compute every declared metric for every eligible compound, then rank
    the eligible population by `spec.strategy`. Ineligible rows are left
    untouched (no `final_rank`), fully traceable but never ranked.
    Returns the eligible rows in final rank order; the caller still owns
    the ineligible rows for output.

    `essential_residues` (DD-074B) participates ONLY as an ordinary metric
    input, exactly like `key_contacts` -- `binding_requirements.mode:
    penalize` (workflow_config.py) never excludes a row from `eligible`
    above; every compound stays in the ranked population regardless of
    essential-residue satisfaction, which is the entire point of
    `penalize` mode.
    """

    eligible = [r for r in rows if r.interaction_eligibility_pass]

    # 1. Compute every declared metric value for every eligible compound.
    declared = list(dict.fromkeys(spec.metrics))  # order-preserving unique
    for row in eligible:
        for metric in declared:
            row.metric_values[metric] = compute_metric_value(
                metric, row, key_contacts=key_contacts,
                reference_fingerprint=reference_fingerprint,
                essential_residues=essential_residues,
                binding_site=binding_site,
                curated_site=curated_site,
                geometry=spec.geometry,
            )
        # DD-051 §4 / DD-074B / DD-074C: *_details is computed alongside
        # its parent metric, gated identically (only when requested and
        # configured) -- same eligible/ineligible and technical-failure
        # semantics as the metric itself.
        if METRIC_KEY_CONTACT_SATISFACTION in declared and key_contacts is not None:
            row.key_contact_details = key_contacts.details_json(row.query_fingerprint)
        if METRIC_ESSENTIAL_RESIDUE_SATISFACTION in declared and essential_residues is not None:
            row.essential_residue_satisfaction_details = essential_residues.details_json(
                row.query_fingerprint
            )
        if METRIC_BINDING_SITE_COVERAGE in declared and binding_site is not None:
            row.binding_site_coverage_details = binding_site.details_json(row.query_fingerprint)

    if not eligible:
        return []

    # 2. Whole-population availability check for every declared metric.
    for metric in declared:
        _require_metric_has_population(eligible, metric)

    # 3. Rank by strategy.
    if spec.strategy == STRATEGY_SINGLE:
        _rank_single(eligible, spec)
    elif spec.strategy == STRATEGY_LEXICOGRAPHIC:
        _rank_lexicographic(eligible, spec)
    elif spec.strategy in (STRATEGY_RANK_SUM, STRATEGY_WEIGHTED_RANK_SUM):
        _rank_aggregate(eligible, spec)
    else:
        raise RankingError(f"Unknown ranking strategy {spec.strategy!r}.")

    # DD-183 item 3: DScore is a display-only rank POSITION derived from
    # whatever already determined `final_rank` above -- never a second,
    # independently-drifting aggregate.
    _assign_dscore(eligible, spec)

    # DD-183 item 6: flag the row (if any) whose resolved identity
    # coincides with the resolved reference fingerprint -- e.g. a
    # co-crystal ligand docked as part of the same library it is the
    # reference for. Matched by (identifier, pose) IDENTITY against the
    # fingerprint Dock2MD itself resolved (reference_resolution.py, the
    # same reconstruction/naming pipeline every candidate goes through),
    # never by a user-typed identifier field that could silently drift
    # out of sync with it.
    if reference_fingerprint is not None:
        for row in eligible:
            if (
                row.compound_id == reference_fingerprint.identifier
                and row.representative_pose == reference_fingerprint.pose
            ):
                row.is_reference_compound = True

    return sorted(eligible, key=lambda r: r.final_rank)


def _metric_sort_value(row: CompoundRankingRow, metric: str, direction: ScoreDirection) -> tuple:
    """
    Direction-corrected sort value for a single metric, missing-last.
    Ascending sort => best first.
    """
    value = row.metric_values.get(metric)
    if value is None:
        return (1, 0.0)  # missing sorts after every present value
    return (0, _order_sign(direction) * value)


def _rank_single(rows: list[CompoundRankingRow], spec: RankingSpec) -> None:
    metric = spec.metrics[0]
    # M1: per-population direction (homogeneity enforced), not rows[0].
    direction = _resolved_metric_directions(rows, (metric,))[metric]
    _assign_ranks_by_key(
        rows,
        lambda r: _metric_sort_value(r, metric, direction),
        tie_break_reason=f"compound_id (tie on {metric})",
    )


def _rank_lexicographic(rows: list[CompoundRankingRow], spec: RankingSpec) -> None:
    # M1: per-population directions (homogeneity enforced), not rows[0].
    directions = _resolved_metric_directions(rows, spec.metrics)

    def key(row: CompoundRankingRow):
        return tuple(_metric_sort_value(row, m, directions[m]) for m in spec.metrics)

    _assign_ranks_by_key(
        rows, key,
        tie_break_reason=f"compound_id (tie on all of {list(spec.metrics)})",
    )


def _rank_aggregate(rows: list[CompoundRankingRow], spec: RankingSpec) -> None:
    """
    `rank_sum` and `weighted_rank_sum` (DD-051 §1): convert each metric to
    average/fractional ranks over the eligible population (direction-
    corrected, rank 1 = best), then aggregate as a NORMALIZED (weighted)
    MEAN of the available component ranks:

        aggregate = sum(weight_i * rank_i for available metrics)
                    / sum(weight_i for available metrics)

    A missing metric value contributes to NEITHER the numerator NOR the
    denominator (excluded from that metric's rank pass only, per DD-049 --
    never imputed as rank 0 or worst rank). `rank_sum` uses an implicit
    weight of 1.0 per metric, so this reduces exactly to
    `sum(available ranks) / count(available ranks)` there.

    This corrects the prior (DD-049/DD-050-era) unnormalized SUM, which
    rewarded missing data: a compound missing one of two metrics could
    score better than one with complete, merely-mediocre data on both.
    Ascending aggregate still wins. `weight_total` (not a boolean
    "any component present" flag) is the zero-guard, because a component
    CAN be available with a configured weight of exactly 0.0
    (`weighted_rank_sum` allows non-negative weights) -- that must not
    raise ZeroDivisionError, and correctly still yields a missing/`None`
    aggregate (a rank weighted at 0.0 carries no scientific information
    either way).
    """

    weighted = spec.strategy == STRATEGY_WEIGHTED_RANK_SUM
    weights = spec.weights if weighted else tuple(1.0 for _ in spec.metrics)

    per_metric_ranks: dict[str, dict[int, Optional[float]]] = {}
    # M1: per-population directions (homogeneity enforced), not rows[0].
    directions = _resolved_metric_directions(rows, spec.metrics)
    for metric in spec.metrics:
        direction = directions[metric]
        per_metric_ranks[metric] = _fractional_ranks(rows, metric, direction)

    for row in rows:
        weighted_sum = 0.0
        weight_total = 0.0
        for metric, weight in zip(spec.metrics, weights):
            rank = per_metric_ranks[metric][id(row)]
            row.component_ranks[metric] = rank
            if rank is not None:
                weighted_sum += weight * rank
                weight_total += weight
        row.aggregate_value = (weighted_sum / weight_total) if weight_total > 0 else None

    def key(row: CompoundRankingRow):
        # A compound with NO available component ranks sorts last.
        if row.aggregate_value is None:
            return (1, 0.0)
        return (0, row.aggregate_value)

    _assign_ranks_by_key(
        rows, key,
        tie_break_reason="compound_id (tie on aggregate rank)",
    )


# ==========================================================
# final_ranking.csv (one row per compound, explainable -- DD-049/DD-050)
# ==========================================================


def _base_fieldnames() -> list[str]:
    return [
        "final_rank",
        "compound_id",
        "representative_pose",
        "representative_pose_primary_metric",
        "interaction_eligibility_pass",
        "interaction_eligibility_failure_reason",
        "docking_engine",
        "execution_primary_score",
        "heavy_atom_count",
        "docking_score",
        "docking_score_direction",
        "ranking_strategy",
        # DD-051 §1: coverage PROVENANCE only -- never a scientific
        # tie-break or ordering input (ordering remains governed solely by
        # the configured strategy and the existing frozen tie semantics).
        # Two explicit integer columns, never an opaque "N/M" string.
        "ranking_metrics_requested_count",
        "ranking_metrics_available_count",
        # DD-183 item 6: always present (not gated on any metric being
        # declared) -- "false" for every row of a run that never
        # configured a `reference_compound`, exactly like
        # `interaction_eligibility_pass` is always present regardless of
        # whether any eligibility requirement was configured.
        "is_reference_compound",
    ]


def _fmt(value: Optional[float]) -> str:
    if value is None:
        return ""
    return repr(value) if isinstance(value, float) else str(value)


def _retention_details_json(retention: Optional[RetentionComparison]) -> str:
    """
    DD-183 item 1: `fingerprint_similarity_details` -- "matched 9/10", plus
    which features matched and which the query missed. Reuses
    `RetentionComparison` (retention.py) rather than a parallel structure:
    `matched`/`reference_total` are exactly `len(shared_features)` and
    `reference_feature_count`, `matched_features`/`missed_features` are
    `shared_features`/`lost_reference_features` sorted for determinism.

    `retention is None` (the metric was not requested, or the row's query
    fingerprint is a technical failure) -> `""`, the same blank convention
    every other missing `*_details` column already uses -- never a false
    "0 matched" JSON.
    """

    if retention is None:
        return ""
    payload = {
        "matched": len(retention.shared_features),
        "reference_total": retention.reference_feature_count,
        "matched_features": sorted(retention.shared_features),
        "missed_features": sorted(retention.lost_reference_features),
    }
    return json.dumps(payload, separators=(",", ":"))


def write_final_ranking_csv(
    ranked_eligible: list[CompoundRankingRow],
    ineligible: list[CompoundRankingRow],
    spec: RankingSpec,
    path: Path,
) -> None:
    """
    Write exactly one row per compound. Eligible rows carry a
    `final_rank`, every requested metric, component ranks/aggregate for
    aggregate strategies, and a tie-break reason when compound_id decided
    the order. Ineligible rows carry
    `interaction_eligibility_pass=false`, a failure reason, and an empty
    `final_rank` -- fully explainable, never dropped. No opaque synthetic
    final score column.
    """

    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)

    declared = list(dict.fromkeys(spec.metrics))
    # Columns: base + one per declared metric, plus component-rank columns
    # and an aggregate column for aggregate strategies.
    # DD-051 §4 / DD-074B: *_details immediately follows its parent metric
    # column (DD-049's original promised column order), present only when
    # that metric is actually declared.
    metric_columns: list[str] = []
    # DD-253 (F-11): a metric that already has a base column (today only
    # `docking_score`, whose metric value IS `row.docking_score.value`) is
    # not written a second time -- a duplicate header name is read back as
    # `docking_score.1` by pandas, or as either copy by other tools.
    base_columns = set(_base_fieldnames())
    for m in declared:
        if m not in base_columns:
            metric_columns.append(m)
        if m == METRIC_KEY_CONTACT_SATISFACTION:
            metric_columns.append("key_contact_details")
        elif m == METRIC_ESSENTIAL_RESIDUE_SATISFACTION:
            metric_columns.append("essential_residue_satisfaction_details")
        elif m == METRIC_BINDING_SITE_COVERAGE:
            metric_columns.append("binding_site_coverage_details")
        elif m == METRIC_FINGERPRINT_SIMILARITY:
            # DD-188 (supersedes DD-183 item 2): `fingerprint_similarity`
            # itself is now the value actually ranked on -- geometry-
            # weighted when geometry.interaction_similarity is on, plain
            # binary otherwise -- so `fingerprint_similarity_binary` is
            # ALWAYS the plain binary Jaccard value, unconditionally,
            # keeping DD-183's "never silently lose the binary value"
            # guarantee even though it is no longer always the ranked
            # value. `fingerprint_similarity_geometry` (empty unless
            # geometry is on) duplicates the ranked value explicitly when
            # geometry is active, so the sort order stays reproducible
            # from the file without cross-referencing the primary column.
            # Same column-follows-its-metric convention as every other
            # *_details column above.
            metric_columns.append("fingerprint_similarity_binary")
            metric_columns.append("fingerprint_similarity_geometry")
            metric_columns.append("fingerprint_similarity_details")
    is_aggregate = spec.strategy in (STRATEGY_RANK_SUM, STRATEGY_WEIGHTED_RANK_SUM)
    component_columns = [f"{m}_rank" for m in declared] if is_aggregate else []
    aggregate_column = ["aggregate_rank_value"] if is_aggregate else []
    # DD-183 item 3: absent entirely for `lexicographic` (no meaningful
    # scalar), present for every other strategy.
    dscore_column = [] if spec.strategy == STRATEGY_LEXICOGRAPHIC else ["dscore"]

    fieldnames = (
        _base_fieldnames()
        + metric_columns
        + component_columns
        + aggregate_column
        + dscore_column
        + ["tie_break_reason"]
    )
    duplicated = sorted({name for name in fieldnames if fieldnames.count(name) > 1})
    if duplicated:
        raise RankingError(
            f"ranking output would repeat column name(s) {duplicated}; every column "
            "name in final_ranking.csv must be unique."
        )

    #
    # DD-058C: frozen ordering guarantee -- the eligible block is
    # already fully content-sorted by final_rank (_assign_ranks_by_key),
    # but 'ineligible' as received here reflects whatever order the
    # caller's own population list happens to be in (candidate-discovery
    # order today; worker-completion order once parallel execution
    # lands). Sorting explicitly by compound_id here, rather than
    # relying on the caller's incoming order, makes this file's row
    # order independent of worker count -- matching
    # _compound_id_final_order's own tie-break convention rather than
    # inventing a second ordering rule.
    #
    ineligible = sorted(ineligible, key=lambda r: r.compound_id)
    all_rows = list(ranked_eligible) + ineligible
    requested_count = len(declared)

    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for row in all_rows:
            #
            # DD-051 §1: `ranking_metrics_requested_count` is a property of
            # the RUN's configuration (constant, always known) so it is
            # populated for every row without exception. `..._available_
            # count` is a property of THIS compound's computed data, which
            # only exists for eligible rows (ranking metrics are never
            # computed for ineligible compounds, DD-049 layering) -- blank
            # there, matching every other per-computation column's existing
            # ineligible-row convention (final_rank, metric values, etc.).
            #
            if row.interaction_eligibility_pass:
                available_count = sum(
                    1 for m in declared if row.metric_values.get(m) is not None
                )
            else:
                available_count = ""
            record = {
                "final_rank": row.final_rank if row.final_rank is not None else "",
                "compound_id": row.compound_id,
                "representative_pose": row.representative_pose,
                "representative_pose_primary_metric": row.representative_pose_primary_metric,
                "interaction_eligibility_pass": str(row.interaction_eligibility_pass).lower(),
                "interaction_eligibility_failure_reason": row.interaction_eligibility_failure_reason,
                "docking_engine": row.docking_engine,
                "execution_primary_score": row.execution_primary or "",
                "heavy_atom_count": row.heavy_atom_count if row.heavy_atom_count is not None else "",
                "docking_score": _fmt(row.docking_score.value) if row.docking_score is not None else "",
                "docking_score_direction": row.docking_score.direction.value if row.docking_score is not None else "",
                "ranking_strategy": spec.strategy,
                "ranking_metrics_requested_count": requested_count,
                "ranking_metrics_available_count": available_count,
                "is_reference_compound": str(row.is_reference_compound).lower(),
                "tie_break_reason": row.tie_break_reason,
            }
            for metric in declared:
                if metric not in base_columns:
                    record[metric] = _fmt(row.metric_values.get(metric))
                if metric == METRIC_KEY_CONTACT_SATISFACTION:
                    record["key_contact_details"] = row.key_contact_details
                elif metric == METRIC_ESSENTIAL_RESIDUE_SATISFACTION:
                    record["essential_residue_satisfaction_details"] = (
                        row.essential_residue_satisfaction_details
                    )
                elif metric == METRIC_BINDING_SITE_COVERAGE:
                    record["binding_site_coverage_details"] = row.binding_site_coverage_details
                elif metric == METRIC_FINGERPRINT_SIMILARITY:
                    record["fingerprint_similarity_binary"] = _fmt(
                        row.reference_retention.jaccard_similarity
                        if row.reference_retention is not None else None
                    )
                    record["fingerprint_similarity_geometry"] = _fmt(
                        row.interaction_similarity_geometry
                    )
                    record["fingerprint_similarity_details"] = _retention_details_json(
                        row.reference_retention
                    )
            if is_aggregate:
                for metric in declared:
                    record[f"{metric}_rank"] = _fmt(row.component_ranks.get(metric))
                record["aggregate_rank_value"] = _fmt(row.aggregate_value)
            if spec.strategy != STRATEGY_LEXICOGRAPHIC:
                record["dscore"] = _fmt(row.dscore)
            writer.writerow(record)
