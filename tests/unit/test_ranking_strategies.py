"""
Unit tests for ranking.py strategies + representative-pose selection
(DD-049 strategies, DD-050 §8).

Covers: average/fractional ranks for ties, compound_id never perturbing a
component rank, lexicographic exact-tie behavior, rank_sum missing-value
exclusion, weighted_rank_sum calculation, and GNINA execution-primary vs
ranking-primary representative-pose selection.
"""

from __future__ import annotations

import pytest

from dock2md.docking_scores import DockingScoreRecord
from dock2md.models import DockingScore, ScoreDirection
from dock2md.ranking import (
    CompoundRankingRow,
    RankingError,
    RankingSpec,
    _fractional_ranks,
    rank_compounds,
    select_representative_record,
)


def _score(value, name="vina_affinity", engine="vina", direction=ScoreDirection.LOWER_IS_BETTER):
    return DockingScore(engine=engine, name=name, value=value, direction=direction, units=None)


def _row(cid, score_value=-10.0, hac=20, **kw):
    return CompoundRankingRow(
        compound_id=cid, representative_pose=1,
        representative_pose_primary_metric="docking_score", docking_engine="vina",
        docking_score=_score(score_value), heavy_atom_count=hac,
        raw_scores=kw.get("raw_scores"), query_fingerprint=kw.get("query_fingerprint"),
    )


# ---------- average/fractional ranks ----------


def test_fractional_ranks_ties_1_2_2_4():
    # docking_score lower_is_better; values -> best-first ranks.
    # values: A=-12 (best), B=-11, C=-11 (tie with B), D=-9 (worst)
    rows = [_row("A", -12.0), _row("B", -11.0), _row("C", -11.0), _row("D", -9.0)]
    for r in rows:
        r.metric_values["docking_score"] = r.docking_score.value
    ranks = _fractional_ranks(rows, "docking_score", ScoreDirection.LOWER_IS_BETTER)
    by_cid = {r.compound_id: ranks[id(r)] for r in rows}
    assert by_cid == {"A": 1.0, "B": 2.5, "C": 2.5, "D": 4.0}


def test_compound_id_does_not_perturb_tied_component_ranks():
    # Two compounds with an EXACTLY equal metric value must get the same
    # average rank regardless of their identifiers.
    rows = [_row("ZZZ", -10.0), _row("AAA", -10.0)]
    for r in rows:
        r.metric_values["docking_score"] = r.docking_score.value
    ranks = _fractional_ranks(rows, "docking_score", ScoreDirection.LOWER_IS_BETTER)
    assert ranks[id(rows[0])] == ranks[id(rows[1])] == 1.5


# ---------- single ----------


def test_single_strategy_orders_best_first():
    rows = [_row("A", -9.0), _row("B", -12.0), _row("C", -10.0)]
    spec = RankingSpec(strategy="single", metrics=("docking_score",), primary_metric="docking_score")
    ranked = rank_compounds(rows, spec)
    assert [r.compound_id for r in ranked] == ["B", "C", "A"]
    assert [r.final_rank for r in ranked] == [1, 2, 3]


def test_single_tie_broken_only_by_compound_id_as_last_resort():
    rows = [_row("BBB", -10.0), _row("AAA", -10.0)]
    spec = RankingSpec(strategy="single", metrics=("docking_score",), primary_metric="docking_score")
    ranked = rank_compounds(rows, spec)
    # Equal score -> compound_id decides FINAL order only.
    assert [r.compound_id for r in ranked] == ["AAA", "BBB"]
    assert all("compound_id" in r.tie_break_reason for r in ranked)


# ---------- lexicographic ----------


def test_lexicographic_second_metric_breaks_only_exact_first_tie():
    # m1 = docking_score (lower better); m2 = key_contact_satisfaction (higher better).
    a = _row("A", -10.0); a2 = _row("B", -10.0); c = _row("C", -9.0)
    # A and B tie on docking_score; C is worse on docking_score.
    for r, kc in ((a, 0.2), (a2, 0.9), (c, 1.0)):
        r.metric_values["docking_score"] = r.docking_score.value
        r.metric_values["key_contact_satisfaction"] = kc
    spec = RankingSpec(
        strategy="lexicographic",
        metrics=("docking_score", "key_contact_satisfaction"),
        primary_metric="docking_score",
    )
    ranked = _rank_prepopulated([a, a2, c], spec)
    # docking_score first: A,B (=-10) beat C (=-9). Among A,B tie, higher
    # key_contact wins -> B before A. C last despite best contacts.
    assert [r.compound_id for r in ranked] == ["B", "A", "C"]


# ---------- rank_sum ----------


def test_rank_sum_missing_value_excludes_from_that_metric_only():
    """
    DD-051 §1: the aggregate is a NORMALIZED MEAN of available component
    ranks, not a raw sum. C is missing fingerprint_similarity entirely
    (only 1 of 2 declared metrics available); B has both metrics present.
    Under the OLD (pre-DD-051) unnormalized-sum formula, C's incomplete
    data (raw sum 3, one component) would out-rank B's complete data (raw
    sum 4, two components) -- exactly the missing-data-reward bias DD-051
    corrects. Under the normalized mean, B's complete, moderately-good
    data correctly out-ranks C's single, worse data point.
    """
    a = _row("A", -12.0); b = _row("B", -11.0); c = _row("C", -10.0)
    for r, m2 in ((a, 0.9), (b, 0.5), (c, None)):
        r.metric_values["docking_score"] = r.docking_score.value
        r.metric_values["fingerprint_similarity"] = m2
    spec = RankingSpec(
        strategy="rank_sum",
        metrics=("docking_score", "fingerprint_similarity"),
        primary_metric="docking_score",
    )
    ranked = _rank_prepopulated([a, b, c], spec)
    # docking_score ranks: A=1,B=2,C=3. fingerprint ranks over {A,B}: A=1,B=2 (C excluded).
    # normalized aggregate: A=(1+1)/2=1.0, B=(2+2)/2=2.0, C=3/1=3.0 (single component).
    assert [r.compound_id for r in ranked] == ["A", "B", "C"]
    assert a.component_ranks["docking_score"] == 1.0
    assert c.component_ranks["fingerprint_similarity"] is None
    assert a.aggregate_value == 1.0
    assert b.aggregate_value == 2.0
    assert c.aggregate_value == 3.0


def test_rank_sum_normalized_aggregate_exact_owner_example():
    """DD-051 exact worked example: A ranks=[1, missing], B ranks=[2, 1]."""
    a = _row("A", -12.0); b = _row("B", -11.0)
    for r, m2 in ((a, None), (b, 1.0)):
        r.metric_values["docking_score"] = r.docking_score.value
        r.metric_values["fingerprint_similarity"] = m2
    spec = RankingSpec(
        strategy="rank_sum",
        metrics=("docking_score", "fingerprint_similarity"),
        primary_metric="docking_score",
    )
    _rank_prepopulated([a, b], spec)
    assert a.aggregate_value == 1.0
    assert b.aggregate_value == 1.5
    # Never the old, unnormalized value.
    assert b.aggregate_value != 3.0


def test_weighted_rank_sum_normalized_aggregate_exact_owner_example():
    """DD-051 exact worked example, weights [0.7, 0.3]: A=1.0, B=1.7."""
    a = _row("A", -12.0); b = _row("B", -11.0)
    for r, m2 in ((a, None), (b, 1.0)):
        r.metric_values["docking_score"] = r.docking_score.value
        r.metric_values["fingerprint_similarity"] = m2
    spec = RankingSpec(
        strategy="weighted_rank_sum",
        metrics=("docking_score", "fingerprint_similarity"),
        primary_metric="docking_score",
        weights=(0.7, 0.3),
    )
    _rank_prepopulated([a, b], spec)
    assert a.aggregate_value == pytest.approx(1.0)
    assert b.aggregate_value == pytest.approx(1.7)


def test_rank_aggregate_zero_available_components_is_missing_no_crash():
    """A compound missing EVERY declared metric: aggregate is None, sorts last, never a ZeroDivisionError."""
    a = _row("A", -12.0); b = _row("B", -11.0)
    a.metric_values["docking_score"] = a.docking_score.value
    a.metric_values["fingerprint_similarity"] = 0.5
    b.metric_values["docking_score"] = None
    b.metric_values["fingerprint_similarity"] = None
    spec = RankingSpec(
        strategy="rank_sum",
        metrics=("docking_score", "fingerprint_similarity"),
        primary_metric="docking_score",
    )
    ranked = _rank_prepopulated([a, b], spec)
    assert b.aggregate_value is None
    assert a.aggregate_value is not None
    assert [r.compound_id for r in ranked] == ["A", "B"]


def test_rank_aggregate_one_available_component_equals_that_rank():
    """Exactly one available component: the mean of one value is that value itself."""
    a = _row("A", -12.0); b = _row("B", -11.0); z = _row("Z", -8.0)
    for r in (a, b):
        r.metric_values["docking_score"] = r.docking_score.value
        r.metric_values["fingerprint_similarity"] = None
    # Z carries fingerprint_similarity so the metric has SOME population
    # (otherwise the whole-population-unavailable guard fires); Z is not
    # asserted on below.
    z.metric_values["docking_score"] = z.docking_score.value
    z.metric_values["fingerprint_similarity"] = 0.5
    spec = RankingSpec(
        strategy="rank_sum",
        metrics=("docking_score", "fingerprint_similarity"),
        primary_metric="docking_score",
    )
    _rank_prepopulated([a, b, z], spec)
    # docking_score ranks over {A,B,Z}: A=1 (best, -12), B=2 (-11), Z=3 (-8).
    # A and B have only docking_score available -> aggregate == that rank.
    assert a.aggregate_value == 1.0
    assert b.aggregate_value == 2.0


def test_rank_sum_complete_coverage_ordering_preserved_numeric_value_changes():
    """
    DD-051 §1: for compounds with COMPLETE metric coverage, dividing every
    raw sum by the same constant (metric count) preserves relative
    ORDERING but changes the NUMERIC aggregate_rank_value -- must never be
    described as numerically unchanged for rank_sum.
    """
    a = _row("A", -12.0); b = _row("B", -11.0)
    for r, fp in ((a, 0.9), (b, 0.1)):
        r.metric_values["docking_score"] = r.docking_score.value
        r.metric_values["fingerprint_similarity"] = fp
    spec = RankingSpec(
        strategy="rank_sum",
        metrics=("docking_score", "fingerprint_similarity"),
        primary_metric="docking_score",
    )
    ranked = _rank_prepopulated([a, b], spec)
    # docking ranks: A=1,B=2. fingerprint ranks (higher better): A=1,B=2.
    # Old raw sum: A=1+1=2, B=2+2=4. New normalized mean: A=1.0, B=2.0.
    assert [r.compound_id for r in ranked] == ["A", "B"]  # ordering unchanged
    assert a.aggregate_value == 1.0  # numeric value changed from old 2.0
    assert b.aggregate_value == 2.0  # numeric value changed from old 4.0


def test_weighted_rank_sum_zero_weight_available_component_no_division_by_zero():
    """
    Edge case forced by the math, not the owner's worked example: C's
    ONLY available component (docking_score) carries a configured weight
    of exactly 0.0; C's other two declared metrics are missing. The
    denominator (sum of weights of C's AVAILABLE components) is therefore
    0.0 even though C has one available metric -- must not raise
    ZeroDivisionError, and correctly yields a missing aggregate (a
    zero-weighted rank carries no scientific information either way).
    `weight_total`, not a boolean "any component present" flag, is the
    correct zero-guard.
    """
    a = _row("A", -12.0); c = _row("C", -9.0)
    a.metric_values["docking_score"] = a.docking_score.value
    a.metric_values["fingerprint_similarity"] = 0.9
    a.metric_values["key_contact_satisfaction"] = 0.8
    c.metric_values["docking_score"] = c.docking_score.value  # only available; weight 0.0
    c.metric_values["fingerprint_similarity"] = None
    c.metric_values["key_contact_satisfaction"] = None
    spec = RankingSpec(
        strategy="weighted_rank_sum",
        metrics=("docking_score", "fingerprint_similarity", "key_contact_satisfaction"),
        primary_metric="docking_score",
        weights=(0.0, 0.5, 0.5),
    )
    ranked = _rank_prepopulated([a, c], spec)
    assert c.aggregate_value is None  # weight_total == 0.0 -> missing, not a crash
    assert a.aggregate_value is not None
    assert [r.compound_id for r in ranked] == ["A", "C"]  # C's missing aggregate sorts last


# ---------- weighted_rank_sum ----------


def test_weighted_rank_sum_calculation():
    a = _row("A", -12.0); b = _row("B", -11.0); c = _row("C", -10.0)
    for r, fp in ((a, 0.1), (b, 0.9), (c, 0.5)):
        r.metric_values["docking_score"] = r.docking_score.value
        r.metric_values["fingerprint_similarity"] = fp
    spec = RankingSpec(
        strategy="weighted_rank_sum",
        metrics=("docking_score", "fingerprint_similarity"),
        primary_metric="docking_score",
        weights=(0.5, 0.5),
    )
    ranked = _rank_prepopulated([a, b, c], spec)
    # docking ranks: A1,B2,C3. fingerprint (higher better): B1,C2,A3.
    # weighted (0.5 each): A=0.5*1+0.5*3=2.0; B=0.5*2+0.5*1=1.5; C=0.5*3+0.5*2=2.5.
    # ascending wins: B(1.5),A(2.0),C(2.5).
    assert [r.compound_id for r in ranked] == ["B", "A", "C"]
    assert b.aggregate_value == 1.5
    assert a.aggregate_value == 2.0
    assert c.aggregate_value == 2.5


def _rank_prepopulated(rows, spec):
    """
    Rank using metric_values already set on each row (bypass recompute).
    Mirrors rank_compounds' aggregate/strategy path exactly.
    """
    from dock2md import ranking
    eligible = [r for r in rows if r.interaction_eligibility_pass]
    for metric in dict.fromkeys(spec.metrics):
        ranking._require_metric_has_population(eligible, metric)
    if spec.strategy == "single":
        ranking._rank_single(eligible, spec)
    elif spec.strategy == "lexicographic":
        ranking._rank_lexicographic(eligible, spec)
    else:
        ranking._rank_aggregate(eligible, spec)
    return sorted(eligible, key=lambda r: r.final_rank)


# ---------- representative-pose selection (DD-050 §8) ----------


def _rec(identifier, pose, score, name, direction, raw=None, engine="gnina"):
    return DockingScoreRecord(
        identifier=identifier, docking_file=None, pose=pose,
        score=DockingScore(engine=engine, name=name, value=score, direction=direction, units=None),
        score_source="gnina_pdbqt", raw_scores=raw,
    )


def test_representative_pose_docking_score_is_native_best():
    recs = [
        _rec("L", 1, -9.0, "vina_affinity", ScoreDirection.LOWER_IS_BETTER, engine="vina"),
        _rec("L", 2, -11.0, "vina_affinity", ScoreDirection.LOWER_IS_BETTER, engine="vina"),
        _rec("L", 3, -10.0, "vina_affinity", ScoreDirection.LOWER_IS_BETTER, engine="vina"),
    ]
    best = select_representative_record(recs, "docking_score")
    assert best.pose == 2  # lowest (best) vina affinity


def test_gnina_execution_primary_differs_from_ranking_primary():
    """
    Execution primary = CNNscore (governs each pose's native score);
    ranking primary = cnn_affinity. Representative pose must be selected
    by cnn_affinity, NOT by pose_number == 1 / CNNscore ordering.
    """
    # Pose 1 has best CNNscore but NOT best CNNaffinity.
    recs = [
        _rec("L", 1, 0.95, "CNNscore", ScoreDirection.HIGHER_IS_BETTER, raw={"CNNaffinity": 5.0, "minimizedAffinity": -8.0}),
        _rec("L", 2, 0.80, "CNNscore", ScoreDirection.HIGHER_IS_BETTER, raw={"CNNaffinity": 7.5, "minimizedAffinity": -9.0}),
        _rec("L", 3, 0.70, "CNNscore", ScoreDirection.HIGHER_IS_BETTER, raw={"CNNaffinity": 6.0, "minimizedAffinity": -7.0}),
    ]
    # By CNNscore (execution primary) pose 1 is best.
    assert select_representative_record(recs, "cnn_score").pose == 1
    # By cnn_affinity (ranking primary) pose 2 is best -> representative.
    assert select_representative_record(recs, "cnn_affinity").pose == 2
    # By minimized_affinity (lower better) pose 2 is best.
    assert select_representative_record(recs, "minimized_affinity").pose == 2


def test_representative_pose_rejects_interaction_derived_metric():
    recs = [_rec("L", 1, -9.0, "vina_affinity", ScoreDirection.LOWER_IS_BETTER, engine="vina")]
    with pytest.raises(RankingError, match="cannot select a representative pose"):
        select_representative_record(recs, "key_contact_satisfaction")


def test_representative_pose_non_finite_raw_term_treated_as_missing():
    """
    Regression: a non-finite GNINA raw term (a degenerate `nan` in
    raw_scores) must NOT silently win representative-pose selection by
    insertion order -- it is treated as a MISSING value (sorts last), so a
    real finite pose is chosen deterministically. Old behavior: min() kept
    pose 1 because NaN compares False against everything.
    """
    recs = [
        _rec("L", 1, 0.9, "CNNscore", ScoreDirection.HIGHER_IS_BETTER,
             raw={"CNNaffinity": float("nan"), "minimizedAffinity": -8.0}),
        _rec("L", 2, 0.8, "CNNscore", ScoreDirection.HIGHER_IS_BETTER,
             raw={"CNNaffinity": 7.5, "minimizedAffinity": -9.0}),
    ]
    # Pose 1's cnn_affinity is NaN -> missing -> pose 2 (the only real value) wins.
    assert select_representative_record(recs, "cnn_affinity").pose == 2
    # And gnina_term_value reports the non-finite term as missing (None), not NaN.
    from dock2md.ranking import gnina_term_value
    assert gnina_term_value(recs[0].score, recs[0].raw_scores, "CNNaffinity") is None


def test_representative_pose_all_non_finite_raw_term_raises():
    """If EVERY pose's ranking-primary term is non-finite, that is all-missing -> hard error."""
    recs = [
        _rec("L", 1, 0.9, "CNNscore", ScoreDirection.HIGHER_IS_BETTER, raw={"CNNaffinity": float("nan")}),
        _rec("L", 2, 0.8, "CNNscore", ScoreDirection.HIGHER_IS_BETTER, raw={"CNNaffinity": float("inf")}),
    ]
    with pytest.raises(RankingError, match="No pose has a value"):
        select_representative_record(recs, "cnn_affinity")


# ---------- DD-183 item 3: DScore ----------


def test_dscore_single_unique_best_and_worst():
    rows = [_row("A", -12.0), _row("B", -11.0), _row("C", -9.0)]
    spec = RankingSpec(strategy="single", metrics=("docking_score",), primary_metric="docking_score")
    ranked = rank_compounds(rows, spec)
    by_cid = {r.compound_id: r.dscore for r in ranked}
    assert by_cid["A"] == 100.0
    assert by_cid["C"] == 0.0
    assert by_cid["B"] == pytest.approx(50.0)


def test_dscore_single_tied_best_scores_below_100():
    # A and B tie for best (avg rank 1.5 of 3) -> DScore = 100*(3-1.5)/(3-1) = 75.0
    rows = [_row("A", -12.0), _row("B", -12.0), _row("C", -9.0)]
    spec = RankingSpec(strategy="single", metrics=("docking_score",), primary_metric="docking_score")
    ranked = rank_compounds(rows, spec)
    by_cid = {r.compound_id: r.dscore for r in ranked}
    assert by_cid["A"] == by_cid["B"] == pytest.approx(75.0)
    assert by_cid["C"] == 0.0


def test_dscore_single_compound_n1_is_100():
    rows = [_row("A", -10.0)]
    spec = RankingSpec(strategy="single", metrics=("docking_score",), primary_metric="docking_score")
    ranked = rank_compounds(rows, spec)
    assert ranked[0].dscore == 100.0


def test_dscore_all_tied_gets_identical_degenerate_value():
    rows = [_row("A", -10.0), _row("B", -10.0), _row("C", -10.0)]
    spec = RankingSpec(strategy="single", metrics=("docking_score",), primary_metric="docking_score")
    ranked = rank_compounds(rows, spec)
    values = {r.dscore for r in ranked}
    assert len(values) == 1  # every compound shares the same (non-special-cased) DScore


def test_dscore_lexicographic_is_absent():
    rows = [_row("A", -10.0), _row("B", -9.0)]
    spec = RankingSpec(
        strategy="lexicographic",
        metrics=("docking_score", "docking_score_per_heavy_atom"),
        primary_metric="docking_score",
    )
    ranked = rank_compounds(rows, spec)
    assert all(r.dscore is None for r in ranked)


def test_dscore_weighted_rank_sum_uses_aggregate_value_fractional_rank():
    a = _row("A", -10.0); b = _row("B", -9.0); c = _row("C", -8.0)
    spec = RankingSpec(
        strategy="weighted_rank_sum",
        metrics=("docking_score", "docking_score_per_heavy_atom"),
        primary_metric="docking_score",
        weights=(0.5, 0.5),
    )
    ranked = rank_compounds([a, b, c], spec)
    assert ranked[0].dscore == 100.0
    assert ranked[-1].dscore == 0.0
    # Ties on aggregate_value must share an identical DScore too.
    for r in ranked:
        assert r.dscore is not None
