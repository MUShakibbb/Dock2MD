"""
Unit tests for ranking.py metric computation (DD-049 / DD-050 §1, §4, §6).

Focus: docking_score_per_heavy_atom direction-vs-ordering, missing-value
semantics, GNINA term extraction, key-contact validation, and the
whole-population availability guard.
"""

from __future__ import annotations

import json

import pytest

from dock2md import ranking
from dock2md.fingerprint import FeaturePolicy, InteractionFingerprint
from dock2md.models import DockingScore, ScoreDirection
from dock2md.ranking import (
    METRIC_BINDING_SITE_COVERAGE,
    METRIC_ESSENTIAL_RESIDUE_SATISFACTION,
    METRIC_HYDROGEN_BONDS,
    METRIC_KEY_CONTACT_SATISFACTION,
    CompoundRankingRow,
    KeyContact,
    KeyContactSet,
    RankingError,
    RankingSpec,
    compute_metric_value,
    metric_direction,
    rank_compounds,
)
from dock2md.requirement_expression import ExactFeaturePredicate, ResidueEngagementPredicate

_POLICY = FeaturePolicy.default()


def _score(value, name="vina_affinity", engine="vina", direction=ScoreDirection.LOWER_IS_BETTER):
    return DockingScore(engine=engine, name=name, value=value, direction=direction, units="kcal/mol")


def _fp(features):
    return InteractionFingerprint(
        identifier="q", pose=1, score_value=-10.0, features=frozenset(features),
        chemistry_basis="reference_chemistry",
        feature_policy_id=_POLICY.policy_id, feature_policy=_POLICY.policy_string,
    )


def _row(compound_id, score_value, hac, **kw):
    return CompoundRankingRow(
        compound_id=compound_id,
        representative_pose=1,
        representative_pose_primary_metric="docking_score",
        docking_engine="vina",
        docking_score=_score(score_value),
        heavy_atom_count=hac,
        raw_scores=kw.get("raw_scores"),
        query_fingerprint=kw.get("query_fingerprint"),
    )


# ---------- docking_score_per_heavy_atom: direction vs ordering ----------


def test_per_heavy_atom_direction_inherits_native():
    row = _row("A", -10.0, 20)
    assert metric_direction("docking_score_per_heavy_atom", row.docking_score) == ScoreDirection.LOWER_IS_BETTER
    assert metric_direction("docking_score", row.docking_score) == ScoreDirection.LOWER_IS_BETTER


def test_per_heavy_atom_may_change_ligand_ordering_but_preserves_direction():
    """
    DD-050 §1: dividing by a positive heavy-atom count preserves the
    metric's DIRECTION (lower stays better) but may reorder ligands.

    Ligand BIG: docking_score -11.0, 40 heavy atoms -> -0.275 per atom.
    Ligand SMALL: docking_score -9.0, 15 heavy atoms -> -0.600 per atom.

    By raw docking_score, BIG is best (-11.0 < -9.0). By per-heavy-atom,
    SMALL is best (-0.600 < -0.275) -- the ordering FLIPS, while both
    metrics remain lower_is_better.
    """
    big = _row("BIG", -11.0, 40)
    small = _row("SMALL", -9.0, 15)

    big_raw = compute_metric_value("docking_score", big)
    small_raw = compute_metric_value("docking_score", small)
    assert big_raw < small_raw  # BIG best by raw score

    big_norm = compute_metric_value("docking_score_per_heavy_atom", big)
    small_norm = compute_metric_value("docking_score_per_heavy_atom", small)
    assert small_norm < big_norm  # SMALL best by per-heavy-atom -> ORDER FLIPPED

    # Direction preserved for both: still lower_is_better.
    spec_raw = RankingSpec(strategy="single", metrics=("docking_score",), primary_metric="docking_score")
    ranked_raw = rank_compounds([_row("BIG", -11.0, 40), _row("SMALL", -9.0, 15)], spec_raw)
    assert [r.compound_id for r in ranked_raw] == ["BIG", "SMALL"]

    spec_norm = RankingSpec(
        strategy="single", metrics=("docking_score_per_heavy_atom",),
        primary_metric="docking_score",
    )
    ranked_norm = rank_compounds([_row("BIG", -11.0, 40), _row("SMALL", -9.0, 15)], spec_norm)
    assert [r.compound_id for r in ranked_norm] == ["SMALL", "BIG"]


def test_per_heavy_atom_null_when_hac_missing_for_one_compound():
    assert compute_metric_value("docking_score_per_heavy_atom", _row("A", -10.0, None)) is None
    assert compute_metric_value("docking_score_per_heavy_atom", _row("A", -10.0, 0)) is None
    assert compute_metric_value("docking_score_per_heavy_atom", _row("A", -10.0, 20)) == -0.5


def test_per_heavy_atom_all_population_missing_is_hard_error():
    rows = [_row("A", -10.0, None), _row("B", -9.0, None)]
    spec = RankingSpec(
        strategy="single", metrics=("docking_score_per_heavy_atom",),
        primary_metric="docking_score",
    )
    with pytest.raises(RankingError, match="unavailable for the entire"):
        rank_compounds(rows, spec)


# ---------- GNINA term extraction ----------


def test_gnina_non_finite_raw_term_is_missing_metric_value():
    """A NaN/inf GNINA raw term yields a None metric value (excluded from ranking), never NaN."""
    ds = _score(0.95, name="CNNscore", engine="gnina", direction=ScoreDirection.HIGHER_IS_BETTER)
    row = CompoundRankingRow(
        compound_id="G", representative_pose=1,
        representative_pose_primary_metric="cnn_score", docking_engine="gnina",
        docking_score=ds, heavy_atom_count=20,
        raw_scores={"CNNaffinity": float("nan"), "minimizedAffinity": float("inf")},
        query_fingerprint=None,
    )
    assert compute_metric_value("cnn_affinity", row) is None
    assert compute_metric_value("minimized_affinity", row) is None
    assert compute_metric_value("cnn_score", row) == 0.95  # the finite primary is unaffected


def test_gnina_term_value_from_primary_and_raw():
    ds = _score(0.95, name="CNNscore", engine="gnina", direction=ScoreDirection.HIGHER_IS_BETTER)
    row = CompoundRankingRow(
        compound_id="G", representative_pose=1,
        representative_pose_primary_metric="cnn_score", docking_engine="gnina",
        docking_score=ds, heavy_atom_count=20,
        raw_scores={"CNNaffinity": 6.2, "minimizedAffinity": -8.1},
        query_fingerprint=None,
    )
    assert compute_metric_value("cnn_score", row) == 0.95
    assert compute_metric_value("cnn_affinity", row) == 6.2
    assert compute_metric_value("minimized_affinity", row) == -8.1
    assert metric_direction("cnn_affinity", ds) == ScoreDirection.HIGHER_IS_BETTER
    assert metric_direction("minimized_affinity", ds) == ScoreDirection.LOWER_IS_BETTER


# ---------- key-contact validation + null-not-zero ----------


def test_key_contact_set_rejects_empty():
    with pytest.raises(RankingError, match="at least one contact"):
        KeyContactSet(contacts=())


def test_key_contact_set_rejects_negative_and_nonfinite_weight():
    p = ExactFeaturePredicate("A:ASP123:hydrogen_bond")
    with pytest.raises(RankingError, match="non-negative"):
        KeyContactSet(contacts=(KeyContact(p, -1.0),))
    with pytest.raises(RankingError, match="finite"):
        KeyContactSet(contacts=(KeyContact(p, float("inf")),))


def test_key_contact_set_rejects_zero_total_weight():
    p = ExactFeaturePredicate("A:ASP123:hydrogen_bond")
    with pytest.raises(RankingError, match="total weight must be > 0"):
        KeyContactSet(contacts=(KeyContact(p, 0.0),))


def test_key_contact_satisfaction_weighted_and_unweighted():
    contacts = KeyContactSet(contacts=(
        KeyContact(ResidueEngagementPredicate("A:ASP123")),
        KeyContact(ResidueEngagementPredicate("A:HIS57")),
    ))
    # Only ASP123 satisfied -> 1/2.
    assert contacts.satisfaction(_fp(["A:ASP123:hydrogen_bond"])) == 0.5
    # Both satisfied -> 1.0.
    assert contacts.satisfaction(_fp(["A:ASP123:hydrogen_bond", "A:HIS57:pi_stacking"])) == 1.0

    weighted = KeyContactSet(contacts=(
        KeyContact(ResidueEngagementPredicate("A:ASP123"), 3.0),
        KeyContact(ResidueEngagementPredicate("A:HIS57"), 1.0),
    ))
    # Only ASP123 (weight 3) satisfied -> 3/4.
    assert weighted.satisfaction(_fp(["A:ASP123:hydrogen_bond"])) == 0.75


def test_key_contact_satisfaction_null_when_no_fingerprint():
    contacts = KeyContactSet(contacts=(KeyContact(ResidueEngagementPredicate("A:ASP123")),))
    row = _row("A", -10.0, 20, query_fingerprint=None)
    # Technical failure -> None, NOT 0.0.
    assert compute_metric_value("key_contact_satisfaction", row, key_contacts=contacts) is None


# ---------- key_contact_details (DD-051 §4) ----------


def test_key_contact_details_deterministic_json_order_and_fields():
    contacts = KeyContactSet(contacts=(
        KeyContact(ResidueEngagementPredicate("A:ASP123"), 2.0),
        KeyContact(ExactFeaturePredicate("A:HIS57:pi_stacking"), 1.0),
    ))
    query = _fp(["A:ASP123:hydrogen_bond"])  # ASP123 satisfied, HIS57 pi_stacking not
    raw = contacts.details_json(query)
    entries = json.loads(raw)
    assert len(entries) == 2  # one object per CONFIGURED contact, declared order
    assert entries[0] == {"contact": "residue A:ASP123 engaged", "weight": 2.0, "satisfied": True}
    assert entries[1] == {"contact": "feature A:HIS57:pi_stacking", "weight": 1.0, "satisfied": False}


def test_key_contact_details_valid_fingerprint_no_satisfied_contacts_records_false():
    """A valid fingerprint with zero satisfied contacts is a real biological result -> every entry false, never blank."""
    contacts = KeyContactSet(contacts=(KeyContact(ResidueEngagementPredicate("A:ASP123")),))
    query = _fp(["B:GLY10:hydrophobic"])  # nothing relevant present
    raw = contacts.details_json(query)
    entries = json.loads(raw)
    assert entries == [{"contact": "residue A:ASP123 engaged", "weight": 1.0, "satisfied": False}]


def test_key_contact_details_technical_failure_is_unavailable_not_all_false():
    """query=None (technical failure) must NOT be represented as a JSON array of all-false entries."""
    contacts = KeyContactSet(contacts=(KeyContact(ResidueEngagementPredicate("A:ASP123")),))
    assert contacts.details_json(None) == ""


def test_key_contact_details_no_internal_class_names_leak():
    contacts = KeyContactSet(contacts=(
        KeyContact(ResidueEngagementPredicate("A:ASP123")),
        KeyContact(ExactFeaturePredicate("A:HIS57:pi_stacking")),
    ))
    raw = contacts.details_json(_fp(["A:ASP123:hydrogen_bond"]))
    assert "ResidueEngagementPredicate" not in raw
    assert "ExactFeaturePredicate" not in raw
    assert "Predicate" not in raw


def test_key_contact_details_wired_through_rank_compounds():
    """CompoundRankingRow.key_contact_details is populated exactly like its parent metric (same gating)."""
    contacts = KeyContactSet(contacts=(KeyContact(ResidueEngagementPredicate("A:ASP123")),))
    ok = _row("OK", -10.0, 20, query_fingerprint=_fp(["A:ASP123:hydrogen_bond"]))
    failed = _row("FAILED", -9.0, 20, query_fingerprint=None)
    spec = RankingSpec(
        strategy="single", metrics=(METRIC_KEY_CONTACT_SATISFACTION,), primary_metric="docking_score",
    )
    rank_compounds([ok, failed], spec, key_contacts=contacts)
    assert json.loads(ok.key_contact_details) == [
        {"contact": "residue A:ASP123 engaged", "weight": 1.0, "satisfied": True}
    ]
    assert failed.key_contact_details == ""  # technical failure -> blank, not all-false JSON


# ---------- essential_residue_satisfaction (DD-074B, mode: penalize) ----------
#
# Reuses KeyContactSet verbatim (every predicate weight fixed at 1.0 by
# workflow_config.py, since essential residues are not individually
# weighted) -- deliberately NOT a separate implementation, per the explicit
# project-owner constraint that this metric introduce no new mathematical
# machinery, only a new source of rank-normalized values.


def test_essential_residue_satisfaction_matches_project_owner_worked_example():
    """
    The exact worked example from project-owner review: three essential
    residues A/B/C (unweighted, i.e. weight 1.0 each -> a plain fraction).
    Ligand X satisfies A+B (2/3), ligand Y satisfies A only (1/3), ligand Z
    satisfies none (0/3).
    """
    essential = KeyContactSet(contacts=(
        KeyContact(ResidueEngagementPredicate("A:RES1")),  # "A"
        KeyContact(ResidueEngagementPredicate("A:RES2")),  # "B"
        KeyContact(ResidueEngagementPredicate("A:RES3")),  # "C"
    ))
    ligand_x = _fp(["A:RES1:hydrogen_bond", "A:RES2:hydrogen_bond"])
    ligand_y = _fp(["A:RES1:hydrogen_bond"])
    ligand_z = _fp(["B:RES9:hydrophobic"])  # none of the essential residues

    assert essential.satisfaction(ligand_x) == pytest.approx(2 / 3)
    assert essential.satisfaction(ligand_y) == pytest.approx(1 / 3)
    assert essential.satisfaction(ligand_z) == 0.0


def test_essential_residue_satisfaction_requires_configured_set():
    row = _row("A", -10.0, 20, query_fingerprint=_fp(["A:ASP123:hydrogen_bond"]))
    with pytest.raises(RankingError, match="essential_residue_satisfaction"):
        compute_metric_value(METRIC_ESSENTIAL_RESIDUE_SATISFACTION, row)


def test_essential_residue_satisfaction_null_when_no_fingerprint():
    essential = KeyContactSet(contacts=(KeyContact(ResidueEngagementPredicate("A:ASP123")),))
    row = _row("A", -10.0, 20, query_fingerprint=None)
    # Technical failure -> None, NOT 0.0 -- same rule as key_contact_satisfaction.
    assert compute_metric_value(
        METRIC_ESSENTIAL_RESIDUE_SATISFACTION, row, essential_residues=essential,
    ) is None


def test_essential_residue_satisfaction_direction_is_higher_is_better():
    assert metric_direction(METRIC_ESSENTIAL_RESIDUE_SATISFACTION, _score(-9.0)) == (
        ScoreDirection.HIGHER_IS_BETTER
    )


def test_essential_residue_satisfaction_details_wired_through_rank_compounds():
    """CompoundRankingRow.essential_residue_satisfaction_details is populated
    exactly like key_contact_details -- same gating, same JSON shape."""
    essential = KeyContactSet(contacts=(KeyContact(ResidueEngagementPredicate("A:ASP123")),))
    ok = _row("OK", -10.0, 20, query_fingerprint=_fp(["A:ASP123:hydrogen_bond"]))
    failed = _row("FAILED", -9.0, 20, query_fingerprint=None)
    spec = RankingSpec(
        strategy="single", metrics=(METRIC_ESSENTIAL_RESIDUE_SATISFACTION,),
        primary_metric="docking_score",
    )
    rank_compounds([ok, failed], spec, essential_residues=essential)
    assert json.loads(ok.essential_residue_satisfaction_details) == [
        {"contact": "residue A:ASP123 engaged", "weight": 1.0, "satisfied": True}
    ]
    assert failed.essential_residue_satisfaction_details == ""


def test_essential_residue_satisfaction_never_excludes_from_ranking():
    """
    The core DD-074B invariant: a compound satisfying ZERO essential
    residues still gets ranked (mode: penalize never gates) -- only
    'interaction_eligibility_pass' controls exclusion from `rank_compounds`,
    and this metric never touches that field.
    """
    essential = KeyContactSet(contacts=(
        KeyContact(ResidueEngagementPredicate("A:ASP123")),
        KeyContact(ResidueEngagementPredicate("A:HIS57")),
    ))
    satisfies_none = _row("NONE", -10.0, 20, query_fingerprint=_fp(["B:GLY10:hydrophobic"]))
    satisfies_both = _row("BOTH", -8.0, 20, query_fingerprint=_fp(
        ["A:ASP123:hydrogen_bond", "A:HIS57:pi_stacking"]
    ))
    assert satisfies_none.interaction_eligibility_pass is True  # default, untouched by this metric

    spec = RankingSpec(
        strategy="weighted_rank_sum",
        metrics=(METRIC_ESSENTIAL_RESIDUE_SATISFACTION, "docking_score"),
        primary_metric="docking_score", weights=(0.5, 0.5),
    )
    ranked = rank_compounds([satisfies_none, satisfies_both], spec, essential_residues=essential)
    # Both compounds are ranked (neither excluded); the 0/2-satisfaction
    # compound ranks worse on THAT metric, but is never dropped outright.
    assert {r.compound_id for r in ranked} == {"NONE", "BOTH"}
    assert satisfies_none.metric_values[METRIC_ESSENTIAL_RESIDUE_SATISFACTION] == 0.0
    assert satisfies_both.metric_values[METRIC_ESSENTIAL_RESIDUE_SATISFACTION] == 1.0


# ---------- hydrogen_bonds / binding_site_coverage (DD-074C) ----------


def test_hydrogen_bonds_counts_only_that_interaction_type():
    """A real, single-pose count -- other interaction types present on the
    same fingerprint must not be counted."""
    row = _row("A", -10.0, 20, query_fingerprint=_fp([
        "A:ASP123:hydrogen_bond", "A:HIS57:hydrogen_bond", "A:GLU166:salt_bridge",
    ]))
    assert compute_metric_value(METRIC_HYDROGEN_BONDS, row) == 2.0


def test_hydrogen_bonds_zero_when_none_present():
    row = _row("A", -10.0, 20, query_fingerprint=_fp(["A:GLU166:salt_bridge"]))
    assert compute_metric_value(METRIC_HYDROGEN_BONDS, row) == 0.0


def test_hydrogen_bonds_null_when_no_fingerprint():
    row = _row("A", -10.0, 20, query_fingerprint=None)
    assert compute_metric_value(METRIC_HYDROGEN_BONDS, row) is None


def test_hydrogen_bonds_requires_no_configured_set():
    """Unlike every other interaction-derived metric, hydrogen_bonds needs
    no config object at all -- compute_metric_value must not raise even
    with every optional kwarg omitted."""
    row = _row("A", -10.0, 20, query_fingerprint=_fp(["A:ASP123:hydrogen_bond"]))
    assert compute_metric_value(METRIC_HYDROGEN_BONDS, row) == 1.0


def test_hydrogen_bonds_direction_is_higher_is_better():
    assert metric_direction(METRIC_HYDROGEN_BONDS, _score(-9.0)) == ScoreDirection.HIGHER_IS_BETTER


def test_binding_site_coverage_unweighted_fraction():
    binding_site = KeyContactSet(contacts=(
        KeyContact(ResidueEngagementPredicate("A:LEU84")),
        KeyContact(ResidueEngagementPredicate("A:VAL111")),
        KeyContact(ResidueEngagementPredicate("A:MET102")),
        KeyContact(ResidueEngagementPredicate("A:TYR170")),
    ))
    # Engages 2 of 4 declared binding-site residues -> 0.5.
    query = _fp(["A:LEU84:hydrophobic", "A:VAL111:hydrophobic"])
    assert binding_site.satisfaction(query) == 0.5


def test_binding_site_coverage_requires_configured_set():
    row = _row("A", -10.0, 20, query_fingerprint=_fp(["A:LEU84:hydrophobic"]))
    with pytest.raises(RankingError, match="binding_site_coverage"):
        compute_metric_value(METRIC_BINDING_SITE_COVERAGE, row)


def test_binding_site_coverage_null_when_no_fingerprint():
    binding_site = KeyContactSet(contacts=(KeyContact(ResidueEngagementPredicate("A:LEU84")),))
    row = _row("A", -10.0, 20, query_fingerprint=None)
    assert compute_metric_value(
        METRIC_BINDING_SITE_COVERAGE, row, binding_site=binding_site,
    ) is None


def test_binding_site_coverage_details_wired_through_rank_compounds():
    binding_site = KeyContactSet(contacts=(KeyContact(ResidueEngagementPredicate("A:LEU84")),))
    ok = _row("OK", -10.0, 20, query_fingerprint=_fp(["A:LEU84:hydrophobic"]))
    failed = _row("FAILED", -9.0, 20, query_fingerprint=None)
    spec = RankingSpec(
        strategy="single", metrics=(METRIC_BINDING_SITE_COVERAGE,), primary_metric="docking_score",
    )
    rank_compounds([ok, failed], spec, binding_site=binding_site)
    assert json.loads(ok.binding_site_coverage_details) == [
        {"contact": "residue A:LEU84 engaged", "weight": 1.0, "satisfied": True}
    ]
    assert failed.binding_site_coverage_details == ""


def test_hydrogen_bonds_and_binding_site_coverage_both_participate_in_weighted_rank_sum():
    """Real end-to-end confirmation both new metrics plug into the
    existing, untouched rank-then-combine pipeline -- no parallel
    aggregation path."""
    binding_site = KeyContactSet(contacts=(
        KeyContact(ResidueEngagementPredicate("A:LEU84")),
        KeyContact(ResidueEngagementPredicate("A:VAL111")),
    ))
    strong = _row("STRONG", -10.0, 20, query_fingerprint=_fp([
        "A:ASP123:hydrogen_bond", "A:HIS57:hydrogen_bond",
        "A:LEU84:hydrophobic", "A:VAL111:hydrophobic",
    ]))
    weak = _row("WEAK", -9.0, 20, query_fingerprint=_fp(["A:GLU166:salt_bridge"]))
    spec = RankingSpec(
        strategy="weighted_rank_sum",
        metrics=(METRIC_HYDROGEN_BONDS, METRIC_BINDING_SITE_COVERAGE),
        primary_metric="docking_score", weights=(0.5, 0.5),
    )
    ranked = rank_compounds([strong, weak], spec, binding_site=binding_site)
    assert ranked[0].compound_id == "STRONG"  # more hydrogen bonds AND full site coverage
    assert strong.metric_values[METRIC_HYDROGEN_BONDS] == 2.0
    assert strong.metric_values[METRIC_BINDING_SITE_COVERAGE] == 1.0
    assert weak.metric_values[METRIC_HYDROGEN_BONDS] == 0.0
    assert weak.metric_values[METRIC_BINDING_SITE_COVERAGE] == 0.0


# ---------- fingerprint_similarity: guarded path (DD-050 §6) ----------


def test_fingerprint_similarity_uses_jaccard_on_compatible_fingerprints():
    ref = _fp(["A:ASP123:hydrogen_bond", "A:HIS57:pi_stacking"])
    row = _row("A", -10.0, 20, query_fingerprint=_fp(["A:ASP123:hydrogen_bond"]))
    # Jaccard: |{ASP123}| / |{ASP123, HIS57}| = 1/2.
    assert compute_metric_value(
        "fingerprint_similarity", row, reference_fingerprint=ref
    ) == 0.5


def test_fingerprint_similarity_null_when_query_missing():
    ref = _fp(["A:ASP123:hydrogen_bond"])
    row = _row("A", -10.0, 20, query_fingerprint=None)
    assert compute_metric_value("fingerprint_similarity", row, reference_fingerprint=ref) is None


def test_fingerprint_similarity_guard_fires_on_policy_mismatch():
    """
    DD-050 §6: the metric goes through compute_retention, which enforces
    FeaturePolicy compatibility -- proving it does NOT bypass the guard by
    calling the bare jaccard primitive. A reference built under a DIFFERENT
    (real) FeaturePolicy than the query must raise, not silently compare.
    """
    from dock2md.exceptions import FingerprintDatasetError
    from dock2md.fingerprint import FeaturePolicy

    # A genuinely different policy (hydrogen_bond only) -> a different, real
    # policy_id than the query's default policy. Construction is valid; the
    # comparison guard is what must reject it.
    restricted = FeaturePolicy(
        interaction_types=frozenset({"hydrogen_bond"}),
        residue_mode="unrestricted", residues=frozenset(),
    )
    assert restricted.policy_id != _POLICY.policy_id
    ref = InteractionFingerprint(
        identifier="ref", pose=1, score_value=-9.0,
        features=frozenset(["A:ASP123:hydrogen_bond"]),
        chemistry_basis="reference_chemistry",
        feature_policy_id=restricted.policy_id, feature_policy=restricted.policy_string,
    )
    row = _row("A", -10.0, 20, query_fingerprint=_fp(["A:ASP123:hydrogen_bond"]))
    with pytest.raises(FingerprintDatasetError, match="different feature polic"):
        compute_metric_value("fingerprint_similarity", row, reference_fingerprint=ref)


# ---------- DD-183 items 1/2: interaction_similarity details + geometry split ----------


def test_fingerprint_similarity_stashes_retention_details_on_row():
    ref = _fp(["A:ASP123:hydrogen_bond", "A:HIS57:pi_stacking"])
    row = _row("A", -10.0, 20, query_fingerprint=_fp(["A:ASP123:hydrogen_bond"]))
    value = compute_metric_value("fingerprint_similarity", row, reference_fingerprint=ref)
    assert value == 0.5
    assert row.reference_retention is not None
    assert row.reference_retention.shared_features == frozenset({"A:ASP123:hydrogen_bond"})
    assert row.reference_retention.lost_reference_features == frozenset({"A:HIS57:pi_stacking"})
    assert row.reference_retention.reference_feature_count == 2


def test_fingerprint_similarity_geometry_off_leaves_geometry_field_none():
    ref = _fp(["A:ASP123:hydrogen_bond"])
    row = _row("A", -10.0, 20, query_fingerprint=_fp(["A:ASP123:hydrogen_bond"]))
    compute_metric_value("fingerprint_similarity", row, reference_fingerprint=ref)
    assert row.interaction_similarity_geometry is None


def test_fingerprint_similarity_ungraded_match_equals_binary_when_geometry_on():
    """
    No geometry measurements on either fingerprint -> ungraded matches score
    1.0 (DD-179), so geometry-weighted == binary in this specific case --
    but the field must still be POPULATED (not left None) once geometry is
    on, and the returned value must still be geometry's (identical here,
    but via the geometry path, not a special-cased passthrough).
    """
    from dock2md.ranking import GeometryScoring

    ref = _fp(["A:ASP123:hydrogen_bond"])
    row = _row("A", -10.0, 20, query_fingerprint=_fp(["A:ASP123:hydrogen_bond"]))
    value = compute_metric_value(
        "fingerprint_similarity", row, reference_fingerprint=ref,
        geometry=GeometryScoring(interaction_similarity=True),
    )
    assert value == row.reference_retention.jaccard_similarity == 1.0
    assert row.interaction_similarity_geometry is not None
    assert value == row.interaction_similarity_geometry


def test_fingerprint_similarity_ranks_on_geometry_weighted_value_when_geometry_is_on():
    """
    DD-188 (supersedes DD-183 item 2). DD-183 made the metric's returned
    value -- what feeds `rank_compounds` AND the `fingerprint_similarity`
    column -- unconditionally the binary Jaccard value, reasoning that
    geometry must never "silently overwrite" it. That reasoning was right
    about the EXPLAINABILITY problem (the binary value and the matched/
    missed breakdown must never vanish) but wrong about ranking: it also
    made Geometry permanently unable to influence `interaction_similarity`
    ranking at all, contradicting DD-179's entire stated purpose for this
    metric. DD-188 returns the geometry-weighted value when geometry is on;
    the binary value stays fully recoverable via
    `row.reference_retention.jaccard_similarity` and its own
    `fingerprint_similarity_binary` column (see
    test_fingerprint_similarity_details_json_wired_through_write_final_ranking_csv).
    """
    from dock2md.ranking import GeometryScoring

    # Reference observed the bond at 2.9 A; the query reproduces it poorly
    # at 4.1 A -- inside PLIP's detection range but far from optimal, so
    # geometry must grade this below a perfect match.
    ref = InteractionFingerprint(
        identifier="ref", pose=1, score_value=0.0,
        features=frozenset(["A:ASP123:hydrogen_bond"]),
        chemistry_basis="reference_chemistry",
        feature_policy_id=_POLICY.policy_id, feature_policy=_POLICY.policy_string,
        geometry=(("A:ASP123:hydrogen_bond", ((2.9, None),)),),
    )
    query = InteractionFingerprint(
        identifier="q", pose=1, score_value=-10.0,
        features=frozenset(["A:ASP123:hydrogen_bond"]),
        chemistry_basis="reference_chemistry",
        feature_policy_id=_POLICY.policy_id, feature_policy=_POLICY.policy_string,
        geometry=(("A:ASP123:hydrogen_bond", ((4.1, None),)),),
    )

    binary_row = _row("A", -10.0, 20, query_fingerprint=query)
    binary_value = compute_metric_value(
        "fingerprint_similarity", binary_row, reference_fingerprint=ref,
    )
    assert binary_value == 1.0  # full Jaccard overlap, geometry off

    geo_row = _row("A", -10.0, 20, query_fingerprint=query)
    geo_value = compute_metric_value(
        "fingerprint_similarity", geo_row, reference_fingerprint=ref,
        geometry=GeometryScoring(interaction_similarity=True),
    )
    assert geo_value < binary_value
    assert geo_value == geo_row.interaction_similarity_geometry
    # DD-183's guarantee, kept: the binary value is still fully recoverable.
    assert geo_row.reference_retention.jaccard_similarity == binary_value


def test_fingerprint_similarity_details_json_wired_through_write_final_ranking_csv(tmp_path):
    ref = _fp(["A:ASP123:hydrogen_bond", "A:HIS57:pi_stacking"])
    row = _row("A", -10.0, 20, query_fingerprint=_fp(["A:ASP123:hydrogen_bond"]))
    spec = RankingSpec(strategy="single", metrics=("fingerprint_similarity",), primary_metric="docking_score")
    ranked = rank_compounds([row], spec, reference_fingerprint=ref)
    out = tmp_path / "final_ranking.csv"
    ranking.write_final_ranking_csv(ranked, [], spec, out)
    import csv as _csv
    with out.open() as handle:
        rows = list(_csv.DictReader(handle))
    assert len(rows) == 1
    assert rows[0]["fingerprint_similarity"] == repr(0.5)
    # DD-188: always present and equal to the ranked value when geometry is
    # off (the two columns diverge only once geometry is on).
    assert rows[0]["fingerprint_similarity_binary"] == repr(0.5)
    assert rows[0]["fingerprint_similarity_geometry"] == ""
    details = json.loads(rows[0]["fingerprint_similarity_details"])
    assert details == {
        "matched": 1, "reference_total": 2,
        "matched_features": ["A:ASP123:hydrogen_bond"],
        "missed_features": ["A:HIS57:pi_stacking"],
    }


# ---------- DD-183 item 6: is_reference_compound ----------


def test_is_reference_compound_flags_matching_identity(tmp_path):
    ref = _fp(["A:ASP123:hydrogen_bond"])  # identifier="q", pose=1
    matching_row = _row("q", -10.0, 20, query_fingerprint=_fp(["A:ASP123:hydrogen_bond"]))
    other_row = _row("B", -9.0, 20, query_fingerprint=_fp(["A:ASP123:hydrogen_bond"]))
    spec = RankingSpec(strategy="single", metrics=("fingerprint_similarity",), primary_metric="docking_score")
    ranked = rank_compounds([matching_row, other_row], spec, reference_fingerprint=ref)
    flagged = {r.compound_id: r.is_reference_compound for r in ranked}
    assert flagged == {"q": True, "B": False}
    # Still ranked, never dropped.
    assert all(r.final_rank is not None for r in ranked)


def test_is_reference_compound_false_when_no_reference_configured():
    row = _row("A", -10.0, 20)
    spec = RankingSpec(strategy="single", metrics=("docking_score",), primary_metric="docking_score")
    ranked = rank_compounds([row], spec)
    assert ranked[0].is_reference_compound is False


# ---------- DD-253 (F-11): final_ranking.csv column names are unique ----------

@pytest.mark.parametrize("strategy,metrics,weights", [
    ("single", ("docking_score",), None),
    ("lexicographic", ("docking_score", "docking_score_per_heavy_atom"), None),
    ("rank_sum", ("docking_score", "docking_score_per_heavy_atom"), None),
    ("weighted_rank_sum", ("docking_score", "docking_score_per_heavy_atom"), (1.0, 1.0)),
])
def test_final_ranking_header_has_no_duplicate_columns(strategy, metrics, weights, tmp_path):
    """
    F-11: `--metric docking_score --strategy single` wrote `docking_score`
    twice (base column + metric column); pandas reads the second copy as
    `docking_score.1`. The base column carries the value exactly once.
    """

    import csv as _csv

    rows = [_row("A", -10.0, 20), _row("B", -8.0, 10)]
    spec = RankingSpec(strategy=strategy, metrics=metrics, primary_metric="docking_score",
                       weights=weights)
    ranked = rank_compounds(rows, spec)
    out = tmp_path / "final_ranking.csv"
    ranking.write_final_ranking_csv(ranked, [], spec, out)
    with out.open(newline="") as handle:
        header = next(_csv.reader(handle))
    assert len(header) == len(set(header)), sorted({h for h in header if header.count(h) > 1})
    assert header.count("docking_score") == 1
    with out.open(newline="") as handle:
        by_id = {r["compound_id"]: r for r in _csv.DictReader(handle)}
    assert by_id["A"]["docking_score"] == repr(-10.0)
