"""
Unit tests for fingerprint.py's pure math/model layer (Jaccard
similarity, canonical feature-key construction) and
fingerprint_dataset.py's feature-deduplication behavior. No files, no
RDKit, no PLIP -- pure in-memory data structures.
"""

from __future__ import annotations

import csv

import pytest

from dock2md.exceptions import FingerprintDatasetError
from dock2md.fingerprint import FeaturePolicy, InteractionFingerprint, canonical_feature_key, jaccard_similarity
from dock2md.fingerprint_dataset import build_fingerprints, write_pairwise_csv


# ==========================================================
# Jaccard similarity
# ==========================================================


def test_jaccard_identical_sets_is_one():
    a = frozenset({"A:PHE295:hydrogen_bond", "A:TRP286:pi_stacking"})
    assert jaccard_similarity(a, a) == 1.0


def test_jaccard_disjoint_sets_is_zero():
    a = frozenset({"A:PHE295:hydrogen_bond"})
    b = frozenset({"A:TRP286:pi_stacking"})
    assert jaccard_similarity(a, b) == 0.0


def test_jaccard_both_empty_is_one():
    assert jaccard_similarity(frozenset(), frozenset()) == 1.0


def test_jaccard_one_empty_is_zero():
    a = frozenset({"A:PHE295:hydrogen_bond"})
    assert jaccard_similarity(a, frozenset()) == 0.0
    assert jaccard_similarity(frozenset(), a) == 0.0


def test_jaccard_intersection_one_union_three_is_exact_third():
    a = frozenset({"A:PHE295:hydrogen_bond", "A:TRP286:pi_stacking"})
    b = frozenset({"A:PHE295:hydrogen_bond", "A:TYR341:hydrophobic"})
    # intersection = {PHE295 hydrogen_bond} -> 1
    # union = {PHE295 hb, TRP286 pi, TYR341 hydrophobic} -> 3
    assert jaccard_similarity(a, b) == pytest.approx(1 / 3)


# ==========================================================
# Canonical feature key
# ==========================================================


def test_interaction_type_changes_feature_identity():
    key_a = canonical_feature_key("A", "TRP", 286, "hydrophobic")
    key_b = canonical_feature_key("A", "TRP", 286, "pi_stacking")
    assert key_a != key_b


def test_protein_chain_changes_feature_identity():
    key_a = canonical_feature_key("A", "TRP", 286, "hydrophobic")
    key_b = canonical_feature_key("B", "TRP", 286, "hydrophobic")
    assert key_a != key_b


def test_blank_chain_becomes_placeholder():
    key = canonical_feature_key("", "PHE", 100, "hydrophobic")
    assert key == "_:PHE100:hydrophobic"

    key_whitespace = canonical_feature_key("   ", "PHE", 100, "hydrophobic")
    assert key_whitespace == "_:PHE100:hydrophobic"


def test_unrecognized_interaction_type_rejected():
    with pytest.raises(FingerprintDatasetError):
        canonical_feature_key("A", "TRP", 286, "not_a_real_type")


# ------------------------------- DD-191: chain/resname case is normalized

def test_chain_case_does_not_change_feature_identity():
    """DD-191. 'a' and 'A' must be the SAME feature key, not two features
    that silently fail to match each other."""
    key_upper = canonical_feature_key("A", "TRP", 286, "pi_stacking")
    key_lower = canonical_feature_key("a", "TRP", 286, "pi_stacking")
    assert key_upper == key_lower == "A:TRP286:pi_stacking"


def test_resname_case_does_not_change_feature_identity():
    key_upper = canonical_feature_key("A", "TRP", 286, "pi_stacking")
    key_lower = canonical_feature_key("A", "trp", 286, "pi_stacking")
    assert key_upper == key_lower == "A:TRP286:pi_stacking"


def test_mixed_case_chain_and_resname_still_normalize():
    key = canonical_feature_key("a", "Trp", 286, "pi_stacking")
    assert key == "A:TRP286:pi_stacking"


def test_interaction_type_is_not_case_normalized():
    """
    DD-191 scope boundary: interaction_type is drawn exclusively from
    KNOWN_INTERACTION_TYPES (an internal, lowercase-by-convention
    vocabulary this project controls), not from external, case-variable
    upstream data like chain/resname -- so it is validated, not
    normalized, and an unrecognized-case variant is still refused rather
    than silently coerced.
    """
    with pytest.raises(FingerprintDatasetError):
        canonical_feature_key("A", "TRP", 286, "PI_STACKING")


def test_case_differing_features_score_full_similarity_not_zero():
    """
    DD-191, the actual failure mode fixed: before this, a candidate whose
    PLIP output happened to differ in case from the reference on a shared
    residue would score that contact as ABSENT (Jaccard 0.0 contribution)
    instead of present -- silently deflating interaction_similarity, the
    metric carrying Experiment B's frozen 0.60 weight. Asserted on the
    similarity OUTCOME, not merely on string equality, so a future change
    that keeps the strings equal but breaks the set-membership path (e.g.
    a differently-cased duplicate slipping into one side only) would still
    be caught.
    """
    reference = frozenset({canonical_feature_key("A", "TRP", 286, "pi_stacking")})
    candidate = frozenset({canonical_feature_key("a", "trp", 286, "pi_stacking")})
    assert candidate == reference  # the invariant itself, pinned
    assert jaccard_similarity(candidate, reference) == 1.0


# ==========================================================
# Duplicate interaction rows collapse to one binary feature
# ==========================================================


def _summary_row(identifier: str, pose: int, count: int) -> dict:
    return {
        "identifier": identifier, "pose": str(pose), "cid": "",
        "ligand_source": "explicit_ligand", "status": "ok",
        "interaction_count": str(count), "failure_stage": "",
        "exception_type": "", "message": "",
    }


def _interaction_row(
    identifier: str, pose: int, chain: str, resname: str, resnum: int,
    interaction_type: str, score_value: str = "-10.0",
) -> dict:
    return {
        "identifier": identifier, "pose": str(pose), "score_value": score_value,
        "protein_chain": chain, "protein_resname": resname,
        "protein_resnum": str(resnum), "ligand_chain": "L",
        "ligand_resname": "LIG", "ligand_resnum": "1",
        "interaction_type": interaction_type, "protein_atom_ids": "1",
        "ligand_atom_ids": "2", "distance": "3.5", "angle": "",
        "source": "PLIP", "ligand_source": "explicit_ligand", "details": "",
    }


def test_duplicate_interaction_rows_collapse_to_one_feature():
    #
    # Two distinct atom-level interaction rows that both map to the
    # SAME canonical residue+type feature (e.g. two separate
    # hydrophobic contact atoms on the same residue) must collapse to
    # exactly one feature in the fingerprint -- the fingerprint is a
    # residue+type presence/absence set, not an atom-pair count.
    #
    rows = [
        _interaction_row("42", 1, "A", "TRP", 286, "hydrophobic"),
        _interaction_row("42", 1, "A", "TRP", 286, "hydrophobic"),
    ]
    summary = [_summary_row("42", 1, count=2)]

    fingerprints, failed = build_fingerprints(rows, summary)

    assert not failed
    assert len(fingerprints) == 1
    assert fingerprints[0].features == frozenset({"A:TRP286:hydrophobic"})
    assert fingerprints[0].feature_count == 1


# ==========================================================
# Pairwise similarity matrix: symmetry, diagonal, ordering
# ==========================================================


_DEFAULT_POLICY = FeaturePolicy.default()


def _fp(identifier, pose, features):
    return InteractionFingerprint(
        identifier=identifier, pose=pose, score_value=-10.0,
        features=frozenset(features), chemistry_basis="reference_chemistry",
        feature_policy_id=_DEFAULT_POLICY.policy_id,
        feature_policy=_DEFAULT_POLICY.policy_string,
    )


def test_pairwise_matrix_symmetric_diagonal_and_deterministically_ordered(tmp_path):
    #
    # Three synthetic fingerprints, deliberately constructed and passed
    # in an order that does NOT match (identifier, pose) sort order,
    # to directly exercise write_pairwise_csv's own sorting rather than
    # incidentally relying on caller-supplied order.
    #
    fp_c = _fp("C", 1, {"A:PHE100:hydrogen_bond"})
    fp_a = _fp("A", 2, {"A:PHE100:hydrogen_bond", "A:TRP200:pi_stacking"})
    fp_a1 = _fp("A", 1, {"A:TRP200:pi_stacking"})

    path = tmp_path / "pairwise.csv"
    write_pairwise_csv([fp_c, fp_a, fp_a1], path)

    with path.open(newline="", encoding="utf-8") as handle:
        rows = list(csv.reader(handle))

    header = rows[0]
    # Deterministic (identifier, pose) ordering: A/1, A/2, C/1 -- not
    # the [C, A/2, A/1] order the fingerprints were passed in. The
    # first header cell is the explicit, stable "identifier" label
    # (not a blank cell, which pandas would read as "Unnamed: 0").
    assert header == ["identifier", "A_pose1", "A_pose2", "C_pose1"]

    row_labels = [row[0] for row in rows[1:]]
    assert row_labels == ["A_pose1", "A_pose2", "C_pose1"]

    matrix = [[float(v) for v in row[1:]] for row in rows[1:]]

    # Diagonal is exactly 1.0.
    assert matrix[0][0] == matrix[1][1] == matrix[2][2] == 1.0

    # Symmetric: M[i][j] == M[j][i] for every off-diagonal pair.
    for i in range(3):
        for j in range(3):
            assert matrix[i][j] == matrix[j][i]

    # A hand-computed off-diagonal value: A/1 ({TRP200:pi_stacking}) vs
    # A/2 ({PHE100:hydrogen_bond, TRP200:pi_stacking}) -- intersection=1,
    # union=2 -> Jaccard 0.5.
    assert matrix[0][1] == pytest.approx(0.5)

    # A/1 vs C/1: disjoint feature sets -> Jaccard 0.0.
    assert matrix[0][2] == pytest.approx(0.0)
