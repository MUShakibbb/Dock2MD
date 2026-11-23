"""
Integration test: the intended ML train/external-dataset workflow for
a fixed/frozen FeatureSchema -- derive a schema from one dataset, reuse
it, unmodified, against a genuinely DIFFERENT dataset.

Dataset A: 2 synthetic fingerprints, observed vocabulary of 3 features.
Dataset B: 1 synthetic fingerprint, deliberately missing one of A's
schema features and observing one feature entirely outside A's schema.

Entirely synthetic residue labels -- no biological claim is made or
implied by this test; it exercises the schema mechanism only.
"""

from __future__ import annotations

from dock2md.fingerprint import FeaturePolicy, FeatureSchema, InteractionFingerprint
from dock2md.fingerprint_dataset import (
    read_feature_schema_csv,
    write_feature_schema_csv,
    write_matrix_csv,
)

_POLICY = FeaturePolicy.default()


def _fp(identifier, pose, features):
    return InteractionFingerprint(
        identifier=identifier, pose=pose, score_value=-10.0,
        features=frozenset(features), chemistry_basis="reference_chemistry",
        feature_policy_id=_POLICY.policy_id, feature_policy=_POLICY.policy_string,
    )


DATASET_A = [
    _fp("a1", 1, ["A:ALA1:hydrophobic", "A:GLY2:hydrogen_bond"]),
    _fp("a2", 1, ["A:ALA1:hydrophobic", "A:SER3:pi_stacking"]),
]

# "A:GLY2:hydrogen_bond" (in A's schema) is absent from every dataset B
# fingerprint. "A:THR4:salt_bridge" is observed in B but was never
# observed anywhere in A, so it cannot be in A's schema.
DATASET_B = [
    _fp("b1", 1, ["A:ALA1:hydrophobic", "A:THR4:salt_bridge"]),
]


def test_two_dataset_frozen_schema_reuse(tmp_path):
    # Step 1: derive dataset A's schema and save it.
    schema_a = FeatureSchema.from_fingerprints(DATASET_A)
    assert schema_a.features == (
        "A:ALA1:hydrophobic", "A:GLY2:hydrogen_bond", "A:SER3:pi_stacking",
    )
    schema_path = tmp_path / "schema_a.csv"
    write_feature_schema_csv(schema_a, schema_path)

    # Step 2: build dataset A's own matrix under its own observed schema
    # (baseline, for column-order comparison below).
    matrix_a_path = tmp_path / "matrix_a.csv"
    result_a = write_matrix_csv(DATASET_A, matrix_a_path, schema=schema_a)
    assert result_a.vocabulary == list(schema_a.features)
    assert result_a.observed_outside_schema == []

    # Step 3: reload the saved schema (simulating a fresh process/dataset)
    # and apply it, UNMODIFIED, to the genuinely different dataset B.
    reloaded_schema = read_feature_schema_csv(schema_path)
    assert reloaded_schema.schema_id == schema_a.schema_id  # identical schema_id

    matrix_b_path = tmp_path / "matrix_b.csv"
    result_b = write_matrix_csv(DATASET_B, matrix_b_path, schema=reloaded_schema)

    # Identical feature column names AND order as dataset A's own matrix.
    assert result_b.vocabulary == result_a.vocabulary
    assert result_b.vocabulary == list(schema_a.features)

    # The schema feature absent from dataset B ("A:GLY2:hydrogen_bond")
    # is zero-filled, never omitted.
    rows_b = matrix_b_path.read_text(encoding="utf-8").splitlines()
    header_b = rows_b[0].split(",")
    assert "A:GLY2:hydrogen_bond" in header_b
    b1_row = rows_b[1].split(",")
    gly2_index = header_b.index("A:GLY2:hydrogen_bond")
    assert b1_row[gly2_index] == "0"
    ala1_index = header_b.index("A:ALA1:hydrophobic")
    assert b1_row[ala1_index] == "1"  # genuinely present in b1

    # The feature dataset B observes outside A's schema
    # ("A:THR4:salt_bridge") never silently expands the frozen schema.
    assert "A:THR4:salt_bridge" not in header_b
    assert result_b.observed_outside_schema == ["A:THR4:salt_bridge"]

    # feature_schema_id is unchanged by being applied to a new dataset.
    assert reloaded_schema.schema_id == schema_a.schema_id

    # Deterministic: re-running the exact same matrix export twice
    # produces byte-identical output.
    matrix_b_path_2 = tmp_path / "matrix_b_2.csv"
    write_matrix_csv(DATASET_B, matrix_b_path_2, schema=reloaded_schema)
    assert matrix_b_path.read_text(encoding="utf-8") == matrix_b_path_2.read_text(encoding="utf-8")
