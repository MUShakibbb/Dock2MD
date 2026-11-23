"""
Unit tests for FeatureSchema (fingerprint.py) and its CSV I/O
(fingerprint_dataset.py): the deterministic, ordered canonical feature
vocabulary a dense matrix export is built against, plus the
observed/fixed feature-space mode contract.
"""

from __future__ import annotations

import pytest

from dock2md.exceptions import FingerprintDatasetError
from dock2md.fingerprint import (
    FeaturePolicy,
    FeatureSchema,
    FeatureSpaceMode,
    InteractionFingerprint,
)
from dock2md.fingerprint_dataset import (
    read_feature_schema_csv,
    write_feature_schema_csv,
    write_matrix_csv,
)
from dock2md.retention import validate_schema_within_policy

_POLICY = FeaturePolicy.default()


def _fp(identifier, pose, features):
    return InteractionFingerprint(
        identifier=identifier, pose=pose, score_value=-10.0,
        features=frozenset(features), chemistry_basis="reference_chemistry",
        feature_policy_id=_POLICY.policy_id, feature_policy=_POLICY.policy_string,
    )


def test_schema_id_depends_only_on_feature_set_not_order():
    a = FeatureSchema(features=("A:ALA1:hydrophobic", "A:GLY2:hydrogen_bond"), mode="observed")
    b = FeatureSchema(features=("A:ALA1:hydrophobic", "A:GLY2:hydrogen_bond"), mode="fixed")
    assert a.schema_id == b.schema_id  # mode is provenance, not identity


def test_schema_rejects_unsorted_features():
    with pytest.raises(FingerprintDatasetError):
        FeatureSchema(features=("A:GLY2:hydrogen_bond", "A:ALA1:hydrophobic"), mode="observed")


def test_schema_rejects_duplicates():
    with pytest.raises(FingerprintDatasetError):
        FeatureSchema(features=("A:ALA1:hydrophobic", "A:ALA1:hydrophobic"), mode="observed")


def test_schema_rejects_empty():
    with pytest.raises(FingerprintDatasetError):
        FeatureSchema(features=(), mode="observed")


def test_schema_rejects_invalid_mode():
    with pytest.raises(FingerprintDatasetError):
        FeatureSchema(features=("A:ALA1:hydrophobic",), mode="bogus")


def test_from_fingerprints_derives_observed_schema():
    fps = [_fp("a", 1, ["A:ALA1:hydrophobic"]), _fp("b", 1, ["A:GLY2:hydrogen_bond"])]
    schema = FeatureSchema.from_fingerprints(fps)
    assert schema.mode == FeatureSpaceMode.OBSERVED
    assert schema.features == ("A:ALA1:hydrophobic", "A:GLY2:hydrogen_bond")


def test_schema_csv_round_trip(tmp_path):
    schema = FeatureSchema(
        features=("A:ALA1:hydrophobic", "A:GLY2:hydrogen_bond"), mode="observed",
    )
    path = tmp_path / "feature_schema.csv"
    write_feature_schema_csv(schema, path)

    reloaded = read_feature_schema_csv(path)
    assert reloaded.features == schema.features
    assert reloaded.schema_id == schema.schema_id
    assert reloaded.mode == FeatureSpaceMode.FIXED  # always FIXED when read back


def test_schema_csv_reader_normalizes_order(tmp_path):
    path = tmp_path / "feature_schema.csv"
    path.write_text(
        "order_index,feature_key\n0,A:GLY2:hydrogen_bond\n1,A:ALA1:hydrophobic\n",
        encoding="utf-8",
    )
    schema = read_feature_schema_csv(path)
    assert schema.features == ("A:ALA1:hydrophobic", "A:GLY2:hydrogen_bond")


def test_schema_csv_reader_rejects_duplicate_feature_key(tmp_path):
    path = tmp_path / "feature_schema.csv"
    path.write_text(
        "order_index,feature_key\n0,A:ALA1:hydrophobic\n1,A:ALA1:hydrophobic\n",
        encoding="utf-8",
    )
    with pytest.raises(FingerprintDatasetError):
        read_feature_schema_csv(path)


# ==========================================================
# Fixed-schema matrix export behavior
# ==========================================================


def test_fixed_schema_zero_fills_absent_features(tmp_path):
    fps = [_fp("a", 1, ["A:ALA1:hydrophobic"])]
    schema = FeatureSchema(
        features=("A:ALA1:hydrophobic", "A:GLY2:hydrogen_bond"), mode="fixed",
    )
    matrix_path = tmp_path / "matrix.csv"
    result = write_matrix_csv(fps, matrix_path, schema=schema)

    assert result.vocabulary == ["A:ALA1:hydrophobic", "A:GLY2:hydrogen_bond"]
    assert result.observed_outside_schema == []

    rows = matrix_path.read_text(encoding="utf-8").splitlines()
    header = rows[0].split(",")
    assert header[3:] == ["A:ALA1:hydrophobic", "A:GLY2:hydrogen_bond"]
    data_row = rows[1].split(",")
    assert data_row[3:] == ["1", "0"]  # GLY2 zero-filled, never omitted


def test_fixed_schema_excludes_and_reports_features_outside_schema(tmp_path):
    fps = [_fp("a", 1, ["A:ALA1:hydrophobic", "A:SER3:pi_stacking"])]
    schema = FeatureSchema(features=("A:ALA1:hydrophobic",), mode="fixed")
    matrix_path = tmp_path / "matrix.csv"
    result = write_matrix_csv(fps, matrix_path, schema=schema)

    assert result.vocabulary == ["A:ALA1:hydrophobic"]
    assert result.observed_outside_schema == ["A:SER3:pi_stacking"]

    rows = matrix_path.read_text(encoding="utf-8").splitlines()
    header = rows[0].split(",")
    assert "A:SER3:pi_stacking" not in header  # never silently widened


def test_observed_mode_unchanged_when_no_schema_given(tmp_path):
    fps = [_fp("a", 1, ["A:ALA1:hydrophobic"]), _fp("b", 1, ["A:GLY2:hydrogen_bond"])]
    matrix_path = tmp_path / "matrix.csv"
    result = write_matrix_csv(fps, matrix_path)

    assert result.vocabulary == ["A:ALA1:hydrophobic", "A:GLY2:hydrogen_bond"]
    assert result.observed_outside_schema == []


# ==========================================================
# FeaturePolicy / schema compatibility gate
# ==========================================================


def test_validate_schema_within_policy_accepts_compatible_schema():
    policy = FeaturePolicy.default()
    schema = FeatureSchema(features=("A:ALA1:hydrophobic",), mode="fixed")
    validate_schema_within_policy(schema, policy)  # must not raise


def test_validate_schema_within_policy_rejects_excluded_interaction_type():
    from dock2md.fingerprint import ResidueIdentity

    policy = FeaturePolicy(
        interaction_types=frozenset({"hydrophobic"}),
        residue_mode="unrestricted", residues=frozenset(),
    )
    schema = FeatureSchema(features=("A:ALA1:hydrogen_bond",), mode="fixed")

    with pytest.raises(FingerprintDatasetError):
        validate_schema_within_policy(schema, policy)


def test_validate_schema_within_policy_rejects_residue_outside_include_list():
    from dock2md.fingerprint import ResidueIdentity, parse_residue_key

    policy = FeaturePolicy(
        interaction_types=frozenset(FeaturePolicy.default().interaction_types),
        residue_mode="include", residues=frozenset({parse_residue_key("A:GLY2")}),
    )
    schema = FeatureSchema(features=("A:ALA1:hydrophobic",), mode="fixed")

    with pytest.raises(FingerprintDatasetError):
        validate_schema_within_policy(schema, policy)
