"""
Unit tests for required-feature screening (v1: exact-feature only):
`FeatureRequirement`'s self-validating invariants, `evaluate_requirement`'s
ALL/ANY math, `validate_requirement_within_policy`'s hard-reject
FeaturePolicy-incompatibility check, `warn_if_requirement_absent_from_
reference`'s warning-not-rejection behavior, and the requirement's
propagation through `screening.csv`/`retention_detail.csv` -- including
pose-level independence and output-safety/atomicity.

Pure in-memory fingerprints/policies -- no files except the CSV
round-trip tests, no RDKit, no PLIP.
"""

from __future__ import annotations

import csv

import pytest

from dock2md.exceptions import FingerprintDatasetError
from dock2md.fingerprint import (
    FeaturePolicy,
    InteractionFingerprint,
    ResidueIdentity,
    canonical_feature_key as K,
)
from dock2md.retention import (
    FeatureRequirement,
    evaluate_requirement,
    validate_requirement_within_policy,
    warn_if_requirement_absent_from_reference,
)
from dock2md.retention_dataset import write_retention_detail_csv, write_screening_csv

_DEFAULT_POLICY = FeaturePolicy.default()


def _fp(identifier="1", pose=1, features=frozenset(), policy=None, **kw):
    policy = policy or _DEFAULT_POLICY
    defaults = dict(
        identifier=identifier, pose=pose, score_value=-10.0, features=features,
        chemistry_basis="reference_chemistry",
        feature_policy_id=policy.policy_id, feature_policy=policy.policy_string,
    )
    defaults.update(kw)
    return InteractionFingerprint(**defaults)


# ==========================================================
# A. FeatureRequirement construction
# ==========================================================


def test_requirement_canonical_string_sorted():
    req = FeatureRequirement(
        features=frozenset({"A:TRP286:pi_stacking", "A:PHE295:hydrogen_bond"}),
        mode="all",
    )
    assert req.requirement_policy_string == (
        "features=A:PHE295:hydrogen_bond,A:TRP286:pi_stacking;mode=all"
    )


def test_requirement_policy_id_deterministic():
    a = FeatureRequirement(features=frozenset({"A:PHE295:hydrogen_bond"}), mode="all")
    b = FeatureRequirement(features=frozenset({"A:PHE295:hydrogen_bond"}), mode="all")
    assert a.requirement_policy_id == b.requirement_policy_id
    assert a.requirement_policy_id.startswith("req_")
    assert len(a.requirement_policy_id) == len("req_") + 12


def test_requirement_malformed_feature_rejected():
    with pytest.raises(FingerprintDatasetError, match="Malformed feature key"):
        FeatureRequirement(features=frozenset({"not-a-feature"}), mode="all")


def test_requirement_invalid_mode_rejected():
    with pytest.raises(FingerprintDatasetError, match="mode must be 'all' or 'any'"):
        FeatureRequirement(features=frozenset({"A:PHE295:hydrogen_bond"}), mode="majority")


def test_requirement_empty_feature_set_rejected():
    with pytest.raises(FingerprintDatasetError, match="must not be empty"):
        FeatureRequirement(features=frozenset(), mode="all")


# ==========================================================
# B. ALL mode
# ==========================================================


def test_all_mode_all_matched_passes():
    req = FeatureRequirement(
        features=frozenset({"A:PHE295:hydrogen_bond", "A:TRP286:pi_stacking"}), mode="all",
    )
    query = _fp(features=frozenset({"A:PHE295:hydrogen_bond", "A:TRP286:pi_stacking", "A:TRP86:hydrophobic"}))
    result = evaluate_requirement(query, req)
    assert result.required_feature_pass is True
    assert result.matched_required_feature_count == 2
    assert result.missing_required_feature_count == 0
    assert result.required_feature_fraction == 1.0


def test_all_mode_partial_matched_fails():
    req = FeatureRequirement(
        features=frozenset({"A:PHE295:hydrogen_bond", "A:TRP286:pi_stacking"}), mode="all",
    )
    query = _fp(features=frozenset({"A:PHE295:hydrogen_bond"}))
    result = evaluate_requirement(query, req)
    assert result.required_feature_pass is False
    assert result.matched_required_feature_count == 1
    assert result.missing_required_feature_count == 1
    assert result.required_feature_fraction == 0.5
    assert result.missing_required_features == frozenset({"A:TRP286:pi_stacking"})


def test_all_mode_none_matched_fails():
    req = FeatureRequirement(features=frozenset({"A:PHE295:hydrogen_bond"}), mode="all")
    query = _fp(features=frozenset({"A:TRP286:pi_stacking"}))
    result = evaluate_requirement(query, req)
    assert result.required_feature_pass is False
    assert result.matched_required_feature_count == 0
    assert result.required_feature_fraction == 0.0


# ==========================================================
# C. ANY mode
# ==========================================================


def test_any_mode_one_matched_passes():
    req = FeatureRequirement(
        features=frozenset({"A:PHE295:hydrogen_bond", "A:TRP286:pi_stacking"}), mode="any",
    )
    query = _fp(features=frozenset({"A:PHE295:hydrogen_bond"}))
    result = evaluate_requirement(query, req)
    assert result.required_feature_pass is True


def test_any_mode_multiple_matched_passes():
    req = FeatureRequirement(
        features=frozenset({"A:PHE295:hydrogen_bond", "A:TRP286:pi_stacking"}), mode="any",
    )
    query = _fp(features=frozenset({"A:PHE295:hydrogen_bond", "A:TRP286:pi_stacking"}))
    result = evaluate_requirement(query, req)
    assert result.required_feature_pass is True
    assert result.matched_required_feature_count == 2


def test_any_mode_none_matched_fails():
    req = FeatureRequirement(
        features=frozenset({"A:PHE295:hydrogen_bond", "A:TRP286:pi_stacking"}), mode="any",
    )
    query = _fp(features=frozenset({"A:TRP86:hydrophobic"}))
    result = evaluate_requirement(query, req)
    assert result.required_feature_pass is False
    assert result.matched_required_feature_count == 0


# ==========================================================
# D. Empty/inactive policy
# ==========================================================


def test_no_requirement_configured_returns_none():
    query = _fp(features=frozenset({"A:PHE295:hydrogen_bond"}))
    assert evaluate_requirement(query, None) is None


def test_no_requirement_configured_screening_csv_blank(tmp_path):
    reference = _fp(identifier="ref", features=frozenset({"A:PHE295:hydrogen_bond"}))
    path = tmp_path / "screening.csv"
    write_screening_csv([reference], reference, path, requirement=None)

    with path.open() as handle:
        row = next(csv.DictReader(handle))

    for column in (
        "requirement_policy_id", "requirement_policy", "required_feature_count",
        "matched_required_feature_count", "missing_required_feature_count",
        "required_feature_fraction", "required_feature_pass",
    ):
        assert row[column] == ""


# ==========================================================
# E. FeaturePolicy incompatibility (hard reject)
# ==========================================================


def test_required_type_excluded_by_policy_rejected():
    policy = FeaturePolicy(
        interaction_types=frozenset({"pi_stacking"}), residue_mode="unrestricted", residues=frozenset(),
    )
    req = FeatureRequirement(features=frozenset({"A:PHE295:hydrogen_bond"}), mode="all")
    with pytest.raises(FingerprintDatasetError, match="could never be satisfied"):
        validate_requirement_within_policy(req, policy)


def test_required_residue_excluded_by_policy_rejected():
    policy = FeaturePolicy(
        interaction_types=frozenset({"hydrogen_bond"}), residue_mode="exclude",
        residues=frozenset({ResidueIdentity(chain="A", resname="PHE", resnum=295)}),
    )
    req = FeatureRequirement(features=frozenset({"A:PHE295:hydrogen_bond"}), mode="all")
    with pytest.raises(FingerprintDatasetError, match="could never be satisfied"):
        validate_requirement_within_policy(req, policy)


def test_required_residue_not_in_include_allowset_rejected():
    policy = FeaturePolicy(
        interaction_types=frozenset({"hydrogen_bond"}), residue_mode="include",
        residues=frozenset({ResidueIdentity(chain="A", resname="TRP", resnum=286)}),
    )
    req = FeatureRequirement(features=frozenset({"A:PHE295:hydrogen_bond"}), mode="all")
    with pytest.raises(FingerprintDatasetError, match="could never be satisfied"):
        validate_requirement_within_policy(req, policy)


def test_required_feature_satisfiable_under_policy_accepted():
    policy = FeaturePolicy(
        interaction_types=frozenset({"hydrogen_bond"}), residue_mode="include",
        residues=frozenset({ResidueIdentity(chain="A", resname="PHE", resnum=295)}),
    )
    req = FeatureRequirement(features=frozenset({"A:PHE295:hydrogen_bond"}), mode="all")
    validate_requirement_within_policy(req, policy)  # must not raise


def test_none_requirement_never_rejected_by_any_policy():
    policy = FeaturePolicy(
        interaction_types=frozenset({"pi_stacking"}), residue_mode="unrestricted", residues=frozenset(),
    )
    validate_requirement_within_policy(None, policy)  # must not raise


# ==========================================================
# F. Reference validation (warning, not rejection)
# ==========================================================


def test_requirement_absent_from_reference_warns(caplog):
    req = FeatureRequirement(features=frozenset({"A:TRP999:pi_stacking"}), mode="all")
    reference = _fp(identifier="ref", features=frozenset({"A:PHE295:hydrogen_bond"}))

    with caplog.at_level("WARNING"):
        warn_if_requirement_absent_from_reference(req, reference)

    assert any("absent from the reference" in record.message for record in caplog.records)


def test_requirement_present_in_reference_no_warning(caplog):
    req = FeatureRequirement(features=frozenset({"A:PHE295:hydrogen_bond"}), mode="all")
    reference = _fp(identifier="ref", features=frozenset({"A:PHE295:hydrogen_bond"}))

    with caplog.at_level("WARNING"):
        warn_if_requirement_absent_from_reference(req, reference)

    assert not caplog.records


def test_requirement_against_zero_interactions_reference_warns(caplog):
    req = FeatureRequirement(features=frozenset({"A:PHE295:hydrogen_bond"}), mode="all")
    reference = _fp(identifier="ref", features=frozenset())  # genuinely zero-interaction

    with caplog.at_level("WARNING"):
        warn_if_requirement_absent_from_reference(req, reference)

    assert any("absent from the reference" in record.message for record in caplog.records)


def test_none_requirement_never_warns(caplog):
    reference = _fp(identifier="ref", features=frozenset())
    with caplog.at_level("WARNING"):
        warn_if_requirement_absent_from_reference(None, reference)
    assert not caplog.records


# ==========================================================
# H. Pose-level independence
# ==========================================================


def test_pose_level_independent_pass_fail(tmp_path):
    req = FeatureRequirement(features=frozenset({"A:PHE295:hydrogen_bond"}), mode="all")
    reference = _fp(identifier="ref", pose=1, features=frozenset({"A:PHE295:hydrogen_bond"}))

    pose_1 = _fp(identifier="X", pose=1, features=frozenset({"A:PHE295:hydrogen_bond"}))
    pose_2 = _fp(identifier="X", pose=2, features=frozenset({"A:TRP286:pi_stacking"}))

    path = tmp_path / "screening.csv"
    write_screening_csv([pose_1, pose_2, reference], reference, path, requirement=req)

    with path.open() as handle:
        rows = {row["pose"]: row for row in csv.DictReader(handle) if row["identifier"] == "X"}

    assert rows["1"]["required_feature_pass"] == "True"
    assert rows["2"]["required_feature_pass"] == "False"


# ==========================================================
# J. screening.csv schema/provenance
# ==========================================================


def test_screening_csv_requirement_provenance_populated(tmp_path):
    req = FeatureRequirement(features=frozenset({"A:PHE295:hydrogen_bond"}), mode="all")
    reference = _fp(identifier="ref", features=frozenset({"A:PHE295:hydrogen_bond"}))
    path = tmp_path / "screening.csv"
    write_screening_csv([reference], reference, path, requirement=req)

    with path.open() as handle:
        row = next(csv.DictReader(handle))

    assert row["requirement_policy_id"] == req.requirement_policy_id
    assert row["requirement_policy"] == req.requirement_policy_string
    assert row["required_feature_count"] == "1"
    assert row["matched_required_feature_count"] == "1"
    assert row["missing_required_feature_count"] == "0"
    assert row["required_feature_fraction"] == "1.0"
    assert row["required_feature_pass"] == "True"


# ==========================================================
# K. retention_detail.csv matched/missing feature lists
# ==========================================================


def test_retention_detail_csv_matched_missing_lists(tmp_path):
    req = FeatureRequirement(
        features=frozenset({"A:PHE295:hydrogen_bond", "A:TRP286:pi_stacking"}), mode="all",
    )
    reference = _fp(identifier="ref", features=frozenset({"A:PHE295:hydrogen_bond"}))
    query = _fp(identifier="q", features=frozenset({"A:PHE295:hydrogen_bond"}))

    path = tmp_path / "retention_detail.csv"
    write_retention_detail_csv([query], reference, path, requirement=req)

    with path.open() as handle:
        row = next(csv.DictReader(handle))

    assert row["matched_required_features"] == "A:PHE295:hydrogen_bond"
    assert row["missing_required_features"] == "A:TRP286:pi_stacking"
    assert row["requirement_policy_id"] == req.requirement_policy_id


def test_retention_detail_csv_blank_when_no_requirement(tmp_path):
    reference = _fp(identifier="ref", features=frozenset({"A:PHE295:hydrogen_bond"}))
    path = tmp_path / "retention_detail.csv"
    write_retention_detail_csv([reference], reference, path, requirement=None)

    with path.open() as handle:
        row = next(csv.DictReader(handle))

    assert row["matched_required_features"] == ""
    assert row["missing_required_features"] == ""
    assert row["requirement_policy_id"] == ""


# ==========================================================
# M. Output-safety / failure atomicity
# ==========================================================


def test_unsatisfiable_requirement_rejected_before_any_config_side_effect(tmp_path):
    #
    # Mirrors the FeaturePolicy-era pattern: FingerprintConfig's own
    # __post_init__ raises before FingerprintEngine.run() -- and
    # therefore before preflight_outputs()/any file write -- is ever
    # reached.
    #
    from dock2md.utils import FingerprintConfig

    policy = FeaturePolicy(
        interaction_types=frozenset({"pi_stacking"}), residue_mode="unrestricted", residues=frozenset(),
    )

    with pytest.raises(FingerprintDatasetError, match="could never be satisfied"):
        FingerprintConfig(
            interactions_csv=tmp_path / "interactions.csv",
            summary_csv=tmp_path / "interactions.summary.csv",
            output=tmp_path / "fingerprints.csv",
            feature_policy=policy,
            requirement=FeatureRequirement(
                features=frozenset({"A:PHE295:hydrogen_bond"}), mode="all",
            ),
        )

    assert not (tmp_path / "fingerprints.csv").exists()
