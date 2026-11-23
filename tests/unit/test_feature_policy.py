"""
Unit tests for the fingerprint-flexibility subsystem: `FeaturePolicy`'s
self-validating invariants, `ResidueIdentity`/`parse_residue_key`,
`resolve_feature_policy`'s CLI-context normalization,
`require_matching_feature_policy`, `InteractionFingerprint`'s
feature-policy provenance validation, `build_fingerprints()`'s
interaction-type/residue filtering, `validate_reference_not_policy_emptied`,
and `write_pairwise_csv`'s homogeneity gate.

Pure in-memory rows/fingerprints/policies -- no files, no RDKit, no
PLIP, except where a real CSV round-trip is the thing actually being
tested.
"""

from __future__ import annotations

import csv
import hashlib

import pytest

from dock2md.exceptions import FingerprintDatasetError
from dock2md.fingerprint import (
    FeaturePolicy,
    InteractionFingerprint,
    KNOWN_INTERACTION_TYPES,
    ResidueIdentity,
    canonical_feature_key as K,
    parse_residue_key,
    require_matching_feature_policy,
)
from dock2md.fingerprint_dataset import (
    build_fingerprints,
    validate_reference_not_policy_emptied,
    write_pairwise_csv,
)
from dock2md.utils import resolve_feature_policy

_DEFAULT = FeaturePolicy.default()


def _fp(identifier="1", features=frozenset(), chemistry_basis="reference_chemistry", policy=None, **kw):
    policy = policy or _DEFAULT
    defaults = dict(
        identifier=identifier, pose=1, score_value=-10.0, features=features,
        chemistry_basis=chemistry_basis,
        feature_policy_id=policy.policy_id, feature_policy=policy.policy_string,
    )
    defaults.update(kw)
    return InteractionFingerprint(**defaults)


def _interaction_row(**overrides) -> dict:
    row = {
        "identifier": "1", "pose": "1", "score_value": "-10.0",
        "protein_chain": "A", "protein_resname": "PHE", "protein_resnum": "295",
        "interaction_type": "hydrogen_bond",
        "chemistry_basis": "reference_chemistry", "ligand_source": "explicit_ligand",
    }
    row.update(overrides)
    return row


def _summary_row(**overrides) -> dict:
    row = {
        "identifier": "1", "pose": "1", "status": "ok", "interaction_count": "1",
        "chemistry_basis": "reference_chemistry", "ligand_source": "explicit_ligand",
    }
    row.update(overrides)
    return row


# ==========================================================
# FeaturePolicy.__post_init__ invariants
# ==========================================================


def test_default_policy_passes_construction_cleanly():
    policy = FeaturePolicy.default()
    assert policy.interaction_types == frozenset(KNOWN_INTERACTION_TYPES)
    assert policy.residue_mode == "unrestricted"
    assert policy.residues == frozenset()


def test_empty_interaction_types_rejected():
    with pytest.raises(FingerprintDatasetError, match="must not be empty"):
        FeaturePolicy(interaction_types=frozenset(), residue_mode="unrestricted", residues=frozenset())


def test_unknown_interaction_type_rejected():
    with pytest.raises(FingerprintDatasetError, match="unrecognized"):
        FeaturePolicy(
            interaction_types=frozenset({"not_a_real_type"}),
            residue_mode="unrestricted", residues=frozenset(),
        )


def test_unknown_residue_mode_rejected():
    with pytest.raises(FingerprintDatasetError, match="residue_mode must be one of"):
        FeaturePolicy(
            interaction_types=frozenset({"hydrogen_bond"}),
            residue_mode="bogus", residues=frozenset(),
        )


def test_unrestricted_with_nonempty_residues_rejected():
    residue = ResidueIdentity(chain="A", resname="PHE", resnum=295)
    with pytest.raises(FingerprintDatasetError, match="unrestricted"):
        FeaturePolicy(
            interaction_types=frozenset({"hydrogen_bond"}),
            residue_mode="unrestricted", residues=frozenset({residue}),
        )


def test_include_mode_with_empty_residues_rejected():
    with pytest.raises(FingerprintDatasetError, match="empty"):
        FeaturePolicy(
            interaction_types=frozenset({"hydrogen_bond"}),
            residue_mode="include", residues=frozenset(),
        )


def test_exclude_mode_with_empty_residues_rejected():
    with pytest.raises(FingerprintDatasetError, match="empty"):
        FeaturePolicy(
            interaction_types=frozenset({"hydrogen_bond"}),
            residue_mode="exclude", residues=frozenset(),
        )


def test_non_residue_identity_member_rejected():
    with pytest.raises(FingerprintDatasetError, match="ResidueIdentity"):
        FeaturePolicy(
            interaction_types=frozenset({"hydrogen_bond"}),
            residue_mode="include", residues=frozenset({"A:PHE295"}),
        )


# ==========================================================
# Canonical policy_string grammar
# ==========================================================


def test_default_policy_string_is_types_star_residues_star():
    assert FeaturePolicy.default().policy_string == "types=*;residues=*"


def test_restricted_types_serialize_sorted():
    policy = FeaturePolicy(
        interaction_types=frozenset({"pi_stacking", "hydrogen_bond"}),
        residue_mode="unrestricted", residues=frozenset(),
    )
    assert policy.policy_string == "types=hydrogen_bond,pi_stacking;residues=*"


def test_include_residues_serialize_sorted_no_bang():
    residues = frozenset({
        ResidueIdentity(chain="A", resname="TRP", resnum=286),
        ResidueIdentity(chain="A", resname="PHE", resnum=295),
    })
    policy = FeaturePolicy(
        interaction_types=frozenset(KNOWN_INTERACTION_TYPES),
        residue_mode="include", residues=residues,
    )
    assert policy.policy_string == "types=*;residues=A:PHE295,A:TRP286"


def test_exclude_residues_serialize_with_bang_prefix():
    residues = frozenset({ResidueIdentity(chain="A", resname="GLY", resnum=100)})
    policy = FeaturePolicy(
        interaction_types=frozenset(KNOWN_INTERACTION_TYPES),
        residue_mode="exclude", residues=residues,
    )
    assert policy.policy_string == "types=*;residues=!A:GLY100"


# ==========================================================
# feature_policy_id algorithm
# ==========================================================


def test_policy_id_is_sha256_derived_fp_prefixed_12_hex():
    policy = FeaturePolicy.default()
    expected = f"fp_{hashlib.sha256(policy.policy_string.encode('utf-8')).hexdigest()[:12]}"
    assert policy.policy_id == expected
    assert policy.policy_id.startswith("fp_")
    assert len(policy.policy_id) == len("fp_") + 12


def test_equivalent_include_exclude_interaction_types_produce_identical_policy():
    include_policy = FeaturePolicy(
        interaction_types=frozenset({"hydrogen_bond"}),
        residue_mode="unrestricted", residues=frozenset(),
    )
    exclude_policy = FeaturePolicy(
        interaction_types=frozenset(KNOWN_INTERACTION_TYPES) - {"hydrogen_bond"},
        residue_mode="unrestricted", residues=frozenset(),
    )
    # These two are NOT equivalent (include hydrogen_bond only vs
    # exclude hydrogen_bond, i.e. everything else) -- included here to
    # make the distinction explicit before the real equivalence check
    # below.
    assert include_policy.policy_string != exclude_policy.policy_string

    a = FeaturePolicy(
        interaction_types=frozenset(KNOWN_INTERACTION_TYPES) - {"hydrophobic"},
        residue_mode="unrestricted", residues=frozenset(),
    )
    b = FeaturePolicy(
        interaction_types=frozenset(KNOWN_INTERACTION_TYPES - {"hydrophobic"}),
        residue_mode="unrestricted", residues=frozenset(),
    )
    assert a.policy_string == b.policy_string
    assert a.policy_id == b.policy_id


def test_interaction_type_order_and_duplicates_canonicalize_identically():
    a = FeaturePolicy(
        interaction_types=frozenset(["hydrogen_bond", "pi_stacking"]),
        residue_mode="unrestricted", residues=frozenset(),
    )
    b = FeaturePolicy(
        interaction_types=frozenset(["pi_stacking", "hydrogen_bond", "hydrogen_bond"]),
        residue_mode="unrestricted", residues=frozenset(),
    )
    assert a.policy_string == b.policy_string
    assert a.policy_id == b.policy_id


# ==========================================================
# ResidueIdentity / parse_residue_key
# ==========================================================


def test_parse_residue_key_valid_uppercases_chain_and_resname():
    identity = parse_residue_key("a:phe295")
    assert identity == ResidueIdentity(chain="A", resname="PHE", resnum=295)
    assert str(identity) == "A:PHE295"


def test_parse_residue_key_blank_chain_placeholder():
    identity = parse_residue_key("_:PHE100")
    assert identity == ResidueIdentity(chain="_", resname="PHE", resnum=100)


def test_parse_residue_key_negative_resnum_accepted():
    identity = parse_residue_key("A:PHE-5")
    assert identity.resnum == -5


def test_parse_residue_key_missing_colon_rejected():
    with pytest.raises(FingerprintDatasetError, match="expected exactly one"):
        parse_residue_key("APHE295")


def test_parse_residue_key_numeric_only_residue_rejected():
    with pytest.raises(FingerprintDatasetError, match="no residue name"):
        parse_residue_key("A:295")


def test_parse_residue_key_empty_chain_rejected():
    with pytest.raises(FingerprintDatasetError, match="chain segment is empty"):
        parse_residue_key(":PHE295")


def test_parse_residue_key_internal_whitespace_rejected():
    with pytest.raises(FingerprintDatasetError, match="whitespace"):
        parse_residue_key("A : PHE295")


def test_parse_residue_key_matches_canonical_feature_key_residue_portion():
    #
    # A residue filter must agree with the residue portion of a real
    # canonical feature key -- this is the whole point of the filter.
    #
    feature = K("A", "PHE", 295, "hydrogen_bond")
    chain_residue_part = feature.split(":", 1)[0] + ":" + feature.split(":")[1]
    assert str(parse_residue_key("A:PHE295")) == chain_residue_part


# ==========================================================
# resolve_feature_policy (CLI-context factory)
# ==========================================================


def test_resolve_feature_policy_defaults_to_unrestricted():
    policy = resolve_feature_policy()
    assert policy.policy_string == "types=*;residues=*"


def test_resolve_feature_policy_include_and_exclude_types_mutually_exclusive():
    with pytest.raises(ValueError, match="mutually exclusive"):
        resolve_feature_policy(
            include_types=frozenset({"hydrogen_bond"}),
            exclude_types=frozenset({"hydrophobic"}),
        )


def test_resolve_feature_policy_include_and_exclude_residues_mutually_exclusive():
    with pytest.raises(ValueError, match="mutually exclusive"):
        resolve_feature_policy(
            include_residues=frozenset({"A:PHE295"}),
            exclude_residues=frozenset({"A:GLY100"}),
        )


def test_resolve_feature_policy_unknown_interaction_type_rejected():
    with pytest.raises(ValueError, match="unrecognized"):
        resolve_feature_policy(include_types=frozenset({"not_a_type"}))


def test_resolve_feature_policy_malformed_residue_rejected():
    with pytest.raises(ValueError, match="--residues"):
        resolve_feature_policy(include_residues=frozenset({"A:295"}))


def test_resolve_feature_policy_case_insensitive_interaction_types():
    policy = resolve_feature_policy(include_types=frozenset({"HYDROGEN_BOND"}))
    assert policy.interaction_types == frozenset({"hydrogen_bond"})


def test_resolve_feature_policy_exclude_resolves_to_effective_allow_set():
    policy = resolve_feature_policy(exclude_types=frozenset({"hydrophobic"}))
    assert policy.interaction_types == frozenset(KNOWN_INTERACTION_TYPES) - {"hydrophobic"}


def test_resolve_feature_policy_residue_include_mode():
    policy = resolve_feature_policy(include_residues=frozenset({"A:PHE295"}))
    assert policy.residue_mode == "include"
    assert policy.residues == frozenset({ResidueIdentity(chain="A", resname="PHE", resnum=295)})


def test_resolve_feature_policy_residue_exclude_mode():
    policy = resolve_feature_policy(exclude_residues=frozenset({"A:GLY100"}))
    assert policy.residue_mode == "exclude"


# ==========================================================
# InteractionFingerprint feature-policy provenance validation
# ==========================================================


def test_blank_feature_policy_id_rejected():
    with pytest.raises(FingerprintDatasetError, match="feature_policy_id must not be blank"):
        InteractionFingerprint(
            identifier="1", pose=1, score_value=None, features=frozenset(),
            chemistry_basis="reference_chemistry",
            feature_policy_id="", feature_policy=_DEFAULT.policy_string,
        )


def test_blank_feature_policy_string_rejected():
    with pytest.raises(FingerprintDatasetError, match="feature_policy must not be blank"):
        InteractionFingerprint(
            identifier="1", pose=1, score_value=None, features=frozenset(),
            chemistry_basis="reference_chemistry",
            feature_policy_id=_DEFAULT.policy_id, feature_policy="",
        )


def test_feature_policy_id_string_mismatch_rejected():
    with pytest.raises(FingerprintDatasetError, match="mismatch"):
        InteractionFingerprint(
            identifier="1", pose=1, score_value=None, features=frozenset(),
            chemistry_basis="reference_chemistry",
            feature_policy_id="fp_deadbeefdead", feature_policy=_DEFAULT.policy_string,
        )


# ==========================================================
# require_matching_feature_policy
# ==========================================================


def test_matching_feature_policy_comparison_allowed():
    query = _fp(identifier="q")
    reference = _fp(identifier="r")
    require_matching_feature_policy(query, reference)  # must not raise


def test_mismatched_feature_policy_comparison_rejected():
    restricted = FeaturePolicy(
        interaction_types=frozenset({"hydrogen_bond"}),
        residue_mode="unrestricted", residues=frozenset(),
    )
    query = _fp(identifier="q", policy=restricted)
    reference = _fp(identifier="r", policy=_DEFAULT)

    with pytest.raises(FingerprintDatasetError, match="different feature policies"):
        require_matching_feature_policy(query, reference)


# ==========================================================
# build_fingerprints() interaction-type/residue filtering
# ==========================================================


def test_build_fingerprints_default_policy_keeps_everything():
    rows = [
        _interaction_row(interaction_type="hydrogen_bond"),
        _interaction_row(protein_resnum="286", interaction_type="pi_stacking"),
    ]
    fingerprints, failed = build_fingerprints(rows, [_summary_row(interaction_count="2")])
    assert not failed
    assert fingerprints[0].features == frozenset({
        K("A", "PHE", 295, "hydrogen_bond"), K("A", "PHE", 286, "pi_stacking"),
    })


def test_build_fingerprints_interaction_type_include_filters():
    rows = [
        _interaction_row(interaction_type="hydrogen_bond"),
        _interaction_row(protein_resnum="286", interaction_type="pi_stacking"),
    ]
    policy = resolve_feature_policy(include_types=frozenset({"hydrogen_bond"}))
    fingerprints, _ = build_fingerprints(rows, [_summary_row(interaction_count="2")], feature_policy=policy)
    assert fingerprints[0].features == frozenset({K("A", "PHE", 295, "hydrogen_bond")})
    assert fingerprints[0].feature_policy_id == policy.policy_id


def test_build_fingerprints_interaction_type_exclude_filters():
    rows = [
        _interaction_row(interaction_type="hydrogen_bond"),
        _interaction_row(protein_resnum="286", interaction_type="pi_stacking"),
    ]
    policy = resolve_feature_policy(exclude_types=frozenset({"pi_stacking"}))
    fingerprints, _ = build_fingerprints(rows, [_summary_row(interaction_count="2")], feature_policy=policy)
    assert fingerprints[0].features == frozenset({K("A", "PHE", 295, "hydrogen_bond")})


def test_build_fingerprints_residue_include_filters():
    rows = [
        _interaction_row(protein_resnum="295", interaction_type="hydrogen_bond"),
        _interaction_row(protein_resnum="286", interaction_type="pi_stacking"),
    ]
    policy = resolve_feature_policy(include_residues=frozenset({"A:PHE295"}))
    fingerprints, _ = build_fingerprints(rows, [_summary_row(interaction_count="2")], feature_policy=policy)
    assert fingerprints[0].features == frozenset({K("A", "PHE", 295, "hydrogen_bond")})


def test_build_fingerprints_residue_exclude_filters():
    rows = [
        _interaction_row(protein_resnum="295", interaction_type="hydrogen_bond"),
        _interaction_row(protein_resnum="286", interaction_type="pi_stacking"),
    ]
    policy = resolve_feature_policy(exclude_residues=frozenset({"A:PHE295"}))
    fingerprints, _ = build_fingerprints(rows, [_summary_row(interaction_count="2")], feature_policy=policy)
    assert fingerprints[0].features == frozenset({K("A", "PHE", 286, "pi_stacking")})


def test_build_fingerprints_combined_type_and_residue_filter():
    rows = [
        _interaction_row(protein_resnum="295", interaction_type="hydrogen_bond"),
        _interaction_row(protein_resnum="295", interaction_type="hydrophobic"),
        _interaction_row(protein_resnum="286", interaction_type="hydrogen_bond"),
    ]
    policy = resolve_feature_policy(
        include_types=frozenset({"hydrogen_bond"}),
        include_residues=frozenset({"A:PHE295"}),
    )
    fingerprints, _ = build_fingerprints(rows, [_summary_row(interaction_count="3")], feature_policy=policy)
    assert fingerprints[0].features == frozenset({K("A", "PHE", 295, "hydrogen_bond")})


def test_build_fingerprints_filtered_to_empty_is_a_valid_fingerprint():
    rows = [_interaction_row(interaction_type="hydrophobic")]
    policy = resolve_feature_policy(include_types=frozenset({"hydrogen_bond"}))
    fingerprints, failed = build_fingerprints(rows, [_summary_row(interaction_count="1")], feature_policy=policy)
    assert not failed
    assert fingerprints[0].features == frozenset()


def test_build_fingerprints_unrecognized_interaction_type_still_rejected_under_any_policy():
    #
    # A malformed interaction_type must remain a hard dataset-integrity
    # error even under a policy that would have excluded that type
    # anyway -- filtering must never mask an upstream data problem.
    #
    rows = [_interaction_row(interaction_type="not_a_real_type")]
    policy = resolve_feature_policy(include_types=frozenset({"hydrogen_bond"}))
    with pytest.raises(FingerprintDatasetError, match="Unrecognized interaction_type"):
        build_fingerprints(rows, [_summary_row(interaction_count="1")], feature_policy=policy)


def test_build_fingerprints_interaction_count_check_uses_unfiltered_row_count():
    #
    # The existing summary-vs-row-count integrity check must not be
    # affected by filtering -- it compares against the RAW row count,
    # not however many rows survive the active policy.
    #
    rows = [
        _interaction_row(interaction_type="hydrogen_bond"),
        _interaction_row(protein_resnum="286", interaction_type="hydrophobic"),
    ]
    policy = resolve_feature_policy(include_types=frozenset({"hydrogen_bond"}))
    fingerprints, failed = build_fingerprints(
        rows, [_summary_row(interaction_count="2")], feature_policy=policy,
    )
    assert not failed
    assert fingerprints[0].features == frozenset({K("A", "PHE", 295, "hydrogen_bond")})


# ==========================================================
# validate_reference_not_policy_emptied
# ==========================================================


def test_reference_with_features_always_allowed():
    reference = _fp(features=frozenset({K("A", "PHE", 295, "hydrogen_bond")}))
    validate_reference_not_policy_emptied(reference, "ok")  # must not raise
    validate_reference_not_policy_emptied(reference, "zero_interactions")  # must not raise


def test_genuine_zero_interactions_reference_allowed_when_empty():
    reference = _fp(features=frozenset())
    validate_reference_not_policy_emptied(reference, "zero_interactions")  # must not raise


def test_ok_status_reference_filtered_to_empty_rejected():
    restricted = FeaturePolicy(
        interaction_types=frozenset({"hydrogen_bond"}),
        residue_mode="unrestricted", residues=frozenset(),
    )
    reference = _fp(features=frozenset(), policy=restricted)
    with pytest.raises(FingerprintDatasetError, match="EMPTY fingerprint"):
        validate_reference_not_policy_emptied(reference, "ok")


# ==========================================================
# write_pairwise_csv homogeneity gate
# ==========================================================


def test_pairwise_rejects_mixed_chemistry_basis(tmp_path):
    a = _fp(identifier="a", chemistry_basis="reference_chemistry")
    b = _fp(identifier="b", chemistry_basis="heavy_atom")
    with pytest.raises(FingerprintDatasetError, match="different chemistry bases"):
        write_pairwise_csv([a, b], tmp_path / "pairwise.csv")
    assert not (tmp_path / "pairwise.csv").exists()


def test_pairwise_rejects_mixed_feature_policy(tmp_path):
    restricted = FeaturePolicy(
        interaction_types=frozenset({"hydrogen_bond"}),
        residue_mode="unrestricted", residues=frozenset(),
    )
    a = _fp(identifier="a", policy=_DEFAULT)
    b = _fp(identifier="b", policy=restricted)
    with pytest.raises(FingerprintDatasetError, match="different feature policies"):
        write_pairwise_csv([a, b], tmp_path / "pairwise.csv")
    assert not (tmp_path / "pairwise.csv").exists()


def test_pairwise_accepts_homogeneous_fingerprints(tmp_path):
    a = _fp(identifier="a", features=frozenset({K("A", "PHE", 295, "hydrogen_bond")}))
    b = _fp(identifier="b", features=frozenset({K("A", "PHE", 295, "hydrogen_bond")}))
    path = tmp_path / "pairwise.csv"
    write_pairwise_csv([a, b], path)

    with path.open(newline="", encoding="utf-8") as handle:
        rows = list(csv.reader(handle))
    assert rows[0] == ["identifier", "a_pose1", "b_pose1"]
