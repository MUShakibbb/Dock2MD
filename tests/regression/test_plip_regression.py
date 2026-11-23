"""
PLIP regression test for the established CID 3152 fixture. Real PLIP
throughout -- never mocked. Verifies the exact normalized interaction
row count/breakdown and the exact canonical fingerprint.
"""

from __future__ import annotations

import csv

from dock2md.fingerprint import FeaturePolicy
from dock2md.fingerprint_dataset import (
    build_fingerprints,
    read_interaction_rows,
    read_summary_rows,
)
from dock2md.interactions_engine import InteractionsEngine
from dock2md.retention import FeatureRequirement, evaluate_requirement
from dock2md.utils import InteractionsConfig, resolve_feature_policy

EXPECTED_TOTAL_ROWS = 12
EXPECTED_TYPE_COUNTS = {
    "hydrogen_bond": 1,
    "hydrophobic": 9,
    "pi_stacking": 2,
}
EXPECTED_FINGERPRINT_FEATURES = frozenset({
    "A:PHE295:hydrogen_bond",
    "A:PHE338:hydrophobic",
    "A:TRP286:hydrophobic",
    "A:TRP286:pi_stacking",
    "A:TRP86:hydrophobic",
    "A:TRP86:pi_stacking",
    "A:TYR337:hydrophobic",
    "A:TYR341:hydrophobic",
})


def _run_interactions(cid3152_receptor, cid3152_docking, cid3152_ligand, tmp_path):
    csv_output = tmp_path / "interactions.csv"
    config = InteractionsConfig(
        receptor=cid3152_receptor,
        docking=cid3152_docking,
        csv_output=csv_output,
        ligand=cid3152_ligand,
        poses="1",
    )
    InteractionsEngine(config).run()
    return csv_output


def test_cid3152_normalized_interaction_rows_exact_breakdown(
    cid3152_receptor, cid3152_docking, cid3152_ligand, tmp_path,
):
    csv_output = _run_interactions(cid3152_receptor, cid3152_docking, cid3152_ligand, tmp_path)

    with csv_output.open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))

    assert len(rows) == EXPECTED_TOTAL_ROWS, (
        f"Established Dock2MD/PLIP baseline is {EXPECTED_TOTAL_ROWS} normalized "
        "PLIP rows for CID 3152 -- investigate as a regression, do not substitute "
        "a different count."
    )

    type_counts: dict[str, int] = {}
    for row in rows:
        type_counts[row["interaction_type"]] = type_counts.get(row["interaction_type"], 0) + 1

    assert type_counts == EXPECTED_TYPE_COUNTS


def test_cid3152_canonical_fingerprint_exact_eight_features(
    cid3152_receptor, cid3152_docking, cid3152_ligand, tmp_path,
):
    csv_output = _run_interactions(cid3152_receptor, cid3152_docking, cid3152_ligand, tmp_path)
    summary_csv = tmp_path / "interactions.summary.csv"

    interaction_rows = read_interaction_rows(csv_output)
    summary_rows = read_summary_rows(summary_csv)

    fingerprints, failed = build_fingerprints(interaction_rows, summary_rows)

    assert not failed
    assert len(fingerprints) == 1
    assert fingerprints[0].feature_count == 8
    assert fingerprints[0].features == EXPECTED_FINGERPRINT_FEATURES


def test_cid3152_newly_generated_csvs_have_explicit_chemistry_basis(
    cid3152_receptor, cid3152_docking, cid3152_ligand, tmp_path,
):
    #
    # `interactions`/`screen` are reference-chemistry-only today (see
    # the MD-only policy checkpoint) -- every row of a freshly
    # generated dataset must say so explicitly, never left blank.
    #
    csv_output = _run_interactions(cid3152_receptor, cid3152_docking, cid3152_ligand, tmp_path)
    summary_csv = tmp_path / "interactions.summary.csv"

    interaction_rows = read_interaction_rows(csv_output)
    summary_rows = read_summary_rows(summary_csv)

    assert interaction_rows
    for row in interaction_rows:
        assert row["chemistry_basis"] == "reference_chemistry"

    assert summary_rows
    for row in summary_rows:
        assert row["chemistry_basis"] == "reference_chemistry"


# ==========================================================
# Feature-policy filtering: CID 3152 regression baselines
# ==========================================================


def test_cid3152_default_policy_matches_established_eight_features_and_default_policy_id(
    cid3152_receptor, cid3152_docking, cid3152_ligand, tmp_path,
):
    csv_output = _run_interactions(cid3152_receptor, cid3152_docking, cid3152_ligand, tmp_path)
    summary_csv = tmp_path / "interactions.summary.csv"

    interaction_rows = read_interaction_rows(csv_output)
    summary_rows = read_summary_rows(summary_csv)

    fingerprints, failed = build_fingerprints(interaction_rows, summary_rows)

    assert not failed
    assert fingerprints[0].features == EXPECTED_FINGERPRINT_FEATURES
    assert fingerprints[0].feature_policy_id == FeaturePolicy.default().policy_id
    assert fingerprints[0].feature_policy == "types=*;residues=*"


def test_cid3152_hydrogen_bond_only_policy_exact_feature_set(
    cid3152_receptor, cid3152_docking, cid3152_ligand, tmp_path,
):
    csv_output = _run_interactions(cid3152_receptor, cid3152_docking, cid3152_ligand, tmp_path)
    summary_csv = tmp_path / "interactions.summary.csv"

    interaction_rows = read_interaction_rows(csv_output)
    summary_rows = read_summary_rows(summary_csv)

    policy = resolve_feature_policy(include_types=frozenset({"hydrogen_bond"}))
    fingerprints, failed = build_fingerprints(interaction_rows, summary_rows, feature_policy=policy)

    assert not failed
    assert fingerprints[0].features == frozenset({"A:PHE295:hydrogen_bond"})
    assert fingerprints[0].feature_policy_id == policy.policy_id


def test_cid3152_pi_stacking_only_policy_exact_feature_set(
    cid3152_receptor, cid3152_docking, cid3152_ligand, tmp_path,
):
    csv_output = _run_interactions(cid3152_receptor, cid3152_docking, cid3152_ligand, tmp_path)
    summary_csv = tmp_path / "interactions.summary.csv"

    interaction_rows = read_interaction_rows(csv_output)
    summary_rows = read_summary_rows(summary_csv)

    policy = resolve_feature_policy(include_types=frozenset({"pi_stacking"}))
    fingerprints, failed = build_fingerprints(interaction_rows, summary_rows, feature_policy=policy)

    assert not failed
    assert fingerprints[0].features == frozenset({
        "A:TRP286:pi_stacking", "A:TRP86:pi_stacking",
    })


def test_cid3152_interactions_csv_byte_identical_across_default_and_filtered_fingerprint_runs(
    cid3152_receptor, cid3152_docking, cid3152_ligand, tmp_path,
):
    #
    # Filtering happens only inside build_fingerprints() -- running
    # `interactions` once and then deriving two different fingerprint
    # views from the SAME interactions.csv must never touch that file.
    #
    csv_output = _run_interactions(cid3152_receptor, cid3152_docking, cid3152_ligand, tmp_path)
    before = csv_output.read_bytes()

    summary_csv = tmp_path / "interactions.summary.csv"
    interaction_rows = read_interaction_rows(csv_output)
    summary_rows = read_summary_rows(summary_csv)

    build_fingerprints(interaction_rows, summary_rows)  # default policy
    build_fingerprints(
        interaction_rows, summary_rows,
        feature_policy=resolve_feature_policy(include_types=frozenset({"hydrogen_bond"})),
    )

    after = csv_output.read_bytes()
    assert before == after


# ==========================================================
# Required-feature screening: CID 3152 real-PLIP baselines
#
# NOTE: the CID 3152 fixture is a single real compound/pose. These
# tests confirm the requirement-evaluation MECHANISM computes the
# expected ALL/ANY result correctly against one real, established
# fingerprint -- they cannot and do not demonstrate pass/fail
# DIFFERENTIATION across different real compounds (see
# EVIDENCE_LEDGER.md for this limitation stated explicitly).
# ==========================================================


def _cid3152_fingerprint(cid3152_receptor, cid3152_docking, cid3152_ligand, tmp_path):
    csv_output = _run_interactions(cid3152_receptor, cid3152_docking, cid3152_ligand, tmp_path)
    summary_csv = tmp_path / "interactions.summary.csv"
    interaction_rows = read_interaction_rows(csv_output)
    summary_rows = read_summary_rows(summary_csv)
    fingerprints, failed = build_fingerprints(interaction_rows, summary_rows)
    assert not failed
    return fingerprints[0]


def test_cid3152_requirement_all_mode_established_features_passes(
    cid3152_receptor, cid3152_docking, cid3152_ligand, tmp_path,
):
    fp = _cid3152_fingerprint(cid3152_receptor, cid3152_docking, cid3152_ligand, tmp_path)
    requirement = FeatureRequirement(
        features=frozenset({"A:PHE295:hydrogen_bond", "A:TRP286:pi_stacking", "A:TRP86:pi_stacking"}),
        mode="all",
    )
    result = evaluate_requirement(fp, requirement)
    assert result.required_feature_pass is True
    assert result.missing_required_feature_count == 0


def test_cid3152_requirement_all_mode_absent_feature_fails(
    cid3152_receptor, cid3152_docking, cid3152_ligand, tmp_path,
):
    fp = _cid3152_fingerprint(cid3152_receptor, cid3152_docking, cid3152_ligand, tmp_path)
    #
    # CID 3152's established breakdown is 1 hydrogen_bond / 9
    # hydrophobic / 2 pi_stacking -- zero salt_bridge interactions.
    #
    requirement = FeatureRequirement(features=frozenset({"A:PHE100:salt_bridge"}), mode="all")
    result = evaluate_requirement(fp, requirement)
    assert result.required_feature_pass is False
    assert result.missing_required_feature_count == 1


def test_cid3152_requirement_any_mode_mixed_present_absent_passes(
    cid3152_receptor, cid3152_docking, cid3152_ligand, tmp_path,
):
    fp = _cid3152_fingerprint(cid3152_receptor, cid3152_docking, cid3152_ligand, tmp_path)
    requirement = FeatureRequirement(
        features=frozenset({"A:PHE295:hydrogen_bond", "A:PHE100:salt_bridge"}), mode="any",
    )
    result = evaluate_requirement(fp, requirement)
    assert result.required_feature_pass is True
    assert result.matched_required_feature_count == 1
