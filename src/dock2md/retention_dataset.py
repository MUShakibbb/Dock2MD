"""
retention_dataset.py

CSV export for Dock2MD's reference-interaction-retention analysis:
a compact screening CSV (scalar counts/fractions only, meant to be
sorted/filtered across a large library) and a detailed retention CSV
(the same row identity plus the feature/residue lists explaining each
comparison).

Both take the same `list[InteractionFingerprint]` + one reference
`InteractionFingerprint` that `fingerprint_dataset.py`'s existing
`write_comparison_csv` already takes -- this module adds two more
export forms over the same, unmodified fingerprint-building path, it
does not replace or duplicate it.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import csv
from pathlib import Path
from typing import Optional

from .fingerprint import InteractionFingerprint
from .fingerprint_dataset import FEATURE_DELIMITER
from .retention import (
    INTERACTION_TYPE_ORDER,
    FeatureRequirement,
    compute_retention,
    evaluate_requirement,
)

# ==========================================================
# Compact Screening CSV
# ==========================================================


def _screening_fieldnames() -> list[str]:
    fieldnames = [
        "identifier", "pose",
        "docking_engine", "score_name", "score_value", "score_direction", "score_units",
        "reference_identifier", "reference_pose",
        "query_feature_count", "reference_feature_count",
        "shared_feature_count", "lost_reference_count", "gained_query_count",
        "jaccard_similarity", "reference_retention_fraction",
        "query_residue_count", "reference_residue_count",
        "shared_residue_count", "residue_retention_fraction",
    ]

    for interaction_type in INTERACTION_TYPE_ORDER:
        fieldnames.append(f"reference_{interaction_type}_count")
        fieldnames.append(f"shared_{interaction_type}_count")
        fieldnames.append(f"{interaction_type}_retention")

    fieldnames.extend([
        "chemistry_basis", "ligand_source",
        "reference_chemistry_basis", "reference_ligand_source",
        "feature_policy_id", "feature_policy",
        "reference_feature_policy_id", "reference_feature_policy",
        "requirement_policy_id", "requirement_policy",
        "required_feature_count", "matched_required_feature_count",
        "missing_required_feature_count", "required_feature_fraction",
        "required_feature_pass",
    ])

    return fieldnames


SCREENING_FIELDNAMES = tuple(_screening_fieldnames())


def write_screening_csv(
    fingerprints: list[InteractionFingerprint],
    reference: InteractionFingerprint,
    path: Path,
    requirement: Optional[FeatureRequirement] = None,
) -> None:
    """
    One row per (identifier, pose) -- every valid fingerprint,
    including the reference itself, compared against the one selected
    reference. Scalar/count/fraction columns only: no feature or
    residue text lists here (see `write_retention_detail_csv` for
    those) -- this is the file meant to be sorted/filtered directly
    across a large library.

    Not-applicable retention fractions (reference category count == 0,
    or an empty overall reference) are written as blank cells, not
    0.0: `csv.DictWriter` renders a `None` field value as an empty
    string, which is exactly the "not applicable" signal downstream
    tools (pandas, Excel, R) read as null/NaN.

    `requirement` (default `None` -- no requirement configured) is
    evaluated independently per row via `evaluate_requirement`, never
    folded into `compute_retention`/`RetentionComparison` -- it is a
    pure, additive judgment over each row's already-computed
    `.features`, not a change to any existing retention/Jaccard math.
    All seven requirement-derived columns are written blank when no
    requirement is configured, exactly the same not-applicable
    convention as the retention-fraction columns above.
    """

    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)

    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=SCREENING_FIELDNAMES)
        writer.writeheader()

        for fp in sorted(fingerprints, key=lambda f: f.key):
            comparison = compute_retention(fp, reference)
            requirement_result = evaluate_requirement(fp, requirement)

            row = {
                "identifier": comparison.query_identifier,
                "pose": comparison.query_pose,
                "docking_engine": comparison.query_docking_engine,
                "score_name": comparison.query_score_name,
                "score_value": comparison.query_score_value,
                "score_direction": comparison.query_score_direction,
                "score_units": comparison.query_score_units,
                "reference_identifier": comparison.reference_identifier,
                "reference_pose": comparison.reference_pose,
                "query_feature_count": comparison.query_feature_count,
                "reference_feature_count": comparison.reference_feature_count,
                "shared_feature_count": len(comparison.shared_features),
                "lost_reference_count": len(comparison.lost_reference_features),
                "gained_query_count": len(comparison.gained_query_features),
                "jaccard_similarity": comparison.jaccard_similarity,
                "reference_retention_fraction": comparison.reference_retention_fraction,
                "query_residue_count": comparison.query_residue_count,
                "reference_residue_count": comparison.reference_residue_count,
                "shared_residue_count": len(comparison.shared_residues),
                "residue_retention_fraction": comparison.residue_retention_fraction,
            }

            for interaction_type in INTERACTION_TYPE_ORDER:
                category = comparison.category_retention[interaction_type]
                row[f"reference_{interaction_type}_count"] = category.reference_count
                row[f"shared_{interaction_type}_count"] = category.shared_count
                row[f"{interaction_type}_retention"] = category.retention

            row["chemistry_basis"] = fp.chemistry_basis
            row["ligand_source"] = fp.ligand_source
            row["reference_chemistry_basis"] = reference.chemistry_basis
            row["reference_ligand_source"] = reference.ligand_source
            row["feature_policy_id"] = fp.feature_policy_id
            row["feature_policy"] = fp.feature_policy
            row["reference_feature_policy_id"] = reference.feature_policy_id
            row["reference_feature_policy"] = reference.feature_policy

            if requirement is None:
                row["requirement_policy_id"] = None
                row["requirement_policy"] = None
                row["required_feature_count"] = None
                row["matched_required_feature_count"] = None
                row["missing_required_feature_count"] = None
                row["required_feature_fraction"] = None
                row["required_feature_pass"] = None
            else:
                row["requirement_policy_id"] = requirement.requirement_policy_id
                row["requirement_policy"] = requirement.requirement_policy_string
                row["required_feature_count"] = requirement_result.required_feature_count
                row["matched_required_feature_count"] = requirement_result.matched_required_feature_count
                row["missing_required_feature_count"] = requirement_result.missing_required_feature_count
                row["required_feature_fraction"] = requirement_result.required_feature_fraction
                row["required_feature_pass"] = requirement_result.required_feature_pass

            writer.writerow(row)


# ==========================================================
# Detailed Retention CSV
# ==========================================================


DETAIL_FIELDNAMES = (
    "identifier", "pose",
    "docking_engine", "score_name", "score_value", "score_direction", "score_units",
    "reference_identifier", "reference_pose",
    "shared_features", "lost_reference_features", "gained_query_features",
    "shared_residues", "lost_reference_residues", "gained_query_residues",
    "chemistry_basis", "ligand_source",
    "reference_chemistry_basis", "reference_ligand_source",
    "feature_policy_id", "feature_policy",
    "reference_feature_policy_id", "reference_feature_policy",
    "requirement_policy_id", "requirement_policy",
    "matched_required_features", "missing_required_features",
)


def write_retention_detail_csv(
    fingerprints: list[InteractionFingerprint],
    reference: InteractionFingerprint,
    path: Path,
    requirement: Optional[FeatureRequirement] = None,
) -> None:
    """
    Same row identity as `write_screening_csv` (joinable on
    identifier/pose/reference_identifier/reference_pose), but with the
    feature- and residue-list columns that explain *why* each
    comparison scored the way it did -- not meant to be sorted/
    filtered directly across a large library, hence kept as a separate
    file rather than bloating the compact screening CSV with
    unbounded-length text columns.

    `matched_required_features`/`missing_required_features` (semicolon-
    delimited, sorted, same convention as `shared_features` etc.) are
    the requirement-specific counterpart -- blank when no requirement
    is configured. No separate requirement-detail CSV is introduced:
    this fits the existing "same rows as screening.csv, plus the lists
    explaining why" charter directly.
    """

    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)

    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=DETAIL_FIELDNAMES)
        writer.writeheader()

        for fp in sorted(fingerprints, key=lambda f: f.key):
            comparison = compute_retention(fp, reference)
            requirement_result = evaluate_requirement(fp, requirement)

            row = {
                "identifier": comparison.query_identifier,
                "pose": comparison.query_pose,
                "docking_engine": comparison.query_docking_engine,
                "score_name": comparison.query_score_name,
                "score_value": comparison.query_score_value,
                "score_direction": comparison.query_score_direction,
                "score_units": comparison.query_score_units,
                "reference_identifier": comparison.reference_identifier,
                "reference_pose": comparison.reference_pose,
                "shared_features": FEATURE_DELIMITER.join(sorted(comparison.shared_features)),
                "lost_reference_features": FEATURE_DELIMITER.join(sorted(comparison.lost_reference_features)),
                "gained_query_features": FEATURE_DELIMITER.join(sorted(comparison.gained_query_features)),
                "shared_residues": FEATURE_DELIMITER.join(sorted(comparison.shared_residues)),
                "lost_reference_residues": FEATURE_DELIMITER.join(sorted(comparison.lost_reference_residues)),
                "gained_query_residues": FEATURE_DELIMITER.join(sorted(comparison.gained_query_residues)),
                "chemistry_basis": fp.chemistry_basis,
                "ligand_source": fp.ligand_source,
                "reference_chemistry_basis": reference.chemistry_basis,
                "reference_ligand_source": reference.ligand_source,
                "feature_policy_id": fp.feature_policy_id,
                "feature_policy": fp.feature_policy,
                "reference_feature_policy_id": reference.feature_policy_id,
                "reference_feature_policy": reference.feature_policy,
            }

            if requirement is None:
                row["requirement_policy_id"] = None
                row["requirement_policy"] = None
                row["matched_required_features"] = None
                row["missing_required_features"] = None
            else:
                row["requirement_policy_id"] = requirement.requirement_policy_id
                row["requirement_policy"] = requirement.requirement_policy_string
                row["matched_required_features"] = FEATURE_DELIMITER.join(
                    sorted(requirement_result.matched_required_features)
                )
                row["missing_required_features"] = FEATURE_DELIMITER.join(
                    sorted(requirement_result.missing_required_features)
                )

            writer.writerow(row)
