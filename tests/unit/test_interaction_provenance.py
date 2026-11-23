"""
Unit tests for chemistry-provenance handling: the legacy-CSV migration
default, conflicting-provenance rejection within one fingerprint
identity, chemistry-basis comparison compatibility, and provenance
survival through every fingerprint-derived export.

Pure in-memory rows/fingerprints -- no files, no RDKit, no PLIP,
except where a real CSV round-trip is the thing actually being tested.
"""

from __future__ import annotations

import csv

import pytest

from dock2md.exceptions import FingerprintDatasetError
from dock2md.fingerprint import (
    FeaturePolicy,
    InteractionFingerprint,
    canonical_feature_key as K,
    require_matching_chemistry_basis,
)
from dock2md.fingerprint_dataset import (
    build_fingerprints,
    write_comparison_csv,
    write_sparse_csv,
)
from dock2md.retention_dataset import write_retention_detail_csv, write_screening_csv


def _interaction_row(**overrides) -> dict:
    row = {
        "identifier": "1", "pose": "1", "score_value": "-10.0",
        "protein_chain": "A", "protein_resname": "PHE", "protein_resnum": "295",
        "ligand_chain": "L", "ligand_resname": "LIG", "ligand_resnum": "1",
        "interaction_type": "hydrogen_bond",
        "protein_atom_ids": "1", "ligand_atom_ids": "2",
        "distance": "2.0", "angle": "150.0",
        "source": "PLIP", "ligand_source": "explicit_ligand",
        "details": "", "chemistry_basis": "reference_chemistry",
    }
    row.update(overrides)
    return row


def _summary_row(**overrides) -> dict:
    row = {
        "identifier": "1", "pose": "1", "cid": "", "ligand_source": "explicit_ligand",
        "status": "ok", "interaction_count": "1",
        "failure_stage": "", "exception_type": "", "message": "",
        "chemistry_basis": "reference_chemistry",
    }
    row.update(overrides)
    return row


_DEFAULT_POLICY = FeaturePolicy.default()


def _fp(identifier="1", chemistry_basis="reference_chemistry", ligand_source="explicit_ligand", **kw):
    defaults = dict(
        identifier=identifier, pose=1, score_value=-10.0,
        features=frozenset({K("A", "PHE", 295, "hydrogen_bond")}),
        chemistry_basis=chemistry_basis, ligand_source=ligand_source,
        feature_policy_id=_DEFAULT_POLICY.policy_id,
        feature_policy=_DEFAULT_POLICY.policy_string,
    )
    defaults.update(kw)
    return InteractionFingerprint(**defaults)


# ==========================================================
# A. Legacy CSV without chemistry_basis
# ==========================================================


def test_legacy_row_without_chemistry_basis_interpreted_as_reference_chemistry():
    row = _interaction_row()
    del row["chemistry_basis"]  # simulates a pre-migration interactions.csv row

    fingerprints, failed = build_fingerprints(
        [row], [_summary_row(interaction_count="1")],
    )

    assert len(fingerprints) == 1
    assert fingerprints[0].chemistry_basis == "reference_chemistry"


def test_legacy_zero_interaction_summary_without_chemistry_basis():
    summary = _summary_row(status="zero_interactions", interaction_count="0")
    del summary["chemistry_basis"]

    fingerprints, failed = build_fingerprints([], [summary])

    assert len(fingerprints) == 1
    assert fingerprints[0].chemistry_basis == "reference_chemistry"
    assert fingerprints[0].features == frozenset()


# ==========================================================
# B (newly generated CSVs) is covered in
# tests/regression/test_plip_regression.py and
# tests/integration/test_cli_contract.py via real CLI/engine runs.
# ==========================================================


# ==========================================================
# C. Conflicting chemistry_basis rows for one identifier/pose
# ==========================================================


def test_conflicting_chemistry_basis_within_one_fingerprint_identity_rejected():
    rows = [
        _interaction_row(chemistry_basis="reference_chemistry"),
        _interaction_row(protein_resnum="286", chemistry_basis="heavy_atom"),
    ]
    summary = _summary_row(interaction_count="2")

    with pytest.raises(FingerprintDatasetError, match="Conflicting chemistry_basis"):
        build_fingerprints(rows, [summary])


# ==========================================================
# D. Conflicting ligand_source rows for one identifier/pose
# ==========================================================


def test_conflicting_ligand_source_within_one_fingerprint_identity_rejected():
    rows = [
        _interaction_row(ligand_source="explicit_ligand"),
        _interaction_row(protein_resnum="286", ligand_source="pubchem"),
    ]
    summary = _summary_row(interaction_count="2")

    with pytest.raises(FingerprintDatasetError, match="Conflicting ligand_source"):
        build_fingerprints(rows, [summary])


# ==========================================================
# E. reference_chemistry vs heavy_atom fingerprint comparison rejected
# ==========================================================


def test_mixed_chemistry_basis_comparison_rejected():
    query = _fp(identifier="query", chemistry_basis="heavy_atom")
    reference = _fp(identifier="ref", chemistry_basis="reference_chemistry")

    with pytest.raises(FingerprintDatasetError) as exc_info:
        require_matching_chemistry_basis(query, reference)

    message = str(exc_info.value)
    assert "query" in message and "ref" in message
    assert "heavy_atom" in message and "reference_chemistry" in message


def test_matching_heavy_atom_comparison_allowed_internally():
    #
    # Not exposed by any public command yet, but the lower-level
    # comparison machinery must not reject two heavy_atom fingerprints
    # compared against each other.
    #
    query = _fp(identifier="query", chemistry_basis="heavy_atom")
    reference = _fp(identifier="ref", chemistry_basis="heavy_atom")
    require_matching_chemistry_basis(query, reference)  # must not raise


# ==========================================================
# F. Different ligand_source, same chemistry_basis -- comparison allowed
# ==========================================================


def test_different_ligand_source_same_chemistry_basis_comparison_allowed(tmp_path):
    query = _fp(identifier="query", ligand_source="pubchem")
    reference = _fp(identifier="ref", ligand_source="explicit_ligand")

    require_matching_chemistry_basis(query, reference)  # must not raise

    path = tmp_path / "comparison.csv"
    write_comparison_csv([query, reference], reference, path)

    with path.open() as handle:
        rows = list(csv.DictReader(handle))

    query_row = next(r for r in rows if r["identifier"] == "query")
    assert query_row["ligand_source"] == "pubchem"
    assert query_row["reference_ligand_source"] == "explicit_ligand"
    assert query_row["chemistry_basis"] == "reference_chemistry"
    assert query_row["reference_chemistry_basis"] == "reference_chemistry"


# ==========================================================
# G/H/I/J. Provenance survives every fingerprint-derived export
# ==========================================================


def test_provenance_survives_sparse_export(tmp_path):
    fp = _fp(ligand_source="pubchem")
    path = tmp_path / "fingerprints.csv"
    write_sparse_csv([fp], path)

    with path.open() as handle:
        row = next(csv.DictReader(handle))

    assert row["chemistry_basis"] == "reference_chemistry"
    assert row["ligand_source"] == "pubchem"


def test_provenance_survives_comparison_export(tmp_path):
    fp = _fp(identifier="query", ligand_source="ligand_directory")
    reference = _fp(identifier="ref", ligand_source="pubchem")
    path = tmp_path / "comparison.csv"
    write_comparison_csv([fp], reference, path)

    with path.open() as handle:
        row = next(csv.DictReader(handle))

    assert row["chemistry_basis"] == "reference_chemistry"
    assert row["ligand_source"] == "ligand_directory"
    assert row["reference_chemistry_basis"] == "reference_chemistry"
    assert row["reference_ligand_source"] == "pubchem"


def test_provenance_survives_screening_export(tmp_path):
    fp = _fp(identifier="query", ligand_source="ligand_directory")
    reference = _fp(identifier="ref", ligand_source="pubchem")
    path = tmp_path / "screening.csv"
    write_screening_csv([fp], reference, path)

    with path.open() as handle:
        row = next(csv.DictReader(handle))

    assert row["chemistry_basis"] == "reference_chemistry"
    assert row["ligand_source"] == "ligand_directory"
    assert row["reference_chemistry_basis"] == "reference_chemistry"
    assert row["reference_ligand_source"] == "pubchem"


def test_provenance_survives_retention_detail_export(tmp_path):
    fp = _fp(identifier="query", ligand_source="ligand_directory")
    reference = _fp(identifier="ref", ligand_source="pubchem")
    path = tmp_path / "retention_detail.csv"
    write_retention_detail_csv([fp], reference, path)

    with path.open() as handle:
        row = next(csv.DictReader(handle))

    assert row["chemistry_basis"] == "reference_chemistry"
    assert row["ligand_source"] == "ligand_directory"
    assert row["reference_chemistry_basis"] == "reference_chemistry"
    assert row["reference_ligand_source"] == "pubchem"
