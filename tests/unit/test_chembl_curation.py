"""
Offline unit tests for chembl_curation.py (DD-161): unit normalization,
per-activity eligibility semantics, target-identity confirmation, and
the full curate_activities() pipeline against hand-built fixture
activity records. No network access -- `curate_activities` is
deliberately network-free (see its own docstring).
"""

from __future__ import annotations

import pytest

from dock2md.chembl_config import load_chembl_config
from dock2md.chembl_curation import (
    ActivityEvaluation,
    curate_activities,
    evaluate_activity_record,
    normalize_to_nm,
    validate_target_identity,
    write_metadata_csv,
)
from dock2md.exceptions import ChemblError


# ==========================================================
# Unit normalization
# ==========================================================


@pytest.mark.parametrize("value,unit,expected", [
    (500.0, "nM", 500.0),
    (0.5, "uM", 500.0),
    (0.0005, "mM", 500.0),
    (500.0, "pM", 0.5),
    (5e-7, "M", 500.0),
])
def test_normalize_to_nm_supported_units(value, unit, expected):
    assert normalize_to_nm(value, unit) == pytest.approx(expected)


def test_normalize_to_nm_unsupported_unit_returns_none():
    assert normalize_to_nm(500.0, "ug.mL-1") is None


# ==========================================================
# Per-activity eligibility (evaluate_activity_record)
# ==========================================================


def _config(tmp_path, **overrides):
    import yaml

    document = {
        "meta": {"version": 1},
        "target": {"chembl_id": "CHEMBL220"},
        "activity": {
            "types": ["IC50"],
            "relation": {"allowed": ["<", "<="]},
            "threshold": {"value": 1000, "unit": "nM"},
        },
        "structure": {"require_structure": True},
        "output": {"format": ["sdf", "csv"]},
    }
    document["activity"].update(overrides.pop("activity", {}))
    document["target"].update(overrides.pop("target", {}))
    document.update(overrides)
    path = tmp_path / "chembl.yaml"
    path.write_text(yaml.safe_dump(document))
    return load_chembl_config(path)


def test_qualifying_record(tmp_path):
    config = _config(tmp_path)
    record = {
        "standard_type": "IC50", "standard_relation": "<=",
        "standard_value": 800, "standard_units": "nM",
    }
    result = evaluate_activity_record(record, config, 1000.0)
    assert result == ActivityEvaluation(True, "qualifies", 800.0)


def test_type_not_requested(tmp_path):
    config = _config(tmp_path)
    record = {"standard_type": "Ki", "standard_relation": "<=", "standard_value": 800, "standard_units": "nM"}
    assert evaluate_activity_record(record, config, 1000.0).reason == "type_not_requested"


def test_relation_not_allowed(tmp_path):
    config = _config(tmp_path)
    record = {"standard_type": "IC50", "standard_relation": "=", "standard_value": 800, "standard_units": "nM"}
    assert evaluate_activity_record(record, config, 1000.0).reason == "relation_not_allowed"


def test_missing_value_or_units(tmp_path):
    config = _config(tmp_path)
    record = {"standard_type": "IC50", "standard_relation": "<=", "standard_value": None, "standard_units": "nM"}
    assert evaluate_activity_record(record, config, 1000.0).reason == "missing_value_or_units"


def test_unsupported_unit(tmp_path):
    config = _config(tmp_path)
    record = {"standard_type": "IC50", "standard_relation": "<=", "standard_value": 800, "standard_units": "ug.mL-1"}
    assert evaluate_activity_record(record, config, 1000.0).reason == "unsupported_unit:ug.mL-1"


def test_threshold_not_satisfied_never_treats_relations_as_equivalent(tmp_path):
    """
    DD-161's own hard requirement: a record reported as 'IC50 <= 1500
    nM' must never be classified active for a '<=1000 nM' threshold --
    its own relation, applied against the threshold, is false, even
    though '<=' is itself an allowed relation.
    """

    config = _config(tmp_path)  # allowed=["<", "<="], threshold=1000 nM
    record = {"standard_type": "IC50", "standard_relation": "<=", "standard_value": 1500, "standard_units": "nM"}
    result = evaluate_activity_record(record, config, 1000.0)
    assert result.qualifies is False
    assert result.reason == "threshold_not_satisfied"


def test_relation_outside_allowed_set_never_reaches_threshold_check(tmp_path):
    """
    A record reported as 'IC50 > 10000 nM' -- clearly not active by
    any reading -- is rejected at the relation-membership check itself
    when '>' isn't in the configured allowed set, never silently
    evaluated against the threshold at all.
    """

    config = _config(tmp_path)  # allowed=["<", "<="]
    record = {"standard_type": "IC50", "standard_relation": ">", "standard_value": 10000, "standard_units": "nM"}
    result = evaluate_activity_record(record, config, 1000.0)
    assert result.qualifies is False
    assert result.reason == "relation_not_allowed"


def test_missing_pchembl_is_not_treated_as_zero(tmp_path):
    # F-28: a pChEMBL minimum is only configurable with relation "=" (ChEMBL
    # computes pChEMBL for "=" alone), so the record is an exact measurement.
    config = _config(tmp_path, activity={
        "pchembl": {"minimum": 6.0}, "relation": {"allowed": ["="]},
    })
    record = {
        "standard_type": "IC50", "standard_relation": "=",
        "standard_value": 800, "standard_units": "nM", "pchembl_value": None,
    }
    result = evaluate_activity_record(record, config, 1000.0)
    assert result.reason == "missing_pchembl"


def test_pchembl_below_minimum(tmp_path):
    config = _config(tmp_path, activity={
        "pchembl": {"minimum": 6.0}, "relation": {"allowed": ["="]},
    })
    record = {
        "standard_type": "IC50", "standard_relation": "=",
        "standard_value": 800, "standard_units": "nM", "pchembl_value": 5.0,
    }
    result = evaluate_activity_record(record, config, 1000.0)
    assert result.reason == "pchembl_below_minimum"


def test_exact_relation_compares_le_against_threshold_not_equality(tmp_path):
    """
    A record reported as 'IC50 = 800 nM' is an exact measurement --
    against a '<=1000 nM' threshold, the meaningful check is 800<=1000
    (qualifies), never literal equality to 1000 (which would make
    'threshold' meaningless for exact-value evidence).
    """

    config = _config(tmp_path, activity={"relation": {"allowed": ["="]}})
    below = {"standard_type": "IC50", "standard_relation": "=", "standard_value": 800, "standard_units": "nM"}
    above = {"standard_type": "IC50", "standard_relation": "=", "standard_value": 1500, "standard_units": "nM"}
    assert evaluate_activity_record(below, config, 1000.0).qualifies is True
    assert evaluate_activity_record(above, config, 1000.0).qualifies is False


def test_pchembl_at_or_above_minimum_qualifies(tmp_path):
    config = _config(tmp_path, activity={
        "pchembl": {"minimum": 6.0}, "relation": {"allowed": ["="]},
    })
    record = {
        "standard_type": "IC50", "standard_relation": "=",
        "standard_value": 800, "standard_units": "nM", "pchembl_value": 6.5,
    }
    assert evaluate_activity_record(record, config, 1000.0).qualifies is True


# ==========================================================
# validate_target_identity
# ==========================================================


def test_target_identity_organism_mismatch_refuses(tmp_path):
    config = _config(tmp_path, target={"organism": "Homo sapiens"})
    with pytest.raises(ChemblError, match="organism"):
        validate_target_identity({"organism": "Rattus norvegicus", "target_type": "SINGLE PROTEIN"}, config)


def test_target_identity_matching_passes(tmp_path):
    config = _config(tmp_path, target={"organism": "Homo sapiens", "target_type": "SINGLE PROTEIN"})
    validate_target_identity({"organism": "Homo sapiens", "target_type": "SINGLE PROTEIN"}, config)


def test_target_identity_type_mismatch_refuses(tmp_path):
    config = _config(tmp_path, target={"target_type": "SINGLE PROTEIN"})
    with pytest.raises(ChemblError, match="target_type"):
        validate_target_identity({"target_type": "PROTEIN COMPLEX"}, config)


def test_target_identity_organism_is_target_field_not_assay(tmp_path):
    """
    DD-161 review fix: 'target.organism' checks the TARGET record's
    own organism (ChEMBL's TARGET_ORGANISM), never the separate
    ASSAY_ORGANISM field -- confirmed by construction: a target record
    with organism 'Homo sapiens' still passes even when hypothetical
    per-activity assay-level metadata (not read by this function at
    all in v1) would say otherwise.
    """

    config = _config(tmp_path, target={"organism": "Homo sapiens"})
    target_record = {
        "organism": "Homo sapiens", "target_type": "SINGLE PROTEIN",
        # A real activity record for this target could carry a
        # DIFFERENT assay_organism (e.g. a recombinant human protein
        # assayed in mouse cells) -- validate_target_identity never
        # reads assay-level fields at all, so this cannot affect it.
    }
    validate_target_identity(target_record, config)  # does not raise


# ==========================================================
# curate_activities: full pipeline, no aggregation, evidence preserved
# ==========================================================


_ASPIRIN_SMILES = "CC(=O)OC1=CC=CC=C1C(=O)O"
_CAFFEINE_SMILES = "CN1C=NC2=C1C(=O)N(C(=O)N2C)C"


def _target_record():
    return {"target_chembl_id": "CHEMBL220", "pref_name": "Test Target", "organism": "Homo sapiens", "target_type": "SINGLE PROTEIN"}


def test_multiple_activities_for_one_molecule_are_never_collapsed(tmp_path):
    config = _config(tmp_path)
    activities = [
        {"molecule_chembl_id": "CHEMBL_A", "activity_id": 1, "standard_type": "IC50",
         "standard_relation": "<=", "standard_value": 50, "standard_units": "nM"},
        {"molecule_chembl_id": "CHEMBL_A", "activity_id": 2, "standard_type": "IC50",
         "standard_relation": "<=", "standard_value": 300, "standard_units": "nM"},
        {"molecule_chembl_id": "CHEMBL_A", "activity_id": 3, "standard_type": "IC50",
         "standard_relation": ">", "standard_value": 20000, "standard_units": "nM"},  # rejected: relation not allowed
    ]
    structures = {"CHEMBL_A": _ASPIRIN_SMILES}
    result = curate_activities(activities, _target_record(), config, structures)

    molecule_a_rows = [r for r in result.metadata_rows if r.molecule_chembl_id == "CHEMBL_A"]
    assert len(molecule_a_rows) == 2
    assert {r.activity_id for r in molecule_a_rows} == {1, 2}
    assert result.funnel.activities_retrieved == 3
    assert result.funnel.activities_qualifying == 2
    assert result.funnel.activities_rejected_by_reason.get("relation_not_allowed") == 1
    assert result.funnel.molecules_retained == 1


def test_require_structure_true_excludes_structureless_molecule(tmp_path):
    config = _config(tmp_path)  # require_structure=True
    activities = [
        {"molecule_chembl_id": "CHEMBL_NOSTRUCT", "activity_id": 1, "standard_type": "IC50",
         "standard_relation": "<=", "standard_value": 50, "standard_units": "nM"},
    ]
    result = curate_activities(activities, _target_record(), config, {"CHEMBL_NOSTRUCT": None})
    assert result.metadata_rows == []
    assert result.funnel.molecules_excluded_by_reason.get("no_structure") == 1
    assert result.funnel.molecules_retained == 0


def test_require_structure_false_keeps_metadata_only_row(tmp_path):
    import yaml
    document = {
        "meta": {"version": 1},
        "target": {"chembl_id": "CHEMBL220"},
        "activity": {"types": ["IC50"], "relation": {"allowed": ["<="]}, "threshold": {"value": 1000, "unit": "nM"}},
        "structure": {"require_structure": False},
        "output": {"format": ["csv"]},
    }
    path = tmp_path / "chembl.yaml"
    path.write_text(yaml.safe_dump(document))
    from dock2md.chembl_config import load_chembl_config
    config = load_chembl_config(path)

    activities = [
        {"molecule_chembl_id": "CHEMBL_NOSTRUCT", "activity_id": 1, "standard_type": "IC50",
         "standard_relation": "<=", "standard_value": 50, "standard_units": "nM"},
    ]
    result = curate_activities(activities, _target_record(), config, {"CHEMBL_NOSTRUCT": None})
    assert len(result.metadata_rows) == 1
    assert result.metadata_rows[0].canonical_smiles is None
    assert result.prepared_ligands == []
    assert result.funnel.molecules_retained == 1
    assert result.funnel.molecules_with_sdf == 0
    assert result.funnel.molecules_missing_sdf_by_reason == {"no_structure_metadata_only": 1}
    # Retained and "missing SDF" both true for the SAME molecule is not
    # a contradiction -- it is never counted under molecules_excluded_by_reason.
    assert result.funnel.molecules_excluded_by_reason == {}


def test_funnel_never_double_counts_a_molecule_as_retained_and_excluded(tmp_path):
    """
    DD-161 review fix: a molecule must never appear in BOTH
    'molecules_retained' and any exclusion reason. A real 3D-embedding
    failure (e.g. a rejected salt) keeps the molecule retained
    (present in metadata) but moves it into molecules_missing_sdf_by_reason,
    never molecules_excluded_by_reason.
    """

    config = _config(tmp_path)
    # A genuine multi-fragment "salt" SMILES -- rejected by DD-045's
    # existing salt policy during LigandPreparer.prepare(), the same
    # real failure mode the live demonstration retrieval hit.
    salt_smiles = "CC(=O)OC1=CC=CC=C1C(=O)O.[Na]"
    activities = [
        {"molecule_chembl_id": "CHEMBL_SALT", "activity_id": 1, "standard_type": "IC50",
         "standard_relation": "<=", "standard_value": 50, "standard_units": "nM"},
    ]
    result = curate_activities(activities, _target_record(), config, {"CHEMBL_SALT": salt_smiles})

    assert result.funnel.molecules_considered == 1
    assert result.funnel.molecules_retained == 1  # still in the metadata CSV
    assert result.funnel.molecules_excluded_by_reason == {}  # never "excluded"
    assert result.funnel.molecules_with_sdf == 0
    assert result.funnel.molecules_missing_sdf_by_reason == {"structure_preparation_failed": 1}
    assert len(result.metadata_rows) == 1
    assert result.prepared_ligands == []


def test_duplicate_structure_flagged_not_merged(tmp_path):
    config = _config(tmp_path)
    activities = [
        {"molecule_chembl_id": "CHEMBL_X", "activity_id": 1, "standard_type": "IC50",
         "standard_relation": "<=", "standard_value": 50, "standard_units": "nM"},
        {"molecule_chembl_id": "CHEMBL_Y", "activity_id": 2, "standard_type": "IC50",
         "standard_relation": "<=", "standard_value": 60, "standard_units": "nM"},
    ]
    structures = {"CHEMBL_X": _ASPIRIN_SMILES, "CHEMBL_Y": _ASPIRIN_SMILES}
    result = curate_activities(activities, _target_record(), config, structures)

    assert result.funnel.molecules_retained == 2
    by_molecule = {row.molecule_chembl_id: row for row in result.metadata_rows}
    assert by_molecule["CHEMBL_X"].duplicate_structure is True
    assert by_molecule["CHEMBL_Y"].duplicate_structure is True
    # Both remain distinct ChEMBL molecules -- never merged into one.
    assert {row.molecule_chembl_id for row in result.metadata_rows} == {"CHEMBL_X", "CHEMBL_Y"}


def test_metadata_csv_is_deterministic(tmp_path):
    config = _config(tmp_path)
    activities = [
        {"molecule_chembl_id": "CHEMBL_B", "activity_id": 20, "standard_type": "IC50",
         "standard_relation": "<=", "standard_value": 100, "standard_units": "nM"},
        {"molecule_chembl_id": "CHEMBL_A", "activity_id": 10, "standard_type": "IC50",
         "standard_relation": "<=", "standard_value": 100, "standard_units": "nM"},
    ]
    structures = {"CHEMBL_A": _ASPIRIN_SMILES, "CHEMBL_B": _CAFFEINE_SMILES}
    result = curate_activities(activities, _target_record(), config, structures)

    out_path = tmp_path / "metadata.csv"
    write_metadata_csv(result.metadata_rows, out_path)
    first_write = out_path.read_text()
    write_metadata_csv(result.metadata_rows, out_path)
    second_write = out_path.read_text()
    assert first_write == second_write
    lines = first_write.splitlines()
    # CHEMBL_A sorts before CHEMBL_B regardless of input activity order.
    assert lines[1].startswith("CHEMBL_A")
    assert lines[2].startswith("CHEMBL_B")


# ==========================================================
# DD-162: activity.quality / assay filters (all opt-in;
# omitting the block/key reproduces DD-161's exact behavior)
# ==========================================================


def test_quality_and_assay_absent_change_nothing(tmp_path):
    """DD-162's core invariant: omitted blocks == DD-161 behavior."""

    config = _config(tmp_path)
    record = {
        "standard_type": "IC50", "standard_relation": "<=",
        "standard_value": 800, "standard_units": "nM",
        "data_validity_comment": "Outside typical range",
        "potential_duplicate": True,
        "standard_flag": False,
        "assay_type": "F",
    }
    result = evaluate_activity_record(record, config, 1000.0)
    assert result == ActivityEvaluation(True, "qualifies", 800.0)


def test_exclude_invalid_rejects_non_null_data_validity_comment(tmp_path):
    config = _config(tmp_path, activity={"quality": {"exclude_invalid": True}})
    record = {
        "standard_type": "IC50", "standard_relation": "<=",
        "standard_value": 800, "standard_units": "nM",
        "data_validity_comment": "Outside typical range",
    }
    assert evaluate_activity_record(record, config, 1000.0).reason == "invalid_data_quality"


def test_exclude_invalid_passes_null_data_validity_comment(tmp_path):
    config = _config(tmp_path, activity={"quality": {"exclude_invalid": True}})
    record = {
        "standard_type": "IC50", "standard_relation": "<=",
        "standard_value": 800, "standard_units": "nM",
        "data_validity_comment": None,
    }
    assert evaluate_activity_record(record, config, 1000.0).qualifies is True


def test_exclude_potential_duplicates_rejects_flagged_record(tmp_path):
    config = _config(tmp_path, activity={"quality": {"exclude_potential_duplicates": True}})
    record = {
        "standard_type": "IC50", "standard_relation": "<=",
        "standard_value": 800, "standard_units": "nM",
        "potential_duplicate": True,
    }
    assert evaluate_activity_record(record, config, 1000.0).reason == "potential_duplicate"


def test_require_standard_flag_rejects_unset_flag(tmp_path):
    config = _config(tmp_path, activity={"quality": {"require_standard_flag": True}})
    record = {
        "standard_type": "IC50", "standard_relation": "<=",
        "standard_value": 800, "standard_units": "nM",
        "standard_flag": False,
    }
    assert evaluate_activity_record(record, config, 1000.0).reason == "standard_flag_not_set"


def test_assay_type_filter_rejects_disallowed_type(tmp_path):
    config = _config(tmp_path, assay={"types": ["B"]})
    record = {
        "standard_type": "IC50", "standard_relation": "<=",
        "standard_value": 800, "standard_units": "nM",
        "assay_type": "F",
    }
    assert evaluate_activity_record(record, config, 1000.0).reason == "assay_type_not_allowed"


def test_assay_type_filter_passes_allowed_type(tmp_path):
    config = _config(tmp_path, assay={"types": ["B"]})
    record = {
        "standard_type": "IC50", "standard_relation": "<=",
        "standard_value": 800, "standard_units": "nM",
        "assay_type": "B",
    }
    assert evaluate_activity_record(record, config, 1000.0).qualifies is True


def test_assay_confidence_missing_is_not_treated_as_passing(tmp_path):
    """Missing assay confidence, like missing pChEMBL, must never silently pass."""

    config = _config(tmp_path, assay={"confidence_score_min": 7})
    record = {
        "standard_type": "IC50", "standard_relation": "<=",
        "standard_value": 800, "standard_units": "nM",
    }
    result = evaluate_activity_record(record, config, 1000.0, assay_confidence_score=None)
    assert result.reason == "missing_assay_confidence"


def test_assay_confidence_below_minimum_rejected(tmp_path):
    config = _config(tmp_path, assay={"confidence_score_min": 7})
    record = {
        "standard_type": "IC50", "standard_relation": "<=",
        "standard_value": 800, "standard_units": "nM",
    }
    result = evaluate_activity_record(record, config, 1000.0, assay_confidence_score=4.0)
    assert result.reason == "assay_confidence_below_minimum"


def test_assay_confidence_at_or_above_minimum_qualifies(tmp_path):
    config = _config(tmp_path, assay={"confidence_score_min": 7})
    record = {
        "standard_type": "IC50", "standard_relation": "<=",
        "standard_value": 800, "standard_units": "nM",
    }
    result = evaluate_activity_record(record, config, 1000.0, assay_confidence_score=7.0)
    assert result.qualifies is True


def test_curate_activities_looks_up_assay_confidence_by_assay_chembl_id(tmp_path):
    """
    End-to-end through curate_activities: the assay_confidence_scores
    mapping is keyed by assay_chembl_id, not molecule_chembl_id --
    confirms the caller-side lookup in curate_activities, not just the
    isolated per-record evaluator.
    """

    config = _config(tmp_path, assay={"confidence_score_min": 7})
    activities = [
        {"molecule_chembl_id": "CHEMBL_A", "activity_id": 1, "standard_type": "IC50",
         "standard_relation": "<=", "standard_value": 800, "standard_units": "nM",
         "assay_chembl_id": "CHEMBL_ASSAY_HIGH"},
        {"molecule_chembl_id": "CHEMBL_B", "activity_id": 2, "standard_type": "IC50",
         "standard_relation": "<=", "standard_value": 800, "standard_units": "nM",
         "assay_chembl_id": "CHEMBL_ASSAY_LOW"},
    ]
    structures = {"CHEMBL_A": _ASPIRIN_SMILES, "CHEMBL_B": _CAFFEINE_SMILES}
    assay_scores = {"CHEMBL_ASSAY_HIGH": 9.0, "CHEMBL_ASSAY_LOW": 3.0}
    result = curate_activities(activities, _target_record(), config, structures, assay_scores)

    assert {row.molecule_chembl_id for row in result.metadata_rows} == {"CHEMBL_A"}
    assert result.funnel.activities_rejected_by_reason.get("assay_confidence_below_minimum") == 1


# ==========================================================
# Exact measurements ("=") in the shipped acquisition template
# ==========================================================


def test_exact_measurement_qualifies_when_equals_allowed(tmp_path):
    """
    An exactly-measured record (IC50 = 800 nM) is evidence that the
    true value is at or below a 1000 nM threshold -- it is the strongest
    form of evidence there is, not an ambiguous one.
    """
    config = _config(tmp_path, activity={
        "types": ["IC50"],
        "relation": {"allowed": ["=", "<", "<="]},
        "threshold": {"value": 1000, "unit": "nM"},
    })
    record = {"standard_type": "IC50", "standard_relation": "=", "standard_value": 800, "standard_units": "nM"}
    assert evaluate_activity_record(record, config, 1000.0) == ActivityEvaluation(True, "qualifies", 800.0)


def test_exact_measurement_above_threshold_is_still_rejected(tmp_path):
    """
    Allowing "=" does not make an exact measurement unconditionally
    active: 'IC50 = 1500 nM' against a 1000 nM threshold is still a
    non-qualifying record, for the same reason a '<=' one is.
    """
    config = _config(tmp_path, activity={
        "types": ["IC50"],
        "relation": {"allowed": ["=", "<", "<="]},
        "threshold": {"value": 1000, "unit": "nM"},
    })
    record = {"standard_type": "IC50", "standard_relation": "=", "standard_value": 1500, "standard_units": "nM"}
    result = evaluate_activity_record(record, config, 1000.0)
    assert result.qualifies is False
    assert result.reason == "threshold_not_satisfied"


def test_shipped_chembl_template_allows_exact_measurements():
    """
    Regression guard for the shipped example: it must admit "=".

    The template's `activity.relation.allowed` used to be ["<", "<="],
    which silently discarded every exactly-measured ChEMBL record --
    no rejection, no funnel count, just a smaller active set. The
    supported vocabulary in chembl_config.SUPPORTED_RELATIONS has always
    included "="; the example was narrower than the code it documents.
    """
    import yaml
    from pathlib import Path

    from dock2md.chembl_config import SUPPORTED_RELATIONS

    template = (
        Path(__file__).parent.parent.parent / "src" / "dock2md" / "templates" / "chembl.yaml"
    )
    document = yaml.safe_load(template.read_text(encoding="utf-8"))
    allowed = document["activity"]["relation"]["allowed"]

    assert "=" in allowed
    assert set(allowed) <= set(SUPPORTED_RELATIONS)
    assert not ({">", ">="} & set(allowed))
