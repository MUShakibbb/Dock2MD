"""
Offline unit tests for chembl_config.py (DD-161): chembl.yaml parsing
and strict validation. No network access -- pure YAML-in, dataclass-
or-error-out.
"""

from __future__ import annotations

from pathlib import Path

import pytest
import yaml

from dock2md.chembl_config import ChemblConfigError, load_chembl_config

REPO_ROOT = Path(__file__).parent.parent.parent
TEMPLATE_PATH = REPO_ROOT / "src" / "dock2md" / "templates" / "chembl.yaml"


def _base_document() -> dict:
    return {
        "meta": {"version": 1},
        "target": {"chembl_id": "CHEMBL220"},
        "activity": {
            "types": ["IC50"],
            "relation": {"allowed": ["<="]},
            "threshold": {"value": 1000, "unit": "nM"},
        },
        "structure": {"require_structure": True},
        "output": {"format": ["sdf", "csv"]},
    }


def _write(tmp_path: Path, document: dict) -> Path:
    path = tmp_path / "chembl.yaml"
    path.write_text(yaml.safe_dump(document))
    return path


def _template_with_target(tmp_path: Path, chembl_id: str = "CHEMBL220") -> Path:
    """DD-170: the shipped template's target is a deliberate `CHEMBL***`
    placeholder, so an unedited copy cannot silently retrieve a real,
    unrelated target. Substitute a real ID for tests about everything else."""

    path = tmp_path / "chembl.yaml"
    path.write_text(TEMPLATE_PATH.read_text().replace("CHEMBL***", chembl_id))
    return path


def test_shipped_template_is_valid(tmp_path):
    config = load_chembl_config(_template_with_target(tmp_path))
    assert config.target_chembl_id == "CHEMBL220"
    assert config.activity_types == ("IC50", "Ki")
    # DD-226: exact measurements are admitted. They were always in
    # SUPPORTED_RELATIONS; the shipped example used to omit them, which
    # silently discarded every IC50 = x nM record without a funnel entry.
    assert config.relation_allowed == frozenset({"=", "<", "<="})
    assert config.threshold_value == 1000.0
    assert config.threshold_unit == "nM"
    assert config.require_structure is True
    assert config.output_formats == ("sdf", "csv")
    # DD-162 blocks are commented out in the shipped template -- both
    # default off/absent.
    assert config.quality_exclude_invalid is False
    assert config.assay_types is None
    assert config.assay_confidence_score_min is None


def test_missing_file_raises(tmp_path):
    with pytest.raises(ChemblConfigError, match="does not exist"):
        load_chembl_config(tmp_path / "missing.yaml")


def test_missing_meta_is_required(tmp_path):
    document = _base_document()
    del document["meta"]
    with pytest.raises(ChemblConfigError, match="'meta' is required"):
        load_chembl_config(_write(tmp_path, document))


def test_unsupported_schema_version_rejected(tmp_path):
    document = _base_document()
    document["meta"]["version"] = 2
    with pytest.raises(ChemblConfigError, match="not supported"):
        load_chembl_config(_write(tmp_path, document))


def test_unknown_top_level_key_rejected(tmp_path):
    document = _base_document()
    document["bogus_section"] = {}
    with pytest.raises(ChemblConfigError, match="Unknown key"):
        load_chembl_config(_write(tmp_path, document))


def test_missing_target_chembl_id_rejected(tmp_path):
    document = _base_document()
    del document["target"]["chembl_id"]
    with pytest.raises(ChemblConfigError, match="target.chembl_id"):
        load_chembl_config(_write(tmp_path, document))


def test_missing_relation_has_no_default(tmp_path):
    document = _base_document()
    del document["activity"]["relation"]
    with pytest.raises(ChemblConfigError, match="relation.allowed"):
        load_chembl_config(_write(tmp_path, document))


def test_unsupported_relation_symbol_rejected(tmp_path):
    document = _base_document()
    document["activity"]["relation"]["allowed"] = ["=<"]
    with pytest.raises(ChemblConfigError, match="unsupported relation"):
        load_chembl_config(_write(tmp_path, document))


@pytest.mark.parametrize("lower_bound_relation", [">", ">="])
def test_lower_bound_relation_rejected_with_explanation(tmp_path, lower_bound_relation):
    """
    DD-161 review fix: 'activity.threshold' is an upper-bound potency
    cutoff -- a lower-bound relation ('>'/'>=') can never establish
    that a record's true activity is at or below the threshold, so it
    must be rejected at config load time, never merely left unreachable
    by convention (a record reported as 'IC50 > 10000 nM' must never
    be able to enter an active-compound dataset via this field).
    """

    document = _base_document()
    document["activity"]["relation"]["allowed"] = [lower_bound_relation]
    with pytest.raises(ChemblConfigError, match="UPPER-BOUND"):
        load_chembl_config(_write(tmp_path, document))


def test_non_positive_threshold_rejected(tmp_path):
    document = _base_document()
    document["activity"]["threshold"]["value"] = 0
    with pytest.raises(ChemblConfigError, match="must be positive"):
        load_chembl_config(_write(tmp_path, document))


def test_pchembl_minimum_optional_but_required_when_block_present(tmp_path):
    document = _base_document()
    document["activity"]["pchembl"] = {}
    with pytest.raises(ChemblConfigError, match="pchembl.minimum"):
        load_chembl_config(_write(tmp_path, document))


def test_pchembl_minimum_parses(tmp_path):
    document = _base_document()
    document["activity"]["relation"] = {"allowed": ["="]}
    document["activity"]["pchembl"] = {"minimum": 6.0}
    config = load_chembl_config(_write(tmp_path, document))
    assert config.pchembl_minimum == 6.0


@pytest.mark.parametrize("allowed", [["<="], ["<"], ["=", "<"], ["=", "<", "<="]])
def test_pchembl_minimum_with_a_qualified_relation_is_refused(tmp_path, allowed):
    """F-28: ChEMBL has no pChEMBL for "<"/"<=", so the server-side pre-filter
    would drop every such record, uncounted -- the config would state a rule
    the result does not follow. Refused, naming both ways out."""

    document = _base_document()
    document["activity"]["relation"] = {"allowed": allowed}
    document["activity"]["pchembl"] = {"minimum": 5.0}
    with pytest.raises(ChemblConfigError) as excinfo:
        load_chembl_config(_write(tmp_path, document))
    message = str(excinfo.value)
    assert "activity.pchembl.minimum" in message
    assert all(symbol in message for symbol in set(allowed) - {"="})
    assert "remove 'activity.pchembl'" in message
    assert "['=']" in message


def test_pchembl_minimum_with_exact_relation_only_is_accepted(tmp_path):
    document = _base_document()
    document["activity"]["relation"] = {"allowed": ["="]}
    document["activity"]["pchembl"] = {"minimum": 5.0}
    assert load_chembl_config(_write(tmp_path, document)).pchembl_minimum == 5.0


def test_qualified_relations_without_a_pchembl_minimum_are_still_accepted(tmp_path):
    document = _base_document()
    document["activity"]["relation"] = {"allowed": ["=", "<", "<="]}
    config = load_chembl_config(_write(tmp_path, document))
    assert config.pchembl_minimum is None
    assert config.relation_allowed == frozenset({"=", "<", "<="})


def test_shipped_template_with_pchembl_uncommented_and_default_relations_is_refused(tmp_path):
    """The template ships `<`/`<=` and a commented pchembl block; uncommenting
    the block alone must not yield a config that silently loses those records."""

    path = _template_with_target(tmp_path)
    text = path.read_text().replace(
        "  # pchembl:               # ChEMBL's own pChEMBL cutoff\n  #   minimum: 6.0\n",
        "  pchembl:\n    minimum: 6.0\n",
    )
    assert "    minimum: 6.0" in text
    path.write_text(text)
    with pytest.raises(ChemblConfigError, match="activity.pchembl.minimum"):
        load_chembl_config(path)


def test_missing_structure_section_rejected(tmp_path):
    document = _base_document()
    del document["structure"]
    with pytest.raises(ChemblConfigError, match="'structure' is required"):
        load_chembl_config(_write(tmp_path, document))


def test_unsupported_output_format_rejected(tmp_path):
    document = _base_document()
    document["output"]["format"] = ["sdf", "json"]
    with pytest.raises(ChemblConfigError, match="unsupported value"):
        load_chembl_config(_write(tmp_path, document))


def test_output_directory_defaults_to_current_directory(tmp_path):
    document = _base_document()
    config = load_chembl_config(_write(tmp_path, document))
    assert config.output_directory == Path(".")


def test_target_type_not_enum_restricted(tmp_path):
    """
    DD-161's own research found no single official enumeration of every
    ChEMBL target_type value -- this loader passes it through as a raw
    filter string rather than rejecting an unrecognized-but-real value.
    """

    document = _base_document()
    document["target"]["target_type"] = "SOME UNUSUAL FUTURE VALUE"
    config = load_chembl_config(_write(tmp_path, document))
    assert config.target_type == "SOME UNUSUAL FUTURE VALUE"


def test_target_organism_and_type_are_target_fields_not_assay(tmp_path):
    """
    DD-161 review fix: organism/target_type describe the TARGET record
    itself, not ChEMBL's separate assay-level organism field -- these
    live under 'target:'. DD-162 later added a real top-level 'assay:'
    section, but it does NOT carry 'organism' -- that stays exclusively
    under 'target:'.
    """

    document = _base_document()
    document["target"]["organism"] = "Homo sapiens"
    document["target"]["target_type"] = "SINGLE PROTEIN"
    config = load_chembl_config(_write(tmp_path, document))
    assert config.target_organism == "Homo sapiens"
    assert config.target_type == "SINGLE PROTEIN"

    document["assay"] = {"organism": "Homo sapiens"}
    with pytest.raises(ChemblConfigError, match="Unknown key"):
        load_chembl_config(_write(tmp_path, document))


# ==========================================================
# DD-162: activity.quality / assay (both optional, additive)
# ==========================================================


def test_quality_and_assay_omitted_reproduce_dd161_defaults(tmp_path):
    document = _base_document()
    config = load_chembl_config(_write(tmp_path, document))
    assert config.quality_exclude_invalid is False
    assert config.quality_exclude_potential_duplicates is False
    assert config.quality_require_standard_flag is False
    assert config.assay_types is None
    assert config.assay_confidence_score_min is None


def test_quality_block_parses(tmp_path):
    document = _base_document()
    document["activity"]["quality"] = {
        "exclude_invalid": True,
        "exclude_potential_duplicates": True,
        "require_standard_flag": True,
    }
    config = load_chembl_config(_write(tmp_path, document))
    assert config.quality_exclude_invalid is True
    assert config.quality_exclude_potential_duplicates is True
    assert config.quality_require_standard_flag is True


def test_quality_unknown_key_rejected(tmp_path):
    document = _base_document()
    document["activity"]["quality"] = {"exclude_invalid": True, "bogus": True}
    with pytest.raises(ChemblConfigError, match="Unknown key"):
        load_chembl_config(_write(tmp_path, document))


def test_assay_block_parses(tmp_path):
    document = _base_document()
    document["assay"] = {"types": ["B"], "confidence_score_min": 7}
    config = load_chembl_config(_write(tmp_path, document))
    assert config.assay_types == ("B",)
    assert config.assay_confidence_score_min == 7.0


def test_assay_empty_block_rejected(tmp_path):
    document = _base_document()
    document["assay"] = {}
    with pytest.raises(ChemblConfigError, match="empty"):
        load_chembl_config(_write(tmp_path, document))


def test_assay_unknown_key_rejected(tmp_path):
    document = _base_document()
    document["assay"] = {"organism": "Homo sapiens"}
    with pytest.raises(ChemblConfigError, match="Unknown key"):
        load_chembl_config(_write(tmp_path, document))


# ==========================================================
# DD-164: chembl.yaml UX -- top-level 'quality:', section
# 'enabled' switches, 'activity.enabled' guard. All additive/
# backward compatible: an omitted/commented section or an
# absent 'enabled' key must reproduce prior behavior exactly.
# ==========================================================


def test_activity_enabled_true_is_accepted(tmp_path):
    document = _base_document()
    document["activity"]["enabled"] = True
    config = load_chembl_config(_write(tmp_path, document))
    assert config.activity_types == ("IC50",)


def test_activity_enabled_false_rejected(tmp_path):
    document = _base_document()
    document["activity"]["enabled"] = False
    with pytest.raises(ChemblConfigError, match="not valid"):
        load_chembl_config(_write(tmp_path, document))


def test_quality_top_level_section_parses(tmp_path):
    document = _base_document()
    document["quality"] = {
        "exclude_invalid": True,
        "exclude_potential_duplicates": True,
        "require_standard_flag": True,
    }
    config = load_chembl_config(_write(tmp_path, document))
    assert config.quality_exclude_invalid is True
    assert config.quality_exclude_potential_duplicates is True
    assert config.quality_require_standard_flag is True


def test_quality_top_level_enabled_false_is_a_safe_no_op_even_with_flags_present(tmp_path):
    """
    DD-164: 'enabled: false' disables the whole section regardless of
    what the individual flags say -- the user should not have to
    delete/comment them out to turn quality filtering off.
    """

    document = _base_document()
    document["quality"] = {
        "enabled": False,
        "exclude_invalid": True,
        "exclude_potential_duplicates": True,
        "require_standard_flag": True,
    }
    config = load_chembl_config(_write(tmp_path, document))
    assert config.quality_exclude_invalid is False
    assert config.quality_exclude_potential_duplicates is False
    assert config.quality_require_standard_flag is False


def test_quality_top_level_enabled_absent_defaults_to_active(tmp_path):
    """Omitting 'enabled' entirely behaves exactly like DD-162 (no gate)."""

    document = _base_document()
    document["quality"] = {"exclude_invalid": True}
    config = load_chembl_config(_write(tmp_path, document))
    assert config.quality_exclude_invalid is True


def test_quality_defined_in_both_places_rejected(tmp_path):
    document = _base_document()
    document["quality"] = {"exclude_invalid": True}
    document["activity"]["quality"] = {"exclude_invalid": True}
    with pytest.raises(ChemblConfigError, match="exactly one place"):
        load_chembl_config(_write(tmp_path, document))


def test_quality_legacy_nested_spelling_still_works(tmp_path):
    """'activity.quality' (DD-162's original spelling) keeps working unmodified."""

    document = _base_document()
    document["activity"]["quality"] = {"exclude_invalid": True}
    config = load_chembl_config(_write(tmp_path, document))
    assert config.quality_exclude_invalid is True


def test_assay_enabled_false_is_a_safe_no_op_even_with_types_present(tmp_path):
    document = _base_document()
    document["assay"] = {"enabled": False, "types": ["B"], "confidence_score_min": 7}
    config = load_chembl_config(_write(tmp_path, document))
    assert config.assay_types is None
    assert config.assay_confidence_score_min is None


def test_assay_enabled_false_alone_is_valid_not_empty_error(tmp_path):
    document = _base_document()
    document["assay"] = {"enabled": False}
    config = load_chembl_config(_write(tmp_path, document))
    assert config.assay_types is None


def test_assay_enabled_true_still_requires_a_real_filter(tmp_path):
    document = _base_document()
    document["assay"] = {"enabled": True}
    with pytest.raises(ChemblConfigError, match="empty"):
        load_chembl_config(_write(tmp_path, document))


def test_assay_enabled_absent_defaults_to_active(tmp_path):
    document = _base_document()
    document["assay"] = {"types": ["B"]}
    config = load_chembl_config(_write(tmp_path, document))
    assert config.assay_types == ("B",)


def test_shipped_template_matches_original_dd161_dd162_defaults(tmp_path):
    """
    DD-164's UX redesign must be functionally equivalent to the
    original DD-161/DD-162 shipped defaults -- shorter file, identical
    resolved configuration -- with the single DD-226 correction: the
    example now admits exact measurements ("="), which the supported
    vocabulary always did and the previous example silently excluded.
    """

    config = load_chembl_config(_template_with_target(tmp_path))
    assert config.activity_types == ("IC50", "Ki")
    assert config.relation_allowed == frozenset({"=", "<", "<="})
    assert config.threshold_value == 1000.0
    assert config.threshold_unit == "nM"
    assert config.pchembl_minimum is None
    assert config.quality_exclude_invalid is False
    assert config.quality_exclude_potential_duplicates is False
    assert config.quality_require_standard_flag is False
    assert config.assay_types is None
    assert config.assay_confidence_score_min is None
    assert config.require_structure is True
    assert config.output_formats == ("sdf", "csv")
    assert config.output_directory == Path("chembl_output")
