"""
Regression tests: persisted `raw_scores_json` (M5 provenance column) must
carry only real numeric values.

Reviewer finding (read-only pass over the audit-fix PRs): the M5 summary
column `raw_scores_json` is reconstructed by
`rank_engine._raw_scores_from_summary_row`, which accepted ANY JSON
object. `ranking.gnina_term_value` then treats the values as floats:

- `true`/`false` pass `math.isfinite` (bool is an int subclass) and
  silently rank as 1.0 / 0.0;
- strings and lists crash with `TypeError: must be real number, not str`
  inside `gnina_term_value`.

The reader filters invalid terms individually, preserving valid siblings.
An empty/all-invalid object becomes None. The ranking helper applies the
same absent-value policy to in-memory terms without coercing strings or
booleans into scores.
"""

import csv
import json

import pytest

from dock2md.interaction_dataset import InteractionRecord, ProcessingSummaryRecord
from dock2md.models import DockingScore, ScoreDirection
from dock2md.ranking import RankingSpec, gnina_term_value, rank_compounds
from dock2md.rank_engine import _raw_scores_from_summary_row, reconstruct_ranking_rows


def test_valid_sibling_drives_ranking_after_csv_reconstruction(tmp_path):
    interactions = tmp_path / "interactions.csv"
    summary = tmp_path / "interactions.summary.csv"
    with interactions.open("w", newline="") as fh:
        csv.DictWriter(fh, fieldnames=InteractionRecord.FIELDNAMES).writeheader()
    with summary.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=ProcessingSummaryRecord.FIELDNAMES)
        writer.writeheader()
        for identifier, affinity, invalid in [("low", 5.0, True), ("high", 7.0, "bad")]:
            writer.writerow(ProcessingSummaryRecord(
                identifier=identifier, pose=1, cid=None, ligand_source="explicit_ligand",
                status="zero_interactions", interaction_count=0,
                chemistry_basis="reference_chemistry", heavy_atom_count=20,
                docking_engine="gnina", score_name="minimizedAffinity", score_value=-9.0,
                score_direction="lower_is_better", score_units="kcal/mol",
                raw_scores_json=json.dumps({"CNNaffinity": affinity, "CNNscore": invalid}),
            ).to_row())
    rows, skipped = reconstruct_ranking_rows(interactions, summary, primary_metric="cnn_affinity")
    assert skipped == []
    assert all("CNNscore" not in row.raw_scores for row in rows)
    ranked = rank_compounds(rows, RankingSpec(
        strategy="single", metrics=("cnn_affinity",), primary_metric="cnn_affinity",
    ))
    assert [row.compound_id for row in ranked] == ["high", "low"]


def _summary_row(raw_scores_json):
    return {"raw_scores_json": raw_scores_json}


def _gnina_primary_score():
    return DockingScore(
        engine="gnina", name="minimizedAffinity", value=-9.0,
        direction=ScoreDirection.LOWER_IS_BETTER, units="kcal/mol",
    )


class TestRawScoresFromSummaryRowRejectsNonNumeric:
    @pytest.mark.parametrize("invalid", [True, False, "0.8", [], {}, None,
                                         float("nan"), float("inf"), -float("inf")])
    def test_invalid_term_does_not_discard_valid_siblings(self, invalid):
        result = _raw_scores_from_summary_row(_summary_row(json.dumps({
            "CNNscore": invalid, "CNNaffinity": 6.5, "zero": 0,
        })))
        assert result == {"CNNaffinity": 6.5, "zero": 0}
        assert gnina_term_value(_gnina_primary_score(), result, "CNNscore") is None
        assert gnina_term_value(_gnina_primary_score(), result, "CNNaffinity") == 6.5

    @pytest.mark.parametrize("raw", ["{}", "[]", "null", "true", '"0.8"', "broken",
                                      '{"CNNscore": null}', '{"CNNscore": NaN}'])
    def test_empty_invalid_or_non_object_is_absent(self, raw):
        assert _raw_scores_from_summary_row(_summary_row(raw)) is None

    @pytest.mark.parametrize("invalid", [10**309, -(10**309)])
    def test_oversized_unused_integer_does_not_discard_valid_term(self, invalid):
        result = _raw_scores_from_summary_row(_summary_row(json.dumps({
            "unused": invalid, "CNNaffinity": 6.5,
        })))
        assert result == {"CNNaffinity": 6.5}
        assert _raw_scores_from_summary_row(
            _summary_row(json.dumps({"CNNscore": invalid}))
        ) is None
        assert gnina_term_value(_gnina_primary_score(), {"CNNscore": invalid}, "CNNscore") is None

    def test_large_supported_integer_preserved(self):
        value = 10**100
        result = _raw_scores_from_summary_row(_summary_row(json.dumps({"CNNscore": value})))
        assert result == {"CNNscore": value}
        assert gnina_term_value(_gnina_primary_score(), result, "CNNscore") == value

    def test_boolean_true_rejected(self):
        assert _raw_scores_from_summary_row(
            _summary_row(json.dumps({"CNNscore": True}))) is None

    def test_boolean_false_rejected(self):
        assert _raw_scores_from_summary_row(
            _summary_row(json.dumps({"CNNscore": False}))) is None

    def test_string_value_rejected(self):
        assert _raw_scores_from_summary_row(
            _summary_row(json.dumps({"CNNscore": "0.8"}))) is None

    def test_list_value_rejected(self):
        assert _raw_scores_from_summary_row(
            _summary_row(json.dumps({"CNNscore": []}))) is None

    def test_real_numeric_dict_preserved(self):
        result = _raw_scores_from_summary_row(
            _summary_row(json.dumps({"CNNscore": 0.8, "CNNaffinity": -6.5})))
        assert result == {"CNNscore": 0.8, "CNNaffinity": -6.5}

    def test_null_and_empty_still_none(self):
        assert _raw_scores_from_summary_row(_summary_row(None)) is None
        assert _raw_scores_from_summary_row(_summary_row("")) is None


class TestGninaTermValueTreatsNonNumericAsAbsent:
    @pytest.mark.parametrize("invalid", [False, [], {}, None, float("nan"),
                                         float("inf"), -float("inf")])
    def test_invalid_raw_term_is_absent_and_primary_is_preserved(self, invalid):
        score = _gnina_primary_score()
        assert gnina_term_value(score, {"CNNscore": invalid}, "CNNscore") is None
        assert gnina_term_value(
            score, {"minimizedAffinity": invalid}, "minimizedAffinity"
        ) == -9.0

    @pytest.mark.parametrize("value", [0, 1, -2, 0.8])
    def test_numeric_type_and_value_preserved(self, value):
        actual = gnina_term_value(_gnina_primary_score(), {"CNNscore": value}, "CNNscore")
        assert actual == value
        assert type(actual) is type(value)

    def test_boolean_term_is_absent_not_one(self):
        value = gnina_term_value(
            _gnina_primary_score(), {"CNNscore": True}, "CNNscore")
        assert value is None

    def test_string_term_is_absent_not_typeerror(self):
        value = gnina_term_value(
            _gnina_primary_score(), {"CNNscore": "0.8"}, "CNNscore")
        assert value is None

    def test_numeric_term_still_returned(self):
        value = gnina_term_value(
            _gnina_primary_score(), {"CNNscore": 0.8}, "CNNscore")
        assert value == 0.8
