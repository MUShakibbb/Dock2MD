"""
Unit tests for score_selection.py: compound-mode vs pose-mode
selection, deterministic tie-breaking, and top-percent rounding.
Entirely synthetic, deterministic DockingScoreRecord objects -- no
files, no fixtures.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from dock2md.docking_scores import DockingScoreRecord
from dock2md.models import DockingScore, ScoreDirection
from dock2md.score_selection import select_records, top_percent_count


def _record(
    identifier: str, pose: int, score: float,
    direction: ScoreDirection = ScoreDirection.LOWER_IS_BETTER,
) -> DockingScoreRecord:
    return DockingScoreRecord(
        identifier=identifier, docking_file=Path(f"{identifier}.pdbqt"),
        pose=pose,
        score=DockingScore(
            engine="vina", name="vina_affinity", value=score,
            direction=direction, units="kcal/mol",
        ),
        score_source="pdbqt",
    )


# ==========================================================
# Compound mode
# ==========================================================


def test_compound_mode_best_pose_selected_first_then_top_n_across_compounds():
    records = [
        _record("A", 1, -11.1), _record("A", 2, -10.9), _record("A", 3, -10.6),
        _record("B", 1, -10.6), _record("B", 2, -9.5),
        _record("C", 1, -9.9), _record("C", 2, -9.1),
    ]

    selections = select_records(records, selection_unit="compound", top_n=2)
    selected = {(s.record.identifier, s.record.pose) for s in selections if s.selected}

    # Best pose per compound: A/1 (-11.1), B/1 (-10.6), C/1 (-9.9).
    # Top-2 of those three representatives (ascending): A/1, B/1.
    assert selected == {("A", 1), ("B", 1)}

    # Every non-representative pose of A/B/C is rejected regardless of
    # its own score -- never silently promoted.
    non_reps = {s.record.key for s in selections
                if s.selection_reason == "rejected_nonbest_compound_pose"}
    assert non_reps == {("A", 2), ("A", 3), ("B", 2), ("C", 2)}


def test_pose_mode_allows_multiple_poses_from_same_compound():
    records = [
        _record("A", 1, -11.1), _record("A", 2, -10.9), _record("A", 3, -10.6),
        _record("B", 1, -10.6),
    ]

    selections = select_records(records, selection_unit="pose", top_n=2)
    selected = {(s.record.identifier, s.record.pose) for s in selections if s.selected}

    # Best 2 poses overall, regardless of compound: A/1 (-11.1), A/2 (-10.9).
    assert selected == {("A", 1), ("A", 2)}


# ==========================================================
# Deterministic tie-breaking
# ==========================================================


def test_compound_representative_tie_break_is_identifier_then_pose():
    #
    # Two compounds tie at the same best score -- (score, identifier,
    # pose) ordering must be fully deterministic.
    #
    records = [
        _record("B", 1, -10.0),
        _record("A", 1, -10.0),
    ]

    selections = select_records(records, selection_unit="compound", top_n=1)
    selected = [s.record.identifier for s in selections if s.selected]

    assert selected == ["A"]  # "A" < "B" lexicographically, tie broken deterministically


def test_pose_mode_tie_break_is_score_then_identifier_then_pose():
    records = [
        _record("B", 2, -10.0),
        _record("B", 1, -10.0),
        _record("A", 1, -10.0),
    ]

    selections = select_records(records, selection_unit="pose", top_n=1)
    selected = [(s.record.identifier, s.record.pose) for s in selections if s.selected]

    # All three tie on score; identifier "A" < "B", and within B, pose 1 < 2.
    assert selected == [("A", 1)]


def test_realistic_string_identifiers_tie_break_lexically_not_naturally():
    #
    # Deterministic ordering is LEXICAL string comparison, never
    # natural/numeric sort -- "rank_10_Mol_5" < "rank_2_Mol_1"
    # lexically ('1' < '2' as the first differing character), the
    # OPPOSITE of what a natural/numeric sort would produce. This
    # must never silently change.
    #
    records = [
        _record("rank_2_Mol_1", 1, -10.0),
        _record("rank_10_Mol_5", 1, -10.0),
    ]

    selections = select_records(records, selection_unit="compound", top_n=1)
    selected = [s.record.identifier for s in selections if s.selected]

    assert selected == ["rank_10_Mol_5"]


def test_realistic_string_identifiers_flow_through_selection_unmodified():
    records = [
        _record("rank_1_Mol_0", 1, -11.1),
        _record("ZINC000123", 1, -9.0),
        _record("CHEMBL25", 1, -8.0),
        _record("ligand_A", 1, -7.0),
        _record("Mol_0042", 1, -12.0),
    ]

    selections = select_records(records, selection_unit="compound", top_n=2)
    selected = {s.record.identifier for s in selections if s.selected}

    assert selected == {"Mol_0042", "rank_1_Mol_0"}


def test_top_n_does_not_expand_to_include_ties():
    records = [_record("A", 1, -10.0), _record("B", 1, -10.0), _record("C", 1, -10.0)]

    selections = select_records(records, selection_unit="pose", top_n=1)
    selected = [s.record.identifier for s in selections if s.selected]

    assert len(selected) == 1  # not 3, even though all three tie exactly


# ==========================================================
# Top-percent rounding
# ==========================================================


@pytest.mark.parametrize(
    "count,percent,expected",
    [(1, 20, 1), (3, 20, 1), (10, 20, 2), (11, 20, 3)],
)
def test_top_percent_count_formula(count, percent, expected):
    assert top_percent_count(count, percent) == expected


def test_top_percent_never_returns_zero_when_candidates_exist():
    for count in range(1, 50):
        assert top_percent_count(count, 1) >= 1  # even 1% of a small N rounds up


def test_top_percent_zero_candidates_is_zero():
    assert top_percent_count(0, 50) == 0


# ==========================================================
# No-policy / manifest-mode reasons
# ==========================================================


def test_no_policy_selects_everything_no_filter_reason():
    records = [_record("A", 1, -10.0), _record("B", 1, -9.0)]
    selections = select_records(records, selection_unit="compound")
    assert all(s.selected for s in selections)
    assert all(s.selection_reason == "selected_no_filter" for s in selections)


def test_no_policy_manifest_mode_uses_manifest_reason():
    records = [_record("A", 1, -10.0)]
    selections = select_records(records, selection_unit="compound", manifest_mode=True)
    assert selections[0].selection_reason == "selected_manifest"


def test_mutually_exclusive_policies_rejected():
    records = [_record("A", 1, -10.0)]
    with pytest.raises(ValueError, match="mutually exclusive"):
        select_records(records, selection_unit="pose", cutoff=-10.0, top_n=1)


# ==========================================================
# Score direction -- SYNTHETIC MECHANISM TESTS ONLY.
#
# These prove select_records()/write_score_audit_csv() correctly
# branch on `DockingScore.direction`; they are software-mechanism
# evidence, not empirical validation of any higher-is-better docking
# engine (none is implemented in this checkpoint).
# ==========================================================


def test_lower_is_better_ranking_unchanged():
    records = [
        _record("A", 1, -11.1, ScoreDirection.LOWER_IS_BETTER),
        _record("B", 1, -9.0, ScoreDirection.LOWER_IS_BETTER),
        _record("C", 1, -10.0, ScoreDirection.LOWER_IS_BETTER),
    ]
    selections = select_records(records, selection_unit="pose", top_n=1)
    selected = [s.record.identifier for s in selections if s.selected]
    assert selected == ["A"]  # most negative wins, exactly today's Vina behavior


def test_higher_is_better_ranking_is_descending():
    records = [
        _record("A", 1, 0.40, ScoreDirection.HIGHER_IS_BETTER),
        _record("B", 1, 0.95, ScoreDirection.HIGHER_IS_BETTER),
        _record("C", 1, 0.70, ScoreDirection.HIGHER_IS_BETTER),
    ]
    selections = select_records(records, selection_unit="pose", top_n=1)
    selected = [s.record.identifier for s in selections if s.selected]
    assert selected == ["B"]  # highest value wins


def test_lower_is_better_cutoff_keeps_less_than_or_equal():
    records = [
        _record("A", 1, -11.0, ScoreDirection.LOWER_IS_BETTER),
        _record("B", 1, -9.0, ScoreDirection.LOWER_IS_BETTER),
        _record("C", 1, -10.0, ScoreDirection.LOWER_IS_BETTER),
    ]
    selections = select_records(records, selection_unit="pose", cutoff=-10.0)
    selected = {s.record.identifier for s in selections if s.selected}
    assert selected == {"A", "C"}


def test_higher_is_better_cutoff_keeps_greater_than_or_equal():
    records = [
        _record("A", 1, 0.40, ScoreDirection.HIGHER_IS_BETTER),
        _record("B", 1, 0.95, ScoreDirection.HIGHER_IS_BETTER),
        _record("C", 1, 0.70, ScoreDirection.HIGHER_IS_BETTER),
    ]
    selections = select_records(records, selection_unit="pose", cutoff=0.70)
    selected = {s.record.identifier for s in selections if s.selected}
    assert selected == {"B", "C"}


def test_higher_is_better_compound_mode_representative_selection():
    records = [
        _record("A", 1, 0.10, ScoreDirection.HIGHER_IS_BETTER),
        _record("A", 2, 0.90, ScoreDirection.HIGHER_IS_BETTER),
        _record("B", 1, 0.50, ScoreDirection.HIGHER_IS_BETTER),
    ]
    selections = select_records(records, selection_unit="compound", top_n=1)
    selected = [(s.record.identifier, s.record.pose) for s in selections if s.selected]
    assert selected == [("A", 2)]  # A's best (highest) pose is 2, not 1


def test_mixed_score_direction_batch_rejected():
    records = [
        _record("A", 1, -10.0, ScoreDirection.LOWER_IS_BETTER),
        _record("B", 1, 0.90, ScoreDirection.HIGHER_IS_BETTER),
    ]
    with pytest.raises(ValueError, match="[Mm]ixed score directions"):
        select_records(records, selection_unit="pose", top_n=1)


def test_audit_csv_carries_authoritative_score_provenance(tmp_path):
    from dock2md.score_selection import write_score_audit_csv
    import csv

    records = [_record("A", 1, -10.0, ScoreDirection.LOWER_IS_BETTER)]
    selections = select_records(records, selection_unit="pose", top_n=1)
    path = tmp_path / "audit.csv"
    write_score_audit_csv(selections, path)

    with path.open(newline="", encoding="utf-8") as handle:
        row = next(csv.DictReader(handle))

    assert row["docking_engine"] == "vina"
    assert row["score_name"] == "vina_affinity"
    assert row["score_direction"] == "lower_is_better"
    assert row["score_value"] == "-10.0"
