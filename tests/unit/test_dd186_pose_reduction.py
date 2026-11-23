"""
DD-186: `rank_engine.reconstruct_ranking_rows` built one `CompoundRankingRow`
per interactions.csv row -- one per (compound, pose) -- and `RankEngine.run`
never reduced them before ranking. `write_final_ranking_csv`'s own docstring
documents "Write exactly one row per compound"; the fused `run` pipeline
satisfies that by construction (DD-166 reduces earlier, before any
`CompoundRankingRow` exists), but the standalone `dock2md rank` path did not
-- a multi-pose `interactions.csv` let one compound occupy several ranks in
final_ranking.csv.

This is a contract-violation fix, not a new opt-in feature: `final_ranking.csv`
is now unconditionally one row per compound (via
`ranking.select_representative_record`, DD-132/DD-134's single owner of
"which pose does this compound contribute", reused unchanged). Pose-level
detail is never discarded -- it is available, in full, as a separate,
explicitly-requested artifact (`pose_level_ranking_csv`) with its own
"one row per (compound, pose)" contract, never mixed into final_ranking.csv.
"""

from __future__ import annotations

import csv
import logging
from pathlib import Path

import pytest

from dock2md.docking_scores import DockingScoreRecord
from dock2md.interaction_dataset import InteractionRecord, ProcessingSummaryRecord
from dock2md.models import DockingScore, ScoreDirection
from dock2md.ranking import (
    CompoundRankingRow,
    RankingError,
    RankingSpec,
    rank_compounds,
    write_final_ranking_csv,
)
from dock2md.rank_engine import (
    RankConfig,
    RankEngine,
    load_rank_config,
    reconstruct_ranking_rows,
    reduce_to_representative,
)
from dock2md.workflow_config import WorkflowConfigError

_ENGINE = "vina"
_SCORE_NAME = "vina_affinity"
_DIRECTION = "lower_is_better"
_UNITS = "kcal/mol"


def _write_multipose_dataset(tmp_path: Path, compounds: dict[str, list[tuple]]) -> tuple[Path, Path]:
    """
    `compounds`: {identifier: [(pose, score_value, heavy_atom_count,
    [(chain, resname, resnum, itype), ...]), ...]}. One pose with zero
    contacts still gets a row with no interaction, matching how
    `interactions`/`screen` behave for a technically-successful,
    zero-interaction pose... except `reconstruct_ranking_rows` (module
    docstring) can only recover a score for compounds that have at least
    one interaction row, so every pose used here carries >=1 contact.
    """
    interactions_csv = tmp_path / "interactions.csv"
    summary_csv = tmp_path / "interactions.summary.csv"

    with interactions_csv.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=InteractionRecord.FIELDNAMES)
        w.writeheader()
        for ident, poses in compounds.items():
            for pose, score, _heavy, contacts in poses:
                for chain, resname, resnum, itype in contacts:
                    w.writerow(InteractionRecord(
                        identifier=ident, pose=pose,
                        docking_engine=_ENGINE, score_name=_SCORE_NAME, score_value=score,
                        score_direction=_DIRECTION, score_units=_UNITS,
                        protein_chain=chain, protein_resname=resname, protein_resnum=resnum,
                        ligand_chain="Z", ligand_resname="LIG", ligand_resnum=1,
                        interaction_type=itype, protein_atom_ids="1", ligand_atom_ids="2",
                        distance=3.0, angle=None, chemistry_basis="reference_chemistry",
                        ligand_source="explicit_ligand",
                    ).to_row())

    with summary_csv.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=ProcessingSummaryRecord.FIELDNAMES)
        w.writeheader()
        for ident, poses in compounds.items():
            for pose, _score, heavy, contacts in poses:
                w.writerow(ProcessingSummaryRecord(
                    identifier=ident, pose=pose, cid=None, ligand_source="explicit_ligand",
                    status="ok", interaction_count=len(contacts),
                    chemistry_basis="reference_chemistry", heavy_atom_count=heavy,
                ).to_row())

    return interactions_csv, summary_csv


def _spec(primary_metric: str = "docking_score") -> RankingSpec:
    return RankingSpec(
        strategy="single", metrics=("docking_score",), primary_metric=primary_metric,
    )


# A three-pose compound (best score on pose 2, lower_is_better), a
# single-pose compound, and a tie-break case (poses 1 and 3 tie on score;
# lowest pose number, 1, must win).
_MULTIPOSE = {
    "MULTI": [
        (1, -6.0, 25, [("A", "ASP", 100, "hydrogen_bond")]),
        (2, -9.0, 25, [("A", "ASP", 100, "hydrogen_bond")]),   # best (most negative)
        (3, -7.0, 25, [("A", "ASP", 100, "hydrogen_bond")]),
    ],
    "SINGLE": [
        (1, -5.0, 18, [("A", "SER", 50, "hydrophobic")]),
    ],
    "TIED": [
        (1, -8.0, 30, [("A", "TRP", 60, "hydrophobic")]),
        (3, -8.0, 30, [("A", "TRP", 60, "hydrophobic")]),
    ],
}


def test_final_ranking_is_exactly_one_row_per_compound(tmp_path):
    interactions_csv, summary_csv = _write_multipose_dataset(tmp_path, _MULTIPOSE)
    out = tmp_path / "final_ranking.csv"
    RankEngine(RankConfig(
        interactions_csv=interactions_csv, summary_csv=summary_csv,
        final_ranking_csv=out, spec=_spec(),
    )).run()

    rows = list(csv.DictReader(out.open()))
    ids = [r["compound_id"] for r in rows]
    assert sorted(ids) == ["MULTI", "SINGLE", "TIED"]
    assert len(ids) == len(set(ids)), "a compound must never occupy more than one row"


def test_retained_row_is_best_under_pose_selectable_metric(tmp_path):
    interactions_csv, summary_csv = _write_multipose_dataset(tmp_path, _MULTIPOSE)
    out = tmp_path / "final_ranking.csv"
    RankEngine(RankConfig(
        interactions_csv=interactions_csv, summary_csv=summary_csv,
        final_ranking_csv=out, spec=_spec(),
    )).run()

    rows = {r["compound_id"]: r for r in csv.DictReader(out.open())}
    # lower_is_better docking_score: -9.0 (pose 2) beats -6.0/-7.0.
    assert rows["MULTI"]["representative_pose"] == "2"
    assert rows["MULTI"]["docking_score"] == "-9.0"


def test_single_pose_compound_unchanged(tmp_path):
    interactions_csv, summary_csv = _write_multipose_dataset(tmp_path, _MULTIPOSE)
    out = tmp_path / "final_ranking.csv"
    RankEngine(RankConfig(
        interactions_csv=interactions_csv, summary_csv=summary_csv,
        final_ranking_csv=out, spec=_spec(),
    )).run()

    rows = {r["compound_id"]: r for r in csv.DictReader(out.open())}
    assert rows["SINGLE"]["representative_pose"] == "1"
    assert rows["SINGLE"]["docking_score"] == "-5.0"


def test_ties_break_by_lowest_pose_number(tmp_path):
    interactions_csv, summary_csv = _write_multipose_dataset(tmp_path, _MULTIPOSE)
    out = tmp_path / "final_ranking.csv"
    RankEngine(RankConfig(
        interactions_csv=interactions_csv, summary_csv=summary_csv,
        final_ranking_csv=out, spec=_spec(),
    )).run()

    rows = {r["compound_id"]: r for r in csv.DictReader(out.open())}
    # TIED: poses 1 and 3 both score -8.0 -- pose 1 must win.
    assert rows["TIED"]["representative_pose"] == "1"


def test_pose_level_output_preserves_every_analysed_pose(tmp_path):
    interactions_csv, summary_csv = _write_multipose_dataset(tmp_path, _MULTIPOSE)
    final = tmp_path / "final_ranking.csv"
    pose_level = tmp_path / "pose_level_ranking.csv"
    RankEngine(RankConfig(
        interactions_csv=interactions_csv, summary_csv=summary_csv,
        final_ranking_csv=final, pose_level_ranking_csv=pose_level, spec=_spec(),
    )).run()

    pose_rows = list(csv.DictReader(pose_level.open()))
    keys = {(r["compound_id"], int(r["representative_pose"])) for r in pose_rows}
    expected = {
        (ident, pose) for ident, poses in _MULTIPOSE.items() for pose, *_ in poses
    }
    assert keys == expected, "pose-level output must contain every analysed pose, none discarded"
    # Never mixed into the compound-reduced file's row count.
    final_rows = list(csv.DictReader(final.open()))
    assert len(final_rows) == 3
    assert len(pose_rows) == 6


def test_pose_level_output_not_written_when_not_requested(tmp_path):
    interactions_csv, summary_csv = _write_multipose_dataset(tmp_path, _MULTIPOSE)
    out = tmp_path / "final_ranking.csv"
    RankEngine(RankConfig(
        interactions_csv=interactions_csv, summary_csv=summary_csv,
        final_ranking_csv=out, spec=_spec(),
    )).run()
    assert not (tmp_path / "pose_level_ranking.csv").exists()
    csv_names = {p.name for p in tmp_path.glob("*.csv")}
    assert csv_names == {"interactions.csv", "interactions.summary.csv", "final_ranking.csv"}


def test_reduction_does_not_mutate_per_pose_scores(tmp_path):
    interactions_csv, summary_csv = _write_multipose_dataset(tmp_path, _MULTIPOSE)
    rows, _skipped = reconstruct_ranking_rows(
        interactions_csv, summary_csv, primary_metric="docking_score",
    )
    original_scores = {(r.compound_id, r.representative_pose): r.docking_score.value for r in rows}

    reduced = reduce_to_representative(rows, "docking_score", interactions_csv)

    # Every row object in `reduced` is one of the ORIGINAL row objects
    # (identity, not a rebuild) -- reduction selects, it never recomputes.
    reduced_ids = {id(r) for r in reduced}
    original_ids = {id(r) for r in rows}
    assert reduced_ids.issubset(original_ids)

    for row in reduced:
        assert row.docking_score.value == original_scores[(row.compound_id, row.representative_pose)]


def test_reduction_never_duplicates_a_compound(tmp_path):
    interactions_csv, summary_csv = _write_multipose_dataset(tmp_path, _MULTIPOSE)
    rows, _skipped = reconstruct_ranking_rows(
        interactions_csv, summary_csv, primary_metric="docking_score",
    )
    reduced = reduce_to_representative(rows, "docking_score", interactions_csv)
    compound_ids = [r.compound_id for r in reduced]
    assert len(compound_ids) == len(set(compound_ids)) == 3


def test_reduction_logs_when_it_fires(tmp_path, caplog):
    interactions_csv, summary_csv = _write_multipose_dataset(tmp_path, _MULTIPOSE)
    out = tmp_path / "final_ranking.csv"
    with caplog.at_level(logging.INFO, logger="dock2md.rank_engine"):
        RankEngine(RankConfig(
            interactions_csv=interactions_csv, summary_csv=summary_csv,
            final_ranking_csv=out, spec=_spec(),
        )).run()
    assert any("Pose redundancy reduction" in r.message for r in caplog.records)
    assert any("6 pose-level row(s)" in r.message and "3 compound row(s)" in r.message
               for r in caplog.records)


def test_reduction_does_not_log_when_already_one_pose_each(tmp_path, caplog):
    single_pose_only = {"SINGLE": _MULTIPOSE["SINGLE"]}
    interactions_csv, summary_csv = _write_multipose_dataset(tmp_path, single_pose_only)
    out = tmp_path / "final_ranking.csv"
    with caplog.at_level(logging.INFO, logger="dock2md.rank_engine"):
        RankEngine(RankConfig(
            interactions_csv=interactions_csv, summary_csv=summary_csv,
            final_ranking_csv=out, spec=_spec(),
        )).run()
    assert not any("Pose redundancy reduction" in r.message for r in caplog.records)


def test_interaction_derived_metric_cannot_select_pose_via_reduce_to_representative(tmp_path):
    interactions_csv, summary_csv = _write_multipose_dataset(tmp_path, _MULTIPOSE)
    rows, _skipped = reconstruct_ranking_rows(
        interactions_csv, summary_csv, primary_metric="docking_score",
    )
    with pytest.raises(RankingError, match="cannot select a representative pose"):
        reduce_to_representative(rows, "fingerprint_similarity", interactions_csv)


def test_interaction_derived_primary_metric_rejected_at_config_load(tmp_path):
    interactions_csv, _summary_csv = _write_multipose_dataset(tmp_path, _MULTIPOSE)
    ranking_dict = {
        "strategy": "single",
        "metrics": {"fingerprint_similarity": {"reference_compound": {"pose": "reference/x.pdb"}}},
        "primary_metric": "fingerprint_similarity",
    }
    with pytest.raises(WorkflowConfigError, match="interaction-derived"):
        load_rank_config(
            interactions_csv=interactions_csv,
            final_ranking_csv=tmp_path / "final_ranking.csv",
            ranking_dict=ranking_dict, engine="vina",
        )


def test_pose_and_compound_identifiers_traceable_in_both_views(tmp_path):
    interactions_csv, summary_csv = _write_multipose_dataset(tmp_path, _MULTIPOSE)
    final = tmp_path / "final_ranking.csv"
    pose_level = tmp_path / "pose_level_ranking.csv"
    RankEngine(RankConfig(
        interactions_csv=interactions_csv, summary_csv=summary_csv,
        final_ranking_csv=final, pose_level_ranking_csv=pose_level, spec=_spec(),
    )).run()

    final_rows = {r["compound_id"]: r for r in csv.DictReader(final.open())}
    pose_rows = list(csv.DictReader(pose_level.open()))

    # final_ranking's representative_pose must correspond to a real row
    # that actually exists in the pose-level view, with a matching score.
    for compound_id, frow in final_rows.items():
        match = [
            r for r in pose_rows
            if r["compound_id"] == compound_id and r["representative_pose"] == frow["representative_pose"]
        ]
        assert len(match) == 1
        assert match[0]["docking_score"] == frow["docking_score"]


def test_pose_level_ranking_csv_threaded_through_load_rank_config(tmp_path):
    interactions_csv, _summary_csv = _write_multipose_dataset(tmp_path, _MULTIPOSE)
    ranking_dict = {"strategy": "single", "metrics": ["docking_score"], "primary_metric": "docking_score"}
    config, _warnings = load_rank_config(
        interactions_csv=interactions_csv,
        final_ranking_csv=tmp_path / "final_ranking.csv",
        pose_level_ranking_csv=tmp_path / "pose_level.csv",
        ranking_dict=ranking_dict, engine="vina",
    )
    assert config.pose_level_ranking_csv == tmp_path / "pose_level.csv"


def test_reduce_to_representative_ignores_unused_score_record_fields():
    """
    Mutation-style guard: `_as_score_record`'s placeholder `docking_file`/
    `score_source` must never influence which pose wins. Two records
    identical except for those fields (and pose/score) must still pick
    the better score.
    """
    good = DockingScoreRecord(
        identifier="X", docking_file=Path("/nonexistent/a"), pose=1,
        score=DockingScore(engine=_ENGINE, name=_SCORE_NAME, value=-9.0,
                           direction=ScoreDirection.LOWER_IS_BETTER, units=_UNITS),
        score_source="pdbqt",
    )
    worse = DockingScoreRecord(
        identifier="X", docking_file=Path("/nonexistent/b"), pose=2,
        score=DockingScore(engine=_ENGINE, name=_SCORE_NAME, value=-5.0,
                           direction=ScoreDirection.LOWER_IS_BETTER, units=_UNITS),
        score_source="csv",
    )
    from dock2md.ranking import select_representative_record
    winner = select_representative_record([worse, good], "docking_score")
    assert winner.pose == 1


# Experiment A/B's canonical `interactions.csv` is pose-1-only (verified: the
# pose column has exactly one distinct value). Deliberately NOT alphabetical
# insertion order -- "MID"/"FIRST"/"LAST" -- so a reordering side-effect of
# grouping by compound_id (e.g. an accidental dict-of-sets, or a sort by
# compound_id introduced somewhere in the reduction path) would be caught by
# ordering, not just by content.
_SINGLE_POSE_ONLY = {
    "MID": [(1, -7.5, 28, [("A", "TYR", 130, "hydrophobic")])],
    "FIRST": [(1, -9.2, 22, [("A", "ASP", 189, "hydrogen_bond")])],
    "LAST": [(1, -6.1, 35, [("A", "PHE", 275, "hydrophobic"), ("A", "GLU", 41, "hydrogen_bond")])],
}


def test_single_pose_input_is_byte_identical_before_and_after_dd186(tmp_path):
    """
    Experiment A (frozen Geometry design) and Experiment B both rank
    Validation's canonical, pose-1-only `interactions.csv` via `dock2md
    rank`. For that input, DD-186's reduction must be a true no-op: every
    compound's one-record cohort has nothing to choose between, so
    `reduce_to_representative` must return the exact same rows, in the
    exact same order, that the pre-DD-186 code path (`rank_compounds`
    called directly on `reconstruct_ranking_rows`' unreduced output) would
    have ranked. Proven byte-for-byte, not just "equivalent content" --
    identical bytes is what lets a checksum or diff over a frozen
    experiment's output stay silent.

    If this ever fails, STOP and report rather than relaxing it to an
    "equivalent" comparison -- that would mean DD-186 reaches further than
    the contract fix it claims to be.
    """
    interactions_csv, summary_csv = _write_multipose_dataset(tmp_path, _SINGLE_POSE_ONLY)
    spec = _spec()

    # "After": the real, current RankEngine (DD-186's reduction path).
    out_after = tmp_path / "final_ranking_after.csv"
    RankEngine(RankConfig(
        interactions_csv=interactions_csv, summary_csv=summary_csv,
        final_ranking_csv=out_after, spec=spec,
    )).run()

    # "Before": the exact pre-DD-186 code path -- rank_compounds called
    # directly on reconstruct_ranking_rows' unreduced rows, with no
    # reduce_to_representative step at all.
    rows, skipped = reconstruct_ranking_rows(
        interactions_csv, summary_csv, primary_metric=spec.primary_metric,
    )
    assert skipped == []
    ranked_before = rank_compounds(rows, spec)
    out_before = tmp_path / "final_ranking_before.csv"
    write_final_ranking_csv(ranked_before, [], spec, out_before)

    assert out_after.read_bytes() == out_before.read_bytes()


def test_mixed_score_directions_rejected_before_representative_selection(tmp_path):
    rows = [
        CompoundRankingRow(
            compound_id="MIXED", representative_pose=1, representative_pose_primary_metric="docking_score", docking_engine="vina", docking_score=DockingScore(
                engine="vina", name="vina_affinity", value=-9.0,
                direction=ScoreDirection.LOWER_IS_BETTER, units="kcal/mol"),
            heavy_atom_count=20, raw_scores={}, query_fingerprint=None, interaction_eligibility_pass=True,
        ),
        CompoundRankingRow(
            compound_id="MIXED", representative_pose=2, representative_pose_primary_metric="docking_score", docking_engine="gnina", docking_score=DockingScore(
                engine="gnina", name="cnnscore", value=0.8,
                direction=ScoreDirection.HIGHER_IS_BETTER, units=None),
            heavy_atom_count=20, raw_scores={}, query_fingerprint=None, interaction_eligibility_pass=True,
        ),
    ]
    with pytest.raises(RankingError, match="mixed score directions"):
        reduce_to_representative(rows, "docking_score", tmp_path / "scores.csv")
