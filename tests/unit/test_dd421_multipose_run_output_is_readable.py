"""
DD-421: `fingerprint`, `rank` and `export-dataset` read a `run` made with
`interactions.poses_per_compound > 1`.

Such a run writes every analysed pose's interaction rows but one summary row,
for the representative pose (DD-134). The shared reader refused the other
poses' rows as orphans, so all three commands failed on the run's own output.
Compound-level readers now use the representative pose alone, as `run` ranks
it; `export-dataset` writes every analysed pose, marking the representative.
"""

from __future__ import annotations

import csv
import json
import logging
import shutil
from pathlib import Path

import pytest

from dock2md.exceptions import FingerprintDatasetError
from dock2md.fingerprint_dataset import build_fingerprints, read_interaction_rows, read_summary_rows
from dock2md.interaction_dataset import InteractionDatasetWriter, InteractionRecord, ProcessingSummaryRecord
from dock2md.model_dataset import export_model_dataset
from dock2md.rank_engine import reconstruct_ranking_rows

SCORES = {1: -9.5, 2: -9.1, 3: -8.7}


def _record(identifier, pose, resnum, interaction_type="hydrophobic"):
    return InteractionRecord(
        identifier=identifier, pose=pose,
        docking_engine="vina", score_name="vina_affinity", score_value=SCORES[pose],
        score_direction="lower_is_better", score_units="kcal/mol",
        protein_chain="A", protein_resname="TRP", protein_resnum=resnum,
        ligand_chain="L", ligand_resname="LIG", ligand_resnum=1,
        interaction_type=interaction_type, protein_atom_ids="12", ligand_atom_ids="900",
        distance=3.6, angle=None, details="", chemistry_basis="test", ligand_source="test",
        ligand_coords=(float(resnum), 0.0, 0.0), protein_coords=(resnum + 3.5, 0.0, 0.0),
        ligand_feature="hydrophobic",
    )


def _summary(identifier, count, status="ok", pose=1):
    scored = status == "ok"
    return ProcessingSummaryRecord(
        identifier=identifier, pose=pose, cid=None, ligand_source="test",
        status=status, interaction_count=count, chemistry_basis="test",
        docking_engine="vina" if scored else None, score_name="vina_affinity" if scored else None,
        score_value=SCORES[pose] if scored else None,
        score_direction="lower_is_better" if scored else None, score_units="kcal/mol" if scored else None,
    )


def _multipose_run(tmp_path, *, bad_pose_3=False):
    """Two compounds, three poses each, written as `run` writes them: one summary row per compound."""

    path = tmp_path / "dock" / "interactions.csv"
    path.parent.mkdir()
    with InteractionDatasetWriter(path) as writer:
        for identifier in ("C1", "C2"):
            # pose 1: two contacts; pose 2: one; pose 3: three
            writer.write_records([_record(identifier, 1, r) for r in (80, 81)])
            writer.write_records([_record(identifier, 2, 82)])
            writer.write_records([_record(identifier, 3, r) for r in (83, 84, 85)])
            writer.write_summary(_summary(identifier, 2))
    if bad_pose_3:
        rows = list(csv.DictReader(path.open()))
        rows[-1]["interaction_type"] = "not_a_type"
        with path.open("w", newline="") as handle:
            out = csv.DictWriter(handle, fieldnames=list(rows[0]))
            out.writeheader()
            out.writerows(rows)
    return path


def _read(path):
    return read_interaction_rows(path), read_summary_rows(InteractionDatasetWriter.derive_summary_path(path))


def test_compound_level_readers_get_the_representative_pose_only(tmp_path, caplog):
    with caplog.at_level(logging.INFO, logger="dock2md.fingerprint_dataset"):
        fingerprints, failed = build_fingerprints(*_read(_multipose_run(tmp_path)))
    assert [(fp.identifier, fp.pose) for fp in fingerprints] == [("C1", 1), ("C2", 1)]
    assert failed == []
    assert any("4 other analysed pose(s) of 2 compound(s)" in r.getMessage() for r in caplog.records)


def test_pose_level_returns_every_analysed_pose_with_its_own_score(tmp_path):
    fingerprints, _ = build_fingerprints(*_read(_multipose_run(tmp_path)), pose_level=True)
    by_key = {(fp.identifier, fp.pose): fp for fp in fingerprints}
    assert sorted(by_key) == [(c, p) for c in ("C1", "C2") for p in (1, 2, 3)]
    assert {p: by_key[("C1", p)].score_value for p in (1, 2, 3)} == SCORES
    assert len(by_key[("C1", 3)].features) == 3


def test_rows_of_another_pose_are_validated_even_when_left_out(tmp_path):
    with pytest.raises(FingerprintDatasetError, match="not_a_type"):
        build_fingerprints(*_read(_multipose_run(tmp_path, bad_pose_3=True)))


def test_rows_under_an_identifier_with_no_summary_row_are_still_refused(tmp_path):
    interactions, summaries = _read(_multipose_run(tmp_path))
    summaries = [row for row in summaries if row["identifier"] != "C2"]
    with pytest.raises(FingerprintDatasetError, match="'C2' pose 1, but no matching entry"):
        build_fingerprints(interactions, summaries, pose_level=True)


def test_rows_under_a_failed_compound_are_still_refused(tmp_path):
    interactions, summaries = _read(_multipose_run(tmp_path))
    for row in summaries:
        if row["identifier"] == "C2":
            row.update(status="failed", interaction_count="0", docking_engine="", score_name="",
                       score_value="", score_direction="", score_units="")
    with pytest.raises(FingerprintDatasetError, match="identifier 'C2' pose 2, but no matching entry"):
        build_fingerprints(interactions, summaries, pose_level=True)


def test_rank_ranks_one_row_per_compound_from_the_representative(tmp_path):
    path = _multipose_run(tmp_path)
    rows, skipped = reconstruct_ranking_rows(
        path, InteractionDatasetWriter.derive_summary_path(path), primary_metric="docking_score",
    )
    assert [(r.compound_id, r.representative_pose) for r in rows] == [("C1", 1), ("C2", 1)]
    assert skipped == []


def test_export_writes_a_row_per_analysed_pose_marking_the_representative(tmp_path):
    export_model_dataset(_multipose_run(tmp_path), tmp_path / "out")
    rows = list(csv.DictReader((tmp_path / "out" / "compounds.csv").open()))
    got = [(r["identifier"], r["pose"], r["representative"], r["interaction_count"], r["score_value"]) for r in rows]
    assert got == [
        (c, str(p), "1" if p == 1 else "0", str({1: 2, 2: 1, 3: 3}[p]), str(SCORES[p]))
        for c in ("C1", "C2") for p in (1, 2, 3)
    ]
    matrix = list(csv.DictReader((tmp_path / "out" / "features_binary.csv").open()))
    assert [(r["identifier"], r["pose"]) for r in matrix] == [(c, str(p)) for c in ("C1", "C2") for p in (1, 2, 3)]
    assert "`representative = 1` marks the pose" in (tmp_path / "out" / "DATASET_CARD.md").read_text()


FIXTURE = Path(__file__).resolve().parents[1] / "fixtures" / "dd421_multipose_run"


def test_rank_rebuilds_the_real_runs_own_ranking_byte_for_byte(tmp_path, monkeypatch):
    # A real `run` with poses_per_compound 3 wrote final_ranking.csv from memory;
    # `rank` must rebuild it from the files it left, not merely run.
    import sys

    from dock2md.cli import CLI

    run_dir = tmp_path / "run"
    shutil.copytree(FIXTURE, run_dir)
    out = tmp_path / "rank.csv"
    monkeypatch.setattr(sys, "argv", [
        "dock2md", "rank", "--interactions", str(run_dir / "interactions.csv"), "-o", str(out),
        "--strategy", "single", "--primary-metric", "docking_score", "--metric", "docking_score",
    ])
    assert CLI().run() == 0
    assert out.read_bytes() == (FIXTURE / "final_ranking.csv").read_bytes()


def test_compounds_without_a_pose_1_are_named_not_silently_left_out_of_the_pharmacophore(tmp_path, caplog):
    # DD-423: C2's representative (and only analysed pose) is pose 3, as for GNINA
    # ranked by minimizedAffinity; the pharmacophore uses pose 1 (DD-385).
    path = tmp_path / "dock" / "interactions.csv"
    path.parent.mkdir()
    with InteractionDatasetWriter(path) as writer:
        writer.write_records([_record("C1", 1, r) for r in (80, 81, 82)])
        writer.write_summary(_summary("C1", 3))
        writer.write_records([_record("C2", 3, r) for r in (80, 81, 82)])
        writer.write_summary(_summary("C2", 3, pose=3))
    with caplog.at_level(logging.WARNING, logger="dock2md.model_dataset"):
        export_model_dataset(path, tmp_path / "out", pharmacophore=True, pharmacophore_min_support=0.5)
    assert any("1 compound(s) have no pose-1 rows" in r.getMessage() and "C2" in r.getMessage()
               for r in caplog.records)
    manifest = json.loads((tmp_path / "out" / "dataset_manifest.json").read_text())
    assert manifest["pharmacophore_query"]["population"] == 1
    assert manifest["pharmacophore_query"]["population_rule"].endswith(
        "; 1 compound(s) with no pose-1 rows are left out (C2)")
    assert "with no pose-1 rows are left out (C2)" in (tmp_path / "out" / "DATASET_CARD.md").read_text()
