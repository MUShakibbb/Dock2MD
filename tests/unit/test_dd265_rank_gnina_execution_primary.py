"""
DD-265 (Colab F-21 GNINA follow-up): `dock2md rank` wrote
`gnina_execution_primary_score` (now `execution_primary_score`, DD-293) empty on every GNINA row of
final_ranking.csv, because rebuilding ranking rows from disk never set
the field that `run`/`interactions` set from `--gnina-score`. The
persisted `score_name` of a GNINA score is that primary score.
"""

from __future__ import annotations

import csv
from pathlib import Path

import pytest

from dock2md.interaction_dataset import InteractionRecord, ProcessingSummaryRecord
from dock2md.rank_engine import RankConfig, RankEngine, reconstruct_ranking_rows
from dock2md.ranking import RankingSpec


def _dataset(tmp_path: Path, engine: str, score_name: str, direction: str, values):
    interactions_csv = tmp_path / "interactions.csv"
    summary_csv = tmp_path / "interactions.summary.csv"
    with interactions_csv.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=InteractionRecord.FIELDNAMES)
        w.writeheader()
        for i, value in enumerate(values):
            w.writerow(InteractionRecord(
                identifier=f"L{i}", pose=1,
                docking_engine=engine, score_name=score_name, score_value=value,
                score_direction=direction, score_units=None,
                protein_chain="A", protein_resname="ASP", protein_resnum=189,
                ligand_chain="Z", ligand_resname="LIG", ligand_resnum=1,
                interaction_type="hydrogen_bond", protein_atom_ids="1", ligand_atom_ids="2",
                distance=3.0, angle=None, chemistry_basis="reference_chemistry",
                ligand_source="ligand_colocated",
            ).to_row())
    with summary_csv.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=ProcessingSummaryRecord.FIELDNAMES)
        w.writeheader()
        for i, value in enumerate(values):
            w.writerow(ProcessingSummaryRecord(
                identifier=f"L{i}", pose=1, cid=None, ligand_source="ligand_colocated",
                status="ok", interaction_count=1, chemistry_basis="reference_chemistry",
                heavy_atom_count=20, docking_engine=engine, score_name=score_name,
                score_value=value, score_direction=direction, score_units=None,
            ).to_row())
    return interactions_csv, summary_csv


@pytest.mark.parametrize("score_name, direction", [
    ("CNNscore", "higher_is_better"),
    ("minimizedAffinity", "lower_is_better"),
])
def test_rank_carries_gnina_execution_primary_score(tmp_path, score_name, direction):
    interactions_csv, summary_csv = _dataset(tmp_path, "gnina", score_name, direction, [0.9, 0.4])

    rows, _ = reconstruct_ranking_rows(interactions_csv, summary_csv, primary_metric="docking_score")
    assert {r.execution_primary for r in rows} == {score_name}

    out = tmp_path / "final_ranking.csv"
    RankEngine(RankConfig(
        interactions_csv=interactions_csv, summary_csv=summary_csv, final_ranking_csv=out,
        spec=RankingSpec(strategy="single", metrics=("docking_score",), primary_metric="docking_score"),
    )).run()
    with out.open(newline="") as fh:
        written = [row["execution_primary_score"] for row in csv.DictReader(fh)]
    assert written == [score_name, score_name]


def test_rank_fills_it_for_other_engines_too(tmp_path):
    """
    Superseded by DD-293: this test used to assert `None` for vina, pinning
    the engine gate that left the column blank on every non-GNINA run. The
    column is now engine-neutral; the full engine x path matrix is in
    test_dd293_execution_primary_all_engines.py.
    """
    interactions_csv, summary_csv = _dataset(tmp_path, "vina", "vina_affinity", "lower_is_better", [-9.0])

    rows, _ = reconstruct_ranking_rows(interactions_csv, summary_csv, primary_metric="docking_score")
    assert rows[0].execution_primary == "vina_affinity"
