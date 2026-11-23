"""
DD-293: the fixed `final_ranking.csv` column recording the native per-pose
score that governed execution-time pose numbering (DD-050 §8) was named for,
and populated only by, GNINA. Every other engine (vina, smina, autodock4,
rdock, glide, gold) shipped it blank on every row, so a vina file read as
"GNINA was used and scored nothing". The column is now engine-neutral
(`execution_primary_score`) and carries the native score name for every
engine.

This module is also the regression guard for the whole class: no header
column of `final_ranking.csv` may be blank on every row for any supported
engine unless it is on `TRUTHFULLY_CONDITIONAL`, so the next engine-gated
column fails here instead of in a reader's spreadsheet.
"""

from __future__ import annotations

import csv
from pathlib import Path

import pytest
import yaml

from dock2md.analysis_workflow_config import load_existing_docking_config
from dock2md.interaction_dataset import InteractionRecord, ProcessingSummaryRecord
from dock2md.interactions_engine import InteractionsEngine
from dock2md.rank_engine import RankConfig, RankEngine
from dock2md.ranking import RankingSpec
from dock2md.utils import SUPPORTED_ENGINES

COLUMN = "execution_primary_score"

FIXTURES_DIR = Path(__file__).parent.parent / "fixtures"

# The native score each engine's parser actually emits (parser source of
# truth: vina_affinity in docking_scores, minimizedAffinity in smina_parser,
# CNNscore as the gnina default, free_energy_of_binding in autodock4_parser,
# SCORE in rdock_parser; glide/gold take the name from the file, so any
# non-empty name exercises the same code path).
NATIVE_SCORE = {
    "vina": ("vina_affinity", "lower_is_better"),
    "smina": ("minimizedAffinity", "lower_is_better"),
    "gnina": ("CNNscore", "higher_is_better"),
    "autodock4": ("free_energy_of_binding", "lower_is_better"),
    "rdock": ("SCORE", "lower_is_better"),
    "glide": ("docking_score", "lower_is_better"),
    "gold": ("Gold.Goldscore.Fitness", "higher_is_better"),
}

# Columns that are legitimately blank on every row of a clean, all-eligible,
# untied run. Each is blank because there is nothing to say, not because an
# engine was never wired up:
#   interaction_eligibility_failure_reason -- no row failed eligibility
#   tie_break_reason                       -- compound_id never decided an order
TRUTHFULLY_CONDITIONAL = {
    "interaction_eligibility_failure_reason",
    "tie_break_reason",
}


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


def _rank_via_disk(tmp_path: Path, engine: str) -> list[dict]:
    """The `dock2md rank` path: rebuild rows from persisted artifacts."""
    name, direction = NATIVE_SCORE[engine]
    values = [0.9, 0.4] if direction == "higher_is_better" else [-9.0, -7.0]
    interactions_csv, summary_csv = _dataset(tmp_path, engine, name, direction, values)
    out = tmp_path / "final_ranking.csv"
    RankEngine(RankConfig(
        interactions_csv=interactions_csv, summary_csv=summary_csv, final_ranking_csv=out,
        spec=RankingSpec(strategy="single", metrics=("docking_score",), primary_metric="docking_score"),
    )).run()
    with out.open(newline="") as fh:
        return list(csv.DictReader(fh))


def test_native_score_table_covers_every_supported_engine():
    """A new engine must be added to NATIVE_SCORE or the matrix silently skips it."""
    assert set(NATIVE_SCORE) == set(SUPPORTED_ENGINES)


@pytest.mark.parametrize("engine", SUPPORTED_ENGINES)
def test_rank_path_fills_execution_primary_for_every_engine(tmp_path, engine):
    rows = _rank_via_disk(tmp_path, engine)
    assert {r[COLUMN] for r in rows} == {NATIVE_SCORE[engine][0]}


@pytest.mark.parametrize("engine", SUPPORTED_ENGINES)
def test_no_header_column_is_blank_on_every_row(tmp_path, engine):
    rows = _rank_via_disk(tmp_path, engine)
    always_blank = {
        col for col in rows[0]
        if all((r[col] or "") == "" for r in rows)
    }
    assert always_blank <= TRUTHFULLY_CONDITIONAL, (
        f"{engine}: header columns blank on every row: "
        f"{sorted(always_blank - TRUTHFULLY_CONDITIONAL)}"
    )


def test_no_engine_named_column_in_header(tmp_path):
    """The header is one fixed schema for every engine, so no column may carry one engine's name."""
    rows = _rank_via_disk(tmp_path, "vina")
    engine_named = [c for c in rows[0] if any(c.startswith(f"{e}_") for e in SUPPORTED_ENGINES)]
    assert engine_named == []


def test_interactions_path_fills_execution_primary_for_vina(tmp_path):
    """Real reconstruction + real PLIP on the committed vina fixture (no binary needed)."""
    fx = FIXTURES_DIR / "cid3152"
    cfg = tmp_path / "existing_docking.yaml"
    cfg.write_text(yaml.safe_dump({
        "docking": {
            "enabled": True, "receptor": str(fx / "receptor.pdbqt"),
            "path": str(fx / "cid3152_docking.pdbqt"), "ligand": str(fx / "cid3152_ligand.sdf"),
        },
        "pose": "1-3",
        "output": {
            "interactions_csv": str(tmp_path / "interactions.csv"),
            "final_ranking_csv": str(tmp_path / "final_ranking.csv"),
        },
        "ranking": {
            "enabled": True, "strategy": "single",
            "primary_metric": "docking_score", "metrics": {"docking_score": {}},
        },
    }))
    workflow = load_existing_docking_config(cfg)
    InteractionsEngine(workflow.interactions_config, workflow=workflow).run()
    with (tmp_path / "final_ranking.csv").open(newline="") as fh:
        rows = list(csv.DictReader(fh))
    assert [r[COLUMN] for r in rows] == ["vina_affinity"]


def _row(engine: str):
    from dock2md.docking_scores import DockingScore, ScoreDirection
    from dock2md.ranking import CompoundRankingRow

    name, _direction = NATIVE_SCORE[engine]
    return CompoundRankingRow(
        compound_id="L0", representative_pose=1, representative_pose_primary_metric="docking_score",
        docking_engine=engine,
        docking_score=DockingScore(
            engine=engine, name=name, value=-8.0,
            direction=ScoreDirection.LOWER_IS_BETTER, units=None,
        ),
        heavy_atom_count=20, raw_scores=None, query_fingerprint=None,
    )


@pytest.mark.parametrize("engine", SUPPORTED_ENGINES)
def test_resume_checkpoint_round_trips_execution_primary(engine):
    from dock2md.resume import _ranking_row_from_dict, _ranking_row_to_dict

    payload = _ranking_row_to_dict(0, _row(engine))
    assert payload["gnina_execution_primary"] == NATIVE_SCORE[engine][0]
    assert _ranking_row_from_dict(payload).execution_primary == NATIVE_SCORE[engine][0]


@pytest.mark.parametrize("engine", SUPPORTED_ENGINES)
def test_checkpoint_written_by_pre_dd293_code_resumes_with_the_right_name(engine):
    """Old code wrote `null` for every non-GNINA engine; the name is derived, not read back."""
    from dock2md.resume import _ranking_row_from_dict, _ranking_row_to_dict

    payload = _ranking_row_to_dict(0, _row(engine))
    payload["gnina_execution_primary"] = None
    assert _ranking_row_from_dict(payload).execution_primary == NATIVE_SCORE[engine][0]
