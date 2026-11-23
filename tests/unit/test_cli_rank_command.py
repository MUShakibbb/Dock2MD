"""
Unit tests for the `dock2md rank` CLI wiring: the real argparse parser
and the real `_run_rank` method resolve a ranking spec (inline flags or
--config) through the shared parser and hand a correct `RankConfig` to
`RankEngine`. `RankEngine` is monkeypatched to capture the config rather
than read any real interaction files.
"""

from __future__ import annotations

import csv
from pathlib import Path

import pytest

import dock2md.cli as cli_module
from dock2md.cli import CLI
from dock2md.interaction_dataset import InteractionRecord, ProcessingSummaryRecord
from dock2md.ranking import METRIC_CNN_SCORE


class _FakeRankEngine:
    captured: list = []

    def __init__(self, config):
        self.config = config
        _FakeRankEngine.captured.append(config)

    def run(self):
        pass


def _patch(monkeypatch):
    _FakeRankEngine.captured = []
    monkeypatch.setattr(cli_module, "RankEngine", _FakeRankEngine)
    return _FakeRankEngine


def _parse_rank(args):
    return CLI().parser.parse_args(["rank"] + args)


def test_rank_is_registered():
    args = _parse_rank(["--interactions", "i.csv", "-o", "r.csv",
                        "--strategy", "single", "--metric", "docking_score"])
    assert args.command == "rank"


def test_inline_flags_build_shared_spec(monkeypatch, tmp_path):
    fake = _patch(monkeypatch)
    args = _parse_rank([
        "--interactions", str(tmp_path / "i.csv"), "-o", str(tmp_path / "r.csv"),
        "--strategy", "rank_sum",
        "--metric", "docking_score", "--metric", "docking_score_per_heavy_atom",
        "--primary-metric", "docking_score",
    ])
    CLI()._run_rank(args)
    config = fake.captured[0]
    assert config.spec.strategy == "rank_sum"
    assert set(config.spec.metrics) == {"docking_score", "docking_score_per_heavy_atom"}
    assert config.spec.primary_metric == "docking_score"
    assert config.interactions_csv == tmp_path / "i.csv"
    assert config.final_ranking_csv == tmp_path / "r.csv"


def test_config_path_supplies_spec_and_paths(monkeypatch, tmp_path):
    fake = _patch(monkeypatch)
    cfg = tmp_path / "rank.yaml"
    cfg.write_text(
        "interactions_csv: {i}\n"
        "final_ranking_csv: {o}\n"
        "engine: vina\n"
        "ranking:\n"
        "  strategy: single\n"
        "  metrics: {{docking_score: {{}}}}\n"
        "  primary_metric: docking_score\n".format(
            i=tmp_path / "i.csv", o=tmp_path / "r.csv"
        )
    )
    args = _parse_rank(["--config", str(cfg)])
    CLI()._run_rank(args)
    config = fake.captured[0]
    assert config.spec.strategy == "single"
    assert config.interactions_csv == tmp_path / "i.csv"
    assert config.final_ranking_csv == tmp_path / "r.csv"


def test_missing_spec_errors(monkeypatch, tmp_path):
    _patch(monkeypatch)
    args = _parse_rank(["--interactions", str(tmp_path / "i.csv"), "-o", str(tmp_path / "r.csv")])
    with pytest.raises(SystemExit):
        CLI()._run_rank(args)


def test_metric_without_strategy_errors(monkeypatch, tmp_path):
    _patch(monkeypatch)
    args = _parse_rank(["--interactions", str(tmp_path / "i.csv"), "-o", str(tmp_path / "r.csv"),
                        "--metric", "docking_score"])
    with pytest.raises(SystemExit):
        CLI()._run_rank(args)


# ---------------------------------------------------------------------------
# `rank --engine` takes the read-side SUPPORTED_ENGINES, like
# `interactions`, so Glide/GOLD output that `interactions` accepted can be
# ranked. The end-to-end tests run the REAL RankEngine on a small persisted
# dataset (no fake engine).
# ---------------------------------------------------------------------------

# engine -> (score_name, direction, units, {identifier: score}) as the real
# glide_parser / gold_parser emit them. GOLD fitness is higher-is-better, so
# a correct ranking must come from the persisted score_direction column.
_READ_ONLY_ENGINE_DATA = {
    "glide": ("r_i_docking_score", "lower_is_better", "kcal/mol",
              {"LIG_A": -9.1, "LIG_B": -6.4, "LIG_C": -7.7}),
    "gold": ("PLP", "higher_is_better", None,
             {"LIG_A": 81.2, "LIG_B": 55.0, "LIG_C": 64.9}),
}


def _write_read_only_engine_dataset(tmp_path, engine):
    score_name, direction, units, scores = _READ_ONLY_ENGINE_DATA[engine]
    interactions_csv = tmp_path / "interactions.csv"
    summary_csv = tmp_path / "interactions.summary.csv"
    provenance = dict(docking_engine=engine, score_name=score_name,
                      score_direction=direction, score_units=units)
    with interactions_csv.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=InteractionRecord.FIELDNAMES)
        w.writeheader()
        for resnum, (ident, value) in enumerate(scores.items(), start=100):
            w.writerow(InteractionRecord(
                identifier=ident, pose=1, score_value=value, **provenance,
                protein_chain="A", protein_resname="ASP", protein_resnum=resnum,
                ligand_chain="Z", ligand_resname="LIG", ligand_resnum=1,
                interaction_type="hydrogen_bond", protein_atom_ids="1",
                ligand_atom_ids="2", distance=3.0, angle=None,
                chemistry_basis="reference_chemistry", ligand_source="explicit_ligand",
            ).to_row())
    with summary_csv.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=ProcessingSummaryRecord.FIELDNAMES)
        w.writeheader()
        for ident, value in scores.items():
            w.writerow(ProcessingSummaryRecord(
                identifier=ident, pose=1, cid=None, ligand_source="explicit_ligand",
                status="ok", interaction_count=1, chemistry_basis="reference_chemistry",
                heavy_atom_count=25, score_value=value, **provenance,
            ).to_row())
    return interactions_csv, summary_csv


@pytest.mark.parametrize("engine", ["glide", "gold"])
def test_rank_parser_accepts_read_only_engine(engine):
    args = _parse_rank(["--interactions", "i.csv", "-o", "r.csv",
                        "--strategy", "single", "--metric", "docking_score",
                        "--engine", engine])
    assert args.engine == engine


@pytest.mark.parametrize("engine", ["glide", "gold"])
def test_rank_ranks_read_only_engine_output_end_to_end(tmp_path, engine):
    interactions_csv, summary_csv = _write_read_only_engine_dataset(tmp_path, engine)
    output = tmp_path / "final_ranking.csv"
    args = _parse_rank([
        "--interactions", str(interactions_csv), "--summary", str(summary_csv),
        "-o", str(output), "--strategy", "single", "--metric", "docking_score",
        "--engine", engine, "--quiet",
    ])
    assert CLI()._run_rank(args) == 0
    with output.open(newline="") as fh:
        rows = list(csv.DictReader(fh))
    # Glide: most negative first; GOLD: highest fitness first.
    assert [r["compound_id"] for r in rows] == ["LIG_A", "LIG_C", "LIG_B"]
    assert {r["docking_engine"] for r in rows} == {engine}


@pytest.mark.parametrize("engine", ["glide", "gold"])
def test_gnina_only_metric_still_refused_for_read_only_engine(monkeypatch, tmp_path, engine):
    _patch(monkeypatch)
    args = _parse_rank(["--interactions", str(tmp_path / "i.csv"), "-o", str(tmp_path / "r.csv"),
                        "--strategy", "single", "--metric", METRIC_CNN_SCORE,
                        "--engine", engine])
    with pytest.raises(SystemExit):
        CLI()._run_rank(args)
