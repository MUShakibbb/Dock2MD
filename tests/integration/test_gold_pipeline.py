"""
Integration tests for the GOLD engine end-to-end through Dock2MD's
real pipeline: discovery -> ranking -> reconstruction -> real PLIP ->
fingerprints -> score selection -- using a GOLD-shaped fixture built
from two already-real, already-committed pieces of data (real bond
orders from cid3152_ligand.sdf, real receptor-pocket coordinates from
the MD5-verified expected_complex.pdb, real Gold.PLP.Fitness values
from the actual GOLD 5.3.0 self-run) rather than a real committed
gold_soln_*.sdf (CCDC-licensed tool output, cannot be committed
verbatim -- see conftest.py's gold_cid3152_docking fixture docstring
for the full provenance and its one stated simplification).

Closes the release-readiness-audit finding that GOLD (DD-096) was the
only one of seven docking engines with no integration-level pipeline
test, unlike rDock/Smina/GNINA/Glide/AutoDock4 which each have one.
"""

from __future__ import annotations

import csv
import subprocess
import sys

import pytest

from dock2md.docking_engine_adapter import GoldEngineAdapter
from dock2md.engine import BuildEngine
from dock2md.interactions_engine import InteractionsEngine
from dock2md.score_selection import select_records
from dock2md.utils import BuildConfig, BuildMode, InteractionsConfig


def test_gold_reconstruction_top_rank_is_real_best_fitness(cid3152_receptor, gold_cid3152_docking):
    """Real rank order: [1, 4, 6, 2, 8, 7, 9, 10, 5, 3] by descending
    Gold.PLP.Fitness -- pose 1 must be solution 1 (fitness 38.8441),
    never raw file/solution order."""

    config = BuildConfig(
        receptor=cid3152_receptor, docking=gold_cid3152_docking,
        poses="1", mode=BuildMode.MD, engine="gold",
    )
    complex_obj = BuildEngine(config).reconstruct(1)

    assert complex_obj.docking_pose.score.value == pytest.approx(38.8441)
    assert complex_obj.docking_pose.score.direction.value == "higher_is_better"
    assert complex_obj.docking_pose.chemistry is not None  # GOLD provides native chemistry
    assert complex_obj.mode == "md"


def test_gold_reconstruction_ranked_not_raw_order(cid3152_receptor, gold_cid3152_docking):
    """Pose 2 must be solution 4 (real 2nd-best fitness, 37.4832), not raw solution 2 (37.2270)."""

    config = BuildConfig(
        receptor=cid3152_receptor, docking=gold_cid3152_docking,
        poses="2", mode=BuildMode.MD, engine="gold",
    )
    complex_obj = BuildEngine(config).reconstruct(2)
    assert complex_obj.docking_pose.score.value == pytest.approx(37.4832)


def test_gold_real_plip_interactions(cid3152_receptor, gold_cid3152_docking, tmp_path):
    config = InteractionsConfig(
        receptor=cid3152_receptor, docking=gold_cid3152_docking,
        csv_output=tmp_path / "interactions.csv",
        poses="1-3", mode=BuildMode.MD, engine="gold",
    )
    InteractionsEngine(config).run()

    summary_lines = (tmp_path / "interactions.summary.csv").read_text().splitlines()
    assert len(summary_lines) == 4  # header + 3 poses
    assert all(",ok," in line for line in summary_lines[1:])

    interactions = (tmp_path / "interactions.csv").read_text()
    assert ",gold," in interactions
    assert "higher_is_better" in interactions


def test_gold_raw_scores_in_audit_csv(cid3152_receptor, gold_cid3152_docking, tmp_path):
    config = InteractionsConfig(
        receptor=cid3152_receptor, docking=gold_cid3152_docking,
        csv_output=tmp_path / "interactions.csv",
        poses="1-3", mode=BuildMode.MD, engine="gold",
        scores_output=tmp_path / "docking_scores.csv",
    )
    InteractionsEngine(config).run()

    audit = (tmp_path / "docking_scores.csv").read_text()
    assert "raw_scores" in audit
    assert "PLP.PLP" in audit


def test_gold_score_selection_matches_real_scan(gold_cid3152_docking):
    adapter = GoldEngineAdapter()
    units = adapter.discover(gold_cid3152_docking)
    records, failures = adapter.scan_scores(units)
    assert failures == []
    assert len(records) == 10

    selections = select_records(records, selection_unit="pose", top_n=3)
    selected_poses = {s.record.pose for s in selections if s.selected}
    assert selected_poses == {1, 2, 3}  # ranks 1-3, higher_is_better


def test_gold_fingerprint_generation(cid3152_receptor, gold_cid3152_docking, tmp_path):
    from dock2md.fingerprint import FeaturePolicy
    from dock2md.fingerprint_dataset import build_fingerprints

    config = InteractionsConfig(
        receptor=cid3152_receptor, docking=gold_cid3152_docking,
        csv_output=tmp_path / "interactions.csv",
        poses="1", mode=BuildMode.MD, engine="gold",
    )
    InteractionsEngine(config).run()

    with (tmp_path / "interactions.csv").open(newline="", encoding="utf-8") as f:
        interaction_rows = list(csv.DictReader(f))
    with (tmp_path / "interactions.summary.csv").open(newline="", encoding="utf-8") as f:
        summary_rows = list(csv.DictReader(f))

    fingerprints, failed = build_fingerprints(
        interaction_rows, summary_rows, feature_policy=FeaturePolicy.default(),
    )
    assert failed == []
    assert len(fingerprints) == 1

    fp = fingerprints[0]
    assert fp.docking_engine == "gold"
    assert fp.score_value == pytest.approx(38.8441)
    assert fp.score_direction == "higher_is_better"
    assert fp.chemistry_basis != "reference_chemistry"  # GOLD's own native chemistry, no reference needed
    assert len(fp.features) > 0


def test_cli_engine_gold(cid3152_receptor, gold_cid3152_docking, tmp_path):
    output = tmp_path / "interactions.csv"
    result = subprocess.run(
        [
            sys.executable, "-m", "dock2md", "interactions",
            "-r", str(cid3152_receptor), "-d", str(gold_cid3152_docking),
            "--pose", "1", "--engine", "gold",
            "-o", str(output),
        ],
        capture_output=True, text=True, timeout=120,
    )
    assert result.returncode == 0, result.stderr
    assert ",gold," in output.read_text()


def test_cli_dock_rejects_gold(cid3152_receptor, gold_cid3152_docking, tmp_path):
    """GOLD is read-only (SUPPORTED_ENGINES, never EXECUTION_ENGINES) --
    `run`/`dock` must refuse it, same boundary as Glide."""

    result = subprocess.run(
        [
            sys.executable, "-m", "dock2md", "run",
            "-r", str(cid3152_receptor), "-l", str(cid3152_receptor),
            "--engine", "gold", "-o", str(tmp_path),
        ],
        capture_output=True, text=True, timeout=60,
    )
    assert result.returncode != 0
