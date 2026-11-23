"""
Integration tests for the rDock engine end-to-end through Dock2MD's
real pipeline: reconstruction -> real PLIP -> fingerprints -> score
selection -- using the real PDB 1YET/geldanamycin fixture set (see
conftest.py's rdock_1yet_* fixtures for full provenance).
"""

from __future__ import annotations

from pathlib import Path

import pytest

from dock2md.docking_engine_adapter import RDockEngineAdapter
from dock2md.engine import BuildEngine
from dock2md.interactions_engine import InteractionsEngine
from dock2md.models import ScoreDirection
from dock2md.score_selection import select_records
from dock2md.utils import BuildConfig, BuildMode, InteractionsConfig


def test_reconstruction_uses_native_chemistry_no_external_reference(
    tmp_path, rdock_1yet_docking, rdock_1yet_receptor,
):
    config = BuildConfig(
        receptor=rdock_1yet_receptor, docking=rdock_1yet_docking,
        ligand=None, poses="1", mode=BuildMode.MD, engine="rdock",
    )
    be = BuildEngine(config)
    complex_obj = be.reconstruct(1)

    assert complex_obj.ligand.heavy_atom_count == 40
    assert complex_obj.ligand.total_atom_count == 80
    assert complex_obj.docking_pose.score.value == -44.3007
    assert complex_obj.mode == "md"


def test_reconstruction_ranked_not_raw_order(tmp_path, rdock_1yet_docking, rdock_1yet_receptor):
    config = BuildConfig(
        receptor=rdock_1yet_receptor, docking=rdock_1yet_docking,
        ligand=None, poses="2", mode=BuildMode.MD, engine="rdock",
    )
    complex_obj = BuildEngine(config).reconstruct(2)
    # Pose 2 must be the 2nd-BEST score (-42.8395), never raw record 1's -39.5445.
    assert complex_obj.docking_pose.score.value == -42.8395


def test_real_plip_interactions_from_rdock_pose(tmp_path, rdock_1yet_docking, rdock_1yet_receptor):
    """Real, scientifically meaningful PLIP result -- not a plumbing-only smoke test."""

    config = InteractionsConfig(
        receptor=rdock_1yet_receptor, docking=rdock_1yet_docking,
        csv_output=tmp_path / "interactions.csv",
        poses="1", mode=BuildMode.MD, engine="rdock",
    )
    InteractionsEngine(config).run()

    summary_text = (tmp_path / "interactions.summary.csv").read_text()
    assert "L_1YET,1,,docking_pose,ok,10" in summary_text.replace(" ", "")

    interactions_text = (tmp_path / "interactions.csv").read_text()
    assert "docking_engine_native_chemistry" in interactions_text
    assert ",rdock,SCORE,-44.3007,lower_is_better," in interactions_text
    assert "hydrogen_bond" in interactions_text


def test_fingerprint_generation_from_rdock_interactions(tmp_path, rdock_1yet_docking, rdock_1yet_receptor):
    from dock2md.fingerprint_dataset import build_fingerprints, write_sparse_csv
    from dock2md.fingerprint import FeaturePolicy
    import csv

    config = InteractionsConfig(
        receptor=rdock_1yet_receptor, docking=rdock_1yet_docking,
        csv_output=tmp_path / "interactions.csv",
        poses="1-5", mode=BuildMode.MD, engine="rdock",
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
    assert len(fingerprints) == 5

    best = next(fp for fp in fingerprints if fp.pose == 1)
    assert best.docking_engine == "rdock"
    assert best.score_name == "SCORE"
    assert best.score_value == -44.3007
    assert best.score_direction == "lower_is_better"
    assert best.chemistry_basis == "docking_engine_native_chemistry"
    assert len(best.features) == 10

    write_sparse_csv(fingerprints, tmp_path / "fingerprints.csv")
    header = (tmp_path / "fingerprints.csv").read_text().splitlines()[0]
    assert header.split(",")[:7] == [
        "identifier", "pose", "docking_engine", "score_name",
        "score_value", "score_direction", "score_units",
    ]


# ==========================================================
# Score selection with real rDock records
# ==========================================================


def test_score_cutoff_selection_with_rdock_records(rdock_1yet_docking):
    adapter = RDockEngineAdapter()
    records, failures = adapter.scan_scores([rdock_1yet_docking])
    assert failures == []

    selections = select_records(records, selection_unit="pose", cutoff=-42.0)
    selected_poses = {s.record.pose for s in selections if s.selected}
    # Poses with score <= -42.0 (lower_is_better): -44.3007(1), -42.8395(2), -42.7801(3)
    assert selected_poses == {1, 2, 3}


def test_top_percent_selection_with_rdock_records(rdock_1yet_docking):
    adapter = RDockEngineAdapter()
    records, _ = adapter.scan_scores([rdock_1yet_docking])

    selections = select_records(records, selection_unit="pose", top_percent=20)
    selected_poses = {s.record.pose for s in selections if s.selected}
    assert selected_poses == {1}  # ceil(5 * 20 / 100) = 1, the single best pose


def test_top_n_selection_with_rdock_records(rdock_1yet_docking):
    adapter = RDockEngineAdapter()
    records, _ = adapter.scan_scores([rdock_1yet_docking])

    selections = select_records(records, selection_unit="pose", top_n=2)
    selected_poses = {s.record.pose for s in selections if s.selected}
    assert selected_poses == {1, 2}


def test_compound_level_selection_with_rdock_records(rdock_1yet_docking):
    """All 5 records share one identity (L_1YET) -- compound-mode
    selection collapses them to their single best-scoring pose."""

    adapter = RDockEngineAdapter()
    records, _ = adapter.scan_scores([rdock_1yet_docking])

    selections = select_records(records, selection_unit="compound", top_n=1)
    selected = [s for s in selections if s.selected]
    assert len(selected) == 1
    assert selected[0].record.pose == 1
    assert selected[0].record.score.value == -44.3007


# ==========================================================
# Manifest/provenance
# ==========================================================


def test_run_manifest_records_rdock_engine(tmp_path, rdock_1yet_docking, rdock_1yet_receptor):
    import json

    config = InteractionsConfig(
        receptor=rdock_1yet_receptor, docking=rdock_1yet_docking,
        csv_output=tmp_path / "interactions.csv",
        poses="1", mode=BuildMode.MD, engine="rdock",
        run_manifest=tmp_path / "manifest.json",
    )
    InteractionsEngine(config).run()

    manifest = json.loads((tmp_path / "manifest.json").read_text())
    assert manifest["interactions_stage"]["docking_engine"] == "rdock"
    assert manifest["funnel"]["reconstruction_success_count"] == 1
    assert manifest["funnel"]["plip_success_count"] == 1


# ==========================================================
# CLI --engine flag
# ==========================================================


def test_cli_engine_flag_rdock(tmp_path, rdock_1yet_docking, rdock_1yet_receptor):
    import subprocess
    import sys

    output = tmp_path / "interactions.csv"
    result = subprocess.run(
        [
            sys.executable, "-m", "dock2md", "interactions",
            "-r", str(rdock_1yet_receptor), "-d", str(rdock_1yet_docking),
            "-o", str(output), "--pose", "1", "--engine", "rdock",
        ],
        capture_output=True, text=True, timeout=120,
    )
    assert result.returncode == 0, result.stderr
    assert "docking_engine_native_chemistry" in output.read_text()


def test_cli_engine_defaults_to_vina(repo_root):
    import subprocess
    import sys

    result = subprocess.run(
        [sys.executable, "-m", "dock2md", "interactions", "--help"],
        capture_output=True, text=True, cwd=repo_root,
    )
    assert "{vina,rdock,smina,gnina,glide,autodock4,gold}" in result.stdout
    assert "'vina' (default)" in result.stdout
