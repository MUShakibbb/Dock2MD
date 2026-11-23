"""
Integration tests for the AutoDock4 engine end-to-end through Dock2MD's
real pipeline: reconstruction -> real PLIP -> fingerprints -> score
selection -- using real, self-generated AutoDock4 4.2.6 output (20
independent GA runs) against the established real CID 3152 fixture
(see conftest.py's autodock4_cid3152_docking fixture for full
provenance).
"""

from __future__ import annotations

import csv
import subprocess
import sys

import pytest

from dock2md.docking_engine_adapter import AutoDock4EngineAdapter
from dock2md.engine import BuildEngine
from dock2md.interactions_engine import InteractionsEngine
from dock2md.score_selection import select_records
from dock2md.utils import BuildConfig, BuildMode, InteractionsConfig


def test_autodock4_reconstruction(cid3152_receptor, autodock4_cid3152_docking, cid3152_ligand):
    config = BuildConfig(
        receptor=cid3152_receptor, docking=autodock4_cid3152_docking,
        ligand=cid3152_ligand, poses="1", mode=BuildMode.MD, engine="autodock4",
    )
    complex_obj = BuildEngine(config).reconstruct(1)

    assert complex_obj.docking_pose.score.value == pytest.approx(-11.71)
    assert complex_obj.docking_pose.score.name == "free_energy_of_binding"
    assert complex_obj.docking_pose.chemistry is None  # PDBQT chemistry untrusted, like Vina
    assert complex_obj.mode == "md"


def test_autodock4_reconstruction_ranked_not_raw_order(cid3152_receptor, autodock4_cid3152_docking, cid3152_ligand):
    """Pose 3 must be the 3rd-BEST real score (-11.69, run 4), never
    raw run 3's own real score (-11.35)."""

    config = BuildConfig(
        receptor=cid3152_receptor, docking=autodock4_cid3152_docking,
        ligand=cid3152_ligand, poses="3", mode=BuildMode.MD, engine="autodock4",
    )
    complex_obj = BuildEngine(config).reconstruct(3)
    assert complex_obj.docking_pose.score.value == pytest.approx(-11.69)


def test_autodock4_real_plip_interactions(cid3152_receptor, autodock4_cid3152_docking, cid3152_ligand, tmp_path):
    config = InteractionsConfig(
        receptor=cid3152_receptor, docking=autodock4_cid3152_docking,
        ligand=cid3152_ligand, csv_output=tmp_path / "interactions.csv",
        poses="1-5", mode=BuildMode.MD, engine="autodock4",
    )
    InteractionsEngine(config).run()

    summary_lines = (tmp_path / "interactions.summary.csv").read_text().splitlines()
    assert len(summary_lines) == 6  # header + 5 poses
    assert all(",ok," in line for line in summary_lines[1:])

    interactions = (tmp_path / "interactions.csv").read_text()
    assert ",autodock4,free_energy_of_binding,-11.71,lower_is_better,kcal/mol," in interactions


def test_autodock4_raw_scores_in_audit_csv(cid3152_receptor, autodock4_cid3152_docking, cid3152_ligand, tmp_path):
    config = InteractionsConfig(
        receptor=cid3152_receptor, docking=autodock4_cid3152_docking,
        ligand=cid3152_ligand, csv_output=tmp_path / "interactions.csv",
        poses="1-3", mode=BuildMode.MD, engine="autodock4",
        scores_output=tmp_path / "docking_scores.csv",
    )
    InteractionsEngine(config).run()

    audit = (tmp_path / "docking_scores.csv").read_text()
    assert "raw_scores" in audit
    assert "ki_molar" in audit
    assert "cluster_rank" in audit
    assert "intermolecular_energy_kcal_mol" in audit


def test_autodock4_score_selection_matches_real_scan(autodock4_cid3152_docking):
    adapter = AutoDock4EngineAdapter()
    records, failures = adapter.scan_scores([autodock4_cid3152_docking])
    assert failures == []

    selections = select_records(records, selection_unit="pose", top_n=2)
    selected = {s.record.pose for s in selections if s.selected}
    assert selected == {1, 2}  # the two real-tied best runs (10, 11)


def test_autodock4_score_cutoff_selection(autodock4_cid3152_docking):
    adapter = AutoDock4EngineAdapter()
    records, _ = adapter.scan_scores([autodock4_cid3152_docking])

    selections = select_records(records, selection_unit="pose", cutoff=-11.6)
    selected_poses = {s.record.pose for s in selections if s.selected}
    # Real scores <= -11.6 (lower_is_better): -11.71(x2), -11.69(x2), -11.67(x2), -11.63 -> 7 poses
    assert len(selected_poses) == 7


def test_autodock4_fingerprint_generation(cid3152_receptor, autodock4_cid3152_docking, cid3152_ligand, tmp_path):
    from dock2md.fingerprint import FeaturePolicy
    from dock2md.fingerprint_dataset import build_fingerprints

    config = InteractionsConfig(
        receptor=cid3152_receptor, docking=autodock4_cid3152_docking,
        ligand=cid3152_ligand, csv_output=tmp_path / "interactions.csv",
        poses="1", mode=BuildMode.MD, engine="autodock4",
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
    assert fp.docking_engine == "autodock4"
    assert fp.score_name == "free_energy_of_binding"
    assert fp.score_value == pytest.approx(-11.71)
    assert fp.score_direction == "lower_is_better"
    assert fp.chemistry_basis == "reference_chemistry"
    assert len(fp.features) > 0


def test_cli_engine_autodock4(cid3152_receptor, autodock4_cid3152_docking, cid3152_ligand, tmp_path):
    output = tmp_path / "interactions.csv"
    result = subprocess.run(
        [
            sys.executable, "-m", "dock2md", "interactions",
            "-r", str(cid3152_receptor), "-d", str(autodock4_cid3152_docking),
            "-l", str(cid3152_ligand), "-o", str(output),
            "--pose", "1", "--engine", "autodock4",
        ],
        capture_output=True, text=True, timeout=120,
    )
    assert result.returncode == 0, result.stderr
    assert ",autodock4,free_energy_of_binding," in output.read_text()
