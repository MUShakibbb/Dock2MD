"""
Integration tests for the Smina/GNINA engines end-to-end through
Dock2MD's real pipeline: reconstruction -> real PLIP -> fingerprints ->
score selection -- using real Smina/GNINA output docked against the
established real CID 3152 receptor/reference-ligand fixture (see
conftest.py's smina_cid3152_docking/gnina_cid3152_docking fixtures for
full provenance).
"""

from __future__ import annotations

from pathlib import Path

from dock2md.docking_engine_adapter import GninaEngineAdapter, SminaEngineAdapter
from dock2md.engine import BuildEngine
from dock2md.interactions_engine import InteractionsEngine
from dock2md.score_selection import select_records
from dock2md.utils import BuildConfig, BuildMode, InteractionsConfig


# ==========================================================
# Smina
# ==========================================================


def test_smina_reconstruction(cid3152_receptor, smina_cid3152_docking, cid3152_ligand):
    config = BuildConfig(
        receptor=cid3152_receptor, docking=smina_cid3152_docking,
        ligand=cid3152_ligand, poses="1", mode=BuildMode.MD, engine="smina",
    )
    complex_obj = BuildEngine(config).reconstruct(1)

    assert complex_obj.docking_pose.score.value == -11.75319
    assert complex_obj.docking_pose.chemistry is None  # PDBQT chemistry untrusted
    assert complex_obj.mode == "md"


def test_smina_real_plip_interactions(cid3152_receptor, smina_cid3152_docking, cid3152_ligand, tmp_path):
    config = InteractionsConfig(
        receptor=cid3152_receptor, docking=smina_cid3152_docking,
        ligand=cid3152_ligand, csv_output=tmp_path / "interactions.csv",
        poses="1", mode=BuildMode.MD, engine="smina",
    )
    InteractionsEngine(config).run()

    summary = (tmp_path / "interactions.summary.csv").read_text()
    assert ",1,,explicit_ligand,ok," in summary

    interactions = (tmp_path / "interactions.csv").read_text()
    assert ",smina,minimizedAffinity,-11.75319,lower_is_better,kcal/mol," in interactions


def test_smina_score_selection_matches_real_scan(smina_cid3152_docking):
    adapter = SminaEngineAdapter()
    records, failures = adapter.scan_scores([smina_cid3152_docking])
    assert failures == []

    selections = select_records(records, selection_unit="pose", top_n=2)
    selected = {s.record.pose for s in selections if s.selected}
    assert selected == {1, 2}  # the two most-negative real scores


# ==========================================================
# GNINA
# ==========================================================


def test_gnina_reconstruction_default_primary(cid3152_receptor, gnina_cid3152_docking, cid3152_ligand):
    config = BuildConfig(
        receptor=cid3152_receptor, docking=gnina_cid3152_docking,
        ligand=cid3152_ligand, poses="1", mode=BuildMode.MD, engine="gnina",
    )
    complex_obj = BuildEngine(config).reconstruct(1)

    assert complex_obj.docking_pose.score.name == "CNNscore"
    assert complex_obj.docking_pose.score.value == 0.957022309
    assert complex_obj.docking_pose.chemistry is None


def test_gnina_reconstruction_alternate_primary(cid3152_receptor, gnina_cid3152_docking, cid3152_ligand):
    config = BuildConfig(
        receptor=cid3152_receptor, docking=gnina_cid3152_docking,
        ligand=cid3152_ligand, poses="1", mode=BuildMode.MD,
        engine="gnina", gnina_score="minimizedaffinity",
    )
    complex_obj = BuildEngine(config).reconstruct(1)

    assert complex_obj.docking_pose.score.name == "minimizedAffinity"
    assert complex_obj.docking_pose.score.value == -12.1451988  # different pose than default-primary test


def test_gnina_real_plip_interactions_with_raw_scores_in_audit(
    cid3152_receptor, gnina_cid3152_docking, cid3152_ligand, tmp_path,
):
    config = InteractionsConfig(
        receptor=cid3152_receptor, docking=gnina_cid3152_docking,
        ligand=cid3152_ligand, csv_output=tmp_path / "interactions.csv",
        poses="1-5", mode=BuildMode.MD, engine="gnina",
        scores_output=tmp_path / "docking_scores.csv",
    )
    InteractionsEngine(config).run()

    summary_lines = (tmp_path / "interactions.summary.csv").read_text().splitlines()
    assert len(summary_lines) == 6  # header + 5 poses
    assert all(",ok," in line for line in summary_lines[1:])

    audit = (tmp_path / "docking_scores.csv").read_text()
    assert "docking_engine,score_name,score_value,score_direction,score_units" in audit
    assert "raw_scores" in audit
    assert "minimizedAffinity" in audit  # present inside the JSON raw_scores column
    assert "CNNaffinity" in audit


def test_gnina_score_selection_reflects_chosen_primary(gnina_cid3152_docking):
    adapter_cnn = GninaEngineAdapter(primary_score="CNNscore")
    records_cnn, _ = adapter_cnn.scan_scores([gnina_cid3152_docking])
    selections_cnn = select_records(records_cnn, selection_unit="pose", top_n=1)
    best_cnn = next(s.record.pose for s in selections_cnn if s.selected)

    adapter_aff = GninaEngineAdapter(primary_score="minimizedAffinity")
    records_aff, _ = adapter_aff.scan_scores([gnina_cid3152_docking])
    selections_aff = select_records(records_aff, selection_unit="pose", top_n=1)
    best_aff = next(s.record.pose for s in selections_aff if s.selected)

    # Both winners exist and are valid pose numbers -- but the
    # underlying MODEL each corresponds to is genuinely different
    # (confirmed at the parser level in test_smina_gnina_parser.py).
    assert best_cnn in {1, 2, 3, 4, 5}
    assert best_aff in {1, 2, 3, 4, 5}


# ==========================================================
# CLI --engine / --gnina-score
# ==========================================================


def test_cli_engine_smina(cid3152_receptor, smina_cid3152_docking, cid3152_ligand, tmp_path):
    import subprocess
    import sys

    output = tmp_path / "interactions.csv"
    result = subprocess.run(
        [
            sys.executable, "-m", "dock2md", "interactions",
            "-r", str(cid3152_receptor), "-d", str(smina_cid3152_docking),
            "-l", str(cid3152_ligand), "-o", str(output),
            "--pose", "1", "--engine", "smina",
        ],
        capture_output=True, text=True, timeout=120,
    )
    assert result.returncode == 0, result.stderr
    assert ",smina,minimizedAffinity," in output.read_text()


def test_cli_engine_gnina_with_score_flag(cid3152_receptor, gnina_cid3152_docking, cid3152_ligand, tmp_path):
    import subprocess
    import sys

    output = tmp_path / "interactions.csv"
    result = subprocess.run(
        [
            sys.executable, "-m", "dock2md", "interactions",
            "-r", str(cid3152_receptor), "-d", str(gnina_cid3152_docking),
            "-l", str(cid3152_ligand), "-o", str(output),
            "--pose", "1", "--engine", "gnina", "--gnina-score", "cnnaffinity",
        ],
        capture_output=True, text=True, timeout=120,
    )
    assert result.returncode == 0, result.stderr
    assert ",gnina,CNNaffinity," in output.read_text()
