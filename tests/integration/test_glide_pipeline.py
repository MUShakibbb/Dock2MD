"""
Integration tests for the Glide engine end-to-end through Dock2MD's
real pipeline: native-chemistry reconstruction -> real PLIP ->
fingerprints -> score selection -- using the real, small, byte-
faithful `_pv.maegz` subset fixture (see conftest.py's
glide_pv_subset/glide_receptor fixtures for full provenance) and the
real receptor block extracted from the same source file.
"""

from __future__ import annotations

import csv
import subprocess
import sys

import pytest

from dock2md.docking_engine_adapter import GlideEngineAdapter
from dock2md.engine import BuildEngine
from dock2md.interactions_engine import InteractionsEngine
from dock2md.score_selection import select_records
from dock2md.utils import BuildConfig, BuildMode, InteractionsConfig


# ==========================================================
# Native-chemistry reconstruction
# ==========================================================


def test_glide_reconstruction_native_chemistry(glide_receptor, glide_pv_subset, tmp_path):
    config = BuildConfig(
        receptor=glide_receptor, docking=glide_pv_subset, ligand=None,
        poses="1", mode=BuildMode.MD, engine="glide",
        output_directory=tmp_path, container_entry=1,  # ZINCfc000001oqML's block index
    )
    build = BuildEngine(config)
    complex_obj = build.reconstruct(1)

    assert complex_obj.protein.atom_count == 3960
    assert complex_obj.ligand.atom_count == 26
    assert complex_obj.ligand.formal_charge == 1
    assert complex_obj.docking_pose.score.value == pytest.approx(-9.37517086876827)
    assert complex_obj.docking_pose.chemistry is not None  # native chemistry, not None
    assert complex_obj.mode == "md"


def test_glide_build_command_rejects_container_backed_engine(glide_receptor, glide_pv_subset, tmp_path):
    config = BuildConfig(
        receptor=glide_receptor, docking=glide_pv_subset, ligand=None,
        poses="1", mode=BuildMode.MD, engine="glide",
        output_directory=tmp_path,
    )
    build = BuildEngine(config)

    with pytest.raises(ValueError, match="multi-compound container"):
        build.run()


# ==========================================================
# Real PLIP interactions (single container file -> many compounds)
# ==========================================================


def test_glide_real_plip_interactions_single_container_file(glide_receptor, glide_pv_subset, tmp_path):
    """
    `-d` is a single physical `.maegz` FILE (not a directory) -- proves
    `container_backed` correctly routes this through discovery/batch,
    not the single-compound path every other engine's single file uses.
    """

    config = InteractionsConfig(
        receptor=glide_receptor, docking=glide_pv_subset,
        csv_output=tmp_path / "interactions.csv",
        poses="1", mode=BuildMode.MD, engine="glide",
    )
    InteractionsEngine(config).run()

    with (tmp_path / "interactions.summary.csv").open(newline="", encoding="utf-8") as f:
        summary_rows = list(csv.DictReader(f))

    assert len(summary_rows) == 8  # 8 real distinct compound identities
    assert all(row["status"] == "ok" for row in summary_rows)
    assert all(row["chemistry_basis"] == "docking_engine_native_chemistry" for row in summary_rows)
    assert all(int(row["interaction_count"]) > 0 for row in summary_rows)

    identities = {row["identifier"] for row in summary_rows}
    assert identities == {
        "ZINCfc000001oqML", "ZINCfj0000010i1n.0", "ZINCfh000001o3o9.1",
        "ZINCfh000001o3o9", "ZINCfh000001o3o9#2", "ZINCfh000001o3o9.2",
        "ZINCfh000000hqm0", "ZINCfh000000hqm0#2",
    }


def test_glide_multi_pose_request_gracefully_isolates_out_of_range(glide_receptor, glide_pv_subset, tmp_path):
    """
    --pose 1-2: identities with only 1 real occurrence fail pose 2
    (isolated, logged) without affecting the genuinely-2-occurrence
    identities or any other compound -- proves the existing per-job
    fault-isolation architecture needs no Glide-specific changes.
    """

    config = InteractionsConfig(
        receptor=glide_receptor, docking=glide_pv_subset,
        csv_output=tmp_path / "interactions.csv",
        poses="1-2", mode=BuildMode.MD, engine="glide",
    )
    InteractionsEngine(config).run()

    with (tmp_path / "interactions.summary.csv").open(newline="", encoding="utf-8") as f:
        summary_rows = list(csv.DictReader(f))

    by_key = {(row["identifier"], row["pose"]): row for row in summary_rows}

    # Genuine 2-occurrence identities succeed at both poses.
    assert by_key[("ZINCfc000001oqML", "1")]["status"] == "ok"
    assert by_key[("ZINCfc000001oqML", "2")]["status"] == "ok"
    assert by_key[("ZINCfh000001o3o9", "1")]["status"] == "ok"
    assert by_key[("ZINCfh000001o3o9", "2")]["status"] == "ok"

    # Single-occurrence identities cleanly fail pose 2, isolated.
    assert by_key[("ZINCfj0000010i1n.0", "1")]["status"] == "ok"
    assert by_key[("ZINCfj0000010i1n.0", "2")]["status"] == "failed"
    assert by_key[("ZINCfj0000010i1n.0", "2")]["failure_stage"] == "reconstruction"


# ==========================================================
# Score selection
# ==========================================================


def test_glide_score_selection_real_scan(glide_pv_subset):
    adapter = GlideEngineAdapter()
    units = adapter.discover(glide_pv_subset)
    records, failures = adapter.scan_scores(units)
    assert failures == []

    selections = select_records(records, selection_unit="compound", cutoff=-8.0)
    selected = {s.record.identifier for s in selections if s.selected}
    # Only the two real scores <= -8.0 kcal/mol (lower_is_better).
    assert selected == {"ZINCfc000001oqML", "ZINCfj0000010i1n.0"}


# ==========================================================
# Fingerprint generation
# ==========================================================


def test_glide_fingerprint_generation(glide_receptor, glide_pv_subset, tmp_path):
    from dock2md.fingerprint import FeaturePolicy
    from dock2md.fingerprint_dataset import build_fingerprints

    config = InteractionsConfig(
        receptor=glide_receptor, docking=glide_pv_subset,
        csv_output=tmp_path / "interactions.csv",
        poses="1", mode=BuildMode.MD, engine="glide",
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
    assert len(fingerprints) == 8

    best = next(fp for fp in fingerprints if fp.identifier == "ZINCfc000001oqML")
    assert best.docking_engine == "glide"
    assert best.score_name == "r_i_docking_score"
    assert best.score_value == pytest.approx(-9.37517086876827)
    assert best.score_direction == "lower_is_better"
    assert best.chemistry_basis == "docking_engine_native_chemistry"
    assert len(best.features) > 0


# ==========================================================
# CLI
# ==========================================================


def test_cli_engine_glide(glide_receptor, glide_pv_subset, tmp_path):
    output = tmp_path / "interactions.csv"
    result = subprocess.run(
        [
            sys.executable, "-m", "dock2md", "interactions",
            "-r", str(glide_receptor), "-d", str(glide_pv_subset),
            "-o", str(output), "--pose", "1", "--engine", "glide",
        ],
        capture_output=True, text=True, timeout=120,
    )
    assert result.returncode == 0, result.stderr
    text = output.read_text()
    assert ",glide,r_i_docking_score," in text
    assert "ZINCfc000001oqML" in text


def test_cli_build_engine_glide_rejected(glide_receptor, glide_pv_subset, tmp_path):
    result = subprocess.run(
        [
            sys.executable, "-m", "dock2md", "build",
            "-r", str(glide_receptor), "-d", str(glide_pv_subset),
            "-o", str(tmp_path), "--pose", "1", "--engine", "glide",
        ],
        capture_output=True, text=True, timeout=60,
    )
    assert result.returncode != 0
    assert "multi-compound container" in result.stderr
