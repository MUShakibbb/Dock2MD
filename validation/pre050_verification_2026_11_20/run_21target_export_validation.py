#!/usr/bin/env python3
"""
EV-BENCH-314: Zero-docking multi-target operational validation of
`dock2md export-dataset` across 21 paired DEKOIS targets x 2 docking engines.

Measures engine integrity, cell-level arithmetic fidelity, non-ChEMBL label join
(`identifier` auto-detection and `--label-id-column`), cross-engine schema
alignment (`--feature-schema-input`), multi-pose (`DD-421`) and status
(`ok`/`zero_interactions`/`failed`) handling, byte-identical reproducibility,
input manifest SHA-256 verification, pandas/scikit-learn ingestion readiness,
and typed refusals. Does NOT train or claim predictive ML accuracy.
"""

from __future__ import annotations

import csv
import hashlib
import json
import math
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

WORKTREE = Path("/home/mushakibbb/Gromacs/wt-export-dataset-validation").resolve()
DEKOIS_ROOT = Path("/mnt/d/Research_works/Dock2MD/benchmark_data/campaign/DEKOIS")
ARCHIVE_ROOT = Path("/mnt/d/Research_works/Dock2MD/Claude/export_dataset_21target_validation_2026-11-20")
PYTHON_BIN = "/home/mushakibbb/miniconda3/envs/dock2md/bin/python"
ENV_PATH = "/home/mushakibbb/miniconda3/envs/dock2md/bin:/usr/local/gromacs/bin:/usr/bin:/bin"

CORE_BUNDLE_FILES = (
    "compounds.csv",
    "features_binary.csv",
    "features_quality.csv",
    "feature_schema.csv",
    "dataset_manifest.json",
    "DATASET_CARD.md",
)

# Independent mirror of DD-179 / DD-182 literature-range constants from
# geometry_quality.py for cell-level verification without calling model_dataset.
_OPT_CUT = {
    "hydrogen_bond": (3.1, 4.1),
    "salt_bridge": (4.0, 5.5),
    "pi_cation": (4.5, 6.0),
    "halogen_bond": (3.3, 4.0),
    "metal_complex": (2.4, 3.0),
}


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def normalize_resnum(raw: str) -> str:
    text = str(raw).strip()
    if text and text.lstrip("+-").isdigit():
        return str(int(text))
    return text


def expected_feature_key(row: dict[str, str]) -> str:
    chain = (row["protein_chain"] or "").strip() or "X"
    return f"{chain.upper()}:{row['protein_resname'].strip().upper()}{normalize_resnum(row['protein_resnum'])}:{row['interaction_type'].strip()}"


def independent_row_quality(row: dict[str, str]) -> float:
    itype = row["interaction_type"].strip()
    geom = _OPT_CUT.get(itype)
    if geom is None:
        return 1.0
    distance = None
    if itype == "hydrogen_bond":
        details = row.get("details") or ""
        for field in details.split(";"):
            name, _, val = field.partition("=")
            if name.strip() == "dist_d_a":
                try:
                    distance = float(val)
                except ValueError:
                    distance = None
                break
    else:
        raw_d = (row.get("distance") or "").strip()
        if raw_d:
            distance = float(raw_d)
    if distance is None:
        return 1.0
    opt, cut = geom
    if distance <= opt:
        return 1.0
    if distance >= cut:
        return 0.0
    return 0.5 * (1.0 + math.cos(math.pi * (distance - opt) / (cut - opt)))


def run_cli(args: list[str], extra_env: dict[str, str]) -> tuple[int, str, str, float]:
    t0 = time.perf_counter()
    proc = subprocess.run(
        [PYTHON_BIN, "-m", "dock2md", "export-dataset", *args],
        cwd=str(ARCHIVE_ROOT),
        env=extra_env,
        capture_output=True,
        text=True,
        check=False,
    )
    return proc.returncode, proc.stdout, proc.stderr, round(time.perf_counter() - t0, 4)


def verify_bundle(
    target: str,
    mode: str,
    interactions_csv: Path,
    bundle_dir: Path,
    expected_labels: dict[str, str],
    expected_id_column: str,
    schema_input: Path | None = None,
) -> dict:
    summary_csv = interactions_csv.with_name(interactions_csv.stem + ".summary.csv")
    coords_csv = interactions_csv.with_name(interactions_csv.stem + ".coordinates.csv")
    assert not coords_csv.exists(), f"Unexpected coordinates file in {interactions_csv}"

    present_files = {p.name for p in bundle_dir.iterdir()}
    assert present_files == set(CORE_BUNDLE_FILES), (
        f"{target}/{mode}: file set mismatch: {sorted(present_files)}"
    )

    with interactions_csv.open(newline="", encoding="utf-8") as f:
        int_rows = list(csv.DictReader(f))
    with summary_csv.open(newline="", encoding="utf-8") as f:
        sum_rows = list(csv.DictReader(f))

    # Build independent per-(identifier, pose) truth from raw CSVs
    features_by_key: dict[tuple[str, int], set[str]] = {}
    quality_by_key: dict[tuple[str, int], dict[str, float]] = {}
    for row in int_rows:
        key = (row["identifier"], int(row["pose"]))
        fkey = expected_feature_key(row)
        features_by_key.setdefault(key, set()).add(fkey)
        q = independent_row_quality(row)
        qmap = quality_by_key.setdefault(key, {})
        if fkey not in qmap or q > qmap[fkey]:
            qmap[fkey] = q

    expected_matrix_keys = sorted(
        {(r["identifier"], int(r["pose"])) for r in sum_rows if r["status"] in ("ok", "zero_interactions")}
        | set(features_by_key)
    )
    observed_vocab = sorted({f for fs in features_by_key.values() for f in fs})

    if schema_input is not None:
        with schema_input.open(newline="", encoding="utf-8") as f:
            expected_vocab = [r["feature_key"] for r in csv.DictReader(f)]
        expected_outside = sorted(set(observed_vocab) - set(expected_vocab))
        expected_mode = "fixed"
    else:
        expected_vocab = observed_vocab
        expected_outside = []
        expected_mode = "observed"

    # Read exported schema and matrices
    with (bundle_dir / "feature_schema.csv").open(newline="", encoding="utf-8") as f:
        schema_rows = list(csv.DictReader(f))
        assert [int(r["order_index"]) for r in schema_rows] == list(range(len(schema_rows))), (
            f"{target}/{mode}: schema order_index mismatch"
        )
        actual_vocab = [r["feature_key"] for r in schema_rows]
    assert actual_vocab == expected_vocab, f"{target}/{mode}: schema mismatch"

    with (bundle_dir / "features_binary.csv").open(newline="", encoding="utf-8") as f:
        bin_reader = csv.DictReader(f)
        bin_cols = list(bin_reader.fieldnames or ())
        bin_rows = list(bin_reader)
    with (bundle_dir / "features_quality.csv").open(newline="", encoding="utf-8") as f:
        qual_reader = csv.DictReader(f)
        qual_cols = list(qual_reader.fieldnames or ())
        qual_rows = list(qual_reader)

    expected_cols = ["identifier", "pose", *expected_vocab]
    assert bin_cols == expected_cols, f"{target}/{mode}: binary header mismatch"
    assert qual_cols == expected_cols, f"{target}/{mode}: quality header mismatch"
    assert len(bin_rows) == len(expected_matrix_keys), f"{target}/{mode}: matrix row count mismatch"
    assert len(qual_rows) == len(expected_matrix_keys), f"{target}/{mode}: quality row count mismatch"

    binary_cells_checked = 0
    quality_cells_checked = 0
    mismatches = 0
    for idx, ((exp_id, exp_pose), b_row, q_row) in enumerate(zip(expected_matrix_keys, bin_rows, qual_rows)):
        assert b_row["identifier"] == exp_id and int(b_row["pose"]) == exp_pose, f"{target}/{mode} row {idx} key mismatch"
        assert q_row["identifier"] == exp_id and int(q_row["pose"]) == exp_pose, f"{target}/{mode} qual row {idx} key mismatch"
        obs_feats = features_by_key.get((exp_id, exp_pose), set())
        obs_quals = quality_by_key.get((exp_id, exp_pose), {})
        for feat in expected_vocab:
            exp_bin = "1" if feat in obs_feats else "0"
            if b_row[feat] != exp_bin:
                mismatches += 1
            binary_cells_checked += 1

            exp_qual = round(obs_quals[feat], 4) if feat in obs_feats else 0.0
            act_qual = float(q_row[feat])
            if abs(act_qual - exp_qual) > 1e-6:
                mismatches += 1
            quality_cells_checked += 1
    assert mismatches == 0, f"{target}/{mode}: {mismatches} cell mismatches"

    # Compounds & status accounting
    with (bundle_dir / "compounds.csv").open(newline="", encoding="utf-8") as f:
        comp_rows = list(csv.DictReader(f))
    assert len(comp_rows) == len(sum_rows), f"{target}/{mode}: compounds count != summary count"
    status_counts: dict[str, int] = {}
    class_counts: dict[str, int] = {}
    in_matrix_count = 0
    for crow in comp_rows:
        st = crow["status"]
        status_counts[st] = status_counts.get(st, 0) + 1
        in_m = int(crow["in_feature_matrix"])
        assert in_m == (1 if st in ("ok", "zero_interactions") else 0), f"{target}/{mode}: in_feature_matrix rule violated"
        in_matrix_count += in_m
        exp_cls = expected_labels.get(crow["identifier"], "")
        assert crow["activity_class"] == exp_cls, f"{target}/{mode}: activity_class mismatch for {crow['identifier']}"
        cls_key = crow["activity_class"] or "unlabelled"
        class_counts[cls_key] = class_counts.get(cls_key, 0) + 1
    assert in_matrix_count == len(bin_rows), f"{target}/{mode}: in_matrix_count != bin_rows"

    # Verify manifest metadata + input SHA-256 checksums independently
    manifest = json.loads((bundle_dir / "dataset_manifest.json").read_text(encoding="utf-8"))
    assert manifest["features"]["mode"] == expected_mode
    assert manifest["features"]["count"] == len(expected_vocab)
    assert manifest["features"]["observed_outside_schema"] == expected_outside
    assert manifest["labels"]["requested"] is True
    assert manifest["labels"]["id_column"] == expected_id_column
    assert manifest["labels"]["activity_class"] == dict(sorted(class_counts.items()))
    assert manifest["rows"]["compound_poses"] == len(comp_rows)
    assert manifest["rows"]["in_feature_matrix"] == len(bin_rows)

    for role, info in manifest["inputs"].items():
        inp_path = Path(info["path"])
        assert inp_path.is_file(), f"Missing manifest input {role}: {inp_path}"
        assert sha256_file(inp_path) == info["sha256"], f"Input SHA mismatch for {role} in {target}/{mode}"

    card_text = (bundle_dir / "DATASET_CARD.md").read_text(encoding="utf-8")
    assert "EV-BENCH-265" in card_text and "No `pharmacophore_points.csv`" in card_text

    return {
        "compounds_rows": len(comp_rows),
        "matrix_rows": len(bin_rows),
        "features_count": len(expected_vocab),
        "observed_features": len(observed_vocab),
        "outside_schema_count": len(expected_outside),
        "interaction_rows": len(int_rows),
        "binary_cells_checked": binary_cells_checked,
        "quality_cells_checked": quality_cells_checked,
        "status_counts": status_counts,
        "identifiers_matched": manifest["labels"]["identifiers_matched"],
        "identifiers_unmatched": manifest["labels"]["identifiers_unmatched"],
        "vocab": expected_vocab,
        "hashes": {name: sha256_file(bundle_dir / name) for name in CORE_BUNDLE_FILES},
    }


def verify_ml_ingestion(bundle_dir: Path) -> dict:
    """Check direct pandas/scikit-learn ingestion using the exact DATASET_CARD recipe."""
    X_bin = pd.read_csv(bundle_dir / "features_binary.csv", index_col=["identifier", "pose"])
    X_qual = pd.read_csv(bundle_dir / "features_quality.csv", index_col=["identifier", "pose"])
    meta = pd.read_csv(bundle_dir / "compounds.csv", index_col=["identifier", "pose"]).loc[X_bin.index]

    assert X_bin.index.equals(X_qual.index)
    assert list(X_bin.columns) == list(X_qual.columns)
    assert not X_bin.isna().any().any()
    assert not X_qual.isna().any().any()
    assert np.isfinite(X_bin.to_numpy()).all()
    assert np.isfinite(X_qual.to_numpy()).all()
    assert set(np.unique(X_bin.to_numpy())).issubset({0, 1})
    assert (X_qual.to_numpy() >= 0.0).all() and (X_qual.to_numpy() <= 1.0).all()

    y_raw = meta["activity_class"].fillna("")
    labelled_mask = y_raw.isin(["active", "inactive"]).to_numpy()
    assert labelled_mask.all(), "Pose-1 bundle unexpectedly contains unlabelled rows"
    y = (y_raw == "active").astype(int).to_numpy()
    assert len(np.unique(y)) == 2

    # Smoke fit only (verifying ingestibility; do NOT record or claim AUROC here)
    clf_bin = make_pipeline(StandardScaler(), LogisticRegression(max_iter=500, solver="lbfgs"))
    clf_bin.fit(X_bin.to_numpy(dtype=float), y)
    clf_qual = make_pipeline(StandardScaler(), LogisticRegression(max_iter=500, solver="lbfgs"))
    clf_qual.fit(X_qual.to_numpy(dtype=float), y)
    return {
        "rows": int(X_bin.shape[0]),
        "cols": int(X_bin.shape[1]),
        "n_active_rows": int(y.sum()),
        "n_decoy_or_ref_rows": int((1 - y).sum()),
    }


def main() -> int:
    ARCHIVE_ROOT.mkdir(parents=True, exist_ok=True)
    derived_dir = ARCHIVE_ROOT / "derived_labels"
    bundles_dir = ARCHIVE_ROOT / "_scratch_bundles"
    repeat_dir = ARCHIVE_ROOT / "_scratch_repeat"
    sample_dir = ARCHIVE_ROOT / "sample_bundles"
    for p in (bundles_dir, repeat_dir):
        if p.exists():
            shutil.rmtree(p)
    derived_dir.mkdir(parents=True, exist_ok=True)
    bundles_dir.mkdir(parents=True, exist_ok=True)
    repeat_dir.mkdir(parents=True, exist_ok=True)
    sample_dir.mkdir(parents=True, exist_ok=True)

    run_env = os.environ.copy()
    run_env["PYTHONPATH"] = str(WORKTREE / "src")
    run_env["PYTHONNOUSERSITE"] = "1"
    run_env["PATH"] = ENV_PATH

    # Verify worktree import resolution & SHA before running anything
    probe = subprocess.run(
        [PYTHON_BIN, "-c", "import dock2md; print(dock2md.__file__)"],
        env=run_env, capture_output=True, text=True, check=True,
    )
    imported_pkg = probe.stdout.strip()
    assert str(WORKTREE / "src" / "dock2md") in imported_pkg, f"Wrong dock2md import: {imported_pkg}"

    head_sha = subprocess.check_output(
        ["git", "-C", str(WORKTREE), "rev-parse", "HEAD"], text=True
    ).strip()
    wt_status = subprocess.check_output(
        ["git", "-C", str(WORKTREE), "status", "--short"], text=True
    ).strip()

    all_dekois_dirs = sorted(d.name for d in DEKOIS_ROOT.iterdir() if d.is_dir())
    targets = [
        t for t in all_dekois_dirs
        if (DEKOIS_ROOT / t / "screen_out" / "interactions.csv").is_file()
        and (DEKOIS_ROOT / t / "gnina_screen_out" / "interactions.csv").is_file()
    ]
    vina_only_excluded = [
        t for t in all_dekois_dirs
        if (DEKOIS_ROOT / t / "screen_out" / "interactions.csv").is_file()
        and not (DEKOIS_ROOT / t / "gnina_screen_out" / "interactions.csv").is_file()
    ]
    assert len(targets) == 21, f"Expected 21 paired targets, found {len(targets)}: {targets}"

    custom_targets = {"alr2", "cox2", "thrombin"}
    per_target_rows = []
    totals = {
        "core_runs": 0,
        "core_passed": 0,
        "repeat_runs": 0,
        "repeat_byte_identical": 0,
        "custom_id_runs": 0,
        "custom_id_byte_identical": 0,
        "ml_ingestion_checked": 0,
        "ml_ingestion_passed": 0,
        "total_compounds_rows": 0,
        "total_matrix_rows": 0,
        "total_interaction_rows": 0,
        "total_binary_cells_verified": 0,
        "total_quality_cells_verified": 0,
        "total_cells_verified": 0,
        "schema_alignment_pairs_checked": 0,
        "schema_alignment_exact_matches": 0,
    }

    t_start = time.perf_counter()

    for target in targets:
        tdir = DEKOIS_ROOT / target
        labels_csv = tdir / "labels.csv"
        assert (tdir / "screen_out_multipose" / "interactions.csv").is_file()

        with labels_csv.open(newline="", encoding="utf-8") as f:
            lab_rows = list(csv.DictReader(f))
        expected_labels: dict[str, str] = {}
        act_rows = []
        dec_rows = []
        for r in lab_rows:
            if r["activity"] == "1":
                expected_labels[r["identifier"]] = "active"
                act_rows.append(r)
            elif r["activity"] == "0":
                expected_labels[r["identifier"]] = "inactive"
                dec_rows.append(r)

        t_lbl = derived_dir / target
        t_lbl.mkdir(parents=True, exist_ok=True)
        act_csv = t_lbl / "actives.csv"
        dec_csv = t_lbl / "decoys.csv"
        for p, rows_subset, header in (
            (act_csv, act_rows, ["identifier", "activity"]),
            (dec_csv, dec_rows, ["identifier", "activity"]),
        ):
            with p.open("w", newline="", encoding="utf-8") as f:
                w = csv.writer(f)
                w.writerow(header)
                for r in rows_subset:
                    w.writerow([r["identifier"], r["activity"]])

        # Mode 1: Vina pose-1
        out_v1 = bundles_dir / target / "vina_pose1"
        rc, _, err, dt1 = run_cli(
            ["-i", str(tdir / "screen_out" / "interactions.csv"), "-o", str(out_v1),
             "--actives", str(act_csv), "--inactives", str(dec_csv)],
            run_env,
        )
        totals["core_runs"] += 1
        assert rc == 0, f"{target} vina_pose1 failed: {err}"
        v1 = verify_bundle(target, "vina_pose1", tdir / "screen_out" / "interactions.csv", out_v1, expected_labels, "identifier")
        totals["core_passed"] += 1
        ml_v1 = verify_ml_ingestion(out_v1)
        totals["ml_ingestion_checked"] += 1
        totals["ml_ingestion_passed"] += 1

        # Mode 2: GNINA pose-1 (native schema)
        out_g1 = bundles_dir / target / "gnina_pose1"
        rc, _, err, dt2 = run_cli(
            ["-i", str(tdir / "gnina_screen_out" / "interactions.csv"), "-o", str(out_g1),
             "--actives", str(act_csv), "--inactives", str(dec_csv)],
            run_env,
        )
        totals["core_runs"] += 1
        assert rc == 0, f"{target} gnina_pose1 failed: {err}"
        g1 = verify_bundle(target, "gnina_pose1", tdir / "gnina_screen_out" / "interactions.csv", out_g1, expected_labels, "identifier")
        totals["core_passed"] += 1
        verify_ml_ingestion(out_g1)
        totals["ml_ingestion_checked"] += 1
        totals["ml_ingestion_passed"] += 1

        # Mode 3: GNINA pose-1 aligned onto Vina schema
        vina_schema = out_v1 / "feature_schema.csv"
        out_ga = bundles_dir / target / "gnina_aligned"
        rc, _, err, dt3 = run_cli(
            ["-i", str(tdir / "gnina_screen_out" / "interactions.csv"), "-o", str(out_ga),
             "--feature-schema-input", str(vina_schema),
             "--actives", str(act_csv), "--inactives", str(dec_csv)],
            run_env,
        )
        totals["core_runs"] += 1
        assert rc == 0, f"{target} gnina_aligned failed: {err}"
        ga = verify_bundle(
            target, "gnina_aligned", tdir / "gnina_screen_out" / "interactions.csv",
            out_ga, expected_labels, "identifier", schema_input=vina_schema,
        )
        totals["core_passed"] += 1
        assert ga["vocab"] == v1["vocab"]
        totals["schema_alignment_pairs_checked"] += 1
        totals["schema_alignment_exact_matches"] += 1
        verify_ml_ingestion(out_ga)
        totals["ml_ingestion_checked"] += 1
        totals["ml_ingestion_passed"] += 1

        # Mode 4: Vina multi-pose
        out_mp = bundles_dir / target / "vina_multipose"
        rc, _, err, dt4 = run_cli(
            ["-i", str(tdir / "screen_out_multipose" / "interactions.csv"), "-o", str(out_mp),
             "--actives", str(act_csv), "--inactives", str(dec_csv)],
            run_env,
        )
        totals["core_runs"] += 1
        assert rc == 0, f"{target} vina_multipose failed: {err}"
        mp = verify_bundle(
            target, "vina_multipose", tdir / "screen_out_multipose" / "interactions.csv",
            out_mp, expected_labels, "identifier",
        )
        totals["core_passed"] += 1

        # Mode 5: Vina multi-pose aligned onto Vina pose-1 schema (exercises observed_outside_schema > 0)
        out_mpa = bundles_dir / target / "vina_multipose_aligned"
        rc, _, err, dt5 = run_cli(
            ["-i", str(tdir / "screen_out_multipose" / "interactions.csv"), "-o", str(out_mpa),
             "--feature-schema-input", str(vina_schema),
             "--actives", str(act_csv), "--inactives", str(dec_csv)],
            run_env,
        )
        totals["core_runs"] += 1
        assert rc == 0, f"{target} vina_multipose_aligned failed: {err}"
        mpa = verify_bundle(
            target, "vina_multipose_aligned", tdir / "screen_out_multipose" / "interactions.csv",
            out_mpa, expected_labels, "identifier", schema_input=vina_schema,
        )
        totals["core_passed"] += 1
        assert mpa["vocab"] == v1["vocab"] and mpa["outside_schema_count"] > 0
        totals["schema_alignment_pairs_checked"] += 1
        totals["schema_alignment_exact_matches"] += 1

        for res in (v1, g1, ga, mp, mpa):
            totals["total_compounds_rows"] += res["compounds_rows"]
            totals["total_matrix_rows"] += res["matrix_rows"]
            totals["total_interaction_rows"] += res["interaction_rows"]
            totals["total_binary_cells_verified"] += res["binary_cells_checked"]
            totals["total_quality_cells_verified"] += res["quality_cells_checked"]

        # Repeatability checks: re-run Mode 1 & Mode 3 into repeat_dir and compare SHA-256
        rep_v1 = repeat_dir / target / "vina_pose1"
        rc, _, err, _ = run_cli(
            ["-i", str(tdir / "screen_out" / "interactions.csv"), "-o", str(rep_v1),
             "--actives", str(act_csv), "--inactives", str(dec_csv)],
            run_env,
        )
        assert rc == 0, f"{target} repeat vina_pose1 failed: {err}"
        totals["repeat_runs"] += 1
        if all(sha256_file(rep_v1 / f) == v1["hashes"][f] for f in CORE_BUNDLE_FILES):
            totals["repeat_byte_identical"] += 1

        rep_ga = repeat_dir / target / "gnina_aligned"
        rc, _, err, _ = run_cli(
            ["-i", str(tdir / "gnina_screen_out" / "interactions.csv"), "-o", str(rep_ga),
             "--feature-schema-input", str(vina_schema),
             "--actives", str(act_csv), "--inactives", str(dec_csv)],
            run_env,
        )
        assert rc == 0, f"{target} repeat gnina_aligned failed: {err}"
        totals["repeat_runs"] += 1
        if all(sha256_file(rep_ga / f) == ga["hashes"][f] for f in CORE_BUNDLE_FILES):
            totals["repeat_byte_identical"] += 1

        # Custom --label-id-column equivalence on 3 targets
        custom_eq = None
        if target in custom_targets:
            act_c = t_lbl / "actives_custom.csv"
            dec_c = t_lbl / "decoys_custom.csv"
            for p, rows_subset in ((act_c, act_rows), (dec_c, dec_rows)):
                with p.open("w", newline="", encoding="utf-8") as f:
                    w = csv.writer(f)
                    w.writerow(["dekois_compound_id", "activity"])
                    for r in rows_subset:
                        w.writerow([r["identifier"], r["activity"]])
            out_cust = bundles_dir / target / "vina_custom_col"
            rc, _, err, _ = run_cli(
                ["-i", str(tdir / "screen_out" / "interactions.csv"), "-o", str(out_cust),
                 "--actives", str(act_c), "--inactives", str(dec_c),
                 "--label-id-column", "dekois_compound_id"],
                run_env,
            )
            totals["custom_id_runs"] += 1
            assert rc == 0, f"{target} custom_id failed: {err}"
            c_res = verify_bundle(
                target, "vina_custom_col", tdir / "screen_out" / "interactions.csv",
                out_cust, expected_labels, "dekois_compound_id",
            )
            eq = all(
                c_res["hashes"][f] == v1["hashes"][f]
                for f in ("compounds.csv", "features_binary.csv", "features_quality.csv", "feature_schema.csv", "DATASET_CARD.md")
            )
            assert eq, f"{target}: custom --label-id-column output diverged from auto-detected identifier"
            totals["custom_id_byte_identical"] += 1
            custom_eq = True

        # Preserve inspectable alr2 sample bundles with non-dangling manifest input paths
        if target == "alr2":
            dst_v = sample_dir / "alr2_vina_pose1"
            dst_g = sample_dir / "alr2_gnina_aligned"
            for d in (dst_v, dst_g):
                if d.exists():
                    shutil.rmtree(d)
            shutil.copytree(out_v1, dst_v)
            rc_s, _, err_s, _ = run_cli(
                ["-i", str(tdir / "gnina_screen_out" / "interactions.csv"), "-o", str(dst_g),
                 "--feature-schema-input", str(dst_v / "feature_schema.csv"),
                 "--actives", str(act_csv), "--inactives", str(dec_csv)],
                run_env,
            )
            assert rc_s == 0, f"alr2 sample bundle export failed: {err_s}"
            verify_bundle(
                "alr2", "sample_alr2_gnina_aligned",
                tdir / "gnina_screen_out" / "interactions.csv",
                dst_g, expected_labels, "identifier",
                schema_input=dst_v / "feature_schema.csv",
            )

        shared_feats = len(set(v1["vocab"]) & set(g1["vocab"]))
        vina_only_feats = len(set(v1["vocab"]) - set(g1["vocab"]))
        per_target_rows.append({
            "target": target,
            "vina_compounds": v1["compounds_rows"],
            "vina_in_matrix": v1["matrix_rows"],
            "vina_features": v1["features_count"],
            "vina_interactions": v1["interaction_rows"],
            "vina_matched": v1["identifiers_matched"],
            "gnina_compounds": g1["compounds_rows"],
            "gnina_in_matrix": g1["matrix_rows"],
            "gnina_native_features": g1["features_count"],
            "gnina_aligned_features": ga["features_count"],
            "gnina_zero_padded_cols": vina_only_feats,
            "gnina_outside_vina_schema": ga["outside_schema_count"],
            "vina_gnina_shared_features": shared_feats,
            "gnina_interactions": g1["interaction_rows"],
            "multipose_rows": mp["compounds_rows"],
            "multipose_in_matrix": mp["matrix_rows"],
            "multipose_ok": mp["status_counts"].get("ok", 0),
            "multipose_zero": mp["status_counts"].get("zero_interactions", 0),
            "multipose_failed": mp["status_counts"].get("failed", 0),
            "multipose_features": mp["features_count"],
            "multipose_outside_pose1_schema": mpa["outside_schema_count"],
            "multipose_matched_exact": mp["identifiers_matched"],
            "multipose_unmatched_lowercase": mp["identifiers_unmatched"],
            "ml_pose1_rows": ml_v1["rows"],
            "custom_id_equiv": custom_eq if custom_eq is not None else "",
            "elapsed_5modes_s": round(dt1 + dt2 + dt3 + dt4 + dt5, 2),
        })
        print(
            f"[{len(per_target_rows):2d}/21] {target:10s} "
            f"V={v1['matrix_rows']}x{v1['features_count']} "
            f"G={g1['matrix_rows']}x{g1['features_count']}(pad={vina_only_feats}) "
            f"M={mp['matrix_rows']}/{mp['compounds_rows']}(out={mpa['outside_schema_count']},z={mp['status_counts'].get('zero_interactions',0)},f={mp['status_counts'].get('failed',0)}) "
            f"t={dt1+dt2+dt3+dt4+dt5:.2f}s"
        )

    # Negative-control refusals on real DEKOIS inputs
    neg_controls = []
    alr2_inter = str(DEKOIS_ROOT / "alr2" / "screen_out" / "interactions.csv")
    alr2_act = str(derived_dir / "alr2" / "actives.csv")
    bad_hdr = derived_dir / "bad_header.csv"
    bad_hdr.write_text("compound_name,activity\nBDB16315,1\n", encoding="utf-8")

    alr2_summary = str(DEKOIS_ROOT / "alr2" / "screen_out" / "interactions.summary.csv")
    nc_specs = [
        ("NC-1_missing_explicit_id_col", ["-i", alr2_inter, "-o", str(bundles_dir / "nc1"), "--actives", alr2_act, "--label-id-column", "nonexistent_col"], "nonexistent_col"),
        ("NC-2_no_recognized_id_col", ["-i", alr2_inter, "-o", str(bundles_dir / "nc2"), "--actives", str(bad_hdr)], "molecule_chembl_id"),
        ("NC-3_id_col_without_labels", ["-i", alr2_inter, "-o", str(bundles_dir / "nc3"), "--label-id-column", "dekois_compound_id"], "requires --actives"),
        ("NC-4_pharmacophore_without_coords", ["-i", alr2_inter, "-o", str(bundles_dir / "nc4"), "--pharmacophore"], "interactions.coordinates.csv"),
        ("NC-5_directory_as_actives", ["-i", alr2_inter, "-o", str(bundles_dir / "nc5"), "--actives", str(derived_dir)], "directory"),
        ("NC-6_dock2md_table_as_actives", ["-i", alr2_inter, "-o", str(bundles_dir / "nc6"), "--actives", alr2_summary], "Dock2MD pose/dataset table"),
    ]
    for name, cli_args, expected_substr in nc_specs:
        rc, _, err, dt = run_cli(cli_args, run_env)
        out_path = Path(cli_args[cli_args.index("-o") + 1])
        assert rc != 0, f"{name} unexpectedly succeeded!"
        assert expected_substr in err, f"{name} missing {expected_substr!r} in stderr: {err}"
        assert "DOCK2MD_OUTCOME: typed_error ModelDatasetError" in err, f"{name} did not emit typed error: {err}"
        assert not out_path.exists(), f"{name} created partial output directory {out_path}"
        neg_controls.append({"name": name, "returncode": rc, "expected_token": expected_substr, "clean_no_output": True, "elapsed_s": dt})

    totals["total_cells_verified"] = totals["total_binary_cells_verified"] + totals["total_quality_cells_verified"]
    totals["negative_controls_checked"] = len(neg_controls)
    totals["negative_controls_passed"] = len(neg_controls)
    total_elapsed_s = round(time.perf_counter() - t_start, 2)

    # Remove bulky scratch bundles now that all assertions & hashes passed
    shutil.rmtree(bundles_dir, ignore_errors=True)
    shutil.rmtree(repeat_dir, ignore_errors=True)

    # Write durable CSV, JSON, and Markdown report
    metrics_csv = ARCHIVE_ROOT / "per_target_metrics.csv"
    with metrics_csv.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(per_target_rows[0]))
        w.writeheader()
        w.writerows(per_target_rows)

    summary = {
        "evidence_id": "EV-BENCH-314",
        "worktree": str(WORKTREE),
        "imported_package": imported_pkg,
        "git_head_sha": head_sha,
        "git_dirty": bool(wt_status),
        "targets_count": len(targets),
        "targets": targets,
        "excluded_vina_only_targets": vina_only_excluded,
        "label_source_caveat": (
            "Derived from DEKOIS labels.csv (14 activity=1 rows = 13 active BDB* + 1 crystal reference REFLIG, "
            "vs 387 activity=0 rows = 387 property-matched ZINC* decoys); "
            "exercises the non-ChEMBL label join path ONLY, not biological potency or predictive AUROC."
        ),
        "totals": totals,
        "aggregate_ranges": {
            "vina_features_min_max": [min(r["vina_features"] for r in per_target_rows), max(r["vina_features"] for r in per_target_rows)],
            "gnina_native_features_min_max": [min(r["gnina_native_features"] for r in per_target_rows), max(r["gnina_native_features"] for r in per_target_rows)],
            "gnina_zero_padded_cols_total": sum(r["gnina_zero_padded_cols"] for r in per_target_rows),
            "gnina_outside_vina_min_max": [min(r["gnina_outside_vina_schema"] for r in per_target_rows), max(r["gnina_outside_vina_schema"] for r in per_target_rows)],
            "multipose_outside_pose1_min_max": [min(r["multipose_outside_pose1_schema"] for r in per_target_rows), max(r["multipose_outside_pose1_schema"] for r in per_target_rows)],
            "multipose_outside_pose1_total": sum(r["multipose_outside_pose1_schema"] for r in per_target_rows),
            "multipose_zero_interactions_total": sum(r["multipose_zero"] for r in per_target_rows),
            "multipose_failed_total": sum(r["multipose_failed"] for r in per_target_rows),
            "multipose_ok_total": sum(r["multipose_ok"] for r in per_target_rows),
        },
        "negative_controls": neg_controls,
        "elapsed_total_s": total_elapsed_s,
    }
    summary_json = ARCHIVE_ROOT / "validation_summary.json"
    summary_json.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")

    report_lines = [
        "# EV-BENCH-314 — Multi-Target Operational Validation of `dock2md export-dataset`",
        "",
        f"- **Worktree:** `{WORKTREE}` (`git HEAD = {head_sha}`, dirty={bool(wt_status)})",
        f"- **Imported package:** `{imported_pkg}`",
        f"- **Targets (21 paired DEKOIS Vina+GNINA):** `{', '.join(targets)}` (`ar` excluded: Vina-only)",
        f"- **Core exports:** `{totals['core_passed']}/{totals['core_runs']}` (`21` × [Vina pose-1, GNINA pose-1, GNINA→Vina schema, Vina multi-pose, Vina multi-pose→pose-1 schema])",
        f"- **Repeatability (SHA-256 byte-identity):** `{totals['repeat_byte_identical']}/{totals['repeat_runs']}`",
        f"- **Custom `--label-id-column` equivalence (`alr2`, `cox2`, `thrombin`):** `{totals['custom_id_byte_identical']}/{totals['custom_id_runs']}`",
        f"- **Cross-engine & pose-1 schema alignment:** `{totals['schema_alignment_exact_matches']}/{totals['schema_alignment_pairs_checked']}` (`{summary['aggregate_ranges']['gnina_zero_padded_cols_total']}` zero-padded missing schema cols across GNINA→Vina; `{summary['aggregate_ranges']['multipose_outside_pose1_total']}` extra multi-pose features omitted and logged in `observed_outside_schema` across multi-pose→pose-1)",
        f"- **Cell-by-cell matrix audit:** `{totals['total_cells_verified']:,}` cells verified (`{totals['total_binary_cells_verified']:,}` binary + `{totals['total_quality_cells_verified']:,}` quality; 0 mismatches) across `{totals['total_matrix_rows']:,}` matrix rows (`{totals['total_compounds_rows']:,}` compound/pose rows, `{totals['total_interaction_rows']:,}` interaction rows)",
        f"- **ML ingestion (`pandas` + `scikit-learn`):** `{totals['ml_ingestion_passed']}/{totals['ml_ingestion_checked']}` pose-1 bundles loaded cleanly with 0 NaNs/infs",
        f"- **Negative-control refusals:** `{totals['negative_controls_passed']}/{totals['negative_controls_checked']}` typed `ModelDatasetError` refusals with zero partial directories created",
        "",
        "See `validation_summary.json` and `per_target_metrics.csv` for full machine-readable numbers.",
    ]
    (ARCHIVE_ROOT / "validation_report.md").write_text("\n".join(report_lines) + "\n", encoding="utf-8")

    print(
        f"\nEV-BENCH-314 COMPLETE in {total_elapsed_s}s: "
        f"{totals['core_passed']}/{totals['core_runs']} core exports, "
        f"{totals['repeat_byte_identical']}/{totals['repeat_runs']} byte-identical repeats, "
        f"{totals['custom_id_byte_identical']}/{totals['custom_id_runs']} custom ID equivalences, "
        f"{totals['schema_alignment_exact_matches']}/{totals['schema_alignment_pairs_checked']} cross-engine schema matches, "
        f"{totals['ml_ingestion_passed']}/{totals['ml_ingestion_checked']} ML ingestions, "
        f"{totals['negative_controls_passed']}/{totals['negative_controls_checked']} negative refusals, "
        f"{totals['total_cells_verified']:,} matrix cells verified (0 mismatches)."
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
