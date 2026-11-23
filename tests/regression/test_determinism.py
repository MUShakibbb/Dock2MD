"""
Determinism regression: fingerprints.csv, screening.csv, and
retention_detail.csv must be byte-identical regardless of the input
interaction row order. Uses the real CID 3152 fixture (real PLIP, not
mocked) once to produce a baseline dataset, then re-derives the same
three outputs from a row-shuffled copy of that dataset.
"""

from __future__ import annotations

import csv
import random
from pathlib import Path

from dock2md.fingerprint_engine import FingerprintEngine
from dock2md.interactions_engine import InteractionsEngine
from dock2md.retention import FeatureRequirement
from dock2md.utils import FingerprintConfig, InteractionsConfig, resolve_feature_policy


def _run_interactions(cid3152_receptor, cid3152_docking, cid3152_ligand, output_dir):
    csv_output = output_dir / "interactions.csv"
    config = InteractionsConfig(
        receptor=cid3152_receptor, docking=cid3152_docking, csv_output=csv_output,
        ligand=cid3152_ligand, poses="1",
    )
    InteractionsEngine(config).run()
    return csv_output, output_dir / "interactions.summary.csv"


def _shuffle_csv_rows(source: Path, destination: Path, seed: int) -> None:
    with source.open(newline="", encoding="utf-8") as handle:
        reader = csv.reader(handle)
        header = next(reader)
        rows = list(reader)

    random.Random(seed).shuffle(rows)

    with destination.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(header)
        writer.writerows(rows)


def _build_fingerprint_outputs(
    interactions_csv, summary_csv, output_dir, feature_policy=None, requirement=None,
) -> dict:
    kwargs = {}
    if feature_policy is not None:
        kwargs["feature_policy"] = feature_policy
    if requirement is not None:
        kwargs["requirement"] = requirement
    config = FingerprintConfig(
        interactions_csv=interactions_csv,
        summary_csv=summary_csv,
        output=output_dir / "fingerprints.csv",
        reference_id="3152",
        reference_pose=1,
        screening=output_dir / "screening.csv",
        retention_detail=output_dir / "retention_detail.csv",
        **kwargs,
    )
    FingerprintEngine(config).run()
    return {
        "fingerprints.csv": (output_dir / "fingerprints.csv").read_bytes(),
        "screening.csv": (output_dir / "screening.csv").read_bytes(),
        "retention_detail.csv": (output_dir / "retention_detail.csv").read_bytes(),
    }


def test_fingerprint_outputs_deterministic_after_row_shuffle(
    cid3152_receptor, cid3152_docking, cid3152_ligand, tmp_path,
):
    original_dir = tmp_path / "original"
    shuffled_dir = tmp_path / "shuffled"
    original_dir.mkdir()
    shuffled_dir.mkdir()

    interactions_csv, summary_csv = _run_interactions(
        cid3152_receptor, cid3152_docking, cid3152_ligand, original_dir,
    )

    shuffled_interactions_csv = shuffled_dir / "interactions.csv"
    _shuffle_csv_rows(interactions_csv, shuffled_interactions_csv, seed=42)
    # Summary CSV is per-compound (one row here) -- shuffling has no
    # rows to reorder, but copy it alongside the shuffled interactions
    # CSV so FingerprintEngine reads a self-consistent pair.
    shuffled_summary_csv = shuffled_dir / "interactions.summary.csv"
    shuffled_summary_csv.write_bytes(summary_csv.read_bytes())

    original_outputs = _build_fingerprint_outputs(interactions_csv, summary_csv, original_dir)
    shuffled_outputs = _build_fingerprint_outputs(
        shuffled_interactions_csv, shuffled_summary_csv, shuffled_dir,
    )

    for filename in ("fingerprints.csv", "screening.csv", "retention_detail.csv"):
        assert original_outputs[filename] == shuffled_outputs[filename], (
            f"{filename} differs after shuffling interaction-row input order"
        )


def test_filtered_fingerprint_outputs_deterministic_after_row_shuffle(
    cid3152_receptor, cid3152_docking, cid3152_ligand, tmp_path,
):
    """Same shuffle-determinism proof, with an active feature policy
    (hydrogen_bond-only) -- filtering must not introduce any row-order
    sensitivity of its own."""

    original_dir = tmp_path / "original"
    shuffled_dir = tmp_path / "shuffled"
    original_dir.mkdir()
    shuffled_dir.mkdir()

    interactions_csv, summary_csv = _run_interactions(
        cid3152_receptor, cid3152_docking, cid3152_ligand, original_dir,
    )

    shuffled_interactions_csv = shuffled_dir / "interactions.csv"
    _shuffle_csv_rows(interactions_csv, shuffled_interactions_csv, seed=7)
    shuffled_summary_csv = shuffled_dir / "interactions.summary.csv"
    shuffled_summary_csv.write_bytes(summary_csv.read_bytes())

    policy = resolve_feature_policy(include_types=frozenset({"hydrogen_bond"}))

    original_outputs = _build_fingerprint_outputs(
        interactions_csv, summary_csv, original_dir, feature_policy=policy,
    )
    shuffled_outputs = _build_fingerprint_outputs(
        shuffled_interactions_csv, shuffled_summary_csv, shuffled_dir, feature_policy=policy,
    )

    for filename in ("fingerprints.csv", "screening.csv", "retention_detail.csv"):
        assert original_outputs[filename] == shuffled_outputs[filename], (
            f"{filename} differs after shuffling interaction-row input order "
            "under an active feature policy"
        )


def test_requirement_active_outputs_deterministic_after_row_shuffle(
    cid3152_receptor, cid3152_docking, cid3152_ligand, tmp_path,
):
    """Same shuffle-determinism proof, with an active required-feature
    policy -- requirement evaluation must not introduce any row-order
    sensitivity of its own."""

    original_dir = tmp_path / "original"
    shuffled_dir = tmp_path / "shuffled"
    original_dir.mkdir()
    shuffled_dir.mkdir()

    interactions_csv, summary_csv = _run_interactions(
        cid3152_receptor, cid3152_docking, cid3152_ligand, original_dir,
    )

    shuffled_interactions_csv = shuffled_dir / "interactions.csv"
    _shuffle_csv_rows(interactions_csv, shuffled_interactions_csv, seed=13)
    shuffled_summary_csv = shuffled_dir / "interactions.summary.csv"
    shuffled_summary_csv.write_bytes(summary_csv.read_bytes())

    requirement = FeatureRequirement(
        features=frozenset({"A:PHE295:hydrogen_bond", "A:TRP286:pi_stacking"}), mode="all",
    )

    original_outputs = _build_fingerprint_outputs(
        interactions_csv, summary_csv, original_dir, requirement=requirement,
    )
    shuffled_outputs = _build_fingerprint_outputs(
        shuffled_interactions_csv, shuffled_summary_csv, shuffled_dir, requirement=requirement,
    )

    for filename in ("fingerprints.csv", "screening.csv", "retention_detail.csv"):
        assert original_outputs[filename] == shuffled_outputs[filename], (
            f"{filename} differs after shuffling interaction-row input order "
            "under an active required-feature policy"
        )
