"""
Integration tests for feature-policy flag propagation through the real
CID 3152 pipeline: `screen` and standalone `fingerprint` must resolve
equivalent filter definitions identically (one shared `FeaturePolicy`
abstraction reaching `build_fingerprints()` through both paths), and
`screen`'s reference-policy-empty rejection must fire before any
comparison/screening/retention-detail output is written.

Real PLIP throughout -- never mocked.
"""

from __future__ import annotations

import csv

import pytest

from dock2md.exceptions import FingerprintDatasetError, ScreenError
from dock2md.fingerprint_engine import FingerprintEngine
from dock2md.interactions_engine import InteractionsEngine
from dock2md.retention import FeatureRequirement
from dock2md.screen_engine import ScreenEngine
from dock2md.utils import FingerprintConfig, InteractionsConfig, ScreenConfig, resolve_feature_policy


def test_screen_and_standalone_fingerprint_resolve_equivalent_policy_identically(
    cid3152_receptor, cid3152_docking, cid3152_ligand, tmp_path,
):
    policy = resolve_feature_policy(include_types=frozenset({"hydrogen_bond"}))

    # Standalone path: interactions -> fingerprint, same policy.
    standalone_dir = tmp_path / "standalone"
    standalone_dir.mkdir()
    interactions_csv = standalone_dir / "interactions.csv"
    InteractionsEngine(InteractionsConfig(
        receptor=cid3152_receptor, docking=cid3152_docking, csv_output=interactions_csv,
        ligand=cid3152_ligand, poses="1",
    )).run()

    fingerprints_csv = standalone_dir / "fingerprints.csv"
    FingerprintEngine(FingerprintConfig(
        interactions_csv=interactions_csv,
        summary_csv=standalone_dir / "interactions.summary.csv",
        output=fingerprints_csv,
        feature_policy=policy,
    )).run()

    with fingerprints_csv.open(newline="", encoding="utf-8") as handle:
        standalone_row = next(csv.DictReader(handle))

    # screen path: one command, same policy.
    screen_dir = tmp_path / "screen"
    ScreenEngine(ScreenConfig(
        receptor=cid3152_receptor, docking=cid3152_docking, output_directory=screen_dir,
        reference_id="3152", reference_pose=1,
        ligand=cid3152_ligand, poses="1",
        feature_policy=policy,
    )).run()

    with (screen_dir / "fingerprints.csv").open(newline="", encoding="utf-8") as handle:
        screen_row = next(csv.DictReader(handle))

    assert standalone_row["feature_policy"] == screen_row["feature_policy"] == "types=hydrogen_bond;residues=*"
    assert standalone_row["feature_policy_id"] == screen_row["feature_policy_id"] == policy.policy_id
    assert standalone_row["features"] == screen_row["features"] == "A:PHE295:hydrogen_bond"


def test_screen_rejects_ok_status_reference_filtered_to_empty(
    cid3152_receptor, cid3152_docking, cid3152_ligand, tmp_path,
):
    #
    # CID 3152's only salt_bridge/metal_complex/halogen_bond/pi_cation/
    # water_bridge features: none exist (established baseline is 1
    # hydrogen_bond / 9 hydrophobic / 2 pi_stacking) -- so restricting
    # to salt_bridge-only filters the real, "ok"-status reference to a
    # real, empty fingerprint, exercising the new rejection path.
    #
    policy = resolve_feature_policy(include_types=frozenset({"salt_bridge"}))

    config = ScreenConfig(
        receptor=cid3152_receptor, docking=cid3152_docking, output_directory=tmp_path / "out",
        reference_id="3152", reference_pose=1,
        ligand=cid3152_ligand, poses="1",
        feature_policy=policy,
    )

    with pytest.raises((FingerprintDatasetError, ScreenError), match="EMPTY fingerprint"):
        ScreenEngine(config).run()


def test_screen_and_standalone_fingerprint_resolve_equivalent_requirement_identically(
    cid3152_receptor, cid3152_docking, cid3152_ligand, tmp_path,
):
    requirement = FeatureRequirement(
        features=frozenset({"A:PHE295:hydrogen_bond", "A:TRP286:pi_stacking"}), mode="all",
    )

    # Standalone path.
    standalone_dir = tmp_path / "standalone"
    standalone_dir.mkdir()
    interactions_csv = standalone_dir / "interactions.csv"
    InteractionsEngine(InteractionsConfig(
        receptor=cid3152_receptor, docking=cid3152_docking, csv_output=interactions_csv,
        ligand=cid3152_ligand, poses="1",
    )).run()

    standalone_screening_csv = standalone_dir / "screening.csv"
    FingerprintEngine(FingerprintConfig(
        interactions_csv=interactions_csv,
        summary_csv=standalone_dir / "interactions.summary.csv",
        output=standalone_dir / "fingerprints.csv",
        reference_id="3152", reference_pose=1,
        screening=standalone_screening_csv,
        requirement=requirement,
    )).run()

    with standalone_screening_csv.open(newline="", encoding="utf-8") as handle:
        standalone_row = next(csv.DictReader(handle))

    # screen path.
    screen_dir = tmp_path / "screen"
    ScreenEngine(ScreenConfig(
        receptor=cid3152_receptor, docking=cid3152_docking, output_directory=screen_dir,
        reference_id="3152", reference_pose=1,
        ligand=cid3152_ligand, poses="1",
        requirement=requirement,
    )).run()

    with (screen_dir / "screening.csv").open(newline="", encoding="utf-8") as handle:
        screen_row = next(csv.DictReader(handle))

    assert (
        standalone_row["requirement_policy"] == screen_row["requirement_policy"]
        == "features=A:PHE295:hydrogen_bond,A:TRP286:pi_stacking;mode=all"
    )
    assert (
        standalone_row["requirement_policy_id"] == screen_row["requirement_policy_id"]
        == requirement.requirement_policy_id
    )
    assert standalone_row["required_feature_pass"] == screen_row["required_feature_pass"] == "True"
