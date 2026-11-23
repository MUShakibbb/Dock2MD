"""
test_md_replicas.py

DD-139: replica planning is pure -- seed derivation and directory
layout, no simulation -- so it is tested directly, and the properties
that matter scientifically are asserted as properties rather than as
literal expected values.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from dock2md.md_replicas import build_replica_plan, resolve_replica_seeds


# ==========================================================
# Seeds
# ==========================================================


def test_single_replica_without_a_declared_seed_keeps_the_gromacs_sentinel():
    """
    The behaviour-preservation guarantee: a single-replica run must be
    exactly the run it always was, which means GROMACS's own `-1`
    randomize-per-run sentinel, not a Dock2MD-generated seed.
    """

    assert resolve_replica_seeds(1, None) == [-1]


def test_declared_seed_produces_consecutive_per_replica_seeds():
    """
    Consecutive rather than hashed, so a reader reproducing the work
    can see the relationship between the manuscript's stated seed and
    the per-replica values without running anything.
    """

    assert resolve_replica_seeds(3, 42) == [42, 43, 44]


def test_single_replica_with_a_declared_seed_uses_it_unchanged():
    assert resolve_replica_seeds(1, 42) == [42]


def test_multiple_replicas_without_a_declared_seed_get_recorded_seeds():
    """
    The real decision in this module. Handing every replica `-1` would
    produce independent trajectories whose seeds nobody ever learns --
    which defeats the point, since the guidelines ask for replicas AND
    for seeds to be disclosed. Drawing them here makes the set
    reproducible from the manifest alone.
    """

    seeds = resolve_replica_seeds(5, None)
    assert len(seeds) == 5
    assert -1 not in seeds
    assert all(seed > 0 for seed in seeds)


def test_generated_seeds_are_distinct():
    """
    Two replicas sharing a seed would run identical trajectories while
    being reported as independent samples -- an error that inflates
    apparent confidence and is invisible in the output.
    """

    seeds = resolve_replica_seeds(16, None)
    assert len(set(seeds)) == len(seeds)


def test_generated_seeds_stay_within_gromacs_signed_32_bit_range():
    for seed in resolve_replica_seeds(32, None):
        assert 0 < seed < 2**31


def test_zero_or_negative_replica_count_is_refused():
    with pytest.raises(ValueError):
        resolve_replica_seeds(0, None)


# ==========================================================
# Layout
# ==========================================================


def test_single_replica_writes_directly_into_the_workspace():
    """
    No `replica_01/` directory appears for a single-replica run. Every
    existing path, example and documented output layout stays valid --
    replica subdirectories exist only when there is more than one
    replica to keep apart.
    """

    plan = build_replica_plan(1, None, Path("/runs/out"))
    assert len(plan) == 1
    assert plan[0].workspace == Path("/runs/out")
    assert plan[0].index == 1


def test_multiple_replicas_get_zero_padded_sibling_directories():
    plan = build_replica_plan(3, 7, Path("/runs/out"))
    assert [spec.workspace for spec in plan] == [
        Path("/runs/out/replica_01"),
        Path("/runs/out/replica_02"),
        Path("/runs/out/replica_03"),
    ]
    assert [spec.seed for spec in plan] == [7, 8, 9]
    assert [spec.index for spec in plan] == [1, 2, 3]


def test_replica_directories_sort_correctly_beyond_nine():
    """
    Zero padding is not cosmetic: unpadded names sort `replica_10`
    before `replica_2`, which silently reorders every listing a reader
    compares replicas in.
    """

    plan = build_replica_plan(12, 1, Path("/runs/out"))
    names = [spec.workspace.name for spec in plan]
    assert names == sorted(names)
    assert names[-1] == "replica_12"


def test_label_matches_the_directory_name():
    plan = build_replica_plan(4, None, Path("/runs/out"))
    for spec in plan:
        assert spec.label == spec.workspace.name
