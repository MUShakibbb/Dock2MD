"""
test_interaction_occupancy.py

DD-100 Tier B: pure-Python validation of `compute_interaction_occupancy`
-- built entirely from hand-constructed `InteractionFingerprint` objects
(no PLIP, no MDAnalysis, no GROMACS), since this module only aggregates
data `TrajectoryInteractionAnalyzer` already computed elsewhere (its own
real-PLIP-backed correctness is covered by
tests/integration/test_analysis_engine_real.py).
"""

from __future__ import annotations

from pathlib import Path

from dock2md.fingerprint import FeaturePolicy, InteractionFingerprint
from dock2md.interaction_occupancy import (
    compute_interaction_occupancy,
    write_interaction_occupancy_by_type_csv,
    write_interaction_occupancy_csv,
)
from dock2md.trajectory_interactions import TrajectoryInteractionResult

_POLICY = FeaturePolicy.default()


def _fingerprint(pose: int, features: frozenset[str]) -> InteractionFingerprint:
    return InteractionFingerprint(
        identifier="c1", pose=pose, score_value=None, features=features,
        chemistry_basis="reference_chemistry", ligand_source=None,
        feature_policy_id=_POLICY.policy_id, feature_policy=_POLICY.policy_string,
    )


def _result(fingerprints: dict[int, InteractionFingerprint]) -> TrajectoryInteractionResult:
    frame_indices = tuple(sorted(fingerprints))
    return TrajectoryInteractionResult(
        identifier="c1", reference_frame=frame_indices[0],
        frame_indices=frame_indices,
        times_ps=tuple(float(i) for i in frame_indices),
        fingerprints=fingerprints,
        retention_by_frame={i: None for i in frame_indices},
    )


def test_occupancy_fraction_relative_to_frames_actually_analyzed():
    result = _result({
        0: _fingerprint(0, frozenset({"A:LYS42:hydrogen_bond", "A:ASP67:salt_bridge"})),
        1: _fingerprint(1, frozenset({"A:LYS42:hydrogen_bond"})),
        2: _fingerprint(2, frozenset()),
    })

    entries = compute_interaction_occupancy(result)
    by_key = {(e.residue, e.interaction_type): e for e in entries}

    hbond = by_key[("A:LYS42", "hydrogen_bond")]
    assert hbond.frame_count == 2
    assert hbond.occupancy_fraction == 2 / 3

    salt_bridge = by_key[("A:ASP67", "salt_bridge")]
    assert salt_bridge.frame_count == 1
    assert salt_bridge.occupancy_fraction == 1 / 3


def test_occupancy_sorted_highest_first():
    result = _result({
        0: _fingerprint(0, frozenset({"A:LYS42:hydrogen_bond"})),
        1: _fingerprint(1, frozenset({"A:LYS42:hydrogen_bond", "A:ASP67:salt_bridge"})),
    })
    entries = compute_interaction_occupancy(result)
    assert entries[0].residue == "A:LYS42"
    assert entries[0].occupancy_fraction == 1.0
    assert entries[1].residue == "A:ASP67"
    assert entries[1].occupancy_fraction == 0.5


def test_empty_trajectory_produces_no_entries():
    result = _result({0: _fingerprint(0, frozenset())})
    entries = compute_interaction_occupancy(result)
    assert entries == ()


def test_write_combined_and_per_type_csv(tmp_path: Path):
    result = _result({
        0: _fingerprint(0, frozenset({"A:LYS42:hydrogen_bond", "A:ASP67:salt_bridge"})),
        1: _fingerprint(1, frozenset({"A:LYS42:hydrogen_bond"})),
    })
    entries = compute_interaction_occupancy(result)

    combined_path = tmp_path / "interaction_occupancy.csv"
    write_interaction_occupancy_csv(entries, combined_path)
    combined_lines = combined_path.read_text().splitlines()
    assert combined_lines[0] == "residue,interaction_type,frame_count,occupancy_fraction"
    assert len(combined_lines) == 3  # header + 2 entries

    written = write_interaction_occupancy_by_type_csv(entries, tmp_path / "occupancy")
    assert set(written) == {"hydrogen_bond", "salt_bridge"}
    hbond_lines = written["hydrogen_bond"].read_text().splitlines()
    assert hbond_lines[0] == "residue,frame_count,occupancy_fraction"
    assert hbond_lines[1] == "A:LYS42,2,1.0000"
