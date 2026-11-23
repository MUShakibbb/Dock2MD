"""
interaction_occupancy.py

DD-100 Tier B: per-residue, per-interaction-type occupancy tables,
derived entirely from `TrajectoryInteractionResult`'s existing
per-frame PLIP fingerprints (trajectory_interactions.py) -- no new PLIP
calls, no new analyzer. `TrajectoryInteractionAnalyzer` remains the
single source of truth for which interactions exist at each frame;
this module only aggregates that already-computed data into the
finer-grained, publication-style tables researchers actually want
(e.g. "LYS42 / hydrogen_bond / 91%" rather than one aggregate
persistence percentage collapsing every interaction type together).

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import csv
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path

from .trajectory_interactions import TrajectoryInteractionResult


@dataclass(frozen=True, slots=True)
class OccupancyEntry:
    residue: str
    interaction_type: str
    frame_count: int
    occupancy_fraction: float


def compute_interaction_occupancy(result: TrajectoryInteractionResult) -> tuple[OccupancyEntry, ...]:
    """
    Splits each analyzed frame's canonical feature keys (format
    `"{chain}:{resname}{resnum}:{interaction_type}"`, from
    `fingerprint.canonical_feature_key` -- reversed here, never
    re-derived independently) into (residue, interaction_type) pairs,
    counts how many analyzed frames each pair appears in, and reports
    occupancy as a fraction of frames actually analyzed
    (`len(result.frame_indices)`) -- not the trajectory's total frame
    count, since `frame_stride` may have skipped frames and occupancy
    must be relative to what was actually observed.
    """

    total_frames = len(result.frame_indices)
    if total_frames == 0:
        return ()

    counts: dict[tuple[str, str], int] = defaultdict(int)
    for frame_index in result.frame_indices:
        fp = result.fingerprints[frame_index]
        for feature in fp.features:
            residue, interaction_type = _split_feature_key(feature)
            counts[(residue, interaction_type)] += 1

    entries = [
        OccupancyEntry(
            residue=residue, interaction_type=interaction_type,
            frame_count=count, occupancy_fraction=count / total_frames,
        )
        for (residue, interaction_type), count in counts.items()
    ]
    entries.sort(key=lambda e: (-e.occupancy_fraction, e.residue, e.interaction_type))
    return tuple(entries)


def _split_feature_key(feature: str) -> tuple[str, str]:
    """
    Reverses `fingerprint.canonical_feature_key`'s own format
    (`"{chain}:{resname}{resnum}:{interaction_type}"`) -- the residue
    portion is kept as `"{chain}:{resname}{resnum}"`, matched exactly
    to that function's own contract.
    """

    parts = feature.split(":")
    if len(parts) != 3:
        raise ValueError(f"Malformed canonical feature key: {feature!r}")
    chain, residue_part, interaction_type = parts
    return f"{chain}:{residue_part}", interaction_type


def write_interaction_occupancy_csv(entries: tuple[OccupancyEntry, ...], path: Path) -> None:
    """One row per (residue, interaction_type) -- the full, combined table."""

    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["residue", "interaction_type", "frame_count", "occupancy_fraction"])
        for entry in entries:
            writer.writerow([
                entry.residue, entry.interaction_type,
                entry.frame_count, f"{entry.occupancy_fraction:.4f}",
            ])


def write_interaction_occupancy_by_type_csv(
    entries: tuple[OccupancyEntry, ...], workspace: Path,
) -> dict[str, Path]:
    """
    One CSV per interaction type (`hydrogen_bond_occupancy.csv`,
    `salt_bridge_occupancy.csv`, ...) -- the per-type occupancy tables
    DD-100 asked for, rather than one combined file a reader has to
    filter themselves.
    """

    workspace = Path(workspace)
    workspace.mkdir(parents=True, exist_ok=True)

    by_type: dict[str, list[OccupancyEntry]] = defaultdict(list)
    for entry in entries:
        by_type[entry.interaction_type].append(entry)

    written: dict[str, Path] = {}
    for interaction_type, type_entries in by_type.items():
        path = workspace / f"{interaction_type}_occupancy.csv"
        with path.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.writer(handle)
            writer.writerow(["residue", "frame_count", "occupancy_fraction"])
            for entry in type_entries:
                writer.writerow([entry.residue, entry.frame_count, f"{entry.occupancy_fraction:.4f}"])
        written[interaction_type] = path
    return written
