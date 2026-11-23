"""
pharmacophore_query.py

DD-385: a consensus pharmacophore query from the docked poses of a set of
compounds, written as a Pharmit query file (`pharmacophore.json`) and a
table of the same features (`pharmacophore_features.csv`), for
`dock2md export-dataset --pharmacophore`.

Every point is one PLIP interaction of one docked pose (DD-361's
coordinates). Points of the same Pharmit class that lie together across
many compounds become one feature; a feature is kept when enough of the
compounds have it. When MD occupancy is joined (DD-384) each feature also
carries the residue-level occupancy of the contacts behind it.

Responsibilities
----------------
* Deterministic: the same points always give the same file.
* Write only what Pharmit's parser reads, with the class names it knows
  (dkoes/pharmit `src/pharmarec.cpp`, `web/examples/cox2.json`).
* Refuse rather than write a query nothing supports.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import csv
import heapq
import math
from dataclasses import dataclass, field
from typing import Callable, Optional

from .exceptions import ModelDatasetError

# Our ligand roles (DD-361) -> Pharmit's class names. Pharmit has no halogen
# or metal class; those points are left out and counted.
PHARMIT_CLASS = {
    "donor": "HydrogenDonor",
    "acceptor": "HydrogenAcceptor",
    "hydrophobic": "Hydrophobic",
    "aromatic": "Aromatic",
    "positive": "PositiveIon",
    "negative": "NegativeIon",
}
# The radii Pharmit's own example queries use per class (cox2.json,
# 2f4j.query); a feature's sphere is never tighter than these.
RADIUS_FLOOR = {
    "HydrogenDonor": 0.5, "HydrogenAcceptor": 0.5, "Hydrophobic": 1.0,
    "Aromatic": 1.1, "PositiveIon": 0.75, "NegativeIon": 0.75,
}
RADIUS_CAP = 1.5
CLUSTER_RADIUS = 1.5
# Only donor/acceptor get a direction: Pharmit's aromatic vector is a ring
# normal, which an interaction's partner point is not.
VECTOR_CLASSES = {"HydrogenDonor", "HydrogenAcceptor"}

FEATURE_FIELDNAMES = (
    "feature_id", "pharmit_name", "feature_type", "x", "y", "z", "radius",
    "enabled", "support_compounds", "support_fraction", "n_points", "residues",
    "md_compounds", "residue_occupancy_mean", "svector_x", "svector_y", "svector_z",
)


@dataclass
class _Point:
    index: int
    identifier: str
    pharmit: str
    feature_type: str
    xyz: tuple
    partner: Optional[tuple]
    feature_key: str
    residue: str
    water_bridge: bool


@dataclass
class Feature:
    pharmit: str
    feature_type: str
    centre: tuple
    radius: float
    members: list = field(default_factory=list)
    compounds: tuple = ()
    svector: Optional[tuple] = None
    support_fraction: float = 0.0
    md_compounds: int = 0
    residue_occupancy_mean: Optional[float] = None
    enabled: bool = False


@dataclass
class PharmacophoreResult:
    features: list
    population: int
    population_rule: str
    points_used: int
    points_without_class: dict
    clusters_found: int
    dropped_overlapping: int
    below_support: int


def _distance(a, b) -> float:
    return math.dist(a, b)


def _mean(vectors):
    n = len(vectors)
    return tuple(sum(v[i] for v in vectors) / n for i in range(3))


def _unit(vector) -> Optional[tuple]:
    norm = math.sqrt(sum(c * c for c in vector))
    return None if norm < 1e-6 else tuple(c / norm for c in vector)


def _float_or_none(values) -> Optional[tuple]:
    if any(v in ("", None) for v in values):
        return None
    return tuple(float(v) for v in values)


def _neighbours(members: list) -> dict[int, list]:
    """Every member's same-class points within `CLUSTER_RADIUS` (itself
    included), in `members` order. A grid of `CLUSTER_RADIUS` cells means
    only the 27 surrounding cells are searched."""

    def cell(xyz):
        return tuple(math.floor(c / CLUSTER_RADIUS) for c in xyz)

    grid: dict[tuple, list] = {}
    for position, p in enumerate(members):
        grid.setdefault(cell(p.xyz), []).append((position, p))
    neighbours = {}
    for p in members:
        cx, cy, cz = cell(p.xyz)
        near = [
            item
            for dx in (-1, 0, 1) for dy in (-1, 0, 1) for dz in (-1, 0, 1)
            for item in grid.get((cx + dx, cy + dy, cz + dz), ())
            if _distance(p.xyz, item[1].xyz) <= CLUSTER_RADIUS
        ]
        neighbours[p.index] = [q for _, q in sorted(near, key=lambda item: item[0])]
    return neighbours


def _cluster(members: list) -> list[list]:
    """
    Greedy clustering: the unassigned point whose neighbourhood holds the
    most compounds, among the points still unassigned, seeds the next
    cluster of all its unassigned neighbours. Ties break on position, then
    identifier, feature key and index, so the result is deterministic.

    Each point's support is kept up to date as points are assigned and the
    best seed is taken from a heap whose stale entries are skipped, so the
    cost grows with the number of neighbour pairs, not with its square.
    """

    neighbours = _neighbours(members)
    by_index = {p.index: p for p in members}
    # For each point, how many of its unassigned neighbours each compound has.
    per_compound: dict[int, dict[str, int]] = {}
    support: dict[int, int] = {}
    for p in members:
        counts: dict[str, int] = {}
        for q in neighbours[p.index]:
            counts[q.identifier] = counts.get(q.identifier, 0) + 1
        per_compound[p.index] = counts
        support[p.index] = len(counts)

    def key(p):
        return (-support[p.index], p.xyz, p.identifier, p.feature_key, p.index)

    heap = [key(p) for p in members]
    heapq.heapify(heap)
    remaining = set(by_index)
    clusters = []
    while remaining:
        entry = heapq.heappop(heap)
        index = entry[-1]
        if index not in remaining or -entry[0] != support[index]:
            continue  # assigned already, or its support has dropped since
        cluster = [q for q in neighbours[index] if q.index in remaining]
        for q in cluster:
            remaining.discard(q.index)
        for q in cluster:
            for p in neighbours[q.index]:
                if p.index not in remaining:
                    continue
                counts = per_compound[p.index]
                counts[q.identifier] -= 1
                if counts[q.identifier] == 0:
                    del counts[q.identifier]
                    support[p.index] -= 1
                    heapq.heappush(heap, key(p))
        clusters.append(cluster)
    return clusters


def build_pharmacophore(
    point_rows: list[dict],
    population: set[str],
    population_rule: str,
    *,
    min_support: float,
    max_enabled: int,
    md_occupancy: Optional[Callable[[str, int, str], Optional[float]]] = None,
    simulated: Optional[set] = None,
) -> PharmacophoreResult:
    """
    `point_rows` are `pharmacophore_points.csv` rows; only pose 1 of a
    compound in `population` is used. `md_occupancy(identifier, pose,
    feature_key)` returns the joined occupancy or None (DD-384).
    """

    if not population:
        raise ModelDatasetError("No compound is available to build a pharmacophore from.")

    points, without_class = [], {}
    for index, row in enumerate(point_rows):
        if str(row["pose"]) != "1" or row["identifier"] not in population:
            continue
        pharmit = PHARMIT_CLASS.get(row["feature_type"])
        if pharmit is None:
            without_class[row["feature_type"]] = without_class.get(row["feature_type"], 0) + 1
            continue
        points.append(_Point(
            index=index, identifier=row["identifier"], pharmit=pharmit,
            feature_type=row["feature_type"],
            xyz=(float(row["x"]), float(row["y"]), float(row["z"])),
            partner=_float_or_none((row["partner_x"], row["partner_y"], row["partner_z"])),
            feature_key=row["feature_key"],
            residue=f"{row['protein_chain']}:{row['protein_resname']}{row['protein_resnum']}",
            water_bridge=row["interaction_type"] == "water_bridge",
        ))

    clusters = []
    for pharmit in sorted({p.pharmit for p in points}):
        clusters += [(pharmit, c) for c in _cluster([p for p in points if p.pharmit == pharmit])]

    candidates = []
    for pharmit, cluster in clusters:
        by_compound: dict[str, list] = {}
        for p in cluster:
            by_compound.setdefault(p.identifier, []).append(p)
        # Average within each compound first, so one compound with many
        # contacts does not pull the centre to itself.
        centre = _mean([_mean([p.xyz for p in ps]) for ps in by_compound.values()])
        rms = math.sqrt(sum(_distance(p.xyz, centre) ** 2 for p in cluster) / len(cluster))
        feature = Feature(
            pharmit=pharmit, feature_type=cluster[0].feature_type, centre=centre,
            radius=round(min(RADIUS_CAP, max(RADIUS_FLOOR[pharmit], rms)), 2),
            members=cluster, compounds=tuple(sorted(by_compound)),
            support_fraction=len(by_compound) / len(population),
        )
        if pharmit in VECTOR_CLASSES:
            per_compound = []
            for ps in by_compound.values():
                directions = [
                    _unit(tuple(b - a for a, b in zip(p.xyz, p.partner)))
                    for p in ps if p.partner is not None and not p.water_bridge
                ]
                directions = [d for d in directions if d is not None]
                if directions:
                    per_compound.append(_mean(directions))
            if per_compound:
                feature.svector = _unit(_mean(per_compound))
        if md_occupancy is not None and simulated:
            per_compound = []
            for identifier, ps in by_compound.items():
                if (identifier, 1) not in simulated:
                    continue
                values = [md_occupancy(identifier, 1, p.feature_key) for p in ps]
                values = [v for v in values if v is not None]
                if values:
                    per_compound.append(sum(values) / len(values))
            feature.md_compounds = len(per_compound)
            if per_compound:
                feature.residue_occupancy_mean = round(sum(per_compound) / len(per_compound), 4)
        candidates.append(feature)

    ordered = sorted(
        candidates,
        key=lambda f: (-len(f.compounds), f.pharmit, f.centre),
    )
    kept, dropped = [], 0
    for feature in ordered:
        if any(k.pharmit == feature.pharmit and _distance(k.centre, feature.centre) < CLUSTER_RADIUS
               for k in kept):
            dropped += 1
            continue
        kept.append(feature)
    supported = [f for f in kept if f.support_fraction >= min_support]
    below = len(kept) - len(supported)
    if not supported:
        raise ModelDatasetError(
            f"No pharmacophore feature is shared by at least {min_support:.0%} of the "
            f"{len(population)} compound(s) it is built from ({population_rule}).",
            fix_suggestion="Lower --pharmacophore-min-support, or check the poses.",
        )
    for rank, feature in enumerate(supported):
        feature.enabled = rank < max_enabled

    return PharmacophoreResult(
        features=supported, population=len(population), population_rule=population_rule,
        points_used=len(points), points_without_class=dict(sorted(without_class.items())),
        clusters_found=len(clusters), dropped_overlapping=dropped, below_support=below,
    )


def pharmit_query(result: PharmacophoreResult) -> dict:
    """The Pharmit query: only the keys its point reader and web client use."""

    points = []
    for feature in result.features:
        x, y, z = (round(c, 3) for c in feature.centre)
        point = {
            "name": feature.pharmit,
            "hasvec": feature.svector is not None,
            "x": x, "y": y, "z": z,
            "radius": feature.radius,
            "enabled": feature.enabled,
            # The direction is written but left off: what Pharmit's vector
            # means relative to a partner atom was not verified (DD-385).
            "vector_on": 0,
            "svector": None if feature.svector is None else {
                axis: round(value, 4) for axis, value in zip("xyz", feature.svector)
            },
            "minsize": "",
            "maxsize": "",
            "selected": False,
        }
        points.append(point)
    return {"points": points}


def write_feature_table(result: PharmacophoreResult, path) -> None:
    with open(path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=FEATURE_FIELDNAMES)
        writer.writeheader()
        for number, feature in enumerate(result.features, start=1):
            vector = feature.svector or ("", "", "")
            writer.writerow({
                "feature_id": f"F{number:02d}",
                "pharmit_name": feature.pharmit,
                "feature_type": feature.feature_type,
                "x": round(feature.centre[0], 3), "y": round(feature.centre[1], 3),
                "z": round(feature.centre[2], 3),
                "radius": feature.radius,
                "enabled": 1 if feature.enabled else 0,
                "support_compounds": len(feature.compounds),
                "support_fraction": round(feature.support_fraction, 4),
                "n_points": len(feature.members),
                "residues": ";".join(sorted({p.residue for p in feature.members})),
                "md_compounds": feature.md_compounds,
                "residue_occupancy_mean": (
                    "" if feature.residue_occupancy_mean is None else feature.residue_occupancy_mean
                ),
                "svector_x": vector[0] if vector[0] == "" else round(vector[0], 4),
                "svector_y": vector[1] if vector[1] == "" else round(vector[1], 4),
                "svector_z": vector[2] if vector[2] == "" else round(vector[2], 4),
            })
