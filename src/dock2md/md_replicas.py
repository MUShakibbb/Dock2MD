"""
md_replicas.py

DD-139: replica planning -- how many independent simulations to run
from one prepared system, where each writes, and what seed each uses.

Why replicas are a first-class concept
--------------------------------------
A single MD trajectory is one sample. JCIM's reporting guidelines
require at least three replica simulations, "ideally starting from
different coordinates and velocities", with the statistical variance
discussed; the reproducibility checklists ask the same in their
convergence section (at least three simulations per condition, with
evidence that results do not depend on the initial configuration).
Before this entry Dock2MD could produce exactly one trajectory per
invocation, so a user following those guidelines had to orchestrate
replicas outside the tool -- and Dock2MD's own provenance then
described one run of three as if it were the whole study.

What "independent" means here, precisely
----------------------------------------
Replicas share the prepared system (same topology, same solvated box,
same ions) and differ in their initial velocities, which are drawn
fresh per replica from the Maxwell-Boltzmann distribution at the
target temperature using that replica's own seed. This is the standard
minimum form of independence and the one a single prepared system can
express honestly. It is deliberately NOT described as "different
starting coordinates": generating genuinely distinct starting
conformations is a separate scientific decision (which conformations?
from where?) that belongs to the user, not to a replica counter.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import random
from dataclasses import dataclass
from pathlib import Path
from typing import Optional

# GROMACS's own "randomize this run" sentinel for `gen-seed`.
_RANDOMIZE_SENTINEL = -1

# Upper bound for a generated seed. `gen-seed` is a signed 32-bit
# integer in GROMACS, so seeds are drawn below 2**31 - 1 to stay
# representable regardless of platform.
_MAX_SEED = 2**31 - 1


@dataclass(frozen=True, slots=True)
class ReplicaSpec:
    """
    One replica's identity: which number it is, where it writes, and
    the seed its initial velocities are generated from.

    `index` is 1-based because it appears in directory names and in
    provenance that a reader compares against a manuscript.
    """

    index: int
    workspace: Path
    seed: int

    @property
    def label(self) -> str:
        return f"replica_{self.index:02d}"


def resolve_replica_seeds(replicas: int, declared_seed: Optional[int]) -> list[int]:
    """
    One seed per replica.

    Three cases, and the third is the one with a real decision in it.

    * **One replica, no declared seed** -- returns GROMACS's own `-1`
      sentinel, exactly as before this module existed. A single-replica
      run must be bit-for-bit the run it always was.
    * **Declared seed** -- replica *k* uses `seed + k - 1`. Consecutive
      rather than hashed, so the relationship between a manuscript's
      stated seed and the actual per-replica values is obvious to a
      reader reproducing the work.
    * **More than one replica, no declared seed** -- Dock2MD draws
      distinct seeds itself and records them, rather than handing every
      replica `-1`. Passing `-1` would produce genuinely independent
      replicas whose seeds nobody ever learns, which defeats the reason
      the replicas were requested: the guidelines ask for replicas
      *and* for the seeds to be disclosed. Drawing them here makes the
      whole set's initial velocities reproducible from the run manifest
      alone (not its trajectories; `ld-seed` is left at -1, DN-026). This changes
      no existing behaviour, because multi-replica runs did not exist
      before.

    Generated seeds are distinct by construction. Two replicas sharing
    a seed would start from identical velocities while being reported as
    independent samples -- an error that inflates apparent confidence
    and is invisible in the output.
    """

    if replicas < 1:
        raise ValueError(f"replicas must be at least 1, got {replicas}")

    if declared_seed is not None:
        return [declared_seed + offset for offset in range(replicas)]

    if replicas == 1:
        return [_RANDOMIZE_SENTINEL]

    rng = random.SystemRandom()
    seeds: list[int] = []
    seen: set[int] = set()
    while len(seeds) < replicas:
        candidate = rng.randrange(1, _MAX_SEED)
        if candidate not in seen:
            seen.add(candidate)
            seeds.append(candidate)
    return seeds


def replica_workspaces(replicas: int, workspace: Path) -> list[Path]:
    """
    Where each replica writes -- the one place that layout is decided.

    Needs no seeds, so a caller that only wants to LOCATE a finished
    run's outputs (the CLI announcing its reports) does not draw random
    seeds it will never use.
    """

    if replicas == 1:
        return [workspace]
    return [workspace / f"replica_{i:02d}" for i in range(1, replicas + 1)]


def build_replica_plan(
    replicas: int, declared_seed: Optional[int], workspace: Path,
) -> list[ReplicaSpec]:
    """
    The full replica layout for one run.

    A single-replica run writes directly into `workspace`, exactly
    where it always has -- no `replica_01/` directory appears, and no
    existing path, tool, or documented output layout changes. Replica
    subdirectories exist only when there is genuinely more than one
    replica to keep apart.
    """

    seeds = resolve_replica_seeds(replicas, declared_seed)
    return [
        ReplicaSpec(index=i, workspace=replica_workspace, seed=seed)
        for i, (replica_workspace, seed) in enumerate(
            zip(replica_workspaces(replicas, workspace), seeds), start=1,
        )
    ]
