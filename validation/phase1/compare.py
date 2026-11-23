"""
compare.py

DD-146: the canonical comparison engine for provenance multiplication.

Two properties define this module.

**Canonical, not pairwise.** Every branch is compared against ONE
reference -- EP-2, the deposited co-crystal, whose chemistry and pose
are ground truth rather than derived. Seven branches therefore cost
seven comparisons, not the twenty-one that comparing every pair would
cost, and the count stays linear as entry points are added. Nothing is
lost by this: agreement with a common reference is transitive, so
"every branch agrees with every other" follows without ever computing
it.

**One comparator per domain.** `compare_chemistry`, `compare_topology`
and `compare_coordinates` are separate functions returning one uniform
result type, rather than a single `compare()` that grows a branch per
concern. That is what lets a report state which ORACLE failed -- "O2
failed" -- instead of the far less useful "the comparison failed".

Neither this module nor any comparator decides what a divergence
*means*: classification lives entirely in `taxonomy.py` (DD-146 P-5).
And nothing here opens a file -- comparators consume the normalized
records from `normalize.py` only (DD-146's normalization boundary).

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Optional, Sequence

from normalize import BranchResult, NormalizedLigand, NormalizedPose, NormalizedTopology
from taxonomy import (
    Finding,
    classify_chemistry_divergence,
    classify_coordinate_divergence,
    classify_topology_divergence,
)

#
# DD-146's coordinate-equivalence tolerance, defined ONCE, here. It
# absorbs PDB-to-SDF round-trip precision and nothing more -- it is not
# a conformational allowance. Deliberately not written into the
# invariant itself, so revising it never edits an invariant.
#
COORDINATE_EQUIVALENCE_TOLERANCE_A = 0.1

#
# A pose is "collapsed to the origin" when every heavy atom sits within
# this radius of (0,0,0) -- the DD-125 signature, where chemistry was
# correct and the ligand was placed nowhere. Checked separately from
# ordinary deviation because reporting it as a large RMSD would hide
# the specific, recognizable defect.
#
_ORIGIN_COLLAPSE_RADIUS_A = 1.0


@dataclass(frozen=True)
class ComparisonResult:
    """
    One branch's result for one oracle. Uniform across all three, so
    the report builder never special-cases a domain.

    `skipped` is not a failure: it records a branch that does not
    participate in this oracle by construction -- EP-6 carries no
    ligand, and pose-generating branches carry no O2 obligation. A
    report must be able to distinguish "did not apply" from "passed",
    or an absent check would read as evidence.

    `errored` is the third state, and it is neither of the other two
    (DD-145 audit). A branch whose builder RAISED did not decline to
    participate and did not disagree with the reference -- it could not
    be evaluated at all. `report.schema.json` has carried an `error`
    check status for exactly this since it was written ("`error` means
    the check itself could not run, which is not the same as the check
    failing"); until the audit it was unreachable, and a crashing
    builder instead aborted the whole run, destroying the evidence
    every other branch had already produced. Reporting it as `skipped`
    would be worse still: a skip asserts a deliberate decision, and
    labelling a crash as one is a false statement about why a check is
    missing.
    """

    oracle: str
    entry_point: str
    passed: bool
    skipped: bool = False
    skip_reason: Optional[str] = None
    findings: tuple[Finding, ...] = ()
    metrics: dict = field(default_factory=dict)
    errored: bool = False
    error_detail: Optional[str] = None


def _skip(oracle: str, entry_point: str, reason: str) -> ComparisonResult:
    return ComparisonResult(
        oracle=oracle, entry_point=entry_point, passed=True, skipped=True,
        skip_reason=reason,
    )


# ==========================================================
# O1 -- chemistry
# ==========================================================


def compare_chemistry(
    reference: NormalizedLigand, branch: BranchResult,
) -> ComparisonResult:
    """
    O1, zero tolerance. Every branch carries the same molecule by
    construction, so any difference is a defect rather than a
    judgement call -- which is the entire basis of provenance
    multiplication.

    Every diverging field produces its own finding rather than
    stopping at the first: a branch that lost both stereochemistry and
    a formal charge has two defects, and reporting one would hide the
    other.
    """

    if branch.ligand is None:
        return _skip("O1", branch.entry_point, "branch carries no ligand")

    diverging = branch.ligand.divergence_fields(reference)
    findings = tuple(
        classify_chemistry_divergence(
            name, getattr(reference, name), getattr(branch.ligand, name),
            entry_point=branch.entry_point,
        )
        for name in diverging
    )

    return ComparisonResult(
        oracle="O1", entry_point=branch.entry_point, passed=not findings,
        findings=findings,
        metrics={
            "canonical_smiles": branch.ligand.canonical_smiles,
            "diverging_field_count": len(diverging),
        },
    )


# ==========================================================
# O2 -- coordinates
# ==========================================================


def _heavy_atom_rmsd(
    reference: Sequence[tuple[float, float, float]],
    observed: Sequence[tuple[float, float, float]],
) -> float:
    total = sum(
        (a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2
        for a, b in zip(reference, observed)
    )
    return math.sqrt(total / len(reference))


def compare_coordinates(
    reference: NormalizedPose, branch: BranchResult,
) -> ComparisonResult:
    """
    O2, applied ONLY to pose-preserving branches.

    A branch with `pose is None` is outside this oracle by
    construction, not failing it -- EP-1 and EP-3 *generate* a pose,
    and comparing a docked pose against a crystal pose would silently
    convert this evidence run into a docking-accuracy benchmark, the
    exact scope the framework declines.

    Checks run most-specific first: non-finite coordinates, then
    origin collapse, then atom-count mismatch, then deviation. Each
    earlier check would otherwise surface as a meaningless RMSD.

    NOTE: this compares in the molecules' own atom order and does not
    yet apply symmetry correction. For a pose-PRESERVING branch the
    atom order should be preserved too, so order-sensitive comparison
    is correct here and a mismatch is itself a defect -- but adopting
    `spyrmsd` (per the framework roadmap) is required before this
    oracle is trusted on any branch where atom order may legitimately
    permute.
    """

    if branch.pose is None:
        #
        # Two distinct reasons a branch has no pose, and a report that
        # conflated them would mislabel the apo branch as
        # "pose-generating" -- which it is not; it has no ligand at all.
        #
        return _skip(
            "O2", branch.entry_point,
            "branch carries no ligand" if branch.ligand is None
            else "pose-generating branch: outside the coordinate oracle by construction",
        )

    observed = branch.pose.heavy_atom_coordinates

    if any(not math.isfinite(value) for point in observed for value in point):
        return ComparisonResult(
            oracle="O2", entry_point=branch.entry_point, passed=False,
            findings=(classify_coordinate_divergence(
                "nonfinite", "NaN or Inf present in a heavy-atom coordinate",
                entry_point=branch.entry_point,
            ),),
        )

    if observed and all(
        math.sqrt(x * x + y * y + z * z) < _ORIGIN_COLLAPSE_RADIUS_A
        for x, y, z in observed
    ):
        return ComparisonResult(
            oracle="O2", entry_point=branch.entry_point, passed=False,
            findings=(classify_coordinate_divergence(
                "origin_collapse",
                f"every heavy atom lies within {_ORIGIN_COLLAPSE_RADIUS_A} A of the "
                "origin; the ligand was placed nowhere rather than at its bound position",
                entry_point=branch.entry_point,
            ),),
        )

    if len(observed) != reference.atom_count:
        return ComparisonResult(
            oracle="O2", entry_point=branch.entry_point, passed=False,
            findings=(classify_coordinate_divergence(
                "atom_count",
                f"reference has {reference.atom_count} heavy atoms, branch has "
                f"{len(observed)}; no per-atom correspondence exists",
                entry_point=branch.entry_point,
            ),),
        )

    rmsd = _heavy_atom_rmsd(reference.heavy_atom_coordinates, observed)
    within_tolerance = rmsd <= COORDINATE_EQUIVALENCE_TOLERANCE_A

    return ComparisonResult(
        oracle="O2", entry_point=branch.entry_point, passed=within_tolerance,
        findings=() if within_tolerance else (classify_coordinate_divergence(
            "rmsd",
            f"heavy-atom RMSD {rmsd:.4f} A exceeds the coordinate-equivalence "
            f"tolerance of {COORDINATE_EQUIVALENCE_TOLERANCE_A} A",
            entry_point=branch.entry_point,
        ),),
        metrics={"heavy_atom_rmsd_A": round(rmsd, 4)},
    )


# ==========================================================
# O3 -- receptor topology
# ==========================================================


def compare_topology(
    reference: NormalizedTopology, branch: BranchResult,
) -> ComparisonResult:
    """
    O3, applied to every branch INCLUDING the apo one, which
    participates in this oracle alone. An apo entry point carries no
    ligand, so the only thing it can assert is that the receptor
    survived transformation unchanged -- which is a real assertion, not
    a degenerate case.
    """

    if branch.topology is None:
        return _skip("O3", branch.entry_point, "branch produced no receptor topology")

    diverging = branch.topology.divergence_fields(reference)
    findings = tuple(
        classify_topology_divergence(
            name, getattr(reference, name), getattr(branch.topology, name),
            entry_point=branch.entry_point,
        )
        for name in diverging
    )

    return ComparisonResult(
        oracle="O3", entry_point=branch.entry_point, passed=not findings,
        findings=findings,
        metrics={
            "chain_count": len(branch.topology.chain_ids),
            "residue_count": branch.topology.residue_count,
            "diverging_field_count": len(diverging),
        },
    )


# ==========================================================
# The canonical comparison engine
# ==========================================================


def compare_against_canonical(
    canonical: BranchResult, branches: Sequence[BranchResult],
) -> list[ComparisonResult]:
    """
    Run all three oracles for every branch against the canonical
    reference -- `O(N)` comparisons, one set per branch.

    The canonical branch is compared against itself too, deliberately.
    It must trivially pass, and a self-comparison that fails means the
    normalization or comparison logic is broken rather than any entry
    point being defective -- a cheap and worthwhile control.
    """

    if canonical.ligand is None or canonical.pose is None:
        raise ValueError(
            f"The canonical reference branch '{canonical.entry_point}' must carry both "
            "a ligand and a pose: it supplies the ground truth for O1 and O2. "
            "EP-2 (the deposited co-crystal) is the intended reference."
        )

    results: list[ComparisonResult] = []
    for branch in branches:
        results.append(compare_chemistry(canonical.ligand, branch))
        results.append(compare_coordinates(canonical.pose, branch))
        if canonical.topology is not None:
            results.append(compare_topology(canonical.topology, branch))
    return results
