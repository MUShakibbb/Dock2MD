"""
symmetry_rmsd.py

Symmetry-corrected heavy-atom RMSD, as a package capability.

Why this exists
---------------
DD-214 measured that this package's redocking RMSD
(`redocking_validation._heavy_atom_rmsd`) pairs atoms by index and so
charges the full displacement between two chemically interchangeable
atoms when a pose places an automorphic substituent in the equivalent-
but-swapped orientation. On real corpus ligands that artefact reaches
1.190 A -- more than the entire `REDOCKING_RMSD_EXCELLENT_A` band --
against a molecule compared with itself.

This module does NOT fix that gate. Changing a shipped scientific gate
is DD-214's business and is deliberately still open there. What this
provides is the measurement itself, so that validation work, benchmarks
and any eventual fix all call one implementation instead of each
growing their own.

That is the point of it being here rather than in a harness: a benchmark
script that imports spyrmsd to compute what an oracle should own is the
"validate around the package instead of through it" smell, and a
symmetry-corrected number produced by a one-off script is not evidence
about this package's capability.

What it deliberately does NOT do
--------------------------------
No thresholds, no verdicts, no EXCELLENT/ACCEPTABLE banding. Those
belong to the shipped gate. This returns measurements and lets the
caller decide what they mean -- the same separation DD-206/DD-207 draw
between a grade and a requirement.

It also never guesses. Two molecules that are not the same species have
no meaningful symmetry-corrected RMSD between them, so that is refused
rather than answered with a number that would look ordinary.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import logging
from dataclasses import dataclass
from typing import Any

from .dependency_tracking import record_use
from .exceptions import Dock2MDError

logger = logging.getLogger(__name__)

# An automorphism search on a highly symmetric molecule is combinatorial.
# Real corpus ligands sit far below this (ritonavir, the most symmetric
# measured, has 16), so a molecule that exceeds it is a signal that
# something is wrong with the input rather than a case to spend minutes
# on.
MAX_AUTOMORPHISM_SEARCH = 100_000


class SymmetryRMSDError(Dock2MDError):
    """
    A symmetry-corrected RMSD could not be computed. Raised rather than
    returning a sentinel or a plain index-paired fallback: a caller that
    silently received the uncorrected number would be getting exactly
    the quantity DD-214 filed against, under a name promising it had
    been corrected.

    The base class means only that a symmetry-corrected RMSD could not be
    produced. It deliberately says nothing about WHY, because its two
    subclasses disagree on that and a caller catching the base class must
    not assume either:

      * SymmetryRMSDError raised directly means a statement about the
        CHEMISTRY of a particular reference/pose pair -- a heavy-atom count
        mismatch, differing elemental composition, missing coordinates, or
        an automorphism search too large to complete. Those are properties
        of the data, they differ pose to pose, and refusing them is the
        point.
      * SymmetryRMSDUnavailableError means the computation could not be
        ATTEMPTED in this environment, which is knowable before any ligand
        is read, applies to every pose in the run, and is not a finding
        about any ligand pair.

    Catching this base class therefore catches BOTH. A caller that needs
    the chemistry-only meaning must catch SymmetryRMSDError and re-raise
    SymmetryRMSDUnavailableError first -- as redocking_validation.py does.
    """


class SymmetryRMSDUnavailableError(SymmetryRMSDError):
    """Raised when a symmetry-corrected RMSD path lacks ``spyrmsd``.

    Not a chemistry finding, and not pose-specific. This is a subclass of
    SymmetryRMSDError purely so that existing `except SymmetryRMSDError`
    handlers keep working unchanged; it is NOT a kind of chemistry
    finding, and a handler that treats it as one will mis-report a missing
    optional dependency as a property of the ligand.

    This is an environment-level failure for code paths that require
    symmetry correction. It does not imply that coordinates-only RMSD
    paths or every caller require the optional dependency.

    The subclass preserves compatibility with existing handlers for
    ``SymmetryRMSDError`` while allowing validators to report an
    actionable installation failure separately from a per-pose failure.
    """


def symmetry_rmsd_available() -> bool:
    """
    Return whether the optional ``spyrmsd`` module is importable.

    This is an importability check only; it does not guarantee that a
    symmetry-corrected RMSD calculation will succeed for particular
    molecules, conformers, versions, or inputs.

    Exposed so callers and tests can perform a pre-flight check without
    provoking the calculation.

    Note this is deliberately NOT used to gate the validator up front:
    the coordinates-only path (no RDKit mol on both sides, see
    `redocking_validation.py`) legitimately computes an index-paired
    RMSD and needs no symmetry correction at all, so whether this
    dependency is required is only known once the inputs are loaded.
    """

    try:
        import spyrmsd  # noqa: F401
    except ImportError:
        return False
    return True


@dataclass(frozen=True)
class SymmetryCorrectedRMSD:
    """
    Both numbers, never just the corrected one.

    The GAP between them is itself informative -- it is the part of the
    apparent deviation that is pure atom-labelling, and a caller
    comparing two poses may legitimately want to know that a swap
    occurred even though it costs nothing geometrically. Reporting only
    the corrected value would hide that as effectively as reporting only
    the uncorrected one misstates it.
    """

    rmsd: float
    """Symmetry-corrected heavy-atom RMSD, in angstroms."""

    index_paired_rmsd: float
    """The uncorrected, index-paired value -- what the shipped redocking
    gate computes today (DD-214)."""

    automorphism_count: int
    """Size of the reference molecule's heavy-atom automorphism group. 1
    means no symmetry, and the two RMSD values above are then necessarily
    equal. Exposed because it is also the natural stratifier for the
    validation framework's A6 challenge axis."""

    heavy_atom_count: int

    @property
    def symmetry_correction(self) -> float:
        """How much of the index-paired value was pure atom labelling.

        Never negative: the symmetry-corrected value minimises over a
        set of pairings that includes the identity, so it is a lower
        bound on the index-paired one.
        """

        return self.index_paired_rmsd - self.rmsd

    @property
    def is_symmetric(self) -> bool:
        return self.automorphism_count > 1


def _require_spyrmsd():
    """Imported lazily, never at module top level.

    `spyrmsd` is declared in BOTH the `validation` and `docking` extras
    (DD-159's rule: a dependency belongs to every profile whose
    execution path actually requires it -- DD-214 moved
    symmetry-corrected RMSD into `redocking_validation.py`'s execution
    path, so `docking`-profile installs need it too), but a bare/`md-`
    only install must still be able to import this module without it
    present and fail only if this function is actually called.
    """

    try:
        from spyrmsd import molecule as sp_molecule
        from spyrmsd import rmsd as sp_rmsd
    except ImportError as exc:  # pragma: no cover - environment-dependent
        raise SymmetryRMSDUnavailableError(
            "spyrmsd is not installed -- required for symmetry-corrected "
            "RMSD.",
            fix_suggestion='pip install "dock2md[docking]"',
        ) from exc
    return sp_molecule, sp_rmsd


def _heavy_only(mol: Any) -> Any:
    from rdkit import Chem

    # DD-209: `RemoveAllHs`, not `RemoveHs` -- the latter preserves
    # isotopically labelled hydrogens, so a deuterated ligand would
    # carry them into what is supposed to be a heavy-atom comparison
    # and inflate every number this module returns.
    return Chem.RemoveAllHs(Chem.Mol(mol))


def symmetry_corrected_rmsd(
    reference: Any,
    target: Any,
    *,
    minimize: bool = False,
) -> SymmetryCorrectedRMSD:
    """
    Heavy-atom RMSD between two poses of the same molecule, minimised
    over the molecule's own topological automorphisms.

    `reference` and `target` are RDKit molecules, each carrying both a
    conformer and the bond graph -- the graph is what makes the
    correction possible, so a coordinates-only interface would not be
    enough.

    `minimize=False` by default, matching the package's existing
    redocking semantics: both poses are already in the same frame, and
    superposing them would answer a different question ("is the internal
    geometry the same") from the one a redocking comparison asks ("is it
    in the same place"). The same distinction `simulation_engine`'s
    DD-157 gate draws when it passes `superposition=False`.

    Raises:
        SymmetryRMSDUnavailableError: If ``spyrmsd`` is unavailable.
        SymmetryRMSDError: If the supplied molecules are incompatible or
            the symmetry-corrected calculation cannot be completed.

    The function never returns an uncorrected number under a corrected name.
    """

    from rdkit import Chem

    sp_molecule, sp_rmsd = _require_spyrmsd()

    ref_heavy = _heavy_only(reference)
    tgt_heavy = _heavy_only(target)

    if ref_heavy.GetNumAtoms() == 0:
        raise SymmetryRMSDError(
            "The reference molecule has no heavy atoms.",
        )

    if ref_heavy.GetNumAtoms() != tgt_heavy.GetNumAtoms():
        raise SymmetryRMSDError(
            "Heavy-atom count differs between the two molecules "
            f"({ref_heavy.GetNumAtoms()} reference vs "
            f"{tgt_heavy.GetNumAtoms()} target), so they are not two "
            "poses of the same species and no symmetry-corrected RMSD "
            "between them is meaningful.",
            fix_suggestion=(
                "Check that both inputs describe the same ligand -- a "
                "count mismatch usually means a reconstruction or "
                "selection problem upstream, not an RMSD problem."
            ),
        )

    ref_elements = [a.GetAtomicNum() for a in ref_heavy.GetAtoms()]
    tgt_elements = [a.GetAtomicNum() for a in tgt_heavy.GetAtoms()]
    if sorted(ref_elements) != sorted(tgt_elements):
        raise SymmetryRMSDError(
            "The two molecules have the same heavy-atom count but "
            "different elemental composition, so they are not the same "
            "species.",
        )

    if not ref_heavy.GetNumConformers() or not tgt_heavy.GetNumConformers():
        raise SymmetryRMSDError(
            "Both molecules must carry 3D coordinates (a conformer).",
        )

    ref_mol = sp_molecule.Molecule.from_rdkit(ref_heavy)
    tgt_mol = sp_molecule.Molecule.from_rdkit(tgt_heavy)
    ref_mol.strip()
    tgt_mol.strip()

    corrected = float(sp_rmsd.symmrmsd(
        ref_mol.coordinates,
        tgt_mol.coordinates,
        ref_mol.atomicnums,
        tgt_mol.atomicnums,
        ref_mol.adjacency_matrix,
        tgt_mol.adjacency_matrix,
        minimize=minimize,
    ))

    index_paired = float(sp_rmsd.rmsd(
        ref_mol.coordinates,
        tgt_mol.coordinates,
        ref_mol.atomicnums,
        tgt_mol.atomicnums,
        minimize=minimize,
    ))

    automorphisms = ref_heavy.GetSubstructMatches(
        ref_heavy,
        uniquify=False,
        useChirality=False,
        maxMatches=MAX_AUTOMORPHISM_SEARCH,
    )

    record_use("spyrmsd", detail="symmetry-corrected heavy-atom RMSD")

    result = SymmetryCorrectedRMSD(
        rmsd=corrected,
        index_paired_rmsd=index_paired,
        automorphism_count=len(automorphisms),
        heavy_atom_count=ref_heavy.GetNumAtoms(),
    )

    if result.symmetry_correction > 0.0:
        logger.info(
            "Symmetry correction of %.3f A applied (%d automorphisms): "
            "index-paired %.3f A -> symmetry-corrected %.3f A.",
            result.symmetry_correction,
            result.automorphism_count,
            result.index_paired_rmsd,
            result.rmsd,
        )

    return result


def automorphism_count(mol: Any) -> int:
    """
    Size of a molecule's heavy-atom automorphism group, on its own.

    Exposed separately because the validation framework's A6 axis
    ("symmetric ligands / topological automorphisms") needs to stratify
    systems by this before any pose comparison exists to run -- and
    because DD-214 found that four corpus systems carry non-trivial
    groups while none of them declares A6.
    """

    heavy = _heavy_only(mol)
    return len(heavy.GetSubstructMatches(
        heavy,
        uniquify=False,
        useChirality=False,
        maxMatches=MAX_AUTOMORPHISM_SEARCH,
    ))
