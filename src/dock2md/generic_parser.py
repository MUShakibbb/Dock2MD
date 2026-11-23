"""
generic_parser.py

DD-102: engine-independent ("generic") pose input for `build`/`batch`.

A generic pose has no docking-engine provenance at all -- a real
co-crystallized ligand, a PyMOL/ChimeraX/MOE/Discovery Studio/Maestro
export, an MD-snapshot ligand, or a manually edited pose. It is NOT a
docking engine's output, and this module makes no attempt to detect or
validate any tool-specific convention the way `gold_parser.py`/
`rdock_parser.py`/etc. do -- it only reads whatever chemistry and
coordinates the file already contains.

The split is chemistry-driven, not extension-driven (DD-102's own
frozen refinement): `.pdb` is always coordinates-only (PDB has no
bond-order representation at all), but `.sdf`/`.mol2` are inspected
per file -- a real bonded structure (a PubChem/RDKit-authored SDF, a
crystallographic MOL2) is used directly as chemistry; a bonds-stripped
or coordinates-only dump in the same format falls back to the same
reference-ligand reconstruction path `vina`/`smina`/`gnina`/`autodock4`
already use for their bond-order-free PDBQT output.

Scoped to `build`/`batch` only. `scan_scores` always returns empty --
a generic pose carries no score by definition, which this module makes
no attempt to invent (DD-102's explicit non-goal). This is harmless in
practice: neither `build` nor `batch` calls `scan_scores` for a
non-`identity_shared_across_units` adapter, and every command that
DOES call it for gating/ranking (`rank`/`screen`/`interactions
--top-percent`/`dock --score-threshold`) never accepts `--engine
generic` in the first place (rejected at the CLI's own `--engine`
choices list, before an adapter is ever constructed for them).

Single-pose only in this first implementation -- multi-record pose
selection for a generic `.sdf`/`.mol2` was explicitly left an open
question in DD-102, not resolved here; requesting any pose but `1`
raises rather than silently guessing a semantics.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import logging
from pathlib import Path
from typing import Optional

from .constants import GENERIC_POSE_EXTENSIONS, PDB_EXTENSION
from .docking_scores import DockingScoreRecord, ScoreScanFailure
from .exceptions import DockingRunnerError, FileParsingError
from .models import DockingPose
from .parser import CompoundIdentity, LigandParser
from .receptor_ligand_extraction import extract_candidate_atoms, identify_receptor_bound_ligand

logger = logging.getLogger(__name__)


def discover_generic_files(path: Path) -> list[Path]:
    """
    Deterministic discovery across every DD-102 generic-pose extension
    -- sorted, mirroring every other engine's discovery convention.
    """

    path = Path(path)
    if path.is_file():
        return [path] if path.suffix.lower() in GENERIC_POSE_EXTENSIONS else []
    files: list[Path] = []
    for extension in GENERIC_POSE_EXTENSIONS:
        files.extend(path.rglob(f"*{extension}"))
    return sorted(files)


def identify_generic_file(path: Path) -> str:
    """Same filename-based identity convention every other adapter uses."""

    return CompoundIdentity.from_docking_filename(path)


def scan_generic_scores(
    paths: list[Path],
) -> tuple[list[DockingScoreRecord], list[ScoreScanFailure]]:
    """Always empty -- see this module's own docstring."""

    return [], []


def parse_generic_pose(path: Path, pose: int, ligand_resname: Optional[str] = None) -> DockingPose:
    """
    Dispatches by file format, not by any docking-tool convention.
    Raises `FileParsingError` for any `pose` other than `1` -- see
    this module's docstring for why multi-record selection isn't
    implemented yet.

    `ligand_resname` (DD-108 follow-up) is only consulted for the
    `.pdb` path -- see `_parse_pdb_pose`. It overrides auto-detection,
    needed when the real target ligand happens to also be one of
    PLIP's curated `biolip_list` entries (a real case: folic acid is
    both a common crystallization/cryoprotection additive elsewhere
    AND VAL-004's actual validation ligand in PDB 1RA2) and would
    otherwise be excluded outright with no candidate left to detect.
    """

    path = Path(path)
    if pose != 1:
        raise FileParsingError(
            f"'{path}': generic pose {pose} requested, but a generic pose "
            "(no docking-engine provenance) only supports pose 1 in this "
            "implementation -- multi-record pose selection is not yet "
            "supported for `--engine generic`."
        )
    if path.suffix.lower() == PDB_EXTENSION:
        return _parse_pdb_pose(path, ligand_resname)
    return _parse_chemistry_pose(path)


def _parse_pdb_pose(path: Path, ligand_resname: Optional[str] = None) -> DockingPose:
    """
    A plain PDB pose is always coordinates-only -- PDB has no
    bond-order representation at all.

    DD-108: detects the ligand residue via `identify_receptor_bound_
    ligand` (DD-054D's detector, already unified with `prepare-complex`
    /`md run`/`validate-docking` under DD-107) rather than
    `ComplexLigandParser`'s separate, silently-picks-largest selection
    -- the same upgrade in rigor (PLIP's `biolip_list`, covalent/
    coordinate-linkage exclusion, multi-MODEL/altLoc rejection, refuses
    on real ambiguity instead of guessing). Confirmed compatible with
    both shapes this path accepts: a standalone ligand-only PDB (no
    protein `ATOM` records at all) and a full receptor+ligand complex
    PDB (e.g. a co-crystal structure's own deposited coordinates).

    `ligand_resname`, when given, is passed straight through as
    `identify_receptor_bound_ligand`'s own `explicit_id` -- the exact
    same override mechanism `--autobox-receptor-ligand` already uses,
    not a second, competing selector grammar.
    """

    try:
        candidate, _audit_lines = identify_receptor_bound_ligand(path, explicit_id=ligand_resname)
    except DockingRunnerError as exc:
        raise FileParsingError(str(exc)) from exc

    atoms = extract_candidate_atoms(path, candidate)
    logger.info(
        "Loaded generic PDB pose '%s' (%d atoms, coordinates-only -- "
        "no bond-order information)", path.name, len(atoms),
    )
    return DockingPose(pose_number=1, atoms=atoms, filename=path.name, chemistry=None)


def _parse_chemistry_pose(path: Path) -> DockingPose:
    """
    `.sdf`/`.sd`/`.mol2`: reuses `LigandParser` (the same reference-
    chemistry loader `-l/--ligand` already uses) to read whatever
    chemistry the file actually declares, then decides whether that
    chemistry is trustworthy enough to use directly.

    A real bond table ALONE is not sufficient evidence, a real
    correctness gap found by testing this against a real heavy-atom-
    only ligand SDF (extracted from a PDB's own HETATM records) before
    considering this implementation done: such a file has a complete
    bond table (10 atoms, 10 bonds for JZ4/2-propylphenol) but zero
    explicit hydrogens -- trusting it directly would silently produce
    a hydrogen-less complex, reintroducing the exact defect class
    DD-082/083 already found and fixed elsewhere in this codebase
    (heavy-atom-only ligand chemistry is a known-bad state, not a
    trustworthy one). The chemistry-defined path therefore requires
    BOTH a non-empty bond table AND at least one explicit hydrogen
    atom -- a real PubChem/RDKit-authored SDF or a real crystallographic
    MOL2 always has both; a bare heavy-atom extraction has bonds but
    no hydrogens, and correctly falls through to the coordinates-only
    path below (same as a plain PDB pose), which recovers full,
    correctly hydrogenated chemistry from `-l/--ligand` via the
    existing `AtomMapper`/`BondOrderPreserver`/`HydrogenOptimizer`
    pipeline instead of trusting the incomplete file as-is.
    """

    ligand = LigandParser().parse(path)
    has_hydrogens = ligand.total_atom_count > ligand.heavy_atom_count
    if ligand.bonds and has_hydrogens:
        logger.info(
            "Loaded generic pose '%s' (%d atoms, %d bonds, hydrogens present) "
            "-- real chemistry present, used directly.",
            path.name, len(ligand.atoms), len(ligand.bonds),
        )
        return DockingPose(pose_number=1, atoms=ligand.atoms, filename=path.name, chemistry=ligand)
    logger.info(
        "Loaded generic pose '%s' (%d atoms, %d bonds, hydrogens present: %s) "
        "-- insufficient chemistry, coordinates-only; requires -l/--ligand.",
        path.name, len(ligand.atoms), len(ligand.bonds), has_hydrogens,
    )
    return DockingPose(pose_number=1, atoms=ligand.atoms, filename=path.name, chemistry=None)
