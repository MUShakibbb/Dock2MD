"""
openmm_trajectory_preparation.py

DD-124: the OpenMM analog of `trajectory_preparation.py`'s
`prepare_trajectory` -- produces the SAME `PreparedTrajectory` contract
every `AnalysisEngine` analyzer already consumes, from OpenMM's own
real output (`system.pdb` + `production.dcd`), with no GROMACS
subprocess involved at all.

Two real findings, from manual verification against real, already-
completed OpenMM trajectories (`d6a_complex_gromacs_vs_openmm_jz4`,
`d6a_apo_3htb_long_protocol`) before this module was written --
matching this project's own manual-verification-before-code discipline
(DD-065):

* **A PBC re-imaging step IS needed for a multi-chain protein (DD-308)
  and for the ligand of any complex (DD-315); it is done in-process by
  `_write_chains_whole`, not with a `gmx trjconv` subprocess.** OpenMM's
  own `DCDReporter` (`openmm_backend.py`), given a periodic `System`
  (every real Dock2MD MD run is), wraps by MOLECULE: `enforcePeriodicBox`
  defaults to `None`, which OpenMM's documentation states becomes
  molecule-aware wrapping whenever the system is periodic. A single-chain
  protein is one molecule and needs nothing. This module's first
  verification used two real trajectories whose ligand happened not to
  cross the box (protein radius of gyration 16.5 A, protein-ligand
  centre-of-mass distance 10.8 A, both sane) and concluded that no
  re-wrapping was needed. That held for those two runs and not in
  general: each chain of a multi-chain protein and the ligand are
  separate molecules, wrapped independently, so they can land in
  different periodic images (VAL-006 chains up to 75 A apart; VAL-015
  ligand up to 78 A from the protein in an 84.5 A box).
* **The ligand's own explicit hydrogens must be correctly labeled
  before this module can identify "the ligand" by residue name** -- see
  `openmm_backend.py`'s `_ensure_ligand_atoms_have_residue_info` for
  the real bug this module's own development surfaced (hydrogens
  written into a separate, wrongly-labeled `UNK` residue) and its fix.
  This module trusts `system.pdb`'s own ligand labeling is correct as
  a precondition -- it does not re-verify it.

Water/ions are deliberately NOT stripped out of the returned
trajectory here, unlike GROMACS's own version -- every analyzer already
selects by an explicit MDAnalysis selection string (`"protein"`,
`"resname X"`), so their presence is harmless: a (small) performance
cost from iterating a larger Universe, never a correctness one.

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

from .exceptions import AnalysisError
from .preparation_engine import PreparedSystem
from .simulation_engine import SimulationRun
from .trajectory_preparation import (
    PreparedTrajectory,
    clear_stale_xtc_offsets,
    require_analysable_frames,
)

_log = logging.getLogger(__name__)

_PRODUCTION_STAGE = "production"


# Residue names the backend itself writes for solvent and counter-ions
# (`Modeller.addSolvent`: water, plus NA/CL/K for the declared ion species).
_SOLVENT_AND_ION_RESNAMES = frozenset({
    "HOH", "WAT", "SOL", "NA", "CL", "K", "SOD", "CLA", "POT", "NA+", "CL-", "K+",
})


def _prepared_ligand_residue_name(structure_path: Path) -> str:
    """
    DD-305 (campaign F-8): the ligand's residue name in a system the backend
    BUILT, found structurally rather than by the input-structure detector.

    This used `detect_ligand_residue`, the BioLiP-based detector that exists to
    pick a ligand out of a crystallographic input and so deliberately excludes
    known additives and cofactors. On a prepared system that is the wrong tool:
    `system.pdb` holds the protein, the one ligand the backend merged in, water
    and counter-ions, and nothing else (heteroatoms were stripped, a metal that
    the model cannot represent is refused). A ligand the detector excludes (FOL
    in VAL-004, which is why that system needs `ligand.resname`) therefore made
    the whole analysis fail after a completed simulation: "No automatic ligand
    candidate found ... Every HETATM residue considered was excluded". The
    user's explicit selector was never consulted, because this function was
    never given one.

    The ligand is the one HETATM residue name that is not solvent or an ion.
    Anything but exactly one such name is refused, listing what was found.
    """

    names: set[str] = set()
    with open(structure_path, encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("HETATM"):
                names.add(line[17:20].strip())
    candidates = sorted(names - _SOLVENT_AND_ION_RESNAMES)
    if len(candidates) == 1:
        return candidates[0]
    found = ", ".join(candidates) if candidates else "none"
    raise AnalysisError(
        f"Expected exactly one ligand residue in the prepared system '{structure_path}' (any HETATM "
        f"residue that is not water or a counter-ion), found: {found}. Dock2MD builds this file "
        "itself from one protein and one ligand, so this points at a preparation defect."
    )


def _ter_block_ids(structure_path: Path) -> list[int]:
    """
    The index of the `TER`-terminated block that each ATOM/HETATM record of `structure_path` belongs to,
    in file order, counting the first model only (as MDAnalysis reads it).
    """

    block, blocks = 0, []
    with open(structure_path, encoding="utf-8") as handle:
        for line in handle:
            record = line[:6]
            if record in ("ATOM  ", "HETATM"):
                blocks.append(block)
            elif record.startswith("TER"):
                block += 1
            elif record.startswith("ENDMDL"):
                break
    return blocks


def _protein_chain_groups(universe, structure_path: Path) -> list:
    """
    The protein atoms of each chain of `system.pdb`, in file order.

    DD-316: a chain is a `TER`-terminated block of the file, not only a segment. `PDBFile.writeFile` puts
    a `TER` after every chain of the topology the backend built, and keeps the chain letter
    (`keepIds=True`) with a blank segment id, so a protein split into fragments with `TER` records, which
    is what the DD-303 and DD-311 refusals ask for, becomes several OpenMM molecules that share one
    MDAnalysis segment. Grouping by segment alone returned one group for them, and DD-308's placement then
    left fragments a periodic image apart. A segment is therefore split at the `TER` blocks the backend
    itself wrote; a file with no `TER` keeps one group per segment.
    """

    import numpy as np

    block_of = _ter_block_ids(structure_path)
    if len(block_of) != universe.atoms.n_atoms:
        _log.warning(
            "'%s' has %d ATOM/HETATM records but the structure read from it has %d atoms; its TER records "
            "cannot be matched to atoms, so protein chains are grouped by segment only.",
            structure_path, len(block_of), universe.atoms.n_atoms,
        )
        block_of = [0] * universe.atoms.n_atoms
    block_of = np.asarray(block_of)

    groups = []
    for segment in universe.segments:
        atoms = segment.atoms.select_atoms("protein")
        if not len(atoms):
            continue
        blocks = block_of[atoms.indices]
        for block in dict.fromkeys(blocks.tolist()):
            groups.append(atoms[blocks == block])
    return groups


def _write_chains_whole(
    structure_path: Path, dcd_path: Path, out_path: Path, ligand_selection: Optional[str],
) -> int:
    """
    DD-308 (campaign F-10): writes `dcd_path` to `out_path` (XTC) with every protein
    chain, and the ligand, placed at its minimum-image position next to its neighbours.
    Returns the number of frames written.

    OpenMM's `DCDReporter` wraps by molecule, and each chain of a multi-chain protein is
    its own molecule, so a dimer's chains land in different periodic images. Measured on
    VAL-006 (HIV protease homodimer): the chains' centres were 75 A apart on frame 0 (a
    bound dimer is about 22 A; the box edge is 93.6 A), more than half a box apart in 95
    of 100 frames, with frame-to-frame jumps of 55 A. Every whole-protein analysis was then
    an artifact (RMSD 3.2 nm against GROMACS' 0.13 nm) and the run exited 0. GROMACS
    handles this with `trjconv -pbc cluster` (DD-223).

    Chains are placed greedily: the next chain is the unplaced one whose centre is nearest,
    in the minimum-image sense, to an already-placed chain, and it is moved by the whole box
    vector that makes it so. Each chain is moved as a rigid unit, so its internal geometry
    is untouched. Waters and ions are left as written (the water-site analysis needs them).
    """

    import MDAnalysis as mda
    import numpy as np
    from MDAnalysis.lib.distances import minimize_vectors

    universe = mda.Universe(str(structure_path), str(dcd_path))
    chains = _protein_chain_groups(universe, structure_path)
    ligand = universe.select_atoms(ligand_selection) if ligand_selection else None

    def shift_to_image(group, anchor, box) -> None:
        """Move `group` by a box vector so its centre is the minimum image of `anchor`'s."""

        delta = group.center_of_geometry() - anchor.center_of_geometry()
        group.translate(minimize_vectors(delta.reshape(1, 3), box)[0] - delta)

    frames = 0
    with mda.Writer(str(out_path), universe.atoms.n_atoms) as writer:
        for ts in universe.trajectory:
            box = ts.dimensions
            placed, pending = [chains[0]], list(chains[1:])
            while pending:
                best = None
                for candidate in pending:
                    for anchor in placed:
                        delta = candidate.center_of_geometry() - anchor.center_of_geometry()
                        distance = np.linalg.norm(minimize_vectors(delta.reshape(1, 3), box)[0])
                        if best is None or distance < best[0]:
                            best = (distance, candidate, anchor)
                _, candidate, anchor = best
                shift_to_image(candidate, anchor, box)
                placed.append(candidate)
                pending.remove(candidate)
            if ligand is not None and len(ligand):
                nearest = min(
                    chains, key=lambda chain: np.linalg.norm(minimize_vectors(
                        (ligand.center_of_geometry() - chain.center_of_geometry()).reshape(1, 3), box)[0]),
                )
                shift_to_image(ligand, nearest, box)
            writer.write(universe.atoms)
            frames += 1
    return frames


def prepare_openmm_trajectory(
    prepared_system: PreparedSystem,
    simulation_run: SimulationRun,
    workspace: Optional[Path] = None,
) -> PreparedTrajectory:
    """
    Locates the real production-stage `.dcd` `OpenMMSimulationBackend`
    wrote, resolves the ligand's real residue name (DD-105/107's shared
    detector, reused rather than reimplemented -- see this module's own
    docstring for the precondition it relies on), and returns a
    `PreparedTrajectory` every existing analyzer already knows how to
    consume unchanged.

    Raises `AnalysisError` if the production stage never completed, or
    completed without ever writing a trajectory (no `trajectory_interval_ps`
    was configured) -- the same real prerequisite gap
    `trajectory_preparation.prepare_trajectory` guards against for
    GROMACS.
    """

    if simulation_run.stage_status.get(_PRODUCTION_STAGE) != "completed":
        raise AnalysisError(
            "Cannot analyze a trajectory: the 'production' stage did "
            f"not complete (status: "
            f"{simulation_run.stage_status.get(_PRODUCTION_STAGE)!r}).",
        )
    if simulation_run.authoritative_state is None:
        raise AnalysisError("SimulationRun has no authoritative_state to locate output files from.")

    sim_dir = simulation_run.authoritative_state.coordinate_path.parent
    dcd_path = sim_dir / f"{_PRODUCTION_STAGE}.dcd"
    if not dcd_path.exists():
        raise AnalysisError(
            f"No production trajectory found at '{dcd_path}', though the "
            "'production' stage is recorded as completed. Either the file was "
            "removed or moved after the run (check the workspace; a resume "
            "trusts the stage record and does not re-check its files), or the "
            "run wrote none, which needs 'trajectory_interval_ps' in its "
            "ExecutionPlan settings for OpenMM's DCDReporter (see "
            "execution_policy.py).",
        )

    # DD-356 (DN-036): OpenMM never writes a frame at step 0, so a production shorter than one
    # interval leaves a 0-byte `.dcd` (and MDAnalysis's "premature EOF", which names neither
    # setting), and one shorter than two intervals leaves a single frame.
    require_analysable_frames(dcd_path)

    structure_path = Path(prepared_system.coordinate_path)
    if not structure_path.exists():
        raise AnalysisError(f"No structure file found at '{structure_path}'.")

    if not prepared_system.has_ligand:
        # DD-070's own apo/complex distinction, unchanged for OpenMM.
        ligand_residue_name = None
        ligand_selection = None
    else:
        ligand_residue_name = _prepared_ligand_residue_name(structure_path)
        ligand_selection = f"resname {ligand_residue_name}"

    import MDAnalysis as mda
    import warnings

    with warnings.catch_warnings():
        # The real, confirmed, harmless "missing resid information"
        # warning (`openmm_backend.py`'s own docstring) -- solvent
        # residue numbering overflowing the PDB format's 4-character
        # field for a large system, never affecting protein/ligand
        # resids (both confirmed correct and unique directly). Every
        # analyzer selects by "protein"/"resname X", never bare
        # "resid N", so this never reaches a real selection.
        warnings.filterwarnings("ignore", message="PDB file is missing resid information")
        n_atoms = len(mda.Universe(str(structure_path)).atoms)

    trajectory_path = dcd_path
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message="PDB file is missing resid information")
        n_chains = len(_protein_chain_groups(mda.Universe(str(structure_path)), structure_path))
    # DD-315 (campaign F-11): the ligand is its own molecule, so DCDReporter wraps it independently of the
    # protein even when the protein is a single chain (VAL-015: ligand up to 78 A from the protein in an 84.5 A
    # box on 53 of 100 frames). Re-image whenever there is more than one molecule to place, but only when there
    # is a protein chain to anchor the ligand on: `_write_chains_whole` has nothing to place against otherwise
    # (a nucleic-acid receptor, or only non-standard residues), and failing there would lose a finished run.
    if n_chains > 1 or (n_chains == 1 and ligand_selection is not None):
        out_dir = Path(workspace) if workspace is not None else dcd_path.parent
        out_dir.mkdir(parents=True, exist_ok=True)
        trajectory_path = out_dir / "production_chains_whole.xtc"
        clear_stale_xtc_offsets(trajectory_path)
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore")
            frames = _write_chains_whole(structure_path, dcd_path, trajectory_path, ligand_selection)
        clear_stale_xtc_offsets(trajectory_path)
        _log.info(
            "Placed the %d protein chain(s)%s of %s at their minimum images in %d frames (%s); "
            "OpenMM wraps each chain and the ligand as separate molecules.",
            n_chains, " and the ligand" if ligand_selection else "", dcd_path.name, frames, trajectory_path.name,
        )

    if n_chains == 0 and ligand_selection is not None:
        _log.warning(
            "No protein chain was found in %s, so the ligand cannot be placed at its minimum image next to one; "
            "analysing the raw %s. If the ligand crosses the periodic box its distances will be wrong.",
            structure_path.name, dcd_path.name,
        )

    return PreparedTrajectory(
        structure_path=structure_path,
        trajectory_path=trajectory_path,
        ligand_residue_name=ligand_residue_name,
        protein_selection="protein",
        ligand_selection=ligand_selection,
        n_atoms=n_atoms,
    )
