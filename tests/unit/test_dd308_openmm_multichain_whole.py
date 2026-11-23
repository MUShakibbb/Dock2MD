"""
DD-308 (campaign F-10): OpenMM trajectories of a multi-chain protein must have their chains
placed next to each other before analysis.

OpenMM's DCDReporter wraps by molecule and each chain is its own molecule, so a dimer's chains
land in different periodic images. On VAL-006 (HIV protease homodimer) the chain centres were
75 A apart on frame 0, the ligand was 47.8 A from the protein, and the backbone RMSD came out as
3.23 nm against GROMACS' 0.125 nm, with exit 0. Synthetic systems stand in for it here.
"""

from __future__ import annotations

from pathlib import Path
from unittest.mock import MagicMock

import MDAnalysis as mda
import numpy as np
import pytest
from MDAnalysis.lib.mdamath import triclinic_vectors

from dock2md.openmm_trajectory_preparation import _write_chains_whole, prepare_openmm_trajectory
from dock2md.preparation_engine import PreparedSystem
from dock2md.simulation_engine import SimulationRun

_RESIDUE = {"N": (0.0, 0.0, 0.0), "CA": (1.4, 0.4, 0.0), "C": (2.6, -0.3, 0.2), "O": (2.8, -1.4, 0.4)}


def _system(tmp_path: Path, chains: str, box, spacing: float = 12.0):
    """A protein with the given chain letters, a ligand beside chain A, and one water, as a PDB."""

    lines, serial, coords = [], 0, []

    def atom(record, name, resname, chain, resid, xyz, element):
        nonlocal serial
        serial += 1
        coords.append(xyz)
        lines.append(f"{record:<6}{serial:>5} {name:<4} {resname:>3} {chain}{resid:>4}    "
                     f"{xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}  1.00  0.00          {element:>2}")

    for k, chain in enumerate(chains):
        for r in range(4):
            for name, off in _RESIDUE.items():
                xyz = (20.0 + 3.8 * r + off[0] + k * spacing, 20.0 + off[1], 20.0 + off[2])
                atom("ATOM", name, "ALA", chain, r + 1, xyz, name[0])
    atom("HETATM", "C1", "LIG", "L", 1, (24.0, 26.0, 20.0), "C")
    atom("HETATM", "O", "HOH", "W", 1, (35.0, 35.0, 35.0), "O")
    path = tmp_path / "system.pdb"
    path.write_text("CRYST1" + "".join(f"{v:9.3f}" for v in box[:3]) + "".join(f"{v:7.2f}" for v in box[3:])
                    + " P 1           1\n" + "\n".join(lines) + "\nEND\n", encoding="utf-8")
    return path, np.array(coords, dtype=np.float32)


def _write_split_dcd(structure: Path, truth: np.ndarray, box, split_chain_atoms: slice, ligand_atom: int,
                     vector: np.ndarray, path: Path, frames: int = 3):
    """The trajectory OpenMM wrote: from frame 1 on, a chain and the ligand sit one lattice vector away."""

    universe = mda.Universe(str(structure))
    with mda.Writer(str(path), universe.atoms.n_atoms) as writer:
        for frame in range(frames):
            positions = truth.copy()
            if frame:
                positions[split_chain_atoms] += vector
                positions[ligand_atom] -= vector
            universe.atoms.positions = positions
            universe.dimensions = box
            writer.write(universe.atoms)


def _com(universe, selection):
    return universe.select_atoms(selection).center_of_geometry()


@pytest.mark.parametrize("box, vector", [
    ((60.0, 60.0, 60.0, 90.0, 90.0, 90.0), np.array([60.0, 0.0, 0.0])),                      # cubic
    ((60.0, 60.0, 60.0, 60.0, 60.0, 90.0), triclinic_vectors([60.0, 60.0, 60.0, 60.0, 60.0, 90.0])[0]
     + triclinic_vectors([60.0, 60.0, 60.0, 60.0, 60.0, 90.0])[1]),                          # dodecahedron-like
])
def test_split_chains_and_ligand_are_brought_back_together(tmp_path, box, vector):
    structure, truth = _system(tmp_path, "AB", box)
    dcd = tmp_path / "production.dcd"
    _write_split_dcd(structure, truth, box, slice(16, 32), 32, vector.astype(np.float32), dcd)
    raw = mda.Universe(str(structure), str(dcd))
    raw.trajectory[1]
    assert np.linalg.norm(_com(raw, "segid B and protein") - _com(raw, "segid A and protein")) > 30  # the defect

    out = tmp_path / "whole.xtc"
    assert _write_chains_whole(structure, dcd, out, "resname LIG") == 3

    fixed = mda.Universe(str(structure), str(out))
    for ts in fixed.trajectory:
        chain_distance = np.linalg.norm(_com(fixed, "segid B and protein") - _com(fixed, "segid A and protein"))
        ligand_distance = np.linalg.norm(_com(fixed, "resname LIG") - _com(fixed, "segid A and protein"))
        assert chain_distance == pytest.approx(12.0, abs=0.2)
        assert ligand_distance < 10.0


def test_each_chain_keeps_its_internal_geometry(tmp_path):
    box = (60.0, 60.0, 60.0, 90.0, 90.0, 90.0)
    structure, truth = _system(tmp_path, "AB", box)
    dcd = tmp_path / "production.dcd"
    _write_split_dcd(structure, truth, box, slice(16, 32), 32, np.array([60.0, 0, 0], np.float32), dcd)
    out = tmp_path / "whole.xtc"
    _write_chains_whole(structure, dcd, out, "resname LIG")
    fixed, reference = mda.Universe(str(structure), str(out)), mda.Universe(str(structure))
    fixed.trajectory[1]
    for chain in ("A", "B"):
        sel = f"segid {chain} and protein"
        inside = lambda u: np.linalg.norm(u.select_atoms(sel).positions - u.select_atoms(sel).center_of_geometry(), axis=1)
        assert inside(fixed) == pytest.approx(inside(reference), abs=0.01)  # XTC keeps 0.01 A


def test_waters_are_left_exactly_as_written(tmp_path):
    box = (60.0, 60.0, 60.0, 90.0, 90.0, 90.0)
    structure, truth = _system(tmp_path, "AB", box)
    dcd = tmp_path / "production.dcd"
    _write_split_dcd(structure, truth, box, slice(16, 32), 32, np.array([60.0, 0, 0], np.float32), dcd)
    out = tmp_path / "whole.xtc"
    _write_chains_whole(structure, dcd, out, "resname LIG")
    fixed = mda.Universe(str(structure), str(out))
    fixed.trajectory[1]
    assert fixed.select_atoms("resname HOH").positions[0] == pytest.approx(truth[-1], abs=0.01)


def _prepare(tmp_path, chains, box=(60.0, 60.0, 60.0, 90.0, 90.0, 90.0), workspace=None):
    structure, truth = _system(tmp_path, chains, box)
    dcd = tmp_path / "production.dcd"
    n_protein = 16 * len(chains)
    _write_split_dcd(structure, truth, box, slice(16, 32) if len(chains) > 1 else slice(0, 0), n_protein,
                     np.array([60.0, 0, 0], np.float32), dcd)
    prepared = MagicMock(spec=PreparedSystem)
    prepared.coordinate_path, prepared.has_ligand = str(structure), True
    run = MagicMock(spec=SimulationRun)
    run.stage_status = {"production": "completed"}
    run.authoritative_state = MagicMock()
    run.authoritative_state.coordinate_path = tmp_path / "sim.pdb"
    return prepare_openmm_trajectory(prepared, run, workspace)


def test_a_single_chain_complex_gets_its_ligand_placed_next_to_the_protein(tmp_path):
    """
    DD-315 (campaign F-11): the ligand is its own molecule, so OpenMM wraps it independently of the
    protein even when the protein is one chain. This fixture's DCD puts the ligand one box vector away
    from frame 1 on, which is what VAL-015 (ligand 78 A from the protein in an 84.5 A box on 53 of
    100 frames) and VAL-007 did. It was once pinned as "left alone" here, which enforced DD-308's
    wrong scope note silently.
    """

    workspace = tmp_path / "analysis" / "trajectory"
    result = _prepare(tmp_path, "A", workspace=workspace)
    assert result.trajectory_path == workspace / "production_chains_whole.xtc" and result.trajectory_path.exists()
    fixed = mda.Universe(str(result.structure_path), str(result.trajectory_path))
    assert len(fixed.trajectory) == 3
    for ts in fixed.trajectory:
        assert np.linalg.norm(_com(fixed, "resname LIG") - _com(fixed, "protein")) < 10.0


def test_a_single_chain_apo_protein_is_left_alone(tmp_path):
    structure, truth = _system(tmp_path, "A", (60.0, 60.0, 60.0, 90.0, 90.0, 90.0))
    dcd = tmp_path / "production.dcd"
    _write_split_dcd(structure, truth, (60.0, 60.0, 60.0, 90.0, 90.0, 90.0), slice(0, 0), 16,
                     np.array([60.0, 0, 0], np.float32), dcd)
    prepared = MagicMock(spec=PreparedSystem)
    prepared.coordinate_path, prepared.has_ligand = str(structure), False
    run = MagicMock(spec=SimulationRun)
    run.stage_status = {"production": "completed"}
    run.authoritative_state = MagicMock()
    run.authoritative_state.coordinate_path = tmp_path / "sim.pdb"
    result = prepare_openmm_trajectory(prepared, run, None)
    assert result.trajectory_path == dcd
    assert not (tmp_path / "production_chains_whole.xtc").exists()


def test_a_multi_chain_protein_gets_the_whole_trajectory_in_the_workspace(tmp_path):
    workspace = tmp_path / "analysis" / "trajectory"
    result = _prepare(tmp_path, "AB", workspace=workspace)
    assert result.trajectory_path == workspace / "production_chains_whole.xtc" and result.trajectory_path.exists()
    assert result.structure_path == tmp_path / "system.pdb"          # same atoms, same topology
    assert result.ligand_selection == "resname LIG" and result.protein_selection == "protein"
    assert len(mda.Universe(str(result.structure_path), str(result.trajectory_path)).trajectory) == 3
