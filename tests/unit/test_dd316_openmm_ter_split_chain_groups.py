"""
DD-316: an OpenMM trajectory of a protein that was split into fragments with `TER` records, keeping the
chain identifier, must have every fragment placed next to its neighbours before analysis.

The refusal messages of DD-303 and DD-311 tell a researcher with a gapped receptor to insert a `TER` record
at each gap. OpenMM then builds each fragment as its own chain, so `DCDReporter` wraps each as its own
molecule and the fragments can land in different periodic images. `system.pdb` is written with
`keepIds=True`, so the fragments keep one chain letter and a blank segment id, and MDAnalysis reads them as
ONE segment. `_protein_chain_groups` then returned one group, DD-308's placement had nothing to place, and
every whole-protein analysis was computed on a torn protein with exit 0. Synthetic systems stand in for it.
"""

from __future__ import annotations

from pathlib import Path
from unittest.mock import MagicMock

import MDAnalysis as mda
import numpy as np
import pytest

from dock2md.openmm_trajectory_preparation import (
    _protein_chain_groups,
    _write_chains_whole,
    prepare_openmm_trajectory,
)
from dock2md.preparation_engine import PreparedSystem
from dock2md.simulation_engine import SimulationRun

_RESIDUE = {"N": (0.0, 0.0, 0.0), "CA": (1.4, 0.4, 0.0), "C": (2.6, -0.3, 0.2), "O": (2.8, -1.4, 0.4)}
_BOX = (60.0, 60.0, 60.0, 90.0, 90.0, 90.0)
_ATOMS_PER_FRAGMENT = 16  # four residues of four atoms


def _system(tmp_path: Path, fragments, *, ter: bool = True, spacing: float = 12.0):
    """
    A protein as `fragments`, a list of chain letters (repeat a letter for a TER-split chain), a ligand
    beside the first fragment and one water, written the way OpenMM's `PDBFile.writeFile` writes a
    topology: `TER` after every chain, the ligand's and the water's included.
    """

    lines, serial, coords = [], 0, []

    def atom(record, name, resname, chain, resid, xyz, element):
        nonlocal serial
        serial += 1
        coords.append(xyz)
        lines.append(f"{record:<6}{serial:>5} {name:<4} {resname:>3} {chain}{resid:>4}    "
                     f"{xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}  1.00  0.00          {element:>2}")

    def terminate(resname, chain, resid):
        nonlocal serial
        if ter:
            serial += 1
            lines.append(f"TER   {serial:>5}      {resname:>3} {chain}{resid:>4}")

    for k, chain in enumerate(fragments):
        first = 4 * k + 1  # residue numbers keep counting across the cut, as in a real deposit
        for r in range(4):
            for name, off in _RESIDUE.items():
                xyz = (20.0 + 3.8 * r + off[0] + k * spacing, 20.0 + off[1], 20.0 + off[2])
                atom("ATOM", name, "ALA", chain, first + r, xyz, name[0])
        terminate("ALA", chain, first + 3)
    atom("HETATM", "C1", "LIG", "L", 1, (24.0, 26.0, 20.0), "C")
    terminate("LIG", "L", 1)
    atom("HETATM", "O", "HOH", "W", 1, (35.0, 35.0, 35.0), "O")
    terminate("HOH", "W", 1)
    path = tmp_path / "system.pdb"
    path.write_text("CRYST1" + "".join(f"{v:9.3f}" for v in _BOX[:3]) + "".join(f"{v:7.2f}" for v in _BOX[3:])
                    + " P 1           1\n" + "\n".join(lines) + "\nEND\n", encoding="utf-8")
    return path, np.array(coords, dtype=np.float32)


def _write_dcd(structure: Path, truth: np.ndarray, displaced: dict, ligand_atom: int, path: Path, frames: int = 3):
    """
    The trajectory OpenMM wrote: from frame 1 on, each listed fragment (an atom slice) sits one lattice
    vector away from where it belongs, and so does the ligand.
    """

    universe = mda.Universe(str(structure))
    with mda.Writer(str(path), universe.atoms.n_atoms) as writer:
        for frame in range(frames):
            positions = truth.copy()
            if frame:
                for atoms, vector in displaced.items():
                    positions[atoms] += np.array(vector, dtype=np.float32)
                positions[ligand_atom] += np.array([0.0, 0.0, 60.0], dtype=np.float32)
            universe.atoms.positions = positions
            universe.dimensions = _BOX
            writer.write(universe.atoms)


def _fragment(universe, k: int):
    """Atoms of fragment `k`, by position in the file (the chain letter cannot tell them apart)."""

    return universe.atoms[k * _ATOMS_PER_FRAGMENT:(k + 1) * _ATOMS_PER_FRAGMENT]


def _distance(universe, a: int, b: int) -> float:
    return float(np.linalg.norm(_fragment(universe, a).center_of_geometry() - _fragment(universe, b).center_of_geometry()))


def test_the_fixture_reproduces_the_defect_a_ter_split_chain_reads_as_one_segment(tmp_path):
    structure, truth = _system(tmp_path, "AAA")
    dcd = tmp_path / "production.dcd"
    _write_dcd(structure, truth, {slice(16, 32): (60.0, 0.0, 0.0)}, 48, dcd)
    raw = mda.Universe(str(structure), str(dcd))
    assert len(raw.select_atoms("protein").segments) == 1          # MDAnalysis cannot see the fragments
    raw.trajectory[1]
    assert _distance(raw, 0, 1) > 30.0                             # and fragment 2 is a box away


def test_protein_chain_groups_follow_the_ter_blocks_the_backend_wrote(tmp_path):
    structure, _ = _system(tmp_path, "AAA")
    groups = _protein_chain_groups(mda.Universe(str(structure)), structure)
    assert [len(g) for g in groups] == [_ATOMS_PER_FRAGMENT] * 3
    assert [g.resids.min() for g in groups] == [1, 5, 9]


def test_chains_with_distinct_letters_and_ter_are_not_split_twice(tmp_path):
    structure, _ = _system(tmp_path, "AB")
    groups = _protein_chain_groups(mda.Universe(str(structure)), structure)
    assert [len(g) for g in groups] == [_ATOMS_PER_FRAGMENT] * 2


def test_a_file_without_ter_keeps_the_segment_partition(tmp_path):
    """DD-308's own fixtures have no `TER`; chain letters alone must keep working."""

    structure, _ = _system(tmp_path, "AB", ter=False)
    groups = _protein_chain_groups(mda.Universe(str(structure)), structure)
    assert [len(g) for g in groups] == [_ATOMS_PER_FRAGMENT] * 2


def test_both_cuts_of_one_chain_are_brought_back_together(tmp_path):
    """Three fragments, as VAL-010's two gaps give: the middle one and the last each a box away."""

    structure, truth = _system(tmp_path, "AAA")
    dcd = tmp_path / "production.dcd"
    _write_dcd(structure, truth, {slice(16, 32): (60.0, 0.0, 0.0), slice(32, 48): (0.0, -60.0, 0.0)}, 48, dcd)

    out = tmp_path / "whole.xtc"
    assert _write_chains_whole(structure, dcd, out, "resname LIG") == 3

    fixed = mda.Universe(str(structure), str(out))
    for ts in fixed.trajectory:
        assert _distance(fixed, 0, 1) == pytest.approx(12.0, abs=0.2)
        assert _distance(fixed, 1, 2) == pytest.approx(12.0, abs=0.2)
        ligand = fixed.select_atoms("resname LIG").center_of_geometry()
        assert np.linalg.norm(ligand - _fragment(fixed, 0).center_of_geometry()) < 10.0


def test_each_fragment_keeps_its_internal_geometry(tmp_path):
    structure, truth = _system(tmp_path, "AAA")
    dcd = tmp_path / "production.dcd"
    _write_dcd(structure, truth, {slice(16, 32): (60.0, 0.0, 0.0)}, 48, dcd)
    out = tmp_path / "whole.xtc"
    _write_chains_whole(structure, dcd, out, "resname LIG")
    fixed, reference = mda.Universe(str(structure), str(out)), mda.Universe(str(structure))
    fixed.trajectory[1]
    for k in range(3):
        inside = lambda u: np.linalg.norm(_fragment(u, k).positions - _fragment(u, k).center_of_geometry(), axis=1)
        assert inside(fixed) == pytest.approx(inside(reference), abs=0.01)  # XTC keeps 0.01 A


def _prepare(tmp_path, fragments, has_ligand=True, workspace=None):
    structure, truth = _system(tmp_path, fragments)
    dcd = tmp_path / "production.dcd"
    _write_dcd(structure, truth, {slice(16, 32): (60.0, 0.0, 0.0)}, _ATOMS_PER_FRAGMENT * len(fragments), dcd)
    prepared = MagicMock(spec=PreparedSystem)
    prepared.coordinate_path, prepared.has_ligand = str(structure), has_ligand
    run = MagicMock(spec=SimulationRun)
    run.stage_status = {"production": "completed"}
    run.authoritative_state = MagicMock()
    run.authoritative_state.coordinate_path = tmp_path / "sim.pdb"
    return prepare_openmm_trajectory(prepared, run, workspace), dcd


def test_an_apo_protein_split_at_a_gap_is_still_placed_whole(tmp_path):
    """No ligand, one chain letter: the old `n_chains > 1` test alone would have left the DCD as written."""

    workspace = tmp_path / "analysis" / "trajectory"
    result, dcd = _prepare(tmp_path, "AAA", has_ligand=False, workspace=workspace)
    assert result.trajectory_path == workspace / "production_chains_whole.xtc" and result.trajectory_path.exists()
    fixed = mda.Universe(str(result.structure_path), str(result.trajectory_path))
    for ts in fixed.trajectory:
        assert _distance(fixed, 0, 1) == pytest.approx(12.0, abs=0.2)


def test_a_complex_split_at_a_gap_is_placed_whole_through_prepare_openmm_trajectory(tmp_path):
    workspace = tmp_path / "analysis" / "trajectory"
    result, _ = _prepare(tmp_path, "AAA", workspace=workspace)
    assert result.ligand_selection == "resname LIG" and result.protein_selection == "protein"
    fixed = mda.Universe(str(result.structure_path), str(result.trajectory_path))
    assert len(fixed.trajectory) == 3
    for ts in fixed.trajectory:
        assert _distance(fixed, 0, 1) == pytest.approx(12.0, abs=0.2)
