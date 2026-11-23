"""
test_trajectory_interactions.py

DD-129 regression: `_recenter_on_protein` must bring a ligand that is
physically adjacent to the protein, but represented in a DIFFERENT
periodic box image (a real behavior confirmed for OpenMM trajectories,
`trajectory_interactions.py`'s own module-level comment), back into
physical adjacency before any absolute-distance-based analysis (PLIP)
ever sees the frame.

Deliberately a synthetic, minimal `MDAnalysis.Universe.empty()` fixture,
not a real trajectory file -- the defect and its fix are purely a
coordinate-transformation property (residue-compound wrapping relative
to a re-centered protein), independent of any real chemistry/force
field/PLIP call. A real end-to-end proof (real trajectory, real PLIP
run) is out of scope for a fast unit test -- see `test_analysis_engine_
real.py`'s own existing real, slow, GROMACS-backed coverage of
`TrajectoryInteractionAnalyzer.run()` itself.
"""

from __future__ import annotations

import numpy as np
import pytest

pytest.importorskip("MDAnalysis")

from MDAnalysis.analysis import distances  # noqa: E402

from dock2md.trajectory_interactions import _recenter_on_protein  # noqa: E402


def _split_periodic_image_universe():
    import MDAnalysis as mda

    u = mda.Universe.empty(4, n_residues=2, atom_resindex=[0, 0, 1, 1], trajectory=True)
    u.add_TopologyAttr("resnames", ["PROT", "LIG"])
    u.add_TopologyAttr("names", ["P1", "P2", "L1", "L2"])
    u.add_TopologyAttr("masses", [12.0, 12.0, 12.0, 12.0])
    u.dimensions = [10.0, 10.0, 10.0, 90.0, 90.0, 90.0]

    # The ligand's REAL position is ~0.5-1.0 A from the protein -- but
    # stored one full box length away in x, exactly the real, confirmed
    # OpenMM `DCDReporter` per-molecule-wrap behavior (each molecule
    # individually wrapped into the primary cell, with no guarantee two
    # different molecules land in the SAME periodic image).
    u.atoms.positions = np.array([
        [1.0, 1.0, 1.0],
        [2.0, 1.0, 1.0],
        [1.5 + 10.0, 1.0, 1.0],
        [2.0 + 10.0, 1.5, 1.0],
    ], dtype=np.float32)
    return u


def test_recenter_on_protein_fixes_a_real_split_periodic_image():
    u = _split_periodic_image_universe()
    protein = u.select_atoms("resname PROT")
    ligand = u.select_atoms("resname LIG")

    raw_min_distance = distances.distance_array(ligand.positions, protein.positions).min()
    # Before the fix: the ligand's stored position is in a different
    # periodic image -- appears far from the protein despite being
    # physically adjacent (real value would be a full box length away,
    # ~10 A here; asserted loosely to avoid coupling to exact geometry).
    assert raw_min_distance > 5.0

    _recenter_on_protein(u, "resname PROT")
    u.trajectory[0]

    fixed_min_distance = distances.distance_array(ligand.positions, protein.positions).min()
    # After the fix: the SAME physical configuration must read as
    # adjacent, matching the real, physically-adjacent geometry the
    # ligand and protein actually have.
    assert fixed_min_distance < 2.0


def test_recenter_on_protein_is_a_noop_when_protein_selection_matches_nothing():
    u = _split_periodic_image_universe()
    ligand = u.select_atoms("resname LIG")
    before = ligand.positions.copy()

    _recenter_on_protein(u, "resname NOSUCHRESIDUE")
    u.trajectory[0]

    # No protein atoms matched -- nothing to re-center relative to, so
    # positions must be left exactly as they were (never partially
    # applied, never guessed).
    assert np.array_equal(ligand.positions, before)
