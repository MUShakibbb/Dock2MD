"""Tests for `validation/screen_pbc_impact.py` -- the DD-223 instrument.

The screen has three behaviours that matter and each is pinned here
with a synthetic trajectory, built with MDAnalysis itself so no real
GROMACS run is needed and the tests stay in the fast suite:

1. A frame whose extent EXCEEDS the box is `affected` -- the positive
   detector fires, and `main` exits 1 so the tool works as a gate.
2. A frame whose extents (backbone AND all-atom) stay under the box is
   `not_detected` -- and the note says it detected nothing, not that
   the run is clean (the honest-limit wording is part of the contract:
   DD-223's owner-conditions addendum forbids reading absence as
   clearance).
3. A run directory without the prepared trajectory is `unscreenable`
   with a note that says this is absence of evidence -- never clean.

The all-atom extent is the addition that closes the single-chain blind
spot (a single-chain protein's backbone can never exceed the box under
`-pbc mol`, but the ligand can sit in another image), so the torn
fixture tears the LIGAND away from a single-chain protein: backbone
alone stays under the box, all-atom goes over. That is precisely the
case the backbone-only test would have missed.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

mda = pytest.importorskip("MDAnalysis")
from MDAnalysis.coordinates.memory import MemoryReader  # noqa: E402

VALIDATION_DIR = Path(__file__).resolve().parents[2] / "validation"
sys.path.insert(0, str(VALIDATION_DIR))

from screen_pbc_impact import ScreenResult, main, screen  # noqa: E402


# --- fixture builders --------------------------------------------------


def _write_gro(path: Path, n_protein: int, ligand_coords, box_nm: float) -> None:
    """Minimal .gro: n_protein CA atoms on a line, plus ligand atoms."""
    lines = ["synthetic", str(n_protein + len(ligand_coords))]
    resid = 1
    for i in range(n_protein):
        x = 0.1 + i * 0.2
        lines.append(f"{resid:5d}GLY    CA{i + 1:5d}{x:8.3f}{1.0:8.3f}{1.0:8.3f}")
    resid += 1
    for j, (x, y, z) in enumerate(ligand_coords, start=1):
        lines.append(f"{resid:5d}MOL    C{j:4d}{x:8.3f}{y:8.3f}{z:8.3f}")
    lines.append(f"{box_nm:10.5f}{box_nm:10.5f}{box_nm:10.5f}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _write_xtc(path: Path, frames, n_atoms: int, box_nm: float) -> None:
    """Frames: list of (n_atoms, 3) position arrays in Angstrom."""
    with mda.Writer(str(path), n_atoms=n_atoms) as w:
        for pos in frames:
            u = mda.Universe.empty(
                n_atoms, n_residues=1, atom_resindex=np.zeros(n_atoms, dtype=int),
            )
            u.add_TopologyAttr("resid", [1])
            u.load_new(np.asarray(pos, dtype=np.float32).reshape(1, n_atoms, 3),
                      format=MemoryReader)
            for ts in u.trajectory:
                ts.dimensions = [box_nm * 10, box_nm * 10, box_nm * 10, 90, 90, 90]
                w.write(u)


def _make_run(tmp_path: Path, name: str, frames, n_protein: int, box_nm: float):
    """Build a run dir with analysis/trajectory/whole.{gro,xtc}.

    Protein atoms sit on a line inside the box; the ligand's position
    comes from the LAST atom(s) of each frame array. Frame shape is
    (n_protein + n_ligand, 3).
    """
    d = tmp_path / name / "analysis" / "trajectory"
    d.mkdir(parents=True)
    n_atoms = frames[0].shape[0]
    n_ligand = n_atoms - n_protein
    # The .gro only needs valid topology + atom count (frame 0 comes from
    # the .xtc); ligand atoms parked beside the protein.
    _write_gro(d / "whole.gro", n_protein, [(1.5, 1.0, 1.0)] * n_ligand, box_nm)
    _write_xtc(d / "whole.xtc", frames, n_atoms, box_nm)
    return tmp_path / name


# --- tests -------------------------------------------------------------


def test_torn_ligand_frame_is_affected(tmp_path):
    """All-atom extent exceeds the box from the LIGAND side: affected.

    A single-chain protein (one molecule) keeps its backbone whole
    under `-pbc mol` -- backbone extent stays under the box -- but the
    ligand reassembled in another image pushes the analysed group's
    all-atom extent over it. This is the exact blind spot the all-atom
    test exists to close.
    """
    box = 3.0  # nm = 30 A
    n_prot = 10
    protein = np.array([[0.5 + 0.2 * i, 1.0, 1.0] for i in range(n_prot)])
    ligand_home = np.array([[2.0, 1.0, 1.0], [2.4, 1.0, 1.0]])
    # Other image: the ligand lands BEYOND the box edge, so the analysed
    # group's all-atom span (0.5 -> 35.4 A) exceeds the 30 A box.
    ligand_torn = np.array([[35.0, 1.0, 1.0], [35.4, 1.0, 1.0]])

    clean = np.vstack([protein, ligand_home])
    torn = np.vstack([protein, ligand_torn])
    run = _make_run(tmp_path, "torn", [clean, torn, clean], n_prot, box)

    r = screen(run)
    assert isinstance(r, ScreenResult)
    assert r.status == "affected"
    assert r.frames == 3
    assert r.frames_over_box == 1
    # backbone extent itself stays under the box (single chain is whole);
    # the ALL-ATOM extent is what fires
    assert r.max_extent_nm < box
    assert r.max_all_atom_extent_nm > box


def test_clean_run_is_not_detected_and_note_is_honest(tmp_path):
    """Both extents under the box in every frame -> not_detected, and
    the note must say the test detected nothing, not that it proved
    cleanliness (DD-223's positive-detector contract)."""
    box = 3.0
    n_prot = 10
    protein = np.array([[0.5 + 0.2 * i, 1.0, 1.0] for i in range(n_prot)])
    ligand = np.array([[2.0, 1.0, 1.0], [2.4, 1.0, 1.0]])
    frame = np.vstack([protein, ligand])
    run = _make_run(tmp_path, "clean", [frame, frame], n_prot, box)

    r = screen(run)
    assert r.status == "not_detected"
    assert r.frames_over_box == 0
    assert "does not prove" in r.note or "did not detect" in r.note


def test_missing_prepared_trajectory_is_unscreenable(tmp_path):
    """No analysis/trajectory/whole.{gro,xtc} -> unscreenable, with a
    note that absence of evidence is not evidence of absence."""
    run = tmp_path / "empty_run"
    run.mkdir()

    r = screen(run)
    assert r.status == "unscreenable"
    assert "absence of evidence" in r.note


def test_main_exit_code_gates_on_affected(tmp_path):
    """main() exits 1 when any screened run is affected, 0 otherwise --
    the property that makes the tool usable as a CI/launch gate."""
    box = 3.0
    n_prot = 10
    protein = np.array([[0.5 + 0.2 * i, 1.0, 1.0] for i in range(n_prot)])
    ligand = np.array([[2.0, 1.0, 1.0]])
    clean = np.vstack([protein, ligand])
    torn = np.vstack([protein, np.array([[35.0, 1.0, 1.0]])])  # beyond the 30 A box
    clean_run = _make_run(tmp_path, "c", [clean], n_prot, box)
    torn_run = _make_run(tmp_path, "t", [torn], n_prot, box)

    assert main([str(torn_run)]) == 1
    assert main([str(clean_run)]) == 0
    assert main([str(clean_run), str(torn_run)]) == 1


def test_json_mode_reports_all_three_states(tmp_path):
    """--json emits machine-readable results preserving the three-way
    status split (affected / not_detected / unscreenable)."""
    import json

    clean_run = _make_run(
        tmp_path, "c",
        [np.vstack([np.array([[0.5 + 0.2 * i, 1.0, 1.0] for i in range(10)]),
                    np.array([[2.0, 1.0, 1.0]])])],
        10, 3.0,
    )
    empty_run = tmp_path / "e"
    empty_run.mkdir()

    import io, contextlib
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        code = main(["--json", str(clean_run), str(empty_run)])
    assert code == 0  # unscreenable is not a gate failure, only affected is
    payload = json.loads(buf.getvalue())
    statuses = {p["status"] for p in payload}
    assert statuses == {"not_detected", "unscreenable"}
