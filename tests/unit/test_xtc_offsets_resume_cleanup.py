"""Unit tests verifying stale MDAnalysis .xtc_offsets.* caches are cleared on resume."""

from __future__ import annotations

import logging
import warnings
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import MagicMock

import pytest

from dock2md import trajectory_preparation as tp
from dock2md.openmm_trajectory_preparation import prepare_openmm_trajectory
from dock2md.preparation_engine import PreparedSystem
from dock2md.simulation_engine import AuthoritativeState, SimulationRun
from dock2md.trajectory_preparation import clear_stale_xtc_offsets, prepare_trajectory


def _two_chain_complex_pdb() -> str:
    return "\n".join([
        "CRYST1   60.000   60.000   60.000  90.00  90.00  90.00 P 1           1",
        "ATOM      1  N   ALA A   1      11.104  13.727  15.654  1.00  0.00           N  ",
        "ATOM      2  CA  ALA A   1      12.104  13.727  15.654  1.00  0.00           C  ",
        "TER",
        "ATOM      3  N   GLY B   2      15.104  13.727  15.654  1.00  0.00           N  ",
        "ATOM      4  CA  GLY B   2      16.104  13.727  15.654  1.00  0.00           C  ",
        "TER",
        "HETATM    5  C1  JZ4 C   3      20.000  13.727  15.654  1.00  0.00           C  ",
        "END",
    ]) + "\n"


def test_clear_stale_xtc_offsets_removes_sidecars_and_handles_missing(tmp_path: Path) -> None:
    xtc = tmp_path / "production_chains_whole.xtc"
    xtc.write_bytes(b"")
    npz = tmp_path / ".production_chains_whole.xtc_offsets.npz"
    lock = tmp_path / ".production_chains_whole.xtc_offsets.lock"
    npz.write_bytes(b"")
    lock.write_text("", encoding="utf-8")

    clear_stale_xtc_offsets(xtc)

    assert not npz.exists()
    assert not lock.exists()
    clear_stale_xtc_offsets(xtc)


def test_clear_stale_xtc_offsets_logs_warning_on_oserror(tmp_path: Path, monkeypatch: pytest.MonkeyPatch, caplog: pytest.LogCaptureFixture) -> None:
    xtc = tmp_path / "whole.xtc"
    xtc.write_bytes(b"")

    def _raise_permission(self: Path, *, missing_ok: bool = False) -> None:
        raise PermissionError("file locked")

    monkeypatch.setattr(Path, "unlink", _raise_permission)
    with caplog.at_level(logging.WARNING, logger="dock2md.trajectory_preparation"):
        clear_stale_xtc_offsets(xtc)

    assert "Could not remove stale MDAnalysis XTC offset sidecar" in caplog.text
    assert ".whole.xtc_offsets.npz" in caplog.text


def test_prepare_trajectory_clears_stale_offsets_before_trjconv_write(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    sim_dir = tmp_path / "sim"
    sim_dir.mkdir()
    (sim_dir / "production.gro").write_text("gro\n", encoding="utf-8")
    (sim_dir / "production.tpr").write_bytes(b"tpr")
    (sim_dir / "production.xtc").write_bytes(b"xtc")

    analysis_ws = tmp_path / "analysis_traj"
    analysis_ws.mkdir()
    stale_npz = analysis_ws / ".whole.xtc_offsets.npz"
    stale_lock = analysis_ws / ".whole.xtc_offsets.lock"
    stale_npz.write_bytes(b"")
    stale_lock.write_text("stale", encoding="utf-8")

    prep_sys = SimpleNamespace(
        has_ligand=False,
        provenance=SimpleNamespace(receptor_source_path=None),
    )
    sim_run = SimulationRun(
        authoritative_state=AuthoritativeState(coordinate_path=sim_dir / "production.gro"),
        stage_status={"em": "completed", "nvt": "completed", "npt": "completed", "production": "completed"},
    )

    events: list[tuple[str, bool, bool]] = []
    monkeypatch.setattr(tp, "require_analysable_frames", lambda path: 3)
    monkeypatch.setattr(tp, "resolve_binary", lambda name, override=None: "/usr/bin/gmx")

    def _fake_run_gmx(gmx: str, args: list[str], *, cwd: Path, timeout=None, input_text=None) -> str:
        if args[0] == "make_ndx":
            return "  0 System              : 100 atoms\n  1 Protein             : 100 atoms\n"
        if args[0] == "trjconv":
            out_path = Path(args[args.index("-o") + 1])
            if out_path.name == "whole.xtc":
                events.append(("whole.xtc", stale_npz.exists(), stale_lock.exists()))
                out_path.write_bytes(b"whole")
            elif out_path.name == "whole.gro":
                out_path.write_text("title\n 2\n    1ALA      N    1   0.0   0.0   0.0\n    1ALA     CA    2   0.1   0.0   0.0\n 1.0 1.0 1.0\n", encoding="utf-8")
            else:
                out_path.write_bytes(b"clustered")
        return ""

    monkeypatch.setattr(tp, "run_gmx_command", _fake_run_gmx)
    res = prepare_trajectory(prep_sys, sim_run, analysis_ws)

    assert events == [("whole.xtc", False, False)]
    assert res.trajectory_path == analysis_ws / "whole.xtc"
    assert res.n_atoms == 2


def test_prepare_openmm_trajectory_clears_truncated_offsets_and_loads_cleanly(tmp_path: Path) -> None:
    mda = pytest.importorskip("MDAnalysis")

    pdb = tmp_path / "complex.pdb"
    pdb.write_text(_two_chain_complex_pdb(), encoding="utf-8")
    dcd = tmp_path / "production.dcd"
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        universe = mda.Universe(str(pdb))
        universe.dimensions = [60.0, 60.0, 60.0, 90.0, 90.0, 90.0]
        with mda.Writer(str(dcd), universe.atoms.n_atoms) as writer:
            for _ in range(3):
                writer.write(universe.atoms)

    prep_sys = MagicMock(spec=PreparedSystem)
    prep_sys.coordinate_path = str(pdb)
    prep_sys.has_ligand = True

    sim_run = MagicMock(spec=SimulationRun)
    sim_run.stage_status = {"production": "completed"}
    sim_run.authoritative_state = MagicMock()
    sim_run.authoritative_state.coordinate_path = tmp_path / "system.pdb"

    analysis_ws = tmp_path / "analysis_traj"
    analysis_ws.mkdir()
    truncated_npz = analysis_ws / ".production_chains_whole.xtc_offsets.npz"
    stale_lock = analysis_ws / ".production_chains_whole.xtc_offsets.lock"
    # Simulate an interrupted prior MDAnalysis offset write (0-byte .npz causes EOFError without cleanup).
    truncated_npz.write_bytes(b"")
    stale_lock.write_text("stale", encoding="utf-8")

    prepared_traj = prepare_openmm_trajectory(prep_sys, sim_run, analysis_ws)

    assert not truncated_npz.exists()
    assert not stale_lock.exists()
    assert prepared_traj.trajectory_path == analysis_ws / "production_chains_whole.xtc"

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        loaded = mda.Universe(str(prepared_traj.structure_path), str(prepared_traj.trajectory_path))
        assert len(loaded.trajectory) == 3
