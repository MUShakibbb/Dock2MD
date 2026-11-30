"""
test_gnina_runner.py

Structural (mocked-binary) tests for `GninaRunner`'s command
construction -- fast, no real subprocess. See
tests/integration/test_gnina_runner_real.py for real GNINA v1.1
execution (EV-RUN-009).
"""

from __future__ import annotations

from pathlib import Path

from dock2md.docking_runner import DockingBox, PreparedReceptor
from dock2md.gnina_runner import GninaRunner


def test_build_command_shape(monkeypatch):
    monkeypatch.setattr(
        "dock2md.gnina_runner.resolve_binary", lambda name, override=None: "/fake/gnina",
    )
    runner = GninaRunner(exhaustiveness=16, num_modes=20, seed=7, cnn_scoring="rescore")
    receptor = PreparedReceptor(path=Path("/tmp/receptor.pdbqt"))
    box = DockingBox(center=(1.0, 2.0, 3.0), size=(20.0, 20.0, 20.0))

    cmd = runner.build_command(receptor, Path("/tmp/ligand.pdbqt"), box, Path("/tmp/out.pdbqt"))

    assert cmd[0] == "/fake/gnina"
    assert "--receptor" in cmd and str(Path("/tmp/receptor.pdbqt")) in cmd
    assert "--ligand" in cmd and str(Path("/tmp/ligand.pdbqt")) in cmd
    assert "--center_x" in cmd and "1.0" in cmd
    assert "--exhaustiveness" in cmd and "16" in cmd
    assert "--num_modes" in cmd and "20" in cmd
    assert "--seed" in cmd and "7" in cmd
    assert "--cnn_scoring" in cmd and "rescore" in cmd
    assert "--out" in cmd and str(Path("/tmp/out.pdbqt")) in cmd


def test_build_command_omits_optional_flags_by_default(monkeypatch):
    monkeypatch.setattr(
        "dock2md.gnina_runner.resolve_binary", lambda name, override=None: "/fake/gnina",
    )
    runner = GninaRunner()
    receptor = PreparedReceptor(path=Path("/tmp/receptor.pdbqt"))
    box = DockingBox(center=(0.0, 0.0, 0.0))

    cmd = runner.build_command(receptor, Path("/tmp/ligand.pdbqt"), box, Path("/tmp/out.pdbqt"))

    assert "--seed" not in cmd
    assert "--cnn_scoring" not in cmd


def test_engine_name():
    assert GninaRunner.engine_name == "gnina"
