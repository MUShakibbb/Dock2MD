"""
test_gromacs_backend.py

Pure-Python coverage that `GROMACSPreparationBackend`/
`GROMACSSimulationBackend` are genuinely thin, zero-behavior-change
adapters (DD-079's own validation commitment) -- confirms construction
delegates to real `PreparationEngine`/`SimulationEngine` with the same
arguments, not that GROMACS itself runs correctly (that is already
covered, unchanged, by `test_preparation_engine*.py`/
`test_simulation_engine*.py`).
"""

from __future__ import annotations

from dock2md.gromacs_backend import GROMACSPreparationBackend, GROMACSSimulationBackend
from dock2md.preparation_engine import PreparationEngine
from dock2md.simulation_engine import SimulationEngine


def test_preparation_backend_wraps_a_real_preparation_engine():
    backend = GROMACSPreparationBackend(gmx_bin="/fake/gmx", timeout=42.0)
    assert isinstance(backend._engine, PreparationEngine)
    assert backend._engine.gmx_bin == "/fake/gmx"
    assert backend._engine.timeout == 42.0


def test_preparation_backend_forwards_ff_dir_overrides():
    overrides = {"CGenFF": "/fake/ff/dir"}
    backend = GROMACSPreparationBackend(ff_dir_overrides=overrides)
    assert backend._engine.ff_dir_overrides == overrides


def test_simulation_backend_wraps_a_real_simulation_engine():
    backend = GROMACSSimulationBackend(gmx_bin="/fake/gmx", timeout=10.0, nt_override=4)
    assert isinstance(backend._engine, SimulationEngine)
    assert backend._engine.gmx_bin == "/fake/gmx"
    assert backend._engine.nt_override == 4


def test_backend_identity_is_gromacs():
    assert GROMACSPreparationBackend().backend_identity == "gromacs"
    assert GROMACSSimulationBackend().backend_identity == "gromacs"
