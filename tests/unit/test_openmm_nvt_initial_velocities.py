"""NVT draws its own velocities; NPT and production continue the previous stage's (DD-488).

`minimizeEnergy` leaves OpenMM's initial zero velocities in the context, so an NVT that inherited
them started near 0 K and `protocol.seed` never reached the draw. These tests drive the backend's
real `_run_stage_unguarded` on a toy gas of non-interacting particles (no forces, so the kinetic
temperature after one step is the drawn one, up to one step of thermostat noise).
"""

from __future__ import annotations

from types import SimpleNamespace

import numpy as np
import pytest

pytest.importorskip("openmm")
from openmm import System, Vec3
from openmm import unit
from openmm.app import Topology, element

from dock2md.openmm_backend import OpenMMSimulationBackend

N = 1000
KB = 0.008314462618  # kJ/(mol K)


def _model():
    topology = Topology()
    residue = topology.addResidue("A", topology.addChain())
    system = System()
    for index in range(N):
        topology.addAtom(f"C{index}", element.carbon, residue)
        system.addParticle(12.0)
    topology.setUnitCellDimensions(Vec3(5, 5, 5))
    system.setDefaultPeriodicBoxVectors(Vec3(5, 0, 0), Vec3(0, 5, 0), Vec3(0, 0, 5))
    rng = np.random.default_rng(0)
    positions = [Vec3(*row) for row in rng.uniform(0, 5, size=(N, 3))]
    return system, topology, positions


def _run(tmp_path, stage, *, seed, velocities=None):
    system, topology, positions = _model()
    workspace = tmp_path / f"w{len(list(tmp_path.iterdir()))}"
    workspace.mkdir()
    protocol = SimpleNamespace(
        timestep_fs=2.0, temperature_k=300.0, pressure_bar=None, seed=seed,
        stage_length_ps=0.002, production_length_ns=None, trajectory_interval_ps=None,
    )
    run = SimpleNamespace(commands_executed=[], stage_status={}, checkpoint_lineage=[], authoritative_state=None)
    backend = OpenMMSimulationBackend(platform_name="CPU", checkpoint_interval_steps=10, state_report_interval_steps=10)
    _, new_velocities, _ = backend._run_stage_unguarded(
        stage, SimpleNamespace(**{stage: protocol}), system, topology, positions, velocities,
        system.getDefaultPeriodicBoxVectors(), workspace, run,
    )
    return np.array(new_velocities.value_in_unit(unit.nanometer / unit.picosecond))


def _temperature(v):
    return float((12.0 * (v ** 2).sum()) / (3 * N * KB))


ZEROS = [Vec3(0, 0, 0)] * N


def test_nvt_started_from_zero_velocities_reaches_the_target_temperature(tmp_path):
    """Fails without the fix: inherited zeros leave the kinetic temperature near 0 K after one step."""
    assert _temperature(_run(tmp_path, "nvt", seed=7, velocities=ZEROS)) == pytest.approx(300.0, rel=0.15)


def test_nvt_with_no_inherited_velocities_also_draws_them(tmp_path):
    assert _temperature(_run(tmp_path, "nvt", seed=7)) == pytest.approx(300.0, rel=0.15)


def test_the_seed_reaches_the_nvt_draw(tmp_path):
    a = _run(tmp_path, "nvt", seed=7, velocities=ZEROS).ravel()
    b = _run(tmp_path, "nvt", seed=7, velocities=ZEROS).ravel()
    c = _run(tmp_path, "nvt", seed=8, velocities=ZEROS).ravel()
    assert np.corrcoef(a, b)[0, 1] > 0.99
    assert abs(np.corrcoef(a, c)[0, 1]) < 0.2


def test_npt_continues_the_velocities_it_is_given(tmp_path):
    inherited = _run(tmp_path, "nvt", seed=3, velocities=ZEROS)
    given = [Vec3(*row) for row in inherited]
    out = _run(tmp_path, "npt", seed=99, velocities=given).ravel()
    assert np.corrcoef(inherited.ravel(), out)[0, 1] > 0.99
    other = _run(tmp_path, "npt", seed=99, velocities=[Vec3(*row) for row in _run(tmp_path, "nvt", seed=4, velocities=ZEROS)]).ravel()
    assert abs(np.corrcoef(out, other)[0, 1]) < 0.2
