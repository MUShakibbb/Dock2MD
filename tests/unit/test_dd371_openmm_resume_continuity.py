"""
test_dd369_openmm_resume_continuity.py

DD-371 (finding F-O1 of the 0142946 qualification): after a kill past two checkpoints, `md run --resume`
on OpenMM reloaded the last checkpoint (step 3000) and appended to a trajectory and state table that
already held output up to step 4000, so the plan's 40 frames came out as 42 and the state table's steps
ran 3000, 3500, 4000, 3500, 4000. The files are now cut back to the checkpoint before the reporters
append, and a stage whose output is not the plan's fails.

These tests use a real three-particle OpenMM system on the CPU platform and the exact reporters the
backend uses, so the resume arithmetic is checked against what OpenMM actually writes.
"""

from __future__ import annotations

import os

import pytest

pytest.importorskip("openmm")
from openmm import LangevinMiddleIntegrator, NonbondedForce, Platform, System, Vec3
from openmm.app import DCDReporter, Simulation, StateDataReporter, Topology, element
from openmm.unit import kelvin, picosecond, picoseconds

from dock2md.exceptions import SimulationError
from dock2md.openmm_backend import (
    _check_stage_continuity, _dcd_layout, _truncate_dcd_to_frames, _truncate_state_table_to_step,
)

REPORT_INTERVAL = 10
STATE_INTERVAL = 5
CHECKPOINT_EVERY = 30
NSTEPS = 120


def _simulation(periodic: bool) -> Simulation:
    topology = Topology()
    residue = topology.addResidue("A", topology.addChain())
    for index in range(3):
        topology.addAtom(f"C{index}", element.carbon, residue)
    system = System()
    for _ in range(3):
        system.addParticle(12.0)
    if periodic:
        topology.setUnitCellDimensions(Vec3(3, 3, 3))
        system.setDefaultPeriodicBoxVectors(Vec3(3, 0, 0), Vec3(0, 3, 0), Vec3(0, 0, 3))
    force = NonbondedForce()
    for _ in range(3):
        force.addParticle(0, 0.3, 0.1)
    system.addForce(force)
    simulation = Simulation(
        topology, system, LangevinMiddleIntegrator(300 * kelvin, 1 / picosecond, 0.002 * picoseconds),
        Platform.getPlatformByName("CPU"),
    )
    simulation.context.setPositions([Vec3(0, 0, 0), Vec3(0.5, 0, 0), Vec3(1, 0.5, 0)])
    return simulation


def _attach(simulation, dcd, csv, append):
    simulation.reporters.append(DCDReporter(str(dcd), REPORT_INTERVAL, append=append))
    simulation.reporters.append(StateDataReporter(str(csv), STATE_INTERVAL, append=append, step=True, time=True))


def _killed_run(tmp_path, periodic, kill_after):
    """Run to `kill_after` steps checkpointing every CHECKPOINT_EVERY, as the backend does, then 'die'."""

    dcd, csv, chk = tmp_path / "p.dcd", tmp_path / "p.state.csv", tmp_path / "p.chk"
    simulation = _simulation(periodic)
    _attach(simulation, dcd, csv, append=False)
    while simulation.currentStep < kill_after:
        simulation.step(min(CHECKPOINT_EVERY, kill_after - simulation.currentStep))
        if simulation.currentStep % CHECKPOINT_EVERY == 0:
            simulation.saveCheckpoint(str(chk))
    for reporter in simulation.reporters:  # a SIGKILL leaves the files as written
        pass
    return dcd, csv, chk


def _resume(tmp_path, periodic, dcd, csv, chk, *, fix):
    simulation = _simulation(periodic)
    simulation.loadCheckpoint(str(chk))
    if fix:
        _truncate_dcd_to_frames(dcd, simulation.currentStep // REPORT_INTERVAL)
        _truncate_state_table_to_step(csv, simulation.currentStep)
    _attach(simulation, dcd, csv, append=True)
    while simulation.currentStep < NSTEPS:
        simulation.step(min(CHECKPOINT_EVERY, NSTEPS - simulation.currentStep))
    return simulation


def _steps(csv):
    return [int(line.split(",")[0]) for line in csv.read_text().splitlines() if not line.startswith("#")]


@pytest.mark.parametrize("periodic", [True, False])
def test_without_the_fix_a_resume_duplicates_output_as_the_campaign_saw(tmp_path, periodic):
    dcd, csv, chk = _killed_run(tmp_path, periodic, kill_after=70)  # checkpoint at 60, output to 70
    _resume(tmp_path, periodic, dcd, csv, chk, fix=False)
    assert _dcd_layout(dcd)[2] > NSTEPS // REPORT_INTERVAL
    steps = _steps(csv)
    assert any(later <= earlier for earlier, later in zip(steps, steps[1:]))
    with pytest.raises(SimulationError):
        _check_stage_continuity("production", dcd, csv, NSTEPS, REPORT_INTERVAL)


@pytest.mark.parametrize("periodic", [True, False])
@pytest.mark.parametrize("kill_after", [65, 70, 89])
def test_a_resumed_run_has_exactly_the_planned_frames_and_increasing_steps(tmp_path, periodic, kill_after):
    dcd, csv, chk = _killed_run(tmp_path, periodic, kill_after)
    _resume(tmp_path, periodic, dcd, csv, chk, fix=True)
    assert _dcd_layout(dcd)[2:] == (NSTEPS // REPORT_INTERVAL, True)
    steps = _steps(csv)
    assert steps == sorted(set(steps)) and steps[-1] == NSTEPS
    _check_stage_continuity("production", dcd, csv, NSTEPS, REPORT_INTERVAL)


def test_the_truncated_file_is_readable_by_mdanalysis(tmp_path):
    mda = pytest.importorskip("MDAnalysis")
    dcd, csv, chk = _killed_run(tmp_path, True, 70)
    _resume(tmp_path, True, dcd, csv, chk, fix=True)
    reader = mda.coordinates.DCD.DCDReader(str(dcd))
    assert len(reader) == NSTEPS // REPORT_INTERVAL


def test_a_torn_trailing_frame_is_cut_with_the_rest(tmp_path):
    dcd, csv, chk = _killed_run(tmp_path, True, 70)
    with open(dcd, "ab") as handle:
        handle.write(b"\x00" * 37)  # a write interrupted mid-frame
    assert _dcd_layout(dcd)[3] is False
    _truncate_dcd_to_frames(dcd, 60 // REPORT_INTERVAL)
    assert _dcd_layout(dcd)[2:] == (6, True)


def test_a_trajectory_shorter_than_the_checkpoint_is_refused(tmp_path):
    dcd, csv, chk = _killed_run(tmp_path, True, 70)
    with pytest.raises(SimulationError, match="behind the checkpoint"):
        _truncate_dcd_to_frames(dcd, 99)


def test_a_state_table_without_overshoot_is_left_alone(tmp_path):
    dcd, csv, chk = _killed_run(tmp_path, True, 60)
    before = csv.read_text()
    assert _truncate_state_table_to_step(csv, 60) == 0
    assert csv.read_text() == before


def test_a_stage_with_a_missing_frame_fails_its_continuity_check(tmp_path):
    dcd, csv, chk = _killed_run(tmp_path, True, 70)
    with pytest.raises(SimulationError, match="frames"):
        _check_stage_continuity("production", dcd, csv, NSTEPS, REPORT_INTERVAL)


# ---- the wiring: the backend's own stage runner -----------------------------------------------


def _backend_stage(tmp_path, *, kill_after, periodic=True, production_steps=NSTEPS, interval=REPORT_INTERVAL):
    """Run `OpenMMSimulationBackend._run_stage_unguarded('production')` as a resume of a killed run."""

    from types import SimpleNamespace

    from openmm import XmlSerializer

    from dock2md.openmm_backend import OpenMMSimulationBackend

    workspace = tmp_path / "ws"
    workspace.mkdir()
    if kill_after:
        dcd, csv, chk = _killed_run(workspace, periodic, kill_after)
        for source, name in ((dcd, "production.dcd"), (csv, "production.state.csv"), (chk, "production.chk")):
            assert source.name == {"production.dcd": "p.dcd", "production.state.csv": "p.state.csv",
                                   "production.chk": "p.chk"}[name]
            source.rename(workspace / name)
    model = _simulation(periodic)
    production = SimpleNamespace(
        timestep_fs=2.0, temperature_k=300.0, pressure_bar=None, seed=1,
        production_length_ns=production_steps * 0.002 / 1000.0,
        trajectory_interval_ps=interval * 0.002, stage_length_ps=None,
    )
    run = SimpleNamespace(commands_executed=[], stage_status={}, checkpoint_lineage=[], authoritative_state=None)
    backend = OpenMMSimulationBackend(
        platform_name="CPU", checkpoint_interval_steps=CHECKPOINT_EVERY, state_report_interval_steps=STATE_INTERVAL,
    )
    backend._run_stage_unguarded(
        "production", SimpleNamespace(production=production), model.system, model.topology,
        model.context.getState(getPositions=True).getPositions(), None,
        model.context.getState().getPeriodicBoxVectors() if periodic else None,
        workspace, run, attempt_continuation=bool(kill_after),
    )
    return workspace


@pytest.mark.parametrize("kill_after", [65, 70, 89])
def test_the_backends_resume_continues_a_killed_production_without_duplicates(tmp_path, kill_after):
    """Fails if the truncation is removed from `_run_stage_unguarded` (the helpers alone would not)."""
    workspace = _backend_stage(tmp_path, kill_after=kill_after)
    assert _dcd_layout(workspace / "production.dcd")[2:] == (NSTEPS // REPORT_INTERVAL, True)
    steps = _steps(workspace / "production.state.csv")
    assert steps == sorted(set(steps)) and steps[-1] == NSTEPS


def test_a_fresh_production_shorter_than_one_interval_passes_the_continuity_check(tmp_path):
    """No frame is ever reported, `DCDReporter` leaves its 0-byte file, and that is continuous."""
    workspace = _backend_stage(tmp_path, kill_after=0, production_steps=10, interval=5000)
    assert (workspace / "production.dcd").stat().st_size == 0


def test_a_resume_killed_before_the_first_frame_starts_the_trajectory_afresh(tmp_path):
    workspace = _backend_stage(tmp_path, kill_after=40, interval=50)  # checkpoint at 30, first frame at 50
    assert _dcd_layout(workspace / "production.dcd")[2:] == (NSTEPS // 50, True)
