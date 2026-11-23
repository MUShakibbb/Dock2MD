"""
test_dd356_production_frame_floor.py

DD-356 (DN-036): a production shorter than two trajectory intervals is refused when the config is
read, and an existing run whose trajectory has fewer than two frames is refused at analysis.

Before this, a production shorter than one interval wrote a 0-byte `production.dcd` on OpenMM
(the `DCDReporter` never reports step 0), every stage was marked completed, and analysis failed with
an MDAnalysis header error that resume repeated. A production of one interval gave a one-frame
trajectory, and with `pca`/`covariance`/`dccm` left out of the analysis list the run exited 0 with
RMSF 0.0 for every residue: success without a usable trajectory.

The frame rule, measured (EV-BENCH, DD-356): with `nsteps = round(production_ps / dt)` and
`interval = round(trajectory_interval_ps / dt)`, both engines write `nsteps // interval` frames after
t = 0. OpenMM writes nothing at step 0; GROMACS also writes step 0 (`nstxout-compressed`), which is
the starting structure and not production dynamics, so it is not counted.
"""

from __future__ import annotations

import shutil
import warnings
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import MagicMock

import numpy as np
import pytest

from dock2md.exceptions import AnalysisError, Dock2MDError
from dock2md.md_workflow_config import (
    DEFAULT_PRODUCTION_LENGTH_NS, DEFAULT_TIMESTEP_FS, DEFAULT_TRAJECTORY_INTERVAL_PS,
    MIN_PRODUCTION_FRAMES, MDWorkflowConfigError, load_md_workflow_config, production_frame_count,
)

RECEPTOR = Path(__file__).parent.parent / "fixtures" / "rdock" / "1YET_receptor.pdb"


def _yaml(tmp_path: Path, protocol_block: str, engine: str) -> Path:
    shutil.copy(RECEPTOR, tmp_path / "receptor.pdb")
    path = tmp_path / "md.yaml"
    path.write_text(
        f"engine: {engine}\n"
        "force_field:\n  gaff2:\n    enabled: true\n"
        "input:\n  apo:\n    file: receptor.pdb\n"
        f"protocol:\n{protocol_block}"
        "output:\n  workspace: run_output\n",
        encoding="utf-8",
    )
    return path


def _text(error: Dock2MDError) -> str:
    return str(error)


# ---- the arithmetic --------------------------------------------------------------------------


@pytest.mark.parametrize("protocol, expected", [
    ({}, 1000),                                                                  # shipped defaults
    ({"production_length_ns": 0.005}, 0),                                        # DN-036 run 1
    ({"production_length_ns": 0.012}, 1),                                        # DN-036 run 3
    ({"production_length_ns": 0.0199}, 1),
    ({"production_length_ns": 0.02}, 2),
    ({"production_length_ns": 0.002, "trajectory_interval_ps": 1.0}, 2),
    ({"production_length_ns": 1.0, "trajectory_interval_ps": 600.0}, 1),
    ({"production_length_ns": 0.02, "timestep_fs": 4.0}, 2),
    # interval rounding: 1.0 ps / 4 fs = 250 steps; 0.0005 ns = 125 steps -> 0 frames
    ({"production_length_ns": 0.0005, "trajectory_interval_ps": 1.0, "timestep_fs": 4.0}, 0),
])
def test_frames_after_t0_follow_the_backends_step_arithmetic(protocol, expected):
    assert production_frame_count(protocol) == expected


def test_non_positive_or_non_numeric_inputs_are_left_to_the_other_validators():
    assert production_frame_count({"trajectory_interval_ps": 0}) is None
    assert production_frame_count({"timestep_fs": -2.0}) is None
    assert production_frame_count({"production_length_ns": "ten"}) is None


def test_the_defaults_are_the_ones_execution_policy_uses():
    """A drift guard: the frame count must be computed from the values the run will actually use."""

    from dock2md.execution_policy import ExecutionPolicy
    from dock2md.force_field_policy import get_receptor_policy

    policy = get_receptor_policy("GAFF2", require_ff_dir=False)
    production = ExecutionPolicy()._stage_settings("production", {}, policy)
    assert production["timestep_fs"] == DEFAULT_TIMESTEP_FS
    assert production["production_length_ns"] == DEFAULT_PRODUCTION_LENGTH_NS
    assert production["trajectory_interval_ps"] == DEFAULT_TRAJECTORY_INTERVAL_PS
    assert MIN_PRODUCTION_FRAMES == 2


# ---- refusal at config read ------------------------------------------------------------------


@pytest.mark.parametrize("engine", ["gromacs", "openmm"])
@pytest.mark.parametrize("length_ns, frames", [(0.005, 0), (0.015, 1)])
def test_a_production_under_two_intervals_is_refused_at_config_read(tmp_path, engine, length_ns, frames):
    block = f"  production_length_ns: {length_ns}\n  trajectory_interval_ps: 10.0\n"
    with pytest.raises(MDWorkflowConfigError) as caught:
        load_md_workflow_config(_yaml(tmp_path, block, engine))
    text = _text(caught.value)
    assert "protocol.production_length_ns" in text
    assert "protocol.trajectory_interval_ps" in text
    assert f"{frames} frame" in text
    # the minimal fix: the shortest production that works at this interval, or the longest interval
    assert "0.02" in text
    assert "7.5" in text if length_ns == 0.015 else "2.5" in text


@pytest.mark.parametrize("engine", ["gromacs", "openmm"])
def test_exactly_two_frames_loads(tmp_path, engine):
    block = "  production_length_ns: 0.02\n  trajectory_interval_ps: 10.0\n"
    config = load_md_workflow_config(_yaml(tmp_path, block, engine))
    assert config.protocol["production_length_ns"] == 0.02


@pytest.mark.parametrize("engine", ["gromacs", "openmm"])
def test_an_interval_longer_than_half_the_production_is_refused(tmp_path, engine):
    block = "  production_length_ns: 1.0\n  trajectory_interval_ps: 600.0\n"
    with pytest.raises(MDWorkflowConfigError, match="1 frame"):
        load_md_workflow_config(_yaml(tmp_path, block, engine))


def test_the_default_interval_with_a_short_production_is_refused(tmp_path):
    """`trajectory_interval_ps` omitted: the 10 ps default the run would use is the one checked."""

    with pytest.raises(MDWorkflowConfigError, match="protocol.trajectory_interval_ps"):
        load_md_workflow_config(_yaml(tmp_path, "  production_length_ns: 0.01\n", "gromacs"))


# ---- md quick (no loader) --------------------------------------------------------------------


def _quick_inputs(tmp_path: Path, time_ns, engine="openmm"):
    from dock2md.md_quick_config import QuickMDInputs

    (tmp_path / "complex.pdb").write_text("placeholder\n")
    (tmp_path / "ligand.sdf").write_text("placeholder\n")
    return QuickMDInputs(
        complex_path=tmp_path / "complex.pdb", ligand_path=tmp_path / "ligand.sdf",
        str_path=None, mol2_path=None, ff_dir=None, offxml=None, forcefield=None,
        identifier=None, ligand_resname=None, time_ns=time_ns, temperature_k=None,
        workspace=tmp_path / "ws", resume=False, gmx_bin=None, nt=None, engine=engine,
    )


@pytest.mark.parametrize("engine", ["gromacs", "openmm"])
def test_md_quick_time_under_two_intervals_is_refused(tmp_path, engine):
    from dock2md.md_quick_config import build_quick_md_config

    with pytest.raises(MDWorkflowConfigError) as caught:
        build_quick_md_config(_quick_inputs(tmp_path, 0.005, engine))
    text = _text(caught.value)
    assert "--time" in text
    assert "trajectory_interval_ps" in text
    assert "0 frame" in text


@pytest.mark.parametrize("time_ns", [None, 0.02, 10.0])
def test_md_quick_defaults_and_two_frames_build(tmp_path, time_ns):
    from dock2md.md_quick_config import build_quick_md_config

    build_quick_md_config(_quick_inputs(tmp_path, time_ns))


# ---- synthetic trajectories ------------------------------------------------------------------


_PROTEIN_PDB = "\n".join([
    "CRYST1   60.000   60.000   60.000  90.00  90.00  90.00 P 1           1",
    "ATOM      1  N   ALA A   1      11.104  13.727  15.654  1.00  0.00           N  ",
    "ATOM      2  CA  ALA A   1      12.104  13.727  15.654  1.00  0.00           C  ",
    "ATOM      3  CA  GLY A   2      15.104  13.727  15.654  1.00  0.00           C  ",
    "ATOM      4  CA  SER A   3      18.104  14.727  15.654  1.00  0.00           C  ",
    "ATOM      5  CA  LYS A   4      21.104  13.727  16.654  1.00  0.00           C  ",
    "END",
]) + "\n"


def _write_frames(structure: Path, out: Path, n_frames: int) -> None:
    """`n_frames` frames of `structure`, jittered; `n_frames == 0` gives the 0-byte file OpenMM leaves."""

    import MDAnalysis as mda

    if n_frames == 0:
        out.write_bytes(b"")
        return
    rng = np.random.default_rng(0)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        universe = mda.Universe(str(structure))
        universe.dimensions = [60.0, 60.0, 60.0, 90.0, 90.0, 90.0]
        start = universe.atoms.positions.copy()
        with mda.Writer(str(out), universe.atoms.n_atoms) as writer:
            for _ in range(n_frames):
                universe.atoms.positions = start + rng.normal(scale=0.3, size=start.shape)
                writer.write(universe.atoms)


# ---- analysis guard: OpenMM ------------------------------------------------------------------


def _openmm_run(tmp_path: Path, n_frames: int):
    from dock2md.openmm_trajectory_preparation import prepare_openmm_trajectory
    from dock2md.preparation_engine import PreparedSystem
    from dock2md.simulation_engine import SimulationRun

    structure = tmp_path / "system.pdb"
    structure.write_text(_PROTEIN_PDB, encoding="utf-8")
    _write_frames(structure, tmp_path / "production.dcd", n_frames)

    prep_sys = MagicMock(spec=PreparedSystem)
    prep_sys.coordinate_path = str(structure)
    prep_sys.has_ligand = False
    sim_run = MagicMock(spec=SimulationRun)
    sim_run.stage_status = {"production": "completed"}
    sim_run.authoritative_state = MagicMock()
    sim_run.authoritative_state.coordinate_path = tmp_path / "production.pdb"
    return prepare_openmm_trajectory(prep_sys, sim_run, tmp_path / "analysis")


@pytest.mark.parametrize("n_frames", [0, 1])
def test_openmm_analysis_refuses_a_trajectory_under_two_frames(tmp_path, n_frames):
    with pytest.raises(AnalysisError) as caught:
        _openmm_run(tmp_path, n_frames)
    text = _text(caught.value)
    assert "protocol.production_length_ns" in text
    assert "protocol.trajectory_interval_ps" in text
    assert f"{n_frames} frame" in text
    assert "premature EOF" not in text.split("\n")[0]


def test_openmm_analysis_accepts_two_frames(tmp_path):
    traj = _openmm_run(tmp_path, 2)
    assert traj.trajectory_path == tmp_path / "production.dcd"


# ---- analysis guard: GROMACS -----------------------------------------------------------------


def _gromacs_run(monkeypatch, tmp_path: Path, n_frames: int, stage: str = "production"):
    from dock2md import trajectory_preparation as tp

    sim_dir = tmp_path / "sim"
    sim_dir.mkdir()
    structure = tmp_path / "system.pdb"
    structure.write_text(_PROTEIN_PDB, encoding="utf-8")
    _write_frames(structure, sim_dir / f"{stage}.xtc", n_frames)
    (sim_dir / f"{stage}.tpr").write_bytes(b"")
    (sim_dir / f"{stage}.gro").write_bytes(b"")

    gmx_calls: list[list[str]] = []

    def fake(gmx, args, *, cwd, timeout, input_text=""):
        gmx_calls.append(list(args))
        if args and args[0] == "trjconv" and "-dump" in args:
            Path(args[args.index("-o") + 1]).write_text("fake\n 5\n")
        return ""

    monkeypatch.setattr(tp, "run_gmx_command", fake)
    monkeypatch.setattr(tp, "resolve_binary", lambda *a, **k: "gmx")
    monkeypatch.setattr(tp, "list_ndx_groups", lambda *a, **k: {"System": 0, "Protein": 1})
    prepared_system = SimpleNamespace(
        has_ligand=False, provenance=SimpleNamespace(ligand_topology=SimpleNamespace(itp_path=None)),
    )
    simulation_run = SimpleNamespace(
        stage_status={stage: "completed"},
        authoritative_state=SimpleNamespace(coordinate_path=sim_dir / f"{stage}.gro"),
    )
    result = tp.prepare_trajectory(
        prepared_system, simulation_run, tmp_path / "work", gmx_bin="gmx", production_stage_name=stage,
    )
    return result, gmx_calls


@pytest.mark.parametrize("stage", ["production", "production_v2"])
@pytest.mark.parametrize("n_frames", [0, 1])
def test_gromacs_analysis_refuses_a_trajectory_under_two_frames_before_any_gmx_call(
    monkeypatch, tmp_path, n_frames, stage,
):
    from dock2md import trajectory_preparation as tp

    calls: list = []
    monkeypatch.setattr(tp, "run_gmx_command", lambda *a, **k: calls.append(a) or "")
    with pytest.raises(AnalysisError) as caught:
        _gromacs_run(monkeypatch, tmp_path, n_frames, stage)
    text = _text(caught.value)
    assert "protocol.production_length_ns" in text
    assert "protocol.trajectory_interval_ps" in text
    assert f"{n_frames} frame" in text


def test_gromacs_analysis_accepts_two_frames(monkeypatch, tmp_path):
    result, calls = _gromacs_run(monkeypatch, tmp_path, 2)
    assert any(c[0] == "trjconv" for c in calls)
    assert result.trajectory_path.name == "whole.xtc"


# ---- analyzers refuse n < 2 instead of returning zeros ---------------------------------------


def _prepared(tmp_path: Path, n_frames: int):
    from dock2md.trajectory_preparation import PreparedTrajectory

    structure = tmp_path / "system.pdb"
    structure.write_text(_PROTEIN_PDB, encoding="utf-8")
    trajectory = tmp_path / "traj.xtc"
    _write_frames(structure, trajectory, n_frames)
    return PreparedTrajectory(
        structure_path=structure, trajectory_path=trajectory, ligand_residue_name=None,
        protein_selection="protein", ligand_selection=None, n_atoms=5,
    )


def _analyzers():
    from dock2md.dynamics_analysis import DCCMAnalyzer, PCAAnalyzer, ResidueCovarianceAnalyzer
    from dock2md.structural_analysis import RMSFAnalyzer

    return [RMSFAnalyzer, PCAAnalyzer, ResidueCovarianceAnalyzer, DCCMAnalyzer]


@pytest.mark.parametrize("analyzer_index", range(4), ids=["rmsf", "pca", "covariance", "dccm"])
def test_fluctuation_analyses_refuse_a_single_frame(tmp_path, analyzer_index):
    analyzer = _analyzers()[analyzer_index]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        with pytest.raises(AnalysisError, match="at least 2 frames"):
            analyzer().run(_prepared(tmp_path, 1))


def test_rmsf_on_two_frames_is_computed(tmp_path):
    from dock2md.structural_analysis import RMSFAnalyzer

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        profile = RMSFAnalyzer().run(_prepared(tmp_path, 2))
    assert any(v > 0.0 for v in profile.values_nm)
