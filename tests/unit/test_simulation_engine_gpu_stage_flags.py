"""
test_simulation_engine_gpu_stage_flags.py

DD-268 (Colab finding F-15): `dock2md md run --device gpu` on a real
GROMACS 2026.3 CUDA build stopped at energy minimisation -- "PME GPU
does not support: Non-dynamical integrator". `--device gpu` resolved to
one flag set (`-nb gpu -pme gpu -bonded gpu -update gpu`) that
`SimulationEngine` appended to every `mdrun`, EM included.

These tests pin the per-stage flag sets: a stage whose `.mdp`
integrator is non-dynamical (EM, `integrator = steep`) gets only
`-nb gpu`; every dynamics stage -- and its `-cpi` continuation -- keeps
the full set; AUTO and CPU pass exactly what they passed before.

Pure-Python: `SimulationEngine._run_command` is replaced by a recorder
that touches the files a real `mdrun` would leave, so no GROMACS
subprocess runs. A real GPU run is DD-268's merge gate, not this file.
"""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest

from dock2md.execution_policy import ExecutionPolicy
from dock2md.execution_preferences import DevicePreference, resolve_gromacs_device
from dock2md.md_run_orchestrator import _build_simulation_backend
from dock2md.parameterization_backend import GromacsLigandTopology, NativeLigandParameters, ParameterSource
from dock2md.preparation_engine import PreparationProvenance, PreparedSystem
from dock2md.simulation_engine import (
    AuthoritativeState,
    SimulationEngine,
    SimulationRun,
    SimulationRunV2,
)

_FULL_GPU = ["-nb", "gpu", "-pme", "gpu", "-bonded", "gpu", "-update", "gpu"]
_FULL_CPU = ["-nb", "cpu", "-pme", "cpu", "-bonded", "cpu", "-update", "cpu"]

_GPU_CAPABLE_VERSION_OUTPUT = "GROMACS version:    2026.3\nGPU support:        CUDA\n"

_CONVERGED_LOG = "Steepest Descents converged to Fmax < 1000 in 1547 steps\n"

_LIGAND_ITP = """[ moleculetype ]
; Name  nrexcl
ligand  3

[ atoms ]
;   nr  type  resi  res  atom  cgnr  charge
     1    c3     1  MOL    C1     1   0.000
"""


def _fake_prepared_system(prep_dir: Path) -> PreparedSystem:
    ligand_itp = prep_dir / "ligand.itp"
    ligand_itp.write_text(_LIGAND_ITP)
    native = NativeLigandParameters(
        backend_identity="fake", backend_tool_version="1.0",
        force_field_family="GAFF2", force_field_version="1.0",
        charge_method="fake", atom_typing_method="fake",
        source=ParameterSource.GENERATED,
        topology_path=ligand_itp, coordinate_path=prep_dir / "ligand.gro",
        parameter_quality_notes=(), backend_run_diagnostics="fake", net_charge=0.0,
    )
    topology = GromacsLigandTopology(
        itp_path=ligand_itp, coordinate_path=prep_dir / "ligand.gro",
        exporter_identity="fake", exporter_tool_identity="fake", exporter_tool_version="1.0",
        native_parameters=native,
    )
    provenance = PreparationProvenance(
        ligand_topology=topology, receptor_source_path=prep_dir / "receptor.pdb",
        receptor_force_field="amber14sb", ions_added={"NA": 0, "CL": 0}, gmx_version="fake",
    )
    return PreparedSystem(
        topology_path=prep_dir / "system.top", coordinate_path=prep_dir / "system.gro",
        force_field_family="GAFF2", water_model="tip3p",
        declared_net_charge=0.0, actual_net_charge=0.0, provenance=provenance,
    )


@pytest.fixture
def recorded_commands(monkeypatch):
    """Every command `SimulationEngine` would run, in order. The fake
    `mdrun` leaves `.gro`/`.cpt`/`.edr`/`.xtc` and a converged EM log
    behind, as the real one does (a stage with a file missing is no longer
    recorded `completed`, F-G1)."""

    commands: list[list[str]] = []

    def fake_run_command(self, stage, label, cmd, workspace, run):
        commands.append(list(cmd))
        if "mdrun" in cmd:
            deffnm = Path(cmd[cmd.index("-deffnm") + 1])
            for suffix in (".gro", ".cpt", ".edr", ".xtc"):
                deffnm.with_name(deffnm.name + suffix).write_text("fake")
            deffnm.with_name(deffnm.name + ".log").write_text(_CONVERGED_LOG)
        return subprocess.CompletedProcess(cmd, 0, "", "")

    monkeypatch.setattr(SimulationEngine, "_run_command", fake_run_command)
    return commands


def _resolved(monkeypatch, preference: DevicePreference):
    monkeypatch.setattr(
        subprocess, "run",
        lambda cmd, **kw: subprocess.CompletedProcess(cmd, 0, _GPU_CAPABLE_VERSION_OUTPUT, ""),
    )
    return resolve_gromacs_device(preference, gmx_bin=sys.executable)


def _engine_for(resolved) -> SimulationEngine:
    """Built exactly as `md run` builds it: orchestrator -> backend -> engine."""

    config = SimpleNamespace(engine="gromacs", gmx_bin="gmx", nt=None)
    return _build_simulation_backend(config, resolved)._engine


def _device_tail(cmd: list[str]) -> list[str]:
    """The flags after `-deffnm <x>` (and `-cpi <x>` for a continuation)."""

    tail = cmd[cmd.index("-deffnm") + 2:]
    if "-cpi" in tail:
        tail = tail[tail.index("-cpi") + 2:]
    return tail


def _mdrun_tails(commands: list[list[str]]) -> list[list[str]]:
    return [_device_tail(cmd) for cmd in commands if "mdrun" in cmd]


def _run_v1_stages(tmp_path, engine, stages, *, continuation=False):
    prep_dir = tmp_path / "prep"
    prep_dir.mkdir(exist_ok=True)
    prepared = _fake_prepared_system(prep_dir)
    plan = ExecutionPolicy().build_gromacs_plan(prepared, {})
    workspace = tmp_path / "sim"
    workspace.mkdir(exist_ok=True)
    run = SimulationRun()
    state = AuthoritativeState(coordinate_path=prepared.coordinate_path)
    for stage in stages:
        if continuation:
            (workspace / f"{stage}.tpr").write_text("fake tpr")
            (workspace / f"{stage}.cpt").write_text("fake cpt")
        state = engine._run_stage_unguarded(
            "gmx", stage, plan, prepared, state, run, workspace,
            attempt_continuation=continuation,
        )
    return run


def _run_v2_stages(tmp_path, engine, stages, *, continuation=False):
    prep_dir = tmp_path / "prep"
    prep_dir.mkdir(exist_ok=True)
    prepared = _fake_prepared_system(prep_dir)
    plan = ExecutionPolicy().build_gromacs_plan_v2(
        prepared, {"temperature_k": 300.0, "production_length_ns": 0.001},
    )
    workspace = tmp_path / "sim"
    workspace.mkdir(exist_ok=True)
    run = SimulationRunV2()
    state = AuthoritativeState(coordinate_path=prepared.coordinate_path)
    for stage in stages:
        if continuation:
            (workspace / f"{stage}.tpr").write_text("fake tpr")
            (workspace / f"{stage}.cpt").write_text("fake cpt")
        state = engine._run_stage_v2_unguarded(
            "gmx", stage, plan, prepared, prep_dir / "system_v2.top", state, run, workspace,
            attempt_continuation=continuation,
        )
    return run


# ---------------------------------------------------------------- resolution


def test_gpu_resolves_nb_only_for_minimisation_and_full_set_for_dynamics(monkeypatch):
    resolved = _resolved(monkeypatch, DevicePreference.GPU)

    assert resolved.mdrun_device_flags == tuple(_FULL_GPU)
    assert resolved.mdrun_minimization_device_flags == ("-nb", "gpu")


@pytest.mark.parametrize("mdp_line, dynamical", [
    ("integrator              = steep", False),
    ("integrator = cg", False),
    ("integrator = l-bfgs", False),
    ("integrator = l_bfgs", False),
    ("integrator = nm", False),
    ("integrator              = md", True),
    ("integrator = md-vv", True),
    ("integrator = SD ; stochastic", True),
    ("integrator = bd", True),
    ("; no integrator line -> GROMACS default md", True),
])
def test_integrator_classification_follows_gromacs_dynamical_set(mdp_line, dynamical):
    from dock2md.simulation_engine import _is_dynamical_integrator

    assert _is_dynamical_integrator(f"title = x\n{mdp_line}\nnsteps = 10\n") is dynamical


# ------------------------------------------------------------- v1, fresh runs


def test_gpu_em_gets_no_pme_or_update_gpu_and_dynamics_get_full_set(tmp_path, monkeypatch, recorded_commands):
    engine = _engine_for(_resolved(monkeypatch, DevicePreference.GPU))
    _run_v1_stages(tmp_path, engine, ("em", "nvt", "npt", "production"))

    em, nvt, npt, production = _mdrun_tails(recorded_commands)
    assert em == ["-nb", "gpu"]
    assert "-pme" not in em and "-update" not in em and "-bonded" not in em
    assert nvt == npt == production == _FULL_GPU


def test_gpu_stage_flags_compose_with_nt_override(tmp_path, monkeypatch, recorded_commands):
    resolved = _resolved(monkeypatch, DevicePreference.GPU)
    config = SimpleNamespace(engine="gromacs", gmx_bin="gmx", nt=8)
    engine = _build_simulation_backend(config, resolved)._engine
    _run_v1_stages(tmp_path, engine, ("em", "nvt"))

    em, nvt = _mdrun_tails(recorded_commands)
    assert em == ["-nt", "8", "-nb", "gpu"]
    assert nvt == ["-nt", "8", *_FULL_GPU]


# ------------------------------------------------------- v1, -cpi continuations


def test_gpu_dynamics_continuations_keep_full_set(tmp_path, monkeypatch, recorded_commands):
    engine = _engine_for(_resolved(monkeypatch, DevicePreference.GPU))
    run = _run_v1_stages(tmp_path, engine, ("nvt", "npt", "production"), continuation=True)

    assert run.continued_stages == ["nvt", "npt", "production"]
    assert all("-cpi" in cmd for cmd in recorded_commands)
    assert _mdrun_tails(recorded_commands) == [_FULL_GPU] * 3


def test_gpu_em_continuation_gets_minimisation_flags(tmp_path, monkeypatch, recorded_commands):
    """Real EM writes no `.cpt`, so this path is defensive -- but if it
    is ever taken, it must not carry `-pme gpu` either."""

    engine = _engine_for(_resolved(monkeypatch, DevicePreference.GPU))
    _run_v1_stages(tmp_path, engine, ("em",), continuation=True)

    assert "-cpi" in recorded_commands[0]
    assert _mdrun_tails(recorded_commands) == [["-nb", "gpu"]]


# ------------------------------------------------------------------- Protocol v2


def test_gpu_v2_minimize_gets_nb_only_and_dynamics_full_set(tmp_path, monkeypatch, recorded_commands):
    engine = _engine_for(_resolved(monkeypatch, DevicePreference.GPU))
    _run_v2_stages(tmp_path, engine, ("minimize", "solvent_relax", "density_relax", "production_v2"))

    minimize, solvent_relax, density_relax, production = _mdrun_tails(recorded_commands)
    assert minimize == ["-nb", "gpu"]
    assert solvent_relax == density_relax == production == _FULL_GPU


def test_gpu_v2_dynamics_continuation_keeps_full_set(tmp_path, monkeypatch, recorded_commands):
    engine = _engine_for(_resolved(monkeypatch, DevicePreference.GPU))
    _run_v2_stages(tmp_path, engine, ("thermalize",), continuation=True)

    assert "-cpi" in recorded_commands[0]
    assert _mdrun_tails(recorded_commands) == [_FULL_GPU]


# ------------------------------------------------------ AUTO / CPU unchanged


@pytest.mark.parametrize("preference, expected", [
    (DevicePreference.AUTO, []),
    (DevicePreference.CPU, _FULL_CPU),
])
def test_auto_and_cpu_pass_one_flag_set_to_every_stage(tmp_path, monkeypatch, recorded_commands, preference, expected):
    resolved = _resolved(monkeypatch, preference)
    engine = _engine_for(resolved)
    _run_v1_stages(tmp_path, engine, ("em", "nvt", "npt", "production"))

    assert list(resolved.mdrun_device_flags) == expected
    assert _mdrun_tails(recorded_commands) == [expected] * 4


def test_engine_built_with_device_flags_only_keeps_one_flag_set(tmp_path, recorded_commands):
    """Any caller that predates DD-268 (no `minimization_device_flags`)
    gets exactly the old behavior."""

    engine = SimulationEngine(gmx_bin="gmx", device_flags=tuple(_FULL_CPU))
    _run_v1_stages(tmp_path, engine, ("em", "nvt"))

    assert _mdrun_tails(recorded_commands) == [_FULL_CPU, _FULL_CPU]
