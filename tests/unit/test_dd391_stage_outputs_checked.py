"""
F-G1: a stage is `completed` only if the files it leaves exist and are not empty.

`mdrun` exiting 0 was the whole test: the qualification (G-05) deleted
`production.gro` and `production.log` after a clean `mdrun` and the run still
exited 0 with a ledger row `completed` pointing at a file that was not there and
`equilibration_evidence.production = {}`. The check is additive: it reads no
content and changes no command, `.mdp` or topology, so a stage that passes it is
the stage that was recorded `completed` before.
"""

from __future__ import annotations

import subprocess
from pathlib import Path

import pytest

from dock2md.exceptions import SimulationError
from dock2md.execution_policy import ExecutionPolicy
from dock2md.parameterization_backend import GromacsLigandTopology, NativeLigandParameters, ParameterSource
from dock2md.preparation_engine import PreparationProvenance, PreparedSystem
from dock2md.simulation_engine import (
    AuthoritativeState,
    SimulationEngine,
    SimulationRun,
    SimulationRunV2,
    _check_stage_outputs,
)

_CONVERGED_LOG = "Steepest Descents converged to Fmax < 1000 in 1547 steps\n"
_ITP = "[ moleculetype ]\nligand 3\n\n[ atoms ]\n     1    c3     1  MOL    C1     1   0.000\n"


def _prepared(prep_dir: Path) -> PreparedSystem:
    itp = prep_dir / "ligand.itp"
    itp.write_text(_ITP)
    native = NativeLigandParameters(
        backend_identity="fake", backend_tool_version="1.0", force_field_family="GAFF2",
        force_field_version="1.0", charge_method="fake", atom_typing_method="fake",
        source=ParameterSource.GENERATED, topology_path=itp, coordinate_path=prep_dir / "ligand.gro",
        parameter_quality_notes=(), backend_run_diagnostics="fake", net_charge=0.0,
    )
    topology = GromacsLigandTopology(
        itp_path=itp, coordinate_path=prep_dir / "ligand.gro", exporter_identity="fake",
        exporter_tool_identity="fake", exporter_tool_version="1.0", native_parameters=native,
    )
    provenance = PreparationProvenance(
        ligand_topology=topology, receptor_source_path=prep_dir / "receptor.pdb",
        receptor_force_field="amber14sb", ions_added={"NA": 0, "CL": 0}, gmx_version="fake",
    )
    return PreparedSystem(
        topology_path=prep_dir / "system.top", coordinate_path=prep_dir / "system.gro",
        force_field_family="GAFF2", water_model="tip3p", declared_net_charge=0.0,
        actual_net_charge=0.0, provenance=provenance,
    )


def _engine_writing(monkeypatch, *, skip=(), empty=()):
    """An engine whose `mdrun` leaves the full output set except `skip` (and `empty` ones as 0 bytes)."""

    commands: list[list[str]] = []

    def fake_run_command(self, stage, label, cmd, workspace, run):
        commands.append(list(cmd))
        if "mdrun" in cmd:
            deffnm = Path(cmd[cmd.index("-deffnm") + 1])
            for suffix in (".gro", ".cpt", ".edr", ".xtc"):
                if suffix in skip:
                    continue
                deffnm.with_name(deffnm.name + suffix).write_text("" if suffix in empty else "fake")
            if ".log" not in skip:
                deffnm.with_name(deffnm.name + ".log").write_text(
                    "" if ".log" in empty else _CONVERGED_LOG)
        return subprocess.CompletedProcess(cmd, 0, "", "")

    monkeypatch.setattr(SimulationEngine, "_run_command", fake_run_command)
    monkeypatch.setattr(SimulationEngine, "_resolve_gmx", lambda self: "gmx")
    return SimulationEngine(gmx_bin="gmx"), commands


def _run_v1(tmp_path, engine, stage):
    prep = tmp_path / "prep"
    prep.mkdir(parents=True, exist_ok=True)
    prepared = _prepared(prep)
    plan = ExecutionPolicy().build_gromacs_plan(prepared, {})
    workspace = tmp_path / "sim"
    workspace.mkdir(parents=True, exist_ok=True)
    run = SimulationRun()
    state = AuthoritativeState(coordinate_path=prepared.coordinate_path)
    return run, lambda: engine._run_stage_unguarded("gmx", stage, plan, prepared, state, run, workspace)


@pytest.mark.parametrize("stage", ["em", "nvt", "npt", "production"])
def test_a_stage_with_every_output_is_completed_as_before(tmp_path, monkeypatch, stage):
    engine, _ = _engine_writing(monkeypatch)
    run, go = _run_v1(tmp_path, engine, stage)
    go()
    assert run.stage_status[stage] == "completed"


@pytest.mark.parametrize("stage, suffix", [
    ("em", ".gro"), ("em", ".log"), ("em", ".edr"),
    ("nvt", ".gro"), ("nvt", ".cpt"), ("nvt", ".edr"), ("npt", ".cpt"),
    ("production", ".gro"), ("production", ".log"), ("production", ".cpt"), ("production", ".xtc"),
])
def test_a_missing_output_fails_the_stage_instead_of_completing_it(tmp_path, monkeypatch, stage, suffix):
    engine, _ = _engine_writing(monkeypatch, skip=(suffix,))
    run, go = _run_v1(tmp_path, engine, stage)
    with pytest.raises(SimulationError, match=rf"{stage}{suffix} is missing"):
        go()
    assert run.stage_status[stage] == "failed"
    assert run.authoritative_state is None


def test_an_empty_output_is_refused_like_a_missing_one(tmp_path, monkeypatch):
    engine, _ = _engine_writing(monkeypatch, empty=(".gro",))
    run, go = _run_v1(tmp_path, engine, "production")
    with pytest.raises(SimulationError, match=r"production\.gro is empty"):
        go()
    assert run.stage_status["production"] == "failed"


def test_minimization_needs_no_checkpoint_and_equilibration_needs_no_trajectory(tmp_path, monkeypatch):
    engine, _ = _engine_writing(monkeypatch, skip=(".cpt", ".xtc"))
    run, go = _run_v1(tmp_path, engine, "em")
    go()
    assert run.stage_status["em"] == "completed"
    engine, _ = _engine_writing(monkeypatch, skip=(".xtc",))
    run, go = _run_v1(tmp_path / "again", engine, "nvt")
    go()
    assert run.stage_status["nvt"] == "completed"


def test_the_commands_the_engine_runs_are_unchanged(tmp_path, monkeypatch):
    """Additive: the same grompp and mdrun argv, in the same order, as without the check."""
    engine, commands = _engine_writing(monkeypatch)
    _, go = _run_v1(tmp_path, engine, "nvt")
    go()
    assert [c[1] for c in commands] == ["grompp", "mdrun"]
    assert commands[1][-2:-1] != ["-cpi"]


def test_the_function_expects_a_trajectory_only_when_the_mdp_writes_one(tmp_path):
    run = SimulationRun()
    for suffix in (".gro", ".log", ".edr", ".cpt"):
        (tmp_path / f"x{suffix}").write_text("data")
    _check_stage_outputs("x", tmp_path, "nstxout-compressed = 0\n", minimization=False, run=run)
    with pytest.raises(SimulationError, match="x.xtc is missing"):
        _check_stage_outputs("x", tmp_path, "nstxout-compressed = 5000\n", minimization=False, run=run)
    with pytest.raises(SimulationError, match="x.xtc is missing"):
        _check_stage_outputs("x", tmp_path, "nstxout_compressed = 100\n", minimization=False, run=run)


def test_protocol_v2_stages_are_checked_too(tmp_path, monkeypatch):
    engine, _ = _engine_writing(monkeypatch, skip=(".edr",))
    prep = tmp_path / "prep"
    prep.mkdir()
    prepared = _prepared(prep)
    plan = ExecutionPolicy().build_gromacs_plan_v2(
        prepared, {"temperature_k": 300.0, "production_length_ns": 0.001})
    workspace = tmp_path / "sim"
    workspace.mkdir()
    run = SimulationRunV2()
    state = AuthoritativeState(coordinate_path=prepared.coordinate_path)
    with pytest.raises(SimulationError, match=r"minimize\.edr is missing"):
        engine._run_stage_v2_unguarded(
            "gmx", "minimize", plan, prepared, prep / "system_v2.top", state, run, workspace)
    assert run.stage_status["minimize"] == "failed"


def _resume_point(tmp_path, *, completed, coordinate, checkpoint=None):
    from dock2md.md_resume import ResumePoint

    return ResumePoint(
        completed_stages=frozenset(completed),
        authoritative_state=AuthoritativeState(coordinate_path=coordinate, checkpoint_path=checkpoint),
        interrupted_stage=None,
    )


def test_a_resume_with_stages_left_refuses_when_the_starting_files_are_gone(tmp_path, monkeypatch):
    """F-G2: the ledger said `nvt` completed; its `.gro` is not there and `npt` would start from it."""
    engine, commands = _engine_writing(monkeypatch)
    prep = tmp_path / "prep"
    prep.mkdir()
    prepared = _prepared(prep)
    plan = ExecutionPolicy().build_gromacs_plan(prepared, {})
    workspace = tmp_path / "sim"
    workspace.mkdir()
    point = _resume_point(tmp_path, completed={"em", "nvt"}, coordinate=workspace / "nvt.gro",
                          checkpoint=workspace / "nvt.cpt")
    with pytest.raises(SimulationError, match=r"stages before 'npt'.*nvt\.gro"):
        engine.run_all_stages(prepared, plan, workspace, resume_from=point)
    assert commands == [], "no grompp or mdrun may run on a resume that cannot start"


def test_a_resume_with_nothing_left_to_run_is_not_refused_for_missing_files(tmp_path, monkeypatch):
    """Only analysis follows; its own check names a missing trajectory (DD-377)."""
    engine, commands = _engine_writing(monkeypatch)
    prep = tmp_path / "prep"
    prep.mkdir()
    prepared = _prepared(prep)
    plan = ExecutionPolicy().build_gromacs_plan(prepared, {})
    workspace = tmp_path / "sim"
    workspace.mkdir()
    point = _resume_point(tmp_path, completed={"em", "nvt", "npt", "production"},
                          coordinate=workspace / "production.gro", checkpoint=workspace / "production.cpt")
    run = engine.run_all_stages(prepared, plan, workspace, resume_from=point)
    assert commands == []
    assert run.stage_status["production"] == "completed"


def test_a_resume_that_continues_the_interrupted_stage_is_not_refused_for_the_previous_stages_files(
        tmp_path, monkeypatch):
    """
    Review of PR #405: `mdrun -cpi` reads the interrupted stage's own `.tpr` and `.cpt`, never the previous
    stage's files, so a resume that continues `production` works even if `npt.gro` / `npt.cpt` are no longer
    where the ledger says (a moved or cleaned workspace). The first version of the F-G2 check refused it.
    """
    engine, commands = _engine_writing(monkeypatch)
    prep = tmp_path / "prep"
    prep.mkdir()
    prepared = _prepared(prep)
    plan = ExecutionPolicy().build_gromacs_plan(prepared, {})
    workspace = tmp_path / "sim"
    workspace.mkdir()
    (workspace / "production.tpr").write_text("tpr")
    (workspace / "production.cpt").write_text("cpt")
    from dock2md.md_resume import ResumePoint

    point = ResumePoint(
        completed_stages=frozenset({"em", "nvt", "npt"}),
        authoritative_state=AuthoritativeState(
            coordinate_path=workspace / "npt.gro", checkpoint_path=workspace / "npt.cpt"),
        interrupted_stage="production",
    )
    run = engine.run_all_stages(prepared, plan, workspace, resume_from=point)
    assert run.stage_status["production"] == "completed"
    assert any("-cpi" in c for c in commands), "the continuation must have run"


def test_the_same_resume_without_a_checkpoint_to_continue_is_refused(tmp_path, monkeypatch):
    engine, commands = _engine_writing(monkeypatch)
    prep = tmp_path / "prep"
    prep.mkdir()
    prepared = _prepared(prep)
    plan = ExecutionPolicy().build_gromacs_plan(prepared, {})
    workspace = tmp_path / "sim"
    workspace.mkdir()
    from dock2md.md_resume import ResumePoint

    point = ResumePoint(
        completed_stages=frozenset({"em", "nvt", "npt"}),
        authoritative_state=AuthoritativeState(
            coordinate_path=workspace / "npt.gro", checkpoint_path=workspace / "npt.cpt"),
        interrupted_stage="production",
    )
    with pytest.raises(SimulationError, match=r"stages before 'production'"):
        engine.run_all_stages(prepared, plan, workspace, resume_from=point)
    assert commands == []
