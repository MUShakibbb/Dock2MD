"""
test_simulation_engine.py

Real, pure-Python validation of `SimulationEngine`'s EM-convergence
text parsing (DD-067) -- the exact real GROMACS log text confirmed
during manual verification (both outcomes), not assumed. Full,
real `gmx grompp`/`mdrun` execution is verified separately, in
`tests/integration/test_simulation_engine_real.py`.
"""

from __future__ import annotations

from pathlib import Path
import sys

import pytest

from dock2md.exceptions import SimulationError
from dock2md.execution_policy import ExecutionPolicy
from dock2md.simulation_engine import AuthoritativeState, SimulationEngine, SimulationRun

# Real log text, confirmed directly during DD-067's manual verification
# (both outcomes observed in a real `<deffnm>.log` file).
_REAL_CONVERGED_LOG = """
Steepest Descents:
   Tolerance (Fmax)   =  1.00000e+03
   Number of steps    =         5000

writing lowest energy coordinates.

Steepest Descents converged to Fmax < 1000 in 1547 steps
Potential Energy  = -1.6168745e+06
Maximum force     =  9.9082776e+02 on atom 4929
Norm of force     =  1.3077701e+01
"""

_REAL_NOT_CONVERGED_LOG = """
Steepest Descents:
   Tolerance (Fmax)   =  1.00000e+03
   Number of steps    =          200

Energy minimization reached the maximum number of steps before the forces
reached the requested precision Fmax < 1000.

writing lowest energy coordinates.

Steepest Descents did not converge to Fmax < 1000 in 201 steps.
Potential Energy  = -1.5270940e+06
Maximum force     =  1.4563021e+04 on atom 3847
Norm of force     =  1.0445658e+02
"""


def test_em_convergence_check_accepts_real_converged_log():
    run = SimulationRun()
    SimulationEngine._check_em_convergence("em", _REAL_CONVERGED_LOG, run)
    assert run.stage_status.get("em") is None  # not marked failed


def test_em_convergence_check_rejects_real_not_converged_log():
    run = SimulationRun()
    with pytest.raises(SimulationError, match="did not converge"):
        SimulationEngine._check_em_convergence("em", _REAL_NOT_CONVERGED_LOG, run)
    assert run.stage_status["em"] == "failed"


def test_em_convergence_check_includes_real_max_force_in_error():
    run = SimulationRun()
    with pytest.raises(SimulationError, match="1.4563021e\\+04"):
        SimulationEngine._check_em_convergence("em", _REAL_NOT_CONVERGED_LOG, run)


def test_em_convergence_check_handles_missing_log_text():
    """A missing/empty log must be treated as non-convergence, never silently accepted."""

    run = SimulationRun()
    with pytest.raises(SimulationError):
        SimulationEngine._check_em_convergence("em", "", run)


# ==========================================================
# DD-076: `mdrun -cpi` continuation-fallback path -- a torn/unusable
# checkpoint must fall back to a full stage restart automatically, and
# the reason must be printed clearly (project-owner requirement:
# "users should never have to infer why a continuation became a
# restart"), not just left in `commands_executed` for someone to find
# after the fact.
# ==========================================================


def _fake_prepared_system(force_field_family: str = "GAFF2"):
    from dock2md.preparation_engine import PreparationProvenance, PreparedSystem
    from dock2md.parameterization_backend import (
        GromacsLigandTopology,
        NativeLigandParameters,
        ParameterSource,
    )

    native = NativeLigandParameters(
        backend_identity="fake", backend_tool_version="1.0",
        force_field_family=force_field_family, force_field_version="1.0",
        charge_method="fake", atom_typing_method="fake",
        source=ParameterSource.GENERATED,
        topology_path=Path("/nonexistent.top"), coordinate_path=Path("/nonexistent.gro"),
        parameter_quality_notes=(), backend_run_diagnostics="fake", net_charge=0.0,
    )
    topology = GromacsLigandTopology(
        itp_path=Path("/nonexistent.itp"), coordinate_path=Path("/nonexistent.gro"),
        exporter_identity="fake", exporter_tool_identity="fake", exporter_tool_version="1.0",
        native_parameters=native,
    )
    provenance = PreparationProvenance(
        ligand_topology=topology, receptor_source_path=Path("/nonexistent.pdb"),
        receptor_force_field="fake", ions_added={"NA": 0, "CL": 0}, gmx_version="fake",
    )
    return PreparedSystem(
        topology_path=Path("/nonexistent/system.top"), coordinate_path=Path("/nonexistent/system.gro"),
        force_field_family=force_field_family, water_model="tip3p",
        declared_net_charge=0.0, actual_net_charge=0.0, provenance=provenance,
    )


def _write_fake_gmx_that_rejects_cpi(path: Path) -> None:
    """
    A fake `gmx` -- no real GROMACS needed -- that fails any `mdrun`
    invocation carrying `-cpi` (simulating a torn/unusable checkpoint)
    but succeeds at real `grompp`/plain `mdrun`, writing the (non-empty)
    output files `_run_stage_unguarded` expects to find afterward.
    """

    path.write_text(
        "#!/bin/sh\n"
        'case "$1" in\n'
        "  grompp)\n"
        '    prev=""\n'
        '    for arg in "$@"; do\n'
        '      if [ "$prev" = "-o" ]; then touch "$arg"; fi\n'
        '      prev="$arg"\n'
        "    done\n"
        "    exit 0\n"
        "    ;;\n"
        "  mdrun)\n"
        '    for arg in "$@"; do\n'
        '      if [ "$arg" = "-cpi" ]; then exit 1; fi\n'
        "    done\n"
        '    prev=""\n'
        '    for arg in "$@"; do\n'
        '      if [ "$prev" = "-deffnm" ]; then for s in gro cpt edr log; do echo fake > "${arg}.$s"; done; fi\n'
        '      prev="$arg"\n'
        "    done\n"
        "    exit 0\n"
        "    ;;\n"
        "esac\n"
        "exit 0\n",
    )
    path.chmod(0o755)


@pytest.mark.skipif(sys.platform == "win32", reason="POSIX fake gmx shell script")
def test_continuation_failure_falls_back_to_restart_and_prints_clear_message(tmp_path, capsys):
    gmx_path = tmp_path / "gmx"
    _write_fake_gmx_that_rejects_cpi(gmx_path)

    workspace = tmp_path / "sim"
    workspace.mkdir()
    # Pre-seed a real .tpr/.cpt pair -- exactly what makes
    # `_run_stage_unguarded` attempt continuation at all.
    (workspace / "nvt.tpr").write_text("fake tpr")
    (workspace / "nvt.cpt").write_text("fake cpt")

    prepared = _fake_prepared_system()
    plan = ExecutionPolicy().build_gromacs_plan(prepared, {})
    run = SimulationRun()
    state = AuthoritativeState(coordinate_path=workspace / "em.gro")

    engine = SimulationEngine(gmx_bin=str(gmx_path))
    new_state = engine._run_stage_unguarded(
        str(gmx_path), "nvt", plan, prepared, state, run, workspace,
        attempt_continuation=True,
    )

    # The fallback succeeded (fresh grompp+mdrun) -- not a continuation.
    assert "nvt" not in run.continued_stages
    assert run.stage_status["nvt"] == "completed"
    assert new_state.coordinate_path == workspace / "nvt.gro"

    # Real proof both attempts happened: the failed -cpi attempt, THEN
    # a real grompp+mdrun restart -- three real commands for one stage.
    stage_commands = [r for r in run.commands_executed if r.stage == "nvt"]
    assert [r.label for r in stage_commands] == ["mdrun -cpi (continuation)", "grompp", "mdrun"]

    captured = capsys.readouterr()
    assert "checkpoint continuation failed" in captured.err
    assert "falling back to a full 'nvt' stage restart" in captured.err
