"""
test_simulation_engine_v2_edr_evidence_nonfatal.py

Regression coverage for a real defect an external audit found on
2026-08-27 (verified against source before this fix): `run_all_stages_v2`'s
`production_v2` mechanistic-evidence block caught only `SimulationError`
around its call to `edr_reader.assess_density_temperature_at_production_start`,
but that function's own real subprocess calls
(`trajectory_preparation.run_gmx_command`, used by `edr_reader`'s
`_list_energy_terms`/`read_edr_series`) raise `AnalysisError` for a
non-zero `gmx energy` exit, a timeout, or an unparseable term listing --
none of which is a `SimulationError` (confirmed: both are independent
`Dock2MDError` subclasses, not a subclass relationship). A truncated or
otherwise unreadable `production_v2.edr` could therefore escape uncaught
and fail the whole `dock2md md run` command *after* the real, expensive
`mdrun` had already completed successfully.

Fix: widen the `except` to `(SimulationError, AnalysisError)` and record
an explicit `{"status": "unavailable", "reason": ...}` outcome rather than
silently leaving the field unset. Scope is deliberately narrow -- this
file does not touch, and does not re-test, the posre discovery/rewrite
logic already covered by `test_simulation_engine_v2_posre_discovery.py`,
whose fixtures this file reuses.

Pure-Python, matching this project's established unit/integration split:
`_run_stage_v2` and `edr_reader.assess_density_temperature_at_production_start`
are both monkeypatched; no real GROMACS subprocess runs here.
"""

from __future__ import annotations

from pathlib import Path

import pytest

import dock2md.edr_reader as edr_reader_module
from dock2md.edr_reader import DensityTemperatureEvidence
from dock2md.exceptions import AnalysisError, SimulationError
from dock2md.execution_policy import ExecutionPolicy
from dock2md.parameterization_backend import GromacsLigandTopology, NativeLigandParameters, ParameterSource
from dock2md.preparation_engine import PreparationProvenance, PreparedSystem
import dock2md.simulation_engine as simulation_engine_module
from dock2md.simulation_engine import AuthoritativeState, SimulationEngine

_FAKE_EVIDENCE = DensityTemperatureEvidence(
    window_ps=20.0, density_mean_kg_m3=1000.0, density_stdev_kg_m3=1.0,
    temperature_mean_k=300.0, temperature_stdev_k=0.5, terms_available=("Density", "Temperature"),
)

# Same minimal fixture shape as test_simulation_engine_v2_posre_discovery.py
# (deliberately duplicated, not imported -- pytest test modules are not
# importable packages here, and this fixture is small enough that
# duplication is clearer than a cross-test-file import).
_LIGAND_ITP = """[ moleculetype ]
; Name  nrexcl
ligand  3

[ atoms ]
;   nr  type  resi  res  atom  cgnr  charge
     1    c3     1  MOL    C1     1   0.000
"""

_SYSTEM_TOP = """#include "amber14sb.ff/forcefield.itp"

#include "receptor_Protein_chain_A.itp"

; ligand parameters
#include "ligand.itp"

[ system ]
Test
"""

_POSRE_BODY = """[ position_restraints ]
;  i funct       fcx        fcy        fcz
     1    1       1000       1000       1000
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
    system_top = prep_dir / "system.top"
    system_top.write_text(_SYSTEM_TOP)
    system_gro = prep_dir / "system.gro"
    system_gro.write_text("Test\n0\n0.0 0.0 0.0\n")
    return PreparedSystem(
        topology_path=system_top, coordinate_path=system_gro,
        force_field_family="GAFF2", water_model="tip3p",
        declared_net_charge=0.0, actual_net_charge=0.0, provenance=provenance,
    )


def _patch_stage_execution_writing_production_edr(monkeypatch, *, fail_stage: str | None = None):
    """
    Same recording-stub pattern `test_simulation_engine_v2_posre_discovery.py`
    established, extended to (a) write a real (empty -- content is never
    read by the patched `edr_reader` call) `production_v2.edr` so the
    `production_edr.exists()` check in `run_all_stages_v2` is exercised
    for real, and (b) optionally make one named stage raise
    `SimulationError`, to prove a genuine simulation failure still
    propagates normally through this same code path.
    """

    def fake_resolve_gmx(self):
        return "gmx"

    def fake_run_stage_v2(self, gmx, stage, plan, prepared_system, topology_path_v2, state, run, workspace, *, compound_id, ledger, attempt_continuation=False):
        if stage == fail_stage:
            raise SimulationError(f"real simulation failure at '{stage}' (test-injected)")
        run.stage_status[stage] = "completed"
        if stage == "production_v2":
            (workspace / "production_v2.edr").write_bytes(b"")
        return AuthoritativeState(coordinate_path=workspace / f"{stage}.gro")

    def fake_generate_posres_ligand(coordinate_path, ligand_resname, workspace, *, gmx_bin, force_constant_kj_mol_nm2, timeout=None):
        from dock2md import restraint_generation
        posres_path = Path(workspace) / "posre_Ligand.itp"
        posres_path.write_text(_POSRE_BODY)
        return restraint_generation.RestraintArtifacts(
            posres_itp_path=posres_path, ndx_path=Path(workspace) / "fake.ndx",
            ligand_index_group="fake",
        )

    monkeypatch.setattr(SimulationEngine, "_resolve_gmx", fake_resolve_gmx)
    monkeypatch.setattr(SimulationEngine, "_run_stage_v2", fake_run_stage_v2)
    from dock2md import restraint_generation
    monkeypatch.setattr(restraint_generation, "generate_posres_ligand", fake_generate_posres_ligand)
    monkeypatch.setattr(simulation_engine_module, "_ligand_heavy_atom_rmsd_nm", lambda *a, **k: 0.0)


def _build_plan_and_prepared(tmp_path):
    prep_dir = tmp_path / "prep"
    prep_dir.mkdir()
    (prep_dir / "posre.itp").write_text(_POSRE_BODY)
    prepared = _fake_prepared_system(prep_dir)
    plan = ExecutionPolicy().build_gromacs_plan_v2(
        prepared, {"temperature_k": 300.0, "production_length_ns": 0.001},
    )
    return prepared, plan


@pytest.mark.parametrize("raised_exc", [
    AnalysisError("'gmx energy' produced no parseable term listing for 'production_v2.edr'."),
    SimulationError("pre-existing behavior: this exception type was already caught before the fix"),
])
def test_successful_production_stays_successful_when_edr_analysis_fails(tmp_path, monkeypatch, raised_exc):
    """The defect: AnalysisError from a truncated/unreadable .edr used to
    escape uncaught (SimulationError alone was caught) and would have
    failed run_all_stages_v2 even though production_v2 itself -- the
    real, expensive stage -- completed. Parametrized over both exception
    types so the pre-existing SimulationError-catching behavior is
    proven still intact, not just the newly-added AnalysisError case."""

    prepared, plan = _build_plan_and_prepared(tmp_path)
    _patch_stage_execution_writing_production_edr(monkeypatch)

    def fake_assess(*args, **kwargs):
        raise raised_exc

    monkeypatch.setattr(edr_reader_module, "assess_density_temperature_at_production_start", fake_assess)

    engine = SimulationEngine(gmx_bin="gmx")
    run = engine.run_all_stages_v2(prepared, plan, tmp_path / "sim")

    assert run.stage_status["production_v2"] == "completed"
    assert run.density_temperature_at_production_start == {
        "status": "unavailable",
        "reason": str(raised_exc),
    }


def test_edr_analysis_success_still_records_full_evidence_unchanged(tmp_path, monkeypatch):
    """Control: the success path is untouched by this fix -- still
    records the full evidence dict, no 'status' key added to it, no
    behavior change beyond the exception boundary."""

    prepared, plan = _build_plan_and_prepared(tmp_path)
    _patch_stage_execution_writing_production_edr(monkeypatch)
    monkeypatch.setattr(
        edr_reader_module, "assess_density_temperature_at_production_start",
        lambda *a, **k: _FAKE_EVIDENCE,
    )

    engine = SimulationEngine(gmx_bin="gmx")
    run = engine.run_all_stages_v2(prepared, plan, tmp_path / "sim")

    assert run.stage_status["production_v2"] == "completed"
    assert run.density_temperature_at_production_start == {
        "window_ps": 20.0,
        "density_mean_kg_m3": 1000.0,
        "density_stdev_kg_m3": 1.0,
        "temperature_mean_k": 300.0,
        "temperature_stdev_k": 0.5,
        "terms_available": ["Density", "Temperature"],
    }


def test_genuine_simulation_failure_still_fails_normally(tmp_path, monkeypatch):
    """The fix must not widen what counts as 'supplementary' beyond the
    EDR-reading call itself. A real SimulationError from an earlier
    stage's own mdrun/grompp (not from EDR analysis) must still
    propagate and fail the run, exactly as before this change."""

    prepared, plan = _build_plan_and_prepared(tmp_path)
    _patch_stage_execution_writing_production_edr(monkeypatch, fail_stage="thermalize")

    engine = SimulationEngine(gmx_bin="gmx")
    with pytest.raises(SimulationError, match="real simulation failure at 'thermalize'"):
        engine.run_all_stages_v2(prepared, plan, tmp_path / "sim")
