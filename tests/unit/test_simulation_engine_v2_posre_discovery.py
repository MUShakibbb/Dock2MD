"""
test_simulation_engine_v2_posre_discovery.py

Regression coverage for a real defect the DD-151 campaign's DD-157
amendment work found live: `run_all_stages_v2` assumed pdb2gmx always
writes exactly one receptor position-restraint file, hardcoded as the
literal `posre.itp`. True for a single-chain, ion-free receptor
(VAL-002), but pdb2gmx splits a receptor into multiple `[ moleculetype
]` blocks -- and writes one restraint file per moleculetype, each
named after its own chain/group -- whenever the receptor has more than
one (confirmed real on VAL-005's catalytic Zn2+, DD-111: a separate
protein-chain moleculetype and a separate ion moleculetype, producing
`posre_Protein_chain_A.itp` and `posre_Ion_chain_A2.itp`, never a
generic `posre.itp` at all). The old hardcoded path raised
`FileNotFoundError` before `solvent_relax` was ever reached.

Pure-Python: everything that would need real GROMACS
(`generate_posres_ligand`'s `make_ndx`/`genrestr` calls, `_run_stage_v2`'s
real `grompp`/`mdrun`) is monkeypatched to a recording stub, matching
this project's own established unit/integration split -- the real-gmx
confirmation of this exact fix lives in
`tests/integration/test_protocol_v2_real_execution.py`'s VAL-005
system instead. This file exists to pin the DISCOVERY/DISPATCH logic
itself (which files get rewritten, under which names) independent of
GROMACS ever running at all.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from dock2md import restraint_generation
from dock2md.parameterization_backend import GromacsLigandTopology, NativeLigandParameters, ParameterSource
from dock2md.preparation_engine import PreparationProvenance, PreparedSystem
import dock2md.simulation_engine as simulation_engine_module
from dock2md.simulation_engine import AuthoritativeState, SimulationEngine

_LIGAND_ITP = """[ moleculetype ]
; Name  nrexcl
ligand  3

[ atoms ]
;   nr  type  resi  res  atom  cgnr  charge
     1    c3     1  MOL    C1     1   0.000
"""

_SYSTEM_TOP = """#include "amber14sb.ff/forcefield.itp"

#include "receptor_Protein_chain_A.itp"
#include "receptor_Ion_chain_A2.itp"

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


def _patch_stage_execution(monkeypatch, recorded_rewrites: list[tuple[str, str]]):
    """
    Replaces every GROMACS-touching call `run_all_stages_v2` makes with
    a recording stub: `_run_stage_v2` itself never runs real
    grompp/mdrun (advances `AuthoritativeState` to a fake per-stage
    `.gro` instead), and `restraint_generation.generate_posres_ligand`
    never runs real `make_ndx`/`genrestr`. `rewrite_posres_itp_force_
    constant` is NOT patched -- it is pure Python (no subprocess), so
    running it for real is exactly how this test proves which real
    filenames were written, which is the whole point.
    """

    def fake_resolve_gmx(self):
        return "gmx"

    def fake_run_stage_v2(self, gmx, stage, plan, prepared_system, topology_path_v2, state, run, workspace, *, compound_id, ledger, attempt_continuation=False):
        run.stage_status[stage] = "completed"
        return AuthoritativeState(coordinate_path=workspace / f"{stage}.gro")

    def fake_generate_posres_ligand(coordinate_path, ligand_resname, workspace, *, gmx_bin, force_constant_kj_mol_nm2, timeout=None):
        posres_path = Path(workspace) / "posre_Ligand.itp"
        posres_path.write_text(_POSRE_BODY)
        recorded_rewrites.append(("generate_posres_ligand", posres_path.name))
        return restraint_generation.RestraintArtifacts(
            posres_itp_path=posres_path, ndx_path=Path(workspace) / "fake.ndx",
            ligand_index_group="fake",
        )

    monkeypatch.setattr(SimulationEngine, "_resolve_gmx", fake_resolve_gmx)
    monkeypatch.setattr(SimulationEngine, "_run_stage_v2", fake_run_stage_v2)
    monkeypatch.setattr(restraint_generation, "generate_posres_ligand", fake_generate_posres_ligand)
    # The restraint_release RMSD gate reads real `.gro` files via
    # MDAnalysis -- out of scope here (covered by
    # test_simulation_engine_v1_dispatch_unchanged.py and friends);
    # this test's fake `_run_stage_v2` never writes real coordinate
    # files, so the gate itself is stubbed out too.
    monkeypatch.setattr(simulation_engine_module, "_ligand_heavy_atom_rmsd_nm", lambda *a, **k: 0.0)

    real_rewrite = restraint_generation.rewrite_posres_itp_force_constant

    def recording_rewrite(itp_path, new_force_constant_kj_mol_nm2, out_path):
        result = real_rewrite(itp_path, new_force_constant_kj_mol_nm2, out_path)
        recorded_rewrites.append(("rewrite", Path(out_path).name))
        return result

    monkeypatch.setattr(restraint_generation, "rewrite_posres_itp_force_constant", recording_rewrite)


def test_multi_moleculetype_receptor_rewrites_every_discovered_posre_file(tmp_path, monkeypatch):
    """
    The real VAL-005 shape: pdb2gmx wrote TWO receptor posre files
    (protein chain + Zn2+ ion), never a generic `posre.itp`. Before the
    fix, `run_all_stages_v2` looked only for a literal `posre.itp` and
    raised `FileNotFoundError` -- this proves both real files are now
    discovered and rewritten under their own real names, every time the
    force constant changes (minimize, then each restraint_release
    window).
    """
    from dock2md.execution_policy import ExecutionPolicy

    prep_dir = tmp_path / "prep"
    prep_dir.mkdir()
    (prep_dir / "posre_Protein_chain_A.itp").write_text(_POSRE_BODY)
    (prep_dir / "posre_Ion_chain_A2.itp").write_text(_POSRE_BODY)

    prepared = _fake_prepared_system(prep_dir)
    plan = ExecutionPolicy().build_gromacs_plan_v2(
        prepared, {"temperature_k": 300.0, "production_length_ns": 0.001},
    )

    recorded: list[tuple[str, str]] = []
    _patch_stage_execution(monkeypatch, recorded)

    workspace = tmp_path / "sim"
    engine = SimulationEngine(gmx_bin="gmx")
    run = engine.run_all_stages_v2(prepared, plan, workspace)

    assert run.stage_status["minimize"] == "completed"

    rewritten_names = {name for kind, name in recorded if kind == "rewrite"}
    # Both real receptor files, never the old hardcoded "posre.itp".
    assert "posre_Protein_chain_A.itp" in rewritten_names
    assert "posre_Ion_chain_A2.itp" in rewritten_names
    assert "posre.itp" not in rewritten_names

    # Written into the real workspace under their real names -- the
    # v2 topology's own `#include` lines (already correct, generated
    # by the untouched v1 `topology_merge.py`) resolve to these exact
    # paths at grompp time.
    assert (workspace / "posre_Protein_chain_A.itp").exists()
    assert (workspace / "posre_Ion_chain_A2.itp").exists()


def test_single_posre_file_receptor_still_works(tmp_path, monkeypatch):
    """v1-shaped receptor (VAL-002: single chain, no ion) -- the exact
    case the original hardcoded `posre.itp` path was written for. Must
    keep working identically after generalizing to discovery."""
    from dock2md.execution_policy import ExecutionPolicy

    prep_dir = tmp_path / "prep"
    prep_dir.mkdir()
    (prep_dir / "posre.itp").write_text(_POSRE_BODY)

    prepared = _fake_prepared_system(prep_dir)
    plan = ExecutionPolicy().build_gromacs_plan_v2(
        prepared, {"temperature_k": 300.0, "production_length_ns": 0.001},
    )

    recorded: list[tuple[str, str]] = []
    _patch_stage_execution(monkeypatch, recorded)

    workspace = tmp_path / "sim"
    engine = SimulationEngine(gmx_bin="gmx")
    run = engine.run_all_stages_v2(prepared, plan, workspace)

    assert run.stage_status["minimize"] == "completed"
    rewritten_names = {name for kind, name in recorded if kind == "rewrite"}
    assert "posre.itp" in rewritten_names
    assert (workspace / "posre.itp").exists()


def test_no_posre_file_at_all_raises_a_clear_error(tmp_path, monkeypatch):
    """A receptor prep directory with NO 'posre*.itp' at all (should
    never happen in practice -- pdb2gmx always writes at least one --
    but the discovery loop must refuse loudly, not with a raw,
    unexplained FileNotFoundError three calls deep)."""
    from dock2md.execution_policy import ExecutionPolicy
    from dock2md.exceptions import SimulationError

    prep_dir = tmp_path / "prep"
    prep_dir.mkdir()

    prepared = _fake_prepared_system(prep_dir)
    plan = ExecutionPolicy().build_gromacs_plan_v2(
        prepared, {"temperature_k": 300.0, "production_length_ns": 0.001},
    )

    _patch_stage_execution(monkeypatch, [])

    engine = SimulationEngine(gmx_bin="gmx")
    with pytest.raises(SimulationError, match="posre"):
        engine.run_all_stages_v2(prepared, plan, tmp_path / "sim")
