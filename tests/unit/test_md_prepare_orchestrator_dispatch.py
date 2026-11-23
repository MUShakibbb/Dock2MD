"""
test_md_prepare_orchestrator_dispatch.py

Fast, pure-Python coverage for `md_prepare_orchestrator.run_md_prepare`
(MICRO_FEATURE_AUDIT.md item 3, `dock2md md prepare`) -- no GROMACS/
ACPYPE/CGenFF/RDKit-file-parsing involved. Mirrors
`test_md_run_orchestrator_dispatch.py`'s own monkeypatching pattern:
every real engine `run_md_prepare` calls is faked at the
`md_run_orchestrator` module boundary (the same private helpers
`run_md_workflow` itself calls, since `run_md_prepare` reuses them
directly rather than re-implementing dispatch).

This file's only job is the glue: does apo mode take the apo branch and
never touch ligand parameterization, does complex mode call parameterize
-> prepare in order, is CHARMM-GUI-via-OpenMM refused before any engine
runs. Real end-to-end preparation (real GROMACS/ACPYPE) is covered by
`tests/unit/test_preparation_engine_ions.py`/`tests/integration/`.
"""

from __future__ import annotations

from pathlib import Path

import pytest
from rdkit import Chem

import dock2md.md_run_orchestrator as orch
from dock2md.exceptions import Dock2MDError
from dock2md.md_prepare_orchestrator import run_md_prepare
from dock2md.md_workflow_config import MDWorkflowConfig
from dock2md.parameterization_backend import (
    GromacsLigandTopology,
    NativeLigandParameters,
    ParameterSource,
)
from dock2md.preparation_engine import PreparationProvenance, PreparedSystem


def _fake_prepared_system(force_field_family: str = "GAFF2", *, has_ligand: bool = True) -> PreparedSystem:
    ligand_topology = None
    if has_ligand:
        native = NativeLigandParameters(
            backend_identity="fake", backend_tool_version="1.0",
            force_field_family=force_field_family, force_field_version="1.0",
            charge_method="fake", atom_typing_method="fake",
            source=ParameterSource.GENERATED,
            topology_path=Path("/nonexistent.top"), coordinate_path=Path("/nonexistent.gro"),
            parameter_quality_notes=(), backend_run_diagnostics="fake", net_charge=0.0,
        )
        ligand_topology = GromacsLigandTopology(
            itp_path=Path("/nonexistent.itp"), coordinate_path=Path("/nonexistent.gro"),
            exporter_identity="fake", exporter_tool_identity="fake", exporter_tool_version="1.0",
            native_parameters=native,
        )
    provenance = PreparationProvenance(
        ligand_topology=ligand_topology, receptor_source_path=Path("/nonexistent.pdb"),
        receptor_force_field="fake", ions_added={"NA": 3, "CL": 1}, gmx_version="fake",
    )
    return PreparedSystem(
        topology_path=Path("/nonexistent/system.top"), coordinate_path=Path("/nonexistent/system.gro"),
        force_field_family=force_field_family, water_model="tip3p",
        declared_net_charge=-2.0, actual_net_charge=0.0, provenance=provenance,
    )


def _make_config(tmp_path: Path, *, mode: str, engine: str = "gromacs", force_field_family: str = "GAFF2") -> MDWorkflowConfig:
    common = dict(
        engine=engine,
        force_field_family=force_field_family, acpype_bin=None,
        cgenff_str_path=None, cgenff_mol2_path=None, cgenff_resname=None,
        cgenff_ff_dir=None, cgenff_charmm2gmx_script=None, cgenff_err_path=None,
        openff_offxml=None,
        protocol={}, solvation={}, analysis_capabilities=frozenset({"rmsd"}),
        workspace=tmp_path / "prep_output", resume=False, gmx_bin=None, nt=None,
    )
    if mode == "apo":
        return MDWorkflowConfig(
            mode="apo", receptor_path=Path("/nonexistent/receptor.pdb"),
            identifier="fake_receptor", docked_complex_path=None,
            reference_ligand_path=None, chemistry_basis=None, ligand_source=None,
            **common,
        )
    return MDWorkflowConfig(
        mode="complex", receptor_path=Path("/nonexistent/receptor.pdb"),
        identifier="fake_ligand", docked_complex_path=Path("/nonexistent/complex.pdb"),
        reference_ligand_path=Path("/nonexistent/ref.sdf"),
        chemistry_basis="reference_chemistry", ligand_source="docked",
        **common,
    )


class _Recorder:
    def __init__(self) -> None:
        self.calls: list[str] = []


def _patch_engines(monkeypatch, recorder: _Recorder, *, force_field_family: str = "GAFF2"):
    class FakePreparationEngine:
        def prepare(self, receptor_path, ligand_topology, docked_mol, workspace, *, solvation_config=None):
            recorder.calls.append("PreparationEngine.prepare")
            return _fake_prepared_system(force_field_family)

        def prepare_apo(self, receptor_path, force_field_family_arg, workspace, *, solvation_config=None):
            recorder.calls.append("PreparationEngine.prepare_apo")
            return _fake_prepared_system(force_field_family_arg, has_ligand=False)

    class FakeBackend:
        def __init__(self, *args, **kwargs):
            recorder.calls.append("Backend.__init__")

        def parameterize(self, docked_mol, workspace):
            recorder.calls.append("Backend.parameterize")
            return object()

        def to_gromacs_topology(self, native):
            recorder.calls.append("Backend.to_gromacs_topology")
            return object()

    def fake_load_docked_mol(config, resname=None):
        recorder.calls.append("_load_docked_mol")
        recorder.loaded_resname = resname
        return Chem.MolFromSmiles("CCO")

    def fake_derive_protein_only_receptor(docked_complex_path, out_path, *, ligand_resname=None):
        recorder.calls.append("derive_protein_only_receptor")
        recorder.derived_resname = ligand_resname
        return Path("/nonexistent/derived_receptor.pdb")

    monkeypatch.setattr(orch, "_build_preparation_backend", lambda config, ff_dir_overrides: FakePreparationEngine())
    monkeypatch.setattr(orch, "ACPYPEBackend", FakeBackend)
    monkeypatch.setattr(orch, "CGenFFBackend", FakeBackend)
    monkeypatch.setattr(orch, "_select_ligand_resname", lambda config: "A:LIG:301")
    monkeypatch.setattr(orch, "_load_docked_mol", fake_load_docked_mol)
    monkeypatch.setattr(
        "dock2md.md_prepare_orchestrator.derive_protein_only_receptor",
        fake_derive_protein_only_receptor,
    )


def test_apo_mode_never_touches_ligand_parameterization(monkeypatch, tmp_path):
    recorder = _Recorder()
    _patch_engines(monkeypatch, recorder)
    config = _make_config(tmp_path, mode="apo")

    result = run_md_prepare(config)

    assert recorder.calls == ["PreparationEngine.prepare_apo"]
    assert result.prepared.has_ligand is False
    assert result.workspace == config.workspace


def test_complex_mode_loads_parameterizes_then_prepares_in_order(monkeypatch, tmp_path):
    """`_make_config`'s default complex-mode fixture carries an explicit
    receptor_path (the legacy separate-receptor shape), so
    `derive_protein_only_receptor` is not expected here -- see
    `test_complex_only_mode_derives_a_protein_only_receptor` for the
    DD-075 complex-only (receptor_path=None) case."""

    recorder = _Recorder()
    _patch_engines(monkeypatch, recorder)
    config = _make_config(tmp_path, mode="complex")

    result = run_md_prepare(config)

    assert recorder.calls == [
        "_load_docked_mol",
        "Backend.__init__",
        "Backend.parameterize",
        "Backend.to_gromacs_topology",
        "PreparationEngine.prepare",
    ]
    assert result.prepared.has_ligand is True
    assert result.prepared.force_field_family == "GAFF2"


def test_complex_only_mode_derives_a_protein_only_receptor(monkeypatch, tmp_path):
    """
    DD-075: `derive_protein_only_receptor` is called only when
    `config.receptor_path is None` (the complex-only input mode).
    """

    recorder = _Recorder()
    _patch_engines(monkeypatch, recorder)
    config = _make_config(tmp_path, mode="complex")
    from dataclasses import replace
    config = replace(config, receptor_path=None)

    run_md_prepare(config)

    assert recorder.calls == [
        "_load_docked_mol",
        "Backend.__init__",
        "Backend.parameterize",
        "Backend.to_gromacs_topology",
        "derive_protein_only_receptor",
        "PreparationEngine.prepare",
    ]
    # DD-433 addendum: the receptor filter removes the ligand that was extracted,
    # not only `charmm_gui_ligand_resname` (None here).
    assert recorder.loaded_resname == "A:LIG:301"
    assert recorder.derived_resname == "A:LIG:301"


def test_charmm_gui_openmm_combination_is_refused_before_any_engine_runs(monkeypatch, tmp_path):
    recorder = _Recorder()
    _patch_engines(monkeypatch, recorder)
    config = _make_config(tmp_path, mode="complex", engine="openmm", force_field_family="CHARMM")

    with pytest.raises(Dock2MDError, match="does not yet support CHARMM-GUI-via-OpenMM"):
        run_md_prepare(config)

    assert recorder.calls == []


def test_result_reports_a_real_system_description(monkeypatch, tmp_path):
    recorder = _Recorder()
    _patch_engines(monkeypatch, recorder)
    config = _make_config(tmp_path, mode="complex")

    result = run_md_prepare(config)

    assert "complex.pdb" in result.system_description
