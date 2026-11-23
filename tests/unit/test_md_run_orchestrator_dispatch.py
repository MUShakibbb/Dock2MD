"""
test_md_run_orchestrator_dispatch.py

Fast, pure-Python coverage for `run_md_workflow`'s own orchestration
logic (DD-069/DD-070) -- no GROMACS/ACPYPE/CGenFF/RDKit-file-parsing
involved. Every engine `run_md_workflow` calls (`PreparationEngine`,
`ACPYPEBackend`/`CGenFFBackend`, `SimulationEngine`, `AnalysisEngine`)
is individually real-tested elsewhere; this file's only job is the
glue: does apo mode take the apo branch and never touch ligand
parameterization, do complex/apo mode each report the stage-count they
claim, does resume dispatch correctly, is the ledger reset when it
should be. Real end-to-end runs (through the actual CLI, real GROMACS)
live in `tests/integration/test_md_cli_contract.py`.

Motivated directly by a real audit finding: `run_md_workflow` hand-
computes different stage-index tuples for apo vs. complex mode
(`md_stage_index, stage_total, ... = 2, 4, 3, 4` vs `4, 6, 5, 6`) with
no test exercising either branch -- exactly the kind of off-by-one a
refactor could silently break while every individual sub-engine's own
tests kept passing.
"""

from __future__ import annotations

import json
import re
from dataclasses import replace
from pathlib import Path
from typing import Optional

import pytest
from rdkit import Chem

import dock2md.md_run_orchestrator as orch
from dock2md.execution_preferences import OpenMMResolvedExecution, ResolvedExecution
from dock2md.md_workflow_config import MDWorkflowConfig
from dock2md.parameterization_backend import (
    GromacsLigandTopology,
    NativeLigandParameters,
    ParameterSource,
)
from dock2md.preparation_engine import PreparationProvenance, PreparedSystem
from dock2md.simulation_engine import SimulationRun


def _fake_prepared_system(force_field_family: str = "GAFF2", *, has_ligand: bool = True) -> PreparedSystem:
    """
    `has_ligand=False` produces a real, apo-shaped `PreparedSystem`
    (`ligand_topology=None`) -- D.5 found this matters now that
    `_build_openmm_stage_detail` genuinely reads `ligand_topology`'s
    real shape, where it previously never looked at it at all.
    """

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
        receptor_force_field="fake", ions_added={"NA": 0, "CL": 0}, gmx_version="fake",
    )
    return PreparedSystem(
        topology_path=Path("/nonexistent/system.top"), coordinate_path=Path("/nonexistent/system.gro"),
        force_field_family=force_field_family, water_model="tip3p",
        declared_net_charge=0.0, actual_net_charge=0.0, provenance=provenance,
    )


def _make_config(tmp_path: Path, *, mode: str, resume: bool = False, engine: str = "gromacs") -> MDWorkflowConfig:
    common = dict(
        engine=engine,
        force_field_family="GAFF2", acpype_bin=None,
        cgenff_str_path=None, cgenff_mol2_path=None, cgenff_resname=None,
        cgenff_ff_dir=None, cgenff_charmm2gmx_script=None, cgenff_err_path=None,
        openff_offxml=None,
        protocol={}, solvation={}, analysis_capabilities=frozenset({"rmsd"}),
        workspace=tmp_path / "run_output", resume=resume, gmx_bin=None, nt=None,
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


def test_build_preparation_backend_passes_openmm_yaml_overrides_through(tmp_path):
    """Real, unmocked `OpenMMPreparationBackend` -- confirms the `openmm:` YAML section actually reaches it."""

    from dock2md.openmm_backend import OpenMMPreparationBackend

    config = _make_config(tmp_path, mode="complex", engine="openmm")
    config = replace(
        config,
        openmm_platform="CUDA",
        openmm_small_molecule_forcefield_overrides={"OpenFF": "openff-2.1.0"},
        openmm_protein_forcefield_files=("amber14-all.xml", "amber14/tip3p.xml"),
    )
    backend = orch._build_preparation_backend(config, ff_dir_overrides={})
    assert isinstance(backend, OpenMMPreparationBackend)
    assert backend.platform_name == "CUDA"
    assert backend.small_molecule_forcefield_overrides == {"OpenFF": "openff-2.1.0"}
    assert backend.protein_forcefield_files == ("amber14-all.xml", "amber14/tip3p.xml")


def test_build_preparation_backend_omitted_openmm_section_keeps_backend_defaults(tmp_path):
    from dock2md.openmm_backend import OpenMMPreparationBackend, _PROTEIN_FF_FILES

    config = _make_config(tmp_path, mode="complex", engine="openmm")
    backend = orch._build_preparation_backend(config, ff_dir_overrides={})
    assert isinstance(backend, OpenMMPreparationBackend)
    assert backend.platform_name == "CPU"
    assert backend.small_molecule_forcefield_overrides == {}
    assert backend.protein_forcefield_files == _PROTEIN_FF_FILES


def test_build_simulation_backend_passes_openmm_yaml_overrides_through(tmp_path):
    from dock2md.openmm_backend import OpenMMSimulationBackend

    config = _make_config(tmp_path, mode="complex", engine="openmm")
    config = replace(
        config,
        openmm_platform="OpenCL", openmm_friction_per_ps=2.5,
        openmm_checkpoint_interval_steps=1000, openmm_state_report_interval_steps=250,
    )
    # F-17 (DD-261): the platform now comes from the RESOLVED OpenMM
    # execution (resolve_openmm_platform folds `openmm.platform` in),
    # not straight from the config.
    from dock2md.execution_preferences import DevicePreference, OpenMMResolvedExecution
    resolved = OpenMMResolvedExecution(
        device_preference=DevicePreference.AUTO, platform_name="OpenCL",
        platform_source="openmm.platform", available_platforms=("CPU", "OpenCL"),
    )
    backend = orch._build_simulation_backend(config, resolved_execution=resolved)
    assert isinstance(backend, OpenMMSimulationBackend)
    assert backend.platform_name == "OpenCL"
    assert backend.friction_per_ps == 2.5
    assert backend.checkpoint_interval_steps == 1000
    assert backend.state_report_interval_steps == 250


class _Recorder:
    """Records every call made to the faked engines, in order."""

    def __init__(self) -> None:
        self.calls: list[str] = []


def _patch_engines(monkeypatch, recorder: _Recorder, *, force_field_family: str = "GAFF2"):
    class FakePreparationEngine:
        def __init__(self):
            recorder.calls.append("PreparationEngine.__init__")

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

    class FakeSimulationEngine:
        def __init__(self):
            recorder.calls.append("SimulationEngine.__init__")

        def run_all_stages(self, prepared, plan, workspace, *, compound_id, ledger, resume_from):
            recorder.calls.append(f"SimulationEngine.run_all_stages(resume_from={resume_from!r})")
            return SimulationRun()

    class FakeAnalysisEngine:
        def __init__(self, *, gmx_bin=None):
            recorder.calls.append("AnalysisEngine.__init__")

        def run(
            self, prepared, sim_run, workspace, *, identifier, chemistry_basis, ligand_source,
            capabilities, engine="gromacs", production_stage_name="production",
            # DD-204: the external expected interaction set the orchestrator
            # now forwards. Declared explicitly rather than swallowed by
            # **kwargs so this double keeps failing loudly if the real
            # signature moves again.
            expected_interactions=None,
            # DD-224: the opt-in water-site capability's declaration,
            # forwarded the same way. Declared explicitly for the same
            # reason as above -- this double is meant to fail loudly when
            # the real signature moves, and that is exactly what it did.
            water_site_reference=None,
            water_site_atoms=None,
            water_site_cutoff_nm=None,
        ):
            recorder.calls.append("AnalysisEngine.run")
            return object()

    def fake_load_docked_mol(config, resname=None):
        recorder.calls.append("_load_docked_mol")
        # DD-083: `run_md_workflow` now calls `Chem.AddHs` on this
        # unconditionally (every force-field family, not just OpenFF) --
        # a real RDKit `Mol`, not a bare sentinel, is required here.
        return Chem.MolFromSmiles("CCO")

    def fake_write_report(path, result, figures=()):
        # DD-313: `figures` is the new, declared parameter -- this double
        # fails loudly when the real signature moves, as its siblings do.
        recorder.calls.append("write_analysis_report_markdown")
        recorder.report_figures = list(figures)
        Path(path).parent.mkdir(parents=True, exist_ok=True)
        Path(path).write_text("fake report\n")

    def fake_resolve_gromacs_device(device_preference, *, gmx_bin=None):
        # DD-085: this file's own module docstring promises no real
        # GROMACS dependency -- resolve_gromacs_device shells out to a
        # real `gmx --version`, so it's faked here the same way every
        # other real engine is above, never left to hit a real binary.
        recorder.calls.append("resolve_gromacs_device")
        return ResolvedExecution(
            device_preference=device_preference, gpu_capable_build=False,
            mdrun_device_flags=(), resolved_description="fake",
        )

    monkeypatch.setattr(orch, "_build_preparation_backend", lambda config, ff_dir_overrides: FakePreparationEngine())
    monkeypatch.setattr(orch, "ACPYPEBackend", FakeBackend)
    monkeypatch.setattr(orch, "CGenFFBackend", FakeBackend)
    def fake_resolve_openmm_platform(device_preference, *, platform_override=None):
        # F-17 (DD-261): real resolution imports OpenMM and builds probe
        # Contexts -- faked like every other real engine in this file.
        recorder.calls.append(f"resolve_openmm_platform({device_preference.value},{platform_override})")
        return OpenMMResolvedExecution(
            device_preference=device_preference, platform_name=platform_override or "FAKEGPU",
            platform_source="openmm.platform" if platform_override else "device",
            available_platforms=("CPU", "FAKEGPU"),
        )

    monkeypatch.setattr(
        orch, "_build_simulation_backend",
        lambda config, resolved_execution: (
            recorder.calls.append(f"sim_backend_platform={getattr(resolved_execution, 'platform_name', None)}"),
            FakeSimulationEngine(),
        )[1],
    )
    monkeypatch.setattr(orch, "AnalysisEngine", FakeAnalysisEngine)
    monkeypatch.setattr(orch, "_select_ligand_resname", lambda config: None)
    monkeypatch.setattr(orch, "_load_docked_mol", fake_load_docked_mol)
    monkeypatch.setattr(orch, "write_analysis_report_markdown", fake_write_report)
    monkeypatch.setattr(orch, "resolve_gromacs_device", fake_resolve_gromacs_device)
    monkeypatch.setattr(orch, "resolve_openmm_platform", fake_resolve_openmm_platform)


def _stage_labels(stderr_text: str) -> list[str]:
    """
    `StageProgress` prints two lines per stage: `"{label}..."` on
    entry and `"{label}... done (Xs)"` on exit. Only the entry line
    ends immediately after the ellipsis -- anchoring to end-of-line
    is what excludes the exit line from this match.
    """

    return re.findall(r"^(\[\d+/\d+\][^\n]*)\.\.\.$", stderr_text, re.MULTILINE)


# ==========================================================
# apo vs. complex branch dispatch
# ==========================================================


def test_apo_mode_never_touches_ligand_parameterization(monkeypatch, tmp_path):
    recorder = _Recorder()
    _patch_engines(monkeypatch, recorder)
    config = _make_config(tmp_path, mode="apo")

    orch.run_md_workflow(config)

    assert "PreparationEngine.prepare_apo" in recorder.calls
    assert "PreparationEngine.prepare" not in recorder.calls
    assert "_load_docked_mol" not in recorder.calls
    assert "Backend.parameterize" not in recorder.calls


def test_complex_only_mode_gives_the_receptor_filter_the_selected_ligand(monkeypatch, tmp_path):
    # DD-433 addendum: the derived receptor must remove the ligand that was
    # extracted, not only `charmm_gui_ligand_resname` (None here).
    from dataclasses import replace

    recorder = _Recorder()
    _patch_engines(monkeypatch, recorder)
    monkeypatch.setattr(orch, "_select_ligand_resname", lambda config: "A:LIG:301")
    seen = {}

    def fake_load_docked_mol(config, resname=None):
        seen["loaded"] = resname
        return Chem.MolFromSmiles("CCO")

    def fake_derive(complex_path, out_path, *, ligand_resname=None, altloc_record=None):
        seen["derived"] = ligand_resname
        return Path("/nonexistent/derived_receptor.pdb")

    monkeypatch.setattr(orch, "_load_docked_mol", fake_load_docked_mol)
    monkeypatch.setattr(orch, "derive_protein_only_receptor", fake_derive)
    config = replace(_make_config(tmp_path, mode="complex"), receptor_path=None)

    orch.run_md_workflow(config)

    assert seen == {"loaded": "A:LIG:301", "derived": "A:LIG:301"}


def test_complex_mode_loads_ligand_and_parameterizes(monkeypatch, tmp_path):
    recorder = _Recorder()
    _patch_engines(monkeypatch, recorder)
    config = _make_config(tmp_path, mode="complex")

    orch.run_md_workflow(config)

    assert recorder.calls.index("_load_docked_mol") < recorder.calls.index("Backend.parameterize")
    assert recorder.calls.index("Backend.parameterize") < recorder.calls.index("PreparationEngine.prepare")
    assert "PreparationEngine.prepare_apo" not in recorder.calls


# ==========================================================
# Stage-index/total arithmetic (the real audit-flagged risk)
# ==========================================================


def test_apo_mode_reports_four_total_stages(monkeypatch, tmp_path, capsys):
    recorder = _Recorder()
    _patch_engines(monkeypatch, recorder)
    config = _make_config(tmp_path, mode="apo")

    orch.run_md_workflow(config)

    labels = _stage_labels(capsys.readouterr().err)
    assert labels == [
        "[1/4] System preparation (receptor box, solvation, neutralization)",
        "[2/4] Molecular dynamics (em/nvt/npt/production)",
        "[3/4] Trajectory analysis",
        "[4/4] Writing run manifest",
    ]


def test_complex_mode_reports_six_total_stages(monkeypatch, tmp_path, capsys):
    recorder = _Recorder()
    _patch_engines(monkeypatch, recorder)
    config = _make_config(tmp_path, mode="complex")

    orch.run_md_workflow(config)

    labels = _stage_labels(capsys.readouterr().err)
    assert labels == [
        "[1/6] Loading docked ligand pose",
        "[2/6] Ligand parameterization (GAFF2)",
        "[3/6] System preparation (topology merge, solvation, neutralization)",
        "[4/6] Molecular dynamics (em/nvt/npt/production)",
        "[5/6] Trajectory analysis",
        "[6/6] Writing run manifest",
    ]


# ==========================================================
# Ledger reset / resume dispatch (DD-069)
# ==========================================================


def test_fresh_run_deletes_a_stale_leftover_ledger(monkeypatch, tmp_path):
    recorder = _Recorder()
    _patch_engines(monkeypatch, recorder)
    config = _make_config(tmp_path, mode="apo", resume=False)
    config.workspace.mkdir(parents=True, exist_ok=True)
    stale_ledger = config.workspace / "md.ledger.csv"
    stale_ledger.write_text("compound_id,stage\nSTALE,em\n")

    orch.run_md_workflow(config)

    # A fresh run must not accumulate alongside a stale, unrelated
    # ledger -- MDLedgerWriter only ever appends, so the orchestrator
    # itself is responsible for clearing it first.
    content = stale_ledger.read_text()
    assert "STALE" not in content


def test_resume_true_with_no_prior_provenance_behaves_like_a_fresh_run(monkeypatch, tmp_path):
    """resume=True but no prior run in this workspace -> same as a fresh run, not an error."""

    recorder = _Recorder()
    _patch_engines(monkeypatch, recorder)
    config = _make_config(tmp_path, mode="apo", resume=True)

    manifest = orch.run_md_workflow(config)

    assert any(c.startswith("SimulationEngine.run_all_stages(resume_from=None)") for c in recorder.calls)
    assert manifest.command == "md_run"


def test_manifest_written_with_md_run_command(monkeypatch, tmp_path):
    recorder = _Recorder()
    _patch_engines(monkeypatch, recorder)
    config = _make_config(tmp_path, mode="apo")

    manifest = orch.run_md_workflow(config)

    assert manifest.command == "md_run"
    assert (config.workspace / "run_manifest.json").exists()


# ==========================================================
# engine dispatch (DD-078/Phase D.3) -- "gromacs" (default) vs "openmm"
# ==========================================================


def test_engine_openmm_never_resolves_gromacs_device(monkeypatch, tmp_path):
    """
    `resolve_gromacs_device` shells out to a real `gmx --version` --
    an OpenMM-only user may not have GROMACS installed at all, so this
    must never be called for `engine == "openmm"`.
    """

    recorder = _Recorder()
    _patch_engines(monkeypatch, recorder)
    config = _make_config(tmp_path, mode="apo", engine="openmm")

    orch.run_md_workflow(config)

    assert "resolve_gromacs_device" not in recorder.calls


def test_engine_openmm_runs_analysis(monkeypatch, tmp_path):
    """
    DD-124: OpenMM trajectory analysis is real now (no PBC-wrapping
    equivalent was actually needed -- OpenMM's own DCDReporter already
    wraps by molecule at write time for a periodic system) -- must run
    the same as GROMACS's own analysis stage, not be skipped.
    """

    recorder = _Recorder()
    _patch_engines(monkeypatch, recorder)
    config = _make_config(tmp_path, mode="apo", engine="openmm")

    orch.run_md_workflow(config)

    assert "AnalysisEngine.run" in recorder.calls


def test_engine_gromacs_still_runs_analysis(monkeypatch, tmp_path):
    """The default engine's own existing behavior is unaffected by the new branch."""

    recorder = _Recorder()
    _patch_engines(monkeypatch, recorder)
    config = _make_config(tmp_path, mode="apo", engine="gromacs")

    orch.run_md_workflow(config)

    assert "AnalysisEngine.run" in recorder.calls
    assert "resolve_gromacs_device" in recorder.calls


def test_engine_openmm_produces_a_valid_manifest(monkeypatch, tmp_path):
    recorder = _Recorder()
    _patch_engines(monkeypatch, recorder)
    config = _make_config(tmp_path, mode="apo", engine="openmm")

    manifest = orch.run_md_workflow(config)

    assert manifest.command == "md_run"
    assert (config.workspace / "run_manifest.json").exists()


def test_engine_openmm_apo_manifest_has_no_ligand_parameterization(monkeypatch, tmp_path):
    """D.5: apo mode has no ligand -- must stay None, never a placeholder dict (DD-070's own convention)."""

    recorder = _Recorder()
    _patch_engines(monkeypatch, recorder)
    config = _make_config(tmp_path, mode="apo", engine="openmm")

    manifest = orch.run_md_workflow(config)

    assert manifest.md_stage.ligand_parameterization is None
    assert manifest.md_stage.checkpoint_lineage == []


def test_engine_openmm_complex_manifest_reports_real_ligand_parameterization(monkeypatch, tmp_path):
    """
    D.5: `PreparedSystem.provenance.ligand_topology` is a BARE
    `NativeLigandParameters` for real `OpenMMPreparationBackend.prepare`
    (DD-088), not `GromacsLigandTopology` -- `_build_openmm_stage_detail`
    must read its fields directly, not through a `.native_parameters`
    indirection. Uses its own dedicated fake (not `_patch_engines`'s
    shared one, which is GROMACS-shaped) since this is exactly the real
    shape difference between the two backends' own conformers.
    """

    recorder = _Recorder()
    _patch_engines(monkeypatch, recorder)

    def _openmm_shaped_fake_prepare(config, ff_dir_overrides):
        class _FakeOpenMMPreparationBackend:
            def prepare(self, receptor_path, ligand_topology, docked_mol, workspace, *, solvation_config=None):
                recorder.calls.append("OpenMMPreparationBackend.prepare")
                native = NativeLigandParameters(
                    backend_identity="fake", backend_tool_version="1.0",
                    force_field_family="GAFF2", force_field_version="1.0",
                    charge_method="fake", atom_typing_method="fake",
                    source=ParameterSource.GENERATED,
                    topology_path=Path("/nonexistent.prmtop"), coordinate_path=Path("/nonexistent.inpcrd"),
                    parameter_quality_notes=(), backend_run_diagnostics="fake", net_charge=0.0,
                )
                provenance = PreparationProvenance(
                    ligand_topology=native, receptor_source_path=Path("/nonexistent.pdb"),
                    receptor_force_field="fake", ions_added={}, gmx_version="openmm fake",
                )
                return PreparedSystem(
                    topology_path=Path("/nonexistent/system.xml"), coordinate_path=Path("/nonexistent/system.pdb"),
                    force_field_family="GAFF2", water_model="tip3p",
                    declared_net_charge=0.0, actual_net_charge=0.0, provenance=provenance,
                )
        return _FakeOpenMMPreparationBackend()

    monkeypatch.setattr(orch, "_build_preparation_backend", _openmm_shaped_fake_prepare)
    config = _make_config(tmp_path, mode="complex", engine="openmm")

    manifest = orch.run_md_workflow(config)

    assert manifest.md_stage.ligand_parameterization == {
        "backend_identity": "fake", "backend_tool_version": "1.0",
        "force_field_version": "1.0", "charge_method": "fake",
        "atom_typing_method": "fake", "source": "generated",
        "parameter_quality_notes": [],
    }


# ==========================================================
# F-17 (DD-261): --device selects the OpenMM platform
# ==========================================================


def test_openmm_device_reaches_simulation_backend_and_manifest(monkeypatch, tmp_path, capsys):
    """F-17: --device is resolved for OpenMM, used, printed and recorded."""

    from dock2md.execution_preferences import DevicePreference

    recorder = _Recorder()
    _patch_engines(monkeypatch, recorder)
    config = _make_config(tmp_path, mode="apo", engine="openmm")

    manifest = orch.run_md_workflow(config, device_preference=DevicePreference.GPU)

    assert "resolve_openmm_platform(gpu,None)" in recorder.calls
    assert "sim_backend_platform=FAKEGPU" in recorder.calls
    # Resolved BEFORE preparation (fail early).
    assert recorder.calls.index("resolve_openmm_platform(gpu,None)") < recorder.calls.index(
        "PreparationEngine.prepare_apo"
    )
    assert "Platform: FAKEGPU (from --device)" in capsys.readouterr().out
    assert manifest.md_stage.execution["platform"] == "FAKEGPU"
    assert manifest.md_stage.execution["device_preference"] == "gpu"
    assert manifest.md_stage.execution["platform_source"] == "device"
    written = json.loads((config.workspace / "run_manifest.json").read_text())
    assert written["md_stage"]["execution"]["platform"] == "FAKEGPU"
    assert written["md_stage"]["execution"]["available_platforms"] == ["CPU", "FAKEGPU"]
    assert written["md_stage"]["execution"]["gpu_probe_failures"] == []


def test_openmm_platform_override_reaches_resolver(monkeypatch, tmp_path):
    from dock2md.execution_preferences import DevicePreference

    recorder = _Recorder()
    _patch_engines(monkeypatch, recorder)
    config = replace(_make_config(tmp_path, mode="apo", engine="openmm"), openmm_platform="CPU")

    manifest = orch.run_md_workflow(config, device_preference=DevicePreference.AUTO)

    assert "resolve_openmm_platform(auto,CPU)" in recorder.calls
    assert "sim_backend_platform=CPU" in recorder.calls
    assert manifest.md_stage.execution["platform_source"] == "openmm.platform"


def test_openmm_gpu_refusal_happens_before_preparation(monkeypatch, tmp_path):
    from dock2md.exceptions import ExecutionPreferenceError
    from dock2md.execution_preferences import DevicePreference

    recorder = _Recorder()
    _patch_engines(monkeypatch, recorder)

    def refuse(device_preference, *, platform_override=None):
        raise ExecutionPreferenceError("no GPU")

    monkeypatch.setattr(orch, "resolve_openmm_platform", refuse)
    config = _make_config(tmp_path, mode="apo", engine="openmm")
    with pytest.raises(ExecutionPreferenceError):
        orch.run_md_workflow(config, device_preference=DevicePreference.GPU)
    assert "PreparationEngine.prepare_apo" not in recorder.calls


def test_gromacs_never_resolves_openmm_platform_and_manifest_has_no_execution(monkeypatch, tmp_path):
    recorder = _Recorder()
    _patch_engines(monkeypatch, recorder)
    config = _make_config(tmp_path, mode="apo", engine="gromacs")

    orch.run_md_workflow(config)

    assert not any(c.startswith("resolve_openmm_platform") for c in recorder.calls)
    written = json.loads((config.workspace / "run_manifest.json").read_text())
    assert "execution" not in written["md_stage"]


def test_build_simulation_backend_openmm_refuses_unresolved_execution(tmp_path):
    config = _make_config(tmp_path, mode="complex", engine="openmm")
    with pytest.raises(ValueError, match="resolved OpenMM execution"):
        orch._build_simulation_backend(config, resolved_execution=None)

def test_openmm_stage_detail_merges_ions_added_into_solvation():
    """F-22 / DD-267: OpenMM's manifest solvation carries ions_added, as GROMACS's does."""
    from types import SimpleNamespace

    prepared = _fake_prepared_system(has_ligand=False)
    prepared = replace(prepared, provenance=replace(
        prepared.provenance, ions_added={"K": 3, "CL": 0},
        resolved_solvation={"box_type": "dodecahedron", "water_model": "tip3p", "openmm_box_shape": "dodecahedron"},
    ))
    plan = SimpleNamespace(validation_outcomes=[])
    sim_run = SimpleNamespace(commands_executed=[], stage_status={}, checkpoint_lineage=[], continued_stages=[])

    detail = orch._build_openmm_stage_detail(prepared, plan, sim_run)

    assert detail.solvation["ions_added"] == {"K": 3, "CL": 0}
    assert detail.solvation["box_type"] == "dodecahedron"
    assert detail.solvation["openmm_box_shape"] == "dodecahedron"



# ==========================================================
# DD-313: figures drawn after analysis, never fatal
# ==========================================================


def test_analysis_figures_are_drawn_and_listed_in_the_report(monkeypatch, tmp_path):
    recorder = _Recorder()
    _patch_engines(monkeypatch, recorder)
    drawn_in = []

    def fake_figures(analysis_dir):
        drawn_in.append(analysis_dir)
        return {"rmsd": analysis_dir / "figures" / "rmsd.png"}, {}

    monkeypatch.setattr(orch, "write_analysis_figures", fake_figures)
    config = _make_config(tmp_path, mode="complex")

    orch.run_md_workflow(config)

    assert drawn_in == [config.workspace / "analysis"]
    assert recorder.report_figures == ["figures/rmsd.png"]


def test_a_figure_that_cannot_be_drawn_is_logged_and_does_not_fail_the_run(monkeypatch, tmp_path, caplog):
    recorder = _Recorder()
    _patch_engines(monkeypatch, recorder)
    monkeypatch.setattr(
        orch, "write_analysis_figures", lambda analysis_dir: ({}, {"rmsd": "FigureInputError: bad columns"}),
    )
    config = _make_config(tmp_path, mode="complex")

    with caplog.at_level("WARNING"):
        orch.run_md_workflow(config)  # must not raise

    assert "write_analysis_report_markdown" in recorder.calls
    assert recorder.report_figures == []
    assert "Could not draw the rmsd figure: FigureInputError: bad columns" in caplog.text


# ==========================================================
# DD-436: the altloc reduction reaches the manifest's triage
# ==========================================================


def _dd436_complex(tmp_path: Path) -> Path:
    """A readable, altloc-free complex -- enough for a real triage record."""

    complex_path = tmp_path / "complex.pdb"
    complex_path.write_text(
        "ATOM      1  N   SER A   1       5.561 -15.963  -8.933  1.00 16.19           N  \n"
        "HETATM    2  C1  LIG A 301       1.000   1.000   1.000  1.00  0.00           C  \n"
        "END\n",
        encoding="utf-8",
    )
    return complex_path


def test_complex_mode_records_the_altloc_reduction_in_the_manifest(monkeypatch, tmp_path):
    """
    DD-436: the conformer the derived receptor kept reaches the run
    manifest's `structure_triage` -- the structural record that says
    which structure was simulated. The reduction itself is unit-tested
    in `test_md_receptor_extraction.py`; this pins the glue: the record
    is requested, and a non-empty one is written under its own key.
    """

    from dataclasses import replace

    recorder = _Recorder()
    _patch_engines(monkeypatch, recorder)
    monkeypatch.setattr(orch, "_select_ligand_resname", lambda config: "A:LIG:301")
    seen = {}

    def fake_derive(complex_path, out_path, *, ligand_resname=None, altloc_record=None):
        seen["altloc_record"] = altloc_record
        if altloc_record is not None:
            altloc_record.update({
                "rule": "blank if present, else A, else first-listed",
                "residues": [], "residues_reduced": 1, "atoms_reduced": 1,
            })
        return Path("/nonexistent/derived_receptor.pdb")

    monkeypatch.setattr(orch, "derive_protein_only_receptor", fake_derive)
    config = replace(
        _make_config(tmp_path, mode="complex"),
        receptor_path=None, docked_complex_path=_dd436_complex(tmp_path),
    )

    manifest = orch.run_md_workflow(config)

    assert seen["altloc_record"] is not None
    triage = manifest.md_stage.structure_triage
    assert triage is not None
    assert triage["altloc_conformers_reduced"] == {
        "rule": "blank if present, else A, else first-listed",
        "residues": [], "residues_reduced": 1, "atoms_reduced": 1,
    }


def test_complex_mode_omits_the_altloc_key_when_nothing_was_reduced(monkeypatch, tmp_path):
    """
    Absent means not recorded (DD-325/DD-329): a complex whose protein
    carries no altlocs gets no key at all, which is a different statement
    from an empty one.
    """

    from dataclasses import replace

    recorder = _Recorder()
    _patch_engines(monkeypatch, recorder)
    monkeypatch.setattr(orch, "_select_ligand_resname", lambda config: "A:LIG:301")

    def fake_derive(complex_path, out_path, *, ligand_resname=None, altloc_record=None):
        return Path("/nonexistent/derived_receptor.pdb")

    monkeypatch.setattr(orch, "derive_protein_only_receptor", fake_derive)
    config = replace(
        _make_config(tmp_path, mode="complex"),
        receptor_path=None, docked_complex_path=_dd436_complex(tmp_path),
    )

    manifest = orch.run_md_workflow(config)

    triage = manifest.md_stage.structure_triage
    assert triage is not None
    assert "altloc_conformers_reduced" not in triage
