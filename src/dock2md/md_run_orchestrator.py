"""
md_run_orchestrator.py

DD-069: the real glue behind `dock2md md run <config.yaml>` -- the
first place any of DD-063's MD module (`ParameterizationBackend`
through `AnalysisEngine`) becomes reachable from Dock2MD's public
surface. One function, `run_md_workflow`, chaining every already-real,
already-tested engine in DD-063E's own stated order, with real
stage-progress announcements (`progress.py`) and real, ledger-backed
resume (`md_resume.py`).

No new scientific logic lives here -- this module only orchestrates;
every actual decision (force-field policy, scientific validation,
stage progression, analysis capability dispatch) stays exactly where
DD-065–068 already put it.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import dataclasses
import logging
from pathlib import Path
from typing import Any, Optional

from rdkit import Chem

from .acpype_backend import ACPYPEBackend
from .analysis_engine import AnalysisEngine
from .analysis_figures import FIGURES_DIRNAME, write_analysis_figures
from .analysis_report import write_analysis_report_markdown
from .backend_protocols import get_preparation_backend, get_simulation_backend
from .cgenff_backend import CGenFFBackend, build_paramchem_stream
from .dependency_tracking import reset_dependency_tracking
from .engine import BuildEngine
from .utils import BuildConfig, BuildMode
from .openff_backend import OpenFFBackend
from .exceptions import MDResumeError
from .execution_policy import _STAGES_V2_CANONICAL, ExecutionPolicy
from .execution_preferences import (
    DevicePreference, format_execution_summary, format_openmm_execution_summary,
    resolve_gromacs_device, resolve_openmm_platform,
)
from .ligand_chemistry_restoration import resolve_ligand_resname, restore_ligand_chemistry_from_complex
from .md_ledger import MDLedgerWriter, read_completed_compound_stages
from .md_replicas import build_replica_plan
from . import metal_coordination
from . import steric_clash
from .md_receptor_extraction import derive_protein_only_receptor, gate_heteroatoms
from .md_resume import MDRunProvenance, build_resume_point, check_replica_layout_for_resume, md_run_provenance_path
from .md_workflow_config import MDWorkflowConfig
from .md_workflow_config import openmm_nonbonded_cutoff as _openmm_nonbonded_cutoff
from .progress import StageProgress
from .publication_provenance import (
    format_dependency_summary_lines, write_citation_file, write_provenance_markdown,
)
from .md_provenance_capture import build_structure_triage
from .receptor_ligand_extraction import assert_selected_ligand_admissible
from .run_manifest import MDStageDetail, RunManifest, capture_run_provenance
from .simulation_engine import build_md_stage_detail, build_md_stage_detail_v2
from .solvation import resolve_solvation_config

from . import __version__

logger = logging.getLogger(__name__)


def _md_system_description(config: MDWorkflowConfig) -> str:
    """
    A short, human-readable description of what was simulated -- for
    `PROVENANCE.md`'s "## Run" section only (DD-098). Never a new fact:
    every piece is already on `config` (the same config that produced
    this run).
    """

    if config.docked_complex_path is not None:
        # DD-171: name the designated chemistry reference here too. It was
        # previously recorded only on the receptor+pose branch, so the
        # most common route left no record of WHICH file defined the
        # ligand's chemistry -- exactly the provenance a reader needs to
        # explain why two otherwise-identical runs differ.
        described = f"complex `{config.docked_complex_path.name}`"
        if config.reference_ligand_path is not None:
            described += f", chemistry from `{config.reference_ligand_path.name}`"
        return described
    if config.mode == "apo":
        receptor_bit = f"`{config.receptor_path.name}`" if config.receptor_path else "unknown receptor"
        return f"{receptor_bit} (apo, no ligand)"
    parts = []
    if config.receptor_path is not None:
        parts.append(f"receptor `{config.receptor_path.name}`")
    if config.reference_ligand_path is not None:
        parts.append(f"ligand `{config.reference_ligand_path.name}`")
    return " + ".join(parts) if parts else "unknown"


def _select_ligand_resname(config: MDWorkflowConfig) -> Optional[str]:
    """
    The ligand residue of `config.docked_complex_path`, resolved once (explicit
    selector, else auto-detection). Admissibility (DD-212) is checked by
    `_load_docked_mol`, which every caller reaches next.

    DD-433 addendum: the receptor filter needs this SAME selection. It used to be
    resolved inside `_load_docked_mol` alone, and `derive_protein_only_receptor`
    was given only `charmm_gui_ligand_resname` (None outside CHARMM-GUI), so it
    removed the ligand only by the blanket HETATM strip. Once DD-433 kept
    chain-linked HETATM residues, a ligand peptide-bonded to a HETATM cap was
    kept in the receptor and extracted as the ligand: the same atoms twice.
    `prepare-complex` already passes its resolved name to the filter.
    """

    resname = resolve_ligand_resname(
        config.docked_complex_path,
        config.charmm_gui_ligand_resname
        if config.charmm_gui_ligand_resname is not None
        else config.ligand_resname_override,
    )
    return resname


def _load_docked_mol(config: MDWorkflowConfig, resname: Optional[str] = None) -> Any:
    """
    Real docked-pose reconstruction -- the reference SDF supplies bond
    orders/formal charges (never inferred from 3D geometry); the
    docked complex PDB's own ligand records supply the real pose
    coordinates. Exactly the pattern DD-065–068's own tests already
    established and DD-069's example dataset was verified against.

    A thin wrapper: the actual chemistry-restoration logic lives in
    `ligand_chemistry_restoration.py`, shared with the standalone
    `dock2md prepare-complex` command (`complex_preparation.py`) --
    extracted, not changed.

    DD-105: `config.charmm_gui_ligand_resname` is only ever non-`None`
    for a CHARMM-GUI project (its own `ligand.rtf`-derived resname,
    `CharmmGuiProject.ligand_resname`) -- every other real complex
    previously had EVERY `HETATM` line treated as "the ligand" here,
    with no way to disambiguate a complex carrying a bound metal or a
    crystallization additive alongside the real ligand.
    `resolve_ligand_resname` auto-detects the one real candidate in
    that case instead, the same policy `prepare-complex` uses -- an
    explicit `charmm_gui_ligand_resname` still always wins, unchanged.

    DD-110: `config.ligand_resname_override` (a plain `ligand.resname`
    YAML key) is the SAME override for the general, non-CHARMM-GUI
    case -- needed for a real, practically-encountered scenario
    (VAL-004/1RA2's folic acid): DD-107's more rigorous auto-detection
    correctly excludes it as a PLIP `biolip_list` crystallization
    artifact, but it is also the deliberate validation ligand here, and
    the general complex-mode path had no override at all before this.
    `charmm_gui_ligand_resname` still takes priority if both were
    somehow set (they're mutually exclusive by construction: a
    CHARMM-GUI YAML doesn't populate this one, and this one is never
    touched by `normalize_charmm_gui_for_gromacs`).

    `resname` is `_select_ligand_resname`'s result when the caller already has
    it (both orchestrators do, to give the receptor filter the same selection);
    otherwise it is resolved here.
    """

    if resname is None:
        resname = _select_ligand_resname(config)

    # DD-212: admissibility, applied to the residue that was SELECTED --
    # independently of how it was selected. `resolve_ligand_resname`
    # returns an explicit resname "unchanged and unvalidated" (its own
    # docstring), which is deliberate and must stay: a CHARMM-GUI ligand
    # is written as plain `ATOM` records that the HETATM-based
    # auto-detector cannot see at all. The defect was that DD-054D's
    # structural exclusions rode along inside the auto-detect branch, so
    # naming a ligand explicitly -- the more careful-looking action --
    # silently disabled the only docking-path refusals the MD path
    # inherits. This separates the two questions instead of re-fusing
    # them: which residue is the ligand (explicit still wins) from
    # whether that residue can be built into a correct system (checked
    # either way). Placed here because both MD orchestrators share this
    # function, so one placement covers `md run` and `md prepare`.
    assert_selected_ligand_admissible(config.docked_complex_path, resname)

    return restore_ligand_chemistry_from_complex(
        config.docked_complex_path,
        config.reference_ligand_path,
        resname,
    )


def _build_backend(config: MDWorkflowConfig):
    if config.force_field_family == "GAFF2":
        return ACPYPEBackend(acpype_bin=config.acpype_bin)
    if config.force_field_family == "OpenFF":
        kwargs: dict[str, Any] = {}
        if config.openff_offxml is not None:
            kwargs["offxml"] = config.openff_offxml
        return OpenFFBackend(**kwargs)
    return CGenFFBackend(
        str_path=config.cgenff_str_path,
        mol2_path=config.cgenff_mol2_path,
        resname=config.cgenff_resname,
        ff_dir=config.cgenff_ff_dir,
        cgenff_charmm2gmx_script=config.cgenff_charmm2gmx_script,
        err_path=config.cgenff_err_path,
    )


def _build_preparation_backend(config: MDWorkflowConfig, ff_dir_overrides: Any):
    """
    Phase D.3: constructs the real `PreparationBackend` conformer for
    `config.engine` (`backend_protocols.py`'s registry). Constructor
    kwargs are genuinely backend-specific (GROMACS: `gmx_bin`/`timeout`/
    `ff_dir_overrides`; OpenMM: `platform_name` and force-field
    overrides -- solvation comes from `SolvationConfig`, F-22 / DD-267)
    -- DD-080's own vocabulary has nothing to say about
    solvation/platform selection (out of scope for that entry), so this
    branch is not a DD-080 gap, just ordinary per-backend construction.
    """

    backend_cls = get_preparation_backend(config.engine)
    if config.engine == "gromacs":
        return backend_cls(gmx_bin=config.gmx_bin, ff_dir_overrides=ff_dir_overrides)
    kwargs: dict[str, Any] = {}
    if config.openmm_platform is not None:
        kwargs["platform_name"] = config.openmm_platform
    if config.openmm_small_molecule_forcefield_overrides:
        kwargs["small_molecule_forcefield_overrides"] = config.openmm_small_molecule_forcefield_overrides
    if config.openmm_protein_forcefield_files is not None:
        kwargs["protein_forcefield_files"] = config.openmm_protein_forcefield_files
    # DD-301: both are properties of the System the preparation backend builds.
    if config.protocol.get("constraints") is not None:
        kwargs["constraints"] = config.protocol["constraints"]
    # Always passed for OpenMM: the cutoff is the declared one or the force field's own (DD-330), never
    # the backend's own 1.0 nm fallback, which is for a caller that builds the backend directly.
    kwargs["cutoff_nm"] = _openmm_nonbonded_cutoff(config)[0]
    return backend_cls(**kwargs)


def normalize_charmm_gui_for_gromacs(config: MDWorkflowConfig) -> MDWorkflowConfig:
    """
    A thin preprocessing layer, not a second execution path: when a
    CHARMM-GUI project is being run through the GROMACS engine,
    synthesizes the SAME shape of inputs the manual CGenFF/GROMACS
    workflow already requires (`docked_complex_path`/
    `reference_ligand_path`/`cgenff_str_path`/`cgenff_mol2_path`/
    `cgenff_resname`), via `dataclasses.replace` -- `run_md_workflow`'s
    existing docked-ligand code path (the general `else` branch) then
    runs completely unmodified, never learning a CHARMM-GUI directory
    was involved. A no-op for every other combination (returns `config`
    unchanged), not a silent default.

    `charmm_gui_project.complex_pdb` (CHARMM-GUI's own
    `step1_pdbreader.pdb`) is used directly as `docked_complex_path` --
    no file is rewritten. Its ligand is written as record type `ATOM`,
    not `HETATM` (confirmed against a real CHARMM-GUI job), so both
    `_load_docked_mol` (via `charmm_gui_ligand_resname`) and the DD-075
    protein-only receptor derivation (via `derive_protein_only_receptor`'s
    own `ligand_resname` kwarg) must be told the ligand's real residue
    name -- neither one rewrites or relabels any PDB record to make the
    ligand look like something it is not.

    DD-174 follow-up: `charmm_gui_split.pose` may instead be a raw
    docking-engine `.pdbqt` (single- or multi-pose). When
    `project.complex_pdb` ends in `.pdbqt`, it is merged with
    `project.directory`'s own `step1_pdbreader.pdb` via `BuildEngine`
    (the identical reconstruction `dock2md build` runs, not a second
    implementation) before being used as `docked_complex_path` -- the
    first pose is selected, matching `build --pose 1`'s own default.
    The combined `charmm_gui` mode's `complex_pdb` is never a `.pdbqt`,
    so this branch never triggers there.
    """

    if config.force_field_family != "CHARMM" or config.engine != "gromacs":
        return config

    project = config.charmm_gui_project
    ligand_resname = project.ligand_resname

    prep_dir = config.workspace / "prep"
    prep_dir.mkdir(parents=True, exist_ok=True)
    bridged_str_path = prep_dir / "charmm_gui_ligand.str"
    bridged_str_path.write_text(build_paramchem_stream(project.ligand_rtf, project.ligand_prm), encoding="utf-8")

    docked_complex_path = project.complex_pdb
    if docked_complex_path.suffix.lower() == ".pdbqt":
        # DD-174 follow-up: `charmm_gui_split.pose` may be a raw
        # docking-engine PDBQT (single- or multi-pose -- the first pose
        # is used, same default as `dock2md build --pose 1`) instead of
        # an already-built complex PDB. Neither `charmm_gui` (combined
        # mode, whose own `complex_pdb` is always `step1_pdbreader.pdb`,
        # never a docking-tool PDBQT) nor `resolve_charmm_gui_project`
        # itself needs to know this -- the merge happens here, reusing
        # `BuildEngine` (the exact same reconstruction `dock2md build`
        # runs) rather than a second implementation. The receptor for
        # the merge is `project.directory`'s own `step1_pdbreader.pdb`
        # -- in split mode that IS `charmm_gui.receptor_directory`; in
        # combined mode this branch never triggers, so it is unambiguous.
        docked_complex_path = BuildEngine(BuildConfig(
            receptor=project.directory / "step1_pdbreader.pdb",
            docking=docked_complex_path,
            output_directory=prep_dir,
            poses="1",
            mode=BuildMode.VISUALIZATION,
            engine="vina",
            quiet=True,
        )).run()[0].output_file
        # C7-02: BuildEngine visualization mode writes hardcoded `LIG` resname,
        # whereas `_select_ligand_resname` searches for `project.ligand_resname`.
        resname_upper = ligand_resname.strip().upper()
        if resname_upper and resname_upper != "LIG":
            lines = docked_complex_path.read_text(encoding="utf-8").splitlines(keepends=True)
            last_ter_idx = -1
            for idx, ln in enumerate(lines):
                if ln.strip().startswith("TER"):
                    last_ter_idx = idx
            rewritten = []
            for idx, raw_ln in enumerate(lines):
                if (
                    idx > last_ter_idx
                    and raw_ln.startswith("HETATM")
                    and raw_ln[17:20].strip().upper() == "LIG"
                ):
                    if len(resname_upper) >= 4:
                        raw_ln = raw_ln[:17] + resname_upper[:4] + raw_ln[21:]
                    else:
                        raw_ln = raw_ln[:17] + f"{resname_upper:>3s}" + raw_ln[20:]
                rewritten.append(raw_ln)
            docked_complex_path.write_text("".join(rewritten), encoding="utf-8")

    return dataclasses.replace(
        config,
        receptor_path=None,  # DD-075: re-derived from docked_complex_path below
        docked_complex_path=docked_complex_path,
        reference_ligand_path=project.ligand_sdf,
        cgenff_str_path=bridged_str_path,
        cgenff_mol2_path=project.ligand_mol2,
        cgenff_resname=ligand_resname,
        charmm_gui_ligand_resname=ligand_resname,
    )


def _build_simulation_backend(config: MDWorkflowConfig, resolved_execution: Any):
    """
    Phase D.3: constructs the real `SimulationBackend` conformer for
    `config.engine`. For openmm, `resolved_execution` is an
    `OpenMMResolvedExecution` (F-17, DD-261).
    """

    backend_cls = get_simulation_backend(config.engine)
    if config.engine == "gromacs":
        return backend_cls(
            gmx_bin=config.gmx_bin, nt_override=config.nt,
            device_flags=resolved_execution.mdrun_device_flags,
            minimization_device_flags=resolved_execution.mdrun_minimization_device_flags,
        )
    # F-17 (DD-261): the platform is the RESOLVED one (--device +
    # openmm.platform, execution_preferences.resolve_openmm_platform) --
    # never the backend's "CPU" constructor default.
    if resolved_execution is None:
        raise ValueError("engine=openmm requires a resolved OpenMM execution (resolve_openmm_platform).")
    kwargs: dict[str, Any] = {"platform_name": resolved_execution.platform_name}
    if config.openmm_friction_per_ps is not None:
        kwargs["friction_per_ps"] = config.openmm_friction_per_ps
    if config.openmm_checkpoint_interval_steps is not None:
        kwargs["checkpoint_interval_steps"] = config.openmm_checkpoint_interval_steps
    if config.openmm_state_report_interval_steps is not None:
        kwargs["state_report_interval_steps"] = config.openmm_state_report_interval_steps
    return backend_cls(**kwargs)


def _build_openmm_stage_detail(
    prepared, plan, sim_run, *, execution=None, backend=None, cutoff=None,
) -> MDStageDetail:
    """
    OpenMM's own, deliberately smaller manifest-provenance builder --
    `simulation_engine.build_md_stage_detail` is GROMACS-specific
    (consumes `GromacsExecutionPlan`, reconstructs GROMACS `.mdp`
    settings via `mdp_generator.resolve_stage_settings`), not reused
    here rather than forced to branch internally. `plan` here is the
    plain, neutral `ExecutionPlan` (DD-080) -- no user_declared/
    dock2md_derived settings split exists to report (`derived_parameters`
    stays `None`), since OpenMM has no per-stage user-configurable
    realization values yet (see `openmm_backend.py`). `solvation`
    carries the same resolved keys as GROMACS plus the `openmm_*`
    realisation and real `ions_added` (F-22 / DD-267).
    `ligand_parameterization`/`checkpoint_lineage` (D.5) ARE populated
    for real, from `PreparedSystem.provenance.ligand_topology`/
    `SimulationRun.checkpoint_lineage` respectively -- the same real
    data GROMACS's own manifest already surfaces, not a smaller subset
    of it. Each remaining `None` is a real, known limitation (DD-079's
    implementation status note), not silently faked.
    """

    stage_wall_seconds: dict[str, float] = {}
    for record in sim_run.commands_executed:
        stage_wall_seconds[record.stage] = stage_wall_seconds.get(record.stage, 0.0) + record.wall_seconds

    validation_history = [
        {
            "validation_type": outcome.validation_type.value,
            "authority": outcome.authority.value,
            "stage": outcome.stage,
            "field_name": outcome.field_name,
            "message": outcome.message,
            "citation": outcome.citation,
        }
        for outcome in plan.validation_outcomes
    ]

    commands_executed = [
        {
            "stage": record.stage, "label": record.label, "command": record.command,
            "exit_code": record.exit_code, "wall_seconds": record.wall_seconds,
        }
        for record in sim_run.commands_executed
    ]

    # D.5: `None` in apo mode, same real convention GROMACS's own
    # `build_md_stage_detail` uses (DD-070) -- `ligand_topology` here is
    # a BARE `NativeLigandParameters` for OpenMM (not
    # `GromacsLigandTopology`, which nests one under `.native_parameters`
    # -- `OpenMMPreparationBackend` never performs GROMACS's own export
    # step, DD-088), so its fields are read directly, not through a
    # `.native_parameters` indirection.
    native = prepared.provenance.ligand_topology
    ligand_parameterization = None
    if native is not None:
        ligand_parameterization = {
            "backend_identity": native.backend_identity,
            "backend_tool_version": native.backend_tool_version,
            "force_field_version": native.force_field_version,
            "charge_method": native.charge_method,
            "atom_typing_method": native.atom_typing_method,
            "source": native.source.value,
            "parameter_quality_notes": list(native.parameter_quality_notes),
        }

    return MDStageDetail(
        force_field_family=prepared.force_field_family,
        gromacs_version=prepared.provenance.gmx_version,  # real OpenMM version string -- see DD-079's status note
        ligand_parameterization=ligand_parameterization,
        # F-22 / DD-267: same shape as GROMACS's own manifest
        # (simulation_engine.py merges ions_added identically).
        solvation=(
            {**prepared.provenance.resolved_solvation, "ions_added": dict(prepared.provenance.ions_added)}
            if prepared.provenance.resolved_solvation is not None else None
        ),
        stage_status=dict(sim_run.stage_status),
        stage_wall_seconds=stage_wall_seconds,
        validation_history=validation_history,
        derived_parameters=None,  # no GROMACS-style user_declared/dock2md_derived split exists for OpenMM yet
        commands_executed=commands_executed,
        checkpoint_lineage=list(sim_run.checkpoint_lineage),
        declared_net_charge=prepared.declared_net_charge,
        actual_net_charge=prepared.actual_net_charge,
        continued_stages=list(sim_run.continued_stages),
        # F-17 (DD-261): the OpenMM platform this run actually used.
        execution=_openmm_execution_record(execution, backend, cutoff),
    )


def _openmm_execution_record(execution, backend, cutoff: Optional[tuple[float, str]] = None) -> Optional[dict]:
    """
    F-17 (DD-261) and DD-322: the OpenMM platform this run used, and how OpenMM realised the coupling.

    OpenMM thermostats with a `LangevinMiddleIntegrator`, couples pressure with an isotropic
    `MonteCarloBarostat` and minimises with its own default tolerance; it reads none of the GROMACS
    coupling keys of the protocol. The friction is read from the backend object that ran, and the
    barostat frequency from OpenMM's own default, so the record cannot drift from what ran.
    """

    if execution is None:
        return None
    record = execution.as_manifest_dict()
    if backend is not None:
        from openmm import MonteCarloBarostat, unit

        record["realization"] = {
            "thermostat": "LangevinMiddleIntegrator",
            "friction_per_ps": getattr(backend, "friction_per_ps", None),
            "barostat": "MonteCarloBarostat (isotropic)",
            "barostat_frequency_steps": MonteCarloBarostat(1.0 * unit.bar, 300.0 * unit.kelvin).getFrequency(),
            "minimizer": "OpenMM LocalEnergyMinimizer, default tolerance",
        }
        if cutoff is not None:
            # DD-330: the cutoff the system was built with. It was never recorded for an OpenMM run.
            record["realization"]["nonbonded_cutoff_nm"] = cutoff[0]
            record["realization"]["nonbonded_cutoff_source"] = cutoff[1]
    return record


# DD-327: the order stages run in, for ordering a resume record. v1's four stages, v2's eight
# (execution_policy._STAGES_V2_CANONICAL), and the one stage v2's 5-stage fallback merges
# (`solvent_relax_thermalize`, which runs between `minimize` and `density_relax`). A run uses one
# family, so the ranks of different families never meet.
_STAGE_RANK: dict[str, float] = {
    **{stage: float(i) for i, stage in enumerate(("em", "nvt", "npt", "production"))},
    **{stage: float(i) for i, stage in enumerate(_STAGES_V2_CANONICAL)},
    "solvent_relax_thermalize": 1.5,
}


def _resume_record(
    resume_from, stage_status: Optional[dict], continued_stages=(), restored_stages=None,
) -> Optional[dict]:
    """
    DD-327 (b): which stages a resumed invocation reused and which it executed.

    `effective_mdp`, `equilibration_evidence`, `commands_executed` and the stage wall
    times are captured while a stage RUNS (DD-137, DD-150), so a resumed run would
    describe only the stages this invocation executed. Recording the split in the
    manifest is what lets `PROVENANCE.md` say so, instead of presenting a partial
    document as the whole run. `None` for a run that was not resumed.

    DD-327 (a): `restored_stages` are the reused stages whose captured detail was read back
    from the record written when they ran, so the document covers them after all; the
    other reused stages are listed as `stages_not_restored` and keep the (b) caveat.
    Neither key is written when nothing was restored (an engine that keeps no stage records, or
    a run made before they existed), which is exactly the form DD-327 (b) wrote.
    """

    if resume_from is None:
        return None
    completed = set(resume_from.completed_stages)
    # `stage_status` is NOT in run order for the stages a resume skipped (they are added in
    # set-iteration order, which differs between processes), so order by the known stage
    # sequence; a stage name outside it keeps the order it arrived in, after those.
    names = list(dict.fromkeys([*(stage_status or {}), *completed]))
    ordered = sorted(names, key=lambda stage: (_STAGE_RANK.get(stage, float("inf")), names.index(stage)))
    reused = [stage for stage in ordered if stage in completed]
    record: dict = {
        "resumed": True,
        "stages_reused": reused,
        "stages_executed": [stage for stage in ordered if stage not in completed],
    }
    if resume_from.interrupted_stage is not None:
        record["interrupted_stage"] = resume_from.interrupted_stage
    # Whether the interrupted stage was really continued from a checkpoint (DD-076) or run again
    # from its start; the document must not say "continued" about a stage that restarted.
    # Only stages THIS invocation executed: a restored stage that an earlier invocation continued
    # is in `continued_stages` too (it describes that stage's own run), but "this invocation
    # continued it" would be false.
    continued = [
        stage for stage in ordered if stage in set(continued_stages or ()) and stage not in completed
    ]
    if continued:
        record["stages_continued"] = continued
    if restored_stages:
        restored = set(restored_stages)
        record["stages_restored"] = [stage for stage in reused if stage in restored]
        record["stages_not_restored"] = [stage for stage in reused if stage not in restored]
    return record


_USER_INPUT_ROLES = (
    ("receptor", "receptor_path"),
    ("complex", "docked_complex_path"),
    ("reference_ligand", "reference_ligand_path"),
    ("cgenff_str", "cgenff_str_path"),
    ("cgenff_mol2", "cgenff_mol2_path"),
)


def _user_input_digests(config: Any) -> dict[str, dict[str, str]]:
    """
    F-V2: `{role: {"path": ..., "sha256": ...}}` for each input FILE the run was given.

    Read-only and additive: it hashes files the run already read, adds one key to the manifest's
    `input_provenance`, and changes no generated file, command line or config fingerprint. A file
    that is not there, or cannot be read, is left out rather than guessed at.
    """

    from .md_provenance_capture import file_sha256

    digests: dict[str, dict[str, str]] = {}
    for role, attribute in _USER_INPUT_ROLES:
        path = getattr(config, attribute, None)
        if path is None:
            continue
        digest = file_sha256(Path(path))
        if digest:
            digests[role] = {"path": str(path), "sha256": digest}
    return digests


def _refuse_to_reset_a_completed_ledger(config: Any, replica_plan: Any) -> None:
    """
    F-K4: a run that is not a resume does not silently discard a run that finished stages.

    `resume: false` (the default every template ships) on a workspace whose ledger already holds a
    `completed` row used to delete that ledger and start over: the record of the earlier run was
    lost, the stages it had finished were run again, and nothing said so. GROMACS keeps `#file#`
    backups of the trajectory, not of the ledger. Re-running the same command in the same directory,
    which is what a user does after an interrupted job, was enough.

    The refusal is made before anything is prepared. A ledger with no completed row (a first attempt
    that failed in its first stage) is still replaced, as before. To start over on purpose, remove
    the ledger and its provenance file named in the message, or use a new workspace; to continue the
    run, resume it.
    """

    for replica_spec in replica_plan:
        ledger_path = replica_spec.workspace / "md.ledger.csv"
        if not ledger_path.exists():
            continue
        try:
            completed = read_completed_compound_stages(ledger_path)
        except ValueError:
            # A ledger that cannot be read cannot be shown to hold no finished stage; replacing it
            # silently is what this check exists to stop.
            raise MDResumeError(
                f"'{ledger_path}' cannot be read, so this invocation (not a resume) cannot tell whether it records "
                "a finished run.",
                expected="a readable md.ledger.csv, or none",
                found="an unreadable ledger",
                fix_suggestion=(
                    f"Inspect or move '{ledger_path}' and '{md_run_provenance_path(ledger_path).name}' beside it, "
                    "or choose a different output.workspace."
                ),
            ) from None
        # Any compound's completed row, not only this identifier's: a rerun with a changed ligand identifier
        # would otherwise delete the same ledger.
        finished = sorted({stage for stages in completed.values() for stage in stages})
        if finished:
            raise MDResumeError(
                f"'{replica_spec.workspace}' already holds a run that completed "
                f"{', '.join(sorted(finished))} (ledger: {ledger_path.name}), and this invocation is not a resume.",
                expected="a new workspace, or `--resume` / `execution.resume: true` to continue that run",
                found="resume is off and the workspace's ledger records completed stages; starting over would "
                      "delete that ledger",
                fix_suggestion=(
                    "Continue the run with --resume, choose a different output.workspace, or, to start over on "
                    f"purpose, delete '{ledger_path}' and '{md_run_provenance_path(ledger_path).name}' beside it "
                    "first."
                ),
            )


def run_md_workflow(
    config: MDWorkflowConfig, *, device_preference: DevicePreference = DevicePreference.AUTO,
) -> RunManifest:
    # DD-172: fresh per-invocation dependency-use tracking, matching
    # `RunEngine.run()`'s own reset -- this run's `CITATION.txt`/
    # `PROVENANCE.md` must report only what THIS run invokes.
    reset_dependency_tracking()

    #
    # PLIP (per-frame, DD-068's own trajectory_interactions.py) and
    # MDAnalysis both log real, third-party-internal detail (per-frame
    # "binding site atoms in vicinity", PDB-attribute-guessing notices)
    # at INFO level, which `main()`'s own `logging.basicConfig(level=
    # logging.INFO)` lets through by default -- real noise that drowns
    # out `progress.py`'s own clean stage announcements (which print
    # directly, bypassing the logging module, so are unaffected by
    # this). Raised to WARNING here, not globally in `cli.py`, since
    # this is specific to the MD workflow's own real verbosity, not a
    # blanket policy for every Dock2MD command.
    #
    logging.getLogger("plip").setLevel(logging.WARNING)
    logging.getLogger("MDAnalysis").setLevel(logging.WARNING)

    config.workspace.mkdir(parents=True, exist_ok=True)
    # A no-op unless force_field_family == "CHARMM" and engine ==
    # "gromacs" -- see this function's own docstring. Every line below
    # reads `config` as if it always came from a manual CGenFF
    # workflow; it never learns a CHARMM-GUI directory was involved.
    config = normalize_charmm_gui_for_gromacs(config)

    # DD-139: one replica is the default and writes exactly where it
    # always did -- `build_replica_plan` returns the workspace itself,
    # not a `replica_01/` subdirectory -- so every existing path,
    # example and documented layout is untouched.
    replica_plan = build_replica_plan(
        config.replicas, config.protocol.get("seed"), config.workspace,
    )

    # DD-325: a resumed run is checked against the record of the run it
    # continues BEFORE anything is prepared. Preparation writes into
    # `<workspace>/prep/`, so a check that came after it (as this one
    # used to) refused the invocation but had already replaced the
    # prepared system under the run's trajectory. The check reads only
    # `config`, so nothing is lost by running it first, and a refusal now
    # costs milliseconds and touches nothing. An ACCEPTED resume calls the
    # preparation backend again, which reuses the prepared system of an
    # earlier preparation of identical inputs instead of regenerating it
    # (DD-324 for GROMACS, DD-306 for OpenMM).
    if config.resume:
        check_replica_layout_for_resume(config.replicas, config.workspace)
        for replica_spec in replica_plan:
            # DD-512: refuse `md run --resume` on a workspace that already has
            # extension legs (`md.extensions.json`) -- extending/resuming an
            # extended trajectory belongs to `dock2md md extend`.
            ext_record_path = replica_spec.workspace / "md.extensions.json"
            if ext_record_path.exists():
                raise MDResumeError(
                    f"'{replica_spec.workspace}' has already been extended via `dock2md md extend` "
                    f"({ext_record_path.name} is present); `md run --resume` cannot resume an extended workspace.",
                    expected="an unextended workspace for `md run --resume`",
                    found=f"extension record '{ext_record_path}'",
                    fix_suggestion=(
                        f"Use `dock2md md extend --resume {replica_spec.workspace}` to finish an interrupted "
                        f"extension, or `dock2md md extend +<NS> {replica_spec.workspace}` to extend further."
                    ),
                )
            replica_provenance_path = md_run_provenance_path(replica_spec.workspace / "md.ledger.csv")
            if replica_provenance_path.exists():
                MDRunProvenance.read(replica_provenance_path).check_compatible(config)
    else:
        _refuse_to_reset_a_completed_ledger(config, replica_plan)

    ff_dir_overrides = {"CGenFF": config.cgenff_ff_dir} if config.cgenff_ff_dir is not None else None
    solvation_config = resolve_solvation_config(config.solvation)

    # F-17 (DD-261): OpenMM's platform is resolved from --device HERE,
    # before any preparation work, so a refusal costs seconds, not a
    # prepared system. GROMACS never enters this branch.
    openmm_execution = (
        resolve_openmm_platform(device_preference, platform_override=config.openmm_platform)
        if config.engine == "openmm" else None
    )

    # DD-151/DD-157 (authorized 2026-08-09, controlled v1-vs-v2
    # experiment only). `md_workflow_config.py` already refuses
    # `version: v2` combined with `engine != gromacs` or `mode == apo`
    # at config-load time, so by this point `protocol_version == "v2"`
    # implies `config.engine == "gromacs"` and `config.mode != "apo"`
    # -- the CHARMM-GUI/OpenMM branch and the apo branch below never
    # see `protocol_version == "v2"` and are therefore never touched by
    # this dispatch (0 lines changed in either).
    protocol_version = config.protocol.get("version", "v1")

    #
    # DD-070: `config.mode` is read ONLY here -- the one point before a
    # `PreparedSystem` exists yet, deciding whether to load/parameterize
    # a ligand at all and which `PreparationEngine` method to call.
    # Every stage after preparation asks the real `PreparedSystem`/
    # `PreparedTrajectory` (`has_ligand`/`ligand_residue_name is not
    # None`), never `config.mode` again -- see those modules' own
    # docstrings.
    #
    # DD-210: bound before the three-way branch below, because only the
    # complex branch derives a receptor and so only it can produce a
    # triage record. `None` here is the honest value for a CHARMM-GUI or
    # apo run -- neither strips heteroatoms from a Dock2MD-derived
    # receptor, so neither has a triage to report, and that is different
    # from having one that came out empty.
    structure_triage = None

    if config.force_field_family == "CHARMM" and config.engine == "openmm":
        # DD-090: a third top-level shape, alongside apo/complex --
        # config loading already guarantees mode == "complex" for this
        # family (md_workflow_config.py), so `prep_backend` is always
        # the real `OpenMMPreparationBackend` conformer, which always
        # has `prepare_charmm`. No docked-mol loading, no
        # `_build_backend`/ligand-parameterization stage --
        # `charmm_gui_project` already supplies both structure and
        # parameters. `engine == "gromacs"` with this same family
        # never reaches this branch -- `normalize_charmm_gui_for_gromacs`
        # above already rewrote it into the general `else` branch below.
        with StageProgress("[1/4] System preparation (CHARMM-GUI ligand conversion, solvation, neutralization)"):
            prep_backend = _build_preparation_backend(config, ff_dir_overrides)
            prepared = prep_backend.prepare_charmm(
                config.charmm_gui_project, config.workspace / "prep", solvation_config=solvation_config,
            )
            plan = ExecutionPolicy().build_plan(prepared, config.protocol, engine=config.engine)
        md_stage_index, stage_total, analysis_stage_index, manifest_stage_index = 2, 4, 3, 4
    elif config.mode == "apo":
        with StageProgress("[1/4] System preparation (receptor box, solvation, neutralization)"):
            # DD-456 / DD-502: refuse unsupported metal ions on apo receptors too
            # (apo=True skips ligand-coordination detection since there is no ligand).
            if config.receptor_path is not None:
                metal_coordination.gate_structure(
                    config.receptor_path, policy=config.metal_site_policy, apo=True,
                )
            prep_backend = _build_preparation_backend(config, ff_dir_overrides)
            prepared = prep_backend.prepare_apo(
                config.receptor_path, config.force_field_family, config.workspace / "prep",
                solvation_config=solvation_config,
            )
            plan = (
                ExecutionPolicy().build_gromacs_plan(prepared, config.protocol) if config.engine == "gromacs"
                else ExecutionPolicy().build_plan(prepared, config.protocol, engine=config.engine)
            )
        md_stage_index, stage_total, analysis_stage_index, manifest_stage_index = 2, 4, 3, 4
    else:
        with StageProgress("[1/6] Loading docked ligand pose"):
            ligand_resname = _select_ligand_resname(config)
            # DD-475: `heteroatoms.policy: refuse` stops here, as soon as the ligand is known and
            # before any parameterization, if the receptor about to be derived from the complex
            # would lose a cofactor or another non-water heteroatom residue (DD-210). The
            # default `strip` raises nothing and changes nothing.
            if config.receptor_path is None and config.docked_complex_path is not None:
                gate_heteroatoms(
                    config.docked_complex_path, ligand_resname=ligand_resname,
                    policy=config.heteroatom_policy,
                )
            docked_mol = _load_docked_mol(config, ligand_resname)
            # DD-498: refuse severe non-covalent ligand-protein steric clashes before
            # parameterization (after _load_docked_mol so DD-432 covalent refusals
            # fire first in complex mode).
            acknowledged_clashes = steric_clash.gate_steric_clash(
                config.receptor_path if config.receptor_path is not None else config.docked_complex_path,
                docked_mol,
                is_complex=(config.receptor_path is None),
                ligand_resname=ligand_resname,
                policy=config.steric_clash_policy,
            )
            # DD-083: unconditional, for every backend. `_load_docked_mol`
            # reconstructs `docked_mol` from a docked complex's real PDB
            # HETATM records, which -- being X-ray-derived -- generally
            # carry only heavy atoms; combined with a heavy-atom-only
            # `reference_ligand.sdf` template (the real, shipped example
            # dataset's own gap, DD-082), this previously left `docked_mol`
            # without the hydrogens its real chemistry requires. GAFF2/
            # CGenFF tolerated this silently (no valence check exists
            # anywhere in this pipeline); only OpenFF's `Molecule` object
            # model, which cannot represent implicit hydrogens at all,
            # surfaced it as a hard failure (DD-081). DD-082's own
            # investigation found this was never a benign quirk: the real
            # `sqm.in` antechamber generates for this example has exactly
            # 10 atoms, `qmcharge=0` -- meaning every prior GAFF2 run of
            # this example (DD-069/DD-070/DD-077's own manifest-verified
            # numbers) parameterized a chemically incomplete species, not
            # real JZ4. Adding hydrogens here, once, before any backend
            # sees `docked_mol`, is the general fix -- confirmed directly
            # (DD-083) that `Chem.AddHs(mol, addCoords=True)` here and
            # OpenFF's own internal hydrogen-materialization always agree,
            # and that GAFF2/OpenFF now produce matching 22-atom
            # topologies for the shipped example from the same input.
            docked_mol = Chem.AddHs(docked_mol, addCoords=True)

        with StageProgress(f"[2/6] Ligand parameterization ({config.force_field_family})"):
            backend = _build_backend(config)
            native = backend.parameterize(docked_mol, config.workspace / "param")
            # Phase D.3: GROMACS's own conformer needs its GROMACS-shaped
            # export (`GromacsLigandTopology`) built here, by the SAME
            # `ParameterizationBackend` instance that parameterized the
            # ligand (`gromacs_backend.py`'s own docstring explains why
            # this can't happen inside the conformer itself). OpenMM's
            # conformer takes the already-neutral `NativeLigandParameters`
            # directly -- see `backend_protocols.py`.
            ligand_topology = backend.to_gromacs_topology(native) if config.engine == "gromacs" else native

        with StageProgress("[3/6] System preparation (topology merge, solvation, neutralization)"):
            # DD-201: refuse before building a system whose defining
            # ligand-metal coordination the metal model cannot represent.
            # See `md_prepare_orchestrator`'s identical call for why the
            # gate sits here and not inside the shared line filter.
            if config.docked_complex_path is not None:
                # DD-502: pass the already-resolved `ligand_resname` (including
                # auto-detected ligands, not only explicit overrides) so cofactors/
                # additives (`SO4`/`GOL`/`HEM`) are never misclassified as the ligand,
                # and pass `receptor_path` when supplied so receptor+pose mode scans
                # receptor metals too.
                triage_ligand_resname = (
                    ligand_resname
                    if ligand_resname is not None
                    else (config.charmm_gui_ligand_resname or config.ligand_resname_override)
                )
                # DD-210: the gate's return value was discarded here. Under
                # `policy=acknowledge` a run proceeds past a coordination the
                # code itself calls uninterpretable, and before DD-210 the only
                # trace was a `logger.warning` on stderr -- downstream, such a
                # run was indistinguishable from one that never had a
                # coordinating metal. The sites were already computed; this
                # threads them into the manifest rather than detecting anything
                # new.
                acknowledged_sites = metal_coordination.gate_structure(
                    config.docked_complex_path,
                    ligand_resname=triage_ligand_resname,
                    policy=config.metal_site_policy,
                    receptor_path=config.receptor_path,
                )
                triage_source_path = (
                    config.receptor_path
                    if config.receptor_path is not None
                    else config.docked_complex_path
                )
                structure_triage = build_structure_triage(
                    triage_source_path,
                    ligand_resname=None if config.receptor_path is not None else triage_ligand_resname,
                    acknowledged_sites=acknowledged_sites,
                    metal_site_policy=config.metal_site_policy,
                )
                if acknowledged_clashes and structure_triage is not None:
                    structure_triage["steric_clash_policy"] = config.steric_clash_policy
                    structure_triage["steric_clashes_acknowledged"] = [
                        clash.to_dict() for clash in acknowledged_clashes
                    ]
            prep_backend = _build_preparation_backend(config, ff_dir_overrides)
            receptor_path = config.receptor_path
            if receptor_path is None:
                # DD-075: complex-only input mode -- `config.receptor_path`
                # is `None` precisely when the workflow YAML supplied
                # top-level `complex` instead of a separate `receptor`
                # (or, DD-090's GROMACS extension, when
                # `normalize_charmm_gui_for_gromacs` set it so above).
                # Derive a real, protein-only receptor PDB from the SAME
                # file `docked_mol`'s pose was already extracted from
                # (`config.docked_complex_path`), rather than requiring
                # a separately-supplied one. Re-derived on every
                # invocation, including a resumed one -- cheap, pure
                # Python, deterministic -- exactly like every other
                # preparation step, which is never itself ledger-resumed
                # (only the four GROMACS stages are). DD-433 addendum: the
                # receptor filter is given the ligand `_load_docked_mol`
                # extracted, so a ligand DD-433 would keep as a chain
                # residue is removed, never kept AND extracted.
                # DD-436: the record of which conformer the derived
                # receptor kept, for the manifest's `structure_triage`.
                # Empty when the complex carried no protein altlocs, and
                # the key is then not written at all -- absent means not
                # recorded (DD-325/DD-329). `md prepare` writes no
                # manifest, so its call site has nothing to thread and
                # the log line is its only channel, as for DD-201/DD-210.
                altloc_record: dict = {}
                receptor_path = derive_protein_only_receptor(
                    config.docked_complex_path, config.workspace / "prep" / "derived_receptor.pdb",
                    ligand_resname=ligand_resname,
                    altloc_record=altloc_record,
                )
                if altloc_record and structure_triage is not None:
                    structure_triage["altloc_conformers_reduced"] = altloc_record
            prepared = prep_backend.prepare(
                receptor_path, ligand_topology, docked_mol, config.workspace / "prep",
                solvation_config=solvation_config,
            )
            plan = (
                ExecutionPolicy().build_gromacs_plan_v2(prepared, config.protocol) if protocol_version == "v2"
                else ExecutionPolicy().build_gromacs_plan(prepared, config.protocol) if config.engine == "gromacs"
                else ExecutionPolicy().build_plan(prepared, config.protocol, engine=config.engine)
            )
        md_stage_index, stage_total, analysis_stage_index, manifest_stage_index = 4, 6, 5, 6

    # DD-085: execution preferences (device/threads) are CLI-only
    # intent, resolved here -- the single point every MD run (apo or
    # complex) reaches before any `gmx mdrun` subprocess exists.
    # `device_preference` is never part of `config` (MDWorkflowConfig
    # stays YAML-sourceable scientific protocol; `device` has no YAML
    # key anywhere) -- it is threaded through as its own argument the
    # same way DD-070 already keeps `config.mode` from leaking past
    # this function's own top. GROMACS-only: `detect_gpu_capable_build`
    # probes a real `gmx` binary unconditionally, which an OpenMM-only
    # user may not have installed at all -- skipped entirely for
    # `engine == "openmm"`, not merely passed a `None` gmx_bin.
    #
    # Resolved ONCE, before the replica loop: the device and thread
    # count are properties of this machine, not of any one replica.
    if config.engine == "gromacs":
        resolved_execution = resolve_gromacs_device(device_preference, gmx_bin=config.gmx_bin)
        print(format_execution_summary(resolved_execution, engine_label="GROMACS", threads=config.nt))
    else:
        resolved_execution = openmm_execution
        print(format_openmm_execution_summary(openmm_execution))

    replica_stages: list = []
    replica_records: list[dict] = []
    sim_run = None
    result = None

    for replica_spec in replica_plan:
        # DD-139: each replica differs ONLY in its initial velocities,
        # which come from its own seed. The plan is rebuilt per replica
        # so that seed reaches the `.mdp`; everything else -- topology,
        # solvated box, ions, protocol -- is the shared prepared system.
        replica_protocol = {**config.protocol, "seed": replica_spec.seed}
        replica_plan_obj = (
            ExecutionPolicy().build_gromacs_plan_v2(prepared, replica_protocol)
            if protocol_version == "v2"
            else ExecutionPolicy().build_gromacs_plan(prepared, replica_protocol)
            if config.engine == "gromacs"
            else ExecutionPolicy().build_plan(prepared, replica_protocol, engine=config.engine)
        ) if config.replicas > 1 else plan

        replica_spec.workspace.mkdir(parents=True, exist_ok=True)
        ledger_path = replica_spec.workspace / "md.ledger.csv"
        provenance_path = md_run_provenance_path(ledger_path)
        resume_from = None
        if config.resume and provenance_path.exists():
            # Compatibility was checked before preparation (DD-325).
            resume_from = build_resume_point(ledger_path, config.identifier)
        else:
            # A genuinely fresh run (resume=False, or resume=True with no
            # prior provenance to resume from) must start from a clean
            # ledger -- MDLedgerWriter itself only ever appends, so a stale
            # ledger left over from an earlier, unrelated attempt in this
            # same workspace would otherwise accumulate alongside this
            # run's own real rows instead of being replaced by them.
            if ledger_path.exists():
                ledger_path.unlink()
            # DD-326: with more than one replica, each workspace also records its OWN seed
            # (outside the fingerprint); a single replica's record is unchanged.
            MDRunProvenance.capture(
                config,
                replica=(
                    {"label": replica_spec.label, "index": replica_spec.index, "seed": replica_spec.seed}
                    if config.replicas > 1 else None
                ),
            ).write(provenance_path)

        replica_prefix = "" if config.replicas == 1 else f" [{replica_spec.label}]"
        stage_label = (
            f"[{md_stage_index}/{stage_total}] Molecular dynamics "
            f"(em/nvt/npt/production){replica_prefix}"
        )
        if resume_from is not None:
            stage_label = (
                f"[{md_stage_index}/{stage_total}] Molecular dynamics (em/nvt/npt/production, "
                f"resuming after {len(resume_from.completed_stages)} completed stage(s))"
                f"{replica_prefix}"
            )
            if resume_from.interrupted_stage is not None:
                # DD-076: distinguishes a true `mdrun -cpi` continuation
                # attempt from a plain stage-skip resume in the one place a
                # user watching the CLI actually sees progress -- the
                # attempt may still fall back to a full restart if the
                # checkpoint turns out unusable (see simulation_engine.py).
                stage_label += (
                    f", attempting checkpoint continuation of interrupted "
                    f"stage '{resume_from.interrupted_stage}'"
                )

        with StageProgress(stage_label):
            sim_backend = _build_simulation_backend(config, resolved_execution)
            with MDLedgerWriter(ledger_path) as ledger:
                sim_run = (
                    sim_backend.run_all_stages_v2(
                        prepared, replica_plan_obj, replica_spec.workspace / "sim",
                        compound_id=config.identifier, ledger=ledger, resume_from=resume_from,
                    ) if protocol_version == "v2"
                    else sim_backend.run_all_stages(
                        prepared, replica_plan_obj, replica_spec.workspace / "sim",
                        compound_id=config.identifier, ledger=ledger, resume_from=resume_from,
                    )
                )

        analysis_label = (
            f"[{analysis_stage_index}/{stage_total}] Trajectory analysis{replica_prefix}"
        )
        with StageProgress(analysis_label):
            # DD-124: OpenMM trajectory analysis is real now -- no PBC-
            # wrapping-equivalent step is actually needed (OpenMM's own
            # `DCDReporter`, confirmed directly, already wraps by molecule
            # at write time for a periodic system; see
            # `openmm_trajectory_preparation.py`'s own docstring).
            # `config.analysis_capabilities` is already restricted to
            # `DEFAULT_OPENMM_CAPABILITIES`-compatible values at config-load
            # time when `engine: openmm` (`md_workflow_config.py`) -- this
            # call's own `engine=` guard is a second, independent check,
            # not the only one.
            analysis_engine = AnalysisEngine(gmx_bin=config.gmx_bin)
            result = analysis_engine.run(
                prepared, sim_run, replica_spec.workspace / "analysis",
                identifier=config.identifier, chemistry_basis=config.chemistry_basis,
                ligand_source=config.ligand_source, capabilities=config.analysis_capabilities,
                engine=config.engine,
                production_stage_name="production_v2" if protocol_version == "v2" else "production",
                # DD-204: the external expected interaction set, already
                # resolved and existence-checked at config load so a
                # missing declaration fails in a second rather than after
                # the simulation.
                expected_interactions=config.analysis_expected_interactions,
                # DD-224: opt-in water-site capability.
                water_site_reference=config.analysis_water_site_reference,
                water_site_atoms=config.analysis_water_site_atoms,
                water_site_cutoff_nm=config.analysis_water_site_cutoff_nm,
            )
            # DD-313: figures from the CSVs just written, best-effort like
            # PROVENANCE.md -- a figure that cannot be drawn must never fail a
            # finished simulation, but it is reported, not swallowed.
            analysis_dir = replica_spec.workspace / "analysis"
            figures_written, figures_failed = write_analysis_figures(analysis_dir)
            for stem, reason in figures_failed.items():
                logger.warning("Could not draw the %s figure: %s", stem, reason)
            write_analysis_report_markdown(
                analysis_dir / "report.md", result,
                figures=[f"{FIGURES_DIRNAME}/{path.name}" for path in figures_written.values()],
            )

        # DD-512: best-effort self-contained continuation metadata (`sim/CONTINUATION.json`)
        # so both `dock2md md extend` and manual HPC/Colab continuations have exact
        # parameters, digests, and commands without ever failing a completed MD run.
        try:
            from .md_extend import write_continuation_record
            from .md_progress import read_planned_stage_extent

            prod_stage_name = "production_v2" if protocol_version == "v2" else "production"
            base_plan = getattr(replica_plan_obj, "plan", replica_plan_obj)
            prod_proto = getattr(base_plan, "production", None)
            dt_ps = (
                float(prod_proto.timestep_fs) / 1000.0
                if prod_proto is not None and getattr(prod_proto, "timestep_fs", None) is not None
                else float(config.protocol.get("timestep_fs", 2.0)) / 1000.0
            )
            prod_ns = (
                float(prod_proto.production_length_ns)
                if prod_proto is not None and getattr(prod_proto, "production_length_ns", None) is not None
                else float(config.protocol.get("production_length_ns", 10.0))
            )
            planned_prod_steps = max(1, int(round((prod_ns * 1000.0) / dt_ps)))
            if config.engine == "gromacs":
                prod_mdp = replica_spec.workspace / "sim" / f"{prod_stage_name}.mdp"
                if prod_mdp.is_file():
                    extent = read_planned_stage_extent(prod_mdp.read_text(encoding="utf-8", errors="replace"))
                    if extent is not None and extent[0] > 0:
                        planned_prod_steps = extent[0]
                        if extent[1] is not None and extent[1] > 0:
                            dt_ps = extent[1]
            pressure_bar_val = (
                prod_proto.pressure_bar
                if prod_proto is not None
                else (config.protocol.get("pressure_bar") if "pressure_bar" in config.protocol else 1.0)
            )
            traj_int_val = (
                prod_proto.trajectory_interval_ps
                if prod_proto is not None
                else (config.protocol.get("trajectory_interval_ps") if "trajectory_interval_ps" in config.protocol else 10.0)
            )
            temp_val = (
                float(prod_proto.temperature_k)
                if prod_proto is not None and getattr(prod_proto, "temperature_k", None) is not None
                else float(config.protocol.get("temperature_k", 300.0))
            )
            lig_itp_path = getattr(getattr(prepared.provenance, "ligand_topology", None), "itp_path", None)
            write_continuation_record(
                replica_spec.workspace,
                shared_root=config.workspace,
                engine=config.engine,
                protocol_version=protocol_version,
                production_stage=prod_stage_name,
                mode=config.mode,
                identifier=config.identifier,
                force_field_family=config.force_field_family,
                dt_ps=dt_ps,
                current_steps=planned_prod_steps,
                temperature_k=temp_val,
                pressure_bar=float(pressure_bar_val) if pressure_bar_val is not None else None,
                trajectory_interval_ps=float(traj_int_val) if traj_int_val is not None else None,
                seed=replica_spec.seed if replica_spec.seed != -1 else None,
                friction_per_ps=float(config.openmm_friction_per_ps if config.openmm_friction_per_ps is not None else 1.0),
                state_report_interval_steps=int(
                    config.openmm_state_report_interval_steps
                    if config.openmm_state_report_interval_steps is not None
                    else 500
                ),
                checkpoint_interval_steps=int(
                    config.openmm_checkpoint_interval_steps
                    if config.openmm_checkpoint_interval_steps is not None
                    else 5000
                ),
                analysis_capabilities=sorted(config.analysis_capabilities) if config.analysis_capabilities else None,
                analysis_expected_interactions=config.analysis_expected_interactions,
                analysis_water_site_reference=config.analysis_water_site_reference,
                analysis_water_site_atoms=config.analysis_water_site_atoms,
                analysis_water_site_cutoff_nm=config.analysis_water_site_cutoff_nm,
                ligand_itp_path=lig_itp_path,
            )
        except Exception:
            logger.warning(
                "Could not write sim/CONTINUATION.json -- MD run outputs are unaffected.",
                exc_info=True,
            )

        if protocol_version == "v2":
            replica_detail = build_md_stage_detail_v2(
                prepared, replica_plan_obj, sim_run, gmx_bin=config.gmx_bin,
            )
        elif config.engine == "gromacs":
            replica_detail = build_md_stage_detail(
                prepared, replica_plan_obj, sim_run, gmx_bin=config.gmx_bin,
            )
        else:
            replica_detail = _build_openmm_stage_detail(
                prepared, replica_plan_obj, sim_run, execution=openmm_execution, backend=sim_backend,
                cutoff=_openmm_nonbonded_cutoff(config),
            )
        # DD-327 (b): None unless this invocation resumed a prior one.
        replica_detail.resume = _resume_record(
            resume_from, replica_detail.stage_status, getattr(replica_detail, "continued_stages", None) or (),
            getattr(sim_run, "stages_restored", None) or [],
        )
        replica_stages.append(replica_detail)
        replica_record = {
            "index": replica_spec.index,
            "label": replica_spec.label,
            "seed": replica_spec.seed,
            "workspace": str(replica_spec.workspace),
            "stage_status": dict(replica_detail.stage_status or {}),
        }
        if replica_detail.resume is not None:
            # Only when set: `_drop_none` does not recurse into lists, so a `None` here would be
            # written as `"resume": null` into every replica of a run that was not resumed.
            replica_record["resume"] = replica_detail.resume
        replica_records.append(replica_record)

    with StageProgress(f"[{manifest_stage_index}/{stage_total}] Writing run manifest"):
        # DD-139: `md_stage` remains the FIRST replica's detail, so
        # every existing consumer of this manifest keeps working and a
        # single-replica run is byte-for-byte what it always was. The
        # replica table is additive, and is what tells a reader that
        # `md_stage` is one of several rather than the whole study.
        md_stage = replica_stages[0]
        if config.replicas > 1:
            md_stage.replicas = replica_records
        # DD-210: assigned here rather than inside `build_md_stage_detail`
        # for the same reason `replicas` is -- that builder lives in
        # `simulation_engine.py` and is protocol-version-specific, while this
        # record is neither. Set on whichever detail type the run produced.
        if structure_triage is not None:
            md_stage.structure_triage = structure_triage
        # F-V2: the files the user supplied, by content. The record held only the derived receptor's
        # hash, so "the same input" was a path coincidence for the complex and the reference ligand.
        user_inputs = _user_input_digests(config)
        if user_inputs:
            md_stage.input_provenance = {**(md_stage.input_provenance or {}), "user_inputs": user_inputs}
        manifest_path = config.workspace / "run_manifest.json"
        manifest = RunManifest(
            command="md_run", dock2md_version=__version__, md_stage=md_stage,
            provenance=capture_run_provenance(),
        )
        manifest.write(manifest_path)

        #
        # DD-098: PROVENANCE.md/CITATION.txt, generalized from DD-062B's
        # docking-only `run` wiring to also cover `dock2md md run` --
        # same data `run_manifest.json` already carries (`md_stage`),
        # just rendered for a human instead of a parser. Best-effort,
        # wrapped so a failure writing these SECONDARY artifacts never
        # turns an otherwise-successful MD run into a failure (identical
        # principle to `run_engine.py`'s own equivalent try/except).
        #
        try:
            provenance_path = manifest_path.parent / "PROVENANCE.md"
            citation_path = manifest_path.parent / "CITATION.txt"
            write_citation_file(citation_path, manifest)
            write_provenance_markdown(
                provenance_path, manifest,
                identifier=config.identifier, system_description=_md_system_description(config),
                citation_path=citation_path, run_manifest_path=manifest_path,
            )
            # DD-172 section 7/8: concise CLI summary of what this run
            # actually used. (DD-343: no longer matching the docking
            # `run`'s own equivalent, which still logs it.)
            summary = format_dependency_summary_lines(manifest)
            if summary:
                #
                # DD-343: report content, not progress, so stdout -- the
                # channel DD-334 settled for `interactions` and `screen`.
                # This was `logger.info` (stderr). Like the manifest and
                # provenance paths printed beside it, it is a result line
                # and deliberately survives `--quiet`.
                #
                print(
                    f"Dependencies used: {', '.join(summary)} "
                    f"(full citation list: {citation_path})"
                )
        except Exception:
            logger.warning(
                "Failed to write PROVENANCE.md/CITATION.txt -- run_manifest.json "
                "was written successfully regardless.", exc_info=True,
            )

    return manifest
