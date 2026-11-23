"""
md_prepare_orchestrator.py

`dock2md md prepare` -- MICRO_FEATURE_AUDIT.md item 3 ("MD preparation
as a standalone feature"): the parameterize -> prepare stages of
`run_md_workflow` (md_run_orchestrator.py), stopped BEFORE any
execution-plan/simulation machinery is ever touched. Returns a
`PreparedSystem` -- topology + solvated/neutralized coordinates + full
provenance -- and nothing else.

Deliberately reuses `md_run_orchestrator`'s own private helpers
(`_load_docked_mol`, `_build_backend`, `_build_preparation_backend`,
`normalize_charmm_gui_for_gromacs`) by importing that module and
calling them directly, rather than re-implementing any part of ligand
loading/parameterization/backend selection -- a config built for
`md prepare` and one built for `md run` must resolve to an IDENTICAL
`PreparedSystem`, which is only guaranteed by sharing the exact same
code, not a parallel copy of it. `md_run_orchestrator.py` itself is
untouched by this module's existence (read-only import, zero lines
changed there).

Frozen-file discipline (CLAUDE.md Sec 5/"live campaign" note),
corrected after a real PR review finding: `run_md_prepare()` itself
never CALLS anything from `execution_policy.py`, `mdp_generator.py`,
`simulation_engine.py`, `restraint_generation.py`, or
`validation/protocol_identity*.py` (verified: no reference to
`ExecutionPolicy`/`SimulationEngine`/either module anywhere in this
file's own code). But `from . import md_run_orchestrator` above DOES
transitively IMPORT `execution_policy.py`/`simulation_engine.py` at
Python import time, since `md_run_orchestrator.py` itself imports them
at module scope for its own later stages -- an earlier version of this
docstring overclaimed "never imports," which was wrong; "never calls
into" is the accurate, narrower claim this module actually keeps.
`PreparationEngine.prepare()`'s own `prepare.mdp` is a fixed
grompp-validation template (not a production stage .mdp), written
entirely inside `preparation_engine.py`, unaffected either way.

The clean fix -- extracting `md_run_orchestrator`'s shared
prep-only helpers into a neutral module neither `execution_policy.py`
nor `simulation_engine.py` feeds into, so BOTH `md run` and
`md prepare` import from it and neither transitively pulls in the
other's machinery -- needs edits inside `md_run_orchestrator.py`
itself. That file is not on CLAUDE.md's explicit frozen list, but it
is the exact module `experiments/run_dd151_v1_v2_experiment.py`'s live,
currently-running campaign depends on for every replica (confirmed via
`ps`: the driver has been running for days, and a real `gmx mdrun`
production stage was active at the time this was written) -- editing
it now risks a freshly-spawned replica subprocess picking up a
source file mid-edit. Deferred until that campaign completes or the
user explicitly authorizes touching it while live; this module's own
import-time coupling to `execution_policy`/`simulation_engine` (never
called, only present on the import graph) is the accepted interim
cost.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import logging
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from rdkit import Chem

from . import md_run_orchestrator
from .dependency_tracking import reset_dependency_tracking
from .exceptions import Dock2MDError
from .gromacs_backend import GROMACSPreparationBackend, _sha256_file
from . import metal_coordination
from . import steric_clash
from .md_receptor_extraction import derive_protein_only_receptor, gate_heteroatoms
from .md_workflow_config import MDWorkflowConfig
from .preparation_engine import PreparedSystem
from .progress import StageProgress
from .solvation import resolve_solvation_config

logger = logging.getLogger(__name__)


class MDPrepareError(Dock2MDError):
    """`dock2md md prepare` cannot proceed with the given config -- an expected, actionable refusal."""


@dataclass(frozen=True, slots=True)
class MDPrepareResult:
    """
    Everything `dock2md md prepare` reports back to its caller. `prepared`
    is the real `PreparedSystem` (DD-063E) -- the same type `run_md_workflow`
    hands to `ExecutionPolicy`/`SimulationEngine`, just never taken that
    last step here.
    """

    prepared: PreparedSystem
    workspace: Path
    system_description: str


def _prepare_provenance_context(config: MDWorkflowConfig) -> dict[str, Any]:
    """Raw input checksums and CLI invocation metadata for `prepared.json` (DD-499)."""

    source_inputs: dict[str, dict[str, str]] = {}
    for label, raw_path in (
        ("docked_complex", config.docked_complex_path),
        ("receptor", config.receptor_path),
        ("reference_ligand", config.reference_ligand_path),
    ):
        if raw_path is None:
            continue
        path = Path(raw_path)
        if path.is_file():
            source_inputs[label] = {"path": str(path), "sha256": _sha256_file(path)}
    context: dict[str, Any] = {"command_line": list(sys.argv)}
    if source_inputs:
        context["source_inputs"] = source_inputs
    return context


def run_md_prepare(config: MDWorkflowConfig) -> MDPrepareResult:
    """
    Runs exactly the preparation portion of `run_md_workflow` -- ligand
    loading/parameterization (complex mode only) and
    `PreparationBackend.prepare()`/`prepare_apo()` -- then returns.
    Never builds an `ExecutionPlan`, never touches `SimulationEngine`,
    never writes a `run_manifest.json` (that file's schema documents a
    COMPLETED run's stages, which never happened here).

    CHARMM-GUI-via-OpenMM (`force_field_family == "CHARMM" and
    engine == "openmm"`) is refused for now -- `prepare_charmm`'s own
    real shape (a `charmm_gui_project`, no `docked_mol`/ligand
    parameterization stage at all) diverges enough from the other two
    branches that folding it in here without a dedicated pass would
    risk silently reimplementing part of it; `dock2md md run` already
    supports it in full.
    """

    reset_dependency_tracking()

    if config.force_field_family == "CHARMM" and config.engine == "openmm":
        raise MDPrepareError(
            "'md prepare' does not yet support CHARMM-GUI-via-OpenMM "
            "projects.",
            fix_suggestion="Use `dock2md md run` for this combination -- "
                            "it runs the full pipeline (prep included).",
        )

    config.workspace.mkdir(parents=True, exist_ok=True)
    # Same no-op-unless-CHARMM-GUI-on-GROMACS preprocessing `run_md_workflow`
    # applies before reading `config` -- see that function's own call.
    config = md_run_orchestrator.normalize_charmm_gui_for_gromacs(config)
    ff_dir_overrides = {"CGenFF": config.cgenff_ff_dir} if config.cgenff_ff_dir is not None else None
    solvation_config = resolve_solvation_config(config.solvation)

    if config.mode == "apo":
        with StageProgress("[1/1] System preparation (receptor box, solvation, neutralization)"):
            if config.receptor_path is not None:
                metal_coordination.gate_structure(
                    config.receptor_path, policy=config.metal_site_policy, apo=True,
                )
            prep_backend = md_run_orchestrator._build_preparation_backend(config, ff_dir_overrides)
            extra_kwargs = (
                {"provenance_context": _prepare_provenance_context(config)}
                if isinstance(prep_backend, GROMACSPreparationBackend) else {}
            )
            prepared = prep_backend.prepare_apo(
                config.receptor_path, config.force_field_family, config.workspace / "prep",
                solvation_config=solvation_config,
                **extra_kwargs,
            )
    else:
        with StageProgress("[1/3] Loading docked ligand pose"):
            ligand_resname = md_run_orchestrator._select_ligand_resname(config)
            # DD-475: the same heteroatom gate `run_md_workflow` applies, at the same point.
            if config.receptor_path is None and config.docked_complex_path is not None:
                gate_heteroatoms(
                    config.docked_complex_path, ligand_resname=ligand_resname,
                    policy=config.heteroatom_policy,
                )
            docked_mol = md_run_orchestrator._load_docked_mol(config, ligand_resname)
            # DD-498: refuse severe non-covalent ligand-protein steric clashes before
            # parameterization (after _load_docked_mol so DD-432 covalent refusals
            # trigger first in complex mode).
            acknowledged_clashes = steric_clash.gate_steric_clash(
                config.receptor_path if config.receptor_path is not None else config.docked_complex_path,
                docked_mol,
                is_complex=(config.receptor_path is None),
                ligand_resname=ligand_resname,
                policy=config.steric_clash_policy,
            )
            if acknowledged_clashes:
                logger.warning(
                    "Proceeding past %d acknowledged ligand-protein steric clash(es) "
                    "(worst: %s) under steric_clash.policy=%s. `md prepare` writes no "
                    "run manifest, so this override is recorded in this log only -- the "
                    "prepared system does not carry it.",
                    len(acknowledged_clashes),
                    acknowledged_clashes[0].describe(),
                    config.steric_clash_policy,
                )
            # DD-083, same fix `run_md_workflow` applies -- see that
            # function's own comment for why this is required for every
            # backend, not an OpenFF-only workaround.
            docked_mol = Chem.AddHs(docked_mol, addCoords=True)

        with StageProgress(f"[2/3] Ligand parameterization ({config.force_field_family})"):
            backend = md_run_orchestrator._build_backend(config)
            native = backend.parameterize(docked_mol, config.workspace / "param")
            ligand_topology = backend.to_gromacs_topology(native) if config.engine == "gromacs" else native

        with StageProgress("[3/3] System preparation (topology merge, solvation, neutralization)"):
            # DD-201: refuse before building a system whose defining
            # ligand-metal coordination the metal model cannot represent.
            # Gated here rather than inside `derive_protein_only_receptor`
            # because that filter is shared with `prepare-complex` and the
            # validation corpus builders, which are not building an MD
            # system and must keep working.
            if config.docked_complex_path is not None:
                # DD-210: `md prepare` deliberately writes no
                # `run_manifest.json` (see this function's own docstring), so
                # there is no manifest to thread the gate's sites into -- the
                # log line below is the only channel available and is
                # therefore made explicit rather than left to the gate's own
                # internal warning. `md run` records the same fact
                # structurally, via `MDStageDetail.structure_triage`.
                triage_ligand_resname = (
                    ligand_resname
                    if ligand_resname is not None
                    else (config.charmm_gui_ligand_resname or config.ligand_resname_override)
                )
                acknowledged_sites = metal_coordination.gate_structure(
                    config.docked_complex_path,
                    ligand_resname=triage_ligand_resname,
                    policy=config.metal_site_policy,
                    receptor_path=config.receptor_path,
                )
                if acknowledged_sites:
                    logger.warning(
                        "Proceeding past %d acknowledged ligand-coordinating metal site(s) "
                        "(%s) under metal_site_policy=%s. `md prepare` writes no run "
                        "manifest, so this override is recorded in this log only -- the "
                        "prepared system does not carry it.",
                        len(acknowledged_sites),
                        ", ".join(site.label for site in acknowledged_sites),
                        config.metal_site_policy,
                    )
            prep_backend = md_run_orchestrator._build_preparation_backend(config, ff_dir_overrides)
            receptor_path = config.receptor_path
            if receptor_path is None:
                # DD-075: complex-only input mode -- see run_md_workflow's
                # own comment at the identical call for the full rationale
                # (and for why the resolved ligand is passed, DD-433 addendum).
                receptor_path = derive_protein_only_receptor(
                    config.docked_complex_path, config.workspace / "prep" / "derived_receptor.pdb",
                    ligand_resname=ligand_resname,
                )
            extra_kwargs = (
                {"provenance_context": _prepare_provenance_context(config)}
                if isinstance(prep_backend, GROMACSPreparationBackend) else {}
            )
            prepared = prep_backend.prepare(
                receptor_path, ligand_topology, docked_mol, config.workspace / "prep",
                solvation_config=solvation_config,
                **extra_kwargs,
            )

    return MDPrepareResult(
        prepared=prepared,
        workspace=config.workspace,
        system_description=md_run_orchestrator._md_system_description(config),
    )
