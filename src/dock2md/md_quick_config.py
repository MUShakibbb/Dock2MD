"""
md_quick_config.py

Quick MD CLI: builds a real `MDWorkflowConfig` directly from a small,
curated set of CLI flags (`dock2md md run --complex ... --ligand ...`,
no YAML file at all) -- never a second, parallel MD execution path.
Every value not explicitly passed on the CLI is simply left unset in
`protocol`/left at its dataclass default, so `ExecutionPolicy.
build_plan` (the SAME single source of truth `load_md_workflow_config`
already defers to) fills every gap with the exact same real default
(`temperature_k` 300.0, `production_length_ns` 10.0, ...) either mode
would get. `run_md_workflow` itself never knows which path produced
the `MDWorkflowConfig` it received.

Real requirement found during design, not assumed: `ligand.reference`
(the bond-order/formal-charge extraction template) is required in
BOTH force-field ecosystems in the YAML schema -- it is a separate
concern from CGenFF's `str_path`/`mol2_path` chemistry files (used for
topology generation, not ligand extraction from the complex). `--ligand`
is therefore required for `--forcefield charmm36` too, not only gaff2.

`--ff-dir` (CGenFF only) is a deliberate, acknowledged exception to
"only scientific inputs, no implementation details" -- CHARMM36/CGenFF
force-field data has no GROMACS-bundled equivalent and no auto-discovery
mechanism anywhere in this codebase (`force_field_policy.py`'s own
docstring: "an explicit, untracked, project-provided force-field
directory"). Kept as an interim, explicitly-flagged exception, not a
precedent for exposing other implementation details as flags -- a
persistent-configuration mechanism (not an environment variable) is
the intended long-term replacement, not built here.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any, Optional

from .analysis_engine import DEFAULT_CAPABILITIES, DEFAULT_OPENMM_CAPABILITIES
from .md_workflow_config import (
    MDWorkflowConfig, MDWorkflowConfigError, refuse_short_production, validate_protocol_numbers,
)

_FORCE_FIELD_CHOICES = {"gaff2": "GAFF2", "charmm36": "CGenFF", "openff": "OpenFF"}
_ENGINE_CHOICES = ("gromacs", "openmm")

_DEFAULT_IDENTIFIER = "LIG"
_DEFAULT_WORKSPACE = Path("run_output")


@dataclass(frozen=True, slots=True)
class QuickMDInputs:
    """Already-parsed Quick MD CLI flag values -- `None` means the flag was not passed."""

    complex_path: Optional[Path]
    ligand_path: Optional[Path]
    str_path: Optional[Path]
    mol2_path: Optional[Path]
    ff_dir: Optional[Path]
    offxml: Optional[str]
    forcefield: Optional[str]
    identifier: Optional[str]
    ligand_resname: Optional[str]
    time_ns: Optional[float]
    temperature_k: Optional[float]
    workspace: Optional[Path]
    resume: bool
    gmx_bin: Optional[str]
    nt: Optional[int]
    engine: Optional[str]


def _require_real_file(flag: str, value: Optional[Path], *, base_dir: Path, allow_dir: bool = False) -> Path:
    if value is None:
        raise MDWorkflowConfigError(
            f"'{flag}' is required for this Quick MD run.",
            expected=f"a real {'directory' if allow_dir else 'file'} path via {flag}",
            found="not supplied",
        )
    resolved = value if value.is_absolute() else (base_dir / value).resolve()
    if not resolved.exists():
        raise MDWorkflowConfigError(
            f"'{flag}' does not point to a real {'directory' if allow_dir else 'file'}.",
            expected=str(resolved),
            found="no such path",
            fix_suggestion=f"Check the path passed to {flag}.",
        )
    if not allow_dir and resolved.is_dir():
        raise MDWorkflowConfigError(
            f"'{flag}' points to a directory, not a file.",
            expected=f"a real file path via {flag}",
            found=f"directory '{resolved}'",
            fix_suggestion=f"Point {flag} at a file.",
        )
    return resolved


def _reject_irrelevant_flags(inputs: QuickMDInputs, *, forcefield: str, irrelevant: tuple[tuple[str, Optional[object]], ...]) -> None:
    for flag, value in irrelevant:
        if value is not None:
            raise MDWorkflowConfigError(
                f"'{flag}' was supplied but --forcefield is {forcefield!r}.",
                expected=f"no other force fields' flags with --forcefield {forcefield}",
                found=f"{flag} was supplied",
                fix_suggestion=f"Remove {flag}, or pass the matching --forcefield.",
            )


def build_quick_md_config(inputs: QuickMDInputs) -> MDWorkflowConfig:
    """
    Validates `inputs` and constructs a real `MDWorkflowConfig` directly
    -- always `mode='complex'`, always DD-075's complex-only input shape
    (`receptor_path=None`), always the full `DEFAULT_CAPABILITIES`
    analysis set. Apo mode and per-capability analysis selection are
    deliberately not exposed here; use a YAML config for those.
    """

    base_dir = Path.cwd()
    complex_path = _require_real_file("--complex", inputs.complex_path, base_dir=base_dir)
    reference_ligand_path = _require_real_file("--ligand", inputs.ligand_path, base_dir=base_dir)

    forcefield_key = (inputs.forcefield or "gaff2").lower()
    if forcefield_key not in _FORCE_FIELD_CHOICES:
        raise MDWorkflowConfigError(
            "'--forcefield' is not a known force field.",
            expected="'gaff2', 'charmm36', or 'openff'",
            found=repr(inputs.forcefield),
        )
    family = _FORCE_FIELD_CHOICES[forcefield_key]

    identifier = inputs.identifier or _DEFAULT_IDENTIFIER

    engine = (inputs.engine or "gromacs").strip().lower()
    if engine not in _ENGINE_CHOICES:
        raise MDWorkflowConfigError(
            "'--engine' is not a known MD engine.",
            expected="'gromacs' or 'openmm'",
            found=repr(inputs.engine),
        )

    acpype_bin = None
    cgenff_str_path = cgenff_mol2_path = cgenff_resname = cgenff_ff_dir = None
    openff_offxml = None
    cgenff_flags = (("--str", inputs.str_path), ("--mol2", inputs.mol2_path), ("--ff-dir", inputs.ff_dir))
    openff_flags = (("--offxml", inputs.offxml),)
    if family == "CGenFF":
        if engine == "openmm":
            raise MDWorkflowConfigError(
                "'--forcefield charmm36' (manual CGenFF .str/.mol2) is GROMACS-only: "
                "OpenMM does not consume manual CGenFF .str/.mol2 files (DD-088 / DD-502).",
                expected="--engine gromacs with --forcefield charmm36",
                found="--engine openmm with --forcefield charmm36",
                fix_suggestion="Use --engine gromacs, choose --forcefield gaff2 or openff for OpenMM, or use a CHARMM-GUI YAML config.",
            )
        cgenff_str_path = _require_real_file("--str", inputs.str_path, base_dir=base_dir)
        cgenff_mol2_path = _require_real_file("--mol2", inputs.mol2_path, base_dir=base_dir)
        cgenff_ff_dir = _require_real_file("--ff-dir", inputs.ff_dir, base_dir=base_dir, allow_dir=True)
        cgenff_resname = identifier
        _reject_irrelevant_flags(inputs, forcefield=forcefield_key, irrelevant=openff_flags)
    elif family == "OpenFF":
        openff_offxml = inputs.offxml
        _reject_irrelevant_flags(inputs, forcefield=forcefield_key, irrelevant=cgenff_flags)
    else:
        _reject_irrelevant_flags(inputs, forcefield=forcefield_key, irrelevant=cgenff_flags + openff_flags)

    protocol: dict[str, Any] = {}
    if inputs.time_ns is not None:
        protocol["production_length_ns"] = inputs.time_ns
    if inputs.temperature_k is not None:
        protocol["temperature_k"] = inputs.temperature_k
    # DD-356 (DN-036): this path builds `MDWorkflowConfig` without the loader, so the loader's
    # refusal is repeated here. `--time 0.005` with the 10 ps default interval wrote no frame at all.
    validate_protocol_numbers(protocol)
    refuse_short_production(
        protocol, production_key="--time (protocol.production_length_ns)", interval_settable=False,
    )

    workspace_raw = inputs.workspace or _DEFAULT_WORKSPACE
    workspace_path = workspace_raw if workspace_raw.is_absolute() else (base_dir / workspace_raw).resolve()

    # DD-124 / DD-502: mirror `load_md_workflow_config` so Quick MD on OpenMM
    # omits GROMACS-only capabilities (`sasa`, `thermodynamics`, `water_site`)
    # instead of failing at post-MD analysis after hours of simulation.
    analysis_capabilities = (
        DEFAULT_OPENMM_CAPABILITIES if engine == "openmm" else DEFAULT_CAPABILITIES
    )

    return MDWorkflowConfig(
        engine=engine,
        mode="complex",
        receptor_path=None,
        identifier=identifier,
        docked_complex_path=complex_path,
        reference_ligand_path=reference_ligand_path,
        chemistry_basis="reference_chemistry",
        ligand_source="docked",
        ligand_resname_override=inputs.ligand_resname,
        force_field_family=family,
        acpype_bin=acpype_bin,
        cgenff_str_path=cgenff_str_path,
        cgenff_mol2_path=cgenff_mol2_path,
        cgenff_resname=cgenff_resname,
        cgenff_ff_dir=cgenff_ff_dir,
        cgenff_charmm2gmx_script=None,
        cgenff_err_path=None,
        openff_offxml=openff_offxml,
        protocol=protocol,
        solvation={},
        analysis_capabilities=analysis_capabilities,
        # DD-204: quick mode declares no expected set -- `reference_interactions`
        # is opt-in and needs an external declaration it has no way to supply.
        analysis_expected_interactions=None,
        workspace=workspace_path,
        resume=inputs.resume,
        gmx_bin=inputs.gmx_bin,
        nt=inputs.nt,
    )
