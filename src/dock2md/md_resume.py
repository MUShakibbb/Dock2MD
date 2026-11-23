"""
md_resume.py

DD-069: checkpoint/resume support for `dock2md md run`, mirroring
`resume.py`'s own real, established `RunProvenance` pattern exactly --
a small snapshot written once at the start of a fresh (non-resumed)
run, read back and checked for compatibility by a later `--resume`,
refusing rather than silently resuming across a changed config. The
per-stage completion state itself is never inferred from output-file
existence -- `md_ledger.py`'s own real, already-written rows are the
one source of truth (project-owner's explicit instruction), read via
`md_ledger.read_last_completed_state`.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import json
import os
from pathlib import Path
from typing import Any, Optional

from . import __version__
from .exceptions import MDResumeError
from .md_ledger import (
    read_completed_compound_stages, read_interrupted_stage, read_last_completed_state,
)
from .md_workflow_config import openmm_nonbonded_cutoff
from .simulation_engine import AuthoritativeState, ResumePoint

_STAGE_ORDER = ("em", "nvt", "npt", "production")


def md_run_provenance_path(ledger_path: Path) -> Path:
    ledger_path = Path(ledger_path)
    return ledger_path.with_name(ledger_path.stem + ".run_provenance.json")


def _atomic_write_json(path: Path, payload: dict) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp_path = path.with_suffix(path.suffix + ".tmp")
    with tmp_path.open("w", encoding="utf-8") as handle:
        json.dump(payload, handle, indent=2, sort_keys=True)
        handle.write("\n")
    os.replace(tmp_path, path)


def _snapshot_effective_config(config) -> dict[str, Any]:
    """
    Only the fields that affect SCIENTIFIC output -- system mode,
    receptor, ligand identity, force-field family, and the full
    protocol dict. Deliberately excludes execution-mode knobs (`resume`
    itself, `gmx_bin`, `nt`) that are allowed to legitimately differ
    between the original run and a resume, same principle DD-058E's own
    `resume._snapshot_effective_config` already established for docking.

    DD-070: `docked_complex_path`/`reference_ligand_path` are `None` in
    apo mode -- `str(...) if ... else None` keeps the snapshot real
    rather than crashing on `str(None)`'s misleadingly-valid `"None"`.
    `mode` itself is included so a resume attempt across a changed
    apo/complex mode is refused exactly like any other scientific-field
    mismatch.
    """

    snapshot = {
        "mode": config.mode,
        # DD-075: `None` in complex-only mode (`receptor_path` is
        # derived at orchestration time from `docked_complex_path`,
        # which is already snapshotted below) -- `str(...) if ... else
        # None` mirrors `docked_complex_path`/`reference_ligand_path`'s
        # own existing None-safety immediately below.
        "receptor_path": str(config.receptor_path) if config.receptor_path else None,
        "identifier": config.identifier,
        "docked_complex_path": str(config.docked_complex_path) if config.docked_complex_path else None,
        "reference_ligand_path": str(config.reference_ligand_path) if config.reference_ligand_path else None,
        "force_field_family": config.force_field_family,
        "protocol": dict(config.protocol),
    }
    # DD-325: three more things that decide what the system IS, which the
    # snapshot used to leave out -- so a resume with a different engine, box
    # or ion setting, or a different OpenMM integrator friction or force-field
    # selection, passed the gate and then rebuilt the run's description
    # around a system that had never been simulated. Operational
    # `openmm.*` keys (`platform`, the checkpoint and state-report intervals)
    # are deliberately NOT here: switching platform is the normal way to
    # continue after a GPU fault. Values go through JSON so that a tuple
    # compares equal to the list the record reads back as.
    snapshot["engine"] = config.engine
    snapshot["solvation"] = _json_stable(config.solvation)
    openmm = {
        "friction_per_ps": config.openmm_friction_per_ps,
        "small_molecule_forcefield_overrides": config.openmm_small_molecule_forcefield_overrides,
        "protein_forcefield_files": config.openmm_protein_forcefield_files,
    }
    if config.engine == "openmm":
        # DD-330: the cutoff the system is built at is the force field's own unless declared, so it
        # is not a function of the YAML's visible keys alone: a workspace prepared before DD-330
        # holds a 1.0 nm system, and resuming it under 1.2 nm would regenerate the system under the
        # trajectory it describes (DD-306).
        openmm["nonbonded_cutoff_nm"] = openmm_nonbonded_cutoff(config)[0]
    snapshot["openmm"] = _json_stable(openmm)
    # DD-329: the rest of what decides the system's chemistry. A resume with a
    # different ligand parameter source, force-field file, metal-site policy or
    # CHARMM-GUI project passed the gate just as a changed box did before DD-325.
    # Tool locations (`acpype_bin`, `cgenff_charmm2gmx_script`) and `analysis_*`
    # keys are deliberately NOT here, for the reason `gmx_bin` is not: they do
    # not change the simulated system.
    snapshot["ligand"] = _json_stable({
        "chemistry_basis": config.chemistry_basis,
        "ligand_source": config.ligand_source,
        "ligand_resname_override": config.ligand_resname_override,
    })
    snapshot["openff_offxml"] = _json_stable(config.openff_offxml)
    snapshot["cgenff"] = _json_stable({
        "str_path": _path_or_none(config.cgenff_str_path),
        "mol2_path": _path_or_none(config.cgenff_mol2_path),
        "resname": config.cgenff_resname,
        "ff_dir": _path_or_none(config.cgenff_ff_dir),
        "err_path": _path_or_none(config.cgenff_err_path),
    })
    # Every resolved file of the project, not only its directory: in split mode the
    # directory is the receptor's, and the ligand directory, pose and ligand topology
    # that decide the ligand come from other paths (the OpenMM route reads them
    # straight from the project, so no other snapshot key would show a change).
    charmm_gui_project = config.charmm_gui_project
    snapshot["charmm_gui"] = _json_stable({
        "files": (
            {name: _path_or_none(getattr(charmm_gui_project, name, None)) for name in _CHARMM_GUI_PROJECT_FILES}
            if charmm_gui_project is not None else None
        ),
        "ligand_resname": config.charmm_gui_ligand_resname,
    })
    snapshot["metal_site_policy"] = config.metal_site_policy
    # DD-475: whether a non-water heteroatom residue is stripped or refused. A record
    # written before this key existed has none, which `_KEYS_ADDED_AFTER_FIRST_RECORDS`
    # reads as "not recorded" (the run stripped, which is the default).
    snapshot["heteroatom_policy"] = config.heteroatom_policy
    return snapshot


# Keys that entered the snapshot after the first records were written. A record
# that predates a key has none, which means "not recorded" -- it must not be read
# as a recorded `None`, or every run recorded before the change would be refused
# on resume.
#   DD-325: engine, solvation, openmm
#   DD-329: ligand, openff_offxml, cgenff, charmm_gui, metal_site_policy
#   DD-475: heteroatom_policy
_KEYS_ADDED_AFTER_FIRST_RECORDS = frozenset({
    "engine", "solvation", "openmm",
    "ligand", "openff_offxml", "cgenff", "charmm_gui", "metal_site_policy",
    "heteroatom_policy",
})


_CHARMM_GUI_PROJECT_FILES = (
    "directory", "complex_pdb", "ligand_sdf", "ligand_mol2", "ligand_rtf", "ligand_prm", "cgenff_rtf", "cgenff_prm",
)


def _path_or_none(value: Any) -> Optional[str]:
    return str(value) if value else None


def _without_declared_cutoff(snapshot: dict[str, Any]) -> dict[str, Any]:
    """`snapshot` without `protocol.advanced.cutoff_nm` (and without an `advanced` left empty by that)."""

    protocol = snapshot.get("protocol") or {}
    if not isinstance(protocol, dict) or not isinstance(protocol.get("advanced") or {}, dict):
        return snapshot  # a damaged record: leave it for the comparison to refuse
    protocol = dict(protocol)
    advanced = dict(protocol.get("advanced") or {})
    advanced.pop("cutoff_nm", None)
    if advanced:
        protocol["advanced"] = advanced
    else:
        protocol.pop("advanced", None)
    return {**snapshot, "protocol": protocol}


def _json_stable(value: Any) -> Any:
    return json.loads(json.dumps(value, sort_keys=True, default=str))


def _differences(recorded: Any, current: Any, path: str) -> list[tuple[str, Any, Any]]:
    """(path, recorded, current) for every leaf that differs; dicts are compared key by key."""

    if isinstance(recorded, dict) and isinstance(current, dict):
        out: list[tuple[str, Any, Any]] = []
        for key in sorted(set(recorded) | set(current), key=str):
            out.extend(_differences(recorded.get(key), current.get(key), f"{path}.{key}"))
        return out
    return [] if recorded == current else [(path, recorded, current)]


class MDRunProvenance:
    """Written once, at the start of a fresh MD run; read back (never rewritten) by a later `--resume`."""

    def __init__(
        self, dock2md_version: Optional[str], effective_config: dict[str, Any],
        replica: Optional[dict[str, Any]] = None,
    ):
        self.dock2md_version = dock2md_version
        self.effective_config = effective_config
        # DD-326: which replica this workspace is, and the seed THAT replica ran with. Kept
        # beside `effective_config`, never inside it: `effective_config` is the resume
        # fingerprint, taken from the base configuration, and its `protocol.seed` is the
        # seed the user DECLARED (replica k runs with declared + k - 1). `None` for a
        # single-replica run, whose declared and actual seed coincide.
        self.replica = replica

    @classmethod
    def capture(cls, config, *, replica: Optional[dict[str, Any]] = None) -> "MDRunProvenance":
        return cls(
            dock2md_version=__version__, effective_config=_snapshot_effective_config(config), replica=replica,
        )

    def write(self, path: Path) -> None:
        payload = {
            "dock2md_version": self.dock2md_version,
            "effective_config": self.effective_config,
        }
        if self.replica is not None:
            payload["replica"] = self.replica
        _atomic_write_json(path, payload)

    @classmethod
    def read(cls, path: Path) -> "MDRunProvenance":
        path = Path(path)
        try:
            raw = path.read_text(encoding="utf-8")
        except (OSError, UnicodeDecodeError) as exc:
            raise MDResumeError(
                f"--resume: could not read MD provenance file '{path}': {exc}."
            ) from exc
        try:
            payload = json.loads(raw)
        except json.JSONDecodeError as exc:
            raise MDResumeError(
                f"--resume: MD provenance file '{path}' is not valid JSON ({exc})."
            ) from exc
        if not isinstance(payload, dict) or not isinstance(payload.get("effective_config", {}), dict):
            raise MDResumeError(
                f"--resume: MD provenance file '{path}' has an invalid schema."
            )
        return cls(
            dock2md_version=payload.get("dock2md_version"),
            effective_config=payload.get("effective_config", {}),
            replica=payload.get("replica"),
        )

    def check_compatible(self, config) -> None:
        if self.dock2md_version != __version__:
            raise MDResumeError(
                "--resume: the prior MD run was produced by a different dock2md version.",
                expected=f"dock2md version '{self.dock2md_version}' (the prior run's own version)",
                found=f"dock2md version '{__version__}' (this invocation)",
                fix_suggestion="Reinstall the matching dock2md version, or start a fresh run (without --resume).",
            )
        current = _snapshot_effective_config(config)
        recorded = self.effective_config
        cutoff_inferred = False
        if current.get("engine") == "openmm":
            recorded_openmm = recorded.get("openmm")
            if not (isinstance(recorded_openmm, dict) and "nonbonded_cutoff_nm" in recorded_openmm):
                # A record written before DD-330 holds no effective cutoff. An OpenMM run then was built at
                # the cutoff it declared, or at 1.0 nm, which is what every OpenMM run used. A record that
                # predates the `openmm` keys altogether (before DD-325) is treated the same way; the keys it
                # does not hold are filled from this invocation, so they stay "not recorded, not compared".
                protocol = recorded.get("protocol") if isinstance(recorded.get("protocol"), dict) else {}
                advanced = protocol.get("advanced") if isinstance(protocol.get("advanced"), dict) else {}
                declared = advanced.get("cutoff_nm")
                base = (
                    dict(recorded_openmm) if isinstance(recorded_openmm, dict)
                    else {k: v for k, v in current["openmm"].items() if k != "nonbonded_cutoff_nm"}
                )
                recorded = {
                    **recorded, "openmm": {**base, "nonbonded_cutoff_nm": 1.0 if declared is None else float(declared)},
                }
                cutoff_inferred = True
            # The effective cutoff is what is compared; the declared key is one way to reach it, and
            # comparing it as well would refuse a resume that declares the cutoff the run already used.
            recorded, current = _without_declared_cutoff(recorded), _without_declared_cutoff(current)
        mismatched = sorted(
            [
                key for key, value in current.items()
                if not (key in _KEYS_ADDED_AFTER_FIRST_RECORDS and key not in recorded) and value != recorded.get(key)
            ] + [key for key in recorded if key not in current],
        )
        if mismatched:
            changes = [
                change for key in mismatched
                for change in _differences(recorded.get(key), current.get(key), key)
            ]
            raise MDResumeError(
                "--resume: this invocation's MD config does not match the "
                "prior run that produced the existing ledger.",
                expected="the same system mode/receptor/ligand/force_field/protocol/engine/solvation as the prior run, "
                         "which recorded: " + "; ".join(f"{path} = {old!r}" for path, old, _ in changes),
                found="this invocation has: " + "; ".join(f"{path} = {new!r}" for path, _, new in changes),
                fix_suggestion=(
                    "A workspace holds one engine's files: use a new workspace to run with another engine, or "
                    "pass the engine the run was started with."
                    if "engine" in mismatched else
                    (
                        ("This run's record holds no cutoff (it was started before DD-330): an OpenMM run then was built "
                         f"at the cutoff it declared, or at 1.0 nm, here {changes[0][1]} nm. ")
                        if cutoff_inferred else
                        f"This run was built at a {changes[0][1]} nm cutoff. "
                    ) + (
                        f"To resume it, declare `protocol.advanced.cutoff_nm: {changes[0][1]}`, or start a fresh run to "
                        "use the new one."
                    )
                    if len(changes) == 1 and changes[0][0] == "openmm.nonbonded_cutoff_nm" else
                    "Use the exact same MD workflow YAML as the original run, or start a fresh run."
                ),
            )


def check_replica_layout_for_resume(replicas: int, workspace: Path) -> None:
    """
    DD-329: refuse a `--resume` whose replica layout differs from the run's.

    Each replica workspace holds its own record, so the per-replica check cannot
    see a switch between layouts: a one-replica resume finds no record in the
    workspace root of an N-replica run, and an N-replica resume finds none in
    `replica_01/` of a one-replica run, so either would quietly start a fresh run
    beside the old one. The refusal is for exactly that case, a layout with NO
    record while the other layout has one. A workspace that holds records of both
    layouts (a fresh run of one layout into a workspace that an earlier run of the
    other had used, which nothing prevents) is resumable under the layout that has
    its own record: refusing it would leave no replica count that works. A change
    of COUNT within the multi-replica layout is not refused either: replicas are
    independent runs (seeds are declared + k - 1), and each replica already present
    is checked against its own record.
    """

    from .md_replicas import replica_workspaces

    ledger_name = "md.ledger.csv"
    root_has_record = md_run_provenance_path(Path(workspace) / ledger_name).exists()
    # Where a multi-replica run would have written. Ask for a layout that is certainly
    # multi-replica rather than hardcoding the directory names.
    replica_dirs_with_record = [
        w for w in replica_workspaces(2, Path(workspace))
        if md_run_provenance_path(w / ledger_name).exists()
    ]
    if replicas == 1:
        if replica_dirs_with_record and not root_has_record:
            raise MDResumeError(
                "--resume: this workspace holds a multi-replica run, and this invocation declares one replica.",
                expected="replicas > 1, as the prior run recorded (its records are in "
                         + ", ".join(sorted(w.name for w in replica_dirs_with_record)) + ")",
                found="replicas = 1 (this invocation)",
                fix_suggestion="Declare the replica count the run was started with, or use a new workspace.",
            )
    elif root_has_record and not replica_dirs_with_record:
        raise MDResumeError(
            "--resume: this workspace holds a single-replica run, and this invocation declares "
            f"{replicas} replicas.",
            expected="replicas = 1, as the prior run recorded (its record is in the workspace itself)",
            found=f"replicas = {replicas} (this invocation)",
            fix_suggestion="Declare one replica, or use a new workspace.",
        )


def build_resume_point(ledger_path: Path, compound_id: str) -> Optional[ResumePoint]:
    """
    Reads `md_ledger.py`'s own real rows (never guessing from output-
    file existence) for `compound_id`'s last completed stage, and
    reconstructs a real `ResumePoint`. Returns `None` if no stage has
    completed yet for this compound (a fresh start, not an error) --
    including the case where the very first stage (EM, which produces
    no checkpoint at all -- confirmed real, `simulation_engine.py`) was
    itself interrupted, since a fresh EM-onwards restart is already the
    correct behavior there.

    DD-076: also reads `read_interrupted_stage` -- the one stage (if
    any) that started and was cut off: a `"running"` row with no later row
    (`dock2md` killed), or, DD-396, a `"failed"` row whose exit code is a
    signal (below -1: `mdrun` killed while `dock2md` lived). Populates
    `ResumePoint.interrupted_stage` so `SimulationEngine` attempts an
    `mdrun -cpi` continuation for that stage specifically, instead of
    restarting it from the prior stage's final state.
    """

    completed_by_compound = read_completed_compound_stages(ledger_path)
    completed_stages = frozenset(completed_by_compound.get(compound_id, set()))
    if not completed_stages:
        return None

    last = read_last_completed_state(ledger_path, compound_id)
    if last is None:
        return None
    _last_stage, coordinate_path, checkpoint_path = last

    return ResumePoint(
        completed_stages=completed_stages,
        authoritative_state=AuthoritativeState(
            coordinate_path=coordinate_path, checkpoint_path=checkpoint_path,
        ),
        interrupted_stage=read_interrupted_stage(ledger_path, compound_id),
    )
