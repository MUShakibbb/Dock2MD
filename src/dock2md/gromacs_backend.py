"""
gromacs_backend.py

DD-079's GROMACS `PreparationBackend`/`SimulationBackend` conformers.
Per DD-079's own validation commitment ("every existing MD test must
pass UNCHANGED... proving zero behavior change"), these are additive,
thin adapters -- `PreparationEngine`/`SimulationEngine` themselves are
untouched, not renamed, not modified. No existing test needed to
change for this file to exist.
"""

from __future__ import annotations

import dataclasses
import functools
import hashlib
import importlib
import json
import logging
import os
import platform
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Callable, Optional

from . import __version__
from .execution_policy import GromacsExecutionPlan, GromacsExecutionPlanV2
from .force_field_policy import get_receptor_policy
from .md_ledger import MDLedgerWriter
from .md_residue_scope import (
    gromacs_top_dirs, load_residuetypes, locate_force_field_dir, refuse_unsupported_residues,
)
from .parameterization_backend import GromacsLigandTopology
from .preparation_engine import (
    PreparationEngine, PreparationProvenance, PreparedSystem, _resolve_gmx, gmx_version,
)
from .simulation_engine import ResumePoint, SimulationEngine, SimulationRun, SimulationRunV2

_log = logging.getLogger(__name__)

# DD-324: bumped when the record's shape or the fingerprint's inputs change, so a
# record written by another shape is never reused.
# DD-499: bumped to dd324-v2 for enriched version, parameterization, and input digest metadata.
_PREPARED_RECORD_SCHEMA = "dd324-v2"
_PREPARED_RECORD_NAME = "prepared.json"


def _sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


# The code that decides what a preparation produces. A record written by other code must
# not vouch for a system that this code would build differently, and `__version__` alone
# cannot say so (it is fixed across development commits, and only `--resume` checks it).
_PREPARATION_SOURCE_MODULES = (
    "preparation_engine", "solvation", "topology_merge", "force_field_policy", "receptor_gaps", "gromacs_backend",
)


@functools.lru_cache(maxsize=1)
def _preparation_source_digest() -> str:
    digest = hashlib.sha256()
    for name in _PREPARATION_SOURCE_MODULES:
        module = importlib.import_module(f"{__package__}.{name}")
        digest.update(name.encode("utf-8"))
        digest.update(Path(module.__file__).read_bytes())
    return digest.hexdigest()


def _file_digest_or_none(path: Optional[Path]) -> Optional[str]:
    return _sha256_file(path) if path is not None and Path(path).is_file() else None


def _ligand_file_digest_or_none(path: Optional[Path]) -> Optional[str]:
    """
    Digest of a ligand topology or coordinate file with ACPYPE's creation line left out.

    ACPYPE writes "<file> created by acpype (v: ...) on <date>" as the first line of every
    file, and the orchestrator re-parameterises the ligand on every invocation, so a digest
    of the raw bytes differs on each resume and defeats reuse (found on VAL-004: the itp and
    the coordinate file changed, nothing else did). Only that line is dropped; any change to
    the parameters or coordinates still changes the digest.
    """

    if path is None or not Path(path).is_file():
        return None
    digest = hashlib.sha256()
    for line in Path(path).read_bytes().splitlines(keepends=True):
        if b"created by acpype" not in line:
            digest.update(line)
    return digest.hexdigest()


def _prep_snapshot(workspace: Path) -> dict[str, tuple[int, int]]:
    """name -> (mtime_ns, size) of every file in the workspace, `gmx`'s `#backup#` files aside."""

    out: dict[str, tuple[int, int]] = {}
    for path in sorted(Path(workspace).rglob("*")):
        if path.is_file() and not path.name.startswith("#") and path.name != _PREPARED_RECORD_NAME:
            stat = path.stat()
            out[path.relative_to(workspace).as_posix()] = (stat.st_mtime_ns, stat.st_size)
    return out


def _ligand_parameterization_record(ligand_topology: Optional[Any]) -> Optional[dict[str, Any]]:
    """Structured ligand parameterizer and exporter metadata for `prepared.json` (DD-499)."""

    if ligand_topology is None:
        return None
    native = getattr(ligand_topology, "native_parameters", None)
    source = getattr(native, "source", None) if native is not None else None
    source_value = source.value if hasattr(source, "value") else (str(source) if source is not None else None)
    return {
        "backend_identity": getattr(native, "backend_identity", None) if native is not None else None,
        "backend_tool_version": getattr(native, "backend_tool_version", None) if native is not None else None,
        "force_field_family": getattr(native, "force_field_family", None) if native is not None else None,
        "force_field_version": getattr(native, "force_field_version", None) if native is not None else None,
        "charge_method": getattr(native, "charge_method", None) if native is not None else None,
        "atom_typing_method": getattr(native, "atom_typing_method", None) if native is not None else None,
        "source": source_value,
        "net_charge": getattr(native, "net_charge", None) if native is not None else None,
        "exporter_identity": getattr(ligand_topology, "exporter_identity", None),
        "exporter_tool_identity": getattr(ligand_topology, "exporter_tool_identity", None),
        "exporter_tool_version": getattr(ligand_topology, "exporter_tool_version", None),
    }


def _preparation_inputs_record(
    receptor_path: Path, ligand_topology: Optional[Any],
) -> dict[str, Any]:
    """Paths and SHA-256 digests of the preparation inputs consumed by `PreparationBackend`."""

    inputs: dict[str, Any] = {
        "receptor_path": str(receptor_path),
        "receptor_sha256": _file_digest_or_none(Path(receptor_path)),
    }
    if ligand_topology is not None:
        itp = Path(ligand_topology.itp_path)
        prm = itp.with_suffix(".prm")
        coord = Path(ligand_topology.coordinate_path)
        inputs["ligand_itp_path"] = str(itp)
        inputs["ligand_itp_sha256"] = _file_digest_or_none(itp)
        if prm.is_file():
            inputs["ligand_prm_path"] = str(prm)
            inputs["ligand_prm_sha256"] = _file_digest_or_none(prm)
        inputs["ligand_coord_path"] = str(coord)
        inputs["ligand_coord_sha256"] = _file_digest_or_none(coord)
    return inputs


def _atomic_write_json(path: Path, payload: dict) -> None:
    temp = path.with_name(path.name + ".tmp")
    # Insertion order is kept: `ions_added` is rendered in this order, and a sorted record made a
    # reused system read "1 CL, 0 NA" where the fresh preparation read "0 NA, 1 CL".
    temp.write_text(json.dumps(payload, indent=2, default=str) + "\n", encoding="utf-8")
    os.replace(temp, path)


def _pose_digest(docked_ligand_mol: Any) -> Optional[str]:
    """The docked pose's elements and coordinates, which the merged system is built from."""

    try:
        conformer = docked_ligand_mol.GetConformer()
        atoms = [
            (atom.GetSymbol(), *(round(float(c), 5) for c in conformer.GetAtomPosition(atom.GetIdx())))
            for atom in docked_ligand_mol.GetAtoms()
        ]
    except Exception:
        return None
    return hashlib.sha256(json.dumps(atoms).encode("utf-8")).hexdigest()


class GROMACSPreparationBackend:
    """
    Thin `PreparationBackend` (DD-079) conformer wrapping
    `PreparationEngine`, unchanged. `ligand_topology` is
    `GromacsLigandTopology` -- DD-079's own literal stub type, kept
    as-is here (not the neutral `NativeLigandParameters` the abstract
    Protocol names). Real reason, found empirically rather than assumed:
    `to_gromacs_topology()` is an instance method on the SAME
    `ParameterizationBackend` instance that performed parameterization
    (confirmed real in `md_run_orchestrator.py`: `backend.parameterize(...)`
    then `backend.to_gromacs_topology(native)` on that same object) --
    `CGenFFBackend`'s constructor has no defaults, so this conformer
    cannot reconstruct a throwaway instance to call it internally. The
    export step stays the caller's responsibility, exactly as it
    already works today; this is the same kind of small,
    conformer-specific type divergence `GROMACSSimulationBackend`
    already has for `plan` (see that class's own docstring).
    """

    backend_identity = "gromacs"

    def __init__(
        self, *, gmx_bin: Optional[str] = None, timeout: Optional[float] = None,
        ff_dir_overrides: Optional[dict[str, Path]] = None,
    ):
        self._engine = PreparationEngine(gmx_bin=gmx_bin, timeout=timeout, ff_dir_overrides=ff_dir_overrides)

    def prepare(
        self, receptor_path: Path, ligand_topology: GromacsLigandTopology,
        docked_ligand_mol: Any, workspace: Path, *,
        solvation_config: Optional[Any] = None,
        provenance_context: Optional[dict[str, Any]] = None,
    ) -> PreparedSystem:
        self._refuse_unsupported_residues(
            receptor_path, ligand_topology.native_parameters.force_field_family,
        )

        def parts() -> Optional[list]:
            pose = _pose_digest(docked_ligand_mol)
            if pose is None:
                return None
            itp = Path(ligand_topology.itp_path)
            prm = itp.with_suffix(".prm")
            return [
                "complex", _file_digest_or_none(receptor_path),
                # The merged topology includes the ligand files by the path it was given, so the
                # path is part of the identity as well as the content: a copied workspace must
                # not reuse a topology that still points into the original.
                str(itp), _ligand_file_digest_or_none(itp),
                str(prm) if prm.exists() else None, _ligand_file_digest_or_none(prm),
                _ligand_file_digest_or_none(ligand_topology.coordinate_path),
                ligand_topology.native_parameters.net_charge,
                ligand_topology.native_parameters.force_field_family, pose,
            ]

        return self._prepare_or_reuse(
            parts, Path(workspace), solvation_config, ligand_topology, Path(receptor_path),
            lambda: self._engine.prepare(
                receptor_path, ligand_topology, docked_ligand_mol, workspace, solvation_config=solvation_config,
            ),
            provenance_context=provenance_context,
        )

    def prepare_apo(
        self, receptor_path: Path, force_field_family: str, workspace: Path, *,
        solvation_config: Optional[Any] = None,
        provenance_context: Optional[dict[str, Any]] = None,
    ) -> PreparedSystem:
        self._refuse_unsupported_residues(receptor_path, force_field_family)
        return self._prepare_or_reuse(
            lambda: ["apo", _file_digest_or_none(receptor_path), force_field_family],
            Path(workspace), solvation_config, None, Path(receptor_path),
            lambda: self._engine.prepare_apo(
                receptor_path, force_field_family, workspace, solvation_config=solvation_config,
            ),
            provenance_context=provenance_context,
        )

    def _refuse_unsupported_residues(self, receptor_path: Path, force_field_family: str) -> None:
        """
        DD-471: refuse, by name, a receptor residue the force field in use has no building
        block for, before `pdb2gmx` runs (DNA, an iron-sulfur cluster, a lipid, a glycan,
        a modified residue). Lives here, not in `PreparationEngine`, which is unchanged.

        Only the typed refusal escapes. Anything that stops the check from knowing what
        `pdb2gmx` accepts (no `gmx`, no force field directory, an unreadable receptor)
        means no check: `pdb2gmx` still runs and decides, as it always did.
        """

        try:
            policy = get_receptor_policy(
                force_field_family,
                ff_dir_override=self._engine.ff_dir_overrides.get(force_field_family),
            )
            top_dirs = gromacs_top_dirs(_resolve_gmx(self._engine.gmx_bin))
            ff_dir = locate_force_field_dir(policy.pdb2gmx_ff_name, policy.ff_dir, top_dirs)
            if ff_dir is None:
                _log.debug("Residue scope check skipped: force field '%s' not found.", policy.pdb2gmx_ff_name)
                return
            residuetypes = load_residuetypes(ff_dir, top_dirs)
        except Exception as exc:  # noqa: BLE001 -- the check must never be the reason a run fails
            _log.debug("Residue scope check skipped: %s", exc)
            return
        try:
            refuse_unsupported_residues(Path(receptor_path), ff_dir, residuetypes)
        except OSError as exc:
            _log.debug("Residue scope check skipped (receptor unreadable): %s", exc)

    def _prepare_or_reuse(
        self, make_parts: Callable[[], Optional[list]], workspace: Path, solvation_config: Optional[Any],
        ligand_topology: Optional[GromacsLigandTopology], receptor_path: Path,
        run_engine: Callable[[], PreparedSystem],
        *,
        provenance_context: Optional[dict[str, Any]] = None,
    ) -> PreparedSystem:
        """
        DD-324 (campaign F-18): the prepared system of an earlier preparation of IDENTICAL
        inputs in this workspace, or a fresh one.

        `gmx genion` places the neutralising ion at a random water and Dock2MD passes it no
        seed, so two preparations of one input give two different `system_ions.gro`, and
        `md run --resume` repeats preparation: it replaced `prep/` under a finished
        trajectory. The stages carry their state in `.tpr` files, so the trajectory stayed
        valid and what was lost was provenance (the system on disk was no longer the one
        simulated). A system that already exists for these inputs is therefore the system
        and is reused, as DD-306 does for OpenMM. `PreparationEngine` itself is unchanged.

        Reuse needs three things to agree: the record's fingerprint of the inputs (receptor,
        ligand topology, its path and pose, force field, solvation, GROMACS version, dock2md's
        version and the source of the preparation modules), the record's
        schema, and the checksum of every file the engine wrote. (The merged topology includes the
        ligand `.itp` from outside the workspace by path; that file is covered by the fingerprint's
        digest of its content and its path, not by the record.) Anything else regenerates,
        which is what always happened. Reuse never raises.
        """

        record_path = workspace / _PREPARED_RECORD_NAME
        try:
            parts = make_parts()
            fingerprint = self._input_fingerprint(parts, solvation_config) if parts is not None else None
        except Exception as exc:  # a fingerprint that cannot be built means no reuse, never a failed run
            _log.debug("No prepared-system fingerprint (%s); preparing afresh.", exc)
            fingerprint = None

        if fingerprint is not None:
            reused = self._reuse_prepared_system(workspace, fingerprint, ligand_topology, receptor_path)
            if reused is not None:
                return reused
        # About to regenerate: an old record must not survive to vouch for half-written files.
        record_path.unlink(missing_ok=True)

        before = _prep_snapshot(workspace) if workspace.exists() else {}
        prepared = run_engine()
        if fingerprint is not None:
            try:
                self._write_prepared_record(
                    workspace, fingerprint, prepared, before,
                    receptor_path=receptor_path,
                    ligand_topology=ligand_topology,
                    provenance_context=provenance_context,
                )
            except Exception as exc:  # the system is good; only its reuse is lost
                _log.warning("Could not record the prepared system in %s (%s); a resume will prepare afresh.", workspace, exc)
        return prepared

    def _input_fingerprint(self, parts: list, solvation_config: Optional[Any]) -> str:
        engine = self._engine
        from .solvation import resolve_solvation_config

        resolved = solvation_config or resolve_solvation_config(None)
        payload = json.dumps(
            [
                _PREPARED_RECORD_SCHEMA, __version__, _preparation_source_digest(), parts, dataclasses.asdict(resolved) if dataclasses.is_dataclass(resolved) else str(resolved),
                {k: str(v) for k, v in sorted(engine.ff_dir_overrides.items())},
                gmx_version(_resolve_gmx(engine.gmx_bin), engine.timeout),
            ],
            sort_keys=True, default=str,
        )
        return hashlib.sha256(payload.encode("utf-8")).hexdigest()

    def _write_prepared_record(
        self, workspace: Path, fingerprint: str, prepared: PreparedSystem, before: dict[str, tuple[int, int]],
        *,
        receptor_path: Optional[Path] = None,
        ligand_topology: Optional[Any] = None,
        provenance_context: Optional[dict[str, Any]] = None,
    ) -> None:
        after = _prep_snapshot(workspace)
        written = sorted(name for name, stamp in after.items() if before.get(name) != stamp)
        provenance = prepared.provenance
        effective_receptor = receptor_path if receptor_path is not None else provenance.receptor_source_path
        effective_ligand = ligand_topology if ligand_topology is not None else provenance.ligand_topology
        payload: dict[str, Any] = {
            "schema": _PREPARED_RECORD_SCHEMA,
            "dock2md_version": __version__,
            "python_version": platform.python_version(),
            "created_at_utc": datetime.now(timezone.utc).isoformat(),
            "input_fingerprint": fingerprint,
            "topology": Path(prepared.topology_path).relative_to(workspace).as_posix(),
            "coordinates": Path(prepared.coordinate_path).relative_to(workspace).as_posix(),
            "force_field_family": prepared.force_field_family,
            "water_model": prepared.water_model,
            "declared_net_charge": prepared.declared_net_charge,
            "actual_net_charge": prepared.actual_net_charge,
            "receptor_force_field": provenance.receptor_force_field,
            "ions_added": dict(provenance.ions_added),
            "gmx_version": provenance.gmx_version,
            "resolved_solvation": provenance.resolved_solvation,
            "ligand_parameterization": _ligand_parameterization_record(effective_ligand),
            "inputs": _preparation_inputs_record(effective_receptor, effective_ligand),
            # Every file the engine wrote or rewrote, with its checksum. Files that were
            # already in the workspace and untouched (the orchestrator's own inputs) are
            # covered by the fingerprint instead.
            "files": {name: _sha256_file(workspace / name) for name in written},
        }
        if provenance_context:
            if provenance_context.get("source_inputs"):
                payload["source_inputs"] = provenance_context["source_inputs"]
            if provenance_context.get("command_line"):
                payload["command_line"] = provenance_context["command_line"]
        _atomic_write_json(workspace / _PREPARED_RECORD_NAME, payload)

    def _reuse_prepared_system(
        self, workspace: Path, fingerprint: str, ligand_topology: Optional[GromacsLigandTopology],
        receptor_path: Path,
    ) -> Optional[PreparedSystem]:
        record_path = workspace / _PREPARED_RECORD_NAME
        try:
            record = json.loads(record_path.read_text(encoding="utf-8"))
            if record.get("schema") != _PREPARED_RECORD_SCHEMA or record.get("input_fingerprint") != fingerprint:
                return None
            files = record["files"]
            if not files or any(
                not (workspace / name).is_file() or _sha256_file(workspace / name) != digest
                for name, digest in files.items()
            ):
                return None
            topology, coordinates = workspace / record["topology"], workspace / record["coordinates"]
            if not topology.is_file() or not coordinates.is_file():
                return None
            provenance = PreparationProvenance(
                ligand_topology=ligand_topology, receptor_source_path=receptor_path,
                receptor_force_field=record["receptor_force_field"], ions_added=dict(record["ions_added"]),
                gmx_version=record["gmx_version"], resolved_solvation=record["resolved_solvation"],
            )
            prepared = PreparedSystem(
                topology_path=topology, coordinate_path=coordinates,
                force_field_family=record["force_field_family"], water_model=record["water_model"],
                declared_net_charge=record["declared_net_charge"], actual_net_charge=record["actual_net_charge"],
                provenance=provenance,
            )
        except (OSError, ValueError, KeyError, TypeError):
            return None
        _log.info(
            "Reusing the prepared system in %s: an earlier preparation of identical inputs exists, and "
            "`gmx genion` places ions randomly, so rebuilding it would not reproduce it.", workspace,
        )
        return prepared


class GROMACSSimulationBackend:
    """
    Thin `SimulationBackend` (DD-079) conformer wrapping
    `SimulationEngine`, unchanged. `run_all_stages` narrows `plan` to
    `GromacsExecutionPlan` (not the neutral `ExecutionPlan` DD-079's own
    stub names) -- see `backend_protocols.py`'s module docstring for
    why this specific, small divergence from DD-079's literal text is
    necessary and not a redesign.
    """

    backend_identity = "gromacs"

    def __init__(
        self, *, gmx_bin: Optional[str] = None, timeout: Optional[float] = None,
        nt_override: Optional[int] = None, device_flags: tuple[str, ...] = (),
        minimization_device_flags: Optional[tuple[str, ...]] = None,
    ):
        self._engine = SimulationEngine(
            gmx_bin=gmx_bin, timeout=timeout, nt_override=nt_override, device_flags=device_flags,
            minimization_device_flags=minimization_device_flags,
        )

    def run_all_stages(
        self, prepared_system: PreparedSystem, plan: GromacsExecutionPlan,
        workspace: Path, *, compound_id: Optional[str] = None,
        ledger: Optional[MDLedgerWriter] = None,
        resume_from: Optional[ResumePoint] = None,
    ) -> SimulationRun:
        return self._engine.run_all_stages(
            prepared_system, plan, workspace,
            compound_id=compound_id, ledger=ledger, resume_from=resume_from,
        )

    def run_all_stages_v2(
        self, prepared_system: PreparedSystem, plan: GromacsExecutionPlanV2,
        workspace: Path, *, compound_id: Optional[str] = None,
        ledger: Optional[MDLedgerWriter] = None,
        resume_from: Optional[ResumePoint] = None,
    ) -> SimulationRunV2:
        return self._engine.run_all_stages_v2(
            prepared_system, plan, workspace,
            compound_id=compound_id, ledger=ledger, resume_from=resume_from,
        )
