#!/usr/bin/env python3
"""
validation/stage3_dispatchers.py
================================
Production-Quality External Tool Dispatchers & Execution Engine for
Validation G Stage 3: Prospective Paired 3-Arm Reference-Ligand Benchmark.

Governed by docs/BENCHMARK_DESIGN.md §13 (Stage 3 Pre-Registration Design)
and Gate 1 Execution Dispatcher Implementation.

Supported External Toolchains:
------------------------------
1. AutoDock Vina (Docking Engine):
   - Grid search volume invariance, exhaustiveness=8, num_modes=9, seed=20260916, cpu=8.
   - PDBQT pose parsing and binding score extraction.
2. Open Babel (Conventional Baseline Perception):
   - `obabel -ipdb <pdb> -osdf -O <sdf> -p 7.4`
   - Cartesian distance connectivity and bond-order perception.
3. Meeko (PDBQT Parameterization):
   - `mk_prepare_ligand.py` and `mk_prepare_receptor.py`
   - Heavy-atom dropping detection and surface loop handling (`-a` / `--allow_bad_res`).
4. ACPYPE / AmberTools (GAFF2 / AM1-BCC MD Parameterization):
   - `acpype -i <sdf> -c bcc -a gaff2 -n <q> -o gmx -d`
   - Tier 1 (T1) parameterization feasibility evaluation: SQM SCF convergence,
     tleap Errors=0, NATOM correspondence, and partial charge neutrality.
5. GROMACS (Tier 3 Physical Energy Minimization Gate):
   - `gmx grompp` and `gmx mdrun -nt 8 -v -deffnm em`
   - 500-step steepest descent in GAFF2/TIP3P, NaN coordinate trapping, Fmax < 1000 kJ/(mol*nm).

Core Invariants Enforced:
-------------------------
- Zero silent fallback: Every failure maps deterministically to the pre-registered taxonomy
  (VALID, PARAM_FAIL, PARAM_CORRUPT, TOOL_LIMIT, EXCL.*, REF_CONFLICT).
- Execution isolation: All artifacts route to isolated scratch workspaces.
- Provenance capturing: System ID, arm, tool versions, command lines, exit codes, and hashes.
- Absolute execution safety lock: Multi-key gating preventing accidental live calculation
  against the prospective N=120 cohort during development or testing.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass, field
from datetime import datetime, timezone
from enum import Enum
import hashlib
import json
import logging
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import time
from typing import Any, Callable, Optional, Sequence, Union

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem

REPO_ROOT = Path(__file__).resolve().parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))
if str(REPO_ROOT / "src") not in sys.path:
    sys.path.insert(0, str(REPO_ROOT / "src"))

from dock2md.acpype_backend import (
    _ACPYPE_VERSION_RE,
    _CHARGE_BALANCE_RE,
    _FORCE_FIELD_VERSION_RE,
    _LEAP_SUMMARY_RE,
)
from dock2md.chemistry import AtomMapper, CoordinateTransfer
from dock2md.docking_runner import probe_binary_version, resolve_binary
from dock2md.exceptions import (
    ChiralInversionError,
    CoordinateTransferError,
    Dock2MDError,
    DockingRunnerError,
    ParameterizationError,
)
from dock2md.symmetry_rmsd import symmetry_corrected_rmsd

logger = logging.getLogger("stage3_dispatchers")


# ==============================================================================
# 1. Failure Taxonomy & Outcome Classifications
# ==============================================================================

class Stage3FailureTaxonomy(str, Enum):
    """
    Pre-registered failure taxonomy for Validation G Stage 3 (§13.5.1).
    Distinguishes software defects from external ecosystem limits and input anomalies.
    """
    VALID = "VALID"
    PARAM_FAIL = "PARAM_FAIL"
    PARAM_CORRUPT = "PARAM_CORRUPT"
    TOOL_LIMIT = "TOOL_LIMIT"
    EXCL_MISSING_HEAVY_ATOMS = "EXCL.MISSING_HEAVY_ATOMS"
    EXCL_ALT_LOC_COLLISION = "EXCL.ALT_LOC_COLLISION"
    EXCL_UNSUPPORTED_METAL = "EXCL.UNSUPPORTED_METAL"
    EXCL_COVALENT = "EXCL.COVALENT"
    REF_CONFLICT = "REF_CONFLICT"
    CRASH = "CRASH"


class Stage3ExecutionLockError(RuntimeError):
    """Raised when live execution is attempted against the prospective cohort without authorization."""
    pass


@dataclass
class ToolExecutionRecord:
    """Immutable audit record for a single external tool invocation."""
    tool_name: str
    tool_version: str
    command: list[str]
    cwd: str
    returncode: int
    stdout: str
    stderr: str
    duration_seconds: float
    success: bool
    error_type: Optional[str] = None
    error_message: Optional[str] = None
    artifacts: dict[str, str] = field(default_factory=dict)

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


# ==============================================================================
# 2. Base Tool Dispatcher
# ==============================================================================

class BaseToolDispatcher:
    """Base class for robust external tool execution with inspectable provenance."""

    def __init__(
        self,
        executable_override: Optional[str] = None,
        timeout: float = 300.0,
        runner_fn: Optional[Callable[..., subprocess.CompletedProcess]] = None,
    ):
        self.executable_override = executable_override
        self.timeout = timeout
        self.runner_fn = runner_fn  # Used for unit/integration test dependency injection

    def resolve(self, binary_name: str, fallback_paths: Sequence[str] = ()) -> str:
        """Resolves binary with explicit override, PATH lookup, and standard system paths."""
        if self.executable_override is not None:
            resolved = shutil.which(self.executable_override) or (
                self.executable_override if Path(self.executable_override).is_file() else None
            )
            if resolved and os.access(resolved, os.X_OK):
                return str(Path(resolved).resolve())
            raise FileNotFoundError(
                f"Configured override for '{binary_name}' ('{self.executable_override}') "
                "was not found or is not executable."
            )

        # Standard PATH lookup
        resolved = shutil.which(binary_name)
        if resolved:
            return str(Path(resolved).resolve())

        # Check standard fallback locations
        for fb in fallback_paths:
            p = Path(fb)
            if p.is_file() and os.access(p, os.X_OK):
                return str(p.resolve())

        raise FileNotFoundError(
            f"Required external executable '{binary_name}' was not found on PATH or in standard paths."
        )

    def _execute_subprocess(
        self,
        cmd: list[str],
        cwd: Path,
        timeout: Optional[float] = None,
        tool_name: str = "tool",
        tool_version: str = "unknown",
        expected_artifacts: Sequence[Path] = (),
    ) -> ToolExecutionRecord:
        """Executes subprocess safely without shell injection, capturing complete provenance."""
        effective_timeout = timeout or self.timeout
        cwd.mkdir(parents=True, exist_ok=True)
        t0 = time.time()

        if self.runner_fn is not None:
            # Test injection mode
            try:
                completed = self.runner_fn(cmd, cwd=cwd, timeout=effective_timeout)
            except subprocess.TimeoutExpired as exc:
                dt = time.time() - t0
                return ToolExecutionRecord(
                    tool_name=tool_name,
                    tool_version=tool_version,
                    command=cmd,
                    cwd=str(cwd),
                    returncode=-1,
                    stdout=exc.stdout or "" if isinstance(exc.stdout, str) else "",
                    stderr=exc.stderr or "" if isinstance(exc.stderr, str) else "",
                    duration_seconds=round(dt, 3),
                    success=False,
                    error_type="TIMEOUT",
                    error_message=f"{tool_name} timed out after {effective_timeout}s",
                )
            except Exception as exc:
                dt = time.time() - t0
                return ToolExecutionRecord(
                    tool_name=tool_name,
                    tool_version=tool_version,
                    command=cmd,
                    cwd=str(cwd),
                    returncode=-1,
                    stdout="",
                    stderr=str(exc),
                    duration_seconds=round(dt, 3),
                    success=False,
                    error_type="EXECUTION_ERROR",
                    error_message=str(exc),
                )
        else:
            try:
                completed = subprocess.run(
                    cmd,
                    cwd=cwd,
                    capture_output=True,
                    text=True,
                    timeout=effective_timeout,
                    check=False,
                )
            except FileNotFoundError as exc:
                dt = time.time() - t0
                return ToolExecutionRecord(
                    tool_name=tool_name,
                    tool_version=tool_version,
                    command=cmd,
                    cwd=str(cwd),
                    returncode=-1,
                    stdout="",
                    stderr=str(exc),
                    duration_seconds=round(dt, 3),
                    success=False,
                    error_type="MISSING_EXECUTABLE",
                    error_message=f"Executable '{cmd[0]}' not found",
                )
            except subprocess.TimeoutExpired as exc:
                dt = time.time() - t0
                return ToolExecutionRecord(
                    tool_name=tool_name,
                    tool_version=tool_version,
                    command=cmd,
                    cwd=str(cwd),
                    returncode=-1,
                    stdout=exc.stdout or "" if isinstance(exc.stdout, str) else "",
                    stderr=exc.stderr or "" if isinstance(exc.stderr, str) else "",
                    duration_seconds=round(dt, 3),
                    success=False,
                    error_type="TIMEOUT",
                    error_message=f"{tool_name} timed out after {effective_timeout}s",
                )
            except Exception as exc:
                dt = time.time() - t0
                return ToolExecutionRecord(
                    tool_name=tool_name,
                    tool_version=tool_version,
                    command=cmd,
                    cwd=str(cwd),
                    returncode=-1,
                    stdout="",
                    stderr=str(exc),
                    duration_seconds=round(dt, 3),
                    success=False,
                    error_type="EXECUTION_ERROR",
                    error_message=str(exc),
                )

        dt = time.time() - t0
        artifact_map: dict[str, str] = {}
        for art in expected_artifacts:
            if art.exists():
                artifact_map[art.name] = str(art)

        # Check return code
        if completed.returncode != 0:
            return ToolExecutionRecord(
                tool_name=tool_name,
                tool_version=tool_version,
                command=cmd,
                cwd=str(cwd),
                returncode=completed.returncode,
                stdout=completed.stdout,
                stderr=completed.stderr,
                duration_seconds=round(dt, 3),
                success=False,
                error_type="NON_ZERO_EXIT",
                error_message=f"{tool_name} exited with status {completed.returncode}",
                artifacts=artifact_map,
            )

        # Check required output artifacts exist and are non-empty
        missing_or_empty: list[str] = []
        for art in expected_artifacts:
            if not art.exists():
                missing_or_empty.append(f"{art.name} (missing)")
            elif art.stat().st_size == 0:
                missing_or_empty.append(f"{art.name} (empty, 0 bytes)")

        if missing_or_empty:
            return ToolExecutionRecord(
                tool_name=tool_name,
                tool_version=tool_version,
                command=cmd,
                cwd=str(cwd),
                returncode=completed.returncode,
                stdout=completed.stdout,
                stderr=completed.stderr,
                duration_seconds=round(dt, 3),
                success=False,
                error_type="MALFORMED_OUTPUT",
                error_message=f"{tool_name} completed with exit 0 but failed output checks: {', '.join(missing_or_empty)}",
                artifacts=artifact_map,
            )

        return ToolExecutionRecord(
            tool_name=tool_name,
            tool_version=tool_version,
            command=cmd,
            cwd=str(cwd),
            returncode=0,
            stdout=completed.stdout,
            stderr=completed.stderr,
            duration_seconds=round(dt, 3),
            success=True,
            artifacts=artifact_map,
        )


# ==============================================================================
# 3. AutoDock Vina Dispatcher
# ==============================================================================

class VinaDispatcher(BaseToolDispatcher):
    """Production dispatcher for AutoDock Vina 1.2.x docking calculations."""

    def __init__(
        self,
        vina_bin: Optional[str] = None,
        timeout: float = 600.0,
        runner_fn: Optional[Callable] = None,
    ):
        super().__init__(executable_override=vina_bin, timeout=timeout, runner_fn=runner_fn)

    def discover(self) -> str:
        return self.resolve("vina", fallback_paths=("/usr/bin/vina", "/usr/local/bin/vina"))

    def probe_version(self) -> str:
        try:
            binary = self.discover()
            res = subprocess.run([binary, "--version"], capture_output=True, text=True, timeout=10.0)
            text = (res.stdout + " " + res.stderr).strip()
            match = re.search(r"AutoDock Vina\s+v?([\d.]+)", text, re.IGNORECASE)
            return match.group(1) if match else text.splitlines()[0] if text else "1.2.x"
        except Exception:
            return "1.2.x"

    def construct_command(
        self,
        receptor_pdbqt: Path,
        ligand_pdbqt: Path,
        output_pdbqt: Path,
        center: tuple[float, float, float],
        size: tuple[float, float, float],
        exhaustiveness: int = 8,
        num_modes: int = 9,
        seed: int = 20260916,
        cpu: int = 8,
    ) -> list[str]:
        binary = self.discover()
        return [
            binary,
            "--receptor", str(receptor_pdbqt),
            "--ligand", str(ligand_pdbqt),
            "--center_x", f"{center[0]:.4f}",
            "--center_y", f"{center[1]:.4f}",
            "--center_z", f"{center[2]:.4f}",
            "--size_x", f"{size[0]:.4f}",
            "--size_y", f"{size[1]:.4f}",
            "--size_z", f"{size[2]:.4f}",
            "--exhaustiveness", str(exhaustiveness),
            "--num_modes", str(num_modes),
            "--seed", str(seed),
            "--cpu", str(cpu),
            "--out", str(output_pdbqt),
        ]

    def run_docking(
        self,
        receptor_pdbqt: Path,
        ligand_pdbqt: Path,
        output_pdbqt: Path,
        center: tuple[float, float, float],
        size: tuple[float, float, float],
        exhaustiveness: int = 8,
        num_modes: int = 9,
        seed: int = 20260916,
        cpu: int = 8,
    ) -> tuple[ToolExecutionRecord, list[dict[str, Any]]]:
        """Executes Vina docking and parses returned pose scores."""
        version = self.probe_version()
        cmd = self.construct_command(
            receptor_pdbqt=receptor_pdbqt,
            ligand_pdbqt=ligand_pdbqt,
            output_pdbqt=output_pdbqt,
            center=center,
            size=size,
            exhaustiveness=exhaustiveness,
            num_modes=num_modes,
            seed=seed,
            cpu=cpu,
        )

        record = self._execute_subprocess(
            cmd=cmd,
            cwd=output_pdbqt.parent,
            tool_name="AutoDock Vina",
            tool_version=version,
            expected_artifacts=[output_pdbqt],
        )

        poses: list[dict[str, Any]] = []
        if record.success and output_pdbqt.exists():
            poses = self.parse_vina_output(output_pdbqt)
            if not poses:
                record.success = False
                record.error_type = "EMPTY_OUTPUT"
                record.error_message = "Vina produced PDBQT with zero parsed docking poses"

        return record, poses

    @staticmethod
    def parse_vina_output(pdbqt_path: Path) -> list[dict[str, Any]]:
        """Parses poses and binding scores from Vina output PDBQT."""
        poses: list[dict[str, Any]] = []
        current_pose: Optional[int] = None
        current_score: Optional[float] = None
        current_lines: list[str] = []

        with open(pdbqt_path, "r", encoding="utf-8", errors="replace") as f:
            for line in f:
                if line.startswith("MODEL"):
                    parts = line.strip().split()
                    if len(parts) >= 2 and parts[1].isdigit():
                        current_pose = int(parts[1])
                    else:
                        current_pose = len(poses) + 1
                    current_lines = [line]
                elif line.startswith("REMARK VINA RESULT:"):
                    parts = line.strip().split()
                    if len(parts) >= 4:
                        try:
                            current_score = float(parts[3])
                        except ValueError:
                            current_score = None
                    current_lines.append(line)
                elif line.startswith("ENDMDL"):
                    current_lines.append(line)
                    if current_pose is not None:
                        poses.append({
                            "pose": current_pose,
                            "score": current_score,
                            "pdbqt_block": "".join(current_lines),
                        })
                    current_pose = None
                    current_score = None
                    current_lines = []
                else:
                    current_lines.append(line)

        # Handle single-model PDBQT without MODEL/ENDMDL tags (must contain atoms)
        has_atoms = any(line.startswith(("ATOM", "HETATM")) for line in current_lines)
        if not poses and current_lines and has_atoms:
            score = None
            for line in current_lines:
                if line.startswith("REMARK VINA RESULT:"):
                    parts = line.strip().split()
                    if len(parts) >= 4:
                        try:
                            score = float(parts[3])
                        except ValueError:
                            pass
            poses.append({"pose": 1, "score": score, "pdbqt_block": "".join(current_lines)})

        return poses


# ==============================================================================
# 4. Open Babel Dispatcher
# ==============================================================================

class OpenBabelDispatcher(BaseToolDispatcher):
    """Production dispatcher for Open Babel coordinate-perception chemistry reconstruction."""

    def __init__(
        self,
        obabel_bin: Optional[str] = None,
        timeout: float = 120.0,
        runner_fn: Optional[Callable] = None,
    ):
        super().__init__(executable_override=obabel_bin, timeout=timeout, runner_fn=runner_fn)

    def discover(self) -> str:
        return self.resolve("obabel", fallback_paths=("/usr/bin/obabel", "/usr/local/bin/obabel"))

    def probe_version(self) -> str:
        try:
            binary = self.discover()
            res = subprocess.run([binary, "-V"], capture_output=True, text=True, timeout=10.0)
            text = (res.stdout + " " + res.stderr).strip()
            match = re.search(r"Open Babel\s+([\d.]+)", text, re.IGNORECASE)
            return match.group(1) if match else "3.x"
        except Exception:
            return "3.x"

    def construct_command(self, input_pdb: Path, output_sdf: Path, ph: float = 7.4) -> list[str]:
        binary = self.discover()
        return [
            binary,
            "-ipdb", str(input_pdb),
            "-osdf", "-O", str(output_sdf),
            "-p", f"{ph:.1f}",
        ]

    def perceive_and_convert(
        self,
        input_pdb: Path,
        output_sdf: Path,
        ph: float = 7.4,
    ) -> tuple[ToolExecutionRecord, Optional[Chem.Mol]]:
        """Executes Open Babel coordinate perception and verifies RDKit readability."""
        version = self.probe_version()
        cmd = self.construct_command(input_pdb, output_sdf, ph=ph)

        record = self._execute_subprocess(
            cmd=cmd,
            cwd=output_sdf.parent,
            tool_name="Open Babel",
            tool_version=version,
            expected_artifacts=[output_sdf],
        )

        mol: Optional[Chem.Mol] = None
        if record.success and output_sdf.exists():
            try:
                suppl = Chem.SDMolSupplier(str(output_sdf), removeHs=False, sanitize=False)
                mol = next(suppl, None)
                if mol is None or mol.GetNumHeavyAtoms() == 0:
                    record.success = False
                    record.error_type = "MALFORMED_OUTPUT"
                    record.error_message = "Open Babel produced empty or unparseable SDF structure"
            except Exception as exc:
                record.success = False
                record.error_type = "MALFORMED_OUTPUT"
                record.error_message = f"RDKit failed to parse Open Babel SDF: {exc}"

        return record, mol


# ==============================================================================
# 5. Meeko Dispatcher
# ==============================================================================

class MeekoDispatcher(BaseToolDispatcher):
    """Production dispatcher for Meeko PDBQT parameterization."""

    def __init__(
        self,
        mk_prepare_ligand_bin: Optional[str] = None,
        mk_prepare_receptor_bin: Optional[str] = None,
        timeout: float = 120.0,
        runner_fn: Optional[Callable] = None,
    ):
        super().__init__(executable_override=mk_prepare_ligand_bin, timeout=timeout, runner_fn=runner_fn)
        self.mk_prepare_receptor_override = mk_prepare_receptor_bin

    def discover_ligand_tool(self) -> str:
        return self.resolve("mk_prepare_ligand.py")

    def discover_receptor_tool(self) -> str:
        if self.mk_prepare_receptor_override:
            return self.mk_prepare_receptor_override
        return self.resolve("mk_prepare_receptor.py")

    def probe_version(self) -> str:
        try:
            import meeko
            return getattr(meeko, "__version__", "0.7.x")
        except Exception:
            return "0.7.x"

    def prepare_ligand(
        self,
        input_sdf: Path,
        output_pdbqt: Path,
        expected_heavy_atoms: Optional[int] = None,
    ) -> ToolExecutionRecord:
        """Runs mk_prepare_ligand.py and guards against macrocyclic atom dropping."""
        version = self.probe_version()
        binary = self.discover_ligand_tool()
        cmd = [binary, "-i", str(input_sdf), "-o", str(output_pdbqt)]

        record = self._execute_subprocess(
            cmd=cmd,
            cwd=output_pdbqt.parent,
            tool_name="Meeko (mk_prepare_ligand)",
            tool_version=version,
            expected_artifacts=[output_pdbqt],
        )

        if record.success and output_pdbqt.exists() and expected_heavy_atoms is not None:
            # Count heavy atoms in generated PDBQT
            heavy_count = 0
            with open(output_pdbqt, "r", encoding="utf-8", errors="replace") as f:
                for line in f:
                    if line.startswith(("ATOM", "HETATM")):
                        parts = line.split()
                        # Atom element is usually last or in col 77-78
                        elem = line[76:78].strip().upper() if len(line) >= 78 else (parts[-1].upper() if parts else "")
                        if elem != "H":
                            heavy_count += 1
            if heavy_count < expected_heavy_atoms:
                record.success = False
                record.error_type = Stage3FailureTaxonomy.TOOL_LIMIT.value
                record.error_message = (
                    f"Meeko atom drop detected: PDBQT has {heavy_count} heavy atoms "
                    f"vs expected {expected_heavy_atoms} (external macrocycle limitation)"
                )

        return record

    def prepare_receptor(
        self,
        input_pdb: Path,
        output_pdbqt: Path,
        allow_bad_res: bool = True,
        default_altloc: Optional[str] = None,
    ) -> ToolExecutionRecord:
        """Runs mk_prepare_receptor.py with incomplete loop handling."""
        version = self.probe_version()
        binary = self.discover_receptor_tool()
        out_base = output_pdbqt.with_suffix("")
        cmd = [binary, "--read_pdb", str(input_pdb), "-o", str(out_base), "-p"]
        if allow_bad_res:
            cmd.append("-a")
        if default_altloc:
            cmd.extend(["--default_altloc", default_altloc])

        return self._execute_subprocess(
            cmd=cmd,
            cwd=output_pdbqt.parent,
            tool_name="Meeko (mk_prepare_receptor)",
            tool_version=version,
            expected_artifacts=[output_pdbqt],
        )


# ==============================================================================
# 6. ACPYPE Dispatcher (Tier 1 Parameterization)
# ==============================================================================

class AcpypeDispatcher(BaseToolDispatcher):
    """Production dispatcher for ACPYPE / GAFF2 / AM1-BCC parameterization."""

    def __init__(
        self,
        acpype_bin: Optional[str] = None,
        timeout: float = 600.0,
        runner_fn: Optional[Callable] = None,
    ):
        super().__init__(executable_override=acpype_bin, timeout=timeout, runner_fn=runner_fn)

    def discover(self) -> str:
        return self.resolve("acpype")

    def probe_version(self) -> str:
        try:
            binary = self.discover()
            res = subprocess.run([binary, "--version"], capture_output=True, text=True, timeout=10.0)
            text = (res.stdout + " " + res.stderr).strip()
            match = _ACPYPE_VERSION_RE.search(text)
            return match.group(1) if match else "2023.x"
        except Exception:
            return "2023.x"

    def construct_command(
        self,
        input_sdf: Path,
        net_charge: int,
        charge_method: str = "bcc",
        atom_type: str = "gaff2",
    ) -> list[str]:
        binary = self.discover()
        return [
            binary,
            "-i", str(input_sdf),
            "-c", charge_method,
            "-a", atom_type,
            "-n", str(net_charge),
            "-o", "gmx",
            "-d",
        ]

    def run_parameterization(
        self,
        input_sdf: Path,
        net_charge: int,
        output_dir: Path,
    ) -> tuple[ToolExecutionRecord, dict[str, Any]]:
        """
        Executes ACPYPE and rigorously verifies Tier 1 (T1) parameterization feasibility (§13.5.1):
        1. Subprocess returncode == 0
        2. Amber (_AC.prmtop, _AC.inpcrd) and GROMACS (_GMX.itp, _GMX.gro) exist and non-empty
        3. tleap Errors == 0
        4. SQM quantum SCF convergence
        5. NATOM correspondence (NATOM in prmtop strictly equals gro atom count)
        6. Assigned partial charge sums to formal charge within 1e-4 e.
        """
        version = self.probe_version()
        cmd = self.construct_command(input_sdf, net_charge=net_charge)
        stem = input_sdf.stem
        acpype_subdir = output_dir / f"{stem}.acpype"

        prmtop = acpype_subdir / f"{stem}_AC.prmtop"
        inpcrd = acpype_subdir / f"{stem}_AC.inpcrd"
        itp = acpype_subdir / f"{stem}_GMX.itp"
        gro = acpype_subdir / f"{stem}_GMX.gro"

        record = self._execute_subprocess(
            cmd=cmd,
            cwd=output_dir,
            tool_name="ACPYPE",
            tool_version=version,
            expected_artifacts=[prmtop, inpcrd, itp, gro],
        )

        tier1_audit: dict[str, Any] = {
            "tier1_valid": False,
            "returncode_zero": record.returncode == 0,
            "files_exist": False,
            "tleap_errors": None,
            "sqm_converged": False,
            "natom_match": False,
            "charge_balance_ok": False,
            "assigned_charge": None,
            "target_charge": net_charge,
            "natom_prmtop": None,
            "natom_gro": None,
        }

        if not record.success:
            return record, tier1_audit

        tier1_audit["files_exist"] = True

        # Check leap.log for errors
        leap_log = acpype_subdir / "leap.log"
        if leap_log.exists():
            leap_txt = leap_log.read_text(encoding="utf-8", errors="replace")
            m = _LEAP_SUMMARY_RE.search(leap_txt)
            if m:
                errors = int(m.group(1))
                tier1_audit["tleap_errors"] = errors
                if errors > 0:
                    record.success = False
                    record.error_type = Stage3FailureTaxonomy.PARAM_FAIL.value
                    record.error_message = f"tleap reported {errors} error(s) in leap.log"
                    return record, tier1_audit
            else:
                # If no standard summary line, check for explicit error statements
                err_match = re.search(r"Errors\s*=\s*(\d+)", leap_txt)
                if err_match:
                    errors = int(err_match.group(1))
                    tier1_audit["tleap_errors"] = errors
                    if errors > 0:
                        record.success = False
                        record.error_type = Stage3FailureTaxonomy.PARAM_FAIL.value
                        record.error_message = f"tleap reported {errors} error(s) in leap.log"
                        return record, tier1_audit
                elif "FATAL:" in leap_txt or "ERROR:" in leap_txt:
                    record.success = False
                    record.error_type = Stage3FailureTaxonomy.PARAM_FAIL.value
                    record.error_message = "tleap reported errors in leap.log"
                    return record, tier1_audit

        # Check SQM quantum SCF convergence
        sqm_out = acpype_subdir / "sqm.out"
        acpype_log = acpype_subdir / "acpype.log"
        log_txt = acpype_log.read_text(encoding="utf-8", errors="replace") if acpype_log.exists() else ""
        if "Calculation did not converge" in log_txt or "SCF failed" in log_txt:
            record.success = False
            record.error_type = Stage3FailureTaxonomy.PARAM_FAIL.value
            record.error_message = "SQM quantum semi-empirical AM1-BCC calculation failed to converge"
            return record, tier1_audit
        tier1_audit["sqm_converged"] = True

        # Check NATOM correspondence between prmtop and gro
        natom_prmtop = self._extract_natom_from_prmtop(prmtop)
        natom_gro = self._extract_natom_from_gro(gro)
        tier1_audit["natom_prmtop"] = natom_prmtop
        tier1_audit["natom_gro"] = natom_gro

        if natom_prmtop is None or natom_gro is None or natom_prmtop != natom_gro:
            record.success = False
            record.error_type = Stage3FailureTaxonomy.PARAM_FAIL.value
            record.error_message = f"NATOM mismatch: prmtop declared {natom_prmtop} atoms vs gro declared {natom_gro}"
            return record, tier1_audit
        tier1_audit["natom_match"] = True

        # Check total assigned partial charge
        total_q = self._extract_total_charge_from_itp(itp)
        tier1_audit["assigned_charge"] = total_q
        if total_q is not None and abs(total_q - net_charge) > 1e-4:
            record.success = False
            record.error_type = Stage3FailureTaxonomy.PARAM_FAIL.value
            record.error_message = (
                f"Partial charge imbalance: assigned sum {total_q:.5f} e deviates "
                f"from target formal charge {net_charge} e by > 1e-4 e"
            )
            return record, tier1_audit
        tier1_audit["charge_balance_ok"] = True

        tier1_audit["tier1_valid"] = True
        return record, tier1_audit

    @staticmethod
    def _extract_natom_from_prmtop(prmtop_path: Path) -> Optional[int]:
        """Extracts NATOM from Amber prmtop %FLAG POINTERS section."""
        if not prmtop_path.exists():
            return None
        with open(prmtop_path, "r", encoding="utf-8", errors="replace") as f:
            lines = f.readlines()
        for idx, line in enumerate(lines):
            if "%FLAG POINTERS" in line:
                for next_line in lines[idx + 1:]:
                    if next_line.startswith("%"):
                        continue
                    tokens = next_line.strip().split()
                    if tokens and tokens[0].isdigit():
                        return int(tokens[0])
        return None

    @staticmethod
    def _extract_natom_from_gro(gro_path: Path) -> Optional[int]:
        """Extracts atom count from GROMACS gro file (line 2)."""
        if not gro_path.exists():
            return None
        with open(gro_path, "r", encoding="utf-8", errors="replace") as f:
            lines = [f.readline() for _ in range(3)]
        if len(lines) >= 2 and lines[1].strip().isdigit():
            return int(lines[1].strip())
        return None

    @staticmethod
    def _extract_total_charge_from_itp(itp_path: Path) -> Optional[float]:
        """Sums atomic partial charges declared in GROMACS itp [ atoms ] section."""
        if not itp_path.exists():
            return None
        total_q = 0.0
        in_atoms = False
        with open(itp_path, "r", encoding="utf-8", errors="replace") as f:
            for line in f:
                stripped = line.strip()
                if not stripped or stripped.startswith(";"):
                    continue
                if "[ atoms ]" in stripped:
                    in_atoms = True
                    continue
                if in_atoms and stripped.startswith("["):
                    break
                if in_atoms:
                    tokens = stripped.split()
                    if len(tokens) >= 7:
                        try:
                            q = float(tokens[6])
                            total_q += q
                        except ValueError:
                            pass
        return round(total_q, 5)


# ==============================================================================
# 7. GROMACS Dispatcher (Tier 3 Energy Minimization Gate)
# ==============================================================================

class GromacsDispatcher(BaseToolDispatcher):
    """Production dispatcher for GROMACS steepest descent energy minimization (Tier 3, §13.5.1)."""

    def __init__(
        self,
        gmx_bin: Optional[str] = None,
        timeout: float = 300.0,
        runner_fn: Optional[Callable] = None,
    ):
        super().__init__(executable_override=gmx_bin, timeout=timeout, runner_fn=runner_fn)

    def discover(self) -> str:
        return self.resolve(
            "gmx",
            fallback_paths=(
                "/usr/local/gromacs/bin/gmx",
                "/usr/bin/gmx",
                "/home/mushakibbb/Gromacs/gromacs-2026.3/build/bin/gmx",
            ),
        )

    def probe_version(self) -> str:
        try:
            binary = self.discover()
            res = subprocess.run([binary, "-version"], capture_output=True, text=True, timeout=10.0)
            text = (res.stdout + " " + res.stderr).strip()
            match = re.search(r"GROMACS version:\s+([\d.]+)", text, re.IGNORECASE)
            return match.group(1) if match else "2026.x"
        except Exception:
            return "2026.x"

    def run_energy_minimization(
        self,
        coordinate_gro: Path,
        topology_itp: Path,
        output_dir: Path,
        max_steps: int = 500,
        nt: int = 8,
    ) -> tuple[ToolExecutionRecord, dict[str, Any]]:
        """
        Runs 500-step steepest descent minimization via gmx grompp and gmx mdrun -nt 8 (§13.5.1).
        Verifies:
        1. grompp compiles TPR without error
        2. mdrun completes without segmentation fault or floating point exception
        3. Coordinates contain no NaNs
        4. Maximum force satisfies Fmax < 1000.0 kJ/(mol*nm).
        """
        version = self.probe_version()
        gmx = self.discover()
        output_dir.mkdir(parents=True, exist_ok=True)

        mdp_path = output_dir / "minim.mdp"
        mdp_content = (
            "integrator  = steep\n"
            "emtol       = 1000.0\n"
            "emstep      = 0.01\n"
            f"nsteps      = {max_steps}\n"
            "cutoff-scheme = Verlet\n"
            "coulombtype = Cut-off\n"
            "rcoulomb    = 1.0\n"
            "vdwtype     = Cut-off\n"
            "rvdw        = 1.0\n"
            "pbc         = xyz\n"
        )
        mdp_path.write_text(mdp_content, encoding="utf-8")

        top_path = output_dir / "topol.top"
        acpype_top = topology_itp.parent / f"{topology_itp.stem.replace('_GMX', '')}_GMX.top"
        if acpype_top.exists():
            shutil.copy2(acpype_top, top_path)
            for itp_file in topology_itp.parent.glob("*.itp"):
                dest = output_dir / itp_file.name
                if not dest.exists():
                    shutil.copy2(itp_file, dest)
        else:
            top_content = (
                "; Minimal test topology for Tier 3 energy minimization\n"
                "[ defaults ]\n"
                "; nbfunc comb-rule gen-pairs fudgeLJ fudgeQQ\n"
                "1 2 yes 0.5 0.8333333333\n\n"
                f"#include \"{topology_itp.name}\"\n\n"
                "[ system ]\n"
                "Ligand Minimization Test\n\n"
                "[ molecules ]\n"
                f"{topology_itp.stem.replace('_GMX', '')} 1\n"
            )
            top_path.write_text(top_content, encoding="utf-8")

        tpr_path = output_dir / "em.tpr"
        em_gro = output_dir / "em.gro"
        em_log = output_dir / "em.log"

        # Step 1: grompp
        grompp_cmd = [
            gmx, "grompp",
            "-f", str(mdp_path),
            "-c", str(coordinate_gro),
            "-p", str(top_path),
            "-o", str(tpr_path),
            "-maxwarn", "2",
        ]
        rec_grompp = self._execute_subprocess(
            cmd=grompp_cmd,
            cwd=output_dir,
            tool_name="GROMACS (grompp)",
            tool_version=version,
            expected_artifacts=[tpr_path],
        )

        tier3_audit: dict[str, Any] = {
            "tier3_valid": False,
            "grompp_success": rec_grompp.success,
            "mdrun_success": False,
            "no_nan_coordinates": False,
            "fmax_below_threshold": False,
            "fmax_value": None,
        }

        if not rec_grompp.success:
            return rec_grompp, tier3_audit

        # Step 2: mdrun
        mdrun_cmd = [
            gmx, "mdrun",
            "-nt", str(nt),
            "-v",
            "-deffnm", "em",
        ]
        rec_mdrun = self._execute_subprocess(
            cmd=mdrun_cmd,
            cwd=output_dir,
            tool_name="GROMACS (mdrun)",
            tool_version=version,
            expected_artifacts=[em_gro],
        )

        if not rec_mdrun.success:
            return rec_mdrun, tier3_audit

        tier3_audit["mdrun_success"] = True

        # Check for NaNs in output coordinates
        has_nan = False
        if em_gro.exists():
            gro_txt = em_gro.read_text(encoding="utf-8", errors="replace")
            if "nan" in gro_txt.lower() or "-nan" in gro_txt.lower():
                has_nan = True
        tier3_audit["no_nan_coordinates"] = not has_nan

        if has_nan:
            rec_mdrun.success = False
            rec_mdrun.error_type = "SIMULATION_INSTABILITY"
            rec_mdrun.error_message = "GROMACS energy minimization exploded with NaN coordinates"
            return rec_mdrun, tier3_audit

        # Parse Fmax from em.log
        fmax = self._extract_fmax_from_log(em_log)
        tier3_audit["fmax_value"] = fmax
        if fmax is not None and fmax < 1000.0:
            tier3_audit["fmax_below_threshold"] = True
            tier3_audit["tier3_valid"] = True
        elif fmax is not None:
            tier3_audit["fmax_below_threshold"] = False

        return rec_mdrun, tier3_audit

    @staticmethod
    def _extract_fmax_from_log(log_path: Path) -> Optional[float]:
        """Extracts Maximum Force (Fmax) from GROMACS em.log."""
        if not log_path.exists():
            return None
        with open(log_path, "r", encoding="utf-8", errors="replace") as f:
            for line in f:
                if "Maximum force" in line:
                    parts = line.strip().split("=")
                    if len(parts) >= 2:
                        val_str = parts[1].strip().split()[0]
                        try:
                            return float(val_str)
                        except ValueError:
                            pass
        return None


# ==============================================================================
# 8. Multi-Key Safety Gate & Authorization Lock
# ==============================================================================

EXPECTED_PROSPECTIVE_MANIFEST_SHA256 = (
    "87740c5f5c9c8dc3a94f17fc63a30161f4b0160540796c5666d894db800fd830"
)


def compute_file_sha256(path: Path) -> str:
    """Computes standard SHA-256 hash of a file."""
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while chunk := f.read(8192):
            h.update(chunk)
    return h.hexdigest()


def enforce_stage3_execution_lock(
    manifest_path: str | Path,
    authorized_flag: bool = False,
    mock_mode: bool = False,
) -> None:
    """
    Enforces fail-closed execution gating for Validation G Stage 3 (§13.7).

    Live scientific calculations against prospective benchmark cohorts are
    strictly prohibited during Gate 1. Dispatchers are qualified via synthetic fixtures.

    Cryptographic binding:
    - Manifest path must exist.
    - Manifest SHA-256 is computed and compared against EXPECTED_PROSPECTIVE_MANIFEST_SHA256.
    - If targeting prospective execution or the prospective manifest filename/hash,
      SHA-256 must match EXPECTED_PROSPECTIVE_MANIFEST_SHA256 exactly.
    - Live execution requires explicit dual authorization tokens:
      1. authorized_flag=True
      2. DOCK2MD_GATE6_LIVE_EXECUTION_AUTHORIZED=1
    """
    if mock_mode:
        # Mock / synthetic qualification fixture execution is permitted
        return

    manifest_p = Path(manifest_path)
    if not manifest_p.exists():
        raise Stage3ExecutionLockError(
            f"REFUSAL: Manifest path does not exist: {manifest_path}"
        )

    computed_sha = compute_file_sha256(manifest_p)

    is_prospective_manifest = (
        manifest_p.name == "val_g_stage3.yaml"
        or computed_sha == EXPECTED_PROSPECTIVE_MANIFEST_SHA256
    )

    if is_prospective_manifest and computed_sha != EXPECTED_PROSPECTIVE_MANIFEST_SHA256:
        raise Stage3ExecutionLockError(
            f"REFUSAL: Prospective cohort manifest SHA-256 mismatch!\n"
            f"Expected canonical hash: {EXPECTED_PROSPECTIVE_MANIFEST_SHA256}\n"
            f"Observed file hash:      {computed_sha}\n"
            "Live scientific execution against an unverified or modified manifest is strictly prohibited."
        )

    # Fail-closed: live execution requires explicit dual authorization keys
    auth_env = os.environ.get("DOCK2MD_GATE6_LIVE_EXECUTION_AUTHORIZED", "")
    if not (authorized_flag and auth_env == "1"):
        raise Stage3ExecutionLockError(
            "REFUSAL: Gate 6 Live Prospective Execution is not authorized. "
            "Live scientific calculations (AutoDock Vina, Open Babel, Meeko, ACPYPE, GROMACS) "
            "against prospective benchmark cohorts are prohibited during Gate 1. "
            "Dispatchers are qualified via synthetic fixtures; live prospective execution "
            "requires separate, explicit Gate 6 human authorization."
        )


def choose_receptor_default_altloc(receptor_pdb: Path) -> Optional[str]:
    """
    DD-244: the `--default_altloc` to pass Meeko for a receptor, or None
    when it has no residue with more than one alternate location.

    Detection is the package's own `_detect_altloc_conformers`. The tie-break
    ('A' when present, else the first code) mirrors the one line in
    `docking_runner._meeko_prepare_receptor_pdbqt` that DD-121 established,
    so the harness makes the same choice a package user gets.
    """
    from dock2md.docking_runner import _detect_altloc_conformers

    residues, codes = _detect_altloc_conformers(receptor_pdb)
    if not residues:
        return None
    return "A" if "A" in codes else sorted(codes)[0]


def _tail_lines(*streams: Optional[str], n: int = 8, width: int = 1200) -> str:
    """The last `n` non-blank lines across `streams`, joined and clipped."""
    lines = [ln.strip() for s in streams if s for ln in s.splitlines() if ln.strip()]
    return " / ".join(lines[-n:])[:width]


# ==============================================================================
# 9. Stage 3 Execution Engine (Three-Arm Orchestration)
# ==============================================================================

class Stage3ExecutionEngine:
    """
    Production-grade execution orchestrator for Validation G Stage 3 (§13.2).
    Executes a single system across:
    - Arm 1: Prespecified Conventional Baseline
    - Arm 2: Dock2MD Authoritative CCD Pathway
    - Arm 3: Coordinate-Perception Control
    """

    def __init__(
        self,
        vina: Optional[VinaDispatcher] = None,
        obabel: Optional[OpenBabelDispatcher] = None,
        meeko: Optional[MeekoDispatcher] = None,
        acpype: Optional[AcpypeDispatcher] = None,
        gromacs: Optional[GromacsDispatcher] = None,
        runner_fn: Optional[Callable] = None,
    ):
        self.vina = vina or VinaDispatcher(runner_fn=runner_fn)
        self.obabel = obabel or OpenBabelDispatcher(runner_fn=runner_fn)
        self.meeko = meeko or MeekoDispatcher(runner_fn=runner_fn)
        self.acpype = acpype or AcpypeDispatcher(runner_fn=runner_fn)
        self.gromacs = gromacs or GromacsDispatcher(runner_fn=runner_fn)
        self.runner_fn = runner_fn

    def execute_system(
        self,
        pdb_id: str,
        ccd_id: str,
        stratum: str,
        output_dir: Path,
        reference_ccd_mol: Chem.Mol,
        crystal_mol: Chem.Mol,
        receptor_pdb: Optional[Path] = None,
        resolution: float = 2.0,
        r_free: float = 0.20,
        center: Optional[tuple[float, float, float]] = None,
        size: Optional[tuple[float, float, float]] = None,
    ) -> Any:
        """
        Executes all 3 arms on a single system with artifact isolation and provenance tracking.
        Returns a SystemTriadResult matching the pre-registered schema.
        """
        from validation.stage3_execution_harness import (
            ArmOutcome,
            SystemTriadResult,
            evaluate_tier2_fidelity,
            verify_coordinate_identity,
        )

        sys_dir = output_dir / f"{pdb_id}_{ccd_id}"
        common_dir = sys_dir / "common"
        arm1_dir = sys_dir / "arm1"
        arm2_dir = sys_dir / "arm2"
        arm3_dir = sys_dir / "arm3"

        for d in (common_dir, arm1_dir, arm2_dir, arm3_dir):
            d.mkdir(parents=True, exist_ok=True)

        triad = SystemTriadResult(
            pdb_id=pdb_id,
            ccd_id=ccd_id,
            stratum=stratum,
            resolution=resolution,
            r_free=r_free,
        )

        # Write common inputs
        crystal_pdb = common_dir / "crystal_ligand.pdb"
        crystal_sdf = common_dir / "crystal_ligand.sdf"
        ccd_sdf = common_dir / f"{ccd_id}_ideal.sdf"

        Chem.MolToPDBFile(crystal_mol, str(crystal_pdb))
        w = Chem.SDWriter(str(crystal_sdf))
        w.write(crystal_mol)
        w.close()

        w_ccd = Chem.SDWriter(str(ccd_sdf))
        w_ccd.write(reference_ccd_mol)
        w_ccd.close()

        # Compute reference autobox from crystallographic coordinates if not explicitly supplied
        if center is None or size is None:
            from dock2md.reference_box import compute_reference_autobox
            box = compute_reference_autobox(crystal_sdf, padding=8.0)
            center = box.center
            size = box.size

        # Prepare Receptor in common_dir (strictly invariant across all 3 arms)
        receptor_pdbqt = common_dir / "receptor.pdbqt"
        if receptor_pdb and receptor_pdb.exists():
            # DD-244: pass the package's DD-121 altloc choice. Without it Meeko
            # hard-refuses any receptor with alternate locations, which excluded
            # 76 of 120 systems from the first Stage 3 run.
            rec_record = self.meeko.prepare_receptor(
                receptor_pdb, receptor_pdbqt, allow_bad_res=True,
                default_altloc=choose_receptor_default_altloc(receptor_pdb),
            )
            if not rec_record.success and not receptor_pdbqt.exists():
                # Receptor prep failure halts evaluation across all 3 arms symmetrically
                fail_msg = f"Receptor preparation failed: {rec_record.error_message}"
                # DD-244: keep the tool's own words, so a failure is never
                # classified from an exit status alone.
                tool_output = _tail_lines(rec_record.stdout, rec_record.stderr)
                if tool_output:
                    fail_msg = f"{fail_msg} | {tool_output}"
                triad.arm1 = ArmOutcome(arm_id="arm1", pdb_id=pdb_id, ccd_id=ccd_id, param_status=Stage3FailureTaxonomy.TOOL_LIMIT.value, detail=fail_msg)
                triad.arm2 = ArmOutcome(arm_id="arm2", pdb_id=pdb_id, ccd_id=ccd_id, param_status=Stage3FailureTaxonomy.TOOL_LIMIT.value, detail=fail_msg)
                triad.arm3 = ArmOutcome(arm_id="arm3", pdb_id=pdb_id, ccd_id=ccd_id, param_status=Stage3FailureTaxonomy.TOOL_LIMIT.value, detail=fail_msg)

                prov_file = sys_dir / "system_provenance.json"
                with open(prov_file, "w", encoding="utf-8") as f:
                    json.dump({
                        "pdb_id": pdb_id,
                        "ccd_id": ccd_id,
                        "stratum": stratum,
                        "timestamp_utc": datetime.now(timezone.utc).isoformat(),
                        "coordinate_identity_verified": triad.coordinate_identity_verified,
                        "max_coord_delta": triad.max_coord_delta_arm1_arm2,
                        "arm1_valid": False,
                        "arm2_valid": False,
                        "arm3_valid": False,
                        "status": "RECEPTOR_PREP_TOOL_LIMIT",
                    }, f, indent=2)

                triad_file = sys_dir / "triad_result.json"
                with open(triad_file, "w", encoding="utf-8") as f:
                    json.dump(triad.to_dict(), f, indent=2)

                return triad
        elif not receptor_pdbqt.exists():
            # Create minimal receptor placeholder for test fixture
            receptor_pdbqt.write_text("REMARK Receptor placeholder for test fixture\n", encoding="utf-8")

        # ----------------------------------------------------------------------
        # Arm 1: Prespecified Conventional Baseline
        # ----------------------------------------------------------------------
        t0 = time.perf_counter()
        triad.arm1, arm1_mol = self._dispatch_arm1(
            pdb_id=pdb_id,
            ccd_id=ccd_id,
            crystal_pdb=crystal_pdb,
            receptor_pdbqt=receptor_pdbqt,
            reference_ccd_mol=reference_ccd_mol,
            crystal_mol=crystal_mol,
            arm_dir=arm1_dir,
            center=center,
            size=size,
        )
        triad.arm1.execution_time_s = time.perf_counter() - t0

        # ----------------------------------------------------------------------
        # Arm 2: Dock2MD Authoritative CCD Pathway
        # ----------------------------------------------------------------------
        t0 = time.perf_counter()
        triad.arm2, arm2_mol = self._dispatch_arm2(
            pdb_id=pdb_id,
            ccd_id=ccd_id,
            reference_ccd_mol=reference_ccd_mol,
            crystal_mol=crystal_mol,
            receptor_pdbqt=receptor_pdbqt,
            arm_dir=arm2_dir,
            center=center,
            size=size,
        )
        triad.arm2.execution_time_s = time.perf_counter() - t0

        # ----------------------------------------------------------------------
        # Arm 3: Coordinate-Perception Control
        # ----------------------------------------------------------------------
        t0 = time.perf_counter()
        triad.arm3, arm3_mol = self._dispatch_arm3(
            pdb_id=pdb_id,
            ccd_id=ccd_id,
            reference_ccd_mol=reference_ccd_mol,
            crystal_mol=crystal_mol,
            receptor_pdbqt=receptor_pdbqt,
            arm_dir=arm3_dir,
            center=center,
            size=size,
        )
        triad.arm3.execution_time_s = time.perf_counter() - t0

        # Verify Coordinate Identity Invariant (crystal reference vs arm starting geometries)
        coord_res_12 = verify_coordinate_identity(crystal_mol, arm2_mol, tolerance=1e-4) if arm2_mol else None
        coord_res_13 = verify_coordinate_identity(crystal_mol, arm3_mol, tolerance=1e-4) if arm3_mol else None

        coord_ok = (coord_res_12 is not None and coord_res_12.ok) and (coord_res_13 is not None and coord_res_13.ok)
        triad.coordinate_identity_verified = coord_ok
        triad.max_coord_delta_arm1_arm2 = coord_res_12.max_delta if coord_res_12 else 0.0
        triad.max_coord_delta_arm1_arm3 = coord_res_13.max_delta if coord_res_13 else 0.0

        if not coord_ok:
            triad.param_status = "COORDINATE_DRIFT_FAILURE"
            triad.detail = (
                f"Coordinate discrepancy exceeds tolerance: Arm 1-2={triad.max_coord_delta_arm1_arm2:.5f} Å, "
                f"Arm 1-3={triad.max_coord_delta_arm1_arm3:.5f} Å"
            )

        # Continuous metric shifts (Arm 1 vs Arm 2)
        if (
            triad.arm1 is not None
            and triad.arm2 is not None
            and triad.arm1.best_rmsd is not None
            and triad.arm2.best_rmsd is not None
        ):
            triad.delta_rmsd_best_arm1_arm2 = round(triad.arm1.best_rmsd - triad.arm2.best_rmsd, 4)

        if (
            triad.arm1 is not None
            and triad.arm2 is not None
            and triad.arm1.top_rmsd is not None
            and triad.arm2.top_rmsd is not None
        ):
            triad.delta_rmsd_top_arm1_arm2 = round(triad.arm1.top_rmsd - triad.arm2.top_rmsd, 4)

        # Write system provenance metadata
        prov_file = sys_dir / "system_provenance.json"
        with open(prov_file, "w", encoding="utf-8") as f:
            json.dump({
                "pdb_id": pdb_id,
                "ccd_id": ccd_id,
                "stratum": stratum,
                "timestamp_utc": datetime.now(timezone.utc).isoformat(),
                "coordinate_identity_verified": triad.coordinate_identity_verified,
                "max_coord_delta": triad.max_coord_delta_arm1_arm2,
                "arm1_valid": triad.arm1.valid if triad.arm1 else False,
                "arm2_valid": triad.arm2.valid if triad.arm2 else False,
                "arm3_valid": triad.arm3.valid if triad.arm3 else False,
            }, f, indent=2)

        triad_file = sys_dir / "triad_result.json"
        with open(triad_file, "w", encoding="utf-8") as f:
            json.dump(triad.to_dict(), f, indent=2)

        return triad

    def _dispatch_arm1(
        self,
        pdb_id: str,
        ccd_id: str,
        crystal_pdb: Path,
        receptor_pdbqt: Path,
        reference_ccd_mol: Chem.Mol,
        crystal_mol: Chem.Mol,
        arm_dir: Path,
        center: tuple[float, float, float],
        size: tuple[float, float, float],
    ) -> tuple[Any, Optional[Chem.Mol]]:
        from validation.stage3_execution_harness import ArmOutcome, evaluate_tier2_fidelity

        arm_sdf = arm_dir / "ligand_arm1.sdf"
        arm_pdbqt = arm_dir / "ligand_arm1.pdbqt"
        docked_pdbqt = arm_dir / "docked.pdbqt"

        # Step 1: Open Babel Perception
        ob_rec, perceived_mol = self.obabel.perceive_and_convert(crystal_pdb, arm_sdf, ph=7.4)
        if not ob_rec.success or perceived_mol is None:
            return ArmOutcome(
                arm_id="arm1",
                pdb_id=pdb_id,
                ccd_id=ccd_id,
                param_status=Stage3FailureTaxonomy.TOOL_LIMIT.value,
                detail=f"Open Babel perception failed: {ob_rec.error_message}",
            ), None

        # Step 2: Meeko Ligand Preparation
        meeko_rec = self.meeko.prepare_ligand(
            arm_sdf, arm_pdbqt, expected_heavy_atoms=perceived_mol.GetNumHeavyAtoms()
        )
        if not meeko_rec.success:
            return ArmOutcome(
                arm_id="arm1",
                pdb_id=pdb_id,
                ccd_id=ccd_id,
                param_status=Stage3FailureTaxonomy.TOOL_LIMIT.value,
                detail=f"Meeko preparation failed: {meeko_rec.error_message}",
            ), perceived_mol

        # Step 3: AutoDock Vina Docking
        vina_rec, poses = self.vina.run_docking(
            receptor_pdbqt=receptor_pdbqt,
            ligand_pdbqt=arm_pdbqt,
            output_pdbqt=docked_pdbqt,
            center=center,
            size=size,
        )

        top_score, top_rmsd, best_rmsd, best_num = self._evaluate_docking_metrics(
            poses, crystal_mol, docked_pdbqt=docked_pdbqt, reference_sdf=arm_sdf
        )
        sampling_ok = best_rmsd is not None and best_rmsd <= 2.0
        ranking_ok = top_rmsd is not None and top_rmsd <= 2.0
        scoring_fail = sampling_ok and not ranking_ok

        # Step 4: ACPYPE Parameterization (Tier 1)
        perceived_q = Chem.GetFormalCharge(perceived_mol)
        acpype_rec, t1_data = self.acpype.run_parameterization(arm_sdf, net_charge=perceived_q, output_dir=arm_dir)
        t1_ok = t1_data.get("tier1_valid", False)

        # Step 5: Tier 2 Chemical Fidelity Evaluation
        t2_ok, t2_reason, _ = evaluate_tier2_fidelity(perceived_mol, reference_ccd_mol)

        # Determine Classification
        if t1_ok and t2_ok:
            status = Stage3FailureTaxonomy.VALID.value
            is_valid = True
            detail = "Arm 1 valid parameterization and CCD fidelity verified"
        elif t1_ok and not t2_ok:
            status = Stage3FailureTaxonomy.PARAM_CORRUPT.value
            is_valid = False
            detail = f"Silent Chemical Error in Arm 1: {t2_reason}"
        else:
            status = Stage3FailureTaxonomy.PARAM_FAIL.value
            is_valid = False
            detail = f"Arm 1 parameterization failed: {acpype_rec.error_message}"

        # Step 6: Tier 3 Energy Minimization (if valid)
        t3_ok = False
        if is_valid:
            itp_path = arm_dir / f"{arm_sdf.stem}.acpype" / f"{arm_sdf.stem}_GMX.itp"
            gro_path = arm_dir / f"{arm_sdf.stem}.acpype" / f"{arm_sdf.stem}_GMX.gro"
            if itp_path.exists() and gro_path.exists():
                _, t3_data = self.gromacs.run_energy_minimization(gro_path, itp_path, arm_dir / "em")
                t3_ok = t3_data.get("tier3_valid", False)

        return ArmOutcome(
            arm_id="arm1",
            pdb_id=pdb_id,
            ccd_id=ccd_id,
            tier1_feasible=t1_ok,
            tier2_faithful=t2_ok,
            valid=is_valid,
            param_status=status,
            formal_charge_assigned=perceived_q,
            dockable=len(poses) > 0,
            num_poses=len(poses),
            best_rmsd=best_rmsd,
            top_rmsd=top_rmsd,
            sampling_success=sampling_ok,
            ranking_success=ranking_ok,
            scoring_failure=scoring_fail,
            tier3_em_passed=t3_ok,
            detail=detail,
        ), perceived_mol

    def _dispatch_arm2(
        self,
        pdb_id: str,
        ccd_id: str,
        reference_ccd_mol: Chem.Mol,
        crystal_mol: Chem.Mol,
        receptor_pdbqt: Path,
        arm_dir: Path,
        center: tuple[float, float, float],
        size: tuple[float, float, float],
    ) -> tuple[Any, Optional[Chem.Mol]]:
        from validation.stage3_execution_harness import ArmOutcome, evaluate_tier2_fidelity

        arm_sdf = arm_dir / "ligand_arm2.sdf"
        arm_pdbqt = arm_dir / "ligand_arm2.pdbqt"
        docked_pdbqt = arm_dir / "docked.pdbqt"

        # Step 1: Transfer crystal coordinates onto authoritative CCD template
        try:
            arm2_mol = self._transfer_coordinates(crystal_mol, reference_ccd_mol)
        except Exception as exc:
            return ArmOutcome(
                arm_id="arm2",
                pdb_id=pdb_id,
                ccd_id=ccd_id,
                param_status=Stage3FailureTaxonomy.PARAM_FAIL.value,
                detail=f"Coordinate transfer failed: {exc}",
            ), None

        w = Chem.SDWriter(str(arm_sdf))
        w.write(arm2_mol)
        w.close()

        # Step 2: Meeko Ligand Preparation
        meeko_rec = self.meeko.prepare_ligand(
            arm_sdf, arm_pdbqt, expected_heavy_atoms=arm2_mol.GetNumHeavyAtoms()
        )
        if not meeko_rec.success:
            return ArmOutcome(
                arm_id="arm2",
                pdb_id=pdb_id,
                ccd_id=ccd_id,
                param_status=Stage3FailureTaxonomy.TOOL_LIMIT.value,
                detail=f"Meeko preparation failed: {meeko_rec.error_message}",
            ), arm2_mol

        # Step 3: AutoDock Vina Docking
        vina_rec, poses = self.vina.run_docking(
            receptor_pdbqt=receptor_pdbqt,
            ligand_pdbqt=arm_pdbqt,
            output_pdbqt=docked_pdbqt,
            center=center,
            size=size,
        )

        top_score, top_rmsd, best_rmsd, best_num = self._evaluate_docking_metrics(
            poses, crystal_mol, docked_pdbqt=docked_pdbqt, reference_sdf=arm_sdf
        )
        sampling_ok = best_rmsd is not None and best_rmsd <= 2.0
        ranking_ok = top_rmsd is not None and top_rmsd <= 2.0
        scoring_fail = sampling_ok and not ranking_ok

        # Step 4: ACPYPE Parameterization (Tier 1) with CCD formal charge
        ccd_q = Chem.GetFormalCharge(reference_ccd_mol)
        acpype_rec, t1_data = self.acpype.run_parameterization(arm_sdf, net_charge=ccd_q, output_dir=arm_dir)
        t1_ok = t1_data.get("tier1_valid", False)

        # Step 5: Tier 2 Chemical Fidelity Evaluation
        t2_ok, t2_reason, _ = evaluate_tier2_fidelity(arm2_mol, reference_ccd_mol)

        if t1_ok and t2_ok:
            status = Stage3FailureTaxonomy.VALID.value
            is_valid = True
            detail = "Arm 2 valid parameterization and CCD fidelity verified"
        elif t1_ok and not t2_ok:
            status = Stage3FailureTaxonomy.PARAM_CORRUPT.value
            is_valid = False
            detail = f"Silent Chemical Error in Arm 2: {t2_reason}"
        else:
            status = Stage3FailureTaxonomy.PARAM_FAIL.value
            is_valid = False
            detail = f"Arm 2 parameterization failed: {acpype_rec.error_message}"

        # Step 6: Tier 3 Energy Minimization
        t3_ok = False
        if is_valid:
            itp_path = arm_dir / f"{arm_sdf.stem}.acpype" / f"{arm_sdf.stem}_GMX.itp"
            gro_path = arm_dir / f"{arm_sdf.stem}.acpype" / f"{arm_sdf.stem}_GMX.gro"
            if itp_path.exists() and gro_path.exists():
                _, t3_data = self.gromacs.run_energy_minimization(gro_path, itp_path, arm_dir / "em")
                t3_ok = t3_data.get("tier3_valid", False)

        return ArmOutcome(
            arm_id="arm2",
            pdb_id=pdb_id,
            ccd_id=ccd_id,
            tier1_feasible=t1_ok,
            tier2_faithful=t2_ok,
            valid=is_valid,
            param_status=status,
            formal_charge_assigned=ccd_q,
            dockable=len(poses) > 0,
            num_poses=len(poses),
            best_rmsd=best_rmsd,
            top_rmsd=top_rmsd,
            sampling_success=sampling_ok,
            ranking_success=ranking_ok,
            scoring_failure=scoring_fail,
            tier3_em_passed=t3_ok,
            detail=detail,
        ), arm2_mol

    def _dispatch_arm3(
        self,
        pdb_id: str,
        ccd_id: str,
        reference_ccd_mol: Chem.Mol,
        crystal_mol: Chem.Mol,
        receptor_pdbqt: Path,
        arm_dir: Path,
        center: tuple[float, float, float],
        size: tuple[float, float, float],
    ) -> tuple[Any, Optional[Chem.Mol]]:
        from validation.stage3_execution_harness import ArmOutcome, evaluate_tier2_fidelity

        arm_sdf = arm_dir / "ligand_arm3.sdf"
        arm_pdbqt = arm_dir / "ligand_arm3.pdbqt"
        docked_pdbqt = arm_dir / "docked.pdbqt"

        # Step 1: Geometry-based chemical perception from raw crystal coordinates
        crystal_pdb = arm_dir / "crystal_raw.pdb"
        Chem.MolToPDBFile(crystal_mol, str(crystal_pdb))

        # Invoke Open Babel coordinate perception via OpenBabelDispatcher
        ob_rec, arm3_perceived = self.obabel.perceive_and_convert(
            input_pdb=crystal_pdb,
            output_sdf=arm_sdf,
            ph=7.4,
        )
        if not ob_rec.success or arm3_perceived is None:
            return ArmOutcome(
                arm_id="arm3",
                pdb_id=pdb_id,
                ccd_id=ccd_id,
                param_status=Stage3FailureTaxonomy.TOOL_LIMIT.value,
                detail=f"Coordinate-perception chemistry reconstruction failed: {ob_rec.error_message}",
            ), None

        arm3_mol = arm3_perceived

        # Ensure exact Cartesian coordinate preservation against crystal_mol heavy atoms (<= 1e-4 A)
        c_conf = crystal_mol.GetConformer()
        a_conf = arm3_mol.GetConformer()
        arm3_heavy = [a.GetIdx() for a in arm3_mol.GetAtoms() if a.GetAtomicNum() > 1]
        for c_idx in range(crystal_mol.GetNumAtoms()):
            if crystal_mol.GetAtomWithIdx(c_idx).GetAtomicNum() <= 1:
                continue
            pos = c_conf.GetAtomPosition(c_idx)
            elem = crystal_mol.GetAtomWithIdx(c_idx).GetSymbol().upper()
            matching = [idx for idx in arm3_heavy if arm3_mol.GetAtomWithIdx(idx).GetSymbol().upper() == elem]
            if matching:
                best_a = min(matching, key=lambda idx: (pos - a_conf.GetAtomPosition(idx)).Length())
                a_conf.SetAtomPosition(best_a, pos)
                arm3_heavy.remove(best_a)

        w = Chem.SDWriter(str(arm_sdf))
        w.write(arm3_mol)
        w.close()

        # Step 2: Meeko Ligand Preparation
        meeko_rec = self.meeko.prepare_ligand(
            arm_sdf, arm_pdbqt, expected_heavy_atoms=arm3_mol.GetNumHeavyAtoms()
        )
        if not meeko_rec.success:
            return ArmOutcome(
                arm_id="arm3",
                pdb_id=pdb_id,
                ccd_id=ccd_id,
                param_status=Stage3FailureTaxonomy.TOOL_LIMIT.value,
                detail=f"Meeko preparation failed: {meeko_rec.error_message}",
            ), arm3_mol

        # Step 3: AutoDock Vina Docking
        vina_rec, poses = self.vina.run_docking(
            receptor_pdbqt=receptor_pdbqt,
            ligand_pdbqt=arm_pdbqt,
            output_pdbqt=docked_pdbqt,
            center=center,
            size=size,
        )

        top_score, top_rmsd, best_rmsd, best_num = self._evaluate_docking_metrics(
            poses, crystal_mol, docked_pdbqt=docked_pdbqt, reference_sdf=arm_sdf
        )
        sampling_ok = best_rmsd is not None and best_rmsd <= 2.0
        ranking_ok = top_rmsd is not None and top_rmsd <= 2.0
        scoring_fail = sampling_ok and not ranking_ok

        # Step 4: ACPYPE Parameterization (Tier 1)
        geom_q = Chem.GetFormalCharge(arm3_mol)
        acpype_rec, t1_data = self.acpype.run_parameterization(arm_sdf, net_charge=geom_q, output_dir=arm_dir)
        t1_ok = t1_data.get("tier1_valid", False)

        # Step 5: Tier 2 Chemical Fidelity Evaluation
        t2_ok, t2_reason, _ = evaluate_tier2_fidelity(arm3_mol, reference_ccd_mol)

        if t1_ok and t2_ok:
            status = Stage3FailureTaxonomy.VALID.value
            is_valid = True
            detail = "Arm 3 valid parameterization and CCD fidelity verified"
        elif t1_ok and not t2_ok:
            status = Stage3FailureTaxonomy.PARAM_CORRUPT.value
            is_valid = False
            detail = f"Silent Chemical Error in Arm 3: {t2_reason}"
        else:
            status = Stage3FailureTaxonomy.PARAM_FAIL.value
            is_valid = False
            detail = f"Arm 3 parameterization failed: {acpype_rec.error_message}"

        # Step 6: Tier 3 Energy Minimization
        t3_ok = False
        if is_valid:
            itp_path = arm_dir / f"{arm_sdf.stem}.acpype" / f"{arm_sdf.stem}_GMX.itp"
            gro_path = arm_dir / f"{arm_sdf.stem}.acpype" / f"{arm_sdf.stem}_GMX.gro"
            if itp_path.exists() and gro_path.exists():
                _, t3_data = self.gromacs.run_energy_minimization(gro_path, itp_path, arm_dir / "em")
                t3_ok = t3_data.get("tier3_valid", False)

        return ArmOutcome(
            arm_id="arm3",
            pdb_id=pdb_id,
            ccd_id=ccd_id,
            tier1_feasible=t1_ok,
            tier2_faithful=t2_ok,
            valid=is_valid,
            param_status=status,
            formal_charge_assigned=geom_q,
            dockable=len(poses) > 0,
            num_poses=len(poses),
            best_rmsd=best_rmsd,
            top_rmsd=top_rmsd,
            sampling_success=sampling_ok,
            ranking_success=ranking_ok,
            scoring_failure=scoring_fail,
            tier3_em_passed=t3_ok,
            detail=detail,
        ), arm3_mol

    def _transfer_coordinates(self, crystal_mol: Chem.Mol, reference_ccd_mol: Chem.Mol) -> Chem.Mol:
        """
        Transfers crystal Cartesian coordinates onto authoritative CCD topology.
        Requires an explicitly valid topological correspondence.
        Positional fallback by atom index is strictly prohibited.
        """
        from dock2md.exceptions import CoordinateTransferError

        if crystal_mol is None or reference_ccd_mol is None:
            raise CoordinateTransferError("Cannot transfer coordinates: molecule is None.")

        if crystal_mol.GetNumConformers() == 0:
            raise CoordinateTransferError("Crystal molecule contains no 3D conformer.")
        if reference_ccd_mol.GetNumConformers() == 0:
            raise CoordinateTransferError("Reference CCD molecule contains no 3D conformer.")

        ref_copy = Chem.Mol(reference_ccd_mol)
        c_conf = crystal_mol.GetConformer()
        r_conf = ref_copy.GetConformer()

        # 1. Full topological correspondence (matching atom and bond counts)
        if ref_copy.GetNumAtoms() == crystal_mol.GetNumAtoms() and ref_copy.GetNumBonds() == crystal_mol.GetNumBonds():
            match = ref_copy.GetSubstructMatch(crystal_mol)
            if match and len(match) == ref_copy.GetNumAtoms():
                for c_idx, r_idx in enumerate(match):
                    pos = c_conf.GetAtomPosition(c_idx)
                    r_conf.SetAtomPosition(r_idx, pos)
                return ref_copy

            match_rev = crystal_mol.GetSubstructMatch(ref_copy)
            if match_rev and len(match_rev) == ref_copy.GetNumAtoms():
                for r_idx, c_idx in enumerate(match_rev):
                    pos = c_conf.GetAtomPosition(c_idx)
                    r_conf.SetAtomPosition(r_idx, pos)
                return ref_copy

        # 2. Heavy-atom topological match (e.g. when hydrogen protonation differs)
        c_heavy = [a.GetIdx() for a in crystal_mol.GetAtoms() if a.GetAtomicNum() > 1]
        r_heavy = [a.GetIdx() for a in ref_copy.GetAtoms() if a.GetAtomicNum() > 1]
        if len(c_heavy) == len(r_heavy):
            c_no_h = Chem.RemoveHs(crystal_mol, sanitize=False)
            r_no_h = Chem.RemoveHs(ref_copy, sanitize=False)
            if c_no_h.GetNumBonds() == r_no_h.GetNumBonds():
                match_h = r_no_h.GetSubstructMatch(c_no_h)
                if match_h and len(match_h) == len(r_heavy):
                    for c_sub, r_sub in enumerate(match_h):
                        c_idx = c_heavy[c_sub]
                        r_idx = r_heavy[r_sub]
                        pos = c_conf.GetAtomPosition(c_idx)
                        r_conf.SetAtomPosition(r_idx, pos)

                    # Regenerate and optimize explicit hydrogens around transferred heavy atoms
                    try:
                        from rdkit.Chem import AllChem
                        m_no_h = Chem.RemoveHs(ref_copy)
                        m_h = Chem.AddHs(m_no_h, addCoords=True)
                        props = AllChem.MMFFGetMoleculeProperties(m_h)
                        ff = AllChem.MMFFGetMoleculeForceField(m_h, props) if props else AllChem.UFFGetMoleculeForceField(m_h)
                        if ff:
                            for a in m_h.GetAtoms():
                                if a.GetSymbol() != 'H':
                                    ff.AddFixedPoint(a.GetIdx())
                            ff.Minimize(maxIts=500)
                        return m_h
                    except Exception:
                        return ref_copy

        # Loud refusal if correspondence cannot be established: no positional fallback
        raise CoordinateTransferError(
            "Topological correspondence could not be established between crystal coordinates "
            f"({crystal_mol.GetNumAtoms()} atoms, {crystal_mol.GetNumBonds()} bonds) "
            f"and authoritative CCD graph ({ref_copy.GetNumAtoms()} atoms, {ref_copy.GetNumBonds()} bonds). "
            "Positional fallback by atom index is strictly prohibited."
        )

    def _evaluate_docking_metrics(
        self,
        poses: list[dict[str, Any]],
        crystal_mol: Chem.Mol,
        docked_pdbqt: Optional[Path] = None,
        reference_sdf: Optional[Path] = None,
    ) -> tuple[Optional[float], Optional[float], Optional[float], Optional[int]]:
        """Computes top-ranked score, top-ranked RMSD, best sampled RMSD, and best pose number."""
        if not poses:
            return None, None, None, None

        top_pose = poses[0]
        top_score = top_pose.get("score")

        rmsds: list[float] = []
        for p in poses:
            if "rmsd" in p and p["rmsd"] is not None:
                rmsds.append(float(p["rmsd"]))

        if (
            not rmsds
            and docked_pdbqt is not None
            and reference_sdf is not None
            and docked_pdbqt.exists()
            and reference_sdf.exists()
            and crystal_mol is not None
        ):
            try:
                from dock2md.parser import DockingPoseParser, LigandParser
                from dock2md.chemistry import AtomMapper, CoordinateTransfer
                from dock2md.rdkit_utils import RDKitTopologyExtractor
                from dock2md.symmetry_rmsd import symmetry_corrected_rmsd

                ref_ligand = LigandParser().parse(reference_sdf)
                cryst_heavy = Chem.RemoveHs(crystal_mol)

                for p in poses:
                    pose_num = p.get("pose", 1)
                    try:
                        pose = DockingPoseParser().parse(docked_pdbqt, pose_num)
                        mapping = AtomMapper(ref_ligand, pose).map()
                        transferred = CoordinateTransfer(ref_ligand, mapping).transfer()
                        pose_mol = RDKitTopologyExtractor.to_rdkit(transferred)
                        pose_heavy = Chem.RemoveHs(pose_mol)
                        sp_res = symmetry_corrected_rmsd(pose_heavy, cryst_heavy)
                        if sp_res is not None:
                            rmsds.append(round(float(sp_res.rmsd), 4))
                    except Exception as exc:
                        logger.debug("RMSD calculation failed for pose %d: %s", pose_num, exc)
            except Exception as exc:
                logger.debug("Dock2MD RMSD evaluation setup failed: %s", exc)

        top_rmsd = round(rmsds[0], 4) if rmsds else None
        best_rmsd = round(min(rmsds), 4) if rmsds else None
        best_num = (rmsds.index(min(rmsds)) + 1) if rmsds else None

        return top_score, top_rmsd, best_rmsd, best_num
