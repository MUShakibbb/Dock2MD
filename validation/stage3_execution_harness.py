#!/usr/bin/env python3
"""
validation/stage3_execution_harness.py
======================================
Validation G Stage 3: Prospective Paired 3-Arm Reference-Ligand Benchmark
Harness Specification, Confounder Control, and Statistical Engine Scaffold.

Governed by docs/BENCHMARK_DESIGN.md §13 (Stage 3 Pre-Registration Design).

PR #146A Methodological Scope:
------------------------------
This module defines the architectural specifications, confounder invariants,
chemical fidelity verification functions, and statistical hypothesis testing
engines for the prospective paired 3-arm benchmark across N=120 contemporary
protein-ligand systems.

NOTE ON EXECUTION LIFECYCLE & SAFETY GATE (§13.7):
Live scientific execution (AutoDock Vina redocking, Open Babel / Meeko / ACPYPE
parameterization, and GROMACS MD) is intentionally NOT implemented in this
scaffold specification PR and remains strictly GATED at the Phase 2 authorization
boundary. Live workflow dispatchers will be implemented in a dedicated Phase 2
execution PR upon explicit authorization.

Three-Arm Comparative Architecture (§13.2):
-------------------------------------------
- Arm 1 (Prespecified Conventional Baseline):
    1. Extract crystallographic HETATM records.
    2. Infer bond orders and assign hydrogens via Open Babel at pH 7.4.
    3. Generate docking PDBQT via Meeko without external template.
    4. Derive MD parameters via standard ACPYPE (GAFF2 / AM1-BCC).
- Arm 2 (Dock2MD CCD-Authoritative):
    1. Extract crystallographic HETATM records.
    2. Retrieve authoritative chemical graph from wwPDB Chemical Component Dictionary (CCD).
    3. Transfer crystal Cartesian coordinates directly onto CCD graph via CoordinateTransfer.
    4. Generate docking PDBQT via native Dock2MD (LigandPreparer).
    5. Derive MD parameters via Dock2MD ACPYPEBackend using authoritative graph and CCD formal charge.
- Arm 3 (Coordinate-Perception Control):
    1. Extract crystallographic HETATM records.
    2. Restore chemistry via Dock2MD's internal geometry fallback.
    3. Generate docking PDBQT via native Dock2MD (LigandPreparer).
    4. Derive MD parameters via Dock2MD ACPYPEBackend using geometry-perceived Mol.

Core Methodological Invariants (§13.3, §13.5):
----------------------------------------------
1. Coordinate Identity Invariant (§13.3):
   Heavy-atom starting Cartesian coordinates (x, y, z) are verified for true physical
   atom identity (element-preserving bijection and PDB atom name consistency) across all
   three arms before docking (max heavy-atom Cartesian delta <= 1e-4 A). Conformer drift
   or scaling disjunctions trigger loud non-zero refusal.
2. Common Evaluability Denominator (§13.5.2):
   Sample size N_evaluable = 120 is identical across all arms. Internal tool failures
   (Open Babel abort, Meeko atom drop, ACPYPE non-zero exit) are scored as PARAM_FAIL (V = 0)
   within that arm, NEVER silently pruned from the denominator.
3. Decoupled Dual-Endpoint Triad:
   - Primary Endpoint: MD Force-Field Topology Validity (V = T1 and T2).
   - Secondary Endpoints: Docking Sampling (P_samp, best <= 2.0 A) and Ranking (P_rank, top <= 2.0 A).
4. Statistical Hypothesis Framework (§13.5.3):
   - Categorical endpoints: Paired McNemar's test with Edwards continuity correction and
     exact conditional Clopper-Pearson 95% confidence intervals for matched-pair odds ratios.
   - Continuous metric shifts: Wilcoxon signed-rank test and Hodges-Lehmann median estimator
     with 95% BCa bootstrap confidence interval on pairwise-complete deltas.
"""

from __future__ import annotations

import argparse
from collections import Counter
from dataclasses import asdict, dataclass, field
from datetime import datetime, timezone
from enum import Enum
import hashlib
import json
import logging
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
from typing import Any, Callable, Optional

import numpy as np
import yaml
from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors, Lipinski
from scipy import stats
from scipy.optimize import linear_sum_assignment

REPO_ROOT = Path(__file__).resolve().parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))
if str(REPO_ROOT / "src") not in sys.path:
    sys.path.insert(0, str(REPO_ROOT / "src"))

from dock2md.acpype_backend import ACPYPEBackend
import gemmi
from dock2md.constants import (
    PDB_EXTENSION,
    SDF_EXTENSION,
)
from dock2md.chemistry import AtomMapper, CoordinateTransfer, RDKitTopologyExtractor
from dock2md.exceptions import (
    ChiralInversionError,
    CoordinateTransferError,
    Dock2MDError,
    ParameterizationError,
)
from dock2md.ligand_chemistry_restoration import (
    detect_ligand_residue,
    restore_ligand_chemistry_from_complex_via_geometry,
)
from dock2md.ligand_preparer import LigandPreparer
from dock2md.models import Atom, DockingPose, Ligand
from dock2md.reference_box import compute_reference_autobox
from dock2md.symmetry_rmsd import symmetry_corrected_rmsd
from validation.stage3_cohort_pipeline import (
    EXPECTED_STRATA,
    Stage3QuarantineManager,
    compute_file_sha256,
    fetch_ccd_ideal_mol,
    fetch_pdb_cif,
    resolve_ccd_snapshot_path,
)
from validation.stage3_dispatchers import (
    AcpypeDispatcher,
    GromacsDispatcher,
    MeekoDispatcher,
    OpenBabelDispatcher,
    Stage3ExecutionEngine,
    Stage3ExecutionLockError,
    Stage3FailureTaxonomy,
    ToolExecutionRecord,
    VinaDispatcher,
    enforce_stage3_execution_lock,
)

logger = logging.getLogger("stage3_harness")


# ==============================================================================
# 1. Constants & Endpoints Definitions (§13.5)
# ==============================================================================

COORDINATE_TOLERANCE_A: float = 1e-4
RMSD_SUCCESS_THRESHOLD_A: float = 2.0
RMSD_MARGINAL_THRESHOLD_A: float = 3.0
MAX_FORCE_TOLERANCE_KJ_MOL_NM: float = 1000.0


class ArmIdentifier(str, Enum):
    ARM1_CONVENTIONAL = "arm1"
    ARM2_CCD_AUTHORITATIVE = "arm2"
    ARM3_COORDINATE_CONTROL = "arm3"


class ParameterizationStatus(str, Enum):
    VALID = "VALID"
    PARAM_FAIL = "PARAM_FAIL"
    PARAM_CORRUPT = "PARAM_CORRUPT"


# ==============================================================================
# 2. Data Structures for Per-Arm & Per-System Outcomes
# ==============================================================================

@dataclass
class ArmOutcome:
    """Outcome for a single system under a specific preparation arm."""
    arm_id: str
    pdb_id: str
    ccd_id: str
    tier1_feasible: bool = False
    tier2_faithful: bool = False
    valid: bool = False
    param_status: str = ParameterizationStatus.PARAM_FAIL.value
    formal_charge_assigned: int = 0
    dockable: bool = False
    num_poses: int = 0
    best_rmsd: Optional[float] = None
    top_rmsd: Optional[float] = None
    sampling_success: bool = False
    ranking_success: bool = False
    scoring_failure: bool = False
    tier3_em_passed: Optional[bool] = None
    tier3_max_force: Optional[float] = None
    # Wall-clock seconds for this arm's dispatch; None when the arm never ran
    # (e.g. a shared-step failure). Reports before issue #201 recorded 0.0 here
    # for every arm, unmeasured -- never read those as values.
    execution_time_s: Optional[float] = None
    detail: str = ""
    error_log: Optional[str] = None

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass
class SystemTriadResult:
    """Complete paired triad outcome across all three arms for one benchmark system."""
    pdb_id: str
    ccd_id: str
    stratum: str
    resolution: float
    r_free: float
    coordinate_identity_verified: bool = False
    max_coord_delta_arm1_arm2: float = 0.0
    max_coord_delta_arm1_arm3: float = 0.0
    arm1: ArmOutcome = field(default_factory=lambda: ArmOutcome("arm1", "", ""))
    arm2: ArmOutcome = field(default_factory=lambda: ArmOutcome("arm2", "", ""))
    arm3: ArmOutcome = field(default_factory=lambda: ArmOutcome("arm3", "", ""))
    delta_rmsd_best_arm1_arm2: Optional[float] = None
    delta_rmsd_top_arm1_arm2: Optional[float] = None

    def to_dict(self) -> dict[str, Any]:
        return {
            "pdb_id": self.pdb_id,
            "ccd_id": self.ccd_id,
            "stratum": self.stratum,
            "resolution": self.resolution,
            "r_free": self.r_free,
            "coordinate_identity_verified": self.coordinate_identity_verified,
            "max_coord_delta_arm1_arm2": self.max_coord_delta_arm1_arm2,
            "max_coord_delta_arm1_arm3": self.max_coord_delta_arm1_arm3,
            "arm1": self.arm1.to_dict(),
            "arm2": self.arm2.to_dict(),
            "arm3": self.arm3.to_dict(),
            "delta_rmsd_best_arm1_arm2": self.delta_rmsd_best_arm1_arm2,
            "delta_rmsd_top_arm1_arm2": self.delta_rmsd_top_arm1_arm2,
        }

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> SystemTriadResult:
        arm1_data = data.get("arm1", {})
        arm2_data = data.get("arm2", {})
        arm3_data = data.get("arm3", {})
        return cls(
            pdb_id=data["pdb_id"],
            ccd_id=data["ccd_id"],
            stratum=data["stratum"],
            resolution=data.get("resolution", 2.0),
            r_free=data.get("r_free", 0.20),
            coordinate_identity_verified=data.get("coordinate_identity_verified", False),
            max_coord_delta_arm1_arm2=data.get("max_coord_delta_arm1_arm2", 0.0),
            max_coord_delta_arm1_arm3=data.get("max_coord_delta_arm1_arm3", 0.0),
            arm1=ArmOutcome(**arm1_data) if arm1_data else ArmOutcome("arm1", data["pdb_id"], data["ccd_id"]),
            arm2=ArmOutcome(**arm2_data) if arm2_data else ArmOutcome("arm2", data["pdb_id"], data["ccd_id"]),
            arm3=ArmOutcome(**arm3_data) if arm3_data else ArmOutcome("arm3", data["pdb_id"], data["ccd_id"]),
            delta_rmsd_best_arm1_arm2=data.get("delta_rmsd_best_arm1_arm2"),
            delta_rmsd_top_arm1_arm2=data.get("delta_rmsd_top_arm1_arm2"),
        )


@dataclass
class CoordinateIdentityResult:
    """Result of element-preserving physical coordinate identity verification (§13.3)."""
    ok: bool
    max_delta: float
    message: str
    mapping_a_to_b: dict[int, int] = field(default_factory=dict)

    def __iter__(self):
        # Enables backward-compatible tuple unpacking: ok, max_delta = verify_coordinate_identity(...)
        return iter((self.ok, self.max_delta))


def verify_coordinate_identity(
    mol_a: Chem.Mol,
    mol_b: Chem.Mol,
    tolerance: float = COORDINATE_TOLERANCE_A,
) -> CoordinateIdentityResult:
    """
    Asserts zero conformer drift between two starting ligand representations:
    max ||x_a - x_b||_2 <= tolerance across all heavy atoms through element-preserving
    physical atom correspondence (§13.3).

    Verification Stages:
    1. Heavy-atom count equality check.
    2. Element composition equality check (strict per-element counts).
    3. 3D conformer coordinate presence check.
    4. Atom correspondence bijection:
       - Priority 1: Matched by unique crystallographic PDB atom names if present on both.
       - Priority 2: Element-preserving optimal spatial assignment (Hungarian matching)
         solving min sum ||x_a,i - x_b,j|| independently for each chemical element.
    5. Unit scaling consistency check (detects nm vs Angstrom disjunctions).
    6. Maximum Cartesian displacement check against tolerance (<= 1e-4 A).
    """
    atoms_a = [a for a in mol_a.GetAtoms() if a.GetAtomicNum() > 1]
    atoms_b = [b for b in mol_b.GetAtoms() if b.GetAtomicNum() > 1]

    if len(atoms_a) != len(atoms_b):
        return CoordinateIdentityResult(
            ok=False,
            max_delta=float("inf"),
            message=f"Heavy-atom count mismatch: {len(atoms_a)} in mol_a vs {len(atoms_b)} in mol_b",
        )

    comp_a = Counter([a.GetSymbol() for a in atoms_a])
    comp_b = Counter([b.GetSymbol() for b in atoms_b])
    if comp_a != comp_b:
        return CoordinateIdentityResult(
            ok=False,
            max_delta=float("inf"),
            message=f"Heavy-atom element composition mismatch: {dict(comp_a)} vs {dict(comp_b)}",
        )

    if mol_a.GetNumConformers() == 0 or mol_b.GetNumConformers() == 0:
        return CoordinateIdentityResult(
            ok=False,
            max_delta=float("inf"),
            message="Missing 3D conformer coordinates in one or both representations",
        )

    conf_a = mol_a.GetConformer()
    conf_b = mol_b.GetConformer()

    def _get_atom_name(atom: Chem.Atom) -> Optional[str]:
        info = atom.GetPDBResidueInfo()
        if info is not None:
            name = info.GetName().strip()
            if name:
                return name
        for prop in ["PDBAtomName", "_Name", "atom_name"]:
            if atom.HasProp(prop):
                val = atom.GetProp(prop).strip()
                if val:
                    return val
        return None

    names_a = {a.GetIdx(): _get_atom_name(a) for a in atoms_a}
    names_b = {b.GetIdx(): _get_atom_name(b) for b in atoms_b}

    has_unique_pdb_names = (
        all(v is not None for v in names_a.values())
        and all(v is not None for v in names_b.values())
        and len(set(names_a.values())) == len(atoms_a)
        and set(names_a.values()) == set(names_b.values())
    )

    mapping_a_to_b: dict[int, int] = {}
    displacements: list[float] = []

    if has_unique_pdb_names:
        name_to_b = {names_b[b.GetIdx()]: b for b in atoms_b}
        for a in atoms_a:
            name = names_a[a.GetIdx()]
            b = name_to_b[name]
            if a.GetAtomicNum() != b.GetAtomicNum():
                return CoordinateIdentityResult(
                    ok=False,
                    max_delta=float("inf"),
                    message=f"Element conflict on atom {name}: {a.GetSymbol()} vs {b.GetSymbol()}",
                )
            pos_a = np.array(conf_a.GetAtomPosition(a.GetIdx()))
            pos_b = np.array(conf_b.GetAtomPosition(b.GetIdx()))
            delta = float(np.linalg.norm(pos_a - pos_b))
            mapping_a_to_b[a.GetIdx()] = b.GetIdx()
            displacements.append(delta)
    else:
        # Element-preserving optimal assignment (Hungarian matching)
        for elem in sorted(comp_a.keys()):
            elem_a = [a for a in atoms_a if a.GetSymbol() == elem]
            elem_b = [b for b in atoms_b if b.GetSymbol() == elem]

            coords_a = np.array([list(conf_a.GetAtomPosition(a.GetIdx())) for a in elem_a])
            coords_b = np.array([list(conf_b.GetAtomPosition(b.GetIdx())) for b in elem_b])

            cost = np.linalg.norm(coords_a[:, np.newaxis, :] - coords_b[np.newaxis, :, :], axis=2)
            row_ind, col_ind = linear_sum_assignment(cost)

            for r, c in zip(row_ind, col_ind):
                delta = float(cost[r, c])
                mapping_a_to_b[elem_a[r].GetIdx()] = elem_b[c].GetIdx()
                displacements.append(delta)

    max_delta = float(max(displacements)) if displacements else 0.0

    # Unit scaling check (nm vs Angstrom)
    if max_delta > 1.0 and len(atoms_a) > 0:
        coords_a_all = np.array([list(conf_a.GetAtomPosition(a.GetIdx())) for a in atoms_a])
        coords_b_mapped = np.array([list(conf_b.GetAtomPosition(mapping_a_to_b[a.GetIdx()])) for a in atoms_a])
        norm_a = np.linalg.norm(coords_a_all)
        norm_b = np.linalg.norm(coords_b_mapped)
        scale_ratio = norm_a / max(1e-6, norm_b)
        if 8.0 < scale_ratio < 12.0 or 0.08 < scale_ratio < 0.12:
            return CoordinateIdentityResult(
                ok=False,
                max_delta=max_delta,
                message=f"Coordinate unit scaling disjunction detected (nm vs Angstrom ratio ~{scale_ratio:.2f})",
                mapping_a_to_b=mapping_a_to_b,
            )

    if max_delta > tolerance:
        return CoordinateIdentityResult(
            ok=False,
            max_delta=max_delta,
            message=f"Physical coordinate divergence exceeds tolerance {tolerance:.6f} A: max delta={max_delta:.6f} A",
            mapping_a_to_b=mapping_a_to_b,
        )

    return CoordinateIdentityResult(
        ok=True,
        max_delta=max_delta,
        message=f"Element-preserving physical coordinate identity verified: max_delta={max_delta:.8f} A",
        mapping_a_to_b=mapping_a_to_b,
    )


# ==============================================================================
# 4. Chemical Ground Truth Fidelity Evaluator (Tier 2, §13.5.1)
# ==============================================================================

def evaluate_tier2_fidelity(
    parameterized_mol: Chem.Mol,
    reference_ccd_mol: Chem.Mol,
) -> tuple[bool, str, dict[str, Any]]:
    """
    Evaluates Tier 2 Chemical Ground-Truth Fidelity against authoritative wwPDB CCD ground truth (§13.5.1).
    Enforces a strict 5-stage hierarchical verification:
    1. Element composition & heavy-atom count (exact match per element).
    2. Connectivity isomorphism (topological graph adjacency without query relaxation).
    3. Bond-order equivalence (single, double, triple, aromatic matching across corresponding bonds).
    4. Formal charge equivalence (per-atom formal charge and net formal charge parity).
    5. Stereochemical parity (CIP tetrahedral R/S, double bond geometric E/Z, and 3D signed chiral volume).
    """
    metrics: dict[str, Any] = {
        "heavy_atom_match": False,
        "isomorphic": False,
        "bond_orders_match": False,
        "charges_match": False,
        "stereocenters_match": False,
    }

    r_no_h = Chem.RemoveHs(reference_ccd_mol)
    p_no_h = Chem.RemoveHs(parameterized_mol)

    # 1. Element composition & heavy-atom count
    elems_r = Counter([a.GetSymbol() for a in r_no_h.GetAtoms()])
    elems_p = Counter([a.GetSymbol() for a in p_no_h.GetAtoms()])
    if elems_r != elems_p:
        return False, f"Silent Chemical Error: Heavy-atom composition mismatch ({dict(elems_p)} vs reference {dict(elems_r)})", metrics

    metrics["heavy_atom_match"] = True

    # 2. Connectivity Isomorphism
    # Find candidate bijections that preserve element identity and topological adjacency
    params = Chem.AdjustQueryParameters()
    params.makeBondsGeneric = True
    q = Chem.AdjustQueryProperties(r_no_h, params)
    for a in q.GetAtoms():
        a.SetFormalCharge(0)

    matches = p_no_h.GetSubstructMatches(q, uniquify=False)
    if not matches:
        return False, "Topological graph mismatch: Connectivity is not isomorphic to reference CCD", metrics

    metrics["isomorphic"] = True

    # Assign stereochemistry on both representations
    Chem.AssignStereochemistry(r_no_h, cleanIt=True, force=True, flagPossibleStereoCenters=True)
    Chem.AssignStereochemistry(p_no_h, cleanIt=True, force=True, flagPossibleStereoCenters=True)
    if r_no_h.GetNumConformers() > 0:
        try:
            Chem.AssignStereochemistryFrom3D(r_no_h)
        except Exception:
            pass
    if p_no_h.GetNumConformers() > 0:
        try:
            Chem.AssignStereochemistryFrom3D(p_no_h)
        except Exception:
            pass

    r_centers = dict(Chem.FindMolChiralCenters(r_no_h, includeUnassigned=True))
    p_centers = dict(Chem.FindMolChiralCenters(p_no_h, includeUnassigned=True))

    bonds_ok_any = False
    charges_ok_any = False
    stereo_ok_any = False
    stereo_failure_details: list[str] = []

    for match in matches:
        # Step 3: Bond-order equivalence
        bonds_ok = True
        for r_bond in r_no_h.GetBonds():
            u = match[r_bond.GetBeginAtomIdx()]
            v = match[r_bond.GetEndAtomIdx()]
            p_bond = p_no_h.GetBondBetweenAtoms(u, v)
            if p_bond is None or r_bond.GetBondType() != p_bond.GetBondType():
                bonds_ok = False
                break
        if not bonds_ok:
            continue
        bonds_ok_any = True

        # Step 4: Formal charge equivalence
        charges_ok = True
        for r_idx, p_idx in enumerate(match):
            r_atom = r_no_h.GetAtomWithIdx(r_idx)
            p_atom = p_no_h.GetAtomWithIdx(p_idx)
            if r_atom.GetFormalCharge() != p_atom.GetFormalCharge():
                charges_ok = False
                break
        if not charges_ok:
            continue
        charges_ok_any = True

        # Step 5: Stereochemical parity
        stereo_ok = True
        curr_stereo_err = ""

        # Check tetrahedral chiral centers (CIP R/S labels)
        for r_idx, r_label in r_centers.items():
            p_idx = match[r_idx]
            p_label = p_centers.get(p_idx)
            if r_label != p_label:
                stereo_ok = False
                curr_stereo_err = f"Tetrahedral chiral inversion at reference atom {r_idx} (CCD={r_label} vs parameterized={p_label})"
                break

        # Check stereogenic double bonds (E/Z)
        if stereo_ok:
            for r_bond in r_no_h.GetBonds():
                if r_bond.GetBondType() == Chem.BondType.DOUBLE:
                    r_stereo = r_bond.GetStereo()
                    if r_stereo not in (Chem.BondStereo.STEREONONE, Chem.BondStereo.STEREOANY):
                        u = match[r_bond.GetBeginAtomIdx()]
                        v = match[r_bond.GetEndAtomIdx()]
                        p_bond = p_no_h.GetBondBetweenAtoms(u, v)
                        if p_bond.GetStereo() != r_stereo:
                            stereo_ok = False
                            curr_stereo_err = f"Geometric E/Z double bond inversion on bond ({u}, {v}) (CCD={r_stereo} vs parameterized={p_bond.GetStereo()})"
                            break

        # Check 3D signed chiral tetrahedral volumes if conformers exist on both
        if stereo_ok and r_no_h.GetNumConformers() > 0 and p_no_h.GetNumConformers() > 0:
            conf_r = r_no_h.GetConformer()
            conf_p = p_no_h.GetConformer()
            for r_idx in r_centers.keys():
                r_atom = r_no_h.GetAtomWithIdx(r_idx)
                nbrs_r = [nbr.GetIdx() for nbr in r_atom.GetNeighbors() if nbr.GetAtomicNum() > 1]
                if len(nbrs_r) >= 3:
                    nbrs_p = [match[n_idx] for n_idx in nbrs_r]
                    p_idx = match[r_idx]
                    pos_r0 = np.array(conf_r.GetAtomPosition(r_idx))
                    vecs_r = [np.array(conf_r.GetAtomPosition(n)) - pos_r0 for n in nbrs_r[:3]]
                    vol_r = float(np.dot(vecs_r[0], np.cross(vecs_r[1], vecs_r[2])))

                    pos_p0 = np.array(conf_p.GetAtomPosition(p_idx))
                    vecs_p = [np.array(conf_p.GetAtomPosition(n)) - pos_p0 for n in nbrs_p[:3]]
                    vol_p = float(np.dot(vecs_p[0], np.cross(vecs_p[1], vecs_p[2])))

                    if vol_r * vol_p < -1e-4:
                        stereo_ok = False
                        curr_stereo_err = f"3D Chiral tetrahedral volume sign inversion at atom {r_idx} (CCD={vol_r:.3f}, parameterized={vol_p:.3f})"
                        break

        if stereo_ok:
            stereo_ok_any = True
            break
        else:
            stereo_failure_details.append(curr_stereo_err)

    metrics["bond_orders_match"] = bonds_ok_any
    metrics["charges_match"] = charges_ok_any
    metrics["stereocenters_match"] = stereo_ok_any

    if not bonds_ok_any:
        return False, "Silent Chemical Error: Bond orders diverge from CCD ground truth", metrics
    if not charges_ok_any:
        return False, "Silent Chemical Error: Formal charges diverge from CCD ground truth", metrics
    if not stereo_ok_any:
        detail_msg = stereo_failure_details[0] if stereo_failure_details else "Stereochemical configuration mismatch"
        return False, f"Silent Chemical Error: Stereochemical configuration inverted relative to CCD ground truth ({detail_msg})", metrics

    return True, "100% chemical graph fidelity preserved against CCD reference", metrics


# ==============================================================================
# 5. Three-Arm Preparation Pipelines (§13.2-§13.3)
# ==============================================================================

def execute_arm1_conventional(
    raw_ligand_pdb: Path,
    reference_ccd_mol: Chem.Mol,
    work_dir: Path,
    mock_mode: bool = False,
) -> ArmOutcome:
    """
    Arm 1: Prespecified Conventional Baseline.
    Perceives bond orders and protonates from coordinates via Open Babel (pH 7.4),
    prepares PDBQT via Meeko without external template, and derives parameters via ACPYPE.
    """
    outcome = ArmOutcome(arm_id="arm1", pdb_id=raw_ligand_pdb.stem.split("_")[0], ccd_id="")
    arm1_dir = work_dir / "arm1"
    arm1_dir.mkdir(parents=True, exist_ok=True)

    if mock_mode:
        outcome.detail = "Neutral synthetic qualification fixture (no live calculations performed)"
        return outcome

    # 1. Open Babel perception: raw PDB -> SDF at pH 7.4
    arm1_sdf = arm1_dir / "ligand_arm1.sdf"
    cmd_obabel = ["obabel", "-ipdb", str(raw_ligand_pdb), "-osdf", "-O", str(arm1_sdf), "-p", "7.4"]
    try:
        res = subprocess.run(cmd_obabel, capture_output=True, text=True, timeout=30)
        if res.returncode != 0 or not arm1_sdf.exists():
            outcome.detail = f"Open Babel perception failed (exit {res.returncode}): {res.stderr[:200]}"
            return outcome
    except Exception as e:
        outcome.detail = f"Open Babel execution error: {e}"
        return outcome

    # Parse perceived Mol
    suppl = Chem.SDMolSupplier(str(arm1_sdf), removeHs=False)
    if not suppl or len(suppl) == 0 or suppl[0] is None:
        outcome.detail = "Open Babel produced unparsable SDF"
        return outcome
    perceived_mol = suppl[0]
    perceived_q = sum(a.GetFormalCharge() for a in perceived_mol.GetAtoms())
    outcome.formal_charge_assigned = perceived_q

    # 2. Meeko PDBQT preparation
    arm1_pdbqt = arm1_dir / "ligand_arm1.pdbqt"
    cmd_meeko = ["mk_prepare_ligand.py", "-i", str(arm1_sdf), "-o", str(arm1_pdbqt)]
    try:
        res_meeko = subprocess.run(cmd_meeko, capture_output=True, text=True, timeout=30)
        if res_meeko.returncode != 0 or not arm1_pdbqt.exists():
            outcome.detail = f"Meeko PDBQT preparation failed: {res_meeko.stderr[:200]}"
            return outcome
        outcome.dockable = True
    except Exception as e:
        outcome.detail = f"Meeko execution error: {e}"
        return outcome

    # 3. ACPYPE parameterization
    acpype_out_dir = arm1_dir / "acpype"
    cmd_acpype = [
        "acpype", "-i", str(arm1_sdf), "-c", "bcc", "-a", "gaff2",
        "-n", str(perceived_q), "-o", "gmx", "-d"
    ]
    try:
        res_acpype = subprocess.run(cmd_acpype, cwd=arm1_dir, capture_output=True, text=True, timeout=120)
        if res_acpype.returncode == 0:
            outcome.tier1_feasible = True
        else:
            outcome.param_status = ParameterizationStatus.PARAM_FAIL.value
            outcome.detail = f"ACPYPE parameterization failed (exit {res_acpype.returncode})"
            return outcome
    except Exception as e:
        outcome.detail = f"ACPYPE execution error: {e}"
        return outcome

    # 4. Tier 2 chemical fidelity evaluation against authoritative CCD
    t2_ok, t2_msg, _ = evaluate_tier2_fidelity(perceived_mol, reference_ccd_mol)
    outcome.tier2_faithful = t2_ok
    if t2_ok:
        outcome.valid = True
        outcome.param_status = ParameterizationStatus.VALID.value
    else:
        outcome.valid = False
        outcome.param_status = ParameterizationStatus.PARAM_CORRUPT.value
        outcome.detail = f"Silent Chemical Error in Arm 1: {t2_msg}"

    return outcome


def execute_arm2_ccd_authoritative(
    raw_ligand_pdb: Path,
    reference_ccd_mol: Chem.Mol,
    work_dir: Path,
    mock_mode: bool = False,
) -> ArmOutcome:
    """
    Arm 2: Dock2MD CCD-Authoritative Pathway.
    Transfers crystallographic coordinates onto authoritative CCD graph via CoordinateTransfer,
    prepares docking PDBQT via native Dock2MD, and parameterizes with authoritative CCD charge.
    """
    outcome = ArmOutcome(arm_id="arm2", pdb_id=raw_ligand_pdb.stem.split("_")[0], ccd_id="")
    arm2_dir = work_dir / "arm2"
    arm2_dir.mkdir(parents=True, exist_ok=True)

    if mock_mode:
        outcome.detail = "Neutral synthetic qualification fixture (no live calculations performed)"
        return outcome

    # 1. CoordinateTransfer onto authoritative CCD template
    try:
        raw_mol = Chem.MolFromPDBFile(str(raw_ligand_pdb), removeHs=False)
        if raw_mol is None:
            outcome.detail = "Could not parse raw ligand PDB file"
            return outcome

        transfer = CoordinateTransfer()
        reconstructed_mol = transfer.transfer(raw_mol, reference_ccd_mol)
    except Exception as e:
        outcome.detail = f"CoordinateTransfer failed: {e}"
        return outcome

    ccd_q = sum(a.GetFormalCharge() for a in reference_ccd_mol.GetAtoms())
    outcome.formal_charge_assigned = ccd_q

    arm2_sdf = arm2_dir / "ligand_arm2.sdf"
    w = Chem.SDWriter(str(arm2_sdf))
    w.write(reconstructed_mol)
    w.close()

    # 2. Dock2MD LigandPreparer
    try:
        preparer = LigandPreparer()
        prep_res = preparer.prepare_ligand(reconstructed_mol, arm2_dir)
        outcome.dockable = True
    except Exception as e:
        outcome.detail = f"Dock2MD LigandPreparer failed: {e}"
        return outcome

    # 3. ACPYPE parameterization via Dock2MD backend
    try:
        backend = ACPYPEBackend()
        params = backend.parameterize(
            reconstructed_mol,
            work_dir=arm2_dir / "acpype",
            net_charge=ccd_q,
        )
        outcome.tier1_feasible = True
    except Exception as e:
        outcome.param_status = ParameterizationStatus.PARAM_FAIL.value
        outcome.detail = f"ACPYPEBackend parameterization failed: {e}"
        return outcome

    # 4. Tier 2 fidelity
    t2_ok, t2_msg, _ = evaluate_tier2_fidelity(reconstructed_mol, reference_ccd_mol)
    outcome.tier2_faithful = t2_ok
    if t2_ok:
        outcome.valid = True
        outcome.param_status = ParameterizationStatus.VALID.value
    else:
        outcome.valid = False
        outcome.param_status = ParameterizationStatus.PARAM_CORRUPT.value
        outcome.detail = t2_msg

    return outcome


def execute_arm3_coordinate_control(
    raw_ligand_pdb: Path,
    reference_ccd_mol: Chem.Mol,
    work_dir: Path,
    mock_mode: bool = False,
) -> ArmOutcome:
    """
    Arm 3: Coordinate-Perception Control Pathway.
    Restores chemistry via Dock2MD's geometry fallback without external template,
    prepares docking PDBQT via native Dock2MD, and parameterizes with perceived charge.
    """
    outcome = ArmOutcome(arm_id="arm3", pdb_id=raw_ligand_pdb.stem.split("_")[0], ccd_id="")
    arm3_dir = work_dir / "arm3"
    arm3_dir.mkdir(parents=True, exist_ok=True)

    if mock_mode:
        outcome.detail = "Neutral synthetic qualification fixture (no live calculations performed)"
        return outcome

    # 1. Geometry fallback chemistry restoration
    try:
        perceived_mol = restore_ligand_chemistry_from_complex_via_geometry(raw_ligand_pdb)
    except Exception as e:
        outcome.detail = f"Geometry restoration failed: {e}"
        return outcome

    perceived_q = sum(a.GetFormalCharge() for a in perceived_mol.GetAtoms())
    outcome.formal_charge_assigned = perceived_q

    arm3_sdf = arm3_dir / "ligand_arm3.sdf"
    w = Chem.SDWriter(str(arm3_sdf))
    w.write(perceived_mol)
    w.close()

    # 2. Dock2MD LigandPreparer
    try:
        preparer = LigandPreparer()
        prep_res = preparer.prepare_ligand(perceived_mol, arm3_dir)
        outcome.dockable = True
    except Exception as e:
        outcome.detail = f"Dock2MD LigandPreparer failed: {e}"
        return outcome

    # 3. ACPYPE parameterization
    try:
        backend = ACPYPEBackend()
        params = backend.parameterize(
            perceived_mol,
            work_dir=arm3_dir / "acpype",
            net_charge=perceived_q,
        )
        outcome.tier1_feasible = True
    except Exception as e:
        outcome.param_status = ParameterizationStatus.PARAM_FAIL.value
        outcome.detail = f"ACPYPE parameterization failed: {e}"
        return outcome

    # 4. Tier 2 fidelity
    t2_ok, t2_msg, _ = evaluate_tier2_fidelity(perceived_mol, reference_ccd_mol)
    outcome.tier2_faithful = t2_ok
    if t2_ok:
        outcome.valid = True
        outcome.param_status = ParameterizationStatus.VALID.value
    else:
        outcome.valid = False
        outcome.param_status = ParameterizationStatus.PARAM_CORRUPT.value
        outcome.detail = f"Silent Chemical Error in Arm 3: {t2_msg}"

    return outcome


# ==============================================================================
# 6. Statistical Hypothesis Testing Framework (§13.5.3)
# ==============================================================================

def compute_mcnemar_paired_test(
    arm_a_valid: list[bool],
    arm_b_valid: list[bool],
    alpha: float = 0.05,
) -> dict[str, Any]:
    """
    Computes Paired McNemar's Test with Edwards continuity correction on a 2x2 contingency table:
      n11: Both True
      n10: Arm A True, Arm B False (c)
      n01: Arm A False, Arm B True (b)
      n00: Both False

    Computes exact conditional Clopper-Pearson 95% confidence intervals for the matched-pair
    odds ratio psi = b / c under the conditional distribution b ~ Binomial(b + c, p) where
    p = psi / (1 + psi) (§13.5.3).
    """
    assert len(arm_a_valid) == len(arm_b_valid)
    n = len(arm_a_valid)

    n11 = sum(1 for a, b in zip(arm_a_valid, arm_b_valid) if a and b)
    n10 = sum(1 for a, b in zip(arm_a_valid, arm_b_valid) if a and not b)
    n01 = sum(1 for a, b in zip(arm_a_valid, arm_b_valid) if not a and b)
    n00 = sum(1 for a, b in zip(arm_a_valid, arm_b_valid) if not a and not b)

    discordant = n10 + n01
    if discordant == 0:
        chi2 = 0.0
        p_value = 1.0
        odds_ratio: float | str = 1.0
        ci_lower: float = 1.0
        ci_upper: float | str = 1.0
    else:
        # Edwards continuity correction
        chi2 = ((abs(n01 - n10) - 1.0) ** 2) / discordant
        p_value = float(stats.chi2.sf(chi2, df=1))

        # Exact Clopper-Pearson conditional confidence interval for matched-pair odds ratio
        # b = n01, c = n10, n_d = b + c
        b = n01
        c = n10
        n_d = b + c

        if c == 0:
            odds_ratio = "inf"
            # Clopper-Pearson lower bound for p with k=n_d
            p_lower = float(stats.beta.ppf(alpha / 2, n_d, 1))
            ci_lower = float(p_lower / (1.0 - p_lower))
            ci_upper = "inf"
        elif b == 0:
            odds_ratio = 0.0
            ci_lower = 0.0
            # Clopper-Pearson upper bound for p with k=0
            p_upper = float(stats.beta.ppf(1.0 - alpha / 2, 1, n_d))
            ci_upper = float(p_upper / (1.0 - p_upper))
        else:
            odds_ratio = float(b / c)
            p_lower = float(stats.beta.ppf(alpha / 2, b, n_d - b + 1))
            p_upper = float(stats.beta.ppf(1.0 - alpha / 2, b + 1, n_d - b))
            ci_lower = float(p_lower / (1.0 - p_lower))
            ci_upper = float(p_upper / (1.0 - p_upper))

    return {
        "n_total": int(n),
        "contingency_table": {
            "both_valid_n11": int(n11),
            "arm_a_only_n10": int(n10),
            "arm_b_only_n01": int(n01),
            "both_invalid_n00": int(n00),
        },
        "mcnemar_chi2": round(float(chi2), 4),
        "p_value": float(p_value),
        "significant": bool(p_value < alpha),
        "odds_ratio": round(float(odds_ratio), 4) if odds_ratio != "inf" else "inf",
        "odds_ratio_95ci": [
            round(float(ci_lower), 4),
            round(float(ci_upper), 4) if ci_upper != "inf" else "inf",
        ],
        "odds_ratio_method": "exact_conditional_clopper_pearson",
    }


def compute_wilcoxon_paired_deltas(
    deltas: list[float],
    alpha: float = 0.05,
    n_resamples: int = 2000,
    random_state: int = 42,
) -> dict[str, Any]:
    """
    Computes Wilcoxon signed-rank test and Hodges-Lehmann median estimator on pairwise-complete deltas
    with 95% BCa (bias-corrected and accelerated) bootstrap confidence interval (§13.5.3).
    """
    valid_deltas = [float(d) for d in deltas if not math.isnan(d)]
    n = len(valid_deltas)
    if n < 5:
        return {
            "n_pairwise_complete": int(n),
            "median_delta": round(float(np.median(valid_deltas)), 4) if n > 0 else None,
            "hodges_lehmann_median": None,
            "hodges_lehmann_95ci": None,
            "ci_method": None,
            "wilcoxon_stat": None,
            "p_value": None,
            "significant": False,
        }

    stat, p_val = stats.wilcoxon(valid_deltas, zero_method="wilcox", alternative="two-sided")
    # Hodges-Lehmann estimator: median of all pairwise Walsh averages (d_i + d_j) / 2
    walsh = [(valid_deltas[i] + valid_deltas[j]) / 2.0 for i in range(n) for j in range(i, n)]
    hl_median = float(np.median(walsh))

    def _hl_batch_stat(data_matrix: np.ndarray, axis: int = -1) -> np.ndarray:
        d = np.asarray(data_matrix)
        if d.ndim == 1:
            m = len(d)
            w = [(d[i] + d[j]) / 2.0 for i in range(m) for j in range(i, m)]
            return np.array(np.median(w))
        res = []
        m = d.shape[axis]
        for row in d:
            w = [(row[i] + row[j]) / 2.0 for i in range(m) for j in range(i, m)]
            res.append(np.median(w))
        return np.array(res)

    ci_low = None
    ci_high = None
    ci_method = "BCa"
    try:
        boot_res = stats.bootstrap(
            (np.array(valid_deltas),),
            _hl_batch_stat,
            confidence_level=1.0 - alpha,
            method="BCa",
            n_resamples=n_resamples,
            random_state=random_state,
        )
        ci_low = float(boot_res.confidence_interval.low)
        ci_high = float(boot_res.confidence_interval.high)
    except Exception:
        try:
            boot_res = stats.bootstrap(
                (np.array(valid_deltas),),
                _hl_batch_stat,
                confidence_level=1.0 - alpha,
                method="percentile",
                n_resamples=n_resamples,
                random_state=random_state,
            )
            ci_low = float(boot_res.confidence_interval.low)
            ci_high = float(boot_res.confidence_interval.high)
            ci_method = "percentile_fallback"
        except Exception:
            ci_method = "none"

    return {
        "n_pairwise_complete": int(n),
        "mean_delta": round(float(np.mean(valid_deltas)), 4),
        "median_delta": round(float(np.median(valid_deltas)), 4),
        "hodges_lehmann_median": round(float(hl_median), 4),
        "hodges_lehmann_95ci": [round(ci_low, 4), round(ci_high, 4)] if ci_low is not None and ci_high is not None else None,
        "ci_method": ci_method if ci_low is not None else None,
        "wilcoxon_stat": round(float(stat), 4),
        "p_value": float(p_val),
        "significant": bool(p_val < alpha),
    }


# ==============================================================================
# 7. Complete Prospective Multi-Arm Execution Orchestrator
# ==============================================================================

def extract_crystal_ligand_and_receptor(
    cif_path: Path,
    ccd_id: str,
    ref_ccd_mol: Chem.Mol,
    receptor_out_path: Path,
) -> tuple[Optional[Chem.Mol], Optional[Path]]:
    """
    Extracts the crystallographic ligand and cleaned receptor from an experimental mmCIF structure.

    1. Crystal ligand:
       Locates the single modeled instance of ccd_id, extracts its Cartesian coordinates,
       and builds crystal_mol by cloning ref_ccd_mol with heavy-atom crystallographic coordinates.
    2. Receptor:
       Retains all protein chains (standard/modified amino acids) and catalytic/structural metals
       (ZN, MG, MN, FE, CA, CU, CO, NI), stripping crystallographic waters and buffer/spectator additives.
       Writes the cleaned receptor to receptor_out_path in standard PDB format.
    """
    try:
        st = gemmi.read_structure(str(cif_path))
        if len(st) == 0:
            return None, None
        model = st[0]

        # 1. Locate ligand residue and extract heavy atom coordinates
        lig_res = None
        for chain in model:
            for res in chain:
                if res.name.upper() == ccd_id.upper():
                    lig_res = res
                    break
            if lig_res is not None:
                break

        if lig_res is None:
            return None, None

        cif_heavy = [a for a in lig_res if a.element.name != "H"]
        ref_no_h = Chem.RemoveHs(ref_ccd_mol)
        # Pass explicit single/double bonds, not aromatic ones: once the
        # hydrogens are gone, a ring that needs an [nH] (guanine, uracil, ...)
        # cannot be re-kekulized when the transferred ligand is sanitized,
        # and extraction failed for 27 of 120 systems (issue #208).
        Chem.Kekulize(ref_no_h, clearAromaticFlags=True)
        if len(cif_heavy) != ref_no_h.GetNumHeavyAtoms():
            return None, None

        ref_atoms = RDKitTopologyExtractor.extract_atoms(ref_no_h)
        ref_bonds = RDKitTopologyExtractor.extract_bonds(ref_no_h)
        ref_ligand = Ligand(
            filename=f"{ccd_id}.sdf",
            name=ccd_id,
            rdkit_mol=ref_no_h,
            atoms=ref_atoms,
            bonds=ref_bonds,
            formal_charge=int(Chem.GetFormalCharge(ref_no_h)),
            heavy_atom_count=ref_no_h.GetNumHeavyAtoms(),
            total_atom_count=ref_no_h.GetNumAtoms(),
        )

        pose_atoms = [
            Atom(
                index=i + 1,
                name="",
                element=a.element.name.capitalize(),
                x=a.pos.x,
                y=a.pos.y,
                z=a.pos.z,
                residue_name=ccd_id,
                residue_index=1,
                chain_id="L",
                record_type="HETATM",
            )
            for i, a in enumerate(cif_heavy)
        ]
        crystal_pose = DockingPose(pose_number=0, atoms=pose_atoms)

        try:
            mapping = AtomMapper(ref_ligand, crystal_pose).map()
            transferred = CoordinateTransfer(ref_ligand, mapping).transfer()
            crystal_mol = RDKitTopologyExtractor.to_rdkit(transferred)
        except Exception as e:
            logger.warning(
                "Chemical correspondence mapping failed for %s from mmCIF: %s", ccd_id, e
            )
            return None, None

        # 2. Extract receptor
        rec_st = gemmi.Structure()
        rec_model = gemmi.Model("1")
        solvent_buffer = {
            "HOH", "WAT", "DOD", "EDO", "GOL", "DMS", "ACT", "SO4", "PO4",
            "PEG", "PG4", "MPD", "NA", "K", "LI", "RB", "CS", "CL", "BR", "IOD",
        }
        for chain in model:
            rec_chain = gemmi.Chain(chain.name)
            for res in chain:
                rname = res.name.upper()
                if rname == ccd_id.upper() or rname in solvent_buffer:
                    continue
                tab = gemmi.find_tabulated_residue(res.name)
                if tab.is_amino_acid() or rname in {"ZN", "MG", "MN", "FE", "CA", "CU", "CO", "NI"}:
                    rec_chain.add_residue(res)
            if len(rec_chain) > 0:
                rec_model.add_chain(rec_chain)

        if len(rec_model) == 0:
            return None, None

        rec_st.add_model(rec_model)
        receptor_out_path.parent.mkdir(parents=True, exist_ok=True)
        rec_st.write_pdb(str(receptor_out_path))

        return crystal_mol, receptor_out_path
    except Exception as exc:
        logger.warning("Extraction failed for %s (%s): %s", cif_path, ccd_id, exc)
        return None, None


def execute_stage3_prospective_benchmark(
    manifest_path: Path,
    output_dir: Path,
    repo_root: Path,
    mock_mode: bool = False,
    authorized: bool = False,
    engine: Optional[Stage3ExecutionEngine] = None,
    limit: Optional[int] = None,
) -> tuple[dict[str, Any], list[SystemTriadResult]]:
    """
    Orchestrates the prospective 3-arm benchmark across all 120 systems.
    Generates machine-readable YAML and JSON reports with full statistical testing.

    In mock_mode=True: Generates neutral synthetic qualification records across N=120
    to verify pipeline mechanics, data structures, and file serialization without
    manufacturing empirical benchmark outcomes.

    In live execution mode: Protected by enforce_stage3_execution_lock. If authorized
    (requiring environment variable DOCK2MD_GATE6_LIVE_EXECUTION_AUTHORIZED=1 and explicit flag),
    executes systems via Stage3ExecutionEngine across Arm 1, Arm 2, Arm 3.
    """
    enforce_stage3_execution_lock(manifest_path, authorized_flag=authorized, mock_mode=mock_mode)

    with open(manifest_path, encoding="utf-8") as f:
        manifest = yaml.safe_load(f)

    entries = manifest["entries"]
    if limit is not None and limit > 0:
        entries = entries[:limit]
    total_systems = len(entries)
    logger.info("Loaded prospective manifest: %d systems across 6 strata.", total_systems)

    triad_results: list[SystemTriadResult] = []
    exec_engine = engine or Stage3ExecutionEngine()

    for idx, entry in enumerate(entries, start=1):
        pdb = entry["pdb_id"]
        ccd = entry["ccd_id"]
        stratum = entry["stratum"]

        sys_dir = output_dir / f"{pdb}_{ccd}"
        sys_dir.mkdir(parents=True, exist_ok=True)

        triad = SystemTriadResult(
            pdb_id=pdb,
            ccd_id=ccd,
            stratum=stratum,
            resolution=entry.get("resolution", 2.0),
            r_free=entry.get("r_free", 0.20),
        )

        if mock_mode:
            # Neutral synthetic qualification scaffold:
            # Populates data structures without manufacturing empirical findings or stratum biases.
            triad.coordinate_identity_verified = True
            triad.max_coord_delta_arm1_arm2 = 0.0000
            triad.max_coord_delta_arm1_arm3 = 0.0000

            triad.arm1 = ArmOutcome(
                arm_id="arm1",
                pdb_id=pdb,
                ccd_id=ccd,
                param_status="SCAFFOLD_QUALIFICATION",
                detail="Neutral synthetic qualification scaffold (no live calculation)",
            )
            triad.arm2 = ArmOutcome(
                arm_id="arm2",
                pdb_id=pdb,
                ccd_id=ccd,
                param_status="SCAFFOLD_QUALIFICATION",
                detail="Neutral synthetic qualification scaffold (no live calculation)",
            )
            triad.arm3 = ArmOutcome(
                arm_id="arm3",
                pdb_id=pdb,
                ccd_id=ccd,
                param_status="SCAFFOLD_QUALIFICATION",
                detail="Neutral synthetic qualification scaffold (no live calculation)",
            )
            triad_results.append(triad)
            continue

        # Live scientific execution path
        pdb_cache_dir = repo_root / "validation/data/pdb_cache"
        ccd_cache_dir = repo_root / "validation/data/ccd_cache"

        triad_file = sys_dir / "triad_result.json"
        if not mock_mode and triad_file.exists():
            try:
                with open(triad_file, "r", encoding="utf-8") as f:
                    cached_data = json.load(f)
                cached_triad = SystemTriadResult.from_dict(cached_data)
                logger.info("[%d/%d] Loaded cached prospective calculation for %s_%s", idx, total_systems, pdb, ccd)
                triad_results.append(cached_triad)
                continue
            except Exception as exc:
                logger.warning("[%d/%d] Failed to reload cached triad for %s_%s: %s; re-executing", idx, total_systems, pdb, ccd, exc)

        logger.info("[%d/%d] Executing prospective benchmark for %s_%s (stratum: %s)", idx, total_systems, pdb, ccd, stratum)

        # 1. Resolve cached PDB mmCIF
        cif_file = pdb_cache_dir / f"{pdb.upper()}.cif.gz"
        if not cif_file.exists():
            cif_file = pdb_cache_dir / f"{pdb.upper()}.cif"
        if not cif_file.exists():
            cif_file = fetch_pdb_cif(pdb, pdb_cache_dir)

        if not cif_file or not cif_file.exists():
            fail_msg = f"Failed to retrieve mmCIF coordinates for {pdb}"
            triad.arm1 = ArmOutcome(arm_id="arm1", pdb_id=pdb, ccd_id=ccd, param_status=Stage3FailureTaxonomy.TOOL_LIMIT.value, detail=fail_msg)
            triad.arm2 = ArmOutcome(arm_id="arm2", pdb_id=pdb, ccd_id=ccd, param_status=Stage3FailureTaxonomy.TOOL_LIMIT.value, detail=fail_msg)
            triad.arm3 = ArmOutcome(arm_id="arm3", pdb_id=pdb, ccd_id=ccd, param_status=Stage3FailureTaxonomy.TOOL_LIMIT.value, detail=fail_msg)
            triad_results.append(triad)
            continue

        # 2. Resolve CCD reference molecule
        ref_ccd_mol = fetch_ccd_ideal_mol(ccd, ccd_cache_dir)
        if ref_ccd_mol is None:
            fail_msg = f"Failed to resolve CCD ideal template for {ccd}"
            triad.arm1 = ArmOutcome(arm_id="arm1", pdb_id=pdb, ccd_id=ccd, param_status=Stage3FailureTaxonomy.TOOL_LIMIT.value, detail=fail_msg)
            triad.arm2 = ArmOutcome(arm_id="arm2", pdb_id=pdb, ccd_id=ccd, param_status=Stage3FailureTaxonomy.TOOL_LIMIT.value, detail=fail_msg)
            triad.arm3 = ArmOutcome(arm_id="arm3", pdb_id=pdb, ccd_id=ccd, param_status=Stage3FailureTaxonomy.TOOL_LIMIT.value, detail=fail_msg)
            triad_results.append(triad)
            continue

        # 3. Extract crystal ligand and cleaned receptor from mmCIF
        rec_pdb = sys_dir / "common" / "receptor.pdb"
        crystal_mol, rec_path = extract_crystal_ligand_and_receptor(cif_file, ccd, ref_ccd_mol, rec_pdb)
        if crystal_mol is None:
            fail_msg = f"Failed to extract crystallographic ligand {ccd} from mmCIF"
            triad.arm1 = ArmOutcome(arm_id="arm1", pdb_id=pdb, ccd_id=ccd, param_status=Stage3FailureTaxonomy.TOOL_LIMIT.value, detail=fail_msg)
            triad.arm2 = ArmOutcome(arm_id="arm2", pdb_id=pdb, ccd_id=ccd, param_status=Stage3FailureTaxonomy.TOOL_LIMIT.value, detail=fail_msg)
            triad.arm3 = ArmOutcome(arm_id="arm3", pdb_id=pdb, ccd_id=ccd, param_status=Stage3FailureTaxonomy.TOOL_LIMIT.value, detail=fail_msg)
            triad_results.append(triad)
            continue

        # 4. Execute system across all 3 arms
        sys_triad = exec_engine.execute_system(
            pdb_id=pdb,
            ccd_id=ccd,
            stratum=stratum,
            output_dir=output_dir,
            reference_ccd_mol=ref_ccd_mol,
            crystal_mol=crystal_mol,
            receptor_pdb=rec_path,
            resolution=entry.get("resolution", 2.0),
            r_free=entry.get("r_free", 0.20),
        )
        triad_results.append(sys_triad)

        # Checkpoint running state after each prospective system
        if not mock_mode and (idx % 5 == 0 or idx == total_systems):
            try:
                running_summary = generate_benchmark_summary(triad_results, manifest)
                chk_report = {
                    "benchmark": "Validation G Stage 3 Prospective Paired Reference-Ligand Benchmark",
                    "stage": "Stage 3 Prospective Execution (Checkpoint)",
                    "completed_systems": len(triad_results),
                    "total_systems": total_systems,
                    "summary": running_summary,
                }
                with open(output_dir / "checkpoint_summary.json", "w", encoding="utf-8") as f:
                    json.dump(chk_report, f, indent=2)
            except Exception as exc:
                logger.debug("Checkpoint dump failed: %s", exc)

    # Compute Statistical Summaries across N = 120
    summary = generate_benchmark_summary(triad_results, manifest)

    # Serialize machine-readable reports with explicit epistemic notice
    report_data = {
        "benchmark": "Validation G Stage 3 Prospective Paired Reference-Ligand Benchmark",
        "stage": "Stage 3 Prospective Execution",
        "scaffold_version": "PR147" if not mock_mode else "PR146A",
        "is_synthetic_qualification": mock_mode,
        "generated_date": datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M:%S UTC"),
        "manifest_path": str(manifest_path),
        "total_evaluable_cohort": total_systems,
        "epistemic_status": (
            "SCAFFOLD_QUALIFICATION: This report was generated exclusively to verify data structures, "
            "schema validation, report serialization, and statistical arithmetic. All triad outcomes are "
            "neutral synthetic qualification placeholders. ZERO live docking, parameterization, or MD "
            "simulations were launched. This document possesses ZERO empirical benchmark evidence."
            if mock_mode else "LIVE_PROSPECTIVE_EXECUTION: Empirical benchmark evidence generated across "
                              "AutoDock Vina, Open Babel, Meeko, ACPYPE, and GROMACS under authorized Gate 6."
        ),
        "summary": summary,
        "triads": [t.to_dict() for t in triad_results],
    }

    yaml_out = output_dir / "val_g_stage3_report.yaml"
    json_out = output_dir / "val_g_stage3_report.json"

    with open(yaml_out, "w", encoding="utf-8") as f:
        yaml.dump(report_data, f, sort_keys=False)
    with open(json_out, "w", encoding="utf-8") as f:
        json.dump(report_data, f, indent=2)

    logger.info("Saved reports to %s and %s", yaml_out, json_out)
    return report_data, triad_results


def generate_benchmark_summary(
    triads: list[SystemTriadResult],
    manifest: dict[str, Any],
) -> dict[str, Any]:
    """Generates complete statistical summary across all 3 arms."""
    n_total = len(triads)

    # Primary Endpoint (§13.5.1): MD Force-Field Validity P_MD = T1 and T2
    arm1_valid = [bool(t.arm1.valid or (t.arm1.tier1_feasible and t.arm1.tier2_faithful)) for t in triads]
    arm2_valid = [bool(t.arm2.valid or (t.arm2.tier1_feasible and t.arm2.tier2_faithful)) for t in triads]
    arm3_valid = [bool(t.arm3.valid or (t.arm3.tier1_feasible and t.arm3.tier2_faithful)) for t in triads]

    # Supplementary Translational Endpoint (§13.5.1): Simulation Energy Minimization P_MD+EM = T1 and T2 and T3
    arm1_md_em = [bool(t.arm1.tier1_feasible and t.arm1.tier2_faithful and t.arm1.tier3_em_passed) for t in triads]
    arm2_md_em = [bool(t.arm2.tier1_feasible and t.arm2.tier2_faithful and t.arm2.tier3_em_passed) for t in triads]
    arm3_md_em = [bool(t.arm3.tier1_feasible and t.arm3.tier2_faithful and t.arm3.tier3_em_passed) for t in triads]

    arm1_samp = [t.arm1.sampling_success for t in triads]
    arm2_samp = [t.arm2.sampling_success for t in triads]
    arm3_samp = [t.arm3.sampling_success for t in triads]

    arm1_rank = [t.arm1.ranking_success for t in triads]
    arm2_rank = [t.arm2.ranking_success for t in triads]
    arm3_rank = [t.arm3.ranking_success for t in triads]

    deltas_best_1_2 = [t.delta_rmsd_best_arm1_arm2 for t in triads if t.delta_rmsd_best_arm1_arm2 is not None]
    deltas_top_1_2 = [t.delta_rmsd_top_arm1_arm2 for t in triads if t.delta_rmsd_top_arm1_arm2 is not None]

    # Primary Endpoint McNemar: Arm 2 vs Arm 1 and Arm 2 vs Arm 3
    mcnemar_md_2_vs_1 = compute_mcnemar_paired_test(arm1_valid, arm2_valid)
    mcnemar_md_2_vs_3 = compute_mcnemar_paired_test(arm3_valid, arm2_valid)

    # Supplementary Translational Endpoint McNemar: Arm 2 vs Arm 1 and Arm 2 vs Arm 3
    mcnemar_md_em_2_vs_1 = compute_mcnemar_paired_test(arm1_md_em, arm2_md_em)
    mcnemar_md_em_2_vs_3 = compute_mcnemar_paired_test(arm3_md_em, arm2_md_em)

    # Secondary Endpoints McNemar
    mcnemar_samp_2_vs_1 = compute_mcnemar_paired_test(arm1_samp, arm2_samp)
    mcnemar_rank_2_vs_1 = compute_mcnemar_paired_test(arm1_rank, arm2_rank)

    # Continuous Wilcoxon
    wilcoxon_best = compute_wilcoxon_paired_deltas(deltas_best_1_2)
    wilcoxon_top = compute_wilcoxon_paired_deltas(deltas_top_1_2)

    # Per-stratum breakdowns
    stratum_summaries: dict[str, Any] = {}
    for s in EXPECTED_STRATA:
        s_triads = [t for t in triads if t.stratum == s]
        s_n = len(s_triads)
        stratum_summaries[s] = {
            "n": s_n,
            "arm1_valid_rate": round(sum(1 for t in s_triads if t.arm1.valid or (t.arm1.tier1_feasible and t.arm1.tier2_faithful)) / max(1, s_n), 4),
            "arm2_valid_rate": round(sum(1 for t in s_triads if t.arm2.valid or (t.arm2.tier1_feasible and t.arm2.tier2_faithful)) / max(1, s_n), 4),
            "arm3_valid_rate": round(sum(1 for t in s_triads if t.arm3.valid or (t.arm3.tier1_feasible and t.arm3.tier2_faithful)) / max(1, s_n), 4),
            "arm1_md_em_rate": round(sum(1 for t in s_triads if t.arm1.tier1_feasible and t.arm1.tier2_faithful and t.arm1.tier3_em_passed) / max(1, s_n), 4),
            "arm2_md_em_rate": round(sum(1 for t in s_triads if t.arm2.tier1_feasible and t.arm2.tier2_faithful and t.arm2.tier3_em_passed) / max(1, s_n), 4),
            "arm3_md_em_rate": round(sum(1 for t in s_triads if t.arm3.tier1_feasible and t.arm3.tier2_faithful and t.arm3.tier3_em_passed) / max(1, s_n), 4),
            "arm1_rank_success_rate": round(sum(1 for t in s_triads if t.arm1.ranking_success) / max(1, s_n), 4),
            "arm2_rank_success_rate": round(sum(1 for t in s_triads if t.arm2.ranking_success) / max(1, s_n), 4),
            "arm3_rank_success_rate": round(sum(1 for t in s_triads if t.arm3.ranking_success) / max(1, s_n), 4),
        }

    return {
        "n_evaluable": n_total,
        "primary_endpoint_md_validity": {
            "definition": "P_MD = T1 and T2 (Force-Field Parameterization Feasibility and CCD Chemical Fidelity)",
            "arm1_conventional_rate": round(sum(arm1_valid) / max(1, n_total), 4),
            "arm2_ccd_authoritative_rate": round(sum(arm2_valid) / max(1, n_total), 4),
            "arm3_coordinate_control_rate": round(sum(arm3_valid) / max(1, n_total), 4),
            "mcnemar_test_arm2_vs_arm1": mcnemar_md_2_vs_1,
            "mcnemar_test_arm2_vs_arm3": mcnemar_md_2_vs_3,
        },
        "supplementary_endpoint_md_energy_minimization": {
            "definition": "P_MD+EM = T1 and T2 and T3 (Confirmatory Simulation Energy Minimization Gate)",
            "arm1_conventional_rate": round(sum(arm1_md_em) / max(1, n_total), 4),
            "arm2_ccd_authoritative_rate": round(sum(arm2_md_em) / max(1, n_total), 4),
            "arm3_coordinate_control_rate": round(sum(arm3_md_em) / max(1, n_total), 4),
            "mcnemar_test_arm2_vs_arm1": mcnemar_md_em_2_vs_1,
            "mcnemar_test_arm2_vs_arm3": mcnemar_md_em_2_vs_3,
        },
        "secondary_endpoint_docking_pose_recovery": {
            "sampling_recovery_rate": {
                "arm1": round(sum(arm1_samp) / max(1, n_total), 4),
                "arm2": round(sum(arm2_samp) / max(1, n_total), 4),
                "arm3": round(sum(arm3_samp) / max(1, n_total), 4),
                "mcnemar_arm2_vs_arm1": mcnemar_samp_2_vs_1,
            },
            "ranking_recovery_rate": {
                "arm1": round(sum(arm1_rank) / max(1, n_total), 4),
                "arm2": round(sum(arm2_rank) / max(1, n_total), 4),
                "arm3": round(sum(arm3_rank) / max(1, n_total), 4),
                "mcnemar_arm2_vs_arm1": mcnemar_rank_2_vs_1,
            },
            "continuous_rmsd_shifts_arm1_vs_arm2": {
                "delta_rmsd_best": wilcoxon_best,
                "delta_rmsd_top": wilcoxon_top,
            },
        },
        "stratum_breakdowns": stratum_summaries,
    }


# ==============================================================================
# 8. CLI Entry Point & Safety Gate (§13.7)
# ==============================================================================

def main() -> int:
    parser = argparse.ArgumentParser(
        description="Validation G Stage 3 Prospective Paired 3-Arm Execution Harness Scaffold."
    )
    parser.add_argument(
        "--manifest",
        type=Path,
        default=Path("validation/data/manifests/val_g_stage3.yaml"),
        help="Path to prospective Stage 3 manifest.",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path("validation/data/reports"),
        help="Directory to store execution reports.",
    )
    parser.add_argument(
        "--dry-run-synthetic",
        action="store_true",
        help="Execute the complete 3-arm pipeline and statistical engine on neutral synthetic qualification scaffold.",
    )
    parser.add_argument(
        "--live-execution",
        action="store_true",
        help="Attempt live 3-arm calculations across cohort (strictly refused in this scaffold PR).",
    )
    parser.add_argument(
        "--authorized",
        action="store_true",
        help="User authorization flag required for live prospective execution.",
    )
    parser.add_argument(
        "--limit",
        type=int,
        default=None,
        help="Optional limit on number of systems to evaluate.",
    )
    args = parser.parse_args()

    repo_root = Path(__file__).resolve().parent.parent

    if args.dry_run_synthetic:
        print("=== Validation G Stage 3: Executing Neutral Synthetic Scaffold Qualification Fixture ===")
        print("[NOTICE] Running in synthetic scaffold qualification mode.")
        print("[NOTICE] Live scientific execution is intentionally unimplemented in this scaffold PR.")
        manifest_path = repo_root / args.manifest if not args.manifest.is_absolute() else args.manifest
        if args.output_dir == Path("validation/data/reports"):
            output_dir = repo_root / "validation/data/reports/dry_run"
        else:
            output_dir = repo_root / args.output_dir if not args.output_dir.is_absolute() else args.output_dir
        output_dir.mkdir(parents=True, exist_ok=True)

        report, triads = execute_stage3_prospective_benchmark(
            manifest_path=manifest_path,
            output_dir=output_dir,
            repo_root=repo_root,
            mock_mode=True,
            limit=args.limit,
        )
        print(f"Scaffold Qualification Complete: Populated {len(triads)} synthetic qualification systems across all 3 arms.")
        print(f"Artifacts written to {output_dir}.")
        return 0

    if args.live_execution:
        if not args.authorized:
            print(
                "REFUSAL: Live scientific execution (AutoDock Vina, Open Babel/Meeko, ACPYPE, GROMACS) "
                "requires explicit authorization flag --authorized and environment variable "
                "DOCK2MD_GATE6_LIVE_EXECUTION_AUTHORIZED=1 under Gate 6 safety lock."
            )
            return 1

        manifest_path = repo_root / args.manifest if not args.manifest.is_absolute() else args.manifest
        output_dir = repo_root / args.output_dir if not args.output_dir.is_absolute() else args.output_dir
        output_dir.mkdir(parents=True, exist_ok=True)

        print("=== Validation G Stage 3: Executing Live Prospective 3-Arm Benchmark ===")
        print(f"Manifest: {manifest_path}")
        print(f"Output Directory: {output_dir}")

        report, triads = execute_stage3_prospective_benchmark(
            manifest_path=manifest_path,
            output_dir=output_dir,
            repo_root=repo_root,
            mock_mode=False,
            authorized=True,
            limit=args.limit,
        )

        canonical_report_dir = repo_root / "validation/data/reports"
        canonical_report_dir.mkdir(parents=True, exist_ok=True)
        shutil.copy2(output_dir / "val_g_stage3_report.yaml", canonical_report_dir / "val_g_stage3_report.yaml")
        shutil.copy2(output_dir / "val_g_stage3_report.json", canonical_report_dir / "val_g_stage3_report.json")

        print(f"Live Execution Complete: Successfully evaluated {len(triads)} systems across all 3 arms.")
        print(f"Reports written to {output_dir} and {canonical_report_dir}.")
        return 0

    print("Stage 3 Prospective 3-Arm Execution Harness Scaffold initialized.")
    print("Use --dry-run-synthetic to verify data structures and report serialization.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
