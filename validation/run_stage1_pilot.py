"""
run_stage1_pilot.py

Execution runner for Validation F (DD-213) Stage 1 Pilot (n=20).
Pre-registered in docs/BENCHMARK_DESIGN.md §10.

Constraints:
1. P-dock is omitted under §10.9 (OPEN-4 docking engine pin open).
2. Stage 1 is strictly pipeline/harness qualification (scientifically inert;
   zero scoring, no tuning of Stage 2 endpoints, thresholds, or corpus).
3. Evaluates on-disk artifacts across real Dock2MD execution paths:
   - P-xtal / F0: dock2md build --mode md -l <CCD> (the claim)
   - P-xtal / F1: dock2md build --mode md without -l (the refusal control)
   - P-xtal / F2-prime: dock2md build --mode visualization (internal comparator)
   - P-tmpl / F0: dock2md reconstruct-ligand (template reconstruction)
   - P-xtal / F3: RDKit DetermineBonds (geometry baseline)
   - P-xtal / F2: Open Babel obabel (external comparator)
4. Heavy simulation artifacts route to /mnt/d/Research_works/Dock2MD/.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import os
import argparse
from importlib.metadata import version as get_version
import json
import logging
from pathlib import Path
import shutil
import subprocess
import sys
import time
import zipfile
import yaml

import numpy as np
import rdkit
from rdkit import Chem
from rdkit.Chem import rdDetermineBonds

from dock2md.engine import BuildEngine
from dock2md.utils import BuildConfig
from dock2md.symmetry_rmsd import symmetry_corrected_rmsd, _heavy_only

# Import normalization and comparison boundaries
REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT / "validation" / "phase1"))
from normalize import normalize_ligand, BranchResult  # noqa: E402
from compare import compare_chemistry  # noqa: E402

# Data layout root; override off this machine (issue #119).
DATA_ROOT = Path(os.environ.get("DOCK2MD_DATA_ROOT", "/mnt/d/Research_works/Dock2MD"))

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
    datefmt="%H:%M:%S",
)
logger = logging.getLogger("validation_f_stage1_pilot")

DEFAULT_MANIFEST = REPO_ROOT / "validation" / "data" / "manifests" / "validation_f_stage1_pilot.yaml"
DEFAULT_ZIP_PATH = DATA_ROOT / "benchmark_data/validation_f/datasets/posebusters_paper_data.zip"
DEFAULT_CCD_CACHE = DATA_ROOT / "benchmark_data/validation_f/ccd/cache"
DEFAULT_CCD_SNAPSHOT_META = REPO_ROOT / "validation" / "data" / "ccd" / "ccd_snapshot.yaml"
DEFAULT_ARTIFACT_DIR = DATA_ROOT / "validation_f/stage1_pilot"
DEFAULT_REPORT_PATH = REPO_ROOT / "validation" / "data" / "reports" / "validation_f_stage1_pilot_report.yaml"


def get_git_commit() -> str:
    try:
        res = subprocess.run(
            ["git", "rev-parse", "HEAD"],
            cwd=REPO_ROOT,
            capture_output=True,
            text=True,
            check=True,
        )
        return res.stdout.strip()
    except Exception:
        return "unknown"


def get_obabel_version() -> str:
    try:
        res = subprocess.run(["obabel", "-V"], capture_output=True, text=True, check=True)
        return res.stdout.strip().splitlines()[0]
    except Exception:
        return "unknown"


def compute_max_coordinate_deviation(ref_mol: Chem.Mol, tgt_mol: Chem.Mol) -> float:
    """Compute per-atom maximum coordinate deviation under the optimal automorphism match."""
    from spyrmsd import molecule as sp_molecule, rmsd as sp_rmsd

    ref_heavy = _heavy_only(ref_mol)
    tgt_heavy = _heavy_only(tgt_mol)

    if ref_heavy.GetNumAtoms() == 0 or ref_heavy.GetNumAtoms() != tgt_heavy.GetNumAtoms():
        return float("inf")

    ref_elements = [a.GetAtomicNum() for a in ref_heavy.GetAtoms()]
    tgt_elements = [a.GetAtomicNum() for a in tgt_heavy.GetAtoms()]
    if sorted(ref_elements) != sorted(tgt_elements):
        return float("inf")

    if not ref_heavy.GetNumConformers() or not tgt_heavy.GetNumConformers():
        return float("inf")

    ref_m = sp_molecule.Molecule.from_rdkit(ref_heavy)
    tgt_m = sp_molecule.Molecule.from_rdkit(tgt_heavy)
    ref_m.strip()
    tgt_m.strip()

    try:
        _, best_iso = sp_rmsd.symmrmsd(
            ref_m.coordinates,
            tgt_m.coordinates,
            ref_m.atomicnums,
            tgt_m.atomicnums,
            ref_m.adjacency_matrix,
            tgt_m.adjacency_matrix,
            minimize=False,
            return_best_isomorphism=True,
        )
        idx_ref, idx_tgt = best_iso
        c_ref = ref_m.coordinates[idx_ref]
        c_tgt = tgt_m.coordinates[idx_tgt]
        dists = np.linalg.norm(c_ref - c_tgt, axis=-1)
        return float(np.max(dists))
    except Exception:
        return float("inf")


def evaluate_chemistry_and_coords(
    ref_ccd_mol: Chem.Mol,
    dep_pose_mol: Chem.Mol,
    recon_mol: Chem.Mol | None,
    entry_point: str,
    system_id: str,
) -> dict:
    """Evaluate reconstructed ligand against Tier 1 CCD ideal (chemistry) and Tier 2 pose (coordinates)."""
    if recon_mol is None:
        return {
            "status": "CRASH",
            "chemistry_passed": False,
            "coords_passed": False,
            "findings": [{"class": "CRASH", "detail": "Reconstructed molecule was None"}],
            "max_coord_dev_a": None,
            "symmetry_rmsd_a": None,
            "index_paired_rmsd_a": None,
            "automorphism_count": None,
        }


    try:
        ref_norm = normalize_ligand(ref_ccd_mol)
        dep_norm = normalize_ligand(dep_pose_mol)

        # §10.5 Ground-Truth Hierarchy & Pre-Scoring Adjudication Gate:
        # "Reference conflicts are reported, never resolved favorably. Entries with
        # unresolvable Tier 1 vs Tier 2 conflicts move to the adjudication set and
        # are never scored in the software's favor."
        # Under §10.6, an entry whose references conflict is classified as EXCL.
        if ref_norm.stereocentres != dep_norm.stereocentres or ref_norm.stereo_bonds != dep_norm.stereo_bonds:
            return {
                "status": "EXCL",
                "chemistry_passed": False,
                "coords_passed": False,
                "findings": [{"class": "REF_CONFLICT", "detail": "Unresolvable Tier 1 vs Tier 2 stereochemistry conflict"}],
                "max_coord_dev_a": None,
                "symmetry_rmsd_a": None,
                "index_paired_rmsd_a": None,
                "automorphism_count": None,
            }

        recon_norm = normalize_ligand(recon_mol)

        branch_res = BranchResult(

            system_id=system_id,
            entry_point=entry_point,
            ligand=recon_norm,
            topology=None,
            pose=None,
        )
        comp = compare_chemistry(ref_norm, branch_res)

        findings_list = [
            {
                "class": f.taxonomy_class,
                "oracle": f.oracle,
                "entry_point": f.entry_point,
                "detail": f.detail,
                "is_taxonomy_gap": f.is_taxonomy_gap,
            }
            for f in comp.findings
        ]

        # Coordinate evaluation against Tier 2 deposited pose
        max_dev = compute_max_coordinate_deviation(dep_pose_mol, recon_mol)
        sym_res = symmetry_corrected_rmsd(dep_pose_mol, recon_mol)

        passed_chemistry = comp.passed
        passed_coords = (max_dev <= 1e-3)

        if passed_chemistry and passed_coords:
            status = "CFS"
        else:
            status = "SCE"

        return {
            "status": status,
            "chemistry_passed": passed_chemistry,
            "coords_passed": passed_coords,
            "findings": findings_list,
            "max_coord_dev_a": round(max_dev, 6) if not np.isinf(max_dev) else None,
            "symmetry_rmsd_a": round(sym_res.rmsd, 6),
            "index_paired_rmsd_a": round(sym_res.index_paired_rmsd, 6),
            "automorphism_count": sym_res.automorphism_count,
            "recon_smiles": recon_norm.canonical_smiles,
            "recon_formal_charge": recon_norm.formal_charge,
            "recon_heavy_atoms": recon_norm.heavy_atom_count,
        }
    except Exception as e:
        logger.exception(f"Error evaluating {system_id} on {entry_point}: {e}")
        return {
            "status": "CRASH",
            "chemistry_passed": False,
            "coords_passed": False,
            "findings": [{"class": "CRASH", "detail": f"{type(e).__name__}: {str(e)}"}],
            "max_coord_dev_a": None,
            "symmetry_rmsd_a": None,
            "index_paired_rmsd_a": None,
            "automorphism_count": None,
        }


def run_single_complex(
    entry: dict,
    zip_path: Path,
    ccd_cache_dir: Path,
    artifact_dir: Path,
) -> dict:
    """Execute all qualified Stage 1 arms for one pilot complex."""
    pdb_id = entry["pdb_id"]
    ccd_id = entry["ccd_id"]
    dataset = entry["dataset"]
    system_id = f"{pdb_id}_{ccd_id}"
    logger.info(f"Processing complex {system_id} ({dataset})...")

    complex_out_dir = artifact_dir / system_id
    complex_out_dir.mkdir(parents=True, exist_ok=True)

    # 1. Extract raw files from zip
    prefix = "astex_diverse_set" if dataset == "astex" else "posebusters_benchmark_set"
    prot_rel = f"{prefix}/{system_id}/{system_id}_protein.pdb"
    lig_rel = f"{prefix}/{system_id}/{system_id}_ligand.sdf"

    with zipfile.ZipFile(zip_path) as z:
        prot_bytes = z.read(prot_rel)
        lig_bytes = z.read(lig_rel)

    prot_file = complex_out_dir / f"{system_id}_protein.pdb"
    prot_file.write_bytes(prot_bytes)
    lig_file = complex_out_dir / f"{system_id}_ligand.sdf"
    lig_file.write_bytes(lig_bytes)

    # 2. Reference CCD ideal SDF
    ccd_ideal_file = ccd_cache_dir / f"{ccd_id}_ideal.sdf"
    if not ccd_ideal_file.exists():
        raise FileNotFoundError(f"Missing CCD ideal file: {ccd_ideal_file}")

    ref_ccd_mol = Chem.SDMolSupplier(str(ccd_ideal_file), removeHs=False)[0]
    dep_pose_mol = Chem.SDMolSupplier(str(lig_file), removeHs=False)[0]

    # 3. Assemble co-crystal complex PDB for P-tmpl
    dep_mol_copy = Chem.Mol(dep_pose_mol)
    for a in dep_mol_copy.GetAtoms():
        info = Chem.AtomPDBResidueInfo()
        info.SetChainId("Z")
        info.SetResidueName(ccd_id)
        info.SetResidueNumber(1)
        info.SetIsHeteroAtom(True)
        a.SetPDBResidueInfo(info)
    lig_pdb_block = Chem.MolToPDBBlock(dep_mol_copy)

    clean_prot_lines = [l for l in prot_bytes.decode("utf-8", errors="ignore").splitlines() if not l.startswith("END")]
    complex_pdb_file = complex_out_dir / f"{system_id}_complex_input.pdb"
    complex_pdb_file.write_text("\n".join(clean_prot_lines) + "\n" + lig_pdb_block)

    arm_results = {}

    # -------------------------------------------------------------
    # Arm 1: P-xtal / F0 (The Claim - dock2md build --mode md -l <CCD>)
    # -------------------------------------------------------------
    t0 = time.time()
    f0_dir = complex_out_dir / "p_xtal_f0"
    f0_dir.mkdir(parents=True, exist_ok=True)
    build_cmd = [
        "dock2md", "build",
        "-r", str(prot_file),
        "-d", str(lig_file),
        "-l", str(ccd_ideal_file),
        "--engine", "generic",
        "--mode", "md",
        "--include-hetatm",
        "--overwrite",
        "-o", str(f0_dir),
    ]
    res_f0 = subprocess.run(build_cmd, capture_output=True, text=True)
    f0_elapsed = time.time() - t0

    recon_mol_f0 = None
    if res_f0.returncode == 0:
        config_f0 = BuildConfig(
            receptor=prot_file,
            docking=lig_file,
            ligand=ccd_ideal_file,
            output_directory=f0_dir,
            poses="1",
            mode="md",
            include_hetatm=True,
            overwrite=True,
            validate=True,
            engine="generic",
        )
        c_obj = BuildEngine(config_f0).reconstruct(1)
        recon_mol_f0 = c_obj.ligand.rdkit_mol
        f0_sdf_path = f0_dir / f"{system_id}_reconstructed_ligand.sdf"
        Chem.MolToMolFile(recon_mol_f0, str(f0_sdf_path))

    eval_f0 = evaluate_chemistry_and_coords(
        ref_ccd_mol, dep_pose_mol, recon_mol_f0,
        entry_point="P-xtal/F0", system_id=system_id,
    )
    arm_results["p_xtal_f0"] = {
        "command": " ".join(build_cmd),
        "returncode": res_f0.returncode,
        "elapsed_seconds": round(f0_elapsed, 3),
        "evaluation": eval_f0,
    }

    # -------------------------------------------------------------
    # Arm 2: P-xtal / F1 (The Refusal Control - build without -l)
    # -------------------------------------------------------------
    t0 = time.time()
    f1_dir = complex_out_dir / "p_xtal_f1"
    f1_dir.mkdir(parents=True, exist_ok=True)
    f1_cmd = [
        "dock2md", "build",
        "-r", str(prot_file),
        "-d", str(lig_file),
        "--engine", "generic",
        "--mode", "md",
        "--include-hetatm",
        "--overwrite",
        "-o", str(f1_dir),
    ]
    res_f1 = subprocess.run(f1_cmd, capture_output=True, text=True)
    f1_elapsed = time.time() - t0

    is_loud_refusal = (
        res_f1.returncode != 0
        and "BuildMode.MD was requested, but no authoritative ligand is available" in (res_f1.stdout + res_f1.stderr)
    )
    status_f1 = "LER" if is_loud_refusal else ("SCE" if res_f1.returncode == 0 else "CRASH")
    arm_results["p_xtal_f1"] = {
        "command": " ".join(f1_cmd),
        "returncode": res_f1.returncode,
        "elapsed_seconds": round(f1_elapsed, 3),
        "is_loud_refusal": is_loud_refusal,
        "status": status_f1,
        "refusal_message": res_f1.stderr.strip().splitlines()[-1] if res_f1.stderr.strip() else "",
    }

    # -------------------------------------------------------------
    # Arm 3: P-xtal / F2-prime (Internal Comparator - visualization)
    # -------------------------------------------------------------
    t0 = time.time()
    f2p_dir = complex_out_dir / "p_xtal_f2p"
    f2p_dir.mkdir(parents=True, exist_ok=True)
    f2p_cmd = [
        "dock2md", "build",
        "-r", str(prot_file),
        "-d", str(lig_file),
        "--engine", "generic",
        "--mode", "visualization",
        "--include-hetatm",
        "--overwrite",
        "-o", str(f2p_dir),
    ]
    res_f2p = subprocess.run(f2p_cmd, capture_output=True, text=True)
    f2p_elapsed = time.time() - t0

    arm_results["p_xtal_f2_prime"] = {
        "command": " ".join(f2p_cmd),
        "returncode": res_f2p.returncode,
        "elapsed_seconds": round(f2p_elapsed, 3),
        "status": "COMPLETED" if res_f2p.returncode == 0 else "CRASH",
        "output_files": [p.name for p in f2p_dir.glob("*")],
    }

    # -------------------------------------------------------------
    # Arm 4: P-tmpl / F0 (Template Reconstruction via reconstruct-ligand)
    # -------------------------------------------------------------
    t0 = time.time()
    tmpl_dir = complex_out_dir / "p_tmpl_f0"
    tmpl_dir.mkdir(parents=True, exist_ok=True)
    tmpl_sdf_out = tmpl_dir / f"{system_id}_reconstructed_ligand.sdf"
    tmpl_cmd = [
        "dock2md", "reconstruct-ligand",
        "-c", str(complex_pdb_file),
        "-l", str(ccd_ideal_file),
        "--ligand-resname", f"Z:{ccd_id}:1",
        "-o", str(tmpl_sdf_out),
    ]
    res_tmpl = subprocess.run(tmpl_cmd, capture_output=True, text=True)
    tmpl_elapsed = time.time() - t0

    recon_mol_tmpl = None
    if res_tmpl.returncode == 0 and tmpl_sdf_out.exists():
        supp = Chem.SDMolSupplier(str(tmpl_sdf_out), removeHs=False)
        recon_mol_tmpl = supp[0] if len(supp) > 0 else None

    eval_tmpl = evaluate_chemistry_and_coords(
        ref_ccd_mol, dep_pose_mol, recon_mol_tmpl,
        entry_point="P-tmpl/F0", system_id=system_id,
    )
    arm_results["p_tmpl_f0"] = {
        "command": " ".join(tmpl_cmd),
        "returncode": res_tmpl.returncode,
        "elapsed_seconds": round(tmpl_elapsed, 3),
        "evaluation": eval_tmpl,
    }

    # -------------------------------------------------------------
    # Arm 5: P-xtal / F3 (Geometry Baseline - RDKit DetermineBonds)
    # -------------------------------------------------------------
    t0 = time.time()
    raw_geom_mol = Chem.RWMol(dep_pose_mol)
    for b in list(raw_geom_mol.GetBonds()):
        raw_geom_mol.RemoveBond(b.GetBeginAtomIdx(), b.GetEndAtomIdx())

    recon_mol_f3 = None
    f3_error = None
    try:
        rdDetermineBonds.DetermineConnectivity(raw_geom_mol)
        rdDetermineBonds.DetermineBondOrders(raw_geom_mol, charge=Chem.GetFormalCharge(ref_ccd_mol))
        recon_mol_f3 = raw_geom_mol.GetMol()
    except Exception as e:
        f3_error = f"{type(e).__name__}: {str(e)}"
    f3_elapsed = time.time() - t0

    if recon_mol_f3 is not None:
        eval_f3 = evaluate_chemistry_and_coords(
            ref_ccd_mol, dep_pose_mol, recon_mol_f3,
            entry_point="P-xtal/F3", system_id=system_id,
        )
    else:
        eval_f3 = {
            "status": "CRASH",
            "chemistry_passed": False,
            "coords_passed": False,
            "findings": [{"class": "CRASH", "detail": f3_error}],
            "max_coord_dev_a": None,
            "symmetry_rmsd_a": None,
            "index_paired_rmsd_a": None,
            "automorphism_count": None,
        }
    arm_results["p_xtal_f3"] = {
        "elapsed_seconds": round(f3_elapsed, 3),
        "evaluation": eval_f3,
    }

    # -------------------------------------------------------------
    # Arm 6: P-xtal / F2 (External Comparator - Open Babel)
    # -------------------------------------------------------------
    t0 = time.time()
    f2_dir = complex_out_dir / "p_xtal_f2"
    f2_dir.mkdir(parents=True, exist_ok=True)
    obabel_out = f2_dir / f"{system_id}_obabel.sdf"
    ob_cmd = ["obabel", "-isdf", str(lig_file), "-osdf", "-O", str(obabel_out)]
    res_ob = subprocess.run(ob_cmd, capture_output=True, text=True)
    f2_elapsed = time.time() - t0

    recon_mol_f2 = None
    if res_ob.returncode == 0 and obabel_out.exists():
        supp = Chem.SDMolSupplier(str(obabel_out), removeHs=False)
        recon_mol_f2 = supp[0] if len(supp) > 0 else None

    eval_f2 = evaluate_chemistry_and_coords(
        ref_ccd_mol, dep_pose_mol, recon_mol_f2,
        entry_point="P-xtal/F2", system_id=system_id,
    )
    arm_results["p_xtal_f2"] = {
        "command": " ".join(ob_cmd),
        "returncode": res_ob.returncode,
        "elapsed_seconds": round(f2_elapsed, 3),
        "evaluation": eval_f2,
    }

    # -------------------------------------------------------------
    # Arm 7: P-dock (Docking Pose Source)
    # -------------------------------------------------------------
    arm_results["p_dock"] = {
        "status": "BLOCKED_BY_OPEN_4",
        "reason": "OPEN-4 (smina 2020.12.10 binary SHA-256 pin) is OPEN; strictly blocks P-dock.",
    }

    return {
        "pdb_id": pdb_id,
        "ccd_id": ccd_id,
        "dataset": dataset,
        "strata": entry.get("strata", {}),
        "properties": entry.get("properties", {}),
        "arms": arm_results,
    }


def run_stage1_pilot_suite(
    manifest_path: Path = DEFAULT_MANIFEST,
    zip_path: Path = DEFAULT_ZIP_PATH,
    ccd_cache_dir: Path = DEFAULT_CCD_CACHE,
    artifact_dir: Path = DEFAULT_ARTIFACT_DIR,
    report_path: Path = DEFAULT_REPORT_PATH,
) -> dict:
    """Run Stage 1 pilot execution suite across all frozen 20 complexes."""
    logger.info(f"Loading Stage 1 Pilot manifest from {manifest_path}...")
    with open(manifest_path) as f:
        manifest = yaml.safe_load(f)

    entries = manifest["entries"]
    logger.info(f"Loaded {len(entries)} frozen pilot complexes.")

    ccd_meta = {}
    if DEFAULT_CCD_SNAPSHOT_META.exists():
        with open(DEFAULT_CCD_SNAPSHOT_META) as f:
            ccd_meta = yaml.safe_load(f)

    report = {
        "benchmark": "Validation F (DD-213) Stage 1 Pilot Execution Report",
        "stage": "Stage 1 (Pipeline/Harness Qualification)",
        "scientific_status": "Scientifically inert -- harness qualification only; no SCE rate claimed; no thresholds modified",
        "execution_date": time.strftime("%Y-%m-%d %H:%M:%S UTC", time.gmtime()),
        "provenance": {
            "dock2md_commit": get_git_commit(),
            "ccd_snapshot_date": ccd_meta.get("retrieved_date", "2026-09-05"),
            "ccd_checksum": ccd_meta.get("sha256", "f00208bb29f7620cfcd710e35f5022f93863b8ae66ba112f27665e837e877df3"),
            "python_version": sys.version.split()[0],
            "numpy_version": np.__version__,
            "rdkit_version": rdkit.__version__,
            "posebusters_version": get_version("posebusters"),
            "openbabel_version": get_obabel_version(),
            "spyrmsd_version": get_version("spyrmsd"),
            "taxonomy_version": "1.1.0",
            "docking_engine": {
                "name": "smina",
                "version": "2020.12.10",
                "status": "OPEN (blocks P-dock only; omitted from Stage 1)",
            },
        },
        "stratum_quotas": manifest.get("stratum_quotas", {}),
        "stratum_achieved": manifest.get("stratum_achieved", {}),
        "pilot_size": len(entries),
        "results": [],
    }

    t_suite_start = time.time()
    results = []

    for idx, entry in enumerate(entries, 1):
        logger.info(f"[{idx}/{len(entries)}] Starting {entry['pdb_id']}_{entry['ccd_id']}...")
        res = run_single_complex(entry, zip_path, ccd_cache_dir, artifact_dir)
        results.append(res)

    suite_elapsed = time.time() - t_suite_start
    report["results"] = results
    report["total_runtime_seconds"] = round(suite_elapsed, 3)

    summary = {
        "p_xtal_f0": {"CFS": 0, "SCE": 0, "CRASH": 0, "EXCL": 0},
        "p_xtal_f1": {"LER": 0, "SCE": 0, "CRASH": 0, "EXCL": 0},
        "p_tmpl_f0": {"CFS": 0, "SCE": 0, "CRASH": 0, "EXCL": 0},
        "p_xtal_f3": {"CFS": 0, "SCE": 0, "CRASH": 0, "EXCL": 0},
        "p_xtal_f2": {"CFS": 0, "SCE": 0, "CRASH": 0, "EXCL": 0},
    }

    for r in results:
        # F0
        st_f0 = r["arms"]["p_xtal_f0"]["evaluation"]["status"]
        summary["p_xtal_f0"][st_f0] = summary["p_xtal_f0"].get(st_f0, 0) + 1
        # F1
        st_f1 = r["arms"]["p_xtal_f1"]["status"]
        summary["p_xtal_f1"][st_f1] = summary["p_xtal_f1"].get(st_f1, 0) + 1
        # Tmpl
        st_tmpl = r["arms"]["p_tmpl_f0"]["evaluation"]["status"]
        summary["p_tmpl_f0"][st_tmpl] = summary["p_tmpl_f0"].get(st_tmpl, 0) + 1
        # F3
        st_f3 = r["arms"]["p_xtal_f3"]["evaluation"]["status"]
        summary["p_xtal_f3"][st_f3] = summary["p_xtal_f3"].get(st_f3, 0) + 1
        # F2
        st_f2 = r["arms"]["p_xtal_f2"]["evaluation"]["status"]
        summary["p_xtal_f2"][st_f2] = summary["p_xtal_f2"].get(st_f2, 0) + 1

    report["summary"] = summary

    report_path.parent.mkdir(parents=True, exist_ok=True)
    with open(report_path, "w") as f:
        yaml.dump(report, f, sort_keys=False, indent=2)

    logger.info(f"Stage 1 Pilot execution report written to {report_path}")
    logger.info(f"Total runtime: {suite_elapsed:.2f}s")
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Run Validation F Stage 1 Pilot Suite.")
    parser.add_argument("--manifest", type=Path, default=DEFAULT_MANIFEST)
    parser.add_argument("--zip", type=Path, default=DEFAULT_ZIP_PATH)
    parser.add_argument("--ccd-cache", type=Path, default=DEFAULT_CCD_CACHE)
    parser.add_argument("--artifact-dir", type=Path, default=DEFAULT_ARTIFACT_DIR)
    parser.add_argument("--output", type=Path, default=DEFAULT_REPORT_PATH)
    args = parser.parse_args()

    run_stage1_pilot_suite(
        manifest_path=args.manifest,
        zip_path=args.zip,
        ccd_cache_dir=args.ccd_cache,
        artifact_dir=args.artifact_dir,
        report_path=args.output,
    )
