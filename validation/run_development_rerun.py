"""
run_development_rerun.py

Validation F (DD-213) Population A Development / Regression Re-run.
Governed by DD-217 (template-anchored stereochemical transfer & chiral volume gate).

Evaluates:
1. Arm P-tmpl / F0 (dock2md reconstruct-ligand) across all 512 independent complexes.
2. Open Babel F2 comparator audit under corrected protocols:
   - F2-h: obabel -isdf ... -osdf ... -h (round-trip with explicit hydrogens)
   - F2-geom: obabel -ipdb ... -osdf ... -h from bare coordinates (true geometry bond perception)
3. Outputs machine-readable report:
   validation/data/reports/validation_f_development_v2_report.yaml
   (Preserves validation_f_stage2_report.yaml permanently untouched as historical baseline).
"""

from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor, as_completed
import os
import json
import logging
from pathlib import Path
import subprocess
import sys
import time
import yaml

import numpy as np
import rdkit
from rdkit import Chem

from dock2md.constants import METALS
from dock2md.symmetry_rmsd import symmetry_corrected_rmsd, automorphism_count, _heavy_only

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT / "validation" / "phase1"))
from normalize import normalize_ligand, BranchResult
from compare import compare_chemistry

# Data layout root; override off this machine (issue #119).
DATA_ROOT = Path(os.environ.get("DOCK2MD_DATA_ROOT", "/mnt/d/Research_works/Dock2MD"))

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
    datefmt="%H:%M:%S",
)
logger = logging.getLogger("validation_f_dev_rerun")

MANIFEST_PATH = REPO_ROOT / "validation" / "data" / "manifests" / "validation_f_combined_manifest.yaml"
CCD_CACHE = DATA_ROOT / "benchmark_data/validation_f/ccd/cache"
STAGE2_DIR = DATA_ROOT / "validation_f/stage2_production"
RERUN_OUT_DIR = DATA_ROOT / "validation_f/population_a_rerun"
REPORT_PATH = REPO_ROOT / "validation" / "data" / "reports" / "validation_f_development_v2_report.yaml"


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


def evaluate_ligand(
    ref_ccd_mol: Chem.Mol,
    dep_pose_mol: Chem.Mol,
    recon_mol: Chem.Mol | None,
    entry_point: str,
    system_id: str,
    stderr_text: str = "",
    returncode: int = 0,
) -> dict:
    try:
        ref_norm = normalize_ligand(ref_ccd_mol)
        dep_norm = normalize_ligand(dep_pose_mol)

        # §10.5 Adjudication gate (Tier 1 vs Tier 2 conflict evaluated first)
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
    except Exception as e:
        logger.warning(f"Failed normalization in adjudication gate for {system_id}: {e}")

    if recon_mol is None:
        if returncode != 0 and ("Dock2MD failed:" in stderr_text or "StereochemicalAmbiguityError" in stderr_text or "ChiralInversionError" in stderr_text):
            return {
                "status": "LER",
                "chemistry_passed": False,
                "coords_passed": False,
                "findings": [{"class": "LOUD_REFUSAL", "detail": stderr_text.strip().splitlines()[-1] if stderr_text.strip() else "Typed loud refusal"}],
                "max_coord_dev_a": None,
                "symmetry_rmsd_a": None,
                "index_paired_rmsd_a": None,
                "automorphism_count": None,
            }
        else:
            return {
                "status": "CRASH",
                "chemistry_passed": False,
                "coords_passed": False,
                "findings": [{"class": "CRASH", "detail": stderr_text.strip() or "Process exited non-zero"}],
                "max_coord_dev_a": None,
                "symmetry_rmsd_a": None,
                "index_paired_rmsd_a": None,
                "automorphism_count": None,
            }

    try:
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

        max_dev = compute_max_coordinate_deviation(dep_pose_mol, recon_mol)
        sym_res = symmetry_corrected_rmsd(dep_pose_mol, recon_mol)

        passed_chemistry = comp.passed
        passed_coords = (max_dev <= 1e-3)

        status = "CFS" if (passed_chemistry and passed_coords) else "SCE"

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


def process_entry(entry: dict) -> dict:
    pdb_id = entry["pdb_id"]
    ccd_id = entry["ccd_id"]
    sys_id = f"{pdb_id}_{ccd_id}"

    comp_dir = STAGE2_DIR / sys_id
    c_pdb = comp_dir / f"{sys_id}_complex_input.pdb"
    ccd_sdf = CCD_CACHE / f"{ccd_id}_ideal.sdf"
    lig_file = comp_dir / f"{sys_id}_ligand.sdf"

    out_sys_dir = RERUN_OUT_DIR / sys_id
    out_sys_dir.mkdir(parents=True, exist_ok=True)
    tmpl_out_sdf = out_sys_dir / f"{sys_id}_reconstructed_ligand.sdf"

    ref_ccd_mol = Chem.SDMolSupplier(str(ccd_sdf), removeHs=False)[0]
    dep_pose_mol = Chem.SDMolSupplier(str(lig_file), removeHs=False)[0]

    # Arm P-tmpl / F0 (reconstruct-ligand under DD-217)
    t0 = time.time()
    cmd_tmpl = [
        "dock2md", "reconstruct-ligand",
        "-c", str(c_pdb),
        "-l", str(ccd_sdf),
        "--ligand-resname", f"Z:{ccd_id}:1",
        "-o", str(tmpl_out_sdf),
    ]
    res_tmpl = subprocess.run(cmd_tmpl, capture_output=True, text=True, timeout=120)
    tmpl_elapsed = time.time() - t0

    recon_mol = None
    if res_tmpl.returncode == 0 and tmpl_out_sdf.exists():
        supp = Chem.SDMolSupplier(str(tmpl_out_sdf), removeHs=False)
        recon_mol = supp[0] if len(supp) > 0 else None

    eval_tmpl = evaluate_ligand(
        ref_ccd_mol, dep_pose_mol, recon_mol,
        entry_point="P-tmpl/F0", system_id=sys_id,
        stderr_text=res_tmpl.stderr, returncode=res_tmpl.returncode,
    )

    # Arm P-xtal / F2-h (Open Babel roundtrip with bonds and explicit -h)
    t0 = time.time()
    ob_h_out = out_sys_dir / f"{sys_id}_obabel_h.sdf"
    ob_h_cmd = ["obabel", "-isdf", str(lig_file), "-osdf", "-O", str(ob_h_out), "-h"]
    res_ob_h = subprocess.run(ob_h_cmd, capture_output=True, text=True, timeout=60)
    ob_h_elapsed = time.time() - t0

    ob_h_mol = None
    if res_ob_h.returncode == 0 and ob_h_out.exists():
        supp = Chem.SDMolSupplier(str(ob_h_out), removeHs=False)
        ob_h_mol = supp[0] if len(supp) > 0 else None

    eval_ob_h = evaluate_ligand(
        ref_ccd_mol, dep_pose_mol, ob_h_mol,
        entry_point="P-xtal/F2-h", system_id=sys_id,
        stderr_text=res_ob_h.stderr, returncode=res_ob_h.returncode,
    )

    # Arm P-xtal / F2-geom (Open Babel coordinate-only perception from PDB without CONECT + -h)
    t0 = time.time()
    coord_pdb = out_sys_dir / f"{sys_id}_coord_only.pdb"
    dep_heavy = Chem.SDMolSupplier(str(lig_file), removeHs=True)[0]
    pdb_block = Chem.MolToPDBBlock(dep_heavy)
    lines = [l for l in pdb_block.splitlines() if not l.startswith("CONECT")]
    coord_pdb.write_text("\n".join(lines) + "\n")

    ob_geom_out = out_sys_dir / f"{sys_id}_obabel_geom.sdf"
    ob_geom_cmd = ["obabel", "-ipdb", str(coord_pdb), "-osdf", "-O", str(ob_geom_out), "-h"]
    res_ob_geom = subprocess.run(ob_geom_cmd, capture_output=True, text=True, timeout=60)
    ob_geom_elapsed = time.time() - t0

    ob_geom_mol = None
    if res_ob_geom.returncode == 0 and ob_geom_out.exists():
        supp = Chem.SDMolSupplier(str(ob_geom_out), removeHs=False)
        ob_geom_mol = supp[0] if len(supp) > 0 else None

    eval_ob_geom = evaluate_ligand(
        ref_ccd_mol, dep_pose_mol, ob_geom_mol,
        entry_point="P-xtal/F2-geom", system_id=sys_id,
        stderr_text=res_ob_geom.stderr, returncode=res_ob_geom.returncode,
    )

    return {
        "pdb_id": pdb_id,
        "ccd_id": ccd_id,
        "dataset": entry["dataset"],
        "p_tmpl_f0": {
            "returncode": res_tmpl.returncode,
            "elapsed_seconds": round(tmpl_elapsed, 3),
            "evaluation": eval_tmpl,
        },
        "p_xtal_f2_h": {
            "returncode": res_ob_h.returncode,
            "elapsed_seconds": round(ob_h_elapsed, 3),
            "evaluation": eval_ob_h,
        },
        "p_xtal_f2_geom": {
            "returncode": res_ob_geom.returncode,
            "elapsed_seconds": round(ob_geom_elapsed, 3),
            "evaluation": eval_ob_geom,
        },
    }


def main():
    RERUN_OUT_DIR.mkdir(parents=True, exist_ok=True)
    with open(MANIFEST_PATH) as f:
        manifest = yaml.safe_load(f)

    candidates = []
    for e in manifest["astex_entries"]:
        if not e.get("prior_corpus_member"):
            c = dict(e)
            c["dataset"] = "astex"
            candidates.append(c)
    for e in manifest["posebusters_entries"]:
        if not e.get("prior_corpus_member"):
            c = dict(e)
            c["dataset"] = "posebusters"
            candidates.append(c)

    logger.info(f"Loaded {len(candidates)} independent candidates for Population A re-run.")

    results = []
    t_start = time.time()

    with ProcessPoolExecutor(max_workers=8) as executor:
        futures = {executor.submit(process_entry, c): c for c in candidates}
        done = 0
        for fut in as_completed(futures):
            done += 1
            res = fut.result()
            results.append(res)
            if done % 50 == 0 or done == len(candidates):
                logger.info(f"Progress: {done}/{len(candidates)} complexes processed ({time.time() - t_start:.1f}s)")

    results.sort(key=lambda x: (x["pdb_id"], x["ccd_id"]))

    summary_tmpl = {"CFS": 0, "SCE": 0, "CRASH": 0, "EXCL": 0, "LER": 0}
    summary_ob_h = {"CFS": 0, "SCE": 0, "CRASH": 0, "EXCL": 0, "LER": 0}
    summary_ob_geom = {"CFS": 0, "SCE": 0, "CRASH": 0, "EXCL": 0, "LER": 0}

    for r in results:
        st_t = r["p_tmpl_f0"]["evaluation"]["status"]
        summary_tmpl[st_t] = summary_tmpl.get(st_t, 0) + 1

        st_ob_h = r["p_xtal_f2_h"]["evaluation"]["status"]
        summary_ob_h[st_ob_h] = summary_ob_h.get(st_ob_h, 0) + 1

        st_ob_geom = r["p_xtal_f2_geom"]["evaluation"]["status"]
        summary_ob_geom[st_ob_geom] = summary_ob_geom.get(st_ob_geom, 0) + 1

    report = {
        "benchmark": "Validation F Population A Development Rerun Report (DD-217)",
        "population": "Population A (Discovery / Development Run)",
        "governing_document": "docs/DESIGN_DECISIONS.md DD-217",
        "execution_date": time.strftime("%Y-%m-%d %H:%M:%S UTC", time.gmtime()),
        "total_complexes": len(results),
        "summary": {
            "p_tmpl_f0": summary_tmpl,
            "p_xtal_f2_h": summary_ob_h,
            "p_xtal_f2_geom": summary_ob_geom,
        },
        "results": results,
    }

    REPORT_PATH.parent.mkdir(parents=True, exist_ok=True)
    with open(REPORT_PATH, "w") as f:
        yaml.dump(report, f, sort_keys=False, indent=2)

    logger.info(f"Saved re-run report to {REPORT_PATH}")
    logger.info(f"Summary P-tmpl / F0: {summary_tmpl}")
    logger.info(f"Summary P-xtal / F2-h (Roundtrip + explicit H): {summary_ob_h}")
    logger.info(f"Summary P-xtal / F2-geom (Coordinate-only + explicit H): {summary_ob_geom}")


if __name__ == "__main__":
    main()
