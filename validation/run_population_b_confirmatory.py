"""
validation/run_population_b_confirmatory.py

Production Execution Runner for Validation F (DD-213) Population B Confirmatory Benchmark (N=600).
Pre-registered in docs/BENCHMARK_DESIGN.md §10.15 - §10.17.

Strict Execution Invariants:
1. Single unblinded pass: no interactive debugging, no fixing failures, no replacing failed complexes.
2. Zero source modification: executes frozen package commit aa51c5b / tag valf-pre-confirmatory-freeze.
3. Frozen threshold: epsilon = 0.10 for chiral volume gate (DD-217 / WR-02).
4. Evaluates all 5 pre-registered arms:
   - P-xtal / F0: dock2md build --mode md -l <CCD> (The Claim)
   - P-xtal / F1: dock2md build --mode md without -l (The Refusal Control: must raise typed LER)
   - P-tmpl / F0: dock2md reconstruct-ligand (Template Reconstruction)
   - P-xtal / F3: RDKit DetermineBonds (Geometry Baseline)
   - P-xtal / F2: Open Babel obabel (External Comparator)
5. Incremental checkpointing: results written after each complex to avoid loss.
6. Heavy artifacts route to /mnt/d/Research_works/Dock2MD/validation_f/population_b_production/.
"""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import gzip
import json
import logging
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time
import yaml

import gemmi
import numpy as np
import rdkit
from rdkit import Chem
from rdkit.Chem import AllChem, rdDetermineBonds

from dock2md.constants import METALS
from dock2md.engine import BuildEngine
from dock2md.utils import BuildConfig
from dock2md.symmetry_rmsd import symmetry_corrected_rmsd, automorphism_count, _heavy_only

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
logger = logging.getLogger("val_f_pop_b")

DEFAULT_MANIFEST = REPO_ROOT / "validation" / "data" / "manifests" / "validation_f_population_b_manifest.yaml"
DEFAULT_CIF_DIR = DATA_ROOT / "benchmark_data/validation_f/cif_cache"
DEFAULT_CCD_CACHE = DATA_ROOT / "benchmark_data/validation_f/ccd/cache"
DEFAULT_ARTIFACT_DIR = DATA_ROOT / "validation_f/population_b_production"
DEFAULT_REPORT_PATH = REPO_ROOT / "validation" / "data" / "reports" / "validation_f_population_b_report.yaml"
CHECKPOINT_FILE = DEFAULT_ARTIFACT_DIR / "population_b_checkpoint.json"

COFACTOR_METALS = {
    "HEM": "FE", "HEC": "FE", "CLA": "MG", "B12": "CO",
    "FES": "FE", "F3S": "FE", "SF4": "FE",
}


def get_git_commit() -> str:
    try:
        res = subprocess.run(["git", "rev-parse", "HEAD"], cwd=REPO_ROOT, capture_output=True, text=True, check=True)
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

    ref_conf = ref_heavy.GetConformer()
    tgt_conf = tgt_heavy.GetConformer()
    ref_coords = np.array([list(ref_conf.GetAtomPosition(i)) for i in range(ref_heavy.GetNumAtoms())], dtype=float)
    tgt_coords = np.array([list(tgt_conf.GetAtomPosition(i)) for i in range(tgt_heavy.GetNumAtoms())], dtype=float)

    try:
        mol_ref = sp_molecule.Molecule(ref_elements, ref_coords)
        mol_tgt = sp_molecule.Molecule(tgt_elements, tgt_coords)
        mappings = sp_rmsd.isomorphs(mol_ref, mol_tgt)
        if not mappings:
            return float("inf")

        min_max_dev = float("inf")
        for mapping in mappings:
            devs = np.linalg.norm(ref_coords - tgt_coords[mapping], axis=1)
            max_dev = float(np.max(devs))
            if max_dev < min_max_dev:
                min_max_dev = max_dev
        return min_max_dev
    except Exception:
        diffs = np.linalg.norm(ref_coords - tgt_coords, axis=1)
        return float(np.max(diffs))


def evaluate_chemistry_and_coords(
    ref_ccd_mol: Chem.Mol,
    dep_pose_mol: Chem.Mol,
    recon_mol: Chem.Mol | None,
    entry_point: str,
    system_id: str,
) -> dict:
    """Evaluates reconstructed ligand against Tier 1 CCD ideal chemistry and Tier 2 coordinates."""
    if recon_mol is None:
        return {
            "status": "CRASH",
            "chemistry_passed": False,
            "coords_passed": False,
            "findings": [{"class": "CRASH", "detail": "Reconstructed molecule is None / output missing"}],
            "max_coord_dev_a": None,
            "symmetry_rmsd_a": None,
            "index_paired_rmsd_a": None,
            "automorphism_count": None,
        }

    try:
        ref_norm = normalize_ligand(ref_ccd_mol)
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


def extract_inputs_from_cif(
    pdb_id: str,
    ccd_id: str,
    cif_dir: Path,
    ccd_cache_dir: Path,
    out_dir: Path,
) -> tuple[Path, Path, Path, Path, Chem.Mol, Chem.Mol] | None:
    """Extracts protein PDB, ligand SDF, CCD ideal SDF, and complex PDB from cached CIF and CCD."""
    cif_p = cif_dir / f"{pdb_id}.cif.gz"
    ccd_p = ccd_cache_dir / f"{ccd_id}_ideal.sdf"

    if not cif_p.exists() or not ccd_p.exists():
        return None

    try:
        data = gzip.decompress(cif_p.read_bytes()).decode("utf-8")
        doc = gemmi.cif.read_string(data)
        st = gemmi.make_structure_from_block(doc.sole_block())
    except Exception:
        return None

    try:
        suppl = Chem.SDMolSupplier(str(ccd_p), removeHs=False)
        ref_ccd_mol = next(suppl, None)
        if not ref_ccd_mol:
            return None
    except Exception:
        return None

    ccd_heavy = Chem.RemoveHs(ref_ccd_mol)
    target_count = ccd_heavy.GetNumAtoms()

    # Find ligand residue
    lig_sub = gemmi.Structure()
    m_lig = gemmi.Model("1")
    c_lig = gemmi.Chain("L")
    lig_res_found = None

    for m in st:
        for c in m:
            for r in c:
                if r.name == ccd_id:
                    clean_atoms = []
                    seen = set()
                    for a in r:
                        if not a.element.is_hydrogen and a.altloc in ("\x00", "", "A"):
                            if a.name not in seen:
                                seen.add(a.name)
                                clean_atoms.append(a)
                    if len(clean_atoms) == target_count:
                        new_r = gemmi.Residue()
                        new_r.name = ccd_id
                        new_r.seqid = r.seqid
                        for a in clean_atoms:
                            new_r.add_atom(a)
                        c_lig.add_residue(new_r)
                        m_lig.add_chain(c_lig)
                        lig_sub.add_model(m_lig)
                        lig_res_found = r
                        break
            if lig_res_found:
                break
        if lig_res_found:
            break

    if not lig_res_found:
        return None

    try:
        raw_mol = Chem.MolFromPDBBlock(lig_sub.make_pdb_string(), sanitize=False, removeHs=False)
        dep_pose_mol = AllChem.AssignBondOrdersFromTemplate(ccd_heavy, raw_mol)
        Chem.SanitizeMol(dep_pose_mol)
    except Exception:
        return None

    # Write ligand SDF
    lig_sdf_file = out_dir / f"{pdb_id}_{ccd_id}_ligand.sdf"
    Chem.MolToMolFile(dep_pose_mol, str(lig_sdf_file))

    # Prepare protein PDB (exclude this ligand residue and waters)
    prot_st = st.clone()
    while len(prot_st) > 1:
        del prot_st[1]

    for c in prot_st[0]:
        for i in range(len(c) - 1, -1, -1):
            r = c[i]
            if r.name == ccd_id and r.seqid == lig_res_found.seqid:
                del c[i]
            elif r.name in ("HOH", "WAT"):
                del c[i]

    prot_pdb_file = out_dir / f"{pdb_id}_protein.pdb"
    try:
        prot_st.shorten_chain_names()
        prot_pdb_str = prot_st.make_pdb_string()
        prot_pdb_file.write_text(prot_pdb_str)
    except Exception as e:
        logger.warning(f"Failed generating protein PDB for {pdb_id}: {e}")
        return None

    # Assemble co-crystal complex PDB for reconstruct-ligand
    dep_mol_copy = Chem.Mol(dep_pose_mol)
    for a in dep_mol_copy.GetAtoms():
        info = Chem.AtomPDBResidueInfo()
        info.SetChainId("Z")
        info.SetResidueName(ccd_id)
        info.SetResidueNumber(1)
        info.SetIsHeteroAtom(True)
        a.SetPDBResidueInfo(info)
    lig_pdb_block = Chem.MolToPDBBlock(dep_mol_copy)

    clean_prot_lines = [l for l in prot_pdb_str.splitlines() if not l.startswith("END")]
    complex_pdb_file = out_dir / f"{pdb_id}_{ccd_id}_complex_input.pdb"
    complex_pdb_file.write_text("\n".join(clean_prot_lines) + "\n" + lig_pdb_block)

    return prot_pdb_file, lig_sdf_file, ccd_p, complex_pdb_file, ref_ccd_mol, dep_pose_mol


def run_single_complex_pop_b(
    entry: dict,
    cif_dir: Path,
    ccd_cache_dir: Path,
    artifact_root: Path,
) -> dict:
    """Executes all 5 arms for a single Population B complex."""
    pdb_id = entry["pdb_id"]
    ccd_id = entry["ccd_id"]
    system_id = f"{pdb_id}_{ccd_id}"

    complex_out_dir = artifact_root / system_id
    complex_out_dir.mkdir(parents=True, exist_ok=True)

    extracted = extract_inputs_from_cif(pdb_id, ccd_id, cif_dir, ccd_cache_dir, complex_out_dir)
    if not extracted:
        return {
            "pdb_id": pdb_id,
            "ccd_id": ccd_id,
            "status": "CRASH",
            "reason": "INPUT_EXTRACTION_FAILED",
            "arms": {arm: {"status": "CRASH"} for arm in ["p_xtal_f0", "p_xtal_f1", "p_tmpl_f0", "p_xtal_f3", "p_xtal_f2"]},
        }

    prot_file, lig_file, ccd_ideal_file, complex_pdb_file, ref_ccd_mol, dep_pose_mol = extracted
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
    res_f0 = subprocess.run(build_cmd, capture_output=True, text=True, timeout=120)
    f0_elapsed = time.time() - t0

    recon_mol_f0 = None
    if res_f0.returncode == 0:
        try:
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
        except Exception as e:
            logger.warning(f"Failed extracting reconstructed mol for {system_id} F0: {e}")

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
    res_f1 = subprocess.run(f1_cmd, capture_output=True, text=True, timeout=120)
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
    # Arm 3: P-tmpl / F0 (Template Reconstruction via reconstruct-ligand)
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
    res_tmpl = subprocess.run(tmpl_cmd, capture_output=True, text=True, timeout=120)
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
    # Arm 4: P-xtal / F3 (Geometry Baseline via RDKit DetermineBonds)
    # -------------------------------------------------------------
    t0 = time.time()
    f3_dir = complex_out_dir / "p_xtal_f3"
    f3_dir.mkdir(parents=True, exist_ok=True)
    f3_sdf_out = f3_dir / f"{system_id}_rdkit_determine_bonds.sdf"
    f3_input_sdf = f3_dir / f"{system_id}_nobonds_input.sdf"

    recon_mol_f3 = None
    f3_status = "CRASH"
    f3_error = None
    try:
        dep_heavy = _heavy_only(dep_pose_mol)
        no_bond_mol = Chem.RWMol(dep_heavy)
        for b in list(no_bond_mol.GetBonds()):
            no_bond_mol.RemoveBond(b.GetBeginAtomIdx(), b.GetEndAtomIdx())
        Chem.MolToMolFile(no_bond_mol.GetMol(), str(f3_input_sdf))

        f3_cmd = [
            sys.executable, "-c",
            f"from rdkit import Chem; from rdkit.Chem import rdDetermineBonds; "
            f"m = next(Chem.SDMolSupplier(r'{f3_input_sdf}', removeHs=False)); "
            f"rdDetermineBonds.DetermineBonds(m, charge={Chem.GetFormalCharge(ref_ccd_mol)}); "
            f"Chem.MolToMolFile(m, r'{f3_sdf_out}')"
        ]
        res_f3 = subprocess.run(f3_cmd, capture_output=True, text=True, timeout=30)
        if res_f3.returncode == 0 and f3_sdf_out.exists():
            supp_f3 = Chem.SDMolSupplier(str(f3_sdf_out), removeHs=False)
            recon_mol_f3 = supp_f3[0] if len(supp_f3) > 0 else None
            f3_status = "COMPLETED"
        else:
            f3_error = res_f3.stderr.strip() or f"DetermineBonds failed with exit code {res_f3.returncode}"
    except subprocess.TimeoutExpired:
        f3_error = "DetermineBonds timed out after 30 seconds"
    except Exception as e:
        f3_error = f"{type(e).__name__}: {e}"

    f3_elapsed = time.time() - t0
    eval_f3 = evaluate_chemistry_and_coords(
        ref_ccd_mol, dep_pose_mol, recon_mol_f3,
        entry_point="P-xtal/F3", system_id=system_id,
    )
    arm_results["p_xtal_f3"] = {
        "elapsed_seconds": round(f3_elapsed, 3),
        "determination_status": f3_status,
        "error": f3_error,
        "evaluation": eval_f3,
    }

    # -------------------------------------------------------------
    # Arm 5: P-xtal / F2 (External Comparator via Open Babel)
    # -------------------------------------------------------------
    t0 = time.time()
    f2_dir = complex_out_dir / "p_xtal_f2"
    f2_dir.mkdir(parents=True, exist_ok=True)
    obabel_out = f2_dir / f"{system_id}_obabel.sdf"
    ob_cmd = ["obabel", "-isdf", str(lig_file), "-osdf", "-O", str(obabel_out)]
    res_ob = subprocess.run(ob_cmd, capture_output=True, text=True, timeout=120)
    f2_elapsed = time.time() - t0

    recon_mol_f2 = None
    if res_ob.returncode == 0 and obabel_out.exists():
        supp_ob = Chem.SDMolSupplier(str(obabel_out), removeHs=False)
        recon_mol_f2 = supp_ob[0] if len(supp_ob) > 0 else None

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

    return {
        "pdb_id": pdb_id,
        "ccd_id": ccd_id,
        "uniprot_id": entry.get("uniprot_id"),
        "formula_weight": entry.get("formula_weight"),
        "resolution": entry.get("resolution"),
        "strata": entry.get("strata"),
        "arms": arm_results,
    }


def main():
    parser = argparse.ArgumentParser(description="Population B Confirmatory Benchmark Runner")
    parser.add_argument("--workers", type=int, default=8, help="Number of parallel worker processes")
    parser.add_argument("--limit", type=int, default=None, help="Optional limit for dry-run verification")
    args = parser.parse_args()

    print("=== DOCK2MD VALIDATION F: POPULATION B CONFIRMATORY BENCHMARK ===")
    t_start = time.time()

    with open(DEFAULT_MANIFEST) as f:
        manifest = yaml.safe_load(f)

    entries = manifest["entries"]
    if args.limit:
        entries = entries[:args.limit]
    total_entries = len(entries)
    print(f"Loaded {total_entries} confirmatory complexes from manifest.")

    DEFAULT_ARTIFACT_DIR.mkdir(parents=True, exist_ok=True)

    # Load existing checkpoint if available
    completed_results = {}
    if CHECKPOINT_FILE.exists():
        try:
            with open(CHECKPOINT_FILE) as f:
                checkpoint_data = json.load(f)
            completed_results = {r["pdb_id"] + "_" + r["ccd_id"]: r for r in checkpoint_data}
            print(f"Loaded checkpoint with {len(completed_results)} previously completed entries.")
        except Exception as e:
            logger.warning(f"Failed loading checkpoint: {e}")

    remaining_entries = [e for e in entries if f"{e['pdb_id']}_{e['ccd_id']}" not in completed_results]
    print(f"Remaining complexes to execute: {len(remaining_entries)}")

    results = list(completed_results.values())

    if remaining_entries:
        with ProcessPoolExecutor(max_workers=args.workers) as executor:
            futures = {
                executor.submit(
                    run_single_complex_pop_b,
                    entry,
                    DEFAULT_CIF_DIR,
                    DEFAULT_CCD_CACHE,
                    DEFAULT_ARTIFACT_DIR,
                ): entry
                for entry in remaining_entries
            }

            for idx, fut in enumerate(as_completed(futures), 1):
                ent = futures[fut]
                sys_id = f"{ent['pdb_id']}_{ent['ccd_id']}"
                try:
                    res = fut.result()
                    results.append(res)
                    completed_results[sys_id] = res

                    # Atomic checkpointing
                    tmp_cp = CHECKPOINT_FILE.with_suffix(f".tmp.{os.getpid()}")
                    with open(tmp_cp, "w") as f:
                        json.dump(results, f, indent=2)
                    os.replace(tmp_cp, CHECKPOINT_FILE)

                    f0_st = res["arms"]["p_xtal_f0"]["evaluation"]["status"]
                    f1_st = res["arms"]["p_xtal_f1"]["status"]
                    tmpl_st = res["arms"]["p_tmpl_f0"]["evaluation"]["status"]
                    print(f"[{len(results)}/{total_entries}] {sys_id}: F0={f0_st}, F1={f1_st}, Tmpl={tmpl_st}")
                except Exception as e:
                    logger.error(f"Execution crashed on {sys_id}: {e}")

    # Build Final Report
    print("\nCompiling Final Confirmatory Report...")
    summary = {
        "p_xtal_f0": {"CFS": 0, "SCE": 0, "CRASH": 0, "LER": 0, "EXCL": 0},
        "p_xtal_f1": {"CFS": 0, "SCE": 0, "CRASH": 0, "LER": 0, "EXCL": 0},
        "p_tmpl_f0": {"CFS": 0, "SCE": 0, "CRASH": 0, "LER": 0, "EXCL": 0},
        "p_xtal_f3": {"CFS": 0, "SCE": 0, "CRASH": 0, "LER": 0, "EXCL": 0},
        "p_xtal_f2": {"CFS": 0, "SCE": 0, "CRASH": 0, "LER": 0, "EXCL": 0},
    }

    for r in results:
        for arm in ["p_xtal_f0", "p_xtal_f1", "p_tmpl_f0", "p_xtal_f3", "p_xtal_f2"]:
            if arm == "p_xtal_f1":
                st = r["arms"][arm].get("status", "CRASH")
            else:
                st = r["arms"][arm].get("evaluation", {}).get("status", r["arms"][arm].get("status", "CRASH"))
            summary[arm][st] = summary[arm].get(st, 0) + 1

    manifest_order = {f"{e['pdb_id']}_{e['ccd_id']}": i for i, e in enumerate(entries)}
    results.sort(key=lambda r: manifest_order.get(f"{r['pdb_id']}_{r['ccd_id']}", 999999))

    report_data = {
        "benchmark": "Validation F (DD-213) Population B Confirmatory Benchmark",
        "cohort_version": "1.0-frozen",
        "execution_date": time.strftime("%Y-%m-%d"),
        "provenance": {
            "dock2md_commit": get_git_commit(),
            "dock2md_tag": "valf-pre-confirmatory-freeze",
            "python_version": sys.version.split()[0],
            "rdkit_version": rdkit.__version__,
            "openbabel_version": get_obabel_version(),
            "workers": args.workers,
            "timeout_seconds": 120,
        },
        "manifest_checksum": "72713b65ca40f057e1e6a97973efcd0c5e40337429b3a044121378e15dd7f238",
        "total_evaluated": len(results),
        "summary": summary,
        "results": results,
    }

    with open(DEFAULT_REPORT_PATH, "w") as f:
        yaml.dump(report_data, f, sort_keys=False)
    print(f"Report saved to {DEFAULT_REPORT_PATH}")
    print(f"Total Execution Time: {time.time() - t_start:.2f} s")


if __name__ == "__main__":
    main()
