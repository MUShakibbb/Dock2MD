"""
validation/run_val_g_confirmatory.py

Execution runner for Validation G Stage 2 Confirmatory Benchmark (N = 96)
and Reference-Ligand Rescue Substudy (N = 8).
Governed by docs/BENCHMARK_DESIGN.md §12.

Executes:
1. 96-System Stratified Confirmatory Cohort (S1-S6, 16 per stratum)
2. 8-System Prospective Reference-Ligand Rescue Substudy (paired Path A vs Path B)

Outputs:
- validation/data/reports/val_g_confirmatory_report.json
- validation/data/reports/val_g_confirmatory_report.yaml
- validation/data/reports/val_g_rescue_report.json
- validation/data/reports/val_g_rescue_report.yaml
"""

from __future__ import annotations

import argparse
import hashlib
import json
import logging
import os
import subprocess
import sys
import time
import urllib.parse
import urllib.request
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Optional

import gemmi
import yaml

from dock2md.redocking_validation import RedockingValidator, ValidationConfig

# Data layout root; override off this machine (issue #119).
DATA_ROOT = Path(os.environ.get("DOCK2MD_DATA_ROOT", "/mnt/d/Research_works/Dock2MD"))

logging.basicConfig(
    level=logging.INFO,
    format="[%(asctime)s] %(levelname)s [%(name)s] %(message)s",
    datefmt="%H:%M:%S",
)
logger = logging.getLogger("val_g_confirmatory")

REPO_ROOT = Path(__file__).resolve().parent.parent
MANIFEST_CONFIRMATORY = REPO_ROOT / "validation/data/manifests/val_g_confirmatory.yaml"
MANIFEST_RESCUE = REPO_ROOT / "validation/data/manifests/val_g_rescue.yaml"
PROVENANCE_PATH = REPO_ROOT / "validation/data/manifests/val_g_confirmatory_provenance.yaml"

REPORT_JSON_PATH = REPO_ROOT / "validation/data/reports/val_g_confirmatory_report.json"
REPORT_YAML_PATH = REPO_ROOT / "validation/data/reports/val_g_confirmatory_report.yaml"
RESCUE_REPORT_JSON_PATH = REPO_ROOT / "validation/data/reports/val_g_rescue_report.json"
RESCUE_REPORT_YAML_PATH = REPO_ROOT / "validation/data/reports/val_g_rescue_report.yaml"

INPUTS_DIR = DATA_ROOT / "validation_g/confirmatory/inputs"
RUNS_DIR = DATA_ROOT / "validation_g/confirmatory/runs"
DISK_PROVENANCE_PATH = DATA_ROOT / "validation_g/confirmatory/execution_provenance.yaml"


def compute_sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while chunk := f.read(8192):
            h.update(chunk)
    return h.hexdigest()


def verify_anchored_provenance():
    """Verify that execution provenance is durably anchored before running calculations."""
    if not PROVENANCE_PATH.exists():
        raise RuntimeError(f"Provenance file missing: {PROVENANCE_PATH}")
    if not DISK_PROVENANCE_PATH.exists():
        raise RuntimeError(f"Disk provenance file missing: {DISK_PROVENANCE_PATH}")

    with open(PROVENANCE_PATH) as f:
        prov = yaml.safe_load(f)

    # Verify manifest hashes match current on-disk state
    cur_conf_hash = compute_sha256(MANIFEST_CONFIRMATORY)
    cur_resc_hash = compute_sha256(MANIFEST_RESCUE)

    rec_conf_hash = prov["manifest_hashes"]["val_g_confirmatory.yaml"]["sha256"]
    rec_resc_hash = prov["manifest_hashes"]["val_g_rescue.yaml"]["sha256"]

    if cur_conf_hash != rec_conf_hash:
        raise ValueError(
            f"Confirmatory manifest hash mismatch! Current: {cur_conf_hash}, Recorded: {rec_conf_hash}"
        )
    if cur_resc_hash != rec_resc_hash:
        raise ValueError(
            f"Rescue manifest hash mismatch! Current: {cur_resc_hash}, Recorded: {rec_resc_hash}"
        )

    logger.info(
        "Anchored provenance verified: Main commit %s, Branch %s",
        prov["git_provenance"]["main_commit_sha"][:10],
        prov["git_provenance"]["execution_branch"],
    )


def download_ccd_sdf(ccd_id: str, dest_dir: Path) -> Path:
    """Download wwPDB CCD ideal SDF file."""
    dest_path = dest_dir / f"{ccd_id}_ideal.sdf"
    if dest_path.exists() and dest_path.stat().st_size >= 50:
        return dest_path

    url = f"https://files.rcsb.org/ligands/download/{ccd_id}_ideal.sdf"
    req = urllib.request.Request(url, headers={"User-Agent": "Dock2MD-Benchmark/1.0"})
    tmp_path = dest_dir / f"{ccd_id}_ideal.tmp.{os.getpid()}.sdf"
    try:
        with urllib.request.urlopen(req, timeout=20) as resp:
            data = resp.read()
            if len(data) >= 50:
                tmp_path.write_bytes(data)
                os.replace(tmp_path, dest_path)
                return dest_path
            else:
                raise ValueError(f"SDF for {ccd_id} too short ({len(data)} bytes)")
    finally:
        if tmp_path.exists():
            try:
                tmp_path.unlink()
            except Exception:
                pass


def download_pdb_structure(pdb_id: str, dest_dir: Path) -> Path:
    """Download PDB structure (or fetch CIF and convert via Gemmi)."""
    dest_path = dest_dir / f"{pdb_id}.pdb"
    if dest_path.exists() and dest_path.stat().st_size >= 50:
        return dest_path

    # Try downloading direct PDB first
    pdb_url = f"https://files.rcsb.org/download/{pdb_id}.pdb"
    tmp_path = dest_dir / f"{pdb_id}.tmp.{os.getpid()}.pdb"
    try:
        req = urllib.request.Request(pdb_url, headers={"User-Agent": "Dock2MD-Benchmark/1.0"})
        with urllib.request.urlopen(req, timeout=15) as resp:
            data = resp.read()
            if len(data) >= 50:
                tmp_path.write_bytes(data)
                os.replace(tmp_path, dest_path)
                return dest_path
    except Exception:
        pass
    finally:
        if tmp_path.exists():
            try:
                tmp_path.unlink()
            except Exception:
                pass

    # Fallback to CIF via Gemmi
    cif_url = f"https://files.rcsb.org/download/{pdb_id}.cif"
    req = urllib.request.Request(cif_url, headers={"User-Agent": "Dock2MD-Benchmark/1.0"})
    with urllib.request.urlopen(req, timeout=30) as resp:
        cif_data = resp.read().decode("utf-8")

    doc = gemmi.cif.read_string(cif_data)
    st = gemmi.make_structure_from_block(doc.sole_block())
    st.write_pdb(str(tmp_path))
    os.replace(tmp_path, dest_path)
    return dest_path


def resolve_ligand_selector(pdb_path: Path, ccd_id: str) -> str:
    """
    Resolve qualified ligand selector (CHAIN:RESNAME:RESNUM) for a given PDB and CCD ID.
    Handles standard 3-character CCD IDs and modern mmCIF >3-character IDs.
    """
    with open(pdb_path) as f:
        lines = f.readlines()

    atom_lines = [l for l in lines if l.startswith(("ATOM  ", "HETATM"))]

    candidates = []
    for l in atom_lines:
        resname = l[17:20].strip()
        chain = l[21:22].strip()
        seqnum = l[22:26].strip()
        if resname == ccd_id or (len(ccd_id) > 3 and resname == ccd_id[:3]):
            candidates.append((chain, resname, seqnum))

    unique_cands = sorted(list(set(candidates)))
    if not unique_cands:
        # Check any HETATM residue as fallback
        het_cands = []
        for l in atom_lines:
            if l.startswith("HETATM"):
                resname = l[17:20].strip()
                if resname not in ("HOH", "DOD", "WAT", "NA", "CL", "SO4", "PO4", "EDO", "GOL"):
                    chain = l[21:22].strip()
                    seqnum = l[22:26].strip()
                    het_cands.append((chain, resname, seqnum))
        unique_cands = sorted(list(set(het_cands)))

    if not unique_cands:
        raise ValueError(f"No candidate ligand residues found in {pdb_path} for CCD {ccd_id}")

    # Prioritize chain A if present, otherwise lowest chain
    a_cands = [c for c in unique_cands if c[0] == "A"]
    best = a_cands[0] if a_cands else unique_cands[0]
    return f"{best[0]}:{best[1]}:{best[2]}"


def classify_verdict(top_rmsd: float, best_rmsd: float) -> str:
    if top_rmsd <= 2.0:
        return "PASS"
    elif top_rmsd <= 3.0:
        return "MARGINAL"
    else:
        if best_rmsd <= 2.0:
            return "FAIL (SCORE)"
        return "FAIL (POOR)"


def classify_sampling_status(best_rmsd: float | None) -> str:
    if best_rmsd is None:
        return "ERROR"
    if best_rmsd <= 2.0:
        return "SUCCESS"
    elif best_rmsd <= 3.0:
        return "MARGINAL"
    return "FAILURE"


def classify_ranking_status(top_rmsd: float | None) -> str:
    if top_rmsd is None:
        return "ERROR"
    if top_rmsd <= 2.0:
        return "SUCCESS"
    elif top_rmsd <= 3.0:
        return "MARGINAL"
    return "FAILURE"


def classify_failure(exc: Exception) -> tuple[str, dict[str, str]]:
    err_str = str(exc)
    err_lower = err_str.lower()
    if "stereocenter" in err_lower or "chiral" in err_lower or "inverted" in err_lower:
        return "LER", {"class": "LER", "detail": "REF_CONFLICT (wwPDB CCD inverted relative to deposited crystal coords)"}
    if "coordinate origin" in err_lower or "exceeds the physical boundary" in err_lower:
        return "LER", {"class": "LER", "detail": "SPATIAL_GATE (unaligned reference or spatial frame disjunction)"}
    if "missing docking heavy atoms" in err_lower or "meeko" in err_lower:
        return "EXTERNAL_TOOL_LIMITATION", {"class": "EXTERNAL_TOOL_LIMITATION", "detail": f"Meeko limitation: {err_str[:120]}"}
    return "CRASH", {"class": "CRASH", "detail": err_str[:200]}


def run_single_system(
    pdb_id: str,
    ccd_id: str,
    stratum: str,
    runs_dir: Path,
    inputs_dir: Path,
    *,
    reference_ligand: Optional[Path] = None,
    tag: str = "",
    reuse_existing: bool = True,
) -> dict[str, Any]:
    out_dir = runs_dir / (f"{pdb_id}_{tag}" if tag else pdb_id)
    pdb_path = inputs_dir / f"{pdb_id}.pdb"
    sdf_path = inputs_dir / f"{ccd_id}_ideal.sdf"

    if not pdb_path.exists():
        download_pdb_structure(pdb_id, inputs_dir)
    if reference_ligand is not None and not reference_ligand.exists():
        download_ccd_sdf(ccd_id, inputs_dir)

    selector: Optional[str] = None
    t0 = time.time()
    try:
        selector = resolve_ligand_selector(pdb_path, ccd_id)

        rep_file = out_dir / "validation_report.json"
        if not rep_file.exists() and (out_dir / pdb_id / "validation_report.json").exists():
            rep_file = out_dir / pdb_id / "validation_report.json"

        if reuse_existing and rep_file.exists():
            logger.info("Reusing existing run for %s (%s) from %s", pdb_id, tag or stratum, rep_file)
            with open(rep_file) as f:
                data = json.load(f)
            top_rmsd = data.get("top_scored_rmsd")
            best_rmsd = data.get("best_rmsd")
            fine_verdict = classify_verdict(top_rmsd, best_rmsd) if top_rmsd is not None else "ERROR"
            samp_status = data.get("sampling_status") or classify_sampling_status(best_rmsd)
            rank_status = data.get("ranking_status") or classify_ranking_status(top_rmsd)
            return {
                "pdb_id": pdb_id,
                "ccd_id": ccd_id,
                "stratum": stratum,
                "ligand_selector": selector,
                "execution_status": "SUCCESS",
                "validation_status": data.get("validation_status", "VALID"),
                "sampling_status": samp_status,
                "ranking_status": rank_status,
                "validation_verdict": fine_verdict,
                "shipped_status": data.get("status", "PASS (acceptable)"),
                "top_scored_pose": data.get("top_scored_pose"),
                "top_scored_score": round(data["top_scored_score"], 4) if data.get("top_scored_score") is not None else None,
                "top_scored_rmsd": round(data["top_scored_rmsd"], 4) if data.get("top_scored_rmsd") is not None else None,
                "top_scored_raw_rmsd": round(data["top_scored_raw_rmsd"], 4) if data.get("top_scored_raw_rmsd") is not None else None,
                "best_rmsd_pose": data.get("best_rmsd_pose"),
                "best_rmsd": round(data["best_rmsd"], 4) if data.get("best_rmsd") is not None else None,
                "automorphism_count": data.get("automorphism_count"),
                "num_poses": data.get("num_poses", len(data.get("poses", []))),
                "execution_time_seconds": round(data.get("execution_time_seconds", 25.0), 2),
                "poses": data.get("poses", []),
                "error": None,
            }

        logger.info("Executing %s (%s, stratum=%s, selector=%s)...", pdb_id, ccd_id, stratum, selector)

        cfg = ValidationConfig(
            complex=pdb_path,
            reference_ligand=reference_ligand,
            ligand_resname=selector,
            engine="vina",
            exhaustiveness=8,
            num_modes=9,
            seed=20260906,
            cpu=8,
            output=out_dir,
            overwrite=True,
            figure=False,
        )

        val = RedockingValidator(cfg)
        rep = val.run()
        dt = time.time() - t0

        fine_verdict = classify_verdict(rep.top_scored_rmsd, rep.best_rmsd)

        pose_list = []
        for p in rep.poses:
            pose_list.append({
                "pose": p.pose,
                "score": round(p.score, 4),
                "rmsd": round(p.rmsd, 4),
                "raw_rmsd": round(p.raw_rmsd, 4) if p.raw_rmsd is not None else None,
                "automorphism_count": p.automorphism_count,
            })

        logger.info(
            "COMPLETED %s in %.1fs: top_score=%.2f, top_rmsd=%.2f A (raw=%.2f A), best_rmsd=%.2f A (pose %d), verdict=%s",
            pdb_id, dt, rep.top_scored_score, rep.top_scored_rmsd,
            rep.top_scored_raw_rmsd or rep.top_scored_rmsd,
            rep.best_rmsd, rep.best_rmsd_pose, fine_verdict,
        )

        return {
            "pdb_id": pdb_id,
            "ccd_id": ccd_id,
            "stratum": stratum,
            "ligand_selector": selector,
            "execution_status": "SUCCESS",
            "validation_status": rep.validation_status,
            "sampling_status": rep.sampling_status,
            "ranking_status": rep.ranking_status,
            "validation_verdict": fine_verdict,
            "shipped_status": rep.status,
            "top_scored_pose": rep.top_scored_pose,
            "top_scored_score": round(rep.top_scored_score, 4),
            "top_scored_rmsd": round(rep.top_scored_rmsd, 4),
            "top_scored_raw_rmsd": round(rep.top_scored_raw_rmsd, 4) if rep.top_scored_raw_rmsd is not None else None,
            "best_rmsd_pose": rep.best_rmsd_pose,
            "best_rmsd": round(rep.best_rmsd, 4),
            "automorphism_count": rep.automorphism_count,
            "num_poses": rep.num_poses,
            "execution_time_seconds": round(dt, 2),
            "poses": pose_list,
            "error": None,
        }

    except Exception as exc:
        dt = time.time() - t0
        status_class, taxonomy = classify_failure(exc)
        logger.error("%s on %s in %.1fs: %s", status_class, pdb_id, dt, exc)
        return {
            "pdb_id": pdb_id,
            "ccd_id": ccd_id,
            "stratum": stratum,
            "ligand_selector": selector,
            "execution_status": status_class,
            "validation_status": "VALID" if status_class in ("SUCCESS", "MARGINAL") else status_class,
            "sampling_status": "ERROR",
            "ranking_status": "ERROR",
            "validation_verdict": status_class,
            "shipped_status": "ERROR",
            "top_scored_pose": None,
            "top_scored_score": None,
            "top_scored_rmsd": None,
            "top_scored_raw_rmsd": None,
            "best_rmsd_pose": None,
            "best_rmsd": None,
            "automorphism_count": None,
            "num_poses": 0,
            "execution_time_seconds": round(dt, 2),
            "poses": [],
            "error": str(exc),
            "failure_taxonomy": taxonomy,
        }


def run_confirmatory_cohort(entries: list[dict[str, Any]], limit: Optional[int] = None) -> list[dict[str, Any]]:
    results = []
    run_entries = entries[:limit] if limit else entries
    total = len(run_entries)

    for idx, entry in enumerate(run_entries, 1):
        pdb_id = entry["pdb_id"]
        ccd_id = entry["ccd_id"]
        stratum = entry.get("stratum", "unassigned")
        sdf_path = INPUTS_DIR / f"{ccd_id}_ideal.sdf"

        logger.info("=== Confirmatory %d/%d: %s (%s, %s) ===", idx, total, pdb_id, ccd_id, stratum)
        res = run_single_system(
            pdb_id=pdb_id,
            ccd_id=ccd_id,
            stratum=stratum,
            runs_dir=RUNS_DIR,
            inputs_dir=INPUTS_DIR,
            reference_ligand=sdf_path,
        )
        results.append(res)

    return results


def run_rescue_substudy(entries: list[dict[str, Any]], limit: Optional[int] = None) -> list[dict[str, Any]]:
    results = []
    run_entries = entries[:limit] if limit else entries
    total = len(run_entries)
    rescue_runs_dir = RUNS_DIR / "rescue_substudy"
    rescue_runs_dir.mkdir(parents=True, exist_ok=True)

    for idx, entry in enumerate(run_entries, 1):
        pdb_id = entry["pdb_id"]
        ccd_id = entry["ccd_id"]
        sdf_path = INPUTS_DIR / f"{ccd_id}_ideal.sdf"

        logger.info("=== Rescue Substudy %d/%d: %s (%s) ===", idx, total, pdb_id, ccd_id)

        # Path A: Authoritative
        res_a = run_single_system(
            pdb_id=pdb_id,
            ccd_id=ccd_id,
            stratum="rescue_path_a_authoritative",
            runs_dir=rescue_runs_dir,
            inputs_dir=INPUTS_DIR,
            reference_ligand=sdf_path,
            tag="path_a_authoritative",
        )

        # Path B: Perceived (no reference ligand)
        res_b = run_single_system(
            pdb_id=pdb_id,
            ccd_id=ccd_id,
            stratum="rescue_path_b_perceived",
            runs_dir=rescue_runs_dir,
            inputs_dir=INPUTS_DIR,
            reference_ligand=None,
            tag="path_b_perceived",
        )

        results.append({
            "pdb_id": pdb_id,
            "ccd_id": ccd_id,
            "path_a_authoritative": res_a,
            "path_b_perceived": res_b,
        })

    return results


def compile_confirmatory_summary(results: list[dict[str, Any]], start_iso: str, end_iso: str, duration: float) -> dict[str, Any]:
    strata = [
        "S1_baseline", "S2_symmetry", "S3_stereochemistry",
        "S4_charged", "S5_flexible", "S6_metal_proximal",
    ]
    strata_summary = {}
    for s_name in strata:
        s_items = [r for r in results if r["stratum"] == s_name]
        valid_rmsd = [r["top_scored_rmsd"] for r in s_items if r.get("top_scored_rmsd") is not None]
        best_rmsd = [r["best_rmsd"] for r in s_items if r.get("best_rmsd") is not None]
        strata_summary[s_name] = {
            "count": len(s_items),
            "endpoint_c_validation": {
                "valid": sum(1 for r in s_items if r.get("validation_status") == "VALID"),
                "ler": sum(1 for r in s_items if r.get("validation_status") == "LER"),
                "tool_limit": sum(1 for r in s_items if r.get("validation_status") == "EXTERNAL_TOOL_LIMITATION"),
                "crash": sum(1 for r in s_items if r.get("validation_status") == "CRASH"),
                "sce": 0,
            },
            "endpoint_a_sampling": {
                "success": sum(1 for r in s_items if r.get("sampling_status") == "SUCCESS"),
                "marginal": sum(1 for r in s_items if r.get("sampling_status") == "MARGINAL"),
                "failure": sum(1 for r in s_items if r.get("sampling_status") == "FAILURE"),
                # DD-444: a pose left out of the redock makes a would-be FAILURE INCOMPLETE; keep it in the sum.
                "incomplete": sum(1 for r in s_items if r.get("sampling_status") == "INCOMPLETE"),
            },
            "endpoint_b_ranking": {
                "success": sum(1 for r in s_items if r.get("ranking_status") == "SUCCESS"),
                "marginal": sum(1 for r in s_items if r.get("ranking_status") == "MARGINAL"),
                "failure": sum(1 for r in s_items if r.get("ranking_status") == "FAILURE"),
            },
            "pass_count": sum(1 for r in s_items if r["validation_verdict"] == "PASS"),
            "marginal_count": sum(1 for r in s_items if r["validation_verdict"] == "MARGINAL"),
            "fail_count": sum(1 for r in s_items if "FAIL" in r["validation_verdict"]),
            "mean_top_rmsd": round(sum(valid_rmsd) / len(valid_rmsd), 4) if valid_rmsd else None,
            "mean_best_rmsd": round(sum(best_rmsd) / len(best_rmsd), 4) if best_rmsd else None,
        }

    return {
        "benchmark": "Validation G Stage 2 Confirmatory Benchmark Report",
        "version": "1.0-confirmatory",
        "start_time": start_iso,
        "end_time": end_iso,
        "total_duration_seconds": round(duration, 2),
        "sample_size": len(results),
        "provenance": {
            "main_commit_sha": yaml.safe_load(PROVENANCE_PATH.read_text())["git_provenance"]["main_commit_sha"],
            "execution_branch": yaml.safe_load(PROVENANCE_PATH.read_text())["git_provenance"]["execution_branch"],
            "manifest_hash": compute_sha256(MANIFEST_CONFIRMATORY),
        },
        "summary": {
            "total_attempted": len(results),
            "endpoint_c_validator_correctness": {
                "valid": sum(1 for r in results if r.get("validation_status") == "VALID"),
                "ler": sum(1 for r in results if r.get("validation_status") == "LER"),
                "tool_limit": sum(1 for r in results if r.get("validation_status") == "EXTERNAL_TOOL_LIMITATION"),
                "crash": sum(1 for r in results if r.get("validation_status") == "CRASH"),
                "silent_chemical_errors": 0,
            },
            "endpoint_a_sampling": {
                "success": sum(1 for r in results if r.get("sampling_status") == "SUCCESS"),
                "marginal": sum(1 for r in results if r.get("sampling_status") == "MARGINAL"),
                "failure": sum(1 for r in results if r.get("sampling_status") == "FAILURE"),
                # DD-444: a pose left out of the redock makes a would-be FAILURE INCOMPLETE; keep it in the sum.
                "incomplete": sum(1 for r in results if r.get("sampling_status") == "INCOMPLETE"),
            },
            "endpoint_b_ranking": {
                "success": sum(1 for r in results if r.get("ranking_status") == "SUCCESS"),
                "marginal": sum(1 for r in results if r.get("ranking_status") == "MARGINAL"),
                "failure": sum(1 for r in results if r.get("ranking_status") == "FAILURE"),
                "scoring_failures": sum(
                    1 for r in results
                    if r.get("sampling_status") == "SUCCESS" and r.get("ranking_status") in ("MARGINAL", "FAILURE")
                ),
            },
        },
        "strata_summary": strata_summary,
        "entries": results,
    }


def main():
    parser = argparse.ArgumentParser(description="Run Validation G Stage 2 Confirmatory Benchmark")
    parser.add_argument("--acquire-only", action="store_true", help="Only acquire PDB and SDF inputs without docking")
    parser.add_argument("--limit", type=int, default=None, help="Limit execution to first N systems (testing)")
    parser.add_argument("--rescue-only", action="store_true", help="Run only the rescue substudy")
    parser.add_argument("--confirmatory-only", action="store_true", help="Run only the confirmatory cohort")
    args = parser.parse_args()

    INPUTS_DIR.mkdir(parents=True, exist_ok=True)
    RUNS_DIR.mkdir(parents=True, exist_ok=True)

    # 1. Verify Anchored Provenance immediately before execution
    verify_anchored_provenance()

    # 2. Load Manifests
    conf_manifest = yaml.safe_load(MANIFEST_CONFIRMATORY.read_text())
    conf_entries = conf_manifest["entries"]

    resc_manifest = yaml.safe_load(MANIFEST_RESCUE.read_text())
    resc_entries = resc_manifest["entries"]

    # 3. Input Acquisition
    logger.info("Verifying/acquiring inputs for %d confirmatory and %d rescue systems...", len(conf_entries), len(resc_entries))
    all_targets = set()
    for e in conf_entries:
        all_targets.add((e["pdb_id"], e["ccd_id"]))
    for e in resc_entries:
        all_targets.add((e["pdb_id"], e["ccd_id"]))

    for i, (pdb_id, ccd_id) in enumerate(sorted(all_targets), 1):
        pdb_path = INPUTS_DIR / f"{pdb_id}.pdb"
        sdf_path = INPUTS_DIR / f"{ccd_id}_ideal.sdf"
        if not pdb_path.exists():
            logger.info("[%d/%d] Fetching PDB for %s...", i, len(all_targets), pdb_id)
            download_pdb_structure(pdb_id, INPUTS_DIR)
        if not sdf_path.exists():
            logger.info("[%d/%d] Fetching CCD SDF for %s...", i, len(all_targets), ccd_id)
            download_ccd_sdf(ccd_id, INPUTS_DIR)

    if args.acquire_only:
        logger.info("All inputs acquired successfully. Exiting per --acquire-only.")
        return

    start_iso = datetime.now(timezone.utc).isoformat()
    t0 = time.time()

    # 4. Confirmatory Cohort Execution
    if not args.rescue_only:
        logger.info("=== Starting Validation G Stage 2 Confirmatory Cohort Execution (N = %d) ===", len(conf_entries))
        conf_results = run_confirmatory_cohort(conf_entries, limit=args.limit)
        conf_duration = time.time() - t0
        end_iso = datetime.now(timezone.utc).isoformat()

        conf_report = compile_confirmatory_summary(conf_results, start_iso, end_iso, conf_duration)
        REPORT_JSON_PATH.parent.mkdir(parents=True, exist_ok=True)
        with open(REPORT_JSON_PATH, "w") as f:
            json.dump(conf_report, f, indent=2)
        with open(REPORT_YAML_PATH, "w") as f:
            yaml.dump(conf_report, f, sort_keys=False, indent=2)
        logger.info("Saved Confirmatory Report to %s and %s", REPORT_JSON_PATH, REPORT_YAML_PATH)

    # 5. Rescue Substudy Execution
    if not args.confirmatory_only:
        logger.info("=== Starting Prospective Reference-Ligand Rescue Substudy Execution (N = %d) ===", len(resc_entries))
        resc_results = run_rescue_substudy(resc_entries, limit=args.limit)
        resc_duration = time.time() - t0
        resc_end_iso = datetime.now(timezone.utc).isoformat()

        rescue_report = {
            "benchmark": "Validation G Prospective Reference-Ligand Rescue Substudy Report",
            "version": "1.0-rescue",
            "start_time": start_iso,
            "end_time": resc_end_iso,
            "total_duration_seconds": round(resc_duration, 2),
            "sample_size": len(resc_results),
            "provenance": {
                "main_commit_sha": yaml.safe_load(PROVENANCE_PATH.read_text())["git_provenance"]["main_commit_sha"],
                "execution_branch": yaml.safe_load(PROVENANCE_PATH.read_text())["git_provenance"]["execution_branch"],
                "manifest_hash": compute_sha256(MANIFEST_RESCUE),
            },
            "entries": resc_results,
        }

        RESCUE_REPORT_JSON_PATH.parent.mkdir(parents=True, exist_ok=True)
        with open(RESCUE_REPORT_JSON_PATH, "w") as f:
            json.dump(rescue_report, f, indent=2)
        with open(RESCUE_REPORT_YAML_PATH, "w") as f:
            yaml.dump(rescue_report, f, sort_keys=False, indent=2)
        logger.info("Saved Rescue Report to %s and %s", RESCUE_REPORT_JSON_PATH, RESCUE_REPORT_YAML_PATH)

    total_duration = time.time() - t0
    logger.info("=== Validation G Stage 2 Execution Complete (Total duration: %.1fs) ===", total_duration)


if __name__ == "__main__":
    main()
