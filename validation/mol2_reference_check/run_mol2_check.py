"""Study N1 driver: DD-479 MOL2 reference stereochemistry validation on the 138 registry entries.

Protocol: docs/validation/MOL2_REFERENCE_STEREOGATE_PROTOCOL_2026-11-18.md

Converts each unique CCD ideal SDF in the 138-entry discrepancy registry to MOL2 via
Open Babel, evaluates an independent converter fidelity gate BEFORE invoking Dock2MD,
executes ``dock2md build`` with the MOL2 reference across all 138 entries, and writes
``mol2_builds.json`` plus a ``gated_builds.json`` compatible with ``run_t4.py``.

Usage:
    PYTHONNOUSERSITE=1 PYTHONPATH=<WT>/src python validation/mol2_reference_check/run_mol2_check.py \
        --out-dir <new dir> --obabel /home/mushakibbb/miniconda3/envs/dock2md/bin/obabel [--workers 8]
"""

from __future__ import annotations

import argparse
import json
import os
import shutil
import subprocess
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import yaml
from rdkit import Chem

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[1]
STEREO_DIR = REPO_ROOT / "validation" / "independent_stereo_check"
sys.path.insert(0, str(STEREO_DIR))

import run_gated_builds as rgb  # noqa: E402
import stereo_routes as sr  # noqa: E402

DATA_ROOT = Path(os.environ.get("DOCK2MD_DATA_ROOT", "/mnt/d/Research_works/Dock2MD"))
REGISTRY_DIR = DATA_ROOT / "validation_f" / "discrepancy_registry"
CCD_CACHE = DATA_ROOT / "benchmark_data" / "validation_f" / "ccd" / "cache"
MANIFEST = REPO_ROOT / "validation" / "data" / "manifests" / "validation_f_population_b_discrepancies.yaml"
TIMEOUT_S = 120


def _obabel_inchi_from_file(path: Path, obabel: str) -> str:
    r = subprocess.run([obabel, str(path), "-oinchi"], capture_output=True, text=True, timeout=60)
    for ln in r.stdout.splitlines():
        if ln.startswith("InChI="):
            return ln.strip()
    raise RuntimeError(f"obabel returned no InChI (rc={r.returncode}): {r.stderr.strip()[:200]}")


def _exc_class(text: str) -> str:
    for ln in text.splitlines():
        if ln.startswith("DOCK2MD_OUTCOME:"):
            parts = ln.split()
            return parts[-1] if len(parts) >= 3 else ""
    return ""


def convert_and_gate_ccd(ccd_id: str, mol2_dir: Path, obabel: str) -> dict:
    """Convert `<ccd_id>_ideal.sdf` -> `.mol2` and verify independent preservation."""
    sdf_src = CCD_CACHE / f"{ccd_id}_ideal.sdf"
    sdf_dst = mol2_dir / f"{ccd_id}_ideal.sdf"
    mol2_dst = mol2_dir / f"{ccd_id}_ideal.mol2"
    shutil.copyfile(sdf_src, sdf_dst)

    rec: dict = {
        "ccd_id": ccd_id,
        "sdf_sha256": rgb.sha256(sdf_dst),
        "mol2_file": str(mol2_dst),
    }

    conv = subprocess.run([obabel, str(sdf_dst), "-O", str(mol2_dst)], capture_output=True, text=True, timeout=60)
    rec["obabel_rc"] = conv.returncode
    rec["obabel_stderr"] = conv.stderr.strip()[:300]
    if conv.returncode != 0 or not mol2_dst.exists() or mol2_dst.stat().st_size == 0:
        rec["converter_valid"] = False
        rec["converter_failure_reason"] = f"obabel_convert_failed (rc={conv.returncode})"
        return rec
    rec["mol2_sha256"] = rgb.sha256(mol2_dst)

    # Independent RDKit MOL2 parse checks (unsanitized coordinate/graph read + sanitized read)
    mol2_raw = Chem.MolFromMol2File(str(mol2_dst), removeHs=False, sanitize=False)
    mol2_san = Chem.MolFromMol2File(str(mol2_dst), removeHs=False, sanitize=True)
    rec["rdkit_mol2_raw_ok"] = mol2_raw is not None
    rec["rdkit_mol2_sanitized_ok"] = mol2_san is not None
    if mol2_raw is None:
        rec["converter_valid"] = False
        rec["converter_failure_reason"] = "rdkit_MolFromMol2File_returned_None"
        return rec

    try:
        ref_sdf = sr.read_ccd_ideal(sdf_dst)
        raw_sdf_heavy = sr.read_coordinates(sdf_dst)
        mol2_heavy = Chem.RemoveAllHs(mol2_raw, sanitize=False)
    except Exception as exc:  # noqa: BLE001
        rec["converter_valid"] = False
        rec["converter_failure_reason"] = f"read_error: {type(exc).__name__}: {exc}"[:240]
        return rec

    rec["sdf_n_heavy"] = ref_sdf.GetNumAtoms()
    rec["mol2_n_heavy"] = mol2_heavy.GetNumAtoms()

    # Independent InChI check directly on the converted .mol2 vs source .sdf
    try:
        sdf_inchi = _obabel_inchi_from_file(sdf_dst, obabel)
        mol2_inchi = _obabel_inchi_from_file(mol2_dst, obabel)
        direct_inchi = {"sdf": sdf_inchi, "mol2": mol2_inchi, **sr.compare_inchi(sdf_inchi, mol2_inchi)}
    except Exception as exc:  # noqa: BLE001
        direct_inchi = {"verdict": "route_error", "why": f"{type(exc).__name__}: {exc}"[:200]}
    rec["direct_mol2_vs_sdf_inchi"] = direct_inchi

    # Heavy-atom 3D stereo + placement comparison via stereo_routes
    self_eval = sr.evaluate(ref_sdf, raw_sdf_heavy, obabel).as_dict()
    mol2_eval = sr.evaluate(ref_sdf, mol2_heavy, obabel).as_dict()
    rec["sdf_self_eval"] = self_eval
    rec["mol2_eval"] = mol2_eval

    r1_self = self_eval["R1_rdkit"]["verdict"]
    r3_self = self_eval["R3_openbabel"]["verdict"]
    r1_mol2 = mol2_eval["R1_rdkit"]["verdict"]
    r3_mol2 = mol2_eval["R3_openbabel"]["verdict"]

    bad_verdicts = {"stereo_differs", "not_assessable", "route_error"}
    reasons = []
    if mol2_heavy.GetNumAtoms() != ref_sdf.GetNumAtoms():
        reasons.append(f"heavy_count {mol2_heavy.GetNumAtoms()} != {ref_sdf.GetNumAtoms()}")
    if direct_inchi.get("verdict") != "same":
        reasons.append(f"direct_inchi={direct_inchi.get('verdict')}")
    if r1_mol2 != r1_self or r1_mol2 in bad_verdicts:
        reasons.append(f"R1={r1_mol2} (self={r1_self})")
    if r3_mol2 != r3_self or r3_mol2 in bad_verdicts:
        reasons.append(f"R3={r3_mol2} (self={r3_self})")

    rec["converter_valid"] = not reasons
    rec["converter_failure_reason"] = "; ".join(reasons)
    return rec


def run_case(entry: dict, mol2_dir: Path, gated_root: Path, converter_rec: dict) -> dict:
    sid = f"{entry['pdb_id']}_{entry['ccd_id']}"
    src = REGISTRY_DIR / sid
    case = gated_root / sid
    case.mkdir(parents=True, exist_ok=False)
    prot = case / f"{entry['pdb_id']}_protein.pdb"
    lig = case / f"{sid}_ligand.sdf"
    ccd_mol2 = case / f"{entry['ccd_id']}_ideal.mol2"
    shutil.copyfile(src / f"{entry['pdb_id']}_protein.pdb", prot)
    shutil.copyfile(src / f"{sid}_ligand.sdf", lig)
    shutil.copyfile(mol2_dir / f"{entry['ccd_id']}_ideal.mol2", ccd_mol2)
    out_dir = case / "build"
    out_dir.mkdir()

    cmd = [
        sys.executable, "-m", "dock2md", "build",
        "-r", str(prot), "-d", str(lig), "-l", str(ccd_mol2),
        "--engine", "generic", "--mode", "md", "--include-hetatm", "--overwrite",
        "-o", str(out_dir),
    ]
    env = dict(os.environ)
    env["PYTHONPATH"] = str(REPO_ROOT / "src")
    env["PATH"] = str(Path(sys.executable).parent) + os.pathsep + env.get("PATH", "")
    env["PYTHONNOUSERSITE"] = "1"

    t0 = time.time()
    timed_out = False
    try:
        r = subprocess.run(cmd, capture_output=True, text=True, timeout=TIMEOUT_S, env=env)
        rc, stdout, stderr = r.returncode, r.stdout, r.stderr
    except subprocess.TimeoutExpired as exc:
        timed_out, rc = True, -9
        stdout = (exc.stdout or b"").decode(errors="replace") if isinstance(exc.stdout, bytes) else (exc.stdout or "")
        stderr = (exc.stderr or b"").decode(errors="replace") if isinstance(exc.stderr, bytes) else (exc.stderr or "")
    wall = round(time.time() - t0, 1)
    (case / "stdout.log").write_text(stdout)
    (case / "stderr.log").write_text(stderr)
    full_text = stdout + "\n" + stderr
    outcome = [ln for ln in full_text.splitlines() if ln.startswith("DOCK2MD_OUTCOME")]
    complex_pdbs = sorted(str(p.relative_to(case)) for p in out_dir.glob("*complex.pdb"))
    cls = rgb.classify(rc, full_text, timed_out, bool(complex_pdbs))
    return {
        "system": sid,
        "pdb_id": entry["pdb_id"],
        "ccd_id": entry["ccd_id"],
        "command": " ".join(cmd),
        "returncode": rc,
        "wall_s": wall,
        "timed_out": timed_out,
        "class": cls,
        "exc_class": _exc_class(full_text) if rc != 0 else "",
        "outcome_marker": outcome,
        "complex_pdbs": complex_pdbs,
        "message_tail": (stderr.strip().splitlines() or stdout.strip().splitlines() or [""])[-1][:300],
        "converter_valid": converter_rec["converter_valid"],
        "converter_failure_reason": converter_rec.get("converter_failure_reason", ""),
        "input_sha256": {
            "protein": rgb.sha256(prot),
            "ligand": rgb.sha256(lig),
            "ccd_ideal_mol2": rgb.sha256(ccd_mol2),
        },
    }


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-dir", required=True, type=Path)
    ap.add_argument("--obabel", default="/home/mushakibbb/miniconda3/envs/dock2md/bin/obabel")
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--limit", type=int, default=None, help="pilot only; not a study result")
    a = ap.parse_args()

    if a.out_dir.exists() and any(a.out_dir.iterdir()):
        print(f"REFUSED: {a.out_dir} exists and is not empty; use a new directory.", file=sys.stderr)
        return 2

    sys.path.insert(0, str(REPO_ROOT / "src"))
    import dock2md
    if not str(Path(dock2md.__file__).resolve()).startswith(str(REPO_ROOT / "src")):
        print(f"REFUSED: dock2md imported from {dock2md.__file__}, not {REPO_ROOT / 'src'}.", file=sys.stderr)
        return 2
    src_diff = subprocess.run(
        ["git", "diff", "6d2b94f283eb90c2096c3a415abf8de9fab732ae", "--stat", "--", "src"],
        cwd=REPO_ROOT, capture_output=True, text=True,
    ).stdout.strip()
    if src_diff:
        print(f"REFUSED: src/ differs from 6d2b94f2:\n{src_diff}", file=sys.stderr)
        return 2

    a.out_dir.mkdir(parents=True, exist_ok=True)
    mol2_dir = a.out_dir / "mol2_refs"
    gated_root = a.out_dir / "mol2_gated"
    mol2_dir.mkdir(parents=True, exist_ok=True)
    gated_root.mkdir(parents=True, exist_ok=True)

    entries = yaml.safe_load(MANIFEST.read_text())["entries"]
    if a.limit:
        entries = entries[: a.limit]

    t0 = time.time()
    unique_ccds = sorted({e["ccd_id"] for e in entries})
    converter_records: dict[str, dict] = {}
    print(f"Stage 1: Converting & gating {len(unique_ccds)} unique CCD ideals -> MOL2...", flush=True)
    with ProcessPoolExecutor(max_workers=a.workers) as ex:
        futs = {ex.submit(convert_and_gate_ccd, ccd, mol2_dir, a.obabel): ccd for ccd in unique_ccds}
        for f in as_completed(futs):
            ccd = futs[f]
            try:
                rec = f.result()
            except Exception as exc:  # noqa: BLE001
                rec = {
                    "ccd_id": ccd,
                    "converter_valid": False,
                    "converter_failure_reason": f"worker_exception: {type(exc).__name__}: {exc}"[:240],
                }
            converter_records[ccd] = rec
            if not rec["converter_valid"]:
                print(f"  CONVERTER EXCLUDED {ccd}: {rec['converter_failure_reason']}", flush=True)

    n_conv_ok = sum(1 for r in converter_records.values() if r["converter_valid"])
    print(f"Converter gate: {n_conv_ok}/{len(unique_ccds)} unique CCDs valid.", flush=True)

    print(f"Stage 2: Running dock2md build with .mol2 references across {len(entries)} entries...", flush=True)
    results, errors = [], []
    with ProcessPoolExecutor(max_workers=a.workers) as ex:
        futs = {
            ex.submit(run_case, e, mol2_dir, gated_root, converter_records[e["ccd_id"]]): e
            for e in entries
        }
        for f in as_completed(futs):
            e = futs[f]
            try:
                rec = f.result()
                results.append(rec)
                print(
                    f"[{len(results)}/{len(entries)}] {rec['system']}: {rec['class']} "
                    f"{rec['exc_class']} conv={rec['converter_valid']} {rec['wall_s']}s",
                    flush=True,
                )
            except Exception as exc:  # noqa: BLE001
                errors.append({"system": f"{e['pdb_id']}_{e['ccd_id']}", "error": f"{type(exc).__name__}: {exc}"[:400]})
                print(f"ERROR {e['pdb_id']}_{e['ccd_id']}: {exc}", flush=True)

    order = {f"{e['pdb_id']}_{e['ccd_id']}": i for i, e in enumerate(entries)}
    results.sort(key=lambda r: order[r["system"]])
    head = subprocess.run(["git", "rev-parse", "HEAD"], cwd=REPO_ROOT, capture_output=True, text=True).stdout.strip()
    dirty = bool(subprocess.run(["git", "status", "--porcelain", "--", "src"], cwd=REPO_ROOT, capture_output=True, text=True).stdout.strip())
    summary = {c: sum(1 for r in results if r["class"] == c) for c in sorted({r["class"] for r in results})}

    mol2_payload = {
        "study": "N1: DD-479 MOL2 reference stereochemistry validation on the 138 registry cases",
        "tree_sha": head,
        "src_dirty": dirty,
        "dock2md_file": dock2md.__file__,
        "dock2md_version": getattr(dock2md, "__version__", None),
        "python": sys.version.split()[0],
        "openbabel_version": sr.obabel_version(a.obabel),
        "obabel_path": a.obabel,
        "manifest_sha256": rgb.sha256(MANIFEST),
        "script_sha256": rgb.sha256(Path(__file__)),
        "wall_s": round(time.time() - t0, 1),
        "n_unique_ccds": len(unique_ccds),
        "n_unique_ccds_converter_valid": n_conv_ok,
        "n_entries": len(entries),
        "n_entries_converter_valid": sum(1 for r in results if r["converter_valid"]),
        "n_results": len(results),
        "worker_errors": errors,
        "summary": summary,
        "converter_records": converter_records,
        "results": results,
    }
    (gated_root / "gated_builds.json").write_text(json.dumps(mol2_payload, indent=2))
    (a.out_dir / "mol2_builds.json").write_text(json.dumps(mol2_payload, indent=2))
    print(json.dumps({"summary": summary, "converter_valid_entries": mol2_payload["n_entries_converter_valid"], "worker_errors": len(errors)}, indent=2))
    return 0 if not errors and len(results) == len(entries) else 1


if __name__ == "__main__":
    raise SystemExit(main())
