"""Run the geometry-gated ``dock2md build`` on the 138 registry cases (T4, arm B).

The command is the one the registry rerun recorded
(``validation_f_discrepancy_registry_rerun_dd242.json``, key ``commands.f0``),
run through the package CLI as ``python -m dock2md`` with this checkout's
``src`` first on ``PYTHONPATH``. Inputs are copied from the frozen registry
directory to a NEW directory; the frozen directory is read, never written.

Each run is classified from the command's own output, never from the exit
code alone (a refusal and a crash both exit 1): ``completed`` (exit 0 and a complex PDB written; exit 0 without one is ``completed_no_output``),
``refused_typed`` (a ``DOCK2MD_OUTCOME: typed_error`` or ``reported_failure``
marker), ``crashed`` (``DOCK2MD_OUTCOME: unexpected_error`` or a traceback), ``timed_out``, ``unclassified`` otherwise (kept, never pooled).

    python validation/independent_stereo_check/run_gated_builds.py --out-dir <new dir> [--workers 8]
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import shutil
import subprocess
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import yaml

REPO_ROOT = Path(__file__).resolve().parents[2]
DATA_ROOT = Path(os.environ.get("DOCK2MD_DATA_ROOT", "/mnt/d/Research_works/Dock2MD"))
REGISTRY_DIR = DATA_ROOT / "validation_f" / "discrepancy_registry"
CCD_CACHE = DATA_ROOT / "benchmark_data" / "validation_f" / "ccd" / "cache"
MANIFEST = REPO_ROOT / "validation" / "data" / "manifests" / "validation_f_population_b_discrepancies.yaml"
TIMEOUT_S = 120


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def classify(rc: int, text: str, timed_out: bool, has_output: bool) -> str:
    if timed_out:
        return "timed_out"
    if rc == 0:
        return "completed" if has_output else "completed_no_output"
    if "DOCK2MD_OUTCOME: unexpected_error" in text or "Traceback (most recent call last)" in text:
        return "crashed"
    if "DOCK2MD_OUTCOME: typed_error" in text or "DOCK2MD_OUTCOME: reported_failure" in text:
        return "refused_typed"
    return "unclassified"


def run_case(entry: dict, out_root: Path) -> dict:
    sid = f"{entry['pdb_id']}_{entry['ccd_id']}"
    src = REGISTRY_DIR / sid
    case = out_root / sid
    case.mkdir(parents=True, exist_ok=False)
    prot = case / f"{entry['pdb_id']}_protein.pdb"
    lig = case / f"{sid}_ligand.sdf"
    ccd = case / f"{entry['ccd_id']}_ideal.sdf"
    shutil.copyfile(src / f"{entry['pdb_id']}_protein.pdb", prot)
    shutil.copyfile(src / f"{sid}_ligand.sdf", lig)
    shutil.copyfile(CCD_CACHE / f"{entry['ccd_id']}_ideal.sdf", ccd)
    out_dir = case / "build"
    out_dir.mkdir()
    cmd = [sys.executable, "-m", "dock2md", "build", "-r", str(prot), "-d", str(lig), "-l", str(ccd),
           "--engine", "generic", "--mode", "md", "--include-hetatm", "--overwrite", "-o", str(out_dir)]
    env = dict(os.environ)
    env["PYTHONPATH"] = str(REPO_ROOT / "src")
    # helper binaries (obabel) resolve from the interpreter's own environment first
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
    outcome = [ln for ln in (stdout + "\n" + stderr).splitlines() if ln.startswith("DOCK2MD_OUTCOME")]
    complex_pdbs = sorted(str(p.relative_to(case)) for p in out_dir.glob("*complex.pdb"))
    return {
        "system": sid, "pdb_id": entry["pdb_id"], "ccd_id": entry["ccd_id"],
        "command": " ".join(cmd), "returncode": rc, "wall_s": wall, "timed_out": timed_out,
        "class": classify(rc, stdout + "\n" + stderr, timed_out, bool(complex_pdbs)),
        "outcome_marker": outcome, "complex_pdbs": complex_pdbs,
        "message_tail": (stderr.strip().splitlines() or stdout.strip().splitlines() or [""])[-1][:300],
        "input_sha256": {"protein": sha256(prot), "ligand": sha256(lig), "ccd_ideal": sha256(ccd)},
    }


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-dir", required=True, type=Path)
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--limit", type=int, default=None, help="pilot only; not a result")
    a = ap.parse_args()
    if a.out_dir.exists() and any(a.out_dir.iterdir()):
        print(f"REFUSED: {a.out_dir} exists and is not empty; use a new directory.", file=sys.stderr)
        return 2
    a.out_dir.mkdir(parents=True, exist_ok=True)
    sys.path.insert(0, str(REPO_ROOT / "src"))  # the editable install points at another checkout
    import dock2md  # the tree actually measured
    if not str(Path(dock2md.__file__).resolve()).startswith(str(REPO_ROOT / "src")):
        print(f"REFUSED: dock2md imported from {dock2md.__file__}, not {REPO_ROOT / 'src'}.", file=sys.stderr)
        return 2
    entries = yaml.safe_load(MANIFEST.read_text())["entries"]
    if a.limit:
        entries = entries[: a.limit]
    results, errors = [], []
    with ProcessPoolExecutor(max_workers=a.workers) as ex:
        futs = {ex.submit(run_case, e, a.out_dir): e for e in entries}
        for f in as_completed(futs):
            e = futs[f]
            try:
                rec = f.result()
                results.append(rec)
                print(f"[{len(results)}/{len(entries)}] {rec['system']}: {rec['class']} rc={rec['returncode']} {rec['wall_s']}s", flush=True)
            except Exception as exc:  # recorded, never dropped
                errors.append({"system": f"{e['pdb_id']}_{e['ccd_id']}", "error": f"{type(exc).__name__}: {exc}"[:400]})
                print(f"ERROR {e['pdb_id']}_{e['ccd_id']}: {exc}", flush=True)
    order = {f"{e['pdb_id']}_{e['ccd_id']}": i for i, e in enumerate(entries)}
    results.sort(key=lambda r: order[r["system"]])
    head = subprocess.run(["git", "rev-parse", "HEAD"], cwd=REPO_ROOT, capture_output=True, text=True).stdout.strip()
    dirty = bool(subprocess.run(["git", "status", "--porcelain", "--", "src"], cwd=REPO_ROOT, capture_output=True, text=True).stdout.strip())
    summary = {c: sum(1 for r in results if r["class"] == c) for c in sorted({r["class"] for r in results})}
    rec = {
        "study": "T4 arm B: geometry-gated build on the 138 registry cases",
        "tree_sha": head, "src_dirty": dirty, "dock2md_file": dock2md.__file__,
        "dock2md_version": getattr(dock2md, "__version__", None), "python": sys.version.split()[0],
        "manifest_sha256": sha256(MANIFEST), "script_sha256": sha256(Path(__file__)),
        "n_entries": len(entries), "n_results": len(results), "worker_errors": errors,
        "summary": summary, "results": results,
    }
    (a.out_dir / "gated_builds.json").write_text(json.dumps(rec, indent=2))
    print(json.dumps({"summary": summary, "worker_errors": len(errors), "tree_sha": head}, indent=2))
    return 0 if not errors and len(results) == len(entries) else 1


if __name__ == "__main__":
    raise SystemExit(main())
