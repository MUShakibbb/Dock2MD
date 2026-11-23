"""EV-BENCH-222: re-run Validation F Population B's P-tmpl/F0 arm with the harness's own
instrument (extract_inputs_from_cif + the same reconstruct-ligand command +
evaluate_chemistry_and_coords), on the checkout given as argv[1]. Adds the
captured refusal text, which the original instrument never recorded.

    PYTHONPATH=<tree>/src python validation/rerun_population_b_ptmpl.py <tree> <out_dir> <workers>
"""
import json, subprocess, sys, time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

REPO = Path(sys.argv[1]); OUT = Path(sys.argv[2]); WORKERS = int(sys.argv[3])
sys.path.insert(0, str(REPO / "validation"))
import yaml
import run_population_b_confirmatory as h
from rdkit import Chem

TYPED = ("ChiralInversionError", "StereochemicalAmbiguityError", "invert",
         "ambiguous", "Dock2MD failed:")


def one(entry):
    pdb, ccd = entry["pdb_id"], entry["ccd_id"]; sid = f"{pdb}_{ccd}"
    d = OUT / sid; d.mkdir(parents=True, exist_ok=True)
    ex = h.extract_inputs_from_cif(pdb, ccd, h.DEFAULT_CIF_DIR, h.DEFAULT_CCD_CACHE, d)
    if not ex:
        return {"system": sid, "status": "CRASH", "reason": "INPUT_EXTRACTION_FAILED"}
    _, _, ccd_ideal, cplx, ref, dep = ex
    out_sdf = d / f"{sid}_reconstructed_ligand.sdf"
    cmd = ["dock2md", "reconstruct-ligand", "-c", str(cplx), "-l", str(ccd_ideal),
           "--ligand-resname", f"Z:{ccd}:1", "-o", str(out_sdf)]
    t0 = time.time()
    try:
        r = subprocess.run(cmd, capture_output=True, text=True, timeout=120)
        rc, text = r.returncode, r.stdout + r.stderr
    except subprocess.TimeoutExpired:
        rc, text = -9, "TIMEOUT"
    mol = None
    if rc == 0 and out_sdf.exists():
        s = Chem.SDMolSupplier(str(out_sdf), removeHs=False); mol = s[0] if len(s) else None
    ev = h.evaluate_chemistry_and_coords(ref, dep, mol, entry_point="P-tmpl/F0", system_id=sid)
    err = next((l.strip() for l in text.splitlines() if l.startswith("ERROR: Dock2MD failed")), "")
    return {"system": sid, "returncode": rc, "elapsed_seconds": round(time.time() - t0, 3),
            "status": ev.get("status"), "findings": ev.get("findings"),
            "error_line": err[:400],
            "loud_refusal": rc not in (0, -9) and bool(err)}


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    entries = yaml.safe_load(open(h.DEFAULT_MANIFEST))["entries"]
    rows, errors = [], []
    with ProcessPoolExecutor(WORKERS) as ex:
        futs = {ex.submit(one, e): e for e in entries}
        for f in as_completed(futs):
            e = futs[f]
            try:
                rows.append(f.result())
            except Exception as exc:
                errors.append({"system": f"{e['pdb_id']}_{e['ccd_id']}", "error": str(exc)[:400]})
            print(len(rows) + len(errors), flush=True)
    rows.sort(key=lambda r: r["system"])
    (OUT / "ptmpl_rerun.json").write_text(json.dumps(
        {"commit": h.get_git_commit(), "manifest": str(h.DEFAULT_MANIFEST), "n": len(entries),
         "worker_errors": errors, "rows": rows}, indent=1, default=str))
    print("DONE", len(rows), len(errors))
