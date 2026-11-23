"""T4 driver: do standalone stereo checks flag the cases Dock2MD's gate refuses?

Reads frozen artifacts (never writes to them), evaluates every subject with the
three routes of ``stereo_routes.py`` and writes ``results.json`` and
``summary.json`` into a NEW output directory. See
``docs/validation/T4_INDEPENDENT_STEREO_CHECK_PROTOCOL_2026-11-08.md``.

    python -I validation/independent_stereo_check/run_t4.py --out-dir <new dir> \
        --gated-dir <dir of run_gated_builds.py> --obabel <obabel 3.1.0> [--workers 8]
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import subprocess
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import yaml

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
import stereo_routes as sr  # noqa: E402
from rdkit import Chem  # noqa: E402

DATA_ROOT = Path(os.environ.get("DOCK2MD_DATA_ROOT", "/mnt/d/Research_works/Dock2MD"))
REG_DIR = DATA_ROOT / "validation_f" / "discrepancy_registry"
REG_CCD = DATA_ROOT / "benchmark_data" / "validation_f" / "ccd" / "cache"
POPC_DIR = DATA_ROOT / "validation_f_c" / "population_c_production"
POPC_CCD = DATA_ROOT / "benchmark_data" / "validation_f_c" / "ccd" / "cache"
REG_MANIFEST = REPO_ROOT / "validation" / "data" / "manifests" / "validation_f_population_b_discrepancies.yaml"
REG_RERUN = REPO_ROOT / "validation" / "data" / "reports" / "validation_f_discrepancy_registry_rerun_dd242.json"
POPC_REPORT = REPO_ROOT / "validation" / "data" / "reports" / "val_f_population_c_report.json"
POPC_MANIFEST = REPO_ROOT / "validation" / "data" / "manifests" / "validation_f_population_c_manifest.yaml"

REG_GENUINE_CLASSES = {"refused_inversion_DD242", "refused_ez_flip_DD242", "refused_ambiguous"}


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def evaluate_subject(label: str, path: Path, ref: Chem.Mol, obabel: str) -> dict:
    rec = {"subject": label, "file": str(path)}
    try:
        coords = sr.read_pdb_ligand(path) if path.suffix.lower() == ".pdb" else sr.read_coordinates(path)
        rec["sha256"] = sha256(path)
        rec["n_heavy"] = coords.GetNumAtoms()
        rec.update(sr.evaluate(ref, coords, obabel).as_dict())
    except Exception as exc:  # recorded, never dropped
        rec["error"] = f"{type(exc).__name__}: {str(exc)[:200]}"
        rec["R1_rdkit"] = rec["R2_posebusters"] = rec["R3_openbabel"] = {"verdict": "route_error", "why": rec["error"]}
    return rec


def run_case(job: dict) -> dict:
    sid, ref_path, obabel = job["system"], Path(job["ccd_ideal"]), job["obabel"]
    rec = {"system": sid, "population": job["population"], "decision": job["decision"], "ccd_ideal_sha256": sha256(ref_path), "subjects": {}}
    try:
        ref = sr.read_ccd_ideal(ref_path)
    except Exception as exc:
        rec["error"] = f"CCD ideal unreadable: {exc}"
        return rec
    for label, p in job["subjects"].items():
        p = Path(p)
        if not p.exists():
            rec["subjects"][label] = {"subject": label, "file": str(p), "missing": True}
            continue
        rec["subjects"][label] = evaluate_subject(label, p, ref, obabel)
    return rec


def gated_pdb(gated_dir: Path | None, sid: str) -> str | None:
    if gated_dir is None:
        return None
    hits = sorted((gated_dir / sid / "build").glob("*complex.pdb"))
    return str(hits[0]) if hits else None


def build_jobs(gated_dir: Path | None, obabel: str, limit: int | None) -> list[dict]:
    jobs = []
    reg = yaml.safe_load(REG_MANIFEST.read_text())["entries"]
    rerun = {e["system"]: e for e in json.loads(REG_RERUN.read_text())["entries"]}
    gated = {}
    if gated_dir is not None:
        gated = {r["system"]: r for r in json.loads((gated_dir / "gated_builds.json").read_text())["results"]}
    for e in reg:
        sid = f"{e['pdb_id']}_{e['ccd_id']}"
        base = REG_DIR / sid
        subjects = {"deposit": base / f"{sid}_ligand.sdf"}
        tag = sorted((base / "p_xtal_f0").glob("*complex.pdb"))
        if tag:
            subjects["tagbased_pdb"] = tag[0]
        subjects["tagbased_sdf"] = base / "p_xtal_f0" / f"{sid}_reconstructed_ligand.sdf"
        gp = gated_pdb(gated_dir, sid) if (gated.get(sid) or {}).get("class") == "completed" else None
        if gp:
            subjects["gated_pdb"] = Path(gp)
        jobs.append({
            "system": sid, "population": "registry", "obabel": obabel,
            "ccd_ideal": str(REG_CCD / f"{e['ccd_id']}_ideal.sdf"),
            "subjects": {k: str(v) for k, v in subjects.items()},
            "decision": {
                "dd242_rerun_f0": rerun[sid]["f0_build"],
                "genuine_registry": rerun[sid]["f0_build"] in REG_GENUINE_CLASSES,
                "current_gated_run": (gated.get(sid) or {}).get("class"),
                "current_gated_message": (gated.get(sid) or {}).get("message_tail"),
            },
        })
    pc = json.loads(POPC_REPORT.read_text())["systems"]
    for s in pc:
        sid = s["id"]
        ccd_id = sid.split("_", 1)[1]
        base = POPC_DIR / sid
        subjects = {"deposit": base / f"{sid}_ligand.sdf"}
        hits = sorted((base / "build").glob("*complex.pdb"))
        if hits:
            subjects["gated_pdb_frozen_pass"] = hits[0]
        jobs.append({
            "system": sid, "population": "popc", "obabel": obabel,
            "ccd_ideal": str(POPC_CCD / f"{ccd_id}_ideal.sdf"),
            "subjects": {k: str(v) for k, v in subjects.items()},
            "decision": {
                "frozen_status": s["status"], "frozen_why": s["why"], "D": s["D"], "stratum": s["stratum"],
                "genuine_popc": s["status"] == "refused" and s["why"] == "stereo_inversion",
                "phosphate_only_success": s["status"] == "success" and s["D"] == "DIFF",
            },
        })
    return jobs[:limit] if limit else jobs


# ----------------------------------------------------------------------------- summary


def clopper_pearson(k: int, n: int, alpha: float = 0.05) -> list[float | None]:
    if n == 0:
        return [None, None]
    from scipy.stats import beta
    lo = 0.0 if k == 0 else float(beta.ppf(alpha / 2, k, n - k + 1))
    hi = 1.0 if k == n else float(beta.ppf(1 - alpha / 2, k + 1, n - k))
    return [round(lo, 4), round(hi, 4)]


def decision_class(r: dict) -> str:
    d = r["decision"]
    if r["population"] == "registry":
        if d.get("genuine_registry"):
            return "genuine"
        f0 = d["dd242_rerun_f0"]
        return "completed" if f0 == "completed" else "refused_other"
    if d.get("genuine_popc"):
        return "genuine"
    st = d["frozen_status"]
    return {"success": "completed", "refused": "refused_other", "crashed": "crashed"}.get(st, st)


def tally(values: list[str]) -> dict:
    out: dict[str, int] = {}
    for v in values:
        out[v] = out.get(v, 0) + 1
    return dict(sorted(out.items()))


def summarise(results: list[dict]) -> dict:
    routes = ("R1_rdkit", "R2_posebusters", "R3_openbabel")
    summ: dict = {}
    for pop, subj in (("registry", "deposit"), ("registry", "tagbased_pdb"), ("registry", "tagbased_sdf"), ("registry", "gated_pdb"),
                      ("popc", "deposit"), ("popc", "gated_pdb_frozen_pass")):
        cases = [r for r in results if r["population"] == pop and subj in r["subjects"] and not r["subjects"][subj].get("missing")]
        block: dict = {}
        for route in routes:
            by_class: dict = {}
            for cls in sorted({decision_class(r) for r in cases}):
                rows = [r for r in cases if decision_class(r) == cls]
                v = tally([r["subjects"][subj][route]["verdict"] for r in rows])
                k = v.get("stereo_differs", 0)
                by_class[cls] = {"n": len(rows), "verdicts": v, "flagged": k, "flagged_ci95": clopper_pearson(k, len(rows)),
                                 "flagged_systems": sorted(r["system"] for r in rows if r["subjects"][subj][route]["verdict"] == "stereo_differs") if cls != "genuine" else None}
            block[route] = by_class
        summ[f"{pop}/{subj}"] = {"n_subjects": len(cases), "routes": block}
    return summ


def classify_route_only_flags(results: list[dict]) -> list[dict]:
    """Route-only flags (a route flags a case Dock2MD completed), with a mechanical cause class.

    Cause classes, fixed in the protocol: ``phosphorus_only`` (R1's definite differences are
    all at P), ``other_single_symbol`` / ``multiple`` otherwise, ``no_r1_detail`` when R1 did
    not flag. ``unexplained`` is any flag not in phosphorus_only.
    """
    rows = []
    for r in results:
        if decision_class(r) != "completed":
            continue
        for subj, s in r["subjects"].items():
            if s.get("missing"):
                continue
            flags = [rt for rt in ("R1_rdkit", "R2_posebusters", "R3_openbabel") if s[rt]["verdict"] == "stereo_differs"]
            if not flags:
                continue
            r1 = s["R1_rdkit"]
            syms = r1.get("differing_symbols") if r1["verdict"] == "stereo_differs" else None
            cause = "no_r1_detail" if syms is None else ("phosphorus_only" if syms == ["P"] and not any("=" in k for k in r1.get("definite_diffs", {})) else "other")
            rows.append({"system": r["system"], "subject": subj, "routes_flagging": flags, "r1_differing_symbols": syms, "cause_class": cause})
    return rows


def named_cases(results: list[dict]) -> list[dict]:
    rows = []
    for r in results:
        if decision_class(r) == "genuine":
            row = {"system": r["system"], "population": r["population"], "decision": r["decision"]}
            for label, s in r["subjects"].items():
                row[label] = {k: s.get(k, {}).get("verdict") for k in ("R1_rdkit", "R2_posebusters", "R3_openbabel")}
                row[label]["cap_hit"] = s.get("cap_hit")
            rows.append(row)
    return rows


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-dir", required=True, type=Path)
    ap.add_argument("--gated-dir", type=Path, default=None)
    ap.add_argument("--obabel", required=True)
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--limit", type=int, default=None, help="pilot only; not a result")
    a = ap.parse_args()
    if a.out_dir.exists() and any(a.out_dir.iterdir()):
        print(f"REFUSED: {a.out_dir} exists and is not empty; use a new directory.", file=sys.stderr)
        return 2
    a.out_dir.mkdir(parents=True, exist_ok=True)
    import posebusters
    jobs = build_jobs(a.gated_dir, a.obabel, a.limit)
    results, errors = [], []
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=a.workers) as ex:
        futs = {ex.submit(run_case, j): j for j in jobs}
        for f in as_completed(futs):
            j = futs[f]
            try:
                results.append(f.result())
            except Exception as exc:
                errors.append({"system": j["system"], "error": f"{type(exc).__name__}: {exc}"[:400]})
            if len(results) % 50 == 0:
                print(f"{len(results)}/{len(jobs)}", flush=True)
    order = {j["system"]: i for i, j in enumerate(jobs)}
    results.sort(key=lambda r: order[r["system"]])
    head = subprocess.run(["git", "rev-parse", "HEAD"], cwd=REPO_ROOT, capture_output=True, text=True).stdout.strip()
    import rdkit
    prov = {
        "tree_sha_of_scripts": head, "python": sys.version.split()[0], "rdkit": rdkit.__version__,
        "posebusters": posebusters.__version__, "openbabel": sr.obabel_version(a.obabel), "obabel_path": a.obabel,
        "script_sha256": {p.name: sha256(p) for p in (HERE / "run_t4.py", HERE / "stereo_routes.py")},
        "manifest_sha256": {"registry": sha256(REG_MANIFEST), "popc": sha256(POPC_MANIFEST)},
        "report_sha256": {"registry_rerun_dd242": sha256(REG_RERUN), "popc_report": sha256(POPC_REPORT)},
        "gated_builds_json_sha256": sha256(a.gated_dir / "gated_builds.json") if a.gated_dir else None,
        "wall_s": round(time.time() - t0, 1), "n_jobs": len(jobs), "n_results": len(results), "worker_errors": errors,
    }
    (a.out_dir / "results.json").write_text(json.dumps({"provenance": prov, "results": results}, indent=1))
    (a.out_dir / "summary.json").write_text(json.dumps({"provenance": prov, "summary": summarise(results), "named_cases": named_cases(results), "route_only_flags": classify_route_only_flags(results), "other_cases_not_completed": {"mapping_dependent_or_undetermined_or_error": [ {"system": r["system"], "subject": k, "verdicts": {rt: v[rt]["verdict"] for rt in ("R1_rdkit","R2_posebusters","R3_openbabel")}} for r in results if decision_class(r)=="completed" for k, v in r["subjects"].items() if not v.get("missing") and any(v[rt]["verdict"] in ("mapping_dependent","undetermined","route_error","not_assessable") for rt in ("R1_rdkit","R2_posebusters","R3_openbabel"))]}}, indent=1))
    print(json.dumps({"n_results": len(results), "errors": len(errors), "wall_s": prov["wall_s"]}))
    return 0 if not errors and len(results) == len(jobs) else 1


if __name__ == "__main__":
    raise SystemExit(main())
