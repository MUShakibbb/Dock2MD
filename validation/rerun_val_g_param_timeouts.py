"""Idle-host supplement for Validation G's ACPYPE timeouts (DD-453).

``EV-BENCH-230``/``231`` recorded 49 arm-systems (21 systems) as ``PARAM_FAIL`` after ACPYPE hit its 600 s
timeout on a loaded host. This re-runs exactly those parameterizations once, with the unchanged
``AcpypeDispatcher``, the same command and the recorded net charge, a 3600 s timeout, on stored copies of the
arm SDFs. The recorded results stay the results of record; this adds a labelled supplement.

    python -m validation.rerun_val_g_param_timeouts run     --out-dir D --workers 4
    python -m validation.rerun_val_g_param_timeouts analyze --out-dir D

Design and reading rules: ``docs/validation/VAL_G_TIMEOUT_RERUN_FREEZE.md``.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import shutil
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

REPO = Path(__file__).resolve().parent.parent
D = Path("/mnt/d/Research_works/Dock2MD/validation_g")
REPORTS = REPO / "validation/data/reports"


def candidates(report_208: Path, report_cmp: Path) -> list[dict[str, Any]]:
    """Every PARAM_FAIL arm-system of the 208 run (arms 1-3) and the template comparator (arms 2, 4, 5)."""
    out = []
    for t in json.loads(report_208.read_text())["triads"]:
        for a in ("arm1", "arm2", "arm3"):
            x = t.get(a)
            if x and x["param_status"] == "PARAM_FAIL":
                out.append({"tree": "208", "sid": f"{t['pdb_id']}_{t['ccd_id']}", "arm": a,
                            "net_charge": int(x["formal_charge_assigned"]),
                            "recorded_error": (x.get("error_log") or x.get("detail") or "")[:120]})
    for s in json.loads(report_cmp.read_text())["systems"]:
        for a in ("arm2", "arm4", "arm5"):
            x = s["arms"].get(a)
            if x and x["param_status"] == "PARAM_FAIL":
                out.append({"tree": "cmp", "sid": f"{s['pdb_id']}_{s['ccd_id']}", "arm": a,
                            "net_charge": int(x["formal_charge_assigned"]),
                            "recorded_error": (x.get("error_log") or x.get("detail") or "")[:120]})
    return sorted(out, key=lambda c: (c["tree"], c["sid"], c["arm"]))


def source_sdf(c: dict[str, Any], runs_208: Path, runs_cmp: Path) -> Path:
    base = runs_208 if c["tree"] == "208" else runs_cmp
    return base / c["sid"] / c["arm"] / f"ligand_{c['arm']}.sdf"


def run_one(c: dict[str, Any], out_dir: Path, timeout: float, runs_208: Path, runs_cmp: Path) -> dict[str, Any]:
    from validation.stage3_dispatchers import AcpypeDispatcher
    key = f"{c['tree']}_{c['sid']}_{c['arm']}"
    res_path = out_dir / "results" / f"{key}.json"
    if res_path.exists():
        return json.loads(res_path.read_text())
    work = out_dir / "work" / key
    work.mkdir(parents=True, exist_ok=True)
    src = source_sdf(c, runs_208, runs_cmp)
    dst = work / src.name
    shutil.copyfile(src, dst)
    load0 = os.getloadavg()[0]
    t0 = time.time()
    rec, audit = AcpypeDispatcher(timeout=timeout).run_parameterization(dst, net_charge=c["net_charge"], output_dir=work)
    result = {**c, "key": key, "source_sha256": hashlib.sha256(src.read_bytes()).hexdigest(),
              "elapsed_s": round(time.time() - t0, 1), "loadavg_start": round(load0, 2),
              "loadavg_end": round(os.getloadavg()[0], 2), "timeout_s": timeout,
              "tier1_valid": bool(audit.get("tier1_valid")),
              "timed_out": "timed out" in (rec.error_message or ""),
              "returncode": rec.returncode, "error": (rec.error_message or "")[:200],
              "audit": {k: audit.get(k) for k in ("returncode_zero", "files_exist", "tleap_errors", "sqm_converged",
                                                  "natom_match", "charge_balance_ok")}}
    res_path.parent.mkdir(parents=True, exist_ok=True)
    res_path.write_text(json.dumps(result, indent=1))
    return result


def cmd_run(a: argparse.Namespace) -> int:
    cands = candidates(a.report_208, a.report_cmp)
    if a.limit:
        cands = cands[: a.limit]
    print(f"{len(cands)} arm-systems to re-run, timeout {a.timeout}s, workers {a.workers}, load {os.getloadavg()}", flush=True)
    with ThreadPoolExecutor(max_workers=a.workers) as ex:
        for r in ex.map(lambda c: run_one(c, a.out_dir, a.timeout, a.runs_208, a.runs_cmp), cands):
            print(f"{r['key']}: valid={r['tier1_valid']} timed_out={r['timed_out']} {r['elapsed_s']}s load={r['loadavg_end']}", flush=True)
    return 0


def cmd_analyze(a: argparse.Namespace) -> int:
    from validation.rescore_val_g_oracle_variants import mcnemar_exact
    cands = candidates(a.report_208, a.report_cmp)
    results = {}
    for c in cands:
        p = a.out_dir / "results" / f"{c['tree']}_{c['sid']}_{c['arm']}.json"
        if p.exists():
            results[(c["tree"], c["sid"], c["arm"])] = json.loads(p.read_text())
    rescore = json.loads(a.rescore.read_text())
    systems = rescore["systems"]
    key_arm = {("208", "arm1"): "arm1", ("208", "arm2"): "arm2", ("208", "arm3"): "arm3",
               ("cmp", "arm2"): "cmp_arm2", ("cmp", "arm4"): "cmp_arm4", ("cmp", "arm5"): "cmp_arm5"}
    new_t1 = {}
    for (tree, sid, arm), r in results.items():
        new_t1[(sid, key_arm[(tree, arm)])] = r["tier1_valid"]

    def ok(s: dict, arm: str, variant: str, supplement: bool) -> bool:
        rec = s["arms"].get(arm, {})
        t1 = new_t1.get((s["id"], arm), rec.get("t1")) if supplement else rec.get("t1")
        return bool(t1 and rec.get("scored") and rec.get(variant))

    summary: dict[str, Any] = {"n_rerun_expected": len(cands), "n_rerun_done": len(results),
                               "rerun_outcomes": {"valid": sum(r["tier1_valid"] for r in results.values()),
                                                  "still_timed_out": sum(r["timed_out"] for r in results.values()),
                                                  "failed_other": sum((not r["tier1_valid"]) and (not r["timed_out"])
                                                                      for r in results.values())},
                               "variants": {}}
    main = [s for s in systems if "arm1" in s["arms"]]
    cmp_pool = [s for s in systems if "cmp_arm2" in s["arms"]]
    for variant in ("v0", "v1", "v2a", "v2b"):
        block: dict[str, Any] = {"counts": {}, "contrasts": {}}
        for sup in (False, True):
            tag = "supplement" if sup else "recorded"
            block["counts"][tag] = {arm: sum(ok(s, arm, variant, sup) for s in (main if arm.startswith("arm") else cmp_pool)
                                             if arm in s["arms"])
                                    for arm in ("arm1", "arm2", "arm3", "cmp_arm2", "cmp_arm4", "cmp_arm5")}
            for other in ("arm1", "arm3"):
                block["contrasts"][f"{tag}_arm2_vs_{other}_n120"] = mcnemar_exact(
                    [ok(s, "arm2", variant, sup) for s in main], [ok(s, other, variant, sup) for s in main])
            for other in ("cmp_arm4", "cmp_arm5"):
                block["contrasts"][f"{tag}_cmp_arm2_vs_{other}"] = mcnemar_exact(
                    [ok(s, "cmp_arm2", variant, sup) for s in cmp_pool], [ok(s, other, variant, sup) for s in cmp_pool])
        summary["variants"][variant] = block
    out = {"study": "Validation G ACPYPE timeout idle-host supplement (DD-453)",
           "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M:%S"),
           "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
           "rescore_sha256": hashlib.sha256(a.rescore.read_bytes()).hexdigest(),
           "summary": summary, "rerun": [results[k] for k in sorted(results)]}
    a.out_json.write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps(summary, indent=1))
    return 0


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = p.add_subparsers(dest="cmd", required=True)
    for name in ("run", "analyze"):
        s = sub.add_parser(name)
        s.add_argument("--out-dir", type=Path, default=D / "timeout_rerun_dd453")
        s.add_argument("--report-208", type=Path, default=REPORTS / "val_g_stage3_rerun_208_report.json")
        s.add_argument("--report-cmp", type=Path, default=REPORTS / "val_g_template_comparator_report.json")
        s.add_argument("--runs-208", type=Path, default=D / "stage3_rerun_208/runs")
        s.add_argument("--runs-cmp", type=Path, default=D / "template_comparator/runs")
        if name == "run":
            s.add_argument("--workers", type=int, default=4)
            s.add_argument("--timeout", type=float, default=3600.0)
            s.add_argument("--limit", type=int, default=0)
        else:
            s.add_argument("--rescore", type=Path, default=REPORTS / "val_g_oracle_rescore_dd446.json")
            s.add_argument("--out-json", type=Path, default=REPORTS / "val_g_param_timeout_rerun_dd453.json")
    a = p.parse_args(argv)
    return cmd_run(a) if a.cmd == "run" else cmd_analyze(a)


if __name__ == "__main__":
    sys.exit(main())
