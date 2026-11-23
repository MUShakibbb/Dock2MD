#!/usr/bin/env python3
"""
Post-fix C2 Route D full 26-complex re-run on merged Dock2MD main `678f83cf`.

Reads the frozen C2 fixtures and frozen baseline (Route B/S/PB) outputs read-only from:
  /mnt/d/Research_works/Dock2MD/Claude/c2_failure_injection_2026-11/work/

Writes all Route D (`678f83cf`) outputs and analysis to:
  /mnt/d/Research_works/Dock2MD/Claude/c2_post_fix_678f83cf_2026-11-20/
"""
from __future__ import annotations

import csv
import json
import subprocess
import sys
import time
from collections import Counter
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

from scipy.stats import binomtest

TREE = Path("/home/mushakibbb/Gromacs/wt-phase3-678f83cf")
FROZEN_ROOT = Path("/mnt/d/Research_works/Dock2MD/Claude/c2_failure_injection_2026-11/work")
FIXTURES = FROZEN_ROOT / "fixtures_main"
FROZEN_OUT = FROZEN_ROOT / "main_out"
OUT_ROOT = Path("/mnt/d/Research_works/Dock2MD/Claude/c2_post_fix_678f83cf_2026-11-20")
RUN_OUT = OUT_ROOT / "out"

SCRIPTS_DIR = TREE / "validation/failure_injection_c2/scripts"
sys.path.insert(0, str(SCRIPTS_DIR))
import run_c2 as R  # noqa: E402
import run_c2b  # noqa: F401, E402  (adds frozen X1/X2/X3 patterns to R.KEY)
import ligand_checker as L  # noqa: E402

BLOCK1_CASES = ["CONTROL", "NEG-001", "NEG-003", "NEG-004", "NEG-005", "NEG-006", "NEG-007", "NEG-008"]
BLOCK2_CASES = ["CONTROL", "X1", "X2", "X3"]
ALL_CASES = BLOCK1_CASES + ["X1", "X2", "X3"]
SILENT = {"silent success", "completed silently, warning only in the underlying program's log"}


def main() -> None:
    OUT_ROOT.mkdir(parents=True, exist_ok=True)
    RUN_OUT.mkdir(parents=True, exist_ok=True)

    # Point frozen driver at merged main 678f83cf
    R.TREE = TREE

    sha = subprocess.check_output(
        ["git", "-C", str(TREE), "rev-parse", "HEAD"], text=True
    ).strip()
    dock2md_file = subprocess.check_output(
        [str(R.ENVD / "bin/python"), "-c", "import dock2md; print(dock2md.__file__)"],
        env=R.env_d(), text=True,
    ).strip()
    ids = (FROZEN_ROOT / "block2_ids.txt").read_text().strip().split(",")

    meta = {
        "dock2md_tree": str(TREE),
        "dock2md_sha": sha,
        "dock2md_file": dock2md_file,
        "frozen_fixtures": str(FIXTURES),
        "n_complexes": len(ids),
        "ids": ids,
        "cases": ALL_CASES,
        "total_runs": len(ids) * len(ALL_CASES),
        "started_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
    }
    (OUT_ROOT / "run_meta.json").write_text(json.dumps(meta, indent=2) + "\n")
    print(f"=== C2 Route D re-run on {sha[:8]} ({dock2md_file}) ===", flush=True)
    print(f"Complexes: {len(ids)}, Cases: {len(ALL_CASES)}, Total: {len(ids) * len(ALL_CASES)}", flush=True)

    t_start = time.time()
    jobs = [("D", cid, case, FIXTURES, RUN_OUT) for case in ALL_CASES for cid in ids]
    total = len(jobs)
    done = 0
    with ThreadPoolExecutor(max_workers=3) as executor:
        futures = [executor.submit(R.one, job) for job in jobs]
        for fut in as_completed(futures):
            fut.result()
            done += 1
            if done % 15 == 0 or done == total:
                elapsed = time.time() - t_start
                print(f"[progress {done}/{total} | {elapsed:.1f}s]", flush=True)

    wall_s = round(time.time() - t_start, 1)
    meta["finished_utc"] = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    meta["wall_seconds"] = wall_s
    (OUT_ROOT / "run_meta.json").write_text(json.dumps(meta, indent=2) + "\n")

    # ---- Classify all 286 Route D runs with frozen R.classify / R.KEY ----
    d_rows = []
    for cid in ids:
        for case in ALL_CASES:
            d = RUN_OUT / "D" / cid / case
            rec = json.loads((d / "record.json").read_text())
            own = (d / "route.log").read_text(errors="replace") if (d / "route.log").exists() else ""
            prep = d / "ws" / "prep"
            end = prep.is_dir() and any(prep.glob("*.top")) and any(prep.glob("*.gro"))
            markers = ["DOCK2MD_OUTCOME: unexpected_error"]
            cls = R.classify(case, rec["steps"], end, own, "", markers)
            # Extract DOCK2MD_OUTCOME marker line(s)
            outcomes = [ln.strip() for ln in own.splitlines() if "DOCK2MD_OUTCOME:" in ln]
            d_rows.append({
                "id": cid,
                "case": case,
                "classification": cls,
                "end_point_reached": end,
                "exit": rec["steps"][-1]["exit"] if rec["steps"] else "",
                "seconds": round(sum(s["seconds"] for s in rec["steps"]), 2),
                "key_phrases": ";".join(R.hits(case, own)),
                "outcome_marker": outcomes[-1] if outcomes else "",
            })

    with (OUT_ROOT / "route_d_classifications.csv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(d_rows[0].keys()))
        w.writeheader()
        w.writerows(d_rows)

    d_ctrl_pass = [r["id"] for r in d_rows if r["case"] == "CONTROL" and r["classification"] == "silent success"]
    d_ctrl_fail = [r for r in d_rows if r["case"] == "CONTROL" and r["classification"] != "silent success"]

    # ---- Control identity + grompp -maxwarn 0 + dd324-v2 prepared.json audit ----
    ctrl_audits = []
    for cid in d_ctrl_pass:
        d = RUN_OUT / "D" / cid / "CONTROL"
        prep = d / "ws" / "prep"
        top = prep / "system.top"
        gro = prep / "system_ions.gro"
        ref = L.declared_from_sdf(FIXTURES / cid / "CONTROL" / "ligand_ref.sdf")
        verdict = L.compare(ref, L.rebuild_ligand(top, gro))

        # grompp -maxwarn 0 check using frozen em.mdp
        em_mdp = SCRIPTS_DIR / "em.mdp"
        tpr_out = d / "ws" / "prep" / "_verify_maxwarn0.tpr"
        gp = subprocess.run(
            [R.GMX_D, "grompp", "-f", str(em_mdp), "-c", str(gro), "-p", str(top), "-o", str(tpr_out), "-maxwarn", "0"],
            cwd=prep, capture_output=True, text=True, env=R.env_d(),
        )
        if tpr_out.exists():
            tpr_out.unlink()

        pj_path = prep / "prepared.json"
        pj = json.loads(pj_path.read_text()) if pj_path.exists() else {}
        lp = pj.get("ligand_parameterization") or {}
        si = pj.get("source_inputs") or {}
        dd324_v2_ok = (
            pj.get("schema") == "dd324-v2"
            and bool(pj.get("dock2md_version"))
            and bool(pj.get("python_version"))
            and bool(pj.get("gmx_version"))
            and bool(lp.get("backend_tool_version"))
            and bool(lp.get("exporter_tool_version"))
            and "docked_complex" in si and len(si["docked_complex"].get("sha256", "")) == 64
            and "reference_ligand" in si and len(si["reference_ligand"].get("sha256", "")) == 64
            and isinstance(pj.get("command_line"), list) and len(pj["command_line"]) >= 3
        )
        ctrl_audits.append({
            "id": cid,
            "ligand_identity": verdict.status,
            "identity_detail": verdict.detail,
            "grompp_maxwarn0_exit": gp.returncode,
            "dd324_v2_ok": dd324_v2_ok,
            "schema": pj.get("schema", ""),
            "dock2md_version": pj.get("dock2md_version", ""),
            "backend_tool_version": lp.get("backend_tool_version", ""),
        })

    with (OUT_ROOT / "control_audit.csv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(ctrl_audits[0].keys()))
        w.writeheader()
        w.writerows(ctrl_audits)

    # ---- A2 Fatal error line-1 audit on failed CONTROL and X3 ----
    a2_audit = []
    for case_name, target_ids in [("CONTROL_failed", [r["id"] for r in d_ctrl_fail]), ("X3_eligible", d_ctrl_pass)]:
        for cid in target_ids:
            actual_case = "CONTROL" if case_name == "CONTROL_failed" else "X3"
            own = (RUN_OUT / "D" / cid / actual_case / "route.log").read_text(errors="replace")
            has_hoisted = "Fatal error:" in own and (
                "PreparationError:" in own or "DOCK2MD_OUTCOME: typed_error PreparationError" in own
            )
            # Check error line directly after "Dock2MD failed:" or "ERROR:"
            err_lines = [ln.strip() for ln in own.splitlines() if "Fatal error:" in ln or "not found in residue" in ln]
            a2_audit.append({
                "group": case_name,
                "id": cid,
                "has_fatal_error": has_hoisted,
                "sample": err_lines[0][:160] if err_lines else "",
            })

    # ---- Paired comparison vs frozen Route B (from frozen ebb6ff3e classifications) ----
    frozen_b1 = list(csv.DictReader((FROZEN_ROOT / "main_analysis_final/classifications.csv").open()))
    frozen_b2 = list(csv.DictReader((FROZEN_ROOT / "block2_analysis/classifications.csv").open()))
    b_map = {}
    for row in frozen_b1 + frozen_b2:
        if row["route"] == "B":
            b_map[(row["id"], row["case"])] = row["classification"]
    b_ctrl_pass = {cid for cid in ids if b_map.get((cid, "CONTROL")) == "silent success"}
    both_pass = [cid for cid in d_ctrl_pass if cid in b_ctrl_pass]

    # Build summary stats
    case_summaries = {}
    for case in ALL_CASES[1:]:
        sel = [r for r in d_rows if r["case"] == case and r["id"] in d_ctrl_pass]
        counts = dict(Counter(r["classification"] for r in sel))
        n = len(sel)
        k_silent = sum(counts.get(c, 0) for c in SILENT)
        ci = binomtest(k_silent, n).proportion_ci(0.95, method="exact") if n else None
        # Paired vs B
        d_by_id = {r["id"]: r["classification"] for r in sel}
        d_only = sum(1 for cid in both_pass if d_by_id[cid] in SILENT and b_map.get((cid, case)) not in SILENT)
        b_only = sum(1 for cid in both_pass if b_map.get((cid, case)) in SILENT and d_by_id[cid] not in SILENT)
        p_val = binomtest(min(d_only, b_only), d_only + b_only, 0.5).pvalue if (d_only + b_only) else 1.0
        case_summaries[case] = {
            "n_eligible": n,
            "counts": counts,
            "silent": k_silent,
            "silent_ci95": [round(ci.low, 4), round(ci.high, 4)] if ci else None,
            "paired_n": len(both_pass),
            "d_silent_only": d_only,
            "b_silent_only": b_only,
            "paired_p_exact": p_val,
            "median_seconds": round(sorted(r["seconds"] for r in sel)[n // 2], 2) if n else None,
        }

    summary = {
        "dock2md_sha": sha,
        "wall_seconds": wall_s,
        "controls_passed": len(d_ctrl_pass),
        "controls_failed": len(d_ctrl_fail),
        "controls_failed_ids": [r["id"] for r in d_ctrl_fail],
        "control_identity_match": sum(1 for a in ctrl_audits if a["ligand_identity"] == "match"),
        "control_grompp_maxwarn0_pass": sum(1 for a in ctrl_audits if a["grompp_maxwarn0_exit"] == 0),
        "control_dd324_v2_ok": sum(1 for a in ctrl_audits if a["dd324_v2_ok"]),
        "a2_fatal_error_surfaced": {
            "control_failed": sum(1 for a in a2_audit if a["group"] == "CONTROL_failed" and a["has_fatal_error"]),
            "control_failed_total": sum(1 for a in a2_audit if a["group"] == "CONTROL_failed"),
            "x3_eligible": sum(1 for a in a2_audit if a["group"] == "X3_eligible" and a["has_fatal_error"]),
            "x3_eligible_total": sum(1 for a in a2_audit if a["group"] == "X3_eligible"),
        },
        "cases": case_summaries,
    }
    (OUT_ROOT / "c2_678f83cf_summary.json").write_text(json.dumps(summary, indent=2) + "\n")

    md = [
        f"# C2 Post-Fix Route D Verification (`678f83cf`)",
        "",
        f"- **Measured Dock2MD SHA:** `{sha}`",
        f"- **Source:** `{dock2md_file}`",
        f"- **Frozen fixtures:** `{FIXTURES}` (`{len(ids)}` complexes × `{len(ALL_CASES)}` conditions = `{total}` runs)",
        f"- **Wall time:** `{wall_s} s` (`workers=3` resumed from 165/286, `OMP_NUM_THREADS=4` per worker)",
        f"- **Controls passed:** `{len(d_ctrl_pass)}/{len(ids)}` (`{len(d_ctrl_fail)}` failed on natural missing heavy atoms: `{', '.join(summary['controls_failed_ids'])}`)",
        f"- **Control ligand identity (`ligand_checker.py`):** `{summary['control_identity_match']}/{len(d_ctrl_pass)}` match",
        f"- **Control `gmx grompp -maxwarn 0`:** `{summary['control_grompp_maxwarn0_pass']}/{len(d_ctrl_pass)}` exit 0",
        f"- **Control `prepared.json` (`dd324-v2`):** `{summary['control_dd324_v2_ok']}/{len(d_ctrl_pass)}` complete",
        f"- **`A2` `Fatal error:` surfaced:** `{summary['a2_fatal_error_surfaced']['control_failed']}/{summary['a2_fatal_error_surfaced']['control_failed_total']}` failed controls, `{summary['a2_fatal_error_surfaced']['x3_eligible']}/{summary['a2_fatal_error_surfaced']['x3_eligible_total']}` `X3`",
        "",
        "| Case | n | Refused (named) | Refused (unnamed) | Silent | Crashed | Median s | Paired vs B (D:B, exact p) |",
        "|---|---:|---:|---:|---:|---:|---:|---|",
    ]
    for case in ALL_CASES[1:]:
        s = case_summaries[case]
        c = s["counts"]
        md.append(
            f"| {case} | {s['n_eligible']} | {c.get('refused, fault named', 0)} | "
            f"{c.get('refused, fault not named', 0)} | {s['silent']} | {c.get('crashed', 0)} | "
            f"{s['median_seconds']} | {s['d_silent_only']}:{s['b_silent_only']} (p={s['paired_p_exact']:.2e}) |"
        )
    (OUT_ROOT / "c2_678f83cf_summary.md").write_text("\n".join(md) + "\n")
    print("\n".join(md), flush=True)


if __name__ == "__main__":
    main()
