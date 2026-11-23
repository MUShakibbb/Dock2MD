"""Analysis script for Study N2: multi-worker/multi-cycle resume + DD-492..494.

Usage:
    PYTHONNOUSERSITE=1 PYTHONPATH=<WT>/src python validation/multiworker_resume/analyse_mw_resume.py \
        --out-dir <study dir> --out-json <json> --out-md <md>
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[1]
LAYER_DIR = REPO_ROOT / "validation" / "layer_validation"
sys.path.insert(0, str(LAYER_DIR))

import analyse_layer as al  # noqa: E402
import common as c  # noqa: E402


def _read_csv(path: Path) -> tuple[list[str], list[dict[str, str]]]:
    with open(path, newline="", encoding="utf-8") as fh:
        r = csv.DictReader(fh)
        rows = list(r)
        return list(r.fieldnames or []), rows


def canonical_csv_digest(path: Path) -> tuple[bool, int, str]:
    if not path.exists():
        return False, 0, ""
    cols, rows = _read_csv(path)
    recs = sorted(tuple((k, row.get(k, "")) for k in cols) for row in rows)
    h = hashlib.sha256(json.dumps({"cols": cols, "rows": recs}).encode()).hexdigest()
    return True, len(rows), h


def compare_run_outputs(base_out: Path, test_out: Path, n_expected: int, *, include_ranking: bool = True) -> dict:
    out: dict = {}
    csv_files = ["interactions.summary.csv", "interactions.csv", "interactions.coordinates.csv"]
    if include_ranking:
        csv_files.append("final_ranking.csv")
    for fn in csv_files:
        ea, na, ha = canonical_csv_digest(base_out / fn)
        eb, nb, hb = canonical_csv_digest(test_out / fn)
        exact_file = (ea and eb and c.md5(base_out / fn) == c.md5(test_out / fn))
        out[fn] = {
            "exists_both": ea and eb,
            "rows_base": na,
            "rows_test": nb,
            "canonical_equal": (ea and eb and ha == hb),
            "byte_equal": exact_file,
        }

    # Check candidate_index uniqueness in summary
    if (test_out / "interactions.summary.csv").exists():
        _, srows = _read_csv(test_out / "interactions.summary.csv")
        cidx = [r.get("candidate_index") for r in srows]
        out["summary_unique_candidate_indices"] = len(set(cidx))
        out["summary_duplicate_candidate_indices"] = len(cidx) - len(set(cidx))
        out["summary_expected_count_ok"] = len(srows) == n_expected and len(set(cidx)) == n_expected
    else:
        out["summary_expected_count_ok"] = False

    if include_ranking and (test_out / "final_ranking.csv").exists():
        try:
            n_rk, br, ba, bf, bph = al.recompute_ranking(test_out / "final_ranking.csv")
            out["ranking_recompute"] = {
                "n": n_rk, "bad_rank": br, "bad_agg": ba, "bad_final": bf, "bad_per_heavy": bph,
                "ok": (n_rk == n_expected and br == 0 and ba == 0 and bf == 0 and bph == 0),
            }
        except Exception as exc:  # noqa: BLE001
            out["ranking_recompute"] = {"ok": False, "error": str(exc)[:200]}

    pu = {p.name: c.md5(p) for p in sorted((base_out / "poses").glob("*")) if p.is_file()}
    pk = {p.name: c.md5(p) for p in sorted((test_out / "poses").glob("*")) if p.is_file()}
    out["poses_equal"] = bool(pu) and pu == pk
    out["n_poses_base"] = len(pu)
    out["n_poses_test"] = len(pk)
    return out


def check_manifest_and_prov(out_dir: Path, *, expect_resume: bool, expect_dock_only: bool) -> dict:
    mf_path = out_dir / "run_manifest.json"
    pv_path = out_dir / "PROVENANCE.md"
    if not mf_path.exists() or not pv_path.exists():
        return {"present": False}
    mf = json.loads(mf_path.read_text())
    pv = pv_path.read_text()
    rs = mf.get("run_stage") or {}
    eff = rs.get("effective_configuration") or {}
    res = {
        "present": True,
        "command": mf.get("command"),
        "dock_only": rs.get("dock_only"),
        "interactions_enabled": eff.get("interactions_enabled"),
        "resume_used": rs.get("resume_used"),
        "resumed_compound_count": rs.get("resumed_compound_count"),
        "funnel_selected": (mf.get("funnel") or {}).get("selected_compound_count"),
        "prov_has_resumed_yes": "- Resumed run: yes" in pv,
        "prov_has_seed_101": "- Docking random seed: 101" in pv,
        "prov_has_exhaustiveness_8": "- Docking exhaustiveness: 8" in pv,
        "prov_mentions_reconstruction": "reconstructed into MD-ready" in pv or "Complexes reconstructed successfully" in pv,
        "prov_mentions_plip": "PLIP" in pv,
    }
    if expect_dock_only:
        res["ok"] = (
            res["command"] == "dock"
            and res["dock_only"] is True
            and res["interactions_enabled"] is False
            and res["prov_has_seed_101"]
            and res["prov_has_exhaustiveness_8"]
            and not res["prov_mentions_reconstruction"]
            and not res["prov_mentions_plip"]
            and (res["resume_used"] is True and res["prov_has_resumed_yes"] if expect_resume else True)
        )
    else:
        res["ok"] = (
            res["command"] == "run"
            and res["dock_only"] is None
            and res["interactions_enabled"] is True
            and (
                (res["resume_used"] is True and (res["resumed_compound_count"] or 0) > 0 and res["prov_has_resumed_yes"])
                if expect_resume else True
            )
        )
    return res


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-dir", required=True, type=Path)
    ap.add_argument("--out-json", required=True, type=Path)
    ap.add_argument("--out-md", required=True, type=Path)
    a = ap.parse_args()

    rec = json.loads((a.out_dir / "mw_resume_record.json").read_text())
    n_lib = rec["library_n"]
    n_sub = len(rec["sub_library_ids"])

    # 1. Gate baselines
    g_w1 = compare_run_outputs(a.out_dir / "W1_U1" / "out", a.out_dir / "W1_U2" / "out", n_lib)
    g_w4 = compare_run_outputs(a.out_dir / "W4_U1" / "out", a.out_dir / "W4_U2" / "out", n_lib)

    # 2. Multi-cycle SIGKILL runs
    mc_checks = {}
    for tag, base_tag in (("W4_MC_rep1", "W4_U1"), ("W4_MC_rep2", "W4_U1"), ("W1_MC", "W1_U1")):
        arm = rec["arms"][tag]
        valid_kills = all(
            c_rec["killed"] and not c_rec["manifest_present"] and c_rec["rows_at_kill"] < n_lib and c_rec["rows_at_kill"] >= c_rec["target_k"]
            for c_rec in arm["cycles"]
        )
        strictly_increasing = [c_rec["rows_at_kill"] for c_rec in arm["cycles"]]
        cmp_out = compare_run_outputs(a.out_dir / base_tag / "out", a.out_dir / tag / "out", n_lib) if arm["final"]["rc"] == 0 else None
        mf_chk = check_manifest_and_prov(a.out_dir / tag / "out", expect_resume=True, expect_dock_only=False) if arm["final"]["rc"] == 0 else None
        mc_checks[tag] = {
            "workers": arm["workers"],
            "valid_kills": valid_kills,
            "rows_at_kills": strictly_increasing,
            "final": arm["final"],
            "outputs_match_baseline": cmp_out,
            "manifest_and_prov": mf_chk,
        }

    # 3. DD-492 truncated tail checks
    b_checks = {}
    for cname, cdata in rec["arms"]["N2-B"]["cases"].items():
        if "res" not in cdata:
            b_checks[cname] = cdata
            continue
        r = cdata["res"]
        tf = cdata["target_file"]
        names_target = tf in r["reason"]
        names_tail_cause = any(
            tok in r["reason"] for tok in (
                "does not end with a newline",
                "truncated or malformed trailing line",
                "malformed trailing",
                "ends inside a quoted field",
                "not valid CSV",
            )
        )
        b_checks[cname] = {
            "target_file": tf,
            "mode": cdata["mode"],
            "cls": r["cls"],
            "exc_class": r["exc_class"],
            "bytes_unchanged": cdata["bytes_unchanged"],
            "changed_files": cdata["changed_files"],
            "names_target_file": names_target,
            "names_tail_cause": names_tail_cause,
            "reason": r["reason"],
            "pass": (
                r["cls"] == "refused"
                and r["exc_class"] == "WriterError"
                and cdata["bytes_unchanged"]
                and names_target
                and names_tail_cause
            ),
        }

    # 4. DD-493 overwrite recovery check
    n2c = rec["arms"]["N2-C"]
    n2c_cmp = compare_run_outputs(a.out_dir / "W4_U1" / "out", a.out_dir / "N2C_overwrite" / "out", n_lib) if n2c["run2_resume"]["rc"] == 0 else None
    n2c_mf = check_manifest_and_prov(a.out_dir / "N2C_overwrite" / "out", expect_resume=True, expect_dock_only=False) if n2c["run2_resume"]["rc"] == 0 else None
    n2c_check = {
        "run1_artifacts_all_present": all(n2c["run1_artifacts"].values()),
        "n2c_kill_valid": (
            n2c["run2_kill"]["killed"]
            and n2c["run2_kill"].get("saw_fresh_overwrite_start", False)
            and n_sub < n2c["run2_kill"]["rows_at_kill"] < n_lib
        ),
        "post_kill_artifacts_all_cleared": all(not v for v in n2c["post_kill_artifacts"].values()),
        "post_kill_completed_at_none": n2c["post_kill_completed_at"] is None,
        "run2_resume": n2c["run2_resume"],
        "outputs_match_W4_U1": n2c_cmp,
        "manifest_and_prov": n2c_mf,
    }

    # 5. DD-494 dock provenance, resume, & cross-mode checks
    n2d = rec["arms"]["N2-D"]
    d1_mf = check_manifest_and_prov(a.out_dir / "N2D_dock_uninterrupted" / "out", expect_resume=False, expect_dock_only=True)
    d2_mf = check_manifest_and_prov(a.out_dir / "N2D_dock_kill_resume" / "out", expect_resume=True, expect_dock_only=True)
    d2_cmp = compare_run_outputs(a.out_dir / "N2D_dock_uninterrupted" / "out", a.out_dir / "N2D_dock_kill_resume" / "out", n_sub, include_ranking=False)
    n2d_check = {
        "D1_manifest_and_prov": d1_mf,
        "D2_manifest_and_prov": d2_mf,
        "D2_outputs_match_D1": d2_cmp,
        "D2_cross_run_refusal_pass": (
            n2d["D2_cross_run_refusal"]["cls"] == "refused"
            and "dock_only" in n2d["D2_cross_run_refusal"]["reason"]
            and n2d["D2_cross_bytes_unchanged"]
        ),
        "D3_cross_dock_refusal_pass": (
            n2d["D3_cross_dock_refusal"]["cls"] == "refused"
            and "dock_only" in n2d["D3_cross_dock_refusal"]["reason"]
            and n2d["D3_cross_bytes_unchanged"]
        ),
        "D2_cross_reason": n2d["D2_cross_run_refusal"]["reason"],
        "D3_cross_reason": n2d["D3_cross_dock_refusal"]["reason"],
    }

    summary_out = {
        "tree_sha": rec["tree_sha"],
        "n_lib": n_lib,
        "n_sub": n_sub,
        "target_ks": rec["target_ks"],
        "gate_W1_U1_vs_U2": g_w1,
        "gate_W4_U1_vs_U2": g_w4,
        "N2A_multicycle": mc_checks,
        "N2B_truncated_tail_DD492": b_checks,
        "N2C_overwrite_DD493": n2c_check,
        "N2D_dock_provenance_DD494": n2d_check,
    }
    a.out_json.write_text(json.dumps(summary_out, indent=2))

    def _ok_csvs(cmp_d: dict | None, include_rank: bool = True) -> bool:
        if not cmp_d:
            return False
        keys = ["interactions.summary.csv", "interactions.csv", "interactions.coordinates.csv"]
        if include_rank:
            keys.append("final_ranking.csv")
        return all(cmp_d[k]["canonical_equal"] for k in keys) and cmp_d.get("summary_expected_count_ok") and cmp_d.get("poses_equal")

    L = [
        "# Multi-Worker, Multi-Cycle SIGKILL Resume & DD-492..494 Validation: Analysis Summary",
        "",
        f"- **Tree SHA:** `{rec['tree_sha']}`, Receptor `{rec['receptor']}`, Library `n={n_lib}` (subset `n={n_sub}`), `seed=101`, targets `{rec['target_ks']}`",
        f"- **Gate `W1_U1` vs `W1_U2` (`workers=1`):** canonical CSVs & poses match = `{_ok_csvs(g_w1)}`",
        f"- **Gate `W4_U1` vs `W4_U2` (`workers=4`):** canonical CSVs & poses match = `{_ok_csvs(g_w4)}`",
        "",
        "## Arm N2-A: Multi-Cycle Real SIGKILL + Resume",
        "",
        "| Run | Workers | Rows at kills (3 cycles) | Valid kills | Final | Canonical CSV+Rank+Poses == Baseline | Manifest/PROVENANCE OK |",
        "|---|---|---|---|---|---|---|",
    ]
    for tag, chk in mc_checks.items():
        match_ok = _ok_csvs(chk["outputs_match_baseline"])
        mf_ok = (chk["manifest_and_prov"] or {}).get("ok")
        L.append(f"| `{tag}` | `{chk['workers']}` | `{chk['rows_at_kills']}` | `{chk['valid_kills']}` | `{chk['final']['cls']}` | `{match_ok}` | `{mf_ok}` |")

    L += [
        "",
        "## Arm N2-B: Synthetic Truncated-Tail Integrity (DD-492)",
        "",
        "| Case | Target file | Mode | Outcome (`exc_class`) | Bytes unchanged | Pass |",
        "|---|---|---|---|---|---|",
    ]
    for cname, chk in b_checks.items():
        L.append(f"| `{cname}` | `{chk.get('target_file')}` | `{chk.get('mode')}` | `{chk.get('cls')} ({chk.get('exc_class')})` | `{chk.get('bytes_unchanged')}` | `{chk.get('pass')}` |")

    L += [
        "",
        "## Arm N2-C: Interrupted `--overwrite` Recovery (DD-493)",
        "",
        f"- Run 1 (`n={n_sub}`) completion artifacts all present before overwrite: `{n2c_check['run1_artifacts_all_present']}`",
        f"- Post-kill (`Run 2 --overwrite` SIGKILL'd at `rows={n2c['run2_kill']['rows_at_kill']}`): kill_valid = `{n2c_check['n2c_kill_valid']}`, stale completion artifacts all cleared = `{n2c_check['post_kill_artifacts_all_cleared']}`, `completed_at is None` = `{n2c_check['post_kill_completed_at_none']}`",
        f"- Resume after killed overwrite: `cls={n2c['run2_resume']['cls']}`, matches `W4_U1` = `{_ok_csvs(n2c_cmp)}`, manifest/PROVENANCE OK = `{(n2c_mf or {}).get('ok')}`",
        "",
        "## Arm N2-D: `dock` Provenance, `dock --resume`, & Cross-Mode Refusals (DD-494)",
        "",
        f"- `D1` uninterrupted `dock --config`: manifest & `PROVENANCE.md` OK (zero false reconstruction/PLIP claims) = `{d1_mf.get('ok')}`",
        f"- `D2` `dock` kill (`rows={n2d['D2_kill']['rows_at_kill']}`) + `run` cross-mode refusal pass (bytes unchanged) = `{n2d_check['D2_cross_run_refusal_pass']}` (`{n2d_check['D2_cross_reason'][:120]}`)",
        f"- `D2` resumed via `dock --resume auto`: matches `D1` (`interactions.summary.csv` + poses) = `{d2_cmp['interactions.summary.csv']['canonical_equal'] and d2_cmp['poses_equal']}`, manifest & `PROVENANCE.md` OK = `{d2_mf.get('ok')}`",
        f"- `D3` `run` kill (`rows={n2d['D3_run_kill']['rows_at_kill']}`) + `dock --resume auto` cross-mode refusal pass (bytes unchanged) = `{n2d_check['D3_cross_dock_refusal_pass']}` (`{n2d_check['D3_cross_reason'][:120]}`)",
    ]

    a.out_md.write_text("\n".join(L) + "\n")
    print(json.dumps({
        "gate_W1": _ok_csvs(g_w1),
        "gate_W4": _ok_csvs(g_w4),
        "N2A": {k: {"match": _ok_csvs(v["outputs_match_baseline"]), "mf": (v["manifest_and_prov"] or {}).get("ok")} for k, v in mc_checks.items()},
        "N2B_pass": sum(1 for v in b_checks.values() if v.get("pass")),
        "N2B_total": len(b_checks),
        "N2C_kill_valid": n2c_check["n2c_kill_valid"],
        "N2C_cleared": n2c_check["post_kill_artifacts_all_cleared"],
        "N2C_match": _ok_csvs(n2c_cmp),
        "N2D_D1_ok": d1_mf.get("ok"),
        "N2D_D2_ok": d2_mf.get("ok"),
        "N2D_cross_run_ok": n2d_check["D2_cross_run_refusal_pass"],
        "N2D_cross_dock_ok": n2d_check["D3_cross_dock_refusal_pass"],
    }, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
