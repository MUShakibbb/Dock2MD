"""Compare Bundle R1 (EV-BENCH-310 on 6d2b94f2) against frozen EV-BENCH-279 / 2026-11-08
and EV-BENCH-295 (2026-11-11 postfix rerun), plus workstation vs dock2md-ci parity, T3, T8,
DRAFT H, and T9 line counts. Read-only on frozen/new run directories; writes --out-json/--out-md.

Usage:
    PYTHONNOUSERSITE=1 PYTHONPATH=<WT>/src python validation/release_anchor_2026_11_18/compare_r1.py \
        --wt <WT> --root-out <ROOT_OUT> --out-json <json> --out-md <md>
"""

from __future__ import annotations

import argparse
import hashlib
import json
import re
import subprocess
import sys
from collections import Counter
from pathlib import Path


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _popc_table(path: Path) -> dict[str, dict]:
    d = json.loads(path.read_text())
    r = d.get("records") or d.get("results") or d
    return r if isinstance(r, dict) else {x.get("system") or x.get("system_id") or x.get("id"): x for x in r}


def _outcome(r: dict) -> str:
    return r.get("outcome") or r.get("status") or r.get("class") or ""


def compare_t4(n1_sdf: Path, r1_t4: Path, r1_ci_t4g: Path) -> dict:
    old_2026_11_08_t4 = Path("/mnt/d/Research_works/Dock2MD/validation_f/t4_independent_stereo_2026-11-08_run2")
    old_2026_11_11 = Path("/mnt/d/Research_works/Dock2MD/Claude/postfix_rerun_2026-11-11")
    old_2026_11_11_ci = old_2026_11_11 / "ci_rdkit2025"

    g_ws = json.loads((n1_sdf / "gated_builds.json").read_text())
    g_ci = json.loads((r1_ci_t4g / "gated_builds.json").read_text())
    g_prev = json.loads((old_2026_11_11 / "t4_gated" / "gated_builds.json").read_text())

    def map_g(d):
        return {r["system"]: (r["class"], r["returncode"]) for r in d["results"]}

    m_ws, m_ci, m_prev = map_g(g_ws), map_g(g_ci), map_g(g_prev)
    diff_ws_ci = [k for k in m_ws if m_ws[k] != m_ci.get(k)]
    diff_ws_prev = [k for k in m_ws if m_ws[k] != m_prev.get(k)]

    t4_new_sum = json.loads((r1_t4 / "summary.json").read_text())
    t4_1111_sum = json.loads((old_2026_11_11 / "t4" / "summary.json").read_text())
    t4_1108_sum = json.loads((old_2026_11_08_t4 / "summary.json").read_text())

    res_new = json.loads((r1_t4 / "results.json").read_text())["results"]
    res_1111 = json.loads((old_2026_11_11 / "t4" / "results.json").read_text())["results"]

    def verdicts_map(rows):
        out = {}
        for r in rows:
            subs = {}
            for sk, sv in r.get("subjects", {}).items():
                if isinstance(sv, dict) and not sv.get("missing"):
                    subs[sk] = {rt: sv.get(rt, {}).get("verdict") for rt in ("R1_rdkit", "R2_posebusters", "R3_openbabel")}
            out[(r["population"], r["system"])] = subs
        return out

    vn, vo = verdicts_map(res_new), verdicts_map(res_1111)
    verdict_diffs = [k for k in vn if vn[k] != vo.get(k)]

    return {
        "gated_ws_summary": g_ws["summary"],
        "gated_ci_summary": g_ci["summary"],
        "gated_1111_summary": g_prev["summary"],
        "gated_ws_vs_ci_diffs": diff_ws_ci,
        "gated_ws_vs_1111_diffs": diff_ws_prev,
        "t4_n_results": len(res_new),
        "t4_summary_equal_1111": t4_new_sum["summary"] == t4_1111_sum["summary"],
        "t4_summary_equal_1108": t4_new_sum["summary"] == t4_1108_sum["summary"],
        "t4_verdict_diffs_vs_1111": len(verdict_diffs),
        "t4_named_cases": t4_new_sum.get("named_cases"),
        "t4_route_only_flags": t4_new_sum.get("route_only_flags"),
    }


def compare_popc(r1_ws: Path, r1_ci: Path) -> dict:
    frozen = _popc_table(Path("/mnt/d/Research_works/Dock2MD/validation_f_c/population_c_production/population_c_checkpoint.json"))
    prev1111 = _popc_table(Path("/mnt/d/Research_works/Dock2MD/Claude/postfix_rerun_2026-11-11/t2_popc/population_c_checkpoint.json"))
    ws = _popc_table(r1_ws / "t2_popc" / "population_c_checkpoint.json")
    ci = _popc_table(r1_ci / "t2_popc" / "population_c_checkpoint.json")

    def _reason(r: dict) -> str:
        return r.get("reason") or r.get("typed_reason") or ""

    return {
        "n_ws": len(ws),
        "n_ci": len(ci),
        "ws_tally": dict(Counter(_outcome(v) for v in ws.values())),
        "ci_tally": dict(Counter(_outcome(v) for v in ci.values())),
        "frozen_tally": dict(Counter(_outcome(v) for v in frozen.values())),
        "ws_vs_ci_diffs": [(k, _outcome(ws[k]), _outcome(ci[k])) for k in ws if _outcome(ws[k]) != _outcome(ci.get(k, {}))],
        "ws_vs_ci_reason_diffs": [(k, _reason(ws[k]), _reason(ci.get(k, {}))) for k in ws if (_outcome(ws[k]), _reason(ws[k])) != (_outcome(ci.get(k, {})), _reason(ci.get(k, {})))],
        "ws_vs_frozen_diffs": [(k, _outcome(frozen[k]), _outcome(ws[k])) for k in ws if _outcome(frozen.get(k, {})) != _outcome(ws[k])],
        "ws_vs_1111_diffs": [(k, _outcome(prev1111[k]), _outcome(ws[k])) for k in ws if _outcome(prev1111.get(k, {})) != _outcome(ws[k])],
        "ws_vs_1111_reason_diffs": [(k, (_outcome(prev1111.get(k, {})), _reason(prev1111.get(k, {}))), (_outcome(ws[k]), _reason(ws[k]))) for k in ws if (_outcome(prev1111.get(k, {})), _reason(prev1111.get(k, {}))) != (_outcome(ws[k]), _reason(ws[k]))],
    }


def _popb_map(path: Path, field: str) -> dict[str, str]:
    rows = json.loads(path.read_text())
    if isinstance(rows, dict):
        for k in ("results", "records", "rows"):
            if k in rows:
                rows = rows[k]
                break
    return {r["system"]: str(r[field]) for r in rows}


def compare_popb(r1_ws: Path, r1_ci: Path) -> dict:
    p1111 = Path("/mnt/d/Research_works/Dock2MD/Claude/postfix_rerun_2026-11-11")
    f0_ws = _popb_map(r1_ws / "t2_popb_f0" / "rerun.json", "f0")
    f0_ci = _popb_map(r1_ci / "t2_popb_f0" / "rerun.json", "f0")
    f0_prev = _popb_map(p1111 / "t2_popb_f0" / "rerun.json", "f0")

    pt_ws = _popb_map(r1_ws / "t2_popb_ptmpl" / "ptmpl_rerun.json", "status")
    pt_ci = _popb_map(r1_ci / "t2_popb_ptmpl" / "ptmpl_rerun.json", "status")
    pt_prev = _popb_map(p1111 / "t2_popb_ptmpl" / "ptmpl_rerun.json", "status")

    return {
        "f0": {
            "n_ws": len(f0_ws),
            "n_ci": len(f0_ci),
            "ws_tally": dict(Counter(f0_ws.values())),
            "ci_tally": dict(Counter(f0_ci.values())),
            "ws_vs_ci_diffs": [(k, f0_ws[k], f0_ci.get(k)) for k in f0_ws if f0_ws[k] != f0_ci.get(k)],
            "ws_vs_1111_diffs": [(k, f0_prev.get(k), f0_ws[k]) for k in f0_ws if f0_prev.get(k) != f0_ws[k]],
        },
        "ptmpl": {
            "n_ws": len(pt_ws),
            "n_ci": len(pt_ci),
            "ws_tally": dict(Counter(pt_ws.values())),
            "ci_tally": dict(Counter(pt_ci.values())),
            "ws_vs_ci_diffs": [(k, pt_ws[k], pt_ci.get(k)) for k in pt_ws if pt_ws[k] != pt_ci.get(k)],
            "ws_vs_1111_diffs": [(k, pt_prev.get(k), pt_ws[k]) for k in pt_ws if pt_prev.get(k) != pt_ws[k]],
        },
    }


def _outcome_line(entry: dict) -> str:
    txt = " ".join(entry.get("last_lines") or [])
    m = re.search(r"DOCK2MD_OUTCOME:[^\n]*", txt)
    return (m.group(0) if m else txt[-100:]).strip()


def compare_t8(r1_ws: Path) -> dict:
    old1 = json.loads(Path("/mnt/d/Research_works/Dock2MD/validation_f/t8_md_scope_probe_2026-11-08/results.json").read_text())
    pre1 = json.loads(Path("/mnt/d/Research_works/Dock2MD/Claude/prerelease_rerun_2026-11-09/t8_arm1/results.json").read_text())
    new1 = json.loads((r1_ws / "t8_arm1" / "results.json").read_text())

    old2 = json.loads(Path("/mnt/d/Research_works/Dock2MD/validation_f/t8_md_scope_probe_arm2_2026-11-08/results.json").read_text())
    pre2 = json.loads(Path("/mnt/d/Research_works/Dock2MD/Claude/prerelease_rerun_2026-11-09/t8_arm2/results.json").read_text())
    new2 = json.loads((r1_ws / "t8_arm2" / "results.json").read_text())

    def cmp_arm(a_old, a_pre, a_new):
        mo = {r["entry"]: r for r in a_old["results"]}
        mp = {r["entry"]: r for r in a_pre["results"]}
        mn = {r["entry"]: r for r in a_new["results"]}
        diffs = []
        for k in sorted(mo):
            c_old = mo[k]["classification_provisional"]
            c_pre = mp[k]["classification_provisional"]
            c_new = mn[k]["classification_provisional"]
            if len({c_old, c_pre, c_new}) > 1 or _outcome_line(mp[k]) != _outcome_line(mn[k]):
                diffs.append({"entry": k, "old": c_old, "pre1109": c_pre, "new": c_new, "outcome_pre": _outcome_line(mp[k]), "outcome_new": _outcome_line(mn[k])})
        return {
            "n": len(mn),
            "complete": a_new["complete"],
            "classes_new": {k: mn[k]["classification_provisional"] for k in sorted(mn)},
            "diffs_vs_2026_11_08_or_11_09": diffs,
        }

    return {"arm1": cmp_arm(old1, pre1, new1), "arm2": cmp_arm(old2, pre2, new2)}


def check_t3(wt: Path, r1_ws: Path) -> dict:
    t3_dir = r1_ws / "t3" / "protein-ligand-basic"
    ro = t3_dir / "amber" / "run_output"
    mf_path = ro / "run_manifest.json"
    if not mf_path.exists():
        return {"present": False}
    mf = json.loads(mf_path.read_text())
    md_stage = mf.get("md_stage") or {}
    inp = md_stage.get("input_provenance") or {}
    ui = inp.get("user_inputs") or {}
    ex_dir = wt / "examples" / "protein-ligand-basic"
    expected_hashes = {
        "receptor": sha256(ex_dir / "receptor.pdb"),
        "complex": sha256(ex_dir / "docked_complex.pdb"),
        "ligand": sha256(ex_dir / "reference_ligand.sdf"),
    }
    hash_matches = {
        "receptor": (ui.get("receptor") or {}).get("sha256") == expected_hashes["receptor"] and inp.get("receptor_source_sha256") == expected_hashes["receptor"],
        "complex": (ui.get("complex") or {}).get("sha256") == expected_hashes["complex"],
        "ligand": (ui.get("reference_ligand") or {}).get("sha256") == expected_hashes["ligand"],
    }
    analysis_files = [
        "analysis/rmsd.csv",
        "analysis/rmsf.csv",
        "analysis/radius_of_gyration.csv",
        "analysis/sasa.csv",
        "analysis/interaction_occupancy.csv",
        "analysis/frame_interactions.csv",
        "analysis/retention.csv",
        "analysis/report.md",
        "md.ledger.csv",
        "PROVENANCE.md",
        "CITATION.txt",
    ]
    files_ok = {fn: (ro / fn).exists() and (ro / fn).stat().st_size > 0 for fn in analysis_files}
    figs = sorted(p.name for p in (ro / "analysis" / "figures").glob("*.png")) if (ro / "analysis" / "figures").exists() else []
    ledger_lines = (ro / "md.ledger.csv").read_text().splitlines() if (ro / "md.ledger.csv").exists() else []
    return {
        "present": True,
        "dock2md_version": mf.get("dock2md_version"),
        "gromacs_version": md_stage.get("gromacs_version"),
        "stage_wall_seconds": md_stage.get("stage_wall_seconds"),
        "expected_hashes": expected_hashes,
        "hash_matches": hash_matches,
        "files_ok": files_ok,
        "all_files_ok": all(files_ok.values()),
        "n_figures": len(figs),
        "figures": figs,
        "ledger_lines": len(ledger_lines),
    }


def check_draft_h(r1_ws: Path) -> dict:
    p = r1_ws / "draft_h" / "draft_h_transcript.json"
    if not p.exists():
        return {"present": False}
    d = json.loads(p.read_text())
    by_lbl = {s["label"]: s for s in d["steps"]}
    phenol_txt = by_lbl["step4_phenol_refusal"]["stderr"] + by_lbl["step4_phenol_refusal"]["stdout"]
    aniline_txt = by_lbl["step4_aniline_refusal"]["stderr"] + by_lbl["step4_aniline_refusal"]["stdout"]
    return {
        "present": True,
        "version_stdout": by_lbl["step1_version"]["stdout"].strip(),
        "doctor_with_gmx_rc": by_lbl["step1_doctor_with_gmx"]["returncode"],
        "doctor_nogmx_rc": by_lbl["step1_doctor_nogmx"]["returncode"],
        "detect_ligand": by_lbl["step2_detect_ligand"]["stdout"].strip(),
        "reconstruct_rc": by_lbl["step3_reconstruct_ligand"]["returncode"],
        "prepare_complex_rc": by_lbl["step3_prepare_complex"]["returncode"],
        "prepared_hetatm_count": d["prepared_complex_hetatm_count"],
        "phenol_none_present": "'None'" in phenol_txt,
        "aniline_none_present": "'None'" in aniline_txt,
        "phenol_names_jz4": "JZ4" in phenol_txt,
        "aniline_names_jz4": "JZ4" in aniline_txt,
        "missing_ref_rc": by_lbl["step4_missing_ref_refusal"]["returncode"],
        "missing_ref_has_traceback": "Traceback" in (by_lbl["step4_missing_ref_refusal"]["stderr"] + by_lbl["step4_missing_ref_refusal"]["stdout"]),
        "missing_ref_outcome": [ln for ln in (by_lbl["step4_missing_ref_refusal"]["stderr"] + by_lbl["step4_missing_ref_refusal"]["stdout"]).splitlines() if "DOCK2MD_OUTCOME" in ln],
        "neg001_rc": by_lbl["step4_neg001"]["returncode"],
        "validate_config_rc": by_lbl["step5_validate_config"]["returncode"],
        "md_nogmx_rc": by_lbl["step5_md_run_nogmx"]["returncode"],
        "unexpected_bad_outputs": d["unexpected_bad_outputs"],
    }


def run_t9(wt: Path) -> dict:
    script = Path("/home/mushakibbb/Gromacs/wt-manuscript-2026-11-17/positioning/mapping/trace/t9_effort_count.py")
    if not script.exists():
        return {"present": False}
    r = subprocess.run([sys.executable, str(script), str(wt)], capture_output=True, text=True, timeout=60)
    return {"present": True, "returncode": r.returncode, "stdout": r.stdout, "stderr": r.stderr}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--wt", required=True, type=Path)
    ap.add_argument("--root-out", required=True, type=Path)
    ap.add_argument("--out-json", required=True, type=Path)
    ap.add_argument("--out-md", required=True, type=Path)
    a = ap.parse_args()

    n1_sdf = a.root_out / "n1_mol2" / "t4_gated_sdf"
    r1_ws = a.root_out / "r1_anchor"
    r1_ci = r1_ws / "ci_rdkit2025"

    out = {
        "tree_sha_ws": (r1_ws / "tree_sha.txt").read_text().splitlines()[0] if (r1_ws / "tree_sha.txt").exists() else "",
        "tree_sha_ci": (r1_ci / "tree_sha.txt").read_text().splitlines()[0] if (r1_ci / "tree_sha.txt").exists() else "",
        "T4": compare_t4(n1_sdf, r1_ws / "t4", r1_ci / "t4_gated"),
        "T2_PopC": compare_popc(r1_ws, r1_ci),
        "T2_PopB": compare_popb(r1_ws, r1_ci),
        "T8": compare_t8(r1_ws),
        "T3": check_t3(a.wt, r1_ws),
        "DRAFT_H": check_draft_h(r1_ws),
        "T9": run_t9(a.wt),
    }
    a.out_json.write_text(json.dumps(out, indent=2))

    L = [
        "# Bundle R1 Release-Tree (`6d2b94f2`) Anchor Re-Run Comparison",
        "",
        f"- **Workstation tree SHA:** `{out['tree_sha_ws']}` | **CI lock-env tree SHA:** `{out['tree_sha_ci']}`",
        "",
        "## 1. T4 (138 Registry Gated Builds + 610 Three-Route Evaluations)",
        f"- Workstation gated: `{out['T4']['gated_ws_summary']}` | CI RDKit 2025.09.5 gated: `{out['T4']['gated_ci_summary']}` | Diffs ws vs ci: `{len(out['T4']['gated_ws_vs_ci_diffs'])}` | Diffs vs `2026-11-11`: `{len(out['T4']['gated_ws_vs_1111_diffs'])}`",
        f"- 3-route `run_t4` (`n={out['T4']['t4_n_results']}`): summary equal `2026-11-11` = `{out['T4']['t4_summary_equal_1111']}`, equal `2026-11-08` = `{out['T4']['t4_summary_equal_1108']}`, per-subject verdict diffs vs `2026-11-11` = `{out['T4']['t4_verdict_diffs_vs_1111']}`",
        "",
        "## 2. T2 Population C (n=472) & Population B (n=600 x 2 arms)",
        f"- Pop C workstation (`n={out['T2_PopC']['n_ws']}`): `{out['T2_PopC']['ws_tally']}` | CI (`n={out['T2_PopC']['n_ci']}`): `{out['T2_PopC']['ci_tally']}` | Diffs ws vs ci: `{len(out['T2_PopC']['ws_vs_ci_diffs'])}` | vs frozen: `{len(out['T2_PopC']['ws_vs_frozen_diffs'])}` | vs `2026-11-11`: `{len(out['T2_PopC']['ws_vs_1111_diffs'])}`",
        f"- Pop B `P-xtal/F0` (`n={out['T2_PopB']['f0']['n_ws']}`): `{out['T2_PopB']['f0']['ws_tally']}` | Diffs ws vs ci: `{len(out['T2_PopB']['f0']['ws_vs_ci_diffs'])}` | vs `2026-11-11`: `{len(out['T2_PopB']['f0']['ws_vs_1111_diffs'])}`",
        f"- Pop B `P-tmpl/F0` (`n={out['T2_PopB']['ptmpl']['n_ws']}`): `{out['T2_PopB']['ptmpl']['ws_tally']}` | Diffs ws vs ci: `{len(out['T2_PopB']['ptmpl']['ws_vs_ci_diffs'])}` | vs `2026-11-11`: `{len(out['T2_PopB']['ptmpl']['ws_vs_1111_diffs'])}`",
        "",
        "## 3. T8 MD Scope Probe (Arms 1 & 2)",
        f"- Arm 1 (`n={out['T8']['arm1']['n']}`, complete={out['T8']['arm1']['complete']}): diffs vs 11-08/11-09 = `{len(out['T8']['arm1']['diffs_vs_2026_11_08_or_11_09'])}` `{out['T8']['arm1']['diffs_vs_2026_11_08_or_11_09']}`",
        f"- Arm 2 (`n={out['T8']['arm2']['n']}`, complete={out['T8']['arm2']['complete']}): diffs vs 11-08/11-09 = `{len(out['T8']['arm2']['diffs_vs_2026_11_08_or_11_09'])}` `{out['T8']['arm2']['diffs_vs_2026_11_08_or_11_09']}`",
        "",
        "## 4. T3 Worked Example (`examples/protein-ligand-basic/amber/project.yaml --threads 8`)",
        f"- Manifest present: `{out['T3'].get('present')}`, version `{out['T3'].get('dock2md_version')}`, GROMACS `{out['T3'].get('gromacs_version')}`, hash matches `{out['T3'].get('hash_matches')}`, all files OK `{out['T3'].get('all_files_ok')}`, figures (`{out['T3'].get('n_figures')}`): `{out['T3'].get('figures')}`",
        "",
        "## 5. DRAFT H Transcript (`0.5.0` `6d2b94f2`)",
        f"- Version: `{out['DRAFT_H'].get('version_stdout')}` | `doctor --profile md-gromacs` rc (with/without gmx): `{out['DRAFT_H'].get('doctor_with_gmx_rc')}/{out['DRAFT_H'].get('doctor_nogmx_rc')}`",
        f"- Refusal `'None'` bug absent (phenol/aniline): `{not out['DRAFT_H'].get('phenol_none_present')}` / `{not out['DRAFT_H'].get('aniline_none_present')}` | Missing-ref traceback: `{out['DRAFT_H'].get('missing_ref_has_traceback')}` ({out['DRAFT_H'].get('missing_ref_outcome')})",
        "",
        "## 6. T9 Effort Count Output",
        "```text",
        out["T9"].get("stdout", "").rstrip(),
        "```",
    ]
    a.out_md.write_text("\n".join(L) + "\n")
    print(json.dumps({
        "t4_diffs_ci": len(out["T4"]["gated_ws_vs_ci_diffs"]),
        "t4_diffs_1111": out["T4"]["t4_verdict_diffs_vs_1111"],
        "popc_diffs_ci": len(out["T2_PopC"]["ws_vs_ci_diffs"]),
        "popc_diffs_frozen": len(out["T2_PopC"]["ws_vs_frozen_diffs"]),
        "popb_f0_diffs_1111": len(out["T2_PopB"]["f0"]["ws_vs_1111_diffs"]),
        "popb_pt_diffs_1111": len(out["T2_PopB"]["ptmpl"]["ws_vs_1111_diffs"]),
        "t8_arm1_diffs": len(out["T8"]["arm1"]["diffs_vs_2026_11_08_or_11_09"]),
        "t8_arm2_diffs": len(out["T8"]["arm2"]["diffs_vs_2026_11_08_or_11_09"]),
        "t3_ok": out["T3"].get("all_files_ok") and all((out["T3"].get("hash_matches") or {}).values()),
        "draft_h_clean": (
            not out["DRAFT_H"].get("phenol_none_present")
            and not out["DRAFT_H"].get("aniline_none_present")
            and out["DRAFT_H"].get("phenol_names_jz4")
            and out["DRAFT_H"].get("aniline_names_jz4")
            and not out["DRAFT_H"].get("missing_ref_has_traceback")
        ),
    }, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
