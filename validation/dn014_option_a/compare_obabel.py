"""
DN-014 option (a): compare the two builds' Open Babel outputs (S1, S2, S3, C4,
positive control) against the signed-off criteria (DN-014, commit 72a00a7).

    python compare_obabel.py RESULTS_DIR COMPARATOR_REPORT STAGE3_RUNS OUT_JSON C4_OUT_JSON

Classes are kept apart and never pooled (CLAUDE.md §0.8):
  concordant / discordant / crash_both / crash_asymmetric.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

from rdkit import Chem, RDLogger
from scipy.stats import beta

RDLogger.DisableLog("rdApp.*")
DECL, CAND = "dn014-bdecl", "dn014-bcand"


def load(results_dir: Path, build: str) -> dict:
    d = json.loads((results_dir / build / "obabel_results.json").read_text())
    return d["build"], {(r["surface"], r["key"]): r for r in d["results"]}


def ok(r: dict) -> bool:
    return r["returncode"] == 0 and bool(r.get("records")) and not r["records"][0].get("parse_error")


def compare_mol(a: dict, b: dict) -> tuple[bool, list[str], bool]:
    """(discordant, reasons, kekule_only_difference). Heavy atoms matched by coordinates."""
    reasons = []
    ka = {tuple(x["xyz"]): x for x in a["atoms"]}
    kb = {tuple(x["xyz"]): x for x in b["atoms"]}
    if set(ka) != set(kb):
        return True, ["heavy-atom set differs"], False
    for k in ka:
        x, y = ka[k], kb[k]
        if x["el"] != y["el"]:
            reasons.append(f"element {x['el']}->{y['el']}")
        if x["q"] != y["q"]:
            reasons.append(f"{x['el']}@{k}: charge {x['q']}->{y['q']}")
        if x["nH"] != y["nH"]:
            reasons.append(f"{x['el']}@{k}: H {x['nH']}->{y['nH']}")
    if a["net_charge"] != b["net_charge"]:
        reasons.append(f"net charge {a['net_charge']}->{b['net_charge']}")

    # Bonds keyed by the coordinate pair, so atom-index order cannot matter.
    def bond_set(rec, field):
        pos = {x["idx"]: tuple(x["xyz"]) for x in rec["atoms"]}
        return {(frozenset((pos[i], pos[j])), o) for i, j, o in rec.get(field, [])}

    kekule_only = False
    if "bonds_arom" in a and "bonds_arom" in b:
        if bond_set(a, "bonds_arom") != bond_set(b, "bonds_arom"):
            reasons.append("bond orders differ (aromaticity-perceived)")
        elif bond_set(a, "bonds_raw") != bond_set(b, "bonds_raw"):
            kekule_only = True
    elif bond_set(a, "bonds_raw") != bond_set(b, "bonds_raw"):
        reasons.append("bond orders differ (raw; sanitize failed in a build)")
    return bool(reasons), reasons, kekule_only


def classify(ra: dict, rb: dict) -> dict:
    oa, ob = ok(ra), ok(rb)
    if not oa and not ob:
        return {"class": "crash_both"}
    if oa != ob:
        return {"class": "crash_asymmetric", "crashed": DECL if not oa else CAND}
    a, b = ra["records"], rb["records"]
    if len(a) != len(b):
        return {"class": "discordant", "reasons": [f"record count {len(a)}->{len(b)}"]}
    reasons, kek = [], False
    for x, y in zip(a, b):
        d, rs, k = compare_mol(x, y)
        reasons += rs
        kek = kek or k
    return {"class": "discordant" if reasons else "concordant", "reasons": reasons, "kekule_only": kek,
            "inchi": [a[0].get("inchi"), b[0].get("inchi")]}


def cp_upper(k: int, n: int) -> float:
    return 1.0 if k >= n else float(beta.ppf(0.975, k + 1, n - k))


def main() -> None:
    results_dir, comp_report, runs_dir, out_json, c4_json = map(Path, sys.argv[1:6])
    build_a, A = load(results_dir, DECL)
    build_b, B = load(results_dir, CAND)
    out = {"builds": {DECL: build_a, CAND: build_b}}

    # ---- validity (not results) ----
    ca, cb = A[("control", "AZA")]["records"][0], B[("control", "AZA")]["records"][0]
    control = {
        DECL: {"n_atoms": ca["n_atoms"], "net_charge": ca["net_charge"]},
        CAND: {"n_atoms": cb["n_atoms"], "net_charge": cb["net_charge"]},
    }
    control["reproduced"] = (ca["n_atoms"], ca["net_charge"]) == (13, 1) and (cb["n_atoms"], cb["net_charge"]) == (14, 0)
    versions_ok = build_a["OBReleaseVersion"] == "3.1.0" and build_b["OBReleaseVersion"] == "3.2.1"
    out["validity"] = {"positive_control": control, "versions_ok": versions_ok,
                       "manifest_hashes": "verified in run_obabel_build.py (a mismatch aborts the run)",
                       "valid": bool(control["reproduced"] and versions_ok)}

    # ---- S1 (criterion 1) ----
    s1 = {}
    for key in sorted(k for (s, k) in A if s == "S1"):
        s1[key] = classify(A[("S1", key)], B[("S1", key)])
    n = len(s1)
    counts = {c: sum(1 for v in s1.values() if v["class"] == c)
              for c in ("concordant", "discordant", "crash_both", "crash_asymmetric")}
    k = counts["discordant"]
    up = cp_upper(k, n)
    out["S1"] = {
        "n": n, "counts": counts,
        "kekule_only_among_concordant": sum(1 for v in s1.values() if v["class"] == "concordant" and v.get("kekule_only")),
        "discordant_rate": k / n, "cp95_upper": up,
        "criterion_1_pass": (k / n <= 0.01) and (up <= 0.03),
        "by_cohort": {c: {cl: sum(1 for kk, v in s1.items() if kk.startswith(c) and v["class"] == cl)
                          for cl in counts} for c in ("valF/", "valG/")},
        "discordant": {kk: v["reasons"] for kk, v in s1.items() if v["class"] == "discordant"},
        "crash_asymmetric": {kk: v["crashed"] for kk, v in s1.items() if v["class"] == "crash_asymmetric"},
    }

    # ---- S2, S3 (criterion 2) ----
    s23 = {}
    for (s, key) in sorted(A):
        if s not in ("S2", "S3"):
            continue
        ra, rb = A[(s, key)], B[(s, key)]
        if s == "S2":
            fa = [(f["name"], [(r["n_atoms"], r["n_bonds"], r["types"]) for r in f["records"]]) for f in ra["files"]]
            fb = [(f["name"], [(r["n_atoms"], r["n_bonds"], r["types"]) for r in f["records"]]) for f in rb["files"]]
            same = (ra["returncode"], fa) == (rb["returncode"], fb)
        elif key == "receptor_to_mol2":
            ta = [(r["n_atoms"], r["n_bonds"], r["types"]) for r in ra["records"]]
            tb = [(r["n_atoms"], r["n_bonds"], r["types"]) for r in rb["records"]]
            same = (ra["returncode"], ta) == (rb["returncode"], tb)
            if not same and ta and tb:
                diff = [(i, x, y) for i, (x, y) in enumerate(zip(ta[0][2], tb[0][2])) if x != y]
                s23[f"{s}:{key}:type_diffs"] = {"n": len(diff), "first": diff[:20],
                                                "atoms": [ta[0][0], tb[0][0]], "bonds": [ta[0][1], tb[0][1]]}
        else:
            same = classify(ra, rb)["class"] == "concordant"
        s23[f"{s}:{key}"] = "concordant" if same else "discordant"
    n_disc = sum(1 for k2, v in s23.items() if v == "discordant")
    out["S2_S3"] = {"records": s23, "discordant": n_disc, "criterion_2_pass": n_disc == 0}

    # ---- C4 (descriptive; EV-BENCH-230 sensitivity) ----
    comp = json.loads(comp_report.read_text())
    evaluable = {f"{s['pdb_id']}_{s['ccd_id']}" for s in comp["systems"]}
    c4 = {}
    for (s, key) in sorted(A):
        if s != "C4":
            continue
        common = runs_dir / key / "common"
        ideal = next(common.glob("*_ideal.sdf"))
        ref = next(Chem.SDMolSupplier(str(ideal), removeHs=False, sanitize=False))
        ccd_q = Chem.GetFormalCharge(ref)
        row = {"ccd_net_charge": ccd_q, "evaluable_108": key in evaluable}
        for build, R in ((DECL, A), (CAND, B)):
            r = R[(s, key)]
            if ok(r):
                q = r["records"][0]["net_charge"]
                row[build] = {"net_charge": q, "matches_ccd": q == ccd_q,
                              "atom_charges": [(x["el"], x["q"]) for x in r["records"][0]["atoms"] if x["q"]]}
            else:
                row[build] = {"crash": True, "returncode": r["returncode"]}
        c4[key] = row

    def tally(rows):
        t = {}
        for build in (DECL, CAND):
            t[build] = {
                "net_charge_differs_from_ccd": sum(1 for r in rows if not r[build].get("crash") and not r[build]["matches_ccd"]),
                "crash": sum(1 for r in rows if r[build].get("crash")),
            }
        t["builds_disagree_on_net_charge"] = sum(
            1 for r in rows if not r[DECL].get("crash") and not r[CAND].get("crash")
            and r[DECL]["net_charge"] != r[CAND]["net_charge"])
        return t

    rows108 = [r for r in c4.values() if r["evaluable_108"]]
    c4_summary = {
        "n_all": len(c4), "n_evaluable": len(rows108),
        "evaluable_108": tally(rows108), "all_115": tally(list(c4.values())),
        "reproduction_check": {
            "EV-BENCH-231_recorded": "51 of 108 differ from the CCD net charge under 3.2.1",
            "this_run_3_2_1": tally(rows108)[CAND]["net_charge_differs_from_ccd"],
        },
    }
    out["C4_summary"] = c4_summary
    Path(c4_json).write_text(json.dumps({"summary": c4_summary, "builds": out["builds"], "systems": c4}, indent=1) + "\n")
    Path(out_json).write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps({"validity": out["validity"], "S1": {k2: out["S1"][k2] for k2 in
                      ("n", "counts", "kekule_only_among_concordant", "discordant_rate", "cp95_upper",
                       "criterion_1_pass", "by_cohort")},
                      "S2_S3": out["S2_S3"], "C4": c4_summary}, indent=1))


if __name__ == "__main__":
    main()
