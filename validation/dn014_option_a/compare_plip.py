"""
DN-014 option (a), surface S4: compare the two builds' PLIP outputs against
criteria 3 and 4 as signed off (72a00a7) and amended before S4 ran (866659a).

    python compare_plip.py RESULTS_DIR CORPUS_YAML OUT_JSON

Criterion 3: identical interaction sets on all 8 C3a crystal complexes, and no
corpus `known_interactions` contact changes presence between builds.
Criterion 4 (first clause; the second has no referent): every per-contact
occupancy difference over each system's 101 frames is <= 0.02.
Crashes and no-ligand-site outcomes are counted apart, never pooled.
"""

from __future__ import annotations

import json
import sys
from collections import defaultdict
from pathlib import Path

import yaml

DECL, CAND = "dn014-bdecl", "dn014-bcand"
C3A_TO_VAL = {
    "VAL-002_3HTB_JZ4": "VAL-002", "VAL-004_1RA2_FOL": "VAL-004", "VAL-005_1CIL_ETS": "VAL-005",
    "VAL-006_1HXW_RIT": "VAL-006", "VAL-010_4EY7_E20": "VAL-010", "VAL-012_1FKB_RAP": "VAL-012",
    "VAL-013_1MRQ_STR": "VAL-013", "VAL-015_3HTB_REDO": "VAL-015",
}


def load(results_dir: Path, build: str):
    d = json.loads((results_dir / build / "plip_results.json").read_text())
    return d["build"], {r["key"]: r for r in d["results"]}


def rows(r) -> set:
    return {tuple(x) for x in r.get("interactions", [])} if r["status"] == "ok" else set()


def known_present(known: dict, r) -> bool:
    """A corpus contact 'RES123' or 'A:RES123' of a given type, present in this result."""
    res = known["residue"]
    chain, _, name = res.rpartition(":")
    resname, resnum = name[:3], int(name[3:])
    for t, ch, rn, num, _ in rows(r):
        if t == known["type"] and rn == resname and num == resnum and (not chain or ch == chain):
            return True
    return False


def main() -> None:
    results_dir, corpus_path, out_json = map(Path, sys.argv[1:4])
    ba, A = load(results_dir, DECL)
    bb, B = load(results_dir, CAND)
    corpus = yaml.safe_load(corpus_path.read_text())
    known = {s["id"]: (s.get("known_interactions") or (s.get("expected_outcomes") or {}).get("known_interactions") or [])
             for s in corpus["systems"]}

    status = {b: defaultdict(int) for b in (DECL, CAND)}
    for b, R in ((DECL, A), (CAND, B)):
        for r in R.values():
            status[b][r["status"]] += 1

    # ---- criterion 3: C3a ----
    c3a = {}
    for key in sorted(k for k in A if k.startswith("C3a/")):
        sysid = key.split("/", 1)[1]
        ra, rb = A[key], B[key]
        entry = {"status": [ra["status"], rb["status"]], "n": [len(rows(ra)), len(rows(rb))],
                 "identical": ra["status"] == rb["status"] == "ok" and rows(ra) == rows(rb),
                 "only_decl": sorted(map(list, rows(ra) - rows(rb))), "only_cand": sorted(map(list, rows(rb) - rows(ra)))}
        flips = []
        for k in known.get(C3A_TO_VAL[sysid], []):
            pa, pb = known_present(k, ra), known_present(k, rb)
            if pa != pb:
                flips.append({"contact": k, DECL: pa, CAND: pb})
            entry.setdefault("known", []).append({"contact": f"{k['residue']} {k['type']}", DECL: pa, CAND: pb})
        entry["known_flips"] = flips
        c3a[sysid] = entry
    n_ident = sum(1 for e in c3a.values() if e["identical"])
    n_flip = sum(len(e["known_flips"]) for e in c3a.values())
    crit3 = {"n": len(c3a), "identical": n_ident, "known_interaction_flips": n_flip,
             "pass": n_ident == len(c3a) and n_flip == 0}

    # ---- criterion 4: C3b occupancy ----
    per_sys = defaultdict(lambda: {"frames": 0, DECL: defaultdict(int), CAND: defaultdict(int),
                                   "frames_ok_both": 0, "frames_identical": 0, "non_ok": []})
    for key in sorted(k for k in A if k.startswith("C3b/")):
        _, sysid, frame = key.split("/")
        ra, rb = A[key], B[key]
        s = per_sys[sysid]
        s["frames"] += 1
        if ra["status"] != "ok" or rb["status"] != "ok":
            s["non_ok"].append({"frame": int(frame), DECL: ra["status"], CAND: rb["status"]})
            continue
        s["frames_ok_both"] += 1
        s["frames_identical"] += rows(ra) == rows(rb)
        for b, r in ((DECL, ra), (CAND, rb)):
            for feat in {(ch, rn, num, t) for t, ch, rn, num, _ in rows(r)}:
                s[b][feat] += 1

    c3b, worst = {}, 0.0
    for sysid, s in sorted(per_sys.items()):
        n = s["frames_ok_both"]
        feats = set(s[DECL]) | set(s[CAND])
        diffs = []
        for f in feats:
            oa, ob = s[DECL][f] / n if n else 0.0, s[CAND][f] / n if n else 0.0
            diffs.append((abs(oa - ob), f, oa, ob))
        diffs.sort(reverse=True)
        mx = diffs[0][0] if diffs else 0.0
        worst = max(worst, mx)
        c3b[sysid] = {
            "frames": s["frames"], "frames_ok_both": n, "frames_identical_sets": s["frames_identical"],
            "non_ok": s["non_ok"], "n_contacts": len(feats), "max_occupancy_diff": mx,
            "over_0.02": [{"contact": list(f), DECL: round(oa, 4), CAND: round(ob, 4)}
                          for d, f, oa, ob in diffs if d > 0.02],
        }
    crit4 = {"max_occupancy_diff": worst, "pass": worst <= 0.02 + 1e-12,
             "second_clause": "not evaluable -- corpus.yaml defines no presence threshold (amendment 866659a)"}

    out = {"builds": {DECL: ba, CAND: bb}, "status": {b: dict(v) for b, v in status.items()},
           "criterion_3": crit3, "C3a": c3a, "criterion_4": crit4, "C3b": c3b}
    out_json.write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps({"status": out["status"], "criterion_3": crit3, "criterion_4": crit4,
                      "C3b_max_diff": {k: v["max_occupancy_diff"] for k, v in c3b.items()},
                      "C3b_frames_identical": {k: f"{v['frames_identical_sets']}/{v['frames_ok_both']}" for k, v in c3b.items()},
                      "C3a": {k: [v["status"], v["n"], v["identical"]] for k, v in c3a.items()}}, indent=1))


if __name__ == "__main__":
    main()
