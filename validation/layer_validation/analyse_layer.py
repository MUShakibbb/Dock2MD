"""Analysis for docs/validation/LAYER_VALIDATION_PROTOCOL_2026-11-13.md (as amended 2026-11-13; descriptive).

Usage: python analyse_layer.py --out-dir <study dir> --md <markdown>
"""
from __future__ import annotations

import argparse
import csv
import json
import statistics
from collections import Counter
from pathlib import Path

import common as c

TOL_BOX = 1e-6
ARM_A = c.DATA / "runs" / "A" / "seed101"


def load_pass(root, pas):
    out = {}
    for f in sorted((root / "A" / pas).glob("*/result.json")):
        r = json.loads(f.read_text())
        out[r["sid"]] = r
    return out


def upper95_zero(n):
    return 1 - 0.05 ** (1 / n) if n else float("nan")


def ok(r):
    return r is not None and r["cls"] == "succeeded"


def part_A(root, L):
    p1, p2, p3 = (load_pass(root, k) for k in ("p1", "p2", "p3"))
    sids = sorted(p1)
    L += ["", "## Part A: reproducibility of `run` (same seed, two passes; the thread count is the engine's default, not settable from `run`, issue #583)", ""]
    L.append(f"Systems: {len(sids)}. Pass 1 outcomes: {dict(Counter(p1[s]['cls'] for s in sids))}. Pass 2 outcomes: {dict(Counter(p2[s]['cls'] for s in sids if s in p2))}.")
    nonok = [(s, p1[s]["cls"], p1[s].get("exc_class", ""), p1[s].get("reason", "")[:140]) for s in sids if not ok(p1[s])]
    if nonok:
        L.append("Not succeeded in pass 1, by exception class: " + str(dict(Counter(x[2] or x[1] for x in nonok))) + ". Itemised: "
                 + "; ".join(f"{s} [{k}/{e}] {r}" for s, k, e, r in nonok))
    missing_p2 = [s for s in sids if s not in p2]
    if missing_p2:
        L.append(f"Systems missing from pass 2 (itemised, not dropped silently): {missing_p2}")
    both = [s for s in sids if s in p2 and ok(p1[s]) and ok(p2[s])]
    mism_cls = [s for s in sids if s in p2 and p1[s]["cls"] != p2[s]["cls"]]

    def eq(key):
        return [s for s in both if p1[s].get(key) is not None and p1[s].get(key) == p2[s].get(key)]

    pose_eq, score_eq, int_eq, rows_eq = eq("pose_md5"), eq("scores"), eq("interactions_md5"), eq("interactions_rows_md5")
    n = len(both)
    L += ["", "| Check (pass 1 against pass 2; a missing output never counts as identical) | Identical |", "|---|---|",
          f"| raw docking output file (md5) | {c.frac(len(pose_eq), n)} |",
          f"| all pose scores | {c.frac(len(score_eq), n)} |",
          f"| interactions.csv (md5) | {c.frac(len(int_eq), n)} |",
          f"| interactions.csv (same rows, any order) | {c.frac(len(rows_eq), n)} |", "",
          f"Systems whose outcome class differed between the passes: {len(mism_cls)} {mism_cls}.",
          (f"With 0 docking-output differences in {n} systems, the one-sided 95 % upper bound on a difference rate (one repeat per system, this machine, the engine's default thread count) is {100 * upper95_zero(n):.1f} %."
           if len(pose_eq) == n and n else f"Docking output differed in {n - len(pose_eq)} of {n} systems: {sorted(set(both) - set(pose_eq))}.")]
    # A2 cross-path
    L += ["", "### A2: `run` against `validate-docking` (EV-BENCH-300 arm A, seed 101; arm A used 6 threads, `run` the default), same input and settings", ""]
    eq_score = eq_rmsd = tot = 0
    diffs, disagree = [], []
    for s in sids:
        ar = ARM_A / s / "result.json"
        arm_cls = json.loads(ar.read_text())["cls"] if ar.exists() else "missing"
        if arm_cls != p1[s]["cls"]:
            disagree.append((s, f"validate-docking {arm_cls}", f"run {p1[s]['cls']}"))
    for s in both:
        rep = ARM_A / s / "out" / "validation_report.json"
        if not rep.exists() or "rmsds" not in p1[s]:
            continue
        j = json.loads(rep.read_text())
        tot += 1
        d_s = abs(j["top_scored_score"] - p1[s]["scores"][0])
        d_r = abs(j["top_scored_rmsd"] - p1[s]["rmsds"][0])
        eq_score += d_s <= 1e-3
        eq_rmsd += d_r <= 1e-3
        if d_s > 1e-3 or d_r > 1e-3:
            diffs.append((s, round(d_s, 4), round(d_r, 4)))
    L.append(f"Where both paths succeeded: top-pose score equal (within 0.001) {c.frac(eq_score, tot)}; top-pose RMSD equal (within 0.001 A; the RMSD here is recomputed by the driver with spyrmsd, the tool's own value is in the arm A report) {c.frac(eq_rmsd, tot)}. "
             + (f"Differing: {diffs}." if diffs else "No differences."))
    L.append(f"Systems on which the two paths disagree in outcome class (candidate defect, issue #582): {disagree if disagree else 'none'}.")
    # A3 seed noise
    L += ["", "### A3: seed change inside `run` (pass 3, seed 202, against pass 1), descriptive", ""]
    pair = [s for s in both if s in p3 and ok(p3[s]) and "rmsds" in p1[s] and "rmsds" in p3[s]]
    flips = [s for s in pair if (p1[s]["rmsds"][0] <= 2.0) != (p3[s]["rmsds"][0] <= 2.0)]
    top_diff = [s for s in pair if p1[s]["scores"][0] != p3[s]["scores"][0]]
    L.append(f"Of {len(pair)} systems that ran in both: top-pose outcome (within 2 A) changed in {len(flips)} {flips}; top score differed in {len(top_diff)}. "
             f"Top-pose success: seed 101 {c.frac(sum(1 for s in pair if p1[s]['rmsds'][0] <= 2.0), len(pair))}, seed 202 {c.frac(sum(1 for s in pair if p3[s]['rmsds'][0] <= 2.0), len(pair))}.")
    for name, pas in (("pass 2", p2), ("pass 3", p3)):
        bad = [(s, r["cls"], r.get("exc_class", ""), r.get("reason", "")[:220]) for s, r in sorted(pas.items()) if not ok(r)]
        if bad:
            L.append(f"Not succeeded in {name} (itemised, by exception class): " + "; ".join(f"{s} [{k}/{e}] {why}" for s, k, e, why in bad))


def diff_csv(a: Path, b: Path):
    try:
        ra, rb = list(csv.DictReader(open(a))), list(csv.DictReader(open(b)))
    except OSError as exc:
        return f"missing file ({exc.filename})", None
    if len(ra) != len(rb):
        return f"row count {len(ra)} vs {len(rb)}", None
    cols = set()
    for x, y in zip(ra, rb):
        for k in x:
            if x[k] != y.get(k):
                cols.add(k)
    return "", sorted(cols)


def compare_dirs(U: Path, d: Path):
    out = []
    for f in ("interactions.csv", "interactions.summary.csv", "final_ranking.csv"):
        msg, cols = diff_csv(U / f, d / f)
        out.append("identical" if (not msg and cols == []) else (msg or f"differs in {cols}"))
    pu = {p.name: c.md5(p) for p in sorted((U / "poses").glob("*"))}
    pk = {p.name: c.md5(p) for p in sorted((d / "poses").glob("*"))}
    out.append("identical" if (pu and pu == pk) else f"differs or empty ({len(set(pu.items()) ^ set(pk.items()))} files)")
    return out


def recompute_ranking(path: Path):
    from scipy.stats import rankdata
    rows = list(csv.DictReader(open(path)))
    spec = {"docking_score": (0.5, False), "docking_score_per_heavy_atom": (0.2, False), "fingerprint_similarity": (0.3, True)}
    ranks = {}
    for m, (w, higher_better) in spec.items():
        vals = [float(r[m]) for r in rows]
        ranks[m] = list(rankdata([-v for v in vals] if higher_better else vals, method="average"))
    agg = [sum(spec[m][0] * ranks[m][i] for m in spec) / sum(w for w, _ in spec.values()) for i in range(len(rows))]
    order = sorted(range(len(rows)), key=lambda i: (agg[i], rows[i]["compound_id"]))
    expected_final = {rows[i]["compound_id"]: k + 1 for k, i in enumerate(order)}
    bad_rank = bad_agg = bad_final = bad_ph = 0
    for i, r in enumerate(rows):
        for m in spec:
            if abs(float(r[m + "_rank"]) - ranks[m][i]) > 1e-9:
                bad_rank += 1
        if abs(float(r["aggregate_rank_value"]) - agg[i]) > 1e-9:
            bad_agg += 1
        if int(r["final_rank"]) != expected_final[r["compound_id"]]:
            bad_final += 1
        if abs(float(r["docking_score"]) / float(r["heavy_atom_count"]) - float(r["docking_score_per_heavy_atom"])) > 1e-9:
            bad_ph += 1
    return len(rows), bad_rank, bad_agg, bad_final, bad_ph


def part_B(root, L):
    L += ["", "## Part B: interrupt and resume", ""]
    rec_f = root / "B" / "record.json"
    if not rec_f.exists():
        L.append("not run")
        return
    rec = json.loads(rec_f.read_text())
    n_lib = len(rec["library"])
    L.append(f"Receptor {rec['receptor']}; library of {n_lib} ligands ({', '.join(rec['library'])}); one worker; Vina's default thread count (all cores).")
    U = root / "B" / "U" / "out"
    L += ["", "| Run | Interruption | Resume outcome | interactions.csv | summary | final_ranking | pose files |", "|---|---|---|---|---|---|---|"]
    u2 = root / "B" / "U2" / "out"
    if u2.exists():
        L.append("| U2 (second uninterrupted run) | none | succeeded | " + " | ".join(compare_dirs(U, u2)) + " |")
    for tag, k in (("K3", 3), ("K6", 6), ("K9", 9), ("T25", None), ("T50", None), ("T75", None)):
        d = root / "B" / tag
        if not (d / "result.json").exists():
            L.append(f"| {tag} | not run | | | | | |")
            continue
        r = json.loads((d / "result.json").read_text())
        kill = r["kill"]
        real = kill["killed"] and not kill["manifest_present_after_kill"] and kill["rows_at_kill"] < n_lib and (k is None or kill["rows_at_kill"] >= k)
        desc = f"killed with {kill['rows_at_kill']} summary rows" + (f" (target {k})" if k else f" at {kill.get('seconds')} s") + (" - real" if real else " - NOT a valid interruption")
        L.append(f"| {tag} | {desc} | {r['cls']} | " + " | ".join(compare_dirs(U, d / "out")) + " |")
    x = root / "B" / "X" / "result.json"
    if x.exists():
        r = json.loads(x.read_text())
        named = "does not match" in r.get("reason", "")
        L += ["", f"Negative control (resume after killing at 3 rows, with another seed): outcome `{r['cls']}` ({r.get('exc_class', '')}); names the configuration mismatch: {'yes' if named else 'NO'}; reason: {r.get('reason', '')[:300]}"]
    try:
        n, br, ba, bf, bph = recompute_ranking(U / "final_ranking.csv")
        L += ["", f"### D3: ranking arithmetic recomputed from the raw columns of the uninterrupted run ({n} compounds)",
              f"Rank columns differing from an independent recomputation (average ranks, direction-corrected): {br}; aggregate values differing: {ba}; final ranks differing (ties by compound id): {bf}; docking_score_per_heavy_atom differing from score / heavy atoms: {bph}."]
    except (OSError, KeyError, ValueError) as exc:
        L.append(f"D3 could not be computed: {type(exc).__name__}: {exc}")


def pose_atoms(pdbqt: Path):
    models, cur = [], []
    for ln in pdbqt.read_text().splitlines():
        if ln.startswith(("ATOM", "HETATM")):
            cur.append((float(ln[30:38]), float(ln[38:46]), float(ln[46:54])))
        elif ln.startswith("ENDMDL"):
            models.append(cur)
            cur = []
    if cur:
        models.append(cur)
    return models


def part_C(root, L):
    L += ["", "## Part C: search-box provenance in the four modes", ""]
    sj = root / "C" / "systems.json"
    if not sj.exists():
        L.append("not run")
        return
    sids = json.loads(sj.read_text())
    worst, table, bad, meta_bad, inside = {}, [], [], [], {}
    for s in sids:
        for m in ("center", "ligand", "receptor", "residues"):
            f = root / "C" / s / m / "result.json"
            if not f.exists():
                continue
            r = json.loads(f.read_text())
            if r["cls"] != "succeeded":
                bad.append((s, m, r["cls"], r.get("exc_class", ""), r.get("reason", "")[:120]))
                continue
            d = max([abs(a - b) for a, b in zip(r["reported_center"], r["expected_center"])] + [abs(a - b) for a, b in zip(r["reported_size"], r["expected_size"])])
            worst.setdefault(m, []).append((d, s))
            table.append((s, m, r["reported_size"], r.get("rmsd_top")))
            if m != "center":
                if r.get("provenance_atom_count") != r.get("expected_atoms"):
                    meta_bad.append((s, m, "atom_count", r.get("provenance_atom_count"), r.get("expected_atoms")))
                if r.get("provenance_padding") != 4.0:
                    meta_bad.append((s, m, "padding", r.get("provenance_padding"), 4.0))
            want = {"center": "explicit", "ligand": "reference_ligand", "receptor": "reference_ligand", "residues": "binding_site_residues"}[m]
            if r.get("provenance_mode") != want:
                meta_bad.append((s, m, "mode", r.get("provenance_mode"), want))
            # poses reach the engine's box: every pose's centroid lies inside the reported box
            try:
                poses = sorted((root / "C" / s / m / "out" / "poses").glob("*_out.pdbqt"))[0]
                ctr, size = r["reported_center"], r["reported_size"]
                ok_n = tot_n = 0
                for atoms in pose_atoms(poses):
                    cen = [sum(a[i] for a in atoms) / len(atoms) for i in range(3)]
                    tot_n += 1
                    ok_n += all(abs(cen[i] - ctr[i]) <= size[i] / 2 for i in range(3))
                inside.setdefault(m, []).append((ok_n, tot_n))
            except (IndexError, OSError):
                inside.setdefault(m, []).append((0, 0))
    L += ["| Mode | Systems | Largest absolute difference, reported against recomputed box (A) | Within 1e-6 A |", "|---|---|---|---|"]
    for m in ("center", "ligand", "receptor", "residues"):
        v = worst.get(m, [])
        if v:
            L.append(f"| {m} | {len(v)} | {max(v)[0]:.2e} ({max(v)[1]}) | {c.frac(sum(1 for d, _ in v if d <= TOL_BOX), len(v))} |")
    L.append("")
    L.append("Provenance record (mode, atom count, padding) differing from what was configured: " + (str(meta_bad) if meta_bad else "none."))
    L.append("Pose centroids inside the reported box (the box reaches the engine): " + "; ".join(f"{m}: {sum(a for a, _ in v)}/{sum(b for _, b in v)} poses" for m, v in inside.items()) + ".")
    if bad:
        L += ["", "Not succeeded (itemised): " + "; ".join(f"{s}/{m}: {k} [{e}] {rs}" for s, m, k, e, rs in bad)]
    L += ["", "Descriptive: top-pose success (within 2 A) and median box volume by mode (no pass/fail on pose success):", "", "| Mode | Top pose within 2 A | Median box volume (A^3) |", "|---|---|---|"]
    for m in ("center", "ligand", "receptor", "residues"):
        t = [(sz, rm) for s, mm, sz, rm in table if mm == m and rm is not None]
        if t:
            L.append(f"| {m} | {c.frac(sum(1 for _, rm in t if rm <= 2.0), len(t))} | {statistics.median(a * b * cc for (a, b, cc), _ in t):.0f} |")


def auc(pos, neg):
    if not pos or not neg:
        return None
    s = 0.0
    for p in pos:
        for q in neg:
            s += 1.0 if p > q else (0.5 if p == q else 0.0)
    return s / (len(pos) * len(neg))


def part_D(root, L):
    L += ["", "## Part D1: interaction similarity to the crystal ligand against the Vina score, pose by pose (descriptive)", ""]
    rows, notrun = [], []
    for f in sorted((root / "D").glob("*/result.json")):
        r = json.loads(f.read_text())
        if r["cls"] != "succeeded":
            notrun.append((r["sid"], r["cls"], r.get("exc_class", ""), r.get("reason", "")[:100]))
            continue
        rows.append(r)
    both_cls, headroom, missing_sim = [], [], []
    top_ok_vina = top_ok_sim = ceil = 0
    pooled_sim = pooled_sc = pooled_n = 0.0
    for r in rows:
        sc, rm = r["scores"], r["rmsds"]
        miss = [i + 1 for i in range(len(sc)) if str(i + 1) not in r["sim"]]
        if miss:
            missing_sim.append((r["sid"], miss))
        sim = [r["sim"].get(str(i + 1), 0.0) for i in range(len(sc))]
        near = [i for i, v in enumerate(rm) if v <= 2.0]
        wrong = [i for i, v in enumerate(rm) if v > 4.0]
        if near and wrong:
            a_sim = auc([sim[i] for i in near], [sim[i] for i in wrong])
            a_sc = auc([-sc[i] for i in near], [-sc[i] for i in wrong])
            both_cls.append((r["sid"], a_sim, a_sc))
            npairs = len(near) * len(wrong)
            pooled_sim += a_sim * npairs
            pooled_sc += a_sc * npairs
            pooled_n += npairs
        vina_pick = min(range(len(sc)), key=lambda i: (sc[i], i))
        sim_pick = max(range(len(sc)), key=lambda i: (sim[i], -sc[i], -i))
        top_ok_vina += rm[vina_pick] <= 2.0
        top_ok_sim += rm[sim_pick] <= 2.0
        ceil += bool(near)
        if rm[vina_pick] > 2.0 and near:
            headroom.append(r["sid"])
    L.append(f"Systems with poses: {len(rows)}; not run (itemised, by exception class): {notrun}. Poses missing from the comparison (treated as similarity 0, itemised): {missing_sim if missing_sim else 'none'}.")
    L.append(f"Systems with both near-native (at most 2 A) and wrong (above 4 A) poses: {len(both_cls)}.")
    if both_cls:
        eligible = [(s, a, b) for s, a, b in both_cls if b < 1.0]
        L += ["", "The score separates near-native from wrong poses perfectly (AUC 1.0) in "
              f"{len(both_cls) - len(eligible)} of {len(both_cls)} systems, where the similarity cannot do better; so the comparison is made where the score AUC is below 1:", "",
              "| System | Similarity AUC | Score AUC | Difference |", "|---|---|---|---|"]
        for s, a, b in eligible:
            L.append(f"| {s} | {a:.2f} | {b:.2f} | {a - b:+.2f} |")
        if eligible:
            diffs = [a - b for _, a, b in eligible]
            L += ["", f"In {sum(1 for d in diffs if d > 0)} of {len(eligible)} systems the similarity AUC is higher, in {sum(1 for d in diffs if d < 0)} lower, in {sum(1 for d in diffs if d == 0)} equal; median difference {statistics.median(diffs):+.2f}. Pooled over all near-native/wrong pose pairs of all {len(both_cls)} systems: similarity {pooled_sim / pooled_n:.3f}, score {pooled_sc / pooled_n:.3f}. No threshold is used and no test is made; the reference is the crystal ligand's own pattern, an upper bound, and the reference's hydrogens (RDKit) differ from the poses' hydrogens (Vina)."]
    L += ["", f"Selecting one pose per system: top Vina score within 2 A in {c.frac(top_ok_vina, len(rows))}; highest similarity (ties: better score) in {c.frac(top_ok_sim, len(rows))}; "
              f"any pose within 2 A (ceiling) in {c.frac(ceil, len(rows))}; headroom (top-scored pose wrong, a near-native pose exists): {len(headroom)} {headroom}. No significance test (too few systems can change)."]


def part_E(root, L):
    L += ["", "## Part E: engine contract on three systems", ""]
    rows = [json.loads(f.read_text()) for f in sorted((root / "E").glob("*/*/result.json"))]
    if not rows:
        L.append("not run")
        return
    L += ["| System | Engine | Outcome | Verdict | Top-pose RMSD (A) | Top-scored pose = best score by the engine's direction (as parsed by the tool's own report) |", "|---|---|---|---|---|---|"]
    for r in rows:
        chk = ""
        if r["cls"] == "succeeded" and r.get("poses"):
            sc = [p["score"] for p in r["poses"] if p.get("score") is not None]
            best = max(sc) if r["engine"] == "gnina" else min(sc)
            chk = "yes" if abs(r["top_scored_score"] - best) < 1e-9 else "NO"
        L.append(f"| {r['sid']} | {r['engine']} | {r['cls']} | {r.get('status', r.get('reason', ''))} | {('%.2f' % r['top_scored_rmsd']) if r.get('top_scored_rmsd') is not None else ''} | {chk} |")
    L += ["", "Limit: the check compares the report with itself for the engines whose scores come from one parse, so it can fail only through a direction error; it is a contract check, not an independent score reading."]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--md", required=True)
    a = ap.parse_args()
    root = Path(a.out_dir)
    L = ["# Layer validation: results (generated by analyse_layer.py)"]
    part_A(root, L)
    part_B(root, L)
    part_C(root, L)
    part_D(root, L)
    part_E(root, L)
    Path(a.md).write_text("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
