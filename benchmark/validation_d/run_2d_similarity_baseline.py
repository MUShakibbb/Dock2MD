#!/usr/bin/env python3
"""
run_2d_similarity_baseline.py -- POST-HOC, EXPLORATORY 2D-similarity-to-REFLIG
baseline arms (B1, B2) for Validation D. Specification: DD-359 (committed
before this script was run on any target).

B1 = D2's scoring with the interaction term replaced by 2D similarity:
     weighted_rank_sum of 0.40 * rank(Vina docking score)
                          + 0.60 * rank(ECFP4 Tanimoto to REFLIG),
     average ranks, rank 1 best, aggregate lower-is-better (as D2).
B2 = ECFP4 Tanimoto to REFLIG alone, higher is better.
ECFP4 = RDKit Morgan radius 2, 2048 bits, bit vector, no chirality.

Inputs are read-only: a Validation D ranking directory produced by
`run_validation_d.py --run-rank --analyze` (D0..D3, reference excluded,
DD-357) from the frozen tables, the campaign's `library.smi`, `labels.csv`
and `<target>_ref.sdf`. Everything is written to --out (outside the repo).

The pipeline is validated before B is read (--compare-report): D0..D3 per-target
metrics must equal a reference report of the same population exactly, and
B1's aggregate recomputed on D2's OWN similarity-rank column must reproduce
D2's `aggregate_rank_value`. Either failing exits 2 without a B result.

Provenance: the report records the reference id, the source tree `dock2md`
is imported from (commit, dirty state), script checksums, package versions,
PYTHONHASHSEED and argv (reference_exclusion.collect_provenance, DD-357).
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import sys
from pathlib import Path
from typing import Mapping, Optional

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

from reference_exclusion import (  # noqa: E402
    DEFAULT_REFERENCE_ID, DEFAULT_REPO_ROOT, ReferenceExclusionError,
    assert_reference_excluded, collect_provenance, resolve_reference,
)

W_DOCK = 0.40
W_SIM = 0.60
FP_RADIUS = 2
FP_BITS = 2048
CONTRASTS = [("D0", "B1"), ("D0", "B2"), ("B1", "D2"), ("B2", "D2"), ("D0", "D2")]
PERMUTATION_SEEDS = {"D0_B1": 20261011, "D0_B2": 20261012,
                     "B1_D2": 20261013, "B2_D2": 20261014, "D0_D2": 20260828}
ALPHA = 0.025            # Validation D Bonferroni alpha, per contrast
ALPHA_STRICT = 0.05 / 4  # family of the four new contrasts
D_ARMS = ("D0", "D1", "D2", "D3")
SIM_ARMS = ("B1", "B2")


# --------------------------------------------------------------------------
# Pure logic (unit tested on a synthetic fixture)
# --------------------------------------------------------------------------

def average_ranks(values: Mapping[str, float], *, higher_is_better: bool) -> dict[str, float]:
    """Average (fractional) ranks, rank 1 best; positions 1,2,2,4 -> 1,2.5,2.5,4.
    The same convention as dock2md.ranking._fractional_ranks_of."""
    sign = -1.0 if higher_is_better else 1.0
    scored = sorted(((i, sign * v) for i, v in values.items()), key=lambda kv: kv[1])
    ranks: dict[str, float] = {}
    i, n = 0, len(scored)
    while i < n:
        j = i
        while j + 1 < n and scored[j + 1][1] == scored[i][1]:
            j += 1
        avg = (i + 1 + j + 1) / 2.0
        for k in range(i, j + 1):
            ranks[scored[k][0]] = avg
        i = j + 1
    return ranks


def weighted_rank_aggregate(dock: Mapping[str, float], sim: Mapping[str, float],
                            w_dock: float = W_DOCK, w_sim: float = W_SIM) -> dict[str, float]:
    """B1's score. `dock`: lower is better. `sim`: higher is better. A compound
    missing from one of them is ranked on the other only, as in
    dock2md.ranking._rank_aggregate (normalised by the weights available)."""
    rd = average_ranks(dock, higher_is_better=False)
    rs = average_ranks(sim, higher_is_better=True)
    out: dict[str, float] = {}
    for cid in set(rd) | set(rs):
        num, den = 0.0, 0.0
        if cid in rd:
            num += w_dock * rd[cid]
            den += w_dock
        if cid in rs:
            num += w_sim * rs[cid]
            den += w_sim
        if den > 0:
            out[cid] = num / den
    return out


def ecfp4(mol):
    from rdkit.Chem import rdFingerprintGenerator
    return rdFingerprintGenerator.GetMorganGenerator(
        radius=FP_RADIUS, fpSize=FP_BITS).GetFingerprint(mol)


def tanimoto_to_query(query_mol, library_smiles: Mapping[str, str]) -> tuple[dict[str, float], list[str]]:
    """{id: Tanimoto(ECFP4(id), ECFP4(query))} and the ids whose SMILES failed to parse."""
    from rdkit import Chem, DataStructs, RDLogger
    RDLogger.DisableLog("rdApp.*")
    q = ecfp4(query_mol)
    sims: dict[str, float] = {}
    bad: list[str] = []
    for cid, smi in library_smiles.items():
        m = Chem.MolFromSmiles(smi)
        if m is None:
            bad.append(cid)
            continue
        sims[cid] = float(DataStructs.TanimotoSimilarity(q, ecfp4(m)))
    return sims, bad


def read_library_smi(path: Path) -> dict[str, str]:
    out: dict[str, str] = {}
    for line in Path(path).read_text().splitlines():
        parts = line.split()
        if len(parts) >= 2:
            out[parts[1]] = parts[0]
    return out


def read_reference_mol(sdf: Path):
    from rdkit import Chem
    m = Chem.MolFromMolFile(str(sdf), removeHs=True)
    if m is None:
        raise ReferenceExclusionError(f"{sdf}: reference ligand did not parse")
    return m


def read_columns(path: Path, cols: list[str]) -> dict[str, dict[str, str]]:
    with Path(path).open(newline="", encoding="utf-8") as fh:
        return {r["compound_id"]: {c: r[c] for c in cols} for r in csv.DictReader(fh)}


# --------------------------------------------------------------------------
# Per-target inputs
# --------------------------------------------------------------------------

def build_inputs(vd, target: str, campaign_root: Path, ranking_dir: Path, reference_id: str):
    """TargetInputs with D0..D3 (as run_validation_d) plus B1, B2, and the
    per-target audit block."""
    ee = vd.ee
    ti = vd.build_target_inputs(target, campaign_root, ranking_dir, reference_id)
    d2 = read_columns(ranking_dir / f"{target}_D2_final_ranking.csv",
                      ["docking_score", "fingerprint_similarity", "fingerprint_similarity_rank",
                       "aggregate_rank_value"])
    d0 = read_columns(ranking_dir / f"{target}_D0_final_ranking.csv", ["docking_score"])
    dock = {c: float(r["docking_score"]) for c, r in d2.items() if r["docking_score"] != ""}
    if any(abs(dock[c] - float(d0[c]["docking_score"])) > 0 for c in dock if c in d0):
        raise ReferenceExclusionError(f"{target}: D0 and D2 disagree on a docking score")
    if set(dock) != set(d0):
        raise ReferenceExclusionError(f"{target}: D0 and D2 rank different compound sets")

    tdir = campaign_root / target
    library = read_library_smi(tdir / "library.smi")
    population = {c: library[c] for c in dock if c in library}
    missing_smiles = sorted(set(dock) - set(population))
    ref_mol = read_reference_mol(tdir / f"{target}_ref.sdf")
    sims, bad = tanimoto_to_query(ref_mol, population)
    ref_lib_sim = None
    if reference_id in population:
        ref_lib_sim = sims.get(reference_id)

    # B arms are defined on compounds with BOTH a docking score and a parsable structure
    dock_b = {c: v for c, v in dock.items() if c in sims}
    b1 = weighted_rank_aggregate(dock_b, sims)
    b2 = dict(sims)

    # Pipeline self-check: B1's aggregate on D2's OWN similarity column must
    # reproduce D2's aggregate_rank_value exactly (and its rank column).
    d2_sim = {c: float(r["fingerprint_similarity"]) for c, r in d2.items()
              if r["fingerprint_similarity"] != ""}
    d2_rank_check = average_ranks(d2_sim, higher_is_better=True)
    rank_mismatch = [c for c, r in d2.items()
                     if r["fingerprint_similarity_rank"] != ""
                     and d2_rank_check.get(c) != float(r["fingerprint_similarity_rank"])]
    d2_agg = weighted_rank_aggregate(dock, d2_sim)
    agg_mismatch = [c for c, r in d2.items()
                    if r["aggregate_rank_value"] != ""
                    and d2_agg.get(c) != float(r["aggregate_rank_value"])]

    ti.arm_scores["B1"] = b1
    ti.arm_scores["B2"] = b2
    ti.lower_is_better_arms = tuple(ti.lower_is_better_arms) + ("B1",)  # B2: higher is better
    audit = {
        "n_ranked_in_D2": len(dock), "n_with_smiles": len(population),
        "ids_without_smiles": missing_smiles, "ids_unparsable": bad,
        "n_B_scored": len(b2), "reference_id": reference_id,
        "reference_sdf": str(tdir / f"{target}_ref.sdf"),
        "reference_library_smiles_tanimoto": ref_lib_sim,
        "selfcheck_D2_similarity_rank_mismatches": len(rank_mismatch),
        "selfcheck_D2_aggregate_mismatches": len(agg_mismatch),
    }
    return ti, audit


# --------------------------------------------------------------------------
# Analysis
# --------------------------------------------------------------------------

def run(vd, targets, campaign_root, ranking_dir, reference_id, n_perms, contrasts=CONTRASTS):
    ee = vd.ee
    inputs, audits = [], {}
    for t in targets:
        ti, audit = build_inputs(vd, t, campaign_root, ranking_dir, reference_id)
        inputs.append(ti)
        audits[t] = audit
    bad = {t: a for t, a in audits.items()
           if a["selfcheck_D2_similarity_rank_mismatches"] or a["selfcheck_D2_aggregate_mismatches"]}
    if bad:
        raise ReferenceExclusionError(
            f"pipeline self-check failed (B1 recomputation does not reproduce D2): {bad}")
    per_target = []
    for ti in inputs:
        res = ee.evaluate_target(ti)
        assert_reference_excluded(ti.target_id, ti.reference_id, ti.labels, ti.arm_scores,
                                  ee.evaluable_set(ti), res)
        per_target.append(res)
    included = [pt for pt in per_target if pt["gate_passed"]]
    inc_ids = {pt["target_id"] for pt in included}

    report = {"n_targets_total": len(per_target), "n_targets_included": len(included),
              "per_target": per_target, "audit": audits, "contrasts": {}, "permutation": {},
              "bonferroni": {}}
    p_final = {}
    for a, b in contrasts:
        key = f"{a}_{b}"
        report["contrasts"][f"{key}_bedroc"] = ee.contrast(included, a, b, "bedroc_alpha20")
        report["contrasts"][f"{key}_bedroc_optimistic"] = ee.contrast(
            included, a, b, "bedroc_alpha20", tie_policy="optimistic")
        orders, labels = {}, {}
        for ti in inputs:
            if ti.target_id not in inc_ids:
                continue
            ev = ee.evaluable_set(ti)
            orders[ti.target_id] = (
                vd.rank_order_for_arm(ti.arm_scores[a], ev, a in ti.lower_is_better_arms),
                vd.rank_order_for_arm(ti.arm_scores[b], ev, b in ti.lower_is_better_arms))
            labels[ti.target_id] = {i: ti.labels[i] for i in ev}
        perm = vd.permutation_test_contrast(orders, labels, n_perms=n_perms,
                                            seed=PERMUTATION_SEEDS[key])
        report["permutation"][key] = perm
        w = report["contrasts"][f"{key}_bedroc"]["wilcoxon"]
        w = w["p_value"] if w else None
        p_final[key] = None if (w is None or perm["p_value"] is None) else max(w, perm["p_value"])
    for key, p in p_final.items():
        report["bonferroni"][key] = {
            "p": p, "alpha": ALPHA, "alpha_strict_family_of_4": ALPHA_STRICT,
            "clears_alpha": (p is not None and p < ALPHA),
            "clears_strict": (p is not None and p < ALPHA_STRICT)}
    return report


def compare_with_reference_report(report: dict, ref_path: Path) -> dict:
    """Exact equality of D0..D3 per-target stored metrics and the D2_D0
    Wilcoxon against a reference report (variant A)."""
    ref = json.loads(Path(ref_path).read_text())
    rt = {t["target_id"]: t for t in ref["per_target"]}
    mismatches, n = [], 0
    for t in report["per_target"]:
        r = rt.get(t["target_id"])
        if r is None:
            mismatches.append((t["target_id"], "missing in reference"))
            continue
        for k in ("n_evaluable", "n_actives", "gate_passed"):
            n += 1
            if t[k] != r[k]:
                mismatches.append((t["target_id"], k, t[k], r[k]))
        for arm in D_ARMS:
            if not t["gate_passed"]:
                continue
            n += 1
            if t["arms"][arm]["metrics"] != r["arms"][arm]["metrics"]:
                mismatches.append((t["target_id"], arm, "metrics differ"))
    w_new = report["contrasts"]["D0_D2_bedroc"]["wilcoxon"]
    w_ref = ref["contrasts"]["D0_D2_bedroc"]["wilcoxon"]
    if (w_new["statistic"], w_new["p_value"]) != (w_ref["statistic"], w_ref["p_value"]):
        mismatches.append(("pooled", "D0_D2 wilcoxon", w_new, w_ref))
    return {"reference_report": str(ref_path), "n_fields_compared": n,
            "n_mismatches": len(mismatches), "mismatches": mismatches[:20],
            "D0_D2_wilcoxon": w_new}


def main(argv=None) -> int:
    import importlib
    p = argparse.ArgumentParser(description="Post-hoc exploratory 2D-similarity baseline (DD-359).")
    p.add_argument("--campaign-root", type=Path, required=True,
                   help="Symlink-only mirror root of the frozen DEKOIS campaign (read only).")
    p.add_argument("--ranking-dir", type=Path, required=True,
                   help="Validation D D0..D3 rankings (run_validation_d.py --run-rank output).")
    p.add_argument("--out", type=Path, required=True, help="NEW output directory (outside the repo).")
    p.add_argument("--compare-report", type=Path, required=True,
                   help="Reference validation_d_report.json to reproduce D0..D3 against.")
    p.add_argument("--targets", nargs="+", default=None)
    p.add_argument("--reference-id", default=DEFAULT_REFERENCE_ID)
    p.add_argument("--repo-root", type=Path, default=DEFAULT_REPO_ROOT)
    p.add_argument("--n-perms", type=int, default=10_000)
    p.add_argument("--validate-only", action="store_true",
                   help="Check that D0..D3 reproduce --compare-report and that B1's recomputation "
                        "reproduces D2, computing only the D0-D2 contrast and no B contrast.")
    args = p.parse_args(argv)

    vd = importlib.import_module("run_validation_d")
    campaign_root = args.campaign_root.resolve()
    if args.targets is None:
        args.targets = json.loads((campaign_root / "EXPANDED_CANDIDATE_POOL.json").read_text())["full_screen_pool"]
    if args.out.exists() and any(args.out.iterdir()):
        print(f"REFUSED: --out {args.out} exists and is not empty", file=sys.stderr)
        return 2
    args.out.mkdir(parents=True, exist_ok=True)
    try:
        report = run(vd, args.targets, campaign_root, args.ranking_dir.resolve(),
                     args.reference_id, 1 if args.validate_only else args.n_perms,
                     [("D0", "D2")] if args.validate_only else CONTRASTS)
    except ReferenceExclusionError as exc:
        print(f"REFUSED: {exc}", file=sys.stderr)
        return 2
    cmp = compare_with_reference_report(report, args.compare_report)
    report["validation_against_reference_report"] = cmp
    report["provenance"] = collect_provenance(
        reference_id=args.reference_id, repo_root=args.repo_root,
        scripts=[Path(__file__).resolve(), HERE / "run_validation_d.py",
                 HERE / "evaluate_enrichment_reference.py", HERE / "reference_exclusion.py"],
        argv=sys.argv if argv is None else list(argv))
    report["provenance"]["PYTHONHASHSEED"] = os.environ.get("PYTHONHASHSEED")
    report["provenance"]["label"] = "POST-HOC, EXPLORATORY (DD-359)"
    if args.validate_only:
        print(f"VALIDATION ONLY: {cmp['n_fields_compared']} fields compared, "
              f"{cmp['n_mismatches']} mismatches {cmp['mismatches']}; D0_D2 Wilcoxon "
              f"{cmp['D0_D2_wilcoxon']['statistic']} p={cmp['D0_D2_wilcoxon']['p_value']:.6f}; "
              f"B1 self-check mismatches (D2 rank / aggregate): "
              f"{sum(a['selfcheck_D2_similarity_rank_mismatches'] for a in report['audit'].values())} / "
              f"{sum(a['selfcheck_D2_aggregate_mismatches'] for a in report['audit'].values())}")
        return 2 if cmp["n_mismatches"] else 0
    out = args.out / "baseline_2d_report.json"
    out.write_text(json.dumps(report, indent=2, default=str))
    print(f"Report: {out}")
    if cmp["n_mismatches"]:
        print(f"REFUSED: D0..D3 do not reproduce {args.compare_report}: {cmp['mismatches']}",
              file=sys.stderr)
        return 2
    print(f"Validation: {cmp['n_fields_compared']} fields equal to the reference report; "
          f"D0_D2 Wilcoxon {cmp['D0_D2_wilcoxon']['statistic']} p={cmp['D0_D2_wilcoxon']['p_value']:.6f}")
    for k, b in report["bonferroni"].items():
        c = report["contrasts"][f"{k}_bedroc"]
        bs = c["bootstrap"]
        print(f"  {k}: median {bs['median']:+.4f} CI [{bs['ci95_low']:+.4f}, {bs['ci95_high']:+.4f}] "
              f"W p={c['wilcoxon']['p_value']:.4f} perm p={report['permutation'][k]['p_value']:.4f}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
