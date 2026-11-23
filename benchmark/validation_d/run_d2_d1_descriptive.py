#!/usr/bin/env python3
"""
run_d2_d1_descriptive.py -- POST-HOC / DESCRIPTIVE ONLY.

D2-vs-D1 was never pre-registered (DD-197 pre-registered D0-D2 and D1-D3
only; DD-198/D4 pre-registered D1-D4 only). This script computes real
per-target BEDROC/EF/ROC-AUC for D2 and D1 from the existing, frozen
final_ranking.csv files ALREADY on disk -- no reranking, no new `dock2md
rank` invocation, no modification of any input. Reuses DD-197's own
evaluate_enrichment_reference.py functions verbatim (evaluable_set,
apply_target_gates via evaluate_target, tie_diagnostics, compute_metrics)
so the numbers are computed by the identical code path DD-197's own
D0-D2/D1-D3 contrasts used -- only the arm PAIR being compared is new.

No inferential test (Wilcoxon/permutation/Bonferroni) is computed here --
this is descriptive only, per explicit instruction not to retroactively
present an unregistered comparison as confirmatory.

DD-357: the reference is declared (--reference-id, default REFLIG) and
excluded by construction rather than read from rankings that may mark none
(the archived ones do not, DD-355). Paths are arguments and the report
records a `provenance` block.
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import statistics
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

spec = importlib.util.spec_from_file_location("run_validation_d", HERE / "run_validation_d.py")
rvd = importlib.util.module_from_spec(spec)
sys.modules["run_validation_d"] = rvd
spec.loader.exec_module(rvd)

from reference_exclusion import (  # noqa: E402
    DEFAULT_REFERENCE_ID, DEFAULT_REPO_ROOT, ReferenceExclusionError,
    collect_provenance, resolve_reference,
)

ee = rvd.ee
DEFAULT_RANKING_DIR = HERE / "validation_d_output" / "rankings"
DEFAULT_OUT = HERE / "validation_d_output" / "d2_d1_descriptive_report.json"


def build_target_inputs_d2_d1(target: str, campaign_root: Path = rvd.DEFAULT_CAMPAIGN_ROOT,
                              ranking_dir: Path = DEFAULT_RANKING_DIR,
                              reference_id: str = DEFAULT_REFERENCE_ID) -> "ee.TargetInputs":
    labels = ee.read_labels_csv(
        campaign_root / target / "labels.csv", id_column="identifier", label_column="activity",
    )
    gate_evidence = rvd.extract_gate_evidence(campaign_root / target)
    arm_scores, references = {}, {}
    for arm in ("D1", "D2"):
        spec_ = rvd.ARM_SPECS[arm]
        csv_path = ranking_dir / f"{target}_{arm}_final_ranking.csv"
        scores, ref = ee.read_ranking_csv(
            csv_path, id_column="compound_id", score_column=spec_["score_column"],
        )
        arm_scores[arm] = scores
        if ref is not None:
            references[arm] = ref
    # DD-357: declared, not inferred from the rankings' marker.
    reference_id = resolve_reference(target, reference_id, labels, arm_scores, references)
    # D1 = single strategy, GNINA CNNscore -> higher_is_better -> NOT lower_is_better.
    # D2 = weighted_rank_sum -> aggregate_rank_value, ascending, ALWAYS lower_is_better.
    lower_is_better = ("D2",)
    return ee.TargetInputs(
        target_id=target, engine="mixed", arm_scores=arm_scores, labels=labels,
        redock_rmsd_A=gate_evidence["redock_rmsd_A"], coverage=gate_evidence["coverage"],
        reference_feature_count=gate_evidence["reference_feature_count"],
        reference_id=reference_id, lower_is_better_arms=lower_is_better,
    )


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description="D2-vs-D1 descriptive pass, reference excluded.")
    p.add_argument("--campaign-root", type=Path, default=rvd.DEFAULT_CAMPAIGN_ROOT)
    p.add_argument("--ranking-dir", type=Path, default=DEFAULT_RANKING_DIR)
    p.add_argument("--out", type=Path, default=DEFAULT_OUT, help="Report JSON path.")
    p.add_argument("--targets", nargs="+", default=None,
                   help="Default: full_screen_pool of <campaign-root>/EXPANDED_CANDIDATE_POOL.json.")
    p.add_argument("--repo-root", type=Path, default=DEFAULT_REPO_ROOT,
                   help="Source tree recorded in provenance (default: this script's repository).")
    p.add_argument("--reference-id", default=DEFAULT_REFERENCE_ID)
    args = p.parse_args(argv)

    if args.targets:
        targets = args.targets
    else:
        pool = json.loads((args.campaign_root / "EXPANDED_CANDIDATE_POOL.json").read_text())
        targets = pool["full_screen_pool"]  # the SAME 21-target pool D0-D3 used, unmodified
    print(f"D2-vs-D1 descriptive analysis (POST-HOC, not pre-registered): "
          f"{len(targets)} candidate targets; reference_id: {args.reference_id}")

    try:
        target_inputs = [build_target_inputs_d2_d1(t, args.campaign_root, args.ranking_dir,
                                                   args.reference_id) for t in targets]
        per_target_eval = [rvd.evaluate_with_reference_check(ti) for ti in target_inputs]
    except ReferenceExclusionError as exc:
        print(f"REFUSED: {exc}", file=sys.stderr)
        return 2
    included = [pt for pt in per_target_eval if pt["gate_passed"]]
    excluded = [pt for pt in per_target_eval if not pt["gate_passed"]]

    rows = []
    for pt in included:
        d1m = pt["arms"]["D1"]["metrics"]["pessimistic"]
        d2m = pt["arms"]["D2"]["metrics"]["pessimistic"]
        d1_td = pt["arms"]["D1"]["tie_diagnostics"]
        d2_td = pt["arms"]["D2"]["tie_diagnostics"]
        rows.append({
            "target": pt["target_id"], "n": pt["n_evaluable"], "n_actives": pt["n_actives"],
            "D1": d1m, "D2": d2m,
            "delta_bedroc": d2m["bedroc_alpha20"] - d1m["bedroc_alpha20"],
            "delta_ef1": d2m["ef_1pct"] - d1m["ef_1pct"],
            "delta_ef5": d2m["ef_5pct"] - d1m["ef_5pct"],
            "delta_auc": d2m["roc_auc"] - d1m["roc_auc"],
            "D1_tie_frac": d1_td["fraction_in_ties"], "D2_tie_frac": d2_td["fraction_in_ties"],
        })

    deltas = [r["delta_bedroc"] for r in rows]
    n_pos = sum(1 for d in deltas if d > 0)
    n_neg = sum(1 for d in deltas if d < 0)
    n_zero = sum(1 for d in deltas if d == 0)

    summary = {
        "descriptive_only_not_preregistered": True,
        "n_targets_total": len(per_target_eval),
        "n_targets_included": len(included),
        "excluded": [{"target": pt["target_id"], "reason": pt.get("gate_failures")} for pt in excluded],
        "rows": rows,
        "median_delta_bedroc": statistics.median(deltas),
        "mean_delta_bedroc": statistics.mean(deltas),
        "n_positive": n_pos, "n_negative": n_neg, "n_zero": n_zero,
    }
    summary["provenance"] = collect_provenance(
        reference_id=args.reference_id, repo_root=args.repo_root,
        scripts=[Path(__file__).resolve(), HERE / "run_validation_d.py",
                 rvd._EE_PATH, HERE / "reference_exclusion.py"],
        dock2md_env=rvd.rank_env(args.repo_root.resolve()), dock2md_python=rvd.PY,
        argv=sys.argv if argv is None else list(argv),
    )
    out_path = args.out
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(summary, indent=2, default=str))
    print(f"\nReport: {out_path}")
    print(f"n_targets_included: {len(included)}/{len(per_target_eval)}")
    for pt in excluded:
        print(f"  EXCLUDED {pt['target_id']}: {pt.get('gate_failures')}")
    print(f"median delta_bedroc (D2-D1): {summary['median_delta_bedroc']:.4f}")
    print(f"mean delta_bedroc (D2-D1):   {summary['mean_delta_bedroc']:.4f}")
    print(f"direction: {n_pos} positive (D2>D1), {n_neg} negative (D1>D2), {n_zero} zero")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
