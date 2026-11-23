#!/usr/bin/env python3
"""
run_d4_analysis.py -- D1-vs-D4 real statistical analysis.

Reuses DD-197's own machinery verbatim (imported from run_validation_d.py,
not reimplemented): evaluate_enrichment_reference's TargetInputs/
evaluable_set/apply_target_gates/evaluate_target/contrast/tie_diagnostics,
and run_validation_d.py's own permutation_test_contrast()/bonferroni().

D1's ranking files are the real, frozen ones from the completed DD-197
D0-D3 run -- not recomputed. D4's are the real files just written by
run_d4_rank.py. jnk2 is excluded (no defensible curated site, Part 1);
mdm2 is included in the ranked population but is expected to fail gate 5
(DD-197's own pre-existing activity-count gate), exactly as it did for
D0-D3.

DD-357: neither the D1 nor the D4 ranking marks a reference, so this script
used to evaluate with no reference and counted REFLIG as an active (DD-355).
The reference is now declared (--reference-id, default REFLIG) and excluded
by construction; see reference_exclusion.py for what is refused. Paths are
arguments (--campaign-root, --ranking-dir, --out) and the report records a
`provenance` block.
"""
from __future__ import annotations

import argparse
import importlib.util
import json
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
DEFAULT_OUT = HERE / "validation_d_output" / "d4_report.json"

# D4's own ARM_SPECS entry -- weighted_rank_sum -> aggregate_rank_value,
# same column convention as D2/D3, engine=gnina, no reference needed
# (CSCS takes no reference compound).
D4_SPEC = {
    "engine": "gnina", "strategy": "weighted_rank_sum",
    "score_column": "aggregate_rank_value",
    "interactions_subdir": "gnina_screen_out", "needs_reference": False,
}


def build_target_inputs_d4(target: str, campaign_root: Path = rvd.DEFAULT_CAMPAIGN_ROOT,
                           ranking_dir: Path = DEFAULT_RANKING_DIR,
                           reference_id: str = DEFAULT_REFERENCE_ID) -> "ee.TargetInputs":
    labels = ee.read_labels_csv(
        campaign_root / target / "labels.csv", id_column="identifier", label_column="activity",
    )
    gate_evidence = rvd.extract_gate_evidence(campaign_root / target)

    arm_scores, references = {}, {}
    for arm, spec_ in {**rvd.ARM_SPECS, "D4": D4_SPEC}.items():
        if arm not in ("D1", "D4"):
            continue  # this analysis is D1-vs-D4 only
        csv_path = ranking_dir / f"{target}_{arm}_final_ranking.csv"
        scores, ref = ee.read_ranking_csv(
            csv_path, id_column="compound_id", score_column=spec_["score_column"],
        )
        arm_scores[arm] = scores
        if ref is not None:
            references[arm] = ref

    # DD-357: declared, not inferred from rankings that never mark one.
    reference_id = resolve_reference(target, reference_id, labels, arm_scores, references)
    # D1 = single strategy, gnina CNNscore -> higher_is_better -> NOT lower_is_better.
    # D4 = weighted_rank_sum -> aggregate_rank_value, ascending, ALWAYS lower_is_better.
    lower_is_better = ("D4",)
    return ee.TargetInputs(
        target_id=target, engine="mixed", arm_scores=arm_scores, labels=labels,
        redock_rmsd_A=gate_evidence["redock_rmsd_A"], coverage=gate_evidence["coverage"],
        reference_feature_count=gate_evidence["reference_feature_count"],
        reference_id=reference_id, lower_is_better_arms=lower_is_better,
    )


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description="D1-vs-D4 analysis (DD-198), reference excluded.")
    p.add_argument("--campaign-root", type=Path, default=rvd.DEFAULT_CAMPAIGN_ROOT)
    p.add_argument("--ranking-dir", type=Path, default=DEFAULT_RANKING_DIR)
    p.add_argument("--out", type=Path, default=DEFAULT_OUT, help="Report JSON path.")
    p.add_argument("--targets", nargs="+", default=None,
                   help="Default: the targets in curated_sites_resolved.json.")
    p.add_argument("--repo-root", type=Path, default=DEFAULT_REPO_ROOT,
                   help="Source tree recorded in provenance (default: this script's repository).")
    p.add_argument("--reference-id", default=DEFAULT_REFERENCE_ID)
    args = p.parse_args(argv)

    targets = args.targets or sorted(json.loads((HERE / "curated_sites_resolved.json").read_text()))
    print(f"D1-vs-D4 analysis: {len(targets)} candidate targets: {targets}")
    print(f"reference_id: {args.reference_id}")

    try:
        target_inputs = [build_target_inputs_d4(t, args.campaign_root, args.ranking_dir,
                                                args.reference_id) for t in targets]
        per_target_eval = [rvd.evaluate_with_reference_check(ti) for ti in target_inputs]
    except ReferenceExclusionError as exc:
        print(f"REFUSED: {exc}", file=sys.stderr)
        return 2
    included = [pt for pt in per_target_eval if pt["gate_passed"]]

    report = {
        "n_targets_total": len(per_target_eval), "n_targets_included": len(included),
        "per_target": per_target_eval, "contrast": {}, "permutation": {}, "bonferroni": {},
    }

    a, b = "D1", "D4"
    report["contrast"]["D1_D4_bedroc"] = ee.contrast(included, a, b, "bedroc_alpha20")
    report["contrast"]["D1_D4_bedroc_optimistic"] = ee.contrast(
        included, a, b, "bedroc_alpha20", tie_policy="optimistic")

    per_target_order, per_target_labels = {}, {}
    for ti in target_inputs:
        if ti.target_id not in [t["target_id"] for t in included]:
            continue
        ev = ee.evaluable_set(ti)
        per_target_order[ti.target_id] = (
            rvd.rank_order_for_arm(ti.arm_scores[a], ev, a in ti.lower_is_better_arms),
            rvd.rank_order_for_arm(ti.arm_scores[b], ev, b in ti.lower_is_better_arms),
        )
        per_target_labels[ti.target_id] = {i: ti.labels[i] for i in ev}

    # DD-197's own permutation discipline: n_perms=10000, a fixed seed
    # distinct from every prior seed in this project (D0_D2=20260828,
    # D1_D3=20260829 already used -- next in sequence, not reused).
    perm = rvd.permutation_test_contrast(
        per_target_order, per_target_labels, n_perms=rvd.N_PERMS, seed=20260830,
    )
    report["permutation"]["D1_D4"] = perm

    wilcoxon_p = report["contrast"]["D1_D4_bedroc"]["wilcoxon"]
    wilcoxon_p = wilcoxon_p["p_value"] if wilcoxon_p else None
    perm_p = perm["p_value"]
    p_value = None if (wilcoxon_p is None or perm_p is None) else max(wilcoxon_p, perm_p)

    # DD-197's per-contrast alpha (0.05 split across its own 2
    # pre-registered contrasts = 0.025 each). D4 is a separate,
    # standalone pre-registered hypothesis (its own design document), but
    # applying the SAME per-contrast threshold DD-197 used -- rather than
    # the less conservative uncorrected 0.05 a lone new test would
    # otherwise get -- is the more conservative, consistent choice and is
    # applied here deliberately, not adjusted after seeing any result.
    report["bonferroni"]["D1_D4"] = rvd.bonferroni(
        {"D1_D4": p_value}, n_contrasts=2, alpha=0.05,
    )["D1_D4"]

    report["provenance"] = collect_provenance(
        reference_id=args.reference_id, repo_root=args.repo_root,
        scripts=[Path(__file__).resolve(), HERE / "run_validation_d.py",
                 rvd._EE_PATH, HERE / "reference_exclusion.py"],
        dock2md_env=rvd.rank_env(args.repo_root.resolve()), dock2md_python=rvd.PY,
        argv=sys.argv if argv is None else list(argv),
    )
    out_path = args.out
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(report, indent=2, default=str))
    print(f"\nReport: {out_path}")
    print(f"n_targets_included: {report['n_targets_included']}/{report['n_targets_total']}")
    excluded = [pt for pt in per_target_eval if not pt["gate_passed"]]
    for pt in excluded:
        print(f"  EXCLUDED {pt['target_id']}: {pt.get('gate_failure_reason', pt)}")
    b = report["bonferroni"]["D1_D4"]
    p_str = f"{b['p']:.4f}" if b["p"] is not None else "WITHHELD"
    print(f"D1_D4: p={p_str} alpha_corrected={b['alpha_corrected']} survives={b['survives']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
