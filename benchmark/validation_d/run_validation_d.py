#!/usr/bin/env python3
"""
run_validation_d.py -- D0-D3 execution orchestrator per DD-197.

Extends the established Experiment A/B toolchain (run_experiment_a.py,
evaluate_enrichment.py) to Validation D's 4-arm, N=21 methodology, WITHOUT
inheriting Phase 1's N=3 scope or its single-score-column assumption (D0/D1
use `single` strategy -> raw metric column "docking_score"; D2/D3 use
`weighted_rank_sum` -> "aggregate_rank_value" -- two different columns in
one experiment, which evaluate_enrichment.py's CLI does not support in one
invocation, so this script calls its reusable FUNCTIONS directly instead of
its main()/manifest-JSON layer).

Reused, unmodified: TargetInputs, evaluable_set, apply_target_gates,
assert_arm_parity, evaluate_target, tie_diagnostics, compute_metrics,
contrast (Wilcoxon), bootstrap_median_ci, read_ranking_csv, read_labels_csv.

New in this script (DD-197's own additions, not in the frozen Phase-1
tooling): the 4-arm config set, permutation_test_contrast() (mirrors
DD-192-194's within-target label-shuffle pattern), bonferroni().

Two separate authorization gates, mirroring run_experiment_a.py exactly:
  --run-rank : actually invoke `dock2md rank` (writes final_ranking.csv,
               a derived/re-rankable artifact -- never touches frozen inputs)
  --analyze  : compute the real contrasts/Wilcoxon/permutation/Bonferroni
Both default OFF. Omitting both is a dry run: configs are instantiated,
commands are printed, nothing is executed. --analyze alone analyses the
rankings already in <out>/rankings without re-ranking.

DD-357: the reference ligand is declared (--reference-id, default REFLIG)
and excluded from every target's evaluated population whatever the ranking
files mark; inconsistencies are refused (reference_exclusion.py). The source
tree is --repo-root (default: this script's repository), and the report's
`provenance` block records the commit `dock2md` was imported from.

--synthetic-test runs the ENTIRE pipeline (config instantiation, real
`dock2md rank` invocations, real analysis) against a throwaway synthetic
fixture instead of the real campaign data, to prove the wiring end-to-end
without touching real inputs or producing a claimed result.
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import shlex
import subprocess
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
from reference_exclusion import (  # noqa: E402
    DEFAULT_REFERENCE_ID, DEFAULT_REPO_ROOT, ReferenceExclusionError,
    assert_reference_excluded, collect_provenance, resolve_reference,
)

DEFAULT_CAMPAIGN_ROOT = Path("/mnt/d/Research_works/Dock2MD/benchmark_data/campaign/DEKOIS")
# DD-357: the source tree `dock2md rank` imports is an explicit argument
# (--repo-root), defaulting to the repository that contains this script. It
# used to be hard-coded to the canonical checkout, so the tree measured was
# whatever that checkout had checked out (DD-355). Default: DEFAULT_REPO_ROOT.
PY = "python3"
RANK_PATH = "/home/mushakibbb/miniconda3/envs/dock2md/bin:/usr/bin:/bin"


def rank_env(repo_root: Path) -> dict:
    """The exact environment `dock2md rank` runs under (and is probed under)."""
    return {"PYTHONPATH": str(Path(repo_root) / "src"), "PATH": RANK_PATH}

# --------------------------------------------------------------------------
# Load evaluate_enrichment.py's real functions (not reimplemented)
# --------------------------------------------------------------------------
_EE_PATH = HERE / "evaluate_enrichment_reference.py"


def _load_ee():
    spec = importlib.util.spec_from_file_location("evaluate_enrichment", _EE_PATH)
    mod = importlib.util.module_from_spec(spec)
    sys.modules["evaluate_enrichment"] = mod
    spec.loader.exec_module(mod)
    return mod


ee = _load_ee()

# Arm -> (config template, engine, strategy, score_column)
# score_column: the REAL final_ranking.csv column each strategy writes
# (verified against src/dock2md/ranking.py's write_final_ranking_csv, not
# assumed) -- "single" writes the raw metric name, aggregate strategies
# write "aggregate_rank_value".
ARM_SPECS = {
    "D0": {"template": "baseline_docking_score.yaml", "engine": "vina",
           "strategy": "single", "score_column": "docking_score",
           "interactions_subdir": "screen_out", "needs_reference": False},
    "D1": {"template": "D1_cnn_score_baseline.yaml", "engine": "gnina",
           "strategy": "single", "score_column": "docking_score",
           "interactions_subdir": "gnina_screen_out", "needs_reference": False},
    "D2": {"template": "dock2md_production.yaml", "engine": "vina",
           "strategy": "weighted_rank_sum", "score_column": "aggregate_rank_value",
           "interactions_subdir": "screen_out", "needs_reference": True},
    "D3": {"template": "D3_cnn_plus_dock2md_production.yaml", "engine": "gnina",
           "strategy": "weighted_rank_sum", "score_column": "aggregate_rank_value",
           "interactions_subdir": "gnina_screen_out", "needs_reference": True},
}
CONTRASTS = [("D0", "D2"), ("D1", "D3")]  # (a, b): delta = metric(b) - metric(a)
REFERENCE_PLACEHOLDER = "REPLACE_ME/crystal_ligand.sdf"
INTERACTIONS_PLACEHOLDER = "REPLACE_ME_INTERACTIONS_CSV"
PERMUTATION_SEEDS = {"D0_D2": 20260828, "D1_D3": 20260829}  # fixed, distinct from every prior seed in this project
N_PERMS = 10_000


# --------------------------------------------------------------------------
# Permutation test + Bonferroni -- DD-197's own additions
# --------------------------------------------------------------------------

def bedroc_alpha20_over_labels(order: list[str], labels: dict[str, int], alpha: float = 20.0) -> float:
    """BEDROC(alpha) recomputed for a FIXED rank order under swapped labels
    -- reuses evaluate_enrichment's own compute_metrics() so the permutation
    null uses the identical formula the real headline number uses."""
    ranked = [[labels[i]] for i in order]  # build_ranked_labels expects [[label], ...] per compute_metrics' contract
    return ee.compute_metrics(ranked)["bedroc_alpha20"]


def permutation_test_contrast(
    per_target_order: dict[str, tuple[list[str], list[str]]],
    per_target_labels: dict[str, dict[str, int]],
    *, n_perms: int, seed: int,
) -> dict:
    """
    Mirrors DD-192-194: labels shuffled WITHIN each target's own evaluable
    population (fixed compound/active count per target), pooled across
    targets into one joint null via the mean per-target delta.

    per_target_order[target] = (order_a, order_b) -- each a list of
    identifiers in RANK order (best first) for that arm, already restricted
    to the shared evaluable set.
    """
    rng = np.random.default_rng(seed)
    targets = sorted(per_target_order)

    if not targets:
        return {
            "observed_pooled_delta": None, "per_target_delta": {},
            "n_perms": n_perms, "seed": seed, "p_value": None,
            "withheld_reason": "0 targets passed the validity gates -- no "
                                "permutation null can be constructed from an "
                                "empty population. This is a withheld result, "
                                "not a computed p-value of any kind.",
        }

    observed = {}
    for t in targets:
        order_a, order_b = per_target_order[t]
        labels = per_target_labels[t]
        observed[t] = bedroc_alpha20_over_labels(order_b, labels) - bedroc_alpha20_over_labels(order_a, labels)
    observed_pooled = float(np.mean(list(observed.values())))

    null_pooled = np.zeros(n_perms)
    for t in targets:
        order_a, order_b = per_target_order[t]
        ids = order_a  # same identifier SET as order_b, arm parity already enforced upstream
        n = len(ids)
        n_pos = sum(per_target_labels[t].get(i, 0) for i in ids)
        deltas_t = np.empty(n_perms)
        for i in range(n_perms):
            perm_active_idx = rng.choice(n, size=n_pos, replace=False)
            perm_labels = {cid: 0 for cid in ids}
            for idx in perm_active_idx:
                perm_labels[ids[idx]] = 1
            deltas_t[i] = (bedroc_alpha20_over_labels(order_b, perm_labels)
                            - bedroc_alpha20_over_labels(order_a, perm_labels))
        null_pooled += deltas_t / len(targets)

    p_value = float(np.mean(null_pooled >= observed_pooled))
    return {
        "observed_pooled_delta": observed_pooled, "per_target_delta": observed,
        "n_perms": n_perms, "seed": seed, "p_value": p_value,
    }


def bonferroni(p_values: dict, n_contrasts: int, alpha: float = 0.05) -> dict:
    alpha_corrected = alpha / n_contrasts
    out = {}
    for name, p in p_values.items():
        if p is None:
            out[name] = {"p": None, "alpha_corrected": alpha_corrected, "survives": False,
                         "withheld_reason": "one or both of Wilcoxon/permutation withheld "
                                            "(insufficient targets) -- no significance claim possible."}
        else:
            out[name] = {"p": p, "alpha_corrected": alpha_corrected, "survives": p < alpha_corrected}
    return out


# --------------------------------------------------------------------------
# Config instantiation + rank command construction
# --------------------------------------------------------------------------

def instantiate_configs(config_dir: Path, campaign_root: Path, target: str, out_dir: Path) -> dict:
    """Returns {arm: instantiated_config_path}."""
    paths = {}
    for arm, spec in ARM_SPECS.items():
        tmpl = config_dir / spec["template"]
        text = tmpl.read_text(encoding="utf-8")
        if spec["needs_reference"]:
            if INTERACTIONS_PLACEHOLDER not in text:
                raise RuntimeError(f"{tmpl}: expected placeholder missing -- template drifted.")
            interactions = campaign_root / target / spec["interactions_subdir"] / "interactions.csv"
            text = text.replace(INTERACTIONS_PLACEHOLDER, str(interactions))
        out_cfg = out_dir / f"{target}_{arm}.yaml"
        out_cfg.parent.mkdir(parents=True, exist_ok=True)
        out_cfg.write_text(text, encoding="utf-8")
        paths[arm] = out_cfg
    return paths


def rank_command(cfg: Path, interactions: Path, out_csv: Path, receptor: Path) -> list[str]:
    return ["dock2md", "rank", "--config", str(cfg), "--interactions", str(interactions),
            "-o", str(out_csv), "--receptor", str(receptor), "--overwrite"]


# --------------------------------------------------------------------------
# Analysis
# --------------------------------------------------------------------------

def extract_gate_evidence(target_dir: Path) -> dict:
    """Mirrors run_experiment_a.py's own extract_gate_evidence() -- reused
    pattern, not reinvented. Vina's own redock/coverage gate the frozen
    dataset (spec §6.1 gates 1-2); the reference-fingerprint gate (3) is
    checked separately per engine (D0/D2 vs D1/D3), since a target where
    GNINA's reference reconstruction fails but Vina's doesn't is a real,
    per-engine gate outcome, not something to average away."""
    redock = json.loads((target_dir / "step0_redock" / "validation_report.json").read_text())
    redock_rmsd = float(redock["top_scored_rmsd"])

    coverage_by_engine = {}
    ref_feature_count_by_engine = {}
    for engine_dir in ("screen_out", "gnina_screen_out"):
        manifest_path = target_dir / engine_dir / "run_manifest.json"
        if not manifest_path.exists():
            continue
        manifest = json.loads(manifest_path.read_text())
        funnel = manifest.get("funnel", {})
        discovered = funnel.get("discovered_compound_count")
        reconstructed = funnel.get("reconstruction_success_count")
        coverage_by_engine[engine_dir] = (reconstructed / discovered) if discovered else 0.0

        types = set()
        interactions_csv = target_dir / engine_dir / "interactions.csv"
        if interactions_csv.exists():
            with open(interactions_csv, newline="") as fh:
                import csv as _csv
                for row in _csv.DictReader(fh):
                    if row.get("identifier", "").strip().upper() == "REFLIG":
                        it = (row.get("interaction_type") or "").strip()
                        if it:
                            types.add(it)
        ref_feature_count_by_engine[engine_dir] = len(types)

    return {
        "redock_rmsd_A": round(redock_rmsd, 4),
        "coverage": min(coverage_by_engine.values()) if coverage_by_engine else None,
        "coverage_by_engine": coverage_by_engine,
        "reference_feature_count": min(ref_feature_count_by_engine.values()) if ref_feature_count_by_engine else 0,
        "reference_feature_count_by_engine": ref_feature_count_by_engine,
    }


def build_target_inputs(target: str, campaign_root: Path, ranking_dir: Path,
                        reference_id: str = DEFAULT_REFERENCE_ID) -> "ee.TargetInputs":
    labels = ee.read_labels_csv(campaign_root / target / "labels.csv",
                                 id_column="identifier", label_column="activity")
    gate_evidence = extract_gate_evidence(campaign_root / target)
    arm_scores, references = {}, {}
    for arm, spec in ARM_SPECS.items():
        csv_path = ranking_dir / f"{target}_{arm}_final_ranking.csv"
        scores, ref = ee.read_ranking_csv(csv_path, id_column="compound_id",
                                           score_column=spec["score_column"])
        arm_scores[arm] = scores
        if ref is not None:
            references[arm] = ref
    # DD-357: the reference is DECLARED, never inferred from the rankings'
    # `is_reference_compound` marker alone (D0/D1 and pre-DD-183 rankings mark
    # none, which is how REFLIG was counted as an active, DD-355). A marker
    # that disagrees with the declaration, or a declared reference labelled
    # active but absent from every ranking, is refused.
    reference_id = resolve_reference(target, reference_id, labels, arm_scores, references)
    # Direction is fixed by the ranking STRATEGY, not by which engine produced
    # the underlying raw score: weighted_rank_sum/rank_sum's aggregate_rank_value
    # is ALWAYS ascending (rank 1 = best), regardless of engine -- confirmed in
    # the ranking configs' own comments ("ascending, 1 = best"). For `single`
    # strategy, direction depends on the raw metric: Vina's docking_score is
    # lower-is-better, GNINA's CNNscore is higher-is-better. The previous
    # `engine == "vina" and strategy == "single"` filter incorrectly excluded
    # D2/D3 (both weighted_rank_sum) from lower_is_better, inverting their
    # ranking direction and corrupting their BEDROC/EF/ROC-AUC entirely.
    lower_is_better = tuple(
        a for a, s in ARM_SPECS.items()
        if s["strategy"] in ("weighted_rank_sum", "rank_sum")
        or (s["strategy"] == "single" and s["engine"] == "vina")
    )
    return ee.TargetInputs(
        target_id=target, engine="mixed", arm_scores=arm_scores, labels=labels,
        redock_rmsd_A=gate_evidence["redock_rmsd_A"],
        coverage=gate_evidence["coverage"],
        reference_feature_count=gate_evidence["reference_feature_count"],
        reference_id=reference_id, lower_is_better_arms=lower_is_better,
    )


def rank_order_for_arm(scores: dict[str, float], evaluable: set, lower_is_better: bool) -> list[str]:
    items = [(i, scores[i]) for i in evaluable]
    items.sort(key=lambda x: x[1], reverse=not lower_is_better)
    return [i for i, _ in items]


def evaluate_with_reference_check(ti: "ee.TargetInputs") -> dict:
    """ee.evaluate_target, then refuse if the evaluated population still
    contains the declared reference (DD-357)."""
    result = ee.evaluate_target(ti)
    assert_reference_excluded(ti.target_id, ti.reference_id, ti.labels, ti.arm_scores,
                              ee.evaluable_set(ti), result)
    return result


def run_analysis(targets: list[str], campaign_root: Path, ranking_dir: Path,
                 reference_id: str = DEFAULT_REFERENCE_ID) -> dict:
    target_inputs = [build_target_inputs(t, campaign_root, ranking_dir, reference_id)
                     for t in targets]
    per_target_eval = [evaluate_with_reference_check(t) for t in target_inputs]
    included = [pt for pt in per_target_eval if pt["gate_passed"]]

    report = {"n_targets_total": len(per_target_eval), "n_targets_included": len(included),
              "per_target": per_target_eval, "contrasts": {}, "permutation": {}, "bonferroni": {}}

    p_values = {}
    for a, b in CONTRASTS:
        key = f"{a}_{b}"
        report["contrasts"][f"{key}_bedroc"] = ee.contrast(included, a, b, "bedroc_alpha20")
        report["contrasts"][f"{key}_bedroc_optimistic"] = ee.contrast(
            included, a, b, "bedroc_alpha20", tie_policy="optimistic")

        per_target_order, per_target_labels = {}, {}
        for ti in target_inputs:
            if ti.target_id not in [t["target_id"] for t in included]:
                continue
            ev = ee.evaluable_set(ti)
            per_target_order[ti.target_id] = (
                rank_order_for_arm(ti.arm_scores[a], ev, a in ti.lower_is_better_arms),
                rank_order_for_arm(ti.arm_scores[b], ev, b in ti.lower_is_better_arms),
            )
            per_target_labels[ti.target_id] = {i: ti.labels[i] for i in ev}

        perm = permutation_test_contrast(
            per_target_order, per_target_labels,
            n_perms=N_PERMS, seed=PERMUTATION_SEEDS[key],
        )
        report["permutation"][key] = perm

        wilcoxon_p = report["contrasts"][f"{key}_bedroc"]["wilcoxon"]
        wilcoxon_p = wilcoxon_p["p_value"] if wilcoxon_p else None
        perm_p = perm["p_value"]
        # DD-197: a contrast is significant only if BOTH tests clear the
        # threshold, agreeing in direction -- never take the smaller of a
        # withheld (None) test and a real one, which would let a single
        # working test alone decide the outcome. Withheld unless both exist.
        if wilcoxon_p is None or perm_p is None:
            p_values[key] = None
        else:
            p_values[key] = max(wilcoxon_p, perm_p)

    report["bonferroni"] = bonferroni(p_values, n_contrasts=len(CONTRASTS))
    return report


# --------------------------------------------------------------------------
# Orchestration
# --------------------------------------------------------------------------

def main(argv=None) -> int:
    p = argparse.ArgumentParser(description="D0-D3 execution orchestrator, DD-197.")
    p.add_argument("--campaign-root", type=Path, default=DEFAULT_CAMPAIGN_ROOT)
    p.add_argument("--config-dir", type=Path, default=HERE / "configs")  # templates live in configs/
    p.add_argument("--out", type=Path, default=HERE / "validation_d_output")
    p.add_argument("--targets", nargs="+", default=None)
    p.add_argument("--repo-root", type=Path, default=DEFAULT_REPO_ROOT,
                    help="Source tree whose src/ `dock2md rank` imports (default: the "
                         "repository containing this script). Its commit is recorded.")
    p.add_argument("--reference-id", default=DEFAULT_REFERENCE_ID,
                    help="Identifier of the co-crystal reference ligand; excluded from the "
                         "evaluated population whatever the rankings mark (default REFLIG).")
    p.add_argument("--run-rank", action="store_true", help="Actually invoke `dock2md rank`.")
    p.add_argument("--analyze", action="store_true",
                    help="Compute the real contrasts/statistics. Without --run-rank, analyses "
                         "the rankings already in <out>/rankings.")
    p.add_argument("--synthetic-test", action="store_true",
                    help="Run the whole pipeline against a throwaway synthetic fixture instead "
                         "of --campaign-root, proving wiring without touching real data.")
    args = p.parse_args(argv)

    if args.synthetic_test:
        from build_synthetic_fixture import build_fixture
        fixture_root = HERE / "synthetic_fixture"
        args.campaign_root = build_fixture(fixture_root)
        args.out = HERE / "synthetic_validation_d_output"
        args.targets = ["synth_a", "synth_b", "synth_c"]
        args.run_rank = True
        args.analyze = True
        print(f"SYNTHETIC TEST MODE: campaign_root={args.campaign_root}, out={args.out}")

    campaign_root = args.campaign_root.resolve()
    out_dir = args.out.resolve()
    config_dir = args.config_dir.resolve()
    repo_root = args.repo_root.resolve()
    print(f"Source tree for `dock2md rank`: {repo_root}  reference_id: {args.reference_id}")

    if args.targets is None:
        pool = json.loads((campaign_root / "EXPANDED_CANDIDATE_POOL.json").read_text())
        args.targets = pool["full_screen_pool"]

    print(f"Targets ({len(args.targets)}): {args.targets}")
    plan = []
    for t in args.targets:
        cfgs = instantiate_configs(config_dir, campaign_root, t, out_dir / "configs")
        rec_pdb = None
        for cand in [campaign_root.parent.parent / "extracted" / "DEKOIS2" / t / "protein" / f"{t}_protein.pdb"]:
            if cand.exists():
                rec_pdb = cand
        if rec_pdb is None:
            rec_pdb = campaign_root / t / f"{t}_protein.pdb"  # synthetic fixture layout
        cmds = {}
        for arm, spec in ARM_SPECS.items():
            interactions = campaign_root / t / spec["interactions_subdir"] / "interactions.csv"
            out_csv = out_dir / "rankings" / f"{t}_{arm}_final_ranking.csv"
            cmds[arm] = rank_command(cfgs[arm], interactions, out_csv, rec_pdb)
        plan.append((t, cmds))

    print(f"\n=== Per-target rank commands (4 arms x {len(args.targets)} targets) ===")
    for t, cmds in plan[:2]:
        for arm, cmd in cmds.items():
            print(f"  [{t}/{arm}]", " ".join(shlex.quote(c) for c in cmd))
    if len(plan) > 2:
        print(f"  ... ({len(plan) - 2} more targets)")

    if not args.run_rank and not args.analyze:
        print("\nDRY-RUN: no `dock2md rank` executed. Pass --run-rank to actually rank "
              "(writes final_ranking.csv only, never touches frozen inputs).")
        return 0

    env = rank_env(repo_root)
    if args.run_rank:
        for t, cmds in plan:
            for arm, cmd in cmds.items():
                Path(cmd[cmd.index("-o") + 1]).parent.mkdir(parents=True, exist_ok=True)
                real_cmd = [PY, "-m", "dock2md"] + cmd[1:]
                r = subprocess.run(real_cmd, capture_output=True, text=True, env=env)
                if r.returncode != 0:
                    print(f"REFUSED: {t}/{arm} rank failed (rc={r.returncode}): {r.stderr[-500:]}", file=sys.stderr)
                    return 2
        print(f"\nRank CSVs written to {out_dir / 'rankings'}.")
    else:
        print(f"\n--analyze without --run-rank: analysing existing rankings in "
              f"{out_dir / 'rankings'} (the dock2md provenance below is then the tree "
              f"--repo-root names, not necessarily the one that wrote them).")

    if not args.analyze:
        print("Rank CSVs written. Analysis NOT run (pass --analyze for real statistics).")
        return 0

    try:
        report = run_analysis(args.targets, campaign_root, out_dir / "rankings",
                              reference_id=args.reference_id)
    except ReferenceExclusionError as exc:
        print(f"REFUSED: {exc}", file=sys.stderr)
        return 2
    report["provenance"] = collect_provenance(
        reference_id=args.reference_id, repo_root=repo_root,
        scripts=[Path(__file__).resolve(), _EE_PATH, HERE / "reference_exclusion.py"],
        dock2md_env=env, dock2md_python=PY, argv=sys.argv if argv is None else list(argv),
    )
    report["provenance"]["rankings_written_this_run"] = bool(args.run_rank)
    report_path = out_dir / "validation_d_report.json"
    report_path.write_text(json.dumps(report, indent=2, default=str))
    print(f"\nAnalysis complete. Report: {report_path}")
    print(f"n_targets_included: {report['n_targets_included']}/{report['n_targets_total']}")
    for key, b in report["bonferroni"].items():
        p_str = f"{b['p']:.4f}" if b["p"] is not None else "WITHHELD"
        print(f"  {key}: p={p_str} alpha_corrected={b['alpha_corrected']} survives={b['survives']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
