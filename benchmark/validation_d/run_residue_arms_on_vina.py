#!/usr/bin/env python3
"""
run_residue_arms_on_vina.py -- DD-349: hand-picked residues against
interaction similarity, on the Vina dataset.

The question (owner, 2026-10-07): every DEKOIS ranking arm that uses
interaction information so far scores similarity to one reference ligand.
Would residues a researcher names by hand rank better?

Four test arms and two descriptive ones, all re-ranks of the frozen Vina
`screen_out/interactions.csv` of each target. No docking is run.

  baseline             docking score alone            (Experiment B's file, reused)
  similarity           0.40 docking + 0.60 interaction_similarity to the
                       crystal ligand                 (Experiment B's file, reused)
  residues_literature  0.40 docking + 0.60 important_residue_coverage over
                       literature_hotspot_sites.json  (`dock2md rank`, YAML)
  residues_annotation  the same over curated_sites_resolved.json, DD-198's
                       UniProt-annotation sets        (`dock2md rank`, YAML)
  cscs_literature      0.40 docking + 0.60 curated-site contact score, same
  cscs_annotation      two residue sets (RankEngine in Python; DD-198's metric
                       has no YAML surface). Descriptive only, no test.

`important_residue_coverage` is the metric a user gets by typing residues into
a shipped workflow template, at its shipped settings (presence, geometry off).

Tests, fixed in DD-349 before any of these rankings existed: BEDROC(alpha=20),
one paired observation per target, two-sided exact Wilcoxon and DD-197's
one-sided within-target label permutation, the larger p taken, Bonferroni over
the four contrasts below (0.0125 each), both tie policies reported.

    baseline   -> residues_literature
    similarity -> residues_literature
    baseline   -> residues_annotation
    similarity -> residues_annotation

Usage
-----
    python benchmark/validation_d/run_residue_arms_on_vina.py \
        --experiment-b-output <dir with *_baseline/_dock2md_final_ranking.csv> \
        --reference-path-check benchmark/data/experiment_b/reference_path_check.json \
        --out <dir>            # plan only
    ... --run                  # rank, then analyse
"""
from __future__ import annotations

import argparse
import csv
import importlib.util
import json
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
BENCH = HERE.parent


def _load(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


A = _load("run_experiment_a", BENCH / "run_experiment_a.py")
ee = _load("evaluate_enrichment", BENCH / "evaluate_enrichment.py")
sys.path.insert(0, str(HERE))
rvd = _load("run_validation_d", HERE / "run_validation_d.py")

ANNOTATION_SITES = HERE / "curated_sites_resolved.json"
LITERATURE_SITES = HERE / "literature_hotspot_sites.json"

WEIGHTS = (0.40, 0.60)  # docking, residue metric -- the split every earlier arm used
RESIDUE_ARMS = ("residues_literature", "residues_annotation")
CSCS_ARMS = ("cscs_literature", "cscs_annotation")
CONTRASTS = (
    ("baseline", "residues_literature", 20261007),
    ("similarity", "residues_literature", 20261008),
    ("baseline", "residues_annotation", 20261009),
    ("similarity", "residues_annotation", 20261010),
)
SCORE_COLUMNS = {
    "baseline": "docking_score", "similarity": "aggregate_rank_value",
    "residues_literature": "aggregate_rank_value", "residues_annotation": "aggregate_rank_value",
    "cscs_literature": "aggregate_rank_value", "cscs_annotation": "aggregate_rank_value",
}
# Every arm orders ascending: Vina's score is lower-is-better and
# aggregate_rank_value is rank space.
LOWER_IS_BETTER = tuple(SCORE_COLUMNS)


def residue_sets() -> dict[str, dict[str, list[str]]]:
    """{target: {"annotation": [...], "literature": [...]}} for the annotation file's targets."""
    annotation = json.loads(ANNOTATION_SITES.read_text(encoding="utf-8"))
    literature = json.loads(LITERATURE_SITES.read_text(encoding="utf-8"))["sites"]
    sets = {}
    for target, entry in annotation.items():
        ann = list(entry["residue_keys"])
        sets[target] = {
            "annotation": ann,
            # A target with no separate literature set reuses the annotation set
            # (literature_hotspot_sites.json, `_same_as_annotation`).
            "literature": list(literature[target]["residues"]) if target in literature else ann,
            "literature_is_annotation": target not in literature,
        }
    return sets


def write_residue_config(path: Path, residues: list[str]) -> None:
    lines = [
        "engine: vina", "", "ranking:", "  strategy: weighted_rank_sum",
        "  primary_metric: docking_score", "  metrics:",
        "    docking_score:", f"      weight: {WEIGHTS[0]:.2f}",
        "    important_residue_coverage:", f"      weight: {WEIGHTS[1]:.2f}", "      residues:",
    ]
    lines += [f"        - {key}" for key in residues]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def rank_residue_arm(cfg: Path, interactions: Path, receptor: Path, out_csv: Path) -> None:
    cmd = ["dock2md", "rank", "--config", str(cfg), "--interactions", str(interactions),
           "--receptor", str(receptor), "-o", str(out_csv), "--overwrite"]
    completed = subprocess.run(cmd, check=False, capture_output=True, text=True)
    (out_csv.with_suffix(".log")).write_text(completed.stdout + completed.stderr, encoding="utf-8")
    if completed.returncode != 0:
        raise SystemExit(f"REFUSED: `{' '.join(cmd)}` exited {completed.returncode}; see {out_csv.with_suffix('.log')}")


def rank_cscs_arm(residues: list[str], interactions: Path, out_csv: Path) -> None:
    from dock2md.curated_site_score import CuratedSite
    from dock2md.rank_engine import RankConfig, RankEngine
    from dock2md.ranking import RankingSpec

    spec = RankingSpec(strategy="weighted_rank_sum",
                       metrics=("docking_score", "curated_site_contact_score"),
                       primary_metric="docking_score", weights=WEIGHTS)
    RankEngine(RankConfig(interactions_csv=interactions, final_ranking_csv=out_csv, spec=spec,
                          curated_site=CuratedSite(residues=frozenset(residues)),
                          overwrite=True, quiet=True)).run()


def read_column(path: Path, column: str) -> dict[str, float]:
    values = {}
    with path.open(newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            raw = row.get(column)
            if raw not in (None, ""):
                try:
                    values[row["compound_id"]] = float(raw)
                except ValueError:
                    pass
    return values


def single_metric_bedroc(values: dict[str, float], labels: dict[str, int], evaluable: set[str],
                         *, lower_is_better: bool) -> dict:
    """BEDROC of one raw column used alone as the ranking, both tie policies."""
    rows = [(i, values[i], labels[i]) for i in sorted(evaluable) if i in values]
    out = {"n": len(rows), "distinct_values": len({r[1] for r in rows})}
    for policy in ee.TIE_POLICIES:
        ranked = ee.build_ranked_labels(rows, lower_is_better=lower_is_better, tie_policy=policy)
        out[policy] = ee.compute_metrics(ranked)["bedroc_alpha20"]
    return out


def spearman(x: dict[str, float], y: dict[str, float], ids: set[str]) -> float | None:
    from scipy.stats import spearmanr
    common = sorted(i for i in ids if i in x and i in y)
    if len(common) < 3 or len({x[i] for i in common}) < 2 or len({y[i] for i in common}) < 2:
        return None
    return float(spearmanr([x[i] for i in common], [y[i] for i in common]).correlation)


def reference_feature_profile(similarity_csv: Path, literature: list[str], annotation: list[str]) -> dict:
    """What the reference fingerprint is made of, read from the similarity arm's own details column."""
    with similarity_csv.open(newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            raw = row.get("fingerprint_similarity_details")
            if raw:
                details = json.loads(raw)
                features = sorted(set(details.get("matched_features", [])) | set(details.get("missed_features", [])))
                by_type: dict[str, int] = {}
                residues = set()
                for feature in features:
                    chain, residue, kind = feature.split(":", 2)
                    by_type[kind] = by_type.get(kind, 0) + 1
                    residues.add(f"{chain}:{residue}")
                return {
                    "reference_feature_count": len(features), "features_by_type": by_type,
                    "hydrophobic_fraction": (by_type.get("hydrophobic", 0) / len(features)) if features else None,
                    "reference_residues": sorted(residues),
                    "literature_residues_in_reference": sorted(set(literature) & residues),
                    "literature_residues_not_in_reference": sorted(set(literature) - residues),
                    "annotation_residues_in_reference": sorted(set(annotation) & residues),
                    "annotation_residues_not_in_reference": sorted(set(annotation) - residues),
                }
    return {}


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="DD-349: hand-picked residues vs interaction similarity on Vina.")
    parser.add_argument("--experiment-b-output", type=Path, required=True)
    parser.add_argument("--reference-path-check", type=Path, required=True)
    parser.add_argument("--campaign-root", type=Path, default=A.DEFAULT_CAMPAIGN_ROOT)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--run", action="store_true", help="rank and analyse (default: print the plan only)")
    parser.add_argument("--n-perms", type=int, default=rvd.N_PERMS)
    args = parser.parse_args(argv)

    sets = residue_sets()
    jaccards = json.loads(args.reference_path_check.read_text(encoding="utf-8"))
    void = sorted(t for t in sets if jaccards.get(t) != 1.0)
    targets = sorted(t for t in sets if t not in void)
    print(f"targets with a residue set: {len(sets)}; void by DD-232 reference-path check: {void}")
    for t in targets:
        s = sets[t]
        print(f"  {t}: literature {len(s['literature'])}"
              f"{' (= annotation)' if s['literature_is_annotation'] else ''}, annotation {len(s['annotation'])}")
    if not args.run:
        print("PLAN ONLY: nothing ranked, nothing analysed. Pass --run.")
        return 0

    rank_dir = args.out / "rankings"
    rank_dir.mkdir(parents=True, exist_ok=True)
    files: dict[str, dict[str, Path]] = {}
    for t in targets:
        td = args.campaign_root / t
        interactions = td / "screen_out" / "interactions.csv"
        receptor = A.extract_receptor_path(td)
        files[t] = {"baseline": args.experiment_b_output / f"{t}_baseline_final_ranking.csv",
                    "similarity": args.experiment_b_output / f"{t}_dock2md_final_ranking.csv"}
        for arm, which in (("residues_literature", "literature"), ("residues_annotation", "annotation")):
            cfg = rank_dir / f"{t}_{arm}.yaml"
            write_residue_config(cfg, sets[t][which])
            files[t][arm] = rank_dir / f"{t}_{arm}_final_ranking.csv"
            rank_residue_arm(cfg, interactions, receptor, files[t][arm])
        for arm, which in (("cscs_literature", "literature"), ("cscs_annotation", "annotation")):
            files[t][arm] = rank_dir / f"{t}_{arm}_final_ranking.csv"
            rank_cscs_arm(sets[t][which], interactions, files[t][arm])
        print(f"  [{t}] ranked", flush=True)

    inputs, diagnostics = [], {}
    for t in targets:
        td = args.campaign_root / t
        labels = ee.read_labels_csv(td / "labels.csv", id_column="identifier", label_column="activity")
        evidence = A.extract_gate_evidence(td)
        arm_scores = {arm: ee.read_ranking_csv(path, id_column="compound_id", score_column=SCORE_COLUMNS[arm])[0]
                      for arm, path in files[t].items()}
        ti = ee.TargetInputs(
            target_id=t, engine="vina", arm_scores=arm_scores, labels=labels,
            redock_rmsd_A=evidence["redock_rmsd_A"], coverage=evidence["coverage"],
            reference_feature_count=evidence["reference_feature_count"],
            reference_id=A.REFERENCE_ID, lower_is_better_arms=LOWER_IS_BETTER)
        inputs.append(ti)

    per_target = [ee.evaluate_target(ti) for ti in inputs]
    included_ids = [pt["target_id"] for pt in per_target if pt["gate_passed"]]
    report: dict = {
        "decision": "DD-349", "weights": WEIGHTS, "n_perms": args.n_perms,
        "targets_with_residue_set": sorted(sets), "void_targets": void,
        "n_targets_included": len(included_ids), "included": included_ids,
        "excluded": {pt["target_id"]: pt["gate_failures"] for pt in per_target if not pt["gate_passed"]},
        "residue_sets": sets, "per_target": per_target, "contrasts": {}, "diagnostics": diagnostics,
    }

    for ti in inputs:
        if ti.target_id not in included_ids:
            continue
        t = ti.target_id
        evaluable = ee.evaluable_set(ti)
        sim_file, lit_file, ann_file = files[t]["similarity"], files[t]["residues_literature"], files[t]["residues_annotation"]
        similarity = read_column(sim_file, "fingerprint_similarity")
        lit_cov = read_column(lit_file, "important_residue_coverage") or read_column(lit_file, "key_contact_satisfaction")
        ann_cov = read_column(ann_file, "important_residue_coverage") or read_column(ann_file, "key_contact_satisfaction")
        docking = read_column(files[t]["baseline"], "docking_score")
        diagnostics[t] = {
            "reference_profile": reference_feature_profile(sim_file, sets[t]["literature"], sets[t]["annotation"]),
            "alone_bedroc": {
                "docking_score": single_metric_bedroc(docking, ti.labels, evaluable, lower_is_better=True),
                "interaction_similarity": single_metric_bedroc(similarity, ti.labels, evaluable, lower_is_better=False),
                "coverage_literature": single_metric_bedroc(lit_cov, ti.labels, evaluable, lower_is_better=False),
                "coverage_annotation": single_metric_bedroc(ann_cov, ti.labels, evaluable, lower_is_better=False),
            },
            "spearman_similarity_vs_coverage_literature": spearman(similarity, lit_cov, evaluable),
            "spearman_similarity_vs_coverage_annotation": spearman(similarity, ann_cov, evaluable),
            "spearman_docking_vs_similarity": spearman(docking, similarity, evaluable),
        }

    p_values = {}
    for a, b, seed in CONTRASTS:
        name = f"{a}->{b}"
        entry = {
            "pessimistic": ee.contrast(per_target, a, b, "bedroc_alpha20"),
            "optimistic": ee.contrast(per_target, a, b, "bedroc_alpha20", tie_policy="optimistic"),
        }
        orders, labels_by_target = {}, {}
        for ti in inputs:
            if ti.target_id not in included_ids:
                continue
            evaluable = ee.evaluable_set(ti)
            orders[ti.target_id] = (rvd.rank_order_for_arm(ti.arm_scores[a], evaluable, True),
                                    rvd.rank_order_for_arm(ti.arm_scores[b], evaluable, True))
            labels_by_target[ti.target_id] = {i: ti.labels[i] for i in evaluable}
        entry["permutation"] = rvd.permutation_test_contrast(orders, labels_by_target, n_perms=args.n_perms, seed=seed)
        wilcoxon = entry["pessimistic"]["wilcoxon"]
        wp, pp = (wilcoxon["p_value"] if wilcoxon else None), entry["permutation"]["p_value"]
        p_values[name] = None if wp is None or pp is None else max(wp, pp)
        report["contrasts"][name] = entry
        print(f"  contrast {name}: done", flush=True)
    report["bonferroni"] = rvd.bonferroni(p_values, n_contrasts=len(CONTRASTS), alpha=0.05)

    out_path = args.out / "report_residue_arms.json"
    out_path.write_text(json.dumps(report, indent=2, default=str) + "\n", encoding="utf-8")
    print(f"report: {out_path}; included {len(included_ids)} targets")
    for name, verdict in report["bonferroni"].items():
        print(f"  {name}: p={verdict['p']} survives={verdict['survives']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
