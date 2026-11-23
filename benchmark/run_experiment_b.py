"""
run_experiment_b.py -- Experiment B (final benchmark) front-end for the DEKOIS ranking benchmark.

WHAT THIS IS
------------
`benchmark/evaluate_enrichment.py` is the frozen evaluation *script* (spec
docs/BENCHMARK_EVALUATION_SPEC.md). It consumes, per target, one ranking CSV
per arm plus a manifest describing labels and gate evidence, and emits the
enrichment report. What it does NOT do is *produce* those ranking CSVs or the
manifest.

That production step is this script -- the Experiment B counterpart of
`run_experiment_a.py`, which does the same job for the Geometry ablation.

THE QUESTION
------------
> Does Dock2MD's ranking beat conventional docking-score ranking?

Arms, over the SAME frozen docking dataset Experiment A uses:

| arm        | config                                   | ordering column        |
|------------|------------------------------------------|------------------------|
| `baseline` | `baseline_docking_score.yaml`            | `docking_score`        |
| `dock2md`  | `dock2md_production.yaml`                | `aggregate_rank_value` |

Both re-rank the ONE frozen `interactions.csv` per target (spec §0.3). No
docking, no PLIP, no re-dock, no modification of the frozen dataset -- every
arm of both experiments is a re-ranking of that one dataset.

THE TWO ARMS ARE NOT TREATED IDENTICALLY, AND THAT IS REQUIRED, NOT A CHOICE
--------------------------------------------------------------------------
This is the part of Experiment B most likely to be "tidied" into a bug, so it
is stated here rather than left to be rediscovered.

**1. `--receptor` goes to the `dock2md` arm only.** The baseline ranks on the
docking engine's own score and declares no `reference_compound`, so it has no
reference fingerprint to resolve. `--receptor` is consumed at exactly two
points in the rank path, and BOTH short-circuit for the baseline:

  * `rank_engine.load_rank_config` reads the receptor index only when
    `_ranking_names_residues(ranking_dict)` is true. The baseline's `ranking:`
    names no key contacts, no important residues and no binding site, and its
    single metric carries no `residues` key -- so the receptor is never read.
  * `reference_resolution.ensure_reference_fingerprint` returns immediately
    when `reference is None` (its own first branch) -- which is the baseline's
    case -- before the receptor is touched.

Measured, not argued: re-ranking the frozen thrombin dataset (401 compounds)
with and without `--receptor` produced a **byte-identical** `final_ranking.csv`
(same sha256). Passing it to the baseline would therefore be inert -- it would
buy CLI symmetry at the cost of a receptor parse and a PLIP/RDKit dependency
citation for an arm that uses neither.

The `dock2md` arm cannot run without it: its config declares a
`reference_compound.pose`, which `ensure_reference_fingerprint` resolves AT
EXECUTION against the receptor, and which refuses outright when none is given.
So the asymmetry is forced by the two frozen configs, and each arm is given
exactly what its own config requires.

**2. The two arms are read on different score columns.** The baseline is
`single`/`docking_score`; the production arm is `weighted_rank_sum`, whose
ordering lives in `aggregate_rank_value`. `docking_score` is a BASE column of
every `final_ranking.csv`, so it exists in BOTH arms' files -- a single global
`--score-column` would silently score the production arm on its raw docking
score. The manifest therefore declares `score_columns` per arm (DD-230).

**3. Both arms order ASCENDING.** `lower_is_better_arms` is
`["baseline", "dock2md"]` -- the baseline because Vina's native direction is
`lower_is_better` (recorded in each row's own `docking_score_direction`
column), and the production arm because `aggregate_rank_value` is already
rank space (ascending = better). Experiment A's `[]` must NOT be copied here:
its arms score on `fingerprint_similarity`, which is higher-is-better.

WHAT IT IS NOT
--------------
- It does NOT dock, and does NOT modify the frozen dataset. It reads
  `interactions.csv` and writes derived ranking CSVs.
- It does NOT touch the Experiment B configs' science. In particular it does
  NOT uncomment `geometry:` in `dock2md_production.yaml` -- Experiment A
  decides that key (spec §0.4). A reported on 2026-08-24: Geometry was not
  separable from tie-breaking, so the key stayed commented out when
  Experiment B was executed on 2026-10-07 (EV-BENCH-249).
- It does NOT execute Experiment B by default.

EXECUTION GATE
--------------
Running `dock2md rank` (both arms) and `evaluate_enrichment.py` IS the
execution of Experiment B. Per the owner's standing rules this script defaults
to `--dry-run`: it discovers inputs, writes the per-target configs, prints the
exact commands and the assembled manifest, and executes NEITHER rank NOR
evaluate. Pass `--run-rank` and/or `--evaluate` only when the owner has
explicitly authorized that step.

Usage (dry-run, default):
    python benchmark/run_experiment_b.py

Authorized run (owner go-ahead required):
    python benchmark/run_experiment_b.py --run-rank --evaluate
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent                      # benchmark/
REPO_ROOT = HERE.parent                                     # repo root

CONFIG_DIR = HERE / "configs" / "experiment_b"
BASELINE_TEMPLATE = CONFIG_DIR / "baseline_docking_score.yaml"
PRODUCTION_TEMPLATE = CONFIG_DIR / "dock2md_production.yaml"

BASELINE_ARM = "baseline"
PRODUCTION_ARM = "dock2md"
ARMS = (BASELINE_ARM, PRODUCTION_ARM)

#: DD-230/DD-231: each arm's ordering column. Verified against real
#: `dock2md rank` output, not assumed: `docking_score` is a BASE column
#: (present in both files), `aggregate_rank_value` exists only for the
#: production arm's aggregate strategy.
SCORE_COLUMNS = {
    BASELINE_ARM: "docking_score",
    PRODUCTION_ARM: "aggregate_rank_value",
}

#: Both arms order ascending (smaller is better). See the module docstring.
LOWER_IS_BETTER_ARMS = (BASELINE_ARM, PRODUCTION_ARM)

#: Only the production arm gets `--receptor`; for the baseline it is provably
#: inert. See the module docstring for the trace and the measurement.
ARMS_NEEDING_RECEPTOR = (PRODUCTION_ARM,)


def _load_experiment_a():
    """
    Import `run_experiment_a.py` by path to REUSE its front-end helpers.

    `benchmark/` is a directory of standalone scripts, not an importable
    package, so a normal `import` cannot reach them. The same by-path pattern
    is already used by `tests/unit/test_benchmark_arm_invariants.py` to reach
    `evaluate_enrichment.py`.

    Reusing rather than copying is deliberate: `discover_targets`,
    `extract_gate_evidence`, `extract_receptor_path` and `instantiate_config`
    encode rules (which frozen files must exist; that the receptor comes from
    the frozen manifest's own provenance rather than a re-derived convention)
    that must be identical across both experiments. A second copy would be a
    second thing to keep in sync, and the failure mode of drift here is a
    silently different gate-evidence set between A and B.
    """
    spec = importlib.util.spec_from_file_location(
        "run_experiment_a", HERE / "run_experiment_a.py")
    module = importlib.util.module_from_spec(spec)
    # Register before exec so dataclass/annotation resolution can find it,
    # exactly as the arm-invariant tests do for evaluate_enrichment.
    sys.modules["run_experiment_a"] = module
    spec.loader.exec_module(module)
    return module


A = _load_experiment_a()

REFERENCE_ID = A.REFERENCE_ID
REFERENCE_PLACEHOLDER = A.REFERENCE_PLACEHOLDER
DEFAULT_CAMPAIGN_ROOT = A.DEFAULT_CAMPAIGN_ROOT
CANDIDATE_POOL_FILENAME = A.CANDIDATE_POOL_FILENAME


# --------------------------------------------------------------------------
# Config instantiation
# --------------------------------------------------------------------------

def _declares_reference(text: str) -> bool:
    """Is `reference_compound` live config, ignoring comments?"""
    stripped = "\n".join(line.split("#")[0] for line in text.splitlines())
    return "reference_compound" in stripped


def instantiate_config(template: Path, reference_sdf: Path, out_cfg: Path) -> None:
    """
    Write one per-target rank config from a shipped template.

    Two legitimate template shapes, and the difference is scientific rather
    than cosmetic:

    * WITH `reference_compound.pose: REPLACE_ME/crystal_ligand.sdf`
      (`dock2md_production.yaml`) -- the placeholder is substituted with that
      target's crystal reference ligand. A file PATH, not a scientific
      parameter; nothing else in the file moves.
    * WITHOUT any `reference_compound` (`baseline_docking_score.yaml`) -- the
      baseline ranks on the engine's own score and has no reference
      fingerprint to define. Copied verbatim.

    A template that declares a live `reference_compound` but carries no
    placeholder is template drift and is refused rather than silently written
    with a `REPLACE_ME` path still in it -- the failure that would otherwise
    surface as a confusing "file not found" during an authorized run.

    This is deliberately NOT `run_experiment_a.instantiate_config`, which
    requires the placeholder and therefore raises on the baseline template.
    """
    text = template.read_text(encoding="utf-8")
    if REFERENCE_PLACEHOLDER in text:
        text = text.replace(REFERENCE_PLACEHOLDER, str(reference_sdf))
    elif _declares_reference(text):
        raise RuntimeError(
            f"{template}: declares `reference_compound` but carries no "
            f"{REFERENCE_PLACEHOLDER!r} placeholder. The template has drifted; "
            f"refusing rather than writing a config with an unresolved reference."
        )
    out_cfg.parent.mkdir(parents=True, exist_ok=True)
    out_cfg.write_text(text, encoding="utf-8")


def rank_command(cfg: Path, interactions: Path, out_csv: Path,
                 receptor: Path | None) -> list[str]:
    """
    `dock2md rank` for one (target, arm).

    `receptor` is optional here, unlike Experiment A's always-receptor form,
    because the baseline arm neither reads nor needs one (module docstring).
    """
    cmd = [
        "dock2md", "rank",
        "--config", str(cfg),
        "--interactions", str(interactions),
        "-o", str(out_csv),
    ]
    if receptor is not None:
        cmd += ["--receptor", str(receptor)]
    cmd.append("--overwrite")
    return cmd


# --------------------------------------------------------------------------
# Manifest assembly for evaluate_enrichment.py
# --------------------------------------------------------------------------

def load_reference_path_check(path: Path, targets: list[str]) -> dict[str, float]:
    """
    DD-232's reference-path consistency check, per target: the Jaccard between
    the reference fingerprint and the crystal pose processed through the
    library's own path. Must be 1.0 exactly; anything else voids the target.

    A target absent from the report is refused, not assumed to pass.
    """
    data = json.loads(path.read_text(encoding="utf-8"))
    missing = [t for t in targets if t not in data]
    if missing:
        raise ValueError(
            f"{path}: no reference-path consistency result for {missing}. "
            f"DD-232 makes this check a prerequisite for every target."
        )
    return {t: float(data[t]) for t in targets}


def build_manifest(targets: list[str], campaign_root: Path, out_dir: Path,
                   void_targets: dict[str, float] | None = None) -> dict:
    void_targets = void_targets or {}
    entries = []
    for t in targets:
        if t in void_targets:
            continue
        td = campaign_root / t
        ev = A.extract_gate_evidence(td)
        entries.append({
            "target_id": t,
            "engine": "vina",
            "arms": {
                BASELINE_ARM: str(out_dir / f"{t}_baseline_final_ranking.csv"),
                PRODUCTION_ARM: str(out_dir / f"{t}_dock2md_final_ranking.csv"),
            },
            # DD-230: the two arms rank on DIFFERENT columns, so the ordering
            # is declared per arm rather than once globally.
            "score_columns": dict(SCORE_COLUMNS),
            # Both arms order ascending. NOT Experiment A's `[]`.
            "lower_is_better_arms": list(LOWER_IS_BETTER_ARMS),
            "labels": str(td / "labels.csv"),
            "redock_rmsd_A": ev["redock_rmsd_A"],
            "coverage": ev["coverage"],
            "reference_feature_count": ev["reference_feature_count"],
            # Declared, so spec §3.0's reference exclusion holds for BOTH arms
            # -- including the baseline, whose ranking CSV carries no
            # `is_reference_compound` marker because it configures no
            # reference. The reference is still in the library and would
            # otherwise be scored as an ordinary compound.
            "reference_id": REFERENCE_ID,
            "frozen_dataset": {
                "root": str(td),
                "checksums": str(td / "checksums.sha256"),
            },
        })
    manifest = {"experiment": "B", "targets": entries}
    if void_targets:
        # DD-232: void, not silently dropped -- recorded with the value that
        # voided it. evaluate_enrichment.py ignores this key; it is for the
        # reader and the Methods.
        manifest["void_targets"] = {
            t: {"reference_path_jaccard": j,
                "reason": "DD-232 reference-path consistency check != 1.0"}
            for t, j in sorted(void_targets.items())
        }
    return manifest


# --------------------------------------------------------------------------
# Orchestration
# --------------------------------------------------------------------------

def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(
        description="Experiment B (final benchmark) front-end: instantiate the "
                    "baseline/dock2md rank configs, run `dock2md rank` per arm, "
                    "build the manifest for benchmark/evaluate_enrichment.py. "
                    "Defaults to --dry-run.",
    )
    p.add_argument("--campaign-root", type=Path, default=DEFAULT_CAMPAIGN_ROOT,
                   help="Frozen DEKOIS dataset root (WSL path).")
    p.add_argument("--out", type=Path, default=HERE / "experiment_b_output",
                   help="Where per-target configs, ranking CSVs and the manifest go.")
    p.add_argument("--targets", nargs="+", default=None,
                   help="Targets to run (default: the full_screen_pool from "
                        "<campaign-root>/EXPANDED_CANDIDATE_POOL.json, the same "
                        "authoritative list campaign.py / build_library.py use).")
    p.add_argument("--dry-run", action="store_true",
                   help="Discover inputs, substitute configs, print plan + manifest. "
                        "Execute NEITHER rank NOR evaluate. This is already the "
                        "behaviour without --run-rank; stating it together with "
                        "--run-rank is refused.")
    p.add_argument("--run-rank", action="store_true",
                   help="Actually run `dock2md rank` for both arms. REQUIRES owner "
                        "authorization to start Experiment B.")
    p.add_argument("--evaluate", action="store_true",
                   help="Also invoke evaluate_enrichment.py. REQUIRES explicit owner "
                        "authorization -- this is the enrichment analysis.")
    p.add_argument("--reference-path-check", type=Path, default=None,
                   help="JSON {target_id: jaccard} from DD-232's reference-path "
                        "consistency check. Required with --evaluate; a target "
                        "whose value is not exactly 1.0 is void and excluded.")
    args = p.parse_args(argv)

    if args.dry_run and args.run_rank:
        print("REFUSED: --dry-run and --run-rank contradict each other.",
              file=sys.stderr)
        return 2
    args.dry_run = not args.run_rank
    if args.evaluate and not args.run_rank:
        print("REFUSED: --evaluate requires --run-rank (ranking CSVs must exist "
              "before enrichment).", file=sys.stderr)
        return 2
    if args.evaluate and args.reference_path_check is None:
        print("REFUSED: --evaluate requires --reference-path-check. DD-232 makes "
              "the reference-path consistency check a prerequisite for the "
              "Experiment B run; there is no enrichment analysis without it.",
              file=sys.stderr)
        return 2

    campaign_root = args.campaign_root.resolve()
    out_dir = args.out.resolve()
    out_dir.mkdir(parents=True, exist_ok=True)

    if args.targets is None:
        pool_path = campaign_root / CANDIDATE_POOL_FILENAME
        if not pool_path.exists():
            print(f"REFUSED: no --targets given and {pool_path} not found "
                  f"(cannot determine the authoritative target list).", file=sys.stderr)
            return 2
        args.targets = A.load_default_targets(campaign_root)

    for f in (BASELINE_TEMPLATE, PRODUCTION_TEMPLATE):
        if not f.exists():
            print(f"REFUSED: missing rank template {f}", file=sys.stderr)
            return 2

    targets = A.discover_targets(campaign_root, tuple(args.targets))
    if not targets:
        print("REFUSED: no complete targets discovered.", file=sys.stderr)
        return 2
    print(f"Experiment B targets ({len(targets)}): {targets}")
    print("  (COX-2 / 1CX2 retains its reference-quality waiver, "
          "never reclassified by any result)\n")

    plan = []
    for t in targets:
        td = campaign_root / t
        try:
            receptor = A.extract_receptor_path(td)
        except RuntimeError as exc:
            print(f"REFUSED: {t}: {exc}", file=sys.stderr)
            return 2
        ref_sdf = td / f"{t}_ref.sdf"

        baseline_cfg = out_dir / f"{t}_baseline.yaml"
        production_cfg = out_dir / f"{t}_dock2md.yaml"
        instantiate_config(BASELINE_TEMPLATE, ref_sdf, baseline_cfg)
        instantiate_config(PRODUCTION_TEMPLATE, ref_sdf, production_cfg)

        interactions = td / "screen_out" / "interactions.csv"
        baseline_csv = out_dir / f"{t}_baseline_final_ranking.csv"
        production_csv = out_dir / f"{t}_dock2md_final_ranking.csv"

        cmd_baseline = rank_command(
            baseline_cfg, interactions, baseline_csv,
            receptor if BASELINE_ARM in ARMS_NEEDING_RECEPTOR else None)
        cmd_production = rank_command(
            production_cfg, interactions, production_csv,
            receptor if PRODUCTION_ARM in ARMS_NEEDING_RECEPTOR else None)
        plan.append((t, cmd_baseline, cmd_production))

    void_targets: dict[str, float] = {}
    if args.reference_path_check is not None:
        try:
            jaccards = load_reference_path_check(args.reference_path_check, targets)
        except (OSError, ValueError) as exc:
            print(f"REFUSED: {exc}", file=sys.stderr)
            return 2
        void_targets = {t: j for t, j in jaccards.items() if j != 1.0}
        for t, j in sorted(void_targets.items()):
            print(f"VOID (DD-232): {t}: reference-path Jaccard {j} != 1.0 -- excluded.")
    manifest = build_manifest(targets, campaign_root, out_dir, void_targets)
    manifest_path = out_dir / "manifest_experiment_b.json"
    manifest_path.write_text(json.dumps(manifest, indent=2), encoding="utf-8")

    print("=== Per-target rank commands (baseline = docking score; "
          "dock2md = weighted rank sum) ===")
    for t, cb, cp in plan:
        ev = A.extract_gate_evidence(campaign_root / t)
        print(f"\n[{t}]  redock_RMSD={ev['redock_rmsd_A']} A  coverage={ev['coverage']}  "
              f"ref_features={ev['reference_feature_count']}")
        print("  baseline:", " ".join(cb))
        print("  dock2md: ", " ".join(cp))
    print(f"\nManifest written: {manifest_path}")
    print("  score_columns: " + json.dumps(SCORE_COLUMNS))
    print(f"  lower_is_better_arms: {list(LOWER_IS_BETTER_ARMS)}")
    print("  (verify it points at the frozen checksums; evaluate_enrichment.py "
          "re-checks them with --require-frozen-dataset.)\n")

    if args.dry_run:
        print("DRY-RUN: no `dock2md rank` and no `evaluate_enrichment.py` executed. "
              "Pass --run-rank (and, separately, --evaluate) only with owner "
              "authorization to start/analyse Experiment B.")
        return 0

    for t, cb, cp in plan:
        print(f"\n[{t}] running baseline + dock2md ...")
        for name, cmd in ((BASELINE_ARM, cb), (PRODUCTION_ARM, cp)):
            print(f"  $ {' '.join(cmd)}")
            rc = __import__("subprocess").run(cmd, check=False).returncode
            if rc != 0:
                print(f"REFUSED: {name} rank failed (rc={rc}) for {t}", file=sys.stderr)
                return 2

    if not args.evaluate:
        print("\nRank CSVs written. Enrichment NOT computed (pass --evaluate with "
              "owner authorization).")
        return 0

    eval_cmd = [
        sys.executable, str(HERE / "evaluate_enrichment.py"),
        "--manifest", str(manifest_path),
        "--experiment", "B",
        "-o", str(out_dir / "report_experiment_b.json"),
        "--require-frozen-dataset",
        # No --score-column: the manifest declares `score_columns` per arm
        # (DD-230), because no single column is correct for both of B's arms.
    ]
    print(f"\n$ {' '.join(eval_cmd)}")
    rc = __import__("subprocess").run(eval_cmd, check=False).returncode
    return rc


if __name__ == "__main__":
    raise SystemExit(main())
