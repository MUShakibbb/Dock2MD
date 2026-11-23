"""
run_experiment_a.py -- Experiment A (Geometry ablation) front-end for the DEKOIS ranking benchmark.

WHAT THIS IS
------------
`benchmark/evaluate_enrichment.py` is the frozen evaluation *script* (spec
docs/BENCHMARK_EVALUATION_SPEC.md). It consumes, per target, a set of
**ranking CSVs** (one per arm) plus a manifest describing labels and gate
evidence, and emits the enrichment report. What it does NOT do is *produce*
those ranking CSVs or the manifest.

That production step is Experiment A's front-end, and it is this script:

  1. Instantiate the per-target rank configs from the template YAMLs
     (benchmark/configs/experiment_a/{g0_geometry_off,g1_geometry_on}.yaml).
     The only per-target edit is substituting the target's crystal reference
     ligand into `reference_compound.pose` -- a file PATH, not a scientific
     parameter. The two arms differ by exactly that one geometry key, which
     is what makes g0 -> g1 a clean ablation (spec §0.2, §0.4).
  2. Run `dock2md rank` for each arm against the ONE frozen interactions.csv,
     producing final_ranking.csv per (target, arm).
  3. Assemble the manifest JSON that evaluate_enrichment.py consumes, pulling
     gate evidence straight from the frozen artifacts (step0 redock RMSD,
     coverage from the run manifest, reference fingerprint presence).
  4. Optionally invoke evaluate_enrichment.py.

WHAT IT IS NOT
--------------
- It does NOT dock. Docking/PLIP ran once, frozen (spec §0.3).
- It does NOT modify the frozen dataset. It only READS interactions.csv and
  WRITES new ranking CSVs (a derived, re-rankable artifact) -- re-ranking the
  one frozen dataset is the entire point of §0.3.
- It does NOT change the target set, the g0/g1 configs' scientific content,
  or the Experiment B production config (0.40/0.60, geometry commented out).
- It does NOT execute Experiment A by default.

EXECUTION GATE
--------------
Running `dock2md rank` (both arms) and `evaluate_enrichment.py` IS the
execution of Experiment A. Per the owner's standing rules, Geometry stays OFF
in the dataset and Experiment A is not started without explicit authorization,
and the enrichment numbers are not computed without explicit ask. Therefore
this script defaults to --dry-run: it discovers inputs, substitutes the
configs, writes the per-target configs, prints the exact commands and the
assembled manifest, but executes NEITHER rank NOR evaluate. Pass --run-rank
and/or --evaluate only when the owner has explicitly authorized that step.

The target set defaults to the full frozen 21-target pool
(POOL["full_screen_pool"] in <campaign-root>/EXPANDED_CANDIDATE_POOL.json,
the same authoritative list campaign.py / build_library.py read), overridable
with --targets. COX-2 keeps its documented reference-quality waiver and is
never dropped on the basis of any result.

Usage (dry-run, default):
    python benchmark/run_experiment_a.py

Authorized run (owner go-ahead required):
    python benchmark/run_experiment_a.py --run-rank --evaluate
"""

from __future__ import annotations

import os
import argparse
import csv
import json
import subprocess
import sys
from pathlib import Path

# Data layout root; override off this machine (issue #119).
DATA_ROOT = Path(os.environ.get("DOCK2MD_DATA_ROOT", "/mnt/d/Research_works/Dock2MD"))

# --------------------------------------------------------------------------
# Defaults. This script is intended to run inside the Dock2MD WSL worktree,
# where `dock2md` and the repo live. Paths therefore default to WSL form.
# --------------------------------------------------------------------------
HERE = Path(__file__).resolve().parent                      # benchmark/
REPO_ROOT = HERE.parent                                     # repo root
CONFIG_DIR = HERE / "configs" / "experiment_a"
EXPERIMENT_B_CONFIG = HERE / "configs" / "experiment_b" / "dock2md_production.yaml"

# Frozen dataset root (WSL mount of the Windows data drive). Override with
# --campaign-root if the mount point differs.
DEFAULT_CAMPAIGN_ROOT = DATA_ROOT / "benchmark_data/campaign/DEKOIS"

# The frozen candidate pool JSON, same file campaign.py and build_library.py
# read as authoritative. Single source of truth for the target list so it
# cannot drift between this script and the data-generation scripts.
CANDIDATE_POOL_FILENAME = "EXPANDED_CANDIDATE_POOL.json"


def load_default_targets(campaign_root: Path) -> list[str]:
    """Read the authoritative target list (POOL["full_screen_pool"]) the same
    way campaign.py / build_library.py do. No --targets override in place."""
    pool_path = campaign_root / CANDIDATE_POOL_FILENAME
    pool = json.loads(pool_path.read_text(encoding="utf-8"))
    return list(pool["full_screen_pool"])

# The one placeholder the templates carry. It is a path, substituted per target
# with that target's crystal reference ligand; nothing else in the file moves.
REFERENCE_PLACEHOLDER = "REPLACE_ME/crystal_ligand.sdf"
REFERENCE_ID = "REFLIG"


# --------------------------------------------------------------------------
# Input discovery + gate-evidence extraction (all READ-ONLY on frozen artifacts)
# --------------------------------------------------------------------------

def discover_targets(campaign_root: Path, requested: tuple[str, ...]) -> list[str]:
    """Return the requested targets that actually have a complete frozen set."""
    present = []
    for t in requested:
        d = campaign_root / t
        needed = [
            d / f"{t}_ref.sdf",
            d / "labels.csv",
            d / "step0_redock" / "validation_report.json",
            d / "screen_out" / "interactions.csv",
            d / "screen_out" / "interactions.summary.csv",
            d / "screen_out" / "run_manifest.json",
            d / "checksums.sha256",
        ]
        missing = [str(p) for p in needed if not p.exists()]
        if missing:
            print(f"WARNING: target {t} incomplete, skipping: {missing}", file=sys.stderr)
            continue
        present.append(t)
    return present


def extract_gate_evidence(target_dir: Path) -> dict:
    """Pull §6.1 gate evidence straight from the frozen artifacts."""
    # gate 1: top-scored redock RMSD
    redock = json.loads(
        (target_dir / "step0_redock" / "validation_report.json").read_text(encoding="utf-8")
    )
    redock_rmsd = float(redock["top_scored_rmsd"])

    # gate 2: coverage = reconstructed / discovered (funnel)
    manifest = json.loads(
        (target_dir / "screen_out" / "run_manifest.json").read_text(encoding="utf-8")
    )
    funnel = manifest["funnel"]
    discovered = funnel["discovered_compound_count"]
    reconstructed = funnel["reconstruction_success_count"]
    coverage = reconstructed / discovered if discovered else 0.0

    # gate 3: reference fingerprint non-empty -> count distinct interaction
    # types the reference (REFLIG) actually exhibits in interactions.csv.
    n_types = _reference_interaction_type_count(target_dir / "screen_out" / "interactions.csv")

    return {
        "redock_rmsd_A": round(redock_rmsd, 4),
        "coverage": round(coverage, 6),
        "reference_feature_count": n_types,
    }


def extract_receptor_path(target_dir: Path) -> Path:
    """
    DD-187: the g0/g1 templates' `reference_compound.pose` form needs the
    workflow's receptor at rank time to resolve the reference fingerprint
    (`reference_resolution.py`). The frozen dataset itself carries no
    receptor artifact, but `screen_out/run_manifest.json` -- covered by
    `checksums.sha256` -- records the exact `--receptor` argument the
    original `screen` invocation used to produce this dataset (its
    `provenance.command_line`). Read it from there rather than re-deriving
    a path convention: this makes the ranking receptor provably the same
    file that produced the frozen poses, not a second, driftable guess.
    """
    manifest_path = target_dir / "screen_out" / "run_manifest.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    command_line = manifest.get("provenance", {}).get("command_line")
    if not command_line:
        raise RuntimeError(
            f"{manifest_path}: no provenance.command_line recorded; cannot "
            f"determine the receptor used to produce this frozen dataset."
        )
    #
    # `split_command_line` is the read side of run_manifest's own
    # `shlex.join(sys.argv)` recording (DD-062B/DD-187): that storage
    # format is POSIX-quoted on every OS, including Windows. Imported
    # here rather than at module scope so this script stays runnable
    # (dry-run, --help) without the package.
    #
    from dock2md.run_manifest import split_command_line

    parts = split_command_line(command_line)
    if "--receptor" not in parts:
        raise RuntimeError(
            f"{manifest_path}: provenance.command_line has no --receptor "
            f"argument: {command_line!r}"
        )
    receptor = Path(parts[parts.index("--receptor") + 1])
    if not receptor.exists():
        raise RuntimeError(
            f"{manifest_path} names receptor {receptor}, but that file no "
            f"longer exists on disk. Refusing rather than guessing a "
            f"substitute path."
        )
    return receptor


def _reference_interaction_type_count(interactions_csv: Path) -> int:
    types: set[str] = set()
    with interactions_csv.open(newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            if row.get("identifier", "").strip().upper() == REFERENCE_ID:
                it = (row.get("interaction_type") or "").strip()
                if it:
                    types.add(it)
    return len(types)


# --------------------------------------------------------------------------
# Config instantiation (the only per-target edit: a reference-pose PATH)
# --------------------------------------------------------------------------

def instantiate_config(template: Path, reference_sdf: Path, out_cfg: Path) -> None:
    text = template.read_text(encoding="utf-8")
    if REFERENCE_PLACEHOLDER not in text:
        raise RuntimeError(
            f"{template}: expected placeholder {REFERENCE_PLACEHOLDER!r} in "
            f"reference_compound.pose; the template has drifted."
        )
    text = text.replace(REFERENCE_PLACEHOLDER, str(reference_sdf))
    out_cfg.parent.mkdir(parents=True, exist_ok=True)
    out_cfg.write_text(text, encoding="utf-8")


def rank_command(cfg: Path, interactions: Path, out_csv: Path, receptor: Path) -> list[str]:
    return [
        "dock2md", "rank",
        "--config", str(cfg),
        "--interactions", str(interactions),
        "-o", str(out_csv),
        "--receptor", str(receptor),
        "--overwrite",
    ]


# --------------------------------------------------------------------------
# Manifest assembly for evaluate_enrichment.py
# --------------------------------------------------------------------------

def build_manifest(targets: list[str], campaign_root: Path, out_dir: Path) -> dict:
    entries = []
    for t in targets:
        td = campaign_root / t
        ev = extract_gate_evidence(td)
        entries.append({
            "target_id": t,
            "engine": "vina",
            "arms": {
                "g0": str(out_dir / f"{t}_g0_final_ranking.csv"),
                "g1": str(out_dir / f"{t}_g1_final_ranking.csv"),
            },
            "labels": str(td / "labels.csv"),
            "redock_rmsd_A": ev["redock_rmsd_A"],
            "coverage": ev["coverage"],
            "reference_feature_count": ev["reference_feature_count"],
            "reference_id": REFERENCE_ID,
            "lower_is_better_arms": [],
            "frozen_dataset": {
                "root": str(td),
                "checksums": str(td / "checksums.sha256"),
            },
        })
    return {"experiment": "A", "targets": entries}


# --------------------------------------------------------------------------
# Orchestration
# --------------------------------------------------------------------------

def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(
        description="Experiment A (Geometry ablation) front-end: instantiate g0/g1 "
                    "rank configs, run `dock2md rank` per arm, build the manifest for "
                    "benchmark/evaluate_enrichment.py. Defaults to --dry-run.",
    )
    p.add_argument("--campaign-root", type=Path, default=DEFAULT_CAMPAIGN_ROOT,
                   help="Frozen DEKOIS dataset root (WSL path).")
    p.add_argument("--out", type=Path, default=HERE / "experiment_a_output",
                   help="Where per-target configs, ranking CSVs and the manifest go.")
    p.add_argument("--targets", nargs="+", default=None,
                   help="Targets to run (default: the full_screen_pool from "
                        "<campaign-root>/EXPANDED_CANDIDATE_POOL.json, the same "
                        "authoritative list campaign.py / build_library.py use).")
    p.add_argument("--dry-run", action="store_true", default=True,
                   help="Discover inputs, substitute configs, print plan + manifest. "
                        "Execute NEITHER rank NOR evaluate. (This is the default.)")
    p.add_argument("--run-rank", action="store_true",
                   help="Actually run `dock2md rank` for both arms. REQUIRES owner "
                        "authorization to start Experiment A.")
    p.add_argument("--evaluate", action="store_true",
                   help="Also invoke evaluate_enrichment.py. REQUIRES explicit owner "
                        "authorization -- this is the enrichment analysis.")
    args = p.parse_args(argv)

    if args.run_rank:
        args.dry_run = False
    if args.evaluate and not args.run_rank:
        print("REFUSED: --evaluate requires --run-rank (ranking CSVs must exist "
              "before enrichment).", file=sys.stderr)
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
        args.targets = load_default_targets(campaign_root)

    g0_tmpl = CONFIG_DIR / "g0_geometry_off.yaml"
    g1_tmpl = CONFIG_DIR / "g1_geometry_on.yaml"
    for f in (g0_tmpl, g1_tmpl):
        if not f.exists():
            print(f"REFUSED: missing rank template {f}", file=sys.stderr)
            return 2

    targets = discover_targets(campaign_root, tuple(args.targets))
    if not targets:
        print("REFUSED: no complete targets discovered.", file=sys.stderr)
        return 2
    print(f"Experiment A targets ({len(targets)}): {targets}")
    print("  (COX-2 / 1CX2 retains its reference-quality waiver, "
          "never reclassified by any result)\n")

    # 1) instantiate per-target configs (real writes; harmless path substitution)
    plan = []
    for t in targets:
        td = campaign_root / t
        try:
            receptor = extract_receptor_path(td)
        except RuntimeError as exc:
            print(f"REFUSED: {t}: {exc}", file=sys.stderr)
            return 2
        ref_sdf = td / f"{t}_ref.sdf"
        g0_cfg = out_dir / f"{t}_g0.yaml"
        g1_cfg = out_dir / f"{t}_g1.yaml"
        instantiate_config(g0_tmpl, ref_sdf, g0_cfg)
        instantiate_config(g1_tmpl, ref_sdf, g1_cfg)
        interactions = td / "screen_out" / "interactions.csv"
        g0_csv = out_dir / f"{t}_g0_final_ranking.csv"
        g1_csv = out_dir / f"{t}_g1_final_ranking.csv"
        cmd_g0 = rank_command(g0_cfg, interactions, g0_csv, receptor)
        cmd_g1 = rank_command(g1_cfg, interactions, g1_csv, receptor)
        plan.append((t, cmd_g0, cmd_g1))

    # 3) manifest (reads frozen gate evidence; no execution)
    manifest = build_manifest(targets, campaign_root, out_dir)
    manifest_path = out_dir / "manifest_experiment_a.json"
    manifest_path.write_text(json.dumps(manifest, indent=2), encoding="utf-8")

    # Report
    print("=== Per-target rank commands (g0 = geometry OFF, g1 = geometry ON) ===")
    for t, c0, c1 in plan:
        ev = extract_gate_evidence(campaign_root / t)
        print(f"\n[{t}]  redock_RMSD={ev['redock_rmsd_A']} A  coverage={ev['coverage']}  "
              f"ref_features={ev['reference_feature_count']}")
        print("  g0:", " ".join(c0))
        print("  g1:", " ".join(c1))
    print(f"\nManifest written: {manifest_path}")
    print("  (verify it points at the frozen checksums; evaluate_enrichment.py "
          "re-checks them with --require-frozen-dataset.)\n")

    if args.dry_run:
        print("DRY-RUN: no `dock2md rank` and no `evaluate_enrichment.py` executed. "
              "Pass --run-rank (and, separately, --evaluate) only with owner "
              "authorization to start/analyse Experiment A.")
        return 0

    # 2) execute rank (authorized)
    for t, c0, c1 in plan:
        print(f"\n[{t}] running g0 + g1 ...")
        for name, cmd in (("g0", c0), ("g1", c1)):
            print(f"  $ {' '.join(cmd)}")
            rc = subprocess.run(cmd, check=False).returncode
            if rc != 0:
                print(f"REFUSED: {name} rank failed (rc={rc}) for {t}", file=sys.stderr)
                return 2

    if not args.evaluate:
        print("\nRank CSVs written. Enrichment NOT computed (pass --evaluate with "
              "owner authorization).")
        return 0

    # 4) evaluate (authorized)
    eval_cmd = [
        "python", str(HERE / "evaluate_enrichment.py"),
        "--manifest", str(manifest_path),
        "--experiment", "A",
        "-o", str(out_dir / "report_experiment_a.json"),
        "--require-frozen-dataset",
        # DD-189: Experiment A's arms use `single` strategy with one metric
        # (interaction_similarity -> the `fingerprint_similarity` column),
        # so the raw metric IS the ordering -- unlike an aggregate strategy
        # (rank_sum/weighted_rank_sum), where `aggregate_rank_value` is the
        # ordering instead. --score-column has no default specifically so
        # this choice is always stated explicitly, never inherited.
        "--score-column", "fingerprint_similarity",
    ]
    print(f"\n$ {' '.join(eval_cmd)}")
    rc = subprocess.run(eval_cmd, check=False).returncode
    return rc


if __name__ == "__main__":
    raise SystemExit(main())
