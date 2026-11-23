"""
harvest_screen_timings.py

Read-only harvest of the per-stage timings that `dock2md screen` already
writes into `run_manifest.json`, across a campaign directory holding one
sub-directory per target. No docking, reconstruction or PLIP is run here:
every number is one the package recorded about its own real run.

Addresses EV-LIMIT-018 for the interaction-screening stages only. Docking
wall time is not in the manifest and is not reported.

What the timings are: `StageTimer` accumulates `time.perf_counter()` around
each pose's reconstruction and PLIP call in the parent process, so a stage
total is wall-clock seconds summed over poses, on one core.

Usage
-----
    python benchmark/harvest_screen_timings.py <campaign_root> \
        --output benchmark/data/throughput/screen_stage_timings.json
"""

from __future__ import annotations

import argparse
import json
import statistics
import sys
from pathlib import Path

# The three `screen` output directories a target may hold, and what ran.
RUN_KINDS = {
    "screen_out": "Vina, one pose per compound",
    "screen_out_multipose": "Vina, all poses per compound",
    "gnina_screen_out": "GNINA, one pose per compound",
}
STAGES = ("reconstruction", "plip")


def _read_run(manifest_path: Path) -> dict | None:
    """One run's counts and stage seconds, or None if it carries no timings."""
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    interactions = manifest.get("interactions_stage") or {}
    timings = interactions.get("stage_timings_seconds") or {}
    if not all(stage in timings for stage in STAGES):
        return None
    funnel = manifest.get("funnel") or {}
    poses = funnel.get("reconstruction_success_count")
    if not poses:
        return None
    provenance = manifest.get("provenance") or {}
    fingerprint = (manifest.get("fingerprint_stage") or {}).get("stage_timings_seconds") or {}
    return {
        "compounds": funnel.get("discovered_compound_count"),
        "poses_discovered": funnel.get("discovered_pose_count"),
        "poses_reconstructed": poses,
        "poses_plip_ok": funnel.get("plip_success_count"),
        "reconstruction_s": timings["reconstruction"],
        "plip_s": timings["plip"],
        "fingerprint_s": sum(fingerprint.values()),
        "docking_engine": interactions.get("docking_engine"),
        "dock2md_git_commit": provenance.get("dock2md_git_commit"),
        "cpu_count": provenance.get("cpu_count"),
        "platform": provenance.get("platform"),
    }


def _describe(values: list[float]) -> dict:
    return {
        "n": len(values),
        "mean": statistics.fmean(values),
        "median": statistics.median(values),
        "stdev": statistics.stdev(values) if len(values) > 1 else None,
        "min": min(values),
        "max": max(values),
    }


def harvest(root: Path) -> dict:
    runs: dict[str, dict[str, dict]] = {kind: {} for kind in RUN_KINDS}
    skipped: list[str] = []
    for target_dir in sorted(p for p in root.iterdir() if p.is_dir()):
        for kind in RUN_KINDS:
            manifest_path = target_dir / kind / "run_manifest.json"
            if not manifest_path.is_file():
                continue
            run = _read_run(manifest_path)
            if run is None:
                skipped.append(f"{target_dir.name}/{kind}")
            else:
                runs[kind][target_dir.name] = run

    summary = {}
    for kind, per_target in runs.items():
        if not per_target:
            continue
        rows = list(per_target.values())
        poses = sum(r["poses_reconstructed"] for r in rows)
        stage_totals = {s: sum(r[f"{s}_s"] for r in rows) for s in STAGES}
        total_s = sum(stage_totals.values()) + sum(r["fingerprint_s"] for r in rows)
        summary[kind] = {
            "what_ran": RUN_KINDS[kind],
            "targets": len(rows),
            "poses": poses,
            "total_stage_seconds": total_s,
            "pooled_seconds_per_pose": total_s / poses,
            "pooled_poses_per_hour_one_core": 3600.0 * poses / total_s,
            "stage_share": {s: stage_totals[s] / total_s for s in STAGES},
            # Per-target seconds per pose: the spread between targets.
            "per_target_seconds_per_pose": {
                s: _describe([r[f"{s}_s"] / r["poses_reconstructed"] for r in rows])
                for s in STAGES
            },
            "dock2md_git_commits": sorted({str(r["dock2md_git_commit"]) for r in rows}),
            "cpu_counts": sorted({str(r["cpu_count"]) for r in rows}),
        }
    return {"campaign_root": str(root), "summary": summary, "runs": runs,
            "manifests_without_timings": skipped}


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[1])
    parser.add_argument("campaign_root", type=Path)
    parser.add_argument("--output", type=Path, default=None)
    args = parser.parse_args(argv)
    if not args.campaign_root.is_dir():
        print(f"error: {args.campaign_root} is not a directory", file=sys.stderr)
        return 2

    result = harvest(args.campaign_root)
    if not result["summary"]:
        print("error: no run_manifest.json with stage timings found", file=sys.stderr)
        return 1
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="utf-8")

    for kind, s in result["summary"].items():
        per = s["per_target_seconds_per_pose"]
        print(f"{kind} ({s['what_ran']}): {s['targets']} targets, {s['poses']} poses")
        print(f"  pooled {s['pooled_seconds_per_pose']:.3f} s/pose, "
              f"{s['pooled_poses_per_hour_one_core']:.0f} poses/hour on one core")
        for stage in STAGES:
            d = per[stage]
            print(f"  {stage:<15} share {s['stage_share'][stage]:.1%}  per-target s/pose: "
                  f"median {d['median']:.3f}  mean {d['mean']:.3f}  "
                  f"sd {d['stdev']:.3f}  min {d['min']:.3f}  max {d['max']:.3f}")
        print(f"  commits: {', '.join(s['dock2md_git_commits'])}")
    if result["manifests_without_timings"]:
        print("no timings in:", ", ".join(result["manifests_without_timings"]))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
