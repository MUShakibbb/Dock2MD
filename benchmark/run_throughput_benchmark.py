"""
run_throughput_benchmark.py

A controlled timing of `dock2md dock` and `dock2md screen` on one real
DEKOIS target, through the CLI, on the source tree it is run from. It is the
executed form of the protocol EV-LIMIT-018 recommends: two library scales,
stage-separated timing, the per-stage figures the package records about
itself beside wall-clock and CPU time measured from outside.

It reuses the DEKOIS campaign's frozen docking settings (Vina, box padding
4 around the crystal ligand, embedding seed 20260820) so the timings describe
the same work the campaign did.

What is timed, per library scale (a subset and the full library):

  dock            `dock2md dock`, once (docking is the expensive stage)
  screen, 1 pose  `dock2md screen`, the top pose of each compound, repeated
  screen, 9 poses `dock2md screen --pose 1-9`, repeated

Nothing here chooses the worker count for the package: `--workers` is passed
through from the command line.

Usage
-----
    python benchmark/run_throughput_benchmark.py \
        --target-dir <campaign>/thrombin --receptor <thrombin_protein.pdb> \
        --work <scratch dir> --workers 8 --output <result.json>
"""

from __future__ import annotations

import argparse
import json
import os
import platform
import resource
import statistics
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent

# The DEKOIS campaign's frozen docking settings (campaign.py).
ENGINE = "vina"
BOX_PADDING = 4
EMBED_SEED = 20260820
REFERENCE_ID = "REFLIG"


def run_timed(cmd: list[str], env: dict, log_path: Path) -> dict:
    """Run one command; wall clock from outside, CPU time from the children's rusage."""
    load_before = os.getloadavg()
    before = resource.getrusage(resource.RUSAGE_CHILDREN)
    start = time.perf_counter()
    with log_path.open("w", encoding="utf-8") as log:
        completed = subprocess.run(cmd, env=env, stdout=log, stderr=subprocess.STDOUT, check=False)
    wall = time.perf_counter() - start
    after = resource.getrusage(resource.RUSAGE_CHILDREN)
    return {
        "command": cmd,
        "exit_code": completed.returncode,
        "wall_s": wall,
        "user_s": after.ru_utime - before.ru_utime,
        "sys_s": after.ru_stime - before.ru_stime,
        "load_average_before": list(load_before),
        "log": str(log_path),
    }


def docked_dir(poses_root: Path) -> Path:
    """The directory `dock2md dock` wrote its `*_out.pdbqt` files under."""
    hits = sorted(poses_root.rglob("*_out.pdbqt"))
    if not hits:
        raise SystemExit(f"error: no *_out.pdbqt under {poses_root}; docking wrote nothing")
    # One sub-directory per compound under one batch directory, or the files side by side.
    per_compound = len({h.parent for h in hits}) == len(hits) and len(hits) > 1
    return hits[0].parent.parent if per_compound else hits[0].parent


def count_models(docking_dir: Path) -> tuple[int, int]:
    files = sorted(docking_dir.rglob("*_out.pdbqt"))
    models = sum(sum(1 for line in f.open(encoding="utf-8", errors="replace") if line.startswith("MODEL"))
                 for f in files)
    return len(files), models


def manifest_stages(out_dir: Path) -> dict:
    path = out_dir / "run_manifest.json"
    if not path.is_file():
        return {}
    manifest = json.loads(path.read_text(encoding="utf-8"))
    interactions = manifest.get("interactions_stage") or {}
    fingerprint = manifest.get("fingerprint_stage") or {}
    return {
        "funnel": manifest.get("funnel"),
        "interactions_stage_s": interactions.get("stage_timings_seconds"),
        "fingerprint_stage_s": fingerprint.get("stage_timings_seconds"),
        "dock2md_git_commit": (manifest.get("provenance") or {}).get("dock2md_git_commit"),
    }


def summarise(values: list[float]) -> dict:
    return {"n": len(values), "mean": statistics.fmean(values), "median": statistics.median(values),
            "stdev": statistics.stdev(values) if len(values) > 1 else None,
            "min": min(values), "max": max(values)}


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Controlled dock + screen timing (EV-LIMIT-018).")
    parser.add_argument("--target-dir", type=Path, required=True,
                        help="campaign target directory holding library.smi and <target>_ref.sdf")
    parser.add_argument("--receptor", type=Path, required=True)
    parser.add_argument("--work", type=Path, required=True, help="scratch directory for all outputs")
    parser.add_argument("--workers", type=int, required=True)
    parser.add_argument("--subset", type=int, default=100, help="compounds in the small library (reference included)")
    parser.add_argument("--screen-repeats", type=int, default=3)
    parser.add_argument("--multipose-repeats", type=int, default=2)
    parser.add_argument("--scales", nargs="+", default=["subset", "full"], choices=["subset", "full"])
    parser.add_argument("--reuse-docking", action="store_true",
                        help="skip `dock` for a scale whose poses directory already holds docked files "
                             "(to re-time screening alone; the dock timing is then absent)")
    parser.add_argument("--python", type=Path, default=Path(sys.executable))
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args(argv)

    target = args.target_dir.name
    library = args.target_dir / "library.smi"
    reference = args.target_dir / f"{target}_ref.sdf"
    for needed in (library, reference, args.receptor):
        if not needed.is_file():
            raise SystemExit(f"error: {needed} not found")

    args.work.mkdir(parents=True, exist_ok=True)
    rows = [line for line in library.read_text(encoding="utf-8").splitlines() if line.strip()]
    reference_rows = [r for r in rows if REFERENCE_ID in r.upper().split()]
    if len(reference_rows) != 1:
        raise SystemExit(f"error: expected one {REFERENCE_ID} row in {library}, found {len(reference_rows)}")
    others = [r for r in rows if r not in reference_rows]
    libraries = {}
    if "subset" in args.scales:
        small = args.work / "library_subset.smi"
        small.write_text("\n".join(others[: args.subset - 1] + reference_rows) + "\n", encoding="utf-8")
        libraries["subset"] = small
    if "full" in args.scales:
        libraries["full"] = library

    env = dict(os.environ)
    env["PYTHONPATH"] = str(REPO / "src")
    env["PYTHONNOUSERSITE"] = "1"
    env["PATH"] = f"{args.python.parent}:{env.get('PATH', '')}"
    py = str(args.python)

    commit = subprocess.run(["git", "-C", str(REPO), "rev-parse", "--short", "HEAD"],
                            capture_output=True, text=True, check=False).stdout.strip()
    result: dict = {
        "target": target, "workers": args.workers, "source_tree": str(REPO), "git_commit": commit,
        "python": py, "platform": platform.platform(), "cpu_count": os.cpu_count(),
        "started": time.strftime("%Y-%m-%dT%H:%M:%S%z"), "scales": {},
    }

    def save() -> None:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="utf-8")

    for scale, lib in libraries.items():
        scale_dir = args.work / scale
        scale_dir.mkdir(exist_ok=True)
        compounds = sum(1 for line in lib.read_text(encoding="utf-8").splitlines() if line.strip())
        entry: dict = {"library": str(lib), "compounds": compounds}
        result["scales"][scale] = entry

        poses = scale_dir / "poses"
        if args.reuse_docking and any(poses.rglob("*_out.pdbqt")):
            print(f"[{scale}] dock: reusing {poses}", flush=True)
        else:
            print(f"[{scale}] dock: {compounds} compounds, {args.workers} workers", flush=True)
            entry["dock"] = run_timed(
                [py, "-m", "dock2md", "dock", "--receptor", str(args.receptor), "--ligands", str(lib),
                 "--autobox-ligand", str(reference), "--box-padding", str(BOX_PADDING),
                 "--engine", ENGINE, "--workers", str(args.workers), "--score-threshold", "1000",
                 "--embedding-seed", str(EMBED_SEED), "-o", str(poses), "--overwrite"],
                env, scale_dir / "dock.log")
            save()
            if entry["dock"]["exit_code"] != 0:
                print(f"[{scale}] dock FAILED (exit {entry['dock']['exit_code']}); see {entry['dock']['log']}", flush=True)
                continue
        docking = docked_dir(poses)
        docked, models = count_models(docking)
        entry["docked_compounds"], entry["docked_poses"] = docked, models
        if "dock" in entry:
            entry["dock"]["seconds_per_compound_wall"] = entry["dock"]["wall_s"] / docked
            print(f"[{scale}] dock: {entry['dock']['wall_s']:.0f} s wall", flush=True)
        print(f"[{scale}] {docked} docked compounds, {models} poses", flush=True)

        for label, extra, repeats in (("screen_top_pose", [], args.screen_repeats),
                                      ("screen_all_poses", ["--pose", "1-9"], args.multipose_repeats)):
            runs = []
            for i in range(1, repeats + 1):
                out = scale_dir / f"{label}_r{i}"
                run = run_timed(
                    [py, "-m", "dock2md", "screen", "--receptor", str(args.receptor),
                     "--docking", str(docking), "--engine", ENGINE, *extra,
                     "--reference-id", REFERENCE_ID, "--reference-pose", "1",
                     "--summary-bundle", "--run-manifest", "--feature-schema-output",
                     "-o", str(out), "--overwrite"],
                    env, scale_dir / f"{label}_r{i}.log")
                run.update(manifest_stages(out))
                runs.append(run)
                entry[label] = {"runs": runs}
                save()
                funnel = run.get("funnel") or {}
                print(f"[{scale}] {label} r{i}: exit {run['exit_code']}, {run['wall_s']:.1f} s wall, "
                      f"{funnel.get('reconstruction_success_count')} poses", flush=True)
            good = [r for r in runs if r["exit_code"] == 0 and r.get("funnel")]
            if good:
                poses_ok = good[0]["funnel"]["reconstruction_success_count"]
                entry[label]["poses"] = poses_ok
                entry[label]["wall_s"] = summarise([r["wall_s"] for r in good])
                entry[label]["wall_s_per_pose"] = summarise([r["wall_s"] / poses_ok for r in good])
                for stage in ("reconstruction", "plip"):
                    entry[label][f"{stage}_s_per_pose"] = summarise(
                        [r["interactions_stage_s"][stage] / poses_ok for r in good])
            save()

    result["finished"] = time.strftime("%Y-%m-%dT%H:%M:%S%z")
    save()
    print("done:", args.output, flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
