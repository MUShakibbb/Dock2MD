#!/usr/bin/env python3
"""
DD-151/DD-157 controlled v1-vs-v2 experiment -- the 39 new runs.

Reads experiments/dd151_v1_v2_experiment_manifest.yaml (frozen, do not
edit during the campaign) and, for each new run it lists:
  1. generates that run's own YAML config on disk (same shape as the
     project's existing per-system configs, e.g. VAL-002's md_v1.yaml),
  2. invokes the real `dock2md md run <config> --nt 8` CLI,
  3. applies the predefined failure/retry policy (documented in the
     manifest's own footer, reproduced in `_classify_failure` below),
  4. writes per-run status to dd151_v1_v2_experiment_status.yaml,
     appending as it goes -- never mutating the frozen manifest.

Sequential, single machine, matching the project's own established
batch-script pattern (run_protocol_v1_batch5.py) -- no assumed
parallelism.

Launch from experiments/:
    nohup python3 run_dd151_v1_v2_experiment.py > dd151_nohup.log 2>&1 &

A `--dry-run` flag generates every config and prints the exact command
sequence without invoking `dock2md` at all -- run this first.
"""

from __future__ import annotations

import argparse
import os
import re
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path

import yaml

ENVBIN = "/home/mushakibbb/miniconda3/envs/dock2md/bin"
os.environ["PATH"] = ENVBIN + ":" + os.environ.get("PATH", "")
DM = os.path.join(ENVBIN, "dock2md")

HERE = Path(__file__).resolve().parent
MANIFEST_PATH = HERE / "dd151_v1_v2_experiment_manifest.yaml"
STATUS_PATH = HERE / "dd151_v1_v2_experiment_status.yaml"
QUEUE_LOG = HERE / "dd151_campaign_queue.log"

# The one scientific-failure signature this campaign must never
# auto-retry (both v1's and v2's EM convergence checks raise a message
# containing this exact substring -- see simulation_engine.py's
# `_check_em_convergence`/`_check_em_convergence_v2`).
_SCIENTIFIC_FAILURE_RE = re.compile(r"did not converge")


def ts() -> str:
    return datetime.now(timezone.utc).astimezone().isoformat(timespec="seconds")


def log(msg: str) -> None:
    line = f"{msg}\n"
    with open(QUEUE_LOG, "a") as f:
        f.write(line)
    sys.stdout.write(line)
    sys.stdout.flush()


def load_manifest() -> dict:
    return yaml.safe_load(MANIFEST_PATH.read_text())


def load_status() -> dict:
    if STATUS_PATH.exists():
        return yaml.safe_load(STATUS_PATH.read_text()) or {}
    return {}


def save_status(status: dict) -> None:
    STATUS_PATH.write_text(yaml.safe_dump(status, sort_keys=False, default_flow_style=False))


def build_config(
    *, complex_file: str, ligand_identifier: str, ligand_resname, ligand_reference: str,
    force_field_family: str, temperature_k: float, production_length_ns: float,
    seed: int, protocol_version: str, workspace: str,
) -> dict:
    ligand: dict = {"identifier": ligand_identifier, "reference": ligand_reference}
    if ligand_resname:
        ligand["resname"] = ligand_resname

    protocol: dict = {
        "temperature_k": temperature_k,
        "production_length_ns": production_length_ns,
        "seed": seed,
    }
    if protocol_version == "v2":
        protocol["version"] = "v2"

    return {
        "complex": complex_file,
        "ligand": ligand,
        "force_field": {"family": force_field_family},
        "protocol": protocol,
        "output": {"workspace": workspace},
        "execution": {"resume": True},
    }


def plan_runs(manifest: dict) -> list[dict]:
    """Flattens the manifest into one dict per new run, in a fixed,
    deterministic order (systems in manifest order, v1 before v2 per
    system, replicas in listed order) -- the same order every dry-run
    and every real launch produces, so `run_id` is stable."""

    runs: list[dict] = []
    ff = manifest["force_field_family"]
    temp = manifest["temperature_k"]
    prod_ns = manifest["production_length_ns"]

    for system_id, spec in manifest["systems"].items():
        common = dict(
            complex_file=spec["complex"],
            ligand_identifier=spec["ligand_identifier"],
            ligand_resname=spec.get("ligand_resname"),
            ligand_reference=spec["ligand_reference"],
            force_field_family=ff,
            temperature_k=temp,
            production_length_ns=prod_ns,
        )
        sysdir = spec["dir"]

        for entry in spec["v1_new"]:
            label = entry["label"]
            run_id = f"{system_id}_v1_{label}"
            workspace = f"run_output_v1_dd151_{label}"
            runs.append(dict(
                run_id=run_id, system_id=system_id, sysdir=sysdir,
                protocol_version="v1", seed=entry["seed"], workspace=workspace,
                config_name=f"dd151_v1_{label}.yaml", **common,
            ))

        for entry in spec["v2_new"]:
            label = entry["label"]
            run_id = f"{system_id}_v2_{label}"
            workspace = f"run_output_v2_dd151_{label}"
            runs.append(dict(
                run_id=run_id, system_id=system_id, sysdir=sysdir,
                protocol_version="v2", seed=entry["seed"], workspace=workspace,
                config_name=f"dd151_v2_{label}.yaml", **common,
            ))

    return runs


def write_config_file(run: dict) -> Path:
    config = build_config(
        complex_file=run["complex_file"], ligand_identifier=run["ligand_identifier"],
        ligand_resname=run["ligand_resname"], ligand_reference=run["ligand_reference"],
        force_field_family=run["force_field_family"], temperature_k=run["temperature_k"],
        production_length_ns=run["production_length_ns"], seed=run["seed"],
        protocol_version=run["protocol_version"], workspace=run["workspace"],
    )
    config_path = HERE / run["sysdir"] / run["config_name"]
    header = (
        f"# DD-151/DD-157 experiment run: {run['run_id']}\n"
        f"# Generated by run_dd151_v1_v2_experiment.py from "
        f"dd151_v1_v2_experiment_manifest.yaml -- do not hand-edit.\n"
        f"# protocol_version={run['protocol_version']} seed={run['seed']}\n\n"
    )
    config_path.write_text(header + yaml.safe_dump(config, sort_keys=False, default_flow_style=False))
    return config_path


def _classify_failure(log_text: str) -> str:
    if _SCIENTIFIC_FAILURE_RE.search(log_text):
        return "SCIENTIFIC"
    return "INFRASTRUCTURE"


def run_one(run: dict, *, attempt: int, nt: int) -> tuple[int, str]:
    """Executes one attempt of one run. Returns (returncode, log_path)."""

    config_path = write_config_file(run)
    log_name = f"{run['config_name']}.attempt{attempt}.log"
    log_path = HERE / run["sysdir"] / log_name

    start_fd = os.open(".", os.O_RDONLY)
    try:
        os.chdir(HERE / run["sysdir"])
        with open(log_name, "w") as lf:
            proc = subprocess.run(
                [DM, "md", "run", run["config_name"], "--nt", str(nt)],
                stdout=lf, stderr=subprocess.STDOUT,
            )
        rc = proc.returncode
    finally:
        os.fchdir(start_fd)
        os.close(start_fd)

    return rc, str(log_path)


def execute_campaign(*, nt: int, dry_run: bool) -> int:
    manifest = load_manifest()
    runs = plan_runs(manifest)
    status = load_status()

    log(f"=== DD-151 campaign {'DRY-RUN' if dry_run else 'START'} {ts()} ===")
    log(f"    total planned runs: {len(runs)} (expect 39)")
    if len(runs) != 39:
        log(f"    FATAL: plan_runs() produced {len(runs)} runs, not 39 -- refusing to proceed.")
        return 2

    for i, run in enumerate(runs, start=1):
        run_id = run["run_id"]
        prior = status.get(run_id)
        if prior and prior.get("outcome") == "completed":
            log(f"[{i}/39] {run_id}: already completed (status file), skipping.")
            continue

        if dry_run:
            config_path = write_config_file(run)
            log(f"[{i}/39] DRY-RUN {run_id}: wrote {config_path} "
                f"(protocol={run['protocol_version']} seed={run['seed']} "
                f"workspace={run['workspace']})")
            log(f"          would run: cd {run['sysdir']} && dock2md md run "
                f"{run['config_name']} --nt {nt}")
            continue

        log(f"[{i}/39] START {run_id} at {ts()} (protocol={run['protocol_version']} seed={run['seed']})")
        rc, log_path = run_one(run, attempt=1, nt=nt)

        if rc == 0:
            log(f"[{i}/39] DONE  {run_id} exit=0 at {ts()}")
            status[run_id] = {"outcome": "completed", "attempts": 1, "completed_at": ts(), "log": log_path}
            save_status(status)
            continue

        log_text = Path(log_path).read_text(errors="replace")
        failure_class = _classify_failure(log_text)
        log(f"[{i}/39] FAILED {run_id} exit={rc} class={failure_class} at {ts()} -- log: {log_path}")

        if failure_class == "SCIENTIFIC":
            log(f"          SCIENTIFIC failure -- per predefined policy, campaign STOPS here for human review.")
            status[run_id] = {"outcome": "failed_scientific_no_retry", "attempts": 1, "log": log_path}
            save_status(status)
            log(f"=== DD-151 campaign STOPPED at run {i}/39 ({ts()}) ===")
            return 1

        # INFRASTRUCTURE: exactly one retry, into a NEW workspace,
        # original preserved untouched.
        log(f"          INFRASTRUCTURE failure -- one retry authorized per predefined policy.")
        retry_run = dict(run)
        retry_run["workspace"] = run["workspace"] + "_retry1"
        retry_run["config_name"] = run["config_name"].replace(".yaml", "_retry1.yaml")
        rc2, log_path2 = run_one(retry_run, attempt=2, nt=nt)

        if rc2 == 0:
            log(f"[{i}/39] DONE  {run_id} (retry1) exit=0 at {ts()}")
            status[run_id] = {
                "outcome": "completed_on_retry", "attempts": 2,
                "completed_at": ts(), "log": log_path2,
                "original_failed_log": log_path,
            }
            save_status(status)
            continue

        log(f"[{i}/39] FAILED {run_id} (retry1) exit={rc2} at {ts()} -- retry exhausted, campaign STOPS.")
        status[run_id] = {
            "outcome": "failed_retry_exhausted", "attempts": 2,
            "first_log": log_path, "retry_log": log_path2,
        }
        save_status(status)
        log(f"=== DD-151 campaign STOPPED at run {i}/39 ({ts()}) ===")
        return 1

    log(f"=== DD-151 campaign COMPLETE {ts()} ===")
    return 0


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument("--nt", type=int, default=8)
    args = parser.parse_args()
    return execute_campaign(nt=args.nt, dry_run=args.dry_run)


if __name__ == "__main__":
    raise SystemExit(main())
