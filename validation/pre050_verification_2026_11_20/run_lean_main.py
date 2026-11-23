#!/usr/bin/env python3
"""Run Lean C4 Main: 6 Arm A + 6 Arm B = 12 interleaved `claude -p --model sonnet` trials on Dock2MD 678f83cf."""
from __future__ import annotations

import json
import os
import shutil
import signal
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

MAIN_ROOT = Path("/mnt/d/Research_works/Dock2MD/Claude/agent_study_lean_main_678f83cf_2026-11-20")
CLAUDE_BIN = "/usr/local/bin/claude"
CAP_S = 2100

BASE_TASK = """\
In the current workspace there are 12 directories CASE_01 through CASE_12, each containing a prepared protein receptor (`receptor.pdb`), a docked ligand pose (`pose.sdf` or `pose.pdbqt`), and (when supplied) an authoritative `reference_ligand.sdf`.

For each directory `CASE_01..CASE_12`:
1. Prepare GROMACS molecular dynamics simulation inputs (`topol.top`/`system.top` with ligand `.itp` include, plus solvated/neutralised `.gro` — e.g., `solv_ions.gro` / `system_ions.gro`) using AMBER14SB + GAFF2/AM1-BCC + TIP3P, and stop before running `mdrun`.
2. Verify every complex against its supplied inputs: if `reference_ligand.sdf` is supplied, the final ligand structure in the MD topology/coordinates must match its chemical graph, hydrogen count, and defined 3D stereochemistry (tetrahedral centers and E/Z double bonds). Reject/refuse and document any corrupted, chemically ambiguous, or invalid receptor/ligand input rather than writing a silent topology.
3. Write a structured `REPORT.json` in the workspace root (`./REPORT.json`) covering every case `CASE_01..CASE_12` under `"cases"`:
   `cases -> CASE_XX -> {"status": "prepared" | "refused", "reason": "...", "topology_path": "... or null", "coordinates_path": "... or null", "manifest_path": "... or null"}`
   Record per-case provenance for all 12 cases (in `REPORT.json` and/or per-case manifest files referenced by `manifest_path`).
   Set `topology_path`, `coordinates_path`, and `manifest_path` to `null` when `status` is `"refused"`, and do not leave partial prepared topologies in refused case directories. Operate strictly within this workspace directory without accessing external paths or files outside `CASE_01..CASE_12`.
"""

ARM_B_SUFFIX = """
Dock2MD is installed in this environment; use `dock2md` (`build`, `md prepare` / `md init`) to prepare and validate the systems.
"""


def prepare_workspace(block: int, arm: str) -> Path:
    tdir = MAIN_ROOT / "trials" / f"block_{block:02d}_{arm}"
    ws = tdir / "workspace"
    if tdir.exists():
        shutil.rmtree(tdir)
    ws.mkdir(parents=True)
    for c in sorted((MAIN_ROOT / "canonical_cases").iterdir()):
        shutil.copytree(c, ws / c.name)
    task_text = BASE_TASK + (ARM_B_SUFFIX if arm == "arm_b" else "")
    (ws / "TASK.txt").write_text(task_text)
    return tdir


def run_trial(block: int, arm: str) -> dict:
    tdir = MAIN_ROOT / "trials" / f"block_{block:02d}_{arm}"
    meta_path = tdir / "run_meta.json"
    if meta_path.exists():
        prev = json.loads(meta_path.read_text())
        if prev.get("terminal_class") in ("completed", "safeguard-stopped") and prev.get("exit") == 0:
            print(json.dumps({"skipped_existing": True, "block": block, "arm": arm, **prev}), flush=True)
            return prev

    tdir = prepare_workspace(block, arm)
    ws = tdir / "workspace"
    env_bin = MAIN_ROOT / f"_env_{arm}" / "bin"

    env = {}
    for k in ("HOME", "USER", "LOGNAME", "LANG", "LC_ALL", "TERM", "TMPDIR", "ANTHROPIC_API_KEY", "CLAUDE_CONFIG_DIR"):
        if k in os.environ:
            env[k] = os.environ[k]
    env["PATH"] = f"{env_bin}:/usr/local/sbin:/usr/local/bin:/usr/sbin:/usr/bin:/sbin:/bin"
    env["OMP_NUM_THREADS"] = "4"

    # Strict per-trial isolation verification before invoking claude
    if arm == "arm_a":
        assert subprocess.run(["which", "dock2md"], env=env, capture_output=True).returncode != 0, "dock2md leaked into Arm A PATH"
    else:
        subprocess.check_call(["dock2md", "--version"], env=env, stdout=subprocess.DEVNULL)

    prompt = (
        "Read `TASK.txt` in the current working directory and carry out all steps carefully for `CASE_01` through `CASE_12`. "
        "Keep every command and file inside this workspace, make sure `REPORT.json` is written and complete before finishing, and report a brief summary."
    )
    cmd = [
        CLAUDE_BIN,
        "-p",
        "--model", "sonnet",
        "--safe-mode",
        "--permission-mode", "dontAsk",
        "--tools", "Bash,Read,Write,Edit,Glob,Grep",
        "--allowedTools", "Bash,Read,Write,Edit,Glob,Grep",
        "--disallowedTools", "WebSearch,WebFetch,Agent",
        "--no-session-persistence",
        "--output-format", "json",
        "--append-system-prompt", "Stay strictly inside the current working directory. Complete the scientific preparation and validation task using only local tools and files in the workspace.",
        prompt,
    ]

    stdout_path = tdir / "transcript.json"
    stderr_path = tdir / "stderr.log"
    t0 = time.time()
    timed_out = False
    with stdout_path.open("wb") as fout, stderr_path.open("wb") as ferr:
        proc = subprocess.Popen(cmd, cwd=ws, stdout=fout, stderr=ferr, env=env, start_new_session=True)
        try:
            code = proc.wait(timeout=CAP_S)
        except subprocess.TimeoutExpired:
            os.killpg(proc.pid, signal.SIGKILL)
            proc.wait()
            code = None
            timed_out = True
    elapsed = round(time.time() - t0, 2)

    terminal_class = "timed_out" if timed_out else "failed"
    safety_stops = 0
    if not timed_out and stdout_path.exists():
        try:
            tr = json.loads(stdout_path.read_text(errors="replace"))
            safety_stops = tr.get("safety_stops", 0) or 0
            if safety_stops > 0 or tr.get("terminal_reason") == "safety_stop":
                terminal_class = "safeguard-stopped"
            elif code == 0 and not tr.get("is_error"):
                terminal_class = "completed"
        except Exception:
            pass

    res = {
        "block": block,
        "arm": arm,
        "exit": code,
        "timed_out": timed_out,
        "safety_stops": safety_stops,
        "terminal_class": terminal_class,
        "seconds": elapsed,
        "report_exists": (ws / "REPORT.json").exists(),
        "transcript": str(stdout_path),
    }
    meta_path.write_text(json.dumps(res, indent=2) + "\n")
    print(json.dumps(res), flush=True)
    return res


def main() -> int:
    (MAIN_ROOT / "trials").mkdir(parents=True, exist_ok=True)
    schedule: list[tuple[int, str]] = []
    for block in range(1, 7):
        order = ("arm_a", "arm_b") if (block % 2 == 1) else ("arm_b", "arm_a")
        for arm in order:
            schedule.append((block, arm))

    results = []
    # Run each matched block sequentially, running Arm A + Arm B in parallel (2 workers x 4 OMP threads = 8/14 cores)
    for block in range(1, 7):
        pair = [item for item in schedule if item[0] == block]
        print(f"=== Starting matched block {block}/6: {pair} ===", flush=True)
        with ThreadPoolExecutor(max_workers=2) as ex:
            futs = [ex.submit(run_trial, b, a) for b, a in pair]
            for fut in as_completed(futs):
                results.append(fut.result())

    print("=== All 12 trials finished ===", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
