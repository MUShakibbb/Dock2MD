#!/usr/bin/env python3
"""
Protocol v1 batch5 — VAL-013 ×3 replicas.

Single-entry queue: VAL-013 three-replica set (seed 20260809).
The corpus's slowest system: archived run at 6.584 ns/day took 3h38:43.
At that rate, three replicas = ~11 hours total production.

Why Python: same orphaned-inode cwd reason as batch4c/d.

Launch from experiments/:
    nohup python3 run_protocol_v1_batch5.py > batch5_nohup.log 2>&1 &
"""

import os
import subprocess
import sys
import time
from datetime import datetime

ENVBIN = "/home/mushakibbb/miniconda3/envs/dock2md/bin"
os.environ["PATH"] = ENVBIN + ":" + os.environ.get("PATH", "")
DM = os.path.join(ENVBIN, "dock2md")

RUNS = [
    ("VAL-013_1MRQ", "md_v1_replicas.yaml", "md_run_v1_replicas.log", "VAL-013 ×3 replicas"),
]

QLOG = "batch5_queue.log"

def ts():
    return datetime.now().astimezone().isoformat(timespec="seconds")

def log(msg, also_stdout=True):
    line = f"{msg}\n"
    with open(QLOG, "a") as f:
        f.write(line)
    if also_stdout:
        sys.stdout.write(line)
        sys.stdout.flush()

# Save starting cwd fd to return after the run.
start_fd = os.open(".", os.O_RDONLY)

log(f"=== batch5 start {ts()} ===")
log(f"    dock2md : {DM}")
log(f"    PATH    : {os.environ['PATH'][:80]}...")

for sysdir, cfg, runlog, label in RUNS:
    log(f"\n{'='*50}")
    log(f"START  {label}")
    log(f"  sysdir : {sysdir}  config : {cfg}")
    log(f"  at     : {ts()}")

    try:
        os.chdir(sysdir)
    except OSError as e:
        log(f"FATAL  cannot cd into {sysdir}: {e}")
        os.fchdir(start_fd)
        continue

    log(f"  cwd now: {sysdir} (kernel-relative ok)")

    with open(runlog, "w") as lf:
        proc = subprocess.run(
            [DM, "md", "run", cfg, "--nt", "8"],
            stdout=lf,
            stderr=subprocess.STDOUT,
        )

    rc = proc.returncode
    os.fchdir(start_fd)

    try:
        with open(os.path.join(sysdir, runlog)) as lf:
            tail = lf.readlines()[-5:]
        log(f"END    {label}  exit={rc}  at={ts()}")
        for line in tail:
            log(f"    {line.rstrip()}")
    except OSError:
        log(f"END    {label}  exit={rc}  at={ts()}  (log unreadable)")

os.close(start_fd)
log(f"\n=== BATCH COMPLETE {ts()} ===")
