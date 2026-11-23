#!/usr/bin/env python3
"""
Protocol v1 batch4d - resume VAL-002 replica_03, then VAL-015 x3.

VAL-002 replica_01 and replica_02 are complete; replica_03 stopped at
step 312k/500k with a clean checkpoint. resume: true will pick up there.

Launch: nohup python3 run_protocol_v1_batch4d.py > batch4d_nohup.log 2>&1 &
"""
import os, subprocess, sys
from datetime import datetime

ENVBIN = "/home/mushakibbb/miniconda3/envs/dock2md/bin"
os.environ["PATH"] = ENVBIN + ":" + os.environ.get("PATH", "")
DM = os.path.join(ENVBIN, "dock2md")

RUNS = [
    ("VAL-002_3HTB_JZ4",  "md_v1_replicas.yaml",  "md_run_v1_replicas_resume.log", "1/2 VAL-002 replica_03 resume"),
    ("VAL-015_3HTB_REDO", "md_v1_replicas.yaml",  "md_run_v1_replicas.log",        "2/2 VAL-015 x3"),
]

QLOG = "batch4d_queue.log"

def ts():
    return datetime.now().astimezone().isoformat(timespec="seconds")

def log(msg):
    line = msg + "\n"
    with open(QLOG, "a") as f:
        f.write(line)
    sys.stdout.write(line); sys.stdout.flush()

start_fd = os.open(".", os.O_RDONLY)

log(f"=== batch4d start {ts()} ===")

for sysdir, cfg, runlog, label in RUNS:
    log(f"\n{'='*50}")
    log(f"START  {label}  at {ts()}")
    try:
        os.chdir(sysdir)
    except OSError as e:
        log(f"FATAL  cd {sysdir}: {e}"); os.fchdir(start_fd); continue

    log(f"  in {sysdir}, running: {DM} md run {cfg} --nt 8")
    with open(runlog, "w") as lf:
        rc = subprocess.run([DM, "md", "run", cfg, "--nt", "8"],
                            stdout=lf, stderr=subprocess.STDOUT).returncode

    os.fchdir(start_fd)

    try:
        tail = open(os.path.join(sysdir, runlog)).readlines()[-6:]
        log(f"END    {label}  exit={rc}  at={ts()}")
        for l in tail: log(f"    {l.rstrip()}")
    except OSError:
        log(f"END    {label}  exit={rc}  (log unreadable)")

os.close(start_fd)
log(f"\n=== BATCH COMPLETE {ts()} ===")
