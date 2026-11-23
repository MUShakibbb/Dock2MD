#!/usr/bin/env python3
"""T1-T7 of PROTOCOL.md: the shipped SSH and Slurm execution profiles against a live host. Runs from the workstation.

Usage: python validation/dispatch_live_check/run_live_check.py --host IP --user NAME --key ~/.ssh/google_compute_engine --out DIR
Run with PYTHONPATH=<tree>/src. Every test is reported pass / fail with its evidence; nothing is worked around.
"""
from __future__ import annotations

import argparse
import json
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

import yaml

REPO = Path(__file__).resolve().parents[2]
TPL = REPO / "src" / "dock2md" / "templates"
EX = REPO / "examples" / "protein-ligand-basic"
CENTER = "[22.71, -25.26, -3.28]"


def sh(argv, cwd=None, timeout=300, env=None):
    t0 = time.time()
    try:
        p = subprocess.run(argv, cwd=cwd, capture_output=True, text=True, timeout=timeout, env=env)
        return p.returncode, (p.stdout or "") + (p.stderr or ""), round(time.time() - t0, 1)
    except subprocess.TimeoutExpired as exc:
        return 124, f"TIMEOUT after {timeout}s {(exc.stdout or '')[-300:]}", round(time.time() - t0, 1)


class Ctx:
    def __init__(self, a):
        self.host, self.user, self.key = a.host, a.user, str(Path(a.key).expanduser())
        self.out = Path(a.out).resolve()
        self.known = self.out / "known_hosts"
        self.ssh_opts = ["-i", self.key, "-o", "StrictHostKeyChecking=accept-new", "-o", f"UserKnownHostsFile={self.known}", "-o", "BatchMode=yes"]
        self.env = {**os.environ, "PYTHONNOUSERSITE": "1", "PYTHONPATH": str(REPO / "src")}
        self.results = []

    def ssh(self, cmd, timeout=60):
        return sh(["ssh", *self.ssh_opts, f"{self.user}@{self.host}", cmd], timeout=timeout)

    def d2m(self, args, cwd, timeout=300):
        return sh([sys.executable, "-m", "dock2md", *args], cwd=cwd, timeout=timeout, env=self.env)

    def project(self, name, engine="vina", exhaustiveness=4):
        d = self.out / name
        shutil.rmtree(d, ignore_errors=True)
        rc, txt, _ = self.d2m(["init", str(d), "--template", "minimal"], cwd=self.out)
        assert rc == 0, txt
        shutil.copy(EX / "receptor.pdb", d / "receptor" / "receptor.pdb")
        shutil.copy(EX / "reference_ligand.sdf", d / "ligands" / "library.sdf")
        w = (d / "workflow.yaml").read_text()
        w = re.sub(r"center: \[[^\]]*\]", f"center: {CENTER}", w, count=1)
        w = w.replace("  num_modes: 9", f"  exhaustiveness: {exhaustiveness}\n  num_modes: 9", 1)
        w = re.sub(r"engine: vina", f"engine: {engine}", w, count=1)
        (d / "workflow.yaml").write_text(w)
        return d

    def profile(self, d, kind, monitor=None):
        p = yaml.safe_load((TPL / ("execution_remote_ssh.yaml" if kind == "ssh" else "execution_hpc_slurm.yaml")).read_text())
        p["connection"].update(host=self.host, username=self.user, identity_file=self.key,
                               ssh_options=["-o", "StrictHostKeyChecking=accept-new", "-o", f"UserKnownHostsFile={self.known}"])
        p["remote_workdir"] = "~/dock2md/runs"
        env = {"conda_env": "dock2md-locked", "prelude": "export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-4}\n"}
        p["environment"] = env
        if kind == "slurm":
            p["resources"] = {"cpus": 2, "walltime": "00:10:00", "partition": "debug"}
        p["monitor"] = {**p.get("monitor", {}), "poll_interval": 3, **(monitor or {})}
        path = d / f"profile_{kind}.yaml"
        path.write_text(yaml.safe_dump(p, sort_keys=False))
        return path

    def record(self, tid, name, ok, evidence, extra=None):
        row = dict(id=tid, name=name, result="pass" if ok else "FAIL", evidence=evidence, **(extra or {}))
        self.results.append(row)
        print(f"{tid} {name}: {row['result']} | {evidence}", flush=True)


def summary_ok(d):
    f = d / "output" / "interactions.summary.csv"
    return f.exists() and re.search(r",ok,", f.read_text()) is not None


def parse_detach(txt):
    ws = re.search(r"workspace:\s*\S+?:(\S+)", txt)
    job = re.search(r"detached:\s*(\S+)\s+job\s+(\S+)", txt)
    return (ws.group(1) if ws else None), (job.group(1) if job else None), (job.group(2) if job else None)


def attached_ok(c, tid, kind):
    d = c.project(f"{tid}_{kind}_attached")
    prof = c.profile(d, kind)
    rc, txt, sec = c.d2m(["run", "--config", "workflow.yaml", "--execution", prof.name], cwd=d, timeout=600)
    (d / "run.log").write_text(txt)
    jobline = re.findall(r"job (\S+): (\w+)", txt)
    ok = rc == 0 and summary_ok(d)
    extra = {"seconds": sec, "job_states": jobline[-3:]}
    c.record(tid, f"{kind} attached run", ok, f"rc={rc}; local results ok={summary_ok(d)}; job notes={jobline[-3:]}", extra)


def detach_ok(c, tid, kind):
    d = c.project(f"{tid}_{kind}_detach")
    prof = c.profile(d, kind)
    rc, txt, sec = c.d2m(["run", "--config", "workflow.yaml", "--execution", prof.name, "--detach"], cwd=d, timeout=300)
    (d / "run.log").write_text(txt)
    ws, sched, job = parse_detach(txt)
    local_before = (d / "output" / "interactions.summary.csv").exists()
    if rc != 0 or not ws:
        c.record(tid, f"{kind} --detach", False, f"rc={rc}; no workspace parsed; output={txt[-200:]!r}")
        return
    rcode, seen = None, []
    for _ in range(80):
        r, out, _s = c.ssh(f"squeue -h -j {job} 2>/dev/null | wc -l; test -f {ws}/dock2md_job.rc && cat {ws}/dock2md_job.rc || echo -")
        seen.append(out.strip().replace("\n", "/"))
        if out.strip().endswith("0") or re.search(r"(^|/)0$", out.strip()):
            rcode = "0"
            break
        time.sleep(3)
    fetched = c.ssh(f"ls {ws}/output 2>&1 | head -3")[1]
    shutil.rmtree(d / "fetched", ignore_errors=True)
    rr, rtxt, _ = sh(["rsync", "-az", "-e", "ssh " + " ".join(c.ssh_opts), f"{c.user}@{c.host}:{ws}/output/", str(d / "fetched") + "/"], timeout=120)
    got = (d / "fetched" / "interactions.summary.csv").exists() and re.search(r",ok,", (d / "fetched" / "interactions.summary.csv").read_text()) is not None
    ok = rc == 0 and rcode == "0" and not local_before and got
    c.record(tid, f"{kind} --detach", ok,
             f"submit rc={rc} in {sec}s; scheduler={sched} job={job}; remote rc file={rcode}; not auto-fetched={not local_before}; manual rsync ok={got}; polls={seen[:3]}...{seen[-1:]}",
             {"workspace": ws})


def failure_ok(c, tid, kind):
    d = c.project(f"{tid}_{kind}_failure", engine="smina")
    prof = c.profile(d, kind)
    rc, txt, sec = c.d2m(["run", "--config", "workflow.yaml", "--execution", prof.name], cwd=d, timeout=600)
    (d / "run.log").write_text(txt)
    typed = "DOCK2MD_OUTCOME: typed_error JobFailedError" in txt
    dl = list(d.rglob("dock2md_job.out"))
    jobs = re.findall(r"job (\S+): (\w+)", txt)
    ok = rc != 0 and typed and bool(dl)
    c.record(tid, f"{kind} failing job (engine not installed)", ok, f"rc={rc}; JobFailedError marker={typed}; job.out downloaded={bool(dl)}; job notes={jobs[-3:]}", {"seconds": sec})


def timeout_ok(c, tid):
    d = c.project(f"{tid}_slurm_timeout", exhaustiveness=128)
    prof = c.profile(d, "slurm", monitor={"timeout": 6, "poll_interval": 2})
    rc, txt, sec = c.d2m(["run", "--config", "workflow.yaml", "--execution", prof.name], cwd=d, timeout=300)
    (d / "run.log").write_text(txt)
    typed = "DOCK2MD_OUTCOME: typed_error JobTimeoutError" in txt
    time.sleep(6)
    _, procs, _ = c.ssh("pgrep -c vina; squeue -h | wc -l")
    cleaned = procs.split() == ["0", "0"] or procs.strip().replace("\n", " ") == "0 0"
    c.record(tid, "slurm monitor.timeout cancels the job", rc != 0 and typed and cleaned,
             f"rc={rc}; JobTimeoutError marker={typed}; after 6 s: vina processes / queued jobs = {procs.strip().replace(chr(10), ' / ')}", {"seconds": sec})


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--host", required=True)
    ap.add_argument("--user", required=True)
    ap.add_argument("--key", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--only", default=None, help="comma-separated test ids, e.g. T1,T4")
    a = ap.parse_args()
    c = Ctx(a)
    c.out.mkdir(parents=True, exist_ok=True)
    if not str(Path(__import__("dock2md").__file__).resolve()).startswith(str(REPO / "src")):
        print("REFUSED: dock2md not imported from this tree's src", file=sys.stderr)
        return 3
    rc, txt, _ = c.ssh("hostname; sinfo -h | head -2; command -v rsync conda vina | tr '\\n' ' '")
    print("host check:", txt.strip().replace("\n", " | "))
    tests = {"T1": lambda: attached_ok(c, "T1", "ssh"), "T2": lambda: detach_ok(c, "T2", "ssh"),
             "T3": lambda: failure_ok(c, "T3", "ssh"), "T4": lambda: attached_ok(c, "T4", "slurm"),
             "T5": lambda: detach_ok(c, "T5", "slurm"), "T6": lambda: failure_ok(c, "T6", "slurm"),
             "T7": lambda: timeout_ok(c, "T7")}
    want = a.only.split(",") if a.only else list(tests)
    for tid in want:
        try:
            tests[tid]()
        except Exception as exc:  # a driver error is reported, never counted as a pass
            c.record(tid, "driver error", False, f"{type(exc).__name__}: {exc}")
    (c.out / "results.json").write_text(json.dumps({"host": a.host, "started": time.strftime("%FT%TZ", time.gmtime()), "results": c.results}, indent=1))
    n_pass = sum(r["result"] == "pass" for r in c.results)
    print(f"{n_pass} of {len(c.results)} passed")
    return 0 if n_pass == len(c.results) else 1


if __name__ == "__main__":
    sys.exit(main())
