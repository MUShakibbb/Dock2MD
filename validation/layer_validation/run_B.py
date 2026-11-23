"""Part B: interrupt and resume (protocol section 4).

One receptor (1TOW_CRZ), a library of N crystal-ligand start conformers of other Astex systems, `run` with one worker.
U = uninterrupted. K<k> = started, killed (SIGKILL of its process group) once interactions.summary.csv holds
>= k data rows, then the same command run again (execution.resume: auto). X = killed at k=3, then rerun with a
different docking seed (must be refused). Outputs are compared by the analysis script.
"""
from __future__ import annotations

import argparse
import json
import os
import signal
import subprocess
import time
from pathlib import Path

import common as c

RECEPTOR_SID = "1TOW_CRZ"
RANKING_BLOCK = """  enabled: true
  strategy: weighted_rank_sum
  primary_metric: docking_score
  metrics:
    docking_score:
      weight: 0.5
    docking_score_per_heavy_atom:
      weight: 0.2
    interaction_similarity:
      weight: 0.3
      reference_compound:
        pose: {ref}"""


def build_library(n, out: Path):
    from rdkit import Chem
    cand = []
    for sid in c.systems():
        if sid == RECEPTOR_SID:
            continue
        m = Chem.MolFromMolFile(str(c.paths(sid)["start"]), removeHs=False)
        if m is not None:
            cand.append((Chem.RemoveHs(m).GetNumHeavyAtoms(), sid, m))
    cand.sort(key=lambda t: (t[0], t[1]))
    lib = out / "library.sdf"
    w = Chem.SDWriter(str(lib))
    ids = []
    for _, sid, m in cand[:n]:
        m.SetProp("_Name", sid)
        w.write(m)
        ids.append(sid)
    w.close()
    return lib, ids


def write_cfg(d: Path, lib: Path, seed):
    p = c.paths(RECEPTOR_SID)
    txt = c.workflow_yaml(p, d / "out", seed=seed, box_block=c.box_ligand_block(p["crystal"]), ligands=lib,
                          ranking_block=RANKING_BLOCK.format(ref=p["crystal"]))
    cfg = d / "workflow.yaml"
    cfg.write_text(txt)
    (d / "out").mkdir(parents=True, exist_ok=True)
    return cfg


def summary_rows(d: Path):
    f = d / "out" / "interactions.summary.csv"
    try:
        return max(0, len(f.read_text().splitlines()) - 1)
    except OSError:
        return 0


def cmd_for(cfg):
    return [c.PY, "-m", "dock2md", "run", "--config", str(cfg)]


def run_full(d, cfg, tag):
    rc, o, e, dt = c.run(cmd_for(cfg), cwd=d, log=d / f"cmd_{tag}.log")
    return dict(tag=tag, rc=rc, cls=c.outcome(rc, e), elapsed=dt, reason=("" if rc == 0 else c.reason(e)),
                exc_class=("" if rc == 0 else c.exc_class(e)))


def run_killed(d, cfg, k, tag, timeout=900):
    log = open(d / f"cmd_{tag}_killed.log", "w")
    p = subprocess.Popen(cmd_for(cfg), cwd=d, env=c.tool_env(), stdout=log, stderr=log, start_new_session=True)
    t0 = time.time()
    killed = False
    while p.poll() is None and time.time() - t0 < timeout:
        if summary_rows(d) >= k:
            os.killpg(os.getpgid(p.pid), signal.SIGKILL)
            killed = True
            break
        time.sleep(0.2)
    p.wait()
    log.close()
    return dict(tag=tag, k=k, killed=killed, rows_at_kill=summary_rows(d),
                manifest_present_after_kill=(d / "out" / "run_manifest.json").exists())


def run_killed_at_time(d, cfg, seconds, tag, timeout=900):
    """Kill the process group `seconds` after the start, wherever the run is (may fall inside a compound)."""
    log = open(d / f"cmd_{tag}_killed.log", "w")
    p = subprocess.Popen(cmd_for(cfg), cwd=d, env=c.tool_env(), stdout=log, stderr=log, start_new_session=True)
    t0 = time.time()
    killed = False
    while p.poll() is None and time.time() - t0 < min(timeout, seconds):
        time.sleep(0.05)
    if p.poll() is None:
        os.killpg(os.getpgid(p.pid), signal.SIGKILL)
        killed = True
    p.wait()
    log.close()
    return dict(tag=tag, seconds=round(seconds, 2), killed=killed, rows_at_kill=summary_rows(d),
                manifest_present_after_kill=(d / "out" / "run_manifest.json").exists())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--n-lig", type=int, default=10)
    ap.add_argument("--ks", default="3,6,9")
    a = ap.parse_args()
    print("dock2md from:", c.check_tree(), flush=True)
    out = Path(a.out) / "B"
    out.mkdir(parents=True, exist_ok=True)
    lib, ids = build_library(a.n_lig, out)
    record = dict(library=ids, receptor=RECEPTOR_SID, runs=[])
    # uninterrupted reference
    d = out / "U"
    if not (d / "result.json").exists():
        d.mkdir(exist_ok=True)
        r = run_full(d, write_cfg(d, lib, 101), "U")
        (d / "result.json").write_text(json.dumps(r))
    record["runs"].append(json.loads((d / "result.json").read_text()))
    # a second uninterrupted run, to separate resume effects from run-to-run noise
    d = out / "U2"
    if not (d / "result.json").exists():
        d.mkdir(exist_ok=True)
        r = run_full(d, write_cfg(d, lib, 101), "U2")
        (d / "result.json").write_text(json.dumps(r))
    record["runs"].append(json.loads((d / "result.json").read_text()))
    u_elapsed = json.loads((out / "U" / "result.json").read_text())["elapsed"]
    # time-based kills (25, 50, 75 % of the uninterrupted wall time), then the identical command again
    for frac in (0.25, 0.50, 0.75):
        tag = f"T{int(frac * 100)}"
        d = out / tag
        if (d / "result.json").exists():
            record["runs"].append(json.loads((d / "result.json").read_text()))
            continue
        d.mkdir(exist_ok=True)
        cfg = write_cfg(d, lib, 101)
        kill = run_killed_at_time(d, cfg, frac * u_elapsed, tag)
        res = run_full(d, cfg, f"{tag}_resume")
        res.update(kill=kill)
        (d / "result.json").write_text(json.dumps(res))
        record["runs"].append(res)
        print(tag, kill, res["cls"], flush=True)
    for k in [int(x) for x in a.ks.split(",")]:
        d = out / f"K{k}"
        if (d / "result.json").exists():
            record["runs"].append(json.loads((d / "result.json").read_text()))
            continue
        d.mkdir(exist_ok=True)
        cfg = write_cfg(d, lib, 101)
        kill = run_killed(d, cfg, k, f"K{k}")
        res = run_full(d, cfg, f"K{k}_resume")
        res.update(kill=kill)
        (d / "result.json").write_text(json.dumps(res))
        record["runs"].append(res)
        print("K", k, kill, res["cls"], flush=True)
    # negative control: kill at 3, then resume with another seed
    d = out / "X"
    if not (d / "result.json").exists():
        d.mkdir(exist_ok=True)
        cfg = write_cfg(d, lib, 101)
        kill = run_killed(d, cfg, 3, "X")
        cfg2 = write_cfg(d, lib, 102)
        rc, o, e, dt = c.run(cmd_for(cfg2), cwd=d, log=d / "cmd_X_resume_seed102.log")
        res = dict(tag="X", kill=kill, rc=rc, cls=c.outcome(rc, e), reason=("" if rc == 0 else c.reason(e)),
                   exc_class=("" if rc == 0 else c.exc_class(e)))
        (d / "result.json").write_text(json.dumps(res))
    record["runs"].append(json.loads((d / "result.json").read_text()))
    (out / "record.json").write_text(json.dumps(record, indent=1))
    print("done", flush=True)


if __name__ == "__main__":
    main()
