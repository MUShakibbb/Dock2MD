"""Part A: reproducibility of Dock2MD's own `run` path (protocol section 3).

Passes p1 and p2 (seed 101, identical configuration) and p3 (seed 202, descriptive). One compound per system:
the crystal ligand's start conformer, box = autobox of the crystal ligand, 9 poses, 1 worker.
Resumable: a system with result.json is skipped.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import common as c

PASSES = {"p1": 101, "p2": 101, "p3": 202}  # the thread count cannot be set from `run` (issue #583): engine default


def run_one(pas, seed, sid, out):
    d = out / "A" / pas / sid
    done = d / "result.json"
    if done.exists():
        return
    d.mkdir(parents=True, exist_ok=True)
    p = c.paths(sid)
    cfg = d / "workflow.yaml"
    cfg.write_text(c.workflow_yaml(p, d / "out", seed=seed, box_block=c.box_ligand_block(p["crystal"])))
    (d / "out").mkdir(exist_ok=True)
    rc, o, e, dt = c.run([c.PY, "-m", "dock2md", "run", "--config", str(cfg)], cwd=d, log=d / "cmd.log")
    res = dict(sid=sid, pas=pas, seed=seed, rc=rc, cls=c.outcome(rc, e), elapsed=dt)
    if res["cls"] != "succeeded":
        res["reason"] = c.reason(e)
        res["exc_class"] = c.exc_class(e)
    else:
        poses = sorted((d / "out" / "poses").glob("*_out.pdbqt"))
        res["n_pose_files"] = len(poses)
        if poses:
            res["pose_md5"] = c.md5(poses[0])
            res["scores"] = c.vina_scores(poses[0])
            if pas in ("p1", "p3"):
                try:
                    sdf = d / "top.sdf"
                    ok = c.export_sdf(poses[0], sdf)
                    if ok:
                        res["rmsds"] = c.top_and_min_rmsd(p["crystal"], sdf)
                except Exception as exc:  # recorded, never hidden
                    res["rmsd_error"] = f"{type(exc).__name__}: {exc}"[:200]
        ic = d / "out" / "interactions.csv"
        if ic.exists():
            res["interactions_md5"] = c.md5(ic)
            res["interactions_rows_md5"] = c.sorted_lines_md5(ic)
            res["interactions_rows"] = len(ic.read_text().splitlines()) - 1
        mf = d / "out" / "run_manifest.json"
        if mf.exists():
            m = json.loads(mf.read_text()).get("run_stage", {})
            res["box"] = dict(center=m.get("box_center"), size=m.get("box_size"))
    done.write_text(json.dumps(res))
    print(pas, sid, res["cls"], round(dt, 1), flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--only", default="")
    ap.add_argument("--passes", default="p1,p2,p3")
    a = ap.parse_args()
    print("dock2md from:", c.check_tree(), flush=True)
    out = Path(a.out)
    sids = c.systems()
    if a.only:
        sids = [s for s in sids if s in a.only.split(",")]
    for pas in a.passes.split(","):
        for sid in sids:
            run_one(pas, PASSES[pas], sid, out)


if __name__ == "__main__":
    main()
