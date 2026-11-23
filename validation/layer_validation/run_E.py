"""Part E: engine contract on three systems (protocol section 7).

Five engines through the same command (`validate-docking`), on 1TOW_CRZ, 1VCJ_IBA and 1HWI_115. Recorded: outcome
class, the report's top-scored pose, its score, the scores of all poses, the RMSD of the top-scored pose.
No success rate is claimed and engines are not ranked. autodock4 and rdock take no seed or search-effort flags.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import common as c

SYSTEMS = ["1TOW_CRZ", "1VCJ_IBA", "1HWI_115"]
ENGINES = ["vina", "smina", "gnina", "autodock4", "rdock"]


def cmd_for(engine, p, out):
    cmd = [c.PY, "-m", "dock2md", "validate-docking", "--receptor", str(p["protein"]), "--crystal-ligand", str(p["crystal"]),
           "--dock-ligand", str(p["start"]), "--engine", engine, "--no-figure", "--quiet", "-o", str(out)]
    if engine in ("vina", "smina", "gnina"):
        cmd += ["--exhaustiveness", "8", "--num-modes", "9", "--seed", "101", "--cpu", "8"]
    return cmd


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--engines", default=",".join(ENGINES))
    ap.add_argument("--systems", default=",".join(SYSTEMS))
    a = ap.parse_args()
    print("dock2md from:", c.check_tree(), flush=True)
    out = Path(a.out) / "E"
    for sid in a.systems.split(","):
        p = c.paths(sid)
        for eng in a.engines.split(","):
            d = out / sid / eng
            if (d / "result.json").exists():
                continue
            d.mkdir(parents=True, exist_ok=True)
            rc, o, e, dt = c.run(cmd_for(eng, p, d / "out"), cwd=d, log=d / "cmd.log", timeout=1800)
            res = dict(sid=sid, engine=eng, rc=rc, cls=c.outcome(rc, e), elapsed=dt)
            rep = d / "out" / "validation_report.json"
            if res["cls"] != "succeeded":
                res["reason"] = c.reason(e)
            elif rep.exists():
                j = json.loads(rep.read_text())
                res.update({k: j.get(k) for k in ("status", "top_scored_pose", "top_scored_score", "top_scored_rmsd", "best_rmsd",
                                                  "best_score", "num_poses", "ranking_status", "sampling_status")})
                res["poses"] = j.get("poses")
            (d / "result.json").write_text(json.dumps(res))
            print(sid, eng, res["cls"], round(dt, 1), flush=True)


if __name__ == "__main__":
    main()
