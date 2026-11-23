"""Part D (D1): per-pose Jaccard similarity of the interaction fingerprint to the crystal ligand's, on the poses
of Part A pass p1 (protocol section 6). The crystal ligand is prepared with Meeko (explicit hydrogens added to its
heavy-atom coordinates) and placed beside the poses as one more compound, XTAL, so reference and poses go through
the same reconstruction. D2 (PLIP on kept complexes) was dropped before the run; see the protocol."""
from __future__ import annotations

import argparse
import csv
import json
import shutil
from pathlib import Path

import common as c


def crystal_h(crystal: Path, out: Path):
    from rdkit import Chem
    m = Chem.MolFromMolFile(str(crystal), removeHs=False)
    mh = Chem.AddHs(m, addCoords=True)
    Chem.MolToMolFile(mh, str(out))


def prepare_xtal(crystal: Path, d: Path):
    h = d / "crystal_H.sdf"
    crystal_h(crystal, h)
    prep = d / "xtal_prep.pdbqt"
    rc, o, e, dt = c.run([c.PY, str(c.ENV_BIN / "mk_prepare_ligand.py"), "-i", str(h), "-o", str(prep)])
    if rc != 0 or not prep.exists():
        raise RuntimeError("Meeko failed on the crystal ligand: " + (e.strip().splitlines() or [""])[-1][:200])
    body = [l for l in prep.read_text().splitlines() if l.strip() and not l.startswith("MODEL")]
    return "MODEL 1\nREMARK VINA RESULT:     0.000      0.000      0.000\n" + "\n".join(body) + "\nENDMDL\n"


def run_one(sid, out, ain):
    d = out / "D" / sid
    done = d / "result.json"
    if done.exists():
        return
    (d / "in").mkdir(parents=True, exist_ok=True); (d / "ref").mkdir(exist_ok=True)
    p = c.paths(sid)
    a = json.loads((ain / "A" / "p1" / sid / "result.json").read_text())
    res = dict(sid=sid, a_cls=a["cls"])
    if a["cls"] != "succeeded" or "scores" not in a or "rmsds" not in a:
        res["cls"] = "not_run"
        res["reason"] = "Part A pass p1 did not produce poses: " + a.get("reason", a["cls"])
        done.write_text(json.dumps(res))
        return
    poses = sorted((ain / "A" / "p1" / sid / "out" / "poses").glob("*_out.pdbqt"))[0]
    shutil.copy(poses, d / "in" / f"{sid}.pdbqt")
    try:
        (d / "in" / "XTAL.pdbqt").write_text(prepare_xtal(p["crystal"], d))
    except Exception as exc:
        res.update(cls="crashed", reason=f"{type(exc).__name__}: {exc}"[:300])
        done.write_text(json.dumps(res))
        return
    shutil.copy(p["crystal"], d / "ref" / "XTAL.sdf")
    shutil.copy(p["crystal"], d / "ref" / f"{sid}.sdf")
    cmd = [c.PY, "-m", "dock2md", "screen", "-r", str(p["protein"]), "-d", str(d / "in"), "--ligand-dir", str(d / "ref"),
           "--engine", "vina", "--pose", f"1-{len(a['scores'])}", "--reference-id", "XTAL", "--reference-pose", "1",
           "-o", str(d / "out"), "--overwrite", "--quiet"]
    rc, o, e, dt = c.run(cmd, cwd=d, log=d / "cmd.log")
    res.update(rc=rc, cls=c.outcome(rc, e), elapsed=dt)
    if res["cls"] != "succeeded":
        res["reason"] = c.reason(e)
    else:
        sim = {}
        with open(d / "out" / "comparison.csv") as f:
            for r in csv.DictReader(f):
                if r["identifier"] == sid:
                    sim[int(r["pose"])] = float(r["jaccard_similarity"])
        res["sim"] = sim
        res["scores"] = a["scores"]
        res["rmsds"] = a["rmsds"]
    done.write_text(json.dumps(res))
    print(sid, res["cls"], flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--a-out", required=True, help="the Part A study directory (pass p1 poses)")
    ap.add_argument("--only", default="")
    a = ap.parse_args()
    print("dock2md from:", c.check_tree(), flush=True)
    out = Path(a.out)
    sids = c.systems()
    if a.only:
        sids = [s for s in sids if s in a.only.split(",")]
    for sid in sids:
        run_one(sid, out, Path(a.a_out))


if __name__ == "__main__":
    main()
