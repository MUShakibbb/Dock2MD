"""Driver for docs/validation/REDOCKING_EXTERNAL_PROTOCOL_2026-11-12.md (arms A, B, B25).

One system per call of `run_one`; results are appended to <out>/results.jsonl and a system whose
result.json exists is skipped, so the run can be stopped and resumed. The driver refuses to run
unless dock2md is imported from the worktree this file lives in.
"""
from __future__ import annotations

import argparse
import json
import math
import os
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve()
WORKTREE = HERE.parents[2]
ENV_BIN = Path.home() / "miniconda3/envs/dock2md/bin"
PY = str(ENV_BIN / "python")
VINA = "/usr/bin/vina"
TIMEOUT_S = 3600


def tool_env() -> dict:
    env = dict(os.environ)
    env["PYTHONNOUSERSITE"] = "1"
    env["PYTHONPATH"] = str(WORKTREE / "src")
    env["PATH"] = "/usr/bin:" + str(ENV_BIN) + ":" + env.get("PATH", "")
    return env


def check_tree() -> str:
    code = "import dock2md,sys;print(dock2md.__file__)"
    got = subprocess.run([PY, "-c", code], env=tool_env(), capture_output=True, text=True).stdout.strip()
    if not got.startswith(str(WORKTREE / "src")):
        raise SystemExit(f"STOP: dock2md imported from {got}, not from {WORKTREE}/src")
    return got


def run(cmd, cwd, log, timeout=TIMEOUT_S):
    t0 = time.time()
    try:
        p = subprocess.run(cmd, cwd=cwd, env=tool_env(), capture_output=True, text=True, timeout=timeout)
        rc, out, err = p.returncode, p.stdout, p.stderr
    except subprocess.TimeoutExpired as exc:
        rc, out, err = -9, exc.stdout or "", (exc.stderr or "") + "\nTIMEOUT"
    Path(log).write_text(f"$ {' '.join(map(str, cmd))}\nrc={rc}\n--- stdout\n{out}\n--- stderr\n{err}\n")
    return rc, out, err, time.time() - t0


def heavy_coords(sdf: Path):
    from rdkit import Chem
    mol = Chem.SDMolSupplier(str(sdf), removeHs=False, sanitize=False)[0]
    conf = mol.GetConformer()
    return [tuple(conf.GetAtomPosition(a.GetIdx())) for a in mol.GetAtoms() if a.GetAtomicNum() > 1]


def box_for(arm: str, crystal: Path):
    xyz = heavy_coords(crystal)
    if arm == "B":
        lo = [min(c[i] for c in xyz) for i in range(3)]
        hi = [max(c[i] for c in xyz) for i in range(3)]
        return [(l + h) / 2 for l, h in zip(lo, hi)], [h - l + 8.0 for l, h in zip(lo, hi)]
    mean = [sum(c[i] for c in xyz) / len(xyz) for i in range(3)]
    return mean, [25.0, 25.0, 25.0]


def top_and_min_rmsd(crystal: Path, pose_sdf: Path):
    from spyrmsd import io, rmsd
    ref = io.loadmol(str(crystal)); ref.strip()
    vals = []
    for m in io.loadallmols(str(pose_sdf)):
        m.strip()
        vals.append(float(rmsd.symmrmsd(ref.coordinates, m.coordinates, ref.atomicnums, m.atomicnums,
                                        ref.adjacency_matrix, m.adjacency_matrix)))
    return vals


def vina_scores(pdbqt: Path):
    return [float(l.split()[3]) for l in pdbqt.read_text().splitlines() if l.startswith("REMARK VINA RESULT")]


def run_one(arm, seed, sid, data, out, cpu):
    sysdir = Path(out) / arm / f"seed{seed}" / sid
    done = sysdir / "result.json"
    if done.exists():
        return None
    sysdir.mkdir(parents=True, exist_ok=True)
    src = Path(data) / "astex_diverse_set" / sid
    prot, crystal, start = src / f"{sid}_protein.pdb", src / f"{sid}_ligand.sdf", src / f"{sid}_ligand_start_conf.sdf"
    res = dict(arm=arm, seed=seed, id=sid, cls="crashed", rc=None, elapsed=None, note="")
    t0 = time.time()
    try:
        if arm == "A":
            cmd = [PY, "-m", "dock2md", "validate-docking", "--receptor", str(prot), "--crystal-ligand", str(crystal),
                   "--dock-ligand", str(start), "--engine", "vina", "--exhaustiveness", "8", "--num-modes", "9",
                   "--seed", str(seed), "--cpu", str(cpu), "--no-figure", "--quiet", "-o", str(sysdir / "out")]
            rc, o, e, dt = run(cmd, sysdir, sysdir / "cmd.log")
            res.update(rc=rc, elapsed=dt)
            if rc == 0:
                res["cls"] = "succeeded"
            else:
                res["cls"] = "refused" if ("Error" in e or "error" in e) and "Traceback" not in e else "crashed"
                res["note"] = (e.strip().splitlines() or [""])[-1][:300]
        else:
            center, size = box_for(arm, crystal)
            res["box"] = dict(center=center, size=size)
            steps = [
                [PY, str(ENV_BIN / "mk_prepare_receptor.py"), "--read_pdb", str(prot), "-o", str(sysdir / "rec"), "-p"],
                [PY, str(ENV_BIN / "mk_prepare_ligand.py"), "-i", str(start), "-o", str(sysdir / "lig.pdbqt")],
                [VINA, "--receptor", str(sysdir / "rec.pdbqt"), "--ligand", str(sysdir / "lig.pdbqt"),
                 "--center_x", f"{center[0]:.3f}", "--center_y", f"{center[1]:.3f}", "--center_z", f"{center[2]:.3f}",
                 "--size_x", f"{size[0]:.3f}", "--size_y", f"{size[1]:.3f}", "--size_z", f"{size[2]:.3f}",
                 "--exhaustiveness", "8", "--num_modes", "9", "--seed", str(seed), "--cpu", str(cpu),
                 "--out", str(sysdir / "out.pdbqt")],
                [PY, str(ENV_BIN / "mk_export.py"), str(sysdir / "out.pdbqt"), "-s", str(sysdir / "out.sdf")],
            ]
            ok, total = True, 0.0
            for i, c in enumerate(steps):
                rc, o, e, dt = run(c, sysdir, sysdir / f"step{i}.log")
                total += dt
                if rc != 0:
                    ok = False
                    res.update(rc=rc, cls="refused" if "Traceback" not in e and rc > 0 else "crashed",
                               note=f"step{i}: " + (e.strip().splitlines() or [""])[-1][:300])
                    break
            res["elapsed"] = total
            if ok:
                vals = top_and_min_rmsd(crystal, sysdir / "out.sdf")
                res.update(rc=0, cls="succeeded", rmsd_top=vals[0], rmsd_min=min(vals), n_poses=len(vals),
                           scores=vina_scores(sysdir / "out.pdbqt"))
    except Exception as exc:  # a driver-side failure is recorded, never hidden
        res.update(cls="crashed", note=f"driver: {type(exc).__name__}: {exc}"[:300])
    res["wall"] = time.time() - t0
    done.write_text(json.dumps(res))
    with open(Path(out) / "results.jsonl", "a") as f:
        f.write(json.dumps(res) + "\n")
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--arm", required=True, choices=["A", "B", "B25"])
    ap.add_argument("--seeds", default="101,202,303")
    ap.add_argument("--data", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--cpu", type=int, default=6)
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--only", default="")
    a = ap.parse_args()
    print("dock2md from:", check_tree(), flush=True)
    ids = [l.strip() for l in (Path(a.data) / "astex_diverse_set_ids.txt").read_text().split() if l.strip()]
    if a.only:
        ids = [i for i in ids if i in a.only.split(",")]
    if a.limit:
        ids = ids[: a.limit]
    for seed in [int(s) for s in a.seeds.split(",")]:
        for sid in ids:
            r = run_one(a.arm, seed, sid, a.data, a.out, a.cpu)
            if r:
                print(a.arm, seed, sid, r["cls"], r.get("rmsd_top"), f'{r["wall"]:.0f}s', flush=True)


if __name__ == "__main__":
    main()
