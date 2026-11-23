"""Driver for docs/validation/DOCKED_POSE_HANDOVER_PROTOCOL_2026-11-12.md.

Stage 1 docks the Open Babel-prepared ligand (condition P2). Stage 2 runs the three routes (R1 Dock2MD,
R2 Meeko export, R3 Open Babel) on every pose of both conditions and compares the returned ligand with the
reference by standard-InChI layers. Resumable: a (condition, system) with a done marker is skipped.
"""
from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

WORKTREE = Path(__file__).resolve().parents[2]
ENV_BIN = Path.home() / "miniconda3/envs/dock2md/bin"
PY = str(ENV_BIN / "python")
VINA = "/usr/bin/vina"
OBABEL = str(ENV_BIN / "obabel")
TIMEOUT = 300
LAYERS = ("c", "h", "q", "p", "b", "t", "m", "s")


def tool_env():
    env = dict(os.environ)
    env.update(PYTHONNOUSERSITE="1", PYTHONPATH=str(WORKTREE / "src"))
    env["PATH"] = "/usr/bin:" + str(ENV_BIN) + ":" + env.get("PATH", "")
    return env


def check_tree():
    got = subprocess.run([PY, "-c", "import dock2md;print(dock2md.__file__)"], env=tool_env(),
                         capture_output=True, text=True).stdout.strip()
    if not got.startswith(str(WORKTREE / "src")):
        raise SystemExit(f"STOP: dock2md imported from {got}")
    return got


def run(cmd, cwd=None, timeout=TIMEOUT):
    try:
        p = subprocess.run(cmd, cwd=cwd, env=tool_env(), capture_output=True, text=True, timeout=timeout)
        return p.returncode, p.stdout, p.stderr
    except subprocess.TimeoutExpired as exc:
        return -9, exc.stdout or "", (exc.stderr or "") + "\nTIMEOUT"


# ---------------------------------------------------------------- evaluation
def inchi_of_mol(mol):
    from rdkit import Chem
    from rdkit.Chem import inchi
    Chem.AssignStereochemistryFrom3D(mol)
    m = Chem.RemoveAllHs(mol, sanitize=True)  # sanitize=True: aromatic N-H cannot be kekulised otherwise
    return inchi.MolToInchi(m)


def read_all(path):
    from rdkit import Chem
    return [m for m in Chem.SDMolSupplier(str(path), removeHs=False, sanitize=True)]


def layers(inchi_str):
    parts = (inchi_str or "").split("/")
    out = {"formula": parts[1] if len(parts) > 1 else ""}
    for p in parts[2:]:
        if p:
            out[p[0]] = p[1:]
    return out


def compare(ref_inchi, got_inchi):
    a, b = layers(ref_inchi), layers(got_inchi)
    diff = [k for k in ("formula",) + LAYERS if a.get(k) != b.get(k)]
    return diff


def classify_row(ref_inchi, mol):
    if mol is None:
        return "failed", [], "unreadable output"
    try:
        got = inchi_of_mol(mol)
    except Exception as exc:
        return "failed", [], f"inchi: {type(exc).__name__}: {exc}"[:200]
    diff = compare(ref_inchi, got)
    return ("identical" if not diff else "differs"), diff, ""


# ---------------------------------------------------------------- stages
def systems(runs):
    out = []
    for f in sorted((runs / "B" / "seed101").glob("*/result.json")):
        r = json.loads(f.read_text())
        if r["cls"] == "succeeded":
            out.append(r["id"])
    return out


def stage_p2(sid, runs, data, outroot, cpu):
    d = outroot / "P2" / sid
    done = d / "dock.json"
    if done.exists():
        return json.loads(done.read_text())
    d.mkdir(parents=True, exist_ok=True)
    src = data / "astex_diverse_set" / sid
    b = runs / "B" / "seed101" / sid
    box = json.loads((b / "result.json").read_text())["box"]
    res = dict(sid=sid, status="failed", note="")
    rc, o, e = run([OBABEL, str(src / f"{sid}_ligand_start_conf.sdf"), "-O", str(d / "lig_ob.pdbqt")])
    if rc != 0 or not (d / "lig_ob.pdbqt").exists():
        res["note"] = "obabel: " + (e.strip().splitlines() or [""])[-1][:200]
    else:
        c, s = box["center"], box["size"]
        rc, o, e = run([VINA, "--receptor", str(b / "rec.pdbqt"), "--ligand", str(d / "lig_ob.pdbqt"),
                        "--center_x", f"{c[0]:.3f}", "--center_y", f"{c[1]:.3f}", "--center_z", f"{c[2]:.3f}",
                        "--size_x", f"{s[0]:.3f}", "--size_y", f"{s[1]:.3f}", "--size_z", f"{s[2]:.3f}",
                        "--exhaustiveness", "8", "--num_modes", "9", "--seed", "101", "--cpu", str(cpu),
                        "--out", str(d / "out.pdbqt")], timeout=3600)
        res.update(status="docked" if rc == 0 else "failed", note="" if rc == 0 else (e.strip().splitlines() or [""])[-1][:200])
    done.write_text(json.dumps(res))
    return res


def poses_file(cond, sid, runs, outroot):
    return (runs / "B" / "seed101" / sid / "out.pdbqt") if cond == "P1" else (outroot / "P2" / sid / "out.pdbqt")


def route_r1_pose(cond, sid, pose, data, runs, outroot):
    d = outroot / cond / sid / "r1"
    d.mkdir(parents=True, exist_ok=True)
    src = data / "astex_diverse_set" / sid
    ref = src / f"{sid}_ligand.sdf"
    bdir, lig = d / f"build_{pose}", d / f"lig_{pose}.sdf"
    rc, o, e = run([PY, "-m", "dock2md", "build", "-r", str(src / f"{sid}_protein.pdb"),
                    "-d", str(poses_file(cond, sid, runs, outroot)), "-l", str(ref), "--pose", str(pose),
                    "--engine", "vina", "--mode", "md", "-o", str(bdir), "--overwrite", "--quiet"])
    cands = sorted(bdir.glob("*.pdb")) if bdir.is_dir() else []
    if rc == 0 and not cands:
        return pose, "failed", None, "build wrote no complex PDB"
    cplx = cands[0] if cands else None
    if rc != 0:
        return pose, ("refused" if "DOCK2MD_OUTCOME: typed_error" in e else "failed"), None, (e.strip().splitlines() or [""])[-1][:240]
    rc, o, e = run([PY, "-m", "dock2md", "reconstruct-ligand", "-c", str(cplx), "-l", str(ref), "-o", str(lig)])
    if rc != 0:
        return pose, ("refused" if "DOCK2MD_OUTCOME: typed_error" in e else "failed"), None, (e.strip().splitlines() or [""])[-1][:240]
    ms = read_all(lig)
    return pose, "ok", (ms[0] if ms else None), ""


def stage_routes(cond, sid, data, runs, outroot, jobs):
    d = outroot / cond / sid
    done = d / "routes.json"
    if done.exists():
        return []
    d.mkdir(parents=True, exist_ok=True)
    src = data / "astex_diverse_set" / sid
    from rdkit import Chem
    ref_mol = Chem.MolFromMolFile(str(src / f"{sid}_ligand.sdf"), removeHs=False)
    ref_inchi = inchi_of_mol(ref_mol)
    pf = poses_file(cond, sid, runs, outroot)
    rows = []
    # R1: through the shipped command line, one pose at a time
    with ThreadPoolExecutor(max_workers=jobs) as ex:
        futs = [ex.submit(route_r1_pose, cond, sid, p, data, runs, outroot) for p in range(1, 10)]
        for fu in futs:
            pose, st, mol, note = fu.result()
            if st == "ok":
                st, diff, note = classify_row(ref_inchi, mol)
            else:
                diff = []
            rows.append(dict(sid=sid, cond=cond, route="R1", pose=pose, status=st, layers=diff, note=note))
    # R2 and R3: whole file at once
    for route, cmd, out in (("R2", [PY, str(ENV_BIN / "mk_export.py"), str(pf), "-s", str(d / "r2.sdf")], d / "r2.sdf"),
                            ("R3", [OBABEL, str(pf), "-O", str(d / "r3.sdf")], d / "r3.sdf")):
        rc, o, e = run(cmd)
        if rc != 0 or not out.exists():
            msg = (e.strip().splitlines() or [""])[-1][:240]
            st = "refused" if rc > 0 and "Traceback" not in e else "failed"
            for p in range(1, 10):
                rows.append(dict(sid=sid, cond=cond, route=route, pose=p, status=st, layers=[], note=msg))
            continue
        ms = read_all(out)
        for p in range(1, 10):
            mol = ms[p - 1] if p - 1 < len(ms) else None
            st, diff, note = classify_row(ref_inchi, mol)
            rows.append(dict(sid=sid, cond=cond, route=route, pose=p, status=st, layers=diff, note=note))
    done.write_text("1")
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", required=True)
    ap.add_argument("--runs", required=True, help="redocking_external runs directory (arm B, seed 101)")
    ap.add_argument("--out", required=True)
    ap.add_argument("--cpu", type=int, default=6)
    ap.add_argument("--only", default="")
    a = ap.parse_args()
    print("dock2md from:", check_tree(), flush=True)
    data, runs, outroot = Path(a.data), Path(a.runs), Path(a.out)
    outroot.mkdir(parents=True, exist_ok=True)
    sids = systems(runs)
    if a.only:
        sids = [s for s in sids if s in a.only.split(",")]
    print(f"{len(sids)} systems", flush=True)
    for sid in sids:
        r = stage_p2(sid, runs, data, outroot, a.cpu)
        print("P2 dock", sid, r["status"], flush=True)
    for cond in ("P1", "P2"):
        for sid in sids:
            if cond == "P2" and not (outroot / "P2" / sid / "out.pdbqt").exists():
                continue
            t0 = time.time()
            rows = stage_routes(cond, sid, data, runs, outroot, a.cpu)
            with open(outroot / "results.jsonl", "a") as f:
                for r in rows:
                    f.write(json.dumps(r) + "\n")
            print(cond, sid, f"{time.time() - t0:.0f}s", flush=True)


if __name__ == "__main__":
    main()
