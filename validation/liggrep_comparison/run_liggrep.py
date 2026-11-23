"""Driver for docs/validation/LIGGREP_FILTER_PROTOCOL_2026-11-12.md.

Per system: derive tool-neutral tests from the crystal complex (receptor N/O within 3.5 A of a ligand N/O),
run Dock2MD `screen --require-features` once on the poses, run LigGrep once per partner atom and cutoff,
and record per (test, pose) outcomes with the pose RMSD. Resumable: a system with a done marker is skipped.
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import re
import subprocess
import sys
from pathlib import Path

WORKTREE = Path(__file__).resolve().parents[2]
ENV_BIN = Path.home() / "miniconda3/envs/dock2md/bin"
PY = str(ENV_BIN / "python")
LG_PY = "/home/mushakibbb/.claude/jobs/fcc175c9/tmp/env_liggrep/bin/python"
LG_SRC = "/home/mushakibbb/.claude/jobs/fcc175c9/tmp/liggrep_src/liggrep.py"
CRYSTAL_CUTOFF = 3.5
LG_CUTOFFS = (3.5, 4.1)
TIMEOUT = 900


def tool_env():
    env = dict(os.environ)
    env.update(PYTHONNOUSERSITE="1", PYTHONPATH=str(WORKTREE / "src"))
    env["PATH"] = "/usr/bin:" + str(ENV_BIN) + ":" + env.get("PATH", "")
    return env


def run(cmd, cwd=None, timeout=TIMEOUT, env=None):
    try:
        p = subprocess.run(cmd, cwd=cwd, env=env or tool_env(), capture_output=True, text=True, timeout=timeout)
        return p.returncode, p.stdout, p.stderr
    except subprocess.TimeoutExpired as exc:
        return -9, exc.stdout or "", (exc.stderr or "") + "\nTIMEOUT"


def check_tree():
    got = subprocess.run([PY, "-c", "import dock2md;print(dock2md.__file__)"], env=tool_env(),
                         capture_output=True, text=True).stdout.strip()
    if not got.startswith(str(WORKTREE / "src")):
        raise SystemExit(f"STOP: dock2md imported from {got}")
    return got


# ------------------------------------------------------------ crystal tests
def receptor_no_atoms(pdb: Path):
    """N/O atoms of standard-residue ATOM records: (chain, resname, resnum_str, icode, atomname, xyz)."""
    out = []
    for ln in pdb.read_text().splitlines():
        if not ln.startswith("ATOM"):
            continue
        name = ln[12:16].strip()
        el = (ln[76:78].strip() or name[:1]).upper()
        if el not in ("N", "O"):
            continue
        out.append((ln[21], ln[17:20].strip(), ln[22:26].strip(), ln[26].strip(), name,
                    (float(ln[30:38]), float(ln[38:46]), float(ln[46:54]))))
    return out


def ligand_no_xyz(sdf: Path):
    from rdkit import Chem
    m = Chem.MolFromMolFile(str(sdf), removeHs=False)
    conf = m.GetConformer()
    return [tuple(conf.GetAtomPosition(a.GetIdx())) for a in m.GetAtoms() if a.GetSymbol() in ("N", "O")]


def derive_tests(pdb: Path, sdf: Path):
    import math
    lig = ligand_no_xyz(sdf)
    tests = {}
    for ch, rn, num, ic, an, xyz in receptor_no_atoms(pdb):
        if any(math.dist(xyz, l) <= CRYSTAL_CUTOFF for l in lig):
            tests.setdefault((ch, rn, num, ic), []).append(an)
    return tests


# ------------------------------------------------------------ poses
def split_poses(pdbqt: Path, outdir: Path):
    outdir.mkdir(parents=True, exist_ok=True)
    n = 0
    for blk in pdbqt.read_text().split("ENDMDL"):
        lines = [l for l in blk.splitlines() if l.startswith(("ATOM", "HETATM"))]
        if lines:
            n += 1
            (outdir / f"pose_{n}.pdbqt").write_text("\n".join(lines) + "\n")
    return n


def pose_rmsds(crystal: Path, pose_sdf: Path):
    from spyrmsd import io, rmsd
    ref = io.loadmol(str(crystal)); ref.strip()
    vals = []
    for m in io.loadallmols(str(pose_sdf)):
        m.strip()
        vals.append(float(rmsd.symmrmsd(ref.coordinates, m.coordinates, ref.atomicnums, m.atomicnums,
                                        ref.adjacency_matrix, m.adjacency_matrix)))
    return vals


# ------------------------------------------------------------ arms
def arm_dock2md(sid, pdb, sdf, pdbqt, n_poses, tests, root):
    d = root / "dock2md" / sid
    (d / "in").mkdir(parents=True, exist_ok=True); (d / "ref").mkdir(exist_ok=True)
    (d / "in" / f"{sid}.pdbqt").write_text(pdbqt.read_text())
    (d / "ref" / f"{sid}.sdf").write_text(sdf.read_text())
    feats = [f"{ch}:{rn}{num}{ic}:hydrogen_bond" for (ch, rn, num, ic) in tests]
    cmd = [PY, "-m", "dock2md", "screen", "-r", str(pdb), "-d", str(d / "in"), "--ligand-dir", str(d / "ref"),
           "--engine", "vina", "--pose", f"1-{n_poses}", "--reference-id", sid, "--reference-pose", "1",
           "-o", str(d / "out"), "--overwrite", "--require-features", *feats, "--require-mode", "all", "--quiet"]
    rc, o, e = run(cmd)
    (d / "cmd.log").write_text(f"rc={rc}\n{o}\n{e}")
    if rc != 0:
        return None, (e.strip().splitlines() or [""])[-1][:240]
    matched = {}
    with open(d / "out" / "retention_detail.csv") as f:
        for r in csv.DictReader(f):
            matched[int(r["pose"])] = set(x for x in (r.get("matched_required_features") or "").split(";") if x)
    return matched, ""


def arm_liggrep(sid, pdb, tests, n_poses, root, cutoff):
    """Returns {(test_key, pose): bool} for one cutoff; a test passes if any partner atom passes."""
    d = root / "liggrep" / sid
    d.mkdir(parents=True, exist_ok=True)
    res = {}
    err = ""
    for key, atoms in tests.items():
        ch, rn, num, ic = key
        if ic or not num.lstrip("-").isdigit():
            for p in range(1, n_poses + 1):
                res[(key, p)] = None  # insertion code: not expressible; excluded in the analysis
            continue
        passed = {p: False for p in range(1, n_poses + 1)}
        for an in atoms:
            fj = d / f"f_{ch}{num}_{an}_{cutoff}.json"
            fj.write_text(json.dumps([{"ligandSubstructSMARTS": "[#7,#8]", "distance": cutoff,
                                        "receptorAtom": {"chain": ch, "resid": int(num), "atomname": an}}]))
            outf = d / f"o_{ch}{num}_{an}_{cutoff}.txt"
            rc, o, e = run([LG_PY, LG_SRC, str(pdb), str(root / "poses" / sid / "*.pdbqt"), str(fj), "-f", str(outf), "-v"],
                           env={**os.environ, "PYTHONNOUSERSITE": "1"})
            if rc != 0 or not outf.exists():
                err = (e.strip().splitlines() or [""])[-1][:200]
                continue
            for ln in outf.read_text().splitlines():
                m = re.match(r'Molecule\s+"?pose_(\d+)\.pdbqt"?.*passes all filters', ln)
                if m and int(m.group(1)) in passed:
                    passed[int(m.group(1))] = True
        for p in range(1, n_poses + 1):
            res[(key, p)] = passed[p]
    return res, err


def process(sid, data, runs, root):
    done = root / "done" / f"{sid}.json"
    if done.exists():
        return []
    src = data / "astex_diverse_set" / sid
    pdb, sdf = src / f"{sid}_protein.pdb", src / f"{sid}_ligand.sdf"
    b = runs / "B" / "seed101" / sid
    pdbqt, posesdf = b / "out.pdbqt", b / "out.sdf"
    n_poses = split_poses(pdbqt, root / "poses" / sid)
    rm = pose_rmsds(sdf, posesdf)
    tests = derive_tests(pdb, sdf)
    rows, note = [], ""
    if tests:
        matched, derr = arm_dock2md(sid, pdb, sdf, pdbqt, n_poses, tests, root)
        l35, e1 = arm_liggrep(sid, pdb, tests, n_poses, root, LG_CUTOFFS[0])
        l41, e2 = arm_liggrep(sid, pdb, tests, n_poses, root, LG_CUTOFFS[1])
        note = "; ".join(x for x in (derr, e1, e2) if x)
        for key in tests:
            ch, rn, num, ic = key
            feat = f"{ch}:{rn}{num}{ic}:hydrogen_bond"
            for p in range(1, n_poses + 1):
                rows.append(dict(sid=sid, test=f"{ch}:{rn}{num}{ic}", atoms=tests[key], pose=p,
                                 rmsd=rm[p - 1] if p - 1 < len(rm) else None,
                                 D=None if matched is None else (feat in matched.get(p, set())),
                                 L35=l35.get((key, p)), L41=l41.get((key, p))))
    (root / "done").mkdir(parents=True, exist_ok=True)
    done.write_text(json.dumps(dict(sid=sid, tests=len(tests), poses=n_poses, note=note)))
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", required=True)
    ap.add_argument("--runs", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--only", default="")
    a = ap.parse_args()
    print("dock2md from:", check_tree(), flush=True)
    data, runs, root = Path(a.data), Path(a.runs), Path(a.out)
    root.mkdir(parents=True, exist_ok=True)
    sids = []
    for f in sorted((runs / "B" / "seed101").glob("*/result.json")):
        r = json.loads(f.read_text())
        if r["cls"] == "succeeded":
            sids.append(r["id"])
    if a.only:
        sids = [s for s in sids if s in a.only.split(",")]
    print(len(sids), "systems", flush=True)
    for sid in sids:
        rows = process(sid, data, runs, root)
        with open(root / "results.jsonl", "a") as f:
            for r in rows:
                f.write(json.dumps(r) + "\n")
        print(sid, len(rows), "rows", flush=True)


if __name__ == "__main__":
    main()
