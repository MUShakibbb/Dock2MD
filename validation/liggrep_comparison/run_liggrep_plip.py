"""Driver for docs/validation/LIGGREP_FILTER_PLIP_ADDENDUM_2026-11-13.md (PLIP-defined arm).

Per system: run `dock2md interactions --complex-dir` on the crystal complex (protein + crystal ligand) to
get the receptor hydrogen-bond contacts PLIP reports; each (residue, partner atom) is a test. Then run
`dock2md screen --require-features` once on the poses (Dock2MD arm, hydrogen-bond requirement), read the
same run's interactions.csv for the residue-only variant, and run LigGrep once per partner atom and cutoff.
Resumable: a system with a done marker is skipped. Helpers are imported from run_liggrep.py (EV-BENCH-302).
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import run_liggrep as base  # noqa: E402

MATCH_TOL = 0.05  # A, PLIP coordinates (3 decimals) against the protein file


def crystal_complex(pdb: Path, sdf: Path, out: Path) -> None:
    """Protein ATOM records + the crystal ligand as HETATM residue LIG, chain L (hydrogens kept)."""
    from rdkit import Chem
    m = Chem.MolFromMolFile(str(sdf), removeHs=False)
    conf = m.GetConformer()
    lines = [l for l in pdb.read_text().splitlines() if l.startswith("ATOM")]
    serial = max(int(l[6:11]) for l in lines) + 1
    counts = {}
    for a in m.GetAtoms():
        sym = a.GetSymbol()
        counts[sym] = counts.get(sym, 0) + 1
        name = f"{sym}{counts[sym]}"[:4]
        x, y, z = conf.GetAtomPosition(a.GetIdx())
        lines.append(f"HETATM{serial:5d} {name:<4s} LIG L   1    {x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {sym.rjust(2)}")
        serial += 1
    lines.append("END")
    out.write_text("\n".join(lines) + "\n")


def protein_atoms(pdb: Path):
    """[(chain, resnum_str, icode, resname, atomname, xyz)] for ATOM records."""
    out = []
    for ln in pdb.read_text().splitlines():
        if ln.startswith("ATOM"):
            out.append((ln[21], ln[22:26].strip(), ln[26].strip(), ln[17:20].strip(), ln[12:16].strip(),
                        (float(ln[30:38]), float(ln[38:46]), float(ln[46:54]))))
    return out


def plip_tests(sid, pdb, sdf, root):
    """Tests from PLIP on the crystal complex: {(chain, resname, resnum): set(atom names)}, plus bookkeeping."""
    d = root / "crystal" / sid
    (d / "cplx").mkdir(parents=True, exist_ok=True)
    crystal_complex(pdb, sdf, d / "cplx" / f"{sid}.pdb")
    cmd = [base.PY, "-m", "dock2md", "interactions", "--complex-dir", str(d / "cplx"), "--ligand-resname", "LIG",
           "-o", str(d / "interactions.csv"), "--overwrite", "--quiet"]
    rc, o, e = base.run(cmd)
    (d / "cmd.log").write_text(f"rc={rc}\n{o}\n{e}")
    if rc != 0 or not (d / "interactions.coordinates.csv").exists():
        return None, (e.strip().splitlines() or [""])[-1][:240], {}
    atoms = protein_atoms(pdb)
    tests, unmatched, icode_res, types = {}, 0, set(), {}
    icodes = {(a[0], a[1]) for a in atoms if a[2]}
    with open(d / "interactions.coordinates.csv") as f:
        for r in csv.DictReader(f):
            key = (r["protein_chain"], r["protein_resname"], r["protein_resnum"])
            types.setdefault(key, set()).add(r["interaction_type"])
            if r["interaction_type"] != "hydrogen_bond":
                continue
            xyz = (float(r["protein_x"]), float(r["protein_y"]), float(r["protein_z"]))
            hit = [a for a in atoms if a[0] == key[0] and a[1] == key[2] and a[3] == key[1]
                   and math.dist(a[5], xyz) <= MATCH_TOL]
            if (key[0], key[2]) in icodes:
                icode_res.add(key)
                continue
            if not hit:
                unmatched += 1
                continue
            tests.setdefault(key, set()).add(hit[0][4])
    return tests, "", dict(unmatched=unmatched, icode=len(icode_res), types=types)


def arm_dock2md(sid, pdb, sdf, pdbqt, n_poses, tests, root):
    d = root / "dock2md" / sid
    (d / "in").mkdir(parents=True, exist_ok=True); (d / "ref").mkdir(exist_ok=True)
    (d / "in" / f"{sid}.pdbqt").write_text(pdbqt.read_text())
    (d / "ref" / f"{sid}.sdf").write_text(sdf.read_text())
    feats = [f"{ch}:{rn}{num}:hydrogen_bond" for (ch, rn, num) in tests]
    cmd = [base.PY, "-m", "dock2md", "screen", "-r", str(pdb), "-d", str(d / "in"), "--ligand-dir", str(d / "ref"),
           "--engine", "vina", "--pose", f"1-{n_poses}", "--reference-id", sid, "--reference-pose", "1",
           "-o", str(d / "out"), "--overwrite", "--require-features", *feats, "--require-mode", "all", "--quiet"]
    rc, o, e = base.run(cmd)
    (d / "cmd.log").write_text(f"rc={rc}\n{o}\n{e}")
    if rc != 0:
        return None, None, (e.strip().splitlines() or [""])[-1][:240]
    matched = {}
    with open(d / "out" / "retention_detail.csv") as f:
        for r in csv.DictReader(f):
            matched[int(r["pose"])] = set(x for x in (r.get("matched_required_features") or "").split(";") if x)
    at_residue = {}
    with open(d / "out" / "interactions.csv") as f:
        for r in csv.DictReader(f):
            at_residue.setdefault(int(r["pose"]), set()).add((r["protein_chain"], r["protein_resname"], r["protein_resnum"]))
    return matched, at_residue, ""


def arm_liggrep(sid, pdb, tests, n_poses, root, cutoff, lg_py, lg_src):
    d = root / "liggrep" / sid
    d.mkdir(parents=True, exist_ok=True)
    res, err = {}, ""
    unreadable = set()  # poses LigGrep could not read: a tool failure, never a rejection
    for key, atoms in tests.items():
        ch, rn, num = key
        passed = {p: False for p in range(1, n_poses + 1)}
        failed = False
        for an in sorted(atoms):
            fj = d / f"f_{ch}{num}_{an}_{cutoff}.json"
            fj.write_text(json.dumps([{"ligandSubstructSMARTS": "[#7,#8]", "distance": cutoff,
                                        "receptorAtom": {"chain": ch, "resid": int(num), "atomname": an}}]))
            outf = d / f"o_{ch}{num}_{an}_{cutoff}.txt"
            rc, o, e = base.run([lg_py, lg_src, str(pdb), str(root / "poses" / sid / "*.pdbqt"), str(fj), "-f", str(outf), "-v"],
                                env={**base.os.environ, "PYTHONNOUSERSITE": "1"})
            if rc != 0 or not outf.exists():
                err = (e.strip().splitlines() or [""])[-1][:200]
                failed = True
                continue
            for ln in outf.read_text().splitlines():
                m = re.match(r'Molecule\s+"?pose_(\d+)\.pdbqt"?.*passes all filters', ln)
                if m and int(m.group(1)) in passed:
                    passed[int(m.group(1))] = True
                u = re.match(r"Could not create RDKit molecule object: pose_(\d+)\.pdbqt", ln)
                if u:
                    unreadable.add(int(u.group(1)))
        for p in range(1, n_poses + 1):
            res[(key, p)] = None if (failed or p in unreadable) else passed[p]
    if unreadable:
        err = (err + "; " if err else "") + f"LigGrep could not read {len(unreadable)} of {n_poses} poses (RDKit); rows excluded"
    return res, err


def process(sid, data, runs, root, lg_py, lg_src):
    done = root / "done" / f"{sid}.json"
    if done.exists():
        return []
    src = data / "astex_diverse_set" / sid
    pdb, sdf = src / f"{sid}_protein.pdb", src / f"{sid}_ligand.sdf"
    b = runs / "B" / "seed101" / sid
    pdbqt, posesdf = b / "out.pdbqt", b / "out.sdf"
    n_poses = base.split_poses(pdbqt, root / "poses" / sid)
    rm = base.pose_rmsds(sdf, posesdf)
    tests, cerr, info = plip_tests(sid, pdb, sdf, root)
    rows, note = [], cerr
    if tests:
        matched, at_res, derr = arm_dock2md(sid, pdb, sdf, pdbqt, n_poses, tests, root)
        l35, e1 = arm_liggrep(sid, pdb, tests, n_poses, root, base.LG_CUTOFFS[0], lg_py, lg_src)
        l41, e2 = arm_liggrep(sid, pdb, tests, n_poses, root, base.LG_CUTOFFS[1], lg_py, lg_src)
        note = "; ".join(x for x in (cerr, derr, e1, e2) if x)
        for key, atoms in tests.items():
            ch, rn, num = key
            feat = f"{ch}:{rn}{num}:hydrogen_bond"
            for p in range(1, n_poses + 1):
                rows.append(dict(sid=sid, test=f"{ch}:{rn}{num}", atoms=sorted(atoms), pose=p,
                                 rmsd=rm[p - 1] if p - 1 < len(rm) else None,
                                 crystal_types=sorted(info["types"].get(key, [])),
                                 D=None if matched is None else (feat in matched.get(p, set())),
                                 Dres=None if at_res is None else (key in at_res.get(p, set())),
                                 L35=l35.get((key, p)), L41=l41.get((key, p))))
    (root / "done").mkdir(parents=True, exist_ok=True)
    done.write_text(json.dumps(dict(sid=sid, tests=len(tests or {}), poses=n_poses, note=note,
                                     unmatched_atoms=info.get("unmatched", 0), insertion_code_residues=info.get("icode", 0))))
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", required=True)
    ap.add_argument("--runs", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--lg-py", required=True)
    ap.add_argument("--lg-src", required=True)
    ap.add_argument("--only", default="")
    a = ap.parse_args()
    print("dock2md from:", base.check_tree(), flush=True)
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
        rows = process(sid, data, runs, root, a.lg_py, a.lg_src)
        with open(root / "results.jsonl", "a") as f:
            for r in rows:
                f.write(json.dumps(r) + "\n")
        print(sid, len(rows), "rows", flush=True)


if __name__ == "__main__":
    main()
