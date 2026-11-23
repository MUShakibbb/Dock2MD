"""Part C: provenance of the search box in the four modes (protocol section 5).

For systems at positions 0, 3, 6, ... of the sorted list of the 32 (11 systems), the crystal ligand's start
conformer is docked with `run` under four box modes. The box the run reports (run_manifest.json) is compared
with a box recomputed here, independently, from the coordinates: per-axis extrema midpoint, extent + 2 * padding.
Pose outcomes are recorded for description only.
"""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import common as c

PADDING = 4.0
SHELL = 4.0


def ligand_xyz(sdf: Path):
    from rdkit import Chem
    m = Chem.MolFromMolFile(str(sdf), removeHs=False)
    conf = m.GetConformer()
    return [tuple(conf.GetAtomPosition(a.GetIdx())) for a in m.GetAtoms() if a.GetAtomicNum() > 1]


def protein_residue_atoms(pdb: Path):
    """{(chain, resnum, icode, resname): [xyz of heavy atoms]} for ATOM records."""
    out = {}
    for ln in pdb.read_text().splitlines():
        if not ln.startswith("ATOM"):
            continue
        el = (ln[76:78].strip() or ln[12:16].strip()[:1]).upper()
        if el == "H":
            continue
        key = (ln[21], ln[22:26].strip(), ln[26].strip(), ln[17:20].strip())
        out.setdefault(key, []).append((float(ln[30:38]), float(ln[38:46]), float(ln[46:54])))
    return out


def box_of(xyz):
    lo = [min(p[i] for p in xyz) for i in range(3)]
    hi = [max(p[i] for p in xyz) for i in range(3)]
    return [(lo[i] + hi[i]) / 2 for i in range(3)], [hi[i] - lo[i] + 2 * PADDING for i in range(3)]


def shell_residues(pdb, lig):
    res = protein_residue_atoms(pdb)
    keep = []
    for key, atoms in res.items():
        if any(math.dist(a, l) <= SHELL for a in atoms for l in lig):
            keep.append(key)
    return sorted(keep), res


def complex_pdb(pdb: Path, lig_sdf: Path, out: Path):
    from rdkit import Chem
    m = Chem.MolFromMolFile(str(lig_sdf), removeHs=False)
    conf = m.GetConformer()
    lines = [l for l in pdb.read_text().splitlines() if l.startswith("ATOM")]
    serial = max(int(l[6:11]) for l in lines) + 1
    n = {}
    for a in m.GetAtoms():
        if a.GetAtomicNum() == 1:
            continue
        s = a.GetSymbol()
        n[s] = n.get(s, 0) + 1
        x, y, z = conf.GetAtomPosition(a.GetIdx())
        lines.append(f"HETATM{serial:5d} {(s + str(n[s]))[:4]:<4s} LIG L   1    {x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {s.rjust(2)}")
        serial += 1
    lines.append("END")
    out.write_text("\n".join(lines) + "\n")


def modes_for(p, work: Path):
    lig = ligand_xyz(p["crystal"])
    center, size = box_of(lig)
    shell, res = shell_residues(p["protein"], lig)
    tokens = [f"{ch}:{num}{ic}" for (ch, num, ic, _) in shell]
    res_xyz = [a for key in shell for a in res[key]]
    cpl = work / "complex.pdb"
    complex_pdb(p["protein"], p["crystal"], cpl)
    return {
        "center": dict(block=f"""    center:
      enabled: true
      coordinates: [{center[0]:.4f}, {center[1]:.4f}, {center[2]:.4f}]
      size: [{size[0]:.4f}, {size[1]:.4f}, {size[2]:.4f}]""", expected=(center, size), receptor=None, given=(center, size)),
        "ligand": dict(block=c.box_ligand_block(p["crystal"]), expected=box_of(lig), receptor=None, atoms=len(lig)),
        "receptor": dict(block=f"""    autobox_receptor:
      enabled: true
      ligand: L:LIG:1
    padding: {PADDING}""", expected=box_of(lig), receptor=cpl, atoms=len(lig)),
        "residues": dict(block=f"""    autobox_residues:
      enabled: true
      residues: [{', '.join(tokens)}]
    padding: {PADDING}""", expected=box_of(res_xyz), receptor=None, n_residues=len(tokens), atoms=len(res_xyz)),
    }


def run_one(sid, mode, spec, out, p):
    d = out / "C" / sid / mode
    done = d / "result.json"
    if done.exists():
        return
    d.mkdir(parents=True, exist_ok=True)
    cfg = d / "workflow.yaml"
    cfg.write_text(c.workflow_yaml(p, d / "out", seed=101, box_block=spec["block"], receptor=spec["receptor"]))
    (d / "out").mkdir(exist_ok=True)
    rc, o, e, dt = c.run([c.PY, "-m", "dock2md", "run", "--config", str(cfg)], cwd=d, log=d / "cmd.log")
    res = dict(sid=sid, mode=mode, rc=rc, cls=c.outcome(rc, e), elapsed=dt, expected_center=spec["expected"][0],
               expected_size=spec["expected"][1], n_residues=spec.get("n_residues"), expected_atoms=spec.get("atoms"))
    if res["cls"] != "succeeded":
        res["reason"] = c.reason(e)
        res["exc_class"] = c.exc_class(e)
    else:
        m = json.loads((d / "out" / "run_manifest.json").read_text()).get("run_stage", {})
        res["reported_center"], res["reported_size"] = m.get("box_center"), m.get("box_size")
        prov = m.get("box_provenance") or {}
        res["provenance_mode"] = prov.get("mode")
        res["provenance_atom_count"] = prov.get("atom_count")
        res["provenance_padding"] = prov.get("padding")
        poses = sorted((d / "out" / "poses").glob("*_out.pdbqt"))
        if poses:
            sdf = d / "top.sdf"
            if c.export_sdf(poses[0], sdf):
                try:
                    vals = c.top_and_min_rmsd(p["crystal"], sdf)
                    res["rmsd_top"], res["rmsd_min"], res["n_poses"] = vals[0], min(vals), len(vals)
                except Exception as exc:  # recorded
                    res["rmsd_error"] = f"{type(exc).__name__}: {exc}"[:200]
    done.write_text(json.dumps(res))
    print(sid, mode, res["cls"], flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--only", default="")
    a = ap.parse_args()
    print("dock2md from:", c.check_tree(), flush=True)
    out = Path(a.out)
    sids = c.systems()[::3]
    if a.only:
        sids = [s for s in c.systems() if s in a.only.split(",")]
    (out / "C").mkdir(parents=True, exist_ok=True)
    (out / "C" / "systems.json").write_text(json.dumps(sids))
    for sid in sids:
        p = c.paths(sid)
        work = out / "C" / sid
        work.mkdir(parents=True, exist_ok=True)
        specs = modes_for(p, work)
        for mode, spec in specs.items():
            run_one(sid, mode, spec, out, p)


if __name__ == "__main__":
    main()
