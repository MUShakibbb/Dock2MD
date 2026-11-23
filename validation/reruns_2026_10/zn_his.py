"""Zn-ligand coordination over the VAL-005 (1CIL) v1 production trajectories.

Coordinating atoms are defined from the first frame (the prepared structure's own geometry), not from
literature residue numbers: every N/O/S heavy atom within 2.6 A of ZN. Then each distance is tracked
over the whole production trajectory in every v1 replica.
"""
import sys
from pathlib import Path

import MDAnalysis as mda
import numpy as np

root = Path("/home/mushakibbb/Gromacs/claude/experiments/VAL-005_1CIL")
runs = ["run_output_v1"] + [f"run_output_v1_dd151_replica_0{i}" for i in (2, 3, 4, 5)]

for run in runs:
    sim = root / run / "sim"
    tpr, xtc = sim / "production.gro", sim / "production.xtc"
    if not (tpr.exists() and xtc.exists()):
        print(f"{run}: MISSING production.gro/xtc")
        continue
    u = mda.Universe(str(tpr), str(xtc))
    zn = u.select_atoms("resname ZN or name ZN")
    if len(zn) != 1:
        print(f"{run}: expected 1 ZN, found {len(zn)}")
        continue
    u.trajectory[0]
    cand = u.select_atoms("(name N* or name O* or name S*) and not resname SOL HOH WAT", updating=False)
    d0 = np.linalg.norm(cand.positions - zn.positions[0], axis=1)
    sel = cand[d0 < 2.6]
    labels = [f"{a.resname}{a.resid}:{a.name}" for a in sel]
    series = np.empty((len(u.trajectory), len(sel)))
    for i, ts in enumerate(u.trajectory):
        series[i] = np.linalg.norm(sel.positions - zn.positions[0], axis=1)
    print(f"{run}: frames={len(series)} t_end={u.trajectory.time:.0f} ps; first-frame coordination shell within 2.6 A:")
    for lab, col in zip(labels, series.T):
        print(f"    {lab:14s} mean={col.mean():.2f} max={col.max():.2f} min={col.min():.2f} A; frames>3.0A={(col > 3.0).sum()}")
    # any other N/O/S entering <3.0 A during the run that was not in the first-frame shell
    allnos = u.select_atoms("(name N* or name O* or name S*) and not resname SOL HOH WAT")
    newcomers = set()
    for ts in u.trajectory[::10]:
        dd = np.linalg.norm(allnos.positions - zn.positions[0], axis=1)
        for a in allnos[dd < 3.0]:
            lab = f"{a.resname}{a.resid}:{a.name}"
            if lab not in labels:
                newcomers.add(lab)
    print(f"    non-shell N/O/S within 3.0 A at some sampled frame: {sorted(newcomers) or 'none'}")
sys.exit(0)
