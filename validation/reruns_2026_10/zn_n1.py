"""VAL-005 v1 runs: which ligand atom holds the zinc, and what is the Zn first shell (<2.8 A) per frame?

Ligand = resname MOL (ACPYPE name). N1/O1/O2 = sulfonamide N and O (DD-201 S2 doc section 8.8).
"""
import sys
from collections import Counter
from pathlib import Path

import MDAnalysis as mda
import numpy as np

root = Path("/home/mushakibbb/Gromacs/claude/experiments/VAL-005_1CIL")
runs = ["run_output_v1"] + [f"run_output_v1_dd151_replica_0{i}" for i in (2, 3, 4, 5)]
for run in runs:
    sim = root / run / "sim"
    u = mda.Universe(str(sim / "production.gro"), str(sim / "production.xtc"))
    zn = u.select_atoms("resname ZN and name ZN")
    lig = u.select_atoms("resname MOL")
    heavy_nos = u.select_atoms("(name N* or name O* or name S*) and not resname SOL")
    ligN1 = lig.select_atoms("name N1")
    ligO = lig.select_atoms("name O1 or name O2")
    dN1, dO1, dO2, shell_sizes = [], [], [], []
    shells = Counter()
    for ts in u.trajectory:
        z = zn.positions[0]
        dN1.append(np.linalg.norm(ligN1.positions[0] - z))
        dists = np.linalg.norm(ligO.positions - z, axis=1)
        dO1.append(dists[0]); dO2.append(dists[1])
        d = np.linalg.norm(heavy_nos.positions - z, axis=1)
        members = tuple(sorted(f"{a.resname}{a.resid}:{a.name}" for a in heavy_nos[d < 2.8]))
        shells[members] += 1
        shell_sizes.append(len(members))
    dN1, dO1, dO2 = map(np.array, (dN1, dO1, dO2))
    n = len(dN1)
    print(f"{run}: {n} frames")
    print(f"   lig N1  -Zn: mean {dN1.mean():.2f}  min {dN1.min():.2f}  max {dN1.max():.2f} A; frames <2.6 A: {(dN1 < 2.6).sum()}")
    print(f"   lig O1  -Zn: mean {dO1.mean():.2f}  min {dO1.min():.2f}  max {dO1.max():.2f} A; frames <2.6 A: {(dO1 < 2.6).sum()}")
    print(f"   lig O2  -Zn: mean {dO2.mean():.2f}  min {dO2.min():.2f}  max {dO2.max():.2f} A; frames <2.6 A: {(dO2 < 2.6).sum()}")
    print(f"   first-shell size (<2.8 A): mean {np.mean(shell_sizes):.2f}")
    for members, cnt in shells.most_common(3):
        print(f"      {cnt:3d}/{n} frames: {', '.join(members)}")
sys.exit(0)
