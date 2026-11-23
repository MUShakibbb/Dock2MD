import numpy as np, os, shutil, re
NEU = "/mnt/d/Research_works/Dock2MD/Claude/experiments/VAL-005_1CIL/DIAGNOSTIC_dd201_zn_dummy_S1S2"
SRC = "/mnt/d/Research_works/Dock2MD/Claude/experiments/VAL-005_1CIL/run_output_v1_dd151_replica_05"
W = "/mnt/d/Research_works/Dock2MD/Claude/experiments/VAL-005_1CIL/DIAGNOSTIC_dd201_zn_dummy_ZWITTERION"
LIG = W + "/ligand_zwitterion.acpype/ligand_zwitterion_GMX.itp"

for f in ("zn_dummy.itp", "zn_dummy_atomtypes.itp", "receptor_Protein_chain_A.itp", "em.mdp"):
    shutil.copy(NEU + "/" + f, W + "/" + f)

def itp_atoms(p):
    names, qs, mt, sec = [], [], None, None
    for line in open(p):
        l = line.split(';')[0].strip()
        if not l: continue
        if l.startswith('['): sec = l.strip('[] ').strip(); continue
        f = l.split()
        if sec == "moleculetype" and mt is None: mt = f[0]
        if sec == "atoms" and len(f) >= 7: names.append(f[4]); qs.append(float(f[6]))
    return mt, names, qs

mt, znames, zq = itp_atoms(LIG)
print("zwitterion moleculetype: %s | %d atoms | net %.4f" % (mt, len(znames), sum(zq)))
assert len(znames) == 35 and abs(sum(zq)) < 1e-6

# --- topology: swap ligand, keep the CL (net charge unchanged) ---
top = open(SRC + "/prep/system.top").read()
top = top.replace('#include "amber14sb.ff/forcefield.itp"',
                  '#include "amber14sb.ff/forcefield.itp"\n#include "zn_dummy_atomtypes.itp"')
top = top.replace('#include "receptor_Ion_chain_A2.itp"', '#include "zn_dummy.itp"')
old = [l for l in top.splitlines() if "ligand.acpype/ligand_GMX.itp" in l][0]
top = top.replace(old, '#include "ligand_zwitterion.acpype/ligand_zwitterion_GMX.itp"')
top = re.sub(r'^ligand\s+1\s*$', "%-18s1" % mt.ljust(18), top, flags=re.M)
open(W + "/system.top", "w").write(top)
print("CL retained:", "CL" in top.split("[ molecules ]")[1])

# --- coordinates: replace the ligand block, same order as the SDF ---
lines = open(NEU + "/system_dummy.gro").read().splitlines()
title, natoms, body, box = lines[0], int(lines[1]), lines[2:-1], lines[-1]
lig_idx = [i for i, l in enumerate(body) if l[5:10].strip() == "MOL"]
assert len(lig_idx) == 35
pos = np.load(W + "/lig_box_pos.npy")
names = open(W + "/lig_box_names.txt").read().split("\n")
assert len(names) == 35 == len(pos)

new_block = []
for k, (nm, p) in enumerate(zip(names, pos)):
    new_block.append("%5d%-5s%5s%5d%8.3f%8.3f%8.3f" % (262, "MOL", nm, 0, p[0]/10, p[1]/10, p[2]/10))
body = body[:lig_idx[0]] + new_block + body[lig_idx[-1] + 1:]
out = [l[:15] + "%5d" % (n % 100000) + l[20:] for n, l in enumerate(body, start=1)]
with open(W + "/system_zwit.gro", "w") as fh:
    fh.write(title + "\n%d\n" % len(out) + "\n".join(out) + "\n" + box + "\n")
print("atoms: %d -> %d (unchanged)" % (natoms, len(out)))

_, nn, nq = itp_atoms(SRC + "/param/ligand.acpype/ligand_GMX.itp")
q = dict(zip(nn, nq)); qz = dict(zip(znames, zq))
print("\nN1 (sulfonamide N) partial charge  neutral %+.4f -> zwitterion %+.4f  (delta %+.4f)"
      % (q["N1"], qz["N1"], qz["N1"] - q["N1"]))
print("N2 (amine N)       partial charge  neutral %+.4f -> zwitterion %+.4f  (delta %+.4f)"
      % (q["N2"], qz["N2"], qz["N2"] - q["N2"]))
