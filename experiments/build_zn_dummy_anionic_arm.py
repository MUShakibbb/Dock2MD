"""
Anionic-N13 arm: dummy Zn + deprotonated sulfonamidate ligand.

Controlled against DIAGNOSTIC_dd201_zn_dummy_S1S2 (dummy Zn + neutral
ligand). The ONLY differences are the ligand's protonation/parameters and
the counterion required by the resulting charge change -- same box, same
solvation, same protein, same zinc model, same ligand pose.
"""
import math, os, shutil, re

SRC = "/mnt/d/Research_works/Dock2MD/Claude/experiments/VAL-005_1CIL/run_output_v1_dd151_replica_05"
NEU = "/mnt/d/Research_works/Dock2MD/Claude/experiments/VAL-005_1CIL/DIAGNOSTIC_dd201_zn_dummy_S1S2"
W = "/mnt/d/Research_works/Dock2MD/Claude/experiments/VAL-005_1CIL/DIAGNOSTIC_dd201_zn_dummy_ANIONIC"

DROP_H_NAME = "H7"          # the H removed from N1 (original numbering)
LIG_ITP = W + "/ligand_anionic.acpype/ligand_anionic_GMX.itp"

# --- reuse the zinc dummy files verbatim from the neutral arm ---
for f in ("zn_dummy.itp", "zn_dummy_atomtypes.itp", "receptor_Protein_chain_A.itp", "em.mdp"):
    shutil.copy(NEU + "/" + f, W + "/" + f)

# --- topology ---
top = open(SRC + "/prep/system.top").read()
top = top.replace('#include "amber14sb.ff/forcefield.itp"',
                  '#include "amber14sb.ff/forcefield.itp"\n#include "zn_dummy_atomtypes.itp"')
top = top.replace('#include "receptor_Ion_chain_A2.itp"', '#include "zn_dummy.itp"')
old_lig = [l for l in top.splitlines() if "ligand.acpype/ligand_GMX.itp" in l][0]
top = top.replace(old_lig, '#include "ligand_anionic.acpype/ligand_anionic_GMX.itp"')
# moleculetype name in the acpype output
mt = None
sec = None
for line in open(LIG_ITP):
    l = line.split(';')[0].strip()
    if not l: continue
    if l.startswith('['): sec = l.strip('[] ').strip(); continue
    if sec == "moleculetype":
        mt = l.split()[0]; break
top = top.replace("ligand              1", "%-18s 1" % mt) if "ligand              1" in top else top
top = re.sub(r'^ligand\s+1\s*$', "%-18s1" % mt.ljust(18), top, flags=re.M)
# ligand 0 -> -1 means the neutralising CL is no longer needed
top = re.sub(r'^CL\s+1\s*$', '', top, flags=re.M)
open(W + "/system.top", "w").write(top)
print("ligand moleculetype:", mt)
print("[ molecules ] now:")
print("\n".join(l for l in top.splitlines()[-8:] if l.strip()))

# --- coordinates: neutral-arm box, drop one ligand H, drop the CL ---
lines = open(NEU + "/system_dummy.gro").read().splitlines()
title, natoms, body, box = lines[0], int(lines[1]), lines[2:-1], lines[-1]
assert len(body) == natoms

lig_idx = [i for i, l in enumerate(body) if l[5:10].strip() == "MOL"]
drop = [i for i in lig_idx if body[i][10:15].strip() == DROP_H_NAME]
assert len(drop) == 1, drop
cl = [i for i, l in enumerate(body) if l[5:10].strip() == "CL"]
assert len(cl) == 1, cl
print("dropping ligand %s at %d and CL at %d" % (DROP_H_NAME, drop[0], cl[0]))

keep = [l for i, l in enumerate(body) if i not in (drop[0], cl[0])]
out = [l[:15] + "%5d" % (n % 100000) + l[20:] for n, l in enumerate(keep, start=1)]
with open(W + "/system_anionic.gro", "w") as fh:
    fh.write(title + "\n%d\n" % len(out) + "\n".join(out) + "\n" + box + "\n")
print("atoms: %d -> %d" % (natoms, len(out)))

# --- record the charge on N1 in each arm, the physical difference ---
def n1_charge(p):
    sec = None
    for line in open(p):
        l = line.split(';')[0].strip()
        if not l: continue
        if l.startswith('['): sec = l.strip('[] ').strip(); continue
        if sec == "atoms":
            f = l.split()
            if len(f) >= 7 and f[4] == "N1": return float(f[6])
print("\nN1 partial charge  neutral arm: %+.4f" % n1_charge(SRC + "/param/ligand.acpype/ligand_GMX.itp"))
print("N1 partial charge  anionic arm: %+.4f" % n1_charge(LIG_ITP))
