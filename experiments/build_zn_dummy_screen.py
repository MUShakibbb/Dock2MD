"""
Build a tetrahedral cationic-dummy Zn working system from the existing
completed prep, changing ONLY the zinc. Box, ions, solvation, protein,
ligand and coordinates are otherwise byte-identical.

Parameters: Pang cationic dummy atom model, values read from US7664625B2
Table 1 (see ZN_MODEL_SCREEN_VALIDATION for provenance and the
peer-reviewed cross-check status).
"""
import math, os, shutil

SRC = "/mnt/d/Research_works/Dock2MD/Claude/experiments/VAL-005_1CIL/run_output_v1_dd151_replica_05"
WORK = "/mnt/d/Research_works/Dock2MD/Claude/experiments/VAL-005_1CIL/DIAGNOSTIC_dd201_zn_dummy_S1S2"

os.makedirs(WORK, exist_ok=True)

# ---- converted parameters (arithmetic shown in the findings doc) ----
KB = 451872.0          # kJ/mol/nm^2  = 2 * 540.0 kcal/mol/A^2 * 4.184 * 100
B0 = 0.090             # nm           = 0.90 A
KTH = 460.24           # kJ/mol/rad^2 = 2 * 55.0 kcal/mol/rad^2 * 4.184
TH0 = 109.50           # degrees
SIGMA_ZN = 0.552357    # nm           = (2 * 3.1 A) / 2^(1/6)
EPS_ZN = 4.184e-06     # kJ/mol       = 1e-6 kcal/mol
MASS_CORE = 65.0       # 65.4 - 4*0.1
MASS_DUM = 0.1
Q_DUM = 0.5

OFF = round(B0 / math.sqrt(3.0), 6)   # 0.051962 nm per axis
TETRA = [(+1, +1, +1), (+1, -1, -1), (-1, +1, -1), (-1, -1, +1)]

# ---- 1. the zinc itp ----
itp = f"""; DD-201 / Zn model screen — tetrahedral cationic dummy Zn (Pang model)
;
; Parameter provenance: US7664625B2 (Pang, "Molecular modeling for
; metalloproteins") Table 1. Scientific source is Pang, J Mol Model
; 1999;5:196-202; that paper is paywalled and the values below have NOT
; been cross-checked against it. See ZN_MODEL_SCREEN_VALIDATION.md.
;
; AMBER -> GROMACS conversion (both constants carry a factor 2 because
; AMBER omits the 1/2 that GROMACS includes):
;   bond  540.0 kcal/mol/A^2  -> 2*540.0*4.184*100 = {KB} kJ/mol/nm^2
;   angle  55.0 kcal/mol/rad^2 -> 2*55.0*4.184     = {KTH} kJ/mol/rad^2
;   r* = 3.1 A is R_min/2, so sigma = 2*r*/2^(1/6) = {SIGMA_ZN} nm
;        (NOT r* and NOT 2r*)

[ moleculetype ]
; Name            nrexcl
Ion_chain_A2        3

[ atoms ]
;   nr  type  resnr residue  atom  cgnr    charge      mass
     1  ZND     262     ZN     ZN     1     0.0000   {MASS_CORE:.4f}
     2  DZ      262     ZN     D1     1     {Q_DUM:.4f}   {MASS_DUM:.4f}
     3  DZ      262     ZN     D2     1     {Q_DUM:.4f}   {MASS_DUM:.4f}
     4  DZ      262     ZN     D3     1     {Q_DUM:.4f}   {MASS_DUM:.4f}
     5  DZ      262     ZN     D4     1     {Q_DUM:.4f}   {MASS_DUM:.4f}

[ bonds ]
;  ai   aj  funct       b0            kb
    1    2      1   {B0:.5f}   {KB:.1f}
    1    3      1   {B0:.5f}   {KB:.1f}
    1    4      1   {B0:.5f}   {KB:.1f}
    1    5      1   {B0:.5f}   {KB:.1f}

[ angles ]
;  ai   aj   ak  funct     th0           cth
    2    1    3      1   {TH0:.2f}   {KTH:.2f}
    2    1    4      1   {TH0:.2f}   {KTH:.2f}
    2    1    5      1   {TH0:.2f}   {KTH:.2f}
    3    1    4      1   {TH0:.2f}   {KTH:.2f}
    3    1    5      1   {TH0:.2f}   {KTH:.2f}
    4    1    5      1   {TH0:.2f}   {KTH:.2f}
"""
open(WORK + "/zn_dummy.itp", "w").write(itp)

# `[ atomtypes ]` must precede every `[ moleculetype ]` in the topology,
# and the zinc include sits after the ligand and protein ones -- so the
# types go in their own file, included immediately after the force field.
atomtypes = f"""; DD-201 / Zn model screen — atom types for the tetrahedral cationic
; dummy Zn. Separate file because GROMACS requires all [ atomtypes ]
; before the first [ moleculetype ], and the zinc topology is included
; after the ligand's.
;
; sigma = 2*r*/2^(1/6) with r* = 3.1 A  ->  {SIGMA_ZN} nm
; eps   = 1e-6 kcal/mol * 4.184         ->  {EPS_ZN} kJ/mol
; Dummies carry NO Lennard-Jones (r* = eps = 0), per US7664625B2 Table 1.

[ atomtypes ]
; name  at.num   mass      charge  ptype   sigma        epsilon
ZND        30    {MASS_CORE:.4f}   0.0000  A       {SIGMA_ZN:.6f}   {EPS_ZN:.9f}
DZ          0    {MASS_DUM:.4f}    0.0000  A       0.000000     0.000000000
"""
open(WORK + "/zn_dummy_atomtypes.itp", "w").write(atomtypes)

# ---- 2. system.top: add the types early, swap the zinc moleculetype ----
top = open(SRC + "/prep/system.top").read()
assert '#include "receptor_Ion_chain_A2.itp"' in top
assert '#include "amber14sb.ff/forcefield.itp"' in top
top = top.replace(
    '#include "amber14sb.ff/forcefield.itp"',
    '#include "amber14sb.ff/forcefield.itp"\n\n; DD-201 Zn dummy atom types (must precede any moleculetype)\n#include "zn_dummy_atomtypes.itp"',
)
top = top.replace('#include "receptor_Ion_chain_A2.itp"', '#include "zn_dummy.itp"')
open(WORK + "/system.top", "w").write(top)

# ---- 3. the .gro, with 4 dummies inserted after the ZN atom ----
lines = open(SRC + "/prep/system_ions.gro").read().splitlines()
title, natoms, body, box = lines[0], int(lines[1]), lines[2:-1], lines[-1]
assert len(body) == natoms, (len(body), natoms)

zn_idx = [i for i, l in enumerate(body) if l[5:10].strip() == "ZN" and l[10:15].strip() == "ZN"]
assert len(zn_idx) == 1, zn_idx
i = zn_idx[0]
zl = body[i]
has_vel = len(zl.rstrip()) > 44
x, y, z = float(zl[20:28]), float(zl[28:36]), float(zl[36:44])

new = []
for n, (sx, sy, sz) in enumerate(TETRA, start=1):
    dx, dy, dz = x + sx * OFF, y + sy * OFF, z + sz * OFF
    line = "%5d%-5s%5s%5d%8.3f%8.3f%8.3f" % (262, "ZN", "D%d" % n, 0, dx, dy, dz)
    if has_vel:
        line += "%8.4f%8.4f%8.4f" % (0.0, 0.0, 0.0)
    new.append(line)

body = body[:i + 1] + new + body[i + 1:]
# renumber the atom-serial column (cols 16-20); gmx tolerates but keep it clean
out = []
for n, l in enumerate(body, start=1):
    out.append(l[:15] + "%5d" % (n % 100000) + l[20:])

with open(WORK + "/system_dummy.gro", "w") as fh:
    fh.write(title + "\n")
    fh.write("%d\n" % len(out))
    fh.write("\n".join(out) + "\n")
    fh.write(box + "\n")

shutil.copy(SRC + "/prep/receptor_Protein_chain_A.itp", WORK + "/")
shutil.copy(SRC + "/sim/em.mdp", WORK + "/em.mdp")

print("zinc atom was .gro line index", i, "| velocities present:", has_vel)
print("atoms: %d -> %d (+4 dummies)" % (natoms, len(out)))
print("dummy offset per axis: %.6f nm; |Zn-D| = %.6f nm" % (OFF, math.sqrt(3) * OFF))
print("work dir:", WORK)
print("\n--- S1 PREDICTION, stated before grompp ---")
print("  Ion_chain_A2: 5 particles, all ptype=Atom (no VSite)")
print("  Bond   nr: 12   (4 bonds  x 3 ints)")
print("  Angle  nr: 24   (6 angles x 4 ints)")
print("  Constraint nr: 0 ; Virtual site 1/2/3/N nr: 0")
print("  moleculetype charge: 0.0 core + 4 x 0.5 = +2.0")
