"""
NEGATIVE CONTROL for Addendum D — a deliberately over-binding zinc.

This is a screen-validation artifact, built to be REJECTED. It is not a
candidate model and must never be treated as one.

Perturbation: charge is pushed outward onto the dummies while the
construct's NET charge is held at exactly +2.0, so system neutrality and
the counterion count are untouched and the only thing that changes is
how concentrated the positive charge is at the points where ligands
approach.

    published:  core  0.00, dummy +0.50 each  -> net +2.0
    control:    core -1.00, dummy +0.75 each  -> net +2.0

Rationale for this knob rather than sigma: the published core carries
eps = 4.184e-6 kJ/mol, so its Lennard-Jones term is already negligible
and shrinking sigma would barely move the site. The binding is
Coulombic, so the Coulombic term is what has to be perturbed to test an
over-binding failure mode.
"""
import math, os, shutil, sys

SRC = "/mnt/d/Research_works/Dock2MD/Claude/experiments/VAL-005_1CIL/run_output_v1_dd151_replica_05"
WORK = "/mnt/d/Research_works/Dock2MD/Claude/experiments/VAL-005_1CIL/DIAGNOSTIC_dd201_zn_NEGCONTROL_overbind"

Q_CORE = -1.00
Q_DUM = 0.75
assert abs(Q_CORE + 4 * Q_DUM - 2.0) < 1e-9, "net charge must stay +2.0"

KB, B0, KTH, TH0 = 451872.0, 0.090, 460.24, 109.50
SIGMA_ZN, EPS_ZN = 0.552357, 4.184e-06
MASS_CORE, MASS_DUM = 65.0, 0.1
OFF = round(B0 / math.sqrt(3.0), 6)
TETRA = [(+1, +1, +1), (+1, -1, -1), (-1, +1, -1), (-1, -1, +1)]

os.makedirs(WORK, exist_ok=True)

open(WORK + "/zn_dummy_atomtypes.itp", "w").write(f"""; NEGATIVE CONTROL — deliberately over-binding. NOT a candidate model.
[ atomtypes ]
; name  at.num   mass      charge  ptype   sigma        epsilon
ZND        30    {MASS_CORE:.4f}   0.0000  A       {SIGMA_ZN:.6f}   {EPS_ZN:.9f}
DZ          0    {MASS_DUM:.4f}    0.0000  A       0.000000     0.000000000
""")

open(WORK + "/zn_dummy.itp", "w").write(f"""; NEGATIVE CONTROL for Addendum D — built to be REJECTED.
; Charge pushed outward onto the dummies; net held at +2.0.
;   published core 0.00 / dummy +0.50   ->  this: core {Q_CORE:.2f} / dummy +{Q_DUM:.2f}
; Bonded terms and LJ are the published values, unchanged.

[ moleculetype ]
Ion_chain_A2        3

[ atoms ]
;   nr  type  resnr residue  atom  cgnr    charge      mass
     1  ZND     262     ZN     ZN     1   {Q_CORE:.4f}   {MASS_CORE:.4f}
     2  DZ      262     ZN     D1     1    {Q_DUM:.4f}   {MASS_DUM:.4f}
     3  DZ      262     ZN     D2     1    {Q_DUM:.4f}   {MASS_DUM:.4f}
     4  DZ      262     ZN     D3     1    {Q_DUM:.4f}   {MASS_DUM:.4f}
     5  DZ      262     ZN     D4     1    {Q_DUM:.4f}   {MASS_DUM:.4f}

[ bonds ]
    1    2      1   {B0:.5f}   {KB:.1f}
    1    3      1   {B0:.5f}   {KB:.1f}
    1    4      1   {B0:.5f}   {KB:.1f}
    1    5      1   {B0:.5f}   {KB:.1f}

[ angles ]
    2    1    3      1   {TH0:.2f}   {KTH:.2f}
    2    1    4      1   {TH0:.2f}   {KTH:.2f}
    2    1    5      1   {TH0:.2f}   {KTH:.2f}
    3    1    4      1   {TH0:.2f}   {KTH:.2f}
    3    1    5      1   {TH0:.2f}   {KTH:.2f}
    4    1    5      1   {TH0:.2f}   {KTH:.2f}
""")

top = open(SRC + "/prep/system.top").read()
top = top.replace('#include "amber14sb.ff/forcefield.itp"',
                  '#include "amber14sb.ff/forcefield.itp"\n#include "zn_dummy_atomtypes.itp"')
top = top.replace('#include "receptor_Ion_chain_A2.itp"', '#include "zn_dummy.itp"')
open(WORK + "/system.top", "w").write(top)

lines = open(SRC + "/prep/system_ions.gro").read().splitlines()
title, natoms, body, box = lines[0], int(lines[1]), lines[2:-1], lines[-1]
i = [k for k, l in enumerate(body) if l[5:10].strip() == "ZN" and l[10:15].strip() == "ZN"][0]
zl = body[i]
x, y, z = float(zl[20:28]), float(zl[28:36]), float(zl[36:44])
new = ["%5d%-5s%5s%5d%8.3f%8.3f%8.3f" % (262, "ZN", "D%d" % n, 0,
       x + sx * OFF, y + sy * OFF, z + sz * OFF)
       for n, (sx, sy, sz) in enumerate(TETRA, start=1)]
body = body[:i + 1] + new + body[i + 1:]
out = [l[:15] + "%5d" % (n % 100000) + l[20:] for n, l in enumerate(body, start=1)]
with open(WORK + "/system_dummy.gro", "w") as fh:
    fh.write(title + "\n%d\n" % len(out) + "\n".join(out) + "\n" + box + "\n")

shutil.copy(SRC + "/prep/receptor_Protein_chain_A.itp", WORK + "/")
shutil.copy(SRC + "/sim/em.mdp", WORK + "/em.mdp")
print("NEGATIVE CONTROL built: core %.2f / dummy +%.2f, net %.2f" % (Q_CORE, Q_DUM, Q_CORE + 4 * Q_DUM))
print("work dir:", WORK)
