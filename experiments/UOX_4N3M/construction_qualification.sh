#!/usr/bin/env bash
#
# UOX benchmark -- end-to-end CONSTRUCTION qualification for one arm.
#
#   expanded dimer -> ligand selection -> parameterization -> topology
#   -> solvation/ions -> grompp -> EM -> W1/peroxo-hole check
#
# This is a zero-MD technical gate. Its purpose is to prove the system is
# actually buildable BEFORE any nanoseconds are spent, so that a 25 ns run
# tests physical stability rather than discovering basic construction
# failures.
#
# FORCE FIELD: AMBER14SB + GAFF2/AM1-BCC + TIP3P -- which as of the
# 2026-09-03 amendment to pre-registration §4 IS the production stack,
# not a path proof. CHARMM/CGenFF was amended out under §1's
# instrument-defect clause after CGenFF was measured silently
# parameterizing the reference arm's monoanion as neutral
# (EVIDENCE_LEDGER EV-UOX-001..004). So this run now qualifies the real
# thing rather than standing in for it.
#
# Usage: construction_qualification.sh <arm> <net charge> <build dir>
#   e.g. construction_qualification.sh monoanion -1 /path/to/build
set -o pipefail
ARM=$1
CHARGE=$2
BUILD=${3:-$(pwd)/build}
GMX=${GMX_BIN:-/usr/local/gromacs/bin/gmx}
export GMXLIB=${GMXLIB:-/home/mushakibbb/Gromacs/claude}

WORK="$BUILD/qual_$ARM"
rm -rf "$WORK"; mkdir -p "$WORK"; cd "$WORK" || exit 1
fail() { echo "FAILED at: $1"; exit 1; }

echo "=== [$ARM] 1/7 ligand parameterization (GAFF2/AM1-BCC, net $CHARGE) ==="
#
# Each arm's ligand comes from ITS OWN route -- see the memory rule this
# was written under. Arm 1 is the package's CLAIM, so its ligand is the
# output of `dock2md reconstruct-ligand`; arm 2 is the BASELINE, so its
# ligand is the output of the conventional obabel route. Neither is
# rebuilt here.
#
case "$ARM" in
  monoanion) SRC="$BUILD/arm1_package_reconstructed.sdf" ;;
  neutral)   SRC="$BUILD/conventional_arm/ligand_conventional.sdf" ;;
  *)         fail "unknown arm '$ARM'" ;;
esac
[ -f "$SRC" ] || fail "missing ligand for $ARM: $SRC (run the arm's own producer first)"
echo "  ligand source: $SRC"
cp "$SRC" ligand.sdf || fail "ligand sdf"
acpype -i ligand.sdf -b ligand -n "$CHARGE" -a gaff2 -o gmx > acpype.log 2>&1 \
  || fail "acpype"
python3 - <<'PY' || exit 1
from pathlib import Path
inside, total, n = False, 0.0, 0
for line in Path("ligand.acpype/ligand_GMX.itp").read_text().splitlines():
    s = line.strip()
    if s.startswith("["):
        inside = s.replace(" ", "").startswith("[atoms]"); continue
    if inside and s and not s.startswith(";"):
        p = s.split()
        if len(p) >= 7:
            total += float(p[6]); n += 1
print(f"  ligand topology: {n} atoms, sum(q) = {total:+.4f} e")
PY

echo "=== [$ARM] 2/7 protein topology (pdb2gmx) ==="
"$GMX" pdb2gmx -f "$BUILD/receptor_ready.pdb" -o prot.gro -p topol.top \
    -i posre.itp -ff amber14sb -water tip3p -ter -nobackup \
    > pdb2gmx.log 2>&1 <<'EOF'
1
1
1
1
EOF
[ $? -eq 0 ] || { grep -A 6 'Fatal error' pdb2gmx.log; fail "pdb2gmx"; }
grep -E 'Total charge in system' pdb2gmx.log | tail -1

echo "=== [$ARM] 3/7 merge -- ligand BEFORE W1 so SOL stays contiguous ==="
python3 "$(dirname "$0")/reorder_for_contiguous_solvent.py" "$WORK" || fail "merge/order"
python3 - <<'PY' || exit 1
# Splice the ligand into the topology: atomtypes must precede any
# [ moleculetype ], so acpype's combined itp is split in two.
from pathlib import Path
itp = Path("ligand.acpype/ligand_GMX.itp").read_text().splitlines()
atomtypes, rest, mode = [], [], None
for line in itp:
    s = line.strip().replace(" ", "")
    if s.startswith("["):
        mode = "atomtypes" if s.startswith("[atomtypes]") else "rest"
    (atomtypes if mode == "atomtypes" else rest).append(line)
Path("ligand_atomtypes.itp").write_text("\n".join(atomtypes) + "\n")
Path("ligand_body.itp").write_text("\n".join(rest) + "\n")

top = Path("topol.top").read_text()
marker = '#include "amber14sb.ff/forcefield.itp"'
assert marker in top
top = top.replace(marker, marker
                  + '\n\n; UOX benchmark ligand\n'
                    '#include "ligand_atomtypes.itp"\n'
                    '#include "ligand_body.itp"\n', 1)
# The [ molecules ] entry, not just the include -- omitting it makes the
# topology 13 atoms short of the coordinate file, which grompp catches.
top = top.rstrip() + "\nligand               1\n"
Path("topol.top").write_text(top)
print("  ligand spliced into topology (include + [ molecules ] entry)")
PY
python3 "$(dirname "$0")/reorder_for_contiguous_solvent.py" "$WORK" > /dev/null || fail "reorder"

echo "=== [$ARM] 4/7 box + solvation ==="
"$GMX" editconf -f complex.gro -o box.gro -c -d 1.2 -bt cubic -nobackup \
    > editconf.log 2>&1 || fail "editconf"
"$GMX" solvate -cp box.gro -cs spc216.gro -o solv.gro -p topol.top -nobackup \
    > solvate.log 2>&1 || fail "solvate"
grep -E 'Number of solvent molecules' solvate.log | tail -1

echo "=== [$ARM] 5/7 neutralising ions ==="
printf 'integrator = steep\nnsteps = 0\n' > ions.mdp
"$GMX" grompp -f ions.mdp -c solv.gro -p topol.top -o ions.tpr -maxwarn 2 \
    -nobackup > gromppions.log 2>&1 \
    || { grep -A 6 'Fatal error' gromppions.log; fail "grompp(ions)"; }
printf 'SOL\n' | "$GMX" genion -s ions.tpr -o ions.gro -p topol.top \
    -pname NA -nname CL -neutral -nobackup > genion.log 2>&1 \
    || { grep -A 6 'Fatal error' genion.log; fail "genion"; }
grep -E 'Will try to add' genion.log | tail -1

echo "=== [$ARM] 6/7 grompp + energy minimisation ==="
cat > em.mdp <<'EOF'
integrator      = steep
emtol           = 1000.0
emstep          = 0.01
nsteps          = 5000
nstlist         = 10
cutoff-scheme   = Verlet
coulombtype     = PME
rcoulomb        = 1.2
rvdw            = 1.2
pbc             = xyz
EOF
"$GMX" grompp -f em.mdp -c ions.gro -p topol.top -o em.tpr -maxwarn 2 \
    -nobackup > gromppem.log 2>&1 \
    || { grep -A 8 'Fatal error' gromppem.log; fail "grompp(EM)"; }
echo "  grompp OK"
"$GMX" mdrun -deffnm em -nt 8 -nobackup > mdrun.log 2>&1 || fail "mdrun(EM)"
grep -E 'Potential Energy|Maximum force|Steepest Descents' em.log | tail -4

echo "=== [$ARM] 7/7 W1 / peroxo-hole state after EM ==="
python3 "$(dirname "$0")/check_w1_after_em.py" em.gro || fail "W1 check"
echo "=== [$ARM] CONSTRUCTION QUALIFICATION PASSED ==="
