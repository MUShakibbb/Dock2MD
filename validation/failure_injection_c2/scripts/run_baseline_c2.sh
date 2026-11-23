#!/usr/bin/env bash
# C2 arm B (generalised from the E4 script validation/failure_injection/baseline/run_baseline.sh at ebb6ff3e; ligand residue name LIG; -ter answers for any chain count):
# E4 arm B: J. A. Lemkul, "GROMACS Tutorial: Protein-Ligand Complex",
# http://www.mdtutorials.com/gmx/complex/index.html (verified 2026-11-07),
# scripted step for step with NO checks added. Deviations (stated in
# docs/validation/E4_FAILURE_INJECTION_PROTOCOL_2026-11-07.md section 2):
#   1. acpype (GAFF2, AM1-BCC) instead of the CGenFF server
#   2. amber14sb + TIP3P instead of CHARMM36
#   3. Open Babel adds hydrogens instead of Avogadro (no sort_mol2_bonds step)
# em.mdp and ions.mdp are the tutorial's files, verbatim.
#
# Usage:
#   run_baseline.sh complex <complex.pdb> <workdir>
#   run_baseline.sh pose <receptor.pdb> <pose.sdf> <workdir>
# Environment: GMX (gmx binary), OBABEL, ACPYPE, MDRUN_ARGS (machine-only
# mdrun arguments, e.g. "-nt 8"; never written here).
set -euo pipefail

HERE="$(cd "$(dirname "$0")" && pwd)"
GMX="${GMX:-gmx}"
OBABEL="${OBABEL:-obabel}"
ACPYPE="${ACPYPE:-acpype}"
MDRUN_ARGS="${MDRUN_ARGS:-}"

mode="$1"
if [ "$mode" = complex ]; then
    src_complex="$(realpath "$2")"; work="$3"
elif [ "$mode" = pose ]; then
    src_receptor="$(realpath "$2")"; src_pose="$(realpath "$3")"; work="$4"
else
    echo "usage: run_baseline.sh complex <complex.pdb> <workdir> | pose <receptor.pdb> <pose.sdf> <workdir>" >&2
    exit 2
fi
mkdir -p "$work"
cd "$work"
cp "$HERE/em.mdp" "$HERE/ions.mdp" .

echo "== step 1: separate protein and ligand"
if [ "$mode" = complex ]; then
    # "grep LIG 3HTB_clean.pdb > lig.pdb", then "delete the LIG lines"
    grep LIG "$src_complex" > lig.pdb
    grep -v LIG "$src_complex" > protein.pdb
else
    # docked pose -> ligand file (pose 1), receptor used as the protein
    cp "$src_receptor" protein.pdb
    "$OBABEL" "$src_pose" -l 1 -opdb -O lig.pdb
fi

echo "== step 2: protein topology (pdb2gmx -ter; NH3+ and COO-)"
# pdb2gmx -ter asks two questions per chain; extra answers are ignored
printf '0\n%.0s' $(seq 1 64) | "$GMX" pdb2gmx -f protein.pdb -o protein_processed.gro -ter -ff amber14sb -water tip3p

echo "== step 3: ligand hydrogens -> Sybyl mol2"
"$OBABEL" lig.pdb -O lig.mol2 -h

echo "== step 4: ligand topology (acpype GAFF2/bcc)"
"$ACPYPE" -i lig.mol2 -c bcc -a gaff2 -b lig -o gmx
# acpype's .itp carries [ atomtypes ] and the molecule; split mechanically into
# the parameter include (top of topol.top) and the molecule include.
awk 'BEGIN{p=0} /^\[ *atomtypes *\]/{p=1} p&&/^\[ *moleculetype *\]/{p=0} p{print}' lig.acpype/lig_GMX.itp > lig_params.itp
awk 'BEGIN{p=1} /^\[ *atomtypes *\]/{p=0} !p&&/^\[ *moleculetype *\]/{p=1} p{print}' lig.acpype/lig_GMX.itp > lig.itp
molname="$(awk '/^\[ *moleculetype *\]/{getline; while ($0 ~ /^;/ || $0 ~ /^ *$/) getline; print $1; exit}' lig.itp)"

echo "== step 5: ligand coordinates to .gro (editconf)"
# Repair 1 (2026-11-07, after the first CONTROL run): acpype writes lig_NEW.pdb
# only for a .pdb input; for the mol2 input its coordinates are lig_GMX.gro.
"$GMX" editconf -f lig.acpype/lig_GMX.gro -o lig.gro

echo "== step 6: build complex.gro (protein atoms + ligand atoms, count updated)"
np=$(sed -n 2p protein_processed.gro | tr -d ' ')
nl=$(sed -n 2p lig.gro | tr -d ' ')
{
    sed -n 1p protein_processed.gro
    echo " $((np + nl))"
    sed -n "3,$((np + 2))p" protein_processed.gro
    sed -n "3,$((nl + 2))p" lig.gro
    tail -n 1 protein_processed.gro
} > complex.gro

echo "== step 7: topology includes and [ molecules ]"
awk '{print} /#include ".*forcefield\.itp"/{print "\n; Include ligand parameters\n#include \"lig_params.itp\""}' topol.top > topol.tmp
# C2 repair 1 (pilot, 2026-11-19): the tutorial's single protein chain writes `#include "posre.itp"`; a multi-chain protein writes
# posre_Protein_chain_X.itp, so the ligand topology is inserted before the water-topology comment that pdb2gmx writes after the last
# protein chain. For one chain this is the same position as the tutorial's.
awk '/^; Include water topology/{print "; Include ligand topology\n#include \"lig.itp\"\n"} {print}' topol.tmp > topol.top
rm topol.tmp
printf '%-20s1\n' "$molname" >> topol.top

echo "== step 8: box and solvent"
"$GMX" editconf -f complex.gro -o newbox.gro -bt dodecahedron -d 1.0
"$GMX" solvate -cp newbox.gro -cs spc216.gro -p topol.top -o solv.gro

echo "== step 9: ions"
"$GMX" grompp -f ions.mdp -c solv.gro -p topol.top -o ions.tpr
printf 'SOL\n' | "$GMX" genion -s ions.tpr -o solv_ions.gro -p topol.top -pname NA -nname CL -neutral

echo "== step 10: energy minimisation"
"$GMX" grompp -f em.mdp -c solv_ions.gro -p topol.top -o em.tpr
# shellcheck disable=SC2086
"$GMX" mdrun -v -deffnm em $MDRUN_ARGS

echo "== baseline end point reached: em.gro"
