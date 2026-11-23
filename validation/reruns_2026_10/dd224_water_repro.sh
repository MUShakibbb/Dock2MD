#!/bin/bash
# Same hypothesis for prepare_water_trajectory (DD-224): cluster group = Protein|MOL, output group =
# (Protein|MOL)|SOL, then pass 2 reuses the full tpr + index on the reduced clustered file.
GMX=/usr/local/gromacs/bin/gmx
OUT=/mnt/d/Research_works/Dock2MD/Claude/experiments/reruns_2026-10/dd224_water_repro
mkdir -p "$OUT"
run_case () {
  name="$1"; sim="$2"
  w="$OUT/$name"; rm -rf "$w"; mkdir -p "$w"; cd "$w" || exit 2
  last=$(printf 'q\n' | $GMX make_ndx -f "$sim/production.tpr" -o base.ndx 2>&1 | grep -E "^ *[0-9]+ [A-Za-z]" | tail -1 | awk '{print $1}')
  s=$((last+1)); o=$((last+2))
  printf '1 | r MOL\n%d | r SOL\nq\n' "$s" | $GMX make_ndx -f "$sim/production.tpr" -o water.ndx > make_ndx.log 2>&1
  echo "== $name (solute group $s, solute+water group $o, base groups 0..$last)"
  printf '%d\n%d\n' "$s" "$o" | $GMX trjconv -s "$sim/production.tpr" -f "$sim/production.xtc" -n water.ndx -pbc cluster -e 20 -o clustered.xtc > step1.log 2>&1
  echo "   pass1 (cluster)      rc=$?"
  printf '%d\n%d\n' "$s" "$o" | $GMX trjconv -s "$sim/production.tpr" -f clustered.xtc -n water.ndx -pbc mol -ur compact -center -o water_whole.xtc > step2.log 2>&1
  echo "   pass2 (mol/center)   rc=$?"
  grep -h "Fatal error" -A2 step2.log | sed 's/^/      /' | head -4
  grep -E "Protein_MOL_SOL|Protein_MOL " make_ndx.log | tail -2 | sed 's/^/   /'
}
run_case VAL-005_rep05 /home/mushakibbb/Gromacs/claude/experiments/VAL-005_1CIL/run_output_v1_dd151_replica_05/sim
run_case VAL-002_v1    /home/mushakibbb/Gromacs/claude/experiments/VAL-002_3HTB_JZ4/run_output_v1/sim
