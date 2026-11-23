#!/bin/bash
# Replay the two trjconv passes of trajectory_preparation.prepare_trajectory (DD-223) on real production
# trajectories, 20 ps each, to test the hypothesis that step 2 fails when the analysed group
# (Protein_MOL) is not the first N atoms of the system (an ion molecule sits between protein and ligand).
GMX=/usr/local/gromacs/bin/gmx
OUT=/mnt/d/Research_works/Dock2MD/Claude/experiments/reruns_2026-10/dd223_repro
mkdir -p "$OUT"
run_case () {
  name="$1"; sim="$2"
  w="$OUT/$name"; rm -rf "$w"; mkdir -p "$w"; cd "$w" || exit 2
  # the package's own group: Protein joined with the ligand residue (MOL)
  printf 'name 1 Prot\nq\n' > /dev/null
  printf '1 | r MOL\nq\n' | $GMX make_ndx -f "$sim/production.tpr" -o complex.ndx > make_ndx.log 2>&1
  grp=$(grep -E "^ *[0-9]+ Protein_MOL" make_ndx.log | tail -1 | awk '{print $1}')
  n_total=$(sed -n 2p "$sim/production.gro" | tr -d ' ')
  echo "== $name: system atoms=$n_total, Protein_MOL group number=$grp"
  printf 'Protein_MOL\nProtein_MOL\n' | $GMX trjconv -s "$sim/production.tpr" -f "$sim/production.xtc" -n complex.ndx -pbc cluster -e 20 -o clustered.xtc > step1.log 2>&1
  echo "   step1 (cluster)      rc=$?"
  printf 'Protein_MOL\nProtein_MOL\n' | $GMX trjconv -s "$sim/production.tpr" -f clustered.xtc -n complex.ndx -pbc mol -ur compact -center -o whole.xtc > step2.log 2>&1
  rc=$?
  echo "   step2 (mol/center)   rc=$rc"
  grep -h "Fatal error" -A3 step2.log | sed 's/^/      /' | head -5
  # contiguity of the analysed group in the full-system numbering
  awk -v g="Protein_MOL" '$0 ~ "^\\[ "g" \\]"{f=1;next} /^\[/{f=0} f{for(i=1;i<=NF;i++){n++; if(!min||$i<min)min=$i; if($i>max)max=$i}} END{printf "   Protein_MOL: %d atoms, index range %d..%d, contiguous prefix: %s\n", n, min, max, (min==1 && max==n)?"yes":"NO"}' complex.ndx
}
run_case VAL-011_prepared /mnt/d/Research_works/Dock2MD/Claude/experiments/reruns_2026-10/c8_val011/prepared/run_output/sim
run_case VAL-005_rep05    /home/mushakibbb/Gromacs/claude/experiments/VAL-005_1CIL/run_output_v1_dd151_replica_05/sim
run_case VAL-002_v1       /home/mushakibbb/Gromacs/claude/experiments/VAL-002_3HTB_JZ4/run_output_v1/sim
