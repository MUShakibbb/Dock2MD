#!/usr/bin/env bash
# Stop the CPU analysis VM as soon as arm 1's analysis finishes.
#
# Same discipline as finish_gate.sh, and for the same reason: the box
# that is cheap per hour is still expensive per day if nobody notices it
# finished. It shuts down on every exit path -- success, failure, or its
# own error.
#
# It verifies the OUTPUT SET rather than trusting "the process exited",
# and compares arm 1's capabilities against arm 2's, which were produced
# on the GPU host. A capability that silently produced nothing on this
# machine is exactly what a CPU-platform migration might break, and it
# would otherwise surface only in the diagnostic report.
set -u
W=/mnt/data/uox_gate
A1=arm1_reference_monoanion
A2=arm2_conventional_neutral
V="$W/ANALYSIS_VM_VERIFICATION.txt"

while pgrep -f "dock2md md run" >/dev/null 2>&1; do sleep 300; done

{
  echo "arm 1 analysis on the CPU VM -- verification"
  echo "generated: $(date -u +%FT%TZ)"
  echo "host:      $(hostname)  $(grep -m1 'model name' /proc/cpuinfo | cut -d: -f2-)"
  echo
  ok=yes
  d="$W/$A1/run_output/analysis"
  for f in rmsd.csv ligand_rmsd.csv ligand_com.csv thermodynamics.csv \
           sasa.csv dssp_summary.csv pca_variance.csv covariance.csv dccm.csv; do
    if [ -s "$d/$f" ]; then
      echo "   OK      $f  ($(wc -l < "$d/$f") lines)"
    else
      echo "   MISSING/EMPTY  $f"; ok=no
    fi
  done
  n1=$(ls "$d/interactions" 2>/dev/null | wc -l)
  n2=$(ls "$W/$A2/run_output/analysis/interactions" 2>/dev/null | wc -l)
  echo "   PLIP frames: arm1=$n1  arm2(GPU host)=$n2"
  [ "$n1" -ge 2000 ] || { echo "   arm1 PLIP frame count LOW"; ok=no; }
  echo
  echo "CAPABILITY SET vs arm 2 (produced on the GPU host):"
  diff <(ls "$d" 2>/dev/null) \
       <(ls "$W/$A2/run_output/analysis" 2>/dev/null) \
    && echo "   identical" || { echo "   SETS DIFFER"; ok=no; }
  echo
  echo "VERDICT: $([ "$ok" = yes ] && echo "arm 1 analysis COMPLETE on CPU host" \
                                   || echo "INCOMPLETE -- see above")"
} > "$V" 2>&1

sync
sudo shutdown -h +2 "arm 1 analysis finished"
