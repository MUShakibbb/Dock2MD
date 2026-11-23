#!/usr/bin/env bash
# Finish the UOX 25 ns gate cleanly, then stop the instance.
#
# Replaces gate_watchdog.sh for the endgame. The watchdog shuts down on
# the driver's "ALL ARMS DONE" line, but that line is written as soon as
# arm 2 finishes -- and arm 1's analysis was interrupted twice and still
# has to run. Left alone, the VM would stop with arm 1 unanalysed.
#
# Order matters and is sequential ON PURPOSE. Running arm 1's analysis
# beside arm 2's work was measured to starve both: arm 2's NPT ran ~7x
# slow and arm 1's PLIP dropped from 11.5 to 3.5 frames/min on this
# 8-vCPU box. mdrun and PLIP compete for the same cores; "CPU work and
# GPU work in parallel" is not free here.
#
# It never deletes anything, and it shuts the instance down on EVERY
# exit path -- success, analysis failure, or its own error -- because an
# L4 left running by a broken script is the failure mode that actually
# costs money.
set -u
W=/mnt/data/uox_gate
S="$W/STATUS.txt"
V="$W/VERIFICATION.txt"
PY=/mnt/data/envs/dock2md_clean/bin/python
A1=arm1_reference_monoanion
A2=arm2_conventional_neutral
export PATH=/mnt/data/envs/dock2md_clean/bin:$PATH

say() {  # one status line, timestamped, appended and mirrored to STATUS
  echo "$(date -u +%FT%TZ)  $*" >> "$W/finish_gate.log"
  {
    echo "UOX 25 ns gate -- finishing"
    echo "updated: $(date -u +%FT%TZ)"
    echo "phase:   $*"
    echo
    for a in $A1 $A2; do
      n=$(ls "$W/$a/run_output/analysis/interactions" 2>/dev/null | wc -l)
      echo "  $a: PLIP frames = $n"
    done
  } > "$S.tmp" && mv "$S.tmp" "$S"
}

shutdown_now() {
  say "$1 -- stopping instance"
  sync
  sudo shutdown -h +2 "UOX gate finished"
  exit "${2:-0}"
}

# ---- 1. wait for the driver (arm 2) to finish -----------------------
say "waiting for arm 2 to finish"
while pgrep -f run_arms.sh >/dev/null 2>&1; do
  say "arm 2 still running"
  sleep 300
done
say "arm 2 driver exited"

# ---- 2. arm 1's analysis is DELIBERATELY NOT RUN HERE ---------------
# Earlier this script ran arm 1's analysis on this box. It no longer
# does, on the owner's instruction and for a good reason: arm 1's MD is
# already finished, so its analysis is pure CPU work that cannot change
# the trajectory -- and running it here bills ~5 h of L4 time for work a
# cheap CPU instance does identically.
#
# Nothing is lost by deferring. /mnt/data is a separate pd-ssd
# (`md-data`, autoDelete=False) that survives both VM stop and VM
# deletion, and `resume: true` is verified to skip all four completed MD
# stages in 0.0s. Arm 1's analysis can therefore be run later, anywhere
# the declared environment exists, without re-simulating anything.
say "arm 1 analysis deliberately deferred -- MD complete, analysis is CPU-only"

# ---- 3. verify the OUTPUT SET, not merely "it finished" -------------
# "the last stage completed" is not evidence that the outputs a report
# needs exist and are readable. Check the files themselves, and check
# both arms carry the same set -- a capability that silently produced
# nothing in one arm would otherwise surface only in the report.
{
  echo "UOX 25 ns gate -- output verification"
  echo "generated: $(date -u +%FT%TZ)"
  echo
  ok=yes
  # MD is the irreplaceable part -- it is what the GPU was rented for,
  # and it cannot be redone cheaply. Check it for BOTH arms.
  echo "== MD completion (both arms) =="
  for a in $A1 $A2; do
    done_stages=$(cut -d, -f2,3 "$W/$a/run_output/md.ledger.csv" 2>/dev/null \
                  | grep -c completed)
    prod=$(grep -c "production,completed" "$W/$a/run_output/md.ledger.csv" 2>/dev/null)
    echo "   $a: $done_stages completed stages, production completed=$prod"
    [ "$prod" -ge 1 ] || { echo "      PRODUCTION NOT COMPLETE"; ok=no; }
    ls -la "$W/$a/run_output/sim/production.xtc" 2>/dev/null \
      | awk "{print \"      trajectory: \" \$5 \" bytes\"}" \
      || { echo "      TRAJECTORY MISSING"; ok=no; }
  done
  echo

  # Analysis: arm 2 was run here and must be complete. Arm 1's is
  # deferred by design, so its absence is reported, never counted as a
  # failure -- an expected gap and a real one must not look alike.
  echo "== $A2 analysis (run on this host) =="
  d="$W/$A2/run_output/analysis"
  if [ ! -d "$d" ]; then
    echo "   MISSING analysis directory"; ok=no
  else
    for f in rmsd.csv ligand_rmsd.csv ligand_com.csv thermodynamics.csv \
             sasa.csv dssp_summary.csv pca_variance.csv covariance.csv dccm.csv; do
      if [ -s "$d/$f" ]; then
        echo "   OK      $f  ($(wc -l < "$d/$f") lines)"
      elif [ -e "$d/$f" ]; then
        echo "   EMPTY   $f"; ok=no
      else
        echo "   ABSENT  $f"; ok=no
      fi
    done
    n=$(ls "$d/interactions" 2>/dev/null | wc -l)
    echo "   PLIP frames: $n"
    [ "$n" -ge 2000 ] || { echo "   PLIP frame count LOW"; ok=no; }
  fi
  echo
  echo "== $A1 analysis =="
  echo "   DEFERRED BY DESIGN -- MD complete; analysis is CPU-only and"
  echo "   will run off this GPU host. Not a failure."
  echo "   partial PLIP frames present: $(ls "$W/$A1/run_output/analysis/interactions" 2>/dev/null | wc -l)"
  echo
  echo "VERDICT: $([ "$ok" = yes ] \
    && echo "MD COMPLETE (both arms) + $A2 ANALYSIS COMPLETE -- $A1 analysis outstanding" \
    || echo "INCOMPLETE -- see ABSENT/EMPTY/NOT COMPLETE above")"
} > "$V" 2>&1

say "verification written to VERIFICATION.txt"
shutdown_now "gate finished"
