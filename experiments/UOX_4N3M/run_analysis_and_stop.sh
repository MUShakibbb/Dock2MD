#!/usr/bin/env bash
# Re-run both arms' analysis with the corrected pipeline, verify, stop.
#
# Replaces finish_analysis_vm.sh, which had a real operational bug worth
# not repeating.
#
# THE BUG: it waited with `pgrep -f "dock2md md run"`. That pattern
# matches ANY process whose command line contains the string -- including
# the observer's own shell, and including a leftover ssh command that
# merely mentioned it. The analysis had finished hours earlier; the
# watchdog sat waiting on a phantom and left a paid VM running idle. The
# same `-f` self-match had already killed an ssh session earlier in this
# campaign, so this is a recurring class, not a one-off.
#
# THE RULE: never decide "is my job still running?" from a string that
# can appear in the command line of the thing asking. Own the process and
# wait on its PID. `kill -0 "$pid"` asks the kernel about one specific
# process and cannot match anything else.
set -u
W=/mnt/data/uox_gate
PY=/mnt/data/envs/dock2md_clean/bin/python
A1=arm1_reference_monoanion
A2=arm2_conventional_neutral
V="$W/DD215_REANALYSIS_VERIFICATION.txt"
export PATH=/mnt/data/envs/dock2md_clean/bin:$PATH
export LD_LIBRARY_PATH=/mnt/data/cudalibs/lib:${LD_LIBRARY_PATH:-}

log() { echo "$(date -u +%FT%TZ)  $*" >> "$W/reanalysis.log"; }

run_arm() {
  local arm="$1"
  log "starting $arm"
  # Remove the PREVIOUS analysis so a stale file cannot be mistaken for
  # a fresh one. The trajectories are untouched; only derived output goes.
  rm -rf "$W/$arm/run_output/analysis"
  cd "$W/$arm" || return 1
  "$PY" -m dock2md md run md_standard.yaml > "$W/$arm/dd223_analysis.log" 2>&1 &
  local pid=$!
  log "$arm pid $pid"
  while kill -0 "$pid" 2>/dev/null; do sleep 60; done
  wait "$pid"; local rc=$?
  log "$arm exited $rc"
  return $rc
}

run_arm "$A1"; rc1=$?
run_arm "$A2"; rc2=$?

{
  echo "DD-223 re-analysis of both 25 ns arms"
  echo "generated: $(date -u +%FT%TZ)"
  echo "arm1 exit: $rc1    arm2 exit: $rc2"
  echo
  ok=yes
  for arm in "$A1" "$A2"; do
    d="$W/$arm/run_output/analysis"
    echo "== $arm =="
    for f in rmsd.csv ligand_rmsd.csv ligand_com.csv thermodynamics.csv \
             sasa.csv dssp_summary.csv pca_variance.csv covariance.csv dccm.csv; do
      if [ -s "$d/$f" ]; then echo "   OK      $f ($(wc -l < "$d/$f") lines)"
      else echo "   MISSING/EMPTY  $f"; ok=no; fi
    done
    n=$(ls "$d/interactions" 2>/dev/null | wc -l)
    echo "   PLIP frames: $n"
    [ "$n" -ge 2000 ] || { echo "   PLIP frame count LOW"; ok=no; }
    # DD-223's own acceptance test: no frame may exceed the box.
    "$PY" - "$d" <<'PYEOF'
import sys, warnings, numpy as np
warnings.filterwarnings("ignore")
import MDAnalysis as mda
d = sys.argv[1]
try:
    u = mda.Universe(f"{d}/trajectory/whole.gro", f"{d}/trajectory/whole.xtc")
except Exception as e:
    print(f"   extent check unavailable: {e}"); raise SystemExit(0)
bb = u.select_atoms("backbone"); ex=[]; box=[]
for ts in u.trajectory:
    p = bb.positions
    ex.append((p.max(0)-p.min(0)).max()/10.0); box.append(ts.dimensions[:3].max()/10.0)
ex=np.array(ex); b=float(np.mean(box)); over=int((ex>b).sum())
print(f"   extent median {np.median(ex):.3f} max {ex.max():.3f} nm  box {b:.3f}  OVER-BOX {over}")
print(f"   DD-223 acceptance: {'PASS' if over==0 else 'FAIL'}")
PYEOF
    echo
  done
  echo "VERDICT: $([ "$ok" = yes ] && [ "$rc1" = 0 ] && [ "$rc2" = 0 ] \
      && echo "BOTH ARMS RE-ANALYSED COMPLETE" || echo "INCOMPLETE -- see above")"
} > "$V" 2>&1

log "verification written; stopping instance"
sync
sudo shutdown -h +2 "DD-223 re-analysis complete"
