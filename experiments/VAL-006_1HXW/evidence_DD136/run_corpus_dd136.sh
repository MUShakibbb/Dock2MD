#!/usr/bin/env bash
# DD-136 validation-corpus re-run. Sequential: each run uses 8 threads,
# so running them in parallel would only make each slower.
set -u
cd /home/mushakibbb/Gromacs/claude
DOCK2MD=$HOME/miniconda3/envs/dock2md/bin/dock2md
export PATH="$PATH:$HOME/miniconda3/envs/dock2md/bin"
for d in VAL-003_1IEP VAL-004_1RA2 VAL-005_1CIL VAL-006_1HXW VAL-007_3HTB_charmm_gui; do
  echo "########## $d  $(date -Is)"
  ( cd "experiments/$d" && "$DOCK2MD" md run md_dd136.yaml --nt 8 ) \
      > "experiments/$d/md_run_dd136.log" 2>&1 \
      && echo "$d OK $(date -Is)" \
      || { echo "$d FAILED (exit $?) $(date -Is)"; tail -30 "experiments/$d/md_run_dd136.log"; }
done
echo "########## CORPUS DONE $(date -Is)"
