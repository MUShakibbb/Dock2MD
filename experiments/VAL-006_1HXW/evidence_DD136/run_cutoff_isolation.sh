#!/usr/bin/env bash
set -u
cd /home/mushakibbb/Gromacs/claude/experiments/VAL-006_1HXW
export PATH="$PATH:$HOME/miniconda3/envs/dock2md/bin:/home/mushakibbb/Gromacs/claude/cgenff_charmm2gmx"
D=$HOME/miniconda3/envs/dock2md/bin/dock2md
for arm in 12 10; do
  echo "########## cutoff ${arm} $(date -Is)"
  "$D" md run md_cutoff${arm}.yaml --nt 8 > md_run_cutoff${arm}.log 2>&1 \
    && echo "cutoff${arm} OK $(date -Is)" \
    || { echo "cutoff${arm} FAILED $(date -Is)"; tail -20 md_run_cutoff${arm}.log; }
done
echo "########## ISOLATION DONE $(date -Is)"
