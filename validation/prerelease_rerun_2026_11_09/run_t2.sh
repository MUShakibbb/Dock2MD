#!/usr/bin/env bash
# T2: Validation F Populations C and B on the release-candidate tree. Starts after the main driver is done.
set -u
WT=/home/mushakibbb/Gromacs/claude/.claude/worktrees/pr-f-owner-decisions
OUT=/mnt/d/Research_works/Dock2MD/Claude/prerelease_rerun_2026-11-09
export PYTHONNOUSERSITE=1
export PATH="/home/mushakibbb/miniconda3/envs/dock2md/bin:/usr/bin:$PATH:/usr/local/gromacs/bin"
export PYTHONPATH="$WT/src"
until grep -q "ALL DONE" "$OUT/steps.log"; do sleep 20; done
cd "$WT" || exit 2
step() { name="$1"; shift; echo "=== $name start $(date -u +%T)" | tee -a "$OUT/steps2.log"; "$@" > "$OUT/$name.log" 2>&1; rc=$?; echo "=== $name exit $rc $(date -u +%T)" | tee -a "$OUT/steps2.log"; }
step t2_popc python validation/run_population_c.py --expect-manifest-sha256 6fe14ac33749466731e717900f71ca27bb6ef6ded68c3ab7b7d49bd87be5f197 --out-dir "$OUT/t2_popc" --workers 8 --timeout 900
step t2_popb_f0 python validation/rerun_population_b_f0_cli.py "$OUT/t2_popb_f0" /mnt/d/Research_works/Dock2MD/validation_f/population_b_production
step t2_popb_ptmpl python validation/rerun_population_b_ptmpl.py "$WT" "$OUT/t2_popb_ptmpl" 8
echo "T2 DONE" | tee -a "$OUT/steps2.log"
