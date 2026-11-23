#!/usr/bin/env bash
# Pre-tag re-runs T4, T1, T3, T8 on the worktree tree (src identical to main cd69da5f). Sequential; one log per step.
set -u
WT=/home/mushakibbb/Gromacs/claude/.claude/worktrees/pr-f-owner-decisions
OUT=/mnt/d/Research_works/Dock2MD/Claude/prerelease_rerun_2026-11-09
export PYTHONNOUSERSITE=1
export PATH="/home/mushakibbb/miniconda3/envs/dock2md/bin:/usr/bin:$PATH:/usr/local/gromacs/bin"
mkdir -p "$OUT"
cd "$WT" || exit 2
git rev-parse HEAD > "$OUT/tree_sha.txt"
git diff cd69da5f --stat -- src >> "$OUT/tree_sha.txt"
date -u +%FT%TZ > "$OUT/started.txt"

step() { name="$1"; shift; echo "=== $name start $(date -u +%T)" | tee -a "$OUT/steps.log"; "$@" > "$OUT/$name.log" 2>&1; rc=$?; echo "=== $name exit $rc $(date -u +%T)" | tee -a "$OUT/steps.log"; }

# T4
export PYTHONPATH="$WT/src"
step t4_gated python -I validation/independent_stereo_check/run_gated_builds.py --out-dir "$OUT/t4_gated" --workers 8
step t4 python -I validation/independent_stereo_check/run_t4.py --out-dir "$OUT/t4" --gated-dir "$OUT/t4_gated" --obabel /home/mushakibbb/miniconda3/envs/dock2md/bin/obabel --workers 8

# T1
export PYTHONPATH="$WT/src:$WT/validation:$WT"
cd "$WT/validation" || exit 2
step t1 python -m negative.runner --output-dir "$OUT/t1"
cd "$WT" || exit 2
export PYTHONPATH="$WT/src"

# T3 (worked example, fresh copy)
mkdir -p "$OUT/t3" && cp -r examples/protein-ligand-basic "$OUT/t3/"
cd "$OUT/t3/protein-ligand-basic" || exit 2
step t3 python -m dock2md md run amber/project.yaml
cd "$WT" || exit 2

# T8 arm 1 then arm 2
step t8_arm1 python -I validation/md_scope_probe/run_t8.py --out-dir "$OUT/t8_arm1" --gmx /usr/local/gromacs/bin/gmx
step t8_arm2 python -I validation/md_scope_probe/run_t8.py --out-dir "$OUT/t8_arm2" --gmx /usr/local/gromacs/bin/gmx --arm 2
date -u +%FT%TZ > "$OUT/finished.txt"
echo ALL DONE | tee -a "$OUT/steps.log"
