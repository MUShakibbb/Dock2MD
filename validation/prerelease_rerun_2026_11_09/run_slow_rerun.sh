#!/usr/bin/env bash
# Re-run only the 7 slow tests that timed out, alone on an idle machine, same environment as run_slow.sh.
set -u
WT=/home/mushakibbb/Gromacs/claude/.claude/worktrees/pr-f-owner-decisions
OUT=/mnt/d/Research_works/Dock2MD/Claude/prerelease_rerun_2026-11-09
export PYTHONNOUSERSITE=1
export PYTHONPATH="$WT/src"
export PATH="/home/mushakibbb/miniconda3/condabin:/home/mushakibbb/miniconda3/envs/dock2md/bin:/usr/local/gromacs/bin:/usr/bin:$PATH"
cd "$WT" || exit 2
uptime > "$OUT/slow_rerun_load.txt"
date -u +%FT%TZ >> "$OUT/slow_rerun_load.txt"
python -m pytest -m slow -p no:cacheprovider -rs -q \
  -k "test_prepare_trajectory_produces_pbc_whole_complex or test_analysis_engine or test_to_gromacs_topology_raises_on_atom_count_mismatch" \
  > "$OUT/slow_rerun.log" 2>&1
echo "rerun exit $?" > "$OUT/slow_rerun_exit.txt"
date -u +%FT%TZ >> "$OUT/slow_rerun_exit.txt"
