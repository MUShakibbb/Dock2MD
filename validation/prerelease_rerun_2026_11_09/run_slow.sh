#!/usr/bin/env bash
# Slow tier (-m slow) on the release-candidate tree, single worker, nothing else running. Fixtures symlinked, never staged.
set -u
WT=/home/mushakibbb/Gromacs/claude/.claude/worktrees/pr-f-owner-decisions
CAN=/home/mushakibbb/Gromacs/claude
OUT=/mnt/d/Research_works/Dock2MD/Claude/prerelease_rerun_2026-11-09
export PYTHONNOUSERSITE=1
export PYTHONPATH="$WT/src"
export PATH="/home/mushakibbb/miniconda3/condabin:/home/mushakibbb/miniconda3/envs/dock2md/bin:/usr/local/gromacs/bin:/usr/bin:$PATH"
cd "$WT" || exit 2
for f in Final_receptor.pdb test_md_3152 charmm-gui 3HTB_charmm-gui Minimized_4ey7.pdb charmm36-feb2026_cgenff-5.0.ff; do
  if [ -e "$CAN/$f" ] && [ ! -e "$WT/$f" ]; then ln -s "$CAN/$f" "$WT/$f"; echo "linked $f" >> "$OUT/slow_links.txt"; fi
done
date -u +%FT%TZ > "$OUT/slow_started.txt"
python -c "import dock2md,rdkit; print(dock2md.__file__, rdkit.__version__)" > "$OUT/slow_env.txt"
gmx --version 2>/dev/null | grep -m1 "GROMACS version" >> "$OUT/slow_env.txt"
nice -n 5 python -m pytest -m slow -p no:cacheprovider -rs -q > "$OUT/slow_tier.log" 2>&1
echo "slow exit $?" > "$OUT/slow_exit.txt"
date -u +%FT%TZ >> "$OUT/slow_exit.txt"
