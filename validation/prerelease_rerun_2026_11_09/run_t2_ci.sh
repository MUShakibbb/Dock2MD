#!/usr/bin/env bash
# T2 again under the SHIPPED environment (dock2md-ci, RDKit 2025.09.5), which is what the frozen passes used.
set -u
WT=/home/mushakibbb/Gromacs/claude/.claude/worktrees/pr-f-owner-decisions
OUT=/mnt/d/Research_works/Dock2MD/Claude/prerelease_rerun_2026-11-09
export PYTHONNOUSERSITE=1
export PATH="/home/mushakibbb/miniconda3/envs/dock2md-ci/bin:/usr/bin:$PATH:/usr/local/gromacs/bin"
export PYTHONPATH="$WT/src"
until grep -q "T2 DONE" "$OUT/steps2.log"; do sleep 20; done
cd "$WT" || exit 2
python -c "import rdkit; print('rdkit', rdkit.__version__)" > "$OUT/t2ci_versions.txt"
which dock2md >> "$OUT/t2ci_versions.txt"
step() { name="$1"; shift; echo "=== $name start $(date -u +%T)" | tee -a "$OUT/steps3.log"; "$@" > "$OUT/$name.log" 2>&1; rc=$?; echo "=== $name exit $rc $(date -u +%T)" | tee -a "$OUT/steps3.log"; }
step t2ci_popc python validation/run_population_c.py --expect-manifest-sha256 6fe14ac33749466731e717900f71ca27bb6ef6ded68c3ab7b7d49bd87be5f197 --out-dir "$OUT/t2ci_popc" --workers 8 --timeout 900
step t2ci_popb_f0 python validation/rerun_population_b_f0_cli.py "$OUT/t2ci_popb_f0" /mnt/d/Research_works/Dock2MD/validation_f/population_b_production
step t2ci_popb_ptmpl python validation/rerun_population_b_ptmpl.py "$WT" "$OUT/t2ci_popb_ptmpl" 8
echo "T2CI DONE" | tee -a "$OUT/steps3.log"
