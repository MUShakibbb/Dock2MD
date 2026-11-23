#!/usr/bin/env bash
# T1 and the T4 gated builds under the SHIPPED environment (dock2md-ci: RDKit 2025.09.5) to compare with 2026.03.6.
set -u
WT=/home/mushakibbb/Gromacs/claude/.claude/worktrees/pr-f-owner-decisions
OUT=/mnt/d/Research_works/Dock2MD/Claude/prerelease_rerun_2026-11-09/ci_rdkit2025
PY=/home/mushakibbb/miniconda3/envs/dock2md-ci/bin/python
export PYTHONNOUSERSITE=1
export PATH="/home/mushakibbb/miniconda3/envs/dock2md-ci/bin:/usr/bin:$PATH:/usr/local/gromacs/bin"
mkdir -p "$OUT"
$PY -c "import rdkit; print('rdkit', rdkit.__version__)" > "$OUT/versions.txt"
export PYTHONPATH="$WT/src:$WT/validation:$WT"
cd "$WT/validation" || exit 2
$PY -m negative.runner --output-dir "$OUT/t1" > "$OUT/t1.log" 2>&1; echo "t1 exit $?" >> "$OUT/steps.log"
cd "$WT" || exit 2
export PYTHONPATH="$WT/src"
$PY -I validation/independent_stereo_check/run_gated_builds.py --out-dir "$OUT/t4_gated" --workers 6 > "$OUT/t4_gated.log" 2>&1; echo "t4_gated exit $?" >> "$OUT/steps.log"
echo done >> "$OUT/steps.log"
