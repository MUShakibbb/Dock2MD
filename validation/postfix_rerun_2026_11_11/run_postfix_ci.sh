#!/usr/bin/env bash
# The 2026-11-11 re-runs again under the SHIPPED environment (dock2md-ci: RDKit 2025.09.5, the version environment.yml and
# locks/ pin), after DD-479/480/481. T1, T4 gated builds, T2 Populations C and B. At most 4 workers and `nice`, because another
# job was using the host. T3 (an MD run) and the three-route T4 comparison (PoseBusters is not in this environment) are not run.
set -u
WT=/home/mushakibbb/Gromacs/claude/.claude/worktrees/docs-audit-fix-batch-2026-11-11
OUT=/mnt/d/Research_works/Dock2MD/Claude/postfix_rerun_2026-11-11/ci_rdkit2025
PY=/home/mushakibbb/miniconda3/envs/dock2md-ci/bin/python
export PYTHONNOUSERSITE=1
export PATH="/home/mushakibbb/miniconda3/envs/dock2md-ci/bin:/usr/bin:$PATH:/usr/local/gromacs/bin"
mkdir -p "$OUT"
cd "$WT" || exit 2
{ git rev-parse HEAD; git diff 9fede317 --stat -- src; echo "src diff vs 9fede317 above (empty = identical)"; } > "$OUT/tree_sha.txt"
date -u +%FT%TZ > "$OUT/started.txt"
uptime > "$OUT/load_at_start.txt"
export PYTHONPATH="$WT/src"
$PY -c "import rdkit, dock2md, sys; print('rdkit', rdkit.__version__); print(dock2md.__file__)" > "$OUT/import_check.txt" 2>&1
grep -q "$WT/src" "$OUT/import_check.txt" || { echo "REFUSED: wrong source tree"; cat "$OUT/import_check.txt"; exit 3; }

step() { name="$1"; shift; echo "=== $name start $(date -u +%T)" | tee -a "$OUT/steps.log"; nice -n 10 "$@" > "$OUT/$name.log" 2>&1; rc=$?; echo "=== $name exit $rc $(date -u +%T)" | tee -a "$OUT/steps.log"; }

step t4_gated $PY validation/independent_stereo_check/run_gated_builds.py --out-dir "$OUT/t4_gated" --workers 4

export PYTHONPATH="$WT/src:$WT/validation:$WT"
cd "$WT/validation" || exit 2
step t1 $PY -m negative.runner --output-dir "$OUT/t1"
cd "$WT" || exit 2
export PYTHONPATH="$WT/src"

step t2_popc $PY validation/run_population_c.py --expect-manifest-sha256 6fe14ac33749466731e717900f71ca27bb6ef6ded68c3ab7b7d49bd87be5f197 --out-dir "$OUT/t2_popc" --workers 4 --timeout 900
step t2_popb_f0 $PY validation/rerun_population_b_f0_cli.py "$OUT/t2_popb_f0" /mnt/d/Research_works/Dock2MD/validation_f/population_b_production
step t2_popb_ptmpl $PY validation/rerun_population_b_ptmpl.py "$WT" "$OUT/t2_popb_ptmpl" 4

date -u +%FT%TZ > "$OUT/finished.txt"
echo ALL DONE | tee -a "$OUT/steps.log"
