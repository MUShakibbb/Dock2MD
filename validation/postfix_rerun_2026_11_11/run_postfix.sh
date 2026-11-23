#!/usr/bin/env bash
# Re-runs after DD-479/480/481 (chemistry.py, ligand_preparer.py, resume.py changed): T4, T1, T2 Populations C and B, T3.
# Workstation environment (RDKit 2026.03.6). Sequential; one log per step. Paths are the ones used on 2026-11-11.
set -u
WT=/home/mushakibbb/Gromacs/claude/.claude/worktrees/docs-audit-fix-batch-2026-11-11
OUT=/mnt/d/Research_works/Dock2MD/Claude/postfix_rerun_2026-11-11
export PYTHONNOUSERSITE=1
export PATH="/home/mushakibbb/miniconda3/envs/dock2md/bin:/usr/bin:$PATH:/usr/local/gromacs/bin"
mkdir -p "$OUT"
cd "$WT" || exit 2
{ git rev-parse HEAD; git diff 9fede317 --stat -- src; echo "src diff vs 9fede317 above (empty = identical)"; } > "$OUT/tree_sha.txt"
date -u +%FT%TZ > "$OUT/started.txt"
uptime > "$OUT/load_at_start.txt"

step() { name="$1"; shift; echo "=== $name start $(date -u +%T)" | tee -a "$OUT/steps.log"; "$@" > "$OUT/$name.log" 2>&1; rc=$?; echo "=== $name exit $rc $(date -u +%T)" | tee -a "$OUT/steps.log"; }

export PYTHONPATH="$WT/src"
python -c "import dock2md,sys; print(dock2md.__file__)" > "$OUT/import_check.txt" 2>&1
grep -q "$WT/src" "$OUT/import_check.txt" || { echo "REFUSED: wrong source tree"; cat "$OUT/import_check.txt"; exit 3; }

step t4_gated python validation/independent_stereo_check/run_gated_builds.py --out-dir "$OUT/t4_gated" --workers 8
step t4 python validation/independent_stereo_check/run_t4.py --out-dir "$OUT/t4" --gated-dir "$OUT/t4_gated" --obabel /home/mushakibbb/miniconda3/envs/dock2md/bin/obabel --workers 8

export PYTHONPATH="$WT/src:$WT/validation:$WT"
cd "$WT/validation" || exit 2
step t1 python -m negative.runner --output-dir "$OUT/t1"
cd "$WT" || exit 2
export PYTHONPATH="$WT/src"

step t2_popc python validation/run_population_c.py --expect-manifest-sha256 6fe14ac33749466731e717900f71ca27bb6ef6ded68c3ab7b7d49bd87be5f197 --out-dir "$OUT/t2_popc" --workers 8 --timeout 900
step t2_popb_f0 python validation/rerun_population_b_f0_cli.py "$OUT/t2_popb_f0" /mnt/d/Research_works/Dock2MD/validation_f/population_b_production
step t2_popb_ptmpl python validation/rerun_population_b_ptmpl.py "$WT" "$OUT/t2_popb_ptmpl" 8

mkdir -p "$OUT/t3" && cp -r examples/protein-ligand-basic "$OUT/t3/"
cd "$OUT/t3/protein-ligand-basic" || exit 2
step t3 python -m dock2md md run amber/project.yaml --threads 8
cd "$WT" || exit 2
date -u +%FT%TZ > "$OUT/finished.txt"
echo ALL DONE | tee -a "$OUT/steps.log"
