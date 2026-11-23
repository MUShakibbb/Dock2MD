#!/usr/bin/env bash
# R1 workstation pass (dock2md env: RDKit 2026.03.6) on v0.5.0 RC tree (src == 6d2b94f2).
# Sequential, one job at a time. Reuses N1's paired SDF gated_builds dir (`n1_mol2/t4_gated_sdf`).
#
# Usage:
#   bash validation/release_anchor_2026_11_18/run_r1_workstation.sh <WT> <ROOT_OUT>
set -u

WT="${1:-/home/mushakibbb/Gromacs/claude/.claude/worktrees/pre-050-manuscript-validations}"
ROOT_OUT="${2:-/mnt/d/Research_works/Dock2MD/Claude/release_050_validations_2026-11-18}"
N1_GATED="$ROOT_OUT/n1_mol2/t4_gated_sdf"
OUT="$ROOT_OUT/r1_anchor"

export PYTHONNOUSERSITE=1
export PATH="/home/mushakibbb/miniconda3/envs/dock2md/bin:/usr/bin:$PATH:/usr/local/gromacs/bin"
export PYTHONPATH="$WT/src"

if [ ! -f "$N1_GATED/gated_builds.json" ]; then
  echo "REFUSED: missing N1 paired SDF gated_builds at $N1_GATED/gated_builds.json" >&2
  exit 2
fi

mkdir -p "$OUT"
cd "$WT" || exit 2
{
  git rev-parse HEAD
  git diff 6d2b94f283eb90c2096c3a415abf8de9fab732ae --stat -- src
  echo "src diff vs 6d2b94f2 above (empty = identical)"
} > "$OUT/tree_sha.txt"

if [ -n "$(git diff 6d2b94f283eb90c2096c3a415abf8de9fab732ae --stat -- src)" ]; then
  echo "REFUSED: src/ differs from 6d2b94f2" >&2
  exit 2
fi

python -c "import rdkit, dock2md, sys; print('python', sys.executable); print('rdkit', rdkit.__version__); print('dock2md', dock2md.__file__)" > "$OUT/import_check.txt" 2>&1
which dock2md >> "$OUT/import_check.txt" 2>&1
grep -q "$WT/src" "$OUT/import_check.txt" || { echo "REFUSED: wrong dock2md source tree"; cat "$OUT/import_check.txt"; exit 3; }

date -u +%FT%TZ > "$OUT/started.txt"
uptime > "$OUT/load_at_start.txt"

step() {
  name="$1"
  shift
  echo "=== $name start $(date -u +%T)" | tee -a "$OUT/steps.log"
  "$@" > "$OUT/$name.log" 2>&1
  rc=$?
  echo "=== $name exit $rc $(date -u +%T)" | tee -a "$OUT/steps.log"
  if [ "$rc" -ne 0 ]; then
    echo "STEP FAILED: $name (rc=$rc)" | tee -a "$OUT/steps.log"
    return "$rc"
  fi
}

step t4 python validation/independent_stereo_check/run_t4.py \
  --out-dir "$OUT/t4" \
  --gated-dir "$N1_GATED" \
  --obabel /home/mushakibbb/miniconda3/envs/dock2md/bin/obabel \
  --workers 8 || exit 1

step t2_popc python validation/run_population_c.py \
  --expect-manifest-sha256 6fe14ac33749466731e717900f71ca27bb6ef6ded68c3ab7b7d49bd87be5f197 \
  --out-dir "$OUT/t2_popc" \
  --workers 8 \
  --timeout 900 || exit 1

step t2_popb_f0 python validation/rerun_population_b_f0_cli.py \
  "$OUT/t2_popb_f0" \
  /mnt/d/Research_works/Dock2MD/validation_f/population_b_production || exit 1

step t2_popb_ptmpl python validation/rerun_population_b_ptmpl.py \
  "$WT" \
  "$OUT/t2_popb_ptmpl" \
  8 || exit 1

step t8_arm1 python validation/md_scope_probe/run_t8.py \
  --out-dir "$OUT/t8_arm1" \
  --gmx /usr/local/gromacs/bin/gmx || exit 1

step t8_arm2 python validation/md_scope_probe/run_t8.py \
  --out-dir "$OUT/t8_arm2" \
  --gmx /usr/local/gromacs/bin/gmx \
  --arm 2 || exit 1

mkdir -p "$OUT/t3" && cp -r "$WT/examples/protein-ligand-basic" "$OUT/t3/"
cd "$OUT/t3/protein-ligand-basic" || exit 2
step t3 python -m dock2md md run amber/project.yaml --threads 8 || exit 1
cd "$WT" || exit 2

step draft_h python validation/release_anchor_2026_11_18/run_draft_h_transcript.py \
  --wt "$WT" \
  --out-dir "$OUT/draft_h" || exit 1

date -u +%FT%TZ > "$OUT/finished.txt"
echo "R1 WORKSTATION DONE" | tee -a "$OUT/steps.log"
