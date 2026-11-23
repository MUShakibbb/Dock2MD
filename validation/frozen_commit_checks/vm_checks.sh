#!/usr/bin/env bash
# Run ON the VM after vm_gmx.sh and vm_env.sh (see ../dispatch_live_check/): the slow tier, T3 and T8 on the commit under test, with the
# protocols of EV-BENCH-293 reused unchanged (slow tier single worker; T3 `md run` of the shipped amber example with --threads 8;
# T8 arm 1 then arm 2). Nothing else runs on the machine. One log per step; a step's exit code is recorded in steps.log.
set -u
SRC="$HOME/src_tree"
OUT="$HOME/checks_out"
mkdir -p "$OUT"
export PYTHONNOUSERSITE=1
export PATH="$HOME/miniforge3/envs/dock2md-locked/bin:/usr/local/gromacs/bin:$HOME/miniforge3/condabin:/usr/local/bin:/usr/bin:$PATH"
export PYTHONPATH="$SRC/src"
cd "$SRC" || exit 2

# untracked fixtures the slow tier needs (uploaded beside the source tree); linked, never committed
{ python -c "import dock2md, rdkit, sys; print(dock2md.__file__, 'rdkit', rdkit.__version__, 'python', sys.version.split()[0])"
  gmx --version 2>/dev/null | grep -m1 "GROMACS version"
  command -v conda acpype antechamber obabel; nproc; uptime; date -u +%FT%TZ; } > "$OUT/env.txt" 2>&1

step() { name="$1"; shift; echo "=== $name start $(date -u +%T)" >> "$OUT/steps.log"; "$@" > "$OUT/$name.log" 2>&1; rc=$?; echo "=== $name exit $rc $(date -u +%T)" >> "$OUT/steps.log"; }

step slow_tier python -m pytest -m slow -p no:cacheprovider -rs -q

rm -rf "$OUT/t3" && mkdir -p "$OUT/t3" && cp -r examples/protein-ligand-basic "$OUT/t3/"
cd "$OUT/t3/protein-ligand-basic" && step t3 python -m dock2md md run amber/project.yaml --threads 8
cd "$SRC" || exit 2

step t8_arm1 python validation/md_scope_probe/run_t8.py --out-dir "$OUT/t8_arm1" --gmx /usr/local/gromacs/bin/gmx
step t8_arm2 python validation/md_scope_probe/run_t8.py --out-dir "$OUT/t8_arm2" --gmx /usr/local/gromacs/bin/gmx --arm 2
echo "ALL DONE $(date -u +%FT%TZ)" >> "$OUT/steps.log"
