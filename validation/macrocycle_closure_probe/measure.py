"""Step 2 of the #523 / DD-478 probe: dock the two prepared rapamycin PDBQTs with Vina over three seeds.

Writes `out_<default|rigid>_<seed>.pdbqt` next to the inputs; `analyze.py` then measures the closure. Paths are the
ones used on 2026-11-09 (the VAL-012 receptor and box). Measurement only; not package code.
"""
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, "src")
from dock2md.docking_runner import _meeko_prepare_receptor_pdbqt  # noqa: E402

D = Path("/home/mushakibbb/.claude/jobs/bc308237/tmp/m523")
REC = Path("/mnt/d/Research_works/Dock2MD/Claude/redocking_rerun_2026-11-07/armA/R7/seed101/derived_inputs/receptor_from_complex.pdb")
CENTER = ("3.06", "12.53", "13.36")

rec = _meeko_prepare_receptor_pdbqt(REC, D / "receptor")
for mode in ("default", "rigid"):
    for seed in (101, 102, 103):
        out = D / f"out_{mode}_{seed}.pdbqt"
        cmd = ["/usr/bin/vina", "--receptor", str(rec), "--ligand", str(D / f"rapa_{mode}.pdbqt"),
               "--center_x", CENTER[0], "--center_y", CENTER[1], "--center_z", CENTER[2],
               "--size_x", "26", "--size_y", "26", "--size_z", "26", "--exhaustiveness", "8",
               "--num_modes", "9", "--seed", str(seed), "--out", str(out), "--cpu", "8"]
        result = subprocess.run(cmd, capture_output=True, text=True)
        print(mode, seed, "exit", result.returncode, flush=True)
