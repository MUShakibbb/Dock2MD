"""Run the harness's input extraction for 10DJ_H8H into a directory given as argv[1]; print RDKit version. Measurement only."""
import sys
from pathlib import Path

sys.path.insert(0, "/home/mushakibbb/Gromacs/claude/.claude/worktrees/pr-f-owner-decisions/validation")
sys.path.insert(0, "/home/mushakibbb/Gromacs/claude/.claude/worktrees/pr-f-owner-decisions/src")
import rdkit
import run_population_b_confirmatory as h

out = Path(sys.argv[1])
out.mkdir(parents=True, exist_ok=True)
cache = Path("/mnt/d/Research_works/Dock2MD/benchmark_data/validation_f_c")
res = h.extract_inputs_from_cif("10DJ", "H8H", cache / "cif_cache", cache / "ccd" / "cache", out)
print("rdkit", rdkit.__version__, "result is None:", res is None)
for p in sorted(out.iterdir()):
    print(p.name)
