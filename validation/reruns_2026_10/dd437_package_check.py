"""Call the package's own prepare_trajectory on real archived trajectories, under whichever source tree
PYTHONPATH selects, and write per-case results. Used to compare the unfixed tree (fcc1c06) with the fix.

usage: dd437_package_check.py <label> <out_root>
Limited to the first 20 ps so it is quick; the trajectory is otherwise untouched.
"""
import json
import shutil
import sys
from pathlib import Path
from types import SimpleNamespace

import MDAnalysis as mda
import numpy as np

import dock2md
from dock2md import trajectory_preparation as tp
from dock2md.topology_merge import extract_ligand_residue_name

label, out_root = sys.argv[1], Path(sys.argv[2])
EXP = Path("/home/mushakibbb/Gromacs/claude/experiments")
CASES = {
    # ion between protein and ligand: failed before the fix
    "VAL-005_rep05": EXP / "VAL-005_1CIL/run_output_v1_dd151_replica_05",
    # no ion, Protein_MOL is a prefix: worked before, must be unchanged
    "VAL-002_v1": EXP / "VAL-002_3HTB_JZ4/run_output_v1",
}
results = {"source_tree": str(Path(dock2md.__file__).parent), "cases": {}}
for name, run in CASES.items():
    sim = run / "sim"
    itp = next((run / "param").rglob("*_GMX.itp"))
    work = out_root / label / name
    if work.exists():
        shutil.rmtree(work)
    work.mkdir(parents=True)
    # cut the real trajectory to its first 20 ps so the check is quick (a copy; the archive is untouched)
    short = work / "sim"
    short.mkdir()
    shutil.copy(sim / "production.tpr", short / "production.tpr")
    shutil.copy(sim / "production.gro", short / "production.gro")
    import subprocess
    subprocess.run(
        ["/usr/local/gromacs/bin/gmx", "trjconv", "-f", str(sim / "production.xtc"), "-s", str(sim / "production.tpr"),
         "-e", "20", "-o", str(short / "production.xtc")],
        input="0\n", text=True, capture_output=True, check=True)
    prepared = SimpleNamespace(
        has_ligand=True,
        provenance=SimpleNamespace(ligand_topology=SimpleNamespace(itp_path=itp), receptor_source_path=None),
    )
    simrun = SimpleNamespace(
        stage_status={"production": "completed"},
        authoritative_state=SimpleNamespace(coordinate_path=short / "production.gro"),
    )
    entry = {}
    try:
        prep = tp.prepare_trajectory(prepared, simrun, work / "analysis", gmx_bin="/usr/local/gromacs/bin/gmx")
        u = mda.Universe(str(prep.structure_path), str(prep.trajectory_path))
        coords = np.array([ts.positions.copy() for ts in u.trajectory])
        np.save(work / "whole_coords.npy", coords)
        entry = {"outcome": "succeeded", "n_atoms": prep.n_atoms, "frames": len(u.trajectory),
                 "ligand_atoms": len(u.select_atoms(f"resname {prep.ligand_residue_name}"))}
    except Exception as exc:  # a refusal/crash is the result being measured, not something to hide
        entry = {"outcome": "failed", "error_type": type(exc).__name__, "error": str(exc).splitlines()[0][:200]}
        for line in str(exc).splitlines():
            if "Index[" in line:
                entry["gromacs"] = line.strip()
    results["cases"][name] = entry
(out_root / label).mkdir(parents=True, exist_ok=True)
(out_root / label / "result.json").write_text(json.dumps(results, indent=2))
print(json.dumps(results, indent=2))
