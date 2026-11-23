"""VAL-011 1 ns run: the DD-154 step-5 checks, from the package's own prepared trajectory."""
import json
import sys
from pathlib import Path

import MDAnalysis as mda
import numpy as np

run = Path("/mnt/d/Research_works/Dock2MD/Claude/experiments/reruns_2026-10/c8_val011/prepared/run_output")
traj = run / "analysis" / "trajectory"
u = mda.Universe(str(traj / "whole.gro"), str(traj / "whole.xtc"))
lig = u.select_atoms("resname MOL")
out = {"frames": len(u.trajectory), "t_end_ps": float(u.trajectory[-1].time), "n_atoms": len(u.atoms),
       "ligand_atoms": len(lig)}

# --- the cut: THR147 C (and its terminal O) to GLY150 N, over time -----------------------------
c147 = u.select_atoms("resname THR and resid 147 and name C")
n150 = u.select_atoms("resname GLY and resid 150 and name N")
assert len(c147) == 1 and len(n150) == 1, (len(c147), len(n150))
d_gap = np.array([np.linalg.norm(c147.positions[0] - n150.positions[0]) for ts in u.trajectory])
out["gap_C147_N150_A"] = {"start": round(float(d_gap[0]), 2), "min": round(float(d_gap.min()), 2),
                          "max": round(float(d_gap.max()), 2), "mean": round(float(d_gap.mean()), 2),
                          "peptide_bond_formed_(<1.6A)": bool((d_gap < 1.6).any())}

# --- amidinium to Asp189 -----------------------------------------------------------------------
asp_o = u.select_atoms("resname ASP and resid 189 and name OD1 OD2")
assert len(asp_o) == 2
lig_n = lig.select_atoms("name N*")
u.trajectory[0]
d0 = np.array([[np.linalg.norm(n.position - o.position) for o in asp_o] for n in lig_n])
close = [lig_n[i].name for i in range(len(lig_n)) if d0[i].min() < 3.5]
out["ligand_N_within_3p5A_of_Asp189_O_at_frame0"] = close
series = {}
for name in close:
    a = lig.select_atoms(f"name {name}")[0]
    series[name] = np.array([min(np.linalg.norm(a.position - o.position) for o in asp_o) for ts in u.trajectory])
out["amidine_N_to_nearest_Asp189_O_A"] = {k: {"start": round(float(v[0]), 2), "mean": round(float(v.mean()), 2),
                                              "max": round(float(v.max()), 2),
                                              "frames_<3.5A": f"{int((v < 3.5).sum())}/{len(v)}"} for k, v in series.items()}

# --- ligand heavy-atom RMSD after backbone superposition (first frame reference) ---------------
from MDAnalysis.analysis import align, rms

ref = mda.Universe(str(traj / "whole.gro"), str(traj / "whole.xtc"))
R = rms.RMSD(u, ref, select="backbone", groupselections=["resname MOL and not name H*"], ref_frame=0)
R.run()
lig_rmsd = R.results.rmsd[:, 3] / 10.0  # columns: frame, time, backbone, ligand; A -> nm
bb_rmsd = R.results.rmsd[:, 2] / 10.0
out["ligand_heavy_rmsd_nm_after_backbone_fit"] = {"mean": round(float(lig_rmsd.mean()), 3), "max": round(float(lig_rmsd.max()), 3),
                                                  "last": round(float(lig_rmsd[-1]), 3)}
out["backbone_rmsd_nm"] = {"mean": round(float(bb_rmsd.mean()), 3), "max": round(float(bb_rmsd.max()), 3), "last": round(float(bb_rmsd[-1]), 3)}
print(json.dumps(out, indent=2))
