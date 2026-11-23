"""DD-224 validation: measure W1 on both completed UOX 25 ns arms.

Runs through the package's own API -- `prepare_water_trajectory` then
`WaterSiteAnalyzer` -- against the existing trajectories. No MD is
re-simulated; the ledger already records all four stages complete.

Identifying W1
--------------
W1 was placed in the peroxo hole from chloride-free 7A0L before bulk
solvation, so in the finished topology it is an ordinary `SOL` residue
whose number GROMACS assigned. Assuming "it is the first SOL" would be a
guess, so it is identified by geometry: it was placed making an
O-H...pi contact with the ligand, and the system contains exactly one
ligand, so the water nearest the ligand at frame 0 IS W1.

The protein anchor is then DERIVED by the analyzer from the solute atoms
coordinating that water, rather than named here. A named anchor is where
the first version of this harness went wrong: `(resid 57 and name OG1)
or (resid 254 and name ND2)` matches both protomers' copies, so its
centroid is the dimer's midpoint rather than either peroxo hole. That
point lies in bulk solvent, and the run duly reported occupancy 1.0000
with ~2400 exchanges over 2501 frames -- internally consistent, and
scientifically meaningless. The package measured exactly the site it was
told to; the site was wrong.

Reports the four DD-224 quantities per arm, plus the cost the capability
actually incurs, measured rather than estimated.
"""
from __future__ import annotations

import sys
import time
from pathlib import Path

sys.path.insert(0, "/mnt/data/dock2md-repo/src")

from dock2md.trajectory_preparation import prepare_water_trajectory  # noqa: E402
from dock2md.water_analysis import WaterSiteAnalyzer, write_water_site_csv  # noqa: E402

GATE = Path("/mnt/data/uox_gate")
# W1 is located via the LIGAND, which is unambiguous: it was placed in
# the peroxo hole making an O-H...pi contact with it, and the system
# contains exactly one ligand.
#
# An earlier version anchored on "(resid 57 and name OG1) or (resid 254
# and name ND2)". That was WRONG and the failure is worth recording: the
# selection matches BOTH protomers' copies, so its centroid is the
# dimer's midpoint rather than either peroxo hole -- a point in bulk
# solvent, where a water is always within 0.35 nm and exchanges every
# frame. It produced occupancy 1.0000 with ~2400 exchanges over 2501
# frames: internally consistent, and scientifically meaningless.
LIGAND_SEL = "resname MOL"


def identify_w1(structure: Path, trajectory: Path, ligand_sel: str) -> int:
    import warnings
    warnings.filterwarnings("ignore")
    import numpy as np
    import MDAnalysis as mda

    u = mda.Universe(str(structure), str(trajectory))
    u.trajectory[0]
    lig = u.select_atoms(ligand_sel)
    if len(lig) == 0:
        raise SystemExit(f"ligand selection {ligand_sel!r} matched no atoms")
    waters = u.select_atoms("name OW or (resname SOL HOH WAT TIP3 and name O)")
    if len(waters) == 0:
        raise SystemExit("no waters in the prepared water trajectory")
    centre = lig.center_of_geometry()
    d = np.linalg.norm(waters.positions - centre, axis=1)
    i = int(np.argmin(d))
    print(f"    ligand atoms: {len(lig)}   waters: {len(waters)}")
    print(f"    water nearest the ligand at frame 0: resid {waters[i].resid} "
          f"({d[i]/10.0:.3f} nm from the ligand centre) -> treated as W1")
    return int(waters[i].resid)


def run_arm(arm: str) -> None:
    print(f"\n=== {arm} ===")
    sim = GATE / arm / "run_output" / "sim"
    work = GATE / arm / "run_output" / "analysis" / "water_site"

    t0 = time.time()
    wt = prepare_water_trajectory(
        sim / "production.tpr", sim / "production.xtc", work,
        ligand_residue_name="MOL", gmx_bin="/mnt/data/gromacs-2026.3-install/bin/gmx",
    )
    t_prep = time.time() - t0
    size_mb = wt.trajectory_path.stat().st_size / 1e6
    solute_mb = (GATE / arm / "run_output" / "analysis" / "trajectory"
                 / "whole.xtc").stat().st_size / 1e6
    print(f"  preparation: {t_prep:.0f} s   atoms {wt.n_atoms}")
    print(f"  water trajectory {size_mb:.0f} MB   vs solute-only {solute_mb:.0f} MB "
          f"({size_mb/solute_mb:.1f}x)")

    resid = identify_w1(wt.structure_path, wt.trajectory_path, LIGAND_SEL)

    t1 = time.time()
    s = WaterSiteAnalyzer().run(
        wt.structure_path, wt.trajectory_path,
        reference_water_selection=f"resid {resid}",
        # No site_atoms: let the analyzer derive the anchor from the
        # solute atoms actually coordinating W1 in frame 0. That is the
        # general path, and it cannot pick the wrong protomer.
    )
    t_an = time.time() - t1
    write_water_site_csv(s, work / "water_site.csv")

    print(f"  analysis: {t_an:.0f} s over {len(s.times_ps)} frames")
    print(f"  site occupancy fraction      : {s.site_occupancy_fraction:.4f}")
    print(f"  reference retention fraction : {s.reference_retention_fraction:.4f}")
    print(f"  distinct occupants           : {s.distinct_occupants}")
    print(f"  exchange events              : {s.exchange_events}")
    print(f"  anchor atoms used            : {s.anchor_atom_count}")

    # internal consistency -- states that cannot both be true
    bad = [i for i in range(len(s.times_ps))
           if s.reference_present[i] and not s.site_occupied[i]]
    print(f"  IMPOSSIBLE (reference in site but site unoccupied): {len(bad)}")
    unocc = [i for i in range(len(s.times_ps))
             if s.site_occupied[i] and s.occupant_resid[i] is None]
    print(f"  IMPOSSIBLE (occupied with no occupant id)        : {len(unocc)}")
    assert s.reference_retention_fraction <= s.site_occupancy_fraction + 1e-9, (
        "the reference water cannot be in the site more often than the site "
        "is occupied -- that would mean the two questions disagree in a way "
        "physics does not allow"
    )
    print("  consistency: reference retention <= site occupancy  OK")


for arm in ("arm1_reference_monoanion", "arm2_conventional_neutral"):
    run_arm(arm)
