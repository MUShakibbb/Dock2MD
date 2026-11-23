#!/usr/bin/env python3
"""Build the UOX benchmark's shared starting system, identically for both arms.

The system definition, in one place:

  1. 4N3M expanded to its A+B dimer -- the active site is interfacial and a
     monomer is invalid (pre-registration §2, DD-203).
  2. `CL402` REMOVED -- a condition-dependent competitive inhibitor supplied
     by that crystal's 0.1 M NaCl ([OPEN-3]).
  3. W1 placed at the position observed in chloride-free 7A0L, transferred
     on the invariant frame (`transplant_w1_from_7a0l.py`) rather than
     invented.
  4. Crystallographic D2O stripped; bulk solvent is added by the solvation
     step. W1 is the exception and is retained explicitly, because it is a
     declared endpoint rather than bulk.
  5. All H/D stripped -- 4N3M carries neutron-refined deuteriums that no
     force field names. Hydrogens are rebuilt by `pdb2gmx`.

Everything here is receptor-side and therefore IDENTICAL for both arms.
The arms differ only in the ligand's protonation state, which is applied
downstream, and in the one counterion that difference forces.

Deliberately NOT corrected: Asn254 is left in 4N3M's own conformation.
Measured against 7A0L on the invariant frame its side chain differs by up
to 3.1 A (CB by 1.9 A) -- a genuine rotamer difference between the
chloride-bound and water-bound states, neutron-determined in both. The
constructed system therefore starts with Asn254 adapted to an ion that has
been removed. That is a real, declared starting-state property --
pre-registration §7 secondary endpoint 4 already tracks Asn254 torsions --
and substituting 7A0L's rotamer would import a second structure's
conformation into the exemplar, which is a change to the system definition
and the owner's call.
"""
from __future__ import annotations

import subprocess
import sys
from pathlib import Path

LIGAND_RESNAME = "AZA"
LIGAND_RESNUM = 401
W1_RESNAME = "HOH"
W1_RESNUM = 900
KEEP_CHAINS = ("A", "B")


def run(cmd, **kw):
    print("  $", " ".join(str(c) for c in cmd))
    return subprocess.run(cmd, check=True, capture_output=True, text=True, **kw)


def expand_dimer(source: Path, out: Path, repo_src: Path) -> Path:
    """Through the shipped command, not a private reimplementation."""
    env = {"PYTHONPATH": str(repo_src)}
    import os

    merged = dict(os.environ, **env)
    run([sys.executable, "-m", "dock2md", "expand-assembly",
         "-r", str(source), "-o", str(out),
         "--keep-chains", ",".join(KEEP_CHAINS)], env=merged)
    return out


def split_system(dimer: Path, w1_atoms, out_dir: Path):
    """Protein(+W1) and ligand, with the chloride and D2O dropped."""
    out_dir.mkdir(parents=True, exist_ok=True)
    protein_lines, ligand_lines = [], []
    dropped = {"CL": 0, "DOD": 0, "hydrogen": 0, "other_het": 0}

    for line in dimer.read_text(encoding="utf-8").splitlines():
        if not line.startswith(("ATOM  ", "HETATM")):
            continue
        resn = line[17:20].strip()
        element = line[76:78].strip().upper()
        chain = line[21]

        if element in ("H", "D"):
            dropped["hydrogen"] += 1
            continue
        if resn == "CL":
            dropped["CL"] += 1
            continue
        if resn in ("DOD", "HOH"):
            dropped["DOD"] += 1
            continue
        if resn == LIGAND_RESNAME:
            # Only the copy-A ligand is the benchmark's ligand; the dimer's
            # second active site carries its own copy, which is real biology
            # but not this measurement.
            if chain == "A" and int(line[22:26]) == LIGAND_RESNUM:
                ligand_lines.append(line)
            continue
        if line.startswith("HETATM"):
            dropped["other_het"] += 1
            continue
        protein_lines.append(line)

    #
    # W1, as an explicit ordered water on chain A, written with the
    # force field's own atom names (OW/HW1/HW2).
    #
    # The hydrogens are NOT built here. This CHARMM port's `solvent.hdb`
    # carries no HOH/TIP3 entry -- verified -- so `pdb2gmx` cannot
    # generate water hydrogens and a crystallographic water must arrive
    # with them. 7A0L is perdeuterated and observed W1's D1 and D2
    # directly at occupancy 0.93, so the ORIENTATION is transferred with
    # the position rather than guessed. Guessing it would have put an
    # invented geometry into the one water the benchmark measures.
    #
    w1_lines = []
    for serial, (name, xyz, element) in enumerate(w1_atoms, start=99996):
        w1_lines.append(
            f"HETATM{serial:>5}  {name:<3} {W1_RESNAME} A{W1_RESNUM:>4}    "
            f"{xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}"
            f"  1.00  0.00          {element:>2}"
        )

    receptor = out_dir / "receptor_dimer_w1.pdb"
    receptor.write_text(
        "\n".join(protein_lines + w1_lines + ["END"]) + "\n", encoding="utf-8",
    )
    ligand = out_dir / "ligand_AZA.pdb"
    ligand.write_text("\n".join(ligand_lines + ["END"]) + "\n", encoding="utf-8")

    print(f"  protein atoms : {len(protein_lines)}")
    print(f"  ligand atoms  : {len(ligand_lines)}")
    print(f"  dropped       : {dropped}")
    return receptor, ligand


def main():
    here = Path(__file__).resolve().parent
    repo_src = here.parent.parent / "src"
    work = Path(sys.argv[1]) if len(sys.argv) > 1 else here / "build"
    source = Path(sys.argv[2]) if len(sys.argv) > 2 else here / "4n3m.pdb"
    seven = Path(sys.argv[3]) if len(sys.argv) > 3 else here / "7a0l.pdb"
    work.mkdir(parents=True, exist_ok=True)

    print("[1/3] expand to the A+B dimer (shipped `dock2md expand-assembly`)")
    dimer = expand_dimer(source, work / "dimer.pdb", repo_src)

    print("[2/3] locate W1 from chloride-free 7A0L")
    sys.path.insert(0, str(here))
    import transplant_w1_from_7a0l as tw

    target, mobile = tw.expand(str(source)), tw.expand(str(seven))
    ti, mi = tw.index(target), tw.index(mobile)
    shared = [k for k in tw.FRAME_ATOMS if k in ti and k in mi]
    import numpy as np

    R, mc, tc, rmsd = tw.kabsch(
        np.array([mi[k] for k in shared]), np.array([ti[k] for k in shared]),
    )
    if rmsd > tw.MAX_FIT_RMSD:
        raise SystemExit(f"W1 transfer refused: fit RMSD {rmsd:.3f} A")
    lig = {a["name"]: a for a in mobile if a["resn"] == "AZA" and a["copy"] == "A"}
    pts = np.array([lig[n]["xyz"] for n in tw.RING])
    centroid = pts.mean(axis=0)
    normal = np.linalg.svd(pts - centroid)[2][2]
    phe = np.array([m["xyz"] for m in mobile if m["copy"] == "A"
                    and m["resi"] == 159 and m["name"] in tw.PHE_RING]).mean(axis=0)
    if np.dot(phe - centroid, normal) > 0:
        normal = -normal
    w1 = next(
        a for a in mobile
        if a["resn"] in ("HOH", "DOD") and a["name"] == "O"
        and 2.0 < float(np.dot(a["xyz"] - centroid, normal)) < 4.5
        and float(np.linalg.norm(
            (a["xyz"] - centroid)
            - np.dot(a["xyz"] - centroid, normal) * normal)) < 2.5
    )
    # Take the whole water molecule -- oxygen and its two observed
    # deuteriums -- and rename to the force field's TIP3P atom names.
    members = [a for a in mobile
               if a["resn"] == w1["resn"] and a["resi"] == w1["resi"]
               and a["copy"] == w1["copy"]]
    rename = {"O": ("OW", "O"), "D1": ("HW1", "H"), "D2": ("HW2", "H"),
              "H1": ("HW1", "H"), "H2": ("HW2", "H")}
    w1_atoms = []
    for a in sorted(members, key=lambda x: x["name"]):
        if a["name"] not in rename:
            continue
        name, element = rename[a["name"]]
        w1_atoms.append((name, (a["xyz"] - mc) @ R + tc, element))
    w1_atoms.sort(key=lambda x: {"OW": 0, "HW1": 1, "HW2": 2}[x[0]])
    if len(w1_atoms) != 3:
        raise SystemExit(
            f"W1 has {len(w1_atoms)} transferable atoms, expected OW+HW1+HW2 -- "
            "this port's solvent.hdb cannot generate water hydrogens, so they "
            "must come from the structure."
        )
    w1_xyz = w1_atoms[0][1]
    print(f"  fit RMSD {rmsd:.3f} A; W1 (OW+2H, observed orientation) at "
          f"{w1_xyz[0]:.3f} {w1_xyz[1]:.3f} {w1_xyz[2]:.3f}")

    print("[3/3] split into receptor(+W1) and ligand, dropping CL402 and D2O")
    receptor, ligand = split_system(dimer, w1_atoms, work)
    print(f"\n  receptor: {receptor}")
    print(f"  ligand  : {ligand}")


if __name__ == "__main__":
    main()
