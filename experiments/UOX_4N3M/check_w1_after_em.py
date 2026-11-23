"""Is W1 still in the peroxo hole after energy minimisation?

The construction gate's last question. EM should relax clashes, not
evacuate the site: a W1 that has left the peroxo hole before any dynamics
means the starting state was wrong, and a 25 ns run would then be
measuring the consequences of a bad build rather than physics.

Geometry is checked by the same definition used throughout [OPEN-3] --
on the ligand ring face opposite Phe159, over the centroid.
"""
import sys
from pathlib import Path
import numpy as np

RING = ["N1", "C2", "N3", "C4", "C5", "C6", "N7", "N8", "N9"]
# GAFF/acpype renames ligand atoms; match on element+order is unreliable,
# so the ligand is identified by its residue name and taken whole.
LIG_RESNAMES = {"MOL", "LIG", "AZA"}


def read_gro(path):
    lines = Path(path).read_text().splitlines()
    n = int(lines[1])
    atoms = []
    for line in lines[2:2 + n]:
        atoms.append({
            "resid": int(line[0:5]), "resn": line[5:10].strip(),
            "name": line[10:15].strip(), "idx": int(line[15:20]),
            "xyz": np.array([float(line[20:28]), float(line[28:36]),
                             float(line[36:44])]) * 10.0,   # nm -> A
        })
    return atoms


def main(path):
    atoms = read_gro(path)
    lig = [a for a in atoms if a["resn"] in LIG_RESNAMES]
    if not lig:
        raise SystemExit("no ligand residue found in the minimised system")
    heavy = [a for a in lig if not a["name"].upper().startswith("H")]
    pts = np.array([a["xyz"] for a in heavy])
    centroid = pts.mean(axis=0)
    normal = np.linalg.svd(pts - centroid)[2][2]

    phe = [a for a in atoms if a["resn"] == "PHE"
           and a["name"] in ("CG", "CD1", "CD2", "CE1", "CE2", "CZ")]
    # the Phe159 ring is the one closest to the ligand centroid
    # Group by CONTIGUOUS atom blocks, not by residue number: a .gro
    # numbers residues per chain, so both protomers carry a PHE159 and
    # keying on the number alone merges two rings into one centroid
    # midway between the protomers -- which reads as "no Phe near the
    # ligand" and would fail this gate for a system that is fine.
    by_res, current, last_idx = {}, [], None
    for a in sorted(phe, key=lambda x: x["idx"]):
        if last_idx is not None and a["idx"] - last_idx > 6:
            if current:
                by_res[current[0]["idx"]] = current
            current = []
        current.append(a)
        last_idx = a["idx"]
    if current:
        by_res[current[0]["idx"]] = current
    best = min(
        by_res.values(),
        key=lambda g: np.linalg.norm(
            np.array([x["xyz"] for x in g]).mean(axis=0) - centroid),
    )
    c_phe = np.array([x["xyz"] for x in best]).mean(axis=0)
    if np.dot(c_phe - centroid, normal) > 0:
        normal = -normal
    print(f"  ligand heavy atoms: {len(heavy)}")
    print(f"  PHE ring face     : {float(np.dot(c_phe - centroid, normal)):+.2f} A")

    waters = [a for a in atoms if a["resn"] in ("SOL", "HOH") and
              a["name"] in ("OW", "O")]
    best_w, best_perp, best_lat = None, None, None
    for w in waters:
        v = w["xyz"] - centroid
        perp = float(np.dot(v, normal))
        lat = float(np.sqrt(max(float(np.linalg.norm(v)) ** 2 - perp ** 2, 0)))
        if 2.0 < perp < 4.5 and lat < 2.5:
            if best_w is None or lat < best_lat:
                best_w, best_perp, best_lat = w, perp, lat

    if best_w is None:
        print("  PEROXO HOLE: EMPTY after EM")
        raise SystemExit(
            "W1 is no longer in the peroxo hole after energy minimisation. "
            "The starting state does not survive its own minimisation, so a "
            "production run would measure the build, not the physics."
        )

    thr = [a for a in atoms if a["resn"] == "THR" and a["name"] == "OG1"]
    asn = [a for a in atoms if a["resn"] == "ASN" and a["name"] == "ND2"]
    d_thr = min((float(np.linalg.norm(best_w["xyz"] - t["xyz"])) for t in thr),
                default=float("nan"))
    d_asn = min((float(np.linalg.norm(best_w["xyz"] - n["xyz"])) for n in asn),
                default=float("nan"))
    print(f"  PEROXO HOLE: occupied by SOL{best_w['resid']}")
    print(f"    perpendicular = {best_perp:+.2f} A   (crystal W1 in 7A0L: +3.37)")
    print(f"    lateral       = {best_lat:.2f} A   (crystal W1 in 7A0L:  0.42)")
    print(f"    nearest THR.OG1 = {d_thr:.2f} A     (7A0L: 2.82)")
    print(f"    nearest ASN.ND2 = {d_asn:.2f} A     (7A0L: 3.01)")
    print("  W1 RETAINED through energy minimisation.")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "em.gro")
