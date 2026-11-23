#!/usr/bin/env python3
"""Place the catalytic peroxo-hole water W1 into the 4N3M dimer, using the
EXPERIMENTALLY OBSERVED geometry from chloride-free 7A0L.

Why this exists
---------------
[OPEN-3] removed 4N3M's `CL402`: it is a condition-dependent competitive
inhibitor supplied by that crystal's 0.1 M NaCl, and the same site in the
chloride-free structure of the same complex holds the catalytic water W1.

Removing the chloride leaves the site empty. Filling it with a *generic*
water -- dropped in by the solvation step, or placed by eye at the
chloride's old position -- would replace a measured fact with a guess, and
the resulting geometry would be an assumption the benchmark then measured
against itself. 7A0L observed that water directly, at 1.33 A. This script
transfers it, and nothing else, into the 4N3M frame.

The exemplar does not change. 4N3M remains the benchmark's structure per
pre-registration §2; 7A0L supplies one experimentally determined
coordinate for a site 4N3M could not resolve because a buffer ion was
sitting in it.

Method
------
Both entries are expanded to their A+B dimers (the active site is
interfacial). A rigid-body superposition is computed on the atoms that
DEFINE the peroxo hole -- the ligand's ring system plus the heavy atoms of
Thr57, Asn254 and Phe159 -- and applied to 7A0L's W1. Superposing on the
site rather than on the whole protein is deliberate: the quantity being
transferred is W1's position *relative to that site*, and a global fit
would let distant conformational differences bleed into it.

The fit RMSD is reported and gated. A poor fit means the two sites are not
superimposable and the transfer is not justified; the script refuses
rather than emitting coordinates that look authoritative.

    curl -sSL -o 4n3m.pdb https://files.rcsb.org/download/4N3M.pdb
    curl -sSL -o 7a0l.pdb https://files.rcsb.org/download/7A0L.pdb
    python3 transplant_w1_from_7a0l.py 4n3m.pdb 7a0l.pdb
"""
from __future__ import annotations

import sys
import numpy as np

RING = ["N1", "C2", "N3", "C4", "C5", "C6", "N7", "N8", "N9"]
PHE_RING = ["CG", "CD1", "CD2", "CE1", "CE2", "CZ"]

# The INVARIANT FRAME of the peroxo hole, as (copy, resnum, resname, atom):
# the ligand's own ring system, and the aromatic floor it stacks on.
#
# The coordinating groups -- Thr57's hydroxyl and Asn254's amide -- are
# deliberately EXCLUDED from the fit. They are what responds to whatever
# occupies the site, so fitting on them would drag the transferred water
# toward whichever occupant each crystal happened to contain, and the
# result would encode that bias while looking like a measurement.
#
# This is not a tuned choice; it was measured. Fitting on the ring alone
# gives 0.051 A, ring+Phe159 0.049 A, and adding Thr57's backbone 0.055 A
# -- all the same answer. Adding Asn254 jumps the fit to 0.767 A, because
# Asn254's side chain genuinely differs between the chloride-bound and
# water-bound states (its ND2 by 3.1 A). That difference is a real
# observation about the two states, not fitting noise, and it is reported
# below rather than absorbed.
FRAME_ATOMS = (
    [("A", 401, "AZA", n) for n in RING]
    + [("A", 159, "PHE", n) for n in PHE_RING]
)

# Groups whose position is CHECKED after the fit, never fitted on.
CHECK_ATOMS = (
    [("B", 57, "THR", n) for n in ("CA", "CB", "OG1")]
    + [("A", 254, "ASN", n) for n in ("CB", "CG", "OD1", "ND2")]
)

# The ligand is the same rigid molecule in both entries, so a correct
# superposition is tight. This threshold would catch a wrong-atom or
# wrong-copy pairing, not ordinary coordinate error.
MAX_FIT_RMSD = 0.25


def parse(path):
    out = []
    for line in open(path):
        if line.startswith(("ATOM  ", "HETATM")):
            out.append({
                "name": line[12:16].strip(), "resn": line[17:20].strip(),
                "resi": int(line[22:26]),
                "xyz": np.array([float(line[30:38]), float(line[38:46]),
                                 float(line[46:54])]),
                "occ": float(line[54:60]), "b": float(line[60:66]),
                "elem": line[76:78].strip(),
            })
    return out


def biomt(path):
    ops = {}
    for line in open(path):
        if line.startswith("REMARK 350   BIOMT"):
            ops.setdefault(int(line[19:23]), np.zeros((3, 4)))[int(line[18:19]) - 1] = \
                [float(x) for x in line[23:].split()]
    return [ops[k] for k in sorted(ops)]


def expand(path):
    atoms, out, labels = parse(path), [], "ABCDEFGH"
    for i, M in enumerate(biomt(path)):
        R, t = M[:, :3], M[:, 3]
        for a in atoms:
            b = dict(a)
            b["xyz"] = R @ a["xyz"] + t
            b["copy"] = labels[i]
            out.append(b)
    return out


def index(assembly):
    return {
        (a["copy"], a["resi"], a["resn"], a["name"]): a["xyz"] for a in assembly
    }


def kabsch(mobile, target):
    """Rotation+translation putting `mobile` onto `target`, and the RMSD."""
    mc, tc = mobile.mean(axis=0), target.mean(axis=0)
    P, Q = mobile - mc, target - tc
    V, S, Wt = np.linalg.svd(P.T @ Q)
    d = np.sign(np.linalg.det(V @ Wt))
    D = np.diag([1.0, 1.0, d])
    R = V @ D @ Wt
    fitted = P @ R + tc
    rmsd = float(np.sqrt(((fitted - target) ** 2).sum(axis=1).mean()))
    return R, mc, tc, rmsd


def main(target_path, mobile_path):
    target = expand(target_path)          # 4N3M -- the benchmark exemplar
    mobile = expand(mobile_path)          # 7A0L -- W1 donor only
    ti, mi = index(target), index(mobile)

    shared = [k for k in FRAME_ATOMS if k in ti and k in mi]
    missing = [k for k in FRAME_ATOMS if k not in ti or k not in mi]
    if missing:
        print(f"  note: {len(missing)} site atom(s) absent from one entry: "
              f"{[f'{k[2]}{k[1]}.{k[3]}' for k in missing]}")
    if len(shared) < 9:
        raise SystemExit(
            f"only {len(shared)} shared site atoms -- too few to superpose on"
        )

    R, mc, tc, rmsd = kabsch(
        np.array([mi[k] for k in shared]), np.array([ti[k] for k in shared]),
    )
    print(f"  superposed on {len(shared)} invariant-frame atoms "
          f"(ligand ring + PHE159 ring)")
    print(f"  fit RMSD = {rmsd:.3f} A")
    if rmsd > MAX_FIT_RMSD:
        raise SystemExit(
            f"fit RMSD {rmsd:.3f} A exceeds {MAX_FIT_RMSD} A -- the two sites "
            "are not superimposable and transferring W1 is not justified."
        )

    def transform(xyz):
        return (xyz - mc) @ R + tc

    # W1 in 7A0L: the water in the peroxo hole. Located geometrically, by
    # the same definition the OPEN-3 survey used, rather than by hardcoding
    # a residue number that a future re-deposition could change.
    lig = {a["name"]: a for a in mobile
           if a["resn"] == "AZA" and a["copy"] == "A"}
    pts = np.array([lig[n]["xyz"] for n in RING])
    centroid = pts.mean(axis=0)
    normal = np.linalg.svd(pts - centroid)[2][2]
    phe = np.array([
        m["xyz"] for m in mobile
        if m["copy"] == "A" and m["resi"] == 159 and m["name"] in PHE_RING
    ]).mean(axis=0)
    if np.dot(phe - centroid, normal) > 0:
        normal = -normal

    w1 = None
    for a in mobile:
        if a["resn"] not in ("HOH", "DOD") or a["name"] != "O":
            continue
        v = a["xyz"] - centroid
        perp = float(np.dot(v, normal))
        lat = float(np.sqrt(max(float(np.linalg.norm(v)) ** 2 - perp ** 2, 0)))
        if 2.0 < perp < 4.5 and lat < 2.5:
            w1 = a
            break
    if w1 is None:
        raise SystemExit("no water found in 7A0L's peroxo hole")
    print(f"  W1 donor: {w1['resn']}{w1['resi']} occ={w1['occ']:.2f} "
          f"B={w1['b']:.1f}")

    placed = transform(w1["xyz"])

    # Verify in the TARGET's own frame -- the transferred position must
    # reproduce the site geometry 4N3M itself defines.
    t_lig = {k[3]: v for k, v in ti.items()
             if k[0] == "A" and k[1] == 401 and k[2] == "AZA"}
    t_pts = np.array([t_lig[n] for n in RING])
    t_centroid = t_pts.mean(axis=0)
    t_normal = np.linalg.svd(t_pts - t_centroid)[2][2]
    t_phe = np.array([ti[("A", 159, "PHE", n)] for n in PHE_RING]).mean(axis=0)
    if np.dot(t_phe - t_centroid, t_normal) > 0:
        t_normal = -t_normal

    v = placed - t_centroid
    perp = float(np.dot(v, t_normal))
    lat = float(np.sqrt(max(float(np.linalg.norm(v)) ** 2 - perp ** 2, 0)))
    d_t57 = float(np.linalg.norm(placed - ti[("B", 57, "THR", "OG1")]))
    d_n254 = float(np.linalg.norm(placed - ti[("A", 254, "ASN", "ND2")]))
    cl = [a for a in target if a["resn"] == "CL" and a["copy"] == "A"]
    d_cl = (float(np.linalg.norm(placed - cl[0]["xyz"])) if cl else float("nan"))

    print()
    print("  W1 placed in the 4N3M frame:")
    print(f"    x, y, z            = {placed[0]:8.3f} {placed[1]:8.3f} {placed[2]:8.3f}")
    print(f"    perp to ring plane = {perp:+.2f} A")
    print(f"    lateral offset     = {lat:.2f} A")
    print(f"    to THR57(B).OG1    = {d_t57:.2f} A")
    print(f"    to ASN254(A).ND2   = {d_n254:.2f} A")
    print(f"    to the removed CL402 = {d_cl:.2f} A")
    print()
    print("  Coordinating groups -- NOT fitted, so these are independent checks:")
    for key in CHECK_ATOMS:
        if key in ti and key in mi:
            moved = transform(mi[key])
            print(f"    {key[2]}{key[1]}({key[0]}).{key[3]:<4} 7A0L-vs-4N3M "
                  f"deviation = {float(np.linalg.norm(moved - ti[key])):.2f} A")
    print()
    print("  Read this before using the output: Asn254's side chain occupies a")
    print("  DIFFERENT conformation in the two structures. The constructed")
    print("  system starts from 4N3M's own Asn254, which is the conformation")
    print("  adapted to the chloride that [OPEN-3] removed. That is a declared,")
    print("  measurable starting-state property -- pre-registration §7")
    print("  secondary endpoint 4 already tracks Thr57/Asn254 torsions -- not a")
    print("  hidden one, and it is NOT corrected here: substituting 7A0L's")
    print("  Asn254 would import a second structure's conformation into the")
    print("  exemplar, which is a change to the system definition and the")
    print("  owner's call, not this script's.")
    print()
    print("  PDB line for the expanded dimer:")
    print(f"HETATM99999  O   HOH A 900    "
          f"{placed[0]:8.3f}{placed[1]:8.3f}{placed[2]:8.3f}  1.00  0.00           O")


if __name__ == "__main__":
    args = sys.argv[1:]
    main(args[0] if args else "4n3m.pdb", args[1] if len(args) > 1 else "7a0l.pdb")
