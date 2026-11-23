#!/usr/bin/env python3
"""Regenerate the peroxo-hole survey in docs/UOX_OPEN3_CHLORIDE_RESOLUTION.md.

Answers one question with one geometric definition applied to every entry:
what sits in urate oxidase's peroxo hole -- the O2-binding site above the
ligand ring, on the face OPPOSITE Phe159, coordinated by Thr57 from the
neighbouring protomer and Asn254 from this one?

Depends only on the deposited PDBs and numpy:

    curl -sSL -o 4n3m.pdb https://files.rcsb.org/download/4N3M.pdb
    curl -sSL -o 7a0l.pdb https://files.rcsb.org/download/7A0L.pdb
    python3 survey_peroxo_hole_occupancy.py 4n3m.pdb 7a0l.pdb

The point of applying ONE definition to both entries is that the answer
cannot be an artefact of how each was looked at. 4N3M and 7A0L are the
same enzyme with the same ligand in the same protonation state; if the
occupant differs, the difference is real.
"""
from __future__ import annotations

import sys
import numpy as np

RING = ["N1", "C2", "N3", "C4", "C5", "C6", "N7", "N8", "N9"]
PHE_RING = ["CG", "CD1", "CD2", "CE1", "CE2", "CZ"]

# The peroxo hole, geometrically: on the far face from Phe159, roughly
# over the ring centroid. Deliberately generous in depth and tight
# laterally -- the site is defined by sitting ON the ring, not by being
# near the ligand.
PERP_MIN, PERP_MAX, LATERAL_MAX = 2.0, 4.5, 2.5


def parse(path):
    out = []
    for line in open(path):
        if line.startswith(("ATOM  ", "HETATM")):
            out.append({
                "name": line[12:16].strip(), "resn": line[17:20].strip(),
                "chain": line[21], "resi": int(line[22:26]),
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
    """The active site is interfacial, so survey the assembly."""
    atoms, out, labels = parse(path), [], "ABCDEFGH"
    ops = biomt(path)
    if not ops:
        for a in atoms:
            a["copy"] = "A"
        return atoms
    for i, M in enumerate(ops):
        R, t = M[:, :3], M[:, 3]
        for a in atoms:
            b = dict(a)
            b["xyz"] = R @ a["xyz"] + t
            b["copy"] = labels[i]
            out.append(b)
    return out


def conditions(path):
    lines, grab = [], False
    for line in open(path):
        if line.startswith("REMARK 280 CRYSTALLIZATION CONDITIONS"):
            grab = True
        elif grab and not line.startswith("REMARK 280"):
            break
        if grab:
            lines.append(line[11:].rstrip())
    return " ".join(lines).replace("CRYSTALLIZATION CONDITIONS:", "").strip()


def resolution(path):
    for line in open(path):
        if line.startswith("REMARK   2 RESOLUTION"):
            return line[22:].strip()
    return "?"


def survey(path):
    print("=" * 74)
    print(f"{path}")
    print(f"  resolution     : {resolution(path)}")
    print(f"  crystallisation: {conditions(path) or '(not stated)'}")

    asm = expand(path)
    lig = [a for a in asm if a["resn"] == "AZA" and a["copy"] == "A"]
    if not lig:
        print("  no AZA ligand in copy A")
        return
    ring = {a["name"]: a for a in lig}
    if any(n not in ring for n in RING):
        print("  incomplete ring system")
        return

    deuteriums = sorted(a["name"] for a in lig if a["elem"] in ("D", "H"))
    print(f"  ligand H/D     : {deuteriums or 'none'}")

    points = np.array([ring[n]["xyz"] for n in RING])
    centroid = points.mean(axis=0)
    normal = np.linalg.svd(points - centroid)[2][2]

    # Orient so Phe159 is negative; the peroxo hole is then positive.
    phe = {a["name"]: a for a in asm
           if a["copy"] == "A" and a["resi"] == 159 and a["resn"] == "PHE"}
    if all(n in phe for n in PHE_RING):
        c_phe = np.array([phe[n]["xyz"] for n in PHE_RING]).mean(axis=0)
        if np.dot(c_phe - centroid, normal) > 0:
            normal = -normal
        print(f"  PHE159 face    : {float(np.dot(c_phe - centroid, normal)):+.2f} A")
    else:
        print("  PHE159 ring incomplete -- face orientation UNVERIFIED")

    t57 = [a for a in asm
           if a["resi"] == 57 and a["resn"] == "THR" and a["name"] == "OG1"]
    n254 = [a for a in asm if a["copy"] == "A" and a["resi"] == 254
            and a["resn"] == "ASN" and a["name"] == "ND2"]

    print("  peroxo hole    :")
    found = False
    for a in asm:
        if a["elem"] in ("H", "D") or (a["resn"] == "AZA" and a["copy"] == "A"):
            continue
        v = a["xyz"] - centroid
        perp = float(np.dot(v, normal))
        total = float(np.linalg.norm(v))
        lateral = float(np.sqrt(max(total ** 2 - perp ** 2, 0)))
        if PERP_MIN < perp < PERP_MAX and lateral < LATERAL_MAX:
            found = True
            dt = min((float(np.linalg.norm(a["xyz"] - x["xyz"])) for x in t57),
                     default=float("nan"))
            dn = min((float(np.linalg.norm(a["xyz"] - x["xyz"])) for x in n254),
                     default=float("nan"))
            print(f"      {a['resn']}{a['resi']}({a['copy']}).{a['name']:<4} "
                  f"elem={a['elem'] or '?':<2} occ={a['occ']:.2f} B={a['b']:5.1f} "
                  f"perp={perp:+.2f} lateral={lateral:.2f} "
                  f"| THR57.OG1={dt:.2f} ASN254.ND2={dn:.2f}")
    if not found:
        print("      (empty)")

    ionic = sorted({a["resn"] for a in asm if a["elem"] in ("CL", "NA", "K", "BR")})
    print(f"  ionic species  : {', '.join(ionic) or 'none'}")


if __name__ == "__main__":
    paths = sys.argv[1:] or ["4n3m.pdb", "7a0l.pdb"]
    for path in paths:
        survey(path)
