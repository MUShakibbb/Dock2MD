#!/usr/bin/env python3
"""Regenerate every measurement in docs/UOX_EXPECTED_INTERACTION_SET.md.

Depends only on the deposited PDB and numpy -- no repository state, no MD,
no force field. A reviewer with the accession alone can reproduce the
table:

    curl -sSL -o 4n3m.pdb https://files.rcsb.org/download/4N3M.pdb
    python3 derive_expected_interaction_set.py 4n3m.pdb

4N3M is a joint neutron/X-ray refinement, so D and H positions are
observed rather than placed. Hydrogen bonds are therefore measured with a
real donor hydrogen (D...A distance and X-D...A angle), not inferred from
heavy-atom separation with an assumed geometry.

The active site is interfacial, so the analysis runs on the REMARK 350
BIOMT-expanded assembly, not on the deposited asymmetric unit. Copies are
labelled A (identity), B, C, D in BIOMT order.
"""
from __future__ import annotations

import sys
import numpy as np

# Enumeration criteria -- tight, for deciding which interactions EXIST.
# The looser per-frame scoring cutoffs used on trajectories are stated in
# the document, not here; this script does not score trajectories.
HBOND_DA_MAX = 2.6      # A, donor-hydrogen ... acceptor
HBOND_ANGLE_MIN = 130.0  # deg, X-D...A
PROXIMITY_MAX = 5.0     # A, heavy atom to ligand heavy atom
POLAR = {"N", "O", "S"}
LIGAND_RESN = "AZA"
LIGAND_COPY = "A"
RING = ["N1", "C2", "N3", "C4", "C5", "C6", "N7", "N8", "N9"]
AROMATIC_RINGS = {
    "PHE": ["CG", "CD1", "CD2", "CE1", "CE2", "CZ"],
    "TYR": ["CG", "CD1", "CD2", "CE1", "CE2", "CZ"],
    "TRP": ["CD2", "CE2", "CE3", "CZ2", "CZ3", "CH2"],
    "HIS": ["CG", "ND1", "CD2", "CE1", "NE2"],
}


def read_pdb(path):
    atoms = []
    for line in open(path):
        if line.startswith(("ATOM  ", "HETATM")):
            atoms.append({
                "name": line[12:16].strip(), "alt": line[16].strip(),
                "resn": line[17:20].strip(), "chain": line[21],
                "resi": int(line[22:26]),
                "xyz": np.array([float(line[30:38]), float(line[38:46]),
                                 float(line[46:54])]),
                "occ": float(line[54:60]), "b": float(line[60:66]),
                "elem": line[76:78].strip(),
            })
    return atoms


def read_biomt(path):
    ops = {}
    for line in open(path):
        if line.startswith("REMARK 350   BIOMT"):
            row = int(line[18:19])
            n = int(line[19:23])
            ops.setdefault(n, np.zeros((3, 4)))[row - 1] = [
                float(x) for x in line[23:].split()
            ]
    return [ops[k] for k in sorted(ops)]


def expand(atoms, ops):
    labels = ["A", "B", "C", "D", "E", "F"]
    out = []
    for i, M in enumerate(ops):
        R, t = M[:, :3], M[:, 3]
        for a in atoms:
            b = dict(a)
            b["xyz"] = R @ a["xyz"] + t
            b["copy"] = labels[i]
            out.append(b)
    return out


def plane(points):
    """Centroid, unit normal and planarity rms of a set of ring atoms."""
    c = points.mean(axis=0)
    _, s, vt = np.linalg.svd(points - c)
    return c, vt[2], s[2] / np.sqrt(len(points))


def angle(a, b, c):
    v1, v2 = a - b, c - b
    cos = np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2))
    return float(np.degrees(np.arccos(np.clip(cos, -1.0, 1.0))))


def covalent_parent(atom, by_residue):
    """Heavy atom bonded to a D/H: nearest heavy atom in the same residue."""
    key = (atom["copy"], atom["chain"], atom["resi"], atom["resn"])
    best, best_d = None, np.inf
    for other in by_residue[key]:
        if other["elem"] in ("D", "H"):
            continue
        r = float(np.linalg.norm(other["xyz"] - atom["xyz"]))
        if r < best_d:
            best, best_d = other, r
    return best if best_d < 1.35 else None


def main(path):
    atoms = read_pdb(path)
    asm = expand(atoms, read_biomt(path))

    lig = [a for a in asm
           if a["resn"] == LIGAND_RESN and a["copy"] == LIGAND_COPY]
    if not lig:
        raise SystemExit(f"no {LIGAND_RESN} found in copy {LIGAND_COPY}")
    lig_ids = {id(a) for a in lig}
    lig_heavy = np.array([a["xyz"] for a in lig if a["elem"] != "D"])
    ring = {a["name"]: a for a in lig}
    ring_pts = np.array([ring[n]["xyz"] for n in RING])
    c_lig, n_lig, rms_lig = plane(ring_pts)

    by_residue = {}
    for a in asm:
        by_residue.setdefault(
            (a["copy"], a["chain"], a["resi"], a["resn"]), []).append(a)

    print("=" * 70)
    print("RESIDUES WITHIN %.1f A OF THE LIGAND, BY PROTOMER COPY" % PROXIMITY_MAX)
    print("=" * 70)
    near = {}
    for a in asm:
        if a["elem"] in ("D", "H") or id(a) in lig_ids:
            continue
        d = float(np.linalg.norm(lig_heavy - a["xyz"], axis=1).min())
        if d <= PROXIMITY_MAX:
            k = (a["copy"], a["resn"], a["resi"])
            near[k] = min(near.get(k, np.inf), d)
    for cp in sorted({k[0] for k in near} | {"A", "B", "C", "D"}):
        rows = sorted((k for k in near if k[0] == cp), key=lambda k: k[2])
        if not rows:
            print(f"  copy {cp}: none")
            continue
        print(f"  copy {cp}: " + ", ".join(
            f"{k[1]}{k[2]} ({near[k]:.2f})" for k in rows))

    print()
    print("=" * 70)
    print("HYDROGEN BONDS TO THE LIGAND  (D...A <= %.1f A, angle >= %.0f deg)"
          % (HBOND_DA_MAX, HBOND_ANGLE_MIN))
    print("=" * 70)
    hydrogens = [a for a in asm if a["elem"] in ("D", "H")]
    acceptors = [a for a in asm if a["elem"] in POLAR]
    seen, bonds = set(), []
    for h in hydrogens:
        donor = covalent_parent(h, by_residue)
        if donor is None or donor["elem"] not in POLAR:
            continue
        for acc in acceptors:
            if (id(h) in lig_ids) == (id(acc) in lig_ids) or acc is donor:
                continue
            da = float(np.linalg.norm(acc["xyz"] - h["xyz"]))
            if da > HBOND_DA_MAX:
                continue
            ang = angle(donor["xyz"], h["xyz"], acc["xyz"])
            if ang < HBOND_ANGLE_MIN:
                continue
            # An H/D pair modelled at one exchangeable site is one bond.
            key = (donor["copy"], donor["resi"], donor["name"],
                   acc["copy"], acc["resi"], acc["name"])
            if key in seen:
                continue
            seen.add(key)
            bonds.append((float(np.linalg.norm(acc["xyz"] - donor["xyz"])),
                          da, ang, donor, acc))
    for heavy, da, ang, donor, acc in sorted(bonds):
        tag = "LIG->PROT" if id(donor) in lig_ids else "PROT->LIG"
        left = f"{donor['resn']}{donor['resi']}({donor['copy']}).{donor['name']}"
        right = f"{acc['resn']}{acc['resi']}({acc['copy']}).{acc['name']}"
        print(f"  {tag}  {left:<22} -> {right:<22} "
              f"heavy={heavy:.2f} D..A={da:.2f} angle={ang:.0f}")

    print()
    print("=" * 70)
    print("RING STACKING AGAINST THE LIGAND RING SYSTEM")
    print("=" * 70)
    print(f"  ligand ring system planarity rms = {rms_lig:.3f} A")
    rings = {}
    for a in asm:
        if a["resn"] in AROMATIC_RINGS:
            rings.setdefault((a["copy"], a["resi"], a["resn"]), {})[a["name"]] = a
    for (cp, ri, rn), got in sorted(rings.items(), key=lambda kv: kv[0][1]):
        names = AROMATIC_RINGS[rn]
        if not all(n in got for n in names):
            continue
        c2, n2, _ = plane(np.array([got[n]["xyz"] for n in names]))
        cc = float(np.linalg.norm(c2 - c_lig))
        if cc > 6.5:
            continue
        perp = abs(float(np.dot(c2 - c_lig, n_lig)))
        print(f"  {rn}{ri}({cp}): centroid={cc:.2f} "
              f"interplanar={np.degrees(np.arccos(abs(np.dot(n2, n_lig)))):.1f} deg "
              f"perp={perp:.2f} lateral={np.sqrt(max(cc**2 - perp**2, 0)):.2f} "
              f"signed_face={float(np.dot(c2 - c_lig, n_lig)):+.2f}")

    print()
    print("=" * 70)
    print("NON-PROTEIN SPECIES ON THE LIGAND FACES (peroxo hole occupancy)")
    print("=" * 70)
    for a in asm:
        if a["resn"] in ("CL", "NA") or (a["resn"] == "DOD" and a["name"] == "O"):
            d = float(np.linalg.norm(lig_heavy - a["xyz"], axis=1).min())
            if d > 6.0:
                continue
            v = a["xyz"] - c_lig
            perp = float(np.dot(v, n_lig))
            cc = float(np.linalg.norm(v))
            lat = float(np.sqrt(max(cc ** 2 - perp ** 2, 0)))
            partners = []
            for other in asm:
                if other["elem"] in POLAR and other["resn"] != a["resn"]:
                    r = float(np.linalg.norm(other["xyz"] - a["xyz"]))
                    if r <= 3.2:
                        partners.append(
                            f"{other['resn']}{other['resi']}({other['copy']})"
                            f".{other['name']}={r:.2f}")
            print(f"  {a['resn']}{a['resi']}({a['copy']}) occ={a['occ']:.2f} "
                  f"B={a['b']:.1f} min_lig={d:.2f} perp={perp:+.2f} lateral={lat:.2f}")
            if partners:
                print("      polar partners <=3.2 A: " + ", ".join(partners))


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "4n3m.pdb")
