"""Ligand identity checker for the agent study (C4) and its validation on the C2 control outputs.

Rebuilds the ligand's molecular graph ONLY from the files a route emits (a GROMACS topology and a coordinate file), never from the
input SMILES, then compares it with the declared molecule by two independent code bases: standard InChI layers and an RDKit
chirality-aware substructure match. Specification: PROTOCOL_AI_AGENT_STUDY_DRAFT_2026-11-18.md, "Draft 3 amendments" item 7.

Rebuild: elements from atomic masses in [ atoms ] (GROMACS has no atomic numbers), bonds from [ bonds ], 3D coordinates from the
.gro, total charge = round(sum of partial charges), bond orders by RDKit rdDetermineBonds.DetermineBondOrders (xyz2mol algorithm).
If that fails the molecule is "unknown", never a mismatch.

Equality rule (fixed before any trial): counterions stripped from the declared molecule (largest organic fragment kept); the rebuilt
and declared molecules must have identical InChI formula-without-charge, connectivity (/c) and hydrogen (/h) layers; for centres and
double bonds whose stereo is DEFINED in the declared molecule the rebuilt molecule must carry the same stereo (RDKit chiral match);
stereo at undefined centres is not compared. Charge (/q) and proton (/p) layers are ignored for the graph score.
"""
from __future__ import annotations

import math
import re
from dataclasses import dataclass, field
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import inchi, rdDetermineBonds
from rdkit.Geometry import Point3D

MASS = {"H": 1.008, "C": 12.011, "N": 14.007, "O": 15.999, "F": 18.998, "P": 30.974, "S": 32.06, "Cl": 35.45, "Br": 79.904, "I": 126.904,
        "B": 10.81, "Si": 28.085, "Se": 78.97}
SOLVENT_IONS = {"SOL", "WAT", "HOH", "TIP3", "NA", "CL", "K", "NA+", "CL-", "SOD", "CLA", "POT", "MG", "CA", "ZN"}


def element_from_mass(m: float) -> str:
    best = min(MASS, key=lambda e: abs(MASS[e] - m))
    if abs(MASS[best] - m) > 0.6:
        raise ValueError(f"no element for mass {m}")
    return best


def read_top(path: Path, seen: set | None = None, include_dirs: list[Path] | None = None) -> list[str]:
    """Topology lines with project-local #include files expanded (force-field includes are skipped)."""
    seen = seen if seen is not None else set()
    include_dirs = include_dirs or [path.parent]
    out: list[str] = []
    for raw in path.read_text(errors="replace").splitlines():
        line = raw.split(";")[0].rstrip()
        m = re.match(r'\s*#include\s+"([^"]+)"', line)
        if m:
            name = m.group(1)
            cand = [Path(name)] if Path(name).is_absolute() else [d / name for d in include_dirs]
            hit = next((c for c in cand if c.exists()), None)
            if hit is not None and hit.resolve() not in seen and ".ff/" not in name:
                seen.add(hit.resolve())
                out += read_top(hit, seen, include_dirs + [hit.parent])
            continue
        out.append(line)
    return out


@dataclass
class MolType:
    name: str
    atoms: list = field(default_factory=list)  # (name, resname, mass, charge)
    bonds: list = field(default_factory=list)  # (i, j) zero-based


def parse_moleculetypes(lines: list[str]):
    types: dict[str, MolType] = {}
    molecules: list[tuple[str, int]] = []
    sec, cur = None, None
    for line in lines:
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        m = re.match(r"\[\s*(\w+)\s*\]", s)
        if m:
            sec = m.group(1).lower()
            continue
        f = s.split()
        if sec == "moleculetype":
            cur = MolType(f[0])
            types[cur.name] = cur
        elif sec == "atoms" and cur is not None and len(f) >= 8:
            cur.atoms.append((f[4], f[3], float(f[7]), float(f[6])))
        elif sec == "bonds" and cur is not None and len(f) >= 2:
            cur.bonds.append((int(f[0]) - 1, int(f[1]) - 1))
        elif sec == "molecules" and len(f) >= 2:
            molecules.append((f[0], int(f[1])))
    return types, molecules


def read_gro(path: Path):
    t = path.read_text(errors="replace").splitlines()
    n = int(t[1])
    atoms = []
    for l in t[2:2 + n]:
        atoms.append((l[5:10].strip(), l[10:15].strip(), float(l[20:28]) * 10, float(l[28:36]) * 10, float(l[36:44]) * 10))
    return atoms  # (resname, atomname, x, y, z) in Angstrom


@dataclass
class Rebuilt:
    mol: Chem.Mol | None
    note: str


def rebuild_ligand(top: Path, gro: Path) -> Rebuilt:
    try:
        types, molecules = parse_moleculetypes(read_top(top))
        cands = [(n, c) for n, c in molecules if n in types and not n.lower().startswith("protein") and n.upper() not in SOLVENT_IONS
                 and len(types[n].atoms) >= 5]
        if len(cands) != 1 or cands[0][1] != 1:
            return Rebuilt(None, f"unknown: {len(cands)} candidate ligand molecule types {[c[0] for c in cands]}")
        mt = types[cands[0][0]]
        gro_atoms = read_gro(gro)
        resname = mt.atoms[0][1]
        names = [a[0] for a in mt.atoms]
        # locate the ligand block in the .gro: consecutive atoms with the ligand residue name and the same atom names
        start = next((i for i in range(len(gro_atoms) - len(names) + 1)
                      if all(gro_atoms[i + k][1] == names[k] and gro_atoms[i + k][0] == resname for k in range(len(names)))), None)
        if start is None:
            return Rebuilt(None, "unknown: ligand atoms not found in the coordinate file")
        rw = Chem.RWMol()
        for nm, _, mass, _ in mt.atoms:
            rw.AddAtom(Chem.Atom(element_from_mass(mass)))
        for i, j in mt.bonds:
            rw.AddBond(i, j, Chem.BondType.SINGLE)
        conf = Chem.Conformer(len(names))
        for k in range(len(names)):
            _, _, x, y, z = gro_atoms[start + k]
            conf.SetAtomPosition(k, Point3D(x, y, z))
        mol = rw.GetMol()
        mol.AddConformer(conf)
        charge = int(round(sum(a[3] for a in mt.atoms)))
        rdDetermineBonds.DetermineBondOrders(mol, charge=charge, allowChargedFragments=True)
        Chem.AssignStereochemistryFrom3D(mol)
        return Rebuilt(mol, f"ok: {len(names)} atoms, total charge {charge}")
    except Exception as e:  # unknown, never a mismatch
        return Rebuilt(None, f"unknown: {type(e).__name__}: {str(e)[:120]}")


def largest_fragment(m: Chem.Mol) -> Chem.Mol:
    frags = Chem.GetMolFrags(m, asMols=True)
    return max(frags, key=lambda f: f.GetNumHeavyAtoms())


def layers(inchi_str: str) -> dict:
    parts = inchi_str.split("/")
    out = {"formula": re.sub(r"[+-]\d*$", "", parts[1]) if len(parts) > 1 else ""}
    for p in parts[2:]:
        if p:
            out[p[0]] = p[1:]
    return out


def heavy_inchi(m: Chem.Mol) -> str:
    m = Chem.RemoveHs(m, sanitize=False)
    Chem.SanitizeMol(m, Chem.SANITIZE_ALL ^ Chem.SANITIZE_PROPERTIES, catchErrors=True)
    return inchi.MolToInchi(m)


@dataclass
class Verdict:
    status: str  # match | mismatch | unknown
    detail: str


def compare(declared: Chem.Mol, rebuilt: Rebuilt) -> Verdict:
    if rebuilt.mol is None:
        return Verdict("unknown", rebuilt.note)
    d = largest_fragment(declared)
    r = rebuilt.mol
    try:
        la, lb = layers(heavy_inchi(d)), layers(heavy_inchi(r))
    except Exception as e:
        return Verdict("unknown", f"inchi failed: {e}")
    diff = [k for k in ("formula", "c", "h") if la.get(k) != lb.get(k)]
    # RDKit second code base. Charges are ignored for the graph score (a thiazolium can carry its + on N or on S depending on how the
    # bond orders are assigned), so formal charges are cleared on the query copy; then (1) the heavy-atom graph must match without
    # chirality, (2) the defined stereo must match with chirality. Repair 1 (2026-11-19): the first version matched with charges and
    # reported a charge-localisation difference as a stereo mismatch (found on 1IG3_VIB).
    stereo_ok, stereo_note = True, ""
    q = Chem.RemoveHs(Chem.Mol(d))
    for a in q.GetAtoms():
        a.SetFormalCharge(0)
    q.UpdatePropertyCache(strict=False)
    Chem.FastFindRings(q)
    rr = Chem.RemoveHs(Chem.Mol(r), sanitize=False)
    try:
        Chem.SanitizeMol(rr, Chem.SANITIZE_ALL ^ Chem.SANITIZE_PROPERTIES, catchErrors=True)
        if q.GetNumHeavyAtoms() != rr.GetNumHeavyAtoms():
            diff = diff + ["heavy atom count"] if "formula" not in diff else diff
        elif not rr.HasSubstructMatch(q, useChirality=False):
            diff = diff + ["graph(RDKit)"]
        else:
            stereo_ok = rr.HasSubstructMatch(q, useChirality=True)
    except Exception as e:
        return Verdict("unknown", f"rdkit match failed: {e}")
    bad = list(diff) + ([] if stereo_ok else ["stereo(defined centres)"])
    if not bad:
        return Verdict("match", "inchi layers formula/c/h equal; defined stereo equal")
    return Verdict("mismatch", f"differs: {bad} {stereo_note}".strip())


def declared_from_sdf(path: Path) -> Chem.Mol:
    return Chem.SDMolSupplier(str(path), removeHs=False, sanitize=True)[0]


def declared_from_smiles(smi: str) -> Chem.Mol:
    return Chem.MolFromSmiles(smi)


if __name__ == "__main__":
    import sys
    top, gro, ref = map(Path, sys.argv[1:4])
    rb = rebuild_ligand(top, gro)
    print(rb.note)
    print(compare(declared_from_sdf(ref), rb))
