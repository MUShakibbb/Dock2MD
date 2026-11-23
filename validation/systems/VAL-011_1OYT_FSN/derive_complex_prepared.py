"""Derive VAL-011's `complex_prepared.pdb` from `complex_generic.pdb` (DD-154 route 1).

The 1OYT deposit has two holes (see DD-154): the side chain of ARG H 75 was not modelled
(REMARK 470) and residues H 147A-147G were not located (REMARK 465). Dock2MD refuses both,
and does not build atoms (DN-001). This script is the external preparation step that DD-154's
resolution records as a provenance-labelled input:

  * ARG H 75: the six missing side-chain atoms (CG CD NE CZ NH1 NH2) are placed by PDBFixer
    from its residue template on the deposited backbone and spliced into a copy of
    `complex_generic.pdb`. They carry occupancy 1.00 and B-factor 0.00; 0.00 marks "modelled,
    not observed" (no deposited atom has it).
  * H 147A-147G: NOT modelled. The chain is cut with a `TER` record after THR H 147, so GROMACS
    sees two fragments and no peptide bond is written across the 7 A gap. The new ends are
    charged (THR 147 gets a terminal oxygen, GLY 150 an N-terminal NH3+); this is the TER route
    DD-316 describes.

Every other line of `complex_generic.pdb` is byte-identical: the output is the input plus exactly
seven lines (six ATOM, one TER). The new serials continue after the highest serial in the file,
so they are unique and no existing serial changes.

Usage (from anywhere):
    python derive_complex_prepared.py [--out PATH]
Writes `inputs/complex_prepared.pdb` next to this script by default and prints a JSON report
(PDBFixer/OpenMM versions, hashes, every check). Exits non-zero if any check fails.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
SOURCE = HERE / "inputs" / "complex_generic.pdb"
EXPECTED_SOURCE_SHA256 = "27b39407b774436cfa86a883c73870a1b6c02a49a1c4f117ce4ad2c4f3187d6b"

TARGET_CHAIN, TARGET_RESSEQ, TARGET_RESNAME = "H", 75, "ARG"
EXPECTED_MISSING = ["CD", "CG", "CZ", "NE", "NH1", "NH2"]  # REMARK 470 of the 1OYT deposit
SPLICE_AFTER_ATOM = "CB"      # the six atoms follow ARG H 75 CB in file order
CUT_AFTER = ("H", 147, "THR")  # TER after the last atom of this residue
GAP_NEXT = ("H", 150, "GLY")
NEW_ATOM_ORDER = ["CG", "CD", "NE", "CZ", "NH1", "NH2"]
# Standard heavy-atom bond lengths (Angstrom) for the ARG side chain, with a generous tolerance:
# PDBFixer places atoms from a template, not from a refined geometry.
BOND_REFERENCE = {("CB", "CG"): 1.52, ("CG", "CD"): 1.52, ("CD", "NE"): 1.46,
                  ("NE", "CZ"): 1.33, ("CZ", "NH1"): 1.33, ("CZ", "NH2"): 1.33}
BOND_TOLERANCE = 0.25


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _xyz(line: str) -> tuple[float, float, float]:
    return float(line[30:38]), float(line[38:46]), float(line[46:54])


def _is_residue(line: str, chain: str, resseq: int, resname: str) -> bool:
    return (line.startswith("ATOM") and line[21] == chain and int(line[22:26]) == resseq
            and line[26] == " " and line[17:20] == resname)


def _atom_line(serial: int, name: str, xyz: tuple[float, float, float]) -> str:
    element = name[0]
    field = f" {name:<3}" if len(name) < 4 else name
    return (f"ATOM  {serial:5d} {field}{' '}{TARGET_RESNAME:>3} {TARGET_CHAIN}{TARGET_RESSEQ:4d} "
            f"  {xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}{1.0:6.2f}{0.0:6.2f}          {element:>2}  ")


def _dist(a, b) -> float:
    return math.dist(a, b)


ROTAMER_STEP_DEG = 30          # chi grid; 12**4 = 20,736 conformers
CLEARANCE_TARGET_A = 3.4       # clearance above this is not rewarded further (typical C/N contact)
OWN_BACKBONE_MIN_A = 2.9       # side-chain atoms beyond CG to this residue's own N, C, O
STAGGERED_DEG = (60.0, 180.0, 300.0)


def _rodrigues(points, origin, axis_end, angle):
    import numpy as np

    k = np.asarray(axis_end, dtype=float) - np.asarray(origin, dtype=float)
    k = k / np.linalg.norm(k)
    p = np.asarray(points, dtype=float) - origin
    c, s = np.cos(angle), np.sin(angle)
    return origin + p * c + np.cross(k, p) * s + np.outer(p @ k, k) * (1.0 - c)


def _torsion_deg(p0, p1, p2, p3) -> float:
    import numpy as np

    b0, b1, b2 = p0 - p1, p2 - p1, p3 - p2
    b1 = b1 / np.linalg.norm(b1)
    v = b0 - (b0 @ b1) * b1
    w = b2 - (b2 @ b1) * b1
    return float(np.degrees(np.arctan2(np.cross(b1, v) @ w, v @ w)))


def _stagger_penalty(chi_deg: float) -> float:
    d = chi_deg % 360.0
    return min(min(abs(d - s), 360.0 - abs(d - s)) for s in STAGGERED_DEG)


def _choose_clash_free_rotamer(lines: list[str], placed: dict) -> tuple[dict, dict]:
    """Rotate the template-placed ARG side chain about chi1..chi4 to the least crowded staggered conformer.

    Rigid rotations only: every bond length and angle PDBFixer produced is unchanged. Deterministic.
    """
    import numpy as np

    own = {ln[12:16].strip(): np.array(_xyz(ln)) for ln in lines
           if _is_residue(ln, TARGET_CHAIN, TARGET_RESSEQ, TARGET_RESNAME)}
    n_at, ca, cb = own["N"], own["CA"], own["CB"]
    own_backbone = np.array([own["N"], own["C"], own["O"]])
    others = np.array([_xyz(ln) for ln in lines
                       if ln.startswith(("ATOM", "HETATM")) and ln[76:78].strip() != "H"
                       and not _is_residue(ln, TARGET_CHAIN, TARGET_RESSEQ, TARGET_RESNAME)])
    others = others[np.linalg.norm(others - cb, axis=1) < 14.0]  # nothing farther can be touched

    base = np.array([placed[n] for n in NEW_ATOM_ORDER], dtype=float)  # CG CD NE CZ NH1 NH2

    def clearance(coords):
        d_other = float(np.linalg.norm(coords[:, None, :] - others[None, :, :], axis=2).min())
        d_own = float(np.linalg.norm(coords[1:, None, :] - own_backbone[None, :, :], axis=2).min())
        return d_other, d_own

    template_other, template_own = clearance(base)
    grid = np.deg2rad(np.arange(0, 360, ROTAMER_STEP_DEG))
    best = None
    n_total = n_pass = 0
    for a1 in grid:
        c1 = _rodrigues(base, ca, cb, a1)                                  # chi1: all six atoms
        for a2 in grid:
            c2 = c1.copy()
            c2[1:] = _rodrigues(c1[1:], cb, c1[0], a2)                      # chi2: CD..NH2
            for a3 in grid:
                c3 = c2.copy()
                c3[2:] = _rodrigues(c2[2:], c2[0], c2[1], a3)               # chi3: NE..NH2
                chi1 = _torsion_deg(n_at, ca, cb, c3[0])
                chi2 = _torsion_deg(ca, cb, c3[0], c3[1])
                chi3 = _torsion_deg(cb, c3[0], c3[1], c3[2])
                pen = _stagger_penalty(chi1) + _stagger_penalty(chi2) + _stagger_penalty(chi3)
                for a4 in grid:
                    c4 = c3.copy()
                    c4[3:] = _rodrigues(c3[3:], c3[1], c3[2], a4)           # chi4: CZ, NH1, NH2
                    n_total += 1
                    d_other, d_own = clearance(c4)
                    if d_own < OWN_BACKBONE_MIN_A:
                        continue
                    n_pass += 1
                    key = (-min(d_other, CLEARANCE_TARGET_A), pen)
                    if best is None or key < best[0]:
                        best = (key, c4.copy(), d_other, d_own, (chi1, chi2, chi3))
    if best is None:
        raise RuntimeError("no ARG H 75 conformer keeps OWN_BACKBONE_MIN_A to its own backbone")
    _, coords, d_other, d_own, chis = best
    chi4 = _torsion_deg(coords[0], coords[1], coords[2], coords[3])  # CG-CD-NE-CZ
    report = {
        "method": f"rigid chi1-chi4 scan, {ROTAMER_STEP_DEG} deg grid, {n_total} conformers, {n_pass} pass the own-backbone filter",
        "template_min_distance_to_other_residues_A": round(template_other, 2),
        "template_min_distance_to_own_backbone_A": round(template_own, 2),
        "chosen_min_distance_to_other_residues_A": round(d_other, 2),
        "chosen_min_distance_to_own_backbone_A": round(d_own, 2),
        "chosen_chi_deg": [round(c, 1) for c in (*chis, chi4)],
    }
    return {n: tuple(float(v) for v in coords[i]) for i, n in enumerate(NEW_ATOM_ORDER)}, report


def derive(out_path: Path) -> dict:
    import openmm
    import pdbfixer
    from pdbfixer import PDBFixer

    sys.path.insert(0, str(HERE.parents[2] / "src"))
    from dock2md.receptor_gaps import find_chain_gaps

    report: dict = {"pdbfixer": getattr(pdbfixer, "__version__", "unknown"), "openmm": openmm.__version__}
    checks: dict[str, bool] = {}

    source_sha = _sha256(SOURCE)
    report["source_sha256"] = source_sha
    checks["source_hash_matches_asset"] = source_sha == EXPECTED_SOURCE_SHA256
    lines = SOURCE.read_text().splitlines()

    # PDBFixer sees only the protein ATOM records: the ligand, Na and Ca are not its business and
    # an unknown ligand residue is the one thing that can make it behave unpredictably.
    protein = [ln for ln in lines if ln.startswith(("ATOM", "TER"))]
    with tempfile.TemporaryDirectory(prefix="val011-") as tmp:
        scratch = Path(tmp) / "protein.pdb"
        scratch.write_text("\n".join(protein) + "\nEND\n")
        fixer = PDBFixer(filename=str(scratch))
        fixer.findMissingResidues()
        fixer.missingResidues = {}          # the 147A-G loop is deliberately not modelled
        fixer.findNonstandardResidues()
        fixer.nonstandardResidues = []      # nothing is replaced
        fixer.findMissingAtoms()
        missing = {f"{r.chain.id}:{r.name}{r.id}{r.insertionCode.strip()}": sorted(a.name for a in atoms)
                   for r, atoms in fixer.missingAtoms.items()}
        terminals = {f"{r.chain.id}:{r.name}{r.id}{r.insertionCode.strip()}": sorted(names)
                     for r, names in fixer.missingTerminals.items()}
        report["pdbfixer_missing_atoms"] = missing
        report["pdbfixer_missing_terminals_ignored"] = terminals
        checks["only_arg_h75_side_chain_missing"] = missing == {f"H:ARG75": sorted(EXPECTED_MISSING)}
        fixer.missingTerminals = {}         # chain-end OXT atoms are not part of this repair
        fixer.addMissingAtoms()
        placed = {}
        for res in fixer.topology.residues():
            if res.chain.id == TARGET_CHAIN and res.id == str(TARGET_RESSEQ) and res.insertionCode.strip() == "":
                pos = fixer.positions
                for atom in res.atoms():
                    if atom.name in NEW_ATOM_ORDER:
                        v = pos[atom.index]
                        placed[atom.name] = (v.x * 10.0, v.y * 10.0, v.z * 10.0)  # nm -> Angstrom
    checks["all_six_atoms_placed"] = sorted(placed) == sorted(NEW_ATOM_ORDER)
    if not checks["all_six_atoms_placed"] or not checks["only_arg_h75_side_chain_missing"]:
        report["checks"] = checks
        return report

    # PDBFixer places the side chain from its residue template and does not resolve clashes. Keep its
    # bond lengths and angles, and choose the four chi torsions that clear the surroundings.
    placed, rotamer_report = _choose_clash_free_rotamer(lines, placed)
    report["rotamer_selection"] = rotamer_report

    # ---- splice -------------------------------------------------------------------------------
    serials = [int(ln[6:11]) for ln in lines if ln.startswith(("ATOM", "HETATM", "TER")) and ln[6:11].strip()]
    next_serial = max(serials) + 1
    new_atoms = [_atom_line(next_serial + i, n, placed[n]) for i, n in enumerate(NEW_ATOM_ORDER)]
    ter_serial = next_serial + len(NEW_ATOM_ORDER)

    out: list[str] = []
    spliced = cut = False
    last_cut_atom = max(i for i, ln in enumerate(lines)
                        if _is_residue(ln, CUT_AFTER[0], CUT_AFTER[1], CUT_AFTER[2]))
    for i, ln in enumerate(lines):
        out.append(ln)
        if (not spliced and _is_residue(ln, TARGET_CHAIN, TARGET_RESSEQ, TARGET_RESNAME)
                and ln[12:16].strip() == SPLICE_AFTER_ATOM):
            out.extend(new_atoms)
            spliced = True
        if i == last_cut_atom:
            out.append(f"TER   {ter_serial:5d}      {CUT_AFTER[2]:>3} {CUT_AFTER[0]}{CUT_AFTER[1]:4d}" + " " * 54)
            cut = True
    checks["spliced_after_cb"] = spliced
    checks["ter_inserted"] = cut

    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text("\n".join(out) + "\n")
    report["output"] = str(out_path)
    report["output_sha256"] = _sha256(out_path)

    # ---- checks on the product ----------------------------------------------------------------
    new_lines = out_path.read_text().splitlines()
    checks["exactly_seven_added_lines"] = len(new_lines) - len(lines) == 7
    removed_or_changed = [ln for ln in lines if ln not in new_lines]
    checks["no_source_line_changed_or_removed"] = not removed_or_changed
    added = [ln for ln in new_lines if ln not in lines]
    checks["added_lines_are_six_atoms_and_one_ter"] = (
        len(added) == 7 and sum(ln.startswith("ATOM") for ln in added) == 6 and sum(ln.startswith("TER") for ln in added) == 1)
    new_serials = [int(ln[6:11]) for ln in new_lines if ln.startswith(("ATOM", "HETATM", "TER")) and ln[6:11].strip()]
    checks["serials_unique"] = len(new_serials) == len(set(new_serials))

    res_atoms = {ln[12:16].strip(): _xyz(ln) for ln in new_lines
                 if _is_residue(ln, TARGET_CHAIN, TARGET_RESSEQ, TARGET_RESNAME)}
    bonds = {f"{a}-{b}": round(_dist(res_atoms[a], res_atoms[b]), 3) for (a, b) in BOND_REFERENCE}
    report["arg75_side_chain_bonds_A"] = bonds
    checks["arg75_bonds_within_tolerance"] = all(
        abs(bonds[f"{a}-{b}"] - ref) <= BOND_TOLERANCE for (a, b), ref in BOND_REFERENCE.items())

    others = [(ln[21], ln[22:27].strip(), ln[17:20], ln[12:16].strip(), _xyz(ln)) for ln in new_lines
              if ln.startswith(("ATOM", "HETATM")) and not _is_residue(ln, TARGET_CHAIN, TARGET_RESSEQ, TARGET_RESNAME)
              and ln[76:78].strip() != "H"]
    closest = []
    for n in NEW_ATOM_ORDER:
        d, who = min((_dist(res_atoms[n], o[4]), f"{o[2]} {o[0]}{o[1]} {o[3]}") for o in others)
        closest.append({"atom": n, "nearest_heavy_atom": who, "distance_A": round(d, 2)})
    report["new_atoms_nearest_neighbours"] = closest
    checks["no_new_atom_closer_than_2p8A_to_another_residue"] = all(c["distance_A"] >= 2.8 for c in closest)

    gaps_unsplit = find_chain_gaps(SOURCE)
    gaps_split = find_chain_gaps(out_path)
    report["chain_gaps_complex_generic"] = [f"{g.chain}: {g.from_residue} -> {g.to_residue} {g.distance_nm * 10:.2f} A" for g in gaps_unsplit]
    report["chain_gaps_complex_prepared"] = [f"{g.chain}: {g.from_residue} -> {g.to_residue}" for g in gaps_split]
    checks["unsplit_input_still_has_the_gap"] = len(gaps_unsplit) == 1
    checks["prepared_has_no_gap"] = not gaps_split

    fsn = [_xyz(ln) for ln in new_lines if ln.startswith("HETATM") and ln[17:20] == "FSN"]
    report["distance_to_nearest_FSN_atom_A"] = {
        "ARG H75 new atoms (min)": round(min(_dist(res_atoms[n], f) for n in NEW_ATOM_ORDER for f in fsn), 1),
        "THR H147 C": round(min(_dist(next(_xyz(ln) for ln in new_lines if _is_residue(ln, "H", 147, "THR") and ln[12:16].strip() == "C"), f) for f in fsn), 1),
        "GLY H150 N": round(min(_dist(next(_xyz(ln) for ln in new_lines if _is_residue(ln, "H", 150, "GLY") and ln[12:16].strip() == "N"), f) for f in fsn), 1),
    }
    report["checks"] = checks
    report["all_checks_pass"] = all(checks.values())
    return report


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--out", type=Path, default=HERE / "inputs" / "complex_prepared.pdb")
    args = parser.parse_args(argv)
    report = derive(args.out)
    print(json.dumps(report, indent=2))
    return 0 if report.get("all_checks_pass") else 1


if __name__ == "__main__":
    raise SystemExit(main())
