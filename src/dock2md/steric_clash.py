"""
steric_clash.py

DD-498: non-covalent ligand-protein heavy-atom steric overlap gate for MD
preparation and MD execution (`md prepare` and `md run`).

`receptor_ligand_extraction._closest_covalent_contact` (DD-432) already
refuses heavy-atom contacts within `1.15 * (r_cov_1 + r_cov_2)` (~1.8-2.0 A
for bonded C/N/O/S pairs, flagging unrecorded covalent attachments). Severe
non-covalent steric clashes at ~2.0 A (`~0.61-0.71 * sum_r_vdw`) fall outside
that covalent window and previously passed silently through both complex
extraction and separate `receptor + ligand` MD setup.

Threshold calibration (2026-11-20, 652 pose/complex checks across 5 cohorts, RDKit GetRvdw):
  * C2 X1 steric-clash fixtures (n = 26, 2.0 A minimum contact):
      26/26 below 0.75 (max vdw_ratio = 0.7073 on 1KZK_JE2 O-O 2.1926 A; 25/26 <= 0.6454)
  * C2 CONTROL native complexes (n = 26, subset of Astex):
      0/26 below 0.75 (min vdw_ratio = 0.7790 on 1V4S_MRK N-O 2.4537 A)
  * Astex Diverse Set native crystal complexes (n = 85):
      0/85 below 0.75 (min vdw_ratio = 0.7790)
  * Validation corpus complex MD inputs (VAL-002..VAL-015, n = 10):
      0/10 below 0.75 (min vdw_ratio = 0.8314 on VAL-004 FOL O-NH2 2.6188 A)
  * Reconstructed docked poses from P1+P2 hand-over benchmark (n = 505 poses across 32 systems):
      0/64 top-1 poses below 0.75 (min = 0.7791); 2/505 (0.40%) secondary poses
      below 0.75 (C--O clashes: O17--LEU725:CD1 at 2.1864 A / 0.6727 and C27--GLU640:OE1 at 2.3687 A / 0.7288).

`STERIC_CLASH_VDW_RATIO = 0.75` matches PoseBusters' published `minimum_distance`
criterion (`posebusters/config/redock.yml`: `clash_cutoff: 0.75`, Buttenschoen et al. 2024)
while sitting cleanly in the observed separation gap `[0.7073, 0.7790]`.
"""

from __future__ import annotations

import logging
import math
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Optional

from .constants import PDB_ATOM_RECORD
from .exceptions import StericClashError
from .md_receptor_extraction import ligand_selector_matches, reduce_protein_altlocs

logger = logging.getLogger(__name__)

# Calibrated against 652 structures (see module docstring) and matching
# PoseBusters' heavy-atom van der Waals overlap threshold.
STERIC_CLASH_VDW_RATIO: float = 0.75

# Any heavy-atom pair beyond 4.5 A cannot have d < 0.75 * (r_vdw_1 + r_vdw_2)
# for organic/protein elements; prefiltering axis-aligned deltas keeps checks O(N).
_BOX_PREFILTER_ANGSTROM: float = 4.5

VALID_STERIC_CLASH_POLICIES: tuple[str, ...] = ("refuse", "acknowledge")


@dataclass(frozen=True, slots=True)
class StericClash:
    """One heavy-atom ligand-protein contact below `STERIC_CLASH_VDW_RATIO`."""

    ligand_atom: str
    protein_atom: str
    distance_angstrom: float
    vdw_sum_angstrom: float
    vdw_ratio: float

    def describe(self) -> str:
        return (
            f"{self.ligand_atom} -- {self.protein_atom} at {self.distance_angstrom:.2f} A "
            f"(vdW ratio {self.vdw_ratio:.3f}; vdW sum {self.vdw_sum_angstrom:.2f} A)"
        )

    def to_dict(self) -> dict[str, Any]:
        return {
            "ligand_atom": self.ligand_atom,
            "protein_atom": self.protein_atom,
            "distance_angstrom": round(self.distance_angstrom, 4),
            "vdw_sum_angstrom": round(self.vdw_sum_angstrom, 4),
            "vdw_ratio": round(self.vdw_ratio, 4),
        }


def _collect_protein_heavy_atoms(
    structure_path: Path,
    *,
    is_complex: bool,
    ligand_resname: Optional[str],
) -> list[tuple[str, str, tuple[float, float, float]]]:
    """Read primary-conformer heavy `ATOM` records, excluding the complex's ligand."""

    from .receptor_ligand_extraction import _element_from_pdb_line

    lines = structure_path.read_text(encoding="utf-8-sig", errors="ignore").splitlines(keepends=True)
    if is_complex and ligand_resname is not None:
        lines = [line for line in lines if not ligand_selector_matches(line, ligand_resname)]
    lines, _ = reduce_protein_altlocs(lines)

    atoms: list[tuple[str, str, tuple[float, float, float]]] = []
    for line in lines:
        if line[:6].strip() != PDB_ATOM_RECORD:
            continue
        element = _element_from_pdb_line(line)
        if not element:
            element = "".join(ch for ch in line[12:16] if ch.isalpha())[:1].upper()
        else:
            element = element[0].upper() + element[1:].lower() if len(element) > 1 else element.upper()
        if element in ("", "H", "D"):
            continue
        try:
            xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
        except ValueError:
            continue
        resn = line[17:20].strip()
        chain = line[21].strip() or "-"
        resnum = line[22:27].strip()
        aname = line[12:16].strip()
        atoms.append((element, f"{resn} {chain}:{resnum} {aname}", xyz))
    return atoms


def _collect_ligand_heavy_atoms(docked_mol: Any) -> list[tuple[str, str, tuple[float, float, float]]]:
    """Read heavy atom elements, labels, and 3-D coordinates from an RDKit molecule."""

    if docked_mol is None:
        return []
    try:
        if docked_mol.GetNumConformers() == 0:
            return []
        conformer = docked_mol.GetConformer()
    except Exception:  # noqa: BLE001 -- synthetic mock objects in dispatch tests may lack RDKit APIs
        return []

    atoms: list[tuple[str, str, tuple[float, float, float]]] = []
    for atom in docked_mol.GetAtoms():
        if atom.GetAtomicNum() <= 1:
            continue
        element = atom.GetSymbol().capitalize()
        info = atom.GetPDBResidueInfo()
        pdb_name = info.GetName().strip() if info is not None else ""
        label = pdb_name or f"{element}{atom.GetIdx() + 1}"
        pos = conformer.GetAtomPosition(atom.GetIdx())
        atoms.append((element, label, (float(pos.x), float(pos.y), float(pos.z))))
    return atoms


def find_steric_clashes(
    protein_atoms: list[tuple[str, str, tuple[float, float, float]]],
    ligand_atoms: list[tuple[str, str, tuple[float, float, float]]],
    *,
    vdw_ratio_threshold: float = STERIC_CLASH_VDW_RATIO,
) -> list[StericClash]:
    """Return every ligand-protein heavy-atom pair closer than `vdw_ratio_threshold * (r_l + r_p)`, sorted worst first."""

    if not protein_atoms or not ligand_atoms:
        return []

    from rdkit import Chem

    table = Chem.GetPeriodicTable()
    vdw_cache: dict[str, Optional[float]] = {}

    def vdw_radius(element: str) -> Optional[float]:
        if element not in vdw_cache:
            try:
                vdw_cache[element] = float(table.GetRvdw(element))
            except Exception:  # noqa: BLE001 -- unknown element skipped, never crashes
                vdw_cache[element] = None
        return vdw_cache[element]

    clashes: list[StericClash] = []
    for l_el, l_label, l_xyz in ligand_atoms:
        l_rvdw = vdw_radius(l_el)
        if l_rvdw is None:
            continue
        lx, ly, lz = l_xyz
        for p_el, p_label, p_xyz in protein_atoms:
            if (
                abs(lx - p_xyz[0]) > _BOX_PREFILTER_ANGSTROM
                or abs(ly - p_xyz[1]) > _BOX_PREFILTER_ANGSTROM
                or abs(lz - p_xyz[2]) > _BOX_PREFILTER_ANGSTROM
            ):
                continue
            p_rvdw = vdw_radius(p_el)
            if p_rvdw is None:
                continue
            vdw_sum = l_rvdw + p_rvdw
            if vdw_sum <= 0.0:
                continue
            distance = math.dist(l_xyz, p_xyz)
            ratio = distance / vdw_sum
            if ratio < vdw_ratio_threshold:
                clashes.append(
                    StericClash(
                        ligand_atom=l_label,
                        protein_atom=p_label,
                        distance_angstrom=distance,
                        vdw_sum_angstrom=vdw_sum,
                        vdw_ratio=ratio,
                    )
                )
    clashes.sort(key=lambda c: (c.vdw_ratio, c.distance_angstrom, c.ligand_atom, c.protein_atom))
    return clashes


def gate_steric_clash(
    structure_path: Optional[Path],
    docked_mol: Any,
    *,
    is_complex: bool,
    ligand_resname: Optional[str] = None,
    policy: str = "refuse",
    vdw_ratio_threshold: float = STERIC_CLASH_VDW_RATIO,
) -> list[StericClash]:
    """
    Screen a docked ligand pose against protein heavy atoms for severe steric clashes.

    Under `policy='refuse'`, raises `StericClashError` naming the worst
    atomic overlap. Under `policy='acknowledge'`, logs a warning and returns the
    detected clashes for provenance recording.
    """

    if policy not in VALID_STERIC_CLASH_POLICIES:
        raise ValueError(
            f"Unsupported steric_clash.policy '{policy}'; expected one of {VALID_STERIC_CLASH_POLICIES}."
        )
    if structure_path is None:
        return []
    path = Path(structure_path)
    if not path.is_file():
        logger.debug("Steric clash check skipped (structure file does not exist: %s).", path)
        return []

    ligand_atoms = _collect_ligand_heavy_atoms(docked_mol)
    if not ligand_atoms:
        return []
    protein_atoms = _collect_protein_heavy_atoms(
        path, is_complex=is_complex, ligand_resname=ligand_resname,
    )
    clashes = find_steric_clashes(
        protein_atoms, ligand_atoms, vdw_ratio_threshold=vdw_ratio_threshold,
    )
    if not clashes:
        return []

    worst = clashes[0]
    cutoff_a = vdw_ratio_threshold * worst.vdw_sum_angstrom
    if policy == "refuse":
        raise StericClashError(
            f"Ligand-protein steric clash (atomic overlap) detected in '{path.name}': "
            f"{len(clashes)} clashing heavy-atom pair(s) below {vdw_ratio_threshold:.2f} * sum(r_vdW); "
            f"closest pair is ligand {worst.ligand_atom} -- {worst.protein_atom} at "
            f"{worst.distance_angstrom:.2f} A (cutoff {cutoff_a:.2f} A, vdW ratio {worst.vdw_ratio:.3f}).",
            fix_suggestion=(
                "Re-dock, energy-minimize locally, or re-model the pose to resolve the "
                "ligand-protein steric clash before MD, or set "
                "'steric_clash: {policy: acknowledge}' in your MD workflow YAML to override."
            ),
        )

    logger.warning(
        "Proceeding past %d ligand-protein steric clash(es) in '%s' under steric_clash.policy=acknowledge "
        "(worst: %s).",
        len(clashes),
        path.name,
        worst.describe(),
    )
    return clashes
