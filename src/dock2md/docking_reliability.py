"""
DD-298: tell the user when a ligand is outside the domain where AutoDock Vina
(and Smina/GNINA, which share its search and scoring) is a reliable pose
predictor, instead of returning a confident-looking pose.

A real screen redocked eritoran (MW 1314, 64 rotatable bonds) at 5.41 A RMSD
with no diagnostic at all. Meeko 0.7.1 has no torsion cap (a 69-bond chain was
written as `TORSDOF 70` without a warning) and Vina 1.2.5 has no torsion limit,
so the search ran in full and could not succeed. Nothing was truncated or
refused; the defect is that nothing said so.

This module only DESCRIBES the ligand and names what is doubtful. It never
refuses and never changes a result: the pose is a real search output that is
merely less trustworthy, so the right move is to say so and record it.

Thresholds, with their honest provenance:

* `TORSDOF_FLEXIBLE = 10`. Li, Leung & Wong 2014 (istar, PLoS ONE 9:e85678),
  PDBbind v2012 core set, 201 complexes, 2 A criterion: Vina succeeded on
  114/201, with a mean of 7.30 rotatable bonds among successes and 10.82
  among failures, and "docking a ligand with no greater than 10 rotatable
  bonds has a higher chance to succeed". A TREND, not a cliff.
* `TORSDOF_BEYOND_BENCHMARK = 32`. A JUDGEMENT: AutoDock4 hard-limits a ligand
  to 32 torsions (`MAX_TORS`), and Trott & Olson's 2010 test set spans 0-32.
  It is not a measured failure point; no source read for this decision gives a
  Vina success curve beyond about 20 rotatable bonds.
* `ligand_exceeds_box`: the ligand's longest heavy-atom span exceeds the
  search box's largest edge. A JUDGEMENT, and a conservative one: a ligand
  can fold, so the span of the prepared conformer is an upper bound on how
  compact it can get.
* There is deliberately NO molecular-weight or heavy-atom threshold: the
  literature read gives no basis for one, and torsions plus box fit cover the
  two mechanisms.

The number counted is Meeko's `TORSDOF`, read from the PDBQT the engine was
actually given, not RDKit's rotatable-bond count (they differ).
"""

from __future__ import annotations

import math
from dataclasses import dataclass, replace
from pathlib import Path
from typing import Optional

TORSDOF_FLEXIBLE = 10
TORSDOF_BEYOND_BENCHMARK = 32

FLAG_FLEXIBLE = "flexible_ligand"
FLAG_BEYOND_BENCHMARK = "outside_benchmarked_torsions"
FLAG_EXCEEDS_BOX = "ligand_exceeds_box"
FLAG_BROKEN_BOND = "broken_bond_pose"

#: DD-478. A covalent bond between two heavy atoms of a docked pose longer than this means the pose is not the
#: molecule it was prepared from. JUDGEMENT: the longest ordinary bond in drug-like ligands is C-I at about
#: 2.15 A; a closed Meeko macrocycle keeps every bond near 1.6 A (measured, #523), a ring-opened pose 19-26 A.
BROKEN_BOND_A = 2.5

#: Engines that share Vina's search and scoring, and whose ligand PDBQT carries `TORSDOF`.
RELIABILITY_ENGINES = frozenset({"vina", "smina", "gnina"})

FLAG_SEPARATOR = ";"


@dataclass(frozen=True, slots=True)
class DockingReliability:
    """What was measured on the prepared ligand, and what it makes doubtful."""

    torsdof: Optional[int]
    ligand_span_a: Optional[float]
    flags: tuple[str, ...]

    @property
    def flags_text(self) -> str:
        return FLAG_SEPARATOR.join(self.flags)


def read_torsdof(pdbqt_path: Path) -> Optional[int]:
    """Meeko's `TORSDOF n` line (the active torsions), or `None` if absent."""

    try:
        with Path(pdbqt_path).open("r", encoding="utf-8", errors="ignore") as handle:
            for line in handle:
                if line.startswith("TORSDOF"):
                    return int(line.split()[1])
    except (OSError, ValueError, IndexError):
        return None
    return None


def ligand_span(pdbqt_path: Path) -> Optional[float]:
    """
    Longest distance (Angstrom) between two heavy atoms of the prepared
    conformer, from the PDBQT's own coordinates. Hydrogens (`H`, `HD`) are
    left out. `None` when the file has fewer than two heavy atoms.
    """

    points: list[tuple[float, float, float]] = []
    try:
        with Path(pdbqt_path).open("r", encoding="utf-8", errors="ignore") as handle:
            for line in handle:
                if not line.startswith(("ATOM", "HETATM")):
                    continue
                atom_type = line[77:79].strip() if len(line) >= 79 else ""
                if atom_type.upper().startswith("H"):
                    continue
                points.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
    except (OSError, ValueError):
        return None
    if len(points) < 2:
        return None
    return max(math.dist(a, b) for i, a in enumerate(points) for b in points[i + 1:])


def assess_docking_reliability(engine: str, native_ligand_path: Path, box) -> Optional[DockingReliability]:
    """
    The reliability description for one prepared ligand, or `None` when it
    does not apply (an engine outside `RELIABILITY_ENGINES`, or a ligand file
    that is not a PDBQT). Never raises: a diagnostic must not fail a docking.
    """

    path = Path(native_ligand_path)
    if engine not in RELIABILITY_ENGINES or path.suffix.lower() != ".pdbqt":
        return None
    torsdof = read_torsdof(path)
    span = ligand_span(path)
    flags: list[str] = []
    if torsdof is not None and torsdof > TORSDOF_FLEXIBLE:
        flags.append(FLAG_FLEXIBLE)
    if torsdof is not None and torsdof > TORSDOF_BEYOND_BENCHMARK:
        flags.append(FLAG_BEYOND_BENCHMARK)
    try:
        largest_edge = max(box.size)
    except (AttributeError, TypeError, ValueError):
        largest_edge = None
    if span is not None and largest_edge is not None and span > largest_edge:
        flags.append(FLAG_EXCEEDS_BOX)
    return DockingReliability(
        torsdof=torsdof, ligand_span_a=round(span, 2) if span is not None else None, flags=tuple(flags),
    )


def _pose_block(text: str, pose: int) -> tuple[str, str]:
    """`(header, block)` for model number `pose` (1-based); a file without `MODEL` records is one model.

    DD-502: match by explicit `MODEL <n>` number (mirroring `DockingPoseParser._parse_pose`)
    with positional fallback for unnumbered `MODEL` lines so score-reordered or non-contiguous
    MODEL numbers resolve to the exact physical pose block.
    """

    lines = text.splitlines()
    starts = [i for i, line in enumerate(lines) if line[:6].strip() == "MODEL"]
    if not starts:
        return "", text
    header = "\n".join(lines[: starts[0]])
    current_model = 0
    for idx, start_line in enumerate(starts):
        tokens = lines[start_line].split()
        try:
            current_model = int(tokens[1])
        except (IndexError, ValueError):
            current_model += 1
        if current_model == pose:
            end = starts[idx + 1] if idx + 1 < len(starts) else len(lines)
            return header, "\n".join(lines[start_line:end])
    return header, ""


def longest_pose_bond(pdbqt_path: Path, pose: int = 1) -> Optional[float]:
    """
    Longest heavy-atom bond (Angstrom) of the molecule a docked PDBQT says it holds, measured in model `pose`.

    The molecule is the file's own `REMARK SMILES`, and `REMARK SMILES IDX` ties its atoms to the serials in
    the file (the same annotations the reference parser trusts), so no bond is perceived from geometry. Meeko
    opens a macrocycle for docking and rejoins it only on paper: Vina then moves the two ends independently,
    and the written pose can be a ring-opened molecule (#523). `None` when the file is not a Meeko PDBQT, has
    no such remarks, or cannot be read. Never raises.
    """

    try:
        from rdkit import Chem

        text = Path(pdbqt_path).read_text(encoding="utf-8", errors="ignore")
        header, block = _pose_block(text, pose)
        if not block:
            return None
        smiles = next((line.split(None, 2)[2].strip() for line in (header + "\n" + block).splitlines()
                       if line.startswith("REMARK SMILES ") and not line.startswith("REMARK SMILES IDX")), None)
        pairs: dict[int, int] = {}
        for source in (block, header):
            for line in source.splitlines():
                if line.startswith("REMARK SMILES IDX"):
                    tokens = line.split()[3:]
                    pairs.update((int(tokens[i]), int(tokens[i + 1])) for i in range(0, len(tokens) - 1, 2))
            if pairs:
                break
        if not smiles or not pairs:
            return None
        params = Chem.SmilesParserParams()
        params.removeHs = False
        molecule = Chem.MolFromSmiles(smiles, params)
        if molecule is None:
            return None
        xyz = {}
        for line in block.splitlines():
            if line.startswith(("ATOM", "HETATM")):
                xyz[int(line[6:11])] = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
        longest: Optional[float] = None
        for bond in molecule.GetBonds():
            a, b = bond.GetBeginAtom(), bond.GetEndAtom()
            if a.GetAtomicNum() == 1 or b.GetAtomicNum() == 1:
                continue
            serial_a, serial_b = pairs.get(a.GetIdx() + 1), pairs.get(b.GetIdx() + 1)
            if serial_a in xyz and serial_b in xyz:
                length = math.dist(xyz[serial_a], xyz[serial_b])
                longest = length if longest is None else max(longest, length)
        return longest
    except Exception:  # noqa: BLE001 -- a diagnostic must not fail a docking
        return None


def with_pose_check(reliability: Optional[DockingReliability], pose_path: Path, pose: int):
    """
    `(reliability, longest_bond)` with `broken_bond_pose` added when the reported pose has a bond longer than
    `BROKEN_BOND_A` (DD-478). Diagnostic only, like every flag here: the pose is still ranked and written.
    `reliability` stays as it was (and `longest_bond` is `None`) when it is `None`, the file is not a PDBQT,
    or the pose cannot be read.
    """

    if reliability is None or Path(pose_path).suffix.lower() != ".pdbqt":
        return reliability, None
    longest = longest_pose_bond(pose_path, pose)
    if longest is None or longest <= BROKEN_BOND_A or FLAG_BROKEN_BOND in reliability.flags:
        return reliability, longest
    return replace(reliability, flags=reliability.flags + (FLAG_BROKEN_BOND,)), longest


def summarise_flags(flag_texts) -> dict[str, int]:
    """Counts of each flag over an iterable of `flags_text` strings (blank = none)."""

    counts: dict[str, int] = {}
    for text in flag_texts:
        for flag in (f for f in str(text or "").split(FLAG_SEPARATOR) if f):
            counts[flag] = counts.get(flag, 0) + 1
    return counts
