"""
receptor_gaps.py

DD-311: find chain gaps in a receptor PDB before `gmx pdb2gmx` bridges them.

A deposit lists unmodelled residues under `REMARK 465`, and the atoms before and
after such a gap are simply consecutive in the file. `pdb2gmx` reads them as
adjacent, writes a real peptide bond between the C and N that are many times too
far apart, exits 0, and prints a single `Long Bond` line on stdout (DD-154). Every
later stage then runs on the closed loop.

The test here is purely geometric: the backbone C of one residue and the N of the
next residue of the same chain, farther apart than a peptide bond can be. It does
not use residue numbering (numbering schemes jump legitimately, and insertion
codes exist), and it does not parse `pdb2gmx`'s message, whose wording and
threshold are not ours to depend on. It mirrors the OpenMM side's refusal (DD-303,
same 0.2 nm cut-off) so the two engines give the same answer for the same receptor.

What counts as "the next residue" follows what `pdb2gmx` itself does:

* a `TER` record ends a chain, and so does a change of chain identifier, so a
  receptor whose fragments are separated by `TER` is not flagged;
* residues are paired in file order, and only residues that carry both a backbone
  `C` and `N` take part, so waters, ions, glycans and ligands neither create nor
  hide a gap, while a modified residue written as `HETATM` (selenomethionine, for
  one) is still a link in the chain;
* for an atom listed under several alternate locations, the first one wins.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from pathlib import Path

from .exceptions import PreparationError

# A real peptide C-N bond is ~0.133 nm and refined crystal structures rarely exceed
# 0.15 nm; the smallest gap found in the corpus is 0.405 nm. Same value as
# `openmm_backend._PEPTIDE_BOND_MAX_NM` (DD-303).
PEPTIDE_BOND_MAX_NM = 0.2

# What a refused researcher is told to do, shared by both engines' refusals (DD-303, DD-311) so they cannot
# drift apart. Loop modelling is first because it keeps the chain whole. The TER route (DD-316) is the
# researcher's own modelling choice and carries a consequence the message states: charged termini at each cut.
CHAIN_GAP_REMEDY = (
    "Dock2MD does not model missing residues. Either complete the loop with a modelling tool, which keeps "
    "the chain whole, or insert a TER record at each gap and keep the chain identifier, so residue labels in "
    "interaction tables still match the deposit. A TER splits the chain into fragments with charged termini "
    "at each cut (a carboxylate beside an ammonium, as far apart as the gap is wide); that is a modelling "
    "choice of yours, not a repair. Run again."
)


@dataclass(frozen=True)
class ChainGap:
    chain: str
    from_residue: str   # e.g. "PRO 258"
    to_residue: str     # e.g. "ASN 265"
    distance_nm: float


def find_chain_gaps(pdb_path: Path) -> list[ChainGap]:
    """Every backbone C(i) -> N(i+1) pair in `pdb_path` farther apart than a peptide bond."""

    gaps: list[ChainGap] = []
    previous = None  # (chain, label, C xyz) of the last residue of the current segment
    current = None   # [key, chain, label, C xyz or None, N xyz or None] of the residue being read

    def close_residue() -> None:
        nonlocal previous, current
        if current is None:
            return
        _key, chain, label, carbon, nitrogen = current
        current = None
        if carbon is None or nitrogen is None:
            return  # not a chain link (water, ion, glycan, ligand)
        if previous is not None and previous[0] == chain:
            distance_nm = math.dist(previous[2], nitrogen) / 10.0
            if distance_nm > PEPTIDE_BOND_MAX_NM:
                gaps.append(ChainGap(chain, previous[1], label, round(distance_nm, 3)))
        previous = (chain, label, carbon)

    with Path(pdb_path).open(encoding="utf-8", errors="replace") as handle:
        for line in handle:
            record = line[:6].strip()
            if record == "TER" or record == "ENDMDL":
                close_residue()
                previous = None
                continue
            if record not in ("ATOM", "HETATM") or len(line) < 54:
                continue
            chain = line[21]
            key = (chain, line[22:27], line[17:20])
            if current is None or current[0] != key:
                close_residue()
                current = [key, chain, f"{line[17:20].strip()} {line[22:27].strip()}", None, None]
            name = line[12:16].strip()
            if name in ("C", "N"):
                slot = 3 if name == "C" else 4
                if current[slot] is None:  # first alternate location wins
                    try:
                        current[slot] = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
                    except ValueError:
                        continue
        close_residue()
    return gaps


def refuse_chain_gaps(pdb_path: Path) -> None:
    """Raise `PreparationError` naming each gap if `pdb_path` has any; otherwise return."""

    gaps = find_chain_gaps(pdb_path)
    if not gaps:
        return
    listed = "; ".join(
        f"chain {gap.chain.strip() or '-'} {gap.from_residue} -> {gap.to_residue} "
        f"({gap.distance_nm * 10.0:.1f} A)"
        for gap in gaps
    )
    raise PreparationError(
        f"The receptor has {len(gaps)} gap(s) where residues are missing from the chain: {listed}. "
        "`gmx pdb2gmx` would join each across the gap with a peptide bond many times longer than a "
        "real one (1.3 A) and exit 0, and the simulation would start with that bond under enormous "
        "strain (DD-154). Missing residues are listed under REMARK 465 in the deposit. "
        + CHAIN_GAP_REMEDY,
    )
