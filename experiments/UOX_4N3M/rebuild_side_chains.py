#!/usr/bin/env python3
"""Rebuild 4N3M's incomplete surface side chains, explicitly and on the record.

Why this is a separate, named step
----------------------------------
The construction qualification found that `pdb2gmx` REFUSES the expanded
dimer:

    Residue 1 named SER ... the atom OG used in that entry is not found
    in the input file.

4N3M's `REMARK 470` lists 17 residues with unmodelled side-chain atoms --
disordered surface Lys, Glu, Gln, Asn and one Ser. That refusal is the
correct behaviour and is deliberately not worked around with
`pdb2gmx -missing`, which would build a topology around atoms that are
not there.

Rebuilding them is *receptor preparation*, which DN-001 rejected as a
package capability precisely because an unknown receptor history is the
real risk. So it is done here: one script, named in the system
definition, applied identically to both arms, with what it changed
recorded rather than absorbed into a pipeline.

What it deliberately does NOT do
--------------------------------
* It does not add the missing C-terminal residues 296-301. That is a real
  truncation in the crystal, modelling them would be inventing a
  conformation, and the benchmark's site is nowhere near them.
* It does not add hydrogens. `pdb2gmx` does that, under the force field
  that will actually be used.
* It does not touch any complete residue.

The active site is verified untouched afterwards: none of the 17
incomplete residues is within 5 A of the ligand (nearest are Gln158 and
Lys171, sequence-adjacent to Phe159 and Leu170 but outside the site), so
rebuilding cannot perturb the pre-registered interaction set. That claim
is re-checked here rather than trusted.
"""
from __future__ import annotations

import sys
from pathlib import Path

# The pre-registered site, from docs/UOX_EXPECTED_INTERACTION_SET.md.
SITE = {("A", 159), ("A", 170), ("A", 176), ("A", 226), ("A", 227),
        ("A", 228), ("A", 254), ("A", 288),
        ("B", 8), ("B", 54), ("B", 56), ("B", 57), ("B", 58)}


def main(src: Path, dst: Path) -> None:
    from pdbfixer import PDBFixer
    from openmm.app import PDBFile

    fixer = PDBFixer(filename=str(src))

    # Missing RESIDUES (chain-terminal truncations) are deliberately not
    # built. Clearing the dict before findMissingAtoms is what keeps
    # pdbfixer from inventing the 296-301 tail.
    fixer.findMissingResidues()
    skipped = dict(fixer.missingResidues)
    fixer.missingResidues = {}

    fixer.findMissingAtoms()
    rebuilt = {}
    for residue, atoms in fixer.missingAtoms.items():
        key = (residue.chain.id, int(residue.id))
        rebuilt[key] = [a.name for a in atoms]
    # missingTerminals values are plain atom-name strings, unlike
    # missingAtoms' Atom objects.
    terminals = {
        (r.chain.id, int(r.id)): list(atoms)
        for r, atoms in fixer.missingTerminals.items()
    }

    fixer.addMissingAtoms()

    with open(dst, "w", encoding="utf-8") as handle:
        PDBFile.writeFile(fixer.topology, fixer.positions, handle, keepIds=True)

    print(f"  chain-terminal residues NOT modelled: "
          f"{sum(len(v) for v in skipped.values())} "
          f"(deliberate -- a real truncation, not a gap)")
    print(f"  residues with rebuilt side-chain atoms: {len(rebuilt)}")
    for key in sorted(rebuilt):
        flag = "  <-- ACTIVE SITE" if key in SITE else ""
        print(f"    {key[0]}{key[1]:<5} {' '.join(rebuilt[key])}{flag}")
    if terminals:
        print(f"  terminal atoms added: {len(terminals)}")

    touched_site = sorted(k for k in rebuilt if k in SITE)
    if touched_site:
        raise SystemExit(
            f"REFUSING: rebuilt side chains inside the pre-registered site "
            f"{touched_site}. The interaction set was measured on the "
            "crystal's own atoms; rebuilding one of them would make the "
            "endpoint partly a property of the rebuild."
        )
    print("  active site: untouched (verified against the pre-registered set)")


if __name__ == "__main__":
    args = sys.argv[1:]
    main(Path(args[0]), Path(args[1]))
