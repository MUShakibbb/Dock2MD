"""
Regenerate `2CPP_heme_site.pdb` from the unmodified RCSB deposit.

    curl -o 2CPP.pdb https://files.rcsb.org/download/2CPP.pdb
    python derive_2cpp_heme_site.py 2CPP.pdb 2CPP_heme_site.pdb

Keeps the heme (HEM 417), camphor (CAM 422) and every protein residue with
any atom within 8 A of either; drops waters and alternate locations other
than ' '/'A'. Serials are rewritten CONSECUTIVELY and the TER consumes
one, exactly as in a deposit. Both matter: PLIP 3.0.0 reconstructs its
"original" atom ids by counting atoms and adding one extra per TER, so a
trimmed deposit with serial gaps, or a TER without a serial, makes PLIP's
ids stop being this file's serials -- which would confound exactly the
id-to-atom cross-check this fixture exists for.

Coordinates, names, residues and elements are copied verbatim; nothing is
modelled or moved.
"""

from __future__ import annotations

import math
import sys
from pathlib import Path

SITE_RESIDUES = {("HEM", 417), ("CAM", 422)}
CUTOFF_A = 8.0


def _key(line: str) -> tuple[str, str, int]:
    return line[21], line[17:20].strip(), int(line[22:26])


def _xyz(line: str) -> tuple[float, float, float]:
    return float(line[30:38]), float(line[38:46]), float(line[46:54])


def derive(source: Path, target: Path) -> None:
    lines = [
        l for l in source.read_text().splitlines()
        if l.startswith(("ATOM", "HETATM")) and l[16] in (" ", "A")
    ]
    site = [l for l in lines if (_key(l)[1], _key(l)[2]) in SITE_RESIDUES]
    site_xyz = [_xyz(l) for l in site]

    near = {
        _key(l) for l in lines
        if l.startswith("ATOM")
        and any(math.dist(_xyz(l), s) <= CUTOFF_A for s in site_xyz)
    }
    protein = [l for l in lines if l.startswith("ATOM") and _key(l) in near]

    out, serial = [], 1
    for block in (protein, site):
        for l in block:
            # columns 7-11 serial, 17 altloc (blanked: only ' '/'A' survive)
            out.append(f"{l[:6]}{serial:5d} {l[12:16]} {l[17:]}")
            serial += 1
        if block is protein:
            # A TER that CONSUMES a serial, as in a wwPDB deposit. PLIP
            # 3.0.0's parse_pdb adds 2 to its running id after every TER,
            # so a serial-less TER shifts every later id by +1 (measured).
            last = protein[-1]
            out.append(f"TER   {serial:5d}      {last[17:20]} {last[21]}{last[22:26]}")
            serial += 1
    out.append("END")
    target.write_text("\n".join(out) + "\n")


if __name__ == "__main__":
    derive(Path(sys.argv[1]), Path(sys.argv[2]))
