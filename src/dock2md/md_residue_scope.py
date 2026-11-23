"""
md_residue_scope.py

DD-471: refuse, by name, a receptor residue the chosen GROMACS force field cannot
build, before `gmx pdb2gmx` runs.

Without this, a receptor holding DNA, an iron-sulfur cluster, a lipid, a glycan or a
modified residue reached `pdb2gmx`, which stopped with its own text (for example
`Residue 'SF4' not found in residue topology database`), and Dock2MD wrapped that text
in a `PreparationError`. The refusal was correct; the message did not say why the
residue is out of scope, and the T8 probe (2026-11-08) found three such cases.

What counts as "cannot build" follows what `pdb2gmx` itself consults, read from the
force field directory that will be used, never from a list kept here:

* the residue names defined in the force field's `*.rtp` files (the building blocks);
* the names in its `*.r2b` files (the renaming table, both the PDB-side and the
  building-block-side columns);
* `residuetypes.dat` (the force field's copy and GROMACS's, merged): a name typed `Water`
  or `Ion` is left to `pdb2gmx`; a name typed `Protein` is accepted only when the force
  field defines it or it is plain `HIS`, which `pdb2gmx` renames itself. A Protein-typed
  name with no building block (`HSD`, `LYSH`, `CYSH`, `NH2`, `DAB` on amber14sb; `HID`,
  `HIE`, `LYN`, `CYX` on the CHARMM36 port) is refused as a "variant name" (DD-474).

A name is refused when it is in none of those places (type `Other`, which `pdb2gmx`
rejects whether or not the residue is in a chain: `Residue 'SF4' not found`, `residue
MSE2 is of type 'Other'`), when it is typed Protein but the force field has no building
block for it and it is not `HIS`, or when `residuetypes.dat` types it `DNA` or `RNA` and
the force field has no building block for it (amber14sb ships `aminoacids.rtp` only, so
DT is refused). Names are read in columns 18-21, as `pdb2gmx` does, and a trailing `+` or
`-` is dropped before a second try, as `pdb2gmx` does for `K+`. If the force field
directory cannot be located or yields no residue names, nothing is refused.

The check is one-directional by design: it must never refuse what `pdb2gmx` builds, and
it does not catch every name `pdb2gmx` rejects (a Water-typed `TIP` or `T3P`, a
lower-case name, an incomplete residue: `pdb2gmx` then stops with its own text, as before
this module existed). Measured against real `pdb2gmx` (GROMACS 2026.3, amber14sb and the
CHARMM36 port, the latter through the package's own `-ter` selection): DD-471 on the
review's 62 cases, DD-474 on 180 cases, 0 where the check refuses and `pdb2gmx` exits 0.

Not covered: a residue whose name is known but whose atoms are incomplete (2RH1's Asp
with no CG), a missing hydrogen database entry, case (the comparison is case-insensitive
and `pdb2gmx`'s type lookup is not), and anything `pdb2gmx` rejects for a reason other
than the residue name.
"""

from __future__ import annotations

import logging
import os
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Optional

from .exceptions import UnsupportedResidueError

logger = logging.getLogger(__name__)

# `[ name ]` headers of an `.rtp` file that are directives, not residues.
_RTP_DIRECTIVES = frozenset({
    "bondedtypes", "atoms", "bonds", "angles", "dihedrals", "impropers",
    "cmap", "exclusions", "pairs", "constraints", "settles", "virtual_sites2",
    "virtual_sites3", "virtual_sites4",
})
_RTP_HEADER_RE = re.compile(r"^\s*\[\s*(\S+)\s*\]")

# Types in `residuetypes.dat` whose names are left to `pdb2gmx`.
_PASS_THROUGH_TYPES = frozenset({"PROTEIN", "WATER", "ION"})
_NUCLEIC_TYPES = frozenset({"DNA", "RNA"})
# The one Protein-typed name `pdb2gmx` builds without a building block of that name.
_HIS_NAME = "HIS"


@dataclass(frozen=True)
class UnsupportedResidue:
    name: str
    kind: str                 # "nucleic acid" | "variant name" | "no entry"
    count: int                # residues with this name
    first: str                # e.g. "A:12"


def parse_rtp_residue_names(rtp_text: str) -> set[str]:
    """Residue (building block) names defined by one `.rtp` file's text, upper case."""

    names: set[str] = set()
    for line in rtp_text.splitlines():
        if line.lstrip().startswith(";"):
            continue
        match = _RTP_HEADER_RE.match(line)
        if match and match.group(1).lower() not in _RTP_DIRECTIVES:
            names.add(match.group(1).upper())
    return names


def parse_r2b_names(r2b_text: str) -> set[str]:
    """
    The names a `.r2b` renaming table lets `pdb2gmx` build, upper case: the building-block
    columns, and the PDB-side first column only when at least one building block follows it.
    A row such as `ARGN - - - -` says the force field builds nothing for that PDB name, and
    `pdb2gmx` rejects it (measured: `ARGN`, `QLN` on amber14sb), so it is not accepted here.
    """

    names: set[str] = set()
    for line in r2b_text.splitlines():
        if not line.strip() or line.lstrip().startswith(";"):
            continue
        tokens = line.split()
        blocks = [token.upper() for token in tokens[1:] if token != "-"]
        names.update(blocks)
        if blocks:
            names.add(tokens[0].upper())
    return names


def parse_residuetypes(text: str) -> dict[str, str]:
    """`residuetypes.dat` as `{NAME: TYPE}` (both upper case)."""

    types: dict[str, str] = {}
    for line in text.splitlines():
        fields = line.split()
        if len(fields) >= 2 and not line.lstrip().startswith(";"):
            types[fields[0].upper()] = fields[1].upper()
    return types


def force_field_residue_names(ff_dir: Path) -> set[str]:
    """Names from every `*.rtp` and `*.r2b` file in a force field directory."""

    names: set[str] = set()
    for path in sorted(Path(ff_dir).glob("*.rtp")):
        names |= parse_rtp_residue_names(path.read_text(encoding="utf-8", errors="ignore"))
    for path in sorted(Path(ff_dir).glob("*.r2b")):
        names |= parse_r2b_names(path.read_text(encoding="utf-8", errors="ignore"))
    return names


def gromacs_top_dirs(gmx_bin: Optional[str]) -> list[Path]:
    """
    Where `pdb2gmx` looks for `<name>.ff` and `residuetypes.dat` besides the working
    directory, in its own order: `GMXLIB`, then the installation's `share/gromacs/top`
    (derived from the `gmx` binary's location, or `GMXDATA`).
    """

    dirs: list[Path] = []
    for entry in os.environ.get("GMXLIB", "").split(os.pathsep):
        if entry:
            dirs.append(Path(entry))
    if os.environ.get("GMXDATA"):
        dirs.append(Path(os.environ["GMXDATA"]) / "top")
    if gmx_bin:
        prefix = Path(gmx_bin).resolve().parent.parent
        dirs.append(prefix / "share" / "gromacs" / "top")
    return dirs


def scan_receptor_residues(receptor_path: Path) -> dict[tuple[str, str, str], str]:
    """`{(chain, resnum+icode, resname): resname}` for every ATOM/HETATM residue, file order."""

    residues: dict[tuple[str, str, str], str] = {}
    for line in Path(receptor_path).read_text(encoding="utf-8", errors="ignore").splitlines():
        if not line.startswith(("ATOM", "HETATM")) or len(line) < 26:
            continue
        # Columns 18-21: `pdb2gmx` reads a four-character residue name (CASN, POPC), and
        # reading three would refuse a name it builds (measured: a C-terminal `CASN` residue).
        resname = line[17:21].strip().upper()
        if not resname:
            continue
        key = (line[21], line[22:27].strip(), resname)
        residues.setdefault(key, resname)
    return residues


def find_unsupported_residues(
    receptor_path: Path, ff_dir: Path, residuetypes: dict[str, str],
) -> list[UnsupportedResidue]:
    """
    The receptor's residue names the force field cannot build (see the module docstring
    for the rule), grouped by name in first-seen order. Empty when the force field
    directory yields no residue names.
    """

    known = force_field_residue_names(ff_dir)
    if not known or not residuetypes:
        # Cannot tell what `pdb2gmx` accepts (it handles HIS and its relatives through
        # `residuetypes.dat`, not the `.rtp`): refuse nothing.
        return []

    grouped: dict[str, list[tuple[str, str]]] = {}
    for (chain, resnum, resname) in scan_receptor_residues(receptor_path):
        grouped.setdefault(resname, []).append((chain, resnum))

    def accepted(name: str) -> bool:
        if name in known:
            return True
        residue_type = residuetypes.get(name)
        if residue_type == "PROTEIN":
            # A Protein-typed name with no building block in this force field is a name from
            # another force field or a variant this one does not define (HSD, LYSH, CYSH, NH2
            # on amber14sb; HID, HIE, LYN on the CHARMM36 port). Only plain HIS is left to
            # `pdb2gmx`, which renames it itself from the hydrogen-bond pattern.
            return name == _HIS_NAME
        return residue_type in _PASS_THROUGH_TYPES

    refused: list[UnsupportedResidue] = []
    for resname, places in grouped.items():
        if accepted(resname):
            continue
        # `pdb2gmx` drops a trailing charge sign from a name it does not know and tries
        # again ("'K+' not found in residue topology database, trying to use 'K'"; measured
        # for K+, LI+, RB+, CS+, BR-, I-, F-).
        if resname[-1] in "+-" and accepted(resname[:-1]):
            continue
        residue_type = residuetypes.get(resname)
        if residue_type in _NUCLEIC_TYPES:
            kind = "nucleic acid"
        elif residue_type == "PROTEIN":
            kind = "variant name"
        else:
            kind = "no entry"
        chain, resnum = places[0]
        refused.append(UnsupportedResidue(
            name=resname, kind=kind, count=len(places),
            first=f"{chain.strip() or '-'}:{resnum}",
        ))
    return refused


def refuse_unsupported_residues(
    receptor_path: Path, ff_dir: Path, residuetypes: dict[str, str],
) -> None:
    """Raise `UnsupportedResidueError` naming each residue the force field cannot build."""

    refused = find_unsupported_residues(receptor_path, ff_dir, residuetypes)
    if not refused:
        return
    ff_name = Path(ff_dir).name.removesuffix(".ff")
    listed = "; ".join(
        f"{r.name} ({r.kind}, {r.count} residue(s), first {r.first})" for r in refused
    )
    reasons = []
    if any(r.kind == "nucleic acid" for r in refused):
        reasons.append(
            f"the force field '{ff_name}' has no building block for nucleic-acid residues"
        )
    if any(r.kind == "variant name" for r in refused):
        reasons.append(
            f"the force field '{ff_name}' has no building block with that name (a "
            "protonation-state or terminal name written for another force field, or a "
            "variant this one does not define)"
        )
    if any(r.kind == "no entry" for r in refused):
        reasons.append(
            f"the force field '{ff_name}' defines no residue of that name (a cofactor, "
            "cluster, lipid, sugar or modified residue)"
        )
    raise UnsupportedResidueError(
        f"The receptor holds {len(refused)} residue name(s) that `gmx pdb2gmx` cannot build: "
        f"{listed}. {'; '.join(reasons).capitalize()}. Dock2MD's MD scope is a soluble "
        "protein with one small-molecule ligand (or none), so this system is outside it.",
        expected=f"only residues defined by '{ff_name}' (or water and ions)",
        found=listed,
        fix_suggestion=(
            "If the study does not depend on these residues, remove them from the receptor "
            "file yourself and run again; Dock2MD will not drop them silently. A modified "
            "residue written as HETATM (selenomethionine MSE, for one) can be converted to "
            "its parent residue only as a deliberate choice of yours. A protonation-state "
            "name from another force field (HSD for HID, LYSH for LYS) is renamed to this "
            "force field's own name or to the plain parent name (HIS, LYS), which `pdb2gmx` "
            "protonates itself; Dock2MD does not guess the state. Otherwise this system "
            "needs a tool or force field that covers them."
        ),
    )


def locate_force_field_dir(
    pdb2gmx_ff_name: str, ff_dir: Optional[Path], top_dirs: Iterable[Path],
) -> Optional[Path]:
    """The force field directory `pdb2gmx` would use, or `None` if it cannot be found."""

    if ff_dir is not None:
        return Path(ff_dir) if Path(ff_dir).is_dir() else None
    for top in top_dirs:
        candidate = Path(top) / f"{pdb2gmx_ff_name}.ff"
        if candidate.is_dir():
            return candidate
    return None


def load_residuetypes(ff_dir: Path, top_dirs: Iterable[Path]) -> dict[str, str]:
    """
    `residuetypes.dat` from the force field directory and from GROMACS's top directories,
    merged. Which copy `pdb2gmx` reads depends on its library path, which this module does
    not reproduce, so a name that any copy types Protein, Water or Ion keeps that type: the
    merge can only accept more, never refuse a name `pdb2gmx` would build.
    """

    merged: dict[str, str] = {}
    for path in [Path(ff_dir) / "residuetypes.dat"] + [Path(t) / "residuetypes.dat" for t in top_dirs]:
        if not path.is_file():
            continue
        for name, kind in parse_residuetypes(path.read_text(encoding="utf-8", errors="ignore")).items():
            if merged.get(name) not in _PASS_THROUGH_TYPES:
                merged[name] = kind
    return merged
