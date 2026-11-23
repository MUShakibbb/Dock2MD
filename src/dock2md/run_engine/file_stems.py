"""
DD-297: the file stem every retained file of one compound shares.

A flat `--keep-*` folder holds every compound's files side by side, so the
file name alone must be unique -- the per-compound directory that used to
guarantee it (DD-058F2) is gone. The stem is decided once, for the whole
discovered library, by the coordinator, and travels with the candidate
(`LigandCandidate.file_stem`), so a resume that reads the same library
reproduces the same names.

Rule:

* `sanitize_identifier_for_filesystem(id, lowercase=False)` -- one
  case-preserving name for a compound in every folder (`ligands/`,
  `docking_inputs/`, `poses/`, `complexes/`). Pose file names round-trip
  into `CompoundIdentity.from_docking_filename`, which is case-preserving
  (DD-185), so lowercasing here would lose the case silently.
* Identifiers are grouped by the case-folded stem. Different IDs collide
  after sanitising (`CHEMBL 25` / `CHEMBL_25`), after the 80-character cap,
  and on case-insensitive filesystems (`Abc` / `abc`) -- DD-045 duplicates
  are only one of these. EVERY member of a colliding group gets
  `__<candidate_index>`; none keeps the bare name, so nobody has to guess
  which one it is.
* The final stems are checked to be unique, case-insensitively; a library
  that still collides (a real ID `foo__3` beside a generated `foo__3`) is
  refused before any docking, never silently overwritten.
"""

from __future__ import annotations

from dataclasses import replace
from typing import Sequence

from ..exceptions import WriterError
from ..ligand_preparer import LigandCandidate
from ..writer import sanitize_identifier_for_filesystem


def assign_file_stems(identifiers: Sequence[str]) -> list[str]:
    """One unique, case-insensitively distinct stem per identifier, in order."""

    bare = [sanitize_identifier_for_filesystem(i, lowercase=False) for i in identifiers]
    groups: dict[str, list[int]] = {}
    for index, stem in enumerate(bare):
        groups.setdefault(stem.casefold(), []).append(index)
    stems = list(bare)
    for members in groups.values():
        if len(members) > 1:
            for index in members:
                stems[index] = f"{bare[index]}__{index}"

    seen: dict[str, int] = {}
    clashes: list[str] = []
    for index, stem in enumerate(stems):
        other = seen.setdefault(stem.casefold(), index)
        if other != index:
            clashes.append(f"'{identifiers[other]}' (#{other}) and '{identifiers[index]}' (#{index}) -> '{stem}'")
    if clashes:
        shown = "; ".join(clashes[:5]) + (f" (and {len(clashes) - 5} more)" if len(clashes) > 5 else "")
        raise WriterError(
            "Two compounds would write the same retained file name, so one would "
            "silently overwrite the other.",
            fix_suggestion="Give those compounds distinct identifiers in the library.",
            expected="a distinct file name per compound",
            found=shown,
        )
    return stems


def with_file_stems(candidates: Sequence[LigandCandidate]) -> list[LigandCandidate]:
    """The same candidates, each carrying its file stem."""

    stems = assign_file_stems([candidate.identifier for candidate in candidates])
    return [replace(candidate, file_stem=stem) for candidate, stem in zip(candidates, stems)]
