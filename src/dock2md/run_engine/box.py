from __future__ import annotations

import os
from pathlib import Path

from ..constants import PDB_X, PDB_Y, PDB_Z
from ..exceptions import DockingRunnerError, FileMissingError

def _require_readable_file(path: Path, *, role: str) -> None:
    """
    DD-060B: called at the START of `_compute_receptor_centroid`
    below -- the exact point (default box mode, box_center/
    autobox_ligand both unset) a real, reproduced bug was found in: a
    missing/typo'd receptor previously reached the raw `open()` call
    that used to open this file directly and raised an unhandled
    `FileNotFoundError`, never a clean Dock2MD error. Deliberately NOT
    called unconditionally at `RunEngine.__init__` -- most existing
    unit tests construct a `RunConfig` with a placeholder receptor path
    that is never actually read (an explicit `box_center` bypasses
    `_compute_receptor_centroid` entirely, and receptor preparation
    itself is separately mocked in those tests) -- checking only at the
    point of actual use preserves that, exactly mirroring this
    project's own established `identify_receptor_bound_ligand`
    (`receptor_ligand_extraction.py`) and `read_reference_coordinates`
    (`reference_box.py`), which received the identical fix at their own
    point of use for the other two box modes.
    """

    path = Path(path)
    if not path.exists():
        raise FileMissingError(
            f"{role} not found: '{path}'.",
            fix_suggestion="Check the path is correct and the file exists.",
        )
    if not path.is_file():
        raise FileMissingError(
            f"{role} path is not a file: '{path}'.",
            fix_suggestion="Point this at a receptor/ligand FILE, not a directory.",
        )
    if not os.access(path, os.R_OK):
        raise FileMissingError(
            f"{role} exists but is not readable (permission denied): '{path}'.",
            fix_suggestion=f"Check its read permissions, e.g. `chmod +r '{path}'`.",
        )


def _compute_receptor_centroid(receptor_path: Path) -> tuple[float, float, float]:
    """
    Default docking-box center when `--box-center` is not given: the
    real coordinate centroid of the receptor's own ATOM/HETATM records
    -- the same "receptor-centroid-derived" default the docking-
    execution input/preparation audit validated end-to-end
    (EV-PREP-010's real Vina run against `Final.pdbqt`).
    """

    #
    # DD-060B: reached only when box_center/autobox_ligand are both
    # unset -- the default, most common box mode, and the exact
    # scenario a real, reproduced bug was found in: a missing/typo'd
    # receptor previously reached the raw `open()` below and raised an
    # unhandled `FileNotFoundError`, never a clean Dock2MD error.
    #
    _require_readable_file(receptor_path, role="Receptor")
    total = [0.0, 0.0, 0.0]
    count = 0
    with Path(receptor_path).open("r", encoding="utf-8", errors="ignore") as handle:
        for line in handle:
            if line[:6].strip() not in ("ATOM", "HETATM"):
                continue
            try:
                total[0] += float(line[PDB_X])
                total[1] += float(line[PDB_Y])
                total[2] += float(line[PDB_Z])
                count += 1
            except ValueError:
                continue

    if count == 0:
        raise DockingRunnerError(
            f"'{receptor_path}' carries no parseable ATOM/HETATM records -- "
            "cannot derive a default docking-box center. Pass --box-center "
            "explicitly."
        )
    return (total[0] / count, total[1] / count, total[2] / count)
