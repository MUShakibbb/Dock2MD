"""
smina_parser.py

Native Smina PDBQT docking-output parsing.

Real-fixture-audited facts this module encodes directly (real
self-run Smina 2020.12.10 against the established CID 3152 fixture --
see the Smina/GNINA architecture-audit report):

* Smina's ATOM/HETATM/MODEL/ENDMDL grammar is byte-structurally
  identical to Vina's -- confirmed empirically: Dock2MD's existing
  `DockingPoseParser` parses a real Smina output file's atoms/
  coordinates correctly, unmodified.
* The only real difference is the score line: `REMARK minimizedAffinity
  <value>` (3 whitespace tokens), not Vina's `REMARK VINA RESULT:
  <value> ...` (4+ tokens).
* Raw `MODEL` order IS rank order for Smina, confirmed empirically (5
  real modes: -11.75, -11.55, -11.20, -10.56, -10.53 -- already
  descending). No re-ranking is needed, unlike rDock or GNINA (see
  `gnina_parser.py`) -- Smina's own output convention already matches
  Vina's "MODEL number is rank" guarantee.

This is NOT a docking-execution layer -- no `smina` binary is ever
invoked here, only pre-existing output is read.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import logging
from pathlib import Path
from typing import Optional

from .docking_scores import DockingScoreRecord, ScoreScanFailure
from .exceptions import DockingScoreError, FileParsingError
from .models import DockingScore, ScoreDirection
from .parser import CompoundIdentity, DockingPoseParser, discover_pdbqt_files

logger = logging.getLogger(__name__)

MINIMIZED_AFFINITY_PREFIX = "REMARK minimizedAffinity"


def discover_smina_files(path: Path) -> list[Path]:
    """Same PDBQT discovery as Vina -- Smina writes the identical extension."""

    return discover_pdbqt_files(path)


def identify_smina_file(path: Path) -> str:
    """Same filename-based identity as Vina -- confirmed sufficient (a
    redundant `REMARK  Name = <id>` line is also present in real Smina
    output, but filename identity already works and needs no change)."""

    return CompoundIdentity.from_docking_filename(path)


def _parse_minimized_affinity(line: str) -> Optional[float]:
    """
    `REMARK minimizedAffinity <value>` -- 3 whitespace tokens (value at
    index 2), unlike Vina's 4+-token `REMARK VINA RESULT:` line (value
    at index 3). Confirmed against real Smina output.
    """

    try:
        return float(line.split()[2])
    except (IndexError, ValueError):
        return None


def _smina_score(value: float) -> DockingScore:
    return DockingScore(
        engine="smina", name="minimizedAffinity", value=value,
        direction=ScoreDirection.LOWER_IS_BETTER, units="kcal/mol",
    )


def _scan_smina_file_scores(path: Path) -> list[tuple[int, float]]:
    """
    Lightweight, atom-parsing-free scan mirroring
    `docking_scores.py::scan_pdbqt_file_scores`'s structure exactly,
    substituting the minimizedAffinity REMARK recognition for Vina's.
    Returns (model_number, score_value) pairs in file order (already
    rank order for Smina -- see module docstring).
    """

    records: list[tuple[int, float]] = []
    current_pose = 1
    current_score: Optional[float] = None
    has_model = False
    in_model = True

    def _flush(pose_number: int, score: Optional[float]) -> None:
        if score is None:
            raise DockingScoreError(
                f"No parseable minimizedAffinity score found for pose "
                f"{pose_number} in '{path}'."
            )
        records.append((pose_number, score))

    with path.open("r", encoding="utf-8") as handle:
        for line in handle:
            record_type = line[:6].strip()

            if record_type == "MODEL":
                if has_model:
                    _flush(current_pose, current_score)
                has_model = True
                try:
                    current_pose = int(line.split()[1])
                except (IndexError, ValueError):
                    current_pose += 1
                current_score = None
                in_model = True
                continue

            if record_type == "ENDMDL":
                in_model = False
                continue

            if line.startswith(MINIMIZED_AFFINITY_PREFIX):
                if in_model:
                    current_score = _parse_minimized_affinity(line)
                continue

    if has_model:
        _flush(current_pose, current_score)
    else:
        _flush(1, current_score)

    if not records:
        raise DockingScoreError(f"No docking pose/score found in '{path}'.")

    return records


def scan_smina_scores(
    paths: list[Path],
) -> tuple[list[DockingScoreRecord], list[ScoreScanFailure]]:
    records: list[DockingScoreRecord] = []
    failures: list[ScoreScanFailure] = []

    for path in paths:
        try:
            identifier = identify_smina_file(path)
            for pose_number, value in _scan_smina_file_scores(path):
                records.append(DockingScoreRecord(
                    identifier=identifier, docking_file=path, pose=pose_number,
                    score=_smina_score(value), score_source="smina_pdbqt",
                ))
        except Exception as exc:
            failures.append(ScoreScanFailure(docking_file=path, message=str(exc)))
            logger.warning("Smina score scan failed for '%s': %s", path, exc)

    return records, failures


def parse_smina_pose(path: Path, pose_number: int):
    """
    `pose_number` is the file's own `MODEL` number directly (no
    re-ranking -- confirmed empirically that Smina's raw MODEL order
    already is rank order). Reuses `DockingPoseParser` entirely for
    atom/coordinate parsing (confirmed identical grammar to Vina); only
    the score is re-derived here, since `DockingPoseParser` only
    recognizes Vina's own REMARK line and would otherwise leave
    `score=None`.
    """

    parsed = DockingPoseParser().parse(path, pose_number)

    matches = [v for p, v in _scan_smina_file_scores(path) if p == pose_number]
    if not matches:
        raise FileParsingError(f"Pose {pose_number} not found in '{path}'.")

    parsed.score = _smina_score(matches[0])
    return parsed
