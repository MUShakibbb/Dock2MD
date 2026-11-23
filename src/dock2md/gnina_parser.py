"""
gnina_parser.py

Native GNINA PDBQT docking-output parsing.

Real-fixture-audited facts this module encodes directly (real GNINA
v1.1 CPU-only self-run against the established CID 3152 fixture -- see
the Smina/GNINA architecture-audit report):

* GNINA's ATOM/HETATM/MODEL/ENDMDL grammar is byte-structurally
  identical to Vina/Smina's -- confirmed empirically: Dock2MD's
  existing `DockingPoseParser` parses a real GNINA output file's
  atoms/coordinates correctly, unmodified.
* Each pose carries up to THREE separate score REMARK lines:
  `REMARK minimizedAffinity <v>` (lower_is_better, kcal/mol),
  `REMARK CNNscore <v>` (higher_is_better, unitless, 0-1 range),
  `REMARK CNNaffinity <v>` (higher_is_better, unitless).
* Confirmed empirically that these three terms genuinely disagree with
  each other in rank (real 5-pose run: CNNscore ranks 1>2>3>4>5
  monotonically; minimizedAffinity does NOT follow that order at all;
  CNNaffinity disagrees with CNNscore's own order between modes 3/4)
  -- they are independent metrics, not rescaled versions of one
  another.
* Confirmed empirically that raw `MODEL` order matches CNNscore rank
  by GNINA's own default behavior, NOT minimizedAffinity rank. Because
  which score is "primary" is a user choice (see `GNINA_SCORE_NAMES`),
  and raw order is only ever guaranteed to match ONE of the three,
  Dock2MD NEVER trusts raw `MODEL` order for GNINA -- ranking is
  always computed explicitly against whichever score is selected as
  primary, exactly mirroring rDock's `_rank_file` approach. This keeps
  `--pose N`'s meaning ("Nth best pose") consistent regardless of
  which `--gnina-score` is active, rather than silently depending on
  an unrelated flag.

This is NOT a docking-execution layer -- no `gnina` binary is ever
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
from dataclasses import dataclass
from pathlib import Path

from .docking_scores import DockingScoreRecord, ScoreScanFailure
from .exceptions import DockingScoreError, FileParsingError
from .models import DockingScore, ScoreDirection
from .parser import CompoundIdentity, DockingPoseParser, discover_pdbqt_files

logger = logging.getLogger(__name__)

# Real REMARK tags confirmed against real GNINA v1.1 output.
REMARK_MINIMIZED_AFFINITY = "minimizedAffinity"
REMARK_CNNSCORE = "CNNscore"
REMARK_CNNAFFINITY = "CNNaffinity"

GNINA_SCORE_NAMES = (REMARK_MINIMIZED_AFFINITY, REMARK_CNNSCORE, REMARK_CNNAFFINITY)

DEFAULT_GNINA_PRIMARY_SCORE = REMARK_CNNSCORE

_SCORE_DIRECTIONS = {
    REMARK_MINIMIZED_AFFINITY: ScoreDirection.LOWER_IS_BETTER,
    REMARK_CNNSCORE: ScoreDirection.HIGHER_IS_BETTER,
    REMARK_CNNAFFINITY: ScoreDirection.HIGHER_IS_BETTER,
}

_SCORE_UNITS = {
    REMARK_MINIMIZED_AFFINITY: "kcal/mol",
    #
    # CNNscore/CNNaffinity are GNINA-internal CNN outputs -- no
    # official evidence establishes a physical-units claim (CNNscore
    # is a 0-1 classifier-style confidence; CNNaffinity is a predicted
    # affinity-like value of unconfirmed units) -- `None` rather than
    # an unjustified claim, same discipline as rDock's SCORE.
    #
    REMARK_CNNSCORE: None,
    REMARK_CNNAFFINITY: None,
}


def discover_gnina_files(path: Path) -> list[Path]:
    """Same PDBQT discovery as Vina/Smina -- GNINA writes the identical extension."""

    return discover_pdbqt_files(path)


def identify_gnina_file(path: Path) -> str:
    """Same filename-based identity as Vina/Smina (a redundant `REMARK
    Name = <id>` line is also present in real GNINA output, but
    filename identity already works and needs no change)."""

    return CompoundIdentity.from_docking_filename(path)


def _validate_primary_score(primary_score: str) -> str:
    if primary_score not in GNINA_SCORE_NAMES:
        raise ValueError(
            f"gnina primary score must be one of {GNINA_SCORE_NAMES}, "
            f"got '{primary_score}'."
        )
    return primary_score


def _gnina_score(name: str, value: float) -> DockingScore:
    return DockingScore(
        engine="gnina", name=name, value=value,
        direction=_SCORE_DIRECTIONS[name], units=_SCORE_UNITS[name],
    )


@dataclass(frozen=True, slots=True)
class _GninaModelScores:
    model_number: int
    values: dict[str, float]  # e.g. {"minimizedAffinity": -11.9, "CNNscore": 0.957, ...}


def _scan_gnina_file_models(path: Path) -> list[_GninaModelScores]:
    """
    Lightweight, atom-parsing-free scan collecting all three possible
    score REMARK lines per MODEL block. A MODEL missing ALL three
    terms is a scan failure for the whole file; a MODEL missing only
    some terms (e.g. `--cnn_scoring none` disables CNN terms) is
    tolerated here -- whether that is acceptable is decided later, at
    primary-score selection time (raises there if the chosen primary
    is absent).
    """

    blocks: list[_GninaModelScores] = []
    current_pose = 1
    current_values: dict[str, float] = {}
    has_model = False
    in_model = True

    def _flush(pose_number: int, values: dict[str, float]) -> None:
        if not values:
            raise DockingScoreError(
                f"No parseable score REMARK line found for pose "
                f"{pose_number} in '{path}' (expected one or more of "
                f"{GNINA_SCORE_NAMES})."
            )
        blocks.append(_GninaModelScores(model_number=pose_number, values=dict(values)))

    with path.open("r", encoding="utf-8") as handle:
        for line in handle:
            record_type = line[:6].strip()

            if record_type == "MODEL":
                if has_model:
                    _flush(current_pose, current_values)
                has_model = True
                try:
                    current_pose = int(line.split()[1])
                except (IndexError, ValueError):
                    current_pose += 1
                current_values = {}
                in_model = True
                continue

            if record_type == "ENDMDL":
                in_model = False
                continue

            if in_model and line.startswith("REMARK"):
                tokens = line.split()
                if len(tokens) == 3 and tokens[1] in GNINA_SCORE_NAMES:
                    try:
                        current_values[tokens[1]] = float(tokens[2])
                    except ValueError:
                        # Issue #566: never seen in real GNINA output (it writes numbers), but if it
                        # happens the value is left out of that pose; say so, so a missing score is
                        # not mistaken for a run made with CNN scoring disabled.
                        logger.warning(
                            "'%s': MODEL %s: the %s value %r is not a number and is left out.",
                            path, current_pose, tokens[1], tokens[2],
                        )
                continue

    if has_model:
        _flush(current_pose, current_values)
    else:
        _flush(1, current_values)

    if not blocks:
        raise DockingScoreError(f"No docking pose/score found in '{path}'.")

    return blocks


def _rank_gnina_file(path: Path, primary_score: str) -> list[tuple[int, int, dict[str, float]]]:
    """
    Returns `(pose_number, model_number, values)` tuples, ranked
    best-first by `primary_score` (ties broken by original MODEL
    order), regardless of raw file order -- see module docstring for
    why this is mandatory rather than conditional.
    """

    _validate_primary_score(primary_score)
    blocks = _scan_gnina_file_models(path)

    missing = [b.model_number for b in blocks if primary_score not in b.values]
    if missing:
        raise DockingScoreError(
            f"'{path}': primary score '{primary_score}' not found for "
            f"MODEL(s) {missing} -- this GNINA output may have been "
            f"generated with CNN scoring disabled (--cnn_scoring none) "
            f"if the primary score is CNNscore/CNNaffinity, or its value "
            f"did not parse as a number (see the preceding warning)."
        )

    direction = _SCORE_DIRECTIONS[primary_score]
    sign = 1.0 if direction == ScoreDirection.LOWER_IS_BETTER else -1.0

    ordered = sorted(
        enumerate(blocks),
        key=lambda item: (sign * item[1].values[primary_score], item[0]),
    )

    return [
        (rank, block.model_number, block.values)
        for rank, (_original_index, block) in enumerate(ordered, start=1)
    ]


def scan_gnina_scores(
    paths: list[Path], primary_score: str = DEFAULT_GNINA_PRIMARY_SCORE,
) -> tuple[list[DockingScoreRecord], list[ScoreScanFailure]]:
    #
    # Validated ONCE, upfront -- an invalid `primary_score` is a run-
    # level configuration error (the same value applies to every file
    # in `paths`), not a per-file data problem, so it must fail fast
    # rather than being silently caught and reported as N identical
    # per-file `ScoreScanFailure`s.
    #
    _validate_primary_score(primary_score)

    records: list[DockingScoreRecord] = []
    failures: list[ScoreScanFailure] = []

    for path in paths:
        try:
            identifier = identify_gnina_file(path)
            ranked = _rank_gnina_file(path, primary_score)
            for pose_number, model_number, values in ranked:
                raw_scores = {k: v for k, v in values.items() if k != primary_score}
                records.append(DockingScoreRecord(
                    identifier=identifier, docking_file=path, pose=pose_number,
                    score=_gnina_score(primary_score, values[primary_score]),
                    score_source="gnina_pdbqt",
                    raw_scores=raw_scores or None,
                    model_number=model_number,
                ))
        except Exception as exc:
            failures.append(ScoreScanFailure(docking_file=path, message=str(exc)))
            logger.warning("GNINA score scan failed for '%s': %s", path, exc)

    return records, failures


def parse_gnina_pose(path: Path, pose_number: int, primary_score: str = DEFAULT_GNINA_PRIMARY_SCORE):
    """
    `pose_number` is a RANK (1 = best per `primary_score`), never the
    raw file's own MODEL number -- see module docstring.
    """

    ranked = _rank_gnina_file(path, primary_score)
    match = next((r for r in ranked if r[0] == pose_number), None)
    if match is None:
        raise FileParsingError(
            f"Pose {pose_number} not found in '{path}' ({len(ranked)} pose(s) available)."
        )
    _rank, model_number, values = match

    parsed = DockingPoseParser().parse(path, model_number)
    parsed.score = _gnina_score(primary_score, values[primary_score])
    return parsed
