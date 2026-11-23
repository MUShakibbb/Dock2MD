"""
docking_scores.py

Normalized docking-score discovery for Dock2MD: a lightweight
AutoDock Vina PDBQT score scanner and a strict score-manifest CSV
reader, both producing the same `DockingScoreRecord` representation,
plus docking-file resolution for CSV-sourced records.

Deliberately does NOT implement any selection policy (cutoff/top-
percent/top-N/compound-vs-pose) -- see `score_selection.py` for that.
This module is pure discovery/normalization/I/O: reading real files
and producing/validating `DockingScoreRecord` objects, nothing else.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import csv
import logging
import math
from dataclasses import dataclass
from pathlib import Path
from typing import Optional

from .exceptions import DockingScoreError
from .models import DockingScore, ScoreDirection
from .parser import CompoundIdentity, parse_vina_result_score

logger = logging.getLogger(__name__)


SCORE_SOURCE_PDBQT = "pdbqt"
SCORE_SOURCE_CSV = "csv"

SCORE_CSV_REQUIRED_FIELDNAMES = ("identifier", "docking_file", "pose", "score_value")


def _is_finite(value: float) -> bool:
    return not (math.isnan(value) or math.isinf(value))


def _vina_score(value: float) -> DockingScore:
    """
    The one place a raw Vina affinity float becomes a normalized,
    engine-labeled `DockingScore` -- only Vina is implemented in this
    checkpoint, so `engine`/`direction`/`units` are always these same
    literals here, never inferred or user-supplied.
    """

    return DockingScore(
        engine="vina", name="vina_affinity", value=value,
        direction=ScoreDirection.LOWER_IS_BETTER, units="kcal/mol",
    )


# ==========================================================
# Normalized Score Record
# ==========================================================


@dataclass(frozen=True, slots=True)
class DockingScoreRecord:
    """
    One normalized (identifier, pose) docking-score candidate, however
    it was discovered. `score` is always a validated, finite
    `DockingScore` -- never a placeholder for a missing or malformed
    value; a record that couldn't produce one never gets constructed
    at all (see the scanner/CSV reader below).

    `score_source` records HOW the record was discovered (`"pdbqt"`
    scanned vs. `"csv"` manifest-supplied) -- a different axis than
    `score.engine` (WHICH docking engine produced the score), never
    conflated with it.

    `docking_file` is a real, existing file path for PDBQT-sourced
    records (the scanner only ever reads real files), but for CSV-
    sourced records it is the CSV's `docking_file` value AS GIVEN,
    not yet resolved/verified against the actual docking input --
    that resolution is deliberately deferred to only the records that
    survive selection (see `resolve_docking_file` and
    `interactions_engine.py`), so rejected candidates never pay for
    filesystem resolution they don't need.
    """

    identifier: str
    docking_file: Path
    pose: int
    score: DockingScore
    score_source: str
    #
    # Optional, additive: every other raw score term an engine's own
    # output exposed alongside the one chosen as `score` (e.g. GNINA's
    # CNNscore/CNNaffinity/minimizedAffinity, when only one of the
    # three was selected as primary). `None` for every engine that
    # exposes only one score (Vina/Smina/rDock/rxDock) -- this field
    # exists as an auditable provenance record (surfaced in
    # `docking_scores.csv`, see `write_score_audit_csv`), AND is read by
    # representative-pose/cohort selection (`ranking.gnina_term_value`,
    # called from `_record_metric_value`) whenever the declared
    # `primary_metric` is a GNINA term other than this record's own
    # `score.name` (DD-186 corrected this comment after finding it
    # contradicted the code it sits beside). Deliberately kept off
    # `DockingScore` itself, which stays a single-score object -- see
    # DD-031.
    #
    raw_scores: Optional[dict[str, float]] = None
    #
    # DD-096: the exact source property/tag name that produced `score`,
    # when an engine's own output format names it explicitly (e.g. GOLD's
    # `Gold.PLP.Fitness` SD tag) -- distinct from `score.name` (the SHORT
    # scoring-function label, e.g. "PLP"). `None` for every engine whose
    # score has no such explicit source-property name (Vina/Smina/GNINA/
    # rDock/AutoDock4/Glide all keep this `None`, unchanged). Audit-only,
    # like `raw_scores`/`container_entry` -- never read by ranking/
    # selection logic.
    #
    score_property: Optional[str] = None
    #
    # DD-096: engine version discovered directly FROM the output file
    # itself (e.g. GOLD's own per-pose `Gold.Version` SD tag), never
    # from probing an installed binary -- distinct from
    # `RunStageDetail.engine_version` (DD-062B), which IS a binary
    # probe and only applies to engines Dock2MD actually executes.
    # `None` for every engine that doesn't embed its own version in
    # its output (every engine but GOLD, unchanged).
    #
    engine_version: Optional[str] = None
    #
    # Provenance-only mirror of `DockingUnit.entry_index` (see
    # models.py) -- `None` for every currently implemented (file-
    # backed) engine, unchanged. A future container-backed engine's
    # `scan_scores()` populates this so a selected record can be
    # traced back to its exact source entry inside the container file
    # when reconstruction resolves it. Never read by ranking/cutoff/
    # selection logic, exactly like `raw_scores`.
    #
    container_entry: Optional[int] = None
    #
    # DD-502: physical MODEL number inside a multi-model PDBQT when the
    # engine reorders poses by score (e.g. GNINA ranks by primary_score so
    # rank `pose=1` may correspond to `MODEL 2`). `None` when `pose` already
    # equals the physical MODEL number (Vina/Smina).
    #
    model_number: Optional[int] = None

    @property
    def key(self) -> tuple[str, int]:
        return (self.identifier, self.pose)


@dataclass(frozen=True, slots=True)
class ScoreScanFailure:
    """One docking file that failed lightweight score scanning."""

    docking_file: Path
    message: str


# ==========================================================
# PDBQT Score Scanner
# ==========================================================


def scan_pdbqt_file_scores(path: Path) -> list[DockingScoreRecord]:
    """
    Lightweight scan of one AutoDock Vina-style docking PDBQT file:
    reads only MODEL / 'REMARK VINA RESULT:' / ENDMDL lines, one pass,
    no ATOM/HETATM coordinate parsing at all -- no reconstruction, no
    RDKit, no reference-SDF parsing, no PubChem, no PLIP. Produces one
    `DockingScoreRecord` per pose found in the file.

    Identifier resolution reuses `CompoundIdentity.from_docking_filename`
    (the one implementation used everywhere else in Dock2MD for
    docking-output identity) -- never duplicated here.

    A pose with no parseable/finite Vina score is a scan failure for
    this file (raised, not silently dropped or given a placeholder
    value) -- callers isolate this per file via `scan_pdbqt_scores`.
    """

    identifier = CompoundIdentity.from_docking_filename(path)
    records: list[DockingScoreRecord] = []

    current_pose = 1
    current_score: Optional[float] = None
    has_model = False

    #
    # True whenever a REMARK line should be honored: inside an open
    # MODEL/ENDMDL bracket, or before the first MODEL is ever seen at
    # all (matching DockingPoseParser's "no MODEL wrapper -> the whole
    # file is pose 1" fallback). A REMARK line appearing AFTER an
    # ENDMDL but before the next MODEL is malformed-file noise that
    # must never silently overwrite the score of the pose that just
    # closed.
    #
    in_model = True

    def _flush(pose_number: int, score: Optional[float]) -> None:
        if score is None:
            raise DockingScoreError(
                f"No parseable Vina score found for pose {pose_number} in '{path}'."
            )
        if not _is_finite(score):
            raise DockingScoreError(
                f"Non-finite Vina score ({score}) for pose {pose_number} in '{path}'."
            )
        records.append(DockingScoreRecord(
            identifier=identifier,
            docking_file=path,
            pose=pose_number,
            score=_vina_score(score),
            score_source=SCORE_SOURCE_PDBQT,
        ))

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

            if line.startswith("REMARK VINA RESULT:"):
                if in_model:
                    current_score = parse_vina_result_score(line)
                continue

    if has_model:
        _flush(current_pose, current_score)
    else:
        #
        # No MODEL wrapper at all -- a single-pose file, same fallback
        # convention `DockingPoseParser` already uses elsewhere.
        #
        _flush(1, current_score)

    if not records:
        raise DockingScoreError(f"No docking pose/score found in '{path}'.")

    return records


def scan_pdbqt_scores(
    paths: list[Path],
) -> tuple[list[DockingScoreRecord], list[ScoreScanFailure]]:
    """
    Scan every docking file independently. One malformed file never
    stops the scan of the rest -- the same per-item fault isolation
    principle already used throughout Dock2MD's batch processing.
    """

    records: list[DockingScoreRecord] = []
    failures: list[ScoreScanFailure] = []

    for path in paths:
        try:
            records.extend(scan_pdbqt_file_scores(path))
        except Exception as exc:
            failures.append(ScoreScanFailure(docking_file=path, message=str(exc)))
            logger.warning("Score scan failed for '%s': %s", path, exc)

    return records, failures


# ==========================================================
# Score CSV Input (Manifest)
# ==========================================================


def _parse_score_pose(value: str, row_number: int) -> int:
    try:
        pose = int(str(value).strip())
    except (TypeError, ValueError):
        raise DockingScoreError(
            f"Malformed pose value {value!r} at row {row_number}."
        )

    if pose <= 0:
        raise DockingScoreError(
            f"pose must be >= 1, got {pose} at row {row_number}."
        )

    return pose


def _parse_score_vina(value: str, row_number: int) -> float:
    text = str(value).strip()

    if not text:
        raise DockingScoreError(f"Blank score_value at row {row_number}.")

    try:
        score = float(text)
    except ValueError:
        raise DockingScoreError(
            f"Non-numeric score_value {value!r} at row {row_number}."
        )

    if not _is_finite(score):
        raise DockingScoreError(
            f"Non-finite score_value {value!r} at row {row_number}."
        )

    return score


def read_score_csv(
    path: Path,
    *,
    default_engine: str = "vina",
    default_score_name: str = "vina_affinity",
    default_direction: ScoreDirection = ScoreDirection.LOWER_IS_BETTER,
    default_units: Optional[str] = "kcal/mol",
) -> list[DockingScoreRecord]:
    """
    Strict score-manifest reader for `--scores-input`.

    Schema/integrity errors invalidate the ENTIRE manifest (raised
    immediately, not isolated per row): top-percent/top-N ranking
    depends on a trustworthy, complete candidate set, so a malformed
    row silently dropped would silently change what "top 20%" means
    for every other row. Docking-file resolution failures are NOT
    included here -- those are isolated per selected job, later (see
    `resolve_docking_file` and `interactions_engine.py`), consistent
    with how every other per-compound failure in Dock2MD is isolated.

    Required columns: identifier, docking_file, pose, score_value.
    Optional columns: docking_engine, score_name, score_direction,
    score_units -- if present (e.g. a previously-written
    `--scores-output` CSV reused as `--scores-input`, per-engine
    provenance already populated), each row's own values are used
    verbatim; any of the four missing from the header, or blank on a
    given row, falls back to the `default_*` parameters (the active
    run's engine adapter, supplied by the caller) -- a plain hand-
    written manifest with only the four required columns is still
    valid and is labeled with the active engine's own defaults, never
    silently mislabeled under a different engine's name.
    """

    path = Path(path)

    with path.open("r", newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        fieldnames = reader.fieldnames or []

        missing = [f for f in SCORE_CSV_REQUIRED_FIELDNAMES if f not in fieldnames]
        if missing:
            raise DockingScoreError(
                f"Score CSV '{path}' is missing required column(s): {missing}."
            )

        seen: dict[tuple[str, int], DockingScoreRecord] = {}
        records: list[DockingScoreRecord] = []

        for row_number, row in enumerate(reader, start=2):  # header is row 1
            identifier = str(row["identifier"]).strip()
            if not identifier:
                raise DockingScoreError(f"Blank identifier at row {row_number}.")

            docking_file_value = str(row["docking_file"]).strip()
            if not docking_file_value:
                raise DockingScoreError(f"Blank docking_file at row {row_number}.")

            pose = _parse_score_pose(row["pose"], row_number)
            score_value = _parse_score_vina(row["score_value"], row_number)

            engine = str(row.get("docking_engine") or "").strip() or default_engine
            score_name = str(row.get("score_name") or "").strip() or default_score_name
            units_raw = row.get("score_units")
            units = str(units_raw).strip() if units_raw not in (None, "") else default_units

            direction_raw = str(row.get("score_direction") or "").strip()
            if direction_raw:
                try:
                    direction = ScoreDirection(direction_raw)
                except ValueError:
                    raise DockingScoreError(
                        f"Unrecognized score_direction {direction_raw!r} at "
                        f"row {row_number} (expected one of "
                        f"{[d.value for d in ScoreDirection]})."
                    )
            else:
                direction = default_direction

            try:
                score = DockingScore(
                    engine=engine, name=score_name, value=score_value,
                    direction=direction, units=units,
                )
            except ValueError as exc:
                raise DockingScoreError(f"Row {row_number}: {exc}") from exc

            record = DockingScoreRecord(
                identifier=identifier,
                docking_file=Path(docking_file_value),
                pose=pose,
                score=score,
                score_source=SCORE_SOURCE_CSV,
            )

            key = (identifier, pose)

            if key in seen:
                previous = seen[key]
                if (previous.docking_file, previous.score.value) == (record.docking_file, record.score.value):
                    raise DockingScoreError(
                        f"Duplicate identical record for identifier "
                        f"'{identifier}' pose {pose} at row {row_number} "
                        "(same docking_file and score_value as an earlier row)."
                    )
                raise DockingScoreError(
                    f"Conflicting duplicate record for identifier "
                    f"'{identifier}' pose {pose} at row {row_number}: "
                    f"('{previous.docking_file}', {previous.score.value}) vs "
                    f"('{record.docking_file}', {score_value})."
                )

            seen[key] = record
            records.append(record)

    return records


# ==========================================================
# Docking-File Resolution (CSV-Sourced Records Only)
# ==========================================================


def resolve_docking_file(value: Path | str, candidate_files: list[Path]) -> Path:
    """
    Resolve a score-CSV's `docking_file` value to exactly one real
    docking PDBQT file discovered under the user-supplied -d/--docking
    input.

    Basename matching is the one mechanism used, regardless of
    whether the CSV value looked relative or absolute: the docking
    input Dock2MD was actually pointed at is the authoritative source
    of what counts as a legitimate docking file for this run -- the
    CSV's `docking_file` column only identifies WHICH discovered file
    a record refers to, it never grants access to an arbitrary path
    outside that set. This is a deliberate policy choice (see the
    design report), not an oversight.

    Raises `DockingScoreError` for zero matches or more than one
    (ambiguous) match -- never silently selects the first filesystem
    hit.
    """

    basename = Path(value).name
    matches = [f for f in candidate_files if f.name == basename]

    if not matches:
        raise DockingScoreError(
            f"docking_file '{value}' does not match any docking file "
            "discovered under the supplied -d/--docking input."
        )

    if len(matches) > 1:
        raise DockingScoreError(
            f"docking_file '{value}' matches more than one discovered "
            f"docking file ({[str(m) for m in matches]}); ambiguous."
        )

    return matches[0]
