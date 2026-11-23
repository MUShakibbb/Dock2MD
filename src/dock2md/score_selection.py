"""
score_selection.py

Pure docking-score selection-policy logic over normalized
`DockingScoreRecord` candidates: absolute cutoff, top-percent, top-N,
at either compound-level or pose-level granularity, with deterministic
tie handling. No file I/O for reading scores, no PDBQT/CSV knowledge --
see `docking_scores.py` for discovery/normalization. This module only
decides, given records already in memory, which ones are selected and
why; it also owns writing the `--scores-output` audit CSV, since that
file's rows are exactly this module's own selection results.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import csv
import json
import math
from dataclasses import dataclass
from pathlib import Path
from typing import Optional

from .validation import require_positive_int
from .docking_scores import DockingScoreRecord
from .models import DockingScore, ScoreDirection

SELECTION_UNITS = ("compound", "pose")

# Controlled selection_reason vocabulary -- never free-form prose.
REASON_SELECTED_NO_FILTER = "selected_no_filter"
REASON_SELECTED_MANIFEST = "selected_manifest"
REASON_SELECTED_CUTOFF = "selected_cutoff"
REASON_REJECTED_CUTOFF = "rejected_cutoff"
REASON_SELECTED_TOP_PERCENT = "selected_top_percent"
REASON_REJECTED_TOP_PERCENT = "rejected_top_percent"
REASON_SELECTED_TOP_N = "selected_top_n"
REASON_REJECTED_TOP_N = "rejected_top_n"
REASON_REJECTED_NONBEST_COMPOUND_POSE = "rejected_nonbest_compound_pose"


# ==========================================================
# Selection Result
# ==========================================================


@dataclass(frozen=True, slots=True)
class ScoredSelection:
    """One record's selection outcome -- always paired with its record."""

    record: DockingScoreRecord
    selection_unit: str
    selected: bool
    selection_reason: str


# ==========================================================
# Sorting / Tie Handling
# ==========================================================


def _require_homogeneous_score_direction(records: list[DockingScoreRecord]) -> None:
    """
    Ranking/cutoff only means something if every candidate's score is
    oriented the same way. Never silently rank/compare scores whose
    directions disagree -- raise instead. With only Vina implemented,
    every record here always shares one direction today; this guards
    the invariant explicitly so a future second engine can never
    silently corrupt ranking by mixing directions in one batch.
    """

    directions = {r.score.direction for r in records}
    if len(directions) > 1:
        raise ValueError(
            "Mixed score directions in one selection batch: "
            f"{sorted(d.value for d in directions)}. Ranking/cutoff "
            "across incompatible score directions is not supported."
        )


def _within_cutoff(score: DockingScore, cutoff: float) -> bool:
    if score.direction == ScoreDirection.LOWER_IS_BETTER:
        return score.value <= cutoff
    return score.value >= cutoff


def passes_absolute_threshold(score: DockingScore, threshold: float) -> bool:
    """
    Public wrapper around `_within_cutoff` for DD-024's streaming
    execution gate (see `run_engine.py`): a genuinely streaming
    pipeline decides each candidate independently against a fixed,
    engine-aware threshold as it arrives, never `--top-percent`/
    `--top-n` (which require the full candidate population upfront --
    DD-024's own rationale, unchanged). Reuses the exact same
    direction-aware comparison the batch `--score-cutoff` path already
    uses, rather than a second, parallel implementation.
    """

    return _within_cutoff(score, threshold)


def _sort_key(record: DockingScoreRecord) -> tuple[float, str, int]:
    """
    Deterministic total order: the record's own normalized score,
    oriented so ascending sort always means "better first" regardless
    of `score.direction` -- lower_is_better sorts ascending on the raw
    value; higher_is_better sorts ascending on the NEGATED value
    (equivalent to ranking best-first by descending raw value) -- then
    identifier ascending, then pose ascending. One shared definition of
    "better", used both to pick each compound's best-scoring
    representative pose and to rank candidates for top-percent/top-N.
    """

    sign = 1.0 if record.score.direction == ScoreDirection.LOWER_IS_BETTER else -1.0
    return (sign * record.score.value, record.identifier, record.pose)


def top_percent_count(candidate_count: int, percent: float) -> int:
    """
    ceil(candidate_count * percent / 100) -- if at least one candidate
    exists and percent > 0, at least one candidate is always selected.
    """

    if candidate_count <= 0:
        return 0

    return math.ceil(candidate_count * percent / 100)


# ==========================================================
# Selection Engine
# ==========================================================


def _best_pose_per_compound(
    records: list[DockingScoreRecord],
) -> dict[str, DockingScoreRecord]:
    best: dict[str, DockingScoreRecord] = {}

    for record in records:
        current = best.get(record.identifier)
        if current is None or _sort_key(record) < _sort_key(current):
            best[record.identifier] = record

    return best


def _rank_and_split(
    records: list[DockingScoreRecord],
    *,
    cutoff: Optional[float],
    top_percent: Optional[float],
    top_n: Optional[int],
) -> tuple[set[tuple[str, int]], str, str]:
    """
    Applies exactly one active policy to `records` (already the
    correct candidate set -- either all pose records, or one
    representative per compound). Returns (selected_keys,
    selected_reason, rejected_reason).
    """

    ordered = sorted(records, key=_sort_key)

    if cutoff is not None:
        selected_keys = {r.key for r in ordered if _within_cutoff(r.score, cutoff)}
        return selected_keys, REASON_SELECTED_CUTOFF, REASON_REJECTED_CUTOFF

    if top_percent is not None:
        if not (0 < top_percent <= 100):
            raise ValueError(
                f"--top-percent must satisfy 0 < value <= 100, got {top_percent}."
            )
        count = top_percent_count(len(ordered), top_percent)
        selected_keys = {r.key for r in ordered[:count]}
        return selected_keys, REASON_SELECTED_TOP_PERCENT, REASON_REJECTED_TOP_PERCENT

    # DD-132: rule owned by validation.require_positive_int. Here a value
    # is REQUIRED -- unlike RunConfig below, where None means "not requested".
    require_positive_int("--top-n", top_n, allow_none=False)

    count = min(top_n, len(ordered))
    selected_keys = {r.key for r in ordered[:count]}
    return selected_keys, REASON_SELECTED_TOP_N, REASON_REJECTED_TOP_N


def select_records(
    records: list[DockingScoreRecord],
    *,
    selection_unit: str = "compound",
    cutoff: Optional[float] = None,
    top_percent: Optional[float] = None,
    top_n: Optional[int] = None,
    manifest_mode: bool = False,
) -> list[ScoredSelection]:
    """
    The one selection entry point, covering every documented case:

    * No policy active (no cutoff/top_percent/top_n): every record is
      selected, tagged `selected_manifest` if `manifest_mode` (a
      --scores-input run with no active filter -- the CSV IS the job
      list) or `selected_no_filter` otherwise (plain PDBQT scan, no
      filter, --scores-output requested purely for audit purposes).
      No compound-level collapsing happens in this branch at all.

    * Policy active, selection_unit="pose": cutoff/top-percent/top-N
      applied directly to every record.

    * Policy active, selection_unit="compound": each identifier's
      single best-scoring (per `score.direction`, tie-break by lowest
      pose) record becomes that compound's representative;
      cutoff/top-percent/top-N is applied only to representatives;
      every non-representative record is rejected with
      `rejected_nonbest_compound_pose` regardless of its own score.

    Exactly one of cutoff/top_percent/top_n may be given (mutual
    exclusivity is enforced by the caller's config validation; this
    function does not re-derive "no policy" from more than one being
    None simultaneously in a conflicting way).
    """

    if selection_unit not in SELECTION_UNITS:
        raise ValueError(
            f"selection_unit must be one of {SELECTION_UNITS}, got {selection_unit!r}."
        )

    _require_homogeneous_score_direction(records)

    active_policies = [p for p in (cutoff, top_percent, top_n) if p is not None]
    if len(active_policies) > 1:
        raise ValueError(
            "--score-cutoff, --top-percent, and --top-n are mutually exclusive."
        )

    if not active_policies:
        reason = REASON_SELECTED_MANIFEST if manifest_mode else REASON_SELECTED_NO_FILTER
        return [
            ScoredSelection(r, selection_unit, True, reason)
            for r in sorted(records, key=lambda r: r.key)
        ]

    if selection_unit == "pose":
        candidates = list(records)
        non_candidates: list[DockingScoreRecord] = []
    else:
        best_by_identifier = _best_pose_per_compound(records)
        best_keys = {r.key for r in best_by_identifier.values()}
        candidates = [r for r in records if r.key in best_keys]
        non_candidates = [r for r in records if r.key not in best_keys]

    selected_keys, selected_reason, rejected_reason = _rank_and_split(
        candidates, cutoff=cutoff, top_percent=top_percent, top_n=top_n,
    )

    results: list[ScoredSelection] = []

    for record in candidates:
        selected = record.key in selected_keys
        reason = selected_reason if selected else rejected_reason
        results.append(ScoredSelection(record, selection_unit, selected, reason))

    for record in non_candidates:
        results.append(ScoredSelection(
            record, selection_unit, False, REASON_REJECTED_NONBEST_COMPOUND_POSE,
        ))

    results.sort(key=lambda sr: sr.record.key)

    return results


# ==========================================================
# Score Audit CSV Output (--scores-output)
# ==========================================================


SCORE_AUDIT_FIELDNAMES = (
    "identifier", "docking_file", "pose",
    "docking_engine", "score_name", "score_value", "score_direction", "score_units",
    "score_source", "raw_scores", "selection_unit", "selected", "selection_reason",
)


def write_score_audit_csv(selections: list[ScoredSelection], path: Path) -> None:
    """
    One row per normalized score record surviving --pose restriction
    (selected and rejected alike) -- the full audited candidate set,
    distinct from interactions.csv/interactions.summary.csv, which
    only ever reflect jobs that were actually attempted.

    `score_value` (renamed from the former Vina-only `vina_score`, the
    second-engine checkpoint's schema migration) plus
    `docking_engine`/`score_name`/`score_direction`/`score_units` make
    every candidate's score provenance fully explicit regardless of
    which engine produced it -- never implicit in a Vina-specific
    column name. `score_source` records HOW the record was discovered
    (scanned vs. CSV-manifest-supplied), a different axis from
    `docking_engine`. `raw_scores` (JSON object, blank when the record
    has none) additively preserves every other raw score term an
    engine's own output exposed alongside the selected primary score
    (e.g. GNINA's non-primary CNNscore/CNNaffinity/minimizedAffinity
    terms) -- audit-only, never read by selection logic.
    """

    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)

    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=SCORE_AUDIT_FIELDNAMES)
        writer.writeheader()

        for selection in sorted(selections, key=lambda s: s.record.key):
            record = selection.record
            writer.writerow({
                "identifier": record.identifier,
                "docking_file": record.docking_file,
                "pose": record.pose,
                "docking_engine": record.score.engine,
                "score_name": record.score.name,
                "score_value": record.score.value,
                "score_direction": record.score.direction.value,
                "score_units": record.score.units,
                "score_source": record.score_source,
                "raw_scores": json.dumps(record.raw_scores) if record.raw_scores else "",
                "selection_unit": selection.selection_unit,
                "selected": selection.selected,
                "selection_reason": selection.selection_reason,
            })
