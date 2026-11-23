"""
md_ledger.py

DD-067: the per-compound MD ledger DD-063E decision 3 named --
per-compound stage-transition/checkpoint-lineage detail, distinct from
`RunManifest.md_stage`'s run-level aggregates (DD-067's own extension
of DD-063E's provenance decision). Mirrors `interactions.summary.csv`'s
established real pattern exactly (`resume.py`): one appendable CSV row
per (compound, stage) transition, `status` column drives resume,
`RunProvenance`-style config-mismatch-refusal on `--resume`, a
malformed trailing row (a real, expected symptom of a mid-write crash)
is discarded rather than refusing the whole resume.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import csv
from pathlib import Path
from typing import Optional

_FIELDNAMES = (
    "compound_id", "stage", "status", "coordinate_path", "checkpoint_path",
    "wall_seconds", "exit_code", "timestamp_utc",
)

_TERMINAL_STATUSES = frozenset({"completed", "failed"})

# DD-076: a "running" row is written once at the START of a stage's
# `mdrun` invocation -- not terminal, and never treated as "completed"
# by any reader below. Its presence as a stage's LAST row (no
# subsequent "completed"/"failed" row for that same stage) is the real
# signal an external kill (SIGKILL/walltime/OOM/reboot) left behind,
# since a killed process never reaches the code path that writes a
# terminal row. Multiple "running" rows may accumulate for one stage
# across repeated interruptions -- each superseded by the next attempt,
# never deleted, keeping the ledger append-only and auditable (DD-076's
# frozen "logical progress, not process executions" decision).
_RUNNING_STATUS = "running"


class MDLedgerWriter:
    """
    Appends one real row per (compound, stage) transition as
    `SimulationEngine` completes it -- never buffers a whole run's rows
    in memory and writes at the end, so a crash mid-run still leaves a
    real, readable partial ledger (the same resumability property
    `interactions.summary.csv` already has).
    """

    def __init__(self, path: Path):
        self.path = Path(path)
        is_new = not self.path.exists()
        self.path.parent.mkdir(parents=True, exist_ok=True)
        self._handle = self.path.open("a", newline="", encoding="utf-8")
        self._writer = csv.DictWriter(self._handle, fieldnames=_FIELDNAMES)
        if is_new:
            self._writer.writeheader()
            self._handle.flush()

    def write_row(
        self, *, compound_id: str, stage: str, status: str,
        coordinate_path: Optional[Path], checkpoint_path: Optional[Path],
        wall_seconds: float, exit_code: int, timestamp_utc: str,
    ) -> None:
        self._writer.writerow({
            "compound_id": compound_id, "stage": stage, "status": status,
            "coordinate_path": str(coordinate_path) if coordinate_path else "",
            "checkpoint_path": str(checkpoint_path) if checkpoint_path else "",
            "wall_seconds": wall_seconds, "exit_code": exit_code,
            "timestamp_utc": timestamp_utc,
        })
        self._handle.flush()

    def close(self) -> None:
        self._handle.close()

    def __enter__(self) -> "MDLedgerWriter":
        return self

    def __exit__(self, *exc_info) -> None:
        self.close()


def _read_valid_rows(ledger_path: Path) -> list[dict]:
    """
    Shared row-loading/tolerance logic for both read functions below --
    a malformed trailing row (a real, expected mid-write-crash symptom)
    is discarded without error; a malformed row anywhere else is a real
    corruption, never silently tolerated.
    """

    path = Path(ledger_path)
    if not path.exists():
        return []

    with path.open("r", newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        rows = list(reader)

    valid_rows: list[dict] = []
    for i, row in enumerate(rows):
        is_last = i == len(rows) - 1
        if None in row or any(v is None for v in row.values()):
            if is_last:
                continue
            raise ValueError(
                f"'{path}' has a malformed row that is not the last row -- "
                "this file appears corrupted beyond the single-trailing-row "
                "crash pattern resume tolerates.",
            )
        valid_rows.append(row)
    return valid_rows


def read_completed_compound_stages(ledger_path: Path) -> dict[str, set[str]]:
    """
    Returns `{compound_id: {completed_stage, ...}}` for every TERMINAL
    row already present -- mirrors `resume.read_completed_candidates`
    exactly: `failed` rows are excluded (a failed stage must be
    re-attempted on resume, never silently treated as done).
    """

    completed: dict[str, set[str]] = {}
    for row in _read_valid_rows(ledger_path):
        if row.get("status") != "completed":
            continue
        compound_id = row.get("compound_id")
        stage = row.get("stage")
        if not compound_id or not stage:
            continue
        completed.setdefault(compound_id, set()).add(stage)
    return completed


def read_last_completed_timestamps(ledger_path: Path, compound_id: str) -> dict[str, str]:
    """
    `{stage: timestamp_utc}` of the LAST `completed` row of each stage of `compound_id`.

    DD-327 (a): a stage record is bound to the ledger row that made the stage restorable by this
    timestamp, which the stage runner writes into both, so a record left by another run of the
    stage (a different configuration, an older checkout) is never restored.
    """

    stamps: dict[str, str] = {}
    for row in _read_valid_rows(ledger_path):
        if row.get("status") == "completed" and row.get("compound_id") == compound_id and row.get("stage"):
            stamps[row["stage"]] = row.get("timestamp_utc", "")
    return stamps


def read_last_completed_state(
    ledger_path: Path, compound_id: str,
) -> Optional[tuple[str, Path, Optional[Path]]]:
    """
    DD-069: for one compound, the LAST `completed` row's (stage,
    coordinate_path, checkpoint_path) -- read directly from the
    ledger's own recorded columns, never re-derived by guessing a
    `<workspace>/<stage>.gro` path. Returns `None` if no stage has
    completed for this compound. "Last" means last in the ledger's own
    real write order (rows are appended in the real order
    `SimulationEngine` completed each stage), which is always
    `_STAGE_ORDER` order for any one compound since stages only ever
    run sequentially.
    """

    last: Optional[tuple[str, Path, Optional[Path]]] = None
    for row in _read_valid_rows(ledger_path):
        if row.get("status") != "completed" or row.get("compound_id") != compound_id:
            continue
        stage = row.get("stage")
        coordinate_path = row.get("coordinate_path") or None
        checkpoint_path = row.get("checkpoint_path") or None
        if not stage or not coordinate_path:
            continue
        last = (stage, Path(coordinate_path), Path(checkpoint_path) if checkpoint_path else None)
    return last


def read_interrupted_stage(ledger_path: Path, compound_id: str) -> Optional[str]:
    """
    DD-076: the one stage, if any, whose LAST row for `compound_id` shows that it started and was
    cut off, with no later row for that same stage. Two shapes of that:

    * `"running"`: `dock2md` itself was killed (or the host went down) before it could write a terminal
      row. The original DD-076 case.
    * `"failed"` with an exit code BELOW `-1`: `dock2md` stayed alive and saw `mdrun` killed by a signal
      (`-9` is `SIGKILL`, which is what the out-of-memory killer sends). `-1` is not one: it is the
      ledger's placeholder for "no exit code" (a stage that failed before any command ran, such as a
      missing binary, and every OpenMM failure, which runs in-process and writes `-1`), and only
      `SIGHUP` would be lost by excluding it. Continuing those would replay a failure that no
      checkpoint can recover from. F-G4 / DD-396: this was
      treated as an ordinary failure, so `--resume` restarted the stage from its first step and ignored
      a valid checkpoint, discarding everything the stage had computed. A positive exit code is a
      failure `mdrun` reported itself (including its graceful stop after `SIGTERM`, which exits 1 and
      cannot be told apart from an error), and stays a failure.

    Returns `None` if no such stage exists (a fresh start, or every attempted stage already reached a
    terminal status). Stages only ever run sequentially for one compound, so at most one stage is ever
    cut off at a time; if more than one is somehow found, the first encountered in ledger write order is
    returned rather than raising, since a stale abandoned row is a real, tolerated ledger state (DD-076's
    own append-only design), not corruption. Whether a continuation is then possible is decided where it
    is attempted: it needs the stage's own `.tpr` and `.cpt`, and falls back to a full restart without
    them or when `mdrun -cpi` fails.
    """

    last_by_stage: dict[str, tuple[str, str]] = {}
    for row in _read_valid_rows(ledger_path):
        if row.get("compound_id") != compound_id:
            continue
        stage = row.get("stage")
        status = row.get("status")
        if not stage or not status:
            continue
        last_by_stage[stage] = (status, str(row.get("exit_code", "")))

    for stage, (status, exit_code) in last_by_stage.items():
        if status == _RUNNING_STATUS:
            return stage
        if status == "failed":
            try:
                if int(exit_code) < -1:
                    return stage
            except ValueError:
                continue
    return None
