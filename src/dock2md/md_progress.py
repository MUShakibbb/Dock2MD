"""
md_progress.py

DD-069 amendment (2026-08-10): an out-of-process, read-only intra-stage
progress/ETA monitor for `dock2md md run`. Distinct in kind from what
DD-069's original decision rejected -- see the amendment text in
`docs/DESIGN_DECISIONS.md` for the full argument. In short: this reads
the structured, fixed-format numeric "Step / Time" block GROMACS writes
periodically into every `{stage}.log` file (at an interval,
`nstenergy`, that Dock2MD itself sets -- `mdp_generator.py`), not
mdrun's free-text, per-version-varying prose. The planned extent
(`nsteps`/`dt`) comes from the stage's own generated `.mdp`, also
written by Dock2MD. No subprocess is invoked, no simulation state is
touched, and nothing here is called from `simulation_engine.py`.

No new dependency, matching `progress.py`'s own stated discipline.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import json
import os
import re
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Optional, Sequence

_STEP_TIME_RE = re.compile(
    r"^\s*Step\s+Time\s*\r?\n\s*(?P<step>\d+)\s+(?P<time>[-+0-9.eE]+)\s*$",
    re.MULTILINE,
)
_FINISHED_RE = re.compile(r"Finished mdrun on rank")
_LOG_OPENED_RE = re.compile(
    r"^(?:Log file opened on\b|Restarting from checkpoint\b|.*:-\)\s+GROMACS\s+-\s+gmx mdrun\b)",
    re.MULTILINE,
)
_PERFORMANCE_RE = re.compile(r"^Performance:\s+(?P<ns_per_day>[-+0-9.eE]+)", re.MULTILINE)
_NSTEPS_RE = re.compile(r"^nsteps\s*=\s*(?P<nsteps>-?\d+)", re.MULTILINE)
_DT_RE = re.compile(r"^dt\s*=\s*(?P<dt>[-+0-9.eE]+)", re.MULTILINE)

# EM stages report a step budget, not a physical-time target (DD-063C:
# `nsteps` is a convergence budget the stage may finish under). Every
# other v1/v2 stage is time-based. Named explicitly rather than
# inferred, so a future stage name never silently gets the wrong kind.
_STEP_BUDGET_STAGES = frozenset({"em", "minimize"})


def parse_last_step_time(log_text: str) -> Optional[tuple[int, float]]:
    """
    The LAST "Step / Time" block in `log_text`, as (step, time_ps).

    Deliberately the last, not the first: an mdrun `-cpi` continuation
    appends to the existing `.log` rather than overwriting it, so an
    early block can be left over from before a checkpoint restart.
    Returns None if no such block exists yet (a stage whose mdrun has
    not reached its first `nstenergy`-step boundary).
    """

    matches = list(_STEP_TIME_RE.finditer(log_text))
    if not matches:
        return None
    last = matches[-1]
    return int(last.group("step")), float(last.group("time"))


def is_stage_finished(log_text: str) -> bool:
    """
    GROMACS's own real completion marker, not an inferred one.

    DD-512: an appended continuation log (e.g. `dock2md md extend` running
    `mdrun -cpi` in append mode) retains an earlier leg's `Finished mdrun on
    rank` line near the top while a new leg is actively writing below it.
    A stage is finished only if a `Finished mdrun on rank` marker appears
    AFTER both the last `Step / Time` block and the last `Log file opened on`
    header.
    """

    finished_matches = list(_FINISHED_RE.finditer(log_text))
    if not finished_matches:
        return False
    last_finished_pos = finished_matches[-1].start()

    step_matches = list(_STEP_TIME_RE.finditer(log_text))
    if step_matches and step_matches[-1].start() > last_finished_pos:
        return False

    opened_matches = list(_LOG_OPENED_RE.finditer(log_text))
    if opened_matches and opened_matches[-1].start() > last_finished_pos:
        return False

    return True


def parse_reported_performance_ns_per_day(log_text: str) -> Optional[float]:
    """The real, measured `Performance: ... ns/day` line mdrun writes
    at the end of a finished stage (the last match when a log has been
    appended by `-cpi` continuation)."""

    matches = list(_PERFORMANCE_RE.finditer(log_text))
    if not matches:
        return None
    return float(matches[-1].group("ns_per_day"))


def read_extended_planned_steps(workspace: Path, stage: str) -> Optional[int]:
    """
    DD-512: if `md.extensions.json` records extension leg(s) for `stage`,
    return the target total step count (`to_steps`) of the latest leg so
    `md progress` reports honest progress against the extended target while
    leaving the frozen `sim/<stage>.mdp` untouched.
    """

    ext_path = Path(workspace) / "md.extensions.json"
    if not ext_path.is_file():
        return None
    try:
        doc = json.loads(ext_path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None
    if not isinstance(doc, dict) or doc.get("production_stage") != stage:
        return None
    legs = doc.get("legs")
    if not isinstance(legs, list) or not legs:
        return None
    last_leg = legs[-1]
    if isinstance(last_leg, dict) and isinstance(last_leg.get("to_steps"), int):
        return int(last_leg["to_steps"])
    return None


def read_planned_stage_extent(mdp_text: str) -> Optional[tuple[int, Optional[float]]]:
    """(nsteps, dt_ps) from a stage's own generated `.mdp` text.
    `dt_ps` is None for EM stages -- a real Dock2MD-generated EM
    `.mdp` (`emtol`/`emstep`) never carries a `dt` line, since EM has
    no integration timestep. Returns None only if `nsteps` itself is
    absent (should not happen for a Dock2MD-generated `.mdp`, but this
    module never assumes a file it did not write)."""

    nsteps_match = _NSTEPS_RE.search(mdp_text)
    if nsteps_match is None:
        return None
    dt_match = _DT_RE.search(mdp_text)
    dt_ps = float(dt_match.group("dt")) if dt_match is not None else None
    return int(nsteps_match.group("nsteps")), dt_ps


def is_process_alive(pid: int) -> bool:
    """Stdlib-only liveness check (no `psutil` dependency)."""

    if sys.platform == "win32":
        from .run_engine.termination import _win32_is_alive

        return _win32_is_alive(pid)
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return False
    except PermissionError:
        return True  # exists, just not owned by us
    return True


def detect_active_stage(sim_dir: Path, stage_order: Sequence[str]) -> Optional[str]:
    """
    The latest stage in `stage_order` whose `.log` exists in `sim_dir`
    and has not yet reached GROMACS's own "Finished mdrun on rank"
    marker. Returns None if every stage in `stage_order` is either
    absent or already finished (nothing currently in flight).
    """

    active: Optional[str] = None
    for stage in stage_order:
        log_path = sim_dir / f"{stage}.log"
        if not log_path.exists():
            continue
        text = log_path.read_text(encoding="utf-8", errors="replace")
        if not is_stage_finished(text):
            active = stage
    return active


def openmm_workspace_evidence(
    workspace: Path, sim_dir: Path, stage_names: Sequence[str],
) -> Optional[str]:
    """
    DD-418: why `workspace` is an OpenMM run, or None if nothing says so.

    Everything above reads GROMACS's `{stage}.log`/`.mdp`, which the OpenMM
    engine never writes, so on an OpenMM workspace `detect_active_stage`
    finds nothing and "no stage in progress" would be reported for a
    running job. Two signs, in order: the `engine` the run recorded in
    `md.ledger.run_provenance.json` when it started (DD-325; written once,
    before the first stage), and, for a record older than that key, OpenMM's
    own stage files (`*.state.csv`, `*.chk`) in a `sim/` holding no stage
    `.log`. A workspace holds one engine's files (a resume across engines is
    refused), so either sign is enough.
    """

    provenance_path = workspace / "md.ledger.run_provenance.json"
    try:
        recorded = json.loads(provenance_path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        recorded = None
    if isinstance(recorded, dict):
        effective = recorded.get("effective_config")
        if isinstance(effective, dict) and effective.get("engine") == "openmm":
            return f"{provenance_path.name} records engine: openmm"

    if any((sim_dir / f"{stage}.log").exists() for stage in stage_names):
        return None
    openmm_files = sorted(
        path.name for pattern in ("*.state.csv", "*.chk") for path in sim_dir.glob(pattern)
    )
    if openmm_files:
        return f"sim/ holds OpenMM stage files ({', '.join(openmm_files)}) and no stage .log"
    return None


@dataclass(frozen=True)
class StageProgress:
    stage: str
    kind: str  # "time_based" or "step_budget"
    finished: bool
    current_step: Optional[int]
    current_time_ps: Optional[float]
    planned_steps: Optional[int]
    planned_time_ps: Optional[float]
    progress_fraction: Optional[float]
    rate_ns_per_day: Optional[float]
    rate_is_measured: bool  # True: GROMACS's own reported Performance line
    eta_seconds: Optional[float]
    confidence: str  # "unknown", "low", "moderate"
    process_alive: Optional[bool]


def compute_stage_progress(
    stage: str,
    log_text: str,
    mdp_text: str,
    *,
    prior_sample: Optional[tuple[float, float]] = None,  # (time_ps, wall_clock_seconds)
    wall_clock_now: Optional[float] = None,
    pid: Optional[int] = None,
    planned_steps_override: Optional[int] = None,
) -> StageProgress:
    """
    One honest snapshot of a single stage's progress. Never fabricates
    a number it cannot support: a missing input degrades `confidence`
    or leaves a field `None` rather than guessing.
    """

    kind = "step_budget" if stage in _STEP_BUDGET_STAGES else "time_based"
    finished = is_stage_finished(log_text)
    process_alive = is_process_alive(pid) if pid is not None else None

    step_time = parse_last_step_time(log_text)
    current_step, current_time_ps = step_time if step_time is not None else (None, None)

    extent = read_planned_stage_extent(mdp_text)
    planned_steps, dt_ps = extent if extent is not None else (None, None)
    if planned_steps_override is not None and planned_steps_override > 0:
        planned_steps = planned_steps_override
    planned_time_ps = (
        planned_steps * dt_ps if planned_steps is not None and dt_ps is not None else None
    )
    del dt_ps  # only used to compute planned_time_ps, above

    progress_fraction: Optional[float] = None
    if kind == "step_budget":
        if current_step is not None and planned_steps:
            progress_fraction = min(1.0, current_step / planned_steps)
    else:
        if current_time_ps is not None and planned_time_ps:
            progress_fraction = min(1.0, current_time_ps / planned_time_ps)
    if finished:
        progress_fraction = 1.0

    rate_ns_per_day: Optional[float] = None
    rate_is_measured = False
    confidence = "unknown"

    if finished:
        measured = parse_reported_performance_ns_per_day(log_text)
        if measured is not None:
            rate_ns_per_day = measured
            rate_is_measured = True
            confidence = "moderate"
    elif (
        kind == "time_based"
        and prior_sample is not None
        and wall_clock_now is not None
        and current_time_ps is not None
    ):
        prior_time_ps, prior_wall = prior_sample
        d_time_ps = current_time_ps - prior_time_ps
        d_wall_s = wall_clock_now - prior_wall
        if d_wall_s > 0 and d_time_ps >= 0:
            ns_per_second = (d_time_ps / 1000.0) / d_wall_s
            rate_ns_per_day = ns_per_second * 86400.0
            confidence = "low"

    eta_seconds: Optional[float] = None
    if (
        not finished
        and kind == "time_based"
        and rate_ns_per_day is not None
        and rate_ns_per_day > 0
        and current_time_ps is not None
        and planned_time_ps is not None
    ):
        remaining_ns = (planned_time_ps - current_time_ps) / 1000.0
        eta_seconds = max(0.0, (remaining_ns / rate_ns_per_day) * 86400.0)

    return StageProgress(
        stage=stage, kind=kind, finished=finished,
        current_step=current_step, current_time_ps=current_time_ps,
        planned_steps=planned_steps, planned_time_ps=planned_time_ps,
        progress_fraction=progress_fraction,
        rate_ns_per_day=rate_ns_per_day, rate_is_measured=rate_is_measured,
        eta_seconds=eta_seconds, confidence=confidence, process_alive=process_alive,
    )


def format_stage_progress(progress: StageProgress) -> str:
    """Human-readable rendering matching the format the investigation
    memo proposed -- never prints a number the dataclass left as
    `None`."""

    lines = [f"Stage: {progress.stage}"]

    if progress.kind == "step_budget":
        if progress.progress_fraction is not None:
            lines.append(f"Progress: {progress.progress_fraction * 100:.1f}% of step budget")
        else:
            lines.append("Progress: unknown (no Step/Time data yet)")
        if progress.current_step is not None and progress.planned_steps is not None:
            lines.append(f"Steps: {progress.current_step:,} / {progress.planned_steps:,}")
    else:
        if progress.progress_fraction is not None:
            lines.append(f"Progress: {progress.progress_fraction * 100:.1f}%")
        else:
            lines.append("Progress: unknown (no Step/Time data yet)")
        if progress.current_time_ps is not None and progress.planned_time_ps is not None:
            lines.append(
                f"Simulation: {progress.current_time_ps:.1f} / {progress.planned_time_ps:.1f} ps"
            )

    if progress.finished:
        lines.append("Status: finished")
    elif progress.process_alive is False:
        lines.append("Status: NOT RUNNING (process not found -- reading may be stale)")

    if progress.rate_ns_per_day is not None:
        label = "measured" if progress.rate_is_measured else "estimated"
        lines.append(f"Rate: {progress.rate_ns_per_day:.2f} ns/day ({label})")

    if progress.eta_seconds is not None:
        hours, remainder = divmod(int(progress.eta_seconds), 3600)
        minutes = remainder // 60
        lines.append(f"Stage ETA: ~{hours}h {minutes}m")

    lines.append(f"ETA confidence: {progress.confidence}")

    return "\n".join(lines)
