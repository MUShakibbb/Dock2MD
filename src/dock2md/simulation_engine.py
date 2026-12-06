"""
simulation_engine.py

DD-067: `SimulationEngine` -- real `gmx grompp`/`mdrun` orchestration,
one stage at a time, gated by DD-063C's stage-progression criteria
(ExecutionPolicy/ExecutionPlan, DD-066). GROMACS performs the
simulation; this module only orchestrates it (Implementation
Replacement Principle) -- never reimplements minimization, integration,
or checkpoint semantics.

Real findings from manual verification (all confirmed via real,
hands-on `gmx mdrun` runs against a real, solvated ~104,000-atom
system before this module was written, not assumed)
-------------------------------------------------------------
* **The "current authoritative state" handoff is real and non-uniform**
  (DD-063C item (4), re-confirmed here, not just transcribed from the
  design entry): a real `integrator=steep` (EM) run produced NO `.cpt`
  file at all, even after completing; a real `integrator=md` (NVT) run
  DID produce a real `.cpt` at completion. This confirms EM carries no
  meaningful velocity/thermostat state to checkpoint -- the EM->NVT
  handoff uses coordinates (`.gro`) only, while NVT->NPT and
  NPT->production hand off coordinates AND checkpoint jointly.
* **EM's real convergence text, confirmed for BOTH outcomes, not
  assumed from GROMACS documentation alone:** a real, deliberately
  step-limited run produced `"Steepest Descents did not converge to
  Fmax < 1000 in 201 steps."`; a real, sufficiently-budgeted run against
  the identical system produced `"Steepest Descents converged to
  Fmax < 1000 in 1547 steps"`. Both exact strings (including the
  presence/absence of a trailing period, which regex matching here does
  not depend on) were observed directly, in the real `.log` file GROMACS
  writes at `<deffnm>.log` -- parsed from there, not from captured
  stdout, since the log persists as a real artifact regardless of how
  the subprocess was invoked.

Thread count is never hardcoded here
-------------------------------------------------------------
Per explicit, repeated project-wide instruction: `-nt` is never given a
Dock2MD-authored default. `nt_override`, when the caller supplies one,
is passed through verbatim (the caller's own deployment/environment
choice); the common case (`None`) lets `mdrun` use its own default
thread detection.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import json
import logging
import os
import re
import signal
import subprocess
import sys
import threading
import time
import dataclasses
from dataclasses import dataclass, field
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Optional

from .docking_runner import resolve_binary
from .exceptions import AnalysisError, DockingRunnerError, SimulationError, SimulationInterrupted
from .execution_policy import GromacsExecutionPlan, GromacsExecutionPlanV2, _STAGES_V2_CANONICAL
from .force_field_policy import ForceFieldPolicy
from .md_ledger import MDLedgerWriter, read_last_completed_timestamps
from .md_equilibration_evidence import assess_stage
from .md_provenance_capture import (
    PBC_STATE_RAW_MDRUN,
    build_system_composition,
    file_sha256,
    parse_protonation_states,
    recorded_mdp_parameters,
)
from .mdp_generator import generate_mdp, generate_mdp_v2, resolve_stage_settings, resolve_stage_settings_v2
from .preparation_engine import PreparedSystem
from .preparation_engine import gmx_version as _probe_gmx_version
from .run_manifest import MDStageDetail
from .topology_merge import extract_ligand_residue_name

# Settings keys `_stage_settings` (execution_policy.py) always derives
# from `force_field_policy.py`'s table, never from the user-declared
# protocol -- used here to split `derived_parameters` into what the
# scientist declared vs. what Dock2MD computed (DD-063C's authorship
# split, made explicit per stage for the manifest rather than left
# implicit in the settings dict alone).
# DD-136 addendum: derived STRUCTURALLY from `ForceFieldPolicy`'s own
# fields rather than listed by hand.
#
# The hand-written list this replaces named three keys and was correct
# until DD-136 added a fourth (`cutoff_nm`). Nothing failed: the new
# key simply fell through to the `user_declared` side and PROVENANCE.md
# began reporting a force-field-derived cutoff as a value the scientist
# had chosen -- a provenance document confidently attributing the wrong
# authorship, which is worse than omitting it. Because the settings
# dict and this policy object are the same two halves of DD-063C's
# authorship split, membership can be asked of the dataclass itself, so
# any future policy field is classified correctly the day it is added.
_DOCK2MD_DERIVED_KEYS = frozenset(f.name for f in dataclasses.fields(ForceFieldPolicy))

_log = logging.getLogger(__name__)

_STAGE_ORDER = ("em", "nvt", "npt", "production")

_EM_CONVERGED_RE = re.compile(r"converged to Fmax < [\d.eE+-]+ in (\d+) steps")
_EM_NOT_CONVERGED_RE = re.compile(r"did not converge to Fmax < [\d.eE+-]+ in (\d+) steps")
_MAX_FORCE_RE = re.compile(r"Maximum force\s*=\s*([\d.eE+-]+)")

# DD-268: GROMACS's own dynamical integrators (its `EI_DYNAMICS` set).
# Any other `integrator` value (`steep`, `cg`, `l-bfgs`, `nm`, `tpi`,
# ...) is non-dynamical and gets the minimisation device flags. An
# absent `integrator` line means GROMACS's default, `md`.
_DYNAMICAL_INTEGRATORS = frozenset({"md", "md-vv", "md-vv-avek", "sd", "sd1", "bd", "mimic"})
_INTEGRATOR_RE = re.compile(r"^\s*integrator\s*=\s*([^\s;]+)", re.MULTILINE | re.IGNORECASE)


def _is_dynamical_integrator(mdp_text: str) -> bool:
    match = _INTEGRATOR_RE.search(mdp_text)
    if match is None:
        return True
    return match.group(1).lower().replace("_", "-") in _DYNAMICAL_INTEGRATORS


# DD-063C: "near-universal criteria safe to freeze with a documented
# default -- EM/Fmax convergence is essentially field-universal
# practice" -- same real value already used in every `.mdp` this
# project has generated (DD-064C/DD-064D/DD-065/DD-066).
_DEFAULT_EM_FMAX_THRESHOLD = 1000.0


@dataclass(frozen=True, slots=True)
class StageExecutionRecord:
    """One real command's outcome -- exit code, wall time, never mocked."""

    stage: str
    label: str
    command: str
    exit_code: int
    wall_seconds: float


@dataclass(slots=True)
class AuthoritativeState:
    """
    DD-063C item (4): the "current authoritative state" pointer.
    `checkpoint_path` is `None` after EM (confirmed real: a real EM run
    produces no `.cpt` at all) -- populated for NVT/NPT/production
    (confirmed real: a real `integrator=md` run always writes one at
    completion).
    """

    coordinate_path: Path
    checkpoint_path: Optional[Path] = None


@dataclass
class SimulationRun:
    """
    DD-063E's frozen shape: `SimulationEngine`'s own authored
    orchestration record -- deliberately mutable/accumulating (unlike
    `PreparedSystem`'s immutability), since it represents a growing
    history across a simulation's lifetime, not one frozen input handed
    downstream once. `produced_artifacts` never owns file contents,
    only references (path + which stage produced it + whether it is
    currently authoritative).
    """

    authoritative_state: Optional[AuthoritativeState] = None
    checkpoint_lineage: list[dict] = field(default_factory=list)
    stage_status: dict[str, str] = field(default_factory=dict)
    produced_artifacts: list[dict] = field(default_factory=list)
    commands_executed: list[StageExecutionRecord] = field(default_factory=list)
    # DD-076: stages that reached completion via a real `mdrun -cpi`
    # continuation of an interrupted attempt, rather than a fresh
    # grompp+mdrun from the prior stage's final state -- real
    # provenance ("this trajectory is one continuous run" vs. "restarted
    # from scratch"), surfaced to `RunManifest` via `build_md_stage_detail`.
    continued_stages: list[str] = field(default_factory=list)
    # DD-137: {stage: {mdp key: effective value}} -- the settings
    # actually IN FORCE for each stage, read from the `mdout.mdp` that
    # `gmx grompp` itself writes. This is not a copy of the `.mdp`
    # Dock2MD generated: it additionally contains every key Dock2MD
    # never wrote and therefore inherited a GROMACS default for
    # (`fourierspacing`, `pme-order`, `lincs-order`, `nstcomm`,
    # `nstenergy`, ...), which is exactly the class of parameter a
    # Methods section is expected to state and this project could not
    # previously report.
    effective_mdp: dict[str, dict] = field(default_factory=dict)
    # DD-150: {stage: evidence} -- the half-vs-half convergence
    # assessment of each stage's own `.log`, answering the "has it
    # equilibrated?" question that DD-137's parameter capture does not.
    # Recording what protocol ran and showing that it worked are
    # different claims; this is the second one.
    equilibration_evidence: dict[str, dict] = field(default_factory=dict)
    # DD-327 (a): the completed stages of an earlier invocation whose captured detail above was
    # read back from `stage_records/` instead of being captured by this invocation. A stage a
    # resume reused that is NOT listed here has no record, and the documents say so.
    stages_restored: list[str] = field(default_factory=list)


@dataclass(frozen=True, slots=True)
class ResumePoint:
    """
    DD-069: the one new, deliberately generic entry point for resuming
    an interrupted `run_all_stages` call -- `completed_stages` (read
    from the real MD ledger, never inferred from output-file
    existence, see `md_resume.py`) tells the stage loop which stages to
    skip entirely; `authoritative_state` is the reconstructed state
    (coordinate + checkpoint paths, also read from the ledger's own
    recorded columns) to resume FROM.

    DD-076: `interrupted_stage` is exactly the enrichment this
    dataclass's own docstring anticipated -- the one stage (if any)
    that started (`md_ledger.py`'s `"running"` status) but never
    resolved to `"completed"`/`"failed"`, the real signal an external
    kill left behind. When set, `SimulationEngine` attempts a real
    `mdrun -cpi` continuation for that stage against its own existing
    `.tpr`/`.cpt` pair, instead of restarting it from the prior stage's
    final state. `run_all_stages`'s own signature did not need to
    change to add this.
    """

    completed_stages: frozenset[str]
    authoritative_state: AuthoritativeState
    interrupted_stage: Optional[str] = None


# DD-327 (a): what a stage captures while it runs (DD-137's effective .mdp, DD-150's equilibration
# evidence, the commands and their wall times) is written beside the stage's outputs when the stage
# completes, so that a later `--resume`, which skips the stage, can describe it in the manifest and
# `PROVENANCE.md` instead of omitting it.
_STAGE_RECORDS_DIR = "stage_records"
_STAGE_RECORD_SCHEMA = 1


def _continuation_possible(workspace: Path, remaining: list[str], interrupted_stage: Optional[str]) -> bool:
    """The first stage left is the interrupted one and its own `.tpr` and `.cpt` are there: `mdrun -cpi` reads those, not the previous stage's files."""

    if not remaining or remaining[0] != interrupted_stage:
        return False
    return (Path(workspace) / f"{interrupted_stage}.tpr").exists() and (Path(workspace) / f"{interrupted_stage}.cpt").exists()


def _require_resume_inputs(state: "AuthoritativeState", remaining: list[str], *, continuing: bool = False) -> None:
    """
    F-G2: a resume that still has stages to run starts from the last completed stage's files, so
    they must exist. The ledger says a stage completed; it does not say its files are still there
    (they are removed to free space, or lost with a disk). Without this the next stage's `grompp`
    failed on a missing `-c` file with a message about grompp, not about the resume. A resume with
    nothing left to run (every stage recorded completed, only analysis follows) is not asked for
    these: analysis reads the trajectory, and its own check names a missing one (DD-377). Nor is a
    resume that continues the interrupted stage from its own checkpoint (`continuing`): `mdrun -cpi`
    reads that stage's `.tpr` and `.cpt`, never the previous stage's files, and refusing it would stop
    a resume that works (found in the review of PR #405). If the continuation then fails, the stage
    restarts through `grompp` as before, and a missing starting file fails there as it always did.
    """

    if not remaining or continuing:
        return
    missing = [
        str(path) for path in (state.coordinate_path, state.checkpoint_path)
        if path is not None and not Path(path).exists()
    ]
    if missing:
        raise SimulationError(
            "--resume: the ledger records the stages before '" + remaining[0] + "' as completed, but "
            "the files that stage '" + remaining[0] + "' starts from are not there: "
            + "; ".join(missing) + ". Restore them, or start a fresh run in a new workspace "
            "(a resume does not re-run a stage the ledger calls completed)."
        )


_NSTXOUT_COMPRESSED_RE = re.compile(r"^\s*nstxout[-_]compressed\s*=\s*(-?\d+)", re.MULTILINE)


def _check_stage_outputs(
    stage: str, workspace: Path, mdp_text: str, *, minimization: bool, run: Any,
) -> None:
    """
    F-G1: a stage is `completed` only if the files it is supposed to leave exist and are not empty.

    `mdrun` exiting 0 was the whole test. A stage whose `.gro` or `.log` was missing, or empty, was
    still recorded `completed` with a path to a file that was not there, and `equilibration_evidence`
    came out empty; the next stage, or the analysis, then failed on something else with a message
    that named neither. The files checked are the ones `mdrun -deffnm <stage>` writes for every
    stage (`.gro`, `.log`, `.edr`), the checkpoint for every stage but minimization (`.cpt`, which
    the next stage and a resume read), and the compressed trajectory when the stage's own `.mdp`
    asks for one (`nstxout-compressed` above 0, which is what production sets). The expectation is
    read from the `.mdp` that was used, so a stage that writes no trajectory is not asked for one.

    A pure check: it reads no content, writes nothing and changes no command, `.mdp` or topology.
    A stage that passes it is exactly the stage that was recorded `completed` before.
    """

    required = [f"{stage}.gro", f"{stage}.log", f"{stage}.edr"]
    if not minimization:
        required.append(f"{stage}.cpt")
    match = _NSTXOUT_COMPRESSED_RE.search(mdp_text)
    if match is not None and int(match.group(1)) > 0:
        required.append(f"{stage}.xtc")

    problems = []
    for name in required:
        path = Path(workspace) / name
        if not path.exists():
            problems.append(f"{name} is missing")
        elif path.stat().st_size == 0:
            problems.append(f"{name} is empty")
    if problems:
        run.stage_status[stage] = "failed"
        raise SimulationError(
            f"Stage '{stage}': mdrun exited 0 but its output is not complete ({'; '.join(problems)} "
            f"in '{workspace}'). The stage is recorded as failed rather than completed, so a later "
            "stage or a resume does not build on a file that is not there. If the files were removed "
            "by hand, restore them or start a fresh run in a new workspace."
        )


def _in_run_order(stages, stage_order: tuple) -> list:
    """
    The stages in the order the run executes them. `ResumePoint.completed_stages` is a frozenset,
    whose iteration order is not run order and differs between processes (`PYTHONHASHSEED`); the
    "Stage status" list of `PROVENANCE.md` came back as `nvt, npt, em, production` after a resume.
    A name outside the known sequence keeps its place after it.
    """

    known = [stage for stage in stage_order if stage in stages]
    return known + sorted(stage for stage in stages if stage not in stage_order)


def _stage_record_path(workspace: Path, stage: str) -> Path:
    return Path(workspace) / _STAGE_RECORDS_DIR / f"{stage}.json"


def _discard_stage_record(workspace: Path, stage: str) -> None:
    """
    Called as a stage STARTS. A record left by an earlier run of this stage must not survive to be
    restored if this run fails to write its own, or a resume would describe the wrong run.
    """

    try:
        _stage_record_path(workspace, stage).unlink(missing_ok=True)
    except OSError as exc:  # pragma: no cover - a read-only workspace fails the stage anyway
        _log.warning("Could not remove the stale stage record of '%s' (%s).", stage, exc)


def _write_stage_record(workspace: Path, stage: str, run: Any, completed_at: str) -> None:
    """
    Never raises: a stage that completed must not fail because its record could not be written.

    `completed_at` is the `timestamp_utc` of the stage's `completed` ledger row; the record carries it so
    that a resume can tell it belongs to the run that row describes.
    """

    try:
        payload = {
            "schema": _STAGE_RECORD_SCHEMA,
            "stage": stage,
            "completed_at": completed_at,
            "effective_mdp": run.effective_mdp.get(stage),
            "equilibration_evidence": run.equilibration_evidence.get(stage),
            "commands_executed": [dataclasses.asdict(r) for r in run.commands_executed if r.stage == stage],
            "continued": stage in run.continued_stages,
        }
        path = _stage_record_path(workspace, stage)
        path.parent.mkdir(parents=True, exist_ok=True)
        temp = path.with_name(path.name + ".tmp")
        # Insertion order is kept: the effective-parameter table lists the keys in the order they
        # arrive, and a sorted record would reorder the rows of a restored stage.
        temp.write_text(json.dumps(payload, indent=2, default=str) + "\n", encoding="utf-8")
        os.replace(temp, path)
    except Exception as exc:
        _log.warning("Could not record what stage '%s' captured (%s); a resume will not restate it.", stage, exc)


def _restore_stage_records(
    run: Any, workspace: Path, completed_stages: frozenset, stage_order: tuple,
    ledger_path: Optional[Path] = None, compound_id: Optional[str] = None,
) -> None:
    """
    Read back the record of every completed stage a resume skips, in RUN order (the iteration order
    of a set is not run order, and differs between processes).

    A record is restored only if it is the record of the run the ledger describes: its `completed_at`
    must equal the timestamp of the stage's last `completed` ledger row. With no ledger to check it
    against, nothing is restored. A stage whose record holds no effective `.mdp` is not restored at
    all, which is the case of a stage completed by a `mdrun -cpi` continuation: no `grompp` ran in the
    invocation that finished it, so nothing captured its parameters, and a record of only the
    continuation's commands would describe part of the stage as the whole. A stage with no usable
    record is left absent, as it was before this change.
    """

    if ledger_path is None or compound_id is None:
        return
    try:
        stamps = read_last_completed_timestamps(ledger_path, compound_id)
    except (OSError, ValueError):
        return
    for stage in stage_order:
        if stage not in completed_stages:
            continue
        try:
            payload = json.loads(_stage_record_path(workspace, stage).read_text(encoding="utf-8"))
            if payload.get("schema") != _STAGE_RECORD_SCHEMA or payload.get("stage") != stage:
                continue
            if not payload.get("completed_at") or payload["completed_at"] != stamps.get(stage):
                continue
            commands = [StageExecutionRecord(**entry) for entry in payload["commands_executed"]]
            effective = payload.get("effective_mdp")
            evidence = payload.get("equilibration_evidence")
            if not isinstance(effective, dict) or not isinstance(evidence, (dict, type(None))):
                continue
        except (OSError, ValueError, KeyError, TypeError):
            continue
        run.effective_mdp[stage] = effective
        if evidence is not None:
            run.equilibration_evidence[stage] = evidence
        run.commands_executed.extend(commands)
        if payload.get("continued"):
            run.continued_stages.append(stage)
        run.stages_restored.append(stage)


class SimulationEngine:
    """
    Real `gmx grompp`/`mdrun` orchestration. Stops immediately on the
    first stage failure (a real subprocess non-zero exit, or a real
    stage-progression-gating criterion not met) -- never silently
    continues to the next stage on an unconverged/failed prior one.
    """

    def __init__(
        self, *,
        gmx_bin: Optional[str] = None,
        timeout: Optional[float] = None,
        nt_override: Optional[int] = None,
        device_flags: tuple[str, ...] = (),
        minimization_device_flags: Optional[tuple[str, ...]] = None,
    ):
        self.gmx_bin = gmx_bin
        self.timeout = timeout
        self.nt_override = nt_override
        # DD-085: real GROMACS `-nb`/`-pme`/`-bonded`/`-update` flag
        # pairs already resolved by `execution_preferences.
        # resolve_gromacs_device` -- empty for `DevicePreference.AUTO`
        # (GROMACS's own device flags already default to `auto`, so
        # passing none at all IS the auto behavior; see that module's
        # own docstring). `SimulationEngine` itself makes no device
        # decisions -- it only appends whatever flags it was handed.
        self.device_flags = device_flags
        # DD-268: the flags for a stage whose integrator is
        # non-dynamical (EM) -- GROMACS refuses `-pme gpu`/`-update gpu`
        # there. `None` keeps the pre-DD-268 behavior (one flag set for
        # every stage), which is exact for AUTO and CPU.
        self.minimization_device_flags = (
            device_flags if minimization_device_flags is None else minimization_device_flags
        )

    def _device_flags_for(self, mdp_text: str) -> list[str]:
        """DD-268: this stage's device flags, chosen by the integrator in
        the stage's own `.mdp` text -- never by the stage's name."""

        if _is_dynamical_integrator(mdp_text):
            return list(self.device_flags)
        return list(self.minimization_device_flags)

    def run_all_stages(
        self, prepared_system: PreparedSystem, plan: GromacsExecutionPlan, workspace: Path,
        *, compound_id: Optional[str] = None, ledger: Optional[MDLedgerWriter] = None,
        resume_from: Optional[ResumePoint] = None,
    ) -> SimulationRun:
        workspace = Path(workspace)
        workspace.mkdir(parents=True, exist_ok=True)
        gmx = self._resolve_gmx()

        run = SimulationRun()
        completed_stages: frozenset[str] = frozenset()
        interrupted_stage: Optional[str] = None

        if resume_from is not None:
            completed_stages = resume_from.completed_stages
            interrupted_stage = resume_from.interrupted_stage
            state = resume_from.authoritative_state
            _remaining = [st for st in _STAGE_ORDER if st not in completed_stages]
            _require_resume_inputs(
                state, _remaining, continuing=_continuation_possible(workspace, _remaining, interrupted_stage),
            )
            run.authoritative_state = state
            for stage in _in_run_order(completed_stages, _STAGE_ORDER):
                run.stage_status[stage] = "completed"
            _restore_stage_records(
                run, workspace, completed_stages, _STAGE_ORDER,
                ledger.path if ledger is not None else None, compound_id,
            )
        else:
            state = AuthoritativeState(coordinate_path=prepared_system.coordinate_path)

        for stage in _STAGE_ORDER:
            if stage in completed_stages:
                continue
            state = self._run_stage(
                gmx, stage, plan, prepared_system, state, run, workspace,
                compound_id=compound_id, ledger=ledger,
                attempt_continuation=(stage == interrupted_stage),
            )

        return run

    def _run_stage(
        self, gmx: str, stage: str, plan: GromacsExecutionPlan, prepared_system: PreparedSystem,
        state: AuthoritativeState, run: SimulationRun, workspace: Path,
        *, compound_id: Optional[str], ledger: Optional[MDLedgerWriter],
        attempt_continuation: bool = False,
    ) -> AuthoritativeState:
        # DD-076: written BEFORE this stage's own `mdrun` starts, not
        # just at completion/failure -- the one real signal an external
        # kill (SIGKILL/walltime/OOM) leaves behind, since a killed
        # process never reaches either terminal-row write path below.
        _discard_stage_record(workspace, stage)
        if ledger is not None and compound_id is not None:
            ledger.write_row(
                compound_id=compound_id, stage=stage, status="running",
                coordinate_path=None, checkpoint_path=None,
                wall_seconds=0.0, exit_code=-1,
                timestamp_utc=datetime.now(timezone.utc).isoformat(),
            )
        try:
            new_state = self._run_stage_unguarded(
                gmx, stage, plan, prepared_system, state, run, workspace,
                attempt_continuation=attempt_continuation,
            )
        except SimulationError:
            if ledger is not None and compound_id is not None:
                wall = sum(r.wall_seconds for r in run.commands_executed if r.stage == stage)
                exit_code = next(
                    (r.exit_code for r in reversed(run.commands_executed) if r.stage == stage), -1,
                )
                ledger.write_row(
                    compound_id=compound_id, stage=stage, status="failed",
                    coordinate_path=None, checkpoint_path=None,
                    wall_seconds=wall, exit_code=exit_code,
                    timestamp_utc=datetime.now(timezone.utc).isoformat(),
                )
            raise

        completed_at = datetime.now(timezone.utc).isoformat()
        if ledger is not None and compound_id is not None:
            wall = sum(r.wall_seconds for r in run.commands_executed if r.stage == stage)
            ledger.write_row(
                compound_id=compound_id, stage=stage, status="completed",
                coordinate_path=new_state.coordinate_path, checkpoint_path=new_state.checkpoint_path,
                wall_seconds=wall, exit_code=0,
                timestamp_utc=completed_at,
            )
        _write_stage_record(workspace, stage, run, completed_at)
        return new_state

    def _run_stage_unguarded(
        self, gmx: str, stage: str, plan: GromacsExecutionPlan, prepared_system: PreparedSystem,
        state: AuthoritativeState, run: SimulationRun, workspace: Path,
        *, attempt_continuation: bool = False,
    ) -> AuthoritativeState:
        deffnm = workspace / stage
        tpr_path = workspace / f"{stage}.tpr"
        cpt_path = workspace / f"{stage}.cpt"

        # DD-268: generated up front (pure text, no side effects) so the
        # `-cpi` continuation below selects device flags from the same
        # integrator the fresh path would run.
        mdp_text = generate_mdp(stage, resolve_stage_settings(plan, stage))
        stage_device_flags = self._device_flags_for(mdp_text)

        continued = False
        if attempt_continuation and tpr_path.exists() and cpt_path.exists():
            # DD-076: real GROMACS mid-run continuation against the SAME
            # `.tpr` that started the interrupted attempt -- deliberately
            # skips `grompp` for this one path, unlike every other stage
            # transition this engine performs. GROMACS's own default
            # append behavior (no `-noappend`) extends the existing
            # `.log`/`.xtc`/`.edr` in place, truncated back to the
            # checkpoint's own step first -- one continuous logical
            # trajectory, matching what `AnalysisEngine` already expects.
            continuation_cmd = [gmx, "mdrun", "-deffnm", str(deffnm), "-cpi", str(cpt_path)]
            if self.nt_override is not None:
                continuation_cmd += ["-nt", str(self.nt_override)]
            continuation_cmd += stage_device_flags
            try:
                self._run_command(stage, "mdrun -cpi (continuation)", continuation_cmd, workspace, run)
                continued = True
            except SimulationInterrupted:
                # DD-445: a stop signal during the continuation is not a torn checkpoint; a restart
                # here would overwrite the very checkpoint `--resume` needs.
                raise
            except SimulationError:
                # A torn/unusable checkpoint (e.g. a non-atomic-rename
                # filesystem) is an expected, handled outcome, not a
                # crash -- fall through to a full stage restart below,
                # exactly today's pre-DD-076 behavior. `run.stage_status`
                # was set to "failed" by the failed attempt above; the
                # restart path below overwrites it with the real outcome.
                #
                # Printed directly (the one place this engine breaks its
                # own "engines don't print, callers do" convention --
                # see preparation_engine.py/execution_policy.py, which
                # never print): this decision happens synchronously,
                # mid-stage, with no caller-level hook to report it in
                # real time, and a user watching a long production run
                # silently fall back to a full restart must never be
                # left to infer why from `commands_executed` after the
                # fact (project-owner requirement -- DD-076 review).
                print(
                    f"Stage '{stage}': mdrun -cpi checkpoint continuation failed -- "
                    f"falling back to a full '{stage}' stage restart from the "
                    "beginning. (Full subprocess output is recorded in this "
                    "run's commands_executed/manifest provenance.)",
                    file=sys.stderr, flush=True,
                )
                continued = False

        if not continued:
            mdp_path = workspace / f"{stage}.mdp"
            mdp_path.write_text(mdp_text, encoding="utf-8")

            grompp_cmd = [
                gmx, "grompp", "-f", str(mdp_path), "-c", str(state.coordinate_path),
                "-p", str(prepared_system.topology_path), "-o", str(tpr_path), "-maxwarn", "5",
            ]
            if state.checkpoint_path is not None:
                grompp_cmd += ["-t", str(state.checkpoint_path)]
            self._run_command(stage, "grompp", grompp_cmd, workspace, run)
            # DD-137: capture immediately after THIS stage's grompp.
            # `mdout.mdp` is written into the working directory and
            # overwritten by the next stage's grompp, so reading it any
            # later would report production's settings for all four
            # stages.
            self._capture_effective_mdp(stage, workspace, run)

            mdrun_cmd = [gmx, "mdrun", "-deffnm", str(deffnm)]
            if self.nt_override is not None:
                mdrun_cmd += ["-nt", str(self.nt_override)]
            mdrun_cmd += stage_device_flags
            self._run_command(stage, "mdrun", mdrun_cmd, workspace, run)

        if continued:
            run.continued_stages.append(stage)

        _check_stage_outputs(stage, workspace, mdp_text, minimization=(stage == "em"), run=run)

        log_path = workspace / f"{stage}.log"
        log_text = log_path.read_text(encoding="utf-8") if log_path.exists() else ""

        self._capture_equilibration_evidence(stage, log_path, run)

        if stage == "em":
            self._check_em_convergence(stage, log_text, run)
            new_state = AuthoritativeState(coordinate_path=workspace / f"{stage}.gro")
        else:
            new_state = AuthoritativeState(
                coordinate_path=workspace / f"{stage}.gro",
                checkpoint_path=workspace / f"{stage}.cpt",
            )
            run.checkpoint_lineage.append({
                "stage": stage,
                "checkpoint_path": str(new_state.checkpoint_path),
                "coordinate_path": str(new_state.coordinate_path),
            })

        run.stage_status[stage] = "completed"
        run.produced_artifacts.append({
            "path": str(new_state.coordinate_path), "stage": stage, "is_authoritative": True,
        })
        run.authoritative_state = new_state
        return new_state

    def _run_command(
        self, stage: str, label: str, cmd: list[str], workspace: Path, run: SimulationRun,
    ) -> subprocess.CompletedProcess:
        start = time.monotonic()
        forwarded: list[int] = []
        try:
            if label.startswith("mdrun"):
                result = self._run_mdrun_forwarding_signals(cmd, workspace, forwarded)
            else:
                result = subprocess.run(
                    cmd, cwd=workspace, capture_output=True, text=True,
                    timeout=self.timeout, check=False,
                )
        except subprocess.TimeoutExpired as exc:
            run.stage_status[stage] = "failed"
            raise SimulationError(f"{label} for stage '{stage}' timed out after {self.timeout}s.") from exc
        except OSError as exc:
            run.stage_status[stage] = "failed"
            raise SimulationError(f"Could not execute {label} for stage '{stage}': {exc}") from exc
        wall_seconds = time.monotonic() - start

        # DD-445: a SIGTERM/SIGINT that `dock2md` forwarded to `mdrun` makes `mdrun` stop at its next step
        # and write a checkpoint, then exit 1 -- the code a real error gives. The stage is recorded with the
        # NEGATIVE signal number instead, which is what `read_interrupted_stage` (DD-396) reads as "cut off
        # while `dock2md` lived", so `--resume` continues it with `mdrun -cpi` instead of restarting it.
        exit_code = -forwarded[0] if forwarded else result.returncode
        run.commands_executed.append(StageExecutionRecord(
            stage=stage, label=label, command=" ".join(cmd),
            exit_code=exit_code, wall_seconds=wall_seconds,
        ))

        if forwarded:
            run.stage_status[stage] = "failed"
            raise SimulationInterrupted(
                f"{label} for stage '{stage}' was interrupted by signal {forwarded[0]} "
                f"({signal.Signals(forwarded[0]).name}), forwarded to mdrun, which stopped "
                f"(exit {result.returncode}). Re-run with --resume to continue the stage from its "
                "checkpoint.",
            )
        if result.returncode != 0:
            run.stage_status[stage] = "failed"
            raise SimulationError(
                f"{label} exited {result.returncode} for stage '{stage}'.\n"
                f"stdout:\n{result.stdout[-3000:]}\nstderr:\n{result.stderr[-3000:]}",
            )
        return result

    def _run_mdrun_forwarding_signals(
        self, cmd: list[str], workspace: Path, forwarded: list[int],
    ) -> subprocess.CompletedProcess:
        """
        DD-445: `subprocess.run` for an `mdrun`, with SIGTERM and SIGINT forwarded to it ONCE instead of
        killing `dock2md` first. Without this a SIGTERM to the process group (a VM stop, `systemctl stop`)
        killed `dock2md`, `mdrun` lost its output pipe and wrote no checkpoint, and a SIGTERM to `dock2md`
        alone left `mdrun` running as an orphan. `mdrun` is started in its own session so that a group
        signal reaches it only through this forwarding (a second signal could make it abort instead of
        checkpoint). `communicate` keeps draining the pipes while it stops. Only `mdrun`: `grompp`,
        `genion` and `pdb2gmx` are untouched, because a stopped `grompp` leaves nothing to continue.
        Handlers can only be installed on the main thread; elsewhere this behaves as `subprocess.run`
        did, including no new session. `forwarded` receives the signal number that was forwarded, if any.
        """

        handled = threading.current_thread() is threading.main_thread()
        process = subprocess.Popen(
            cmd, cwd=workspace, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
            start_new_session=handled,
        )
        previous: dict[int, Any] = {}
        if handled:
            def _forward(signum: int, _frame: Any) -> None:
                # An `mdrun` that already exited has nothing to stop: do not record a signal for it.
                if forwarded or process.poll() is not None:
                    return
                forwarded.append(signum)
                try:
                    process.send_signal(signum)
                except ProcessLookupError:
                    pass

            for signum in (signal.SIGTERM, signal.SIGINT):
                previous[signum] = signal.signal(signum, _forward)
        try:
            try:
                stdout, stderr = process.communicate(timeout=self.timeout)
            except subprocess.TimeoutExpired:
                process.kill()
                process.communicate()
                raise
            except BaseException:
                process.kill()
                process.wait()
                raise
        finally:
            for signum, handler in previous.items():
                # `getsignal` is None for a handler installed outside Python; it cannot be restored.
                signal.signal(signum, handler if handler is not None else signal.SIG_DFL)
        return subprocess.CompletedProcess(cmd, process.returncode, stdout, stderr)

    @staticmethod
    def _check_em_convergence(stage: str, log_text: str, run: SimulationRun) -> None:
        if _EM_CONVERGED_RE.search(log_text):
            return
        run.stage_status[stage] = "failed"
        max_force_match = _MAX_FORCE_RE.search(log_text)
        max_force = max_force_match.group(1) if max_force_match else "unknown"
        raise SimulationError(
            f"Stage '{stage}' (energy minimization) did not converge to "
            f"Fmax < {_DEFAULT_EM_FMAX_THRESHOLD} within its step budget "
            f"(real maximum force reached: {max_force}) -- DD-063C's "
            "near-universal EM/Fmax stage-progression criterion was not "
            "met; refusing to proceed to NVT.",
        )

    @staticmethod
    def _capture_effective_mdp(stage: str, workspace: Path, run: SimulationRun) -> None:
        """
        DD-137: records what `gmx grompp` decided was in force for this
        stage.

        Deliberately never raises. This is provenance enrichment reached
        between a successful `grompp` and the `mdrun` it prepared for --
        a missing or unreadable `mdout.mdp` is a reason to report less,
        never a reason to abort a simulation that is otherwise fine.
        """

        mdout_path = workspace / "mdout.mdp"
        if not mdout_path.exists():
            return
        try:
            recorded = recorded_mdp_parameters(mdout_path)
        except (OSError, ValueError):
            return
        if recorded:
            run.effective_mdp[stage] = recorded

    @staticmethod
    def _capture_equilibration_evidence(stage: str, log_path: Path, run: SimulationRun) -> None:
        """
        DD-150: assesses whether this stage's own `.log` shows it
        equilibrated, immediately after its `mdrun` returns.

        The reference temperature is taken from the `ref-t` DD-137
        already captured from `mdout.mdp` rather than from the plan.
        That is deliberate: `mdout.mdp` is what `gmx grompp` decided was
        actually in force, so a verdict computed against it cannot
        disagree with the run it describes. Reading the plan instead
        would compare the measured temperature to what was *requested*,
        which is a different and weaker claim.

        Never raises, for `_capture_effective_mdp`'s reason: this runs
        after a successful `mdrun`, and a run that produced good
        trajectories must not be reported as failed because a
        supplementary assessment could not be computed.
        """

        reference_k: Optional[float] = None
        ref_t = (run.effective_mdp.get(stage) or {}).get("ref-t")
        if ref_t:
            try:
                # `ref-t` is one value per coupling group ("300 300");
                # DD-136 sets the same reference for every group, so the
                # first is the run's reference temperature.
                reference_k = float(str(ref_t).split()[0])
            except (ValueError, IndexError):
                reference_k = None

        try:
            evidence = assess_stage(log_path, stage, reference_temperature_k=reference_k)
        except (OSError, ValueError, ArithmeticError):
            return
        if evidence is not None:
            run.equilibration_evidence[stage] = evidence.as_dict()

    def _resolve_gmx(self) -> str:
        try:
            return resolve_binary("gmx", override=self.gmx_bin)
        except DockingRunnerError as exc:
            raise SimulationError(str(exc)) from exc

    #
    # Protocol v2 (DD-151/DD-157, authorized 2026-08-09 for the
    # controlled v1-vs-v2 experiment only). New methods added alongside
    # the v1 methods above without changing a single line of them --
    # `_run_command`, `_resolve_gmx`, `_capture_effective_mdp`, and
    # `_capture_equilibration_evidence` are all stage-name-generic and
    # are called UNCHANGED for v2 stages below, since none of them
    # hardcode `_STAGE_ORDER`'s four names. `SimulationRunV2` and the
    # v2 helper functions this section uses are declared at module
    # level below this class.
    #

    def run_all_stages_v2(
        self, prepared_system: PreparedSystem, plan: GromacsExecutionPlanV2, workspace: Path,
        *, compound_id: Optional[str] = None, ledger: Optional[MDLedgerWriter] = None,
        resume_from: Optional[ResumePoint] = None,
    ) -> "SimulationRunV2":
        # Deferred (not module-top) import: `edr_reader` -> `trajectory_
        # preparation` -> `simulation_engine` would otherwise be a real
        # circular import at module load time. By the time this method
        # actually runs, the whole package has finished importing, so
        # this is the standard, minimal fix -- no v1 import changes.
        from . import edr_reader, restraint_generation

        if not prepared_system.has_ligand:
            raise SimulationError(
                "Protocol v2 targets complex (docked/co-crystallized) systems "
                "only in this implementation -- this prepared_system has no "
                "ligand.",
            )

        workspace = Path(workspace)
        workspace.mkdir(parents=True, exist_ok=True)
        gmx = self._resolve_gmx()

        run = SimulationRunV2()
        completed_stages: frozenset[str] = frozenset()
        interrupted_stage: Optional[str] = None

        if resume_from is not None:
            completed_stages = resume_from.completed_stages
            interrupted_stage = resume_from.interrupted_stage
            state = resume_from.authoritative_state
            _remaining = [st for st in _STAGE_ORDER_V2 if st not in completed_stages]
            _require_resume_inputs(
                state, _remaining, continuing=_continuation_possible(workspace, _remaining, interrupted_stage),
            )
            run.authoritative_state = state
            for stage in _in_run_order(completed_stages, _STAGE_ORDER_V2):
                run.stage_status[stage] = "completed"
            _restore_stage_records(
                run, workspace, completed_stages, _STAGE_ORDER_V2,
                ledger.path if ledger is not None else None, compound_id,
            )
        else:
            state = AuthoritativeState(coordinate_path=prepared_system.coordinate_path)

        ligand_topology = prepared_system.provenance.ligand_topology
        ligand_resname = extract_ligand_residue_name(ligand_topology.itp_path)
        ligand_itp_filename = Path(ligand_topology.itp_path).name
        # Grounded in `PreparationEngine`'s own directory convention
        # (confirmed during this implementation's exploration): pdb2gmx
        # writes one or more receptor position-restraint files into the
        # same directory as the receptor `.top`/`.gro` it produces, i.e.
        # `topology_path.parent`. A single-chain, ion-free receptor gets
        # exactly one, named the literal `posre.itp`; a receptor pdb2gmx
        # splits into multiple `[ moleculetype ]` blocks -- confirmed
        # real on VAL-005 (catalytic Zn2+, DD-111): a separate protein
        # chain moleculetype AND a separate ion moleculetype -- gets one
        # per moleculetype instead, each named after ITS OWN chain/group
        # (e.g. `posre_Protein_chain_A.itp`, `posre_Ion_chain_A2.itp`),
        # never a generic `posre.itp` at all. `topology_merge.py` (v1/v2-
        # neutral, unmodified) already `#include`s each moleculetype's
        # own real filename correctly -- confirmed by direct inspection
        # of a real VAL-005 `receptor_Protein_chain_A.itp`/`receptor_
        # Ion_chain_A2.itp`, each carrying its own correctly-named
        # `#ifdef POSRES / #include "..." / #endif` block. So the only
        # defect was v2's own restraint-rewrite step assuming a single
        # hardcoded filename; discovering the real file set here and
        # rewriting each one under its own real name is the complete
        # fix -- no topology-side change needed at all.
        protein_posre_sources = sorted(prepared_system.topology_path.parent.glob("posre*.itp"))
        if not protein_posre_sources:
            raise SimulationError(
                f"No receptor position-restraint file ('posre*.itp') found "
                f"under '{prepared_system.topology_path.parent}' -- v2's "
                "restraint ladder requires at least one (see pdb2gmx's own "
                "output for this receptor).",
            )

        # v2-only topology: adds the `POSRES_LIG` #include the
        # v1-assembled topology never has. Built once, reused by every
        # stage's grompp -- never written back over
        # `prepared_system.topology_path` itself (`PreparedSystem`
        # stays immutable/untouched; `topology_merge.merge_topology`,
        # which produced the file this reads, is never called again or
        # edited).
        topology_path_v2 = restraint_generation.insert_posres_lig_include(
            prepared_system.topology_path, ligand_itp_filename, "posre_Ligand.itp", workspace,
        )

        current_restraint_k: Optional[float] = None
        release_start_gro: Optional[Path] = None

        for stage in _STAGE_ORDER_V2:
            if stage in completed_stages:
                continue

            target_k = _v2_force_constant_for_stage(plan, stage)
            if stage == "minimize":
                # First write: every discovered protein/receptor-side
                # file rewritten from pdb2gmx's own default-fc output,
                # each under its own real filename (never a hardcoded
                # `posre.itp` -- see the discovery block above); ligand
                # file generated fresh (real `gmx make_ndx`/`genrestr`,
                # DD-157 §6). All written directly into `workspace`,
                # matching the filenames the v2 topology's `#ifdef`
                # blocks already `#include`.
                for posre_source in protein_posre_sources:
                    restraint_generation.rewrite_posres_itp_force_constant(
                        posre_source, target_k, workspace / posre_source.name,
                    )
                restraint_generation.generate_posres_ligand(
                    state.coordinate_path, ligand_resname, workspace,
                    gmx_bin=gmx, force_constant_kj_mol_nm2=target_k, timeout=self.timeout,
                )
                current_restraint_k = target_k
            elif stage != "production_v2" and target_k != current_restraint_k:
                # DD-157 §5: only the restraint_release windows change k
                # after minimize (solvent_relax/thermalize/density_relax
                # all hold the opening k, so no rewrite fires for them).
                # Same real filenames overwritten in place -- the
                # `#include` the topology carries never changes text,
                # only the included file's own numeric columns do.
                for posre_source in protein_posre_sources:
                    restraint_generation.rewrite_posres_itp_force_constant(
                        workspace / posre_source.name, target_k, workspace / posre_source.name,
                    )
                restraint_generation.rewrite_posres_itp_force_constant(
                    workspace / "posre_Ligand.itp", target_k, workspace / "posre_Ligand.itp",
                )
                current_restraint_k = target_k

            state = self._run_stage_v2(
                gmx, stage, plan, prepared_system, topology_path_v2, state, run, workspace,
                compound_id=compound_id, ledger=ledger,
                attempt_continuation=(stage == interrupted_stage),
            )

            if stage == "density_relax":
                release_start_gro = state.coordinate_path
            elif stage in _RMSD_GATE_STAGES_V2 and release_start_gro is not None:
                rmsd_nm = _ligand_heavy_atom_rmsd_nm(release_start_gro, state.coordinate_path, ligand_resname)
                tolerance_min, tolerance_max = _v2_rmsd_tolerance_for_window(plan, stage)
                held = rmsd_nm > tolerance_max
                run.rmsd_gate_flags[stage] = held
                if held:
                    # DD-157: "holds and flags" -- a real, expected,
                    # non-buggy outcome (the pose needed the spring to
                    # stay put), reported rather than silently laundered
                    # into a "stable pose" observation. Never raises:
                    # the run continues: this is a measurement, not a
                    # Type A refusal.
                    print(
                        f"Stage '{stage}': ligand heavy-atom RMSD to the "
                        f"restraint_release-start pose is {rmsd_nm:.3f} nm, "
                        f"outside the [{tolerance_min}, {tolerance_max}] nm "
                        "tolerance -- flagged (DD-157 'holds and flags'), "
                        "run continues.",
                        file=sys.stderr, flush=True,
                    )
            elif stage == "production_v2":
                production_edr = workspace / f"{stage}.edr"
                if production_edr.exists():
                    try:
                        evidence = edr_reader.assess_density_temperature_at_production_start(
                            production_edr, workspace, gmx_bin=self.gmx_bin, timeout=self.timeout,
                        )
                    except (SimulationError, AnalysisError) as exc:
                        # DD-151's mechanistic endpoint is supplementary
                        # evidence, not a stage-progression gate -- a run
                        # that produced good trajectories must not be
                        # reported as failed because this could not be
                        # computed (same discipline as
                        # `_capture_equilibration_evidence`). Both
                        # exception types are caught deliberately:
                        # `edr_reader`'s own `gmx energy` calls
                        # (`trajectory_preparation.run_gmx_command`) raise
                        # `AnalysisError` for a non-zero exit, a timeout,
                        # or an unparseable term listing -- none of which
                        # is a `SimulationError`, so a truncated/unreadable
                        # `production_v2.edr` used to escape uncaught and
                        # fail the whole `dock2md md run` command after
                        # the real, expensive `mdrun` had already
                        # succeeded (found by external audit, 2026-08-27).
                        # Recorded explicitly as unavailable, not left
                        # silently absent, so a reader can distinguish
                        # "not computed" from "computed and empty."
                        run.density_temperature_at_production_start = {
                            "status": "unavailable",
                            "reason": str(exc),
                        }
                    else:
                        run.density_temperature_at_production_start = {
                            "window_ps": evidence.window_ps,
                            "density_mean_kg_m3": evidence.density_mean_kg_m3,
                            "density_stdev_kg_m3": evidence.density_stdev_kg_m3,
                            "temperature_mean_k": evidence.temperature_mean_k,
                            "temperature_stdev_k": evidence.temperature_stdev_k,
                            "terms_available": list(evidence.terms_available),
                        }

        return run

    def _run_stage_v2(
        self, gmx: str, stage: str, plan: GromacsExecutionPlanV2, prepared_system: PreparedSystem,
        topology_path_v2: Path, state: AuthoritativeState, run: "SimulationRunV2", workspace: Path,
        *, compound_id: Optional[str], ledger: Optional[MDLedgerWriter],
        attempt_continuation: bool = False,
    ) -> AuthoritativeState:
        _discard_stage_record(workspace, stage)
        if ledger is not None and compound_id is not None:
            ledger.write_row(
                compound_id=compound_id, stage=stage, status="running",
                coordinate_path=None, checkpoint_path=None,
                wall_seconds=0.0, exit_code=-1,
                timestamp_utc=datetime.now(timezone.utc).isoformat(),
            )
        try:
            new_state = self._run_stage_v2_unguarded(
                gmx, stage, plan, prepared_system, topology_path_v2, state, run, workspace,
                attempt_continuation=attempt_continuation,
            )
        except SimulationError:
            if ledger is not None and compound_id is not None:
                wall = sum(r.wall_seconds for r in run.commands_executed if r.stage == stage)
                exit_code = next(
                    (r.exit_code for r in reversed(run.commands_executed) if r.stage == stage), -1,
                )
                ledger.write_row(
                    compound_id=compound_id, stage=stage, status="failed",
                    coordinate_path=None, checkpoint_path=None,
                    wall_seconds=wall, exit_code=exit_code,
                    timestamp_utc=datetime.now(timezone.utc).isoformat(),
                )
            raise

        completed_at = datetime.now(timezone.utc).isoformat()
        if ledger is not None and compound_id is not None:
            wall = sum(r.wall_seconds for r in run.commands_executed if r.stage == stage)
            ledger.write_row(
                compound_id=compound_id, stage=stage, status="completed",
                coordinate_path=new_state.coordinate_path, checkpoint_path=new_state.checkpoint_path,
                wall_seconds=wall, exit_code=0,
                timestamp_utc=completed_at,
            )
        _write_stage_record(workspace, stage, run, completed_at)
        return new_state

    def _run_stage_v2_unguarded(
        self, gmx: str, stage: str, plan: GromacsExecutionPlanV2, prepared_system: PreparedSystem,
        topology_path_v2: Path, state: AuthoritativeState, run: "SimulationRunV2", workspace: Path,
        *, attempt_continuation: bool = False,
    ) -> AuthoritativeState:
        deffnm = workspace / stage
        tpr_path = workspace / f"{stage}.tpr"
        cpt_path = workspace / f"{stage}.cpt"

        mdp_text = generate_mdp_v2(stage, resolve_stage_settings_v2(plan, stage))
        stage_device_flags = self._device_flags_for(mdp_text)  # DD-268, as v1

        continued = False
        if attempt_continuation and tpr_path.exists() and cpt_path.exists():
            # Same real GROMACS mid-run continuation v1 performs
            # (DD-076) -- reused verbatim in shape, not by calling v1's
            # own method, since v1's version is keyed to `SimulationRun`
            # or specifically threaded for the four-stage loop.
            continuation_cmd = [gmx, "mdrun", "-deffnm", str(deffnm), "-cpi", str(cpt_path)]
            if self.nt_override is not None:
                continuation_cmd += ["-nt", str(self.nt_override)]
            continuation_cmd += stage_device_flags
            try:
                self._run_command(stage, "mdrun -cpi (continuation)", continuation_cmd, workspace, run)
                continued = True
            except SimulationInterrupted:
                # DD-445: a stop signal during the continuation is not a torn checkpoint; a restart
                # here would overwrite the very checkpoint `--resume` needs.
                raise
            except SimulationError:
                print(
                    f"Stage '{stage}': mdrun -cpi checkpoint continuation failed -- "
                    f"falling back to a full '{stage}' stage restart from the "
                    "beginning. (Full subprocess output is recorded in this "
                    "run's commands_executed/manifest provenance.)",
                    file=sys.stderr, flush=True,
                )
                continued = False

        if not continued:
            mdp_path = workspace / f"{stage}.mdp"
            mdp_path.write_text(mdp_text, encoding="utf-8")

            grompp_cmd = [
                gmx, "grompp", "-f", str(mdp_path), "-c", str(state.coordinate_path),
                "-p", str(topology_path_v2), "-o", str(tpr_path), "-maxwarn", "5",
            ]
            if stage != "production_v2":
                # GROMACS requires an explicit `-r` reference whenever
                # `[ position_restraints ]` is active in the topology
                # (every v2 stage except production_v2 -- DD-157 §5's
                # `define` block). Using each stage's own starting
                # coordinate as its restraint reference is the standard
                # GROMACS restrained-equilibration convention, and the
                # one grompp's own error message names explicitly
                # ("you can still use the same file as you specify for
                # the -c option").
                grompp_cmd += ["-r", str(state.coordinate_path)]
            if state.checkpoint_path is not None:
                grompp_cmd += ["-t", str(state.checkpoint_path)]
            self._run_command(stage, "grompp", grompp_cmd, workspace, run)
            self._capture_effective_mdp(stage, workspace, run)

            mdrun_cmd = [gmx, "mdrun", "-deffnm", str(deffnm)]
            if self.nt_override is not None:
                mdrun_cmd += ["-nt", str(self.nt_override)]
            mdrun_cmd += stage_device_flags
            self._run_command(stage, "mdrun", mdrun_cmd, workspace, run)

        if continued:
            run.continued_stages.append(stage)

        _check_stage_outputs(stage, workspace, mdp_text, minimization=(stage == "minimize"), run=run)

        log_path = workspace / f"{stage}.log"
        log_text = log_path.read_text(encoding="utf-8") if log_path.exists() else ""

        self._capture_equilibration_evidence(stage, log_path, run)

        if stage == "minimize":
            _check_em_convergence_v2(stage, log_text, run)
            new_state = AuthoritativeState(coordinate_path=workspace / f"{stage}.gro")
        else:
            new_state = AuthoritativeState(
                coordinate_path=workspace / f"{stage}.gro",
                checkpoint_path=workspace / f"{stage}.cpt",
            )
            run.checkpoint_lineage.append({
                "stage": stage,
                "checkpoint_path": str(new_state.checkpoint_path),
                "coordinate_path": str(new_state.coordinate_path),
            })

        run.stage_status[stage] = "completed"
        run.produced_artifacts.append({
            "path": str(new_state.coordinate_path), "stage": stage, "is_authoritative": True,
        })
        run.authoritative_state = new_state
        run.restraint_k_per_stage[stage] = _v2_force_constant_for_stage(plan, stage)
        return new_state


#
# Protocol v2 module-level dataclass/constants/helpers -- referenced by
# `SimulationEngine`'s v2 methods above; Python resolves these names at
# call time, so declaring them after the class that uses them is fine.
#

_STAGE_ORDER_V2 = _STAGES_V2_CANONICAL
_RMSD_GATE_STAGES_V2 = ("restraint_release_w1", "restraint_release_w2", "restraint_release_w3")


@dataclass
class SimulationRunV2:
    """v2 analog of `SimulationRun` -- same shape plus DD-157's own
    per-run record: the restraint ladder actually applied per stage,
    which restraint-release windows were flagged by the RMSD gate, and
    the DD-151 mechanistic endpoint captured after production starts."""

    authoritative_state: Optional[AuthoritativeState] = None
    checkpoint_lineage: list[dict] = field(default_factory=list)
    stage_status: dict[str, str] = field(default_factory=dict)
    produced_artifacts: list[dict] = field(default_factory=list)
    commands_executed: list[StageExecutionRecord] = field(default_factory=list)
    continued_stages: list[str] = field(default_factory=list)
    effective_mdp: dict[str, dict] = field(default_factory=dict)
    equilibration_evidence: dict[str, dict] = field(default_factory=dict)
    stages_restored: list[str] = field(default_factory=list)  # DD-327 (a), as `SimulationRun`
    restraint_k_per_stage: dict[str, float] = field(default_factory=dict)
    rmsd_gate_flags: dict[str, bool] = field(default_factory=dict)
    density_temperature_at_production_start: Optional[dict] = None


def _v2_force_constant_for_stage(plan: GromacsExecutionPlanV2, stage: str) -> float:
    if stage == "minimize":
        return plan.plan.minimize.force_constant_kj_mol_nm2
    if stage.startswith("restraint_release_w"):
        window_index = int(stage[-1]) - 1
        return plan.plan.restraint_release[window_index].force_constant_kj_mol_nm2
    if stage == "production_v2":
        return 0.0
    return getattr(plan.plan, stage).force_constant_kj_mol_nm2


def _v2_rmsd_tolerance_for_window(plan: GromacsExecutionPlanV2, stage: str) -> tuple[float, float]:
    window_index = int(stage[-1]) - 1
    criteria = plan.plan.stage_progression_criteria.get(stage, {})
    tolerance = criteria.get("rmsd_tolerance_nm")
    if tolerance is not None:
        return tuple(tolerance)
    from .execution_policy import _V2_DEFAULT_RMSD_TOLERANCE_NM
    return _V2_DEFAULT_RMSD_TOLERANCE_NM


def _check_em_convergence_v2(stage: str, log_text: str, run: SimulationRunV2) -> None:
    """v2 analog of `SimulationEngine._check_em_convergence` -- same
    real, verified regex/threshold, distinct message (v2's stage after
    `minimize` is `solvent_relax`, never "NVT")."""

    if _EM_CONVERGED_RE.search(log_text):
        return
    run.stage_status[stage] = "failed"
    max_force_match = _MAX_FORCE_RE.search(log_text)
    max_force = max_force_match.group(1) if max_force_match else "unknown"
    raise SimulationError(
        f"Stage '{stage}' (v2 restrained energy minimization) did not "
        f"converge to Fmax < {_DEFAULT_EM_FMAX_THRESHOLD} within its step "
        f"budget (real maximum force reached: {max_force}) -- refusing to "
        "proceed to solvent_relax.",
    )


def _ligand_heavy_atom_rmsd_nm(reference_gro: Path, current_gro: Path, ligand_resname: str) -> float:
    """
    DD-157 §5's restraint-release gate: receptor-aligned, PBC-unwrapped
    ligand heavy-atom RMSD between two static `.gro` snapshots -- the
    restraint-release window's starting pose vs. its ending pose.

    Receptor C-alpha atoms (falling back to receptor heavy atoms) are
    superposed via Kabsch alignment so whole-box Brownian translation and
    rotation of the complex do not produce false-positive drift flags
    when restraints release to k = 0, while the ligand itself is NEVER
    independently superposed so genuine pocket escape or binding-mode
    rearrangement still fails the tolerance check.
    """

    try:
        import numpy as np
        import MDAnalysis as mda
        from MDAnalysis.analysis import align
        from MDAnalysis.analysis.rms import rmsd as mda_rmsd
        from MDAnalysis.lib.distances import minimize_vectors
    except ImportError as exc:
        raise SimulationError(
            "MDAnalysis is not installed -- required for the v2 "
            "restraint-release RMSD gate.",
        ) from exc

    selection = f"resname {ligand_resname} and not name H*"
    ref_u = mda.Universe(str(reference_gro))
    cur_u = mda.Universe(str(current_gro))
    reference = ref_u.select_atoms(selection)
    current = cur_u.select_atoms(selection)

    if len(reference) == 0 or len(current) == 0:
        raise SimulationError(
            f"RMSD gate selection {selection!r} matched no atoms in "
            f"'{reference_gro}' or '{current_gro}'.",
        )
    if len(reference) != len(current):
        raise SimulationError(
            f"RMSD gate atom count mismatch for selection {selection!r}: "
            f"{len(reference)} (reference) vs {len(current)} (current).",
        )

    def _unwrap_coords(lig_pos: "np.ndarray", prot_pos: "np.ndarray", box: "np.ndarray | None") -> tuple["np.ndarray", "np.ndarray"]:
        lig = lig_pos.astype(np.float64, copy=True)
        prot = prot_pos.astype(np.float64, copy=True)
        if box is None or len(box) < 3 or not np.all(box[:3] > 0):
            return lig, prot
        if len(lig) > 1:
            lig[1:] = lig[0] + minimize_vectors(lig[1:] - lig[0], box)
        # `.gro` carries no chain IDs; split on large sequential CA jumps (> 8 A)
        # so multi-chain receptors unwrap per chain, then anchor each chain via
        # its minimum-image closest contact to the placed cluster (avoiding L/2
        # COM flips when a second chain's COM sits near half the box length).
        if len(prot) > 1:
            diffs = minimize_vectors(prot[1:] - prot[:-1], box)
            jumps = np.linalg.norm(diffs, axis=1) > 8.0
            split_idx = np.flatnonzero(jumps) + 1
            starts = np.concatenate(([0], split_idx))
            ends = np.concatenate((split_idx, [len(prot)]))
            placed = lig
            for start, end in zip(starts, ends):
                if end - start > 1:
                    seg_diffs = diffs[start : end - 1]
                    prot[start + 1 : end] = prot[start] + np.cumsum(seg_diffs, axis=0)
                seg = prot[start:end]
                # Pairwise minimum-image vectors between this segment and placed cluster
                pair_vecs = minimize_vectors(
                    (seg[:, None, :] - placed[None, :, :]).reshape(-1, 3),
                    box,
                ).reshape(len(seg), len(placed), 3)
                d2 = np.sum(pair_vecs ** 2, axis=2)
                i_min, j_min = np.unravel_index(int(np.argmin(d2)), d2.shape)
                raw_vec = seg[i_min] - placed[j_min]
                shift = pair_vecs[i_min, j_min] - raw_vec
                prot[start:end] = seg + shift
                placed = np.vstack([placed, prot[start:end]])
        elif len(prot) == 1:
            d_vecs = minimize_vectors(prot[0] - lig, box)
            j_min = int(np.argmin(np.sum(d_vecs ** 2, axis=1)))
            prot[0] = lig[j_min] + d_vecs[j_min]
        return lig, prot

    ref_align = ref_u.select_atoms("protein and name CA")
    cur_align = cur_u.select_atoms("protein and name CA")
    if len(ref_align) < 3 or len(ref_align) != len(cur_align):
        ref_align = ref_u.select_atoms("protein and not name H*")
        cur_align = cur_u.select_atoms("protein and not name H*")

    if len(ref_align) >= 3 and len(ref_align) == len(cur_align):
        ref_lig, ref_prot = _unwrap_coords(reference.positions, ref_align.positions, ref_u.dimensions)
        cur_lig, cur_prot = _unwrap_coords(current.positions, cur_align.positions, cur_u.dimensions)
        ref_prot_c = ref_prot.mean(axis=0)
        cur_prot_c = cur_prot.mean(axis=0)
        rot, _ = align.rotation_matrix(cur_prot - cur_prot_c, ref_prot - ref_prot_c)
        aligned_lig = (cur_lig - cur_prot_c) @ rot.T + ref_prot_c
        rmsd_angstrom = float(np.sqrt(np.mean(np.sum((aligned_lig - ref_lig) ** 2, axis=1))))
    else:
        print(
            f"Warning: v2 RMSD gate falling back to unaligned ligand RMSD "
            f"(receptor alignment atoms: ref={len(ref_align)}, cur={len(cur_align)}).",
            file=sys.stderr,
            flush=True,
        )
        rmsd_angstrom = mda_rmsd(current.positions, reference.positions, superposition=False)

    # `mda_rmsd` returns a numpy scalar (numpy.float64), not a plain
    # Python float -- left as-is, `held = rmsd_nm > tolerance_max`
    # (this function's caller) produces `numpy.bool_`, which
    # `json.dump` cannot serialize (`RunManifest.write`'s real
    # failure, confirmed live: DD-151's first real v2 run reached
    # 'Writing run manifest' -- stage 6/6 -- before hitting this).
    # Casting here, at the source, fixes both the float and the
    # downstream bool in one place rather than casting at every
    # consumer.
    return float(rmsd_angstrom) / 10.0


def build_md_stage_detail_v2(
    prepared_system: PreparedSystem, plan: GromacsExecutionPlanV2, run: SimulationRunV2,
    *, gmx_bin: Optional[str] = None, timeout: Optional[float] = None,
) -> "MDStageDetailV2":
    """v2 analog of `build_md_stage_detail` -- `build_md_stage_detail`
    itself is never called or edited; this builds the v2-only manifest
    shape (`run_manifest.MDStageDetailV2`) from the same two real
    sources (`PreparedSystem`, `SimulationRunV2`)."""

    from .run_manifest import MDStageDetailV2

    stage_wall_seconds: dict[str, float] = {}
    for record in run.commands_executed:
        stage_wall_seconds[record.stage] = stage_wall_seconds.get(record.stage, 0.0) + record.wall_seconds

    validation_history = [
        {
            "validation_type": outcome.validation_type.value,
            "authority": outcome.authority.value,
            "stage": outcome.stage,
            "field_name": outcome.field_name,
            "message": outcome.message,
            "citation": outcome.citation,
        }
        for outcome in plan.plan.validation_outcomes
    ]

    # DD-157 §5: `define` is retained through every stage EXCEPT
    # production, even at restraint_release_w3's k=0 (the posre files
    # are written empty there; inclusion becomes a no-op, but the
    # `#ifdef` guard itself never drops) -- so this is a stage-identity
    # decision, never derived from the numeric k, mirroring
    # `mdp_generator._splice_define_line`'s own reasoning exactly.
    define_per_stage: dict[str, str] = {}
    restraint_target_atom_sets: dict[str, str] = {}
    for stage in _STAGE_ORDER_V2:
        if stage == "production_v2":
            define_per_stage[stage] = ""
        else:
            settings = resolve_stage_settings_v2(plan, stage)
            posres_lig = settings.get("posres_lig", False)
            define_per_stage[stage] = "-DPOSRES -DPOSRES_LIG" if posres_lig else "-DPOSRES"
            restraint_target_atom_sets[stage] = "protein heavy atoms" + (" + ligand heavy atoms" if posres_lig else "")

    commands_executed = [
        {
            "stage": record.stage, "label": record.label, "command": record.command,
            "exit_code": record.exit_code, "wall_seconds": record.wall_seconds,
        }
        for record in run.commands_executed
    ]

    ligand_topology = prepared_system.provenance.ligand_topology
    ligand_parameterization = None
    if ligand_topology is not None:
        native = ligand_topology.native_parameters
        ligand_parameterization = {
            "backend_identity": native.backend_identity,
            "backend_tool_version": native.backend_tool_version,
            "force_field_version": native.force_field_version,
            "charge_method": native.charge_method,
            "atom_typing_method": native.atom_typing_method,
            "source": native.source.value,
            "parameter_quality_notes": list(native.parameter_quality_notes),
        }

    solvation = None
    if prepared_system.provenance.resolved_solvation is not None:
        solvation = {
            **prepared_system.provenance.resolved_solvation,
            "ions_added": dict(prepared_system.provenance.ions_added),
        }

    resolved_gmx = gmx_bin
    if resolved_gmx is None:
        try:
            resolved_gmx = resolve_binary("gmx")
        except DockingRunnerError:
            resolved_gmx = None

    return MDStageDetailV2(
        force_field_family=prepared_system.force_field_family,
        gromacs_version=_probe_gmx_version(resolved_gmx, timeout) if resolved_gmx else "unknown",
        ligand_parameterization=ligand_parameterization,
        solvation=solvation,
        stage_status=dict(run.stage_status),
        stage_wall_seconds=stage_wall_seconds,
        validation_history=validation_history,
        commands_executed=commands_executed,
        checkpoint_lineage=list(run.checkpoint_lineage),
        declared_net_charge=prepared_system.declared_net_charge,
        actual_net_charge=prepared_system.actual_net_charge,
        continued_stages=list(run.continued_stages),
        effective_mdp=dict(run.effective_mdp) or None,
        equilibration_evidence=dict(run.equilibration_evidence) or None,
        protonation_states=parse_protonation_states(prepared_system.topology_path) or None,
        pbc_state=dict(PBC_STATE_RAW_MDRUN),
        system_composition=build_system_composition(
            prepared_system.coordinate_path, prepared_system.topology_path,
        ),
        input_provenance=_build_input_provenance(prepared_system),
        protocol_version="v2",
        restraint_k_per_stage=dict(run.restraint_k_per_stage),
        define_per_stage=define_per_stage,
        restraint_target_atom_sets=restraint_target_atom_sets,
        posres_lig=ligand_topology is not None,
        opening_force_constant_kj_mol_nm2=plan.plan.minimize.force_constant_kj_mol_nm2,
        rmsd_gate_flags=dict(run.rmsd_gate_flags),
        density_temperature_at_production_start=run.density_temperature_at_production_start,
    )


def build_md_stage_detail(
    prepared_system: PreparedSystem, plan: GromacsExecutionPlan, run: SimulationRun,
    *, gmx_bin: Optional[str] = None, timeout: Optional[float] = None,
) -> MDStageDetail:
    """
    Real glue between `SimulationEngine`'s own output and `RunManifest`
    (DD-067). `run_manifest.py` itself imports nothing from any other
    Dock2MD module (confirmed by direct inspection before this function
    was written) -- so building an `MDStageDetail` from real
    `SimulationRun`/`ExecutionPlan` data belongs here, in the module
    that already depends on both, not inside `run_manifest.py` itself.
    The caller attaches the returned object to `RunManifest.md_stage`.
    """

    stage_wall_seconds: dict[str, float] = {}
    for record in run.commands_executed:
        stage_wall_seconds[record.stage] = stage_wall_seconds.get(record.stage, 0.0) + record.wall_seconds

    validation_history = [
        {
            "validation_type": outcome.validation_type.value,
            "authority": outcome.authority.value,
            "stage": outcome.stage,
            "field_name": outcome.field_name,
            "message": outcome.message,
            "citation": outcome.citation,
        }
        for outcome in plan.plan.validation_outcomes
    ]

    derived_parameters: dict[str, dict] = {}
    for stage in _STAGE_ORDER:
        settings = resolve_stage_settings(plan, stage)
        derived_keys = set(_DOCK2MD_DERIVED_KEYS)
        # DD-138: `cutoff_nm` is the one settings key whose AUTHORSHIP
        # is not fixed. It normally comes from `ForceFieldPolicy`, but
        # `protocol.advanced.cutoff_nm` lets a scientist override it --
        # and when they do, reporting it as Dock2MD-derived would be
        # exactly the misattribution DD-137 fixed for the opposite case.
        # The override's presence in the settings dict is the signal;
        # it is itself internal bookkeeping, so it is not reported.
        if settings.get("cutoff_override_nm") is not None:
            derived_keys.discard("cutoff_nm")
        reportable = {k: v for k, v in settings.items() if k != "cutoff_override_nm"}
        derived_parameters[stage] = {
            "user_declared": {k: v for k, v in reportable.items() if k not in derived_keys},
            "dock2md_derived": {k: v for k, v in reportable.items() if k in derived_keys},
        }

    commands_executed = [
        {
            "stage": record.stage, "label": record.label, "command": record.command,
            "exit_code": record.exit_code, "wall_seconds": record.wall_seconds,
        }
        for record in run.commands_executed
    ]

    # `None` in apo mode (`ligand_topology` is `None` -- DD-070) --
    # never a placeholder dict for a ligand that was never parameterized.
    ligand_topology = prepared_system.provenance.ligand_topology
    ligand_parameterization = None
    if ligand_topology is not None:
        native = ligand_topology.native_parameters
        ligand_parameterization = {
            "backend_identity": native.backend_identity,
            "backend_tool_version": native.backend_tool_version,
            "force_field_version": native.force_field_version,
            "charge_method": native.charge_method,
            "atom_typing_method": native.atom_typing_method,
            "source": native.source.value,
            "parameter_quality_notes": list(native.parameter_quality_notes),
        }

    # `None` only for a `PreparedSystem` built without going through
    # `PreparationEngine.prepare()`/`prepare_apo()` (e.g. a hand-built
    # test fixture) -- every real run populates this.
    solvation = None
    if prepared_system.provenance.resolved_solvation is not None:
        solvation = {
            **prepared_system.provenance.resolved_solvation,
            "ions_added": dict(prepared_system.provenance.ions_added),
        }

    resolved_gmx = gmx_bin
    if resolved_gmx is None:
        try:
            resolved_gmx = resolve_binary("gmx")
        except DockingRunnerError:
            resolved_gmx = None

    return MDStageDetail(
        force_field_family=prepared_system.force_field_family,
        gromacs_version=_probe_gmx_version(resolved_gmx, timeout) if resolved_gmx else "unknown",
        ligand_parameterization=ligand_parameterization,
        solvation=solvation,
        stage_status=dict(run.stage_status),
        stage_wall_seconds=stage_wall_seconds,
        validation_history=validation_history,
        derived_parameters=derived_parameters,
        commands_executed=commands_executed,
        checkpoint_lineage=list(run.checkpoint_lineage),
        declared_net_charge=prepared_system.declared_net_charge,
        actual_net_charge=prepared_system.actual_net_charge,
        continued_stages=list(run.continued_stages),
        effective_mdp=dict(run.effective_mdp) or None,
        equilibration_evidence=dict(run.equilibration_evidence) or None,
        protonation_states=parse_protonation_states(prepared_system.topology_path) or None,
        pbc_state=dict(PBC_STATE_RAW_MDRUN),
        system_composition=build_system_composition(
            prepared_system.coordinate_path, prepared_system.topology_path,
        ),
        input_provenance=_build_input_provenance(prepared_system),
    )


def _build_input_provenance(prepared_system: PreparedSystem) -> Optional[dict]:
    """
    DD-137: the starting structure and the receptor force field that was
    actually resolved for it.

    Both values already existed on `PreparationProvenance` and simply
    never reached the manifest, so this is carrying a fact through, not
    measuring a new one. The digest is the addition: a path does not
    identify a structure, since paths are reused and files are edited
    in place, and "the starting coordinates" is an item the
    reproducibility checklists expect to be identifiable.
    """

    provenance = prepared_system.provenance
    source_path = getattr(provenance, "receptor_source_path", None)
    if source_path is None:
        return None
    record: dict[str, Any] = {
        "receptor_source_path": str(source_path),
        "receptor_source_sha256": file_sha256(Path(source_path)),
        "receptor_force_field": getattr(provenance, "receptor_force_field", None),
    }
    return {k: v for k, v in record.items() if v is not None}
