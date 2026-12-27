"""
md_extend.py

DD-512: extend completed MD trajectories (`dock2md md extend`) cleanly
across GROMACS (Protocol v1 and v2) and OpenMM, emit self-contained
continuation metadata (`sim/CONTINUATION.json`), and export standalone
manual continuation bundles (`--export-handoff` / `--print-commands`)
for HPC/Colab users.

Key safety invariants
---------------------
* Zero destructive fallbacks: never silently restarts from scratch on a
  missing/corrupt/incompatible checkpoint. Always backs up existing
  continuation files into `sim/checkpoints/<ext_stage>_base.*` before
  appending and refuses loudly on any failure.
* Preserves frozen protocol artifacts: `sim/<prod>.mdp` and
  `md.ledger.run_provenance.json` are NEVER mutated so
  `validation/protocol_identity*.py` stays VERIFIED on the original
  protocol. The original `.tpr` is archived once as `sim/<prod>.tpr.ext0`
  before the first `gmx convert-tpr`.
* Workspace-relative file resolution: resolves `prep/`, `sim/`, and
  continuation artifacts relative to the target workspace rather than
  trusting absolute paths stored in `md.ledger.csv` or `run_manifest.json`,
  so runs moved between Colab/HPC and local machines extend cleanly.
* Atomic re-analysis: runs `AnalysisEngine`, figures, and `report.md`
  into `analysis.staging/` and swaps over `analysis/` only on success.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import dataclasses
import json
import logging
import math
import os
import re
import shlex
import shutil
import signal
import socket
import stat
import subprocess
import sys
import threading
import time
from contextlib import contextmanager
from dataclasses import dataclass, field
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Iterator, Optional, Sequence

from . import __version__
from .analysis_engine import (
    AnalysisEngine,
    DEFAULT_APO_CAPABILITIES,
    DEFAULT_CAPABILITIES,
    DEFAULT_OPENMM_CAPABILITIES,
)
from .analysis_figures import FIGURES_DIRNAME, write_analysis_figures
from .analysis_report import write_analysis_report_markdown
from .dependency_tracking import reset_dependency_tracking
from .docking_runner import resolve_binary
from .exceptions import (
    DockingRunnerError,
    MDExtendError,
    SimulationError,
    SimulationInterrupted,
)
from .execution_preferences import (
    DevicePreference,
    format_execution_summary,
    format_openmm_execution_summary,
    resolve_gromacs_device,
    resolve_openmm_platform,
)
from .md_equilibration_evidence import assess_stage
from .md_ledger import MDLedgerWriter, read_completed_compound_stages
from .md_progress import (
    is_process_alive,
    is_stage_finished,
    parse_last_step_time,
    read_planned_stage_extent,
)
from .md_provenance_capture import file_sha256, parse_mdp
from .parameterization_backend import (
    GromacsLigandTopology,
    NativeLigandParameters,
    ParameterSource,
)
from .preparation_engine import PreparationProvenance, PreparedSystem
from .progress import StageProgress
from .publication_provenance import (
    write_citation_file,
    write_provenance_markdown,
)
from .run_manifest import (
    RunManifest,
    capture_run_provenance,
)
from .simulation_engine import AuthoritativeState, SimulationRun, StageExecutionRecord
from .trajectory_preparation import clear_stale_xtc_offsets

logger = logging.getLogger(__name__)

EXTENSIONS_FILENAME = "md.extensions.json"
CONTINUATION_FILENAME = "CONTINUATION.json"
EXTENSIONS_SCHEMA_VERSION = 1
CONTINUATION_SCHEMA_VERSION = 1

_PLUS_DURATION_RE = re.compile(r"^\+([0-9]+(?:\.[0-9]+)?|\.[0-9]+)(?:ns)?$", re.IGNORECASE)
_BARE_DURATION_RE = re.compile(r"^([0-9]+(?:\.[0-9]+)?|\.[0-9]+)(?:ns)?$", re.IGNORECASE)
_REPLICA_DIR_RE = re.compile(r"^replica_(\d+)$")
_ITEM_DIR_RE = re.compile(r"^item_(\d+)$")
_INCLUDE_RE = re.compile(r'^\s*#include\s+"([^"]+)"', re.MULTILINE)


# ==========================================================
# Data classes
# ==========================================================


@dataclass(frozen=True, slots=True)
class ExtendDurationSpec:
    """Parsed user intent for how far to extend."""

    mode: str  # "by" | "to" | "resume" | "analyze_only" | "unspecified"
    value_ns: Optional[float] = None


@dataclass(frozen=True, slots=True)
class ExtendTarget:
    """One concrete MD simulation workspace (single run, replica, or batch item)."""

    workspace: Path
    shared_root: Path
    replica_label: Optional[str] = None
    replica_index: Optional[int] = None
    batch_item_id: Optional[str] = None

    @property
    def display_label(self) -> str:
        parts: list[str] = []
        if self.batch_item_id:
            parts.append(self.batch_item_id)
        if self.replica_label:
            parts.append(self.replica_label)
        return "/".join(parts) if parts else self.workspace.name


@dataclass
class WorkspaceExtendInfo:
    """Verified, workspace-relative preflight state for one extendable MD run."""

    target: ExtendTarget
    engine: str  # "gromacs" | "openmm"
    protocol_version: str  # "v1" | "v2"
    production_stage: str  # "production" | "production_v2"
    mode: str  # "complex" | "apo"
    identifier: str
    force_field_family: str
    original_dock2md_version: Optional[str]
    dt_ps: float
    initial_steps: int
    current_steps: int
    temperature_k: float
    pressure_bar: Optional[float]
    friction_per_ps: float
    trajectory_interval_ps: Optional[float]
    state_report_interval_steps: int
    checkpoint_interval_steps: int
    seed: Optional[int]
    effective_config: dict[str, Any]
    extensions_doc: Optional[dict[str, Any]]
    continuation_doc: Optional[dict[str, Any]]
    unfinished_leg: Optional[dict[str, Any]]
    completed_legs: list[dict[str, Any]]
    warnings: list[str] = field(default_factory=list)

    @property
    def current_ps(self) -> float:
        return self.current_steps * self.dt_ps

    @property
    def current_ns(self) -> float:
        return self.current_ps / 1000.0

    @property
    def initial_ns(self) -> float:
        return (self.initial_steps * self.dt_ps) / 1000.0


@dataclass
class ExtendLegOutcome:
    """Result of executing (or dry-running / exporting) one target workspace."""

    target: ExtendTarget
    engine: str
    production_stage: str
    ext_stage: Optional[str]
    from_ns: float
    to_ns: float
    from_steps: int
    to_steps: int
    continuation_mode: Optional[str] = None
    analyzed: bool = False
    dry_run: bool = False
    commands: list[str] = field(default_factory=list)
    handoff_dir: Optional[Path] = None
    warnings: list[str] = field(default_factory=list)


# ==========================================================
# Small JSON & formatting helpers
# ==========================================================


def _atomic_write_json(path: Path, payload: Any) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp_path = path.with_suffix(path.suffix + ".tmp")
    with tmp_path.open("w", encoding="utf-8", newline="\n") as handle:
        json.dump(payload, handle, indent=2, sort_keys=False)
        handle.write("\n")
    os.replace(tmp_path, path)


def _read_json_optional(path: Path) -> Optional[dict[str, Any]]:
    path = Path(path)
    if not path.exists():
        return None
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
        return data if isinstance(data, dict) else None
    except (OSError, UnicodeDecodeError, ValueError):
        return None


def _read_json_strict_optional(path: Path, *, label: str) -> Optional[dict[str, Any]]:
    """
    Return `None` ONLY when `path` does not exist. If the file exists on disk
    but is unreadable, invalid JSON, or not a JSON object, refuse loudly with
    `MDExtendError` rather than silently resetting/overwriting history.
    """
    path = Path(path)
    if not path.exists():
        return None
    try:
        raw = path.read_text(encoding="utf-8")
    except (OSError, UnicodeDecodeError) as exc:
        raise MDExtendError(
            f"Cannot read existing {label} at '{path}': {exc}.",
            fix_suggestion=f"Inspect or repair '{path}' before extending.",
        ) from exc
    try:
        data = json.loads(raw)
    except ValueError as exc:
        raise MDExtendError(
            f"Existing {label} at '{path}' is corrupt JSON ({exc}); refusing to overwrite it.",
            fix_suggestion=f"Inspect or restore '{path}' before running `dock2md md extend`.",
        ) from exc
    if not isinstance(data, dict):
        raise MDExtendError(
            f"Existing {label} at '{path}' must be a JSON object (found {type(data).__name__}); refusing to overwrite it.",
            fix_suggestion=f"Inspect or restore '{path}' before running `dock2md md extend`.",
        )
    return data


def _is_ascii_uint(token: str) -> bool:
    return bool(token) and token.isascii() and token.isdecimal()


def _sanitize_subdir_name(label: str) -> str:
    cleaned = re.sub(r"[^A-Za-z0-9._-]+", "_", label).strip("._")
    return cleaned or "target"


def _remove_path(path: Path) -> None:
    """Remove a directory tree or symlink safely on POSIX and Windows."""
    if path.is_symlink() or path.is_file():
        path.unlink(missing_ok=True)
    elif path.is_dir():
        shutil.rmtree(path)


@contextmanager
def _workspace_extend_lock(sim_dir: Path) -> Iterator[Path]:
    """
    Prevent concurrent `md extend` / `--resume` writers on the same workspace
    (critical for OpenMM, which lacks GROMACS's native output file locking).
    """
    lock_path = sim_dir / ".extend.lock"
    sim_dir.mkdir(parents=True, exist_ok=True)
    my_host = socket.gethostname()
    my_pid = os.getpid()

    acquired = False
    for _attempt in range(2):
        try:
            fd = os.open(str(lock_path), os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o644)
        except FileExistsError:
            holder = _read_json_optional(lock_path) or {}
            holder_pid = holder.get("pid")
            holder_host = holder.get("host")
            if (
                _attempt == 0
                and holder_host == my_host
                and isinstance(holder_pid, int)
                and not isinstance(holder_pid, bool)
                and holder_pid > 0
                and not is_process_alive(holder_pid)
            ):
                # Confirmed dead process on this same host: reclaim stale lock once.
                try:
                    lock_path.unlink(missing_ok=True)
                except OSError as exc:
                    raise MDExtendError(
                        f"Failed to reclaim stale extend lock '{lock_path}' "
                        f"(dead pid={holder_pid}, host={holder_host!r}): {exc}.",
                        fix_suggestion=(
                            f"Check permissions on '{lock_path}', remove it manually, "
                            "and re-run with `--resume`."
                        ),
                    ) from exc
                continue
            raise MDExtendError(
                f"Another `dock2md md extend` process appears active on '{sim_dir.parent}' "
                f"(lock: '{lock_path}', pid={holder_pid}, host={holder_host!r}).",
                fix_suggestion=(
                    "Wait for the running extension to finish. If you are certain no process is "
                    f"running on host {holder_host!r}, remove '{lock_path}' and re-run with `--resume`."
                ),
            ) from None
        else:
            acquired = True
            fh = None
            try:
                fh = os.fdopen(fd, "w", encoding="utf-8", newline="\n")
                with fh:
                    fh.write(
                        json.dumps(
                            {"pid": my_pid, "host": my_host, "started_at_utc": _utc_now()},
                            indent=2,
                        )
                        + "\n"
                    )
            except Exception:
                if fh is None:
                    try:
                        os.close(fd)
                    except OSError:
                        pass
                try:
                    lock_path.unlink(missing_ok=True)
                except OSError:
                    pass
                acquired = False
                raise
            break

    if not acquired:
        raise MDExtendError(
            f"Could not acquire extend lock '{lock_path}' on '{sim_dir.parent}'.",
            fix_suggestion=(
                f"Wait for any concurrent extension to finish or inspect '{lock_path}' before retrying."
            ),
        )

    try:
        yield lock_path
    finally:
        if acquired:
            try:
                lock_path.unlink(missing_ok=True)
            except OSError:
                pass


def _fmt_number(value: float) -> str:
    """Compact deterministic decimal string without trailing zeros."""
    if not math.isfinite(value):
        raise MDExtendError(f"Non-finite numeric value: {value!r}")
    text = f"{value:.6f}".rstrip("0").rstrip(".")
    return text if text and text != "-0" else "0"


def _utc_now() -> str:
    return datetime.now(timezone.utc).isoformat()


def _rel_or_name(path: Path, base: Path) -> str:
    try:
        return str(path.resolve().relative_to(base.resolve())).replace("\\", "/")
    except ValueError:
        return str(path)


# ==========================================================
# Duration & CLI argument parsing
# ==========================================================


def parse_extend_arguments(
    positionals: Sequence[str],
    *,
    by_ns: Optional[float] = None,
    to_ns: Optional[float] = None,
    resume: bool = False,
    analyze_only: bool = False,
    allow_unspecified: bool = False,
) -> tuple[ExtendDurationSpec, Path]:
    """
    Parse positional arguments (`[+NS] [WORKSPACE]`) together with
    `--by`, `--to`, `--resume`, and `--analyze-only`.

    Bare unsigned numbers (e.g. `dock2md md extend 50`) are refused with
    an actionable hint unless `--by`/`--to`/`--resume`/`--analyze-only`
    was supplied and the positional names an existing directory.
    """

    if len(positionals) > 2:
        raise MDExtendError(
            f"Too many positional arguments: {list(positionals)!r}.",
            expected="at most [+NS] [WORKSPACE]",
            found=f"{len(positionals)} positional arguments",
            fix_suggestion="Example: `dock2md md extend +50` or `dock2md md extend +50 ./run_output`.",
        )

    if by_ns is not None and to_ns is not None:
        raise MDExtendError(
            "Cannot specify both --by and --to.",
            fix_suggestion="Use either `--by <add_ns>` (additive) or `--to <total_ns>` (target total).",
        )

    pos_duration: Optional[float] = None
    workspace_arg: Optional[str] = None

    has_explicit_mode = (by_ns is not None) or (to_ns is not None) or resume or analyze_only

    if len(positionals) == 2:
        first, second = positionals[0], positionals[1]
        if resume or analyze_only:
            raise MDExtendError(
                f"Too many positional workspace arguments with {'--resume' if resume else '--analyze-only'}: "
                f"{list(positionals)!r}.",
                expected="at most one WORKSPACE path",
                found=f"{list(positionals)!r}",
                fix_suggestion=f"Run `dock2md md extend {'--resume' if resume else '--analyze-only'} <WORKSPACE>`.",
            )
        plus_match = _PLUS_DURATION_RE.match(first)
        if plus_match is not None:
            if second.startswith("+"):
                raise MDExtendError(
                    f"Two duration-like arguments provided: {first!r} and {second!r}.",
                    expected="`+NS [WORKSPACE]`",
                    found=f"{list(positionals)!r}",
                    fix_suggestion=f"Specify one duration, e.g. `dock2md md extend {first} <WORKSPACE>`.",
                )
            pos_duration = float(plus_match.group(1))
            workspace_arg = second
        elif first.startswith("+"):
            raise MDExtendError(
                f"Invalid additive duration {first!r}.",
                expected="a positive decimal duration like `+50` or `+0.5`",
                found=repr(first),
                fix_suggestion="Pass a finite positive decimal number in nanoseconds, e.g. `+50` or `--by 50`.",
            )
        elif _BARE_DURATION_RE.match(first):
            raw_val = _BARE_DURATION_RE.match(first).group(1)  # type: ignore[union-attr]
            raise MDExtendError(
                f"Ambiguous bare duration {first!r}: did you mean to ADD {raw_val} ns or reach {raw_val} ns total?",
                expected="explicit additive `+NS` / `--by NS` or explicit target `--to NS`",
                found=f"bare unsigned number {first!r}",
                fix_suggestion=(
                    f"Use `+{raw_val}` (or `--by {raw_val}`) to add {raw_val} ns, "
                    f"or `--to <total_ns>` for an absolute total length."
                ),
            )
        else:
            raise MDExtendError(
                f"Unrecognized duration token {first!r} when two positional arguments are given.",
                expected="`+NS WORKSPACE` (e.g. `+50 ./run_output`)",
                found=f"{list(positionals)!r}",
                fix_suggestion="Pass `+50 ./run_output`, or use `--by 50 ./run_output` / `--to 100 ./run_output`.",
            )
    elif len(positionals) == 1:
        token = positionals[0]
        plus_match = _PLUS_DURATION_RE.match(token)
        if plus_match is not None:
            pos_duration = float(plus_match.group(1))
        elif token.startswith("+") and not Path(token).exists():
            raise MDExtendError(
                f"Invalid additive duration {token!r}.",
                expected="a positive decimal duration like `+50` or `+0.5`",
                found=repr(token),
                fix_suggestion="Pass a finite positive decimal number in nanoseconds, e.g. `+50` or `--by 50`.",
            )
        elif _BARE_DURATION_RE.match(token) and not (has_explicit_mode and Path(token).is_dir()):
            raw_val = _BARE_DURATION_RE.match(token).group(1)  # type: ignore[union-attr]
            raise MDExtendError(
                f"Ambiguous bare duration {token!r}: did you mean to ADD {raw_val} ns or reach {raw_val} ns total?",
                expected="explicit additive `+NS` / `--by NS` or explicit target `--to NS`",
                found=f"bare unsigned number {token!r}",
                fix_suggestion=(
                    f"Use `+{raw_val}` (or `--by {raw_val}`) to add {raw_val} ns, "
                    f"or `--to <total_ns>` for an absolute total length."
                ),
            )
        else:
            workspace_arg = token

    if pos_duration is not None and (by_ns is not None or to_ns is not None):
        raise MDExtendError(
            "Cannot combine positional `+NS` with `--by` or `--to`.",
            fix_suggestion="Specify only one duration: `+50`, `--by 50`, or `--to 100`.",
        )

    workspace = Path(workspace_arg) if workspace_arg is not None else Path(".")

    if analyze_only:
        if pos_duration is not None or by_ns is not None or to_ns is not None:
            raise MDExtendError(
                "Cannot specify a duration (`+NS`/`--by`/`--to`) together with `--analyze-only`.",
                fix_suggestion="Run `dock2md md extend --analyze-only [WORKSPACE]` without a duration.",
            )
        if resume:
            raise MDExtendError(
                "Cannot combine `--resume` with `--analyze-only`.",
                fix_suggestion="Use `--resume` to finish an interrupted extension, or `--analyze-only` to re-run analysis.",
            )
        return ExtendDurationSpec(mode="analyze_only"), workspace

    if resume:
        if pos_duration is not None or by_ns is not None or to_ns is not None:
            raise MDExtendError(
                "Cannot specify a new duration (`+NS`/`--by`/`--to`) together with `--resume`.",
                fix_suggestion=(
                    "`--resume` finishes the interrupted extension leg using its recorded target length. "
                    "Omit the duration: `dock2md md extend --resume [WORKSPACE]`."
                ),
            )
        return ExtendDurationSpec(mode="resume"), workspace

    if pos_duration is not None:
        if not math.isfinite(pos_duration) or pos_duration <= 0:
            raise MDExtendError(
                f"Extension duration must be strictly positive, got +{pos_duration} ns.",
                fix_suggestion="Pass a positive duration in nanoseconds, e.g. `+50` or `--by 50`.",
            )
        return ExtendDurationSpec(mode="by", value_ns=pos_duration), workspace

    if by_ns is not None:
        if not math.isfinite(by_ns) or by_ns <= 0:
            raise MDExtendError(
                f"`--by` duration must be strictly positive, got {by_ns} ns.",
                fix_suggestion="Pass a positive duration in nanoseconds, e.g. `--by 50`.",
            )
        return ExtendDurationSpec(mode="by", value_ns=float(by_ns)), workspace

    if to_ns is not None:
        if not math.isfinite(to_ns) or to_ns <= 0:
            raise MDExtendError(
                f"`--to` target length must be strictly positive, got {to_ns} ns.",
                fix_suggestion="Pass a total duration greater than the completed length, e.g. `--to 100`.",
            )
        return ExtendDurationSpec(mode="to", value_ns=float(to_ns)), workspace

    if allow_unspecified:
        return ExtendDurationSpec(mode="unspecified"), workspace

    raise MDExtendError(
        "No extension duration specified.",
        expected="`+NS`, `--by NS`, `--to NS`, `--resume`, or `--analyze-only`",
        found="no duration argument",
        fix_suggestion=(
            "Examples: `dock2md md extend +50`, `dock2md md extend --by 50`, "
            "`dock2md md extend --to 100`, or `dock2md md extend --resume`."
        ),
    )


def _parse_selector_list(raw: Optional[str]) -> Optional[list[str]]:
    if raw is None:
        return None
    tokens = [tok.strip() for tok in raw.split(",") if tok.strip()]
    if not tokens:
        raise MDExtendError("Empty selector list provided.")
    return tokens


# ==========================================================
# Workspace discovery (single / sim subdir / replicas / batch)
# ==========================================================


def _is_single_md_workspace(path: Path) -> bool:
    return (path / "sim").is_dir() and (path / "md.ledger.csv").is_file()


def _discover_replica_dirs(root: Path) -> list[tuple[int, Path]]:
    found: list[tuple[int, Path]] = []
    if not root.is_dir():
        return found
    for child in sorted(root.iterdir(), key=lambda p: p.name):
        if not child.is_dir():
            continue
        match = _REPLICA_DIR_RE.match(child.name)
        if match and _is_single_md_workspace(child):
            found.append((int(match.group(1)), child))
    found.sort(key=lambda pair: pair[0])
    return found


def _filter_replicas(
    replicas: list[tuple[int, Path]],
    selector: Optional[Sequence[str]],
    root: Path,
) -> list[tuple[int, Path]]:
    if not selector:
        return replicas
    by_index = {idx: path for idx, path in replicas}
    by_name = {path.name: (idx, path) for idx, path in replicas}
    selected: list[tuple[int, Path]] = []
    seen: set[int] = set()
    for token in selector:
        if _is_ascii_uint(token):
            idx = int(token)
            if idx not in by_index:
                raise MDExtendError(
                    f"Replica {idx} not found under '{root}'.",
                    expected=f"one of {[f'{i} ({p.name})' for i, p in replicas]}",
                    found=repr(token),
                )
            if idx not in seen:
                seen.add(idx)
                selected.append((idx, by_index[idx]))
        elif token in by_name:
            idx, path = by_name[token]
            if idx not in seen:
                seen.add(idx)
                selected.append((idx, path))
        else:
            raise MDExtendError(
                f"Unknown replica selector {token!r} under '{root}'.",
                expected=f"replica indices or names from {[p.name for _, p in replicas]}",
                found=repr(token),
            )
    return selected


def _discover_batch_items(root: Path) -> list[tuple[str, Path]]:
    """
    Return `[(item_id, item_workspace_path), ...]` for a `md batch` root.
    Resolves moved batch workspaces relative to `root` by basename first.
    """
    items: list[tuple[str, Path]] = []
    manifest_path = root / "batch_manifest.json"
    if manifest_path.is_file():
        doc = _read_json_optional(manifest_path)
        if doc and isinstance(doc.get("items"), list):
            for rec in doc["items"]:
                if not isinstance(rec, dict):
                    continue
                raw_idx = rec.get("index")
                fallback_idx = int(raw_idx) if isinstance(raw_idx, int) else (len(items) + 1)
                item_id = str(rec.get("id") or f"item_{fallback_idx:02d}")
                raw_ws = rec.get("workspace")
                candidate: Optional[Path] = None
                if raw_ws:
                    local_by_name = root / Path(str(raw_ws)).name
                    if local_by_name.is_dir():
                        candidate = local_by_name
                    elif Path(str(raw_ws)).is_dir():
                        candidate = Path(str(raw_ws))
                if candidate is not None and (
                    _is_single_md_workspace(candidate) or _discover_replica_dirs(candidate)
                ):
                    items.append((item_id, candidate))
            if items:
                return items

    for child in sorted(root.iterdir(), key=lambda p: p.name):
        if not child.is_dir():
            continue
        if _ITEM_DIR_RE.match(child.name) and (
            _is_single_md_workspace(child) or _discover_replica_dirs(child)
        ):
            items.append((child.name, child))
    return items


def resolve_extend_targets(
    workspace: Path,
    *,
    replicas: Optional[str] = None,
    items: Optional[str] = None,
) -> list[ExtendTarget]:
    """
    Auto-detect whether `workspace` is:
      1. inside a `sim/` subdirectory (walks up to parent workspace),
      2. a single-run MD workspace (`sim/` + `md.ledger.csv`),
      3. a multi-replica MD workspace (`replica_01/`, `replica_02/`, ...), or
      4. an `md batch` root (`batch_manifest.json` / `item_NN/`).
    """

    root = Path(workspace).resolve()
    if not root.exists():
        raise MDExtendError(
            f"Workspace directory '{root}' does not exist.",
            fix_suggestion="Pass a valid Dock2MD MD output directory or `cd` into one before running `dock2md md extend`.",
        )
    if not root.is_dir():
        raise MDExtendError(
            f"'{root}' is not a directory.",
            fix_suggestion="Pass the MD run workspace directory (the folder containing `sim/` and `md.ledger.csv`).",
        )

    # Walk up cleanly if the user ran `dock2md md extend +50` from inside `sim/`.
    if root.name == "sim" and not (root / "sim").is_dir() and _is_single_md_workspace(root.parent):
        root = root.parent

    replica_selector = _parse_selector_list(replicas)
    item_selector = _parse_selector_list(items)

    # 1. Single workspace
    if _is_single_md_workspace(root):
        if replica_selector is not None:
            raise MDExtendError(
                f"'{root}' is a single-replica workspace; `--replicas` only applies to multi-replica workspaces.",
            )
        if item_selector is not None:
            raise MDExtendError(
                f"'{root}' is a single MD workspace; `--items` only applies to `md batch` roots.",
            )
        shared_root = root.parent if (
            _REPLICA_DIR_RE.match(root.name)
            and not (root / "prep").is_dir()
            and (root.parent / "prep").is_dir()
        ) else root
        replica_match = _REPLICA_DIR_RE.match(root.name) if shared_root != root else None
        return [
            ExtendTarget(
                workspace=root,
                shared_root=shared_root,
                replica_label=root.name if replica_match else None,
                replica_index=int(replica_match.group(1)) if replica_match else None,
            )
        ]

    # 2. Multi-replica root
    replica_dirs = _discover_replica_dirs(root)
    if replica_dirs:
        if item_selector is not None:
            raise MDExtendError(
                f"'{root}' is a multi-replica workspace, not a batch root; remove `--items`.",
            )
        selected = _filter_replicas(replica_dirs, replica_selector, root)
        return [
            ExtendTarget(
                workspace=rdir,
                shared_root=root,
                replica_label=rdir.name,
                replica_index=idx,
            )
            for idx, rdir in selected
        ]

    # 3. Batch root
    batch_items = _discover_batch_items(root)
    if batch_items:
        if item_selector is not None:
            selected_items: list[tuple[str, Path]] = []
            seen_dirs: set[Path] = set()
            for tok in item_selector:
                matched = [
                    (iid, idir)
                    for idx, (iid, idir) in enumerate(batch_items, start=1)
                    if tok == iid or tok == idir.name or (_is_ascii_uint(tok) and int(tok) == idx)
                ]
                if not matched:
                    raise MDExtendError(
                        f"Batch item {tok!r} not found under '{root}'.",
                        expected=f"one of {[iid for iid, _ in batch_items]}",
                        found=repr(tok),
                    )
                for iid, idir in matched:
                    if idir not in seen_dirs:
                        seen_dirs.add(idir)
                        selected_items.append((iid, idir))
            batch_items = selected_items

        targets: list[ExtendTarget] = []
        for item_id, item_dir in batch_items:
            if _is_single_md_workspace(item_dir):
                if replica_selector is not None:
                    raise MDExtendError(
                        f"Batch item '{item_id}' ({item_dir.name}) is single-replica; cannot filter with `--replicas`.",
                    )
                targets.append(
                    ExtendTarget(
                        workspace=item_dir,
                        shared_root=item_dir,
                        batch_item_id=item_id,
                    )
                )
            else:
                item_replicas = _filter_replicas(
                    _discover_replica_dirs(item_dir), replica_selector, item_dir,
                )
                for idx, rdir in item_replicas:
                    targets.append(
                        ExtendTarget(
                            workspace=rdir,
                            shared_root=item_dir,
                            replica_label=rdir.name,
                            replica_index=idx,
                            batch_item_id=item_id,
                        )
                    )
        if targets:
            return targets

    raise MDExtendError(
        f"'{root}' does not look like a completed Dock2MD MD workspace.",
        expected="a directory containing `sim/` and `md.ledger.csv` (or `replica_01/`, or `batch_manifest.json`)",
        found=f"entries: {sorted(p.name for p in root.iterdir())[:12]}",
        fix_suggestion="Run `dock2md md extend +50 <workspace>` pointing to an `md run` output directory.",
    )


# ==========================================================
# Continuation metadata (`sim/CONTINUATION.json`)
# ==========================================================


def _is_standard_gromacs_itp_name(filename: str) -> bool:
    """True for standard non-ligand GROMACS topology includes (checked on basename only)."""
    low = filename.lower()
    if low == "forcefield.itp" or low == "ions.itp":
        return True
    if low.startswith(("posre", "topol_", "tip", "spc")):
        return True
    return False


def _resolve_itp_candidate(inc: str, prep_dir: Path, shared_root: Path) -> Optional[Path]:
    cand = Path(inc)
    if cand.is_file():
        return cand
    rel_cand = prep_dir / inc
    if rel_cand.is_file():
        return rel_cand
    basename = Path(inc).name
    for search_root in (shared_root / "param", prep_dir):
        if search_root.is_dir():
            hits = sorted(search_root.rglob(basename))
            if hits:
                return hits[0]
    return None


def _find_gromacs_ligand_itp(shared_root: Path) -> Optional[Path]:
    """Locate the ligand `.itp` relative to `shared_root` (robust to workspace moves)."""
    prep_dir = shared_root / "prep"
    top_path = prep_dir / "system.top"
    if top_path.is_file():
        lines = top_path.read_text(encoding="utf-8", errors="replace").splitlines()
        # 1. Preferred: read ONLY the contiguous `#include` block immediately
        #    under `; ligand parameters` (written by `topology_merge.merge_topology`),
        #    stopping at the first blank line, `[ section ]`, or non-include line.
        for idx, line in enumerate(lines):
            if line.strip().lower() == "; ligand parameters":
                for sub in lines[idx + 1:]:
                    stripped = sub.strip()
                    if not stripped or stripped.startswith("["):
                        break
                    if stripped.startswith(";"):
                        continue
                    match = _INCLUDE_RE.match(sub)
                    if match is None:
                        break
                    inc = match.group(1)
                    if not inc.lower().endswith(".itp"):
                        continue
                    if _is_standard_gromacs_itp_name(Path(inc).name):
                        continue
                    found = _resolve_itp_candidate(inc, prep_dir, shared_root)
                    if found is not None:
                        return found
                break

        # 2. Secondary: scan `#include` lines before `[ moleculetype ]` using basename filtering only.
        for line in lines:
            stripped = line.strip()
            if stripped.startswith("[") and "moleculetype" in stripped.lower():
                break
            match = _INCLUDE_RE.match(line)
            if match is None:
                continue
            inc = match.group(1)
            if not inc.lower().endswith(".itp"):
                continue
            if _is_standard_gromacs_itp_name(Path(inc).name):
                continue
            found = _resolve_itp_candidate(inc, prep_dir, shared_root)
            if found is not None:
                return found

    # 3. Fallback scan under `param/`
    param_dir = shared_root / "param"
    if param_dir.is_dir():
        candidates = [
            p for p in sorted(param_dir.rglob("*.itp"))
            if not _is_standard_gromacs_itp_name(p.name)
        ]
        if len(candidates) == 1:
            return candidates[0]
        # Prefer ACPYPE `*_GMX.itp` or `ligand.itp`
        for p in candidates:
            if p.name.endswith("_GMX.itp") or p.name == "ligand.itp":
                return p
        if candidates:
            return candidates[0]
    return None


def _infer_openmm_state_report_interval(state_csv_path: Path) -> Optional[int]:
    if not state_csv_path.is_file():
        return None
    steps: list[int] = []
    try:
        for line in state_csv_path.read_text(encoding="utf-8", errors="replace").splitlines():
            if not line.strip() or line.lstrip().startswith("#"):
                continue
            first = line.split(",", 1)[0].strip().strip('"')
            if first.lstrip("-").isdigit():
                steps.append(int(first))
                if len(steps) >= 3:
                    break
    except OSError:
        return None
    if len(steps) >= 2 and steps[1] > steps[0]:
        return steps[1] - steps[0]
    if len(steps) == 1 and steps[0] > 0:
        return steps[0]
    return None


def _read_openmm_last_state_step(state_csv_path: Path) -> Optional[int]:
    if not state_csv_path.is_file():
        return None
    last_step: Optional[int] = None
    try:
        for line in state_csv_path.read_text(encoding="utf-8", errors="replace").splitlines():
            if not line.strip() or line.lstrip().startswith("#"):
                continue
            first = line.split(",", 1)[0].strip().strip('"')
            if first.lstrip("-").isdigit():
                last_step = int(first)
    except OSError:
        return None
    return last_step


def build_manual_continuation_commands(
    *,
    engine: str,
    production_stage: str,
    current_ps: float,
    target_ps: Optional[float] = None,
    dt_ps: float = 0.002,
    temperature_k: float = 300.0,
    pressure_bar: Optional[float] = 1.0,
    friction_per_ps: float = 1.0,
    trajectory_interval_ps: Optional[float] = 10.0,
    state_report_interval_steps: int = 500,
    gmx_bin: str = "gmx",
) -> dict[str, Any]:
    """
    Build exact, honest manual continuation commands for both:
      * `in_place_append`: continuing inside the full workspace
      * `portable_handoff`: continuing on another machine (HPC/Colab) with
        only minimal checkpoint files (`-noappend` + `trjcat`/`eneconv` for
        GROMACS; portable `state.xml` fallback for OpenMM).
    """

    add_ps_example = (target_ps - current_ps) if (target_ps is not None and target_ps > current_ps) else 50000.0
    until_ps_val = target_ps if (target_ps is not None and target_ps > current_ps) else (current_ps + add_ps_example)
    target_steps = int(round(until_ps_val / dt_ps))

    if engine == "gromacs":
        in_place = [
            f"{gmx_bin} convert-tpr -s sim/{production_stage}.tpr -nsteps {target_steps} -o sim/{production_stage}.ext.tpr",
            f"mv sim/{production_stage}.ext.tpr sim/{production_stage}.tpr",
            f"{gmx_bin} mdrun -s sim/{production_stage}.tpr -cpi sim/{production_stage}.cpt -deffnm sim/{production_stage}",
        ]
        portable = [
            f"{gmx_bin} convert-tpr -s {production_stage}.tpr -nsteps {target_steps} -o {production_stage}_ext.tpr",
            f"{gmx_bin} mdrun -s {production_stage}_ext.tpr -cpi {production_stage}.cpt -noappend -deffnm {production_stage}",
            f"# After downloading part0002 back to your workspace, concatenate with:",
            f"# {gmx_bin} trjcat -f {production_stage}.xtc {production_stage}.part0002.xtc -o {production_stage}_merged.xtc",
            f"# {gmx_bin} eneconv -f {production_stage}.edr {production_stage}.part0002.edr -o {production_stage}_merged.edr",
        ]
        return {
            "in_place_append": in_place,
            "portable_handoff": portable,
            "target_ps": until_ps_val,
            "target_steps": target_steps,
        }

    # OpenMM
    in_place = [
        f"dock2md md extend --to {_fmt_number(until_ps_val / 1000.0)} .",
    ]
    portable = [
        f"python extend_manual.py --to-ns {_fmt_number(until_ps_val / 1000.0)}  "
        f"# runs to step {target_steps} (T={temperature_k} K, P={pressure_bar} bar, "
        f"dt={dt_ps} ps, friction={friction_per_ps}/ps, traj={trajectory_interval_ps} ps, "
        f"state_interval={state_report_interval_steps} steps)",
    ]
    return {
        "in_place_append": in_place,
        "portable_handoff": portable,
        "target_ps": until_ps_val,
        "target_steps": target_steps,
    }


def write_continuation_record(
    workspace: Path,
    *,
    shared_root: Optional[Path] = None,
    engine: str,
    protocol_version: str,
    production_stage: str,
    mode: str,
    identifier: str,
    force_field_family: str,
    dt_ps: float,
    current_steps: int,
    temperature_k: float,
    pressure_bar: Optional[float],
    trajectory_interval_ps: Optional[float],
    seed: Optional[int] = None,
    friction_per_ps: float = 1.0,
    state_report_interval_steps: int = 500,
    checkpoint_interval_steps: int = 5000,
    analysis_capabilities: Optional[Sequence[str]] = None,
    analysis_expected_interactions: Optional[Path] = None,
    analysis_water_site_reference: Optional[str] = None,
    analysis_water_site_atoms: Optional[str] = None,
    analysis_water_site_cutoff_nm: Optional[float] = None,
    ligand_itp_path: Optional[Path] = None,
) -> Path:
    """
    Write `sim/CONTINUATION.json` with exact workspace-relative paths,
    SHA-256 digests, integrator/barostat parameters, and manual
    continuation commands. Called best-effort at the end of `md run`
    and after every `md extend` leg.
    """

    workspace = Path(workspace).resolve()
    shared_root = Path(shared_root).resolve() if shared_root is not None else workspace
    sim_dir = workspace / "sim"
    prep_dir = shared_root / "prep"

    current_ps = current_steps * dt_ps
    current_ns = current_ps / 1000.0

    files: dict[str, dict[str, Any]] = {}

    def _record_file(role: str, path: Optional[Path], base: Path) -> None:
        if path is None or not path.is_file():
            return
        files[role] = {
            "path": _rel_or_name(path, base),
            "size_bytes": path.stat().st_size,
            "sha256": file_sha256(path),
        }

    if engine == "gromacs":
        _record_file("tpr", sim_dir / f"{production_stage}.tpr", workspace)
        _record_file("tpr_ext0", sim_dir / f"{production_stage}.tpr.ext0", workspace)
        _record_file("cpt", sim_dir / f"{production_stage}.cpt", workspace)
        _record_file("mdp", sim_dir / f"{production_stage}.mdp", workspace)
        _record_file("xtc", sim_dir / f"{production_stage}.xtc", workspace)
        _record_file("edr", sim_dir / f"{production_stage}.edr", workspace)
        _record_file("log", sim_dir / f"{production_stage}.log", workspace)
        _record_file("gro", sim_dir / f"{production_stage}.gro", workspace)
        top_cand = prep_dir / "system.top" if (prep_dir / "system.top").is_file() else prep_dir / "receptor.top"
        _record_file("topology", top_cand, shared_root)
        itp_cand = ligand_itp_path or (_find_gromacs_ligand_itp(shared_root) if mode != "apo" else None)
        _record_file("ligand_itp", itp_cand, shared_root)
    else:
        _record_file("system_xml", prep_dir / "system.xml", shared_root)
        _record_file("system_pdb", prep_dir / "system.pdb", shared_root)
        _record_file("chk", sim_dir / f"{production_stage}.chk", workspace)
        _record_file("state_xml", sim_dir / f"{production_stage}.state.xml", workspace)
        _record_file("dcd", sim_dir / f"{production_stage}.dcd", workspace)
        _record_file("state_csv", sim_dir / f"{production_stage}.state.csv", workspace)

    analysis_meta: dict[str, Any] = {}
    if analysis_capabilities is not None:
        analysis_meta["capabilities"] = sorted(analysis_capabilities)
    if analysis_expected_interactions is not None:
        analysis_meta["expected_interactions"] = str(analysis_expected_interactions)
    if analysis_water_site_reference is not None:
        analysis_meta["water_site_reference"] = analysis_water_site_reference
    if analysis_water_site_atoms is not None:
        analysis_meta["water_site_atoms"] = analysis_water_site_atoms
    if analysis_water_site_cutoff_nm is not None:
        analysis_meta["water_site_cutoff_nm"] = analysis_water_site_cutoff_nm

    payload: dict[str, Any] = {
        "schema_version": CONTINUATION_SCHEMA_VERSION,
        "dock2md_version": __version__,
        "updated_at_utc": _utc_now(),
        "engine": engine,
        "protocol_version": protocol_version,
        "production_stage": production_stage,
        "mode": mode,
        "identifier": identifier,
        "force_field_family": force_field_family,
        "dt_ps": dt_ps,
        "current_steps": current_steps,
        "current_ps": current_ps,
        "current_ns": current_ns,
        "temperature_k": temperature_k,
        "pressure_bar": pressure_bar,
        "trajectory_interval_ps": trajectory_interval_ps,
        "seed": seed,
        "openmm": (
            {
                "friction_per_ps": friction_per_ps,
                "state_report_interval_steps": state_report_interval_steps,
                "checkpoint_interval_steps": checkpoint_interval_steps,
            }
            if engine == "openmm"
            else None
        ),
        "analysis": analysis_meta or None,
        "files": files,
        "manual_commands": build_manual_continuation_commands(
            engine=engine,
            production_stage=production_stage,
            current_ps=current_ps,
            dt_ps=dt_ps,
            temperature_k=temperature_k,
            pressure_bar=pressure_bar,
            friction_per_ps=friction_per_ps,
            trajectory_interval_ps=trajectory_interval_ps,
            state_report_interval_steps=state_report_interval_steps,
        ),
    }

    out_path = sim_dir / CONTINUATION_FILENAME
    _atomic_write_json(out_path, payload)
    return out_path


# ==========================================================
# Preflight inspection
# ==========================================================


def inspect_extendable_workspace(
    target: ExtendTarget,
    *,
    require_runnable_files: bool = True,
) -> WorkspaceExtendInfo:
    """
    Inspect `target` strictly via workspace-relative files and validate
    that the initial production run completed cleanly and is extendable.
    """

    ws = target.workspace
    shared_root = target.shared_root
    sim_dir = ws / "sim"
    prep_dir = shared_root / "prep"
    ledger_path = ws / "md.ledger.csv"
    prov_path = ws / "md.ledger.run_provenance.json"
    ext_path = ws / EXTENSIONS_FILENAME
    cont_path = sim_dir / CONTINUATION_FILENAME

    if not sim_dir.is_dir():
        raise MDExtendError(
            f"No `sim/` directory found in '{ws}'.",
            fix_suggestion="Point `dock2md md extend` at a completed `md run` workspace.",
        )
    if not ledger_path.is_file():
        raise MDExtendError(
            f"No `md.ledger.csv` found in '{ws}'.",
            fix_suggestion="Point `dock2md md extend` at a completed `md run` workspace.",
        )
    if not prov_path.is_file():
        raise MDExtendError(
            f"No `md.ledger.run_provenance.json` found in '{ws}'.",
            expected="a Dock2MD MD workspace provenance file alongside `md.ledger.csv`",
            found="missing",
            fix_suggestion="Restore `md.ledger.run_provenance.json` or extend manually with GROMACS/OpenMM.",
        )

    prov_doc = _read_json_optional(prov_path)
    if prov_doc is None or not isinstance(prov_doc.get("effective_config"), dict):
        raise MDExtendError(
            f"'{prov_path}' is unreadable or malformed JSON.",
            fix_suggestion="Verify `md.ledger.run_provenance.json` is intact.",
        )

    effective_config = prov_doc["effective_config"]
    original_version = prov_doc.get("dock2md_version")
    engine = str(effective_config.get("engine") or "gromacs").lower()
    if engine not in ("gromacs", "openmm"):
        raise MDExtendError(f"Unsupported engine {engine!r} recorded in '{prov_path}'.")

    protocol = effective_config.get("protocol") or {}
    protocol_version = str(protocol.get("version") or "v1")
    mode = str(effective_config.get("mode") or "complex")
    identifier = str(effective_config.get("identifier") or "LIG")
    force_field_family = str(effective_config.get("force_field_family") or "GAFF2")

    production_stage = "production_v2" if (
        protocol_version == "v2" or (sim_dir / "production_v2.tpr").is_file()
    ) else "production"
    if production_stage == "production_v2" and engine == "openmm":
        raise MDExtendError(
            "Protocol v2 (`production_v2`) is only supported on GROMACS, not OpenMM.",
        )

    try:
        completed_by_compound = read_completed_compound_stages(ledger_path)
    except ValueError as exc:
        raise MDExtendError(f"Cannot read '{ledger_path}': {exc}") from exc

    completed_stages = completed_by_compound.get(identifier, set())
    if production_stage not in completed_stages:
        # Check whether another identifier completed production (defensive)
        other_ids = [cid for cid, st in completed_by_compound.items() if production_stage in st]
        if len(other_ids) == 1:
            identifier = other_ids[0]
            completed_stages = completed_by_compound[identifier]
        else:
            raise MDExtendError(
                f"Initial stage '{production_stage}' has not completed in '{ws}' "
                f"(completed stages for {identifier!r}: {sorted(completed_stages)}).",
                expected=f"a completed '{production_stage}' stage before extending",
                found=f"completed stages: {sorted(completed_stages) or 'none'}",
                fix_suggestion=(
                    "Finish the initial run first with `dock2md md run --resume ...`, "
                    "then extend it with `dock2md md extend`."
                ),
            )

    ext_doc = _read_json_strict_optional(ext_path, label=EXTENSIONS_FILENAME)
    cont_doc = _read_json_strict_optional(cont_path, label=f"sim/{CONTINUATION_FILENAME}")
    manifest_doc = _read_json_strict_optional(shared_root / "run_manifest.json", label="run_manifest.json")

    legs: list[dict[str, Any]] = list(ext_doc.get("legs", [])) if ext_doc and isinstance(ext_doc.get("legs"), list) else []
    unfinished_leg: Optional[dict[str, Any]] = None
    completed_legs: list[dict[str, Any]] = []
    for leg in legs:
        if not isinstance(leg, dict):
            continue
        if leg.get("status") == "completed":
            completed_legs.append(leg)
        elif leg.get("status") in ("running", "failed"):
            unfinished_leg = leg

    warnings_list: list[str] = []
    if original_version and original_version != __version__:
        warnings_list.append(
            f"Workspace was originally run with Dock2MD {original_version}; "
            f"extending with Dock2MD {__version__} (recorded in {EXTENSIONS_FILENAME})."
        )

    # Resolve dt_ps, temperature, pressure, trajectory interval, and OpenMM settings
    dt_ps = float(protocol.get("timestep_fs", 2.0)) / 1000.0
    temperature_k = float(protocol.get("temperature_k", 300.0))
    if "pressure_bar" in protocol:
        pressure_bar: Optional[float] = (
            float(protocol["pressure_bar"]) if protocol["pressure_bar"] is not None else None
        )
    else:
        pressure_bar = 1.0

    if "trajectory_interval_ps" in protocol:
        trajectory_interval_ps: Optional[float] = (
            float(protocol["trajectory_interval_ps"])
            if protocol["trajectory_interval_ps"] is not None
            else None
        )
    else:
        trajectory_interval_ps = 10.0

    seed_raw = (prov_doc.get("replica") or {}).get("seed")
    if seed_raw is None:
        seed_raw = protocol.get("seed")
    seed: Optional[int] = int(seed_raw) if seed_raw is not None and int(seed_raw) != -1 else None

    # OpenMM parameters (friction, state report interval, checkpoint interval)
    friction_per_ps = 1.0
    state_report_interval_steps = 500
    checkpoint_interval_steps = 5000
    if cont_doc and isinstance(cont_doc.get("openmm"), dict):
        omm = cont_doc["openmm"]
        if omm.get("friction_per_ps") is not None:
            friction_per_ps = float(omm["friction_per_ps"])
        if omm.get("state_report_interval_steps") is not None:
            state_report_interval_steps = int(omm["state_report_interval_steps"])
        if omm.get("checkpoint_interval_steps") is not None:
            checkpoint_interval_steps = int(omm["checkpoint_interval_steps"])
    else:
        eff_omm = effective_config.get("openmm") or {}
        if eff_omm.get("friction_per_ps") is not None:
            friction_per_ps = float(eff_omm["friction_per_ps"])
        elif manifest_doc and isinstance(manifest_doc.get("md_stage"), dict):
            realization = ((manifest_doc["md_stage"].get("execution") or {}).get("realization") or {})
            if realization.get("friction_per_ps") is not None:
                friction_per_ps = float(realization["friction_per_ps"])
        if engine == "openmm":
            inferred_interval = _infer_openmm_state_report_interval(sim_dir / f"{production_stage}.state.csv")
            if inferred_interval is not None:
                state_report_interval_steps = inferred_interval

    # Determine initial_steps and current_steps.
    # For GROMACS, the frozen `sim/<prod>.mdp` is authoritative for `initial_steps`;
    # for OpenMM, `md.extensions.json` / `protocol` supply `initial_steps`.
    # In both engines, always cross-check the actual on-disk `.log` / `.state.csv`
    # so a manual continuation run outside Dock2MD never causes a 0-step no-op or
    # shrinks `.tpr` below `.cpt`.
    initial_steps: Optional[int] = None
    mdp_initial_steps: Optional[int] = None
    if engine == "gromacs":
        mdp_path = sim_dir / f"{production_stage}.mdp"
        if mdp_path.is_file():
            mdp_text = mdp_path.read_text(encoding="utf-8", errors="replace")
            extent = read_planned_stage_extent(mdp_text)
            if extent is not None:
                mdp_steps, mdp_dt = extent
                if mdp_dt is not None and mdp_dt > 0:
                    dt_ps = mdp_dt
                if mdp_steps > 0:
                    mdp_initial_steps = mdp_steps
            parsed_mdp = parse_mdp(mdp_path)
            if "nstxout-compressed" in parsed_mdp:
                try:
                    nstx = int(parsed_mdp["nstxout-compressed"])
                    trajectory_interval_ps = (nstx * dt_ps) if nstx > 0 else None
                except ValueError:
                    pass
    if mdp_initial_steps is not None:
        initial_steps = mdp_initial_steps
    elif ext_doc and isinstance(ext_doc.get("initial_steps"), int):
        initial_steps = int(ext_doc["initial_steps"])
    if initial_steps is None:
        prod_ns_cfg = float(protocol.get("production_length_ns", 10.0))
        initial_steps = max(1, int(round((prod_ns_cfg * 1000.0) / dt_ps)))

    current_steps: int = initial_steps
    if completed_legs:
        current_steps = max(current_steps, int(completed_legs[-1]["to_steps"]))
    elif cont_doc and isinstance(cont_doc.get("current_steps"), int):
        # For GROMACS without completed legs, prefer mdp_initial_steps unless CONTINUATION.json is strictly larger
        if engine == "gromacs" and mdp_initial_steps is not None:
            current_steps = max(mdp_initial_steps, int(cont_doc["current_steps"]))
        else:
            current_steps = int(cont_doc["current_steps"])

    # Always cross-check actual on-disk progress (when no unfinished leg is mid-flight)
    if unfinished_leg is None:
        if engine == "gromacs":
            log_path = sim_dir / f"{production_stage}.log"
            if log_path.is_file():
                step_time = parse_last_step_time(log_path.read_text(encoding="utf-8", errors="replace"))
                if step_time is not None and step_time[0] > current_steps:
                    warnings_list.append(
                        f"'{log_path.name}' already ends at step {step_time[0]} "
                        f"(beyond recorded step {current_steps}); using {step_time[0]} as current length."
                    )
                    current_steps = step_time[0]
        else:
            csv_last = _read_openmm_last_state_step(sim_dir / f"{production_stage}.state.csv")
            if csv_last is not None and csv_last > current_steps:
                warnings_list.append(
                    f"'{production_stage}.state.csv' already ends at step {csv_last} "
                    f"(beyond recorded step {current_steps}); using {csv_last} as current length."
                )
                current_steps = csv_last

    # Validate required engine files on disk
    if require_runnable_files:
        if engine == "gromacs":
            required = [f"{production_stage}.tpr", f"{production_stage}.cpt"]
            if trajectory_interval_ps is not None:
                required.append(f"{production_stage}.xtc")
            missing = [
                name for name in required
                if not (sim_dir / name).is_file() or (sim_dir / name).stat().st_size == 0
            ]
            if missing:
                raise MDExtendError(
                    f"Cannot extend GROMACS workspace '{ws}': required continuation file(s) missing or empty: "
                    f"{', '.join(missing)}.",
                    expected=f"non-empty {', '.join(required)} under '{sim_dir}'",
                    found=f"missing/empty: {', '.join(missing)}",
                    fix_suggestion=(
                        "Restore the missing GROMACS files into `sim/`. Dock2MD never silently restarts "
                        "an extension from scratch."
                    ),
                )
        else:
            missing_prep = [
                name for name in ("system.xml", "system.pdb")
                if not (prep_dir / name).is_file() or (prep_dir / name).stat().st_size == 0
            ]
            if missing_prep:
                raise MDExtendError(
                    f"Cannot extend OpenMM workspace '{ws}': required prepared system file(s) missing or empty "
                    f"under '{prep_dir}': {', '.join(missing_prep)}.",
                    fix_suggestion="Restore `prep/system.xml` and `prep/system.pdb` before extending.",
                )
            has_chk = (sim_dir / f"{production_stage}.chk").is_file() and (sim_dir / f"{production_stage}.chk").stat().st_size > 0
            has_xml = (sim_dir / f"{production_stage}.state.xml").is_file() and (sim_dir / f"{production_stage}.state.xml").stat().st_size > 0
            if not (has_chk or has_xml):
                raise MDExtendError(
                    f"Cannot extend OpenMM workspace '{ws}': neither '{production_stage}.chk' nor "
                    f"'{production_stage}.state.xml' exists (non-empty) under '{sim_dir}'.",
                    fix_suggestion=(
                        "Restore at least one continuation state file (`production.chk` or portable "
                        "`production.state.xml`). Dock2MD never silently restarts from `prep/system.pdb`."
                    ),
                )

    return WorkspaceExtendInfo(
        target=target,
        engine=engine,
        protocol_version=protocol_version,
        production_stage=production_stage,
        mode=mode,
        identifier=identifier,
        force_field_family=force_field_family,
        original_dock2md_version=original_version,
        dt_ps=dt_ps,
        initial_steps=initial_steps,
        current_steps=current_steps,
        temperature_k=temperature_k,
        pressure_bar=pressure_bar,
        friction_per_ps=friction_per_ps,
        trajectory_interval_ps=trajectory_interval_ps,
        state_report_interval_steps=state_report_interval_steps,
        checkpoint_interval_steps=checkpoint_interval_steps,
        seed=seed,
        effective_config=effective_config,
        extensions_doc=ext_doc,
        continuation_doc=cont_doc,
        unfinished_leg=unfinished_leg,
        completed_legs=completed_legs,
        warnings=warnings_list,
    )


# ==========================================================
# Target step calculation & md.extensions.json state machine
# ==========================================================


def compute_target_leg(
    info: WorkspaceExtendInfo,
    spec: ExtendDurationSpec,
) -> tuple[int, str, int, int, bool]:
    """
    Return `(ext_index, ext_stage_name, from_steps, to_steps, is_resuming_leg)`.
    """

    if spec.mode == "resume":
        if info.unfinished_leg is None:
            raise MDExtendError(
                f"No unfinished extension leg found in '{info.target.workspace}' to resume.",
                fix_suggestion=(
                    "To start a new extension leg instead, pass `+NS`, `--by NS`, or `--to NS`."
                ),
            )
        leg = info.unfinished_leg
        return (
            int(leg["ext_index"]),
            str(leg["stage"]),
            int(leg["from_steps"]),
            int(leg["to_steps"]),
            True,
        )

    if info.unfinished_leg is not None:
        leg = info.unfinished_leg
        raise MDExtendError(
            f"Previous extension leg '{leg['stage']}' (target {_fmt_number(float(leg['to_ns']))} ns) "
            f"did not finish (status={leg['status']!r}) in '{info.target.workspace}'.",
            expected="a completed prior extension leg before starting a new one",
            found=f"unfinished leg '{leg['stage']}' (status={leg['status']!r})",
            fix_suggestion=(
                f"Finish the interrupted extension first with: "
                f"`dock2md md extend --resume {info.target.workspace}`."
            ),
        )

    from_steps = info.current_steps
    if spec.mode == "by":
        assert spec.value_ns is not None
        delta_steps = int(round((spec.value_ns * 1000.0) / info.dt_ps))
        if delta_steps <= 0:
            raise MDExtendError(
                f"Requested extension +{spec.value_ns} ns rounds to {delta_steps} integration steps "
                f"at dt={info.dt_ps} ps (must be >= 1 step).",
            )
        to_steps = from_steps + delta_steps
    elif spec.mode == "to":
        assert spec.value_ns is not None
        to_steps = int(round((spec.value_ns * 1000.0) / info.dt_ps))
        if to_steps <= from_steps:
            raise MDExtendError(
                f"Requested total length {_fmt_number(spec.value_ns)} ns ({to_steps} steps) is not "
                f"greater than the already-completed length {_fmt_number(info.current_ns)} ns "
                f"({from_steps} steps) in '{info.target.workspace}'.",
                expected=f"a target total length strictly greater than {_fmt_number(info.current_ns)} ns",
                found=f"--to {_fmt_number(spec.value_ns)}",
                fix_suggestion=(
                    f"Use `--by {_fmt_number(spec.value_ns)}` (or `+{_fmt_number(spec.value_ns)}`) "
                    f"to ADD {_fmt_number(spec.value_ns)} ns, or pass `--to` larger than "
                    f"{_fmt_number(info.current_ns)}."
                ),
            )
    else:
        raise MDExtendError(f"Cannot compute target steps for mode {spec.mode!r}.")

    next_index = (max((int(l["ext_index"]) for l in info.completed_legs), default=0)) + 1
    ext_stage = f"{info.production_stage}_ext_{next_index:02d}"
    return next_index, ext_stage, from_steps, to_steps, False


def _upsert_extension_leg(
    workspace: Path,
    info: WorkspaceExtendInfo,
    leg_record: dict[str, Any],
) -> dict[str, Any]:
    """Atomically write/update `md.extensions.json` with `leg_record`."""
    ext_path = workspace / EXTENSIONS_FILENAME
    doc = _read_json_strict_optional(ext_path, label=EXTENSIONS_FILENAME)
    if doc is None:
        doc = {
            "schema_version": EXTENSIONS_SCHEMA_VERSION,
            "engine": info.engine,
            "protocol_version": info.protocol_version,
            "production_stage": info.production_stage,
            "initial_steps": info.initial_steps,
            "initial_ns": info.initial_ns,
            "dt_ps": info.dt_ps,
            "legs": [],
        }
    legs = list(doc.get("legs") or [])
    replaced = False
    for idx, existing in enumerate(legs):
        if isinstance(existing, dict) and existing.get("ext_index") == leg_record["ext_index"]:
            legs[idx] = leg_record
            replaced = True
            break
    if not replaced:
        legs.append(leg_record)
    doc["legs"] = legs
    _atomic_write_json(ext_path, doc)
    return doc


def _write_extension_stage_record(
    sim_dir: Path,
    ext_stage: str,
    completed_at: str,
    commands_executed: list[StageExecutionRecord],
    equilibration_evidence: Optional[dict[str, Any]] = None,
) -> None:
    """Write `sim/stage_records/<ext_stage>.json` matching DD-327 schema."""
    try:
        payload = {
            "schema": 1,
            "stage": ext_stage,
            "completed_at": completed_at,
            "effective_mdp": None,
            "equilibration_evidence": equilibration_evidence,
            "commands_executed": [dataclasses.asdict(r) for r in commands_executed],
            "continued": True,
        }
        rec_path = sim_dir / "stage_records" / f"{ext_stage}.json"
        _atomic_write_json(rec_path, payload)
    except Exception as exc:
        logger.warning("Could not write stage record for '%s': %s", ext_stage, exc)


# ==========================================================
# GROMACS extension runner
# ==========================================================


def _run_mdrun_forwarding_signals(
    cmd: list[str],
    cwd: Path,
    forwarded: list[int],
    timeout: Optional[float] = None,
) -> subprocess.CompletedProcess:
    """
    Mirror `simulation_engine._run_mdrun_forwarding_signals` (DD-445)
    without modifying frozen `simulation_engine.py`.
    """
    handled = (threading.current_thread() is threading.main_thread()) and (sys.platform != "win32")
    process = subprocess.Popen(
        cmd,
        cwd=cwd,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        encoding="utf-8",
        errors="replace",
        start_new_session=handled,
    )
    previous: dict[int, Any] = {}
    if handled:
        def _forward(signum: int, _frame: Any) -> None:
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
            stdout, stderr = process.communicate(timeout=timeout)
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
            signal.signal(signum, handler if handler is not None else signal.SIG_DFL)
    return subprocess.CompletedProcess(cmd, process.returncode, stdout, stderr)


def _backup_file_once(src: Path, dst: Path) -> None:
    if src.is_file() and not dst.exists():
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(src, dst)


def _extend_gromacs(
    info: WorkspaceExtendInfo,
    *,
    ext_stage: str,
    from_steps: int,
    to_steps: int,
    gmx_bin: Optional[str],
    nt: Optional[int],
    device_flags: tuple[str, ...],
    records: list[StageExecutionRecord],
) -> tuple[str, Optional[dict[str, Any]]]:
    """
    Extend a GROMACS production trajectory in place via idempotent
    `gmx convert-tpr -until <target_ps>` + `gmx mdrun -cpi`.
    """

    try:
        gmx = resolve_binary("gmx", override=gmx_bin)
    except DockingRunnerError as exc:
        raise MDExtendError(str(exc)) from exc

    sim_dir = info.target.workspace / "sim"
    prod = info.production_stage
    tpr_path = sim_dir / f"{prod}.tpr"
    tpr_ext0 = sim_dir / f"{prod}.tpr.ext0"
    cpt_path = sim_dir / f"{prod}.cpt"
    cpt_prev = sim_dir / f"{prod}_prev.cpt"
    xtc_path = sim_dir / f"{prod}.xtc"
    log_path = sim_dir / f"{prod}.log"
    deffnm = sim_dir / prod

    # 1. Preserve original .tpr once and back up pre-extension checkpoint(s).
    _backup_file_once(tpr_path, tpr_ext0)
    backup_dir = sim_dir / "checkpoints"
    _backup_file_once(cpt_path, backup_dir / f"{ext_stage}_base.cpt")
    _backup_file_once(cpt_prev, backup_dir / f"{ext_stage}_base_prev.cpt")

    tmp_tpr = sim_dir / f"{prod}.ext.tmp.tpr"

    # 2. Idempotent exact-64-bit-integer `gmx convert-tpr -nsteps <to_steps>` -> atomic replace.
    #    Preferred over `-until <float_ps>` because single-precision GROMACS builds parse
    #    `-until` as a 32-bit float and can round off by +/-1 step at long durations, whereas
    #    `-nsteps <to_steps>` is exact and idempotent for Dock2MD's `init-step=0` `.tpr`s.
    convert_cmd = [
        gmx, "convert-tpr",
        "-s", str(tpr_path),
        "-nsteps", str(to_steps),
        "-o", str(tmp_tpr),
    ]
    t0 = time.monotonic()
    try:
        conv_res = subprocess.run(
            convert_cmd, cwd=sim_dir, capture_output=True, text=True,
            encoding="utf-8", errors="replace", check=False,
        )
    except OSError as exc:
        raise MDExtendError(f"Could not execute `gmx convert-tpr`: {exc}") from exc
    conv_wall = time.monotonic() - t0
    records.append(StageExecutionRecord(
        stage=ext_stage, label="convert-tpr",
        command=" ".join(convert_cmd),
        exit_code=conv_res.returncode, wall_seconds=conv_wall,
    ))
    if conv_res.returncode != 0 or not tmp_tpr.is_file() or tmp_tpr.stat().st_size == 0:
        tmp_tpr.unlink(missing_ok=True)
        raise MDExtendError(
            f"`gmx convert-tpr` failed (exit {conv_res.returncode}) for '{info.target.workspace}'.\n"
            f"stdout:\n{conv_res.stdout[-2000:]}\nstderr:\n{conv_res.stderr[-2000:]}",
            fix_suggestion=(
                f"Your original checkpoint backup is intact at '{backup_dir / f'{ext_stage}_base.cpt'}'."
            ),
        )
    os.replace(tmp_tpr, tpr_path)

    # 3. `gmx mdrun -s <tpr> -cpi <cpt> -deffnm <deffnm>` (default -append; zero fallback!)
    mdrun_cmd = [
        gmx, "mdrun",
        "-s", str(tpr_path),
        "-cpi", str(cpt_path),
        "-deffnm", str(deffnm),
    ]
    if nt is not None:
        mdrun_cmd += ["-nt", str(nt)]
    mdrun_cmd += list(device_flags)

    forwarded: list[int] = []
    t1 = time.monotonic()
    try:
        mdrun_res = _run_mdrun_forwarding_signals(mdrun_cmd, sim_dir, forwarded)
    except OSError as exc:
        raise MDExtendError(f"Could not execute `gmx mdrun`: {exc}") from exc
    mdrun_wall = time.monotonic() - t1

    exit_code = -forwarded[0] if forwarded else mdrun_res.returncode
    records.append(StageExecutionRecord(
        stage=ext_stage, label="mdrun-extend",
        command=" ".join(mdrun_cmd),
        exit_code=exit_code, wall_seconds=mdrun_wall,
    ))

    if forwarded:
        sig_name = signal.Signals(forwarded[0]).name
        raise SimulationInterrupted(
            f"Extension leg '{ext_stage}' was interrupted by {sig_name} (forwarded to mdrun, "
            f"exit {mdrun_res.returncode}). Re-run `dock2md md extend --resume {info.target.workspace}` "
            "to finish this extension from the latest checkpoint."
        )

    if mdrun_res.returncode != 0:
        raise MDExtendError(
            f"`gmx mdrun -cpi` exited {mdrun_res.returncode} during extension '{ext_stage}'.\n"
            f"stdout:\n{mdrun_res.stdout[-3000:]}\nstderr:\n{mdrun_res.stderr[-3000:]}",
            fix_suggestion=(
                "Dock2MD never silently restarts an extension from scratch. Inspect the error above; "
                f"your pre-extension checkpoint backup is preserved at '{backup_dir / f'{ext_stage}_base.cpt'}'. "
                f"If the checkpoint advanced cleanly before failing, run `dock2md md extend --resume {info.target.workspace}`."
            ),
        )

    # 4. Invalidate stale MDAnalysis XTC offset cache (PR #7 / 356cd71) immediately.
    if xtc_path.exists():
        clear_stale_xtc_offsets(xtc_path)

    # 5. Verify required outputs and completion extent.
    required_out = [f"{prod}.gro", f"{prod}.log", f"{prod}.edr", f"{prod}.cpt"]
    if info.trajectory_interval_ps is not None:
        required_out.append(f"{prod}.xtc")
    problems = []
    for name in required_out:
        p = sim_dir / name
        if not p.is_file():
            problems.append(f"{name} is missing")
        elif p.stat().st_size == 0:
            problems.append(f"{name} is empty")
    if problems:
        raise MDExtendError(
            f"Extension '{ext_stage}': `gmx mdrun` exited 0 but output is incomplete "
            f"({'; '.join(problems)} in '{sim_dir}')."
        )

    log_text = log_path.read_text(encoding="utf-8", errors="replace")
    if not is_stage_finished(log_text):
        raise MDExtendError(
            f"Extension '{ext_stage}': `gmx mdrun` exited 0 but '{log_path.name}' does not end "
            "with GROMACS's 'Finished mdrun on rank' completion marker."
        )
    last_st = parse_last_step_time(log_text)
    if last_st is None:
        raise MDExtendError(
            f"Extension '{ext_stage}': `gmx mdrun` exited 0 but '{log_path.name}' contains no "
            "parseable `Step / Time` block to verify target step completion.",
        )
    if last_st[0] < to_steps:
        raise MDExtendError(
            f"Extension '{ext_stage}' ended at step {last_st[0]} instead of target {to_steps} "
            f"in '{log_path.name}'.",
            fix_suggestion=f"Run `dock2md md extend --resume {info.target.workspace}` to continue to step {to_steps}.",
        )

    # 6. Re-capture equilibration evidence on the extended log (best-effort).
    eq_dict: Optional[dict[str, Any]] = None
    try:
        evidence = assess_stage(log_path, prod, reference_temperature_k=info.temperature_k)
        if evidence is not None:
            eq_dict = evidence.as_dict()
    except Exception as exc:
        logger.warning("Could not capture equilibration evidence for '%s': %s", ext_stage, exc)

    return "gmx_cpi_append", eq_dict


# ==========================================================
# OpenMM extension runner
# ==========================================================


def _extend_openmm(
    info: WorkspaceExtendInfo,
    *,
    ext_stage: str,
    from_steps: int,
    to_steps: int,
    is_resuming_leg: bool,
    platform_name: str,
    records: list[StageExecutionRecord],
) -> tuple[str, list[str]]:
    """
    Extend an OpenMM production trajectory in place from `production.chk`
    (with explicit, logged fallback to portable `production.state.xml`),
    enforcing DD-371 DCD/CSV truncation and post-run continuity verification.
    """

    try:
        from openmm import (
            LangevinMiddleIntegrator,
            MonteCarloBarostat,
            OpenMMException,
            Platform,
            XmlSerializer,
            unit,
        )
        from openmm.app import DCDReporter, PDBFile, Simulation, StateDataReporter
    except ImportError as exc:
        raise MDExtendError(
            f"OpenMM is not installed in the active environment ({exc}); cannot extend an OpenMM workspace."
        ) from exc

    from .openmm_backend import (
        _check_stage_continuity,
        _truncate_dcd_to_frames,
        _truncate_state_table_to_step,
    )

    sim_dir = info.target.workspace / "sim"
    prep_dir = info.target.shared_root / "prep"
    prod = info.production_stage

    system_xml = prep_dir / "system.xml"
    system_pdb = prep_dir / "system.pdb"
    chk_path = sim_dir / f"{prod}.chk"
    state_xml_path = sim_dir / f"{prod}.state.xml"
    dcd_path = sim_dir / f"{prod}.dcd"
    state_csv_path = sim_dir / f"{prod}.state.csv"

    # 1. Pre-extension backups (once per leg).
    backup_dir = sim_dir / "checkpoints"
    _backup_file_once(chk_path, backup_dir / f"{ext_stage}_base.chk")
    _backup_file_once(state_xml_path, backup_dir / f"{ext_stage}_base.state.xml")

    # 2. Rebuild exact System + Barostat + LangevinMiddleIntegrator.
    stage_system = XmlSerializer.deserialize(system_xml.read_text(encoding="utf-8"))
    topology = PDBFile(str(system_pdb)).topology

    temperature = info.temperature_k * unit.kelvin
    timestep = info.dt_ps * unit.picosecond
    integrator = LangevinMiddleIntegrator(
        temperature,
        info.friction_per_ps / unit.picosecond,
        timestep,
    )
    if info.pressure_bar is not None:
        has_barostat = any(
            isinstance(stage_system.getForce(i), MonteCarloBarostat)
            for i in range(stage_system.getNumForces())
        )
        if not has_barostat:
            stage_system.addForce(
                MonteCarloBarostat(info.pressure_bar * unit.bar, temperature)
            )

    simulation = Simulation(
        topology, stage_system, integrator, Platform.getPlatformByName(platform_name),
    )

    # 3. Load continuation state: binary .chk preferred, explicit logged fallback to portable .state.xml.
    continuation_mode: str
    notes: list[str] = []
    chk_error: Optional[str] = None
    if chk_path.is_file() and chk_path.stat().st_size > 0:
        try:
            simulation.loadCheckpoint(str(chk_path))
            continuation_mode = "openmm_chk"
        except (OpenMMException, Exception) as exc:
            chk_error = str(exc)
            continuation_mode = ""
    else:
        chk_error = "checkpoint file missing or empty"
        continuation_mode = ""

    if not continuation_mode:
        if not (state_xml_path.is_file() and state_xml_path.stat().st_size > 0):
            raise MDExtendError(
                f"Failed to load OpenMM checkpoint '{chk_path}' ({chk_error}), and portable fallback "
                f"'{state_xml_path}' is missing or empty.",
                fix_suggestion=(
                    "Restore a compatible `production.chk` or portable `production.state.xml`. "
                    "Dock2MD never silently restarts an extension from `prep/system.pdb`."
                ),
            )
        try:
            simulation.loadState(str(state_xml_path))
            continuation_mode = "openmm_state_xml"
        except (OpenMMException, Exception) as exc:
            raise MDExtendError(
                f"Failed to load both OpenMM checkpoint '{chk_path}' ({chk_error}) and portable state "
                f"'{state_xml_path}' ({exc}).",
                fix_suggestion="Verify `prep/system.xml` matches the state files and retry.",
            ) from exc
        note = (
            f"Binary checkpoint '{chk_path.name}' could not be loaded on platform '{platform_name}' "
            f"({chk_error}); continued from portable '{state_xml_path.name}' "
            "(exact positions, velocities, periodic box, step/time; fresh Langevin RNG stream)."
        )
        notes.append(note)
        logger.warning(note)
        print(f"Warning: {note}", file=sys.stderr)

    # 4. Verify loaded step count strictly before appending to DCD/CSV!
    loaded_step = int(simulation.currentStep)
    if is_resuming_leg:
        if loaded_step < from_steps or loaded_step > to_steps:
            raise MDExtendError(
                f"Loaded OpenMM state is at step {loaded_step}, outside resuming leg '{ext_stage}' "
                f"range [{from_steps}, {to_steps}]. Refusing to append.",
            )
    else:
        if loaded_step != from_steps:
            raise MDExtendError(
                f"Loaded OpenMM state is at step {loaded_step}, expected completed step {from_steps} "
                f"before starting '{ext_stage}'. Refusing to append to protect trajectory continuity.",
                expected=f"step {from_steps}",
                found=f"step {loaded_step}",
                fix_suggestion=(
                    "Check whether `production.chk`/`production.state.xml` belong to this workspace "
                    "or whether an earlier extension was interrupted (use `--resume`)."
                ),
            )

    # 5. Truncate existing DCD / state CSV back to `loaded_step` (DD-371) and attach append reporters.
    report_interval: Optional[int] = None
    active_dcd_path: Optional[Path] = None
    if info.trajectory_interval_ps is not None:
        report_interval = max(1, int(round(info.trajectory_interval_ps / info.dt_ps)))
        active_dcd_path = dcd_path
        keep_frames = loaded_step // report_interval
        if dcd_path.is_file() and dcd_path.stat().st_size > 0:
            try:
                _truncate_dcd_to_frames(dcd_path, keep_frames)
            except SimulationError as exc:
                raise MDExtendError(str(exc)) from exc
            append_dcd = True
        elif keep_frames == 0:
            append_dcd = False
        else:
            raise MDExtendError(
                f"Expected '{dcd_path}' with at least {keep_frames} frame(s) at step {loaded_step}, "
                "but the DCD trajectory is missing or empty.",
                fix_suggestion="Restore `sim/production.dcd` before extending.",
            )
        simulation.reporters.append(
            DCDReporter(str(dcd_path), report_interval, append=append_dcd)
        )

    append_csv = state_csv_path.is_file() and state_csv_path.stat().st_size > 0
    if append_csv:
        _truncate_state_table_to_step(state_csv_path, loaded_step)
    simulation.reporters.append(
        StateDataReporter(
            str(state_csv_path),
            info.state_report_interval_steps,
            append=append_csv,
            step=True,
            time=True,
            potentialEnergy=True,
            kineticEnergy=True,
            totalEnergy=True,
            temperature=True,
            volume=True,
            density=True,
        )
    )

    # 6. Chunked stepping with clean SIGTERM/SIGINT checkpointing.
    interrupted_sig: list[int] = []
    handled = threading.current_thread() is threading.main_thread()
    previous_handlers: dict[int, Any] = {}
    if handled:
        def _on_sig(signum: int, _frame: Any) -> None:
            if not interrupted_sig:
                interrupted_sig.append(signum)

        for signum in (signal.SIGTERM, signal.SIGINT):
            previous_handlers[signum] = signal.signal(signum, _on_sig)

    def _save_checkpoint_atomic() -> None:
        tmp_chk = chk_path.with_suffix(".chk.tmp")
        simulation.saveCheckpoint(str(tmp_chk))
        os.replace(tmp_chk, chk_path)

    def _save_state_atomic() -> None:
        tmp_xml = state_xml_path.with_suffix(".xml.tmp")
        simulation.saveState(str(tmp_xml))
        os.replace(tmp_xml, state_xml_path)

    try:
        chunk_size = max(1, info.checkpoint_interval_steps)
        while simulation.currentStep < to_steps:
            if interrupted_sig:
                break
            t_chunk = time.monotonic()
            step_this_chunk = min(chunk_size, to_steps - simulation.currentStep)
            simulation.step(step_this_chunk)
            _save_checkpoint_atomic()
            _save_state_atomic()
            records.append(StageExecutionRecord(
                stage=ext_stage,
                label="openmm-extend",
                command=f"openmm.Simulation.step({step_this_chunk}) [platform={platform_name}, mode={continuation_mode}]",
                exit_code=0,
                wall_seconds=time.monotonic() - t_chunk,
            ))
    except Exception as exc:
        raise MDExtendError(
            f"OpenMM extension '{ext_stage}' failed at step {simulation.currentStep}: {exc}",
            fix_suggestion=(
                f"Your pre-extension backups are preserved under '{backup_dir}'. "
                f"If a checkpoint saved progress, run `dock2md md extend --resume {info.target.workspace}`."
            ),
        ) from exc
    finally:
        for signum, handler in previous_handlers.items():
            signal.signal(signum, handler if handler is not None else signal.SIG_DFL)

    if interrupted_sig:
        sig_num = interrupted_sig[0]
        sig_name = signal.Signals(sig_num).name
        _save_checkpoint_atomic()
        _save_state_atomic()
        records.append(StageExecutionRecord(
            stage=ext_stage,
            label="openmm-extend",
            command=f"interrupted at step {simulation.currentStep} by {sig_name}",
            exit_code=-sig_num,
            wall_seconds=0.0,
        ))
        raise SimulationInterrupted(
            f"OpenMM extension '{ext_stage}' was interrupted by {sig_name} at step "
            f"{simulation.currentStep}/{to_steps}; checkpoint saved. "
            f"Re-run `dock2md md extend --resume {info.target.workspace}` to finish."
        )

    # 7. Final save + DD-371 continuity verification.
    _save_checkpoint_atomic()
    _save_state_atomic()
    if int(simulation.currentStep) != to_steps:
        raise MDExtendError(
            f"OpenMM extension '{ext_stage}' finished at step {simulation.currentStep}, expected {to_steps}."
        )
    try:
        _check_stage_continuity(
            prod, active_dcd_path, state_csv_path, to_steps, report_interval,
        )
    except SimulationError as exc:
        raise MDExtendError(str(exc)) from exc

    return continuation_mode, notes


# ==========================================================
# PreparedSystem / SimulationRun reconstruction & atomic re-analysis
# ==========================================================


def _reconstruct_prepared_system(info: WorkspaceExtendInfo) -> PreparedSystem:
    """
    Reconstruct a read-only `PreparedSystem` directly from `prep/` +
    `run_manifest.json` without re-running parameterization or solvation.
    """

    prep_dir = info.target.shared_root / "prep"
    manifest_doc = _read_json_optional(info.target.shared_root / "run_manifest.json") or {}
    md_stage_doc = manifest_doc.get("md_stage") if isinstance(manifest_doc.get("md_stage"), dict) else {}
    lig_param_doc = md_stage_doc.get("ligand_parameterization") if isinstance(md_stage_doc.get("ligand_parameterization"), dict) else {}
    solv_doc = md_stage_doc.get("solvation") if isinstance(md_stage_doc.get("solvation"), dict) else None
    input_prov = md_stage_doc.get("input_provenance") if isinstance(md_stage_doc.get("input_provenance"), dict) else {}

    receptor_src_raw = (
        input_prov.get("receptor_source_path")
        or info.effective_config.get("receptor_path")
        or info.effective_config.get("docked_complex_path")
        or str(prep_dir / "derived_receptor.pdb")
    )
    receptor_src = Path(str(receptor_src_raw))
    if not receptor_src.is_file() and (prep_dir / "derived_receptor.pdb").is_file():
        receptor_src = prep_dir / "derived_receptor.pdb"

    receptor_ff = str(input_prov.get("receptor_force_field") or "unknown")
    ions_added = dict((solv_doc or {}).get("ions_added") or {})
    water_model = str((solv_doc or {}).get("water_model") or "tip3p")
    gmx_ver = str(md_stage_doc.get("gromacs_version") or "unknown")
    declared_q = float(md_stage_doc.get("declared_net_charge") or 0.0)
    actual_q = float(md_stage_doc.get("actual_net_charge") or 0.0)

    ligand_topology: Any = None
    if info.mode != "apo":
        source_val = str(lig_param_doc.get("source") or "generated").lower()
        param_source = ParameterSource.PROVIDED if source_val == "provided" else ParameterSource.GENERATED
        native = NativeLigandParameters(
            backend_identity=str(lig_param_doc.get("backend_identity") or "unknown"),
            backend_tool_version=str(lig_param_doc.get("backend_tool_version") or "unknown"),
            force_field_family=info.force_field_family,
            force_field_version=str(lig_param_doc.get("force_field_version") or "unknown"),
            charge_method=str(lig_param_doc.get("charge_method") or "unknown"),
            atom_typing_method=str(lig_param_doc.get("atom_typing_method") or "unknown"),
            source=param_source,
            topology_path=prep_dir / ("system.xml" if info.engine == "openmm" else "system.top"),
            coordinate_path=prep_dir / ("system.pdb" if info.engine == "openmm" else "ionized.gro"),
            parameter_quality_notes=tuple(lig_param_doc.get("parameter_quality_notes") or ()),
            backend_run_diagnostics="reconstructed for md extend re-analysis",
            net_charge=0.0,
        )
        if info.engine == "gromacs":
            itp_path: Optional[Path] = None
            if info.continuation_doc and isinstance(info.continuation_doc.get("files"), dict):
                itp_entry = info.continuation_doc["files"].get("ligand_itp")
                if isinstance(itp_entry, dict) and itp_entry.get("path"):
                    cand = info.target.shared_root / str(itp_entry["path"])
                    if cand.is_file():
                        itp_path = cand
            if itp_path is None:
                itp_path = _find_gromacs_ligand_itp(info.target.shared_root)
            if itp_path is None:
                raise MDExtendError(
                    f"Could not locate the ligand `.itp` topology under '{info.target.shared_root}' "
                    "to run GROMACS trajectory re-analysis.",
                    fix_suggestion=(
                        "Ensure `prep/system.top` or `param/*.itp` is intact, or pass `--no-analyze` "
                        "to extend without re-running analysis."
                    ),
                )
            ligand_topology = GromacsLigandTopology(
                itp_path=itp_path,
                coordinate_path=prep_dir / "ligand_docked.gro",
                exporter_identity="reconstructed",
                exporter_tool_identity="reconstructed",
                exporter_tool_version="unknown",
                native_parameters=native,
            )
        else:
            ligand_topology = native

    if info.engine == "openmm":
        topology_path = prep_dir / "system.xml"
        coordinate_path = prep_dir / "system.pdb"
    else:
        topology_path = prep_dir / "system.top" if (prep_dir / "system.top").is_file() else prep_dir / "receptor.top"
        coordinate_path = prep_dir / "ionized.gro"

    provenance = PreparationProvenance(
        ligand_topology=ligand_topology,
        receptor_source_path=receptor_src,
        receptor_force_field=receptor_ff,
        ions_added=ions_added,
        gmx_version=gmx_ver,
        resolved_solvation=solv_doc,
    )
    return PreparedSystem(
        topology_path=topology_path,
        coordinate_path=coordinate_path,
        force_field_family=info.force_field_family,
        water_model=water_model,
        declared_net_charge=declared_q,
        actual_net_charge=actual_q,
        provenance=provenance,
    )


def _resolve_analysis_settings(info: WorkspaceExtendInfo, prepared: PreparedSystem) -> dict[str, Any]:
    """Resolve analysis capabilities and opt-in params from `CONTINUATION.json` or safe defaults."""
    cont_analysis = (
        info.continuation_doc.get("analysis")
        if info.continuation_doc and isinstance(info.continuation_doc.get("analysis"), dict)
        else None
    )
    if cont_analysis and cont_analysis.get("capabilities"):
        capabilities = frozenset(str(c) for c in cont_analysis["capabilities"])
        expected_raw = cont_analysis.get("expected_interactions")
        expected_path = Path(expected_raw) if expected_raw and Path(expected_raw).is_file() else None
        if "reference_interactions" in capabilities and expected_path is None:
            logger.warning(
                "Dropping opt-in capability 'reference_interactions' during re-analysis because "
                "expected_interactions file %r is no longer accessible.",
                expected_raw,
            )
            capabilities = capabilities - {"reference_interactions"}
        return {
            "capabilities": capabilities,
            "expected_interactions": expected_path,
            "water_site_reference": cont_analysis.get("water_site_reference"),
            "water_site_atoms": cont_analysis.get("water_site_atoms"),
            "water_site_cutoff_nm": cont_analysis.get("water_site_cutoff_nm"),
        }

    if info.engine == "openmm":
        caps = DEFAULT_OPENMM_CAPABILITIES if prepared.has_ligand else (DEFAULT_OPENMM_CAPABILITIES & DEFAULT_APO_CAPABILITIES)
    else:
        caps = DEFAULT_CAPABILITIES if prepared.has_ligand else DEFAULT_APO_CAPABILITIES
    return {
        "capabilities": caps,
        "expected_interactions": None,
        "water_site_reference": None,
        "water_site_atoms": None,
        "water_site_cutoff_nm": None,
    }


def _reanalyze_extended_workspace(
    info: WorkspaceExtendInfo,
    *,
    gmx_bin: Optional[str],
) -> None:
    """
    Atomically re-run `AnalysisEngine`, figures, and `report.md` into
    `analysis.staging/` and swap over `analysis/` only on complete success.
    """

    logging.getLogger("plip").setLevel(logging.WARNING)
    logging.getLogger("MDAnalysis").setLevel(logging.WARNING)

    ws = info.target.workspace
    sim_dir = ws / "sim"
    prod = info.production_stage

    prepared = _reconstruct_prepared_system(info)
    coord_file = sim_dir / (f"{prod}.state.xml" if info.engine == "openmm" else f"{prod}.gro")
    cpt_file = sim_dir / (f"{prod}.chk" if info.engine == "openmm" else f"{prod}.cpt")
    sim_run = SimulationRun(
        authoritative_state=AuthoritativeState(
            coordinate_path=coord_file,
            checkpoint_path=cpt_file if cpt_file.is_file() else None,
        ),
        stage_status={prod: "completed"},
    )

    ligand_cfg = info.effective_config.get("ligand") or {}
    chemistry_basis = ligand_cfg.get("chemistry_basis")
    ligand_source = ligand_cfg.get("ligand_source")
    settings = _resolve_analysis_settings(info, prepared)

    staging_dir = ws / "analysis.staging"
    analysis_dir = ws / "analysis"
    prev_dir = ws / "analysis.prev"

    # Crash recovery: if a previous run died between moving `analysis/` -> `analysis.prev`
    # and moving `analysis.staging/` -> `analysis/`, restore `analysis.prev` first and
    # NEVER delete `analysis.prev` while `analysis/` is absent.
    if (
        not analysis_dir.exists()
        and not analysis_dir.is_symlink()
        and (prev_dir.exists() or prev_dir.is_symlink())
    ):
        os.replace(prev_dir, analysis_dir)

    if staging_dir.exists() or staging_dir.is_symlink():
        _remove_path(staging_dir)

    try:
        analysis_engine = AnalysisEngine(gmx_bin=gmx_bin)
        result = analysis_engine.run(
            prepared,
            sim_run,
            staging_dir,
            identifier=info.identifier,
            chemistry_basis=chemistry_basis,
            ligand_source=ligand_source,
            capabilities=settings["capabilities"],
            engine=info.engine,
            production_stage_name=prod,
            expected_interactions=settings["expected_interactions"],
            water_site_reference=settings["water_site_reference"],
            water_site_atoms=settings["water_site_atoms"],
            water_site_cutoff_nm=settings["water_site_cutoff_nm"],
        )
        figures_written, figures_failed = write_analysis_figures(staging_dir)
        for stem, reason in figures_failed.items():
            logger.warning("Could not draw the %s figure: %s", stem, reason)
        write_analysis_report_markdown(
            staging_dir / "report.md",
            result,
            figures=[f"{FIGURES_DIRNAME}/{path.name}" for path in figures_written.values()],
        )
    except Exception:
        try:
            _remove_path(staging_dir)
        except OSError:
            pass
        raise

    # Atomic-style swap: original `analysis/` is only replaced once staging succeeded.
    # Safe for both regular directories and symlinks (e.g. `/mnt/d/` output routing).
    if (analysis_dir.exists() or analysis_dir.is_symlink()) and (prev_dir.exists() or prev_dir.is_symlink()):
        _remove_path(prev_dir)
    if analysis_dir.exists() or analysis_dir.is_symlink():
        os.replace(analysis_dir, prev_dir)
    try:
        os.replace(staging_dir, analysis_dir)
    except Exception:
        if (prev_dir.exists() or prev_dir.is_symlink()) and not (analysis_dir.exists() or analysis_dir.is_symlink()):
            os.replace(prev_dir, analysis_dir)
        raise
    if prev_dir.exists() or prev_dir.is_symlink():
        try:
            _remove_path(prev_dir)
        except OSError as exc:
            logger.warning("Could not remove previous backup '%s': %s", prev_dir, exc)


# ==========================================================
# Manifest & PROVENANCE.md update
# ==========================================================


def _update_manifest_and_provenance(
    info: WorkspaceExtendInfo,
    *,
    ext_doc: dict[str, Any],
    ext_stage: Optional[str],
    to_steps: int,
    commands: list[StageExecutionRecord],
    equilibration_evidence: Optional[dict[str, Any]],
) -> None:
    """
    Update `shared_root/run_manifest.json` while strictly preserving original
    protocol provenance (`derived_parameters`, `effective_mdp`, original
    `dock2md_version`, original `provenance`, `input_provenance`,
    `structure_triage`, `replicas`), and regenerate `PROVENANCE.md` +
    `CITATION.txt`. Leaves unextended manifests completely untouched.
    """

    legs = list(ext_doc.get("legs") or [])
    if not legs:
        # Never mutate an unextended run's manifest (e.g. `--analyze-only` on an unextended run).
        return

    shared_root = info.target.shared_root
    manifest_path = shared_root / "run_manifest.json"
    raw = _read_json_optional(manifest_path)
    if raw is None or not isinstance(raw.get("md_stage"), dict):
        logger.warning("No readable run_manifest.json at '%s'; skipping manifest update.", manifest_path)
        return

    try:
        manifest = RunManifest.from_dict(raw)
    except Exception as exc:
        logger.warning("Could not parse run_manifest.json at '%s' (%s); skipping manifest update.", manifest_path, exc)
        return

    md_stage = manifest.md_stage
    if md_stage is None:
        return

    prod = info.production_stage
    is_primary_replica = (info.target.replica_index is None) or (info.target.replica_index == 1)

    # Update per-replica record in `md_stage.replicas` if multi-replica
    if md_stage.replicas and info.target.replica_label:
        for rep in md_stage.replicas:
            if not isinstance(rep, dict):
                continue
            if rep.get("label") == info.target.replica_label or rep.get("index") == info.target.replica_index:
                rep["extensions"] = legs
                if ext_stage:
                    rep_status = dict(rep.get("stage_status") or {})
                    rep_status[ext_stage] = "completed"
                    rep["stage_status"] = rep_status
                break

    if is_primary_replica:
        md_stage.extensions = legs
        if ext_stage:
            stage_status = dict(md_stage.stage_status or {})
            stage_status[ext_stage] = "completed"
            md_stage.stage_status = stage_status

            wall = sum(r.wall_seconds for r in commands)
            stage_wall = dict(md_stage.stage_wall_seconds or {})
            stage_wall[ext_stage] = stage_wall.get(ext_stage, 0.0) + wall
            md_stage.stage_wall_seconds = stage_wall

            existing_cmds = list(md_stage.commands_executed or [])
            for rec in commands:
                existing_cmds.append({
                    "stage": rec.stage,
                    "label": rec.label,
                    "command": rec.command,
                    "exit_code": rec.exit_code,
                    "wall_seconds": rec.wall_seconds,
                })
            md_stage.commands_executed = existing_cmds

            sim_dir = info.target.workspace / "sim"
            coord_path = sim_dir / (f"{prod}.state.xml" if info.engine == "openmm" else f"{prod}.gro")
            cpt_path = sim_dir / (f"{prod}.chk" if info.engine == "openmm" else f"{prod}.cpt")
            lineage = list(md_stage.checkpoint_lineage or [])
            lineage.append({
                "stage": ext_stage,
                "checkpoint_path": str(cpt_path) if cpt_path.is_file() else None,
                "coordinate_path": str(coord_path),
            })
            md_stage.checkpoint_lineage = lineage

        if equilibration_evidence is not None:
            eq_map = dict(md_stage.equilibration_evidence or {})
            eq_map[prod] = equilibration_evidence
            md_stage.equilibration_evidence = eq_map

    # Preserve original `manifest.dock2md_version` and `manifest.provenance` (command_line,
    # original tool versions); only add newly invoked dependency keys that were not recorded before.
    ext_prov = capture_run_provenance()
    if manifest.provenance is not None and ext_prov.dependency_versions:
        existing_deps = dict(manifest.provenance.dependency_versions or {})
        for dep_key, dep_ver in ext_prov.dependency_versions.items():
            existing_deps.setdefault(dep_key, dep_ver)
        manifest.provenance.dependency_versions = existing_deps

    manifest.write(manifest_path)

    # Regenerate PROVENANCE.md and CITATION.txt best-effort.
    try:
        provenance_path = shared_root / "PROVENANCE.md"
        citation_path = shared_root / "CITATION.txt"
        write_citation_file(citation_path, manifest)

        sys_desc = None
        if info.effective_config.get("docked_complex_path"):
            sys_desc = f"complex `{Path(str(info.effective_config['docked_complex_path'])).name}`"
            if info.effective_config.get("reference_ligand_path"):
                sys_desc += f", chemistry from `{Path(str(info.effective_config['reference_ligand_path'])).name}`"
        elif info.mode == "apo" and info.effective_config.get("receptor_path"):
            sys_desc = f"`{Path(str(info.effective_config['receptor_path'])).name}` (apo, no ligand)"

        write_provenance_markdown(
            provenance_path,
            manifest,
            identifier=info.identifier,
            system_description=sys_desc,
            citation_path=citation_path,
            run_manifest_path=manifest_path,
        )
    except Exception:
        logger.warning(
            "Failed to regenerate PROVENANCE.md/CITATION.txt after extend -- run_manifest.json was updated.",
            exc_info=True,
        )


# ==========================================================
# Manual handoff exporter (`--export-handoff`)
# ==========================================================


def _render_gromacs_handoff_script(
    *,
    production_stage: str,
    current_steps: int,
    dt_ps: float,
    default_target_steps: int,
) -> str:
    current_ns = (current_steps * dt_ps) / 1000.0
    default_target_ns = (default_target_steps * dt_ps) / 1000.0
    return f"""#!/usr/bin/env bash
# Generated by Dock2MD {__version__} (`dock2md md extend --export-handoff`)
# Standalone GROMACS continuation script (portable -noappend mode for HPC/Colab).
#
# Usage:
#   bash extend_manual.sh                  # extends to {_fmt_number(default_target_ns)} ns total ({default_target_steps} steps)
#   bash extend_manual.sh <ADD_NS>         # adds <ADD_NS> ns beyond current {_fmt_number(current_ns)} ns
#   GMX_BIN=gmx_mpi NT=8 bash extend_manual.sh
set -euo pipefail
cd "$(dirname "$0")"

GMX_BIN="${{GMX_BIN:-gmx}}"
NT_ARGS=()
if [[ -n "${{NT:-}}" ]]; then
  NT_ARGS=(-nt "${{NT}}")
fi

CURRENT_STEPS="{current_steps}"
DT_PS="{dt_ps}"
if [[ $# -ge 1 ]]; then
  TARGET_STEPS="$(python3 - "$CURRENT_STEPS" "$DT_PS" "$1" <<'PY'
import math, sys
cur = int(sys.argv[1])
dt_ps = float(sys.argv[2])
add_ns = float(sys.argv[3])
if not math.isfinite(add_ns) or add_ns <= 0:
    sys.exit("ERROR: ADD_NS must be a positive finite number.")
delta = int(round((add_ns * 1000.0) / dt_ps))
if delta <= 0:
    sys.exit("ERROR: ADD_NS rounds to 0 integration steps.")
print(cur + delta)
PY
)"
else
  TARGET_STEPS="{default_target_steps}"
fi

echo "Extending {production_stage} from step ${{CURRENT_STEPS}} to step ${{TARGET_STEPS}}..."
"$GMX_BIN" convert-tpr -s "{production_stage}.tpr" -nsteps "$TARGET_STEPS" -o "{production_stage}_ext.tpr"
# Portable mode uses -noappend because the original .xtc/.edr/.log are not in this handoff bundle.
"$GMX_BIN" mdrun -s "{production_stage}_ext.tpr" -cpi "{production_stage}.cpt" -noappend -deffnm "{production_stage}" "${{NT_ARGS[@]}}"

echo ""
echo "Extension complete. Copy the new {production_stage}.part*.{{xtc,edr,log,gro}} and {production_stage}.cpt"
echo "back to your original workspace and concatenate with:"
echo "  $GMX_BIN trjcat -f {production_stage}.xtc {production_stage}.part0002.xtc -o {production_stage}_merged.xtc"
echo "  $GMX_BIN eneconv -f {production_stage}.edr {production_stage}.part0002.edr -o {production_stage}_merged.edr"
"""


def _render_openmm_handoff_script(info: WorkspaceExtendInfo, default_target_ns: float) -> str:
    pressure_expr = repr(info.pressure_bar)
    traj_expr = repr(info.trajectory_interval_ps)
    return f'''#!/usr/bin/env python3
"""
Generated by Dock2MD {__version__} (`dock2md md extend --export-handoff`)
Standalone OpenMM continuation script (no Dock2MD installation required).

Usage:
  python extend_manual.py                          # runs to {_fmt_number(default_target_ns)} ns total
  python extend_manual.py --by-ns 50               # adds 50 ns beyond loaded state
  python extend_manual.py --to-ns 100 --platform CUDA
  python extend_manual.py --to-ns 100 --device gpu
"""

from __future__ import annotations

import argparse
import os
import sys
from pathlib import Path

from openmm import (
    Context,
    LangevinMiddleIntegrator,
    MonteCarloBarostat,
    OpenMMException,
    Platform,
    System,
    VerletIntegrator,
    XmlSerializer,
    unit,
)
from openmm.app import DCDReporter, PDBFile, Simulation, StateDataReporter

DT_PS = {info.dt_ps!r}
TEMPERATURE_K = {info.temperature_k!r}
PRESSURE_BAR = {pressure_expr}
FRICTION_PER_PS = {info.friction_per_ps!r}
TRAJECTORY_INTERVAL_PS = {traj_expr}
STATE_REPORT_INTERVAL_STEPS = {info.state_report_interval_steps!r}
CHECKPOINT_INTERVAL_STEPS = {info.checkpoint_interval_steps!r}
DEFAULT_TARGET_NS = {default_target_ns!r}


def pick_platform(requested: str | None = None, device: str = "auto") -> str:
    names = [Platform.getPlatform(i).getName() for i in range(Platform.getNumPlatforms())]

    def _probe(name: str) -> str | None:
        ctx = None
        try:
            probe_sys = System()
            probe_sys.addParticle(1.0)
            ctx = Context(
                probe_sys,
                VerletIntegrator(0.001),
                Platform.getPlatformByName(name),
            )
            return None
        except Exception as exc:
            msg = str(exc).strip()
            return msg.splitlines()[0] if msg else type(exc).__name__
        finally:
            if ctx is not None:
                del ctx

    dev = (device or "auto").strip().lower()
    if dev not in ("auto", "gpu", "cpu"):
        raise RuntimeError(f"Unsupported --device value {{device!r}} (expected 'auto', 'gpu', or 'cpu').")

    if requested:
        if dev == "gpu" and requested not in ("CUDA", "HIP", "OpenCL"):
            raise RuntimeError(
                f"--device gpu conflicts with --platform {{requested!r}} (expected CUDA, HIP, or OpenCL)."
            )
        if dev == "cpu" and requested not in ("CPU", "Reference"):
            raise RuntimeError(
                f"--device cpu conflicts with --platform {{requested!r}} (expected CPU or Reference)."
            )
        if requested not in names:
            raise RuntimeError(
                f"Requested OpenMM platform {{requested!r}} is not registered "
                f"(available: {{', '.join(names) or 'none'}})."
            )
        err = _probe(requested)
        if err is not None:
            raise RuntimeError(
                f"Requested OpenMM platform {{requested!r}} could not create a Context: {{err}}"
            )
        return requested

    if dev == "gpu":
        candidates = [p for p in ("CUDA", "HIP", "OpenCL") if p in names]
    elif dev == "cpu":
        candidates = [p for p in ("CPU", "Reference") if p in names]
    else:
        preferred = ("CUDA", "HIP", "OpenCL", "CPU")
        candidates = [p for p in preferred if p in names] + [n for n in names if n not in preferred]

    failures: list[str] = []
    for cand in candidates:
        err = _probe(cand)
        if err is None:
            return cand
        failures.append(f"{{cand}}: {{err}}")

    if dev == "gpu":
        detail = f" ({{'; '.join(failures)}})" if failures else " (none registered)"
        raise RuntimeError(
            f"Requested --device gpu, but no GPU OpenMM platform (CUDA/HIP/OpenCL) could create a Context{{detail}}."
        )
    detail = f" ({{'; '.join(failures)}})" if failures else " (no platforms registered)"
    raise RuntimeError(f"No usable OpenMM platform could create a Context{{detail}}.")


def main() -> int:
    parser = argparse.ArgumentParser(description="Continue an OpenMM simulation exported from Dock2MD.")
    parser.add_argument("--by-ns", type=float, default=None, help="Add this many nanoseconds.")
    parser.add_argument("--to-ns", type=float, default=None, help="Target total length in nanoseconds.")
    parser.add_argument("--platform", type=str, default=None, help="OpenMM platform (CUDA/HIP/OpenCL/CPU).")
    parser.add_argument(
        "--device",
        choices=("auto", "gpu", "cpu"),
        default="auto",
        help="Device preference when --platform is not specified (default: auto).",
    )
    args = parser.parse_args()
    if args.by_ns is not None and args.to_ns is not None:
        print("ERROR: specify only one of --by-ns or --to-ns.", file=sys.stderr)
        return 2

    here = Path(__file__).resolve().parent
    system = XmlSerializer.deserialize((here / "system.xml").read_text(encoding="utf-8"))
    topology = PDBFile(str(here / "system.pdb")).topology

    temperature = TEMPERATURE_K * unit.kelvin
    integrator = LangevinMiddleIntegrator(
        temperature, FRICTION_PER_PS / unit.picosecond, DT_PS * unit.picosecond,
    )
    if PRESSURE_BAR is not None:
        has_barostat = any(
            isinstance(system.getForce(i), MonteCarloBarostat)
            for i in range(system.getNumForces())
        )
        if not has_barostat:
            system.addForce(MonteCarloBarostat(PRESSURE_BAR * unit.bar, temperature))

    try:
        platform_name = pick_platform(args.platform, args.device)
    except RuntimeError as exc:
        print(f"ERROR: {{exc}}", file=sys.stderr)
        return 1
    simulation = Simulation(topology, system, integrator, Platform.getPlatformByName(platform_name))

    chk_path = here / "{info.production_stage}.chk"
    state_xml_path = here / "{info.production_stage}.state.xml"
    loaded_mode = None
    if chk_path.is_file() and chk_path.stat().st_size > 0:
        try:
            simulation.loadCheckpoint(str(chk_path))
            loaded_mode = "checkpoint (.chk)"
        except (OpenMMException, Exception) as exc:
            print(f"Note: could not load {{chk_path.name}} on {{platform_name}} ({{exc}}); falling back to state.xml.", file=sys.stderr)
    if loaded_mode is None:
        if not state_xml_path.is_file():
            print("ERROR: neither .chk nor .state.xml is available.", file=sys.stderr)
            return 1
        simulation.loadState(str(state_xml_path))
        loaded_mode = "portable state (.state.xml)"

    current_step = int(simulation.currentStep)
    if args.by_ns is not None:
        target_steps = current_step + int(round((args.by_ns * 1000.0) / DT_PS))
    else:
        target_ns = args.to_ns if args.to_ns is not None else DEFAULT_TARGET_NS
        target_steps = int(round((target_ns * 1000.0) / DT_PS))

    if target_steps <= current_step:
        print(f"ERROR: target step {{target_steps}} <= current step {{current_step}}.", file=sys.stderr)
        return 1

    print(
        f"Continuing on {{platform_name}} via {{loaded_mode}}: "
        f"step {{current_step}} -> {{target_steps}} ({{target_steps * DT_PS / 1000.0:.4f}} ns total)."
    )

    if TRAJECTORY_INTERVAL_PS is not None:
        report_interval = max(1, int(round(TRAJECTORY_INTERVAL_PS / DT_PS)))
        simulation.reporters.append(DCDReporter(str(here / "{info.production_stage}_ext.dcd"), report_interval))
    simulation.reporters.append(
        StateDataReporter(
            str(here / "{info.production_stage}_ext.state.csv"),
            STATE_REPORT_INTERVAL_STEPS,
            step=True, time=True, potentialEnergy=True, kineticEnergy=True,
            totalEnergy=True, temperature=True, volume=True, density=True,
        )
    )

    out_chk = here / "{info.production_stage}_ext.chk"
    out_xml = here / "{info.production_stage}_ext.state.xml"
    while simulation.currentStep < target_steps:
        step_now = min(CHECKPOINT_INTERVAL_STEPS, target_steps - simulation.currentStep)
        simulation.step(step_now)
        tmp_chk = out_chk.with_suffix(".chk.tmp")
        simulation.saveCheckpoint(str(tmp_chk))
        os.replace(tmp_chk, out_chk)
        tmp_xml = out_xml.with_suffix(".xml.tmp")
        simulation.saveState(str(tmp_xml))
        os.replace(tmp_xml, out_xml)

    print(f"Done at step {{simulation.currentStep}}. Outputs: {{out_chk.name}}, {{out_xml.name}}, {info.production_stage}_ext.dcd")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
'''


def export_manual_handoff(
    info: WorkspaceExtendInfo,
    out_dir: Path,
    *,
    target_ns: Optional[float] = None,
) -> Path:
    """
    Export minimal, self-contained continuation files plus a runnable
    manual script (`extend_manual.sh` or `extend_manual.py`),
    `CONTINUATION.json`, and `EXTEND_README.md`.
    """

    out_dir = Path(out_dir).resolve()
    if out_dir.exists() and not out_dir.is_dir():
        raise MDExtendError(
            f"Export path '{out_dir}' already exists and is not a directory.",
            fix_suggestion="Choose a new or empty directory path for `--export-handoff`.",
        )
    if out_dir.is_dir() and any(out_dir.iterdir()):
        raise MDExtendError(
            f"Export directory '{out_dir}' already exists and is not empty.",
            fix_suggestion="Choose a new or empty directory for `--export-handoff`.",
        )
    out_dir.mkdir(parents=True, exist_ok=True)

    sim_dir = info.target.workspace / "sim"
    prep_dir = info.target.shared_root / "prep"
    prod = info.production_stage

    default_target_ns = (
        target_ns if (target_ns is not None and target_ns > info.current_ns)
        else (info.current_ns + 50.0)
    )
    default_until_ps = default_target_ns * 1000.0
    default_target_steps = int(round(default_until_ps / info.dt_ps))

    copied: list[str] = []
    if info.engine == "gromacs":
        for name in (f"{prod}.tpr", f"{prod}.cpt", f"{prod}.mdp"):
            src = sim_dir / name
            if src.is_file():
                shutil.copy2(src, out_dir / name)
                copied.append(name)
        script_path = out_dir / "extend_manual.sh"
        script_path.write_text(
            _render_gromacs_handoff_script(
                production_stage=prod,
                current_steps=info.current_steps,
                dt_ps=info.dt_ps,
                default_target_steps=default_target_steps,
            ),
            encoding="utf-8",
            newline="\n",
        )
        script_path.chmod(script_path.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)
        run_cmd = "bash extend_manual.sh"
    else:
        for src_dir, name in (
            (prep_dir, "system.xml"),
            (prep_dir, "system.pdb"),
            (sim_dir, f"{prod}.state.xml"),
            (sim_dir, f"{prod}.chk"),
        ):
            src = src_dir / name
            if src.is_file():
                shutil.copy2(src, out_dir / name)
                copied.append(name)
        script_path = out_dir / "extend_manual.py"
        script_path.write_text(
            _render_openmm_handoff_script(info, default_target_ns),
            encoding="utf-8",
            newline="\n",
        )
        script_path.chmod(script_path.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)
        run_cmd = "python extend_manual.py"

    # Also write fresh CONTINUATION.json into the handoff bundle.
    cont_payload = {
        "schema_version": CONTINUATION_SCHEMA_VERSION,
        "dock2md_version": __version__,
        "exported_at_utc": _utc_now(),
        "engine": info.engine,
        "protocol_version": info.protocol_version,
        "production_stage": prod,
        "identifier": info.identifier,
        "force_field_family": info.force_field_family,
        "dt_ps": info.dt_ps,
        "current_steps": info.current_steps,
        "current_ps": info.current_ps,
        "current_ns": info.current_ns,
        "target_ns": default_target_ns,
        "temperature_k": info.temperature_k,
        "pressure_bar": info.pressure_bar,
        "trajectory_interval_ps": info.trajectory_interval_ps,
        "exported_files": copied,
        "manual_commands": build_manual_continuation_commands(
            engine=info.engine,
            production_stage=prod,
            current_ps=info.current_ps,
            target_ps=default_until_ps,
            dt_ps=info.dt_ps,
            temperature_k=info.temperature_k,
            pressure_bar=info.pressure_bar,
            friction_per_ps=info.friction_per_ps,
            trajectory_interval_ps=info.trajectory_interval_ps,
            state_report_interval_steps=info.state_report_interval_steps,
        ),
    }
    _atomic_write_json(out_dir / CONTINUATION_FILENAME, cont_payload)

    readme = (
        f"# Dock2MD Manual Trajectory Continuation Bundle\n\n"
        f"- **Engine**: `{info.engine}` (protocol `{info.protocol_version}`, stage `{prod}`)\n"
        f"- **Identifier**: `{info.identifier}` ({info.force_field_family}, mode `{info.mode}`)\n"
        f"- **Current completed length**: `{_fmt_number(info.current_ns)} ns` (`{info.current_steps}` steps, `dt = {info.dt_ps} ps`)\n"
        f"- **Default target length**: `{_fmt_number(default_target_ns)} ns`\n"
        f"- **Files included**: {', '.join(f'`{f}`' for f in copied)}\n\n"
        f"## Quick Start\n\n"
        f"```bash\n"
        f"cd {shlex.quote(out_dir.name)}\n"
        f"{run_cmd}\n"
        f"```\n\n"
        f"Or run automated in-place continuation inside the full original workspace with:\n\n"
        f"```bash\n"
        f"dock2md md extend --to {_fmt_number(default_target_ns)} <original_workspace>\n"
        f"```\n"
    )
    (out_dir / "EXTEND_README.md").write_text(readme, encoding="utf-8", newline="\n")
    return out_dir


# ==========================================================
# Top-level orchestration (`extend_md_workspace`)
# ==========================================================


def extend_md_workspace(
    workspace: Path,
    spec: ExtendDurationSpec,
    *,
    replicas: Optional[str] = None,
    items: Optional[str] = None,
    no_analyze: bool = False,
    dry_run: bool = False,
    print_commands: bool = False,
    export_handoff_dir: Optional[Path] = None,
    device_preference: DevicePreference = DevicePreference.AUTO,
    nt: Optional[int] = None,
    gmx_bin: Optional[str] = None,
) -> list[ExtendLegOutcome]:
    """
    Main entry point behind `dock2md md extend`.
    Resolves target workspace(s), preflights every target before mutating
    anything, then executes (or dry-runs / prints commands / exports handoff).
    """

    if no_analyze and spec.mode == "analyze_only":
        raise MDExtendError("Cannot combine `--no-analyze` with `--analyze-only`.")
    if dry_run and export_handoff_dir is not None:
        raise MDExtendError(
            "Cannot combine `--dry-run` with `--export-handoff`.",
            fix_suggestion="Use `--dry-run` to preview without writing files, or `--export-handoff <DIR>` to write the bundle.",
        )
    if nt is not None and nt < 1:
        raise MDExtendError(f"`--threads` / `--nt` must be >= 1, got {nt}.")

    reset_dependency_tracking()
    targets = resolve_extend_targets(workspace, replicas=replicas, items=items)

    is_readonly_mode = dry_run or print_commands or (export_handoff_dir is not None)
    infos: list[WorkspaceExtendInfo] = [
        inspect_extendable_workspace(t, require_runnable_files=(spec.mode != "analyze_only"))
        for t in targets
    ]

    # Pre-validate target steps across ALL targets before mutating any workspace.
    plans: list[tuple[WorkspaceExtendInfo, Optional[int], Optional[str], int, int, bool]] = []
    skipped_resume_labels: list[str] = []
    for info in infos:
        if spec.mode == "analyze_only":
            if info.unfinished_leg is not None:
                leg = info.unfinished_leg
                raise MDExtendError(
                    f"Cannot run `--analyze-only` on '{info.target.workspace}': extension leg "
                    f"'{leg['stage']}' is unfinished (status={leg['status']!r}).",
                    fix_suggestion=(
                        f"Finish the interrupted extension first with `dock2md md extend --resume {info.target.workspace}`."
                    ),
                )
            last_leg = info.completed_legs[-1] if info.completed_legs else None
            plans.append((
                info,
                int(last_leg["ext_index"]) if last_leg else None,
                str(last_leg["stage"]) if last_leg else None,
                info.current_steps,
                info.current_steps,
                False,
            ))
        elif spec.mode == "unspecified" and (print_commands or export_handoff_dir is not None):
            plans.append((info, None, None, info.current_steps, info.current_steps, False))
        elif spec.mode == "resume" and len(infos) > 1 and info.unfinished_leg is None:
            skipped_resume_labels.append(info.target.display_label)
            continue
        else:
            ext_idx, ext_stage, from_steps, to_steps, is_res = compute_target_leg(info, spec)
            plans.append((info, ext_idx, ext_stage, from_steps, to_steps, is_res))

    if spec.mode == "resume" and not plans:
        raise MDExtendError(
            f"No unfinished extension leg found in any target under '{Path(workspace).resolve()}' to resume.",
            fix_suggestion="To start a new extension leg instead, pass `+NS`, `--by NS`, or `--to NS`.",
        )
    if skipped_resume_labels:
        print(
            f"Note: skipping {len(skipped_resume_labels)} target(s) with no unfinished extension leg: "
            f"{', '.join(skipped_resume_labels)}",
            file=sys.stderr,
        )

    # Handle read-only / export modes immediately.
    if is_readonly_mode:
        outcomes: list[ExtendLegOutcome] = []
        for info, _ext_idx, ext_stage, from_steps, to_steps, _is_res in plans:
            target_ps = (to_steps * info.dt_ps) if to_steps > from_steps else None
            cmd_info = build_manual_continuation_commands(
                engine=info.engine,
                production_stage=info.production_stage,
                current_ps=info.current_ps,
                target_ps=target_ps,
                dt_ps=info.dt_ps,
                temperature_k=info.temperature_k,
                pressure_bar=info.pressure_bar,
                friction_per_ps=info.friction_per_ps,
                trajectory_interval_ps=info.trajectory_interval_ps,
                state_report_interval_steps=info.state_report_interval_steps,
                gmx_bin=gmx_bin or "gmx",
            )
            exported_path: Optional[Path] = None
            if export_handoff_dir is not None:
                dest = (
                    export_handoff_dir / _sanitize_subdir_name(info.target.display_label)
                    if len(plans) > 1
                    else export_handoff_dir
                )
                exported_path = export_manual_handoff(
                    info, dest,
                    target_ns=(target_ps / 1000.0) if target_ps is not None else None,
                )
            outcomes.append(ExtendLegOutcome(
                target=info.target,
                engine=info.engine,
                production_stage=info.production_stage,
                ext_stage=ext_stage,
                from_ns=(from_steps * info.dt_ps) / 1000.0,
                to_ns=((to_steps * info.dt_ps) / 1000.0) if to_steps > from_steps else info.current_ns,
                from_steps=from_steps,
                to_steps=to_steps,
                dry_run=dry_run,
                commands=list(cmd_info["in_place_append"]),
                handoff_dir=exported_path,
                warnings=list(info.warnings),
            ))
        return outcomes

    # Resolve execution device/platform ONCE per engine actually needed (fast fail before mutating).
    engines_needed = {info.engine for info, *_ in plans} if spec.mode != "analyze_only" else set()
    gromacs_device_flags: tuple[str, ...] = ()
    openmm_platform_name: str = "CPU"

    if "gromacs" in engines_needed:
        resolved_gmx = resolve_gromacs_device(device_preference, gmx_bin=gmx_bin)
        gromacs_device_flags = resolved_gmx.mdrun_device_flags
        print(format_execution_summary(resolved_gmx, engine_label="GROMACS", threads=nt))

    if "openmm" in engines_needed:
        resolved_omm = resolve_openmm_platform(device_preference)
        openmm_platform_name = resolved_omm.platform_name
        print(format_openmm_execution_summary(resolved_omm))

    outcomes = []
    for info, ext_idx, ext_stage, from_steps, to_steps, is_resuming_leg in plans:
        for warn_msg in info.warnings:
            logger.warning(warn_msg)
            print(f"Warning: {warn_msg}", file=sys.stderr)

        prefix = f" [{info.target.display_label}]" if len(plans) > 1 else ""
        sim_dir = info.target.workspace / "sim"

        with _workspace_extend_lock(sim_dir):
            if spec.mode == "analyze_only":
                with StageProgress(f"Re-analyzing extended trajectory{prefix}"):
                    _reanalyze_extended_workspace(info, gmx_bin=gmx_bin)
                ext_doc = _read_json_strict_optional(info.target.workspace / EXTENSIONS_FILENAME, label=EXTENSIONS_FILENAME)
                if ext_doc is not None and isinstance(ext_doc.get("legs"), list) and ext_doc["legs"]:
                    last = ext_doc["legs"][-1]
                    if isinstance(last, dict) and last.get("status") == "completed":
                        last["analysis_current"] = True
                        _atomic_write_json(info.target.workspace / EXTENSIONS_FILENAME, ext_doc)
                    _update_manifest_and_provenance(
                        info,
                        ext_doc=ext_doc,
                        ext_stage=None,
                        to_steps=info.current_steps,
                        commands=[],
                        equilibration_evidence=None,
                    )
                outcomes.append(ExtendLegOutcome(
                    target=info.target,
                    engine=info.engine,
                    production_stage=info.production_stage,
                    ext_stage=ext_stage,
                    from_ns=info.current_ns,
                    to_ns=info.current_ns,
                    from_steps=info.current_steps,
                    to_steps=info.current_steps,
                    analyzed=True,
                    warnings=list(info.warnings),
                ))
                continue

            assert ext_idx is not None and ext_stage is not None
            from_ns = (from_steps * info.dt_ps) / 1000.0
            to_ns = (to_steps * info.dt_ps) / 1000.0
            started_at = _utc_now()

            leg_record: dict[str, Any] = {
                "ext_index": ext_idx,
                "stage": ext_stage,
                "status": "running",
                "from_steps": from_steps,
                "to_steps": to_steps,
                "from_ns": from_ns,
                "to_ns": to_ns,
                "engine": info.engine,
                "continuation_mode": None,
                "analysis_current": False,
                "dock2md_version": __version__,
                "original_dock2md_version": info.original_dock2md_version,
                "pid": os.getpid(),
                "host": socket.gethostname(),
                "started_at_utc": started_at,
                "completed_at_utc": None,
                "wall_seconds": 0.0,
                "commands": [],
                "notes": list(info.warnings),
            }
            _upsert_extension_leg(info.target.workspace, info, leg_record)

            ledger_path = info.target.workspace / "md.ledger.csv"
            with MDLedgerWriter(ledger_path) as ledger:
                ledger.write_row(
                    compound_id=info.identifier,
                    stage=ext_stage,
                    status="running",
                    coordinate_path=None,
                    checkpoint_path=None,
                    wall_seconds=0.0,
                    exit_code=-1,
                    timestamp_utc=started_at,
                )

            action_word = "Resuming extension" if is_resuming_leg else "Extending"
            t_leg = time.monotonic()
            commands: list[StageExecutionRecord] = []
            eq_evidence: Optional[dict[str, Any]] = None
            extra_notes: list[str] = []

            try:
                with StageProgress(
                    f"{action_word} {info.production_stage} "
                    f"({_fmt_number(from_ns)} -> {_fmt_number(to_ns)} ns, {info.engine}){prefix}"
                ):
                    if info.engine == "gromacs":
                        cont_mode, eq_evidence = _extend_gromacs(
                            info,
                            ext_stage=ext_stage,
                            from_steps=from_steps,
                            to_steps=to_steps,
                            gmx_bin=gmx_bin,
                            nt=nt,
                            device_flags=gromacs_device_flags,
                            records=commands,
                        )
                    else:
                        cont_mode, extra_notes = _extend_openmm(
                            info,
                            ext_stage=ext_stage,
                            from_steps=from_steps,
                            to_steps=to_steps,
                            is_resuming_leg=is_resuming_leg,
                            platform_name=openmm_platform_name,
                            records=commands,
                        )
            except BaseException as exc:
                wall = time.monotonic() - t_leg
                is_int = isinstance(exc, SimulationInterrupted)
                leg_record["status"] = "failed"
                leg_record["completed_at_utc"] = _utc_now()
                leg_record["wall_seconds"] = wall
                leg_record["interrupted"] = is_int
                leg_record["error"] = str(exc)
                leg_record["commands"] = [dataclasses.asdict(r) for r in commands]
                _upsert_extension_leg(info.target.workspace, info, leg_record)
                fail_code = (commands[-1].exit_code if commands else -1)
                with MDLedgerWriter(ledger_path) as ledger:
                    ledger.write_row(
                        compound_id=info.identifier,
                        stage=ext_stage,
                        status="failed",
                        coordinate_path=None,
                        checkpoint_path=None,
                        wall_seconds=wall,
                        exit_code=fail_code,
                        timestamp_utc=_utc_now(),
                    )
                raise

            wall = time.monotonic() - t_leg
            completed_at = _utc_now()
            coord_path = sim_dir / (f"{info.production_stage}.state.xml" if info.engine == "openmm" else f"{info.production_stage}.gro")
            cpt_path = sim_dir / (f"{info.production_stage}.chk" if info.engine == "openmm" else f"{info.production_stage}.cpt")

            leg_record["status"] = "completed"
            leg_record["continuation_mode"] = cont_mode
            leg_record["analysis_current"] = False
            leg_record["completed_at_utc"] = completed_at
            leg_record["wall_seconds"] = wall
            leg_record["commands"] = [dataclasses.asdict(r) for r in commands]
            leg_record["notes"] = list(info.warnings) + extra_notes
            ext_doc = _upsert_extension_leg(info.target.workspace, info, leg_record)

            with MDLedgerWriter(ledger_path) as ledger:
                ledger.write_row(
                    compound_id=info.identifier,
                    stage=ext_stage,
                    status="completed",
                    coordinate_path=coord_path,
                    checkpoint_path=cpt_path if cpt_path.is_file() else None,
                    wall_seconds=wall,
                    exit_code=0,
                    timestamp_utc=completed_at,
                )

            _write_extension_stage_record(
                sim_dir, ext_stage, completed_at, commands, equilibration_evidence=eq_evidence,
            )

            # Update `sim/CONTINUATION.json` with the new completed extent & digests.
            try:
                cont_analysis = (
                    info.continuation_doc.get("analysis")
                    if info.continuation_doc and isinstance(info.continuation_doc.get("analysis"), dict)
                    else {}
                )
                write_continuation_record(
                    info.target.workspace,
                    shared_root=info.target.shared_root,
                    engine=info.engine,
                    protocol_version=info.protocol_version,
                    production_stage=info.production_stage,
                    mode=info.mode,
                    identifier=info.identifier,
                    force_field_family=info.force_field_family,
                    dt_ps=info.dt_ps,
                    current_steps=to_steps,
                    temperature_k=info.temperature_k,
                    pressure_bar=info.pressure_bar,
                    trajectory_interval_ps=info.trajectory_interval_ps,
                    seed=info.seed,
                    friction_per_ps=info.friction_per_ps,
                    state_report_interval_steps=info.state_report_interval_steps,
                    checkpoint_interval_steps=info.checkpoint_interval_steps,
                    analysis_capabilities=cont_analysis.get("capabilities"),
                    analysis_expected_interactions=(
                        Path(cont_analysis["expected_interactions"])
                        if cont_analysis.get("expected_interactions")
                        else None
                    ),
                    analysis_water_site_reference=cont_analysis.get("water_site_reference"),
                    analysis_water_site_atoms=cont_analysis.get("water_site_atoms"),
                    analysis_water_site_cutoff_nm=cont_analysis.get("water_site_cutoff_nm"),
                )
            except Exception:
                logger.warning("Could not update sim/%s after extension.", CONTINUATION_FILENAME, exc_info=True)

            # Update manifest & PROVENANCE.md BEFORE analysis so trajectory extension provenance is
            # durably recorded even if optional re-analysis fails later.
            try:
                _update_manifest_and_provenance(
                    info,
                    ext_doc=ext_doc,
                    ext_stage=ext_stage,
                    to_steps=to_steps,
                    commands=commands,
                    equilibration_evidence=eq_evidence,
                )
            except Exception:
                logger.warning(
                    "Could not update run_manifest.json/PROVENANCE.md after extension; "
                    "re-run with `--analyze-only` to refresh.",
                    exc_info=True,
                )

            analyzed = False
            if not no_analyze:
                try:
                    with StageProgress(f"Re-analyzing extended trajectory ({_fmt_number(to_ns)} ns){prefix}"):
                        _reanalyze_extended_workspace(info, gmx_bin=gmx_bin)
                    analyzed = True
                    leg_record["analysis_current"] = True
                    ext_doc = _upsert_extension_leg(info.target.workspace, info, leg_record)
                    # Refresh manifest provenance so `analysis_current: True` and any newly
                    # invoked analysis dependencies are persisted.
                    _update_manifest_and_provenance(
                        info,
                        ext_doc=ext_doc,
                        ext_stage=None,
                        to_steps=to_steps,
                        commands=[],
                        equilibration_evidence=None,
                    )
                except Exception as exc:
                    raise MDExtendError(
                        f"Trajectory extension to {_fmt_number(to_ns)} ns succeeded and was recorded, "
                        f"but re-analysis failed: {exc}",
                        fix_suggestion=(
                            "Your extended trajectory and previous `analysis/` directory are intact. "
                            f"Re-run analysis only with: `dock2md md extend --analyze-only {info.target.workspace}`."
                        ),
                    ) from exc

            outcomes.append(ExtendLegOutcome(
                target=info.target,
                engine=info.engine,
                production_stage=info.production_stage,
                ext_stage=ext_stage,
                from_ns=from_ns,
                to_ns=to_ns,
                from_steps=from_steps,
                to_steps=to_steps,
                continuation_mode=cont_mode,
                analyzed=analyzed,
                commands=[r.command for r in commands],
                warnings=list(info.warnings) + extra_notes,
            ))

    # Inform users when extending an `md batch` root with pre-existing `combined/` outputs.
    batch_combined = Path(workspace).resolve() / "combined"
    if any(t.batch_item_id is not None for t in targets) and batch_combined.is_dir():
        print(
            f"Note: batch comparison outputs under '{batch_combined}' still reflect pre-extension "
            "trajectories; regenerate comparison plots with `dock2md md plot` if needed.",
            file=sys.stderr,
        )

    return outcomes
