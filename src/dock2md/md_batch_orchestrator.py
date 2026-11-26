#!/usr/bin/env python3
"""
Dock2MD sequential MD batch -- orchestrator.

The *execution* half of `dock2md md batch`. It drives the engine that already
exists (`md_run_orchestrator.run_md_workflow`) and adds only what a batch
needs and the single-system engine deliberately does NOT:

  * expansion of a BatchSpec into N isolated item_NN/ workspaces (see
    md_batch_config.expand_batch -- the pure half),
  * sequential execution, one item at a time, on ONE machine (no parallelism
    by explicit decision; matches the project's existing batch-script pattern
    such as experiments/run_dd151_v1_v2_experiment.py),
  * a single batch_queue.log with [i/N] START/DONE/FAILED lines (the proven
    DD-151 format),
  * completion / resume detection anchored on each item's run_manifest.json
    (written ONLY at the end of a successful run -- so its presence +
    parseable md_stage is the authority, exactly as the design requires; we do
    NOT treat mere md.ledger.csv existence as "done"),
  * a BatchManifest (batch_manifest.json) + batch_summary.csv aggregation,
  * an on_failure policy of stop | continue (v1 -- no generic hook system).

Nothing here re-implements simulation, replica planning, or preparation: each
item is handed to run_md_workflow unchanged, and replicas compose naturally
because each item workspace already contains its own replica_MM/ subdirs.
"""

from __future__ import annotations

import copy
import csv
import json
import re
from dataclasses import dataclass, field
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Callable, Optional, Sequence

from .comparison_plots import (
    assign_styles,
    write_radius_of_gyration_comparison,
    write_rmsd_comparison,
    write_rmsf_comparison,
    write_sasa_comparison,
)
from .exceptions import SimulationInterrupted
from .md_batch_config import (
    BatchConfigError, BatchSpec, _active_input_mode, batch_item_errors, expand_batch,
    load_batch_spec,
)
from .md_run_orchestrator import run_md_workflow

BATCH_SCHEMA_VERSION = 1


def _ts() -> str:
    return datetime.now(timezone.utc).astimezone().isoformat(timespec="seconds")


def _log(path: Path, message: str) -> None:
    line = f"{message}\n"
    with path.open("a", encoding="utf-8") as handle:
        handle.write(line)
    # Also echo to stdout so a nohup'd launch still shows progress live.
    print(message, flush=True)


# ---------------------------------------------------------------------------
# Completion / resume detection -- anchored on run_manifest.json.
# ---------------------------------------------------------------------------
def item_completion_state(item_dir: Path) -> str:
    """
    Classify an item workspace.

      "done"       -> run_manifest.json exists, parses, has an md_stage with a
                      non-empty stage_status and no explicit failure marker.
                      (run_manifest.json is written only on a successful run,
                      after the replica loop, so presence == success.)
      "failed"     -> manifest present but a stage_status value is 'failed'/
                      'error' (safety net; should not normally happen).
      "incomplete" -> manifest missing, unparseable, or without a populated
                      md_stage -- i.e. not safely resumable as 'done'.
      "pending"    -> no manifest at all (fresh item).

    This is deliberately conservative: anything we cannot prove completed is
    treated as not-done so a resumed batch re-runs it rather than silently
    skipping real work.
    """
    manifest_path = Path(item_dir) / "run_manifest.json"
    if not manifest_path.exists():
        return "pending"
    try:
        data = json.loads(manifest_path.read_text(encoding="utf-8"))
    except Exception:
        return "incomplete"
    md_stage = data.get("md_stage")
    if not isinstance(md_stage, dict):
        return "incomplete"
    stage_status = md_stage.get("stage_status")
    if not isinstance(stage_status, dict) or not stage_status:
        return "incomplete"
    for value in stage_status.values():
        if isinstance(value, str) and value.lower() in ("failed", "error"):
            return "failed"
    return "done"


# ---------------------------------------------------------------------------
# Item materialization: write the merged config, then load it through the
# real loader (no engine changes -- load_md_workflow_config is the only ctor).
# ---------------------------------------------------------------------------
def materialize_item_config(
    item: Any, item_dir: Path, *, resume: bool, gmx_bin: Optional[str] = None,
    nt: Optional[int] = None,
) -> Any:
    """
    Write ``item.config`` to ``<item_dir>/md_config.yaml`` (output.workspace
    pinned to the item dir so items never collide) and return the validated
    MDWorkflowConfig via the package's own loader.
    """
    from .md_workflow_config import load_md_workflow_config

    cfg = copy.deepcopy(item.config)
    out = cfg.setdefault("output", {})
    out["workspace"] = str(item_dir)
    exe = cfg.setdefault("execution", {})
    exe["resume"] = bool(resume)
    if gmx_bin is not None:
        exe["gmx_bin"] = gmx_bin
    if nt is not None:
        exe["nt"] = nt

    yaml_path = Path(item_dir) / "md_config.yaml"
    header = (
        f"# Generated by `dock2md md batch` for item '{item.id}' "
        f"(index {item.index}). Do not hand-edit.\n"
    )
    try:
        import yaml
        yaml_path.write_text(
            header + yaml.safe_dump(cfg, sort_keys=False, default_flow_style=False),
            encoding="utf-8",
        )
    except ImportError as exc:  # pragma: no cover - environment guard
        raise ImportError(
            "PyYAML is required to materialize batch items.",
            "Install it (`pip install -e .`).",
        ) from exc

    return load_md_workflow_config(yaml_path)


# ---------------------------------------------------------------------------
# Result records + manifest.
# ---------------------------------------------------------------------------
@dataclass
class BatchItemRecord:
    index: int
    id: str
    status: str                 # completed | failed | skipped | not_run
    workspace: str
    manifest: Optional[str] = None
    started: Optional[str] = None
    ended: Optional[str] = None
    error: Optional[str] = None
    ligand_identity: Optional[str] = None  # multiple_ligands only


@dataclass
class BatchManifest:
    command: str = "md_batch"
    schema_version: int = BATCH_SCHEMA_VERSION
    dock2md_version: Optional[str] = None
    workspace_root: Optional[str] = None
    started_at: Optional[str] = None
    ended_at: Optional[str] = None
    status: str = "completed"   # completed | completed_with_failures | failed
    total: int = 0
    completed: int = 0
    failed: int = 0
    skipped: int = 0
    on_failure: str = "stop"
    resume: bool = False
    items: list = field(default_factory=list)

    def write(self, path: Path) -> None:
        path = Path(path)
        path.parent.mkdir(parents=True, exist_ok=True)
        payload = {
            "command": self.command,
            "schema_version": self.schema_version,
            "dock2md_version": self.dock2md_version,
            "workspace_root": self.workspace_root,
            "started_at": self.started_at,
            "ended_at": self.ended_at,
            "status": self.status,
            "total": self.total,
            "completed": self.completed,
            "failed": self.failed,
            "skipped": self.skipped,
            "on_failure": self.on_failure,
            "resume": self.resume,
            "items": [
                {
                    "index": r.index,
                    "id": r.id,
                    "status": r.status,
                    "workspace": r.workspace,
                    "manifest": r.manifest,
                    "started": r.started,
                    "ended": r.ended,
                    "error": r.error,
                    "ligand_identity": r.ligand_identity,
                }
                for r in self.items
            ],
        }
        with path.open("w", encoding="utf-8") as handle:
            json.dump(payload, handle, indent=2, sort_keys=True)
            handle.write("\n")

    def summary_rows(self) -> list[dict]:
        return [
            {
                "index": r.index,
                "id": r.id,
                "ligand_identity": r.ligand_identity or "",
                "status": r.status,
                "workspace": r.workspace,
                "manifest": r.manifest or "",
                "started": r.started or "",
                "ended": r.ended or "",
                "error": r.error or "",
            }
            for r in self.items
        ]


# ---------------------------------------------------------------------------
# The orchestrator.
# ---------------------------------------------------------------------------
def run_md_batch(
    spec_or_path: Any,
    *,
    device_preference: Any = None,
    workspace_root: Optional[Any] = None,
    on_failure: Optional[str] = None,
    resume: Optional[bool] = None,
    gmx_bin: Optional[str] = None,
    nt: Optional[int] = None,
) -> BatchManifest:
    """
    Run a sequential MD batch.

    Parameters
    ----------
    spec_or_path : BatchSpec | Path-like
        The parsed spec, or a path to a batch YAML (loaded via load_batch_spec).
    device_preference, gmx_bin, nt :
        Threaded through to each run_md_workflow invocation. CLI-only intent;
        never part of the persisted per-item config except via execution.*.
    workspace_root, on_failure, resume :
        Optional overrides of the spec's own values (set by CLI flags).
    """
    from .execution_preferences import DevicePreference

    if isinstance(spec_or_path, (str, Path)):
        spec = load_batch_spec(Path(spec_or_path))
    elif isinstance(spec_or_path, BatchSpec):
        spec = spec_or_path
    else:
        raise TypeError(
            "run_md_batch expects a BatchSpec or a path, "
            f"got {type(spec_or_path).__name__}"
        )

    # Apply CLI overrides on top of the spec.
    if workspace_root is not None:
        spec.workspace_root = str(workspace_root)
    if on_failure is not None:
        if on_failure not in ("stop", "continue"):
            raise ValueError(f"on_failure must be stop|continue, got {on_failure!r}")
        spec.on_failure = on_failure
    if resume is not None:
        spec.resume = bool(resume)

    if device_preference is None:
        device_preference = DevicePreference.AUTO

    # Before anything is created or run: a bad value in item N used to stop the
    # batch there, after items 1..N-1 had already run for hours.
    items = expand_batch(spec)
    root = _resolve_workspace_root(spec)
    # A resumed batch skips an item that finished without loading its config, so
    # it is not checked either: a file deleted or a loader tightened since then
    # must not block the items that are left to run.
    to_run = [
        item for item in items
        if not (spec.resume and item_completion_state(root / f"item_{item.index:02d}") == "done")
    ]
    bad_items = batch_item_errors(
        to_run,
        build=lambda item, directory: materialize_item_config(
            item, directory, resume=False, gmx_bin=gmx_bin, nt=nt),
    )
    if bad_items:
        raise BatchConfigError(
            f"{len(bad_items)} of {len(to_run)} batch item(s) are invalid; nothing was run: "
            + " | ".join(bad_items)
        )
    root.mkdir(parents=True, exist_ok=True)
    queue_log = root / "batch_queue.log"

    total = len(items)

    _log(queue_log, f"=== MD batch START {_ts()} (mode={spec.mode}, "
                    f"total={total}, on_failure={spec.on_failure}, "
                    f"resume={spec.resume}) ===")

    started_at = _ts()
    records: list[Optional[BatchItemRecord]] = [None] * total
    completed = skipped = failed = 0
    batch_status = "completed"
    stopped = False

    for i, item in enumerate(items, start=1):
        item_dir = root / f"item_{i:02d}"
        item_dir.mkdir(parents=True, exist_ok=True)
        ws_str = str(item_dir)

        if spec.resume:
            state = item_completion_state(item_dir)
            if state == "done":
                rec = BatchItemRecord(
                    index=i, id=item.id, status="skipped", workspace=ws_str,
                    manifest=str(item_dir / "run_manifest.json"),
                    started=None, ended=None, ligand_identity=item.ligand_identity,
                )
                records[i - 1] = rec
                skipped += 1
                _log(queue_log, f"[{i}/{total}] SKIP {item.id} (already done) at {_ts()}")
                continue

        config = materialize_item_config(item, item_dir, resume=spec.resume,
                                         gmx_bin=gmx_bin, nt=nt)
        item_started = _ts()
        _log(queue_log, f"[{i}/{total}] START {item.id} at {item_started}")

        try:
            manifest = run_md_workflow(config, device_preference=device_preference)
            manifest_path = str(item_dir / "run_manifest.json")
            ended = _ts()
            records[i - 1] = BatchItemRecord(
                index=i, id=item.id, status="completed", workspace=ws_str,
                manifest=manifest_path, started=item_started, ended=ended,
                ligand_identity=item.ligand_identity,
            )
            completed += 1
            _log(queue_log, f"[{i}/{total}] DONE {item.id} exit=0 at {ended}")
        except Exception as exc:  # noqa: BLE001 - batch policy decides what happens next
            ended = _ts()
            records[i - 1] = BatchItemRecord(
                index=i, id=item.id, status="failed", workspace=ws_str,
                started=item_started, ended=ended,
                error=f"{type(exc).__name__}: {exc}", ligand_identity=item.ligand_identity,
            )
            failed += 1
            _log(queue_log,
                 f"[{i}/{total}] FAILED {item.id} at {ended} -- "
                 f"{type(exc).__name__}: {exc}")

            # DD-445: a stop signal ends the batch whatever `on_failure` says.
            if spec.on_failure == "stop" or isinstance(exc, SimulationInterrupted):
                batch_status = "failed"
                stopped = True
                _log(queue_log,
                     f"=== MD batch STOPPED at item {i}/{total} "
                     f"(on_failure=stop) ===")
                # Mark everything after the failure as not_run.
                for j in range(i, total):
                    raw = items[j]
                    records[j] = BatchItemRecord(
                        index=raw.index, id=raw.id, status="not_run",
                        workspace=str(root / f"item_{raw.index:02d}"),
                        ligand_identity=raw.ligand_identity,
                    )
                break
            # on_failure == "continue": keep going.
            _log(queue_log,
                 f"          on_failure=continue -- proceeding to next item.")

    ended_at = _ts()
    if stopped:
        pass  # status already 'failed'
    elif failed:
        batch_status = "completed_with_failures"

    final_records = [r for r in records if r is not None]
    manifest = BatchManifest(
        schema_version=BATCH_SCHEMA_VERSION,
        dock2md_version=_dock2md_version(),
        workspace_root=str(root),
        started_at=started_at,
        ended_at=ended_at,
        status=batch_status,
        total=total,
        completed=completed,
        failed=failed,
        skipped=skipped,
        on_failure=spec.on_failure,
        resume=spec.resume,
        items=final_records,
    )
    manifest.write(root / "batch_manifest.json")
    _write_summary_csv(root / "batch_summary.csv", manifest.summary_rows())
    if spec.mode == "multiple_ligands" and spec.combined_results:
        _write_combined_analysis(
            root, items, final_records, formats=spec.combined_results_formats,
        )
    elif spec.combined_results:
        # Review of 2026-11-12 (F14): said nothing, so a sweep looked as if combined/ had failed.
        _log(queue_log,
             f"combined/ is written for 'multiple_ligands' batches only; this is a '{spec.mode}' batch, "
             "so no combined/ folder was made.")
    _log(queue_log,
         f"=== MD batch {batch_status.upper()} {ended_at} "
         f"(total={total} completed={completed} failed={failed} "
         f"skipped={skipped}) ===")
    return manifest


def _resolve_workspace_root(spec: BatchSpec) -> Path:
    if spec.workspace_root:
        root = Path(spec.workspace_root)
    elif spec.source_path:
        root = spec.source_path.parent / "batch_output"
    else:
        root = Path("batch_output")
    # Keep absolute-or-resolved so item workspaces are unambiguous.
    return root if root.is_absolute() else root.resolve()


def _write_summary_csv(path: Path, rows: list[dict]) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = ["index", "id", "ligand_identity", "status", "workspace", "manifest",
              "started", "ended", "error"]
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


# ---------------------------------------------------------------------------
# Batch-level combined results (multiple_ligands only) -- comparative
# analysis, never a scalar-mean reduction. One overlay figure (+ matching
# long-form CSV) per scientific metric -- RMSD, radius of gyration, SASA
# (all vs time) and RMSF (vs residue) -- never touching or replacing the
# individual per-item outputs. Figure style/export lives in
# comparison_plots.py; this module only reads the per-item CSVs and decides
# WHICH ligands go into WHICH figure.
# ---------------------------------------------------------------------------
# (metric name, per-item source file, its value column) -- the ligand-centric
# SASA number (not the complex's, which is dominated by the receptor's own
# surface and not a meaningful per-ligand comparison).
_TIME_METRICS = (
    ("rmsd", "rmsd.csv", "rmsd_nm", write_rmsd_comparison),
    ("radius_of_gyration", "radius_of_gyration.csv", "radius_of_gyration_nm", write_radius_of_gyration_comparison),
    ("sasa", "sasa.csv", "ligand_sasa_nm2", write_sasa_comparison),
)

# Input modes that supply the protein as its OWN file (receptor:), separate
# from the ligand pose -- the only modes where "same receptor" is checkable
# from the config alone. `complex`/`complex_cgenff`/`charmm_gui`/
# `charmm_gui_split` combine protein+ligand into one file/directory per
# item, so there is no separate field to compare.
_RECEPTOR_SEPARATE_FILE_MODES = ("receptor_and_pose", "receptor_and_pose_cgenff")


_REPLICA_DIR_RE = re.compile(r"^replica_(\d{2,})$")


def _resolve_csv_path(search_dir: Path, filename: str) -> Optional[Path]:
    """Locate an analysis CSV under `search_dir`.

    DD-508: real `md run` writes analysis CSVs under `<workspace>/analysis/`
    (see `md_run_orchestrator.py`), whereas earlier flat fixtures placed them
    directly in `<workspace>/`. Prefer `<search_dir>/analysis/<filename>` and
    fall back to `<search_dir>/<filename>` so direct calls and legacy fixtures
    keep working cleanly.
    """
    base = Path(search_dir)
    canonical = base / "analysis" / filename
    if canonical.exists():
        return canonical
    flat = base / filename
    return flat if flat.exists() else None


def _resolve_analysis_dirs(item_dir: Path, base_label: str) -> list[tuple[str, Path]]:
    """Return `(series_label, csv_directory)` pairs for one completed batch item.

    - Canonical single-replica `md run`: `<item_dir>/analysis/` -> `[(base_label, ...)]`
      (if `analysis/` exists but holds no CSVs while flat CSVs sit at `item_dir`,
      falls back to `item_dir`).
    - Multi-replica `md run`: `<item_dir>/replica_NN/analysis/` (`NN >= 01`) ->
      one curve per replica (`f"{base_label} ({rep_dir.name})"`), preserving
      independent replicas without silently pooling/averaging; any `replica_NN/`
      lacking an `analysis/` directory is noted explicitly on stdout.
    - Legacy flat directory: `[(base_label, item_dir)]`.
    """
    base = Path(item_dir)
    canonical = base / "analysis"
    if canonical.is_dir():
        if any(canonical.glob("*.csv")) or not any(base.glob("*.csv")):
            return [(base_label, canonical)]
    if base.is_dir():
        matched_replicas = sorted(
            (
                (int(m.group(1)), p)
                for p in base.iterdir()
                if p.is_dir()
                and (m := _REPLICA_DIR_RE.match(p.name))
                and int(m.group(1)) >= 1
            ),
            key=lambda pair: pair[0],
        )
        if matched_replicas:
            found: list[tuple[str, Path]] = []
            for _, rep_dir in matched_replicas:
                rep_an = rep_dir / "analysis"
                if rep_an.is_dir():
                    found.append((f"{base_label} ({rep_dir.name})", rep_an))
                else:
                    print(
                        f"combined/: skipped {base_label} ({rep_dir.name}) -- "
                        "no analysis/ directory found.",
                        flush=True,
                    )
            return found
    return [(base_label, base)]


def _read_time_column(item_dir: Path, filename: str, column: str) -> Optional[tuple]:
    """One named column of a per-item, per-frame analysis CSV, as the FULL
    series (time_ns, values) -- never reduced to a mean. time_ps -> time_ns
    to match standard MD-publication axis convention. None if the file or
    column is absent (that item simply contributes no line)."""
    csv_path = _resolve_csv_path(Path(item_dir), filename)
    if csv_path is None:
        return None
    with csv_path.open(newline="", encoding="utf-8") as handle:
        reader = csv.reader(handle)
        try:
            header = next(reader)
        except StopIteration:
            return None
        if column not in header:
            return None
        col_index = header.index(column)
        times: list = []
        values: list = []
        for row in reader:
            if not row or len(row) <= col_index:
                continue
            try:
                t_ns = float(row[0]) / 1000.0  # ps -> ns
                value = float(row[col_index])
            except ValueError:
                continue
            times.append(t_ns)
            values.append(value)
    return (times, values) if times else None


def _read_residue_series(item_dir: Path) -> Optional[tuple]:
    """rmsf.csv's (residue_id, rmsf_nm) as the FULL series."""
    csv_path = _resolve_csv_path(Path(item_dir), "rmsf.csv")
    if csv_path is None:
        return None
    residues: list = []
    values: list = []
    with csv_path.open(newline="", encoding="utf-8") as handle:
        reader = csv.reader(handle)
        try:
            next(reader)  # header
        except StopIteration:
            return None
        for row in reader:
            if not row or len(row) < 2:
                continue
            try:
                residues.append(float(row[0]))
                values.append(float(row[1]))
            except ValueError:
                continue
    return (residues, values) if residues else None


def _active_receptor_identity(config: dict) -> Optional[str]:
    """The receptor's own file identity, when determinable from the merged
    config alone -- None (undetermined, NOT "different") unless the active
    input mode carries a separate `receptor` field."""
    input_block = config.get("input")
    if not isinstance(input_block, dict):
        return None
    try:
        mode = _active_input_mode(config)
    except Exception:
        return None
    if mode not in _RECEPTOR_SEPARATE_FILE_MODES:
        return None
    receptor = (input_block.get(mode) or {}).get("receptor")
    return str(receptor) if receptor else None


def _detect_same_receptor(items: list) -> bool:
    """
    True only when EVERY item's receptor identity is determinable AND
    identical. Conservative on purpose: an RMSF comparison plotted against
    the wrong residue numbering would be silently WRONG, not merely
    useless, so "undetermined" is treated the same as "different."
    """
    if not items:
        return False
    identities = [_active_receptor_identity(it.config) for it in items]
    if any(identity is None for identity in identities):
        return False
    return len(set(identities)) == 1


def _write_combined_analysis(
    root: Path, items: list, records: list,
    *, formats: Sequence[str] = ("tiff", "svg"),
) -> None:
    """
    Comparative multiple_ligands analysis under ``combined/``: one overlay
    figure (+ matching long-form CSV) per scientific metric, one line per
    ligand -- never a scalar-mean reduction, never touching the individual
    per-item outputs.

    RMSD / radius of gyration / SASA combine against a shared TIME axis
    unconditionally: each is a self-referential per-item scalar (a
    trajectory vs its OWN starting structure), numerically comparable
    across items regardless of whether they share a receptor. RMSF combines
    against a RESIDUE axis, meaningful only when every item's residue
    numbering corresponds to the SAME receptor -- gated on
    `_detect_same_receptor`, skipped (with a printed note) otherwise.
    RMSD/Rg/SASA never inherit this restriction.

    A metric is included for whichever items actually produced it (union,
    not intersection): an item that disabled that particular ANALYSIS entry
    simply contributes no line, instead of the whole metric being dropped
    because one item lacks it.
    """
    completed = [
        (item, rec) for item, rec in zip(items, records) if rec.status == "completed"
    ]
    if not completed:
        return

    out_dir = Path(root) / "combined"
    wrote_anything = False

    # ONE canonical label set, in one fixed order, styled ONCE -- so a
    # ligand (or replica curve, DD-508) keeps the SAME color/linestyle in every
    # figure it appears in, even if it happens to be missing from one particular
    # metric's series (Shakib review: per-figure positional assignment would
    # silently shift every ligand after a gap).
    analysis_entries: list[tuple[str, Path]] = []
    for item, rec in completed:
        base_label = item.ligand_identity or item.id
        analysis_entries.extend(_resolve_analysis_dirs(Path(rec.workspace), base_label))
    canonical_labels = [label for label, _ in analysis_entries]
    style_map = assign_styles(canonical_labels)

    for _name, filename, column, writer in _TIME_METRICS:
        series = {}
        for label, analysis_dir in analysis_entries:
            xy = _read_time_column(analysis_dir, filename, column)
            if xy is not None:
                series[label] = xy
        if series:
            writer(series, out_dir, formats=formats, style_map=style_map)
            wrote_anything = True

    if _detect_same_receptor([item for item, _ in completed]):
        rmsf_series = {}
        for label, analysis_dir in analysis_entries:
            xy = _read_residue_series(analysis_dir)
            if xy is not None:
                rmsf_series[label] = xy
        if rmsf_series:
            write_rmsf_comparison(rmsf_series, out_dir, formats=formats, style_map=style_map)
            wrote_anything = True
    else:
        print(
            "combined/: RMSF comparison skipped -- receptor identity is not "
            "verifiably the same across every completed ligand (only "
            "protein+separate-pose input modes carry a comparable receptor "
            "field).",
            flush=True,
        )

    if not wrote_anything:
        print(
            "combined/: no comparable scientific result was found across "
            "completed items (no analysis CSVs present) -- nothing written.",
            flush=True,
        )


def _dock2md_version() -> Optional[str]:
    try:
        from . import __version__
        return __version__
    except Exception:  # pragma: no cover - defensive
        return None
