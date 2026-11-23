"""
resume.py

DD-058E: checkpoint/resume support for `RunEngine`. Three pieces,
each frozen by DD-058E's own design entry:

* `RunProvenance` -- a small snapshot (dock2md_version + the effective
  RunConfig's *scientific* fields) written once, at the start of a
  fresh (non-resumed) run, and never touched again -- including by a
  later resume of that same run. A resume reads it back and refuses
  (decision 9) if the current invocation's version/config don't match
  what actually produced the outputs being resumed. This is NOT the
  end-of-run RunManifest (workflow-only, written once at successful
  completion) -- RunProvenance exists specifically so a run that
  crashes before ever reaching the end still leaves something for a
  later --resume to validate against.
* `read_completed_candidates` -- reconstructs "which candidate_index
  values are already done" from `interactions.summary.csv` itself
  (DD-058E decision 3: no separate checkpoint file for this). DD-492
  superseded decision 4's "discard the malformed trailing row": a
  checkpoint file whose last line is truncated or unterminated is
  REFUSED, because the next append would glue its row onto the
  fragment (or onto a complete row that lacks its newline) and corrupt
  both -- and nothing here rewrites a user's file in place to repair it.
* `RankingStateWriter`/`read_ranking_state` -- the persisted
  (never reconstructed-from-CSV, see DD-058E decision 8's own
  rejected-alternative writeup) ranking-relevant fields for every
  completed, eligible-or-ineligible compound, one JSON object per line,
  append-only, written only when ranking is active. Internal to resume
  only -- NOT a public output artifact, analysis format, or
  interchange format (DD-058E's own explicit scope-creep guard).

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
import logging
import os
from dataclasses import asdict
from pathlib import Path
from typing import Optional

from .exceptions import WriterError
from .fingerprint import InteractionFingerprint
from .interaction_dataset import ProcessingSummaryRecord
from .models import DockingScore, ScoreDirection
from .ranking import CompoundRankingRow

logger = logging.getLogger(__name__)

# Statuses that mean "this compound is done, never re-attempt on
# resume" (DD-058E decision 10: resume ALL non-terminal compounds --
# "failed" is the only non-terminal status).
# DD-269: "docked" (the docking-only stop point, `dock`) is terminal too --
# without it, resuming `dock` re-docked every compound that had already
# docked and appended a second summary row for it.
_TERMINAL_STATUSES = frozenset({"ok", "zero_interactions", "gated", "filtered", "docked"})

# DD-058E decision 2: candidate_index (never identifier) is the
# canonical execution identity for every resume-related artifact.
_RANKING_STATE_FIELDNAMES = frozenset({
    "candidate_index", "compound_id", "representative_pose",
    "representative_pose_primary_metric", "docking_engine", "docking_score",
    "heavy_atom_count", "raw_scores", "query_fingerprint",
    "interaction_eligibility_pass", "interaction_eligibility_failure_reason",
    "gnina_execution_primary",
})


def _atomic_write_json(path: Path, payload: dict) -> None:
    """Write-to-temp-then-rename: never leaves a half-written file at `path` (DD-058E decision 4)."""

    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp_path = path.with_suffix(path.suffix + ".tmp")
    with tmp_path.open("w", encoding="utf-8") as handle:
        json.dump(payload, handle, indent=2, sort_keys=True)
        handle.write("\n")
    os.replace(tmp_path, path)


# ==========================================================
# Pre-append tail integrity (DD-492)
# ==========================================================

_FRESH_START_SUGGESTION = (
    "Start a fresh run (resume: 'never', plus --overwrite if replacing the "
    "outputs) or use a new output directory."
)


def require_intact_trailing_newline(path: Path, label: str) -> None:
    """
    DD-492: refuse to append to a checkpoint file whose last byte is not `\\n`.

    Every writer here ends each record with a newline, so a file whose last
    byte is anything else was cut mid-record by an interrupted write -- or
    holds a complete last record that lost only its terminator. Appending to
    either glues the next record onto the end of the previous one, and the
    reader (which used to discard a malformed trailing row) then lost both
    without a word. A stray `\\r` is refused for the same reason: it is the
    first half of a `\\r\\n` terminator.

    Nothing is modified. Repairing a user's output file in place was
    rejected: it would edit artifacts a researcher may already have read.
    A missing or zero-byte file passes (nothing to glue onto; a zero-byte CSV
    is refused by the header check, not here).
    """

    path = Path(path)
    if not path.exists():
        return
    size = path.stat().st_size
    if size == 0:
        return
    with path.open("rb") as handle:
        handle.seek(-1, os.SEEK_END)
        last = handle.read(1)
    if last == b"\n":
        return
    raise WriterError(
        f"resume: '{path}' ({label}, {size} bytes) does not end with a newline -- "
        "its last record was cut short by an interrupted write, or is complete "
        "but unterminated. Appending would join the next record onto it and "
        "corrupt both, and Dock2MD does not edit your output files in place to "
        "repair them.",
        fix_suggestion=_FRESH_START_SUGGESTION,
    )


def _malformed_csv_row(row: dict) -> bool:
    return None in row or any(value is None for value in row.values())


def read_intact_csv_rows(path: Path, label: str, *, keep: bool = True) -> list[dict]:
    """
    DD-492: every row of a checkpoint CSV, or a `WriterError` -- never a
    silently shortened list.
    """
    rows, _count = _scan_intact_csv_rows(path, label, keep=keep)
    return rows


def count_intact_csv_rows(path: Path, label: str) -> int:
    """Validate CSV tail/shape integrity and return intact data row count (C6-01)."""
    _rows, count = _scan_intact_csv_rows(path, label, keep=False)
    return count


def _scan_intact_csv_rows(path: Path, label: str, *, keep: bool = True) -> tuple[list[dict], int]:
    """
    Shared streaming intact-row scanner (`DD-492` / `C6-01`).
    """

    path = Path(path)
    if not path.exists():
        return [], 0
    require_intact_trailing_newline(path, label)
    size = path.stat().st_size
    rows: list[dict] = []
    count = 0
    malformed_pending = False
    try:
        with path.open("r", newline="", encoding="utf-8") as handle:
            for row in csv.DictReader(handle, strict=True):
                if malformed_pending:
                    # A malformed row with another row after it: not the crash
                    # pattern a single interrupted write produces.
                    raise WriterError(
                        f"resume: '{path}' has a malformed row that is not the "
                        "last row -- this file appears corrupted.",
                        fix_suggestion="Start a fresh run (resume: 'never') instead.",
                    )
                if _malformed_csv_row(row):
                    malformed_pending = True
                else:
                    count += 1
                    if keep:
                        rows.append(row)
    except csv.Error as exc:
        raise WriterError(
            f"resume: '{path}' ({label}, {size} bytes) ends inside a quoted field "
            f"or is otherwise not valid CSV ({exc}) -- its last record was cut "
            "short by an interrupted write.",
            fix_suggestion=_FRESH_START_SUGGESTION,
        ) from exc
    if malformed_pending:
        raise WriterError(
            f"resume: '{path}' ({label}, {size} bytes) ends in a truncated or "
            "malformed trailing row -- an interrupted write left a partial "
            "record. Appending would join the next row onto it.",
            fix_suggestion=_FRESH_START_SUGGESTION,
        )
    return rows, count


# ==========================================================
# RunProvenance
# ==========================================================


def run_provenance_path(interactions_csv: Path) -> Path:
    interactions_csv = Path(interactions_csv)
    return interactions_csv.with_name(interactions_csv.stem + ".run_provenance.json")


def mark_run_completed(path: Path) -> None:
    """
    DD-135: stamp `completed_at` onto an existing resume fingerprint,
    at the end of a successful run.

    THE one writer of the completion signal. Rewrites the file in place
    through the same atomic write the initial capture uses, preserving
    every other field -- the fingerprint itself is never re-derived
    here, because a run that has already started must be judged against
    the configuration it started with, not against anything recomputed
    at the end.

    Best-effort by contract, matching `capture_run_provenance`'s: a
    completion stamp that cannot be written must never turn an otherwise
    successful run into a failed one. The cost of failing to write it is
    that a later resume sees an interrupted run and re-derives from the
    outputs -- degraded, never wrong.
    """

    path = Path(path)
    if not path.exists():
        return
    try:
        provenance = RunProvenance.read(path)
        provenance.completed_at = _utc_timestamp()
        provenance.write(path)
    except Exception:
        logger.warning(
            "Could not record run completion in '%s'; a later resume will "
            "treat this run as interrupted rather than finished.", path,
        )


def _utc_timestamp() -> str:
    from datetime import datetime, timezone

    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def _snapshot_effective_config(config) -> dict:
    """
    Only the fields that affect SCIENTIFIC output (receptor, box,
    engine tuning, filters) -- deliberately excludes execution-mode
    knobs (workers, keep_*, overwrite, resume itself) that are allowed
    to legitimately differ between the original run and a resume
    (DD-058C already proved worker count never affects scientific
    results; the same principle extends here).
    """

    return {
        "receptor": str(config.receptor),
        "engine": config.engine,
        "gnina_score": config.gnina_score,
        "runner_kwargs": dict(config.runner_kwargs),
        "score_threshold": config.score_threshold,
        "box_center": list(config.box_center) if config.box_center is not None else None,
        "box_size": list(config.box_size),
        "box_padding": config.box_padding,
        "autobox_ligand": str(config.autobox_ligand) if config.autobox_ligand else None,
        "autobox_receptor": bool(config.autobox_receptor),
        "autobox_receptor_ligand": config.autobox_receptor_ligand,
        #
        # DD-128 addendum: the fourth box mode was the only box INPUT
        # missing here, so a resume across a changed binding-site residue
        # list silently passed the compatibility check and appended poses
        # docked against a different search box to the same outputs.
        # Every other box input above has always been compared.
        #
        "autobox_residues": (
            list(config.autobox_residues) if config.autobox_residues else None
        ),
        #
        # DD-133 addendum: both were already classified as output-changing
        # by the run manifest's own `effective_configuration` block, and
        # both were absent here. `ligand_reference` supplies bond order,
        # aromaticity and stereochemistry for an unannotated ligand PDBQT,
        # and chemistry drives interaction typing -- two runs differing
        # here report different interactions from identical poses.
        # `validate` is a real gate: skipping it lets complexes through
        # that would otherwise be rejected, changing which compounds
        # appear in the output at all. Every other field the manifest
        # flags as output-changing (allow_salts, optimize_existing_3d,
        # include_hetatm) was already compared, which is what made these
        # two an oversight rather than a policy.
        #
        "ligand_reference": (
            str(config.ligand_reference) if config.ligand_reference else None
        ),
        "validate": bool(config.validate),
        "flexible_residues": list(config.flexible_residues),
        "n_conformers": config.n_conformers,
        "embedding_seed": config.embedding_seed,
        "optimize_existing_3d": bool(config.optimize_existing_3d),
        "allow_salts": bool(config.allow_salts),
        "undefined_stereo": getattr(config, "undefined_stereo", "warn"),
        "include_hetatm": bool(config.include_hetatm),
        "property_filter": {
            k: (list(v) if isinstance(v, tuple) else v)
            for k, v in config.property_filter.items()
        },
        "admet_prediction_enabled": bool(config.admet_prediction_enabled),
        "admet_endpoint_thresholds": {
            k: list(v) for k, v in config.admet_endpoint_thresholds.items()
        },
        # DD-163: same resume-safety rationale as property_filter/
        # admet_endpoint_thresholds immediately above -- a resumed run
        # with a different structural-alert catalog set would silently
        # produce a heterogeneous dataset.
        "structural_alert_catalogs": list(config.structural_alert_catalogs),
        #
        # DD-134: belongs here, not among the execution-mode knobs
        # above, because it changes WHAT is computed. Resuming with a
        # different value would produce an interactions.csv whose early
        # compounds carry one pose and whose later ones carry five --
        # heterogeneous in a way no column records. Refusing fast is the
        # whole point of decision 9.
        #
        "poses_per_compound": int(getattr(config, "poses_per_compound", 1)),
        #
        # DD-494: `dock` and `run` share one engine and one set of output
        # files, so a `dock` checkpoint was resumable by `run` (and the other
        # way round) and the dataset ended up with `docked` rows from one mode
        # and `ok` rows from the other. Whether the pipeline stops after
        # docking decides WHAT is computed, so it belongs here. A checkpoint
        # written before this field existed is compared without it
        # (`check_compatible`), and `refuse_mixed_dock_only_summary` judges it
        # by the statuses it already holds.
        #
        "dock_only": bool(getattr(config, "dock_only", False)),
    }


class RunProvenance:
    """
    The RESUME FINGERPRINT (DD-135 terminology). Written once, at the
    start of a fresh run; read back by a later resume to decide whether
    this invocation's scientific configuration matches the run that
    produced the existing outputs.

    Not to be confused with the project's two other "provenance"
    concepts, which this one has no relationship to beyond the word:
    `run_manifest.RunProvenanceDetail` is EXECUTION provenance (python
    version, platform, dependency versions, git commit), and
    `publication_provenance` writes PUBLICATION provenance
    (`PROVENANCE.md`, `CITATION.txt`). Three owners, three audiences.

    DD-135 additionally makes this file carry the run's COMPLETION
    signal (`completed_at`). That is deliberate rather than incidental:
    completion is a resume concept, and this is the only artifact both
    entry points write unconditionally on every fresh run. Before
    DD-135, completion was inferred from the presence of
    `run_manifest.json` -- an optional publication artifact -- so a
    flags-only run, which never wrote one, could never be recognised as
    finished.
    """

    def __init__(
        self, dock2md_version: Optional[str], effective_config: dict,
        completed_at: Optional[str] = None,
    ):
        self.dock2md_version = dock2md_version
        self.effective_config = effective_config
        self.completed_at = completed_at

    @classmethod
    def capture(cls, config, dock2md_version: str) -> "RunProvenance":
        return cls(dock2md_version=dock2md_version, effective_config=_snapshot_effective_config(config))

    def write(self, path: Path) -> None:
        payload = {
            "dock2md_version": self.dock2md_version,
            "effective_config": self.effective_config,
        }
        # Absent rather than null while a run is in flight, so "never
        # finished" and "finished at an unknown time" stay distinguishable.
        if self.completed_at is not None:
            payload["completed_at"] = self.completed_at
        _atomic_write_json(path, payload)

    @classmethod
    def read(cls, path: Path) -> "RunProvenance":
        path = Path(path)
        try:
            raw = path.read_text(encoding="utf-8")
        except (OSError, UnicodeDecodeError) as exc:
            raise WriterError(
                f"resume: could not read provenance file '{path}': {exc}.",
                fix_suggestion=_FRESH_START_SUGGESTION,
            ) from exc
        try:
            payload = json.loads(raw)
        except json.JSONDecodeError as exc:
            raise WriterError(
                f"resume: provenance file '{path}' is not valid JSON ({exc}).",
                fix_suggestion=_FRESH_START_SUGGESTION,
            ) from exc
        if not isinstance(payload, dict) or not isinstance(payload.get("effective_config", {}), dict):
            raise WriterError(
                f"resume: provenance file '{path}' has an invalid schema.",
                fix_suggestion=_FRESH_START_SUGGESTION,
            )
        return cls(
            dock2md_version=payload.get("dock2md_version"),
            effective_config=payload.get("effective_config", {}),
            completed_at=payload.get("completed_at"),
        )

    def check_compatible(self, config, current_dock2md_version: str) -> None:
        """
        DD-058E decision 9: fail fast on the FIRST mismatch, refuse by
        default -- never a silent "best effort" resume.
        """

        if self.dock2md_version != current_dock2md_version:
            raise WriterError(
                f"resume: the prior run was produced by dock2md "
                f"version '{self.dock2md_version}', but this invocation "
                f"is version '{current_dock2md_version}' -- refusing to "
                "resume across a version change.",
                fix_suggestion=(
                    "Reinstall the matching dock2md version, or start a "
                    "fresh run (resume: 'never') instead."
                ),
            )
        current = _snapshot_effective_config(config)
        if "dock_only" not in self.effective_config:
            # DD-494: a checkpoint written before the field existed. Its mode
            # is judged from the summary statuses instead
            # (`refuse_mixed_dock_only_summary`), so a legacy same-mode
            # checkpoint still resumes.
            current = {key: value for key, value in current.items() if key != "dock_only"}
        if (
            "undefined_stereo" not in self.effective_config
            and current.get("undefined_stereo") == "warn"
        ):
            # DD-500: a checkpoint written before `undefined_stereo` existed
            # ran under the DD-480 default ('warn'). Resuming with the same
            # default remains compatible; resuming with 'refuse' still refuses.
            current = {
                key: value for key, value in current.items() if key != "undefined_stereo"
            }
        if current != self.effective_config:
            mismatched = [
                key for key in current
                if current.get(key) != self.effective_config.get(key)
            ]
            raise WriterError(
                "resume: this invocation's configuration does not match "
                f"the prior run that produced the existing outputs -- "
                f"mismatched field(s): {mismatched}.",
                fix_suggestion=(
                    "Use the exact same --config/CLI options as the "
                    "original run, or start a fresh run "
                    "(resume: 'never') instead."
                ),
            )


# ==========================================================
# Completed-candidate reconstruction from interactions.summary.csv
# ==========================================================


def read_completed_candidates(summary_csv_path: Path) -> dict[int, dict]:
    """
    Returns `{candidate_index: row}` for every TERMINAL row already
    present in `interactions.summary.csv` -- these are skipped on
    resume. `failed` rows are deliberately excluded (DD-058E decision
    10: resume ALL non-terminal compounds). Rows with no
    `candidate_index` (legacy data, or rows `InteractionsEngine` wrote
    -- that engine has no candidate-library concept at all) are
    silently ignored, not an error -- they simply can't participate in
    index-based resume.

    DD-492 (superseding DD-058E decision 4): a file whose last line is
    truncated, malformed or merely unterminated is REFUSED with a
    `WriterError` naming the path and size, not repaired by discarding the
    row. Discarding it left the fragment in place, so the next append glued
    a new row onto it and the compound was lost on the following read.
    The full row (not just status) is kept so
    `compute_resumed_funnel_deltas` can recover which funnel counters
    each already-done compound originally contributed to.
    """

    completed: dict[int, dict] = {}
    path = Path(summary_csv_path)
    rows = read_intact_csv_rows(path, "summary")

    for row in rows:
        status = row.get("status")
        if status not in _TERMINAL_STATUSES:
            continue
        raw_index = row.get("candidate_index")
        if raw_index is None or raw_index == "":
            continue
        try:
            candidate_index = int(raw_index)
        except ValueError:
            continue
        completed[candidate_index] = row
    return completed


# Mirrors _execute_candidate_pipeline's own funnel_deltas logic exactly
# (run_engine.py) -- one entry per failure_stage a "failed" row can
# carry, for stages reached only AFTER selected_compound_count was
# already incremented. Stages reached before that point (ligand_
# preparation/engine_native_preparation/docking_execution/
# score_normalization/representative_pose_selection) contribute no
# funnel delta at all, matching the original per-compound pipeline.
_FAILURE_STAGE_FUNNEL_DELTAS = {
    "reconstruction": {"selected_compound_count": 1, "reconstruction_failure_count": 1},
    "plip_analysis": {
        "selected_compound_count": 1, "reconstruction_success_count": 1, "plip_failure_count": 1,
    },
    "interaction_normalization": {
        "selected_compound_count": 1, "reconstruction_success_count": 1, "plip_failure_count": 1,
    },
}


def compute_resumed_funnel_deltas(
    completed: dict[int, dict], ranking_state: dict[int, CompoundRankingRow],
) -> dict[str, int]:
    """
    Re-derives the per-compound funnel counts (selected/rejected/
    reconstruction/plip/eligible/ineligible) that the ALREADY-COMPLETED
    compounds from a prior invocation originally contributed --
    otherwise a resumed run's manifest would only reflect newly-
    processed compounds, silently undercounting the true totals.
    `property_filter_rejected_compound_count`/`admet_prediction_
    rejected_compound_count`/`discovered_compound_count` need no such
    reconstruction: `apply_property_filter`/`apply_admet_filter` rerun
    deterministically over the full candidate list on every invocation
    (resumed or not), so those three fields are already correct without
    any resume-specific handling.
    """

    totals: dict[str, int] = {}

    def _add(deltas: dict) -> None:
        for key, value in deltas.items():
            totals[key] = totals.get(key, 0) + value

    for candidate_index, row in completed.items():
        status = row.get("status")
        if status == "gated":
            _add({"rejected_compound_count": 1})
        elif status == "docked":
            # DD-269: the dock-only stop point counts exactly what a fresh
            # run counted for it (pipeline.py: selected, then returns).
            _add({"selected_compound_count": 1})
        elif status in ("ok", "zero_interactions"):
            _add({
                "selected_compound_count": 1, "reconstruction_success_count": 1,
                "plip_success_count": 1,
            })
        elif status == "failed":
            _add(_FAILURE_STAGE_FUNNEL_DELTAS.get(row.get("failure_stage", ""), {}))
        # "filtered" contributes nothing here -- already covered by the
        # fresh property_filter/admet_prediction rerun, see docstring.

        ranking_row = ranking_state.get(candidate_index)
        if ranking_row is not None:
            if ranking_row.interaction_eligibility_pass:
                _add({"eligible_compound_count": 1})
            else:
                _add({"ineligible_compound_count": 1})

    return totals


# ==========================================================
# ranking_state.jsonl
# ==========================================================


def _docking_score_to_dict(score: DockingScore) -> dict:
    return {
        "engine": score.engine, "name": score.name, "value": score.value,
        "direction": score.direction.value, "units": score.units,
    }


def _docking_score_from_dict(payload: dict) -> DockingScore:
    return DockingScore(
        engine=payload["engine"], name=payload["name"], value=payload["value"],
        direction=ScoreDirection(payload["direction"]), units=payload.get("units"),
    )


def _fingerprint_to_dict(fp: Optional[InteractionFingerprint]) -> Optional[dict]:
    if fp is None:
        return None
    return {
        "identifier": fp.identifier, "pose": fp.pose, "score_value": fp.score_value,
        "features": sorted(fp.features), "chemistry_basis": fp.chemistry_basis,
        "ligand_source": fp.ligand_source, "docking_engine": fp.docking_engine,
        "score_name": fp.score_name, "score_direction": fp.score_direction,
        "score_units": fp.score_units, "feature_policy_id": fp.feature_policy_id,
        "feature_policy": fp.feature_policy,
        #
        # DD-179: the per-feature geometry has to survive a resume. It is a
        # RANKING INPUT once geometry scoring is on, so dropping it here
        # would make a resumed run rank differently from an uninterrupted
        # one -- silently, and only for the compounds that were restored.
        # JSON has no tuples, so this is written as nested lists and
        # re-tupled on the way back in.
        #
        "geometry": [
            [key, [[d, a] for d, a in measurements]]
            for key, measurements in fp.geometry
        ],
    }


def _fingerprint_from_dict(payload: Optional[dict]) -> Optional[InteractionFingerprint]:
    if payload is None:
        return None
    return InteractionFingerprint(
        identifier=payload["identifier"], pose=payload["pose"],
        score_value=payload["score_value"], features=frozenset(payload["features"]),
        chemistry_basis=payload["chemistry_basis"], ligand_source=payload.get("ligand_source"),
        docking_engine=payload.get("docking_engine"), score_name=payload.get("score_name"),
        score_direction=payload.get("score_direction"), score_units=payload.get("score_units"),
        feature_policy_id=payload["feature_policy_id"], feature_policy=payload["feature_policy"],
        # DD-179. `.get` with an empty default: a checkpoint written before
        # this field existed is resumable and simply carries no geometry,
        # which degrades to the literature range rather than failing or
        # scoring 0.
        geometry=tuple(
            (key, tuple((d, a) for d, a in measurements))
            for key, measurements in payload.get("geometry", ())
        ),
    )


def _ranking_row_to_dict(candidate_index: int, row: CompoundRankingRow) -> dict:
    """
    Only the INPUT fields to ranking (DD-058E decision 8) --
    final_rank/metric_values/component_ranks/aggregate_value/
    tie_break_reason/key_contact_details are all "filled by the
    ranking pass" (CompoundRankingRow's own comment) and get
    recomputed from the complete population after every resume
    regardless, same as a non-resumed run -- persisting them here
    would be redundant, never read back.
    """

    return {
        "candidate_index": candidate_index,
        "compound_id": row.compound_id,
        "representative_pose": row.representative_pose,
        "representative_pose_primary_metric": row.representative_pose_primary_metric,
        "docking_engine": row.docking_engine,
        "docking_score": _docking_score_to_dict(row.docking_score),
        "heavy_atom_count": row.heavy_atom_count,
        "raw_scores": row.raw_scores,
        "query_fingerprint": _fingerprint_to_dict(row.query_fingerprint),
        "interaction_eligibility_pass": row.interaction_eligibility_pass,
        "interaction_eligibility_failure_reason": row.interaction_eligibility_failure_reason,
        # DD-293: the key keeps its pre-DD-293 name because the checkpoint
        # schema is a pinned invariant (a rename would refuse every
        # in-flight run on upgrade). Its value is now the derived
        # `execution_primary` for every engine, and `_ranking_row_from_dict`
        # ignores it -- a checkpoint written with `null` by older code
        # resumes with the correct name derived from `docking_score`.
        "gnina_execution_primary": row.execution_primary,
    }


def _ranking_row_from_dict(payload: dict) -> CompoundRankingRow:
    return CompoundRankingRow(
        compound_id=payload["compound_id"],
        representative_pose=payload["representative_pose"],
        representative_pose_primary_metric=payload["representative_pose_primary_metric"],
        docking_engine=payload["docking_engine"],
        docking_score=_docking_score_from_dict(payload["docking_score"]),
        heavy_atom_count=payload.get("heavy_atom_count"),
        raw_scores=payload.get("raw_scores"),
        query_fingerprint=_fingerprint_from_dict(payload.get("query_fingerprint")),
        interaction_eligibility_pass=payload["interaction_eligibility_pass"],
        interaction_eligibility_failure_reason=payload.get("interaction_eligibility_failure_reason", ""),
    )


def ranking_state_path(interactions_csv: Path) -> Path:
    return Path(interactions_csv).with_name(Path(interactions_csv).stem + ".ranking_state.jsonl")


class RankingStateWriter:
    """
    Append-only (DD-058E's own explicit rule -- never rewritten in
    place), one JSON line per completed, ranking-relevant compound,
    mirroring `InteractionDatasetWriter.write_summary`'s existing
    per-compound streaming pattern exactly.
    """

    def __init__(self, path: Path, resume: bool = False):
        self.path = Path(path)
        mode = "a" if resume else "w"
        if not resume:
            self.path.parent.mkdir(parents=True, exist_ok=True)
        elif self.path.exists() and self.path.stat().st_size > 0:
            # DD-492: validated BEFORE the file is opened for append, so a
            # truncated or unterminated last line is refused with the file's
            # bytes untouched instead of being glued onto by the next row.
            read_ranking_state(self.path)
        self._file = self.path.open(mode, encoding="utf-8")

    def append(self, candidate_index: int, row: CompoundRankingRow) -> None:
        payload = _ranking_row_to_dict(candidate_index, row)
        self._file.write(json.dumps(payload, sort_keys=True))
        self._file.write("\n")
        self._file.flush()

    def close(self) -> None:
        self._file.close()

    def __enter__(self) -> "RankingStateWriter":
        return self

    def __exit__(self, *exc_info) -> None:
        self.close()


# A compound earns a ranking row exactly when its summary status is one of these
# (`run_engine/pipeline.py`: every other outcome returns `ranking_row=None`).
# "docked" is the dock-only stop point; it earns a row only when ranking is
# active, which is the only time this set is consulted.
RANKED_SUMMARY_STATUSES = frozenset({"ok", "zero_interactions", "docked"})


def refuse_changed_library(completed: dict[int, dict], candidates) -> None:
    """
    DD-481: refuse a resume whose library no longer matches the finished rows.

    Resume identifies a finished compound by `candidate_index` alone
    (DD-058E decision 2), so a library edited, reordered or shortened between
    the interrupted run and the resume skipped the wrong compounds and
    finished at exit 0. Each summary row records the identifier of the
    compound it was written for; a row whose identifier differs from the
    compound now at that index, or whose index is past the end of the library,
    is refused before anything is appended. A row with no identifier is not
    judged.
    """

    problems = []
    for index, row in sorted(completed.items()):
        recorded = (row.get("identifier") or "").strip()
        if not recorded:
            continue
        if index >= len(candidates):
            problems.append(
                f"candidate {index} ('{recorded}') is finished, but the library now has only "
                f"{len(candidates)} compound(s)"
            )
        elif candidates[index].identifier.strip() != recorded:
            problems.append(
                f"candidate {index} was '{recorded}' in the interrupted run and is now "
                f"'{candidates[index].identifier}'"
            )
    if not problems:
        return
    shown = "; ".join(problems[:5]) + (f"; and {len(problems) - 5} more" if len(problems) > 5 else "")
    raise WriterError(
        f"resume: the ligand library differs from the interrupted run's ({shown}). Resume "
        "skips finished compounds by position, so it would skip the wrong ones.",
        fix_suggestion=(
            "Restore the original library, or start a fresh run (resume: 'never') instead."
        ),
    )


def refuse_mixed_dock_only_summary(
    completed: dict[int, dict], *, dock_only: bool, summary_csv_path: Path,
) -> None:
    """
    DD-494: refuse to resume a checkpoint written by the other of `dock` and `run`.

    `dock` stops after docking and writes `docked` rows; `run` reconstructs
    and analyses and writes `ok`/`zero_interactions` rows. They share an
    engine, a summary file and a resume fingerprint, so before this check
    `run` resumed a `dock` checkpoint (and the reverse) at exit 0 and left a
    dataset in which some compounds were docked only and the rest analysed,
    under a manifest describing one mode. The `dock_only` field of the
    fingerprint catches a checkpoint written by this version; this judges the
    statuses already on disk, which is the only evidence a checkpoint
    written before the field existed (and so lacking it) provides.
    """

    statuses = {(row.get("status") or "").strip() for row in completed.values()}
    summary_name = Path(summary_csv_path).name
    if not dock_only and "docked" in statuses:
        raise WriterError(
            f"resume: '{summary_name}' holds compounds a dock-only run (`dock`) already "
            "finished (status 'docked'), but this invocation is a full run (`run`) that "
            "reconstructs complexes and analyses interactions. Resuming would mix docked-only "
            "and analysed compounds in one dataset under one manifest.",
            fix_suggestion=(
                "Resume with `dock2md dock` (or `interactions.enabled: false`), or start a "
                "fresh run (`--resume never` / `--overwrite`)."
            ),
        )
    if dock_only and statuses & {"ok", "zero_interactions"}:
        raise WriterError(
            f"resume: '{summary_name}' holds compounds a full run (`run`) already finished "
            "with interaction analysis (status 'ok' or 'zero_interactions'), but this "
            "invocation is dock-only (`dock`), which stops after docking. Resuming would mix "
            "analysed and docked-only compounds in one dataset under one manifest.",
            fix_suggestion=(
                "Resume with `dock2md run`, or start a fresh run "
                "(`--resume never` / `--overwrite`)."
            ),
        )


def refuse_inconsistent_ranking_state(
    completed: dict[int, dict], ranking_state: dict[int, CompoundRankingRow],
    summary_csv_path: Path, ranking_state_path: Path,
) -> None:
    """
    DD-435: refuse a resume whose summary ledger and ranking state disagree.

    A compound is written as its interaction rows, then its summary row,
    then its `ranking_state.jsonl` line (`RunCoordinator._apply_result`).
    Resume takes "done" from the summary and rebuilds the ranking from
    the ranking state alone, so a run stopped between the last two writes
    left a compound counted as done with no ranking row: the resumed run
    skipped it and `final_ranking.csv` lacked it, at exit 0. Neither file
    is fsync'd, so after a power loss either line can survive without the
    other, in either direction. The opposite case, a ranking row for a
    compound the summary does not list as done, made the resume rank it
    twice. Both are refused, naming the compounds, before anything is
    appended.
    """

    missing = [
        (row.get("identifier") or "").strip() or f"candidate {index}"
        for index, row in sorted(completed.items())
        if (row.get("status") or "").strip() in RANKED_SUMMARY_STATUSES and index not in ranking_state
    ]
    extra = [
        ranking_state[index].compound_id for index in sorted(ranking_state) if index not in completed
    ]
    if not missing and not extra:
        return

    def _named(ids: list[str]) -> str:
        shown = ", ".join(f"'{identifier}'" for identifier in ids[:5])
        return shown + (f" and {len(ids) - 5} more" if len(ids) > 5 else "")

    problems = []
    if missing:
        problems.append(
            f"{_named(missing)} completed in '{Path(summary_csv_path).name}' but missing from "
            f"'{Path(ranking_state_path).name}' (the previous run was stopped between the two "
            "writes; resuming would leave them out of the final ranking)"
        )
    if extra:
        problems.append(
            f"{_named(extra)} in '{Path(ranking_state_path).name}' but not completed in "
            f"'{Path(summary_csv_path).name}' (resuming would rank them twice)"
        )
    raise WriterError(
        "resume: the run's summary and its ranking state disagree: " + "; ".join(problems) + ".",
        fix_suggestion=(
            "Start a fresh run (resume: 'never'), or remove those compounds' rows from the "
            "summary, interactions and coordinates CSVs and their lines from the ranking state, "
            "so the resumed run processes them again."
        ),
    )


def read_ranking_state(path: Path) -> dict[int, CompoundRankingRow]:
    """
    Returns `{candidate_index: CompoundRankingRow}`.

    DD-492 (superseding DD-058E decision 4, as `read_completed_candidates`
    does): a truncated, malformed or unterminated trailing line is REFUSED,
    not discarded -- the discarded fragment stayed in the file, the next
    append glued a new line onto it, and the compound's ranking row was lost
    on the following read. A zero-byte file is an empty state, not a fault.
    Raises if the file's schema doesn't match this Dock2MD version's
    expected shape (DD-058E decision 9: fail fast on a ranking-state
    schema mismatch, same as a CSV header mismatch).
    """

    result: dict[int, CompoundRankingRow] = {}
    path = Path(path)
    size = path.stat().st_size
    if size == 0:
        return result
    require_intact_trailing_newline(path, "ranking state")
    lines = path.read_text(encoding="utf-8").splitlines()
    for i, line in enumerate(lines):
        if not line.strip():
            continue
        try:
            payload = json.loads(line)
        except json.JSONDecodeError:
            if i == len(lines) - 1:
                raise WriterError(
                    f"resume: '{path}' ({size} bytes) ends in a truncated or "
                    "malformed trailing line -- an interrupted write left a "
                    "partial record. Appending would join the next line onto it.",
                    fix_suggestion=_FRESH_START_SUGGESTION,
                )
            raise WriterError(
                f"resume: '{path}' has a malformed line that is not the "
                "last line -- this file appears corrupted.",
                fix_suggestion="Start a fresh run (resume: 'never') instead.",
            )
        if not isinstance(payload, dict) or set(payload) != _RANKING_STATE_FIELDNAMES:
            found_desc = sorted(payload) if isinstance(payload, dict) else type(payload).__name__
            raise WriterError(
                f"resume: '{path}' has a schema that does not match this "
                f"Dock2MD version's expected ranking-state fields -- "
                f"expected: {sorted(_RANKING_STATE_FIELDNAMES)}. Found: "
                f"{found_desc}.",
                fix_suggestion=(
                    "This usually means the file was written by a "
                    "different Dock2MD version. Start a fresh run "
                    "(resume: 'never') instead."
                ),
            )
        try:
            c_idx = payload["candidate_index"]
            if isinstance(c_idx, bool) or not isinstance(c_idx, int):
                raise TypeError(f"invalid candidate_index {c_idx!r}")
            result[c_idx] = _ranking_row_from_dict(payload)
        except (KeyError, TypeError, ValueError, AttributeError) as exc:
            raise WriterError(
                f"resume: '{path}' line {i + 1} has malformed ranking-state data ({exc}).",
                fix_suggestion=_FRESH_START_SUGGESTION,
            ) from exc
    return result
