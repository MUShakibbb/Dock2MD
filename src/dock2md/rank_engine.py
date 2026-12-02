"""
rank_engine.py

The standalone RANKING capability (`dock2md rank`).

Ranking historically lived only inside the fused `run` pipeline, which
made it impossible to change ranking criteria without repeating docking,
reconstruction, and PLIP. This module makes ranking a first-class,
independently orchestratable capability: it consumes the persisted
interaction artifacts (`interactions.csv` + its companion
`interactions.summary.csv`) that `run`/`interactions` already produce,
rebuilds the exact `CompoundRankingRow` objects the fused pipeline built
in memory, and drives the SAME ranking engine (`ranking.rank_compounds`
/ `ranking.write_final_ranking_csv`) to produce a byte-equivalent
`final_ranking.csv`.

Nothing here reimplements ranking logic or the ranking-config grammar:
the ranking specification is parsed by the single shared source of truth
(`workflow_config._build_ranking`), and the interaction-dataset reader is
the same one `fingerprint` uses (`fingerprint_dataset.build_fingerprints`,
default `FeaturePolicy`), so the reconstructed fingerprint's `features`
are identical to the run's own. Because the final-ranking output depends
only on those features, the docking score, and the heavy-atom count --
never on fingerprint provenance fields -- the result matches what `run`
would have written for the same compounds and ranking spec.

Scope note (pre-M5): the persisted `interactions.csv` carries a per-pose
docking score only for compounds that produced at least one interaction
row, so compounds that docked, passed the score gate, and produced ZERO
interactions could not be recovered from these two artifacts and were
reported and excluded. **M5 (resolved):** `interactions.summary.csv` now
persists the representative pose's docking-score provenance
(`docking_engine`/`score_name`/`score_value`/`score_direction`/
`score_units` + GNINA `raw_scores_json`, additive trailing columns), so
`reconstruct_ranking_rows` rebuilds the SAME ranked population the fused
`run` pipeline ranks from memory -- zero-interaction compounds included.
Columns are all-`None` for rows with no score (failed/gated rows, or a
legacy dataset predating the columns); those compounds are still reported
and excluded, but only when NO artifact can vouch for a score.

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
import math
from dataclasses import dataclass
from pathlib import Path
from typing import Optional

from .docking_scores import DockingScoreRecord
from .exceptions import Dock2MDError
from .fingerprint_dataset import (
    build_fingerprints,
    read_interaction_rows,
    read_summary_rows,
)
from .interaction_dataset import InteractionDatasetWriter
from .models import DockingScore, ScoreDirection
from .reference_resolution import ensure_reference_fingerprint
from .requirement_expression import (
    AllOf,
    Expression,
    describe_expression,
    evaluate_expression_detailed,
)
from .curated_site_score import CuratedSite
from .ranking import (
    INTERACTION_DERIVED_METRICS,
    CompoundRankingRow,
    KeyContact,
    KeyContactSet,
    RankingError,
    RankingSpec,
    rank_compounds,
    select_representative_record,
    write_final_ranking_csv,
)
from .utils import ChemistryBasis

logger = logging.getLogger(__name__)


class RankError(Dock2MDError):
    """A user-facing failure of the standalone ranking capability. A
    `Dock2MDError` so the CLI reports it cleanly (no traceback)."""


def _heavy_atom_by_key(summary_rows: list[dict]) -> dict[tuple[str, int], Optional[int]]:
    """Map (identifier, pose) -> heavy_atom_count from the summary CSV, the
    same provenance `run` persisted for `docking_score_per_heavy_atom`."""
    out: dict[tuple[str, int], Optional[int]] = {}
    for row in summary_rows:
        pose_raw = row.get("pose")
        try:
            pose = int(pose_raw)
        except (TypeError, ValueError):
            continue
        raw = row.get("heavy_atom_count")
        value: Optional[int] = None
        if raw not in (None, "", "None"):
            try:
                value = int(float(raw))
            except (TypeError, ValueError):
                value = None
        out[(row["identifier"], pose)] = value
    return out


def _score_from_summary_row(summary_row: dict) -> Optional[DockingScore]:
    """
    M5: rebuild the representative pose's `DockingScore` from the summary
    CSV's persisted provenance columns.

    By the time this runs, `build_fingerprints` has ALREADY enforced the
    integrity contract: where both artifacts carry a score they agree
    (conflict -> `FingerprintDatasetError`), a corrupt `score_value`
    raises there, and a modern summary never carries a half-populated
    score. So `None` here means exactly one thing -- the summary carries
    NO score provenance at all -- and the caller may legitimately fall
    back to the interaction rows (legacy dataset) or skip the compound
    (zero-interaction legacy row). Never a silent choice between two
    disagreeing scores: that refusal already happened upstream.
    """
    engine = (summary_row.get("docking_engine") or "").strip()
    name = (summary_row.get("score_name") or "").strip()
    direction = (summary_row.get("score_direction") or "").strip()
    raw_value = summary_row.get("score_value")
    if raw_value in (None, "", "None"):
        return None
    # Defensive only: build_fingerprints already rejected non-numeric and
    # non-finite score_value above; a second strict parse here keeps this
    # helper total even if ever called on an unvalidated row.
    value = float(raw_value)
    if not engine or not name or not direction:
        return None
    units_raw = summary_row.get("score_units")
    units = units_raw if units_raw not in (None, "", "None") else None
    return DockingScore(
        engine=engine,
        name=name,
        value=value,
        direction=ScoreDirection(direction),
        units=units,
    )


def _raw_scores_from_summary_row(summary_row: dict) -> Optional[dict[str, float]]:
    """M5: the representative pose's non-primary score terms, persisted as a
    JSON object string in `raw_scores_json`. Empty/absent/unparseable ->
    `None` (the CompoundRankingRow.raw_scores default), never a fabricated
    `{}` masquerading as real data."""
    raw = summary_row.get("raw_scores_json")
    if raw in (None, "", "None"):
        return None
    try:
        parsed = json.loads(raw)
    except (TypeError, ValueError):
        return None
    if not isinstance(parsed, dict):
        return None
    # bool is an int subclass, but is not a real docking score. Filter
    # PER TERM, never all-or-nothing: one corrupt term must not discard
    # its valid siblings. Non-numeric (bool/str/list/None/...) and
    # non-finite (NaN/inf) terms are dropped; if nothing valid remains,
    # the column is treated as absent (`None`) -- never a fabricated
    # `{}` masquerading as real data.
    valid: dict[str, float] = {}
    for key, value in parsed.items():
        if isinstance(value, bool) or not isinstance(value, (int, float)):
            continue
        try:
            finite = math.isfinite(value)
        except OverflowError:
            # JSON integers can exceed the range used by ranking arithmetic.
            continue
        if not finite:
            continue
        valid[key] = value
    return valid or None


def _summary_by_key(summary_rows: list[dict]) -> dict[tuple[str, int], dict]:
    """(identifier, pose) -> raw summary row, for the M5 score-provenance read."""
    out: dict[tuple[str, int], dict] = {}
    for row in summary_rows:
        pose_raw = row.get("pose")
        try:
            pose = int(pose_raw)
        except (TypeError, ValueError):
            continue
        out[(row["identifier"], pose)] = row
    return out


def reconstruct_ranking_rows(
    interactions_csv: Path,
    summary_csv: Path,
    *,
    primary_metric: str,
    eligibility_expression: Optional[Expression] = None,
    allow_scoreless: bool = False,
) -> tuple[list[CompoundRankingRow], list[str]]:
    """
    Rebuild one `CompoundRankingRow` per compound from persisted
    interaction artifacts, using the shared dataset reader
    (`build_fingerprints`, default `FeaturePolicy`) so the reconstructed
    fingerprint features match the run's own exactly. Returns
    `(rows, skipped_identifiers)`.

    M5: the docking score comes from the SUMMARY CSV's persisted
    provenance columns when present (every post-gate compound -- including
    zero-interaction ones -- carries them), falling back to the
    interaction rows' per-pose score (already conflict-validated per
    (identifier, pose) by `build_fingerprints`) ONLY for legacy datasets
    whose summary genuinely predates the M5 columns. A compound is skipped
    only when NO artifact can vouch for a score -- the same population the
    fused `run` pipeline ranks from memory.

    F-37: `eligibility_expression` is the compiled `binding_requirements`
    (mode `filter`) / `complex_requirements` tree. It is evaluated on each
    pose's fingerprint, exactly as `InteractionsEngine._append_ranking_row`
    does in `run`, so a pose that fails it carries
    `interaction_eligibility_pass=False` and its reason into the ranking.
    `None` (no requirement configured) keeps every row eligible.

    Integrity note: `build_fingerprints` raises `FingerprintDatasetError`
    when the two artifacts DISAGREE about a compound's score, or when a
    modern summary carries partial/corrupt provenance -- never a silent
    choice of one side, never corruption-mistaken-for-legacy.
    """

    interaction_rows = read_interaction_rows(interactions_csv)
    summary_rows = read_summary_rows(summary_csv)
    fingerprints, _failed = build_fingerprints(interaction_rows, summary_rows)
    heavy = _heavy_atom_by_key(summary_rows)
    summary_by_key = _summary_by_key(summary_rows)

    rows: list[CompoundRankingRow] = []
    skipped: list[str] = []
    for fp in fingerprints:
        summary_row = summary_by_key.get((fp.identifier, fp.pose), {})
        score = _score_from_summary_row(summary_row)
        raw_scores = _raw_scores_from_summary_row(summary_row)
        if score is None:
            # Legacy-dataset fallback ONLY: the summary carries no score
            # provenance at all (genuinely predates the M5 columns -- any
            # partial/corrupt modern provenance already raised in
            # build_fingerprints, never reaching this branch). The
            # interaction rows' per-pose score is then the only artifact
            # left. Zero-interaction compounds have no interaction rows, so
            # they stay skipped here -- unless allow_scoreless=True (every
            # declared ranking metric is interaction-derived, e.g. complexes:
            # output).
            if fp.score_value is None or fp.docking_engine is None or fp.score_direction is None:
                if not allow_scoreless:
                    skipped.append(fp.identifier)
                    continue
            else:
                score = DockingScore(
                    engine=fp.docking_engine,
                    name=fp.score_name or "",
                    value=fp.score_value,
                    direction=ScoreDirection(fp.score_direction),
                    units=fp.score_units,
                )
        eligibility_pass, eligibility_reason = True, ""
        if eligibility_expression is not None:
            outcome = evaluate_expression_detailed(eligibility_expression, fp)
            eligibility_pass, eligibility_reason = outcome.passed, outcome.reason
        rows.append(
            CompoundRankingRow(
                compound_id=fp.identifier,
                representative_pose=fp.pose,
                representative_pose_primary_metric=primary_metric,
                docking_engine=score.engine if score is not None else "",
                docking_score=score,
                heavy_atom_count=heavy.get((fp.identifier, fp.pose)),
                raw_scores=raw_scores,
                query_fingerprint=fp,
                interaction_eligibility_pass=eligibility_pass,
                interaction_eligibility_failure_reason=eligibility_reason,
            )
        )
    return rows, skipped


def _as_score_record(row: CompoundRankingRow, source_path: Path) -> DockingScoreRecord:
    """
    A throwaway `DockingScoreRecord` view of one `CompoundRankingRow`,
    built only so `ranking.select_representative_record` (DD-132/DD-134's
    single owner of "which pose does this compound contribute") can be
    reused unchanged here (DD-186).

    `docking_file`/`score_source` are real dataclass fields with no
    correspondence in a `CompoundRankingRow` -- filled with placeholders
    because `select_pose_cohort`/`_record_metric_value` never read them
    (confirmed: they read only `.score`, `.pose`, `.identifier`,
    `.raw_scores`, and `.key` for the result lookup below). Not a second
    implementation of pose selection, and not a source of any ranked
    value -- purely an adapter across the two record shapes.
    """

    return DockingScoreRecord(
        identifier=row.compound_id,
        docking_file=source_path,
        pose=row.representative_pose,
        score=row.docking_score,
        score_source="csv",
        raw_scores=row.raw_scores,
    )


def reduce_to_representative(
    rows: list[CompoundRankingRow], primary_metric: str, source_path: Path
) -> list[CompoundRankingRow]:
    """
    DD-186: collapse pose-level rows to the one representative row per
    compound, via `select_representative_record` -- the same function
    (and therefore the same tie-break rule, lowest pose number, and the
    same `POSE_SELECTABLE_METRICS` anti-circularity guard) DD-166 already
    uses inside the fused `run` pipeline. A compound with a single pose
    passes through unchanged: its one-record cohort has nothing to choose
    between.
    """

    by_compound: dict[str, list[CompoundRankingRow]] = {}
    for row in rows:
        by_compound.setdefault(row.compound_id, []).append(row)

    by_key = {(row.compound_id, row.representative_pose): row for row in rows}

    reduced: list[CompoundRankingRow] = []
    for group in by_compound.values():
        if len(group) == 1:
            reduced.append(group[0])
            continue
        if any(r.docking_score is None for r in group):
            if primary_metric in INTERACTION_DERIVED_METRICS:
                reduced.append(min(group, key=lambda r: r.representative_pose))
                continue
            raise RankingError(
                f"Compound '{group[0].compound_id}' has multiple poses without docking "
                f"scores and cannot select a representative pose by {primary_metric!r}."
            )
        records = [_as_score_record(r, source_path) for r in group]
        winner = select_representative_record(records, primary_metric)
        reduced.append(by_key[winner.key])
    return reduced


@dataclass(slots=True)
class RankConfig:
    """Everything the standalone rank capability needs. `spec` and the
    optional key-contact / binding-site sets come from the shared
    `_build_ranking` parser -- never re-derived here."""

    interactions_csv: Path
    final_ranking_csv: Path
    spec: RankingSpec
    summary_csv: Optional[Path] = None
    #: DD-186: the unreduced ranking -- every pose that has its own summary
    #: row, ranked independently, one row per (compound, pose). (A `run` with
    #: poses_per_compound > 1 has one summary row per compound, DD-134/DD-421,
    #: so there it is one row per compound; issue #581.) `final_ranking_csv`
    #: above is ALWAYS one row per compound (write_final_ranking_csv's own
    #: documented contract); this is the separate artifact that preserves
    #: pose-level detail rather than putting a mode switch on the primary
    #: file. `None` (the default) means this second file is simply not
    #: written -- no cost paid unless asked for.
    pose_level_ranking_csv: Optional[Path] = None
    key_contacts: Optional[KeyContactSet] = None
    reference_fingerprint: object = None
    #: DD-179: needed only to resolve a `pose:` reference, which must be
    #: analysed against the same receptor the dataset was produced with.
    #: `dock2md rank` can legitimately run without one -- a stored-dataset
    #: reference needs no receptor -- so this stays optional and a pose
    #: reference without it is refused with that explanation.
    receptor: Optional[Path] = None
    essential_residues: Optional[KeyContactSet] = None
    #: F-37: the compiled `binding_requirements` (mode `filter`) or
    #: `complex_requirements` tree; poses failing it are reported ineligible.
    eligibility_expression: Optional[Expression] = None
    binding_site: Optional[KeyContactSet] = None
    #: D4 (2026-08-26): the curated-site contact score's fixed residue set.
    #: Not yet parsed from YAML (`_build_ranking` has no `curated_site`
    #: surface) -- constructed directly in Python by the D4 driver, mirroring
    #: how `essential_residues`/`binding_site` are threaded here.
    curated_site: Optional[CuratedSite] = None
    overwrite: bool = False
    quiet: bool = False

    def __post_init__(self) -> None:
        self.interactions_csv = Path(self.interactions_csv)
        self.final_ranking_csv = Path(self.final_ranking_csv)
        if self.pose_level_ranking_csv is not None:
            self.pose_level_ranking_csv = Path(self.pose_level_ranking_csv)
        if self.summary_csv is None:
            self.summary_csv = InteractionDatasetWriter.derive_summary_path(self.interactions_csv)
        else:
            self.summary_csv = Path(self.summary_csv)


class RankEngine:
    """Reconstruct ranking rows from persisted interactions and write
    final_ranking.csv via the shared ranking engine -- mirrors
    `RunEngine._finalize_ranking` exactly (same call, same eligible/
    ineligible split), just sourced from disk instead of live pipeline
    state."""

    def __init__(self, config: RankConfig):
        self.config = config

    def run(self) -> None:
        cfg = self.config

        for role, path in (("interactions", cfg.interactions_csv), ("summary", cfg.summary_csv)):
            if not path.exists():
                raise RankError(
                    f"{role} CSV '{path}' does not exist -- ranking consumes the "
                    "interactions.csv (+ its companion .summary.csv) produced by "
                    "`dock2md interactions` (or `run`)."
                )
        if cfg.final_ranking_csv.exists() and not cfg.overwrite:
            raise RankError(
                f"'{cfg.final_ranking_csv}' already exists -- pass --overwrite to "
                "replace it (re-ranking with different criteria is expected to "
                "overwrite the previous ranking)."
            )

        allow_scoreless = all(
            m in INTERACTION_DERIVED_METRICS for m in cfg.spec.metrics
        )
        rows, skipped = reconstruct_ranking_rows(
            cfg.interactions_csv, cfg.summary_csv, primary_metric=cfg.spec.primary_metric,
            eligibility_expression=cfg.eligibility_expression,
            allow_scoreless=allow_scoreless,
        )
        if cfg.eligibility_expression is not None:
            logger.info(
                "Requirement applied: %s (%d of %d pose row(s) fail it).",
                describe_expression(cfg.eligibility_expression),
                sum(1 for r in rows if not r.interaction_eligibility_pass), len(rows),
            )
        if skipped:
            unique = sorted(set(skipped))
            logger.warning(
                "%d compound(s) had no recoverable docking score in either "
                "the summary's persisted score-provenance columns or the "
                "interaction rows (e.g. a legacy dataset predating the M5 "
                "columns, with zero-interaction poses) and were excluded "
                "from ranking: %s%s.",
                len(unique), ", ".join(unique[:10]),
                " ..." if len(unique) > 10 else "",
            )
        if not rows:
            raise RankError(
                f"No rankable compounds recovered from '{cfg.interactions_csv}'. "
                "Every compound was zero-interaction or the dataset is empty."
            )

        # DD-179 §7c. `dock2md rank` re-ranks a finished dataset and may have
        # no receptor at all; `ensure_reference_fingerprint` refuses a pose
        # reference in that case with a message saying so, rather than
        # failing later inside a complex build.
        ref_basis = (
            ChemistryBasis.HEAVY_ATOM.value
            if allow_scoreless and all(
                r.query_fingerprint is not None
                and r.query_fingerprint.chemistry_basis == ChemistryBasis.HEAVY_ATOM.value
                for r in rows
            )
            else ChemistryBasis.REFERENCE_CHEMISTRY.value
        )
        reference_fingerprint, _resolved_from = ensure_reference_fingerprint(
            cfg.reference_fingerprint, receptor=cfg.receptor,
            chemistry_basis=ref_basis,
        )

        # DD-186: `write_final_ranking_csv` documents "exactly one row per
        # compound" as its contract. `run`'s own pipeline already satisfies
        # it by construction (DD-166 reduces to a representative pose
        # BEFORE any `CompoundRankingRow` is built). `rank_engine` did not
        # -- `rows` here is one row per (compound, pose), so `rank_compounds`
        # on `rows` unreduced would rank poses independently and let one
        # compound occupy several ranks, silently violating that contract.
        # Reducing here, always, is the fix -- not a new mode with a
        # default, since the un-reduced state was never a documented,
        # supported behaviour to begin with.
        from dataclasses import replace as _dc_replace

        if allow_scoreless and all(r.docking_score is None for r in rows):
            effective_spec = _dc_replace(cfg.spec, primary_metric=cfg.spec.metrics[0])
            rows = [
                _dc_replace(r, representative_pose_primary_metric=effective_spec.primary_metric)
                for r in rows
            ]
        else:
            effective_spec = cfg.spec
        reduced_rows = reduce_to_representative(
            rows, effective_spec.primary_metric, cfg.interactions_csv,
        )
        if len(reduced_rows) != len(rows):
            logger.info(
                "Pose redundancy reduction: %d pose-level row(s) collapsed to "
                "%d compound row(s) (%d pose(s) eliminated) via "
                "primary_metric=%r.",
                len(rows), len(reduced_rows), len(rows) - len(reduced_rows),
                effective_spec.primary_metric,
            )

        try:
            ranked = rank_compounds(
                reduced_rows, effective_spec,
                key_contacts=cfg.key_contacts,
                reference_fingerprint=reference_fingerprint,
                essential_residues=cfg.essential_residues,
                binding_site=cfg.binding_site,
                curated_site=cfg.curated_site,
            )
        except RankingError as exc:
            raise RankError(f"Ranking failed: {exc}") from exc

        ineligible = [r for r in reduced_rows if not r.interaction_eligibility_pass]
        write_final_ranking_csv(ranked, ineligible, effective_spec, cfg.final_ranking_csv)
        logger.info(
            "Wrote final_ranking.csv (%s): %d ranked, %d ineligible.",
            cfg.final_ranking_csv, len(ranked), len(ineligible),
        )

        # DD-186: the separate, always-optional pose-level view -- every
        # pose with its own summary row ranked independently, never mixed into
        # final_ranking.csv. `None` (the default) means it is simply not
        # produced; nothing pays for it unless a path was supplied.
        if cfg.pose_level_ranking_csv is not None:
            if cfg.pose_level_ranking_csv.exists() and not cfg.overwrite:
                raise RankError(
                    f"'{cfg.pose_level_ranking_csv}' already exists -- pass "
                    "--overwrite to replace it."
                )
            try:
                ranked_pose_level = rank_compounds(
                    rows, effective_spec,
                    key_contacts=cfg.key_contacts,
                    reference_fingerprint=reference_fingerprint,
                    essential_residues=cfg.essential_residues,
                    binding_site=cfg.binding_site,
                    curated_site=cfg.curated_site,
                )
            except RankingError as exc:
                raise RankError(f"Pose-level ranking failed: {exc}") from exc
            ineligible_pose_level = [r for r in rows if not r.interaction_eligibility_pass]
            write_final_ranking_csv(
                ranked_pose_level, ineligible_pose_level, effective_spec,
                cfg.pose_level_ranking_csv,
            )
            logger.info(
                "Wrote pose-level ranking (%s): %d ranked, %d ineligible -- "
                "every pose with its own summary row, independently ranked, "
                "one row per (compound, pose).",
                cfg.pose_level_ranking_csv, len(ranked_pose_level), len(ineligible_pose_level),
            )


def _ranking_names_residues(ranking_dict: dict) -> bool:
    """
    Does this `ranking:` section name receptor residues anywhere?

    Only then is the receptor read and indexed, which is why this cannot
    simply look for the three sibling keys any more: since DD-178 a metric's
    residues may be nested inside the metric itself
    (`metrics.important_residue_coverage.residues`), and missing that would
    hand `_build_ranking` an empty residue index -- turning a resolvable
    `A:GLU166` into a spurious "no such residue" refusal.

    Deliberately over-inclusive: a `residues` key under any metric counts.
    The cost of a false positive is one receptor parse; the cost of a false
    negative is a wrong error message on a valid config.
    """

    if any(k in ranking_dict for k in ("key_contacts", "important_residues", "binding_site")):
        return True
    for ref_key in ("reference_compound", "fingerprint_reference"):
        ref_val = ranking_dict.get(ref_key)
        if isinstance(ref_val, dict) and "profile_csv" in ref_val:
            return True
    metrics = ranking_dict.get("metrics")
    if isinstance(metrics, dict):
        for entry in metrics.values():
            if not isinstance(entry, dict) or entry.get("enabled", True) is False:
                continue
            if "residues" in entry:
                return True
            for ref_key in ("reference_compound", "fingerprint_reference"):
                ref_val = entry.get(ref_key)
                if isinstance(ref_val, dict) and "profile_csv" in ref_val:
                    return True
    return False


def _requirements_active(document: dict) -> bool:
    """Is a `binding_requirements` / `complex_requirements` section enabled?"""

    from .workflow_config import _require_bool

    for name in ("binding_requirements", "complex_requirements"):
        section = document.get(name)
        if section is None:
            continue
        if not isinstance(section, dict):
            return True  # let the compile step refuse a malformed section by name
        if _require_bool(f"{name}.enabled", section.get("enabled", True)):
            return True
    return False


def build_requirements(
    document: dict, residue_index: dict,
) -> tuple[Optional[Expression], Optional[KeyContactSet]]:
    """
    F-37: compile `binding_requirements` / `complex_requirements` from a
    rank config document into `(eligibility_expression, essential_residues)`
    with the compile functions `run --config` and `interactions --config`
    use, so a section means the same thing in all three. One difference:
    `run` accepts the deprecated `eligibility` spelling with a warning and
    `rank` refuses it (it never read it, and a silently ignored filter is
    the defect this function exists to end).

    `binding_requirements.mode: filter` and `complex_requirements` give the
    eligibility expression; `mode: penalize` gives the `essential_residues`
    set the `essential_residue_satisfaction` metric reads (never both).
    The deprecated `eligibility` spelling is refused here rather than
    dropped. At most one of the two sections may be enabled.
    """

    from .workflow_config import (
        WorkflowConfigError,
        _BINDING_REQUIREMENTS_KEYS,
        _VALID_BINDING_REQUIREMENTS_MODES,
        _compile_eligibility,
        _compile_essential_residue_predicates,
        _reject_unknown,
        _require_bool,
        _require_mapping,
    )

    if "eligibility" in document:
        raise WorkflowConfigError(
            "'eligibility' is the deprecated spelling and `rank --config` does not "
            "read it. Use 'binding_requirements' or 'complex_requirements'."
        )

    active = []
    for name in ("binding_requirements", "complex_requirements"):
        if name not in document:
            continue
        section = _require_mapping(name, document[name])
        if _require_bool(f"{name}.enabled", section.get("enabled", True)):
            active.append((name, section))
    if len(active) > 1:
        raise WorkflowConfigError(
            "'binding_requirements' and 'complex_requirements' are alternative "
            "spellings of the same section -- at most one may be ENABLED in the same document."
        )
    if not active:
        return None, None

    name, section = active[0]
    if name == "binding_requirements":
        _reject_unknown(name, section, _BINDING_REQUIREMENTS_KEYS)
        mode = section.get("mode", "filter")
        if mode not in _VALID_BINDING_REQUIREMENTS_MODES:
            raise WorkflowConfigError(
                f"'binding_requirements.mode' must be one of "
                f"{sorted(_VALID_BINDING_REQUIREMENTS_MODES)}, got {mode!r}."
            )
        predicates = _compile_essential_residue_predicates(
            {k: v for k, v in section.items() if k not in ("enabled", "mode")}, residue_index,
        )
        if mode == "filter":
            return AllOf(predicates), None
        return None, KeyContactSet(
            contacts=tuple(KeyContact(predicate=p, weight=1.0) for p in predicates)
        )
    return _compile_eligibility(
        {k: v for k, v in section.items() if k != "enabled"}, residue_index,
        section=name, interaction_key="interaction",
    ), None


def load_rank_config(
    *,
    interactions_csv: Path,
    final_ranking_csv: Path,
    ranking_dict: dict,
    engine: str = "vina",
    receptor: Optional[Path] = None,
    summary_csv: Optional[Path] = None,
    pose_level_ranking_csv: Optional[Path] = None,
    overwrite: bool = False,
    quiet: bool = False,
    requirements_dict: Optional[dict] = None,
    curated_site: Optional[CuratedSite] = None,
) -> tuple[RankConfig, list[str]]:
    """
    Build a `RankConfig` by parsing `ranking_dict` through the SINGLE
    shared ranking-config parser (`workflow_config._build_ranking`) -- the
    same one `run --config`'s `ranking:` section uses, so a ranking block
    behaves identically whether it drives the fused pipeline or a
    standalone re-rank. Returns `(config, deprecation_warnings)`.
    """

    from .workflow_config import _build_ranking, _read_receptor_residue_index, _require_bool

    from .workflow_config import WorkflowConfigError

    if not isinstance(ranking_dict, dict):
        raise WorkflowConfigError(
            f"'ranking' must be a mapping, got {type(ranking_dict).__name__}."
        )
    if "enabled" in ranking_dict:
        if not _require_bool("ranking.enabled", ranking_dict["enabled"]):
            raise WorkflowConfigError(
                "'ranking.enabled' is false -- enable ranking in the config or pass "
                "an active ranking specification."
            )
        ranking_dict = {k: v for k, v in ranking_dict.items() if k != "enabled"}

    requirements_dict = requirements_dict or {}
    has_requirements = _requirements_active(requirements_dict)
    receptor_residue_index: dict = {}
    if receptor is None and has_requirements:
        raise WorkflowConfigError(
            "binding_requirements / complex_requirements name receptor residues, so "
            "`rank` needs the receptor to resolve them: pass --receptor (or set "
            "'receptor' in the config)."
        )
    if receptor is not None and (has_requirements or _ranking_names_residues(ranking_dict)):
        receptor_residue_index = _read_receptor_residue_index(Path(receptor))

    eligibility_expression, essential_residues = build_requirements(
        requirements_dict, receptor_residue_index,
    )
    (
        spec, key_contacts, _kc_text, reference_fp, _ref_src,
        binding_site, _bs_text, _vocab, deprecation_warnings,
    ) = _build_ranking(
        ranking_dict, engine, True, receptor_residue_index,
        essential_residues=essential_residues,
        curated_site=curated_site,
    )

    config = RankConfig(
        interactions_csv=Path(interactions_csv),
        final_ranking_csv=Path(final_ranking_csv),
        spec=spec,
        summary_csv=Path(summary_csv) if summary_csv is not None else None,
        pose_level_ranking_csv=(
            Path(pose_level_ranking_csv) if pose_level_ranking_csv is not None else None
        ),
        key_contacts=key_contacts,
        reference_fingerprint=reference_fp,
        receptor=Path(receptor) if receptor is not None else None,
        essential_residues=essential_residues,
        eligibility_expression=eligibility_expression,
        binding_site=binding_site,
        curated_site=curated_site,
        overwrite=overwrite,
        quiet=quiet,
    )
    return config, deprecation_warnings
