"""
fingerprint_dataset.py

Reads Dock2MD's normalized interaction dataset (interactions.csv +
its companion interactions.summary.csv), cross-validates the two
against each other, builds `InteractionFingerprint` objects, and
writes the sparse/dense/comparison/pairwise export CSVs.

Does not run PLIP, PubChem, or reconstruction again -- this is a
downstream analysis layer over an already-finished dataset, so
fingerprints can be regenerated (or regenerated with a different
reference/matrix option) without repeating any of that work.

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

from .exceptions import FileMissingError, FingerprintDatasetError
from .geometry_quality import scoring_distance
from .fingerprint import (
    BLANK_CHAIN_PLACEHOLDER,
    FeaturePolicy,
    FeatureSchema,
    FeatureSpaceMode,
    InteractionFingerprint,
    ResidueIdentity,
    build_geometry_index,
    canonical_feature_key,
    normalize_residue_number,
    jaccard_similarity,
    require_matching_chemistry_basis,
    require_matching_feature_policy,
)
from .utils import ChemistryBasis

logger = logging.getLogger(__name__)


FEATURE_DELIMITER = ";"

#
# Generic docking-score provenance columns, replacing the former
# Vina-only `vina_score` column across every fingerprint-derived
# output (the second-engine checkpoint's schema migration). Shared as
# one tuple so every CSV that carries this provenance uses identical
# column names/order.
#
SCORE_PROVENANCE_FIELDNAMES = (
    "docking_engine", "score_name", "score_value", "score_direction", "score_units",
)

SPARSE_FIELDNAMES = (
    "identifier", "pose", *SCORE_PROVENANCE_FIELDNAMES, "feature_count", "features",
    "chemistry_basis", "ligand_source",
    "feature_policy_id", "feature_policy",
)

COMPARISON_FIELDNAMES = (
    "identifier", "pose", *SCORE_PROVENANCE_FIELDNAMES,
    "reference_identifier", "reference_pose",
    "intersection_count", "union_count",
    "query_feature_count", "reference_feature_count",
    "jaccard_similarity",
    "shared_features", "query_only_features", "reference_only_features",
    "chemistry_basis", "ligand_source",
    "reference_chemistry_basis", "reference_ligand_source",
    "feature_policy_id", "feature_policy",
    "reference_feature_policy_id", "reference_feature_policy",
)


# ==========================================================
# CSV Readers
# ==========================================================


def _require_input_file(path: Path, what: str) -> Path:
    """A missing input is a typed refusal that names the file, not a raw
    `FileNotFoundError` traceback reported as an unexpected error."""
    path = Path(path)
    if not path.exists():
        raise FileMissingError(f"{what} not found: '{path}'.")
    if path.is_dir():
        raise FileMissingError(f"{what} is a folder, not a file: '{path}'.")
    return path  # a pipe or /dev/stdin is allowed: `open()` always read those


def read_interaction_rows(path: Path) -> list[dict]:
    path = _require_input_file(path, "Interactions CSV")
    with path.open("r", newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def read_summary_rows(path: Path) -> list[dict]:
    path = _require_input_file(path, "Summary CSV")
    with path.open("r", newline="", encoding="utf-8") as handle:
        return drop_superseded_failures(list(csv.DictReader(handle)))


def drop_superseded_failures(rows: list[dict]) -> list[dict]:
    """
    DD-378: the summary is also `run`'s resume ledger (DD-058E decision 3)
    and is only ever appended to. `--resume` re-attempts every `failed`
    compound (decision 10) and appends its new outcome, so the earlier
    `failed` row stays in the file: a compound that failed and then docked
    is listed both as failed and as ok. The later row is the outcome; a
    `failed` row is dropped when a later row carries the same
    `candidate_index` (shared by every pose of one compound; identifiers
    are not unique, DD-045). Rows without a `candidate_index` -- written by
    `interactions`, or before DD-058E -- are never dropped.
    """
    last_position = {}
    for position, row in enumerate(rows):
        index = (row.get("candidate_index") or "").strip()
        if index:
            last_position[index] = position
    return [
        row for position, row in enumerate(rows)
        if not (
            row.get("status") == "failed"
            and (row.get("candidate_index") or "").strip()
            and last_position[(row.get("candidate_index") or "").strip()] > position
        )
    ]


# ==========================================================
# Parsing Helpers
# ==========================================================


#
# DD-369: the statuses a compound can end in WITHOUT ever having a pose.
# `run`/`dock` write these with `pose=None` (a blank cell) when the
# compound never got as far as docking output -- a per-compound failure
# before or during docking, or a pre-docking filter rejection. Exactly
# the statuses `build_fingerprints` already excludes from every
# fingerprint population; "ok"/"zero_interactions" always need a pose.
#
_POSELESS_TERMINAL_STATUSES = frozenset({"failed", "gated", "filtered", "docked"})


def _is_blank_pose(value) -> bool:
    return value is None or not str(value).strip()


def _parse_pose(value: str, identifier: str) -> int:
    try:
        return int(str(value).strip())
    except (TypeError, ValueError):
        raise FingerprintDatasetError(
            f"Malformed pose value {value!r} for identifier '{identifier}'."
        ) from None


def _parse_int(value: str, identifier: str, pose: int, field: str) -> int:
    try:
        return int(str(value).strip())
    except (TypeError, ValueError):
        raise FingerprintDatasetError(
            f"Malformed {field} value {value!r} for identifier "
            f"'{identifier}' pose {pose}."
        ) from None


def _parse_optional_float(value) -> Optional[float]:
    if value is None:
        return None
    text = str(value).strip()
    if not text:
        return None
    try:
        parsed = float(text)
    except ValueError as exc:
        raise FingerprintDatasetError(
            f"Malformed numeric geometry value {value!r}."
        ) from exc
    if not math.isfinite(parsed):
        raise FingerprintDatasetError(
            f"Non-finite numeric geometry value {value!r}."
        )
    return parsed


def _row_residue_identity(row: dict, resnum: int) -> ResidueIdentity:
    """
    Build the `ResidueIdentity` a residue-filtering `FeaturePolicy`
    compares against, from one raw interaction row -- canonicalized
    (uppercased chain/resname) exactly as `parse_residue_key` already
    canonicalizes filter-input tokens, so a filter and real row data
    compare consistently regardless of the source file's own casing.
    """

    chain = row["protein_chain"].strip() if row["protein_chain"] else ""
    chain = chain if chain else BLANK_CHAIN_PLACEHOLDER

    return ResidueIdentity(
        chain=chain if chain == BLANK_CHAIN_PLACEHOLDER else chain.upper(),
        resname=row["protein_resname"].upper(),
        resnum=resnum,
    )


def _chemistry_basis_or_legacy_default(row: dict) -> str:
    """
    The one, centralized legacy-migration rule for `chemistry_basis`
    -- every reader of a possibly-pre-provenance interactions.csv/
    interactions.summary.csv row must go through this, rather than
    each caller scattering its own `dict.get(..., "reference_chemistry")`.

    A dataset written before this field existed is, as a simple fact,
    a reference-chemistry dataset -- reference-chemistry reconstruction
    was the only interaction-analysis path `interactions`/`screen` ever
    supported before this migration. This is a legacy default, not an
    "unknown" sentinel: there is nothing actually ambiguous about it.
    """

    value = row.get("chemistry_basis")
    if value is None or not str(value).strip():
        return ChemistryBasis.REFERENCE_CHEMISTRY.value
    return str(value).strip()


def _consistent_row_provenance(
    rows: list[dict], identifier: str, pose: int,
) -> tuple[str, Optional[str]]:
    """
    A single fingerprint identity (identifier, pose) must not silently
    aggregate interaction rows recorded under different provenance --
    that would misrepresent one compound/pose as having a single,
    coherent chemistry basis when it does not. Every row is required
    to agree; the first disagreement (on either dimension) is a hard
    error, never resolved by picking the first value or a majority.
    """

    chemistry_basis_values = {_chemistry_basis_or_legacy_default(row) for row in rows}
    if len(chemistry_basis_values) > 1:
        raise FingerprintDatasetError(
            f"Conflicting chemistry_basis for identifier '{identifier}' "
            f"pose {pose}: {sorted(chemistry_basis_values)!r}."
        )

    ligand_source_values = {row.get("ligand_source") for row in rows}
    if len(ligand_source_values) > 1:
        raise FingerprintDatasetError(
            f"Conflicting ligand_source for identifier '{identifier}' "
            f"pose {pose}: {sorted(v for v in ligand_source_values if v is not None)!r}."
        )

    return chemistry_basis_values.pop(), ligand_source_values.pop()


def _provenance_key(
    engine: Optional[str],
    name: Optional[str],
    value: Optional[float],
    direction: Optional[str],
    units: Optional[str],
) -> tuple:
    """Canonical score-provenance identity for exact-match comparison.

    `score_value` compares as a parsed float (never a raw string), so
    `"-9.5"` and `"-9.50"` agree. A missing value yields the all-`None`
    key -- which only ever equals another missing key, never a real
    score.
    """
    return (
        (str(engine).strip() if engine not in (None, "") else None),
        (str(name).strip() if name not in (None, "") else None),
        float(value) if value is not None else None,
        (str(direction).strip() if direction not in (None, "") else None),
        (units if units not in (None, "", "None") else None),
    )


def _summary_provenance_key(summary_row: dict) -> tuple:
    """Canonical key for the summary row's M5 score columns.

    A non-numeric `score_value` alongside otherwise-present provenance
    is corrupt provenance, not "missing": it yields a sentinel key that
    can never equal a real parsed float, so the caller's conflict check
    fires instead of silently falling back to the other artifact.
    """
    raw_value = summary_row.get("score_value")
    value: Optional[float] = None
    if raw_value in (None, "", "None"):
        value = None
    else:
        try:
            value = float(raw_value)
        except (TypeError, ValueError):
            return ("__corrupt__", "__corrupt__", float("nan"), "__corrupt__", "__corrupt__")
    return _provenance_key(
        summary_row.get("docking_engine"),
        summary_row.get("score_name"),
        value,
        summary_row.get("score_direction"),
        summary_row.get("score_units"),
    )


#
# M5 score columns. Used to distinguish a legacy summary (no M5 columns
# at all -- the interaction-row fallback is legitimate) from a modern
# schema carrying partial/corrupt provenance (hard failure, never a
# silent fallback that would make corruption look like legacy data).
#
M5_SUMMARY_SCORE_COLUMNS = (
    "docking_engine",
    "score_name",
    "score_value",
    "score_direction",
    "score_units",
)


def _parse_provenance_float(raw_value: object) -> Optional[float]:
    """Strict float parse for score provenance: blanks are missing
    (`None`); garbage and non-finite values are corrupt (never silently
    0.0 or a quiet fallback)."""
    if raw_value in (None, "", "None"):
        return None
    try:
        value = float(raw_value)  # type: ignore[arg-type]
    except (TypeError, ValueError):
        raise FingerprintDatasetError(
            f"Corrupt docking-score provenance: score_value {raw_value!r} "
            "is not a number."
        ) from None
    if not math.isfinite(value):
        raise FingerprintDatasetError(
            f"Corrupt docking-score provenance: score_value {raw_value!r} "
            "is not finite."
        ) from None
    return value


def _validated_summary_score(summary_row: dict, identifier: str, pose: int) -> tuple:
    """Canonical key for the summary row's M5 score provenance, STRICT.

    Missing (blank) components are `None` in the key -- absence, not
    corruption. A non-numeric/non-finite `score_value` is corruption and
    raises `FingerprintDatasetError` here rather than degrading to a
    silent "missing" that the rank layer could mistake for legacy data.
    """
    return _provenance_key(
        summary_row.get("docking_engine"),
        summary_row.get("score_name"),
        _parse_provenance_float(summary_row.get("score_value")),
        summary_row.get("score_direction"),
        summary_row.get("score_units"),
    )


def _refuse_terminal_score(summary_row: dict, identifier: str, pose: Optional[int]) -> None:
    """A "gated"/"filtered"/"docked" row must carry no score provenance.

    Those paths write no DockingScore into the summary, so provenance on
    one is a writer bug -- refused loudly rather than silently ignored.
    `pose` is None for a DD-369 poseless row.
    """
    summary_key = _validated_summary_score(summary_row, identifier, pose)
    if summary_key != (None, None, None, None, None):
        where = "(no pose)" if pose is None else f"pose {pose}"
        raise FingerprintDatasetError(
            f"Summary carries docking-score provenance for identifier "
            f"'{identifier}' {where} with terminal status "
            f"{summary_row['status']!r}: {summary_key!r}. Pre/post-analysis rows "
            "write no score -- refusing to carry it silently."
        )


def _row_features(
    rows: list[dict],
    identifier: str,
    pose: int,
    feature_policy: FeaturePolicy,
) -> tuple[set, list[tuple[str, Optional[float], Optional[float]]]]:
    """One compound/pose's feature keys and geometry, every row validated
    first; shared by the summary-declared poses and DD-421's other poses."""

    features = set()
    geometry_measurements: list[tuple[str, Optional[float], Optional[float]]] = []
    for row in rows:
        # DD-351: an int, or "60D" for an insertion-coded residue.
        try:
            resnum = normalize_residue_number(row["protein_resnum"])
        except FingerprintDatasetError:
            raise FingerprintDatasetError(
                f"Malformed protein_resnum value {row['protein_resnum']!r} "
                f"for identifier '{identifier}' pose {pose}."
            ) from None

        try:
            feature_key = canonical_feature_key(
                row["protein_chain"],
                row["protein_resname"],
                resnum,
                row["interaction_type"],
            )
        except FingerprintDatasetError as exc:
            raise FingerprintDatasetError(
                f"{exc.message} (identifier '{identifier}' pose {pose})."
            ) from exc

        #
        # Filtering happens strictly AFTER the unconditional
        # canonical_feature_key validation above -- an
        # unrecognized interaction_type is always a hard error,
        # never silently swallowed just because the active
        # policy would also have excluded that type.
        #
        if row["interaction_type"] not in feature_policy.interaction_types:
            continue

        if feature_policy.residue_mode != "unrestricted":
            residue_identity = _row_residue_identity(row, resnum)

            if (
                feature_policy.residue_mode == "include"
                and residue_identity not in feature_policy.residues
            ):
                continue

            if (
                feature_policy.residue_mode == "exclude"
                and residue_identity in feature_policy.residues
            ):
                continue

        features.add(feature_key)
        # DD-179: interactions.csv already carries a distance and an
        # angle per row. Kept beside the feature key so a reference
        # fingerprint loaded from a previous run can anchor geometry
        # scoring; a dataset written before those columns existed
        # simply contributes nothing here.
        scored_dist = scoring_distance(
            row.get("interaction_type", ""),
            _parse_optional_float(row.get("distance")),
            row.get("details"),
        )
        if scored_dist is not None and not math.isfinite(scored_dist):
            raise FingerprintDatasetError(
                f"Non-finite scoring distance {scored_dist!r} in details for row "
                f"{row.get('identifier', '?')!r} pose {row.get('pose', '?')!r}."
            )
        geometry_measurements.append((
            feature_key,
            # DD-182: same D...A rule as the live path, from the same
            # shared function -- two notions of "the distance geometry
            # grades" would be exactly the drift this avoids.
            scored_dist,
            _parse_optional_float(row.get("angle")),
        ))
    return features, geometry_measurements


# ==========================================================
# Cross-Validation + Fingerprint Construction
# ==========================================================


def build_fingerprints(
    interaction_rows: list[dict],
    summary_rows: list[dict],
    feature_policy: FeaturePolicy = FeaturePolicy.default(),
    *,
    pose_level: bool = False,
) -> tuple[list[InteractionFingerprint], list[dict]]:
    """
    Cross-validate interactions.csv against interactions.summary.csv
    and build one `InteractionFingerprint` per "ok"/"zero_interactions"
    compound/pose. Returns (fingerprints, failed_summary_rows).

    DD-421: `run` with `interactions.poses_per_compound > 1` writes every
    analysed pose's rows but one summary row, for the representative pose
    (DD-134). Rows of another pose of an identifier whose summary row is
    "ok" or "zero_interactions" are therefore pose-level detail, not
    orphans: they are validated like any row, then returned as their own
    fingerprints only when `pose_level` is True (no summary row declares
    their count, so none is checked). Compound-level callers keep the
    default and get the representative pose alone, as `run` ranks it. A
    non-representative pose PLIP found nothing for leaves no row anywhere,
    so it can have no fingerprint.

    The summary CSV is authoritative for processing status -- an
    identifier absent from interactions.csv is NOT inferred to be
    zero-interaction; only an explicit "zero_interactions" status row
    is. Every integrity rule below raises `FingerprintDatasetError`
    rather than silently repairing or guessing:

    * duplicate (identifier, pose) entries within the summary CSV
    * an (identifier, pose) with interaction rows but no summary entry,
      unless another pose of that identifier has an "ok" or
      "zero_interactions" summary entry (DD-421, above)
    * status "ok" with no interaction rows, or with a row count that
      doesn't match the summary's own recorded interaction_count
    * status "zero_interactions" or "failed" with interaction rows
      present anyway
    * an unrecognized status value
    * conflicting score provenance (engine/name/value/direction/units)
      across a compound/pose's own rows
    * a malformed (non-integer) pose or interaction_count value. A blank
      pose is malformed only where a pose must exist: a "failed",
      "gated", "filtered" or "docked" row with a blank pose is a compound
      that never produced one (DD-369) and is reported as failed, in
      summary order, without an (identifier, pose) identity
    * an interaction_type outside plip_runner.py's normalized set
      (via `canonical_feature_key`)

    Zero-interaction compounds carry no score provenance in the returned
    `InteractionFingerprint` (all five fields `None`) -- there are no
    interaction rows to read one from, and this reader deliberately does
    not attribute interaction-row provenance to a compound with no
    interactions. M5: the summary CSV itself now DOES carry per-compound
    score-provenance columns (appended by `run`/`interactions`), so
    consumers that need the zero-interaction compound's docking score --
    the standalone `rank` rebuilding `run`'s full ranked population --
    read them from the raw summary row, not from this fingerprint.

    `feature_policy` (default: unrestricted, all known interaction
    types) is applied ONLY here, as the single architectural seam for
    fingerprint-feature filtering -- never earlier (interactions.csv/
    interactions.summary.csv are read, never written or altered by
    this function) and never later (every downstream export operates
    exclusively on the already-built `InteractionFingerprint.features`).
    Every row is still validated via `canonical_feature_key`
    UNCONDITIONALLY, before any filter decision is applied -- an
    unrecognized `interaction_type` is always a hard dataset-integrity
    error, regardless of whether the active policy would have excluded
    that type anyway. This preserves the identical, complete
    `interaction_count` cross-check against the summary CSV (computed
    from the raw, unfiltered row count) -- filtering only affects which
    validated rows contribute a feature to `.features`, never how many
    raw rows were expected or found.
    """

    summary_by_key: dict[tuple[str, int], dict] = {}
    #
    # Every summary row in file order; the key is None for a DD-369
    # poseless terminal row, which has no (identifier, pose) identity.
    #
    summary_entries: list[tuple[Optional[tuple[str, int]], dict]] = []

    for row_index, row in enumerate(summary_rows, start=1):
        for col in ("identifier", "pose", "status"):
            if col not in row:
                raise FingerprintDatasetError(
                    f"Summary row {row_index} is missing required column '{col}'."
                )
        identifier = row["identifier"]
        if _is_blank_pose(row["pose"]) and row["status"] in _POSELESS_TERMINAL_STATUSES:
            summary_entries.append((None, row))
            continue
        pose = _parse_pose(row["pose"], identifier)
        key = (identifier, pose)

        if key in summary_by_key:
            raise FingerprintDatasetError(
                f"Duplicate summary entry for identifier '{identifier}' pose {pose}."
            )

        summary_by_key[key] = row
        summary_entries.append((key, row))

    grouped: dict[tuple[str, int], list[dict]] = {}
    score_by_key: dict[tuple[str, int], tuple] = {}

    for row_index, row in enumerate(interaction_rows, start=1):
        for col in ("identifier", "pose"):
            if col not in row:
                raise FingerprintDatasetError(
                    f"Interaction row {row_index} is missing required column '{col}'."
                )
        identifier = row["identifier"]
        pose = _parse_pose(row["pose"], identifier)
        key = (identifier, pose)

        grouped.setdefault(key, []).append(row)

        score_tuple = (
            row.get("docking_engine") or None,
            row.get("score_name") or None,
            _parse_optional_float(row.get("score_value")),
            row.get("score_direction") or None,
            row.get("score_units") or None,
        )

        if key in score_by_key:
            if score_by_key[key] != score_tuple:
                raise FingerprintDatasetError(
                    f"Conflicting score provenance for identifier "
                    f"'{identifier}' pose {pose}: {score_by_key[key]!r} "
                    f"vs {score_tuple!r}."
                )
        else:
            score_by_key[key] = score_tuple

    # DD-421: identifiers whose representative pose was analysed; rows of
    # their other poses are DD-134 pose-level rows, not orphans.
    analysed = {
        key[0] for key, row in summary_by_key.items()
        if row["status"] in ("ok", "zero_interactions")
    }
    extra_pose_keys: list[tuple[str, int]] = []
    for key in grouped:
        if key not in summary_by_key:
            identifier, pose = key
            if identifier in analysed:
                extra_pose_keys.append(key)
                continue
            raise FingerprintDatasetError(
                f"Interaction rows exist for identifier '{identifier}' "
                f"pose {pose}, but no matching entry exists in the "
                "summary CSV."
            )

    fingerprints: list[InteractionFingerprint] = []
    failed_rows: list[dict] = []

    for key, summary_row in summary_entries:
        if key is None:
            # DD-369: never produced a pose, so no interaction row can
            # belong to it (an orphan row was already refused above).
            if summary_row["status"] != "failed":
                _refuse_terminal_score(summary_row, summary_row["identifier"], None)
            failed_rows.append(summary_row)
            continue

        identifier, pose = key
        status = summary_row["status"]
        rows = grouped.get(key, [])

        if status == "ok":
            declared_count = _parse_int(
                summary_row["interaction_count"], identifier, pose, "interaction_count"
            )

            if not rows:
                raise FingerprintDatasetError(
                    f"Summary says 'ok' for identifier '{identifier}' pose "
                    f"{pose} (interaction_count={declared_count}) but no "
                    "interaction rows exist."
                )

            if len(rows) != declared_count:
                raise FingerprintDatasetError(
                    f"Summary declares interaction_count={declared_count} "
                    f"for identifier '{identifier}' pose {pose}, but "
                    f"{len(rows)} interaction row(s) actually exist."
                )

            features, geometry_measurements = _row_features(
                rows, identifier, pose, feature_policy,
            )

            chemistry_basis, ligand_source = _consistent_row_provenance(
                rows, identifier, pose,
            )

            docking_engine, score_name, score_value, score_direction, score_units = (
                score_by_key.get(key, (None, None, None, None, None))
            )
            # M5 cross-validation: where the modern summary carries score
            # provenance AND interaction rows exist, the two artifacts must
            # AGREE -- the summary is rebuilt from the same representative
            # DockingScore the interaction rows already carry, so any
            # disagreement is dataset corruption (hand-edit, merge of two
            # runs, stale resume), never a legitimate state to resolve by
            # silently preferring one side. The rank layer's legacy
            # fallback therefore stays reserved for summaries that
            # genuinely predate the M5 columns (all five absent), which is
            # exactly the case this check cannot fire for.
            if rows:
                summary_key = _validated_summary_score(summary_row, identifier, pose)
                # DD-240: the summary key must be either wholly absent
                # (legacy -- the documented fallback) or wholly populated on
                # engine/name/value/direction, with units optional. A key
                # that is neither is malformed writer output, and it must be
                # refused EVEN WHEN the interaction rows carry the same
                # half-filled key: agreeing on a half-populated score is
                # still a half-populated score. The conflict check below
                # cannot see this case at all -- two identical partial keys
                # compare equal, so no disagreement ever appears. This
                # mirrors the check the `zero_interactions` branch already
                # makes (see below), which is why that branch was safe and
                # this one was not.
                present = [v is not None for v in summary_key]
                if any(present) and not all(present[:4]):
                    raise FingerprintDatasetError(
                        f"Partial docking-score provenance in the summary for "
                        f"identifier '{identifier}' pose {pose}: {summary_key!r}. "
                        "Engine, score name, value and direction must be written "
                        "together (units are optional) -- refusing to rank a "
                        "half-populated score, even when the interaction rows "
                        "agree with it."
                    )
                if summary_key != (None, None, None, None, None) and summary_key != _provenance_key(
                    docking_engine, score_name, score_value, score_direction, score_units
                ):
                    raise FingerprintDatasetError(
                        f"Conflicting docking-score provenance between the "
                        f"summary and interaction artifacts for identifier "
                        f"'{identifier}' pose {pose}: summary "
                        f"{summary_key!r} vs interactions "
                        f"{(docking_engine, score_name, score_value, score_direction, score_units)!r}. "
                        "The persisted artifacts disagree about what was "
                        "ranked -- refusing to rank either value silently."
                    )
            fingerprints.append(InteractionFingerprint(
                identifier=identifier,
                pose=pose,
                score_value=score_value,
                features=frozenset(features),
                chemistry_basis=chemistry_basis,
                ligand_source=ligand_source,
                docking_engine=docking_engine,
                score_name=score_name,
                score_direction=score_direction,
                score_units=score_units,
                feature_policy_id=feature_policy.policy_id,
                feature_policy=feature_policy.policy_string,
                geometry=build_geometry_index(geometry_measurements),
            ))

        elif status == "zero_interactions":
            if rows:
                raise FingerprintDatasetError(
                    f"Summary says 'zero_interactions' for identifier "
                    f"'{identifier}' pose {pose}, but {len(rows)} "
                    "interaction row(s) exist."
                )

            # A populated score requires engine, name, value and direction.
            # Units are optional (e.g. GNINA CNNscore is dimensionless).
            summary_key = _validated_summary_score(summary_row, identifier, pose)
            present = [v is not None for v in summary_key]
            if any(present) and not all(present[:4]):
                raise FingerprintDatasetError(
                    f"Partial docking-score provenance in the summary for "
                    f"identifier '{identifier}' pose {pose}: {summary_key!r}. "
                    "Engine, score name, value and direction must be written "
                    "together (units are optional) -- refusing to rank a "
                    "half-populated score."
                )
            fingerprints.append(InteractionFingerprint(
                identifier=identifier,
                pose=pose,
                score_value=None,
                features=frozenset(),
                chemistry_basis=_chemistry_basis_or_legacy_default(summary_row),
                ligand_source=summary_row.get("ligand_source"),
                feature_policy_id=feature_policy.policy_id,
                feature_policy=feature_policy.policy_string,
            ))

        elif status == "failed":
            if rows:
                raise FingerprintDatasetError(
                    f"Summary says 'failed' for identifier '{identifier}' "
                    f"pose {pose}, but {len(rows)} interaction row(s) exist."
                )

            failed_rows.append(summary_row)

        elif status in ("gated", "filtered", "docked"):
            # Pre/post-analysis terminal states (DD-024 score gate, library
            # filters, dock-only stop point): no reconstruction or PLIP ran,
            # so no interaction rows can exist and the compound never enters
            # any fingerprint population -- exactly like "failed", not like
            # "zero_interactions" (which DID run PLIP and produced a real,
            # empty, rankable fingerprint). A modern summary carrying score
            # provenance on one of these rows would be a writer bug (these
            # paths write no DockingScore into the summary), so provenance
            # present here is refused loudly rather than silently ignored.
            if rows:
                raise FingerprintDatasetError(
                    f"Summary says {status!r} for identifier '{identifier}' "
                    f"pose {pose}, but {len(rows)} interaction row(s) exist."
                )
            _refuse_terminal_score(summary_row, identifier, pose)

            failed_rows.append(summary_row)

        else:
            raise FingerprintDatasetError(
                f"Unrecognized status {status!r} for identifier "
                f"'{identifier}' pose {pose}."
            )

    # DD-421: built (so validated) either way; returned only when asked for.
    extra_fingerprints = []
    for key in sorted(extra_pose_keys):
        identifier, pose = key
        rows = grouped[key]
        features, geometry_measurements = _row_features(rows, identifier, pose, feature_policy)
        chemistry_basis, ligand_source = _consistent_row_provenance(rows, identifier, pose)
        docking_engine, score_name, score_value, score_direction, score_units = score_by_key[key]
        extra_fingerprints.append(InteractionFingerprint(
            identifier=identifier,
            pose=pose,
            score_value=score_value,
            features=frozenset(features),
            chemistry_basis=chemistry_basis,
            ligand_source=ligand_source,
            docking_engine=docking_engine,
            score_name=score_name,
            score_direction=score_direction,
            score_units=score_units,
            feature_policy_id=feature_policy.policy_id,
            feature_policy=feature_policy.policy_string,
            geometry=build_geometry_index(geometry_measurements),
        ))
    if pose_level:
        fingerprints.extend(extra_fingerprints)
    elif extra_fingerprints:
        logger.info(
            "Using each compound's representative pose only: %d other analysed "
            "pose(s) of %d compound(s) are pose-level rows (interactions."
            "poses_per_compound > 1, DD-134) and are left out here.",
            len(extra_fingerprints), len({fp.identifier for fp in extra_fingerprints}),
        )

    return fingerprints, failed_rows


# ==========================================================
# Reference Selection
# ==========================================================


def find_reference(
    fingerprints: list[InteractionFingerprint],
    identifier: str,
    pose: int,
) -> InteractionFingerprint:
    """
    Select the reference fingerprint explicitly by identifier + pose
    -- never by row position, which isn't a stable or meaningful
    identity for this dataset.
    """

    for fp in fingerprints:
        if fp.identifier == identifier and fp.pose == pose:
            return fp

    raise FingerprintDatasetError(
        f"No valid fingerprint found for reference identifier "
        f"'{identifier}' pose {pose}. (It may not exist in the "
        "dataset, or may correspond to a failed compound, which "
        "never has a fingerprint.)"
    )


def validate_reference_not_policy_emptied(
    reference: InteractionFingerprint,
    reference_status: str,
) -> None:
    """
    Deliberately separate from `find_reference` (which stays
    identity-only: locate by (identifier, pose), nothing more) --
    this is the policy/status check the orchestration layer
    (`FingerprintEngine.run`, shared by standalone `fingerprint` and
    `screen`) calls AFTER reference selection, before any comparison/
    screening/retention-detail output is written.

    `reference_status` is the reference compound/pose's ORIGINAL
    interactions.summary.csv status ("ok" or "zero_interactions"),
    looked up independently by the caller -- this function has no
    knowledge of `ProcessingSummaryRecord` or how that status was
    obtained.

    Two cases:
      * reference.features is non-empty -> always fine, return.
      * reference.features is empty AND reference_status was
        "zero_interactions" -> a real, pre-existing data fact,
        unrelated to any feature policy -- proceed exactly as today's
        already-tested not-applicable retention semantics.
      * reference.features is empty AND reference_status was "ok"
        (it DID have real PLIP interactions before filtering) -> the
        active feature policy filtered the reference to nothing;
        every retention/comparison value in the output would be
        uniformly not-applicable, which is almost certainly not
        intended. Hard error, before any output is written.
    """

    if reference.features:
        return

    if reference_status == "zero_interactions":
        return

    raise FingerprintDatasetError(
        f"Reference identifier '{reference.identifier}' pose "
        f"{reference.pose} had real PLIP interactions (status 'ok') "
        f"but resolves to an EMPTY fingerprint under the active "
        f"feature policy '{reference.feature_policy}' -- every "
        "comparison/retention value in the output would be uniformly "
        "not-applicable. Choose a broader feature policy or a "
        "different reference."
    )


# ==========================================================
# Sparse CSV
# ==========================================================


def write_sparse_csv(fingerprints: list[InteractionFingerprint], path: Path) -> None:
    """
    One row per compound/pose. `features` is the sorted, ';'-joined
    canonical feature-key set -- deterministic regardless of the
    order fingerprints were built or discovered in.
    """

    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)

    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=SPARSE_FIELDNAMES)
        writer.writeheader()

        for fp in sorted(fingerprints, key=lambda f: f.key):
            writer.writerow({
                "identifier": fp.identifier,
                "pose": fp.pose,
                "docking_engine": fp.docking_engine,
                "score_name": fp.score_name,
                "score_value": fp.score_value,
                "score_direction": fp.score_direction,
                "score_units": fp.score_units,
                "feature_count": fp.feature_count,
                "features": FEATURE_DELIMITER.join(sorted(fp.features)),
                "chemistry_basis": fp.chemistry_basis,
                "ligand_source": fp.ligand_source,
                "feature_policy_id": fp.feature_policy_id,
                "feature_policy": fp.feature_policy,
            })


# ==========================================================
# Dense Binary Matrix CSV
# ==========================================================


@dataclass(frozen=True, slots=True)
class MatrixExportResult:
    """
    What `write_matrix_csv` actually did -- the vocabulary it used as
    columns, plus (fixed-schema mode only) which dataset-observed
    features fell outside the supplied schema. The frozen schema
    itself is never silently changed to accommodate them (see
    `write_matrix_csv`'s docstring) -- they are reported here instead,
    for the caller to log/record in a run manifest.
    """

    vocabulary: list[str]
    observed_outside_schema: list[str]


def write_matrix_csv(
    fingerprints: list[InteractionFingerprint],
    path: Path,
    schema: Optional[FeatureSchema] = None,
) -> MatrixExportResult:
    """
    Dense 0/1 matrix: one row per valid fingerprint (failed compounds
    excluded; valid zero-interaction compounds appear as an all-zero
    row), one column per feature in the vocabulary.

    `schema=None` (default, unchanged behavior): OBSERVED mode -- the
    vocabulary is the sorted union of every feature actually present
    across the fingerprints being exported. Column order is a pure
    function of the fingerprint *set*, not of file/dict/CSV row order.

    `schema` given: FIXED mode -- the vocabulary is exactly
    `schema.features`, regardless of what this dataset observes.
    A schema feature absent from every fingerprint here still gets its
    own explicit, zero-valued column (never omitted). A feature
    observed in this dataset but NOT in the schema is excluded from
    the matrix -- the frozen feature space is never silently widened
    to accommodate it -- and reported back via
    `MatrixExportResult.observed_outside_schema` so the caller can log
    and/or record it in a run manifest; this is not a hard error by
    default, since a validation/external dataset legitimately
    observing something the training-time schema never saw is a real,
    expected scenario for a fixed vocabulary, not a data-integrity bug.

    Streams rows as they're written rather than building the full N*M
    matrix as one in-memory structure; only the (already small, sparse)
    fingerprint list and the vocabulary list are held in memory.
    """

    if schema is not None:
        vocabulary = list(schema.features)
        vocabulary_set = schema.features
        observed = {feature for fp in fingerprints for feature in fp.features}
        observed_outside_schema = sorted(observed - set(vocabulary_set))
    else:
        vocabulary = sorted({feature for fp in fingerprints for feature in fp.features})
        observed_outside_schema = []

    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)

    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        #
        # Deliberately just `score_value` here, not the full 5-column
        # provenance set (docking_engine/score_name/score_direction/
        # score_units) -- matrix.csv stays the minimal, mostly-numeric
        # export it always was (see DD-011); the full provenance is
        # available in fingerprints.csv/comparison.csv/screening.csv/
        # retention_detail.csv for anyone who needs it.
        #
        writer.writerow(["identifier", "pose", "score_value", *vocabulary])

        for fp in sorted(fingerprints, key=lambda f: f.key):
            row = [fp.identifier, fp.pose, fp.score_value]
            row.extend(1 if feature in fp.features else 0 for feature in vocabulary)
            writer.writerow(row)

    return MatrixExportResult(vocabulary=vocabulary, observed_outside_schema=observed_outside_schema)


# ==========================================================
# Feature Schema CSV I/O
# ==========================================================


SCHEMA_FIELDNAMES = ("order_index", "feature_key")


def write_feature_schema_csv(schema: FeatureSchema, path: Path) -> None:
    """
    One row per canonical feature, in schema order -- human-readable,
    and directly reusable as `--feature-schema-input` on a later
    dataset (`read_feature_schema_csv` reads this same shape back).
    """

    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)

    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=SCHEMA_FIELDNAMES)
        writer.writeheader()
        for index, feature in enumerate(schema.features):
            writer.writerow({"order_index": index, "feature_key": feature})


def read_feature_schema_csv(path: Path) -> FeatureSchema:
    """
    Read a previously-written (or hand-authored) feature-schema CSV
    back into a `FeatureSchema`, mode='fixed'. Only the `feature_key`
    column's *set* of values is trusted -- canonical (sorted) order is
    always re-derived here, never taken on faith from `order_index` or
    row order, so `schema_id` depends only on which features are
    present, matching `FeatureSchema`'s own identity contract exactly
    regardless of how this file was produced.
    """

    path = _require_input_file(path, "Feature schema CSV")

    with path.open("r", newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle)
        if reader.fieldnames is not None:
            reader.fieldnames = [col.strip() for col in reader.fieldnames]
        if reader.fieldnames is None or "feature_key" not in reader.fieldnames:
            raise FingerprintDatasetError(
                f"Feature schema CSV '{path}' is missing required column "
                "'feature_key'."
            )

        features = [row["feature_key"].strip() for row in reader if row["feature_key"].strip()]

    if not features:
        raise FingerprintDatasetError(f"Feature schema CSV '{path}' has no feature rows.")

    if len(set(features)) != len(features):
        raise FingerprintDatasetError(
            f"Feature schema CSV '{path}' contains duplicate feature_key value(s)."
        )

    return FeatureSchema(features=tuple(sorted(features)), mode=FeatureSpaceMode.FIXED)


# ==========================================================
# Reference Comparison CSV
# ==========================================================


def write_comparison_csv(
    fingerprints: list[InteractionFingerprint],
    reference: InteractionFingerprint,
    path: Path,
) -> None:
    """Every valid fingerprint (including the reference itself, as a
    trivial Jaccard=1.0 sanity-check row) compared against one
    explicitly-selected reference."""

    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)

    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=COMPARISON_FIELDNAMES)
        writer.writeheader()

        for fp in sorted(fingerprints, key=lambda f: f.key):
            require_matching_chemistry_basis(fp, reference)
            require_matching_feature_policy(fp, reference)

            shared = fp.features & reference.features
            query_only = fp.features - reference.features
            reference_only = reference.features - fp.features
            union = fp.features | reference.features

            writer.writerow({
                "identifier": fp.identifier,
                "pose": fp.pose,
                "docking_engine": fp.docking_engine,
                "score_name": fp.score_name,
                "score_value": fp.score_value,
                "score_direction": fp.score_direction,
                "score_units": fp.score_units,
                "reference_identifier": reference.identifier,
                "reference_pose": reference.pose,
                "intersection_count": len(shared),
                "union_count": len(union),
                "query_feature_count": fp.feature_count,
                "reference_feature_count": reference.feature_count,
                "jaccard_similarity": jaccard_similarity(fp.features, reference.features),
                "shared_features": FEATURE_DELIMITER.join(sorted(shared)),
                "query_only_features": FEATURE_DELIMITER.join(sorted(query_only)),
                "reference_only_features": FEATURE_DELIMITER.join(sorted(reference_only)),
                "chemistry_basis": fp.chemistry_basis,
                "ligand_source": fp.ligand_source,
                "reference_chemistry_basis": reference.chemistry_basis,
                "reference_ligand_source": reference.ligand_source,
                "feature_policy_id": fp.feature_policy_id,
                "feature_policy": fp.feature_policy,
                "reference_feature_policy_id": reference.feature_policy_id,
                "reference_feature_policy": reference.feature_policy,
            })


# ==========================================================
# Optional Pairwise Similarity Matrix CSV
# ==========================================================


def _require_homogeneous_provenance(fingerprints: list[InteractionFingerprint]) -> None:
    """
    Closes a pre-existing provenance-safety gap: unlike
    `write_comparison_csv`/`compute_retention` (each anchored to one
    explicit reference, so a single query-vs-reference gate suffices),
    an all-vs-all pairwise matrix has no such anchor -- a single
    mismatched fingerprint anywhere in the set would silently corrupt
    every cell that touches it. Every fingerprint going into one
    pairwise matrix must therefore share the same chemistry_basis AND
    the same feature_policy_id, checked before any row is written.
    """

    if not fingerprints:
        return

    first = fingerprints[0]

    for fp in fingerprints[1:]:
        if fp.chemistry_basis != first.chemistry_basis:
            raise FingerprintDatasetError(
                "Cannot compute a pairwise matrix over fingerprints "
                "with different chemistry bases: identifier "
                f"'{first.identifier}' pose {first.pose} is "
                f"'{first.chemistry_basis}', identifier '{fp.identifier}' "
                f"pose {fp.pose} is '{fp.chemistry_basis}'."
            )

        if fp.feature_policy_id != first.feature_policy_id:
            raise FingerprintDatasetError(
                "Cannot compute a pairwise matrix over fingerprints "
                "built under different feature policies: identifier "
                f"'{first.identifier}' pose {first.pose} is "
                f"'{first.feature_policy}' ({first.feature_policy_id}), "
                f"identifier '{fp.identifier}' pose {fp.pose} is "
                f"'{fp.feature_policy}' ({fp.feature_policy_id})."
            )


def write_pairwise_csv(fingerprints: list[InteractionFingerprint], path: Path) -> None:
    """
    Symmetric all-vs-all Jaccard matrix. Explicit, opt-in operation
    only (see cli.py's `--pairwise`) -- O(n^2) time and output size,
    deliberately not run automatically for large libraries.

    Deterministic row/column order: sorted by (identifier, pose),
    labeled "{identifier}_pose{pose}". Diagonal is exactly 1.0.

    Requires the full fingerprint collection to be homogeneous for
    chemistry_basis and feature_policy before writing any row --
    see `_require_homogeneous_provenance`.
    """

    _require_homogeneous_provenance(fingerprints)

    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)

    ordered = sorted(fingerprints, key=lambda f: f.key)
    labels = [f"{fp.identifier}_pose{fp.pose}" for fp in ordered]

    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["identifier", *labels])

        for i, fp_i in enumerate(ordered):
            row = [labels[i]]
            for j, fp_j in enumerate(ordered):
                row.append(1.0 if i == j else jaccard_similarity(fp_i.features, fp_j.features))
            writer.writerow(row)
