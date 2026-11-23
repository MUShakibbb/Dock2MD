"""
chembl_curation.py

DD-161's activity-curation core: turns raw ChEMBL `/activity` records
for one target into a deterministic, evidence-preserving set of
retained molecules, ready for `write_batch_sdf` (docking-ready SDF)
plus a per-activity metadata CSV and a provenance record.

Scientific discipline (see docs/DESIGN_DECISIONS.md DD-161)
-------------------------------------------------------------
* Eligibility is evaluated PER ACTIVITY RECORD, never per molecule --
  a molecule with five IC50 measurements keeps all five as distinct
  evidence rows; it is never collapsed into one "active" label.
* A molecule is RETAINED iff it has at least one qualifying activity
  record. No aggregation (median/mean/best-of) is computed in v1 --
  assay contexts differ too much for that to be scientifically
  defensible without a stated, reviewed reconciliation rule, which is
  explicitly out of scope for this feature.
* `standard_relation` symbols are never treated as interchangeable:
  qualification compares a record's OWN reported relation against the
  configured threshold using that same relation operator (e.g. a
  record reported as "IC50 > 10000 nM" can never satisfy a "<=1000 nM"
  threshold, regardless of how the allowed-relation set is configured).
* `pchembl_value` is never recomputed -- ChEMBL's own value is used
  verbatim when present. Missing pChEMBL is never treated as zero;
  when a `pchembl.minimum` filter is configured, a record with no
  pChEMBL value fails that filter explicitly (reason
  "missing_pchembl"), distinct from one that has a value below the
  minimum (reason "pchembl_below_minimum").
* Unit normalization only ever covers ChEMBL's documented
  standardized concentration units (`SUPPORTED_UNITS` below). A
  record in an unsupported unit (e.g. a mass/volume unit needing
  molecular weight, such as 'ug.mL-1') is rejected with an explicit
  reason, never silently converted or dropped without a recorded
  cause.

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
import operator
from dataclasses import dataclass, field
from pathlib import Path
from typing import Optional, Sequence

from .chembl_config import SUPPORTED_UNITS, ChemblConfig
from .exceptions import ChemblError, LigandPreparationError
from .ligand_preparer import (
    LigandCandidate,
    LigandPreparer,
    PreparedLigand,
    validate_duplicate_integrity,
)

logger = logging.getLogger(__name__)

# DD-260: the salt opt-in as `chembl.yaml` spells it, quoted by
# `LigandPreparer`'s salt rejection so the advice is something
# `chembl retrieve` actually accepts.
CHEMBL_SALT_OPTION_HINT = "structure.allow_salts: true"
CHEMBL_UNDEFINED_STEREO_OPTION_HINT = "structure.undefined_stereo: warn"


# Multiplier to convert FROM this unit TO nanomolar (nM), the single
# canonical unit this module normalizes to. Limited to ChEMBL's
# documented standardized molar-concentration units -- mass/volume
# units (e.g. 'ug.mL-1') need a molecular weight to convert and are
# deliberately NOT included; a record reported in one of those is
# rejected with reason "unsupported_unit", never silently skipped.
# (`SUPPORTED_UNITS` itself lives in chembl_config, imported above, so the
# config loader can compare thresholds -- DD-288.)

#
# `activity.threshold` is an UPPER-BOUND cutoff (chembl_config.py's
# SUPPORTED_RELATIONS = {"<", "<=", "="} only -- ">"/">=" are rejected
# at config load time, never reaching here). "=" compares with `<=`,
# NOT literal equality -- a record reported as "IC50 = 800 nM" is an
# exact, trustworthy measurement, and the scientifically meaningful
# question against a "<=1000 nM" threshold is "is 800 <= 1000", never
# "does 800 exactly equal 1000" (which would be true for essentially
# no record and make 'threshold' meaningless for "=" evidence, the
# majority of real ChEMBL records). "<"/"<=" use their own symbol
# literally: a record's own reported upper bound is exactly what
# determines whether it can be said to satisfy (or definitely fail)
# the threshold -- see `evaluate_activity_record`'s docstring.
#
_RELATION_OPERATORS = {
    "<": operator.lt,
    "<=": operator.le,
    "=": operator.le,
}

# ChEMBL's own official pChEMBL rule (FAQ, "chembl-data-questions"):
# pchembl_value = -log10(molar value), computed by ChEMBL only for
# these standard_types, only when standard_relation == "=" and
# standard_units == "nM". Used here only to explain/annotate WHY a
# qualifying record may still carry pchembl_value=None -- this module
# never recomputes pChEMBL itself.
PCHEMBL_ELIGIBLE_TYPES = frozenset({"IC50", "XC50", "EC50", "AC50", "Ki", "Kd", "Potency", "ED50"})


def normalize_to_nm(value: float, unit: str) -> Optional[float]:
    """Convert `value` (in `unit`) to nanomolar. `None` if `unit` is unsupported."""

    multiplier = SUPPORTED_UNITS.get(unit)
    if multiplier is None:
        return None
    return value * multiplier


@dataclass
class ActivityEvaluation:
    qualifies: bool
    reason: str
    normalized_value_nm: Optional[float] = None


def evaluate_activity_record(
    record: dict, config: ChemblConfig, threshold_nm: float,
    assay_confidence_score: Optional[float] = None,
) -> ActivityEvaluation:
    """
    Evaluate ONE ChEMBL `/activity` record against `config`, in order,
    failing fast on the first unmet criterion (mirrors
    `workflow_config.py`'s "first problem found" discipline).

    `assay_confidence_score` (DD-162) is the record's own
    `assay_chembl_id`'s `confidence_score`, looked up by the caller
    from a separately-fetched `/assay` batch -- `/activity` records do
    not carry `confidence_score` themselves. `None` when
    `config.assay_confidence_score_min` is unset (no `/assay` fetch
    ever happens in that case) or when the assay lookup itself
    returned no score for this record's assay.

    Threshold comparison examples (threshold 1000 nM,
    `relation.allowed` includes the relation shown):
      "<=" 800 nM  -> qualifies (800 <= 1000)
      "<=" 1500 nM -> does not qualify (1500 <= 1000 is false)
      "<"  1000 nM -> qualifies (a true value strictly below 1000 is
                      itself <= 1000)
      "="  800 nM  -> qualifies (an exact measurement compared with
                      <=, never literal equality against 1000)
      ">"  10000 nM -> can never reach the threshold comparison at
                      all: `chembl_config.load_chembl_config` rejects
                      ">"/">=" in `relation.allowed` outright (a lower
                      bound can never establish "at or below the
                      threshold") -- such a record is refused earlier,
                      at "relation_not_allowed".
    """

    return _evaluate(
        record, config,
        relation_allowed=config.relation_allowed,
        threshold_satisfied=lambda relation, value_nm: _RELATION_OPERATORS[relation](
            value_nm, threshold_nm,
        ),
        apply_pchembl=True,
        assay_confidence_score=assay_confidence_score,
    )


def evaluate_inactive_record(
    record: dict, config: ChemblConfig, inactive_threshold_nm: float,
    assay_confidence_score: Optional[float] = None,
) -> ActivityEvaluation:
    """
    DD-288: does ONE `/activity` record establish that a compound is
    INACTIVE -- i.e. pass the same shared checks as an active, carry a
    relation in `inactivity.relation.allowed`, and have a value at or
    above the inactive threshold? ">" 10000 nM qualifies at a 10000 nM
    cutoff; ">" 5000 nM does not (it cannot show the value reached
    10000); "=" 50000 nM does. `activity.pchembl.minimum` is not
    applied: ChEMBL computes pChEMBL only for "=" records.
    """

    return _evaluate(
        record, config,
        relation_allowed=config.inactive_relation_allowed,
        threshold_satisfied=lambda relation, value_nm: value_nm >= inactive_threshold_nm,
        apply_pchembl=False,
        assay_confidence_score=assay_confidence_score,
    )


def measured_value_nm(
    record: dict, config: ChemblConfig, assay_confidence_score: Optional[float] = None,
) -> Optional[float]:
    """
    The record's normalised value when it passes every shared check
    (type, quality, assay type, value and units, assay confidence), else
    `None`. Relation and threshold are deliberately not consulted: this is
    how DD-288 finds a measurement that CONTRADICTS an inactive label.
    """

    evaluation = _evaluate(
        record, config,
        relation_allowed=None,
        threshold_satisfied=lambda relation, value_nm: True,
        apply_pchembl=False,
        assay_confidence_score=assay_confidence_score,
    )
    return evaluation.normalized_value_nm if evaluation.qualifies else None


def _evaluate(
    record: dict,
    config: ChemblConfig,
    *,
    relation_allowed,
    threshold_satisfied,
    apply_pchembl: bool,
    assay_confidence_score: Optional[float],
) -> ActivityEvaluation:
    """
    The one ordered, fail-fast check sequence behind the active and
    inactive predicates. The order and every reason string are the
    actives' original ones (DD-161/DD-162); `relation_allowed=None`
    skips the relation check.
    """

    standard_type = record.get("standard_type")
    if standard_type not in config.activity_types:
        return ActivityEvaluation(False, "type_not_requested")

    standard_relation = record.get("standard_relation")
    if relation_allowed is not None and standard_relation not in relation_allowed:
        return ActivityEvaluation(False, "relation_not_allowed")

    # DD-162 data-quality controls -- all opt-in, all `false`/absent
    # when 'activity.quality' is omitted from chembl.yaml, reproducing
    # DD-161's exact original behavior.
    if config.quality_exclude_invalid and record.get("data_validity_comment"):
        return ActivityEvaluation(False, "invalid_data_quality")

    if config.quality_exclude_potential_duplicates and record.get("potential_duplicate"):
        return ActivityEvaluation(False, "potential_duplicate")

    if config.quality_require_standard_flag and not record.get("standard_flag"):
        return ActivityEvaluation(False, "standard_flag_not_set")

    # DD-162 assay-type filter -- `assay_type` is already present on
    # the /activity record itself, no extra fetch needed.
    if config.assay_types is not None and record.get("assay_type") not in config.assay_types:
        return ActivityEvaluation(False, "assay_type_not_allowed")

    standard_value = record.get("standard_value")
    standard_units = record.get("standard_units")
    if standard_value is None or standard_units is None:
        return ActivityEvaluation(False, "missing_value_or_units")

    try:
        standard_value = float(standard_value)
    except (TypeError, ValueError):
        return ActivityEvaluation(False, "non_numeric_value")

    normalized_value = normalize_to_nm(standard_value, standard_units)
    if normalized_value is None:
        return ActivityEvaluation(False, f"unsupported_unit:{standard_units}")

    if not threshold_satisfied(standard_relation, normalized_value):
        return ActivityEvaluation(False, "threshold_not_satisfied", normalized_value)

    if config.assay_confidence_score_min is not None:
        # Missing is never treated as zero/passing -- same discipline
        # as the pChEMBL check just below.
        if assay_confidence_score is None:
            return ActivityEvaluation(False, "missing_assay_confidence", normalized_value)
        if assay_confidence_score < config.assay_confidence_score_min:
            return ActivityEvaluation(False, "assay_confidence_below_minimum", normalized_value)

    if apply_pchembl and config.pchembl_minimum is not None:
        pchembl_value = record.get("pchembl_value")
        if pchembl_value is None:
            return ActivityEvaluation(False, "missing_pchembl", normalized_value)
        try:
            pchembl_value = float(pchembl_value)
        except (TypeError, ValueError):
            return ActivityEvaluation(False, "missing_pchembl", normalized_value)
        if pchembl_value < config.pchembl_minimum:
            return ActivityEvaluation(False, "pchembl_below_minimum", normalized_value)

    return ActivityEvaluation(True, "qualifies", normalized_value)


def validate_target_identity(target_record: dict, config: ChemblConfig) -> None:
    """
    One-time check against the SINGLE explicit target this run
    queries (`target.organism`/`target.target_type` describe the
    TARGET record's own identity, invariant across every activity for
    it -- not a per-activity filter, and NOT the same thing as
    ChEMBL's separate ASSAY_ORGANISM field, which this function does
    not touch and DD-161 v1 does not filter on at all -- see
    docs/DESIGN_DECISIONS.md DD-161's gap-analysis amendment). Refuses
    loudly rather than silently retrieving data for a target that
    doesn't match the user's stated expectation, which is the concrete
    failure mode a wrong/stale `target_chembl_id` in `chembl.yaml`
    would otherwise produce silently.
    """

    if config.target_organism is not None:
        actual = target_record.get("organism")
        if actual is None or actual.strip().lower() != config.target_organism.strip().lower():
            raise ChemblError(
                f"Target '{config.target_chembl_id}' has organism "
                f"{actual!r}, not the configured 'target.organism' "
                f"{config.target_organism!r} -- refusing to retrieve "
                "activity data for a target that does not match."
            )

    if config.target_type is not None:
        actual = target_record.get("target_type")
        if actual is None or actual.strip().upper() != config.target_type.strip().upper():
            raise ChemblError(
                f"Target '{config.target_chembl_id}' has target_type "
                f"{actual!r}, not the configured 'target.target_type' "
                f"{config.target_type!r} -- refusing to retrieve "
                "activity data for a target that does not match."
            )


# ==========================================================
# Funnel counts + curated result
# ==========================================================


@dataclass
class ChemblFunnelCounts:
    """
    DD-161's own funnel, same discipline as `run_manifest.FunnelCounts`:
    every count is a distinct, named stage, never summed/inferred from
    another, and no molecule can be simultaneously "retained" and
    "excluded" -- those are the two disjoint outcomes for a considered
    molecule, and each has its own, separately-named reason dict (an
    earlier revision conflated a structure-PREPARATION failure with
    whole-molecule exclusion under one ambiguous "rejected" dict, which
    let a molecule appear in both a "retained" count and a "rejected"
    reason simultaneously -- fixed after review).

    `activities_rejected_by_reason`: per-ACTIVITY-RECORD rejections
    (one activity can be rejected while its molecule is still retained
    via a different qualifying record for it).

    `molecules_excluded_by_reason`: a considered molecule (>=1
    qualifying activity) that does NOT appear in the dataset in ANY
    form at all -- currently only "no_structure"
    (`structure.require_structure: true` with no ChEMBL structure).
    `molecules_considered == molecules_retained + sum(molecules_excluded_by_reason.values())`.

    `molecules_missing_sdf_by_reason`: a RETAINED molecule (present in
    the metadata CSV) that nonetheless has no SDF entry -- either
    "no_structure_metadata_only" (`require_structure: false`, no
    ChEMBL structure at all -- never attempted) or
    "structure_preparation_failed" (a real structure existed but
    RDKit sanitization/3D embedding failed, e.g. a rejected salt).
    `molecules_with_sdf == molecules_retained - sum(molecules_missing_sdf_by_reason.values())`.
    """

    activities_retrieved: int = 0
    activities_qualifying: int = 0
    activities_rejected_by_reason: dict[str, int] = field(default_factory=dict)
    molecules_considered: int = 0
    molecules_retained: int = 0
    molecules_excluded_by_reason: dict[str, int] = field(default_factory=dict)
    molecules_with_sdf: int = 0
    molecules_missing_sdf_by_reason: dict[str, int] = field(default_factory=dict)
    # DD-286: how many of the "structure_preparation_failed" molecules
    # were DD-045 salt refusals -- a SUBSET of that reason, not a new
    # disjoint outcome, so the `molecules_with_sdf` identity above is
    # unchanged. Split out because it is the one preparation failure the
    # user can undo (`structure.allow_salts: true`).
    molecules_salt_rejected: int = 0
    # DD-500: subset of "structure_preparation_failed" refused under
    # `structure.undefined_stereo: refuse` (reversible via `warn`).
    molecules_undefined_stereo_rejected: int = 0

    def record_activity_rejection(self, reason: str) -> None:
        self.activities_rejected_by_reason[reason] = (
            self.activities_rejected_by_reason.get(reason, 0) + 1
        )

    def record_molecule_exclusion(self, reason: str) -> None:
        self.molecules_excluded_by_reason[reason] = (
            self.molecules_excluded_by_reason.get(reason, 0) + 1
        )

    def record_molecule_missing_sdf(self, reason: str) -> None:
        self.molecules_missing_sdf_by_reason[reason] = (
            self.molecules_missing_sdf_by_reason.get(reason, 0) + 1
        )


def _reason_counts(counts: dict[str, int]) -> str:
    return ", ".join(f"{reason}={n}" for reason, n in sorted(counts.items()))


def format_funnel_summary(
    funnel: ChemblFunnelCounts,
    allow_salts: bool,
    *,
    undefined_stereo: str = "warn",
) -> list[str]:
    """
    The aggregate view of one retrieval (DD-286): what entered, what was
    lost at each stage, and why -- so a silent drop (28% of a
    CHEMBL220 active set was multi-fragment salts) is visible without
    reading one warning per molecule.
    """

    lines = [
        f"  summary: {funnel.activities_retrieved} activities -> "
        f"{funnel.activities_qualifying} qualifying -> "
        f"{funnel.molecules_retained} molecules retained -> "
        f"{funnel.molecules_with_sdf} with 3D SDF",
    ]
    if funnel.activities_rejected_by_reason:
        lines.append(
            "  activity rejections: "
            + _reason_counts(funnel.activities_rejected_by_reason)
        )
    if funnel.molecules_excluded_by_reason:
        lines.append(
            "  molecules excluded: "
            + _reason_counts(funnel.molecules_excluded_by_reason)
        )
    if funnel.molecules_missing_sdf_by_reason:
        detail = _reason_counts(funnel.molecules_missing_sdf_by_reason)
        sub_reasons: list[str] = []
        if funnel.molecules_salt_rejected:
            sub_reasons.append(f"salts: {funnel.molecules_salt_rejected}")
        if funnel.molecules_undefined_stereo_rejected:
            sub_reasons.append(
                f"undefined stereo: {funnel.molecules_undefined_stereo_rejected}"
            )
        if sub_reasons:
            detail += f" (of which {'; '.join(sub_reasons)})"
        lines.append("  molecules without SDF: " + detail)
    if funnel.molecules_salt_rejected and not allow_salts:
        lines.append(
            f"  WARNING: {funnel.molecules_salt_rejected} retained molecule(s) "
            "are salts rejected by DD-045 and have no SDF entry -- set "
            f"{CHEMBL_SALT_OPTION_HINT} to keep their largest fragment."
        )
    if funnel.molecules_undefined_stereo_rejected and undefined_stereo == "refuse":
        lines.append(
            f"  WARNING: {funnel.molecules_undefined_stereo_rejected} retained molecule(s) "
            "have unspecified stereochemistry refused by DD-500 and have no SDF entry -- set "
            f"{CHEMBL_UNDEFINED_STEREO_OPTION_HINT} to embed an arbitrary isomer with a warning."
        )
    return lines


@dataclass
class ActivityMetadataRow:
    """One qualifying ChEMBL activity record, preserved verbatim as evidence."""

    molecule_chembl_id: str
    parent_molecule_chembl_id: Optional[str]
    canonical_smiles: Optional[str]
    activity_id: Optional[int]
    activity_type: Optional[str]
    activity_relation: Optional[str]
    activity_value: Optional[float]
    activity_units: Optional[str]
    normalized_activity_value: Optional[float]
    normalized_activity_units: str
    pchembl_value: Optional[float]
    assay_chembl_id: Optional[str]
    assay_description: Optional[str]
    target_chembl_id: Optional[str]
    target_name: Optional[str]
    target_organism: Optional[str]
    document_chembl_id: Optional[str]
    duplicate_structure: bool = False

    METADATA_FIELDS = (
        "molecule_chembl_id", "parent_molecule_chembl_id", "canonical_smiles",
        "activity_id", "activity_type", "activity_relation", "activity_value",
        "activity_units", "normalized_activity_value", "normalized_activity_units",
        "pchembl_value", "assay_chembl_id", "assay_description", "target_chembl_id",
        "target_name", "target_organism", "document_chembl_id", "duplicate_structure",
    )

    def as_row(self) -> dict:
        return {name: getattr(self, name) for name in self.METADATA_FIELDS}


@dataclass
class ChemblCurationResult:
    metadata_rows: list[ActivityMetadataRow]
    prepared_ligands: list[tuple[str, PreparedLigand]]  # (candidate_index_key, ligand)
    funnel: ChemblFunnelCounts
    target_record: dict
    # DD-288: on the INACTIVES result, molecules that are inactive-qualifying
    # but also active (see `inactivity.discordant`).
    discordant: list[dict] = field(default_factory=list)


def curate_activities(
    activities: Sequence[dict],
    target_record: dict,
    config: ChemblConfig,
    molecule_structures: dict[str, Optional[str]],
    assay_confidence_scores: Optional[dict[str, Optional[float]]] = None,
    exclude_molecule_ids: frozenset = frozenset(),
) -> ChemblCurationResult:
    """
    `exclude_molecule_ids` (DD-288, `inactivity.discordant:
    exclude_from_both`): molecules whose otherwise-qualifying records are
    rejected as "discordant_excluded". Empty (the default) changes nothing.

    Evaluate every activity record, group qualifying records by
    molecule, then run each RETAINED molecule's canonical SMILES
    through the existing, unmodified `LigandPreparer`/
    `validate_duplicate_integrity` pipeline -- never a second,
    parallel chemistry implementation (DD-161 §"structure handling").

    `molecule_structures` maps `molecule_chembl_id` -> canonical
    SMILES (or `None` if ChEMBL has no usable structure for it) --
    ChEMBL's `/activity` endpoint does not itself carry structure
    fields (confirmed against its schema), so the caller fetches these
    separately via `ChemblClient.fetch_molecules` and passes them in
    here. Keeping this function network-free is deliberate: every unit
    test in DD-161's suite exercises this exact function with
    hand-built fixtures, no HTTP mocking required.

    `assay_confidence_scores` (DD-162) maps `assay_chembl_id` ->
    `confidence_score` (or `None` if `/assay` had no score for it),
    fetched separately via `ChemblClient.fetch_assays` -- only
    populated by the caller when `config.assay_confidence_score_min`
    is set. `None` (the default) is equivalent to an empty mapping:
    every record's assay confidence check then sees "no score",
    which only matters if the `assay.confidence_score_min` filter is
    itself configured.
    """

    threshold_nm = normalize_to_nm(config.threshold_value, config.threshold_unit)
    if threshold_nm is None:
        raise ChemblError(
            f"'activity.threshold.unit' {config.threshold_unit!r} is not a "
            f"supported unit ({sorted(SUPPORTED_UNITS)})."
        )

    assay_confidence_scores = assay_confidence_scores or {}
    funnel = ChemblFunnelCounts()
    qualifying_by_molecule: dict[str, list[dict]] = {}

    for record in activities:
        funnel.activities_retrieved += 1
        assay_confidence = assay_confidence_scores.get(record.get("assay_chembl_id"))
        evaluation = evaluate_activity_record(record, config, threshold_nm, assay_confidence)
        if not evaluation.qualifies:
            funnel.record_activity_rejection(evaluation.reason)
            continue
        molecule_id = record.get("molecule_chembl_id")
        if molecule_id in exclude_molecule_ids:
            funnel.record_activity_rejection("discordant_excluded")
            continue
        funnel.activities_qualifying += 1
        if molecule_id is None:
            funnel.record_activity_rejection("missing_molecule_chembl_id")
            continue
        qualifying_by_molecule.setdefault(molecule_id, []).append(record)

    funnel.molecules_considered = len(qualifying_by_molecule)

    return _assemble_result(
        qualifying_by_molecule, funnel, target_record, config, molecule_structures,
        config.output_formats,
    )


def _assemble_result(
    qualifying_by_molecule: dict[str, list[dict]],
    funnel: ChemblFunnelCounts,
    target_record: dict,
    config: ChemblConfig,
    molecule_structures: dict[str, Optional[str]],
    output_formats: Sequence[str],
) -> ChemblCurationResult:
    """
    Everything after classification, shared by the actives and the
    DD-288 inactives: structure candidates, the duplicate-integrity
    pre-pass, metadata rows, and (when an SDF is requested) 3D
    preparation. `funnel.molecules_considered` and any classification-
    stage exclusions are already recorded by the caller.
    """

    candidates: list[LigandCandidate] = []
    molecule_ids_with_structure: list[str] = []

    for molecule_id, canonical_smiles in molecule_structures.items():
        if molecule_id not in qualifying_by_molecule or not canonical_smiles:
            continue
        candidates.append(LigandCandidate(
            #
            # `id_source` reuses `LigandCandidate`'s existing three-
            # value vocabulary ("user_supplied" | "synthetic_row_index"
            # | "filename_stem") rather than adding a fourth
            # ChEMBL-specific value: none of the three describe an
            # externally-authoritative database identifier precisely,
            # but "user_supplied" is the closest honest match -- like a
            # user-supplied table column, `molecule_chembl_id` is an
            # EXTERNALLY-GIVEN identity, never something Dock2MD
            # synthesized from a row index or filename (the other two
            # values' actual meaning). Reviewed deliberately: extending
            # the shared vocabulary would touch `ligand_preparer.py`'s
            # provenance schema for every existing caller, which is out
            # of DD-161's scope for a cosmetic distinction that changes
            # no behavior.
            #
            identifier=molecule_id,
            id_source="user_supplied",
            original_format="smiles",
            smiles=canonical_smiles,
        ))
        molecule_ids_with_structure.append(molecule_id)

    # Dedup pre-pass (DD-045's existing whole-library duplicate-
    # integrity check) -- reused unmodified, never a second dedup
    # implementation. A flagged duplicate is NOT excluded here (same
    # policy as the docking pipeline): it is retained and flagged in
    # the metadata, since two ChEMBL molecule IDs resolving to the
    # same structure is real, useful provenance, not an error.
    duplicate_flags = validate_duplicate_integrity(candidates) if candidates else {}
    duplicate_structure_by_molecule = {
        molecule_ids_with_structure[index]: dup_structure
        for index, (_dup_id, dup_structure) in duplicate_flags.items()
    }

    metadata_rows: list[ActivityMetadataRow] = []
    for molecule_id, records in qualifying_by_molecule.items():
        canonical_smiles = molecule_structures.get(molecule_id)

        if config.require_structure and not canonical_smiles:
            funnel.record_molecule_exclusion("no_structure")
            continue

        if not canonical_smiles:
            # require_structure is false here (the branch above already
            # excluded the true-only case) -- retained as a metadata-
            # only row; no SDF attempt is ever made for it (no smiles
            # to build a LigandCandidate from at all).
            funnel.record_molecule_missing_sdf("no_structure_metadata_only")

        duplicate_structure = duplicate_structure_by_molecule.get(molecule_id, False)

        for record in records:
            normalized_value = normalize_to_nm(
                _safe_float(record.get("standard_value")), record.get("standard_units"),
            ) if record.get("standard_value") is not None and record.get("standard_units") else None

            metadata_rows.append(ActivityMetadataRow(
                molecule_chembl_id=molecule_id,
                parent_molecule_chembl_id=record.get("parent_molecule_chembl_id"),
                canonical_smiles=canonical_smiles,
                activity_id=record.get("activity_id"),
                activity_type=record.get("standard_type"),
                activity_relation=record.get("standard_relation"),
                activity_value=_safe_float(record.get("standard_value")),
                activity_units=record.get("standard_units"),
                normalized_activity_value=normalized_value,
                normalized_activity_units="nM",
                pchembl_value=_safe_float(record.get("pchembl_value")),
                assay_chembl_id=record.get("assay_chembl_id"),
                assay_description=record.get("assay_description"),
                target_chembl_id=record.get("target_chembl_id"),
                target_name=target_record.get("pref_name"),
                target_organism=record.get("target_organism"),
                document_chembl_id=record.get("document_chembl_id"),
                duplicate_structure=duplicate_structure,
            ))

    # "Retained" = present in the final dataset in ANY output (the
    # metadata CSV, at minimum) -- distinct from "has a prepared 3D
    # SDF entry", which a molecule can lack (embedding failure) while
    # still being a legitimate metadata-only dataset member.
    funnel.molecules_retained = len({row.molecule_chembl_id for row in metadata_rows})

    prepared: list[tuple[str, PreparedLigand]] = []
    if "sdf" not in output_formats:
        # DD-287: no SDF was asked for, so RDKit standardisation and 3D
        # embedding of every retained molecule would be minutes of CPU
        # and disk for nothing. The dedup pre-pass above still ran: the
        # CSV's `duplicate_structure` column depends on it.
        if candidates:
            funnel.molecules_missing_sdf_by_reason["sdf_not_requested"] = len(candidates)
    else:
        preparer = LigandPreparer(
            allow_salts=config.allow_salts,
            salt_option_hint=CHEMBL_SALT_OPTION_HINT,
            undefined_stereo=config.undefined_stereo,
            undefined_stereo_option_hint=CHEMBL_UNDEFINED_STEREO_OPTION_HINT,
        )
        for candidate in candidates:
            try:
                ligand = preparer.prepare(candidate)
            except LigandPreparationError as exc:
                funnel.record_molecule_missing_sdf("structure_preparation_failed")
                if exc.salt_rejection:
                    funnel.molecules_salt_rejected += 1
                if exc.undefined_stereo_rejection:
                    funnel.molecules_undefined_stereo_rejected += 1
                logger.warning(
                    "ChEMBL molecule %s could not be prepared into a docking-"
                    "ready structure: %s", candidate.identifier, exc,
                )
                continue
            # `candidate.identifier` (the ChEMBL molecule ID) IS unique
            # here by construction -- one `LigandCandidate` per distinct
            # `molecule_chembl_id` -- so, unlike `write_batch_sdf`'s usual
            # caller (batched Meeko preparation over an arbitrary user
            # library), there is no disambiguation risk in using it
            # directly as the SDF `_Name` key.
            prepared.append((candidate.identifier, ligand))

    funnel.molecules_with_sdf = len(prepared)

    return ChemblCurationResult(
        metadata_rows=metadata_rows,
        prepared_ligands=prepared,
        funnel=funnel,
        target_record=target_record,
    )


def select_molecule_ids(
    activities: Sequence[dict],
    config: ChemblConfig,
    assay_confidence_scores: Optional[dict[str, Optional[float]]] = None,
    *,
    inactive: bool,
) -> set[str]:
    """
    Molecules with at least one qualifying (active or, with
    `inactive=True`, inactive-qualifying) record. Network-free: lets the
    caller fetch structures only for molecules that can end up in an
    output, rather than for every compound ever measured on the target.
    """

    scores = assay_confidence_scores or {}
    if inactive:
        threshold_nm = normalize_to_nm(config.inactive_threshold_value, config.inactive_threshold_unit)
        evaluate = evaluate_inactive_record
    else:
        threshold_nm = normalize_to_nm(config.threshold_value, config.threshold_unit)
        evaluate = evaluate_activity_record
    if threshold_nm is None:
        return set()
    return {
        record["molecule_chembl_id"]
        for record in activities
        if record.get("molecule_chembl_id")
        and evaluate(
            record, config, threshold_nm, scores.get(record.get("assay_chembl_id")),
        ).qualifies
    }


def qualifying_active_activity_ids(
    activities: Sequence[dict],
    config: ChemblConfig,
    assay_confidence_scores: Optional[dict[str, Optional[float]]] = None,
) -> dict[str, list]:
    """
    molecule -> ids of its qualifying ACTIVE activities (DD-288). Computed
    on its own, before either set is curated, so discordance can be
    decided first and the actives can honour `exclude_from_both`.
    """

    threshold_nm = normalize_to_nm(config.threshold_value, config.threshold_unit)
    if threshold_nm is None:
        return {}
    scores = assay_confidence_scores or {}
    by_molecule: dict[str, list] = {}
    for record in activities:
        molecule_id = record.get("molecule_chembl_id")
        if molecule_id and evaluate_activity_record(
            record, config, threshold_nm, scores.get(record.get("assay_chembl_id")),
        ).qualifies:
            by_molecule.setdefault(molecule_id, []).append(record.get("activity_id"))
    return by_molecule


def curate_inactives(
    activities: Sequence[dict],
    target_record: dict,
    config: ChemblConfig,
    molecule_structures: dict[str, Optional[str]],
    assay_confidence_scores: Optional[dict[str, Optional[float]]],
    active_activity_ids: dict[str, list],
) -> ChemblCurationResult:
    """
    DD-288: the measured-inactive set. `activities` is the UNFILTERED
    measurement list for the target (every relation), because deciding
    that a molecule is inactive needs to know it was never measured
    potent. For each molecule with an inactive-qualifying record:

    * also labelled active in `actives` -> DISCORDANT: excluded from the
      inactives only (the actives are never touched) and listed in
      `result.discordant`;
    * else contradicted by a measurement establishing a value below the
      inactive threshold -> excluded, `inconsistent_measurements`;
    * else -> inactive.

    Invariant: `molecules_considered == molecules_retained +
    sum(molecules_excluded_by_reason.values())`.
    """

    inactive_threshold_nm = normalize_to_nm(
        config.inactive_threshold_value, config.inactive_threshold_unit,
    )
    if inactive_threshold_nm is None:
        raise ChemblError(
            f"'inactivity.threshold.unit' {config.inactive_threshold_unit!r} is not a "
            f"supported unit ({sorted(SUPPORTED_UNITS)})."
        )

    scores = assay_confidence_scores or {}
    funnel = ChemblFunnelCounts()
    qualifying_by_molecule: dict[str, list[dict]] = {}
    contradicted: set[str] = set()

    for record in activities:
        funnel.activities_retrieved += 1
        confidence = scores.get(record.get("assay_chembl_id"))
        molecule_id = record.get("molecule_chembl_id")

        # A measurement that establishes a value BELOW the inactive
        # threshold contradicts an inactive label ("<" at the cutoff
        # itself already does: the value is strictly less than it).
        relation = record.get("standard_relation")
        if molecule_id and relation in ("=", "<", "<="):
            value_nm = measured_value_nm(record, config, confidence)
            if value_nm is not None and (
                value_nm <= inactive_threshold_nm if relation == "<"
                else value_nm < inactive_threshold_nm
            ):
                contradicted.add(molecule_id)

        evaluation = evaluate_inactive_record(record, config, inactive_threshold_nm, confidence)
        if not evaluation.qualifies:
            funnel.record_activity_rejection(evaluation.reason)
            continue
        funnel.activities_qualifying += 1
        if molecule_id is None:
            funnel.record_activity_rejection("missing_molecule_chembl_id")
            continue
        qualifying_by_molecule.setdefault(molecule_id, []).append(record)

    funnel.molecules_considered = len(qualifying_by_molecule)

    retained: dict[str, list[dict]] = {}
    discordant: list[dict] = []
    for molecule_id, records in qualifying_by_molecule.items():
        active_ids = active_activity_ids.get(molecule_id)
        if active_ids is not None:
            funnel.record_molecule_exclusion("discordant")
            discordant.append({
                "molecule_chembl_id": molecule_id,
                "active_activity_ids": ";".join(str(i) for i in active_ids),
                "inactive_activity_ids": ";".join(str(r.get("activity_id")) for r in records),
            })
        elif molecule_id in contradicted:
            funnel.record_molecule_exclusion("inconsistent_measurements")
        else:
            retained[molecule_id] = records

    # F-27: the inactive set may take its own formats (CSV-only skips 3D prep).
    result = _assemble_result(
        retained, funnel, target_record, config, molecule_structures,
        config.effective_inactive_output_formats,
    )
    result.discordant = discordant
    return result


DISCORDANT_FIELDS = ("molecule_chembl_id", "active_activity_ids", "inactive_activity_ids")


def write_discordant_csv(rows: Sequence[dict], path: Path) -> Path:
    """
    Molecules that are both active and inactive-qualifying (DD-288),
    sorted by molecule ID so a re-run against the same release is
    byte-identical.
    """

    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=DISCORDANT_FIELDS)
        writer.writeheader()
        for row in sorted(rows, key=lambda r: r["molecule_chembl_id"]):
            writer.writerow(row)
    return path


def write_metadata_csv(rows: Sequence[ActivityMetadataRow], path: Path) -> Path:
    """
    Writes every qualifying activity as one CSV row -- deterministic
    order (`molecule_chembl_id`, then `activity_id`), so re-running
    the same query against the same ChEMBL release produces a
    byte-identical file (DD-161's own "deterministic output"
    requirement). One row per qualifying ACTIVITY, never collapsed to
    one row per molecule -- a molecule with several qualifying
    measurements keeps all of them.
    """

    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    ordered = sorted(
        rows,
        key=lambda row: (row.molecule_chembl_id, row.activity_id if row.activity_id is not None else -1),
    )
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=ActivityMetadataRow.METADATA_FIELDS)
        writer.writeheader()
        for row in ordered:
            writer.writerow(row.as_row())
    return path


def _safe_float(value) -> Optional[float]:
    if value is None:
        return None
    try:
        return float(value)
    except (TypeError, ValueError):
        return None
