"""
chembl_config.py

Strict `chembl.yaml` parsing/validation for DD-161's `dock2md chembl
retrieve`. Deliberately its own small file, not a merge into
`workflow_config.py` -- `chembl.yaml` governs DATA ACQUISITION and
BIOACTIVITY CURATION (which ChEMBL compounds enter a dataset at all),
a decision made entirely before `filtering.yaml`'s chemical-property/
ADMET filtering or `workflow_standard.yaml`'s docking/ranking ever
run. Mirrors `workflow_config.py`'s hand-rolled validation idiom
(`_require_mapping`/`_reject_unknown`/strict-typed leaf helpers) --
this project has no schema-validation dependency (pydantic/jsonschema
for workflow YAMLs), and DD-161 does not introduce one for a single
small config file.

Design discipline (same as workflow_config.py)
-----------------------------------------------
* Unknown YAML keys are a hard error.
* No leaf value is silently defaulted from absence -- every field
  either has an explicit, documented always-true default (only
  `output.directory`, a filesystem convenience with no scientific
  content) or is required.
* `activity.relation.allowed` has no default of `["="]` or similar --
  a user must state which relation symbols they consider evidence,
  per the spec's "never silently equivalent" requirement.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Optional

from .template_placeholders import reject_placeholders


class ChemblConfigError(Exception):
    """A strict `chembl.yaml` parse/validation error (raised, never tolerated)."""


# `activity.threshold` is defined as an UPPER-BOUND potency/activity
# cutoff (DD-161 v1, tightened after review: an earlier revision let
# ">"/">=" reach the threshold comparison, which could classify a
# weak/inactive record such as "IC50 > 10000 nM" as qualifying purely
# because 10000 > threshold -- backwards for an "active <= threshold"
# dataset, and the SAME config concept ('threshold') could silently
# mean opposite things depending on which relations were also
# allowed). Only relations that can actually ESTABLISH "the true value
# is at or below the threshold" are accepted: an exact measurement
# ("="), or an upper bound narrow enough to guarantee it ("<"/"<=").
# ">"/">=" describe a LOWER bound and are rejected outright at config
# load time, not merely left unreachable by convention -- a lower-
# bound threshold model (e.g. for deliberately building an inactive/
# negative-control set) is a genuinely different, separate scientific
# concept and would need its own explicit schema field, not an
# inferred alternate reading of the same `threshold`/`relation.allowed`
# pair. ChEMBL's own documented relation vocabulary is broader still
# (e.g. "~", "<<", ">>") -- also rejected here as unsupported, since
# none of them can establish an upper bound either.
SUPPORTED_RELATIONS = frozenset({"<", "<=", "="})

# Rejected explicitly (not merely absent from SUPPORTED_RELATIONS) so
# the error message can explain WHY, rather than a bare "unsupported
# symbol" that looks like a typo report.
_LOWER_BOUND_RELATIONS = frozenset({">", ">="})

# DD-288: the relations that can establish INACTIVITY -- the mirror of
# SUPPORTED_RELATIONS. A record known only to be above a value (">", ">=")
# or measured exactly ("=") can show a compound sits at or above the
# inactive cutoff; "<"/"<=" are upper bounds and never can.
SUPPORTED_INACTIVE_RELATIONS = frozenset({">", ">=", "="})

# Multiplier to convert FROM this unit TO nanomolar (nM), the single
# canonical unit chembl_curation normalises to. Lives here (re-exported by
# chembl_curation) so the config loader can compare the active and
# inactive thresholds without importing the curation module.
SUPPORTED_UNITS: dict[str, float] = {
    "pM": 1e-3,
    "nM": 1.0,
    "uM": 1e3,
    "mM": 1e6,
    "M": 1e9,
}

_TOP_LEVEL_KEYS = {
    "meta", "source", "target", "activity", "quality", "assay", "inactivity", "structure", "output",
}
_META_KEYS = {"version"}
_SOURCE_KEYS = {"database"}
#
# `organism`/`target_type` describe the TARGET record itself
# (ChEMBL's `/target` resource fields) -- confirmed against the target
# schema, and deliberately placed under `target:`, not a separate
# `assay:` section. ChEMBL distinguishes TARGET_ORGANISM from
# ASSAY_ORGANISM as genuinely different fields (a recombinant human
# protein expressed in non-human cells can have
# target organism=Homo sapiens, assay organism=Mus musculus) -- an
# earlier revision of this file exposed these two fields as
# `assay.organism`/`assay.target_type` while validating them against
# the TARGET record, which was a real naming/semantics bug (caught in
# review), not merely a cosmetic one. DD-161 v1 does not implement
# per-activity assay-level organism/type filtering at all (see
# docs/DESIGN_DECISIONS.md DD-161's gap-analysis amendment) -- these
# fields exist ONLY to confirm the single explicit target's own
# identity before any retrieval, so `target:` is the only place they
# can honestly live.
#
_TARGET_KEYS = {"chembl_id", "organism", "target_type"}
# DD-164: 'enabled' is accepted for visual/template consistency with
# every other major section, but 'activity' cannot actually be turned
# off (a `chembl retrieve` run always needs its own evidence criteria)
# -- `enabled: false` is a hard config error, never a silent no-op.
# 'quality' is still accepted here (deprecated, nested spelling -- see
# _QUALITY_KEYS/the top-level 'quality:' section below) for DD-162
# configs written before this DD promoted it to its own section.
_ACTIVITY_KEYS = {"enabled", "types", "relation", "threshold", "pchembl", "quality"}
_RELATION_KEYS = {"allowed"}
_THRESHOLD_KEYS = {"value", "unit"}
_PCHEMBL_KEYS = {"minimum"}
# DD-162 (promoted to its own top-level 'quality:' section by DD-164;
# 'activity.quality' keeps working as a deprecated alias -- exactly one
# of the two may be present in a given document). Fields ChEMBL already
# returns on every /activity record but DD-161 discarded during
# curation. 'enabled' (DD-164) is an explicit whole-section on/off
# switch; the three filters below default to `false` (no filtering)
# either when 'quality' is omitted entirely, or when present with
# `enabled: false`.
_QUALITY_KEYS = {"enabled", "exclude_invalid", "exclude_potential_duplicates", "require_standard_flag"}
# DD-162: optional top-level block, distinct from DD-161's rejected
# `assay.organism`/`assay.target_type` naming (that collided with the
# per-target identity check -- see DD-161's amendment). 'types' filters
# on ChEMBL's own `assay_type` field (B/F/A/T/P/U), already present on
# every activity record -- no extra fetch. 'confidence_score_min'
# filters on `/assay`'s `confidence_score` field, which the activity
# record does NOT carry -- configuring this triggers one extra batched
# `/assay` fetch per retrieve run, skipped entirely when unset.
# 'enabled' (DD-164): an explicit `false` disables the whole section
# regardless of what 'types'/'confidence_score_min' still say, without
# requiring them to be deleted/commented out.
_ASSAY_KEYS = {"enabled", "types", "confidence_score_min"}
# DD-288: opt-in measured-inactive set. Its own section, not a relation
# symbol on `activity`: an inactive cutoff is a different scientific
# concept from the upper-bound potency cutoff.
_INACTIVITY_KEYS = {"enabled", "relation", "threshold", "discordant", "output"}
# F-27: `inactivity.output.format` -- the inactive set's own output formats.
# Optional; absent means "inherit `output.format`". Lets the actives keep an
# SDF (the docking library) while the inactives, usually wanted only as labels,
# take the CSV-only fast path (DD-287) instead of 3D-embedding thousands.
_INACTIVITY_OUTPUT_KEYS = {"format"}
# DD-288: what to do with a compound that has BOTH a qualifying active record
# and an inactive-qualifying one. Required (no default) when enabled: it is a
# scientific choice, and the two published practices differ.
DISCORDANT_MODES = frozenset({"exclude_from_inactives", "exclude_from_both"})
# DD-164: no 'enabled' here, deliberately -- 'require_structure' IS
# already the section's one meaningful on/off switch (true: exclude a
# structureless molecule outright; false: keep it metadata-only). A
# second 'structure.enabled' flag on top would be redundant, not a
# real second switch.
#
# DD-260: 'allow_salts' (default false) is the chembl.yaml spelling of
# `dock --allow-salts` -- DD-045's opt-in largest-fragment policy for a
# multi-fragment (salt) structure, which is otherwise rejected.
# DD-500: 'undefined_stereo' (default 'warn') mirrors `ligand_preparation.undefined_stereo`.
_STRUCTURE_KEYS = {"require_structure", "allow_salts", "undefined_stereo"}
_OUTPUT_KEYS = {"format", "directory"}

# `assay.types` values are passed through as raw ChEMBL `assay_type`
# filter values (documented vocabulary: B=Binding, F=Functional,
# A=ADMET, T=Toxicity, P=Physicochemical, U=Unassigned), same
# pass-through discipline as `target.target_type` -- not validated
# against a closed enum here.

_SUPPORTED_OUTPUT_FORMATS = frozenset({"sdf", "csv"})


@dataclass(frozen=True)
class ChemblConfig:
    """
    A fully validated `chembl.yaml`. `raw_document` is retained
    verbatim (not just its parsed fields) so the retrieval provenance
    record (DD-161) can snapshot exactly what was asked for, byte for
    byte, independent of anything this dataclass chose to normalize.
    """

    target_chembl_id: str
    target_organism: Optional[str]
    target_type: Optional[str]
    activity_types: tuple[str, ...]
    relation_allowed: frozenset[str]
    threshold_value: float
    threshold_unit: str
    pchembl_minimum: Optional[float]
    quality_exclude_invalid: bool
    quality_exclude_potential_duplicates: bool
    quality_require_standard_flag: bool
    assay_types: Optional[tuple[str, ...]]
    assay_confidence_score_min: Optional[float]
    require_structure: bool
    allow_salts: bool
    output_formats: tuple[str, ...]
    output_directory: Path
    raw_document: dict
    # DD-288 -- defaulted so every existing construction stays valid.
    inactivity_enabled: bool = False
    inactive_relation_allowed: frozenset[str] = frozenset()
    inactive_threshold_value: Optional[float] = None
    inactive_threshold_unit: Optional[str] = None
    inactive_discordant: Optional[str] = None
    # F-27 -- None = inherit `output_formats`.
    inactive_output_formats: Optional[tuple[str, ...]] = None
    # DD-500 -- defaulted so every existing construction stays valid.
    undefined_stereo: str = "warn"

    @property
    def effective_inactive_output_formats(self) -> tuple[str, ...]:
        """Formats written for the inactive set: its own, else `output_formats`."""
        if self.inactive_output_formats is not None:
            return self.inactive_output_formats
        return self.output_formats


# ==========================================================
# Helpers (small, local subset of workflow_config.py's idiom --
# not imported from there, since that module does not export them
# and this file needs only a handful).
# ==========================================================


def _require_mapping(section: str, value: Any) -> dict:
    if not isinstance(value, dict):
        raise ChemblConfigError(f"'{section}' must be a mapping, got {type(value).__name__}.")
    return value


def _require_optional_mapping(document: dict, key: str) -> dict:
    if key not in document:
        return {}
    return _require_mapping(key, document[key])


def _reject_unknown(section: str, mapping: dict, allowed: set) -> None:
    unknown = set(mapping) - allowed
    if unknown:
        raise ChemblConfigError(
            f"Unknown key(s) {sorted(unknown)} in '{section}' section "
            f"(allowed: {sorted(allowed)})."
        )


def _require_bool(path: str, value: Any) -> bool:
    if not isinstance(value, bool):
        raise ChemblConfigError(
            f"'{path}' must be a boolean (true/false), got {value!r} ({type(value).__name__})."
        )
    return value


def _require_string(path: str, value: Any) -> str:
    if not isinstance(value, str) or not value.strip():
        raise ChemblConfigError(
            f"'{path}' must be a non-empty string, got {value!r} ({type(value).__name__})."
        )
    return value


def _require_number(path: str, value: Any) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ChemblConfigError(
            f"'{path}' must be a number, got {value!r} ({type(value).__name__})."
        )
    if math.isnan(value) or math.isinf(value):
        raise ChemblConfigError(f"'{path}' must be finite, got {value!r}.")
    return float(value)


def _require_string_list(path: str, value: Any) -> tuple[str, ...]:
    if not isinstance(value, list) or not value:
        raise ChemblConfigError(
            f"'{path}' must be a non-empty list of strings, got {value!r}."
        )
    return tuple(_require_string(f"{path}[{i}]", v) for i, v in enumerate(value))


def _validate_meta(document: dict) -> None:
    """
    `meta.version` (mirrors `filtering.yaml`'s own `meta: version: 1`
    spelling, not `workflow_config.py`'s `meta.schema_version` --
    `chembl.yaml` is a sibling optional file to `filtering.yaml`, not
    a `workflow.yaml` variant, so it follows that file's convention.
    """

    if "meta" not in document:
        raise ChemblConfigError("'meta' is required (e.g. 'meta: {version: 1}').")
    meta = _require_mapping("meta", document["meta"])
    _reject_unknown("meta", meta, _META_KEYS)
    if "version" not in meta:
        raise ChemblConfigError("'meta.version' is required.")
    version = meta["version"]
    if isinstance(version, bool) or not isinstance(version, int):
        raise ChemblConfigError(
            f"'meta.version' must be an integer, got {version!r}."
        )
    if version != 1:
        raise ChemblConfigError(
            f"'meta.version' {version} is not supported (only version 1 exists)."
        )


# ==========================================================
# Top-level loader
# ==========================================================


def _parse_inactivity(
    inactivity: dict, active_value: float, active_unit: str,
) -> tuple[frozenset[str], float, str, str]:
    if "relation" not in inactivity:
        raise ChemblConfigError(
            "'inactivity.relation.allowed' is required when inactivity is enabled -- "
            "there is no default. State which standard_relation symbols can establish "
            f"inactivity, from {sorted(SUPPORTED_INACTIVE_RELATIONS)}."
        )
    relation = _require_mapping("inactivity.relation", inactivity["relation"])
    _reject_unknown("inactivity.relation", relation, _RELATION_KEYS)
    if "allowed" not in relation:
        raise ChemblConfigError("'inactivity.relation.allowed' is required.")
    allowed = _require_string_list("inactivity.relation.allowed", relation["allowed"])
    unsupported = set(allowed) - SUPPORTED_INACTIVE_RELATIONS
    if unsupported:
        raise ChemblConfigError(
            f"'inactivity.relation.allowed' contains {sorted(unsupported)} -- an "
            "upper-bound or otherwise unsupported relation can never establish that a "
            "compound is INACTIVE (a record known only to be below a value says nothing "
            f"about it being above the cutoff). Supported: {sorted(SUPPORTED_INACTIVE_RELATIONS)}."
        )

    if "threshold" not in inactivity:
        raise ChemblConfigError(
            "'inactivity.threshold' is required when inactivity is enabled (value + unit): "
            "a record counts as inactive when its value is AT OR ABOVE it. Whether a given "
            "cutoff suits a target is the researcher's decision, so it has no default."
        )
    threshold = _require_mapping("inactivity.threshold", inactivity["threshold"])
    _reject_unknown("inactivity.threshold", threshold, _THRESHOLD_KEYS)
    if "value" not in threshold:
        raise ChemblConfigError("'inactivity.threshold.value' is required.")
    value = _require_number("inactivity.threshold.value", threshold["value"])
    if value <= 0:
        raise ChemblConfigError(
            f"'inactivity.threshold.value' must be positive, got {value!r}."
        )
    if "unit" not in threshold:
        raise ChemblConfigError("'inactivity.threshold.unit' is required.")
    unit = _require_string("inactivity.threshold.unit", threshold["unit"])
    if unit not in SUPPORTED_UNITS:
        raise ChemblConfigError(
            f"'inactivity.threshold.unit' {unit!r} is not a supported unit "
            f"({sorted(SUPPORTED_UNITS)})."
        )

    # The two definitions must not overlap. (An unsupported ACTIVE unit is
    # reported at retrieval time, as before; the comparison is skipped.)
    if active_unit in SUPPORTED_UNITS:
        inactive_nm = value * SUPPORTED_UNITS[unit]
        active_nm = active_value * SUPPORTED_UNITS[active_unit]
        if inactive_nm < active_nm:
            raise ChemblConfigError(
                f"'inactivity.threshold' ({value:g} {unit}) is below 'activity.threshold' "
                f"({active_value:g} {active_unit}): the inactive cutoff must be at or above "
                "the active one, or a compound could be both. Values between the two "
                "thresholds are neither active nor inactive."
            )

    if "discordant" not in inactivity:
        raise ChemblConfigError(
            "'inactivity.discordant' is required when inactivity is enabled -- there is no "
            "default. It says what happens to a compound with BOTH a potent record and an "
            f"inactive-qualifying one: one of {sorted(DISCORDANT_MODES)}. "
            "'exclude_from_inactives' keeps it in the actives; 'exclude_from_both' removes it "
            "from both sets (the usual data-curation practice for conflicting labels)."
        )
    discordant = _require_string("inactivity.discordant", inactivity["discordant"])
    if discordant not in DISCORDANT_MODES:
        raise ChemblConfigError(
            f"'inactivity.discordant' must be one of {sorted(DISCORDANT_MODES)}, got {discordant!r}."
        )
    return frozenset(allowed), value, unit, discordant


def _parse_output_formats(name: str, value: Any) -> tuple[str, ...]:
    formats = _require_string_list(name, value)
    unsupported = set(formats) - _SUPPORTED_OUTPUT_FORMATS
    if unsupported:
        raise ChemblConfigError(
            f"'{name}' contains unsupported value(s) {sorted(unsupported)} "
            f"(supported: {sorted(_SUPPORTED_OUTPUT_FORMATS)})."
        )
    return tuple(formats)


def load_chembl_config(path: Path) -> ChemblConfig:
    import yaml

    path = Path(path)
    if not path.exists():
        raise ChemblConfigError(f"ChEMBL config '{path}' does not exist.")
    if path.is_dir():
        raise ChemblConfigError(f"ChEMBL config '{path}' is a directory, not a YAML file.")
    try:
        with path.open("r", encoding="utf-8") as handle:
            document = yaml.safe_load(handle)
    except (OSError, UnicodeDecodeError) as exc:
        raise ChemblConfigError(f"Could not read ChEMBL config '{path}': {exc}") from exc
    except yaml.YAMLError as exc:
        raise ChemblConfigError(f"Invalid YAML in '{path}': {exc}") from exc

    document = _require_mapping("chembl_config", document or {})
    # Before the ChEMBL network round trip: an unedited template must not
    # silently retrieve a real, unrelated target's bioactivity data.
    reject_placeholders(document, source=str(path))
    _reject_unknown("chembl_config", document, _TOP_LEVEL_KEYS)
    _validate_meta(document)

    # ---- source (optional, informational only -- DD-161's own
    # provenance is captured live from ChEMBL's /status endpoint at
    # retrieval time, never trusted from user-supplied config, since
    # the REST API has no way to pin a query to a past release) ----
    source = _require_optional_mapping(document, "source")
    _reject_unknown("source", source, _SOURCE_KEYS)
    if "database" in source and _require_string("source.database", source["database"]).lower() != "chembl":
        raise ChemblConfigError("'source.database' must be 'chembl' (this loader is ChEMBL-specific).")

    # ---- target ----
    if "target" not in document:
        raise ChemblConfigError("'target' is required.")
    target = _require_mapping("target", document["target"])
    _reject_unknown("target", target, _TARGET_KEYS)
    if "chembl_id" not in target:
        raise ChemblConfigError(
            "'target.chembl_id' is required -- an explicit ChEMBL target ID "
            "(e.g. 'CHEMBL220'). DD-161 does not accept a target name/UniProt "
            "accession here; resolve one first with "
            "'dock2md chembl resolve-target --uniprot <accession>' and copy "
            "the exact target_chembl_id you intend into this file."
        )
    target_chembl_id = _require_string("target.chembl_id", target["chembl_id"])
    # Both optional -- checked ONCE against the fetched target record
    # itself (never per-activity; a target has one organism/type,
    # invariant across every activity for it). `target_type` is passed
    # through as a raw ChEMBL filter value, never validated against a
    # closed enum here -- no single official ChEMBL page enumerates
    # every value.
    target_organism = (
        _require_string("target.organism", target["organism"]) if "organism" in target else None
    )
    target_type = (
        _require_string("target.target_type", target["target_type"])
        if "target_type" in target else None
    )

    # ---- activity ----
    if "activity" not in document:
        raise ChemblConfigError("'activity' is required.")
    activity = _require_mapping("activity", document["activity"])
    _reject_unknown("activity", activity, _ACTIVITY_KEYS)

    if "enabled" in activity and not _require_bool("activity.enabled", activity["enabled"]):
        raise ChemblConfigError(
            "'activity.enabled: false' is not valid -- a 'chembl retrieve' run "
            "always needs its own evidence criteria (types/relation/threshold). "
            "Remove 'activity.enabled' or set it to true."
        )

    if "types" not in activity:
        raise ChemblConfigError(
            "'activity.types' is required -- e.g. ['IC50', 'Ki']. ChEMBL's "
            "standard_type vocabulary is open-ended; Dock2MD does not "
            "restrict which values you may request."
        )
    activity_types = _require_string_list("activity.types", activity["types"])

    if "relation" not in activity:
        raise ChemblConfigError(
            "'activity.relation.allowed' is required -- there is no default "
            "relation set. State explicitly which standard_relation symbols "
            f"count as qualifying evidence, from {sorted(SUPPORTED_RELATIONS)}."
        )
    relation = _require_mapping("activity.relation", activity["relation"])
    _reject_unknown("activity.relation", relation, _RELATION_KEYS)
    if "allowed" not in relation:
        raise ChemblConfigError("'activity.relation.allowed' is required.")
    relation_allowed_list = _require_string_list("activity.relation.allowed", relation["allowed"])
    unsupported = set(relation_allowed_list) - SUPPORTED_RELATIONS
    if unsupported:
        lower_bound = unsupported & _LOWER_BOUND_RELATIONS
        if lower_bound:
            raise ChemblConfigError(
                f"'activity.relation.allowed' contains {sorted(lower_bound)} -- "
                "DD-161's 'activity.threshold' is an UPPER-BOUND potency cutoff; "
                "a lower-bound relation (a record known only to be ABOVE some "
                "value) can never establish that the true activity is at or "
                "below the threshold, so it is rejected here rather than "
                "silently reachable. Supported relations: "
                f"{sorted(SUPPORTED_RELATIONS)}. To retrieve measured "
                "INACTIVES, use the separate 'inactivity:' section (DD-288), "
                "not this field."
            )
        raise ChemblConfigError(
            f"'activity.relation.allowed' contains unsupported relation "
            f"symbol(s) {sorted(unsupported)} (supported: {sorted(SUPPORTED_RELATIONS)})."
        )
    relation_allowed = frozenset(relation_allowed_list)

    if "threshold" not in activity:
        raise ChemblConfigError("'activity.threshold' is required (value + unit).")
    threshold = _require_mapping("activity.threshold", activity["threshold"])
    _reject_unknown("activity.threshold", threshold, _THRESHOLD_KEYS)
    if "value" not in threshold:
        raise ChemblConfigError("'activity.threshold.value' is required.")
    threshold_value = _require_number("activity.threshold.value", threshold["value"])
    if threshold_value <= 0:
        raise ChemblConfigError(
            f"'activity.threshold.value' must be positive, got {threshold_value!r} "
            "(a concentration/potency threshold of zero or negative is not "
            "physically meaningful)."
        )
    if "unit" not in threshold:
        raise ChemblConfigError("'activity.threshold.unit' is required.")
    threshold_unit = _require_string("activity.threshold.unit", threshold["unit"])

    pchembl_minimum: Optional[float] = None
    if "pchembl" in activity:
        pchembl = _require_mapping("activity.pchembl", activity["pchembl"])
        _reject_unknown("activity.pchembl", pchembl, _PCHEMBL_KEYS)
        if "minimum" not in pchembl:
            raise ChemblConfigError(
                "'activity.pchembl.minimum' is required when 'activity.pchembl' is present."
            )
        pchembl_minimum = _require_number("activity.pchembl.minimum", pchembl["minimum"])
        # F-28: the minimum is sent to ChEMBL as `pchembl_value__gte`, and
        # ChEMBL computes pChEMBL only for "=" values. A "<"/"<=" record is
        # therefore removed server-side before the relation rule runs, so
        # allowing one can never take effect -- and the dropped records are
        # in no funnel count. Refuse the combination rather than let the
        # config state a rule the result does not follow.
        qualified = relation_allowed - {"="}
        if qualified:
            raise ChemblConfigError(
                f"'activity.pchembl.minimum' cannot be combined with "
                f"'activity.relation.allowed' containing {sorted(qualified)}: "
                "Dock2MD sends the minimum to ChEMBL as a server-side pre-filter "
                "(pchembl_value__gte), and ChEMBL computes pChEMBL only for '=' "
                "values, so every '<'/'<=' record would be dropped on ChEMBL's "
                "side, uncounted, before the relation rule is applied. Either "
                "remove 'activity.pchembl' (slower, but admits the qualified "
                "records) or set 'activity.relation.allowed' to ['='] only."
            )

    # ---- quality (DD-162; promoted to a top-level section by DD-164,
    # 'activity.quality' kept working as a deprecated alias) ----
    # Omitting both spellings reproduces DD-161's exact original
    # behavior (no filtering on any of these three fields). Present
    # under BOTH spellings in one document is a hard error, same
    # "define it in exactly one place" discipline as every other
    # dual-spelling section in this project.
    if "quality" in activity and "quality" in document:
        raise ChemblConfigError(
            "'quality' is defined in both the top-level 'quality:' section "
            "and the deprecated 'activity.quality' -- define it in exactly "
            "one place. 'quality:' (top-level) is the current spelling."
        )
    quality_path = "activity.quality" if "quality" in activity else "quality"
    quality_source = activity.get("quality") if "quality" in activity else document.get("quality")

    quality_exclude_invalid = False
    quality_exclude_potential_duplicates = False
    quality_require_standard_flag = False
    if quality_source is not None:
        quality = _require_mapping(quality_path, quality_source)
        _reject_unknown(quality_path, quality, _QUALITY_KEYS)
        quality_enabled = (
            _require_bool(f"{quality_path}.enabled", quality["enabled"])
            if "enabled" in quality else True
        )
        if quality_enabled:
            if "exclude_invalid" in quality:
                quality_exclude_invalid = _require_bool(
                    f"{quality_path}.exclude_invalid", quality["exclude_invalid"],
                )
            if "exclude_potential_duplicates" in quality:
                quality_exclude_potential_duplicates = _require_bool(
                    f"{quality_path}.exclude_potential_duplicates",
                    quality["exclude_potential_duplicates"],
                )
            if "require_standard_flag" in quality:
                quality_require_standard_flag = _require_bool(
                    f"{quality_path}.require_standard_flag", quality["require_standard_flag"],
                )

    # ---- assay (DD-162, optional) ----
    # Omitting this top-level section entirely reproduces DD-161's
    # exact original behavior -- no assay-level filtering, no extra
    # `/assay` fetch.
    assay_types: Optional[tuple[str, ...]] = None
    assay_confidence_score_min: Optional[float] = None
    if "assay" in document:
        assay = _require_mapping("assay", document["assay"])
        _reject_unknown("assay", assay, _ASSAY_KEYS)
        assay_enabled = (
            _require_bool("assay.enabled", assay["enabled"]) if "enabled" in assay else True
        )
        if assay_enabled:
            if "types" in assay:
                assay_types = _require_string_list("assay.types", assay["types"])
            if "confidence_score_min" in assay:
                assay_confidence_score_min = _require_number(
                    "assay.confidence_score_min", assay["confidence_score_min"],
                )
            if assay_types is None and assay_confidence_score_min is None:
                raise ChemblConfigError(
                    "'assay' section is present but empty -- specify 'types' "
                    "and/or 'confidence_score_min', set 'enabled: false', or "
                    "omit the section entirely."
                )

    # ---- inactivity (DD-288, optional) ----
    # Omitting the section, or `enabled: false`, reproduces the actives-
    # only behavior exactly -- no second query, no extra file.
    inactivity_enabled = False
    inactive_relation_allowed: frozenset[str] = frozenset()
    inactive_threshold_value: Optional[float] = None
    inactive_threshold_unit: Optional[str] = None
    inactive_discordant: Optional[str] = None
    inactive_output_formats: Optional[tuple[str, ...]] = None
    if "inactivity" in document:
        inactivity = _require_mapping("inactivity", document["inactivity"])
        _reject_unknown("inactivity", inactivity, _INACTIVITY_KEYS)
        inactivity_enabled = (
            _require_bool("inactivity.enabled", inactivity["enabled"])
            if "enabled" in inactivity else True
        )
        if inactivity_enabled:
            (
                inactive_relation_allowed,
                inactive_threshold_value,
                inactive_threshold_unit,
                inactive_discordant,
            ) = _parse_inactivity(inactivity, threshold_value, threshold_unit)
            if "output" in inactivity:
                inactivity_output = _require_mapping("inactivity.output", inactivity["output"])
                _reject_unknown("inactivity.output", inactivity_output, _INACTIVITY_OUTPUT_KEYS)
                if "format" not in inactivity_output:
                    raise ChemblConfigError(
                        "'inactivity.output.format' is required when 'inactivity.output' "
                        "is given (omit the whole 'output' key to inherit 'output.format')."
                    )
                inactive_output_formats = _parse_output_formats(
                    "inactivity.output.format", inactivity_output["format"],
                )

    # ---- structure ----
    if "structure" not in document:
        raise ChemblConfigError(
            "'structure' is required (e.g. 'structure: {require_structure: true}') -- "
            "whether a molecule with no usable ChEMBL structure is retained "
            "as metadata-only or rejected outright must be a stated choice, "
            "never an implicit default."
        )
    structure = _require_mapping("structure", document["structure"])
    _reject_unknown("structure", structure, _STRUCTURE_KEYS)
    if "require_structure" not in structure:
        raise ChemblConfigError("'structure.require_structure' is required.")
    require_structure = _require_bool("structure.require_structure", structure["require_structure"])
    allow_salts = (
        _require_bool("structure.allow_salts", structure["allow_salts"])
        if "allow_salts" in structure else False
    )
    if "undefined_stereo" in structure:
        raw_stereo = _require_string("structure.undefined_stereo", structure["undefined_stereo"])
        from .ligand_preparer import validate_undefined_stereo_policy
        try:
            undefined_stereo = validate_undefined_stereo_policy(
                raw_stereo, label="'structure.undefined_stereo'",
            )
        except ValueError as exc:
            raise ChemblConfigError(str(exc)) from exc
    else:
        undefined_stereo = "warn"

    # ---- output ----
    if "output" not in document:
        raise ChemblConfigError("'output' is required (e.g. 'output: {format: [sdf, csv]}').")
    output = _require_mapping("output", document["output"])
    _reject_unknown("output", output, _OUTPUT_KEYS)
    if "format" not in output:
        raise ChemblConfigError("'output.format' is required.")
    output_formats = _require_string_list("output.format", output["format"])
    unsupported_formats = set(output_formats) - _SUPPORTED_OUTPUT_FORMATS
    if unsupported_formats:
        raise ChemblConfigError(
            f"'output.format' contains unsupported value(s) {sorted(unsupported_formats)} "
            f"(supported: {sorted(_SUPPORTED_OUTPUT_FORMATS)})."
        )
    output_directory = Path(output["directory"]) if "directory" in output else Path(".")
    if "directory" in output:
        _require_string("output.directory", output["directory"])

    return ChemblConfig(
        target_chembl_id=target_chembl_id,
        target_organism=target_organism,
        target_type=target_type,
        activity_types=activity_types,
        relation_allowed=relation_allowed,
        threshold_value=threshold_value,
        threshold_unit=threshold_unit,
        pchembl_minimum=pchembl_minimum,
        quality_exclude_invalid=quality_exclude_invalid,
        quality_exclude_potential_duplicates=quality_exclude_potential_duplicates,
        quality_require_standard_flag=quality_require_standard_flag,
        assay_types=assay_types,
        assay_confidence_score_min=assay_confidence_score_min,
        require_structure=require_structure,
        allow_salts=allow_salts,
        output_formats=output_formats,
        output_directory=output_directory,
        raw_document=document,
        inactivity_enabled=inactivity_enabled,
        inactive_relation_allowed=inactive_relation_allowed,
        inactive_threshold_value=inactive_threshold_value,
        inactive_threshold_unit=inactive_threshold_unit,
        inactive_discordant=inactive_discordant,
        inactive_output_formats=inactive_output_formats,
        undefined_stereo=undefined_stereo,
    )
