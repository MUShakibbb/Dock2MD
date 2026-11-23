"""dock2md.workflow_config.filter_config_merge -- extracted from workflow_config.py (mechanical split, no logic change)."""

from __future__ import annotations

from ..template_placeholders import reject_placeholders
from pathlib import Path
from typing import Any, Optional

from .primitives import _reject_unknown, _require_bool, _require_mapping
from .schema import _COMPLEX_GENERATION_KEYS, _FILTER_CONFIG_TOP_LEVEL_KEYS
from .types import WorkflowConfigError


def _load_filter_config_document(path: Path) -> dict:
    import yaml

    path = Path(path)
    if not path.exists():
        raise WorkflowConfigError(f"Filter config '{path}' does not exist.")
    if path.is_dir():
        raise WorkflowConfigError(f"Filter config path '{path}' is a directory, not a YAML file.")
    try:
        with path.open("r", encoding="utf-8") as handle:
            doc = yaml.safe_load(handle)
    except (OSError, UnicodeDecodeError) as exc:
        raise WorkflowConfigError(f"Could not read filter config '{path}': {exc}") from exc
    except yaml.YAMLError as exc:
        raise WorkflowConfigError(f"Invalid YAML in '{path}': {exc}") from exc
    doc = _require_mapping("filter_config", doc or {})
    reject_placeholders(doc, source=str(path))
    _reject_unknown("filter_config", doc, _FILTER_CONFIG_TOP_LEVEL_KEYS)
    return doc


def _reshape_physicochemical_section(physicochemical: Any) -> Any:
    """
    DD-163: `filtering.yaml`'s `physicochemical:` section dropped the
    `descriptors:` wrapper for a flatter, more scannable shape
    (`physicochemical: {enabled: true, molecular_weight: {max: 500}}`
    instead of `physicochemical: {enabled: true, descriptors: {molecular_weight: ...}}`).
    `property_filter` (the section this merges into) keeps its own
    `descriptors:` wrapper unchanged -- that is an established, inline-
    workflow-YAML schema, not something this DD reopens.

    Backward compatible: an existing `filtering.yaml` written against
    DD-160's original nested shape (an explicit `descriptors:` key
    present) passes through completely unreshaped -- old and new
    spellings are never mixed silently.
    """

    if not isinstance(physicochemical, dict) or "descriptors" in physicochemical:
        return physicochemical

    reshaped: dict = {}
    if "enabled" in physicochemical:
        reshaped["enabled"] = physicochemical["enabled"]
    descriptors = {k: v for k, v in physicochemical.items() if k != "enabled"}
    if descriptors:
        reshaped["descriptors"] = descriptors
    return reshaped


def _merge_filter_config(document: dict, filter_path: Path) -> dict:
    """
    Merge a --filter-config document's sections into the workflow
    document under their existing 'property_filter'/'admet_filter'
    names. Fails loudly -- never merges -- if a section is defined in
    both places, per DD-160: silent merging would create provenance
    ambiguity about which file actually governed a run.
    """

    filter_document = _load_filter_config_document(filter_path)
    merged = dict(document)

    if "physicochemical" in filter_document:
        if "property_filter" in document:
            raise WorkflowConfigError(
                "'property_filter' is defined in both the workflow config and "
                f"--filter-config ('{filter_path}', as 'physicochemical') -- "
                "define it in exactly one place."
            )
        merged["property_filter"] = _reshape_physicochemical_section(
            filter_document["physicochemical"],
        )

    if "admet" in filter_document:
        conflicting = [key for key in ("admet_filter", "admet_prediction") if key in document]
        if conflicting:
            raise WorkflowConfigError(
                f"'{conflicting[0]}' is defined in both the workflow config and "
                f"--filter-config ('{filter_path}', as 'admet') -- define it in "
                "exactly one place."
            )
        merged["admet_filter"] = filter_document["admet"]

    # DD-163
    for filter_key, workflow_key in (
        ("druglikeness", "druglikeness_filter"),
        ("structural_alerts", "structural_alert_filter"),
        ("toxicity", "toxicity_filter"),
    ):
        if filter_key in filter_document:
            if workflow_key in document:
                raise WorkflowConfigError(
                    f"'{workflow_key}' is defined in both the workflow config and "
                    f"--filter-config ('{filter_path}', as '{filter_key}') -- define "
                    "it in exactly one place."
                )
            merged[workflow_key] = filter_document[filter_key]

    return merged


def _merge_complex_generation_section(document: dict) -> dict:
    """
    DD-165: 'complex_generation' is a purely-organizational alternate
    spelling -- score_gate/complex_reconstruction/interactions.poses_
    per_compound are visually scattered under the pipeline-stage
    headers those flat top-level sections belong to; a user who wants
    them grouped instead can write this section, and every value inside
    it is merged into the exact same flat keys the rest of this module
    already parses -- no new RunConfig field, no new runtime behavior.

    `enabled: true` is accepted for visual consistency with every other
    section that has one (docs/YAML_DESIGN_PRINCIPLES.md Principle 2's
    sanctioned exception, same as chembl.yaml's `activity.enabled`):
    complex generation has no independent on/off state of its own --
    it always runs whenever `interactions.enabled` does, never
    otherwise -- so `enabled: false` is a hard, clearly-worded error
    rather than a silent no-op that would misrepresent what the flag
    actually controls. Use `interactions.enabled: false` for a
    dock-only run instead.

    Defining the same value in both 'complex_generation' and its flat
    equivalent is a hard error, never a merge -- the same "exactly one
    place" discipline every other dual-spelling in this module follows.
    """

    if "complex_generation" not in document:
        return document

    complex_generation = _require_mapping("complex_generation", document["complex_generation"])
    _reject_unknown("complex_generation", complex_generation, _COMPLEX_GENERATION_KEYS)

    if "enabled" in complex_generation:
        if not _require_bool("complex_generation.enabled", complex_generation["enabled"]):
            raise WorkflowConfigError(
                "'complex_generation.enabled: false' is not valid -- complex "
                "generation has no independent on/off state (it always runs "
                "exactly when 'interactions.enabled' does). Remove "
                "'complex_generation.enabled', set it to true, or set "
                "'interactions.enabled: false' for a dock-only run."
            )

    merged = dict(document)

    if "poses_per_compound" in complex_generation:
        raw_interactions = document.get("interactions")
        interactions = dict(
            _require_mapping("interactions", raw_interactions)
            if raw_interactions is not None else {}
        )
        if "poses_per_compound" in interactions:
            raise WorkflowConfigError(
                "'poses_per_compound' is defined in both 'complex_generation' "
                "and 'interactions' -- define it in exactly one place."
            )
        interactions["poses_per_compound"] = complex_generation["poses_per_compound"]
        merged["interactions"] = interactions

    if "score_gate" in complex_generation:
        if "score_gate" in document:
            raise WorkflowConfigError(
                "'score_gate' is defined both as a top-level section and "
                "inside 'complex_generation' -- define it in exactly one place."
            )
        merged["score_gate"] = complex_generation["score_gate"]

    if "reconstruction" in complex_generation:
        if "complex_reconstruction" in document:
            raise WorkflowConfigError(
                "'complex_reconstruction' is defined both as a top-level "
                "section and as 'complex_generation.reconstruction' -- "
                "define it in exactly one place."
            )
        merged["complex_reconstruction"] = complex_generation["reconstruction"]

    del merged["complex_generation"]
    return merged
