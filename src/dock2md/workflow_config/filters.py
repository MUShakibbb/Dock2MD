"""
dock2md.workflow_config.filters -- the pre-docking compound-filtering
sections of a workflow document (`property_filter`, `druglikeness_filter`,
`admet_filter`/`admet_prediction`, `toxicity_filter`,
`structural_alert_filter`), parsed in ONE place.

Extracted from `loader.py` (behavior-preserving move, no rule changed)
because these five sections describe a stage that is genuinely
receptor-independent: they consume a library and nothing else. The
standalone `dock2md filter` capability needs exactly this parse without
a receptor, a box, or a docking engine, and the only safe way to give it
one is to have both callers run the SAME parser -- a second, "just the
filter bits" reader would be free to drift from the pipeline's rules
(one accepting a key the other rejects, a threshold validated in one
path and not the other) and nothing would fail until a user's triage
disagreed with their own run.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Optional

from ..ligand_preparer import PROPERTY_FILTER_DESCRIPTOR_NAMES, STRUCTURAL_ALERT_CATALOG_NAMES
from .primitives import _reject_unknown, _require_bool, _require_mapping, _require_number
from .schema import (
    _ADMET_ENDPOINT_NAMES,
    _ADMET_PREDICTION_KEYS,
    _DRUGLIKENESS_FILTER_KEYS,
    _PROPERTY_FILTER_KEYS,
    _PROPERTY_FILTER_RANGE_KEYS,
    _STRUCTURAL_ALERT_CATALOG_KEYS,
    _STRUCTURAL_ALERT_FILTER_KEYS,
    _TOXICITY_ENDPOINT_NAMES,
    _TOXICITY_FILTER_KEYS,
    _validate_admet_endpoint_block,
)
from .types import WorkflowConfigError

ThresholdMap = dict[str, tuple[Optional[float], Optional[float]]]


@dataclass
class FilterSections:
    """
    The fully-resolved pre-docking filtering stage, in exactly the shape
    `apply_property_filter`/`apply_admet_filter`/
    `apply_structural_alert_filter` consume -- which is also exactly the
    shape `RunConfig` stores. The two `*_enabled` booleans are not
    derivable from the threshold maps: `admet_prediction_enabled` is a
    real master switch that drives the optional-dependency preflight even
    when the endpoint map is empty.
    """

    property_filter_enabled: bool = False
    property_filter_thresholds: ThresholdMap = field(default_factory=dict)
    admet_prediction_enabled: bool = False
    admet_endpoint_thresholds: ThresholdMap = field(default_factory=dict)
    # Endpoint -> "flag", for every ADMET endpoint that is not a hard
    # filter. Empty means every endpoint behaves exactly as before.
    admet_endpoint_modes: dict[str, str] = field(default_factory=dict)
    structural_alert_catalogs: tuple[str, ...] = ()
    deprecation_warnings: tuple[str, ...] = ()

    @property
    def any_filter_configured(self) -> bool:
        return bool(
            self.property_filter_thresholds
            or self.admet_endpoint_thresholds
            or self.structural_alert_catalogs
        )


def _parse_range(path: str, raw_range: Any) -> tuple[Optional[float], Optional[float]]:
    range_mapping = _require_mapping(path, raw_range)
    _reject_unknown(path, range_mapping, _PROPERTY_FILTER_RANGE_KEYS)
    if not range_mapping:
        raise WorkflowConfigError(f"{path} must set at least one of 'min'/'max'.")
    lo = _require_number(f"{path}.min", range_mapping["min"]) if "min" in range_mapping else None
    hi = _require_number(f"{path}.max", range_mapping["max"]) if "max" in range_mapping else None
    if lo is not None and hi is not None and lo > hi:
        raise WorkflowConfigError(f"{path}: min ({lo}) must not exceed max ({hi}).")
    return lo, hi


def parse_filter_sections(document: dict) -> FilterSections:
    """
    Resolve every filtering section of an already-merged workflow
    document (`--filter-config`'s sections must already have been folded
    in by `_merge_filter_config`; this function knows only the workflow
    spellings).

    Unknown keys are hard errors throughout, never silently ignored, and
    a descriptor/endpoint declared in two sections is refused rather than
    merged -- both established rules that this move preserves verbatim.
    """

    deprecation_warnings: list[str] = []

    # ---- property_filter (optional; DD-055 architecture, DD-055A descriptors) ----
    # Only 'descriptors' is accepted -- 'alerts'/'rules' are
    # architecturally reserved by DD-055 but are hard "Unknown key"
    # errors here until their own future DD implements them.
    property_filter_enabled = False
    property_filter_thresholds: ThresholdMap = {}
    if "property_filter" in document:
        property_filter = _require_mapping("property_filter", document["property_filter"])
        _reject_unknown("property_filter", property_filter, _PROPERTY_FILTER_KEYS)
        if "enabled" not in property_filter:
            raise WorkflowConfigError(
                "'property_filter.enabled' is required when 'property_filter' is present."
            )
        property_filter_enabled = _require_bool(
            "property_filter.enabled", property_filter["enabled"]
        )
        if property_filter_enabled:
            if "descriptors" not in property_filter:
                raise WorkflowConfigError(
                    "'property_filter.descriptors' is required when "
                    "property_filter.enabled is true."
                )
            descriptors = _require_mapping(
                "property_filter.descriptors", property_filter["descriptors"]
            )
            if not descriptors:
                raise WorkflowConfigError(
                    "'property_filter.descriptors' must be a non-empty mapping."
                )
            _reject_unknown(
                "property_filter.descriptors", descriptors, PROPERTY_FILTER_DESCRIPTOR_NAMES,
            )
            resolved_thresholds: ThresholdMap = {}
            for name, raw_range in descriptors.items():
                resolved_thresholds[name] = _parse_range(
                    f"property_filter.descriptors.{name}", raw_range,
                )
            property_filter_thresholds = resolved_thresholds

    # ---- druglikeness_filter (optional; DD-163) ----
    # A second, top-level spelling for 'qed', merged into the SAME
    # property_filter_thresholds dict `apply_property_filter` consumes
    # -- druglikeness reuses property_filter's execution/resume/
    # reporting machinery unchanged rather than inventing a second
    # descriptor-filtering pass for one score.
    if "druglikeness_filter" in document:
        druglikeness_filter = _require_mapping(
            "druglikeness_filter", document["druglikeness_filter"]
        )
        _reject_unknown("druglikeness_filter", druglikeness_filter, _DRUGLIKENESS_FILTER_KEYS)
        if "enabled" not in druglikeness_filter:
            raise WorkflowConfigError(
                "'druglikeness_filter.enabled' is required when 'druglikeness_filter' is present."
            )
        druglikeness_enabled = _require_bool(
            "druglikeness_filter.enabled", druglikeness_filter["enabled"]
        )
        if druglikeness_enabled:
            if "qed" not in druglikeness_filter:
                raise WorkflowConfigError(
                    "'druglikeness_filter.qed' is required when "
                    "druglikeness_filter.enabled is true."
                )
            if "qed" in property_filter_thresholds:
                raise WorkflowConfigError(
                    "'qed' is defined in both 'druglikeness_filter' and "
                    "'property_filter.descriptors' -- define it in exactly one place."
                )
            property_filter_thresholds["qed"] = _parse_range(
                "druglikeness_filter.qed", druglikeness_filter["qed"],
            )
            property_filter_enabled = True

    #
    # DD-142: `admet_filter` is the current spelling; `admet_prediction`
    # is the original and keeps working indefinitely, with a deprecation
    # warning. Normalized HERE, before any config object exists, so that
    # by the time a RunConfig is built the two spellings are genuinely
    # indistinguishable -- not merely both accepted.
    #
    # That matters for more than tidiness: RunConfig's own field names
    # (`admet_prediction_enabled`, `admet_endpoint_thresholds`) are
    # compared by resume._snapshot_effective_config, so a run written
    # with one spelling must resume against the identical run written
    # with the other. Renaming the internal names instead would have
    # made the fingerprint encode WHICH SPELLING was used rather than
    # what was computed.
    #
    if "admet_filter" in document and "admet_prediction" in document:
        raise WorkflowConfigError(
            "'admet_filter' and 'admet_prediction' are two spellings of the "
            "same section -- use exactly one. 'admet_filter' is current; "
            "'admet_prediction' is accepted for compatibility."
        )
    if "admet_filter" in document:
        document = dict(document)
        document["admet_prediction"] = document.pop("admet_filter")
    elif "admet_prediction" in document:
        deprecation_warnings.append(
            "'admet_prediction' is the original name for what is now "
            "'admet_filter' (it filters compounds out before docking, "
            "exactly as 'property_filter' does). It still works; rename the "
            "section when convenient."
        )

    # ---- admet_prediction (optional; DD-056 architecture, DD-056A audit, DD-056B/DD-056C) ----
    # Every endpoint name outside `_ADMET_ENDPOINT_NAMES` is a hard
    # "Unknown key" error, never silently accepted ahead of its own
    # future DD -- ADMET-AI predicts ~41 endpoints in one forward pass,
    # but only the audited ones are exposed. `admet_prediction.enabled`
    # is a real, separate master switch (unlike property_filter, which
    # has none) -- it drives the fail-fast optional-dependency check
    # even when every individual endpoint underneath is disabled.
    admet_prediction_enabled = False
    admet_endpoint_thresholds: ThresholdMap = {}
    admet_endpoint_modes: dict[str, str] = {}
    if "admet_prediction" in document:
        admet_prediction = _require_mapping("admet_prediction", document["admet_prediction"])
        _reject_unknown("admet_prediction", admet_prediction, _ADMET_PREDICTION_KEYS)
        if "enabled" not in admet_prediction:
            raise WorkflowConfigError(
                "'admet_prediction.enabled' is required when 'admet_prediction' is present."
            )
        admet_prediction_enabled = _require_bool(
            "admet_prediction.enabled", admet_prediction["enabled"]
        )
        if admet_prediction_enabled:
            for endpoint_key in _ADMET_ENDPOINT_NAMES:
                enabled, lo, hi, mode = _validate_admet_endpoint_block(
                    endpoint_key, admet_prediction,
                )
                if enabled:
                    admet_endpoint_thresholds[endpoint_key] = (lo, hi)
                    if mode != "hard":
                        admet_endpoint_modes[endpoint_key] = mode
            #
            # DD-056C: 'bbb' is no longer individually required -- now
            # that 'hia'/'herg' also exist, the correct generalized rule
            # is "at least one endpoint configured", not "bbb
            # specifically" (which only ever held because bbb was the
            # sole endpoint in DD-056B). An existing bbb-only config is
            # unaffected: bbb present still satisfies this.
            #
            if not admet_endpoint_thresholds:
                raise WorkflowConfigError(
                    "'admet_prediction' has no endpoint enabled -- at least one "
                    f"of {sorted(_ADMET_ENDPOINT_NAMES)} must be present with "
                    "'enabled: true' when admet_prediction.enabled is true."
                )

    # ---- toxicity_filter (optional; DD-163) ----
    # A second, top-level spelling for herg/ames/dili -- the SAME three
    # ADMET-AI endpoints admet_filter/admet_prediction already accept
    # (not a separate toxicity engine), merged into the SAME
    # admet_endpoint_thresholds dict/one batched ADMET-AI call.
    if "toxicity_filter" in document:
        toxicity_filter = _require_mapping("toxicity_filter", document["toxicity_filter"])
        _reject_unknown("toxicity_filter", toxicity_filter, _TOXICITY_FILTER_KEYS)
        if "enabled" not in toxicity_filter:
            raise WorkflowConfigError(
                "'toxicity_filter.enabled' is required when 'toxicity_filter' is present."
            )
        toxicity_enabled = _require_bool("toxicity_filter.enabled", toxicity_filter["enabled"])
        if toxicity_enabled:
            toxicity_endpoint_thresholds: ThresholdMap = {}
            for endpoint_key in _TOXICITY_ENDPOINT_NAMES:
                enabled, lo, hi, _mode = _validate_admet_endpoint_block(
                    endpoint_key, toxicity_filter, section_name="toxicity_filter",
                )
                if enabled:
                    if endpoint_key in admet_endpoint_thresholds:
                        raise WorkflowConfigError(
                            f"'{endpoint_key}' is defined in both 'toxicity_filter' and "
                            "'admet_filter'/'admet_prediction' -- define it in exactly one place."
                        )
                    toxicity_endpoint_thresholds[endpoint_key] = (lo, hi)
            if not toxicity_endpoint_thresholds:
                raise WorkflowConfigError(
                    "'toxicity_filter' has no endpoint enabled -- at least one of "
                    f"{sorted(_TOXICITY_ENDPOINT_NAMES)} must be present with "
                    "'enabled: true' when toxicity_filter.enabled is true."
                )
            admet_endpoint_thresholds.update(toxicity_endpoint_thresholds)
            admet_prediction_enabled = True

    # ---- structural_alert_filter (optional; DD-163) ----
    # Each catalog (PAINS/BRENK/NIH/ZINC -- all shipped inside core
    # RDKit's own FilterCatalog, no new dependency) OR-combines: a
    # candidate is rejected if it matches ANY enabled catalog. Resolved
    # order follows STRUCTURAL_ALERT_CATALOG_NAMES, not YAML key order
    # -- deterministic across runs regardless of how a user orders the
    # section.
    structural_alert_catalogs: tuple[str, ...] = ()
    if "structural_alert_filter" in document:
        structural_alert_filter = _require_mapping(
            "structural_alert_filter", document["structural_alert_filter"]
        )
        _reject_unknown(
            "structural_alert_filter", structural_alert_filter, _STRUCTURAL_ALERT_FILTER_KEYS,
        )
        if "enabled" not in structural_alert_filter:
            raise WorkflowConfigError(
                "'structural_alert_filter.enabled' is required when "
                "'structural_alert_filter' is present."
            )
        structural_alert_enabled = _require_bool(
            "structural_alert_filter.enabled", structural_alert_filter["enabled"]
        )
        if structural_alert_enabled:
            resolved_catalogs = []
            for catalog_name in STRUCTURAL_ALERT_CATALOG_NAMES:
                if catalog_name not in structural_alert_filter:
                    continue
                path = f"structural_alert_filter.{catalog_name}"
                block = _require_mapping(path, structural_alert_filter[catalog_name])
                _reject_unknown(path, block, _STRUCTURAL_ALERT_CATALOG_KEYS)
                if "enabled" not in block:
                    raise WorkflowConfigError(
                        f"'{path}.enabled' is required when '{path}' is present."
                    )
                if _require_bool(f"{path}.enabled", block["enabled"]):
                    resolved_catalogs.append(catalog_name)
            if not resolved_catalogs:
                raise WorkflowConfigError(
                    "'structural_alert_filter' has no catalog enabled -- at least "
                    f"one of {sorted(STRUCTURAL_ALERT_CATALOG_NAMES)} must be present "
                    "with 'enabled: true' when structural_alert_filter.enabled is true."
                )
            structural_alert_catalogs = tuple(resolved_catalogs)

    return FilterSections(
        property_filter_enabled=property_filter_enabled,
        property_filter_thresholds=property_filter_thresholds,
        admet_prediction_enabled=admet_prediction_enabled,
        admet_endpoint_thresholds=admet_endpoint_thresholds,
        admet_endpoint_modes=admet_endpoint_modes,
        structural_alert_catalogs=structural_alert_catalogs,
        deprecation_warnings=tuple(deprecation_warnings),
    )
