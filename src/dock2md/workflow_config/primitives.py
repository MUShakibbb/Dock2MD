"""dock2md.workflow_config.primitives -- extracted from workflow_config.py (mechanical split, no logic change)."""

from __future__ import annotations

from pathlib import Path
from typing import Any, Optional
import math

from .types import WorkflowConfigError


def _reject_unknown(section: str, mapping: dict, allowed: set) -> None:
    unknown = set(mapping) - allowed
    if unknown:
        raise WorkflowConfigError(
            f"Unknown key(s) {sorted(unknown)} in '{section}' section "
            f"(allowed: {sorted(allowed)})."
        )


def _require_mapping(section: str, value: Any) -> dict:
    if not isinstance(value, dict):
        raise WorkflowConfigError(f"'{section}' must be a mapping, got {type(value).__name__}.")
    return value


def _require_optional_mapping(document: dict, key: str) -> dict:
    """
    An OPTIONAL top-level mapping section (DD-052B-2): absence and an
    explicit `null` are never treated as equivalent. Absent -> `{}`
    (the section's own downstream defaults/requirements apply, exactly
    as before). Present with any non-mapping value, including `null`
    -> the same hard type error as every other wrong-type value, never
    silently coalesced to "as if absent" (the `document.get(key) or {}`
    pattern this replaces could not tell the two apart).
    """

    if key not in document:
        return {}
    return _require_mapping(key, document[key])


def _require_bool(path: str, value: Any) -> bool:
    """
    Strict boolean (DD-052B-2): only YAML's native `true`/`false`
    (Python `bool` after `yaml.safe_load`) is accepted. No coercion --
    a truthy/falsy non-bool (a non-empty string like `"no"`, `1`, `0`)
    is a hard type error, never silently reinterpreted the way a bare
    `bool(value)` call would (Python's `bool("no")` is `True`).
    """

    if not isinstance(value, bool):
        raise WorkflowConfigError(
            f"'{path}' must be a boolean (true/false), got {value!r} "
            f"({type(value).__name__})."
        )
    return value


def _require_string(path: str, value: Any) -> str:
    """
    Strict non-empty string (DD-060B): used for docking-engine binary-
    path overrides (`vina_bin`/etc.). Without this, a wrong-type YAML
    value (a number, a list) reaches `Path(override)` deep inside
    `resolve_binary()` and raises a raw, unclean `TypeError` instead of
    a `WorkflowConfigError` at load time -- the same rationale
    `docking.timeout` (DD-058B) already established for this section.
    """

    if not isinstance(value, str) or not value.strip():
        raise WorkflowConfigError(
            f"'{path}' must be a non-empty string, got {value!r} "
            f"({type(value).__name__})."
        )
    return value


def _require_path_value(path: str, value: Any) -> str | Path:
    """Validate a YAML filesystem path field (`str` or `Path`, non-empty; C5-03)."""
    if isinstance(value, Path):
        if not str(value).strip():
            raise WorkflowConfigError(f"'{path}' must be a non-empty path string.")
        return value
    return _require_string(path, value)


def _require_number(path: str, value: Any) -> float:
    """
    Strict finite number (DD-052B-2): a YAML int or float only -- a
    numeric-looking string is never silently cast (unlike a bare
    `float(value)` call, which would accept `"-7.0"`). `bool` is
    explicitly excluded despite being an `int` subclass, for the same
    reason `_validate_schema_version`/`_parse_weights` already exclude
    it. NaN/Infinity are rejected -- never a physically meaningful
    coordinate, threshold, or weight.
    """

    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise WorkflowConfigError(
            f"'{path}' must be a number, got {value!r} ({type(value).__name__})."
        )
    if math.isnan(value) or math.isinf(value):
        raise WorkflowConfigError(f"'{path}' must be finite, got {value!r}.")
    return float(value)


def _require_number_list(path: str, value: Any, length: int) -> tuple[float, ...]:
    """A YAML list of exactly `length` strict numbers (DD-052B-2), e.g. a box center/size."""

    if not isinstance(value, list):
        raise WorkflowConfigError(f"'{path}' must be a list, got {type(value).__name__}.")
    if len(value) != length:
        raise WorkflowConfigError(
            f"'{path}' must have exactly {length} elements, got {len(value)}."
        )
    return tuple(_require_number(f"{path}[{i}]", v) for i, v in enumerate(value))


def _require_int(path: str, value: Any) -> int:
    """
    Strict integer (DD-052C), same discipline as `_require_number`: no
    coercion from a numeric-looking string, `bool` explicitly excluded
    despite being an `int` subclass, and a non-whole float (e.g. `1.5`)
    is rejected rather than silently truncated -- a pose number is
    never fractional.
    """

    if isinstance(value, bool):
        raise WorkflowConfigError(
            f"'{path}' must be an integer, got {value!r} (bool)."
        )
    if isinstance(value, int):
        return value
    if isinstance(value, float) and value.is_integer():
        raise WorkflowConfigError(
            f"'{path}' must be an integer, got {value!r} (float) -- "
            "even though it has no fractional part, a float is never "
            "silently truncated to an int here."
        )
    raise WorkflowConfigError(
        f"'{path}' must be an integer, got {value!r} ({type(value).__name__})."
    )


def _require_probability(path: str, value: Any) -> float:
    """
    DD-056B/DD-056C: a strict number (`_require_number`), additionally
    constrained to [0.0, 1.0] -- every `admet_prediction` endpoint
    threshold is a classifier probability, never a raw/unbounded score.
    """

    number = _require_number(path, value)
    if not (0.0 <= number <= 1.0):
        raise WorkflowConfigError(
            f"'{path}' must be between 0.0 and 1.0 (a probability), got {number!r}."
        )
    return number


def _require_list(path: str, value: Any) -> list:
    if not isinstance(value, list) or not value:
        raise WorkflowConfigError(f"{path} must be a non-empty list.")
    return value
