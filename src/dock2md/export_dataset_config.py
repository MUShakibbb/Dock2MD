"""
export_dataset_config.py

DD-402: the version-1 `export-dataset --config export_dataset.yaml` file. Its
successor, the version-2 `model_dataset.yaml`, is read by `model_dataset_template.py`
(DD-404); this one is still read for files users copied earlier.

One block, `export_dataset:`, whose keys are exactly the command's flags with
underscores (`md_runs` is `--md-runs`), so the file and the command line are
one vocabulary. A flag typed on the command line wins over the file.
`--overwrite` and `--quiet` stay command-line only: they say how this
invocation behaves, not what the dataset is.

Rules, as for `chembl.yaml` (`chembl_config.py`):
* unknown keys are refused, and so are wrong types;
* `meta.version` must be 1;
* a relative path is read from the YAML file's own folder;
* a value still holding the template's `***` placeholder is refused.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import math
from pathlib import Path
from typing import Any, Optional

from .exceptions import ModelDatasetError
from .template_placeholders import reject_placeholders

SECTION = "export_dataset"
PATH_KEYS = ("interactions", "output", "actives", "inactives", "feature_schema_input", "md_runs")
KEYS = (*PATH_KEYS, "label_id_column", "pharmacophore", "pharmacophore_min_support", "pharmacophore_max_enabled")


def load_export_dataset_config(path: Path) -> dict[str, Any]:
    """Values from the file, keyed like the argparse destinations. Keys the
    file leaves out or sets to null are absent from the result."""

    import yaml

    path = Path(path)
    if path.is_dir():
        raise ModelDatasetError(f"Config path '{path}' is a directory, not a YAML file.")
    if not path.is_file():
        raise ModelDatasetError(f"Config file '{path}' does not exist.")
    try:
        document = yaml.safe_load(path.read_text(encoding="utf-8")) or {}
    except (OSError, UnicodeDecodeError) as error:
        raise ModelDatasetError(f"Could not read '{path}': {error}") from None
    except yaml.YAMLError as error:
        raise ModelDatasetError(f"'{path}' is not valid YAML: {error}") from None
    if not isinstance(document, dict):
        raise ModelDatasetError(f"'{path}' must be a mapping with an '{SECTION}' block.")
    unknown = sorted(set(document) - {"meta", SECTION})
    if unknown:
        raise ModelDatasetError(
            f"'{path}' has unknown top-level key(s) {unknown}.",
            expected=f"meta, {SECTION}",
        )
    meta = document.get("meta") or {}
    if not isinstance(meta, dict) or meta.get("version") != 1:
        raise ModelDatasetError(f"'{path}': meta.version must be 1.")
    reject_placeholders(document, source=str(path))  # DD-170, as every template
    block = document.get(SECTION)
    if not isinstance(block, dict):
        raise ModelDatasetError(f"'{path}' needs an '{SECTION}:' mapping.")
    return parse_block(block, where=f"'{path}'", section=SECTION, keys=KEYS, base_dir=path.parent)


def parse_block(
    block: dict, *, where: str, section: str, keys: tuple, base_dir: Optional[Path],
) -> dict[str, Any]:
    """Check one block whose keys are a subset of `KEYS`, and return its
    values with nulls left out. A relative path is joined to `base_dir`, or
    kept as written when `base_dir` is None. Shared with the
    `model_dataset.yaml` `dataset:` block (DD-404), so both spell and check a key alike."""

    unknown = sorted(set(block) - set(keys))
    if unknown:
        raise ModelDatasetError(
            f"{where}: unknown key(s) {unknown} in '{section}'.",
            expected=", ".join(keys),
        )

    values: dict[str, Any] = {}
    for key in PATH_KEYS:
        raw = block.get(key)
        if key not in keys or raw is None:
            continue
        if not isinstance(raw, str) or not raw.strip():
            raise ModelDatasetError(f"{where}: {section}.{key} must be a path, got {raw!r}.")
        value = Path(raw).expanduser()
        values[key] = value if value.is_absolute() or base_dir is None else (base_dir / value)
    if "label_id_column" in keys and block.get("label_id_column") is not None:
        id_col = block["label_id_column"]
        if not isinstance(id_col, str) or not id_col.strip():
            raise ModelDatasetError(
                f"{where}: {section}.label_id_column must be a non-empty string, got {id_col!r}."
            )
        values["label_id_column"] = id_col.strip()
    if block.get("pharmacophore") is not None:
        if not isinstance(block["pharmacophore"], bool):
            raise ModelDatasetError(f"{where}: {section}.pharmacophore must be true or false.")
        values["pharmacophore"] = block["pharmacophore"]
    support = block.get("pharmacophore_min_support")
    if support is not None:
        if isinstance(support, bool) or not isinstance(support, (int, float)):
            raise ModelDatasetError(f"{where}: {section}.pharmacophore_min_support must be a number.")
        if not math.isfinite(float(support)) or not 0.0 < float(support) <= 1.0:
            raise ModelDatasetError(
                f"{where}: {section}.pharmacophore_min_support must be above 0 and at most 1, got {support!r}."
            )
        values["pharmacophore_min_support"] = float(support)
    enabled = block.get("pharmacophore_max_enabled")
    if enabled is not None:
        if isinstance(enabled, bool) or not isinstance(enabled, int):
            raise ModelDatasetError(f"{where}: {section}.pharmacophore_max_enabled must be an integer.")
        if enabled < 1:
            raise ModelDatasetError(
                f"{where}: {section}.pharmacophore_max_enabled must be at least 1, got {enabled!r}."
            )
        values["pharmacophore_max_enabled"] = enabled
    return values


def merge_with_flags(config: dict[str, Any], flags: dict[str, Optional[Any]]) -> dict[str, Any]:
    """A flag the user typed (not None) wins over the file."""

    merged = dict(config)
    merged.update({key: value for key, value in flags.items() if value is not None})
    return merged
