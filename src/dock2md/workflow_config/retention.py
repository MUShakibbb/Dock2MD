"""dock2md.workflow_config.retention -- extracted from workflow_config.py (mechanical split, no logic change)."""

from __future__ import annotations

import logging
from pathlib import Path

from .types import WorkflowConfigError

logger = logging.getLogger(__name__)


def _resolve_retention(
    key: str, value, subdir: str, csv_output
):
    """
    DD-131: resolve one retention option to `Optional[Path]`.

    Retention is a binary user decision -- keep the reconstructed
    complexes, or don't -- so the public API accepts a boolean and the
    system supplies the location. An explicit path is still honoured,
    because naming a location is a legitimate need; `true` simply means
    "keep them, you choose where".

    THE ONE conversion site. `screen_engine` already establishes this
    pattern (bool at the surface, `Optional[Path]` internally, converted
    at the boundary); the internal representation is unchanged, so every
    downstream consumer is untouched. No caller may re-derive a
    retention location -- duplicating it is precisely the
    second-source-of-truth hazard DD-132 exists to remove.

    `screen` fixes its subdirectory under its own `output_directory`;
    `run` has no such field, only `csv_output` (a file), so the results
    location is that file's parent. For every shipped template that is
    `output/`, giving `output/complexes` and `output/raw_docking` -- the
    paths those templates already documented, which is why this rule was
    adopted rather than invented.
    """

    if value is None or value is False:
        return None                     # identical to omitting the key
    if value is True:
        if csv_output is None:
            raise WorkflowConfigError(
                f"'output.{key}: true' derives its location from "
                "'output.interactions_csv', which is not set."
            )
        return Path(csv_output).parent / subdir
    if isinstance(value, (str, Path)):
        text = str(value).strip()
        if not text:
            raise WorkflowConfigError(
                f"'output.{key}' must be true/false or a non-empty directory path."
            )
        return Path(text)
    raise WorkflowConfigError(
        f"'output.{key}' must be true/false or a directory path, got {value!r}."
    )


#
# DD-297: one folder per KIND of retained file. `true` derives a sibling of
# the results file; the names are part of the public layout.
#
RETENTION_SUBDIRS = {
    "keep_complexes": "complexes",
    "keep_raw_docking_output": "poses",
    "keep_ligand_structures": "ligands",
    "keep_prepared_inputs": "docking_inputs",
}


def _resolve_ligand_structures(
    value, keep_complexes, keep_raw_docking_output, csv_output,
):
    """
    DD-297: resolve `keep_ligand_structures`, the one retention switch whose
    default depends on the others.

    A pose is a PDBQT, which carries no bond orders or stereochemistry;
    re-analysing it (`interactions -d poses -l ligands`) or handing it to MD
    needs the 3-D SDF. So when the user asked to keep poses or complexes and
    said nothing about structures, they are kept too: `None` -> on.
    An EXPLICIT false is honoured -- it is the user's choice, and the
    structure was only ever generated temporarily -- but then a kept pose
    cannot be re-analysed, which is said once, here, where the configuration
    is read (the same function serves the YAML and the CLI paths).

    Returns the folder, or `None` for off.
    """

    keeping_results = keep_complexes is not None or keep_raw_docking_output is not None
    if value is None:
        if keeping_results and csv_output is not None:
            return Path(csv_output).parent / RETENTION_SUBDIRS["keep_ligand_structures"]
        return None
    resolved = _resolve_retention(
        "keep_ligand_structures", value, RETENTION_SUBDIRS["keep_ligand_structures"], csv_output,
    )
    if resolved is None and keeping_results:
        logger.warning(
            "keep_ligand_structures is off while %s are kept: a PDBQT pose carries no bond "
            "orders or stereochemistry, so those poses cannot be re-analysed "
            "(`interactions`, `screen`, `batch`, `build --mode md`) without the 3-D "
            "structures. Turn it on, or pass your own with `-l`.",
            " and ".join(
                name for name, kept in (
                    ("poses", keep_raw_docking_output is not None),
                    ("complexes", keep_complexes is not None),
                ) if kept
            ),
        )
    return resolved
