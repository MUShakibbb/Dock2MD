"""
library_filter.py

`dock2md filter` -- receptor-free, pre-target library triage.

Responsibilities
----------------
* Discover a compound library from any supported `--ligands` source
* Apply the SAME descriptor / ADMET / structural-alert filters the
  docking pipeline applies before docking
* Write the survivors, plus a per-compound rejection report

Why this exists as its own command
----------------------------------
Property/ADMET/alert filtering is the one pipeline stage that never
touches the receptor: `apply_property_filter`, `apply_admet_filter` and
`apply_structural_alert_filter` take a candidate list and a threshold
map, and nothing else. Until now the only way to reach them was
`dock2md run`/`dock`, both of which require a receptor and a docking
box -- so triaging a vendor library BEFORE a target is chosen (the point
at which this filtering is most useful, and cheapest) meant either
inventing a throwaway receptor or leaving the project's own, audited
filter definitions unused.

How this avoids becoming a second, divergent filter implementation
------------------------------------------------------------------
It reuses, unmodified: the config reader (`workflow_config.filters.
parse_filter_sections`, which the pipeline loader also calls), the
library reader (`discover_ligand_candidates`), the three `apply_*_filter`
functions, and the pipeline's own stage ORDER and `failure_stage`
vocabulary. Everything below this docstring is I/O -- discovery,
serialization, reporting. There is no filtering rule in this file, which
is the property that keeps the two entry points from drifting: a change
to what "PAINS" or "molecular_weight: {max: 500}" means has exactly one
place to be made.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import csv
import importlib.resources
import logging
from dataclasses import dataclass
from pathlib import Path
from typing import Optional

from .exceptions import Dock2MDError
from .ligand_preparer import (
    LigandCandidate,
    _cheap_canonical_smiles,
    apply_admet_filter_annotated,
    apply_property_filter,
    apply_structural_alert_filter,
    discover_ligand_candidates,
)
from .workflow_config.filters import FilterSections

logger = logging.getLogger(__name__)


class LibraryFilterError(Dock2MDError):
    """A standalone-filtering failure: bad input, unwritable output, or a
    survivor that cannot be serialized in the requested output format."""


SUMMARY_FIELDNAMES = (
    "candidate_index", "identifier", "original_format",
    "status", "failure_stage", "message",
)

#
# The pipeline writes its own rejections into interactions.summary.csv
# with these exact `failure_stage` values (see run_engine/coordinator.py).
# Reusing the strings verbatim -- rather than inventing prettier ones --
# is what lets a triage report and a run's summary be read, grepped and
# counted by the same downstream tooling.
#
STAGE_PROPERTY_FILTER = "property_filter"
STAGE_ADMET_PREDICTION = "admet_prediction"
STAGE_STRUCTURAL_ALERT = "structural_alert_filter"

_SMILES_SUFFIXES = {".smi", ".smiles"}
_TABLE_SUFFIXES = {".csv"}

_EXAMPLE_FILTER_CONFIG_RESOURCE = "filtering.yaml"


def write_example_filter_config(destination: Path, *, overwrite: bool = False) -> Path:
    """
    Copy the shipped, fully-commented `templates/filtering.yaml` to
    `destination` -- the starting point docs/USAGE.md's `filter` section
    has always told users to "copy and edit" without ever giving them a
    command that does the copying. Reads the SAME packaged resource
    `--filter-config`'s own docstrings point at (never a second, inline
    copy of the template text, which would drift from the real one the
    moment either changed independently), via the identical
    `importlib.resources` mechanism `project_init.py`/`md_project_init.py`
    already use for their own shipped YAML templates.
    """

    destination = Path(destination)
    if destination.exists() and not overwrite:
        raise LibraryFilterError(
            f"'{destination}' already exists -- pass --overwrite to replace it."
        )

    try:
        resource = importlib.resources.files("dock2md").joinpath(
            "templates", _EXAMPLE_FILTER_CONFIG_RESOURCE
        )
        text = resource.read_text(encoding="utf-8")
    except (FileNotFoundError, ModuleNotFoundError, OSError) as exc:
        raise LibraryFilterError(
            f"Missing package resource 'dock2md/templates/"
            f"{_EXAMPLE_FILTER_CONFIG_RESOURCE}' -- this Dock2MD "
            "installation appears incomplete or corrupted."
        ) from exc

    destination.parent.mkdir(parents=True, exist_ok=True)
    destination.write_text(text, encoding="utf-8")
    return destination
_SDF_SUFFIXES = {".sdf"}


@dataclass(frozen=True)
class LibraryFilterConfig:
    ligands: str
    output: Path
    filters: FilterSections
    summary_csv: Optional[Path] = None
    smiles_column: Optional[str] = None
    id_column: Optional[str] = None
    sheet: Optional[str] = None
    overwrite: bool = False


@dataclass(frozen=True)
class LibraryFilterResult:
    """
    The funnel, in the same shape and stage order the pipeline's own
    funnel reports -- discovered, then one count per filtering stage,
    then what survived. Counts are of COMPOUNDS, never poses; this
    command never docks anything.
    """

    discovered_compound_count: int
    property_filter_rejected_compound_count: int
    admet_prediction_rejected_compound_count: int
    structural_alert_rejected_compound_count: int
    passed_compound_count: int
    output_path: Path
    summary_path: Optional[Path]
    #
    # Filter-upgrade U1/U5. `flagged_compound_count` is None unless a
    # `flag`-mode ADMET endpoint is configured; flagged compounds are
    # INSIDE `passed_compound_count` (kept, never rejected). The other two
    # are subsets of the passed compounds too, and are shown only when
    # non-zero so an ordinary funnel is unchanged.
    #
    flagged_compound_count: Optional[int] = None
    invalid_smiles_compound_count: int = 0
    no_prediction_compound_count: int = 0

    def format_funnel(self) -> str:
        lines = [
            f"Discovered compounds:            {self.discovered_compound_count}",
            f"  rejected: property_filter      {self.property_filter_rejected_compound_count}",
            f"  rejected: admet_prediction     {self.admet_prediction_rejected_compound_count}",
            f"  rejected: structural_alert     {self.structural_alert_rejected_compound_count}",
            f"Passed:                          {self.passed_compound_count}",
        ]
        if self.flagged_compound_count is not None:
            lines.append(
                f"  of which flagged, not removed  {self.flagged_compound_count}"
            )
        if self.invalid_smiles_compound_count:
            lines.append(
                f"  of which invalid_smiles        {self.invalid_smiles_compound_count}"
                "  (unparseable, never filtered)"
            )
        if self.no_prediction_compound_count:
            lines.append(
                f"  of which no_prediction         {self.no_prediction_compound_count}"
                "  (missing ADMET value, never filtered on it)"
            )
        return "\n".join(lines)


class LibraryFilterEngine:
    """Runs one standalone filtering pass. One instance, one invocation."""

    def __init__(self, config: LibraryFilterConfig):
        self.config = config

    def run(self) -> LibraryFilterResult:
        config = self.config
        output_format = _resolve_output_format(config.output)
        self._check_outputs_writable()

        #
        # DD-056B's fail-fast preflight: an admet-configured invocation
        # must fail on a missing `admet-ai` BEFORE reading the library,
        # not after minutes of discovery on a 100k-compound file.
        #
        if config.filters.admet_prediction_enabled:
            from .admet_backend import ensure_admet_available

            ensure_admet_available()

        candidates = discover_ligand_candidates(
            config.ligands, smiles_column=config.smiles_column,
            id_column=config.id_column, sheet=config.sheet,
        )
        logger.info("Discovered %d ligand candidate(s).", len(candidates))

        #
        # Same three stages, in the same order, on the same survivor
        # sublists as run_engine/coordinator.py -- including the
        # local-index-back-to-original-index remap after each stage, so
        # `candidate_index` in the report always means "position in the
        # discovered library", exactly as it does in a run's summary CSV.
        #
        passed, property_rejections = apply_property_filter(
            candidates, config.filters.property_filter_thresholds,
        )

        survivors = [candidates[index] for index in passed]
        admet_outcome = apply_admet_filter_annotated(
            survivors, config.filters.admet_endpoint_thresholds,
            config.filters.admet_endpoint_modes,
        )
        admet_passed_local = admet_outcome.passed
        admet_rejections_local = admet_outcome.rejections
        # local (survivor-sublist) index -> original library index
        admet_values = {
            passed[local]: values for local, values in admet_outcome.values.items()
        }
        admet_flags = {
            passed[local]: flags for local, flags in admet_outcome.flags.items()
        }
        no_prediction = {passed[local] for local in admet_outcome.no_prediction}
        flagged = {passed[local] for local in admet_outcome.flagged}
        admet_rejections = [
            (passed[local], message) for local, message in admet_rejections_local
        ]
        passed = [passed[local] for local in admet_passed_local]

        alert_survivors = [candidates[index] for index in passed]
        alert_passed_local, alert_rejections_local = apply_structural_alert_filter(
            alert_survivors, config.filters.structural_alert_catalogs,
        )
        alert_rejections = [
            (passed[local], message) for local, message in alert_rejections_local
        ]
        passed = [passed[local] for local in alert_passed_local]

        # "of which" counts are subsets of the FINAL survivors: a flagged or
        # value-less compound that a later stage rejected is not a survivor.
        flagged &= set(passed)
        no_prediction &= set(passed)
        invalid_smiles = {
            index for index in passed
            if _cheap_canonical_smiles(candidates[index]) is None
        }

        written = _write_survivors(
            [candidates[index] for index in passed], config.output, output_format,
        )
        logger.info("Wrote %d surviving compound(s) to '%s'.", written, config.output)

        if config.summary_csv is not None:
            _write_summary(
                config.summary_csv, candidates, passed,
                {
                    STAGE_PROPERTY_FILTER: property_rejections,
                    STAGE_ADMET_PREDICTION: admet_rejections,
                    STAGE_STRUCTURAL_ALERT: alert_rejections,
                },
                admet_modes=config.filters.admet_endpoint_modes,
                admet_values=admet_values, admet_flags=admet_flags,
                invalid_smiles=invalid_smiles, no_prediction=no_prediction,
            )

        return LibraryFilterResult(
            discovered_compound_count=len(candidates),
            property_filter_rejected_compound_count=len(property_rejections),
            admet_prediction_rejected_compound_count=len(admet_rejections),
            structural_alert_rejected_compound_count=len(alert_rejections),
            passed_compound_count=len(passed),
            output_path=config.output,
            summary_path=config.summary_csv,
            flagged_compound_count=(
                len(flagged)
                if "flag" in config.filters.admet_endpoint_modes.values() else None
            ),
            invalid_smiles_compound_count=len(invalid_smiles),
            no_prediction_compound_count=len(no_prediction),
        )

    def _check_outputs_writable(self) -> None:
        config = self.config
        requested = [config.output]
        if config.summary_csv is not None:
            requested.append(config.summary_csv)
        if len(requested) == 2 and requested[0].resolve() == requested[1].resolve():
            raise LibraryFilterError(
                "-o and --summary point at the same file; the second write "
                "would destroy the first.",
                fix_suggestion="Give --summary its own path.",
            )
        existing = [path for path in requested if path.exists()]
        if existing and not config.overwrite:
            raise LibraryFilterError(
                "Refusing to overwrite existing output(s): "
                + ", ".join(f"'{path}'" for path in existing),
                fix_suggestion="Pass --overwrite, or choose different paths.",
            )


def _resolve_output_format(output: Path) -> str:
    suffix = output.suffix.lower()
    if suffix in _SMILES_SUFFIXES:
        return "smi"
    if suffix in _TABLE_SUFFIXES:
        return "csv"
    if suffix in _SDF_SUFFIXES:
        return "sdf"
    raise LibraryFilterError(
        f"Unsupported output extension '{output.suffix}' for '{output}'.",
        expected=".smi/.smiles, .csv, or .sdf",
        found=output.suffix or "(no extension)",
        fix_suggestion="Survivors are written as SMILES (.smi/.csv) or, when "
                       "every survivor came from a 3D record, as SDF (.sdf).",
    )


def _write_survivors(survivors: list[LigandCandidate], output: Path, output_format: str) -> int:
    """
    Survivors are written from the candidate's OWN chemistry -- the SDF
    record `discover_ligand_candidates` read, unaltered, or a SMILES
    re-canonicalized by the same `_cheap_canonical_smiles` the
    duplicate-integrity pass uses. Nothing here embeds, protonates or
    re-optimizes: triage must hand back the library it was given minus
    the rejects, never a silently regenerated version of it, which is
    also why an SDF output from a SMILES-only library is refused rather
    than satisfied with invented coordinates.
    """

    output.parent.mkdir(parents=True, exist_ok=True)

    if output_format == "sdf":
        missing = [c.identifier for c in survivors if c.sdf_block is None]
        if missing:
            shown = ", ".join(missing[:5]) + ("..." if len(missing) > 5 else "")
            raise LibraryFilterError(
                f"{len(missing)} surviving compound(s) carry no 3D record and "
                f"cannot be written to SDF: {shown}",
                fix_suggestion="Write to .smi or .csv instead -- an SDF output "
                               "requires an SDF/MOL2 input, since Dock2MD will "
                               "not invent coordinates during triage.",
            )
        with output.open("w", encoding="utf-8") as handle:
            for candidate in survivors:
                block = candidate.sdf_block
                handle.write(block if block.endswith("\n") else block + "\n")
                if not block.rstrip("\n").endswith("$$$$"):
                    handle.write("$$$$\n")
        return len(survivors)

    rows: list[tuple[str, str]] = []
    unwritable: list[str] = []
    for candidate in survivors:
        raw_smiles = candidate.smiles.strip() if candidate.smiles is not None else ""
        smiles = raw_smiles or _cheap_canonical_smiles(candidate)
        if not smiles:
            if output_format == "csv" and candidate.smiles is not None:
                # CSV preserves a blank SMILES cell without shifting the
                # identifier column, so downstream `prepare()` still sees
                # the per-row blank-SMILES failure (DD-045 / DD-502).
                rows.append(("", candidate.identifier))
                continue
            unwritable.append(candidate.identifier)
            continue
        rows.append((smiles, candidate.identifier))
    if unwritable:
        shown = ", ".join(unwritable[:5]) + ("..." if len(unwritable) > 5 else "")
        raise LibraryFilterError(
            f"{len(unwritable)} surviving compound(s) carry blank or unconvertible "
            f"SMILES and cannot be written to .{output_format}: {shown}",
            fix_suggestion="These records survived filtering because an "
                           "unparseable or blank candidate is a PREPARATION failure, not a "
                           "filter rejection -- write to .csv (for blank SMILES) or .sdf "
                           "(for 3D records) to keep them verbatim, or fix the offending records.",
        )

    if output_format == "smi":
        with output.open("w", encoding="utf-8") as handle:
            for smiles, identifier in rows:
                handle.write(f"{smiles}\t{identifier}\n")
    else:
        with output.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.writer(handle)
            writer.writerow(["identifier", "smiles"])
            for smiles, identifier in rows:
                writer.writerow([identifier, smiles])
    return len(rows)


def _write_summary(
    path: Path,
    candidates: list[LigandCandidate],
    passed: list[int],
    rejections_by_stage: dict[str, list[tuple[int, str]]],
    *,
    admet_modes: Optional[dict[str, str]] = None,
    admet_values: Optional[dict[int, dict[str, float]]] = None,
    admet_flags: Optional[dict[int, dict[str, bool]]] = None,
    invalid_smiles: Optional[set[int]] = None,
    no_prediction: Optional[set[int]] = None,
) -> None:
    """
    One row per DISCOVERED compound -- never only the rejects. DD-055's
    "never a silent drop" rule is what makes a triage report auditable:
    a compound missing from the survivor file must be findable here,
    with the descriptor and the observed-vs-threshold comparison that
    removed it, and a compound that survived must be visibly present
    rather than merely absent from a reject list.
    """

    path.parent.mkdir(parents=True, exist_ok=True)
    rejection_index: dict[int, tuple[str, str]] = {}
    for stage, rejections in rejections_by_stage.items():
        for index, message in rejections:
            rejection_index[index] = (stage, message)
    passed_set = set(passed)
    invalid_smiles = invalid_smiles or set()
    no_prediction = no_prediction or set()
    modes = admet_modes or {}
    admet_values = admet_values or {}
    admet_flags = admet_flags or {}

    #
    # Extra columns exist ONLY when a non-hard ADMET mode is configured,
    # so every existing config keeps a byte-identical header.
    #
    extra_columns: list[str] = []
    for endpoint in modes:
        extra_columns += [f"{endpoint}_value", f"{endpoint}_pass"]

    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=[*SUMMARY_FIELDNAMES, *extra_columns],
        )
        writer.writeheader()
        for index, candidate in enumerate(candidates):
            stage, message = rejection_index.get(index, ("", ""))
            #
            # A compound that could not be parsed passes every filter by
            # design (DD-055A) and keeps status "passed"; say so in the
            # message instead of leaving a bare "passed" that implies it
            # was evaluated.
            #
            if not message and index in invalid_smiles:
                message = "unparseable structure: not evaluated by any filter"
            elif not message and index in no_prediction:
                message = "missing ADMET value for a configured endpoint: not filtered on it"
            row = {
                "candidate_index": index,
                "identifier": candidate.identifier,
                "original_format": candidate.original_format,
                "status": "passed" if index in passed_set else "filtered",
                "failure_stage": stage,
                "message": message,
            }
            values = admet_values.get(index, {})
            flags = admet_flags.get(index, {})
            for endpoint in modes:
                if endpoint in values:
                    row[f"{endpoint}_value"] = f"{values[endpoint]:.4f}"
                if endpoint in flags:
                    row[f"{endpoint}_pass"] = "true" if flags[endpoint] else "false"
            writer.writerow(row)
