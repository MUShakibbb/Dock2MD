"""
chembl_provenance.py

DD-161's reproducibility record for `dock2md chembl retrieve`: exactly
which query ran, against which ChEMBL release, when, and with what
result -- so a future user (or the same user, later) can tell why a
given compound entered the dataset without re-deriving it from the
raw ChEMBL response.

Mirrors `run_manifest.py`'s `_drop_none`/`asdict`-to-JSON idiom
directly rather than folding into `RunManifest` itself -- a ChEMBL
retrieval is not a docking/MD run and has its own funnel shape
(`ChemblFunnelCounts`, chembl_curation.py), not `FunnelCounts`'s
identity-level docking lifecycle.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import json
from dataclasses import asdict, dataclass, field
from datetime import datetime, timezone
from pathlib import Path
from typing import Optional

from .chembl_config import ChemblConfig
from .chembl_curation import ChemblFunnelCounts

CHEMBL_PROVENANCE_SCHEMA_VERSION = 1

# F-28: shown in the provenance JSON and the CLI summary whenever
# `activity.pchembl.minimum` is set, because the funnel cannot show it.
PCHEMBL_PREFILTER_NOTE = (
    "applied server-side by ChEMBL (pchembl_value__gte) before retrieval: "
    "records without a pChEMBL -- every '<'/'<=' record, and any invalid or "
    "non-standard-flagged one -- are excluded and not counted in the funnel"
)


def _drop_none(value):
    if isinstance(value, dict):
        return {k: _drop_none(v) for k, v in value.items() if v is not None}
    return value


@dataclass
class ChemblRetrievalProvenance:
    schema_version: int = CHEMBL_PROVENANCE_SCHEMA_VERSION
    retrieved_at_utc: Optional[str] = None
    chembl_db_version: Optional[str] = None
    chembl_release_date: Optional[str] = None
    #
    # The exact query as configured -- the validated fields, not just
    # the raw YAML, so a reader never has to re-parse `chembl.yaml`
    # to know what actually governed retrieval.
    #
    target_chembl_id: Optional[str] = None
    target_name: Optional[str] = None
    target_organism: Optional[str] = None
    target_type: Optional[str] = None
    activity_types: tuple[str, ...] = ()
    relation_allowed: tuple[str, ...] = ()
    threshold_value: Optional[float] = None
    threshold_unit: Optional[str] = None
    pchembl_minimum: Optional[float] = None
    # F-29: the `quality` and `assay` sections, echoed like `allow_salts` so
    # the funnel below can be reproduced from this file alone. The three
    # quality switches are always recorded (False is a setting, not an
    # absence); the assay fields are dropped when unset, which means "no
    # assay filter".
    quality_exclude_invalid: Optional[bool] = None
    quality_exclude_potential_duplicates: Optional[bool] = None
    quality_require_standard_flag: Optional[bool] = None
    assay_types: Optional[tuple[str, ...]] = None
    assay_confidence_score_min: Optional[float] = None
    # F-28: set only with `pchembl_minimum`. The minimum is applied by ChEMBL
    # itself (`pchembl_value__gte`), before Dock2MD sees a record, so what it
    # removed (every record without a pChEMBL: all "<"/"<=" ones, and any
    # invalid or non-standard-flagged one) is in none of the funnel counts below.
    pchembl_prefilter: Optional[str] = None
    require_structure: Optional[bool] = None
    # DD-260: whether salt forms were reduced to their largest fragment
    # (true) or rejected (false) -- it changes which actives get an SDF.
    allow_salts: Optional[bool] = None
    # DD-500: whether unspecified stereocentres/E-Z bonds warn or refuse.
    undefined_stereo: Optional[str] = None
    #
    # Funnel counts -- the "why did N compounds enter, M get rejected
    # and why" record (DD-161's own reproducibility requirement).
    #
    activities_retrieved: int = 0
    activities_qualifying: int = 0
    activities_rejected_by_reason: dict = field(default_factory=dict)
    molecules_considered: int = 0
    # Disjoint outcomes for a considered molecule -- retained XOR
    # excluded, never both (see `ChemblFunnelCounts`'s own docstring
    # for why this distinction was tightened after review).
    molecules_retained: int = 0
    molecules_excluded_by_reason: dict = field(default_factory=dict)
    # Of the RETAINED molecules, how many have an actual 3D SDF entry
    # vs. are metadata-only (and why) -- never conflated with exclusion.
    molecules_with_sdf: int = 0
    molecules_missing_sdf_by_reason: dict = field(default_factory=dict)
    # DD-286: subset of structure_preparation_failed that were DD-045 salts.
    molecules_salt_rejected: int = 0
    # DD-500: subset of structure_preparation_failed refused for unspecified stereo.
    molecules_undefined_stereo_rejected: int = 0
    #
    # Output artifacts this run produced.
    #
    sdf_path: Optional[str] = None
    metadata_csv_path: Optional[str] = None
    # DD-288: present only when `inactivity:` was enabled -- the config
    # echo, the inactive funnel, the discordant count and the files. Left
    # `None` (and so dropped from the JSON) otherwise, so an actives-only
    # run's provenance keeps exactly its previous shape.
    inactivity: Optional[dict] = None

    def write(self, path: Path) -> None:
        path = Path(path)
        path.parent.mkdir(parents=True, exist_ok=True)
        payload = _drop_none(asdict(self))
        with path.open("w", encoding="utf-8") as handle:
            json.dump(payload, handle, indent=2, sort_keys=True)
            handle.write("\n")


def capture_chembl_retrieval_provenance(
    config: ChemblConfig,
    target_record: dict,
    status: dict,
    funnel: ChemblFunnelCounts,
    *,
    sdf_path: Optional[Path] = None,
    metadata_csv_path: Optional[Path] = None,
    inactive_funnel: Optional[ChemblFunnelCounts] = None,
    discordant_molecules: int = 0,
    inactive_sdf_path: Optional[Path] = None,
    inactive_metadata_csv_path: Optional[Path] = None,
    discordant_csv_path: Optional[Path] = None,
) -> ChemblRetrievalProvenance:
    """
    Assemble the provenance record for one completed retrieval. Pure
    given its inputs except for the retrieval timestamp -- `status`
    and `target_record` are the caller's own already-fetched live
    ChEMBL responses, never re-fetched here.
    """

    inactivity = None
    if config.inactivity_enabled and inactive_funnel is not None:
        inactivity = {
            "relation_allowed": sorted(config.inactive_relation_allowed),
            "threshold_value": config.inactive_threshold_value,
            "threshold_unit": config.inactive_threshold_unit,
            "activities_retrieved": inactive_funnel.activities_retrieved,
            "activities_qualifying": inactive_funnel.activities_qualifying,
            "activities_rejected_by_reason": dict(inactive_funnel.activities_rejected_by_reason),
            "molecules_considered": inactive_funnel.molecules_considered,
            "molecules_retained": inactive_funnel.molecules_retained,
            "molecules_excluded_by_reason": dict(inactive_funnel.molecules_excluded_by_reason),
            "discordant": config.inactive_discordant,
            # F-27: the formats the inactive set was written in (its own
            # `inactivity.output.format`, else the inherited `output.format`).
            "output_formats": list(config.effective_inactive_output_formats),
            "discordant_molecules": discordant_molecules,
            "molecules_with_sdf": inactive_funnel.molecules_with_sdf,
            "molecules_missing_sdf_by_reason": dict(inactive_funnel.molecules_missing_sdf_by_reason),
            "molecules_salt_rejected": inactive_funnel.molecules_salt_rejected,
            "molecules_undefined_stereo_rejected": (
                inactive_funnel.molecules_undefined_stereo_rejected
            ),
            "sdf_path": str(inactive_sdf_path) if inactive_sdf_path else None,
            "metadata_csv_path": (
                str(inactive_metadata_csv_path) if inactive_metadata_csv_path else None
            ),
            "discordant_csv_path": str(discordant_csv_path) if discordant_csv_path else None,
        }

    return ChemblRetrievalProvenance(
        retrieved_at_utc=datetime.now(timezone.utc).isoformat(timespec="seconds"),
        chembl_db_version=status.get("chembl_db_version"),
        chembl_release_date=status.get("chembl_release_date"),
        target_chembl_id=config.target_chembl_id,
        target_name=target_record.get("pref_name"),
        target_organism=target_record.get("organism"),
        target_type=target_record.get("target_type"),
        activity_types=tuple(config.activity_types),
        relation_allowed=tuple(sorted(config.relation_allowed)),
        threshold_value=config.threshold_value,
        threshold_unit=config.threshold_unit,
        pchembl_minimum=config.pchembl_minimum,
        quality_exclude_invalid=config.quality_exclude_invalid,
        quality_exclude_potential_duplicates=config.quality_exclude_potential_duplicates,
        quality_require_standard_flag=config.quality_require_standard_flag,
        assay_types=tuple(config.assay_types) if config.assay_types is not None else None,
        assay_confidence_score_min=config.assay_confidence_score_min,
        pchembl_prefilter=(
            PCHEMBL_PREFILTER_NOTE if config.pchembl_minimum is not None else None
        ),
        require_structure=config.require_structure,
        allow_salts=config.allow_salts,
        undefined_stereo=config.undefined_stereo,
        activities_retrieved=funnel.activities_retrieved,
        activities_qualifying=funnel.activities_qualifying,
        activities_rejected_by_reason=dict(funnel.activities_rejected_by_reason),
        molecules_considered=funnel.molecules_considered,
        molecules_retained=funnel.molecules_retained,
        molecules_excluded_by_reason=dict(funnel.molecules_excluded_by_reason),
        molecules_with_sdf=funnel.molecules_with_sdf,
        molecules_missing_sdf_by_reason=dict(funnel.molecules_missing_sdf_by_reason),
        molecules_salt_rejected=funnel.molecules_salt_rejected,
        molecules_undefined_stereo_rejected=funnel.molecules_undefined_stereo_rejected,
        sdf_path=str(sdf_path) if sdf_path else None,
        metadata_csv_path=str(metadata_csv_path) if metadata_csv_path else None,
        inactivity=inactivity,
    )
