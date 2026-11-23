"""
report.py

DD-084B/DD-084D: `Report`, the reporting subsystem's own domain
model, plus `build_report()` (composition) and JSON serialization
(the canonical, lossless persisted artifact). No renderer logic
(`DD-084C`), no workflow integration (`DD-084D`'s remaining scope),
no producer changes -- this module is exactly and only DD-084B's
domain model made real.

Composition, not ownership (DD-084B)
-------------------------------------------------------------------
`Report` does not embed `RunManifest` -- it is built FROM `RunManifest`,
an `Optional[AnalysisResult]`, and a caller-supplied `identifier` (see
`build_report()`), and keeps only `run_manifest_path` (a pointer) plus
a curated, explicit set of fields extracted at construction time.
`ligand_parameterization`/`solvation`/`protocol` intentionally carry
`RunManifest.md_stage`'s own existing representation unchanged (an
anti-corruption layer, not a redefinition -- DD-084B's own explicit
scope boundary). `protocol` is `MDStageDetail.derived_parameters`
specifically -- DD-084B's own text named the field conceptually
("protocol") without pinning it to a literal `MDStageDetail` attribute
name; this is that mapping, made concrete here.

Serialization: a bounded, internal codec, not a framework
-------------------------------------------------------------------
`AnalysisRecord.result` nests one of five real, closed-set analysis
dataclasses (`RMSDSeries` through `TrajectoryInteractionResult`), the
last of which nests further real dataclasses of its own
(`InteractionFingerprint`, `RetentionComparison`, `CategoryRetention`)
carrying `frozenset`/`dict[int, ...]` fields JSON cannot represent
natively. Rather than hand-write an encode/decode pair per concrete
type, `_encode`/`_decode` are one small, private, recursive codec
driven by ordinary Python type hints (`dataclasses.fields()` +
`typing.get_type_hints()`), supporting exactly the container shapes
this codebase's dataclasses actually use today: dataclass, `Optional`,
a closed dataclass `Union` (disambiguated via an embedded
`__dataclass__` marker, since JSON carries no type information of its
own), `dict`, `frozenset`, `tuple`, `list`, `Enum`, and primitives.
Nothing else is supported -- no arbitrary-object fallback, no plugin
registration, no schema-migration logic. This is strictly an
implementation detail of `Report.to_dict()`/`.from_dict()`; it knows
nothing about `Report`, `AnalysisRecord`, or any other type defined in
this module specifically, and is not part of this subsystem's public
API. Object reconstruction always goes through each dataclass's own
real constructor (never bypasses `__post_init__`), so invariants like
`InteractionFingerprint`'s `feature_policy_id`/`feature_policy` hash
check are re-verified on every `from_dict()`, not merely trusted.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import dataclasses
import json
import typing
from dataclasses import dataclass, field
from datetime import datetime, timezone
from enum import Enum
from pathlib import Path
from typing import Any, Optional, Union

from . import __version__
from .analysis_engine import AnalysisResult
from .exceptions import ReportError
from .run_manifest import RunManifest
from .structural_analysis import RadiusOfGyrationSeries, RMSDSeries, RMSFProfile, SASASeries
from .trajectory_interactions import TrajectoryInteractionResult

# Bumped only when Report's own consumer-visible shape changes
# incompatibly -- independent of RunManifest.DOCK2MD_OUTPUT_SCHEMA_VERSION
# (DD-084B: Report and RunManifest are siblings, not parent/child; their
# schemas evolve independently).
REPORT_SCHEMA_VERSION = 1

_AnalysisRecordResult = Union[
    RMSDSeries, RMSFProfile, RadiusOfGyrationSeries, SASASeries, TrajectoryInteractionResult,
]


# ==========================================================
# Domain model (DD-084B)
# ==========================================================


@dataclass(frozen=True, slots=True)
class Provenance:
    """Cross-referenced, never re-captured (DD-084B) -- see `build_report()`."""

    produced_by: str
    tool: str
    tool_version: Optional[str] = None


@dataclass(frozen=True, slots=True)
class AnalysisRecord:
    """
    A result, not a rendering concept (DD-084B/DD-084C) -- `result` is
    whichever real `AnalysisEngine` capability dataclass produced it,
    nested whole, never flattened or summarized here.
    """

    result: _AnalysisRecordResult
    provenance: Provenance


@dataclass(frozen=True, slots=True)
class Warning:
    """
    Defined now, zero producers wired up (DD-084A/DD-084B) --
    `Report.warnings` stays `[]` until a separate, later, not-yet-
    numbered DD retrofits real structured-warning emission.
    """

    source_component: str
    message: str
    stage: Optional[str] = None


@dataclass(frozen=True, slots=True)
class Report:
    """
    The reporting subsystem's root object (DD-084B) -- represents a
    completed workflow, not merely a completed analysis (DD-084D).
    Constructed exactly once per workflow execution, only by
    `build_report()` (DD-084D's own orchestration-ownership rule);
    never assembled piecemeal by a renderer.
    """

    report_schema_version: int
    dock2md_version: str
    generated_at: str
    run_identifier: str
    run_manifest_path: str

    force_field_family: str
    gromacs_version: Optional[str]
    ligand_parameterization: Optional[dict]
    solvation: Optional[dict]
    protocol: Optional[dict]
    stage_status: Optional[dict]
    declared_net_charge: Optional[float]
    actual_net_charge: Optional[float]

    rmsd: Optional[AnalysisRecord] = None
    rmsf: Optional[AnalysisRecord] = None
    radius_of_gyration: Optional[AnalysisRecord] = None
    sasa: Optional[AnalysisRecord] = None
    interaction_persistence: Optional[AnalysisRecord] = None

    warnings: list[Warning] = field(default_factory=list)

    def to_dict(self) -> dict:
        return _encode(self)

    def write(self, path: Path) -> None:
        path = Path(path)
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open("w", encoding="utf-8") as handle:
            json.dump(self.to_dict(), handle, indent=2, sort_keys=True)
            handle.write("\n")

    @staticmethod
    def from_dict(payload: dict) -> "Report":
        return _decode(Report, payload)


# ==========================================================
# Composition (DD-084D) -- the one construction point
# ==========================================================


def build_report(
    identifier: str,
    manifest: RunManifest,
    analysis_result: Optional[AnalysisResult],
    run_manifest_path: Path,
) -> Report:
    """
    The sole `Report` constructor (DD-084D). Never knows *why*
    `analysis_result` is `None` (an `AnalysisError` the caller caught,
    a capability set that requested nothing, or any future non-error
    reason) -- that distinction belongs entirely to the orchestrator,
    never to this function. Does not write files, render anything, or
    inspect the filesystem; every value it needs is already an
    argument.

    `run_manifest_path` is not part of DD-084B/DD-084D's originally
    published signature -- a real, necessary addition found only while
    implementing this: `RunManifest` has no self-referential path field
    (it doesn't know where it was/will be written), so the pointer
    `Report.run_manifest_path` requires the caller to supply it
    explicitly, exactly the same way `identifier` already does.
    """

    if manifest.md_stage is None:
        raise ReportError(
            "Cannot build a Report: 'manifest.md_stage' is None -- "
            "this RunManifest does not describe an MD run.",
            fix_suggestion=(
                "Only call build_report() with a RunManifest produced by "
                "run_md_workflow() (i.e. one with a real MDStageDetail)."
            ),
        )
    md_stage = manifest.md_stage

    dependency_versions = (
        manifest.provenance.dependency_versions if manifest.provenance is not None else None
    ) or {}
    mdanalysis_version = dependency_versions.get("mdanalysis")
    plip_version = dependency_versions.get("plip")
    gromacs_version = md_stage.gromacs_version

    def _record(
        result: Optional[_AnalysisRecordResult], *, produced_by: str, tool: str, tool_version: Optional[str],
    ) -> Optional[AnalysisRecord]:
        if result is None:
            return None
        return AnalysisRecord(
            result=result, provenance=Provenance(produced_by=produced_by, tool=tool, tool_version=tool_version),
        )

    rmsd = rmsf = radius_of_gyration = sasa = interaction_persistence = None
    if analysis_result is not None:
        rmsd = _record(
            analysis_result.rmsd, produced_by="RMSDAnalyzer", tool="MDAnalysis", tool_version=mdanalysis_version,
        )
        rmsf = _record(
            analysis_result.rmsf, produced_by="RMSFAnalyzer", tool="MDAnalysis", tool_version=mdanalysis_version,
        )
        radius_of_gyration = _record(
            analysis_result.radius_of_gyration, produced_by="RadiusOfGyrationAnalyzer",
            tool="MDAnalysis", tool_version=mdanalysis_version,
        )
        sasa = _record(
            analysis_result.sasa, produced_by="SASAAnalyzer", tool="gmx sasa", tool_version=gromacs_version,
        )
        interaction_persistence = _record(
            analysis_result.interactions, produced_by="TrajectoryInteractionAnalyzer",
            tool="PLIP", tool_version=plip_version,
        )

    return Report(
        report_schema_version=REPORT_SCHEMA_VERSION,
        dock2md_version=__version__,
        generated_at=datetime.now(timezone.utc).isoformat(),
        run_identifier=identifier,
        run_manifest_path=str(run_manifest_path),
        force_field_family=md_stage.force_field_family,
        gromacs_version=gromacs_version,
        ligand_parameterization=md_stage.ligand_parameterization,
        solvation=md_stage.solvation,
        protocol=md_stage.derived_parameters,
        stage_status=md_stage.stage_status,
        declared_net_charge=md_stage.declared_net_charge,
        actual_net_charge=md_stage.actual_net_charge,
        rmsd=rmsd,
        rmsf=rmsf,
        radius_of_gyration=radius_of_gyration,
        sasa=sasa,
        interaction_persistence=interaction_persistence,
        warnings=[],
    )


# ==========================================================
# Private serialization codec (implementation detail only --
# see module docstring; not part of this subsystem's public API)
# ==========================================================

_DATACLASS_MARKER = "__dataclass__"


def _encode(value: Any) -> Any:
    if value is None:
        return None
    if dataclasses.is_dataclass(value) and not isinstance(value, type):
        payload: dict = {_DATACLASS_MARKER: type(value).__name__}
        for f in dataclasses.fields(value):
            payload[f.name] = _encode(getattr(value, f.name))
        return payload
    if isinstance(value, Enum):
        return value.value
    if isinstance(value, frozenset):
        return sorted(_encode(v) for v in value)
    if isinstance(value, dict):
        return {str(k): _encode(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_encode(v) for v in value]
    return value


def _decode(type_hint: Any, value: Any) -> Any:
    if value is None:
        return None

    origin = typing.get_origin(type_hint)

    if origin is Union:
        members = [a for a in typing.get_args(type_hint) if a is not type(None)]
        if len(members) == 1:
            return _decode(members[0], value)
        if isinstance(value, dict) and _DATACLASS_MARKER in value:
            marker = value[_DATACLASS_MARKER]
            for candidate in members:
                if dataclasses.is_dataclass(candidate) and candidate.__name__ == marker:
                    return _decode(candidate, value)
        raise ReportError(
            f"Cannot decode value for ambiguous type {type_hint!r}: no "
            f"matching '{_DATACLASS_MARKER}' marker found in {value!r}.",
        )

    if dataclasses.is_dataclass(type_hint):
        hints = typing.get_type_hints(type_hint)
        kwargs = {}
        for f in dataclasses.fields(type_hint):
            if f.name in value:
                kwargs[f.name] = _decode(hints[f.name], value[f.name])
        return type_hint(**kwargs)

    if origin is frozenset:
        (inner,) = typing.get_args(type_hint)
        return frozenset(_decode(inner, v) for v in value)

    if origin is dict:
        key_type, val_type = typing.get_args(type_hint)
        return {(int(k) if key_type is int else k): _decode(val_type, v) for k, v in value.items()}

    if origin is tuple:
        args = typing.get_args(type_hint)
        if len(args) == 2 and args[1] is Ellipsis:
            return tuple(_decode(args[0], v) for v in value)
        return tuple(_decode(a, v) for a, v in zip(args, value))

    if origin is list:
        (inner,) = typing.get_args(type_hint)
        return [_decode(inner, v) for v in value]

    if isinstance(type_hint, type) and issubclass(type_hint, Enum):
        return type_hint(value)

    return value
