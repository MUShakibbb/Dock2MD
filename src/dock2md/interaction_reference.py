"""
interaction_reference.py

DD-204: score per-frame interaction occupancy against an EXTERNAL,
experimentally defined expected interaction set -- rather than against
the trajectory's own first frame.

Why this exists
---------------
`TrajectoryInteractionAnalyzer` compares each frame to a fixed reference
FRAME (`reference_frame=0`). That measures retention relative to where a
simulation happened to start, which is the minimised and equilibrated
model, not the experiment.

For a two-arm comparison this is not a weaker version of the right
measurement, it is a different one. If one arm's preparation shifts the
interaction pattern before dynamics begins, each arm is scored against
*its own* starting point, and both can report high retention while
retaining different sets -- an endpoint satisfied by an arm that
faithfully preserved the wrong structure.

This module does not detect anything. `TrajectoryInteractionAnalyzer`
remains the single source of truth for what exists in each frame; no new
PLIP calls are made and no parallel analysis path is introduced. All that
happens here is aggregation of what that analyzer already produced,
against a set someone wrote down in advance.

The four outcomes, and why the last one is mandatory
---------------------------------------------------
Every expected interaction lands in exactly one of:

* ``OBSERVED``       -- expected, and seen in at least one analysed frame;
* ``ABSENT``         -- expected, measurable, and never seen;
* ``NOT_MEASURABLE`` -- the partner atoms are not in the analysed system
  at all, so no statement about the interaction is possible;

and separately, interactions that were observed but never expected are
reported as ``unexpected`` rather than discarded.

``ABSENT`` and ``NOT_MEASURABLE`` must never be collapsed. A model that
is missing a residue reports every interaction to that residue at 0%
occupancy, which reads exactly like a scientific finding about the
residue and is in fact an artefact of the system. That confusion is the
companion failure to DD-203, and reporting a zero where the truth is "the
question could not be asked" would reintroduce it in the analysis layer
after DD-203 closed it in the construction layer.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import csv
from dataclasses import dataclass
from enum import Enum
from pathlib import Path
from typing import Iterable, Optional

from .exceptions import FingerprintDatasetError
from .fingerprint import KNOWN_INTERACTION_TYPES, canonical_atom_feature_key
from .trajectory_interactions import AtomResolvedObservation, TrajectoryInteractionResult

#
# An expected atom may be left unspecified. That is not laziness: a
# stacked ring is a genuine interaction between two whole ring systems,
# and naming one of its six atoms would be arbitrary. `*` says "any atom
# of this residue", and it is the ONLY wildcard -- residue identity,
# chain and interaction type are always explicit.
#
ANY_ATOM = "*"


class ExpectedOutcome(str, Enum):
    OBSERVED = "observed"
    ABSENT = "absent"
    NOT_MEASURABLE = "not_measurable"


@dataclass(frozen=True, slots=True)
class ExpectedInteraction:
    """
    One experimentally supported interaction, written down in advance.

    `label` is the caller's own name for it (`"H5"`, `"anchor"`), carried
    through to the report so a pre-registration and a result table can be
    read side by side without re-deriving which row is which.
    """

    label: str
    protein_chain: str
    protein_resname: str
    protein_resnum: int
    protein_atom: str
    ligand_atom: str
    interaction_type: str

    def __post_init__(self) -> None:
        if not self.label.strip():
            raise FingerprintDatasetError(
                "Every expected interaction needs a label -- it is how the "
                "result table is read against the document that declared it.",
            )
        if self.interaction_type not in KNOWN_INTERACTION_TYPES:
            raise FingerprintDatasetError(
                f"Expected interaction {self.label!r} has unrecognized "
                f"interaction_type {self.interaction_type!r}. Expected one "
                f"of: {sorted(KNOWN_INTERACTION_TYPES)}.",
            )

    @property
    def residue_key(self) -> str:
        chain = (self.protein_chain or "").strip().upper()
        return f"{chain}:{self.protein_resname.upper()}{self.protein_resnum}"

    @property
    def feature_key(self) -> str:
        return canonical_atom_feature_key(
            self.protein_chain, self.protein_resname, self.protein_resnum,
            self.protein_atom, self.ligand_atom, self.interaction_type,
        )

    def matches(self, observation: AtomResolvedObservation) -> bool:
        if self.interaction_type != observation.interaction_type:
            return False
        if (self.protein_chain or "").strip().upper() != (
            (observation.protein_chain or "").strip().upper()
        ):
            return False
        if self.protein_resname.upper() != observation.protein_resname.upper():
            return False
        if int(self.protein_resnum) != int(observation.protein_resnum):
            return False
        if self.protein_atom != ANY_ATOM:
            if self.protein_atom.upper() not in observation.protein_atoms:
                return False
        if self.ligand_atom != ANY_ATOM:
            if self.ligand_atom.upper() not in observation.ligand_atoms:
                return False
        return True


@dataclass(frozen=True, slots=True)
class ExpectedInteractionSet:
    """
    The expected set, plus where it came from.

    `source` is required and free-text: it is meant to carry the
    provenance of the claim (a document name, a commit, a citation), so a
    report can never be read without knowing what defined it.
    """

    source: str
    interactions: tuple[ExpectedInteraction, ...]

    def __post_init__(self) -> None:
        if not self.source.strip():
            raise FingerprintDatasetError(
                "An expected interaction set must state its source -- what "
                "defined this set is part of the result, not metadata.",
            )
        if not self.interactions:
            raise FingerprintDatasetError(
                "An expected interaction set must not be empty.",
            )
        labels = [i.label for i in self.interactions]
        duplicates = sorted({lbl for lbl in labels if labels.count(lbl) > 1})
        if duplicates:
            raise FingerprintDatasetError(
                f"Duplicate expected-interaction label(s): {', '.join(duplicates)}.",
            )

    @classmethod
    def from_mapping(cls, document: dict) -> "ExpectedInteractionSet":
        if not isinstance(document, dict):
            raise FingerprintDatasetError(
                "An expected interaction set must be a mapping with 'source' "
                "and 'interactions'.",
            )
        unknown = set(document) - {"source", "interactions"}
        if unknown:
            raise FingerprintDatasetError(
                f"Unknown key(s) in expected interaction set: "
                f"{', '.join(sorted(unknown))}.",
            )
        raw = document.get("interactions")
        if not isinstance(raw, list) or not raw:
            raise FingerprintDatasetError(
                "'interactions' must be a non-empty list.",
            )

        allowed = {
            "label", "protein_chain", "protein_resname", "protein_resnum",
            "protein_atom", "ligand_atom", "interaction_type",
        }
        required = allowed - {"protein_atom", "ligand_atom"}
        entries: list[ExpectedInteraction] = []
        for index, item in enumerate(raw, start=1):
            if not isinstance(item, dict):
                raise FingerprintDatasetError(
                    f"Expected interaction #{index} must be a mapping.",
                )
            extra = set(item) - allowed
            if extra:
                raise FingerprintDatasetError(
                    f"Expected interaction #{index} has unknown key(s): "
                    f"{', '.join(sorted(extra))}.",
                )
            missing = sorted(required - set(item))
            if missing:
                raise FingerprintDatasetError(
                    f"Expected interaction #{index} is missing: "
                    f"{', '.join(missing)}.",
                )
            entries.append(
                ExpectedInteraction(
                    label=str(item["label"]).strip(),
                    protein_chain=str(item["protein_chain"]).strip(),
                    protein_resname=str(item["protein_resname"]).strip(),
                    protein_resnum=int(item["protein_resnum"]),
                    protein_atom=str(item.get("protein_atom", ANY_ATOM)).strip(),
                    ligand_atom=str(item.get("ligand_atom", ANY_ATOM)).strip(),
                    interaction_type=str(item["interaction_type"]).strip(),
                ),
            )
        return cls(source=str(document.get("source", "")), interactions=tuple(entries))

    @classmethod
    def from_yaml(cls, path: Path) -> "ExpectedInteractionSet":
        import yaml

        path = Path(path)
        if not path.is_file():
            raise FingerprintDatasetError(
                f"Expected interaction set not found: '{path}'.",
            )
        return cls.from_mapping(yaml.safe_load(path.read_text(encoding="utf-8")))


@dataclass(frozen=True, slots=True)
class ExpectedInteractionOccupancy:
    """One expected interaction's verdict."""

    label: str
    feature_key: str
    outcome: ExpectedOutcome
    frame_count: int
    occupancy_fraction: Optional[float]
    note: str = ""


@dataclass(frozen=True, slots=True)
class UnexpectedInteraction:
    """Observed, but not in the expected set."""

    feature_key: str
    frame_count: int
    occupancy_fraction: float


@dataclass(frozen=True, slots=True)
class ReferenceOccupancyReport:
    source: str
    total_frames: int
    expected: tuple[ExpectedInteractionOccupancy, ...]
    unexpected: tuple[UnexpectedInteraction, ...]

    @property
    def observed(self):
        return tuple(e for e in self.expected if e.outcome is ExpectedOutcome.OBSERVED)

    @property
    def absent(self):
        return tuple(e for e in self.expected if e.outcome is ExpectedOutcome.ABSENT)

    @property
    def not_measurable(self):
        return tuple(
            e for e in self.expected if e.outcome is ExpectedOutcome.NOT_MEASURABLE
        )


def _observation_key(observation: AtomResolvedObservation) -> str:
    return canonical_atom_feature_key(
        observation.protein_chain, observation.protein_resname,
        observation.protein_resnum,
        "+".join(sorted(observation.protein_atoms)) or ANY_ATOM,
        "+".join(sorted(observation.ligand_atoms)) or ANY_ATOM,
        observation.interaction_type,
    )


def _measurable(expected: ExpectedInteraction, system_atoms: frozenset[str]) -> bool:
    """
    Is the question even askable of this system?

    With no recorded system inventory the honest answer is "unknown", and
    the honest reporting choice is to treat it as measurable rather than
    invent a NOT_MEASURABLE verdict from missing evidence -- an empty
    inventory means nothing was recorded, not that nothing exists.
    """

    if not system_atoms:
        return True
    residue = expected.residue_key
    if expected.protein_atom == ANY_ATOM:
        prefix = f"{residue}:"
        return any(atom.startswith(prefix) for atom in system_atoms)
    return f"{residue}:{expected.protein_atom.upper()}" in system_atoms


def score_against_reference(
    result: TrajectoryInteractionResult,
    expected_set: ExpectedInteractionSet,
    *,
    frame_indices: Optional[Iterable[int]] = None,
) -> ReferenceOccupancyReport:
    """
    Occupancy of each expected interaction over the analysed frames.

    `frame_indices` restricts scoring to a window -- the discard of an
    equilibration period is a property of the analysis, not of the
    detector, so it belongs here rather than in the analyzer.
    """

    if not result.atom_observations:
        raise FingerprintDatasetError(
            "This result carries no atom-resolved observations, so it cannot "
            "be scored against an expected set. It was produced before "
            "DD-204, or by a path that does not record them.",
        )

    if frame_indices is None:
        frames = [i for i in result.frame_indices if i in result.atom_observations]
    else:
        frames = []
        for index in frame_indices:
            if index not in result.atom_observations:
                raise FingerprintDatasetError(
                    f"Frame {index} was not analysed, so it cannot be scored.",
                )
            frames.append(index)
    total = len(frames)
    if total == 0:
        raise FingerprintDatasetError("No frames selected for scoring.")

    entries: list[ExpectedInteractionOccupancy] = []
    matched_keys: set[str] = set()

    for expected in expected_set.interactions:
        if not _measurable(expected, result.system_atoms):
            entries.append(
                ExpectedInteractionOccupancy(
                    label=expected.label, feature_key=expected.feature_key,
                    outcome=ExpectedOutcome.NOT_MEASURABLE,
                    frame_count=0, occupancy_fraction=None,
                    note=(
                        f"{expected.residue_key}"
                        f"{'' if expected.protein_atom == ANY_ATOM else ':' + expected.protein_atom}"
                        " is not present in the analysed system -- no "
                        "occupancy can be reported, and 0% would be wrong."
                    ),
                ),
            )
            continue

        count = 0
        for index in frames:
            hit = False
            for observation in result.atom_observations[index]:
                if expected.matches(observation):
                    hit = True
                    matched_keys.add(_observation_key(observation))
            if hit:
                count += 1

        entries.append(
            ExpectedInteractionOccupancy(
                label=expected.label, feature_key=expected.feature_key,
                outcome=(
                    ExpectedOutcome.OBSERVED if count else ExpectedOutcome.ABSENT
                ),
                frame_count=count, occupancy_fraction=count / total,
                note="" if count else (
                    "measurable in this system, and never observed"
                ),
            ),
        )

    unexpected_counts: dict[str, int] = {}
    for index in frames:
        seen_this_frame: set[str] = set()
        for observation in result.atom_observations[index]:
            key = _observation_key(observation)
            if key in matched_keys or key in seen_this_frame:
                continue
            seen_this_frame.add(key)
            unexpected_counts[key] = unexpected_counts.get(key, 0) + 1

    unexpected = tuple(
        UnexpectedInteraction(
            feature_key=key, frame_count=count, occupancy_fraction=count / total,
        )
        for key, count in sorted(
            unexpected_counts.items(), key=lambda kv: (-kv[1], kv[0]),
        )
    )

    return ReferenceOccupancyReport(
        source=expected_set.source, total_frames=total,
        expected=tuple(entries), unexpected=unexpected,
    )


def write_reference_occupancy_csv(
    report: ReferenceOccupancyReport, path: Path,
) -> None:
    """
    One row per expected interaction, then the unexpected ones.

    `occupancy_fraction` is deliberately EMPTY for a NOT_MEASURABLE row
    rather than 0. A zero in that column would be read as a measurement,
    and this row exists precisely to say that no measurement was possible.
    """

    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow([
            "label", "feature_key", "outcome", "frame_count", "total_frames",
            "occupancy_fraction", "note",
        ])
        for entry in report.expected:
            writer.writerow([
                entry.label, entry.feature_key, entry.outcome.value,
                entry.frame_count, report.total_frames,
                "" if entry.occupancy_fraction is None
                else f"{entry.occupancy_fraction:.6f}",
                entry.note,
            ])
        for item in report.unexpected:
            writer.writerow([
                "", item.feature_key, "unexpected", item.frame_count,
                report.total_frames, f"{item.occupancy_fraction:.6f}",
                "observed but not in the expected set",
            ])
