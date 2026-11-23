"""
interaction_dataset.py

Normalized interaction record model and streaming CSV output for
Dock2MD's `interactions` subsystem.

Responsibilities
----------------
* Define the normalized, long-format interaction record
* Define the per-compound processing summary record
* Stream both to CSV one compound at a time (never buffer the
  dataset in memory)
* Stream each interaction's 3D coordinates to a row-aligned sidecar
  CSV (DD-361), leaving the interaction CSV's own schema untouched

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import csv
import logging
import math
from dataclasses import dataclass
from pathlib import Path
from typing import ClassVar, Iterable, Optional

from .exceptions import WriterError
from .output_preflight import preflight_outputs

logger = logging.getLogger(__name__)


# Atom-id collections (for ring/group interactions with more than one
# contact atom) are serialized as sorted, ';'-joined integers -- a
# fixed, documented delimiter distinct from the ',' PLIP itself uses
# internally for the same kind of list, to avoid any ambiguity if a
# field is ever read back programmatically.
ATOM_ID_DELIMITER = ";"


def format_atom_ids(ids: Iterable[int]) -> str:
    """Deterministic serialization for an atom-id collection."""
    return ATOM_ID_DELIMITER.join(
        str(i) for i in sorted({int(i) for i in ids})
    )


# DD-361: a coordinate is an (x, y, z) point in Angstrom, in the frame
# of the file the interaction detector was given.
Coordinate = tuple[float, float, float]

# PDB coordinate precision. Single-atom contacts come back from PLIP at
# exactly this precision; group centres (a ring, a charged group) are
# means that carry float noise beyond it (40.248 arrives as
# 45.873000000000005), which would otherwise make the sidecar differ
# byte for byte between platforms for the same pose.
COORDINATE_DECIMALS = 3

# DD-361: the roles a ligand can have in an interaction. A closed
# vocabulary this project defines, so a typo cannot become a new
# pharmacophore feature type.
LIGAND_FEATURES = frozenset({
    "donor", "acceptor", "hydrophobic", "aromatic",
    "positive", "negative", "halogen", "metal",
})


def normalize_coordinate(value) -> Optional[Coordinate]:
    """
    One detector-reported point as three plain, rounded floats, or
    `None` when the detector reported no point at all. A point that is
    present but not three finite numbers is a detector contract change,
    so it raises rather than being written as a blank.
    """
    if value is None:
        return None
    try:
        x, y, z = (float(component) for component in value)
    except (TypeError, ValueError):
        raise WriterError(
            f"Interaction coordinate {value!r} is not an (x, y, z) point."
        ) from None
    if not all(math.isfinite(component) for component in (x, y, z)):
        raise WriterError(
            f"Interaction coordinate {value!r} is not finite."
        )
    return (
        round(x, COORDINATE_DECIMALS),
        round(y, COORDINATE_DECIMALS),
        round(z, COORDINATE_DECIMALS),
    )


# ==========================================================
# Interaction Record
# ==========================================================


@dataclass(slots=True)
class InteractionRecord:
    """
    One normalized protein-ligand interaction row.

    `distance`/`angle` are Optional: not every PLIP interaction
    category defines both (or either) -- see plip_runner.py's
    category-mapping documentation for exactly which categories
    populate which of these two fields, and why. Category-specific
    numbers that don't fit the common schema (e.g. a water bridge's
    second distance/angle, a salt bridge's charged-group name) are
    preserved verbatim in `details` rather than discarded.
    """

    identifier: str
    pose: int
    #
    # Generic docking-score provenance, replacing the former
    # Vina-only `vina_score` field/column (the second-engine
    # checkpoint's mandated schema migration -- see DD-020's
    # successor decision). All five are populated together from one
    # `DockingScore` object (or all `None` together if no score was
    # available) -- never partially filled.
    #
    docking_engine: Optional[str]
    score_name: Optional[str]
    score_value: Optional[float]
    score_direction: Optional[str]
    score_units: Optional[str]
    protein_chain: str
    protein_resname: str
    protein_resnum: int
    ligand_chain: str
    ligand_resname: str
    ligand_resnum: int
    interaction_type: str
    protein_atom_ids: str
    ligand_atom_ids: str
    distance: Optional[float]
    angle: Optional[float]
    #
    # No default: every newly generated record must explicitly state
    # its chemistry basis (see utils.ChemistryBasis) -- never silently
    # left blank. Declared here, ahead of the already-defaulted fields
    # below, purely to satisfy dataclass field-ordering rules; its CSV
    # column position (last, see FIELDNAMES) is independent of this.
    #
    chemistry_basis: str
    source: str = "PLIP"
    ligand_source: str = "unknown"
    details: str = ""
    #
    # DD-361: where the interaction is, not only what it is. The point
    # on each side that the detector measured `distance` between -- an
    # atom for a single-atom contact, the group centre for a ring or a
    # charged group -- in the frame of the file the detector was given.
    # `water_coords` is the bridging water of a water bridge and `None`
    # for every other type.
    #
    # Deliberately NOT in FIELDNAMES. interactions.csv's header is
    # compared exactly on resume and on reuse, so a new column there
    # would make every existing file unreadable; these go to the
    # row-aligned coordinates sidecar instead (COORDINATE_FIELDNAMES).
    # `None` means the detector assigned no point to that side, never
    # the origin.
    #
    ligand_coords: Optional[Coordinate] = None
    protein_coords: Optional[Coordinate] = None
    water_coords: Optional[Coordinate] = None
    #
    # DD-361: what the LIGAND contributes to the interaction, one of
    # LIGAND_FEATURES -- the role a pharmacophore feature at
    # `ligand_coords` would have. The detector decides it (PLIP's
    # protisdon/protispos/protcharged flags); it is stated here once
    # rather than left for every consumer to re-derive from `details`,
    # where a water bridge does not carry it at all. Blank when the
    # detector did not say.
    #
    ligand_feature: str = ""

    FIELDNAMES: ClassVar[tuple] = (
        "identifier", "pose",
        "docking_engine", "score_name", "score_value", "score_direction", "score_units",
        "protein_chain", "protein_resname", "protein_resnum",
        "ligand_chain", "ligand_resname", "ligand_resnum",
        "interaction_type", "protein_atom_ids", "ligand_atom_ids",
        "distance", "angle", "source", "ligand_source", "details",
        "chemistry_basis",
    )

    #
    # The sidecar repeats the columns that identify the interaction so
    # it can be read on its own, and is written one row per
    # interactions.csv row, in the same order.
    #
    COORDINATE_KEY_FIELDNAMES: ClassVar[tuple] = (
        "identifier", "pose",
        "protein_chain", "protein_resname", "protein_resnum",
        "ligand_chain", "ligand_resname", "ligand_resnum",
        "interaction_type", "protein_atom_ids", "ligand_atom_ids",
    )

    COORDINATE_FIELDNAMES: ClassVar[tuple] = (
        *COORDINATE_KEY_FIELDNAMES,
        "ligand_feature",
        "ligand_x", "ligand_y", "ligand_z",
        "protein_x", "protein_y", "protein_z",
        "water_x", "water_y", "water_z",
    )

    def to_row(self) -> dict:
        return {name: getattr(self, name) for name in self.FIELDNAMES}

    def to_coordinate_row(self) -> dict:
        row = {name: getattr(self, name) for name in self.COORDINATE_KEY_FIELDNAMES}
        if self.ligand_feature and self.ligand_feature not in LIGAND_FEATURES:
            raise WriterError(
                f"Unrecognized ligand_feature {self.ligand_feature!r}. "
                f"Expected one of: {sorted(LIGAND_FEATURES)}."
            )
        row["ligand_feature"] = self.ligand_feature
        for side in ("ligand", "protein", "water"):
            point = normalize_coordinate(getattr(self, f"{side}_coords"))
            for axis, component in zip("xyz", point or ("", "", "")):
                row[f"{side}_{axis}"] = component
        return row


# ==========================================================
# Processing Summary Record
# ==========================================================


@dataclass(slots=True)
class ProcessingSummaryRecord:
    """
    One row per compound/pose actually processed -- exactly one of
    "ok" (interactions found), "zero_interactions" (a valid PLIP run
    that legitimately found none), or "failed". This is the only
    place a zero-interaction result or a failure is represented; the
    main interaction CSV simply has no rows for that compound/pose
    rather than a fabricated placeholder row.
    """

    identifier: str
    pose: Optional[int]
    cid: Optional[int]
    ligand_source: str
    status: str
    interaction_count: int
    #
    # No default -- see InteractionRecord.chemistry_basis. Always
    # written, success or failure: it describes the analysis tier the
    # whole run used, not the outcome of any one compound.
    #
    chemistry_basis: str
    failure_stage: str = ""
    exception_type: str = ""
    message: str = ""
    #
    # Docking-derived, size-normalization provenance (DD-050 §1): the
    # representative pose's ligand heavy-atom count, persisted so a
    # downstream ranking layer can compute
    # `docking_score_per_heavy_atom = docking_score.value / heavy_atom_count`
    # from the run's own outputs. `None` when unknown for a compound
    # (e.g. a failed/zero-interaction row, or a legacy dataset predating
    # this column) -- a downstream metric is then `null` for that
    # compound only, never silently 0. NOT classical experimental ligand
    # efficiency (that uses experimental affinity Dock2MD never
    # measures). Appended last so existing summary-CSV readers
    # (`build_fingerprints`' DictReader ignores unknown columns) are
    # unaffected.
    #
    heavy_atom_count: Optional[int] = None
    #
    # DD-058E: the original candidate's position in the discovered
    # library (RunEngine's `filtered_indices`/`candidates` indexing) --
    # the canonical execution identity for resume, never `identifier`
    # (DD-045 permits duplicate identifiers with different chemistry at
    # different positions, so identifier alone cannot disambiguate
    # "already done" against a library containing duplicates). `None`
    # for rows written by `InteractionsEngine` (which has no candidate-
    # library concept at all, reading pre-existing docking output
    # instead) and for legacy datasets predating this column. Appended
    # last, same "existing DictReader-based readers unaffected by an
    # unknown trailing column" convention `heavy_atom_count` already
    # established.
    #
    candidate_index: Optional[int] = None
    #
    # M5: per-compound docking-score provenance, persisted so the
    # standalone `dock2md rank` can reconstruct the SAME ranked
    # population as the fused `run` pipeline -- including compounds that
    # docked, passed the score gate, but produced ZERO interactions
    # (those have no interaction rows to read a score from, and the old
    # summary schema had no score column, so `rank` silently dropped
    # them while `run` ranked them from memory). All five are populated
    # together from one `DockingScore` (or all `None` together when no
    # score was available -- failed/filtered/gated rows, or a legacy
    # dataset predating these columns) -- never partially filled,
    # mirroring `InteractionRecord`'s own score-provenance convention.
    # Declared AFTER `candidate_index` (as well as trailing in FIELDNAMES
    # below) so both the constructor signature and the CSV column order
    # are append-only: no positional construction -- keyword or CSV-column
    # order -- written against an older schema can shift meaning under
    # the new fields.
    #
    docking_engine: Optional[str] = None
    score_name: Optional[str] = None
    score_value: Optional[float] = None
    score_direction: Optional[str] = None
    score_units: Optional[str] = None
    #
    # M5 (GNINA): the representative pose's non-primary score terms
    # (e.g. GNINA's two non-primary REMARK terms alongside the primary
    # `DockingScore`), persisted as a JSON object string so `rank` can
    # rebuild `CompoundRankingRow.raw_scores` for zero-interaction
    # compounds too. `None`/empty when there are no non-primary terms
    # (non-GNINA engines, or a legacy dataset predating this column).
    # Same "unknown trailing column" convention as above.
    #
    raw_scores_json: Optional[str] = None
    #
    # DD-298: how far the DOCKED ligand is from the domain where Vina-family
    # engines are a reliable pose predictor (`docking_reliability.py`):
    # Meeko's active torsions (`TORSDOF`) read from the PDBQT the engine was
    # given, the ligand's longest heavy-atom span (Angstrom), and the named
    # doubts (`;`-separated, blank = none). `None`/blank for engines the
    # check does not apply to and for rows written by `interactions`, which
    # reads existing poses and never sees the prepared ligand. Diagnostic
    # only -- never read by ranking or by eligibility. Same append-only
    # trailing-column convention as above.
    #
    torsdof: Optional[int] = None
    ligand_span_a: Optional[float] = None
    docking_reliability_flags: str = ""

    FIELDNAMES: ClassVar[tuple] = (
        "identifier", "pose", "cid", "ligand_source", "status",
        "interaction_count", "failure_stage", "exception_type", "message",
        "chemistry_basis", "heavy_atom_count", "candidate_index",
        # M5: appended AFTER every pre-existing column (never
        # re-ordered), so a legacy reader's positional assumptions
        # cannot break -- only DictReader-based readers see these.
        "docking_engine", "score_name", "score_value", "score_direction",
        "score_units", "raw_scores_json",
        # DD-298: appended after every pre-existing column.
        "torsdof", "ligand_span_a", "docking_reliability_flags",
    )

    def to_row(self) -> dict:
        return {name: getattr(self, name) for name in self.FIELDNAMES}


# ==========================================================
# Streaming CSV Writer
# ==========================================================


class InteractionDatasetWriter:
    """
    Streams `InteractionRecord` rows to a master CSV and
    `ProcessingSummaryRecord` rows to a companion summary CSV, one
    compound at a time. Never holds the dataset in memory: each
    `write_records`/`write_summary` call is flushed immediately, so a
    crash mid-batch loses at most the in-flight compound, not
    everything already processed.

    DD-361: every `write_records` call also writes the same records'
    coordinates to `coordinates_path`, one row per interaction row and
    in the same order. `coordinates_path` is `None` only when a resume
    appends to a dataset that has no coordinates file (see
    `_open_for_resume`).
    """

    def __init__(self, csv_path: Path, overwrite: bool = False, resume: bool = False):
        self.csv_path = Path(csv_path)
        self.summary_path = self.derive_summary_path(self.csv_path)
        self.coordinates_path: Optional[Path] = self.derive_coordinates_path(self.csv_path)
        self._coordinates_file = None
        self._coordinates_writer = None

        #
        # DD-331: the per-run outcome tally the exit code is derived
        # from. Set before the `resume` branch below returns, so both
        # construction paths always have them. `summarized` counts every
        # compound/pose this writer was handed a summary row for;
        # `succeeded` counts those whose status was not "failed", so a
        # legitimate "zero_interactions" result (a valid PLIP run that
        # found nothing) counts as a success -- see
        # ProcessingSummaryRecord. Comparing against "failed" rather
        # than enumerating success statuses keeps a future status from
        # being misread as a failure.
        #
        self.summarized = 0
        self.succeeded = 0
        # F4 (review of 2026-11-12): of the `succeeded`, those removed by the score gate. Not a failure,
        # but not a pass either: `--strict` needs at least one compound that passed.
        self.gated = 0
        self.filtered = 0  # removed by the property / ADMET / structural-alert filters

        if resume:
            #
            # DD-058E: a genuine third preflight outcome, neither
            # "must not exist" nor "overwrite" (truncate) -- both files
            # are expected to exist, their headers are validated against
            # the CURRENT FIELDNAMES (never trusted blindly: a header
            # mismatch means a different Dock2MD schema wrote this file,
            # refuse rather than silently misparse), and new rows are
            # appended, never a duplicate header written.
            #
            # DD-133: `resume=True` now means "the resume decision has
            # already been made by validation.resolve_resume_decision" --
            # this class no longer decides anything about whether a
            # resume is permissible. What survives below is a caller-
            # contract guard (files must be there to append to) and the
            # SCHEMA check, which is a different rule from checkpoint
            # usability and still belongs here.
            #
            self._open_for_resume()
            return

        #
        # Both planned outputs validated together, before either file
        # is opened/truncated -- if the summary path already exists
        # but csv_path does not (or vice versa), this must fail before
        # csv_path is created. See output_preflight.py; also guards
        # against the (structurally impossible today, but defensively
        # checked) case of csv_path and summary_path colliding.
        #
        preflight_outputs(
            {
                "interactions": self.csv_path,
                "summary": self.summary_path,
                "interaction_coordinates": self.coordinates_path,
            },
            overwrite=overwrite,
        )

        self.csv_path.parent.mkdir(parents=True, exist_ok=True)

        self._csv_file = self.csv_path.open("w", newline="", encoding="utf-8")
        self._csv_writer = csv.DictWriter(
            self._csv_file, fieldnames=InteractionRecord.FIELDNAMES
        )
        self._csv_writer.writeheader()

        self._summary_file = self.summary_path.open("w", newline="", encoding="utf-8")
        self._summary_writer = csv.DictWriter(
            self._summary_file, fieldnames=ProcessingSummaryRecord.FIELDNAMES
        )
        self._summary_writer.writeheader()

        self._coordinates_file = self.coordinates_path.open("w", newline="", encoding="utf-8")
        self._coordinates_writer = csv.DictWriter(
            self._coordinates_file, fieldnames=InteractionRecord.COORDINATE_FIELDNAMES
        )
        self._coordinates_writer.writeheader()
        #
        # The headers must reach the disk now, not at the first interaction
        # row: a run that is killed before any compound produces one (a
        # dock-only run never does) would leave a zero-byte file, which
        # resume refuses as a header mismatch (issue #514). The summary file
        # is flushed per row already; these two were not.
        #
        self._csv_file.flush()
        self._summary_file.flush()
        self._coordinates_file.flush()

    def _open_for_resume(self) -> None:
        if not self.csv_path.exists() or not self.summary_path.exists():
            #
            # DD-133: unreachable through the pipeline -- a missing
            # output is classified `absent`/`unusable` by
            # validation.classify_checkpoint long before this point, and
            # `resume=True` is only ever passed once that classification
            # said `resumable`. Reaching here means this writer was
            # constructed directly with a resume the policy owner never
            # sanctioned, so the message says that rather than offering
            # resume advice this class is no longer entitled to give.
            #
            raise WriterError(
                f"Cannot append: one or both of '{self.csv_path}'/"
                f"'{self.summary_path}' do not exist. This writer was opened "
                "in resume mode, which requires an already-classified "
                "resumable checkpoint.",
                fix_suggestion=(
                    "Let validation.classify_checkpoint/resolve_resume_decision "
                    "decide whether a resume is possible instead of passing "
                    "resume=True directly."
                ),
            )

        self._validate_header(self.csv_path, InteractionRecord.FIELDNAMES, "interactions")
        self._validate_header(self.summary_path, ProcessingSummaryRecord.FIELDNAMES, "summary")
        if self.coordinates_path.exists():
            # Checked with the other two, before any file is opened.
            self._validate_header(
                self.coordinates_path, InteractionRecord.COORDINATE_FIELDNAMES,
                "interaction coordinates",
            )
        #
        # DD-492: before ANY file is opened for append, every existing output
        # must end on a complete, newline-terminated, well-shaped row. A file
        # cut mid-row (or complete but unterminated) would have the next row
        # glued onto it and the reader used to discard the result, losing
        # both. Refused with the bytes untouched. Imported here: `resume`
        # imports this module at load time.
        #
        from .resume import count_intact_csv_rows

        interactions_rows = count_intact_csv_rows(self.csv_path, "interactions")
        count_intact_csv_rows(self.summary_path, "summary")
        coords_rows = (
            count_intact_csv_rows(self.coordinates_path, "interaction coordinates")
            if self.coordinates_path.exists()
            else None
        )
        self._refuse_rows_without_summary()
        if coords_rows is not None and coords_rows != interactions_rows:
            raise WriterError(
                f"resume: '{self.csv_path}' ({interactions_rows} row(s)) and "
                f"'{self.coordinates_path}' ({coords_rows} row(s)) have "
                "mismatched row counts -- appending would permanently "
                "desynchronize interaction rows from their 3D coordinates.",
                fix_suggestion=(
                    "Start a fresh run (--overwrite / resume: 'never') so both "
                    "files are regenerated together."
                ),
            )

        self._csv_file = self.csv_path.open("a", newline="", encoding="utf-8")
        self._csv_writer = csv.DictWriter(
            self._csv_file, fieldnames=InteractionRecord.FIELDNAMES
        )

        self._summary_file = self.summary_path.open("a", newline="", encoding="utf-8")
        self._summary_writer = csv.DictWriter(
            self._summary_file, fieldnames=ProcessingSummaryRecord.FIELDNAMES
        )

        if not self.coordinates_path.exists():
            #
            # DD-361: the dataset being resumed was written without a
            # coordinates file (it predates one). Starting one now would
            # leave a file that silently lacks every compound already
            # processed and reads as complete, so none is written: an
            # absent file says "no coordinates" truthfully.
            #
            logger.warning(
                "resume: '%s' has no coordinates file, so none is written for "
                "this run -- a file started now would silently omit every "
                "compound already processed. Start a fresh run to get '%s'.",
                self.csv_path, self.coordinates_path.name,
            )
            self.coordinates_path = None
            return

        self._coordinates_file = self.coordinates_path.open("a", newline="", encoding="utf-8")
        self._coordinates_writer = csv.DictWriter(
            self._coordinates_file, fieldnames=InteractionRecord.COORDINATE_FIELDNAMES
        )

    def _refuse_rows_without_summary(self) -> None:
        """
        DD-414: refuse to append when a compound has rows but no summary row.

        A compound is written as its interaction rows, then their
        coordinates, then its summary row, and resume decides what is done
        from the summary alone (`resume.read_completed_candidates`). A run
        killed between the first two writes and the third left rows the
        resumed run did not count as done: it processed the compound again
        and appended its rows a second time, in both files, and nothing
        said so. Such rows are recognised by an identifier with no summary
        row other than "failed" (a failed compound writes no rows, so its
        rows can only come from a later attempt that was cut off); the
        resume stops before anything is appended, naming them.

        Matched on the identifier, not (identifier, pose): `run` writes
        every analysed pose's rows but one summary row, for the
        representative pose (DD-134, `run_engine/pipeline.py`), so with
        `poses_per_compound > 1` most rows have no summary row of their
        own pose. Rewriting the user's files to drop the rows was not
        chosen (DD-414 option 1): it would edit outputs in place and still
        miss an identifier listed twice in the library (DD-045), whose
        other copy has a summary row. That case is not detected here either.
        """

        with self.summary_path.open("r", newline="", encoding="utf-8") as handle:
            summarized = {
                (row.get("identifier") or "").strip()
                for row in csv.DictReader(handle)
                if (row.get("status") or "").strip() != "failed"
            }

        # DD-492: the coordinates file is checked as well as interactions.csv.
        # Normally it follows interactions.csv row for row, but a file that
        # was cut or edited can hold coordinate rows for a compound with no
        # summary row, and resuming would write that compound's coordinates
        # a second time.
        orphans: dict[str, int] = {}
        orphan_path = self.csv_path
        for candidate_path in (self.csv_path, self.coordinates_path):
            if candidate_path is None or not candidate_path.exists():
                continue
            with candidate_path.open("r", newline="", encoding="utf-8") as handle:
                for row in csv.DictReader(handle):
                    identifier = (row.get("identifier") or "").strip()
                    if identifier not in summarized:
                        orphans[identifier] = orphans.get(identifier, 0) + 1
            if orphans:
                orphan_path = candidate_path
                break

        if orphans:
            shown = ", ".join(
                f"'{identifier}' ({count} row(s))" for identifier, count in list(orphans.items())[:5]
            )
            more = f" and {len(orphans) - 5} more" if len(orphans) > 5 else ""
            raise WriterError(
                f"resume: '{orphan_path}' holds interaction rows for compound(s) with no "
                f"completed row in '{self.summary_path.name}': {shown}{more}. The previous run was "
                "stopped after writing these rows and before their summary row; "
                "resuming would process them again and write their rows twice.",
                fix_suggestion=(
                    "Start a fresh run (resume: 'never'), or remove those rows from "
                    f"'{self.csv_path.name}' and '{self.derive_coordinates_path(self.csv_path).name}' "
                    "before resuming."
                ),
            )

    @staticmethod
    def _validate_header(path: Path, expected_fieldnames: tuple, role: str) -> None:
        with path.open("r", newline="", encoding="utf-8") as handle:
            reader = csv.reader(handle)
            try:
                header = next(reader)
            except StopIteration:
                header = []
        if tuple(header) != tuple(expected_fieldnames):
            raise WriterError(
                f"resume: '{path}' ({role}) has a header that does not "
                f"match this Dock2MD version's expected columns -- refusing "
                "to resume against a file written by an incompatible "
                "schema. Expected: "
                f"{list(expected_fieldnames)}. Found: {header}.",
                fix_suggestion=(
                    "This usually means the file was written by a "
                    "different Dock2MD version. Start a fresh run "
                    "(resume: 'never') instead."
                ),
            )

    @staticmethod
    def derive_summary_path(csv_path: Path) -> Path:
        """
        The one source of truth for the summary-CSV naming rule --
        callers that need to know a summary path *before* constructing
        a writer (e.g. `screen`'s upfront preflight) call this rather
        than re-deriving the ".summary" convention independently.
        """

        return csv_path.with_suffix(".summary" + csv_path.suffix)

    @staticmethod
    def derive_coordinates_path(csv_path: Path) -> Path:
        """
        DD-361: the one source of truth for the coordinates-CSV naming
        rule (`interactions.csv` -> `interactions.coordinates.csv`),
        for the same reason `derive_summary_path` is.
        """

        return csv_path.with_suffix(".coordinates" + csv_path.suffix)

    def write_records(self, records: list[InteractionRecord]) -> None:
        #
        # Coordinate rows are built first: a malformed point raises
        # before either file gains a row, so the two never disagree
        # about how many interactions a compound has.
        #
        coordinate_rows = (
            [record.to_coordinate_row() for record in records]
            if self._coordinates_writer is not None else []
        )
        for record in records:
            self._csv_writer.writerow(record.to_row())
        self._csv_file.flush()
        if self._coordinates_writer is not None:
            self._coordinates_writer.writerows(coordinate_rows)
            self._coordinates_file.flush()

    def write_summary(self, record: ProcessingSummaryRecord) -> None:
        self._summary_writer.writerow(record.to_row())
        self._summary_file.flush()
        # DD-331: see the counters' definition in __init__.
        self.summarized += 1
        if record.status != "failed":
            self.succeeded += 1
        if record.status == "gated":
            self.gated += 1
        if record.status == "filtered":
            self.filtered += 1

    def close(self) -> None:
        self._csv_file.close()
        self._summary_file.close()
        if self._coordinates_file is not None:
            self._coordinates_file.close()

    def __enter__(self) -> "InteractionDatasetWriter":
        return self

    def __exit__(self, *exc_info) -> None:
        self.close()
