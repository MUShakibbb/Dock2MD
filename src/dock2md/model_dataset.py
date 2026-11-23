"""
model_dataset.py

DD-362: export a finished interaction dataset as a model-ready bundle.

Reads `interactions.csv` and its companions (`.summary.csv`, and
`.coordinates.csv` when present) and, optionally, ChEMBL activity
metadata from `dock2md chembl retrieve`, and writes one directory a
model builder can load directly:

* `compounds.csv`            one row per compound/pose: status, docking
                             score, and the activity label when given
* `features_binary.csv`      0/1 interaction-feature matrix
* `features_quality.csv`     the same matrix graded in [0, 1] by geometry
* `feature_schema.csv`       the column vocabulary, reusable on a later
                             dataset so two matrices share columns
* `pharmacophore_points.csv` one typed 3D point per interaction
* `dataset_manifest.json`    inputs, checksums, counts
* `DATASET_CARD.md`          what every column means and what the data
                             can and cannot support

Responsibilities
----------------
* Join what earlier commands already wrote. Nothing is re-docked,
  re-analysed or re-measured here.
* Refuse rather than guess wherever a join could silently go wrong.

This module trains nothing and selects no model. It exists because each
tool underneath (PLIP, the docking engine, ChEMBL) sees one stage only,
and the join across stages is what a user otherwise writes by hand.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import csv
import hashlib
import json
import logging
import math
import re
import shutil
import statistics
import tempfile
from dataclasses import dataclass, field
from pathlib import Path
from typing import Optional

from .exceptions import ModelDatasetError
from .fingerprint import (
    FeatureSchema,
    FeatureSpaceMode,
    canonical_feature_key,
    normalize_residue_number,
)
from .fingerprint_dataset import (
    build_fingerprints,
    read_feature_schema_csv,
    read_interaction_rows,
    read_summary_rows,
    write_feature_schema_csv,
)
from .geometry_quality import quality_within_range, scoring_distance
from .interaction_dataset import (
    LIGAND_FEATURES,
    InteractionDatasetWriter,
    InteractionRecord,
)
from .md_occupancy_join import join_md_runs, write_md_outputs
from .md_runs_discovery import discover_md_runs
from .output_preflight import preflight_outputs
from .pharmacophore_query import build_pharmacophore, pharmit_query, write_feature_table
from .constants import VERSION

logger = logging.getLogger(__name__)


OUTPUT_FILES = {
    "compounds": "compounds.csv",
    "features_binary": "features_binary.csv",
    "features_quality": "features_quality.csv",
    "feature_schema": "feature_schema.csv",
    "pharmacophore_points": "pharmacophore_points.csv",
    "manifest": "dataset_manifest.json",
    "card": "DATASET_CARD.md",
}
# Written only when asked for (DD-384 `--md-runs`, DD-385 `--pharmacophore`).
MD_OUTPUT_FILES = {
    "md_occupancy": "md_occupancy.csv",
    "features_md_occupancy": "features_md_occupancy.csv",
}
# Written when `--md-runs` names a folder (DD-401): the mapping it built.
MD_DISCOVERED_FILES = {"md_runs_resolved": "md_runs_resolved.csv"}
PHARMACOPHORE_OUTPUT_FILES = {
    "pharmacophore_query": "pharmacophore.json",
    "pharmacophore_features": "pharmacophore_features.csv",
}
MIN_PHARMACOPHORE_POPULATION = 3
# DD-417: Pharmit's search refuses a query with fewer switched-on points
# ("Require at least three pharmacophore points", seen with the local build).
PHARMIT_MIN_ENABLED_POINTS = 3


def _unsearchable_query_remedy(written: int, enabled: int, max_enabled: int) -> str:
    """DD-417: what to change, from which setting limited the query.

    Fewer than 3 written means too few features reached the support
    threshold, which only a lower `pharmacophore_min_support` changes; a
    `pharmacophore_max_enabled` below 3 caps the query whatever is written.
    Either or both can apply.
    """
    switched_off = written - enabled
    too_few_written = written < PHARMIT_MIN_ENABLED_POINTS
    capped = max_enabled < PHARMIT_MIN_ENABLED_POINTS
    if capped and not too_few_written:
        return (
            f"Switch more on in Pharmit from the {switched_off} written switched off, or export "
            f"again with `pharmacophore_max_enabled` of at least {PHARMIT_MIN_ENABLED_POINTS}."
        )
    if too_few_written and not capped:
        return (
            "No other feature reached the support threshold; export again with a lower "
            "`pharmacophore_min_support`."
        )
    return (
        f"Only {written} feature(s) reached the support threshold and `pharmacophore_max_enabled` "
        f"is {max_enabled}; export again with a lower `pharmacophore_min_support` and "
        f"`pharmacophore_max_enabled` of at least {PHARMIT_MIN_ENABLED_POINTS}."
    )

ACTIVE, INACTIVE, CONFLICT = "active", "inactive", "conflict"

COMPOUND_FIELDNAMES = (
    "identifier", "pose", "status", "in_feature_matrix",
    "interaction_count", "feature_count", "heavy_atom_count",
    "docking_engine", "score_name", "score_value", "score_direction", "score_units",
    "chemistry_basis", "ligand_source",
    "activity_class", "canonical_smiles",
    "pchembl_median", "pchembl_min", "pchembl_max",
    "n_activity_records", "n_pchembl_values",
    "activity_types", "n_assays", "n_documents",
    "smiles_source", "murcko_scaffold", "md_simulated",
    "representative",
)

SMILES_FROM_ACTIVITY_FILE = "activity_file"
SMILES_FROM_LIGAND_SDF = "ligand_sdf"


def _resolved_runs_text(discovered) -> str:
    """The runs file DD-401 built: the three columns `--md-runs` reads, plus
    the kept complex each run was matched to and its digest."""

    import io

    buffer = io.StringIO()
    writer = csv.writer(buffer, lineterminator="\n")
    writer.writerow(["identifier", "pose", "workspace", "complex_file", "complex_sha256"])
    for run in sorted(discovered, key=lambda r: (r.identifier, r.pose, str(r.workspace))):
        writer.writerow([run.identifier, run.pose, str(run.workspace), str(run.complex_file), run.complex_sha256])
    return buffer.getvalue()


def _sdf_header_title(sdf_path: Path) -> str:
    """Return the first-line molecule title of an SDF file ('' on empty/error)."""
    try:
        with sdf_path.open("r", encoding="utf-8", errors="ignore") as handle:
            return handle.readline().strip()
    except OSError:
        return ""


def _index_retained_ligand_sdfs(ligands_dir: Path) -> tuple[dict[str, Path], dict[str, list[Path]]]:
    """Index retained ligand SDFs once per export (supporting sanitized, collided, and sharded layouts)."""
    exact: dict[str, Path] = {}
    by_prefix: dict[str, list[Path]] = {}
    if not ligands_dir.is_dir():
        return exact, by_prefix
    for sdf_path in sorted(ligands_dir.rglob("*.sdf")):
        exact.setdefault(sdf_path.stem, sdf_path)
        collided_match = re.fullmatch(r"(.+)__(\d+)", sdf_path.stem)
        if collided_match is not None:
            by_prefix.setdefault(collided_match.group(1), []).append(sdf_path)
    return exact, by_prefix


def _resolve_ligand_sdf_path(
    ligands_dir: Path,
    identifier: str,
    sdf_index: Optional[tuple[dict[str, Path], dict[str, list[Path]]]] = None,
) -> Optional[Path]:
    direct = ligands_dir / f"{identifier}.sdf"
    if direct.is_file():
        return direct
    from .writer import sanitize_identifier_for_filesystem

    sanitized_case = sanitize_identifier_for_filesystem(identifier, lowercase=False)
    sanitized_lower = sanitize_identifier_for_filesystem(identifier)
    for stem in (sanitized_case, sanitized_lower):
        cand = ligands_dir / f"{stem}.sdf"
        if cand.is_file():
            return cand
    if sdf_index is not None:
        exact, by_prefix = sdf_index
        for stem in (identifier, sanitized_case, sanitized_lower):
            if stem in exact:
                return exact[stem]
        for stem in (identifier, sanitized_case, sanitized_lower):
            matches = by_prefix.get(stem, [])
            if not matches:
                continue
            for cand in matches:
                if _sdf_header_title(cand) == identifier:
                    return cand
            if len(matches) == 1 and _sdf_header_title(matches[0]) == "":
                return matches[0]
    return None


def _smiles_from_ligand_sdf(
    ligands_dir: Path,
    identifier: str,
    sdf_index: Optional[tuple[dict[str, Path], dict[str, list[Path]]]] = None,
) -> str:
    """RDKit canonical isomeric SMILES of the kept 3-D ligand SDF (flat,
    sanitized, collided, or sharded), or "" when absent or unparseable."""

    path = _resolve_ligand_sdf_path(ligands_dir, identifier, sdf_index=sdf_index)
    if path is None or not path.is_file():
        return ""
    from rdkit import Chem

    supplier = Chem.SDMolSupplier(str(path), removeHs=False)
    mol = next((m for m in supplier if m is not None), None)
    if mol is None:
        return ""
    Chem.AssignStereochemistryFrom3D(mol)
    return Chem.MolToSmiles(Chem.RemoveHs(mol))


def _murcko_scaffold(smiles: str) -> str:
    """Bemis-Murcko scaffold SMILES of `smiles` (DD-404), the grouping the
    card advises splitting on. "" when there is no SMILES, it does not
    parse, or the molecule has no ring."""

    if not smiles:
        return ""
    from rdkit import Chem
    from rdkit.Chem.Scaffolds import MurckoScaffold

    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return ""
    return Chem.MolToSmiles(MurckoScaffold.GetScaffoldForMol(mol))


def _potency_cutoffs(actives: Optional[Path], inactives: Optional[Path]) -> Optional[dict]:
    """The cutoffs that defined the labels, from the provenance JSON `dock2md
    chembl retrieve` writes beside its metadata CSVs (DD-404). None when no
    activity file was given or no such file is there."""

    for path in (actives, inactives):
        if path is None:
            continue
        name = Path(path).name
        for suffix in ("_chembl_inactives_metadata.csv", "_chembl_metadata.csv"):
            if name.endswith(suffix):
                candidate = Path(path).with_name(name[: -len(suffix)] + "_chembl_provenance.json")
                break
        else:
            continue
        if not candidate.is_file():
            continue
        try:
            record = json.loads(candidate.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            continue
        inactivity = record.get("inactivity") or {}
        cutoffs = {"source": candidate.name}
        if record.get("threshold_value") is not None:
            cutoffs["active"] = f"<= {record['threshold_value']:g} {record.get('threshold_unit') or ''}".strip()
        if record.get("pchembl_minimum") is not None:
            cutoffs["active_pchembl_minimum"] = record["pchembl_minimum"]
        if inactivity.get("threshold_value") is not None:
            cutoffs["inactive"] = (f">= {inactivity['threshold_value']:g} "
                                   f"{inactivity.get('threshold_unit') or ''}").strip()
        return cutoffs
    return None

POINT_FIELDNAMES = (
    "identifier", "pose", "feature_type", "x", "y", "z",
    "partner_x", "partner_y", "partner_z",
    "interaction_type", "feature_key",
    "protein_chain", "protein_resname", "protein_resnum",
    "distance", "quality",
)

_DEFAULT_LABEL_ID_COLUMNS = ("molecule_chembl_id", "identifier")
_DOCK2MD_TABLE_COLUMNS = frozenset({
    "status", "interaction_count", "interaction_type",
    "docking_engine", "feature_count", "in_feature_matrix",
    "feature_key", "occupancy_fraction",
})


def _require_regular_file(path: Path, role: str) -> Path:
    resolved = Path(path)
    if not resolved.exists():
        raise ModelDatasetError(f"{role} '{resolved}' does not exist.")
    if not resolved.is_file():
        raise ModelDatasetError(f"{role} '{resolved}' is a directory, not a regular file.")
    return resolved


# ==========================================================
# Activity labels
# ==========================================================


@dataclass
class ActivityLabel:
    """Every activity record one molecule has, reduced to one row."""

    activity_class: str
    smiles: str = ""
    pchembl: list[float] = field(default_factory=list)
    records: int = 0
    types: set[str] = field(default_factory=set)
    assays: set[str] = field(default_factory=set)
    documents: set[str] = field(default_factory=set)

    def as_columns(self) -> dict:
        #
        # The median is over ChEMBL's own pChEMBL values and nothing
        # else: a record ChEMBL gave no pChEMBL (a censored "<" value,
        # a non-molar unit) is counted in n_activity_records and never
        # converted here. min/max and the two counts are written beside
        # it so a reader can see when one number stands for a spread.
        #
        values = sorted(self.pchembl)
        return {
            "activity_class": self.activity_class,
            "canonical_smiles": self.smiles,
            "pchembl_median": round(statistics.median(values), 3) if values else "",
            "pchembl_min": values[0] if values else "",
            "pchembl_max": values[-1] if values else "",
            "n_activity_records": self.records,
            "n_pchembl_values": len(values),
            "activity_types": ";".join(sorted(self.types)),
            "n_assays": len(self.assays),
            "n_documents": len(self.documents),
        }


def _looks_like_dock2md_table(fieldnames: list[str]) -> bool:
    cols = set(fieldnames)
    return "identifier" in cols and "pose" in cols and (
        bool(_DOCK2MD_TABLE_COLUMNS & cols) or any(":" in col for col in fieldnames)
    )


def _resolve_label_id_column(
    path: Path, fieldnames: Optional[list[str]], label_id_column: Optional[str],
) -> str:
    """Resolve the identifier column name in one activity CSV (DD-503)."""

    available = ", ".join(fieldnames or ()) or "(empty)"
    if label_id_column is not None:
        if not isinstance(label_id_column, str) or not label_id_column.strip():
            raise ModelDatasetError("--label-id-column must be a non-empty column name.")
        column = label_id_column.strip()
        if fieldnames is None or column not in fieldnames:
            raise ModelDatasetError(
                f"Activity file '{path}' has no '{column}' column.",
                fix_suggestion=(
                    f"Available columns: {available}. Pass the column holding "
                    "compound identifiers via --label-id-column."
                ),
            )
        return column

    if fieldnames is not None:
        if "molecule_chembl_id" in fieldnames:
            return "molecule_chembl_id"
        if "identifier" in fieldnames:
            if _looks_like_dock2md_table(fieldnames):
                raise ModelDatasetError(
                    f"Activity file '{path}' looks like a Dock2MD pose/dataset table "
                    "(contains 'identifier' and 'pose'), not an activity CSV.",
                    fix_suggestion=(
                        f"Available columns: {available}. Pass an activity/label CSV, "
                        "or pass --label-id-column identifier if intentional."
                    ),
                )
            return "identifier"

    raise ModelDatasetError(
        f"Activity file '{path}' has no 'molecule_chembl_id' or 'identifier' column.",
        fix_suggestion=(
            f"Available columns: {available}. Pass a CSV with 'molecule_chembl_id' "
            "(e.g. from `dock2md chembl retrieve`) or 'identifier', or name your "
            "ID column explicitly with --label-id-column <column>."
        ),
    )


def _read_label_file(
    path: Path,
    activity_class: str,
    labels: dict[str, ActivityLabel],
    *,
    label_id_column: Optional[str] = None,
) -> tuple[set[str], str]:
    resolved = _require_regular_file(path, "Activity file")
    with resolved.open("r", newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle)
        if reader.fieldnames is not None:
            stripped = [col.strip() for col in reader.fieldnames]
            seen_cols: set[str] = set()
            dup_cols: list[str] = []
            for col in stripped:
                if col and col in seen_cols:
                    dup_cols.append(col)
                seen_cols.add(col)
            if dup_cols:
                raise ModelDatasetError(
                    f"Activity file '{resolved}' has duplicate column name(s) after "
                    f"whitespace trimming: {dup_cols}."
                )
            reader.fieldnames = stripped
        id_column = _resolve_label_id_column(resolved, reader.fieldnames, label_id_column)
        file_ids: set[str] = set()
        for line, row in enumerate(reader, start=2):
            molecule = (row.get(id_column) or "").strip()
            if not molecule:
                raise ModelDatasetError(
                    f"Activity file '{resolved}' line {line} has a blank "
                    f"'{id_column}'."
                )
            file_ids.add(molecule)
            label = labels.get(molecule)
            if label is None:
                label = labels[molecule] = ActivityLabel(activity_class)
            elif label.activity_class != activity_class:
                # In both files. Neither label is chosen for the user.
                label.activity_class = CONFLICT
            label.records += 1
            label.smiles = label.smiles or (row.get("canonical_smiles") or "").strip()
            raw = (row.get("pchembl_value") or "").strip()
            if raw:
                try:
                    pchembl = float(raw)
                except ValueError:
                    raise ModelDatasetError(
                        f"Activity file '{resolved}' line {line}: pchembl_value "
                        f"{raw!r} is not a number."
                    ) from None
                if not math.isfinite(pchembl):
                    raise ModelDatasetError(
                        f"Activity file '{resolved}' line {line}: pchembl_value "
                        f"{raw!r} is not a finite number."
                    )
                label.pchembl.append(pchembl)
            for column, bucket in (
                ("activity_type", label.types),
                ("assay_chembl_id", label.assays),
                ("document_chembl_id", label.documents),
            ):
                value = (row.get(column) or "").strip()
                if value:
                    bucket.add(value)
    return file_ids, id_column


def _read_activity_labels_with_details(
    actives: Optional[Path],
    inactives: Optional[Path],
    *,
    label_id_column: Optional[str] = None,
) -> tuple[dict[str, ActivityLabel], dict[str, str], dict[str, set[str]]]:
    """{molecule id: label}, resolved column names, and per-role molecule sets."""

    labels: dict[str, ActivityLabel] = {}
    resolved_columns: dict[str, str] = {}
    per_role_ids: dict[str, set[str]] = {}
    if actives is not None:
        per_role_ids["actives"], resolved_columns["actives"] = _read_label_file(
            actives, ACTIVE, labels, label_id_column=label_id_column,
        )
    if inactives is not None:
        per_role_ids["inactives"], resolved_columns["inactives"] = _read_label_file(
            inactives, INACTIVE, labels, label_id_column=label_id_column,
        )
    return labels, resolved_columns, per_role_ids


def read_activity_labels(
    actives: Optional[Path],
    inactives: Optional[Path],
    *,
    label_id_column: Optional[str] = None,
) -> dict[str, ActivityLabel]:
    """{molecule id: label} from the actives and/or inactives metadata CSV."""

    labels, _columns, _role_ids = _read_activity_labels_with_details(
        actives, inactives, label_id_column=label_id_column,
    )
    return labels


# ==========================================================
# Features
# ==========================================================


def _feature_type(feature_key: str) -> str:
    return feature_key.rpartition(":")[2]


def feature_quality(fingerprint, feature_key: str) -> float:
    """
    One feature's geometry grade in [0, 1] (DD-179's literature-range
    grading). Several interactions can share a feature key; the best one
    is taken, as ranking does. A feature that is present but carries no
    measured distance is 1.0 (ungraded), never 0: absence of a
    measurement is not evidence of a bad contact.
    """

    if feature_key not in fingerprint.features:
        return 0.0
    distances = [distance for distance, _angle in fingerprint.geometry_for(feature_key)]
    if not distances:
        return 1.0
    interaction_type = _feature_type(feature_key)
    try:
        return max(quality_within_range(interaction_type, distance) for distance in distances)
    except ValueError as exc:
        raise ModelDatasetError(str(exc)) from exc


def _write_matrix(path: Path, fingerprints, vocabulary, value) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["identifier", "pose", *vocabulary])
        for fingerprint in fingerprints:
            writer.writerow([
                fingerprint.identifier, fingerprint.pose,
                *(value(fingerprint, feature) for feature in vocabulary),
            ])


# ==========================================================
# Pharmacophore points
# ==========================================================


def _read_aligned_coordinates(interactions_csv: Path, interaction_rows: list[dict]) -> Optional[list[dict]]:
    """
    The coordinates file's rows, or `None` when the dataset has none
    (written before DD-361). A file that is present but does not line up
    with interactions.csv row for row is refused: attaching a point to
    the wrong interaction would be silent and wrong.
    """

    path = InteractionDatasetWriter.derive_coordinates_path(interactions_csv)
    if not path.exists():
        return None
    if not path.is_file():
        raise ModelDatasetError(f"'{path}' is a directory, not a coordinates file.")

    with path.open("r", newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        if tuple(reader.fieldnames or ()) != InteractionRecord.COORDINATE_FIELDNAMES:
            raise ModelDatasetError(
                f"'{path}' does not have the expected coordinate columns.",
                expected=", ".join(InteractionRecord.COORDINATE_FIELDNAMES),
                found=", ".join(reader.fieldnames or ()),
            )
        rows = list(reader)

    if len(rows) != len(interaction_rows):
        raise ModelDatasetError(
            f"'{path}' has {len(rows)} row(s) but '{interactions_csv}' has "
            f"{len(interaction_rows)}; the two must correspond row for row.",
            fix_suggestion=(
                "Regenerate the interaction dataset, or remove the "
                "coordinates file to export without pharmacophore points."
            ),
        )
    for index, (interaction, coordinate) in enumerate(zip(interaction_rows, rows), start=2):
        for key in InteractionRecord.COORDINATE_KEY_FIELDNAMES:
            if str(interaction[key]) != str(coordinate[key]):
                raise ModelDatasetError(
                    f"'{path}' line {index} does not describe the same "
                    f"interaction as '{interactions_csv}' line {index} "
                    f"(column '{key}': {coordinate[key]!r} vs {interaction[key]!r})."
                )
    return rows


def _point_rows(interaction_rows: list[dict], coordinate_rows: list[dict]) -> tuple[list[dict], int]:
    points: list[dict] = []
    skipped = 0
    for interaction, coordinate in zip(interaction_rows, coordinate_rows):
        feature_type = coordinate["ligand_feature"]
        position = [coordinate[f"ligand_{axis}"] for axis in "xyz"]
        if not feature_type or any(value == "" for value in position):
            skipped += 1
            continue
        if feature_type not in LIGAND_FEATURES:
            raise ModelDatasetError(
                f"Unrecognized ligand_feature {feature_type!r} for "
                f"'{interaction['identifier']}' pose {interaction['pose']}."
            )
        interaction_type = interaction["interaction_type"]
        raw_distance = (interaction.get("distance") or "").strip()
        try:
            parsed_distance = float(raw_distance) if raw_distance else None
        except ValueError as exc:
            raise ModelDatasetError(
                f"Invalid distance {raw_distance!r} for "
                f"'{interaction['identifier']}' pose {interaction['pose']}: {exc}"
            ) from exc
        if parsed_distance is not None and not math.isfinite(parsed_distance):
            raise ModelDatasetError(
                f"Non-finite distance {raw_distance!r} for "
                f"'{interaction['identifier']}' pose {interaction['pose']}."
            )
        distance = scoring_distance(
            interaction_type, parsed_distance,
            interaction.get("details"),
        )
        if distance is not None and not math.isfinite(distance):
            raise ModelDatasetError(
                f"Non-finite scoring distance {distance!r} in details for "
                f"'{interaction['identifier']}' pose {interaction['pose']}."
            )
        try:
            quality = round(quality_within_range(interaction_type, distance), 4)
        except ValueError as exc:
            raise ModelDatasetError(str(exc)) from exc
        points.append({
            "identifier": interaction["identifier"],
            "pose": interaction["pose"],
            "feature_type": feature_type,
            "x": position[0], "y": position[1], "z": position[2],
            "partner_x": coordinate["protein_x"],
            "partner_y": coordinate["protein_y"],
            "partner_z": coordinate["protein_z"],
            "interaction_type": interaction_type,
            # The same key the matrices' columns use, so a point can be
            # traced to its feature column.
            "feature_key": canonical_feature_key(
                interaction["protein_chain"], interaction["protein_resname"],
                normalize_residue_number(interaction["protein_resnum"]), interaction_type,
            ),
            "protein_chain": interaction["protein_chain"],
            "protein_resname": interaction["protein_resname"],
            "protein_resnum": interaction["protein_resnum"],
            "distance": "" if distance is None else distance,
            "quality": quality,
        })
    return points, skipped


# ==========================================================
# Export
# ==========================================================


@dataclass
class ModelDatasetResult:
    output_directory: Path
    compounds: int
    in_matrix: int
    features: int
    points: Optional[int]
    labelled: Optional[int]
    files: dict[str, Path]
    md_simulated: Optional[int] = None
    pharmacophore_features: Optional[int] = None
    pharmacophore_enabled: Optional[int] = None


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def export_model_dataset(
    interactions_csv: Path,
    output_directory: Path,
    *,
    actives: Optional[Path] = None,
    inactives: Optional[Path] = None,
    label_id_column: Optional[str] = None,
    feature_schema_input: Optional[Path] = None,
    overwrite: bool = False,
    md_runs: Optional[Path] = None,
    pharmacophore: bool = False,
    pharmacophore_min_support: float = 0.5,
    pharmacophore_max_enabled: int = 5,
    config_file: Optional[Path] = None,
    md_selection: Optional[str] = None,
) -> ModelDatasetResult:
    """Write the model-ready bundle for one finished interaction dataset."""

    if label_id_column is not None:
        if not isinstance(label_id_column, str) or not label_id_column.strip():
            raise ModelDatasetError("--label-id-column must be a non-empty column name.")
        if actives is None and inactives is None:
            raise ModelDatasetError("--label-id-column requires --actives and/or --inactives.")
        label_id_column = label_id_column.strip()

    if isinstance(pharmacophore_min_support, bool) or not math.isfinite(float(pharmacophore_min_support)) or not 0.0 < float(pharmacophore_min_support) <= 1.0:
        raise ModelDatasetError(
            f"--pharmacophore-min-support must be above 0 and at most 1, got {pharmacophore_min_support}."
        )
    if isinstance(pharmacophore_max_enabled, bool) or pharmacophore_max_enabled < 1:
        raise ModelDatasetError(
            f"--pharmacophore-max-enabled must be at least 1, got {pharmacophore_max_enabled}."
        )

    interactions_csv = _require_regular_file(interactions_csv, "Interactions file")
    output_directory = Path(output_directory)
    summary_csv = _require_regular_file(
        InteractionDatasetWriter.derive_summary_path(interactions_csv),
        "Summary file",
    )

    for role, optional in (
        ("Activity file", actives),
        ("Activity file", inactives),
        ("Feature schema file", feature_schema_input),
        ("Config file", config_file),
    ):
        if optional is not None:
            _require_regular_file(optional, role)
    if md_runs is not None:
        md_runs_path = Path(md_runs)
        if not md_runs_path.exists():
            raise ModelDatasetError(f"'{md_runs_path}' does not exist.")
        if not (md_runs_path.is_file() or md_runs_path.is_dir()):
            raise ModelDatasetError(f"'{md_runs_path}' is neither a CSV file nor a directory.")

    interaction_rows = read_interaction_rows(interactions_csv)
    summary_rows = read_summary_rows(summary_csv)
    # DD-421: every analysed pose is a row, not only the representative.
    fingerprints, _failed = build_fingerprints(interaction_rows, summary_rows, pose_level=True)
    fingerprints = sorted(fingerprints, key=lambda fp: (fp.identifier, fp.pose))
    by_key = {(fp.identifier, fp.pose): fp for fp in fingerprints}

    # ---- column vocabulary -------------------------------------------
    observed = sorted({feature for fp in fingerprints for feature in fp.features})
    if feature_schema_input is not None:
        schema = read_feature_schema_csv(feature_schema_input)
        outside_schema = sorted(set(observed) - set(schema.features))
    else:
        if not observed:
            raise ModelDatasetError(
                f"'{interactions_csv}' contains no interaction feature at all, "
                "so there is no feature matrix to write.",
                fix_suggestion=(
                    "Check interactions.summary.csv: every compound is failed or "
                    "has zero interactions. To export against a known column set "
                    "anyway, pass --feature-schema-input."
                ),
            )
        schema = FeatureSchema(features=tuple(observed), mode=FeatureSpaceMode.OBSERVED)
        outside_schema = []
    vocabulary = list(schema.features)

    # ---- labels -------------------------------------------------------
    labels_requested = actives is not None or inactives is not None
    if labels_requested:
        labels, resolved_id_columns, per_role_ids = _read_activity_labels_with_details(
            actives, inactives, label_id_column=label_id_column,
        )
    else:
        labels, resolved_id_columns, per_role_ids = {}, {}, {}
    dataset_identifiers = {row["identifier"] for row in summary_rows}
    matched = dataset_identifiers & set(labels)
    if labels_requested and not matched:
        col_names = sorted(set(resolved_id_columns.values()))
        col_desc = ", ".join(repr(name) for name in col_names)
        raise ModelDatasetError(
            "None of the dataset's compound identifiers appears in the activity "
            f"file(s) under column {col_desc}, so no compound would be labelled.",
            fix_suggestion=(
                "The join is exact, on the compound identifier. Check that the "
                "activity file is for this library (e.g. an SDF from `dock2md "
                "chembl retrieve`), or pass the matching ID column name via "
                "--label-id-column."
            ),
            expected=f"e.g. {sorted(labels)[:3]}",
            found=f"e.g. {sorted(dataset_identifiers)[:3]}",
        )
    if label_id_column is None and len(set(resolved_id_columns.values())) > 1:
        logger.warning(
            "Activity files resolved different ID columns under auto-detection (%s); "
            "pass --label-id-column if both files share the same column.",
            resolved_id_columns,
        )
    if len(per_role_ids) == 2:
        for role, role_ids in per_role_ids.items():
            if not (dataset_identifiers & role_ids):
                logger.warning(
                    "None of the %d identifier(s) in --%s (column '%s') matched "
                    "this dataset; labels came solely from the other file.",
                    len(role_ids), role, resolved_id_columns[role],
                )

    coordinate_rows = _read_aligned_coordinates(interactions_csv, interaction_rows)
    if pharmacophore and coordinate_rows is None:
        raise ModelDatasetError(
            f"--pharmacophore needs interaction coordinates, and '{interactions_csv}' has "
            "no interactions.coordinates.csv (it was written before Dock2MD kept them).",
            fix_suggestion="Re-run the interaction analysis with the current version.",
        )

    # ---- MD occupancy (DD-384), read and checked before anything is written
    md_join = None
    md_discovery = None  # DD-401: --md-runs named a folder
    if md_runs is not None:
        runs_csv = Path(md_runs)
        if runs_csv.is_dir():
            complexes_dir = interactions_csv.parent / "complexes"
            discovered, discovery_warnings = discover_md_runs(runs_csv, complexes_dir, summary_rows)
            for message in discovery_warnings:
                logger.warning(message)
            md_discovery = {
                "folder": str(runs_csv.resolve()),
                "complexes": str(complexes_dir.resolve()),
                "matched_by": "SHA-256 of the complex each MD run records (DD-393) "
                              "against the docking run's kept complexes",
                "runs": len(discovered),
                "warnings": discovery_warnings,
                "text": _resolved_runs_text(discovered),
            }
            scratch = Path(tempfile.mkdtemp(prefix="dock2md_md_runs_"))
            runs_csv = scratch / MD_DISCOVERED_FILES["md_runs_resolved"]
            runs_csv.write_text(md_discovery["text"], encoding="utf-8")
            try:
                md_join = join_md_runs(runs_csv, fingerprints, vocabulary, dataset_identifiers)
            except ModelDatasetError as error:
                # The checks name the runs file; here that file is the mapping
                # built from the folder, which is never kept on a refusal.
                raise ModelDatasetError(
                    error.message.replace(str(runs_csv), f"the mapping built from '{md_discovery['folder']}'"),
                    error.fix_suggestion, expected=error.expected, found=error.found,
                ) from None
            finally:
                shutil.rmtree(scratch, ignore_errors=True)
        else:
            md_join = join_md_runs(runs_csv, fingerprints, vocabulary, dataset_identifiers)

    # ---- pharmacophore (DD-385), built before anything is written ------
    pharmacophore_result = None
    point_rows = skipped_points = None
    if coordinate_rows is not None:
        point_rows, skipped_points = _point_rows(interaction_rows, coordinate_rows)
    if pharmacophore:
        top_pose = {fp.identifier for fp in fingerprints if int(fp.pose) == 1}
        if labels_requested:
            population = {i for i in top_pose if labels.get(i) and labels[i].activity_class == ACTIVE}
            rule = "pose 1 of every compound labelled active"
            if not population:
                raise ModelDatasetError(
                    "--pharmacophore with activity files builds from the actives, and no "
                    "compound labelled active has a pose 1 in the feature matrix."
                )
        else:
            population = top_pose
            rule = "pose 1 of every compound in the feature matrix (no activity labels given)"
        # DD-423: a compound in the matrix with no pose-1 row has no pose 1 to
        # contribute. Its representative is another pose (e.g. GNINA ranked by
        # minimizedAffinity), and pose 1 was either not analysed, or analysed
        # beside the representative with a failed reconstruction or no PLIP
        # interaction; run's files do not record which. A failed
        # representative fails the compound, so it never reaches here. Said in
        # the rule, which the manifest and card print, not dropped silently.
        eligible = {
            fp.identifier for fp in fingerprints
            if not labels_requested or (labels.get(fp.identifier) and labels[fp.identifier].activity_class == ACTIVE)
        }
        no_pose_one = sorted(eligible - top_pose)
        if no_pose_one:
            shown = ", ".join(no_pose_one[:5]) + (", ..." if len(no_pose_one) > 5 else "")
            rule += f"; {len(no_pose_one)} compound(s) with no pose-1 rows are left out ({shown})"
            logger.warning(
                "The pharmacophore uses pose 1 of each compound (DD-385), and %d compound(s) "
                "have no pose-1 rows, so they are left out of it: %s. Their representative is "
                "another pose (see `representative` in compounds.csv); pose 1 was not analysed, "
                "or was analysed beside it and its reconstruction failed or PLIP found no "
                "interaction. The run's files do not record which.",
                len(no_pose_one), shown,
            )
        pharmacophore_result = build_pharmacophore(
            point_rows, population, rule,
            min_support=pharmacophore_min_support,
            max_enabled=pharmacophore_max_enabled,
            md_occupancy=md_join.occupancy if md_join is not None else None,
            simulated=set(md_join.matrix) if md_join is not None else None,
        )
        if pharmacophore_result.population < MIN_PHARMACOPHORE_POPULATION:
            logger.warning(
                "The pharmacophore is built from %d compound(s); with so few, one "
                "compound's pose can make a feature on its own.",
                pharmacophore_result.population,
            )
        enabled = sum(1 for feature in pharmacophore_result.features if feature.enabled)
        if enabled < PHARMIT_MIN_ENABLED_POINTS:
            # DD-417: written anyway (a start a user can add points to), but said.
            logger.warning(
                "The pharmacophore query has %d switched-on feature(s) of %d written; Pharmit "
                "refuses a search with fewer than %d. %s",
                enabled, len(pharmacophore_result.features), PHARMIT_MIN_ENABLED_POINTS,
                _unsearchable_query_remedy(
                    len(pharmacophore_result.features), enabled, pharmacophore_max_enabled,
                ),
            )

    files = {role: output_directory / name for role, name in OUTPUT_FILES.items()}
    if coordinate_rows is None:
        del files["pharmacophore_points"]
    if md_join is not None:
        files.update({role: output_directory / name for role, name in MD_OUTPUT_FILES.items()})
    if md_discovery is not None:
        files.update({role: output_directory / name for role, name in MD_DISCOVERED_FILES.items()})
    if pharmacophore_result is not None:
        files.update({role: output_directory / name for role, name in PHARMACOPHORE_OUTPUT_FILES.items()})
    preflight_outputs(files, overwrite=overwrite)
    if overwrite:
        # An optional file from an earlier export that this one does not
        # write would sit beside a manifest and card that do not list it.
        for name in (*OUTPUT_FILES.values(), *MD_OUTPUT_FILES.values(), *MD_DISCOVERED_FILES.values(),
                     *PHARMACOPHORE_OUTPUT_FILES.values()):
            stale = output_directory / name
            if stale not in files.values() and stale.is_file():
                stale.unlink()
                logger.info("Removed '%s' from an earlier export; this one does not write it.", stale)
    output_directory.mkdir(parents=True, exist_ok=True)

    # ---- compounds.csv ------------------------------------------------
    blank_label = {name: "" for name in ActivityLabel("").as_columns()}
    ligands_dir = interactions_csv.parent / "ligands"
    sdf_index = _index_retained_ligand_sdfs(ligands_dir)
    sdf_smiles: dict[str, str] = {}
    scaffolds: dict[str, str] = {}
    compound_rows = []
    # DD-421 / DD-506: at most one pose per identifier may carry representative=1.
    # When summary_rows lacks an explicit `representative` column and has multiple
    # poses for an identifier (e.g. `interactions --pose 1-N`), mark only the
    # lowest-pose summarized row as representative=1 and others as 0.
    summarized = {
        (row["identifier"], int(row["pose"])): row
        for row in summary_rows if row["pose"] not in ("", None)
    }
    by_identifier = {identifier: row for (identifier, _pose), row in summarized.items()}
    row_counts: dict[tuple[str, int], int] = {}
    for interaction in interaction_rows:
        key = (interaction["identifier"], int(interaction["pose"]))
        row_counts[key] = row_counts.get(key, 0) + 1
    other_poses = [
        {
            "identifier": fp.identifier, "pose": str(fp.pose), "status": "ok",
            "interaction_count": row_counts[(fp.identifier, fp.pose)],
            "heavy_atom_count": by_identifier[fp.identifier].get("heavy_atom_count", ""),
            "chemistry_basis": fp.chemistry_basis, "ligand_source": fp.ligand_source or "",
            "representative": 0,
        }
        for fp in fingerprints if (fp.identifier, fp.pose) not in summarized
    ]
    seen_rep: set[str] = set()
    for summary in sorted(
        [*summary_rows, *other_poses], key=lambda row: (row["identifier"], int(row["pose"] or 0)),
    ):
        identifier = summary["identifier"]
        pose = int(summary["pose"]) if summary["pose"] not in ("", None) else ""
        fingerprint = by_key.get((identifier, pose))

        def scored(name: str):
            value = getattr(fingerprint, name, None) if fingerprint is not None else None
            return summary.get(name, "") if value is None else value

        row = {
            "identifier": identifier,
            "pose": pose,
            "status": summary["status"],
            "in_feature_matrix": 1 if fingerprint is not None else 0,
            "interaction_count": summary.get("interaction_count", ""),
            "feature_count": len(fingerprint.features) if fingerprint is not None else "",
            "heavy_atom_count": summary.get("heavy_atom_count", ""),
            "docking_engine": scored("docking_engine"),
            "score_name": scored("score_name"),
            "score_value": scored("score_value"),
            "score_direction": scored("score_direction"),
            "score_units": scored("score_units"),
            "chemistry_basis": summary.get("chemistry_basis", ""),
            "ligand_source": summary.get("ligand_source", ""),
            **(labels[identifier].as_columns() if identifier in labels else blank_label),
        }
        if row["canonical_smiles"]:
            row["smiles_source"] = SMILES_FROM_ACTIVITY_FILE
        else:
            if identifier not in sdf_smiles:
                sdf_smiles[identifier] = _smiles_from_ligand_sdf(ligands_dir, identifier, sdf_index=sdf_index)
            row["canonical_smiles"] = sdf_smiles[identifier]
            row["smiles_source"] = SMILES_FROM_LIGAND_SDF if sdf_smiles[identifier] else ""
        if identifier not in scaffolds:
            scaffolds[identifier] = _murcko_scaffold(row["canonical_smiles"])
        row["murcko_scaffold"] = scaffolds[identifier]
        # DD-407: this compound/pose has at least one MD trajectory that was
        # analysed and joined into the occupancy files. Blank when the export
        # was given no MD runs at all.
        row["md_simulated"] = "" if md_join is None else int((identifier, pose) in md_join.matrix)
        if pose == "":
            row["representative"] = ""
        elif "representative" in summary:
            rep = int(summary["representative"])
            if rep == 1 and identifier in seen_rep:
                rep = 0
            if rep == 1:
                seen_rep.add(identifier)
            row["representative"] = rep
        else:
            if identifier in seen_rep:
                row["representative"] = 0
            else:
                seen_rep.add(identifier)
                row["representative"] = 1
        compound_rows.append(row)

    with files["compounds"].open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=COMPOUND_FIELDNAMES)
        writer.writeheader()
        writer.writerows(compound_rows)

    # ---- matrices and schema -----------------------------------------
    _write_matrix(
        files["features_binary"], fingerprints, vocabulary,
        lambda fp, feature: 1 if feature in fp.features else 0,
    )
    _write_matrix(
        files["features_quality"], fingerprints, vocabulary,
        lambda fp, feature: round(feature_quality(fp, feature), 4),
    )
    write_feature_schema_csv(schema, files["feature_schema"])

    # ---- pharmacophore points ----------------------------------------
    points = None
    if coordinate_rows is not None:
        with files["pharmacophore_points"].open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=POINT_FIELDNAMES)
            writer.writeheader()
            writer.writerows(point_rows)
        points = len(point_rows)

    if md_join is not None:
        write_md_outputs(md_join, files["md_occupancy"], files["features_md_occupancy"], vocabulary)
    if md_discovery is not None:
        resolved = files["md_runs_resolved"]
        resolved.write_text(md_discovery["text"], encoding="utf-8")
        # DD-429: a file of this bundle, named relative to it like every other bundle file.
        md_join.manifest["runs_file"] = {"path": resolved.name, "sha256": _sha256(resolved)}
        md_join.manifest["discovered"] = {k: v for k, v in md_discovery.items() if k != "text"}
    if pharmacophore_result is not None:
        files["pharmacophore_query"].write_text(
            json.dumps(pharmit_query(pharmacophore_result), indent=2) + "\n", encoding="utf-8",
        )
        write_feature_table(pharmacophore_result, files["pharmacophore_features"])

    # ---- manifest and card -------------------------------------------
    class_counts: dict[str, int] = {}
    for row in compound_rows:
        class_counts[row["activity_class"] or "unlabelled"] = (
            class_counts.get(row["activity_class"] or "unlabelled", 0) + 1
        )
    status_counts: dict[str, int] = {}
    for row in compound_rows:
        status_counts[row["status"]] = status_counts.get(row["status"], 0) + 1
    identifiers_with_several_poses = len(compound_rows) - len(dataset_identifiers)

    inputs = {"interactions": interactions_csv, "summary": summary_csv}
    coordinates_path = InteractionDatasetWriter.derive_coordinates_path(interactions_csv)
    if coordinate_rows is not None:
        inputs["interaction_coordinates"] = coordinates_path
    for role, path in (("actives", actives), ("inactives", inactives),
                       ("feature_schema_input", feature_schema_input), ("config", config_file)):
        if path is not None:
            inputs[role] = Path(path)

    manifest = {
        "dock2md_version": VERSION,
        "decision": "DD-362",
        "inputs": {
            role: {"path": str(path), "sha256": _sha256(path)} for role, path in inputs.items()
        },
        "rows": {
            "compound_poses": len(compound_rows),
            "distinct_identifiers": len(dataset_identifiers),
            "extra_poses_of_an_identifier": identifiers_with_several_poses,
            "in_feature_matrix": len(fingerprints),
            "status": dict(sorted(status_counts.items())),
            "smiles_source": {
                source or "none": sum(1 for r in compound_rows if r["smiles_source"] == source)
                for source in (SMILES_FROM_ACTIVITY_FILE, SMILES_FROM_LIGAND_SDF, "")
            },
        },
        "features": {
            "mode": schema.mode,
            "count": len(vocabulary),
            "observed_outside_schema": outside_schema,
        },
        "labels": {
            "requested": labels_requested,
            "id_column": (
                resolved_id_columns[next(iter(resolved_id_columns))]
                if len(set(resolved_id_columns.values())) == 1
                else dict(resolved_id_columns)
            ) if labels_requested else None,
            "molecules_in_activity_files": len(labels),
            "identifiers_matched": len(matched),
            "identifiers_unmatched": len(dataset_identifiers - set(labels)) if labels_requested else None,
            "activity_molecules_not_in_dataset": len(set(labels) - dataset_identifiers) if labels_requested else None,
            "activity_class": dict(sorted(class_counts.items())),
            "cutoffs": _potency_cutoffs(actives, inactives) if labels_requested else None,
        },
        "pharmacophore_points": {
            "written": points,
            "interactions_without_a_point_or_role": skipped_points,
        },
    }
    if md_join is not None:
        manifest["md_occupancy"] = md_join.manifest
        # DD-407: how the simulated compounds were chosen, when the caller knows
        # (model_dataset.yaml); None for runs a user supplied.
        manifest["md_occupancy"]["selection"] = md_selection
    if pharmacophore_result is not None:
        r = pharmacophore_result
        manifest["pharmacophore_query"] = {
            "decision": "DD-385",
            "format": "Pharmit query JSON (points only)",
            "population": r.population,
            "population_rule": r.population_rule,
            "points_used": r.points_used,
            "points_without_a_pharmit_class": r.points_without_class,
            "cluster_radius_angstrom": 1.5,
            "min_support": pharmacophore_min_support,
            "max_enabled": pharmacophore_max_enabled,
            "clusters_found": r.clusters_found,
            "dropped_overlapping_same_class": r.dropped_overlapping,
            "below_min_support": r.below_support,
            "features_written": len(r.features),
            "features_enabled": sum(1 for f in r.features if f.enabled),
        }
    files["manifest"].write_text(
        json.dumps(manifest, indent=2, sort_keys=False) + "\n", encoding="utf-8",
    )
    files["card"].write_text(_dataset_card(manifest, has_points=points is not None), encoding="utf-8")

    if outside_schema:
        logger.warning(
            "%d feature(s) observed in this dataset are not in the supplied "
            "schema and are left out of the matrices (listed in %s).",
            len(outside_schema), files["manifest"].name,
        )

    return ModelDatasetResult(
        output_directory=output_directory,
        compounds=len(compound_rows),
        in_matrix=len(fingerprints),
        features=len(vocabulary),
        points=points,
        labelled=len(matched) if labels_requested else None,
        files=files,
        md_simulated=len(md_join.matrix) if md_join is not None else None,
        pharmacophore_features=len(pharmacophore_result.features) if pharmacophore_result else None,
        pharmacophore_enabled=(
            sum(1 for f in pharmacophore_result.features if f.enabled) if pharmacophore_result else None
        ),
    )


# ==========================================================
# Dataset card
# ==========================================================


def _cutoff_bullet(cutoffs: Optional[dict]) -> str:
    """DD-404: the labels are a pre-selected potency range, not a sample."""

    if cutoffs and (cutoffs.get("active") or cutoffs.get("inactive")):
        parts = []
        active = [f"at {cutoffs['active']}"] if cutoffs.get("active") else []
        if cutoffs.get("active_pchembl_minimum") is not None:
            active.append(f"with pChEMBL >= {cutoffs['active_pchembl_minimum']:g}")
        if active:
            parts.append("active " + " and ".join(active))
        if cutoffs.get("inactive"):
            parts.append(f"inactive at {cutoffs['inactive']}")
        rule = f"{', '.join(parts)} (from `{cutoffs['source']}`)"
    else:
        rule = ("by the potency cutoffs set when the activity files were made (for `dock2md "
                "chembl retrieve`, in its chembl.yaml; its provenance JSON records them)")
    return (
        f"- **Labels come from potency cutoffs.** Compounds were labelled {rule}. Compounds "
        "between the cutoffs are in neither class, so a classifier never sees that grey zone "
        "and `pchembl_median` spans a pre-selected range, not the target's full one."
    )


def _dataset_card(manifest: dict, *, has_points: bool) -> str:
    rows, features, labels = manifest["rows"], manifest["features"], manifest["labels"]
    points = manifest["pharmacophore_points"]

    lines = [
        "# Dock2MD model-ready dataset",
        "",
        f"Written by `dock2md export-dataset` (Dock2MD {manifest['dock2md_version']}, "
        f"{manifest['decision']}). Inputs and their checksums are in "
        "`dataset_manifest.json`.",
        "",
        "## What is here",
        "",
        f"- `compounds.csv`: {rows['compound_poses']} compound/pose rows "
        f"(distinct identifiers: {rows['distinct_identifiers']}). "
        "Every processed compound is listed, including failed ones.",
        f"- `features_binary.csv`, `features_quality.csv`: {rows['in_feature_matrix']} rows by "
        f"{features['count']} interaction features. Same rows and columns in both files.",
        "- `feature_schema.csv`: the feature columns. Pass it as `--feature-schema-input` "
        "when exporting another dataset so both share one column set.",
    ]
    md = manifest.get("md_occupancy")
    query = manifest.get("pharmacophore_query")
    if has_points:
        lines.append(
            f"- `pharmacophore_points.csv`: {points['written']} typed 3D points, "
            "one per interaction."
        )
    else:
        lines.append(
            "- No `pharmacophore_points.csv`: this interaction dataset has no "
            "`interactions.coordinates.csv` (it was written before Dock2MD kept "
            "interaction coordinates)."
        )
    if md:
        lines += [
            f"- `md_occupancy.csv`: MD occupancy of every docked and every MD-observed "
            f"feature, for {md['simulated_compound_poses']} simulated compound/pose(s) "
            f"from {len(md['runs'])} trajectory(ies), one row per trajectory and feature.",
            "- `features_md_occupancy.csv`: the same columns as the feature matrices, one "
            "row per simulated compound/pose, each value the mean occupancy over its "
            "trajectories.",
        ]
    if query:
        lines += [
            f"- `pharmacophore.json`: a Pharmit query of {query['features_written']} "
            f"consensus features ({query['features_enabled']} switched on).",
            "- `pharmacophore_features.csv`: the same features with their support, the "
            "residues behind them and, when MD was joined, their occupancy.",
        ]
    lines += [
        "",
        "## How to read it",
        "",
        "**Rows.** A row is one pose of one compound, keyed by `identifier` and `pose`. "
        "The matrices hold only rows with `in_feature_matrix = 1` in `compounds.csv`: "
        "status `ok` or `zero_interactions`. A `zero_interactions` row is a real "
        "all-zero fingerprint. A `failed` compound has no fingerprint and is not a "
        "row of zeros. `representative = 1` marks the pose the docking run ranked the "
        "compound by. With `interactions.poses_per_compound` above 1, the other analysed "
        "poses are rows too, with `representative = 0`; one in which PLIP found no "
        "interaction leaves no record in the run and has no row here. How to combine a "
        "compound's poses (the representative alone, the best-scored, any or the mean) "
        "is a modelling choice this export does not make.",
        "",
        "**Loading it.** Every table is a plain CSV keyed by `identifier` and `pose`:",
        "",
        "```python",
        "import pandas as pd",
        "X = pd.read_csv('features_binary.csv', index_col=['identifier', 'pose'])",
        "meta = pd.read_csv('compounds.csv', index_col=['identifier', 'pose']).loc[X.index]",
        "y = meta['activity_class']        # or meta['pchembl_median']; smiles: meta['canonical_smiles']",
        "groups = X.index.get_level_values('identifier')  # split by compound, never by row",
        "```",
        "",
        "**Feature columns.** A column is `chain:residue:interaction_type`, for example "
        "`A:ASP123:hydrogen_bond`. In `features_binary.csv` the value is 1 when the pose "
        "makes that interaction. In `features_quality.csv` it is a grade from 0 to 1 of "
        "how well formed the best such interaction is, from its distance against the "
        "literature optimum and the detection cutoff; an interaction with no gradeable "
        "distance is 1. 0 means absent, or present exactly at the detection cutoff "
        "(DD-428), so take presence from `features_binary.csv`.",
        "",
        "**Activity columns** (blank when no activity file was given or the compound is "
        "not in it). `activity_class` is `active`, `inactive`, or `conflict` when the "
        "compound is in both files. `pchembl_median` is the median of `pchembl_value` "
        "entries for that molecule when present in the activity CSV (blank otherwise); "
        "`n_pchembl_values`, `pchembl_min` and `pchembl_max` show how many values it "
        "stands for and how far apart they are. Records without a `pchembl_value` are "
        "counted in `n_activity_records` only.",
        "",
        "**Structure.** `canonical_smiles` is the activity file's SMILES when it has "
        "one (`smiles_source = activity_file`, canonical SMILES as provided). Otherwise it "
        "is RDKit's canonical isomeric SMILES of the docked ligand's `ligands/<identifier>.sdf`, "
        "with stereo read from its 3-D structure (`smiles_source = ligand_sdf`). That is "
        "the stereoisomer that was docked and that the features describe: a stereocentre "
        "the original input left unspecified gets the docked configuration. The two "
        "forms can spell one molecule differently, so recanonicalise before comparing "
        "strings. It is blank when neither exists. `murcko_scaffold` is the Bemis-Murcko "
        "scaffold of that SMILES (RDKit), blank when there is no SMILES or no ring.",
    ]
    if has_points:
        lines += [
            "",
            "**Pharmacophore points.** `feature_type` is the ligand's role (donor, "
            "acceptor, hydrophobic, aromatic, positive, negative, halogen, metal) and "
            "`x, y, z` is where on the ligand it sits, in Angstrom. `partner_x/y/z` is "
            "the protein-side point of the same interaction, which gives the direction. "
            "All points are in the frame of the complex that was analysed, so points "
            "from compounds docked to the same receptor file can be overlaid directly.",
        ]
    if md:
        lines += [
            "",
            "**MD occupancy.** For a simulated compound/pose, `occupancy_fraction` is the "
            "share of analysed trajectory frames in which PLIP found that residue and "
            "interaction type. 0 means the residue is in the simulated system and the contact "
            "was never seen. A blank means the residue is not in the simulated system, so the "
            "contact cannot be measured. A compound that was not simulated has no row, never a "
            "row of zeros. `in_docked_pose` says whether the docked pose made the contact. A "
            "docked contact at 0 was lost in MD, and an MD contact with `in_docked_pose = 0` "
            "formed during MD. Several trajectories of one pose are averaged with equal "
            "weight; `md_occupancy.csv` keeps each one. In `compounds.csv`, `md_simulated` is 1 "
            "for a compound/pose with at least one MD trajectory that was analysed and joined "
            "here, whatever the number of replicas, and 0 otherwise: a pose that was not "
            "simulated, or whose runs were unfinished or failed and skipped, has 0 and no MD data, never "
            "zero occupancy. It is blank when the export was given no MD runs.",
        ]
    if query:
        lines += [
            "",
            "**Pharmacophore query.** Built from "
            f"{query['population']} compound(s), {query['population_rule']}. Each "
            "interaction point of those poses is grouped with same-class points within "
            "1.5 Å; a feature's centre is the mean over compounds (each compound "
            "averaged first) and its support is the share of those compounds with a point "
            f"in it. Features shared by at least {query['min_support']:.0%} of them are "
            f"written. The {query['max_enabled']} best supported are switched on, because "
            "Pharmit requires every switched-on feature to match. Donor and acceptor "
            "features carry a direction (`svector`, mean ligand-to-protein direction; water "
            "bridges excluded) that is left switched off (`vector_on: 0`). Halogen and "
            "metal points have no Pharmit class and are not written (counted in the "
            "manifest). Load the file in Pharmit (pharmit.csb.pitt.edu) as a session. A "
            "query made from docked poses is strict against generated conformers: in one "
            "check, a five-feature query from one active's own pose matched that pose and "
            "none of the compound's 50 conformers. You may get few hits with five features "
            "enabled; switch some off if you screen a conformer library."
            + (
                " `residue_occupancy_mean` is the MD occupancy of the residue contacts behind "
                "a feature. It is residue-level: another ligand group touching the same residue "
                "counts too."
                if md else ""
            ),
        ]
    lines += [
        "",
        "## What this dataset can and cannot support",
        "",
        "- **Features come from poses, and a docked pose is a prediction.** A wrong pose "
        "gives a wrong fingerprint and wrong points. Nothing here checks pose "
        "correctness.",
        "- **One label can hide disagreeing measurements.** The median mixes whatever "
        "assays and activity types the retrieval allowed (`activity_types`, `n_assays`). "
        "Filter on those columns, or go back to the per-record metadata file, when that "
        "matters.",
        "- **Poses of one compound are not independent samples.** Split train and test "
        "by `identifier` (better, by `murcko_scaffold`), never by row. A blank "
        "`murcko_scaffold` (no ring) is not a shared scaffold: give each such compound "
        "its own group.",
        "- **Feature columns describe one receptor numbering.** Datasets from different "
        "receptor files share columns only if their residue numbering agrees.",
        "- **These interaction features have not been shown to add to the ligand's own "
        "structure.** In Dock2MD's pre-specified test on one AChE set (DD-370, `EV-BENCH-265`: "
        "399 compounds, scaffold-grouped cross-validation), adding them to ECFP4 gave no "
        "evidence of a better ROC-AUC (difference -0.007, 95% interval -0.026 to +0.013). That "
        "is one target and one setup, not a result for every target. There, the interaction "
        "features alone were not shown to beat heavy-atom count either. Compare a model with a "
        "ligand-only baseline (e.g. ECFP4), a docking-score baseline and a size baseline "
        "(`heavy_atom_count`), under a split by `murcko_scaffold`, before crediting the "
        "interaction features.",
    ]
    if labels.get("requested"):
        lines.append(_cutoff_bullet(labels.get("cutoffs")))
    if md:
        mapping = (
            "Which trajectory belongs to which docked pose was matched by the SHA-256 of "
            "the complex each MD run started from (`md_runs_resolved.csv`). "
            if md.get("discovered") else
            "Which trajectory belongs to which compound is what the runs file says. "
        )
        lengths = md.get("trajectory_length_ns")
        per_pose = md.get("trajectories_per_pose")
        guidance = md.get("guidance") or {}
        given = ""
        if lengths and per_pose:
            span = f"{lengths['min']:g}" + ("" if lengths["min"] == lengths["max"] else f"–{lengths['max']:g}")
            count = f"{per_pose['min']}" + ("" if per_pose["min"] == per_pose["max"] else f"–{per_pose['max']}")
            given = (f" ({len(md['runs'])} trajectory(ies) of {span} ns, {count} per simulated "
                     "compound/pose)")
        lines += [
            f"- **MD occupancy describes the trajectories given{given}, not convergence.** It is "
            "relative to the analysed frames of each trajectory, which start from the "
            "equilibrated system, not from the docked pose. A high occupancy shows that "
            "a pose kept its contacts, not that the pose is right: a misplaced pose can "
            "hold steady contacts for the length of a short run. It is keyed by residue and "
            "interaction type, so two different hydrogen bonds to one residue are one "
            "feature. Frames carry force-field hydrogens and docked poses carry PLIP's. "
            + mapping +
            "The files checked it where they could (`identity_check` in the manifest).",
        ]
        if guidance.get("below_guidance"):
            lines.append(
                f"- **These trajectories are below the guidance of at least "
                f"{guidance['min_trajectories_per_pose']} trajectories of at least "
                f"{guidance['min_trajectory_ns']:g} ns per pose.** Published MD re-scoring of "
                "docked poses ran three 100 ns replicas per complex and found that even 100 ns "
                "does not correct a pose more than 5 Å wrong (Guterres and Im, J. Chem. Inf. "
                "Model. 2020). Read this occupancy as a smoke test."
            )
        lines.append(
            f"- **MD covers a selection, not a sample.** {md['simulated_compound_poses']} compound/pose(s) "
            "were simulated (`md_simulated = 1`), "
            + (f"chosen before MD as {md['selection']}. Whether a compound has MD data therefore "
               "depends on that choice, so it is not missing at random. "
               if md.get("selection") else
               "chosen by whoever ran them; this export does not know how. Unless every compound "
               "was simulated, having MD data depends on that choice and is not missing at random. ")
            + "Used as "
            "a model feature across compounds, MD occupancy can teach a model which compounds were "
            "simulated rather than what separates actives from inactives. Keep models trained on "
            "the docking features apart from MD-annotated analyses unless every class was "
            "simulated comparably."
        )
    else:
        lines.append("- **Molecular dynamics results are not included.**")
    if query:
        lines.append(
            "- **The pharmacophore is a hypothesis from docked poses of one receptor.** "
            "A wrong pose gives a wrong feature, and it has not been validated by "
            "screening. Nothing here shows that it retrieves actives: Dock2MD's one "
            "screening test (DD-409, on AChE) could not answer that, because the default "
            "queries were mostly not searchable (`EV-BENCH-269`)."
        )
        # DD-428: the known class mismatches with Pharmit's own perception (DD-420, DD-422).
        lines.append(
            "- **Pharmit does not perceive some of these points on the molecules it searches** "
            "(DD-420, DD-422; open findings). A `Hydrophobic` point sits on one ligand carbon, "
            "where Pharmit perceives hydrophobic features at the centres of carbon groups, and "
            "an `Aromatic` point can sit on a planar ring that is not aromatic, where Pharmit "
            "perceives none. In one check on AChE (`EV-BENCH-273`), single-compound queries with "
            "a hydrophobic feature switched on retrieved the pose they were built from in 13 of "
            "85 cases. Switch such features off in Pharmit, or test the query on known actives, "
            "before relying on its hits. A correction that moved each hydrophobic point to its "
            "group's centre and left the non-aromatic rings out was implemented and evaluated "
            "(`EV-BENCH-272`, DD-424) and was not shipped: it failed its frozen specificity "
            "criterion, and with it the default export of a realistic one-target set refused, "
            "because the moved points no longer reached the support the query needs. Nothing "
            "from it is in this export."
        )
        lines.append(
            "- **Its settings are defaults, not established values.** Points are grouped within "
            f"1.5 Å (fixed), a feature is written when at least {query['min_support']:.0%} of the "
            f"compounds have it, and the {query['max_enabled']} best supported are switched on. "
            "To see how much the query depends on the last two, export again with other "
            "`pharmacophore_min_support` and `pharmacophore_max_enabled` values."
        )
        if query["population"] < MIN_PHARMACOPHORE_POPULATION:
            lines.append(
                f"- **Built from only {query['population']} compound(s).** With so few, "
                "one compound's pose can make a feature on its own."
            )
        if query["features_enabled"] < PHARMIT_MIN_ENABLED_POINTS:
            # DD-417
            lines.append(
                f"- **Only {query['features_enabled']} feature(s) are switched on, and Pharmit "
                f"needs at least {PHARMIT_MIN_ENABLED_POINTS} to search.** The query cannot be "
                "searched as written. "
                + _unsearchable_query_remedy(
                    query["features_written"], query["features_enabled"], query["max_enabled"],
                )
            )
    lines += [
        "",
        "## Counts",
        "",
        f"- Status: {json.dumps(rows['status'])}",
        f"- Activity class: {json.dumps(labels['activity_class'])}",
    ]
    if labels["requested"]:
        lines += [
            f"- Identifiers matched to an activity record: {labels['identifiers_matched']} of "
            f"{rows['distinct_identifiers']}",
            f"- Molecules in the activity file(s) absent from this dataset: "
            f"{labels['activity_molecules_not_in_dataset']}",
        ]
    if features["observed_outside_schema"]:
        lines.append(
            f"- Features observed here but outside the supplied schema, left out: "
            f"{len(features['observed_outside_schema'])}"
        )
    if has_points and points["interactions_without_a_point_or_role"]:
        lines.append(
            f"- Interactions with no point or no ligand role, left out of the points file: "
            f"{points['interactions_without_a_point_or_role']}"
        )
    return "\n".join(lines) + "\n"
