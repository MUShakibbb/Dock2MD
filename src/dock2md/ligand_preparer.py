"""
ligand_preparer.py

Shared, engine-agnostic ligand-input preparation for Dock2MD's
docking-EXECUTION layer (see DD-039 through DD-045, DD-047; audit
evidence EV-PREP-001 through EV-PREP-011).

One `LigandPreparer` is reused, unmodified, by every `DockingRunner`
conformer (Vina/AutoDock4/Smina/GNINA/rDock) -- the only thing that
varies per engine is the FINAL engine-native file format a
`DockingRunner.prepare_ligand()` writes from the `PreparedLigand` this
module produces (see docking_runner.py). This module never writes an
engine-native file itself.

Policy summary (see docs/DESIGN_DECISIONS.md for full rationale)
------------------------------------------------------------------
* DD-039: an input that already carries valid 3D coordinates is
  preserved by default -- force-field re-optimization is opt-in.
* DD-040: MMFF94 is the default force field for anything that DOES
  need embedding/optimization; UFF is a permitted fallback only for
  organic-adjacent MMFF94 parameter gaps (e.g. boron); a ligand with a
  bonded alkaline-earth, transition or post-transition metal raises an explicit error
  rather than silently trying UFF.
* DD-041: SMILES/2D-only input is embedded via ETKDGv3 with multiple
  conformers, each optimized, lowest-energy selected. Any stereocenter
  left unspecified by the input that ETKDG must resolve during
  embedding is flagged `stereochemistry_source=
  arbitrarily_assigned_during_embedding`, never silently accepted.
* DD-043: a bare ligand PDBQT is only accepted as a preparation source
  when it carries a Meeko-style `REMARK SMILES` annotation, or is
  explicitly paired with a companion chemistry file -- never as
  geometry-only input.
* DD-044: CSV/TSV/XLSX/.smi tabular ligand libraries use an explicit/
  safe-allowlist column-selection contract, never fuzzy guessing, with
  a synthetic `row_<n>` identity fallback when no ID column exists.
* DD-045: no silent auto-desalting, auto-neutralization, arbitrary
  duplicate-identity merging, or silently-resolved stereochemistry --
  every such case is either preserved-as-is-plus-flagged or rejected
  with an actionable error.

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
import os
from dataclasses import dataclass, field, replace
from pathlib import Path
from typing import Any, Optional, Sequence, TYPE_CHECKING

from .dependency_tracking import record_use
from .constants import (
    CSV_EXTENSION,
    ID_COLUMN_ALLOWLIST,
    LIGAND_DIRECTORY_EXTENSIONS,
    MOL2_EXTENSION,
    PDB_EXTENSION,
    PDBQT_EXTENSION,
    SD_EXTENSION,
    SDF_EXTENSION,
    SMI_LIGAND_EXTENSIONS,
    SMILES_COLUMN_ALLOWLIST,
    TSV_EXTENSION,
    XLSX_EXTENSION,
)
from .exceptions import ADMETPredictionError, LigandPreparationError

if TYPE_CHECKING:
    from rdkit import Chem

logger = logging.getLogger(__name__)

DEFAULT_ETKDG_CONFORMERS = 15
DEFAULT_ETKDG_SEED = 42

# DD-260: the salt opt-in as the RunEngine's commands spell it. `dock`
# and `run` both take `--allow-salts`, and a workflow YAML takes the
# same switch under `ligand_preparation:`.
RUN_ENGINE_SALT_OPTION_HINT = (
    "--allow-salts (workflow YAML: ligand_preparation.allow_salts: true)"
)

# DD-500: policy controlling how 2-D / SMILES inputs with unspecified
# stereocentres or E/Z double bonds are handled before 3-D embedding.
VALID_UNDEFINED_STEREO_POLICIES: tuple[str, ...] = ("warn", "refuse")
RUN_ENGINE_UNDEFINED_STEREO_OPTION_HINT = (
    "--undefined-stereo warn (workflow YAML: ligand_preparation.undefined_stereo: warn)"
)


def validate_undefined_stereo_policy(
    value: Any, *, label: str = "undefined_stereo",
) -> str:
    """Validate and return an `undefined_stereo` policy ('warn' or 'refuse')."""
    if not isinstance(value, str) or value not in VALID_UNDEFINED_STEREO_POLICIES:
        allowed = ", ".join(repr(v) for v in VALID_UNDEFINED_STEREO_POLICIES)
        raise ValueError(
            f"{label} must be one of {allowed}, got {value!r}."
        )
    return value

#
# DD-040: atomic numbers of alkaline-earth (Mg, Ca), transition and
# post-transition metals treated
# as scientifically unparameterizable by either MMFF94 or UFF when
# genuinely BONDED (degree > 0) inside a ligand -- confirmed empirically
# for Zn (EV-PREP-006); the rest of this set is the same class of metal
# by chemical similarity (not individually re-benchmarked). A
# disconnected metal counter-ion (degree == 0) is not covered by this
# rejection -- see `_has_bonded_disallowed_metal`.
#
_DISALLOWED_BONDED_METAL_ATOMIC_NUMS = frozenset({
    12, 20, 25, 26, 27, 28, 29, 30,  # Mg, Ca, Mn, Fe, Co, Ni, Cu, Zn
    42, 44, 45, 46, 47, 48,          # Mo, Ru, Rh, Pd, Ag, Cd
    78, 79, 80,                      # Pt, Au, Hg
})


def _require_rdkit():
    try:
        from rdkit import Chem
        from rdkit.Chem import AllChem
    except ImportError as exc:
        raise LigandPreparationError(
            "RDKit is required for ligand preparation.",
            fix_suggestion=(
                "Install RDKit with 'conda install -c conda-forge rdkit' "
                "(or 'conda env create -f environment-docking.yml'), then "
                "re-run this command."
            ),
        ) from exc
    return Chem, AllChem


# ==========================================================
# Candidate (one row/record from a ligand-library source)
# ==========================================================


@dataclass(frozen=True, slots=True)
class LigandCandidate:
    """
    One not-yet-prepared ligand: a stable identifier plus exactly one
    of `smiles` (text-only input) or `sdf_block` (a single already-
    3D-structured record, from a direct SDF/MOL2/annotated-PDBQT
    source). Producing this is the job of `discover_ligand_candidates`
    and the `load_*` functions below -- `LigandPreparer.prepare()`
    turns one candidate into one `PreparedLigand`.
    """

    identifier: str
    id_source: str  # "user_supplied" | "synthetic_row_index" | "filename_stem"
    original_format: str  # "smiles" | "sdf" | "mol2" | "pdbqt_annotated" | "pdbqt_paired" | "pdbqt_docking_ready"
    smiles: Optional[str] = None
    sdf_block: Optional[str] = None
    #
    # DD-092: an already-docking-ready ligand PDBQT to be docked AS-IS
    # (no chemistry reconstruction, no re-embedding, no force-field
    # re-optimization). Mutually exclusive with `smiles`/`sdf_block` --
    # a passthrough candidate carries NO reconstructed chemistry, only
    # the raw engine-native file, so it is valid ONLY for the docking
    # capability (dock-only), never the reconstruction/interaction path
    # (which is exactly why DD-043 still rejects a bare PDBQT there).
    #
    docking_ready_pdbqt: Optional[Path] = None
    source_table_path: Optional[Path] = None
    source_row_number: Optional[int] = None
    original_identifier_raw: Optional[str] = None
    #
    # DD-043's companion-chemistry escape hatch: the real path of the
    # SDF/MOL2 file that supplied trusted chemistry for an unannotated
    # ligand PDBQT (`original_format="pdbqt_paired"` only). `None` for
    # every other candidate -- carried through to
    # `LigandPreparationProvenance.chemistry_companion_path` unchanged.
    #
    chemistry_companion_path: Optional[Path] = None
    #
    # DD-297: the name every retained file of this compound shares in the
    # flat `--keep-*` folders. Set once for the whole library by
    # `run_engine.file_stems.with_file_stems`; `None` for a candidate that
    # never went through `run` (`ligand_preparer` itself never reads it).
    #
    file_stem: Optional[str] = None

    def __post_init__(self) -> None:
        set_count = sum(
            source is not None
            for source in (self.smiles, self.sdf_block, self.docking_ready_pdbqt)
        )
        if set_count != 1:
            raise LigandPreparationError(
                f"LigandCandidate '{self.identifier}' must set exactly one "
                "of smiles/sdf_block/docking_ready_pdbqt."
            )


# ==========================================================
# Provenance + prepared result
# ==========================================================


@dataclass(frozen=True, slots=True)
class LigandPreparationProvenance:
    """
    Full, auditable preparation provenance for one ligand -- every
    field named directly in DD-039 through DD-045/DD-047's
    "Consequence" sections. Suitable for a manifest CSV row.
    """

    identifier: str
    id_source: str
    original_format: str
    source_table_path: Optional[str]
    source_row_number: Optional[int]
    original_smiles: Optional[str]
    canonical_smiles: str
    source_3d: str  # "input" | "etkdg_generated"
    embedding_method: Optional[str]
    stereochemistry_source: str  # "input" | "arbitrarily_assigned_during_embedding"
    force_field: Optional[str]  # "MMFF94" | "UFF" | None
    force_field_variant: Optional[str]
    optimization_status: str  # "preserved_no_opt" | "converged" | "not_converged" | "not_applicable"
    fallback_used: bool
    duplicate_id_flag: Optional[str] = None
    duplicate_structure_flag: bool = False
    #
    # DD-043 companion-chemistry pairing: the real SDF/MOL2 path that
    # supplied trusted chemistry for an unannotated ligand PDBQT.
    # `None` for every candidate that didn't use this path (the
    # overwhelming majority).
    #
    chemistry_companion_path: Optional[str] = None


@dataclass(slots=True)
class PreparedLigand:
    """
    One fully prepared, engine-agnostic ligand: a sanitized RDKit
    molecule with exactly one final 3D conformer, plus its complete
    provenance. Every `DockingRunner.prepare_ligand()` conformer takes
    this as input and writes only the final engine-native file from
    it (see docking_runner.py) -- this class never writes an
    engine-native file itself.
    """

    identifier: str
    rdkit_mol: Any  # rdkit.Chem.Mol
    provenance: LigandPreparationProvenance

    def write_sdf(self, path: Path) -> Path:
        """
        Writes this ligand's final 3D structure to a plain SDF file --
        the one common intermediate every engine-native preparation
        route (Meeko, Open Babel) and Dock2MD's own existing
        reference-ligand reconstruction path both already accept.
        """

        Chem, _ = _require_rdkit()
        path = Path(path)
        writer = Chem.SDWriter(str(path))
        try:
            mol = Chem.Mol(self.rdkit_mol)
            mol.SetProp("_Name", self.identifier)
            writer.write(mol)
        finally:
            writer.close()
        return path


def write_batch_sdf(records: Sequence[tuple[str, PreparedLigand]], path: Path) -> Path:
    """
    DD-126: writes several already-prepared ligands into ONE multi-
    molecule SDF, each record carrying an explicitly supplied `_Name`.

    The caller -- never this function -- owns those names, because in
    the one place this is used (batched Meeko preparation) the `_Name`
    IS the output filename, and Meeko silently disambiguates a repeated
    name to `<name>-again<n>`. `PreparedLigand.identifier` is therefore
    exactly the wrong choice of name here: identifiers are descriptive
    metadata, not unique filesystem keys (the same principle
    `sanitize_identifier_for_filesystem` exists for). Callers pass a
    key derived from `candidate_index`, which IS unique by
    construction, so the disambiguation path is unreachable rather
    than merely unlikely.

    Chemistry is untouched -- each record is written from the same
    `rdkit_mol` `write_sdf` would have written, so a batched
    preparation and a per-ligand one see byte-identical input.
    """

    Chem, _ = _require_rdkit()
    path = Path(path)
    writer = Chem.SDWriter(str(path))
    try:
        for name, ligand in records:
            mol = Chem.Mol(ligand.rdkit_mol)
            mol.SetProp("_Name", name)
            writer.write(mol)
    finally:
        writer.close()
    return path


# ==========================================================
# Tabular / .smi / SDF / MOL2 library discovery (DD-044)
# ==========================================================


def _resolve_column(
    header: list[str], *, explicit: Optional[str], allowlist: tuple[str, ...], flag_name: str,
) -> Optional[str]:
    stripped_to_raw: dict[str, str] = {}
    for h in header:
        stripped = h.strip()
        stripped_to_raw.setdefault(stripped, h)

    if explicit is not None:
        if explicit in header:
            return explicit
        if explicit.strip() in stripped_to_raw:
            return stripped_to_raw[explicit.strip()]
        raise LigandPreparationError(
            f"{flag_name} '{explicit}' is not a column in this table "
            f"(columns: {header})."
        )

    lowered = {h.strip().lower(): h for h in header}
    matches = [lowered[name] for name in allowlist if name in lowered]

    if len(matches) > 1:
        raise LigandPreparationError(
            f"Ambiguous column auto-detection for {flag_name}: more than "
            f"one allowlisted column name matches ({matches}). Pass "
            f"{flag_name} explicitly."
        )

    return matches[0] if matches else None


def _no_compound(path: Path, what: str) -> LigandPreparationError:
    """DD-405: a ligand file that parses but holds no compound. It ran to exit
    0 with a header-only interactions.csv, a "success" with nothing docked;
    the directory loader already refuses a ligand-free folder (DD-108)."""

    error = LigandPreparationError(
        f"Ligand file '{path}' holds no compound ({what}), so there is nothing to dock.",
        fix_suggestion="Point `ligands` at the file or folder that holds your compounds.",
    )
    error.no_compound = True        # a directory load skips it (load_ligand_directory)
    return error


def _rows_to_candidates(
    rows: list[dict[str, Any]], *, smiles_col: str, id_col: Optional[str], source_path: Path,
) -> list[LigandCandidate]:
    candidates: list[LigandCandidate] = []

    for row_number, row in enumerate(rows, start=1):
        raw_smiles = row.get(smiles_col)
        smiles = str(raw_smiles).strip() if raw_smiles not in (None, "") else ""

        if id_col is not None:
            raw_id = row.get(id_col)
            identifier = str(raw_id).strip() if raw_id not in (None, "") else ""
            if identifier:
                id_source = "user_supplied"
            else:
                identifier = f"row_{row_number}"
                id_source = "synthetic_row_index"
        else:
            identifier = f"row_{row_number}"
            id_source = "synthetic_row_index"

        #
        # DD-045: a missing/blank SMILES cell is a per-row failure,
        # never silently dropped without a trace. `LigandCandidate`
        # requires a non-None `smiles` here (its exactly-one-of-smiles/
        # sdf_block contract), so a blank cell is represented as a
        # single space, which fails RDKit parsing cleanly and
        # attributably inside `LigandPreparer.prepare()`.
        #
        candidates.append(LigandCandidate(
            identifier=identifier,
            id_source=id_source,
            original_format="smiles",
            smiles=smiles if smiles else " ",
            source_table_path=source_path,
            source_row_number=row_number,
            original_identifier_raw=str(row.get(id_col)) if id_col else None,
        ))

    return candidates


def load_csv_or_tsv_ligand_library(
    path: Path, *, smiles_column: Optional[str] = None, id_column: Optional[str] = None,
) -> list[LigandCandidate]:
    """
    DD-044: delimiter follows strictly from the file extension -- never
    sniffed. `.csv` -> comma, `.tsv` -> tab.
    """

    path = Path(path)
    delimiter = "\t" if path.suffix.lower() == TSV_EXTENSION else ","

    with path.open("r", newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle, delimiter=delimiter)
        header = reader.fieldnames or []
        smiles_col = _resolve_column(
            header, explicit=smiles_column, allowlist=SMILES_COLUMN_ALLOWLIST,
            flag_name="--smiles-column",
        )
        if smiles_col is None:
            raise LigandPreparationError(
                f"Could not auto-detect a SMILES column in '{path}' "
                f"(columns: {header}). Pass --smiles-column explicitly."
            )
        id_col = _resolve_column(
            header, explicit=id_column, allowlist=ID_COLUMN_ALLOWLIST,
            flag_name="--id-column",
        )
        rows = list(reader)

    if not rows:
        raise _no_compound(path, "a header and no rows")
    return _rows_to_candidates(rows, smiles_col=smiles_col, id_col=id_col, source_path=path)


def load_xlsx_ligand_library(
    path: Path, *, smiles_column: Optional[str] = None, id_column: Optional[str] = None,
    sheet: Optional[str] = None,
) -> list[LigandCandidate]:
    """
    DD-044: XLSX carries two real extra risks CSV/TSV don't --
    multiple sheets (a single unambiguous sheet is required unless
    `sheet` is given explicitly) and live formula cells. A formula
    cell's cached value can silently desync from its expression, so it
    is never trusted regardless of whether a cache exists -- detected
    via a first pass with `data_only=False` (`cell.data_type == "f"`
    identifies a real formula cell, cache or not), cross-referenced
    against a second pass with `data_only=True` for the literal
    values every non-formula cell provides.
    """

    try:
        import openpyxl
    except ImportError as exc:
        raise LigandPreparationError(
            "openpyxl is required to read .xlsx ligand libraries.",
            fix_suggestion=(
                "Install it with 'pip install openpyxl==3.1.5' "
                "(or 'conda env create -f environment-docking.yml'), then "
                "re-run this command."
            ),
        ) from exc

    path = Path(path)
    #
    # Two full passes, neither in read_only mode: read_only worksheets
    # do not reliably expose `cell.data_type` across openpyxl versions,
    # and these are small ligand-library tables, not large datasets --
    # the extra pass is negligible cost for a real safety guarantee.
    #
    # DD-405: an empty or non-xlsx file raised a bare BadZipFile traceback.
    import zipfile

    from openpyxl.utils.exceptions import InvalidFileException

    try:
        formula_workbook = openpyxl.load_workbook(path, data_only=False)
        value_workbook = openpyxl.load_workbook(path, data_only=True)
    except (zipfile.BadZipFile, InvalidFileException, OSError) as error:
        raise LigandPreparationError(
            f"Ligand file '{path}' could not be read as an .xlsx workbook: {error}",
            fix_suggestion="Save it from a spreadsheet program as .xlsx, or give a CSV/SDF instead.",
        ) from None

    if sheet is not None:
        if sheet not in value_workbook.sheetnames:
            raise LigandPreparationError(
                f"Sheet '{sheet}' not found in '{path}' "
                f"(sheets: {value_workbook.sheetnames})."
            )
        sheet_name = sheet
    elif len(value_workbook.sheetnames) == 1:
        sheet_name = value_workbook.sheetnames[0]
    else:
        raise LigandPreparationError(
            f"'{path}' has {len(value_workbook.sheetnames)} sheets "
            f"({value_workbook.sheetnames}) -- pass --sheet explicitly."
        )

    formula_sheet = formula_workbook[sheet_name]
    value_sheet = value_workbook[sheet_name]

    value_rows_iter = value_sheet.iter_rows(values_only=False)
    formula_rows_iter = formula_sheet.iter_rows(values_only=False)

    try:
        header_cells = next(value_rows_iter)
        next(formula_rows_iter)
    except StopIteration:
        raise LigandPreparationError(f"'{path}' sheet '{sheet_name}' is empty.")

    header = [str(cell.value).strip() if cell.value is not None else "" for cell in header_cells]

    rows: list[dict[str, Any]] = []
    for value_cells, formula_cells in zip(value_rows_iter, formula_rows_iter):
        row: dict[str, Any] = {}
        for col_name, value_cell, formula_cell in zip(header, value_cells, formula_cells):
            if formula_cell.data_type == "f":
                raise LigandPreparationError(
                    f"'{path}' sheet '{sheet_name}' cell {formula_cell.coordinate} "
                    "is a live formula, not a literal value -- its cached "
                    "value can silently desync from its expression and is "
                    "never trusted. Convert to a literal (Paste Special -> "
                    "Values) and save, or supply a plain literal-value copy."
                )
            row[col_name] = value_cell.value
        if all(v in (None, "") for v in row.values()):
            continue  # skip fully blank trailing rows
        rows.append(row)

    smiles_col = _resolve_column(
        header, explicit=smiles_column, allowlist=SMILES_COLUMN_ALLOWLIST,
        flag_name="--smiles-column",
    )
    if smiles_col is None:
        raise LigandPreparationError(
            f"Could not auto-detect a SMILES column in '{path}' sheet "
            f"'{sheet_name}' (columns: {header}). Pass --smiles-column "
            "explicitly."
        )
    id_col = _resolve_column(
        header, explicit=id_column, allowlist=ID_COLUMN_ALLOWLIST, flag_name="--id-column",
    )

    if not rows:
        raise _no_compound(path, f"sheet '{sheet_name}' has a header and no rows")
    return _rows_to_candidates(rows, smiles_col=smiles_col, id_col=id_col, source_path=path)


def load_smi_ligand_library(path: Path) -> list[LigandCandidate]:
    """
    Plain `.smi`/`.smiles`: one SMILES per line, optional whitespace-
    delimited name as the second token, no header.
    """

    path = Path(path)
    candidates: list[LigandCandidate] = []

    with path.open("r", encoding="utf-8-sig") as handle:
        for row_number, raw_line in enumerate(handle, start=1):
            stripped_newline = raw_line.rstrip("\r\n")
            if not stripped_newline.strip():
                continue
            # DD-502: a tab-delimited .smi row with a blank first column
            # (e.g. " \tCNC" or "\tCNC") has a missing SMILES and an ID in
            # column 2. Never let `.strip()` shift the ID into SMILES token 0
            # (which would silently turn an identifier like "CNC" into a
            # completely different molecule).
            if "\t" in stripped_newline and not stripped_newline.split("\t", 1)[0].strip():
                id_part = stripped_newline.split("\t", 1)[1].strip()
                if id_part:
                    identifier, id_source = id_part, "user_supplied"
                else:
                    identifier, id_source = f"row_{row_number}", "synthetic_row_index"
                candidates.append(LigandCandidate(
                    identifier=identifier, id_source=id_source, original_format="smiles",
                    smiles=" ", source_table_path=path, source_row_number=row_number,
                ))
                continue
            line = stripped_newline.strip()
            parts = line.split(None, 1)
            smiles = parts[0]
            if len(parts) > 1 and parts[1].strip():
                identifier = parts[1].strip()
                id_source = "user_supplied"
            else:
                identifier = f"row_{row_number}"
                id_source = "synthetic_row_index"
            candidates.append(LigandCandidate(
                identifier=identifier, id_source=id_source, original_format="smiles",
                smiles=smiles, source_table_path=path, source_row_number=row_number,
            ))

    if not candidates:
        raise _no_compound(path, "no SMILES line")
    return candidates


def load_sdf_ligand_library(path: Path) -> list[LigandCandidate]:
    """
    A direct SDF ligand source -- one or more records, each already
    carrying a real 3D conformer. Identity comes from the record's own
    `_Name` field when present and non-blank, else a synthetic
    `row_<n>`.
    """

    Chem, _ = _require_rdkit()
    path = Path(path)
    # DD-405: RDKit raises a bare OSError ("File error: Invalid input file")
    # for an empty or unreadable file, which surfaced as a traceback.
    if path.is_file() and path.stat().st_size == 0:
        raise _no_compound(path, "the file is empty")
    try:
        supplier = Chem.SDMolSupplier(str(path), sanitize=False, removeHs=False)
    except OSError as error:
        raise LigandPreparationError(
            f"Ligand file '{path}' could not be read as SDF: {error}"
        ) from None
    candidates: list[LigandCandidate] = []

    for row_number, mol in enumerate(supplier, start=1):
        if mol is None:
            raise LigandPreparationError(
                f"Malformed SDF record {row_number} in '{path}'."
            )
        name = mol.GetProp("_Name").strip() if mol.HasProp("_Name") else ""
        if name:
            identifier, id_source = name, "user_supplied"
        else:
            identifier, id_source = f"row_{row_number}", "synthetic_row_index"

        block = Chem.MolToMolBlock(mol, kekulize=False)
        candidates.append(LigandCandidate(
            identifier=identifier, id_source=id_source, original_format="sdf",
            sdf_block=block, source_table_path=path, source_row_number=row_number,
        ))

    return candidates


def _count_mol2_records(path: Path) -> int:
    """
    Real record count via a cheap text scan -- MOL2's own
    `@<TRIPOS>MOLECULE` tag marks the start of every record, one per
    molecule, regardless of how many atoms/bonds each carries.
    """

    count = 0
    with path.open("r", encoding="utf-8-sig", errors="ignore") as handle:
        for line in handle:
            if line.strip() == "@<TRIPOS>MOLECULE":
                count += 1
    return count


def _mol2_record_to_candidate(mol2_path: Path, *, source_path: Path, row_number: int) -> LigandCandidate:
    Chem, _ = _require_rdkit()
    text = mol2_path.read_text(encoding="utf-8-sig", errors="replace")
    has_unity_attr = "@<TRIPOS>UNITY_ATOM_ATTR" in text
    mol = None
    name = ""

    # DD-495 / DD-502: RDKit's MolFromMol2File drops `@<TRIPOS>UNITY_ATOM_ATTR`
    # formal charges (producing uncharged radicals) and fails on localized/aromatic
    # SYBYL `O.co2` carboxylate bonds. Route UNITY_ATOM_ATTR records and any record
    # RDKit cannot cleanly sanitize through Dock2MD's Tripos MOL2 parser + RDKit
    # builder before falling back to unsanitized RDKit for diagnostic errors.
    if not has_unity_attr:
        mol = Chem.MolFromMol2File(str(mol2_path), sanitize=True, removeHs=False)
        if mol is not None and mol.HasProp("_Name"):
            name = mol.GetProp("_Name").strip()

    if mol is None:
        from .exceptions import Dock2MDError
        from .parser import LigandParser
        from .rdkit_utils import RDKitTopologyExtractor

        try:
            ligand = LigandParser().parse(mol2_path)
            if ligand.atoms:
                mol = RDKitTopologyExtractor.to_rdkit(ligand)
                name = (ligand.name or "").strip()
                if mol.GetNumConformers() > 0:
                    conf = mol.GetConformer()
                    if any(abs(conf.GetAtomPosition(i).z) > 1e-6 for i in range(mol.GetNumAtoms())):
                        Chem.AssignStereochemistryFrom3D(mol)
        except (Dock2MDError, RuntimeError, ValueError):
            mol = None

    if mol is None and not has_unity_attr:
        mol = Chem.MolFromMol2File(str(mol2_path), sanitize=False, removeHs=False)
        if mol is not None and mol.HasProp("_Name"):
            name = mol.GetProp("_Name").strip()

    if mol is None:
        raise LigandPreparationError(f"Failed to parse MOL2 record {row_number} from '{source_path}'.")

    identifier = name or f"row_{row_number}"
    id_source = "user_supplied" if name else "synthetic_row_index"

    block = Chem.MolToMolBlock(mol, kekulize=False)
    return LigandCandidate(
        identifier=identifier, id_source=id_source, original_format="mol2",
        sdf_block=block, source_table_path=source_path, source_row_number=row_number,
    )


def _run_obabel_bounded(cmd: list[str], *, timeout: Optional[float], what: str):
    """
    Issue #118: an Open Babel call made while loading a ligand library runs
    under the run's `docking.timeout` when one is configured, so a hung
    perception or split fails loudly instead of freezing the run with no
    record. `timeout=None` keeps the unbounded default.
    """

    import subprocess
    from .plip_environment import ensure_win32_openbabel_datadir

    # DD-513: resolve BABEL_DATADIR on Windows before spawning obabel so
    # Open Babel data tables load under PowerShell conda activation.
    ensure_win32_openbabel_datadir()

    try:
        return subprocess.run(
            cmd, capture_output=True, text=True, encoding="utf-8", errors="replace", timeout=timeout,
        )
    except subprocess.TimeoutExpired as exc:
        raise LigandPreparationError(
            f"{what} exceeded the time budget of {timeout}s derived from "
            "docking.timeout -- refused rather than left hanging (issue #118)."
        ) from exc


def load_mol2_ligand_library(path: Path, *, timeout: Optional[float] = None) -> list[LigandCandidate]:
    """
    A direct MOL2 ligand source. Single-molecule MOL2 (the common real
    case, confirmed for the real CID 3152 fixture -- EV-PREP-001) is
    read directly via RDKit's `MolFromMol2File` (which is, itself,
    confirmed empirically to silently return only the FIRST record of
    a real multi-molecule MOL2 file, with no error or warning -- never
    acceptable per DD-045's no-silent-correction policy). A genuine
    multi-record MOL2 file (real `@<TRIPOS>MOLECULE` count > 1,
    detected via a cheap, deterministic text scan) is therefore
    real-split into one file per record via `obabel ... -m` (confirmed
    empirically reliable: each split file carries exactly one real
    record, with its own real molecule name preserved) before each
    record is parsed independently through the same single-record
    RDKit path -- never truncated to the first record.
    """

    path = Path(path)
    record_count = _count_mol2_records(path)

    if record_count == 0:
        raise LigandPreparationError(f"'{path}' carries no '@<TRIPOS>MOLECULE' record.")

    if record_count == 1:
        raw_single = path.read_text(encoding="utf-8-sig", errors="ignore")
        if any(
            line.strip() == "@<TRIPOS>MOLECULE" and line.rstrip("\r\n") != "@<TRIPOS>MOLECULE"
            for line in raw_single.splitlines(keepends=True)
        ) or path.read_bytes().startswith(b"\xef\xbb\xbf"):
            import tempfile

            normalized = "".join(
                "@<TRIPOS>MOLECULE\n" if ln.strip() == "@<TRIPOS>MOLECULE" else ln
                for ln in raw_single.splitlines(keepends=True)
            )
            with tempfile.TemporaryDirectory(prefix="dock2md_mol2_norm_") as tmp_dir:
                norm_file = Path(tmp_dir) / path.name
                norm_file.write_text(normalized, encoding="utf-8")
                return [_mol2_record_to_candidate(norm_file, source_path=path, row_number=1)]
        return [_mol2_record_to_candidate(path, source_path=path, row_number=1)]

    # DD-502 / DD-506: split verbatim on normalized `@<TRIPOS>MOLECULE` headers
    # when any record uses UNITY_ATOM_ATTR, SYBYL O.co2/S.o2, or non-canonical
    # header whitespace / UTF-8 BOM.
    raw_text = path.read_text(encoding="utf-8-sig", errors="ignore")
    raw_lines = raw_text.splitlines(keepends=True)
    raw_lower = raw_text.lower()
    has_noncanonical_header = any(
        line.strip() == "@<TRIPOS>MOLECULE" and line.rstrip("\r\n") != "@<TRIPOS>MOLECULE"
        for line in raw_lines
    )
    if (
        has_noncanonical_header
        or path.read_bytes().startswith(b"\xef\xbb\xbf")
        or any(marker in raw_lower for marker in ("@<tripos>unity_atom_attr", "o.co2", "s.o2"))
    ):
        import tempfile

        chunks: list[list[str]] = []
        current: list[str] = []
        for line in raw_lines:
            if line.strip() == "@<TRIPOS>MOLECULE":
                if current:
                    chunks.append(current)
                current = ["@<TRIPOS>MOLECULE\n"]
            elif current:
                current.append(line)
        if current:
            chunks.append(current)
        with tempfile.TemporaryDirectory(prefix="dock2md_mol2_split_") as tmp_dir:
            tmp_path = Path(tmp_dir)
            candidates: list[LigandCandidate] = []
            for idx, chunk in enumerate(chunks, start=1):
                split_file = tmp_path / f"record_{idx:06d}.mol2"
                split_file.write_text("".join(chunk), encoding="utf-8")
                candidates.append(_mol2_record_to_candidate(split_file, source_path=path, row_number=idx))
            return candidates

    from .docking_runner import resolve_binary
    from .exceptions import DockingRunnerError

    try:
        obabel = resolve_binary("obabel")
    except DockingRunnerError as exc:
        raise LigandPreparationError(
            f"'{path}' carries {record_count} MOL2 records -- splitting a "
            "multi-record MOL2 requires Open Babel ('obabel'), which was "
            "not found. Install/activate an environment providing it, or "
            "split the file yourself, or use SDF/CSV/TSV/XLSX for a "
            "multi-ligand library instead."
        ) from exc

    import subprocess
    import tempfile

    with tempfile.TemporaryDirectory(prefix="dock2md_mol2_split_") as tmp_dir:
        tmp_path = Path(tmp_dir)
        prefix = tmp_path / "record_"
        # One per-compound budget per record, the same rule the Meeko batch
        # uses: a large healthy library must not trip a per-compound limit.
        n_records = max(1, path.read_text(encoding="utf-8", errors="ignore").count("@<TRIPOS>MOLECULE"))
        result = _run_obabel_bounded(
            [obabel, str(path.resolve()), "-O", f"{prefix}.mol2", "-m"],
            timeout=None if timeout is None else timeout * n_records,
            what=f"Open Babel split of the MOL2 library '{path}' ({n_records} records)",
        )
        record_use(
            "openbabel", status="executed" if result.returncode == 0 else "failed",
            detail="multi-record MOL2 split",
        )
        split_files = sorted(tmp_path.glob("record_*.mol2"))
        if result.returncode != 0 or len(split_files) != record_count:
            raise LigandPreparationError(
                f"Failed to split '{path}' ({record_count} MOL2 records) "
                f"via Open Babel: {result.stderr.strip() or result.stdout.strip()}"
            )
        return [
            _mol2_record_to_candidate(split_file, source_path=path, row_number=i)
            for i, split_file in enumerate(split_files, start=1)
        ]


def load_pdbqt_ligand_source(
    path: Path, *, companion_chemistry: Optional[Path] = None,
    allow_bare_passthrough: bool = False,
) -> LigandCandidate:
    """
    DD-043: a bare ligand PDBQT is only a safe *reconstruction* source
    when it carries a Meeko-style `REMARK SMILES` annotation
    (reconstructed here via `meeko`), or when a companion chemistry file
    (SDF/MOL2) is explicitly supplied to pair with it. An unannotated,
    unpaired PDBQT is rejected for the reconstruction/interaction path --
    never geometry-only bond inference (EV-PREP-001/EV-PREP-005 confirm
    this loses stereochemistry and produces open-valence atoms).

    DD-092: `allow_bare_passthrough` (set only by the docking-only
    capability) lifts that rejection for DOCKING, where no chemistry is
    needed at all -- a PDBQT already *is* an engine-native, minimized,
    docking-ready ligand, which is exactly what Vina/Smina/GNINA/qvina
    consume. In that mode the file is docked AS-IS (no reconstruction,
    no re-embedding, no re-optimization); the returned candidate carries
    only the raw path, not reconstructed chemistry. A companion file
    still takes precedence when given (it means the caller explicitly
    wants reconstructed chemistry).

    The companion path reuses the EXISTING chemistry/reference-
    matching architecture rather than any new geometry-based bond-
    order inference: the PDBQT is parsed as a `DockingPose` (its own
    real geometry/atom-types, via the unmodified `DockingPoseParser`),
    the companion is parsed as a `Ligand` (its own real chemistry --
    bond order/aromaticity/formal charge/stereochemistry -- via the
    unmodified `LigandParser`), and `AtomMapper`/`CoordinateTransfer`/
    `HydrogenOptimizer` -- the exact same three-step chain
    `engine.py::BuildEngine._reconstruct_md` already uses to reconcile
    a reference ligand's chemistry onto a docking pose's coordinates
    -- combine them: the companion's trusted chemistry, positioned at
    the PDBQT's own real docking-ready geometry. `AtomMapper.map()`
    raises loudly (the same real safety net every other reconstruction
    already relies on) if the two files are not atom-count/identity
    compatible, rather than silently guessing.
    """

    path = Path(path)

    if companion_chemistry is not None:
        from .chemistry import AtomMapper, CoordinateTransfer, HydrogenOptimizer
        from .parser import CompoundIdentity, DockingPoseParser, LigandParser
        from .rdkit_utils import RDKitTopologyExtractor

        companion_chemistry = Path(companion_chemistry)
        Chem, _ = _require_rdkit()

        pose = DockingPoseParser().parse(path, 1)
        reference_ligand = LigandParser().parse(companion_chemistry)

        mapping = AtomMapper(reference_ligand, pose).map()
        transferred = CoordinateTransfer(reference_ligand, mapping).transfer()
        final_ligand = HydrogenOptimizer(transferred).optimize()

        mol = RDKitTopologyExtractor.to_rdkit(final_ligand)
        block = Chem.MolToMolBlock(mol, kekulize=False)

        identifier = CompoundIdentity.from_docking_filename(path)
        return LigandCandidate(
            identifier=identifier, id_source="synthetic_row_index",
            original_format="pdbqt_paired", sdf_block=block,
            source_table_path=path, source_row_number=1,
            chemistry_companion_path=companion_chemistry,
        )

    if allow_bare_passthrough:
        #
        # DD-092: dock the PDBQT exactly as given -- no meeko round-trip,
        # no reconstruction. This is the "already minimized, don't
        # re-process it" path the docking capability wants; annotated or
        # not, a docking-ready PDBQT is docked verbatim.
        #
        return LigandCandidate(
            identifier=path.stem, id_source="synthetic_row_index",
            original_format="pdbqt_docking_ready", docking_ready_pdbqt=path,
            source_table_path=path, source_row_number=1,
        )

    try:
        from meeko import PDBQTMolecule, RDKitMolCreate
    except ImportError as exc:
        raise LigandPreparationError(
            "meeko is required to reconstruct chemistry from an annotated "
            "ligand PDBQT.",
            fix_suggestion=(
                "Install it with 'pip install meeko==0.7.1' "
                "(or 'conda env create -f environment-docking.yml'), then "
                "re-run this command."
            ),
        ) from exc

    Chem, _ = _require_rdkit()

    try:
        pdbqt_mol = PDBQTMolecule.from_file(str(path), skip_typing=True)
        rdkit_mols = RDKitMolCreate.from_pdbqt_mol(pdbqt_mol)
    except Exception as exc:
        raise LigandPreparationError(
            f"'{path}' carries no usable embedded chemistry annotation "
            "(no REMARK SMILES) -- a bare ligand PDBQT is rejected as a "
            "preparation source unless annotated or paired with a "
            "companion chemistry file (see DD-043)."
        ) from exc

    if not rdkit_mols or rdkit_mols[0] is None:
        raise LigandPreparationError(
            f"'{path}' carries no usable embedded chemistry annotation "
            "(no REMARK SMILES) -- a bare ligand PDBQT is rejected as a "
            "preparation source unless annotated or paired with a "
            "companion chemistry file (see DD-043)."
        )

    mol = rdkit_mols[0]
    block = Chem.MolToMolBlock(mol, kekulize=False)
    return LigandCandidate(
        identifier=path.stem, id_source="synthetic_row_index",
        original_format="pdbqt_annotated", sdf_block=block,
        source_table_path=path, source_row_number=1,
    )


def load_pdb_ligand_source(path: Path, *, timeout: Optional[float] = None) -> list[LigandCandidate]:
    """
    DD-094: a small-molecule PDB ligand -- a co-crystal ligand exported
    to PDB, a PyRx PDB ligand, anything with real 3D coordinates in
    `.pdb`. A PDB carries coordinates and (optionally) CONECT
    connectivity but NO bond orders, so RDKit's PDB reader would flatten
    aromatic/multiple bonds to singles and corrupt the molecule. Instead
    -- exactly as PyRx/AutoDock and the wider docking ecosystem do --
    bond orders and aromaticity are perceived from the real geometry via
    Open Babel (`obabel <in>.pdb -O <tmp>.sdf`), then read through the
    SAME `load_sdf_ligand_library` every other 3D source uses, so there
    is one downstream code path.

    Perception is only as good as the input geometry (a real crystal
    pose reconstructs the correct chemistry; a poor/UFF geometry may
    not). For guaranteed chemistry, supply an SDF/MOL2/SMILES instead --
    this is documented, not silent. A `.pdb` ligand is expected to
    contain small molecule(s) only; a protein PDB is a receptor, not a
    ligand library.
    """

    from .docking_runner import resolve_binary
    from .exceptions import DockingRunnerError

    import subprocess
    import tempfile

    path = Path(path)
    try:
        obabel = resolve_binary("obabel")
    except DockingRunnerError as exc:
        raise LigandPreparationError(
            f"Reading a PDB ligand ('{path}') requires Open Babel "
            "('obabel') to perceive bond orders from geometry, which was "
            "not found. Install/activate an environment providing it, or "
            "convert the ligand to SDF/MOL2/SMILES yourself.",
        ) from exc

    with tempfile.TemporaryDirectory(prefix="dock2md_pdb_ligand_") as tmp_dir:
        out_sdf = Path(tmp_dir) / "ligand.sdf"
        result = _run_obabel_bounded(
            # `-h`: add explicit hydrogens from the perceived valence.
            # A crystal/PDB ligand is heavy-atom only, and Meeko's ligand
            # prep requires explicit Hs on its input; obabel places them
            # by geometry alongside the bond-order perception.
            [obabel, str(path), "-O", str(out_sdf), "-h"],
            timeout=timeout, what=f"Open Babel perception of the PDB ligand '{path}'",
        )
        record_use(
            "openbabel", status="executed" if result.returncode == 0 else "failed",
            detail="PDB ligand bond-order perception",
        )
        if result.returncode != 0 or not out_sdf.exists() or out_sdf.stat().st_size == 0:
            raise LigandPreparationError(
                f"Open Babel could not read PDB ligand '{path}': "
                f"{result.stderr.strip() or result.stdout.strip()}",
                fix_suggestion="Check the file is a valid small-molecule PDB "
                               "(a receptor PDB is not a ligand library).",
            )
        raw = load_sdf_ligand_library(out_sdf)

    #
    # Identity comes from the FILENAME, always: obabel titles a molecule
    # converted from PDB with the input file path, never a meaningful
    # compound name, so it is not trustworthy identity. A single-molecule
    # PDB docks under its stem; a multi-molecule PDB keeps unique ids via
    # a `<stem>_row_<n>` prefix. Each candidate is re-homed onto the
    # ORIGINAL `.pdb` (the temp SDF is gone).
    #
    single_record = len(raw) == 1
    candidates: list[LigandCandidate] = []
    for row_number, candidate in enumerate(raw, start=1):
        new_identifier = path.stem if single_record else f"{path.stem}_row_{row_number}"
        candidates.append(replace(
            candidate, identifier=new_identifier, id_source="filename_stem",
            original_format="pdb", source_table_path=path,
        ))
    return candidates


def discover_ligand_candidates(
    source: str | Path, *,
    smiles_column: Optional[str] = None, id_column: Optional[str] = None,
    sheet: Optional[str] = None, chemistry_reference: Optional[Path] = None,
    allow_bare_pdbqt_passthrough: bool = False,
    timeout: Optional[float] = None,
) -> list[LigandCandidate]:
    """
    `timeout` (issue #118) is the run's `docking.timeout`, bounding the
    Open Babel calls the MOL2 and PDB loaders make; `None` leaves them
    unbounded, as before.

    One dispatch point from a `--ligands` value to a list of
    `LigandCandidate`s -- table (CSV/TSV/XLSX), `.smi`/`.smiles`,
    direct SDF/MOL2, a folder of per-molecule files (DD-091), or (if
    `source` is not an existing path at all) a single literal SMILES
    string given directly on the command line.

    `chemistry_reference` (the CLI's `--ligand-reference`, DD-043) is
    used ONLY when `source` resolves to a single, unannotated ligand
    PDBQT -- ignored for every other input shape (there is nothing to
    pair it with). Passing it alongside a non-PDBQT `--ligands` value
    is not an error; it is simply unused, since only a bare PDBQT ever
    needs a companion chemistry source.

    `allow_bare_pdbqt_passthrough` (DD-092, set only by the docking-only
    capability) lets an unannotated ligand PDBQT be docked as-is instead
    of rejected, and lets `.pdbqt` files be collected from a folder --
    docking needs no reconstructed chemistry.
    """

    path = Path(source)

    try:
        path_exists = path.exists()
    except OSError:
        # Inline SMILES longer than NAME_MAX (e.g., macrocycles >255 chars)
        # raise ENAMETOOLONG on stat(); they are literal SMILES, not paths.
        path_exists = False

    if not path_exists:
        #
        # Not a real file -- treat the raw string itself as one
        # literal SMILES candidate (a common CLI convenience across
        # cheminformatics tools). Never silently assumed for a value
        # that WAS a real, just-malformed path -- `path.exists()` is
        # the one, unambiguous discriminator.
        #
        return [LigandCandidate(
            identifier="row_1", id_source="synthetic_row_index",
            original_format="smiles", smiles=str(source),
        )]

    #
    # A DIRECTORY is a folder of per-molecule ligand files, loaded as
    # one combined library (DD-091) -- a common batch-docking layout
    # (e.g. one conformer file per PubChem CID). Each supported file is
    # read through the very same single-file loaders below, so there is
    # exactly one code path per format.
    #
    if path.is_dir():
        return load_ligand_directory(
            path, smiles_column=smiles_column, id_column=id_column, sheet=sheet,
            allow_bare_pdbqt_passthrough=allow_bare_pdbqt_passthrough, timeout=timeout,
        )

    #
    # DD-060B: `path.exists()` above only discriminates "real path" from
    # "literal SMILES" -- it says nothing about whether a REAL path is
    # actually usable. A permission-denied file passed `exists()` and
    # would previously reach one of the format-specific loaders' raw
    # `open()` calls below, raising an unhandled `PermissionError`.
    #
    if not path.is_file():
        raise LigandPreparationError(
            f"'{source}' is neither a readable file nor a directory.",
            fix_suggestion="Point --ligands at a ligand library FILE, a "
                           "FOLDER of ligand files, or a literal SMILES string.",
        )
    if not os.access(path, os.R_OK):
        raise LigandPreparationError(
            f"'{source}' exists but is not readable (permission denied).",
            fix_suggestion=f"Check its read permissions, e.g. `chmod +r '{source}'`.",
        )

    suffix = path.suffix.lower()

    if suffix == CSV_EXTENSION or suffix == TSV_EXTENSION:
        return load_csv_or_tsv_ligand_library(
            path, smiles_column=smiles_column, id_column=id_column,
        )
    if suffix == XLSX_EXTENSION:
        return load_xlsx_ligand_library(
            path, smiles_column=smiles_column, id_column=id_column, sheet=sheet,
        )
    if suffix in SMI_LIGAND_EXTENSIONS:
        return load_smi_ligand_library(path)
    if suffix in (SDF_EXTENSION, SD_EXTENSION):
        return load_sdf_ligand_library(path)
    if suffix == MOL2_EXTENSION:
        return load_mol2_ligand_library(path, timeout=timeout)
    if suffix == PDB_EXTENSION:
        return load_pdb_ligand_source(path, timeout=timeout)
    if suffix == PDBQT_EXTENSION:
        return [load_pdbqt_ligand_source(
            path, companion_chemistry=chemistry_reference,
            allow_bare_passthrough=allow_bare_pdbqt_passthrough,
        )]

    raise LigandPreparationError(
        f"Unsupported ligand-library input format '{suffix}' for '{path}'."
    )


def load_ligand_directory(
    directory: Path, *,
    smiles_column: Optional[str] = None, id_column: Optional[str] = None,
    sheet: Optional[str] = None, allow_bare_pdbqt_passthrough: bool = False,
    timeout: Optional[float] = None,
) -> list[LigandCandidate]:
    """
    DD-091: a DIRECTORY of per-molecule ligand files loaded as ONE
    combined library -- the common "folder of individual structures"
    batch-docking layout (one SDF/MOL2/`.smi` per compound). Every
    supported file (`LIGAND_DIRECTORY_EXTENSIONS`) is read through the
    SAME single-file loaders that back `discover_ligand_candidates`, in
    deterministic filename-sorted order, and the results concatenated --
    there is no format-specific parsing here, only orchestration. Files
    of any other type (a stray `README`, a `.png`) are ignored; an empty
    or ligand-free directory is a hard error, never a silent empty
    library.

    DD-092: when `allow_bare_pdbqt_passthrough` is set (docking only),
    `.pdbqt` files in the folder are ALSO collected -- a folder of
    PyRx/AutoDock-prepared PDBQTs is a common docking input -- and each
    is docked as-is.

    Identity is filename-aware, because a folder of individual files is
    named at the FILE level:

    * A file that yields a single record with no embedded name adopts
      the file's stem as its identifier (`id_source="filename_stem"`) --
      so `100003687_uff.sdf` docks as `100003687_uff`, the name the user
      actually gave it, not an anonymous `row_1`.
    * A file that yields several records with only synthetic ids gets
      each record's id prefixed with the file stem (`<stem>_row_<n>`),
      keeping identifiers unique across the whole directory.
    * A record carrying its own embedded name (SDF `_Name`, a `.smi`
      name column, a table id) keeps that name unchanged -- the file's
      own declared identity always wins.
    """

    collected_extensions = LIGAND_DIRECTORY_EXTENSIONS + (
        (PDBQT_EXTENSION,) if allow_bare_pdbqt_passthrough else ()
    )
    files = sorted(
        entry for entry in directory.iterdir()
        if entry.is_file() and entry.suffix.lower() in collected_extensions
    )
    if not files:
        raise LigandPreparationError(
            f"Directory '{directory}' contains no ligand files.",
            fix_suggestion=(
                "Put per-molecule ligand files "
                f"({', '.join(collected_extensions)}) in the folder, "
                "or point --ligands at a single library file / SMILES string."
            ),
        )

    combined: list[LigandCandidate] = []
    empty_files: list[Path] = []
    for file_path in files:
        try:
            file_candidates = discover_ligand_candidates(
                file_path, smiles_column=smiles_column,
                id_column=id_column, sheet=sheet,
                allow_bare_pdbqt_passthrough=allow_bare_pdbqt_passthrough,
                timeout=timeout,
            )
        except LigandPreparationError as error:
            # DD-405: a file with no compound loses no compound, so in a
            # folder it is skipped, said, and counted -- never the whole
            # folder refused for one stray empty file.
            if not error.no_compound:
                raise
            logger.warning("Skipping '%s' in the ligand folder: it holds no compound.", file_path)
            empty_files.append(file_path)
            continue
        stem = file_path.stem
        single_record = len(file_candidates) == 1
        for candidate in file_candidates:
            if candidate.id_source == "synthetic_row_index":
                new_identifier = stem if single_record else f"{stem}_{candidate.identifier}"
                combined.append(replace(
                    candidate, identifier=new_identifier, id_source="filename_stem",
                ))
            else:
                combined.append(candidate)

    if not combined:
        raise LigandPreparationError(
            f"Ligand directory '{directory}' holds no compound: its {len(empty_files)} "
            "ligand file(s) are all empty.",
            fix_suggestion="Point `ligands` at the folder or file that holds your compounds.",
        )
    logger.info(
        "Loaded %d ligand candidate(s) from %d file(s) in directory '%s'%s.",
        len(combined), len(files) - len(empty_files), directory,
        f" ({len(empty_files)} empty file(s) skipped)" if empty_files else "",
    )
    return combined


# ==========================================================
# Duplicate-integrity validation (DD-045)
# ==========================================================


def _parse_candidate_mol(candidate: LigandCandidate) -> Optional["Chem.Mol"]:
    """
    Lightweight, embedding-free parse of one candidate's raw chemistry
    (SMILES or sdf_block) into a sanitized, IMPLICIT-hydrogen 2D RDKit
    Mol -- shared by every whole-library pre-pass that needs a Mol
    without paying for `LigandPreparer`'s full 3D/force-field pipeline
    (duplicate-integrity canonicalization, DD-045; descriptor-based
    property filtering, DD-055A). Returns None for anything that can't
    even be sanitized -- that failure is reported properly,
    per-candidate, by `LigandPreparer.prepare()` later; this never
    raises.

    Deliberately NEVER calls `Chem.AddHs()`: RDKit's own
    `NumRotatableBonds`/`NumHAcceptors` (via `Lipinski`/
    `rdMolDescriptors`, cross-checked directly) give DIFFERENT,
    inflated answers on an explicit-hydrogen Mol for the exact same
    molecule (confirmed empirically: real aspirin SMILES scores 2
    rotatable bonds/3 HBA on the implicit-H Mol this function returns,
    consistently across `Descriptors`/`Lipinski`/`rdMolDescriptors`,
    vs. 3/4 on an `AddHs`-processed Mol) -- the implicit-H Mol is the
    scientifically correct, RDKit-canonical input for these
    descriptors, not an arbitrary convention choice.
    """

    Chem, _ = _require_rdkit()
    try:
        if candidate.smiles is not None:
            with _rdkit_log_blocked():
                mol = Chem.MolFromSmiles(candidate.smiles)
        else:
            mol = Chem.MolFromMolBlock(candidate.sdf_block, sanitize=True)
        return mol
    except Exception:
        return None


def _rdkit_log_blocked():
    """
    Review of 2026-11-12 (beginner): RDKit prints "SMILES Parse Error ... for input: 'this'" (the first
    word only) to stderr before our own error names the row and the whole string. Where we raise our own
    error for a failed parse, RDKit's line is silenced for the duration of the parse.
    """

    from rdkit import rdBase

    return rdBase.BlockLogs()


def _cheap_canonical_smiles(candidate: LigandCandidate) -> Optional[str]:
    """
    A lightweight parse+sanitize+canonicalize used ONLY for the
    duplicate-integrity pre-pass -- never the full 3D/force-field
    pipeline. Returns None for a candidate that can't even be
    sanitized (that failure is reported properly, per-candidate, by
    `LigandPreparer.prepare()` later -- this pre-pass never raises).
    """

    mol = _parse_candidate_mol(candidate)
    if mol is None:
        return None
    Chem, _ = _require_rdkit()
    try:
        return Chem.MolToSmiles(Chem.RemoveHs(mol), canonical=True)
    except Exception:
        return None


# ==========================================================
# Property-based ligand filtering (DD-055/DD-055A)
# ==========================================================

#
# Canonical descriptor-name -> RDKit computation. Deliberately the ONE
# place these eight names map to real RDKit calls -- `workflow_config.py`
# only validates that a configured name is one of these keys, never
# duplicates the mapping. Every function takes the implicit-hydrogen
# Mol `_parse_candidate_mol` returns (see that function's docstring for
# why explicit hydrogens must never be added first).
#
def _property_filter_descriptor_functions():
    """
    Deferred RDKit import (matches `_require_rdkit`'s own convention --
    RDKit is optional at module-import time, required only when this
    is actually called).
    """

    from rdkit import Chem
    from rdkit.Chem import Crippen, Descriptors, QED, rdMolDescriptors

    return {
        "molecular_weight": Descriptors.MolWt,
        "logp": Crippen.MolLogP,
        "tpsa": Descriptors.TPSA,
        "rotatable_bonds": lambda mol: float(Descriptors.NumRotatableBonds(mol)),
        "hbd": lambda mol: float(Descriptors.NumHDonors(mol)),
        "hba": lambda mol: float(Descriptors.NumHAcceptors(mol)),
        "heavy_atom_count": lambda mol: float(Descriptors.HeavyAtomCount(mol)),
        "formal_charge": lambda mol: float(Chem.GetFormalCharge(mol)),
        # DD-163: fraction of sp3 carbons (Lovering et al. 2009,
        # J. Med. Chem. -- "escape from flatland") -- a real, distinct
        # descriptor from the eight above, not a derivative of them.
        "fraction_csp3": rdMolDescriptors.CalcFractionCSP3,
        "ring_count": lambda mol: float(rdMolDescriptors.CalcNumRings(mol)),
        "aromatic_ring_count": lambda mol: float(rdMolDescriptors.CalcNumAromaticRings(mol)),
        # `useLegacyImplementation=False` is RDKit's own current-recommended
        # stereocenter perception (its docs mark the legacy path deprecated);
        # `includeUnassigned=True` counts a stereocenter even when the input
        # SMILES/molblock left its configuration unspecified -- the
        # filtering-relevant question is "how many stereocenters does this
        # skeleton have", not "how many were the depositor bothered to draw".
        "stereocenter_count": lambda mol: float(len(
            Chem.FindMolChiralCenters(
                mol, includeUnassigned=True, useLegacyImplementation=False,
            )
        )),
        # DD-163: QED (Bickerton et al. 2012, Nature Chemistry) -- RDKit's
        # own implementation, used verbatim, never recomputed or
        # reweighted. A single 0-1 desirability score, not a pass/fail
        # rule -- min/max thresholds apply exactly like any other
        # descriptor here.
        "qed": QED.qed,
    }


PROPERTY_FILTER_DESCRIPTOR_NAMES = frozenset(
    ("molecular_weight", "logp", "tpsa", "rotatable_bonds", "hbd", "hba",
     "heavy_atom_count", "formal_charge",
     "fraction_csp3", "ring_count", "aromatic_ring_count", "stereocenter_count", "qed")
)

# DD-163: `druglikeness_filter.qed` (workflow_config.py) is a second,
# top-level spelling for the SAME "qed" descriptor above -- merged into
# `property_filter`'s own threshold dict at config-resolution time,
# identical dual-spelling precedent to `admet_filter`/`admet_prediction`.
# Configuring 'qed' under both `druglikeness_filter` and
# `property_filter.descriptors` in the same document is a hard error
# (workflow_config.py), never a silent merge.


def apply_property_filter(
    candidates: list[LigandCandidate],
    thresholds: dict[str, tuple[Optional[float], Optional[float]]],
) -> tuple[list[int], list[tuple[int, str]]]:
    """
    DD-055A: one whole-library, upfront, embedding-free pass -- same
    shape as `validate_duplicate_integrity` (index in, index out,
    computed once per candidate via `_parse_candidate_mol`, never
    `LigandPreparer`'s 3D pipeline). `thresholds` maps a descriptor
    name (one of `PROPERTY_FILTER_DESCRIPTOR_NAMES`) to an already-
    validated `(min, max)` pair, either of which may be `None`. Empty
    `thresholds` (property_filter absent/disabled) is a no-op --
    every candidate passes trivially, identical to the section being
    absent (DD-052-style backward compatibility).

    Every enabled descriptor AND-combines (DD-055 PART 6): a candidate
    is rejected on its FIRST violated descriptor, in `thresholds`'
    (YAML declaration) order -- remaining descriptors for that
    candidate are never computed, satisfying "avoid unnecessary RDKit
    work"/"each compound should compute descriptors only once".

    A candidate whose chemistry can't even be parsed passes through
    UNFILTERED here -- that is a preparation failure, not a
    property-filter rejection, and is reported properly by
    `LigandPreparer.prepare()` later (identical precedent to
    `validate_duplicate_integrity`'s own cheap pre-pass never raising
    on unparseable input).

    Returns `(passed_indices, rejections)`:
    * `passed_indices` -- original-list indices that survived, in
      original order (never re-sorted) -- callers must index the
      ORIGINAL `candidates` list with these, never `enumerate()` a
      filtered copy, so `duplicate_flags` (also keyed by original
      index) stays correctly aligned.
    * `rejections` -- `(index, human_readable_reason)` pairs, in
      original order.
    """

    if not thresholds:
        return list(range(len(candidates))), []

    descriptor_functions = _property_filter_descriptor_functions()

    passed: list[int] = []
    rejections: list[tuple[int, str]] = []

    for index, candidate in enumerate(candidates):
        mol = _parse_candidate_mol(candidate)
        if mol is None:
            passed.append(index)
            continue

        rejection_reason: Optional[str] = None
        for name, (lo, hi) in thresholds.items():
            value = descriptor_functions[name](mol)
            if lo is not None and value < lo:
                rejection_reason = (
                    f"{name}={value:.4g} is below the configured minimum ({lo:g})"
                )
                break
            if hi is not None and value > hi:
                rejection_reason = (
                    f"{name}={value:.4g} exceeds the configured maximum ({hi:g})"
                )
                break

        if rejection_reason is not None:
            rejections.append((index, rejection_reason))
        else:
            passed.append(index)

    return passed, rejections


# ==========================================================
# ADMET-based ligand filtering (DD-056/DD-056A/DD-056B)
# ==========================================================


def apply_admet_filter(
    candidates: list[LigandCandidate],
    endpoint_thresholds: dict[str, tuple[Optional[float], Optional[float]]],
) -> tuple[list[int], list[tuple[int, str]]]:
    """
    DD-056B/DD-056C: one whole-library, upfront ADMET-AI batched
    prediction pass -- same index-in/index-out shape as
    `apply_property_filter` (DD-055A) immediately above.
    `endpoint_thresholds` maps an internal endpoint key (`"bbb"`/
    `"hia"`/`"herg"` -- DD-056C scope; see
    `admet_backend.ADMET_ENDPOINT_COLUMNS`) to an already-validated
    `(min, max)` pair, either of which may be `None` -- the SAME
    min/max shape `apply_property_filter` uses for its own
    `thresholds`, generalized here in DD-056C from DD-056B's original
    min-only `dict[str, float]` (BBB was the only endpoint then, so
    min-only and min-or-max were indistinguishable; `hia`/`herg` are
    the first two endpoints to actually need both directions). Empty
    `endpoint_thresholds` (admet_prediction absent/disabled, or enabled
    with every configured endpoint itself turned off) is a no-op --
    every candidate passes trivially, and `admet_backend` is never even
    imported, so no optional-dependency check is triggered by this
    function alone (RunEngine's own fail-fast check, driven by
    `admet_prediction.enabled`, is independent and always runs first --
    see run_engine.py).

    Every enabled endpoint AND-combines, identical policy to
    `apply_property_filter`: a candidate is rejected on its FIRST
    violated endpoint, in `endpoint_thresholds`' order -- and, within
    one endpoint, on whichever of `probability_min`/`probability_max`
    is violated first (min checked before max, identical order to
    `apply_property_filter`'s own per-descriptor check). A candidate
    with BOTH thresholds set must lie within the inclusive
    `[probability_min, probability_max]` range to pass.

    A candidate whose chemistry can't even be parsed passes through
    UNFILTERED here -- same precedent as `apply_property_filter`: that
    is a preparation failure, not an ADMET rejection, reported properly
    by `LigandPreparer.prepare()` later. Unparseable candidates are
    also simply never sent to admet-ai at all (no wasted slot in the
    one batched call).

    Raises `ADMETPredictionError` -- naming the endpoint and expected
    column, never a raw `KeyError` -- if a configured endpoint's column
    is absent from admet-ai's own returned prediction (e.g. a future
    admet-ai release renaming `HIA_Hou`).

    Returns `(passed_indices, rejections)` in the same original-index,
    original-order contract as `apply_property_filter`.
    """

    outcome = apply_admet_filter_annotated(candidates, endpoint_thresholds)
    return outcome.passed, outcome.rejections


def _admet_input_smiles(smiles: str) -> str:
    """
    The string ADMET-AI is asked to score: the largest fragment, neutralised.
    ADMET-AI is trained on neutral parent compounds, so scoring a salt or
    solvate together with its counter-ion or water scores a different
    molecule. Only the model input changes; the candidate's own SMILES
    (what is written to the survivors file) is untouched. Deferred RDKit
    import, as everywhere in this module.
    """

    from rdkit import Chem
    from rdkit.Chem.MolStandardize import rdMolStandardize

    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return smiles
    mol = rdMolStandardize.LargestFragmentChooser().choose(mol)
    mol = rdMolStandardize.Uncharger().uncharge(mol)
    return Chem.MolToSmiles(mol)


@dataclass
class AdmetFilterOutcome:
    """
    Filter-upgrade U1/U5: everything one ADMET pass learned, keyed by
    ORIGINAL candidate index (never by SMILES, DD-045).

    * `passed`/`rejections` -- identical contract to `apply_admet_filter`.
    * `values` -- raw probability per configured endpoint, for every
      candidate that was predicted.
    * `flags` -- `flag`-mode endpoints only: True when the value satisfies
      the configured threshold, False when it violates it (compound kept).
    * `flagged` -- kept compounds that violated at least one `flag`
      endpoint; reported as "flagged, not removed", never as rejected.
    * `invalid` -- candidates whose chemistry could not be parsed; they
      are not sent to ADMET-AI and pass through unfiltered (DD-055A).
    * `no_prediction` -- predicted candidates for which a configured
      endpoint value is missing or NaN. A hard endpoint rejects them; a
      `flag` endpoint keeps them. Either way they are counted and listed.
    """

    passed: list[int]
    rejections: list[tuple[int, str]]
    values: dict[int, dict[str, float]] = field(default_factory=dict)
    flags: dict[int, dict[str, bool]] = field(default_factory=dict)
    flagged: list[int] = field(default_factory=list)
    invalid: list[int] = field(default_factory=list)
    no_prediction: list[int] = field(default_factory=list)


def _is_missing_probability(value) -> bool:
    #
    # Only a float NaN counts as "missing". None or a non-numeric value is
    # NOT swallowed here: the hard path shared with run/dock has always
    # raised TypeError on those (`None < lo`), and turning a crash into a
    # silent pass is not part of this change.
    #
    return value != value


def apply_admet_filter_annotated(
    candidates: list[LigandCandidate],
    endpoint_thresholds: dict[str, tuple[Optional[float], Optional[float]]],
    endpoint_modes: Optional[dict[str, str]] = None,
) -> AdmetFilterOutcome:
    """
    The one ADMET pass behind `apply_admet_filter` (DD-056B/DD-056C --
    see that function's docstring for the full contract, which this
    preserves exactly when `endpoint_modes` is empty/None) extended with
    per-endpoint modes (filter-upgrade U1). An endpoint absent from
    `endpoint_modes` is `hard`: rejected on its first violated threshold,
    in `endpoint_thresholds` order. `flag` evaluates the same threshold
    but never rejects.
    """

    modes = endpoint_modes or {}
    if not endpoint_thresholds:
        return AdmetFilterOutcome(list(range(len(candidates))), [])

    from .admet_backend import ADMET_ENDPOINT_COLUMNS, predict_admet_batch

    #
    # Two phases: admet-ai's predict() is called exactly ONCE for the
    # whole library (DD-056A section 7); the parseable subset's canonical
    # SMILES are batched first and results matched back to their ORIGINAL
    # index, never admet-ai's SMILES-string index (duplicate structures
    # under different identifiers are allowed, DD-045).
    #
    parseable_indices: list[int] = []
    invalid: list[int] = []
    smiles_batch: list[str] = []
    for index, candidate in enumerate(candidates):
        smiles = _cheap_canonical_smiles(candidate)
        if smiles is not None:
            parseable_indices.append(index)
            smiles_batch.append(_admet_input_smiles(smiles))
        else:
            invalid.append(index)

    predictions = predict_admet_batch(smiles_batch)
    index_to_prediction = dict(zip(parseable_indices, predictions))

    #
    # DD-056C: every CONFIGURED endpoint's column must exist in a real
    # prediction row before the per-candidate loop -- an incompatible
    # admet-ai release fails with a clear Dock2MD error, not a KeyError.
    #
    if predictions:
        sample_prediction = predictions[0]
        for endpoint_key in endpoint_thresholds:
            column = ADMET_ENDPOINT_COLUMNS[endpoint_key]
            if column not in sample_prediction:
                raise ADMETPredictionError(
                    f"ADMET backend does not expose endpoint '{endpoint_key}' "
                    f"(expected column '{column}').",
                    fix_suggestion=(
                        "This usually means an incompatible admet-ai version is "
                        "installed. Verify with:\n\n  pip show admet-ai\n\n"
                        "(expected: >=2.0.1,<2.1)."
                    ),
                )

    outcome = AdmetFilterOutcome(passed=[], rejections=[], invalid=invalid)

    for index in range(len(candidates)):
        prediction = index_to_prediction.get(index)
        if prediction is None:
            outcome.passed.append(index)
            continue

        rejection_reason: Optional[str] = None
        values: dict[str, float] = {}
        flags: dict[str, bool] = {}
        missing = False
        for endpoint_key, (lo, hi) in endpoint_thresholds.items():
            raw = prediction[ADMET_ENDPOINT_COLUMNS[endpoint_key]]
            if _is_missing_probability(raw):
                missing = True
                #
                # A value that is not there cannot be shown to meet a hard
                # threshold, so a hard endpoint rejects with its own
                # message instead of letting `NaN < lo` (False) pass the
                # compound. A `flag` endpoint keeps it (counted below).
                #
                has_threshold = lo is not None or hi is not None
                if (
                    has_threshold and modes.get(endpoint_key, "hard") == "hard"
                    and rejection_reason is None
                ):
                    rejection_reason = (
                        f"{endpoint_key} has no ADMET prediction (missing value); "
                        "the configured threshold cannot be verified"
                    )
                continue
            value = raw
            values[endpoint_key] = float(value)

            violation: Optional[str] = None
            if lo is not None and value < lo:
                violation = (
                    f"{endpoint_key} probability={value:.4g} is below the "
                    f"configured minimum ({lo:g})"
                )
            elif hi is not None and value > hi:
                violation = (
                    f"{endpoint_key} probability={value:.4g} exceeds the "
                    f"configured maximum ({hi:g})"
                )

            mode = modes.get(endpoint_key, "hard")
            if mode == "flag":
                flags[endpoint_key] = violation is None
            elif mode == "hard" and violation is not None and rejection_reason is None:
                rejection_reason = violation

        outcome.values[index] = values
        if flags:
            outcome.flags[index] = flags
        if missing:
            outcome.no_prediction.append(index)

        if rejection_reason is not None:
            outcome.rejections.append((index, rejection_reason))
        else:
            outcome.passed.append(index)
            if flags and not all(flags.values()):
                outcome.flagged.append(index)

    return outcome


# ==========================================================
# Structural-alert filtering (DD-163)
# ==========================================================

# Canonical catalog-name -> RDKit's own `FilterCatalogParams.FilterCatalogs`
# enum member. Every one of these ships inside core RDKit itself (confirmed
# against the installed rdkit==2025.09.5's `FilterCatalogParams.FilterCatalogs`
# enum) -- no new dependency, and each catalog is a literature-provenance
# structural-alert set, never an invented SMARTS pattern:
#   PAINS -- Baell & Holloway 2010, J. Med. Chem. (pan-assay interference)
#   BRENK -- Brenk et al. 2008, ChemMedChem (unwanted/reactive groups)
#   NIH   -- Doveston et al./NIH's own screening-deck exclusion list
#   ZINC  -- ZINC database's own "drug-like" exclusion filters
STRUCTURAL_ALERT_CATALOG_NAMES = ("pains", "brenk", "nih", "zinc")


def _structural_alert_catalog_enum_members():
    from rdkit.Chem.FilterCatalog import FilterCatalogParams

    return {
        "pains": FilterCatalogParams.FilterCatalogs.PAINS,
        "brenk": FilterCatalogParams.FilterCatalogs.BRENK,
        "nih": FilterCatalogParams.FilterCatalogs.NIH,
        "zinc": FilterCatalogParams.FilterCatalogs.ZINC,
    }


def apply_structural_alert_filter(
    candidates: list[LigandCandidate],
    catalogs: Sequence[str],
) -> tuple[list[int], list[tuple[int, str]]]:
    """
    DD-163: one whole-library, embedding-free pass, same index-in/
    index-out shape as `apply_property_filter`/`apply_admet_filter`.
    `catalogs` is an already-validated subsequence of
    `STRUCTURAL_ALERT_CATALOG_NAMES` (workflow_config.py) -- an empty
    sequence (structural_alert_filter absent/disabled) is a no-op,
    identical precedent to empty `thresholds`/`endpoint_thresholds`.

    A candidate is rejected if it matches ANY enabled catalog (OR
    across catalogs -- each is an independent literature alert list,
    not an AND-combined threshold the way physicochemical descriptors
    are). Catalogs are checked in `catalogs`' own order; the FIRST
    matching catalog's first matched entry names the rejection reason,
    so a candidate hitting several alerts still gets one clear message
    rather than an unbounded list.

    A candidate whose chemistry can't even be parsed passes through
    UNFILTERED, same precedent as every other filter in this module --
    that is a preparation failure, not a structural-alert rejection.
    """

    if not catalogs:
        return list(range(len(candidates))), []

    from rdkit.Chem.FilterCatalog import FilterCatalog, FilterCatalogParams

    enum_members = _structural_alert_catalog_enum_members()
    # One single-catalog FilterCatalog per requested name, built once --
    # never rebuilt per-candidate -- so a match can be attributed to the
    # specific catalog that raised it, not just "some enabled catalog".
    catalog_instances: list[tuple[str, FilterCatalog]] = []
    for name in catalogs:
        params = FilterCatalogParams()
        params.AddCatalog(enum_members[name])
        catalog_instances.append((name, FilterCatalog(params)))

    passed: list[int] = []
    rejections: list[tuple[int, str]] = []

    for index, candidate in enumerate(candidates):
        mol = _parse_candidate_mol(candidate)
        if mol is None:
            passed.append(index)
            continue

        rejection_reason: Optional[str] = None
        for name, catalog in catalog_instances:
            match = catalog.GetFirstMatch(mol)
            if match is not None:
                rejection_reason = f"matches {name} structural alert: {match.GetDescription()}"
                break

        if rejection_reason is not None:
            rejections.append((index, rejection_reason))
        else:
            passed.append(index)

    return passed, rejections


def validate_duplicate_integrity(
    candidates: list[LigandCandidate],
) -> dict[int, tuple[Optional[str], bool]]:
    """
    DD-045: duplicate IDs pointing at genuinely different chemistry is
    a hard, whole-library error (a data-integrity fault -- mirrors
    `read_score_csv`'s whole-manifest-invalidating errors). Duplicate
    IDs with identical chemistry, and duplicate structures under
    different IDs, are both ALLOWED but flagged, never merged.

    Returns a mapping from each candidate's position (index into
    `candidates`) to `(duplicate_id_flag, duplicate_structure_flag)`,
    to be folded into that candidate's eventual
    `LigandPreparationProvenance`.
    """

    by_id: dict[str, list[int]] = {}
    by_structure: dict[str, list[int]] = {}
    canonical_by_index: dict[int, Optional[str]] = {}

    for index, candidate in enumerate(candidates):
        canonical = _cheap_canonical_smiles(candidate)
        canonical_by_index[index] = canonical
        by_id.setdefault(candidate.identifier, []).append(index)
        if canonical is not None:
            by_structure.setdefault(canonical, []).append(index)

    flags: dict[int, tuple[Optional[str], bool]] = {i: (None, False) for i in range(len(candidates))}

    for identifier, indices in by_id.items():
        if len(indices) < 2:
            continue
        canonicals = {canonical_by_index[i] for i in indices}
        if len(canonicals) > 1:
            raise LigandPreparationError(
                f"Duplicate identifier '{identifier}' maps to {len(canonicals)} "
                "genuinely different chemical structures -- a reused "
                "identifier pointing at different chemistry is a "
                "data-integrity fault, rejected outright (DD-045)."
            )
        for i in indices:
            flag, dup_struct = flags[i]
            flags[i] = ("duplicate_id_same_chemistry", dup_struct)

    for canonical, indices in by_structure.items():
        if len(indices) < 2:
            continue
        identifiers = {candidates[i].identifier for i in indices}
        if len(identifiers) < 2:
            continue  # same identifier, already handled above
        for i in indices:
            dup_id, _ = flags[i]
            flags[i] = (dup_id, True)

    return flags


# ==========================================================
# LigandPreparer (parse -> 3D policy -> force-field policy)
# ==========================================================


def _has_valid_3d(mol: "Chem.Mol") -> bool:
    if mol.GetNumConformers() == 0:
        return False
    conf = mol.GetConformer()
    if not conf.Is3D():
        return False
    # DD-502: MOL2 files and 3D-tagged flat SDFs report `conf.Is3D() == True`
    # even when every atom lies in the z = 0 plane. Require at least one
    # non-zero z coordinate (same criterion as `_refuse_flat_reference`) so
    # flat 2D inputs cannot skip 3D embedding or bypass DD-500.
    n_atoms = mol.GetNumAtoms()
    if n_atoms < 2:
        return True
    return any(abs(conf.GetAtomPosition(i).z) > 1e-6 for i in range(n_atoms))


def _unspecified_stereocenter_count(mol: "Chem.Mol") -> int:
    Chem, _ = _require_rdkit()
    centers = Chem.FindMolChiralCenters(
        mol, includeUnassigned=True, useLegacyImplementation=False,
    )
    # '?' for unassigned tetrahedral centers; 'NoValue' for wavy/either bonds (MDL cfg=4)
    return sum(1 for _, cip in centers if cip in ("?", "NoValue"))


def _unspecified_double_bond_count(mol: "Chem.Mol") -> int:
    """Double bonds that could be E or Z but are not specified (DD-480/DD-500)."""
    Chem, _ = _require_rdkit()
    return sum(
        1 for info in Chem.FindPotentialStereo(mol)
        if info.type == Chem.StereoType.Bond_Double
        and info.specified in (
            Chem.StereoSpecified.Unspecified,
            Chem.StereoSpecified.Unknown,
        )
    )


def _has_bonded_disallowed_metal(mol: "Chem.Mol") -> bool:
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() in _DISALLOWED_BONDED_METAL_ATOMIC_NUMS and atom.GetDegree() > 0:
            return True
    return False


class LigandPreparer:
    """
    The single, engine-agnostic ligand-preparation pipeline shared by
    every `DockingRunner` (see DD-047, part 1). Never writes an
    engine-native file -- see `PreparedLigand.write_sdf` and each
    runner's own `prepare_ligand()`.
    """

    def __init__(
        self, *,
        n_conformers: int = DEFAULT_ETKDG_CONFORMERS,
        seed: int = DEFAULT_ETKDG_SEED,
        optimize_existing_3d: bool = False,
        allow_salts: bool = False,
        salt_option_hint: str = "allow_salts=True",
        undefined_stereo: str = "warn",
        undefined_stereo_option_hint: str = "undefined_stereo='warn'",
    ):
        self.n_conformers = n_conformers
        self.seed = seed
        self.optimize_existing_3d = optimize_existing_3d
        self.allow_salts = allow_salts
        # How the CALLING command spells the salt opt-in, quoted by the
        # rejection message (DD-260): `--allow-salts` for dock/run,
        # `structure.allow_salts: true` for chembl retrieve. The default
        # is the Python-API spelling of this constructor's own keyword.
        self.salt_option_hint = salt_option_hint
        self.undefined_stereo = validate_undefined_stereo_policy(undefined_stereo)
        self.undefined_stereo_option_hint = undefined_stereo_option_hint

    # ------------------------------------------------------

    def prepare(self, candidate: LigandCandidate) -> PreparedLigand:
        Chem, AllChem = _require_rdkit()

        if candidate.docking_ready_pdbqt is not None:
            #
            # DD-092: a docking-ready PDBQT carries no reconstructed
            # chemistry to prepare -- it is docked as-is by the docking
            # capability, which bypasses `prepare()` entirely. Reaching
            # here means something tried to reconstruct/analyze it.
            #
            raise LigandPreparationError(
                f"'{candidate.identifier}' is a docking-ready PDBQT "
                "(DD-092) and has no chemistry to prepare -- it can be "
                "docked as-is, but reconstruction/interaction analysis "
                "needs a chemistry source (annotated PDBQT, companion "
                "SDF/MOL2 via --ligand-reference, or an SDF/SMILES "
                "library).",
            )

        # DD-172: this is the real point every docking/reconstruction
        # ligand goes through RDKit chemistry (parsing, embedding, or
        # sanitization) -- the guard above already ruled out the one
        # `prepare()` path (docking-ready PDBQT) that never touches it.
        record_use("rdkit", detail="ligand preparation")

        if candidate.smiles is not None:
            mol = self._parse_smiles(candidate, Chem)
        else:
            mol = self._parse_structure_block(candidate, Chem)

        mol = self._reject_salts(candidate, mol)

        unspecified_before = _unspecified_stereocenter_count(mol)
        unspecified_bonds_before = _unspecified_double_bond_count(mol)

        has_3d = _has_valid_3d(mol)

        force_field: Optional[str] = None
        force_field_variant: Optional[str] = None
        optimization_status = "not_applicable"
        embedding_method: Optional[str] = None
        fallback_used = False

        if has_3d and not self.optimize_existing_3d:
            #
            # DD-039: preserve-by-default -- no embedding, no
            # optimization, coordinates untouched.
            #
            source_3d = "input"
            optimization_status = "preserved_no_opt"
            stereochemistry_source = "input"
        elif has_3d and self.optimize_existing_3d:
            #
            # Opt-in re-optimization of the EXISTING conformer in place
            # (EV-PREP-006's real MMFF94 re-optimization benchmark) --
            # deliberately NOT ETKDG re-embedding, which would discard
            # the input geometry entirely rather than refining it.
            # source_3d stays "input": the 3D origin is still the
            # user's input, only its geometry was refined.
            #
            mol, force_field, force_field_variant, optimization_status, fallback_used = (
                self._optimize_existing(candidate, mol, Chem, AllChem)
            )
            source_3d = "input"
            stereochemistry_source = "input"
        else:
            if (unspecified_before or unspecified_bonds_before) and self.undefined_stereo == "refuse":
                # DD-500: opt-in refusal BEFORE ETKDG/MMFF so an input with
                # unspecified stereocentres or E/Z double bonds is never
                # embedded as an arbitrary stereoisomer when the caller
                # requested strict stereochemical completeness.
                err = LigandPreparationError(
                    f"Ligand '{candidate.identifier}': input leaves "
                    f"{unspecified_before} stereocentre(s) and "
                    f"{unspecified_bonds_before} double bond(s) unspecified; "
                    "refusing to choose one stereoisomer arbitrarily during "
                    "3-D embedding (undefined_stereo='refuse').",
                    expected=(
                        "isomeric SMILES or 3-D structure specifying every "
                        "tetrahedral stereocentre and E/Z double bond"
                    ),
                    found=(
                        f"{unspecified_before} unspecified stereocentre(s), "
                        f"{unspecified_bonds_before} unspecified double bond(s)"
                    ),
                    fix_suggestion=(
                        "Provide an isomeric SMILES or 3-D structure naming the "
                        "intended stereoisomer, or allow arbitrary embedding with "
                        f"{self.undefined_stereo_option_hint}."
                    ),
                )
                err.undefined_stereo_rejection = True
                raise err

            mol, force_field, force_field_variant, optimization_status, fallback_used = (
                self._embed_and_optimize(candidate, mol, Chem, AllChem)
            )
            embedding_method = (
                f"etkdgv3;n_conformers={self.n_conformers};seed={self.seed}"
            )
            source_3d = "etkdg_generated"
            #
            # DD-041: a stereocenter left unspecified in the INPUT that
            # ETKDG had to resolve during embedding is flagged --
            # never silently accepted as though the input specified it.
            #
            stereochemistry_source = (
                "arbitrarily_assigned_during_embedding"
                if (unspecified_before or unspecified_bonds_before) else "input"
            )
            if unspecified_before or unspecified_bonds_before:
                # DD-480: the flag above reached no output; say it where a
                # user can see it. One isomer was docked, and it was not
                # chosen by the input.
                logger.warning(
                    "Ligand '%s': the input leaves %d stereocentre(s) and %d "
                    "double bond(s) unspecified; the 3-D embedding chose one "
                    "isomer arbitrarily, and only that isomer was prepared. "
                    "Give an isomeric SMILES to dock a specific isomer.",
                    candidate.identifier, unspecified_before, unspecified_bonds_before,
                )

        canonical_smiles = Chem.MolToSmiles(Chem.RemoveHs(mol), canonical=True)

        provenance = LigandPreparationProvenance(
            identifier=candidate.identifier,
            id_source=candidate.id_source,
            original_format=candidate.original_format,
            source_table_path=str(candidate.source_table_path) if candidate.source_table_path else None,
            source_row_number=candidate.source_row_number,
            original_smiles=candidate.smiles,
            canonical_smiles=canonical_smiles,
            source_3d=source_3d,
            embedding_method=embedding_method,
            stereochemistry_source=stereochemistry_source,
            force_field=force_field,
            force_field_variant=force_field_variant,
            optimization_status=optimization_status,
            fallback_used=fallback_used,
            chemistry_companion_path=(
                str(candidate.chemistry_companion_path) if candidate.chemistry_companion_path else None
            ),
        )

        return PreparedLigand(identifier=candidate.identifier, rdkit_mol=mol, provenance=provenance)

    # ------------------------------------------------------

    def _parse_smiles(self, candidate: LigandCandidate, Chem) -> "Chem.Mol":
        if not isinstance(candidate.smiles, str):
            # Spreadsheet loaders hand back numbers/dates/booleans for
            # cells that only look like text -- a non-str SMILES is a
            # per-ligand input defect, not a programming error.
            raise LigandPreparationError(
                f"'{candidate.identifier}': SMILES must be text, got "
                f"{type(candidate.smiles).__name__} {candidate.smiles!r} "
                f"(row {candidate.source_row_number} of "
                f"'{candidate.source_table_path}')."
            )
        smiles = candidate.smiles.strip()
        if not smiles:
            raise LigandPreparationError(
                f"'{candidate.identifier}': missing/blank SMILES "
                f"(row {candidate.source_row_number} of "
                f"'{candidate.source_table_path}')."
            )
        with _rdkit_log_blocked():  # the error below names the row; RDKit's own stderr line does not
            mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            raise LigandPreparationError(
                f"'{candidate.identifier}': invalid SMILES {smiles!r} "
                f"(row {candidate.source_row_number} of "
                f"'{candidate.source_table_path}')."
            )
        self._reject_empty_molecule(candidate, mol)
        return mol

    @staticmethod
    def _reject_empty_molecule(candidate: LigandCandidate, mol: "Chem.Mol") -> None:
        # RDKit parses a zero-atom mol block (and dummy-only SMILES such
        # as ``**``) without complaint; the failure only surfaces later
        # as a RuntimeError/ValueError out of the embedder, which would
        # escape `prepare()` and take the whole batch down (issue #63).
        if mol.GetNumAtoms() == 0:
            raise LigandPreparationError(
                f"'{candidate.identifier}': molecule has no atoms."
            )
        if mol.GetNumHeavyAtoms() == 0:
            raise LigandPreparationError(
                f"'{candidate.identifier}': molecule has no real heavy "
                "atoms (only hydrogens and/or dummy '*' atoms) -- nothing "
                "to embed or dock."
            )

    def _parse_structure_block(self, candidate: LigandCandidate, Chem) -> "Chem.Mol":
        mol = Chem.MolFromMolBlock(candidate.sdf_block, sanitize=False, removeHs=False)
        if mol is None:
            raise LigandPreparationError(
                f"'{candidate.identifier}': failed to parse structure block."
            )
        try:
            Chem.SanitizeMol(mol)
        except Exception as exc:
            raise LigandPreparationError(
                f"'{candidate.identifier}': failed to sanitize structure -- {exc}"
            ) from exc
        # MolFromMolBlock(sanitize=False) skips RDKit's post-sanitization
        # stereochemistry perception; restore it so 2-D E/Z geometry and 3-D
        # bond/chiral stereo match MolFromMolBlock(sanitize=True) (DD-500).
        Chem.DetectBondStereochemistry(mol)
        Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
        self._reject_empty_molecule(candidate, mol)
        return mol

    def _reject_salts(self, candidate: LigandCandidate, mol: "Chem.Mol") -> "Chem.Mol":
        Chem, _ = _require_rdkit()
        frags = Chem.GetMolFrags(mol, asMols=False)
        if len(frags) <= 1:
            return mol
        if not self.allow_salts:
            error = LigandPreparationError(
                f"'{candidate.identifier}': {len(frags)} disconnected "
                f"fragments (salt) -- rejected by default (DD-045). Set "
                f"{self.salt_option_hint} to opt into the documented "
                "largest-fragment policy."
            )
            error.salt_rejection = True
            raise error
        #
        # Explicit opt-in largest-fragment policy: keep only the
        # fragment with the most heavy atoms. The mol is entirely
        # replaced by that fragment (own atom indices, own conformer if
        # any) -- nothing about the rejected fragment(s) survives.
        #
        largest = max(
            Chem.GetMolFrags(mol, asMols=True, sanitizeFrags=True),
            key=lambda frag: frag.GetNumHeavyAtoms(),
        )
        return largest

    def _embed_and_optimize(
        self, candidate: LigandCandidate, mol: "Chem.Mol", Chem, AllChem,
    ) -> tuple["Chem.Mol", str, str, str, bool]:
        mol = Chem.AddHs(mol, addCoords=_has_valid_3d(mol))

        params = AllChem.ETKDGv3()
        params.randomSeed = self.seed
        params.numThreads = 0

        try:
            conf_ids = AllChem.EmbedMultipleConfs(mol, numConfs=self.n_conformers, params=params)
        except (RuntimeError, ValueError) as exc:
            # The documented contract is "returns an empty list on
            # failure", but RDKit raises instead for some inputs (dummy
            # atoms trip an internal invariant in the BFGS minimizer).
            detail = str(exc).strip().splitlines()
            raise LigandPreparationError(
                f"'{candidate.identifier}': ETKDGv3 3D embedding failed -- "
                f"{type(exc).__name__}: {detail[0] if detail else 'no detail'}"
            ) from exc
        if not conf_ids:
            raise LigandPreparationError(
                f"'{candidate.identifier}': ETKDGv3 3D embedding failed "
                f"(0 of {self.n_conformers} conformers generated)."
            )

        fallback_used = False
        if AllChem.MMFFHasAllMoleculeParams(mol):
            force_field = "MMFF94"
            results = AllChem.MMFFOptimizeMoleculeConfs(mol, mmffVariant="MMFF94", maxIters=2000)
        else:
            if _has_bonded_disallowed_metal(mol):
                raise LigandPreparationError(
                    f"'{candidate.identifier}': contains a bonded alkaline-earth, "
                    "transition or post-transition metal (DD-040 set) with no "
                    "MMFF94 parameters -- UFF "
                    "is not a scientifically defensible fallback for "
                    "coordination chemistry (DD-040); rejected explicitly "
                    "rather than silently optimized with an inappropriate "
                    "force field."
                )
            if not AllChem.UFFHasAllMoleculeParams(mol):
                raise LigandPreparationError(
                    f"'{candidate.identifier}': no MMFF94 or UFF parameters "
                    "available for this chemistry (force_field_unparameterized)."
                )
            force_field = "UFF"
            fallback_used = True
            results = AllChem.UFFOptimizeMoleculeConfs(mol, maxIters=2000)

        #
        # DD-041: lowest-post-optimization-energy conformer wins.
        # `results[i] = (not_converged, energy)`.
        #
        best_index = min(range(len(results)), key=lambda i: results[i][1])
        best_conf_id = conf_ids[best_index]
        not_converged, _energy = results[best_index]
        optimization_status = "converged" if not_converged == 0 else "not_converged"

        for cid in list(mol.GetConformers()):
            if cid.GetId() != best_conf_id:
                mol.RemoveConformer(cid.GetId())

        mol.GetConformer().SetId(0)

        return mol, force_field, force_field, optimization_status, fallback_used

    def _optimize_existing(
        self, candidate: LigandCandidate, mol: "Chem.Mol", Chem, AllChem,
    ) -> tuple["Chem.Mol", str, str, str, bool]:
        """
        Opt-in re-optimization of the ALREADY-VALID existing conformer,
        in place -- never discards or re-embeds it (that is
        `_embed_and_optimize`'s job for genuinely 3D-less input only).
        Real benchmark (EV-PREP-006): MMFF94 on CID 3152's real
        deposited conformer converges and moves heavy atoms 0.41 A
        RMSD -- confirming this is a real, non-trivial geometry change,
        which is exactly why DD-039 makes it opt-in rather than default.
        """

        mol = Chem.AddHs(mol, addCoords=True)

        fallback_used = False
        if AllChem.MMFFHasAllMoleculeParams(mol):
            force_field = "MMFF94"
            not_converged = AllChem.MMFFOptimizeMolecule(mol, mmffVariant="MMFF94", maxIters=2000)
        else:
            if _has_bonded_disallowed_metal(mol):
                raise LigandPreparationError(
                    f"'{candidate.identifier}': contains a bonded alkaline-earth, "
                    "transition or post-transition metal (DD-040 set) with no "
                    "MMFF94 parameters -- UFF "
                    "is not a scientifically defensible fallback for "
                    "coordination chemistry (DD-040); rejected explicitly."
                )
            if not AllChem.UFFHasAllMoleculeParams(mol):
                raise LigandPreparationError(
                    f"'{candidate.identifier}': no MMFF94 or UFF parameters "
                    "available for this chemistry (force_field_unparameterized)."
                )
            force_field = "UFF"
            fallback_used = True
            not_converged = AllChem.UFFOptimizeMolecule(mol, maxIters=2000)

        optimization_status = "converged" if not_converged == 0 else "not_converged"
        return mol, force_field, force_field, optimization_status, fallback_used
