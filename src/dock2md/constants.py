"""
constants.py

Centralized constants used throughout Dock2MD.

Responsibilities
----------------
* Define supported structure formats
* Define PDB fixed-column positions
* Provide structural defaults
* Map AutoDock atom types to elements
* Define residue, metal, and cofactor sets
* Store shared workflow constants

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import tomllib
from importlib.metadata import PackageNotFoundError, version as _installed_version
from pathlib import Path


# ==========================================================
# File Extensions
# ==========================================================

PDB_EXTENSION = ".pdb"
PDBQT_EXTENSION = ".pdbqt"
SDF_EXTENSION = ".sdf"
SD_EXTENSION = ".sd"
MOL2_EXTENSION = ".mol2"
MAEGZ_EXTENSION = ".maegz"
MAE_EXTENSION = ".mae"
DLG_EXTENSION = ".dlg"

# Ligand-library input formats for LigandPreparer (DD-044) -- tabular
# formats (one row/line per candidate ligand) plus the plain-text
# SMILES-only convention.
CSV_EXTENSION = ".csv"
TSV_EXTENSION = ".tsv"
XLSX_EXTENSION = ".xlsx"
SMI_EXTENSION = ".smi"
SMILES_EXTENSION = ".smiles"

TABULAR_LIGAND_EXTENSIONS = (CSV_EXTENSION, TSV_EXTENSION, XLSX_EXTENSION)
SMI_LIGAND_EXTENSIONS = (SMI_EXTENSION, SMILES_EXTENSION)

# Per-molecule file types collected when `--ligands` points at a
# DIRECTORY (a folder of individual ligand files loaded as one combined
# library). Deliberately excludes tables (a folder of spreadsheets is
# not a ligand library) and PDBQT (a docking format, not a library
# source) -- only genuine single/multi-molecule library files.
LIGAND_DIRECTORY_EXTENSIONS = (
    SDF_EXTENSION, SD_EXTENSION, MOL2_EXTENSION, PDB_EXTENSION,
) + SMI_LIGAND_EXTENSIONS

# DD-044: safe, exact-match-only column-name allowlists for tabular
# ligand-library auto-detection -- never fuzzy/substring matching.
# Case-insensitive comparison is applied by the caller.
SMILES_COLUMN_ALLOWLIST = ("smiles", "canonical_smiles", "isomeric_smiles")
ID_COLUMN_ALLOWLIST = ("id", "cid", "compound_id")


# ==========================================================
# Supported File Formats
# ==========================================================

PROTEIN_EXTENSIONS = (
    PDB_EXTENSION,
    PDBQT_EXTENSION,
)

DOCKING_EXTENSIONS = (
    PDBQT_EXTENSION,
)

# rDock/rxDock write multi-record docking output as MDL SD -- either
# extension is accepted (rDock's own tools default to `.sd`; `.sdf` is
# the more common general convention for the identical format).
RDOCK_OUTPUT_EXTENSIONS = (
    SD_EXTENSION,
    SDF_EXTENSION,
)

# DD-102: formats accepted by the "generic" pose-source adapter -- a
# pose with no docking-engine provenance (co-crystallized ligand,
# PyMOL/ChimeraX/MOE/Maestro export, MD snapshot, manually edited
# pose). `.pdb` is always coordinates-only (PDB has no bond-order
# representation); `.sdf`/`.mol2` are inspected per file for real bond
# information rather than assumed from the extension alone -- see
# `generic_parser.py`.
GENERIC_POSE_EXTENSIONS = (
    PDB_EXTENSION,
    SDF_EXTENSION,
    SD_EXTENSION,
    MOL2_EXTENSION,
)

LIGAND_EXTENSIONS = (
    SDF_EXTENSION,
    MOL2_EXTENSION,
)

# Schrodinger Maestro pose-viewer output -- `.maegz` (gzip-compressed,
# by far the common real-world case for Glide `_pv.maegz` output) and
# plain uncompressed `.mae`.
GLIDE_OUTPUT_EXTENSIONS = (
    MAEGZ_EXTENSION,
    MAE_EXTENSION,
)

# AutoDock4's own docking-log output -- one file per compound, N
# independent GA runs embedded inside.
AUTODOCK4_OUTPUT_EXTENSIONS = (
    DLG_EXTENSION,
)


# ==========================================================
# Default Structure Values
# ==========================================================

DEFAULT_RESNAME = "LIG"
DEFAULT_CHAIN = "L"
DEFAULT_RESID = 1


# ==========================================================
# PDB Record Types
# ==========================================================

PDB_ATOM_RECORD = "ATOM"
PDB_HETATM_RECORD = "HETATM"
PDB_TER_RECORD = "TER"
PDB_END_RECORD = "END"
PDB_LINK_RECORD = "LINK"
PDB_MODEL_RECORD = "MODEL"
PDB_CONECT_RECORD = "CONECT"


# ==========================================================
# PDB Fixed Columns
# ==========================================================

PDB_ATOM_INDEX = slice(6, 11)
PDB_ATOM_NAME = slice(12, 16)
PDB_ALTLOC = slice(16, 17)
PDB_RES_NAME = slice(17, 20)
PDB_CHAIN_ID = slice(21, 22)
PDB_RES_ID = slice(22, 26)
PDB_INSERTION = slice(26, 27)

PDB_X = slice(30, 38)
PDB_Y = slice(38, 46)
PDB_Z = slice(46, 54)

PDB_OCCUPANCY = slice(54, 60)
PDB_BFACTOR = slice(60, 66)
PDB_ELEMENT = slice(76, 78)

#
# LINK record columns (wwPDB spec) -- two atom-identifier blocks, same
# relative name/altLoc/resName/chainID/resSeq/iCode shape as ATOM/HETATM's
# own columns, side by side. DD-054D: used to detect a HETATM residue
# covalently connected to the polymer (modified residues, glycans,
# covalent inhibitors) -- verified against real deposited structures
# (e.g. real 1ATP: 'LINK C TRP E 196 N TPO E 197').
#
PDB_LINK_NAME1 = slice(12, 16)
PDB_LINK_ALTLOC1 = slice(16, 17)
PDB_LINK_RESNAME1 = slice(17, 20)
PDB_LINK_CHAIN1 = slice(21, 22)
PDB_LINK_RESID1 = slice(22, 26)
PDB_LINK_ICODE1 = slice(26, 27)
PDB_LINK_NAME2 = slice(42, 46)
PDB_LINK_ALTLOC2 = slice(46, 47)
PDB_LINK_RESNAME2 = slice(47, 50)
PDB_LINK_CHAIN2 = slice(51, 52)
PDB_LINK_RESID2 = slice(52, 56)
PDB_LINK_ICODE2 = slice(56, 57)


# ==========================================================
# PDB Writing Format
# ==========================================================

#
# DD-149: the representable range of a fixed-width coordinate column.
#
# `%8.3f` does not truncate in Python, it WIDENS. A value needing nine
# characters therefore does not lose a digit -- it pushes every
# subsequent column one place right, so occupancy, B-factor and the
# element column all move with it, and the damage is silent because
# nothing in a formatted string reports its own misalignment.
#
# The bound is checked by rendering rather than by comparing against a
# literal, because the true edge is "does this round up to 10000.000",
# and whether a given decimal does depends on its binary
# representation -- 9999.9995 is stored as slightly less than itself
# and so still renders as "9999.999". Rendering asks the formatter the
# same question the writer will ask it, so the two cannot disagree; a
# literal comparison would be a second, approximate implementation of
# the rule.
#
PDB_COORD_FIELD_WIDTH = 8
PDB_COORD_MAX = 9999.999
PDB_COORD_MIN = -999.999


def coordinate_fits_fixed_column(value: float) -> bool:
    """Whether `value` renders inside a `%8.3f` field without widening it."""

    return len(f"{value:{PDB_COORD_FIELD_WIDTH}.3f}") <= PDB_COORD_FIELD_WIDTH


def require_representable_coordinate(
    value: float,
    *,
    axis: str,
    context: str,
    units: str = "A",
    file_format: str = "PDB",
) -> None:
    """
    Refuse a coordinate that cannot be written to a fixed-width column.

    Raises rather than clamping or reformatting on purpose. A clamp
    would move an atom silently, and switching to a wider format for
    this one file would produce something the rest of the toolchain --
    and every other program reading fixed-column PDB -- cannot parse.
    The message names Dock2MD as the writer, because the alternative
    (DD-147's finding) is that the corruption surfaces much later as a
    parse error against the file, blaming the input for damage Dock2MD
    itself introduced.
    """

    from .exceptions import CoordinateFieldOverflowError

    if coordinate_fits_fixed_column(value):
        return

    raise CoordinateFieldOverflowError(
        f"Dock2MD cannot write {context} to {file_format} format: the {axis} "
        f"coordinate {value:.3f} {units} does not fit the "
        f"{PDB_COORD_FIELD_WIDTH}-character coordinate column, and writing it "
        "would silently shift every following column -- occupancy, B-factor "
        "and the element symbol.",
        fix_suggestion=(
            "A coordinate this far from the origin is almost always a unit "
            "error (nanometres written as angstrom, or the reverse) or an "
            "unintended translation, rather than a real position. Check the "
            "source coordinates; the fixed-column format cannot represent "
            f"values outside {PDB_COORD_MIN:.3f} to {PDB_COORD_MAX:.3f} {units}."
        ),
        expected=(
            f"{axis} within {PDB_COORD_MIN:.3f} to {PDB_COORD_MAX:.3f} {units}"
        ),
        found=f"{axis} = {value:.3f} {units}",
    )


PDB_ATOM_FORMAT = (
    "{record:<6}"
    "{serial:>5d} "
    "{atom_name:4}"
    "{altloc:1}"
    "{resname:>3} "
    "{chain:1}"
    "{resid:>4d}"
    "{icode:1}"
    "   "
    "{x:>8.3f}"
    "{y:>8.3f}"
    "{z:>8.3f}"
    "{occ:>6.2f}"
    "{bfac:>6.2f}"
    "          "
    "{element:>2}"
)


# ==========================================================
# AutoDock Atom-Type Mapping
# ==========================================================

AUTODOCK_ELEMENTS = {
    "A": "C",
    "C": "C",
    "N": "N",
    "NA": "N",
    "OA": "O",
    "O": "O",
    "S": "S",
    "SA": "S",
    "P": "P",
    "F": "F",
    "CL": "Cl",
    "BR": "Br",
    "I": "I",
    "HD": "H",
}


# ==========================================================
# Standard Amino Acids
# ==========================================================

STANDARD_RESIDUES = {
    "ALA",
    "ARG",
    "ASN",
    "ASP",
    "CYS",
    "GLN",
    "GLU",
    "GLY",
    "HIS",
    "ILE",
    "LEU",
    "LYS",
    "MET",
    "PHE",
    "PRO",
    "SER",
    "THR",
    "TRP",
    "TYR",
    "VAL",
}


# ==========================================================
# Common Metal Ions
# ==========================================================

# DD-202. This set defines the SCOPE of two scientific behaviours -- which
# HETATM residues survive receptor derivation (DD-111) and which the
# coordination gate can even see (DD-201) -- so it is versioned, and its
# history is kept rather than overwritten.
#
# Why versioned at all: a `pass` on a metal-proximal system means a
# materially different thing depending on whether the gate could see that
# metal when the run happened. A flat, undated set makes two runs months
# apart look comparable when they are not -- the same failure
# `VALIDATION_FRAMEWORK.md` section 19 describes for expected outputs, and
# the reason `corpus.yaml` already carries `corpus_version`/`schema_version`.
# A consumer records `METALS_COVERAGE_VERSION` alongside its results and can
# then answer "was this ion covered by the gate that produced this number?"
# with `metal_was_covered()` instead of guessing.
#
# Why these names, and not a judgement call: membership is an OBJECTIVE,
# re-checkable property -- "a single-atom ion residue that the bundled
# amber14sb.ff defines a `[ moleculetype ]` for, and whose element is a
# metal". `tests/unit/test_dd202_metal_coverage.py` re-derives the set from
# the force field itself and fails if the two disagree. That is the point of
# DD-202: the v1 set was hand-maintained and drifted from both the force
# field and its own docstring, and a hand-curated "biologically plausible
# metals" list would simply reproduce that failure mode with better taste.

METALS_COVERAGE_VERSION = "2"

# v1 -- the DD-201-era set. FROZEN. Never edit this: it is the record of
# what the gate could see before DD-202, and every result produced under
# version "1" was scoped by exactly these twelve names.
_METALS_V1 = frozenset({
    "ZN", "MG", "MN", "CA", "FE", "CU",
    "CO", "NI", "NA", "K", "CD", "HG",
})

# v2 -- DD-202. Every remaining single-atom METAL ion residue defined by the
# bundled amber14sb.ff. `FE2` and `CU1` are the two DD-202 measured being
# silently stripped; the other 42 were missing for the same reason and would
# have produced the same defect on the next structure that deposited one.
_METALS_V2_ADDED = frozenset({
    "AG", "AG2", "AL", "BA", "BE", "CE", "CE4", "CR", "CR2", "CS",
    "CU1", "DY", "ER", "EU", "EU3", "FE2", "GD", "HF", "IN", "LA",
    "LI", "LU", "ND", "PB", "PD", "PR", "PT", "PU", "RA", "RB",
    "SM", "SM2", "SN", "SR", "TB", "TH", "TL", "TL3", "TM", "U",
    "V", "Y", "YB", "ZR",
})

# Single-atom ion residues the force field defines that are NOT metals.
# Recorded explicitly so the exclusion is a stated, testable decision rather
# than an accident of whoever typed the set -- the v1-era `parser.py` local
# copies include `CL`, which is how a halide ends up counted as a metal.
NON_METAL_MONATOMIC_IONS = frozenset({"F", "CL", "BR", "I", "H3O", "NH4"})

METAL_COVERAGE_HISTORY: dict[str, frozenset] = {
    "1": _METALS_V1,
    "2": _METALS_V1 | _METALS_V2_ADDED,
}

METALS = METAL_COVERAGE_HISTORY[METALS_COVERAGE_VERSION]


def metal_coverage(version: str | None = None) -> frozenset:
    """The metal residue names covered by a given coverage version.

    Defaults to the current one. Raises `KeyError` on an unknown version
    rather than falling back to the current set -- a caller asking about a
    version this build does not know about must not be told "covered" on the
    strength of a newer set.
    """

    return METAL_COVERAGE_HISTORY[version or METALS_COVERAGE_VERSION]


def metal_was_covered(residue_name: str, version: str | None = None) -> bool:
    """Was `residue_name` within the metal gate's scope at `version`?

    The question a result consumer actually needs: not "is this a metal"
    but "could the run that produced this number see it". `FE2` answers
    False for version "1" and True for "2", which is precisely the
    distinction that makes two runs comparable or not.
    """

    return residue_name.strip().upper() in metal_coverage(version)


# ==========================================================
# Common Cofactors
# ==========================================================

COFACTORS = {
    "HEM",
    "NAD",
    "NDP",
    "FAD",
    "FMN",
    "SAM",
    "SAH",
    "ATP",
    "ADP",
    "AMP",
    "GDP",
    "GTP",
    "PLP",
}


# ==========================================================
# Common Solvent / Crystallization Residues
# ==========================================================

WATER_RESIDUES = {
    "HOH",
    "WAT",
    "TIP3",
    "TIP4",
    "SPC",
    "T3P",
    "T4P",
}


# ==========================================================
# Interaction Cutoffs
# ==========================================================

HBOND_MAX = 3.5
HYDROPHOBIC_MAX = 4.0
SALT_BRIDGE_MAX = 4.0
PI_STACKING_MAX = 5.5


# ==========================================================
# Dock2MD Modes
# ==========================================================

MODE_VISUALIZATION = "visualization"
MODE_MD = "md"


# ==========================================================
# Program Metadata
# ==========================================================

PROGRAM_NAME = "Dock2MD"

#
# pyproject.toml's `[project] version` is the one authoritative,
# hand-maintained version value -- read back here via
# importlib.metadata rather than duplicating it as a second hardcoded
# literal, so there is exactly one place to update at release time.
# Falls back to a clearly-marked sentinel only for the (now unusual,
# since the src-layout requires an install to be importable at all)
# case of running from an uninstalled source tree.
#
# DD-399: the installed metadata is the version of whatever tree was last
# `pip install -e`'d, not necessarily of the code running now. A source
# tree imported through PYTHONPATH (a worktree, CI's checkout) then wrote
# the other tree's version into every manifest, PROVENANCE.md, CITATION.txt
# and dataset card. So when this module sits in a src-layout dock2md
# checkout, that checkout's own pyproject.toml wins; an installed wheel has
# no such file beside it and falls through to the metadata, as before.


def _running_tree_version(module_file: Path) -> str | None:
    """`[project] version` of the src-layout dock2md checkout that
    `module_file` (this module) belongs to, or None when it is not in one."""

    module_file = module_file.resolve()
    root = module_file.parents[2]
    if module_file != (root / "src" / "dock2md" / module_file.name).resolve():
        return None
    try:
        project = tomllib.loads((root / "pyproject.toml").read_text(encoding="utf-8")).get("project") or {}
    except (OSError, UnicodeDecodeError, tomllib.TOMLDecodeError):
        return None
    found = project.get("version")
    if project.get("name") != "dock2md" or not isinstance(found, str) or not found:
        return None
    return found


VERSION = _running_tree_version(Path(__file__))
if VERSION is None:
    try:
        VERSION = _installed_version("dock2md")
    except PackageNotFoundError:
        VERSION = "0.0.0+unknown"


# ==========================================================
# Redocking Validation (DD-097)
# ==========================================================
#
# `validate-docking`'s pass/fail thresholds, judged against the
# TOP-SCORED pose's heavy-atom RMSD to the crystallographic pose --
# never the lowest RMSD across all returned poses (see
# redocking_validation.py's own module docstring). The 2.0 A cutoff
# is the widely-used "successful redocking" convention in the docking-
# validation literature; the 1.0 A inner threshold distinguishes
# "excellent" from merely "acceptable" pose recovery. Centralized here
# (mirroring `cli.py._rmsd_verdict`'s own thresholds for `compare`) so
# there is exactly one place to tune either scale.
#
REDOCKING_RMSD_EXCELLENT_A = 1.0
REDOCKING_RMSD_ACCEPTABLE_A = 2.0

DEFAULT_VALIDATION_OUTPUT_DIR = "validation"