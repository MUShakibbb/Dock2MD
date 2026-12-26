"""
plip_runner.py

PLIP 3.0.0 integration for Dock2MD's `interactions` subsystem.

Responsibilities
----------------
* Serialize a reconstructed Complex into a temporary, PLIP-compatible
  PDB (protein AND ligand atoms freshly formatted -- never the
  receptor's original verbatim lines; see module docstring below for
  why that distinction matters)
* Run PLIP's Python API (PDBComplex / analyze()) against that file
* Normalize PLIP's own interaction objects into Dock2MD's
  InteractionRecord rows

This module uses PLIP's Python API directly -- `PDBComplex`,
`analyze()`, and `plip.exchange.report.BindingSiteReport` (the same
field-extraction class PLIP itself uses to build its own text/XML
reports). No subprocess, no XML parsing, no scraping of PLIP's
human-readable output. PLIP is an optional runtime dependency: every
PLIP import is deferred into the function that needs it, so the rest
of Dock2MD works without PLIP installed.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import logging
from pathlib import Path
from typing import Optional

from .dependency_tracking import record_external_use, record_use
from .exceptions import PLIPAtomIdError, PLIPError, PLIPSiteSelectionError
from .interaction_dataset import InteractionRecord, format_atom_ids, normalize_coordinate
from .models import Complex, DockingScore
from .plip_environment import (
    OPENBABEL_DECLARED_SELF_REPORT,
    OPENBABEL_DECLARED_VERSION,
    PLIPEnvironment,
    enforce_plip_contract,
    ensure_win32_openbabel_datadir,
    probe_plip_environment,
)
from .writer import PDBFormatter

logger = logging.getLogger(__name__)

# The PLIP environment is a property of the process, not of a complex, so
# it is probed once and reused. A screen over thousands of ligands calls
# `analyze()` thousands of times; probing and logging per call would turn
# one environment fact into thousands of identical lines, which is how a
# real warning gets trained out of a reader.
_PLIP_ENVIRONMENT: Optional[PLIPEnvironment] = None

#
# DD-333: whether PLIP's own logger has been quieted in this process.
#
_PLIP_LOGGING_QUIETED = False


def _quiet_plip_logging_once() -> None:
    """
    DD-333: raise PLIP's own logger to WARNING, here on the PLIP call
    boundary.

    PLIP logs its internals at INFO -- "PDB structure successfully read",
    "analyzing one ligand", "binding site atoms in vicinity", "protonated
    structure written to <path>" and so on, eight lines per complex --
    which `main()`'s `logging.basicConfig(level=logging.INFO)` lets
    through. Measured on one compound: eight PLIP lines against five of
    Dock2MD's own, so a 500-compound screen carries roughly 4000 lines of
    third-party internals.

    This is not a new policy. `md_run_orchestrator` has done exactly this
    since DD-068, and its comment explains why. What it also says is that
    it is deliberately applied there rather than globally "since this is
    specific to the MD workflow's own real verbosity, not a blanket policy
    for every Dock2MD command" -- and that premise is what measurement
    refuted: `interactions`, `screen` and `run` call PLIP once per
    compound and leak the same lines at the same rate. The verbosity is
    PLIP's, not the MD workflow's.

    So the suppression moves to where PLIP is actually invoked rather than
    into `cli/__init__.py`: every command that runs PLIP gets it, every
    command that does not is untouched, and the original decision's
    "not a blanket policy" constraint is honoured exactly. One of those
    suppressed lines also names a file inside the `TemporaryDirectory`
    this run deletes on exit, so it reported a path that no longer
    existed by the time a user could read it.

    Once per process, for the reason the environment probe above is: a
    screen calls `analyze()` thousands of times.
    """

    global _PLIP_LOGGING_QUIETED
    if not _PLIP_LOGGING_QUIETED:
        logging.getLogger("plip").setLevel(logging.WARNING)
        _PLIP_LOGGING_QUIETED = True


def _plip_environment_once() -> PLIPEnvironment:
    global _PLIP_ENVIRONMENT
    if _PLIP_ENVIRONMENT is None:
        _PLIP_ENVIRONMENT = probe_plip_environment()
        _log_plip_environment(_PLIP_ENVIRONMENT)
    return _PLIP_ENVIRONMENT


def _log_plip_environment(env: PLIPEnvironment) -> None:
    """Report the environment once, at a level matching what was found."""

    if env.contract_satisfied == "false":
        logger.error(
            "DD-221: PLIP %s is installed but this codebase pins plip==%s. "
            "PLIP-dependent interaction analysis will be refused; MD and "
            "non-PLIP analyses are unaffected.",
            env.plip_version, env.declared_plip_pin,
        )
    elif env.contract_satisfied == "unknown":
        logger.warning(
            "DD-221: the installed PLIP version could not be read, so the "
            "plip==%s pin was NOT checked. This is recorded as "
            "contract_satisfied='unknown' -- it is not evidence the pin "
            "holds.",
            env.declared_plip_pin,
        )

    logger.info(
        "DD-221 PLIP environment: plip=%s, openbabel backend=%s (%s), "
        "contract_satisfied=%s",
        env.plip_version, env.openbabel_version,
        env.openbabel_module_path or "path unknown",
        env.contract_satisfied,
    )


def _record_plip_openbabel_backend(env: PLIPEnvironment, *, status: str = "executed") -> None:
    """
    DD-280 (DN-014 option c): put PLIP's Open Babel backend version into
    the run's dependency record, so it reaches `run_manifest.json`,
    PROVENANCE.md and CITATION.txt instead of only the one INFO line
    above. A separate key from "openbabel" (Dock2MD's `obabel`
    subprocess): DD-221 showed the two can be different builds.

    A backend other than the declared one is recorded as it is, never
    refused: conda-forge has no Open Babel 3.1.1 for Python 3.13
    (DN-014). The detail names the declared version so a reader of the
    manifest can see the difference without knowing the pin.
    """

    version = env.openbabel_version
    declared = (
        f"declared openbabel={OPENBABEL_DECLARED_VERSION}, which reports "
        f"itself as {OPENBABEL_DECLARED_SELF_REPORT}"
    )
    if version is None:
        detail = f"PLIP's in-process Open Babel library; version unreadable ({declared})"
    elif version == OPENBABEL_DECLARED_SELF_REPORT:
        detail = f"PLIP's in-process Open Babel library; matches {declared}"
    else:
        detail = f"PLIP's in-process Open Babel library; differs from {declared} (DN-014)"
    record_external_use("plip_openbabel_backend", version=version, status=status, detail=detail)


def reset_plip_environment_cache() -> None:
    """Clear the cached probe. For tests, which vary the environment."""

    global _PLIP_ENVIRONMENT
    _PLIP_ENVIRONMENT = None
    #
    # DD-333: the quieting is latched per process too, so a test that
    # resets the probe and asserts on PLIP's log level gets a clean slate
    # rather than whatever an earlier test in the same process left. The
    # level itself is deliberately NOT restored here: this only clears the
    # latch, so the next `analyze()` re-applies it.
    #
    global _PLIP_LOGGING_QUIETED
    _PLIP_LOGGING_QUIETED = False


# ==========================================================
# Temporary Complex Serialization
# ==========================================================


def serialize_complex_for_plip(complex_obj: Complex, directory: Path) -> Path:
    """
    Write one reconstructed Complex to a temporary PDB, formatted so
    OpenBabel (which PLIP uses internally) can read it cleanly.

    This deliberately does NOT reuse `ComplexWriter`/`PDBWriter.add_
    original_protein()`. That method preserves the receptor's
    *original* lines verbatim (the right behavior for `build`/`batch`,
    which must reproduce the source file faithfully) -- but for a
    receptor originally parsed from a `.pdbqt` file, those verbatim
    lines still carry AutoDock atom-type codes (e.g. 'OA', 'HD') in
    the columns strict PDB reserves for element + charge. Verified
    directly: OpenBabel rejects such a file ("no valid file format
    provided"), even though the exact same atoms -- reformatted via
    `PDBFormatter.atom_line()`, which already carries the correctly
    resolved element for every atom -- parse and analyze cleanly.

    `PDBFormatter` is already public (used internally by `PDBWriter`
    for ligand atoms); reusing it here for BOTH protein and ligand
    atoms needs no changes to writer.py at all.

    Atom numbering is fixed and documented: protein atoms first, in
    `complex_obj.protein.atoms` order, serials 1..N; a `TER` that takes
    serial N+1; then ligand atoms, in `complex_obj.ligand.atoms` order,
    serials N+2..N+M+1.

    DD-274 / F-2a: the `TER` must carry a serial. PLIP 3.0.0's
    `PDBParser.parse_pdb` advances its id by 2 at the first atom after
    EVERY `TER`, but `fix_pdbline` lets a `TER` consume a number only when
    its serial field is non-blank. A bare `TER` therefore made every
    ligand-side id the true serial + 1. With the `TER` numbered, PLIP's
    ids are exactly this file's serials (contract A: a recorded atom id
    is a serial of the file PLIP was given), pinned by
    `tests/integration/test_f2a_plip_serializer_atom_ids_real.py`.
    """

    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    pdb_path = directory / "complex.pdb"

    lines: list[str] = []
    serial = 1

    for atom in complex_obj.protein.atoms:
        lines.append(PDBFormatter.atom_line(atom, serial, record="ATOM"))
        serial += 1

    lines.append(f"TER   {serial:>5d}")
    serial += 1

    for atom in complex_obj.ligand.atoms:
        lines.append(PDBFormatter.atom_line(atom, serial, record="HETATM"))
        serial += 1

    lines.append("END")

    pdb_path.write_text("\n".join(lines) + "\n", encoding="utf-8")

    return pdb_path


# ==========================================================
# DD-351: insertion-coded residues survive PLIP
# ==========================================================
#
# PLIP 3.0.0's `PDBParser.fix_pdbline` reads columns 23-27 (residue number
# AND insertion code) as one integer. For "60D" that fails, and PLIP
# rewrites the residue number to 0 -- for every insertion-coded residue of
# the file. Distinct residues then share one number: in thrombin, Tyr60A
# and Tyr184A both become "TYR 0" (DD-350). PLIP's own de-duplication of
# contacts is keyed on that number as well, so the damage is inside the
# analysis, not only in the labels.
#
# So PLIP is given a copy in which each insertion-coded residue carries an
# integer no other residue of its chain uses, and blank insertion codes.
# Only the residue-number columns differ: atom serials, names and
# coordinates are untouched, which keeps DD-274's atom-id contract intact.
# `normalize_interactions` puts the real number and insertion code back.
# A file without insertion codes is passed through unchanged, so nothing
# about it changes.

#: Attribute set on each PLIP interaction object by `PLIPRunner.analyze`:
#: {(chain, substitute residue number): "60D"}.
_RESIDUE_NUMBERS_ATTRIBUTE = "dock2md_residue_numbers"

_PDB_RESIDUE_RECORDS = ("ATOM", "HETATM", "ANISOU", "TER")
_PDB_MAX_RESIDUE_NUMBER = 9999
_PDB_MIN_RESIDUE_NUMBER = -999


def plip_safe_residue_numbers(pdb_path: Path, work_dir: Path) -> tuple[Path, dict[tuple[str, int], str]]:
    """
    The file PLIP should read, and how to undo what was changed in it.

    Returns `(pdb_path, {})` when the file has no insertion code. Otherwise
    writes `<stem>.plipsafe.pdb` into `work_dir` and returns it with
    `{(chain, substitute number): original number + insertion code}`, e.g.
    `{("H", 248): "60D"}`. Substitutes are taken above the chain's highest
    residue number, or below its lowest when the four-column field has no
    room above. Raises `PLIPError` when neither side has room, rather than
    let PLIP merge the residues.
    """

    pdb_path = Path(pdb_path)
    lines = pdb_path.read_text(encoding="utf-8", errors="replace").splitlines()

    used: dict[str, set[int]] = {}
    inserted: dict[str, list[tuple[int, str]]] = {}
    for line in lines:
        if not line.startswith(("ATOM", "HETATM")) or len(line) < 27:
            continue
        try:
            number = int(line[22:26])
        except ValueError:
            continue
        chain, icode = line[21], line[26]
        used.setdefault(chain, set()).add(number)
        if icode.strip() and (number, icode) not in inserted.setdefault(chain, []):
            inserted[chain].append((number, icode))

    if not any(inserted.values()):
        return pdb_path, {}

    substitute: dict[tuple[str, int, str], int] = {}
    restore: dict[tuple[str, int], str] = {}
    for chain, residues in inserted.items():
        if not residues:
            continue
        above = max(used[chain]) + 1
        below = min(used[chain]) - len(residues)
        if above + len(residues) - 1 <= _PDB_MAX_RESIDUE_NUMBER:
            start = above
        elif below >= _PDB_MIN_RESIDUE_NUMBER:
            start = below
        else:
            raise PLIPError(
                f"'{pdb_path}': chain {chain!r} has {len(residues)} residue(s) with an "
                "insertion code and no unused residue numbers left in the PDB "
                "residue-number field to give PLIP, which cannot read insertion codes.",
                fix_suggestion=(
                    "Renumber the receptor so that each residue has a unique "
                    "residue number without an insertion code."
                ),
            )
        for offset, (number, icode) in enumerate(residues):
            substitute[(chain, number, icode)] = start + offset
            restore[(chain.strip(), start + offset)] = f"{number}{icode}"

    def rewrite(line: str, chain_col: int, number_cols: slice, icode_col: int) -> str:
        if len(line) <= icode_col:
            return line
        try:
            key = (line[chain_col], int(line[number_cols]), line[icode_col])
        except ValueError:
            return line
        if key not in substitute:
            return line
        return f"{line[:number_cols.start]}{substitute[key]:>4d} {line[icode_col + 1:]}"

    out = []
    for line in lines:
        if line.startswith(_PDB_RESIDUE_RECORDS):
            line = rewrite(line, 21, slice(22, 26), 26)
        elif line.startswith("LINK"):
            line = rewrite(line, 21, slice(22, 26), 26)
            line = rewrite(line, 51, slice(52, 56), 56)
        out.append(line)

    work_dir = Path(work_dir)
    work_dir.mkdir(parents=True, exist_ok=True)
    safe_path = work_dir / f"{pdb_path.stem}.plipsafe.pdb"
    safe_path.write_text("\n".join(out) + "\n", encoding="utf-8")
    return safe_path, restore


# ==========================================================
# PLIP Runner
# ==========================================================


def _plip_not_installed() -> PLIPError:
    """
    The one error for "PLIP cannot be imported", raised by `PLIPRunner.analyze`
    and by the two helpers that import PLIP on their own (`plip_id_to_file_serial`,
    `normalize_interactions`). It is a `PLIPError`, not a
    `DependencyMissingError`, because that is what this module's callers handle.
    """

    return PLIPError(
        "PLIP is not installed in the active Python environment.",
        fix_suggestion=(
            "Install PLIP (e.g. `conda install -c conda-forge "
            "plip`) in the environment Dock2MD is running in."
        ),
    )


class PLIPRunner:
    """Runs PLIP's Python API against one temporary complex PDB."""

    def __init__(self, work_dir: Path):
        self.work_dir = Path(work_dir)

    def analyze(self, pdb_path: Path) -> dict:
        """
        Load and analyze one complex PDB with PLIP.

        Returns PLIP's own `interaction_sets` dict (site identifier
        string -> `PLInteraction`), unmodified -- normalization into
        Dock2MD's `InteractionRecord` rows happens separately in
        `normalize_interactions()`, so "did PLIP run" and "did we
        interpret PLIP's objects correctly" stay independently
        testable and independently catchable failure stages.

        PLIP's own internal file reader (`plip.basic.supplemental.
        readmol`) calls `sys.exit(1)` -- not a catchable exception --
        on certain malformed inputs. Verified this is real, not
        hypothetical: a broken temp PDB reliably reproduces it. Both
        `Exception` and `SystemExit` are caught here and converted to
        `PLIPError`, specifically because a third-party library
        calling `sys.exit()` inside what must be one recoverable item
        in a large-library loop is exactly the pathological case that
        justifies the broader catch.
        """

        # DD-513: resolve BABEL_DATADIR on Windows before PLIP imports Open
        # Babel and initializes its global data tables.
        ensure_win32_openbabel_datadir()

        try:
            from plip.structure.preparation import PDBComplex
        except ImportError as exc:
            raise _plip_not_installed() from exc

        #
        # DD-221 follow-up. Probed HERE, after the import that loads PLIP
        # and in the same interpreter that is about to run `analyze()`,
        # so the record describes the process actually performing the
        # perception rather than assuming this stays true. See
        # `plip_environment`'s "Describing the right process".
        #
        env = _plip_environment_once()
        # DD-333: PLIP is loaded and about to run -- see this function.
        _quiet_plip_logging_once()

        # Capability-scoped refusal: a pin violation stops PLIP-dependent
        # interaction analysis and nothing else. Both callers in
        # `interactions_engine` already record a per-item
        # `stage="plip_analysis"` failure and continue, so MD and every
        # non-PLIP analyzer remain usable -- an environment fault found at
        # analysis time must not force an expensive completed simulation
        # to be repeated.
        enforce_plip_contract(env)

        mol = PDBComplex()
        mol.output_path = str(self.work_dir)

        # DD-351: PLIP cannot read an insertion code; see
        # `plip_safe_residue_numbers`.
        plip_input, residue_numbers = plip_safe_residue_numbers(pdb_path, self.work_dir)

        try:
            mol.load_pdb(str(plip_input))
            mol.analyze()
        except (Exception, SystemExit) as exc:
            record_use("plip", status="failed", detail="complex interaction analysis")
            _record_plip_openbabel_backend(env, status="failed")
            raise PLIPError(
                f"PLIP failed to analyze '{pdb_path}'."
            ) from exc

        record_use("plip", detail="complex interaction analysis")
        _record_plip_openbabel_backend(env)
        if residue_numbers:
            # On the interaction objects, not on the dict: callers filter the
            # dict (`select_site`) and the objects are what survives.
            for interaction in mol.interaction_sets.values():
                setattr(interaction, _RESIDUE_NUMBERS_ATTRIBUTE, residue_numbers)
        return mol.interaction_sets


# ==========================================================
# DD-274: PLIP atom ids -> serials of the file PLIP was given
# ==========================================================
#
# Contract A (owner decision, 2026-09-28): a recorded atom id is a serial in
# the file PLIP was given. PLIP 3.0.0 does not report those serials for an
# arbitrary file. `PDBParser.fix_pdbline` renumbers any ATOM/HETATM whose
# serial is not the previous one + 1, and DROPS any line ending in a bare
# `H`; `parse_pdb` then adds 2 at the first atom after every TER. Files the
# package writes itself (`serialize_complex_for_plip`, MDAnalysis frames)
# are shaped so that none of this changes a number; a user's verbatim
# `complex_directory` file is not. For those, PLIP's ids are mapped back
# through PLIP's OWN parser: id -> the corrected line PLIP read -> its
# coordinates -> the serial of the atom at those coordinates in the file.
# Coordinates are matched as the exact text PLIP read (fix_pdbline never
# rewrites columns 31-54), so there is no tolerance to tune.


def plip_id_to_file_serial(pdb_path: Path) -> dict[int, int]:
    """
    {PLIP atom id: serial of that atom in `pdb_path`}, derived from PLIP
    3.0.0's own `PDBParser` on the same file. An id whose coordinates match
    no atom, or several atoms, in the file is left OUT of the map, and
    `remap_atom_ids` refuses a record that needs it -- never a guess.
    """

    # DD-513: resolve BABEL_DATADIR on Windows before PLIP imports Open
    # Babel and initializes its global data tables.
    ensure_win32_openbabel_datadir()

    try:
        from plip.structure.preparation import PDBParser
    except ImportError as exc:
        raise _plip_not_installed() from exc

    by_coordinates: dict[str, list[int]] = {}
    for line in Path(pdb_path).read_text(encoding="utf-8", errors="replace").splitlines():
        if line.startswith(("ATOM", "HETATM")):
            try:
                serial = int(line[6:11])
            except ValueError:
                continue
            by_coordinates.setdefault(line[30:54], []).append(serial)

    parser = PDBParser(str(pdb_path), as_string=False)
    corrected = [
        line for line in parser.corrected_pdb.splitlines()
        if line.startswith(("ATOM", "HETATM"))
    ]
    mapping: dict[int, int] = {}
    for index, line in enumerate(corrected, start=1):
        plip_id = parser.proteinmap.get(index)
        serials = by_coordinates.get(line[30:54], [])
        if plip_id is not None and len(serials) == 1:
            mapping[plip_id] = serials[0]
    return mapping


def remap_atom_ids(records: list[InteractionRecord], mapping: dict[int, int], *, context: str) -> list:
    """
    Rewrite each record's `protein_atom_ids`/`ligand_atom_ids` from PLIP's id
    space to file serials. Refuses the whole item (`PLIPAtomIdError`) if any
    id is unmapped -- ambiguous or duplicated coordinates in the input -- so
    no record carries a serial that was guessed.
    """

    import dataclasses

    unmapped: set[int] = set()

    def convert(ids: str) -> str:
        values = []
        for token in (ids or "").split(";"):
            if not token.strip():
                continue
            plip_id = int(token)
            if plip_id not in mapping:
                unmapped.add(plip_id)
                continue
            values.append(mapping[plip_id])
        return format_atom_ids(values)

    remapped = [
        dataclasses.replace(
            record,
            protein_atom_ids=convert(record.protein_atom_ids),
            ligand_atom_ids=convert(record.ligand_atom_ids),
        )
        for record in records
    ]
    if unmapped:
        raise PLIPAtomIdError(
            f"{context}: {len(unmapped)} PLIP atom id(s) (e.g. "
            f"{sorted(unmapped)[:5]}) cannot be mapped to a unique serial of "
            "the input file -- their coordinates match no atom, or several "
            "atoms, in it (duplicate or overlapping coordinates). Refused "
            "rather than recorded under a guessed serial (DD-274).",
            fix_suggestion=(
                "Remove duplicate atoms / alternate locations with identical "
                "coordinates from the complex file, or renumber it with "
                "consecutive serials."
            ),
        )
    return remapped


# ==========================================================
# DD-276: the ligand's own PLIP site
# ==========================================================
#
# PLIP makes a site of every residue it does not recognise as a standard
# amino acid -- metal ions, cofactors, a co-crystal ligand left in the
# receptor -- and `normalize_interactions` walks every site it is given.
# Handing it PLIP's whole `interaction_sets` therefore records a cofactor's
# or an ion's own contacts as the compound's (measured: VAL-013 23 of 31
# records from its NADP site, VAL-005's Zn first shell, VAL-011's Na/Ca).
# DD-238 closed this for the MD path (`trajectory_interactions.
# _ligand_own_sites`); these helpers close it for the non-MD callers.
#
# Deliberately NO all-sites fallback. `_ligand_own_sites` returns every
# site when it is not told the ligand's name; copied here, "ligand
# unknown" would silently restore the leak. Every non-match refuses.


def _site_identity(site_key: str) -> Optional[tuple[str, str, int]]:
    """PLIP's `"RESNAME:CHAIN:RESNUM"` site key -> (resname, chain, resnum)."""

    parts = site_key.split(":")
    if len(parts) != 3:
        return None
    try:
        return parts[0], parts[1], int(parts[2])
    except ValueError:
        return None


def select_site(
    interaction_sets: dict, *, resname: str, chain: str, resnum: int, context: str,
) -> dict:
    """
    Restrict PLIP's `interaction_sets` to the one site that IS the given
    residue. Chain is matched exactly, except that a blank ligand chain
    also matches PLIP's `Z` (PLIP names a blank chain `Z`, DD-238).

    Raises `PLIPSiteSelectionError` unless exactly one site matches.
    """

    chains = {chain} | ({"Z"} if not chain.strip() else set())
    matched = {
        key: value for key, value in interaction_sets.items()
        if (ident := _site_identity(key)) is not None
        and ident[0] == resname and ident[2] == resnum and ident[1] in chains
    }
    if len(matched) != 1:
        found = ", ".join(sorted(interaction_sets)) or "none"
        raise PLIPSiteSelectionError(
            f"{context}: expected exactly one PLIP site for ligand "
            f"{resname}:{chain or ' '}:{resnum}, found {len(matched)} "
            f"(PLIP sites: {found}). Other sites' contacts are never "
            "scored as this ligand's (DD-276)."
        )
    return matched


def select_ligand_site(interaction_sets: dict, complex_obj: Complex, *, context: str) -> dict:
    """
    `select_site` for a reconstructed `Complex`: the ligand's residue
    identity is read from its own atoms, which is exactly what
    `serialize_complex_for_plip` writes. A ligand whose atoms disagree on
    that identity is refused rather than guessed at.
    """

    identities = {
        (atom.residue_name[:3].strip(), (atom.chain_id or " ")[:1], int(atom.residue_index))
        for atom in complex_obj.ligand.atoms
    }
    if len(identities) != 1:
        raise PLIPSiteSelectionError(
            f"{context}: the ligand's atoms carry {len(identities)} residue "
            f"identities ({sorted(identities)}); its PLIP site cannot be "
            "identified (DD-276)."
        )
    resname, chain, resnum = identities.pop()
    return select_site(
        interaction_sets, resname=resname, chain=chain, resnum=resnum, context=context,
    )


# ==========================================================
# Interaction Normalization
#
# PLIP category (BindingSiteReport attribute)  ->  Dock2MD interaction_type
# ---------------------------------------------------------------------
# hbond_info (merges protein- and ligand-donor rows)  -> "hydrogen_bond"
# hydrophobic_info                                     -> "hydrophobic"
# pistacking_info                                      -> "pi_stacking"
# pication_info                                        -> "pi_cation"
# saltbridge_info                                      -> "salt_bridge"
# halogen_info                                         -> "halogen_bond"
# waterbridge_info                                     -> "water_bridge"
# metal_info                                           -> "metal_complex"
#
# `distance`/`angle` are populated with the single most chemically
# standard measurement PLIP itself reports for that category (e.g. a
# hydrogen bond's H...acceptor distance and donor angle); every other
# PLIP-reported number for that row (e.g. the donor-acceptor distance,
# a water bridge's second angle) is preserved verbatim in `details`
# rather than discarded. Categories with no distance/angle concept at
# all (e.g. a hydrophobic contact has no angle) leave that field as
# None -- never 0 or a fabricated value.
#
# Atom ids -- DD-274, contract A: a recorded `protein_atom_ids`/
# `ligand_atom_ids` value is a serial in the file PLIP was given. PLIP's
# "*_orig_idx"/"*IDX"/"*_IDX_LIST" fields are that serial ONLY when the file
# has consecutive serials, a numbered TER, and no line ending in a bare `H`
# (PLIP renumbers/drops otherwise). The files the package writes satisfy
# that -- `serialize_complex_for_plip()` (its TER is numbered, F-2a) and the
# MDAnalysis per-frame PDBs (DD-204, measured offset 0) -- so their ids are
# used directly. A user's verbatim `complex_directory` file need not, so its
# ids are mapped back by coordinates (`plip_id_to_file_serial`). The earlier
# note here ("verified empirically") was true only for the first case.
# Ids are then reformatted to the shared sorted-and-';'-joined serialization
# `format_atom_ids()` defines.
#
# Coordinates -- DD-361: every PLIP row ends with the point on each side
# that PLIP measured between (LIGCOO/PROTCOO, plus WATERCOO for a water
# bridge, METALCOO/TARGETCOO for a metal complex). They are kept on the
# record as `ligand_coords`/`protein_coords`/`water_coords`. Measured on
# real PLIP 3.0.0 (tests/integration/test_dd361_plip_coordinates_real.py):
# the points are in the frame of the file PLIP was given, equal that
# file's own ATOM coordinates for a single-atom contact, and are the group
# centre for a charged group. They need no DD-274 remapping: they are
# positions, not ids, and `plip_safe_residue_numbers` leaves the coordinate
# columns untouched. The serials alone cannot recover them later, because
# the file they index is a temporary one that is deleted unless
# --keep-plip-output is set.
# ==========================================================


def _split_plip_idx_list(value) -> list[int]:
    """
    Some PLIP fields (PROT_IDX_LIST/LIG_IDX_LIST) are already a
    ','-joined string of ids; others (DONORIDX, LIGCARBONIDX, ...) are
    a single int. Normalize both into a list of ints.
    """
    if isinstance(value, str):
        return [int(part) for part in value.split(",") if part.strip()]
    return [int(value)]


def _coords(ligcoo, protcoo, watercoo=None, *, ligand_feature: str) -> dict:
    """
    PLIP's per-side points, and the ligand's role in the interaction, as
    `InteractionRecord` keyword arguments.
    """
    return dict(
        ligand_coords=normalize_coordinate(ligcoo),
        protein_coords=normalize_coordinate(protcoo),
        water_coords=normalize_coordinate(watercoo),
        ligand_feature=ligand_feature,
    )


def normalize_interactions(
    interaction_sets: dict,
    *,
    identifier: str,
    pose: int,
    docking_score: Optional[DockingScore],
    ligand_source: str,
    chemistry_basis: str,
) -> list[InteractionRecord]:
    """
    Convert PLIP's `interaction_sets` (as returned by
    `PLIPRunner.analyze()`) into normalized `InteractionRecord` rows.

    `docking_score` is the full, engine-generic `DockingScore` (or
    `None` if no score was available for this pose) -- its five
    provenance fields (engine/name/value/direction/units) are copied
    onto every resulting record together, never partially.

    Uses `plip.exchange.report.BindingSiteReport` -- the same,
    already-maintained field-extraction class PLIP itself uses to
    build its own reports -- rather than reaching into `PLInteraction`
    internals directly.
    """

    # DD-513: resolve BABEL_DATADIR on Windows before PLIP imports Open
    # Babel and initializes its global data tables.
    ensure_win32_openbabel_datadir()

    try:
        from plip.exchange.report import BindingSiteReport
    except ImportError as exc:
        raise _plip_not_installed() from exc

    records: list[InteractionRecord] = []

    docking_engine = docking_score.engine if docking_score is not None else None
    score_name = docking_score.name if docking_score is not None else None
    score_value = docking_score.value if docking_score is not None else None
    score_direction = docking_score.direction.value if docking_score is not None else None
    score_units = docking_score.units if docking_score is not None else None

    for interaction in interaction_sets.values():
        report = BindingSiteReport(interaction)
        # DD-351: {(chain, substitute number): "60D"}; empty for a file
        # without insertion codes.
        residue_numbers = getattr(interaction, _RESIDUE_NUMBERS_ATTRIBUTE, None) or {}

        def base(resnr, restype, reschain, resnr_l, restype_l, reschain_l) -> dict:
            if residue_numbers:
                resnr = residue_numbers.get((str(reschain).strip(), resnr), resnr)
                resnr_l = residue_numbers.get((str(reschain_l).strip(), resnr_l), resnr_l)
            return dict(
                identifier=identifier,
                pose=pose,
                docking_engine=docking_engine,
                score_name=score_name,
                score_value=score_value,
                score_direction=score_direction,
                score_units=score_units,
                protein_chain=reschain,
                protein_resname=restype,
                protein_resnum=resnr,
                ligand_chain=reschain_l,
                ligand_resname=restype_l,
                ligand_resnum=resnr_l,
                source="PLIP",
                ligand_source=ligand_source,
                chemistry_basis=chemistry_basis,
            )

        # ---- hydrogen bonds ----
        for row in report.hbond_info:
            (resnr, restype, reschain, resnr_l, restype_l, reschain_l, sidechain,
             dist_ha, dist_da, don_angle, protisdon, donoridx, donortype,
             acceptoridx, acceptortype, ligcoo, protcoo) = row

            if protisdon:
                protein_ids, ligand_ids = [donoridx], [acceptoridx]
            else:
                protein_ids, ligand_ids = [acceptoridx], [donoridx]

            records.append(InteractionRecord(
                **base(resnr, restype, reschain, resnr_l, restype_l, reschain_l),
                interaction_type="hydrogen_bond",
                protein_atom_ids=format_atom_ids(protein_ids),
                ligand_atom_ids=format_atom_ids(ligand_ids),
                distance=float(dist_ha),
                angle=float(don_angle),
                details=(
                    f"dist_d_a={dist_da};donortype={donortype};"
                    f"acceptortype={acceptortype};sidechain={sidechain};"
                    f"protisdon={protisdon}"
                ),
                **_coords(
                    ligcoo, protcoo,
                    ligand_feature="acceptor" if protisdon else "donor",
                ),
            ))

        # ---- hydrophobic contacts ----
        for row in report.hydrophobic_info:
            (resnr, restype, reschain, resnr_l, restype_l, reschain_l,
             dist, ligcarbonidx, protcarbonidx, ligcoo, protcoo) = row

            records.append(InteractionRecord(
                **base(resnr, restype, reschain, resnr_l, restype_l, reschain_l),
                interaction_type="hydrophobic",
                protein_atom_ids=format_atom_ids([protcarbonidx]),
                ligand_atom_ids=format_atom_ids([ligcarbonidx]),
                distance=float(dist),
                angle=None,
                details="",
                **_coords(ligcoo, protcoo, ligand_feature="hydrophobic"),
            ))

        # ---- water bridges ----
        for row in report.waterbridge_info:
            (resnr, restype, reschain, resnr_l, restype_l, reschain_l,
             dist_aw, dist_dw, don_angle, water_angle, protisdon,
             donor_idx, donortype, acceptor_idx, acceptortype, water_idx,
             ligcoo, protcoo, watercoo) = row

            if protisdon:
                protein_ids, ligand_ids = [donor_idx], [acceptor_idx]
            else:
                protein_ids, ligand_ids = [acceptor_idx], [donor_idx]

            records.append(InteractionRecord(
                **base(resnr, restype, reschain, resnr_l, restype_l, reschain_l),
                interaction_type="water_bridge",
                protein_atom_ids=format_atom_ids(protein_ids),
                ligand_atom_ids=format_atom_ids(ligand_ids),
                distance=float(dist_aw),
                angle=float(don_angle),
                details=(
                    f"dist_d_w={dist_dw};water_angle={water_angle};"
                    f"water_atom_id={water_idx};donortype={donortype};"
                    f"acceptortype={acceptortype}"
                ),
                **_coords(
                    ligcoo, protcoo, watercoo,
                    ligand_feature="acceptor" if protisdon else "donor",
                ),
            ))

        # ---- salt bridges ----
        for row in report.saltbridge_info:
            (resnr, restype, reschain, prot_idx_list, resnr_l, restype_l,
             reschain_l, dist, protispos, lig_group, lig_idx_list,
             ligcoo, protcoo) = row

            records.append(InteractionRecord(
                **base(resnr, restype, reschain, resnr_l, restype_l, reschain_l),
                interaction_type="salt_bridge",
                protein_atom_ids=format_atom_ids(_split_plip_idx_list(prot_idx_list)),
                ligand_atom_ids=format_atom_ids(_split_plip_idx_list(lig_idx_list)),
                distance=float(dist),
                angle=None,
                details=f"protispos={protispos};lig_group={lig_group}",
                **_coords(
                    ligcoo, protcoo,
                    ligand_feature="negative" if protispos else "positive",
                ),
            ))

        # ---- pi-stacking ----
        for row in report.pistacking_info:
            (resnr, restype, reschain, resnr_l, restype_l, reschain_l,
             prot_idx_list, centdist, angle, offset, stack_type,
             lig_idx_list, ligcoo, protcoo) = row

            records.append(InteractionRecord(
                **base(resnr, restype, reschain, resnr_l, restype_l, reschain_l),
                interaction_type="pi_stacking",
                protein_atom_ids=format_atom_ids(_split_plip_idx_list(prot_idx_list)),
                ligand_atom_ids=format_atom_ids(_split_plip_idx_list(lig_idx_list)),
                distance=float(centdist),
                angle=float(angle),
                details=f"offset={offset};stack_type={stack_type}",
                **_coords(ligcoo, protcoo, ligand_feature="aromatic"),
            ))

        # ---- pi-cation ----
        for row in report.pication_info:
            (resnr, restype, reschain, prot_idx_list, resnr_l, restype_l,
             reschain_l, dist, offset, protcharged, lig_group,
             lig_idx_list, ligcoo, protcoo) = row

            records.append(InteractionRecord(
                **base(resnr, restype, reschain, resnr_l, restype_l, reschain_l),
                interaction_type="pi_cation",
                protein_atom_ids=format_atom_ids(_split_plip_idx_list(prot_idx_list)),
                ligand_atom_ids=format_atom_ids(_split_plip_idx_list(lig_idx_list)),
                distance=float(dist),
                angle=None,
                details=f"offset={offset};protcharged={protcharged};lig_group={lig_group}",
                # One side is the cation, the other the ring.
                **_coords(
                    ligcoo, protcoo,
                    ligand_feature="aromatic" if protcharged else "positive",
                ),
            ))

        # ---- halogen bonds ----
        for row in report.halogen_info:
            (resnr, restype, reschain, resnr_l, restype_l, reschain_l,
             sidechain, dist, don_angle, acc_angle, don_idx, donortype,
             acc_idx, acceptortype, ligcoo, protcoo) = row

            # PLIP's halogen-bond donor is always the ligand's halogen;
            # the acceptor is always the protein (unlike hydrogen bonds,
            # there is no protisdon flag here).
            records.append(InteractionRecord(
                **base(resnr, restype, reschain, resnr_l, restype_l, reschain_l),
                interaction_type="halogen_bond",
                protein_atom_ids=format_atom_ids([acc_idx]),
                ligand_atom_ids=format_atom_ids([don_idx]),
                distance=float(dist),
                angle=float(don_angle),
                details=(
                    f"acc_angle={acc_angle};donortype={donortype};"
                    f"acceptortype={acceptortype};sidechain={sidechain}"
                ),
                **_coords(ligcoo, protcoo, ligand_feature="halogen"),
            ))

        # ---- metal complexes ----
        for row in report.metal_info:
            (resnr, restype, reschain, resnr_l, restype_l, reschain_l,
             metal_idx, metal_type, target_idx, target_type, coordination,
             dist, location, rms, geometry, complexnum, metalcoo,
             targetcoo) = row

            # DD-271: `location` is where the TARGET (the coordinating atom)
            # sits; `resnr/restype/reschain` are the target's residue and the
            # `*_l` fields the METAL's. Measured on real PLIP 3.0.0 output
            # (tests/integration/test_r4_plip_metal_ownership_real.py).
            if location == "ligand":
                # DD-275: PLIP 3.0.0 only ever pairs a site's OWN metals
                # (`metal_complexation(self.ligand.metals, ...)`), so a
                # `ligand`-located row is the ligand's internal coordination
                # sphere (e.g. heme Fe -> its own pyrrole N). It is not a
                # protein-ligand contact, and emitting it named the ligand
                # itself as the PROTEIN residue -- a fingerprint feature that
                # is not a protein residue at all. Skipped loudly, as M3 does
                # below. The same metal's protein.* rows (e.g. heme Fe ->
                # CYS357 SG) are genuine contacts and are kept.
                logger.warning(
                    "Skipping metal_complex for '%s' pose %d: PLIP location "
                    "'ligand' is the ligand's own coordination (metal=%s idx=%s "
                    "-> target=%s idx=%s in %s%s), not a protein-ligand contact "
                    "(DD-275).",
                    identifier, pose, metal_type, metal_idx, target_type,
                    target_idx, restype, resnr,
                )
                continue
            elif location == "protein":
                # Never emitted by PLIP 3.0.0 (it assigns only `ligand`,
                # `protein.sidechain`, `protein.mainchain`, `water`); kept in
                # the same orientation as the branch below.
                protein_ids, ligand_ids = [target_idx], [metal_idx]
            elif isinstance(location, str) and location.startswith("protein"):
                # `protein.sidechain` / `protein.mainchain`: the target is a
                # protein atom (e.g. HIS94 NE2) and the metal is the record's
                # ligand-side residue (e.g. ZN262), so the protein side
                # carries the target id and the ligand side the metal id --
                # the same residues the record itself names.
                protein_ids, ligand_ids = [target_idx], [metal_idx]
            else:
                # M3: a metal PLIP says is NOT coordinated to this
                # protein-ligand pair (e.g. `water`, or a second
                # ligand's coordination leaking into this site's report)
                # must never become a fingerprint feature. The old code
                # emitted the record with EMPTY atom-id lists; downstream
                # `build_fingerprints` keys features purely on
                # (chain, resname, resnum, interaction_type) and never
                # screens atom ids, so the phantom row counted as a real
                # retained metal contact -- deciding eligibility/ranking
                # for exactly the metal systems DD-202 claims coverage
                # for. Skip the record entirely and say so loudly: a
                # skipped phantom is observable in logs, a phantom
                # feature is not.
                logger.warning(
                    "Skipping metal_complex for '%s' pose %d: PLIP location "
                    "%r is not this protein-ligand pair (metal=%s idx=%s, "
                    "target=%s idx=%s, coordination=%s, complexnum=%s) -- "
                    "not a retained contact for this compound.",
                    identifier, pose, location, metal_type, metal_idx,
                    target_type, target_idx, coordination, complexnum,
                )
                continue

            records.append(InteractionRecord(
                **base(resnr, restype, reschain, resnr_l, restype_l, reschain_l),
                interaction_type="metal_complex",
                protein_atom_ids=format_atom_ids(protein_ids),
                ligand_atom_ids=format_atom_ids(ligand_ids),
                distance=float(dist),
                angle=None,
                details=(
                    f"metal_idx={metal_idx};metal_type={metal_type};"
                    f"target_idx={target_idx};target_type={target_type};"
                    f"coordination={coordination};location={location};"
                    f"rms={rms};geometry={geometry};complexnum={complexnum}"
                ),
                # Every record that reaches here has the metal on the
                # ligand side and its coordinating atom on the protein
                # side (the branches above), so the points follow suit.
                **_coords(metalcoo, targetcoo, ligand_feature="metal"),
            ))

    return records
