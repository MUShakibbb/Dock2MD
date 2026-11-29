"""
writer.py

High-fidelity PDB writer for Dock2MD.

Writes the receptor-plus-ligand complex PDB: PDB v3.3 column formatting,
serial numbering, ligand CONECT records and ligand chain-ID selection.

Author : Md Misbah Uddin Shakib
Project: Dock2MD
"""

from __future__ import annotations

import logging
import math
import re
import string
from dataclasses import dataclass, field
from pathlib import Path
from typing import Iterable, Optional

from .constants import require_representable_coordinate
from .exceptions import ChainIDExhaustionError, WriterError
from .models import (
    Atom,
    Protein,
    Ligand,
)

logger = logging.getLogger(__name__)


#
# DD-058F2/DD-058H: filesystem-safe identifier normalization, shared
# by every place Dock2MD builds a file or directory name from a
# user-supplied compound identifier -- never the sole uniqueness
# guarantee where one is needed (RunEngine's `--keep-*` retention uses
# `candidate_index` for that, see run_engine.py's `_retention_subdir`),
# purely to avoid characters that are illegal, path-altering (e.g. a
# literal `/` silently creating unintended nested directories -- the
# real bug DD-058G's audit found and reproduced), or collision-prone
# on Windows/macOS (reserved characters, whitespace, case-
# insensitivity). Lives here, not in run_engine.py: `writer.py` is a
# leaf module with no dependency on RunEngine/BuildEngine, and
# `ComplexWriter` below is the one class that builds filenames
# directly from an identifier for EVERY caller (`build`/`batch`/
# `interactions`/`screen`/`run`), not just RunEngine's own retention
# path -- DD-058F2 only reached RunEngine's directory-sharding call
# site; DD-058H closes the same gap in this class's own filename
# construction, which every caller shares.
#
_IDENTIFIER_SAFE_CHARS_RE = re.compile(r"[^A-Za-z0-9_-]+")
# Windows reserves these bare device names (with or without any file extension)
# across NTFS/FAT, so creating `CON.pdbqt` or `NUL.sdf` fails with OS errors
# on native Windows. Applying the suffix uniformly keeps filenames identical
# across Linux, macOS, and Windows.
_WINDOWS_RESERVED_NAMES = frozenset({
    "CON", "PRN", "AUX", "NUL",
    *(f"COM{i}" for i in range(1, 10)),
    *(f"LPT{i}" for i in range(1, 10)),
})


def sanitize_identifier_for_filesystem(identifier: str, *, lowercase: bool = True) -> str:
    """
    Any character outside `[A-Za-z0-9_-]` becomes `_` (runs collapse
    to one); by default the result is also lowercased (case-insensitive
    filesystems already can't distinguish "A"/"a", so this removes a
    cosmetic inconsistency, not itself the safety mechanism) and capped
    at 80 characters so a pathological identifier can't meaningfully
    threaten Windows' `MAX_PATH`. An identifier that sanitizes to
    nothing (e.g. entirely punctuation) falls back to a fixed
    placeholder rather than an empty path segment. Already safe
    identifiers (the common case -- plain alphanumeric compound IDs)
    pass through unchanged apart from lowercasing. Windows reserved
    device stems (`CON`, `PRN`, `AUX`, `NUL`, `COM1`-`COM9`,
    `LPT1`-`LPT9`) receive a trailing `_` so files created from them
    work identically on Windows, macOS, and Linux.

    DD-185: `lowercase=False` exists for exactly one class of caller --
    a docking-engine runner naming the PREPARED ligand/DOCKED pose
    files it will retain (vina_runner.py and its four siblings). Those
    filenames round-trip back into `CompoundIdentity.from_docking_
    filename`, which is explicitly documented as case-preserving; if
    the writing side silently lowercases first, that promise is broken
    before it is ever kept, and `--reference-id`/library identifiers
    with meaningful case (e.g. a benchmark convention's uppercase
    reference-ligand identifier) fail to resolve later with no error
    at the point the case was actually lost. Every other caller (e.g.
    `ComplexWriter`'s human-facing complex filenames, which nothing
    re-parses for identity) keeps the default -- this is deliberately
    the narrowest possible carve-out, not a general behavior change.
    """

    sanitized = _IDENTIFIER_SAFE_CHARS_RE.sub("_", identifier).strip("_")
    if lowercase:
        sanitized = sanitized.lower()
    sanitized = sanitized[:80]
    if not sanitized:
        return "compound"
    if sanitized.upper() in _WINDOWS_RESERVED_NAMES:
        return f"{sanitized}_"
    return sanitized


# ==========================================================
# PDB Formatter
# ==========================================================

class PDBFormatter:
    """Strict PDB formatting rules."""

    @staticmethod
    def atom_name(atom: Atom) -> str:
        name = atom.name.strip()
        element = atom.element.strip().upper()
        if len(name) >= 4:
            return name[:4]
        if len(element) == 1:
            return f" {name:<3}"
        return f"{name:<4}"

    @classmethod
    def atom_line(
        cls, atom: Atom, serial: int, record: str = "ATOM",
        chain_override: Optional[str] = None,
    ) -> str:
        if not all(map(math.isfinite, (atom.x, atom.y, atom.z))):
            raise ValueError(f"Invalid coordinates for {atom.name}")

        #
        # DD-149: finiteness was the only guard here, which let a
        # magnitude too large for the 8-character column through. NaN
        # was refused; 10000.0 silently corrupted the line.
        #
        for axis, value in (("x", atom.x), ("y", atom.y), ("z", atom.z)):
            require_representable_coordinate(
                value,
                axis=axis,
                context=f"atom {atom.name!r} of residue {atom.residue_name}{atom.residue_index}",
            )

        #
        # DD-061B: `chain_override`, when given, replaces `atom.chain_id`
        # for formatting purposes only -- it never mutates the `Atom`
        # itself. This is how `ComplexWriter`'s deterministic,
        # collision-free ligand chain-ID selection (see
        # `resolve_ligand_chain_id` below) actually takes effect: every
        # other caller (protein atoms, and any caller not passing this
        # argument) is completely unaffected, since `None` preserves
        # today's exact behavior of using `atom.chain_id` verbatim.
        #
        chain_id = chain_override if chain_override is not None else atom.chain_id

        return (
            f"{record:<6}"
            f"{serial:>5d} "
            f"{cls.atom_name(atom)}"
            f"{atom.altloc[:1]:1}"
            f"{atom.residue_name[:3]:>3} "
            f"{chain_id[:1]:1}"
            f"{atom.residue_index:>4d}"
            f"{atom.insertion_code[:1]:1}"
            f"   "
            f"{atom.x:>8.3f}"
            f"{atom.y:>8.3f}"
            f"{atom.z:>8.3f}"
            f"{atom.occupancy:>6.2f}"
            f"{atom.bfactor:>6.2f}"
            f"          "
            f"{atom.element.strip().upper().rjust(2):>2}"
            f"  "
        )


# ==========================================================
# DD-061B: receptor element-column correction
# ==========================================================
#
# Byte-preserving, targeted fix for one specific, confirmed gap (DD-061A):
# when the receptor was supplied as `.pdbqt`, `add_original_protein` passes
# the file's original ATOM/HETATM lines through verbatim (correctly, for
# every other field -- see that method's own docstring on serial
# rebasing). But a PDBQT line's element-column position (conventionally
# columns 77-78) actually holds the AutoDock ATOM TYPE token (`OA`, `HD`,
# `NA`, `A`, ...), not a real element symbol -- `ProteinParser` already
# resolves the true element into `Atom.element` for its own in-memory use,
# but that corrected value was never written back into the passed-through
# line.
#
# `_patch_receptor_element_column` closes exactly that gap, and nothing
# else: it rewrites only the two-character element field of one already-
# formatted line, using the parser's own already-resolved `Atom.element`
# (never re-derived here), and is a genuine no-op whenever that field
# already matches (e.g. every `.pdb`-sourced receptor line, where
# `Atom.element` already comes directly from that same column).


def _patch_receptor_element_column(
    line: str, element_by_serial: dict[int, str],
) -> str:
    """
    Overwrite exactly the trailing two-character element field of one
    ATOM/HETATM line with the resolved element for that atom's serial
    number, leaving every other byte of the line untouched.

    Deliberately NOT a fixed `line[76:78]` slice: `parser.py`'s own
    `_extract_pdbqt_atom_type` already documents that a real PDBQT
    line's trailing type/element field is not reliably at that exact
    offset -- a negative partial charge is one character wider than a
    positive one, shifting every subsequent column left by one, with
    no compensating padding in real files. The field is instead always
    the last two characters of the line's significant (non-trailing-
    whitespace) content: a right-justified, at-most-two-character
    token with at least one separating space before it whenever the
    raw token itself is only one character wide (it must be a distinct
    whitespace-delimited token for `Atom.element` to have been resolved
    from it at all) -- so replacing exactly those two characters can
    never touch anything else on the line, however the preceding
    charge field's width shifted things.

    A no-op (returns `line` unchanged) whenever the record is not
    ATOM/HETATM, the serial has no resolved element, the line is too
    short to safely contain a two-character field, or the existing
    field already matches -- this only ever rewrites a genuine,
    confirmed mismatch on a genuine atom record, never blind-reformats
    an already-correct (e.g. `.pdb`-sourced) line or a differently-
    shaped record (TER, ...) that merely happens to share a numeric
    field at the same position as a serial. Checked here directly,
    not only by the caller, so this function is safe to call in
    isolation.
    """

    if line[:6].strip() not in ("ATOM", "HETATM"):
        return line

    try:
        serial = int(line[6:11])
    except ValueError:
        return line

    resolved = element_by_serial.get(serial)
    if not resolved:
        return line

    body = line.rstrip("\r\n")
    newline = line[len(body):]

    core = body.rstrip()
    if len(core) < 2:
        return line

    resolved_field = resolved.strip().upper()
    if not resolved_field:
        return line

    #
    # DD-180: already conformant -- the element is the last significant
    # token AND that token sits in columns 77-78. Returned byte-identical,
    # which is what keeps every `.pdb`-sourced receptor line untouched.
    #
    if len(core) <= 78 and core[-2:].strip().upper() == resolved_field:
        return line

    #
    # Otherwise the element has to MOVE, not merely change value. A
    # `.pdbqt`-derived line carries a partial-charge field in columns
    # 67-76, and a negative charge is one character wider than a positive
    # one, so the atom-type token ends up past the element field entirely.
    # DD-061B rewrote that token in place, which fixed its value and left
    # columns 77-78 blank; OpenBabel then rejects the file outright
    # ("columns 77-78 should contain the element symbol ... found '  '"),
    # and PLIP with it. See DD-179 §12 and DD-180.
    #
    # So: blank the old token wherever it sits, pad to the full 80-column
    # record, and write the element right-justified into 77-78 where the
    # format defines it.
    #
    token_start = len(core) - 2
    body = body[:token_start] + "  " + body[token_start + 2:]
    body = body.ljust(80)
    body = body[:76] + resolved_field.rjust(2) + body[78:]
    # `PDBWriter._append` ljust(80)s every line anyway, so a full-width
    # record here is the shape the file already gets.
    return body + newline


# ==========================================================
# DD-061B: ligand CONECT generation
# ==========================================================


def build_ligand_conect_lines(
    ligand: Ligand, atom_serials: list[int],
) -> list[str]:
    """
    Build wwPDB CONECT records for the ligand's already-reconstructed
    bond graph -- `ligand.rdkit_mol`'s own bonds, exactly as chemistry.py
    left them. Never geometry-perceived: a `ligand.rdkit_mol` of `None`
    (visualization mode, which carries no reconciled bond graph at all)
    returns an empty list rather than guessing connectivity from
    coordinates.

    Verified directly against the current wwPDB v3.30 Format Guide,
    Coordinate Section, CONECT record (wwpdb.org/documentation/file-
    format-content/format33/sect10.html) -- not assumed from RDKit's
    behavior or general PDB familiarity:

    * Symmetric, fully redundant listing (implemented here) IS the
      spec's own model, verbatim: "All atoms connected to the atom
      with serial number in columns 7-11 are listed in the remaining
      fields of the record," and "The connectivity list given here is
      redundant in that each bond indicated is given twice, once with
      each of the two atoms involved specified in columns 7-11." This
      is *stricter* than RDKit's own `MolToPDBBlock` writer, which
      lists each bond from only one (higher-serial) side to halve its
      own line count -- confirmed by direct comparison during
      implementation that RDKit's convention is not lossy either (both
      carry the same graph, just with different redundancy), but the
      fully-symmetric form implemented here is the one the spec
      actually describes, not a stylistic choice.
    * Continuation records (implemented here for any atom needing more
      than 4 slots) ARE explicitly spec-mandated, not a Dock2MD
      invention: "If more than four fields are required because of
      exceptional cases, a second CONECT record with the same atom
      serial number in columns 7-11 will be used." The spec also
      requires records to "occur in increasing order of the atom
      serial numbers," which this implementation satisfies structurally
      (atoms are processed in ascending position order, and every
      position maps to a monotonically increasing serial -- see
      `atom_serials`' construction in `PDBWriter.add_ligand`).
    * Bond ORDER (single/double/triple/aromatic) is explicitly outside
      the spec's scope: the CONECT section as published says nothing
      about differentiating bond multiplicity -- CONECT is a plain
      connectivity (is-there-a-bond) graph as far as wwPDB is
      concerned, not a valence-aware one. Representing order by
      listing a partner's serial once per integer bond order (a double
      bond's partner appears twice, a triple bond's three times) is
      therefore a deliberate, evidence-informed convention adopted
      here -- the same one RDKit's own writer uses, and confirmed
      empirically (via a real aromatic-ring + double-bond molecule,
      written then re-parsed with RDKit's own `MolFromPDBBlock`) to be
      correctly recoverable -- but it is NOT an official wwPDB
      requirement, and is not represented as one. The spec neither
      recommends nor prohibits it; since a spec-minimal single-listing
      would silently discard exactly the double-bond/aromaticity
      information this checkpoint was asked to preserve, the more
      informative, still spec-compatible convention was kept rather
      than reverted to a lossier "safe minimum."
    * A copy of the molecule (the original `ligand.rdkit_mol` is never
      mutated) is Kekulized first, since the above bond-order
      convention needs concrete single/double orders for aromatic
      bonds -- PDB's CONECT has no aromatic-bond concept to represent
      directly.

    `atom_serials[i]` must be the PDB serial number already written
    for `ligand.atoms[i]` / `ligand.rdkit_mol`'s atom `i` -- position-
    for-position correspondence, guaranteed by `CoordinateTransfer`/
    `HydrogenOptimizer` (chemistry.py), which never reorder or add/drop
    atoms. If that invariant is ever violated (atom-count mismatch),
    CONECT generation is skipped with a warning rather than emitting a
    record against the wrong atom.

    An atom needing more than 4 connection slots here gets one or more
    CONECT continuation records sharing the same base serial, exactly
    as the spec's own "second CONECT record" provision describes. No
    partner is ever dropped.
    """

    if ligand.rdkit_mol is None:
        return []

    from rdkit import Chem

    working = Chem.Mol(ligand.rdkit_mol)

    try:
        Chem.Kekulize(working, clearAromaticFlags=False)
    except Exception as exc:
        logger.debug(
            "CONECT: Kekulization failed (%s); using existing bond "
            "orders as-is.", exc,
        )

    if working.GetNumAtoms() != len(atom_serials):
        logger.warning(
            "Skipping CONECT generation: ligand RDKit mol has %d "
            "atom(s) but %d serial(s) were written -- refusing to "
            "guess a correspondence.",
            working.GetNumAtoms(), len(atom_serials),
        )
        return []

    neighbors: dict[int, list[int]] = {
        i: [] for i in range(working.GetNumAtoms())
    }

    for bond in working.GetBonds():
        begin = bond.GetBeginAtomIdx()
        end = bond.GetEndAtomIdx()
        multiplicity = round(bond.GetBondTypeAsDouble())
        if multiplicity < 1:
            continue
        for _ in range(multiplicity):
            neighbors[begin].append(end)
            neighbors[end].append(begin)

    lines: list[str] = []

    for position in sorted(neighbors):
        partner_positions = sorted(neighbors[position])
        if not partner_positions:
            continue

        serial = atom_serials[position]
        partner_serials = [atom_serials[p] for p in partner_positions]

        for chunk_start in range(0, len(partner_serials), 4):
            chunk = partner_serials[chunk_start: chunk_start + 4]
            lines.append(
                "CONECT"
                + f"{serial:>5d}"
                + "".join(f"{partner:>5d}" for partner in chunk)
            )

    return lines


# ==========================================================
# DD-061B: deterministic ligand chain-ID selection
# ==========================================================
#
# Priority order, fixed and documented:
#   1. "L" -- Dock2MD's existing default. Tried first so the ligand
#      chain only ever changes from today's behavior when a real
#      collision exists, not as a matter of course.
#   2. The REST of the uppercase alphabet, in REVERSE ("Z" down to
#      "A", skipping "L") -- not merely the last few letters ("X",
#      "Y", "Z"). Real PDB depositions letter their chains forward and
#      sequentially from "A" (a single-chain protein: "A"; a
#      homodimer: "A", "B"; an antibody complex: commonly "H"/"L"/"A"
#      or similar, still starting near the front) -- this is common
#      enough, across enough real structures, that searching from the
#      OPPOSITE end of the alphabet gives the largest practical safety
#      margin against collision for the common case, without needing
#      to know in advance how many chains a given receptor actually
#      uses. A truncated tail-only set (just "X"/"Y"/"Z", or the
#      second half "M".."Z") would exhaust quickly for a receptor with
#      more chains than that -- multi-subunit assemblies, several
#      cofactors each on their own chain, viral capsid/ribosome-style
#      depositions with dozens of chains are all real, not
#      hypothetical. Committing to the FULL reverse alphabet (25
#      candidates after "L") maximizes headroom before ever falling
#      through to lowercase, while still trying the least-likely-to-
#      collide letters first. The exact ordering beyond "L" is a
#      practical heuristic, not a chemical or spec requirement -- any
#      fixed, deterministic order satisfies the correctness contract
#      (never collide, same receptor always yields the same choice);
#      this one was chosen to succeed on the very first try (i.e.
#      keep "L") for the overwhelming majority of real single-chain-
#      or-few-chain receptors, and to degrade gracefully rather than
#      exhausting quickly for the rarer many-chain case.
#   3. Lowercase letters, same reverse order, then digits "0"-"9" --
#      both valid single-character wwPDB chain IDs, tried only once
#      every plausible uppercase choice is exhausted.
# A receptor occupying all 62 of these (vanishingly unlikely for any
# real single structure) raises rather than silently reusing one.

_CHAIN_ID_PRIORITY: tuple[str, ...] = (
    "L",
    *(c for c in reversed(string.ascii_uppercase) if c != "L"),
    *reversed(string.ascii_lowercase),
    *"0123456789",
)


def resolve_ligand_chain_id(occupied_chain_ids: Iterable[str]) -> str:
    """
    Choose a single-character ligand chain ID guaranteed not to
    collide with any of `occupied_chain_ids` (the receptor's own
    `Protein.chain_ids`), via `_CHAIN_ID_PRIORITY`'s fixed order.

    Purely a function of `occupied_chain_ids` -- deterministic, so an
    identical receptor always yields an identical ligand chain ID,
    regardless of run order, ligand identity, or which command invoked
    it. Raises `ChainIDExhaustionError` (never silently collides) if
    every candidate is already occupied.
    """

    occupied = {c.strip() for c in occupied_chain_ids if c.strip()}

    for candidate in _CHAIN_ID_PRIORITY:
        if candidate not in occupied:
            return candidate

    raise ChainIDExhaustionError(
        "Every candidate single-character chain ID (A-Z, a-z, 0-9) is "
        "already used by this receptor -- cannot assign a "
        "collision-free chain ID to the reconstructed ligand.",
        fix_suggestion=(
            "This receptor already uses all 62 possible single-character "
            "chain IDs; Dock2MD cannot invent a new one. Consider "
            "renumbering or merging some receptor chains before "
            "reconstruction."
        ),
    )


# ==========================================================
# PDB Writer
# ==========================================================

class PDBWriter:
    def __init__(self):
        self._lines: list[str] = []
        self._serial = 1

    def _append(self, line: str):
        self._lines.append(line.ljust(80))

    def add_original_protein(self, protein: Protein):
        if protein.pdb_lines:
            #
            # DD-061B: the receptor's element column is corrected here,
            # not in `parser.py` -- `Atom.element` is already resolved
            # correctly there (e.g. AutoDock's `OA` -> real `O`), but
            # this verbatim pass-through of the original file's lines
            # (kept for every OTHER field: coordinates, occupancy,
            # B-factor, serials, residue/chain identity, altLoc, ...)
            # previously carried that unresolved raw column through
            # unchanged. `element_by_serial` reuses the parser's own
            # resolution; nothing here re-derives an element or touches
            # any other field.
            #
            element_by_serial = {
                atom.index: atom.element for atom in protein.atoms
            }

            for line in protein.pdb_lines:
                record = line[:6].strip()
                if record in ("ATOM", "HETATM"):
                    line = _patch_receptor_element_column(line, element_by_serial)
                self._append(line)

            #
            # The next free serial must be computed from EVERY record
            # that can carry one -- ATOM, HETATM, *and* TER -- not just
            # the last ATOM/HETATM. A well-formed input file's trailing
            # TER record already occupies "last atom serial + 1"; using
            # that same number for the ligand's first atom silently
            # duplicates it (TER and the first ligand HETATM both get
            # e.g. serial 5). Scanning all records for the true maximum
            # avoids the collision regardless of chain/TER layout.
            #

            max_serial = 0

            for line in protein.pdb_lines:

                if not line.startswith(("ATOM", "HETATM", "TER")):

                    continue

                try:

                    serial = int(line[6:11])

                except ValueError:

                    continue

                if serial > max_serial:

                    max_serial = serial

            if max_serial:

                self._serial = max_serial + 1

            else:

                logger.warning("Unable to determine last atom serial. Restarting numbering.")

                self._serial = 1
        else:
            for atom in protein.atoms:
                self._append(PDBFormatter.atom_line(atom, self._serial))
                self._serial += 1

    def add_ligand(self, ligand: Ligand, chain_id: Optional[str] = None):
        # Prevent duplicate TER records
        if not self._lines or not self._lines[-1].strip().startswith("TER"):
            self._append("TER")

        #
        # DD-061B: `chain_id`, when given, is written into every ligand
        # HETATM line via `PDBFormatter.atom_line`'s `chain_override`
        # (formatting-only -- `ligand.atoms` itself is never mutated).
        # `atom_serials` records the exact serial assigned to each
        # position in `ligand.atoms`, in order, so `build_ligand_conect_lines`
        # can reference the SAME serials just written, not re-derive them.
        #
        atom_serials: list[int] = []
        for atom in ligand.atoms:
            atom_serials.append(self._serial)
            self._append(
                PDBFormatter.atom_line(
                    atom, self._serial, record="HETATM", chain_override=chain_id,
                )
            )
            self._serial += 1

        for conect_line in build_ligand_conect_lines(ligand, atom_serials):
            self._append(conect_line)

    def write(self, filename: Path, overwrite: bool = True):
        if filename.exists() and not overwrite:
            raise WriterError(
                f"Output file already exists: {filename}",
                fix_suggestion="Pass --overwrite to replace existing output files.",
            )
        self._append("END")
        filename.parent.mkdir(parents=True, exist_ok=True)
        #
        # `newline="\n"`: PDB is a fixed-column, LF-terminated format and
        # the reconstruction fixtures are byte-level (MD5) contracts, so
        # the bytes on disk must not depend on the platform. Without it,
        # Windows text mode translates every "\n" into "\r\n" and
        # identical input produces different output bytes there. A no-op
        # on Linux, where "\n" is already the on-disk terminator.
        #
        with filename.open("w", encoding="utf-8", newline="\n") as f:
            f.write("\n".join(self._lines) + "\n")


# ==========================================================
# Writer API
# ==========================================================

@dataclass(slots=True)
class WriterResult:
    output_file: Path
    atom_count: int
    protein_atoms: int
    ligand_atoms: int
    pose: int
    mode: str
    success: bool = True
    warnings: list[str] = field(default_factory=list)


class ComplexWriter:
    def __init__(self, output_directory: Path, overwrite: bool = False):
        self.output_directory = output_directory
        self.overwrite = overwrite

    def write(
        self, protein: Protein, ligand: Optional[Ligand], identifier: str,
        pose: int, visualization: bool = False,
        destination_directory: Optional[Path] = None,
        file_stem: Optional[str] = None,
    ) -> WriterResult:
        writer = PDBWriter()
        writer.add_original_protein(protein)

        ligand_count = 0
        if ligand:
            #
            # DD-061B: chosen once per complex, purely from the
            # receptor's own chain IDs -- see `resolve_ligand_chain_id`.
            #
            ligand_chain_id = resolve_ligand_chain_id(protein.chain_ids)
            writer.add_ligand(ligand, chain_id=ligand_chain_id)
            ligand_count = len(ligand.atoms)

        suffix = "visual" if visualization else "complex"
        #
        # DD-058F2: `destination_directory` is an optional per-call
        # override of `self.output_directory` -- `None` (every caller
        # except RunEngine's own --keep-complexes path) preserves this
        # class's exact prior behavior unchanged. RunEngine uses this to
        # write into a candidate_index-sharded subdirectory without
        # this general-purpose writer needing any concept of
        # candidate_index itself.
        #
        target_directory = destination_directory if destination_directory is not None else self.output_directory
        #
        # DD-058H: DD-058F2 sanitized the DIRECTORY side of RunEngine's
        # own sharded retention path but left this class's FILENAME
        # construction using the raw identifier -- a real, reproduced
        # bug (DD-058G's audit): an identifier containing `/` silently
        # creates unintended nested directories here, and an
        # unbounded-length identifier can push the full path past
        # Windows' MAX_PATH even though the directory side was already
        # capped. Applies to every caller of this class (`build`/
        # `batch`/`interactions`/`screen`/`run`), not just RunEngine's
        # retention path -- this bug was never RunEngine-specific.
        # Already-safe identifiers (the common case) are unaffected
        # apart from lowercasing.
        #
        # DD-297: `run` passes the stem it decided for the whole library, so
        # a flat `complexes/` folder never holds two compounds under one
        # name; every other caller keeps the sanitised identifier.
        safe_identifier = file_stem or sanitize_identifier_for_filesystem(identifier)
        filename = (
            Path(target_directory)
            / f"{safe_identifier}_pose{pose}_{suffix}.pdb"
        )
        writer.write(filename, overwrite=self.overwrite)

        logger.info(
            "Complex written to '%s' (%d protein atoms, %d ligand atoms).",
            filename,
            len(protein.atoms),
            ligand_count,
        )

        return WriterResult(
            output_file=filename,
            atom_count=len(protein.atoms) + ligand_count,
            protein_atoms=len(protein.atoms),
            ligand_atoms=ligand_count,
            pose=pose,
            mode="visualization" if visualization else "md"
        )