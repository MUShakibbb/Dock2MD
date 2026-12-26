"""
receptor_ligand_extraction.py

DD-054D: identify a receptor's own co-crystallized small-molecule
ligand automatically (Workflow A), compute its autobox using the same
algorithm the existing separate-file workflow uses, and produce a
cleaned receptor with ONLY that ligand removed -- protein, waters,
ions, and every other cofactor preserved verbatim. The existing,
separate-file autobox workflow (`reference_box.py`, `--autobox-ligand`)
is completely unaffected; this module only adds a second way to obtain
reference-ligand coordinates.

Automatic-detection policy (verified against a 12-structure real-PDB
survey -- 4EY7, 1ATP, 4HHB, 1CA2, 1IGT, 1BSG, 1D3Z, 193L, 1LDM, 3HTB,
6LU7, 1HVR -- not assumed from a single example):

* Water, and PLIP's own curated `biolip_list` (465 real crystallization-
  artifact HETIDs), `METAL_IONS`, and `UNSUPPORTED` are excluded --
  reusing PLIP's already-a-hard-dependency data, never a second,
  competing exclusion list.
* Any HETATM residue LINK- or CONECT-bonded to a real protein ATOM
  record is excluded. This is NOT limited to "covalent inhibitors":
  real modified amino acids (SEP/TPO/CSO in real 1ATP/1HVR), N-linked
  glycans (NAG/FUC in real 1IGT/4EY7), and coordinated cofactors (HEM
  in real 4HHB) all show this exact pattern and are NOT in
  `biolip_list` -- confirmed empirically, a real gap a biolip_list-only
  design would have missed. Auto-selection cannot reliably tell
  whether a covalently/coordinately attached group is the intended
  docking reference, so none of these are auto-selected in v1 -- a
  general principle, not a per-molecule blocklist.
* More than one `MODEL` in the receptor, or a non-blank `altLoc` on a
  candidate, is rejected -- consistent with `reference_box.py`'s
  existing separate-file reader.
* Exactly one surviving candidate -> auto-selected. Zero or multiple
  -> a hard, explicit error (never a guess), naming every HETATM group
  considered and why it was kept or excluded.

Disambiguation token format -- deliberately NOT `flexible_docking`/
`eligibility`/`key_contacts`' existing `CHAIN:RESNAMENUM` grammar
(real bug found and fixed during implementation): that grammar's
`_split_residue_token` splits on the FIRST point a trailing digit run
begins, which is unambiguous for amino acid codes (never end in a
digit) but genuinely ambiguous for ligand HETIDs, which routinely do
(confirmed on the real ligand this module was validated against:
`_split_residue_token('A:E20604', ...)` silently returns
`('A', 'E', 20604)` -- resname `'E'`, not `'E20'`). This module
therefore uses its own small, unambiguous, colon-delimited
`CHAIN:RESNAME:RESNUM` format instead (e.g. `A:E20:604`) -- a
deliberate, evidence-based departure from the "reuse the existing
grammar" instinct, not an oversight.

A bare residue name with no colon at all (e.g. `E20`) is also accepted,
as a convenience form: it is matched only against the candidates that
already survived automatic exclusion, erroring if that's zero or more
than one (listing the fully-qualified choices). It is intentionally
NOT a shortcut for the fully-qualified override -- see
`_parse_receptor_ligand_selector`.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import math
import os
from dataclasses import dataclass
from pathlib import Path
from typing import Optional, Sequence

from .constants import (
    PDB_ATOM_RECORD,
    PDB_CHAIN_ID,
    PDB_CONECT_RECORD,
    PDB_HETATM_RECORD,
    PDB_INSERTION,
    PDB_LINK_CHAIN1,
    PDB_LINK_CHAIN2,
    PDB_LINK_ICODE1,
    PDB_LINK_ICODE2,
    PDB_LINK_RECORD,
    PDB_LINK_RESID1,
    PDB_LINK_RESID2,
    PDB_LINK_RESNAME1,
    PDB_LINK_RESNAME2,
    PDB_MODEL_RECORD,
    PDB_RES_ID,
    PDB_RES_NAME,
    PDB_X,
    PDB_Y,
    PDB_Z,
    STANDARD_RESIDUES,
)
from .exceptions import DockingRunnerError
from .ligand_selector import LigandSelectorSyntaxError, parse_qualified_ligand_selector
from .reference_box import _connected_components_by_distance, _reject_if_nonfinite

_WATER_RESNAMES = {"HOH", "WAT", "DOD", "H2O"}

_STD_COVALENT_RADII: dict[str, float] = {
    "H": 0.31, "D": 0.31, "B": 0.84, "C": 0.76, "N": 0.71, "O": 0.66,
    "F": 0.57, "NA": 1.66, "SI": 1.11, "P": 1.07, "S": 1.05, "CL": 1.02, "BR": 1.20,
    "SE": 1.20, "I": 1.39, "MG": 1.41, "CA": 1.76, "MN": 1.39, "FE": 1.32,
    "CO": 1.26, "NI": 1.24, "CU": 1.32, "ZN": 1.22,
}

_PDB_TWO_LETTER_METALS = {"SI", "SE", "FE", "ZN", "MG", "MN", "CU", "NI", "AL"}
_PDB_AMBIGUOUS_TWO_LETTER = {"CA", "CO", "NA"}


def _parse_conect_serials(line: str, known_serials: set[str] | None = None) -> list[str]:
    """
    Parse atom serials from a PDB CONECT record, tolerating touching 5-digit
    fields (e.g. ``CONECT1000010001`` or ``CONECT 999910000``) as well as
    space-separated tokens without splitting malformed 6+ digit integers across
    unrelated boundaries.
    """
    del known_serials  # kept in signature for backward-compatible internal callers
    body = line[6:].rstrip("\r\n")
    if not body.strip():
        return []
    if len(body) % 5 == 0:
        chunks = [body[i:i + 5].strip() for i in range(0, len(body), 5)]
        if all(c.isdigit() and " " not in c for c in chunks):
            return chunks
    out: list[str] = []
    for tok in body.split():
        if len(tok) > 5 and tok.isdigit() and len(tok) % 5 == 0:
            out.extend(tok[i:i + 5] for i in range(0, len(tok), 5))
        else:
            out.append(tok)
    return out


def _element_from_pdb_line(line: str) -> str:
    element = line[76:78].strip() if len(line) >= 78 else ""
    if not element:
        raw_name = line[12:16]
        stripped = raw_name.strip()
        letters = "".join(ch for ch in stripped if ch.isalpha())
        if not letters:
            return ""
        cand2 = raw_name[:2].upper()
        if stripped[:2].upper() in ("CL", "BR"):
            element = stripped[:2].upper()
        elif len(raw_name) >= 2 and raw_name[0] != " " and (
            (cand2 in _PDB_TWO_LETTER_METALS and letters.upper() == cand2)
            or (cand2 in _PDB_AMBIGUOUS_TWO_LETTER and stripped.upper() == cand2)
        ):
            element = cand2
        else:
            element = letters[0].upper()
    element = element[0].upper() + element[1:].lower() if len(element) > 1 else element.upper()
    return "H" if element == "D" else element


def _pdb_atom_record(line: str) -> Optional[tuple[str, tuple[float, float, float]]]:
    element = _element_from_pdb_line(line)
    try:
        xyz = (float(line[PDB_X]), float(line[PDB_Y]), float(line[PDB_Z]))
    except ValueError:
        return None
    return (element, xyz)


def _covalent_radius(element: str) -> Optional[float]:
    if not element:
        return None
    key = element.upper()
    if key in _STD_COVALENT_RADII:
        return _STD_COVALENT_RADII[key]
    try:
        from rdkit import Chem
        return Chem.GetPeriodicTable().GetRcovalent("H" if key == "D" else element.capitalize())
    except Exception:  # noqa: BLE001 -- unknown element safely falls back
        return None


def _atoms_within_bond_distance(
    atoms_a: Sequence[tuple[str, tuple[float, float, float]]],
    atoms_b: Sequence[tuple[str, tuple[float, float, float]]],
    *,
    factor: float = 1.35,
) -> bool:
    """
    True if any atom in `atoms_a` and `atoms_b` are within covalent/coordination
    bonding distance, used to disambiguate CONECT links when concatenated ATOM
    and HETATM blocks restart/collide PDB atom serial numbers (DD-505).
    """
    for el_a, xyz_a in atoms_a:
        r_a = _covalent_radius(el_a)
        for el_b, xyz_b in atoms_b:
            if max(abs(a - b) for a, b in zip(xyz_a, xyz_b)) > 5.0:
                continue
            r_b = _covalent_radius(el_b)
            cutoff = factor * (r_a + r_b) if (r_a is not None and r_b is not None) else 2.5
            if math.dist(xyz_a, xyz_b) <= cutoff:
                return True
    return False


class _PlipNotInstalledError(DockingRunnerError):
    """PLIP itself is absent -- distinct from a broken PLIP installation."""


def _biolip_exclusion_sets() -> tuple[set, set, set]:
    """
    Deferred import of PLIP's own curated exclusion data (DD-054D) --
    reuses the SAME data PLIP itself already ships as a hard dependency,
    never a second, competing list.

    A missing PLIP raises `_PlipNotInstalledError` (a
    `DockingRunnerError`) with an actionable `fix_suggestion`. Only that
    specific environment fault may be downgraded by the fully-qualified
    selector: an ImportError from PLIP's own dependency chain means a
    broken installation and must remain visible, not silently disable
    the audit's exclusion data.
    """

    from .plip_environment import ensure_win32_openbabel_datadir

    # DD-513: importing any `plip.*` submodule triggers Open Babel
    # initialization; resolve BABEL_DATADIR on Windows first.
    ensure_win32_openbabel_datadir()

    try:
        from plip.basic import config as plip_config
    except ModuleNotFoundError as exc:
        if exc.name not in {"plip", "plip.basic"}:
            raise
        raise _PlipNotInstalledError(
            "PLIP is not installed in the active Python environment, and "
            "its curated BioLiP/metal-ion exclusion data (DD-054D) is "
            "required for receptor-embedded ligand detection.",
            fix_suggestion=(
                "Install PLIP (e.g. `conda install -c conda-forge plip`) "
                "in the environment Dock2MD is running in -- or bypass the "
                "heuristic entirely by naming the ligand fully-qualified "
                "(CHAIN:RESNAME:RESNUM, e.g. 'A:E20:604'), which matches "
                "the receptor's own HETATM records directly."
            ),
        ) from exc

    return (
        set(plip_config.biolip_list), set(plip_config.METAL_IONS), set(plip_config.UNSUPPORTED),
    )


@dataclass(frozen=True, slots=True)
class ReceptorLigandCandidate:
    """One HETATM residue group identified as the selected autobox reference."""

    chain: str
    resname: str
    resnum: int
    icode: str
    heavy_atom_count: int
    canonical_id: str  # "CHAIN:RESNAME:RESNUM" -- this module's own unambiguous format


def _parse_receptor_ligand_id(token: str) -> tuple[Optional[str], str, int]:
    """
    Parse the fully-qualified form of `docking.box.autobox_receptor_ligand`
    -- `CHAIN:RESNAME:RESNUM` (e.g. `A:E20:604`) or chainless
    `RESNAME:RESNUM`. See this module's own docstring for why this is a
    dedicated, colon-delimited format rather than the existing
    `CHAIN:RESNAMENUM` grammar.
    """

    try:
        return parse_qualified_ligand_selector(token)
    except LigandSelectorSyntaxError as exc:
        raise DockingRunnerError(str(exc)) from None


def _parse_receptor_ligand_selector(token: str):
    """
    Parse `docking.box.autobox_receptor_ligand`, which accepts two
    distinct forms:

    * A bare residue name with no colon at all (e.g. `"E20"`) -- a
      convenience form matched only against the candidates that already
      survived the automatic exclusion policy (water/covalent-link/
      metal-ion/BioLiP/altLoc). Returned here as a plain `str`.
    * The fully-qualified, colon-delimited form (`CHAIN:RESNAME:RESNUM`
      or chainless `RESNAME:RESNUM`) -- an explicit override matched
      against the FULL raw HETATM set, bypassing those exclusion
      heuristics (unchanged from the original DD-054D behavior; see
      `_parse_receptor_ligand_id`). Returned here as the `(chain,
      resname, resnum)` tuple `_parse_receptor_ligand_id` produces.

    Dispatch is purely syntactic (presence of `:`) so the two forms can
    never be confused with each other.
    """

    token = token.strip()
    if not token:
        raise DockingRunnerError("docking.box.autobox_receptor_ligand cannot be empty.")
    if ":" not in token:
        return token
    return _parse_receptor_ligand_id(token)


@dataclass(frozen=True, slots=True)
class _RawResidue:
    chain: str
    resname: str
    resnum: int
    icode: str
    coords: tuple[tuple[float, float, float], ...]
    altlocs: frozenset
    heavy_atom_count: int


def _is_hydrogen_record(line: str) -> bool:
    """
    Element columns 77-78 when present, else the atom name's first letter
    after any leading digits -- the same fallback `reference_box` applies.
    """
    element = line[76:78].strip().upper() if len(line) >= 78 else ""
    if element:
        return element in ("H", "D")
    return line[12:16].strip().lstrip("0123456789").upper()[:1] == "H"


def _residue_key_from_columns(line: str) -> Optional[tuple]:
    if len(line) < 27:
        return None
    resname = line[PDB_RES_NAME].strip()
    chain = line[PDB_CHAIN_ID].strip()
    resid_text = line[PDB_RES_ID].strip()
    icode = line[PDB_INSERTION].strip()
    if not resname or not resid_text:
        return None
    try:
        resnum = int(resid_text)
    except ValueError:
        return None
    return (chain, resname, resnum, icode)


def _scan_receptor(receptor_path: Path):
    """
    One pass building everything the exclusion policy needs: HETATM
    residues (grouped, with coordinates/altLocs), the real MODEL count,
    and the raw ATOM-record residue-identity/serial sets (plus coordinates
    to disambiguate restarted/colliding serials under DD-505) that the
    covalent-link check (below) is evaluated against.
    """

    residues: dict[tuple, dict] = {}
    atom_residue_keys: set[tuple] = set()
    atom_serials: set[str] = set()
    het_serial_to_keys: dict[str, set[tuple]] = {}
    atom_atoms_by_serial: dict[str, list[tuple[str, tuple[float, float, float]]]] = {}
    het_atoms_by_serial_key: dict[tuple[str, tuple], list[tuple[str, tuple[float, float, float]]]] = {}
    model_count = 0

    with receptor_path.open("r", encoding="utf-8-sig", errors="ignore") as handle:
        for line in handle:
            record = line[:6].strip()
            if record == PDB_MODEL_RECORD:
                model_count += 1
                continue
            if record not in (PDB_ATOM_RECORD, PDB_HETATM_RECORD) or len(line) < 54:
                continue

            key = _residue_key_from_columns(line)
            if key is None:
                continue

            serial = line[6:11].strip()
            if record == PDB_ATOM_RECORD:
                atom_residue_keys.add(key)
                atom_serials.add(serial)
                rec_atom = _pdb_atom_record(line)
                if rec_atom is not None:
                    atom_atoms_by_serial.setdefault(serial, []).append(rec_atom)
                continue

            het_serial_to_keys.setdefault(serial, set()).add(key)
            rec_atom = _pdb_atom_record(line)
            if rec_atom is not None:
                het_atoms_by_serial_key.setdefault((serial, key), []).append(rec_atom)
            try:
                x, y, z = float(line[PDB_X]), float(line[PDB_Y]), float(line[PDB_Z])
            except ValueError:
                continue
            altloc = line[16]
            entry = residues.setdefault(key, {"coords": [], "altlocs": set(), "heavy": 0})
            entry["coords"].append((x, y, z))
            if not _is_hydrogen_record(line):
                entry["heavy"] += 1
            if altloc != " ":
                entry["altlocs"].add(altloc)

    raw = {
        key: _RawResidue(
            chain=key[0], resname=key[1], resnum=key[2], icode=key[3],
            coords=tuple(v["coords"]), altlocs=frozenset(v["altlocs"]),
            heavy_atom_count=v["heavy"],
        )
        for key, v in residues.items()
    }
    return (
        raw, atom_residue_keys, atom_serials, het_serial_to_keys,
        atom_atoms_by_serial, het_atoms_by_serial_key, (model_count if model_count else 1),
    )


def _find_covalently_linked_keys(
    receptor_path: Path, het_residue_keys: set[tuple], atom_residue_keys: set[tuple],
    atom_serials: set[str], het_serial_to_keys: dict[str, set[tuple]],
    atom_atoms_by_serial: Optional[dict[str, list[tuple[str, tuple[float, float, float]]]]] = None,
    het_atoms_by_serial_key: Optional[dict[tuple[str, tuple], list[tuple[str, tuple[float, float, float]]]]] = None,
) -> set[tuple]:
    """
    Real residue-identity keys covalently connected to a real protein
    ATOM record, via BOTH LINK (name-based) and CONECT (serial-based)
    records -- real depositions use either or both (verified: real
    1ATP/1HVR declare modified-residue backbone links via LINK; a
    CONECT-only declaration is equally possible and checked too).
    When serials collide between ATOM and HETATM blocks (DD-505), CONECT
    links are confirmed by inter-atomic distance rather than serial string alone.
    """

    linked: set[tuple] = set()
    known_serials = atom_serials | set(het_serial_to_keys)
    atom_atoms = atom_atoms_by_serial or {}
    het_atoms = het_atoms_by_serial_key or {}

    def _maybe_add_conect(atom_ser: str, het_ser: str) -> None:
        if atom_ser not in atom_serials or het_ser not in het_serial_to_keys:
            return
        cand_keys = het_serial_to_keys[het_ser]
        unambiguous = (
            atom_ser not in het_serial_to_keys
            and het_ser not in atom_serials
            and len(cand_keys) == 1
        )
        if unambiguous:
            linked.add(next(iter(cand_keys)))
            return
        for hkey in cand_keys:
            if _atoms_within_bond_distance(atom_atoms.get(atom_ser, []), het_atoms.get((het_ser, hkey), [])):
                linked.add(hkey)

    with receptor_path.open("r", encoding="utf-8-sig", errors="ignore") as handle:
        for line in handle:
            record = line[:6].strip()
            if record == PDB_LINK_RECORD and len(line) >= 57:
                key1 = (
                    line[PDB_LINK_CHAIN1].strip(), line[PDB_LINK_RESNAME1].strip(),
                    _safe_int(line[PDB_LINK_RESID1]), line[PDB_LINK_ICODE1].strip(),
                )
                key2 = (
                    line[PDB_LINK_CHAIN2].strip(), line[PDB_LINK_RESNAME2].strip(),
                    _safe_int(line[PDB_LINK_RESID2]), line[PDB_LINK_ICODE2].strip(),
                )
                if key1 in het_residue_keys and key2 in atom_residue_keys:
                    linked.add(key1)
                if key2 in het_residue_keys and key1 in atom_residue_keys:
                    linked.add(key2)
            elif record == PDB_CONECT_RECORD:
                serials = _parse_conect_serials(line, known_serials)
                if len(serials) > 1:
                    src = serials[0]
                    for partner in serials[1:]:
                        _maybe_add_conect(src, partner)
                        _maybe_add_conect(partner, src)

    return linked


def _format_audit(audit: list, canonical) -> list[str]:
    """
    Human-readable exclusion lines. Water is almost always the single
    most numerous reason (a real receptor can carry hundreds) -- summarized
    as one count, never one line per water molecule. Every other reason
    (biolip_list artifact, covalent link, metal, altLoc) is typically few
    and individually informative, so those stay one line each.
    """

    water_count = sum(1 for _, reason in audit if reason == "water")
    lines = [
        f"{canonical(k)}: excluded ({reason})"
        for k, reason in sorted(audit) if reason != "water"
    ]
    if water_count:
        lines.insert(0, f"{water_count} water molecule(s) excluded")
    return lines


def _safe_int(text: str):
    text = text.strip()
    try:
        return int(text)
    except ValueError:
        return None


def identify_receptor_bound_ligand(
    receptor_path: Path, explicit_id: Optional[str] = None, *,
    override_hint: Optional[str] = None,
) -> tuple[ReceptorLigandCandidate, tuple[str, ...]]:
    """
    Automatically identify the receptor's own co-crystallized ligand
    for autobox (DD-054D). `explicit_id` disambiguates when more than
    one candidate survives, and accepts two forms (see
    `_parse_receptor_ligand_selector`):

    `override_hint` (DD-115): the zero-/multiple-survivors error
    messages below end with a "how to fix it" sentence written for
    THIS function's own original, direct caller (`dock`/`run`/`build`'s
    `--autobox-receptor`, whose override is
    `docking.box.autobox_receptor_ligand`) -- correct for that caller,
    but actively WRONG guidance for `detect_ligand_residue`'s three
    OTHER callers (`prepare-complex`/`md run`'s complex mode/
    `validate-docking`'s `--complex` form), whose real override is
    `--ligand-resname` (or the equivalent per-command flag), not
    `autobox_receptor_ligand` at all -- found via a real VAL-004 (1RA2,
    `FOL`, BioLiP-excluded) run through `validate-docking --complex`,
    which printed the wrong fix. `None` (default) preserves the
    original autobox-oriented sentence verbatim, unchanged for every
    pre-existing caller; `detect_ligand_residue` passes a
    `--ligand-resname`-oriented sentence instead.

    * A bare residue name (e.g. `"E20"`) -- matched only against
      candidates that already survived the automatic exclusion policy
      (the same set that would be auto-selected if unambiguous). Zero
      matches is a "not found" error; more than one is an ambiguity
      error naming the fully-qualified choices.
    * A fully-qualified `CHAIN:RESNAME:RESNUM` (e.g. `"A:E20:604"`) --
      matched against the FULL set of HETATM residues (not pre-filtered
      by the biolip_list/water heuristic, since an explicit,
      fully-qualified choice is itself a deliberate override of that
      heuristic). Because that match never consults the exclusion sets,
      this form also keeps working when PLIP is absent, with an
      explicit audit note that PLIP-derived exclusions were not
      assessed; the bare-name form and auto-detection still require
      PLIP.

    Either way, the covalent-link/multi-MODEL/altLoc STRUCTURAL safety
    checks still apply regardless -- extracting a covalently-bound
    residue produces a broken receptor no matter how it was selected.

    Returns `(selected, audit_lines)`. `audit_lines` names every OTHER
    HETATM group considered and why it was excluded -- surfaced even on
    a clean, unambiguous success (not just the "zero/multiple
    candidates" errors): real validation (6LU7, a genuine covalent
    SARS-CoV-2 Mpro inhibitor complex) found a case where the intended
    ligand (PJE) is correctly excluded as covalent, but a second,
    unrelated small molecule (010, not in `biolip_list`) is a
    structurally legitimate, non-covalent survivor and gets silently
    auto-selected with no ambiguity error at all. The exclusion logic
    is working exactly as designed in that case, but a user who only
    sees "auto-selected 010" has no way to know a covalent candidate
    was ALSO present and excluded -- `audit_lines` makes that visible
    every time, so this class of silent-but-technically-correct
    surprise is at least inspectable, not hidden.
    """

    receptor_path = Path(receptor_path)
    #
    # DD-060B: receptor-embedded autobox mode's own real file access --
    # a missing/typo'd receptor previously reached `_scan_receptor`'s
    # raw `open()` and raised an unhandled `FileNotFoundError`, the
    # same bug class fixed for the other box modes
    # (`_compute_receptor_centroid` in run_engine.py,
    # `read_reference_coordinates` in reference_box.py).
    #
    if not receptor_path.exists():
        raise DockingRunnerError(
            f"Receptor not found: '{receptor_path}'.",
            fix_suggestion="Check the path is correct and the file exists.",
        )
    if not receptor_path.is_file():
        raise DockingRunnerError(
            f"Receptor path is not a file: '{receptor_path}'.",
            fix_suggestion="Point this at a receptor FILE, not a directory.",
        )
    if not os.access(receptor_path, os.R_OK):
        raise DockingRunnerError(
            f"Receptor exists but is not readable (permission denied): "
            f"'{receptor_path}'.",
            fix_suggestion=f"Check its read permissions, e.g. `chmod +r '{receptor_path}'`.",
        )

    (
        raw, atom_residue_keys, atom_serials, het_serial_to_keys,
        atom_atoms_by_serial, het_atoms_by_serial_key, model_count,
    ) = _scan_receptor(receptor_path)

    if model_count > 1:
        raise DockingRunnerError(
            f"'{receptor_path}' carries {model_count} MODEL records -- "
            "automatic receptor-embedded ligand detection requires exactly "
            "one structure/pose."
        )

    het_residue_keys = set(raw.keys())
    linked_keys = _find_covalently_linked_keys(
        receptor_path, het_residue_keys, atom_residue_keys, atom_serials,
        het_serial_to_keys, atom_atoms_by_serial, het_atoms_by_serial_key,
    )

    #
    # The explicit selector is parsed BEFORE PLIP's exclusion data is
    # loaded, because the two forms differ in whether they need it: a
    # fully-qualified `CHAIN:RESNAME:RESNUM` matches the receptor's own
    # HETATM records directly -- an explicit choice that overrides the
    # BioLiP/metal-ion heuristic by design -- so it must keep working on
    # a PLIP-less install, with the audit then reporting only the
    # exclusions that need no PLIP data (water/covalent-link/altLoc).
    # The bare-resname form and auto-detection DO need the sets (they
    # define `survivors`), so there a missing PLIP propagates as the
    # actionable `DockingRunnerError` above.
    #
    parsed_selector = (
        _parse_receptor_ligand_selector(explicit_id) if explicit_id is not None else None
    )
    plip_audit_note: Optional[str] = None
    if parsed_selector is not None and not isinstance(parsed_selector, str):
        try:
            biolip_list, metal_ions, unsupported = _biolip_exclusion_sets()
        except _PlipNotInstalledError:
            biolip_list = metal_ions = unsupported = frozenset()
            plip_audit_note = (
                "PLIP unavailable: metal-ion/BioLiP/unsupported-species "
                "exclusions were not assessed"
            )
    else:
        biolip_list, metal_ions, unsupported = _biolip_exclusion_sets()

    audit: list[tuple[tuple, str]] = []
    survivors: list[tuple] = []
    for key, residue in raw.items():
        chain, resname, resnum, icode = key
        if resname.upper() in _WATER_RESNAMES:
            audit.append((key, "water"))
        elif key in linked_keys:
            audit.append((key, "covalently connected to the protein (LINK/CONECT) -- "
                               "not automatically selected in v1"))
        elif resname in metal_ions:
            audit.append((key, "metal ion"))
        elif resname in unsupported:
            audit.append((key, "unsupported single-atom/simple species"))
        elif resname in biolip_list:
            audit.append((key, "common crystallization/cryoprotection artifact (BioLiP list)"))
        elif residue.altlocs:
            audit.append((key, f"alternate location(s) present ({sorted(residue.altlocs)})"))
        else:
            survivors.append(key)

    def _canonical(key: tuple) -> str:
        chain, resname, resnum, icode = key
        return f"{chain}:{resname}:{resnum}" if chain else f"{resname}:{resnum}"

    if explicit_id is not None:
        parsed = parsed_selector
        if isinstance(parsed, str):
            bare_resname = parsed
            matches = [key for key in survivors if key[1] == bare_resname]
            if not matches:
                raise DockingRunnerError(
                    f"'{explicit_id}' does not match any automatically-"
                    f"detected ligand candidate in '{receptor_path}' (after "
                    "applying the usual water/covalent-link/metal-ion/"
                    "BioLiP exclusion rules). If the intended ligand was "
                    "excluded by those rules, specify it fully-qualified "
                    "instead, e.g. 'A:E20:604'."
                )
            if len(matches) > 1:
                lines = "\n".join(f"  {_canonical(k)}" for k in sorted(matches))
                raise DockingRunnerError(
                    f"Multiple receptor ligands named '{bare_resname}' found.\n\n"
                    f"Available choices:\n{lines}\n\n"
                    "Please specify one using CHAIN:RESNAME:RESNUM."
                )
            selected = matches[0]
            # already drawn from `survivors`, so it is by definition not in
            # `linked_keys` -- no separate covalent-link check needed here.
        else:
            want_chain, want_resname, want_resnum = parsed
            matches = [
                key for key in raw
                if key[1] == want_resname and key[2] == want_resnum
                and (want_chain is None or key[0] == want_chain)
            ]
            if not matches:
                raise DockingRunnerError(
                    f"'{explicit_id}' does not match any HETATM residue in "
                    f"'{receptor_path}'."
                )
            if len(matches) > 1:
                raise DockingRunnerError(
                    f"'{explicit_id}' is ambiguous: it matches {sorted(_canonical(k) for k in matches)} "
                    "-- qualify it with an explicit chain."
                )
            selected = matches[0]
            if selected in linked_keys:
                raise DockingRunnerError(
                    f"'{explicit_id}' is covalently connected to the protein "
                    "(LINK/CONECT) -- automatic extraction is not supported for "
                    "a covalently-bound residue, even when explicitly selected, "
                    "since removing it would leave a broken bond on the "
                    "receptor. Use the separate-file autobox_ligand workflow "
                    "instead."
                )
    elif len(survivors) == 0:
        audit_lines = _format_audit(audit, _canonical)
        if audit_lines:
            why = (
                "Every HETATM residue considered was excluded:\n"
                + "\n".join(f"  {line}" for line in audit_lines)
            )
        else:
            why = (
                "The file has no HETATM records at all (no ligand, ion, water "
                "or other heteroatom), so there is nothing to extract."
            )
        raise DockingRunnerError(
            f"No automatic ligand candidate found in '{receptor_path}'. "
            f"{why}\n"
            + (
                override_hint
                if override_hint is not None
                else "Use the separate-file autobox_ligand workflow, or an explicit "
                     "docking.box.autobox_receptor_ligand, instead."
            )
        )
    elif len(survivors) > 1:
        lines = "\n".join(f"  {_canonical(k)} ({raw[k].heavy_atom_count} heavy atoms)" for k in sorted(survivors))
        raise DockingRunnerError(
            f"Multiple possible ligand candidates found in '{receptor_path}' "
            f"-- automatic selection is ambiguous:\n{lines}\n"
            + (
                override_hint
                if override_hint is not None
                else "Specify docking.box.autobox_receptor_ligand explicitly (e.g. "
                     f"'{_canonical(sorted(survivors)[0])}')."
            )
        )
    else:
        selected = survivors[0]

    chain, resname, resnum, icode = selected
    residue = raw[selected]
    _reject_if_nonfinite(list(residue.coords), receptor_path)
    if _connected_components_by_distance(list(residue.coords)) > 1:
        raise DockingRunnerError(
            f"'{_canonical(selected)}' in '{receptor_path}' is geometrically "
            "disconnected (a salt) -- rejected outright for autobox, same "
            "policy as the separate-file workflow (DD-045)."
        )

    audit_lines = tuple(_format_audit([(k, r) for k, r in audit if k != selected], _canonical))
    if plip_audit_note is not None:
        audit_lines = (*audit_lines, plip_audit_note)
    return ReceptorLigandCandidate(
        chain=chain, resname=resname, resnum=resnum, icode=icode,
        heavy_atom_count=residue.heavy_atom_count, canonical_id=_canonical(selected),
    ), audit_lines


def extract_candidate_atoms(path: Path, candidate: ReceptorLigandCandidate) -> list["Atom"]:
    """
    Extracts the real `HETATM` atoms belonging to EXACTLY
    `candidate`'s own `(chain, resname, resnum, icode)` identity --
    the identity `identify_receptor_bound_ligand` already selected,
    never re-derived by a second, independent selection rule.

    DD-108: this is the one piece `identify_receptor_bound_ligand`
    itself doesn't return (only coordinates, via `_RawResidue`, not a
    full `Atom` with name/element/serial) -- needed so
    `generic_parser.py`'s `--engine generic` PDB-pose path can reuse
    the SAME rigorous detection `prepare-complex`/`md run`/
    `validate-docking` already use (DD-107) instead of
    `ComplexLigandParser`'s separate, silently-picks-largest selection
    -- which, critically, must not be consulted again here: if it
    would have picked a DIFFERENT (larger, but covalently-linked or
    otherwise excluded) residue than `identify_receptor_bound_ligand`
    did, re-deriving the selection via `ComplexLigandParser` would
    silently reintroduce the exact bug this fixes.
    """

    from .models import Atom

    atoms: list[Atom] = []

    with Path(path).open("r", encoding="utf-8-sig") as handle:
        for line in handle:

            if line[:6].strip() != PDB_HETATM_RECORD:
                continue

            try:
                chain = line[21].strip()
                resname = line[17:20].strip()
                resnum = int(line[22:26])
                icode = line[26].strip()
            except (IndexError, ValueError):
                continue

            if (chain, resname, resnum, icode) != (
                candidate.chain, candidate.resname, candidate.resnum, candidate.icode,
            ):
                continue

            element = _element_from_pdb_line(line)
            if not element:
                name_field = line[12:16].strip()
                element = "".join(c for c in name_field if c.isalpha())[:1].upper()

            atoms.append(Atom(
                index=int(line[6:11]), name=line[12:16].strip(), element=element,
                residue_name=resname, residue_index=resnum, chain_id=chain,
                x=float(line[30:38]), y=float(line[38:46]), z=float(line[46:54]),
                occupancy=1.00, bfactor=0.00, charge=0.0, altloc=line[16].strip(),
                insertion_code=icode, record_type=PDB_HETATM_RECORD,
            ))

    return atoms


def extract_and_clean_receptor(
    receptor_path: Path, candidate: ReceptorLigandCandidate,
) -> tuple[list[tuple[float, float, float]], str]:
    """
    Returns `(ligand_coordinates, cleaned_receptor_text)`. The cleaned
    text is the original receptor with ONLY the selected ligand's
    HETATM/CONECT lines removed -- a pure line filter, never a
    re-parse/rewrite via RDKit/OpenBabel, so every other line (protein,
    waters, ions, other cofactors, CRYST1, TER, ...) is preserved
    byte-for-byte. The ORIGINAL file is only read, never opened for
    writing.
    """

    receptor_path = Path(receptor_path)
    target_key = (candidate.chain, candidate.resname, candidate.resnum, candidate.icode)

    ligand_serials: set[str] = set()
    non_ligand_serials: set[str] = set()
    first_ligand_line_idx: Optional[int] = None
    last_non_ligand_atom_line_idx = -1
    ligand_atoms_by_serial: dict[str, list[tuple[str, tuple[float, float, float]]]] = {}
    non_ligand_atoms_by_serial: dict[str, list[tuple[str, tuple[float, float, float]]]] = {}
    coords: list[tuple[float, float, float]] = []
    lines = receptor_path.read_text(encoding="utf-8-sig", errors="ignore").splitlines(keepends=True)

    for idx, line in enumerate(lines):
        record = line[:6].strip()
        if record not in (PDB_ATOM_RECORD, PDB_HETATM_RECORD) or len(line) < 54:
            continue
        serial = line[6:11].strip()
        rec_atom = _pdb_atom_record(line)
        key = _residue_key_from_columns(line)
        if record == PDB_HETATM_RECORD and key == target_key:
            if first_ligand_line_idx is None:
                first_ligand_line_idx = idx
            ligand_serials.add(serial)
            if rec_atom is not None:
                ligand_atoms_by_serial.setdefault(serial, []).append(rec_atom)
            coords.append((float(line[PDB_X]), float(line[PDB_Y]), float(line[PDB_Z])))
        else:
            last_non_ligand_atom_line_idx = idx
            non_ligand_serials.add(serial)
            if rec_atom is not None:
                non_ligand_atoms_by_serial.setdefault(serial, []).append(rec_atom)

    known_serials = ligand_serials | non_ligand_serials

    def _drop_ambiguous_conect(idx: int, src: str, partners: list[str]) -> bool:
        if first_ligand_line_idx is not None and idx < first_ligand_line_idx:
            return False
        all_in_lig = bool(partners) and all(p in ligand_serials for p in partners)
        if not all_in_lig:
            return False
        lig_bonded = all(
            _atoms_within_bond_distance(
                ligand_atoms_by_serial.get(src, ()),
                ligand_atoms_by_serial.get(p, ()),
                factor=1.35,
            )
            for p in partners
        )
        if not lig_bonded:
            return False
        non_lig_bonded = all(
            p in non_ligand_serials
            and _atoms_within_bond_distance(
                non_ligand_atoms_by_serial.get(src, ()),
                non_ligand_atoms_by_serial.get(p, ()),
                factor=1.35,
            )
            for p in partners
        )
        return idx > last_non_ligand_atom_line_idx or not non_lig_bonded

    def _strip_unambiguous_ligand_partners(src: str, partners: list[str], original_line: str) -> Optional[str]:
        unambiguous_drop = {p for p in partners if p in ligand_serials and p not in non_ligand_serials}
        if not unambiguous_drop:
            return original_line
        kept = [p for p in partners if p not in unambiguous_drop]
        if not kept:
            return None
        eol = "\r\n" if original_line.endswith("\r\n") else ("\n" if original_line.endswith("\n") else "")
        return "CONECT" + "".join(f"{tok:>5}" for tok in (src, *kept)) + eol

    cleaned_lines = []
    for idx, line in enumerate(lines):
        record = line[:6].strip()
        if record == PDB_HETATM_RECORD:
            key = _residue_key_from_columns(line)
            if key == target_key:
                continue
        if record == PDB_CONECT_RECORD:
            serials = _parse_conect_serials(line, known_serials)
            if serials:
                src, partners = serials[0], serials[1:]
                if src in ligand_serials and src not in non_ligand_serials:
                    continue
                if src in ligand_serials and src in non_ligand_serials:
                    if _drop_ambiguous_conect(idx, src, partners):
                        continue
                    filtered = _strip_unambiguous_ligand_partners(src, partners, line)
                    if filtered is None:
                        continue
                    cleaned_lines.append(filtered)
                    continue
                else:
                    filtered = _strip_unambiguous_ligand_partners(src, partners, line)
                    if filtered is None:
                        continue
                    cleaned_lines.append(filtered)
                    continue
        cleaned_lines.append(line)

    return coords, "".join(cleaned_lines)


# ---------------------------------------------------------------------------
# DD-212: admissibility, independent of how the ligand was selected
# ---------------------------------------------------------------------------
#
# `identify_receptor_bound_ligand` above answers two different questions
# in one pass: WHICH residue is the ligand, and IS that residue
# admissible. Fusing them was fine while it had one caller, and became a
# defect once `ligand_chemistry_restoration.resolve_ligand_resname`
# started short-circuiting the whole function whenever the user named a
# residue explicitly. The MD path then reached none of DD-054D's
# exclusions -- and those are the only docking-path refusals it inherits
# at all.
#
# The short-circuit itself is load-bearing and must stay. A CHARMM-GUI
# complex writes its ligand as plain `ATOM` records, which the HETATM-
# based candidate scan above cannot see by construction; routing an
# explicit resname back through that scan would break CHARMM-GUI complex
# input outright.
#
# So this function separates the two questions rather than re-fusing
# them. It takes a residue that has ALREADY been selected, by any means,
# and asks only whether it is admissible -- reading records directly and
# never consulting the HETATM candidate set. The rules are DD-054D's
# own, applied to the selection instead of used to make it.
#
# What it deliberately does NOT re-check: the BioLiP crystallization-
# artifact list and the metal-ion/unsupported-species lists. Those
# answer "is this the ligand you meant?", which an explicit selector has
# already answered -- and DD-110 exists precisely because VAL-004's
# folate is BioLiP-excluded and is nonetheless the deliberate ligand.
# Re-applying them here would re-break the case that override was added
# for. Covalent linkage, multi-MODEL and altLoc are different in kind:
# they say the system cannot be built correctly, not that the user
# picked the wrong residue.


class LigandAdmissibilityError(DockingRunnerError):
    """The selected ligand residue cannot be extracted into a simulable system."""


# DD-432 addendum: the protein side of the covalent-distance check. The 20 standard
# names missed a warhead on a disulfide-named cysteine (CYX), a renamed histidine
# (HID/HIE/HIP, HSD/HSE/HSP) or another protonation variant, and on the modified
# residues DD-433 keeps in the chain; chain-linked HETATM residues are added per file.
# Nucleic-acid residues are polymer too (fourth review of #449: a ligand bonded to a
# DG N7 was accepted); the same names `docking_runner._POLYMER_RESIDUES` uses.
_PROTEIN_RESIDUE_NAMES = frozenset(STANDARD_RESIDUES) | frozenset({
    "HID", "HIE", "HIP", "HSD", "HSE", "HSP", "CYX", "CYM", "ASH", "GLH", "LYN",
    "MSE", "SEC", "PYL",
    "DA", "DC", "DG", "DT", "A", "C", "G", "U",
})


def assert_selected_ligand_admissible(
    structure_path: Path, ligand_selector: str,
) -> None:
    """
    DD-212: apply DD-054D's structural exclusions to an ALREADY-SELECTED
    ligand residue, however it was selected.

    Raises `LigandAdmissibilityError` when the selection cannot yield a
    correct system: a multi-`MODEL` structure, a ligand carrying
    alternate locations, or a ligand covalently/coordinately bonded to
    the protein. Returns `None` otherwise.

    Record-type agnostic on purpose. The ligand is matched with
    `ligand_selector_matches` -- the same predicate every other
    selection site uses -- and the protein is identified by residue
    NAME (`_PROTEIN_RESIDUE_NAMES`) or by being bonded into the chain
    (DD-433's `chain_linked_hetatm_residues`), not by `ATOM` versus `HETATM`. A
    CHARMM-GUI ligand is an `ATOM` record and a modified residue can be
    a `HETATM`; keying on the record type would get both wrong.
    """

    from .ligand_chemistry_restoration import ligand_selector_matches
    from .md_receptor_extraction import chain_linked_hetatm_residues

    model_count = 0
    ligand_keys: set[tuple] = set()
    ligand_serials: set[str] = set()
    non_ligand_serials: set[str] = set()
    ligand_altlocs: set[str] = set()
    protein_keys: set[tuple] = set()
    protein_serials: set[str] = set()
    non_protein_serials: set[str] = set()
    ligand_atoms: list[tuple[str, str, tuple[float, float, float]]] = []
    ligand_atoms_by_serial: dict[str, list[tuple[str, tuple[float, float, float]]]] = {}
    protein_atoms_by_serial: dict[str, list[tuple[str, tuple[float, float, float]]]] = {}
    protein_residues: dict[tuple, dict] = {}

    with structure_path.open("r", encoding="utf-8-sig", errors="ignore") as handle:
        lines = handle.readlines()
    # DD-432 addendum: protein is the polymer -- a listed residue name, or any
    # residue peptide-bonded into a chain whatever its record type (a modified
    # residue DD-433 keeps, an ATOM-record ACE/NME/NH2 cap, NLE, ...). Not "every
    # ATOM record": CHARMM-GUI writes cofactors, glycans, lipids and ions as ATOM
    # too, and a heme's iron coordinating an azole is DD-201's question, not a
    # covalent bond to the protein.
    in_chain = chain_linked_hetatm_residues(lines, include_atom_records=True)

    for line in lines:
        record = line[:6].strip()
        if record == PDB_MODEL_RECORD:
            model_count += 1
            continue
        if record not in (PDB_ATOM_RECORD, PDB_HETATM_RECORD) or len(line) < 54:
            continue
        key = _residue_key_from_columns(line)
        if key is None:
            continue
        serial = line[6:11].strip()
        rec_atom = _pdb_atom_record(line)
        is_protein = (
            line[17:20].strip().upper() in _PROTEIN_RESIDUE_NAMES
            or (line[21].strip(), line[17:20].strip(), line[22:27].strip()) in in_chain
        )
        if ligand_selector_matches(line, ligand_selector):
            ligand_keys.add(key)
            ligand_serials.add(serial)
            non_protein_serials.add(serial)
            if line[16] != " ":
                ligand_altlocs.add(line[16])
            _collect_heavy_atom(line, ligand_atoms)
            if rec_atom is not None:
                ligand_atoms_by_serial.setdefault(serial, []).append(rec_atom)
        elif is_protein:
            non_ligand_serials.add(serial)
            protein_keys.add(key)
            protein_serials.add(serial)
            if rec_atom is not None:
                protein_atoms_by_serial.setdefault(serial, []).append(rec_atom)
            residue = protein_residues.setdefault(key, {"codes": [], "atoms": []})
            if line[16] != " " and line[16] not in residue["codes"]:
                residue["codes"].append(line[16])
            atoms: list = []
            _collect_heavy_atom(line, atoms)
            residue["atoms"].extend((line[16], atom) for atom in atoms)
        else:
            non_ligand_serials.add(serial)
            non_protein_serials.add(serial)

    # DD-432 addendum: the builders do not keep the same conformer. Measured:
    # `gmx pdb2gmx` keeps altloc "A" wherever it is listed, else the first code;
    # OpenMM's PDBFile keeps the first code listed. So, per residue, every
    # conformer one of them may keep is compared (blank, "A", the first code), and
    # only a conformer neither keeps is left out. Comparing every altloc refused a
    # ligand overlapping only the conformer it displaces; one file-wide choice
    # dropped a residue whose only codes were B/C.
    protein_atoms: list = []
    for residue in protein_residues.values():
        kept = {" ", "A", residue["codes"][0]} if residue["codes"] else {" "}
        protein_atoms.extend(atom for code, atom in residue["atoms"] if code in kept)

    if not ligand_keys:
        # Not this function's error to raise -- the caller's own
        # "ligand not found" message is clearer and already exists.
        return

    if model_count > 1:
        raise LigandAdmissibilityError(
            f"'{structure_path}' carries {model_count} MODEL records -- "
            f"building an MD system from '{ligand_selector}' requires exactly "
            "one structure/pose.",
            fix_suggestion="Split the file and pass the single model you intend to simulate.",
        )

    if ligand_altlocs:
        raise LigandAdmissibilityError(
            f"'{ligand_selector}' has alternate location(s) "
            f"{sorted(ligand_altlocs)} -- which conformer to simulate is a "
            "scientific choice, and picking one silently would hide it.",
            fix_suggestion="Keep a single altLoc for this residue before running MD.",
        )

    linked = _find_links_between(
        structure_path, ligand_keys, ligand_serials, protein_keys, protein_serials,
        non_ligand_serials=non_ligand_serials,
        non_protein_serials=non_protein_serials,
        ligand_atoms_by_serial=ligand_atoms_by_serial,
        protein_atoms_by_serial=protein_atoms_by_serial,
    )
    if linked:
        raise LigandAdmissibilityError(
            f"'{ligand_selector}' is covalently connected to the protein "
            f"(LINK/CONECT to {sorted(linked)}) -- extracting it would leave a "
            "broken bond on the receptor, and it would be parameterized as a "
            "free molecule it is not. Dock2MD does not build covalent-complex "
            "systems.",
            fix_suggestion=(
                "Simulate the covalent adduct with a force field that models it, "
                "or supply a non-covalent pose as a separate ligand file."
            ),
        )

    # DD-432: a docking tool or a modeller usually writes no LINK record, so the
    # bond is stated only by distance. Same refusal, same remedy.
    contact = _closest_covalent_contact(ligand_atoms, protein_atoms)
    if contact is not None:
        ligand_label, protein_label, distance, bond_length = contact
        raise LigandAdmissibilityError(
            f"'{ligand_selector}' atom {ligand_label} is {distance:.2f} A from protein atom "
            f"{protein_label}, a covalent-bond distance (a single bond between them is about "
            f"{bond_length:.2f} A), although no LINK/CONECT record declares it. Either the ligand "
            "is covalently bound, and extracting it would leave a broken bond on the receptor "
            "and parameterize it as a free molecule it is not, or the pose overlaps the protein. "
            "Dock2MD does not build covalent-complex systems.",
            fix_suggestion=(
                "If the ligand is covalent, simulate the adduct with a force field that models "
                "it. If it is not, the pose is clashing: re-dock or re-model it before MD."
            ),
        )


# DD-432: a heavy-atom pair closer than this factor times the sum of covalent radii
# is a bond. Measured 2026-10-23 on 627 ligand residues in 562 real complexes (corpus
# inputs, UOX, Dock2MD docked complexes): every pair at or under 1.15 was a genuine
# covalent attachment (glycan C1-ND2 at 1.01, a succinyl cap at 0.90); the closest
# non-covalent contact was a docking clash at 1.46.
_COVALENT_CONTACT_FACTOR = 1.15


def _collect_heavy_atom(line: str, atoms: list) -> None:
    element = line[76:78].strip() if len(line) >= 78 else ""
    if not element:
        element = "".join(ch for ch in line[12:16] if ch.isalpha())[:1]
    element = element.capitalize()
    if element in ("", "H", "D"):
        return
    try:
        xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
    except ValueError:
        return
    label = f"{line[17:20].strip()} {line[21].strip() or '-'} {line[22:27].strip()} {line[12:16].strip()}"
    atoms.append((element, label, xyz))


def _closest_covalent_contact(
    ligand_atoms: list, protein_atoms: list,
) -> Optional[tuple[str, str, float, float]]:
    """The ligand-protein heavy-atom pair at covalent-bond distance, closest first; None if none."""

    from rdkit import Chem

    table = Chem.GetPeriodicTable()

    def radius(element: str) -> Optional[float]:
        try:
            return table.GetRcovalent(element)
        except Exception:  # noqa: BLE001 -- an unknown symbol is skipped, never a crash
            return None

    best = None
    for l_element, l_label, l_xyz in ligand_atoms:
        l_radius = radius(l_element)
        if l_radius is None:
            continue
        for p_element, p_label, p_xyz in protein_atoms:
            if max(abs(a - b) for a, b in zip(l_xyz, p_xyz)) > 3.0:
                continue
            p_radius = radius(p_element)
            if p_radius is None:
                continue
            bond_length = l_radius + p_radius
            distance = math.dist(l_xyz, p_xyz)
            if distance <= _COVALENT_CONTACT_FACTOR * bond_length and (
                best is None or distance / bond_length < best[2] / best[3]
            ):
                best = (l_label, p_label, distance, bond_length)
    return best


def _find_links_between(
    structure_path: Path, ligand_keys: set[tuple], ligand_serials: set[str],
    protein_keys: set[tuple], protein_serials: set[str],
    *,
    non_ligand_serials: Optional[set[str]] = None,
    non_protein_serials: Optional[set[str]] = None,
    ligand_atoms_by_serial: Optional[dict[str, list[tuple[str, tuple[float, float, float]]]]] = None,
    protein_atoms_by_serial: Optional[dict[str, list[tuple[str, tuple[float, float, float]]]]] = None,
) -> set[str]:
    """
    DD-212: the LINK/CONECT scan of `_find_covalently_linked_keys`,
    generalized to two arbitrary residue sets rather than a fixed
    HETATM-versus-ATOM split -- that split is exactly what made the
    original unable to see a covalent bond on an `ATOM`-record ligand.
    When serials collide between ligand and non-ligand records (DD-505),
    CONECT pairs are disambiguated by inter-atomic bond distance.

    Returns canonical labels of the protein residues the ligand is bonded
    to, empty when there are none.
    """

    linked: set[str] = set()
    non_lig = non_ligand_serials or set()
    non_prot = non_protein_serials or set()
    lig_atoms = ligand_atoms_by_serial or {}
    prot_atoms = protein_atoms_by_serial or {}
    known_serials = ligand_serials | protein_serials | non_lig | non_prot

    def _label(key: tuple) -> str:
        chain, resname, resnum, _icode = key
        return f"{chain}:{resname}:{resnum}" if chain else f"{resname}:{resnum}"

    def _is_covalent_conect(lig_ser: str, prot_ser: str) -> bool:
        if lig_ser not in ligand_serials or prot_ser not in protein_serials:
            return False
        unambiguous = lig_ser not in non_lig and prot_ser not in non_prot
        if unambiguous:
            return True
        return _atoms_within_bond_distance(lig_atoms.get(lig_ser, ()), prot_atoms.get(prot_ser, ()))

    with structure_path.open("r", encoding="utf-8-sig", errors="ignore") as handle:
        for line in handle:
            record = line[:6].strip()
            if record == PDB_LINK_RECORD and len(line) >= 57:
                key1 = (
                    line[PDB_LINK_CHAIN1].strip(), line[PDB_LINK_RESNAME1].strip(),
                    _safe_int(line[PDB_LINK_RESID1]), line[PDB_LINK_ICODE1].strip(),
                )
                key2 = (
                    line[PDB_LINK_CHAIN2].strip(), line[PDB_LINK_RESNAME2].strip(),
                    _safe_int(line[PDB_LINK_RESID2]), line[PDB_LINK_ICODE2].strip(),
                )
                if key1 in ligand_keys and key2 in protein_keys:
                    linked.add(_label(key2))
                if key2 in ligand_keys and key1 in protein_keys:
                    linked.add(_label(key1))
            elif record == PDB_CONECT_RECORD:
                serials = _parse_conect_serials(line, known_serials)
                if len(serials) > 1:
                    src = serials[0]
                    for partner in serials[1:]:
                        if _is_covalent_conect(src, partner) or _is_covalent_conect(partner, src):
                            linked.add("a protein atom (CONECT)")

    return linked
