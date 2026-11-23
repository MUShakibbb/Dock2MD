"""
md_receptor_extraction.py

DD-075: derive a clean, protein-only receptor PDB from a Dock2MD-
reconstructed complex.pdb (receptor + docked ligand pose, one file) --
the real, small extraction step behind the "complex-only" MD input
mode (`md_workflow_config.py`'s new top-level `complex` key).

Deliberately NOT `receptor_ligand_extraction.py` (confirmed, by direct
inspection during DD-075's own design review, and independently agreed
by the project owner, to serve a genuinely different purpose): that
module PRESERVES waters/ions/cofactors, removing only ONE specific
co-crystallized ligand, for docking-box detection (DD-054D). This
module strips crystallographic waters and cofactors, matching
`PreparationEngine`'s own existing, real contract for a standalone
`receptor_path` ("a clean, protein-only PDB... no crystallographic
waters/heteroatoms/co-crystallized ligand" -- `preparation_engine.py`).

DD-111 update: real monatomic metal ions (the `METALS` set, matching
GROMACS's own bundled amber14sb.ff `[ ZN ]`-style single-atom ion
residue entries) are now KEPT, not stripped, when the detected ligand
isn't one of them.

DD-202 correction: this paragraph previously enumerated fourteen names
and asserted the set matched the force field "exactly". It did not.
`FE2` and `CU1` were named here and were absent from `constants.METALS`,
so a deposit writing its iron as `FE2` had it silently stripped -- the
exact defect DD-111 exists to prevent, left live by a docstring that
described the intended set rather than the real one. The set is now
versioned (`METALS_COVERAGE_VERSION`) and re-derived from the force
field by `tests/unit/test_dd202_metal_coverage.py`, so it is checked
against ground truth instead of against this comment. Names are no
longer listed here: an enumeration in prose is what drifted. Found via VAL-005 (1CIL, human
carbonic anhydrase II): the previous unconditional strip silently
removed a catalytic Zn2+ that directly coordinates the binding site,
which `gmx pdb2gmx` turns out to already support natively as a
first-class, zero-bond, nonbonded ion residue -- confirmed empirically
(`gmx pdb2gmx -f <receptor+ZN> -ff amber14sb -water tip3p` succeeds
with no extra plumbing, `Total charge 2.000 e` from the ion alone).
This is the simplest scientifically defensible model (a classical
nonbonded point-charge ion, the same one countless published
zinc-metalloenzyme MD studies use as their first cut) -- not a bonded
or cationic-dummy-atom coordination model, which remain open,
unimplemented refinements if a real run shows the ion drifting out of
its coordination geometry. Waters and non-metal cofactors are still
stripped exactly as before -- this widening applies to metal ions
only.

A pure line filter, never a re-parse/rewrite via RDKit/OpenBabel --
every `ATOM`/`TER`/other structural record is preserved byte-for-byte,
mirroring `extract_and_clean_receptor`'s own precedent
(`receptor_ligand_extraction.py`).

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import logging
import math
from pathlib import Path
from typing import Optional

from .constants import (
    COFACTORS, METALS, PDB_ATOM_RECORD, PDB_CONECT_RECORD, PDB_HETATM_RECORD,
    WATER_RESIDUES,
)
from .exceptions import Dock2MDError, UnsupportedHeteroatomError
# One owner for the ligand-selector grammar (DD-132). Acyclic:
# `ligand_chemistry_restoration` imports only `constants` and
# `exceptions`, never this module.
from .ligand_chemistry_restoration import ligand_selector_matches

logger = logging.getLogger(__name__)


class ReceptorExtractionError(Dock2MDError):
    """The complex-only input mode's receptor derivation failed -- never a raw exception reaching the caller."""


# Elemental symbols (PDB columns 77-78) of metals real structures
# sometimes carry as a single-atom HETATM ion. Used only to WARN a user
# that an ion was NOT preserved -- never to silently keep or silently
# drop it. Deliberately not exhaustive across the whole periodic table.
#
# DD-202: read this as "a metal element that may turn up under a residue
# NAME `METALS` does not recognise", NOT as "a metal Dock2MD cannot
# model". Since DD-202 widened `METALS` from 12 names to the force
# field's full single-atom metal set, many elements listed below now
# have a recognised residue name (`V`, `SR`, `PT`, `AG`, `PB`, the
# lanthanides). That overlap is intentional and harmless: `scan_metal_
# ions` tests `resname in METALS` FIRST and only falls through to this
# set on the else branch, so a recognised residue is preserved and a
# `V`-element ion deposited under some other residue name still gets its
# warning. The overlap is the point -- this set is the net under the
# name-based one.
#
# Still open (DD-202 section 5, option 3): this warns rather than
# refuses, and it is still hand-maintained, so an unmodellable metal
# whose element is ALSO missing here leaves silently. Widening the
# refusal is a behavioural change to a scientific gate and is
# deliberately not made here.
_UNSUPPORTED_METAL_ELEMENTS = frozenset({
    "LI", "AL", "SC", "TI", "V", "CR", "GA", "RB", "SR", "Y", "ZR", "NB",
    "MO", "TC", "RU", "RH", "PD", "AG", "IN", "SN", "CS", "BA", "LA", "CE",
    "PR", "ND", "PM", "SM", "EU", "GD", "TB", "DY", "HO", "ER", "TM", "YB",
    "LU", "HF", "TA", "W", "RE", "OS", "IR", "PT", "AU", "TL", "PB", "BI",
})

# DD-477: CHARMM's own three-letter names for a metal ion, read from the `ions.itp` of the CHARMM36
# port that Dock2MD ships a route for (`SOD` sodium, `POT` potassium, `CAL` calcium, `CES` caesium,
# `LIT` lithium, `RUB` rubidium, `BAR` barium, `ZN2` zinc, `CD2` cadmium). Used only when the element
# column is blank, so a structure that writes the element is unaffected. Four-character CHARMM names
# (`CU1P`, `FE2P`) are not here: this scanner reads residue names from columns 18-20 (DD-472's limit).
# `CLA` (chloride) is not a metal and `MG` is already a recognised residue name.
_CHARMM_ION_ELEMENTS = {
    "SOD": "NA", "POT": "K", "CAL": "CA", "CES": "CS", "LIT": "LI", "RUB": "RB",
    "BAR": "BA", "ZN2": "ZN", "CD2": "CD",
}

# Cutoffs for the informational proximity scan below -- not a physical
# bond-detection algorithm, just a real, useful heuristic: a genuine
# coordinating residue's donor atom is essentially always well inside
# 3.0 A of a real metal-ligand bond; 5.0 A is a generous margin beyond
# any real coordination bond, used only to flag a metal that looks
# isolated (a possible crystallization artifact worth a user's
# attention, not a claim that it definitely is one).
_COORDINATION_CUTOFF_A = 3.0
_ISOLATION_CUTOFF_A = 5.0


def _atom_coords(line: str) -> Optional[tuple[float, float, float]]:
    try:
        return (float(line[30:38]), float(line[38:46]), float(line[46:54]))
    except (ValueError, IndexError):
        return None


def _distance(a: tuple[float, float, float], b: tuple[float, float, float]) -> float:
    return math.sqrt(sum((a[i] - b[i]) ** 2 for i in range(3)))


def scan_metal_ions(lines: list[str]) -> tuple[list[dict], list[dict]]:
    """
    DD-111: a real, informational-only scan over `lines` (the same
    lines `filter_out_ligand_lines` receives) -- never mutates or
    filters anything itself. Groups every `HETATM` line by (chain,
    resname, resnum); a real metal ion is always deposited as a single
    atom, so any residue with more than one atom is never considered a
    candidate either way (avoids misclassifying part of a genuine
    multi-atom ligand/cofactor that happens to share a resname).

    Returns `(preserved, unsupported)`:
    - `preserved`: single-atom residues whose name is in `METALS` --
      exactly what `filter_out_ligand_lines` keeps. Each entry also
      carries `nearby_residues` (real protein `ATOM` residues within
      `_COORDINATION_CUTOFF_A` of the ion -- a purely informational,
      putative-coordination-partner list, not a claim of a real bond)
      and `isolated` (True if nothing protein-side falls within
      `_ISOLATION_CUTOFF_A` -- worth a user's attention as a possible
      crystallization artifact, not strong enough evidence to act on
      automatically).
    - `unsupported`: single-atom residues whose PDB element field names
      a metal NOT in `METALS` -- Dock2MD does not preserve these; a
      real user-facing warning, not silent removal.
    """

    residues: dict[tuple[str, str, str], list[str]] = {}
    protein_atoms: list[tuple[str, tuple[float, float, float]]] = []
    for line in lines:
        record = line[:6].strip()
        if record == PDB_HETATM_RECORD:
            key = (line[21].strip(), line[17:20].strip(), line[22:26].strip())
            residues.setdefault(key, []).append(line)
        elif record == PDB_ATOM_RECORD:
            coords = _atom_coords(line)
            if coords is not None:
                residue_label = f"{line[17:20].strip()}{line[22:26].strip()}"
                protein_atoms.append((residue_label, coords))

    preserved: list[dict] = []
    unsupported: list[dict] = []
    for (chain, resname, resnum), atom_lines in residues.items():
        # DD-502: a monatomic ion is a residue with ONE unique atom name,
        # not necessarily one PDB line (altLoc conformers carry 2+ lines for
        # the same atom name; matching gate_heteroatoms below).
        unique_atom_names = {l[12:16].strip() for l in atom_lines}
        if len(unique_atom_names) != 1:
            continue
        # Prefer the primary conformer (blank or 'A' altLoc) for representative metadata.
        line = next(
            (l for l in atom_lines if (l[16:17].strip() if len(l) > 16 else "") in ("", "A")),
            atom_lines[0],
        )
        all_coords = [c for c in (_atom_coords(l) for l in atom_lines) if c is not None]
        element = ""
        for cand_line in atom_lines:
            cand_el = cand_line[76:78].strip().upper() if len(cand_line) >= 78 else ""
            if cand_el:
                element = cand_el
                break
        entry = {"residue": resname, "chain": chain.strip(), "resnum": resnum}
        if not element and line[12:16].strip().upper() == resname.upper() and (
            resname.upper() in _UNSUPPORTED_METAL_ELEMENTS or resname.upper() in METALS
        ):
            # DD-472: a blank element column. For a single-atom residue whose atom name
            # equals its residue name and is a metal symbol (`MO` / `MO`), the symbol is
            # the element. Anything less certain stays blank: an atom named `CA` in a
            # residue called `UNK` may be a C-alpha.
            element = resname.upper()
            entry["element_inferred"] = True
        elif not element:
            # DD-477: a CHARMM ion residue name (`SOD`, `CAL`, `ZN2`) with a blank element
            # column. The name is the force field's own name for that ion, so it is as
            # certain as `MO`; the atom must still be named like the residue or like the
            # element (CHARMM writes the atom of `ZN2` as `ZN`).
            charmm_element = _CHARMM_ION_ELEMENTS.get(resname.upper())
            atom_name = line[12:16].strip().upper()
            if charmm_element is not None and atom_name in (resname.upper(), charmm_element):
                element = charmm_element
                entry["element_inferred"] = True
                entry["element_from_name"] = resname
        if resname in METALS:
            nearby: set[str] = set()
            isolated = True
            if all_coords:
                for residue_label, atom_coords in protein_atoms:
                    distance = min(_distance(mc, atom_coords) for mc in all_coords)
                    if distance <= _ISOLATION_CUTOFF_A:
                        isolated = False
                    if distance <= _COORDINATION_CUTOFF_A:
                        nearby.add(residue_label)
            entry["nearby_residues"] = sorted(nearby)
            entry["isolated"] = isolated
            preserved.append(entry)
        elif element in _UNSUPPORTED_METAL_ELEMENTS or element in METALS:
            # DD-472: an element Dock2MD does keep (ZN, CA, ...) under a residue name the
            # filter does not recognise (`ZN2`, `CAL`) is dropped like any other
            # unrecognised residue, so it belongs here too: the gate refuses it by
            # default and tells the user to rename the residue.
            entry["element"] = element
            unsupported.append(entry)
    return preserved, unsupported


def _report_metal_scan(preserved: list[dict], unsupported: list[dict]) -> None:
    for metal in preserved:
        label = f"{metal['residue']} {metal['chain']}:{metal['resnum']}"
        if metal["isolated"]:
            logger.warning(
                "%s has no protein residues within %.1f A -- may be a crystallization artifact.",
                label, _ISOLATION_CUTOFF_A,
            )
        elif metal["nearby_residues"]:
            logger.info(
                "Preserving metal ion %s (force-field-supported) -- putative coordinating residues: %s.",
                label, ", ".join(metal["nearby_residues"]),
            )
        else:
            logger.info("Preserving metal ion %s (force-field-supported).", label)
    if preserved:
        logger.info("Keeping %d force-field-supported metal ion(s).", len(preserved))
    for metal in unsupported:
        if metal.get("element_from_name"):
            logger.warning(
                "Metal residue %s %s:%s has no element column; its CHARMM ion name means element %s, "
                "which Dock2MD supports under that element's standard residue name only, so the ion "
                "is dropped. Rename the residue to %s to keep it; the resulting system may not "
                "represent the original metalloprotein.",
                metal["residue"], metal["chain"], metal["resnum"], metal["element"], metal["element"],
            )
            continue
        if metal["element"] in METALS:
            logger.warning(
                "Metal residue %s %s:%s has element %s, which Dock2MD supports, but the residue name "
                "is not one it recognises -- the ion is dropped. Rename the residue to %s to keep it; "
                "the resulting system may not represent the original metalloprotein.",
                metal["residue"], metal["chain"], metal["resnum"], metal["element"], metal["element"],
            )
            continue
        logger.warning(
            "Unsupported metal residue %s %s:%s (element %s) -- not currently preserved by Dock2MD; "
            "the resulting system may not represent the original metalloprotein.",
            metal["residue"], metal["chain"], metal["resnum"], metal["element"],
        )


# ---------------------------------------------------------------------------
# DD-210: the non-metal half of the same scan
# ---------------------------------------------------------------------------
#
# DD-111 gave metals a real, reported triage: every ion this filter
# keeps or drops is named through `_report_metal_scan`. Everything else
# a structure carries as `HETATM` -- crystallographic waters, but also
# heme, NAD, FAD, ATP and every other cofactor -- was removed by the
# blanket rule below with no log line, no count, and no entry in any
# report. A cofactor-dependent enzyme silently became an apo-like
# system that ran to completion and looked valid.
#
# That is the same defect class DD-111 (and later DD-201) exists to
# close, in the same function, and it stayed open because the metal
# branch acquired a reporter and the non-metal branch never did. These
# two functions are that missing half: a pure scan and a reporter,
# deliberately shaped exactly like `scan_metal_ions`/
# `_report_metal_scan` rather than as a new mechanism.
#
# Scope note. This records and reports; it does not refuse. Whether a
# stripped cofactor should REFUSE rather than log is a scientific scope
# decision (does the calculation depend on the cofactor?) that DD-210
# deliberately leaves open -- see the ledger entry. Silence, however, is
# not a defensible default under any answer to that question, and is
# what this closes.


def chain_linked_hetatm_residues(
    lines: list[str], *, include_atom_records: bool = False,
) -> set[tuple[str, str, str]]:
    """
    DD-433: `HETATM` residues that are part of a polymer chain -- a modified residue
    deposited as `HETATM` (selenomethionine `MSE`, phosphoresidues `TPO`/`SEP`/`PTR`),
    or a cap such as `ACE`/`NME`. Keyed `(chain, resname, resnum)` with the insertion
    code in `resnum`, the way `filter_out_ligand_lines` reads them.

    The test is the peptide bond itself, as DD-311's gap check reads it: a backbone `C`
    of one residue within `PEPTIDE_BOND_MAX_NM` of the backbone `N` of the next residue
    of the same chain, in file order, with no `TER`/`ENDMDL` between them. A residue
    bonded on either side is linked. Residue numbering is not used, so a numbering jump
    or an insertion code does not matter, and a ligand that merely carries atoms named
    `N` and `C` is not linked unless one of them is bonded to the chain.

    `include_atom_records=True` (DD-432's covalent-distance check) returns every
    peptide-linked residue whatever its record type, so an `ATOM`-record cap or an
    unlisted residue name counts as polymer while an `ATOM`-record cofactor does not.
    """

    from .receptor_gaps import PEPTIDE_BOND_MAX_NM

    max_bond_a = PEPTIDE_BOND_MAX_NM * 10.0
    linked: set[tuple[str, str, str]] = set()
    previous = None  # (key, is_hetatm, chain, C xyz) of the last residue in the segment
    current = None   # [key, is_hetatm, chain, C xyz, N xyz]

    def close() -> None:
        nonlocal previous, current
        if current is None:
            return
        key, is_hetatm, chain, carbon, nitrogen = current
        current = None
        if previous is not None and previous[2] == chain and previous[3] is not None and nitrogen is not None:
            if math.dist(previous[3], nitrogen) <= max_bond_a:
                if previous[1] or include_atom_records:
                    linked.add(previous[0])
                if is_hetatm or include_atom_records:
                    linked.add(key)
        previous = (key, is_hetatm, chain, carbon)

    for line in lines:
        record = line[:6].strip()
        if record in ("TER", "ENDMDL"):
            close()
            previous = None
            continue
        if record not in (PDB_ATOM_RECORD, PDB_HETATM_RECORD) or len(line) < 54:
            continue
        key = (line[21].strip(), line[17:20].strip(), line[22:27].strip())
        if current is None or current[0] != key:
            close()
            current = [key, False, line[21], None, None]
        if record == PDB_HETATM_RECORD:
            current[1] = True
        name = line[12:16].strip()
        if name in ("C", "N"):
            slot = 3 if name == "C" else 4
            if current[slot] is None:
                try:
                    current[slot] = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
                except ValueError:
                    # Issue #566: the peptide-link test for this residue is skipped, so a modified
                    # residue (MSE, SEP, ...) could be treated as a ligand and removed. Say so.
                    logger.warning(
                        "Backbone %s atom of residue %s %s %s has coordinates that do not parse (%r); "
                        "its peptide link cannot be tested, so a modified residue may be treated as a ligand.",
                        name, key[0] or "-", key[1], key[2], line[30:54],
                    )
    close()
    return linked


def _hetatm_key(line: str) -> tuple[str, str, str]:
    return (line[21].strip(), line[17:20].strip(), line[22:27].strip())


def _hetatm_key_stripped(line: str) -> tuple[str, str, str]:
    """The key `scan_stripped_heteroatoms` groups by: residue number without the insertion code."""

    return (line[21].strip(), line[17:20].strip(), line[22:26].strip())


def scan_stripped_heteroatoms(
    lines: list[str],
    ligand_resname: Optional[str] = None,
    *,
    unsupported: Optional[list[dict]] = None,
) -> list[dict]:
    """
    DD-210: every `HETATM` residue `filter_out_ligand_lines` removes,
    grouped by residue and classified -- informational only, never
    mutates or filters anything itself.

    Mirrors `scan_metal_ions`: same grouping key, same "report what the
    filter is about to do" contract. Applies the filter's own rules so
    the two cannot disagree -- the detected ligand is excluded (it is
    removed deliberately, not stripped incidentally) and so is any
    residue named in `METALS` (kept, and already reported).

    `unsupported` is `scan_metal_ions`'s own second return value. Those
    residues ARE stripped, but they already carry a specific
    metal-ion warning, so they are excluded here to keep the two
    reports disjoint rather than double-counting one removal.

    Each entry: `residue`, `chain`, `resnum`, `atom_count`, and
    `classification` -- one of `"water"` (a crystallographic water,
    routine and expected), `"cofactor"` (a name in the `COFACTORS` set
    -- the case most likely to change what the system means), or
    `"other"` (any other heteroatom: buffer, cryoprotectant, or a
    cofactor whose name that set does not carry).
    """

    already_reported = {
        (m["chain"], m["residue"], m["resnum"]) for m in (unsupported or [])
    }
    in_chain = chain_linked_hetatm_residues(lines)

    residues: dict[tuple[str, str, str], int] = {}
    full_names: dict[tuple[str, str, str], str] = {}
    order: list[tuple[str, str, str]] = []
    for line in lines:
        if line[:6].strip() != PDB_HETATM_RECORD:
            continue
        resname = line[17:20].strip()
        if resname in METALS:
            continue
        if ligand_resname is not None and ligand_selector_matches(line, ligand_resname):
            continue
        if _hetatm_key(line) in in_chain:
            continue  # DD-433: kept, not stripped
        key = (line[21].strip(), resname, line[22:26].strip())
        if key not in residues:
            order.append(key)
            # DD-475: a four-character name (`TIP3`, `TIP4`, as CHARMM-GUI and GROMACS write them) fills
            # columns 18-21; the three-character read above sees `TIP`, which is not a water name.
            full_names[key] = line[17:21].strip()
        residues[key] = residues.get(key, 0) + 1

    stripped: list[dict] = []
    for key in order:
        chain, resname, resnum = key
        if key in already_reported:
            continue
        if resname in WATER_RESIDUES or full_names.get(key) in WATER_RESIDUES:
            classification = "water"
        elif resname in COFACTORS:
            classification = "cofactor"
        else:
            classification = "other"
        stripped.append({
            "residue": resname,
            "chain": chain,
            "resnum": resnum,
            "atom_count": residues[key],
            "classification": classification,
        })
    return stripped


def _report_stripped_heteroatoms(stripped: list[dict]) -> None:
    """
    DD-210: the reporter half. Waters are aggregated to one line --
    stripping them is routine, expected, and naming four hundred of
    them individually would bury the entries that matter. A named
    cofactor is reported individually at WARNING, because that removal
    can change what the system represents. Anything else is reported
    individually at INFO.
    """

    waters = [s for s in stripped if s["classification"] == "water"]
    cofactors = [s for s in stripped if s["classification"] == "cofactor"]
    others = [s for s in stripped if s["classification"] == "other"]

    if waters:
        logger.info(
            "Stripping %d crystallographic water residue(s) (%d atoms) -- "
            "the system is re-solvated from scratch.",
            len(waters), sum(w["atom_count"] for w in waters),
        )
    for entry in cofactors:
        logger.warning(
            "Stripping cofactor %s %s:%s (%d atoms) -- Dock2MD does not parameterize "
            "cofactors, so the prepared system will NOT represent the holo form of this "
            "protein. If the calculation depends on this cofactor, its results are not "
            "interpretable.",
            entry["residue"], entry["chain"], entry["resnum"], entry["atom_count"],
        )
    for entry in others:
        logger.info(
            "Stripping heteroatom residue %s %s:%s (%d atoms) from the receptor -- not a "
            "force-field-supported ion and not parameterized here. (If this is the docked "
            "ligand, it is re-added from the pose. If it is covalently attached to the "
            "protein, for example a glycan on an asparagine, it is removed from the chain "
            "with that link and the side chain is not rebuilt.)",
            entry["residue"], entry["chain"], entry["resnum"], entry["atom_count"],
        )
    if cofactors:
        logger.warning(
            "Stripped %d recognized cofactor(s) from the receptor.", len(cofactors),
        )


HETEROATOM_POLICY_STRIP = "strip"
HETEROATOM_POLICY_REFUSE = "refuse"
HETEROATOM_POLICIES = (HETEROATOM_POLICY_STRIP, HETEROATOM_POLICY_REFUSE)


def gate_heteroatoms(
    structure_path: Path, *, ligand_resname: Optional[str] = None, policy: str = HETEROATOM_POLICY_STRIP,
) -> list[dict]:
    """
    DD-475: the MD workflow's `heteroatoms.policy`.

    DD-210 made the removal of a non-water heteroatom residue visible (a WARNING per
    named cofactor, an INFO line per other residue) but left it a removal: the prepared
    system may not represent the holo form and the run completes. `policy: refuse` turns
    that removal into a typed refusal for a user who would rather stop. `policy: strip`
    (the default) changes nothing: the function returns the entries it would have
    refused on and raises nothing, so every existing run behaves as before.

    Trigger: every `HETATM` residue the receptor filter is about to strip, except water
    (routine, re-solvated from scratch), the detected ligand, the metal ions DD-111 keeps
    or DD-456 gates, residues bonded into the chain (DD-433) and a monatomic ion (a halide
    counter-ion is re-added by neutralisation and is not a cofactor). That is the DD-210
    `cofactor` class *and* its `other` class. The `cofactor` class alone, a hand-kept
    list of 13 names, is not the trigger: it contains no `NAP`, `COA`, `NAG` or `SIN`, so
    it fires on none of the 22 corpus complex files, including the two that carry `NAP`
    (measured 2026-11-09). A name list would make the key refuse `HEM` and wave `NAP`
    through; a residue-size cut would be a guess.

    Called by both MD orchestrators, only where the receptor is derived from the
    complex (`receptor_path is None`); a user-supplied receptor file is never stripped
    by Dock2MD, so there is nothing to refuse. A missing or unreadable file is the
    caller's own error to raise, as for `metal_coordination.gate_structure`.
    """

    if policy not in HETEROATOM_POLICIES:
        raise UnsupportedHeteroatomError(
            f"Unknown heteroatoms.policy '{policy}'.",
            expected=f"one of {', '.join(HETEROATOM_POLICIES)}",
            found=repr(policy),
            fix_suggestion="Set 'heteroatoms.policy' to 'strip' (default) or 'refuse'.",
        )
    try:
        lines = Path(structure_path).read_text(encoding="utf-8", errors="ignore").splitlines()
    except OSError:
        return []
    _, unsupported = scan_metal_ions(lines)
    stripped = scan_stripped_heteroatoms(lines, ligand_resname, unsupported=unsupported)
    # A monatomic ion is a residue with ONE atom name. `atom_count` counts lines, so an
    # alternate-location pair or a second MODEL would make a chloride look like two atoms.
    atom_names: dict[tuple[str, str, str], set[str]] = {}
    for line in lines:
        if line[:6].strip() == PDB_HETATM_RECORD:
            atom_names.setdefault(_hetatm_key_stripped(line), set()).add(line[12:16].strip())
    removed = [
        entry for entry in stripped
        if entry["classification"] != "water"
        and len(atom_names.get((entry["chain"], entry["residue"], entry["resnum"]), ())) != 1
    ]
    if policy == HETEROATOM_POLICY_STRIP or not removed:
        return removed
    labels = ", ".join(
        f"{e['residue']} {e['chain'] or '-'}:{e['resnum']} "
        f"({'named cofactor' if e['classification'] == 'cofactor' else 'other'}, {e['atom_count']} atoms)"
        for e in removed
    )
    raise UnsupportedHeteroatomError(
        f"The structure carries {len(removed)} non-water heteroatom residue(s) that Dock2MD would strip "
        f"from the receptor: {labels}. Dock2MD does not parameterize cofactors, so the prepared "
        "system may NOT represent the holo form of this protein, and results that depend on a "
        "stripped cofactor would not be interpretable (DD-210). 'heteroatoms.policy: refuse' asks "
        "Dock2MD to stop instead of stripping. Buffers, additives and sugars are listed too: Dock2MD "
        "cannot tell from the residue name which of them matter to your study.",
        expected="no heteroatom residue to strip, or 'heteroatoms.policy: strip'",
        found=labels,
        fix_suggestion=(
            "Remove the residues from the input yourself (a complex prepared for MD, with only the "
            "ligand, passes), or set 'heteroatoms: {policy: strip}' (the default) in your MD workflow "
            "YAML to proceed with the removal logged. If the study depends on a stripped cofactor, "
            "this system needs parameters Dock2MD does not generate."
        ),
    )


def filter_out_ligand_lines(
    lines: list[str], ligand_resname: Optional[str] = None, *, keep_chain_residues: bool = True,
) -> list[str]:
    """
    The pure line-filter at the heart of `derive_protein_only_receptor`,
    extracted so `complex_preparation.py`'s standalone `prepare-complex`
    command can reuse the exact same "what counts as a non-ligand line"
    rule (see that function's docstring for the two real record
    conventions this handles) without duplicating it.

    `ligand_resname` is matched through `ligand_chemistry_restoration.
    ligand_selector_matches`, the same predicate `select_ligand_lines`
    uses, so selecting the ligand and removing it cannot disagree. They
    did: this function compared the whole token against the residue-name
    column, so DD-109's qualified form `A:LIG:604` matched nothing here
    while matching correctly there, and a ligand written as plain `ATOM`
    records (the CHARMM-GUI convention) was extracted as the ligand and
    also left in the derived receptor -- the same atoms twice in one
    prepared system, with no error. A ligand written as `HETATM` was
    saved from this only incidentally, by the blanket non-metal HETATM
    strip below.

    DD-210: every non-metal `HETATM` residue this filter removes is now
    reported (`scan_stripped_heteroatoms`/`_report_stripped_heteroatoms`)
    rather than vanishing without record. The removal itself is
    unchanged -- this closes the silence, not the strip.

    DD-111: a `HETATM` line naming a real monatomic metal ion (`METALS`)
    is kept rather than stripped, unless it IS the detected ligand
    (`ligand_resname` takes priority either way). Waters, CONECT
    records, and any other non-metal HETATM are still stripped, exactly
    as before. Every real/unsupported metal ion found is reported via
    `logger.info`/`logger.warning` (`_report_metal_scan`) -- transparent
    by default, never a silent decision either way.
    """

    preserved, unsupported = scan_metal_ions(lines)
    _report_metal_scan(preserved, unsupported)
    # DD-210: the non-metal half of the same report. Every caller of
    # this filter gains it, `prepare-complex` and the corpus builders
    # included -- logging is additive and changes no behaviour, unlike
    # DD-201's gate, which is deliberately placed in the MD
    # orchestrators alone.
    _report_stripped_heteroatoms(
        scan_stripped_heteroatoms(lines, ligand_resname, unsupported=unsupported),
    )

    # DD-433: a HETATM residue bonded into the chain is part of the protein.
    # Stripping it removed selenomethionine from deposits (silently as residue 1;
    # mid-chain, DD-311 then blamed a deposit gap). For a system to simulate it is
    # kept, so the force field either provides it or refuses it by name.
    # `keep_chain_residues=False` is for a docking receptor only (validate-docking):
    # Meeko cannot prepare selenium at all, so there the old strip stays, named.
    in_chain = {key for key in chain_linked_hetatm_residues(lines) if key[1] not in METALS}
    if ligand_resname is not None:
        # The selected ligand is removed whatever it is bonded to; do not also
        # announce that it is kept.
        in_chain -= {
            _hetatm_key(line) for line in lines
            if line[:6].strip() == PDB_HETATM_RECORD and ligand_selector_matches(line, ligand_resname)
        }
    for chain, resname, resnum in sorted(in_chain):
        if keep_chain_residues:
            logger.warning(
                "Keeping %s %s:%s in the receptor: it is a HETATM residue bonded into the "
                "chain (a modified residue or a cap), not a heteroatom to strip. The force "
                "field must provide it, or preparation refuses it.",
                resname, chain or "-", resnum,
            )
        else:
            logger.warning(
                "Removing %s %s:%s from the docking receptor although it is bonded into the "
                "chain (a modified residue or a cap): receptor preparation cannot read it, so "
                "the receptor lacks this residue. Convert it to its standard form (for "
                "example MSE to MET) if it lines the binding site.",
                resname, chain or "-", resnum,
            )
    if not keep_chain_residues:
        in_chain = set()

    kept = []
    for line in lines:
        record = line[:6].strip()
        resname = line[17:20].strip()
        if ligand_resname is not None and ligand_selector_matches(line, ligand_resname):
            continue
        if record == PDB_CONECT_RECORD:
            continue
        if record == PDB_HETATM_RECORD and resname not in METALS and _hetatm_key(line) not in in_chain:
            continue
        kept.append(line)
    return kept


# ---------------------------------------------------------------------------
# DD-436: one protein conformer per atom, chosen before either engine reads
# ---------------------------------------------------------------------------
#
# The MD path selected no protein altloc anywhere in `src/`
# (`derive_protein_only_receptor`, `preparation_engine.py` and
# `openmm_backend.py` all passed the records through), so each engine's
# own PDB reader decided which conformer became the system -- and the two
# readers decide differently. Measured on a tri-alanine whose residue-2
# `CB` carries two conformers 10 A apart (scripts, inputs and outputs in
# `experiments/dd436_altloc_engines_2026-10-23/` of the development
# workspace, refined by the four-case replication in
# `dd436_altloc_rule_2026-10-25/`; the record is DD-436):
#
#   codes, in file order | gmx pdb2gmx -ff amber14sb keeps | OpenMM 8.5.2 PDBFile keeps
#   B, C                 | B (the first listed)             | B (the first listed)
#   B, A                 | A                                | B (the first listed)
#   B occ 0.60, A 0.40   | A (occupancy is not read)        | B (the first listed)
#   blank occ .60, A     | blank                            | blank (the first listed)
#
# So pdb2gmx's rule is "blank if present, else A, else the first-listed"
# and OpenMM's is "the first-listed"; the readers diverge only when a
# non-blank, non-A code precedes A for the same atom. (The ledger entry
# first stated this as "pdb2gmx prefers altloc A wherever it is listed";
# the `blanka` case above shows a blank code outranking A, and the
# `balo` case shows occupancy playing no part.)
#
# DD-436 option 2: reduce to one conformer here, in the receptor
# derivation, before either engine reads the file. The rule below IS
# pdb2gmx's own, so a GROMACS run gets exactly the conformer it always
# got -- for that engine the reduction is a no-op -- while an OpenMM run
# is brought into agreement instead of silently diverging. Corpus check
# before the change (per-atom, per-model scan of every PDB in the
# working tree, grouping by model, chain, residue, residue number with
# insertion code and atom): of the 21 canonical MD inputs and the 187
# repository files that carry altloc atoms at all -- 779 and 6,650
# atoms -- zero carry a code set the two readers disagree on, so no
# existing run's system changes.


def _altloc_code(line: str) -> str:
    """PDB column 17 (index 16), or blank for a line too short to carry one."""

    return line[16] if len(line) > 16 else " "


def _atom_group_key(line: str) -> tuple[str, str, str, str]:
    """
    One atom's identity, the way the PDB format defines it: chain,
    residue name, residue number with insertion code, atom name. Two
    `ATOM` lines sharing a key are the same atom's alternate locations
    (or a malformed duplicate, which the same reduction handles).
    """

    return (
        line[21] if len(line) > 21 else " ",
        line[17:20].strip(),
        line[22:27].strip(),
        line[12:16].strip(),
    )


def reduce_protein_altlocs(lines: list[str]) -> tuple[list[str], Optional[dict]]:
    """
    DD-436: keep one line per atom among the `ATOM` records in `lines` --
    the conformer `gmx pdb2gmx` itself would keep, so the two engines'
    readers can no longer disagree. Pure: the input is never mutated and
    every kept line is the original line, verbatim.

    Rule, per atom: the blank altloc if the file has one, else `A`, else
    the first line listed -- pdb2gmx's own selection, measured (see the
    section comment). Occupancy is deliberately not consulted: pdb2gmx
    does not read it for this choice (a `B` at 0.60 before an `A` at
    0.40 still yields `A`).

    `HETATM` records are out of scope: the ones this filter keeps are
    metal ions (DD-111), which carry no altlocs in any file this project
    has measured, and the ligand's own records are the docking path's
    business (DD-121).

    Returns `(reduced_lines, record)`. `record` is `None` when no atom
    carried more than one altloc, and a dict naming every residue and
    atom touched otherwise -- for the log line and, through
    `derive_protein_only_receptor`'s `altloc_record`, for the run
    manifest. Absent means not recorded, the DD-325/DD-329 pattern.
    """

    groups: dict[tuple[str, str, str, str], list[int]] = {}
    for index, line in enumerate(lines):
        if line[:6].strip() != PDB_ATOM_RECORD:
            continue
        groups.setdefault(_atom_group_key(line), []).append(index)

    drop: set[int] = set()
    reduced_residues: dict[tuple[str, str, str], list[dict]] = {}
    for key, indices in groups.items():
        if len(indices) < 2:
            continue
        chosen = _choose_altloc_index(lines, indices)
        drop.update(index for index in indices if index != chosen)
        chain, resname, resnum, atom_name = key
        reduced_residues.setdefault((chain, resname, resnum), []).append({
            "atom": atom_name,
            "codes": [_altloc_code(lines[i]).strip() or "blank" for i in indices],
            "kept": _altloc_code(lines[chosen]).strip() or "blank",
        })

    if not reduced_residues:
        return lines, None

    residues = [
        {
            "residue": resname,
            "chain": chain.strip(),
            "resnum": resnum,
            "atoms": atoms,
        }
        for (chain, resname, resnum), atoms in reduced_residues.items()
    ]
    record = {
        "rule": "blank if present, else A, else first-listed",
        "residues": residues,
        "residues_reduced": len(residues),
        "atoms_reduced": sum(len(residue["atoms"]) for residue in residues),
    }
    return [line for index, line in enumerate(lines) if index not in drop], record


def _choose_altloc_index(lines: list[str], indices: list[int]) -> int:
    """
    Which of an atom's altloc lines pdb2gmx keeps: the first blank one
    if the file has any, else the first `A`, else the first listed.
    """

    for index in indices:
        if _altloc_code(lines[index]) == " ":
            return index
    for index in indices:
        if _altloc_code(lines[index]) == "A":
            return index
    return indices[0]


def _report_altloc_reduction(record: dict) -> None:
    """
    DD-436's log half, shaped like `_report_metal_scan`: every residue
    the reduction touched is named, with the codes the file carried and
    the conformer kept, so a reader can tell which structure was
    simulated without opening the manifest.
    """

    # One line per residue (not per atom): a residue with 8 altloc atoms
    # used to print 8 lines, 64 for the ten residues of the 3HTB control.
    for residue in record["residues"]:
        atoms = residue["atoms"]
        # File order, first occurrence first: the order the file carried the
        # codes in is part of the DD-436 record.
        codes = list(dict.fromkeys(code for atom in atoms for code in atom["codes"]))
        kept = list(dict.fromkeys(atom["kept"] for atom in atoms))
        logger.info(
            "Altloc codes %s on %s %s:%s (%d atom(s): %s) -- keeping %s.",
            "/".join(codes),
            residue["residue"], residue["chain"], residue["resnum"],
            len(atoms), ", ".join(str(atom["atom"]) for atom in atoms),
            "/".join(f"'{k}'" for k in kept),
        )
    logger.info(
        "Reduced %d altloc atom(s) in %d residue(s) to one conformer each (DD-436: "
        "blank if present, else A, else first-listed, the conformer gmx pdb2gmx keeps; "
        "both engines simulate the same structure).",
        record["atoms_reduced"], record["residues_reduced"],
    )


def derive_protein_only_receptor(
    complex_path: Path, output_path: Path, *, ligand_resname: Optional[str] = None,
    keep_chain_residues: bool = True, altloc_record: Optional[dict] = None,
) -> Path:
    """
    Strips the docked ligand (and any crystallographic waters/ions/
    cofactors) from `complex_path` and writes the remaining content to
    `output_path` -- real, verbatim `ATOM`/`TER`/other structural
    records, never a re-derived or re-numbered structure.

    Two record conventions are real, both confirmed against real
    files, not assumed: Dock2MD's own reconstructed complexes write the
    docked ligand as record type `HETATM` (`ligand_resname=None`, the
    default -- unchanged, original behavior, matches every complex this
    project has ever produced). A CHARMM-GUI "PDB Reader" job's
    `step1_pdbreader.pdb` instead writes the ligand as plain `ATOM`,
    distinguished only by residue name (confirmed against a real job,
    `charmm-gui/charmm-gui-8471736604/`) -- passing `ligand_resname`
    (the ligand's own real residue name, e.g.
    `CharmmGuiProject.ligand_resname`) selects that convention instead.
    Real crystallographic `HETATM`/`CONECT` records are always stripped
    either way -- a CHARMM-GUI job can still carry genuine `HETATM`
    waters/ions alongside its `ATOM`-typed ligand, so the
    `ligand_resname` case is a strict superset of the default filter,
    not a replacement for it.

    DD-436: protein altlocs are reduced to one conformer per atom
    before the file is written -- the one `gmx pdb2gmx` itself would
    keep -- so the GROMACS and OpenMM readers can no longer select
    different structures from the same receptor. `altloc_record`, when
    given, is filled with what was reduced (left empty when there was
    nothing to reduce) for the caller's manifest; the log line names
    every residue touched either way.

    Raises if the result would carry zero `ATOM` records (a real,
    actionable error caught here, not a silently empty receptor
    reaching `gmx pdb2gmx` with an opaque GROMACS failure instead).
    """

    complex_path = Path(complex_path)
    if not complex_path.exists():
        raise ReceptorExtractionError(
            f"Complex file not found: '{complex_path}'.",
            expected=str(complex_path),
            found="no such file",
            fix_suggestion="Check the 'complex'/'charmm_gui.directory' entry in your MD workflow YAML.",
        )

    lines = complex_path.read_text(encoding="utf-8", errors="ignore").splitlines(keepends=True)
    kept_lines = filter_out_ligand_lines(
        lines, ligand_resname, keep_chain_residues=keep_chain_residues,
    )
    kept_lines, altloc_reduction = reduce_protein_altlocs(kept_lines)
    if altloc_reduction is not None:
        _report_altloc_reduction(altloc_reduction)
        if altloc_record is not None:
            altloc_record.update(altloc_reduction)

    atom_count = sum(1 for line in kept_lines if line[:6].strip() == PDB_ATOM_RECORD)
    if atom_count == 0:
        residue_clause = f" once residue '{ligand_resname}' is removed" if ligand_resname is not None else ""
        raise ReceptorExtractionError(
            f"'{complex_path}' has no ATOM records{residue_clause} -- cannot derive a "
            "protein-only receptor from it.",
            expected="at least one ATOM record (the receptor's protein atoms)",
            found="zero ATOM records",
            fix_suggestion=(
                "Check that 'complex'/'charmm_gui.directory' points at a real receptor+ligand "
                "complex PDB, not a ligand-only or malformed file."
            ),
        )

    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_path.write_text("".join(kept_lines), encoding="utf-8")
    return output_path
