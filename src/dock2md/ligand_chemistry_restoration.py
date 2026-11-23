"""
ligand_chemistry_restoration.py

Restores trustworthy ligand chemistry (bond order, aromaticity, formal
charge) onto an existing protein-ligand complex's own real ligand
coordinates, via RDKit's `AllChem.AssignBondOrdersFromTemplate` --
NOT `chemistry.py`'s `AtomMapper`. This is the exact mechanism
`dock2md md run`'s complex mode already relied on internally
(originally `md_run_orchestrator.py::_load_docked_mol`, extracted here
so `dock2md prepare-complex` (`complex_preparation.py`) can reuse it
without duplicating it -- moving the code, not changing it.

DD-113 adds a second, template-free entry point,
`restore_ligand_chemistry_from_complex_via_geometry` -- for
`validate-docking`'s fully-automatic `--complex`-only mode, where no
reference SDF/MOL2 is available to match a template against at all.
See that function's own docstring for the (Open-Babel-backed)
mechanism and its reliability caveats.

TODO(DD-103B) -- scope narrowed by DD-217 (2026-09-06): the primary
path below (`restore_ligand_chemistry_from_complex`) NO LONGER uses
`AssignBondOrdersFromTemplate`'s single arbitrary match -- it
enumerates all topological isomorphisms (`GetSubstructMatches(...,
uniquify=False)`) and gates each candidate on the reference template's
chiral volumes (DD-217 / WR-02: planar/ambiguous centres and template
inversions are refused, surviving matches ranked by stereocentre
consistency, atom-name concordance, and RMSD). What remains of the
DD-103B caveat is the zero-match FALLBACK branch only: there,
`AssignBondOrdersFromTemplate` is called as a last resort, and an
automorphism ambiguity in that branch would still be resolved by
RDKit picking one candidate arbitrarily -- see the fallback's own
comment at that site. The DD-103 ledger's "current behavior unchanged"
passage predates DD-217 and is superseded by its own amendment.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

from copy import deepcopy
import logging
from pathlib import Path
import tempfile
from typing import Any, Optional

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem

from .constants import (
    PDB_CHAIN_ID,
    PDB_HETATM_RECORD,
    PDB_INSERTION,
    PDB_RES_ID,
    PDB_RES_NAME,
)
from .dependency_tracking import record_use
from .exceptions import (
    CoordinateTransferError,
    Dock2MDError,
    StereochemicalAmbiguityError,
    ChiralInversionError,
)
from .ligand_selector import LigandSelectorSyntaxError, parse_qualified_ligand_selector

logger = logging.getLogger(__name__)


class LigandDetectionError(Dock2MDError):
    """
    Auto-detecting a complex's ligand residue found none, or more than
    one, candidate -- never a raw exception reaching the caller.
    Shared by every complex-based ligand-chemistry entry point
    (`dock2md prepare-complex`, `dock2md md run`'s complex mode,
    `dock2md validate-docking`'s `--complex` form).
    """


def detect_ligand_residue(complex_path: Path) -> tuple[str, str, int]:
    """
    Auto-detects a complex's own ligand residue -- (resname, chain,
    residue number) -- so callers only need `--ligand-resname`/
    `charmm_gui_ligand_resname` when the complex is genuinely
    ambiguous, not on every invocation.

    DD-107: delegates to `receptor_ligand_extraction.py`'s
    `identify_receptor_bound_ligand` -- the same, more rigorous
    detector `dock`/`run`'s `--autobox-receptor` (DD-054D) already
    uses and already validated against a 12-structure real-PDB survey
    (PLIP's curated `biolip_list`, exclusion of HETATM residues
    covalently/coordinately LINK/CONECT-bonded to the protein,
    multi-MODEL/altLoc rejection) -- rather than this module's
    previous, simpler, hand-picked exclusion list. One detector, not
    two independently-maintained ones with different rigor.

    DD-115: passes its OWN `override_hint` -- without it, a real
    zero-/multiple-candidates failure here (e.g. a BioLiP-excluded
    ligand like `FOL`, confirmed against a real VAL-004 `validate-
    docking --complex` run) printed `identify_receptor_bound_ligand`'s
    ORIGINAL fix suggestion, written for its direct `--autobox-receptor`
    caller (`docking.box.autobox_receptor_ligand`) -- actively wrong
    for every caller of THIS function, whose real override is
    `--ligand-resname`.
    """

    from .exceptions import DockingRunnerError
    from .receptor_ligand_extraction import identify_receptor_bound_ligand

    override_hint = (
        "Pass --ligand-resname explicitly (prepare-complex/validate-docking), "
        "or the equivalent per-command override (md run's ligand.resname / "
        "charmm_gui_ligand_resname)."
    )

    try:
        candidate, _audit_lines = identify_receptor_bound_ligand(
            Path(complex_path), override_hint=override_hint,
        )
    except DockingRunnerError as exc:
        #
        # `exc.message` (the raw text), not `str(exc)` -- `str(exc)`
        # already has `exc.fix_suggestion` appended as a "Suggested
        # fix:" line by `Dock2MDError.__init__`, so passing it through
        # AND passing `fix_suggestion=` again below duplicated that
        # line verbatim (confirmed via a real "Receptor not found"
        # error while validating this same command). `LigandDetectionError`
        # builds its own single "Suggested fix:" line from the
        # `fix_suggestion=` kwarg -- the raw message must not carry a
        # second copy already baked in.
        #
        raise LigandDetectionError(exc.message, fix_suggestion=exc.fix_suggestion) from exc

    logger.info(
        "Detected ligand residue: %s (chain %s, residue %d)",
        candidate.resname, candidate.chain, candidate.resnum,
    )
    return candidate.resname, candidate.chain, candidate.resnum


def resolve_ligand_resname(complex_path: Path, ligand_resname: Optional[str]) -> str:
    """
    An explicit `ligand_resname` (a user-given `--ligand-resname`, or a
    CHARMM-GUI project's own `ligand.rtf`-derived resname) always wins,
    unchanged and unvalidated here -- this is also what makes a
    CHARMM-GUI complex work at all, since its ligand is written as
    plain `ATOM` records (`select_ligand_lines`'s other branch, below),
    which `detect_ligand_residue`'s HETATM-only scan would never find.
    Otherwise, auto-detects it via `detect_ligand_residue` -- the
    single policy shared by every complex-based ligand-chemistry entry
    point, so `dock2md prepare-complex`, `dock2md md run`'s complex
    mode, and `dock2md validate-docking`'s `--complex` form all behave
    identically here.
    """

    if ligand_resname is not None:
        return ligand_resname

    resname, _chain, _resid = detect_ligand_residue(complex_path)
    return resname


def _selected_ligand_label(het_lines: list[str], ligand_resname: Optional[str]) -> str:
    """
    The ligand name to print in a refusal message. A user-given selector
    is echoed unchanged; with none (auto mode) the residue name(s) that
    `select_ligand_lines` actually picked are read back from those
    records, so the message names what was used instead of `'None'`
    (#481).
    """

    if ligand_resname is not None:
        return ligand_resname
    names = sorted({line[PDB_RES_NAME].strip() for line in het_lines if line[PDB_RES_NAME].strip()})
    return ", ".join(names) if names else "(none selected)"


def _residue_identity(line: str) -> Optional[tuple[str, str, int, str]]:
    """
    `(chain, resname, resnum, icode)` for one PDB atom record, or
    `None` when the line is too short or carries no parseable residue
    number. Deliberately the same four-field key, read from the same
    column constants, that `receptor_ligand_extraction.
    _residue_key_from_columns` builds -- two modules disagreeing about
    what identifies a residue is exactly how the same ligand ends up
    selected differently by two entry points.
    """

    if len(line) < 27:
        return None
    resname = line[PDB_RES_NAME].strip()
    resid_text = line[PDB_RES_ID].strip()
    if not resname or not resid_text:
        return None
    try:
        resnum = int(resid_text)
    except ValueError:
        return None
    return (line[PDB_CHAIN_ID].strip(), resname, resnum, line[PDB_INSERTION].strip())


def _parse_qualified_ligand_selector(token: str) -> tuple[Optional[str], str, int]:
    """
    Parse the qualified ligand selector `CHAIN:RESNAME:RESNUM` (e.g.
    `A:E20:604`) or its chainless form `RESNAME:RESNUM`. The grammar is
    `ligand_selector.parse_qualified_ligand_selector`, shared with
    `docking.box.autobox_receptor_ligand` (DD-295): this module used to
    keep its own copy "identical on purpose", and the copies had drifted
    (this one accepted `A:1:x:y` as `A:1`). Only the error class differs
    -- `LigandDetectionError` is the right one for an MD-side
    ligand-selection failure.
    """

    try:
        return parse_qualified_ligand_selector(token)
    except LigandSelectorSyntaxError as exc:
        raise LigandDetectionError(f"Ligand selector {exc}") from None


def ligand_selector_matches(line: str, token: str) -> bool:
    """
    Does this PDB atom record belong to the residue `token` names?

    The single owner of "what a ligand selector matches" (DD-132). It
    exists because selecting the ligand and removing the ligand are two
    halves of the same operation performed by two different modules --
    `select_ligand_lines` here, `md_receptor_extraction.
    filter_out_ligand_lines` there -- and a disagreement between them is
    not a failure, it is a duplicated ligand. When only this module
    learned DD-109's qualified grammar, `A:LIG:604` selected the ligand
    correctly AND left it standing in the derived receptor, so the same
    two atoms appeared twice in the prepared system. That is worse than
    the crash the qualified form used to produce, and it is silent, so
    the grammar has to live in one place both callers read.

    Both accepted forms: a bare residue name (`E20`), and DD-109's
    `CHAIN:RESNAME:RESNUM` or its chainless `RESNAME:RESNUM`. Says
    nothing about ambiguity -- one line either belongs to the named
    residue or does not. Refusing an ambiguous selector needs the whole
    file and stays with the callers that have it.
    """

    if ":" not in token:
        return line[PDB_RES_NAME].strip() == token

    want_chain, want_resname, want_resnum = _parse_qualified_ligand_selector(token)
    identity = _residue_identity(line)
    if identity is None:
        return False
    chain, resname, resnum, _icode = identity
    return (
        resname == want_resname
        and resnum == want_resnum
        and (want_chain is None or chain == want_chain)
    )


def select_ligand_lines(complex_text: str, ligand_resname: Optional[str] = None) -> list[str]:
    """
    Selects the ligand's own PDB records out of a complex file -- what
    counts as "a ligand record" differs by real input source, confirmed
    against real files rather than assumed. Default
    (`ligand_resname=None`): Dock2MD's own established convention --
    every docking-derived complex writes its ligand as record type
    `HETATM`. A CHARMM-GUI "PDB Reader" job's `step1_pdbreader.pdb`
    instead writes the ligand as plain `ATOM`, distinguished only by
    residue name (confirmed against a real job,
    `charmm-gui/charmm-gui-8471736604/`) -- passing `ligand_resname`
    selects by residue name instead of record type.

    DD-109's qualified form `CHAIN:RESNAME:RESNUM` (e.g. `A:E20:604`)
    is accepted here too, and until now was not: the interface accepted
    the string, this function compared it against a 3-character residue
    name column, and it matched nothing. Both failure modes were real
    and they were opposite. VAL-010 (4EY7/E20, one copy) selected zero
    lines, so `MolFromPDBBlock` returned `None` and RDKit raised a
    `Boost.Python.ArgumentError` from `Chem.RemoveHs` -- a crash far
    from its cause. VAL-003 (1IEP/STI, two copies) is the dangerous
    one: with the qualified form unparsed the caller falls back to the
    bare name, both copies match, and their records concatenate into a
    single chemically-wrong molecule of roughly twice the atom count,
    silently. A fix verified at only one of those arities would leave
    the other standing, which is why the tests cover both.

    A bare name matching more than one residue is now refused rather
    than concatenated. That refusal is the same policy
    `detect_ligand_residue` already applies on the auto-detect path;
    the explicit-override path bypassed it, which is what let the
    two-copy case through.
    """

    lines = complex_text.splitlines(keepends=True)
    if ligand_resname is None:
        return [line for line in lines if line.startswith(PDB_HETATM_RECORD)]

    token = ligand_resname.strip()
    atom_lines = [line for line in lines if line.startswith(("ATOM", PDB_HETATM_RECORD))]

    if ":" in token:
        selected = [line for line in atom_lines if ligand_selector_matches(line, token)]
        if not selected:
            raise LigandDetectionError(
                f"Ligand selector '{ligand_resname}' matches no residue in the complex. "
                f"{_available_residues_hint(atom_lines)}",
            )
        # Chainless `RESNAME:RESNUM` can still match one residue per chain.
        matched = {_residue_identity(line) for line in selected}
        if len(matched) > 1:
            choices = ", ".join(sorted(f"{c}:{n}:{r}" for c, n, r, _icode in matched))
            raise LigandDetectionError(
                f"Ligand selector '{ligand_resname}' is ambiguous -- it matches "
                f"{choices}. Qualify it with an explicit chain.",
            )
        return selected

    selected = [line for line in atom_lines if ligand_selector_matches(line, token)]
    if not selected:
        raise LigandDetectionError(
            f"Ligand residue name '{ligand_resname}' matches no residue in the complex. "
            f"{_available_residues_hint(atom_lines)}",
        )
    matched = {_residue_identity(line) for line in selected}
    if len(matched) > 1:
        choices = ", ".join(sorted(f"{c}:{n}:{r}" for c, n, r, _icode in matched if c is not None))
        raise LigandDetectionError(
            f"Ligand residue name '{ligand_resname}' matches {len(matched)} residues "
            f"({choices}) and selecting them all would concatenate them into one "
            "chemically-wrong molecule. Specify which one using "
            "CHAIN:RESNAME:RESNUM (e.g. 'A:E20:604').",
        )
    return selected


def _available_residues_hint(atom_lines: list[str]) -> str:
    """
    A real list of what the complex actually contains, so a mistyped
    selector reports the alternatives instead of only its own failure.
    HETATM residues first -- a ligand is one of those far more often
    than it is an `ATOM` record, and a full protein sequence would
    bury the useful part.
    """

    het = {
        identity for line in atom_lines
        if line.startswith(PDB_HETATM_RECORD)
        and (identity := _residue_identity(line)) is not None
    }
    if not het:
        return "The complex carries no HETATM residue at all."
    listed = sorted(f"{c}:{n}:{r}" for c, n, r, _icode in het)[:12]
    return "HETATM residues present: " + ", ".join(listed) + ("..." if len(het) > 12 else "")


#
# DD-171: `reference` names a CHEMISTRY SOURCE, not a file format.
#
# The user designates which of their files defines the ligand's chemistry;
# Dock2MD preserves what that file declares and never decides on their
# behalf. That distinction is the whole content of DD-171, and it is what
# DD-168 got wrong -- that entry silently promoted a CGenFF `mol2:`
# parameterization input to be the chemistry template, and the two can
# legitimately encode different protonation states (real CID 3152 case:
# `N.4`, +1, versus neutral). Nothing in this module confers authority;
# the user's designation does.
#
# "Chemically complete" means only that a file carries enough information
# to reconstruct the intended molecular graph -- NOT that its protonation
# state, tautomer or stereochemistry is biologically correct for the
# target. Dock2MD cannot establish that: a PDB carries no bond orders,
# formal charges or protonation state, which is precisely why restoration
# exists at all.
#
# `.sdf` is the established format. `.mol2`/`.mol` are candidates and must
# earn their place through DD-171's acceptance criteria before being
# advertised in any template or user-facing document.
#
def _read_mol2_reference(path: Path) -> Any:
    """
    DD-495: Read a `.mol2` chemistry reference without dropping Tripos formal charges.

    RDKit's `Chem.MolFromMol2File` ignores `@<TRIPOS>UNITY_ATOM_ATTR` formal charges
    (silently neutralising anionic species and failing kekulisation on cationic
    heterocycles) and rejects SYBYL `O.co2` aromatic carboxylate bonds. Delegate
    to `LigandParser._parse_mol2` + `RDKitTopologyExtractor.to_rdkit` whenever
    `UNITY_ATOM_ATTR` is declared or RDKit's native reader returns `None`, while
    keeping `Chem.MolFromMol2File` for plain MOL2 files so DD-257 radical refusals
    keep their exact diagnostics.
    """

    text = path.read_text(encoding="utf-8", errors="replace")
    if "@<TRIPOS>UNITY_ATOM_ATTR" not in text:
        mol = Chem.MolFromMol2File(str(path), removeHs=False)
        if mol is not None:
            return mol

    from .parser import LigandParser
    from .rdkit_utils import RDKitTopologyExtractor

    try:
        ligand = LigandParser().parse(path)
        if not ligand.atoms:
            return None
        mol = RDKitTopologyExtractor.to_rdkit(ligand)
    except (Dock2MDError, RuntimeError, ValueError):
        return None

    for atom, lig_atom in zip(mol.GetAtoms(), ligand.atoms):
        atom.SetProp("_TriposAtomName", lig_atom.name)
    if mol.GetNumConformers() > 0:
        conformer = mol.GetConformer()
        if any(abs(conformer.GetAtomPosition(i).z) > 1e-6 for i in range(mol.GetNumAtoms())):
            try:
                Chem.AssignStereochemistryFrom3D(mol)
            except RuntimeError:
                return None
    return mol


_REFERENCE_READERS = {
    ".sdf": lambda path: next(iter(Chem.SDMolSupplier(str(path), removeHs=False)), None),
    ".mol": lambda path: Chem.MolFromMolFile(str(path), removeHs=False),
    ".mol2": _read_mol2_reference,
}

#: Bare format names accepted for `ligand.reference` -- user-facing, so no
#: leading dot. `_REFERENCE_READERS` is keyed by suffix; this is derived
#: from it rather than restated, so the two can never drift apart.
SUPPORTED_REFERENCE_FORMATS = tuple(sorted(s.lstrip(".") for s in _REFERENCE_READERS))


def reference_format(reference_path: Path) -> str:
    """The designated reference's format tag, for provenance (`sdf`/`mol`/`mol2`)."""

    return Path(reference_path).suffix.lower().lstrip(".")


#: Cap on atoms listed in a contradictory-reference refusal message.
_MAX_REPORTED_CONTRADICTIONS = 10


def _describe_reference_atom(atom: Any) -> str:
    """`N #4 ('N1')` -- 1-based index, element, and the mol2 atom name when present."""

    label = f"{atom.GetSymbol()} #{atom.GetIdx() + 1}"
    if atom.HasProp("_TriposAtomName"):
        label += f" ('{atom.GetProp('_TriposAtomName')}')"
    return label


def _refuse_contradictory_reference_chemistry(template: Any, reference_path: Path) -> None:
    """
    DD-257 (F-23): refuse a chemistry reference whose declared charge and
    hydrogen count contradict each other, instead of passing it on as the
    chemistry authority.

    RDKit resolves such a contradiction in one of two ways, and neither is
    what the file's author meant:

    - an atom flagged no-implicit-H (every mol2 atom; a molfile atom with a
      valence field) gets RADICAL electrons -- a Tripos `N.4` on a neutral
      3-connected amine loads as N+ with one radical (real donepezil
      CGenFF `.mol2`, Colab F-23);
    - otherwise it INVENTS implicit hydrogens -- an SDF `M  CHG +1` on a
      3-connected N in an explicit-H file loads as a protonated amine.

    R1: any radical electron is refused -- including a genuine stable
    radical (e.g. a nitroxide spin label), since no targeted parameterizer
    handles an open-shell ligand. R2: in a file that lists hydrogens
    explicitly, a charged atom that needed invented implicit hydrogens is
    refused. Consistent charged groups (protonated/quaternary amines with
    their H, carboxylates, nitro, pyridinium, zwitterions) and
    heavy-atom-only files are untouched. R2 is deliberately scoped to
    CHARGED atoms; a neutral atom with invented H is not checked (DD-257).

    Applies only to the designated chemistry reference -- never to a
    parameterization input such as a CGenFF `mol2:`, where `N.4` is valid.
    """

    has_explicit_h = any(atom.GetAtomicNum() == 1 for atom in template.GetAtoms())
    offences: list[str] = []
    has_radical = False
    for atom in template.GetAtoms():
        radicals = atom.GetNumRadicalElectrons()
        charge = atom.GetFormalCharge()
        invented_h = atom.GetNumImplicitHs() if has_explicit_h else 0
        if radicals > 0:
            has_radical = True
            offences.append(
                f"{_describe_reference_atom(atom)}: formal charge {charge:+d}, "
                f"{radicals} radical electron(s), {atom.GetDegree()} bonded neighbours"
            )
        elif charge != 0 and invented_h > 0:
            offences.append(
                f"{_describe_reference_atom(atom)}: formal charge {charge:+d} but the file lists "
                f"too few hydrogens for it -- RDKit had to add {invented_h} implicit H"
            )

    if not offences:
        return

    shown = offences[:_MAX_REPORTED_CONTRADICTIONS]
    more = len(offences) - len(shown)
    raise LigandDetectionError(
        f"Reference ligand chemistry '{reference_path.name}' declares a charge that contradicts "
        f"its hydrogen count, so it cannot serve as the chemistry authority: "
        + "; ".join(shown)
        + (f"; and {more} more" if more else "")
        + ". The usual cause is atom typing: a mol2 'N.4' (charged, 4-valent) type on a "
          "neutral nitrogen with only three bonds and no H, or an SDF 'M  CHG' without the "
          "matching hydrogen."
        + (
            " Radical references are refused outright, including genuine stable radicals "
            "(e.g. nitroxide spin labels): no supported parameterizer handles an open-shell "
            "ligand."
            if has_radical else ""
        ),
        expected="every charged atom carrying the hydrogens its charge implies, and no radicals",
        found="; ".join(shown),
        fix_suggestion=(
            "Correct the atom type/charge in the reference (e.g. 'N.3' for a neutral amine, or add "
            "the H for a protonated one), or point 'reference' at an SDF carrying the intended "
            "protonation state."
        ),
    )


def _refuse_flat_reference(template: Any, reference_path: Path) -> None:
    """
    F-C2: refuse a reference whose coordinates are two-dimensional (every z exactly 0).

    The reference is the chemistry source, and `prepare-complex` and the MD preparation take the
    hydrogen positions and the stereo parity from its frame. A 2D file (a ChemDraw or `Compute2DCoords`
    export) carries wedge bonds instead of a geometry: measured with a 2D reference, ligand hydrogens
    landed 1.3 to 1.4 A from non-parent heavy atoms and the stereocentre's 3D parity came out inverted,
    with exit 0 and no warning. A reference with no conformer at all (from a SMILES) is not a flat
    file and is left to the readers' own handling.
    """

    if template.GetNumConformers() == 0:
        return
    conformer = template.GetConformer()
    if template.GetNumAtoms() < 2 or any(
        abs(conformer.GetAtomPosition(i).z) > 1e-6 for i in range(template.GetNumAtoms())
    ):
        return
    raise LigandDetectionError(
        f"The ligand reference '{reference_path.name}' has two-dimensional coordinates (every z is 0).",
        expected="a reference with 3D coordinates (hydrogens optional)",
        found=f"{template.GetNumAtoms()} atoms, all at z = 0",
        fix_suggestion=(
            "A 2D drawing carries no geometry, so the ligand's hydrogens and stereo parity would be "
            "taken from a flat frame. Export the reference with 3D coordinates (for example from the "
            "crystal structure's ligand, or embed one with RDKit's ETKDG)."
        ),
    )


def _refuse_multifragment_reference(template: Any, reference_path: Path) -> None:
    """
    DD-431: refuse a reference that holds more than one molecule.

    A ligand is one connected molecule, and every bond order the restoration transfers comes from this
    file. A reference with no bonds, or with some missing, reads as several fragments, and its graph then
    matches any arrangement of the same atoms: an SDF of benzene's six carbons with an empty bond block
    was restored as six methanes, exit 0 (NEG-001). A salt (a drug with its counter-ion) is the other way
    to get here; the counter-ion is not in the complex, so that file is not the ligand's chemistry either.
    """

    fragments = Chem.GetMolFrags(template, asMols=False, sanitizeFrags=False)
    if len(fragments) < 2:
        return
    sizes = sorted((len(fragment) for fragment in fragments), reverse=True)
    raise LigandDetectionError(
        f"The ligand reference '{reference_path.name}' holds {len(fragments)} separate molecules "
        f"(atoms per fragment: {', '.join(str(size) for size in sizes)}), so it cannot state one "
        "ligand's bonds.",
        expected="one connected molecule with its bonds listed",
        found=f"{len(fragments)} fragments, {template.GetNumBonds()} bonds",
        fix_suggestion=(
            "If the file lists no bonds, or too few, export it again with its bonds (an SDF/MOL bond "
            "block, or a mol2 @<TRIPOS>BOND section). If it is a salt, remove the counter-ion and keep "
            "the ligand as it is bound in the complex. If it is a metal complex written with the metal "
            "as a separate ion (a porphyrin and its iron), Dock2MD's ligand force fields cannot "
            "parameterize it as one molecule either; such a ligand is out of scope."
        ),
    )


def load_reference_chemistry(reference_path: Path) -> Any:
    """
    Reads the user-designated chemistry reference into an RDKit molecule.

    Dispatches on suffix only. Everything downstream
    (`AssignBondOrdersFromTemplate`) is already format-agnostic -- it takes
    a molecule, not a path -- so this is the single place a reference
    format is interpreted.

    Raises a structured error rather than returning `None` or a partly
    built molecule: an unreadable reference is a pre-flight configuration
    problem, not something to discover part-way through parameterization.

    A reference whose charge contradicts its hydrogen count (a radical, or
    H that RDKit had to invent on a charged atom) is refused -- DD-257.
    So is one that holds more than one molecule -- DD-431.
    """

    reference_path = Path(reference_path)
    reader = _REFERENCE_READERS.get(reference_path.suffix.lower())
    if reader is None:
        raise LigandDetectionError(
            f"'{reference_path.name}' is not a supported ligand-chemistry reference format.",
            expected=f"one of: {', '.join(SUPPORTED_REFERENCE_FORMATS)}",
            found=reference_path.suffix or "no suffix",
            fix_suggestion=(
                "Point 'reference' at a chemically complete ligand file in a supported format."
            ),
        )

    # A path that does not exist is a configuration mistake, not an RDKit
    # failure: say so before RDKit's own OSError (which carries no
    # remedy) escapes as an unhandled traceback (#480).
    if not reference_path.is_file():
        raise LigandDetectionError(
            f"Ligand chemistry reference '{reference_path}' does not exist "
            "or is not a file.",
            expected="a readable ligand chemistry reference file",
            found="no such file" if not reference_path.exists() else "not a regular file",
            fix_suggestion="Check the path given for the reference ligand.",
        )

    try:
        template = reader(reference_path)
    except OSError as exc:
        raise LigandDetectionError(
            f"Could not open ligand chemistry reference '{reference_path}': {exc}",
            expected="a readable ligand chemistry reference file",
            found="unreadable file",
            fix_suggestion="Check the file's permissions and that it is not truncated.",
        ) from exc
    if template is None:
        raise LigandDetectionError(
            f"RDKit could not read a ligand chemistry template from '{reference_path}'.",
            expected=f"a readable {reference_path.suffix.lower()} file holding one molecule",
            found="unreadable, or chemically invalid",
            fix_suggestion=(
                "Check the file opens in your own tooling and holds exactly one molecule."
            ),
        )
    _refuse_flat_reference(template, reference_path)
    _refuse_multifragment_reference(template, reference_path)
    _refuse_contradictory_reference_chemistry(template, reference_path)
    return template


def _strip_hydrogens_for_template_match(mol: Any, *, source: str) -> Any:
    """
    DD-209: reduce a molecule to heavy atoms only, for the bond-order
    template match below.

    `Chem.RemoveHs` -- what both call sites used before -- deliberately
    PRESERVES isotopically labelled hydrogens. That is reasonable
    general behaviour and wrong here: the whole point of the
    normalisation (DD-087) is that both sides of
    `AssignBondOrdersFromTemplate` present the SAME graph, and a
    surviving deuterium breaks that symmetry. Measured on 4N3M's `AZA`,
    a real neutron structure: 13 atoms in, isotopes `[0, 2]`, and
    still 13 atoms after `RemoveHs` with two isotope-2 hydrogens
    remaining -- after which bond-order transfer put a bond order onto
    a nitrogen that already carried a D, raising
    `AtomValenceException`.

    `Chem.RemoveAllHs` removes them. On input carrying no isotopic
    hydrogen -- every case this path handled before -- it is
    indistinguishable from `RemoveHs`, verified directly rather than
    assumed, which is why this is safe to apply unconditionally rather
    than behind a deuterium check.

    Why STRIP and not REFUSE, the question DD-209 left open: nothing
    isotopic survives this path in either case. Hydrogens are removed
    here only so the two graphs match, and the caller re-adds plain
    hydrogens to the whole molecule afterwards -- so a deuterium was
    already destined to come back as an H before this function existed.
    Refusing would not preserve the isotope; it would only refuse the
    structure. What WAS missing is any statement that it happened, so
    the drop is counted and reported rather than silent. Whether a
    caller should additionally be able to demand a refusal is left
    open -- see the DD-209 amendment.
    """

    isotopic = [
        atom for atom in mol.GetAtoms()
        if atom.GetAtomicNum() == 1 and atom.GetIsotope() != 0
    ]

    stripped = Chem.RemoveAllHs(mol, sanitize=False)

    if isotopic:
        counts: dict[int, int] = {}
        for atom in isotopic:
            counts[atom.GetIsotope()] = counts.get(atom.GetIsotope(), 0) + 1
        summary = ", ".join(
            f"{n} isotope-{iso} hydrogen{'s' if n != 1 else ''}"
            for iso, n in sorted(counts.items())
        )
        logger.warning(
            "DD-209: the %s carries isotopically labelled hydrogen (%s). "
            "These are stripped for bond-order assignment and the "
            "molecule is rebuilt with ordinary hydrogens -- the isotopic "
            "labelling is NOT carried into the reconstructed ligand. No "
            "force field this package targets names deuterium, so this "
            "is the only representation it can produce; it is reported "
            "here because a neutron structure is precisely the kind of "
            "input where that loss matters.",
            source,
            summary,
        )

    return stripped


def compute_chiral_volume(
    conf: Any,
    atom_idx: int,
    neighbor_indices: list[int],
) -> tuple[float, float]:
    """
    DD-217 / WR-02: Compute the signed chiral volume and normalized chiral
    volume v_norm for a stereogenic centre from conformer coordinates.

    For 3 neighbors (pyramidal centre with implicit hydrogen):
      r_i = pos(neighbor_i) - pos(atom)
      vol = dot(r_1, cross(r_2, r_3))
      norm = ||r_1|| * ||r_2|| * ||r_3||

    For 4 neighbors (quaternary or tetrahedral centre):
      v_i4 = pos(neighbor_i) - pos(neighbor_4)  for i=1,2,3
      vol = dot(v_14, cross(v_24, v_34))
      norm = ||v_14|| * ||v_24|| * ||v_34||

    Returns (signed_volume, v_norm). v_norm is dimensionless and scale-independent
    (ideal regular tetrahedron ~0.707 - 0.770; planar = 0.0).
    """
    p0 = np.array(conf.GetAtomPosition(atom_idx))
    r = [np.array(conf.GetAtomPosition(idx)) - p0 for idx in neighbor_indices]
    if len(neighbor_indices) == 3:
        vol = float(np.dot(r[0], np.cross(r[1], r[2])))
        norm = float(np.linalg.norm(r[0]) * np.linalg.norm(r[1]) * np.linalg.norm(r[2]))
    elif len(neighbor_indices) == 4:
        v14 = r[0] - r[3]
        v24 = r[1] - r[3]
        v34 = r[2] - r[3]
        vol = float(np.dot(v14, np.cross(v24, v34)))
        norm = float(np.linalg.norm(v14) * np.linalg.norm(v24) * np.linalg.norm(v34))
    else:
        return 0.0, 0.0
    return vol, (vol / norm if norm > 1e-6 else 0.0)


def _topology_query(mol: Any) -> Any:
    """
    DD-217 / WR-01, DD-257: a copy of `mol` reduced to element + adjacency
    for isomorphism enumeration. Everything RDKit's atom match would
    otherwise compare is cleared -- bond types, aromaticity, formal charge,
    explicit-H count, AND radical electrons and isotope labels. The last
    two were missing: a query atom carrying either never matches a target
    atom without it, so identical graphs reported "no topological
    isomorphism" (F-23: a mol2 `N.4` radical N; also any 13C-labelled
    reference). Radicals can only reach here via the complex side, since
    `load_reference_chemistry` refuses them in the reference.
    """

    query = Chem.Mol(mol)
    for bond in query.GetBonds():
        bond.SetBondType(Chem.BondType.UNSPECIFIED)
        bond.SetIsAromatic(False)
    for atom in query.GetAtoms():
        atom.SetIsAromatic(False)
        atom.SetFormalCharge(0)
        atom.SetNumExplicitHs(0)
        atom.SetNumRadicalElectrons(0)
        atom.SetIsotope(0)
    return query


def restore_ligand_chemistry_from_complex(
    complex_path: Path,
    reference_ligand_path: Path,
    ligand_resname: Optional[str] = None,
) -> Any:
    """
    DD-217: Real docked-pose/co-crystal-ligand reconstruction via
    template-anchored coordinate transfer and geometric ambiguity gating.

    The reference template supplies bond orders, formal charges, explicit
    hydrogen stoichiometry, and stereochemical configuration. The complex PDB
    supplies pose coordinates.

    Topological isomorphisms are enumerated to resolve automorphism ambiguities
    (DD-103B). Each candidate mapping is evaluated against the reference template's
    stereocentres using the normalized chiral volume gate (DD-217 / WR-02):
    - Planar/ambiguous centres (|v_norm| < 0.10) raise StereochemicalAmbiguityError.
    - Geometric inversions of template stereocentres raise ChiralInversionError.
    - Matches with zero inversions/ambiguities are ranked by stereocentre consistency,
      PDB atom name concordance, and centroid-subtracted coordinate RMSD.
    """

    template = load_reference_chemistry(reference_ligand_path)
    # DD-083, DD-209: strip explicit hydrogens from template for heavy-atom matching
    template_heavy = _strip_hydrogens_for_template_match(
        template, source="reference ligand",
    )
    het_lines = select_ligand_lines(complex_path.read_text(encoding="utf-8"), ligand_resname)
    ligand_label = _selected_ligand_label(het_lines, ligand_resname)
    raw_mol = Chem.MolFromPDBBlock("".join(het_lines), sanitize=False, removeHs=False)
    if raw_mol is None or raw_mol.GetNumAtoms() == 0:
        raise LigandDetectionError(
            f"Could not parse ligand '{ligand_label}' records from '{complex_path}'.",
            expected="valid PDB ATOM or HETATM records for the ligand",
            found="unparseable PDB block",
        )
    raw_heavy = _strip_hydrogens_for_template_match(
        raw_mol, source="complex-derived ligand",
    )

    if raw_heavy.GetNumAtoms() != template_heavy.GetNumAtoms():
        raise CoordinateTransferError(
            f"Heavy atom count mismatch between reference template '{reference_ligand_path.name}' "
            f"({template_heavy.GetNumAtoms()} heavy atoms) and complex ligand '{ligand_label}' "
            f"in '{complex_path.name}' ({raw_heavy.GetNumAtoms()} heavy atoms).",
            expected=f"{template_heavy.GetNumAtoms()} heavy atoms matching reference",
            found=f"{raw_heavy.GetNumAtoms()} heavy atoms in complex",
            fix_suggestion="Verify the reference ligand is the identical chemical entity as the complex ligand.",
        )

    # DD-217 / WR-01, DD-257: element + adjacency only, on both sides.
    query = _topology_query(template_heavy)
    raw_query = _topology_query(raw_heavy)

    matches = raw_query.GetSubstructMatches(query, uniquify=False)

    if not matches:
        # Fallback: attempt AssignBondOrdersFromTemplate in case RDKit's
        # internal embedding finds a match.
        # TODO(DD-103B), scoped to this branch ONLY by DD-217: the primary
        # path above enumerates isomorphisms and gates them on chiral
        # volumes; this fallback does not. Here -- and only here -- can a
        # graph-automorphism ambiguity still be resolved by RDKit silently
        # picking one candidate match (its "More than one matching pattern
        # found" warning is not surfaced). See the module docstring and
        # DD-103's "DD-103B" section for the real case this was found
        # against.
        try:
            docked_mol = Chem.Mol(raw_heavy)
            AllChem.AssignBondOrdersFromTemplate(template_heavy, docked_mol)
            Chem.SanitizeMol(docked_mol)
            record_use("rdkit", detail="ligand chemistry restoration (fallback AssignBondOrdersFromTemplate)")
            return docked_mol
        except Exception as exc:
            raise CoordinateTransferError(
                f"No topological isomorphism found between reference ligand template '{reference_ligand_path.name}' "
                f"and complex ligand '{ligand_label}' in '{complex_path.name}': {exc}",
                expected="topologically isomorphic heavy-atom graphs",
                found="no graph isomorphism",
                fix_suggestion="Confirm the reference ligand has the same 2D connectivity as the complex ligand.",
            ) from exc

    raw_conf = raw_heavy.GetConformer()
    tmpl_conf = template_heavy.GetConformer() if template_heavy.GetNumConformers() > 0 else None
    chiral_centers = Chem.FindMolChiralCenters(template_heavy, includeUnassigned=True)

    het_atom_names = [line[12:16].strip() for line in het_lines if line.startswith(("HETATM", "ATOM"))]
    tmpl_atom_names = [
        a.GetPDBResidueInfo().GetName().strip() if a.GetPDBResidueInfo() else ""
        for a in template_heavy.GetAtoms()
    ]

    scored_matches = []
    for match in matches:
        inv = 0
        amb = 0
        agr = 0
        for tmpl_idx, _label in chiral_centers:
            tmpl_atom = template_heavy.GetAtomWithIdx(tmpl_idx)
            tmpl_neighbors = sorted([n.GetIdx() for n in tmpl_atom.GetNeighbors()])
            raw_idx = match[tmpl_idx]
            raw_neighbors = [match[n_idx] for n_idx in tmpl_neighbors]
            _, v_tmpl = compute_chiral_volume(tmpl_conf, tmpl_idx, tmpl_neighbors)
            _, v_raw = compute_chiral_volume(raw_conf, raw_idx, raw_neighbors)
            if abs(v_raw) < 0.10:
                amb += 1
            elif np.sign(v_raw) != np.sign(v_tmpl):
                inv += 1
            else:
                agr += 1

        name_match_count = 0
        if len(het_atom_names) == raw_heavy.GetNumAtoms() and any(tmpl_atom_names):
            for tmpl_idx, raw_idx in enumerate(match):
                if tmpl_atom_names[tmpl_idx] and tmpl_atom_names[tmpl_idx] == het_atom_names[raw_idx]:
                    name_match_count += 1

        rmsd = 0.0
        if tmpl_conf is not None:
            coords_tmpl = np.array([tmpl_conf.GetAtomPosition(i) for i in range(template_heavy.GetNumAtoms())])
            coords_raw = np.array([raw_conf.GetAtomPosition(match[i]) for i in range(template_heavy.GetNumAtoms())])
            c_tmpl = coords_tmpl - coords_tmpl.mean(axis=0)
            c_raw = coords_raw - coords_raw.mean(axis=0)
            rmsd = float(np.sqrt(np.mean(np.sum((c_tmpl - c_raw) ** 2, axis=1))))

        scored_matches.append((inv, amb, -agr, -name_match_count, rmsd, match))

    # Rank by: fewest inversions, fewest ambiguities, most agreements, most name matches, lowest RMSD
    scored_matches.sort(key=lambda x: (x[0], x[1], x[2], x[3], x[4]))
    best_match = scored_matches[0][5]

    # The ranking above only chooses the mapping. Whether the result is the
    # declared stereoisomer is decided below by DD-242's shared rule, not by
    # these per-centre counts. The counts judged metal centres (a porphyrin
    # Mg refused as "near-planar"), counted a symmetry-permuted pairing as an
    # inversion (9QZ1_ZNZ), and never saw pseudo-asymmetric ring centres, so
    # a different inositol diastereomer (9DP5_IHP) exited 0 (Validation F
    # P-tmpl rerun, 2026-09-24).

    # DD-217: Reorder template atoms to match the complex's PDB atom order
    # new_order[raw_idx] = tmpl_idx ensures atom raw_idx in the renumbered mol
    # was template atom tmpl_idx.
    new_order = [0] * len(best_match)
    for tmpl_idx, raw_idx in enumerate(best_match):
        new_order[raw_idx] = tmpl_idx

    result = Chem.RenumberAtoms(template_heavy, new_order)
    for a in result.GetAtoms():
        a.SetNoImplicit(False)
    Chem.SanitizeMol(result)

    res_conf = result.GetConformer()
    for raw_idx in range(result.GetNumAtoms()):
        res_conf.SetAtomPosition(raw_idx, raw_conf.GetAtomPosition(raw_idx))
        raw_atom = raw_heavy.GetAtomWithIdx(raw_idx)
        raw_info = raw_atom.GetPDBResidueInfo()
        if raw_info is not None:
            result.GetAtomWithIdx(raw_idx).SetMonomerInfo(
                Chem.AtomPDBResidueInfo(
                    atomName=raw_info.GetName(),
                    serialNumber=raw_info.GetSerialNumber(),
                    altLoc=raw_info.GetAltLoc(),
                    residueName=raw_info.GetResidueName(),
                    residueNumber=raw_info.GetResidueNumber(),
                    chainId=raw_info.GetChainId(),
                    insertionCode=raw_info.GetInsertionCode(),
                    occupancy=raw_info.GetOccupancy(),
                    tempFactor=raw_info.GetTempFactor(),
                    isHeteroAtom=raw_info.GetIsHeteroAtom(),
                )
            )

    # DD-217 / DD-242: the result must realise every declared tetrahedral
    # centre and E/Z bond. This is the same rule as CoordinateTransfer: the
    # symmetry, element, phosphate and labile-N exclusions apply, and it
    # refuses with ChiralInversionError or StereochemicalAmbiguityError.
    from .chemistry import verify_declared_stereochemistry

    verify_declared_stereochemistry(result, set(range(result.GetNumAtoms())))

    record_use("rdkit", detail="ligand chemistry restoration (template-anchored DD-217)")
    return result


def restore_ligand_chemistry_from_complex_via_geometry(
    complex_path: Path,
    ligand_resname: Optional[str] = None,
) -> Any:
    """
    DD-113: template-free counterpart to
    `restore_ligand_chemistry_from_complex`, for `validate-docking`'s
    fully-automatic `--complex`-only mode (no `--reference-ligand`).
    Perceives bond orders/aromaticity/formal charges directly from the
    ligand's own real 3D geometry via Open Babel, reusing
    `ligand_preparer.load_pdb_ligand_source` -- the SAME mechanism
    DD-102's `--engine generic` PDB-pose input already relies on for
    exactly this "chemistry from geometry, no template" situation --
    rather than a second, competing geometry-perception implementation.

    Reliability is bounded by the input geometry, not by this function:
    a real, well-resolved crystal/complex ligand pose reconstructs
    correct chemistry -- empirically confirmed during DD-113's own
    validation against two independent real PDB entries (1CIL/`ETS`,
    3HTB/`JZ4`), both exact RDKit canonical-SMILES matches (including
    `ETS`'s two stereocenters) against each entry's own RCSB Chemical
    Component Dictionary "ideal" reference SDF. This is NOT a guarantee
    for every possible input: a poor-resolution structure, a
    near-planar ring where a stereocenter's only cue is a small
    out-of-plane displacement, or an ambiguous protonation/tautomer
    state are all things Open Babel cannot resolve from coordinates
    alone. Supply `--reference-ligand` instead whenever that level of
    assurance matters -- this function (and automatic mode generally)
    trades that guarantee for not requiring a second input file.
    """

    from .ligand_preparer import load_pdb_ligand_source

    het_lines = select_ligand_lines(complex_path.read_text(encoding="utf-8"), ligand_resname)
    ligand_label = _selected_ligand_label(het_lines, ligand_resname)
    if not het_lines:
        raise LigandDetectionError(
            f"No ligand atom records found for residue "
            f"'{ligand_label}' in '{complex_path}'.",
        )

    # Pure scratch: the extracted block is read straight back into memory,
    # so the directory is removed on exit rather than left in /tmp (#177).
    with tempfile.TemporaryDirectory(prefix="dock2md_geometry_ligand_") as scratch:
        ligand_pdb = Path(scratch) / "ligand_from_complex.pdb"
        ligand_pdb.write_text("".join(het_lines) + "END\n", encoding="utf-8")
        candidates = load_pdb_ligand_source(ligand_pdb)
    if len(candidates) != 1:
        raise LigandDetectionError(
            f"Expected exactly one ligand molecule for residue "
            f"'{ligand_label}' extracted from '{complex_path}', got "
            f"{len(candidates)}.",
        )

    mol = Chem.MolFromMolBlock(candidates[0].sdf_block, removeHs=False)
    if mol is None:
        raise LigandDetectionError(
            f"Open Babel's geometry-perceived chemistry for residue "
            f"'{ligand_label}' in '{complex_path}' could not be read "
            "back by RDKit.",
            fix_suggestion="Supply --reference-ligand for a chemically "
                           "authoritative bond-order template instead of "
                           "geometry-based perception.",
        )
    return mol
