"""
metal_coordination.py

DD-201: detect metal-coordination sites from the evidence a deposited
structure actually carries, classify whether the *ligand* participates
in one, and refuse to build an MD system whose defining interaction the
metal model in force cannot represent.

Why this exists
---------------
DD-111 made catalytic metal ions survive receptor derivation -- a
PRESENCE gap, and it closed that gap. It deliberately did not address
the force-field treatment of the site, and said so: bonded and
cationic-dummy models were left as "open, unimplemented refinements if
a real run shows the ion drifting out of its coordination geometry".
`docs/METAL_COORDINATION_AUDIT.md` is that real run. Measured across
three completed VAL-005 (1CIL) trajectories, Zn-ligand-N occupancy is
0.0% at 2.8 A and still 0.0% at a generous 3.5 A, against a
crystallographic 1.947 A. `pdb2gmx` emits the catalytic zinc as a bare
+2 point charge with no bonded terms to anything, so the coordination
that defines the complex cannot form.

The defect was never that a nonbonded ion is the wrong model. It is a
legitimate published first cut and DD-111 chose it deliberately. The
defect is that nothing in the package could tell the difference between
that model succeeding and that model failing, so the choice was never
surfaced, never validated, and never falsifiable. Every existing rule is
conditioned on parameters being ABSENT ("metal ion present, no
parameters"), and zinc's parameters are present -- `Zn2+_tip3p` is a
first-class `amber14sb.ff` ion residue. There was no rule for parameters
that exist but cannot represent the site. This module adds that
predicate.

What this module is NOT
-----------------------
It is not zinc handling. Nothing below names zinc, carbonic anhydrase,
or VAL-005; every rule is expressed over `constants.METALS` and over
evidence present in the input. Under this gate VAL-005 REFUSES, which is
the correct outcome for a system whose coordination the package cannot
represent -- making it run was explicitly not a goal.

It is also not a bonded/dummy/12-6-4 metal model. Selecting one belongs
to a separate, separately-evidenced decision (DD-201 §9), deliberately
not taken in the change prompted by one failing system.

Evidence sources, both recorded
-------------------------------
* Deposited `LINK` annotation, in EITHER argument position, against ANY
  partner record type. The existing `LINK` consumer
  (`receptor_ligand_extraction._find_covalently_linked_keys`) retains
  only the HETATM<->protein-`ATOM` pattern, which is CORRECT for its own
  purpose -- it finds covalently-linked HETATMs to EXCLUDE from ligand
  selection, and a coordination link is not that. The defect was that it
  is the package's only `LINK` consumer, so a metal<->ligand `LINK` was
  read and collected by nobody. This module is the second consumer, not
  a repair of the first.
* Geometry, scanned over ALL heavy atoms regardless of record type. The
  pre-existing `scan_metal_ions` proximity scan builds its atom list
  from `ATOM` records only, and Dock2MD writes the docked ligand as
  `HETATM`, so the ligand was excluded BY CONSTRUCTION -- on real 1CIL
  it reported His94/96/119 and was silent about the 1.947 A ligand
  contact, the shortest in the coordination sphere.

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
from dataclasses import dataclass, field
from typing import Iterable, Optional

from .constants import (
    METALS,
    PDB_ATOM_RECORD,
    PDB_HETATM_RECORD,
    PDB_LINK_CHAIN1,
    PDB_LINK_CHAIN2,
    PDB_LINK_NAME1,
    PDB_LINK_NAME2,
    PDB_LINK_RECORD,
    PDB_LINK_RESID1,
    PDB_LINK_RESID2,
    PDB_LINK_RESNAME1,
    PDB_LINK_RESNAME2,
)
from .exceptions import Dock2MDError
from .ligand_chemistry_restoration import ligand_selector_matches

logger = logging.getLogger(__name__)


class MetalCoordinationError(Dock2MDError):
    """
    A coordination-dependent metal site was detected and the metal model
    in force cannot represent it -- a real, actionable refusal, never a
    silently-emitted system whose defining interaction is absent.
    """


class UnsupportedMetalError(MetalCoordinationError):
    """
    A single-atom metal ion that no shipped force field parameterizes is
    present in the structure and would be removed from the system. The
    receptor filter drops it with only a log warning, so the run would
    complete and look valid while a metal the structure depends on is
    absent from the model (DD-456).
    """


# Water is its own provenance class, never a ligand. Same set as
# `receptor_ligand_extraction`, kept local rather than imported to avoid
# a dependency on the docking-box module for one frozenset.
_WATER_RESNAMES = frozenset({"HOH", "WAT", "DOD", "H2O"})

# Elements that act as first-shell donors to a biological metal centre.
# Carbon is deliberately absent: a carbon within first-shell distance of
# a metal is a packing contact, not a coordination bond.
DONOR_ELEMENTS = frozenset({"N", "O", "S", "SE", "F", "CL", "BR", "I"})

# First-shell cutoff per metal element. Not one global number: a
# Ca-O/Na-O contact is genuinely longer than a Zn-N one, and a single
# threshold either misses alkali/alkaline-earth shells or admits second
# -shell noise around the transition metals. Values bracket observed
# first-shell distances in real depositions with a small tolerance --
# 1CIL's Zn-N13 is 1.947 A and Zn-O11 2.935 A; 1OYT's Ca-O run
# 2.60-3.03 A and Na-O 2.29-2.76 A.
_DEFAULT_FIRST_SHELL_A = 3.0
_FIRST_SHELL_A = {
    "NA": 3.2,
    "K": 3.4,
    "CA": 3.2,
}

# The metal model Dock2MD currently emits for every ion in `METALS`:
# `pdb2gmx`'s single-atom, zero-bond nonbonded ion residue. Named as a
# constant because the gate's whole question is whether the model IN
# FORCE can represent the detected site -- when a real bonded, dummy or
# 12-6-4 model is added (DD-201 §9), this is what it replaces, and the
# gate becomes conditional rather than unconditional.
NONBONDED_POINT_CHARGE = "nonbonded-point-charge"

# Models capable of representing a ligand-coordinating site. Empty
# today, and deliberately so: no metal model has been selected, and
# adding one to make a benchmark pass is the failure mode DD-201 is
# constrained against. A later DD adds its model here, with evidence.
_COORDINATION_CAPABLE_MODELS: frozenset[str] = frozenset()

POLICY_REFUSE = "refuse"
POLICY_ACKNOWLEDGE = "acknowledge"
_POLICIES = (POLICY_REFUSE, POLICY_ACKNOWLEDGE)


@dataclass(frozen=True)
class Donor:
    """One first-shell donor atom of a metal centre, with its provenance."""

    residue: str
    chain: str
    resnum: str
    atom_name: str
    element: str
    distance: Optional[float]
    # "protein" | "ligand" | "water" | "other"
    provenance: str
    # "link" | "geometry" | "link+geometry"
    evidence: str

    @property
    def label(self) -> str:
        chain = f"{self.chain}:" if self.chain else ""
        return f"{chain}{self.residue}{self.resnum}:{self.atom_name}"


@dataclass(frozen=True)
class CoordinationSite:
    """
    A metal centre and its first shell, as detected from one structure.

    `ligand_coordinating` is the single classification that drives every
    downstream decision. A site whose first shell contains no ligand atom
    -- a structural Ca2+, a crystallization Na+, an allosteric metal --
    is not coordination-dependent with respect to this calculation and
    behaves exactly as it does today. A site whose first shell DOES
    contain a ligand atom makes the system coordination-dependent: the
    interaction under study is the coordination itself.
    """

    residue: str
    chain: str
    resnum: str
    element: str
    donors: tuple[Donor, ...] = field(default_factory=tuple)

    @property
    def label(self) -> str:
        chain = f"{self.chain}:" if self.chain else ""
        return f"{self.residue} {chain}{self.resnum}"

    @property
    def ligand_donors(self) -> tuple[Donor, ...]:
        return tuple(d for d in self.donors if d.provenance == "ligand")

    @property
    def ligand_coordinating(self) -> bool:
        return bool(self.ligand_donors)

    @property
    def link_declared(self) -> bool:
        """Any donor the depositor annotated with an explicit `LINK`."""
        return any("link" in d.evidence for d in self.donors)

    def describe(self) -> str:
        parts = []
        for d in sorted(self.donors, key=lambda d: (d.distance is None, d.distance or 0.0)):
            dist = f"{d.distance:.3f} A" if d.distance is not None else "distance not measured"
            parts.append(f"{d.label} ({d.provenance}, {dist}, evidence: {d.evidence})")
        return "; ".join(parts) if parts else "no first-shell donors detected"


def _coords(line: str) -> Optional[tuple[float, float, float]]:
    try:
        return (float(line[30:38]), float(line[38:46]), float(line[46:54]))
    except (ValueError, IndexError):
        return None


def _element(line: str) -> str:
    """
    PDB columns 77-78 when present, else inferred from the atom name.
    Real files omit the element column often enough that falling back is
    not optional -- but the fallback is deliberately crude and only ever
    used to test membership in `DONOR_ELEMENTS`.
    """

    explicit = line[76:78].strip().upper() if len(line) >= 78 else ""
    if explicit:
        return explicit
    name = line[12:16].strip()
    if not name:
        return ""
    # A leading digit is a hydrogen-count prefix in the PDB atom-name
    # convention; the element follows it.
    return name[1:2].upper() if name[0].isdigit() else name[0:1].upper()


def _residue_key(line: str) -> tuple[str, str, str]:
    return (line[21].strip(), line[17:20].strip(), line[22:26].strip())


def _classify_provenance(
    line: str, residue_atom_counts: dict[tuple[str, str, str], int], ligand_resname: Optional[str],
) -> str:
    """
    Which class of thing this atom belongs to.

    With an explicit `ligand_resname`, the selector grammar decides --
    the same predicate `filter_out_ligand_lines` and `select_ligand_lines`
    use, so "what is the ligand" cannot disagree between modules.

    Without one, Dock2MD's own convention applies: the docked ligand is
    a multi-atom `HETATM` residue that is neither water nor a monatomic
    ion. Single-atom non-metal `HETATM`s are ions or crystallization
    artifacts, not ligands, and a real metal is always deposited as a
    single atom -- so the atom-count test is what keeps a genuine
    multi-atom cofactor sharing a metal's residue name from being
    misread either way.
    """

    record = line[:6].strip()
    resname = line[17:20].strip().upper()
    if resname in _WATER_RESNAMES:
        return "water"
    if record == PDB_ATOM_RECORD and ligand_resname is None:
        return "protein"
    if ligand_resname is not None:
        if ligand_selector_matches(line, ligand_resname):
            return "ligand"
        return "protein" if record == PDB_ATOM_RECORD else "other"
    # HETATM, no explicit selector.
    if resname in METALS and residue_atom_counts.get(_residue_key(line), 0) == 1:
        return "other"
    if residue_atom_counts.get(_residue_key(line), 0) > 1:
        return "ligand"
    return "other"


def _link_partners(lines: Iterable[str]) -> dict[tuple[str, str, str], set[tuple[str, str, str, str]]]:
    """
    Every `LINK` record naming a metal, in EITHER argument position,
    against ANY partner record type.

    This is the half the existing consumer legitimately drops. 1CIL's
    `LINK ZN ZN A 262   N13 ETS A 263` is HETATM<->HETATM, so it matches
    neither of that function's two patterns -- correctly, for its
    purpose. Here it is exactly the evidence wanted: the depositor's
    explicit statement that the ligand coordinates the metal.

    Maps metal residue key -> set of (chain, resname, resnum, atom_name).
    """

    partners: dict[tuple[str, str, str], set[tuple[str, str, str, str]]] = {}
    for line in lines:
        if line[:6].strip() != PDB_LINK_RECORD or len(line) < 57:
            continue
        # A `LINK` may carry a symmetry operator per side (columns 60-65
        # and 67-72). A non-identity operator means the record describes
        # a contact to a SYMMETRY IMAGE, not to the coordinates in this
        # file, and the two atoms can be arbitrarily far apart as
        # deposited. Real case: 1OYT's
        # `LINK O PHE H 204A  CA CA H 701  4546 1555` -- every other
        # `LINK` in that file is `1555 1555` -- claims 2.60 A while the
        # deposited-frame separation is 37.40 A.
        #
        # Why this matters more than a cosmetic first-shell error: this
        # module REFUSES TO BUILD SYSTEMS. Here the symmetry mate was a
        # protein oxygen, so the classification did not move -- but had
        # it been a ligand atom, admitting it would have produced a
        # FALSE REFUSAL, blocking a perfectly buildable system on a
        # contact that does not exist as deposited. A gate that refuses
        # must never rest on evidence the coordinates contradict.
        # Identity ("1555") or absent only.
        sym1 = line[59:65].strip() if len(line) >= 65 else ""
        sym2 = line[66:72].strip() if len(line) >= 72 else ""
        if (sym1 and sym1 != "1555") or (sym2 and sym2 != "1555"):
            continue
        side1 = (
            line[PDB_LINK_CHAIN1].strip(), line[PDB_LINK_RESNAME1].strip().upper(),
            line[PDB_LINK_RESID1].strip(), line[PDB_LINK_NAME1].strip(),
        )
        side2 = (
            line[PDB_LINK_CHAIN2].strip(), line[PDB_LINK_RESNAME2].strip().upper(),
            line[PDB_LINK_RESID2].strip(), line[PDB_LINK_NAME2].strip(),
        )
        for metal_side, other in ((side1, side2), (side2, side1)):
            if metal_side[1] in METALS:
                key = (metal_side[0], metal_side[1], metal_side[2])
                partners.setdefault(key, set()).add(other)
    return partners


def detect_coordination_sites(
    lines: list[str], *, ligand_resname: Optional[str] = None,
) -> list[CoordinationSite]:
    """
    Every metal centre in `lines` with its first shell, from `LINK`
    annotation and from record-type-agnostic geometry.

    `lines` is a structure carrying the metal and, for the classification
    to be meaningful, the ligand -- a reconstructed complex, or a
    deposited co-crystal. Passing a protein-only receptor is legal and
    simply yields sites with no ligand donors.
    """

    residue_atom_names: dict[tuple[str, str, str], set[str]] = {}
    heavy: list[tuple[str, tuple[float, float, float], str]] = []
    metal_lines: dict[tuple[str, str, str], list[str]] = {}

    for line in lines:
        record = line[:6].strip()
        if record not in (PDB_ATOM_RECORD, PDB_HETATM_RECORD):
            continue
        key = _residue_key(line)
        residue_atom_names.setdefault(key, set()).add(line[12:16].strip())
        element = _element(line)
        if element == "H" or element == "D":
            continue
        coords = _coords(line)
        if coords is None:
            continue
        heavy.append((line, coords, element))
        if record == PDB_HETATM_RECORD and line[17:20].strip().upper() in METALS:
            metal_lines.setdefault(key, []).append(line)

    # DD-502: count unique atom names per residue rather than raw PDB lines so
    # an altLoc monatomic metal ion (2 lines, 1 atom name) is still recognised
    # as a metal centre and never mistaken for a multi-atom ligand/cofactor.
    residue_atom_counts = {k: len(names) for k, names in residue_atom_names.items()}
    metal_lines = {k: v for k, v in metal_lines.items() if residue_atom_counts.get(k, 0) == 1}

    link_partners = _link_partners(lines)
    sites: list[CoordinationSite] = []

    for key, ion_lines in sorted(metal_lines.items()):
        chain, resname, resnum = key
        metal_coords_list = [c for c in (_coords(ml) for ml in ion_lines) if c is not None]
        ion_line_set = set(ion_lines)
        cutoff = _FIRST_SHELL_A.get(resname, _DEFAULT_FIRST_SHELL_A)
        declared = link_partners.get(key, set())

        donors: dict[tuple[str, str, str, str], Donor] = {}
        for line, coords, element in heavy:
            if line in ion_line_set or element not in DONOR_ELEMENTS:
                continue
            other_key = _residue_key(line)
            if other_key == key:
                continue
            distance = (
                min(math.dist(mc, coords) for mc in metal_coords_list)
                if metal_coords_list
                else None
            )
            atom_name = line[12:16].strip()
            partner = (other_key[0], other_key[1].upper(), other_key[2], atom_name)
            by_link = partner in declared
            by_geometry = distance is not None and distance <= cutoff
            if not (by_link or by_geometry):
                continue
            # Belt-and-braces behind the symmetry filter above: a `LINK`
            # that survives it but still names an atom nowhere near the
            # metal is a malformed or mis-parsed record, not evidence.
            # Refusing to build a system is a serious action and must not
            # rest on a donor the coordinates contradict.
            if by_link and not by_geometry and distance is not None and distance > 2 * cutoff:
                logger.warning(
                    "Ignoring LINK-declared partner %s%s for metal %s %s: %.3f A is far "
                    "outside the %.1f A first shell, so the record does not describe a "
                    "contact in these coordinates.",
                    other_key[1], other_key[2], resname, resnum, distance, cutoff,
                )
                continue
            evidence = "link+geometry" if (by_link and by_geometry) else ("link" if by_link else "geometry")
            donors[partner] = Donor(
                residue=other_key[1], chain=other_key[0], resnum=other_key[2],
                atom_name=atom_name, element=element, distance=distance,
                provenance=_classify_provenance(line, residue_atom_counts, ligand_resname),
                evidence=evidence,
            )

        sites.append(CoordinationSite(
            residue=resname, chain=chain, resnum=resnum,
            element=next((_element(ml) for ml in ion_lines if _element(ml)), None) or resname,
            donors=tuple(donors.values()),
        ))

    return sites


def _refusal(site: CoordinationSite, model: str) -> MetalCoordinationError:
    ligand = ", ".join(d.label for d in site.ligand_donors)
    return MetalCoordinationError(
        f"Metal site {site.label} is coordinated by the ligand ({ligand}), and the metal "
        f"model in force ('{model}') cannot represent that coordination.\n\n"
        f"First shell: {site.describe()}\n\n"
        "A single-atom nonbonded ion carries no bonded or orientational terms, so the "
        "ligand-metal coordination this system depends on cannot form. The run would "
        "complete and look valid while the interaction under study is absent from the "
        "model -- measured at 0.0% occupancy on a real system (see "
        "docs/METAL_COORDINATION_AUDIT.md).",
        expected="a metal model able to represent a ligand-coordinated site",
        found=f"'{model}' -- a single-atom nonbonded point charge with no bonded terms",
        fix_suggestion=(
            "No validated bonded/cationic-dummy/12-6-4 model is available in Dock2MD yet "
            "(DD-201 §9). To proceed anyway under the nonbonded model, with the limitation "
            "recorded in the run provenance, set 'metal_site.policy: acknowledge' in your MD "
            "workflow YAML. Do not interpret coordination results from such a run."
        ),
    )


def enforce_coordination_policy(
    sites: list[CoordinationSite], *, policy: str = POLICY_REFUSE, model: str = NONBONDED_POINT_CHARGE,
) -> list[CoordinationSite]:
    """
    The gate. Refuses when a ligand-coordinating site cannot be
    represented by `model`; returns the acknowledged sites otherwise.

    Deliberately NOT placed inside `filter_out_ligand_lines` or
    `derive_protein_only_receptor`: those are shared line filters, reused
    by `prepare-complex` and by the validation corpus builders, and a
    refusal there would break receptor derivation for callers that are
    not building an MD system at all. The gate belongs at the point where
    Dock2MD commits to building a system to simulate.

    A site with no ligand in its first shell never reaches the refusal --
    it is logged and passes through, exactly as today.
    """

    if policy not in _POLICIES:
        raise MetalCoordinationError(
            f"Unknown metal_site.policy '{policy}'.",
            expected=f"one of {', '.join(_POLICIES)}",
            found=repr(policy),
            fix_suggestion="Set 'metal_site.policy' to 'refuse' (default) or 'acknowledge'.",
        )

    coordinating = [s for s in sites if s.ligand_coordinating]
    for site in sites:
        if site.ligand_coordinating:
            continue
        logger.info(
            "Metal site %s is not ligand-coordinating (first shell: %s) -- unchanged handling.",
            site.label, site.describe(),
        )

    if not coordinating:
        return []

    capable = model in _COORDINATION_CAPABLE_MODELS
    for site in coordinating:
        logger.warning(
            "Ligand-coordinating metal site detected: %s -- first shell: %s",
            site.label, site.describe(),
        )

    if capable:
        return coordinating

    if policy == POLICY_ACKNOWLEDGE:
        for site in coordinating:
            logger.warning(
                "metal_site.policy=acknowledge: proceeding under '%s' for %s. The "
                "ligand-metal coordination CANNOT form in this model; coordination "
                "results from this run are not interpretable.",
                model, site.label,
            )
        return coordinating

    raise _refusal(coordinating[0], model)


def enforce_unsupported_metal_policy(
    unsupported: list[dict], *, policy: str = POLICY_REFUSE, derived_receptor: bool = True,
) -> list[dict]:
    """
    DD-456: the gate for a metal ion that would be dropped.

    `unsupported` is `md_receptor_extraction.scan_metal_ions`'s own second
    return value: single-atom residues whose element is a metal outside
    `METALS`. The receptor filter removes them with a log warning, and
    DD-202 §5 left that as a warning. A removed metal the structure depends
    on gives a run that completes and looks valid, which is the failure
    DD-201 refuses for a ligand-coordinating site, so the same policy
    applies: refuse by default, `acknowledge` proceeds and the drop is
    recorded in the run provenance (`metals_dropped_unsupported`).

    Trigger is exactly the scanner's `unsupported` list, not a distance
    rule: it cannot fire on the monatomic halide counter-ions (DD-210) or
    on the alkali / alkaline-earth ions in `METALS`, which are kept.
    """

    if policy not in _POLICIES:
        raise MetalCoordinationError(
            f"Unknown metal_site.policy '{policy}'.",
            expected=f"one of {', '.join(_POLICIES)}",
            found=repr(policy),
            fix_suggestion="Set 'metal_site.policy' to 'refuse' (default) or 'acknowledge'.",
        )
    if not unsupported:
        return []
    labels = ", ".join(
        f"{m['residue']} {m['chain']}:{m['resnum']} (element {m['element']})" for m in unsupported
    )
    # An element Dock2MD does parameterize can still land here when the residue is
    # named something the receptor filter does not recognise (a CHARMM-style `CES`
    # for caesium): the metal is dropped because of its name, not its chemistry.
    renamable = [m for m in unsupported if m["element"] in METALS]
    rename_hint = ""
    if renamable:
        rename_hint = (
            " For " + ", ".join(f"{m['residue']} (element {m['element']})" for m in renamable)
            + " the element itself is supported under the standard residue name "
            + ", ".join(sorted({m["element"] for m in renamable}))
            + ": rename the residue to that name and the ion is kept."
        )
    if policy == POLICY_ACKNOWLEDGE:
        if derived_receptor:
            logger.warning(
                "metal_site.policy=acknowledge: proceeding although %s is dropped when the receptor is "
                "derived from this structure (the residue is not one a shipped force field "
                "parameterizes). The model does not contain this metal; results that depend on it are "
                "not interpretable.%s", labels, rename_hint,
            )
        else:
            logger.warning(
                "metal_site.policy=acknowledge: proceeding although %s is present in the supplied "
                "receptor and no shipped force field parameterizes it under that residue name "
                "(Dock2MD does not strip a user-supplied receptor). Downstream preparation may fail "
                "or omit parameters for this metal.%s", labels, rename_hint,
            )
        return unsupported
    if derived_receptor:
        lead = (
            f"The structure contains a metal ion that Dock2MD drops when it derives the receptor, "
            f"because no shipped force field parameterizes it under that residue name: {labels}.\n\n"
            "The receptor filter drops such an ion with only a log warning, so the run would "
            "complete and look valid while a metal the structure may depend on is absent from "
            "the model (DD-456; the same failure DD-201 refuses for ligand-coordinating sites)."
        )
    else:
        lead = (
            f"The supplied receptor contains a metal ion that no shipped force field parameterizes "
            f"under that residue name: {labels} (DD-456)."
        )
    raise UnsupportedMetalError(
        lead + rename_hint,
        expected="every metal ion in the structure to be parameterizable, or the loss acknowledged",
        found=labels,
        fix_suggestion=(
            "Remove the ion from the input if it is a crystallization artefact, or, to proceed "
            "without it and have the removal recorded in the run provenance, set "
            "'metal_site.policy: acknowledge' in your MD workflow YAML. Do not interpret results "
            "that depend on the missing metal."
        ),
    )


def gate_structure(
    structure_path,
    *,
    ligand_resname: Optional[str] = None,
    policy: str = POLICY_REFUSE,
    receptor_path=None,
    apo: bool = False,
) -> list[CoordinationSite]:
    """
    Convenience for the MD orchestrators: detect on `structure_path` and
    apply the policy. Returns the acknowledged ligand-coordinating sites
    (empty for the overwhelming majority of systems, which have no metal
    or no ligand-coordinating one).

    Two refusals, one policy: an unsupported metal ion that would be
    removed (DD-456), then a ligand-coordinating site the metal model
    cannot represent (DD-201).

    In `apo` mode only the DD-456 unsupported-metal refusal runs (there is no
    ligand to coordinate). When `receptor_path` is provided alongside a docked
    pose/complex `structure_path` (receptor+pose mode, DD-502), metals are
    scanned on `receptor_path` and coordination is evaluated against the
    combined receptor + ligand coordinates.

    A missing or unreadable file is not this gate's error to raise --
    the caller's own existing checks own that -- so it yields no sites
    rather than masking the caller's clearer message.
    """

    from pathlib import Path as _Path

    if receptor_path is not None and not apo:
        try:
            receptor_lines = _Path(receptor_path).read_text(encoding="utf-8", errors="ignore").splitlines(keepends=True)
            pose_lines = _Path(structure_path).read_text(encoding="utf-8", errors="ignore").splitlines(keepends=True)
        except OSError:
            return []
        ligand_lines = [
            line for line in pose_lines
            if line[:6].strip() in (PDB_ATOM_RECORD, PDB_HETATM_RECORD)
            and (
                (ligand_resname is not None and ligand_selector_matches(line, ligand_resname))
                or (ligand_resname is None and line[:6].strip() == PDB_HETATM_RECORD)
            )
        ]
        # Avoid duplicating receptor atoms if structure_path was the same file as receptor_path.
        receptor_only = [
            line for line in receptor_lines
            if not (
                ligand_resname
                and line[:6].strip() in (PDB_ATOM_RECORD, PDB_HETATM_RECORD)
                and ligand_selector_matches(line, ligand_resname)
            )
        ]
        scan_lines = receptor_only
        lines = receptor_only + ligand_lines
    else:
        try:
            lines = _Path(structure_path).read_text(encoding="utf-8", errors="ignore").splitlines(keepends=True)
        except OSError:
            return []
        scan_lines = [
            line for line in lines
            if not (
                ligand_resname
                and line[:6].strip() == "HETATM"
                and ligand_selector_matches(line, ligand_resname)
            )
        ]
    # Imported here: `md_receptor_extraction` is a heavier module and this
    # gate is imported by it indirectly in some paths; a function-level
    # import keeps the module graph acyclic.
    from .md_receptor_extraction import scan_metal_ions

    _, unsupported = scan_metal_ions(scan_lines)
    enforce_unsupported_metal_policy(
        unsupported, policy=policy, derived_receptor=(receptor_path is None and not apo),
    )
    if apo:
        return []
    sites = detect_coordination_sites(lines, ligand_resname=ligand_resname)
    return enforce_coordination_policy(sites, policy=policy)
