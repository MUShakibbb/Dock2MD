"""
reference_box.py

Reference-ligand autobox mode for `DockingBox` (checkpoint following
DD-047, see DD-048): computes a docking-search-space box directly from
a real reference ligand's own 3D coordinates, instead of requiring an
explicit `--box-center`/`--box-size`.

Box geometry (fixed, evidence-backed -- confirmed to numerically match
real Smina `--autobox_ligand`/`--autobox_add` and real Meeko
`--box_enveloping` output, see EV-BOX-002)
------------------------------------------------------------------
* Center: the per-axis coordinate-EXTREMA MIDPOINT
  (`(min+max)/2` per axis) -- NEVER the coordinate centroid (the
  arithmetic mean). These differ for any non-symmetric real ligand
  conformer, and the extrema midpoint is what real Smina/Meeko autobox
  tooling actually computes.
* Size: the per-axis coordinate EXTENT (`max - min`) plus
  `2 * padding` (padding applied to both sides of each axis).
  Default padding: 4.0 Angstrom (matches Smina's own real
  `--autobox_add` default).
* ALL atoms, including hydrogens, are used -- confirmed empirically
  that heavy-atom-only would diverge from the real Smina/Meeko
  reference behavior this checkpoint matches against.

  This applies to the REFERENCE-LIGAND mode, where matching real
  Smina/Meeko output is the point. The DD-128 binding-site-residue mode
  at the end of this module deliberately uses heavy atoms only: it has
  no external tool to match, and receptor hydrogens depend on whatever
  protonation the structure happens to carry, so including them would
  make the box a function of preparation history rather than of the
  residues the user named. Both modes share the same box arithmetic
  (`_box_from_coordinates`); only the atom SELECTION differs.

Reference-reader policy
------------------------
A single-structure, coordinate-only reader -- never a chemistry
reconstruction path (no bond-order inference, no engine-native
preparation). SDF/MOL2 go through RDKit directly (both formats carry
real chemistry even though only coordinates are used here). PDB/PDBQT
use a small, dedicated fixed-column text reader -- deliberately NOT
routed through Meeko, which hard-fails on an unannotated PDBQT (it
insists on building a full RDKit mol with bond perception); a bare
coordinate read has no such requirement and works for an unannotated
PDBQT exactly as well as an annotated one.

Rejected outright, with an actionable error, never silently
tolerated: more than one structure/record in the reference file,
a disconnected/multi-fragment (salt) reference, missing or non-finite
coordinates, and any SMILES/2D-only reference (a freshly-embedded
conformer has NO relationship to a real physical binding site and is
never generated here to "rescue" a coordinate-less reference).

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import os
import re
from pathlib import Path
from typing import TYPE_CHECKING

from .constants import (
    MOL2_EXTENSION,
    PDB_CHAIN_ID,
    PDB_ELEMENT,
    PDB_EXTENSION,
    PDB_HETATM_RECORD,
    PDB_ATOM_RECORD,
    PDB_INSERTION,
    PDB_RES_ID,
    PDB_RES_NAME,
    PDB_X,
    PDB_Y,
    PDB_Z,
    PDBQT_EXTENSION,
    SD_EXTENSION,
    SDF_EXTENSION,
    SMI_LIGAND_EXTENSIONS,
)
from .docking_runner import BoxProvenance, DockingBox
from .exceptions import DockingRunnerError

if TYPE_CHECKING:
    from rdkit import Chem

DEFAULT_AUTOBOX_PADDING = 4.0

#
# A conservative, real-covalent-bond-distance upper bound (Angstrom),
# covering every common single bond up to C-I (~2.15 A) with margin --
# used only for a coordinate-only, geometry-based CONNECTED-COMPONENT
# check (salt/disconnected-fragment rejection) on formats with no real
# declared bonds (PDB/PDBQT). This is NOT bond-order inference (no
# single/double/aromatic assignment is ever made) -- only a binary
# "close enough to be one physical structure" adjacency test.
#
_COVALENT_DISTANCE_CUTOFF = 2.2


def _require_rdkit():
    try:
        from rdkit import Chem
    except ImportError as exc:
        raise DockingRunnerError(
            "RDKit is required to read an SDF/MOL2 reference ligand.",
            fix_suggestion=(
                "Install RDKit with 'conda install -c conda-forge rdkit' "
                "(or 'conda env create -f environment-docking.yml'), then "
                "re-run this command."
            ),
        ) from exc
    return Chem


def _reject_if_nonfinite(coords: list[tuple[float, float, float]], path: Path) -> None:
    import math

    if not coords:
        raise DockingRunnerError(f"'{path}' carries no atom coordinates.")
    for x, y, z in coords:
        if any(math.isnan(v) or math.isinf(v) for v in (x, y, z)):
            raise DockingRunnerError(f"'{path}' carries a non-finite coordinate.")


def _connected_components_by_distance(coords: list[tuple[float, float, float]]) -> int:
    """
    Single-linkage clustering by a fixed covalent-bond-distance cutoff
    -- a coordinate-only fallback connectivity check for formats with
    no declared bonds (PDB/PDBQT). O(n^2), fine for one reference
    ligand (never a receptor-scale structure).
    """

    n = len(coords)
    parent = list(range(n))

    def find(i: int) -> int:
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    def union(i: int, j: int) -> None:
        ri, rj = find(i), find(j)
        if ri != rj:
            parent[ri] = rj

    cutoff_sq = _COVALENT_DISTANCE_CUTOFF ** 2
    for i in range(n):
        xi, yi, zi = coords[i]
        for j in range(i + 1, n):
            xj, yj, zj = coords[j]
            dist_sq = (xi - xj) ** 2 + (yi - yj) ** 2 + (zi - zj) ** 2
            if dist_sq <= cutoff_sq:
                union(i, j)

    return len({find(i) for i in range(n)})


# ==========================================================
# Per-format coordinate readers
# ==========================================================


def _read_sdf_coordinates(path: Path) -> list[tuple[float, float, float]]:
    Chem = _require_rdkit()
    supplier = Chem.SDMolSupplier(str(path), sanitize=False, removeHs=False)
    mols = [mol for mol in supplier if mol is not None]

    if len(mols) == 0:
        raise DockingRunnerError(f"'{path}' carries no parseable SDF record.")
    if len(mols) > 1:
        raise DockingRunnerError(
            f"'{path}' carries {len(mols)} SDF records -- a reference "
            "ligand for autobox must be exactly one structure."
        )

    mol = mols[0]
    if mol.GetNumConformers() == 0 or not mol.GetConformer().Is3D():
        raise DockingRunnerError(
            f"'{path}' carries no real 3D conformer -- a 2D/no-coordinate "
            "structure is rejected outright for autobox. A freshly-"
            "embedded conformer is never generated here to invent "
            "binding-site coordinates that have no relationship to a "
            "real physical binding site."
        )

    frags = Chem.GetMolFrags(mol, asMols=False, sanitizeFrags=False)
    if len(frags) > 1:
        raise DockingRunnerError(
            f"'{path}' carries {len(frags)} disconnected fragments (a "
            "salt) -- rejected outright for autobox; a reference ligand "
            "must be a single connected structure (DD-045)."
        )

    conf = mol.GetConformer()
    coords = [tuple(conf.GetAtomPosition(i)) for i in range(mol.GetNumAtoms())]
    _reject_if_nonfinite(coords, path)
    return coords


def _read_mol2_coordinates(path: Path) -> list[tuple[float, float, float]]:
    from .ligand_preparer import _count_mol2_records

    record_count = _count_mol2_records(path)
    if record_count == 0:
        raise DockingRunnerError(f"'{path}' carries no '@<TRIPOS>MOLECULE' record.")
    if record_count > 1:
        raise DockingRunnerError(
            f"'{path}' carries {record_count} MOL2 records -- a reference "
            "ligand for autobox must be exactly one structure."
        )

    Chem = _require_rdkit()
    mol = Chem.MolFromMol2File(str(path), sanitize=False, removeHs=False)
    if mol is None:
        raise DockingRunnerError(f"Failed to parse MOL2 reference '{path}'.")
    if mol.GetNumConformers() == 0 or not mol.GetConformer().Is3D():
        raise DockingRunnerError(f"'{path}' carries no real 3D conformer.")

    frags = Chem.GetMolFrags(mol, asMols=False, sanitizeFrags=False)
    if len(frags) > 1:
        raise DockingRunnerError(
            f"'{path}' carries {len(frags)} disconnected fragments (a "
            "salt) -- rejected outright for autobox (DD-045)."
        )

    conf = mol.GetConformer()
    coords = [tuple(conf.GetAtomPosition(i)) for i in range(mol.GetNumAtoms())]
    _reject_if_nonfinite(coords, path)
    return coords


def _read_pdb_or_pdbqt_coordinates(path: Path) -> list[tuple[float, float, float]]:
    """
    A small, dedicated fixed-column reader -- never routed through
    Meeko (which hard-fails on an unannotated PDBQT) or RDKit's own
    PDB/PDBQT readers (unreliable for PDBQT specifically). Rejects
    more than one real `MODEL` block (a reference must be exactly one
    structure/pose), and any HETATM/ATOM record with non-finite
    coordinates.
    """

    coords: list[tuple[float, float, float]] = []
    model_count = 0
    in_first_model_or_no_model = True

    with path.open("r", encoding="utf-8", errors="ignore") as handle:
        for line in handle:
            record = line[:6].strip()
            if record == "MODEL":
                model_count += 1
                in_first_model_or_no_model = model_count == 1
                continue
            if record == "ENDMDL":
                continue
            if record in (PDB_ATOM_RECORD, PDB_HETATM_RECORD) and in_first_model_or_no_model:
                try:
                    x = float(line[PDB_X])
                    y = float(line[PDB_Y])
                    z = float(line[PDB_Z])
                except ValueError:
                    raise DockingRunnerError(
                        f"'{path}' carries a malformed/non-numeric coordinate."
                    )
                coords.append((x, y, z))

    if model_count > 1:
        raise DockingRunnerError(
            f"'{path}' carries {model_count} MODEL records -- a reference "
            "ligand for autobox must be exactly one structure/pose."
        )

    _reject_if_nonfinite(coords, path)

    n_components = _connected_components_by_distance(coords)
    if n_components > 1:
        raise DockingRunnerError(
            f"'{path}' carries {n_components} geometrically disconnected "
            "fragments (a salt) -- rejected outright for autobox (DD-045)."
        )

    return coords


def read_reference_coordinates(path: Path) -> list[tuple[float, float, float]]:
    """
    One dispatch point: real 3D SDF/MOL2 (via RDKit), real PDB/PDBQT
    (via the dedicated column reader, including an UNANNOTATED PDBQT),
    or an explicit rejection for anything else (SMILES/`.smi`/2D-only
    input -- coordinates are never invented).
    """

    path = Path(path)
    #
    # DD-060B: a missing/typo'd `autobox_ligand` path previously reached
    # one of the format-specific readers' raw `open()` calls below and
    # raised an unhandled `FileNotFoundError`/`PermissionError` -- the
    # same bug class as `_compute_receptor_centroid`'s own missing-
    # receptor case (run_engine.py), fixed the same way: checked once,
    # here, at this shared dispatch point, before any format-specific
    # reader runs.
    #
    if not path.exists():
        raise DockingRunnerError(
            f"Reference ligand (autobox) not found: '{path}'.",
            fix_suggestion="Check the path is correct and the file exists.",
        )
    if not path.is_file():
        raise DockingRunnerError(
            f"Reference ligand (autobox) path is not a file: '{path}'.",
            fix_suggestion="Point 'autobox_ligand' at a FILE, not a directory.",
        )
    if not os.access(path, os.R_OK):
        raise DockingRunnerError(
            f"Reference ligand (autobox) exists but is not readable "
            f"(permission denied): '{path}'.",
            fix_suggestion=f"Check its read permissions, e.g. `chmod +r '{path}'`.",
        )

    suffix = path.suffix.lower()

    if suffix in (SDF_EXTENSION, SD_EXTENSION):
        return _read_sdf_coordinates(path)
    if suffix == MOL2_EXTENSION:
        return _read_mol2_coordinates(path)
    if suffix in (PDB_EXTENSION, PDBQT_EXTENSION):
        return _read_pdb_or_pdbqt_coordinates(path)
    if suffix in SMI_LIGAND_EXTENSIONS:
        raise DockingRunnerError(
            f"'{path}' is a SMILES/2D-only reference -- rejected outright "
            "for autobox. A freshly-embedded 3D conformer would have no "
            "relationship to a real physical binding site and is never "
            "generated for this purpose."
        )

    raise DockingRunnerError(f"Unsupported reference-ligand format '{suffix}' for autobox.")


# ==========================================================
# Autobox computation
# ==========================================================


def _box_from_coordinates(
    coords: list[tuple[float, float, float]], *, padding: float,
) -> tuple[tuple[float, float, float], tuple[float, float, float]]:
    """
    The pure center/size math, factored out of `compute_reference_autobox`
    (DD-054D) so a second coordinate SOURCE -- a receptor's own
    co-crystallized ligand, `receptor_ligand_extraction.py` -- can reuse
    the identical, already-validated algorithm without a second
    implementation. Returns `(center, size)`; callers attach their own
    `BoxProvenance`.
    """

    xs = [c[0] for c in coords]
    ys = [c[1] for c in coords]
    zs = [c[2] for c in coords]

    #
    # Axis-aligned coordinate bounding box. Center = per-axis extrema
    # MIDPOINT (min_i+max_i)/2 -- NEVER the centroid (arithmetic mean).
    # Centroid was audited and rejected: real comparison against Smina
    # `--autobox_ligand`/`--autobox_add` and Meeko `--box_enveloping`
    # showed the extrema midpoint is what both real, independent tools
    # actually compute, and that centroid gives a measurably different
    # point (~0.3-0.5 A off, real CID 3152 measurement) for any
    # non-symmetric real ligand conformer -- see EV-BOX-002.
    #
    center = (
        (min(xs) + max(xs)) / 2.0,
        (min(ys) + max(ys)) / 2.0,
        (min(zs) + max(zs)) / 2.0,
    )
    #
    # Size = per-axis extent (max_i - min_i) + 2*padding (padding
    # applied to both sides of each axis). Same real EV-BOX-002
    # comparison confirmed this formula, with all atoms including
    # hydrogens (not heavy-atom-only, which was found to diverge from
    # both real reference tools). `DockingBox.__post_init__` then
    # validates the result against the real, evidence-backed
    # [MIN_BOX_DIMENSION, MAX_BOX_DIMENSION] safety bounds -- an
    # out-of-range box is a hard error here too, never silently
    # clamped to fit.
    #
    size = (
        (max(xs) - min(xs)) + 2 * padding,
        (max(ys) - min(ys)) + 2 * padding,
        (max(zs) - min(zs)) + 2 * padding,
    )
    return center, size


def compute_reference_autobox(
    path: Path, *, padding: float = DEFAULT_AUTOBOX_PADDING,
) -> DockingBox:
    """
    The one function that turns a real, separate reference-ligand file
    into a `DockingBox`, with full `BoxProvenance` attached. See
    `receptor_ligand_extraction.py` for the DD-054D sibling that
    computes the same kind of box from a receptor's OWN co-crystallized
    ligand instead, via the shared `_box_from_coordinates` above.
    """

    path = Path(path)
    coords = read_reference_coordinates(path)
    center, size = _box_from_coordinates(coords, padding=padding)

    provenance = BoxProvenance(
        mode="reference_ligand",
        reference_path=path,
        reference_format=path.suffix.lower(),
        padding=padding,
        atom_count=len(coords),
        computed_center=center,
        computed_size=size,
        site_mapper=None,  # rDock's real choice lives on PreparedReceptor.site_mapper instead; see BoxProvenance's own docstring
    )

    return DockingBox(center=center, size=size, provenance=provenance)


# ======================================================================
# F-20 / DD-256: the resolved box must overlap the receptor
# ======================================================================
#
# Every box source (explicit centre, receptor-centroid default,
# reference ligand, binding-site residues, receptor-embedded ligand)
# can yield a box that encloses no receptor: most easily a reference
# ligand file that carries a real 3D conformer but not a POSE (an RCSB
# "ideal" / CCD SDF, a freshly embedded conformer), which sits near the
# origin. The box-size range check in DockingBox cannot see that, and
# the docking engine happily scores poses in solvent. Refused, not
# warned: a pose in empty space is a wrong result that otherwise reaches
# PLIP and ranking whenever no score gate happens to be on.
#
# Threshold, measured (DD-256): the observed F-20 box grazed ONE surface
# atom at its corner, so "zero atoms" would not have caught it; the
# smallest legitimate boxes measured were an 8 A cube in a real pocket
# (12 and 14 heavy atoms, cid3152 and T4L/JZ4) and a 10x10x8 A
# receptor-embedded autobox (27). 5 sits clear of both. Heavy atoms only,
# so the verdict does not depend on the receptor's protonation history.
#
MIN_RECEPTOR_HEAVY_ATOMS_IN_BOX = 5

# Hydrogen tokens in columns 77-78: PDB element 'H'/'D', AutoDock PDBQT
# types 'HD' (donor H) and 'HS'. Every other PDBQT type (A, C, N, NA, OA,
# SA, ...) is a heavy atom.
_HYDROGEN_ELEMENT_TOKENS = frozenset({"H", "D", "HD", "HS"})


def _is_hydrogen_record(line: str) -> bool:
    token = line[PDB_ELEMENT].strip().upper()
    if token:
        return token in _HYDROGEN_ELEMENT_TOKENS
    # No element column: same atom-name fallback as compute_residue_autobox.
    return line[12:16].strip().lstrip("0123456789")[:1].upper() == "H"


def _read_receptor_heavy_atom_coordinates(receptor: Path) -> list[tuple[float, float, float]]:
    """Heavy-atom ATOM/HETATM coordinates of a PDB or PDBQT receptor, first MODEL only."""

    coords: list[tuple[float, float, float]] = []
    model_count = 0
    with receptor.open("r", encoding="utf-8", errors="ignore") as handle:
        for line in handle:
            record = line[:6].strip()
            if record == "MODEL":
                model_count += 1
                if model_count > 1:
                    break
                continue
            if record not in (PDB_ATOM_RECORD, PDB_HETATM_RECORD):
                continue
            if _is_hydrogen_record(line):
                continue
            try:
                coords.append((float(line[PDB_X]), float(line[PDB_Y]), float(line[PDB_Z])))
            except ValueError:
                continue
    return coords


def _overlap_fix_suggestion(box: DockingBox) -> str:
    """Review of 2026-11-12 (F11): talk about a reference ligand only when the box came from one."""

    provenance = box.provenance
    if provenance is None or provenance.mode == "explicit":
        return (
            "Give a --box-center (docking.box.center) inside the receptor extent shown above, in the "
            "receptor file's own coordinate frame; or define the site with docking.box.autobox_residues "
            "or --autobox-receptor."
        )
    return (
        "A reference ligand must carry coordinates in the receptor's own "
        "frame (e.g. the co-crystallized ligand extracted from the same "
        "PDB entry); an RCSB 'ideal'/CCD SDF or an embedded conformer sits "
        "near the origin and is not a pose. Otherwise define the site with "
        "docking.box.autobox_residues, --autobox-receptor, or an explicit "
        "--box-center inside the receptor extent shown above."
    )


def require_box_encloses_receptor(
    box: DockingBox,
    receptor: Path,
    *,
    source: str,
    minimum: int = MIN_RECEPTOR_HEAVY_ATOMS_IN_BOX,
) -> int:
    """
    Refuse a docking box that does not overlap the receptor (F-20,
    DD-256). Counts receptor heavy atoms inside the WHOLE box (inclusive,
    axis-aligned) and raises `DockingRunnerError` below `minimum`.
    Returns the count otherwise. `source` names where the box came from,
    for the error message only.
    """

    import math

    receptor = Path(receptor)
    if not receptor.is_file():
        raise DockingRunnerError(
            f"Receptor '{receptor}' does not exist or is not a file -- cannot "
            "check that the docking box overlaps it.",
            fix_suggestion="Check the receptor path.",
        )

    coords = _read_receptor_heavy_atom_coordinates(receptor)
    if not coords:
        raise DockingRunnerError(
            f"Receptor '{receptor}' carries no parseable heavy-atom ATOM/HETATM "
            "records -- cannot check that the docking box overlaps it.",
        )

    lo = [box.center[i] - box.size[i] / 2.0 for i in range(3)]
    hi = [box.center[i] + box.size[i] / 2.0 for i in range(3)]
    inside = sum(
        1 for c in coords if all(lo[i] <= c[i] <= hi[i] for i in range(3))
    )
    if inside >= minimum:
        return inside

    ext_lo = [min(c[i] for c in coords) for i in range(3)]
    ext_hi = [max(c[i] for c in coords) for i in range(3)]
    nearest = min(math.dist(box.center, c) for c in coords)
    cx, cy, cz = box.center
    sx, sy, sz = box.size
    raise DockingRunnerError(
        f"The docking box encloses {inside} receptor heavy atom(s) (minimum "
        f"{minimum}): it does not overlap the receptor, so docking would "
        "search empty space and every pose and score it produced would be "
        "meaningless.",
        fix_suggestion=_overlap_fix_suggestion(box),
        expected=(
            f"a box overlapping receptor '{receptor}', whose heavy atoms span "
            f"x {ext_lo[0]:.1f}..{ext_hi[0]:.1f}, y {ext_lo[1]:.1f}..{ext_hi[1]:.1f}, "
            f"z {ext_lo[2]:.1f}..{ext_hi[2]:.1f} A"
        ),
        found=(
            f"box centre ({cx:.2f}, {cy:.2f}, {cz:.2f}) size ({sx:.1f}, {sy:.1f}, "
            f"{sz:.1f}) A from {source}; nearest receptor heavy atom is "
            f"{nearest:.1f} A from the box centre"
        ),
    )


# ======================================================================
# DD-128: binding-site-residue autobox
# ======================================================================
#
# Papers describe a docking site by residue, not by coordinate --
# "docking was centred on His41, Cys145 and Glu166" -- so a user
# reproducing published work has residue identities, no reference
# ligand, and no numbers. Before this mode the only route was to open a
# viewer, pick atoms by hand and transcribe a centre, which is laborious
# and, worse, unrecorded: the resulting box carried no link back to the
# residues that motivated it.
#
# This introduces NO new box mathematics. It selects atoms and hands
# them to `_box_from_coordinates` above, exactly as the reference-ligand
# and receptor-ligand modes already do. That matters beyond tidiness: a
# proposal for this feature suggested computing a centroid of the
# selected residues and padding it, which is wrong in a way that fails
# silently -- a centroid box can place the very residues that defined it
# outside the search space, and nothing about the resulting run says so.
# Per-axis extrema plus padding is the only construction that guarantees
# the selection is enclosed.
#

_RESIDUE_TOKEN_HELP = (
    "Expected 'CHAIN:RESNUM' (e.g. 'A:41') or 'CHAIN:RESNAMENUM' "
    "(e.g. 'A:HIS41'); an insertion code follows the number "
    "('H:TRP60D'), and a number without one names the residue with a blank "
    "code only. The chain is required: a bare residue number is "
    "ambiguous in any multi-chain structure, where the same number "
    "usually exists in every copy."
)


_RESIDUE_BODY = re.compile(
    r"^(?:(?P<name>[A-Za-z0-9]*?[A-Za-z][A-Za-z0-9]*?))?(?P<num>-?\d+)(?P<icode>[A-Za-z])?$"
)


def _parse_residue_token(token: str) -> tuple[str, Optional[str], int, str]:
    """
    Parse one binding-site residue selector into
    `(chain, resname_or_None, resnum, insertion_code)`.

    The insertion code is `""` when the selector names none. DD-352: a
    residue is identified by number AND insertion code, so `H:60` is the
    residue with a blank code only and `H:TRP60D` is residue 60, code D.
    Before DD-352 the code was ignored, so `H:60` on an insertion-coded
    receptor silently selected every residue sharing the number.

    Chain-qualified only, deliberately. DD-128 considered accepting a
    bare number and resolving it when unique; that shorthand is rejected
    here because a bare number carries no self-check -- unlike a residue
    NAME, a mistyped number almost always still resolves to some real
    residue, so the error surfaces as a silently misplaced box rather
    than as a failure.
    """

    raw = str(token).strip()
    if not raw:
        raise DockingRunnerError(f"Empty binding-site residue selector. {_RESIDUE_TOKEN_HELP}")
    if ":" not in raw:
        raise DockingRunnerError(
            f"Binding-site residue '{raw}' is not chain-qualified. {_RESIDUE_TOKEN_HELP}"
        )

    chain, _, rest = raw.partition(":")
    chain = chain.strip()
    rest = rest.strip()
    if not chain or not rest:
        raise DockingRunnerError(
            f"Binding-site residue '{raw}' is malformed. {_RESIDUE_TOKEN_HELP}"
        )

    match = _RESIDUE_BODY.match(rest)
    if match is None:
        raise DockingRunnerError(
            f"Binding-site residue '{raw}' is malformed. {_RESIDUE_TOKEN_HELP}"
        )
    resname = (match.group("name") or "").upper() or None
    icode = (match.group("icode") or "").upper()
    return chain, resname, int(match.group("num")), icode


def compute_residue_autobox(
    receptor: Path, residues, *, padding: float = DEFAULT_AUTOBOX_PADDING,
) -> DockingBox:
    """
    Build a `DockingBox` enclosing the named binding-site residues of
    `receptor`, with full `BoxProvenance` attached.

    Heavy atoms only. Hydrogens are excluded because their presence
    depends on the protonation state the receptor happens to carry, so
    including them would make the box depend on preparation history
    rather than on the residues the user named.
    """

    receptor = Path(receptor)
    if not receptor.exists():
        raise DockingRunnerError(f"Receptor '{receptor}' does not exist.")

    wanted: dict[tuple[str, int, str], Optional[str]] = {}
    ordered: list[str] = []
    for token in residues:
        chain, resname, resnum, icode = _parse_residue_token(token)
        key = (chain, resnum, icode)
        if key in wanted:
            # Duplicate selectors are a copy-paste artefact, not an
            # error -- the box is a set operation, so naming a residue
            # twice cannot change the answer.
            continue
        wanted[key] = resname
        ordered.append(f"{chain}:{resname or ''}{resnum}{icode}")

    if not wanted:
        raise DockingRunnerError(
            "No binding-site residues given for the residue autobox mode."
        )

    coords: list[tuple[float, float, float]] = []
    seen: set[tuple[str, int, str]] = set()
    mismatched: list[str] = []

    with receptor.open("r", encoding="utf-8", errors="ignore") as handle:
        for line in handle:
            if line[:6].strip() not in (PDB_ATOM_RECORD, PDB_HETATM_RECORD):
                continue
            chain = line[PDB_CHAIN_ID].strip()
            try:
                resnum = int(line[PDB_RES_ID])
            except ValueError:
                continue
            key = (chain, resnum, line[PDB_INSERTION].strip().upper())
            if key not in wanted:
                continue

            expected_name = wanted[key]
            actual_name = line[PDB_RES_NAME].strip().upper()
            if expected_name is not None and actual_name != expected_name:
                label = f"{chain}:{expected_name}{resnum}{key[2]} (found {actual_name})"
                if label not in mismatched:
                    mismatched.append(label)
                continue

            element = line[PDB_ELEMENT].strip().upper()
            if element == "H" or (not element and line[12:16].strip()[:1] == "H"):
                continue
            try:
                coords.append((float(line[PDB_X]), float(line[PDB_Y]), float(line[PDB_Z])))
            except ValueError:
                raise DockingRunnerError(
                    f"Receptor '{receptor}' carries a malformed coordinate for "
                    f"residue {chain}:{resnum}{key[2]}."
                )
            seen.add(key)

    if mismatched:
        raise DockingRunnerError(
            "Binding-site residue name does not match the receptor: "
            + "; ".join(mismatched)
            + ". Give the number alone (e.g. 'A:41') if you are unsure of the name."
        )

    missing = [
        f"{chain}:{wanted[(chain, num, ic)] or ''}{num}{ic}"
        for (chain, num, ic) in wanted
        if (chain, num, ic) not in seen
    ]
    if missing:
        raise DockingRunnerError(
            f"Binding-site residue(s) not found in '{receptor}': "
            + ", ".join(sorted(missing))
            + ". Check the chain identifier -- a residue number that exists in "
            "one chain is often absent from another."
        )

    _reject_if_nonfinite(coords, receptor)
    center, size = _box_from_coordinates(coords, padding=padding)

    provenance = BoxProvenance(
        mode="binding_site_residues",
        reference_path=receptor,
        reference_format=receptor.suffix.lower(),
        padding=padding,
        atom_count=len(coords),
        computed_center=center,
        computed_size=size,
        site_mapper=None,
        residues=tuple(ordered),
    )

    return DockingBox(center=center, size=size, provenance=provenance)
