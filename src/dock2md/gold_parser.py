"""
gold_parser.py

Native CCDC GOLD docking-output parsing (DD-096).

This is NOT a docking-execution layer -- no `gold_auto`/GOLD binary is
ever invoked here, only pre-existing output is read, the same boundary
GNINA/rDock/AutoDock4/Glide already establish. GOLD is licensed,
GUI-oriented CCDC software; Dock2MD ingests its results the same way
it already ingests Schrodinger Glide's.

Real-fixture-audited facts this module encodes directly (real GOLD
5.3.0 self-run, PubChem CID 3152, `gold_fitfunc_path = plp` /
ChemPLP -- see docs/DESIGN_DECISIONS.md DD-096 for the full
investigation):

* GOLD writes one pose per PHYSICAL FILE
  (`gold_soln_<ligand-stem>_m<mol>_<solution>.sdf`), the mirror image
  of every other file-backed adapter (Vina/Smina/GNINA/rDock/
  AutoDock4), which hold every pose of a compound inside ONE file.
  `.lnk` files (Windows binary shell shortcuts GOLD's own GUI writes
  alongside the SDFs) are never matched by discovery and never
  depended on -- not portable, not needed.
* The scoring function actually used is NEVER hardcoded. Every pose
  SDF carries a self-describing SD property tag of the shape
  `Gold.<X>.Fitness` (confirmed real: `Gold.PLP.Fitness = 38.8441`).
  `X` is discovered by regex, becomes `DockingScore.name` -- this is
  the entire mechanism by which GoldScore/ChemScore/ASP output would
  be supported too, WITHOUT a code change, provided (unconfirmed,
  inferred from CCDC's consistent tag-naming convention -- no real
  sample of these three exists yet) they follow the same convention.
* GOLD's fitness functions are all GA-MAXIMIZED by construction
  (confirmed for PLP: rank 1 is the pose with the numerically HIGHEST
  score, 38.84 > 37.48 > ... > 25.33) -- `ScoreDirection.HIGHER_IS_BETTER`
  is used for every GOLD scoring function, not just PLP, since this
  follows from GOLD's own genetic-algorithm architecture (fitness is
  always maximized), not from PLP's specific chemistry.
* Raw filename/solution order is NOT rank order -- confirmed real:
  `gold_soln_..._m1_4.sdf` (GOLD's own original solution index 4) is
  actually rank 2 by score; solution index 1 landing on rank 1 is
  coincidental, not structural (cross-checked against the real `.rnk`
  file's own out-of-numeric-order Mol No column). The same lesson
  already frozen for GNINA/AutoDock4 -- rank is ALWAYS computed by
  sorting the primary score, never trusted from any file-order
  artifact (filename, directory listing, `.lnk` shortcuts).
* `Gold.PLP.part.hbond`, `Gold.PLP.Chemscore.Hbond`, etc. are real
  decomposition sub-terms of the ONE selected fitness function's own
  breakdown -- conceptually distinct from a genuinely different
  scoring function being reported alongside the primary one (GOLD's
  separate rescoring feature, real but unimplemented here -- no real
  multi-function sample exists). Both kinds of extra data land in
  `DockingScoreRecord.raw_scores`, audit-only, distinguished by key
  convention: a bare `<prefix>.<term>` key (e.g. `PLP.part.hbond`) is
  a decomposition component of the primary score; an `alt_score:<name>`
  key (e.g. `alt_score:GoldScore`) would be a complete alternative
  scoring function from GOLD's rescoring feature, captured for real by
  the same unmodified `Gold.<X>.Fitness` scan (not artificially
  collapsed to "first match only") if it is ever present -- today,
  on every real sample seen, there is exactly one, so this case is
  untested, not hardcoded-absent.
* `Gold.Version` (real, per-pose: `5.3.0`) supplies `engine_version`
  directly -- no external lookup, no binary probe (GOLD is never
  invoked by Dock2MD to query its own version).
* Real GOLD pose SDFs pass through the ORIGINAL input ligand's own SD
  properties unchanged (confirmed: `PUBCHEM_COMPOUND_CID` from the
  PubChem-sourced input SDF is still present in every GOLD-written
  pose file) -- not relied upon for identity here (filename-based
  identity, `CompoundIdentity.from_docking_filename`, already works
  and stays the one identity mechanism every other engine uses), but
  available as a real cross-check if ever needed.

Honesty clause (frozen wording, DD-096): Dock2MD does not claim to
"support all GOLD scoring functions." Scoring-function discovery is
generic; validated with real ChemPLP output; other scoring functions
are expected to follow the same `Gold.<X>.Fitness` convention but have
not been empirically verified against a real sample.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import logging
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Optional

from .docking_scores import DockingScoreRecord, ScoreScanFailure
from .exceptions import DockingScoreError, FileParsingError
from .models import Atom, DockingPose, DockingScore, Ligand, ScoreDirection
from .parser import CompoundIdentity
from .rdkit_utils import RDKitTopologyExtractor

logger = logging.getLogger(__name__)

SCORE_SOURCE_GOLD_SDF = "gold_sdf"

# gold_soln_<ligand-stem>_m<mol-index>_<solution-index>.sdf -- GOLD's
# own fixed output-filename convention (confirmed real, DD-096).
_GOLD_FILENAME_RE = re.compile(r"^gold_soln_(?P<compound>.+)_m(?P<mol>\d+)_(?P<solution>\d+)$")

# Gold.<X>.Fitness -- the one self-describing tag this whole module is
# built around discovering, never enumerating.
_FITNESS_TAG_RE = re.compile(r"^Gold\.(\w+)\.Fitness$")
_VERSION_TAG = "Gold.Version"
_GOLD_PREFIX = "Gold."


def discover_gold_files(path: Path) -> list[Path]:
    """
    Deterministic `gold_soln_*.sdf` discovery -- sorted, mirroring
    every other engine's discovery convention. `.lnk` shortcut files
    and every other real GOLD job byproduct (`.mol2`, `.log`, `.rnk`,
    `bestranking.lst`, `gold.conf`, ...) are never matched -- only the
    real per-pose SDFs this module actually parses.
    """

    path = Path(path)
    if path.is_file():
        return [path] if _GOLD_FILENAME_RE.match(path.stem) else []
    return sorted(path.rglob("gold_soln_*.sdf"))


def _parse_filename(path: Path) -> tuple[str, int, int]:
    match = _GOLD_FILENAME_RE.match(path.stem)
    if match is None:
        raise DockingScoreError(
            f"'{path}': filename does not match GOLD's own "
            "'gold_soln_<ligand>_m<N>_<solution>.sdf' convention."
        )
    identity = CompoundIdentity.from_docking_filename(match.group("compound"))
    return identity, int(match.group("mol")), int(match.group("solution"))


@dataclass(frozen=True, slots=True)
class _GoldPoseData:
    path: Path
    identity: str
    mol_index: int
    solution_index: int
    primary_name: str
    primary_property: str
    primary_value: float
    engine_version: Optional[str]
    raw_scores: dict[str, float] = field(default_factory=dict)
    mol: Any = None


def _select_primary(
    fitness: dict[str, float], path: Path, primary_score: Optional[str],
) -> tuple[str, float]:
    if primary_score is not None:
        if primary_score not in fitness:
            raise DockingScoreError(
                f"'{path}': requested primary score '{primary_score}' not "
                f"found -- this file's own 'Gold.<X>.Fitness' tag(s): "
                f"{sorted(fitness)}."
            )
        return primary_score, fitness[primary_score]

    if len(fitness) == 1:
        (name, value), = fitness.items()
        return name, value

    raise DockingScoreError(
        f"'{path}': more than one 'Gold.<X>.Fitness' tag found "
        f"({sorted(fitness)}) -- this looks like GOLD's rescoring "
        "feature was used. Pass an explicit primary_score to "
        "disambiguate which one Dock2MD should rank by."
    )


def _load_gold_pose(path: Path, primary_score: Optional[str] = None) -> _GoldPoseData:
    """
    Parses one real `gold_soln_*.sdf` file -- exactly one molecule
    (one pose) is expected; more or fewer is a real parsing failure,
    not a silently-tolerated shape.
    """

    from rdkit import Chem

    try:
        supplier = Chem.SDMolSupplier(str(path), removeHs=False)
        mols = [m for m in supplier]
    except OSError as exc:
        raise FileParsingError(f"'{path}': not a readable SD file ({exc}).") from exc

    if len(mols) != 1 or mols[0] is None:
        raise FileParsingError(
            f"'{path}': expected exactly one molecule (GOLD writes one "
            f"pose per file), found {len(mols)}."
        )
    mol = mols[0]

    identity, mol_index, solution_index = _parse_filename(path)
    if mol_index != 1:
        raise DockingScoreError(
            f"'{path}': molecule index {mol_index} -- multi-molecule "
            "GOLD ligand-data-file batches are not supported (DD-096), "
            "matching this project's existing single-compound-per-run "
            "scope elsewhere (e.g. DD-090's CHARMM-GUI multi-ligand "
            "refusal)."
        )

    fitness: dict[str, float] = {}
    raw_scores: dict[str, float] = {}
    engine_version: Optional[str] = None

    for prop in mol.GetPropNames():
        if prop == _VERSION_TAG:
            engine_version = mol.GetProp(prop).strip()
            continue
        fitness_match = _FITNESS_TAG_RE.match(prop)
        if fitness_match is not None:
            try:
                fitness[fitness_match.group(1)] = float(mol.GetProp(prop))
            except ValueError:
                # Issue #566: the fitness tag is the ranking key. Dropping a malformed one could leave a
                # different tag as the only (or the primary) score and rank by the wrong function, so it
                # is a refusal that names the tag. (The other Gold.* tags below legitimately include
                # non-numeric ones and stay excluded silently.)
                raise DockingScoreError(
                    f"'{path}': the '{prop}' tag has the value {mol.GetProp(prop)!r}, which is not a number."
                ) from None
            continue
        if prop.startswith(_GOLD_PREFIX):
            try:
                raw_scores[prop[len(_GOLD_PREFIX):]] = float(mol.GetProp(prop))
            except ValueError:
                # Real non-numeric Gold.* tags exist (Gold.Id.Protein,
                # Gold.Protein.RotatedTorsions, ...) -- not scores,
                # silently excluded from raw_scores rather than
                # treated as a parse failure.
                pass

    if not fitness:
        raise DockingScoreError(
            f"'{path}': no 'Gold.<X>.Fitness' property found -- was "
            "'save_score_in_file = 1' set in gold.conf for this run?"
        )

    primary_name, primary_value = _select_primary(fitness, path, primary_score)
    primary_property = f"Gold.{primary_name}.Fitness"

    # The primary's own "<name>.Fitness" entry (already surfaced as
    # score/score_property) is removed from raw_scores to avoid
    # duplicating it; every OTHER complete Gold.<X>.Fitness tag found
    # (GOLD's real rescoring feature, no sample yet -- see module
    # docstring) is kept, distinguished from decomposition terms by
    # an "alt_score:" key prefix.
    raw_scores.pop(f"{primary_name}.Fitness", None)
    for other_name, other_value in fitness.items():
        if other_name == primary_name:
            continue
        raw_scores.pop(f"{other_name}.Fitness", None)
        raw_scores[f"alt_score:{other_name}"] = other_value

    return _GoldPoseData(
        path=path, identity=identity, mol_index=mol_index, solution_index=solution_index,
        primary_name=primary_name, primary_property=primary_property, primary_value=primary_value,
        engine_version=engine_version, raw_scores=raw_scores, mol=mol,
    )


def identify_gold_file(path: Path) -> str:
    identity, _mol_index, _solution_index = _parse_filename(Path(path))
    return identity


def _group_and_rank(
    paths: list[Path], primary_score: Optional[str],
) -> tuple[dict[tuple[int, Path], tuple[int, _GoldPoseData]], list[ScoreScanFailure]]:
    """
    Loads every file independently (one malformed file never stops the
    rest -- the same per-item fault isolation every other engine's
    scanner uses), groups the survivors by compound identity, then
    ranks EACH GROUP by its own primary score. Grouping (from the
    filename) and ranking (from the score) are deliberately two
    separate steps -- DD-096's own frozen rule: filename-pattern
    matching only ever establishes "these files belong to the same
    compound," it never supplies rank.

    Returns `{(original_index, path): (pose_number, pose_data)}` plus
    any per-file failures.
    """

    loaded: list[tuple[int, Path, _GoldPoseData]] = []
    failures: list[ScoreScanFailure] = []

    for index, path in enumerate(paths):
        try:
            loaded.append((index, path, _load_gold_pose(path, primary_score)))
        except Exception as exc:
            failures.append(ScoreScanFailure(docking_file=path, message=str(exc)))
            logger.warning("GOLD score scan failed for '%s': %s", path, exc)

    groups: dict[tuple[str, int], list[tuple[int, Path, _GoldPoseData]]] = {}
    for index, path, pose_data in loaded:
        groups.setdefault((pose_data.identity, pose_data.mol_index), []).append((index, path, pose_data))

    ranked: dict[tuple[int, Path], tuple[int, _GoldPoseData]] = {}
    for members in groups.values():
        primary_names = {m[2].primary_name for m in members}
        if len(primary_names) > 1:
            for index, path, _pose_data in members:
                failures.append(ScoreScanFailure(
                    docking_file=path,
                    message=(
                        f"'{path}': sibling GOLD solution files for this "
                        f"compound disagree on primary scoring function "
                        f"({sorted(primary_names)}) -- refusing to rank "
                        "an inconsistent group."
                    ),
                ))
            continue

        ordered = sorted(members, key=lambda item: (-item[2].primary_value, item[0]))
        for rank, (index, path, pose_data) in enumerate(ordered, start=1):
            ranked[(index, path)] = (rank, pose_data)

    return ranked, failures


def scan_gold_scores(
    paths: list[Path], primary_score: Optional[str] = None,
) -> tuple[list[DockingScoreRecord], list[ScoreScanFailure]]:
    """
    Scans a batch of real `gold_soln_*.sdf` files (as returned by
    `discover_gold_files`), grouping by compound identity and ranking
    each group by its own primary `Gold.<X>.Fitness` score. Mirrors
    GNINA/rDock/AutoDock4's own "never trust file order" discipline,
    applied across sibling FILES instead of within one file (GOLD's
    real, novel output shape -- see module docstring).
    """

    ranked, failures = _group_and_rank(paths, primary_score)

    records: list[DockingScoreRecord] = []
    for (_index, path), (pose_number, pose_data) in ranked.items():
        records.append(DockingScoreRecord(
            identifier=pose_data.identity,
            docking_file=path,
            pose=pose_number,
            score=DockingScore(
                engine="gold", name=pose_data.primary_name, value=pose_data.primary_value,
                direction=ScoreDirection.HIGHER_IS_BETTER, units=None,
            ),
            score_source=SCORE_SOURCE_GOLD_SDF,
            score_property=pose_data.primary_property,
            engine_version=pose_data.engine_version,
            raw_scores=pose_data.raw_scores or None,
        ))

    return records, failures


def _atoms_from_mol(mol) -> list[Atom]:
    conformer = mol.GetConformer()
    return [
        Atom(
            index=i + 1, name=f"{atom.GetSymbol()}{i + 1}", element=atom.GetSymbol(),
            residue_name="LIG", residue_index=1, chain_id="L",
            x=conformer.GetAtomPosition(i).x, y=conformer.GetAtomPosition(i).y,
            z=conformer.GetAtomPosition(i).z, occupancy=1.00, bfactor=0.00,
            charge=float(atom.GetFormalCharge()), record_type="HETATM",
            name_is_synthetic=True,
        )
        for i, atom in enumerate(mol.GetAtoms())
    ]


def _build_chemistry_ligand(mol, path: Path, pose_number: int) -> Ligand:
    """
    GOLD's own SDF pose output carries complete bond-order/formal-
    charge chemistry (a real SD molblock, not a PDBQT ATOM-record
    format) -- reused directly, no `AddHs()` step (unlike rDock, GOLD's
    own output already includes explicit hydrogens, confirmed on the
    real fixture: the docked pose SDF's atom count matches the
    original all-hydrogen PubChem input).
    """

    atoms = _atoms_from_mol(mol)
    bonds = RDKitTopologyExtractor.extract_bonds(mol)

    from rdkit import Chem

    return Ligand(
        filename=path.name,
        name=f"{path.stem}_pose{pose_number}",
        rdkit_mol=mol,
        atoms=atoms,
        bonds=bonds,
        formal_charge=Chem.GetFormalCharge(mol),
        heavy_atom_count=mol.GetNumHeavyAtoms(),
        total_atom_count=mol.GetNumAtoms(),
    )


def parse_gold_pose(path: Path, pose_number: int, primary_score: Optional[str] = None) -> DockingPose:
    """
    Returns the pose at `path` -- since one GOLD solution file IS
    exactly one pose (no MODEL-seeking, unlike Vina/GNINA), this never
    needs to look past `path` itself; `pose_number` is stamped onto the
    returned `DockingPose` as given (the caller already resolved which
    physical file corresponds to that rank via `scan_gold_scores`).
    """

    pose_data = _load_gold_pose(Path(path), primary_score)
    atoms = _atoms_from_mol(pose_data.mol)
    chemistry = _build_chemistry_ligand(pose_data.mol, Path(path), pose_number)

    return DockingPose(
        pose_number=pose_number,
        atoms=atoms,
        score=DockingScore(
            engine="gold", name=pose_data.primary_name, value=pose_data.primary_value,
            direction=ScoreDirection.HIGHER_IS_BETTER, units=None,
        ),
        filename=Path(path).name,
        chemistry=chemistry,
    )
