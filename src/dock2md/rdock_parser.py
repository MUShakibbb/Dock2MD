"""
rdock_parser.py

Native rDock/rxDock multi-record SD/SDF docking-output parsing.

Real-fixture-audited facts this module encodes directly (real PDB
1YET/geldanamycin system, real rDock 2013.1 self-run -- see the
rDock/rxDock architecture-audit report):

* One output file may contain multiple poses of ONE compound, as
  separate `$$$$`-delimited SD records.
* Raw record order is NOT score/rank order -- confirmed empirically
  (5 poses from one real `rbdock -n 5` run were not score-sorted in
  file order). Rank must always be derived by sorting on the primary
  score, never trusted from file position.
* Classic rDock (bioconda `rdock` 2013.1) writes a plain `SCORE`
  SD-tag family; the actively-maintained rxDock fork writes a
  namespaced `rxdock.score` family instead -- these are NOT
  interchangeable tag names and must be detected, not assumed.
* `RI` (classic) / `rxdock.ri` (rxDock fork) is a run/seed identifier,
  NOT a pose-rank field -- confirmed empirically (its value is a large
  effectively-random number, unrelated to score order).
* Compound identity is recoverable from the molecule title (molblock
  header line, RDKit's `_Name`) and/or an explicit `Name` SD property
  -- both were present and identical in the real fixture.
* Native SD chemistry (bond order, aromaticity, formal charge) was
  empirically confirmed identical to the original reference ligand's
  chemistry for the real 1YET/geldanamycin system: same canonical
  SMILES (including stereodescriptors), same bond-order multiset, same
  formal charge, same heavy-atom count. This is ONE validated real
  system, not a general "rDock/rxDock output is always trustworthy
  chemistry" claim -- see docking_engine_adapter.py's
  `RDockEngineAdapter` docstring for the trust-boundary statement.
* rDock's own docked-ligand output carries POLAR explicit hydrogens
  only (confirmed via the real run's own log output) -- never a
  complete all-hydrogen representation. Missing (nonpolar) hydrogens
  are added via RDKit `AddHs(addCoords=True)`, which only fills in
  atoms lacking their full valence -- existing explicit atoms (heavy
  and the real polar hydrogens) and their real docked coordinates are
  left untouched, appended-to rather than replaced.

This is NOT a docking-execution layer (no `rbdock`/`rbcavity` is ever
invoked here) -- see `docking_engine_adapter.py`'s own module
docstring for that boundary, and DD-021 for why the two are kept
separate.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import logging
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from .constants import RDOCK_OUTPUT_EXTENSIONS
from .docking_scores import DockingScoreRecord, ScoreScanFailure
from .exceptions import DockingScoreError, FileParsingError
from .models import Atom, DockingPose, DockingScore, Ligand, ScoreDirection
from .rdkit_utils import RDKitTopologyExtractor

logger = logging.getLogger(__name__)

CLASSIC_SCORE_PROPERTY = "SCORE"
RXDOCK_SCORE_PROPERTY = "rxdock.score"

SCORE_SOURCE_RDOCK_SDF = "rdock_sdf"


def discover_rdock_files(path: Path) -> list[Path]:
    """
    Deterministic rDock/rxDock discovery -- sorted, mirroring
    `discover_pdbqt_files`'s convention exactly. Both `.sd` (rDock's
    own tools default to this) and `.sdf` are accepted as the same
    underlying MDL SD format.
    """

    files: set[Path] = set()
    for extension in RDOCK_OUTPUT_EXTENSIONS:
        files.update(path.rglob(f"*{extension}"))
    return sorted(files)


@dataclass(frozen=True, slots=True)
class _RankedRecord:
    pose_number: int
    record_index: int
    identifier: str
    score: DockingScore
    mol: Any  # rdkit.Chem.Mol -- not type-hinted to avoid a hard RDKit import at module load


def _detect_score(mol, path: Path, record_index: int) -> DockingScore:
    """
    Detects which of the two empirically observed score-tag families
    is present -- never assumes one. Raises `DockingScoreError`
    (never silently guesses) when neither family is present, both are
    present at once (ambiguous), or the value itself is blank/
    non-numeric/non-finite.
    """

    has_classic = mol.HasProp(CLASSIC_SCORE_PROPERTY)
    has_rxdock = mol.HasProp(RXDOCK_SCORE_PROPERTY)

    if has_classic and has_rxdock:
        raise DockingScoreError(
            f"'{path}' record {record_index}: both classic rDock "
            f"('{CLASSIC_SCORE_PROPERTY}') and rxDock "
            f"('{RXDOCK_SCORE_PROPERTY}') primary score properties are "
            "present in the same record -- ambiguous score-family; "
            "refusing to silently prefer one."
        )

    if has_classic:
        engine, score_name = "rdock", CLASSIC_SCORE_PROPERTY
        raw = mol.GetProp(CLASSIC_SCORE_PROPERTY)
    elif has_rxdock:
        engine, score_name = "rxdock", RXDOCK_SCORE_PROPERTY
        raw = mol.GetProp(RXDOCK_SCORE_PROPERTY)
    else:
        raise DockingScoreError(
            f"'{path}' record {record_index}: no supported primary score "
            f"property found (expected '{CLASSIC_SCORE_PROPERTY}' for "
            f"classic rDock or '{RXDOCK_SCORE_PROPERTY}' for rxDock)."
        )

    text = str(raw).strip()
    if not text:
        raise DockingScoreError(
            f"'{path}' record {record_index}: blank {score_name} value."
        )
    try:
        value = float(text)
    except ValueError:
        raise DockingScoreError(
            f"'{path}' record {record_index}: non-numeric {score_name} "
            f"value {raw!r}."
        )

    try:
        return DockingScore(
            engine=engine, name=score_name, value=value,
            #
            # Lower-is-better confirmed empirically for the real
            # 1YET/geldanamycin system (strongly negative scores for a
            # known real binder). Units left unset -- the audit found
            # no official evidence this scoring function's units are
            # physically meaningful kcal/mol, so `None` is used rather
            # than an unjustified claim.
            #
            direction=ScoreDirection.LOWER_IS_BETTER, units=None,
        )
    except ValueError as exc:
        raise DockingScoreError(
            f"'{path}' record {record_index}: {exc}"
        ) from exc


def _extract_identity(mol, path: Path, record_index: int) -> str:
    """
    Title (molblock header line, RDKit's `_Name`) and the explicit
    `Name` SD property are both legitimate identity sources (both were
    present and identical in the real audited fixture). If both are
    present and disagree, this raises rather than silently preferring
    one -- explicit ambiguity, never a guessed precedence.
    """

    title = mol.GetProp("_Name").strip() if mol.HasProp("_Name") else ""
    name_tag = mol.GetProp("Name").strip() if mol.HasProp("Name") else ""

    if title and name_tag:
        if title != name_tag:
            raise DockingScoreError(
                f"'{path}' record {record_index}: molecule title "
                f"('{title}') and 'Name' property ('{name_tag}') "
                "disagree -- ambiguous compound identity."
            )
        return title

    if title:
        return title
    if name_tag:
        return name_tag

    raise DockingScoreError(
        f"'{path}' record {record_index}: no compound identity "
        "recoverable (blank molecule title and no 'Name' property)."
    )


def _load_records(path: Path) -> list[tuple[int, Any]]:
    """
    Parses every record in one rDock/rxDock SD/SDF file. One malformed
    record fails the WHOLE file (not just that record): a multi-record
    rDock/rxDock output represents one compound's pose set, the same
    one-file-one-compound unit Vina/PDBQT discovery already assumes,
    so a corrupt record here is a corrupt candidate for that whole
    compound, not an independent partial result.
    """

    from rdkit import Chem

    supplier = Chem.SDMolSupplier(str(path), removeHs=False)
    records: list[tuple[int, Any]] = []

    for index, mol in enumerate(supplier):
        if mol is None:
            raise FileParsingError(
                f"'{path}': record {index} failed to parse "
                "(malformed molblock)."
            )
        records.append((index, mol))

    if not records:
        raise FileParsingError(f"'{path}': no valid molecule records found.")

    return records


def _rank_file(path: Path) -> list[_RankedRecord]:
    """
    The one deterministic ranking implementation -- used by
    `identify_rdock_file`, `scan_rdock_scores`, AND `parse_rdock_pose`,
    so all three can never disagree about what "pose N" means for a
    given file.

    Every record's identity and primary score are parsed first; then
    all records are sorted best-first (per the shared score direction)
    with ties broken by original record index (ascending) -- the
    smallest scientifically neutral tie-break, since no stronger
    native rank metadata exists (raw file order is proven not to be
    rank order, and `RI`/`rxdock.ri` is a run/seed identifier, not
    rank). Only THEN is pose_number 1..N assigned.

    Raises if the file contains more than one distinct compound
    identity: Dock2MD's downstream pipeline (candidate eligibility,
    directory matching, per-file identity resolution throughout
    `interactions_engine.py`) assumes one docking-result file is
    exactly one compound, the same assumption Vina/PDBQT discovery
    already relies on. Safely generalizing that assumption to a
    genuinely mixed-identity file would require rewriting that
    per-file assumption everywhere it appears -- out of scope for this
    checkpoint; failing explicitly here is the documented limitation.
    """

    records = _load_records(path)

    scored: list[tuple[int, str, DockingScore, Any]] = []
    identities: set[str] = set()

    for index, mol in records:
        identity = _extract_identity(mol, path, index)
        identities.add(identity)
        score = _detect_score(mol, path, index)
        scored.append((index, identity, score, mol))

    if len(identities) > 1:
        raise DockingScoreError(
            f"'{path}' contains {len(identities)} distinct compound "
            f"identities ({sorted(identities)}) in one file -- not "
            "supported. Dock2MD's pipeline assumes one docking-result "
            "file represents exactly one compound (the same "
            "assumption Vina/PDBQT discovery relies on). Split "
            "multi-compound rDock/rxDock output into one file per "
            "compound before use."
        )

    identifier = identities.pop()
    direction = scored[0][2].direction
    sign = 1.0 if direction == ScoreDirection.LOWER_IS_BETTER else -1.0

    ordered = sorted(scored, key=lambda item: (sign * item[2].value, item[0]))

    return [
        _RankedRecord(
            pose_number=rank, record_index=index, identifier=identifier,
            score=score, mol=mol,
        )
        for rank, (index, _identity, score, mol) in enumerate(ordered, start=1)
    ]


def identify_rdock_file(path: Path) -> str:
    return _rank_file(path)[0].identifier


def scan_rdock_scores(
    paths: list[Path],
) -> tuple[list[DockingScoreRecord], list[ScoreScanFailure]]:
    """
    Scan every rDock/rxDock output file independently -- one malformed
    or ambiguous file never stops the scan of the rest, the same
    per-item fault isolation `scan_pdbqt_scores` already uses.
    """

    records: list[DockingScoreRecord] = []
    failures: list[ScoreScanFailure] = []

    for path in paths:
        try:
            ranked = _rank_file(path)
        except Exception as exc:
            failures.append(ScoreScanFailure(docking_file=path, message=str(exc)))
            logger.warning("rDock/rxDock score scan failed for '%s': %s", path, exc)
            continue

        for ranked_record in ranked:
            records.append(DockingScoreRecord(
                identifier=ranked_record.identifier,
                docking_file=path,
                pose=ranked_record.pose_number,
                score=ranked_record.score,
                score_source=SCORE_SOURCE_RDOCK_SDF,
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
    Builds the validated native-chemistry `Ligand` for one pose.
    `AddHs(addCoords=True)` only adds atoms the molecule is still
    missing to satisfy full valence (the nonpolar hydrogens rDock's
    own output never writes) -- every existing atom (heavy and the
    real, already-docked polar hydrogens) keeps its exact index and
    docked coordinates; nothing is replaced or moved.
    """

    from rdkit import Chem

    hydrogenated = Chem.AddHs(mol, addCoords=True)
    atoms = _atoms_from_mol(hydrogenated)
    bonds = RDKitTopologyExtractor.extract_bonds(hydrogenated)

    return Ligand(
        filename=path.name,
        name=f"{path.stem}_pose{pose_number}",
        rdkit_mol=hydrogenated,
        atoms=atoms,
        bonds=bonds,
        formal_charge=Chem.GetFormalCharge(hydrogenated),
        heavy_atom_count=hydrogenated.GetNumHeavyAtoms(),
        total_atom_count=hydrogenated.GetNumAtoms(),
    )


def parse_rdock_pose(path: Path, pose_number: int) -> DockingPose:
    """
    Returns the pose ranked `pose_number` (1 = best, per
    `_rank_file`'s deterministic score-sorted ranking) -- NEVER the
    `pose_number`-th record in raw file order.
    """

    ranked = _rank_file(path)
    match = next((r for r in ranked if r.pose_number == pose_number), None)

    if match is None:
        raise FileParsingError(
            f"Pose {pose_number} not found in '{path}' "
            f"({len(ranked)} pose(s) available)."
        )

    atoms = _atoms_from_mol(match.mol)
    chemistry = _build_chemistry_ligand(match.mol, path, pose_number)

    return DockingPose(
        pose_number=pose_number,
        atoms=atoms,
        score=match.score,
        filename=path.name,
        chemistry=chemistry,
    )
