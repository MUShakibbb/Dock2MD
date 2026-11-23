"""
autodock4_parser.py

Native AutoDock4 `.dlg` docking-output parsing.

Real-fixture-audited facts this module encodes directly (real
AutoDock4 4.2.6 + AutoGrid4 4.2.6, self-run against the established
real CID 3152 receptor fixture, 20 independent GA runs, `rmstol 2.0`
clustering enabled -- see the AutoDock4 real-output audit report):

* One `.dlg` file represents ONE compound and N independent GA runs
  (`ga_run N` in the DPF) -- the same one-file-one-compound shape
  Vina/rDock/Smina/GNINA already assume, never a Glide-style
  multi-compound container. `DockingUnit.entry_index` stays `None`.
* Every real docked atom/coordinate line is prefixed with the literal
  8-character string `"DOCKED: "` -- stripping this prefix from a
  MODEL/ATOM/ENDMDL block yields a byte-identical Vina-style PDBQT
  block (confirmed empirically). Dock2MD's existing, completely
  unmodified `DockingPoseParser` is reused after this one
  substitution -- never reimplemented.
* A SEPARATE, LATER "LOWEST ENERGY DOCKED CONFORMATION from EACH
  CLUSTER" section duplicates coordinates for the cluster
  representatives but OVERWRITES the atom-type column with the
  reference-RMSD value -- confirmed empirically to corrupt element
  assignment if parsed as atoms. This section is NEVER read here for
  coordinates or scores; only the real `DOCKED:`-prefixed section is
  used for both.
* Raw run order is NOT rank order (confirmed empirically on the real
  fixture: Run 1=-11.67, Run 2=-11.38, Run 3=-11.35, Run 4=-11.69
  kcal/mol -- non-monotonic). Pose rank is therefore always computed
  explicitly by sorting on the primary score, the same principle
  rDock/GNINA already use -- never trusted from file/run order.
* Dock2MD's `pose_number` addresses ALL N independent GA runs, ranked
  by score -- never collapsed to only the (fewer) cluster
  representatives. That direction is lossy (a user who wants only
  cluster representatives can filter post-hoc via the preserved
  cluster metadata below); the reverse -- recovering individual runs
  from only the saved representatives -- is not possible. Real
  cluster rank / sub-rank / cluster size / intra-cluster RMSD /
  reference RMSD (when a reference was supplied to the real docking
  run) are preserved as auxiliary, audit-only metadata in
  `DockingScoreRecord.raw_scores`, mirroring GNINA's pattern -- never
  read by ranking/selection logic itself.
* Primary score: "Estimated Free Energy of Binding" -- confirmed
  `lower_is_better` both empirically (real cluster ranking order, most
  negative energy ranked first) and from the official AutoDock4 User
  Guide. Confirmed `kcal/mol` units literally printed in the real
  output text itself -- the strongest evidentiary basis of any engine
  adapted so far (Glide's units were doc-inferred only; rDock's SCORE
  was left unasserted for lack of any citable convention).
* Secondary real score terms (Ki, intermolecular/vdW+Hbond+desolv/
  electrostatic/internal/torsional/unbound energies) are preserved in
  `raw_scores`, never used for ranking. Ki's reported unit genuinely
  varies in real output (AutoDock4 auto-scales pM/nM/uM/mM to keep the
  printed number in a convenient range) -- normalized to Molar
  (`ki_molar`) before storage so `raw_scores` values are never
  silently unit-ambiguous across records/compounds.
* Same AutoDock-atom-typed PDBQT chemistry limitation as Vina/Smina/
  GNINA -- no bond-order information at all. `provides_native_chemistry
  = False`; a reference ligand is always required for MD-quality
  reconstruction, exactly as for Vina/Smina/GNINA.

This is NOT a docking-execution layer (no `autodock4`/`autogrid4`
binary is ever invoked here) -- see `docking_engine_adapter.py`'s own
module docstring for that boundary.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import dataclasses
import logging
import re
import tempfile
from dataclasses import dataclass
from pathlib import Path
from typing import Optional

from .constants import AUTODOCK4_OUTPUT_EXTENSIONS
from .docking_scores import DockingScoreRecord, ScoreScanFailure
from .exceptions import DockingScoreError, FileParsingError
from .models import DockingPose, DockingScore, ScoreDirection
from .parser import CompoundIdentity, DockingPoseParser

logger = logging.getLogger(__name__)

DOCKED_PREFIX = "DOCKED: "
SCORE_SOURCE_AUTODOCK4_DLG = "autodock4_dlg"

_PRIMARY_SCORE_LABEL = "Estimated Free Energy of Binding"
_KI_LABEL = "Estimated Inhibition Constant"

#
# Real energy sub-term labels, exactly as they appear in a real DLG
# (after the "DOCKED: " prefix and any leading "(N) " numbering are
# stripped) -- see module docstring for real example lines.
#
_ENERGY_LABEL_KEYS = (
    ("Final Intermolecular Energy", "intermolecular_energy_kcal_mol"),
    ("vdW + Hbond + desolv Energy", "vdw_hbond_desolv_energy_kcal_mol"),
    ("Electrostatic Energy", "electrostatic_energy_kcal_mol"),
    ("Final Total Internal Energy", "internal_energy_kcal_mol"),
    ("Torsional Free Energy", "torsional_energy_kcal_mol"),
    ("Unbound System's Energy", "unbound_energy_kcal_mol"),
)

_ENERGY_VALUE_RE = re.compile(r"=\s*([+-]?\d+\.\d+)\s*kcal/mol\b")
_KI_VALUE_RE = re.compile(r"=\s*([+-]?\d+\.\d+)\s*(pM|nM|uM|mM|M)\b", re.IGNORECASE)
_KI_UNIT_TO_MOLAR = {"pm": 1e-12, "nm": 1e-9, "um": 1e-6, "mm": 1e-3, "m": 1.0}


def discover_autodock4_files(path: Path) -> list[Path]:
    """Deterministic AutoDock4 `.dlg` discovery -- sorted, mirroring
    every other engine's discovery convention exactly."""

    files: set[Path] = set()
    for extension in AUTODOCK4_OUTPUT_EXTENSIONS:
        files.update(path.rglob(f"*{extension}"))
    return sorted(files)


def identify_autodock4_file(path: Path) -> str:
    return CompoundIdentity.from_docking_filename(path)


@dataclass(frozen=True, slots=True)
class _RunRecord:
    """One real independent GA run's score/coordinate data, before
    cluster metadata (parsed separately) is merged in."""

    run_number: int
    free_energy: float
    docked_lines: tuple[str, ...]  # prefix-stripped MODEL..ENDMDL lines
    raw_scores: dict[str, float]


def _accumulate_user_score_line(content: str, scores: dict[str, float]) -> Optional[float]:
    """
    Parses one real 'USER ...' line (the `DOCKED: ` prefix already
    stripped by the caller). Returns the primary free-energy value if
    this IS that specific line, else `None` (and, as a side effect,
    stores any other recognized real score term into `scores`).
    """

    if _PRIMARY_SCORE_LABEL in content:
        match = _ENERGY_VALUE_RE.search(content)
        return float(match.group(1)) if match else None

    if _KI_LABEL in content:
        match = _KI_VALUE_RE.search(content)
        if match:
            value, unit = float(match.group(1)), match.group(2).lower()
            factor = _KI_UNIT_TO_MOLAR.get(unit)
            if factor is not None:
                scores["ki_molar"] = value * factor
        return None

    for label, key in _ENERGY_LABEL_KEYS:
        if label in content:
            match = _ENERGY_VALUE_RE.search(content)
            if match:
                scores[key] = float(match.group(1))
            return None

    return None


def _parse_docked_section(path: Path) -> list[_RunRecord]:
    """
    ONE pass over the real `DOCKED: `-prefixed section only -- the
    "LOWEST ENERGY DOCKED CONFORMATION from EACH CLUSTER" section
    (unprefixed, appearing later in the file) is never read here (see
    module docstring for why: its atom-type column is overwritten with
    an RMSD value, corrupting element assignment if parsed as atoms).
    """

    runs: list[_RunRecord] = []
    current_run_number: Optional[int] = None
    current_docked_lines: list[str] = []
    current_scores: dict[str, float] = {}
    current_free_energy: Optional[float] = None
    in_docked_block = False

    with path.open("r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            line = line.rstrip("\n")
            if not line.startswith(DOCKED_PREFIX):
                continue
            content = line[len(DOCKED_PREFIX):]

            if content.startswith("MODEL"):
                try:
                    current_run_number = int(content.split()[1])
                except (IndexError, ValueError):
                    raise DockingScoreError(f"'{path}': malformed DOCKED MODEL line: {content!r}.")
                current_docked_lines = [content]
                current_scores = {}
                current_free_energy = None
                in_docked_block = True
                continue

            if not in_docked_block:
                continue

            current_docked_lines.append(content)

            if content.startswith("ENDMDL"):
                if current_run_number is None or current_free_energy is None:
                    raise DockingScoreError(
                        f"'{path}': run {current_run_number} has no parseable "
                        f"'{_PRIMARY_SCORE_LABEL}' line."
                    )
                runs.append(_RunRecord(
                    run_number=current_run_number,
                    free_energy=current_free_energy,
                    docked_lines=tuple(current_docked_lines),
                    raw_scores=dict(current_scores),
                ))
                in_docked_block = False
                continue

            if content.startswith("USER"):
                primary = _accumulate_user_score_line(content, current_scores)
                if primary is not None:
                    current_free_energy = primary

    if not runs:
        raise FileParsingError(f"'{path}': no valid AutoDock4 DOCKED run blocks found.")

    return runs


def _parse_cluster_table(path: Path) -> dict[int, dict[str, float]]:
    """
    Real AutoDock4 clustering RMSD table rows are the only lines in
    the whole file ending in the literal token "RANKING" (AutoDock4's
    own built-in grep marker for this table) -- a reliable, real
    anchor for identifying data rows without needing to track the
    table's header/section boundaries. Columns:
    `Rank Sub-Rank Run Binding-Energy Cluster-RMSD Reference-RMSD RANKING`.
    Returns `{}` (not an error) if no clustering section is present at
    all -- clustering is a real, but not universally-run, DPF-
    controlled analysis step; its absence must never break basic
    score/pose extraction, which depends only on the DOCKED: section.
    """

    metadata: dict[int, dict[str, float]] = {}

    with path.open("r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            stripped = line.strip()
            if not stripped.endswith("RANKING"):
                continue
            tokens = stripped.split()
            if len(tokens) != 7:
                continue
            try:
                rank, sub_rank, run = int(tokens[0]), int(tokens[1]), int(tokens[2])
                binding_energy, cluster_rmsd, reference_rmsd = (
                    float(tokens[3]), float(tokens[4]), float(tokens[5]),
                )
            except ValueError:
                continue
            metadata[run] = {
                "cluster_rank": float(rank),
                "cluster_sub_rank": float(sub_rank),
                "cluster_rmsd": cluster_rmsd,
                "reference_rmsd": reference_rmsd,
            }

    rank_counts: dict[int, int] = {}
    for meta in metadata.values():
        r = int(meta["cluster_rank"])
        rank_counts[r] = rank_counts.get(r, 0) + 1
    for meta in metadata.values():
        meta["cluster_size"] = float(rank_counts[int(meta["cluster_rank"])])

    return metadata


def _free_energy_score(value: float) -> DockingScore:
    return DockingScore(
        engine="autodock4", name="free_energy_of_binding", value=value,
        direction=ScoreDirection.LOWER_IS_BETTER, units="kcal/mol",
    )


def _rank_file(path: Path) -> list[tuple[int, _RunRecord]]:
    """
    The one deterministic ranking implementation -- used by both
    `scan_autodock4_scores` and `parse_autodock4_pose`, so they can
    never disagree about what "pose N" means for a given file. Sorts
    ascending by free energy (lower is better) with a stable tie-break
    on the original run number -- the smallest scientifically neutral
    tie-break, mirroring rDock's `_rank_file` precedent, since raw
    file/run order is proven not to be rank order.
    """

    runs = _parse_docked_section(path)
    cluster_metadata = _parse_cluster_table(path)

    enriched = []
    for run in runs:
        meta = cluster_metadata.get(run.run_number)
        if meta:
            merged = dict(run.raw_scores)
            merged.update(meta)
            run = dataclasses.replace(run, raw_scores=merged)
        enriched.append(run)

    ordered = sorted(enriched, key=lambda r: (r.free_energy, r.run_number))
    return list(enumerate(ordered, start=1))


def scan_autodock4_scores(
    paths: list[Path],
) -> tuple[list[DockingScoreRecord], list[ScoreScanFailure]]:
    """
    Scan every DLG file independently -- one malformed file never
    stops the scan of the rest, the same per-item fault isolation
    principle already used throughout Dock2MD's batch processing.
    """

    records: list[DockingScoreRecord] = []
    failures: list[ScoreScanFailure] = []

    for path in paths:
        try:
            ranked = _rank_file(path)
            identifier = identify_autodock4_file(path)
        except Exception as exc:
            failures.append(ScoreScanFailure(docking_file=path, message=str(exc)))
            logger.warning("AutoDock4 score scan failed for '%s': %s", path, exc)
            continue

        for pose_number, run in ranked:
            records.append(DockingScoreRecord(
                identifier=identifier,
                docking_file=path,
                pose=pose_number,
                score=_free_energy_score(run.free_energy),
                score_source=SCORE_SOURCE_AUTODOCK4_DLG,
                raw_scores=run.raw_scores or None,
            ))

    return records, failures


def parse_autodock4_pose(path: Path, pose_number: int) -> DockingPose:
    """
    Returns the pose ranked `pose_number` (1 = best, per `_rank_file`'s
    deterministic score-sorted ranking) -- NEVER the `pose_number`-th
    run in raw file order.

    The target run's prefix-stripped `DOCKED:` block is written, ALONE,
    to a small real temporary file (a single MODEL/ATOM/ENDMDL block --
    byte-identical Vina-style PDBQT), so the existing, completely
    unmodified `DockingPoseParser` can be reused exactly as-is; that
    parser matches on a MODEL block's OWN printed number, not file
    position, which is irrelevant here since the temp file contains
    only the one target run. `DockingPoseParser` doesn't recognize
    AutoDock4's own score lines (it only knows Vina's `REMARK VINA
    RESULT:`), so `.score` is set explicitly afterward -- the same
    established pattern Smina/GNINA already use for the same reason.
    """

    ranked = _rank_file(path)
    match = next((run for rank, run in ranked if rank == pose_number), None)
    if match is None:
        raise FileParsingError(
            f"Pose {pose_number} not found in '{path}' ({len(ranked)} pose(s)/run(s) available)."
        )

    tmp_path: Optional[Path] = None
    try:
        with tempfile.NamedTemporaryFile(
            mode="w", suffix=".pdbqt", delete=False, encoding="utf-8",
        ) as tmp:
            tmp.write("\n".join(match.docked_lines) + "\n")
            tmp_path = Path(tmp.name)

        run_model_number = int(match.docked_lines[0].split()[1])
        docking_pose = DockingPoseParser().parse(tmp_path, run_model_number)
    finally:
        if tmp_path is not None:
            tmp_path.unlink(missing_ok=True)

    docking_pose.pose_number = pose_number
    docking_pose.score = _free_energy_score(match.free_energy)
    docking_pose.filename = path.name
    return docking_pose
