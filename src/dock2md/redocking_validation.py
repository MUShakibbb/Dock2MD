"""
redocking_validation.py

Standalone docking-protocol validation via redocking (DD-097): dock the
crystallographic ligand back into its own binding site and compare the
returned poses against the crystal pose with heavy-atom RMSD.

Deliberately independent from `dock`/`run`/the master workflow YAML:
this is an occasional scientific QC task, not a virtual-screening
pipeline, so it is CLI-only (`dock2md validate-docking`) and never
YAML-driven. Internally it reuses the exact same primitives `dock`/
`run`/`build` already use -- ligand preparation, autobox computation,
docking execution, pose reconstruction -- introducing no new science
beyond the RMSD calculation and the pass/fail thresholds below.

Validation status is judged from the TOP-SCORED pose's RMSD, never the
lowest RMSD across all returned poses: in a real screen there is no
crystal structure to cherry-pick against, only the engine's own
ranking, so grading against the best-scored pose is what "does this
protocol actually work" is really asking. The lowest-RMSD pose is still
reported (`best_rmsd`/`best_rmsd_pose`), but purely as an informational
best-case figure -- see docs/USAGE.md for the full rationale.

RMSD atom correspondence reuses `chemistry.AtomMapper`/
`CoordinateTransfer` exactly as `BuildEngine` already does for pose
reconstruction (name-first, connectivity-fallback correspondence) --
the same documented limitation `AtomMapper`/`LigandComparator` already
carry applies to that CORRESPONDENCE: for a highly symmetric ligand with
ambiguous atom naming it is A valid, chemically-equivalent one, not
necessarily the RMSD-minimizing one.

The reported RMSD is NOT taken from that correspondence alone since
DD-214: when both ligands are RDKit molecules the heavy-atom RMSD is
minimised over the ligand's graph automorphisms (`symmetry_rmsd`,
spyrmsd), the uncorrected index-paired value is recorded beside it as
`raw_rmsd`, and every recorded value carries its `rmsd_basis`. Reports
written before DD-214 have neither field and hold the index-paired value
only (the five stored corpus reports do).

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import json
import logging
import math
import shutil
import tempfile
from dataclasses import dataclass, field, replace
from pathlib import Path
from typing import Optional

from .chemistry import AtomMapper, CoordinateTransfer
from .constants import (
    DEFAULT_VALIDATION_OUTPUT_DIR,
    PDB_EXTENSION,
    REDOCKING_RMSD_ACCEPTABLE_A,
    REDOCKING_RMSD_EXCELLENT_A,
)
from .docking_engine_adapter import get_engine_adapter
from .docking_figure import is_pymol_available, render_pose_overlay_figure
from .docking_runner import DockingRunnerError, ensure_pdb_has_elements, get_docking_runner
from .engine import BuildEngine
from .exceptions import Dock2MDError, ValidationError
from .ligand_preparer import LigandPreparer, discover_ligand_candidates
from .models import DockingPose, DockingUnit, Ligand, Protein, ScoreDirection
from .parser import LigandParser
from .reference_box import compute_reference_autobox, require_box_encloses_receptor
from .symmetry_rmsd import (
    SymmetryRMSDError,
    SymmetryRMSDUnavailableError,
    symmetry_corrected_rmsd,
)
from .utils import BuildConfig, EXECUTION_ENGINES
from .writer import ComplexWriter, PDBWriter, resolve_ligand_chain_id

logger = logging.getLogger(__name__)


class _DuplicateLogFilter(logging.Filter):
    """
    DD-116: suppresses a log record whose (logger name, level,
    formatted message) exactly matches one already seen by THIS filter
    instance -- see the per-pose reconstruction loop in `run()` for why
    (and the narrow, temporary scope this is attached under).
    """

    def __init__(self) -> None:
        super().__init__()
        self._seen: set[tuple[str, int, str]] = set()

    def filter(self, record: logging.LogRecord) -> bool:
        key = (record.name, record.levelno, record.getMessage())
        if key in self._seen:
            return False
        self._seen.add(key)
        return True


# Engines whose runner constructor actually accepts
# exhaustiveness/num_modes/seed/cpu (VinaRunner/SminaRunner/GninaRunner).
# autodock4/rdock use entirely different tuning knobs (ga_run/n_runs, ...)
# not exposed by this command -- see the "Only expose parameters users
# commonly modify" scoping decision in DD-097's own design notes.
_SCORING_ENGINES = ("vina", "smina", "gnina")

# Inputs validate-docking derives itself (automatic mode, element
# normalization). The report names them as the run's receptor/crystal
# ligand, so they are written under the output directory, never to an
# unregistered /tmp workspace that would either leak or, once cleaned,
# leave the report pointing at files that no longer exist (#177).
DERIVED_INPUTS_DIRNAME = "derived_inputs"
_DERIVED_INPUT_FILES = (
    f"{DERIVED_INPUTS_DIRNAME}/crystal_ligand_from_complex.sdf",
    f"{DERIVED_INPUTS_DIRNAME}/receptor_from_complex.pdb",
)

_VALIDATION_OUTPUT_FILES = (
    "docking_results.sdf",
    "complex_all_poses.pdb",
    "validation_report.txt",
    "validation_report.json",
)

# DD-118: figure generation is on by default (best-effort -- silently
# skipped if PyMOL isn't installed, `--no-figure` opts out entirely).
# `VALIDATION_FIGURE_FILE` is used when the top-scored and best-RMSD
# poses are the SAME pose (one figure says everything); otherwise the
# two `_TOP_SCORED`/`_BEST_RMSD`-suffixed names are used instead, never
# both conventions in the same run. See `docking_figure.
# render_pose_overlay_figure`.
VALIDATION_FIGURE_FILE = "docking_validation_overlay.png"
VALIDATION_FIGURE_FILE_TOP_SCORED = "docking_validation_overlay_top_scored.png"
VALIDATION_FIGURE_FILE_BEST_RMSD = "docking_validation_overlay_best_rmsd.png"


# ==========================================================
# Configuration
# ==========================================================


@dataclass(slots=True)
class ValidationConfig:
    """
    Configuration for one `validate-docking` run.

    Three input modes (DD-113 adds the first two on top of DD-106's
    existing `--complex`+`--reference-ligand` form, now itself
    "semi-automatic" rather than the only complex-based option;
    `--crystal-ligand`+`--dock-ligand` is unchanged, still fully
    manual/expert):

    1. **Automatic** -- `complex` only. `receptor` is extracted from
       `complex` (ligand/waters stripped, DD-111 metal ions kept --
       see `RedockingValidator._materialize_receptor_from_complex`),
       and ligand chemistry is PERCEIVED FROM GEOMETRY (Open Babel,
       `restore_ligand_chemistry_from_complex_via_geometry`) rather
       than matched against a template -- see that function's own
       docstring for the real reliability evidence and caveats.
    2. **Semi-automatic** -- `complex` + `reference_ligand`. Same
       automatic receptor extraction as mode 1, but ligand chemistry
       comes from `restore_ligand_chemistry_from_complex`'s
       `AssignBondOrdersFromTemplate` match against `reference_ligand`
       instead of geometry perception -- the original DD-106 behavior,
       unchanged.
    3. **Expert** -- `crystal_ligand` + `dock_ligand`, each an already
       chemically-complete, single-molecule file, with `receptor`
       always required explicitly (there is no `complex` to derive
       one from). Completely unchanged by DD-113.

    `receptor`, given explicitly in ANY mode, always wins over
    automatic extraction -- checked first, unconditionally.
    """

    receptor: Optional[Path] = None
    crystal_ligand: Optional[Path] = None
    dock_ligand: Optional[Path] = None
    complex: Optional[Path] = None
    reference_ligand: Optional[Path] = None
    ligand_resname: Optional[str] = None
    engine: str = "vina"
    exhaustiveness: int = 8
    num_modes: int = 9
    seed: Optional[int] = None
    cpu: Optional[int] = None
    default_altloc: Optional[str] = None
    output: Path = field(default_factory=lambda: Path(DEFAULT_VALIDATION_OUTPUT_DIR))
    keep_pose_complexes: bool = False
    figure: bool = True
    overwrite: bool = False
    quiet: bool = False
    check_spatial_alignment: bool = True

    def __post_init__(self) -> None:
        self.output = Path(self.output)
        if self.receptor is not None:
            self.receptor = Path(self.receptor)

        if self.complex is not None:
            if self.crystal_ligand is not None or self.dock_ligand is not None:
                raise ValidationError(
                    "--complex cannot be combined with --crystal-ligand/--dock-ligand -- "
                    "pick one input form.",
                    fix_suggestion="Use --complex (optionally + --reference-ligand), or "
                                   "--crystal-ligand + --dock-ligand, not both.",
                )
            self.complex = Path(self.complex)
            if self.reference_ligand is not None:
                self.reference_ligand = Path(self.reference_ligand)
            # `receptor` is optional here: `None` means "extract it
            # from `complex`" (DD-113 mode 1/2) -- resolved for real in
            # `RedockingValidator.run`, not here (needs the complex's
            # own ligand-residue detection, a real filesystem read).
        else:
            if self.crystal_ligand is None or self.dock_ligand is None:
                raise ValidationError(
                    "Either --complex (optionally + --reference-ligand), or "
                    "--crystal-ligand + --dock-ligand, is required.",
                )
            if self.receptor is None:
                raise ValidationError(
                    "--receptor is required unless --complex is given -- there is no "
                    "complex to automatically extract a receptor from.",
                    fix_suggestion="Pass --receptor explicitly, or use --complex instead "
                                   "of --crystal-ligand/--dock-ligand.",
                )
            self.crystal_ligand = Path(self.crystal_ligand)
            self.dock_ligand = Path(self.dock_ligand)

        engine = str(self.engine).strip().lower()
        if engine not in EXECUTION_ENGINES:
            raise ValidationError(
                f"--engine must be one of {EXECUTION_ENGINES} for "
                f"validate-docking (got '{self.engine}') -- 'glide'/'gold' "
                "are read-only-output engines, not executable by Dock2MD.",
            )
        self.engine = engine


# ==========================================================
# Results
# ==========================================================


@dataclass(slots=True)
class PoseValidationResult:
    pose: int
    score: float
    rmsd: float
    raw_rmsd: Optional[float] = None
    automorphism_count: int = 1
    rmsd_basis: str = "symmetry_corrected"

    def __post_init__(self) -> None:
        if self.raw_rmsd is None:
            self.raw_rmsd = self.rmsd

    def to_dict(self) -> dict:
        return {
            "pose": self.pose,
            "score": self.score,
            "rmsd": self.rmsd,
            "raw_rmsd": self.raw_rmsd,
            "automorphism_count": self.automorphism_count,
            "rmsd_basis": self.rmsd_basis,
        }


@dataclass(slots=True)
class FailedPoseRecord:
    """A docked pose that could not be reconstructed and is left out of the verdict."""

    pose: int
    score: float
    reason: str

    def to_dict(self) -> dict:
        return {"pose": self.pose, "score": self.score, "reason": self.reason}


@dataclass(slots=True)
class ValidationReport:
    engine: str
    dock_ligand: str
    crystal_ligand: str
    receptor: str
    autobox_center: tuple[float, float, float]
    autobox_size: tuple[float, float, float]
    num_poses: int
    poses: list[PoseValidationResult]
    top_scored_pose: int
    top_scored_score: float
    top_scored_rmsd: float
    best_rmsd: float
    best_rmsd_pose: int
    status: str
    top_scored_raw_rmsd: Optional[float] = None
    automorphism_count: int = 1
    top_scored_rmsd_basis: str = "symmetry_corrected"
    generated_files: list[str] = field(default_factory=list)
    validation_status: str = "VALID"
    sampling_status: str = "SUCCESS"
    ranking_status: str = "SUCCESS"
    # Poses the docking engine produced that could not be reconstructed (DD-444).
    # `num_poses` counts the reconstructed ones; these are the others.
    failed_poses: list[FailedPoseRecord] = field(default_factory=list)

    def to_dict(self) -> dict:
        return {
            "engine": self.engine,
            "dock_ligand": self.dock_ligand,
            "crystal_ligand": self.crystal_ligand,
            "receptor": self.receptor,
            "best_score": self.top_scored_score,
            "best_rmsd": self.best_rmsd,
            "best_rmsd_pose": self.best_rmsd_pose,
            "top_scored_pose": self.top_scored_pose,
            "top_scored_score": self.top_scored_score,
            "top_scored_rmsd": self.top_scored_rmsd,
            "top_scored_raw_rmsd": self.top_scored_raw_rmsd,
            "automorphism_count": self.automorphism_count,
            "top_scored_rmsd_basis": self.top_scored_rmsd_basis,
            "num_poses": self.num_poses,
            "num_poses_docked": self.num_poses + len(self.failed_poses),
            "failed_poses": [p.to_dict() for p in self.failed_poses],
            "validation_status": self.validation_status,
            "sampling_status": self.sampling_status,
            "ranking_status": self.ranking_status,
            "status": self.status,
            "poses": [p.to_dict() for p in self.poses],
        }


# ==========================================================
# RMSD
# ==========================================================


def _heavy_atom_rmsd(reference: Ligand, target: Ligand) -> float:
    """
    Index-paired heavy-atom RMSD between two ligands that were both
    produced by `CoordinateTransfer` against the SAME reference-ligand
    identity (so `reference.atoms[i]`/`target.atoms[i]` already denote
    the same reference atom -- no separate correspondence step needed
    here).
    """

    # Heavy atoms only: the crystal reference carries no rebuilt hydrogens
    # (issue #582), so the two lists differ in length by design; the heavy
    # atoms keep the reference order in both.
    reference_heavy = [
        a for a in reference.atoms if a.element.strip().upper() != "H"]
    target_heavy = [
        a for a in target.atoms if a.element.strip().upper() != "H"]
    if len(reference_heavy) != len(target_heavy):
        raise ValidationError(
            "Heavy-atom mapping produced mismatched heavy-atom counts "
            f"between the crystal pose ({len(reference_heavy)}) and a "
            f"docked pose ({len(target_heavy)}) -- this indicates a "
            "reconstruction inconsistency, never silently ignored.",
        )

    pairs = list(zip(reference_heavy, target_heavy))

    # Pairing is by position, so a reordered list would pair unlike atoms and
    # still return a number: refuse it by element (review of #594).
    for a, b in pairs:
        if a.element.strip().upper() != b.element.strip().upper():
            raise ValidationError(
                "Heavy-atom pairing is inconsistent between the crystal pose "
                f"and a docked pose (atom {a.index} is {a.element}, its "
                f"partner {b.index} is {b.element}) -- refusing to compute "
                "an RMSD over mismatched atoms.",
            )

    if not pairs:
        raise ValidationError("No heavy atoms available to compute RMSD.")

    squared_error = sum(
        (a.x - b.x) ** 2 + (a.y - b.y) ** 2 + (a.z - b.z) ** 2
        for a, b in pairs
    )

    return math.sqrt(squared_error / len(pairs))


def _classify_status(top_scored_rmsd: float) -> str:
    if top_scored_rmsd < REDOCKING_RMSD_EXCELLENT_A:
        return "PASS (excellent)"
    if top_scored_rmsd < REDOCKING_RMSD_ACCEPTABLE_A:
        return "PASS (acceptable)"
    return "FAIL (poor)"


def _classify_sampling_status(best_rmsd: float, *, poses_excluded: bool = False) -> str:
    """
    Classifies docking engine sampling success (Endpoint A).

    DD-444: the best RMSD is taken over the poses that could be reconstructed.
    A SUCCESS stands (a reconstructed pose is within the cutoff), but a FAILURE
    cannot be attested when a pose was left out -- that pose might have been
    the one near the crystal pose -- so it is reported as INCOMPLETE.
    """
    if best_rmsd < REDOCKING_RMSD_ACCEPTABLE_A:
        return "SUCCESS"
    return "INCOMPLETE" if poses_excluded else "FAILURE"


def _classify_ranking_status(top_scored_rmsd: float) -> str:
    """Classifies docking engine ranking success (Endpoint B)."""
    if top_scored_rmsd < REDOCKING_RMSD_ACCEPTABLE_A:
        return "SUCCESS"
    return "FAILURE"


# ==========================================================
# Validator
# ==========================================================


class RedockingValidator:
    """Orchestrates the full redocking-validation workflow."""

    def __init__(self, config: ValidationConfig):
        self.config = config

    def _materialize_crystal_ligand_from_complex(self, resname: str, derived_dir: Path) -> Path:
        """
        DD-106/DD-113: when `--crystal-ligand` wasn't given directly,
        derive a real, chemically-complete crystal-ligand SDF from the
        complex's own coordinates, into its own temp workspace, before
        any of this class's existing crystal/dock-ligand logic runs --
        that logic is otherwise completely unchanged either way.

        Two mechanisms, chosen by whether `--reference-ligand` was
        given: `restore_ligand_chemistry_from_complex`'s
        `AssignBondOrdersFromTemplate` match (DD-104/DD-106, the
        original, template-based mechanism) when it was, or DD-113's
        template-free `restore_ligand_chemistry_from_complex_via_geometry`
        (Open Babel geometry perception) when it wasn't -- fully
        automatic mode has no template to match against at all.
        """

        from rdkit import Chem

        from .ligand_chemistry_restoration import (
            restore_ligand_chemistry_from_complex,
            restore_ligand_chemistry_from_complex_via_geometry,
        )

        config = self.config

        if config.reference_ligand is not None:
            try:
                mol = restore_ligand_chemistry_from_complex(
                    config.complex, config.reference_ligand, resname,
                )
            except Dock2MDError:
                raise
            except Exception as exc:
                raise ValidationError(
                    f"Could not restore ligand chemistry from '{config.reference_ligand}' "
                    f"onto '{config.complex}': {exc}",
                    fix_suggestion="Confirm --reference-ligand is the same compound as the "
                                   "complex's own ligand, and its records are complete.",
                ) from exc
            # `restore_ligand_chemistry_from_complex` returns a
            # heavy-atom-only mol (both sides of its own template match
            # were normalized that way) -- explicit Hs are added once,
            # here, with real 3D positions from the existing heavy-atom
            # coordinates.
            mol = Chem.AddHs(mol, addCoords=True)
        else:
            logger.info(
                "No --reference-ligand given -- perceiving ligand chemistry for "
                "residue %s from its own geometry (Open Babel). Supply "
                "--reference-ligand for a chemically authoritative bond-order "
                "template instead.",
                resname,
            )
            try:
                mol = restore_ligand_chemistry_from_complex_via_geometry(config.complex, resname)
            except Dock2MDError:
                raise
            except Exception as exc:
                raise ValidationError(
                    f"Could not perceive ligand chemistry for residue '{resname}' "
                    f"from '{config.complex}': {exc}",
                    fix_suggestion="Supply --reference-ligand for a chemically "
                                   "authoritative bond-order template instead of "
                                   "geometry-based perception.",
                ) from exc
            # Open Babel's own `-h` pass already added real,
            # geometry-placed hydrogens -- unlike the template branch
            # above, `Chem.AddHs` must NOT be called again here (it
            # would duplicate/conflict with hydrogens already present).

        derived_dir.mkdir(parents=True, exist_ok=True)
        derived_path = derived_dir / "crystal_ligand_from_complex.sdf"
        writer = Chem.SDWriter(str(derived_path))
        writer.write(mol)
        writer.close()

        logger.info(
            "Derived crystal ligand from complex '%s' (residue %s): '%s'.",
            config.complex, resname, derived_path,
        )
        return derived_path

    def _materialize_receptor_from_complex(self, resname: str, derived_dir: Path) -> Path:
        """
        DD-113: automatic-mode receptor derivation (`--receptor`
        omitted) -- strips the detected ligand and crystallographic
        waters/non-metal cofactors from `--complex`, via the SAME
        `derive_protein_only_receptor` (and its DD-111 metal-ion
        preservation policy) `dock2md md run`'s complex mode already
        uses (`md_receptor_extraction.py`) -- reused, not
        reimplemented, exactly the Implementation Replacement
        Principle every other Dock2MD external-tool integration
        follows.

        Metal ions ARE kept by default here too, even though this
        receptor is headed for a DOCKING engine rather than MD:
        empirically confirmed (DD-113) that `mk_prepare_receptor.py`/
        Meeko already assigns a preserved metal ion a real AutoDock
        atom type (e.g. `Zn`, charge +2.000) rather than erroring or
        silently dropping it -- so omitting a structurally/
        electrostatically load-bearing ion would be LESS physically
        realistic than keeping it, not the more conservative choice.
        Vina/AutoDock's own real, documented limitation is the absence
        of a dedicated metal-chelation SCORING bonus term, not an
        inability to place the atom in the receptor at all.

        The receptor written here is a real, UNPREPARED PDB (`ATOM`/
        kept-`HETATM` records only) -- `runner.prepare_receptor`
        (already called unconditionally, later in `run`) does the
        actual docking-specific preparation (`mk_prepare_receptor.py`,
        PDBQT, charges) exactly as it already does for any
        user-supplied `--receptor`, automatic or not.
        """

        from .md_receptor_extraction import derive_protein_only_receptor

        config = self.config
        logger.info("Extracting receptor...")
        derived_dir.mkdir(parents=True, exist_ok=True)
        derived_path = derived_dir / "receptor_from_complex.pdb"

        try:
            # DD-433: a docking receptor, not a system to simulate. Meeko cannot
            # prepare a chain-linked HETATM residue such as selenomethionine, so it
            # is removed here as before, now with a warning naming it.
            derive_protein_only_receptor(
                config.complex, derived_path, ligand_resname=resname, keep_chain_residues=False,
            )
        except Dock2MDError:
            raise
        except Exception as exc:
            raise ValidationError(
                f"Could not derive a protein-only receptor from '{config.complex}': {exc}",
            ) from exc

        # Strip alkali spectator metals (NA, K, LI, RB, CS) that Meeko/AutoDock
        # cannot parameterize for docking, while preserving catalytic and
        # structural divalent/transition metals (ZN, MG, CA, MN, FE).
        lines = derived_path.read_text(encoding="utf-8", errors="ignore").splitlines(keepends=True)
        alkali_metals = {"NA", "K", "LI", "RB", "CS"}
        filtered_lines = []
        stripped_alkali = []
        for line in lines:
            record = line[:6].strip()
            if record in ("HETATM", "ATOM"):
                resname_token = line[17:20].strip().upper()
                elem_token = line[76:78].strip().upper() if len(line) >= 78 else ""
                if resname_token in alkali_metals or elem_token in alkali_metals:
                    stripped_alkali.append(f"{resname_token}:{line[21:26].strip()}")
                    continue
            filtered_lines.append(line)
        if stripped_alkali:
            logger.info(
                "Stripped %d alkali spectator ion(s) (%s) from docking receptor -- Meeko/AutoDock "
                "lacks alkali metal parameters; catalytic/divalent metals (Zn, Mg, Ca, Mn, Fe) are preserved.",
                len(stripped_alkali), ", ".join(stripped_alkali),
            )
            derived_path.write_text("".join(filtered_lines), encoding="utf-8")

        logger.info(
            "Extracted receptor from complex '%s' (ligand residue %s removed): '%s'.",
            config.complex, resname, derived_path,
        )
        return derived_path

    @staticmethod
    def _verify_crystal_ligand_spatial_alignment(
        box_center: tuple[float, float, float],
        receptor_path: Path,
        crystal_ligand_path: Path,
    ) -> None:
        """
        WR-G02: Verify that the crystal ligand's coordinates are in the
        same spatial frame as the receptor, preventing the coordinate-
        origin trap where an unaligned template centered at (0, 0, 0)
        generates an invalid docking box in empty space.
        """
        from .run_engine.box import _compute_receptor_centroid

        try:
            rec_centroid = _compute_receptor_centroid(receptor_path)
        except Exception:
            return  # Downstream validator handles malformed receptors

        dx = box_center[0] - rec_centroid[0]
        dy = box_center[1] - rec_centroid[1]
        dz = box_center[2] - rec_centroid[2]
        dist_to_centroid = math.sqrt(dx * dx + dy * dy + dz * dz)

        origin_dist = math.sqrt(
            box_center[0] ** 2 + box_center[1] ** 2 + box_center[2] ** 2
        )
        rec_origin_dist = math.sqrt(
            rec_centroid[0] ** 2 + rec_centroid[1] ** 2 + rec_centroid[2] ** 2
        )

        # Compute minimum distance to any receptor atom to support large multimers
        # (e.g. 8CI0) where ligand is in a binding site on an outer chain far from
        # the global multimer centroid, while still catching unaligned coordinate frames.
        min_dist = float("inf")
        try:
            with open(receptor_path, "r", encoding="utf-8", errors="ignore") as f:
                for line in f:
                    if line.startswith(("ATOM", "HETATM")):
                        try:
                            x = float(line[30:38])
                            y = float(line[38:46])
                            z = float(line[46:54])
                            d2 = (box_center[0] - x) ** 2 + (box_center[1] - y) ** 2 + (box_center[2] - z) ** 2
                            if d2 < min_dist:
                                min_dist = d2
                        except (ValueError, IndexError):
                            continue
            min_dist = math.sqrt(min_dist) if min_dist != float("inf") else 0.0
        except Exception:
            min_dist = 0.0

        if origin_dist < 2.0 and rec_origin_dist > 15.0:
            raise ValidationError(
                f"Crystal ligand '{crystal_ligand_path}' appears centered at the coordinate "
                f"origin (center=({box_center[0]:.2f}, {box_center[1]:.2f}, {box_center[2]:.2f})) "
                f"while receptor '{receptor_path}' is centered at ({rec_centroid[0]:.2f}, "
                f"{rec_centroid[1]:.2f}, {rec_centroid[2]:.2f}) (distance={dist_to_centroid:.1f} A). "
                "This indicates an unaligned reference template was passed instead of crystallographic "
                "coordinates, which would cause docking to search empty space.",
                fix_suggestion="Supply a crystal ligand with coordinates in the receptor's reference "
                               "frame, or use --complex to reconstruct the crystal ligand automatically. "
                               "Pass --allow-unaligned-reference to bypass this check.",
            )

        if min_dist > 25.0:
            raise ValidationError(
                f"Crystal ligand '{crystal_ligand_path}' center ({box_center[0]:.2f}, "
                f"{box_center[1]:.2f}, {box_center[2]:.2f}) is {min_dist:.1f} A "
                f"away from the nearest receptor atom. This exceeds the physical boundary of a receptor binding site.",
                fix_suggestion="Ensure --crystal-ligand and --receptor share the same crystallographic "
                               "coordinate reference frame. Pass --allow-unaligned-reference to bypass this check.",
            )

    def run(self) -> ValidationReport:
        config = self.config

        #
        # DD-118: figure generation is best-effort, checked ONCE up
        # front -- if `--no-figure` was passed, or PyMOL simply isn't
        # installed, this stays False and every later figure-rendering
        # step is skipped cleanly, with one INFO line, never a crash.
        # This is deliberately NOT the same "fail loudly" policy this
        # project applies to scientific correctness (chemistry,
        # receptor/ligand identity, RMSD) -- a rendered figure is a
        # convenience output, not something that should block the
        # actual scientific result a user came here for.
        #
        render_figures = config.figure
        if render_figures and not is_pymol_available():
            logger.info(
                "PyMOL not installed -- skipping overlay figure(s). Install with "
                "'pip install pymol-open-source' (or 'pip install \"dock2md[figure]\"') "
                "to enable them; every other validate-docking output is unaffected.",
            )
            render_figures = False

        #
        # Checked BEFORE anything is derived: a refused run must write
        # nothing, including the derived inputs below (#177).
        #
        output_dir = config.output

        expected_files = (*_VALIDATION_OUTPUT_FILES, *_DERIVED_INPUT_FILES)
        if render_figures:
            # Which of the three figure filenames actually gets written
            # depends on the top-scored/best-RMSD pose numbers, only
            # known after docking -- conservatively includes all three
            # here so the pre-existing-output check can't miss one.
            expected_files = (
                *expected_files,
                VALIDATION_FIGURE_FILE,
                VALIDATION_FIGURE_FILE_TOP_SCORED,
                VALIDATION_FIGURE_FILE_BEST_RMSD,
            )

        if output_dir.exists() and not config.overwrite:
            existing = [
                name for name in expected_files
                if (output_dir / name).exists()
            ]
            if existing:
                raise ValidationError(
                    f"Output file(s) already exist in '{output_dir}': "
                    f"{', '.join(existing)}.",
                    fix_suggestion="Pass --overwrite to replace them.",
                )
        output_dir.mkdir(parents=True, exist_ok=True)
        derived_dir = output_dir / DERIVED_INPUTS_DIRNAME

        if config.complex is not None:
            from .ligand_chemistry_restoration import resolve_ligand_resname

            #
            # Resolved ONCE, up front -- both `_materialize_receptor_
            # from_complex` and `_materialize_crystal_ligand_from_
            # complex` need the same detected ligand residue, and
            # calling `resolve_ligand_resname` twice would both
            # duplicate the "Detected ligand residue" log line and run
            # `identify_receptor_bound_ligand`'s real auto-detection
            # scan (an actual filesystem read) redundantly.
            #
            resname = resolve_ligand_resname(config.complex, config.ligand_resname)

            if config.receptor is None:
                config.receptor = self._materialize_receptor_from_complex(resname, derived_dir)

            config.crystal_ligand = self._materialize_crystal_ligand_from_complex(resname, derived_dir)
            config.dock_ligand = config.crystal_ligand

        #
        # DD-115: `config.receptor` (explicit OR auto-extracted, either
        # way) is re-parsed TWICE downstream -- once by the docking
        # runner's own receptor preparation (which already
        # element-normalizes its OWN copy internally, DD-093), and
        # separately by `BuildEngine.reconstruct` below (after
        # docking, for RMSD/complex-reconstruction), which reads
        # `config.receptor` itself and never saw that normalized copy.
        # A receptor `.pdb` missing element columns (Swiss-PdbViewer/
        # Discovery Studio/GROMACS-minimized output -- confirmed
        # against a real `Minimized_4ey7.pdb`) therefore used to pass
        # docking prep fine, then fail reconstruction's
        # `AtomValidator` with "Missing element" on nearly every
        # receptor atom. Normalizing `config.receptor` itself, once,
        # here, before either use, closes that gap for both. Only
        # `.pdb` receptors are checked -- `ensure_pdb_has_elements`
        # parses fixed-width PDB columns, not PDBQT's different layout;
        # an already-`.pdbqt` receptor is engine-native and untouched.
        #
        if config.receptor.suffix.lower() == PDB_EXTENSION:
            # A normalized copy (only written when elements are missing) is
            # what the report then names, so it lives with the outputs.
            derived_dir.mkdir(parents=True, exist_ok=True)
            config.receptor = ensure_pdb_has_elements(config.receptor, derived_dir)


        #
        # Autobox from the crystal ligand's own coordinates -- reuses
        # `--autobox-ligand`'s exact algorithm/validation
        # (compute_reference_autobox already rejects a multi-record,
        # disconnected/salt, or missing/non-finite-coordinate reference
        # outright), so by the time we reach LigandParser below the
        # file is already known to be a single, well-formed structure.
        #
        try:
            box = compute_reference_autobox(config.crystal_ligand)
        except Dock2MDError:
            raise
        except Exception as exc:
            raise ValidationError(
                f"Could not compute an autobox from crystal ligand "
                f"'{config.crystal_ligand}': {exc}",
            ) from exc

        #
        # WR-G02: Reference-ligand coordinate sanity check (prevent
        # coordinate-origin trap). If an unaligned template centered at
        # (0, 0, 0) is supplied as `--crystal-ligand`, the autobox would
        # be placed in a vacuum, causing 100% sampling failure.
        #
        if config.check_spatial_alignment:
            self._verify_crystal_ligand_spatial_alignment(
                box.center, config.receptor, config.crystal_ligand,
            )
            #
            # F-20 / DD-256: WR-G02 above is a centre-distance heuristic
            # (25 A tolerance); a crystal ligand 8-25 A off the surface
            # passes it and still yields a box with no receptor in it.
            # Same bypass flag -- both checks guard the same mistake.
            #
            try:
                require_box_encloses_receptor(
                    box, config.receptor,
                    source=f"crystal ligand '{config.crystal_ligand}' (--crystal-ligand)",
                )
            except DockingRunnerError as exc:
                raise ValidationError(
                    exc.message,
                    fix_suggestion=(
                        "Supply a crystal ligand with coordinates in the receptor's "
                        "reference frame, or use --complex to reconstruct it "
                        "automatically. Pass --allow-unaligned-reference to bypass "
                        "this check."
                    ),
                    expected=exc.expected,
                    found=exc.found,
                ) from exc

        try:
            crystal_ligand_obj = LigandParser().parse(config.crystal_ligand)
        except Dock2MDError as exc:
            raise ValidationError(
                f"Could not parse crystal ligand '{config.crystal_ligand}': {exc}",
            ) from exc

        candidates = discover_ligand_candidates(config.dock_ligand)
        if len(candidates) != 1:
            raise ValidationError(
                f"'{config.dock_ligand}' contains {len(candidates)} "
                "molecules -- validate-docking requires exactly one "
                "dock ligand.",
                fix_suggestion="Point --dock-ligand at a single-molecule "
                               "SDF/MOL2/PDBQT file.",
            )

        preparer = LigandPreparer()
        prepared = preparer.prepare(candidates[0])

        workspace = Path(tempfile.mkdtemp(prefix="dock2md_validate_"))
        try:
            reference_sdf = prepared.write_sdf(workspace / "dock_ligand_reference.sdf")
            reference_ligand = LigandParser().parse(reference_sdf)

            #
            # The crystal ligand, mapped onto the SAME reference-ligand
            # identity every docked pose below is also mapped onto --
            # this is what makes the later index-paired RMSD valid
            # without a separate correspondence step per pose.
            #
            native_pose = DockingPose(pose_number=0, atoms=crystal_ligand_obj.atoms)
            try:
                native_mapping = AtomMapper(reference_ligand, native_pose).map()
            except Dock2MDError as exc:
                raise ValidationError(
                    "Could not map the crystal ligand onto the dock "
                    f"ligand's reference chemistry: {exc}",
                    fix_suggestion="Verify --crystal-ligand and "
                                   "--dock-ligand are the same compound.",
                ) from exc
            try:
                #
                # Issue #582: the crystal ligand is an observed structure
                # (its file usually carries no hydrogens) and the verdict is
                # a heavy-atom RMSD, so its hydrogens are not rebuilt: a
                # rebuilt hydrogen would be an invented atom in the
                # reference, and the F-C1 guard refused two Astex systems
                # (1S3V_TQD, 1XOQ_ROF) for hydrogens the comparison never
                # used. Docked poses still get the guard (BuildEngine).
                #
                native_ligand = CoordinateTransfer(
                    reference_ligand, native_mapping,
                    rebuild_hydrogens=False,
                ).transfer()
            except Dock2MDError as exc:
                raise ValidationError(
                    "The crystal ligand could not be placed on the dock "
                    f"ligand's chemistry before docking: {exc}",
                    fix_suggestion="No docking was run. This refusal concerns the crystal "
                                   "ligand's own coordinates (--crystal-ligand), which the "
                                   "validation uses as its reference, not a docked pose. "
                                   "Check that --crystal-ligand is the same compound, with the "
                                   "same stereochemistry, as --dock-ligand.",
                ) from exc

            runner_kwargs: dict = {}
            if config.engine in _SCORING_ENGINES:
                runner_kwargs = dict(
                    exhaustiveness=config.exhaustiveness,
                    num_modes=config.num_modes,
                )
                if config.seed is not None:
                    runner_kwargs["seed"] = config.seed
                if config.cpu is not None:
                    runner_kwargs["cpu"] = config.cpu
                if config.default_altloc is not None:
                    runner_kwargs["default_altloc"] = config.default_altloc

            runner = get_docking_runner(config.engine, **runner_kwargs)

            try:
                logger.info("Preparing receptor...")
                prepared_receptor = runner.prepare_receptor(config.receptor, workspace, box)
                logger.info("Preparing extracted ligand...")
                native_ligand_path = runner.prepare_ligand(prepared, workspace)
                logger.info("Running docking (%s)...", config.engine)
                raw_output = runner.execute(prepared_receptor, native_ligand_path, box, workspace)
            except DockingRunnerError as exc:
                raise ValidationError(f"Docking execution failed: {exc}") from exc

            logger.info("Comparing docked poses to crystal pose...")

            engine_adapter = get_engine_adapter(config.engine)
            records, scan_failures = engine_adapter.scan_scores([DockingUnit(path=raw_output)])
            if scan_failures or not records:
                message = scan_failures[0].message if scan_failures else "no score records produced"
                raise ValidationError(f"Docking produced no usable poses: {message}")

            records = sorted(records, key=lambda r: r.pose)
            direction = records[0].score.direction
            top_scored_record = (
                min(records, key=lambda r: r.score.value)
                if direction == ScoreDirection.LOWER_IS_BETTER
                else max(records, key=lambda r: r.score.value)
            )

            build_config = BuildConfig(
                receptor=config.receptor, docking=raw_output, ligand=reference_sdf,
                output_directory=output_dir, engine=config.engine, validate=True,
            )
            build_engine = BuildEngine(build_config, engine_adapter=engine_adapter)

            pose_results: list[PoseValidationResult] = []
            failed_poses: list[FailedPoseRecord] = []
            pose_ligands: dict[int, Ligand] = {}
            protein: Optional[Protein] = None
            score_by_pose = {record.pose: record.score.value for record in records}

            #
            # DD-116: `build_engine.reconstruct` re-parses the SAME
            # receptor and the SAME reference ligand file fresh, once
            # per pose -- `parser.py`'s "Reading receptor.../Loaded
            # receptor..."/"Reading ligand.../Loaded SDF ligand..." and
            # `chemistry.py`'s AtomMapper naming-ambiguity WARNING are
            # therefore byte-identical N times over (N = pose count),
            # for every real `validate-docking` run, not an occasional
            # edge case -- found via real user feedback ("the log is
            # huge, it can irritate users") against a real 6-9-pose
            # run. Deduplicated HERE ONLY, scoped narrowly to this
            # exact loop (removed again in `finally`, right below) --
            # `build`/`batch`'s OWN calls into the very same
            # `parser.py`/`chemistry.py` logger lines process a
            # DIFFERENT ligand each time, where an identical message
            # would mean something (or never actually recur), so
            # nothing there is touched or even reachable by this
            # filter once the loop exits.
            #
            dedup_filter = _DuplicateLogFilter()
            dedup_loggers = [logging.getLogger("dock2md.parser"), logging.getLogger("dock2md.chemistry")]
            for dedup_logger in dedup_loggers:
                dedup_logger.addFilter(dedup_filter)

            try:
                for record in records:
                    try:
                        complex_obj = build_engine.reconstruct(record.pose)
                    except Dock2MDError as exc:
                        #
                        # DD-444: the verdict is the top-scored pose's RMSD, so a
                        # top-scored pose that cannot be reconstructed still stops
                        # the run. Any other pose that cannot be (a docking engine
                        # can emit a strained pose that F-C1's hydrogen guard
                        # rightly refuses, e.g. GNINA seed 5, pose 3 of a
                        # propylphenol redock) is recorded and left out, and
                        # reported, rather than voiding the poses that did work.
                        #
                        if record.pose == top_scored_record.pose:
                            raise ValidationError(
                                f"Reconstruction failed for pose {record.pose}: {exc}",
                            ) from exc
                        failed_poses.append(FailedPoseRecord(
                            pose=record.pose, score=score_by_pose[record.pose], reason=str(exc),
                        ))
                        logger.warning(
                            "Pose %d could not be reconstructed and is left out of the "
                            "validation: %s", record.pose, exc,
                        )
                        continue

                    protein = complex_obj.protein

                    #
                    # DD-214 / WR-G01: Symmetry-corrected heavy-atom RMSD minimised
                    # over topological automorphisms. Both symmetry-corrected and
                    # raw index-paired RMSD are recorded for forensic transparency.
                    #
                    # M4: the rmsd_basis of each recorded `rmsd` is persisted
                    # explicitly. DD-214's invariant ("never returns an
                    # uncorrected number under a corrected name",
                    # symmetry_rmsd.SymmetryRMSDError) rules out a silent
                    # fallback, and a benchmark verdict built on a value
                    # whose basis silently differs pose-to-pose is not
                    # reproducible -- so a SymmetryRMSDError here is a hard
                    # failure, not an index-paired fallback with a warning.
                    # The only legitimate index-paired basis is the
                    # pre-existing path for inputs with no RDKit mol
                    # (coordinates-only), which was never claimed to be
                    # symmetry-corrected and is now labelled as such.
                    #
                    # M4 follow-up (nightly regression): the two failure
                    # classes below are NOT the same thing and must not
                    # share one refusal. "spyrmsd isn't installed" is an
                    # environment condition for this symmetry-correction
                    # path and affects every pose that requires it;
                    # coordinates-only validation does not require it.
                    # "This pair's symmetry RMSD can't be computed"
                    # is a real per-pose chemical finding. Both still stop
                    # the run: DD-214 forbids reporting an uncorrected
                    # number under the corrected name, so there is no
                    # fallback. What changes is attribution -- the first
                    # was being reported as a failure of pose 1, which it
                    # never was.
                    #
                    if native_ligand.rdkit_mol is not None and complex_obj.ligand.rdkit_mol is not None:
                        try:
                            sym_res = symmetry_corrected_rmsd(
                                native_ligand.rdkit_mol,
                                complex_obj.ligand.rdkit_mol,
                                minimize=False,
                            )
                            rmsd = sym_res.rmsd
                            raw_rmsd = sym_res.index_paired_rmsd
                            auto_count = sym_res.automorphism_count
                            rmsd_basis = "symmetry_corrected"
                        except SymmetryRMSDUnavailableError as exc:
                            #
                            # Environment, not chemistry: report it against
                            # the RUN, naming the exact remedy, and make
                            # clear it is not this pose's fault. Raising
                            # ValidationError here would repeat the
                            # original defect -- a missing optional
                            # dependency is not a validation failure.
                            #
                            raise SymmetryRMSDUnavailableError(
                                "Symmetry-corrected RMSD cannot be computed "
                                "in this environment, so the validation "
                                "verdict (DD-214 / WR-G01) cannot be "
                                "produced at all: "
                                f"{exc} This affects every pose, not pose "
                                f"{record.pose}, and is not a finding about "
                                "this ligand pair.",
                                fix_suggestion=getattr(
                                    exc, "fix_suggestion", None,
                                ) or 'pip install "dock2md[docking]"',
                            ) from exc
                        except SymmetryRMSDError as exc:
                            raise ValidationError(
                                f"Symmetry-corrected RMSD failed for pose "
                                f"{record.pose}: {exc}. The validation "
                                "verdict (DD-214 / WR-G01) is governed "
                                "strictly by symmetry-corrected RMSD, so it "
                                "is never computed on a silently different "
                                "(index-paired) basis; refusing rather than "
                                "recording a basis the report cannot attest "
                                "to."
                            ) from exc
                    else:
                        raw_rmsd = _heavy_atom_rmsd(native_ligand, complex_obj.ligand)
                        rmsd = raw_rmsd
                        auto_count = 1
                        rmsd_basis = "index_paired"

                    pose_results.append(
                        PoseValidationResult(
                            pose=record.pose,
                            score=score_by_pose[record.pose],
                            rmsd=rmsd,
                            raw_rmsd=raw_rmsd,
                            automorphism_count=auto_count,
                            rmsd_basis=rmsd_basis,
                        )
                    )
                    pose_ligands[record.pose] = complex_obj.ligand

                    if config.keep_pose_complexes:
                        ComplexWriter(output_dir / "complexes", overwrite=config.overwrite).write(
                            protein=complex_obj.protein, ligand=complex_obj.ligand,
                            identifier="dock_ligand", pose=record.pose, visualization=False,
                        )
            finally:
                for dedup_logger in dedup_loggers:
                    dedup_logger.removeFilter(dedup_filter)

            assert protein is not None  # `records` is non-empty (checked above)

            rmsd_by_pose = {p.pose: p.rmsd for p in pose_results}
            raw_rmsd_by_pose = {p.pose: p.raw_rmsd for p in pose_results}
            auto_by_pose = {p.pose: p.automorphism_count for p in pose_results}
            basis_by_pose = {p.pose: p.rmsd_basis for p in pose_results}
            top_scored_result = PoseValidationResult(
                pose=top_scored_record.pose,
                score=top_scored_record.score.value,
                rmsd=rmsd_by_pose[top_scored_record.pose],
                raw_rmsd=raw_rmsd_by_pose[top_scored_record.pose],
                automorphism_count=auto_by_pose[top_scored_record.pose],
                rmsd_basis=basis_by_pose[top_scored_record.pose],
            )
            best_rmsd_result = min(pose_results, key=lambda p: p.rmsd)
            status = _classify_status(top_scored_result.rmsd)
            sampling_status = _classify_sampling_status(
                best_rmsd_result.rmsd, poses_excluded=bool(failed_poses),
            )
            ranking_status = _classify_ranking_status(top_scored_result.rmsd)
            validation_status = "VALID"

            generated_files: list[str] = []

            sdf_path = write_docking_results_sdf(
                pose_ligands, pose_results, output_dir / "docking_results.sdf",
            )
            generated_files.append(sdf_path.name)

            pdb_path = write_multi_pose_complex(
                protein, native_ligand, pose_ligands, output_dir / "complex_all_poses.pdb",
            )
            generated_files.append(pdb_path.name)

            if render_figures:
                #
                # DD-118: one figure if the top-scored and best-RMSD
                # poses are the SAME pose (nothing more to show in a
                # second figure); otherwise both, clearly named so
                # neither is mistaken for the other. Each render is
                # wrapped separately -- a failure rendering one (a
                # PyMOL crash against an unusual structure, say) is
                # logged and skipped, never aborting the whole
                # validation run over a non-essential output.
                #
                same_pose = best_rmsd_result.pose == top_scored_result.pose
                figure_targets = [("top-scored", top_scored_result, VALIDATION_FIGURE_FILE
                                    if same_pose else VALIDATION_FIGURE_FILE_TOP_SCORED)]
                if not same_pose:
                    figure_targets.append(("best-RMSD", best_rmsd_result, VALIDATION_FIGURE_FILE_BEST_RMSD))

                for label, pose_result, filename in figure_targets:
                    #
                    # Real user report: a large receptor's ray-traced
                    # render can take a couple of minutes at
                    # publication resolution, and with no line printed
                    # between "Comparing docked poses..." and the final
                    # summary, that looked identical to a hang. This
                    # line exists so it never does, regardless of how
                    # long the render actually takes.
                    #
                    logger.info(
                        "Rendering %s-pose overlay figure (pose %d) -- this can take a "
                        "minute or more at publication resolution...",
                        label, pose_result.pose,
                    )
                    try:
                        figure_path = render_pose_overlay_figure(
                            protein, native_ligand, pose_ligands[pose_result.pose],
                            pose_result.pose, output_dir / filename,
                        )
                        generated_files.append(figure_path.name)
                    except Exception as exc:
                        logger.warning(
                            "Could not render the %s-pose overlay figure (pose %d): %s",
                            label, pose_result.pose, exc,
                        )

            report = ValidationReport(
                engine=config.engine,
                dock_ligand=str(config.dock_ligand),
                crystal_ligand=str(config.crystal_ligand),
                receptor=str(config.receptor),
                autobox_center=box.center,
                autobox_size=box.size,
                num_poses=len(pose_results),
                poses=pose_results,
                top_scored_pose=top_scored_result.pose,
                top_scored_score=top_scored_result.score,
                top_scored_rmsd=top_scored_result.rmsd,
                best_rmsd=best_rmsd_result.rmsd,
                best_rmsd_pose=best_rmsd_result.pose,
                status=status,
                top_scored_raw_rmsd=top_scored_result.raw_rmsd,
                automorphism_count=top_scored_result.automorphism_count,
                top_scored_rmsd_basis=top_scored_result.rmsd_basis,
                generated_files=generated_files,
                validation_status=validation_status,
                sampling_status=sampling_status,
                ranking_status=ranking_status,
                failed_poses=failed_poses,
            )

            txt_path, json_path = write_validation_reports(report, output_dir)
            report.generated_files.extend([txt_path.name, json_path.name])

            logger.info(
                "Redocking validation complete: %s (sampling: %s, ranking: %s, top-scored pose %d, RMSD %.2f A, best RMSD %.2f A).",
                status, sampling_status, ranking_status, top_scored_result.pose, top_scored_result.rmsd, best_rmsd_result.rmsd,
            )

            return report
        finally:
            shutil.rmtree(workspace, ignore_errors=True)


# ==========================================================
# Output writers
# ==========================================================


def write_docking_results_sdf(
    pose_ligands: dict[int, Ligand],
    pose_results: list[PoseValidationResult],
    path: Path,
) -> Path:
    """One SD record per returned pose, tagged with pose/score/RMSD."""

    from rdkit import Chem

    rmsd_by_pose = {p.pose: p.rmsd for p in pose_results}
    raw_rmsd_by_pose = {p.pose: p.raw_rmsd for p in pose_results}
    auto_by_pose = {p.pose: p.automorphism_count for p in pose_results}
    basis_by_pose = {p.pose: p.rmsd_basis for p in pose_results}
    score_by_pose = {p.pose: p.score for p in pose_results}

    writer = Chem.SDWriter(str(path))
    try:
        for pose in sorted(pose_ligands):
            ligand = pose_ligands[pose]
            if ligand.rdkit_mol is None:
                continue
            mol = Chem.Mol(ligand.rdkit_mol)
            mol.SetProp("_Name", f"pose_{pose}")
            mol.SetProp("pose", str(pose))
            mol.SetProp("docking_score", f"{score_by_pose[pose]:.4f}")
            mol.SetProp("rmsd_angstrom", f"{rmsd_by_pose[pose]:.4f}")
            if raw_rmsd_by_pose[pose] is not None:
                mol.SetProp("raw_rmsd_angstrom", f"{raw_rmsd_by_pose[pose]:.4f}")
            mol.SetProp("automorphism_count", str(auto_by_pose[pose]))
            mol.SetProp("rmsd_basis", basis_by_pose[pose])
            writer.write(mol)
    finally:
        writer.close()

    return path


def write_multi_pose_complex(
    protein: Protein,
    native_ligand: Ligand,
    pose_ligands: dict[int, Ligand],
    path: Path,
) -> Path:
    """
    Build `complex_all_poses.pdb`: the receptor, the crystal ("REF")
    ligand, and every docked pose ("P01", "P02", ...) as distinct
    HETATM residues -- opens directly in PyMOL/ChimeraX/VMD with each
    pose independently hide/show-able by residue name/number, no
    manual editing required.

    The crystal ligand and the docked poses get DIFFERENT ligand chain
    IDs (not just different residue names). Residue name is the
    correct, complete identifier, but several common viewers'
    structure trees (e.g. Discovery Studio Visualizer's "Ligand
    Groups" panel) label each HETATM group by chain first and only
    reveal the residue name on hover/expand -- with everything sharing
    one chain, a 9-pose file renders as ten indistinguishable "L" rows
    with no visual cue for which one is the real crystal pose. A
    separate chain for `REF` makes that distinction visible at a
    glance, with zero extra effort from the user.
    """

    writer = PDBWriter()
    writer.add_original_protein(protein)
    reference_chain_id = resolve_ligand_chain_id(protein.chain_ids)
    poses_chain_id = resolve_ligand_chain_id(
        (*protein.chain_ids, reference_chain_id),
    )

    ref_atoms = [
        replace(atom, residue_name="REF", residue_index=1)
        for atom in native_ligand.atoms
    ]
    writer.add_ligand(replace(native_ligand, atoms=ref_atoms), chain_id=reference_chain_id)

    for residue_index, pose in enumerate(sorted(pose_ligands), start=2):
        ligand = pose_ligands[pose]
        residue_name = f"P{pose:02d}"
        pose_atoms = [
            replace(atom, residue_name=residue_name, residue_index=residue_index)
            for atom in ligand.atoms
        ]
        writer.add_ligand(replace(ligand, atoms=pose_atoms), chain_id=poses_chain_id)

    writer.write(path, overwrite=True)
    return path


def write_validation_reports(report: ValidationReport, output_dir: Path) -> tuple[Path, Path]:
    """Writes `validation_report.txt` and `validation_report.json`."""

    txt_path = output_dir / "validation_report.txt"
    json_path = output_dir / "validation_report.json"

    raw_rmsd_str = (
        f", raw RMSD={report.top_scored_raw_rmsd:.2f} A"
        if report.top_scored_raw_rmsd is not None
        else ""
    )
    lines = [
        "Dock2MD Docking Validation",
        "==========================",
        "",
        f"Engine:            {report.engine}",
        f"Docking ligand:    {report.dock_ligand}",
        f"Crystal ligand:    {report.crystal_ligand}",
        f"Receptor:          {report.receptor}",
        "Autobox:           center="
        f"({report.autobox_center[0]:.3f}, {report.autobox_center[1]:.3f}, {report.autobox_center[2]:.3f}) "
        f"size=({report.autobox_size[0]:.3f}, {report.autobox_size[1]:.3f}, {report.autobox_size[2]:.3f})",
        (
            f"Number of poses:   {report.num_poses}"
            if not report.failed_poses
            else f"Number of poses:   {report.num_poses} of "
                 f"{report.num_poses + len(report.failed_poses)} docked "
                 f"({len(report.failed_poses)} could not be reconstructed, see below)"
        ),
        f"Automorphisms:     {report.automorphism_count}",
        "",
        f"Top-scored pose:   {report.top_scored_pose} "
        f"(score={report.top_scored_score:.4f}, RMSD={report.top_scored_rmsd:.2f} A{raw_rmsd_str})",
        f"Lowest RMSD:       pose {report.best_rmsd_pose} (RMSD={report.best_rmsd:.2f} A)",
        f"Validation status: {report.validation_status}",
        f"Sampling status:   {report.sampling_status}",
        f"Ranking status:    {report.ranking_status}",
        f"Legacy status:     {report.status}",
        "",
        f"{'Pose':<7} {'Score':<10} {'RMSD (Sym)':<12} {'Raw RMSD':<12} {'Automorphisms':<14} {'RMSD basis'}",
    ]
    for pose in report.poses:
        raw_val = f"{pose.raw_rmsd:.2f} A" if pose.raw_rmsd is not None else "N/A"
        lines.append(
            f"{pose.pose:<7} {pose.score:<10.2f} {pose.rmsd:<12.2f} {raw_val:<12} "
            f"{pose.automorphism_count:<14} {pose.rmsd_basis}"
        )
    if report.failed_poses:
        lines.append("")
        lines.append("Poses left out (could not be reconstructed; not part of the RMSD figures above):")
        for failed in report.failed_poses:
            lines.append(f"  pose {failed.pose} (score={failed.score:.4f}): {failed.reason}")
        lines.append(
            "A sampling FAILURE cannot be attested with poses left out, so it is reported as INCOMPLETE; "
            "a SUCCESS and the top-scored pose's status are unaffected."
        )
    lines.append("")
    lines.append("Generated files:")
    for name in (*report.generated_files, txt_path.name, json_path.name):
        lines.append(f"  {name}")

    txt_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    json_path.write_text(json.dumps(report.to_dict(), indent=2) + "\n", encoding="utf-8")

    return txt_path, json_path
