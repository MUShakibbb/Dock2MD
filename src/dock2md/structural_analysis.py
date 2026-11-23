"""
structural_analysis.py

DD-068: RMSD, RMSF, radius of gyration (MDAnalysis), and solvent-
accessible surface area (`gmx sasa`) analyzers -- each a separate,
independently testable class over a `PreparedTrajectory`
(trajectory_preparation.py), each returning one frozen, structured
result. Never renders text/markdown itself; see analysis_report.py for
the separate rendering layer (DD-068's own "analysis" vs. "report"
separation, per explicit project design guidance).

Real findings from manual verification (all confirmed via real,
hands-on MDAnalysis/`gmx sasa` runs against a real, 21-frame,
PBC-whole trajectory before this module was written)
-------------------------------------------------------------
* **RMSF requires alignment first -- a real, non-negligible effect,
  not an academic nicety.** Computing `MDAnalysis.analysis.rms.RMSF`
  directly against an unaligned trajectory vs. after
  `MDAnalysis.analysis.align.AlignTraj` (both against the same
  real 21-frame trajectory) produced a real max per-residue difference
  of ~0.048 nm against a ~0.22 nm mean -- large enough to materially
  change which residues look most mobile. `RMSFAnalyzer` always aligns
  (via an in-memory `AlignTraj` copy, never mutating the caller's own
  `Universe`) before computing RMSF.
* **MDAnalysis 2.10.0 has no built-in SASA analyzer** (`from
  MDAnalysis.analysis import sasa` raises `ImportError`). Per the
  Implementation Replacement Principle, `SASAAnalyzer` orchestrates
  `gmx sasa` (a real subprocess) rather than pulling in a new SASA
  library (e.g. `freesasa`, not installed and not otherwise a Dock2MD
  dependency) -- the same authoritative-tool-orchestration precedent
  `PreparationEngine`/`SimulationEngine` already established.
* **`gmx sasa`'s `-surface`/`-output` selection arguments need no
  ligand-specific index-group merge here.** `PreparedTrajectory`'s own
  structure/trajectory are already protein+ligand-only (real, verified
  consequence of `trajectory_preparation.py`'s own `gmx trjconv -pbc
  mol -center` step against the merged group) -- `gmx sasa`'s own
  default "System" group (index 0) already covers the full complex
  surface with no further group construction. Only the ligand-only
  `-output` group needs a real `gmx make_ndx` listing pass to learn
  its (real, receptor/ligand-composition-dependent) group number.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import csv
from dataclasses import dataclass
from pathlib import Path
from typing import Optional

from .dependency_tracking import record_use
from .docking_runner import resolve_binary
from .exceptions import AnalysisError, DockingRunnerError
from .trajectory_preparation import PreparedTrajectory, list_ndx_groups, run_gmx_command
from .optional_imports import optional_dependency

_DEFAULT_RMSD_SELECTION = "protein and backbone"
_DEFAULT_RMSF_SELECTION = "protein and name CA"


def _load_universe(prepared_trajectory: PreparedTrajectory):
    """
    One shared `Universe` construction point -- always `.gro` +
    `.xtc`, never `.tpr` (see module docstring / trajectory_preparation.py
    for why MDAnalysis 2.10.0 cannot read this project's real `.tpr`
    files). Deferred import: MDAnalysis is an optional runtime
    dependency, same pattern `plip_runner.py` already uses for PLIP.
    """

    try:
        import MDAnalysis as mda
    except ImportError as exc:
        raise AnalysisError(
            "MDAnalysis is not installed in the active Python environment.",
            fix_suggestion=(
                "Install it with 'pip install MDAnalysis==2.10.0' "
                "(or 'conda env create -f environment-md-gromacs.yml' for "
                "GROMACS MD, 'environment-md-openmm.yml' for OpenMM), then "
                "re-run this command."
            ),
        ) from exc

    record_use("mdanalysis", detail="trajectory analysis")
    return mda.Universe(str(prepared_trajectory.structure_path), str(prepared_trajectory.trajectory_path))


# ==========================================================
# RMSD
# ==========================================================


@dataclass(frozen=True, slots=True)
class RMSDSeries:
    selection: str
    reference_frame: int
    times_ps: tuple[float, ...]
    values_nm: tuple[float, ...]
    # DD-127/G5: when set, `selection` was the SUPERPOSITION group and this
    # is the group the reported values were measured on. `None` means the
    # two coincide -- MDAnalysis's default, and every pre-G5 series.
    measured_selection: Optional[str] = None


class RMSDAnalyzer:
    """
    Real, best-fit-superposition RMSD (MDAnalysis's own convention) vs. one
    reference frame.

    Two distinct quantities are available and must not be confused:

    - `measured_selection=None` (default, unchanged behavior): superpose
      on `selection` and measure on the same atoms. For a ligand
      selection this reports the ligand's INTERNAL conformational change,
      because removing the ligand's own translation/rotation is exactly
      what the superposition does.

    - `measured_selection` given: superpose on `selection` (normally the
      receptor) and measure on `measured_selection` (normally the
      ligand). This is *pose drift within the binding site*, and it is a
      different quantity from the first.

    The distinction is the reason `ligand_rmsd` is exposed as its own
    capability rather than as a free-text selection key: a caller
    supplying a ligand selection to the single-group form would silently
    obtain internal conformational RMSD while believing they had measured
    pose stability.
    """

    def run(
        self, prepared_trajectory: PreparedTrajectory, *,
        selection: str = _DEFAULT_RMSD_SELECTION, reference_frame: int = 0,
        measured_selection: Optional[str] = None,
    ) -> RMSDSeries:
        with optional_dependency("mdanalysis", needed_for="RMSD analysis"):
            from MDAnalysis.analysis import rms

        u = _load_universe(prepared_trajectory)
        if not u.select_atoms(selection):
            raise AnalysisError(f"RMSD selection {selection!r} matched no atoms.")

        if measured_selection is None:
            result = rms.RMSD(u, u, select=selection, ref_frame=reference_frame).run()
            values_nm = tuple(float(row[2]) / 10.0 for row in result.results.rmsd)
        else:
            if not u.select_atoms(measured_selection):
                raise AnalysisError(
                    f"RMSD measured selection {measured_selection!r} matched no atoms.",
                )
            # `groupselections` reports each extra group's RMSD AFTER the
            # superposition defined by `select` -- column 3 onward.
            result = rms.RMSD(
                u, u, select=selection, groupselections=[measured_selection],
                ref_frame=reference_frame,
            ).run()
            values_nm = tuple(float(row[3]) / 10.0 for row in result.results.rmsd)

        times_ps = tuple(float(row[1]) for row in result.results.rmsd)
        return RMSDSeries(
            selection=selection, reference_frame=reference_frame,
            times_ps=times_ps, values_nm=values_nm,
            measured_selection=measured_selection,
        )


def write_rmsd_csv(series: RMSDSeries, path: Path) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["time_ps", "rmsd_nm"])
        for t, v in zip(series.times_ps, series.values_nm):
            writer.writerow([t, v])


# ==========================================================
# RMSF
# ==========================================================


@dataclass(frozen=True, slots=True)
class RMSFProfile:
    selection: str
    alignment_reference_frame: int
    residue_ids: tuple[int, ...]
    values_nm: tuple[float, ...]


class RMSFAnalyzer:
    """
    Per-residue RMSF -- always aligns to `alignment_reference_frame`
    first (see module docstring: a real, measured requirement, not
    optional polish). Alignment happens on an in-memory copy; the
    caller's own trajectory file is never modified.
    """

    def run(
        self, prepared_trajectory: PreparedTrajectory, *,
        selection: str = _DEFAULT_RMSF_SELECTION, alignment_reference_frame: int = 0,
    ) -> RMSFProfile:
        with optional_dependency("mdanalysis", needed_for="RMSF analysis"):
            from MDAnalysis.analysis import align, rms

        u = _load_universe(prepared_trajectory)
        atoms = u.select_atoms(selection)
        if not atoms:
            raise AnalysisError(f"RMSF selection {selection!r} matched no atoms.")
        # DD-356 (DN-036): RMSF over one frame is exactly 0.0 for every residue, and it was reported
        # as a result with exit 0. Refused instead.
        if len(u.trajectory) < 2:
            raise AnalysisError(
                f"RMSF needs at least 2 frames; the trajectory '{prepared_trajectory.trajectory_path}' "
                f"has {len(u.trajectory)}. Lengthen 'protocol.production_length_ns' or shorten "
                "'protocol.trajectory_interval_ps'.",
            )

        ref = _load_universe(prepared_trajectory)
        ref.trajectory[alignment_reference_frame]
        align.AlignTraj(u, ref, select=selection, in_memory=True).run()

        result = rms.RMSF(atoms).run()
        return RMSFProfile(
            selection=selection, alignment_reference_frame=alignment_reference_frame,
            residue_ids=tuple(int(r) for r in atoms.resids),
            values_nm=tuple(float(v) / 10.0 for v in result.results.rmsf),
        )


def write_rmsf_csv(profile: RMSFProfile, path: Path) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["residue_id", "rmsf_nm"])
        for resid, value in zip(profile.residue_ids, profile.values_nm):
            writer.writerow([resid, value])


# ==========================================================
# Radius of Gyration
# ==========================================================


@dataclass(frozen=True, slots=True)
class RadiusOfGyrationSeries:
    selection: str
    times_ps: tuple[float, ...]
    values_nm: tuple[float, ...]


class RadiusOfGyrationAnalyzer:
    """
    Radius of gyration over the trajectory -- translation/rotation-
    invariant, no alignment needed (unlike RMSF). Defaults to the
    ligand (`PreparedTrajectory.ligand_selection`) since ligand
    conformational compactness is the scientifically typical use --
    an explicit `selection` overrides this for e.g. a protein domain.
    DD-070: for a protein-only (apo) trajectory (`ligand_selection is
    None`), falls back to `"protein"` -- protein compactness is a
    standard, unremarkable apo readout, not a new capability.
    """

    def run(
        self, prepared_trajectory: PreparedTrajectory, *, selection: Optional[str] = None,
    ) -> RadiusOfGyrationSeries:
        selection = selection or prepared_trajectory.ligand_selection or "protein"
        u = _load_universe(prepared_trajectory)
        atoms = u.select_atoms(selection)
        if not atoms:
            raise AnalysisError(f"Radius-of-gyration selection {selection!r} matched no atoms.")

        times_ps: list[float] = []
        values_nm: list[float] = []
        for ts in u.trajectory:
            times_ps.append(float(ts.time))
            values_nm.append(float(atoms.radius_of_gyration()) / 10.0)

        return RadiusOfGyrationSeries(
            selection=selection, times_ps=tuple(times_ps), values_nm=tuple(values_nm),
        )


def write_radius_of_gyration_csv(series: RadiusOfGyrationSeries, path: Path) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["time_ps", "radius_of_gyration_nm"])
        for t, v in zip(series.times_ps, series.values_nm):
            writer.writerow([t, v])


# ==========================================================
# SASA
# ==========================================================


@dataclass(frozen=True, slots=True)
class SASASeries:
    surface_selection: str
    output_selection: str
    times_ps: tuple[float, ...]
    surface_values_nm2: tuple[float, ...]
    output_values_nm2: tuple[float, ...]


class SASAAnalyzer:
    """
    Real `gmx sasa` orchestration -- `-surface` is always the full
    complex (`PreparedTrajectory`'s own structure/trajectory, already
    protein+ligand-only); `-output` is the ligand-only subset, whose
    real group number is looked up fresh via `gmx make_ndx` (never
    assumed -- see module docstring).

    DD-070: ligand SASA is undefined for a protein-only (apo)
    trajectory -- `run()` refuses rather than silently redefining this
    analyzer into a different (new) protein-only-SASA capability.
    """

    def __init__(self, *, gmx_bin: Optional[str] = None, timeout: Optional[float] = None):
        self.gmx_bin = gmx_bin
        self.timeout = timeout

    def run(self, prepared_trajectory: PreparedTrajectory, workspace: Path) -> SASASeries:
        if prepared_trajectory.ligand_residue_name is None:
            raise AnalysisError(
                "SASA is a ligand-relative capability (complex vs. "
                "ligand-only surface area) -- undefined for a "
                "protein-only (apo) trajectory, which has no ligand.",
            )
        try:
            gmx = resolve_binary("gmx", override=self.gmx_bin)
        except DockingRunnerError as exc:
            raise AnalysisError(str(exc)) from exc

        workspace = Path(workspace)
        workspace.mkdir(parents=True, exist_ok=True)

        groups = list_ndx_groups(
            gmx, prepared_trajectory.structure_path, None, workspace, self.timeout,
        )
        ligand_name = prepared_trajectory.ligand_residue_name
        if ligand_name not in groups:
            raise AnalysisError(
                f"'gmx make_ndx' reported no group named {ligand_name!r} "
                f"for '{prepared_trajectory.structure_path}'. Groups found: "
                f"{sorted(groups)}.",
            )
        ligand_group_num = groups[ligand_name]

        sasa_xvg = workspace / "sasa.xvg"
        run_gmx_command(
            gmx,
            [
                "sasa", "-s", str(prepared_trajectory.structure_path),
                "-f", str(prepared_trajectory.trajectory_path),
                "-surface", "group 0", "-output", f"group {ligand_group_num}",
                "-o", str(sasa_xvg), "-xvg", "none",
            ],
            cwd=workspace, timeout=self.timeout,
        )

        times_ps: list[float] = []
        surface_values: list[float] = []
        output_values: list[float] = []
        for line in sasa_xvg.read_text(encoding="utf-8").splitlines():
            stripped = line.strip()
            if not stripped:
                continue
            columns = stripped.split()
            times_ps.append(float(columns[0]))
            surface_values.append(float(columns[1]))
            output_values.append(float(columns[2]))

        return SASASeries(
            surface_selection="group 0 (complex)",
            output_selection=f"group {ligand_group_num} ({ligand_name})",
            times_ps=tuple(times_ps),
            surface_values_nm2=tuple(surface_values),
            output_values_nm2=tuple(output_values),
        )


def write_sasa_csv(series: SASASeries, path: Path) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["time_ps", "complex_sasa_nm2", "ligand_sasa_nm2"])
        for t, s, o in zip(series.times_ps, series.surface_values_nm2, series.output_values_nm2):
            writer.writerow([t, s, o])
