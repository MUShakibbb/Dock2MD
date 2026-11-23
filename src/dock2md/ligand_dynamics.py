"""
ligand_dynamics.py

DD-100 Slice 3: ligand-centric trajectory analyses -- center-of-mass
displacement (does the ligand stay in the binding site or drift?).
Ligand dihedral evolution is deliberately not implemented here and is
deferred to DD-101. This is a ligand-required capability, undefined for
a protein-only (apo) trajectory, same "refuse clearly rather than
silently redefine the capability" pattern
`SASAAnalyzer`/`TrajectoryInteractionAnalyzer` already establish.

Reference frame, confirmed with the project owner before implementation
-------------------------------------------------------------
Ligand COM is measured after aligning the trajectory to the PROTEIN
(`"protein and backbone"`, matching `RMSDAnalyzer`'s own default
selection) -- never the ligand itself. This removes whole-system
translation/rotation so the reported motion reflects the ligand's real
movement relative to the protein (binding-site drift), the same
"fit first, then measure" convention `RMSDAnalyzer`/`RMSFAnalyzer`
already use. Displacement is reported relative to one reference
frame's COM (RMSD-style single scalar time series), not as raw
absolute coordinates alone.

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

import numpy as np

from .exceptions import AnalysisError
from .trajectory_preparation import PreparedTrajectory
from .optional_imports import optional_dependency

_DEFAULT_ALIGNMENT_SELECTION = "protein and backbone"


# ==========================================================
# Ligand center-of-mass displacement
# ==========================================================


@dataclass(frozen=True, slots=True)
class LigandCOMSeries:
    alignment_selection: str
    ligand_selection: str
    alignment_reference_frame: int
    times_ps: tuple[float, ...]
    com_nm: tuple[tuple[float, float, float], ...]
    displacement_nm: tuple[float, ...]


class LigandCOMAnalyzer:
    """
    Ligand center-of-mass position/displacement over the trajectory,
    measured after fitting to the protein (see module docstring) --
    undefined for a protein-only (apo) trajectory, which has no ligand.
    """

    def run(
        self, prepared_trajectory: PreparedTrajectory, *,
        alignment_selection: str = _DEFAULT_ALIGNMENT_SELECTION, alignment_reference_frame: int = 0,
    ) -> LigandCOMSeries:
        if prepared_trajectory.ligand_selection is None:
            raise AnalysisError(
                "Ligand COM displacement requires a ligand -- undefined for "
                "a protein-only (apo) trajectory, which has no ligand.",
            )

        with optional_dependency("mdanalysis", needed_for="ligand dynamics (COM displacement)"):
            import MDAnalysis as mda
            from MDAnalysis.analysis import align

        from .dependency_tracking import record_use

        record_use("mdanalysis", detail="ligand dynamics (COM displacement)")
        u = mda.Universe(str(prepared_trajectory.structure_path), str(prepared_trajectory.trajectory_path))
        ligand = u.select_atoms(prepared_trajectory.ligand_selection)
        if not ligand:
            raise AnalysisError(
                f"Ligand selection {prepared_trajectory.ligand_selection!r} matched no atoms.",
            )
        if not u.select_atoms(alignment_selection):
            raise AnalysisError(f"Alignment selection {alignment_selection!r} matched no atoms.")

        ref = mda.Universe(str(prepared_trajectory.structure_path), str(prepared_trajectory.trajectory_path))
        ref.trajectory[alignment_reference_frame]
        align.AlignTraj(u, ref, select=alignment_selection, in_memory=True).run()

        times_ps: list[float] = []
        coms = np.zeros((len(u.trajectory), 3), dtype=np.float64)
        for i, ts in enumerate(u.trajectory):
            coms[i] = ligand.center_of_mass()
            times_ps.append(float(ts.time))

        reference_com = coms[alignment_reference_frame]
        displacement_nm = np.linalg.norm(coms - reference_com, axis=1) / 10.0
        com_nm = coms / 10.0

        return LigandCOMSeries(
            alignment_selection=alignment_selection,
            ligand_selection=prepared_trajectory.ligand_selection,
            alignment_reference_frame=alignment_reference_frame,
            times_ps=tuple(times_ps),
            com_nm=tuple(tuple(float(v) for v in row) for row in com_nm),
            displacement_nm=tuple(float(v) for v in displacement_nm),
        )


def write_ligand_com_csv(series: LigandCOMSeries, path: Path) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["time_ps", "com_x_nm", "com_y_nm", "com_z_nm", "displacement_nm"])
        for t, (x, y, z), disp in zip(series.times_ps, series.com_nm, series.displacement_nm):
            writer.writerow([t, x, y, z, disp])
