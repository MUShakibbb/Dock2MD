"""
dssp_analysis.py

DD-100 Slice 4: per-frame DSSP secondary-structure classification over
the trajectory (`MDAnalysis.analysis.dssp.DSSP`). Unlike RMSF/PCA/
covariance/DCCM, this needs no prior alignment -- DSSP classifies each
frame's backbone geometry independently, not a fluctuation relative to
other frames.

Real, confirmed finding (checked directly, before implementation,
because DD-100's own original scoping note assumed a new dependency
was needed)
-------------------------------------------------------------
`MDAnalysis==2.10.0` (already a mandatory, pinned dependency) vendors
its own rewritten copy of the `pydssp` v0.9.0 algorithm
(`MDAnalysis.analysis.dssp.pydssp_numpy`), used automatically unless a
caller explicitly imports the real external `pydssp` package. **No new
dependency is needed** -- DD-100's original text ("DSSP needs `pydssp`
added to pyproject.toml/environment.yml") was wrong, corrected here
before implementing rather than carried forward as an assumption.
Confirmed directly against a real 101-frame trajectory: real DSSP
codes (H/E/-) came back with no import error and no extra package
installed, residue count matched the trajectory's own real Ca count.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import csv
from collections import Counter
from dataclasses import dataclass
from pathlib import Path

from .exceptions import AnalysisError
from .trajectory_preparation import PreparedTrajectory
from .optional_imports import optional_dependency

_DEFAULT_SELECTION = "protein"


@dataclass(frozen=True, slots=True)
class DSSPSeries:
    selection: str
    residue_ids: tuple[int, ...]
    times_ps: tuple[float, ...]
    codes: tuple[tuple[str, ...], ...]  # codes[frame_index][residue_index]


class DSSPAnalyzer:
    """Per-frame DSSP secondary-structure code (H/E/-, etc.) for every residue -- no alignment needed."""

    def run(self, prepared_trajectory: PreparedTrajectory, *, selection: str = _DEFAULT_SELECTION) -> DSSPSeries:
        with optional_dependency("mdanalysis", needed_for="secondary-structure (DSSP) analysis"):
            import MDAnalysis as mda
            from MDAnalysis.analysis.dssp import DSSP

        from .dependency_tracking import record_use

        record_use("mdanalysis", detail="secondary structure (DSSP)")
        u = mda.Universe(str(prepared_trajectory.structure_path), str(prepared_trajectory.trajectory_path))
        atoms = u.select_atoms(selection)
        if not atoms:
            raise AnalysisError(f"DSSP selection {selection!r} matched no atoms.")

        residue_ids = tuple(int(r) for r in atoms.select_atoms("name CA").resids)

        times_ps = tuple(float(ts.time) for ts in u.trajectory)
        result = DSSP(atoms).run()

        codes = tuple(tuple(str(code) for code in frame_codes) for frame_codes in result.results.dssp)
        return DSSPSeries(selection=selection, residue_ids=residue_ids, times_ps=times_ps, codes=codes)


def write_dssp_csv(series: DSSPSeries, path: Path) -> None:
    """One row per frame, one column per residue -- the raw code matrix."""

    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["time_ps", *[str(r) for r in series.residue_ids]])
        for t, frame_codes in zip(series.times_ps, series.codes):
            writer.writerow([t, *frame_codes])


def write_dssp_summary_csv(series: DSSPSeries, path: Path) -> None:
    """One row per residue -- the fraction of analyzed frames spent in each observed code, most common first."""

    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    n_frames = len(series.times_ps)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["residue_id", "most_common_code", "most_common_fraction"])
        for i, resid in enumerate(series.residue_ids):
            counts = Counter(frame_codes[i] for frame_codes in series.codes)
            most_common_code, most_common_count = counts.most_common(1)[0]
            writer.writerow([resid, most_common_code, f"{most_common_count / n_frames:.4f}"])
