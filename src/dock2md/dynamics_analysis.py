"""
dynamics_analysis.py

DD-100 Slice 2: PCA (essential dynamics), residue covariance, and DCCM
(dynamic cross-correlation matrix) -- grouped in one module per DD-100's
own scoping ("DCCM and PCA both build on covariance information;
implementing them together reduces duplicated work"). All three share
one aligned-Ca-coordinate computation, mirroring `RMSFAnalyzer`'s own
real, confirmed finding that alignment must happen first
(structural_analysis.py's own module docstring) -- alignment always
happens on an in-memory copy, never mutating the caller's own
trajectory file.

Real, confirmed shapes (manual verification against a real, 101-frame
apo production trajectory before this module was written)
-------------------------------------------------------------
* `MDAnalysis.analysis.pca.PCA` computed against an already-aligned
  (`align.AlignTraj(..., in_memory=True)`) universe, with `align=False`,
  gives real, meaningful `p_components`/`variance`/`cumulated_variance`
  -- passing `align=True` would re-align a second time against PCA's
  own internal reference, redundant with the alignment this module
  already performs.
* Residue covariance is computed directly from aligned Ca fluctuation
  vectors (`cov[i,j] = mean_frames(dot(dr_i, dr_j))`), not derived from
  PCA's eigendecomposition -- reconstructing a full covariance matrix
  from a truncated PCA basis would only be an approximation, and the
  direct computation is no more expensive. DCCM is this same matrix
  normalized by each residue's own variance (`cov[i,j] /
  sqrt(cov[i,i]*cov[j,j])`), the standard Ichiye/Karplus convention --
  confirmed diagonal is exactly 1.0 and off-diagonal values fall in
  [-1, 1] against real data.
* Scope note: this module reports residue-residue (Ca) covariance, not
  the full atomic 3N x 3N coordinate covariance matrix PCA operates on
  internally -- the residue-reduced form is what DCCM heatmaps and
  published "covariance matrix" figures actually show, and is
  tractable to write as a CSV for a several-hundred-residue protein
  where the full atomic matrix would not be.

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

_DEFAULT_SELECTION = "protein and name CA"


def _aligned_universe(prepared_trajectory: PreparedTrajectory, *, selection: str, alignment_reference_frame: int):
    """
    One shared alignment pass -- an in-memory `AlignTraj` copy, never
    mutating the caller's own trajectory file (same discipline
    `RMSFAnalyzer` already established).
    """

    with optional_dependency("mdanalysis", needed_for="dynamics analysis (RMSD/RMSF/PCA)"):
        import MDAnalysis as mda
        from MDAnalysis.analysis import align

    from .dependency_tracking import record_use

    record_use("mdanalysis", detail="dynamics analysis (RMSD/RMSF/PCA)")
    u = mda.Universe(str(prepared_trajectory.structure_path), str(prepared_trajectory.trajectory_path))
    atoms = u.select_atoms(selection)
    if not atoms:
        raise AnalysisError(f"Selection {selection!r} matched no atoms.")
    # DD-356 (DN-036): PCA, covariance and DCCM are fluctuations about the mean; one frame has none.
    # PCA raised MDAnalysis's own ValueError here; covariance and DCCM returned a matrix of zeros/NaN.
    if len(u.trajectory) < 2:
        raise AnalysisError(
            f"PCA, residue covariance and DCCM need at least 2 frames; the trajectory "
            f"'{prepared_trajectory.trajectory_path}' has {len(u.trajectory)}. Lengthen "
            "'protocol.production_length_ns' or shorten 'protocol.trajectory_interval_ps'.",
        )

    ref = mda.Universe(str(prepared_trajectory.structure_path), str(prepared_trajectory.trajectory_path))
    ref.trajectory[alignment_reference_frame]
    align.AlignTraj(u, ref, select=selection, in_memory=True).run()
    return u, atoms


def _positions_and_residues(prepared_trajectory: PreparedTrajectory, *, selection: str, alignment_reference_frame: int):
    u, atoms = _aligned_universe(
        prepared_trajectory, selection=selection, alignment_reference_frame=alignment_reference_frame,
    )
    n_atoms = len(atoms)
    n_frames = len(u.trajectory)
    positions = np.zeros((n_frames, n_atoms, 3), dtype=np.float64)
    for i, ts in enumerate(u.trajectory):
        positions[i] = atoms.positions
    return positions, tuple(int(r) for r in atoms.resids)


def _residue_covariance(positions: np.ndarray) -> np.ndarray:
    mean_pos = positions.mean(axis=0)
    fluctuation = positions - mean_pos
    n_frames = positions.shape[0]
    return np.einsum("fia,fja->ij", fluctuation, fluctuation) / n_frames


# ==========================================================
# PCA
# ==========================================================


@dataclass(frozen=True, slots=True)
class PCASeries:
    selection: str
    alignment_reference_frame: int
    n_components_reported: int
    variance_nm2: tuple[float, ...]
    cumulated_variance: tuple[float, ...]
    times_ps: tuple[float, ...]
    projection_nm: tuple[tuple[float, ...], ...]


class PCAAnalyzer:
    """
    Essential dynamics: principal component analysis over
    already-aligned Ca coordinates. Reports only the top
    `n_components_reported` components' per-frame projections (the
    practical, plottable "PC1(t)/PC2(t)" output researchers actually
    use), plus the full variance/cumulated-variance spectrum (needed to
    judge how many components actually matter).
    """

    def run(
        self, prepared_trajectory: PreparedTrajectory, *,
        selection: str = _DEFAULT_SELECTION, alignment_reference_frame: int = 0,
        n_components_reported: int = 3,
    ) -> PCASeries:
        with optional_dependency("mdanalysis", needed_for="principal-component analysis"):
            from MDAnalysis.analysis import pca as mda_pca

        u, atoms = _aligned_universe(
            prepared_trajectory, selection=selection, alignment_reference_frame=alignment_reference_frame,
        )

        p = mda_pca.PCA(u, select=selection, align=False, mean=None).run()

        n_available = p.results.variance.shape[0]
        n_reported = min(n_components_reported, n_available)
        if n_reported < 1:
            raise AnalysisError(f"PCA selection {selection!r} produced no components.")

        times_ps = tuple(float(ts.time) for ts in u.trajectory)
        projection_angstrom = p.transform(atoms, n_components=n_reported)
        projection_nm = tuple(tuple(float(v) / 10.0 for v in row) for row in projection_angstrom)

        return PCASeries(
            selection=selection, alignment_reference_frame=alignment_reference_frame,
            n_components_reported=n_reported,
            variance_nm2=tuple(float(v) / 100.0 for v in p.results.variance),
            cumulated_variance=tuple(float(v) for v in p.results.cumulated_variance),
            times_ps=times_ps, projection_nm=projection_nm,
        )


def write_pca_projection_csv(series: PCASeries, path: Path) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["time_ps", *[f"PC{i + 1}_nm" for i in range(series.n_components_reported)]])
        for t, row in zip(series.times_ps, series.projection_nm):
            writer.writerow([t, *row])


def write_pca_variance_csv(series: PCASeries, path: Path) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["component", "variance_nm2", "cumulated_variance"])
        for i, (var, cum) in enumerate(zip(series.variance_nm2, series.cumulated_variance)):
            writer.writerow([i + 1, var, cum])


# ==========================================================
# Residue covariance
# ==========================================================


@dataclass(frozen=True, slots=True)
class ResidueCovarianceMatrix:
    selection: str
    alignment_reference_frame: int
    residue_ids: tuple[int, ...]
    matrix_nm2: tuple[tuple[float, ...], ...]


class ResidueCovarianceAnalyzer:
    """Residue-residue (Ca) covariance -- see module docstring for the exact convention and scope note."""

    def run(
        self, prepared_trajectory: PreparedTrajectory, *,
        selection: str = _DEFAULT_SELECTION, alignment_reference_frame: int = 0,
    ) -> ResidueCovarianceMatrix:
        positions, residue_ids = _positions_and_residues(
            prepared_trajectory, selection=selection, alignment_reference_frame=alignment_reference_frame,
        )
        cov_angstrom2 = _residue_covariance(positions)
        cov_nm2 = cov_angstrom2 / 100.0
        return ResidueCovarianceMatrix(
            selection=selection, alignment_reference_frame=alignment_reference_frame,
            residue_ids=residue_ids,
            matrix_nm2=tuple(tuple(float(v) for v in row) for row in cov_nm2),
        )


def write_residue_covariance_csv(result: ResidueCovarianceMatrix, path: Path) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["residue_id", *[str(r) for r in result.residue_ids]])
        for resid, row in zip(result.residue_ids, result.matrix_nm2):
            writer.writerow([resid, *row])


# ==========================================================
# DCCM
# ==========================================================


@dataclass(frozen=True, slots=True)
class DCCMResult:
    selection: str
    alignment_reference_frame: int
    residue_ids: tuple[int, ...]
    matrix: tuple[tuple[float, ...], ...]


class DCCMAnalyzer:
    """Dynamic cross-correlation matrix -- residue covariance normalized to [-1, 1] (Ichiye/Karplus convention)."""

    def run(
        self, prepared_trajectory: PreparedTrajectory, *,
        selection: str = _DEFAULT_SELECTION, alignment_reference_frame: int = 0,
    ) -> DCCMResult:
        positions, residue_ids = _positions_and_residues(
            prepared_trajectory, selection=selection, alignment_reference_frame=alignment_reference_frame,
        )
        cov = _residue_covariance(positions)
        variance = np.diagonal(cov)
        dccm = cov / np.sqrt(np.outer(variance, variance))
        return DCCMResult(
            selection=selection, alignment_reference_frame=alignment_reference_frame,
            residue_ids=residue_ids,
            matrix=tuple(tuple(float(v) for v in row) for row in dccm),
        )


def write_dccm_csv(result: DCCMResult, path: Path) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["residue_id", *[str(r) for r in result.residue_ids]])
        for resid, row in zip(result.residue_ids, result.matrix):
            writer.writerow([resid, *row])
