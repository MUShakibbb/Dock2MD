"""
clustering_analysis.py

DD-100 Slice 5: hierarchical RMSD clustering over the trajectory --
`scipy.cluster.hierarchy` + `scipy.spatial.distance`, deliberately NOT
`MDAnalysis.analysis.encore` + scikit-learn. Confirmed, strongly-held
rejection (project owner, DD-100): adding scikit-learn "for one
feature" forces every user to depend on both MDAnalysis's and
scikit-learn's APIs jointly, even if they never cluster, and
contradicts this project's existing discipline of keeping the
dependency footprint focused. `scipy` is declared in both MD
profiles (md-gromacs, md-openmm) because this module's execution
path requires it.

Real, confirmed shapes (manual verification against a real, 101-frame
apo production trajectory before this module was written)
-------------------------------------------------------------
* Pairwise best-fit RMSD (`MDAnalysis.analysis.rms.rmsd(...,
  superposition=True)` between each frame pair's Ca coordinates) over
  101 frames took ~0.07s -- cheap enough to compute the full O(n^2)
  distance matrix directly rather than needing an approximation.
* Average-linkage hierarchical clustering (`scipy.cluster.hierarchy.
  linkage(..., method="average")`) + `fcluster(..., criterion="distance")`
  produced real, non-degenerate clusters (29 clusters at a 0.06 nm
  cutoff, ranging from singletons to 9-member clusters) against real
  data, and medoid selection (the member minimizing summed intra-
  cluster distance) resolved correctly.

Not a default-on capability (unlike PCA/DCCM/DSSP)
-------------------------------------------------------------
`rmsd_cutoff` is a genuine methodological choice with no universal,
scientifically defensible default -- DD-063D's own reasoning: "no
crisp, stable literature consensus exists on a 'correct' cutoff,"
unlike e.g. "align to frame 0" for RMSF. `clustering` therefore stays
capability-name-known (removed from `_DEFERRED_CAPABILITIES`) but is
NOT added to `DEFAULT_CAPABILITIES` -- a caller must request it
explicitly and is free to override `rmsd_cutoff`/`linkage_method`
rather than silently inheriting a default that may not suit their
system.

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
_DEFAULT_RMSD_CUTOFF_NM = 0.15
_DEFAULT_LINKAGE_METHOD = "average"


@dataclass(frozen=True, slots=True)
class ClusterMember:
    frame_index: int
    cluster_id: int


@dataclass(frozen=True, slots=True)
class ClusterSummary:
    cluster_id: int
    population: int
    population_fraction: float
    representative_frame_index: int


@dataclass(frozen=True, slots=True)
class ClusteringResult:
    selection: str
    linkage_method: str
    rmsd_cutoff_nm: float
    times_ps: tuple[float, ...]
    members: tuple[ClusterMember, ...]
    clusters: tuple[ClusterSummary, ...]


class ClusteringAnalyzer:
    """
    Hierarchical RMSD clustering -- see module docstring for why this
    is scipy-based (not scikit-learn/encore) and not a default-on
    capability.
    """

    def run(
        self, prepared_trajectory: PreparedTrajectory, *,
        selection: str = _DEFAULT_SELECTION,
        rmsd_cutoff_nm: float = _DEFAULT_RMSD_CUTOFF_NM,
        linkage_method: str = _DEFAULT_LINKAGE_METHOD,
    ) -> ClusteringResult:
        with optional_dependency("scipy", needed_for="trajectory clustering"):
            from scipy.cluster.hierarchy import fcluster, linkage
            from scipy.spatial.distance import squareform

        with optional_dependency("mdanalysis", needed_for="trajectory clustering"):
            import MDAnalysis as mda
            from MDAnalysis.analysis.rms import rmsd as pairwise_rmsd

        from .dependency_tracking import record_use

        record_use("mdanalysis", detail="trajectory clustering")
        u = mda.Universe(str(prepared_trajectory.structure_path), str(prepared_trajectory.trajectory_path))
        atoms = u.select_atoms(selection)
        if not atoms:
            raise AnalysisError(f"Clustering selection {selection!r} matched no atoms.")

        n_frames = len(u.trajectory)
        if n_frames < 2:
            raise AnalysisError(f"Clustering needs at least 2 frames, got {n_frames}.")

        positions = np.zeros((n_frames, len(atoms), 3), dtype=np.float64)
        times_ps: list[float] = []
        for i, ts in enumerate(u.trajectory):
            positions[i] = atoms.positions
            times_ps.append(float(ts.time))

        distance_matrix_nm = np.zeros((n_frames, n_frames), dtype=np.float64)
        for i in range(n_frames):
            for j in range(i + 1, n_frames):
                d = pairwise_rmsd(positions[i], positions[j], superposition=True) / 10.0
                distance_matrix_nm[i, j] = d
                distance_matrix_nm[j, i] = d

        condensed = squareform(distance_matrix_nm, checks=False)
        z = linkage(condensed, method=linkage_method)
        assignments = fcluster(z, t=rmsd_cutoff_nm, criterion="distance")

        members = tuple(
            ClusterMember(frame_index=i, cluster_id=int(cluster_id))
            for i, cluster_id in enumerate(assignments)
        )

        clusters: list[ClusterSummary] = []
        for cluster_id in sorted(set(assignments)):
            member_indices = np.where(assignments == cluster_id)[0]
            sub_matrix = distance_matrix_nm[np.ix_(member_indices, member_indices)]
            medoid_local_index = sub_matrix.sum(axis=1).argmin()
            representative_frame_index = int(member_indices[medoid_local_index])
            clusters.append(ClusterSummary(
                cluster_id=int(cluster_id),
                population=len(member_indices),
                population_fraction=len(member_indices) / n_frames,
                representative_frame_index=representative_frame_index,
            ))
        clusters.sort(key=lambda c: -c.population)

        return ClusteringResult(
            selection=selection, linkage_method=linkage_method, rmsd_cutoff_nm=rmsd_cutoff_nm,
            times_ps=tuple(times_ps), members=members, clusters=tuple(clusters),
        )


def write_cluster_assignments_csv(result: ClusteringResult, path: Path) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["frame_index", "time_ps", "cluster_id"])
        for member in result.members:
            writer.writerow([member.frame_index, result.times_ps[member.frame_index], member.cluster_id])


def write_cluster_summary_csv(result: ClusteringResult, path: Path) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["cluster_id", "population", "population_fraction", "representative_frame_index"])
        for cluster in result.clusters:
            writer.writerow([
                cluster.cluster_id, cluster.population,
                f"{cluster.population_fraction:.4f}", cluster.representative_frame_index,
            ])


def write_representative_frames_pdb(
    prepared_trajectory: PreparedTrajectory, result: ClusteringResult, workspace: Path,
) -> dict[int, Path]:
    """One PDB per cluster, written from its own real medoid frame -- not a recomputed/averaged structure."""

    import MDAnalysis as mda

    from .dependency_tracking import record_use

    record_use("mdanalysis", detail="trajectory clustering (representative frame extraction)")
    workspace = Path(workspace)
    workspace.mkdir(parents=True, exist_ok=True)

    u = mda.Universe(str(prepared_trajectory.structure_path), str(prepared_trajectory.trajectory_path))
    all_atoms = u.select_atoms("all")

    written: dict[int, Path] = {}
    for cluster in result.clusters:
        u.trajectory[cluster.representative_frame_index]
        path = workspace / f"cluster_{cluster.cluster_id}_representative.pdb"
        all_atoms.write(str(path))
        written[cluster.cluster_id] = path
    return written
