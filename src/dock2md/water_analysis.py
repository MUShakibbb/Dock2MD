"""DD-224: occupancy, residence and displacement of a structured water site.

Why this is not simply "is the reference water still there"
-----------------------------------------------------------
A structured water is a property of a *site*, not of a molecule. Bulk
water exchanges freely, and a site can stay continuously, functionally
occupied while the particular molecule sitting in it is replaced many
times. Reporting "the site emptied" because one molecule diffused away
would be wrong in the ordinary case and would systematically understate
retention.

So the site is anchored to the PROTEIN, never to the reference water.
The reference water supplies two things and only two: where the site is
at t=0, and an identity to follow for residence. Occupancy is then asked
of *any* water, against a site that moves with the protein and remains
meaningful after exchange.

Four quantities, deliberately separated because they answer different
questions and can disagree:

* ``site_occupied``      -- is ANY water within the cutoff of the site
* ``occupant_resid``     -- WHICH water, so exchanges can be counted
* ``reference_present``  -- is the ORIGINAL water still in the site
* ``*_distance_nm``      -- how far each is from the site centre

A site that is 95% occupied by twelve different waters and one that is
95% occupied by the original molecule are different results, and this
module refuses to conflate them.

Generality
----------
Nothing here is specific to any system. The site is defined by ordinary
MDAnalysis selections, and the protein anchor is derived from whatever
solute atoms coordinate the reference water in the first frame.
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Optional

from .exceptions import AnalysisError
from .optional_imports import optional_dependency

# A water oxygen within this distance of the site centre counts as
# occupying it. 0.35 nm is the conventional first-shell hydrogen-bond
# distance; it is a real methodological choice and therefore exposed,
# never silently assumed.
DEFAULT_SITE_CUTOFF_NM = 0.35

# Solute heavy atoms within this distance of the reference water in the
# first frame become the site's anchor.
DEFAULT_ANCHOR_CUTOFF_NM = 0.50


@dataclass(frozen=True)
class WaterSiteSeries:
    """Per-frame record; every list is the same length as `times_ps`."""

    times_ps: list[float]
    site_occupied: list[bool]
    occupant_resid: list[Optional[int]]
    occupant_distance_nm: list[float]
    reference_present: list[bool]
    reference_distance_nm: list[float]
    anchor_atom_count: int
    cutoff_nm: float

    @property
    def site_occupancy_fraction(self) -> float:
        return (sum(self.site_occupied) / len(self.site_occupied)
                if self.site_occupied else float("nan"))

    @property
    def reference_retention_fraction(self) -> float:
        return (sum(self.reference_present) / len(self.reference_present)
                if self.reference_present else float("nan"))

    @property
    def distinct_occupants(self) -> int:
        """How many different waters held the site -- 1 means no exchange."""
        return len({r for r in self.occupant_resid if r is not None})

    @property
    def exchange_events(self) -> int:
        """Transitions between occupants while the site stayed occupied."""
        n = 0
        prev = None
        for r in self.occupant_resid:
            if r is not None and prev is not None and r != prev:
                n += 1
            if r is not None:
                prev = r
        return n


class WaterSiteAnalyzer:
    """Track one structured-water site across a water-retaining trajectory."""

    def run(
        self,
        structure_path: Path,
        trajectory_path: Path,
        *,
        reference_water_selection: str,
        site_atoms_selection: Optional[str] = None,
        cutoff_nm: float = DEFAULT_SITE_CUTOFF_NM,
        anchor_cutoff_nm: float = DEFAULT_ANCHOR_CUTOFF_NM,
        water_oxygen_selection: str = "name OW or (resname HOH SOL WAT TIP3 and name O)",
    ) -> WaterSiteSeries:
        with optional_dependency("mdanalysis", needed_for="water-site analysis"):
            import MDAnalysis as mda  # imported here: optional-analysis dependency
        import numpy as np

        from .dependency_tracking import record_use

        record_use("mdanalysis", detail="water-site analysis")
        universe = mda.Universe(str(structure_path), str(trajectory_path))

        # Order matters. A trajectory with NO solvent fails the reference
        # lookup too, but "your selection matched nothing" sends the user
        # to debug a selection that is probably correct. Diagnose the
        # trajectory first, because that is the actionable fault.
        waters = universe.select_atoms(water_oxygen_selection)
        if len(waters) == 0:
            raise AnalysisError(
                "no water oxygens found in the trajectory. A water-site "
                "analysis needs a SOLVENT-RETAINING trajectory; the "
                "standard prepared trajectory strips solvent (DD-224). "
                "Use `prepare_water_trajectory`.",
            )

        reference = universe.select_atoms(reference_water_selection)
        if len(reference) == 0:
            raise AnalysisError(
                f"reference water selection {reference_water_selection!r} "
                "matched no atoms. The site cannot be located without it.",
            )
        ref_resids = set(reference.resids)
        if len(ref_resids) != 1:
            raise AnalysisError(
                f"reference water selection {reference_water_selection!r} "
                f"matched {len(ref_resids)} residues {sorted(ref_resids)}; it "
                "must identify exactly one water, or 'the reference water' "
                "has no meaning.",
            )
        ref_o = reference.select_atoms("name OW or name O")
        if len(ref_o) != 1:
            raise AnalysisError(
                f"reference water {sorted(ref_resids)} has {len(ref_o)} "
                "oxygen atoms; expected exactly one.",
            )

        # --- anchor the site to the protein, never to the water --------
        universe.trajectory[0]
        if site_atoms_selection:
            anchor = universe.select_atoms(site_atoms_selection)
            if len(anchor) == 0:
                raise AnalysisError(
                    f"site_atoms selection {site_atoms_selection!r} matched "
                    "no atoms; the site would have no definition.",
                )
        else:
            cut_A = anchor_cutoff_nm * 10.0
            anchor = universe.select_atoms(
                f"(protein or nucleic) and not name H* "
                f"and around {cut_A} (resid {sorted(ref_resids)[0]} "
                f"and ({water_oxygen_selection}))",
            )
            if len(anchor) == 0:
                raise AnalysisError(
                    "no solute atoms coordinate the reference water within "
                    f"{anchor_cutoff_nm} nm, so the site cannot be anchored "
                    "to anything that survives the water exchanging. Give an "
                    "explicit `site_atoms` selection instead.",
                )

        cut_A = cutoff_nm * 10.0
        ref_resid = sorted(ref_resids)[0]

        times, occupied, occ_resid, occ_dist, ref_in, ref_dist = [], [], [], [], [], []
        for _ in universe.trajectory:
            centre = anchor.center_of_geometry()
            d = np.linalg.norm(waters.positions - centre, axis=1)
            i = int(np.argmin(d))
            nearest = float(d[i])

            r_d = float(np.linalg.norm(ref_o.positions[0] - centre))

            times.append(float(universe.trajectory.ts.time))
            occupied.append(nearest <= cut_A)
            occ_resid.append(int(waters[i].resid) if nearest <= cut_A else None)
            occ_dist.append(nearest / 10.0)
            ref_in.append(r_d <= cut_A)
            ref_dist.append(r_d / 10.0)

        return WaterSiteSeries(
            times_ps=times,
            site_occupied=occupied,
            occupant_resid=occ_resid,
            occupant_distance_nm=occ_dist,
            reference_present=ref_in,
            reference_distance_nm=ref_dist,
            anchor_atom_count=len(anchor),
            cutoff_nm=cutoff_nm,
        )


def write_water_site_csv(series: WaterSiteSeries, path: Path) -> Path:
    """One row per frame, with all four quantities side by side."""
    import csv

    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow([
            "time_ps", "site_occupied", "occupant_resid",
            "occupant_distance_nm", "reference_present",
            "reference_distance_nm",
        ])
        for i, t in enumerate(series.times_ps):
            w.writerow([
                t,
                int(series.site_occupied[i]),
                series.occupant_resid[i] if series.occupant_resid[i] is not None else "",
                f"{series.occupant_distance_nm[i]:.4f}",
                int(series.reference_present[i]),
                f"{series.reference_distance_nm[i]:.4f}",
            ])
    return path
