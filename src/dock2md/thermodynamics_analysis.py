"""
thermodynamics_analysis.py

DD-100 Slice 1: `ThermodynamicsAnalyzer` -- real `gmx energy`
orchestration against the production stage's `.edr` file. GROMACS-only,
per DD-100's own explicit engine-independence caveat: `gmx energy`
reads a `.edr` energy file that only GROMACS writes; OpenMM reports
thermodynamic state through its own `StateDataReporter` mechanism,
which is not wired into this analyzer. Wiring OpenMM's own
thermodynamics extraction is an explicit, separate open follow-up, not
assumed solved here.

Never assumes which energy terms exist in a given run's `.edr` -- an
NVT run with no barostat has no scientifically meaningful
`Volume`/`Density`/`Box-X..Z` terms, and GROMACS itself omits or numbers
terms differently depending on the exact `mdp` settings that produced
the run. This module lists the real available terms first (`gmx
energy` with a real listing pass) and requests only the intersection
with DD-100's target set, mirroring `list_ndx_groups`'s own "never
assumed/hardcoded" discipline (trajectory_preparation.py).

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import csv
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Optional

from .docking_runner import resolve_binary
from .exceptions import AnalysisError, DockingRunnerError
from .simulation_engine import SimulationRun
from .trajectory_preparation import run_gmx_command

_PRODUCTION_STAGE = "production"

# DD-100's own target set: temperature, pressure, density,
# potential/kinetic/total energy, box dimensions/volume. Names must
# match `gmx energy`'s own term names exactly (its listing pass is
# parsed, never guessed).
_TARGET_TERMS = (
    "Temperature", "Pressure", "Density",
    "Potential", "Kinetic-En.", "Total-Energy",
    "Volume", "Box-X", "Box-Y", "Box-Z",
)

_ENERGY_TERM_RE = re.compile(r"(\d+)\s+([A-Za-z][\w.()\-]*)")


@dataclass(frozen=True, slots=True)
class ThermodynamicSeries:
    """
    `terms` holds only the target terms actually present in this run's
    `.edr` (never a fabricated placeholder for a term that isn't
    scientifically defined for this run, e.g. `Volume` under NVT with
    no barostat).
    """

    terms: tuple[str, ...]
    times_ps: tuple[float, ...]
    values: dict[str, tuple[float, ...]]


class ThermodynamicsAnalyzer:
    """
    GROMACS-only (DD-100): wraps `gmx energy` against the production
    stage's `.edr`. Refuses clearly (`AnalysisError`) if no `.edr`
    exists for this run -- e.g. an OpenMM-produced `SimulationRun`,
    which writes no GROMACS energy file at all.
    """

    def __init__(self, *, gmx_bin: Optional[str] = None, timeout: Optional[float] = None):
        self.gmx_bin = gmx_bin
        self.timeout = timeout

    def run(
        self, simulation_run: SimulationRun, workspace: Path,
        *, production_stage_name: str = _PRODUCTION_STAGE,
    ) -> ThermodynamicSeries:
        if simulation_run.stage_status.get(production_stage_name) != "completed":
            raise AnalysisError(
                f"Cannot analyze thermodynamics: the {production_stage_name!r} stage "
                f"did not complete (status: "
                f"{simulation_run.stage_status.get(production_stage_name)!r}).",
            )
        if simulation_run.authoritative_state is None:
            raise AnalysisError("SimulationRun has no authoritative_state to locate output files from.")

        sim_dir = simulation_run.authoritative_state.coordinate_path.parent
        edr_path = sim_dir / f"{production_stage_name}.edr"
        if not edr_path.exists():
            raise AnalysisError(
                f"No production energy file found at '{edr_path}'. "
                "Thermodynamics is GROMACS-only (DD-100): an OpenMM-"
                "produced run writes no '.edr' at all -- OpenMM "
                "thermodynamics extraction (via StateDataReporter) is "
                "an explicit, separate open follow-up, not supported by "
                "this analyzer.",
            )

        try:
            gmx = resolve_binary("gmx", override=self.gmx_bin)
        except DockingRunnerError as exc:
            raise AnalysisError(str(exc)) from exc

        workspace = Path(workspace)
        workspace.mkdir(parents=True, exist_ok=True)

        available = self._list_energy_terms(gmx, edr_path, workspace)
        requested = [term for term in _TARGET_TERMS if term in available]
        if not requested:
            raise AnalysisError(
                f"None of {_TARGET_TERMS} are present in '{edr_path}'. "
                f"Terms found: {sorted(available)}.",
            )

        # `gmx energy` writes its `.xvg` columns sorted by ascending
        # term number, regardless of the order terms were typed at the
        # selection prompt -- confirmed for real against a real `.edr`
        # (selecting Temperature/Pressure/Density/... in DD-100's own
        # target-set order produced columns in a different order,
        # silently mislabeling every value if parsed in request order).
        # `ordered_by_number` is the real column order; `requested`
        # (DD-100's own readable target-set order) is kept only for
        # `series.terms`/CSV-column ordering, decoupled from parsing.
        ordered_by_number = sorted(requested, key=lambda term: available[term])

        energy_xvg = workspace / "energy.xvg"
        stdin_text = "\n".join(str(available[term]) for term in ordered_by_number) + "\n\n"
        run_gmx_command(
            gmx,
            ["energy", "-f", str(edr_path), "-o", str(energy_xvg), "-xvg", "none"],
            cwd=workspace, timeout=self.timeout, input_text=stdin_text,
        )

        times_ps: list[float] = []
        values: dict[str, list[float]] = {term: [] for term in requested}
        for line in energy_xvg.read_text(encoding="utf-8").splitlines():
            stripped = line.strip()
            if not stripped:
                continue
            columns = stripped.split()
            times_ps.append(float(columns[0]))
            for term, column in zip(ordered_by_number, columns[1:]):
                values[term].append(float(column))

        return ThermodynamicSeries(
            terms=tuple(requested),
            times_ps=tuple(times_ps),
            values={term: tuple(v) for term, v in values.items()},
        )

    def _list_energy_terms(self, gmx: str, edr_path: Path, workspace: Path) -> dict[str, int]:
        """
        A real, no-op-selecting `gmx energy` pass (selects term 1, which
        always exists, purely to get a clean exit) just to capture the
        real enumerated term listing it prints before prompting --
        mirrors `list_ndx_groups`'s own listing-pass pattern.
        """

        listing_xvg = workspace / "_energy_listing.xvg"
        output = run_gmx_command(
            gmx, ["energy", "-f", str(edr_path), "-o", str(listing_xvg), "-xvg", "none"],
            cwd=workspace, timeout=self.timeout, input_text="1\n\n",
        )
        terms: dict[str, int] = {}
        for match in _ENERGY_TERM_RE.finditer(output):
            number, name = int(match.group(1)), match.group(2)
            terms[name] = number
        if not terms:
            raise AnalysisError(f"'gmx energy' produced no parseable term listing for '{edr_path}'.")
        return terms


def write_thermodynamics_csv(series: ThermodynamicSeries, path: Path) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["time_ps", *series.terms])
        for i, t in enumerate(series.times_ps):
            writer.writerow([t, *[series.values[term][i] for term in series.terms]])
