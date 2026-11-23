"""
edr_reader.py

DD-151's mechanistic endpoint ("density and temperature at production
start") needs real values from a GROMACS `.edr` energy file, which
`md_equilibration_evidence.py` (DD-150, v1) deliberately never reads --
that module's own docstring states a no-subprocess invariant as
load-bearing ("keeps this testable without a GROMACS install"), and it
is shared/imported by v1's own simulation loop, so adding a subprocess
call there would compromise that invariant for every v1 caller too.
This is therefore a new, v2-only module, called only from
`simulation_engine.run_all_stages_v2` -- v1's equilibration-evidence
path is never touched.

Reuses, rather than reimplements, this project's own already-verified
`gmx energy` protocol: `trajectory_preparation.run_gmx_command` (the
shared subprocess wrapper every `gmx` CLI-tool caller in this project
already uses) and the exact "list terms, then request only the
intersection, then reorder columns by ascending term NUMBER" sequence
`thermodynamics_analysis.ThermodynamicsAnalyzer` already found and
documented as a real, hard-won gotcha (`gmx energy` writes `.xvg`
columns sorted by term number, not by request order). That class
itself is not reused directly -- it is keyed on a v1 `SimulationRun`
and a fixed `production.edr` path; this module needs to read an
arbitrary `.edr` at any v2 stage, so its own small copy of the same
verified protocol is written here rather than bending v1's class to a
new shape.

No new dependency: `gmx` is already a hard runtime requirement for
every GROMACS-backed Dock2MD run.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import re
import statistics
from dataclasses import dataclass
from pathlib import Path
from typing import Optional

from .docking_runner import resolve_binary
from .exceptions import AnalysisError, DockingRunnerError, SimulationError
from .trajectory_preparation import run_gmx_command

_ENERGY_TERM_RE = re.compile(r"(\d+)\s+([A-Za-z][\w.()\-]*)")

# DD-151's mechanistic endpoint names these two terms explicitly.
_MECHANISTIC_TERMS = ("Density", "Temperature")


@dataclass(frozen=True, slots=True)
class DensityTemperatureEvidence:
    """
    The DD-151 mechanistic endpoint for one `.edr`: mean +/- stdev of
    Density and Temperature over the first `window_ps` picoseconds --
    "at production start" read as an early-window statistic, not a
    single instantaneous sample, since GROMACS energy output is noisy
    frame-to-frame. `terms_available` records which of the two target
    terms actually existed in this run's `.edr` (an NVT-only run with
    no barostat legitimately has no `Density` term) -- absent, never
    fabricated as `None`/`0.0`.
    """

    window_ps: float
    density_mean_kg_m3: Optional[float]
    density_stdev_kg_m3: Optional[float]
    temperature_mean_k: Optional[float]
    temperature_stdev_k: Optional[float]
    terms_available: tuple[str, ...]


def _list_energy_terms(gmx: str, edr_path: Path, workspace: Path, timeout: Optional[float]) -> dict[str, int]:
    """Same no-op-selecting listing pass `ThermodynamicsAnalyzer` uses:
    selects term 1 (always exists) purely to capture the real
    enumerated term listing `gmx energy` prints before prompting."""

    listing_xvg = workspace / "_edr_reader_listing.xvg"
    output = run_gmx_command(
        gmx, ["energy", "-f", str(edr_path), "-o", str(listing_xvg), "-xvg", "none"],
        cwd=workspace, timeout=timeout, input_text="1\n\n",
    )
    terms: dict[str, int] = {}
    for match in _ENERGY_TERM_RE.finditer(output):
        number, name = int(match.group(1)), match.group(2)
        terms[name] = number
    if not terms:
        raise AnalysisError(f"'gmx energy' produced no parseable term listing for '{edr_path}'.")
    return terms


def read_edr_series(
    edr_path: Path,
    terms: tuple[str, ...],
    workspace: Path,
    *,
    gmx_bin: Optional[str] = None,
    timeout: Optional[float] = None,
) -> dict[str, tuple[tuple[float, float], ...]]:
    """
    Reads the requested subset of `terms` (whichever actually exist in
    this `.edr`) as `(time_ps, value)` pairs each. Returns only terms
    that were present -- never a fabricated series for a term this run
    never wrote (e.g. `Density` under an NVT stage with no barostat).
    """

    edr_path = Path(edr_path)
    if not edr_path.exists():
        raise SimulationError(f"No '.edr' file found at '{edr_path}'.")

    try:
        gmx = resolve_binary("gmx", override=gmx_bin)
    except DockingRunnerError as exc:
        raise SimulationError(str(exc)) from exc

    workspace = Path(workspace)
    workspace.mkdir(parents=True, exist_ok=True)

    available = _list_energy_terms(gmx, edr_path, workspace, timeout)
    requested = [term for term in terms if term in available]
    if not requested:
        return {}

    # Real, confirmed gotcha (thermodynamics_analysis.py): `gmx energy`
    # writes `.xvg` columns sorted by ascending term NUMBER, not by the
    # order terms were typed at the selection prompt.
    ordered_by_number = sorted(requested, key=lambda term: available[term])

    energy_xvg = workspace / "_edr_reader_energy.xvg"
    stdin_text = "\n".join(str(available[term]) for term in ordered_by_number) + "\n\n"
    run_gmx_command(
        gmx, ["energy", "-f", str(edr_path), "-o", str(energy_xvg), "-xvg", "none"],
        cwd=workspace, timeout=timeout, input_text=stdin_text,
    )

    series: dict[str, list[tuple[float, float]]] = {term: [] for term in requested}
    for line in energy_xvg.read_text(encoding="utf-8").splitlines():
        stripped = line.strip()
        if not stripped:
            continue
        columns = stripped.split()
        time_ps = float(columns[0])
        for term, column in zip(ordered_by_number, columns[1:]):
            series[term].append((time_ps, float(column)))

    return {term: tuple(values) for term, values in series.items()}


def assess_density_temperature_at_production_start(
    edr_path: Path,
    workspace: Path,
    *,
    window_ps: float = 20.0,
    gmx_bin: Optional[str] = None,
    timeout: Optional[float] = None,
) -> DensityTemperatureEvidence:
    """
    DD-151's mechanistic endpoint reader: mean/stdev of Density and
    Temperature over the first `window_ps` of `edr_path`'s own time
    axis (whichever stage's `.edr` the caller passes -- typically
    `production.edr` read right after production starts, per DD-151's
    "at production start" framing). Called only from
    `simulation_engine.run_all_stages_v2`; v1's `.log`-based
    `md_equilibration_evidence.py` is never touched or imported here.
    """

    series = read_edr_series(edr_path, _MECHANISTIC_TERMS, workspace, gmx_bin=gmx_bin, timeout=timeout)

    def _window_stats(term: str) -> tuple[Optional[float], Optional[float]]:
        values = series.get(term)
        if not values:
            return None, None
        start_time = values[0][0]
        windowed = [value for time_ps, value in values if time_ps - start_time <= window_ps]
        if not windowed:
            windowed = [values[0][1]]
        mean = statistics.fmean(windowed)
        stdev = statistics.pstdev(windowed) if len(windowed) > 1 else 0.0
        return mean, stdev

    density_mean, density_stdev = _window_stats("Density")
    temperature_mean, temperature_stdev = _window_stats("Temperature")

    return DensityTemperatureEvidence(
        window_ps=window_ps,
        density_mean_kg_m3=density_mean,
        density_stdev_kg_m3=density_stdev,
        temperature_mean_k=temperature_mean,
        temperature_stdev_k=temperature_stdev,
        terms_available=tuple(series.keys()),
    )
