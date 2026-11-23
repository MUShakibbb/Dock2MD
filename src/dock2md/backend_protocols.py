"""
backend_protocols.py

DD-079, realized in code: the `PreparationBackend`/`SimulationBackend`
Protocol seam, extending `ParameterizationBackend`'s already-real shape
(DD-064A) to the two layers immediately downstream of it. GROMACS
(`gromacs_backend.py`) and OpenMM (`openmm_backend.py`) are the two
real conformers this design cycle targets (DD-080's own declared scope
boundary).

A small, necessary interface adjustment relative to DD-079's literal
frozen text (explained here, not silently made): DD-079's stub reads
`def run_all_stages(self, prepared_system, plan: ExecutionPlan, ...)`.
That text predates the engine-neutral/GROMACS-realization split
(`ExecutionPlan` vs. `GromacsExecutionPlan`) introduced afterward.
GROMACS genuinely needs its realization companion (thermostat/barostat
algorithm identity) to run at all, so `GROMACSSimulationBackend.
run_all_stages` narrows the parameter to `GromacsExecutionPlan`.
OpenMM does not yet have any per-stage user-configurable algorithm
choice (out of scope this checkpoint -- see `openmm_backend.py`), so
`OpenMMSimulationBackend.run_all_stages` matches DD-079's literal
`ExecutionPlan` signature exactly, unmodified. `SimulationBackend`
below is declared with the neutral `ExecutionPlan` type, matching
DD-079's frozen text; Python's `Protocol` is structurally, not
nominally, checked, so a conformer accepting a narrower parameter type
does not raise at runtime. This is flagged as a known, real
imprecision to resolve explicitly if/when a third backend arrives with
its own realization companion, not a redesign of DD-079 itself.

`PreparationBackend.prepare`'s `ligand_topology` parameter: DD-079's
own stub left this typed as a placeholder ("<engine-neutral type>"),
explicitly flagging the question as unresolved. This entry resolves it
the same way as `SimulationBackend.run_all_stages`'s `plan` parameter
above -- the abstract Protocol below names the genuinely neutral type
(`NativeLigandParameters`, confirmed real, never GROMACS-shaped), but
`GROMACSPreparationBackend.prepare` narrows this to
`GromacsLigandTopology` in practice. Real reason, found empirically:
the GROMACS-specific export step (`to_gromacs_topology()`) is an
instance method on the SAME `ParameterizationBackend` instance that
performed parameterization (`CGenFFBackend`'s constructor has no
defaults, so a conformer cannot reconstruct one internally) -- the
export stays the caller's responsibility, exactly as it already works
today in `md_run_orchestrator.py`. `OpenMMPreparationBackend.prepare`
accepts `NativeLigandParameters` directly, matching this Protocol
exactly, since it needs no GROMACS-shaped export at all.
"""

from __future__ import annotations

import importlib
from pathlib import Path
from typing import Any, Optional, Protocol

from .exceptions import DependencyMissingError
from .execution_policy import ExecutionPlan
from .parameterization_backend import NativeLigandParameters
from .preparation_engine import PreparedSystem
from .simulation_engine import ResumePoint, SimulationRun


class PreparationBackend(Protocol):
    """DD-079: the seam a system-preparation implementation must satisfy to plug into Dock2MD's MD module."""

    backend_identity: str

    def prepare(
        self, receptor_path: Path, ligand_topology: NativeLigandParameters,
        docked_ligand_mol: Any, workspace: Path, *,
        solvation_config: Optional[Any] = None,
    ) -> PreparedSystem: ...

    def prepare_apo(
        self, receptor_path: Path, force_field_family: str, workspace: Path, *,
        solvation_config: Optional[Any] = None,
    ) -> PreparedSystem: ...


class SimulationBackend(Protocol):
    """DD-079: the seam a simulation-execution implementation must satisfy to plug into Dock2MD's MD module."""

    backend_identity: str

    def run_all_stages(
        self, prepared_system: PreparedSystem, plan: ExecutionPlan,
        workspace: Path, *, compound_id: Optional[str] = None,
        ledger: Optional[Any] = None,
        resume_from: Optional[ResumePoint] = None,
    ) -> SimulationRun: ...


# Explicit registration, not import-time magic -- this table is the one
# place that knows both engines exist. DD-266 (F-14): only the SELECTED
# engine's module is imported. Importing both on every lookup made a
# GROMACS run require `openmm`/`openmmforcefields`, which the documented
# GROMACS environment (`environment-md-gromacs.yml`) deliberately omits.
_ENGINE_MODULES = {"gromacs": ".gromacs_backend", "openmm": ".openmm_backend"}
_PREPARATION_CLASSES = {"gromacs": "GROMACSPreparationBackend", "openmm": "OpenMMPreparationBackend"}
_SIMULATION_CLASSES = {"gromacs": "GROMACSSimulationBackend", "openmm": "OpenMMSimulationBackend"}
_ENGINE_INSTALL_HINT = {
    "gromacs": "Install the GROMACS MD environment (environment-md-gromacs.yml).",
    "openmm": "Install the OpenMM MD environment (openmm, openmmforcefields; see INSTALL.md), "
              "or run with engine: gromacs.",
}


def _load_backend_class(engine: str, class_names: dict[str, str]) -> type:
    if engine not in class_names:
        raise ValueError(f"Unknown engine {engine!r} -- expected one of {sorted(class_names)}.")
    try:
        module = importlib.import_module(_ENGINE_MODULES[engine], __package__)
    except ImportError as exc:
        missing = getattr(exc, "name", None) or ""
        # A failing import INSIDE dock2md is a real bug, never a missing
        # optional dependency -- re-raise it untouched.
        if missing == "dock2md" or missing.startswith("dock2md."):
            raise
        raise DependencyMissingError(
            f"engine {engine!r} is unavailable: its backend could not be imported.",
            expected=f"the Python packages engine {engine!r} needs to be importable",
            found=f"ImportError: {exc}",
            fix_suggestion=_ENGINE_INSTALL_HINT[engine],
        ) from exc
    return getattr(module, class_names[engine])


def get_preparation_backend(engine: str) -> type:
    return _load_backend_class(engine, _PREPARATION_CLASSES)


def get_simulation_backend(engine: str) -> type:
    return _load_backend_class(engine, _SIMULATION_CLASSES)
