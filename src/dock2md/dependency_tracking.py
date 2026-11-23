"""
dependency_tracking.py

DD-172: records what this run ACTUALLY invoked, so `CITATION.txt`/
`PROVENANCE.md` can report "software used" rather than "software
installed".

Before this checkpoint, `run_manifest._detect_dependency_versions()`
probed a fixed list of packages (RDKit/PLIP/Open Babel/Meeko/ADMET-AI/
MDAnalysis) via `importlib.metadata` unconditionally -- a package's
mere presence in the environment, not its use in THIS run, decided
whether it appeared in the citation list. A pure-MD apo run with RDKit
installed reported "this run used RDKit"; it never touched it. A run
with `interactions_enabled: false` still cited PLIP if PLIP happened
to be on `sys.path`.

The fix follows the module's own name: dependency USE is recorded at
the real invocation boundary (inside `LigandPreparer.prepare()`,
`PLIPRunner.analyze()`, the Meeko `mk_prepare_ligand.py` subprocess
launchers, the Open Babel subprocess launchers, `predict_admet_batch`,
`structural_analysis._load_universe`) -- never inferred after the fact
from configuration, and never assumed from an import succeeding.
Configuration decides what CAN run; only a real call decides what DID.

Scope, deliberately bounded (see DD-172 for the reasoning): the docking
engine (`run_stage.engine`/`engine_version`, from
`DockingRunner.get_version_info`) and the ligand-parameterization
backend (`md_stage.ligand_parameterization`, from
`NativeLigandParameters`) were ALREADY real execution-evidence fields
before this checkpoint -- DD-062B and DD-067 captured them at their own
invocation boundaries. This module does not duplicate that; it only
adds the dependencies that were previously reported from an installed-
package scan, plus feeds the already-correct ACPYPE/CGenFF facts
through to `CITATION.txt`, which is DD-172's other real gap (see
`publication_provenance.write_citation_file`).

Process-lifetime model: one Dock2MD CLI invocation runs one workflow in
one process, so a single module-level accumulator -- reset at the top
of each of the two call sites that ultimately write a citation report
(`run_engine.run()`, `md_run_orchestrator`'s run entry) -- is enough;
no contextvar/thread-local indirection is needed for a single-threaded,
one-workflow-per-process CLI tool. Tests that exercise these recording
functions directly should call `reset_dependency_tracking()` in setup
to avoid leaking state across cases in the same process.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from importlib.metadata import PackageNotFoundError
from importlib.metadata import version as _installed_version
from typing import Optional

# ==========================================================
# Registry: identity/citation metadata, independent of any one run
# ==========================================================


@dataclass(frozen=True)
class DependencyInfo:
    """Static citation metadata for one dependency -- never per-run state."""

    key: str
    display_name: str
    category: str  # "python_library" | "external_executable" | "bundled_tool"
    homepage: Optional[str] = None
    package_name: Optional[str] = None  # importlib.metadata distribution name


# The canonical registry CITATION.txt/PROVENANCE.md render from.
# Centralizing this here (rather than a second copy of display names/
# homepages inside `publication_provenance.py`) is what DD-172 fixes
# item #5 of the audit asked for: one lookup, not two independently-
# maintained tables that could disagree.
DEPENDENCY_REGISTRY: dict[str, DependencyInfo] = {
    "rdkit": DependencyInfo("rdkit", "RDKit", "python_library",
                             "https://www.rdkit.org/", "rdkit"),
    "plip": DependencyInfo("plip", "PLIP", "python_library",
                            "https://github.com/pharmai/plip", "plip"),
    "openbabel": DependencyInfo("openbabel", "Open Babel", "external_executable",
                                 "http://openbabel.org/", "openbabel"),
    # DD-280: Open Babel as PLIP's in-process BACKEND LIBRARY -- a separate
    # key from "openbabel" above, which is Dock2MD's own `obabel` subprocess
    # (DD-221 drew that line: the two can be different builds). Recorded
    # with the version the library reports itself (`OBReleaseVersion()`),
    # via `record_external_use`, because conda-forge's Open Babel has no
    # pip-visible metadata. No package_name: never probed from metadata.
    "plip_openbabel_backend": DependencyInfo(
        "plip_openbabel_backend", "Open Babel (PLIP backend)", "python_library",
        "http://openbabel.org/", None,
    ),
    "meeko": DependencyInfo("meeko", "Meeko", "external_executable",
                             "https://github.com/forlilab/Meeko", "meeko"),
    "admet-ai": DependencyInfo("admet-ai", "ADMET-AI", "python_library",
                                "https://github.com/swansonk14/admet_ai", "admet_ai"),
    "mdanalysis": DependencyInfo("mdanalysis", "MDAnalysis", "python_library",
                                  "https://www.mdanalysis.org/", "MDAnalysis"),
    # DD-214: symmetry-corrected RMSD (`symmetry_rmsd.py`). Registered
    # because a number this produces is publishable, and an unregistered
    # key degrades to the bare string with "(version unknown)" in
    # CITATION.txt -- which is exactly the wrong outcome for a tool
    # adopted specifically so the result could cite it rather than a
    # home-grown equivalent (VALIDATION_FRAMEWORK.md Part VII).
    "spyrmsd": DependencyInfo("spyrmsd", "spyrmsd", "python_library",
                               "https://github.com/RMeli/spyrmsd", "spyrmsd"),
}


def _detect_installed_version(key: str) -> Optional[str]:
    """
    Version lookup only -- never a usage signal. Called ONLY after a
    dependency has already been recorded as used (see `record_use`
    below); an installed-but-unused dependency never reaches this
    function, so a missing/failed probe here cannot resurrect the old
    installed-package-scan bug.
    """

    info = DEPENDENCY_REGISTRY.get(key)
    package_name = info.package_name if info else key
    try:
        return _installed_version(package_name)
    except (PackageNotFoundError, Exception):
        return None


# ==========================================================
# Per-run recording
# ==========================================================


@dataclass
class DependencyUseEvent:
    """
    One dependency's real usage record for the current run.

    `status` distinguishes "invoked and completed" from "invoked and
    raised" (section 11 of DD-172's brief: a dependency that was called
    and failed was still USED, and must not silently disappear from the
    report just because the overall run later failed). `detail` is a
    short free-text note (e.g. which feature/stage triggered the call);
    `count` lets batch callers (Meeko/RDKit preparing N ligands) report
    once with a use count instead of N duplicate entries.
    """

    key: str
    version: Optional[str] = None
    status: str = "executed"  # "executed" | "failed"
    detail: Optional[str] = None
    count: int = 1


_EVENTS: dict[str, DependencyUseEvent] = {}


def reset_dependency_tracking() -> None:
    """Clear all recorded usage -- called once at the start of a run."""

    _EVENTS.clear()


def record_use(key: str, *, status: str = "executed", detail: Optional[str] = None) -> None:
    """
    Record that `key` (a `DEPENDENCY_REGISTRY` key) was actually invoked
    during the current run. Idempotent per key: a second call for a
    dependency already recorded as "executed" this run increments its
    use count rather than creating a duplicate (section 16: batch
    dedup) -- unless the new call reports "failed", which always wins
    over a prior "executed" so a later failure is never hidden by an
    earlier success (section 11).

    Version is probed lazily, right here, at first record for this key
    -- the version of the exact dependency that was just used, not a
    version probed speculatively for something that might never run.
    """

    existing = _EVENTS.get(key)
    if existing is None:
        try:
            version = _detect_installed_version(key)
        except Exception:
            # Recording usage must never be the reason a real dependency
            # call site (PLIP analysis, a Meeko subprocess, ...) raises
            # -- same "capture must never break the run it's capturing"
            # contract `capture_run_provenance` already holds.
            version = None
        _EVENTS[key] = DependencyUseEvent(
            key=key,
            version=version,
            status=status,
            detail=detail,
        )
        return

    existing.count += 1
    if status == "failed":
        existing.status = "failed"
    if detail and not existing.detail:
        existing.detail = detail


def record_external_use(
    key: str, *, version: Optional[str], status: str = "executed", detail: Optional[str] = None,
) -> None:
    """
    Same as `record_use`, but for a dependency whose version was already
    captured from its OWN real invocation elsewhere (e.g. ACPYPE's
    `backend_tool_version`, captured by `NativeLigandParameters` at
    parameterization time) -- never re-probed from `importlib.metadata`,
    since that would be wrong for an external executable / bundled tool
    with no Python distribution at all.
    """

    existing = _EVENTS.get(key)
    if existing is None:
        _EVENTS[key] = DependencyUseEvent(key=key, version=version, status=status, detail=detail)
        return
    existing.count += 1
    if status == "failed":
        existing.status = "failed"
    if version and not existing.version:
        existing.version = version
    if detail and not existing.detail:
        existing.detail = detail


def get_used_dependencies() -> dict[str, DependencyUseEvent]:
    """Every dependency actually recorded as used so far this run."""

    return dict(_EVENTS)


def take_dependency_events() -> tuple[DependencyUseEvent, ...]:
    """
    Return this process's recorded events and clear them. Used by a worker
    process at the end of a chunk, so the parent can merge what the worker
    used: the accumulator is per process, and a worker's records would
    otherwise never reach the parent that writes `CITATION.txt` and the
    manifest.
    """

    events = tuple(DependencyUseEvent(
        key=e.key, version=e.version, status=e.status, detail=e.detail, count=e.count,
    ) for e in _EVENTS.values())
    _EVENTS.clear()
    return events


def merge_dependency_events(events) -> None:
    """
    Merge events taken in another process into this one, with the same
    rules as `record_use`: counts add, "failed" always wins over
    "executed", and the first non-empty version and detail are kept.
    """

    for event in events or ():
        existing = _EVENTS.get(event.key)
        if existing is None:
            _EVENTS[event.key] = DependencyUseEvent(
                key=event.key, version=event.version, status=event.status,
                detail=event.detail, count=event.count,
            )
            continue
        existing.count += event.count
        if event.status == "failed":
            existing.status = "failed"
        if event.version and not existing.version:
            existing.version = event.version
        if event.detail and not existing.detail:
            existing.detail = event.detail


def format_used_dependencies_summary(
    *, prefix: str = "Dependencies used (please cite): ",
) -> Optional[str]:
    """
    A standalone, one-line CLI summary of dependency use so far this
    process -- for commands with no `RunManifest`/citation-report infra
    of their own (`build`, `batch`, `prepare-complex`, `compare`, ...).
    `None` (never an empty "Dependencies used: " line) when nothing was
    recorded, so a command with no scientifically relevant external
    dependency never fabricates a citation line.

    `publication_provenance.format_dependency_summary_lines` remains
    the richer variant for commands that DO build a full `RunManifest`
    (it additionally folds in `run_stage.engine`/`md_stage`, which are
    captured outside this module -- see `dependency_tracking.py`'s own
    module docstring). This function only ever reads `_EVENTS`.
    """

    events = get_used_dependencies()
    if not events:
        return None
    entries = []
    for key, event in sorted(events.items()):
        info = DEPENDENCY_REGISTRY.get(key)
        display = info.display_name if info else key
        version_bit = f" {event.version}" if event.version else " (version unknown)"
        status_bit = " [FAILED]" if event.status == "failed" else ""
        entries.append(f"{display}{version_bit}{status_bit}")
    return prefix + ", ".join(entries)
