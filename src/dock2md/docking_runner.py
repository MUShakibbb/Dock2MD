"""
docking_runner.py

The docking-execution boundary: everything genuinely specific to
RUNNING one docking engine (receptor/ligand engine-native preparation,
the real subprocess invocation) lives behind one small `DockingRunner`
protocol -- mirroring `DockingEngineAdapter`'s existing one-small-
protocol shape (DD-018), never several ABCs.

This is deliberately the OTHER half of DD-021's split: `DockingRunner`
only EXECUTES a docking engine and produces a real, raw output file.
It never parses or normalizes that output itself -- the raw path it
returns is handed directly to that same engine's existing, unmodified
`DockingEngineAdapter` (`get_engine_adapter`, unchanged) for
discovery/identity/score-scanning/pose-parsing, exactly as an already-
existing docking-output file would be read. See DD-047 for the full
architecture this module implements.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import functools
import logging
import os
import re
import shutil
import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import Optional, Protocol, Sequence, Union

from .dependency_tracking import record_use
from .exceptions import DockingRunnerError
from .ligand_preparer import PreparedLigand, write_batch_sdf
from .macrocycle_check import warn_if_macrocycle
from .writer import sanitize_identifier_for_filesystem

logger = logging.getLogger(__name__)

_IS_WINDOWS = sys.platform == "win32"


def _launcher_name_candidates(name: str, *, windows: bool) -> list[str]:
    """
    The filename(s) `shutil.which` gets asked about for one tool, most
    preferred first.

    A pip install on Windows exposes a console-script entry point whose
    name ends in `.py` as a launcher WITHOUT the suffix
    (`mk_prepare_ligand.EXE`), while a conda/mamba install of the very
    same tool keeps the literal `.py` name. Verified empirically, not
    assumed: in a pip-based Windows environment `shutil.which("mk_prepare_ligand.py")`
    is None while `shutil.which("mk_prepare_ligand")` finds
    `...\\Scripts\\mk_prepare_ligand.EXE` (which already appends PATHEXT
    variants for extension-less names, so no second mechanism is needed
    here). Dock2MD's canonical names for Meeko's two entry points are the
    conda forms, so on Windows the literal name alone resolves to nothing
    even with the tool installed and on PATH.

    So on Windows the `.py`-stripped stem is appended as a SECOND
    candidate -- never first, so a conda install (where the literal
    `.py` exists) keeps resolving to exactly what it always resolved to.
    Everywhere else the list is the literal name alone: POSIX installers
    keep the entry-point name verbatim, so there is nothing to strip.
    """

    if not windows:
        return [name]
    candidates = [name]
    if name.endswith(".py"):
        stem = name[: -len(".py")]
        if stem and stem not in candidates:
            candidates.append(stem)
    return candidates


@functools.lru_cache(maxsize=None)
def resolve_binary(name: str, *, override: Optional[str] = None, require_executable: bool = True) -> str:
    """
    One shared binary-resolution policy for every `DockingRunner`
    conformer (and, DD-073, every external non-Python-executable
    scientific tool Dock2MD invokes at all): an explicit override
    always wins; otherwise `PATH` is searched via `shutil.which`. Never
    a silent guess at a hardcoded install location -- the real engine
    binaries in this project's own development environment live in
    separate conda envs, not on any single shared `PATH` (see
    EV-PREP-003/012), so a clear, actionable error here is the only
    safe default.

    `require_executable` (DD-073, default `True`, unchanged behavior
    for every pre-existing caller): `False` for the one real, genuine
    exception this project has found to the "every external tool is an
    independently-executable binary" assumption -- `cgenff_charmm2gmx.py`
    is a real, third-party Python SCRIPT, always invoked as
    `[python_bin, script_path, ...]` (an explicit interpreter prefix,
    never `./cgenff_charmm2gmx.py` directly), so it does not need its
    own execute bit set the way `gmx`/`acpype`/`vina`/etc. do. Confirmed
    real, not assumed: the actual Lemkul-Lab script this project uses
    ships with a `#!/usr/bin/env python3` shebang line but, in a normal
    `git clone`, without the execute bit set (`-rw-r--r--`, not
    `-rwxr-xr-x`) -- requiring it via the same `os.access(X_OK)` check
    every other tool gets would be a real, new friction point this
    project's own real script does not actually need to clear. PATH
    lookup (the no-`override` branch) is unaffected either way -- a
    tool actually found via `PATH` must be independently executable by
    Unix convention regardless of which tool it is, so
    `require_executable` only relaxes the OVERRIDE branch's own
    executable-bit check, never PATH search itself.

    DD-058H: cached by `(name, override, require_executable)` -- every
    `execute()` call in every runner previously re-scanned the ENTIRE
    PATH fresh, once per compound, an unbounded, measured cost
    (DD-058G's audit: ~32ms/call in a real environment, extrapolating
    to ~9 hours of pure PATH-scan overhead over a 1,000,000-compound
    run, worst on WSL2 -- Dock2MD's own officially-supported platform
    -- where part of a typical `PATH` lives on a 9p-mounted Windows
    filesystem). Safe to cache unconditionally: `override`/`PATH` are
    both fixed for the lifetime of one Dock2MD invocation, never
    mutated mid-run, and `lru_cache` never caches a raised exception,
    so a resolution failure is retried cleanly rather than permanently
    poisoned. Deliberately NOT threaded through as explicit per-worker
    state (`ProcessPoolExecutor` workers are separate OS processes with
    their own memory -- confirmed by DD-058D's own real worker-crash
    tests -- so a plain module-level cache is already exactly as
    isolated as an explicit "worker-local" cache would be, with none of
    the extra plumbing).
    """

    if override is not None:
        #
        # A Windows pip install exposes a `.py`-named console script
        # without the suffix (see `_launcher_name_candidates`), so the
        # literal override name is not the only name worth a lookup.
        # The literal name stays first: an override pointing at a real
        # conda-style `.py` script must keep resolving to itself.
        #
        for candidate in _launcher_name_candidates(override, windows=_IS_WINDOWS):
            resolved = shutil.which(candidate)
            if resolved is not None:
                return resolved
        #
        # DD-060B: `shutil.which` on a path containing a separator
        # checks existence AND executability directly (no PATH search
        # needed) -- so if it returned None, the override is either
        # missing entirely or exists but isn't executable. These are
        # different, actionable problems for a user to fix, so they get
        # different messages rather than being collapsed into one
        # generic "not found". A prior version of this function fell
        # back to a bare `Path(override).is_file()` check here, which
        # never verified executability -- a real bug: a file that
        # exists but lacks the execute bit (e.g. downloaded, never
        # `chmod +x`) would silently "resolve" successfully, only to
        # fail later with a raw `PermissionError` deep inside
        # `subprocess.run`, never a clean error at resolution time.
        #
        override_path = Path(override)
        if not require_executable and override_path.is_file():
            # DD-073: the one real, evidenced exception to the above --
            # see this function's own docstring.
            return str(override_path)
        if override_path.is_file() and not os.access(override_path, os.X_OK):
            fix = (
                f"Ensure '{override}' is a valid executable (.exe/.bat/.cmd) or check file permissions."
                if _IS_WINDOWS
                else f"Grant execute permission: chmod +x '{override}'."
            )
            raise DockingRunnerError(
                f"'{override}' (explicit override for '{name}') exists "
                "but is not executable.",
                fix_suggestion=fix,
            )
        raise DockingRunnerError(
            f"'{override}' (explicit override for '{name}') is not an "
            "executable file and was not found on PATH."
        )

    #
    # Same candidate policy as the override branch above: on Windows a
    # pip-installed Meeko entry point is on PATH as the extension-less
    # stem, not the literal `.py` name.
    #
    resolved = None
    for candidate in _launcher_name_candidates(name, windows=_IS_WINDOWS):
        resolved = shutil.which(candidate)
        if resolved is not None:
            break
    if resolved is None:
        raise DockingRunnerError(
            f"'{name}' was not found on PATH. Pass an explicit binary path "
            f"override (e.g. --{name}-bin), activate the conda "
            f"environment that provides it, or install it -- see "
            f"docs/INSTALL.md for how Dock2MD's own external tool "
            f"dependencies are obtained (never bundled/vendored by "
            f"Dock2MD itself, same policy for every one of them)."
        )
    return resolved


# ==========================================================
# DD-062B: best-effort engine-version provenance
# ==========================================================


# Set in os.environ by `import openbabel` (the pip/conda-forge package's
# __init__ points them at *this* environment's Open Babel 3.x plugins), and
# inherited by every subprocess from then on. smina bundles its own Open
# Babel and loads plugins from BABEL_LIBDIR: with 3.x plugins it aborts with
# "malloc(): invalid size (unsorted)". The first compound of a run docks
# before anything imports openbabel; every later one failed (issue #172).
_IN_PROCESS_OPENBABEL_ENV = ("BABEL_LIBDIR", "BABEL_DATADIR")


def external_engine_env() -> dict[str, str]:
    """
    The environment for an external docking binary that bundles its own
    Open Babel: the current environment without the in-process Open Babel
    plugin paths, which describe this Python environment's library, not
    the binary's.
    """

    return {k: v for k, v in os.environ.items() if k not in _IN_PROCESS_OPENBABEL_ENV}


def run_bounded(run, cmd, *, timeout: Optional[float], what: str, **kwargs):
    """
    Run a helper subprocess (Meeko, Open Babel, rbcavity, autogrid4) under
    the runner's configured timeout, as the engine call itself already is
    (DD-058B). A hung helper used to freeze a whole run with no failure
    record (issue #118); now it fails its own step with a typed error the
    caller already handles. `timeout=None` (the default everywhere) keeps
    the previous unbounded behaviour.

    `run` is the caller's own `subprocess.run`, looked up at call time, so
    a test that patches `<module>.subprocess.run` still intercepts it.
    """

    import subprocess

    kwargs.setdefault("encoding", "utf-8")
    kwargs.setdefault("errors", "replace")
    try:
        return run(cmd, capture_output=True, text=True, timeout=timeout, **kwargs)
    except subprocess.TimeoutExpired as exc:
        raise DockingRunnerError(
            f"{what} exceeded the configured timeout of {timeout}s -- a failure "
            "of this step, not a hang (issue #118)."
        ) from exc


def probe_binary_version(binary_path: str, timeout: float = 5.0) -> Optional[str]:
    """
    Best-effort version-string probe for an already-resolved engine
    binary, for run-manifest provenance only -- never raises, never
    blocks a run, and never affects docking behavior itself.

    Every currently-supported engine was checked directly against a
    real install (not assumed): AutoDock Vina, Smina, and GNINA all
    print a clean one-line version banner to stdout for `--version`;
    AutoDock4's `--version` output is a short "AutoDock 4.2.6" banner
    followed by a few compilation-option lines (its `-h` usage text is
    a separate, much longer block, never reached by `--version`);
    rDock's `rbdock` prints its own startup banner (including the
    actual library version, e.g. "libRbt.so/2013.1/...") to stdout
    unconditionally at process start regardless of which flag it was
    given, before it ever gets to complaining about missing required
    arguments -- so `--version` reliably surfaces it there too, even
    though rDock has no real `--version` flag of its own. One generic
    probe therefore covers all five engines; nothing here parses a
    per-engine format, since the raw combined output already contains
    the identifying text for every one of them.

    Returns `None` (never a partial or garbled string) if the binary
    can't be run at all, times out, or produces no output.
    """

    import subprocess

    try:
        result = subprocess.run(
            [binary_path, "--version"], capture_output=True, text=True,
            encoding="utf-8", errors="replace", timeout=timeout,
            env=external_engine_env(),
        )
    except Exception:
        return None

    combined = "\n".join(filter(None, (result.stdout, result.stderr))).strip()
    if not combined:
        return None

    single_line = " | ".join(line.strip() for line in combined.splitlines() if line.strip())
    return single_line[:400]


# ==========================================================
# Docking Box (the one user-facing box abstraction)
# ==========================================================

#
# Real-evidence-backed safety bounds (checkpoint audit, real CID 3152
# receptor extent ~58-73 A/axis): a box under this size is too tight
# to be a scientifically plausible docking search space for a
# drug-like ligand; a box over this size is large enough that it is
# almost certainly a unit/geometry mistake (e.g. accidentally using a
# receptor's own extrema instead of a ligand's). NEVER silently
# clamped to these bounds -- a clamped box is not the box the real
# input geometry actually implies, which would be the same class of
# scientific-correctness bug DD-045 already rules out for chemistry.
# Applies to EVERY `DockingBox`, explicit or autobox-derived alike --
# there is no scientific reason an explicit box should be exempt.
#
MIN_BOX_DIMENSION = 8.0
MAX_BOX_DIMENSION = 50.0


@dataclass(frozen=True, slots=True)
class BoxProvenance:
    """
    Structured provenance for how a `DockingBox` was actually derived
    -- for a later YAML/run-manifest checkpoint to consume (not
    implemented here; this checkpoint only ensures the information
    exists in one accessible, structured place).

    `mode` is `"explicit"` (user-supplied center/size, unchanged
    default behavior) or `"reference_ligand"` (autobox, this
    checkpoint). There is exactly one algorithm per mode today
    (explicit: pass-through; reference_ligand: extrema-midpoint
    center + extent-plus-padding size, see `reference_box.py`'s module
    docstring for the exact formulas), so `mode` alone already
    identifies "the algorithm/source" -- a separate `algorithm` field
    would be redundant until a mode ever admits more than one
    algorithm (e.g. a future pocket-derived mode), at which point it
    should be added then, not speculatively now.

    Deliberately NOT stored as separate fields, because they are
    exactly and losslessly recoverable from the fields that already
    are (no redesign needed to expose them later):
    * `min_xyz`/`max_xyz` -- recover per-axis via
      `max_i = computed_center[i] + (computed_size[i] - 2*padding) / 2`
      and `min_i = computed_center[i] - (computed_size[i] - 2*padding) / 2`
      (the inverse of `compute_reference_autobox`'s own
      `center_i = (min_i+max_i)/2`, `size_i = (max_i-min_i) + 2*padding`).

    `site_mapper` is rDock-specific (`"RbtSphereSiteMapper"` for
    explicit-box mode, unchanged; `"RbtLigandSiteMapper"` for
    reference-ligand mode, new) -- `None` for every other engine, which
    has no equivalent concept. This field is reserved for a future
    engine that can name its site-selection mechanism at BOX-
    COMPUTATION time; rDock cannot populate it here because
    `DockingBox` (frozen, constructed by `RunEngine._resolve_box`
    before any runner sees it) does not yet know which site mapper a
    downstream `RDockRunner` will choose -- that choice happens later,
    inside `RDockRunner.prepare_receptor`, and is recorded on
    `PreparedReceptor.site_mapper` instead (the actually-populated,
    authoritative field for rDock's real choice). A later manifest
    layer should read rDock's site mapper from `PreparedReceptor`, not
    expect `BoxProvenance.site_mapper` to be populated.
    """

    mode: str  # "explicit" | "reference_ligand" | "binding_site_residues"
    reference_path: Optional[Path] = None
    reference_format: Optional[str] = None
    padding: Optional[float] = None
    atom_count: Optional[int] = None
    computed_center: Optional[tuple[float, float, float]] = None
    computed_size: Optional[tuple[float, float, float]] = None
    site_mapper: Optional[str] = None
    #
    # DD-128: the binding-site residues a "binding_site_residues" box was
    # derived from, in the order given, normalized to "CHAIN:RESNAMENUM".
    # `None` for every other mode. Recorded because it is the whole point
    # of the mode: a box derived from named residues should be traceable
    # back to those residues from the manifest alone, which a
    # hand-transcribed centre never was.
    #
    residues: Optional[tuple] = None
    #
    # DD-054D: the canonical CHAIN:RESNAMENUM token (e.g. "A:E20604",
    # same grammar as `flexible_docking.residues`/`ranking.key_contacts`)
    # of the receptor-embedded ligand autobox was computed from, when
    # `mode="reference_ligand"` came from a receptor's OWN co-crystallized
    # ligand rather than a separate reference file. `None` for every
    # other case, including the pre-existing separate-file autobox --
    # this is not a new `mode` value (the algorithm is identical, only
    # the coordinate SOURCE differs; see this class's own docstring on
    # why a new field, not a new mode, is the right extension point).
    #
    receptor_ligand_id: Optional[str] = None


@dataclass(frozen=True, slots=True)
class DockingBox:
    """
    One engine-agnostic docking-search-space definition (Angstrom),
    translated per-engine internally by each `DockingRunner` conformer
    (a Vina/Smina/GNINA config block, an AutoDock4 GPF via `autogrid4`,
    an rDock cavity `.prm` via `rbcavity`) -- see DD-047.

    `provenance` is optional and purely additive (default `None`,
    zero behavior change for every existing explicit-box construction
    site) -- see `BoxProvenance` and `reference_box.py`'s
    `compute_reference_autobox`, the one place that actually populates
    it.
    """

    center: tuple[float, float, float]
    size: tuple[float, float, float] = (20.0, 20.0, 20.0)
    provenance: Optional[BoxProvenance] = None

    def __post_init__(self) -> None:
        for label, values in (("center", self.center), ("size", self.size)):
            if len(values) != 3 or not all(isinstance(v, (int, float)) for v in values):
                raise DockingRunnerError(f"DockingBox.{label} must be a 3-tuple of floats.")
        if any(s <= 0 for s in self.size):
            raise DockingRunnerError(
                f"DockingBox.size must be strictly positive in every "
                f"dimension, got {self.size}."
            )
        out_of_range = [s for s in self.size if not (MIN_BOX_DIMENSION <= s <= MAX_BOX_DIMENSION)]
        if out_of_range:
            raise DockingRunnerError(
                f"DockingBox.size {self.size} has a dimension outside the "
                f"scientifically plausible range [{MIN_BOX_DIMENSION}, "
                f"{MAX_BOX_DIMENSION}] Angstrom -- never silently clamped. "
                "Pass an explicit, deliberately-chosen size if this is "
                "genuinely intended."
            )


# ==========================================================
# Prepared receptor (per-batch, engine-native)
# ==========================================================


@dataclass(frozen=True, slots=True)
class PreparedReceptor:
    """
    An engine-native, VALIDATED receptor handle -- never a bare
    converted file assumed safe (DD-046). `path` is the file the
    engine's own docking command consumes directly (a PDBQT for the
    AutoDock family, an rDock `.prm` receptor-definition file for
    rDock). `extra` carries any additional per-engine artifact a
    runner's own `execute()` needs (e.g. AutoDock4's GPF/grid-map
    directory, rDock's cavity `.as`/`.asl` files) -- opaque to
    `RunEngine`, meaningful only to the runner that produced it.

    `site_mapper` is rDock-specific box provenance (DD-048): which
    real rDock site-mapper class (`"RbtSphereSiteMapper"` for explicit
    box mode, unchanged; `"RbtLigandSiteMapper"` for reference-ligand
    autobox mode, new) was actually used to define the cavity for THIS
    prepared receptor. `None` for every other engine.
    """

    path: Path
    extra: dict[str, Path] = field(default_factory=dict)
    site_mapper: Optional[str] = None
    #
    # #504: the alternate-location choice made while preparing this
    # receptor (`receptor_altloc_record`), recorded in the run manifest.
    # `None` when no choice was made (see that function for when).
    receptor_preparation: Optional[dict] = None


# ==========================================================
# DockingRunner protocol
# ==========================================================


@dataclass(frozen=True)
class LigandBatchRequest:
    """
    DD-126: one ligand's slot in a preparation batch.

    `candidate_index` -- NOT the identifier, NOT the position within
    the batch -- is the canonical identity here, matching DD-058E's
    same choice for resume/ranking state. It is what the engine-native
    output is keyed on, what a failure is reported against, and what
    the caller uses to reassemble results. A batch carries no meaning
    beyond "these ligands happen to share one subprocess launch": its
    membership and ordering are scheduling facts, never scientific
    ones, and nothing downstream may read them as data.

    `workspace` stays PER CANDIDATE, exactly as in the unbatched path,
    so `--keep-prepared-inputs` retention (which preserves a
    candidate's whole workspace directory) sees the same files with
    the same names whether or not preparation was batched.
    """

    candidate_index: int
    ligand: PreparedLigand
    workspace: Path


class DockingRunner(Protocol):
    """
    The one seam a docking engine must implement to be EXECUTED by
    Dock2MD (as opposed to `DockingEngineAdapter`, which only reads
    already-existing output -- see DD-021/DD-047).

    Contract per method:

    * `prepare_receptor(receptor_path, workspace, box, flexible_residues)`
      -- runs ONCE per batch, not once per ligand. Converts/validates
      the receptor into this engine's native input, including any
      mandatory per-engine pre-execution gate (AutoDock4's `autogrid4`
      grid-map pass, rDock's `rbcavity` cavity-validation gate --
      DD-046). Raises `DockingRunnerError` if the receptor cannot be
      safely prepared for this engine. `flexible_residues` (DD-054B) is
      the already-validated, canonical residue tuple from
      `RunConfig.flexible_residues` -- empty (default) is today's
      rigid-only behavior, unchanged; non-empty is only supported by
      Vina/Smina/GNINA (native Meeko `--flex` split-receptor
      preparation) -- AutoDock4/rDock raise `DockingRunnerError`
      instead, since neither has a verified flexible-residue
      implementation yet (DD-054 architecture; native AutoDock4 DPF
      `flexres` and rDock's lack of a general side-chain-flexibility
      mechanism are both future/out-of-scope work).
    * `prepare_ligand(ligand, workspace)` -- takes a `PreparedLigand`
      (already chemistry-prepared by the shared `LigandPreparer`,
      unmodified by this method) and writes ONLY the final
      engine-native ligand file (Meeko PDBQT for the AutoDock family,
      rDock's own MOL2/SD route for rDock). Never re-runs 3D embedding
      or force-field optimization -- that is `LigandPreparer`'s job,
      already done.
    * `prepare_ligands(batch)` (DD-126) -- the same operation for
      several ligands at once, existing ONLY so an engine whose
      preparation pays a fixed per-process startup cost can amortize
      it. Returns one entry per requested `candidate_index`: either
      the prepared file (identical to what `prepare_ligand` would have
      produced) or the `DockingRunnerError` for that one ligand.
      Failures are RETURNED, never raised, because a batch must never
      let one bad ligand take down the others. Implementing it is
      optional -- `prepare_ligands_sequentially` is the correct
      default for any engine with no startup cost to amortize.
    * `execute(receptor, ligand_path, box, workspace)` -- builds and
      runs the real engine subprocess, returning the path to whatever
      RAW output file that real engine produced. Never parses or
      normalizes that output -- the caller (`RunEngine`) hands the
      returned path directly to `get_engine_adapter(engine_name)`.
    """

    engine_name: str

    def prepare_receptor(
        self, receptor_path: Path, workspace: Path, box: DockingBox,
        flexible_residues: tuple[str, ...] = (),
    ) -> PreparedReceptor: ...

    def prepare_ligand(self, ligand: PreparedLigand, workspace: Path) -> Path: ...

    def prepare_ligands(
        self, batch: Sequence[LigandBatchRequest],
    ) -> dict[int, Union[Path, DockingRunnerError]]: ...

    def execute(
        self, receptor: PreparedReceptor, ligand_path: Path, box: DockingBox, workspace: Path,
    ) -> Path: ...

    def get_version_info(self) -> Optional[str]:
        """
        DD-062B: best-effort engine-binary version string, for run
        manifest/provenance purposes only -- resolves this runner's own
        binary (respecting whatever override it was constructed with)
        and probes it via `probe_binary_version`. Never raises; returns
        `None` on any failure so a missing/misconfigured binary never
        blocks provenance capture (the binary must already have
        resolved successfully earlier in the pipeline for docking
        itself to have run at all, so failure here is expected to be
        vanishingly rare, not a normal case to design heavily around).
        """
        ...


def _meeko_prepare_ligand_pdbqt(sdf_path: Path, out_path: Path, *, timeout: Optional[float] = None) -> Path:
    """
    Shared Meeko-based ligand PDBQT preparation for every AutoDock-
    family runner (Vina/AutoDock4/Smina/GNINA -- DD-042). Invokes
    `mk_prepare_ligand.py` as a subprocess (Meeko's own supported
    entry point) rather than importing its internal API directly, so
    a Meeko version upgrade's internal-API changes can't silently
    break Dock2MD.
    """

    import subprocess

    mk_prepare_ligand = resolve_binary("mk_prepare_ligand.py")
    result = run_bounded(
        subprocess.run, [mk_prepare_ligand, "-i", str(sdf_path), "-o", str(out_path)],
        timeout=timeout, what=f"Meeko ligand preparation of '{sdf_path}'",
    )
    record_use(
        "meeko", status="executed" if result.returncode == 0 else "failed",
        detail="ligand PDBQT preparation",
    )
    if result.returncode != 0 or not out_path.exists():
        raise DockingRunnerError(
            f"Meeko ligand preparation failed for '{sdf_path}': "
            f"{result.stderr.strip() or result.stdout.strip()}"
        )
    warn_if_macrocycle(sdf_path.stem, out_path, sdf_path)
    return out_path


def prepare_ligands_sequentially(
    runner: DockingRunner, batch: Sequence[LigandBatchRequest],
) -> dict[int, Union[Path, DockingRunnerError]]:
    """
    DD-126: the default `prepare_ligands` -- just `prepare_ligand` in a
    loop, with each ligand's failure captured instead of raised so it
    stays that ligand's failure alone.

    This is the CORRECT implementation for every engine that has no
    per-process startup cost to amortize (rDock today, and any future
    engine that prepares in-process). Such an engine gains nothing from
    overriding it, and inherits full batch semantics for free.

    It is also what `--prepare-batch-size 1` reduces to for the Meeko
    engines: the compatibility mode that reproduces pre-DD-126
    behaviour exactly, for bisecting a suspected regression or
    reproducing a historical run.
    """

    results: dict[int, Union[Path, DockingRunnerError]] = {}
    for request in batch:
        try:
            results[request.candidate_index] = runner.prepare_ligand(
                request.ligand, request.workspace,
            )
        except DockingRunnerError as exc:
            results[request.candidate_index] = exc
    return results


def _meeko_batch_key(candidate_index: int) -> str:
    """
    DD-126: the `_Name` written into a batch SDF, and therefore the
    name Meeko gives the corresponding output file.

    Derived from `candidate_index` alone, so it is unique by
    construction across an entire run. That uniqueness is what makes
    Meeko's silent `<name>-again<n>` duplicate-disambiguation
    unreachable rather than merely unlikely -- were the ligand
    identifier used instead, two distinct identifiers could collide
    (`sanitize_identifier_for_filesystem` is deliberately lossy) and
    Meeko would quietly hand back the wrong PDBQT for a ligand.

    Zero-padded purely so a directory listing sorts readably during
    debugging; nothing parses it back.
    """

    return "d2m-%08d" % candidate_index


def _meeko_prepare_ligands_pdbqt_batch(
    batch: Sequence[LigandBatchRequest], *, timeout: Optional[float] = None,
) -> dict[int, Union[Path, DockingRunnerError]]:
    """
    DD-126: prepare a whole batch of ligands with ONE
    `mk_prepare_ligand.py` launch, via Meeko's own `--multimol_outdir`
    mode, instead of one launch per ligand.

    Measured on the reference machine (Meeko 0.7.1): ~1.63 s/ligand
    unbatched versus ~0.08 s/ligand batched, i.e. ~1.55 s of pure
    process startup removed per ligand. Break-even is two ligands, so
    there is no size below which the unbatched route is faster. The
    resulting PDBQT is byte-identical to the unbatched one -- this
    changes scheduling, never chemistry.

    Failure handling is the whole subtlety here, and it deliberately
    does NOT trust Meeko's exit code:

    * exit 0 does not mean every ligand was prepared -- a record RDKit
      cannot parse is reported only as a `skipped: N` line on stdout,
      and the process still exits 0;
    * exit 4 means partial failure and exit 3 total failure, but
      neither says WHICH ligands failed.

    So success is determined the only reliable way: by reconciling the
    set of output files actually written against the set expected.
    A ligand with no output file fails on its own, with the batch's
    diagnostics attached, and every other ligand in the batch proceeds
    normally.
    """

    import subprocess
    import tempfile

    if not batch:
        return {}

    results: dict[int, Union[Path, DockingRunnerError]] = {}
    sdf_paths: dict[int, Path] = {}
    batch_records: list[tuple[str, PreparedLigand]] = []

    #
    # The per-candidate SDF is written into the candidate's OWN
    # workspace first, exactly as the unbatched path does and with the
    # same name, so `--keep-prepared-inputs` retains an identical set
    # of files either way (DD-126 invariant I-9). A ligand whose SDF
    # cannot be written fails here, alone, before the batch is built.
    #
    for request in batch:
        # DD-185: lowercase=False -- this filename round-trips back into
        # CompoundIdentity.from_docking_filename's case-preservation promise.
        safe_identifier = sanitize_identifier_for_filesystem(request.ligand.identifier, lowercase=False)
        try:
            sdf_paths[request.candidate_index] = request.ligand.write_sdf(
                request.workspace / f"{safe_identifier}.sdf",
            )
        except Exception as exc:  # noqa: BLE001 -- isolated to this one ligand
            results[request.candidate_index] = DockingRunnerError(
                f"Failed to write the SDF for '{request.ligand.identifier}': {exc}"
            )
            continue
        batch_records.append((_meeko_batch_key(request.candidate_index), request.ligand))

    if not batch_records:
        return results

    scratch = Path(tempfile.mkdtemp(prefix="dock2md_prep_batch_"))
    try:
        batch_sdf = write_batch_sdf(batch_records, scratch / "batch.sdf")
        #
        # Meeko creates this directory with `os.mkdir`, not `makedirs`
        # -- its parent (`scratch`) must therefore already exist, which
        # `mkdtemp` above guarantees.
        #
        out_dir = scratch / "pdbqt"

        mk_prepare_ligand = resolve_binary("mk_prepare_ligand.py")
        # Issue #118: the batch gets one per-ligand budget per ligand. If it
        # still times out, one ligand is presumably hanging Meeko, so every
        # ligand is retried alone under its own budget and only the hung one
        # fails -- the same per-ligand outcome the unbatched path gives.
        try:
            result = run_bounded(
                subprocess.run,
                [mk_prepare_ligand, "-i", str(batch_sdf), "--multimol_outdir", str(out_dir)],
                timeout=None if timeout is None else timeout * len(batch_records),
                what=f"Meeko batch ligand preparation ({len(batch_records)} ligands)",
            )
        except DockingRunnerError:
            for request in batch:
                if request.candidate_index in results:
                    continue
                safe_identifier = sanitize_identifier_for_filesystem(
                    request.ligand.identifier, lowercase=False)
                try:
                    results[request.candidate_index] = _meeko_prepare_ligand_pdbqt(
                        sdf_paths[request.candidate_index],
                        request.workspace / f"{safe_identifier}.pdbqt",
                        timeout=timeout,
                    )
                except DockingRunnerError as exc:
                    results[request.candidate_index] = exc
            return results
        record_use(
            "meeko", status="executed" if result.returncode == 0 else "failed",
            detail=f"batch ligand PDBQT preparation ({len(batch_records)} ligands)",
        )
        diagnostics = result.stderr.strip() or result.stdout.strip()

        #
        # Unreachable by construction (`_meeko_batch_key` is unique per
        # run), so if Meeko ever reports it, a batch key has collided
        # and outputs may have been silently swapped between ligands.
        # That is a correctness failure, not a warning to log and move
        # past -- fail the whole batch loudly rather than hand back
        # possibly-mismatched files.
        #
        if "to disambiguate filename" in result.stderr:
            raise DockingRunnerError(
                "Meeko reported duplicate ligand names within a single preparation "
                "batch, which cannot happen while batch keys are derived from "
                "candidate_index. Prepared files may be mismatched between ligands, "
                f"so the batch was rejected. Meeko output: {diagnostics}"
            )

        for request in batch:
            if request.candidate_index in results:
                continue  # already failed while writing its SDF
            # DD-185: lowercase=False -- this filename round-trips back into
            # CompoundIdentity.from_docking_filename's case-preservation promise.
            safe_identifier = sanitize_identifier_for_filesystem(request.ligand.identifier, lowercase=False)
            produced = out_dir / f"{_meeko_batch_key(request.candidate_index)}.pdbqt"
            if not produced.exists():
                results[request.candidate_index] = DockingRunnerError(
                    f"Meeko ligand preparation failed for "
                    f"'{sdf_paths[request.candidate_index]}': {diagnostics}"
                )
                continue
            #
            # Moved into the candidate's own workspace under the same
            # name the unbatched path uses -- from here on nothing
            # downstream can tell whether preparation was batched.
            #
            final_path = request.workspace / f"{safe_identifier}.pdbqt"
            shutil.move(str(produced), str(final_path))
            warn_if_macrocycle(
                request.ligand.identifier, final_path, sdf_paths[request.candidate_index],
            )
            results[request.candidate_index] = final_path
    finally:
        shutil.rmtree(scratch, ignore_errors=True)

    return results


# Two-letter element symbols that appear as monatomic ions in receptor
# PDBs (residue name == atom name == element). Used ONLY to disambiguate
# a genuine metal/halide ion from a protein backbone/side-chain atom that
# happens to share the same letters (the classic "CA" = C-alpha vs
# calcium collision) -- see `_infer_pdb_element` (DD-093).
_MONATOMIC_ION_ELEMENTS = frozenset({
    "NA", "CL", "MG", "CA", "ZN", "FE", "MN", "CU", "CO", "NI", "SE",
    "BR", "LI", "BA", "SR", "CS", "RB", "HG", "CD", "AL", "AU", "AG",
    "PT", "PB", "MO", "CR", "CM",
})


def _infer_pdb_element(atom_name: str, res_name: str) -> str:
    """
    DD-093: infer a right-justified 2-column element symbol from a PDB
    atom's name (cols 13-16) and residue name (cols 18-20), for records
    whose element column (77-78) is blank -- the common shape of a
    GROMACS-minimized receptor PDB, which Meeko's `mk_prepare_receptor`
    rejects with a bare "Element '' not found".

    The rule is deterministic and context-aware, never a guess:

    * A monatomic ion (residue name is itself an element symbol and the
      atom name starts with it -- e.g. residue `ZN`, atom `ZN`) resolves
      to that full two-letter element. This is the ONLY case that yields
      two letters, so `CA`/`MG`/... as ions are correct.
    * Every other atom -- i.e. an atom inside a polymer residue -- takes
      its element from the FIRST alphabetic character of the atom name.
      For all standard amino-acid / nucleic atoms this is exact: `CA`,
      `CB`, `C`, `CG1` -> C; `N`, `ND1`, `NE2` -> N; `OD1`, `OG` -> O;
      `SG`, `SD` -> S; `HA`, `1HB` -> H. Crucially, a protein `CA`
      (residue `GLU`, not an ion residue) correctly stays carbon.

    Returns "" only when the name has no alphabetic character at all
    (left blank, same as the input -- never fabricated).
    """

    alpha = "".join(ch for ch in atom_name if ch.isalpha()).upper()
    if not alpha:
        return ""

    res = res_name.strip().upper()
    if res in _MONATOMIC_ION_ELEMENTS and alpha.startswith(res):
        return res.capitalize()

    return alpha[0]


_ELEMENT_SYMBOLS = frozenset(s.upper() for s in (
    'H', 'He', 'Li', 'Be', 'B', 'C', 'N', 'O', 'F', 'Ne', 'Na', 'Mg', 'Al', 'Si',
    'P', 'S', 'Cl', 'Ar', 'K', 'Ca', 'Sc', 'Ti', 'V', 'Cr', 'Mn', 'Fe', 'Co', 'Ni',
    'Cu', 'Zn', 'Ga', 'Ge', 'As', 'Se', 'Br', 'Kr', 'Rb', 'Sr', 'Y', 'Zr', 'Nb', 'Mo',
    'Tc', 'Ru', 'Rh', 'Pd', 'Ag', 'Cd', 'In', 'Sn', 'Sb', 'Te', 'I', 'Xe', 'Cs', 'Ba',
    'La', 'Ce', 'Pr', 'Nd', 'Pm', 'Sm', 'Eu', 'Gd', 'Tb', 'Dy', 'Ho', 'Er', 'Tm', 'Yb',
    'Lu', 'Hf', 'Ta', 'W', 'Re', 'Os', 'Ir', 'Pt', 'Au', 'Hg', 'Tl', 'Pb', 'Bi', 'Po',
    'At', 'Rn', 'Fr', 'Ra', 'Ac', 'Th', 'Pa', 'U', 'Np', 'Pu', 'Am', 'Cm', 'Bk', 'Cf',
    'Es', 'Fm', 'Md', 'No', 'Lr', 'Rf', 'Db', 'Sg', 'Bh', 'Hs', 'Mt', 'Ds', 'Rg', 'Cn',
    'Nh', 'Fl', 'Mc', 'Lv', 'Ts', 'Og', 'D'
))

# Tokens that are both an element symbol and an AutoDock atom type:
# NA = sodium or nitrogen-acceptor, OS = osmium or sulfur-bonded oxygen,
# HS = hassium or sulfur-bonded hydrogen. Read as the element only where
# that is chemically possible: not on a standard polymer residue (no
# protein or nucleic-acid atom is Na/Os/Hs), and on an atom whose name
# begins with the element (a sodium is 'NA'/'NA1'; an AutoDock acceptor
# nitrogen is 'N1', 'ND1', ...). Anywhere else it is an AutoDock type (#187).
_ELEMENT_OR_AUTODOCK_TYPE = frozenset({"NA", "OS", "HS"})
_POLYMER_RESIDUES = frozenset({
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
    "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
    "HID", "HIE", "HIP", "HSD", "HSE", "HSP", "CYX", "CYM", "ASH", "GLH",
    "LYN", "MSE", "SEC", "PYL", "DA", "DC", "DG", "DT", "A", "C", "G", "U",
})


def _invalid_element_tokens(coordinate_lines: list[str]) -> dict[str, list[str]]:
    """
    Element-column (77-78) tokens that are not an element, or that are an
    AutoDock type which happens to spell one. Maps token -> example lines.
    Blank columns are not reported here; DD-093 infers those.
    """

    bad: dict[str, list[str]] = {}
    for line in coordinate_lines:
        token = line[76:78].strip().upper()
        if not token:
            continue
        if token not in _ELEMENT_SYMBOLS:
            bad.setdefault(token, []).append(line)
            continue
        if token in _ELEMENT_OR_AUTODOCK_TYPE and (
            line[17:20].strip().upper() in _POLYMER_RESIDUES
            or not line[12:16].strip().upper().startswith(token)
        ):
            bad.setdefault(token, []).append(line)
    return bad


def ensure_pdb_has_elements(receptor_path: Path, workspace: Path) -> Path:
    """
    DD-093: guarantee a receptor `.pdb` carries an element symbol on
    every ATOM/HETATM record. Standard docking tools (and PDBs from
    PyMOL/Chimera) fill columns 77-78; a GROMACS-minimized receptor, or
    one written by Swiss-PdbViewer/Discovery Studio (DD-115 -- found
    against a real `Minimized_4ey7.pdb`), typically truncates the line
    before them. If every record already has an element, the original
    path is returned UNCHANGED (zero-cost, no rewrite). Only when at
    least one is missing is a normalized copy written into `workspace`
    -- cols 1-76 preserved verbatim, the inferred element written
    right-justified in 77-78 (`_infer_pdb_element`), nothing else
    touched. Non-coordinate records pass through byte-for-byte.

    Public (not `_`-prefixed) because DD-115 gave it a second real
    caller: originally only `_meeko_prepare_receptor_pdbqt` called this
    (so Meeko's own receptor-prep parsing wouldn't crash), but
    `RedockingValidator.run` (`redocking_validation.py`) now calls it
    too, on `config.receptor` itself, so `BuildEngine.reconstruct`'s
    OWN, separate re-parse of the receptor (for RMSD/complex
    reconstruction after docking) doesn't fail Missing-element
    validation the same way -- see DD-115.
    """

    try:
        lines = receptor_path.read_text(encoding="utf-8").splitlines()
    except OSError:
        # Let Meeko surface its own read error downstream, unchanged.
        return receptor_path

    def _has_blank_element(line: str) -> bool:
        return line[76:78].strip() == ""

    coordinate_lines = [ln for ln in lines if ln.startswith(("ATOM", "HETATM"))]

    # #187: a present-but-wrong element is refused, never coerced. A file
    # written back from PDBQT carries AutoDock atom TYPES here ('A', 'OA',
    # 'HD', ...), and some of those spell real elements ('NA' = sodium or
    # nitrogen-acceptor), so any mapping would be a silent guess about the
    # chemistry.
    invalid = _invalid_element_tokens(coordinate_lines)
    if invalid:
        examples = "; ".join(
            f"'{lines_[0].rstrip()}'" for lines_ in list(invalid.values())[:2]
        )
        raise DockingRunnerError(
            f"Receptor '{receptor_path}' has element symbols in PDB columns "
            f"77-78 that are not chemical elements, or are AutoDock atom types "
            f"that only look like one: {', '.join(sorted(invalid))} "
            f"({sum(len(v) for v in invalid.values())} records; e.g. {examples}). "
            "This usually means the file was written back from a PDBQT. "
            "Dock2MD refuses rather than guess an element: 'NA', for "
            "example, is sodium or an AutoDock nitrogen acceptor. Supply the "
            "original PDB, or rewrite columns 77-78 with real element symbols."
        )

    if not any(_has_blank_element(ln) for ln in coordinate_lines):
        return receptor_path

    fixed: list[str] = []
    for line in lines:
        if line.startswith(("ATOM", "HETATM")) and _has_blank_element(line):
            atom_name = line[12:16]
            res_name = line[17:20]
            element = _infer_pdb_element(atom_name, res_name)
            body = line[:76].ljust(76)
            trailer = line[78:] if len(line) > 78 else ""
            fixed.append(f"{body}{element.rjust(2)}{trailer}")
        else:
            fixed.append(line)

    from .constants import PDB_EXTENSION

    normalized = workspace / f"{receptor_path.stem}_elements{PDB_EXTENSION}"
    normalized.write_text("\n".join(fixed) + "\n", encoding="utf-8")
    logger.info(
        "Receptor '%s' had missing PDB element columns -- wrote element-normalized "
        "copy for engine preparation: %s", receptor_path.name, normalized,
    )
    return normalized


def _detect_altloc_conformers(
    receptor_path: Path, include_single: bool = False,
) -> tuple[list[str], set[str]]:
    """
    DD-121: real, distinct alternate-location ('altLoc', PDB column 17)
    residues present on ATOM/HETATM records -- used to auto-default
    `--default_altloc` when the caller didn't supply one. Meeko's own
    `--default_altloc` is a SINGLE letter applied uniformly to every
    ambiguous residue in the receptor (not a per-residue choice -- that
    is what `--wanted_altloc` is for, not used here), so this reports
    (a) which residues carry more than one conformer, for the log line,
    and (b) the full set of distinct altLoc codes seen ACROSS all of
    them, for picking one global default from.

    Returns `(residue_labels, all_codes)`, e.g. `(["A:SER155", ...],
    {"A", "B"})`. A residue with only a SINGLE non-blank altLoc code is
    not counted as ambiguous while the receptor has residues with two or
    more codes: there is nothing to choose between for it.

    #518: with `include_single=True`, when NO residue has two or more
    codes but some residues carry a single code, those residues are
    reported instead (and their code is returned). The receptor that
    `validate-docking --complex` extracts is exactly this case -- it
    keeps only the first conformer's atoms but leaves the altLoc letter
    on them -- and Meeko still refuses any residue that carries an
    altLoc letter, so reporting nothing made the DD-121 auto-default
    miss it and the run stop. Only `_choose_default_altloc` (the
    package's receptor preparation) asks for this; the default is
    unchanged, so `validation/stage3_dispatchers.py`, which calls this
    function directly (DD-244), behaves as before. Where the receptor
    already has multi-code residues the result is unchanged either way.
    """

    try:
        lines = receptor_path.read_text(encoding="utf-8").splitlines()
    except OSError:
        return [], set()

    codes_by_residue: dict[tuple[str, str, str], set[str]] = {}
    order: list[tuple[str, str, str]] = []
    for line in lines:
        if not line.startswith(("ATOM", "HETATM")) or len(line) < 27:
            continue
        altloc = line[16]
        if altloc in (" ", ""):
            continue
        key = (line[21], line[17:20].strip(), line[22:26].strip())
        if key not in codes_by_residue:
            codes_by_residue[key] = set()
            order.append(key)
        codes_by_residue[key].add(altloc)

    residue_labels: list[str] = []
    all_codes: set[str] = set()
    for key in order:
        codes = codes_by_residue[key]
        if len(codes) < 2:
            continue
        chain, resname, resnum = key
        residue_labels.append(f"{chain}:{resname}{resnum}")
        all_codes |= codes
    if include_single and not residue_labels:
        # #518: only single-code residues exist; Meeko refuses them anyway.
        for key in order:
            chain, resname, resnum = key
            residue_labels.append(f"{chain}:{resname}{resnum}")
            all_codes |= codes_by_residue[key]
    return residue_labels, all_codes


def _choose_default_altloc(
    receptor_path: Path, default_altloc: Optional[str],
) -> tuple[Optional[str], list[str], set[str]]:
    """
    The single place the receptor's altloc code is chosen (DD-121), so the
    code Meeko is given and the code recorded in the manifest cannot
    diverge. Returns `(code, residue_labels, codes_present)`: the caller's
    own `default_altloc` when given, else `'A'` (or the first sorted code)
    when the receptor has ambiguous residues, else `None`.
    """

    residue_labels, codes = _detect_altloc_conformers(receptor_path, include_single=True)
    if default_altloc is None and residue_labels:
        default_altloc = "A" if "A" in codes else sorted(codes)[0]
    return default_altloc, residue_labels, codes


def _altloc_occupancies(
    receptor_path: Path, residue_labels: list[str],
) -> dict[str, dict[str, float]]:
    """Occupancy (PDB columns 55-60) of each altloc code, per ambiguous residue."""

    wanted = set(residue_labels)
    occupancies: dict[str, dict[str, float]] = {}
    try:
        lines = receptor_path.read_text(encoding="utf-8").splitlines()
    except OSError:
        return occupancies
    for line in lines:
        if not line.startswith(("ATOM", "HETATM")) or len(line) < 27 or line[16] == " ":
            continue
        label = f"{line[21]}:{line[17:20].strip()}{line[22:26].strip()}"
        if label not in wanted:
            continue
        try:
            occupancy = float(line[54:60])
        except ValueError:
            continue
        # The first atom seen per code stands for the conformer; occupancy
        # is uniform across a conformer's atoms in a well-formed file.
        occupancies.setdefault(label, {}).setdefault(line[16], occupancy)
    return occupancies


def receptor_altloc_record(
    receptor_path: Path, default_altloc: Optional[str] = None,
) -> Optional[dict]:
    """
    What the altloc choice was, for `run_manifest.json` (#504). `None` when
    there is nothing to record: a `.pdbqt` receptor (used as given), or no
    residue carrying an altLoc letter. Since #518 a residue with a single
    altLoc code is recorded too when no residue has two or more (the case
    of the receptor `validate-docking --complex` extracts), because Meeko
    refuses it and the auto-default applies. Absence therefore does not prove
    the receptor had no altlocs (a `.pdbqt` is never inspected).

    The occupancies are recorded because DD-121's premise ("typically
    tied") is checkable per run, and is not always true: on 4EY7 'A' is
    the minor conformer for three of four residues.
    """

    from .constants import PDBQT_EXTENSION

    if receptor_path.suffix.lower() == PDBQT_EXTENSION:
        return None
    code, residue_labels, codes = _choose_default_altloc(receptor_path, default_altloc)
    if not residue_labels:
        return None
    return {
        "altloc": {
            "code": code,
            "selection": "explicit" if default_altloc is not None else "automatic",
            "residues": residue_labels,
            "codes_present": sorted(codes),
            "occupancies": _altloc_occupancies(receptor_path, residue_labels),
        },
    }


def _meeko_prepare_receptor_pdbqt(
    receptor_path: Path, out_basename: Path, *, default_altloc: Optional[str] = None,
    timeout: Optional[float] = None, info: Optional[dict] = None,
) -> Path:
    """
    `info`, when given, is filled in place with what the preparation learned
    that the returned path does not carry: `template_residues`, the residue
    names Meeko had no stored template for and so built one from the chemical
    definition it downloads from rcsb.org (issue #591). See
    `receptor_template_record`.

    Shared Meeko-based receptor PDBQT preparation for every AutoDock-
    family runner (DD-042). `receptor_path` may be `.pdb` or `.pdbqt`
    -- an already-PDBQT receptor is used directly (no re-preparation,
    since a real PDBQT receptor is already engine-native); a `.pdb`
    receptor is converted via `mk_prepare_receptor.py --read_pdb`.

    `default_altloc` (DD-114, auto-defaulted since DD-121): a real,
    common crystal structure -- T4 lysozyme L99A (3HTB), among many
    others -- carries alternate location ('altLoc') conformers on some
    residues. Meeko refuses to proceed at all when it finds one
    (`--read_pdb`'s own hard error: "Residues with alternate
    location... specify an altloc for each with option wanted_altloc
    or a general default altloc with option default_altloc"), never
    silently picking one on its own.

    DD-121: when `default_altloc` isn't given, real crystallographic
    occupancy data (checked directly against real structures --
    3HTB, 1D3H -- not assumed) shows these conformer PAIRS are
    overwhelmingly recorded at TIED 50/50 occupancy, meaning there is
    typically no scientifically-preferable choice between them to
    silently withhold in the first place -- picking `'A'` (the
    conventional first-listed conformer, the same tie-breaking
    convention this project's own real-PDB survey confirms is
    genuinely a coin flip in the common case) is a deterministic
    default, not an uninformed guess. Auto-detected here
    (`_detect_altloc_conformers`) and applied automatically, WITH a
    real, visible `logger.warning` naming the exact residues and the
    code chosen, so it is never silent -- `--default-altloc`/
    `wanted_altloc` remain available whenever a real, occupancy-
    informed choice differs from the default.
    """

    from .constants import PDBQT_EXTENSION

    if receptor_path.suffix.lower() == PDBQT_EXTENSION:
        return receptor_path

    import subprocess

    # DD-093: normalize missing PDB element columns before Meeko.
    receptor_path = ensure_pdb_has_elements(receptor_path, out_basename.parent)

    if default_altloc is None:
        default_altloc, altloc_residues, _ = _choose_default_altloc(receptor_path, None)
        if altloc_residues:
            logger.warning(
                "Receptor '%s' has alternate-location conformers on %d residue(s) "
                "(%s) -- auto-defaulting to altloc '%s' (DD-121; a deterministic "
                "tie-break, not an occupancy-informed choice). The code and the "
                "per-residue occupancies are recorded in the run manifest under "
                "run_stage.receptor_preparation. `run` and `dock` have no option "
                "to choose another code; `validate-docking --default-altloc` does.",
                receptor_path.name, len(altloc_residues),
                ", ".join(altloc_residues), default_altloc,
            )

    # Strip any alkali spectator ions (NA, K, LI, RB, CS) which Meeko cannot parameterize
    alkali_metals = {"NA", "K", "LI", "RB", "CS"}
    try:
        rec_lines = receptor_path.read_text(encoding="utf-8").splitlines(keepends=True)
        has_alkali = any(
            ln[:6].strip() in ("HETATM", "ATOM") and (
                ln[17:20].strip().upper() in alkali_metals
                or (len(ln) >= 78 and ln[76:78].strip().upper() in alkali_metals)
            )
            for ln in rec_lines
        )
        if has_alkali:
            cleaned_lines = [
                ln for ln in rec_lines
                if not (
                    ln[:6].strip() in ("HETATM", "ATOM") and (
                        ln[17:20].strip().upper() in alkali_metals
                        or (len(ln) >= 78 and ln[76:78].strip().upper() in alkali_metals)
                    )
                )
            ]
            cleaned_receptor = out_basename.parent / f"{receptor_path.stem}_no_alkali.pdb"
            cleaned_receptor.write_text("".join(cleaned_lines), encoding="utf-8")
            logger.warning(
                "Receptor '%s' contains alkali metal ion(s) unsupported by Meeko/AutoDock "
                "-- stripped for docking; catalytic/divalent metals (Zn, Mg, Ca, Mn, Fe) are preserved.",
                receptor_path.name,
            )
            receptor_path = cleaned_receptor
    except OSError as exc:
        # The receptor is passed to Meeko unchanged; if it holds alkali ions,
        # Meeko will fail on them. Say why the strip did not happen, so that
        # later error is not the only clue.
        logger.warning(
            "Could not check or strip alkali metal ions in receptor '%s' (%s: %s); "
            "it is passed to Meeko as given.",
            receptor_path.name, type(exc).__name__, exc,
        )

    mk_prepare_receptor = resolve_binary("mk_prepare_receptor.py")
    cmd = [
        mk_prepare_receptor, "--read_pdb", str(receptor_path),
        "-o", str(out_basename), "-p", "-a",
    ]
    if default_altloc is not None:
        cmd += ["--default_altloc", default_altloc]
    result, attempts = _run_meeko_receptor_command(
        cmd, timeout=timeout, what=f"Meeko receptor preparation of '{receptor_path}'",
    )
    out_path = out_basename.with_suffix(PDBQT_EXTENSION)
    succeeded = result.returncode == 0 and out_path.exists()
    record_use(
        "meeko", status="executed" if result.returncode == 0 else "failed",
        detail=_attempts_detail("receptor PDBQT preparation", attempts, result.returncode == 0),
    )
    if not succeeded:
        cause, remedy = _explain_meeko_receptor_failure(result.stderr.strip() or result.stdout.strip())
        tried = f" It was tried {attempts} times." if attempts > 1 else ""
        raise DockingRunnerError(
            f"Meeko receptor preparation failed for '{receptor_path}': {cause}{tried}",
            remedy,
        )
    if info is not None:
        info["template_residues"] = _meeko_template_residues(
            "\n".join(filter(None, (result.stderr, result.stdout))))
    return out_path


def _meeko_template_residues(output: str) -> list[str]:
    """The residue names Meeko built a template for (its "not in residue_templates" warning), sorted."""

    names: set[str] = set()
    for match in _MEEKO_UNKNOWN_RESIDUES_RE.finditer(output or ""):
        names.update(name for _, name in _MEEKO_RESIDUE_ENTRY_RE.findall(match.group(1)))
    return sorted(names)


def receptor_template_record(
    prepared_receptor: Path, info: dict, altloc_record: Optional[dict],
) -> Optional[dict]:
    """
    `receptor_preparation` for `run_manifest.json`: the altloc record (#504) plus, when Meeko had to build a
    residue template (a cofactor, say), the residue names and the SHA-256 of the receptor PDBQT it produced
    (issue #591).

    Meeko downloads the chemical definition of a residue it has no stored template for from rcsb.org at run
    time, and the definition is not kept, so a run's receptor depends on a remote file. The hash of the
    prepared receptor is the record of what that file produced; two runs whose hashes differ prepared different
    receptors. Record-only: it is not part of the resume fingerprint, and nothing is added for a receptor
    whose residues Meeko already knows, so those manifests are unchanged.
    """

    residues = (info or {}).get("template_residues") or []
    if not residues:
        return altloc_record
    import hashlib

    digest = hashlib.sha256(Path(prepared_receptor).read_bytes()).hexdigest()
    record = dict(altloc_record or {})
    record["meeko_templates"] = {
        "residues_built_from_rcsb": list(residues),
        "prepared_receptor_sha256": digest,
    }
    return record


_MEEKO_UNKNOWN_RESIDUES_RE = re.compile(r"Input residues \{([^}]*)\} not in residue_templates")
_MEEKO_RESIDUE_ENTRY_RE = re.compile(r"'([^']+)':\s*'([^']+)'")
_MEEKO_ELEMENT_RE = re.compile(r"Element (\w+) doesn't have an implemented covalent radius")
_MEEKO_TEMPLATE_FAILED_RE = re.compile(r"Failed building template from CCD for resname='([^']+)'")
# Meeko fetches the chemical definition of a residue it has no stored template for from rcsb.org at run
# time (meeko/chemtempgen.py fetch_from_pdb): after 5 retries, or at once on an HTTP 404 (issue #591).
_MEEKO_DOWNLOAD_FAILED_RE = re.compile(r"Could not download CIF file for (\w+)\. Error: ([^\n]*)")
_MEEKO_NOT_AT_RCSB_RE = re.compile(r"Ligand (\w+) not available from rcsb\.org")

#
# Issue #569 / DD-489: Meeko's hydrogen placement for a residue it builds a template for fails now and then on
# the same input (7 of 360 sequential runs on the 18 Astex receptors that build a template; 2 of those
# receptors, both with FAD; every successful run of a receptor gave byte-identical output, so a repeat cannot
# change a result). One fresh process usually succeeds, so the receptor preparation is repeated, but only for
# this exact error and never for any other failure, up to this many attempts in total.
#
MEEKO_RECEPTOR_MAX_ATTEMPTS = 3


def _meeko_terminal_exception(text: str) -> str:
    """The last line of a Python traceback in Meeko's output, or '' when the output holds no traceback."""

    if "Traceback (most recent call last)" in (text or ""):
        return next((ln.strip() for ln in reversed(text.splitlines()) if ln.strip()), "")
    return ""


def _is_meeko_hydrogen_placement_error(terminal: str) -> bool:
    return bool(terminal) and (("H positions but deleted" in terminal) or "Range Error" in terminal)


def _run_meeko_receptor_command(cmd, *, timeout, what: str):
    """
    Run a `mk_prepare_receptor.py` command and, when it fails with Meeko's intermittent hydrogen-placement
    error (the terminal exception, not a warning), run it again in a fresh process, up to
    MEEKO_RECEPTOR_MAX_ATTEMPTS attempts in total. Any other failure is returned at once, unretried.
    Returns `(result, attempts)`; each failed attempt is logged as a WARNING.
    """

    import subprocess

    attempts = 0
    while True:
        attempts += 1
        result = run_bounded(subprocess.run, cmd, timeout=timeout, what=what)
        if result.returncode == 0:
            return result, attempts
        output = (result.stderr or "").strip() or (result.stdout or "").strip()
        terminal = _meeko_terminal_exception(output)
        if attempts >= MEEKO_RECEPTOR_MAX_ATTEMPTS or not _is_meeko_hydrogen_placement_error(terminal):
            return result, attempts
        logger.warning(
            "%s: attempt %d of %d failed with Meeko's intermittent hydrogen-placement error (%s; issue #569); "
            "trying again in a fresh process.",
            what, attempts, MEEKO_RECEPTOR_MAX_ATTEMPTS, terminal,
        )


def _attempts_detail(detail: str, attempts: int, succeeded: bool) -> str:
    """The dependency-use detail: unchanged for a first-attempt result, else it says how many attempts it took."""

    if attempts == 1:
        return detail
    return f"{detail} (succeeded on attempt {attempts} of {MEEKO_RECEPTOR_MAX_ATTEMPTS})" if succeeded else \
        f"{detail} (failed after {attempts} attempts)"


def _explain_meeko_receptor_failure(output: str) -> tuple[str, Optional[str]]:
    """
    Turn Meeko's receptor-preparation stderr into the cause first (and a remedy),
    instead of the raw Python warnings, tracebacks and site-packages paths.

    Recognised: residues Meeko has no template for (cofactors, glycans, additives),
    an element without a covalent radius, and Meeko's hydrogen-placement errors,
    which were seen to be intermittent (issue #569). Anything else keeps Meeko's
    last meaningful line. The full output is logged at DEBUG, never dropped.

    The cause is decided by the terminal exception, not by warnings: Meeko prints
    "not in residue_templates" whenever it has to build a template, successful runs
    included, so that warning alone says nothing about why a run failed (issue #585:
    a hydrogen-placement failure on a receptor with FAD was reported as "no template
    for FAD").
    """

    text = output or ""
    logger.debug("Meeko receptor preparation output:\n%s", text)

    # Issue #591: for a residue it has no stored template for, Meeko downloads the definition from
    # rcsb.org. When that fails the cause is the network (or an unknown residue code), not the residue.
    download = _MEEKO_DOWNLOAD_FAILED_RE.search(text)
    if download:
        return (
            f"Meeko needs the chemical definition of the residue {download.group(1)} from rcsb.org "
            f"(files.rcsb.org) and could not download it ({download.group(2).strip()}). This is a "
            "network problem, not a problem with the residue.",
            "Check network, proxy and firewall access to files.rcsb.org, or prepare the receptor yourself "
            "with Meeko's mk_prepare_receptor.py (its --cache_templates and --add_templates options keep "
            "templates for offline use) and pass the PDBQT where the command accepts one.",
        )
    not_at_rcsb = _MEEKO_NOT_AT_RCSB_RE.search(text)
    if not_at_rcsb:
        return (
            f"Meeko looked up the residue {not_at_rcsb.group(1)} at rcsb.org to build a template for it and "
            "rcsb.org does not know that residue code, so no template can be built.",
            "Remove the residue from the receptor file, give Meeko a template for it (mk_prepare_receptor.py "
            "--add_templates resname:file.sdf) and pass the resulting PDBQT where the command accepts one, "
            "or correct the residue name. Removing a cofactor from the binding site changes the docking "
            "problem, so decide that on scientific grounds.",
        )

    unknown = _MEEKO_UNKNOWN_RESIDUES_RE.search(text)
    shown = ""
    if unknown:
        by_name: dict[str, list[str]] = {}
        for res_id, resname in _MEEKO_RESIDUE_ENTRY_RE.findall(unknown.group(1)):
            by_name.setdefault(resname, []).append(res_id)
        shown = "; ".join(
            f"{name} ({', '.join(ids[:4])}{', ...' if len(ids) > 4 else ''})"
            for name, ids in sorted(by_name.items())
        )

    # The terminal exception: the last line of a Python traceback, if the output holds one.
    terminal = _meeko_terminal_exception(text)
    if _is_meeko_hydrogen_placement_error(terminal):
        context = f" (it was building templates for {shown})" if shown else ""
        return (
            f"Meeko failed while placing hydrogens on a residue it had to build a template for{context}. "
            "This failure was observed to be intermittent for the same input.",
            "Run the command again; if it keeps failing, remove or prepare the residue named in "
            "Meeko's output (see the DEBUG log).",
        )

    failed = _MEEKO_TEMPLATE_FAILED_RE.search(text)
    # "No template" is claimed only when the output has no traceback (Meeko's plain refusal) or says that
    # building a template failed; a traceback ending in something else is reported as that something else.
    if unknown and (not terminal or failed):
        extra = f" Meeko could not build a template for {failed.group(1)}." if failed else ""
        return (
            f"the receptor contains residue(s) Meeko has no template for: {shown}.{extra} "
            "These are usually cofactors, glycans, covalently bound groups or crystallisation additives.",
            "Remove those residues from the receptor file (or prepare the receptor yourself and "
            "pass it as a PDBQT where the command accepts one). Removing a cofactor from the "
            "binding site changes the docking problem, so decide that on scientific grounds.",
        )
    element = _MEEKO_ELEMENT_RE.search(text)
    if element:
        return (
            f"the receptor contains the element {element.group(1)}, which has no covalent radius in "
            "RDKit/Meeko, so bonds cannot be perceived.",
            f"Remove the {element.group(1)} atom(s) from the receptor file, or prepare the receptor yourself.",
        )
    if unknown and terminal:
        # Meeko was building templates for these residues when it raised something else (for modified
        # cysteines such as BME and CME: "adjacent_mol doesn't contain the mapped atoms ..."): keep
        # both the residues it was working on and the exception, and claim neither as the whole cause.
        return (
            f"Meeko failed while building templates for residue(s) it has no stored template for ({shown}): {terminal}",
            "If the failure repeats, remove those residues from the receptor file or prepare the receptor "
            "yourself. Removing a cofactor from the binding site changes the docking problem, so decide "
            "that on scientific grounds.",
        )
    if ("Updated" in text and "H positions but deleted" in text) or "Range Error" in text:
        return (
            "Meeko failed while placing hydrogens on a template-built residue. This failure was "
            "observed to be intermittent for the same input.",
            "Run the command again; if it keeps failing, remove or prepare the residue named in "
            "Meeko's output (see the DEBUG log).",
        )
    lines = [
        ln.strip() for ln in text.splitlines()
        if ln.strip() and "warnings.warn" not in ln and "Warning" not in ln
        and not ln.lstrip().startswith(("File ", "Traceback"))
    ]
    return (lines[-1] if lines else "Meeko gave no message.", None)


def _meeko_prepare_flexible_receptor_pdbqt(
    receptor_path: Path, out_basename: Path, flexible_residues: tuple[str, ...],
    *, timeout: Optional[float] = None,
) -> tuple[Path, Path]:
    """
    Shared Meeko-based flexible-receptor PDBQT preparation for the three
    `DockingRunner` conformers that share Vina's native `--receptor`/
    `--flex` split-receptor mechanism (Vina/Smina/GNINA -- DD-054/
    DD-054B). Confirmed against the real, installed Meeko 0.7.1
    `mk_prepare_receptor.py --read_pdb <r.pdb> -o <basename> -p -f
    "<chain:resnum>,..."`, which writes exactly two files:
    `<basename>_rigid.pdbqt` (the static part, passed as `--receptor`)
    and `<basename>_flex.pdbqt` (the named side chains, passed as
    `--flex`) -- never a single combined file.

    `flexible_residues` are already-validated, chain-qualified canonical
    keys ('A:ARG132', DD-050 §5/DD-054A) -- re-split here (via the
    existing `_split_residue_token`, never a second grammar) only to
    drop the residue name, since Meeko's own `--flexres` takes bare
    `chain:resnum` and rejects a residue name.

    Only a `.pdb` receptor is supported: Meeko's `--read_pdb` cannot
    read an already-prepared `.pdbqt` (unlike the shortcut
    `_meeko_prepare_receptor_pdbqt` takes for the rigid-only path,
    which is a pass-through, not a re-preparation), and flexible
    splitting genuinely requires re-preparation from source.

    Where the files are written (DD-054B verification): `out_basename`
    is always `receptor` under the SAME per-batch receptor workspace
    the rigid-only path already uses -- `RunEngine.run()`'s
    `receptor_workspace = Path(tempfile.mkdtemp(prefix=
    "dock2md_run_receptor_"))`, one directory per run, created once,
    reused for every candidate. So the two real files this function
    writes are always, deterministically:
    `<receptor_workspace>/receptor_rigid.pdbqt` and
    `<receptor_workspace>/receptor_flex.pdbqt` -- the filename depends
    only on the fixed `"receptor"` basename `RunEngine` passes, never
    on `flexible_residues`' count, order, or content (verified: 1
    residue, 2 residues, and a re-ordering of the same 2 residues all
    produce byte-identical filenames). `receptor_workspace` itself is
    always deleted at the end of `RunEngine.run()` (DD-294; it used to
    be left in the temp directory when a `--keep-*` flag was passed).
    With `--keep-prepared-inputs` its files are first copied to
    `<keep_prepared_inputs>/receptor/` -- the same lifecycle for the
    rigid-only receptor file and for DD-054B's flexible split.
    """

    from .constants import PDBQT_EXTENSION
    from .workflow_config import _split_residue_token

    if receptor_path.suffix.lower() == PDBQT_EXTENSION:
        raise DockingRunnerError(
            f"flexible_docking requires a '.pdb' receptor input; "
            f"'{receptor_path}' is already an engine-native '.pdbqt' file, "
            "which Meeko cannot re-split into rigid/flexible parts. Supply "
            "the original .pdb receptor instead."
        )

    flexres_tokens = []
    for residue in flexible_residues:
        chain, _resname, resnum = _split_residue_token(
            residue, "flexible_docking.residues",
        )
        flexres_tokens.append(f"{chain}:{resnum}")
    flexres_arg = ",".join(flexres_tokens)

    import subprocess

    # DD-093: normalize missing PDB element columns before Meeko.
    receptor_path = ensure_pdb_has_elements(receptor_path, out_basename.parent)

    mk_prepare_receptor = resolve_binary("mk_prepare_receptor.py")
    result, attempts = _run_meeko_receptor_command(
        [
            mk_prepare_receptor, "--read_pdb", str(receptor_path),
            "-o", str(out_basename), "-p", "-a", "-f", flexres_arg,
        ],
        timeout=timeout, what=f"Meeko flexible-receptor preparation of '{receptor_path}'",
    )
    rigid_path = out_basename.with_name(f"{out_basename.name}_rigid").with_suffix(PDBQT_EXTENSION)
    flex_path = out_basename.with_name(f"{out_basename.name}_flex").with_suffix(PDBQT_EXTENSION)
    record_use(
        "meeko", status="executed" if result.returncode == 0 else "failed",
        detail=_attempts_detail("flexible-receptor PDBQT preparation", attempts, result.returncode == 0),
    )
    if result.returncode != 0 or not rigid_path.exists() or not flex_path.exists():
        raise DockingRunnerError(
            f"Meeko flexible-receptor preparation failed for '{receptor_path}' "
            f"(flexible residues: {', '.join(flexible_residues)}): "
            f"{result.stderr.strip() or result.stdout.strip()}"
        )
    return rigid_path, flex_path


# ==========================================================
# Registry (mirrors docking_engine_adapter.get_engine_adapter)
# ==========================================================

#
# Imports are deferred inside get_docking_runner(), not module-level:
# every concrete runner module imports shared helpers FROM this
# module (DockingBox/PreparedReceptor/resolve_binary/_meeko_prepare_*),
# so importing them back here at module load time would be circular --
# the same constraint docking_engine_adapter.py documents for its own
# registry, resolved here via lazy import instead (that module's
# concrete adapters don't import it back, so it doesn't need this).
#
_RUNNER_NAMES = {
    "vina": ("vina_runner", "VinaRunner"),
    "smina": ("smina_runner", "SminaRunner"),
    "gnina": ("gnina_runner", "GninaRunner"),
    "autodock4": ("autodock4_runner", "AutoDock4Runner"),
    "rdock": ("rdock_runner", "RDockRunner"),
}


def get_docking_runner(engine_name: str, **kwargs) -> DockingRunner:
    """
    One construction point from a plain engine-name string (as given
    by `--engine` on the future execution CLI) -- keeps the
    name-to-class mapping defined in exactly one place, mirroring
    `docking_engine_adapter.get_engine_adapter`. `**kwargs` are passed
    through to the selected runner's constructor (e.g. `ga_run=`/
    `ga_num_evals=` for AutoDock4, `n_runs=` for rDock, binary-path
    overrides for any of them) -- each runner validates its own.
    """

    if engine_name not in _RUNNER_NAMES:
        raise DockingRunnerError(
            f"No docking runner registered for '{engine_name}' "
            f"(known: {sorted(_RUNNER_NAMES)})."
        )

    module_name, class_name = _RUNNER_NAMES[engine_name]
    import importlib

    module = importlib.import_module(f".{module_name}", package=__package__)
    runner_cls = getattr(module, class_name)
    return runner_cls(**kwargs)
