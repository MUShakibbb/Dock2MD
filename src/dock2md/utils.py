"""
utils.py

Shared utility classes for Dock2MD.

Responsibilities
----------------
* Build configuration
* Build mode enumeration
* Filesystem helpers
* Automatic project discovery

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

from dataclasses import dataclass, field
from enum import Enum
from pathlib import Path
from typing import Any, Optional

from .exceptions import InteractionsConfigError
from .validation import (
    require_positive_int, require_resume_mode, validate_exclusive_box_modes,
)
from .fingerprint import FeaturePolicy, KNOWN_INTERACTION_TYPES, parse_residue_key
from .retention import FeatureRequirement, validate_requirement_within_policy


# ==========================================================
# Build Modes
# ==========================================================


class BuildMode(Enum):
    """
    Dock2MD execution mode.
    """

    AUTO = "auto"
    MD = "md"
    VISUALIZATION = "visualization"


# ==========================================================
# Interaction-Analysis Provenance
#
# Deliberately NOT BuildMode: BuildMode answers "how did build/batch
# reconstruct this complex" (a CLI/config concept); ChemistryBasis
# answers "what chemistry basis did an interaction-analysis dataset
# rely on" (a persisted scientific provenance label, written into
# interactions.csv/fingerprints.csv/etc.). Calling the interaction-
# analysis dataset value "md" would overclaim -- no molecular dynamics
# simulation runs anywhere in Dock2MD. BuildMode.MD is unaffected and
# unchanged by this.
# ==========================================================


class ChemistryBasis(Enum):
    """
    What chemistry basis an interaction-analysis dataset relied on.

    REFERENCE_CHEMISTRY: the ligand's real bond order/formal charge/
    protonation state (from an explicit SDF/MOL2 file, a ligand
    directory match, or PubChem) informed reconstruction.

    PDBQT_EMBEDDED_SMILES: the reference ligand was a `.pdbqt` file
    (explicit or `--ligand-dir` matched) whose bond order, aromaticity,
    and formal charge came from an embedded `REMARK SMILES` annotation
    parsed by RDKit -- genuine, tool-verified chemistry, never inferred
    from 3D geometry -- with heavy-atom identity aligned onto the
    file's own coordinates via its `REMARK SMILES IDX` mapping.
    Deliberately a distinct value from REFERENCE_CHEMISTRY: the
    chemistry source and mechanism differ (an embedded annotation
    versus a standalone reference file), even though both are
    equally real, non-inferred chemistry.

    HEAVY_ATOM: reconstruction used only the docking pose's own heavy
    atoms, with chemistry (bonds/aromaticity/protonation) left entirely
    to PLIP/Open Babel's own geometric inference. Not exposed by any
    current public command -- reserved for a future analysis tier.

    DOCKING_ENGINE_NATIVE_CHEMISTRY: the docking pose's OWN output file
    carried complete, trustworthy bond order/aromaticity/formal charge
    (`DockingPose.chemistry`), so no separate reference ligand was
    resolved or needed. Deliberately distinct from REFERENCE_CHEMISTRY
    (no external/directory/PubChem file was consulted at all) and from
    HEAVY_ATOM (this chemistry is real and trusted, not geometrically
    inferred). Only ever set by an adapter whose native output format
    has been empirically validated as a trustworthy chemistry source
    for a real system -- see the rDock/rxDock adapter; this is not a
    general claim that any docking engine's native output is
    trustworthy chemistry.
    """

    REFERENCE_CHEMISTRY = "reference_chemistry"
    PDBQT_EMBEDDED_SMILES = "pdbqt_embedded_smiles"
    HEAVY_ATOM = "heavy_atom"
    DOCKING_ENGINE_NATIVE_CHEMISTRY = "docking_engine_native_chemistry"


class LigandSource(Enum):
    """
    How a compound/pose's reference ligand chemistry was resolved (or,
    for HEAVY_ATOM analysis, that none was used at all).

    NONE is reserved for a compound that never resolved a ligand at
    all (a recorded failure) -- it is not a valid resolution outcome.
    """

    EXPLICIT_LIGAND = "explicit_ligand"
    LIGAND_DIRECTORY = "ligand_directory"
    PUBCHEM = "pubchem"
    NONE = "none"
    DOCKING_POSE = "docking_pose"


# ==========================================================
# Build Configuration
# ==========================================================


@dataclass(slots=True)
class BuildConfig:
    """
    Configuration passed to BuildEngine.
    """

    receptor: Path
    docking: Path
    ligand: Optional[Path] = None
    output_directory: Path = Path("outputs")
    poses: str = "1"
    mode: BuildMode = BuildMode.AUTO
    include_hetatm: bool = False
    overwrite: bool = False
    quiet: bool = False
    validate: bool = True
    engine: str = "vina"
    gnina_score: str = "cnnscore"
    #
    # DD-108-follow-up: only meaningful for `--engine generic`'s `.pdb`
    # pose path (`generic_parser.py::_parse_pdb_pose`). That path
    # auto-detects the ligand residue via `identify_receptor_bound_
    # ligand` -- correctly rigorous, but with one real consequence: a
    # ligand that IS the deliberate target here can still be listed in
    # PLIP's `biolip_list` (a real case, not hypothetical -- folic acid
    # is both a common crystallization/cryoprotection additive in OTHER
    # structures AND VAL-004's actual validation ligand in 1RA2), and
    # gets excluded outright with no candidate left to auto-select.
    # `prepare-complex`/`validate-docking --complex` already have an
    # explicit `--ligand-resname` override for exactly this; `--engine
    # generic` needs the identical escape hatch, not a silent gap.
    #
    generic_ligand_resname: Optional[str] = None
    #
    # Internal-only, not CLI-exposed: which compound-level entry inside
    # `docking` a container-backed adapter (e.g. a future Glide
    # adapter) should resolve, when `docking` is one physical file
    # holding many compounds. Always `None` for every currently
    # implemented (file-backed) engine -- InteractionsEngine is the
    # only current writer of this field, mirroring
    # `DockingScoreRecord.container_entry`/`DockingUnit.entry_index`.
    #
    container_entry: Optional[int] = None

    def __post_init__(self) -> None:
        """
        Normalize path-like values and basic configuration.
        """

        self.receptor = Path(self.receptor)
        self.docking = Path(self.docking)

        if self.ligand is not None:
            self.ligand = Path(self.ligand)

        self.output_directory = Path(
            self.output_directory
        )

        self.poses = str(self.poses).strip()

        if not self.poses:
            self.poses = "1"

        if isinstance(self.mode, str):
            try:
                self.mode = BuildMode(
                    self.mode.lower()
                )
            except ValueError as exc:
                raise ValueError(
                    f"Unsupported build mode: "
                    f"'{self.mode}'."
                ) from exc

        self.engine = _validate_engine(self.engine, allowed=POSE_SOURCE_ENGINES)
        self.gnina_score = _validate_gnina_score(self.gnina_score)


# ==========================================================
# Interactions Configuration
# ==========================================================


# ==========================================================
# Score-Selection Option Validation (shared)
# ==========================================================


SELECTION_UNITS = ("compound", "pose")

#
# Explicit, closed engine-selection whitelist for every command that
# consumes docking output. Deliberately a plain local constant, not
# imported from docking_engine_adapter.py -- that module imports from
# parser.py, which already imports from this one, so importing it here
# would be circular. Extend this tuple (and docking_engine_adapter.py's
# own engine registry) together whenever a new engine adapter ships.
#
SUPPORTED_ENGINES = ("vina", "rdock", "smina", "gnina", "glide", "autodock4", "gold")

#
# DD-102: `build`/`batch` ONLY additionally accept `"generic"` -- a
# pose-source adapter for poses with no docking-engine provenance
# (co-crystallized ligands, PyMOL/ChimeraX/MOE/Maestro exports, MD
# snapshots, manually edited poses). Deliberately NOT added to
# `SUPPORTED_ENGINES` itself: `interactions`/`screen` (which also use
# `SUPPORTED_ENGINES`) rank/gate on score, and a generic pose has none
# -- DD-102's own frozen scope boundary excludes them from the first
# implementation. `rank`/`dock`/`run`/`validate-docking` use
# `EXECUTION_ENGINES` below and were never in scope for this anyway.
#
POSE_SOURCE_ENGINES = SUPPORTED_ENGINES + ("generic",)

#
# Engines with a real DockingRunner conformer (DD-047) -- narrower
# than SUPPORTED_ENGINES, which also lists "glide"/"gold" (read-only
# DockingEngineAdapters only; Glide/GOLD execution is explicitly out
# of scope, per DD-047/DD-046/DD-096 -- both are licensed, GUI-
# oriented commercial software that would have to be separately
# licensed and invoked, not something Dock2MD can run itself the way
# it runs Vina/AutoDock4/Smina/GNINA/rDock).
#
EXECUTION_ENGINES = ("vina", "rdock", "smina", "gnina", "autodock4")


def _validate_execution_engine(engine: str) -> str:
    engine = str(engine).strip().lower()
    if engine not in EXECUTION_ENGINES:
        raise ValueError(
            f"engine must be one of {EXECUTION_ENGINES} for docking "
            f"EXECUTION (got '{engine}') -- 'glide'/'gold' are "
            "read-only-output supported (see --engine on "
            "`interactions`/`screen`), not executable by Dock2MD itself."
        )
    return engine

#
# GNINA-specific: which of its three real score terms
# (minimizedAffinity/CNNscore/CNNaffinity) Dock2MD ranks/selects on.
# Ignored for every other engine. Default matches GNINA's own
# empirically-confirmed default pose ordering (raw MODEL order follows
# CNNscore rank, not minimizedAffinity's).
#
GNINA_SCORE_CHOICES = ("cnnscore", "cnnaffinity", "minimizedaffinity")
_GNINA_SCORE_CANONICAL = {
    "cnnscore": "CNNscore",
    "cnnaffinity": "CNNaffinity",
    "minimizedaffinity": "minimizedAffinity",
}


def _validate_engine(engine: str, allowed: tuple[str, ...] = SUPPORTED_ENGINES) -> str:
    """
    `allowed` defaults to `SUPPORTED_ENGINES` -- every caller except
    `BuildConfig` (build/batch) keeps that default unchanged.
    `BuildConfig` passes `POSE_SOURCE_ENGINES` (DD-102): `--engine
    generic` is valid there, but not for `InteractionsConfig`/
    `ScreenConfig`/anything else that ranks or gates on score.
    """
    engine = str(engine).strip().lower()
    if engine not in allowed:
        raise ValueError(
            f"engine must be one of {allowed}, got '{engine}'."
        )
    return engine


def _validate_gnina_score(gnina_score: str) -> str:
    key = str(gnina_score).strip().lower()
    if key not in GNINA_SCORE_CHOICES:
        raise ValueError(
            f"gnina_score must be one of {GNINA_SCORE_CHOICES}, got '{gnina_score}'."
        )
    return _GNINA_SCORE_CANONICAL[key]


def _validate_score_selection_options(
    *,
    score_cutoff: Optional[float],
    top_percent: Optional[float],
    top_n: Optional[int],
    selection_unit: str,
) -> None:
    """
    Shared by `InteractionsConfig` and `ScreenConfig` -- both expose
    the identical `--score-cutoff`/`--top-percent`/`--top-n`/
    `--selection-unit` option set with identical constraints, so the
    validation rule is defined exactly once rather than duplicated.

    `score_selection.py`'s `select_records` re-checks the same mutual-
    exclusivity/range rules defensively (defense in depth), but a
    config-time failure gives a fast, clear CLI error before any file
    I/O -- consistent with how the rest of Dock2MD's configs validate.
    """

    if selection_unit not in SELECTION_UNITS:
        raise InteractionsConfigError(
            f"selection_unit must be one of {SELECTION_UNITS}, got "
            f"'{selection_unit}'."
        )

    active = [v for v in (score_cutoff, top_percent, top_n) if v is not None]

    if len(active) > 1:
        raise InteractionsConfigError(
            "--score-cutoff, --top-percent, and --top-n are mutually "
            "exclusive; give at most one."
        )

    if top_percent is not None and not (0 < top_percent <= 100):
        raise InteractionsConfigError(
            f"--top-percent must satisfy 0 < value <= 100, got {top_percent}."
        )

    # DD-132: same rule as score_selection.py, opposite None policy --
    # None here means "no top-N restriction requested", not an error.
    try:
        require_positive_int("--top-n", top_n, allow_none=True)
    except ValueError as exc:
        raise InteractionsConfigError(str(exc)) from None


@dataclass(slots=True)
class InteractionsConfig:
    """
    Configuration passed to InteractionsEngine.

    Distinct from BuildConfig rather than reusing it directly: the
    `interactions` command has its own output shape (a CSV file, not
    a directory of permanent complexes), its own default mode (MD --
    interaction analysis wants the explicit-hydrogen reconstruction by
    default, not AUTO's "no ligand means visualization"), and its own
    ligand-resolution/preservation flags that don't belong on
    BuildConfig at all.
    """

    csv_output: Path
    # DD-183 item 7: exactly ONE of `docking` (raw docking output --
    # reconstruct + PLIP, the original/default shape), `complex_directory`
    # (already-reconstructed complexes -- skip reconstruction, still run
    # PLIP), or `interactions_csv_input` (an already-finished, schema-
    # compatible interactions.csv -- skip reconstruction AND PLIP
    # entirely) is required; see `InteractionsConfig.__post_init__` and
    # `interactions_engine.InteractionsEngine.run`'s dispatch. `receptor`
    # is required for the first two (PLIP needs it); not required for the
    # third, since no analysis runs at all in that mode. All three stay
    # `Optional[Path]` at the dataclass level so the SAME class serves
    # every mode -- validated, not defaulted, in `__post_init__`.
    receptor: Optional[Path] = None
    docking: Optional[Path] = None
    complex_directory: Optional[Path] = None
    interactions_csv_input: Optional[Path] = None
    # DD-276: which residue in each `complex_directory` file is the ligand,
    # when PLIP finds several sites and automatic detection is ambiguous
    # (a cofactor, a second hetero group). `complex_directory` mode only.
    complex_ligand_resname: Optional[str] = None
    ligand: Optional[Path] = None
    ligand_dir: Optional[Path] = None
    poses: str = "1"
    mode: BuildMode = BuildMode.MD
    include_hetatm: bool = False
    validate: bool = True
    fetch_pubchem: bool = False
    identifier_source: str = "auto"
    keep_complexes: Optional[Path] = None
    keep_plip_output: Optional[Path] = None
    overwrite: bool = False
    # #179: replace a manifest owned by a different run (explicit opt-in).
    overwrite_manifest: bool = False
    quiet: bool = False
    #
    # Structured run-level provenance (see run_manifest.py) -- opt-in,
    # so existing output-file-set expectations are never silently
    # changed for callers that don't ask for it.
    #
    run_manifest: Optional[Path] = None

    #
    # Docking-score discovery/selection -- entirely optional and
    # backward-compatible: when none of these five are set, every
    # existing `interactions` invocation behaves exactly as it always
    # has (see InteractionsEngine.run()'s `score_selection_active`
    # gate). scores_input/score_cutoff/top_percent/top_n are mutually
    # scoped per __post_init__ below and score_selection.py's own
    # `select_records`.
    #
    scores_input: Optional[Path] = None
    scores_output: Optional[Path] = None
    score_cutoff: Optional[float] = None
    top_percent: Optional[float] = None
    top_n: Optional[int] = None
    selection_unit: str = "compound"
    engine: str = "vina"
    gnina_score: str = "cnnscore"
    #
    # Internal-only, not CLI-exposed: see `BuildConfig.container_entry`
    # -- mirrored here for the single-file (`_run_single`) code path,
    # which reads it directly. Batch/score-selection paths get their
    # own per-unit `entry_index` from `discover()`/`scan_scores()`
    # instead of this field. Always `None` for every currently
    # implemented (file-backed) engine.
    #
    container_entry: Optional[int] = None

    def __post_init__(self) -> None:
        """Normalize path-like values and basic configuration."""

        # DD-183 item 7: exactly one input shape.
        _input_modes = [
            m for m in (self.docking, self.complex_directory, self.interactions_csv_input)
            if m is not None
        ]
        if len(_input_modes) != 1:
            raise InteractionsConfigError(
                "InteractionsConfig requires exactly one of 'docking', "
                "'complex_directory', or 'interactions_csv_input', got "
                f"{len(_input_modes)}."
            )
        # DD-183 item 7 (corrected per review): `receptor` is only ever
        # USED by the `docking` mode (BuildEngine reconstruction needs
        # it). `complex_directory` PLIPs each already-built complex file
        # directly -- confirmed against `interactions_engine.py`'s own
        # `_run_complex_directory`, which never reads `self.config.
        # receptor` -- and `interactions_csv_input` runs no analysis at
        # all. So only `docking` requires it; the other two accept an
        # optional `receptor` purely as a pass-through for a residue-
        # referencing requirement/ranking metric, never enforced here.
        if self.docking is not None and self.receptor is None:
            raise InteractionsConfigError("'receptor' is required when 'docking' is the input.")
        if self.complex_ligand_resname is not None:
            if self.complex_directory is None:
                raise InteractionsConfigError(
                    "'complex_ligand_resname' applies only to complex_directory "
                    "input (--complex-dir / complexes.ligand_resname)."
                )
            if not str(self.complex_ligand_resname).strip():
                raise InteractionsConfigError("'complex_ligand_resname' must not be empty.")
            self.complex_ligand_resname = str(self.complex_ligand_resname).strip()

        self.csv_output = Path(self.csv_output)
        if self.receptor is not None:
            self.receptor = Path(self.receptor)
        if self.docking is not None:
            self.docking = Path(self.docking)
        if self.complex_directory is not None:
            self.complex_directory = Path(self.complex_directory)
        if self.interactions_csv_input is not None:
            self.interactions_csv_input = Path(self.interactions_csv_input)
        self.engine = _validate_engine(self.engine)
        self.gnina_score = _validate_gnina_score(self.gnina_score)

        if self.ligand is not None:
            self.ligand = Path(self.ligand)

        if self.ligand_dir is not None:
            self.ligand_dir = Path(self.ligand_dir)

        if self.keep_complexes is not None:
            self.keep_complexes = Path(self.keep_complexes)

        if self.keep_plip_output is not None:
            self.keep_plip_output = Path(self.keep_plip_output)

        if self.run_manifest is not None:
            self.run_manifest = Path(self.run_manifest)

        if self.scores_input is not None:
            self.scores_input = Path(self.scores_input)

        if self.scores_output is not None:
            self.scores_output = Path(self.scores_output)

        self.poses = str(self.poses).strip()

        if not self.poses:
            self.poses = "1"

        if isinstance(self.mode, str):
            try:
                self.mode = BuildMode(self.mode.lower())
            except ValueError as exc:
                raise InteractionsConfigError(
                    f"Unsupported build mode: '{self.mode}'."
                ) from exc

        #
        # Authoritative interaction analysis requires MD reconstruction
        # only -- NOT because PLIP itself is incapable of analyzing a
        # heavy-atom-only complex (it can; Open Babel infers its own
        # bond orders/aromaticity/protonation from geometry regardless
        # of reconstruction mode), but because empirical testing found
        # a real, silent divergence: for one real compound, MD and
        # visualization reconstruction of the identical pose produced
        # different hydrogen-bond partner assignments despite an equal
        # total interaction count. `interactions`/`screen` are the
        # authoritative scientific workflow, so anything other than an
        # explicit `md` is rejected here rather than silently coerced --
        # a user who asked for `visualization` should see why, not have
        # it quietly ignored, and `auto` is rejected too rather than
        # trusted to happen to resolve to MD: that resolution currently
        # depends on ligand resolution always finding a ligand before
        # reconstruction, an indirect architectural guarantee that
        # future docking-input work could change without this check
        # noticing. `build`/`batch --mode visualization`/`auto` remain
        # fully supported for structural inspection.
        #
        if self.mode != BuildMode.MD:
            raise InteractionsConfigError(
                "`interactions` requires mode='md'. Interaction analysis "
                "uses reference-ligand chemistry for authoritative PLIP "
                "interaction generation; 'auto' and 'visualization' modes "
                "are not accepted. Empirical testing found that "
                "visualization mode's heavy-atom-only reconstruction can "
                "produce different, chemistry-sensitive PLIP interactions "
                "(a real hydrogen-bond partner reassignment was observed) "
                "for the same pose. Use `build`/`batch` for visualization "
                "or auto-mode structural inspection instead."
            )

        if self.identifier_source not in ("auto", "pubchem"):
            raise InteractionsConfigError(
                "identifier_source must be 'auto' or 'pubchem', got "
                f"'{self.identifier_source}'."
            )

        _validate_score_selection_options(
            score_cutoff=self.score_cutoff,
            top_percent=self.top_percent,
            top_n=self.top_n,
            selection_unit=self.selection_unit,
        )


# ==========================================================
# Feature-Policy Resolution (CLI/config-facing normalization)
# ==========================================================


def resolve_feature_policy(
    include_types: Optional[frozenset[str]] = None,
    exclude_types: Optional[frozenset[str]] = None,
    include_residues: Optional[frozenset[str]] = None,
    exclude_residues: Optional[frozenset[str]] = None,
) -> FeaturePolicy:
    """
    The CLI/config-facing normalization factory for `FeaturePolicy`.
    Resolves raw `--interaction-types`/`--exclude-interaction-types`/
    `--residues`/`--exclude-residues` values into one effective,
    validated `FeaturePolicy`.

    Handles only CLI-context concerns here (flag-level mutual
    exclusion, case normalization, residue-token parsing with
    flag-name context); structural correctness of the resulting
    policy (non-empty interaction types, valid residue_mode/residues
    combination, ...) is enforced a second time, unconditionally, by
    `FeaturePolicy.__post_init__` itself -- this function does not
    duplicate that validation.

    Passing neither the include nor the exclude form of a dimension
    resolves to that dimension being unrestricted (today's default
    behavior, unchanged).
    """

    if include_types is not None and exclude_types is not None:
        raise ValueError(
            "--interaction-types and --exclude-interaction-types are "
            "mutually exclusive."
        )

    if include_residues is not None and exclude_residues is not None:
        raise ValueError(
            "--residues and --exclude-residues are mutually exclusive."
        )

    if include_types is not None:
        normalized = frozenset(t.strip().lower() for t in include_types)
        unknown = normalized - KNOWN_INTERACTION_TYPES
        if unknown:
            raise ValueError(
                f"--interaction-types: unrecognized type(s) "
                f"{sorted(unknown)!r}. Expected one of: "
                f"{sorted(KNOWN_INTERACTION_TYPES)!r}."
            )
        interaction_types = normalized
    elif exclude_types is not None:
        normalized = frozenset(t.strip().lower() for t in exclude_types)
        unknown = normalized - KNOWN_INTERACTION_TYPES
        if unknown:
            raise ValueError(
                f"--exclude-interaction-types: unrecognized type(s) "
                f"{sorted(unknown)!r}. Expected one of: "
                f"{sorted(KNOWN_INTERACTION_TYPES)!r}."
            )
        interaction_types = frozenset(KNOWN_INTERACTION_TYPES) - normalized
    else:
        interaction_types = frozenset(KNOWN_INTERACTION_TYPES)

    if include_residues is not None:
        residue_mode = "include"
        try:
            residues = frozenset(parse_residue_key(token) for token in include_residues)
        except Exception as exc:
            raise ValueError(f"--residues: {exc}") from exc
    elif exclude_residues is not None:
        residue_mode = "exclude"
        try:
            residues = frozenset(parse_residue_key(token) for token in exclude_residues)
        except Exception as exc:
            raise ValueError(f"--exclude-residues: {exc}") from exc
    else:
        residue_mode = "unrestricted"
        residues = frozenset()

    return FeaturePolicy(
        interaction_types=interaction_types,
        residue_mode=residue_mode,
        residues=residues,
    )


def resolve_feature_requirement(
    require_features: Optional[frozenset[str]] = None,
    require_mode: str = "all",
) -> Optional[FeatureRequirement]:
    """
    The CLI/config-facing normalization factory for `FeatureRequirement`
    -- mirrors `resolve_feature_policy`'s role. Returns `None` (no
    requirement configured) when `require_features` is `None`/empty,
    matching `--require-features` simply not having been given.

    `FeatureRequirement.__post_init__` performs the actual structural
    validation (malformed feature strings, invalid mode); this
    function only normalizes CLI-shaped input into constructor
    arguments.
    """

    if not require_features:
        return None

    return FeatureRequirement(features=frozenset(require_features), mode=require_mode)


# ==========================================================
# Fingerprint Configuration
# ==========================================================


@dataclass(slots=True)
class FingerprintConfig:
    """
    Configuration passed to FingerprintEngine.

    A downstream, offline analysis step over an already-finished
    interaction dataset -- there is no receptor/docking/reconstruction
    input here at all, deliberately: fingerprints are meant to be
    regenerable from interactions.csv + interactions.summary.csv alone,
    without repeating PubChem retrieval, reconstruction, or PLIP.
    """

    interactions_csv: Path
    summary_csv: Path
    output: Path
    matrix: Optional[Path] = None
    reference_id: Optional[str] = None
    reference_pose: Optional[int] = None
    comparison: Optional[Path] = None
    pairwise: Optional[Path] = None
    screening: Optional[Path] = None
    retention_detail: Optional[Path] = None
    #
    # One normalized source of truth for interaction-type/residue
    # filtering -- never raw include/exclude CLI values (those are
    # resolved into this, once, by `resolve_feature_policy`, before a
    # config is ever constructed; see cli.py). Library callers may
    # also construct/pass a `FeaturePolicy` directly, bypassing
    # `resolve_feature_policy` entirely.
    #
    feature_policy: FeaturePolicy = field(default_factory=FeaturePolicy.default)
    #
    # Optional (None = no requirement configured, the default) --
    # unlike `feature_policy`, which every fingerprint always has some
    # (even if unrestricted) value for, a required-feature policy is
    # genuinely absent unless explicitly requested.
    #
    requirement: Optional[FeatureRequirement] = None
    #
    # Feature-schema (matrix column vocabulary) mode -- mutually
    # exclusive: --feature-schema-input applies an existing, frozen
    # vocabulary (FIXED mode); --feature-schema-output derives and
    # saves this run's own OBSERVED vocabulary for later reuse. Both
    # only matter together with `matrix` -- a schema is a matrix-export
    # concept, not a sparse-CSV one.
    #
    feature_schema_input: Optional[Path] = None
    feature_schema_output: Optional[Path] = None
    #
    # Generic, study-agnostic fingerprint analysis bundle (a directory):
    # fingerprint_summary.csv / feature_prevalence.csv /
    # residue_prevalence.csv / interaction_type_prevalence.csv. Never
    # hard-codes any residue or biological interpretation -- see
    # fingerprint_analysis.py.
    #
    summary_bundle: Optional[Path] = None
    #
    # Structured run-level provenance (see run_manifest.py) -- opt-in,
    # so existing output-file-set expectations are never silently
    # changed for callers that don't ask for it.
    #
    run_manifest: Optional[Path] = None
    overwrite: bool = False
    quiet: bool = False

    def __post_init__(self) -> None:
        self.interactions_csv = Path(self.interactions_csv)
        self.summary_csv = Path(self.summary_csv)
        self.output = Path(self.output)

        if self.matrix is not None:
            self.matrix = Path(self.matrix)

        if self.comparison is not None:
            self.comparison = Path(self.comparison)

        if self.pairwise is not None:
            self.pairwise = Path(self.pairwise)

        if self.screening is not None:
            self.screening = Path(self.screening)

        if self.retention_detail is not None:
            self.retention_detail = Path(self.retention_detail)

        if self.feature_schema_input is not None:
            self.feature_schema_input = Path(self.feature_schema_input)

        if self.feature_schema_output is not None:
            self.feature_schema_output = Path(self.feature_schema_output)

        if self.summary_bundle is not None:
            self.summary_bundle = Path(self.summary_bundle)

        if self.run_manifest is not None:
            self.run_manifest = Path(self.run_manifest)

        if self.feature_schema_input is not None and self.feature_schema_output is not None:
            raise ValueError(
                "--feature-schema-input and --feature-schema-output are "
                "mutually exclusive: apply an existing frozen schema, or "
                "derive and save this run's own -- not both in one run."
            )

        if self.feature_schema_input is not None and self.matrix is None:
            raise ValueError("--feature-schema-input requires --matrix.")

        #
        # --feature-schema-output does NOT require --matrix: it derives
        # and saves the observed vocabulary directly from the built
        # fingerprints (FeatureSchema.from_fingerprints), independent of
        # whether a dense matrix is also being written this run.

        #
        # --reference-id/--reference-pose must come together (both or
        # neither); --comparison/--screening/--retention-detail each
        # independently require that pair to already be selected, but
        # don't require each other -- a user may want the retention
        # screening CSV without the plain Jaccard-only comparison CSV,
        # for instance.
        #
        reference_partially_given = (
            (self.reference_id is not None) != (self.reference_pose is not None)
        )

        if reference_partially_given:
            raise ValueError(
                "--reference-id and --reference-pose must be given together."
            )

        reference_selected = (
            self.reference_id is not None and self.reference_pose is not None
        )

        needs_reference = [
            flag for flag, value in (
                ("--comparison", self.comparison),
                ("--screening", self.screening),
                ("--retention-detail", self.retention_detail),
            )
            if value is not None
        ]

        if needs_reference and not reference_selected:
            raise ValueError(
                f"{', '.join(needs_reference)} requires both "
                "--reference-id and --reference-pose."
            )

        #
        # Cross-field check between `requirement` and `feature_policy`
        # -- must happen here (config construction), before any
        # preflight or file I/O: a required feature outside the active
        # FeaturePolicy's allowed universe can never be satisfied by
        # any fingerprint built under this policy, so this is a hard
        # configuration error, not a per-run screening outcome.
        #
        validate_requirement_within_policy(self.requirement, self.feature_policy)


# ==========================================================
# Screen Configuration
# ==========================================================


@dataclass(slots=True)
class ScreenConfig:
    """
    Configuration passed to ScreenEngine.

    Orchestrates the existing, unmodified `InteractionsEngine` /
    `FingerprintEngine` pipeline behind one command -- every
    scientific option here is a direct pass-through of an option
    `interactions`/`fingerprint` already expose; screen adds no new
    scientific behavior, only fixed output-file naming, one upfront
    preflight covering the whole run, and a summary built from
    already-existing metrics.

    Unlike `FingerprintConfig` (where a reference is optional, since
    plain fingerprinting/matrix/pairwise export doesn't need one),
    `reference_id`/`reference_pose` are mandatory here: screen's whole
    purpose is reference-based retention screening, so there is no
    "run without a reference" mode for this command, and a reference
    is never auto-selected.

    `keep_complexes`/`keep_plip_output` are plain booleans here (not
    paths, unlike `InteractionsConfig`): screen fixes their location
    to a predictable subdirectory under `output_directory`
    (`complexes/`, `plip_output/`) rather than accepting an arbitrary
    user-specified path, so the whole run's output stays self-
    contained under one directory. `scores_output` follows the exact
    same convention (boolean -> `output_directory/docking_scores.csv`)
    for the same reason. `scores_input` stays a real, user-supplied
    Path, like `ligand`/`ligand_dir`, since it's an INPUT the user
    points at, not something screen places anywhere.

    ScreenEngine does not parse PDBQT scores, read the score CSV, or
    rank candidates itself -- these fields are pass-through
    configuration for `InteractionsConfig`/`InteractionsEngine`, which
    owns the entire score-selection subsystem exactly as it does for
    standalone `interactions`.
    """

    receptor: Path
    docking: Path
    output_directory: Path
    reference_id: str
    reference_pose: int
    ligand: Optional[Path] = None
    ligand_dir: Optional[Path] = None
    poses: str = "1"
    mode: BuildMode = BuildMode.MD
    include_hetatm: bool = False
    validate: bool = True
    fetch_pubchem: bool = False
    identifier_source: str = "auto"
    keep_complexes: bool = False
    keep_plip_output: bool = False
    overwrite: bool = False
    quiet: bool = False

    scores_input: Optional[Path] = None
    scores_output: bool = False
    score_cutoff: Optional[float] = None
    top_percent: Optional[float] = None
    top_n: Optional[int] = None
    selection_unit: str = "compound"

    #
    # Same single-source-of-truth `FeaturePolicy` as `FingerprintConfig`
    # -- `screen` and standalone `fingerprint` expose identical
    # filtering capability, sharing one abstraction, not two parallel
    # ones.
    #
    feature_policy: FeaturePolicy = field(default_factory=FeaturePolicy.default)
    #
    # Same optional, single-source-of-truth `FeatureRequirement` as
    # `FingerprintConfig` -- identical requirement-screening capability
    # on both commands.
    #
    requirement: Optional[FeatureRequirement] = None

    #
    # Same boolean -> fixed-subpath convention as keep_complexes/
    # scores_output above. feature_schema_input stays a real,
    # user-supplied Path (an INPUT, like scores_input/ligand_dir), not
    # something screen places anywhere.
    #
    feature_schema_input: Optional[Path] = None
    feature_schema_output: bool = False
    summary_bundle: bool = False
    run_manifest: bool = False
    engine: str = "vina"
    gnina_score: str = "cnnscore"

    def __post_init__(self) -> None:
        self.receptor = Path(self.receptor)
        self.docking = Path(self.docking)
        self.output_directory = Path(self.output_directory)
        self.engine = _validate_engine(self.engine)
        self.gnina_score = _validate_gnina_score(self.gnina_score)

        if self.ligand is not None:
            self.ligand = Path(self.ligand)

        if self.ligand_dir is not None:
            self.ligand_dir = Path(self.ligand_dir)

        if self.scores_input is not None:
            self.scores_input = Path(self.scores_input)

        if self.feature_schema_input is not None:
            self.feature_schema_input = Path(self.feature_schema_input)

        self.poses = str(self.poses).strip()

        if not self.poses:
            self.poses = "1"

        if isinstance(self.mode, str):
            try:
                self.mode = BuildMode(self.mode.lower())
            except ValueError as exc:
                raise InteractionsConfigError(
                    f"Unsupported build mode: '{self.mode}'."
                ) from exc

        #
        # Same scientific policy as InteractionsConfig (see its
        # __post_init__): `screen` orchestrates the same
        # InteractionsEngine/FingerprintEngine pipeline and produces
        # the same authoritative interaction/fingerprint/retention
        # dataset, so it is bound by the same MD-only requirement --
        # `auto` included, not just `visualization` -- rather than
        # silently coerced.
        #
        if self.mode != BuildMode.MD:
            raise ValueError(
                "`screen` requires mode='md'. Interaction analysis uses "
                "reference-ligand chemistry for authoritative PLIP "
                "interaction generation; 'auto' and 'visualization' modes "
                "are not accepted. Empirical testing found that "
                "visualization mode's heavy-atom-only reconstruction can "
                "produce different, chemistry-sensitive PLIP interactions "
                "(a real hydrogen-bond partner reassignment was observed) "
                "for the same pose. Use `build`/`batch` for visualization "
                "or auto-mode structural inspection instead."
            )

        if self.identifier_source not in ("auto", "pubchem"):
            raise InteractionsConfigError(
                "identifier_source must be 'auto' or 'pubchem', got "
                f"'{self.identifier_source}'."
            )

        if not str(self.reference_id).strip():
            raise ValueError(
                "reference_id is required for `screen` and cannot be "
                "blank -- a reference is never auto-selected."
            )

        _validate_score_selection_options(
            score_cutoff=self.score_cutoff,
            top_percent=self.top_percent,
            top_n=self.top_n,
            selection_unit=self.selection_unit,
        )

        validate_requirement_within_policy(self.requirement, self.feature_policy)


# ==========================================================
# Run (docking-execution) Configuration -- DD-047
# ==========================================================


@dataclass(slots=True)
class RunConfig:
    """
    Configuration passed to `RunEngine` (the `run` command) -- the
    ligand-library -> real docking execution -> interaction-analysis
    pipeline (DD-047). Distinct from `InteractionsConfig`: `docking`
    is a real, pre-existing docking-output file/directory there;
    `ligands` here is a not-yet-docked ligand LIBRARY (table/SDF/MOL2/
    SMILES/`.smi`), and a receptor-native docking box is required.

    `score_threshold` is an ABSOLUTE, engine-aware cutoff (DD-024) --
    never `--top-percent`/`--top-n`, which require the full candidate
    population upfront and are structurally incompatible with this
    command's streaming, one-candidate-at-a-time design.
    """

    receptor: Path
    ligands: str
    csv_output: Path
    score_threshold: float
    smiles_column: Optional[str] = None
    id_column: Optional[str] = None
    sheet: Optional[str] = None
    #
    # DD-043 companion-chemistry escape hatch: an SDF/MOL2 file
    # supplying trusted chemistry for `ligands`, when it resolves to a
    # single, unannotated ligand PDBQT. Ignored for every other
    # `--ligands` input shape.
    #
    ligand_reference: Optional[Path] = None
    box_center: Optional[tuple[float, float, float]] = None
    box_size: tuple[float, float, float] = (20.0, 20.0, 20.0)
    #
    # Reference-ligand autobox mode (DD-048): mutually exclusive with
    # an explicit `box_center` -- computes center/size directly from a
    # real reference ligand's own 3D coordinates instead. `box_size`
    # is ignored when this is set (a real autobox always derives its
    # own size). `None` (default): no autobox from a reference ligand; some
    # box mode is still required (DD-464).
    #
    autobox_ligand: Optional[Path] = None
    #
    # Receptor-embedded autobox mode (DD-054D): mutually exclusive with
    # both `box_center` and `autobox_ligand` -- automatically identifies
    # the receptor's OWN co-crystallized ligand instead of requiring a
    # separate reference file. `autobox_receptor_ligand` (a
    # "CHAIN:RESNAME:RESNUM" token, e.g. "A:E20:604" -- deliberately its
    # own format, NOT the flexible_docking/eligibility/key_contacts
    # `CHAIN:RESNAMENUM` grammar; see receptor_ligand_extraction.py's
    # module docstring for the real ambiguity that grammar has for
    # ligand HETIDs specifically) disambiguates when more than one
    # candidate is found. `False`/`None` (defaults): today's behavior
    # completely unchanged.
    #
    autobox_receptor: bool = False
    autobox_receptor_ligand: Optional[str] = None
    #
    # DD-128: derive the box from named binding-site residues of the
    # receptor -- a fourth, mutually exclusive box-definition mode.
    # Chain-qualified tokens ("A:41" or "A:HIS41"); see
    # `reference_box.compute_residue_autobox`.
    #
    autobox_residues: Optional[tuple] = None
    box_padding: float = 4.0
    engine: str = "vina"
    gnina_score: str = "cnnscore"
    n_conformers: int = 15
    embedding_seed: int = 42
    optimize_existing_3d: bool = False
    allow_salts: bool = False
    # DD-500: how 2-D/SMILES inputs with unspecified stereocentres or E/Z
    # double bonds are handled before 3-D embedding ('warn' = DD-480 default;
    # 'refuse' = opt-in strict refusal).
    undefined_stereo: str = "warn"
    include_hetatm: bool = False
    validate: bool = True
    keep_complexes: Optional[Path] = None
    keep_prepared_inputs: Optional[Path] = None
    # DD-297: the 3-D SDF of every docked compound (`ligands/`). `None` is off.
    keep_ligand_structures: Optional[Path] = None
    keep_raw_docking_output: Optional[Path] = None
    # DD-270: 'flat' (<root>/<index>_<id>/) or 'sharded' (DD-058F2's
    # <root>/<NNNN>/<index>_<id>/). Execution shape, like keep_*: not part
    # of the resume fingerprint -- a resume adopts the layout on disk.
    retention_layout: str = "flat"
    overwrite: bool = False
    # #179: replace a manifest owned by a different run (explicit opt-in).
    overwrite_manifest: bool = False
    quiet: bool = False
    # Opt-in strict exit status (review of 2026-11-12, F4): exit 1 when any compound failed or none
    # passed. Command-line only, deliberately not a YAML key. Default False keeps DD-372's exit codes.
    strict: bool = False
    #
    # Engine-specific DockingRunner constructor overrides (binary
    # paths, ga_run/ga_num_evals for AutoDock4, n_runs for rDock,
    # exhaustiveness/num_modes for the AutoDock-family engines) --
    # passed through verbatim to `get_docking_runner`, never
    # interpreted here, since each runner validates its own.
    #
    runner_kwargs: dict = field(default_factory=dict)
    #
    # DD-054B: the already-validated, chain-qualified canonical residue
    # list from WorkflowConfig.flexible_docking_residues ('A:ARG132' --
    # DD-054A/DD-050 §5), plumbed through unchanged for
    # `DockingRunner.prepare_receptor` to consume. Empty (default):
    # today's rigid-only behavior, completely unchanged. Never
    # re-validated here -- WorkflowConfig already did that.
    #
    flexible_residues: tuple[str, ...] = ()
    #
    # DD-055/DD-055A: the already-validated descriptor-threshold mapping
    # from WorkflowConfig.property_filter_thresholds (descriptor name ->
    # (min, max), either optional), plumbed through unchanged for
    # RunEngine's pre-docking whole-library filtering pass. Empty
    # (default): today's unfiltered behavior, completely unchanged.
    # Never re-validated here -- WorkflowConfig already did that.
    #
    property_filter: dict = field(default_factory=dict)
    #
    # DD-056/DD-056A/DD-056B/DD-056C: the already-validated
    # admet_prediction master switch and endpoint-threshold mapping from
    # WorkflowConfig.admet_prediction_enabled/admet_endpoint_thresholds
    # (internal endpoint key, e.g. "bbb"/"hia"/"herg", -> an already-
    # validated (probability_min, probability_max) pair, either of
    # which may be None -- DD-056C generalized this from DD-056B's
    # original min-only float), plumbed through unchanged for
    # RunEngine's pre-docking whole-library filtering pass -- same "set
    # directly on the already-constructed run_config" pattern DD-055A
    # established for `property_filter` above. `admet_prediction_enabled`
    # is kept SEPARATE from the emptiness of `admet_endpoint_thresholds`
    # (unlike property_filter, which has no such separate flag):
    # RunEngine must fail fast on a missing `admet-ai` install whenever
    # `admet_prediction.enabled: true` in YAML, even if every individual
    # endpoint under it happens to be turned off -- never silently
    # skipped just because there is nothing to filter yet. Both default
    # to today's unfiltered/disabled behavior, completely unchanged.
    # Never re-validated here -- WorkflowConfig already did that.
    #
    admet_prediction_enabled: bool = False
    admet_endpoint_thresholds: dict = field(default_factory=dict)
    #
    # DD-163: already-validated structural-alert catalog names (subset
    # of "pains"/"brenk"/"nih"/"zinc") from
    # WorkflowConfig.structural_alert_catalogs, plumbed through
    # unchanged for RunEngine's pre-docking whole-library filtering
    # pass. Empty tuple (default): no catalog check at all, completely
    # unchanged behavior. Never re-validated here -- WorkflowConfig
    # already did that.
    #
    structural_alert_catalogs: tuple = ()
    #
    # DD-058D: the first key under DD-052's reserved `execution:`
    # namespace. 1 (default) = today's fully sequential behavior,
    # completely unchanged -- parallel execution is explicit opt-in,
    # matching DD-058B's `timeout` precedent for new engine-agnostic
    # execution knobs.
    #
    workers: int = 1
    #
    # DD-058E: the second key under DD-052's reserved `execution:`
    # namespace, explicitly anticipated back when that namespace was
    # frozen ("resume/checkpoint"). DD-133 replaced the original boolean
    # with a three-valued policy: 'auto' (default) resumes a resumable
    # checkpoint and starts fresh when nothing has been written yet,
    # 'always' requires a resumable checkpoint, 'never' ignores
    # checkpoints entirely. 'auto' reproduces what the old `True` did --
    # the old boolean already degraded to a fresh run when no prior
    # output existed, so it was `auto` all along.
    #
    # The old hard conflict with `overwrite` is NOT enforced here any
    # more. It cannot be: with 'auto' as the default, every plain
    # `--overwrite` invocation would fail. Reconciling the two is
    # `validation.resolve_resume_decision`'s job, and it is the only
    # place that decides -- see DD-133.
    #
    resume: str = "auto"
    #
    # Dock-only mode: stop the per-candidate pipeline immediately after
    # docking (raw pose written, absolute score gate applied) -- skip
    # reconstruction, PLIP interaction analysis, and ranking entirely.
    # The raw docking output IS the deliverable, so `keep_raw_docking_output`
    # is required. Purpose-built for a staged workflow where a later
    # `batch`/`interactions` step consumes the preserved poses -- lets
    # "docking" be a genuinely separate stage from "analysis". False
    # (default): today's fused dock->reconstruct->PLIP->rank behavior,
    # completely unchanged.
    #
    dock_only: bool = False
    #
    # DD-126: how many ligands share one engine ligand-preparation
    # process launch. `None` (default) = automatic, currently
    # `min(32, remaining)`. Deliberately NOT a YAML key and not part of
    # DD-052's `execution:` namespace: batching is an internal
    # scheduling optimization whose outputs are byte-identical at every
    # value, so users are not asked to reason about it. The knob exists
    # only for benchmarking, bisecting a suspected regression, and
    # reproducing a historical run -- `1` is compatibility mode,
    # reproducing exact pre-DD-126 per-ligand behaviour.
    #
    prepare_batch_size: Optional[int] = None
    #
    # DD-134: how many of a compound's docked poses are reconstructed
    # and analyzed (`interactions.poses_per_compound`). 1 (default) is
    # pre-DD-134 behaviour exactly -- the representative pose alone.
    # Larger values add POSE-LEVEL output only (interaction records,
    # retained complexes); the compound remains the unit of processing,
    # so summaries, ranking rows and resume state are unaffected.
    #
    poses_per_compound: int = 1
    #
    # DD-135: structured run provenance, on the same bool-or-path public
    # shape DD-131 established for the retention options. `True` (the
    # default) means "write one, you choose where" and resolves to a
    # `run_manifest.json` sibling of `csv_output` -- exactly where
    # DD-062B already put it for workflow runs. An explicit path is
    # honoured; `False`/`None` suppresses it.
    #
    # Normalized to `Optional[Path]` in __post_init__, so every consumer
    # downstream sees one internal representation. The normalization sits
    # HERE rather than in the YAML parser (where DD-131 put
    # `_resolve_retention`) precisely because this entry's objective is
    # invocation-independence: a rule living in the parser cannot serve a
    # path that never parses YAML.
    #
    run_manifest: Any = True

    def __post_init__(self) -> None:
        self.receptor = Path(self.receptor)
        self.csv_output = Path(self.csv_output)
        self.engine = _validate_execution_engine(self.engine)
        self.gnina_score = _validate_gnina_score(self.gnina_score)

        # DD-132: rule owned by validation.require_positive_int; the YAML
        # parser delegates to the same function under its own label.
        require_positive_int("workers", self.workers, allow_none=False)

        # DD-134: same shared rule, same delegation -- the YAML parser
        # checks the identical constraint under its own label.
        require_positive_int(
            "poses_per_compound", self.poses_per_compound, allow_none=False,
        )

        if self.prepare_batch_size is not None and self.prepare_batch_size < 1:
            raise ValueError(
                "prepare_batch_size must be a positive integer (1 = one ligand per "
                f"preparation call, i.e. compatibility mode), got {self.prepare_batch_size!r}."
            )

        if self.retention_layout not in ("flat", "sharded"):
            raise ValueError(
                "retention_layout must be 'flat' or 'sharded', "
                f"got {self.retention_layout!r}."
            )

        from .ligand_preparer import validate_undefined_stereo_policy
        self.undefined_stereo = validate_undefined_stereo_policy(self.undefined_stereo)

        if self.dock_only and self.keep_raw_docking_output is None:
            raise ValueError(
                "dock_only requires keep_raw_docking_output -- the preserved "
                "raw docking poses ARE the deliverable of a dock-only run "
                "(reconstruction/PLIP/ranking are skipped), so there must be "
                "somewhere to write them."
            )

        # DD-133: rule owned by validation.require_resume_mode; the YAML
        # parser and the CLI delegate to the same function under their own
        # labels. Whether the chosen mode can be reconciled with
        # `overwrite` and with what is actually on disk is decided once,
        # at run time, by validation.resolve_resume_decision -- never here
        # and never again downstream.
        self.resume = require_resume_mode("resume", self.resume)

        #
        # DD-135: the ONE conversion site for this key -- bool at the
        # public boundary, `Optional[Path]` internally. No consumer may
        # re-derive the location; duplicating it is the
        # second-source-of-truth hazard DD-132 exists to remove.
        #
        if self.run_manifest is False or self.run_manifest is None:
            self.run_manifest = None
        elif self.run_manifest is True:
            self.run_manifest = self.csv_output.parent / "run_manifest.json"
        else:
            self.run_manifest = Path(self.run_manifest)

        if self.keep_complexes is not None:
            self.keep_complexes = Path(self.keep_complexes)
        if self.keep_prepared_inputs is not None:
            self.keep_prepared_inputs = Path(self.keep_prepared_inputs)
        if self.keep_ligand_structures is not None:
            self.keep_ligand_structures = Path(self.keep_ligand_structures)
        if self.keep_raw_docking_output is not None:
            self.keep_raw_docking_output = Path(self.keep_raw_docking_output)
        if self.ligand_reference is not None:
            self.ligand_reference = Path(self.ligand_reference)

        if self.box_center is not None and len(self.box_center) != 3:
            raise ValueError(f"box_center must be a 3-tuple, got {self.box_center!r}.")
        if len(self.box_size) != 3:
            raise ValueError(f"box_size must be a 3-tuple, got {self.box_size!r}.")

        if self.autobox_ligand is not None:
            self.autobox_ligand = Path(self.autobox_ligand)
        if self.autobox_residues is not None:
            self.autobox_residues = tuple(self.autobox_residues)
            if not self.autobox_residues:
                raise ValueError(
                    "autobox_residues was given but is empty -- name at least "
                    "one chain-qualified binding-site residue (e.g. 'A:41')."
                )
        #
        # DD-132: "at most one box definition" is owned by
        # validation.validate_exclusive_box_modes, shared with the YAML
        # parser. Adding a fifth mode is one edit to BOX_MODE_NAMES, not
        # a hunt through two modules -- which is how DD-128 came to edit
        # both and leave audit finding I4 behind.
        #
        chosen_box_mode = validate_exclusive_box_modes(
            {
                "center": self.box_center is not None,
                "autobox_ligand": self.autobox_ligand is not None,
                "autobox_receptor": bool(self.autobox_receptor),
                "autobox_residues": bool(self.autobox_residues),
            },
            aliases={"center": "box_center"},
        )
        #
        # DD-464 (#502): no box mode is a refusal, never a receptor-centroid
        # box. On eight corpus receptors that box enclosed 367-438 receptor
        # atoms (so DD-256's overlap refusal could not fire) and held the
        # whole crystal ligand in one. `box_size` alone is not a mode: it
        # sizes an explicit box and needs a center.
        if chosen_box_mode is None:
            raise ValueError(
                "No docking box was given. Define the binding site with exactly "
                "one of: a center (docking.box.center / --box-center, with "
                "docking.box.size / --box-size to size it), autobox_ligand "
                "(--autobox-ligand), autobox_receptor (--autobox-receptor) or "
                "autobox_residues (--autobox-residues). A size alone does not "
                "define a box: add a center. Dock2MD does not fall back to a box "
                "at the receptor centroid (DD-464)."
            )
        if not self.autobox_receptor and self.autobox_receptor_ligand is not None:
            raise ValueError(
                "autobox_receptor_ligand requires autobox_receptor to be True."
            )

        if self.n_conformers <= 0:
            raise ValueError(f"n_conformers must be positive, got {self.n_conformers}.")


# ==========================================================
# Filesystem Helpers
# ==========================================================


def is_file(
    path: Path | str,
) -> bool:
    """
    Return True if path points to a file.
    """

    return Path(path).is_file()


def is_directory(
    path: Path | str,
) -> bool:
    """
    Return True if path points to a directory.
    """

    return Path(path).is_dir()


# ==========================================================
# Automatic Project Discovery
# ==========================================================


class AutoDiscovery:
    """
    Automatically discover common Dock2MD project layouts.
    """

    RECEPTOR_EXTENSIONS = {
        ".pdb",
        ".pdbqt",
    }

    COMMON_RECEPTOR_NAMES = (
        "receptor.pdb",
        "protein.pdb",
        "target.pdb",
    )

    COMMON_LIGAND_DIRS = (
        "ligands",
        "ligand",
        "sdf",
        "mol2",
        "input",
        "input/ligands",
    )

    COMMON_DOCKING_DIRS = (
        "poses",
        "pose",
        "docking",
        "dockings",
        "vina",
        "outputs",
    )

    @classmethod
    def find_receptor(
        cls,
        root: Path,
    ) -> Optional[Path]:
        """
        Discover a receptor structure.
        """

        root = Path(root)

        for name in cls.COMMON_RECEPTOR_NAMES:
            candidate = root / name

            if candidate.is_file():
                return candidate

        candidates = sorted(
            file
            for file in root.iterdir()
            if file.is_file()
            and file.suffix.lower()
            in cls.RECEPTOR_EXTENSIONS
        )

        if len(candidates) == 1:
            return candidates[0]

        return None

    @classmethod
    def find_ligand_directory(
        cls,
        root: Path,
    ) -> Optional[Path]:
        """
        Discover a ligand directory.
        """

        root = Path(root)

        for name in cls.COMMON_LIGAND_DIRS:
            directory = root / name

            if directory.is_dir():
                return directory

        return None

    @classmethod
    def find_docking_directory(
        cls,
        root: Path,
    ) -> Optional[Path]:
        """
        Discover a docking directory.
        """

        root = Path(root)

        for name in cls.COMMON_DOCKING_DIRS:
            directory = root / name

            if directory.is_dir():
                return directory

        return None