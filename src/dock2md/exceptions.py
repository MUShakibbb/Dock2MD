"""
exceptions.py

Custom exception hierarchy for Dock2MD.

Responsibilities
----------------
* Provide consistent project-level exceptions
* Preserve actionable error messages
* Support parser, chemistry, validation, writer,
  and dependency failures

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations


# ==========================================================
# Base Exception
# ==========================================================


class Dock2MDError(Exception):
    """
    Base class for all Dock2MD exceptions.

    `expected`/`found` (DD-069) are optional, structured additions to
    the plain `message`/`fix_suggestion` shape every prior Dock2MD
    error already used -- e.g. "a file this command needs" (expected)
    vs. "what was actually there" (found), rendered as their own
    labeled lines rather than folded into free-text `message` prose
    (the pattern several existing call sites already approximated ad
    hoc, inline, before this was a reusable field -- see
    `interaction_dataset.py`/`workflow_config.py`/`resume.py`'s own
    "Expected: ...  Found/Received: ..." message text). Both default to
    `None`: every one of the ~50 existing `raise Dock2MDError(...)`/
    subclass call sites across this codebase supplies neither, and
    must keep rendering EXACTLY as before -- this is an additive,
    backward-compatible extension, not a schema change existing raises
    need to be touched for.
    """

    def __init__(
        self,
        message: str,
        fix_suggestion: str | None = None,
        *,
        expected: str | None = None,
        found: str | None = None,
    ):
        self.message = message
        self.fix_suggestion = fix_suggestion
        self.expected = expected
        self.found = found

        if expected is not None or found is not None:
            lines = [message, ""]
            if expected is not None:
                lines.append(f"Expected:\n  {expected}")
            if found is not None:
                lines.append(f"Found:\n  {found}")
            if fix_suggestion:
                lines.append(f"Suggestion:\n  {fix_suggestion}")
            full_message = "\n".join(lines)
        elif fix_suggestion:
            full_message = f"{message}\nSuggested fix: {fix_suggestion}"
        else:
            full_message = message

        super().__init__(full_message)


# ==========================================================
# Dependency Errors
# ==========================================================


class DependencyMissingError(Dock2MDError):
    """
    Required dependency is unavailable.
    """


class ExternalToolError(Dock2MDError):
    """
    External software execution failed.
    """


class RDKitError(ExternalToolError):
    """
    RDKit operation failed.
    """


class OpenBabelError(ExternalToolError):
    """
    OpenBabel operation failed.
    """


class PLIPError(ExternalToolError):
    """
    PLIP operation failed.
    """


class PLIPAtomIdError(PLIPError):
    """
    DD-274: a PLIP atom id could not be mapped, unambiguously, to a serial
    of the file PLIP was given (contract A). Refused rather than recorded
    under a guessed serial.
    """


class PLIPSiteSelectionError(PLIPError):
    """
    DD-276: PLIP ran, but its sites could not be narrowed to exactly the
    ligand under study -- none matched, several did, or (complex-directory
    mode) the file's ligand could not be identified. Never answered by
    scoring every site: that is the leak DD-276 closes.
    """


class PubChemError(ExternalToolError):
    """
    PubChem retrieval or response validation failed.
    """


class CHARMMGUIError(ExternalToolError):
    """
    CHARMM-GUI compatibility failure.
    """


class ChemblError(ExternalToolError):
    """
    ChEMBL retrieval, pagination, or response validation failed --
    DD-161's `chembl_client`/`chembl_curation` raise this for a
    permanent client-side failure (bad target ID, malformed response)
    or a retry budget exhausted against a transient one (429/5xx,
    network error). Never raised for a configuration problem -- see
    `ChemblConfigError` (chembl_config.py) for that.
    """


# ==========================================================
# File and Reader Errors
# ==========================================================


class ReaderError(Dock2MDError):
    """
    Base input reader exception.
    """


class FileMissingError(ReaderError):
    """
    Input file does not exist.
    """


class InteractionsConfigError(Dock2MDError, ValueError):
    """
    An `interactions` setting the command refuses on purpose (for example a
    build mode other than `md`). A typed refusal, and still a `ValueError`
    so callers and tests that catch that keep working (same pattern as
    `BatchConfigError`, DD-337).
    """


class BuildConfigError(Dock2MDError, ValueError):
    """
    A `build`/`run` configuration or input refusal (for example handing a
    multi-compound container engine to single-compound `build`, or invalid
    config values). Subclasses both `Dock2MDError` and `ValueError` so CLI
    emits `DOCK2MD_OUTCOME: typed_error` while callers catching `ValueError`
    keep working (DD-502).
    """


class UnsupportedFileFormatError(ReaderError):
    """
    Unsupported input file format.
    """


class ProteinReadError(ReaderError):
    """
    Failed to read receptor.
    """


class LigandReadError(ReaderError):
    """
    Failed to read ligand.
    """


class DockingReadError(ReaderError):
    """
    Failed to read docking result.
    """


# ==========================================================
# Parsing Errors
# ==========================================================


class ParserError(Dock2MDError):
    """
    Base parsing exception.
    """


class FileParsingError(ParserError):
    """
    Generic structure parsing failure.
    """


class PDBParseError(FileParsingError):
    """
    Invalid PDB structure or record.
    """


class PDBQTParseError(FileParsingError):
    """
    Invalid PDBQT structure or record.
    """


class SDFParseError(FileParsingError):
    """
    Invalid SDF structure.
    """


class MOL2ParseError(FileParsingError):
    """
    Invalid MOL2 structure.
    """


class AmbiguousLigandMatchError(ParserError):
    """
    More than one reference-ligand file normalized to the same
    dataset-native compound identity for one docking file, with no
    exact-stem match to disambiguate -- raised instead of silently
    picking one via an implicit format priority.
    """


class DuplicateCompoundIdentityError(ParserError):
    """
    Two or more distinct docking files normalized to the same
    dataset-native compound identity -- raised instead of silently
    merging, overwriting, or otherwise conflating them.
    """


# ==========================================================
# Atom Mapping Errors
# ==========================================================


class MappingError(Dock2MDError):
    """
    Base atom mapping exception.
    """


class DuplicateAtomNameError(MappingError):
    """
    Duplicate atom names detected.
    """


class MissingAtomError(MappingError):
    """
    Required atom is missing from docking pose.
    """


class MissingHeavyAtomError(MissingAtomError):
    """
    Required heavy atom is missing from docking pose.
    """


class AtomMismatchError(MappingError):
    """
    Atom correspondence could not be established.
    """


# ==========================================================
# Coordinate and Geometry Errors
# ==========================================================


class CoordinateTransferError(Dock2MDError):
    """
    Coordinate transfer failed.
    """


class StereochemicalAmbiguityError(CoordinateTransferError):
    """
    DD-217: Chiral volume of coordinates is near-planar or ambiguous.
    """


class ChiralInversionError(CoordinateTransferError):
    """
    DD-217: Transferred coordinates geometrically invert an authoritative template stereocentre.
    """


class GeometryOptimizationError(Dock2MDError):
    """
    Geometry optimization failed.
    """


# ==========================================================
# Writer Errors
# ==========================================================


class WriterError(Dock2MDError):
    """
    Structure writing failed.
    """


class InvalidPDBFormatError(WriterError):
    """
    Generated PDB violates expected formatting.
    """


class CoordinateFieldOverflowError(WriterError):
    """
    A coordinate too large for its fixed-width column (DD-149).

    Its own class rather than a bare `WriterError` because the caller
    that can act on it is specific: a coordinate this large is almost
    always a unit error or an unintended translation, not a molecule
    that genuinely sits 10,000 A from the origin.
    """


class ChainIDExhaustionError(WriterError):
    """
    Every candidate single-character chain ID (A-Z, a-z, 0-9) is
    already used by the receptor -- raised instead of silently
    reusing/colliding an existing chain ID for the reconstructed
    ligand (DD-061B).
    """


# ==========================================================
# Validation Errors
# ==========================================================


class ValidationError(Dock2MDError):
    """
    Base validation exception.
    """


class AtomCountMismatchError(ValidationError):
    """
    Unexpected atom count.
    """


class AtomOrderMismatchError(ValidationError):
    """
    Atom order changed unexpectedly.
    """


class CoordinateMismatchError(ValidationError):
    """
    Atomic coordinates differ unexpectedly.
    """


class ChemistryMismatchError(ValidationError):
    """
    Ligand chemistry changed unexpectedly.
    """


# ==========================================================
# Fingerprint Dataset Errors
# ==========================================================


class FingerprintDatasetError(Dock2MDError):
    """
    The normalized interaction dataset (interactions.csv +
    interactions.summary.csv) is scientifically ambiguous or
    internally inconsistent -- e.g. conflicting vina_score for the
    same identifier+pose, a summary/interactions mismatch, or an
    unrecognized interaction_type. Never silently repaired.
    """


class ModelDatasetError(Dock2MDError):
    """
    DD-362: a model-ready dataset export cannot be written truthfully --
    an input is missing or malformed, the activity file labels none of
    the dataset's compounds, or the coordinates file does not line up
    with the interactions it should describe.
    """


class EndToEndError(Dock2MDError):
    """
    DD-403/DD-404: a model_dataset.yaml run cannot carry on from docking to
    MD and the model-ready dataset -- the docking outputs on disk came from
    another configuration, a top-ranked compound has no kept complex, or the
    MD folder belongs to an earlier docking or a different top-N.
    """


# ==========================================================
# Docking Score Errors
# ==========================================================


class DockingScoreError(Dock2MDError):
    """
    Docking-score discovery, normalization, or selection failed --
    e.g. a score CSV manifest missing a required column, a malformed
    or non-finite Vina score, a duplicate/conflicting identifier+pose
    record, or a docking_file value that resolves to zero or more
    than one real docking PDBQT file. Never silently repaired or
    guessed.
    """


# ==========================================================
# Ligand-Preparation Errors (LigandPreparer, DD-039-045)
# ==========================================================


class LigandPreparationError(Dock2MDError):
    """
    Ligand-input preparation failed for one candidate -- e.g. an
    unparseable/missing SMILES, an ambiguous or missing table column,
    a duplicate identifier pointing at genuinely different chemistry,
    a salt/disconnected fragment (rejected by default, per DD-045), a
    3D-embedding failure, or a ligand whose chemistry has no MMFF94/UFF
    parameters (per DD-040). Never silently repaired -- see DD-045's
    no-silent-correction policy.

    `salt_rejection` (DD-286) is True only for the DD-045 multi-fragment
    refusal, so a caller can count salts apart from other preparation
    failures. It is a marker rather than a subclass on purpose: run
    manifests record `type(exc).__name__`, and that must not change.

    `no_compound` (DD-405) marks a ligand file that holds no compound, which
    a directory load skips with a warning instead of refusing the folder.

    `undefined_stereo_rejection` (DD-500) is True only when the caller set
    `undefined_stereo='refuse'` and a 2-D/SMILES input left one or more
    stereocentres or E/Z double bonds unspecified. Kept as a marker rather
    than a subclass for the same manifest-stability reason as
    `salt_rejection`.
    """

    salt_rejection: bool = False
    no_compound: bool = False
    undefined_stereo_rejection: bool = False


# ==========================================================
# Docking-Runner (Execution) Errors
# ==========================================================


class DockingRunnerError(Dock2MDError):
    """
    Real docking-engine EXECUTION failed -- receptor/ligand
    engine-native preparation, a mandatory per-engine pre-execution
    validation gate (AutoDock4's grid-map stage, rDock's `rbcavity`
    gate -- see DD-046), or the engine subprocess itself. Distinct from
    every `DockingReadError`/`DockingScoreError` above, which concern
    reading ALREADY-EXISTING docking output -- this exception is only
    for the act of running a docking engine (see DD-021/DD-047).
    """


# ==========================================================
# Parameterization Errors (parameterization_backend, DD-063/DD-064A)
# ==========================================================


class ParameterizationError(Dock2MDError):
    """
    Ligand force-field parameter generation failed -- a
    `ParameterizationBackend` subprocess (e.g. `antechamber`/
    `parmchk2`/`tleap` for GAFF2) exited non-zero, produced no usable
    output, or a required provenance field (DD-063B Invariant 3)
    could not be determined at all, not even a best-effort "unknown"/
    "not reported" fallback value. Distinct from
    `LigandPreparationError`, which covers 3D-embedding/force-field-
    optimization ahead of docking, not MD-directed parameterization.
    """


class ParameterExportError(Dock2MDError):
    """
    Converting a `NativeLigandParameters` object (backend-native
    topology/coordinates) into a `GromacsLigandTopology` failed --
    e.g. a `ParmEd` conversion raised, or the converted topology's
    atom count didn't match the native input's (DD-063B Invariant 5,
    topology-coordinate correspondence, checked at the export
    boundary since this is the first point a GROMACS-shaped artifact
    exists at all).
    """


# ==========================================================
# Preparation Errors (preparation_engine, DD-065)
# ==========================================================


class PreparationError(Dock2MDError):
    """
    System preparation (receptor topology generation, ligand
    coordinate injection, topology merge, solvation, ion neutralization,
    or the final `grompp` validation) failed. Covers real GROMACS
    subprocess failures (`pdb2gmx`/`editconf`/`solvate`/`genion`/
    `grompp` exiting non-zero), a `GromacsLigandTopology` whose ligand
    coordinates could not be reconciled against the already-validated
    docked-pose chemistry (DD-063B Invariant 5, re-enforced here at a
    new boundary distinct from `ParameterExportError`'s), or a
    `force_field_family` with no known receptor-force-field policy
    (`force_field_policy.py`) -- never a silent default substitution.
    """


class UnsupportedResidueError(PreparationError):
    """
    DD-471: the receptor holds residue(s) the GROMACS force field in use has
    no building block for (DNA, an iron-sulfur cluster, a lipid, a glycan, a
    modified residue), so `gmx pdb2gmx` would stop. A refusal at Dock2MD's MD
    scope, raised before `pdb2gmx` runs and naming each residue. A subclass of
    `PreparationError`, so existing handlers still catch it; the class name
    reaches the `DOCK2MD_OUTCOME: typed_error` line (DD-462).
    """


class UnsupportedHeteroatomError(PreparationError):
    """
    DD-475: the structure carries a non-water heteroatom residue (a cofactor, a
    buffer, an additive, a sugar) that Dock2MD would strip from the receptor
    (DD-210) and the MD workflow asked for `heteroatoms.policy: refuse`, so the
    run stops instead of preparing a system that may not represent the holo
    form. A subclass of `PreparationError`; the class name reaches the
    `DOCK2MD_OUTCOME: typed_error` line (DD-462).
    """


class StericClashError(PreparationError):
    """
    DD-498: one or more heavy-atom pairs between the docked/bound ligand and the
    receptor protein lie closer than the non-covalent steric overlap threshold
    (`d < 0.75 * (r_vdW_lig + r_vdW_prot)`), indicating a severe ligand-protein
    atomic overlap/clash under `steric_clash.policy: refuse`. Subclass of
    `PreparationError`; reaches `DOCK2MD_OUTCOME: typed_error` (DD-462).
    """


# ==========================================================
# Execution Policy Errors (execution_policy, DD-066)
# ==========================================================


class ExecutionPolicyError(Dock2MDError):
    """
    A proposed simulation stage failed DD-063C's four-type scientific
    validation taxonomy at a refusal type: Type A (an internally
    inconsistent, coupled pair of declared settings -- e.g. a timestep
    beyond ~2fs paired with h-bonds-only constraints) or Type D (a
    request outside Dock2MD's declared scientific scope -- e.g. a
    membrane-simulation pressure-coupling type). Also raised if a
    constructed `ValidationOutcome` violates DD-063C's structural
    citation-gate rule (a Type C outcome with no citation, or a
    citation on any other type). Distinct from `PreparationError`:
    this covers scientific-executability decisions made entirely in
    Python, before any GROMACS subprocess is ever invoked -- never a
    real tool failure.
    """


# ==========================================================
# Simulation Errors (simulation_engine, DD-067)
# ==========================================================


class SimulationError(Dock2MDError):
    """
    A real `gmx grompp`/`gmx mdrun` subprocess exited non-zero, or a
    stage-progression-gating criterion (DD-063C) was not met -- e.g.
    energy minimization did not reach the required Fmax convergence
    within its step budget. The latter is a real, expected, non-buggy
    outcome (a real simulation) reported as a refusal to progress to
    the next stage, never silently treated as "close enough."
    """


class SimulationInterrupted(SimulationError):
    """
    DD-445: `dock2md` received SIGTERM/SIGINT while an `mdrun` was running, forwarded it, and `mdrun`
    stopped. Not an ordinary stage failure: the checkpoint it wrote is what `--resume` continues from, so
    callers must stop (never fall back to a restart, never go on to the next batch item).
    """


# ==========================================================
# Execution Preference Errors (execution_preferences, DD-085)
# ==========================================================


class ExecutionPreferenceError(Dock2MDError):
    """
    A requested execution preference (`--device`) could not be
    resolved -- e.g. `--device gpu` was requested but the installed
    GROMACS build's own `gmx --version` reports `GPU support:
    disabled`, or that output could not be parsed at all. Raised
    before any engine subprocess is invoked, so a user never sees a
    raw GROMACS failure for a preference Dock2MD could have refused
    cleanly. Distinct from `SimulationError`: this is a preference-
    resolution refusal, never a running simulation's own failure.
    """


# ==========================================================
# Analysis Errors (analysis_engine, DD-068)
# ==========================================================


class AnalysisError(Dock2MDError):
    """
    Trajectory analysis could not proceed or a real subprocess (`gmx
    make_ndx`/`gmx trjconv`/`gmx sasa`) exited non-zero -- covers a
    missing production-stage trajectory (the `SimulationRun` never
    reached "completed" for the "production" stage, or
    `trajectory_interval_ps` was never configured so no `.xtc` exists),
    an MDAnalysis `Universe` that could not be constructed from the
    prepared system's own real output files, or a requested analysis
    capability with no registered analyzer. Distinct from
    `SimulationError`: this covers the read-only, post-hoc analysis
    stage, never a simulation-progression failure.
    """


# ==========================================================
# Report Errors (report, DD-084B/DD-084D)
# ==========================================================


class ReportError(Dock2MDError):
    """
    `build_report()` could not compose a `Report` -- e.g. `RunManifest.
    md_stage` is `None` (nothing to report on: no MD run backs this
    manifest) -- or `Report.from_dict()` could not reconstruct a
    previously-serialized `Report` (malformed payload, or a value that
    does not match its own declared type).
    """


# ==========================================================
# MD Resume Errors (md_resume, md_workflow_config, DD-069)
# ==========================================================


class MDResumeError(Dock2MDError):
    """
    `dock2md md run --resume` refused: either the current invocation's
    MD config (protocol/force-field/receptor/ligand identity) does not
    match the interrupted run's own recorded `MDRunProvenance` snapshot
    (mirrors `resume.RunProvenance.check_compatible`'s exact refusal
    discipline for docking), or the ledger's own recorded stage-
    completion state could not be reconciled into a real
    `simulation_engine.ResumePoint`. Never a silent "best effort"
    resume across a changed config.
    """


class MDExtendError(Dock2MDError):
    """
    `dock2md md extend` refused (DD-512): invalid duration syntax or
    target length, incomplete initial production run, missing or
    unusable continuation checkpoint/topology files, an unfinished
    prior extension leg requiring `--resume`, or a failed continuation
    subprocess. Never silently falls back to restarting from scratch.
    """


# ==========================================================
# ADMET Prediction Errors (admet_prediction, DD-056/DD-056A/DD-056B)
# ==========================================================


class ADMETPredictionError(Dock2MDError):
    """
    ADMET property prediction failed for the whole-library batched
    inference call -- distinct from `DependencyMissingError`, which
    covers the optional `admet-ai` package being uninstalled entirely
    (a configuration problem, checked before this could ever be
    raised). Never raised for an individual unparseable compound --
    that candidate is simply excluded from the batch and passes
    through unfiltered, identical precedent to `apply_property_filter`
    (DD-055A) never rejecting a compound its own cheap pre-parse
    couldn't even sanitize.
    """


# ==========================================================
# Screen Orchestration Errors
# ==========================================================


class ScreenError(Dock2MDError):
    """
    The `screen` orchestration workflow failed at a specific stage
    (preflight, interactions, or fingerprint). Never raised for a
    scientific finding -- e.g. a per-compound reconstruction/PLIP
    failure is normal, already-recorded batch behavior, not a screen
    failure; this is only for something that prevented the workflow
    itself from completing.
    """


# ==========================================================
# Project Initialization Errors (`dock2md init`, DD-052A)
# ==========================================================


class ProjectInitializationError(Dock2MDError):
    """
    `dock2md init` project scaffolding failed -- an existing project
    file would be overwritten without `--overwrite`, a shipped
    template/README package resource is missing from this install, or
    the target directory could not be written to (including a
    permission failure). Never raised for a scientific finding --
    this command performs no docking, reconstruction, or analysis.
    """


# ==========================================================
# Packaging Errors (real Dock2MD-shipped resources, DD-073)
# ==========================================================


class PackagingError(Dock2MDError):
    """
    A package resource Dock2MD ships with itself -- an `.mdp` template,
    a workflow YAML template, or similar internal data -- could not be
    found or read via `importlib.resources` at runtime. Always signals
    an incomplete, corrupted, or non-standard Dock2MD installation
    (e.g. `templates/`/`resources/` excluded from a build), never a
    user-input or scientific error -- distinct from
    `ProjectInitializationError`, which is `dock2md init`-specific.
    """


# ==========================================================
# Dispatch Errors (remote/local execution backends, DD-143)
# ==========================================================
#
# Every error below concerns WHERE and HOW a Dock2MD invocation ran --
# never what it computed. A docking/reconstruction/PLIP failure raised
# by `RunEngine` keeps its own existing exception type and propagates
# unchanged through an attached local dispatch (DD-143's own explicit
# backward-compatibility invariant); it never becomes a
# `JobFailedError`. `JobFailedError` exists only for the one case a
# live Python exception genuinely cannot survive: a run that executed
# in a different process, on a different machine, or under a
# scheduler, where an exit code plus a log tail is the most any
# backend can truthfully report.
#


class DispatchError(Dock2MDError):
    """
    Base class for every execution-dispatch failure (DD-143) --
    profile parsing, backend selection, transport, submission,
    monitoring, or retrieval. Deliberately a `Dock2MDError` subclass so
    the CLI's existing top-level handling covers it with no change.
    """


class ExecutionProfileError(DispatchError):
    """
    An execution profile (`--execution profile.yaml`) could not be
    read, parsed, or validated -- an unknown key, an unsupported
    `meta.schema_version`, a `resources:` block with no scheduler to
    consume it, or a `connection:` block missing for a backend that
    requires one. Purely an execution-environment error: the profile
    schema contains no scientific parameter of any kind, so this can
    never report a workflow/chemistry problem.
    """


class BackendUnavailableError(DispatchError):
    """
    The named execution backend does not exist, or exists but cannot
    run in this environment -- e.g. `backend: ssh` with no `ssh`
    binary on `PATH`, or a scheduler named in the profile whose
    submission command is absent on the remote host. Raised by
    `preflight()`, before anything is created, uploaded, or submitted.
    """


class RemoteConnectionError(DispatchError):
    """
    A remote host could not be reached, authenticated to, or kept
    open -- connection refused/timed out, host-key rejection, or an
    authentication failure. Distinct from `TransferError` (the
    connection worked and the copy itself failed) and from
    `SubmissionError` (the connection and copy worked and the
    scheduler refused the job).
    """


class TransferError(DispatchError):
    """
    A file-transfer operation failed or completed only partially --
    upload of the staged project directory, or retrieval of results.
    Carries the transfer method (`rsync`/`scp`) and the tool's own
    exit code, because those are the only two facts that reliably
    distinguish a recoverable interruption from a real permission or
    path error.
    """


class SubmissionError(DispatchError):
    """
    A job could not be started on the target: a scheduler rejected the
    submission (bad partition/account/walltime, quota exceeded), or a
    direct launch failed before the command ever began. The remote
    workspace exists and is populated when this is raised -- nothing
    is cleaned up automatically, so the failed submission can be
    inspected.
    """


class JobFailedError(DispatchError):
    """
    A dispatched job reached a terminal non-success state. Raised ONLY
    for a run that crossed a process boundary (a detached local run, a
    remote run, a scheduled job), where the originating Python
    exception cannot be recovered -- `exit_code` and the tail of the
    job log are the truthful maximum a backend can report. An attached
    local dispatch never raises this: its `RunEngine` exception
    propagates unchanged.
    """


class JobTimeoutError(DispatchError):
    """
    A dispatched job did not reach a terminal state within the
    monitoring window, or was killed by a scheduler walltime limit.
    Never implies the job's outputs are absent: results produced
    before the limit are still retrieved (DD-143's download-on-failure
    default), because a long simulation killed at its walltime is
    precisely the case where partial output matters most.
    """


class WorkspaceError(DispatchError):
    """
    A dispatch workspace could not be created, reused, or removed --
    the remote working directory is unwritable, a per-dispatch
    subdirectory already exists with foreign content, or cleanup
    failed. Kept separate from `TransferError` so "the destination is
    unusable" is never reported as "the copy failed".
    """
