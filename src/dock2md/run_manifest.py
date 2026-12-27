"""
run_manifest.py

Structured, auditable run-level provenance -- the manual funnel
reconciliation a real ~1,735-compound benchmark needed (discovered ->
matched/eligible -> selected -> reconstructed -> PLIP -> fingerprinted)
made automatic, opt-in, and machine-readable, instead of a one-off
report.

Every field is either copied directly from a count an engine already
computed, or a monotonic wall-clock duration this run itself measured
via `StageTimer` -- never invented, never estimated (see
`StageTimer`'s own docstring).

Count-unit discipline
----------------------
A scientific/auditable funnel must never compare counts from
different population units under one generic name. Every funnel field
below is named with an explicit unit suffix:

* `*_compound_count`: distinct compound IDENTITIES (one docking file /
  one candidate entity), regardless of how many poses it has.
* `*_pose_count`: individual (identifier, pose) records -- a single
  compound with 9 scored poses contributes 1 to a compound count and
  up to 9 to the corresponding pose count.

`fingerprint_count` is not renamed with a unit suffix: a fingerprint is
already, by construction, exactly one (identifier, pose) row -- it has
no separate "compound" vs. "pose" reading to disambiguate.

Opt-in by design for `interactions`/`screen`/`fingerprint` (a
`--run-manifest PATH` flag): writing an unconditional new output file
by default would silently change those commands' existing expected
output set.

DD-062B: `run`'s own manifest (invoked via its master-workflow YAML
path) is the one deliberate exception -- always written, together with
two new sibling artifacts (`PROVENANCE.md`, `CITATION.txt`; see
`publication_provenance.py`), per the project owner's explicit
decision that publication/reproducibility provenance should require no
flag for the one command that already runs an entire docking
pipeline end to end. This does not change `interactions`/`screen`/
`fingerprint`'s own opt-in behavior at all.
"""

from __future__ import annotations

import json
import os
import platform
import shlex
import subprocess
import sys
import time
from . import __version__
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Optional

# Bumped only when an existing consumer-visible artifact's shape
# changes incompatibly (a column removed/renamed/re-typed) -- adding a
# new optional field or a new output file is not, by itself, a version
# bump. Written into every run manifest so a later Dock2MD version (or
# a downstream tool) can tell which contract produced a given run's
# artifacts.
DOCK2MD_OUTPUT_SCHEMA_VERSION = 1


# ==========================================================
# Stage timing
# ==========================================================


class StageTimer:
    """
    Minimal monotonic stage-timing accumulator: `time.perf_counter()`
    deltas around an existing code block, nothing more. Never invents
    a timing for a stage that wasn't actually wrapped -- `stages`
    simply omits any name never passed to `time_stage`/`record`.

    Repeated calls for the same stage name accumulate (e.g. per-
    compound reconstruction time summed across an entire batch),
    rather than overwriting -- the natural shape for a stage that runs
    once per candidate inside a loop.
    """

    def __init__(self) -> None:
        self._totals: dict[str, float] = {}

    def time_stage(self, name: str) -> "_StageTimingContext":
        return _StageTimingContext(self, name)

    def record(self, name: str, seconds: float) -> None:
        self._totals[name] = self._totals.get(name, 0.0) + seconds

    @property
    def stages(self) -> dict[str, float]:
        return dict(self._totals)


class _StageTimingContext:
    def __init__(self, timer: StageTimer, name: str) -> None:
        self._timer = timer
        self._name = name
        self._start: Optional[float] = None

    def __enter__(self) -> "_StageTimingContext":
        self._start = time.perf_counter()
        return self

    def __exit__(self, *exc_info) -> None:
        self._timer.record(self._name, time.perf_counter() - self._start)


# ==========================================================
# Funnel counts (identity-level lifecycle, one workflow's worth)
# ==========================================================


@dataclass
class FunnelCounts:
    """
    The ONE, single-source-of-truth identity-level lifecycle funnel
    for a run: DISCOVER -> MATCH/ELIGIBILITY -> SELECT -> PROCESS
    (reconstruction) -> ANALYZE (PLIP) -> fingerprinting.

    Every `*_compound_count` field counts distinct compound identities;
    every `*_pose_count` field counts individual (identifier, pose)
    records. The two are never conflated under one generic name, and a
    `screen` run's combined manifest populates this exactly once (see
    `combine_screen_manifest`) -- never by summing two engines'
    independent observations of the same entities.
    """

    discovered_compound_count: Optional[int] = None
    discovered_pose_count: Optional[int] = None
    #
    # DD-055A: compounds rejected by the pre-docking descriptor filter,
    # BEFORE ligand preparation/docking ever runs -- distinct from
    # `rejected_compound_count` (the post-docking DD-024 score gate).
    # `None` when property_filter is absent/disabled, matching every
    # other optional-stage count's "no null in the written JSON" policy.
    #
    property_filter_rejected_compound_count: Optional[int] = None
    #
    # DD-056B (BBB only originally, now 11 endpoints as of DD-056E):
    # compounds rejected by the pre-docking ADMET prediction pass,
    # AFTER property_filter and BEFORE ligand preparation/docking ever
    # runs -- same "None when absent/disabled" convention as
    # `property_filter_rejected_compound_count` immediately above. This
    # single field counts rejections across ALL configured admet_prediction
    # endpoints combined, not per-endpoint (matching failure_stage's own
    # single "admet_prediction" value regardless of which endpoint(s)
    # actually rejected a given compound).
    #
    admet_prediction_rejected_compound_count: Optional[int] = None
    #
    # DD-163: compounds rejected by the pre-docking structural-alert
    # (PAINS/BRENK/NIH/ZINC) pass, AFTER admet_prediction and BEFORE
    # ligand preparation/docking -- same "None when absent/disabled"
    # convention as the two counts immediately above.
    #
    structural_alert_rejected_compound_count: Optional[int] = None
    eligible_compound_count: Optional[int] = None
    eligible_pose_count: Optional[int] = None
    ineligible_compound_count: Optional[int] = None
    ineligible_pose_count: Optional[int] = None
    selected_compound_count: Optional[int] = None
    selected_pose_count: Optional[int] = None
    rejected_compound_count: Optional[int] = None
    rejected_pose_count: Optional[int] = None
    reconstruction_success_count: Optional[int] = None
    reconstruction_failure_count: Optional[int] = None
    plip_success_count: Optional[int] = None
    plip_failure_count: Optional[int] = None
    fingerprint_count: Optional[int] = None


# ==========================================================
# Per-stage detail (never funnel/lifecycle counts -- those live only
# in FunnelCounts, so a screen run can never double-count them)
# ==========================================================


@dataclass
class InteractionsStageDetail:
    docking_engine: Optional[str] = None
    score_source: Optional[str] = None
    selection_policy: Optional[str] = None
    chemistry_basis_distribution: Optional[dict] = None
    failure_reason_counts: Optional[dict] = None
    #
    # DD-096: real, discovered (never hardcoded) GOLD run-level scoring
    # provenance -- `None`/absent for every non-GOLD run and, until at
    # least one real GOLD score record was scanned, for a GOLD run too
    # (a run with zero successfully-scanned poses has nothing to
    # report here). `scoring_function` is the short discovered name
    # (e.g. "PLP"); `scoring_function_property` is the exact SD tag
    # that produced it (e.g. "Gold.PLP.Fitness") -- mirrors
    # `DockingScoreRecord.score`/`.score_property`'s own short-name-
    # vs-full-tag distinction. `engine_version` comes from the run's
    # own `Gold.Version` SD tag, never an external binary probe (GOLD
    # is never invoked by Dock2MD -- see gold_parser.py).
    #
    gold_scoring_function: Optional[str] = None
    gold_scoring_function_property: Optional[str] = None
    gold_engine_version: Optional[str] = None
    stage_timings_seconds: Optional[dict] = None


@dataclass
class FingerprintStageDetail:
    feature_policy_id: Optional[str] = None
    feature_policy: Optional[str] = None
    requirement_policy_id: Optional[str] = None
    requirement_policy: Optional[str] = None
    feature_space_mode: Optional[str] = None
    observed_feature_count: Optional[int] = None
    schema_feature_count: Optional[int] = None
    feature_schema_id: Optional[str] = None
    observed_outside_schema_count: Optional[int] = None
    empty_fingerprint_count: Optional[int] = None
    pairwise_exported: Optional[bool] = None
    pairwise_entity_count: Optional[int] = None
    stage_timings_seconds: Optional[dict] = None


@dataclass
class RunStageDetail:
    """
    Stage-specific provenance for the `dock2md run` master-workflow path
    (DD-050 §2). Reuses the same stage-detail pattern as
    `InteractionsStageDetail`/`FingerprintStageDetail` -- effective
    configuration and derivation choices that are NOT funnel/lifecycle
    counts, so a combined manifest can never double-count them.

    The execution-vs-ranking distinction DD-050 §8 requires is explicit
    here: `execution_primary_score` (the native per-pose `DockingScore`
    name, governing execution-time pose numbering -- for GNINA the
    `--gnina-score` choice, DD-293: recorded for every engine) is a
    SEPARATE field from
    `representative_pose_primary_metric` (the ranking layer's own primary,
    which selects each compound's final representative pose) -- so a
    reader can always tell which pose "the compound's score" refers to.
    """

    engine: Optional[str] = None
    #
    # DD-062B: best-effort version string for the actual engine BINARY
    # this run resolved and executed (`DockingRunner.get_version_info`)
    # -- distinct from `engine` (the engine NAME) and from Dock2MD's own
    # `dock2md_version`. `None` if the probe failed for any reason
    # (never blocks manifest writing -- see `probe_binary_version`).
    #
    engine_version: Optional[str] = None
    # Effective, merged scalar execution configuration (CLI > YAML >
    # native > defaults, DD-050 precedence) actually used for this run.
    effective_configuration: Optional[dict] = None
    execution_parameters: Optional[dict] = None
    # Resolved docking box + its structured provenance (DD-048).
    box_center: Optional[list] = None
    box_size: Optional[list] = None
    box_provenance: Optional[dict] = None
    receptor_site_mapper: Optional[str] = None
    # #504: the alternate-location code Meeko was given, whether the user
    # or Dock2MD chose it, and the occupancies of the competing conformers.
    # Absent for a `.pdbqt` receptor, the flexible-residue path and
    # receptors without altlocs, so absence does not prove "no altlocs".
    receptor_preparation: Optional[dict] = None
    # Ranking layer (DD-049).
    ranking_strategy: Optional[str] = None
    ranking_metrics: Optional[list] = None  # [{"name": ..., "direction": ...}, ...]
    ranking_weights: Optional[list] = None  # EFFECTIVE (post-DD-178-renormalization) weights
    # DD-183 item 4: weights EXACTLY as written in the YAML, present only
    # when they differ from `ranking_weights` above (i.e. renormalization
    # actually did something) -- `None` otherwise, so an unchanged run's
    # manifest doesn't grow a redundant duplicate field.
    ranking_weights_written: Optional[list] = None
    representative_pose_primary_metric: Optional[str] = None
    # DD-293: engine-neutral (was `gnina_execution_primary_score`, set only
    # for GNINA) -- the native per-pose score name for every engine.
    execution_primary_score: Optional[str] = None
    # Interaction-eligibility configuration (human-readable expression).
    interaction_eligibility_configured: Optional[bool] = None
    interaction_eligibility_expression: Optional[str] = None
    key_contact_expression: Optional[str] = None
    fingerprint_reference: Optional[str] = None
    # DD-074B: only populated when 'binding_requirements.mode: penalize'
    # was configured -- distinct from interaction_eligibility_expression
    # above, which stays unset in penalize mode (mode: penalize never
    # gates). None/absent for every run before this checkpoint and every
    # 'mode: filter'/'eligibility'/'complex_requirements' run since.
    essential_residue_satisfaction_expression: Optional[str] = None
    # DD-074C: only populated when 'binding_site_coverage' was actually a
    # requested ranking metric (mirrors key_contact_expression's own
    # "configured AND requested" gating, unlike
    # essential_residue_satisfaction_expression above, which is populated
    # whenever mode: penalize is configured regardless of whether the
    # metric was requested).
    binding_site_expression: Optional[str] = None
    output_paths: Optional[dict] = None
    stage_timings_seconds: Optional[dict] = None
    #
    # DD-058E: real reproducibility provenance -- did THIS run consist
    # of more than one invocation? `None`/absent (via `_drop_none`) for
    # every run before this checkpoint and every non-resumed run since,
    # so an old manifest reading `resume_used` as missing is exactly as
    # meaningful as reading it `false` would be. `resumed_compound_count`
    # is the number of compounds this invocation SKIPPED because a
    # prior invocation already completed them (== FunnelCounts' own
    # per-compound totals here MINUS what this invocation itself
    # processed) -- `None` when `resume_used` is not `True`.
    #
    resume_used: Optional[bool] = None
    resumed_compound_count: Optional[int] = None
    #
    # DD-494: `True` for a run that stopped after docking (`dock`, or
    # `interactions.enabled: false`) -- no reconstruction, no PLIP.
    # `None`/absent for a full run, like `resume_used` above, so every
    # manifest written before this field and every full run since is
    # byte-for-byte what it was. `publication_provenance` reads it to
    # avoid describing a docking-only run as reconstructed and analysed.
    #
    dock_only: Optional[bool] = None
    #
    # DD-133: `resume_used` alone could not distinguish "resume was
    # switched off" from "resume was on and found nothing to continue" --
    # both wrote nothing. These two close that gap, and together with
    # `resume_used` make the resume decision reproducible from the
    # manifest ALONE: `resume_mode` is what was asked for, and
    # `checkpoint_state` is what `validation.classify_checkpoint`
    # actually found on disk (`absent`/`resumable`/`complete`/
    # `unusable`). Mode plus state determines the outcome, so a reader
    # can re-derive why this run did or did not resume without the
    # original command line.
    #
    # Unlike `resume_used`, `resume_mode` is recorded on EVERY run --
    # 'never' and 'auto' are real, reproducibility-relevant choices, not
    # absences. `checkpoint_state` is `None`/absent only for a manifest
    # written before DD-133.
    #
    resume_mode: Optional[str] = None
    checkpoint_state: Optional[str] = None
    #
    # DD-298: how many compounds of this run were flagged by
    # `docking_reliability.py` as outside the domain where Vina-family
    # engines are a reliable pose predictor, by flag, counted over the whole
    # summary CSV (so a resumed run counts the compounds an earlier
    # invocation docked). `None`/absent when nothing was flagged or the
    # check did not apply (other engines); a reader should not take absence
    # for "every ligand was in-domain" on a non-Vina-family engine.
    #
    docking_reliability_flag_counts: Optional[dict] = None
    # DD-501: content digests (SHA-256) of raw user inputs supplied to `run`
    # or `dock` (`{"user_inputs": {"receptor": ..., "ligands": ..., ...}}`),
    # matching `MDStageDetail.input_provenance["user_inputs"]`. `None`/absent
    # when not captured so pre-DD-501 manifests and direct unit-test
    # constructions remain unchanged.
    input_provenance: Optional[dict] = None


# ==========================================================
# DD-067: MD stage provenance -- SimulationEngine's own authored
# manifest contribution
# ==========================================================
#
# Same `RunStageDetail` pattern exactly (effective configuration and
# derivation choices, never funnel/lifecycle counts). Per explicit
# project-owner decision when DD-067 was opened: RunManifest remains
# the SINGLE canonical provenance object -- this is a controlled
# revision of DD-063E's original "extend RunManifest for run-level
# aggregates, add a new per-compound MD ledger for stage-transition
# detail, not a second manifest class" decision, made explicit and
# deliberate rather than silent drift. `md_ledger.py`'s per-compound
# CSV still exists for per-compound stage-transition/checkpoint-
# lineage detail (DD-063E decision 3, unchanged); THIS dataclass is the
# run-level aggregate. Any human-readable rendering of this data (see
# `publication_provenance.py`) is a VIEW generated from these fields,
# never an independently-maintained source of truth.
#


@dataclass
class MDStageDetail:
    """
    DD-067's real, run-level MD provenance. `derived_parameters`
    distinguishes what the scientist declared (DD-063C Type B) from
    what Dock2MD computed/selected (force-field-family-derived
    non-bonded treatment, DD-063C item (b)) -- a reviewer question this
    field answers directly rather than requiring them to diff the
    generated `.mdp` against nothing. `validation_history` is
    `ExecutionPlan.validation_outcomes` (DD-066), serialized verbatim --
    every Type A/B/C/D decision that was actually checked, not just
    "validation passed".
    """

    force_field_family: Optional[str] = None
    gromacs_version: Optional[str] = None
    # {"backend_identity": ..., "backend_tool_version": ..., "force_field_version": ...,
    #  "charge_method": ..., "atom_typing_method": ..., "source": ..., "parameter_quality_notes": [...]}
    # -- NativeLigandParameters' own provenance fields (parameterization_backend.py),
    # otherwise computed but silently dropped before reaching the manifest: a methods
    # section could previously report "GAFF2" but not which ACPYPE/CGenFF version, or
    # CGenFF's own force-field DATA version, actually parameterized the ligand. `None`
    # in apo mode (no ligand parameterized) -- never a placeholder/empty dict.
    ligand_parameterization: Optional[dict] = None
    # {"box_type": ..., "box_distance_nm": ..., "water_model": ...,
    #  "ion_concentration_m": ..., "ion_positive": ..., "ion_negative": ...,
    #  "ions_added": {...}} -- the resolved, effective solvation
    # configuration actually used (protocol.md_workflow_config's own
    # `solvation:` YAML section, or solvation.py's documented default
    # when omitted), plus gmx genion's own real, measured ion counts
    # (never independently recomputed). Never ambiguous about whether a
    # value was user-declared or a Dock2MD default -- both look
    # identical here on purpose, matching `protocol.seed`'s own
    # precedent (DD-063B Invariant 4: reproducibility means "given the
    # same declared configuration," not "given whatever was typed").
    solvation: Optional[dict] = None
    stage_status: Optional[dict] = None
    stage_wall_seconds: Optional[dict] = None
    # [{"validation_type": "C", "authority": ..., "stage": ..., "field_name": ...,
    #   "message": ..., "citation": ...}, ...] -- every outcome ExecutionPolicy recorded.
    validation_history: Optional[list] = None
    # {stage: {"user_declared": {...}, "dock2md_derived": {...}}} -- DD-063C's
    # authorship split, made explicit per stage rather than left implicit
    # in the settings dict alone.
    derived_parameters: Optional[dict] = None
    # [{"stage": ..., "label": "grompp"|"mdrun", "command": ..., "exit_code": ...,
    #   "wall_seconds": ...}, ...] -- every real subprocess SimulationEngine ran.
    commands_executed: Optional[list] = None
    # [{"stage": ..., "checkpoint_path": ..., "coordinate_path": ...}, ...] --
    # DD-063C item (2)/(4): the real checkpoint/authoritative-state lineage.
    checkpoint_lineage: Optional[list] = None
    declared_net_charge: Optional[float] = None
    actual_net_charge: Optional[float] = None
    # DD-076: stage names that reached completion via a real
    # `mdrun -cpi` continuation of an interrupted attempt, rather than a
    # fresh grompp+mdrun from the prior stage's final state -- real
    # provenance distinguishing "one continuous run" from "restarted
    # from scratch", not cosmetic. Empty list (not `None`) when no
    # continuation happened, matching `commands_executed`/
    # `checkpoint_lineage`'s own always-a-list-for-a-real-run precedent.
    continued_stages: Optional[list] = None
    # DD-137: {stage: {mdp key: value}} -- the settings actually in
    # force per stage, read from `gmx grompp`'s own `mdout.mdp`. Differs
    # from `derived_parameters` in kind, not just detail: that field
    # records what Dock2MD DECIDED (and who decided it), this one
    # records what GROMACS ultimately RAN, including every default
    # Dock2MD's generated `.mdp` never mentioned. Both are needed --
    # the first answers "who chose this?", the second "what actually
    # happened?", and before DD-137 only the first existed.
    effective_mdp: Optional[dict] = None
    # DD-150: {stage: {"verdict": ..., "series": [...], "averages": {...}}} --
    # the half-vs-half convergence assessment of each stage's `.log`.
    # `effective_mdp` above answers "what actually happened?"; this
    # answers "and did it work?", which is item 1a of the Commun Biol
    # 2023 reproducibility checklist and the one question every other
    # provenance field left unanswered.
    equilibration_evidence: Optional[dict] = None
    # DD-150: {"non_default_residues": [...], "source": ..., "note": ...} --
    # the protonation and terminus decisions `pdb2gmx` recorded, which
    # checklist item 4b asks for and Dock2MD reported nowhere. `None`
    # means the topology carried no annotation, which is UNKNOWN and
    # deliberately not the same as "everything took its default".
    protonation_states: Optional[dict] = None
    # DD-150: the periodic-boundary state of the output trajectory. A
    # constant rather than a reading, because it states what Dock2MD
    # did: it writes `mdrun` output untouched. Recorded because a
    # downstream consumer cannot detect this from the trajectory and at
    # least one (gmx_MMPBSA) returns wrong numbers rather than an error
    # when it assumes wrongly.
    pbc_state: Optional[dict] = None
    # DD-137: {"total_atoms": ..., "box_vectors_nm": [...],
    #  "box_volume_nm3": ..., "box_is_triclinic": ...,
    #  "water_molecules": ..., "solute_molecules": {name: count}} --
    # the realized system, read from the solvated `.gro`/`.top`. The
    # reproducibility literature asks for exactly this as a table; the
    # values existed in the workspace from the first MD run this
    # project ever performed and were simply never read.
    system_composition: Optional[dict] = None
    # DD-137: {"receptor_source_path": ..., "receptor_source_sha256": ...,
    #  "receptor_force_field": ...} -- the starting structure and the
    # receptor force field resolved for it. The first two fields
    # already existed on `PreparationProvenance` and simply never
    # reached the manifest; the digest is new, because a path does not
    # identify a structure once files are edited in place.
    input_provenance: Optional[dict] = None
    # DD-210: {"metals_preserved": [...], "metals_dropped_unsupported": [...],
    #  "heteroatoms_stripped": [...], "heteroatoms_stripped_counts": {...},
    #  "metal_site_policy": ..., "coordination_sites_acknowledged": [...]} --
    # what the MD path did to the INPUT structure, as opposed to
    # `system_composition`'s account of the system it BUILT and
    # `input_provenance`'s account of the file it started from. Records
    # the heteroatoms the receptor derivation removed (silent before
    # DD-210) and DD-201's coordination-gate result (computed and
    # discarded before DD-210, so an acknowledged override left no
    # trace outside stderr). `None` for a run that derived no receptor
    # -- a separately-supplied receptor is used as given, and absent is
    # deliberately not the same as an empty triage.
    structure_triage: Optional[dict] = None
    # DD-139: [{"index": 1, "label": "replica_01", "seed": ...,
    #  "workspace": ..., "stage_status": {...}}, ...] -- present ONLY
    # for a multi-replica run. Its absence is what makes a
    # single-replica manifest identical to every manifest written
    # before replicas existed; its presence is what tells a reader that
    # the `md_stage` above is one replica of several, not the study.
    replicas: Optional[list] = None
    # F-17 (DD-261): {"engine": "openmm", "device_preference": ...,
    #  "platform": ..., "platform_source": "device"|"openmm.platform",
    #  "available_platforms": [...], "gpu_probe_failures": [...]} -- the
    # OpenMM platform this run ACTUALLY used. `None` (dropped from JSON)
    # for GROMACS runs, whose manifests are unchanged.
    execution: Optional[dict] = None
    # DD-327 (b): present only when this manifest came from an `md run --resume`
    # invocation. {"resumed": True, "stages_reused": [...], "stages_executed": [...],
    # "interrupted_stage": ...}. `effective_mdp`, `equilibration_evidence`,
    # `commands_executed` and `stage_wall_seconds` are captured while a stage RUNS, so
    # on a resumed run they describe only `stages_executed`; this says so. `None`
    # (dropped from JSON) for every run that was not resumed, whose manifests are unchanged.
    resume: Optional[dict] = None
    # DD-512: present only when this run was extended via `dock2md md extend`.
    # List of extension leg dicts (ext_index, stage, status, from_ns, to_ns,
    # continuation_mode, dock2md_version, ...). `None` (dropped from JSON) for
    # unextended runs, preserving byte-identical manifests.
    extensions: Optional[list] = None


# ==========================================================
# DD-062B: environment/reproducibility provenance
# ==========================================================
#
# Universal, non-stage-specific facts about the HOST and INVOCATION a
# run happened under -- deliberately separate from `RunStageDetail`
# (which is about the SCIENTIFIC configuration of one `run` command
# specifically). Populated once per run, regardless of command,
# though only `run`'s master-workflow path currently constructs one
# (DD-062B's explicit scope).


@dataclass
class RunProvenanceDetail:
    """
    Everything a methods section or a reviewer would need to know to
    reproduce the software environment a run happened in -- distinct
    from `RunStageDetail`'s scientific configuration (receptor, box,
    engine parameters, ranking). Every field is independently
    best-effort: a dependency that isn't installed, a git command that
    fails outside a checkout, or any other detection failure leaves
    that one field `None` (dropped from the written JSON by
    `_drop_none`) rather than blocking manifest generation.
    """

    python_version: Optional[str] = None
    platform: Optional[str] = None
    machine: Optional[str] = None
    cpu_count: Optional[int] = None
    dock2md_git_commit: Optional[str] = None
    # {"rdkit": "...", "plip": "...", "openbabel": "...", "admet-ai": "..."}
    # -- DD-172: only tools this run actually INVOKED are present as
    # keys (see `dependency_tracking.py`), never merely-installed ones.
    dependency_versions: Optional[dict] = None
    command_line: Optional[str] = None
    working_directory: Optional[str] = None


# DD-172: `dependency_versions` used to be filled by unconditionally
# probing `importlib.metadata` for a fixed set of packages -- installed
# in the environment, not necessarily touched by this run. A pure-MD
# apo run reported "used RDKit" merely because RDKit happened to be on
# `sys.path`; a run with `interactions_enabled: false` still cited
# PLIP. That was an installed-package scan wearing a "dependencies used
# by this run" label.
#
# `_detect_dependency_versions()` now reads `dependency_tracking`'s
# per-run recorder instead: every entry there was recorded at the
# ACTUAL invocation boundary (`LigandPreparer.prepare()`,
# `PLIPRunner.analyze()`, the Meeko/Open Babel subprocess launchers,
# `predict_admet_batch`, `structural_analysis._load_universe` -- see
# that module's own docstring for the full list and the reasoning).
# Nothing is inferred here from configuration or from an import
# succeeding; this function only reads what already happened.
def _detect_dependency_versions() -> dict:
    from .dependency_tracking import get_used_dependencies

    # DD-172 section 5: a dependency that was genuinely USED but whose
    # version couldn't be probed (`event.version is None` -- e.g. a
    # bundled tool with no importlib-visible distribution, or a probe
    # failure) must still be VISIBLE as used, never silently dropped
    # the way an unrecognized dependency would be. "unknown" is the
    # same explicit placeholder `_real_value()` already treats as
    # meaningfully-absent elsewhere in this manifest (see its DD-140
    # addendum docstring in `publication_provenance.py`).
    return {
        key: (event.version or "unknown")
        for key, event in get_used_dependencies().items()
    }


def _detect_git_commit() -> Optional[str]:
    """
    Best-effort short commit hash for Dock2MD's OWN source checkout --
    resolved relative to this installed package's own directory, never
    the caller's current working directory (which is an unrelated
    project of the user's, not Dock2MD's source). `None` for the
    overwhelmingly common real-user case: a normal pip/conda install
    has no `.git` directory at all next to the installed package.
    """

    try:
        package_dir = Path(__file__).resolve().parent
        result = subprocess.run(
            ["git", "-C", str(package_dir), "rev-parse", "--short", "HEAD"],
            capture_output=True, text=True, encoding="utf-8", errors="replace", timeout=3,
        )
    except Exception:
        return None
    if result.returncode != 0:
        return None
    commit = result.stdout.strip()
    return commit or None


def split_command_line(command_line: str) -> list[str]:
    """
    Split a recorded `provenance.command_line` back into argv -- the
    read side of this module's own `shlex.join(sys.argv)` recording
    (DD-062B, DD-187), for the readers that recover an original
    invocation from a run manifest (e.g. the `--receptor` a frozen
    benchmark dataset was screened with).

    The storage format is POSIX `shlex` quoting on EVERY platform,
    including Windows: `shlex.join` delegates to `shlex.quote`, which
    single-quotes any argument containing backslashes, whitespace, or
    other unsafe characters. A Windows path therefore survives POSIX
    splitting intact when it came from Dock2MD's actual recorder.

    The reader's OS must not select a different parsing dialect. In
    particular, non-POSIX `shlex` cannot decode `shlex.join`'s
    apostrophe escape sequence (`'..."'"'...'`): it splits one argument
    into several. POSIX splitting also keeps Linux behavior unchanged.
    The supported contract is Dock2MD's own canonical recording, not a
    round-trip of arbitrary, ambiguous hand-written shell command lines.
    """

    return shlex.split(command_line, posix=True)


def capture_run_provenance() -> RunProvenanceDetail:
    """
    Snapshot the environment/invocation facts a methods section or a
    reviewer would want -- called once, at the point a run's manifest
    is about to be written (DD-062B).

    Never raises: every individual detection call underneath (platform/
    dependency-version/git-commit) is already independently best-effort,
    but this function's own contract is the same as `DockingRunner.
    get_version_info`'s -- provenance capture must never be the reason
    an otherwise-successful run gets reported as failed. An unantici-
    pated failure anywhere in this function returns a minimal, mostly-
    empty `RunProvenanceDetail` rather than propagating.
    """

    try:
        return RunProvenanceDetail(
            python_version=platform.python_version(),
            platform=platform.platform(),
            machine=platform.machine(),
            cpu_count=os.cpu_count(),
            dock2md_git_commit=_detect_git_commit(),
            dependency_versions=_detect_dependency_versions() or None,
            command_line=shlex.join(sys.argv),
            working_directory=str(Path.cwd()),
        )
    except Exception:
        return RunProvenanceDetail()


# ==========================================================
# Run Manifest
# ==========================================================


def _drop_none(value):
    """Recursively drop None-valued fields from a nested dataclass dict."""
    if isinstance(value, dict):
        return {k: _drop_none(v) for k, v in value.items() if v is not None}
    return value


@dataclass
class RunManifest:
    """
    One run's structured provenance summary.

    `funnel` is the single identity-level lifecycle view (see
    `FunnelCounts`) -- populated once, never duplicated. `interactions_stage`/
    `fingerprint_stage` hold only stage-specific detail that is never
    itself a funnel/lifecycle count (provenance strings, chemistry-basis
    distribution, schema detail, per-stage timings) -- this separation
    is what makes `combine_screen_manifest` safe: there is no field
    present in both a funnel and a stage detail to double-count.
    """

    schema_version: int = DOCK2MD_OUTPUT_SCHEMA_VERSION
    dock2md_version: Optional[str] = None
    command: Optional[str] = None
    funnel: FunnelCounts = field(default_factory=FunnelCounts)
    interactions_stage: Optional[InteractionsStageDetail] = None
    fingerprint_stage: Optional[FingerprintStageDetail] = None
    run_stage: Optional[RunStageDetail] = None
    # DD-067: `SimulationEngine`'s own run-level MD provenance -- `None`
    # for every manifest written before this checkpoint and for any
    # command that never ran the MD module.
    md_stage: Optional[MDStageDetail] = None
    # DD-062B: environment/reproducibility provenance -- see
    # `RunProvenanceDetail`/`capture_run_provenance`. `None` for every
    # manifest written before this checkpoint and for any command that
    # doesn't yet populate it (only `run`'s master-workflow path does).
    provenance: Optional[RunProvenanceDetail] = None
    total_wall_seconds: Optional[float] = None
    # #179: the primary output this manifest documents (the interactions
    # CSV for `run`/`interactions`). Lets a later run tell its own
    # manifest from another run's that happens to share the path, so it
    # can refuse to destroy that run's provenance. `None` for manifests
    # written before 2026-09-24 and for commands that do not record it.
    owner: Optional[str] = None

    def write(self, path: Path) -> None:
        # Write-to-temp-then-rename, matching resume.py/md_resume.py's
        # `_atomic_write_json` (DD-058E decision 4): md_batch_orchestrator
        # classifies every item's completion state by parsing this file
        # ("unparseable -> incomplete -> re-run"), so a crash mid-write
        # must never leave a truncated manifest where a completed run's
        # anchor should be.
        path = Path(path)
        path.parent.mkdir(parents=True, exist_ok=True)
        payload = _drop_none(asdict(self))
        tmp_path = path.with_suffix(path.suffix + ".tmp")
        with tmp_path.open("w", encoding="utf-8") as handle:
            json.dump(payload, handle, indent=2, sort_keys=True)
            handle.write("\n")
        os.replace(tmp_path, path)

    @staticmethod
    def from_dict(payload: dict) -> "RunManifest":
        """Reconstruct a `RunManifest` from a previously-written JSON payload."""
        funnel = FunnelCounts(**payload.get("funnel", {}))
        interactions_stage = (
            InteractionsStageDetail(**payload["interactions_stage"])
            if payload.get("interactions_stage") is not None else None
        )
        fingerprint_stage = (
            FingerprintStageDetail(**payload["fingerprint_stage"])
            if payload.get("fingerprint_stage") is not None else None
        )
        run_stage = (
            RunStageDetail(**payload["run_stage"])
            if payload.get("run_stage") is not None else None
        )
        raw_md_stage = payload.get("md_stage")
        if raw_md_stage is None:
            md_stage = None
        elif isinstance(raw_md_stage, dict) and raw_md_stage.get("protocol_version") == "v2":
            md_stage = MDStageDetailV2(**raw_md_stage)
        else:
            md_stage = MDStageDetail(**raw_md_stage)
        provenance = (
            RunProvenanceDetail(**payload["provenance"])
            if payload.get("provenance") is not None else None
        )
        return RunManifest(
            schema_version=payload.get("schema_version", DOCK2MD_OUTPUT_SCHEMA_VERSION),
            dock2md_version=payload.get("dock2md_version"),
            command=payload.get("command"),
            funnel=funnel,
            interactions_stage=interactions_stage,
            fingerprint_stage=fingerprint_stage,
            run_stage=run_stage,
            md_stage=md_stage,
            provenance=provenance,
            total_wall_seconds=payload.get("total_wall_seconds"),
            owner=payload.get("owner"),
        )


def combine_screen_manifest(
    interactions_manifest: RunManifest, fingerprint_manifest: RunManifest,
) -> RunManifest:
    """
    Compose one `screen` run's manifest from its two sub-engines'
    independently-written manifests -- semantically, never by summing.

    `screen` is one workflow lifecycle: `InteractionsEngine` is the
    only stage that observes discovery/eligibility/selection/
    reconstruction/PLIP, so the combined `funnel` is copied from the
    interactions sub-manifest AS-IS for every field except
    `fingerprint_count`, which only `FingerprintEngine` knows -- that
    one field is copied in (not added to anything, since the
    interactions sub-manifest never set it). No field is ever present
    in both sub-manifests' funnels and summed; `fingerprint_count`
    already equals the number of fingerprint rows the fingerprint
    stage itself wrote (see FingerprintEngine), not a re-derived count
    of "compounds also seen by the interactions stage".

    Each sub-engine's own stage-specific detail is carried through
    unchanged in its own `interactions_stage`/`fingerprint_stage`
    section -- never merged into one flat namespace, so a reader can
    always tell which stage a given piece of provenance came from.
    """
    combined_funnel = FunnelCounts(**asdict(interactions_manifest.funnel))
    combined_funnel.fingerprint_count = fingerprint_manifest.funnel.fingerprint_count

    return RunManifest(
        schema_version=DOCK2MD_OUTPUT_SCHEMA_VERSION,
        dock2md_version=__version__,
        command="screen",
        funnel=combined_funnel,
        interactions_stage=interactions_manifest.interactions_stage,
        fingerprint_stage=fingerprint_manifest.fingerprint_stage,
        # DD-173: dependency-use tracking is process-lifetime, not
        # per-sub-engine (see dependency_tracking.py) -- both
        # sub-manifests were captured from the SAME accumulator at two
        # different points in the same `screen` run, so the later
        # (fingerprint-stage) snapshot is a superset and is what the
        # combined, screen-level citation report should reflect.
        provenance=fingerprint_manifest.provenance or interactions_manifest.provenance,
    )


# ==========================================================
# Effective configuration (DD-135)
# ==========================================================


def build_effective_configuration(run_config, *, interactions_enabled: bool = True) -> dict:
    """
    DD-135: THE one builder of the `effective_configuration` block --
    the resolved scientific configuration a run actually executed with,
    recorded in `RunStageDetail.effective_configuration` and read back
    by `publication_provenance`.

    This lived inside the YAML loader until DD-135. That was never a
    duplication problem (there has only ever been one builder) but a
    PLACEMENT one: a `dock2md run` invoked with CLI flags never parses a
    workflow document, so it structurally could not obtain one, and
    therefore wrote no manifest and no publication provenance. Moving
    the builder here -- beside `RunStageDetail`, the field it populates
    -- lets both entry points call the same function instead of one of
    them growing a second copy (DD-132).

    `run_config` is read by ATTRIBUTE and deliberately not imported:
    `utils.RunConfig` imports would invert this module's dependency
    direction, and `resume._snapshot_effective_config` already
    establishes the same duck-typed convention over the same object.

    `interactions_enabled` is the single value with no `RunConfig`
    field, so it is passed explicitly. It is NOT given one: it has no
    runtime effect anywhere (`RunEngine` never reads it -- it is a
    parse-time guard that rejects interaction-derived ranking metrics),
    and adding a field would advertise a runtime switch that does not
    exist. `True` is factually correct for the flags-only path, which
    always analyses interactions unless `dock_only` stops the pipeline
    earlier.

    Every value is sourced from the CONSTRUCTED `RunConfig` rather than
    from parser locals (DD-051 §2), so this is provably what `RunEngine`
    will use -- including values that fell back to a dataclass default
    rather than an explicit override.
    """

    return {
        "engine": run_config.engine,
        "score_threshold": float(run_config.score_threshold),
        "runner_kwargs": dict(run_config.runner_kwargs),
        "gnina_score": run_config.gnina_score if run_config.engine == "gnina" else None,
        "n_conformers": run_config.n_conformers,
        #
        # DD-062B: reproducibility-relevant -- ETKDG conformer embedding
        # is stochastic without a fixed seed.
        #
        "embedding_seed": run_config.embedding_seed,
        #
        # DD-130: ligand-preparation and analysis-gate parameters that
        # change the scientific result of a run.
        #
        #   allow_salts          -- keeps only the largest fragment of a
        #                           multi-fragment input, so it decides
        #                           WHICH chemical entity is docked.
        #   optimize_existing_3d -- re-optimizes (MMFF94/UFF) an already-
        #                           valid input conformer instead of
        #                           preserving it, so it decides the
        #                           GEOMETRY that is docked.
        #   include_hetatm       -- retains waters/metals/cofactors;
        #                           PLIP cannot report water_bridge or
        #                           metal_complex without them, so it
        #                           decides WHICH INTERACTIONS are
        #                           detectable at all.
        #   ligand_reference     -- supplies trusted bond order/
        #                           aromaticity/stereochemistry for an
        #                           unannotated ligand PDBQT; chemistry
        #                           drives interaction typing, so two
        #                           runs differing here report different
        #                           interactions from identical poses.
        #   validate             -- complex validation is a real gate;
        #                           skipping it lets complexes through
        #                           that would otherwise be rejected,
        #                           changing which compounds appear in
        #                           the output at all.
        #
        "allow_salts": run_config.allow_salts,
        "optimize_existing_3d": run_config.optimize_existing_3d,
        "undefined_stereo": getattr(run_config, "undefined_stereo", "warn"),
        "include_hetatm": run_config.include_hetatm,
        "ligand_reference": (
            str(run_config.ligand_reference)
            if run_config.ligand_reference is not None else None
        ),
        "validate": run_config.validate,
        #
        # DD-141: which column of the library supplies SMILES decides
        # WHICH MOLECULES are docked, so a manifest that omits it cannot
        # reproduce the run. Recorded here now that DD-141 makes them
        # settable from YAML -- a key that is settable but unrecorded is
        # the mirror-image of the gap DD-130 Rule 1 closed.
        #
        # Deliberately NOT added to `resume._snapshot_effective_config`:
        # the library's contents are pinned by candidate_index ordering,
        # and `ligands` itself is excluded there on the same grounds
        # (DD-133 addendum). The manifest records; the fingerprint
        # compares. They are different questions.
        #
        "smiles_column": run_config.smiles_column,
        "id_column": run_config.id_column,
        "sheet": run_config.sheet,
        "box_padding": run_config.box_padding,
        "interactions_enabled": interactions_enabled,
        # DD-134: decides how many poses per compound reach PLIP, so it
        # decides what interactions.csv contains -- scientific output,
        # not an execution-mode knob.
        "poses_per_compound": run_config.poses_per_compound,
        "flexible_docking_enabled": bool(run_config.flexible_residues),
        "flexible_docking_residues": list(run_config.flexible_residues),
        "property_filter_enabled": bool(run_config.property_filter),
        "property_filter_thresholds": dict(run_config.property_filter),
        "admet_prediction_enabled": bool(run_config.admet_prediction_enabled),
        "admet_endpoint_thresholds": dict(run_config.admet_endpoint_thresholds),
        # DD-163
        "structural_alert_catalogs": list(run_config.structural_alert_catalogs),
    }


#
# Protocol v2 (DD-151/DD-157, authorized 2026-08-09 for the controlled
# v1-vs-v2 experiment only). New dataclass added alongside
# `MDStageDetail` above without changing a single line of it -- this
# module's own docstring states it "imports nothing from any other
# Dock2MD module", so `MDStageDetailV2` costs nothing to add here
# rather than in a separate file, and keeps every manifest shape
# discoverable in one place.
#


@dataclass
class MDStageDetailV2:
    """
    v2 analog of `MDStageDetail`. Shares the fields that mean the same
    thing under either protocol (force field / ligand parameterization
    / solvation / stage status / commands / provenance -- everything
    `derived_parameters` would otherwise report identically), and adds
    DD-157's own new facts: the restraint ladder actually applied per
    stage, the RMSD-gate outcome per restraint-release window, and the
    DD-151 mechanistic endpoint (density/temperature at production
    start). Deliberately does NOT carry `derived_parameters` --
    v2's real per-stage settings are `restraint_k_per_stage` +
    `define_per_stage` below, which already state authorship (v1's
    user-declared/dock2md-derived split does not have a v2 analog in
    this proposal; every v2 restraint value is Dock2MD's own DD-157
    default or the scientist's `protocol.v2` override, exactly like any
    other `protocol:` key).
    """

    force_field_family: Optional[str] = None
    gromacs_version: Optional[str] = None
    ligand_parameterization: Optional[dict] = None
    solvation: Optional[dict] = None
    stage_status: Optional[dict] = None
    stage_wall_seconds: Optional[dict] = None
    validation_history: Optional[list] = None
    commands_executed: Optional[list] = None
    checkpoint_lineage: Optional[list] = None
    declared_net_charge: Optional[float] = None
    actual_net_charge: Optional[float] = None
    continued_stages: Optional[list] = None
    effective_mdp: Optional[dict] = None
    equilibration_evidence: Optional[dict] = None
    protonation_states: Optional[dict] = None
    pbc_state: Optional[dict] = None
    system_composition: Optional[dict] = None
    input_provenance: Optional[dict] = None
    # DD-210: {"metals_preserved": [...], "metals_dropped_unsupported": [...],
    #  "heteroatoms_stripped": [...], "heteroatoms_stripped_counts": {...},
    #  "metal_site_policy": ..., "coordination_sites_acknowledged": [...]} --
    # what the MD path did to the INPUT structure, as opposed to
    # `system_composition`'s account of the system it BUILT and
    # `input_provenance`'s account of the file it started from. Records
    # the heteroatoms the receptor derivation removed (silent before
    # DD-210) and DD-201's coordination-gate result (computed and
    # discarded before DD-210, so an acknowledged override left no
    # trace outside stderr). `None` for a run that derived no receptor
    # -- a separately-supplied receptor is used as given, and absent is
    # deliberately not the same as an empty triage.
    structure_triage: Optional[dict] = None
    # DD-139: same replica table `MDStageDetail.replicas` carries --
    # needed here too since `md_run_orchestrator.py` assigns
    # `md_stage.replicas = replica_records` regardless of protocol
    # version. Declared explicitly (not left to rely on the dataclass
    # allowing dynamic attributes) so `dataclasses.asdict()`
    # (`RunManifest.write`'s own serialization) actually includes it --
    # an undeclared attribute would silently vanish from the written
    # JSON.
    replicas: Optional[list] = None
    # DD-327 (b): same record `MDStageDetail.resume` carries, for a resumed v2 run.
    resume: Optional[dict] = None
    # DD-512: extension legs for an extended v2 run (`None` when unextended).
    extensions: Optional[list] = None
    # DD-157: always "v2" -- the field's own presence is what lets a
    # manifest reader tell a v2 run apart from v1 without inspecting
    # anything else (DD-153's "protocol version lives in the type").
    protocol_version: str = "v2"
    # {stage: force_constant_kj_mol_nm2} -- the restraint ladder
    # actually applied, per the eight real stage/window invocations.
    restraint_k_per_stage: Optional[dict] = None
    # {stage: "-DPOSRES" | "-DPOSRES -DPOSRES_LIG" | ""} -- the real
    # `define` line each stage's `.mdp` carried (empty for production).
    define_per_stage: Optional[dict] = None
    # {stage: "protein heavy atoms" | "protein heavy atoms + ligand
    # heavy atoms"} -- which atom sets were restrained, per stage.
    restraint_target_atom_sets: Optional[dict] = None
    # Whether the ligand carried its own `POSRES_LIG` restraint (False
    # only for a v2 run with no ligand -- out of scope in this
    # implementation, but the field stays honest if that ever changes).
    posres_lig: Optional[bool] = None
    opening_force_constant_kj_mol_nm2: Optional[float] = None
    # {"restraint_release_w1": held: bool, ...} -- DD-157's "holds and
    # flags" outcome per window; `True` means the ligand heavy-atom
    # RMSD exceeded tolerance and the window held rather than raising.
    rmsd_gate_flags: Optional[dict] = None
    # DD-151's mechanistic endpoint: {"window_ps":..., "density_mean_kg_m3":...,
    # "density_stdev_kg_m3":..., "temperature_mean_k":...,
    # "temperature_stdev_k":..., "terms_available": [...]}.
    density_temperature_at_production_start: Optional[dict] = None


# ==========================================================
# Raw input SHA-256 digests for `run` and `dock` (DD-501)
# ==========================================================

_LIGAND_FILE_SUFFIXES = frozenset({
    ".sdf", ".sd", ".mol2", ".smi", ".smiles", ".csv", ".tsv", ".xlsx",
    ".pdb", ".pdbqt", ".txt", ".mol",
})


def _safe_is_file(path: Path) -> bool:
    """Return True if `path` is an existing regular file; False on OS errors (e.g. ENAMETOOLONG)."""
    try:
        return path.is_file()
    except OSError:
        return False


def _safe_is_dir(path: Path) -> bool:
    """Return True if `path` is an existing directory; False on OS errors (e.g. ENAMETOOLONG)."""
    try:
        return path.is_dir()
    except OSError:
        return False


def _directory_sha256(
    root: Path,
    *,
    allow_bare_pdbqt_passthrough: bool = False,
) -> Optional[tuple[str, int]]:
    """
    Deterministic SHA-256 over the exact top-level ligand files
    `load_ligand_directory` collects (`LIGAND_DIRECTORY_EXTENSIONS`, plus
    `.pdbqt` when `allow_bare_pdbqt_passthrough` is True).
    """
    import hashlib
    from .constants import LIGAND_DIRECTORY_EXTENSIONS, PDBQT_EXTENSION
    from .md_provenance_capture import file_sha256

    collected_extensions = LIGAND_DIRECTORY_EXTENSIONS + (
        (PDBQT_EXTENSION,) if allow_bare_pdbqt_passthrough else ()
    )
    try:
        entries = sorted(
            (
                p for p in root.iterdir()
                if p.is_file() and p.suffix.lower() in collected_extensions
            ),
            key=lambda p: p.name,
        )
    except OSError:
        return None
    digest = hashlib.sha256()
    hashed_count = 0
    for entry in entries:
        file_digest = file_sha256(entry)
        if file_digest is None:
            continue
        digest.update(f"{entry.name}:{file_digest}\n".encode("utf-8"))
        hashed_count += 1
    if hashed_count == 0:
        return None
    return digest.hexdigest(), hashed_count


def capture_run_user_input_digests(run_config) -> dict[str, dict[str, Any]]:
    """
    DD-501: `{role: {"path": ..., "sha256": ...}}` for raw inputs given to
    `dock2md run` or `dock2md dock` (`receptor`, `ligands`, optional
    `ligand_reference` and `autobox_ligand`).

    Best-effort and read-only: unreadable or non-existent paths are omitted
    rather than raising, matching `_user_input_digests` in `md_run_orchestrator`.
    """
    import hashlib
    from .md_provenance_capture import file_sha256

    digests: dict[str, dict[str, Any]] = {}

    receptor = getattr(run_config, "receptor", None)
    if receptor is not None:
        rec_path = Path(receptor)
        if _safe_is_file(rec_path):
            rec_hash = file_sha256(rec_path)
            if rec_hash:
                digests["receptor"] = {"path": str(receptor), "sha256": rec_hash}

    ligands = getattr(run_config, "ligands", None)
    if ligands is not None:
        lig_path = Path(ligands)
        if _safe_is_file(lig_path):
            lig_hash = file_sha256(lig_path)
            if lig_hash:
                digests["ligands"] = {"path": str(ligands), "sha256": lig_hash}
        elif _safe_is_dir(lig_path):
            dir_res = _directory_sha256(
                lig_path,
                allow_bare_pdbqt_passthrough=bool(getattr(run_config, "dock_only", False)),
            )
            if dir_res is not None:
                dir_hash, file_count = dir_res
                digests["ligands"] = {
                    "path": str(ligands),
                    "kind": "directory",
                    "file_count": file_count,
                    "sha256": dir_hash,
                }
        elif (
            isinstance(ligands, str)
            and ligands.strip()
            and lig_path.suffix.lower() not in _LIGAND_FILE_SUFFIXES
        ):
            digests["ligands"] = {
                "inline_smiles": ligands,
                "sha256": hashlib.sha256(ligands.encode("utf-8")).hexdigest(),
            }

    for role, attr in (
        ("ligand_reference", "ligand_reference"),
        ("autobox_ligand", "autobox_ligand"),
    ):
        val = getattr(run_config, attr, None)
        if val is None:
            continue
        p = Path(val)
        if _safe_is_file(p):
            h = file_sha256(p)
            if h:
                digests[role] = {"path": str(val), "sha256": h}

    return digests
