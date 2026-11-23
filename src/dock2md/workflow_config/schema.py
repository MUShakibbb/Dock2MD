"""dock2md.workflow_config.schema -- extracted from workflow_config.py (mechanical split, no logic change)."""

from __future__ import annotations

from ..ranking import (ALL_METRICS, GNINA_ONLY_METRICS, INTERACTION_DERIVED_METRICS, METRIC_BINDING_SITE_COVERAGE, METRIC_ESSENTIAL_RESIDUE_SATISFACTION, METRIC_FINGERPRINT_SIMILARITY, METRIC_KEY_CONTACT_SATISFACTION, POSE_SELECTABLE_METRICS, STRATEGY_LEXICOGRAPHIC, STRATEGY_RANK_SUM, STRATEGY_SINGLE, STRATEGY_WEIGHTED_RANK_SUM, GEOMETRY_OFF, WEIGHT_SUM_TOLERANCE, GeometryScoring, KeyContact, KeyContactSet, RankingSpec)
from typing import Any, Optional

from .primitives import _reject_unknown, _require_bool, _require_mapping, _require_probability
from .types import WorkflowConfigError


_FILTER_CONFIG_TOP_LEVEL_KEYS = {
    "meta", "physicochemical", "admet",
    # DD-163
    "druglikeness", "structural_alerts", "toxicity",
}


_TOP_LEVEL_KEYS = {"meta", "receptor", "ligands", "ligand_reference", "output", "docking",
                   # DD-227: `ligand_chemistry` is the same chemistry
                   # authority as `ligand_reference`, named for what it
                   # supplies rather than for the file that supplies it.
                   # Both keys in one document is a refusal, not a merge.
                   "ligand_chemistry",
                   # DD-203: which biological assembly, and which of its
                   # chains, the receptor is asserted to be.
                   "receptor_assembly",
                   "score_gate", "interactions", "eligibility", "ranking", "flexible_docking",
                   "property_filter", "admet_prediction", "admet_filter", "execution",
                   # DD-163: druglikeness (QED)/structural-alert (PAINS/BRENK/
                   # NIH/ZINC)/toxicity (herg/ames/dili, split out of the
                   # general admet_filter list) filtering.
                   "druglikeness_filter", "structural_alert_filter", "toxicity_filter",
                   # DD-141: the two pipeline stages the vocabulary never
                   # named -- turning a library file into dockable 3D
                   # ligands, and building/checking the complex that
                   # analysis is handed.
                   "ligand_preparation", "complex_reconstruction",
                   # DD-074A: 'binding_requirements'/'complex_requirements' are the new-
                   # vocabulary section names for 'eligibility' (docs/
                   # RANKING_REDESIGN_PROPOSAL.md, DD-074). 'eligibility' remains fully
                   # supported (deprecated, not removed -- see the two-release migration
                   # policy, §8 of the proposal) -- never both in the same document.
                   "binding_requirements", "complex_requirements",
                   # DD-165: 'complex_generation' is a purely-organizational,
                   # ADDITIVE alternate spelling grouping
                   # 'interactions.poses_per_compound'/'score_gate'/
                   # 'complex_reconstruction' under one visually-adjacent
                   # section -- see `_merge_complex_generation_section`.
                   # The three flat top-level sections remain fully
                   # supported; the same value in both places is a hard
                   # error, never a merge.
                   "complex_generation"}


_COMPLEX_GENERATION_KEYS = {"enabled", "poses_per_compound", "score_gate", "reconstruction"}


_META_KEYS = {"schema_version"}


_OUTPUT_KEYS = {
    "interactions_csv", "final_ranking_csv", "run_manifest",
    # DD-052C: expose the already-implemented `run --keep-complexes`/
    # `--keep-raw-docking-output` retention options (RunConfig fields of
    # the same name) through the YAML -- CLI-only until this checkpoint.
    "keep_complexes", "keep_raw_docking_output",
    # DD-165: `--keep-prepared-inputs` is the third member of the same
    # tri-state (false/true/path) retention family -- deliberately left
    # CLI-only by DD-052C ("not named in the two retention items
    # requested" at the time), not because it needed different
    # treatment. Mechanically identical wiring, added now that the YAML
    # audit surfaced the gap.
    "keep_prepared_inputs",
    # DD-297: the 3-D SDF of every docked compound, in `ligands/`.
    "keep_ligand_structures",
    # DD-270 (Colab F-19): flat (default) or sharded retained-output layout.
    "retention_layout",
}


_DOCKING_KEYS = {"engine", "gnina_score", "box"} | {
    # union of every engine's tuning options; per-engine legality checked below
    "exhaustiveness", "num_modes", "seed", "cnn_scoring", "ga_run", "ga_num_evals", "n_runs",
    # DD-058B: per-compound subprocess timeout (seconds), valid for every
    # engine alike -- a hang is an engine-agnostic risk, unlike the
    # search-effort knobs above, which are each engine's own concept.
    "timeout",
    # DD-060B: binary-path override keys -- see _ENGINE_RUNNER_OPTIONS's
    # own comment for the full rationale.
    "vina_bin", "smina_bin", "gnina_bin",
    "autodock4_bin", "autogrid4_bin", "mk_prepare_receptor_bin",
    "rbcavity_bin", "rbdock_bin", "obabel_bin",
}


_EXECUTION_KEYS = {"workers", "resume"}


_BOX_KEYS = {
    "center", "size", "autobox_ligand", "padding",
    # DD-054D: receptor-embedded autobox -- a third, mutually exclusive
    # box-definition mode alongside 'center'/'autobox_ligand'.
    "autobox_receptor", "autobox_receptor_ligand",
    # DD-128: fourth box-definition mode -- named binding-site residues.
    "autobox_residues",
}


_BOX_CENTER_MAPPING_KEYS = {"enabled", "coordinates", "size"}


_BOX_AUTOBOX_LIGAND_MAPPING_KEYS = {"enabled", "file"}


_BOX_AUTOBOX_RECEPTOR_MAPPING_KEYS = {"enabled", "ligand"}


_BOX_AUTOBOX_RESIDUES_MAPPING_KEYS = {"enabled", "residues"}


_SCORE_GATE_KEYS = {"threshold", "enabled"}


_INTERACTIONS_KEYS = {"enabled", "poses_per_compound"}


_LIGAND_PREPARATION_KEYS = {
    # DD-165: `enabled` (default true) -- same "enabled: false == as if
    # absent" idiom score_gate/interactions/flexible_docking already
    # use. Real, not decorative: a user who has already written out
    # smiles_column/n_conformers/etc. can now toggle the whole section
    # off with one flag instead of deleting every line, exactly the
    # same capability those other sections already give.
    "enabled",
    # Reading the library file.
    "smiles_column", "id_column", "sheet",
    # Turning each entry into a dockable 3D ligand.
    "allow_salts", "optimize_existing_3d", "n_conformers", "embedding_seed",
    "undefined_stereo",
}


_COMPLEX_RECONSTRUCTION_KEYS = {"include_hetatm", "validate"}


#
# DD-203. `keep_chains` is required whenever the block is present:
# which protomers constitute the model is a scientific claim, and a
# default would make it an accident.
#
_RECEPTOR_ASSEMBLY_KEYS = {"assembly_id", "keep_chains"}


_RANKING_KEYS = {"strategy", "metrics", "primary_metric", "weights",
                 "key_contacts", "fingerprint_reference", "enabled",
                 "important_residues", "reference_compound", "binding_site"}


_FINGERPRINT_REFERENCE_KEYS = {
    "pose", "ligand_reference", "interactions_csv", "identifier", "pose_index",
    #
    # DD-205: the curated-profile form. A user-authored CSV declaring the
    # interactions a candidate is expected to FORM, rather than a
    # reference molecule whose observed contacts are inherited. Needed
    # because a reference pose is often a standard drug, and a standard
    # drug does not necessarily form every interaction a project cares
    # about -- see `interaction_profile.py`. Resolved at config load (two
    # file reads, no receptor and no PLIP), like `interactions_csv`.
    #
    "profile_csv",
    # DD-190: pose-form-only. Deliberately a DIFFERENT key from `identifier`
    # above -- `identifier` selects WHICH fingerprint inside a multi-
    # fingerprint interactions_csv (the stored-dataset form only); this
    # names the compound_id the resolved pose corresponds to in the
    # ranked population, so `rank_compounds` can mark
    # `is_reference_compound` for a pose-form reference. The pose file's
    # own stem is never a valid identity for a compound that was docked
    # under a campaign-chosen name (e.g. "REFLIG") unrelated to the
    # reference SDF's filename.
    "compound_id",
}


_REFERENCE_POSE_SUFFIXES = frozenset({".pdb", ".pdbqt", ".sdf", ".sd", ".mol2"})


_NEW_VOCABULARY_INTERACTION_KEY = "interaction"


_ESSENTIAL_RESIDUE_KEYS = {"residue", "interaction"}


_BINDING_REQUIREMENTS_KEYS = {"enabled", "mode", "essential_residues"}


_VALID_BINDING_REQUIREMENTS_MODES = {"filter", "penalize"}


_BINDING_SITE_KEYS = {"residues"}


_NEW_RANKING_SECTION_MARKERS = {"important_residues", "reference_compound"}


_FLEXIBLE_DOCKING_KEYS = {"enabled", "residues"}


_PROPERTY_FILTER_KEYS = {"enabled", "descriptors"}


_PROPERTY_FILTER_RANGE_KEYS = {"min", "max"}


_ADMET_PREDICTION_KEYS = {
    "enabled", "bbb", "hia", "herg",
    "pgp_inhibition", "cyp1a2", "cyp2c19", "cyp2c9", "cyp2d6", "cyp3a4",
    "ames", "dili",
}


_ADMET_ENDPOINT_KEYS = {"enabled", "probability_min", "probability_max"}


# `mode` is accepted under `admet_prediction`/`admet_filter` only, not
# `toxicity_filter` (which shares the validator).
#   hard -- reject on a violated threshold (default)
#   flag -- keep the compound; record the value and pass/fail
_ADMET_ENDPOINT_MODES = ("hard", "flag")
_ADMET_FILTER_ENDPOINT_KEYS = _ADMET_ENDPOINT_KEYS | {"mode"}


_ADMET_ENDPOINT_NAMES = (
    "bbb", "hia", "herg",
    "pgp_inhibition", "cyp1a2", "cyp2c19", "cyp2c9", "cyp2d6", "cyp3a4",
    "ames", "dili",
)


_DRUGLIKENESS_FILTER_KEYS = {"enabled", "qed"}


_STRUCTURAL_ALERT_FILTER_KEYS = {"enabled", "pains", "brenk", "nih", "zinc"}


_STRUCTURAL_ALERT_CATALOG_KEYS = {"enabled"}


_TOXICITY_FILTER_KEYS = {"enabled", "herg", "ames", "dili"}


_TOXICITY_ENDPOINT_NAMES = ("herg", "ames", "dili")


_ENGINE_RUNNER_OPTIONS = {
    "vina": {"exhaustiveness", "num_modes", "seed", "timeout", "vina_bin"},
    "smina": {"exhaustiveness", "num_modes", "seed", "timeout", "smina_bin"},
    "gnina": {"exhaustiveness", "num_modes", "seed", "cnn_scoring", "timeout", "gnina_bin"},
    "autodock4": {
        "ga_run", "ga_num_evals", "timeout",
        "autodock4_bin", "autogrid4_bin", "mk_prepare_receptor_bin",
    },
    "rdock": {"n_runs", "timeout", "rbcavity_bin", "rbdock_bin", "obabel_bin"},
}


_ALL_ENGINE_OPTIONS = set().union(*_ENGINE_RUNNER_OPTIONS.values())


_BINARY_OVERRIDE_OPTIONS = {
    "vina_bin", "smina_bin", "gnina_bin",
    "autodock4_bin", "autogrid4_bin", "mk_prepare_receptor_bin",
    "rbcavity_bin", "rbdock_bin", "obabel_bin",
}


_VALID_STRATEGIES = {STRATEGY_SINGLE, STRATEGY_LEXICOGRAPHIC,
                     STRATEGY_RANK_SUM, STRATEGY_WEIGHTED_RANK_SUM}


_MULTI_METRIC_STRATEGIES = {STRATEGY_LEXICOGRAPHIC, STRATEGY_RANK_SUM, STRATEGY_WEIGHTED_RANK_SUM}


_CURRENT_SCHEMA_VERSION = 2


_MIN_SUPPORTED_SCHEMA_VERSION = 1


_NEW_VOCABULARY_MIN_SCHEMA_VERSION = 2


def _validate_schema_version(meta: dict) -> int:
    """
    `meta.schema_version` (DD-052B-1): required whenever `meta:` is
    present at all, a plain YAML integer, no coercion. Fails fast on
    the first problem found -- missing, then wrong type, then out of
    the currently-supported range -- never accumulated.
    """

    if "schema_version" not in meta:
        raise WorkflowConfigError(
            "'meta.schema_version' is required when 'meta' is present. "
            "Expected: a YAML integer (e.g. 'schema_version: 1'). Received: missing."
        )

    value = meta["schema_version"]

    # bool is a subclass of int in Python -- `true`/`false` must not
    # silently pass an `isinstance(value, int)` check as version 1/0.
    if isinstance(value, bool) or not isinstance(value, int):
        raise WorkflowConfigError(
            "'meta.schema_version' must be a YAML integer, with no "
            "coercion from another type (a quoted string, a float, and "
            "null are all rejected, never parsed as a number). "
            f"Expected: int. Received: {value!r} ({type(value).__name__})."
        )

    if value > _CURRENT_SCHEMA_VERSION:
        raise WorkflowConfigError(
            f"'meta.schema_version' {value} is not supported by this "
            f"Dock2MD installation (current: {_CURRENT_SCHEMA_VERSION}). "
            "This workflow file requires a newer version of Dock2MD than "
            "the one installed."
        )

    if value < _MIN_SUPPORTED_SCHEMA_VERSION:
        raise WorkflowConfigError(
            f"'meta.schema_version' {value} is no longer supported "
            f"(minimum supported: {_MIN_SUPPORTED_SCHEMA_VERSION})."
        )

    return value


def _validate_admet_endpoint_block(
    endpoint_key: str, admet_prediction: dict, section_name: str = "admet_prediction",
) -> tuple[bool, Optional[float], Optional[float], str]:
    """
    DD-056C: validates ONE `admet_prediction` endpoint sub-block (e.g.
    'bbb', 'hia', 'herg') -- shared by every endpoint DD-056B/DD-056C
    ship today and every future one DD-056D adds, so a new endpoint is
    one call to this function (from `_ADMET_ENDPOINT_NAMES`) plus an
    `admet_backend.ADMET_ENDPOINT_COLUMNS` entry, never new validation
    logic. `probability_min`/`probability_max` are both optional, min
    must not exceed max -- no "exactly one" rule (DD-056C's own frozen
    decision, reusing property_filter's proven min/max language).

    Absent from `admet_prediction` entirely -> `(False, None, None,
    "hard")`, the "not configured" state; an absent block skips
    validation entirely, while a present-but-disabled block still gets
    its own keys checked.

    Returns `(enabled, probability_min, probability_max, mode)`.

    DD-163: `section_name` generalizes this beyond `admet_prediction`
    itself -- `toxicity_filter`'s herg/ames/dili sub-blocks reuse this
    exact function, reporting errors under their own section's path.

    Filter-upgrade U1: an optional `mode` (hard|flag, default hard) is
    accepted for `admet_prediction` endpoints only.
    """

    if endpoint_key not in admet_prediction:
        return False, None, None, "hard"

    path = f"{section_name}.{endpoint_key}"
    block = _require_mapping(path, admet_prediction[endpoint_key])
    allow_mode = section_name == "admet_prediction"
    _reject_unknown(
        path, block, _ADMET_FILTER_ENDPOINT_KEYS if allow_mode else _ADMET_ENDPOINT_KEYS,
    )
    if "enabled" not in block:
        raise WorkflowConfigError(
            f"'{path}.enabled' is required when '{path}' is present."
        )
    enabled = _require_bool(f"{path}.enabled", block["enabled"])

    mode = "hard"
    if "mode" in block:
        mode = block["mode"]
        if not isinstance(mode, str) or mode not in _ADMET_ENDPOINT_MODES:
            raise WorkflowConfigError(
                f"{path}.mode must be one of {list(_ADMET_ENDPOINT_MODES)}; got {mode!r}."
            )
    if not enabled:
        return False, None, None, "hard"

    if "probability_min" not in block and "probability_max" not in block:
        raise WorkflowConfigError(
            f"'{path}' must set at least one of 'probability_min'/"
            f"'probability_max' when {path}.enabled is true."
        )
    lo = (
        _require_probability(f"{path}.probability_min", block["probability_min"])
        if "probability_min" in block else None
    )
    hi = (
        _require_probability(f"{path}.probability_max", block["probability_max"])
        if "probability_max" in block else None
    )
    if lo is not None and hi is not None and lo > hi:
        raise WorkflowConfigError(
            f"{path}: probability_min ({lo}) must not exceed probability_max ({hi})."
        )
    return True, lo, hi, mode
