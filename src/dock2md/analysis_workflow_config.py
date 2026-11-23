"""
analysis_workflow_config.py

`dock2md interactions --config` -- the minimal YAML surface for
analyzing ALREADY-GENERATED docking output (DD-053 Part A), and the
shared strict pose-selection expression parser (DD-053 Part B).

Named for the CAPABILITY (analyzing pre-existing docking/complex
output), not the one command it serves today -- `interactions` is the
first, but `screen`/`fingerprint`/`compare` are the natural next
candidates should they ever grow a `--config` of their own (DD-053
Part A review). Keep every future "analysis" loader in this one
module rather than one file per command: they would otherwise
re-derive the same top-level-key/mapping/reject-unknown scaffolding
this file already has (`_require_mapping`/`_reject_unknown`), which is
exactly the kind of duplicated YAML loader this checkpoint asked to
avoid.

Deliberately separate from `workflow_config.py`'s `run`-scoped schema
(DD-049/DD-050/DD-052) -- a different command, a different pipeline
shape, a different config object (`InteractionsConfig`, unmodified),
and a different top-level YAML structure entirely. Nothing here
touches `run`'s streaming score gate, its absolute-threshold policy
(DD-024, frozen), or DD-050/DD-051 ranking semantics -- population-
aware selection (`top_percent`/`top_n`) is meaningful here specifically
BECAUSE this command reads a directory of already-complete docking
output, where the full candidate population is already known before
selection begins. That is never true for `run`'s per-candidate
streaming pipeline, which is exactly why this capability was never
added to `score_gate:` (see docs/DESIGN_DECISIONS.md DD-024/DD-053).

Reuses, never duplicates:
  * `InteractionsConfig` itself (`utils.py`) -- this module only
    translates YAML into the SAME dataclass `dock2md interactions`
    already builds from CLI flags; every scientific behavior is
    InteractionsEngine's, unchanged.
  * `_validate_score_selection_options` (`utils.py`) -- the existing,
    already-shared score_cutoff/top_percent/top_n mutual-exclusivity
    and range validation (already used by both InteractionsConfig and
    ScreenConfig's own `__post_init__`), not re-implemented here.
  * `parser.parse_pose_expression` -- the strict pose-selection
    grammar/policy itself (DD-053 Part B) lives in `parser.py`, next to
    `PoseSelector`/`parse_pose_token` (the same low-level "one token ->
    (start, end)" parse `PoseSelector.parse` itself now calls,
    extracted from it, behavior-preserving). Pose-expression syntax is
    a general parsing concern, not specific to this one YAML loader --
    a future `screen`/`fingerprint`/`compare` (or even `run`, should it
    ever grow a use for it) consumer calls the exact same function,
    never a re-derived copy. This module only wraps its plain
    `ValueError` into `AnalysisWorkflowConfigError` with this field's
    YAML path prefixed on, at the config-loading boundary -- the same
    pattern already used for `_validate_score_selection_options`. Once
    validated, the ORIGINAL expression string is passed through
    UNCHANGED into `InteractionsConfig.poses`, so real pose resolution
    against the actual docking file still goes through the exact same,
    unmodified `PoseSelector.parse` every other command uses.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any, Optional

from .template_placeholders import reject_placeholders
from .exceptions import Dock2MDError
from .parser import parse_pose_expression as _parse_pose_expression
from .ranking import KeyContact, KeyContactSet, RankingSpec
from .requirement_expression import AllOf, Expression, describe_expression
from .utils import InteractionsConfig, _validate_score_selection_options
#
# DD-166: ranking/requirements parsing reuses workflow_config.py's own
# private compile/build functions DIRECTLY (never a re-implementation,
# however "parallel") -- each is already a pure function of its
# arguments, with no RunConfig-specific state baked in, so importing
# them here is genuine reuse, not merely inspired-by. `WorkflowConfigError`
# is caught and re-raised as this module's own error type at each call
# site, exactly like `_validate_score_selection_options`'s ValueError
# already is, below.
#
from .workflow_config import (
    WorkflowConfigError,
    _BINDING_REQUIREMENTS_KEYS,
    _VALID_BINDING_REQUIREMENTS_MODES,
    _build_ranking,
    _compile_eligibility,
    _compile_essential_residue_predicates,
    _read_receptor_residue_index,
)


class AnalysisWorkflowConfigError(Dock2MDError):
    """A strict existing-docking-analysis `--config` parse/validation error (raised, never tolerated)."""


def _require_bool(field_name: str, value: Any) -> bool:
    """Strict YAML boolean check (DD-502): refuses strings like 'false' that bool() turns into True."""
    if not isinstance(value, bool):
        raise AnalysisWorkflowConfigError(
            f"'{field_name}' must be a boolean (true/false), got {value!r}."
        )
    return value


@dataclass
class InteractionsWorkflowConfig:
    """
    DD-166: the existing-docking analog of `workflow_config.WorkflowConfig`
    -- wraps the plain, CLI-flag-parity `InteractionsConfig` together with
    the ranking/requirements data only a `--config` workflow can supply
    (no CLI flag exists for either). Kept as a separate wrapper, not new
    fields on `InteractionsConfig` itself, because `InteractionsConfig`
    lives in `utils.py`, which `ranking.py` now imports (DD-166's
    `build_query_fingerprint` move needs `ChemistryBasis`) -- adding a
    `RankingSpec` field directly to `InteractionsConfig` would require
    `utils.py` to import `ranking.py` back, a circular import. Mirrors
    `RunConfig`/`WorkflowConfig`'s own existing split for exactly this
    reason, not a new pattern.

    Delegates unknown attribute access to `interactions_config`, so
    every existing `load_existing_docking_config(...).poses`-style
    caller (all 64 pre-DD-166 tests) keeps working unchanged -- this
    wrapper is additive, never a breaking return-type change.
    """

    interactions_config: InteractionsConfig
    ranking_spec: Optional[RankingSpec] = None
    eligibility_expression: Optional[Expression] = None
    eligibility_expression_text: Optional[str] = None
    key_contacts: Optional[KeyContactSet] = None
    essential_residues: Optional[KeyContactSet] = None
    binding_site: Optional[KeyContactSet] = None
    reference_fingerprint: Any = None  # InteractionFingerprint | None, kept loose (see WorkflowConfig's own)
    reference_fingerprint_source: Optional[str] = None
    final_ranking_csv: Optional[Path] = None

    def __getattr__(self, name: str) -> Any:
        return getattr(self.interactions_config, name)


# ==========================================================
# Part B: shared, strict pose-selection expression parser
# ==========================================================


def parse_pose_expression(path: str, expression: Any) -> tuple[int, ...]:
    """
    Path-aware wrapper around `parser.parse_pose_expression` (DD-053
    Part B) -- the strict pose-selection grammar/policy itself lives in
    `parser.py`, next to `PoseSelector`/`parse_pose_token`, since pose-
    expression syntax is a general parsing concern, not specific to
    this one YAML loader (a future `screen`/`fingerprint`/`compare`/
    `run` consumer calls the same shared function, never a re-derived
    copy). This wrapper's only job is the YAML-config-boundary concern:
    turn `parser.parse_pose_expression`'s plain `ValueError` into this
    module's own exception type, with this field's dotted YAML path
    prefixed onto the message -- the exact same boundary-wrapping
    pattern already used for `_validate_score_selection_options` below.

        pose: 1             -> (1,)
        pose: 1-3           -> (1, 2, 3)
        pose: 1,2,4         -> (1, 2, 4)
        pose: 1-3,7         -> (1, 2, 3, 7)
        pose: 1-3,5,8-10    -> (1, 2, 3, 5, 8, 9, 10)
    """

    try:
        return _parse_pose_expression(expression)
    except ValueError as exc:
        raise AnalysisWorkflowConfigError(f"'{path}': {exc}") from exc


# ==========================================================
# Part A: minimal existing-docking-analysis YAML loader
# ==========================================================

_TOP_LEVEL_KEYS = {
    "pose", "output", "selection",
    # DD-183 item 7 (restyled twice per review -- first to match `box:`'s
    # existing search-mode switch (workflow_standard.yaml), then to fold
    # 'receptor'/'ligand'/'ligand_dir' INTO the 'docking' mode itself,
    # since only that mode ever uses them: `complexes` needs no receptor
    # at all (each file already IS the complex -- PLIP reads it directly,
    # confirmed against interactions_engine.py's own
    # `_run_complex_directory`, never `self.config.receptor`), and
    # neither `complexes` nor `interactions_csv` does any ligand
    # resolution. Three real INPUT modes, each its own mapping with an
    # `enabled` flag -- `docking` (raw docking output, reconstructs then
    # PLIPs), `complexes` (already-reconstructed complexes, skips
    # reconstruction, still runs PLIP), `interactions_csv` (an already-
    # finished, schema-equivalent interactions.csv, skips reconstruction
    # AND PLIP entirely). Exactly one may have `enabled: true` -- see
    # `_parse_input_mode`. Not a bare scalar shape: the block itself is
    # always present and validated, only the ACTIVE mode's fields are
    # read, matching DD-178's "off is inert, not absent" convention
    # rather than a comment-in/comment-out one.
    "docking", "complexes", "interactions_csv",
    # `receptor` also stays valid at the TOP level, but only as an
    # optional fallback for a residue-referencing requirement/ranking
    # metric used alongside `complexes`/`interactions_csv` input (rare --
    # neither mode has its own receptor to offer). `docking` mode's own
    # receptor requirement is nested inside its block, never here.
    "receptor",
    # DD-166: engine/gnina_score, complex_generation, and identifier were
    # all already real, CLI-flag-only InteractionsConfig fields with no
    # YAML representation until this checkpoint -- see each one's own
    # comment below. `mode` is deliberately NOT added: InteractionsConfig
    # accepts only "md" (`utils.py` __post_init__ hard-rejects "auto"/
    # "visualization" for this command), so it is not a real configurable
    # choice here and would be a fake YAML switch.
    "engine", "gnina_score", "complex_generation", "identifier",
    # DD-166: a user-SUPPLIED input (a precomputed score manifest CSV),
    # like `ligand`/`ligand_dir` -- deliberately not under `output:`,
    # which is exclusively files Dock2MD writes.
    "scores_input",
    # DD-166: full ranking/requirements -- reachable ONLY through
    # --config (no CLI flag exists for either), reusing `ranking.py`'s/
    # `requirement_expression.py`'s/`workflow_config.py`'s own compile
    # functions unchanged (see imports above) -- never a second
    # implementation. Only reachable via the score-selection pre-pass
    # (`selection:`'s own code path); ranking.enabled implicitly routes
    # there even with no population `selection:` policy active, since
    # that pass is also where one ranking-representative pose per
    # compound is resolved (`_run_with_score_selection`).
    "ranking", "binding_requirements", "complex_requirements",
}
_OUTPUT_KEYS = {
    "interactions_csv",
    # DD-166: real, already-implemented `--keep-complexes`/
    # `--keep-plip-output`/`--scores-output`/`--run-manifest` retention/
    # provenance options -- CLI-only until this checkpoint. Unlike
    # `run`'s `output.keep_complexes` (a true/false/path tri-state, DD-131),
    # InteractionsConfig's fields are plain optional paths only -- no
    # `true` shortcut exists here, so the YAML shape matches that exactly
    # rather than copying `run`'s tri-state sugar.
    "keep_complexes", "keep_plip_output", "scores_output", "run_manifest",
    # DD-166: required exactly when 'ranking' is active -- same shape as
    # `run`'s own `output.final_ranking_csv`.
    "final_ranking_csv",
}
_SELECTION_KEYS = {
    # DD-183 (review follow-up): each criterion is its own `enabled:`
    # block, the same shape every other switch in this file uses -- not
    # "whichever of threshold/top_percent/top_n key happens to be
    # present". `unit` is shared (which population -- compound or pose --
    # the chosen criterion applies to), not per-criterion.
    "enabled", "score_threshold", "top_percent", "top_n", "unit",
}
# `score_threshold` names its value `threshold`; `top_percent`/`top_n`
# name theirs `value` -- distinct names because they mean different
# things (an absolute score vs. a fraction/count of the population),
# matching `run`'s own `score_gate.threshold` spelling for the former.
_SELECTION_CRITERION_VALUE_KEY = {
    "score_threshold": "threshold", "top_percent": "value", "top_n": "value",
}
_COMPLEX_GENERATION_KEYS = {"include_hetatm", "validate"}
_IDENTIFIER_KEYS = {"fetch_pubchem", "source"}
_INPUT_MODES = ("docking", "complexes", "interactions_csv")
# `docking` is the only mode that ever resolves a receptor or a ligand --
# see the `_TOP_LEVEL_KEYS` comment above for why.
_INPUT_MODE_KEYS = {
    "docking": {"enabled", "path", "receptor", "ligand", "ligand_dir"},
    # DD-276: `ligand_resname` names the ligand residue in each complex file
    # when PLIP finds several sites and automatic detection is ambiguous.
    "complexes": {"enabled", "path", "ligand_resname"},
    "interactions_csv": {"enabled", "path"},
}


_RUN_TRI_STATE_KEYS = frozenset({"output.keep_complexes"})


def _optional_path(name: str, value: Any) -> Optional[Path]:
    """
    A path-valued YAML key: a non-empty string is a path; null, an empty
    string and `false` mean "not set" (as they always did). Anything else --
    notably `true`, which `dock2md run` accepts for `output.keep_complexes`
    (a true/false/path tri-state, DD-131) -- is refused here by name, instead
    of reaching `Path(True)` and ending as a raw TypeError (issue #509).
    """

    if value is None or value == "" or value is False:
        return None
    if isinstance(value, str):
        return Path(value)
    hint = ""
    if value is True and name in _RUN_TRI_STATE_KEYS:
        hint = (
            " Unlike `dock2md run`, where `true` means a folder next to the "
            "results, this path takes only a path or null -- give the folder "
            "you want."
        )
    raise AnalysisWorkflowConfigError(
        f"{name} must be a path (a string) or null, got {value!r}.{hint}"
    )


def _require_mapping(section: str, value: Any) -> dict:
    if not isinstance(value, dict):
        raise AnalysisWorkflowConfigError(
            f"'{section}' must be a mapping, got {type(value).__name__}."
        )
    return value


def _reject_unknown(section: str, mapping: dict, allowed: set) -> None:
    unknown = set(mapping) - allowed
    if unknown:
        raise AnalysisWorkflowConfigError(
            f"Unknown key(s) {sorted(unknown)} in '{section}' section "
            f"(allowed: {sorted(allowed)})."
        )


def _parse_input_mode(document: dict) -> tuple[str, dict]:
    """
    DD-183 item 7 (restyled twice per review): `docking`/`complexes`/
    `interactions_csv` are each a real mapping with an `enabled` flag,
    the same shape `box:` (workflow_standard.yaml) and every DD-178
    ranking metric already use -- not three mutually-exclusive bare
    scalar keys. Exactly one may be enabled. `docking` additionally
    carries its own `receptor`/`ligand`/`ligand_dir` -- the only mode
    that ever needs them (see `_TOP_LEVEL_KEYS`'s comment).

    A block that is absent, or present with `enabled: false`, is inert:
    none of its fields are ever read or validated (DD-178's "off is
    unread, no obstacle to the run" rule) -- a disabled block's example
    values can be left as shipped, no need to comment them out or keep
    them valid. `enabled` defaults to `true` when a present block omits
    it, matching `ranking.enabled`/`binding_requirements.enabled`'s own
    default.

    Returns `(mode_name, block)` for exactly the one enabled mode --
    `block` is its raw, schema-checked mapping (still holding `enabled`/
    `path`, and for `docking`, `receptor`/`ligand`/`ligand_dir`).
    """

    enabled_modes: dict[str, dict] = {}
    for mode in _INPUT_MODES:
        if mode not in document:
            continue
        raw = _require_mapping(mode, document[mode])
        _reject_unknown(mode, raw, _INPUT_MODE_KEYS[mode])
        if not _require_bool(f"{mode}.enabled", raw.get("enabled", True)):
            continue
        if not raw.get("path"):
            raise AnalysisWorkflowConfigError(f"'{mode}' is enabled but has no 'path'.")
        enabled_modes[mode] = raw

    if len(enabled_modes) != 1:
        raise AnalysisWorkflowConfigError(
            "workflow requires exactly one of 'docking'/'complexes'/"
            f"'interactions_csv' to have enabled: true, got "
            f"{len(enabled_modes)}."
        )
    return next(iter(enabled_modes.items()))


def load_existing_docking_config(
    path: Path, *, cli_overrides: Optional[dict] = None
) -> InteractionsWorkflowConfig:
    """
    Parse and validate a minimal existing-docking-analysis workflow
    (DD-053 Part A) into a real `InteractionsConfig` -- the exact same
    config object `dock2md interactions`'s CLI flags already build.
    No new scientific behavior is introduced; this is purely a YAML
    translation layer.

    `pose: 1` (the default, when `pose:` is omitted entirely) means:
    analyze the docking engine's FIRST-RANKED pose -- i.e. whichever
    pose that engine's own real output ranks/orders as pose 1. Dock2MD
    never determines which pose is biologically "best"; it only
    follows the docking engine's own ranking, unchanged, exactly as
    every other Dock2MD command's `--pose 1` default already does.

    v1/minimum-architecture scope, deliberately: `cli_overrides` is
    only used for `overwrite`/`quiet` (flags that make sense to combine
    with `--config` regardless); every other field comes from the YAML
    alone -- a full CLI > YAML per-scalar precedence merge (the shape
    `run --config` grew under DD-051) is a natural future enhancement,
    not required for this checkpoint's minimum architecture.

    Example (see docs/USAGE.md for the full reference)::

        docking:
          enabled: true
          receptor: receptor.pdbqt
          path: docking_dir/
          ligand_dir: ligands/
        pose: 1-3
        output:
          interactions_csv: out/interactions.csv
        selection:
          top_percent:
            enabled: true
            value: 20
          unit: compound
    """

    try:
        import yaml
    except ImportError as exc:  # pragma: no cover - dependency wiring
        raise AnalysisWorkflowConfigError(
            "PyYAML is required for --config workflows (pip install pyyaml)."
        ) from exc

    cli_overrides = cli_overrides or {}
    path = Path(path)
    if not path.exists():
        raise AnalysisWorkflowConfigError(f"Config '{path}' does not exist.")
    if path.is_dir():
        raise AnalysisWorkflowConfigError(
            f"Config path '{path}' is a directory, not a YAML file."
        )

    try:
        with path.open("r", encoding="utf-8") as handle:
            document = yaml.safe_load(handle)
    except (OSError, UnicodeDecodeError) as exc:
        raise AnalysisWorkflowConfigError(f"Could not read config '{path}': {exc}") from exc
    except yaml.YAMLError as exc:
        raise AnalysisWorkflowConfigError(f"Could not read YAML in '{path}': {exc}") from exc

    document = _require_mapping("workflow", document or {})
    # Ahead of residue-format validation, so an unedited template reports
    # "replace this placeholder" rather than "malformed residue selector".
    reject_placeholders(document, source=str(path))
    _reject_unknown("workflow", document, _TOP_LEVEL_KEYS)

    # DD-183 item 7: exactly one enabled input mode -- `docking` carries
    # its own receptor/ligand/ligand_dir (the only mode that uses any of
    # them); the other two get 'receptor' only from the optional
    # top-level fallback (a residue-referencing requirement/ranking
    # metric used alongside them).
    mode_name, mode_block = _parse_input_mode(document)
    docking = mode_block["path"] if mode_name == "docking" else None
    complex_directory = mode_block["path"] if mode_name == "complexes" else None
    complex_ligand_resname = mode_block.get("ligand_resname") if mode_name == "complexes" else None
    if complex_ligand_resname is not None and (
        not isinstance(complex_ligand_resname, str) or not complex_ligand_resname.strip()
    ):
        raise AnalysisWorkflowConfigError(
            "'complexes.ligand_resname' must be a non-empty residue name, "
            f"got {complex_ligand_resname!r}."
        )
    interactions_csv_input = mode_block["path"] if mode_name == "interactions_csv" else None

    if mode_name == "docking":
        receptor = mode_block.get("receptor")
        ligand = mode_block.get("ligand")
        ligand_dir = mode_block.get("ligand_dir")
    else:
        receptor = document.get("receptor")
        ligand = None
        ligand_dir = None

    if ligand and ligand_dir:
        raise AnalysisWorkflowConfigError(
            "'ligand' and 'ligand_dir' are mutually exclusive -- specify "
            "exactly one."
        )
    if mode_name == "docking" and not receptor:
        raise AnalysisWorkflowConfigError(
            "'docking' is enabled but has no 'receptor' -- PLIP needs it "
            "to reconstruct against."
        )
    if mode_name == "complexes" and "ranking" in document:
        raise AnalysisWorkflowConfigError(
            "'ranking' cannot be combined with 'complexes' -- an "
            "already-built complex carries no docking score, so ranking "
            "metrics (docking_score and every GNINA-only term) have no data "
            "source in this input mode. Use 'docking' or 'interactions_csv' "
            "(the latter carries whatever score the original interactions.csv "
            "recorded) if ranking is needed."
        )

    # pose: 1 (or omitted entirely) means the docking engine's own
    # first-ranked pose -- never described as "the best pose" (Dock2MD
    # follows the engine's ranking; it does not judge biological merit).
    poses = "1"
    if "pose" in document:
        parse_pose_expression("pose", document["pose"])  # validate; original string reused below
        poses = str(document["pose"]).strip()

    output = _require_mapping("output", document.get("output") or {})
    _reject_unknown("output", output, _OUTPUT_KEYS)
    interactions_csv = output.get("interactions_csv")
    if not interactions_csv:
        raise AnalysisWorkflowConfigError("output.interactions_csv is required.")
    keep_complexes = output.get("keep_complexes")
    keep_plip_output = output.get("keep_plip_output")
    scores_output = output.get("scores_output")
    run_manifest = output.get("run_manifest")

    # DD-166: complex_generation -- include_hetatm/validate, the same
    # two real reconstruction-tuning fields `run`'s
    # `complex_generation.reconstruction` exposes, grouped the same way
    # for visual-family consistency. No `enabled`/`poses_per_compound`/
    # `score_gate` here -- neither has a real corresponding capability
    # on this path (pose selection stays the separate, top-level `pose:`
    # field; there is no streaming score gate to group alongside it).
    include_hetatm = None
    validate_complex = None
    if "complex_generation" in document:
        complex_generation = _require_mapping(
            "complex_generation", document["complex_generation"],
        )
        _reject_unknown(
            "complex_generation", complex_generation, _COMPLEX_GENERATION_KEYS,
        )
        if "include_hetatm" in complex_generation:
            include_hetatm = _require_bool(
                "complex_generation.include_hetatm", complex_generation["include_hetatm"],
            )
        if "validate" in complex_generation:
            validate_complex = _require_bool(
                "complex_generation.validate", complex_generation["validate"],
            )

    # DD-166: identifier resolution -- fetch_pubchem/source, both
    # already-real, independent InteractionsConfig fields (neither
    # requires the other).
    fetch_pubchem = None
    identifier_source = None
    if "identifier" in document:
        identifier = _require_mapping("identifier", document["identifier"])
        _reject_unknown("identifier", identifier, _IDENTIFIER_KEYS)
        if "fetch_pubchem" in identifier:
            fetch_pubchem = _require_bool(
                "identifier.fetch_pubchem", identifier["fetch_pubchem"],
            )
        if "source" in identifier:
            identifier_source = identifier["source"]

    score_cutoff = None
    top_percent = None
    top_n = None
    selection_unit = "compound"
    if "selection" in document:
        selection = _require_mapping("selection", document["selection"])
        _reject_unknown("selection", selection, _SELECTION_KEYS)
        selection_enabled = _require_bool("selection.enabled", selection.get("enabled", True))
        if selection_enabled:
            # DD-183 (review follow-up): each criterion is its own real,
            # always-present `enabled:` block -- not "whichever of
            # threshold/top_percent/top_n key happens to be present" --
            # matching the `docking`/`complexes`/`interactions_csv` input
            # modes' own shape. A criterion absent from the document is
            # simply not a candidate; one present with `enabled: false`
            # is inert (DD-178's rule), same as those input-mode blocks.
            active: list[str] = []
            for name, value_key in _SELECTION_CRITERION_VALUE_KEY.items():
                if name not in selection:
                    continue
                raw = _require_mapping(f"selection.{name}", selection[name])
                _reject_unknown(f"selection.{name}", raw, {"enabled", value_key})
                if not _require_bool(f"selection.{name}.enabled", raw.get("enabled", True)):
                    continue
                if value_key not in raw:
                    raise AnalysisWorkflowConfigError(
                        f"'selection.{name}' is enabled but has no '{value_key}'."
                    )
                active.append(name)
                if name == "score_threshold":
                    score_cutoff = raw[value_key]
                elif name == "top_percent":
                    top_percent = raw[value_key]
                elif name == "top_n":
                    top_n = raw[value_key]
            if len(active) > 1:
                raise AnalysisWorkflowConfigError(
                    f"'selection' criteria {sorted(active)} are mutually "
                    "exclusive -- at most one of 'score_threshold'/"
                    "'top_percent'/'top_n' may have enabled: true."
                )
            selection_unit = selection.get("unit", "compound")

    # Reuses the EXISTING, already-shared validator (utils.py) -- the
    # identical mutual-exclusivity/range rules InteractionsConfig and
    # ScreenConfig already enforce, not re-implemented here. It raises
    # a plain ValueError (its own established convention); wrapped here
    # so every error out of THIS loader is one consistent type, exactly
    # like `workflow_config.load_workflow_config` wraps RunConfig's
    # ValueError as WorkflowConfigError. This is also, deliberately, the
    # ONLY place `run`'s streaming pipeline and this loader share any
    # code at all -- a validation RULE (mutual exclusivity/ranges), not
    # a policy or a pipeline stage; `score_gate`'s absolute-threshold-
    # only policy (DD-024) is untouched and never reachable from here.
    try:
        _validate_score_selection_options(
            score_cutoff=score_cutoff, top_percent=top_percent, top_n=top_n,
            selection_unit=selection_unit,
        )
    except ValueError as exc:
        raise AnalysisWorkflowConfigError(f"'selection': {exc}") from exc

    scores_input = document.get("scores_input")
    engine_value = document.get("engine", "vina")

    # DD-166: binding_requirements/complex_requirements -- reuses
    # workflow_config.py's own compile functions unchanged (imported
    # above). Only the new-vocabulary sections apply here (this loader
    # never had an 'eligibility' spelling to preserve); the same
    # "at most one active" coexistence rule DD-165 established.
    eligibility_expression = None
    eligibility_expression_text = None
    essential_residues = None
    residue_index: Optional[dict] = None

    def _residue_index() -> dict:
        nonlocal residue_index
        if residue_index is None:
            if not receptor:
                # DD-183 item 7: 'interactions_csv' input can omit
                # 'receptor' entirely (no analysis runs), but a
                # residue-referencing requirement/ranking metric still
                # needs one to resolve chain-qualified residues against.
                raise AnalysisWorkflowConfigError(
                    "a residue-referencing requirement/ranking metric needs "
                    "'receptor' to resolve residues against, but no "
                    "'receptor' was given (only valid to omit alongside "
                    "'interactions_csv' input with no residue-based metric)."
                )
            residue_index = _read_receptor_residue_index(Path(receptor))
        return residue_index

    _binding_present = "binding_requirements" in document
    _complex_present = "complex_requirements" in document
    _binding_active = _binding_present and (
        _require_bool("binding_requirements.enabled", document["binding_requirements"].get("enabled", True))
        if isinstance(document["binding_requirements"], dict) else True
    )
    _complex_active = _complex_present and (
        _require_bool("complex_requirements.enabled", document["complex_requirements"].get("enabled", True))
        if isinstance(document["complex_requirements"], dict) else True
    )
    if _binding_active and _complex_active:
        raise AnalysisWorkflowConfigError(
            "'binding_requirements' and 'complex_requirements' are "
            "alternative spellings of the same section -- at most one "
            "may be ENABLED in the same document."
        )

    try:
        if _binding_active:
            binding_doc = _require_mapping("binding_requirements", document["binding_requirements"])
            _reject_unknown("binding_requirements", binding_doc, _BINDING_REQUIREMENTS_KEYS)
            mode = binding_doc.get("mode", "filter")
            if mode not in _VALID_BINDING_REQUIREMENTS_MODES:
                raise AnalysisWorkflowConfigError(
                    "'binding_requirements.mode' must be one of "
                    f"{sorted(_VALID_BINDING_REQUIREMENTS_MODES)}, got {mode!r}."
                )
            binding_compile_doc = {
                k: v for k, v in binding_doc.items() if k not in ("enabled", "mode")
            }
            predicates = _compile_essential_residue_predicates(binding_compile_doc, _residue_index())
            if mode == "filter":
                eligibility_expression = AllOf(predicates)
                eligibility_expression_text = describe_expression(eligibility_expression)
            else:
                essential_residues = KeyContactSet(
                    contacts=tuple(KeyContact(predicate=p, weight=1.0) for p in predicates)
                )
        elif _complex_active:
            complex_doc = _require_mapping("complex_requirements", document["complex_requirements"])
            complex_compile_doc = {k: v for k, v in complex_doc.items() if k != "enabled"}
            eligibility_expression = _compile_eligibility(
                complex_compile_doc, _residue_index(), section="complex_requirements",
                interaction_key="interaction",
            )
            eligibility_expression_text = describe_expression(eligibility_expression)
    except WorkflowConfigError as exc:
        raise AnalysisWorkflowConfigError(str(exc)) from exc

    # DD-166: ranking -- reuses workflow_config.py's own `_build_ranking`
    # unchanged (imported above). Reachable ONLY through the score-
    # selection pre-pass (`InteractionsEngine._run_with_score_selection`);
    # `ranking.enabled` routes there even with no `selection:` policy
    # active (see `interactions_engine.py`'s dispatch).
    ranking_spec = None
    key_contacts = None
    key_contacts_text = None
    reference_fp = None
    reference_source = None
    binding_site = None
    binding_site_text = None
    if "ranking" in document:
        ranking_doc = _require_mapping("ranking", document["ranking"])
        ranking_enabled = _require_bool("ranking.enabled", ranking_doc.get("enabled", True))
        if ranking_enabled:
            ranking_compile = {k: v for k, v in ranking_doc.items() if k != "enabled"}
            try:
                (ranking_spec, key_contacts, key_contacts_text,
                 reference_fp, reference_source, binding_site, binding_site_text,
                 _vocabulary, _deprecation_warnings) = _build_ranking(
                    ranking_compile, str(engine_value), True, _residue_index(),
                    essential_residues=essential_residues,
                )
            except WorkflowConfigError as exc:
                raise AnalysisWorkflowConfigError(str(exc)) from exc

    final_ranking_csv = output.get("final_ranking_csv")
    if ranking_spec is not None and not final_ranking_csv:
        raise AnalysisWorkflowConfigError(
            "a 'ranking' section requires output.final_ranking_csv."
        )

    config_kwargs = dict(
        receptor=_optional_path("receptor", receptor),
        docking=_optional_path("docking.path", docking),
        complex_directory=_optional_path("complexes.path", complex_directory),
        complex_ligand_resname=complex_ligand_resname,
        interactions_csv_input=_optional_path("interactions_csv.path", interactions_csv_input),
        csv_output=_optional_path("output.interactions_csv", interactions_csv),
        ligand=_optional_path("ligand", ligand),
        ligand_dir=_optional_path("ligand_dir", ligand_dir),
        poses=poses,
        score_cutoff=score_cutoff,
        top_percent=top_percent,
        top_n=top_n,
        selection_unit=selection_unit,
        overwrite=bool(cli_overrides.get("overwrite", False)),
        overwrite_manifest=bool(cli_overrides.get("overwrite_manifest", False)),
        quiet=bool(cli_overrides.get("quiet", False)),
        scores_input=_optional_path("scores_input", scores_input),
        scores_output=_optional_path("output.scores_output", scores_output),
        keep_complexes=_optional_path("output.keep_complexes", keep_complexes),
        keep_plip_output=_optional_path("output.keep_plip_output", keep_plip_output),
        run_manifest=_optional_path("output.run_manifest", run_manifest),
    )
    if "engine" in document:
        config_kwargs["engine"] = document["engine"]
    if "gnina_score" in document:
        config_kwargs["gnina_score"] = document["gnina_score"]
    if include_hetatm is not None:
        config_kwargs["include_hetatm"] = include_hetatm
    if validate_complex is not None:
        config_kwargs["validate"] = validate_complex
    if fetch_pubchem is not None:
        config_kwargs["fetch_pubchem"] = fetch_pubchem
    if identifier_source is not None:
        config_kwargs["identifier_source"] = identifier_source

    try:
        interactions_config = InteractionsConfig(**config_kwargs)
    except ValueError as exc:
        raise AnalysisWorkflowConfigError(f"Invalid configuration: {exc}") from exc

    return InteractionsWorkflowConfig(
        interactions_config=interactions_config,
        ranking_spec=ranking_spec,
        eligibility_expression=eligibility_expression,
        eligibility_expression_text=eligibility_expression_text,
        key_contacts=key_contacts,
        essential_residues=essential_residues,
        binding_site=binding_site,
        reference_fingerprint=reference_fp,
        reference_fingerprint_source=reference_source,
        final_ranking_csv=_optional_path("output.final_ranking_csv", final_ranking_csv),
    )
