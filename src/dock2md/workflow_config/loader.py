"""dock2md.workflow_config.loader -- extracted from workflow_config.py (mechanical split, no logic change)."""

from __future__ import annotations

from ..ranking import (ALL_METRICS, GNINA_ONLY_METRICS, INTERACTION_DERIVED_METRICS, METRIC_BINDING_SITE_COVERAGE, METRIC_ESSENTIAL_RESIDUE_SATISFACTION, METRIC_FINGERPRINT_SIMILARITY, METRIC_KEY_CONTACT_SATISFACTION, POSE_SELECTABLE_METRICS, STRATEGY_LEXICOGRAPHIC, STRATEGY_RANK_SUM, STRATEGY_SINGLE, STRATEGY_WEIGHTED_RANK_SUM, GEOMETRY_OFF, WEIGHT_SUM_TOLERANCE, GeometryScoring, KeyContact, KeyContactSet, RankingSpec)
from ..requirement_expression import AllOf, AnyOf, ExactFeaturePredicate, Expression, ResidueEngagementPredicate
from ..run_manifest import build_effective_configuration
from ..template_placeholders import reject_placeholders
from ..utils import RunConfig
from ..validation import refuse_dock_poses_per_compound, require_positive_int, require_resume_mode, validate_exclusive_box_modes
from pathlib import Path
from typing import Any, Optional

from .box import _resolve_box
from .filter_config_merge import _merge_complex_generation_section, _merge_filter_config
from .filters import parse_filter_sections
from .primitives import _reject_unknown, _require_bool, _require_int, _require_mapping, _require_number, _require_optional_mapping, _require_string
from .ranking import _build_ranking
from .residues import _compile_eligibility, _compile_essential_residue_predicates, _read_receptor_residue_index, _resolve_residue_key, resolve_autobox_residues
from .retention import RETENTION_SUBDIRS, _resolve_ligand_structures, _resolve_retention
from .schema import _ALL_ENGINE_OPTIONS, _BINARY_OVERRIDE_OPTIONS, _BINDING_REQUIREMENTS_KEYS, _COMPLEX_RECONSTRUCTION_KEYS, _DOCKING_KEYS, _ENGINE_RUNNER_OPTIONS, _EXECUTION_KEYS, _FLEXIBLE_DOCKING_KEYS, _INTERACTIONS_KEYS, _LIGAND_PREPARATION_KEYS, _META_KEYS, _NEW_VOCABULARY_INTERACTION_KEY, _NEW_VOCABULARY_MIN_SCHEMA_VERSION, _OUTPUT_KEYS, _RECEPTOR_ASSEMBLY_KEYS, _SCORE_GATE_KEYS, _TOP_LEVEL_KEYS, _VALID_BINDING_REQUIREMENTS_MODES, _validate_schema_version
from .types import WorkflowConfig, WorkflowConfigError


def load_workflow_config(
    path: Path, *, cli_overrides: Optional[dict] = None,
    filter_config: Optional[Path] = None,
) -> WorkflowConfig:
    """
    Parse and hard-validate a master workflow YAML into a `WorkflowConfig`.

    `cli_overrides` carries explicitly-passed CLI scalars for the
    CLI > YAML > native > defaults precedence (box definitions excepted --
    a CLI box plus a YAML box is a hard conflict, never a precedence
    merge).

    `filter_config` (DD-160) is an optional second YAML supplying
    'property_filter'/'admet_filter' out-of-line, under 'physicochemical'/
    'admet'. Merged into `document` before any filtering keys are read,
    so everything below this point behaves identically whether those
    sections came from `path` or from `filter_config`.
    """

    try:
        import yaml
    except ImportError as exc:  # pragma: no cover - dependency wiring
        raise WorkflowConfigError(
            "PyYAML is required for --config workflows (pip install pyyaml)."
        ) from exc

    cli_overrides = cli_overrides or {}
    path = Path(path)
    if not path.exists():
        raise WorkflowConfigError(f"Workflow config '{path}' does not exist.")
    if path.is_dir():
        raise WorkflowConfigError(
            f"Workflow config path '{path}' is a directory, not a YAML file."
        )

    try:
        with path.open("r", encoding="utf-8") as handle:
            document = yaml.safe_load(handle)
    except (OSError, UnicodeDecodeError) as exc:
        raise WorkflowConfigError(f"Could not read workflow config '{path}': {exc}") from exc
    except yaml.YAMLError as exc:
        raise WorkflowConfigError(f"Invalid YAML in '{path}': {exc}") from exc

    document = _require_mapping("workflow", document or {})
    # Before ANY validation or execution: an unedited shipped template must
    # cost a second, not a docking run.
    reject_placeholders(document, source=str(path))
    _reject_unknown("workflow", document, _TOP_LEVEL_KEYS)
    document = _merge_complex_generation_section(document)

    if filter_config is not None:
        document = _merge_filter_config(document, Path(filter_config))

    # ---- meta (OPTIONAL; DD-052B-1) ----
    # Presence-checked ("meta" in document), never `document.get("meta")
    # or {}` -- an explicit `meta: null` must fail the mapping-type
    # check below, not be silently treated the same as `meta:` being
    # absent entirely.
    schema_version: Optional[int] = None
    if "meta" in document:
        meta = _require_mapping("meta", document["meta"])
        _reject_unknown("meta", meta, _META_KEYS)
        schema_version = _validate_schema_version(meta)

    # ---- receptor / ligands ----
    receptor = cli_overrides.get("receptor") or document.get("receptor")
    ligands = cli_overrides.get("ligands") or document.get("ligands")
    if not receptor:
        raise WorkflowConfigError("workflow requires 'receptor'.")
    if not isinstance(receptor, (str, Path)):
        raise WorkflowConfigError(
            f"workflow 'receptor' must be a path string, got {type(receptor).__name__}."
        )
    if not ligands:
        raise WorkflowConfigError("workflow requires 'ligands'.")
    if not isinstance(ligands, (str, Path)):
        raise WorkflowConfigError(
            f"workflow 'ligands' must be a path or SMILES string, got {type(ligands).__name__}."
        )
    receptor = Path(receptor)

    # ---- output ----
    output = _require_optional_mapping(document, "output")
    _reject_unknown("output", output, _OUTPUT_KEYS)
    from .primitives import _require_path_value

    interactions_csv = cli_overrides.get("csv_output")
    if interactions_csv is None:
        if "interactions_csv" not in output or output["interactions_csv"] is None or output["interactions_csv"] == "":
            raise WorkflowConfigError("output.interactions_csv is required.")
        interactions_csv = _require_path_value("output.interactions_csv", output["interactions_csv"])
    final_ranking_csv = output.get("final_ranking_csv")
    if final_ranking_csv is not None:
        final_ranking_csv = _require_path_value("output.final_ranking_csv", final_ranking_csv)
    if "run_manifest" not in output or output["run_manifest"] is None:
        resolved_run_manifest = True
    elif isinstance(output["run_manifest"], bool):
        resolved_run_manifest = output["run_manifest"]
    else:
        resolved_run_manifest = _require_path_value("output.run_manifest", output["run_manifest"])
    # DD-052C: same shape/rigor as final_ranking_csv/run_manifest above
    # (a bare optional path, no type-strictness beyond what those
    # sibling fields already get -- Path() applied where used below).
    yaml_keep_complexes = output.get("keep_complexes")
    yaml_keep_raw_docking_output = output.get("keep_raw_docking_output")
    yaml_keep_prepared_inputs = output.get("keep_prepared_inputs")
    yaml_keep_ligand_structures = output.get("keep_ligand_structures")

    # ---- docking ----
    docking = _require_optional_mapping(document, "docking")
    _reject_unknown("docking", docking, _DOCKING_KEYS)
    # Normalised like `RunConfig` does (strip, lower-case): `engine: Vina` has always run as vina, and
    # the engine-specific checks below compare against lower-case names.
    engine = str(cli_overrides.get("engine") or docking.get("engine", "vina")).strip().lower()

    # An engine name the package does not know is refused first, by name:
    # otherwise the option check below reports it as "valid: []", which
    # points at the options rather than the misspelt engine.
    if engine not in _ENGINE_RUNNER_OPTIONS:
        raise WorkflowConfigError(
            f"Unknown docking engine '{engine}'. "
            f"Known engines: {', '.join(sorted(_ENGINE_RUNNER_OPTIONS))}."
        )

    # engine-specific option legality (wrong-engine options -> hard error)
    used_engine_options = set(docking) & _ALL_ENGINE_OPTIONS
    allowed_for_engine = _ENGINE_RUNNER_OPTIONS.get(engine, set())
    wrong = used_engine_options - allowed_for_engine
    if wrong:
        raise WorkflowConfigError(
            f"Option(s) {sorted(wrong)} are not valid for engine '{engine}' "
            f"(valid: {sorted(allowed_for_engine)})."
        )
    if "gnina_score" in docking and engine != "gnina":
        raise WorkflowConfigError(
            f"'gnina_score' is only valid for engine 'gnina', not '{engine}'."
        )

    runner_kwargs = {opt: docking[opt] for opt in used_engine_options}
    if "timeout" in runner_kwargs:
        # DD-058B: unlike the engine tuning knobs above (formatted as
        # plain CLI-argument strings, never validated here), 'timeout'
        # is fed directly into `subprocess.run(timeout=...)` -- a wrong
        # type there raises a raw TypeError deep inside a runner instead
        # of a clean WorkflowConfigError at load time, so it gets the
        # same strict-number rigor as box/threshold values.
        timeout_value = _require_number("docking.timeout", runner_kwargs["timeout"])
        if timeout_value <= 0:
            raise WorkflowConfigError(
                f"'docking.timeout' must be a positive number of seconds, got {timeout_value!r}."
            )
        runner_kwargs["timeout"] = timeout_value
    if "seed" in runner_kwargs:
        # Issue #429: the engine's own random seed. Fed to `--seed` as an
        # integer, so a wrong type or a value the engine cannot take is
        # refused here, not as a raw engine error per ligand.
        seed_value = _require_int("docking.seed", runner_kwargs["seed"])
        if not 0 <= seed_value <= 2**31 - 1:
            raise WorkflowConfigError(
                f"'docking.seed' must be an integer from 0 to {2**31 - 1}, got {seed_value!r}."
            )
        runner_kwargs["seed"] = seed_value
    for bin_key in _BINARY_OVERRIDE_OPTIONS & set(runner_kwargs):
        # DD-060B: same rigor as 'timeout' just above -- a wrong-type
        # value here reaches Path(override) inside resolve_binary() and
        # raises a raw TypeError instead of a clean WorkflowConfigError.
        runner_kwargs[bin_key] = _require_string(f"docking.{bin_key}", runner_kwargs[bin_key])
    for int_knob in ("exhaustiveness", "num_modes", "ga_run", "ga_num_evals", "n_runs"):
        if int_knob in runner_kwargs:
            val = _require_int(f"docking.{int_knob}", runner_kwargs[int_knob])
            if val < 1:
                raise WorkflowConfigError(
                    f"'docking.{int_knob}' must be a positive integer (>= 1), got {val!r}."
                )
            runner_kwargs[int_knob] = val
    if "cnn_scoring" in runner_kwargs:
        cnn_mode = _require_string("docking.cnn_scoring", runner_kwargs["cnn_scoring"]).strip().lower()
        valid_cnn_modes = ("none", "rescore", "refinement", "metrorescore", "metrorefine", "all")
        if cnn_mode not in valid_cnn_modes:
            raise WorkflowConfigError(
                f"'docking.cnn_scoring' must be one of {', '.join(valid_cnn_modes)}, got {runner_kwargs['cnn_scoring']!r}."
            )
        runner_kwargs["cnn_scoring"] = cnn_mode

    box_kwargs = _resolve_box(docking, cli_overrides)

    # ---- score gate (DD-024) ----
    # Presence-checked, not `document.get("score_gate")` -- that alone
    # cannot tell "score_gate absent" from "score_gate: null" apart
    # (both would return None); an explicit null must fail the mapping
    # type check immediately, not be silently treated as "no gate"
    # (DD-052B-2).
    #
    # DD-052C: `enabled: false` behaves EXACTLY as if the whole section
    # were absent, regardless of whether 'threshold' is also present --
    # an explicit, non-destructive alternative to deleting the section,
    # never evaluated as a separate/competing policy from removal.
    # CLI --score-threshold still wins over a disabled section, exactly
    # like it already wins over an absent one (CLI > YAML, unchanged).
    score_gate = None
    score_gate_enabled = True
    if "score_gate" in document:
        score_gate = _require_mapping("score_gate", document["score_gate"])
        _reject_unknown("score_gate", score_gate, _SCORE_GATE_KEYS)
        score_gate_enabled = (
            _require_bool("score_gate.enabled", score_gate["enabled"])
            if "enabled" in score_gate else True
        )
    threshold = cli_overrides.get("score_threshold")
    if (threshold is None and score_gate is not None and score_gate_enabled
            and "threshold" in score_gate):
        threshold = _require_number("score_gate.threshold", score_gate["threshold"])
    explicit_threshold = threshold  # None when no gate threshold was given (CLI or YAML)
    if threshold is None:
        # No active gate (section absent, disabled, or present without
        # 'threshold') -> a permissive threshold that passes every pose
        # for this engine's native direction (never silently drops).
        threshold = _permissive_threshold(
            engine, cli_overrides.get("gnina_score") or docking.get("gnina_score", "cnnscore"),
        )

    # ---- interactions toggle ----
    # Same presence-checking discipline as score_gate above --
    # `interactions: null` must fail the mapping type check, never be
    # silently treated as "interactions absent" (DD-052B-2).
    interactions_enabled = True
    poses_per_compound = 1
    poses_label = None  # where the value came from, for error messages
    if "interactions" in document:
        interactions_section = _require_mapping("interactions", document["interactions"])
        _reject_unknown("interactions", interactions_section, _INTERACTIONS_KEYS)
        interactions_enabled = (
            _require_bool("interactions.enabled", interactions_section["enabled"])
            if "enabled" in interactions_section else True
        )
        if "poses_per_compound" in interactions_section:
            poses_per_compound = _require_int(
                "interactions.poses_per_compound",
                interactions_section["poses_per_compound"],
            )
            poses_label = "interactions.poses_per_compound"
    # F-6 (colab FINDINGS): --poses-per-compound was collected into
    # cli_overrides but never applied. CLI over YAML, same rules below.
    if cli_overrides.get("poses_per_compound") is not None:
        poses_per_compound = cli_overrides["poses_per_compound"]
        poses_label = "--poses-per-compound"
    if poses_label is not None:
        #
        # DD-134: the RULE lives in validation.require_positive_int,
        # shared with RunConfig -- same delegation as
        # execution.workers below, only the error TYPE translated.
        #
        try:
            require_positive_int(f"'{poses_label}'", poses_per_compound, allow_none=False)
        except ValueError as exc:
            raise WorkflowConfigError(str(exc)) from exc
        #
        # DD-134: analyzing N poses while interaction detection is
        # switched off is a contradiction, not a no-op -- refused
        # here for the same reason eligibility/binding_requirements
        # and the interaction-derived ranking metrics are.
        #
        if not interactions_enabled and poses_per_compound != 1:
            raise WorkflowConfigError(
                f"{poses_label} requests analysis of "
                f"{poses_per_compound} poses per compound, but "
                "interactions.enabled is false -- no pose would be "
                "analyzed at all. Enable interaction detection, or "
                f"remove {poses_label}."
            )
        # F-6: `dock` analyzes no pose at all, so an explicit
        # --poses-per-compound > 1 there is the same contradiction.
        if cli_overrides.get("dock_only") and poses_label == "--poses-per-compound":
            try:
                refuse_dock_poses_per_compound(poses_per_compound)
            except ValueError as exc:
                raise WorkflowConfigError(str(exc)) from exc

    # ---- execution (DD-058D) ----
    # First key populated under DD-052's reserved `execution:` namespace
    # ("how the pipeline runs, not what it computes"). Same presence-
    # checking discipline as score_gate/interactions above -- `execution:
    # null` must fail the mapping-type check, never be silently treated
    # as "execution absent".
    workers = 1
    yaml_resume = None
    if "execution" in document:
        execution_section = _require_mapping("execution", document["execution"])
        _reject_unknown("execution", execution_section, _EXECUTION_KEYS)
        if "workers" in execution_section:
            workers = _require_int("execution.workers", execution_section["workers"])
            #
            # DD-132: the RULE lives in validation.require_positive_int, shared
            # with RunConfig. Only the error TYPE is translated here -- the
            # parser owns user-facing framing, never a second copy of the
            # constraint.
            #
            try:
                require_positive_int("'execution.workers'", workers, allow_none=False)
            except ValueError as exc:
                raise WorkflowConfigError(str(exc)) from exc
        if "resume" in execution_section:
            #
            # DD-133: the RULE lives in validation.require_resume_mode,
            # shared with RunConfig and the CLI. Only the error TYPE is
            # translated here, same discipline as workers above. A
            # boolean is rejected there with a message naming the
            # replacement, rather than silently reinterpreted.
            #
            try:
                yaml_resume = require_resume_mode(
                    "'execution.resume'", execution_section["resume"],
                )
            except ValueError as exc:
                raise WorkflowConfigError(str(exc)) from exc

    # F-6 (colab FINDINGS): --workers was collected into cli_overrides
    # but never applied. CLI over YAML, through the same shared rule.
    if cli_overrides.get("workers") is not None:
        workers = cli_overrides["workers"]
        try:
            require_positive_int("'--workers'", workers, allow_none=False)
        except ValueError as exc:
            raise WorkflowConfigError(str(exc)) from exc

    #
    # DD-133 supersedes DD-058E decision 11. That decision merged CLI and
    # YAML with `or`, which only ever worked because both sides were
    # booleans with no way to say "false". Three values cannot be merged
    # that way -- `--resume never` would be indistinguishable from no
    # flag at all -- so this is ordinary precedence instead: an
    # explicitly-given CLI mode wins, otherwise the YAML's, otherwise the
    # 'auto' default. `None` on both sides means "not specified", which
    # is why the CLI flag defaults to `None` rather than `False`.
    #
    resume = cli_overrides.get("resume") or yaml_resume or "auto"

    # ---- build RunConfig ----
    run_config_kwargs = dict(
        receptor=receptor,
        ligands=str(ligands),
        csv_output=Path(interactions_csv),
        score_threshold=float(threshold),
        engine=engine,
        runner_kwargs=runner_kwargs,
        overwrite=bool(cli_overrides.get("overwrite", False)),
        overwrite_manifest=bool(cli_overrides.get("overwrite_manifest", False)),
        strict=bool(cli_overrides.get("strict", False)),
        workers=workers,
        resume=resume,
        poses_per_compound=poses_per_compound,
        #
        # DD-135: the YAML's `output.run_manifest` now flows INTO
        # RunConfig at construction, rather than being read back out of
        # the WorkflowConfig by RunEngine afterwards. `True` when unset
        # preserves DD-062B's "always written for a workflow run", and is
        # now the same default the flags-only path gets.
        #
        run_manifest=resolved_run_manifest,
    )
    #
    # DD-142: CLI > YAML, like every other scalar. Before DD-142 only the
    # document was consulted here, so `--ligand-reference` was accepted
    # and dropped under `--config`.
    #
    # DD-227: `ligand_chemistry` names the same authority, and is the
    # name new documentation uses. Two names for the chemistry source in
    # one document is refused: whichever the loader picked would be a
    # guess, and a silently-ignored second key is worse than an error.
    # The resolved path is recorded in the run manifest under the
    # existing `ligand_reference` field either way, so provenance does
    # not depend on which spelling the user chose.
    #
    _yaml_ligand_chemistry = document.get("ligand_chemistry")
    _yaml_ligand_reference = document.get("ligand_reference")
    if _yaml_ligand_chemistry is not None:
        _yaml_ligand_chemistry = _require_path_value("ligand_chemistry", _yaml_ligand_chemistry)
    if _yaml_ligand_reference is not None:
        _yaml_ligand_reference = _require_path_value("ligand_reference", _yaml_ligand_reference)
    if _yaml_ligand_chemistry and _yaml_ligand_reference:
        raise WorkflowConfigError(
            "Use 'ligand_chemistry' or 'ligand_reference', not both -- they "
            "name the same chemistry authority and Dock2MD will not choose "
            "between two declarations of it."
        )
    _ligand_reference = (
        cli_overrides.get("ligand_reference")
        or _yaml_ligand_chemistry
        or _yaml_ligand_reference
    )
    if _ligand_reference:
        run_config_kwargs["ligand_reference"] = Path(_ligand_reference)
    if engine == "gnina":
        # DD-051 §2: CLI --gnina-score overrides docking.gnina_score.
        # `engine` above already reflects any CLI --engine override, so
        # this correctly activates even when --engine gnina overrode a
        # non-gnina YAML engine.
        run_config_kwargs["gnina_score"] = (
            cli_overrides.get("gnina_score") or docking.get("gnina_score", "cnnscore")
        )
    run_config_kwargs.update(box_kwargs)
    # DD-051 §2: n_conformers has no YAML representation (docking.*
    # schema never declared it) -- CLI --n-conformers overrides the
    # RunConfig field default only; omitted, RunConfig's own default (15)
    # applies via the dataclass, unchanged from before this checkpoint.
    #
    # ---- ligand_preparation / complex_reconstruction (DD-141) ----
    # Same presence-checking discipline as score_gate/interactions:
    # a null section must fail the mapping check, never be silently
    # treated as absent (DD-052B-2). `None` throughout means "not
    # stated", so RunConfig's own dataclass default applies -- never a
    # parser sentinel standing in for a real value.
    #
    yaml_smiles_column = yaml_id_column = yaml_sheet = None
    yaml_allow_salts = yaml_optimize_existing_3d = None
    yaml_n_conformers = yaml_embedding_seed = None
    yaml_undefined_stereo = None
    if "ligand_preparation" in document:
        _prep = _require_mapping("ligand_preparation", document["ligand_preparation"])
        _reject_unknown("ligand_preparation", _prep, _LIGAND_PREPARATION_KEYS)
        _prep_enabled = (
            _require_bool("ligand_preparation.enabled", _prep["enabled"])
            if "enabled" in _prep else True
        )
    else:
        _prep_enabled = True
        _prep = {}
    if _prep_enabled:
        if "smiles_column" in _prep:
            yaml_smiles_column = _require_string(
                "ligand_preparation.smiles_column", _prep["smiles_column"],
            )
        if "id_column" in _prep:
            yaml_id_column = _require_string(
                "ligand_preparation.id_column", _prep["id_column"],
            )
        if "sheet" in _prep:
            yaml_sheet = _require_string(
                "ligand_preparation.sheet", _prep["sheet"],
            )
        if "allow_salts" in _prep:
            yaml_allow_salts = _require_bool(
                "ligand_preparation.allow_salts", _prep["allow_salts"],
            )
        if "optimize_existing_3d" in _prep:
            yaml_optimize_existing_3d = _require_bool(
                "ligand_preparation.optimize_existing_3d", _prep["optimize_existing_3d"],
            )
        if "n_conformers" in _prep:
            yaml_n_conformers = _require_int(
                "ligand_preparation.n_conformers", _prep["n_conformers"],
            )
            # DD-132: the rule lives in validation.require_positive_int,
            # shared with RunConfig; only the error TYPE is translated.
            try:
                require_positive_int(
                    "'ligand_preparation.n_conformers'", yaml_n_conformers,
                    allow_none=False,
                )
            except ValueError as exc:
                raise WorkflowConfigError(str(exc)) from exc
        if "embedding_seed" in _prep:
            #
            # Any integer is a legal seed, including 0 and negatives --
            # deliberately NOT run through require_positive_int. Its only
            # job is to make a stochastic embedding repeatable.
            #
            yaml_embedding_seed = _require_int(
                "ligand_preparation.embedding_seed", _prep["embedding_seed"],
            )
        if "undefined_stereo" in _prep:
            raw_policy = _require_string(
                "ligand_preparation.undefined_stereo", _prep["undefined_stereo"],
            )
            from ..ligand_preparer import validate_undefined_stereo_policy
            try:
                yaml_undefined_stereo = validate_undefined_stereo_policy(
                    raw_policy, label="'ligand_preparation.undefined_stereo'",
                )
            except ValueError as exc:
                raise WorkflowConfigError(str(exc)) from exc

    #
    # ---- receptor_assembly (DD-203) ----
    #
    # A declaration, not an instruction: expansion happens upstream via
    # `dock2md expand-assembly`, never as a side effect of loading a
    # config. What this block does is make the declaration CHECKABLE --
    # the receptor on disk is verified to be the assembly and the chains
    # named here, and a mismatch is refused. Without that check a config
    # could describe a dimer while the pipeline ran a monomer, and every
    # number downstream would be computed faithfully on the wrong system.
    #
    yaml_assembly_id = None
    yaml_keep_chains = None
    if "receptor_assembly" in document:
        _assembly = _require_mapping(
            "receptor_assembly", document["receptor_assembly"],
        )
        _reject_unknown(
            "receptor_assembly", _assembly, _RECEPTOR_ASSEMBLY_KEYS,
        )
        if "assembly_id" in _assembly:
            yaml_assembly_id = str(_assembly["assembly_id"]).strip()
            if not yaml_assembly_id:
                raise WorkflowConfigError(
                    "'receptor_assembly.assembly_id' must not be empty.",
                )
        if "keep_chains" not in _assembly:
            raise WorkflowConfigError(
                "'receptor_assembly' requires 'keep_chains'. Which protomers "
                "make up the model is a scientific choice and is never "
                "defaulted or inferred from proximity.",
            )
        _raw_chains = _assembly["keep_chains"]
        if not isinstance(_raw_chains, list) or not _raw_chains:
            raise WorkflowConfigError(
                "'receptor_assembly.keep_chains' must be a non-empty list of "
                "chain IDs, e.g. [A, B].",
            )
        yaml_keep_chains = []
        for _chain in _raw_chains:
            _text = str(_chain).strip()
            if len(_text) != 1:
                raise WorkflowConfigError(
                    f"'receptor_assembly.keep_chains' entry {_chain!r} is not a "
                    "single-character PDB chain ID.",
                )
            if _text in yaml_keep_chains:
                raise WorkflowConfigError(
                    f"'receptor_assembly.keep_chains' lists chain {_text!r} "
                    "more than once.",
                )
            yaml_keep_chains.append(_text)

        #
        # Verify against the file itself, not against what the config
        # says about it. Reading the receptor here is the same discipline
        # `autobox_residues` already applies at config time.
        #
        from ..biological_assembly import verify_expanded_receptor
        from ..exceptions import PDBParseError as _PDBParseError

        if receptor:
            try:
                verify_expanded_receptor(
                    Path(receptor), assembly_id=yaml_assembly_id,
                    keep_chains=yaml_keep_chains,
                )
            except _PDBParseError as exc:
                raise WorkflowConfigError(str(exc)) from exc

    yaml_include_hetatm = yaml_validate = None
    if "complex_reconstruction" in document:
        _recon = _require_mapping(
            "complex_reconstruction", document["complex_reconstruction"],
        )
        _reject_unknown(
            "complex_reconstruction", _recon, _COMPLEX_RECONSTRUCTION_KEYS,
        )
        if "include_hetatm" in _recon:
            yaml_include_hetatm = _require_bool(
                "complex_reconstruction.include_hetatm", _recon["include_hetatm"],
            )
        if "validate" in _recon:
            yaml_validate = _require_bool(
                "complex_reconstruction.validate", _recon["validate"],
            )

    for _key, _value in (
        ("allow_salts", yaml_allow_salts),
        ("optimize_existing_3d", yaml_optimize_existing_3d),
        ("include_hetatm", yaml_include_hetatm),
        ("validate", yaml_validate),
        ("n_conformers", yaml_n_conformers),
        ("embedding_seed", yaml_embedding_seed),
        ("smiles_column", yaml_smiles_column),
        ("id_column", yaml_id_column),
        ("sheet", yaml_sheet),
        ("undefined_stereo", yaml_undefined_stereo),
    ):
        if _value is not None:
            run_config_kwargs[_key] = _value

    if cli_overrides.get("n_conformers") is not None:
        run_config_kwargs["n_conformers"] = cli_overrides["n_conformers"]
    # DD-126: prepare_batch_size follows n_conformers' shape exactly --
    # CLI-only, no YAML representation. Here the omission is a decision
    # rather than a schema accident: ligand-preparation batching
    # produces byte-identical outputs at every value, so exposing it in
    # YAML would ask users to configure something that cannot change
    # their results. Omitted, RunConfig's own automatic policy applies.
    if cli_overrides.get("prepare_batch_size") is not None:
        run_config_kwargs["prepare_batch_size"] = cli_overrides["prepare_batch_size"]
    # DD-052C: output.keep_complexes/keep_raw_docking_output expose the
    # already-implemented `run --keep-complexes`/`--keep-raw-docking-
    # output` retention options through the YAML -- same RunConfig
    # fields, same CLI > YAML precedence as every other scalar here.
    # DD-165: keep_prepared_inputs joins them -- same tri-state
    # (false/true/path) shape, same RunConfig field, same precedence;
    # DD-052C left it CLI-only only because it wasn't one of the two
    # items requested at the time, not because it needed different
    # treatment.
    # DD-297: one folder per KIND of file (`RETENTION_SUBDIRS`), every
    # compound's files side by side.
    for scalar, yaml_value in (
        ("keep_complexes", yaml_keep_complexes),
        ("keep_raw_docking_output", yaml_keep_raw_docking_output),
        ("keep_prepared_inputs", yaml_keep_prepared_inputs),
    ):
        cli_value = cli_overrides.get(scalar)
        source = cli_value if cli_value is not None else yaml_value
        if source is None:
            continue
        resolved = _resolve_retention(scalar, source, RETENTION_SUBDIRS[scalar], interactions_csv)
        if resolved is not None:
            run_config_kwargs[scalar] = resolved
    # ... and the 3-D structures, whose default follows the others.
    cli_ligands = cli_overrides.get("keep_ligand_structures")
    ligands_resolved = _resolve_ligand_structures(
        cli_ligands if cli_ligands is not None else yaml_keep_ligand_structures,
        run_config_kwargs.get("keep_complexes"), run_config_kwargs.get("keep_raw_docking_output"),
        interactions_csv,
    )
    if ligands_resolved is not None:
        run_config_kwargs["keep_ligand_structures"] = ligands_resolved
    #
    # DD-270 (Colab F-19): the retained-output layout. YAML-only, like
    # the rest of the retention family's shape settings (DD-052C, DD-165).
    # Checked here, at config-read time, so a typo never reaches a run.
    #
    retention_layout = output.get("retention_layout")
    if retention_layout is not None:
        if retention_layout not in ("flat", "sharded"):
            raise WorkflowConfigError(
                f"output.retention_layout must be 'flat' or 'sharded', got {retention_layout!r}."
            )
        run_config_kwargs["retention_layout"] = retention_layout
    #
    # Dock-only mode: stop after docking, skip reconstruction/PLIP/
    # ranking. RunConfig.__post_init__ enforces that
    # keep_raw_docking_output is also set.
    #
    # DD-141: `interactions.enabled: false` IS this. It was documented as
    # "disable PLIP" and had no runtime effect at all -- RunEngine never
    # read it -- so the file said one thing and the run did another. The
    # two statements are the same statement: reconstruction exists only
    # to feed PLIP, so declining interaction analysis is stopping after
    # docking. Wiring it here gives the YAML exactly one spelling instead
    # of one real key (CLI-only) and one inert one.
    #
    if cli_overrides.get("dock_only"):
        run_config_kwargs["dock_only"] = True
    #
    # DD-130: result-affecting ligand-preparation/analysis parameters.
    # These were never consumed here, so under `--config` the CLI flags
    # were accepted by argparse and then SILENTLY DROPPED -- e.g.
    # `run --config wf.yaml --include-hetatm` produced a run with no
    # water/metal atoms and no warning. Recording them in the manifest
    # (below) without this fix would have been worse than not recording
    # them: the manifest would assert `include_hetatm: false` for a run
    # the user explicitly asked to include them in, i.e. a confidently
    # false reproducibility claim.
    #
    # No YAML counterpart exists for any of them, so there is nothing to
    # clobber and CLI always wins -- the omitted-flag exclusion below
    # still mirrors `autobox_receptor`/`dock_only` above, since a
    # store_true default of False must never be mistaken for an explicit
    # request.
    #
    #
    # DD-141 (DD-130 Rule 2) supersedes the "no YAML counterpart exists"
    # note above: every one of these now HAS a YAML counterpart, so the
    # YAML value is read first and the CLI flag overrides it -- the same
    # CLI > YAML > default precedence every other scalar here follows.
    # A store_true flag left off is still never mistaken for an explicit
    # `false`, which is why the boolean flags test truthiness rather than
    # `is not None`.
    #
    for _flag in ("allow_salts", "optimize_existing_3d", "include_hetatm"):
        if cli_overrides.get(_flag):
            run_config_kwargs[_flag] = True
    if cli_overrides.get("validate") is False:
        run_config_kwargs["validate"] = False
    if cli_overrides.get("embedding_seed") is not None:
        run_config_kwargs["embedding_seed"] = cli_overrides["embedding_seed"]
    for _key in ("smiles_column", "id_column", "sheet", "undefined_stereo"):
        if cli_overrides.get(_key) is not None:
            run_config_kwargs[_key] = cli_overrides[_key]

    try:
        run_config = RunConfig(**run_config_kwargs)
    except ValueError as exc:
        raise WorkflowConfigError(f"Invalid docking configuration: {exc}") from exc

    # ---- receptor residue index (for chain resolution) ----
    # DD-054/DD-054A: a soft peek (mirrors the ranking.key_contacts peek
    # below) -- real validation of 'flexible_docking' happens in its own
    # block further down; this only decides whether reading the receptor
    # is worthwhile, never rejects anything itself.
    flexible_docking_wants_resolution = (
        isinstance(document.get("flexible_docking"), dict)
        and document["flexible_docking"].get("enabled") is True
    )
    receptor_residue_index: dict = {}
    _ranking_doc_peek = document.get("ranking") if isinstance(document.get("ranking"), dict) else {}
    # DD-353: since DD-178 a metric's residues may be nested inside the metric
    # (`metrics.important_residue_coverage.residues`, the shipped templates'
    # spelling). Without this, the index stays empty and the receptor check
    # is silently skipped for exactly the form users fill in.
    from ..rank_engine import _ranking_names_residues

    needs_residue_resolution = (
        _ranking_names_residues(_ranking_doc_peek)
        or "eligibility" in document
        or "binding_requirements" in document
        or "complex_requirements" in document
        or "key_contacts" in _ranking_doc_peek
        or "important_residues" in _ranking_doc_peek
        or "binding_site" in _ranking_doc_peek
        or flexible_docking_wants_resolution
        # DD-128A: a chainless 'autobox_residues' selector ("HIS41") is
        # resolved against the receptor, exactly like a chainless
        # flexible_docking residue.
        or bool(run_config.autobox_residues)
    )
    if needs_residue_resolution:
        receptor_residue_index = _read_receptor_residue_index(receptor)

    #
    # DD-128A: canonicalize autobox residue selectors at the config
    # boundary, where the receptor index already exists and where every
    # other residue selector is already resolved. Downstream
    # (`reference_box.compute_residue_autobox`) therefore only ever sees
    # chain-qualified tokens and needs no resolution logic of its own.
    #
    if run_config.autobox_residues:
        run_config.autobox_residues = resolve_autobox_residues(
            run_config.autobox_residues, receptor_residue_index,
            "--autobox-residues" if cli_overrides.get("autobox_residues") is not None
            else "docking.box.autobox_residues",
        )

    # DD-074A: collects deprecation-warning text for every old-vocabulary
    # key/shape actually present (docs/RANKING_REDESIGN_PROPOSAL.md §8) --
    # printed by the CLI, never affects parsing or ranking behavior. Also
    # tracks whether ANY new-vocabulary section was used, for the
    # schema_version enforcement at the end of this function.
    deprecation_warnings: list[str] = []
    uses_new_vocabulary = False

    # Review of 2026-11-12 (F7): a threshold whose sign contradicts the engine's score direction
    # gates nothing, silently. Warned about, not refused: positive Vina scores do exist (a clash),
    # so the sign alone cannot make a threshold invalid. Sign only; magnitude is not judged (DD-289).
    if explicit_threshold is not None:
        sign_warning = score_threshold_sign_warning(
            engine, cli_overrides.get("gnina_score") or docking.get("gnina_score", "cnnscore"),
            explicit_threshold,
        )
        if sign_warning:
            deprecation_warnings.append(sign_warning)

    # ---- eligibility / binding_requirements / complex_requirements (optional) ----
    # DD-052C: `enabled: false` (stripped before compiling, exactly like
    # key_contacts' own 'weight' key is stripped below) behaves EXACTLY
    # as if the whole section were absent -- an explicit, non-
    # destructive alternative to deleting it. Omitted 'enabled' key
    # preserves today's behavior unchanged (present == on).
    #
    # DD-074A: 'binding_requirements' (common-case essential-residue list)
    # and 'complex_requirements' (AND/OR-tree escape hatch, a pure rename of
    # 'eligibility') are the new-vocabulary alternatives to 'eligibility'
    # (docs/RANKING_REDESIGN_PROPOSAL.md §2). Under 'mode: filter' (default,
    # or 'eligibility'/'complex_requirements'), all three compile to the
    # exact same gating `Expression` -- a document may use exactly one of
    # the three, never two at once (ambiguous, not a "combine" case).
    # DD-074B: 'binding_requirements.mode: penalize' populates
    # `essential_residues`/`essential_residues_text` INSTEAD of
    # `eligibility_expression` -- it never gates (§6a).
    eligibility_expression = None
    eligibility_text = None
    essential_residues = None
    essential_residues_text = None

    _eligibility_present = "eligibility" in document
    _binding_present = "binding_requirements" in document
    _complex_present = "complex_requirements" in document
    #
    # DD-165: the conflict is on ACTIVE forms, not merely present ones --
    # a template (or a user) may ship both 'binding_requirements' (the
    # common flat form) and 'complex_requirements' (the AND/OR-tree
    # escape hatch) side by side, each clearly labeled, as long as at
    # most one is actually enabled. `enabled` absent defaults to true
    # (unchanged), matching every branch below's own default.
    #
    _eligibility_active = _eligibility_present and (
        _require_bool("eligibility.enabled", document["eligibility"].get("enabled", True))
        if isinstance(document["eligibility"], dict) else True
    )
    _binding_active = _binding_present and (
        _require_bool(
            "binding_requirements.enabled", document["binding_requirements"].get("enabled", True),
        ) if isinstance(document["binding_requirements"], dict) else True
    )
    _complex_active = _complex_present and (
        _require_bool(
            "complex_requirements.enabled", document["complex_requirements"].get("enabled", True),
        ) if isinstance(document["complex_requirements"], dict) else True
    )
    if sum([_eligibility_active, _binding_active, _complex_active]) > 1:
        raise WorkflowConfigError(
            "'eligibility' (deprecated), 'binding_requirements', and "
            "'complex_requirements' are alternative spellings of the same "
            "section -- at most one may be ENABLED in the same document "
            "(docs/RANKING_REDESIGN_PROPOSAL.md §8). Shipping more than one "
            "side by side, each with its own 'enabled', is fine; having "
            "more than one 'enabled: true' at once is not."
        )

    if _eligibility_present:
        deprecation_warnings.append(
            "'eligibility' is deprecated and will be removed in a future "
            "major release. Use 'binding_requirements' instead."
        )
    if _eligibility_active:
        eligibility_doc = _require_mapping("eligibility", document["eligibility"])
        eligibility_enabled = (
            _require_bool("eligibility.enabled", eligibility_doc["enabled"])
            if "enabled" in eligibility_doc else True
        )
        if eligibility_enabled:
            if not interactions_enabled:
                raise WorkflowConfigError(
                    "eligibility requires interaction data, but interactions."
                    "enabled is false."
                )
            eligibility_compile_doc = {
                k: v for k, v in eligibility_doc.items() if k != "enabled"
            }
            eligibility_expression = _compile_eligibility(
                eligibility_compile_doc, receptor_residue_index
            )
            from ..requirement_expression import describe_expression
            eligibility_text = describe_expression(eligibility_expression)
    elif _binding_active:
        uses_new_vocabulary = True
        binding_doc = _require_mapping("binding_requirements", document["binding_requirements"])
        _reject_unknown("binding_requirements", binding_doc, _BINDING_REQUIREMENTS_KEYS)
        binding_enabled = (
            _require_bool("binding_requirements.enabled", binding_doc["enabled"])
            if "enabled" in binding_doc else True
        )
        mode = binding_doc.get("mode", "filter")
        if mode not in _VALID_BINDING_REQUIREMENTS_MODES:
            raise WorkflowConfigError(
                "'binding_requirements.mode' must be one of "
                f"{sorted(_VALID_BINDING_REQUIREMENTS_MODES)}, got {mode!r}."
            )
        if binding_enabled:
            if not interactions_enabled:
                raise WorkflowConfigError(
                    "binding_requirements requires interaction data, but "
                    "interactions.enabled is false."
                )
            binding_compile_doc = {
                k: v for k, v in binding_doc.items() if k not in ("enabled", "mode")
            }
            predicates = _compile_essential_residue_predicates(
                binding_compile_doc, receptor_residue_index
            )
            from ..requirement_expression import describe_expression
            if mode == "filter":
                eligibility_expression = AllOf(predicates)
                eligibility_text = describe_expression(eligibility_expression)
            else:
                #
                # DD-074B: 'mode: penalize' never gates -- eligibility_expression
                # stays None, so `interaction_eligibility_pass` defaults True for
                # every compound (run_engine.py), exactly as if no binding-
                # requirements section existed at all for filtering purposes.
                # Satisfaction instead becomes `essential_residue_satisfaction`,
                # an ordinary ranking metric (§6a) -- every predicate weighted
                # 1.0, reusing KeyContactSet's real formula unchanged rather
                # than any new aggregation mechanism.
                #
                essential_residues = KeyContactSet(
                    contacts=tuple(KeyContact(predicate=p, weight=1.0) for p in predicates)
                )
                essential_residues_text = "; ".join(
                    describe_expression(p) for p in predicates
                )
    elif _complex_active:
        uses_new_vocabulary = True
        complex_doc = _require_mapping("complex_requirements", document["complex_requirements"])
        complex_enabled = (
            _require_bool("complex_requirements.enabled", complex_doc["enabled"])
            if "enabled" in complex_doc else True
        )
        if complex_enabled:
            if not interactions_enabled:
                raise WorkflowConfigError(
                    "complex_requirements requires interaction data, but "
                    "interactions.enabled is false."
                )
            complex_compile_doc = {
                k: v for k, v in complex_doc.items() if k != "enabled"
            }
            eligibility_expression = _compile_eligibility(
                complex_compile_doc, receptor_residue_index, section="complex_requirements",
                interaction_key=_NEW_VOCABULARY_INTERACTION_KEY,
            )
            from ..requirement_expression import describe_expression
            eligibility_text = describe_expression(eligibility_expression)

    # ---- ranking (optional) ----
    # DD-052C: same `enabled: false` == "as if absent" discipline as
    # eligibility/score_gate above. `output.final_ranking_csv` is only
    # required when ranking is actually active (present AND enabled) --
    # a disabled-but-present ranking section needs no ranked output.
    ranking_spec = None
    key_contacts = None
    key_contacts_text = None
    reference_fp = None
    reference_source = None
    binding_site = None
    binding_site_text = None
    if "ranking" in document:
        ranking = _require_mapping("ranking", document["ranking"])
        ranking_enabled = (
            _require_bool("ranking.enabled", ranking["enabled"])
            if "enabled" in ranking else True
        )
    else:
        ranking_enabled = False
    if "ranking" in document and ranking_enabled:
        if not final_ranking_csv:
            raise WorkflowConfigError(
                "a 'ranking' section requires output.final_ranking_csv."
            )
        ranking_compile = {k: v for k, v in ranking.items() if k != "enabled"}
        (ranking_spec, key_contacts, key_contacts_text,
         reference_fp, reference_source, binding_site, binding_site_text,
         ranking_vocabulary, ranking_deprecation_warnings) = _build_ranking(
            ranking_compile,
            engine,
            # The `dock` command analyses no interactions either.
            interactions_enabled and not cli_overrides.get("dock_only"),
            receptor_residue_index,
            essential_residues=essential_residues,
        )
        deprecation_warnings.extend(ranking_deprecation_warnings)
        if ranking_vocabulary == "new":
            uses_new_vocabulary = True

    #
    # DD-141: `interactions.enabled: false` IS dock-only. It was
    # documented as "disable PLIP" and had no runtime effect at all --
    # RunEngine never read it -- so the file said one thing and the run
    # did another. The two statements are the same statement:
    # reconstruction exists only to feed PLIP, so declining interaction
    # analysis is stopping after docking. Wiring it gives the YAML one
    # spelling instead of one real key (CLI-only) and one inert one.
    #
    # Applied HERE, after ranking validation, and set on the constructed
    # RunConfig rather than through its constructor -- the same pattern
    # `flexible_residues`/`property_filter` above already use. Ordering
    # is the point: the older, more specific guards ("interaction-derived
    # metric declared while interactions.enabled is false") must be the
    # error a user sees, not the coarser conflicts below.
    #
    if not interactions_enabled:
        #
        # Refused in the parser's own vocabulary rather than letting
        # RunConfig's message surface naming a field no YAML user has
        # seen. The preserved raw poses ARE a dock-only run's deliverable.
        #
        if run_config.keep_raw_docking_output is None:
            raise WorkflowConfigError(
                "'interactions.enabled: false' stops the run after docking, "
                "so the raw docking poses are its only output -- set "
                "'output.keep_raw_docking_output' (a path, or true) to say "
                "where they go."
            )
        run_config.dock_only = True

    #
    # A dock-only run (`interactions.enabled: false`, or the `dock`
    # command) can still rank on docking-derived metrics. The
    # interaction-derived metrics were already refused above, by
    # `_build_ranking`. `docking_score_per_heavy_atom` is refused here
    # because the heavy-atom count comes from the reconstructed complex,
    # which a dock-only run never builds -- the metric would be null for
    # every compound and the ranking would silently be a different one.
    #
    if run_config.dock_only and eligibility_expression is not None:
        raise WorkflowConfigError(
            "a dock-only run (`dock`) stops after docking without interaction "
            "analysis, so it cannot apply the declared eligibility / "
            "binding_requirements / complex_requirements -- every compound would "
            "be ranked as eligible. Use `run`, or remove that section."
        )

    if run_config.dock_only and ranking_spec is not None:
        from ..ranking import METRIC_DOCKING_SCORE_PER_HEAVY_ATOM

        if METRIC_DOCKING_SCORE_PER_HEAVY_ATOM in ranking_spec.metrics:
            raise WorkflowConfigError(
                f"ranking metric '{METRIC_DOCKING_SCORE_PER_HEAVY_ATOM}' needs "
                "the heavy-atom count of the reconstructed complex, which a "
                "dock-only run (interactions.enabled: false, or `dock`) does "
                "not build. Use 'docking_score', or run with interactions on."
            )

    if uses_new_vocabulary and schema_version != _NEW_VOCABULARY_MIN_SCHEMA_VERSION:
        raise WorkflowConfigError(
            "This workflow uses the new ranking-configuration vocabulary "
            "('binding_requirements'/'complex_requirements'/"
            "'important_residues'/'reference_compound'/nested "
            "ranking.metrics) but 'meta.schema_version' is "
            f"{schema_version!r}, not {_NEW_VOCABULARY_MIN_SCHEMA_VERSION}. "
            f"Add 'meta: {{schema_version: {_NEW_VOCABULARY_MIN_SCHEMA_VERSION}}}' "
            "to use the new vocabulary (docs/RANKING_REDESIGN_PROPOSAL.md §8)."
        )

    # ---- flexible_docking (optional; DD-054 architecture, DD-054A schema) ----
    # Configuration-layer only: fully validated and every residue fully
    # resolved here, exactly like eligibility/key_contacts -- but no
    # receptor-preparation implementation exists yet (DD-054B). Reuses
    # `_split_residue_token`/`_resolve_residue_key` verbatim (DD-050 §5) --
    # no new residue grammar or parser.
    flexible_docking_enabled = False
    flexible_docking_residues: tuple[str, ...] = ()
    if "flexible_docking" in document:
        flexible_docking = _require_mapping("flexible_docking", document["flexible_docking"])
        _reject_unknown("flexible_docking", flexible_docking, _FLEXIBLE_DOCKING_KEYS)
        if "enabled" not in flexible_docking:
            raise WorkflowConfigError(
                "'flexible_docking.enabled' is required when 'flexible_docking' is present."
            )
        flexible_docking_enabled = _require_bool(
            "flexible_docking.enabled", flexible_docking["enabled"]
        )
        if flexible_docking_enabled:
            if "residues" not in flexible_docking:
                raise WorkflowConfigError(
                    "'flexible_docking.residues' is required when "
                    "flexible_docking.enabled is true."
                )
            raw_residues = flexible_docking["residues"]
            if not isinstance(raw_residues, list) or not raw_residues:
                raise WorkflowConfigError(
                    "'flexible_docking.residues' must be a non-empty list."
                )
            resolved_residues = []
            seen_residues: dict[str, tuple[str, str]] = {}  # canonical -> (path, original token)
            for i, token in enumerate(raw_residues):
                path = f"flexible_docking.residues[{i}]"
                if not isinstance(token, str):
                    raise WorkflowConfigError(
                        f"{path} must be a string, got {token!r} ({type(token).__name__})."
                    )
                if not token.strip():
                    raise WorkflowConfigError(
                        f"{path}: residue identifier cannot be empty or whitespace-only."
                    )
                canonical = _resolve_residue_key(token, receptor_residue_index, path)
                if canonical in seen_residues:
                    first_path, first_token = seen_residues[canonical]
                    raise WorkflowConfigError(
                        f"{path}: residue '{token}' resolves to '{canonical}', a duplicate "
                        f"of '{first_token}' already declared at '{first_path}' -- each "
                        "flexible_docking residue must be declared exactly once."
                    )
                seen_residues[canonical] = (path, token)
                resolved_residues.append(canonical)
            flexible_docking_residues = tuple(resolved_residues)

    # DD-054B: plumb the already-validated residue list through to the
    # receptor-preparation stage. `run_config` was constructed above,
    # before this section resolved 'flexible_docking' -- set directly
    # rather than reordering construction (RunConfig is not frozen).
    run_config.flexible_residues = flexible_docking_residues

    # ---- pre-docking compound filtering (DD-055/DD-055A/DD-056/DD-163) ----
    # Parsed by the shared reader in `.filters`, which the standalone
    # `dock2md filter` capability calls too -- so a library triaged on
    # its own and the same library filtered inside a run can never be
    # governed by two subtly different rule sets. Assigned onto the
    # already-constructed `run_config` with the same "set directly"
    # pattern as `flexible_residues` above (RunConfig is not frozen),
    # and before `build_effective_configuration`, which reads them back
    # off `run_config` as the provably-resolved values (DD-051 section 2).
    filter_sections = parse_filter_sections(document)
    deprecation_warnings.extend(filter_sections.deprecation_warnings)

    # `mode: flag` exists only in `dock2md filter`: a run's resume
    # fingerprint and manifest (frozen) do not record it, so accepting it
    # here would silently run the endpoint as a hard filter. Refuse.
    if filter_sections.admet_endpoint_modes:
        offending = ", ".join(
            f"{endpoint} (mode: {mode})"
            for endpoint, mode in sorted(filter_sections.admet_endpoint_modes.items())
        )
        raise WorkflowConfigError(
            f"ADMET endpoint mode other than 'hard' is not supported by "
            f"run/dock: {offending}. `mode: flag` is available "
            "in `dock2md filter` only. Remove 'mode' (or set 'mode: hard') to "
            "use this filter configuration in a run."
        )

    property_filter_enabled = filter_sections.property_filter_enabled
    property_filter_thresholds = filter_sections.property_filter_thresholds
    admet_prediction_enabled = filter_sections.admet_prediction_enabled
    admet_endpoint_thresholds = filter_sections.admet_endpoint_thresholds

    run_config.property_filter = property_filter_thresholds
    run_config.admet_prediction_enabled = admet_prediction_enabled
    run_config.admet_endpoint_thresholds = admet_endpoint_thresholds
    run_config.structural_alert_catalogs = filter_sections.structural_alert_catalogs

    #
    # DD-051 §2: sourced from the CONSTRUCTED `run_config` (not the raw
    # `engine`/`threshold` locals or `run_config_kwargs`) so this is
    # provably the actual resolved value RunEngine will use -- including
    # `n_conformers`/`box_padding`, which fall back to RunConfig's own
    # dataclass default when no override was given, never a parser
    # sentinel (RunConfig's constructor already applied that default).
    #
    #
    # DD-135: THE builder now lives in `run_manifest.build_effective_
    # configuration`, so a flags-only `dock2md run` -- which never
    # parses a workflow document -- obtains the identical block by
    # calling the same function instead of growing a second copy
    # (DD-132). Sourced from the CONSTRUCTED `run_config` (DD-051 §2),
    # which is why every assignment onto it above must already have
    # happened by this point.
    #
    # `interactions_enabled` is the one value with no RunConfig field
    # and is passed explicitly; see that function for why it is not
    # given one.
    #
    # DD-494: `dock --config` leaves `interactions.enabled` at its default
    # (true) in the YAML but stops after docking (`run_config.dock_only`, set
    # from the `dock` override above), so the recorded value is "no
    # interaction analysis" for either route into a dock-only run.
    effective_configuration = build_effective_configuration(
        run_config,
        interactions_enabled=interactions_enabled and not run_config.dock_only,
    )

    return WorkflowConfig(
        run_config=run_config,
        schema_version=schema_version,
        final_ranking_csv=Path(final_ranking_csv) if final_ranking_csv else None,
        ranking_spec=ranking_spec,
        eligibility_expression=eligibility_expression,
        eligibility_expression_text=eligibility_text,
        key_contacts=key_contacts,
        key_contacts_text=key_contacts_text,
        essential_residues=essential_residues,
        essential_residues_text=essential_residues_text,
        binding_site=binding_site,
        binding_site_text=binding_site_text,
        reference_fingerprint=reference_fp,
        reference_fingerprint_source=reference_source,
        interactions_enabled=interactions_enabled,
        flexible_docking_enabled=flexible_docking_enabled,
        flexible_docking_residues=flexible_docking_residues,
        property_filter_enabled=property_filter_enabled,
        property_filter_thresholds=property_filter_thresholds,
        admet_prediction_enabled=admet_prediction_enabled,
        admet_endpoint_thresholds=admet_endpoint_thresholds,
        effective_configuration=effective_configuration,
        deprecation_warnings=tuple(deprecation_warnings),
    )


_HIGHER_IS_BETTER_GNINA_SCORES = {"cnnscore", "cnnaffinity"}


def _score_is_higher_is_better(engine: str, gnina_score: str) -> bool:
    return engine == "gnina" and str(gnina_score).lower() in _HIGHER_IS_BETTER_GNINA_SCORES


def score_threshold_sign_warning(engine: str, gnina_score: str, threshold: float) -> Optional[str]:
    """
    F7: the warning text when `threshold` has the wrong sign for the engine's native score
    direction, else None. Lower-is-better scores (Vina-family kcal/mol, minimizedaffinity, ...)
    are negative for a good pose, so a positive threshold passes essentially every pose;
    higher-is-better CNN scores (gnina cnnscore, cnnaffinity) are positive, so a negative
    threshold passes essentially every pose. Only the sign is judged, never the magnitude.
    """

    if _score_is_higher_is_better(engine, gnina_score):
        if threshold < 0:
            return (
                f"score threshold {threshold:g} is negative for {engine} {str(gnina_score).lower()}, "
                "which is higher-is-better (a higher score is a better pose): a pose passes when its "
                f"score is at least {threshold:g}, which is almost every pose, so this threshold "
                "removes essentially nothing."
            )
        return None
    if threshold > 0:
        return (
            f"score threshold {threshold:g} is positive for {engine}, whose score is "
            "lower-is-better (a more negative score is a better pose, e.g. -7.0): a pose passes when "
            f"its score is at most {threshold:g}, which is almost every pose, so this threshold "
            f"removes essentially nothing. Did you mean {-threshold:g}?"
        )
    return None


def _permissive_threshold(engine: str, gnina_score: str) -> float:
    """A threshold that passes every pose for the engine's native score direction."""
    from ..models import ScoreDirection

    if _score_is_higher_is_better(engine, gnina_score):
        return float("-inf")  # higher_is_better: value >= -inf always True
    return float("inf")
