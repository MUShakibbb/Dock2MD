"""
`dock2md interactions --config` tests (DD-053): the path-aware
`parse_pose_expression` WRAPPER (Part B -- the underlying strict
grammar itself is tested directly in tests/unit/test_pose_selection.py,
alongside parser.py, where it now lives) and the minimal existing-
docking-analysis YAML loader (Part A). No docking is performed --
these tests exercise parsing/validation and config construction only,
using empty/dummy receptor and docking-directory paths (InteractionsConfig
does not stat them at construction time).
"""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import pytest
import yaml

from dock2md.analysis_workflow_config import (
    AnalysisWorkflowConfigError,
    load_existing_docking_config,
    parse_pose_expression,
)


# ==========================================================
# Part B: parse_pose_expression
# ==========================================================


@pytest.mark.parametrize("expression,expected", [
    ("1", (1,)),
    (1, (1,)),
    ("1-3", (1, 2, 3)),
    ("1,2,4", (1, 2, 4)),
    ("1-3,7", (1, 2, 3, 7)),
    ("1-3,5,8-10", (1, 2, 3, 5, 8, 9, 10)),
    ("7,1-3", (7, 1, 2, 3)),
    (" 1 , 2 ", (1, 2)),
])
def test_valid_pose_expressions(expression, expected):
    assert parse_pose_expression("pose", expression) == expected


def test_overlapping_ranges_rejected_as_duplicate():
    """'1-5,3-7' overlaps at 3/4/5 -- caught by the same duplicate-pose
    check as a direct repeat, not a separate mechanism."""
    with pytest.raises(AnalysisWorkflowConfigError, match="duplicate pose"):
        parse_pose_expression("pose", "1-5,3-7")


def test_identical_ranges_rejected_as_duplicate():
    with pytest.raises(AnalysisWorkflowConfigError, match="duplicate pose"):
        parse_pose_expression("pose", "1-3,1-3")


def test_descending_range_rejected():
    with pytest.raises(AnalysisWorkflowConfigError, match="descending range"):
        parse_pose_expression("pose", "5-3")


def test_duplicate_pose_rejected_direct():
    with pytest.raises(AnalysisWorkflowConfigError, match="duplicate pose"):
        parse_pose_expression("pose", "1,1")


def test_duplicate_pose_rejected_via_overlapping_range():
    with pytest.raises(AnalysisWorkflowConfigError, match="duplicate pose"):
        parse_pose_expression("pose", "1-3,2")


def test_zero_pose_rejected():
    with pytest.raises(AnalysisWorkflowConfigError, match="1-based"):
        parse_pose_expression("pose", "0")


def test_zero_in_range_rejected():
    with pytest.raises(AnalysisWorkflowConfigError, match="1-based"):
        parse_pose_expression("pose", "0-3")


def test_negative_pose_rejected():
    with pytest.raises(AnalysisWorkflowConfigError, match="invalid pose token"):
        parse_pose_expression("pose", "-2")


def test_invalid_characters_rejected():
    with pytest.raises(AnalysisWorkflowConfigError, match="invalid pose token"):
        parse_pose_expression("pose", "abc")


def test_empty_expression_rejected():
    with pytest.raises(AnalysisWorkflowConfigError, match="must not be empty"):
        parse_pose_expression("pose", "")


def test_empty_entry_between_commas_rejected():
    with pytest.raises(AnalysisWorkflowConfigError, match="empty entry"):
        parse_pose_expression("pose", "1,,2")


def test_wrong_type_rejected():
    with pytest.raises(AnalysisWorkflowConfigError, match="must be a string"):
        parse_pose_expression("pose", ["1", "2"])


def test_bool_rejected():
    """bool is an int subclass in Python -- must not silently pass as a pose."""
    with pytest.raises(AnalysisWorkflowConfigError, match="must be a string"):
        parse_pose_expression("pose", True)


def test_error_is_path_aware():
    with pytest.raises(AnalysisWorkflowConfigError, match=r"'pose'.*descending"):
        parse_pose_expression("pose", "5-3")


# ==========================================================
# Part A: load_existing_docking_config
# ==========================================================


def _write_config(tmp_path: Path, doc: dict) -> Path:
    receptor = tmp_path / "receptor.pdbqt"
    receptor.touch()
    docking_dir = tmp_path / "docking"
    docking_dir.mkdir(exist_ok=True)
    base = {
        "docking": {"enabled": True, "receptor": str(receptor), "path": str(docking_dir)},
        "output": {"interactions_csv": str(tmp_path / "out.csv")},
    }
    base.update(doc)
    path = tmp_path / "existing_docking.yaml"
    path.write_text(yaml.safe_dump(base))
    return path


def test_minimal_valid_config_loads(tmp_path):
    cfg = load_existing_docking_config(_write_config(tmp_path, {}))
    assert cfg.poses == "1"
    assert cfg.score_cutoff is None
    assert cfg.top_percent is None
    assert cfg.top_n is None


def test_pose_field_reaches_interactions_config_unchanged(tmp_path):
    cfg = load_existing_docking_config(_write_config(tmp_path, {"pose": "1-3,7"}))
    assert cfg.poses == "1-3,7"


def test_invalid_pose_field_rejected_at_load_time(tmp_path):
    with pytest.raises(AnalysisWorkflowConfigError, match="descending range"):
        load_existing_docking_config(_write_config(tmp_path, {"pose": "5-3"}))


def test_selection_top_percent(tmp_path):
    cfg = load_existing_docking_config(
        _write_config(tmp_path, {"selection": {"top_percent": {"enabled": True, "value": 20}}})
    )
    assert cfg.top_percent == 20
    assert cfg.score_cutoff is None
    assert cfg.top_n is None


def test_selection_threshold(tmp_path):
    cfg = load_existing_docking_config(
        _write_config(tmp_path, {"selection": {"score_threshold": {"enabled": True, "threshold": -7.0}}})
    )
    assert cfg.score_cutoff == -7.0


def test_selection_top_n(tmp_path):
    cfg = load_existing_docking_config(
        _write_config(tmp_path, {"selection": {"top_n": {"enabled": True, "value": 50}}})
    )
    assert cfg.top_n == 50


def test_selection_mutual_exclusivity_rejected(tmp_path):
    with pytest.raises(AnalysisWorkflowConfigError, match="mutually exclusive"):
        load_existing_docking_config(
            _write_config(tmp_path, {"selection": {
                "top_percent": {"enabled": True, "value": 20},
                "score_threshold": {"enabled": True, "threshold": -7.0},
            }})
        )


def test_selection_top_percent_out_of_range_rejected(tmp_path):
    """Reused from the EXISTING shared utils._validate_score_selection_options -- not reimplemented."""
    with pytest.raises(AnalysisWorkflowConfigError, match="0 < value <= 100"):
        load_existing_docking_config(
            _write_config(tmp_path, {"selection": {"top_percent": {"enabled": True, "value": 150}}})
        )


def test_selection_criterion_present_but_disabled_does_not_count(tmp_path):
    cfg = load_existing_docking_config(
        _write_config(tmp_path, {"selection": {"top_percent": {"enabled": False, "value": 20}}})
    )
    assert cfg.top_percent is None


def test_selection_criterion_enabled_without_value_rejected(tmp_path):
    with pytest.raises(AnalysisWorkflowConfigError, match="has no 'value'"):
        load_existing_docking_config(
            _write_config(tmp_path, {"selection": {"top_percent": {"enabled": True}}})
        )


def test_selection_unit_pose(tmp_path):
    cfg = load_existing_docking_config(
        _write_config(tmp_path, {"selection": {"top_n": {"enabled": True, "value": 10}, "unit": "pose"}})
    )
    assert cfg.selection_unit == "pose"


def test_missing_receptor_rejected(tmp_path):
    doc = {"docking": {"enabled": True, "path": str(tmp_path / "docking")},
           "output": {"interactions_csv": str(tmp_path / "out.csv")}}
    path = tmp_path / "c.yaml"
    path.write_text(yaml.safe_dump(doc))
    with pytest.raises(AnalysisWorkflowConfigError, match="has no 'receptor'"):
        load_existing_docking_config(path)


def test_missing_output_rejected(tmp_path):
    receptor = tmp_path / "receptor.pdbqt"
    receptor.touch()
    doc = {"docking": {"enabled": True, "receptor": str(receptor), "path": str(tmp_path / "docking")}}
    path = tmp_path / "c.yaml"
    path.write_text(yaml.safe_dump(doc))
    with pytest.raises(AnalysisWorkflowConfigError, match="interactions_csv"):
        load_existing_docking_config(path)


def test_ligand_and_ligand_dir_mutually_exclusive(tmp_path):
    receptor = tmp_path / "receptor.pdbqt"
    receptor.touch()
    docking_dir = tmp_path / "docking"
    docking_dir.mkdir()
    with pytest.raises(AnalysisWorkflowConfigError, match="mutually exclusive"):
        load_existing_docking_config(_write_config_raw(tmp_path, {
            "docking": {
                "enabled": True, "receptor": str(receptor), "path": str(docking_dir),
                "ligand": "ref.sdf", "ligand_dir": "refs/",
            },
            "output": {"interactions_csv": str(tmp_path / "out.csv")},
        }))


# ---------- DD-166: engine/gnina_score/complex_generation/identifier/output ----------
#
# All purely additive -- every field below was already a real,
# implemented InteractionsConfig field reachable only from the CLI
# flags of `dock2md interactions` until this checkpoint. No existing
# key changed shape or meaning.


def test_engine_and_gnina_score(tmp_path):
    cfg = load_existing_docking_config(
        _write_config(tmp_path, {"engine": "gnina", "gnina_score": "cnnaffinity"})
    )
    assert cfg.engine == "gnina"
    assert cfg.gnina_score == "CNNaffinity"


def test_engine_absent_defaults_to_vina(tmp_path):
    cfg = load_existing_docking_config(_write_config(tmp_path, {}))
    assert cfg.engine == "vina"


def test_engine_glide_and_gold_accepted_read_only(tmp_path):
    """glide/gold are read-only existing-output formats -- valid here,
    never valid as a `run`/workflow_standard.yaml execution engine."""
    for engine in ("glide", "gold"):
        cfg = load_existing_docking_config(_write_config(tmp_path, {"engine": engine}))
        assert cfg.engine == engine


def test_invalid_engine_rejected(tmp_path):
    with pytest.raises(AnalysisWorkflowConfigError, match="Invalid configuration"):
        load_existing_docking_config(_write_config(tmp_path, {"engine": "bogus"}))


def test_complex_generation_include_hetatm_and_validate(tmp_path):
    cfg = load_existing_docking_config(_write_config(tmp_path, {
        "complex_generation": {"include_hetatm": True, "validate": False},
    }))
    assert cfg.include_hetatm is True
    assert cfg.validate is False


def test_complex_generation_absent_uses_defaults(tmp_path):
    cfg = load_existing_docking_config(_write_config(tmp_path, {}))
    assert cfg.include_hetatm is False
    assert cfg.validate is True


def test_complex_generation_unknown_key_rejected(tmp_path):
    with pytest.raises(AnalysisWorkflowConfigError, match="Unknown key"):
        load_existing_docking_config(
            _write_config(tmp_path, {"complex_generation": {"bogus": 1}})
        )


def test_mode_is_not_a_yaml_key(tmp_path):
    """
    InteractionsConfig hard-rejects any mode other than "md" -- not a
    real configurable choice for this command, so it is deliberately
    never added to the YAML schema (unlike include_hetatm/validate,
    which genuinely are configurable).
    """
    with pytest.raises(AnalysisWorkflowConfigError, match="Unknown key"):
        load_existing_docking_config(_write_config(tmp_path, {"mode": "auto"}))


def test_identifier_fetch_pubchem_and_source(tmp_path):
    cfg = load_existing_docking_config(_write_config(tmp_path, {
        "identifier": {"fetch_pubchem": True, "source": "pubchem"},
    }))
    assert cfg.fetch_pubchem is True
    assert cfg.identifier_source == "pubchem"


def test_identifier_absent_uses_defaults(tmp_path):
    cfg = load_existing_docking_config(_write_config(tmp_path, {}))
    assert cfg.fetch_pubchem is False
    assert cfg.identifier_source == "auto"


def test_identifier_unknown_key_rejected(tmp_path):
    with pytest.raises(AnalysisWorkflowConfigError, match="Unknown key"):
        load_existing_docking_config(_write_config(tmp_path, {"identifier": {"bogus": 1}}))


def test_scores_input_top_level(tmp_path):
    cfg = load_existing_docking_config(
        _write_config(tmp_path, {"scores_input": "/tmp/manifest.csv"})
    )
    assert cfg.scores_input == Path("/tmp/manifest.csv")


def test_output_keep_complexes_keep_plip_output_scores_output_run_manifest(tmp_path):
    cfg = load_existing_docking_config(_write_config(tmp_path, {"output": {
        "interactions_csv": str(tmp_path / "out.csv"),
        "keep_complexes": "/tmp/complexes",
        "keep_plip_output": "/tmp/plip",
        "scores_output": "/tmp/scores.csv",
        "run_manifest": "/tmp/manifest.json",
    }}))
    assert cfg.keep_complexes == Path("/tmp/complexes")
    assert cfg.keep_plip_output == Path("/tmp/plip")
    assert cfg.scores_output == Path("/tmp/scores.csv")
    assert cfg.run_manifest == Path("/tmp/manifest.json")


def test_output_new_keys_absent_are_a_safe_no_op(tmp_path):
    cfg = load_existing_docking_config(_write_config(tmp_path, {}))
    assert cfg.keep_complexes is None
    assert cfg.keep_plip_output is None
    assert cfg.scores_output is None
    assert cfg.run_manifest is None


def test_output_unknown_key_still_rejected(tmp_path):
    with pytest.raises(AnalysisWorkflowConfigError, match="Unknown key"):
        load_existing_docking_config(_write_config(tmp_path, {"output": {
            "interactions_csv": str(tmp_path / "out.csv"),
            "bogus": 1,
        }}))


# ---------- DD-166: selection.enabled -- real, not decorative ----------


def test_selection_enabled_false_is_a_safe_no_op_even_with_values_present(tmp_path):
    cfg = load_existing_docking_config(_write_config(tmp_path, {
        "selection": {
            "enabled": False,
            "top_percent": {"enabled": True, "value": 20},
            "unit": "pose",
        },
    }))
    assert cfg.top_percent is None
    assert cfg.top_n is None
    assert cfg.score_cutoff is None
    assert cfg.selection_unit == "compound"


def test_selection_enabled_true_applies_values(tmp_path):
    cfg = load_existing_docking_config(_write_config(tmp_path, {
        "selection": {"enabled": True, "top_percent": {"enabled": True, "value": 20}},
    }))
    assert cfg.top_percent == 20


def test_selection_enabled_absent_defaults_to_active(tmp_path):
    """Backward compatible: a config with no outer 'enabled' key still applies its values."""
    cfg = load_existing_docking_config(_write_config(tmp_path, {
        "selection": {"top_percent": {"enabled": True, "value": 20}},
    }))
    assert cfg.top_percent == 20


def test_selection_enabled_wrong_type_rejected(tmp_path):
    with pytest.raises(AnalysisWorkflowConfigError, match="boolean"):
        load_existing_docking_config(_write_config(tmp_path, {
            "selection": {"enabled": "yes"},
        }))


def test_unknown_top_level_key_rejected(tmp_path):
    with pytest.raises(AnalysisWorkflowConfigError, match="Unknown key"):
        load_existing_docking_config(_write_config(tmp_path, {"banana": 1}))


def test_unknown_selection_key_rejected(tmp_path):
    with pytest.raises(AnalysisWorkflowConfigError, match="Unknown key"):
        load_existing_docking_config(
            _write_config(tmp_path, {"selection": {"top_percent": {"enabled": True, "value": 20}, "bogus": 1}})
        )


def test_config_does_not_exist():
    with pytest.raises(AnalysisWorkflowConfigError, match="does not exist"):
        load_existing_docking_config(Path("/nonexistent/path/config.yaml"))


def test_overwrite_and_quiet_from_cli_overrides(tmp_path):
    cfg = load_existing_docking_config(
        _write_config(tmp_path, {}), cli_overrides={"overwrite": True, "quiet": True},
    )
    assert cfg.overwrite is True
    assert cfg.quiet is True


# ==========================================================
# Separation from `run`'s streaming schema (DD-024/DD-052, unchanged)
# ==========================================================


def test_existing_docking_config_reuses_but_never_duplicates_ranking_compile_functions():
    """
    DD-166 (superseding the pre-DD-166 version of this test, which
    asserted zero coupling at all): this module now DELIBERATELY
    imports workflow_config.py's own `_build_ranking`/`_compile_
    eligibility`/`_compile_essential_residue_predicates` -- reusing the
    canonical ranking/requirements implementation directly rather than
    re-deriving a "parallel" copy that could drift from it. What must
    still hold, and is checked below: this module never re-implements
    that logic itself (no local `def _build_ranking`-shaped function),
    and `run`'s OWN schema (`workflow_config._TOP_LEVEL_KEYS`,
    checked by test_run_workflow_config_top_level_keys_unaffected
    below) is untouched by this import direction -- the coupling is
    one-way (this module depends on workflow_config.py's pure compile
    functions), never the reverse.
    """
    import dock2md.analysis_workflow_config as mod
    import inspect
    source = inspect.getsource(mod)
    assert "from .workflow_config import" in source
    for name in ("_build_ranking", "_compile_eligibility", "_compile_essential_residue_predicates"):
        assert f"def {name}" not in source, (
            f"{name} must be imported from workflow_config.py, never re-implemented here."
        )


def test_run_workflow_config_top_level_keys_unaffected():
    """
    DD-053 must not have touched run's own schema. `flexible_docking`
    (DD-054/DD-054A), `property_filter` (DD-055/DD-055A),
    `admet_prediction` (DD-056/DD-056A/DD-056B), `execution`
    (DD-058D -- the first key populated under DD-052's reserved
    `execution:` namespace), and `binding_requirements`/
    `complex_requirements` (DD-074A -- the new-vocabulary, deprecated-not-
    removed alternatives to `eligibility`, docs/RANKING_REDESIGN_PROPOSAL.md
    §2/§8), and `ligand_chemistry` (DD-227 -- an alias spelling of the
    chemistry authority, not a new concept) are later, intentional,
    separately-scoped additions to this same set -- included here so this
    guard still pins the exact, current top-level vocabulary rather than
    silently drifting.
    """
    from dock2md.workflow_config import _TOP_LEVEL_KEYS
    assert _TOP_LEVEL_KEYS == {
        "meta", "receptor", "ligands", "ligand_reference", "output",
        "docking", "score_gate", "interactions", "eligibility", "ranking",
        "flexible_docking", "property_filter", "admet_prediction", "execution",
        # DD-142: `admet_filter` is the current spelling; `admet_prediction`
        # is kept indefinitely as a deprecated alias.
        "admet_filter",
        "binding_requirements", "complex_requirements",
        # DD-141 (DD-130 Rule 2): the two pipeline stages the vocabulary
        # never named -- reading/preparing the ligand library, and
        # building the complex that analysis is handed.
        "ligand_preparation", "complex_reconstruction",
        # DD-163: druglikeness (QED)/structural-alert (PAINS/BRENK/NIH/
        # ZINC)/toxicity (herg/ames/dili, split out of admet_filter's
        # general endpoint list) filtering.
        "druglikeness_filter", "structural_alert_filter", "toxicity_filter",
        # DD-165: purely-organizational alternate spelling grouping
        # score_gate/complex_reconstruction/interactions.poses_per_compound.
        "complex_generation",
        # DD-203: which biological assembly, and which of its chains, the
        # receptor is asserted to be. A declaration the loader verifies
        # against the file on disk -- expansion itself happens upstream in
        # `dock2md expand-assembly`, never as a side effect of loading.
        "receptor_assembly",
        # DD-227: alias for the chemistry authority, named for what it
        # supplies rather than for the file that supplies it. Both in one
        # document is refused, so the vocabulary gains a spelling without
        # gaining a second concept.
        "ligand_chemistry",
    }


# ==========================================================
# CLI wiring smoke test
# ==========================================================


def test_cli_interactions_config_end_to_end(repo_root, tmp_path):
    receptor = tmp_path / "receptor.pdbqt"
    receptor.touch()
    docking_dir = tmp_path / "docking"
    docking_dir.mkdir()
    doc = {
        "docking": {"enabled": True, "receptor": str(receptor), "path": str(docking_dir)},
        "pose": "1-2",
        "output": {"interactions_csv": str(tmp_path / "out.csv")},
        "selection": {"top_percent": {"enabled": True, "value": 50}},
    }
    config_path = tmp_path / "config.yaml"
    config_path.write_text(yaml.safe_dump(doc))

    result = subprocess.run(
        [sys.executable, "-m", "dock2md", "interactions", "--config", str(config_path)],
        cwd=repo_root, capture_output=True, text=True,
    )
    assert result.returncode == 0, result.stderr


def test_cli_interactions_without_config_still_requires_flags(repo_root):
    result = subprocess.run(
        [sys.executable, "-m", "dock2md", "interactions"],
        cwd=repo_root, capture_output=True, text=True,
    )
    assert result.returncode != 0
    # DD-183 item 7: --output is checked first now that --receptor/--docking
    # aren't unconditionally required (an --interactions-csv-input run needs
    # neither).
    assert "--output is required" in result.stderr


def test_cli_interactions_invalid_pose_in_config_rejected(repo_root, tmp_path):
    receptor = tmp_path / "receptor.pdbqt"
    receptor.touch()
    docking_dir = tmp_path / "docking"
    docking_dir.mkdir()
    doc = {
        "docking": {"enabled": True, "receptor": str(receptor), "path": str(docking_dir)},
        "pose": "5-3",
        "output": {"interactions_csv": str(tmp_path / "out.csv")},
    }
    config_path = tmp_path / "config.yaml"
    config_path.write_text(yaml.safe_dump(doc))

    result = subprocess.run(
        [sys.executable, "-m", "dock2md", "interactions", "--config", str(config_path)],
        cwd=repo_root, capture_output=True, text=True,
    )
    assert result.returncode != 0
    assert "descending range" in result.stderr


# ==========================================================
# Backward compatibility
# ==========================================================


def test_pose_omitted_defaults_to_first_ranked_pose_unchanged(tmp_path):
    """
    `pose:` omitted entirely must behave exactly as before this
    checkpoint -- InteractionsConfig.poses default '1' (the docking
    engine's own first-ranked pose), unchanged.
    """
    cfg = load_existing_docking_config(_write_config(tmp_path, {}))
    assert cfg.poses == "1"


# Low-level pose-parsing/grammar tests (PoseSelector, parse_pose_token,
# parser.parse_pose_expression, and the documentation-examples check)
# now live in tests/unit/test_pose_selection.py, alongside the code
# they test in parser.py -- this file keeps only the config-loading/
# path-aware-wrapping concern (parse_pose_expression's thin wrapper
# here, tested above, still calls the real parser.parse_pose_expression).


# ==========================================================
# Shipped template (DD-053A): src/dock2md/templates/workflow_existing_docking.yaml
# ==========================================================


#: DD-170: shipped templates carry deliberate `***` placeholders so an
#: unedited copy cannot run. Tests about everything ELSE in a template
#: substitute real values first, exactly as they substitute real
#: receptor/ligand paths. The placeholders have their own tests.
_PLACEHOLDER_RESIDUES = ("A:GLU166", "A:HIS57", "A:LEU84", "A:VAL111")


def _fill_placeholders(node, _counter=None):
    """Recursively replace `A:***` with distinct real residues."""

    if _counter is None:
        _counter = iter(_PLACEHOLDER_RESIDUES)
    if isinstance(node, dict):
        return {k: _fill_placeholders(v, _counter) for k, v in node.items()}
    if isinstance(node, list):
        return [_fill_placeholders(v, _counter) for v in node]
    if isinstance(node, str) and "A:***" in node:
        return node.replace("A:***", next(_counter))
    return node


def test_shipped_existing_docking_template_parses(tmp_path):
    """
    The real, shipped template must stay valid against the real loader
    -- the same guarantee test_project_init.py/test_workflow_config.py
    already give the `run`-scoped templates.
    """
    template_path = (
        Path(__file__).parent.parent.parent
        / "src" / "dock2md" / "templates" / "workflow_existing_docking.yaml"
    )
    doc = _fill_placeholders(yaml.safe_load(template_path.read_text()))

    receptor = tmp_path / "receptor.pdbqt"
    receptor.touch()
    docking_dir = tmp_path / "docking"
    docking_dir.mkdir()
    doc["docking"]["receptor"] = str(receptor)
    doc["docking"]["path"] = str(docking_dir)
    doc["output"]["interactions_csv"] = str(tmp_path / "out.csv")

    path = tmp_path / "workflow.yaml"
    path.write_text(yaml.safe_dump(doc))
    cfg = load_existing_docking_config(path)

    assert cfg.poses == "1-3"
    # DD-166 (DD-127 policy): selection ships enabled: false -- the
    # example top_percent value is illustrative only, not applied.
    assert cfg.top_percent is None
    assert cfg.selection_unit == "compound"
    assert cfg.engine == "vina"
    assert cfg.include_hetatm is False
    assert cfg.validate is True
    assert cfg.fetch_pubchem is False
    assert cfg.identifier_source == "auto"
    # DD-166 (second pass): ranking ships enabled: true, mirroring
    # workflow_standard.yaml exactly -- ranking is not one of DD-127's
    # target-specific gates (score_gate/binding_requirements/
    # complex_requirements are; ranking itself ships active there too).
    # binding_requirements/complex_requirements themselves still ship
    # enabled: false, matching `selection` above.
    assert cfg.ranking_spec is not None
    assert cfg.ranking_spec.strategy == "weighted_rank_sum"
    #
    # DD-178/DD-179 deliberately changed this, and this pin is what caught
    # it. The three biology-dependent metrics now ship `enabled: false` in
    # BOTH workflow templates, so the shipped config resolves to the two
    # target-agnostic ones -- and the file is runnable as shipped instead of
    # refusing until five placeholder residues are edited.
    #
    # The DD-166 property this test exists for still holds and is what
    # matters: this template mirrors workflow_standard.yaml exactly. Both
    # ship the same two metrics enabled, the same ratio, and geometry off.
    #
    assert set(cfg.ranking_spec.metrics) == {"docking_score", "hydrogen_bonds"}
    assert cfg.ranking_spec.weights == pytest.approx((0.4 / 0.6, 0.2 / 0.6))
    assert cfg.ranking_spec.geometry.any_enabled is False
    assert cfg.eligibility_expression is None


# ====================================================================
# DD-183 item 7 -- complex_directory / interactions_csv_input inputs
# ====================================================================


def _write_config_raw(tmp_path: Path, doc: dict) -> Path:
    """Like _write_config but WITHOUT the default receptor/docking base --
    caller supplies the whole 'workflow' document."""

    path = tmp_path / "existing_docking.yaml"
    path.write_text(yaml.safe_dump(doc))
    return path


def test_complexes_is_an_alternative_to_docking(tmp_path):
    """No receptor at all -- confirmed unused by `_run_complex_directory`."""
    complex_dir = tmp_path / "complexes"
    complex_dir.mkdir()
    cfg = load_existing_docking_config(_write_config_raw(tmp_path, {
        "complexes": {"enabled": True, "path": str(complex_dir)},
        "output": {"interactions_csv": str(tmp_path / "out.csv")},
    }))
    assert cfg.complex_directory == complex_dir
    assert cfg.docking is None
    assert cfg.interactions_csv_input is None
    assert cfg.receptor is None


def test_interactions_csv_does_not_require_receptor(tmp_path):
    source = tmp_path / "source_interactions.csv"
    source.write_text("identifier,pose\n")
    (tmp_path / "source_interactions.summary.csv").write_text("identifier,pose\n")
    cfg = load_existing_docking_config(_write_config_raw(tmp_path, {
        "interactions_csv": {"enabled": True, "path": str(source)},
        "output": {"interactions_csv": str(tmp_path / "out.csv")},
    }))
    assert cfg.interactions_csv_input == source
    assert cfg.receptor is None
    assert cfg.docking is None


def test_receptor_stays_available_as_a_top_level_fallback(tmp_path):
    """
    `docking:` carries its own 'receptor'; `complexes:`/`interactions_csv:`
    have none of their own, but an optional top-level 'receptor:' is still
    accepted -- e.g. for a residue-referencing ranking metric used
    alongside 'interactions_csv:'.
    """
    receptor = tmp_path / "receptor.pdbqt"
    receptor.touch()
    source = tmp_path / "source_interactions.csv"
    source.write_text("identifier,pose\n")
    (tmp_path / "source_interactions.summary.csv").write_text("identifier,pose\n")
    cfg = load_existing_docking_config(_write_config_raw(tmp_path, {
        "receptor": str(receptor),
        "interactions_csv": {"enabled": True, "path": str(source)},
        "output": {"interactions_csv": str(tmp_path / "out.csv")},
    }))
    assert cfg.receptor == receptor


def test_two_input_modes_at_once_rejected(tmp_path):
    """Both `enabled: true` -- exactly one is required, not merely present."""
    receptor = tmp_path / "receptor.pdbqt"
    receptor.touch()
    docking_dir = tmp_path / "docking"
    docking_dir.mkdir()
    complex_dir = tmp_path / "complexes"
    complex_dir.mkdir()
    with pytest.raises(AnalysisWorkflowConfigError, match="exactly one of"):
        load_existing_docking_config(_write_config_raw(tmp_path, {
            "docking": {"enabled": True, "receptor": str(receptor), "path": str(docking_dir)},
            "complexes": {"enabled": True, "path": str(complex_dir)},
            "output": {"interactions_csv": str(tmp_path / "out.csv")},
        }))


def test_present_but_disabled_mode_does_not_count(tmp_path):
    """
    DD-183 item 7 (box:-style `enabled:` switch, not a bare-key
    presence check): a mode block can be present -- even with a real
    `path` -- and still not count if `enabled: false`. Its `path` is
    never read or validated (matches DD-178's "off is inert" rule) --
    the disabled block below points at a directory that doesn't exist,
    and that must not matter.
    """
    receptor = tmp_path / "receptor.pdbqt"
    receptor.touch()
    docking_dir = tmp_path / "docking"
    docking_dir.mkdir()
    cfg = load_existing_docking_config(_write_config_raw(tmp_path, {
        "docking": {"enabled": True, "receptor": str(receptor), "path": str(docking_dir)},
        "complexes": {"enabled": False, "path": "/nonexistent/does/not/matter"},
        "output": {"interactions_csv": str(tmp_path / "out.csv")},
    }))
    assert cfg.docking == docking_dir
    assert cfg.complex_directory is None


def test_no_input_mode_rejected(tmp_path):
    with pytest.raises(AnalysisWorkflowConfigError, match="exactly one of"):
        load_existing_docking_config(_write_config_raw(tmp_path, {
            "output": {"interactions_csv": str(tmp_path / "out.csv")},
        }))


def test_all_modes_disabled_rejected(tmp_path):
    with pytest.raises(AnalysisWorkflowConfigError, match="exactly one of"):
        load_existing_docking_config(_write_config_raw(tmp_path, {
            "docking": {"enabled": False, "receptor": "r.pdbqt", "path": "docking/"},
            "complexes": {"enabled": False, "path": "complexes/"},
            "output": {"interactions_csv": str(tmp_path / "out.csv")},
        }))


def test_input_mode_enabled_defaults_true_when_omitted(tmp_path):
    receptor = tmp_path / "receptor.pdbqt"
    receptor.touch()
    docking_dir = tmp_path / "docking"
    docking_dir.mkdir()
    cfg = load_existing_docking_config(_write_config_raw(tmp_path, {
        "docking": {"receptor": str(receptor), "path": str(docking_dir)},  # no explicit 'enabled'
        "output": {"interactions_csv": str(tmp_path / "out.csv")},
    }))
    assert cfg.docking == docking_dir


def test_enabled_mode_without_path_rejected(tmp_path):
    receptor = tmp_path / "receptor.pdbqt"
    receptor.touch()
    with pytest.raises(AnalysisWorkflowConfigError, match="has no 'path'"):
        load_existing_docking_config(_write_config_raw(tmp_path, {
            "docking": {"enabled": True, "receptor": str(receptor)},
            "output": {"interactions_csv": str(tmp_path / "out.csv")},
        }))


def test_unknown_key_inside_input_mode_rejected(tmp_path):
    receptor = tmp_path / "receptor.pdbqt"
    receptor.touch()
    with pytest.raises(AnalysisWorkflowConfigError, match="Unknown key"):
        load_existing_docking_config(_write_config_raw(tmp_path, {
            "docking": {"enabled": True, "receptor": str(receptor), "path": "docking/", "extra": "nope"},
            "output": {"interactions_csv": str(tmp_path / "out.csv")},
        }))


def test_docking_without_receptor_rejected(tmp_path):
    docking_dir = tmp_path / "docking"
    docking_dir.mkdir()
    with pytest.raises(AnalysisWorkflowConfigError, match="has no 'receptor'"):
        load_existing_docking_config(_write_config_raw(tmp_path, {
            "docking": {"enabled": True, "path": str(docking_dir)},
            "output": {"interactions_csv": str(tmp_path / "out.csv")},
        }))


def test_ranking_combined_with_complexes_rejected(tmp_path):
    """Score-based ranking metrics are refused in complexes: mode, while interaction-only ranking is accepted."""
    complex_dir = tmp_path / "complexes"
    complex_dir.mkdir()
    with pytest.raises(AnalysisWorkflowConfigError, match="pre-built complexes carry no docking score"):
        load_existing_docking_config(_write_config_raw(tmp_path, {
            "complexes": {"enabled": True, "path": str(complex_dir)},
            "output": {
                "interactions_csv": str(tmp_path / "out.csv"),
                "final_ranking_csv": str(tmp_path / "r.csv"),
            },
            "ranking": {
                "strategy": "single",
                "metrics": {"docking_score": {}},
            },
        }))

    cfg = load_existing_docking_config(_write_config_raw(tmp_path, {
        "complexes": {"enabled": True, "path": str(complex_dir)},
        "output": {
            "interactions_csv": str(tmp_path / "out.csv"),
            "final_ranking_csv": str(tmp_path / "r.csv"),
        },
        "ranking": {
            "strategy": "single",
            "metrics": {"hydrogen_bonds": {}},
        },
    }))
    assert cfg.ranking_spec is not None
    assert cfg.ranking_spec.metrics == ("hydrogen_bonds",)
    assert cfg.ranking_spec.primary_metric == "hydrogen_bonds"
