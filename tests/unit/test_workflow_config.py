"""
Unit tests for workflow_config.py strict YAML validation (DD-050 §5, §7).

Covers every frozen rejection plus chain-resolution behavior. Uses dummy
receptor/ligand paths for pure-validation cases (RunConfig does not stat
them) and a small programmatic receptor for chain-resolution cases.
"""

from __future__ import annotations

from pathlib import Path

import pytest
import yaml

from dock2md.workflow_config import WorkflowConfigError, load_workflow_config


def _atom(serial, name, resname, chain, resseq):
    # Exact PDB fixed columns (matches constants PDB_RES_NAME/CHAIN_ID/RES_ID).
    return f"ATOM  {serial:>5} {name:<4} {resname:>3} {chain}{resseq:>4}    0.000   0.000   0.000  1.00  0.00           C"


def _write_receptor(tmp_path):
    lines = [
        _atom(1, "N", "ASP", "A", 123),
        _atom(2, "CA", "GLU", "A", 166),
        _atom(3, "CA", "HIS", "A", 57),
        _atom(4, "CA", "HIS", "B", 57),   # HIS57 in TWO chains -> ambiguous
    ]
    path = tmp_path / "receptor.pdb"
    path.write_text("\n".join(lines) + "\n")
    return path


def _write_config(tmp_path, doc, receptor=None, default_box=True):
    if receptor is None:
        receptor = tmp_path / "receptor.pdb"
        if not receptor.exists():
            receptor.write_text(_atom(1, "N", "ASP", "A", 123) + "\n")
    base = {
        "receptor": str(receptor),
        "ligands": str(tmp_path / "ligs.sdf"),
        "output": {"interactions_csv": str(tmp_path / "out.csv")},
    }
    base.update(doc)
    # DD-464: a run with no docking box is refused, so a config that is not
    # about the box gets an explicit one. A test that supplies its own `box`
    # keeps it.
    # An explicit `docking: null` (or any non-mapping) is left alone: those tests
    # are about the type check, not the box.
    docking = base.get("docking", {})
    if default_box and isinstance(docking, dict):
        docking = dict(docking)
        docking.setdefault("box", {"center": [0.0, 0.0, 0.0], "size": [20.0, 20.0, 20.0]})
        base["docking"] = docking
    path = tmp_path / "workflow.yaml"
    path.write_text(yaml.safe_dump(base))
    return path


def _load(tmp_path, doc, receptor=None, cli_overrides=None, default_box=None):
    # A box in the YAML and one on the CLI is a conflict, so the helper's default
    # box stands down when the overrides carry a box mode of their own.
    if default_box is None:
        default_box = not any(
            k.startswith("autobox") or k == "box_center" for k in (cli_overrides or {})
        )
    return load_workflow_config(
        _write_config(tmp_path, doc, receptor, default_box=default_box),
        cli_overrides=cli_overrides,
    )


# ---------- valid minimal ----------


def test_minimal_docking_only_config(tmp_path):
    cfg = _load(tmp_path, {
        "docking": {"engine": "vina"},
        "score_gate": {"threshold": -7.0},
    })
    assert cfg.run_config.engine == "vina"
    assert cfg.run_config.score_threshold == -7.0
    assert cfg.ranking_spec is None
    assert cfg.eligibility_expression is None


def test_score_gate_optional_permissive(tmp_path):
    cfg = _load(tmp_path, {"docking": {"engine": "vina"}})
    assert cfg.run_config.score_threshold == float("inf")  # lower_is_better passes all


# ---------- unknown-key rejection ----------


def test_unknown_top_level_key(tmp_path):
    with pytest.raises(WorkflowConfigError, match="Unknown key"):
        _load(tmp_path, {"bananas": 3})


def test_unknown_docking_key(tmp_path):
    with pytest.raises(WorkflowConfigError, match="Unknown key"):
        _load(tmp_path, {"docking": {"engine": "vina", "nonsense": 1}})


def test_unknown_ranking_key(tmp_path):
    with pytest.raises(WorkflowConfigError, match="Unknown key"):
        _load(tmp_path, {
            "output": {"interactions_csv": str(tmp_path / "o.csv"),
                       "final_ranking_csv": str(tmp_path / "r.csv")},
            "ranking": {"strategy": "single", "metrics": ["docking_score"], "bogus": 1},
        })


# ---------- engine-specific options under wrong engine ----------


def test_gnina_score_under_non_gnina_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match="only valid for engine 'gnina'"):
        _load(tmp_path, {"docking": {"engine": "vina", "gnina_score": "cnnscore"}})


def test_engine_option_wrong_engine_rejected(tmp_path):
    # ga_run belongs to autodock4, not vina.
    with pytest.raises(WorkflowConfigError, match="not valid for engine 'vina'"):
        _load(tmp_path, {"docking": {"engine": "vina", "ga_run": 10}})


def test_engine_option_right_engine_accepted(tmp_path):
    cfg = _load(tmp_path, {"docking": {"engine": "autodock4", "ga_run": 10}})
    assert cfg.run_config.runner_kwargs == {"ga_run": 10}


# ---------- docking.timeout (DD-058B) ----------


@pytest.mark.parametrize("engine", ["vina", "smina", "gnina", "autodock4", "rdock"])
def test_docking_timeout_accepted_for_every_engine(tmp_path, engine):
    cfg = _load(tmp_path, {"docking": {"engine": engine, "timeout": 300}})
    assert cfg.run_config.runner_kwargs == {"timeout": 300.0}
    assert isinstance(cfg.run_config.runner_kwargs["timeout"], float)


def test_docking_timeout_absent_by_default(tmp_path):
    cfg = _load(tmp_path, {"docking": {"engine": "vina"}})
    assert "timeout" not in cfg.run_config.runner_kwargs


def test_docking_timeout_rejects_non_number(tmp_path):
    with pytest.raises(WorkflowConfigError, match="'docking.timeout' must be a number"):
        _load(tmp_path, {"docking": {"engine": "vina", "timeout": "300"}})


def test_docking_timeout_rejects_zero(tmp_path):
    with pytest.raises(WorkflowConfigError, match="must be a positive number of seconds"):
        _load(tmp_path, {"docking": {"engine": "vina", "timeout": 0}})


def test_docking_timeout_rejects_negative(tmp_path):
    with pytest.raises(WorkflowConfigError, match="must be a positive number of seconds"):
        _load(tmp_path, {"docking": {"engine": "vina", "timeout": -5}})


def test_docking_timeout_combined_with_engine_specific_option(tmp_path):
    cfg = _load(tmp_path, {"docking": {"engine": "rdock", "n_runs": 5, "timeout": 120}})
    assert cfg.run_config.runner_kwargs == {"n_runs": 5, "timeout": 120.0}


# ---------- docking-engine binary-path overrides (DD-060B) ----------


@pytest.mark.parametrize("engine,key", [
    ("vina", "vina_bin"), ("smina", "smina_bin"), ("gnina", "gnina_bin"),
    ("autodock4", "autodock4_bin"), ("autodock4", "autogrid4_bin"),
    ("autodock4", "mk_prepare_receptor_bin"),
    ("rdock", "rbcavity_bin"), ("rdock", "rbdock_bin"), ("rdock", "obabel_bin"),
])
def test_binary_override_accepted_for_owning_engine(tmp_path, engine, key):
    cfg = _load(tmp_path, {"docking": {"engine": engine, key: "/opt/bin/x"}})
    assert cfg.run_config.runner_kwargs == {key: "/opt/bin/x"}


def test_binary_override_rejected_for_wrong_engine(tmp_path):
    with pytest.raises(WorkflowConfigError, match="not valid for engine 'vina'"):
        _load(tmp_path, {"docking": {"engine": "vina", "rbdock_bin": "/opt/bin/rbdock"}})


def test_binary_override_rejects_non_string(tmp_path):
    with pytest.raises(WorkflowConfigError, match="'docking.vina_bin' must be a non-empty string"):
        _load(tmp_path, {"docking": {"engine": "vina", "vina_bin": 12345}})


def test_binary_override_rejects_empty_string(tmp_path):
    with pytest.raises(WorkflowConfigError, match="'docking.vina_bin' must be a non-empty string"):
        _load(tmp_path, {"docking": {"engine": "vina", "vina_bin": ""}})


def test_binary_override_absent_by_default(tmp_path):
    cfg = _load(tmp_path, {"docking": {"engine": "vina"}})
    assert "vina_bin" not in cfg.run_config.runner_kwargs


def test_binary_override_combined_with_tuning_and_timeout(tmp_path):
    cfg = _load(tmp_path, {
        "docking": {"engine": "vina", "vina_bin": "/opt/bin/vina",
                    "exhaustiveness": 16, "timeout": 60},
    })
    assert cfg.run_config.runner_kwargs == {
        "vina_bin": "/opt/bin/vina", "exhaustiveness": 16, "timeout": 60.0,
    }


def test_multiple_autodock4_binary_overrides_together(tmp_path):
    cfg = _load(tmp_path, {"docking": {
        "engine": "autodock4",
        "autodock4_bin": "/opt/bin/autodock4",
        "autogrid4_bin": "/opt/bin/autogrid4",
        "mk_prepare_receptor_bin": "/opt/bin/mk_prepare_receptor.py",
    }})
    assert cfg.run_config.runner_kwargs == {
        "autodock4_bin": "/opt/bin/autodock4",
        "autogrid4_bin": "/opt/bin/autogrid4",
        "mk_prepare_receptor_bin": "/opt/bin/mk_prepare_receptor.py",
    }


# ---------- ranking metric rejections ----------


def _ranking_doc(tmp_path, ranking):
    return {
        "output": {"interactions_csv": str(tmp_path / "o.csv"),
                   "final_ranking_csv": str(tmp_path / "r.csv")},
        "ranking": ranking,
    }


def test_gnina_only_metric_under_non_gnina(tmp_path):
    with pytest.raises(WorkflowConfigError, match="GNINA-only"):
        _load(tmp_path, _ranking_doc(tmp_path, {
            "strategy": "single", "metrics": ["cnn_affinity"],
        }))


def test_duplicate_metric_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match="Duplicate ranking metric"):
        _load(tmp_path, _ranking_doc(tmp_path, {
            "strategy": "lexicographic",
            "metrics": ["docking_score", "docking_score"],
        }))


def test_lexicographic_requires_two_metrics(tmp_path):
    with pytest.raises(WorkflowConfigError, match="two or more metrics"):
        _load(tmp_path, _ranking_doc(tmp_path, {
            "strategy": "lexicographic", "metrics": ["docking_score"],
        }))


def test_single_strategy_rejects_more_than_one_metric(tmp_path):
    """
    DD-178: `single` used to accept any number of metrics and rank by
    whichever was written first, silently ignoring the rest.
    """

    with pytest.raises(WorkflowConfigError, match="exactly one metric"):
        _load(tmp_path, _ranking_doc(tmp_path, {
            "strategy": "single",
            "metrics": ["docking_score", "docking_score_per_heavy_atom"],
        }))


def test_direction_override_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match="direction"):
        _load(tmp_path, _ranking_doc(tmp_path, {
            "strategy": "single",
            "metrics": [{"name": "docking_score", "direction": "higher_is_better"}],
        }))


def test_fingerprint_similarity_without_reference(tmp_path):
    with pytest.raises(WorkflowConfigError, match="fingerprint_reference"):
        _load(tmp_path, _ranking_doc(tmp_path, {
            "strategy": "lexicographic",
            "metrics": ["docking_score", "fingerprint_similarity"],
        }))


def test_key_contact_metric_without_key_contacts(tmp_path):
    with pytest.raises(WorkflowConfigError, match="key_contacts"):
        _load(tmp_path, _ranking_doc(tmp_path, {
            "strategy": "lexicographic",
            "metrics": ["docking_score", "key_contact_satisfaction"],
        }))


def test_primary_metric_interaction_derived_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match="interaction-derived"):
        _load(tmp_path, _ranking_doc(tmp_path, {
            "strategy": "single", "metrics": ["docking_score"],
            "primary_metric": "fingerprint_similarity",
        }))


# ---------- weighted_rank_sum weights ----------


def test_weights_are_relative_and_normalized(tmp_path):
    """
    DD-178 SUPERSEDES `test_weighted_rank_sum_weights_must_sum_to_one`.

    Weights no longer have to sum to 1.0 -- they express a ratio and are
    divided by their own total, which is what allows a metric to be switched
    off without hand-renormalizing every other weight in the section.
    """

    config = _load(tmp_path, _ranking_doc(tmp_path, {
        "strategy": "weighted_rank_sum",
        "metrics": ["docking_score", "docking_score_per_heavy_atom"],
        "weights": [0.5, 0.4],
    }))

    assert config.ranking_spec.weights == pytest.approx((0.5 / 0.9, 0.4 / 0.9))
    assert sum(config.ranking_spec.weights) == pytest.approx(1.0)


def test_weights_that_already_sum_to_one_are_left_exactly_alone(tmp_path):
    """
    The backward-compatibility guarantee DD-178 rests on: every config that
    was valid before it already summed to 1.0, and normalizing such a set
    returns it unchanged, so no existing run's ranking moves.
    """

    config = _load(tmp_path, _ranking_doc(tmp_path, {
        "strategy": "weighted_rank_sum",
        "metrics": ["docking_score", "docking_score_per_heavy_atom"],
        "weights": [0.7, 0.3],
    }))

    assert config.ranking_spec.weights == (0.7, 0.3)


def test_all_zero_weights_are_refused(tmp_path):
    """Relative weights make an all-zero set meaningless, not uniform."""

    with pytest.raises(WorkflowConfigError, match="above zero"):
        _load(tmp_path, _ranking_doc(tmp_path, {
            "strategy": "weighted_rank_sum",
            "metrics": ["docking_score", "docking_score_per_heavy_atom"],
            "weights": [0.0, 0.0],
        }))


def test_weighted_rank_sum_negative_weight(tmp_path):
    with pytest.raises(WorkflowConfigError, match="negative"):
        _load(tmp_path, _ranking_doc(tmp_path, {
            "strategy": "weighted_rank_sum",
            "metrics": ["docking_score", "docking_score_per_heavy_atom"],
            "weights": [1.5, -0.5],
        }))


def test_weighted_rank_sum_rejects_bool_weight(tmp_path):
    # YAML `true`/`false` must NOT be silently coerced to 1.0/0.0 weights.
    with pytest.raises(WorkflowConfigError, match="must be a real number"):
        _load(tmp_path, _ranking_doc(tmp_path, {
            "strategy": "weighted_rank_sum",
            "metrics": ["docking_score", "docking_score_per_heavy_atom"],
            "weights": [True, False],
        }))


def test_weighted_rank_sum_wrong_weight_count(tmp_path):
    with pytest.raises(WorkflowConfigError, match="must match"):
        _load(tmp_path, _ranking_doc(tmp_path, {
            "strategy": "weighted_rank_sum",
            "metrics": ["docking_score", "docking_score_per_heavy_atom"],
            "weights": [1.0],
        }))


def test_weights_rejected_for_non_weighted_strategy(tmp_path):
    with pytest.raises(WorkflowConfigError, match="only valid for weighted_rank_sum"):
        _load(tmp_path, _ranking_doc(tmp_path, {
            "strategy": "rank_sum",
            "metrics": ["docking_score", "docking_score_per_heavy_atom"],
            "weights": [0.5, 0.5],
        }))


def test_valid_weighted_rank_sum(tmp_path):
    cfg = _load(tmp_path, _ranking_doc(tmp_path, {
        "strategy": "weighted_rank_sum",
        "metrics": ["docking_score", "docking_score_per_heavy_atom"],
        "weights": [0.6, 0.4],
    }))
    assert cfg.ranking_spec.weights == (0.6, 0.4)


# ---------- duplicate key contacts (DD-051 §3) ----------


def test_duplicate_key_contact_equal_weights_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match="Duplicate key contact"):
        _load(tmp_path, _ranking_doc(tmp_path, {
            "strategy": "single", "metrics": ["key_contact_satisfaction"],
            "key_contacts": [
                {"residue": "A:ASP123", "weight": 1.0},
                {"residue": "A:ASP123", "weight": 1.0},
            ],
        }))


def test_duplicate_key_contact_different_weights_rejected(tmp_path):
    # Weights are irrelevant to duplicate detection -- an exact-duplicate
    # predicate is rejected regardless of whether the weights match.
    with pytest.raises(WorkflowConfigError, match="Duplicate key contact"):
        _load(tmp_path, _ranking_doc(tmp_path, {
            "strategy": "single", "metrics": ["key_contact_satisfaction"],
            "key_contacts": [
                {"residue": "A:ASP123", "weight": 1.0},
                {"residue": "A:ASP123", "weight": 3.0},
            ],
        }))


def test_duplicate_key_contact_chain_qualified_interaction_type_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match="Duplicate key contact"):
        _load(tmp_path, _ranking_doc(tmp_path, {
            "strategy": "single", "metrics": ["key_contact_satisfaction"],
            "key_contacts": [
                {"residue": "A:ASP123", "interaction_type": "hydrogen_bond", "weight": 1.0},
                {"residue": "A:ASP123", "interaction_type": "hydrogen_bond", "weight": 1.0},
            ],
        }))


def test_duplicate_key_contact_chainless_resolves_to_same_canonical_rejected(tmp_path):
    """A chain-qualified declaration and a chainless declaration resolving to the SAME residue are duplicates."""
    receptor = _write_receptor(tmp_path)
    with pytest.raises(WorkflowConfigError, match="Duplicate key contact"):
        _load(tmp_path, _ranking_doc(tmp_path, {
            "strategy": "single", "metrics": ["key_contact_satisfaction"],
            "key_contacts": [
                {"residue": "A:ASP123", "weight": 1.0},
                {"residue": "ASP123", "weight": 1.0},  # chainless -> resolves to A:ASP123 (unique)
            ],
        }), receptor=receptor)


def test_generic_and_interaction_type_specific_contact_for_same_residue_both_allowed(tmp_path):
    """A generic residue-engagement contact and an interaction-type-specific contact are NOT exact duplicates (out of scope for v1)."""
    cfg = _load(tmp_path, _ranking_doc(tmp_path, {
        "strategy": "single", "metrics": ["key_contact_satisfaction"],
        "key_contacts": [
            {"residue": "A:ASP123", "weight": 1.0},
            {"residue": "A:ASP123", "interaction_type": "hydrogen_bond", "weight": 1.0},
        ],
    }))
    assert len(cfg.key_contacts.contacts) == 2


# ---------- DD-165: complex_generation -- organizational alternate spelling ----------
#
# Purely additive: score_gate/complex_reconstruction/interactions.poses_
# per_compound grouped under one section, merged to the exact same flat
# keys before any other parsing runs. No new RunConfig field.


def test_complex_generation_groups_poses_score_gate_and_reconstruction(tmp_path):
    cfg = _load(tmp_path, {"complex_generation": {
        "enabled": True,
        "poses_per_compound": 3,
        "score_gate": {"enabled": True, "threshold": -7.0},
        "reconstruction": {"include_hetatm": True, "validate": False},
    }})
    ec = cfg.effective_configuration
    assert ec["poses_per_compound"] == 3
    assert ec["score_threshold"] == -7.0
    assert ec["include_hetatm"] is True
    assert ec["validate"] is False


def test_complex_generation_matches_equivalent_flat_spelling(tmp_path):
    grouped = _load(tmp_path, {"complex_generation": {
        "poses_per_compound": 2,
        "reconstruction": {"validate": False},
    }}).effective_configuration
    flat = _load(tmp_path, {
        "interactions": {"poses_per_compound": 2},
        "complex_reconstruction": {"validate": False},
    }).effective_configuration
    assert grouped["poses_per_compound"] == flat["poses_per_compound"]
    assert grouped["validate"] == flat["validate"]


def test_complex_generation_enabled_false_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match="no independent on/off state"):
        _load(tmp_path, {"complex_generation": {"enabled": False}})


def test_complex_generation_poses_per_compound_dual_spelling_conflict(tmp_path):
    with pytest.raises(WorkflowConfigError, match="exactly one place"):
        _load(tmp_path, {
            "complex_generation": {"poses_per_compound": 3},
            "interactions": {"poses_per_compound": 5},
        })


def test_complex_generation_score_gate_dual_spelling_conflict(tmp_path):
    with pytest.raises(WorkflowConfigError, match="exactly one place"):
        _load(tmp_path, {
            "complex_generation": {"score_gate": {"enabled": True, "threshold": -5.0}},
            "score_gate": {"enabled": True, "threshold": -7.0},
        })


def test_complex_generation_reconstruction_dual_spelling_conflict(tmp_path):
    with pytest.raises(WorkflowConfigError, match="exactly one place"):
        _load(tmp_path, {
            "complex_generation": {"reconstruction": {"validate": False}},
            "complex_reconstruction": {"validate": True},
        })


def test_complex_generation_absent_is_a_safe_no_op(tmp_path):
    cfg = _load(tmp_path, {})
    assert cfg.effective_configuration["poses_per_compound"] == 1


def test_complex_generation_unknown_key_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match="Unknown key"):
        _load(tmp_path, {"complex_generation": {"bogus": 1}})


# ---------- DD-165: box modes as visible {enabled, ...} mappings ----------
#
# Additive YAML-surface-only alternative to the flat shape below -- every
# case here must resolve to the IDENTICAL RunConfig the flat shape already
# produces, since `_reshape_box_section` reshapes to the flat shape before
# any other box logic runs.


def test_box_center_mapping_shape_enabled_true(tmp_path):
    cfg = _load(tmp_path, {"docking": {"box": {
        "center": {"enabled": True, "coordinates": [1.0, 2.0, 3.0], "size": [10.0, 10.0, 10.0]},
    }}})
    assert cfg.run_config.box_center == (1.0, 2.0, 3.0)
    assert cfg.run_config.box_size == (10.0, 10.0, 10.0)


def test_box_center_mapping_shape_enabled_false_leaves_no_box_and_is_refused(tmp_path):
    # DD-464: a disabled center is no box at all. It used to fall back to the
    # receptor centroid without a word; now the run is refused.
    with pytest.raises(WorkflowConfigError, match="No docking box was given"):
        _load(tmp_path, {"docking": {"box": {
            "center": {"enabled": False, "coordinates": [1.0, 2.0, 3.0]},
        }}})


def test_box_center_mapping_enabled_absent_defaults_to_active(tmp_path):
    cfg = _load(tmp_path, {"docking": {"box": {
        "center": {"coordinates": [1.0, 2.0, 3.0]},
    }}})
    assert cfg.run_config.box_center == (1.0, 2.0, 3.0)


def test_box_center_mapping_enabled_true_without_coordinates_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match="coordinates"):
        _load(tmp_path, {"docking": {"box": {"center": {"enabled": True}}}})


def test_box_center_mapping_unknown_key_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match="Unknown key"):
        _load(tmp_path, {"docking": {"box": {
            "center": {"coordinates": [1.0, 2.0, 3.0], "bogus": 1},
        }}})


def test_box_center_size_defined_both_nested_and_top_level_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match="exactly one place"):
        _load(tmp_path, {"docking": {"box": {
            "center": {"coordinates": [1.0, 2.0, 3.0], "size": [5.0, 5.0, 5.0]},
            "size": [9.0, 9.0, 9.0],
        }}})


def test_box_autobox_ligand_mapping_shape(tmp_path):
    ligand_ref = tmp_path / "ref.sdf"
    ligand_ref.write_text("dummy")
    cfg = _load(tmp_path, {"docking": {"box": {
        "autobox_ligand": {"enabled": True, "file": str(ligand_ref)},
    }}})
    assert cfg.run_config.autobox_ligand == ligand_ref


def test_box_autobox_receptor_mapping_shape_with_ligand(tmp_path):
    cfg = _load(tmp_path, {"docking": {"box": {
        "autobox_receptor": {"enabled": True, "ligand": "A:E20:604"},
    }}})
    assert cfg.run_config.autobox_receptor is True
    assert cfg.run_config.autobox_receptor_ligand == "A:E20:604"


def test_box_autobox_receptor_ligand_defined_both_nested_and_top_level_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match="exactly one place"):
        _load(tmp_path, {"docking": {"box": {
            "autobox_receptor": {"enabled": True, "ligand": "A:E20:604"},
            "autobox_receptor_ligand": "A:E20:605",
        }}})


def test_box_autobox_receptor_mapping_shape_enabled_false_leaves_no_box_and_is_refused(tmp_path):
    # DD-464: see the center test above.
    with pytest.raises(WorkflowConfigError, match="No docking box was given"):
        _load(tmp_path, {"docking": {"box": {
            "autobox_receptor": {"enabled": False},
        }}})


def test_box_autobox_residues_mapping_shape(tmp_path):
    receptor = tmp_path / "receptor.pdb"
    receptor.write_text(
        "ATOM      1  CA  HIS A  41       0.000   0.000   0.000  1.00  0.00           C\n"
    )
    cfg = _load(tmp_path, {"docking": {"box": {
        "autobox_residues": {"enabled": True, "residues": ["A:HIS41"]},
    }}}, receptor=receptor)
    assert cfg.run_config.autobox_residues == ("A:HIS41",)


def test_box_mixed_mapping_and_flat_shapes_still_conflict(tmp_path):
    """A nested-shape mode and a flat-shape mode both active is still the same conflict."""
    with pytest.raises(WorkflowConfigError, match="Conflicting box"):
        _load(tmp_path, {"docking": {"box": {
            "center": {"enabled": True, "coordinates": [1.0, 2.0, 3.0]},
            "autobox_receptor": True,
        }}})


# ---------- DD-165: binding_requirements/complex_requirements may coexist ----------
#
# Relaxed from "at most one PRESENT" to "at most one ENABLED" -- a
# template may ship both forms side by side, each clearly labeled with
# its own real `enabled`, as long as at most one resolves active.


def test_binding_and_complex_requirements_both_disabled_coexist(tmp_path):
    receptor = _write_receptor(tmp_path)
    cfg = _load(tmp_path, {
        "meta": {"schema_version": 2},
        "binding_requirements": {
            "enabled": False, "essential_residues": [{"residue": "A:ASP123"}],
        },
        "complex_requirements": {
            "enabled": False, "mandatory": {"residue": "A:GLU166"},
        },
    }, receptor=receptor)
    assert cfg.eligibility_expression is None


def test_binding_and_complex_requirements_exactly_one_enabled_compiles_it(tmp_path):
    receptor = _write_receptor(tmp_path)
    cfg = _load(tmp_path, {
        "meta": {"schema_version": 2},
        "binding_requirements": {
            "enabled": True, "essential_residues": [{"residue": "A:ASP123"}],
        },
        "complex_requirements": {
            "enabled": False, "mandatory": {"residue": "A:GLU166"},
        },
    }, receptor=receptor)
    assert cfg.eligibility_expression is not None
    assert "ASP123" in cfg.eligibility_expression_text


def test_binding_and_complex_requirements_both_enabled_rejected(tmp_path):
    receptor = _write_receptor(tmp_path)
    with pytest.raises(WorkflowConfigError, match="at most one may be ENABLED"):
        _load(tmp_path, {
            "meta": {"schema_version": 2},
            "binding_requirements": {
                "enabled": True, "essential_residues": [{"residue": "A:ASP123"}],
            },
            "complex_requirements": {
                "enabled": True, "mandatory": {"residue": "A:GLU166"},
            },
        }, receptor=receptor)


def test_old_eligibility_still_conflicts_with_an_active_new_section(tmp_path):
    """The three-way exclusivity (not just the two new-vocabulary sections) is unchanged."""
    receptor = _write_receptor(tmp_path)
    with pytest.raises(WorkflowConfigError, match="at most one may be ENABLED"):
        _load(tmp_path, {
            "eligibility": {"mandatory": {"residue": "A:ASP123"}},
            "binding_requirements": {
                "enabled": True, "essential_residues": [{"residue": "A:GLU166"}],
            },
        }, receptor=receptor)


# ---------- box conflicts ----------


def test_box_center_and_autobox_conflict(tmp_path):
    with pytest.raises(WorkflowConfigError, match="mutually exclusive"):
        _load(tmp_path, {"docking": {"engine": "vina",
                                     "box": {"center": [0, 0, 0], "autobox_ligand": "ref.sdf"}}})


def test_yaml_box_plus_cli_box_conflict(tmp_path):
    with pytest.raises(WorkflowConfigError, match="Conflicting box"):
        _load(tmp_path,
              {"docking": {"engine": "vina", "box": {"center": [0, 0, 0], "size": [20, 20, 20]}}},
              cli_overrides={"box_center": [1, 1, 1]})


def test_cli_box_size_overrides_yaml_box_center_size_no_conflict(tmp_path):
    """
    DD-051 §2: box_size/box_padding are companion tuning parameters, not
    competing box "definitions" -- a CLI --box-size alone (no --box-center/
    --autobox-ligand) does NOT trigger the box-definition conflict, and
    correctly overrides a YAML-sourced box's size while keeping the YAML's
    center. Previously this override was silently dropped entirely.
    """
    cfg = _load(tmp_path,
                {"docking": {"engine": "vina", "box": {"center": [0, 0, 0], "size": [20, 20, 20]}}},
                cli_overrides={"box_size": [30, 30, 30]})
    assert cfg.run_config.box_center == (0.0, 0.0, 0.0)
    assert cfg.run_config.box_size == (30.0, 30.0, 30.0)


def test_cli_box_padding_overrides_yaml_autobox_padding_no_conflict(tmp_path):
    ligand_ref = tmp_path / "ref.sdf"
    ligand_ref.write_text("dummy")
    cfg = _load(tmp_path,
                {"docking": {"engine": "vina",
                             "box": {"autobox_ligand": str(ligand_ref), "padding": 4.0}}},
                cli_overrides={"box_padding": 6.0})
    assert cfg.run_config.autobox_ligand == ligand_ref
    assert cfg.run_config.box_padding == 6.0


# ---------- DD-054D: autobox_receptor ----------


def test_autobox_receptor_valid(tmp_path):
    cfg = _load(tmp_path, {"docking": {"engine": "vina", "box": {"autobox_receptor": True}}})
    assert cfg.run_config.autobox_receptor is True
    assert cfg.run_config.autobox_receptor_ligand is None
    assert cfg.run_config.autobox_ligand is None
    assert cfg.run_config.box_center is None


def test_autobox_receptor_with_disambiguation_ligand(tmp_path):
    cfg = _load(tmp_path, {"docking": {"engine": "vina", "box": {
        "autobox_receptor": True, "autobox_receptor_ligand": "A:E20:604",
    }}})
    assert cfg.run_config.autobox_receptor is True
    assert cfg.run_config.autobox_receptor_ligand == "A:E20:604"


def test_autobox_receptor_with_padding(tmp_path):
    cfg = _load(tmp_path, {"docking": {"engine": "vina", "box": {
        "autobox_receptor": True, "padding": 6.0,
    }}})
    assert cfg.run_config.box_padding == 6.0


def test_autobox_receptor_false_behaves_as_absent_and_is_refused_alone(tmp_path):
    # DD-464: `false` is the same as absent, and absent is no box mode.
    with pytest.raises(WorkflowConfigError, match="No docking box was given"):
        _load(tmp_path, {"docking": {"engine": "vina", "box": {"autobox_receptor": False}}})
    cfg = _load(tmp_path, {"docking": {"engine": "vina", "box": {
        "autobox_receptor": False, "center": [1.0, 2.0, 3.0],
    }}})
    assert cfg.run_config.autobox_receptor is False
    assert cfg.run_config.box_center == (1.0, 2.0, 3.0)
    assert cfg.run_config.autobox_ligand is None


def test_autobox_receptor_wrong_type_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match="must be a boolean"):
        _load(tmp_path, {"docking": {"engine": "vina", "box": {"autobox_receptor": "yes"}}})


def test_autobox_receptor_ligand_wrong_type_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match="non-empty string"):
        _load(tmp_path, {"docking": {"engine": "vina", "box": {
            "autobox_receptor": True, "autobox_receptor_ligand": 123,
        }}})


def test_autobox_receptor_ligand_empty_string_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match="non-empty string"):
        _load(tmp_path, {"docking": {"engine": "vina", "box": {
            "autobox_receptor": True, "autobox_receptor_ligand": "   ",
        }}})


def test_autobox_receptor_and_center_conflict(tmp_path):
    with pytest.raises(WorkflowConfigError, match="mutually exclusive"):
        _load(tmp_path, {"docking": {"engine": "vina", "box": {
            "autobox_receptor": True, "center": [0, 0, 0],
        }}})


def test_autobox_receptor_and_autobox_ligand_conflict(tmp_path):
    with pytest.raises(WorkflowConfigError, match="mutually exclusive"):
        _load(tmp_path, {"docking": {"engine": "vina", "box": {
            "autobox_receptor": True, "autobox_ligand": "ref.sdf",
        }}})


def test_cli_autobox_receptor_and_yaml_box_conflict(tmp_path):
    with pytest.raises(WorkflowConfigError, match="Conflicting box"):
        _load(tmp_path,
              {"docking": {"engine": "vina", "box": {"center": [0, 0, 0]}}},
              cli_overrides={"autobox_receptor": True})


def test_cli_autobox_receptor_and_cli_box_center_conflict(tmp_path):
    # DD-132: the exclusivity rule moved to validation.validate_exclusive_
    # box_modes, so the framing sentence changed while the rule did not.
    # Assert the semantic content -- that it conflicts and which flags --
    # rather than the exact wording of one layer's prefix.
    with pytest.raises(WorkflowConfigError, match="mutually exclusive"):
        _load(tmp_path, {"docking": {"engine": "vina"}},
              cli_overrides={"autobox_receptor": True, "box_center": [0, 0, 0]})


def test_cli_autobox_receptor_resolves(tmp_path):
    cfg = _load(tmp_path, {"docking": {"engine": "vina"}},
                cli_overrides={"autobox_receptor": True, "autobox_receptor_ligand": "A:E20:604"})
    assert cfg.run_config.autobox_receptor is True
    assert cfg.run_config.autobox_receptor_ligand == "A:E20:604"


def test_cli_box_padding_overrides_yaml_autobox_receptor_padding(tmp_path):
    cfg = _load(tmp_path, {"docking": {"engine": "vina", "box": {
        "autobox_receptor": True, "padding": 4.0,
    }}}, cli_overrides={"box_padding": 8.0})
    assert cfg.run_config.autobox_receptor is True
    assert cfg.run_config.box_padding == 8.0


# ---------- interactions disabled ----------


def test_interaction_metric_while_interactions_disabled(tmp_path):
    doc = _ranking_doc(tmp_path, {
        "strategy": "lexicographic",
        "metrics": ["docking_score", "key_contact_satisfaction"],
        "key_contacts": [{"residue": "A:ASP123"}],
    })
    doc["interactions"] = {"enabled": False}
    with pytest.raises(WorkflowConfigError, match="interactions.enabled is false"):
        _load(tmp_path, doc)


def test_eligibility_while_interactions_disabled(tmp_path):
    doc = {"eligibility": {"mandatory": {"residue": "A:ASP123"}},
           "interactions": {"enabled": False}}
    with pytest.raises(WorkflowConfigError, match="interactions"):
        _load(tmp_path, doc)


# ---------- chain resolution (DD-050 §5) ----------


def test_chain_qualified_residue_passes(tmp_path):
    receptor = _write_receptor(tmp_path)
    cfg = _load(tmp_path, {"eligibility": {"mandatory": {"residue": "A:ASP123",
                                                         "interaction_type": "hydrogen_bond"}}},
                receptor=receptor)
    assert "A:ASP123:hydrogen_bond" in cfg.eligibility_expression_text


def test_chainless_unique_residue_resolves(tmp_path):
    receptor = _write_receptor(tmp_path)
    cfg = _load(tmp_path, {"eligibility": {"mandatory": {"residue": "GLU166"}}},
                receptor=receptor)
    assert "A:GLU166" in cfg.eligibility_expression_text


def test_chainless_ambiguous_residue_rejected(tmp_path):
    receptor = _write_receptor(tmp_path)
    with pytest.raises(WorkflowConfigError, match="ambiguous"):
        _load(tmp_path, {"eligibility": {"mandatory": {"residue": "HIS57"}}}, receptor=receptor)


def test_chainless_unmatched_residue_rejected(tmp_path):
    receptor = _write_receptor(tmp_path)
    with pytest.raises(WorkflowConfigError, match="matches no residue"):
        _load(tmp_path, {"eligibility": {"mandatory": {"residue": "TRP999"}}}, receptor=receptor)


# ---------- committed example template ----------


def _write_reference_dataset(tmp_path):
    """Build a valid reference interactions dataset via the real writer (schema-correct)."""
    from dock2md.interaction_dataset import (
        InteractionDatasetWriter, InteractionRecord, ProcessingSummaryRecord,
    )

    csv_path = tmp_path / "reference" / "interactions.csv"
    with InteractionDatasetWriter(csv_path, overwrite=True) as writer:
        writer.write_records([InteractionRecord(
            identifier="known_binder", pose=1,
            docking_engine="vina", score_name="vina_affinity", score_value=-9.0,
            score_direction="lower_is_better", score_units="kcal/mol",
            protein_chain="A", protein_resname="ASP", protein_resnum=123,
            ligand_chain="Z", ligand_resname="LIG", ligand_resnum=1,
            interaction_type="hydrogen_bond", protein_atom_ids="1", ligand_atom_ids="2",
            distance=2.9, angle=None, chemistry_basis="reference_chemistry",
        )])
        writer.write_summary(ProcessingSummaryRecord(
            identifier="known_binder", pose=1, cid=None, ligand_source="explicit_ligand",
            status="ok", interaction_count=1, chemistry_basis="reference_chemistry",
        ))
    return csv_path


def test_committed_example_workflow_parses(tmp_path):
    """The docs/examples/workflow_legacy_v1.yaml template must stay valid against the parser."""
    example = Path(__file__).parent.parent.parent / "docs" / "examples" / "workflow_legacy_v1.yaml"
    doc = yaml.safe_load(example.read_text())

    receptor = tmp_path / "receptor.pdb"
    receptor.write_text("\n".join([
        _atom(1, "N", "ASP", "A", 123), _atom(2, "CA", "GLU", "A", 166), _atom(3, "CA", "HIS", "A", 57),
    ]) + "\n")  # the example's residues exist in the receptor (DD-353 checks chain-qualified ones)
    ref_csv = _write_reference_dataset(tmp_path)

    doc["receptor"] = str(receptor)
    doc["ligands"] = str(tmp_path / "library.sdf")
    doc["output"]["interactions_csv"] = str(tmp_path / "interactions.csv")
    doc["output"]["final_ranking_csv"] = str(tmp_path / "final_ranking.csv")
    doc["output"]["run_manifest"] = str(tmp_path / "manifest.json")
    doc["ranking"]["fingerprint_reference"]["interactions_csv"] = str(ref_csv)

    path = tmp_path / "workflow.yaml"
    path.write_text(yaml.safe_dump(doc))
    cfg = load_workflow_config(path)

    assert cfg.ranking_spec.strategy == "rank_sum"
    assert "docking_score_per_heavy_atom" in cfg.ranking_spec.metrics
    assert cfg.eligibility_expression is not None
    assert cfg.key_contacts is not None


# ---------- meta / schema_version (DD-052B-1) ----------


def test_legacy_workflow_without_meta_loads_unchanged(tmp_path):
    """A workflow file with no `meta:` section is legacy/pre-policy, not invalid."""
    cfg = _load(tmp_path, {"docking": {"engine": "vina"}, "score_gate": {"threshold": -7.0}})
    assert cfg.schema_version is None


def test_valid_schema_version_accepted(tmp_path):
    cfg = _load(tmp_path, {
        "meta": {"schema_version": 1},
        "docking": {"engine": "vina"},
        "score_gate": {"threshold": -7.0},
    })
    assert cfg.schema_version == 1


def test_meta_unknown_key_rejected(tmp_path):
    """
    `meta:`'s key vocabulary is CLOSED (`_META_KEYS`), exactly like
    every other section -- `schema_version` is the only allowed key
    today; an unrecognized key (even a plausible future one like
    `author`) is a hard error, never silently accepted-but-unvalidated.
    """
    with pytest.raises(WorkflowConfigError, match="Unknown key"):
        _load(tmp_path, {"meta": {"schema_version": 1, "author": "someone"}})


def test_meta_unknown_key_caught_before_missing_schema_version(tmp_path):
    """
    `meta:`'s closed key set is checked before schema_version's own
    required-field check -- an unrecognized key surfaces first, never
    masked by (or accumulated with) the separate missing-schema_version
    error.
    """
    with pytest.raises(WorkflowConfigError, match="Unknown key"):
        _load(tmp_path, {"meta": {"author": "someone"}})


def test_meta_empty_missing_schema_version_is_hard_error(tmp_path):
    with pytest.raises(WorkflowConfigError, match="schema_version.*required"):
        _load(tmp_path, {"meta": {}})


@pytest.mark.parametrize("bad_value", ["1", 1.0, None, True, False, "abc"])
def test_wrong_schema_version_type_rejected_no_coercion(tmp_path, bad_value):
    with pytest.raises(WorkflowConfigError, match="schema_version.*must be a YAML integer"):
        _load(tmp_path, {"meta": {"schema_version": bad_value}})


def test_unsupported_future_schema_version_rejected(tmp_path):
    # DD-074A bumped the current schema version 1 -> 2 (new ranking-
    # vocabulary support) -- 2 is now real and valid, so the "future,
    # unsupported" probe moves to 3.
    with pytest.raises(WorkflowConfigError, match="not supported"):
        _load(tmp_path, {"meta": {"schema_version": 3}})


def test_unsupported_retired_schema_version_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match="no longer supported"):
        _load(tmp_path, {"meta": {"schema_version": 0}})


def test_meta_not_a_mapping_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match="'meta' must be a mapping"):
        _load(tmp_path, {"meta": "not-a-mapping"})


def test_meta_null_rejected_not_treated_as_absent(tmp_path):
    """
    `meta: null` must fail the mapping-type check, never be silently
    coalesced to "meta absent" the way some other optional sections'
    `document.get(x) or {}` pattern would.
    """
    with pytest.raises(WorkflowConfigError, match="'meta' must be a mapping"):
        _load(tmp_path, {"meta": None})


def test_unknown_top_level_section_still_rejected_alongside_meta(tmp_path):
    """Adding `meta` to the allowed top-level keys must not weaken unknown-section rejection."""
    with pytest.raises(WorkflowConfigError, match="Unknown key"):
        _load(tmp_path, {"meta": {"schema_version": 1}, "banana": {}})


def test_unknown_top_level_section_typo_of_meta_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match="Unknown key"):
        _load(tmp_path, {"metaa": {"schema_version": 1}})


def test_fail_fast_first_error_only_meta_before_receptor(tmp_path):
    """
    An invalid `meta.schema_version` AND a missing `receptor` both exist
    in this document -- fail-fast must report the first problem
    encountered (meta, validated before receptor/ligands) and never
    attempt to accumulate or report both.
    """
    doc = {
        "meta": {"schema_version": 99},
        "output": {"interactions_csv": str(tmp_path / "out.csv")},
    }
    path = tmp_path / "workflow.yaml"
    path.write_text(yaml.safe_dump(doc))  # deliberately NOT using _write_config (no receptor/ligands)
    with pytest.raises(WorkflowConfigError, match="not supported") as excinfo:
        load_workflow_config(path)
    assert "receptor" not in str(excinfo.value)


def test_committed_example_workflow_still_parses_without_meta(tmp_path):
    """
    Backward-compatibility guarantee: docs/examples/workflow_legacy_v1.yaml (no
    `meta:`) must continue to load exactly as before DD-052B-1.
    """
    example = Path(__file__).parent.parent.parent / "docs" / "examples" / "workflow_legacy_v1.yaml"
    doc = yaml.safe_load(example.read_text())
    assert "meta" not in doc  # the template itself was not touched by this checkpoint

    receptor = tmp_path / "receptor.pdb"
    receptor.write_text("\n".join([
        _atom(1, "N", "ASP", "A", 123), _atom(2, "CA", "GLU", "A", 166), _atom(3, "CA", "HIS", "A", 57),
    ]) + "\n")  # the example's residues exist in the receptor (DD-353 checks chain-qualified ones)
    ref_csv = _write_reference_dataset(tmp_path)

    doc["receptor"] = str(receptor)
    doc["ligands"] = str(tmp_path / "library.sdf")
    doc["output"]["interactions_csv"] = str(tmp_path / "interactions.csv")
    doc["output"]["final_ranking_csv"] = str(tmp_path / "final_ranking.csv")
    doc["output"]["run_manifest"] = str(tmp_path / "manifest.json")
    doc["ranking"]["fingerprint_reference"]["interactions_csv"] = str(ref_csv)

    path = tmp_path / "workflow.yaml"
    path.write_text(yaml.safe_dump(doc))
    cfg = load_workflow_config(path)

    assert cfg.schema_version is None
    assert cfg.ranking_spec.strategy == "rank_sum"
    assert cfg.reference_fingerprint is not None


# ---------- DD-052B-2: null handling ----------


@pytest.mark.parametrize("section", ["output", "docking", "score_gate", "interactions"])
def test_explicit_null_section_rejected_not_treated_as_absent(tmp_path, section):
    """
    `<section>: null` must fail the mapping-type check immediately --
    never be silently treated the same as the section being absent
    (the `document.get(x) or {}` pattern this replaces could not tell
    the two apart).
    """
    with pytest.raises(WorkflowConfigError, match=f"'{section}' must be a mapping"):
        _load(tmp_path, {section: None})


def test_explicit_null_box_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match="'docking.box' must be a mapping"):
        _load(tmp_path, {"docking": {"box": None}})


# ---------- DD-052B-2: strict type checking ----------


def test_interactions_enabled_string_rejected_no_coercion(tmp_path):
    """`enabled: "no"` must not silently coerce True via a bare `bool(...)` call."""
    with pytest.raises(WorkflowConfigError, match="interactions.enabled.*must be a boolean"):
        _load(tmp_path, {"interactions": {"enabled": "no"}})


def test_score_gate_threshold_string_rejected_no_coercion(tmp_path):
    with pytest.raises(WorkflowConfigError, match="score_gate.threshold.*must be a number"):
        _load(tmp_path, {"score_gate": {"threshold": "-7.0"}})


def test_score_gate_threshold_bool_rejected_no_coercion(tmp_path):
    """`threshold: true` must not silently become 1.0 -- bool is an int subclass in Python."""
    with pytest.raises(WorkflowConfigError, match=r"score_gate\.threshold.*got True \(bool\)"):
        _load(tmp_path, {"score_gate": {"threshold": True}})


def test_box_center_middle_element_error_reports_its_own_index(tmp_path):
    """A bad element anywhere in the list -- not just index 0 -- must report its own index."""
    with pytest.raises(WorkflowConfigError, match=r"docking\.box\.center\[1\]"):
        _load(tmp_path, {"docking": {"box": {"center": [1.0, "abc", 3.0], "size": [20, 20, 20]}}})


def test_box_center_element_string_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match=r"docking\.box\.center\[0\].*must be a number"):
        _load(tmp_path, {"docking": {"box": {"center": ["10.0", 12.5, -4.0], "size": [20, 20, 20]}}})


def test_box_center_wrong_length_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match=r"docking\.box\.center.*exactly 3 elements"):
        _load(tmp_path, {"docking": {"box": {"center": [10.0, 12.5]}}})


def test_box_padding_string_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match=r"docking\.box\.padding.*must be a number"):
        _load(tmp_path, {"docking": {"box": {"autobox_ligand": "ref.sdf", "padding": "4.0"}}})


def test_key_contact_weight_string_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match=r"key_contacts\[0\]\.weight.*must be a number"):
        _load(tmp_path, {
            "output": {"interactions_csv": str(tmp_path / "o.csv"),
                       "final_ranking_csv": str(tmp_path / "r.csv")},
            "ranking": {
                "strategy": "single", "metrics": ["key_contact_satisfaction"],
                "key_contacts": [{"residue": "A:ASP123", "weight": "heavy"}],
            },
        })


# ---------- DD-052B-2: path-aware nested errors ----------


def test_nested_eligibility_error_reports_full_path(tmp_path):
    receptor = _write_receptor(tmp_path)
    with pytest.raises(
        WorkflowConfigError,
        match=r"eligibility\.mandatory\.all_of\[1\]\.any_of\[0\]\.residue",
    ):
        _load(tmp_path, {"eligibility": {"mandatory": {"all_of": [
            {"residue": "A:ASP123"},
            {"any_of": [{"residue": "TRP999"}]},
        ]}}}, receptor=receptor)


def test_eligibility_mandatory_list_item_error_reports_index(tmp_path):
    receptor = _write_receptor(tmp_path)
    with pytest.raises(WorkflowConfigError, match=r"eligibility\.mandatory\[1\]"):
        _load(tmp_path, {"eligibility": {"mandatory": [
            {"residue": "A:ASP123"},
            {"residue": "A:ASP123", "bogus_key": 1},
        ]}}, receptor=receptor)


def test_key_contacts_unknown_key_reports_index(tmp_path):
    with pytest.raises(WorkflowConfigError, match=r"ranking\.key_contacts\[0\]"):
        _load(tmp_path, {
            "output": {"interactions_csv": str(tmp_path / "o.csv"),
                       "final_ranking_csv": str(tmp_path / "r.csv")},
            "ranking": {
                "strategy": "single", "metrics": ["key_contact_satisfaction"],
                "key_contacts": [{"residue": "A:ASP123", "nonsense": 1}],
            },
        })


# ---------- DD-052B-2: fail-fast still holds ----------


def test_fail_fast_null_output_before_null_docking(tmp_path):
    """
    Both `output: null` AND `docking: null` are invalid in this
    document -- `output` is validated first (it precedes `docking` in
    the loader), so its error is the only one reported; the two are
    never accumulated together.
    """
    receptor = tmp_path / "receptor.pdb"
    receptor.write_text(_atom(1, "N", "ASP", "A", 123) + "\n")
    doc = {
        "receptor": str(receptor), "ligands": str(tmp_path / "l.sdf"),
        "output": None, "docking": None,
    }
    path = tmp_path / "workflow.yaml"
    path.write_text(yaml.safe_dump(doc))
    with pytest.raises(WorkflowConfigError, match="'output' must be a mapping") as excinfo:
        load_workflow_config(path)
    assert "docking" not in str(excinfo.value)


# ---------- DD-052B-2: valid configs unaffected ----------


def test_valid_explicit_box_and_types_still_load(tmp_path):
    cfg = _load(tmp_path, {
        "docking": {"engine": "vina", "box": {"center": [10.0, 12.5, -4.0], "size": [22, 22, 22]}},
        "score_gate": {"threshold": -7.0},
        "interactions": {"enabled": True},
    })
    assert cfg.run_config.box_center == (10.0, 12.5, -4.0)
    assert cfg.run_config.box_size == (22.0, 22.0, 22.0)
    assert cfg.run_config.score_threshold == -7.0
    assert cfg.interactions_enabled is True


def test_valid_autobox_padding_int_still_loads(tmp_path):
    cfg = _load(tmp_path, {
        "docking": {"engine": "vina", "box": {"autobox_ligand": "ref.sdf", "padding": 4}},
    })
    assert cfg.run_config.box_padding == 4.0


# ---------- DD-052C: output.keep_complexes / output.keep_raw_docking_output ----------


def test_output_keep_complexes_wired_to_run_config(tmp_path):
    cfg = _load(tmp_path, {"output": {
        "interactions_csv": str(tmp_path / "o.csv"),
        "keep_complexes": "out/complexes",
    }})
    assert cfg.run_config.keep_complexes == Path("out/complexes")


def test_output_keep_raw_docking_output_wired_to_run_config(tmp_path):
    cfg = _load(tmp_path, {"output": {
        "interactions_csv": str(tmp_path / "o.csv"),
        "keep_raw_docking_output": "out/raw",
    }})
    assert cfg.run_config.keep_raw_docking_output == Path("out/raw")


def test_output_retention_absent_stays_none(tmp_path):
    cfg = _load(tmp_path, {})
    assert cfg.run_config.keep_complexes is None
    assert cfg.run_config.keep_raw_docking_output is None


def test_cli_keep_complexes_overrides_yaml(tmp_path):
    cfg = _load(
        tmp_path,
        {"output": {"interactions_csv": str(tmp_path / "o.csv"), "keep_complexes": "yaml/dir"}},
        cli_overrides={"keep_complexes": Path("cli/dir")},
    )
    assert cfg.run_config.keep_complexes == Path("cli/dir")


def test_output_keep_prepared_inputs_is_a_yaml_key(tmp_path):
    """
    DD-165 supersedes DD-052C's scope decision: keep_prepared_inputs is the
    third member of the same tri-state (false/true/path) retention family
    as keep_complexes/keep_raw_docking_output, and a source-traced output
    audit found no reason it alone should stay CLI-only. Same RunConfig
    field, same _resolve_retention wiring, same CLI > YAML precedence.
    """
    cfg = _load(tmp_path, {"output": {
        "interactions_csv": str(tmp_path / "o.csv"),
        "keep_prepared_inputs": "out/prepared",
    }})
    from pathlib import Path
    assert cfg.run_config.keep_prepared_inputs == Path("out/prepared")


def test_output_keep_prepared_inputs_true_derives_default_subdir(tmp_path):
    cfg = _load(tmp_path, {"output": {
        "interactions_csv": str(tmp_path / "out" / "o.csv"),
        "keep_prepared_inputs": True,
    }})
    assert cfg.run_config.keep_prepared_inputs == tmp_path / "out" / "docking_inputs"


def test_output_keep_prepared_inputs_absent_is_a_safe_no_op(tmp_path):
    cfg = _load(tmp_path, {"output": {"interactions_csv": str(tmp_path / "o.csv")}})
    assert cfg.run_config.keep_prepared_inputs is None


def test_output_keep_prepared_inputs_cli_overrides_yaml(tmp_path):
    cfg = _load(
        tmp_path,
        {"output": {
            "interactions_csv": str(tmp_path / "o.csv"),
            "keep_prepared_inputs": "yaml/prepared",
        }},
        cli_overrides={"keep_prepared_inputs": Path("cli/prepared")},
    )
    assert cfg.run_config.keep_prepared_inputs == Path("cli/prepared")


# ---------- DD-052C: enabled: true/false on score_gate/eligibility/ranking ----------


def test_score_gate_enabled_false_behaves_as_absent(tmp_path):
    cfg = _load(tmp_path, {"score_gate": {"enabled": False, "threshold": -7.0}})
    import math
    assert math.isinf(cfg.run_config.score_threshold)


def test_score_gate_enabled_true_explicit_still_active(tmp_path):
    cfg = _load(tmp_path, {"score_gate": {"enabled": True, "threshold": -7.0}})
    assert cfg.run_config.score_threshold == -7.0


def test_score_gate_enabled_omitted_still_active_backward_compatible(tmp_path):
    """No 'enabled' key at all -- exactly today's pre-DD-052C behavior."""
    cfg = _load(tmp_path, {"score_gate": {"threshold": -7.0}})
    assert cfg.run_config.score_threshold == -7.0


def test_score_gate_enabled_wrong_type_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match=r"score_gate\.enabled.*must be a boolean"):
        _load(tmp_path, {"score_gate": {"enabled": "false", "threshold": -7.0}})


def test_cli_score_threshold_overrides_disabled_score_gate(tmp_path):
    """CLI > YAML precedence holds even when the YAML section is explicitly disabled."""
    cfg = _load(
        tmp_path, {"score_gate": {"enabled": False, "threshold": -7.0}},
        cli_overrides={"score_threshold": -5.0},
    )
    assert cfg.run_config.score_threshold == -5.0


def test_eligibility_enabled_false_yields_no_expression(tmp_path):
    receptor = _write_receptor(tmp_path)
    cfg = _load(tmp_path, {"eligibility": {
        "enabled": False, "mandatory": {"residue": "A:ASP123"},
    }}, receptor=receptor)
    assert cfg.eligibility_expression is None


def test_eligibility_enabled_false_does_not_require_interactions_enabled(tmp_path):
    """A disabled eligibility section is inert -- it must not trip the
    interactions-enabled-requires-eligibility-off check that an ACTIVE
    eligibility section would."""
    receptor = _write_receptor(tmp_path)
    cfg = _load(tmp_path, {
        # DD-141: `interactions.enabled: false` now really is dock-only,
        # so it needs somewhere to put the raw poses. Incidental to what
        # this test pins (a disabled eligibility section is inert).
        "interactions": {"enabled": False},
        "output": {
            "interactions_csv": str(tmp_path / "out.csv"),
            "keep_raw_docking_output": True,
        },
        "eligibility": {"enabled": False, "mandatory": {"residue": "A:ASP123"}},
    }, receptor=receptor)
    assert cfg.eligibility_expression is None
    assert cfg.run_config.dock_only is True


def test_eligibility_enabled_true_still_requires_interactions(tmp_path):
    receptor = _write_receptor(tmp_path)
    with pytest.raises(WorkflowConfigError, match="interactions.enabled is false"):
        _load(tmp_path, {
            "interactions": {"enabled": False},
            "eligibility": {"enabled": True, "mandatory": {"residue": "A:ASP123"}},
        }, receptor=receptor)


def test_eligibility_enabled_omitted_still_active_backward_compatible(tmp_path):
    receptor = _write_receptor(tmp_path)
    cfg = _load(tmp_path, {"eligibility": {"mandatory": {"residue": "A:ASP123"}}}, receptor=receptor)
    assert cfg.eligibility_expression is not None


def test_ranking_enabled_false_does_not_require_final_ranking_csv(tmp_path):
    cfg = _load(tmp_path, {
        "ranking": {"enabled": False, "strategy": "single", "metrics": ["docking_score"]},
    })
    assert cfg.ranking_spec is None
    assert cfg.final_ranking_csv is None


def test_ranking_enabled_true_still_requires_final_ranking_csv(tmp_path):
    with pytest.raises(WorkflowConfigError, match="final_ranking_csv"):
        _load(tmp_path, {
            "ranking": {"enabled": True, "strategy": "single", "metrics": ["docking_score"]},
        })


def test_ranking_enabled_omitted_still_active_backward_compatible(tmp_path):
    cfg = _load(tmp_path, {
        "output": {"interactions_csv": str(tmp_path / "o.csv"),
                   "final_ranking_csv": str(tmp_path / "r.csv")},
        "ranking": {"strategy": "single", "metrics": ["docking_score"]},
    })
    assert cfg.ranking_spec is not None


def test_ranking_enabled_key_stripped_before_unknown_key_check(tmp_path):
    """'enabled' must not itself be rejected as an unknown ranking key."""
    cfg = _load(tmp_path, {
        "output": {"interactions_csv": str(tmp_path / "o.csv"),
                   "final_ranking_csv": str(tmp_path / "r.csv")},
        "ranking": {"enabled": True, "strategy": "single", "metrics": ["docking_score"]},
    })
    assert cfg.ranking_spec.strategy == "single"


# ---------- DD-052C: fingerprint_reference.pose strict typing ----------


def test_fingerprint_reference_pose_string_rejected_no_coercion(tmp_path):
    ref_csv = _write_reference_dataset(tmp_path)
    with pytest.raises(
        WorkflowConfigError,
        match=r"ranking\.fingerprint_reference\.pose.*must be an integer",
    ):
        _load(tmp_path, {
            "output": {"interactions_csv": str(tmp_path / "o.csv"),
                       "final_ranking_csv": str(tmp_path / "r.csv")},
            "ranking": {
                "strategy": "single", "metrics": ["fingerprint_similarity"],
                "fingerprint_reference": {
                    "interactions_csv": str(ref_csv), "identifier": "known_binder", "pose": "1",
                },
            },
        })


# ---------- DD-054/DD-054A: flexible_docking schema/validation ----------


def _write_flex_receptor(tmp_path):
    lines = [
        _atom(1, "CA", "ARG", "A", 132),
        _atom(2, "CA", "PRO", "A", 146),
        _atom(3, "CA", "HIS", "A", 57),
        _atom(4, "CA", "HIS", "B", 57),   # HIS57 in TWO chains -> ambiguous
        _atom(5, "CA", "MET", "A", 152),
    ]
    path = tmp_path / "receptor.pdb"
    path.write_text("\n".join(lines) + "\n")
    return path


def test_flexible_docking_absent_is_fully_backward_compatible(tmp_path):
    cfg = _load(tmp_path, {"docking": {"engine": "vina"}, "score_gate": {"threshold": -7.0}})
    assert cfg.flexible_docking_enabled is False
    assert cfg.flexible_docking_residues == ()


def test_flexible_docking_valid_chainless_and_chain_qualified_residues(tmp_path):
    receptor = _write_flex_receptor(tmp_path)
    cfg = _load(tmp_path, {
        "flexible_docking": {"enabled": True, "residues": ["ARG132", "A:PRO146"]},
    }, receptor=receptor)
    assert cfg.flexible_docking_enabled is True
    assert cfg.flexible_docking_residues == ("A:ARG132", "A:PRO146")


def test_flexible_docking_ambiguous_residue_rejected(tmp_path):
    receptor = _write_flex_receptor(tmp_path)
    with pytest.raises(WorkflowConfigError, match="ambiguous"):
        _load(tmp_path, {
            "flexible_docking": {"enabled": True, "residues": ["HIS57"]},
        }, receptor=receptor)


def test_flexible_docking_unknown_key_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match="Unknown key"):
        _load(tmp_path, {
            "flexible_docking": {"enabled": False, "bogus": 1},
        })


def test_flexible_docking_enabled_wrong_type_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match=r"flexible_docking\.enabled.*must be a boolean"):
        _load(tmp_path, {
            "flexible_docking": {"enabled": "false", "residues": ["A:ARG132"]},
        })


def test_flexible_docking_residue_entry_wrong_type_rejected(tmp_path):
    receptor = _write_flex_receptor(tmp_path)
    with pytest.raises(WorkflowConfigError, match=r"flexible_docking\.residues\[0\].*must be a string"):
        _load(tmp_path, {
            "flexible_docking": {"enabled": True, "residues": [132]},
        }, receptor=receptor)


def test_flexible_docking_null_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match="'flexible_docking' must be a mapping"):
        _load(tmp_path, {"flexible_docking": None})


def test_flexible_docking_missing_residues_when_enabled_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match=r"flexible_docking\.residues.*required"):
        _load(tmp_path, {"flexible_docking": {"enabled": True}})


def test_flexible_docking_empty_residues_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match=r"flexible_docking\.residues.*non-empty list"):
        _load(tmp_path, {"flexible_docking": {"enabled": True, "residues": []}})


def test_flexible_docking_missing_enabled_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match=r"flexible_docking\.enabled.*required"):
        _load(tmp_path, {"flexible_docking": {"residues": ["A:ARG132"]}})


def test_flexible_docking_enabled_false_residues_omitted(tmp_path):
    cfg = _load(tmp_path, {"flexible_docking": {"enabled": False}})
    assert cfg.flexible_docking_enabled is False
    assert cfg.flexible_docking_residues == ()


def test_flexible_docking_duplicate_residue_across_chainless_and_qualified_rejected(tmp_path):
    """'ARG132' and 'A:ARG132' resolve to the same canonical residue -- a duplicate."""
    receptor = _write_flex_receptor(tmp_path)
    with pytest.raises(WorkflowConfigError, match="duplicate"):
        _load(tmp_path, {
            "flexible_docking": {"enabled": True, "residues": ["ARG132", "A:ARG132"]},
        }, receptor=receptor)


def test_flexible_docking_duplicate_exact_residue_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match="duplicate"):
        _load(tmp_path, {
            "flexible_docking": {"enabled": True, "residues": ["A:ARG132", "A:ARG132"]},
        }, receptor=_write_flex_receptor(tmp_path))


def test_flexible_docking_empty_string_residue_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match="empty or whitespace-only"):
        _load(tmp_path, {"flexible_docking": {"enabled": True, "residues": [""]}})


def test_flexible_docking_whitespace_only_residue_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match="empty or whitespace-only"):
        _load(tmp_path, {"flexible_docking": {"enabled": True, "residues": ["   "]}})


def test_flexible_docking_residue_order_preserved(tmp_path):
    """Resolved residues must stay in declaration order, not e.g. sorted or receptor-index order."""
    receptor = _write_flex_receptor(tmp_path)
    cfg = _load(tmp_path, {
        "flexible_docking": {
            "enabled": True, "residues": ["A:PRO146", "ARG132", "A:MET152"],
        },
    }, receptor=receptor)
    assert cfg.flexible_docking_residues == ("A:PRO146", "A:ARG132", "A:MET152")


def test_flexible_docking_enabled_false_residues_present_not_validated(tmp_path):
    """
    A disabled section is inert -- 'residues' present alongside
    enabled: false is legal (an explicit, non-destructive alternative to
    deleting the list) and is never resolved/required to be non-empty.
    """
    cfg = _load(tmp_path, {
        "flexible_docking": {"enabled": False, "residues": ["A:ARG132"]},
    })
    assert cfg.flexible_docking_enabled is False
    assert cfg.flexible_docking_residues == ()


def test_flexible_docking_residues_propagate_to_run_config(tmp_path):
    """DD-054B: the resolved residue list also reaches RunConfig.flexible_residues, unchanged."""
    receptor = _write_flex_receptor(tmp_path)
    cfg = _load(tmp_path, {
        "flexible_docking": {"enabled": True, "residues": ["ARG132", "A:PRO146"]},
    }, receptor=receptor)
    assert cfg.run_config.flexible_residues == cfg.flexible_docking_residues
    assert cfg.run_config.flexible_residues == ("A:ARG132", "A:PRO146")


def test_flexible_docking_disabled_run_config_residues_empty(tmp_path):
    cfg = _load(tmp_path, {"docking": {"engine": "vina"}, "score_gate": {"threshold": -7.0}})
    assert cfg.run_config.flexible_residues == ()


# ---------- DD-055/DD-055A: property_filter schema/validation ----------


def test_property_filter_absent_is_fully_backward_compatible(tmp_path):
    cfg = _load(tmp_path, {"docking": {"engine": "vina"}, "score_gate": {"threshold": -7.0}})
    assert cfg.property_filter_enabled is False
    assert cfg.property_filter_thresholds == {}
    assert cfg.run_config.property_filter == {}


def test_property_filter_null_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match="'property_filter' must be a mapping"):
        _load(tmp_path, {"property_filter": None})


def test_property_filter_unknown_top_level_key_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match="Unknown key"):
        _load(tmp_path, {"property_filter": {"enabled": False, "bogus": 1}})


@pytest.mark.parametrize("reserved_key", ["alerts", "rules"])
def test_property_filter_reserved_future_keys_rejected(tmp_path, reserved_key):
    """alerts/rules are architecturally reserved (DD-055) but not implemented -- hard error today."""
    with pytest.raises(WorkflowConfigError, match="Unknown key"):
        _load(tmp_path, {"property_filter": {"enabled": False, reserved_key: {}}})


def test_property_filter_missing_enabled_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match=r"property_filter\.enabled.*required"):
        _load(tmp_path, {"property_filter": {"descriptors": {"logp": {"max": 5}}}})


def test_property_filter_enabled_wrong_type_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match=r"property_filter\.enabled.*must be a boolean"):
        _load(tmp_path, {"property_filter": {"enabled": "false"}})


def test_property_filter_enabled_false_descriptors_omitted_ok(tmp_path):
    cfg = _load(tmp_path, {"property_filter": {"enabled": False}})
    assert cfg.property_filter_enabled is False
    assert cfg.property_filter_thresholds == {}


def test_property_filter_enabled_true_missing_descriptors_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match=r"property_filter\.descriptors.*required"):
        _load(tmp_path, {"property_filter": {"enabled": True}})


def test_property_filter_empty_descriptors_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match=r"property_filter\.descriptors.*non-empty mapping"):
        _load(tmp_path, {"property_filter": {"enabled": True, "descriptors": {}}})


def test_property_filter_descriptors_null_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match=r"property_filter\.descriptors.*must be a mapping"):
        _load(tmp_path, {"property_filter": {"enabled": True, "descriptors": None}})


def test_property_filter_unknown_descriptor_name_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match="Unknown key"):
        _load(tmp_path, {
            "property_filter": {"enabled": True, "descriptors": {"bbb_permeability": {"max": 1}}},
        })


def test_property_filter_descriptor_block_null_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match=r"property_filter\.descriptors\.logp.*must be a mapping"):
        _load(tmp_path, {"property_filter": {"enabled": True, "descriptors": {"logp": None}}})


def test_property_filter_descriptor_block_empty_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match="must set at least one of 'min'/'max'"):
        _load(tmp_path, {"property_filter": {"enabled": True, "descriptors": {"logp": {}}}})


def test_property_filter_descriptor_block_unknown_key_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match="Unknown key"):
        _load(tmp_path, {
            "property_filter": {"enabled": True, "descriptors": {"logp": {"max": 5, "bogus": 1}}},
        })


def test_property_filter_descriptor_min_only_ok(tmp_path):
    cfg = _load(tmp_path, {
        "property_filter": {"enabled": True, "descriptors": {"heavy_atom_count": {"min": 5}}},
    })
    assert cfg.property_filter_thresholds == {"heavy_atom_count": (5.0, None)}


def test_property_filter_descriptor_max_only_ok(tmp_path):
    cfg = _load(tmp_path, {
        "property_filter": {"enabled": True, "descriptors": {"molecular_weight": {"max": 500}}},
    })
    assert cfg.property_filter_thresholds == {"molecular_weight": (None, 500.0)}


def test_property_filter_descriptor_min_and_max_ok(tmp_path):
    cfg = _load(tmp_path, {
        "property_filter": {
            "enabled": True, "descriptors": {"formal_charge": {"min": -1, "max": 1}},
        },
    })
    assert cfg.property_filter_thresholds == {"formal_charge": (-1.0, 1.0)}


def test_property_filter_min_greater_than_max_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match="min .* must not exceed max"):
        _load(tmp_path, {
            "property_filter": {"enabled": True, "descriptors": {"logp": {"min": 5, "max": 1}}},
        })


def test_property_filter_min_equal_max_ok(tmp_path):
    cfg = _load(tmp_path, {
        "property_filter": {"enabled": True, "descriptors": {"logp": {"min": 3, "max": 3}}},
    })
    assert cfg.property_filter_thresholds == {"logp": (3.0, 3.0)}


def test_property_filter_non_numeric_min_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match=r"property_filter\.descriptors\.logp\.min.*must be a number"):
        _load(tmp_path, {
            "property_filter": {"enabled": True, "descriptors": {"logp": {"min": "5"}}},
        })


def test_property_filter_non_numeric_max_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match=r"property_filter\.descriptors\.logp\.max.*must be a number"):
        _load(tmp_path, {
            "property_filter": {"enabled": True, "descriptors": {"logp": {"max": "5"}}},
        })


def test_property_filter_bool_rejected_for_min(tmp_path):
    """bool is an int subclass in Python -- must still be a hard type error, matching _require_number."""
    with pytest.raises(WorkflowConfigError, match="must be a number"):
        _load(tmp_path, {
            "property_filter": {"enabled": True, "descriptors": {"logp": {"min": True}}},
        })


def test_property_filter_all_eight_descriptors_valid(tmp_path):
    cfg = _load(tmp_path, {
        "property_filter": {
            "enabled": True,
            "descriptors": {
                "molecular_weight": {"max": 500},
                "logp": {"max": 5},
                "tpsa": {"max": 140},
                "rotatable_bonds": {"max": 10},
                "hbd": {"max": 5},
                "hba": {"max": 10},
                "heavy_atom_count": {"min": 5, "max": 50},
                "formal_charge": {"min": -2, "max": 2},
            },
        },
    })
    assert cfg.property_filter_enabled is True
    assert set(cfg.property_filter_thresholds) == {
        "molecular_weight", "logp", "tpsa", "rotatable_bonds",
        "hbd", "hba", "heavy_atom_count", "formal_charge",
    }
    assert cfg.property_filter_thresholds["heavy_atom_count"] == (5.0, 50.0)


def test_property_filter_thresholds_propagate_to_run_config(tmp_path):
    cfg = _load(tmp_path, {
        "property_filter": {"enabled": True, "descriptors": {"logp": {"max": 5}}},
    })
    assert cfg.run_config.property_filter == cfg.property_filter_thresholds
    assert cfg.run_config.property_filter == {"logp": (None, 5.0)}


# ---------- DD-056/DD-056A/DD-056B/DD-056C: admet_prediction schema/validation ----------
#
# DD-056C generalized DD-056B's min-only 'bbb' to shared min/max/both
# validation (`_validate_admet_endpoint_block`) and added 'hia'/'herg'.
# `admet_endpoint_thresholds` values are now `(probability_min,
# probability_max)` tuples, not bare floats.


def test_admet_prediction_absent_is_fully_backward_compatible(tmp_path):
    cfg = _load(tmp_path, {"docking": {"engine": "vina"}, "score_gate": {"threshold": -7.0}})
    assert cfg.admet_prediction_enabled is False
    assert cfg.admet_endpoint_thresholds == {}
    assert cfg.run_config.admet_prediction_enabled is False
    assert cfg.run_config.admet_endpoint_thresholds == {}


def test_admet_prediction_null_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match="'admet_prediction' must be a mapping"):
        _load(tmp_path, {"admet_prediction": None})


def test_admet_prediction_unknown_top_level_key_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match="Unknown key"):
        _load(tmp_path, {"admet_prediction": {"enabled": False, "bogus": 1}})


@pytest.mark.parametrize("unimplemented_key", [
    "toxicity_score", "any_cyp_inhibition", "pgp_substrate", "pgp_inhibitor",
])
def test_admet_prediction_never_implemented_keys_rejected(tmp_path, unimplemented_key):
    """
    DD-056E completes the ADMET v1 endpoint set (all 11 from DD-056A's
    audit scope) -- there is no longer a "reserved for a future
    checkpoint" endpoint name to test (ames/dili, the last two, are now
    implemented). This instead locks in DD-056E's own explicit
    exclusions: a combined/aggregate score, an any_cyp_inhibition OR
    convenience alias, and P-gp substrate (no model exists for it) are
    all still hard "Unknown key" errors, never silently accepted --
    plus the retired `pgp_inhibitor` naming, confirming it never crept
    back in.
    """
    with pytest.raises(WorkflowConfigError, match="Unknown key"):
        _load(tmp_path, {"admet_prediction": {"enabled": False, unimplemented_key: {}}})


def test_admet_prediction_missing_enabled_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match=r"admet_prediction\.enabled.*required"):
        _load(tmp_path, {"admet_prediction": {"bbb": {"enabled": True, "probability_min": 0.7}}})


def test_admet_prediction_enabled_wrong_type_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match=r"admet_prediction\.enabled.*must be a boolean"):
        _load(tmp_path, {"admet_prediction": {"enabled": "false"}})


def test_admet_prediction_enabled_false_every_endpoint_omitted_ok(tmp_path):
    cfg = _load(tmp_path, {"admet_prediction": {"enabled": False}})
    assert cfg.admet_prediction_enabled is False
    assert cfg.admet_endpoint_thresholds == {}


def test_admet_prediction_enabled_true_no_endpoint_configured_rejected(tmp_path):
    """
    DD-056C generalization: no longer "bbb specifically required" (that
    only ever held because bbb was the sole possible endpoint in
    DD-056B) -- now "at least one of bbb/hia/herg" is required.
    """
    with pytest.raises(WorkflowConfigError, match=r"admet_prediction.*no endpoint enabled"):
        _load(tmp_path, {"admet_prediction": {"enabled": True}})


def test_admet_prediction_enabled_true_only_endpoint_present_but_disabled_rejected(tmp_path):
    """
    A present-but-disabled endpoint does not count as "configured" --
    same spirit as property_filter.enabled: true requiring non-empty
    descriptors (DD-055A): turning on the capability with nothing
    actually enabled underneath is a real misconfiguration, not a
    silent no-op.
    """
    with pytest.raises(WorkflowConfigError, match=r"admet_prediction.*no endpoint enabled"):
        _load(tmp_path, {"admet_prediction": {"enabled": True, "bbb": {"enabled": False}}})


def test_admet_prediction_bbb_disabled_but_another_endpoint_enabled_ok(tmp_path):
    """bbb: {enabled: false} alongside a real enabled endpoint is fine -- bbb is simply excluded."""
    cfg = _load(tmp_path, {
        "admet_prediction": {
            "enabled": True,
            "bbb": {"enabled": False},
            "hia": {"enabled": True, "probability_min": 0.7},
        },
    })
    assert cfg.admet_endpoint_thresholds == {"hia": (0.7, None)}


def test_admet_prediction_bbb_only_config_still_works_unchanged(tmp_path):
    """
    Explicit backward-compatibility regression: the exact bbb-only YAML
    shape DD-056B shipped must still validate identically now that
    hia/herg also exist.
    """
    cfg = _load(tmp_path, {
        "admet_prediction": {"enabled": True, "bbb": {"enabled": True, "probability_min": 0.7}},
    })
    assert cfg.admet_prediction_enabled is True
    assert cfg.admet_endpoint_thresholds == {"bbb": (0.7, None)}
    assert cfg.run_config.admet_prediction_enabled is True
    assert cfg.run_config.admet_endpoint_thresholds == {"bbb": (0.7, None)}


def test_admet_prediction_bbb_null_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match=r"admet_prediction\.bbb.*must be a mapping"):
        _load(tmp_path, {"admet_prediction": {"enabled": True, "bbb": None}})


def test_admet_prediction_bbb_unknown_key_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match="Unknown key"):
        _load(tmp_path, {
            "admet_prediction": {"enabled": True, "bbb": {"enabled": True, "probability_min": 0.7, "bogus": 1}},
        })


def test_admet_prediction_bbb_missing_enabled_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match=r"admet_prediction\.bbb\.enabled.*required"):
        _load(tmp_path, {"admet_prediction": {"enabled": True, "bbb": {"probability_min": 0.7}}})


def test_admet_prediction_bbb_enabled_true_missing_both_thresholds_rejected(tmp_path):
    with pytest.raises(
        WorkflowConfigError,
        match=r"admet_prediction\.bbb.*at least one of 'probability_min'/'probability_max'",
    ):
        _load(tmp_path, {"admet_prediction": {"enabled": True, "bbb": {"enabled": True}}})


def test_admet_prediction_herg_enabled_true_missing_both_thresholds_rejected(tmp_path):
    """Same 'at least one' rule applies identically to a probability_max-style endpoint."""
    with pytest.raises(
        WorkflowConfigError,
        match=r"admet_prediction\.herg.*at least one of 'probability_min'/'probability_max'",
    ):
        _load(tmp_path, {"admet_prediction": {"enabled": True, "herg": {"enabled": True}}})


def test_admet_prediction_probability_min_non_numeric_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match=r"admet_prediction\.bbb\.probability_min.*must be a number"):
        _load(tmp_path, {
            "admet_prediction": {"enabled": True, "bbb": {"enabled": True, "probability_min": "0.7"}},
        })


def test_admet_prediction_probability_max_non_numeric_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match=r"admet_prediction\.herg\.probability_max.*must be a number"):
        _load(tmp_path, {
            "admet_prediction": {"enabled": True, "herg": {"enabled": True, "probability_max": "0.3"}},
        })


@pytest.mark.parametrize("bad_value", [-0.01, 1.01, -1.0, 2.0])
def test_admet_prediction_probability_min_out_of_range_rejected(tmp_path, bad_value):
    with pytest.raises(WorkflowConfigError, match=r"admet_prediction\.bbb\.probability_min.*between 0\.0 and 1\.0"):
        _load(tmp_path, {
            "admet_prediction": {"enabled": True, "bbb": {"enabled": True, "probability_min": bad_value}},
        })


@pytest.mark.parametrize("bad_value", [-0.01, 1.01, -1.0, 2.0])
def test_admet_prediction_probability_max_out_of_range_rejected(tmp_path, bad_value):
    with pytest.raises(WorkflowConfigError, match=r"admet_prediction\.herg\.probability_max.*between 0\.0 and 1\.0"):
        _load(tmp_path, {
            "admet_prediction": {"enabled": True, "herg": {"enabled": True, "probability_max": bad_value}},
        })


@pytest.mark.parametrize("boundary_value", [0.0, 1.0])
def test_admet_prediction_probability_min_boundary_values_ok(tmp_path, boundary_value):
    cfg = _load(tmp_path, {
        "admet_prediction": {"enabled": True, "bbb": {"enabled": True, "probability_min": boundary_value}},
    })
    assert cfg.admet_endpoint_thresholds == {"bbb": (boundary_value, None)}


def test_admet_prediction_min_exceeds_max_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match=r"probability_min \(0\.8\) must not exceed probability_max \(0\.3\)"):
        _load(tmp_path, {
            "admet_prediction": {
                "enabled": True,
                "bbb": {"enabled": True, "probability_min": 0.8, "probability_max": 0.3},
            },
        })


def test_admet_prediction_min_equal_max_ok(tmp_path):
    cfg = _load(tmp_path, {
        "admet_prediction": {
            "enabled": True,
            "bbb": {"enabled": True, "probability_min": 0.5, "probability_max": 0.5},
        },
    })
    assert cfg.admet_endpoint_thresholds == {"bbb": (0.5, 0.5)}


def test_admet_prediction_both_min_and_max_ok(tmp_path):
    cfg = _load(tmp_path, {
        "admet_prediction": {
            "enabled": True,
            "bbb": {"enabled": True, "probability_min": 0.3, "probability_max": 0.7},
        },
    })
    assert cfg.admet_endpoint_thresholds == {"bbb": (0.3, 0.7)}


def test_admet_prediction_hia_probability_min_config_valid(tmp_path):
    cfg = _load(tmp_path, {
        "admet_prediction": {"enabled": True, "hia": {"enabled": True, "probability_min": 0.7}},
    })
    assert cfg.admet_endpoint_thresholds == {"hia": (0.7, None)}


def test_admet_prediction_herg_probability_max_config_valid(tmp_path):
    cfg = _load(tmp_path, {
        "admet_prediction": {"enabled": True, "herg": {"enabled": True, "probability_max": 0.3}},
    })
    assert cfg.admet_endpoint_thresholds == {"herg": (None, 0.3)}


def test_admet_prediction_multiple_endpoints_combine(tmp_path):
    cfg = _load(tmp_path, {
        "admet_prediction": {
            "enabled": True,
            "bbb": {"enabled": True, "probability_min": 0.7},
            "hia": {"enabled": True, "probability_min": 0.8},
            "herg": {"enabled": True, "probability_max": 0.3},
        },
    })
    assert cfg.admet_endpoint_thresholds == {
        "bbb": (0.7, None), "hia": (0.8, None), "herg": (None, 0.3),
    }


# ---------- DD-056D: pharmacokinetic/drug-drug-interaction endpoints ----------


def test_admet_prediction_pgp_inhibition_probability_max_config_valid(tmp_path):
    cfg = _load(tmp_path, {
        "admet_prediction": {"enabled": True, "pgp_inhibition": {"enabled": True, "probability_max": 0.3}},
    })
    assert cfg.admet_endpoint_thresholds == {"pgp_inhibition": (None, 0.3)}


@pytest.mark.parametrize("cyp_key", ["cyp1a2", "cyp2c19", "cyp2c9", "cyp2d6", "cyp3a4"])
def test_admet_prediction_each_cyp_isoform_probability_max_config_valid(tmp_path, cyp_key):
    """
    Same validation helper as every other endpoint (DD-056C's own
    frozen design) -- one parametrized test proves all five isoforms
    are correctly wired into _ADMET_ENDPOINT_NAMES, rather than five
    near-identical bespoke test bodies for logic that is intentionally
    NOT duplicated in the implementation either.
    """
    cfg = _load(tmp_path, {
        "admet_prediction": {"enabled": True, cyp_key: {"enabled": True, "probability_max": 0.3}},
    })
    assert cfg.admet_endpoint_thresholds == {cyp_key: (None, 0.3)}


def test_admet_prediction_pk_endpoints_reuse_shared_validation(tmp_path):
    """A PK endpoint (cyp3a4) hits the exact same validation errors as bbb/hia/herg -- no separate logic."""
    with pytest.raises(
        WorkflowConfigError,
        match=r"admet_prediction\.cyp3a4.*at least one of 'probability_min'/'probability_max'",
    ):
        _load(tmp_path, {"admet_prediction": {"enabled": True, "cyp3a4": {"enabled": True}}})


def test_admet_prediction_pk_endpoint_unknown_key_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match="Unknown key"):
        _load(tmp_path, {
            "admet_prediction": {"enabled": True, "pgp_inhibition": {"enabled": True, "probability_max": 0.3, "bogus": 1}},
        })


# ---------- DD-056E: toxicity endpoints (final two of the ADMET v1 set) ----------


def test_admet_prediction_ames_probability_max_config_valid(tmp_path):
    cfg = _load(tmp_path, {
        "admet_prediction": {"enabled": True, "ames": {"enabled": True, "probability_max": 0.3}},
    })
    assert cfg.admet_endpoint_thresholds == {"ames": (None, 0.3)}


def test_admet_prediction_dili_probability_max_config_valid(tmp_path):
    cfg = _load(tmp_path, {
        "admet_prediction": {"enabled": True, "dili": {"enabled": True, "probability_max": 0.3}},
    })
    assert cfg.admet_endpoint_thresholds == {"dili": (None, 0.3)}


def test_admet_prediction_toxicity_endpoints_reuse_shared_validation(tmp_path):
    """ames/dili hit the exact same validation errors as every other endpoint -- no separate logic."""
    with pytest.raises(
        WorkflowConfigError,
        match=r"admet_prediction\.dili.*at least one of 'probability_min'/'probability_max'",
    ):
        _load(tmp_path, {"admet_prediction": {"enabled": True, "dili": {"enabled": True}}})


def test_admet_prediction_all_eleven_endpoints_combine(tmp_path):
    """The complete ADMET v1 endpoint set (DD-056A's original 11-endpoint scope, finished in DD-056E)."""
    cfg = _load(tmp_path, {
        "admet_prediction": {
            "enabled": True,
            "bbb": {"enabled": True, "probability_min": 0.7},
            "hia": {"enabled": True, "probability_min": 0.8},
            "herg": {"enabled": True, "probability_max": 0.3},
            "pgp_inhibition": {"enabled": True, "probability_max": 0.3},
            "cyp1a2": {"enabled": True, "probability_max": 0.3},
            "cyp2c19": {"enabled": True, "probability_max": 0.3},
            "cyp2c9": {"enabled": True, "probability_max": 0.3},
            "cyp2d6": {"enabled": True, "probability_max": 0.3},
            "cyp3a4": {"enabled": True, "probability_max": 0.3},
            "ames": {"enabled": True, "probability_max": 0.3},
            "dili": {"enabled": True, "probability_max": 0.3},
        },
    })
    assert cfg.admet_endpoint_thresholds == {
        "bbb": (0.7, None), "hia": (0.8, None), "herg": (None, 0.3),
        "pgp_inhibition": (None, 0.3), "cyp1a2": (None, 0.3), "cyp2c19": (None, 0.3),
        "cyp2c9": (None, 0.3), "cyp2d6": (None, 0.3), "cyp3a4": (None, 0.3),
        "ames": (None, 0.3), "dili": (None, 0.3),
    }
    # Deterministic order, fixed by _ADMET_ENDPOINT_NAMES, not YAML insertion order.
    assert list(cfg.admet_endpoint_thresholds.keys()) == [
        "bbb", "hia", "herg", "pgp_inhibition", "cyp1a2", "cyp2c19", "cyp2c9", "cyp2d6", "cyp3a4",
        "ames", "dili",
    ]


def test_admet_prediction_bbb_only_config_still_works_with_pk_endpoints_available(tmp_path):
    """Explicit backward-compatibility regression: DD-056B's bbb-only shape still works unchanged post-DD-056D."""
    cfg = _load(tmp_path, {
        "admet_prediction": {"enabled": True, "bbb": {"enabled": True, "probability_min": 0.7}},
    })
    assert cfg.admet_endpoint_thresholds == {"bbb": (0.7, None)}


def test_admet_prediction_effective_configuration_reflects_resolved_values(tmp_path):
    cfg = _load(tmp_path, {
        "admet_prediction": {"enabled": True, "bbb": {"enabled": True, "probability_min": 0.7}},
    })
    assert cfg.effective_configuration["admet_prediction_enabled"] is True
    assert cfg.effective_configuration["admet_endpoint_thresholds"] == {"bbb": (0.7, None)}


# ---------- DD-163: druglikeness_filter / structural_alert_filter / toxicity_filter ----------


def test_druglikeness_filter_absent_is_fully_backward_compatible(tmp_path):
    cfg = _load(tmp_path, {})
    assert cfg.run_config.property_filter == {}
    assert cfg.property_filter_enabled is False


def test_druglikeness_filter_merges_qed_into_property_filter(tmp_path):
    cfg = _load(tmp_path, {"druglikeness_filter": {"enabled": True, "qed": {"min": 0.5}}})
    assert cfg.run_config.property_filter == {"qed": (0.5, None)}
    assert cfg.property_filter_enabled is True


def test_druglikeness_filter_enabled_false_is_a_no_op(tmp_path):
    cfg = _load(tmp_path, {"druglikeness_filter": {"enabled": False}})
    assert cfg.run_config.property_filter == {}


def test_druglikeness_filter_missing_qed_when_enabled_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match=r"druglikeness_filter\.qed.*required"):
        _load(tmp_path, {"druglikeness_filter": {"enabled": True}})


def test_druglikeness_filter_unknown_key_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match="Unknown key"):
        _load(tmp_path, {"druglikeness_filter": {"enabled": False, "bogus": 1}})


def test_druglikeness_filter_and_property_filter_qed_conflict_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match="exactly one place"):
        _load(tmp_path, {
            "property_filter": {"enabled": True, "descriptors": {"qed": {"min": 0.4}}},
            "druglikeness_filter": {"enabled": True, "qed": {"min": 0.5}},
        })


def test_property_filter_qed_reachable_directly_too(tmp_path):
    """'qed' is also a normal property_filter.descriptors entry (dual spelling)."""

    cfg = _load(tmp_path, {
        "property_filter": {"enabled": True, "descriptors": {"qed": {"min": 0.4}}},
    })
    assert cfg.run_config.property_filter == {"qed": (0.4, None)}


def test_structural_alert_filter_absent_is_a_no_op(tmp_path):
    cfg = _load(tmp_path, {})
    assert cfg.run_config.structural_alert_catalogs == ()


def test_structural_alert_filter_resolves_enabled_catalogs(tmp_path):
    cfg = _load(tmp_path, {
        "structural_alert_filter": {
            "enabled": True,
            "pains": {"enabled": True},
            "brenk": {"enabled": False},
        },
    })
    assert cfg.run_config.structural_alert_catalogs == ("pains",)


def test_structural_alert_filter_multiple_catalogs_resolved_in_fixed_order(tmp_path):
    cfg = _load(tmp_path, {
        "structural_alert_filter": {
            "enabled": True,
            "zinc": {"enabled": True},
            "pains": {"enabled": True},
        },
    })
    # STRUCTURAL_ALERT_CATALOG_NAMES order, not YAML key order.
    assert cfg.run_config.structural_alert_catalogs == ("pains", "zinc")


def test_structural_alert_filter_enabled_true_no_catalog_enabled_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match="no catalog enabled"):
        _load(tmp_path, {"structural_alert_filter": {"enabled": True}})


def test_structural_alert_filter_catalog_missing_enabled_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match=r"structural_alert_filter\.pains\.enabled.*required"):
        _load(tmp_path, {"structural_alert_filter": {"enabled": True, "pains": {}}})


def test_structural_alert_filter_unknown_catalog_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match="Unknown key"):
        _load(tmp_path, {"structural_alert_filter": {"enabled": True, "bogus_catalog": {"enabled": True}}})


def test_toxicity_filter_absent_is_fully_backward_compatible(tmp_path):
    cfg = _load(tmp_path, {})
    assert cfg.run_config.admet_prediction_enabled is False
    assert cfg.run_config.admet_endpoint_thresholds == {}


def test_toxicity_filter_merges_into_admet_endpoint_thresholds(tmp_path):
    cfg = _load(tmp_path, {
        "toxicity_filter": {"enabled": True, "herg": {"enabled": True, "probability_max": 0.3}},
    })
    assert cfg.run_config.admet_prediction_enabled is True
    assert cfg.run_config.admet_endpoint_thresholds == {"herg": (None, 0.3)}


def test_toxicity_filter_and_admet_filter_herg_conflict_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match="exactly one place"):
        _load(tmp_path, {
            "admet_filter": {"enabled": True, "herg": {"enabled": True, "probability_max": 0.3}},
            "toxicity_filter": {"enabled": True, "herg": {"enabled": True, "probability_max": 0.4}},
        })


def test_toxicity_filter_combines_with_admet_filter_different_endpoints(tmp_path):
    """toxicity_filter.herg + admet_filter.bbb populate the SAME merged dict."""

    cfg = _load(tmp_path, {
        "admet_filter": {"enabled": True, "bbb": {"enabled": True, "probability_min": 0.7}},
        "toxicity_filter": {"enabled": True, "herg": {"enabled": True, "probability_max": 0.3}},
    })
    assert cfg.run_config.admet_prediction_enabled is True
    assert cfg.run_config.admet_endpoint_thresholds == {
        "bbb": (0.7, None), "herg": (None, 0.3),
    }


def test_toxicity_filter_enabled_true_no_endpoint_enabled_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match="no endpoint enabled"):
        _load(tmp_path, {"toxicity_filter": {"enabled": True}})


def test_toxicity_filter_unknown_endpoint_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match="Unknown key"):
        _load(tmp_path, {"toxicity_filter": {"enabled": True, "bbb": {"enabled": True}}})


def test_fingerprint_reference_pose_int_still_works(tmp_path):
    ref_csv = _write_reference_dataset(tmp_path)
    cfg = _load(tmp_path, {
        "output": {"interactions_csv": str(tmp_path / "o.csv"),
                   "final_ranking_csv": str(tmp_path / "r.csv")},
        "ranking": {
            "strategy": "single", "metrics": ["fingerprint_similarity"],
            "fingerprint_reference": {
                "interactions_csv": str(ref_csv), "identifier": "known_binder", "pose": 1,
            },
        },
    })
    assert cfg.reference_fingerprint is not None


# ---------- DD-270 (Colab F-19): output.retention_layout ----------

def test_retention_layout_defaults_to_flat(tmp_path):
    cfg = _load(tmp_path, {"output": {"interactions_csv": str(tmp_path / "o.csv")}})
    assert cfg.run_config.retention_layout == "flat"


def test_retention_layout_sharded_is_a_yaml_key(tmp_path):
    cfg = _load(tmp_path, {"output": {
        "interactions_csv": str(tmp_path / "o.csv"), "retention_layout": "sharded",
    }})
    assert cfg.run_config.retention_layout == "sharded"


def test_retention_layout_typo_is_refused_at_config_read(tmp_path):
    with pytest.raises(WorkflowConfigError, match="retention_layout"):
        _load(tmp_path, {"output": {
            "interactions_csv": str(tmp_path / "o.csv"), "retention_layout": "hashed",
        }})


# ---------- DD-413: docking.seed ----------


@pytest.mark.parametrize("engine", ["vina", "smina", "gnina"])
def test_docking_seed_reaches_runner_kwargs(tmp_path, engine):
    cfg = _load(tmp_path, {"docking": {"engine": engine, "seed": 7}})
    assert cfg.run_config.runner_kwargs == {"seed": 7}


def test_docking_seed_zero_is_a_seed(tmp_path):
    cfg = _load(tmp_path, {"docking": {"engine": "vina", "seed": 0}})
    assert cfg.run_config.runner_kwargs == {"seed": 0}


@pytest.mark.parametrize("engine", ["autodock4", "rdock"])
def test_docking_seed_refused_for_engines_that_cannot_take_it(tmp_path, engine):
    with pytest.raises(WorkflowConfigError, match="seed"):
        _load(tmp_path, {"docking": {"engine": engine, "seed": 7}})


@pytest.mark.parametrize("bad", [True, 7.0, 1.5, "7", -1, 2**31])
def test_docking_seed_bad_values_refused_at_read_time(tmp_path, bad):
    with pytest.raises(WorkflowConfigError, match="docking.seed"):
        _load(tmp_path, {"docking": {"engine": "vina", "seed": bad}})


def test_docking_seed_changes_the_resume_fingerprint(tmp_path):
    from dock2md.resume import _snapshot_effective_config as config_fingerprint_fields  # noqa: PLC0415
    a = _load(tmp_path, {"docking": {"engine": "vina", "seed": 1}})
    b = _load(tmp_path, {"docking": {"engine": "vina", "seed": 2}})
    assert config_fingerprint_fields(a.run_config) != config_fingerprint_fields(b.run_config)


# ---------- docking-only ranking: `interactions.enabled: false` / `dock` ----------


def _dock_only_doc(tmp_path, ranking):
    return {
        "interactions": {"enabled": False},
        "output": {
            "interactions_csv": str(tmp_path / "out.csv"),
            "final_ranking_csv": str(tmp_path / "rank.csv"),
            "keep_raw_docking_output": True,
        },
        "ranking": ranking,
    }


def test_dock_only_accepts_ranking_on_docking_score(tmp_path):
    cfg = _load(tmp_path, _dock_only_doc(
        tmp_path, {"strategy": "single", "metrics": ["docking_score"]},
    ))
    assert cfg.run_config.dock_only is True
    assert cfg.ranking_spec is not None
    assert cfg.final_ranking_csv is not None


def test_dock_only_refuses_interaction_derived_ranking_metric(tmp_path):
    with pytest.raises(WorkflowConfigError, match="Interaction-derived metric"):
        _load(tmp_path, _dock_only_doc(tmp_path, {
            "strategy": "weighted_rank_sum",
            "metrics": ["docking_score", "hydrogen_bonds"],
            "weights": [0.6, 0.4],
        }))


def test_dock_only_refuses_per_heavy_atom_metric_by_name(tmp_path):
    with pytest.raises(WorkflowConfigError, match="docking_score_per_heavy_atom"):
        _load(tmp_path, _dock_only_doc(
            tmp_path, {"strategy": "single", "metrics": ["docking_score_per_heavy_atom"]},
        ))


def test_dock_command_override_refuses_interaction_derived_ranking_metric(tmp_path):
    """`dock` analyses no interactions, so a ranking on one is refused rather
    than silently dropped."""
    with pytest.raises(WorkflowConfigError, match="Interaction-derived metric"):
        _load(tmp_path, {
            "output": {"interactions_csv": str(tmp_path / "o.csv"),
                       "final_ranking_csv": str(tmp_path / "r.csv")},
            "ranking": {"strategy": "single", "metrics": ["hydrogen_bonds"]},
        }, cli_overrides={"dock_only": True, "keep_raw_docking_output": tmp_path / "p"})


def test_dock_command_override_refuses_ranking_with_binding_requirements(tmp_path):
    """`dock` evaluates no eligibility, so a ranking next to one would list
    compounds the filter should have excluded."""
    receptor = _write_receptor(tmp_path)
    with pytest.raises(WorkflowConfigError, match="every compound would be ranked as eligible"):
        _load(tmp_path, {
            "output": {"interactions_csv": str(tmp_path / "o.csv"),
                       "final_ranking_csv": str(tmp_path / "r.csv")},
            "eligibility": {"mandatory": {"residue": "A:ASP123"}},
            "ranking": {"strategy": "single", "metrics": ["docking_score"]},
        }, receptor=receptor,
            cli_overrides={"dock_only": True, "keep_raw_docking_output": tmp_path / "p"})


def test_dock_command_override_accepts_docking_score_ranking(tmp_path):
    cfg = _load(tmp_path, {
        "output": {"interactions_csv": str(tmp_path / "o.csv"),
                   "final_ranking_csv": str(tmp_path / "r.csv")},
        "ranking": {"strategy": "single", "metrics": ["docking_score"]},
    }, cli_overrides={"dock_only": True, "keep_raw_docking_output": tmp_path / "p"})
    assert cfg.run_config.dock_only is True
    assert cfg.ranking_spec is not None
