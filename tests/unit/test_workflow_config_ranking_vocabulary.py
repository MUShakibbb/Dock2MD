"""
Unit tests for DD-074A: the new biological-intent ranking-configuration
vocabulary (docs/RANKING_REDESIGN_PROPOSAL.md, docs/DESIGN_DECISIONS.md
DD-074) -- 'binding_requirements'/'complex_requirements' (renames of
'eligibility'), 'important_residues'/'reference_compound' (renames of
'key_contacts'/'fingerprint_reference'), and the nested
'metrics: {name: {weight: N}}' form (replaces the old parallel
'metrics: [...]'/'weights: [...]' lists).

This checkpoint is schema-and-parser only (no ranking.py/eligibility
behavior change) -- the acceptance criterion throughout is BEHAVIORAL
EQUIVALENCE: a new-vocabulary document and its hand-translated old-
vocabulary equivalent must compile to the identical internal
representation (same `eligibility_expression_text`, same
`key_contacts_text`, same `ranking_spec`), per explicit project-owner
review. Also covers: vocabulary-mixing rejection, the two-release
deprecation-warning text (§8), 'mode: penalize'/'hydrogen_bonds'/
'binding_site_coverage' being real-but-deferred (DD-074B/DD-074C, not
this checkpoint), and the meta.schema_version 2 requirement for any
new-vocabulary document.
"""

from __future__ import annotations

import pytest
import yaml

from dock2md.interaction_dataset import (
    InteractionDatasetWriter, InteractionRecord, ProcessingSummaryRecord,
)
from dock2md.workflow_config import WorkflowConfigError, load_workflow_config


def _atom(serial, name, resname, chain, resseq):
    return f"ATOM  {serial:>5} {name:<4} {resname:>3} {chain}{resseq:>4}    0.000   0.000   0.000  1.00  0.00           C"


def _write_receptor(tmp_path):
    lines = [
        _atom(1, "N", "ASP", "A", 123),
        _atom(2, "CA", "GLU", "A", 166),
        _atom(3, "CA", "HIS", "A", 57),
    ]
    path = tmp_path / "receptor.pdb"
    path.write_text("\n".join(lines) + "\n")
    return path


def _write_config(tmp_path, doc, receptor=None):
    if receptor is None:
        receptor = _write_receptor(tmp_path)
    base = {
        "receptor": str(receptor),
        "ligands": str(tmp_path / "ligs.sdf"),
        "output": {"interactions_csv": str(tmp_path / "out.csv")},
    }
    base.update(doc)
    # DD-464: a run with no docking box is refused; this file is about ranking.
    docking = dict(base.get("docking") or {})
    docking.setdefault("box", {"center": [0.0, 0.0, 0.0], "size": [20.0, 20.0, 20.0]})
    base["docking"] = docking
    path = tmp_path / "workflow.yaml"
    path.write_text(yaml.safe_dump(base))
    return path


def _load(tmp_path, doc, receptor=None):
    return load_workflow_config(_write_config(tmp_path, doc, receptor))


def _write_reference_dataset(tmp_path):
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


def _ranking_output(tmp_path):
    return {"interactions_csv": str(tmp_path / "o.csv"), "final_ranking_csv": str(tmp_path / "r.csv")}


# ==========================================================
# binding_requirements <-> eligibility behavioral equivalence
# ==========================================================


def test_binding_requirements_essential_residues_matches_eligibility_all_of(tmp_path):
    receptor = _write_receptor(tmp_path)
    old = _load(tmp_path, {
        "eligibility": {"mandatory": {"all_of": [
            {"residue": "A:ASP123", "interaction_type": "hydrogen_bond"},
            {"residue": "A:HIS57"},
        ]}},
    }, receptor=receptor)
    new = _load(tmp_path, {
        "meta": {"schema_version": 2},
        "binding_requirements": {"essential_residues": [
            {"residue": "A:ASP123", "interaction": "hydrogen_bond"},
            {"residue": "A:HIS57"},
        ]},
    }, receptor=receptor)
    assert new.eligibility_expression_text == old.eligibility_expression_text
    assert new.eligibility_expression == old.eligibility_expression


def test_binding_requirements_enabled_false_yields_no_expression(tmp_path):
    cfg = _load(tmp_path, {
        "meta": {"schema_version": 2},
        "binding_requirements": {"enabled": False, "essential_residues": [{"residue": "A:ASP123"}]},
    })
    assert cfg.eligibility_expression is None


def test_binding_requirements_requires_essential_residues(tmp_path):
    with pytest.raises(WorkflowConfigError, match="essential_residues"):
        _load(tmp_path, {"meta": {"schema_version": 2}, "binding_requirements": {}})


def test_binding_requirements_essential_residues_empty_list_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match="non-empty"):
        _load(tmp_path, {
            "meta": {"schema_version": 2},
            "binding_requirements": {"essential_residues": []},
        })


def test_binding_requirements_unknown_key_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match="Unknown key"):
        _load(tmp_path, {
            "meta": {"schema_version": 2},
            "binding_requirements": {"essential_residues": [{"residue": "A:ASP123"}], "bogus": 1},
        })


def test_essential_residue_entry_unknown_key_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match="Unknown key"):
        _load(tmp_path, {
            "meta": {"schema_version": 2},
            "binding_requirements": {"essential_residues": [
                {"residue": "A:ASP123", "interaction_type": "hydrogen_bond"},
            ]},
        })


def test_essential_residue_entry_requires_residue(tmp_path):
    with pytest.raises(WorkflowConfigError, match="requires 'residue'"):
        _load(tmp_path, {
            "meta": {"schema_version": 2},
            "binding_requirements": {"essential_residues": [{"interaction": "hydrogen_bond"}]},
        })


# ==========================================================
# complex_requirements <-> eligibility (AND/OR tree) equivalence
# ==========================================================


def test_complex_requirements_matches_eligibility_and_or_tree(tmp_path):
    """
    'complex_requirements' compiles to the identical Expression as
    'eligibility' given the SAME real tree shape, but the two vocabularies
    are NOT literally interchangeable YAML: per project-owner follow-up
    review, every new-vocabulary section (including 'complex_requirements')
    unifies on the leaf key 'interaction', while 'eligibility' (old,
    frozen, deprecated) keeps 'interaction_type' -- so each tree below is
    written in its own section's real spelling, not shared verbatim.
    """
    receptor = _write_receptor(tmp_path)
    old_tree = {"all_of": [
        {"residue": "A:ASP123", "interaction_type": "hydrogen_bond"},
        {"any_of": [
            {"residue": "A:GLU166", "interaction_type": "salt_bridge"},
            {"residue": "A:HIS57"},
        ]},
    ]}
    new_tree = {"all_of": [
        {"residue": "A:ASP123", "interaction": "hydrogen_bond"},
        {"any_of": [
            {"residue": "A:GLU166", "interaction": "salt_bridge"},
            {"residue": "A:HIS57"},
        ]},
    ]}
    old = _load(tmp_path, {"eligibility": {"mandatory": old_tree}}, receptor=receptor)
    new = _load(tmp_path, {
        "meta": {"schema_version": 2},
        "complex_requirements": {"mandatory": new_tree},
    }, receptor=receptor)
    assert new.eligibility_expression_text == old.eligibility_expression_text
    assert new.eligibility_expression == old.eligibility_expression


def test_complex_requirements_rejects_old_leaf_key(tmp_path):
    """The old leaf key 'interaction_type' is NOT accepted inside
    'complex_requirements' -- every new-vocabulary section unified on
    'interaction' (project-owner follow-up review)."""
    with pytest.raises(WorkflowConfigError, match="Unknown key"):
        _load(tmp_path, {
            "meta": {"schema_version": 2},
            "complex_requirements": {
                "mandatory": {"residue": "A:ASP123", "interaction_type": "hydrogen_bond"},
            },
        })


def test_important_residues_rejects_old_leaf_key(tmp_path):
    with pytest.raises(WorkflowConfigError, match="Unknown key"):
        _load(tmp_path, {
            "meta": {"schema_version": 2},
            "output": _ranking_output(tmp_path),
            "ranking": {
                "strategy": "single", "metrics": {"important_residue_coverage": None},
                "important_residues": [
                    {"residue": "A:ASP123", "interaction_type": "hydrogen_bond"},
                ],
            },
        })


def test_essential_residues_rejects_old_leaf_key(tmp_path):
    with pytest.raises(WorkflowConfigError, match="Unknown key"):
        _load(tmp_path, {
            "meta": {"schema_version": 2},
            "binding_requirements": {"essential_residues": [
                {"residue": "A:ASP123", "interaction_type": "hydrogen_bond"},
            ]},
        })


def test_complex_requirements_error_names_its_own_section(tmp_path):
    with pytest.raises(WorkflowConfigError, match=r"complex_requirements\.mandatory"):
        _load(tmp_path, {
            "meta": {"schema_version": 2},
            "complex_requirements": {"mandatory": {"residue": "A:ASP123", "bogus": 1}},
        })


# ==========================================================
# eligibility / binding_requirements / complex_requirements mixing
# ==========================================================


def test_eligibility_and_binding_requirements_together_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match="alternative spellings"):
        _load(tmp_path, {
            "meta": {"schema_version": 2},
            "eligibility": {"mandatory": {"residue": "A:ASP123"}},
            "binding_requirements": {"essential_residues": [{"residue": "A:ASP123"}]},
        })


def test_binding_requirements_and_complex_requirements_together_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match="alternative spellings"):
        _load(tmp_path, {
            "meta": {"schema_version": 2},
            "binding_requirements": {"essential_residues": [{"residue": "A:ASP123"}]},
            "complex_requirements": {"mandatory": {"residue": "A:ASP123"}},
        })


# ==========================================================
# binding_requirements.mode
# ==========================================================


def test_binding_requirements_mode_filter_is_default_and_unchanged(tmp_path):
    receptor = _write_receptor(tmp_path)
    implicit = _load(tmp_path, {
        "meta": {"schema_version": 2},
        "binding_requirements": {"essential_residues": [{"residue": "A:ASP123"}]},
    }, receptor=receptor)
    explicit = _load(tmp_path, {
        "meta": {"schema_version": 2},
        "binding_requirements": {"mode": "filter", "essential_residues": [{"residue": "A:ASP123"}]},
    }, receptor=receptor)
    assert implicit.eligibility_expression_text == explicit.eligibility_expression_text


def test_binding_requirements_mode_penalize_produces_no_gating_expression(tmp_path):
    """DD-074B: 'mode: penalize' never gates -- eligibility_expression stays
    None, unlike 'mode: filter'."""
    cfg = _load(tmp_path, {
        "meta": {"schema_version": 2},
        "binding_requirements": {"mode": "penalize", "essential_residues": [{"residue": "A:ASP123"}]},
    })
    assert cfg.eligibility_expression is None
    assert cfg.eligibility_expression_text is None


def test_binding_requirements_mode_penalize_populates_essential_residues(tmp_path):
    receptor = _write_receptor(tmp_path)
    cfg = _load(tmp_path, {
        "meta": {"schema_version": 2},
        "binding_requirements": {
            "mode": "penalize",
            "essential_residues": [
                {"residue": "A:ASP123", "interaction": "hydrogen_bond"},
                {"residue": "A:HIS57"},
            ],
        },
    }, receptor=receptor)
    assert cfg.essential_residues is not None
    assert "A:ASP123:hydrogen_bond" in cfg.essential_residues_text
    assert "A:HIS57" in cfg.essential_residues_text
    # Every essential residue is unweighted (fixed at 1.0) -- not
    # individually weighted like important_residues/key_contacts.
    assert all(c.weight == 1.0 for c in cfg.essential_residues.contacts)


def test_binding_requirements_mode_penalize_disabled_yields_nothing(tmp_path):
    cfg = _load(tmp_path, {
        "meta": {"schema_version": 2},
        "binding_requirements": {
            "enabled": False, "mode": "penalize",
            "essential_residues": [{"residue": "A:ASP123"}],
        },
    })
    assert cfg.essential_residues is None
    assert cfg.eligibility_expression is None


def test_essential_residue_satisfaction_requires_penalize_mode_configured(tmp_path):
    with pytest.raises(WorkflowConfigError, match="binding_requirements.mode: penalize"):
        _load(tmp_path, {
            "meta": {"schema_version": 2},
            "output": _ranking_output(tmp_path),
            "ranking": {
                "strategy": "single", "metrics": {"essential_residue_satisfaction": None},
            },
        })


def test_essential_residue_satisfaction_rejected_under_filter_mode(tmp_path):
    """The metric requires 'mode: penalize' specifically -- 'mode: filter'
    (even with essential_residues configured) does not populate
    `essential_residues`, so the metric is still unavailable."""
    with pytest.raises(WorkflowConfigError, match="binding_requirements.mode: penalize"):
        _load(tmp_path, {
            "meta": {"schema_version": 2},
            "binding_requirements": {"essential_residues": [{"residue": "A:ASP123"}]},
            "output": _ranking_output(tmp_path),
            "ranking": {
                "strategy": "single", "metrics": {"essential_residue_satisfaction": None},
            },
        })


def test_essential_residue_satisfaction_available_with_penalize_mode(tmp_path):
    receptor = _write_receptor(tmp_path)
    cfg = _load(tmp_path, {
        "meta": {"schema_version": 2},
        "binding_requirements": {
            "mode": "penalize", "essential_residues": [{"residue": "A:ASP123"}],
        },
        "output": _ranking_output(tmp_path),
        "ranking": {
            "strategy": "single", "metrics": {"essential_residue_satisfaction": None},
        },
    }, receptor=receptor)
    assert cfg.ranking_spec.metrics == ("essential_residue_satisfaction",)


def test_essential_residue_satisfaction_weight_required_for_weighted_rank_sum(tmp_path):
    receptor = _write_receptor(tmp_path)
    with pytest.raises(WorkflowConfigError, match="weighted_rank_sum requires a 'weight'"):
        _load(tmp_path, {
            "meta": {"schema_version": 2},
            "binding_requirements": {
                "mode": "penalize", "essential_residues": [{"residue": "A:ASP123"}],
            },
            "output": _ranking_output(tmp_path),
            "ranking": {
                "strategy": "weighted_rank_sum",
                "metrics": {
                    "essential_residue_satisfaction": None,
                    "docking_score": {"weight": 1.0},
                },
            },
        }, receptor=receptor)


def test_essential_residue_satisfaction_penalize_mode_without_requesting_metric_is_allowed(tmp_path):
    """
    Deliberately asymmetric vs. key_contacts/important_residues: setting
    'mode: penalize' without ever requesting the metric is a legitimate,
    if degenerate, config -- the user simply wants no hard gating, and
    doesn't need the satisfaction fraction fed into ranking at all.
    """
    cfg = _load(tmp_path, {
        "meta": {"schema_version": 2},
        "binding_requirements": {
            "mode": "penalize", "essential_residues": [{"residue": "A:ASP123"}],
        },
        "output": _ranking_output(tmp_path),
        "ranking": {"strategy": "single", "metrics": {"docking_score": None}},
    })
    assert cfg.essential_residues is not None
    assert cfg.ranking_spec.metrics == ("docking_score",)


def test_binding_requirements_mode_invalid_value_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match="'binding_requirements.mode'"):
        _load(tmp_path, {
            "meta": {"schema_version": 2},
            "binding_requirements": {"mode": "bogus", "essential_residues": [{"residue": "A:ASP123"}]},
        })


# ==========================================================
# important_residues <-> key_contacts equivalence
# ==========================================================


def test_important_residues_matches_key_contacts(tmp_path):
    receptor = _write_receptor(tmp_path)
    contacts = [{"residue": "A:ASP123", "weight": 2.0}, {"residue": "A:HIS57"}]
    old = _load(tmp_path, {
        "output": _ranking_output(tmp_path),
        "ranking": {
            "strategy": "single", "metrics": ["key_contact_satisfaction"],
            "key_contacts": contacts,
        },
    }, receptor=receptor)
    new = _load(tmp_path, {
        "meta": {"schema_version": 2},
        "output": _ranking_output(tmp_path),
        "ranking": {
            "strategy": "single",
            "metrics": {"important_residue_coverage": None},
            "important_residues": contacts,
        },
    }, receptor=receptor)
    assert new.key_contacts_text == old.key_contacts_text
    assert new.ranking_spec.metrics == old.ranking_spec.metrics


def test_important_residues_uses_new_leaf_key_interaction(tmp_path):
    """'important_residues' entries use the unified new leaf key
    'interaction', producing the identical predicate 'key_contacts'
    (old leaf key 'interaction_type') would for the same real contact."""
    receptor = _write_receptor(tmp_path)
    old = _load(tmp_path, {
        "output": _ranking_output(tmp_path),
        "ranking": {
            "strategy": "single", "metrics": ["key_contact_satisfaction"],
            "key_contacts": [{"residue": "A:ASP123", "interaction_type": "hydrogen_bond"}],
        },
    }, receptor=receptor)
    new = _load(tmp_path, {
        "meta": {"schema_version": 2},
        "output": _ranking_output(tmp_path),
        "ranking": {
            "strategy": "single",
            "metrics": {"important_residue_coverage": None},
            "important_residues": [{"residue": "A:ASP123", "interaction": "hydrogen_bond"}],
        },
    }, receptor=receptor)
    assert new.key_contacts_text == old.key_contacts_text


def test_important_residue_coverage_without_important_residues_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match="important_residues"):
        _load(tmp_path, {
            "meta": {"schema_version": 2},
            "output": _ranking_output(tmp_path),
            "ranking": {"strategy": "single", "metrics": {"important_residue_coverage": None}},
        })


def test_important_residues_configured_without_metric_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match="is not a ranking metric"):
        _load(tmp_path, {
            "meta": {"schema_version": 2},
            "output": _ranking_output(tmp_path),
            "ranking": {
                "strategy": "single", "metrics": {"docking_score": None},
                "important_residues": [{"residue": "A:ASP123"}],
            },
        })


# ==========================================================
# reference_compound <-> fingerprint_reference equivalence
# ==========================================================


def test_reference_compound_matches_fingerprint_reference(tmp_path):
    ref_csv = _write_reference_dataset(tmp_path)
    old = _load(tmp_path, {
        "output": _ranking_output(tmp_path),
        "ranking": {
            "strategy": "single", "metrics": ["fingerprint_similarity"],
            "fingerprint_reference": {"interactions_csv": str(ref_csv)},
        },
    })
    new = _load(tmp_path, {
        "meta": {"schema_version": 2},
        "output": _ranking_output(tmp_path),
        "ranking": {
            "strategy": "single", "metrics": {"interaction_similarity": None},
            "reference_compound": {"interactions_csv": str(ref_csv)},
        },
    })
    assert new.reference_fingerprint_source == old.reference_fingerprint_source
    assert new.ranking_spec.metrics == old.ranking_spec.metrics


def test_reference_compound_error_names_its_own_section(tmp_path):
    with pytest.raises(WorkflowConfigError, match=r"ranking\.reference_compound requires"):
        _load(tmp_path, {
            "meta": {"schema_version": 2},
            "output": _ranking_output(tmp_path),
            "ranking": {
                "strategy": "single", "metrics": {"interaction_similarity": None},
                # non-empty (so the "no reference_compound configured" branch
                # is bypassed) but missing 'interactions_csv', so this
                # exercises _load_reference_fingerprint's own error instead.
                "reference_compound": {"identifier": "known_binder"},
            },
        })


# ==========================================================
# nested metrics: {name: {weight: N}} <-> list-form metrics/weights
# ==========================================================


def test_nested_metrics_weighted_rank_sum_matches_list_form(tmp_path):
    receptor = _write_receptor(tmp_path)
    old = _load(tmp_path, {
        "output": _ranking_output(tmp_path),
        "ranking": {
            "strategy": "weighted_rank_sum",
            "metrics": ["docking_score", "docking_score_per_heavy_atom"],
            "weights": [0.6, 0.4],
        },
    }, receptor=receptor)
    new = _load(tmp_path, {
        "meta": {"schema_version": 2},
        "output": _ranking_output(tmp_path),
        "ranking": {
            "strategy": "weighted_rank_sum",
            "metrics": {
                "docking_score": {"weight": 0.6},
                "docking_score_per_heavy_atom": {"weight": 0.4},
            },
        },
    }, receptor=receptor)
    assert new.ranking_spec.metrics == old.ranking_spec.metrics
    assert new.ranking_spec.weights == old.ranking_spec.weights


def test_nested_metrics_weight_required_for_weighted_rank_sum(tmp_path):
    with pytest.raises(WorkflowConfigError, match="weighted_rank_sum requires a 'weight'"):
        _load(tmp_path, {
            "meta": {"schema_version": 2},
            "output": _ranking_output(tmp_path),
            "ranking": {
                "strategy": "weighted_rank_sum",
                "metrics": {"docking_score": {"weight": 1.0}, "docking_score_per_heavy_atom": None},
            },
        })


def test_nested_metrics_weight_rejected_for_non_weighted_strategy(tmp_path):
    with pytest.raises(WorkflowConfigError, match="only valid for weighted_rank_sum"):
        _load(tmp_path, {
            "meta": {"schema_version": 2},
            "output": _ranking_output(tmp_path),
            "ranking": {
                "strategy": "rank_sum",
                "metrics": {"docking_score": {"weight": 1.0}, "docking_score_per_heavy_atom": None},
            },
        })


def test_nested_metrics_weights_are_relative_not_required_to_sum_to_one(tmp_path):
    """
    SUPERSEDED by DD-178, which withdrew the sum-to-1.0 requirement: nested
    weights express a ratio and are divided by their own total. 0.9 + 0.9 is
    two equal weights, so it resolves to 0.5 / 0.5 rather than refusing.
    """

    config = _load(tmp_path, {
        "meta": {"schema_version": 2},
        "output": _ranking_output(tmp_path),
        "ranking": {
            "strategy": "weighted_rank_sum",
            "metrics": {
                "docking_score": {"weight": 0.9},
                "docking_score_per_heavy_atom": {"weight": 0.9},
            },
        },
    })

    assert config.ranking_spec.weights == pytest.approx((0.5, 0.5))


def test_nested_metrics_unknown_metric_name_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match="Unknown ranking metric"):
        _load(tmp_path, {
            "meta": {"schema_version": 2},
            "output": _ranking_output(tmp_path),
            "ranking": {"strategy": "single", "metrics": {"bananas": None}},
        })


def test_nested_metrics_duplicate_after_alias_resolution_rejected(tmp_path):
    # 'interaction_similarity' and 'fingerprint_similarity' both resolve to
    # the same internal metric -- declaring both is a duplicate, not two
    # distinct metrics.
    with pytest.raises(WorkflowConfigError, match="Duplicate ranking metric"):
        _load(tmp_path, {
            "meta": {"schema_version": 2},
            "output": _ranking_output(tmp_path),
            "ranking": {
                "strategy": "lexicographic",
                "metrics": {"interaction_similarity": None, "fingerprint_similarity": None},
            },
        })


def test_nested_metrics_gnina_only_under_non_gnina_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match="GNINA-only"):
        _load(tmp_path, {
            "meta": {"schema_version": 2},
            "output": _ranking_output(tmp_path),
            "ranking": {"strategy": "single", "metrics": {"cnn_affinity": None}},
        })


def test_nested_metrics_entry_unknown_key_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match="Unknown key"):
        _load(tmp_path, {
            "meta": {"schema_version": 2},
            "output": _ranking_output(tmp_path),
            "ranking": {
                "strategy": "weighted_rank_sum",
                "metrics": {"docking_score": {"weight": 1.0, "bogus": 1}},
            },
        })


# ==========================================================
# hydrogen_bonds / binding_site_coverage (DD-074C -- real, shipped)
# ==========================================================


def test_hydrogen_bonds_usable_with_no_prerequisite_section(tmp_path):
    """
    hydrogen_bonds needs no configured source list at all (unlike every
    other interaction-derived metric) -- purely additive, so it does NOT
    require meta.schema_version: 2 either (no old-vocabulary equivalent is
    being superseded/deprecated).
    """
    cfg = _load(tmp_path, {
        "output": _ranking_output(tmp_path),
        "ranking": {"strategy": "single", "metrics": ["hydrogen_bonds"]},
    })
    assert cfg.ranking_spec.metrics == ("hydrogen_bonds",)
    assert cfg.schema_version is None  # no meta: section needed


def test_binding_site_coverage_requires_binding_site_configured(tmp_path):
    with pytest.raises(WorkflowConfigError, match="no 'binding_site' was configured"):
        _load(tmp_path, {
            "output": _ranking_output(tmp_path),
            "ranking": {"strategy": "single", "metrics": ["binding_site_coverage"]},
        })


def test_binding_site_configured_without_metric_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match="is not a ranking metric"):
        _load(tmp_path, {
            "output": _ranking_output(tmp_path),
            "ranking": {
                "strategy": "single", "metrics": ["docking_score"],
                "binding_site": {"residues": ["A:ASP123"]},
            },
        })


def test_binding_site_coverage_populates_binding_site(tmp_path):
    receptor = _write_receptor(tmp_path)
    cfg = _load(tmp_path, {
        "output": _ranking_output(tmp_path),
        "ranking": {
            "strategy": "single", "metrics": ["binding_site_coverage"],
            "binding_site": {"residues": ["A:ASP123", "A:GLU166"]},
        },
    }, receptor=receptor)
    assert cfg.binding_site is not None
    assert "A:ASP123" in cfg.binding_site_text
    assert "A:GLU166" in cfg.binding_site_text
    # binding_site.residues carries no per-residue weight field -> every
    # predicate weight is fixed at 1.0, same as essential_residues.
    assert all(c.weight == 1.0 for c in cfg.binding_site.contacts)


def test_binding_site_empty_residue_list_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match="non-empty list"):
        _load(tmp_path, {
            "output": _ranking_output(tmp_path),
            "ranking": {
                "strategy": "single", "metrics": ["binding_site_coverage"],
                "binding_site": {"residues": []},
            },
        })


def test_binding_site_duplicate_residue_rejected(tmp_path):
    receptor = _write_receptor(tmp_path)
    with pytest.raises(WorkflowConfigError, match="already declared"):
        _load(tmp_path, {
            "output": _ranking_output(tmp_path),
            "ranking": {
                "strategy": "single", "metrics": ["binding_site_coverage"],
                "binding_site": {"residues": ["A:ASP123", "A:ASP123"]},
            },
        }, receptor=receptor)


def test_binding_site_unknown_key_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match="Unknown key"):
        _load(tmp_path, {
            "output": _ranking_output(tmp_path),
            "ranking": {
                "strategy": "single", "metrics": ["binding_site_coverage"],
                "binding_site": {"residues": ["A:ASP123"], "bogus": 1},
            },
        })


def test_binding_site_does_not_require_schema_version_2(tmp_path):
    """
    binding_site is purely additive -- no old-vocabulary equivalent is
    being deprecated -- so it should NOT trigger the new-vocabulary
    schema_version gate, unlike important_residues/reference_compound/
    nested-dict metrics (which are real renames participating in the
    two-release deprecation policy).
    """
    receptor = _write_receptor(tmp_path)
    cfg = _load(tmp_path, {
        "output": _ranking_output(tmp_path),
        "ranking": {
            "strategy": "single", "metrics": ["binding_site_coverage"],
            "binding_site": {"residues": ["A:ASP123"]},
        },
    }, receptor=receptor)
    assert cfg.schema_version is None


def test_binding_site_coexists_with_old_vocabulary_key_contacts(tmp_path):
    """binding_site has no vocabulary of its own -- it must coexist freely
    with old-style key_contacts/list-form metrics, never triggering the
    old/new vocabulary-mixing rejection."""
    receptor = _write_receptor(tmp_path)
    cfg = _load(tmp_path, {
        "output": _ranking_output(tmp_path),
        "ranking": {
            "strategy": "lexicographic",
            "metrics": ["key_contact_satisfaction", "binding_site_coverage"],
            "key_contacts": [{"residue": "A:ASP123"}],
            "binding_site": {"residues": ["A:GLU166"]},
        },
    }, receptor=receptor)
    assert cfg.key_contacts is not None
    assert cfg.binding_site is not None


def test_binding_site_coexists_with_new_vocabulary_important_residues(tmp_path):
    receptor = _write_receptor(tmp_path)
    cfg = _load(tmp_path, {
        "meta": {"schema_version": 2},
        "output": _ranking_output(tmp_path),
        "ranking": {
            "strategy": "lexicographic",
            "metrics": {"important_residue_coverage": None, "binding_site_coverage": None},
            "important_residues": [{"residue": "A:ASP123"}],
            "binding_site": {"residues": ["A:GLU166"]},
        },
    }, receptor=receptor)
    assert cfg.key_contacts is not None
    assert cfg.binding_site is not None


# ==========================================================
# ranking vocabulary mixing
# ==========================================================


def test_ranking_mixing_key_contacts_and_important_residues_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match="mixes old and new vocabulary"):
        _load(tmp_path, {
            "meta": {"schema_version": 2},
            "output": _ranking_output(tmp_path),
            "ranking": {
                "strategy": "lexicographic",
                "metrics": ["key_contact_satisfaction", "docking_score"],
                "key_contacts": [{"residue": "A:ASP123"}],
                "important_residues": [{"residue": "A:ASP123"}],
            },
        })


def test_ranking_mixing_list_metrics_with_reference_compound_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match="mixes old and new vocabulary"):
        _load(tmp_path, {
            "meta": {"schema_version": 2},
            "output": _ranking_output(tmp_path),
            "ranking": {
                "strategy": "lexicographic",
                "metrics": ["fingerprint_similarity", "docking_score"],
                "reference_compound": {"interactions_csv": "x.csv"},
            },
        })


def test_ranking_mixing_nested_metrics_with_fingerprint_reference_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match="mixes old and new vocabulary"):
        _load(tmp_path, {
            "meta": {"schema_version": 2},
            "output": _ranking_output(tmp_path),
            "ranking": {
                "strategy": "single",
                "metrics": {"fingerprint_similarity": None},
                "fingerprint_reference": {"interactions_csv": "x.csv"},
            },
        })


# ==========================================================
# meta.schema_version 2 enforcement for new-vocabulary documents
# ==========================================================


def test_new_vocabulary_without_schema_version_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match="schema_version"):
        _load(tmp_path, {
            "binding_requirements": {"essential_residues": [{"residue": "A:ASP123"}]},
        })


def test_new_vocabulary_with_schema_version_1_rejected(tmp_path):
    with pytest.raises(WorkflowConfigError, match="schema_version"):
        _load(tmp_path, {
            "meta": {"schema_version": 1},
            "binding_requirements": {"essential_residues": [{"residue": "A:ASP123"}]},
        })


def test_new_vocabulary_with_schema_version_2_accepted(tmp_path):
    cfg = _load(tmp_path, {
        "meta": {"schema_version": 2},
        "binding_requirements": {"essential_residues": [{"residue": "A:ASP123"}]},
    })
    assert cfg.eligibility_expression is not None


def test_new_vocabulary_ranking_only_also_requires_schema_version_2(tmp_path):
    with pytest.raises(WorkflowConfigError, match="schema_version"):
        _load(tmp_path, {
            "output": _ranking_output(tmp_path),
            "ranking": {"strategy": "single", "metrics": {"docking_score": None}},
        })


def test_old_vocabulary_never_requires_schema_version(tmp_path):
    """A document using only the old vocabulary is completely unaffected
    by DD-074A -- no 'meta:' section required at all, exactly as before."""
    cfg = _load(tmp_path, {
        "eligibility": {"mandatory": {"residue": "A:ASP123"}},
    })
    assert cfg.schema_version is None
    assert cfg.eligibility_expression is not None


# ==========================================================
# deprecation warnings (docs/RANKING_REDESIGN_PROPOSAL.md §8)
# ==========================================================


def test_old_eligibility_present_emits_deprecation_warning(tmp_path):
    cfg = _load(tmp_path, {"eligibility": {"mandatory": {"residue": "A:ASP123"}}})
    assert any("'eligibility' is deprecated" in w for w in cfg.deprecation_warnings)
    assert any("binding_requirements" in w for w in cfg.deprecation_warnings)


def test_old_eligibility_disabled_still_emits_deprecation_warning(tmp_path):
    """The vocabulary itself is deprecated, independent of whether the
    section is currently enabled."""
    cfg = _load(tmp_path, {
        "eligibility": {"enabled": False, "mandatory": {"residue": "A:ASP123"}},
    })
    assert any("'eligibility' is deprecated" in w for w in cfg.deprecation_warnings)


def test_key_contacts_present_emits_deprecation_warning(tmp_path):
    cfg = _load(tmp_path, {
        "output": _ranking_output(tmp_path),
        "ranking": {
            "strategy": "single", "metrics": ["key_contact_satisfaction"],
            "key_contacts": [{"residue": "A:ASP123"}],
        },
    })
    assert any("'key_contacts' is deprecated" in w for w in cfg.deprecation_warnings)


def test_deprecation_warning_is_once_per_section_not_once_per_item(tmp_path):
    """
    Per project-owner follow-up review: a 'key_contacts' section with
    several entries must still emit exactly ONE 'key_contacts is
    deprecated' warning, not one per entry -- the warning is about the
    deprecated VOCABULARY (the section), not about each configured item.
    (Each entry must be a distinct real contact -- DD-051 §3 rejects
    exact-duplicate key contacts regardless of this test's own intent.)
    """
    receptor = _write_receptor(tmp_path)
    several_contacts = [
        {"residue": "A:ASP123"}, {"residue": "A:GLU166"}, {"residue": "A:HIS57"},
    ]
    cfg = _load(tmp_path, {
        "output": _ranking_output(tmp_path),
        "ranking": {
            "strategy": "single", "metrics": ["key_contact_satisfaction"],
            "key_contacts": several_contacts,
        },
    }, receptor=receptor)
    key_contacts_warnings = [w for w in cfg.deprecation_warnings if "'key_contacts' is deprecated" in w]
    assert len(key_contacts_warnings) == 1
    assert len(cfg.deprecation_warnings) == 2  # key_contacts + list-form metrics, nothing per-item


def test_fingerprint_reference_present_emits_deprecation_warning(tmp_path):
    ref_csv = _write_reference_dataset(tmp_path)
    cfg = _load(tmp_path, {
        "output": _ranking_output(tmp_path),
        "ranking": {
            "strategy": "single", "metrics": ["fingerprint_similarity"],
            "fingerprint_reference": {"interactions_csv": str(ref_csv)},
        },
    })
    assert any("'fingerprint_reference' is deprecated" in w for w in cfg.deprecation_warnings)


def test_list_form_metrics_emits_deprecation_warning(tmp_path):
    cfg = _load(tmp_path, {
        "output": _ranking_output(tmp_path),
        "ranking": {"strategy": "single", "metrics": ["docking_score"]},
    })
    assert any("list-form 'metrics'/'weights' is deprecated" in w for w in cfg.deprecation_warnings)


def test_new_vocabulary_document_has_no_deprecation_warnings(tmp_path):
    cfg = _load(tmp_path, {
        "meta": {"schema_version": 2},
        "binding_requirements": {"essential_residues": [{"residue": "A:ASP123"}]},
        "output": _ranking_output(tmp_path),
        "ranking": {"strategy": "single", "metrics": {"docking_score": None}},
    })
    assert cfg.deprecation_warnings == ()


def test_multiple_deprecated_keys_each_produce_their_own_warning(tmp_path):
    receptor = _write_receptor(tmp_path)
    ref_csv = _write_reference_dataset(tmp_path)
    cfg = _load(tmp_path, {
        "eligibility": {"mandatory": {"residue": "A:ASP123"}},
        "output": _ranking_output(tmp_path),
        "ranking": {
            "strategy": "lexicographic",
            "metrics": ["key_contact_satisfaction", "fingerprint_similarity"],
            "key_contacts": [{"residue": "A:ASP123"}],
            "fingerprint_reference": {"interactions_csv": str(ref_csv)},
        },
    }, receptor=receptor)
    assert len(cfg.deprecation_warnings) == 4  # eligibility, key_contacts, fingerprint_reference, list-form metrics


# ==========================================================
# _TOP_LEVEL_KEYS / _RANKING_KEYS pinned vocabulary (mirrors the existing
# test_analysis_workflow_config.py guard for DD-074A's own additions)
# ==========================================================


def test_ranking_keys_include_new_vocabulary_sections():
    from dock2md.workflow_config import _RANKING_KEYS
    assert {"important_residues", "reference_compound", "binding_site"} <= _RANKING_KEYS
