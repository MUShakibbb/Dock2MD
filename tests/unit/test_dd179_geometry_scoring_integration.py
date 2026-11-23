"""
test_dd179_geometry_scoring_integration.py

DD-179 wired into the two metrics that use it, and the promise the whole
feature rests on: **with geometry off, nothing changes at all.**

The `test_1_*` group is the important one. A scoring change that quietly
altered existing rankings would invalidate every result the project has
already produced, so "off is bit-identical" is not a nicety -- it is the
precondition for shipping this at all.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

from pathlib import Path

import pytest

from dock2md.fingerprint import FeaturePolicy, InteractionFingerprint
from dock2md.ranking import (
    GEOMETRY_OFF,
    GeometryScoring,
    KeyContact,
    KeyContactSet,
    geometry_weighted_similarity,
)
from dock2md.requirement_expression import ExactFeaturePredicate
from dock2md.workflow_config import WorkflowConfigError, load_workflow_config

_POLICY = FeaturePolicy.default()
_HB = "A:GLU166:hydrogen_bond"
_SB = "A:ASP123:salt_bridge"


def _fingerprint(features, geometry=(), *, identifier="cpd", pose=1):
    return InteractionFingerprint(
        identifier=identifier, pose=pose, score_value=-8.0,
        features=frozenset(features), chemistry_basis="reference_chemistry",
        ligand_source="explicit_ligand",
        feature_policy_id=_POLICY.policy_id, feature_policy=_POLICY.policy_string,
        geometry=geometry,
    )


def _contacts(*features):
    return KeyContactSet(
        contacts=tuple(KeyContact(predicate=ExactFeaturePredicate(feature=f)) for f in features)
    )


# ====================================================================
# 1. OFF is bit-identical -- the precondition for shipping this
# ====================================================================

@pytest.mark.parametrize("distance", [2.8, 3.5, 4.0, None])
def test_1_satisfaction_is_unchanged_by_geometry_data_while_scoring_is_off(distance):
    """
    Geometry may be present on the fingerprint -- every new run will carry
    it -- and while the feature is off it must make no difference whatsoever,
    for any distance including a poor one.
    """

    contacts = _contacts(_HB)
    without = _fingerprint({_HB})
    with_geometry = _fingerprint({_HB}, ((_HB, ((distance, None),)),))

    assert contacts.satisfaction(without) == 1.0
    assert contacts.satisfaction(with_geometry) == 1.0
    assert contacts.satisfaction(with_geometry, use_geometry=False) == 1.0


def test_1b_similarity_is_exactly_jaccard_while_scoring_is_off():
    query = _fingerprint({_HB, _SB}, ((_HB, ((3.9, None),)),))
    reference = _fingerprint({_HB}, ((_HB, ((2.8, None),)),), identifier="ref")

    # 1 shared / 2 union
    assert geometry_weighted_similarity(query, reference) == pytest.approx(0.5)
    assert geometry_weighted_similarity(
        query, reference, use_geometry=False
    ) == pytest.approx(0.5)


def test_1c_a_fingerprint_with_no_geometry_ranks_as_it_always_did_even_with_scoring_on():
    """
    An older dataset carries no geometry. Switching the feature on must not
    penalize it -- ungraded means ungraded, never "bad".
    """

    contacts = _contacts(_HB)
    legacy = _fingerprint({_HB})

    assert contacts.satisfaction(legacy, use_geometry=True) == 1.0


# ====================================================================
# 2. ON, it grades what it should
# ====================================================================

def test_2_good_geometry_outscores_poor_geometry():
    contacts = _contacts(_HB)
    good = _fingerprint({_HB}, ((_HB, ((2.8, None),)),))
    poor = _fingerprint({_HB}, ((_HB, ((3.9, None),)),))

    good_score = contacts.satisfaction(good, use_geometry=True)
    poor_score = contacts.satisfaction(poor, use_geometry=True)

    assert good_score == 1.0
    assert 0.0 < poor_score < 1.0
    assert poor_score < good_score


def test_2b_an_absent_contact_still_scores_zero_not_a_partial_credit():
    """Quality only ever scales a term that is already present, so absence
    needs no separate rule -- but it has to be true, not assumed."""

    contacts = _contacts(_HB)
    missing = _fingerprint({_SB}, ((_SB, ((3.0, None),)),))

    assert contacts.satisfaction(missing, use_geometry=True) == 0.0


def test_2c_satisfaction_stays_within_zero_and_one():
    contacts = _contacts(_HB, _SB)
    for distance in (2.0, 2.8, 3.5, 4.0, 5.0):
        fingerprint = _fingerprint(
            {_HB, _SB}, ((_HB, ((distance, None),)), (_SB, ((distance, None),))),
        )
        value = contacts.satisfaction(fingerprint, use_geometry=True)
        assert 0.0 <= value <= 1.0


def test_2d_similarity_matches_jaccard_when_the_geometry_matches_the_reference():
    """
    The two agree by construction when every shared feature reproduces the
    reference exactly -- which is what makes geometry a REFINEMENT of the
    existing metric rather than a different one wearing its name.
    """

    query = _fingerprint({_HB}, ((_HB, ((2.8, None),)),))
    reference = _fingerprint({_HB}, ((_HB, ((2.8, None),)),), identifier="ref")

    assert geometry_weighted_similarity(
        query, reference, use_geometry=True
    ) == pytest.approx(geometry_weighted_similarity(query, reference))


def test_2e_similarity_drops_when_the_candidate_reproduces_the_geometry_poorly():
    reference = _fingerprint({_HB}, ((_HB, ((2.8, None),)),), identifier="ref")
    close = _fingerprint({_HB}, ((_HB, ((2.9, None),)),))
    far = _fingerprint({_HB}, ((_HB, ((4.0, None),)),))

    close_score = geometry_weighted_similarity(close, reference, use_geometry=True)
    far_score = geometry_weighted_similarity(far, reference, use_geometry=True)

    assert far_score < close_score <= 1.0


def test_2f_a_reference_without_geometry_falls_back_rather_than_scoring_zero():
    """Approved edge case: the gap is in the REFERENCE, so the candidate must
    not pay for it."""

    reference = _fingerprint({_HB}, identifier="ref")
    query = _fingerprint({_HB}, ((_HB, ((2.8, None),)),))

    assert geometry_weighted_similarity(
        query, reference, use_geometry=True
    ) == pytest.approx(1.0)


# ====================================================================
# 3. The config surface
# ====================================================================

_RESIDUES = [("ASP", "A", 123), ("GLU", "A", 166), ("HIS", "A", 57)]


def _receptor(tmp_path: Path) -> Path:
    tmp_path.mkdir(parents=True, exist_ok=True)
    path = tmp_path / "receptor.pdb"
    path.write_text("\n".join(
        f"ATOM  {i + 1:>5} CA   {rn:>3} {ch}{rs:>4}"
        "    0.000   0.000   0.000  1.00  0.00           C"
        for i, (rn, ch, rs) in enumerate(_RESIDUES)
    ) + "\n")
    return path


def _load(tmp_path: Path, ranking_yaml: str):
    receptor = _receptor(tmp_path)
    (tmp_path / "ligands.sdf").write_text("")
    path = tmp_path / "workflow.yaml"
    path.write_text(
        "meta:\n  schema_version: 2\n"
        f"receptor: {receptor}\nligands: {tmp_path / 'ligands.sdf'}\n"
        "docking:\n  box:\n    center: [0.0, 0.0, 0.0]\n"  # DD-464: a box is required
        "output:\n"
        f"  interactions_csv: {tmp_path / 'i.csv'}\n"
        f"  final_ranking_csv: {tmp_path / 'r.csv'}\n"
        + ranking_yaml
    )
    return load_workflow_config(path, cli_overrides={})


_WITH_GEOMETRY = """ranking:
  strategy: weighted_rank_sum
  metrics:
    docking_score:
      weight: 0.60
    important_residue_coverage:
      weight: 0.40
      residues:
        - A:ASP123
      geometry:
        enabled: true
"""


def test_3_geometry_reaches_the_ranking_spec_from_the_yaml(tmp_path):
    config = _load(tmp_path, _WITH_GEOMETRY)
    assert config.ranking_spec.geometry == GeometryScoring(important_residues=True)


def test_3b_omitting_the_block_leaves_geometry_off(tmp_path):
    config = _load(tmp_path, _WITH_GEOMETRY.replace(
        "      geometry:\n        enabled: true\n", "",
    ))
    assert config.ranking_spec.geometry == GEOMETRY_OFF
    assert config.ranking_spec.geometry.any_enabled is False


def test_3c_the_block_is_refused_on_a_metric_that_cannot_grade_geometry(tmp_path):
    """DD-179 §1a: binding_site_coverage measures extent, not quality, and
    must not quietly accept a geometry block."""

    with pytest.raises(WorkflowConfigError):
        _load(tmp_path, """ranking:
  strategy: weighted_rank_sum
  metrics:
    docking_score:
      weight: 0.60
    binding_site_coverage:
      weight: 0.40
      residues:
        - A:GLU166
      geometry:
        enabled: true
""")


def test_3d_geometry_inside_a_disabled_metric_is_inert_like_everything_else(tmp_path):
    """
    DD-178's rule reaching DD-179: switching a metric off makes its WHOLE
    block inert, geometry included. The configuration survives being
    switched off -- that is the entire reason the switch is better than
    deleting the block.

    Worth pinning because the tempting alternative (refusing an enabled
    geometry block on a disabled metric) would be dead code: `geometry:`
    lives inside its metric and is only read for an enabled one.
    """

    config = _load(tmp_path, """ranking:
  strategy: single
  metrics:
    docking_score:
    important_residue_coverage:
      enabled: false
      residues:
        - A:ASP123
      geometry:
        enabled: true
""")

    assert config.ranking_spec.metrics == ("docking_score",)
    assert config.ranking_spec.geometry == GEOMETRY_OFF


def test_3e_no_kernel_or_sigma_knob_is_accepted(tmp_path):
    """DD-179 §2 / owner instruction: those stay internal until the benchmark
    justifies a default. Accepting one now would make it public API."""

    with pytest.raises(WorkflowConfigError):
        _load(tmp_path, _WITH_GEOMETRY.replace(
            "        enabled: true\n", "        enabled: true\n        sigma: 1.2\n",
        ))


def test_3f_a_non_boolean_enabled_is_refused(tmp_path):
    with pytest.raises(WorkflowConfigError, match="must be true or false"):
        _load(tmp_path, _WITH_GEOMETRY.replace("enabled: true", "enabled: 'yes'"))


# ====================================================================
# 4. The shipped template
# ====================================================================

def test_4_the_template_ships_geometry_off_in_both_places():
    import yaml

    template = (
        Path(__file__).parent.parent.parent
        / "src" / "dock2md" / "templates" / "workflow_standard.yaml"
    )
    metrics = yaml.safe_load(template.read_text())["ranking"]["metrics"]

    for name in ("important_residue_coverage", "interaction_similarity"):
        assert metrics[name]["geometry"]["enabled"] is False, name

    assert "geometry" not in metrics["binding_site_coverage"], (
        "binding_site_coverage must not offer geometry -- DD-179 §1a"
    )
