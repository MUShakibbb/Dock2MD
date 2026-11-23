"""
test_dd179_defaults_never_touch_geometry.py

DD-179's provisional constants (`_SIGMA_DISTANCE`, the per-interaction-type
optima and cutoffs) are NOT calibrated -- §2 records every one of them as
pending the benchmark in §3. They are therefore only defensible if they
cannot influence a run that has not explicitly asked for geometry scoring.

This file proves that, rather than asserting it. Reading the code shows two
gated call sites; these tests make the geometry functions raise on any call
and then run real ranking, so "unreachable" is demonstrated by the run
completing rather than by inspection.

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
import yaml

from dock2md import geometry_quality
from dock2md.fingerprint import FeaturePolicy, InteractionFingerprint
from dock2md.ranking import (
    KeyContact,
    KeyContactSet,
    geometry_weighted_similarity,
)
from dock2md.requirement_expression import ExactFeaturePredicate

TEMPLATES = Path(__file__).parent.parent.parent / "src" / "dock2md" / "templates"
_POLICY = FeaturePolicy.default()
_HB = "A:GLU166:hydrogen_bond"


@pytest.fixture
def geometry_is_a_landmine(monkeypatch):
    """Every scoring entry point in `geometry_quality` becomes an error.

    Any code path that consults a provisional constant now fails loudly
    instead of quietly returning a number.
    """

    def explode(*args, **kwargs):  # pragma: no cover - the point is it never runs
        raise AssertionError(
            "geometry scoring was reached with geometry disabled -- an "
            "uncalibrated DD-179 constant just influenced a default run"
        )

    for name in ("quality_within_range", "quality_against_reference",
                 "best_quality_within_range"):
        monkeypatch.setattr(geometry_quality, name, explode)
        # ranking.py imported two of these by value, so patch there too.
        import dock2md.ranking as ranking_module
        if hasattr(ranking_module, name):
            monkeypatch.setattr(ranking_module, name, explode)


def _fingerprint(features, geometry=(), identifier="cpd"):
    return InteractionFingerprint(
        identifier=identifier, pose=1, score_value=-8.0,
        features=frozenset(features), chemistry_basis="reference_chemistry",
        ligand_source="explicit_ligand",
        feature_policy_id=_POLICY.policy_id, feature_policy=_POLICY.policy_string,
        geometry=geometry,
    )


def test_1_satisfaction_never_consults_geometry_while_disabled(geometry_is_a_landmine):
    """Even with geometry data present on the fingerprint -- which every new
    run will have -- the disabled path must not read it."""

    contacts = KeyContactSet(
        contacts=(KeyContact(predicate=ExactFeaturePredicate(feature=_HB)),)
    )
    query = _fingerprint({_HB}, ((_HB, ((3.9, 140.0),)),))

    assert contacts.satisfaction(query) == 1.0
    assert contacts.satisfaction(query, use_geometry=False) == 1.0


def test_2_similarity_never_consults_geometry_while_disabled(geometry_is_a_landmine):
    query = _fingerprint({_HB}, ((_HB, ((3.9, None),)),))
    reference = _fingerprint({_HB}, ((_HB, ((2.8, None),)),), identifier="ref")

    assert geometry_weighted_similarity(query, reference) == pytest.approx(1.0)


def test_3_the_landmine_really_would_fire(geometry_is_a_landmine):
    """
    The negative control, and the reason the two tests above mean anything:
    with geometry ON, the patched functions ARE reached and do raise. Without
    this, both tests would pass just as well if the fixture were broken.
    """

    contacts = KeyContactSet(
        contacts=(KeyContact(predicate=ExactFeaturePredicate(feature=_HB)),)
    )
    query = _fingerprint({_HB}, ((_HB, ((3.9, None),)),))

    with pytest.raises(AssertionError, match="uncalibrated DD-179 constant"):
        contacts.satisfaction(query, use_geometry=True)


@pytest.mark.parametrize(
    "name", ["workflow_standard.yaml", "workflow_existing_docking.yaml"],
)
def test_4_every_shipped_template_ships_geometry_off(name):
    """The other half: the constants are unreachable by default only if no
    shipped template turns geometry on."""

    metrics = yaml.safe_load((TEMPLATES / name).read_text())["ranking"]["metrics"]
    for metric, block in metrics.items():
        geometry = (block or {}).get("geometry")
        if geometry is not None:
            assert geometry["enabled"] is False, f"{name}: {metric} ships geometry ON"


def test_5_the_provisional_constants_stay_module_private():
    """
    Not exported, not configurable. DD-179 §2 keeps sigma, the kernel shape
    and the per-type optima internal until the benchmark justifies a default,
    so exposing one later has to be a deliberate act.
    """

    assert not hasattr(geometry_quality, "SIGMA_DISTANCE")
    assert not hasattr(geometry_quality, "SIGMA_ANGLE")
    assert not hasattr(geometry_quality, "DISTANCE_GEOMETRY")
    # The public surface is the graded-type vocabulary, not the numbers.
    assert hasattr(geometry_quality, "DISTANCE_GRADED_TYPES")
