"""
Unit tests for models.py's `DockingScore`/`ScoreDirection` -- the
normalized, engine-agnostic score object introduced for the
multi-docking-engine adapter boundary. Synthetic, deterministic --
no files, no fixtures. Proves a malformed score can never silently
enter ranking/cutoff logic.
"""

from __future__ import annotations

import math

import pytest

from dock2md.models import DockingScore, ScoreDirection


def test_valid_score_constructs():
    score = DockingScore(
        engine="vina", name="vina_affinity", value=-9.5,
        direction=ScoreDirection.LOWER_IS_BETTER, units="kcal/mol",
    )
    assert score.value == -9.5
    assert score.direction is ScoreDirection.LOWER_IS_BETTER


def test_units_is_optional():
    score = DockingScore(
        engine="gnina", name="CNNscore", value=0.87,
        direction=ScoreDirection.HIGHER_IS_BETTER,
    )
    assert score.units is None


@pytest.mark.parametrize("engine", ["", "   "])
def test_blank_engine_rejected(engine):
    with pytest.raises(ValueError, match="engine"):
        DockingScore(
            engine=engine, name="vina_affinity", value=-9.0,
            direction=ScoreDirection.LOWER_IS_BETTER,
        )


@pytest.mark.parametrize("name", ["", "   "])
def test_blank_name_rejected(name):
    with pytest.raises(ValueError, match="name"):
        DockingScore(
            engine="vina", name=name, value=-9.0,
            direction=ScoreDirection.LOWER_IS_BETTER,
        )


@pytest.mark.parametrize("value", [math.nan, math.inf, -math.inf])
def test_non_finite_value_rejected(value):
    with pytest.raises(ValueError, match="finite"):
        DockingScore(
            engine="vina", name="vina_affinity", value=value,
            direction=ScoreDirection.LOWER_IS_BETTER,
        )


def test_free_form_direction_string_rejected():
    """
    A typo'd/free-form string direction must never silently pass --
    only a real `ScoreDirection` member is accepted, exactly the
    "no free-form string that can carry a typo into ranking logic"
    requirement.
    """

    with pytest.raises(ValueError, match="ScoreDirection"):
        DockingScore(
            engine="vina", name="vina_affinity", value=-9.0,
            direction="lower_is_better",  # deliberately a plain string
        )
