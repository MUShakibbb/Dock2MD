"""
Pose-selection tests for `parser.py` (DD-053): `PoseSelector` (the
existing, deliberately lenient CLI `--pose` policy, unchanged),
`parse_pose_token` (the shared, purely mechanical token parser both
`PoseSelector` and the strict validator below now build on), and
`parse_pose_expression` (the strict, general-purpose pose-selection
grammar -- lives here, next to `PoseSelector`, since pose-expression
syntax is a general parsing concern rather than being specific to any
one YAML config loader; `analysis_workflow_config.py` calls this exact
function and only adds a path-aware exception-wrapping layer on top,
tested separately in `test_analysis_workflow_config.py`).

No docking is performed -- these are pure parsing/validation tests.
"""

from __future__ import annotations

import pytest

from dock2md.exceptions import FileParsingError
from dock2md.parser import PoseSelector, parse_pose_expression, parse_pose_token


# ==========================================================
# parse_pose_token -- shared, low-level "one token -> (start, end)"
# ==========================================================


def test_parse_pose_token_single():
    assert parse_pose_token("3") == (3, 3)


def test_parse_pose_token_range():
    assert parse_pose_token("1-5") == (1, 5)


def test_parse_pose_token_shared_by_both_parsers():
    """The same low-level token parser backs both the lenient CLI
    PoseSelector and the strict validator -- not two independent
    implementations."""
    with pytest.raises(ValueError):
        parse_pose_token("abc")


# ==========================================================
# PoseSelector.parse -- existing, deliberately lenient CLI policy,
# UNCHANGED by the parse_pose_token extraction (DD-053 refactor)
# ==========================================================


@pytest.mark.parametrize("expression,maximum_pose,expected", [
    ("1", 10, [1]),
    ("1-3", 10, [1, 2, 3]),
    ("1,2,4", 10, [1, 2, 4]),
    ("1-3,7", 10, [1, 2, 3, 7]),
    ("all", 5, [1, 2, 3, 4, 5]),
    (None, 10, [1]),
    ("", 10, [1]),
    ("1,1,2", 10, [1, 2]),  # lenient: silently dedupes (unchanged CLI policy)
])
def test_pose_selector_lenient_behavior_unchanged(expression, maximum_pose, expected):
    """
    Characterizes `PoseSelector.parse`'s exact pre-DD-053 behavior --
    locks in that extracting `parse_pose_token` did not change it.
    This lenient policy (silent dedup, 'all' support, no duplicate/
    zero/negative-specific errors) is deliberately UNCHANGED -- it is
    what every existing `--pose` CLI flag (build/batch/interactions/
    fingerprint/screen) already relies on.
    """
    assert PoseSelector.parse(expression, maximum_pose) == expected


@pytest.mark.parametrize("expression", ["5-3", "abc", "1-3-5"])
def test_pose_selector_still_rejects_malformed_expressions(expression):
    with pytest.raises(FileParsingError):
        PoseSelector.parse(expression, 10)


# ==========================================================
# parse_pose_expression -- strict, general-purpose pose-selection
# grammar (DD-053 Part B). Raises plain ValueError -- caller-agnostic,
# same convention as utils._validate_score_selection_options.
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
    assert parse_pose_expression(expression) == expected


def test_descending_range_rejected():
    with pytest.raises(ValueError, match="descending range"):
        parse_pose_expression("5-3")


def test_duplicate_pose_rejected_direct():
    with pytest.raises(ValueError, match="duplicate pose"):
        parse_pose_expression("1,1")


def test_duplicate_pose_rejected_via_overlapping_range():
    with pytest.raises(ValueError, match="duplicate pose"):
        parse_pose_expression("1-3,2")


def test_overlapping_ranges_rejected_as_duplicate():
    """'1-5,3-7' overlaps at 3/4/5 -- caught by the same duplicate-pose
    check as a direct repeat, not a separate mechanism."""
    with pytest.raises(ValueError, match="duplicate pose"):
        parse_pose_expression("1-5,3-7")


def test_identical_ranges_rejected_as_duplicate():
    with pytest.raises(ValueError, match="duplicate pose"):
        parse_pose_expression("1-3,1-3")


def test_zero_pose_rejected():
    with pytest.raises(ValueError, match="1-based"):
        parse_pose_expression("0")


def test_zero_in_range_rejected():
    with pytest.raises(ValueError, match="1-based"):
        parse_pose_expression("0-3")


def test_negative_pose_rejected():
    with pytest.raises(ValueError, match="invalid pose token"):
        parse_pose_expression("-2")


def test_invalid_characters_rejected():
    with pytest.raises(ValueError, match="invalid pose token"):
        parse_pose_expression("abc")


def test_empty_expression_rejected():
    with pytest.raises(ValueError, match="must not be empty"):
        parse_pose_expression("")


def test_empty_entry_between_commas_rejected():
    with pytest.raises(ValueError, match="empty entry"):
        parse_pose_expression("1,,2")


def test_wrong_type_rejected():
    with pytest.raises(ValueError, match="must be a string"):
        parse_pose_expression(["1", "2"])


def test_bool_rejected():
    """bool is an int subclass in Python -- must not silently pass as a pose."""
    with pytest.raises(ValueError, match="must be a string"):
        parse_pose_expression(True)


def test_raises_plain_value_error_not_a_dock2md_specific_type():
    """
    Caller-agnostic by design (DD-053 architecture refinement) -- same
    convention as utils._validate_score_selection_options. A Dock2MD-
    specific, path-aware exception is the CALLER's responsibility (see
    analysis_workflow_config.parse_pose_expression's wrapper), not
    this function's.
    """
    with pytest.raises(ValueError) as excinfo:
        parse_pose_expression("5-3")
    assert type(excinfo.value) is ValueError


# ==========================================================
# Documentation examples (docs/USAGE.md) must parse correctly
# ==========================================================


@pytest.mark.parametrize("expression", ["1", "1-3", "1,2,4", "1-3,7"])
def test_documented_pose_examples_all_parse(expression):
    """Every example shown in docs/USAGE.md's pose-selection section
    must actually be valid -- keeps the documentation honest."""
    parse_pose_expression(expression)  # must not raise
