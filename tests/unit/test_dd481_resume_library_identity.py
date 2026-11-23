"""
DD-481: a docking resume skips finished compounds by `candidate_index`, so a
library edited or reordered between the interrupted run and the resume made it
skip the wrong compounds and finish at exit 0. The summary rows carry the
identifier of the compound at each index; a resume now refuses when the
library at that index names a different compound.
"""

from __future__ import annotations

from types import SimpleNamespace

import pytest

from dock2md.exceptions import WriterError
from dock2md.resume import refuse_changed_library


def _library(*names):
    return [SimpleNamespace(identifier=n) for n in names]


def _completed(**by_index):
    return {int(k[1:]): {"identifier": v, "status": "ok"} for k, v in by_index.items()}


def test_unchanged_library_resumes():
    refuse_changed_library(_completed(i0="a", i1="b"), _library("a", "b", "c"))


def test_reordered_library_is_refused():
    with pytest.raises(WriterError, match="candidate 0.*'a'.*'b'"):
        refuse_changed_library(_completed(i0="a"), _library("b", "a", "c"))


def test_replaced_compound_is_refused():
    with pytest.raises(WriterError, match="candidate 1"):
        refuse_changed_library(_completed(i0="a", i1="b"), _library("a", "x", "c"))


def test_shortened_library_is_refused():
    with pytest.raises(WriterError, match="candidate 2.*only 2"):
        refuse_changed_library(_completed(i2="c"), _library("a", "b"))


def test_a_row_without_an_identifier_is_not_judged():
    refuse_changed_library({0: {"identifier": "", "status": "ok"}}, _library("zzz"))


def test_the_message_names_the_way_out():
    with pytest.raises(WriterError) as exc:
        refuse_changed_library(_completed(i0="a"), _library("b"))
    assert "resume: 'never'" in str(exc.value.fix_suggestion)


def test_an_identifier_with_trailing_space_is_not_a_false_refusal():
    refuse_changed_library(_completed(i0="a"), _library("a "))


def test_the_coordinator_checks_the_library_right_after_reading_the_finished_rows():
    """Structural, not behavioural: a real RunEngine resume needs a docking run.

    It pins the one call that makes the helper matter, so deleting it fails here.
    """
    import inspect

    from dock2md.run_engine import coordinator

    source = inspect.getsource(coordinator)
    read = source.index("resume_module.read_completed_candidates(summary_csv)")
    check = source.index("resume_module.refuse_changed_library(completed, candidates)")
    assert 0 < check - read < 200
