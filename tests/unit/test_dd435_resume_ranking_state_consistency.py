"""
test_dd435_resume_ranking_state_consistency.py

DD-435: a run killed after a compound's summary row and before its `ranking_state.jsonl` line was
resumed at exit 0 with that compound missing from `final_ranking.csv` (13 of 14 ranked, measured on a
real seeded run). A ranking-state line for a compound the summary does not list as done made the
resume rank it twice. Both are now refused before anything is appended.

The end-to-end check (a real SIGKILL snapshot, both windows) is recorded in DD-435; these tests pin
the rule itself.
"""

from __future__ import annotations

from types import SimpleNamespace

import pytest

from dock2md.exceptions import WriterError
from dock2md.resume import RANKED_SUMMARY_STATUSES, refuse_inconsistent_ranking_state

SUMMARY = "interactions.summary.csv"
STATE = "interactions.ranking_state.jsonl"


def _completed(**statuses):
    return {
        index: {"identifier": identifier, "status": status}
        for index, (identifier, status) in enumerate(statuses.items())
    }


def _state(completed, skip=()):
    return {
        index: SimpleNamespace(compound_id=row["identifier"])
        for index, row in completed.items()
        if row["status"] in RANKED_SUMMARY_STATUSES and row["identifier"] not in skip
    }


def test_a_consistent_resume_passes():
    completed = _completed(CMPD1="ok", CMPD2="zero_interactions", CMPD3="ok")
    refuse_inconsistent_ranking_state(completed, _state(completed), SUMMARY, STATE)


@pytest.mark.parametrize("status", ["gated", "filtered"])
def test_compounds_that_are_never_ranked_need_no_ranking_row(status):
    completed = _completed(CMPD1="ok", CMPD2=status)
    refuse_inconsistent_ranking_state(completed, _state(completed), SUMMARY, STATE)


def test_a_docked_compound_needs_its_ranking_row_when_ranking_is_active():
    """A dock-only run can rank on docking-derived metrics; a docked compound
    missing from the ranking state would otherwise vanish from the ranking."""
    completed = _completed(CMPD1="docked", CMPD2="docked")
    refuse_inconsistent_ranking_state(completed, _state(completed), SUMMARY, STATE)
    with pytest.raises(WriterError) as exc:
        refuse_inconsistent_ranking_state(completed, _state(completed, skip={"CMPD2"}), SUMMARY, STATE)
    assert "'CMPD2'" in str(exc.value) and "missing from" in str(exc.value)


def test_a_finished_compound_with_no_ranking_row_is_refused_by_name():
    completed = _completed(CMPD1="ok", CMPD2="ok", CMPD5="ok")
    with pytest.raises(WriterError) as exc:
        refuse_inconsistent_ranking_state(completed, _state(completed, skip={"CMPD5"}), SUMMARY, STATE)
    message = str(exc.value)
    assert "'CMPD5'" in message and "missing from" in message and "final ranking" in message
    assert "'CMPD1'" not in message


def test_a_zero_interaction_compound_needs_its_ranking_row_too():
    completed = _completed(CMPD1="zero_interactions")
    with pytest.raises(WriterError):
        refuse_inconsistent_ranking_state(completed, {}, SUMMARY, STATE)


def test_a_ranking_row_without_a_finished_compound_is_refused_by_name():
    completed = _completed(CMPD1="ok", CMPD2="ok")
    state = _state(completed)
    state[7] = SimpleNamespace(compound_id="CMPD8")
    with pytest.raises(WriterError) as exc:
        refuse_inconsistent_ranking_state(completed, state, SUMMARY, STATE)
    assert "'CMPD8'" in str(exc.value) and "twice" in str(exc.value)


def test_more_than_five_names_are_summarised():
    completed = {i: {"identifier": f"C{i}", "status": "ok"} for i in range(8)}
    with pytest.raises(WriterError) as exc:
        refuse_inconsistent_ranking_state(completed, {}, SUMMARY, STATE)
    assert "and 3 more" in str(exc.value)
