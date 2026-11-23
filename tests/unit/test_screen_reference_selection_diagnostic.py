"""
Unit tests for `screen`'s reference-vs-selection diagnostic.

`dock2md screen` applies docking-score selection (--score-cutoff /
--top-percent / --top-n) in its interactions stage, and only resolves
--reference-id/--reference-pose in its fingerprint stage. A candidate
rejected by selection is never reconstructed or analyzed, so it leaves
NO row in interactions.csv or interactions.summary.csv -- which means
`fingerprint_dataset.find_reference`, whose entire world is those two
files, cannot tell "excluded by policy" apart from "never existed".

`ScreenEngine` is the one layer holding both facts, so it draws that
distinction between the two stages. These tests exercise the REAL
`ScreenEngine._check_reference_survived_selection` against a
lightweight config stand-in (the method reads only plain attributes),
plus the plumbing that carries `InteractionsEngine.selection_exclusions`
across the stage boundary.

Selection SEMANTICS are deliberately untouched: the reference is still
fully subject to every selection flag. Only the error message changes.
"""

from __future__ import annotations

from pathlib import Path
from types import SimpleNamespace

import pytest

import dock2md.screen_engine as screen_engine_module
from dock2md.exceptions import FingerprintDatasetError, ScreenError
from dock2md.fingerprint_dataset import find_reference
from dock2md.screen_engine import ScreenEngine
from dock2md.score_selection import (
    REASON_REJECTED_CUTOFF,
    REASON_REJECTED_TOP_N,
    REASON_REJECTED_TOP_PERCENT,
)

INTERACTIONS_CSV = Path("out/interactions.csv")
SUMMARY_CSV = Path("out/interactions.summary.csv")


def _engine(
    *,
    reference_id: str = "REF",
    reference_pose: int = 1,
    score_cutoff=None,
    top_percent=None,
    top_n=None,
    selection_unit: str = "compound",
    exclusions=None,
) -> ScreenEngine:
    """
    A real `ScreenEngine` over a minimal config stand-in.
    `_check_reference_survived_selection` reads only plain attributes,
    so this needs no docking inputs, no filesystem and no engines.
    """

    engine = ScreenEngine(SimpleNamespace(
        reference_id=reference_id,
        reference_pose=reference_pose,
        score_cutoff=score_cutoff,
        top_percent=top_percent,
        top_n=top_n,
        selection_unit=selection_unit,
    ))
    engine._selection_exclusions = dict(exclusions or {})
    return engine


def _check(engine: ScreenEngine) -> None:
    engine._check_reference_survived_selection(INTERACTIONS_CSV, SUMMARY_CSV)


# ==========================================================
# Case 1: reference retained under an active policy
# ==========================================================


def test_reference_retained_under_active_policy_is_unchanged():
    """
    A policy IS active and the reference survived it -- the reference
    never appears in the exclusion map, so the gate is a no-op and the
    fingerprint stage runs exactly as before.
    """

    engine = _engine(
        reference_id="REF", reference_pose=1, top_n=10,
        # Some OTHER candidate lost; the reference did not.
        exclusions={("LOSER", 1): REASON_REJECTED_TOP_N},
    )

    _check(engine)  # must not raise


# ==========================================================
# Case 2: reference excluded by --top-n
# ==========================================================


def test_reference_excluded_by_top_n_names_the_flag():
    engine = _engine(
        reference_id="REF", reference_pose=1, top_n=5,
        exclusions={("REF", 1): REASON_REJECTED_TOP_N},
    )

    with pytest.raises(ScreenError) as excinfo:
        _check(engine)

    message = str(excinfo.value)
    assert "--top-n" in message
    assert "top_n=5" in message or "--top-n 5" in message
    assert "REF" in message
    assert "excluded" in message.lower()
    assert REASON_REJECTED_TOP_N in message


# ==========================================================
# Case 3: reference excluded by --top-percent
# ==========================================================


def test_reference_excluded_by_top_percent_names_the_flag():
    engine = _engine(
        reference_id="REF", reference_pose=2, top_percent=10.0,
        exclusions={("REF", 2): REASON_REJECTED_TOP_PERCENT},
    )

    with pytest.raises(ScreenError) as excinfo:
        _check(engine)

    message = str(excinfo.value)
    assert "--top-percent" in message
    assert "10.0" in message
    assert REASON_REJECTED_TOP_PERCENT in message


# ==========================================================
# Case 4: reference excluded by --score-cutoff
# ==========================================================


def test_reference_excluded_by_score_cutoff_names_the_flag():
    engine = _engine(
        reference_id="REF", reference_pose=1, score_cutoff=-9.5,
        exclusions={("REF", 1): REASON_REJECTED_CUTOFF},
    )

    with pytest.raises(ScreenError) as excinfo:
        _check(engine)

    message = str(excinfo.value)
    assert "--score-cutoff" in message
    assert "-9.5" in message
    assert REASON_REJECTED_CUTOFF in message


# ==========================================================
# Case 5: genuinely missing reference -- existing behavior
# ==========================================================


def test_missing_reference_is_left_to_the_existing_not_found_error():
    """
    A reference that was never discovered at all is NOT in the
    exclusion map, so the new gate stays silent and the pre-existing
    `find_reference` message is what the user still sees.
    """

    engine = _engine(
        reference_id="GHOST", reference_pose=1, top_n=5,
        exclusions={("REF", 1): REASON_REJECTED_TOP_N},
    )

    _check(engine)  # must not raise -- nothing new to say

    with pytest.raises(FingerprintDatasetError) as excinfo:
        find_reference([], "GHOST", 1)

    message = str(excinfo.value)
    assert "No valid fingerprint found for reference identifier" in message
    assert "failed compound" in message


# ==========================================================
# Case 6: no selection policy configured at all
# ==========================================================


def test_no_selection_policy_active_is_unchanged():
    """
    With no --score-cutoff/--top-percent/--top-n, nothing is ever
    rejected by a policy, the exclusion map is empty, and the gate is
    a no-op -- the explicit "no policy active" path.
    """

    engine = _engine(
        reference_id="REF", reference_pose=1,
        score_cutoff=None, top_percent=None, top_n=None,
        exclusions={},
    )

    _check(engine)  # must not raise


# ==========================================================
# Plumbing: the exclusion map crosses the stage boundary
# ==========================================================


class _FakeInteractionsEngine:
    """Stands in for the real engine; exposes only what screen reads."""

    # DD-334: screen constructs its stage-1 engine with
    # `emit_citation_summary=False`, so the double accepts it.
    def __init__(self, config, *, emit_citation_summary=True):
        self.config = config
        self.emit_citation_summary = emit_citation_summary
        self.selection_exclusions = {("REF", 1): REASON_REJECTED_TOP_N}

    def run(self):
        pass


class _FakeInteractionsEngineWithoutAttribute:
    # DD-334: see the double above.
    def __init__(self, config, *, emit_citation_summary=True):
        self.config = config
        self.emit_citation_summary = emit_citation_summary

    def run(self):
        pass


def _screen_config_stub(tmp_path: Path) -> SimpleNamespace:
    return SimpleNamespace(
        receptor=tmp_path / "receptor.pdb",
        docking=tmp_path / "poses",
        ligand=None,
        ligand_dir=None,
        poses=None,
        mode="all",
        include_hetatm=False,
        validate=False,
        fetch_pubchem=False,
        identifier_source="filename",
        output_directory=tmp_path / "out",
        keep_complexes=False,
        keep_plip_output=False,
        scores_input=None,
        score_cutoff=None,
        top_percent=None,
        top_n=5,
        selection_unit="compound",
        overwrite=False,
        quiet=True,
        engine="vina",
        gnina_score=None,
        reference_id="REF",
        reference_pose=1,
    )


def test_interactions_stage_captures_the_exclusion_map(monkeypatch, tmp_path):
    monkeypatch.setattr(
        screen_engine_module, "InteractionsConfig", lambda **kwargs: SimpleNamespace(**kwargs),
    )
    monkeypatch.setattr(
        screen_engine_module, "InteractionsEngine", _FakeInteractionsEngine,
    )

    engine = ScreenEngine(_screen_config_stub(tmp_path))
    engine._run_interactions_stage(tmp_path / "interactions.csv", None, None)

    assert engine._selection_exclusions == {("REF", 1): REASON_REJECTED_TOP_N}

    with pytest.raises(ScreenError):
        _check(engine)


def test_engine_without_exclusion_attribute_degrades_to_old_behavior(monkeypatch, tmp_path):
    """
    An engine implementation that doesn't expose the map must lose the
    diagnostic, never crash the workflow.
    """

    monkeypatch.setattr(
        screen_engine_module, "InteractionsConfig", lambda **kwargs: SimpleNamespace(**kwargs),
    )
    monkeypatch.setattr(
        screen_engine_module, "InteractionsEngine",
        _FakeInteractionsEngineWithoutAttribute,
    )

    engine = ScreenEngine(_screen_config_stub(tmp_path))
    engine._run_interactions_stage(tmp_path / "interactions.csv", None, None)

    assert engine._selection_exclusions == {}
    _check(engine)  # must not raise
