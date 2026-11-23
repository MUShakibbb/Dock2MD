"""
DD-417: a pharmacophore query with fewer than three switched-on features is said to be unsearchable.

Pharmit refuses a search with fewer than three switched-on points. In the DD-409 run (EV-BENCH-269)
17 of 25 queries built with the shipped defaults had two, and the export wrote them with no warning
and a card that only said how many were "switched on". Option 1 of the entry: the file is still
written (a start a user can add points to), the log warns and the card says so.
"""

from __future__ import annotations

import json
import logging

import pytest

from dock2md.interaction_dataset import InteractionDatasetWriter, InteractionRecord, ProcessingSummaryRecord
from dock2md.model_dataset import export_model_dataset

_SENTENCE = "Pharmit needs at least 3 to search"


def _record(identifier, resnum, x):
    return InteractionRecord(
        identifier=identifier, pose=1,
        docking_engine="vina", score_name="vina_affinity", score_value=-9.0,
        score_direction="lower_is_better", score_units="kcal/mol",
        protein_chain="A", protein_resname="TRP", protein_resnum=resnum,
        ligand_chain="L", ligand_resname="LIG", ligand_resnum=1,
        interaction_type="hydrophobic", protein_atom_ids="12", ligand_atom_ids="900",
        distance=3.6, angle=None, details="", chemistry_basis="test", ligand_source="test",
        ligand_coords=(x, 0.0, 0.0), protein_coords=(x + 3.5, 0.0, 0.0), ligand_feature="hydrophobic",
    )


def _dataset(tmp_path, n_features):
    """Four compounds sharing `n_features` hydrophobic features 10 Å apart (one feature each)."""

    path = tmp_path / "dock" / "interactions.csv"
    path.parent.mkdir()
    with InteractionDatasetWriter(path) as writer:
        for i, identifier in enumerate(["C1", "C2", "C3", "C4"]):
            writer.write_records([_record(identifier, 80 + k, 10.0 * k + 0.1 * i) for k in range(n_features)])
            writer.write_summary(ProcessingSummaryRecord(
                identifier=identifier, pose=1, cid=None, ligand_source="test",
                status="ok", interaction_count=n_features, chemistry_basis="test",
            ))
    return path


def _export(tmp_path, n_features, caplog, **kwargs):
    with caplog.at_level(logging.WARNING, logger="dock2md.model_dataset"):
        export_model_dataset(_dataset(tmp_path, n_features), tmp_path / "out", pharmacophore=True, **kwargs)
    manifest = json.loads((tmp_path / "out" / "dataset_manifest.json").read_text())["pharmacophore_query"]
    card = (tmp_path / "out" / "DATASET_CARD.md").read_text()
    warned = [r.getMessage() for r in caplog.records if "Pharmit refuses a search" in r.getMessage()]
    return manifest, card, warned


@pytest.mark.parametrize("n_features", [1, 2])
def test_fewer_than_three_switched_on_is_warned_and_on_the_card(tmp_path, caplog, n_features):
    manifest, card, warned = _export(tmp_path, n_features, caplog)

    assert manifest["features_enabled"] == n_features == manifest["features_written"]
    assert (tmp_path / "out" / "pharmacophore.json").exists()  # still written: option 1, not a refusal
    assert f"Only {n_features} feature(s) are switched on, and {_SENTENCE}" in card
    assert "No other feature reached the support threshold" in card
    assert warned == [
        f"The pharmacophore query has {n_features} switched-on feature(s) of {n_features} written; "
        "Pharmit refuses a search with fewer than 3. No other feature reached the support threshold; "
        "export again with a lower `pharmacophore_min_support`."
    ]


def test_three_switched_on_says_nothing(tmp_path, caplog):
    manifest, card, warned = _export(tmp_path, 3, caplog)

    assert manifest["features_enabled"] == 3
    assert _SENTENCE not in card
    assert warned == []


def test_a_cap_below_three_points_to_the_cap_not_the_support(tmp_path, caplog):
    """
    Three written, two switched on by `pharmacophore_max_enabled=2`: the cap limited the query, so
    lowering the support would change nothing (the review of PR #440 caught the first wording).
    """

    manifest, card, warned = _export(tmp_path, 3, caplog, pharmacophore_max_enabled=2)

    assert (manifest["features_written"], manifest["features_enabled"]) == (3, 2)
    remedy = (
        "Switch more on in Pharmit from the 1 written switched off, or export again with "
        "`pharmacophore_max_enabled` of at least 3."
    )
    assert remedy in card
    assert len(warned) == 1 and warned[0].endswith(remedy)
    assert "pharmacophore_min_support" not in warned[0]


@pytest.mark.parametrize("n_features, max_enabled", [(2, 1), (2, 2), (1, 1)])
def test_too_few_written_and_a_cap_below_three_name_both_settings(tmp_path, caplog, n_features, max_enabled):
    """Either change alone still leaves fewer than three on, so the advice names both."""

    manifest, card, warned = _export(tmp_path, n_features, caplog, pharmacophore_max_enabled=max_enabled)

    assert manifest["features_enabled"] == min(n_features, max_enabled)
    remedy = (
        f"Only {n_features} feature(s) reached the support threshold and `pharmacophore_max_enabled` "
        f"is {max_enabled}; export again with a lower `pharmacophore_min_support` and "
        "`pharmacophore_max_enabled` of at least 3."
    )
    assert remedy in card
    assert len(warned) == 1 and warned[0].endswith(remedy)
