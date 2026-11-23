"""
DD-465: the ranking a run will apply is stated before the run starts.

A workflow whose ranking has some metrics switched off raises no
renormalization warning (DD-178), so a user who keeps the shipped weights was
never told which combination ranks their compounds. `describe_ranking_recipe`
puts it in one line; the same facts are in the run manifest.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from dock2md.ranking import RankingSpec, describe_ranking_recipe
from dock2md.workflow_config import load_workflow_config

TEMPLATES = Path(__file__).resolve().parents[2] / "src" / "dock2md" / "templates"


def test_a_weighted_recipe_lists_each_metric_with_its_effective_weight():
    spec = RankingSpec(
        strategy="weighted_rank_sum",
        metrics=("docking_score", "hydrogen_bonds"),
        primary_metric="docking_score",
        weights=(2 / 3, 1 / 3),
    )
    assert describe_ranking_recipe(spec) == (
        "Ranking: weighted_rank_sum over docking_score 0.667, hydrogen_bonds 0.333 "
        "(as set in your workflow file)."
    )


def test_an_unweighted_recipe_lists_the_metrics_only():
    spec = RankingSpec(strategy="single", metrics=("docking_score",), primary_metric="docking_score")
    assert describe_ranking_recipe(spec) == (
        "Ranking: single over docking_score (as set in your workflow file)."
    )


def test_the_shipped_standard_template_states_its_example_recipe(tmp_path, monkeypatch):
    receptor_dir = tmp_path / "receptor"
    receptor_dir.mkdir()
    (receptor_dir / "receptor.pdb").write_text(
        "ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00  0.00           N\nEND\n"
    )
    (tmp_path / "ligands").mkdir()
    (tmp_path / "ligands" / "library.sdf").write_text("")
    config = tmp_path / "workflow.yaml"
    config.write_text((TEMPLATES / "workflow_standard.yaml").read_text())
    monkeypatch.chdir(tmp_path)

    workflow = load_workflow_config(config, cli_overrides={})

    # The shipped template combines docking score and hydrogen bonds with
    # example weights (0.40 and 0.20); the notice is how a user learns that.
    assert describe_ranking_recipe(workflow.ranking_spec) == (
        "Ranking: weighted_rank_sum over docking_score 0.667, hydrogen_bonds 0.333 "
        "(as set in your workflow file)."
    )
    # And the run still records both the written and the effective weights.
    assert workflow.ranking_spec.written_weights == pytest.approx((0.4, 0.2))
    assert workflow.ranking_spec.weights == pytest.approx((2 / 3, 1 / 3))
