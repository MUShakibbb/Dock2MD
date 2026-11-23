"""
DD-134: multi-pose interaction analysis.

Two things are under test here, and they are deliberately separate. The
first is the ORDERING owner (`ranking.select_pose_cohort`) -- which poses
a compound contributes, and in what order. The second is the CONFIGURATION
surface (`interactions.poses_per_compound`) and its resume guard.

What is NOT tested here is the reconstruct/PLIP loop itself, which needs
real docking output and lives with the slow integration suites. The
regression this file exists to prevent is a design one: that the cohort
gets ordered by raw docking score instead of by the primary metric, which
would silently change which pose a `cnn_affinity` run analyzes even at
`poses_per_compound: 1`.
"""

from __future__ import annotations

import pytest

from dock2md.docking_scores import DockingScoreRecord
from dock2md.models import DockingScore, ScoreDirection
from dock2md.ranking import (
    RankingError,
    select_pose_cohort,
    select_representative_record,
)
from dock2md.utils import RunConfig
from dock2md.workflow_config import WorkflowConfigError, load_workflow_config


def _rec(identifier, pose, score, name, direction, raw=None, engine="gnina"):
    return DockingScoreRecord(
        identifier=identifier, docking_file=None, pose=pose,
        score=DockingScore(engine=engine, name=name, value=score, direction=direction, units=None),
        score_source="gnina_pdbqt", raw_scores=raw,
    )


def _vina_records():
    return [
        _rec("L", 1, -9.0, "vina_affinity", ScoreDirection.LOWER_IS_BETTER, engine="vina"),
        _rec("L", 2, -11.0, "vina_affinity", ScoreDirection.LOWER_IS_BETTER, engine="vina"),
        _rec("L", 3, -10.0, "vina_affinity", ScoreDirection.LOWER_IS_BETTER, engine="vina"),
    ]


def _gnina_records():
    """Execution primary CNNscore; pose 1 best by CNNscore, pose 2 best by CNNaffinity."""
    return [
        _rec("L", 1, 0.95, "CNNscore", ScoreDirection.HIGHER_IS_BETTER,
             raw={"CNNaffinity": 5.0, "minimizedAffinity": -8.0}),
        _rec("L", 2, 0.80, "CNNscore", ScoreDirection.HIGHER_IS_BETTER,
             raw={"CNNaffinity": 7.5, "minimizedAffinity": -9.0}),
        _rec("L", 3, 0.70, "CNNscore", ScoreDirection.HIGHER_IS_BETTER,
             raw={"CNNaffinity": 6.0, "minimizedAffinity": -7.0}),
    ]


# ---------- the ordering owner ----------


def test_cohort_is_ordered_best_first():
    cohort = select_pose_cohort(_vina_records(), "docking_score", 3)
    assert [r.pose for r in cohort] == [2, 3, 1]


def test_representative_is_always_the_cohort_head():
    """
    The property the whole design rests on: the representative cannot
    fall outside the analyzed set, because it IS the set's first element.
    """

    for metric in ("docking_score", "cnn_score", "cnn_affinity", "minimized_affinity"):
        records = _gnina_records()
        cohort = select_pose_cohort(records, metric, 2)
        assert cohort[0].pose == select_representative_record(records, metric).pose


def test_cohort_of_one_reproduces_the_representative_for_a_non_docking_score_metric():
    """
    THE backward-compatibility regression. Ordering the cohort by raw
    docking score would put pose 1 (best CNNscore) first here, while
    pre-DD-134 behaviour analyzes pose 2 (best cnn_affinity). A cohort of
    one must reproduce the latter, for every primary metric -- not just
    the default.
    """

    records = _gnina_records()
    cohort = select_pose_cohort(records, "cnn_affinity", 1)
    assert len(cohort) == 1
    assert cohort[0].pose == 2
    assert cohort[0].pose != select_pose_cohort(records, "cnn_score", 1)[0].pose


def test_cohort_larger_than_available_poses_is_clamped_not_an_error():
    """Asking for five poses from a three-pose output is a smaller cohort, never a failure."""

    cohort = select_pose_cohort(_vina_records(), "docking_score", 25)
    assert [r.pose for r in cohort] == [2, 3, 1]


def test_cohort_ties_break_by_lowest_pose_number():
    records = [
        _rec("L", 3, -10.0, "vina_affinity", ScoreDirection.LOWER_IS_BETTER, engine="vina"),
        _rec("L", 1, -10.0, "vina_affinity", ScoreDirection.LOWER_IS_BETTER, engine="vina"),
        _rec("L", 2, -10.0, "vina_affinity", ScoreDirection.LOWER_IS_BETTER, engine="vina"),
    ]
    assert [r.pose for r in select_pose_cohort(records, "docking_score", 3)] == [1, 2, 3]


def test_cohort_excludes_poses_with_no_value_for_the_primary_metric():
    """
    A pose whose primary-metric term is missing is unrankable, not merely
    worst: it must not pad the cohort out to N. Otherwise a compound
    would appear to contribute an analyzed pose that was never legitimately
    selected.
    """

    records = [
        _rec("L", 1, 0.9, "CNNscore", ScoreDirection.HIGHER_IS_BETTER,
             raw={"CNNaffinity": 7.5}),
        _rec("L", 2, 0.8, "CNNscore", ScoreDirection.HIGHER_IS_BETTER,
             raw={"CNNaffinity": float("nan")}),
        _rec("L", 3, 0.7, "CNNscore", ScoreDirection.HIGHER_IS_BETTER, raw={}),
    ]
    cohort = select_pose_cohort(records, "cnn_affinity", 3)
    assert [r.pose for r in cohort] == [1]


def test_cohort_rejects_non_positive_count():
    with pytest.raises(RankingError, match="at least 1"):
        select_pose_cohort(_vina_records(), "docking_score", 0)


def test_cohort_rejects_interaction_derived_metric():
    """
    Multi-pose analysis removes the MECHANICAL obstacle to selecting by an
    interaction-derived metric; the restriction must survive anyway, on the
    statistical grounds DD-134 records.
    """

    with pytest.raises(RankingError, match="cannot select a representative pose"):
        select_pose_cohort(_vina_records(), "key_contact_satisfaction", 5)


# ---------- the configuration surface ----------


def test_run_config_defaults_to_one_pose():
    config = RunConfig(
        receptor="r.pdb", ligands="l.sdf", csv_output="out.csv", score_threshold=-7.0, box_center=(0.0, 0.0, 0.0),
    )
    assert config.poses_per_compound == 1


def test_run_config_rejects_non_positive_poses_per_compound():
    with pytest.raises(ValueError, match="poses_per_compound"):
        RunConfig(
            receptor="r.pdb", ligands="l.sdf", csv_output="out.csv",
            score_threshold=-7.0, poses_per_compound=0, box_center=(0.0, 0.0, 0.0),
        )


def _workflow(tmp_path, interactions_block: str, *, keep_raw: bool = False) -> str:
    receptor = tmp_path / "receptor.pdb"
    receptor.write_text("ATOM\n", encoding="utf-8")
    ligands = tmp_path / "ligands.smi"
    ligands.write_text("CCO ethanol\n", encoding="utf-8")
    document = f"""
meta:
  schema_version: 2
receptor: {receptor}
ligands: {ligands}
docking:
  engine: vina
  box:
    center: [0.0, 0.0, 0.0]
    size: [20.0, 20.0, 20.0]
{interactions_block}
output:
  interactions_csv: {tmp_path / "interactions.csv"}
{"  keep_raw_docking_output: true" if keep_raw else ""}
"""
    path = tmp_path / "workflow.yaml"
    path.write_text(document, encoding="utf-8")
    return str(path)


def test_yaml_default_is_one_pose(tmp_path):
    config = load_workflow_config(_workflow(tmp_path, ""))
    assert config.run_config.poses_per_compound == 1


def test_yaml_poses_per_compound_reaches_run_config(tmp_path):
    config = load_workflow_config(
        _workflow(tmp_path, "interactions:\n  poses_per_compound: 5\n")
    )
    assert config.run_config.poses_per_compound == 5
    assert config.effective_configuration["poses_per_compound"] == 5


def test_yaml_rejects_non_positive_poses_per_compound(tmp_path):
    with pytest.raises(WorkflowConfigError, match="poses_per_compound"):
        load_workflow_config(
            _workflow(tmp_path, "interactions:\n  poses_per_compound: 0\n")
        )


def test_yaml_rejects_more_poses_while_detection_is_disabled(tmp_path):
    """Analyzing N poses with interaction detection off is a contradiction, not a no-op."""

    with pytest.raises(WorkflowConfigError, match="interactions.enabled is false"):
        load_workflow_config(
            _workflow(
                tmp_path,
                "interactions:\n  enabled: false\n  poses_per_compound: 5\n",
            )
        )


def test_disabled_detection_still_accepts_the_explicit_default(tmp_path):
    """`poses_per_compound: 1` asks for nothing extra, so it is not a contradiction."""

    config = load_workflow_config(
        _workflow(
            tmp_path,
            # DD-141: `interactions.enabled: false` really is dock-only
            # now, so it needs somewhere to write the raw poses.
            "interactions:\n  enabled: false\n  poses_per_compound: 1\n",
            keep_raw=True,
        )
    )
    assert config.interactions_enabled is False
    assert config.run_config.poses_per_compound == 1


# ---------- the resume guard ----------


def test_poses_per_compound_change_refuses_resume(tmp_path):
    """
    DD-134's conscious resume decision: no field is added to
    CompoundRankingRow (so pre-DD-134 checkpoints stay resumable), and the
    heterogeneous-interactions.csv hazard is caught by DD-058E decision
    9's scientific-config fingerprint instead.
    """

    from dock2md.exceptions import WriterError
    from dock2md.resume import RunProvenance

    def _config(poses):
        return RunConfig(
            receptor="r.pdb", ligands="l.sdf", csv_output="out.csv",
            score_threshold=-7.0, poses_per_compound=poses, box_center=(0.0, 0.0, 0.0),
        )

    provenance = RunProvenance.capture(_config(1), "1.0.0")
    assert provenance.effective_config["poses_per_compound"] == 1

    # Same value resumes.
    provenance.check_compatible(_config(1), "1.0.0")

    # A changed value refuses, rather than mixing one-pose and five-pose
    # compounds into a single interactions.csv.
    with pytest.raises(WriterError, match="poses_per_compound"):
        provenance.check_compatible(_config(5), "1.0.0")


def test_pre_dd134_provenance_refuses_rather_than_resuming_blind():
    """
    The other half of the resume story, and the one the DD originally
    got wrong: `_RANKING_STATE_FIELDNAMES` is unchanged, but the
    run-provenance fingerprint gained a key, so a checkpoint written
    before DD-134 refuses with a named mismatched field instead of
    resuming. Refusing is the safe direction and is how every new
    scientific-config key behaves; what matters is that it is stated.
    """

    from dock2md.exceptions import WriterError
    from dock2md.resume import RunProvenance

    config = RunConfig(
        receptor="r.pdb", ligands="l.sdf", csv_output="out.csv", score_threshold=-7.0, box_center=(0.0, 0.0, 0.0),
    )
    stale = RunProvenance.capture(config, "1.0.0")
    del stale.effective_config["poses_per_compound"]

    with pytest.raises(WriterError, match="poses_per_compound"):
        stale.check_compatible(config, "1.0.0")


def test_ranking_state_fieldnames_unchanged_by_dd134():
    """
    The invariant as an assertion: multi-pose analysis adds pose-level
    output only, so the compound-level checkpoint schema must not move.
    A change here breaks every in-flight run on upgrade and should be a
    deliberate DD, never a side effect.
    """

    from dock2md.resume import _RANKING_STATE_FIELDNAMES

    assert _RANKING_STATE_FIELDNAMES == frozenset({
        "candidate_index", "compound_id", "representative_pose",
        "representative_pose_primary_metric", "docking_engine", "docking_score",
        "heavy_atom_count", "raw_scores", "query_fingerprint",
        "interaction_eligibility_pass", "interaction_eligibility_failure_reason",
        "gnina_execution_primary",
    })
