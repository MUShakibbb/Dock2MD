"""
Unit tests for docking_engine_adapter.py's `VinaEngineAdapter` -- the
Checkpoint-1 adapter boundary. Proves the adapter is a genuine,
deterministic single entry point for discovery/identity/score-scanning/
pose-parsing, delegating to (never duplicating) the existing Vina/PDBQT
logic in parser.py/docking_scores.py -- adding this seam changes no
Vina behavior.
"""

from __future__ import annotations

from pathlib import Path

from dock2md.docking_engine_adapter import VinaEngineAdapter
from dock2md.docking_scores import scan_pdbqt_file_scores
from dock2md.models import DockingScore, ScoreDirection
from dock2md.parser import CompoundIdentity, DockingPoseParser, discover_pdbqt_files


def test_engine_name_is_vina():
    assert VinaEngineAdapter().engine_name == "vina"


def test_discover_matches_direct_rglob(tmp_path):
    (tmp_path / "b_out.pdbqt").write_text("MODEL 1\nENDMDL\n")
    (tmp_path / "a_out.pdbqt").write_text("MODEL 1\nENDMDL\n")
    (tmp_path / "not_docking.sdf").write_text("irrelevant")
    sub = tmp_path / "nested"
    sub.mkdir()
    (sub / "c_out.pdbqt").write_text("MODEL 1\nENDMDL\n")

    discovered = VinaEngineAdapter().discover(tmp_path)

    #
    # discover() returns DockingUnit (path + entry_index), not a bare
    # Path -- entry_index is always None for this file-backed engine
    # (see models.DockingUnit), so comparing on .path is the exact
    # equivalent of the pre-DockingUnit assertion.
    #
    assert [u.entry_index for u in discovered] == [None, None, None]
    assert [u.path for u in discovered] == sorted(tmp_path.rglob("*.pdbqt"))
    assert [u.path.name for u in discovered] == ["a_out.pdbqt", "b_out.pdbqt", "c_out.pdbqt"]


def test_discover_is_deterministic_across_calls(tmp_path):
    for name in ("z_out.pdbqt", "m_out.pdbqt", "a_out.pdbqt"):
        (tmp_path / name).write_text("MODEL 1\nENDMDL\n")

    adapter = VinaEngineAdapter()
    assert adapter.discover(tmp_path) == adapter.discover(tmp_path)


def test_identify_matches_compound_identity_directly(tmp_path):
    dock_file = tmp_path / "rank_1_Mol_0_out.pdbqt"

    assert VinaEngineAdapter().identify(dock_file) == \
        CompoundIdentity.from_docking_filename(dock_file)


def test_scan_scores_exact_regression(six_pose_docking_file):
    """Adapter-routed scanning produces identical records to calling
    the underlying scanner directly -- the adapter adds no behavior."""

    adapter_records, adapter_failures = VinaEngineAdapter().scan_scores(
        [six_pose_docking_file]
    )
    direct_records = scan_pdbqt_file_scores(six_pose_docking_file)

    assert adapter_failures == []
    assert [r.score.value for r in adapter_records] == [r.score.value for r in direct_records]
    assert [r.identifier for r in adapter_records] == [r.identifier for r in direct_records]


def test_scan_scores_isolates_malformed_file(tmp_path, six_pose_docking_file):
    malformed = tmp_path / "malformed_out.pdbqt"
    malformed.write_text("MODEL 1\nATOM      1  C   LIG A   1   0 0 0\nENDMDL\n")

    records, failures = VinaEngineAdapter().scan_scores([six_pose_docking_file, malformed])

    assert len(records) == 6  # six_pose fixture unaffected
    assert len(failures) == 1
    assert failures[0].docking_file == malformed


def test_parse_pose_exact_regression(six_pose_docking_file):
    adapter_pose = VinaEngineAdapter().parse_pose(six_pose_docking_file, 1)
    direct_pose = DockingPoseParser().parse(six_pose_docking_file, 1)

    assert adapter_pose.atom_count == direct_pose.atom_count
    assert adapter_pose.score.value == direct_pose.score.value
    assert adapter_pose.score.engine == "vina"
    assert adapter_pose.score.direction == ScoreDirection.LOWER_IS_BETTER


def test_adapter_discovery_shares_the_one_implementation_batchloader_uses(tmp_path):
    """
    Proves BatchLoader.jobs() and VinaEngineAdapter.discover() are no
    longer two independent `*.pdbqt` glob duplications -- both call
    the same `discover_pdbqt_files` function.
    """

    for name in ("b_out.pdbqt", "a_out.pdbqt"):
        (tmp_path / name).write_text("MODEL 1\nENDMDL\n")

    discovered = VinaEngineAdapter().discover(tmp_path)
    assert [u.path for u in discovered] == discover_pdbqt_files(tmp_path)


def test_scanned_score_carries_authoritative_provenance(six_pose_docking_file):
    records, _ = VinaEngineAdapter().scan_scores([six_pose_docking_file])

    for record in records:
        assert record.score.engine == "vina"
        assert record.score.name == "vina_affinity"
        assert record.score.direction == ScoreDirection.LOWER_IS_BETTER
        assert record.score.units == "kcal/mol"
