"""
Unit tests for autodock4_parser.py / AutoDock4EngineAdapter -- real-
fixture regression (real self-run AutoDock4 4.2.6 output, 20
independent GA runs against the established real CID 3152 receptor,
see conftest.py's autodock4_cid3152_docking fixture for full
provenance) plus synthetic mechanism tests for edge cases the real
fixture doesn't exercise (missing clustering section, malformed score
lines).
"""

from __future__ import annotations

import pytest

from dock2md.docking_engine_adapter import AutoDock4EngineAdapter
from dock2md.exceptions import FileParsingError
from dock2md.autodock4_parser import (
    discover_autodock4_files,
    identify_autodock4_file,
    parse_autodock4_pose,
    scan_autodock4_scores,
)
from dock2md.models import ScoreDirection


# ==========================================================
# Real-fixture regression: discovery / identity
# ==========================================================


def test_discover_finds_real_dlg_files(tmp_path, autodock4_cid3152_docking):
    import shutil
    shutil.copy(autodock4_cid3152_docking, tmp_path / "a.dlg")
    shutil.copy(autodock4_cid3152_docking, tmp_path / "b.dlg")
    (tmp_path / "not_dlg.txt").write_text("irrelevant")

    found = discover_autodock4_files(tmp_path)
    assert [f.name for f in found] == ["a.dlg", "b.dlg"]


def test_identify_is_filename_based(autodock4_cid3152_docking):
    # CID-prefix detection wins first (established, project-wide
    # convention -- see CompoundIdentity.from_docking_filename):
    # "cid3152_ligand.dlg" -> "3152", not the full stem.
    assert identify_autodock4_file(autodock4_cid3152_docking) == "3152"


# ==========================================================
# Real-fixture regression: score extraction / explicit ranking
# ==========================================================


def test_scan_scores_real_values_and_count(autodock4_cid3152_docking):
    records, failures = scan_autodock4_scores([autodock4_cid3152_docking])
    assert failures == []
    assert len(records) == 20  # 20 real independent GA runs, never collapsed to 3 clusters

    by_pose = {r.pose: r for r in records}
    assert by_pose[1].score.value == pytest.approx(-11.71)
    assert by_pose[20].score.value == pytest.approx(-10.60)  # worst of the 20 real runs


def test_raw_run_order_is_not_rank_order(autodock4_cid3152_docking):
    """Confirmed empirically on the real fixture: Run 1=-11.67,
    Run 2=-11.38, Run 3=-11.35, Run 4=-11.69 -- non-monotonic."""

    from dock2md.autodock4_parser import _parse_docked_section

    runs = _parse_docked_section(autodock4_cid3152_docking)
    by_run_number = {r.run_number: r.free_energy for r in runs}

    assert by_run_number[1] == pytest.approx(-11.67)
    assert by_run_number[2] == pytest.approx(-11.38)
    assert by_run_number[3] == pytest.approx(-11.35)
    assert by_run_number[4] == pytest.approx(-11.69)

    raw_order = [r.free_energy for r in runs]
    assert raw_order != sorted(raw_order)


def test_explicit_ranking_ties_broken_by_ascending_run_number(autodock4_cid3152_docking):
    """Real tie: runs 10 and 11 both score -11.71 kcal/mol -- the
    documented, deterministic tie-break (ascending run number) puts
    run 10 at pose 1, run 11 at pose 2."""

    from dock2md.autodock4_parser import _rank_file

    ranked = _rank_file(autodock4_cid3152_docking)
    pose1_run = next(run.run_number for rank, run in ranked if rank == 1)
    pose2_run = next(run.run_number for rank, run in ranked if rank == 2)

    assert pose1_run == 10
    assert pose2_run == 11


def test_score_direction_and_units(autodock4_cid3152_docking):
    records, _ = scan_autodock4_scores([autodock4_cid3152_docking])
    for record in records:
        assert record.score.engine == "autodock4"
        assert record.score.name == "free_energy_of_binding"
        assert record.score.direction == ScoreDirection.LOWER_IS_BETTER
        assert record.score.units == "kcal/mol"


# ==========================================================
# Real-fixture regression: raw_scores (secondary energies, Ki, cluster metadata)
# ==========================================================


def test_raw_scores_secondary_energy_terms(autodock4_cid3152_docking):
    records, _ = scan_autodock4_scores([autodock4_cid3152_docking])
    by_pose = {r.pose: r for r in records}
    pose1 = by_pose[1]

    assert pose1.raw_scores is not None
    for key in (
        "intermolecular_energy_kcal_mol", "vdw_hbond_desolv_energy_kcal_mol",
        "electrostatic_energy_kcal_mol", "internal_energy_kcal_mol",
        "torsional_energy_kcal_mol", "unbound_energy_kcal_mol",
    ):
        assert key in pose1.raw_scores


def test_raw_scores_ki_normalized_to_molar(autodock4_cid3152_docking):
    """Real Ki for run 10 (pose 1) is printed as '2.62 nM' -- normalized
    to Molar (2.62e-9) so raw_scores is never unit-ambiguous."""

    records, _ = scan_autodock4_scores([autodock4_cid3152_docking])
    pose1 = next(r for r in records if r.pose == 1)
    assert pose1.raw_scores["ki_molar"] == pytest.approx(2.62e-9, rel=1e-3)


def test_raw_scores_cluster_metadata_present(autodock4_cid3152_docking):
    """Real clustering: 3 clusters from 20 runs (18/1/1 members),
    rmstol 2.0. Pose 1 (run 10) is cluster rank 1, sub-rank 2, cluster
    size 18 (the real dominant cluster)."""

    records, _ = scan_autodock4_scores([autodock4_cid3152_docking])
    pose1 = next(r for r in records if r.pose == 1)

    assert pose1.raw_scores["cluster_rank"] == 1.0
    assert pose1.raw_scores["cluster_sub_rank"] == 2.0
    assert pose1.raw_scores["cluster_size"] == 18.0
    assert "cluster_rmsd" in pose1.raw_scores
    assert "reference_rmsd" in pose1.raw_scores


def test_cluster_sizes_match_real_histogram(autodock4_cid3152_docking):
    """Real CLUSTERING HISTOGRAM: cluster 1 has 18 members, clusters 2
    and 3 have 1 member each."""

    records, _ = scan_autodock4_scores([autodock4_cid3152_docking])
    sizes_by_rank: dict[int, set[float]] = {}
    for r in records:
        rank = int(r.raw_scores["cluster_rank"])
        sizes_by_rank.setdefault(rank, set()).add(r.raw_scores["cluster_size"])

    assert sizes_by_rank[1] == {18.0}
    assert sizes_by_rank[2] == {1.0}
    assert sizes_by_rank[3] == {1.0}


# ==========================================================
# Real-fixture regression: pose parsing / coordinate exactness
# ==========================================================


def test_parse_pose_real_coordinates_and_atom_count(autodock4_cid3152_docking):
    pose = parse_autodock4_pose(autodock4_cid3152_docking, 1)
    assert pose.atom_count == 28  # real ligand: 28 real heavy+polar atoms
    assert pose.score.value == pytest.approx(-11.71)
    assert pose.chemistry is None  # no native chemistry -- reference ligand always required

    first_atom = pose.atoms[0]
    assert first_atom.element == "O"


def test_parse_pose_never_reads_cluster_representative_section(autodock4_cid3152_docking):
    """
    The real fixture's 'LOWEST ENERGY DOCKED CONFORMATION from EACH
    CLUSTER' section overwrites the atom-type column with an RMSD
    value -- if that section were ever parsed as atoms, element
    assignment would be silently corrupted (e.g. an element like '0.92'
    instead of a real symbol). Confirm every real parsed pose has only
    real, valid element symbols.
    """

    for pose_number in range(1, 21):
        pose = parse_autodock4_pose(autodock4_cid3152_docking, pose_number)
        for atom in pose.atoms:
            assert atom.element.isalpha(), (
                f"pose {pose_number} atom {atom.index} has non-alphabetic "
                f"element {atom.element!r} -- possible cluster-section contamination"
            )


def test_parse_pose_out_of_range_raises(autodock4_cid3152_docking):
    with pytest.raises(FileParsingError, match="Pose 21 not found"):
        parse_autodock4_pose(autodock4_cid3152_docking, 21)


def test_parse_pose_matches_real_tie_break(autodock4_cid3152_docking):
    """Pose 1 (run 10) and pose 2 (run 11) share an identical real
    score but are confirmed to be genuinely different real poses
    (different docked coordinates)."""

    pose1 = parse_autodock4_pose(autodock4_cid3152_docking, 1)
    pose2 = parse_autodock4_pose(autodock4_cid3152_docking, 2)

    assert pose1.score.value == pose2.score.value == pytest.approx(-11.71)
    coords1 = [(a.x, a.y, a.z) for a in pose1.atoms]
    coords2 = [(a.x, a.y, a.z) for a in pose2.atoms]
    assert coords1 != coords2


# ==========================================================
# AutoDock4EngineAdapter -- Protocol wiring
# ==========================================================


def test_adapter_declares_correct_flags():
    adapter = AutoDock4EngineAdapter()
    assert adapter.engine_name == "autodock4"
    assert adapter.provides_native_chemistry is False
    assert adapter.container_backed is False


def test_adapter_discover_identify_scan_parse_round_trip(autodock4_cid3152_docking):
    adapter = AutoDock4EngineAdapter()
    unit = adapter.discover(autodock4_cid3152_docking.parent)
    # discover() on the parent dir should find the real fixture (and
    # possibly sibling fixtures) -- filter to just ours.
    target = next(u for u in unit if u.path == autodock4_cid3152_docking)

    assert adapter.identify(target) == "3152"

    records, failures = adapter.scan_scores([target])
    assert failures == []
    assert len(records) == 20

    pose = adapter.parse_pose(target, 1)
    assert pose.atom_count == 28


# ==========================================================
# Synthetic mechanism tests -- edge cases the real fixture can't exercise
# ==========================================================


def test_missing_clustering_section_does_not_break_score_scan(tmp_path):
    """A DLG with no 'analysis'/clustering section at all (a real,
    valid DPF configuration choice) must still yield scores -- cluster
    metadata is optional, never required for basic operation."""

    text = (
        "DOCKED: MODEL        1\n"
        "DOCKED: USER    Run = 1\n"
        "DOCKED: USER    Estimated Free Energy of Binding    =  -9.50 kcal/mol  [=(1)+(2)+(3)-(4)]\n"
        "DOCKED: USER    Estimated Inhibition Constant, Ki   =   100.00 nM (nanomolar)\n"
        "DOCKED: ROOT\n"
        "DOCKED: ATOM      1  C1          0     -14.500 -43.900  26.500  0.00  0.00     0.000 C\n"
        "DOCKED: ENDROOT\n"
        "DOCKED: TORSDOF 0\n"
        "DOCKED: TER\n"
        "DOCKED: ENDMDL\n"
    )
    path = tmp_path / "no_cluster.dlg"
    path.write_text(text)

    records, failures = scan_autodock4_scores([path])
    assert failures == []
    assert len(records) == 1
    assert records[0].score.value == pytest.approx(-9.50)
    assert "cluster_rank" not in (records[0].raw_scores or {})


def test_run_with_no_score_line_is_a_scan_failure(tmp_path):
    text = (
        "DOCKED: MODEL        1\n"
        "DOCKED: USER    Run = 1\n"
        "DOCKED: ROOT\n"
        "DOCKED: ATOM      1  C1          0     -14.500 -43.900  26.500  0.00  0.00     0.000 C\n"
        "DOCKED: ENDROOT\n"
        "DOCKED: TORSDOF 0\n"
        "DOCKED: TER\n"
        "DOCKED: ENDMDL\n"
    )
    path = tmp_path / "no_score.dlg"
    path.write_text(text)

    records, failures = scan_autodock4_scores([path])
    assert records == []
    assert len(failures) == 1


def test_no_docked_blocks_at_all_is_a_scan_failure(tmp_path):
    path = tmp_path / "empty.dlg"
    path.write_text("some log text with no DOCKED: lines at all\n")

    records, failures = scan_autodock4_scores([path])
    assert records == []
    assert len(failures) == 1


def test_ki_unit_normalization_across_scales(tmp_path):
    """AutoDock4 auto-scales Ki's printed unit (pM/nM/uM/mM) -- confirm
    each is normalized to a consistent Molar value."""

    from dock2md.autodock4_parser import _accumulate_user_score_line

    cases = [
        ("USER    Estimated Inhibition Constant, Ki   =   500.00 pM (picomolar)", 500e-12),
        ("USER    Estimated Inhibition Constant, Ki   =     2.80 nM (nanomolar)", 2.8e-9),
        ("USER    Estimated Inhibition Constant, Ki   =     3.50 uM (micromolar)", 3.5e-6),
        ("USER    Estimated Inhibition Constant, Ki   =     1.20 mM (millimolar)", 1.2e-3),
    ]
    for line, expected_molar in cases:
        scores: dict[str, float] = {}
        _accumulate_user_score_line(line, scores)
        assert scores["ki_molar"] == pytest.approx(expected_molar, rel=1e-6)
