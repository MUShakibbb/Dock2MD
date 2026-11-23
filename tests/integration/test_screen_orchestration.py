"""
Integration tests for ScreenEngine orchestration: score-selection
pass-through into the interactions stage (both --score-cutoff/--top-n
and --scores-input), the fixed six-file (or seven, with
--scores-output) output layout, screen-level output preflight over
docking_scores.csv, and mixed success/failure batch behavior -- all
driven through ScreenEngine (not InteractionsEngine directly).

Does not duplicate tests/unit/test_score_selection.py (pure selection-
policy math) or tests/integration/test_score_selection_expensive_skip.py
(the same pass-through proof, but through InteractionsEngine directly,
using the CID 3152 fixture rather than the six-pose fixture) --
this file specifically exercises ScreenEngine/ScreenConfig's own
pass-through wiring.
"""

from __future__ import annotations

import csv
import shutil

import pytest

from dock2md import interactions_engine as ie
from dock2md import screen_engine as se
from dock2md.docking_scores import read_score_csv
from dock2md.exceptions import WriterError
from dock2md.score_selection import SCORE_AUDIT_FIELDNAMES
from dock2md.utils import ScreenConfig


# ==========================================================
# 1. Score-selection pass-through through ScreenEngine
# ==========================================================


def test_screen_score_cutoff_pose_mode_reaches_only_poses_1_2_3(
    six_pose_docking_file, cid3152_ligand, tmp_path, monkeypatch,
):
    #
    # Real six-pose fixture (-11.1/-10.9/-10.6/-10.2/-10.0/-8.7); an
    # unrelated but chemically real, parseable ligand is supplied
    # explicitly (single-file mode applies one explicit ligand to
    # every pose) purely so ligand resolution succeeds for the
    # selected poses and BuildEngine.reconstruct is actually reached --
    # the fake reconstruct below never runs real chemistry, so the
    # ligand/docking pose being unrelated compounds doesn't matter;
    # only whether reconstruct() was CALLED, and for which poses, is
    # under test here.
    #
    reconstructed_poses: list[int] = []
    pubchem_calls: list[object] = []

    def fake_reconstruct(self, pose_number):
        reconstructed_poses.append(pose_number)
        raise RuntimeError("stub reconstruction -- not exercising real chemistry here")

    def fake_pubchem(*args, **kwargs):
        pubchem_calls.append(args)
        raise AssertionError("PubChem must never be called when an explicit ligand is supplied")

    monkeypatch.setattr(ie.BuildEngine, "reconstruct", fake_reconstruct)
    monkeypatch.setattr(ie, "resolve_pubchem_sdf", fake_pubchem)

    config = ScreenConfig(
        receptor=tmp_path / "unused_receptor.pdbqt",  # never opened: reconstruct is stubbed
        docking=six_pose_docking_file,
        output_directory=tmp_path / "out",
        reference_id="1771653",
        reference_pose=1,
        ligand=cid3152_ligand,
        poses="all",
        score_cutoff=-10.5,
        selection_unit="pose",
    )

    try:
        se.ScreenEngine(config).run()
    except se.ScreenError:
        #
        # Expected: every selected pose's reconstruction is stubbed to
        # fail, so the reference (pose 1) never gets a fingerprint and
        # the fingerprint stage can't find it -- irrelevant to this
        # test, which only verifies WHICH poses reached reconstruct().
        #
        pass

    assert sorted(reconstructed_poses) == [1, 2, 3]
    assert pubchem_calls == []


# ==========================================================
# 2. Seven-output layout (six until DD-361 added the coordinates file)
# ==========================================================


def test_screen_produces_exactly_seven_default_outputs(
    cid3152_receptor, cid3152_docking, cid3152_ligand, tmp_path,
):
    output_dir = tmp_path / "screen_out"
    config = ScreenConfig(
        receptor=cid3152_receptor,
        docking=cid3152_docking,
        output_directory=output_dir,
        reference_id="3152",
        reference_pose=1,
        ligand=cid3152_ligand,
        poses="1",
    )

    se.ScreenEngine(config).run()

    produced = {p.name for p in output_dir.iterdir()}
    assert produced == {
        "interactions.csv",
        "interactions.summary.csv",
        "interactions.coordinates.csv",
        "fingerprints.csv",
        "comparison.csv",
        "screening.csv",
        "retention_detail.csv",
    }
    assert "matrix.csv" not in produced
    assert "pairwise.csv" not in produced


# ==========================================================
# 3. Mixed success/failure through ScreenEngine
# ==========================================================


def _write_synthetic_unmatched_docking_file(path) -> None:
    """Reused from tests/integration/test_failure_isolation.py's setup:
    a syntactically valid but minimal docking PDBQT for an identifier
    with no matching reference ligand anywhere."""
    path.write_text(
        "MODEL 1\n"
        "REMARK VINA RESULT:     -9.0      0.000      0.000\n"
        "HETATM    1  C1          0     -14.378 -43.791  23.659  1.00  0.00     0.000 C \n"
        "ENDMDL\n"
    )


def test_screen_mixed_success_failure_reaches_fingerprint_and_screening(
    cid3152_receptor, cid3152_docking, cid3152_ligand, tmp_path,
):
    docking_dir = tmp_path / "docking"
    ligand_dir = tmp_path / "ligands"
    docking_dir.mkdir()
    ligand_dir.mkdir()

    shutil.copy2(cid3152_docking, docking_dir / cid3152_docking.name)
    shutil.copy2(cid3152_ligand, ligand_dir / cid3152_ligand.name)
    _write_synthetic_unmatched_docking_file(docking_dir / "999999999_unmatched_out.pdbqt")

    output_dir = tmp_path / "screen_out"
    config = ScreenConfig(
        receptor=cid3152_receptor,
        docking=docking_dir,
        output_directory=output_dir,
        reference_id="3152",
        reference_pose=1,
        ligand_dir=ligand_dir,
        poses="1",
    )

    result = se.ScreenEngine(config).run()

    assert result.discovered_jobs == 2
    assert result.successful_jobs == 1
    assert result.failed_jobs == 1

    fingerprints_csv = output_dir / "fingerprints.csv"
    screening_csv = output_dir / "screening.csv"

    assert fingerprints_csv.exists()
    assert screening_csv.exists()

    fingerprint_identifiers = {
        line.split(",")[0] for line in fingerprints_csv.read_text().splitlines()[1:]
    }
    assert fingerprint_identifiers == {"3152"}

    screening_identifiers = {
        line.split(",")[0] for line in screening_csv.read_text().splitlines()[1:]
    }
    assert screening_identifiers == {"3152"}


# ==========================================================
# 4. --scores-input pass-through through ScreenEngine
# ==========================================================


def test_screen_scores_input_manifest_is_the_active_score_source(
    six_pose_docking_file, cid3152_ligand, tmp_path, monkeypatch,
):
    #
    # Manifest scores are the exact INVERSE ranking of the six-pose
    # fixture's real embedded PDBQT scores (-11.1/-10.9/-10.6/-10.2/
    # -10.0/-8.7 for poses 1-6): poses 1-3 are given WORSE manifest
    # scores, poses 4-6 BETTER. A cutoff of -14.0 is chosen so that:
    #   * using the manifest (correct):  poses 4,5,6 selected (all
    #     manifest scores <= -14.0), poses 1-3 rejected.
    #   * using the embedded PDBQT scores (bug -- manifest ignored):
    #     NONE of -11.1/-10.9/-10.6/-10.2/-10.0/-8.7 is <= -14.0, so
    #     ZERO poses would be selected.
    # These two possible outcomes share no poses in common, so
    # whichever poses actually reach reconstruct() unambiguously
    # proves which score source was active.
    #
    manifest_path = tmp_path / "manifest.csv"
    manifest_path.write_text(
        "identifier,docking_file,pose,score_value\n"
        f"1771653,{six_pose_docking_file.name},1,-5.0\n"
        f"1771653,{six_pose_docking_file.name},2,-5.1\n"
        f"1771653,{six_pose_docking_file.name},3,-5.2\n"
        f"1771653,{six_pose_docking_file.name},4,-15.0\n"
        f"1771653,{six_pose_docking_file.name},5,-15.1\n"
        f"1771653,{six_pose_docking_file.name},6,-15.2\n"
    )

    reconstructed_poses: list[int] = []

    def fake_reconstruct(self, pose_number):
        reconstructed_poses.append(pose_number)
        raise RuntimeError("stub reconstruction -- not exercising real chemistry here")

    monkeypatch.setattr(ie.BuildEngine, "reconstruct", fake_reconstruct)

    config = ScreenConfig(
        receptor=tmp_path / "unused_receptor.pdbqt",
        docking=six_pose_docking_file,
        output_directory=tmp_path / "out",
        reference_id="1771653",
        reference_pose=1,
        ligand=cid3152_ligand,
        poses="all",
        scores_input=manifest_path,
        score_cutoff=-14.0,
        selection_unit="pose",
    )

    try:
        se.ScreenEngine(config).run()
    except se.ScreenError:
        pass  # expected -- reconstruction is stubbed to fail for every pose

    assert sorted(reconstructed_poses) == [4, 5, 6], (
        "Expected poses 4,5,6 (manifest-selected) to reach reconstruction; "
        f"got {sorted(reconstructed_poses)}. If this is [] or [1,2,3], the "
        "embedded PDBQT scores were used instead of the --scores-input "
        "manifest -- a genuine production bug, not a test bug."
    )


# ==========================================================
# 5. --scores-output through ScreenEngine
# ==========================================================


def test_screen_scores_output_written_at_expected_path_with_exact_scores(
    six_pose_docking_file, cid3152_ligand, tmp_path, monkeypatch,
):
    monkeypatch.setattr(
        ie.BuildEngine, "reconstruct",
        lambda self, pose_number: (_ for _ in ()).throw(
            RuntimeError("stub reconstruction -- not exercising real chemistry here")
        ),
    )

    output_dir = tmp_path / "out"
    config = ScreenConfig(
        receptor=tmp_path / "unused_receptor.pdbqt",
        docking=six_pose_docking_file,
        output_directory=output_dir,
        reference_id="1771653",
        reference_pose=1,
        ligand=cid3152_ligand,
        poses="all",
        scores_output=True,
    )

    try:
        se.ScreenEngine(config).run()
    except se.ScreenError:
        pass  # expected -- reconstruction is stubbed, reference pose never succeeds

    audit_csv = output_dir / "docking_scores.csv"
    assert audit_csv.exists()

    with audit_csv.open(newline="", encoding="utf-8") as handle:
        header = next(csv.reader(handle))
    assert tuple(header) == SCORE_AUDIT_FIELDNAMES

    # Read back through the production --scores-input reader -- the
    # same contract that makes a --scores-output CSV reusable as a
    # --scores-input manifest.
    records = read_score_csv(audit_csv)
    assert len(records) == 6

    scores_by_pose = {r.pose: r.score.value for r in records}
    assert scores_by_pose == {
        1: -11.1, 2: -10.9, 3: -10.6, 4: -10.2, 5: -10.0, 6: -8.7,
    }


def test_screen_scores_output_not_written_when_not_requested(
    six_pose_docking_file, cid3152_ligand, tmp_path, monkeypatch,
):
    monkeypatch.setattr(
        ie.BuildEngine, "reconstruct",
        lambda self, pose_number: (_ for _ in ()).throw(
            RuntimeError("stub reconstruction -- not exercising real chemistry here")
        ),
    )

    output_dir = tmp_path / "out"
    config = ScreenConfig(
        receptor=tmp_path / "unused_receptor.pdbqt",
        docking=six_pose_docking_file,
        output_directory=output_dir,
        reference_id="1771653",
        reference_pose=1,
        ligand=cid3152_ligand,
        poses="1",
        # scores_output left at its default (False)
    )

    try:
        se.ScreenEngine(config).run()
    except se.ScreenError:
        pass  # expected -- reconstruction is stubbed

    assert not (output_dir / "docking_scores.csv").exists()


# ==========================================================
# 6. Screen output/preflight interaction with docking_scores.csv
# ==========================================================


def test_preexisting_docking_scores_csv_blocks_before_any_processing(
    six_pose_docking_file, cid3152_ligand, tmp_path, monkeypatch,
):
    reconstruct_calls: list[int] = []
    monkeypatch.setattr(
        ie.BuildEngine, "reconstruct",
        lambda self, pose_number: reconstruct_calls.append(pose_number),
    )

    output_dir = tmp_path / "out"
    output_dir.mkdir()
    preexisting = output_dir / "docking_scores.csv"
    preexisting.write_text("PRE-EXISTING FAKE CONTENT")

    config = ScreenConfig(
        receptor=tmp_path / "unused_receptor.pdbqt",
        docking=six_pose_docking_file,
        output_directory=output_dir,
        reference_id="1771653",
        reference_pose=1,
        ligand=cid3152_ligand,
        poses="1",
        scores_output=True,
        overwrite=False,
    )

    with pytest.raises(WriterError, match="already exist"):
        se.ScreenEngine(config).run()

    assert preexisting.read_text() == "PRE-EXISTING FAKE CONTENT"
    assert reconstruct_calls == []
    assert not (output_dir / "interactions.csv").exists()


def test_overwrite_true_replaces_preexisting_docking_scores_csv(
    six_pose_docking_file, cid3152_ligand, tmp_path, monkeypatch,
):
    monkeypatch.setattr(
        ie.BuildEngine, "reconstruct",
        lambda self, pose_number: (_ for _ in ()).throw(
            RuntimeError("stub reconstruction -- not exercising real chemistry here")
        ),
    )

    output_dir = tmp_path / "out"
    output_dir.mkdir()
    preexisting = output_dir / "docking_scores.csv"
    preexisting.write_text("PRE-EXISTING FAKE CONTENT")

    config = ScreenConfig(
        receptor=tmp_path / "unused_receptor.pdbqt",
        docking=six_pose_docking_file,
        output_directory=output_dir,
        reference_id="1771653",
        reference_pose=1,
        ligand=cid3152_ligand,
        poses="1",
        scores_output=True,
        overwrite=True,
    )

    try:
        se.ScreenEngine(config).run()
    except se.ScreenError:
        pass  # expected -- reconstruction is stubbed

    replaced_content = preexisting.read_text()
    assert replaced_content != "PRE-EXISTING FAKE CONTENT"
    assert replaced_content.splitlines()[0] == ",".join(SCORE_AUDIT_FIELDNAMES)


# ==========================================================
# 6. Chemistry-provenance end-to-end (real reconstruction/PLIP)
# ==========================================================


def test_screen_explicit_ligand_provenance_survives_every_output(
    cid3152_receptor, cid3152_docking, cid3152_ligand, tmp_path,
):
    #
    # A real, successful screen run (not stubbed) -- chemistry_basis/
    # ligand_source must appear correctly in every applicable output.
    #
    output_dir = tmp_path / "screen_out"
    config = ScreenConfig(
        receptor=cid3152_receptor,
        docking=cid3152_docking,
        output_directory=output_dir,
        reference_id="3152",
        reference_pose=1,
        ligand=cid3152_ligand,
        poses="1",
    )

    se.ScreenEngine(config).run()

    def rows(name):
        with (output_dir / name).open() as handle:
            return list(csv.DictReader(handle))

    for name in ("interactions.csv", "interactions.summary.csv"):
        for row in rows(name):
            assert row["chemistry_basis"] == "reference_chemistry"
            assert row["ligand_source"] == "explicit_ligand"

    for row in rows("fingerprints.csv"):
        assert row["chemistry_basis"] == "reference_chemistry"
        assert row["ligand_source"] == "explicit_ligand"

    for name in ("comparison.csv", "screening.csv", "retention_detail.csv"):
        for row in rows(name):
            assert row["chemistry_basis"] == "reference_chemistry"
            assert row["ligand_source"] == "explicit_ligand"
            assert row["reference_chemistry_basis"] == "reference_chemistry"
            assert row["reference_ligand_source"] == "explicit_ligand"


def test_screen_pubchem_resolved_provenance_survives_every_output(
    cid3152_receptor, cid3152_docking, cid3152_ligand, tmp_path, monkeypatch,
):
    #
    # No live PubChem access: resolve_pubchem_sdf is mocked to return
    # the real, committed CID 3152 reference ligand's own SDF text, so
    # reconstruction/PLIP still run for real -- only the network
    # retrieval step itself is faked.
    #
    real_sdf_text = cid3152_ligand.read_text()

    def fake_resolve_pubchem_sdf(cid, client, cache):
        return real_sdf_text

    monkeypatch.setattr(ie, "resolve_pubchem_sdf", fake_resolve_pubchem_sdf)

    output_dir = tmp_path / "screen_out"
    config = ScreenConfig(
        receptor=cid3152_receptor,
        docking=cid3152_docking,
        output_directory=output_dir,
        reference_id="3152",
        reference_pose=1,
        poses="1",
        fetch_pubchem=True,
    )

    se.ScreenEngine(config).run()

    with (output_dir / "interactions.summary.csv").open() as handle:
        summary_rows = list(csv.DictReader(handle))

    assert summary_rows, "Expected at least one processed compound/pose."
    for row in summary_rows:
        assert row["status"] == "ok"
        assert row["chemistry_basis"] == "reference_chemistry"
        assert row["ligand_source"] == "pubchem"

    with (output_dir / "fingerprints.csv").open() as handle:
        fp_rows = list(csv.DictReader(handle))

    assert fp_rows
    for row in fp_rows:
        assert row["chemistry_basis"] == "reference_chemistry"
        assert row["ligand_source"] == "pubchem"
