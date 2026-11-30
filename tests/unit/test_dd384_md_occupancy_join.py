"""
DD-384: `export-dataset --md-runs` joins MD interaction occupancy to a
docking dataset. The docking dataset is written by the package's own
`InteractionDatasetWriter`; each MD workspace holds exactly the files
`dock2md md run` writes and this join reads (`analysis/interaction_occupancy.csv`,
`analysis/retention.csv`, `analysis/frame_interactions.csv`,
`analysis/interactions/frame_0/complex.pdb`, `md.ledger.csv`), with their
real headers.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import csv
import json
from pathlib import Path

import pytest

from dock2md.exceptions import ModelDatasetError
from dock2md.interaction_dataset import (
    InteractionDatasetWriter,
    InteractionRecord,
    ProcessingSummaryRecord,
)
from dock2md.model_dataset import export_model_dataset


def _record(identifier, resname, resnum, interaction_type, *, chain="A", feature="hydrophobic"):
    return InteractionRecord(
        identifier=identifier, pose=1,
        docking_engine="vina", score_name="vina_affinity", score_value=-9.0,
        score_direction="lower_is_better", score_units="kcal/mol",
        protein_chain=chain, protein_resname=resname, protein_resnum=resnum,
        ligand_chain="L", ligand_resname="LIG", ligand_resnum=1,
        interaction_type=interaction_type,
        protein_atom_ids="12", ligand_atom_ids="900",
        distance=3.5, angle=None, details="", chemistry_basis="test", ligand_source="test",
        ligand_coords=(1.0, 2.0, 3.0), protein_coords=(4.0, 5.0, 6.0), ligand_feature=feature,
    )


def _summary(identifier, status="ok", count=1):
    return ProcessingSummaryRecord(
        identifier=identifier, pose=1, cid=None, ligand_source="test",
        status=status, interaction_count=count, chemistry_basis="test",
    )


@pytest.fixture
def dataset(tmp_path):
    """CHEMBL1 docks to TRP86 and PHE295; CHEMBL2 to TRP86 only."""
    path = tmp_path / "dock" / "interactions.csv"
    path.parent.mkdir()
    with InteractionDatasetWriter(path) as writer:
        writer.write_records([
            _record("CHEMBL1", "TRP", 86, "hydrophobic"),
            _record("CHEMBL1", "PHE", 295, "hydrogen_bond", feature="acceptor"),
        ])
        writer.write_summary(_summary("CHEMBL1", count=2))
        writer.write_records([_record("CHEMBL2", "TRP", 86, "hydrophobic")])
        writer.write_summary(_summary("CHEMBL2"))
    return path


def _pdb(residues):
    lines = []
    for serial, (chain, resname, resnum) in enumerate(residues, start=1):
        lines.append(
            f"ATOM  {serial:5d}  CA  {resname:>3s} {chain}{resnum:4d}    "
            f"{0.0:8.3f}{0.0:8.3f}{0.0:8.3f}  1.00  0.00           C  "
        )
    return "\n".join(lines) + "\nEND\n"


def _workspace(root, name, *, occupancy, frames=10, residues=None, ledger_id="CHEMBL1",
               frame0=("A:TRP86:hydrophobic",), header=None, dt_ps=10.0):
    """occupancy: {(residue, type): frame_count}"""
    ws = root / name
    analysis = ws / "analysis"
    (analysis / "interactions" / "frame_0").mkdir(parents=True)
    with (analysis / "interaction_occupancy.csv").open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(header or ["residue", "interaction_type", "frame_count", "occupancy_fraction"])
        for (residue, kind), count in occupancy.items():
            writer.writerow([residue, kind, count, f"{count / frames:.4f}"])
    with (analysis / "retention.csv").open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["frame_index", "time_ps", "jaccard_similarity"])
        for i in range(frames):
            writer.writerow([i, i * dt_ps, 1.0])
    with (analysis / "frame_interactions.csv").open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["frame_index", "time_ps", "feature"])
        for feature in frame0:
            writer.writerow([0, 0.0, feature])
    residues = residues if residues is not None else [("A", "TRP", 86), ("A", "PHE", 295), ("A", "TYR", 337)]
    (analysis / "interactions" / "frame_0" / "complex.pdb").write_text(_pdb(residues))
    if ledger_id is not None:
        (ws / "md.ledger.csv").write_text(
            "compound_id,stage,status,coordinate_path,checkpoint_path,wall_seconds,exit_code,timestamp_utc\n"
            f"{ledger_id},production,completed,,,1.0,0,2026-10-16T00:00:00+00:00\n"
        )
    return ws


def _runs(path, rows):
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["identifier", "pose", "workspace"])
        writer.writerows(rows)
    return path


def _read(path):
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle))


def test_occupancy_is_joined_and_absent_differs_from_unmeasurable(tmp_path, dataset):
    _workspace(tmp_path, "md1", occupancy={("A:TRP86", "hydrophobic"): 8, ("A:TYR337", "pi_stacking"): 5},
               residues=[("A", "TRP", 86), ("A", "TYR", 337)])  # PHE295 not in the system
    runs = _runs(tmp_path / "runs.csv", [["CHEMBL1", 1, "md1"]])

    result = export_model_dataset(dataset, tmp_path / "out", md_runs=runs)

    assert result.md_simulated == 1
    long = {r["feature_key"]: r for r in _read(tmp_path / "out" / "md_occupancy.csv")}
    assert long["A:TRP86:hydrophobic"]["occupancy_fraction"] == "0.8000"
    assert long["A:TRP86:hydrophobic"]["in_docked_pose"] == "1"
    # formed during MD, never docked, outside the docking vocabulary
    assert long["A:TYR337:pi_stacking"]["in_docked_pose"] == "0"
    assert long["A:TYR337:pi_stacking"]["in_schema"] == "0"
    # docked, but the residue is not in the simulated system: not measurable, never 0
    assert long["A:PHE295:hydrogen_bond"]["residue_in_md_system"] == "0"
    assert long["A:PHE295:hydrogen_bond"]["occupancy_fraction"] == ""
    matrix = _read(tmp_path / "out" / "features_md_occupancy.csv")
    assert [(r["identifier"], r["n_replicas"]) for r in matrix] == [("CHEMBL1", "1")]
    assert matrix[0]["A:TRP86:hydrophobic"] == "0.8000"
    assert matrix[0]["A:PHE295:hydrogen_bond"] == ""
    manifest = json.loads((tmp_path / "out" / "dataset_manifest.json").read_text())
    assert manifest["md_occupancy"]["runs"][0]["identity_check"] == "matches"
    card = (tmp_path / "out" / "DATASET_CARD.md").read_text()
    assert "Molecular dynamics results are not included" not in card
    assert "not measured" in card or "cannot be measured" in card
    # EV-BENCH-267: a misplaced docked donepezil pose kept its contacts for 1 ns
    assert "not that the pose is right" in card


def test_a_single_short_run_is_flagged_as_a_smoke_test(tmp_path, dataset, caplog):
    _workspace(tmp_path, "md1", occupancy={("A:TRP86", "hydrophobic"): 8})  # 10 frames, 90 ps
    runs = _runs(tmp_path / "runs.csv", [["CHEMBL1", 1, "md1"]])

    export_model_dataset(dataset, tmp_path / "out", md_runs=runs)

    md = json.loads((tmp_path / "out" / "dataset_manifest.json").read_text())["md_occupancy"]
    assert md["trajectory_length_ns"] == {"min": 0.09, "max": 0.09}
    assert md["trajectories_per_pose"] == {"min": 1, "max": 1}
    assert md["guidance"]["below_guidance"] is True
    assert "smoke test" in caplog.text
    card = (tmp_path / "out" / "DATASET_CARD.md").read_text()
    assert "1 trajectory(ies) of 0.09 ns, 1 per simulated compound/pose" in card
    assert "below the guidance of at least 3 trajectories of at least 10 ns" in card


def test_three_runs_of_ten_ns_meet_the_guidance(tmp_path, dataset, caplog):
    for name in ("r1", "r2", "r3"):  # 10 frames 1200 ps apart: 10.8 ns each
        _workspace(tmp_path, name, occupancy={("A:TRP86", "hydrophobic"): 8}, dt_ps=1200.0)
    runs = _runs(tmp_path / "runs.csv", [["CHEMBL1", 1, n] for n in ("r1", "r2", "r3")])

    export_model_dataset(dataset, tmp_path / "out", md_runs=runs)

    md = json.loads((tmp_path / "out" / "dataset_manifest.json").read_text())["md_occupancy"]
    assert md["trajectories_per_pose"] == {"min": 3, "max": 3}
    assert md["guidance"]["below_guidance"] is False
    assert "smoke test" not in caplog.text
    card = (tmp_path / "out" / "DATASET_CARD.md").read_text()
    assert "3 trajectory(ies) of 10.8 ns, 3 per simulated compound/pose" in card
    assert "below the guidance" not in card


def test_a_docked_contact_lost_in_md_is_zero_when_its_residue_exists(tmp_path, dataset):
    _workspace(tmp_path, "md1", occupancy={("A:TRP86", "hydrophobic"): 10})  # PHE295 present, never seen
    runs = _runs(tmp_path / "runs.csv", [["CHEMBL1", 1, "md1"]])

    export_model_dataset(dataset, tmp_path / "out", md_runs=runs)

    long = {r["feature_key"]: r for r in _read(tmp_path / "out" / "md_occupancy.csv")}
    assert long["A:PHE295:hydrogen_bond"]["occupancy_fraction"] == "0.0000"
    assert long["A:PHE295:hydrogen_bond"]["residue_in_md_system"] == "1"


def test_replicas_are_averaged_with_equal_weight(tmp_path, dataset):
    _workspace(tmp_path, "r1", occupancy={("A:TRP86", "hydrophobic"): 10}, frames=10)
    _workspace(tmp_path, "r2", occupancy={("A:TRP86", "hydrophobic"): 10}, frames=40)
    runs = _runs(tmp_path / "runs.csv", [["CHEMBL1", 1, "r1"], ["CHEMBL1", 1, "r2"]])

    export_model_dataset(dataset, tmp_path / "out", md_runs=runs)

    matrix = _read(tmp_path / "out" / "features_md_occupancy.csv")
    # mean of 1.0 and 0.25, not 20/50 pooled frames
    assert matrix[0]["n_replicas"] == "2" and matrix[0]["A:TRP86:hydrophobic"] == "0.6250"
    assert sorted(r["replica"] for r in _read(tmp_path / "out" / "md_occupancy.csv")
                  if r["feature_key"] == "A:TRP86:hydrophobic") == ["1", "2"]


def test_a_compound_not_simulated_has_no_row(tmp_path, dataset):
    _workspace(tmp_path, "md1", occupancy={("A:TRP86", "hydrophobic"): 10})
    runs = _runs(tmp_path / "runs.csv", [["CHEMBL1", 1, "md1"]])

    export_model_dataset(dataset, tmp_path / "out", md_runs=runs)

    assert [r["identifier"] for r in _read(tmp_path / "out" / "features_md_occupancy.csv")] == ["CHEMBL1"]


def test_chain_mismatch_is_refused_not_written_as_zeros(tmp_path, dataset):
    # An MD workspace analysed before DD-238 names every residue chain X.
    _workspace(tmp_path, "md1", occupancy={("X:TRP86", "hydrophobic"): 10},
               residues=[("X", "TRP", 86), ("X", "PHE", 295)])
    runs = _runs(tmp_path / "runs.csv", [["CHEMBL1", 1, "md1"]])

    with pytest.raises(ModelDatasetError, match=r"MD chains \['X'\]"):
        export_model_dataset(dataset, tmp_path / "out", md_runs=runs)
    assert not (tmp_path / "out").exists()


def test_one_bad_run_among_good_ones_is_refused(tmp_path, dataset):
    _workspace(tmp_path, "good", occupancy={("A:TRP86", "hydrophobic"): 10})
    _workspace(tmp_path, "bad", occupancy={("X:TRP86", "hydrophobic"): 10},
               residues=[("X", "TRP", 86)], ledger_id="CHEMBL2")
    runs = _runs(tmp_path / "runs.csv", [["CHEMBL1", 1, "good"], ["CHEMBL2", 1, "bad"]])

    with pytest.raises(ModelDatasetError, match="CHEMBL2"):
        export_model_dataset(dataset, tmp_path / "out", md_runs=runs)


def test_a_workspace_that_simulated_another_dataset_compound_is_refused(tmp_path, dataset):
    _workspace(tmp_path, "md1", occupancy={("A:TRP86", "hydrophobic"): 10}, ledger_id="CHEMBL2")
    runs = _runs(tmp_path / "runs.csv", [["CHEMBL1", 1, "md1"]])

    with pytest.raises(ModelDatasetError, match="another compound of this dataset"):
        export_model_dataset(dataset, tmp_path / "out", md_runs=runs)


def test_the_default_ligand_name_warns_and_is_recorded(tmp_path, dataset, caplog):
    _workspace(tmp_path, "md1", occupancy={("A:TRP86", "hydrophobic"): 10}, ledger_id="LIG")
    runs = _runs(tmp_path / "runs.csv", [["CHEMBL1", 1, "md1"]])

    export_model_dataset(dataset, tmp_path / "out", md_runs=runs)

    manifest = json.loads((tmp_path / "out" / "dataset_manifest.json").read_text())
    assert manifest["md_occupancy"]["runs"][0]["identity_check"] == "not_verified"
    assert "names its ligand LIG" in caplog.text


@pytest.mark.parametrize("row, message", [
    (["CHEMBL9", 1, "md1"], "not a row of this dataset"),
    (["CHEMBL1", 2, "md1"], "not a row of this dataset"),
])
def test_a_mapping_to_a_pose_not_in_the_matrix_is_refused(tmp_path, dataset, row, message):
    _workspace(tmp_path, "md1", occupancy={("A:TRP86", "hydrophobic"): 10})
    runs = _runs(tmp_path / "runs.csv", [row])

    with pytest.raises(ModelDatasetError, match=message):
        export_model_dataset(dataset, tmp_path / "out", md_runs=runs)


def test_the_same_workspace_twice_is_refused(tmp_path, dataset):
    _workspace(tmp_path, "md1", occupancy={("A:TRP86", "hydrophobic"): 10})
    runs = _runs(tmp_path / "runs.csv", [["CHEMBL1", 1, "md1"], ["CHEMBL1", 1, "./md1"]])

    with pytest.raises(ModelDatasetError, match="already listed"):
        export_model_dataset(dataset, tmp_path / "out", md_runs=runs)


def test_a_replica_parent_folder_is_refused_with_the_way_out(tmp_path, dataset):
    (tmp_path / "multi" / "replica_01").mkdir(parents=True)
    runs = _runs(tmp_path / "runs.csv", [["CHEMBL1", 1, "multi"]])

    with pytest.raises(ModelDatasetError, match="replica folders"):
        export_model_dataset(dataset, tmp_path / "out", md_runs=runs)


def test_occupancy_and_retention_from_different_analyses_are_refused(tmp_path, dataset):
    ws = _workspace(tmp_path, "md1", occupancy={("A:TRP86", "hydrophobic"): 8}, frames=10)
    # retention re-written by a longer analysis: 8/20 no longer gives 0.8000
    with (ws / "analysis" / "retention.csv").open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["frame_index", "time_ps", "jaccard_similarity"])
        for i in range(20):
            writer.writerow([i, i * 10.0, 1.0])
    runs = _runs(tmp_path / "runs.csv", [["CHEMBL1", 1, "md1"]])

    with pytest.raises(ModelDatasetError, match="not from one analysis"):
        export_model_dataset(dataset, tmp_path / "out", md_runs=runs)


def test_a_workspace_without_frame_structures_is_refused(tmp_path, dataset):
    ws = _workspace(tmp_path, "md1", occupancy={("A:TRP86", "hydrophobic"): 10})
    (ws / "analysis" / "interactions" / "frame_0" / "complex.pdb").unlink()
    runs = _runs(tmp_path / "runs.csv", [["CHEMBL1", 1, "md1"]])

    with pytest.raises(ModelDatasetError, match="which residues"):
        export_model_dataset(dataset, tmp_path / "out", md_runs=runs)


def test_without_md_runs_nothing_changes(tmp_path, dataset):
    export_model_dataset(dataset, tmp_path / "out")

    assert not (tmp_path / "out" / "md_occupancy.csv").exists()
    card = (tmp_path / "out" / "DATASET_CARD.md").read_text()
    assert "Molecular dynamics results are not included" in card
    assert "md_occupancy" not in json.loads((tmp_path / "out" / "dataset_manifest.json").read_text())


def test_a_blank_chain_receptor_joins(tmp_path):
    # Feature keys spell a blank chain `_` (BLANK_CHAIN_PLACEHOLDER); the
    # residues read from the MD frame must spell it the same way.
    path = tmp_path / "dock" / "interactions.csv"
    path.parent.mkdir()
    with InteractionDatasetWriter(path) as writer:
        writer.write_records([_record("CHEMBL1", "TRP", 86, "hydrophobic", chain="")])
        writer.write_summary(_summary("CHEMBL1"))
    _workspace(tmp_path, "md1", occupancy={("_:TRP86", "hydrophobic"): 7},
               residues=[(" ", "TRP", 86)], frame0=("_:TRP86:hydrophobic",))
    runs = _runs(tmp_path / "runs.csv", [["CHEMBL1", 1, "md1"]])

    export_model_dataset(path, tmp_path / "out", md_runs=runs)

    long = {r["feature_key"]: r for r in _read(tmp_path / "out" / "md_occupancy.csv")}
    assert long["_:TRP86:hydrophobic"]["residue_in_md_system"] == "1"
    assert long["_:TRP86:hydrophobic"]["occupancy_fraction"] == "0.7000"


def test_a_replica_reads_the_run_manifest_beside_it(tmp_path, dataset):
    # `md run` with replicas writes run_manifest.json in the parent folder.
    _workspace(tmp_path / "run", "replica_01", occupancy={("A:TRP86", "hydrophobic"): 10})
    (tmp_path / "run" / "run_manifest.json").write_text(json.dumps({
        "dock2md_version": "0.3.0", "md_stage": {"force_field_family": "amber"},
    }))
    runs = _runs(tmp_path / "runs.csv", [["CHEMBL1", 1, "run/replica_01"]])

    export_model_dataset(dataset, tmp_path / "out", md_runs=runs)

    manifest = json.loads((tmp_path / "out" / "dataset_manifest.json").read_text())
    assert manifest["md_occupancy"]["runs"][0]["engine"]["force_field_family"] == "amber"


def test_a_run_without_frame_times_does_not_break_the_span_check(tmp_path, dataset, caplog):
    _workspace(tmp_path, "r1", occupancy={("A:TRP86", "hydrophobic"): 10})
    ws = _workspace(tmp_path, "r2", occupancy={("A:TRP86", "hydrophobic"): 10})
    with (ws / "analysis" / "retention.csv").open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["frame_index", "time_ps", "jaccard_similarity"])
        for i in range(10):
            writer.writerow([i, "", 1.0])
    runs = _runs(tmp_path / "runs.csv", [["CHEMBL1", 1, "r1"], ["CHEMBL1", 1, "r2"]])

    export_model_dataset(dataset, tmp_path / "out", md_runs=runs)

    assert "different time spans" in caplog.text


def test_overwrite_without_md_runs_removes_the_earlier_md_files(tmp_path, dataset):
    _workspace(tmp_path, "md1", occupancy={("A:TRP86", "hydrophobic"): 10})
    runs = _runs(tmp_path / "runs.csv", [["CHEMBL1", 1, "md1"]])
    export_model_dataset(dataset, tmp_path / "out", md_runs=runs)
    assert (tmp_path / "out" / "md_occupancy.csv").exists()

    export_model_dataset(dataset, tmp_path / "out", overwrite=True)

    assert not (tmp_path / "out" / "md_occupancy.csv").exists()
    assert not (tmp_path / "out" / "features_md_occupancy.csv").exists()
    assert "Molecular dynamics results are not included" in (tmp_path / "out" / "DATASET_CARD.md").read_text()


def test_the_card_says_points_are_missing_only_when_they_are(tmp_path, dataset):
    export_model_dataset(dataset, tmp_path / "out")

    card = (tmp_path / "out" / "DATASET_CARD.md").read_text()
    assert "- `pharmacophore_points.csv`:" in card
    assert "No `pharmacophore_points.csv`" not in card


# ==========================================================
# DD-401: --md-runs given a folder, matched by the complex's SHA-256
# ==========================================================

import hashlib  # noqa: E402

from dock2md.md_runs_discovery import _identifier_for_stem  # noqa: E402


def _kept_complex(dataset, name, text):
    complexes = dataset.parent / "complexes"
    complexes.mkdir(exist_ok=True)
    path = complexes / name
    path.write_text(text, encoding="utf-8", newline="\n")
    return path


def _md_manifest(workspace, complex_path=None, digest=None):
    record = {}
    if complex_path is not None:
        record = {"complex": {"path": str(complex_path),
                              "sha256": digest or hashlib.sha256(complex_path.read_bytes()).hexdigest()}}
    (workspace / "run_manifest.json").write_text(json.dumps(
        {"md_stage": {"input_provenance": {"user_inputs": record}}}
    ))


def test_a_folder_of_md_runs_is_matched_to_poses_by_the_complex_digest(tmp_path, dataset):
    one = _kept_complex(dataset, "CHEMBL1_pose1_complex.pdb", "complex one\n")
    two = _kept_complex(dataset, "CHEMBL2_pose1_complex.pdb", "complex two\n")
    md = tmp_path / "md"
    md.mkdir()
    # md batch layout, item names saying nothing about the compound
    _md_manifest(_workspace(md, "item_01", occupancy={("A:TRP86", "hydrophobic"): 8}), one)
    _md_manifest(_workspace(md, "item_02", occupancy={("A:TRP86", "hydrophobic"): 5}, ledger_id="CHEMBL2"), two)

    result = export_model_dataset(dataset, tmp_path / "out", md_runs=md)

    assert result.md_simulated == 2
    resolved = _read(tmp_path / "out" / "md_runs_resolved.csv")
    assert [(r["identifier"], r["pose"], Path(r["workspace"]).name) for r in resolved] == [
        ("CHEMBL1", "1", "item_01"), ("CHEMBL2", "1", "item_02")]
    assert resolved[0]["complex_sha256"] == hashlib.sha256(b"complex one\n").hexdigest()
    md_manifest = json.loads((tmp_path / "out" / "dataset_manifest.json").read_text())["md_occupancy"]
    assert md_manifest["discovered"]["runs"] == 2
    # DD-429: named relative to the bundle, so the same inputs exported elsewhere give the same manifest.
    assert md_manifest["runs_file"]["path"] == "md_runs_resolved.csv"
    export_model_dataset(dataset, tmp_path / "elsewhere", md_runs=md)
    assert (tmp_path / "elsewhere" / "dataset_manifest.json").read_bytes() == \
        (tmp_path / "out" / "dataset_manifest.json").read_bytes()
    assert {r["identity_check"] for r in md_manifest["runs"]} == {"matches"}
    card = (tmp_path / "out" / "DATASET_CARD.md").read_text()
    assert "matched by the SHA-256 of the complex each MD run started from" in card
    assert "what the runs file says" not in card


def test_a_replicated_run_gives_one_row_per_replica(tmp_path, dataset):
    one = _kept_complex(dataset, "CHEMBL1_pose1_complex.pdb", "complex one\n")
    run = tmp_path / "md" / "run1"
    run.mkdir(parents=True)
    for replica in ("replica_01", "replica_02"):
        _workspace(run, replica, occupancy={("A:TRP86", "hydrophobic"): 8})
    _md_manifest(run, one)  # one manifest beside the replica folders

    export_model_dataset(dataset, tmp_path / "out", md_runs=tmp_path / "md")

    resolved = _read(tmp_path / "out" / "md_runs_resolved.csv")
    assert [Path(r["workspace"]).name for r in resolved] == ["replica_01", "replica_02"]
    matrix = _read(tmp_path / "out" / "features_md_occupancy.csv")
    assert [(r["identifier"], r["n_replicas"]) for r in matrix] == [("CHEMBL1", "2")]


def test_a_run_without_a_complex_digest_is_refused(tmp_path, dataset):
    _kept_complex(dataset, "CHEMBL1_pose1_complex.pdb", "complex one\n")
    ws = _workspace(tmp_path / "md", "old_run", occupancy={("A:TRP86", "hydrophobic"): 8})
    _md_manifest(ws)  # ran before DD-393

    with pytest.raises(ModelDatasetError, match="records no SHA-256"):
        export_model_dataset(dataset, tmp_path / "out", md_runs=tmp_path / "md")
    assert not (tmp_path / "out").exists()


def test_a_run_from_a_complex_this_docking_run_did_not_keep_is_refused(tmp_path, dataset):
    _kept_complex(dataset, "CHEMBL1_pose1_complex.pdb", "complex one\n")
    elsewhere = tmp_path / "other_complex.pdb"
    elsewhere.write_text("someone else's complex\n")
    _md_manifest(_workspace(tmp_path / "md", "run", occupancy={("A:TRP86", "hydrophobic"): 8}), elsewhere)

    with pytest.raises(ModelDatasetError, match="none of the complexes kept"):
        export_model_dataset(dataset, tmp_path / "out", md_runs=tmp_path / "md")


def test_a_folder_needs_the_kept_complexes(tmp_path, dataset):
    (tmp_path / "md").mkdir()
    with pytest.raises(ModelDatasetError, match="keep-complexes"):
        export_model_dataset(dataset, tmp_path / "out", md_runs=tmp_path / "md")


def test_an_unfinished_run_is_skipped_with_a_warning(tmp_path, dataset, caplog):
    one = _kept_complex(dataset, "CHEMBL1_pose1_complex.pdb", "complex one\n")
    _md_manifest(_workspace(tmp_path / "md", "done", occupancy={("A:TRP86", "hydrophobic"): 8}), one)
    _workspace(tmp_path / "md", "crashed", occupancy={("A:TRP86", "hydrophobic"): 8})  # ledger, no manifest

    export_model_dataset(dataset, tmp_path / "out", md_runs=tmp_path / "md")

    assert len(_read(tmp_path / "out" / "md_runs_resolved.csv")) == 1
    assert "no run_manifest.json" in caplog.text and "crashed" in caplog.text


def test_a_file_stem_resolves_to_exactly_the_compound_run_named_it():
    rows = [{"identifier": "CHEMBL 25", "candidate_index": "3"},
            {"identifier": "CHEMBL_25", "candidate_index": "4"},
            {"identifier": "Abc", "candidate_index": ""}]
    assert _identifier_for_stem("CHEMBL_25__3", rows) == ["CHEMBL 25"]  # DD-297 collision suffix
    assert _identifier_for_stem("CHEMBL_25", rows) == ["CHEMBL 25", "CHEMBL_25"]  # ambiguous: refused upstream
    assert _identifier_for_stem("abc", rows) == ["Abc"]  # another writer's lowercased stem
    assert _identifier_for_stem("xyz", rows) == []
