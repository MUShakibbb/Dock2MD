"""
DD-407: model_dataset.yaml end to end, asserting what the dataset MEANS,
not only that the command finished.

The real chain runs: `load_model_dataset_config`, the docking workflow it
writes, `load_workflow_config`, top-N selection, the generated md setups and
batch file, the real `md batch` loader and orchestrator with its resume
logic, run discovery by complex SHA-256, the occupancy join and the export.
Only the two external tools are replaced: docking (a stand-in writes the
interaction dataset a finished run writes) and GROMACS (`run_md_workflow` is
replaced by a stand-in that writes the files a finished MD run writes, from
the md_config.yaml the batch generated). So this checks the boundaries
between the parts; the real-data checks in DD-404 and DD-406 remain the
evidence that the tools themselves behave.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import csv
import hashlib
import json
from pathlib import Path

import pytest
import yaml

from dock2md import model_dataset_template as template_module
from dock2md.interaction_dataset import InteractionDatasetWriter, InteractionRecord, ProcessingSummaryRecord
from dock2md.model_dataset_template import load_model_dataset_config, run_model_dataset

TEMPLATES = Path(__file__).resolve().parents[2] / "src" / "dock2md" / "templates"
RECEPTOR = "ATOM      1 N    ASP A 123       0.000   0.000   0.000  1.00  0.00           N\n"

# identifier -> (final_rank, ChEMBL label, docking outcome)
COMPOUNDS = {
    "CHEMBL10": (1, "active", "ok"),
    "CHEMBL40": (2, "both", "ok"),           # in both files: a conflict, not an active
    "CHEMBL20": (3, "inactive", "ok"),       # ranks above an active: must not be simulated
    "CHEMBL30": (4, "active", "ok"),
    "CHEMBL50": (None, None, "zero_interactions"),
    "CHEMBL60": (None, "active", "failed"),  # a failed docking is not a zero-interaction row
}
SMILES = {"CHEMBL10": "CCOc1ccccc1", "CHEMBL20": "CCN", "CHEMBL30": "c1ccc2ccccc2c1",
          "CHEMBL40": "CC(=O)O", "CHEMBL50": "CCCC", "CHEMBL60": "CCO"}
# MD occupancy each replica observes, out of 10 frames, of A:TRP86 hydrophobic
OCCUPANCY = {("CHEMBL10", 1): 8, ("CHEMBL10", 2): 6, ("CHEMBL30", 1): 4, ("CHEMBL30", 2): 2}


def _record(identifier, pose, resname, resnum, kind, feature):
    return InteractionRecord(
        identifier=identifier, pose=pose,
        docking_engine="vina", score_name="vina_affinity", score_value=-9.0 + pose,
        score_direction="lower_is_better", score_units="kcal/mol",
        protein_chain="A", protein_resname=resname, protein_resnum=resnum,
        ligand_chain="L", ligand_resname="LIG", ligand_resnum=1,
        interaction_type=kind, protein_atom_ids="12", ligand_atom_ids="900",
        distance=3.5, angle=None, details="", chemistry_basis="test", ligand_source="test",
        ligand_coords=(1.0, 2.0, 3.0), protein_coords=(4.0, 5.0, 6.0), ligand_feature=feature,
    )


def _labels(path, wanted):
    header = "molecule_chembl_id,canonical_smiles,activity_type,pchembl_value,assay_chembl_id,document_chembl_id\n"
    rows = [f"{cid},{SMILES[cid]},IC50,{'8.9' if wanted == 'active' else '4.5'},CHEMBL_A1,CHEMBL_D1"
            for cid, (_, label, _) in COMPOUNDS.items() if label in (wanted, "both")]
    path.write_text(header + "".join(row + "\n" for row in rows))
    return path


def _sdf(path, smiles):
    from rdkit import Chem
    from rdkit.Chem import AllChem

    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    AllChem.EmbedMolecule(mol, randomSeed=7)
    path.write_text(Chem.MolToMolBlock(mol) + "$$$$\n")


def fake_docking(workflow):
    """What a finished `dock2md run` leaves: interactions.csv with its
    summary and coordinates, two poses per docked compound, the kept pose
    complexes and 3-D structures, final_ranking.csv and the provenance."""

    from dock2md import __version__
    from dock2md.resume import RunProvenance, run_provenance_path

    run_config = workflow.run_config
    out = run_config.csv_output.parent
    # Without MD the run keeps no complexes (DD-404), as a real one would not.
    complexes = Path(run_config.keep_complexes) if run_config.keep_complexes else None
    ligands = Path(run_config.keep_ligand_structures)
    if complexes is not None:
        complexes.mkdir(parents=True, exist_ok=True)
    ligands.mkdir(parents=True, exist_ok=True)
    with InteractionDatasetWriter(run_config.csv_output) as writer:
        for cid, (_, _, outcome) in COMPOUNDS.items():
            if outcome == "failed":
                writer.write_summary(ProcessingSummaryRecord(
                    identifier=cid, pose=1, cid=None, ligand_source="test", status="failed",
                    interaction_count=0, chemistry_basis="test", failure_stage="plip_analysis",
                    exception_type="PLIPError", message="boom"))
                continue
            for pose in (1, 2):
                records = [] if outcome == "zero_interactions" else [
                    _record(cid, pose, "TRP", 86, "hydrophobic", "hydrophobic"),
                    _record(cid, pose, "PHE", 295, "hydrogen_bond", "acceptor"),
                ]
                writer.write_records(records)
                writer.write_summary(ProcessingSummaryRecord(
                    identifier=cid, pose=pose, cid=None, ligand_source="test", status=outcome,
                    interaction_count=len(records), chemistry_basis="test"))
                if complexes is not None:
                    (complexes / f"{cid}_pose{pose}_complex.pdb").write_text(f"REMARK {cid} pose {pose}\n" + RECEPTOR)
            _sdf(ligands / f"{cid}.sdf", SMILES[cid])
    ranked = sorted((rank, cid) for cid, (rank, _, _) in COMPOUNDS.items() if rank is not None)
    workflow.final_ranking_csv.write_text(
        "final_rank,compound_id,representative_pose,is_reference_compound\n"
        + "".join(f"{rank},{cid},1,false\n" for rank, cid in ranked))
    provenance = RunProvenance.capture(run_config, __version__)
    provenance.completed_at = "2026-10-19T00:00:00Z"
    provenance.write(run_provenance_path(run_config.csv_output))
    docked.append(out)


docked: list = []


class FakeGromacs:
    """Stands in for `md_run_orchestrator.run_md_workflow`: reads the
    md_config.yaml the real batch wrote and leaves what a finished run
    leaves. `fail` names (identifier, replica) runs that die after writing
    their ledger (no run_manifest.json); `crash_after` interrupts the batch."""

    def __init__(self, fail=(), crash_after=None):
        self.fail, self.crash_after, self.ran = set(fail), crash_after, []

    def __call__(self, config, device_preference=None):
        workspace = Path(config.workspace)
        document = yaml.safe_load((workspace / "md_config.yaml").read_text())
        system = document["input"]["complex"]
        identifier, seed = system["identifier"], document["protocol"]["seed"]
        state = json.loads((workspace.parent.parent / template_module.MD_STATE_FILE).read_text())
        replica = state["seeds"][identifier].index(seed) + 1          # by its recorded seed
        (workspace / "md.ledger.csv").write_text(
            "compound_id,stage,status,coordinate_path,checkpoint_path,wall_seconds,exit_code,timestamp_utc\n"
            f"{identifier},production,completed,,,1.0,0,2026-10-19T00:00:00+00:00\n")
        if self.crash_after is not None and len(self.ran) >= self.crash_after:
            raise KeyboardInterrupt("interrupted mid-run")        # ledger written, no manifest
        self.ran.append((identifier, replica))
        if (identifier, replica) in self.fail:
            raise RuntimeError("mdrun crashed")
        frames = 10
        count = OCCUPANCY[(identifier, replica)]
        analysis = workspace / "analysis"
        (analysis / "interactions" / "frame_0").mkdir(parents=True, exist_ok=True)
        (analysis / "interaction_occupancy.csv").write_text(
            "residue,interaction_type,frame_count,occupancy_fraction\n"
            f"A:TRP86,hydrophobic,{count},{count / frames:.4f}\n")
        (analysis / "retention.csv").write_text(
            "frame_index,time_ps,jaccard_similarity\n" + "".join(f"{i},{i * 10.0},1.0\n" for i in range(frames)))
        (analysis / "frame_interactions.csv").write_text("frame_index,time_ps,feature\n0,0.0,A:TRP86:hydrophobic\n")
        (analysis / "interactions" / "frame_0" / "complex.pdb").write_text(
            "ATOM      1  CA  TRP A  86       0.000   0.000   0.000  1.00  0.00           C  \n"
            "ATOM      2  CA  PHE A 295       0.000   0.000   0.000  1.00  0.00           C  \nEND\n")
        complex_path = Path(system["file"])
        (workspace / "run_manifest.json").write_text(json.dumps({"md_stage": {
            "stage_status": {"production": "completed"},
            "input_provenance": {"user_inputs": {"complex": {
                "path": str(complex_path), "sha256": hashlib.sha256(complex_path.read_bytes()).hexdigest()}}},
        }}))
        return {}


@pytest.fixture
def project(tmp_path, monkeypatch):
    """A model_dataset.yaml with labels and MD on the top 2 actives x 2 replicas."""
    import dock2md.md_batch_orchestrator as orchestrator

    (tmp_path / "receptor").mkdir()
    (tmp_path / "ligands").mkdir()
    (tmp_path / "receptor" / "receptor.pdb").write_text(RECEPTOR)
    (tmp_path / "ligands" / "library.sdf").write_text("\n")
    document = yaml.safe_load((TEMPLATES / "model_dataset.yaml").read_text())
    body = document["model_dataset"]
    body["md_simulation"]["simulate"].update({"enabled": True, "top": 2, "replicas": 2})
    body["dataset"].update({"actives": "actives.csv", "inactives": "inactives.csv", "pharmacophore": True})
    _labels(tmp_path / "actives.csv", "active")
    _labels(tmp_path / "inactives.csv", "inactive")
    path = tmp_path / "model_dataset.yaml"
    path.write_text(yaml.safe_dump(document, sort_keys=False))
    gromacs = FakeGromacs()
    monkeypatch.setattr(orchestrator, "run_md_workflow", gromacs)
    docked.clear()
    return path, gromacs


def _rows(path):
    with Path(path).open(newline="") as handle:
        return list(csv.DictReader(handle))


def _dataset(path):
    return path.parent / "output" / "model_dataset"


def test_the_whole_chain_keeps_identity_labels_coverage_and_replicas(project):
    path, gromacs = project
    result = run_model_dataset(load_model_dataset_config(path), run_docking=fake_docking)
    out = _dataset(path)
    compounds = {(r["identifier"], r["pose"]): r for r in _rows(out / "compounds.csv")}

    # identity: every docked compound/pose, and the failed compound once, nothing invented
    expected = {(cid, str(p)) for cid, (_, _, o) in COMPOUNDS.items() if o != "failed" for p in (1, 2)}
    assert set(compounds) == expected | {("CHEMBL60", "1")}

    # labels stay on their compounds; a compound in both files is a conflict; none is blank
    label = {cid: compounds[(cid, "1")]["activity_class"] for cid in COMPOUNDS}
    assert label == {"CHEMBL10": "active", "CHEMBL20": "inactive", "CHEMBL30": "active",
                     "CHEMBL40": "conflict", "CHEMBL50": "", "CHEMBL60": "active"}

    # a failed docking is out of the matrix; a zero-interaction pose is in it, as zeros
    assert compounds[("CHEMBL60", "1")]["status"] == "failed"
    assert compounds[("CHEMBL60", "1")]["in_feature_matrix"] == "0"
    assert compounds[("CHEMBL50", "1")]["status"] == "zero_interactions"
    assert compounds[("CHEMBL50", "1")]["in_feature_matrix"] == "1"
    matrix = {(r["identifier"], r["pose"]) for r in _rows(out / "features_binary.csv")}
    assert ("CHEMBL60", "1") not in matrix and ("CHEMBL50", "1") in matrix
    zero_row = next(r for r in _rows(out / "features_binary.csv") if (r["identifier"], r["pose"]) == ("CHEMBL50", "1"))
    assert {v for k, v in zero_row.items() if k not in ("identifier", "pose")} == {"0"}

    # MD went to the top-ranked ACTIVES, pose 1 only: the conflict (2nd) and the inactive
    # (3rd) rank above CHEMBL30 and are passed over
    assert sorted(gromacs.ran) == [("CHEMBL10", 1), ("CHEMBL10", 2), ("CHEMBL30", 1), ("CHEMBL30", 2)]
    simulated = {key for key, row in compounds.items() if row["md_simulated"] == "1"}
    assert simulated == {("CHEMBL10", "1"), ("CHEMBL30", "1")}
    assert {row["md_simulated"] for key, row in compounds.items() if key not in simulated} == {"0"}
    assert result.md_simulated == 2

    # replicas: each run kept, the pose's occupancy their equal-weight mean
    occupancy = _rows(out / "md_occupancy.csv")
    per_run = {(r["identifier"], r["replica"]) for r in occupancy}
    assert per_run == {("CHEMBL10", "1"), ("CHEMBL10", "2"), ("CHEMBL30", "1"), ("CHEMBL30", "2")}
    md_features = {(r["identifier"], r["pose"]): r for r in _rows(out / "features_md_occupancy.csv")}
    assert set(md_features) == {("CHEMBL10", "1"), ("CHEMBL30", "1")}    # no row, never zeros
    assert float(md_features[("CHEMBL10", "1")]["A:TRP86:hydrophobic"]) == pytest.approx(0.7)
    assert float(md_features[("CHEMBL30", "1")]["A:TRP86:hydrophobic"]) == pytest.approx(0.3)

    # the pharmacophore is built from the actives only (not the conflict, not the inactive)
    manifest = json.loads((out / "dataset_manifest.json").read_text())
    # CHEMBL10 and CHEMBL30; CHEMBL60 is active but its docking failed, so it has no pose
    assert manifest["pharmacophore_query"]["population"] == 2
    card = (out / "DATASET_CARD.md").read_text()
    assert "MD covers a selection, not a sample." in card and "DD-370" in card
    assert "chosen before MD as pose 1 of the 2 top-ranked compounds labelled active" in card
    assert manifest["md_occupancy"]["selection"].startswith("pose 1 of the 2 top-ranked")
    assert "settings are defaults, not established values" in card


def test_a_failed_md_run_is_not_counted_as_simulated(project):
    path, gromacs = project
    gromacs.fail = {("CHEMBL30", 1), ("CHEMBL30", 2)}
    run_model_dataset(load_model_dataset_config(path), run_docking=fake_docking)
    out = _dataset(path)
    compounds = {(r["identifier"], r["pose"]): r for r in _rows(out / "compounds.csv")}
    assert compounds[("CHEMBL10", "1")]["md_simulated"] == "1"
    assert compounds[("CHEMBL30", "1")]["md_simulated"] == "0"        # both its runs died
    assert {r["identifier"] for r in _rows(out / "md_occupancy.csv")} == {"CHEMBL10"}


def test_one_failed_replica_of_two_leaves_the_pose_simulated_on_the_other(project):
    path, gromacs = project
    gromacs.fail = {("CHEMBL30", 2)}
    run_model_dataset(load_model_dataset_config(path), run_docking=fake_docking)
    out = _dataset(path)
    compounds = {(r["identifier"], r["pose"]): r for r in _rows(out / "compounds.csv")}
    assert compounds[("CHEMBL30", "1")]["md_simulated"] == "1"
    assert {r["replica"] for r in _rows(out / "md_occupancy.csv") if r["identifier"] == "CHEMBL30"} == {"1"}
    md_features = {(r["identifier"], r["pose"]): r for r in _rows(out / "features_md_occupancy.csv")}
    assert float(md_features[("CHEMBL30", "1")]["A:TRP86:hydrophobic"]) == pytest.approx(0.4)  # replica 1 only
    manifest = json.loads((out / "dataset_manifest.json").read_text())
    assert manifest["md_occupancy"]["trajectories_per_pose"] == {"min": 1, "max": 2}


def test_without_md_the_column_is_blank_not_zero(project):
    path, _ = project
    document = yaml.safe_load(path.read_text())
    document["model_dataset"]["md_simulation"]["simulate"]["enabled"] = False
    path.write_text(yaml.safe_dump(document, sort_keys=False))
    run_model_dataset(load_model_dataset_config(path), run_docking=fake_docking)
    assert {r["md_simulated"] for r in _rows(_dataset(path) / "compounds.csv")} == {""}
    assert "Molecular dynamics results are not included." in (_dataset(path) / "DATASET_CARD.md").read_text()


def test_runs_a_user_lists_in_a_csv_are_marked_and_their_selection_not_claimed(project, tmp_path):
    from dock2md.model_dataset import export_model_dataset

    path, _ = project
    run_model_dataset(load_model_dataset_config(path), run_docking=fake_docking)
    runs = path.parent / "output" / "md" / "runs"
    item = next(p for p in sorted(runs.iterdir()) if p.name.startswith("item_") and
                "CHEMBL10" in (p / "md_config.yaml").read_text())
    listed = tmp_path / "my_runs.csv"
    listed.write_text(f"identifier,pose,workspace\nCHEMBL10,1,{item}\n")
    out = tmp_path / "by_hand"
    export_model_dataset(path.parent / "output" / "interactions.csv", out, md_runs=listed)
    flags = {(r["identifier"], r["pose"]): r["md_simulated"] for r in _rows(out / "compounds.csv")}
    assert flags[("CHEMBL10", "1")] == "1" and flags[("CHEMBL30", "1")] == "0"
    card = (out / "DATASET_CARD.md").read_text()
    assert "chosen by whoever ran them; this export does not know how" in card


def test_an_interrupted_run_resumes_without_duplicates_or_changed_results(project):
    path, gromacs = project
    gromacs.crash_after = 2
    with pytest.raises(KeyboardInterrupt):
        run_model_dataset(load_model_dataset_config(path), run_docking=fake_docking)
    first = list(gromacs.ran)
    assert len(first) == 2 and len(docked) == 1
    md_dir = path.parent / "output" / "md"
    finished = {p.name: (p / "run_manifest.json").read_bytes() for p in (md_dir / "runs").iterdir()
                if (p / "run_manifest.json").is_file()}

    half_written = [p for p in (md_dir / "runs").iterdir()
                    if (p / "md.ledger.csv").is_file() and not (p / "run_manifest.json").is_file()]
    assert len(half_written) == 1                              # the run the crash interrupted

    gromacs.crash_after = None
    run_model_dataset(load_model_dataset_config(path), run_docking=fake_docking)
    assert len(docked) == 1                                    # docking not repeated
    all_runs = {("CHEMBL10", 1), ("CHEMBL10", 2), ("CHEMBL30", 1), ("CHEMBL30", 2)}
    assert len(gromacs.ran) == 4                               # nothing ran twice...
    assert set(gromacs.ran[2:]) == all_runs - set(first)       # ...and the second pass ran the missing ones
    for name, content in finished.items():                     # finished runs untouched
        assert (md_dir / "runs" / name / "run_manifest.json").read_bytes() == content
    occupancy = _rows(_dataset(path) / "md_occupancy.csv")
    assert len(occupancy) == len({(r["identifier"], r["replica"], r["feature_key"]) for r in occupancy})
    assert {(r["identifier"], r["replica"]) for r in occupancy} == {
        ("CHEMBL10", "1"), ("CHEMBL10", "2"), ("CHEMBL30", "1"), ("CHEMBL30", "2")}
    simulated = {(r["identifier"], r["pose"]) for r in _rows(_dataset(path) / "compounds.csv")
                 if r["md_simulated"] == "1"}
    assert simulated == {("CHEMBL10", "1"), ("CHEMBL30", "1")}


def test_more_replicas_then_an_export_counts_three_per_pose(project):
    path, gromacs = project
    run_model_dataset(load_model_dataset_config(path), run_docking=fake_docking)
    OCCUPANCY.update({("CHEMBL10", 3): 10, ("CHEMBL30", 3): 0})
    try:
        document = yaml.safe_load(path.read_text())
        document["model_dataset"]["md_simulation"]["simulate"]["replicas"] = 3
        path.write_text(yaml.safe_dump(document, sort_keys=False))
        run_model_dataset(load_model_dataset_config(path), run_docking=fake_docking)
    finally:
        del OCCUPANCY[("CHEMBL10", 3)], OCCUPANCY[("CHEMBL30", 3)]
    assert len(gromacs.ran) == 6
    manifest = json.loads((_dataset(path) / "dataset_manifest.json").read_text())
    assert manifest["md_occupancy"]["trajectories_per_pose"] == {"min": 3, "max": 3}
    md_features = {(r["identifier"], r["pose"]): r for r in _rows(_dataset(path) / "features_md_occupancy.csv")}
    assert float(md_features[("CHEMBL10", "1")]["A:TRP86:hydrophobic"]) == pytest.approx(0.8)


def test_exporting_again_writes_the_same_dataset(project):
    path, _ = project
    run_model_dataset(load_model_dataset_config(path), run_docking=fake_docking)
    out = _dataset(path)
    deterministic = ("compounds.csv", "features_binary.csv", "features_quality.csv", "feature_schema.csv",
                     "md_occupancy.csv", "features_md_occupancy.csv", "pharmacophore.json")
    first = {name: (out / name).read_bytes() for name in deterministic}
    run_model_dataset(load_model_dataset_config(path), run_docking=fake_docking)
    assert {name: (out / name).read_bytes() for name in deterministic} == first
