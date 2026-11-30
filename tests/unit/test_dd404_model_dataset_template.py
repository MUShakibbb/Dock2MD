"""
DD-404: `model_dataset.yaml`, one dedicated template from the input files to
the model-ready dataset (`dock2md export-dataset --config model_dataset.yaml`).
Docking comes from the file's own settings, a workflow YAML of the user's, or
a finished run; MD is none, simulate (pose 1 of the top-ranked compounds) or
finished runs. The workflow templates are not touched. Re-running carries on;
mixing two configurations' outputs is refused.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import shutil
from pathlib import Path

import pytest
import yaml

from dock2md import model_dataset_template as template_module
from dock2md.exceptions import EndToEndError, ModelDatasetError
from dock2md.model_dataset_template import (
    DEFAULT_RANKING, _md_setup_document, load_model_dataset_config,
    run_model_dataset, select_top_compounds,
)
from dock2md.workflow_config import load_workflow_config

TEMPLATES = Path(__file__).resolve().parents[2] / "src" / "dock2md" / "templates"
RECEPTOR = "ATOM      1 N    ASP A 123       0.000   0.000   0.000  1.00  0.00           N\n"


def _inputs(folder: Path) -> None:
    (folder / "receptor").mkdir(parents=True, exist_ok=True)
    (folder / "ligands").mkdir(exist_ok=True)
    (folder / "receptor" / "receptor.pdb").write_text(RECEPTOR)
    (folder / "ligands" / "library.sdf").write_text("\n")


def _template(tmp_path: Path, **changes) -> Path:
    """The shipped template, copied next to real input files, with
    `changes` ({"docking.use": "workflow", ...}) applied."""

    _inputs(tmp_path)
    document = yaml.safe_load((TEMPLATES / "model_dataset.yaml").read_text())
    for dotted, value in changes.items():
        node = document["model_dataset"]
        *parents, last = dotted.split(".")
        for key in parents:
            node = node[key]
        node[last] = value
    path = tmp_path / "model_dataset.yaml"
    path.write_text(yaml.safe_dump(document, sort_keys=False))
    return path


def _user_workflow(tmp_path: Path, **extra) -> Path:
    document = {
        "meta": {"schema_version": 2},
        "receptor": str(tmp_path / "receptor" / "receptor.pdb"),
        "ligands": str(tmp_path / "ligands" / "library.sdf"),
        "output": {"interactions_csv": "elsewhere/interactions.csv"},
        "docking": {"engine": "vina", "box": {"center": [0.0, 0.0, 0.0], "size": [20.0, 20.0, 20.0]}},
    }
    document.update(extra)
    path = tmp_path / "my_workflow.yaml"
    path.write_text(yaml.safe_dump(document))
    return path


def _workflow(plan):
    return load_workflow_config(template_module._write_workflow(plan))


def _finish_docking(workflow):
    from dock2md import __version__
    from dock2md.resume import RunProvenance, run_provenance_path

    csv = workflow.run_config.csv_output
    csv.parent.mkdir(parents=True, exist_ok=True)
    provenance = RunProvenance.capture(workflow.run_config, __version__)
    provenance.completed_at = "2026-10-18T00:00:00Z"
    provenance.write(run_provenance_path(csv))


@pytest.fixture
def exported(monkeypatch):
    """export_model_dataset replaced by a recorder; the export itself is DD-362's."""
    import dock2md.model_dataset as model_dataset

    calls = []

    def fake(interactions, output, **kwargs):
        calls.append({"interactions": interactions, "output": output, **kwargs})
        return "result"

    monkeypatch.setattr(model_dataset, "export_model_dataset", fake)
    return calls


SIMULATE = {"md_simulation.simulate.enabled": True}


def _switch_docking(option: str) -> dict:
    return {"docking.basic_settings.enabled": option == "basic_settings",
            f"docking.{option}.enabled": True}


# ---------------------------------------------------------------- the template

def test_the_shipped_template_reads_with_inputs_in_place_and_docks_from_its_settings(tmp_path):
    plan = load_model_dataset_config(_template(tmp_path))
    assert plan.docking_option == "basic_settings" and plan.md is None and plan.md_runs is None
    assert plan.output == tmp_path / "output"
    assert plan.dataset_output == tmp_path / "output" / "model_dataset"
    assert plan.dataset_options["pharmacophore"] is False
    document = plan.workflow_document
    assert document["receptor"] == str(tmp_path / "receptor" / "receptor.pdb")
    assert document["ranking"] == DEFAULT_RANKING
    assert document["output"]["interactions_csv"] == str(tmp_path / "output" / "interactions.csv")
    assert document["output"]["keep_ligand_structures"] is True
    assert "keep_complexes" not in document["output"]     # nothing extra without MD
    assert plan.notes == ()


def test_every_option_in_the_shipped_template_has_an_enabled_switch():
    body = yaml.safe_load((TEMPLATES / "model_dataset.yaml").read_text())["model_dataset"]
    for step in ("docking", "md_simulation"):
        for name, option in body[step].items():
            assert isinstance(option.get("enabled"), bool), f"{step}.{name}"
    assert [name for name, option in body["docking"].items() if option["enabled"]] == ["basic_settings"]
    assert not any(option["enabled"] for option in body["md_simulation"].values())


def test_the_docking_workflow_it_writes_is_a_valid_workflow(tmp_path):
    plan = load_model_dataset_config(_template(tmp_path, **SIMULATE))
    workflow = _workflow(plan)
    out = tmp_path / "output"
    assert workflow.run_config.csv_output == out / "interactions.csv"
    assert workflow.run_config.keep_complexes == out / "complexes"
    assert workflow.run_config.keep_ligand_structures == out / "ligands"
    assert workflow.final_ranking_csv == out / "final_ranking.csv"
    assert plan.md.output == out / "md" and (plan.md.top, plan.md.replicas) == (3, 3)


def test_the_workflow_templates_carry_no_dataset_sections():
    for name in ("workflow_standard.yaml",):
        document = yaml.safe_load((TEMPLATES / name).read_text())
        assert not {"md_simulation", "dataset_export", "model_dataset"} & set(document), name


def test_dataset_keys_are_the_export_dataset_flags_less_what_the_steps_name():
    from dock2md.export_dataset_config import KEYS

    assert set(template_module.DATASET_KEYS) == set(KEYS) - {"interactions", "output", "md_runs"}


@pytest.mark.parametrize("changes, match", [
    ({"docking.workflow_template.enabled": True}, "enable only one"),
    ({"docking.basic_settings.enabled": False}, "needs one of"),
    ({"docking.basic_settings.enabled": "yes"}, "true or false"),
    ({"docking.basic_settings.engin": "vina"}, "unknown key"),
    ({"docking.basic_settings.receptor": "nowhere.pdb"}, "does not exist"),
    ({"docking.basic_settings.box": None}, "box is required"),
    ({**_switch_docking("workflow_template"), "docking.workflow_template.file": None}, "file is not set"),
    ({**_switch_docking("finished_run"), "docking.finished_run.interactions": None}, "interactions is not set"),
    ({**SIMULATE, "md_simulation.finished_runs.enabled": True}, "enable only one"),
    ({**SIMULATE, "md_simulation.simulate.top": 0}, "at least 1"),
    ({**SIMULATE, "md_simulation.simulate.replicas": 2.5}, "whole number"),
    ({**SIMULATE, "md_simulation.simulate.on_failure": "retry"}, "stop or continue"),
    ({**SIMULATE, "md_simulation.simulate.md_setup": "x.yaml"}, "not one of the shipped"),
    ({**SIMULATE, "md_simulation.simulate.md_setup": "md_nonexistent.yaml"}, "not one of the shipped"),
    ({"md_simulation.finished_runs.enabled": True, "md_simulation.finished_runs.runs": None}, "runs is not set"),
    ({"dataset.pharmacophore": "yes"}, "true or false"),
    ({"dataset.md_runs": "x"}, "unknown key"),
])
def test_bad_values_are_refused(tmp_path, changes, match):
    with pytest.raises(ModelDatasetError, match=match):
        load_model_dataset_config(_template(tmp_path, **changes))


def test_simulating_a_finished_run_is_refused(tmp_path):
    (tmp_path / "old").mkdir()
    (tmp_path / "old" / "interactions.csv").write_text("")
    with pytest.raises(ModelDatasetError, match="finished_run docks nothing"):
        load_model_dataset_config(_template(tmp_path, **_switch_docking("finished_run"), **{
            "docking.finished_run.interactions": "old/interactions.csv"}, **SIMULATE))


def test_a_version_1_meta_is_refused(tmp_path):
    path = _template(tmp_path)
    document = yaml.safe_load(path.read_text())
    document["meta"]["version"] = 1
    path.write_text(yaml.safe_dump(document))
    with pytest.raises(ModelDatasetError, match="meta.version must be 2"):
        load_model_dataset_config(path)


# ---------------------------------------------------------------- workflow_template

def _with_user_workflow(tmp_path, workflow_path, **changes):
    return load_model_dataset_config(_template(tmp_path, **_switch_docking("workflow_template"), **{
        "docking.workflow_template.file": workflow_path.name}, **changes))


def test_a_user_workflow_gets_only_what_the_dataset_needs(tmp_path):
    _inputs(tmp_path)
    workflow_path = _user_workflow(tmp_path)
    before = workflow_path.read_text()
    plan = _with_user_workflow(tmp_path, workflow_path, **SIMULATE)
    document = plan.workflow_document
    assert document["docking"]["engine"] == "vina"           # the user's own settings stay
    assert document["ranking"] == DEFAULT_RANKING             # MD needs a ranking
    assert document["output"]["interactions_csv"] == str(tmp_path / "output" / "interactions.csv")
    assert document["output"]["keep_complexes"] is True
    assert any("no ranking section" in note for note in plan.notes)
    assert any("output.interactions_csv" in note for note in plan.notes)
    assert workflow_path.read_text() == before               # the user's file is not edited
    _workflow(plan)                                           # and the result loads


def test_a_user_workflow_without_md_is_not_given_a_ranking(tmp_path):
    _inputs(tmp_path)
    plan = _with_user_workflow(tmp_path, _user_workflow(tmp_path))
    assert "ranking" not in plan.workflow_document
    assert "final_ranking_csv" not in plan.workflow_document["output"]
    assert "keep_complexes" not in plan.workflow_document["output"]


def test_a_user_workflow_that_switches_ranking_off_is_refused_with_md(tmp_path):
    _inputs(tmp_path)
    workflow_path = _user_workflow(tmp_path, ranking={**DEFAULT_RANKING, "enabled": False})
    with pytest.raises(ModelDatasetError, match="switches ranking off"):
        _with_user_workflow(tmp_path, workflow_path, **SIMULATE)


@pytest.mark.parametrize("output", [{"keep_complexes": False}, {"keep_complexes": "elsewhere"},
                                    {"keep_ligand_structures": False}])
def test_retention_md_needs_is_switched_on_and_said(tmp_path, output):
    """Keeping files changes no result, so with MD it is turned on (as
    workflow_standard.yaml ships keep_complexes: false), never refused."""
    _inputs(tmp_path)
    workflow_path = _user_workflow(tmp_path, output={"interactions_csv": "x.csv", **output})
    plan = _with_user_workflow(tmp_path, workflow_path, **SIMULATE)
    key = next(iter(output))
    assert plan.workflow_document["output"][key] is True
    assert any(f"output.{key}" in note and "now true" in note for note in plan.notes)


def test_the_shipped_advanced_workflow_works_with_md(tmp_path):
    _inputs(tmp_path)
    document = yaml.safe_load((TEMPLATES / "workflow_standard.yaml").read_text())
    assert document["output"]["keep_complexes"] is False      # why the rule above exists
    copy_path = tmp_path / "workflow.yaml"
    copy_path.write_text(yaml.safe_dump(document))
    plan = _with_user_workflow(tmp_path, copy_path, **SIMULATE)
    assert plan.workflow_document["output"]["keep_complexes"] is True


# ---------------------------------------------------------------- the MD template

def test_md_standard_without_a_copy_is_the_shipped_one_and_said(tmp_path):
    plan = load_model_dataset_config(_template(tmp_path, **SIMULATE))
    assert plan.md.shipped and plan.md.md_setup.name == "md_standard.yaml"
    assert any("shipped md_standard.yaml" in note for note in plan.notes)


def test_another_md_template_can_be_named(tmp_path):
    plan = load_model_dataset_config(_template(tmp_path, **SIMULATE, **{
        "md_simulation.simulate.md_setup": "md_charmm.yaml"}))
    assert plan.md.shipped and plan.md.md_setup.name == "md_charmm.yaml"


def test_a_broken_md_template_is_reported_before_any_docking(tmp_path):
    (tmp_path / "my_md.yaml").write_text("execution: [1, 2\n")
    with pytest.raises(ModelDatasetError, match="not valid YAML"):
        load_model_dataset_config(_template(tmp_path, **SIMULATE, **{
            "md_simulation.simulate.md_setup": "my_md.yaml"}))


# ---------------------------------------------------------------- running

def test_docking_runs_once_and_a_rerun_carries_on(tmp_path, monkeypatch, exported, capsys):
    plan = load_model_dataset_config(_template(tmp_path, **SIMULATE))
    calls = []
    monkeypatch.setattr(template_module, "run_md_on_top_compounds",
                        lambda wf, md, actives=None: calls.append("md") or md.output / "runs")

    def dock(workflow):
        calls.append("dock")
        _finish_docking(workflow)

    run_model_dataset(plan, run_docking=dock)
    run_model_dataset(plan, run_docking=dock)
    assert calls == ["dock", "md", "md"]
    assert exported[-1]["md_runs"] == tmp_path / "output" / "md" / "runs"
    assert exported[-1]["output"] == tmp_path / "output" / "model_dataset"
    assert exported[-1]["overwrite"] is True and exported[-1]["config_file"] == plan.source
    assert (tmp_path / "output" / "docking_workflow.yaml").is_file()
    assert "Note: md_simulation.simulate.md_setup" in capsys.readouterr().out


def test_changed_docking_settings_do_not_reuse_the_old_docking(tmp_path, exported):
    run_model_dataset(load_model_dataset_config(_template(tmp_path)), run_docking=_finish_docking)
    changed = load_model_dataset_config(_template(tmp_path, **{
        "docking.basic_settings.exhaustiveness": 16}))
    with pytest.raises(EndToEndError, match="different docking configuration"):
        run_model_dataset(changed, run_docking=lambda wf: None)


def test_dataset_settings_alone_do_not_force_a_new_docking(tmp_path, exported):
    run_model_dataset(load_model_dataset_config(_template(tmp_path)), run_docking=_finish_docking)
    docked = []
    changed = load_model_dataset_config(_template(tmp_path, **{"dataset.pharmacophore_max_enabled": 3}))
    run_model_dataset(changed, run_docking=lambda wf: docked.append(1))
    assert docked == [] and exported[-1]["pharmacophore_max_enabled"] == 3


def test_a_finished_run_made_without_this_file_is_not_silently_adopted(tmp_path, exported):
    plan = load_model_dataset_config(_template(tmp_path))
    _finish_docking(_workflow(plan))
    with pytest.raises(EndToEndError, match="did not record"):
        run_model_dataset(plan, run_docking=lambda wf: None)


def test_md_from_an_earlier_docking_blocks_a_new_docking(tmp_path, exported):
    plan = load_model_dataset_config(_template(tmp_path, **SIMULATE))
    plan.md.output.mkdir(parents=True)
    (plan.md.output / "md_batch.yaml").write_text("{}\n")
    docked = []
    with pytest.raises(EndToEndError, match="earlier docking"):
        run_model_dataset(plan, run_docking=lambda wf: docked.append(1))
    assert docked == []


def test_a_finished_run_and_finished_md_are_exported_without_docking(tmp_path, exported):
    (tmp_path / "old" / "md_runs").mkdir(parents=True)
    (tmp_path / "old" / "interactions.csv").write_text("")
    plan = load_model_dataset_config(_template(tmp_path, **_switch_docking("finished_run"), **{
        "docking.finished_run.interactions": "old/interactions.csv",
        "md_simulation.finished_runs.enabled": True, "md_simulation.finished_runs.runs": "old/md_runs",
    }))
    run_model_dataset(plan, run_docking=lambda wf: pytest.fail("nothing is docked"))
    assert exported[0]["interactions"] == tmp_path / "old" / "interactions.csv"
    assert exported[0]["md_runs"] == tmp_path / "old" / "md_runs"
    assert not (tmp_path / "output" / "docking_workflow.yaml").exists()


# ---------------------------------------------------------------- selection and MD batch

def test_top_compounds_follow_final_rank_and_skip_unranked_and_reference(tmp_path):
    path = tmp_path / "final_ranking.csv"
    path.write_text(
        "final_rank,compound_id,representative_pose,is_reference_compound\n"
        "2,B,1,false\n,X,1,false\n1,A,1,false\n3,REF,1,true\n4,C,2,false\n"
    )
    assert [row["compound_id"] for row in select_top_compounds(path, 3)] == ["A", "B", "C"]
    assert [row["compound_id"] for row in select_top_compounds(path, 1)] == ["A"]


def _docked_files(workflow, identifiers):
    from dock2md.interaction_dataset import InteractionDatasetWriter, ProcessingSummaryRecord
    from dock2md.run_engine.file_stems import assign_file_stems

    out = workflow.run_config.csv_output.parent
    (out / "complexes").mkdir(parents=True, exist_ok=True)
    (out / "ligands").mkdir(exist_ok=True)
    stems = assign_file_stems(identifiers)
    with InteractionDatasetWriter(workflow.run_config.csv_output) as writer:
        for index, (name, stem) in enumerate(zip(identifiers, stems)):
            writer.write_summary(ProcessingSummaryRecord(
                identifier=name, pose=1, cid=None, ligand_source="test", status="ok",
                interaction_count=1, chemistry_basis="test", candidate_index=index,
            ))
            (out / "complexes" / f"{stem}_pose1_complex.pdb").write_text(f"REMARK {name}\n")
            (out / "ligands" / f"{stem}.sdf").write_text(f"{name}\n")
    ranking = "final_rank,compound_id,representative_pose,is_reference_compound\n" + "".join(
        f"{i},{name},1,false\n" for i, name in enumerate(identifiers, 1))
    workflow.final_ranking_csv.write_text(ranking)




def _simulating(tmp_path, top=2, **changes):
    plan = load_model_dataset_config(_template(tmp_path, **SIMULATE, **{
        "md_simulation.simulate.top": top}, **changes))
    return plan, _workflow(plan)


@pytest.fixture
def no_md_batch(monkeypatch):
    import dock2md.md_batch_config as batch_config
    import dock2md.md_batch_orchestrator as orchestrator

    ran = []
    monkeypatch.setattr(batch_config, "load_batch_spec", lambda path: path)
    monkeypatch.setattr(orchestrator, "run_md_batch", lambda spec: ran.append(spec))
    return ran


def test_a_copy_next_to_the_file_is_used_and_its_replicas_replaced_and_said(tmp_path):
    shutil.copy(TEMPLATES / "md_standard.yaml", tmp_path / "md_standard.yaml")
    plan = load_model_dataset_config(_template(tmp_path, **SIMULATE))
    assert not plan.md.shipped and plan.md.md_setup == tmp_path / "md_standard.yaml"
    assert any("replicas: 3 runs per compound replace the MD template's execution.replicas: 1" in note
               for note in plan.notes)
    document = _md_setup_document(plan.md)
    shipped = yaml.safe_load((TEMPLATES / "md_standard.yaml").read_text())
    assert document["execution"]["replicas"] == 1             # DD-406: one run per replica
    # the science is the MD template's own
    assert document["protocol"]["production_length_ns"] == shipped["protocol"]["production_length_ns"]
    assert document["force_field"] == shipped["force_field"]
    assert "input" not in document


def _names(plan):
    batch = yaml.safe_load((plan.md.output / "md_batch.yaml").read_text())
    return [entry["name"] for entry in batch["multiple_simulations"]["simulations"]]


def _state(plan):
    import json

    return json.loads((plan.md.output / template_module.MD_STATE_FILE).read_text())


def test_md_batch_runs_one_md_run_per_replica_of_pose_1_of_the_top_compounds(tmp_path, no_md_batch):
    plan, workflow = _simulating(tmp_path)
    _docked_files(workflow, ["A", "B", "C"])

    md_dir = tmp_path / "output" / "md"
    runs = template_module.run_md_on_top_compounds(workflow, plan.md)
    # replica-major, so more replicas only append runs (batch items resume by position)
    assert _names(plan) == ["A_replica_01", "B_replica_01", "A_replica_02", "B_replica_02",
                            "A_replica_03", "B_replica_03"]
    batch = yaml.safe_load((md_dir / "md_batch.yaml").read_text())
    assert batch["resume"] is True and runs == md_dir / "runs"
    seeds = _state(plan)["seeds"]
    assert set(seeds) == {"A", "B"} and all(len(set(s)) == 3 for s in seeds.values())
    setup = yaml.safe_load((md_dir / "setups" / "run_004.yaml").read_text())
    assert setup["execution"]["replicas"] == 1
    assert setup["protocol"]["seed"] == seeds["B"][1]
    # md batch checks each setup as a complete `md run` file: it names a real system.
    assert list(setup["input"]) == ["complex"]
    assert Path(setup["input"]["complex"]["file"]).as_posix().endswith("complexes/B_pose1_complex.pdb")
    assert Path(setup["input"]["complex"]["reference"]).as_posix().endswith("ligands/B.sdf")
    assert setup["input"]["complex"]["identifier"] == "B"
    shared = yaml.safe_load((md_dir / "md_setup.yaml").read_text())
    assert "input" not in shared and shared["execution"]["replicas"] == 1
    assert no_md_batch == [md_dir / "md_batch.yaml"]

    # Same settings again: the same runs and seeds, resumed.
    template_module.run_md_on_top_compounds(workflow, plan.md)
    assert _state(plan)["seeds"] == seeds
    # A different top-N: refused.
    workflow.final_ranking_csv.write_text(
        "final_rank,compound_id,representative_pose,is_reference_compound\n1,C,1,false\n2,A,1,false\n")
    with pytest.raises(EndToEndError, match="different set"):
        template_module.run_md_on_top_compounds(workflow, plan.md)


def test_more_replicas_add_runs_and_keep_the_finished_ones(tmp_path, no_md_batch, capsys):
    """DD-406: raising replicas appends runs; the finished ones keep their
    position, their setup file and their recorded seed."""
    plan, workflow = _simulating(tmp_path, **{"md_simulation.simulate.replicas": 2})
    _docked_files(workflow, ["A", "B"])
    template_module.run_md_on_top_compounds(workflow, plan.md)
    before_names, before_seeds = _names(plan), _state(plan)["seeds"]
    before_setup = (plan.md.output / "setups" / "run_003.yaml").read_text()

    more, _ = _simulating(tmp_path, **{"md_simulation.simulate.replicas": 3})
    template_module.run_md_on_top_compounds(workflow, more.md)
    assert _names(more)[:4] == before_names and _names(more)[4:] == ["A_replica_03", "B_replica_03"]
    seeds = _state(more)["seeds"]
    assert {k: v[:2] for k, v in seeds.items()} == before_seeds
    assert all(len(set(v)) == 3 for v in seeds.values())
    assert (plan.md.output / "setups" / "run_003.yaml").read_text() == before_setup
    assert "Adding 2 MD run(s) to the 4" in capsys.readouterr().out


def test_fewer_replicas_than_the_runs_on_disk_are_refused(tmp_path, no_md_batch):
    plan, workflow = _simulating(tmp_path)
    _docked_files(workflow, ["A", "B"])
    template_module.run_md_on_top_compounds(workflow, plan.md)
    fewer, _ = _simulating(tmp_path, **{"md_simulation.simulate.replicas": 2})
    with pytest.raises(EndToEndError, match="fewer replicas than the runs on disk"):
        template_module.run_md_on_top_compounds(workflow, fewer.md)


def test_changed_md_settings_do_not_reuse_finished_runs(tmp_path, no_md_batch):
    """Finished runs are skipped on resume, so a longer production into the
    same folder would silently keep the old runs."""
    plan, workflow = _simulating(tmp_path)
    _docked_files(workflow, ["A", "B"])
    template_module.run_md_on_top_compounds(workflow, plan.md)

    shutil.copy(TEMPLATES / "md_standard.yaml", tmp_path / "md_standard.yaml")
    text = (tmp_path / "md_standard.yaml").read_text()
    (tmp_path / "md_standard.yaml").write_text(
        text.replace("production_length_ns: 10.0", "production_length_ns: 50.0", 1))
    longer, _ = _simulating(tmp_path)
    with pytest.raises(EndToEndError, match="other MD settings"):
        template_module.run_md_on_top_compounds(workflow, longer.md)


def test_md_runs_this_file_did_not_record_are_not_adopted(tmp_path, no_md_batch):
    plan, workflow = _simulating(tmp_path)
    _docked_files(workflow, ["A", "B"])
    template_module.run_md_on_top_compounds(workflow, plan.md)
    (plan.md.output / template_module.MD_STATE_FILE).unlink()
    with pytest.raises(EndToEndError, match="without the record of their settings and seeds"):
        template_module.run_md_on_top_compounds(workflow, plan.md)


def test_runs_in_the_earlier_one_run_per_compound_layout_are_refused(tmp_path, no_md_batch):
    """DD-404's first layout ran every replica inside one `md run`; it cannot
    be added to, so it is refused, not mixed."""
    import json

    plan, workflow = _simulating(tmp_path)
    _docked_files(workflow, ["A", "B"])
    plan.md.output.mkdir(parents=True)
    (plan.md.output / "md_batch.yaml").write_text(yaml.safe_dump(
        {"multiple_ligands": {"enabled": True, "ligands": []}}))
    (plan.md.output / template_module.MD_STATE_FILE).write_text(json.dumps(
        {"md_settings_digest": template_module.md_settings_digest(plan.md)}))
    with pytest.raises(EndToEndError, match="earlier Dock2MD"):
        template_module.run_md_on_top_compounds(workflow, plan.md)


def test_a_seed_the_md_template_declares_gives_replica_k_seed_plus_k_minus_1(tmp_path, no_md_batch):
    shutil.copy(TEMPLATES / "md_standard.yaml", tmp_path / "md_standard.yaml")
    text = (tmp_path / "md_standard.yaml").read_text()
    assert "  # seed: 42" in text
    (tmp_path / "md_standard.yaml").write_text(text.replace("  # seed: 42", "  seed: 42", 1))
    plan, workflow = _simulating(tmp_path)
    _docked_files(workflow, ["A", "B"])
    template_module.run_md_on_top_compounds(workflow, plan.md)
    assert _state(plan)["seeds"] == {"A": [42, 43, 44], "B": [42, 43, 44]}


def test_a_top_compound_without_a_kept_pose_1_is_refused(tmp_path):
    plan, workflow = _simulating(tmp_path)
    _docked_files(workflow, ["A", "B"])
    (workflow.run_config.csv_output.parent / "complexes" / "B_pose1_complex.pdb").unlink()
    with pytest.raises(EndToEndError, match=r"\['B'\]"):
        template_module.run_md_on_top_compounds(workflow, plan.md)


# ---------------------------------------------------------------- CLI

def test_the_cli_runs_a_model_dataset_file_and_refuses_dataset_flags_with_it(tmp_path, monkeypatch, capsys):
    from dock2md.cli import CLI

    path = _template(tmp_path)
    cli = CLI()
    args = cli.parser.parse_args(["export-dataset", "--config", str(path), "-o", "x"])
    with pytest.raises(ModelDatasetError, match="--output"):
        cli._run_export_dataset(args)

    import dock2md.model_dataset_template as module

    class _Result:
        output_directory, compounds, in_matrix, features, labelled, points = "d", 1, 1, 2, None, 3
        md_simulated, pharmacophore_features = None, None
        files = {"card": Path("DATASET_CARD.md")}

    seen = []
    monkeypatch.setattr(module, "run_model_dataset",
                        lambda plan, overwrite: seen.append((plan.source, overwrite)) or _Result())
    args = cli.parser.parse_args(["export-dataset", "--config", str(path), "--overwrite"])
    assert cli._run_export_dataset(args) == 0
    assert seen == [(path, True)]
    assert "feature columns:      2" in capsys.readouterr().out     # the same summary as version 1


def test_workflow_run_has_no_dataset_sections_any_more(tmp_path):
    from dock2md.workflow_config import WorkflowConfigError

    _inputs(tmp_path)
    path = _user_workflow(tmp_path, dataset_export={"enabled": True})
    with pytest.raises(WorkflowConfigError, match="dataset_export"):
        load_workflow_config(path)


# ---------------------------------------------------------------- second review

def test_md_with_activity_labels_simulates_the_top_ranked_actives(tmp_path, no_md_batch, capsys):
    """The pharmacophore is built from the actives, so MD annotates those, not
    a well-docked inactive (DD-404, second review)."""
    (tmp_path / "actives.csv").write_text("molecule_chembl_id\nB\nC\n")
    (tmp_path / "inactives.csv").write_text("molecule_chembl_id\nA\n")
    plan, workflow = _simulating(tmp_path, top=3, **{
        "dataset.actives": "actives.csv", "dataset.inactives": "inactives.csv"})
    _docked_files(workflow, ["A", "B", "C", "D"])          # A ranks first but is inactive
    actives = template_module._actives(plan)
    assert actives == {"B", "C"}
    template_module.run_md_on_top_compounds(workflow, plan.md, actives)
    assert [name.split("_replica_")[0] for name in _names(plan)] == ["B", "C"] * 3
    out = capsys.readouterr().out
    assert "Only 2 ranked compound(s) are labelled active" in out
    assert "top-ranked active(s), 3 replica(s) each: B, C" in out


def test_md_with_labels_but_no_ranked_active_is_refused(tmp_path, no_md_batch):
    (tmp_path / "actives.csv").write_text("molecule_chembl_id\nZ\n")
    plan, workflow = _simulating(tmp_path, **{"dataset.actives": "actives.csv"})
    _docked_files(workflow, ["A", "B"])
    with pytest.raises(EndToEndError, match="labelled active"):
        template_module.run_md_on_top_compounds(workflow, plan.md, template_module._actives(plan))


def test_without_labels_md_takes_the_top_ranked_compounds(tmp_path):
    plan = load_model_dataset_config(_template(tmp_path, **SIMULATE))
    assert template_module._actives(plan) is None


def test_the_template_box_starts_from_the_receptor_s_own_ligand():
    box = yaml.safe_load((TEMPLATES / "model_dataset.yaml").read_text())[
        "model_dataset"]["docking"]["basic_settings"]["box"]
    assert box == {"autobox_receptor": {"enabled": True}}


def test_a_workflow_run_from_another_folder_says_where_its_paths_are_read(tmp_path, monkeypatch):
    _inputs(tmp_path)
    workflow_path = _user_workflow(tmp_path)
    elsewhere = tmp_path / "elsewhere"
    elsewhere.mkdir()
    monkeypatch.chdir(elsewhere)
    plan = _with_user_workflow(tmp_path, workflow_path)
    assert any("read from the folder you run in" in note for note in plan.notes)
    monkeypatch.chdir(tmp_path)
    plan = _with_user_workflow(tmp_path, workflow_path)
    assert not any("read from the folder you run in" in note for note in plan.notes)


def test_write_template_copies_the_shipped_file(tmp_path, capsys):
    from dock2md.cli import CLI

    target = tmp_path / "project" / "model_dataset.yaml"
    cli = CLI()
    assert cli._run_export_dataset(cli.parser.parse_args(
        ["export-dataset", "--write-template", str(target)])) == 0
    assert target.read_text() == (TEMPLATES / "model_dataset.yaml").read_text()
    assert "--config" in capsys.readouterr().out
    with pytest.raises(ModelDatasetError, match="already exists"):
        cli._run_export_dataset(cli.parser.parse_args(["export-dataset", "--write-template", str(target)]))
    assert cli._run_export_dataset(cli.parser.parse_args(
        ["export-dataset", "--write-template", str(target), "--overwrite"])) == 0


def test_validate_config_checks_a_model_dataset_file_with_its_own_loader(tmp_path):
    from dock2md.validate_config import validate_config_file

    kind, report = validate_config_file(_template(tmp_path, **SIMULATE))
    assert kind == "model-dataset" and report.ok
    assert any("shipped md_standard.yaml" in warning for warning in report.warnings)
    kind, report = validate_config_file(_template(tmp_path, **{"docking.basic_settings.receptor": "no.pdb"}))
    assert kind == "model-dataset" and not report.ok and "does not exist" in report.errors[0]


def test_scaffold_column_and_its_rules():
    from dock2md.model_dataset import COMPOUND_FIELDNAMES, _murcko_scaffold

    # md_simulated: DD-407; representative: DD-421
    assert COMPOUND_FIELDNAMES[-3:] == ("murcko_scaffold", "md_simulated", "representative")
    assert _murcko_scaffold("CCOc1ccc(CC(=O)O)cc1") == "c1ccccc1"
    assert _murcko_scaffold("CCCC") == ""                 # no ring
    assert _murcko_scaffold("") == "" and _murcko_scaffold("not a smiles") == ""


def test_cutoffs_are_read_from_the_chembl_provenance_and_stated(tmp_path):
    import json

    from dock2md.model_dataset import _cutoff_bullet, _potency_cutoffs

    actives = tmp_path / "CHEMBL220_chembl_metadata.csv"
    inactives = tmp_path / "CHEMBL220_chembl_inactives_metadata.csv"
    assert _potency_cutoffs(actives, inactives) is None
    (tmp_path / "CHEMBL220_chembl_provenance.json").write_text(json.dumps({
        "threshold_value": 1000.0, "threshold_unit": "nM",
        "inactivity": {"threshold_value": 10000.0, "threshold_unit": "nM"}}))
    cutoffs = _potency_cutoffs(None, inactives)
    assert cutoffs == {"source": "CHEMBL220_chembl_provenance.json",
                       "active": "<= 1000 nM", "inactive": ">= 10000 nM"}
    bullet = _cutoff_bullet(cutoffs)
    assert "active at <= 1000 nM" in bullet and "inactive at >= 10000 nM" in bullet
    assert "grey zone" in bullet
    assert "chembl.yaml" in _cutoff_bullet(None)            # no record: still said, generically
    # both active rules apply together (round-3 real check: CHEMBL220, pChEMBL >= 8.5)
    both = _cutoff_bullet({**cutoffs, "active_pchembl_minimum": 8.5})
    assert "active at <= 1000 nM and with pChEMBL >= 8.5, inactive at >= 10000 nM" in both


# ---------------------------------------------------------------- DD-406 review

def test_setup_files_are_named_by_position_not_by_compound_id(tmp_path, no_md_batch):
    """An id with `/`, or two ids differing only in case, must not become file
    names: the first crashed after docking, the second collides on a
    case-insensitive output folder (DD-406 review)."""
    plan, workflow = _simulating(tmp_path, top=2, **{"md_simulation.simulate.replicas": 1})
    _docked_files(workflow, ["ABC", "abc"])
    template_module.run_md_on_top_compounds(workflow, plan.md)
    setups = sorted(p.name for p in (plan.md.output / "setups").iterdir())
    assert setups == ["run_001.yaml", "run_002.yaml"]
    named = [yaml.safe_load((plan.md.output / "setups" / name).read_text())["input"]["complex"]["identifier"]
             for name in setups]
    assert named == ["ABC", "abc"]


def test_the_same_compounds_in_another_order_are_refused(tmp_path, no_md_batch):
    plan, workflow = _simulating(tmp_path)
    _docked_files(workflow, ["A", "B"])
    template_module.run_md_on_top_compounds(workflow, plan.md)
    workflow.final_ranking_csv.write_text(
        "final_rank,compound_id,representative_pose,is_reference_compound\n1,B,1,false\n2,A,1,false\n")
    with pytest.raises(EndToEndError, match="another order"):
        template_module.run_md_on_top_compounds(workflow, plan.md)


def test_run_folders_without_a_batch_record_are_refused(tmp_path, no_md_batch):
    plan, workflow = _simulating(tmp_path)
    _docked_files(workflow, ["A", "B"])
    template_module.run_md_on_top_compounds(workflow, plan.md)
    (plan.md.output / "runs" / "item_01").mkdir(parents=True)
    (plan.md.output / "md_batch.yaml").unlink()
    with pytest.raises(EndToEndError, match="no md_batch.yaml"):
        template_module.run_md_on_top_compounds(workflow, plan.md)


def _template_with_seed(tmp_path, seed_line):
    shutil.copy(TEMPLATES / "md_standard.yaml", tmp_path / "md_standard.yaml")
    text = (tmp_path / "md_standard.yaml").read_text()
    (tmp_path / "md_standard.yaml").write_text(text.replace("  # seed: 42", f"  {seed_line}", 1))


def test_a_declared_seed_of_minus_1_means_drawn_and_recorded(tmp_path, no_md_batch):
    _template_with_seed(tmp_path, "seed: -1")
    plan, workflow = _simulating(tmp_path)
    _docked_files(workflow, ["A", "B"])
    template_module.run_md_on_top_compounds(workflow, plan.md)
    seeds = _state(plan)["seeds"]
    assert all(len(set(v)) == 3 and min(v) >= 1 for v in seeds.values())


def test_a_declared_seed_that_would_overflow_is_refused_at_load(tmp_path):
    _template_with_seed(tmp_path, f"seed: {2**31 - 3}")
    with pytest.raises(ModelDatasetError, match="above GROMACS's limit"):
        load_model_dataset_config(_template(tmp_path, **SIMULATE))
