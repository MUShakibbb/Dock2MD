"""Messages and wording from the 0.5.0 fresh-install review that were still open after #577-#579 (F11, F14, beginner)."""

from __future__ import annotations

import pytest

from dock2md.exceptions import DockingRunnerError
from dock2md.workflow_config.types import WorkflowConfigError
from dock2md.reference_box import require_box_encloses_receptor
from dock2md.docking_runner import DockingBox
from dock2md.workflow_config.ranking import _check_metric_count


def test_a_misspelt_metric_is_reported_as_unknown_not_as_a_count_problem():
    with pytest.raises(WorkflowConfigError, match="Unknown ranking metric 'nonsense_metric'"):
        _check_metric_count("lexicographic", ("nonsense_metric",), ())


def test_a_known_metric_with_a_multi_metric_strategy_still_gets_the_count_message():
    with pytest.raises(WorkflowConfigError, match="combines two or more metrics"):
        _check_metric_count("lexicographic", ("docking_score",), ())


def _far_receptor(tmp_path):
    pdb = tmp_path / "r.pdb"
    pdb.write_text("".join(
        f"ATOM  {i + 1:5d}  C   ALA A{i + 1:4d}    {50.0 + i:8.3f}{50.0:8.3f}{50.0:8.3f}  1.00  0.00           C\n"
        for i in range(40)
    ))
    return pdb


def test_an_explicit_box_center_that_misses_the_receptor_is_not_told_about_a_reference_ligand(tmp_path):
    with pytest.raises(DockingRunnerError) as raised:
        require_box_encloses_receptor(
            DockingBox(center=(0.0, 0.0, 0.0), size=(10.0, 10.0, 10.0)), _far_receptor(tmp_path),
            source="an explicit box center/size",
        )
    text = str(raised.value) + " " + str(getattr(raised.value, "fix_suggestion", ""))
    assert "box-center" in text
    assert "reference ligand must carry" not in text


def test_the_autodock4_banner_is_reduced_to_its_first_line(monkeypatch):
    from dock2md import autodock4_runner
    from dock2md.autodock4_runner import AutoDock4Runner

    monkeypatch.setattr(autodock4_runner, "resolve_binary", lambda *a, **k: "autodock4")
    monkeypatch.setattr(
        autodock4_runner, "probe_binary_version",
        lambda path: "AutoDock 4.2.6 | compiled with -O3 | NUM_ENERGY_EVALS 2500000",
    )
    runner = AutoDock4Runner.__new__(AutoDock4Runner)
    runner._autodock4_bin_override = None
    assert runner.get_version_info() == "AutoDock 4.2.6"


def test_the_minimal_template_does_not_point_at_a_file_init_does_not_create():
    from importlib import resources

    text = (resources.files("dock2md") / "templates" / "workflow_minimal.yaml").read_text()
    assert "see workflow_standard.yaml" not in text


def test_doctor_names_the_conda_forge_package_for_vina_and_smina():
    from dock2md.cli import doctor

    hints = {entry[2]: entry[3] for entry in doctor._CHECKS if entry[1] == "binary"}
    assert "conda install -c conda-forge vina" in hints["vina"]
    assert "conda install -c conda-forge smina" in hints["smina"]


def test_a_bad_smiles_names_the_row_and_leaves_rdkits_own_line_off_stderr(capfd):
    from dock2md.ligand_preparer import LigandCandidate, LigandPreparationError, LigandPreparer

    pytest.importorskip("rdkit")
    from rdkit import Chem

    candidate = LigandCandidate(
        identifier="nonsense", id_source="user_supplied", original_format="smiles",
        smiles="this is not a molecule", source_table_path="ligands.csv", source_row_number=7,
    )
    preparer = LigandPreparer.__new__(LigandPreparer)
    with pytest.raises(LigandPreparationError, match="invalid SMILES"):
        preparer._parse_smiles(candidate, Chem)
    assert "SMILES Parse Error" not in capfd.readouterr().err
