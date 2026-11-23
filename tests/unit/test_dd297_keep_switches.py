"""
DD-297: every kind of retained output is an independent switch, in the YAML
and on the command line, and `ligands/` follows poses and complexes unless it
is turned off on purpose.

Generation stays temporary-first: structures are made in a temp workspace and
used; they are saved only if their switch is on (the workspace-lifecycle tests
are in test_dd294_retention_roles.py).
"""

from __future__ import annotations

import logging
from pathlib import Path

import pytest
import yaml

from dock2md.cli import CLI
from dock2md.workflow_config import load_workflow_config


@pytest.fixture
def receptor(tmp_path):
    path = tmp_path / "receptor.pdb"
    path.write_text("ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00  0.00           C\nEND\n")
    return path


def _config(tmp_path, receptor, output_extra=None, cli_overrides=None):
    doc = {
        "receptor": str(receptor), "ligands": "library.sdf",
        "output": dict({"interactions_csv": "results/interactions.csv"}, **(output_extra or {})),
        "docking": {"engine": "vina", "box": {"center": [0, 0, 0], "size": [10, 10, 10]}},
    }
    path = tmp_path / "wf.yaml"
    path.write_text(yaml.safe_dump(doc))
    return load_workflow_config(path, cli_overrides=cli_overrides or {}).run_config


# --- the four folders -----------------------------------------------------------


def test_true_derives_one_folder_per_kind_beside_the_results(tmp_path, receptor):
    c = _config(tmp_path, receptor, {
        "keep_complexes": True, "keep_raw_docking_output": True,
        "keep_ligand_structures": True, "keep_prepared_inputs": True,
    })
    assert c.keep_complexes == Path("results/complexes")
    assert c.keep_raw_docking_output == Path("results/poses")
    assert c.keep_ligand_structures == Path("results/ligands")
    assert c.keep_prepared_inputs == Path("results/docking_inputs")


def test_nothing_is_kept_by_default(tmp_path, receptor):
    c = _config(tmp_path, receptor)
    assert (c.keep_complexes, c.keep_raw_docking_output, c.keep_ligand_structures,
            c.keep_prepared_inputs) == (None, None, None, None)


@pytest.mark.parametrize("key,field", [
    ("keep_complexes", "keep_complexes"), ("keep_raw_docking_output", "keep_raw_docking_output"),
    ("keep_ligand_structures", "keep_ligand_structures"), ("keep_prepared_inputs", "keep_prepared_inputs"),
])
def test_each_kind_can_be_kept_on_its_own(tmp_path, receptor, key, field):
    c = _config(tmp_path, receptor, {key: True})
    assert getattr(c, field) is not None
    others = {"keep_complexes", "keep_raw_docking_output", "keep_ligand_structures",
              "keep_prepared_inputs"} - {field}
    # ...apart from ligands/, which follows poses and complexes (below)
    if field in ("keep_complexes", "keep_raw_docking_output"):
        others -= {"keep_ligand_structures"}
    assert all(getattr(c, o) is None for o in others)


# --- ligands/ follows poses and complexes -----------------------------------------


@pytest.mark.parametrize("key", ["keep_complexes", "keep_raw_docking_output"])
def test_ligand_structures_are_kept_by_default_when_poses_or_complexes_are(tmp_path, receptor, key):
    # A PDBQT pose has no bond orders; without the SDF it cannot be re-analysed.
    c = _config(tmp_path, receptor, {key: True})
    assert c.keep_ligand_structures == Path("results/ligands")


def test_docking_inputs_alone_do_not_pull_in_ligand_structures(tmp_path, receptor):
    assert _config(tmp_path, receptor, {"keep_prepared_inputs": True}).keep_ligand_structures is None


def test_an_explicit_off_is_honoured_and_warns_once_that_poses_cannot_be_reanalysed(
    tmp_path, receptor, caplog,
):
    with caplog.at_level(logging.WARNING):
        c = _config(tmp_path, receptor, {"keep_raw_docking_output": True, "keep_ligand_structures": False})
    assert c.keep_ligand_structures is None
    warnings = [r.getMessage() for r in caplog.records if "keep_ligand_structures" in r.getMessage()]
    assert len(warnings) == 1 and "poses" in warnings[0] and "cannot be re-analysed" in warnings[0]


def test_an_explicit_off_with_nothing_else_kept_is_silent(tmp_path, receptor, caplog):
    with caplog.at_level(logging.WARNING):
        _config(tmp_path, receptor, {"keep_ligand_structures": False})
    assert not [r for r in caplog.records if "keep_ligand_structures" in r.getMessage()]


def test_an_explicit_path_for_ligands_is_used_as_given(tmp_path, receptor):
    c = _config(tmp_path, receptor, {"keep_raw_docking_output": True, "keep_ligand_structures": "mine/sdfs"})
    assert c.keep_ligand_structures == Path("mine/sdfs")


# --- the command line can turn things off as well as on --------------------------


def _parse_run(argv):
    return CLI().parser.parse_args(["run", "-r", "r.pdb", "--ligands", "l.sdf", "-o", "results/i.csv",
                                    "--score-threshold", "-7"] + argv)


@pytest.mark.parametrize("on,off,dest", [
    ("--keep-complexes", "--no-keep-complexes", "keep_complexes"),
    ("--keep-raw-docking-output", "--no-keep-raw-docking-output", "keep_raw_docking_output"),
    ("--keep-ligand-structures", "--no-keep-ligand-structures", "keep_ligand_structures"),
    ("--keep-prepared-inputs", "--no-keep-prepared-inputs", "keep_prepared_inputs"),
])
def test_every_kind_has_an_on_flag_and_an_off_flag(on, off, dest):
    assert getattr(_parse_run([]), dest) is None
    assert getattr(_parse_run([on]), dest) is True
    assert getattr(_parse_run([on, "some/dir"]), dest) == Path("some/dir")
    assert getattr(_parse_run([off]), dest) is False


@pytest.mark.parametrize("key,field", [
    ("keep_complexes", "keep_complexes"), ("keep_raw_docking_output", "keep_raw_docking_output"),
    ("keep_prepared_inputs", "keep_prepared_inputs"),
])
def test_the_command_line_can_turn_off_what_the_yaml_turned_on(tmp_path, receptor, key, field):
    c = _config(tmp_path, receptor, {key: True}, cli_overrides={key: False})
    assert getattr(c, field) is None


def test_turning_poses_off_on_the_command_line_drops_the_dependent_ligands_folder_too(tmp_path, receptor):
    c = _config(tmp_path, receptor, {"keep_raw_docking_output": True},
                cli_overrides={"keep_raw_docking_output": False})
    assert c.keep_raw_docking_output is None and c.keep_ligand_structures is None


def test_the_command_line_can_keep_what_the_yaml_did_not(tmp_path, receptor):
    c = _config(tmp_path, receptor, cli_overrides={"keep_complexes": True})
    assert c.keep_complexes == Path("results/complexes")
    assert c.keep_ligand_structures == Path("results/ligands")
