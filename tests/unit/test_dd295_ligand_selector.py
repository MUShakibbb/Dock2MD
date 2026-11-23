"""
DD-295: a qualified ligand selector is checked when the configuration is
READ, by one grammar.

`validate-config` used to certify `autobox_receptor.ligand: A:SB2` and the
run then died on "residue number 'SB2' is not an integer": the YAML loader
only checked "non-empty string", the CLI flag not at all, and the two
parsers that did read the grammar had drifted apart.
"""

from __future__ import annotations

import pytest
import yaml

from dock2md.exceptions import DockingRunnerError
from dock2md.ligand_chemistry_restoration import LigandDetectionError, _parse_qualified_ligand_selector
from dock2md.ligand_selector import LigandSelectorSyntaxError, parse_qualified_ligand_selector
from dock2md.md_workflow_config import MDWorkflowConfigError, load_md_workflow_config
from dock2md.receptor_ligand_extraction import _parse_receptor_ligand_id
from dock2md.workflow_config import WorkflowConfigError, load_workflow_config

VALID = [
    ("A:SB2:800", ("A", "SB2", 800)),
    ("SB2:800", (None, "SB2", 800)),
    (" A : SB2 : 800 ", ("A", "SB2", 800)),
    (":SB2:800", (None, "SB2", 800)),  # an empty chain means "any chain"
    ("A:SB2:-3", ("A", "SB2", -3)),
]
INVALID = [
    "A:SB2",          # RESNAME 'A', RESNUM 'SB2' -- the reported case
    "A:SB2:x",
    "A:B:C:D",        # four parts
    "A:1:x:y",        # the second parser used to read this as 'A:1'
    "A::800",         # empty residue name
    ":",
    "A:SB2:",
]


@pytest.mark.parametrize("token,expected", VALID)
def test_valid_selectors_parse(token, expected):
    assert parse_qualified_ligand_selector(token) == expected


@pytest.mark.parametrize("token", INVALID)
def test_invalid_selectors_are_refused(token):
    with pytest.raises(LigandSelectorSyntaxError):
        parse_qualified_ligand_selector(token)


def test_the_reported_case_says_which_half_was_misread():
    with pytest.raises(LigandSelectorSyntaxError) as info:
        parse_qualified_ligand_selector("A:SB2")
    text = str(info.value)
    assert "'SB2' is not an integer" in text
    assert "read as RESNAME:RESNUM" in text and "A:SB2:<residue number>" in text


@pytest.mark.parametrize("token", [t for t, _ in VALID] + INVALID)
def test_both_consumers_agree_with_the_shared_grammar(token):
    """The drift guard: the two parsers may differ only in error class."""

    def outcome(parse, error):
        try:
            return parse(token)
        except error:
            return "refused"

    shared = outcome(parse_qualified_ligand_selector, LigandSelectorSyntaxError)
    assert outcome(_parse_receptor_ligand_id, DockingRunnerError) == shared
    assert outcome(_parse_qualified_ligand_selector, LigandDetectionError) == shared


# --- YAML loader (the `validate-config` path) ---------------------------------


def _config(tmp_path, box):
    receptor = tmp_path / "receptor.pdb"
    receptor.write_text("ATOM      1  N   ASP A 123       0.000   0.000   0.000  1.00  0.00           N\n")
    path = tmp_path / "workflow.yaml"
    path.write_text(yaml.safe_dump({
        "receptor": str(receptor),
        "ligands": str(tmp_path / "ligs.sdf"),
        "output": {"interactions_csv": str(tmp_path / "out.csv")},
        "docking": {"engine": "vina", **({"box": box} if box else {})},
    }))
    return path


@pytest.mark.parametrize("token", INVALID)
def test_mapping_form_refuses_a_malformed_selector_at_load(tmp_path, token):
    box = {"autobox_receptor": {"enabled": True, "ligand": token}}
    with pytest.raises(WorkflowConfigError, match="autobox_receptor_ligand"):
        load_workflow_config(_config(tmp_path, box))


@pytest.mark.parametrize("token", INVALID)
def test_flat_form_refuses_a_malformed_selector_at_load(tmp_path, token):
    box = {"autobox_receptor": True, "autobox_receptor_ligand": token}
    with pytest.raises(WorkflowConfigError, match="autobox_receptor_ligand"):
        load_workflow_config(_config(tmp_path, box))


@pytest.mark.parametrize("token", ["A:SB2:800", "SB2:800", "SB2"])
def test_valid_forms_including_a_bare_name_still_load(tmp_path, token):
    box = {"autobox_receptor": {"enabled": True, "ligand": token}}
    cfg = load_workflow_config(_config(tmp_path, box))
    assert cfg.run_config.autobox_receptor_ligand == token


def test_cli_flag_is_checked_too(tmp_path):
    path = _config(tmp_path, None)  # a box on both the CLI and the YAML is a different error
    with pytest.raises(WorkflowConfigError, match="--autobox-receptor-ligand"):
        load_workflow_config(
            path, cli_overrides={"autobox_receptor": True, "autobox_receptor_ligand": "A:SB2"},
        )


# --- MD `ligand.resname` -------------------------------------------------------


def _md_project(tmp_path, resname):
    (tmp_path / "complex.pdb").write_text("placeholder\n")
    (tmp_path / "reference_ligand.sdf").write_text("placeholder\n")
    path = tmp_path / "project.yaml"
    path.write_text(f"""\
complex: complex.pdb
ligand:
  identifier: JZ4
  reference: reference_ligand.sdf
  resname: "{resname}"
force_field:
  family: GAFF2
output:
  workspace: run_output
""")
    return path


@pytest.mark.parametrize("token", ["A:LIG", "A:B:C:D", "A:LIG:x"])
def test_md_ligand_resname_refuses_a_malformed_selector_at_load(tmp_path, token):
    with pytest.raises(MDWorkflowConfigError, match="ligand.resname"):
        load_md_workflow_config(_md_project(tmp_path, token))


@pytest.mark.parametrize("token", ["FOL", "A:FOL:604", "FOL:604"])
def test_md_ligand_resname_accepts_a_bare_name_and_both_qualified_forms(tmp_path, token):
    assert load_md_workflow_config(_md_project(tmp_path, token)).ligand_resname_override == token
