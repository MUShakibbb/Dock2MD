"""E4 follow-up (2026-11-07): a PDB file designated as the chemistry reference is
refused for its format; the message now also says why (no bond orders), which is
the actual fault the user has. Other unsupported suffixes keep the old text."""

import pytest

from dock2md.md_workflow_config import MDWorkflowConfigError, load_md_workflow_config


def _config(tmp_path, reference):
    (tmp_path / "complex.pdb").write_text("placeholder\n")
    (tmp_path / reference).write_text("placeholder\n")
    path = tmp_path / "md.yaml"
    path.write_text(
        "input:\n  complex:\n    enabled: true\n    file: complex.pdb\n"
        f"    reference: {reference}\n"
        "force_field:\n  gaff2:\n    enabled: true\noutput:\n  workspace: run_output\n"
    )
    return path


def test_pdb_reference_is_refused_and_the_message_names_the_missing_bond_orders(tmp_path):
    with pytest.raises(MDWorkflowConfigError) as exc:
        load_md_workflow_config(_config(tmp_path, "ligand.pdb"))
    text = str(exc.value)
    assert "not a supported chemistry-reference format" in text
    assert "no bond orders" in text


def test_other_unsupported_suffix_keeps_the_original_message(tmp_path):
    with pytest.raises(MDWorkflowConfigError) as exc:
        load_md_workflow_config(_config(tmp_path, "ligand.xyz"))
    text = str(exc.value)
    assert "not a supported chemistry-reference format" in text
    assert "no bond orders" not in text
