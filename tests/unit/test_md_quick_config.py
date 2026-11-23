"""
test_md_quick_config.py

Quick MD CLI: pure-Python validation of `build_quick_md_config` --
no GROMACS/ACPYPE needed, `MDWorkflowConfig` construction only.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from dock2md.md_quick_config import QuickMDInputs, build_quick_md_config
from dock2md.md_workflow_config import MDWorkflowConfigError


def _base_inputs(tmp_path: Path, **overrides) -> QuickMDInputs:
    complex_path = tmp_path / "complex.pdb"
    complex_path.write_text("ATOM      1  N   MET A   1       0.000   0.000   0.000  1.00  0.00           N  \n")
    ligand_path = tmp_path / "ligand.sdf"
    ligand_path.write_text("fake sdf\n")

    defaults = dict(
        complex_path=complex_path, ligand_path=ligand_path, str_path=None, mol2_path=None,
        ff_dir=None, offxml=None, forcefield=None, identifier=None, ligand_resname=None,
        time_ns=None, temperature_k=None,
        workspace=None, resume=False, gmx_bin=None, nt=None, engine=None,
    )
    defaults.update(overrides)
    return QuickMDInputs(**defaults)


def test_minimal_gaff2_inputs_produce_expected_defaults(tmp_path):
    inputs = _base_inputs(tmp_path)

    config = build_quick_md_config(inputs)

    assert config.mode == "complex"
    assert config.receptor_path is None
    assert config.docked_complex_path == inputs.complex_path.resolve()
    assert config.reference_ligand_path == inputs.ligand_path.resolve()
    assert config.force_field_family == "GAFF2"
    assert config.identifier == "LIG"
    assert config.protocol == {}
    assert config.workspace == (Path.cwd() / "run_output").resolve()
    assert config.resume is False
    assert config.nt is None


def test_forcefield_defaults_to_gaff2_when_omitted(tmp_path):
    config = build_quick_md_config(_base_inputs(tmp_path, forcefield=None))
    assert config.force_field_family == "GAFF2"


def test_forcefield_is_case_insensitive_at_this_layer(tmp_path):
    config = build_quick_md_config(_base_inputs(tmp_path, forcefield="GAFF2"))
    assert config.force_field_family == "GAFF2"


def test_unknown_forcefield_rejected(tmp_path):
    with pytest.raises(MDWorkflowConfigError, match="not a known force field"):
        build_quick_md_config(_base_inputs(tmp_path, forcefield="amber99"))


def test_missing_complex_raises_structured_error(tmp_path):
    with pytest.raises(MDWorkflowConfigError, match="--complex"):
        build_quick_md_config(_base_inputs(tmp_path, complex_path=None))


def test_missing_ligand_raises_structured_error_for_gaff2(tmp_path):
    with pytest.raises(MDWorkflowConfigError, match="--ligand"):
        build_quick_md_config(_base_inputs(tmp_path, ligand_path=None))


def test_nonexistent_complex_file_raises_structured_error(tmp_path):
    with pytest.raises(MDWorkflowConfigError, match="does not point to a real file"):
        build_quick_md_config(_base_inputs(tmp_path, complex_path=tmp_path / "nope.pdb"))


def test_charmm36_requires_ligand_reference_too(tmp_path):
    """
    Real requirement found during design: `ligand.reference` is
    required in the YAML schema for BOTH force fields, not only GAFF2
    -- it is the extraction/bond-order template, a separate concern
    from CGenFF's own str/mol2 chemistry files.
    """
    str_path = tmp_path / "ligand.str"
    str_path.write_text("fake str\n")
    mol2_path = tmp_path / "ligand.mol2"
    mol2_path.write_text("fake mol2\n")
    ff_dir = tmp_path / "ff"
    ff_dir.mkdir()

    with pytest.raises(MDWorkflowConfigError, match="--ligand"):
        build_quick_md_config(_base_inputs(
            tmp_path, ligand_path=None, forcefield="charmm36",
            str_path=str_path, mol2_path=mol2_path, ff_dir=ff_dir,
        ))


def test_charmm36_with_all_required_inputs_succeeds(tmp_path):
    str_path = tmp_path / "ligand.str"
    str_path.write_text("fake str\n")
    mol2_path = tmp_path / "ligand.mol2"
    mol2_path.write_text("fake mol2\n")
    ff_dir = tmp_path / "ff"
    ff_dir.mkdir()

    config = build_quick_md_config(_base_inputs(
        tmp_path, forcefield="charmm36", str_path=str_path, mol2_path=mol2_path, ff_dir=ff_dir,
    ))

    assert config.force_field_family == "CGenFF"
    assert config.cgenff_str_path == str_path.resolve()
    assert config.cgenff_mol2_path == mol2_path.resolve()
    assert config.cgenff_ff_dir == ff_dir.resolve()
    assert config.cgenff_resname == "LIG"


def test_charmm36_missing_str_raises_structured_error(tmp_path):
    mol2_path = tmp_path / "ligand.mol2"
    mol2_path.write_text("fake mol2\n")
    ff_dir = tmp_path / "ff"
    ff_dir.mkdir()

    with pytest.raises(MDWorkflowConfigError, match="--str"):
        build_quick_md_config(_base_inputs(
            tmp_path, forcefield="charmm36", str_path=None, mol2_path=mol2_path, ff_dir=ff_dir,
        ))


def test_charmm36_missing_ff_dir_raises_structured_error(tmp_path):
    str_path = tmp_path / "ligand.str"
    str_path.write_text("fake str\n")
    mol2_path = tmp_path / "ligand.mol2"
    mol2_path.write_text("fake mol2\n")

    with pytest.raises(MDWorkflowConfigError, match="--ff-dir"):
        build_quick_md_config(_base_inputs(
            tmp_path, forcefield="charmm36", str_path=str_path, mol2_path=mol2_path, ff_dir=None,
        ))


def test_charmm36_only_flags_rejected_under_gaff2(tmp_path):
    str_path = tmp_path / "ligand.str"
    str_path.write_text("fake str\n")

    with pytest.raises(MDWorkflowConfigError, match="--str"):
        build_quick_md_config(_base_inputs(tmp_path, forcefield="gaff2", str_path=str_path))


def test_openff_defaults_succeed_with_no_extra_flags(tmp_path):
    """OpenFF, like GAFF2, is fully automated end to end -- no extra required flags."""

    config = build_quick_md_config(_base_inputs(tmp_path, forcefield="openff"))

    assert config.force_field_family == "OpenFF"
    assert config.openff_offxml is None
    assert config.acpype_bin is None
    assert config.cgenff_str_path is None


def test_openff_custom_offxml_is_passed_through(tmp_path):
    config = build_quick_md_config(_base_inputs(tmp_path, forcefield="openff", offxml="openff-2.1.0.offxml"))
    assert config.openff_offxml == "openff-2.1.0.offxml"


def test_openff_rejects_charmm36_only_flags(tmp_path):
    str_path = tmp_path / "ligand.str"
    str_path.write_text("fake str\n")

    with pytest.raises(MDWorkflowConfigError, match="--str"):
        build_quick_md_config(_base_inputs(tmp_path, forcefield="openff", str_path=str_path))


def test_offxml_rejected_under_gaff2(tmp_path):
    with pytest.raises(MDWorkflowConfigError, match="--offxml"):
        build_quick_md_config(_base_inputs(tmp_path, forcefield="gaff2", offxml="openff-2.2.0.offxml"))


def test_offxml_rejected_under_charmm36(tmp_path):
    str_path = tmp_path / "ligand.str"
    str_path.write_text("fake str\n")
    mol2_path = tmp_path / "ligand.mol2"
    mol2_path.write_text("fake mol2\n")
    ff_dir = tmp_path / "ff"
    ff_dir.mkdir()

    with pytest.raises(MDWorkflowConfigError, match="--offxml"):
        build_quick_md_config(_base_inputs(
            tmp_path, forcefield="charmm36", str_path=str_path, mol2_path=mol2_path,
            ff_dir=ff_dir, offxml="openff-2.2.0.offxml",
        ))


def test_custom_identifier_used_as_both_identifier_and_resname(tmp_path):
    str_path = tmp_path / "ligand.str"
    str_path.write_text("fake str\n")
    mol2_path = tmp_path / "ligand.mol2"
    mol2_path.write_text("fake mol2\n")
    ff_dir = tmp_path / "ff"
    ff_dir.mkdir()

    config = build_quick_md_config(_base_inputs(
        tmp_path, forcefield="charmm36", str_path=str_path, mol2_path=mol2_path,
        ff_dir=ff_dir, identifier="ABC1",
    ))

    assert config.identifier == "ABC1"
    assert config.cgenff_resname == "ABC1"


def test_ligand_resname_defaults_to_none_leaving_auto_detection_in_effect(tmp_path):
    """
    DD-122: no `ligand_resname_override` set here means `resolve_ligand_resname`
    (DD-107) auto-detects the ligand residue out of `--complex` at MD-run
    time -- unchanged existing behavior, `--ligand-resname` is purely additive.
    """

    config = build_quick_md_config(_base_inputs(tmp_path))
    assert config.ligand_resname_override is None


def test_ligand_resname_flag_is_passed_through_as_the_override(tmp_path):
    """
    DD-122: `--ligand-resname` gives Quick MD CLI's `--complex` input mode
    the same explicit escape hatch a full YAML config already has via
    `ligand.resname` (DD-110) -- previously this path had none at all.
    """

    config = build_quick_md_config(_base_inputs(tmp_path, ligand_resname="FOL"))
    assert config.ligand_resname_override == "FOL"


def test_time_and_temperature_populate_sparse_protocol_dict(tmp_path):
    config = build_quick_md_config(_base_inputs(tmp_path, time_ns=50.0, temperature_k=310.0))

    assert config.protocol == {"production_length_ns": 50.0, "temperature_k": 310.0}


def test_time_and_temperature_omitted_leave_protocol_empty(tmp_path):
    """
    Real single-source-of-truth guarantee: an empty protocol dict here
    means `ExecutionPolicy.build_plan`'s own `protocol.get(key, default)`
    calls apply the exact same defaults a YAML config with no `protocol:`
    section would get -- never a second, independently-maintained default.
    """
    config = build_quick_md_config(_base_inputs(tmp_path))
    assert config.protocol == {}


def test_custom_workspace_is_resolved(tmp_path):
    config = build_quick_md_config(_base_inputs(tmp_path, workspace=tmp_path / "my_output"))
    assert config.workspace == (tmp_path / "my_output").resolve()


def test_resume_and_execution_overrides_pass_through(tmp_path):
    config = build_quick_md_config(_base_inputs(tmp_path, resume=True, gmx_bin="/opt/gmx", nt=4))
    assert config.resume is True
    assert config.gmx_bin == "/opt/gmx"
    assert config.nt == 4


def test_analysis_capabilities_default_to_full_set(tmp_path):
    from dock2md.analysis_engine import DEFAULT_CAPABILITIES

    config = build_quick_md_config(_base_inputs(tmp_path))
    assert config.analysis_capabilities == DEFAULT_CAPABILITIES


def test_solvation_is_empty_dict_matching_yaml_no_solvation_section(tmp_path):
    config = build_quick_md_config(_base_inputs(tmp_path))
    assert config.solvation == {}
