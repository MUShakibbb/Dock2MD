"""
test_md_workflow_config.py

DD-069: pure-Python validation of `md_workflow_config.load_md_workflow_config`
-- no GROMACS/RDKit execution needed, only real file-existence checks
against placeholder files and real YAML parsing/validation.
"""

from __future__ import annotations

import pytest

from dock2md.md_workflow_config import MDWorkflowConfigError, load_md_workflow_config


@pytest.fixture
def gaff2_project(tmp_path):
    """A real, minimal, valid GAFF2 project directory -- placeholder input files, real YAML."""

    (tmp_path / "receptor.pdb").write_text("placeholder\n")
    (tmp_path / "docked_complex.pdb").write_text("placeholder\n")
    (tmp_path / "reference_ligand.sdf").write_text("placeholder\n")

    yaml_path = tmp_path / "project.yaml"
    yaml_path.write_text("""\
receptor: receptor.pdb
ligand:
  identifier: JZ4
  docked_complex: docked_complex.pdb
  reference: reference_ligand.sdf
force_field:
  family: GAFF2
protocol:
  temperature_k: 300.0
  timestep_fs: 2.0
  constraints: h-bonds
  production_length_ns: 0.05
analysis:
  capabilities: [rmsd, rmsf]
output:
  workspace: run_output
""")
    return yaml_path


def test_load_valid_gaff2_config(gaff2_project):
    cfg = load_md_workflow_config(gaff2_project)
    assert cfg.force_field_family == "GAFF2"
    assert cfg.identifier == "JZ4"
    assert cfg.receptor_path.name == "receptor.pdb"
    assert cfg.receptor_path.is_absolute()
    assert cfg.protocol == {
        "temperature_k": 300.0, "timestep_fs": 2.0,
        "constraints": "h-bonds", "production_length_ns": 0.05,
    }
    assert cfg.analysis_capabilities == frozenset({"rmsd", "rmsf"})
    assert cfg.resume is False
    assert cfg.workspace.name == "run_output"


def test_load_defaults_analysis_capabilities_when_omitted(tmp_path):
    (tmp_path / "receptor.pdb").write_text("x")
    (tmp_path / "docked_complex.pdb").write_text("x")
    (tmp_path / "reference_ligand.sdf").write_text("x")
    yaml_path = tmp_path / "project.yaml"
    yaml_path.write_text("""\
receptor: receptor.pdb
ligand:
  identifier: JZ4
  docked_complex: docked_complex.pdb
  reference: reference_ligand.sdf
force_field:
  family: GAFF2
output:
  workspace: run_output
""")
    from dock2md.analysis_engine import DEFAULT_CAPABILITIES
    cfg = load_md_workflow_config(yaml_path)
    assert cfg.analysis_capabilities == DEFAULT_CAPABILITIES


def test_missing_config_file_raises(tmp_path):
    with pytest.raises(MDWorkflowConfigError, match="not found"):
        load_md_workflow_config(tmp_path / "nonexistent.yaml")


def test_unknown_top_level_key_raises(gaff2_project):
    text = gaff2_project.read_text() + "nonsense: 1\n"
    gaff2_project.write_text(text)
    with pytest.raises(MDWorkflowConfigError, match="Unknown key"):
        load_md_workflow_config(gaff2_project)


def test_unknown_force_field_family_raises(gaff2_project):
    text = gaff2_project.read_text().replace("family: GAFF2", "family: NotARealFamily")
    gaff2_project.write_text(text)
    with pytest.raises(MDWorkflowConfigError, match="not a known force-field family"):
        load_md_workflow_config(gaff2_project)


def test_gaff2_rejects_cgenff_only_keys(gaff2_project):
    text = gaff2_project.read_text().replace(
        "force_field:\n  family: GAFF2\n",
        "force_field:\n  family: GAFF2\n  str_path: x.str\n",
    )
    gaff2_project.write_text(text)
    with pytest.raises(MDWorkflowConfigError, match="Unknown key"):
        load_md_workflow_config(gaff2_project)


def test_cgenff_requires_cgenff_keys(tmp_path):
    (tmp_path / "receptor.pdb").write_text("x")
    (tmp_path / "docked_complex.pdb").write_text("x")
    (tmp_path / "reference_ligand.sdf").write_text("x")
    (tmp_path / "lig.str").write_text("x")
    (tmp_path / "lig.mol2").write_text("x")
    (tmp_path / "conv.py").write_text("x")
    ff_dir = tmp_path / "charmm36.ff"
    ff_dir.mkdir()

    yaml_path = tmp_path / "project.yaml"
    yaml_path.write_text("""\
receptor: receptor.pdb
ligand:
  identifier: JZ4
  docked_complex: docked_complex.pdb
  reference: reference_ligand.sdf
force_field:
  family: CGenFF
  str_path: lig.str
  mol2_path: lig.mol2
  resname: JZ4
  ff_dir: charmm36.ff
  cgenff_charmm2gmx_script: conv.py
output:
  workspace: run_output
""")
    cfg = load_md_workflow_config(yaml_path)
    assert cfg.force_field_family == "CGenFF"
    assert cfg.cgenff_resname == "JZ4"
    assert cfg.cgenff_ff_dir.name == "charmm36.ff"


def test_cgenff_charmm2gmx_script_is_optional(tmp_path):
    """
    DD-073: `cgenff_charmm2gmx.py` is external, third-party software,
    resolved through the same PATH-lookup/override policy every other
    external tool uses (mirrors `force_field.acpype_bin`) -- omitting
    it entirely is now valid YAML, deferring resolution to real use
    (`CGenFFBackend.to_gromacs_topology`), not a config-load-time error.
    """

    (tmp_path / "receptor.pdb").write_text("x")
    (tmp_path / "docked_complex.pdb").write_text("x")
    (tmp_path / "reference_ligand.sdf").write_text("x")
    (tmp_path / "lig.str").write_text("x")
    (tmp_path / "lig.mol2").write_text("x")
    ff_dir = tmp_path / "charmm36.ff"
    ff_dir.mkdir()

    yaml_path = tmp_path / "project.yaml"
    yaml_path.write_text("""\
receptor: receptor.pdb
ligand:
  identifier: JZ4
  docked_complex: docked_complex.pdb
  reference: reference_ligand.sdf
force_field:
  family: CGenFF
  str_path: lig.str
  mol2_path: lig.mol2
  resname: JZ4
  ff_dir: charmm36.ff
output:
  workspace: run_output
""")
    cfg = load_md_workflow_config(yaml_path)
    assert cfg.cgenff_charmm2gmx_script is None


def test_protocol_rejects_bool_values(gaff2_project):
    text = gaff2_project.read_text().replace(
        # DD-249: a known key, so this still tests the boolean check
        # rather than the closed key set (an unknown key is refused first).
        "  production_length_ns: 0.05\n", "  production_length_ns: 0.05\n  seed: true\n",
    )
    gaff2_project.write_text(text)
    with pytest.raises(MDWorkflowConfigError, match="must not be a boolean"):
        load_md_workflow_config(gaff2_project)


def test_missing_receptor_file_raises_structured_error(gaff2_project):
    (gaff2_project.parent / "receptor.pdb").unlink()
    with pytest.raises(MDWorkflowConfigError) as exc_info:
        load_md_workflow_config(gaff2_project)
    rendered = str(exc_info.value)
    assert "Expected:" in rendered
    assert "no such file" in rendered


def test_cli_override_resume_beats_yaml(gaff2_project):
    text = gaff2_project.read_text() + "execution:\n  resume: false\n"
    gaff2_project.write_text(text)
    cfg = load_md_workflow_config(gaff2_project, cli_overrides={"resume": True})
    assert cfg.resume is True


def test_cli_override_workspace_beats_yaml(gaff2_project):
    cfg = load_md_workflow_config(gaff2_project, cli_overrides={"workspace": "override_output"})
    assert cfg.workspace.name == "override_output"


# ==========================================================
# DD-070: apo (protein-only) mode
# ==========================================================


@pytest.fixture
def apo_gaff2_project(tmp_path):
    (tmp_path / "receptor.pdb").write_text("placeholder\n")
    yaml_path = tmp_path / "project.yaml"
    yaml_path.write_text("""\
system:
  mode: apo
  identifier: apo_run
receptor: receptor.pdb
force_field:
  family: GAFF2
protocol:
  temperature_k: 300.0
output:
  workspace: run_output
""")
    return yaml_path


def test_load_valid_apo_config(apo_gaff2_project):
    from dock2md.analysis_engine import DEFAULT_APO_CAPABILITIES

    cfg = load_md_workflow_config(apo_gaff2_project)
    assert cfg.mode == "apo"
    assert cfg.identifier == "apo_run"
    assert cfg.docked_complex_path is None
    assert cfg.reference_ligand_path is None
    assert cfg.chemistry_basis is None
    assert cfg.ligand_source is None
    assert cfg.force_field_family == "GAFF2"
    assert cfg.analysis_capabilities == DEFAULT_APO_CAPABILITIES


def test_complex_mode_default_when_system_section_omitted(gaff2_project):
    cfg = load_md_workflow_config(gaff2_project)
    assert cfg.mode == "complex"


def test_unknown_system_mode_raises(apo_gaff2_project):
    text = apo_gaff2_project.read_text().replace("mode: apo", "mode: bogus")
    apo_gaff2_project.write_text(text)
    with pytest.raises(MDWorkflowConfigError, match="not a known system mode"):
        load_md_workflow_config(apo_gaff2_project)


def test_apo_rejects_ligand_section(apo_gaff2_project):
    text = apo_gaff2_project.read_text() + (
        "ligand:\n  identifier: JZ4\n  docked_complex: x.pdb\n  reference: x.sdf\n"
    )
    apo_gaff2_project.write_text(text)
    with pytest.raises(MDWorkflowConfigError, match="not allowed when system.mode is 'apo'"):
        load_md_workflow_config(apo_gaff2_project)


def test_apo_gaff2_rejects_ligand_force_field_keys(apo_gaff2_project):
    text = apo_gaff2_project.read_text().replace(
        "force_field:\n  family: GAFF2\n", "force_field:\n  family: GAFF2\n  acpype_bin: /x\n",
    )
    apo_gaff2_project.write_text(text)
    with pytest.raises(MDWorkflowConfigError, match="Unknown key"):
        load_md_workflow_config(apo_gaff2_project)


def test_apo_cgenff_accepts_family_and_ff_dir_only(tmp_path):
    (tmp_path / "receptor.pdb").write_text("x")
    ff_dir = tmp_path / "charmm36.ff"
    ff_dir.mkdir()
    yaml_path = tmp_path / "project.yaml"
    yaml_path.write_text("""\
system:
  mode: apo
  identifier: apo_run
receptor: receptor.pdb
force_field:
  family: CGenFF
  ff_dir: charmm36.ff
output:
  workspace: run_output
""")
    cfg = load_md_workflow_config(yaml_path)
    assert cfg.force_field_family == "CGenFF"
    assert cfg.cgenff_ff_dir.name == "charmm36.ff"
    assert cfg.cgenff_str_path is None


def test_apo_cgenff_rejects_ligand_parameterization_keys(tmp_path):
    (tmp_path / "receptor.pdb").write_text("x")
    (tmp_path / "lig.str").write_text("x")
    ff_dir = tmp_path / "charmm36.ff"
    ff_dir.mkdir()
    yaml_path = tmp_path / "project.yaml"
    yaml_path.write_text("""\
system:
  mode: apo
  identifier: apo_run
receptor: receptor.pdb
force_field:
  family: CGenFF
  ff_dir: charmm36.ff
  str_path: lig.str
output:
  workspace: run_output
""")
    with pytest.raises(MDWorkflowConfigError, match="Unknown key"):
        load_md_workflow_config(yaml_path)


def test_load_valid_openff_config(tmp_path):
    (tmp_path / "receptor.pdb").write_text("x")
    (tmp_path / "docked_complex.pdb").write_text("x")
    (tmp_path / "reference_ligand.sdf").write_text("x")
    yaml_path = tmp_path / "project.yaml"
    yaml_path.write_text("""\
receptor: receptor.pdb
ligand:
  identifier: JZ4
  docked_complex: docked_complex.pdb
  reference: reference_ligand.sdf
force_field:
  family: OpenFF
output:
  workspace: run_output
""")
    cfg = load_md_workflow_config(yaml_path)
    assert cfg.force_field_family == "OpenFF"
    # offxml is optional -- OpenFFBackend's own default applies when omitted.
    assert cfg.openff_offxml is None
    assert cfg.acpype_bin is None
    assert cfg.cgenff_str_path is None


def test_openff_offxml_is_accepted(tmp_path):
    (tmp_path / "receptor.pdb").write_text("x")
    (tmp_path / "docked_complex.pdb").write_text("x")
    (tmp_path / "reference_ligand.sdf").write_text("x")
    yaml_path = tmp_path / "project.yaml"
    yaml_path.write_text("""\
receptor: receptor.pdb
ligand:
  identifier: JZ4
  docked_complex: docked_complex.pdb
  reference: reference_ligand.sdf
force_field:
  family: OpenFF
  offxml: openff-2.1.0.offxml
output:
  workspace: run_output
""")
    cfg = load_md_workflow_config(yaml_path)
    assert cfg.openff_offxml == "openff-2.1.0.offxml"


def test_openff_rejects_cgenff_only_keys(tmp_path):
    (tmp_path / "receptor.pdb").write_text("x")
    (tmp_path / "docked_complex.pdb").write_text("x")
    (tmp_path / "reference_ligand.sdf").write_text("x")
    yaml_path = tmp_path / "project.yaml"
    yaml_path.write_text("""\
receptor: receptor.pdb
ligand:
  identifier: JZ4
  docked_complex: docked_complex.pdb
  reference: reference_ligand.sdf
force_field:
  family: OpenFF
  str_path: lig.str
output:
  workspace: run_output
""")
    with pytest.raises(MDWorkflowConfigError, match="Unknown key"):
        load_md_workflow_config(yaml_path)


def test_apo_openff_accepts_family_only(tmp_path):
    (tmp_path / "receptor.pdb").write_text("x")
    yaml_path = tmp_path / "project.yaml"
    yaml_path.write_text("""\
system:
  mode: apo
  identifier: apo_run
receptor: receptor.pdb
force_field:
  family: OpenFF
output:
  workspace: run_output
""")
    cfg = load_md_workflow_config(yaml_path)
    assert cfg.force_field_family == "OpenFF"
    assert cfg.openff_offxml is None


def test_apo_openff_rejects_offxml(tmp_path):
    (tmp_path / "receptor.pdb").write_text("x")
    yaml_path = tmp_path / "project.yaml"
    yaml_path.write_text("""\
system:
  mode: apo
  identifier: apo_run
receptor: receptor.pdb
force_field:
  family: OpenFF
  offxml: openff-2.2.0.offxml
output:
  workspace: run_output
""")
    with pytest.raises(MDWorkflowConfigError, match="Unknown key"):
        load_md_workflow_config(yaml_path)


def test_apo_rejects_ligand_required_capability(apo_gaff2_project):
    text = apo_gaff2_project.read_text() + "analysis:\n  capabilities: [rmsd, sasa]\n"
    apo_gaff2_project.write_text(text)
    with pytest.raises(MDWorkflowConfigError, match="require a ligand"):
        load_md_workflow_config(apo_gaff2_project)


def test_apo_requires_system_identifier(apo_gaff2_project):
    text = apo_gaff2_project.read_text().replace("  identifier: apo_run\n", "")
    apo_gaff2_project.write_text(text)
    with pytest.raises(MDWorkflowConfigError, match="non-empty string"):
        load_md_workflow_config(apo_gaff2_project)


def test_complex_mode_rejects_system_identifier(gaff2_project):
    text = gaff2_project.read_text() + "system:\n  identifier: should_not_be_here\n"
    gaff2_project.write_text(text)
    with pytest.raises(MDWorkflowConfigError, match="only used in apo mode"):
        load_md_workflow_config(gaff2_project)


# ==========================================================
# solvation: -- TYPE correctness only here (numbers are numbers,
# strings are strings); the scientific meaning (box-type enum, positive
# distance, non-negative concentration, distinct ions) is
# `solvation.resolve_solvation_config`'s job, tested in
# tests/unit/test_solvation.py.
# ==========================================================


def test_solvation_section_omitted_resolves_to_empty_dict(gaff2_project):
    cfg = load_md_workflow_config(gaff2_project)
    assert cfg.solvation == {}


def test_solvation_section_parses_box_and_ions(gaff2_project):
    text = gaff2_project.read_text() + (
        "solvation:\n"
        "  box:\n"
        "    type: dodecahedron\n"
        "    distance_nm: 1.5\n"
        "  ions:\n"
        "    concentration_m: 0.15\n"
        "    positive: NA\n"
        "    negative: CL\n"
    )
    gaff2_project.write_text(text)
    cfg = load_md_workflow_config(gaff2_project)
    assert cfg.solvation == {
        "box": {"type": "dodecahedron", "distance_nm": 1.5},
        "ions": {"concentration_m": 0.15, "positive": "NA", "negative": "CL"},
    }


def test_solvation_section_allows_partial_box_only(gaff2_project):
    text = gaff2_project.read_text() + "solvation:\n  box:\n    type: octahedron\n"
    gaff2_project.write_text(text)
    cfg = load_md_workflow_config(gaff2_project)
    assert cfg.solvation == {"box": {"type": "octahedron"}}


def test_solvation_unknown_top_level_key_raises(gaff2_project):
    text = gaff2_project.read_text() + "solvation:\n  membrane: true\n"
    gaff2_project.write_text(text)
    with pytest.raises(MDWorkflowConfigError, match="Unknown key"):
        load_md_workflow_config(gaff2_project)


def test_solvation_box_unknown_key_raises(gaff2_project):
    text = gaff2_project.read_text() + "solvation:\n  box:\n    shape: cubic\n"
    gaff2_project.write_text(text)
    with pytest.raises(MDWorkflowConfigError, match="Unknown key"):
        load_md_workflow_config(gaff2_project)


def test_solvation_ions_unknown_key_raises(gaff2_project):
    text = gaff2_project.read_text() + "solvation:\n  ions:\n    salt: NaCl\n"
    gaff2_project.write_text(text)
    with pytest.raises(MDWorkflowConfigError, match="Unknown key"):
        load_md_workflow_config(gaff2_project)


def test_solvation_box_type_must_be_string(gaff2_project):
    text = gaff2_project.read_text() + "solvation:\n  box:\n    type: 5\n"
    gaff2_project.write_text(text)
    with pytest.raises(MDWorkflowConfigError, match="non-empty string"):
        load_md_workflow_config(gaff2_project)


def test_solvation_distance_must_be_a_number(gaff2_project):
    text = gaff2_project.read_text() + 'solvation:\n  box:\n    distance_nm: "1.5"\n'
    gaff2_project.write_text(text)
    with pytest.raises(MDWorkflowConfigError, match="must be a number"):
        load_md_workflow_config(gaff2_project)


def test_solvation_available_in_apo_mode_too(apo_gaff2_project):
    text = apo_gaff2_project.read_text() + "solvation:\n  ions:\n    concentration_m: 0.15\n"
    apo_gaff2_project.write_text(text)
    cfg = load_md_workflow_config(apo_gaff2_project)
    assert cfg.solvation == {"ions": {"concentration_m": 0.15}}


# ==========================================================
# DD-075: complex-only input mode -- top-level 'complex' as an
# alternative to the separate 'receptor'+'ligand.docked_complex' pair,
# with the frozen input-precedence rule (reject ambiguous dual-supply).
# ==========================================================


@pytest.fixture
def complex_only_gaff2_project(tmp_path):
    (tmp_path / "complex.pdb").write_text("placeholder\n")
    (tmp_path / "reference_ligand.sdf").write_text("placeholder\n")

    yaml_path = tmp_path / "project.yaml"
    yaml_path.write_text("""\
complex: complex.pdb
ligand:
  identifier: JZ4
  reference: reference_ligand.sdf
force_field:
  family: GAFF2
protocol:
  temperature_k: 300.0
output:
  workspace: run_output
""")
    return yaml_path


def test_complex_only_mode_receptor_path_is_none(complex_only_gaff2_project):
    cfg = load_md_workflow_config(complex_only_gaff2_project)
    assert cfg.receptor_path is None


def test_complex_only_mode_docked_complex_path_is_the_complex_file(complex_only_gaff2_project):
    cfg = load_md_workflow_config(complex_only_gaff2_project)
    assert cfg.docked_complex_path.name == "complex.pdb"
    assert cfg.docked_complex_path.is_absolute()


def test_complex_only_mode_identifier_and_reference_unaffected(complex_only_gaff2_project):
    cfg = load_md_workflow_config(complex_only_gaff2_project)
    assert cfg.identifier == "JZ4"
    assert cfg.reference_ligand_path.name == "reference_ligand.sdf"


def test_ligand_resname_override_defaults_to_none(complex_only_gaff2_project):
    cfg = load_md_workflow_config(complex_only_gaff2_project)
    assert cfg.ligand_resname_override is None


def test_ligand_resname_override_parsed_from_yaml(complex_only_gaff2_project):
    """
    DD-110: 'ligand.resname' -- the general (non-CHARMM-GUI) complex-
    mode override for when DD-107's auto-detection either finds
    nothing, or (VAL-004/1RA2's real folic acid case) correctly
    excludes the deliberate target because it's ALSO a PLIP
    biolip_list crystallization artifact elsewhere.
    """

    text = complex_only_gaff2_project.read_text().replace(
        "ligand:\n  identifier: JZ4\n", "ligand:\n  identifier: JZ4\n  resname: FOL\n",
    )
    complex_only_gaff2_project.write_text(text)

    cfg = load_md_workflow_config(complex_only_gaff2_project)
    assert cfg.ligand_resname_override == "FOL"


def test_legacy_receptor_mode_still_sets_real_receptor_path(gaff2_project):
    """Pre-DD-075 configs (the 'receptor' fixture) are completely unaffected."""

    cfg = load_md_workflow_config(gaff2_project)
    assert cfg.receptor_path is not None
    assert cfg.receptor_path.name == "receptor.pdb"


def test_receptor_and_complex_both_supplied_is_rejected(gaff2_project, tmp_path):
    (tmp_path / "complex.pdb").write_text("placeholder\n")
    text = gaff2_project.read_text() + "complex: complex.pdb\n"
    gaff2_project.write_text(text)
    with pytest.raises(MDWorkflowConfigError, match="mutually-exclusive"):
        load_md_workflow_config(gaff2_project)


def test_neither_receptor_nor_complex_supplied_is_rejected(gaff2_project):
    text = gaff2_project.read_text().replace("receptor: receptor.pdb\n", "")
    gaff2_project.write_text(text)
    with pytest.raises(MDWorkflowConfigError, match="Neither 'receptor' nor 'complex'"):
        load_md_workflow_config(gaff2_project)


def test_complex_mode_with_docked_complex_also_supplied_is_rejected(complex_only_gaff2_project):
    text = complex_only_gaff2_project.read_text().replace(
        "ligand:\n  identifier: JZ4\n",
        "ligand:\n  identifier: JZ4\n  docked_complex: complex.pdb\n",
    )
    complex_only_gaff2_project.write_text(text)
    with pytest.raises(MDWorkflowConfigError, match="redundant and ambiguous"):
        load_md_workflow_config(complex_only_gaff2_project)


def test_complex_key_rejected_in_apo_mode(apo_gaff2_project):
    (apo_gaff2_project.parent / "complex.pdb").write_text("x")
    text = apo_gaff2_project.read_text() + "complex: complex.pdb\n"
    apo_gaff2_project.write_text(text)
    with pytest.raises(MDWorkflowConfigError, match="not allowed when system.mode is 'apo'"):
        load_md_workflow_config(apo_gaff2_project)


def test_missing_complex_file_raises_structured_error(complex_only_gaff2_project):
    (complex_only_gaff2_project.parent / "complex.pdb").unlink()
    with pytest.raises(MDWorkflowConfigError) as exc_info:
        load_md_workflow_config(complex_only_gaff2_project)
    rendered = str(exc_info.value)
    assert "Expected:" in rendered
    assert "no such file" in rendered


# ==========================================================
# engine: (DD-078/Phase D.3) -- "gromacs" (default) or "openmm"
# ==========================================================


def test_engine_defaults_to_gromacs_when_omitted(gaff2_project):
    """Every config written before Phase D.3 continues to mean exactly what it means today (DD-078's own promise)."""

    cfg = load_md_workflow_config(gaff2_project)
    assert cfg.engine == "gromacs"


def test_engine_openmm_is_accepted(gaff2_project):
    text = gaff2_project.read_text() + "engine: openmm\n"
    gaff2_project.write_text(text)
    cfg = load_md_workflow_config(gaff2_project)
    assert cfg.engine == "openmm"


def test_engine_unknown_value_raises(gaff2_project):
    text = gaff2_project.read_text() + "engine: lammps\n"
    gaff2_project.write_text(text)
    with pytest.raises(MDWorkflowConfigError, match="not a known simulation engine"):
        load_md_workflow_config(gaff2_project)


def test_engine_cli_override_takes_precedence_over_yaml(gaff2_project):
    text = gaff2_project.read_text() + "engine: openmm\n"
    gaff2_project.write_text(text)
    cfg = load_md_workflow_config(gaff2_project, cli_overrides={"engine": "gromacs"})
    assert cfg.engine == "gromacs"


# ==========================================================
# openmm: (one engine-neutral schema, DD-078/079/080 -- new optional
# section for OpenMM settings with no GROMACS equivalent at all)
# ==========================================================


def test_openmm_section_omitted_leaves_every_openmm_field_at_its_default(gaff2_project):
    cfg = load_md_workflow_config(gaff2_project)
    assert cfg.openmm_platform is None
    assert cfg.openmm_friction_per_ps is None
    assert cfg.openmm_checkpoint_interval_steps is None
    assert cfg.openmm_state_report_interval_steps is None
    assert cfg.openmm_small_molecule_forcefield_overrides == {}
    assert cfg.openmm_protein_forcefield_files is None


def test_openmm_section_parses_every_key(gaff2_project):
    text = gaff2_project.read_text() + """\
engine: openmm
openmm:
  platform: CUDA
  friction_per_ps: 2.0
  checkpoint_interval_steps: 1000
  state_report_interval_steps: 250
  small_molecule_forcefield:
    OpenFF: openff-2.1.0
  protein_forcefield_files:
    - amber14-all.xml
    - amber14/tip3p.xml
"""
    gaff2_project.write_text(text)
    cfg = load_md_workflow_config(gaff2_project)
    assert cfg.openmm_platform == "CUDA"
    assert cfg.openmm_friction_per_ps == 2.0
    assert cfg.openmm_checkpoint_interval_steps == 1000
    assert cfg.openmm_state_report_interval_steps == 250
    assert cfg.openmm_small_molecule_forcefield_overrides == {"OpenFF": "openff-2.1.0"}
    assert cfg.openmm_protein_forcefield_files == ("amber14-all.xml", "amber14/tip3p.xml")


def test_openmm_section_ignored_when_engine_is_gromacs(gaff2_project):
    """Same precedent as execution.gmx_bin/nt sitting unused under engine: openmm -- no rejection either way."""

    text = gaff2_project.read_text() + "openmm:\n  platform: CPU\n"
    gaff2_project.write_text(text)
    cfg = load_md_workflow_config(gaff2_project)
    assert cfg.engine == "gromacs"
    assert cfg.openmm_platform == "CPU"


def test_openmm_unknown_key_raises(gaff2_project):
    text = gaff2_project.read_text() + "openmm:\n  bogus_key: 1\n"
    gaff2_project.write_text(text)
    with pytest.raises(MDWorkflowConfigError, match="Unknown key"):
        load_md_workflow_config(gaff2_project)


def test_openmm_protein_forcefield_files_rejects_empty_list(gaff2_project):
    text = gaff2_project.read_text() + "openmm:\n  protein_forcefield_files: []\n"
    gaff2_project.write_text(text)
    with pytest.raises(MDWorkflowConfigError, match="protein_forcefield_files"):
        load_md_workflow_config(gaff2_project)


# ==========================================================
# force_field.family: CHARMM / charmm_gui.directory (DD-090)
# ==========================================================

_CHARMM_GUI_FIXED_PATHS = (
    "step1_pdbreader.pdb",
    "toppar/top_all36_cgenff.rtf",
    "toppar/par_all36_cgenff.prm",
    "lig/lig.rtf",
    "lig/lig.prm",
)


@pytest.fixture
def charmm_project(tmp_path):
    """A real, minimal, valid CHARMM/charmm_gui project directory -- placeholder input files, real YAML."""

    charmm_gui_dir = tmp_path / "charmm-gui-8471736604"
    for relative in _CHARMM_GUI_FIXED_PATHS:
        path = charmm_gui_dir / relative
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text("placeholder\n")
    (charmm_gui_dir / "lig" / "LIG.sdf").write_text("placeholder\n")
    (charmm_gui_dir / "lig" / "LIG.mol2").write_text("placeholder\n")

    yaml_path = tmp_path / "project.yaml"
    yaml_path.write_text("""\
engine: openmm
force_field:
  family: CHARMM
system:
  identifier: my_charmm_run
charmm_gui:
  directory: charmm-gui-8471736604
output:
  workspace: run_output
""")
    return yaml_path


def test_charmm_config_loads_and_resolves_the_project(charmm_project):
    cfg = load_md_workflow_config(charmm_project)
    assert cfg.force_field_family == "CHARMM"
    assert cfg.identifier == "my_charmm_run"
    assert cfg.receptor_path is None
    assert cfg.docked_complex_path is None
    assert cfg.reference_ligand_path is None
    assert cfg.charmm_gui_project is not None
    assert cfg.charmm_gui_project.complex_pdb.name == "step1_pdbreader.pdb"
    assert cfg.charmm_gui_project.ligand_sdf.name == "LIG.sdf"


def test_charmm_gromacs_requires_ff_dir(charmm_project):
    """GROMACS has no bundled CHARMM36/CGenFF-5.0 equivalent, unlike OpenMM's own bundled charmm36.xml."""

    text = charmm_project.read_text().replace("engine: openmm", "engine: gromacs")
    charmm_project.write_text(text)
    with pytest.raises(MDWorkflowConfigError, match="force_field.ff_dir"):
        load_md_workflow_config(charmm_project)


def test_charmm_gromacs_loads_with_ff_dir(charmm_project, tmp_path):
    ff_dir = tmp_path / "charmm36-feb2026_cgenff-5.0.ff"
    ff_dir.mkdir()
    text = charmm_project.read_text().replace("engine: openmm", "engine: gromacs").replace(
        "force_field:\n  family: CHARMM\n",
        f"force_field:\n  family: CHARMM\n  ff_dir: {ff_dir}\n",
    )
    charmm_project.write_text(text)
    cfg = load_md_workflow_config(charmm_project)
    assert cfg.engine == "gromacs"
    assert cfg.force_field_family == "CHARMM"
    assert cfg.cgenff_ff_dir == ff_dir
    assert cfg.charmm_gui_project is not None


def test_charmm_rejects_apo_mode(charmm_project):
    text = charmm_project.read_text().replace(
        "system:\n  identifier: my_charmm_run\n", "system:\n  mode: apo\n  identifier: my_charmm_run\n",
    )
    charmm_project.write_text(text)
    with pytest.raises(MDWorkflowConfigError, match="not yet supported in apo mode"):
        load_md_workflow_config(charmm_project)


@pytest.mark.parametrize(
    "extra_yaml, forbidden_key",
    [
        ("receptor: receptor.pdb\n", "receptor"),
        ("complex: complex.pdb\n", "complex"),
        ("ligand:\n  identifier: LIG\n", "ligand"),
    ],
)
def test_charmm_rejects_receptor_complex_ligand_keys(charmm_project, tmp_path, extra_yaml, forbidden_key):
    (tmp_path / "receptor.pdb").write_text("placeholder\n")
    (tmp_path / "complex.pdb").write_text("placeholder\n")
    text = charmm_project.read_text() + extra_yaml
    charmm_project.write_text(text)
    with pytest.raises(MDWorkflowConfigError, match="cannot be used when force_field.family is 'CHARMM'") as excinfo:
        load_md_workflow_config(charmm_project)
    assert forbidden_key in excinfo.value.found


def test_charmm_rejects_multiple_forbidden_keys_in_one_message(charmm_project, tmp_path):
    """All forbidden keys present are named at once, not just the first found."""

    (tmp_path / "receptor.pdb").write_text("placeholder\n")
    text = charmm_project.read_text() + "receptor: receptor.pdb\nligand:\n  identifier: LIG\n"
    charmm_project.write_text(text)
    with pytest.raises(MDWorkflowConfigError) as excinfo:
        load_md_workflow_config(charmm_project)
    assert "receptor" in excinfo.value.found
    assert "ligand" in excinfo.value.found


def test_charmm_gui_section_rejected_for_other_families(gaff2_project):
    text = gaff2_project.read_text() + "charmm_gui:\n  directory: some_dir\n"
    gaff2_project.write_text(text)
    with pytest.raises(MDWorkflowConfigError, match="only meaningful when force_field.family is 'CHARMM'"):
        load_md_workflow_config(gaff2_project)


def test_charmm_missing_charmm_gui_section_raises(charmm_project):
    text = charmm_project.read_text().replace("charmm_gui:\n  directory: charmm-gui-8471736604\n", "")
    charmm_project.write_text(text)
    with pytest.raises(MDWorkflowConfigError, match="charmm_gui.directory"):
        load_md_workflow_config(charmm_project)


def test_charmm_missing_directory_key_raises(charmm_project):
    text = charmm_project.read_text().replace(
        "charmm_gui:\n  directory: charmm-gui-8471736604\n", "charmm_gui:\n  {}\n",
    )
    charmm_project.write_text(text)
    with pytest.raises(MDWorkflowConfigError, match="charmm_gui.directory"):
        load_md_workflow_config(charmm_project)


def test_charmm_gui_unknown_key_raises(charmm_project):
    text = charmm_project.read_text() + "  bogus: 1\n"
    charmm_project.write_text(text.replace(
        "charmm_gui:\n  directory: charmm-gui-8471736604\n",
        "charmm_gui:\n  directory: charmm-gui-8471736604\n  bogus: 1\n",
    ))
    with pytest.raises(MDWorkflowConfigError, match="Unknown key"):
        load_md_workflow_config(charmm_project)


def test_charmm_gui_ligand_resname_override_resolves_the_project(charmm_project):
    """
    DD-122: `charmm_gui.ligand_resname` bypasses `_find_ligand_directory`'s
    content-sniffing auto-detection and locates the ligand directory by
    name directly -- proven here with a resname whose case differs from
    the fixture's own `lig/` directory name.
    """

    text = charmm_project.read_text().replace(
        "charmm_gui:\n  directory: charmm-gui-8471736604\n",
        "charmm_gui:\n  directory: charmm-gui-8471736604\n  ligand_resname: LIG\n",
    )
    charmm_project.write_text(text)
    cfg = load_md_workflow_config(charmm_project)
    assert cfg.charmm_gui_project is not None
    assert cfg.charmm_gui_project.ligand_rtf.name == "lig.rtf"


def test_charmm_force_field_rejects_unknown_keys(charmm_project):
    text = charmm_project.read_text().replace(
        "force_field:\n  family: CHARMM\n", "force_field:\n  family: CHARMM\n  acpype_bin: /path/to/acpype\n",
    )
    charmm_project.write_text(text)
    with pytest.raises(MDWorkflowConfigError, match="Unknown key"):
        load_md_workflow_config(charmm_project)


def test_charmm_openmm_rejects_ff_dir(charmm_project, tmp_path):
    """`ff_dir` is only meaningful for engine: gromacs -- OpenMM's own bundled charmm36.xml never uses it."""

    ff_dir = tmp_path / "charmm36-feb2026_cgenff-5.0.ff"
    ff_dir.mkdir()
    text = charmm_project.read_text().replace(
        "force_field:\n  family: CHARMM\n", f"force_field:\n  family: CHARMM\n  ff_dir: {ff_dir}\n",
    )
    charmm_project.write_text(text)
    with pytest.raises(MDWorkflowConfigError, match="Unknown key"):
        load_md_workflow_config(charmm_project)


def test_charmm_incomplete_directory_raises_charm_gui_project_error(charmm_project, tmp_path):
    """Directory-shape validation (DD-090 layout check) surfaces through config loading, not swallowed."""

    from dock2md.charmm_gui_project import CharmmGuiProjectError

    (tmp_path / "charmm-gui-8471736604" / "lig" / "lig.prm").unlink()
    with pytest.raises(CharmmGuiProjectError, match="does not match the one supported CHARMM-GUI layout"):
        load_md_workflow_config(charmm_project)


def test_charmm_unknown_family_value_still_rejected(gaff2_project):
    text = gaff2_project.read_text() + "engine: openmm\n"
    text = text.replace("family: GAFF2", "family: BOGUS")
    gaff2_project.write_text(text)
    with pytest.raises(MDWorkflowConfigError, match="not a known force-field family"):
        load_md_workflow_config(gaff2_project)


# ==========================================================
# DD-138: protocol.advanced parsing
# ==========================================================


def _config_with_advanced(tmp_path, advanced_block: str):
    text = (
        "complex: complex.pdb\n"
        "ligand:\n"
        "  identifier: LIG\n"
        "  reference: lig.sdf\n"
        "force_field:\n"
        "  family: GAFF2\n"
        "protocol:\n"
        + advanced_block +
        "output:\n"
        "  workspace: run_output\n"
    )
    (tmp_path / "complex.pdb").write_text("ATOM\n")
    (tmp_path / "lig.sdf").write_text("\n")
    path = tmp_path / "md.yaml"
    path.write_text(text)
    return path


def test_advanced_block_accepts_the_six_documented_keys(tmp_path):
    config = load_md_workflow_config(_config_with_advanced(tmp_path, (
        "  advanced:\n"
        "    tau_t_ps: 0.5\n"
        "    tau_p_ps: 5.0\n"
        "    compressibility_bar: 4.5e-5\n"
        "    emtol_kj_mol_nm: 250.0\n"
        "    energy_output_interval_ps: 4.0\n"
        "    cutoff_nm: 1.0\n"
    )))
    assert config.protocol["advanced"]["tau_t_ps"] == 0.5
    assert config.protocol["advanced"]["cutoff_nm"] == 1.0


def test_advanced_block_rejects_an_unknown_key(tmp_path):
    """
    Unlike the flat `protocol:` keys, this key set is CLOSED: every
    member maps to exactly one `.mdp` field, so a typo must surface as
    an error rather than being silently ignored.
    """

    with pytest.raises(MDWorkflowConfigError, match="advanced"):
        load_md_workflow_config(_config_with_advanced(tmp_path, (
            "  advanced:\n"
            "    tau_T_ps: 0.5\n"
        )))


@pytest.mark.parametrize("value", ["0", "-1.0"])
def test_advanced_block_rejects_a_non_positive_value(tmp_path, value):
    with pytest.raises(MDWorkflowConfigError, match="positive"):
        load_md_workflow_config(_config_with_advanced(tmp_path, (
            "  advanced:\n"
            f"    tau_t_ps: {value}\n"
        )))


def test_advanced_block_rejects_a_non_numeric_value(tmp_path):
    with pytest.raises(MDWorkflowConfigError):
        load_md_workflow_config(_config_with_advanced(tmp_path, (
            "  advanced:\n"
            "    tau_t_ps: fast\n"
        )))


def test_an_entirely_commented_out_advanced_block_still_loads(tmp_path):
    """
    This is the shipped template's own resting state: `advanced:` is
    present as documentation with every key commented out, which YAML
    parses as `None`. It must load and mean "no overrides", identical
    to omitting the block -- the template invariant that every [OFF]
    block stays valid.
    """

    config = load_md_workflow_config(_config_with_advanced(tmp_path, (
        "  advanced:\n"
        "    # tau_t_ps: 0.1\n"
    )))
    assert "advanced" not in config.protocol


def test_charmm_gromacs_accepts_the_converter_override(charmm_project, tmp_path):
    """DD-251 (F-24): the legacy family: CHARMM spelling carries it too."""

    ff_dir = tmp_path / "charmm36-feb2026_cgenff-5.0.ff"
    ff_dir.mkdir()
    text = charmm_project.read_text().replace("engine: openmm", "engine: gromacs").replace(
        "force_field:\n  family: CHARMM\n",
        f"force_field:\n  family: CHARMM\n  ff_dir: {ff_dir}\n"
        "  cgenff_charmm2gmx_script: /opt/cgenff_charmm2gmx\n",
    )
    charmm_project.write_text(text)
    assert load_md_workflow_config(charmm_project).cgenff_charmm2gmx_script == "/opt/cgenff_charmm2gmx"


def test_charmm_openmm_refuses_the_converter_override(charmm_project):
    text = charmm_project.read_text().replace(
        "force_field:\n  family: CHARMM\n",
        "force_field:\n  family: CHARMM\n  cgenff_charmm2gmx_script: /opt/cgenff_charmm2gmx\n",
    )
    charmm_project.write_text(text)
    with pytest.raises(MDWorkflowConfigError, match="only used on engine: gromacs"):
        load_md_workflow_config(charmm_project)

# ==========================================================
# F-22 / DD-267: engine: openmm refuses solvation it cannot build faithfully
# ==========================================================

_SOLVATION_BLOCK = (
    "solvation:\n"
    "  box:\n"
    "    type: {box}\n"
    "    distance_nm: 1.2\n"
    "  ions:\n"
    "    concentration_m: 0.0\n"
    "    positive: {pos}\n"
    "    negative: CL\n"
)


def test_openmm_refuses_triclinic_box_at_load(gaff2_project):
    gaff2_project.write_text(
        gaff2_project.read_text() + "engine: openmm\n" + _SOLVATION_BLOCK.format(box="triclinic", pos="NA"),
    )
    with pytest.raises(MDWorkflowConfigError, match="no OpenMM equivalent"):
        load_md_workflow_config(gaff2_project)


def test_openmm_refuses_unmapped_positive_ion_at_load(gaff2_project):
    gaff2_project.write_text(
        gaff2_project.read_text() + "engine: openmm\n" + _SOLVATION_BLOCK.format(box="cubic", pos="LI"),
    )
    with pytest.raises(MDWorkflowConfigError, match="not supported with engine: openmm"):
        load_md_workflow_config(gaff2_project)


def test_openmm_refusal_honours_cli_engine_override(gaff2_project):
    gaff2_project.write_text(gaff2_project.read_text() + _SOLVATION_BLOCK.format(box="triclinic", pos="NA"))
    load_md_workflow_config(gaff2_project)  # gromacs: triclinic is a real editconf box
    with pytest.raises(MDWorkflowConfigError, match="no OpenMM equivalent"):
        load_md_workflow_config(gaff2_project, cli_overrides={"engine": "openmm"})


def test_one_yaml_builds_the_same_declared_system_on_both_engines(gaff2_project):
    """F-22: the same YAML resolves to the same declared solvation on GROMACS and OpenMM,
    and OpenMM's realisation is that declaration -- not the backend's own 0.15 M NaCl cube."""
    from dock2md.preparation_engine import _solvation_provenance
    from dock2md.solvation import resolve_openmm_solvation, resolve_solvation_config

    gaff2_project.write_text(
        gaff2_project.read_text() + _SOLVATION_BLOCK.format(box="dodecahedron", pos="K"),
    )
    gmx_cfg = load_md_workflow_config(gaff2_project, cli_overrides={"engine": "gromacs"})
    omm_cfg = load_md_workflow_config(gaff2_project, cli_overrides={"engine": "openmm"})
    gmx_solv = resolve_solvation_config(gmx_cfg.solvation)
    omm_solv = resolve_solvation_config(omm_cfg.solvation)
    assert _solvation_provenance(gmx_solv, "tip3p") == _solvation_provenance(omm_solv, "tip3p")

    r = resolve_openmm_solvation(omm_solv)
    assert r.box_shape == "dodecahedron"
    assert r.positive_ion == "K+"
    assert r.ionic_strength_m == 0.0
    assert r.neutralize is True

