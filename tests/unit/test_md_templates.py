"""
test_md_templates.py

Real, pure-Python validation of the three shipped MD workflow templates
(`src/dock2md/templates/md_standard.yaml`/`md_apo.yaml`/`md_charmm.yaml`,
added alongside DD-071/DD-072, reduced from four to three by DD-177 --
`md_basic.yaml`/`md_quick_check.yaml` removed, `md_standard.yaml` is now
both the default template AND the standard/normal MD workflow) against
the actual current schema parser -- catches future schema drift
automatically rather than relying on a one-off manual check. No GROMACS/
ACPYPE/CGenFF execution -- only real YAML parsing and
`load_md_workflow_config`'s own type/business-rule validation, using
placeholder input files at exactly the paths/names the templates
themselves reference.

Protein-only (apo) MD has its own dedicated, standalone template
(`md_apo.yaml`) rather than a commented-out alternative inside
`md_standard.yaml` -- per explicit project-owner direction, apo mode
is common and important enough to deserve a real, live, directly
runnable file of its own.
"""

from __future__ import annotations

import re
import shutil
from pathlib import Path

import pytest
import yaml

import dock2md
from dock2md.md_workflow_config import load_md_workflow_config, MDWorkflowConfigError

#
# Derived from the IMPORTED package, not from this file's location, so the
# templates under test always belong to the parser under test. Those two
# can otherwise diverge: this repository ships an editable install whose
# `.pth` points at the canonical checkout, so running plain `pytest` from a
# git worktree reads the worktree's templates through the CANONICAL
# parser -- which fails loudly and misleadingly on any template using a
# vocabulary the older parser does not know yet.
#
TEMPLATES_DIR = Path(dock2md.__file__).resolve().parent / "templates"
_TEMPLATES_IN_THIS_CHECKOUT = (
    Path(__file__).resolve().parents[2] / "src" / "dock2md" / "templates"
)


# An installed wheel under test has no `src/` tree beside the tests: there the
# imported package IS the artifact and its templates are the ones to check, so
# only a checkout that has its own `src/` and imports another one is skipped.
if _TEMPLATES_IN_THIS_CHECKOUT.is_dir() and TEMPLATES_DIR != _TEMPLATES_IN_THIS_CHECKOUT:
    # Stop the whole module ONCE, with the fix -- rather than letting every
    # test below fail confusingly while validating another checkout's
    # templates against another checkout's parser. Silence here would be
    # worse than noise, so the reason names both trees and the exact
    # command that repairs the run.
    pytest.skip(
        f"pytest imported dock2md from {Path(dock2md.__file__).resolve().parent}, but "
        f"these tests live in {Path(__file__).resolve().parents[2]}. The editable "
        "install's .pth points at the canonical checkout, so this run would validate "
        "the wrong source tree. Re-run with PYTHONPATH="
        f"{Path(__file__).resolve().parents[2] / 'src'}",
        allow_module_level=True,
    )


# DD-200 (revised semantics): `md_standard.yaml` and `md_charmm.yaml` ship
# a LIVE `protocol.v2:` block, at exactly the defaults the code itself
# applies when a key is absent, alongside a live `version: v1`.
#
# The block is DATA, never a selector: `protocol.version` alone chooses
# the protocol, so this block is inert until `version` is changed. That
# is what lets a user prepare a v2 configuration while still running v1.
# `md_apo.yaml` deliberately does not carry it -- v2 is refused for apo
# systems, so shipping it there would advertise a config that cannot run.
_SHIPPED_V2_BLOCK = {
    "opening_force_constant_kj_mol_nm2": 4000.0,
    "restraint_release_ks": [2000.0, 1000.0, 0.0],
    "rmsd_tolerance_nm": [0.2, 0.3],
    "stage_sequence": "6stage_canonical",
    "solvent_relax_length_ps": 250.0,
    "thermalize_length_ps": 250.0,
    "density_relax_length_ps": 500.0,
    "restraint_release_window_ps": 200.0,
}


def _copy_with_placeholders(template_name: str, tmp_path: Path) -> Path:
    dst = tmp_path / template_name
    shutil.copy(TEMPLATES_DIR / template_name, dst)
    (tmp_path / "receptor.pdb").write_text("placeholder\n")
    (tmp_path / "docked_complex.pdb").write_text("placeholder\n")
    (tmp_path / "pose.pdb").write_text("placeholder\n")
    # DD-075: md_standard.yaml's live (uncommented) input key is now the
    # complex-only mode's 'complex' -- 'receptor'/'docked_complex'/'pose'
    # placeholders above are kept for md_apo.yaml (still 'receptor'-only)
    # and for anyone hand-testing a commented alternative in md_standard.yaml.
    (tmp_path / "complex.pdb").write_text("placeholder\n")
    (tmp_path / "reference_ligand.sdf").write_text("placeholder\n")
    # DD-177: md_charmm.yaml's default-enabled complex_cgenff mode needs these too.
    (tmp_path / "ligand.str").write_text("placeholder\n")
    (tmp_path / "ligand.mol2").write_text("placeholder\n")
    (tmp_path / "charmm36-feb2026_cgenff-5.0.ff").mkdir(exist_ok=True)
    return dst


@pytest.mark.parametrize("template_name", ["md_standard.yaml", "md_apo.yaml", "md_charmm.yaml"])
def test_template_exists(template_name):
    assert (TEMPLATES_DIR / template_name).exists()


def test_md_standard_validates_against_the_real_schema(tmp_path):
    cfg = load_md_workflow_config(_copy_with_placeholders("md_standard.yaml", tmp_path))
    assert cfg.mode == "complex"
    assert cfg.force_field_family == "GAFF2"

    # Every documented protocol key/default, exactly as written in the
    # template. DD-200 added the live `version` and `v2` entries; the v2
    # block is inert under v1 (see the inertness tests at the end).
    assert cfg.protocol == {
        "em_nsteps": 50000, "timestep_fs": 2.0, "constraints": "h-bonds",
        "temperature_k": 300.0, "tcoupl": "v-rescale",
        "pressure_bar": 1.0, "pcoupl": "c-rescale", "pcoupltype": "isotropic",
        "nvt_length_ps": 100.0, "npt_length_ps": 100.0,
        "production_length_ns": 10.0, "trajectory_interval_ps": 10.0,
        "version": "v1", "v2": _SHIPPED_V2_BLOCK,
    }
    # Every documented solvation key/default, exactly as commented in the template.
    assert cfg.solvation == {
        "box": {"type": "cubic", "distance_nm": 1.2},
        "ions": {"concentration_m": 0.0, "positive": "NA", "negative": "CL"},
    }
    # G5 added `ligand_rmsd` deliberately: the template header states the
    # list IS the default, so it must track DEFAULT_CAPABILITIES.
    assert cfg.analysis_capabilities == frozenset({
        "rmsd", "rmsf", "radius_of_gyration", "sasa", "interaction_persistence",
        "thermodynamics", "pca", "covariance", "dccm", "ligand_com",
        "ligand_rmsd", "dssp",
    })
    assert cfg.resume is False
    assert cfg.gmx_bin is None
    assert cfg.nt is None


def test_md_standard_resolved_protocol_is_accepted_by_execution_policy(tmp_path):
    """
    The documented protocol block must actually be a scientifically
    valid declaration -- no Type A/D refusal -- not just syntactically
    well-typed. Mirrors this session's own real-grompp verification
    standard, at the ExecutionPolicy layer (no GROMACS binary needed
    here; real grompp-level verification already covers this exact
    default protocol elsewhere, e.g. tests/integration/
    test_execution_policy_grompp.py).
    """

    from dock2md.execution_policy import ExecutionPolicy
    from dock2md.parameterization_backend import (
        GromacsLigandTopology, NativeLigandParameters, ParameterSource,
    )
    from dock2md.preparation_engine import PreparationProvenance, PreparedSystem

    cfg = load_md_workflow_config(_copy_with_placeholders("md_standard.yaml", tmp_path))

    native = NativeLigandParameters(
        backend_identity="fake", backend_tool_version="1.0",
        force_field_family=cfg.force_field_family, force_field_version="1.0",
        charge_method="fake", atom_typing_method="fake",
        source=ParameterSource.GENERATED,
        topology_path=Path("/nonexistent.top"), coordinate_path=Path("/nonexistent.gro"),
        parameter_quality_notes=(), backend_run_diagnostics="fake", net_charge=0.0,
    )
    topology = GromacsLigandTopology(
        itp_path=Path("/nonexistent.itp"), coordinate_path=Path("/nonexistent.gro"),
        exporter_identity="fake", exporter_tool_identity="fake", exporter_tool_version="1.0",
        native_parameters=native,
    )
    provenance = PreparationProvenance(
        ligand_topology=topology, receptor_source_path=Path("/nonexistent.pdb"),
        receptor_force_field="fake", ions_added={"NA": 0, "CL": 0}, gmx_version="fake",
    )
    prepared = PreparedSystem(
        topology_path=Path("/nonexistent/system.top"), coordinate_path=Path("/nonexistent/system.gro"),
        force_field_family=cfg.force_field_family, water_model="tip3p",
        declared_net_charge=0.0, actual_net_charge=0.0, provenance=provenance,
    )

    plan = ExecutionPolicy().build_plan(prepared, cfg.protocol)
    assert plan.em is not None
    assert plan.nvt is not None and plan.npt is not None and plan.production is not None


def test_md_standard_resolved_solvation_is_accepted(tmp_path):
    from dock2md.solvation import resolve_solvation_config

    cfg = load_md_workflow_config(_copy_with_placeholders("md_standard.yaml", tmp_path))
    resolved = resolve_solvation_config(cfg.solvation)
    assert resolved.box_type == "cubic"
    assert resolved.box_distance_nm == 1.2
    assert resolved.ion_concentration_m == 0.0
    assert resolved.ion_positive == "NA"
    assert resolved.ion_negative == "CL"


def test_md_apo_validates_against_the_real_schema(tmp_path):
    cfg = load_md_workflow_config(_copy_with_placeholders("md_apo.yaml", tmp_path))
    assert cfg.mode == "apo"
    # DD-167: md_apo.yaml no longer states an identifier. It derives from
    # the input filename stem, so `receptor.pdb` names the run `receptor`
    # -- a user who drops in `carbonic_anhydrase.pdb` gets that name with
    # nothing to configure.
    assert cfg.identifier == "receptor"
    assert cfg.force_field_family == "GAFF2"
    assert cfg.docked_complex_path is None
    assert cfg.reference_ligand_path is None

    # Every documented protocol/solvation key/default, exactly as
    # commented in the template -- identical schema to complex mode.
    assert cfg.protocol == {
        "em_nsteps": 50000, "timestep_fs": 2.0, "constraints": "h-bonds",
        "temperature_k": 300.0, "tcoupl": "v-rescale",
        "pressure_bar": 1.0, "pcoupl": "c-rescale", "pcoupltype": "isotropic",
        "nvt_length_ps": 100.0, "npt_length_ps": 100.0,
        "production_length_ns": 10.0, "trajectory_interval_ps": 10.0,
    }
    assert cfg.solvation == {
        "box": {"type": "cubic", "distance_nm": 1.2},
        "ions": {"concentration_m": 0.0, "positive": "NA", "negative": "CL"},
    }
    # The real apo default set -- sasa/interaction_persistence/ligand_com
    # all require a ligand and are refused in apo mode.
    assert cfg.analysis_capabilities == frozenset({
        "rmsd", "rmsf", "radius_of_gyration", "thermodynamics", "pca", "covariance", "dccm", "dssp",
    })
    assert cfg.resume is False


def test_md_apo_resolved_solvation_is_accepted(tmp_path):
    from dock2md.solvation import resolve_solvation_config

    cfg = load_md_workflow_config(_copy_with_placeholders("md_apo.yaml", tmp_path))
    resolved = resolve_solvation_config(cfg.solvation)
    assert resolved.box_type == "cubic"
    assert resolved.ion_positive == "NA"


def test_md_charmm_validates_against_the_real_schema(tmp_path):
    """
    DD-177: md_charmm.yaml's own default-enabled input mode is
    complex_cgenff (charmm36), not gaff2/complex -- distinct from the
    other two templates in force field, input mode, and the protocol/
    solvation defaults being byte-identical anyway (same shared
    engine-level defaults, just a different force field route).
    """

    cfg = load_md_workflow_config(_copy_with_placeholders("md_charmm.yaml", tmp_path))
    assert cfg.mode == "complex"
    assert cfg.force_field_family == "CGenFF"
    assert cfg.cgenff_str_path == tmp_path / "ligand.str"
    assert cfg.cgenff_mol2_path == tmp_path / "ligand.mol2"
    # DD-200: v2 is force-field agnostic, so the CHARMM/CGenFF template
    # carries the identical live block md_standard.yaml does.
    assert cfg.protocol == {
        "em_nsteps": 50000, "timestep_fs": 2.0, "constraints": "h-bonds",
        "temperature_k": 300.0, "tcoupl": "v-rescale",
        "pressure_bar": 1.0, "pcoupl": "c-rescale", "pcoupltype": "isotropic",
        "nvt_length_ps": 100.0, "npt_length_ps": 100.0,
        "production_length_ns": 10.0, "trajectory_interval_ps": 10.0,
        "version": "v1", "v2": _SHIPPED_V2_BLOCK,
    }
    assert cfg.solvation == {
        "box": {"type": "cubic", "distance_nm": 1.2},
        "ions": {"concentration_m": 0.0, "positive": "NA", "negative": "CL"},
    }


@pytest.mark.parametrize("template_name", ["md_standard.yaml", "md_apo.yaml", "md_charmm.yaml"])
def test_advanced_block_with_every_key_commented_is_a_safe_no_op(template_name, tmp_path):
    """
    Both templates ship `protocol.advanced:` as a visible, documented
    heading with all six keys commented out -- which YAML parses as
    `None`, not as an empty mapping. That must resolve identically to
    omitting the block entirely (no `advanced` key in the resolved
    protocol), never raise and never invent a default.

    The safety invariant from docs/YAML_DESIGN_PRINCIPLES.md principle
    4, in the one shape the MD schema actually has: this template has no
    `enabled:` switches, so "optional sub-block present but empty" is
    the invariant that applies.
    """

    cfg = load_md_workflow_config(_copy_with_placeholders(template_name, tmp_path))
    assert "advanced" not in cfg.protocol
    # DD-200 (revised semantics) changed this deliberately. `v2:` is no
    # longer a commented block: md_standard/md_charmm ship it LIVE at the
    # code's own defaults, so it IS present in the resolved config and is
    # inert rather than absent. md_apo still omits it entirely, because v2
    # is refused for apo systems. The `advanced:` half above is untouched.
    if template_name == "md_apo.yaml":
        assert "v2" not in cfg.protocol
    else:
        assert cfg.protocol["v2"] == _SHIPPED_V2_BLOCK


@pytest.mark.parametrize("template_name", ["md_standard.yaml", "md_apo.yaml", "md_charmm.yaml"])
def test_engine_written_live_resolves_to_the_omitted_default(template_name, tmp_path):
    """
    The UX redesign promoted `engine:` from a commented [OFF] line to live
    YAML, so a reader can answer "which engine am I using?" by scanning.
    That is only legitimate while the written value IS the default -- pin
    it, so promoting it can never silently become a behavior change.
    """

    cfg = load_md_workflow_config(_copy_with_placeholders(template_name, tmp_path))
    assert cfg.engine == "gromacs"


@pytest.mark.parametrize("template_name", ["md_standard.yaml", "md_apo.yaml", "md_charmm.yaml"])
def test_execution_written_live_resolves_to_the_omitted_defaults(template_name, tmp_path):
    """
    `replicas`/`gmx_bin`/`nt` were likewise promoted out of [OFF] comments
    so the execution surface is scannable. Each written value must resolve
    exactly as omitting the key did: replicas defaults to 1, and an
    explicit `null` for the two optional overrides must mean "unset", not
    the string "null".
    """

    cfg = load_md_workflow_config(_copy_with_placeholders(template_name, tmp_path))
    assert cfg.replicas == 1
    assert cfg.gmx_bin is None
    assert cfg.nt is None


@pytest.mark.parametrize("section", ["openmm", "analysis", "solvation"])
def test_an_empty_optional_section_heading_is_refused_not_a_no_op(section, tmp_path):
    """
    Records WHY the redesign could not make `openmm:` a visible heading
    with its keys commented underneath, the way `protocol.advanced:` is.

    Those sections are read with `_require_mapping`, and YAML parses a
    heading whose every child is commented out as `None`, not as an empty
    mapping -- so the heading alone is a hard config error. `protocol.
    advanced:` is special-cased to tolerate it; these three are not. If a
    future change makes any of them tolerant, this test fails and the
    section becomes eligible to ship visibly.
    """

    from dock2md.md_workflow_config import MDWorkflowConfigError

    (tmp_path / "complex.pdb").write_text("placeholder\n")
    (tmp_path / "reference_ligand.sdf").write_text("placeholder\n")
    config = tmp_path / "empty_section.yaml"
    config.write_text(
        "complex: complex.pdb\n"
        "ligand:\n  identifier: LIG\n  reference: reference_ligand.sdf\n"
        "force_field:\n  family: GAFF2\n"
        "output:\n  workspace: run_output\n"
        f"{section}:\n"
    )

    with pytest.raises(MDWorkflowConfigError, match=f"'{section}' must be a mapping"):
        load_md_workflow_config(config)


@pytest.mark.parametrize("selector", ["JZ4", "A:JZ4:601", "JZ4:601"])
def test_ligand_resname_accepts_every_form_md_standard_documents(selector):
    """
    `md_standard.yaml` tells the user `ligand.resname` accepts `JZ4`,
    `A:JZ4:601` or `JZ4:601`. An earlier revision of that template said
    the qualified forms were invalid, which was wrong and would have sent
    users away from the one form that disambiguates two copies of the same
    residue name. Pin all three so the documentation cannot drift again.

    Both halves are checked together on purpose (DD-132): selecting the
    ligand and removing it from the derived receptor are done by two
    different modules reading one predicate, and a disagreement between
    them silently duplicates the ligand rather than failing.
    """

    from dock2md.ligand_chemistry_restoration import select_ligand_lines
    from dock2md.md_receptor_extraction import filter_out_ligand_lines

    complex_text = (
        "ATOM      1  N   MET A   1      10.000  10.000  10.000  1.00 20.00           N\n"
        "HETATM  100  C1  JZ4 A 601      20.000  20.000  20.000  1.00 30.00           C\n"
        "HETATM  101  C2  JZ4 A 601      21.000  20.000  20.000  1.00 30.00           C\n"
        "HETATM  200  C1  GOL A 701      30.000  30.000  30.000  1.00 40.00           C\n"
        "END\n"
    )

    assert len(select_ligand_lines(complex_text, selector)) == 2
    kept = filter_out_ligand_lines(complex_text.splitlines(), selector)
    assert not [line for line in kept if "JZ4" in line]


def test_charmm_gui_ligand_resname_does_not_share_that_grammar(tmp_path):
    """
    `charmm_gui.ligand_resname` names a SUBDIRECTORY of the CHARMM-GUI
    job, not a residue inside a PDB, so it takes a bare name only. The
    template says so explicitly; this pins why. Assuming the three
    resname entry points share one grammar is exactly the mistake this
    guards against.
    """

    from dock2md.charmm_gui_project import _resolve_ligand_directory_by_resname

    project = tmp_path / "charmm-gui-job"
    (project / "jz4").mkdir(parents=True)

    assert _resolve_ligand_directory_by_resname(project, "JZ4") == project / "jz4"
    assert _resolve_ligand_directory_by_resname(project, "A:JZ4:601") is None
    assert _resolve_ligand_directory_by_resname(project, "JZ4:601") is None


@pytest.mark.parametrize("template_name", ["md_standard.yaml", "md_apo.yaml", "md_charmm.yaml"])
def test_optional_capabilities_uncomment_to_working_yaml(template_name, tmp_path):
    """
    The templates present optional settings as commented examples, so the
    user's whole gesture is "delete the leading '# '". Verify that gesture
    actually works for the optional analysis capability, rather than
    trusting that the indentation happens to line up.
    """

    source = (TEMPLATES_DIR / template_name).read_text()
    assert "    # - clustering" in source, "optional clustering entry missing"

    dst = _copy_with_placeholders(template_name, tmp_path)
    dst.write_text(source.replace("    # - clustering", "    - clustering"))

    cfg = load_md_workflow_config(dst)
    assert "clustering" in cfg.analysis_capabilities


@pytest.mark.parametrize("template_name", ["md_standard.yaml", "md_charmm.yaml"])
def test_complex_mode_templates_never_resolve_to_apo(template_name, tmp_path):
    """
    Apo mode is the dedicated md_apo.yaml template's job. Since DD-167,
    `md_standard.yaml` *shows* the apo input mode (with
    `enabled: false`) so the mode is discoverable in the reference
    template -- so a text scan for the word no longer means anything.
    Assert the resolved mode instead, which is what actually matters.
    """

    cfg = load_md_workflow_config(_copy_with_placeholders(template_name, tmp_path))
    assert cfg.mode == "complex"


def test_md_apo_is_the_only_template_that_enables_the_apo_input_mode(tmp_path):
    modes = {}
    for name in ("md_standard.yaml", "md_apo.yaml", "md_charmm.yaml"):
        sub = tmp_path / name
        sub.mkdir()
        modes[name] = load_md_workflow_config(_copy_with_placeholders(name, sub)).mode
    assert modes == {
        "md_standard.yaml": "complex", "md_apo.yaml": "apo", "md_charmm.yaml": "complex",
    }


@pytest.mark.parametrize("template_name", ["md_standard.yaml", "md_apo.yaml", "md_charmm.yaml"])
def test_every_shipped_template_uses_the_dd167_vocabulary(template_name):
    """
    The three templates must be one family. The old spelling still parses
    forever, but nothing Dock2MD *ships* should teach it.
    """

    text = (TEMPLATES_DIR / template_name).read_text()
    live = [line for line in text.splitlines() if line.strip() and not line.strip().startswith("#")]
    joined = "\n".join(live)

    assert "input:" in joined, f"{template_name} does not use the DD-167 input block"
    for superseded in ("family:", "docked_complex:", "mode: apo"):
        assert superseded not in joined, f"{template_name} still ships the pre-DD-167 '{superseded}'"




# ======================================================================
# DD-200 (revised semantics) -- `version` is the sole protocol selector,
# and the live `v2:` block is inert data until it is chosen
# ======================================================================


def _fake_prepared_system(force_field_family: str):
    """
    A minimal PreparedSystem good enough for `build_plan`, which reads
    the force-field family and nothing off disk. Mirrors the fixture
    `test_md_standard_resolved_protocol_is_accepted_by_execution_policy`
    builds inline.
    """

    from dock2md.parameterization_backend import (
        GromacsLigandTopology, NativeLigandParameters, ParameterSource,
    )
    from dock2md.preparation_engine import PreparationProvenance, PreparedSystem

    native = NativeLigandParameters(
        backend_identity="fake", backend_tool_version="1.0",
        force_field_family=force_field_family, force_field_version="1.0",
        charge_method="fake", atom_typing_method="fake",
        source=ParameterSource.GENERATED,
        topology_path=Path("/nonexistent.top"), coordinate_path=Path("/nonexistent.gro"),
        parameter_quality_notes=(), backend_run_diagnostics="fake", net_charge=0.0,
    )
    topology = GromacsLigandTopology(
        itp_path=Path("/nonexistent.itp"), coordinate_path=Path("/nonexistent.gro"),
        exporter_identity="fake", exporter_tool_identity="fake", exporter_tool_version="1.0",
        native_parameters=native,
    )
    provenance = PreparationProvenance(
        ligand_topology=topology, receptor_source_path=Path("/nonexistent.pdb"),
        receptor_force_field="fake", ions_added={"NA": 0, "CL": 0}, gmx_version="fake",
    )
    return PreparedSystem(
        topology_path=Path("/nonexistent/system.top"), coordinate_path=Path("/nonexistent/system.gro"),
        force_field_family=force_field_family, water_model="tip3p",
        declared_net_charge=0.0, actual_net_charge=0.0, provenance=provenance,
    )


@pytest.mark.parametrize("template_name", ["md_standard.yaml", "md_apo.yaml", "md_charmm.yaml"])
def test_no_shipped_template_selects_protocol_v2(template_name, tmp_path):
    """
    DD-200's central safety property, and CLAUDE.md section 5's standing
    prohibition ("do not add a shipped template, CLI default, or example
    that sets `version: v2`") expressed as a test rather than a promise.

    md_standard/md_charmm now ship the v2 SETTINGS visibly, which is the
    point of the revised design -- but visibility must never become
    selection. Every shipped template still resolves to v1.
    """

    cfg = load_md_workflow_config(_copy_with_placeholders(template_name, tmp_path))
    assert cfg.protocol.get("version", "v1") == "v1"


@pytest.mark.parametrize("template_name", ["md_standard.yaml", "md_charmm.yaml"])
def test_shipped_v2_block_is_live_and_carries_the_codes_own_defaults(template_name, tmp_path):
    """
    The revised DD-200 UX: the block is real YAML, not a wall of `#`, and
    every value equals the default the code applies when the key is
    absent. That equality is what makes switching `version: v1` -> `v2`
    safe without editing anything else, so it is pinned against the
    constants rather than against a copied literal.
    """

    from dock2md.execution_policy import (
        _V2_DEFAULT_OPENING_K_KJ_MOL_NM2,
        _V2_DEFAULT_RELEASE_LADDER_KJ_MOL_NM2,
        _V2_DEFAULT_RMSD_TOLERANCE_NM,
    )

    cfg = load_md_workflow_config(_copy_with_placeholders(template_name, tmp_path))
    v2 = cfg.protocol["v2"]

    assert v2 == _SHIPPED_V2_BLOCK
    assert v2["opening_force_constant_kj_mol_nm2"] == _V2_DEFAULT_OPENING_K_KJ_MOL_NM2
    assert tuple(v2["restraint_release_ks"]) == _V2_DEFAULT_RELEASE_LADDER_KJ_MOL_NM2
    assert tuple(v2["rmsd_tolerance_nm"]) == _V2_DEFAULT_RMSD_TOLERANCE_NM


def test_md_apo_does_not_ship_a_v2_block(tmp_path):
    """
    v2 is refused for apo systems, so advertising its settings in the apo
    template would document a configuration that cannot run.
    """

    cfg = load_md_workflow_config(_copy_with_placeholders("md_apo.yaml", tmp_path))
    assert "v2" not in cfg.protocol


def test_a_v2_block_under_v1_is_accepted_rather_than_refused(tmp_path):
    """
    The revised semantics, and a reversal of DD-200's first implementation:
    a `v2:` block present under `version: v1` is VALID. It has to be --
    the shipped template itself is exactly that combination, so refusing
    it would make Dock2MD's own default template fail to load.
    """

    path = _copy_with_placeholders("md_standard.yaml", tmp_path)
    path.write_text(path.read_text().replace(
        "    opening_force_constant_kj_mol_nm2: 4000.0",
        "    opening_force_constant_kj_mol_nm2: 1234.0",
    ))

    cfg = load_md_workflow_config(path)
    assert cfg.protocol["version"] == "v1"
    assert cfg.protocol["v2"]["opening_force_constant_kj_mol_nm2"] == 1234.0


def test_editing_the_v2_block_has_no_effect_on_the_v1_execution_plan(tmp_path):
    """
    The load-bearing inertness proof, and the reason this asserts on the
    resolved EXECUTION PLAN rather than merely on "no exception was
    raised": the risk the revised design accepts is that v2 settings are
    silently ignored under v1, so the guarantee that matters is that they
    genuinely cannot reach the v1 plan.

    Every v2 key is set to a wild value; the v1 plan must be identical to
    the one built from the untouched template.
    """

    from dock2md.execution_policy import ExecutionPolicy

    baseline_cfg = load_md_workflow_config(_copy_with_placeholders("md_standard.yaml", tmp_path))

    edited = tmp_path / "edited.yaml"
    text = (tmp_path / "md_standard.yaml").read_text()
    for original, wild in (
        ("opening_force_constant_kj_mol_nm2: 4000.0", "opening_force_constant_kj_mol_nm2: 99.0"),
        ("restraint_release_ks: [2000.0, 1000.0, 0.0]", "restraint_release_ks: [9.0, 8.0, 0.0]"),
        ("rmsd_tolerance_nm: [0.2, 0.3]", "rmsd_tolerance_nm: [0.01, 0.02]"),
        ("solvent_relax_length_ps: 250.0", "solvent_relax_length_ps: 7.0"),
        ("thermalize_length_ps: 250.0", "thermalize_length_ps: 7.0"),
        ("density_relax_length_ps: 500.0", "density_relax_length_ps: 7.0"),
        ("restraint_release_window_ps: 200.0", "restraint_release_window_ps: 7.0"),
    ):
        assert original in text, f"template no longer contains {original!r}"
        text = text.replace(original, wild)
    edited.write_text(text)

    edited_cfg = load_md_workflow_config(edited)
    assert edited_cfg.protocol["v2"]["opening_force_constant_kj_mol_nm2"] == 99.0, \
        "the edit did not reach the config, so this test would prove nothing"

    prepared = _fake_prepared_system(baseline_cfg.force_field_family)
    policy = ExecutionPolicy()
    assert policy.build_plan(prepared, edited_cfg.protocol) == \
        policy.build_plan(prepared, baseline_cfg.protocol)


def test_v2_is_selected_only_by_version_and_then_uses_the_supplied_values(tmp_path):
    """`version: v2` + a block -> those values are what v2 runs with."""

    path = _copy_with_placeholders("md_standard.yaml", tmp_path)
    path.write_text(path.read_text()
                    .replace("  version: v1", "  version: v2")
                    .replace("    opening_force_constant_kj_mol_nm2: 4000.0",
                             "    opening_force_constant_kj_mol_nm2: 3500.0"))

    cfg = load_md_workflow_config(path)
    assert cfg.protocol["version"] == "v2"
    assert cfg.protocol["v2"]["opening_force_constant_kj_mol_nm2"] == 3500.0


def test_v2_without_a_block_falls_back_to_the_standard_defaults(tmp_path):
    """
    `version: v2` with no `v2:` block at all must still be a complete,
    standard v2 protocol -- the "safe even if the user deletes it"
    property. Asserted through the real planner, not the raw config.
    """

    from dock2md.execution_policy import ExecutionPolicy, _V2_DEFAULT_OPENING_K_KJ_MOL_NM2

    path = _copy_with_placeholders("md_standard.yaml", tmp_path)
    text = (
        path.read_text()
        .replace("  version: v1", "  version: v2")
        .replace("    opening_force_constant_kj_mol_nm2: 4000.0", "")
        .replace("    restraint_release_ks: [2000.0, 1000.0, 0.0]", "")
        .replace("    rmsd_tolerance_nm: [0.2, 0.3]", "")
        .replace("    stage_sequence: 6stage_canonical", "")
        .replace("    solvent_relax_length_ps: 250.0", "")
        .replace("    thermalize_length_ps: 250.0", "")
        .replace("    density_relax_length_ps: 500.0", "")
        .replace("    restraint_release_window_ps: 200.0", "")
    )
    path.write_text(text)

    cfg = load_md_workflow_config(path)
    assert cfg.protocol["version"] == "v2"
    assert "v2" not in cfg.protocol, "an all-empty v2: block should resolve to None and be dropped"

    plan = ExecutionPolicy().build_plan_v2(
        _fake_prepared_system(cfg.force_field_family), cfg.protocol,
    )
    assert plan.solvent_relax.force_constant_kj_mol_nm2 == _V2_DEFAULT_OPENING_K_KJ_MOL_NM2
    assert plan.solvent_relax.stage_length_ps == 250.0


def test_an_invalid_version_value_is_still_a_hard_error(tmp_path):
    """The closed enum survives the refusal's removal."""

    path = _copy_with_placeholders("md_standard.yaml", tmp_path)
    path.write_text(path.read_text().replace("  version: v1", "  version: v3"))

    with pytest.raises(MDWorkflowConfigError, match="'protocol.version' must be one of"):
        load_md_workflow_config(path)


def test_the_v2_block_is_still_typo_checked_under_v1(tmp_path):
    """
    What replaces the withdrawn refusal. The block's own closed-set and
    scientific validation runs whenever it is present, regardless of the
    selected version -- so removing the refusal did not make the block a
    silent dumping ground.
    """

    path = _copy_with_placeholders("md_standard.yaml", tmp_path)
    path.write_text(path.read_text().replace(
        "    stage_sequence: 6stage_canonical",
        "    not_a_real_key: 1",
    ))

    with pytest.raises(MDWorkflowConfigError, match=r"Unknown key\(s\)"):
        load_md_workflow_config(path)


def test_a_non_monotonic_ladder_is_still_refused_under_v1(tmp_path):
    """The scientific check too, not just the typo check."""

    path = _copy_with_placeholders("md_standard.yaml", tmp_path)
    path.write_text(path.read_text().replace(
        "    restraint_release_ks: [2000.0, 1000.0, 0.0]",
        "    restraint_release_ks: [1000.0, 2000.0, 0.0]",
    ))

    with pytest.raises(MDWorkflowConfigError, match="monotonic decreasing"):
        load_md_workflow_config(path)


# --------------------------------------------------------------------
# DD-250 (F-18) -- md_apo.yaml loads with every force field it claims
# --------------------------------------------------------------------

def _md_apo_claimed_pairs() -> list[tuple[str, str]]:
    """(force_field, engine) pairs md_apo.yaml's own input banner claims."""

    text = (TEMPLATES_DIR / "md_apo.yaml").read_text(encoding="utf-8")
    match = re.search(r"^# Supported force fields and engines: (.+)$", text, re.M)
    assert match, "md_apo.yaml lost its 'Supported force fields and engines' banner"
    pairs = []
    for group in match.group(1).split(";"):
        parsed = re.fullmatch(r"\s*(.+?)\s*\((.+)\)\s*", group)
        assert parsed, f"unparseable banner group: {group!r}"
        for ff in parsed.group(1).split(","):
            for engine in parsed.group(2).split(","):
                pairs.append((ff.strip(), engine.strip()))
    return pairs


def _md_apo_with(tmp_path: Path, force_field: str, engine: str) -> Path:
    path = _copy_with_placeholders("md_apo.yaml", tmp_path)
    document = yaml.safe_load(path.read_text(encoding="utf-8"))
    document["engine"] = engine
    for name, block in document["force_field"].items():
        block["enabled"] = name == force_field
    if engine == "openmm":
        # The template's own instruction: thermodynamics is GROMACS-only.
        document["analysis"]["capabilities"] = [
            c for c in document["analysis"]["capabilities"] if c != "thermodynamics"
        ]
    path.write_text(yaml.safe_dump(document, sort_keys=False), encoding="utf-8")
    return path


def test_md_apo_banner_claims_every_force_field_block_it_ships():
    """The banner and the force_field blocks must not drift apart."""

    document = yaml.safe_load((TEMPLATES_DIR / "md_apo.yaml").read_text(encoding="utf-8"))
    claimed = {ff for ff, _ in _md_apo_claimed_pairs()}
    assert claimed == set(document["force_field"]) == {"gaff2", "openff", "charmm36"}


@pytest.mark.parametrize("force_field,engine", _md_apo_claimed_pairs())
def test_md_apo_loads_with_every_force_field_and_engine_it_claims(force_field, engine, tmp_path):
    """
    F-18: md_apo.yaml claimed charmm36 (gromacs) but the DD-167 loader
    refused it and suggested a nonexistent 'input.apo_cgenff'. Every claimed
    pair must load through the real loader as an apo run.
    """

    cfg = load_md_workflow_config(_md_apo_with(tmp_path, force_field, engine))
    assert cfg.mode == "apo"
    assert cfg.engine == engine
    assert cfg.docked_complex_path is None
    assert cfg.force_field_family == {"gaff2": "GAFF2", "openff": "OpenFF", "charmm36": "CGenFF"}[force_field]
    if force_field == "charmm36":
        assert cfg.cgenff_ff_dir.name == "charmm36-feb2026_cgenff-5.0.ff"
        assert cfg.cgenff_str_path is None and cfg.cgenff_resname is None
        assert cfg.cgenff_charmm2gmx_script is None


def test_md_apo_charmm36_on_openmm_is_refused_not_silently_amber14(tmp_path):
    """Not claimed by the banner, and would build an amber14 receptor labelled CGenFF."""

    assert ("charmm36", "openmm") not in _md_apo_claimed_pairs()
    with pytest.raises(MDWorkflowConfigError, match="GROMACS-only"):
        load_md_workflow_config(_md_apo_with(tmp_path, "charmm36", "openmm"))


# DD-177 removed `md_basic.yaml`/`md_quick_check.yaml` and renamed
# `md_advanced.yaml` to `md_standard.yaml`, but `md_standard.yaml`'s own
# header kept pointing at all three for weeks: a template a user opens first
# told them to run a file that does not exist. Comments are not validated by
# any parser, so this reads them as text.
_TEMPLATE_NAME_RE = re.compile(r"\bmd_[a-z0-9_]+\.yaml\b")


@pytest.mark.parametrize(
    "template", sorted(p.name for p in TEMPLATES_DIR.glob("*.yaml")),
)
def test_every_template_name_a_shipped_template_mentions_exists(template: str) -> None:
    text = (TEMPLATES_DIR / template).read_text(encoding="utf-8")
    shipped = {p.name for p in TEMPLATES_DIR.iterdir()}
    stale = sorted(set(_TEMPLATE_NAME_RE.findall(text)) - shipped)
    assert not stale, (
        f"{template} refers to template file(s) that are not shipped in "
        f"src/dock2md/templates/: {stale}. Shipped: "
        f"{sorted(n for n in shipped if n.startswith('md_'))}"
    )
