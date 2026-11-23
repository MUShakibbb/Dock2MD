"""
test_dd249_config_silent_gaps.py

DD-249: MD YAML mistakes that used to load cleanly are refused when the
YAML is read, and `dock2md validate-config` checks an MD YAML as well as a
workflow YAML. Every case goes through the real loader or the real CLI.
"""

from __future__ import annotations

import sys

import pytest

from dock2md.analysis_engine import KNOWN_CAPABILITIES, LIGAND_REQUIRED_CAPABILITIES
from dock2md.cli import CLI
from dock2md.md_workflow_config import MDWorkflowConfigError, load_md_workflow_config
from dock2md.validate_config import detect_config_kind, validate_config_file

COMPLEX = """\
receptor: receptor.pdb
ligand:
  identifier: JZ4
  docked_complex: docked_complex.pdb
  reference: reference_ligand.sdf
force_field:
  family: GAFF2
protocol:
  temperature_k: 300.0
  production_length_ns: 0.05
analysis:
  capabilities: [rmsd, rmsf]
output:
  workspace: run_output
"""

APO = """\
system:
  mode: apo
  identifier: APO1
receptor: receptor.pdb
force_field:
  family: GAFF2
protocol:
  production_length_ns: 0.05
analysis:
  capabilities: [rmsd, reference_interactions]
  expected_interactions: expected.yaml
output:
  workspace: run_output
"""

NEW_INPUT = """\
input:
  complex:
    enabled: true
    file: docked_complex.pdb
    {chemistry}
force_field:
  family: GAFF2
protocol:
  production_length_ns: 0.05
output:
  workspace: run_output
"""


def _project(tmp_path, text):
    for name in ("receptor.pdb", "docked_complex.pdb", "reference_ligand.sdf", "expected.yaml"):
        (tmp_path / name).write_text("placeholder\n")
    path = tmp_path / "project.yaml"
    path.write_text(text)
    return path


# ---- flat protocol keys -------------------------------------------------

def test_misspelt_protocol_key_is_refused_not_ignored(tmp_path):
    path = _project(tmp_path, COMPLEX.replace("temperature_k: 300.0", "temperture_k: 350.0"))
    with pytest.raises(MDWorkflowConfigError, match=r"Unknown key\(s\) \['temperture_k'\] in 'protocol'"):
        load_md_workflow_config(path)


def test_every_documented_flat_protocol_key_still_loads(tmp_path):
    block = (
        "  version: v1\n  temperature_k: 310.0\n  pressure_bar: 1.0\n  timestep_fs: 2.0\n"
        "  constraints: h-bonds\n  tcoupl: v-rescale\n  pcoupl: C-rescale\n"
        "  pcoupltype: isotropic\n  seed: 7\n  em_nsteps: 1000\n  nvt_length_ps: 10\n"
        "  npt_length_ps: 10\n  production_length_ns: 0.05\n  trajectory_interval_ps: 10\n"
    )
    text = COMPLEX.replace("  temperature_k: 300.0\n  production_length_ns: 0.05\n", block)
    cfg = load_md_workflow_config(_project(tmp_path, text))
    assert cfg.protocol["temperature_k"] == 310.0
    assert cfg.protocol["seed"] == 7


# ---- analysis capabilities ----------------------------------------------

def test_unknown_capability_is_refused_at_load_time(tmp_path):
    path = _project(tmp_path, COMPLEX.replace("[rmsd, rmsf]", "[rmsd, hbond_lifetimes]"))
    with pytest.raises(MDWorkflowConfigError, match="Unknown analysis capability"):
        load_md_workflow_config(path)


def test_opt_in_and_deferred_capabilities_are_known():
    assert {"clustering", "reference_interactions", "water_site", "mmpbsa"} <= KNOWN_CAPABILITIES


def test_apo_refuses_opt_in_ligand_capability(tmp_path):
    # The loader's apo refusal used DEFAULT - DEFAULT_APO, which has no
    # opt-in capabilities in it, so this used to load.
    assert "reference_interactions" in LIGAND_REQUIRED_CAPABILITIES
    with pytest.raises(MDWorkflowConfigError, match="require a ligand"):
        load_md_workflow_config(_project(tmp_path, APO))


# ---- ligand_chemistry alias ---------------------------------------------

def test_ligand_chemistry_is_an_exact_alias_of_reference(tmp_path):
    (tmp_path / "a").mkdir()
    (tmp_path / "b").mkdir()
    alias = load_md_workflow_config(_project(
        tmp_path / "a", NEW_INPUT.format(chemistry="ligand_chemistry: reference_ligand.sdf"),
    ))
    plain = load_md_workflow_config(_project(
        tmp_path / "b", NEW_INPUT.format(chemistry="reference: reference_ligand.sdf"),
    ))
    assert alias.reference_ligand_path.name == plain.reference_ligand_path.name == "reference_ligand.sdf"
    assert alias.protocol == plain.protocol
    assert alias.analysis_capabilities == plain.analysis_capabilities


def test_ligand_chemistry_and_reference_together_are_refused(tmp_path):
    text = NEW_INPUT.format(
        chemistry="ligand_chemistry: reference_ligand.sdf\n    reference: reference_ligand.sdf",
    )
    with pytest.raises(MDWorkflowConfigError, match="both name the chemistry authority"):
        load_md_workflow_config(_project(tmp_path, text))


# ---- validate-config ----------------------------------------------------

def test_detects_md_yaml(tmp_path):
    assert detect_config_kind(_project(tmp_path, COMPLEX)) == "md"


def test_validate_config_file_reports_md_error(tmp_path):
    path = _project(tmp_path, COMPLEX.replace("temperature_k", "temperture_k"))
    kind, report = validate_config_file(path)
    assert kind == "md"
    assert not report.ok
    assert "temperture_k" in report.errors[0]


def test_ambiguous_yaml_is_refused_not_guessed(tmp_path):
    path = tmp_path / "x.yaml"
    path.write_text("output:\n  workspace: out\n")  # a key both loaders share
    _kind, report = validate_config_file(path)
    assert not report.ok
    assert "--kind" in report.errors[0]


def _cli(monkeypatch, *argv):
    monkeypatch.setattr(sys, "argv", ["dock2md", *argv])
    return CLI().run()


def test_cli_validate_config_accepts_valid_md_yaml(tmp_path, monkeypatch, capsys):
    path = _project(tmp_path, COMPLEX)
    assert _cli(monkeypatch, "validate-config", str(path)) == 0
    assert "valid md config" in capsys.readouterr().out


def test_cli_validate_config_refuses_md_typo(tmp_path, monkeypatch, capsys):
    path = _project(tmp_path, COMPLEX.replace("temperature_k", "temperture_k"))
    assert _cli(monkeypatch, "validate-config", str(path), "--kind", "md") == 1
    assert "temperture_k" in capsys.readouterr().out


# ---- drift guard --------------------------------------------------------

def test_closed_protocol_set_matches_what_the_package_reads():
    """
    The closed set is hand-written, so pin it to the source: every flat
    `protocol` key any module reads must be accepted, and every accepted
    key must be read somewhere. A new `protocol.get("x")` in
    `ExecutionPolicy` without a matching entry fails here, not in a run.
    """

    import re
    from pathlib import Path

    import dock2md
    from dock2md.md_workflow_config import _PROTOCOL_FLAT_KEYS

    pattern = re.compile(r'protocol\w*\.get\(\s*"([a-z_0-9]+)"|protocol\w*\[\s*"([a-z_0-9]+)"\s*\]')
    read = set()
    for source in Path(dock2md.__file__).parent.rglob("*.py"):
        for match in pattern.finditer(source.read_text(encoding="utf-8")):
            read.add(match.group(1) or match.group(2))
    read -= {"advanced", "v2"}
    assert read <= _PROTOCOL_FLAT_KEYS, f"read but refused by the loader: {sorted(read - _PROTOCOL_FLAT_KEYS)}"
    assert _PROTOCOL_FLAT_KEYS <= read, f"accepted but never read: {sorted(_PROTOCOL_FLAT_KEYS - read)}"
