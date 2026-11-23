"""
test_dd364_protocol_number_ranges.py

DD-364 (finding F-Y5/F-Y6 of the 0142946 qualification): the numeric `protocol:` keys were checked for
type only, and a string was accepted for every key. `production_length_ns: -1.0` generated
`nsteps = -500000`, which `mdrun` reads as "run until killed"; `timestep_fs: 0` and `timestep_fs: "ten"`
failed with a raw `ZeroDivisionError` / `TypeError` after the system was built. They are now refused
when the config is read, on every path that reads a protocol.
"""

from __future__ import annotations

import shutil
from pathlib import Path

import pytest

from dock2md.md_workflow_config import MDWorkflowConfigError, load_md_workflow_config

RECEPTOR = Path(__file__).parent.parent / "fixtures" / "rdock" / "1YET_receptor.pdb"


def _yaml(tmp_path: Path, protocol_lines: str) -> Path:
    shutil.copy(RECEPTOR, tmp_path / "receptor.pdb")
    path = tmp_path / "md.yaml"
    path.write_text(
        "engine: gromacs\n"
        "force_field:\n  gaff2:\n    enabled: true\n"
        "input:\n  apo:\n    file: receptor.pdb\n"
        f"protocol:\n{protocol_lines}"
        "output:\n  workspace: run_output\n",
        encoding="utf-8",
    )
    return path


BAD = [
    ("production_length_ns", "-1.0"),
    ("production_length_ns", "0"),
    ("timestep_fs", "0"),
    ("timestep_fs", "-2"),
    ("timestep_fs", '"ten"'),
    ("temperature_k", "-5"),
    ("temperature_k", "0"),
    ("trajectory_interval_ps", "0"),
    ("nvt_length_ps", "-1"),
    ("npt_length_ps", "-100"),
    ("pressure_bar", "-1"),
    ("em_nsteps", "-1"),
    ("em_nsteps", "5.5"),
    ("seed", "1.5"),
    ("seed", '"abc"'),
    ("production_length_ns", ".nan"),
    ("temperature_k", ".inf"),
]


@pytest.mark.parametrize("key, value", BAD)
def test_a_bad_protocol_number_is_refused_naming_the_key_and_value(tmp_path, key, value):
    path = _yaml(tmp_path, f"  {key}: {value}\n")
    with pytest.raises(MDWorkflowConfigError) as exc:
        load_md_workflow_config(path)
    assert f"protocol.{key}" in str(exc.value)


@pytest.mark.parametrize("key, value", [
    ("production_length_ns", "0.05"), ("timestep_fs", "2"), ("temperature_k", "300"),
    ("trajectory_interval_ps", "5"), ("nvt_length_ps", "0"), ("pressure_bar", "1"),
    ("em_nsteps", "5000"), ("seed", "-1"), ("seed", "42"),
])
def test_in_range_values_still_load(tmp_path, key, value):
    protocol = f"  {key}: {value}\n"
    if key != "production_length_ns":
        protocol += "  production_length_ns: 0.05\n"
    load_md_workflow_config(_yaml(tmp_path, protocol))


def test_a_negative_production_length_is_refused_before_it_can_become_unlimited_steps(tmp_path):
    with pytest.raises(MDWorkflowConfigError) as exc:
        load_md_workflow_config(_yaml(tmp_path, "  production_length_ns: -1.0\n"))
    assert "> 0" in str(exc.value) and "-1.0" in str(exc.value)


def test_validator_ignores_absent_keys():
    from dock2md.md_workflow_config import validate_protocol_numbers

    validate_protocol_numbers({})
    validate_protocol_numbers({"tcoupl": "v-rescale", "version": "v1"})


@pytest.mark.parametrize("template", ["md_standard.yaml", "md_charmm.yaml", "md_apo.yaml"])
def test_shipped_templates_protocol_numbers_are_in_range(template):
    import yaml
    import dock2md
    from dock2md.md_workflow_config import validate_protocol_numbers

    candidates = list(Path(dock2md.__file__).parent.rglob(template))
    if not candidates:
        pytest.skip(f"{template} not shipped in this tree")
    protocol = (yaml.safe_load(candidates[0].read_text(encoding="utf-8")) or {}).get("protocol") or {}
    validate_protocol_numbers({k: v for k, v in protocol.items() if k != "advanced" and k != "v2"})


@pytest.mark.parametrize("time_ns", [-1.0, 0.0])
def test_md_quick_refuses_a_non_positive_time(tmp_path, time_ns):
    from dock2md.md_quick_config import build_quick_md_config
    from dock2md.md_quick_config import QuickMDInputs

    (tmp_path / "complex.pdb").write_text("placeholder\n")
    (tmp_path / "ligand.sdf").write_text("placeholder\n")
    inputs = QuickMDInputs(
        complex_path=tmp_path / "complex.pdb", ligand_path=tmp_path / "ligand.sdf",
        str_path=None, mol2_path=None, ff_dir=None, offxml=None, forcefield=None,
        identifier=None, ligand_resname=None, time_ns=time_ns, temperature_k=None,
        workspace=tmp_path / "ws", resume=False, gmx_bin=None, nt=None, engine="gromacs",
    )
    with pytest.raises(MDWorkflowConfigError) as exc:
        build_quick_md_config(inputs)
    assert "protocol.production_length_ns" in str(exc.value)
