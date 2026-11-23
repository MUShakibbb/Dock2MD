"""
Review of 2026-11-12, finding F3: a time step beyond 2 fs with constraints other than
`all-bonds` (DD-063C's own Type A example) was refused only when `md run` reached the NVT stage,
after the system was built, while `validate-config` and `md prepare` accepted the same file. It is
now refused when the config is read, by calling the same function the run uses (not a copy).

Pattern: `test_dd356_production_frame_floor.py` (the same place in the loader).
"""

from __future__ import annotations

import shutil
import subprocess
import sys
from pathlib import Path

import pytest

from dock2md.exceptions import Dock2MDError
from dock2md.md_workflow_config import MDWorkflowConfigError, load_md_workflow_config

RECEPTOR = Path(__file__).parent.parent / "fixtures" / "rdock" / "1YET_receptor.pdb"


def _yaml(tmp_path: Path, protocol_block: str, engine: str = "gromacs") -> Path:
    shutil.copy(RECEPTOR, tmp_path / "receptor.pdb")
    path = tmp_path / "md.yaml"
    path.write_text(
        f"engine: {engine}\n"
        "force_field:\n  gaff2:\n    enabled: true\n"
        "input:\n  apo:\n    file: receptor.pdb\n"
        f"protocol:\n{protocol_block}"
        "output:\n  workspace: run_output\n",
        encoding="utf-8",
    )
    return path


@pytest.mark.parametrize("engine", ["gromacs", "openmm"])
def test_5_fs_with_h_bonds_is_refused_when_the_config_is_read(tmp_path, engine):
    path = _yaml(tmp_path, "  timestep_fs: 5.0\n  constraints: h-bonds\n", engine)
    with pytest.raises(MDWorkflowConfigError) as caught:
        load_md_workflow_config(path)
    text = str(caught.value)
    assert "protocol.timestep_fs" in text and "protocol.constraints" in text
    assert "all-bonds" in text


def test_a_beyond_2_fs_step_with_the_default_constraints_is_refused(tmp_path):
    # `constraints` unset means the run's own default, h-bonds.
    with pytest.raises(MDWorkflowConfigError):
        load_md_workflow_config(_yaml(tmp_path, "  timestep_fs: 4.0\n"))


@pytest.mark.parametrize("protocol_block", [
    "  timestep_fs: 2.0\n  constraints: h-bonds\n",
    "  timestep_fs: 2.0\n",
    "  timestep_fs: 4.0\n  constraints: all-bonds\n",
    "  constraints: h-bonds\n",
    "  production_length_ns: 0.05\n",
])
def test_consistent_combinations_still_load(tmp_path, protocol_block):
    assert load_md_workflow_config(_yaml(tmp_path, protocol_block)) is not None


def test_the_refusal_is_a_typed_error(tmp_path):
    with pytest.raises(Dock2MDError):
        load_md_workflow_config(_yaml(tmp_path, "  timestep_fs: 5.0\n  constraints: h-bonds\n"))


def test_validate_config_now_agrees_with_md_run(tmp_path):
    path = _yaml(tmp_path, "  timestep_fs: 5.0\n  constraints: h-bonds\n")
    result = subprocess.run(
        [sys.executable, "-m", "dock2md", "validate-config", str(path)],
        capture_output=True, text=True, timeout=120,
    )
    assert result.returncode != 0
    assert "timestep_fs" in (result.stdout + result.stderr)


def test_the_rule_is_the_runtime_functions_not_a_copy():
    """One rule, two layers: the config-read check delegates to execution_policy."""
    import inspect

    from dock2md import md_workflow_config

    source = inspect.getsource(md_workflow_config.refuse_inconsistent_timestep_constraints)
    assert "_validate_timestep_constraints" in source
