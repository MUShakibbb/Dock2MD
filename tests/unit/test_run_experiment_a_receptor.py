"""
test_run_experiment_a_receptor.py

Regression test for DD-187: `run_experiment_a.py`'s `rank_command()` never
passed `--receptor` to `dock2md rank`, but the g0/g1 templates' pose-form
`reference_compound` requires one to resolve the reference fingerprint
(`reference_resolution.py`). This surfaced only on first real execution --
`test_benchmark_arm_invariants.py` only parses the arm configs, it never
runs a real rank -- so it went undetected until Experiment A's actual
run-rank stage.

The fix reads the receptor path from the frozen `screen_out/run_manifest.json`
(covered by `checksums.sha256`)'s `provenance.command_line`, rather than
re-deriving a path convention: this makes the ranking receptor provably the
same file that produced the frozen poses.

Author
------
Md Misbah Uddin Shakib

Project
-------
Dock2MD
"""

from __future__ import annotations

import importlib.util
import json
import shlex
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).parent.parent.parent


def _module():
    if "run_experiment_a" in sys.modules:
        return sys.modules["run_experiment_a"]
    spec = importlib.util.spec_from_file_location(
        "run_experiment_a", REPO / "benchmark" / "run_experiment_a.py")
    mod = importlib.util.module_from_spec(spec)
    sys.modules["run_experiment_a"] = mod
    spec.loader.exec_module(mod)
    return mod


def _write_manifest(target_dir: Path, command_line: str | None):
    screen_out = target_dir / "screen_out"
    screen_out.mkdir(parents=True, exist_ok=True)
    manifest = {"provenance": {"command_line": command_line}} if command_line is not None \
        else {"provenance": {}}
    (screen_out / "run_manifest.json").write_text(json.dumps(manifest))


def test_extract_receptor_path_reads_the_frozen_provenance(tmp_path):
    mod = _module()
    receptor = tmp_path / "receptor.pdb"
    receptor.write_text("ATOM ...")
    target_dir = tmp_path / "thrombin"
    # A real recorded command line is `shlex.join`-quoted (see
    # run_manifest.capture_run_provenance), so the simulation quotes the
    # path the same way -- which is also what lets a Windows path's
    # backslashes survive the split.
    _write_manifest(
        target_dir,
        f"-c screen --receptor {shlex.quote(str(receptor))} --docking foo --engine vina",
    )
    assert mod.extract_receptor_path(target_dir) == receptor


def test_extract_receptor_path_refuses_when_flag_absent(tmp_path):
    mod = _module()
    target_dir = tmp_path / "thrombin"
    _write_manifest(target_dir, "-c screen --docking foo --engine vina")
    with pytest.raises(RuntimeError, match="no --receptor argument"):
        mod.extract_receptor_path(target_dir)


def test_extract_receptor_path_refuses_when_provenance_missing(tmp_path):
    mod = _module()
    target_dir = tmp_path / "thrombin"
    _write_manifest(target_dir, None)
    with pytest.raises(RuntimeError, match="no provenance.command_line"):
        mod.extract_receptor_path(target_dir)


def test_extract_receptor_path_refuses_when_receptor_file_is_gone(tmp_path):
    """The recorded path no longer exists on disk -- refuse, don't guess."""
    mod = _module()
    target_dir = tmp_path / "thrombin"
    missing_receptor = tmp_path / "does_not_exist" / "receptor.pdb"
    _write_manifest(
        target_dir,
        f"-c screen --receptor {shlex.quote(str(missing_receptor))} --docking foo",
    )
    with pytest.raises(RuntimeError, match="no longer exists on disk"):
        mod.extract_receptor_path(target_dir)


def test_rank_command_includes_the_receptor_flag(tmp_path):
    mod = _module()
    cmd = mod.rank_command(
        tmp_path / "g0.yaml", tmp_path / "interactions.csv",
        tmp_path / "out.csv", tmp_path / "receptor.pdb",
    )
    assert "--receptor" in cmd
    assert cmd[cmd.index("--receptor") + 1] == str(tmp_path / "receptor.pdb")
