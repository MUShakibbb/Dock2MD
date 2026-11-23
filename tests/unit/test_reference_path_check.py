"""
DD-232 / issue #174: the reference-path consistency check's own contract.

The chemistry it runs is the real `screen` and `rank`, exercised by running
the tool on the frozen campaign. These tests pin what must never drift:
* the library path is the target's own recorded screen command with only
  the three I/O flags substituted;
* a target whose check cannot complete is absent from the flat JSON, so
  `run_experiment_b.py --evaluate` refuses it rather than assuming a pass;
* the exit code is non-zero unless every target is exactly 1.0.
"""

from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path

import pytest

BENCH = Path(__file__).resolve().parents[2] / "benchmark"


@pytest.fixture(scope="module")
def rpc():
    spec = importlib.util.spec_from_file_location("reference_path_check", BENCH / "reference_path_check.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules["reference_path_check"] = module
    spec.loader.exec_module(module)
    return module


def _write_manifest(target_dir: Path, command_line: str) -> None:
    (target_dir / "screen_out").mkdir(parents=True)
    (target_dir / "screen_out" / "run_manifest.json").write_text(
        json.dumps({"provenance": {"command_line": command_line}}), encoding="utf-8")


def test_recorded_screen_argv_is_read_from_the_frozen_manifest(rpc, tmp_path):
    _write_manifest(tmp_path, "-c screen --receptor /r.pdb --docking /d --ligand-dir /l "
                              "--engine vina --reference-id REFLIG -o /o --overwrite")
    argv = rpc.recorded_screen_argv(tmp_path)
    assert argv[0] == "screen"
    out = rpc.substitute(argv, {"--docking": "D", "--ligand-dir": "L", "-o": "O"})
    assert out == ["screen", "--receptor", "/r.pdb", "--docking", "D", "--ligand-dir", "L",
                   "--engine", "vina", "--reference-id", "REFLIG", "-o", "O", "--overwrite"]


def test_a_recorded_command_that_is_not_screen_is_refused(rpc, tmp_path):
    _write_manifest(tmp_path, "-c run --receptor /r.pdb")
    with pytest.raises(RuntimeError, match="not a screen run"):
        rpc.recorded_screen_argv(tmp_path)


def test_a_missing_io_flag_is_refused_not_appended(rpc):
    with pytest.raises(RuntimeError, match="no --ligand-dir"):
        rpc.substitute(["screen", "--docking", "d"], {"--docking": "D", "--ligand-dir": "L"})


def test_errors_are_absent_from_the_flat_json_and_the_run_fails(rpc, tmp_path, monkeypatch):
    results = {
        "a": {"target": "a", "jaccard": 1.0, "reason": None, "commands": []},
        "b": {"target": "b", "jaccard": 0.875, "reason": None, "commands": []},
        "c": {"target": "c", "jaccard": None, "reason": "RuntimeError: screen failed", "commands": []},
    }
    monkeypatch.setattr(rpc.A, "discover_targets", lambda root, requested: list(requested))
    monkeypatch.setattr(rpc, "check_target", lambda root, t, work: results[t])
    out = tmp_path / "check.json"
    rc = rpc.main(["--campaign-root", str(tmp_path), "--targets", "a", "b", "c",
                   "--out", str(out), "--work-dir", str(tmp_path / "w")])
    assert rc == 1
    assert json.loads(out.read_text()) == {"a": 1.0, "b": 0.875}
    details = json.loads(Path(str(out) + ".details.json").read_text())
    assert details["threshold"] == 1.0
    assert [d["target"] for d in details["targets"]] == ["a", "b", "c"]


def test_every_target_exactly_one_is_the_only_success(rpc, tmp_path, monkeypatch):
    monkeypatch.setattr(rpc.A, "discover_targets", lambda root, requested: list(requested))
    monkeypatch.setattr(rpc, "check_target",
                        lambda root, t, work: {"target": t, "jaccard": 1.0, "reason": None, "commands": []})
    rc = rpc.main(["--campaign-root", str(tmp_path), "--targets", "a", "b",
                   "--out", str(tmp_path / "c.json"), "--work-dir", str(tmp_path / "w")])
    assert rc == 0
