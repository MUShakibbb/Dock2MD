"""
Issue #118: helper subprocesses (Meeko, Open Babel, rbcavity, autogrid4)
run under the runner's configured timeout, as the engine call already does
(DD-058B). A hung helper fails its own step with a DockingRunnerError
rather than freezing the run with no failure record. `timeout=None` keeps
the previous unbounded behaviour.
"""

from __future__ import annotations

import subprocess
from pathlib import Path

import pytest

from dock2md import docking_runner
from dock2md.docking_runner import (
    LigandBatchRequest,
    _meeko_prepare_ligand_pdbqt,
    _meeko_prepare_ligands_pdbqt_batch,
    run_bounded,
)
from dock2md.exceptions import DockingRunnerError
from dock2md.ligand_preparer import LigandCandidate, LigandPreparer


def test_run_bounded_passes_the_timeout_and_converts_expiry():
    seen = {}

    def fake(cmd, **kwargs):
        seen.update(kwargs)
        raise subprocess.TimeoutExpired(cmd, kwargs["timeout"])

    with pytest.raises(DockingRunnerError, match="rbcavity exceeded the configured timeout of 7s"):
        run_bounded(fake, ["rbcavity"], timeout=7, what="rbcavity", cwd="/w")
    assert seen == {
        "capture_output": True,
        "text": True,
        "encoding": "utf-8",
        "errors": "replace",
        "timeout": 7,
        "cwd": "/w",
    }


def test_run_bounded_default_is_unbounded():
    seen = {}

    def fake(cmd, **kwargs):
        seen.update(kwargs)
        return subprocess.CompletedProcess(cmd, 0, "", "")

    run_bounded(fake, ["x"], timeout=None, what="x")
    assert seen["timeout"] is None


def test_a_hung_meeko_ligand_preparation_is_a_typed_failure(monkeypatch, tmp_path):
    monkeypatch.setattr(docking_runner, "resolve_binary", lambda name, **k: f"/fake/{name}")
    monkeypatch.setattr(subprocess, "run",
                        lambda cmd, **k: (_ for _ in ()).throw(subprocess.TimeoutExpired(cmd, k["timeout"])))
    with pytest.raises(DockingRunnerError, match="Meeko ligand preparation .* timeout of 3s"):
        _meeko_prepare_ligand_pdbqt(tmp_path / "l.sdf", tmp_path / "l.pdbqt", timeout=3)


def test_a_timed_out_batch_falls_back_so_only_the_hung_ligand_fails(monkeypatch, tmp_path):
    preparer = LigandPreparer(seed=1)
    ligands = {
        "OK": preparer.prepare(LigandCandidate(identifier="OK", id_source="user_supplied",
                                               original_format="smiles", smiles="CCO")),
        "HANG": preparer.prepare(LigandCandidate(identifier="HANG", id_source="user_supplied",
                                                 original_format="smiles", smiles="CCCO")),
    }
    batch = []
    for i, (name, lig) in enumerate(ligands.items()):
        ws = tmp_path / name
        ws.mkdir()
        batch.append(LigandBatchRequest(candidate_index=i, ligand=lig, workspace=ws))

    def fake_run(cmd, **kwargs):
        if "--multimol_outdir" in cmd:
            assert kwargs["timeout"] == 5 * 2  # one per-ligand budget per ligand
            raise subprocess.TimeoutExpired(cmd, kwargs["timeout"])
        sdf, out = Path(cmd[cmd.index("-i") + 1]), Path(cmd[cmd.index("-o") + 1])
        if "HANG" in sdf.name:
            raise subprocess.TimeoutExpired(cmd, kwargs["timeout"])
        out.write_text("REMARK fake pdbqt\n")
        return subprocess.CompletedProcess(cmd, 0, "", "")

    monkeypatch.setattr(docking_runner, "resolve_binary", lambda name, **k: f"/fake/{name}")
    monkeypatch.setattr(subprocess, "run", fake_run)

    results = _meeko_prepare_ligands_pdbqt_batch(batch, timeout=5)
    assert isinstance(results[0], Path) and results[0].exists()
    assert isinstance(results[1], DockingRunnerError)
    assert "timeout of 5s" in str(results[1])
