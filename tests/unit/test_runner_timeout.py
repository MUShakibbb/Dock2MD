"""
test_runner_timeout.py

DD-058B: a subprocess.TimeoutExpired from any of the five docking-
engine runner adapters' `execute()` must become an ordinary
`DockingRunnerError` -- the same failure type `RunEngine` already
catches per-compound (`run_engine.py`'s `docking_execution` stage) --
never an uncaught exception that would kill the whole batch. Each test
mocks ONLY `subprocess.run` (raising `TimeoutExpired`, exactly as the
real `subprocess` module does on a real timeout) and `resolve_binary`
(no real binary needed) -- everything else exercises real code.
"""

from __future__ import annotations

import subprocess
from pathlib import Path

import pytest

from dock2md.autodock4_runner import AutoDock4Runner
from dock2md.docking_runner import DockingBox, PreparedReceptor
from dock2md.exceptions import DockingRunnerError
from dock2md.gnina_runner import GninaRunner
from dock2md.rdock_runner import RDockRunner
from dock2md.smina_runner import SminaRunner
from dock2md.vina_runner import VinaRunner

_BOX = DockingBox(center=(1.0, 2.0, 3.0), size=(20.0, 20.0, 20.0))


def _timeout_run(*args, **kwargs):
    raise subprocess.TimeoutExpired(cmd=args[0] if args else kwargs.get("args"), timeout=kwargs.get("timeout"))


@pytest.mark.parametrize(
    "runner_cls, module, bin_name",
    [
        (VinaRunner, "dock2md.vina_runner", "vina"),
        (SminaRunner, "dock2md.smina_runner", "smina"),
        (GninaRunner, "dock2md.gnina_runner", "gnina"),
    ],
)
def test_autodock_family_execute_timeout_raises_docking_runner_error(
    monkeypatch, tmp_path, runner_cls, module, bin_name,
):
    monkeypatch.setattr(f"{module}.resolve_binary", lambda name, override=None: f"/fake/{bin_name}")
    monkeypatch.setattr(f"{module}.subprocess.run", _timeout_run)

    runner = runner_cls(timeout=5)
    receptor = PreparedReceptor(path=tmp_path / "receptor.pdbqt")
    ligand_path = tmp_path / "ligand.pdbqt"
    ligand_path.write_text("")

    with pytest.raises(DockingRunnerError, match="exceeded the configured timeout of 5s"):
        runner.execute(receptor, ligand_path, _BOX, tmp_path)


def test_vina_runner_passes_timeout_through_to_subprocess_run(monkeypatch, tmp_path):
    captured = {}

    def fake_run(cmd, **kwargs):
        captured.update(kwargs)
        out_path = Path(cmd[cmd.index("--out") + 1])
        out_path.write_text("")

        class _Result:
            returncode = 0
            stdout = ""
            stderr = ""

        return _Result()

    monkeypatch.setattr("dock2md.vina_runner.resolve_binary", lambda name, override=None: "/fake/vina")
    monkeypatch.setattr("dock2md.vina_runner.subprocess.run", fake_run)

    runner = VinaRunner(timeout=42)
    receptor = PreparedReceptor(path=tmp_path / "receptor.pdbqt")
    ligand_path = tmp_path / "ligand.pdbqt"
    ligand_path.write_text("")

    runner.execute(receptor, ligand_path, _BOX, tmp_path)

    assert captured["timeout"] == 42


def test_vina_runner_default_timeout_is_none(tmp_path):
    assert VinaRunner().timeout is None


def test_rdock_runner_execute_timeout_raises_docking_runner_error(monkeypatch, tmp_path):
    monkeypatch.setattr("dock2md.rdock_runner.resolve_binary", lambda name, override=None: "/fake/rbdock")
    monkeypatch.setattr("dock2md.rdock_runner.subprocess.run", _timeout_run)

    runner = RDockRunner(timeout=5)
    receptor = PreparedReceptor(
        path=tmp_path / "receptor.mol2",
        extra={"prm": tmp_path / "receptor.prm", "protocol_prm": tmp_path / "dock.prm"},
    )
    ligand_path = tmp_path / "ligand.sd"
    ligand_path.write_text("")

    with pytest.raises(DockingRunnerError, match="exceeded the configured timeout of 5s"):
        runner.execute(receptor, ligand_path, _BOX, tmp_path)


def test_autodock4_runner_execute_timeout_raises_docking_runner_error(monkeypatch, tmp_path):
    monkeypatch.setattr(
        "dock2md.autodock4_runner.resolve_binary", lambda name, override=None: "/fake/autodock4",
    )
    monkeypatch.setattr("dock2md.autodock4_runner.subprocess.run", _timeout_run)

    gpf_path = tmp_path / "receptor.gpf"
    gpf_path.write_text("ligand_types C N OA\n")
    fld_path = tmp_path / "receptor.maps.fld"
    fld_path.write_text("")

    runner = AutoDock4Runner(timeout=5)
    receptor = PreparedReceptor(
        path=tmp_path / "receptor.pdbqt",
        extra={"gpf": gpf_path, "fld": fld_path},
    )
    ligand_path = tmp_path / "ligand.pdbqt"
    ligand_path.write_text("TORSDOF 3\n")

    with pytest.raises(DockingRunnerError, match="exceeded the configured timeout of 5s"):
        runner.execute(receptor, ligand_path, _BOX, tmp_path)
