"""
test_flexible_receptor_prep.py

Unit tests for DD-054B: real receptor preparation for flexible docking.
Structural (mocked-Meeko/mocked-binary) tests only -- no real docking,
per DD-054B PART 7. Covers:

* `RunConfig.flexible_residues` default/plumbing.
* `prepare_receptor` branching (flexible vs. rigid) for the three
  supported engines (vina/smina/gnina).
* `execute` command construction includes/omits `--flex`.
* Unsupported-engine rejection (autodock4/rdock), and that an empty
  `flexible_residues` leaves their existing rigid-only flow unaffected.
* `RunEngine` plumbing `RunConfig.flexible_residues` through to
  `DockingRunner.prepare_receptor`.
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
from dock2md.utils import RunConfig
from dock2md.vina_runner import VinaRunner


@pytest.fixture(autouse=True)
def _skip_box_receptor_overlap_check(monkeypatch):
    """F-20 / DD-256: these tests use a placeholder receptor path that is
    never read (receptor preparation is faked); the box/receptor overlap
    refusal is covered by tests/unit/test_box_receptor_overlap.py."""
    monkeypatch.setattr(
        "dock2md.run_engine.coordinator.require_box_encloses_receptor",
        lambda *a, **k: 0,
    )


_BOX = DockingBox(center=(0.0, 0.0, 0.0), size=(20.0, 20.0, 20.0))


# ---------- RunConfig ----------


def test_run_config_flexible_residues_defaults_empty(tmp_path):
    config = RunConfig(
        receptor=tmp_path / "r.pdb", ligands="dummy.sdf",
        csv_output=tmp_path / "out.csv", score_threshold=-7.0, box_center=(0.0, 0.0, 0.0),
    )
    assert config.flexible_residues == ()


def test_run_config_flexible_residues_accepts_explicit_tuple(tmp_path):
    config = RunConfig(
        receptor=tmp_path / "r.pdb", ligands="dummy.sdf",
        csv_output=tmp_path / "out.csv", score_threshold=-7.0,
        flexible_residues=("A:ARG132", "A:PRO146"), box_center=(0.0, 0.0, 0.0),
    )
    assert config.flexible_residues == ("A:ARG132", "A:PRO146")


# ---------- Vina/Smina/GNINA: prepare_receptor branching ----------


@pytest.mark.parametrize("runner_cls, module_path", [
    (VinaRunner, "dock2md.vina_runner"),
    (SminaRunner, "dock2md.smina_runner"),
    (GninaRunner, "dock2md.gnina_runner"),
])
def test_prepare_receptor_flexible_residues_invokes_flexible_prep(
    monkeypatch, tmp_path, runner_cls, module_path,
):
    captured = {}

    def fake_flexible_prep(receptor_path, out_basename, flexible_residues, *, timeout=None):
        captured["args"] = (receptor_path, out_basename, flexible_residues)
        captured["timeout"] = timeout
        rigid = out_basename.with_name(f"{out_basename.name}_rigid.pdbqt")
        flex = out_basename.with_name(f"{out_basename.name}_flex.pdbqt")
        return rigid, flex

    monkeypatch.setattr(f"{module_path}._meeko_prepare_flexible_receptor_pdbqt", fake_flexible_prep)

    receptor_path = tmp_path / "receptor.pdb"
    runner = runner_cls()
    result = runner.prepare_receptor(
        receptor_path, tmp_path, _BOX, flexible_residues=("A:ARG132",),
    )

    assert captured["args"] == (receptor_path, tmp_path / "receptor", ("A:ARG132",))
    assert result.path == tmp_path / "receptor_rigid.pdbqt"
    assert result.extra["flex_receptor"] == tmp_path / "receptor_flex.pdbqt"


@pytest.mark.parametrize("runner_cls, module_path", [
    (VinaRunner, "dock2md.vina_runner"),
    (SminaRunner, "dock2md.smina_runner"),
    (GninaRunner, "dock2md.gnina_runner"),
])
def test_prepare_receptor_no_flexible_residues_invokes_rigid_prep_unchanged(
    monkeypatch, tmp_path, runner_cls, module_path,
):
    """Default (no flexible_residues) reaches the existing rigid-only helper -- zero regression."""
    calls = []

    def fake_rigid_prep(receptor_path, out_basename, *, default_altloc=None, timeout=None, info=None):
        calls.append((receptor_path, out_basename, default_altloc))
        return out_basename.with_suffix(".pdbqt")

    def fail_if_called(*args, **kwargs):
        raise AssertionError("flexible prep must not be invoked when flexible_residues is empty")

    monkeypatch.setattr(f"{module_path}._meeko_prepare_receptor_pdbqt", fake_rigid_prep)
    monkeypatch.setattr(f"{module_path}._meeko_prepare_flexible_receptor_pdbqt", fail_if_called)

    receptor_path = tmp_path / "receptor.pdb"
    runner = runner_cls()
    result = runner.prepare_receptor(receptor_path, tmp_path, _BOX)

    assert calls == [(receptor_path, tmp_path / "receptor", None)]
    assert result.path == tmp_path / "receptor.pdbqt"
    assert result.extra == {}


# ---------- Vina/Smina/GNINA: execute() --flex flag ----------


@pytest.mark.parametrize("runner_cls, module_path, engine_name", [
    (VinaRunner, "dock2md.vina_runner", "vina"),
    (SminaRunner, "dock2md.smina_runner", "smina"),
    (GninaRunner, "dock2md.gnina_runner", "gnina"),
])
def test_execute_includes_flex_flag_when_receptor_has_flex_receptor(
    monkeypatch, tmp_path, runner_cls, module_path, engine_name,
):
    captured = {}

    def fake_run(cmd, **kwargs):
        captured["cmd"] = cmd
        out_path = Path(cmd[cmd.index("--out") + 1])
        out_path.write_text("ok")
        return subprocess.CompletedProcess(cmd, 0, stdout="", stderr="")

    monkeypatch.setattr(f"{module_path}.subprocess.run", fake_run)
    monkeypatch.setattr(f"{module_path}.resolve_binary", lambda name, override=None: f"/fake/{engine_name}")

    receptor = PreparedReceptor(
        path=tmp_path / "receptor_rigid.pdbqt",
        extra={"flex_receptor": tmp_path / "receptor_flex.pdbqt"},
    )
    runner = runner_cls()
    runner.execute(receptor, tmp_path / "ligand.pdbqt", _BOX, tmp_path)

    cmd = captured["cmd"]
    assert "--flex" in cmd
    assert str(tmp_path / "receptor_flex.pdbqt") == cmd[cmd.index("--flex") + 1]


@pytest.mark.parametrize("runner_cls, module_path, engine_name", [
    (VinaRunner, "dock2md.vina_runner", "vina"),
    (SminaRunner, "dock2md.smina_runner", "smina"),
    (GninaRunner, "dock2md.gnina_runner", "gnina"),
])
def test_execute_omits_flex_flag_for_rigid_only_receptor(
    monkeypatch, tmp_path, runner_cls, module_path, engine_name,
):
    captured = {}

    def fake_run(cmd, **kwargs):
        captured["cmd"] = cmd
        out_path = Path(cmd[cmd.index("--out") + 1])
        out_path.write_text("ok")
        return subprocess.CompletedProcess(cmd, 0, stdout="", stderr="")

    monkeypatch.setattr(f"{module_path}.subprocess.run", fake_run)
    monkeypatch.setattr(f"{module_path}.resolve_binary", lambda name, override=None: f"/fake/{engine_name}")

    receptor = PreparedReceptor(path=tmp_path / "receptor.pdbqt")
    runner = runner_cls()
    runner.execute(receptor, tmp_path / "ligand.pdbqt", _BOX, tmp_path)

    assert "--flex" not in captured["cmd"]


# ---------- AutoDock4/rDock: unsupported-engine rejection ----------


def test_autodock4_prepare_receptor_rejects_flexible_residues(tmp_path):
    runner = AutoDock4Runner()
    with pytest.raises(DockingRunnerError, match="not supported for the 'autodock4' engine"):
        runner.prepare_receptor(
            tmp_path / "receptor.pdb", tmp_path, _BOX, flexible_residues=("A:ARG132",),
        )


def test_rdock_prepare_receptor_rejects_flexible_residues(tmp_path):
    runner = RDockRunner()
    with pytest.raises(DockingRunnerError, match="not supported for the 'rdock' engine"):
        runner.prepare_receptor(
            tmp_path / "receptor.pdb", tmp_path, _BOX, flexible_residues=("A:ARG132",),
        )


def test_autodock4_prepare_receptor_without_flexible_residues_reaches_normal_flow(monkeypatch, tmp_path):
    """Empty flexible_residues (the default) must not trip the new rejection guard."""
    sentinel = DockingRunnerError("sentinel-normal-autodock4-flow-reached")

    def raise_sentinel(name, override=None):
        raise sentinel

    monkeypatch.setattr("dock2md.autodock4_runner.resolve_binary", raise_sentinel)
    runner = AutoDock4Runner()
    with pytest.raises(DockingRunnerError, match="sentinel-normal-autodock4-flow-reached"):
        runner.prepare_receptor(tmp_path / "receptor.pdb", tmp_path, _BOX)


def test_rdock_prepare_receptor_without_flexible_residues_reaches_normal_flow(monkeypatch, tmp_path):
    """Empty flexible_residues (the default) must not trip the new rejection guard."""
    sentinel = DockingRunnerError("sentinel-normal-rdock-flow-reached")

    def raise_sentinel(name, override=None):
        raise sentinel

    monkeypatch.setattr("dock2md.rdock_runner.resolve_binary", raise_sentinel)
    runner = RDockRunner()
    with pytest.raises(DockingRunnerError, match="sentinel-normal-rdock-flow-reached"):
        runner.prepare_receptor(tmp_path / "receptor.pdb", tmp_path, _BOX)


# ---------- RunEngine plumbing ----------


def test_run_engine_passes_flexible_residues_to_prepare_receptor(monkeypatch, tmp_path):
    import dock2md.run_engine as run_engine_module
    from dock2md.run_engine import RunEngine

    monkeypatch.setattr(run_engine_module, "discover_ligand_candidates", lambda *a, **k: [])

    captured = {}

    def fake_prepare_receptor(self, receptor_path, workspace, box, flexible_residues=()):
        captured["flexible_residues"] = flexible_residues
        return PreparedReceptor(path=workspace / "receptor.pdbqt")

    monkeypatch.setattr(VinaRunner, "prepare_receptor", fake_prepare_receptor)

    config = RunConfig(
        receptor=tmp_path / "receptor.pdb",
        ligands="unused.sdf",
        csv_output=tmp_path / "out.csv",
        score_threshold=-7.0,
        box_center=(0.0, 0.0, 0.0),
        engine="vina",
        flexible_residues=("A:ARG132", "A:PRO146"),
        overwrite=True,
    )
    RunEngine(config).run()

    assert captured["flexible_residues"] == ("A:ARG132", "A:PRO146")


def test_run_engine_passes_empty_flexible_residues_by_default(monkeypatch, tmp_path):
    import dock2md.run_engine as run_engine_module
    from dock2md.run_engine import RunEngine

    monkeypatch.setattr(run_engine_module, "discover_ligand_candidates", lambda *a, **k: [])

    captured = {}

    def fake_prepare_receptor(self, receptor_path, workspace, box, flexible_residues=()):
        captured["flexible_residues"] = flexible_residues
        return PreparedReceptor(path=workspace / "receptor.pdbqt")

    monkeypatch.setattr(VinaRunner, "prepare_receptor", fake_prepare_receptor)

    config = RunConfig(
        receptor=tmp_path / "receptor.pdb",
        ligands="unused.sdf",
        csv_output=tmp_path / "out.csv",
        score_threshold=-7.0,
        box_center=(0.0, 0.0, 0.0),
        engine="vina",
        overwrite=True,
    )
    RunEngine(config).run()

    assert captured["flexible_residues"] == ()
