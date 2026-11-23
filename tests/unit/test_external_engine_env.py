"""
test_external_engine_env.py

`import openbabel` writes BABEL_LIBDIR/BABEL_DATADIR into os.environ,
pointing at this environment's Open Babel 3.x plugins. smina bundles its
own Open Babel, loads plugins from BABEL_LIBDIR, and with 3.x plugins
aborts with "malloc(): invalid size (unsorted)". The first compound of a
run docked before anything imported openbabel; every later one failed
(issue #172, found through an order-dependent autobox test). smina and
gnina must therefore run without those two variables.
"""

from __future__ import annotations

import subprocess

import pytest

from dock2md.docking_runner import DockingBox, PreparedReceptor, external_engine_env
from dock2md.exceptions import DockingRunnerError
from dock2md.gnina_runner import GninaRunner
from dock2md.smina_runner import SminaRunner

_BOX = DockingBox(center=(1.0, 2.0, 3.0), size=(20.0, 20.0, 20.0))


def test_external_engine_env_drops_only_the_in_process_openbabel_paths(monkeypatch):
    monkeypatch.setenv("BABEL_LIBDIR", "/env/lib/openbabel/3.2.1")
    monkeypatch.setenv("BABEL_DATADIR", "/env/share/openbabel/3.2.1")
    monkeypatch.setenv("KEEP_ME", "1")
    env = external_engine_env()
    assert "BABEL_LIBDIR" not in env and "BABEL_DATADIR" not in env
    assert env["KEEP_ME"] == "1"
    assert env["PATH"] == __import__("os").environ["PATH"]


@pytest.mark.parametrize(
    "runner_cls, module, bin_name",
    [
        (SminaRunner, "dock2md.smina_runner", "smina"),
        (GninaRunner, "dock2md.gnina_runner", "gnina"),
    ],
)
def test_engine_subprocess_does_not_inherit_openbabel_plugin_paths(
    monkeypatch, tmp_path, runner_cls, module, bin_name,
):
    monkeypatch.setenv("BABEL_LIBDIR", "/env/lib/openbabel/3.2.1")
    monkeypatch.setenv("BABEL_DATADIR", "/env/share/openbabel/3.2.1")
    seen = {}

    def fake_run(cmd, **kwargs):
        seen["env"] = kwargs.get("env")
        return subprocess.CompletedProcess(cmd, 1, stdout="", stderr="stop here")

    monkeypatch.setattr(f"{module}.resolve_binary", lambda name, override=None: f"/fake/{bin_name}")
    monkeypatch.setattr(f"{module}.subprocess.run", fake_run)

    ligand_path = tmp_path / "ligand.pdbqt"
    ligand_path.write_text("")
    with pytest.raises(DockingRunnerError):
        runner_cls(timeout=5).execute(
            PreparedReceptor(path=tmp_path / "receptor.pdbqt"), ligand_path, _BOX, tmp_path,
        )

    assert seen["env"] is not None, "the engine must get an explicit environment"
    assert "BABEL_LIBDIR" not in seen["env"]
    assert "BABEL_DATADIR" not in seen["env"]
