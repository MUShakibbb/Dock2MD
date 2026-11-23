"""
Issue #118: the Open Babel calls made while LOADING a ligand library (PDB
ligand perception, multi-record MOL2 split) run under the run's
`docking.timeout` -- the same key the docking helpers use, never a second
knob. A multi-record split gets one per-compound budget per record, the
Meeko-batch rule. `None` keeps them unbounded.
"""

from __future__ import annotations

import subprocess
from pathlib import Path

import pytest

import dock2md.ligand_preparer as lp
from dock2md.exceptions import LigandPreparationError


@pytest.fixture
def fake_obabel(monkeypatch):
    seen = {}
    monkeypatch.setattr(lp, "resolve_binary", lambda name, **k: "/fake/obabel", raising=False)

    def fake_run(cmd, **kwargs):
        seen.setdefault("timeouts", []).append(kwargs.get("timeout"))
        if kwargs.get("timeout") is None:  # as the real call: no budget, no expiry
            return subprocess.CompletedProcess(cmd, 1, "", "fake obabel failure")
        raise subprocess.TimeoutExpired(cmd, kwargs["timeout"])

    monkeypatch.setattr(subprocess, "run", fake_run)
    return seen


def _pdb(path: Path) -> Path:
    path.write_text("HETATM    1  C1  LIG A   1       0.000   0.000   0.000  1.00  0.00           C\nEND\n")
    return path


def test_pdb_ligand_perception_is_bounded_and_refuses_on_expiry(fake_obabel, tmp_path):
    with pytest.raises(LigandPreparationError, match=r"Open Babel perception .* 12s"):
        lp.load_pdb_ligand_source(_pdb(tmp_path / "l.pdb"), timeout=12)
    assert fake_obabel["timeouts"] == [12]


def test_mol2_split_budget_scales_with_the_record_count(fake_obabel, tmp_path):
    mol2 = tmp_path / "lib.mol2"
    mol2.write_text("@<TRIPOS>MOLECULE\na\n" * 3)
    with pytest.raises(LigandPreparationError, match="3 records"):
        lp.load_mol2_ligand_library(mol2, timeout=5)
    assert fake_obabel["timeouts"] == [15]


def test_discovery_threads_the_timeout_into_a_directory_of_pdb_ligands(fake_obabel, tmp_path):
    d = tmp_path / "ligs"
    d.mkdir()
    _pdb(d / "a.pdb")
    with pytest.raises(LigandPreparationError):
        lp.discover_ligand_candidates(d, timeout=9)
    assert fake_obabel["timeouts"] == [9]


def test_no_timeout_keeps_the_unbounded_default(fake_obabel, tmp_path):
    with pytest.raises(LigandPreparationError):
        lp.load_pdb_ligand_source(_pdb(tmp_path / "l.pdb"))
    assert fake_obabel["timeouts"] == [None]


def test_run_engine_passes_docking_timeout_to_library_discovery(monkeypatch, tmp_path):
    import dock2md.run_engine as run_engine_module
    from dock2md.run_engine import RunEngine
    from dock2md.utils import RunConfig

    class Stop(Exception):
        pass

    captured = {}

    def fake_discover(*args, **kwargs):
        captured.update(kwargs)
        raise Stop

    monkeypatch.setattr(run_engine_module, "discover_ligand_candidates", fake_discover)
    fixtures = Path(__file__).resolve().parents[1] / "fixtures" / "cid3152"
    config = RunConfig(
        receptor=fixtures / "receptor.pdbqt", ligands="unused",
        csv_output=tmp_path / "i.csv", score_threshold=0.0,
        box_center=(0.0, 0.0, 0.0), box_size=(20.0, 20.0, 20.0), engine="vina",
        runner_kwargs={"vina_bin": "/fake/vina", "timeout": 7.0},
    )
    with pytest.raises(Stop):
        RunEngine(config).run()
    assert captured["timeout"] == 7.0
