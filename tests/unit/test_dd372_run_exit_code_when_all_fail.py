"""
test_dd372_run_exit_code_when_all_fail.py

DD-372 (finding F-D4 of the 0142946 qualification): `dock2md run` exited 0 when every compound failed
(vina exit 1, no output, junk, truncated), with "0 ranked" in the log and a manifest describing a
docking run that produced nothing. `interactions` (DD-331) and `batch` (DD-263/DD-278) already refuse
that; `run` now does too, after writing every artifact.
"""

from __future__ import annotations

from types import SimpleNamespace

import pytest

import dock2md.run_engine as run_engine_module
from dock2md.docking_runner import PreparedReceptor, prepare_ligands_sequentially
from dock2md.exceptions import DockingRunnerError, LigandPreparationError
from dock2md.ligand_preparer import LigandCandidate
from dock2md.run_engine import RunEngine
from dock2md.utils import RunConfig
from dock2md.vina_runner import VinaRunner


@pytest.fixture(autouse=True)
def _skip_box_receptor_overlap_check(monkeypatch):
    monkeypatch.setattr("dock2md.run_engine.coordinator.require_box_encloses_receptor", lambda *a, **k: 0)


def _candidate(identifier):
    return LigandCandidate(
        identifier=identifier, id_source="user_supplied", original_format="smiles",
        smiles="CC(=O)OC1=CC=CC=C1C(=O)O",
    )


def _config(tmp_path):
    return RunConfig(
        receptor=tmp_path / "receptor.pdb", ligands="unused.sdf", csv_output=tmp_path / "out.csv",
        score_threshold=-7.0, box_center=(0.0, 0.0, 0.0), engine="vina", overwrite=True,
    )


def _fake_run(monkeypatch, tmp_path, outcomes):
    """`outcomes` maps identifier -> 'fail' (ligand preparation raises) or 'gated' (docks, fails the gate)."""
    from unittest.mock import MagicMock

    from dock2md.docking_engine_adapter import VinaEngineAdapter
    from dock2md.ligand_preparer import PreparedLigand
    from dock2md.models import DockingScore, ScoreDirection

    monkeypatch.setattr(
        run_engine_module, "discover_ligand_candidates",
        lambda *a, **k: [_candidate(name) for name in outcomes],
    )
    monkeypatch.setattr(
        VinaRunner, "prepare_receptor",
        lambda self, receptor_path, workspace, box, flexible_residues=(): PreparedReceptor(
            path=workspace / "receptor.pdbqt"),
    )

    def fake_prepare(self, candidate):
        if outcomes[candidate.identifier] == "fail":
            raise LigandPreparationError(f"sentinel failure for {candidate.identifier}")
        prepared = MagicMock(spec=PreparedLigand)
        prepared.write_sdf.return_value = tmp_path / "unused_ref.sdf"
        return prepared

    monkeypatch.setattr(run_engine_module.LigandPreparer, "prepare", fake_prepare)
    monkeypatch.setattr(VinaRunner, "prepare_ligand", lambda self, prepared, workspace: workspace / "ligand.pdbqt")
    monkeypatch.setattr(VinaRunner, "prepare_ligands", lambda self, batch: prepare_ligands_sequentially(self, batch))

    def fake_execute(self, receptor, ligand_path, box, workspace):
        out = workspace / "out.pdbqt"
        out.write_text("")
        return out

    monkeypatch.setattr(VinaRunner, "execute", fake_execute)

    def fake_scan_scores(self, units):
        record = MagicMock()
        record.pose, record.container_entry, record.raw_scores = 1, None, None
        record.score = DockingScore(
            engine="vina", name="docking_score", value=100.0,
            direction=ScoreDirection.LOWER_IS_BETTER, units="kcal/mol",
        )
        return [record], []

    monkeypatch.setattr(VinaEngineAdapter, "scan_scores", fake_scan_scores)


def test_a_run_in_which_every_compound_fails_is_an_error_and_still_writes_its_outputs(monkeypatch, tmp_path):
    _fake_run(monkeypatch, tmp_path, {"A": "fail", "B": "fail"})
    with pytest.raises(DockingRunnerError, match=r"No compound was processed successfully -- 0 of 2 processed compound\(s\)"):
        RunEngine(_config(tmp_path)).run()
    summary = (tmp_path / "out.summary.csv").read_text()
    assert summary.count(",failed,") == 2


def test_one_failure_among_gated_compounds_is_not_an_error(monkeypatch, tmp_path):
    _fake_run(monkeypatch, tmp_path, {"A": "fail", "B": "gated"})
    RunEngine(_config(tmp_path)).run()


def test_a_run_in_which_everything_is_gated_is_not_an_error(monkeypatch, tmp_path):
    _fake_run(monkeypatch, tmp_path, {"A": "gated", "B": "gated"})
    RunEngine(_config(tmp_path)).run()


def test_the_check_ignores_an_empty_run_and_a_resumed_one():
    from dock2md.run_engine.coordinator import refuse_if_nothing_succeeded

    summary = SimpleNamespace(name="out.summary.csv")
    refuse_if_nothing_succeeded(SimpleNamespace(summarized=0, succeeded=0, summary_path=summary), resuming=False)
    refuse_if_nothing_succeeded(SimpleNamespace(summarized=3, succeeded=0, summary_path=summary), resuming=True)
    refuse_if_nothing_succeeded(SimpleNamespace(summarized=3, succeeded=1, summary_path=summary), resuming=False)
    with pytest.raises(DockingRunnerError):
        refuse_if_nothing_succeeded(SimpleNamespace(summarized=3, succeeded=0, summary_path=summary), resuming=False)


def test_the_refusal_says_how_to_run_it_again():
    """The run is stamped complete (resume machinery, unchanged), so the message must say a re-run needs --overwrite."""
    from types import SimpleNamespace

    from dock2md.exceptions import DockingRunnerError
    from dock2md.run_engine.coordinator import refuse_if_nothing_succeeded

    from pathlib import Path

    writer = SimpleNamespace(summarized=3, succeeded=0, summary_path=Path("out.summary.csv"))
    with pytest.raises(DockingRunnerError, match=r"recorded as complete.*--overwrite"):
        refuse_if_nothing_succeeded(writer, resuming=False)
