"""
test_run_engine_overwrite_retention.py

DD-255 (Colab F-10), as reshaped by DD-297: `dock --overwrite` / `run
--overwrite` into a folder holding a previous run must not leave that
run's retained files beside the new run's -- a recursive `interactions
-d` over the folder would analyse both runs. With one folder per KIND of
file (DD-297) ownership is the file NAME, not a directory shape, so a
foreign entry refuses the overwrite and nothing is deleted.
No docking engine: the per-candidate pipeline is replaced by a stand-in
that writes a pose exactly where the real one does (`_kind_dir`) and
applies a real 'docked' summary row.
"""

from __future__ import annotations

from pathlib import Path

import pytest

import dock2md.run_engine as run_engine_module
from dock2md.docking_runner import PreparedReceptor
from dock2md.exceptions import LigandPreparationError, WriterError
from dock2md.interaction_dataset import ProcessingSummaryRecord
from dock2md.ligand_preparer import LigandCandidate, LigandPreparer
from dock2md.run_engine import CompoundResult, RunEngine, _kind_dir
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


def _candidate(identifier: str) -> LigandCandidate:
    return LigandCandidate(
        identifier=identifier, id_source="user_supplied",
        original_format="smiles", smiles="CCO",
    )


def _patch_engine(monkeypatch, tmp_path, library, *, fail_at=None):
    monkeypatch.setattr(run_engine_module, "discover_ligand_candidates", lambda *a, **k: library)

    def fake_prepare_receptor(self, receptor_path, workspace, box, flexible_residues=()):
        return PreparedReceptor(path=workspace / "receptor.pdbqt")

    monkeypatch.setattr(VinaRunner, "prepare_receptor", fake_prepare_receptor)

    def fake_prepare(self, candidate):
        raise LigandPreparationError("not used: _process_one_candidate is replaced")

    monkeypatch.setattr(LigandPreparer, "prepare", fake_prepare)

    def fake_process_one_candidate(
        self, writer, candidate, receptor, *, candidate_index=-1, **_kwargs,
    ):
        if fail_at is not None and candidate_index == fail_at:
            raise RuntimeError("simulated interruption")
        folder = _kind_dir(
            self.config.keep_raw_docking_output, candidate_index, layout=self._retention_layout,
        )
        folder.mkdir(parents=True, exist_ok=True)
        (folder / f"{candidate.file_stem}_out.pdbqt").write_text("REMARK fake pose\n")
        self._apply_result(writer, CompoundResult(
            candidate_index=candidate_index, identifier=candidate.identifier,
            summary_record=ProcessingSummaryRecord(
                identifier=candidate.identifier, pose=1, cid=None,
                ligand_source="explicit_ligand", status="docked", interaction_count=0,
                chemistry_basis="reference_chemistry", candidate_index=candidate_index,
            ),
            interaction_records=(), ranking_row=None,
            funnel_deltas={"selected_compound_count": 1},
        ))

    monkeypatch.setattr(RunEngine, "_process_one_candidate", fake_process_one_candidate)


def _dock_config(out: Path, **overrides) -> RunConfig:
    # Mirrors `dock -o <out>` (cli/docking.py `_run_dock`, DD-297): the run
    # folder holds the summary, the poses go in `<out>/poses/`.
    kwargs = dict(
        receptor=out.parent / "receptor.pdb", ligands="unused.sdf",
        csv_output=out / "docking_summary.csv",
        keep_raw_docking_output=out / "poses", dock_only=True,
        score_threshold=-7.0, box_center=(0.0, 0.0, 0.0), engine="vina",
    )
    kwargs.update(overrides)
    return RunConfig(**kwargs)


def _pose_names(out: Path) -> set[str]:
    return {p.name for p in (out / "poses").rglob("*") if p.is_file()}


def test_overwrite_into_previous_run_leaves_only_this_runs_poses(monkeypatch, tmp_path):
    """The F-10 reproduction: `JZ4_out.pdbqt` must not survive into the second run."""
    out = tmp_path / "out"

    _patch_engine(monkeypatch, tmp_path, [_candidate("JZ4")])
    RunEngine(_dock_config(out)).run()
    assert _pose_names(out) == {"JZ4_out.pdbqt"}

    _patch_engine(monkeypatch, tmp_path, [
        _candidate("benzyl_toluene"), _candidate("o_cresol"), _candidate("naphthalene"),
    ])
    RunEngine(_dock_config(out, overwrite=True)).run()

    assert _pose_names(out) == {
        "benzyl_toluene_out.pdbqt", "o_cresol_out.pdbqt", "naphthalene_out.pdbqt",
    }
    summary = (out / "docking_summary.summary.csv").read_text()
    assert "JZ4" not in summary


def test_overwrite_keeps_user_files_outside_the_kind_folders(monkeypatch, tmp_path):
    out = tmp_path / "out"
    _patch_engine(monkeypatch, tmp_path, [_candidate("JZ4")])
    RunEngine(_dock_config(out)).run()
    (out / "notes.txt").write_text("mine\n")
    (out / "old_screen").mkdir()
    (out / "old_screen" / "x_out.pdbqt").write_text("REMARK user\n")

    _patch_engine(monkeypatch, tmp_path, [_candidate("A")])
    RunEngine(_dock_config(out, overwrite=True)).run()

    assert (out / "notes.txt").read_text() == "mine\n"
    assert (out / "old_screen" / "x_out.pdbqt").exists()
    assert _pose_names(out) == {"A_out.pdbqt"}


def test_overwrite_refuses_a_foreign_file_in_a_kind_folder_and_deletes_nothing(monkeypatch, tmp_path):
    out = tmp_path / "out"
    _patch_engine(monkeypatch, tmp_path, [_candidate("JZ4")])
    RunEngine(_dock_config(out)).run()
    stray = out / "poses" / "README.txt"
    stray.write_text("not Dock2MD's\n")

    _patch_engine(monkeypatch, tmp_path, [_candidate("A")])
    with pytest.raises(WriterError, match="Nothing was deleted"):
        RunEngine(_dock_config(out, overwrite=True)).run()

    assert stray.exists()
    assert (out / "poses" / "JZ4_out.pdbqt").exists()


def test_refusal_in_one_root_deletes_nothing_in_another(monkeypatch, tmp_path):
    out = tmp_path / "out"
    (out / "poses").mkdir(parents=True)
    (out / "poses" / "old_out.pdbqt").write_text("x\n")
    (out / "docking_inputs").mkdir()
    (out / "docking_inputs" / "stray.txt").write_text("x\n")

    _patch_engine(monkeypatch, tmp_path, [_candidate("A")])
    with pytest.raises(WriterError):
        RunEngine(_dock_config(out, overwrite=True, keep_prepared_inputs=out / "docking_inputs")).run()

    assert (out / "poses" / "old_out.pdbqt").exists()


def test_resume_never_clears_the_retention_folders(monkeypatch, tmp_path):
    out = tmp_path / "out"
    library = [_candidate("A"), _candidate("B")]

    _patch_engine(monkeypatch, tmp_path, library, fail_at=1)
    with pytest.raises(RuntimeError, match="simulated interruption"):
        RunEngine(_dock_config(out)).run()
    assert _pose_names(out) == {"A_out.pdbqt"}

    _patch_engine(monkeypatch, tmp_path, library)
    RunEngine(_dock_config(out)).run()  # resume: 'auto', no overwrite

    assert _pose_names(out) == {"A_out.pdbqt", "B_out.pdbqt"}


def test_scan_classifies_by_file_name(tmp_path):
    from dock2md.run_engine.retention import _scan_retention_tree

    root = tmp_path / "keep"
    (root / "0000").mkdir(parents=True)
    (root / "0000" / "x_out.pdbqt").write_text("p\n")           # a clean shard
    (root / "0001").mkdir()
    (root / "0001" / "notes.txt").write_text("n\n")              # a shard with a foreign file
    (root / "a_out.pdbqt").write_text("p\n")                    # an owned flat file
    (root / "notes.txt").write_text("n\n")                       # a foreign file
    (root / "results").mkdir()                                    # a foreign folder
    (root / "3_old").mkdir()                                      # a pre-DD-297 per-compound folder

    owned, foreign = _scan_retention_tree(root, "keep_raw_docking_output")

    assert set(owned) == {root / "0000", root / "a_out.pdbqt"}
    assert set(foreign) == {
        root / "0001" / "notes.txt", root / "notes.txt", root / "results", root / "3_old",
    }


@pytest.mark.parametrize("clutter", [".DS_Store", ".ipynb_checkpoints"])
def test_hidden_clutter_in_a_kind_folder_refuses(monkeypatch, tmp_path, clutter):
    """DD-255 owner decision: OS/editor dot-entries are foreign like any
    other entry -- refused, never silently deleted."""
    out = tmp_path / "out"
    _patch_engine(monkeypatch, tmp_path, [_candidate("JZ4")])
    RunEngine(_dock_config(out)).run()
    hidden = out / "poses" / clutter
    if clutter.endswith("checkpoints"):
        hidden.mkdir()
    else:
        hidden.write_text("x\n")

    _patch_engine(monkeypatch, tmp_path, [_candidate("A")])
    with pytest.raises(WriterError, match="Nothing was deleted"):
        RunEngine(_dock_config(out, overwrite=True)).run()

    assert hidden.exists()
    assert (out / "poses" / "JZ4_out.pdbqt").exists()


def test_prepared_receptor_goes_in_the_main_folder_not_a_sub_folder(monkeypatch, tmp_path):
    """DD-297: the prepared receptor is one item per RUN, so it sits beside the
    results; AutoDock4's grid maps are regenerable and are not copied; and the
    working directory is deleted either way."""
    out = tmp_path / "out"
    _patch_engine(monkeypatch, tmp_path, [_candidate("A")])

    def receptor_with_maps(self, receptor_path, workspace, box, flexible_residues=()):
        (workspace / "receptor.pdbqt").write_text("receptor\n")
        (workspace / "receptor.gpf").write_text("gpf\n")
        (workspace / "receptor.C.map").write_text("map\n")
        (workspace / "receptor.maps.fld").write_text("fld\n")
        return PreparedReceptor(path=workspace / "receptor.pdbqt")

    monkeypatch.setattr(VinaRunner, "prepare_receptor", receptor_with_maps)
    config = _dock_config(out, keep_prepared_inputs=out / "docking_inputs")
    RunEngine(config).run()

    assert (out / "receptor.pdbqt").read_text() == "receptor\n"
    assert (out / "receptor.gpf").exists()
    assert not (out / "receptor").exists()                     # no sub-folder
    assert not list(out.glob("*.map")) and not list(out.glob("*.fld"))


def test_prepared_receptor_is_not_kept_unless_prepared_inputs_are(monkeypatch, tmp_path):
    out = tmp_path / "out"
    _patch_engine(monkeypatch, tmp_path, [_candidate("A")])

    def receptor_file(self, receptor_path, workspace, box, flexible_residues=()):
        (workspace / "receptor.pdbqt").write_text("receptor\n")
        return PreparedReceptor(path=workspace / "receptor.pdbqt")

    monkeypatch.setattr(VinaRunner, "prepare_receptor", receptor_file)
    RunEngine(_dock_config(out)).run()
    assert not (out / "receptor.pdbqt").exists()
