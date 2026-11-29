"""
DD-294 (reshaped by DD-297): each retained kind of file goes to its own
folder, and only that kind.

`_preserve` used to copy the whole per-ligand workspace into every
`--keep-*` root, so `prepared_inputs/` and `raw_docking/` each received
the input structure, the docking input, the raw engine output and a
byte-identical `*_reference.sdf`; and the workspace itself stayed in the
temp directory whenever a `--keep-*` flag was set.
"""

from __future__ import annotations

import tempfile
from pathlib import Path
from types import SimpleNamespace

import pytest

from dock2md.run_engine.retention import _retain_ligand_files, _split_ligand_workspace


def _workspace(tmp_path: Path, stem: str = "S0003", *, native_suffix: str = ".pdbqt",
               out_name: str | None = None) -> tuple[Path, Path, Path]:
    ws = tmp_path / "ws"
    ws.mkdir()
    (ws / f"{stem}.sdf").write_text("structure")
    native = ws / f"{stem}{native_suffix}"
    native.write_text("docking input")
    raw = ws / (out_name or f"{stem}_out.pdbqt")
    raw.write_text("pose")
    (ws / f"{stem.lower()}_reference.sdf").write_text("structure")  # the duplicate
    return ws, native, raw


def test_split_assigns_each_file_exactly_one_role(tmp_path):
    ws, native, raw = _workspace(tmp_path)
    raw_outputs, structures, inputs = _split_ligand_workspace(ws, native, raw)
    assert [p.name for p in raw_outputs] == ["S0003_out.pdbqt"]
    assert [p.name for p in structures] == ["S0003.sdf"]
    assert [p.name for p in inputs] == ["S0003.pdbqt"]


def test_reference_sdf_duplicate_belongs_to_no_role(tmp_path):
    ws, native, raw = _workspace(tmp_path)
    everything = sum(_split_ligand_workspace(ws, native, raw), [])
    assert all("reference" not in p.name for p in everything)


def test_identifier_ending_in_out_is_not_mistaken_for_an_engine_output(tmp_path):
    # `foo_out.pdbqt` is the INPUT of compound `foo_out`; its pose is
    # `foo_out_out.pdbqt`. A name pattern would get this wrong.
    ws, native, raw = _workspace(tmp_path, stem="foo_out")
    raw_outputs, _, inputs = _split_ligand_workspace(ws, native, raw)
    assert [p.name for p in raw_outputs] == ["foo_out_out.pdbqt"]
    assert [p.name for p in inputs] == ["foo_out.pdbqt"]


def test_engine_native_extras_follow_their_own_stem(tmp_path):
    # AutoDock4: `<id>.dpf` is an input, `<id>_out.dlg` an output.
    ws, native, raw = _workspace(tmp_path, native_suffix=".pdbqt", out_name="S0003_out.dlg")
    (ws / "S0003.dpf").write_text("dpf")
    (ws / "S0003_out.pdbqt").write_text("pose")  # same stem as the .dlg
    raw_outputs, _, inputs = _split_ligand_workspace(ws, native, raw)
    assert sorted(p.name for p in raw_outputs) == ["S0003_out.dlg", "S0003_out.pdbqt"]
    assert sorted(p.name for p in inputs) == ["S0003.dpf", "S0003.pdbqt"]


def test_rdock_sd_input_is_a_docking_input_not_a_structure(tmp_path):
    ws, native, raw = _workspace(tmp_path, native_suffix=".sd", out_name="S0003_out.sd")
    _, structures, inputs = _split_ligand_workspace(ws, native, raw)
    assert [p.name for p in structures] == ["S0003.sdf"]
    assert "S0003.sd" in [p.name for p in inputs]


def _retain(tmp_path, *, stem="S0003", poses=True, ligands=True, inputs=True, layout="flat", index=2):
    ws, native, raw_out = _workspace(tmp_path)
    roots = {
        "poses_root": tmp_path / "out" / "poses" if poses else None,
        "ligands_root": tmp_path / "out" / "ligands" if ligands else None,
        "docking_inputs_root": tmp_path / "out" / "docking_inputs" if inputs else None,
    }
    _retain_ligand_files(
        workspace=ws, native_ligand_path=native, raw_output=raw_out,
        stem=stem, candidate_index=index, layout=layout, **roots,
    )
    return tmp_path / "out"


def _names(root: Path) -> set[str]:
    return {p.relative_to(root).as_posix() for p in root.rglob("*") if p.is_file()}


def test_each_kind_goes_to_its_own_folder_and_only_that_kind(tmp_path):
    out = _retain(tmp_path)
    assert _names(out) == {
        "poses/S0003_out.pdbqt", "ligands/S0003.sdf", "docking_inputs/S0003.pdbqt",
    }


def test_no_per_compound_folder_and_no_index_prefix(tmp_path):
    out = _retain(tmp_path)
    assert all(len(Path(n).parts) == 2 for n in _names(out))


def test_a_pose_folder_holds_no_structure_and_a_ligands_folder_no_pose(tmp_path):
    out = _retain(tmp_path)
    assert not list((out / "poses").glob("*.sdf"))
    assert not list((out / "ligands").glob("*.pdbqt"))
    assert not list((out / "docking_inputs").glob("*_out*"))


def test_files_are_renamed_to_the_compounds_file_stem(tmp_path):
    # A duplicate-ID compound gets `<id>__<index>`; every kind of its files follow.
    out = _retain(tmp_path, stem="S0003__7")
    assert _names(out) == {
        "poses/S0003__7_out.pdbqt", "ligands/S0003__7.sdf", "docking_inputs/S0003__7.pdbqt",
    }


def test_only_the_poses_folder_is_written_when_the_other_switches_are_off(tmp_path):
    out = _retain(tmp_path, ligands=False, inputs=False)
    assert _names(out) == {"poses/S0003_out.pdbqt"}


def test_only_the_ligands_folder_is_written_when_the_other_switches_are_off(tmp_path):
    out = _retain(tmp_path, poses=False, inputs=False)
    assert _names(out) == {"ligands/S0003.sdf"}


def test_sharded_layout_buckets_inside_each_kind_folder(tmp_path):
    out = _retain(tmp_path, layout="sharded", index=1234)
    assert _names(out) == {
        "poses/0001/S0003_out.pdbqt", "ligands/0001/S0003.sdf", "docking_inputs/0001/S0003.pdbqt",
    }


def test_engine_native_extras_keep_their_suffix_under_the_new_stem(tmp_path):
    ws, native, raw = _workspace(tmp_path, out_name="S0003_out.dlg")
    (ws / "S0003.dpf").write_text("dpf")
    (ws / "S0003_out.pdbqt").write_text("pose")
    _retain_ligand_files(
        workspace=ws, native_ligand_path=native, raw_output=raw, stem="X__1", candidate_index=1,
        layout="flat", poses_root=tmp_path / "p", ligands_root=None, docking_inputs_root=tmp_path / "i",
    )
    assert _names(tmp_path / "p") == {"X__1_out.dlg", "X__1_out.pdbqt"}
    assert _names(tmp_path / "i") == {"X__1.dpf", "X__1.pdbqt"}


# --- the workspace is always temporary ------------------------------------

@pytest.mark.parametrize(
    "keep_raw,keep_prepared", [(None, None), ("raw", None), (None, "prepared"), ("raw", "prepared")],
)
def test_workspace_is_removed_whether_or_not_anything_is_kept(monkeypatch, tmp_path, keep_raw, keep_prepared):
    from unittest.mock import MagicMock

    from dock2md import run_engine
    from dock2md.exceptions import LigandPreparationError

    ws_root = tmp_path / "tmp_root"
    ws_root.mkdir()
    real_mkdtemp = tempfile.mkdtemp
    monkeypatch.setattr(
        tempfile, "mkdtemp", lambda prefix="", **kw: real_mkdtemp(prefix=prefix, dir=ws_root),
    )
    ligand_preparer = MagicMock()
    ligand_preparer.prepare.side_effect = LigandPreparationError("boom")

    run_engine._execute_candidate_pipeline(
        candidate_index=0, candidate=SimpleNamespace(identifier="LIG1", docking_ready_pdbqt=None),
        receptor="receptor.pdb", box=MagicMock(),
        ligand_preparer=ligand_preparer, runner=MagicMock(),
        engine_adapter=MagicMock(), build_engine=MagicMock(),
        score_threshold=0.0, ranking_active=False, ranking_primary_metric=None,
        eligibility_expression=None, engine_name="vina", gnina_score="cnnscore",
        keep_complexes=None,
        keep_raw_docking_output=tmp_path / keep_raw if keep_raw else None,
        keep_prepared_inputs=tmp_path / keep_prepared if keep_prepared else None,
        dock_only=False,
    )
    # Before DD-294 any --keep-* flag left the workspace behind.
    assert list(ws_root.iterdir()) == []
