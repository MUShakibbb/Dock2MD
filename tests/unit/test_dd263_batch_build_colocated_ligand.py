"""
DD-263 (Colab F-13, and F-7 for the md case): `batch`/`build --mode md`
use the reference chemistry `dock2md dock` writes beside each pose
(`poses/0000/0_jz4/JZ4.sdf`), through the same co-located lookup
`interactions` uses -- explicit ligand > co-located > none, SDF before
MOL2, PDBQT never. With neither, md refuses instead of exiting 0 with
nothing built.

No real reconstruction here: `StructureLoader.load` /
`BuildEngine._run_single_pose` are stubbed, so these test only which
reference ligand each command resolves and what it reports.
"""

from __future__ import annotations

from pathlib import Path
from types import SimpleNamespace

import pytest

from dock2md.cli import CLI
from dock2md.docking_engine_adapter import get_engine_adapter
from dock2md.engine import BuildEngine
from dock2md.exceptions import FileParsingError
from dock2md.parser import BatchLoader, StructureLoader
from dock2md.utils import BuildConfig, BuildMode


def _dock_output_tree(root: Path, *, sdf: bool = True) -> Path:
    """The shape `dock2md dock` writes: prepared input, its SDF, the pose."""
    compound = root / "poses" / "0000" / "0_jz4"
    compound.mkdir(parents=True)
    if sdf:
        (compound / "JZ4.sdf").write_text("dummy sdf")
    (compound / "JZ4.pdbqt").write_text("dummy prepared input")
    (compound / "JZ4_out.pdbqt").write_text("dummy docked pose")
    return compound


@pytest.fixture
def captured_loads(monkeypatch):
    calls = []

    def fake_load(self, rec, dock, lig, pose, **kwargs):
        calls.append(lig)
        return SimpleNamespace(ligand_file=lig)

    monkeypatch.setattr(StructureLoader, "load", fake_load)
    return calls


def _jobs(tmp_path, mode, lig_dir=None):
    batch = BatchLoader(
        rec=tmp_path / "receptor.pdb", dock_dir=tmp_path / "poses", lig_dir=lig_dir,
        pose=1, mode=mode, adapter=get_engine_adapter("vina"),
    )
    return list(batch.jobs())


# ==========================================================
# batch
# ==========================================================


def test_batch_md_uses_colocated_sdf_not_pdbqt(tmp_path, captured_loads):
    compound = _dock_output_tree(tmp_path)

    jobs = _jobs(tmp_path, BuildMode.MD)

    assert captured_loads == [compound / "JZ4.sdf"]
    assert [j.ligand_source for j in jobs] == ["ligand_colocated"]


def test_batch_explicit_ligand_dir_wins_over_colocated(tmp_path, captured_loads):
    _dock_output_tree(tmp_path)
    refs = tmp_path / "refs"
    refs.mkdir()
    (refs / "JZ4.sdf").write_text("dummy sdf")

    jobs = _jobs(tmp_path, BuildMode.MD, lig_dir=refs)

    assert captured_loads == [refs / "JZ4.sdf"]
    assert [j.ligand_source for j in jobs] == ["ligand_directory"]


def test_batch_md_without_any_chemistry_skips_the_compound(tmp_path, captured_loads, caplog):
    _dock_output_tree(tmp_path, sdf=False)

    assert _jobs(tmp_path, BuildMode.MD) == []
    assert captured_loads == []
    assert "--mode md needs reference chemistry" in caplog.text


def test_batch_auto_does_not_pick_up_colocated_ligand(tmp_path, captured_loads):
    """AUTO without -l keeps its documented visualization behavior."""
    _dock_output_tree(tmp_path)

    jobs = _jobs(tmp_path, BuildMode.AUTO)

    assert captured_loads == [None]
    assert [j.ligand_source for j in jobs] == ["none"]


def _run_batch_cli(monkeypatch, tmp_path, *extra):
    receptor = tmp_path / "receptor.pdb"
    receptor.write_text("dummy receptor")
    monkeypatch.setattr("sys.argv", [
        "dock2md", "batch", "-r", str(receptor), "-d", str(tmp_path / "poses"),
        "-o", str(tmp_path / "out"), "--mode", "md", *extra,
    ])
    return CLI().run()


def test_batch_cli_md_with_nothing_built_is_an_error(tmp_path, monkeypatch, captured_loads):
    """F-7: used to exit 0 with no output folder at all."""
    from dock2md.exceptions import Dock2MDError

    _dock_output_tree(tmp_path, sdf=False)

    with pytest.raises(Dock2MDError, match="no complexes were built"):
        _run_batch_cli(monkeypatch, tmp_path)


def test_batch_cli_refuses_a_file_for_ligand_dir(tmp_path, monkeypatch, capsys):
    _dock_output_tree(tmp_path)
    reference = tmp_path / "reference_ligand.sdf"
    reference.write_text("dummy sdf")

    with pytest.raises(SystemExit) as excinfo:
        _run_batch_cli(monkeypatch, tmp_path, "-l", str(reference))

    assert excinfo.value.code == 2
    assert "must be a directory" in capsys.readouterr().err


# ==========================================================
# build
# ==========================================================


def _build_engine(tmp_path, compound, mode, ligand=None):
    return BuildEngine(BuildConfig(
        receptor=tmp_path / "receptor.pdb", docking=compound / "JZ4_out.pdbqt",
        ligand=ligand, output_directory=tmp_path / "out", mode=mode,
    ))


def test_build_md_uses_colocated_sdf(tmp_path, monkeypatch):
    compound = _dock_output_tree(tmp_path)
    engine = _build_engine(tmp_path, compound, BuildMode.MD)
    monkeypatch.setattr(BuildEngine, "_run_single_pose", lambda self, pose: self.config.ligand)

    assert engine.run() == [compound / "JZ4.sdf"]
    assert engine.ligand_source == "ligand_colocated"


def test_build_explicit_ligand_wins(tmp_path, monkeypatch):
    compound = _dock_output_tree(tmp_path)
    explicit = tmp_path / "mine.sdf"
    explicit.write_text("dummy sdf")
    engine = _build_engine(tmp_path, compound, BuildMode.MD, ligand=explicit)
    monkeypatch.setattr(BuildEngine, "_run_single_pose", lambda self, pose: self.config.ligand)

    assert engine.run() == [explicit]
    assert engine.ligand_source == "explicit_ligand"


def test_build_md_without_any_chemistry_refuses_clearly(tmp_path, monkeypatch):
    compound = _dock_output_tree(tmp_path, sdf=False)
    engine = _build_engine(tmp_path, compound, BuildMode.MD)
    monkeypatch.setattr(BuildEngine, "_run_single_pose", lambda self, pose: pytest.fail("built"))

    with pytest.raises(FileParsingError, match="--mode md needs reference chemistry"):
        engine.run()
