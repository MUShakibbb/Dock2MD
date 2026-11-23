"""
DD-297 (supersedes DD-296's `chemistry/` sub-folder): a pose's chemistry is
found in the `ligands/` folder that sits next to the `poses/` folder, and
the older locations still resolve.

No new reader was written for `chemistry/`; `ColocatedLigandResolver` gained
one extra search directory. These tests pin that, because the writer and the
resolver share no constant.
"""

from __future__ import annotations

from dock2md.parser import ColocatedLigandResolver


def _run_folder(tmp_path):
    poses = tmp_path / "out" / "poses"
    ligands = tmp_path / "out" / "ligands"
    poses.mkdir(parents=True)
    ligands.mkdir()
    return poses, ligands


def _pose(poses, name="S0003"):
    pose = poses / f"{name}_out.pdbqt"
    pose.write_text("REMARK pose\n")
    return pose


def test_finds_chemistry_in_the_ligands_folder_beside_the_poses_folder(tmp_path):
    poses, ligands = _run_folder(tmp_path)
    pose = _pose(poses)
    sdf = ligands / "S0003.sdf"
    sdf.write_text("sdf")
    assert ColocatedLigandResolver().find(pose, identity="S0003") == sdf.resolve()


def test_picks_the_right_compound_out_of_many(tmp_path):
    poses, ligands = _run_folder(tmp_path)
    for n in ("S0001", "S0002", "S0003"):
        _pose(poses, n)
        (ligands / f"{n}.sdf").write_text(n)
    found = ColocatedLigandResolver().find(poses / "S0002_out.pdbqt", identity="S0002")
    assert found == (ligands / "S0002.sdf").resolve()


def test_sharded_poses_still_find_the_ligands_folder(tmp_path):
    out = tmp_path / "out"
    shard = out / "poses" / "0001"
    shard.mkdir(parents=True)
    (out / "ligands").mkdir()
    pose = shard / "S1234_out.pdbqt"
    pose.write_text("p")
    sdf = out / "ligands" / "0001" / "S1234.sdf"
    sdf.parent.mkdir()
    sdf.write_text("sdf")
    assert ColocatedLigandResolver().find(pose, identity="S1234") == sdf.resolve()


def test_a_duplicate_id_compound_resolves_by_its_own_suffixed_name(tmp_path):
    poses, ligands = _run_folder(tmp_path)
    pose = _pose(poses, "A__2")
    (ligands / "A__0.sdf").write_text("first")
    wanted = ligands / "A__2.sdf"
    wanted.write_text("third")
    assert ColocatedLigandResolver().find(pose, identity="A__2") == wanted.resolve()


def test_still_finds_chemistry_beside_the_pose(tmp_path):
    # Output written before DD-297 (and a hand-made folder) keeps working.
    pose = _pose(tmp_path)
    sdf = tmp_path / "S0003.sdf"
    sdf.write_text("sdf")
    assert ColocatedLigandResolver().find(pose, identity="S0003") == sdf.resolve()


def test_still_finds_a_pre_dd297_chemistry_subfolder(tmp_path):
    leaf = tmp_path / "2_s0003"
    (leaf / "chemistry").mkdir(parents=True)
    pose = _pose(leaf)
    sdf = leaf / "chemistry" / "S0003.sdf"
    sdf.write_text("sdf")
    assert ColocatedLigandResolver().find(pose, identity="S0003") == sdf.resolve()


def test_no_chemistry_anywhere_is_no_match(tmp_path):
    poses, _ = _run_folder(tmp_path)
    assert ColocatedLigandResolver().find(_pose(poses), identity="S0003") is None


def test_chemistry_of_another_compound_is_not_used(tmp_path):
    poses, ligands = _run_folder(tmp_path)
    (ligands / "S0999.sdf").write_text("other")
    assert ColocatedLigandResolver().find(_pose(poses), identity="S0003") is None


def test_sdf_and_mol2_for_one_compound_are_ambiguous_not_a_guess(tmp_path):
    poses, ligands = _run_folder(tmp_path)
    (ligands / "S0003.sdf").write_text("a")
    (ligands / "S0003.mol2").write_text("b")
    assert ColocatedLigandResolver().find(_pose(poses), identity="S0003") is None
