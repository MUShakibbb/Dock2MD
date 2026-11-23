"""
F-7 (colab FINDINGS): `dock2md batch` must not report success when it
built nothing, and must refuse a non-directory `-l/--ligand-dir`.

`_run_batch` returned 0 unconditionally; `BuildEngine.run_batch` logged
and continued on per-job exceptions, and `BatchLoader.jobs()` dropped
skipped jobs as log lines only -- so "built everything" and "built
nothing" were indistinguishable. Building nothing now raises
`Dock2MDError` (DD-263's contract, which `main()` maps to exit 1) after a
count line and one reason per skipped/failed job (DD-278). These tests drive the real parser, the
real `_run_batch` and the real `BuildEngine` on the committed CID 3152
Vina fixture (no external binaries are involved in reconstruction).
"""

from __future__ import annotations

import shutil
from pathlib import Path

import pytest

from dock2md.cli import CLI
from dock2md.engine import BuildEngine
from dock2md.exceptions import Dock2MDError

FIXTURE = Path(__file__).resolve().parents[1] / "fixtures" / "cid3152"
IDENTIFIER = "cid3152_docking"  # the Vina adapter's identity for the file below


@pytest.fixture
def dock_dir(tmp_path):
    path = tmp_path / "dock"
    path.mkdir()
    shutil.copy(FIXTURE / "cid3152_docking.pdbqt", path)
    return path


def _ligand_dir(tmp_path, name):
    path = tmp_path / f"ligs_{name}"
    path.mkdir()
    shutil.copy(FIXTURE / "cid3152_ligand.sdf", path / f"{name}.sdf")
    return path


def _batch(dock_dir, out, *extra):
    cli = CLI()
    args = cli.parser.parse_args([
        "batch", "-r", str(FIXTURE / "receptor.pdb"), "-d", str(dock_dir),
        "--pose", "1", "-o", str(out), "--overwrite", *extra,
    ])
    return cli._run_batch(args)


def test_md_mode_without_reference_builds_nothing_and_is_an_error(tmp_path, dock_dir, capsys):
    with pytest.raises(Dock2MDError, match=r"no complexes were built -- 0 of 1 job\(s\)"):
        _batch(dock_dir, tmp_path / "out", "--mode", "md")
    assert "0 of 1 job(s) built (1 skipped, 0 failed)" in capsys.readouterr().err


def test_ligand_dir_that_is_a_file_is_refused(tmp_path, dock_dir, capsys):
    with pytest.raises(SystemExit) as exc:
        _batch(dock_dir, tmp_path / "out", "--mode", "auto",
               "-l", str(FIXTURE / "cid3152_ligand.sdf"))
    assert exc.value.code == 2
    err = capsys.readouterr().err
    assert "is not a directory" in err and "<ID>.sdf" in err and "dock2md build -l" in err
    assert not (tmp_path / "out").exists()


def test_ligand_dir_that_does_not_exist_is_refused(tmp_path, dock_dir):
    with pytest.raises(SystemExit) as exc:
        _batch(dock_dir, tmp_path / "out", "-l", str(tmp_path / "missing"))
    assert exc.value.code == 2


def test_ligand_dir_with_no_matching_name_builds_nothing_and_is_an_error(tmp_path, dock_dir, capsys):
    ligs = _ligand_dir(tmp_path, "reference_ligand")  # name != identifier
    with pytest.raises(Dock2MDError, match="no complexes were built"):
        _batch(dock_dir, tmp_path / "out", "--mode", "auto", "-l", str(ligs))
    err = capsys.readouterr().err
    assert "0 of 1 job(s) built (1 skipped, 0 failed)" in err
    assert f"no matching reference ligand found in '{ligs}'" in err


def test_matching_ligand_dir_builds_and_exits_0(tmp_path, dock_dir, capsys):
    ligs = _ligand_dir(tmp_path, IDENTIFIER)
    out = tmp_path / "out"
    assert _batch(dock_dir, out, "--mode", "auto", "-l", str(ligs)) == 0
    assert "1 of 1 job(s) built (0 skipped, 0 failed)" in capsys.readouterr().out
    assert len(list(out.glob("*complex*.pdb"))) == 1


def test_partial_success_exits_0_and_reports_the_skip(tmp_path, dock_dir, capsys):
    """Same rule as `dock`: only "found jobs, built none" is an error."""
    shutil.copy(FIXTURE / "cid3152_docking.pdbqt", dock_dir / "other_docking.pdbqt")
    ligs = _ligand_dir(tmp_path, IDENTIFIER)  # nothing for 'other_docking'
    assert _batch(dock_dir, tmp_path / "out", "--mode", "auto", "-l", str(ligs)) == 0
    captured = capsys.readouterr()
    assert "1 of 2 job(s) built (1 skipped, 0 failed)" in captured.out
    assert "skipped other_docking.pdbqt" in captured.err


def test_a_job_that_raises_while_building_counts_as_failed(tmp_path, dock_dir, monkeypatch, capsys):
    ligs = _ligand_dir(tmp_path, IDENTIFIER)

    def boom(self, job):
        raise RuntimeError("writer exploded")

    monkeypatch.setattr(BuildEngine, "_run_batch_job", boom)
    with pytest.raises(Dock2MDError, match="no complexes were built"):
        _batch(dock_dir, tmp_path / "out", "--mode", "auto", "-l", str(ligs))
    err = capsys.readouterr().err
    assert "0 of 1 job(s) built (0 skipped, 1 failed)" in err
    assert "writer exploded" in err


def test_batch_outcome_attempted_counts_every_job():
    from dock2md.engine import BatchOutcome

    outcome = BatchOutcome(built=[object()], skipped=[("a", "x")], failed=[("b", "y"), ("c", "z")])
    assert outcome.attempted == 4
