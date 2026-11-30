"""
DD-334: the "Dependencies used (please cite)" notice is emitted once, on
one channel.

Two independent defects produced up to four copies of one line:

1. `ScreenEngine` runs `InteractionsEngine` as its stage 1 and prints its
   own combined citation summary once every stage has finished. The stage
   printed its own too, so a successful `screen` restated the line
   verbatim as its second line of output.
2. Both `_write_run_manifest` sites did `logger.info(line)` AND
   `print(line)` on the same string -- the same notice on stderr and on
   stdout. With `--run-manifest`, 1 and 2 compounded: measured 4
   emissions across 2 channels.

Neither was suppressible: `--quiet` raises the root logger to WARNING and
does nothing to `print`.

A standalone `interactions` run always emitted exactly once and still
does -- DD-173's behaviour is unchanged.
"""

from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

import pytest

from dock2md.interactions_engine import InteractionsEngine
from dock2md.utils import InteractionsConfig

_REPO_ROOT = Path(__file__).resolve().parents[2]
FIXTURE = _REPO_ROOT / "tests" / "fixtures" / "cid3152"


def _env():
    env = {
        "PYTHONPATH": str(_REPO_ROOT / "src"),
        "PATH": os.environ["PATH"],
        "HOME": os.environ.get("HOME", os.environ.get("USERPROFILE", "/tmp")),
    }
    for key in ("SYSTEMROOT", "WINDIR", "TEMP", "TMP", "USERPROFILE", "CONDA_PREFIX"):
        if key in os.environ:
            env[key] = os.environ[key]
    return env


def _screen(out_dir: Path, *extra: str) -> subprocess.CompletedProcess:
    return subprocess.run(
        [sys.executable, "-m", "dock2md", "screen",
         "-r", str(FIXTURE / "receptor.pdbqt"),
         "-d", str(FIXTURE / "cid3152_docking.pdbqt"),
         "-l", str(FIXTURE / "cid3152_ligand.sdf"),
         "--reference-id", "3152", "--reference-pose", "1",
         "-o", str(out_dir), "--overwrite", *extra],
        capture_output=True, text=True, timeout=900, env=_env(),
    )


def _count(text: str) -> int:
    return sum(1 for line in text.splitlines() if "Dependencies used" in line)


def test_successful_screen_cites_once(tmp_path):
    proc = _screen(tmp_path / "out")
    assert proc.returncode == 0, proc.stderr[-2000:]
    assert _count(proc.stdout) == 1
    assert _count(proc.stderr) == 0, "the notice is report content, not progress"


def test_screen_with_run_manifest_cites_once(tmp_path):
    """The compounded case: 4 emissions across 2 channels before."""

    proc = _screen(tmp_path / "out", "--run-manifest")
    assert proc.returncode == 0, proc.stderr[-2000:]
    assert _count(proc.stdout) == 1
    assert _count(proc.stderr) == 0
    assert "full citation list:" in proc.stdout, "the manifest form is what survives"


def test_standalone_interactions_still_cites_once(tmp_path, capsys):
    """DD-173's behaviour for the standalone command is unchanged: the
    engine still owns the line when nobody else will print it."""

    in_dir = tmp_path / "in"
    in_dir.mkdir()
    (in_dir / "complex.pdb").write_bytes(
        (FIXTURE / "receptor_with_ligand.pdb").read_bytes()
    )
    InteractionsEngine(InteractionsConfig(
        complex_directory=in_dir, csv_output=tmp_path / "i.csv", overwrite=True,
    )).run()

    assert _count(capsys.readouterr().out) == 1


def test_an_embedded_engine_cites_not_at_all(tmp_path, capsys):
    """The seam `ScreenEngine` uses. Without this, stage 1 duplicates the
    summary its caller is going to print."""

    in_dir = tmp_path / "in"
    in_dir.mkdir()
    (in_dir / "complex.pdb").write_bytes(
        (FIXTURE / "receptor_with_ligand.pdb").read_bytes()
    )
    InteractionsEngine(
        InteractionsConfig(
            complex_directory=in_dir, csv_output=tmp_path / "i.csv", overwrite=True,
        ),
        emit_citation_summary=False,
    ).run()

    assert _count(capsys.readouterr().out) == 0
