"""
DD-185: the literal, real, end-to-end acceptance test.

`dock2md dock` -> `dock2md screen`, no intermediate derivation step of
any kind (no build_clean_dirs-equivalent, no --ligand-dir, no manual
file filtering), against the real CID 3152 fixture this checkpoint's
other real-execution tests already use. Real vina, real Meeko, real
PLIP -- excluded from the fast, every-push CI job.
"""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import pytest

pytestmark = pytest.mark.slow

FIXTURES_DIR = Path(__file__).parent.parent / "fixtures"


@pytest.fixture
def cid3152_receptor() -> Path:
    return FIXTURES_DIR / "cid3152" / "receptor.pdbqt"


def _run(cmd: list[str]) -> subprocess.CompletedProcess:
    return subprocess.run(
        [sys.executable, "-m", "dock2md"] + cmd,
        capture_output=True, text=True, timeout=600,
    )


def test_dock_then_screen_no_derivation_step(tmp_path, real_vina_bin, cid3152_receptor):
    if real_vina_bin is None:
        pytest.skip("real vina binary not available on PATH")

    library = tmp_path / "library.smi"
    library.write_text("CCO ethanol_smoke\n")

    dock_out = tmp_path / "dock_out"

    dock_result = _run([
        "dock",
        "--receptor", str(cid3152_receptor),
        "--ligands", str(library),
        "--box-center", "-13.856281746031746", "-43.586503968253965", "27.946428571428573",
        "--box-size", "20.0", "20.0", "20.0",
        "--engine", "vina",
        "--score-threshold", "1000",
        "-o", str(dock_out),
        "--overwrite",
    ])
    assert dock_result.returncode == 0, dock_result.stdout + dock_result.stderr

    screen_out = tmp_path / "screen_out"

    #
    # The literal claim under test: `--docking dock_out` alone, no
    # --ligand-dir, no pre-filtering of dock_out's own retained
    # prepared-input files -- exactly the raw output of the command
    # above, unmodified.
    #
    screen_result = _run([
        "screen",
        "--receptor", str(cid3152_receptor),
        "--docking", str(dock_out),
        "--engine", "vina",
        "--reference-id", "ethanol_smoke",
        "--reference-pose", "1",
        "-o", str(screen_out),
        "--overwrite",
    ])
    assert screen_result.returncode == 0, screen_result.stdout + screen_result.stderr

    summary_csv = screen_out / "interactions.summary.csv"
    assert summary_csv.exists()
    rows = summary_csv.read_text().strip().splitlines()
    assert len(rows) >= 2, "expected header + at least one data row, got header-only"
    assert "ethanol_smoke" in rows[1]
    assert ",ok," in rows[1] or rows[1].split(",")[4] == "ok"
