"""
F-30: `dock --engine rdock` end to end through the real CLI.

The runner-level rDock tests prepare the receptor and the ligand in one
shared folder. The real pipeline uses separate temp folders, and rbdock
resolves the receptor's bare `receptor.prm` against its cwd, so the split
made every ligand fail. This runs the actual `dock` command, so the
receptor and ligand workspaces are the ones the package creates.
"""

from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

import pytest

FIXTURES_DIR = Path(__file__).resolve().parents[1] / "fixtures"


def test_dock_rdock_docks_every_ligand_with_separate_workspaces(
    tmp_path, real_rbcavity_bin, real_rbdock_bin, real_obabel_bin,
):
    if real_rbcavity_bin is None or real_rbdock_bin is None or real_obabel_bin is None:
        pytest.skip("real rbcavity/rbdock/obabel binaries not available")

    library = tmp_path / "lib.smi"
    library.write_text("CCO ethanol\nCCN ethylamine\n")
    out_dir = tmp_path / "out"

    env = dict(os.environ)
    bin_dirs = {str(Path(p).parent) for p in (real_rbcavity_bin, real_rbdock_bin, real_obabel_bin)}
    env["PATH"] = os.pathsep.join([*sorted(bin_dirs), env.get("PATH", "")])

    result = subprocess.run(
        [
            sys.executable, "-m", "dock2md", "dock",
            "-r", str(FIXTURES_DIR / "rdock" / "1YET_receptor.pdb"),
            "--ligands", str(library),
            "--box-center", "34.477", "7.818", "24.368", "--box-size", "20", "20", "20",
            "--engine", "rdock", "--score-threshold", "0", "-o", str(out_dir),
        ],
        capture_output=True, text=True, env=env, timeout=900,
    )

    output = result.stdout + result.stderr
    assert result.returncode == 0, output
    assert "were successfully docked" not in output, output
    assert "'ethanol': docked" in output, output
    assert "'ethylamine': docked" in output, output
