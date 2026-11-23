"""
test_dd284_apo_example_termini_real.py

DD-284: real-tool proof that the shipped apo example receptor is accepted by
OpenMM preparation and by ``gmx pdb2gmx``. Nothing mocked; no MD is run.
"""

from __future__ import annotations

import subprocess
from pathlib import Path

import pytest

pytestmark = pytest.mark.slow

RECEPTOR = Path(__file__).parent.parent.parent / "examples" / "protein-only-apo" / "receptor.pdb"


def test_openmm_prepare_apo_accepts_shipped_apo_example(tmp_path):
    from dock2md.openmm_backend import OpenMMPreparationBackend

    prepared = OpenMMPreparationBackend(padding_nm=0.6, ionic_strength_m=0.15).prepare_apo(
        RECEPTOR, "GAFF2", tmp_path / "prep"
    )
    assert prepared.topology_path.exists()
    assert not prepared.has_ligand


def test_gmx_pdb2gmx_accepts_shipped_apo_example(real_gmx_bin, tmp_path):
    if real_gmx_bin is None:
        pytest.skip("real gmx binary not available")
    result = subprocess.run(
        [str(real_gmx_bin), "pdb2gmx", "-f", str(RECEPTOR), "-o", str(tmp_path / "p.gro"),
         "-p", str(tmp_path / "t.top"), "-i", str(tmp_path / "posre.itp"),
         "-ff", "amber14sb", "-water", "tip3p", "-ignh"],
        cwd=tmp_path, capture_output=True, text=True, timeout=300,
    )
    assert result.returncode == 0, result.stderr[-2000:]
