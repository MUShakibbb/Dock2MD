"""
test_dd283_example_receptor_termini_real.py

DD-283 / Colab finding F-16: real-tool proof that the shipped
``examples/protein-ligand-basic/receptor.pdb`` (now carrying its C-terminal
``OXT``) is accepted by both engines' preparation. Nothing mocked: real
OpenMM ``Modeller.addHydrogens`` template matching, and real ``gmx pdb2gmx``.
Before DD-283 the OpenMM half raised
``ValueError: No template found for residue 162 (ASN) ... missing 1 C atom``.
"""

from __future__ import annotations

import subprocess
from pathlib import Path

import pytest

pytestmark = pytest.mark.slow

RECEPTOR = Path(__file__).parent.parent.parent / "examples" / "protein-ligand-basic" / "receptor.pdb"


def test_openmm_prepare_apo_accepts_shipped_example_receptor(tmp_path):
    from dock2md.openmm_backend import OpenMMPreparationBackend

    prep = OpenMMPreparationBackend(padding_nm=0.6, ionic_strength_m=0.15)
    prepared = prep.prepare_apo(RECEPTOR, "GAFF2", tmp_path / "prep")

    assert prepared.topology_path.exists()
    assert prepared.coordinate_path.exists()
    assert not prepared.has_ligand


def test_gmx_pdb2gmx_accepts_shipped_example_receptor(real_gmx_bin, tmp_path):
    if real_gmx_bin is None:
        pytest.skip("real gmx binary not available")

    result = subprocess.run(
        [
            str(real_gmx_bin), "pdb2gmx", "-f", str(RECEPTOR),
            "-o", str(tmp_path / "processed.gro"), "-p", str(tmp_path / "topol.top"),
            "-i", str(tmp_path / "posre.itp"), "-ff", "amber14sb", "-water", "tip3p", "-ignh",
        ],
        cwd=tmp_path, capture_output=True, text=True, timeout=300,
    )
    assert result.returncode == 0, result.stderr[-2000:]
    assert (tmp_path / "processed.gro").exists()
