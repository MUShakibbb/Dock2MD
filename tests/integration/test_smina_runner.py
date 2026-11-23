"""
test_smina_runner.py

Real end-to-end `SminaRunner` validation against the established real
CID 3152 receptor fixture and the real `smina` 2020.12.10 binary
(skipped if unavailable). Mirrors test_vina_runner.py.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from dock2md.docking_engine_adapter import get_engine_adapter
from dock2md.ligand_preparer import LigandCandidate, LigandPreparer
from dock2md.models import DockingUnit
from dock2md.smina_runner import SminaRunner

# DD-086: real docking-execution (vina/smina/gnina/autodock4)
# tests -- real wall time, excluded from the fast, every-push CI job.
pytestmark = pytest.mark.slow

FIXTURES_DIR = Path(__file__).parent.parent / "fixtures"


@pytest.fixture
def cid3152_receptor() -> Path:
    return FIXTURES_DIR / "cid3152" / "receptor.pdbqt"


def test_real_smina_execution_end_to_end(tmp_path, real_smina_bin, cid3152_docking_box, cid3152_receptor):
    if real_smina_bin is None:
        pytest.skip("real smina binary not available")

    runner = SminaRunner(smina_bin=str(real_smina_bin), exhaustiveness=4)
    receptor = runner.prepare_receptor(cid3152_receptor, tmp_path, cid3152_docking_box)

    candidate = LigandCandidate(
        identifier="ethanol_smina", id_source="synthetic_row_index",
        original_format="smiles", smiles="CCO",
    )
    prepared = LigandPreparer(n_conformers=5).prepare(candidate)
    ligand_path = runner.prepare_ligand(prepared, tmp_path)

    raw_output = runner.execute(receptor, ligand_path, cid3152_docking_box, tmp_path)
    assert raw_output.exists()

    adapter = get_engine_adapter("smina")
    unit = DockingUnit(path=raw_output)
    assert adapter.identify(unit) == "ethanol_smina"

    records, failures = adapter.scan_scores([unit])
    assert not failures
    assert len(records) >= 1
    assert all(r.score.engine == "smina" for r in records)
    assert all(r.score.name == "minimizedAffinity" for r in records)

    pose = adapter.parse_pose(unit, 1)
    assert pose.atom_count > 0
