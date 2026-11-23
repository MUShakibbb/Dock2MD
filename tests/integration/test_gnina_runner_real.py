"""
test_gnina_runner.py

Real end-to-end `GninaRunner` validation against the established real
CID 3152 receptor fixture and a real GNINA binary (skipped if
unavailable). See EV-RUN-009: only GNINA v1.1 (not the current
v1.3.3, CUDA-linked-only release) is confirmed to run without a GPU on
this project's own machine -- `real_gnina_bin` (tests/conftest.py)
resolves to that specific binary if present outside the repo.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from dock2md.docking_engine_adapter import get_engine_adapter
from dock2md.gnina_runner import GninaRunner
from dock2md.ligand_preparer import LigandCandidate, LigandPreparer
from dock2md.models import DockingUnit

# DD-086: real docking-execution (vina/smina/gnina/autodock4)
# tests -- real wall time, excluded from the fast, every-push CI job.
pytestmark = pytest.mark.slow

FIXTURES_DIR = Path(__file__).parent.parent / "fixtures"


@pytest.fixture
def cid3152_receptor() -> Path:
    return FIXTURES_DIR / "cid3152" / "receptor.pdbqt"


def test_real_gnina_execution_end_to_end(tmp_path, real_gnina_bin, cid3152_docking_box, cid3152_receptor):
    if real_gnina_bin is None:
        pytest.skip("real GNINA binary not available (see EV-RUN-009 for how to obtain v1.1)")

    runner = GninaRunner(gnina_bin=str(real_gnina_bin), exhaustiveness=4)
    receptor = runner.prepare_receptor(cid3152_receptor, tmp_path, cid3152_docking_box)

    candidate = LigandCandidate(
        identifier="ethanol_gnina", id_source="synthetic_row_index",
        original_format="smiles", smiles="CCO",
    )
    prepared = LigandPreparer(n_conformers=5).prepare(candidate)
    ligand_path = runner.prepare_ligand(prepared, tmp_path)

    raw_output = runner.execute(receptor, ligand_path, cid3152_docking_box, tmp_path)
    assert raw_output.exists()
    assert "CNNscore" in raw_output.read_text()
    assert "CNNaffinity" in raw_output.read_text()
    assert "minimizedAffinity" in raw_output.read_text()

    #
    # Zero new normalization code (DD-047): flows through the
    # EXISTING, unmodified GninaEngineAdapter, all three real score
    # terms parse correctly.
    #
    adapter = get_engine_adapter("gnina")
    unit = DockingUnit(path=raw_output)
    assert adapter.identify(unit) == "ethanol_gnina"

    records, failures = adapter.scan_scores([unit])
    assert not failures
    assert len(records) >= 1
    assert all(r.score.engine == "gnina" for r in records)
    assert all(r.score.name == "CNNscore" for r in records)  # default primary score
    assert all("minimizedAffinity" in (r.raw_scores or {}) for r in records)
    assert all("CNNaffinity" in (r.raw_scores or {}) for r in records)

    pose = adapter.parse_pose(unit, 1)
    assert pose.atom_count > 0
