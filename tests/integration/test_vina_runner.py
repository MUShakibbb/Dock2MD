"""
test_vina_runner.py

Real end-to-end `VinaRunner` validation against the established real
CID 3152 receptor fixture and the real `~/E7/vina` binary (skipped if
unavailable). Confirms the full ligand-prep -> engine-native-prep ->
real execution -> EXISTING VinaEngineAdapter chain, per DD-047.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from dock2md.docking_engine_adapter import get_engine_adapter
from dock2md.exceptions import DockingRunnerError
from dock2md.ligand_preparer import LigandCandidate, LigandPreparer
from dock2md.models import DockingUnit
from dock2md.vina_runner import VinaRunner

# DD-086: real docking-execution (vina/smina/gnina/autodock4)
# tests -- real wall time, excluded from the fast, every-push CI job.
pytestmark = pytest.mark.slow

FIXTURES_DIR = Path(__file__).parent.parent / "fixtures"


@pytest.fixture
def cid3152_receptor() -> Path:
    return FIXTURES_DIR / "cid3152" / "receptor.pdbqt"


def _require_vina(real_vina_bin):
    if real_vina_bin is None:
        pytest.skip("real vina binary not available on PATH")
    return real_vina_bin


def test_real_vina_execution_end_to_end(tmp_path, real_vina_bin, cid3152_docking_box, cid3152_receptor):
    vina_bin = _require_vina(real_vina_bin)
    runner = VinaRunner(vina_bin=str(vina_bin), exhaustiveness=4)

    receptor = runner.prepare_receptor(cid3152_receptor, tmp_path, cid3152_docking_box)
    assert receptor.path.exists()

    candidate = LigandCandidate(
        identifier="ethanol_smoke", id_source="synthetic_row_index",
        original_format="smiles", smiles="CCO",
    )
    prepared = LigandPreparer(n_conformers=5).prepare(candidate)
    ligand_path = runner.prepare_ligand(prepared, tmp_path)
    assert ligand_path.exists()
    assert "REMARK SMILES" in ligand_path.read_text()

    raw_output = runner.execute(receptor, ligand_path, cid3152_docking_box, tmp_path)
    assert raw_output.exists()

    #
    # Zero new normalization code (DD-047): the raw output flows
    # through the EXISTING, unmodified VinaEngineAdapter exactly as
    # any pre-existing Vina PDBQT would.
    #
    adapter = get_engine_adapter("vina")
    unit = DockingUnit(path=raw_output)
    assert adapter.identify(unit) == "ethanol_smoke"

    records, failures = adapter.scan_scores([unit])
    assert not failures
    assert len(records) >= 1
    assert all(r.score.engine == "vina" for r in records)
    assert all(r.score.value < 0 for r in records)  # a real, negative Vina affinity

    pose = adapter.parse_pose(unit, 1)
    assert pose.atom_count > 0
    assert pose.score is not None


def test_real_vina_receptor_shortcircuits_existing_pdbqt(tmp_path, real_vina_bin, cid3152_docking_box, cid3152_receptor):
    _require_vina(real_vina_bin)
    runner = VinaRunner()
    receptor = runner.prepare_receptor(cid3152_receptor, tmp_path, cid3152_docking_box)
    #
    # An already-PDBQT receptor is used AS-IS, never re-prepared --
    # confirmed by identity, not just format.
    #
    assert receptor.path == cid3152_receptor


def test_vina_runner_missing_binary_raises_actionable_error(tmp_path, cid3152_docking_box, cid3152_receptor):
    runner = VinaRunner(vina_bin="/definitely/not/a/real/vina/binary")
    receptor = runner.prepare_receptor(cid3152_receptor, tmp_path, cid3152_docking_box)
    with pytest.raises(DockingRunnerError):
        runner.execute(receptor, cid3152_receptor, cid3152_docking_box, tmp_path)
