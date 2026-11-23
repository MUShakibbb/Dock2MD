"""
test_autodock4_runner.py

Real end-to-end `AutoDock4Runner` validation against the established
real CID 3152 receptor (a derived `.pdb`, since AutoDock4's mandatory
`autogrid4` grid-map stage needs PDB/PQR/mmCIF input -- see DD-046)
and the real AutoDock4 4.2.6/AutoGrid4 4.2.6 binaries (skipped if
unavailable).
"""

from __future__ import annotations

from pathlib import Path

import pytest

from dock2md.autodock4_runner import AutoDock4Runner
from dock2md.docking_engine_adapter import get_engine_adapter
from dock2md.exceptions import DockingRunnerError
from dock2md.ligand_preparer import LigandCandidate, LigandPreparer
from dock2md.models import DockingUnit

# DD-086: real docking-execution (vina/smina/gnina/autodock4)
# tests -- real wall time, excluded from the fast, every-push CI job.
pytestmark = pytest.mark.slow

FIXTURES_DIR = Path(__file__).parent.parent / "fixtures"


@pytest.fixture
def cid3152_receptor_pdb() -> Path:
    """
    Real receptor-only PDB derived (via Open Babel) from the
    established real CID 3152 `receptor.pdbqt` fixture -- same
    coordinate frame, no ligand -- so this checkpoint's real
    `autogrid4` validation reuses the same real receptor/box every
    other engine's real-execution checkpoint already used, rather than
    a new, unrelated system.
    """

    return FIXTURES_DIR / "cid3152" / "receptor.pdb"


def test_real_autodock4_execution_end_to_end(
    tmp_path, real_autodock4_bin, real_autogrid4_bin, cid3152_docking_box, cid3152_receptor_pdb,
):
    if real_autodock4_bin is None or real_autogrid4_bin is None:
        pytest.skip("real autodock4/autogrid4 binaries not available")

    runner = AutoDock4Runner(
        autodock4_bin=str(real_autodock4_bin), autogrid4_bin=str(real_autogrid4_bin),
        ga_run=2, ga_num_evals=100_000,
    )

    receptor = runner.prepare_receptor(cid3152_receptor_pdb, tmp_path, cid3152_docking_box)
    assert receptor.path.exists()
    assert (tmp_path / "receptor.maps.fld").exists()

    candidate = LigandCandidate(
        identifier="ethanol_ad4", id_source="synthetic_row_index",
        original_format="smiles", smiles="CCO",
    )
    prepared = LigandPreparer(n_conformers=5).prepare(candidate)
    ligand_path = runner.prepare_ligand(prepared, tmp_path)
    assert "TORSDOF" in ligand_path.read_text()

    raw_output = runner.execute(receptor, ligand_path, cid3152_docking_box, tmp_path)
    assert raw_output.exists()
    assert "Successful Completion" in raw_output.read_text()

    #
    # Zero new normalization code (DD-047): flows through the
    # EXISTING, unmodified AutoDock4EngineAdapter.
    #
    adapter = get_engine_adapter("autodock4")
    unit = DockingUnit(path=raw_output)
    assert adapter.identify(unit) == "ethanol_ad4"

    records, failures = adapter.scan_scores([unit])
    assert not failures
    assert len(records) == 2  # ga_run=2
    assert all(r.score.engine == "autodock4" for r in records)
    assert all(r.score.value < 0 for r in records)

    pose = adapter.parse_pose(unit, 1)
    assert pose.atom_count > 0


def test_autodock4_receptor_requires_pdb_not_pdbqt(tmp_path, cid3152_docking_box):
    runner = AutoDock4Runner()
    with pytest.raises(DockingRunnerError, match="requires a .pdb"):
        runner.prepare_receptor(
            FIXTURES_DIR / "cid3152" / "receptor.pdbqt", tmp_path, cid3152_docking_box,
        )
