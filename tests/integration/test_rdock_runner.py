"""
test_rdock_runner.py

Real end-to-end `RDockRunner` validation against the existing real
1YET receptor/reference-ligand fixture set and the real rDock 2013.1
binaries (skipped if unavailable). Confirms the mandatory rbcavity +
rbdock-dry-run validation gate (DD-046) and the real explicit-hydrogen
ligand-SD finding documented in rdock_runner.py's module docstring.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from dock2md.docking_engine_adapter import get_engine_adapter
from dock2md.exceptions import DockingRunnerError
from dock2md.ligand_preparer import LigandCandidate, LigandPreparer
from dock2md.models import DockingUnit
from dock2md.rdock_runner import RDockRunner

FIXTURES_DIR = Path(__file__).parent.parent / "fixtures"


@pytest.fixture
def rdock_1yet_box():
    from dock2md.docking_runner import DockingBox

    #
    # Real centroid of the existing, committed 1YET_reference_ligand.sd
    # -- the same real system the original rDock adapter checkpoint
    # (DD-025) validated against.
    #
    return DockingBox(center=(34.477225, 7.817525, 24.367625), size=(20.0, 20.0, 20.0))


def _require_rdock(real_rbcavity_bin, real_rbdock_bin, real_obabel_bin):
    if real_rbcavity_bin is None or real_rbdock_bin is None or real_obabel_bin is None:
        pytest.skip("real rbcavity/rbdock/obabel binaries not available")


def test_real_rdock_execution_end_to_end(
    tmp_path, real_rbcavity_bin, real_rbdock_bin, real_obabel_bin, rdock_1yet_box,
):
    _require_rdock(real_rbcavity_bin, real_rbdock_bin, real_obabel_bin)

    # Receptor and ligand in separate folders, as the real pipeline does (F-30).
    receptor_ws, ligand_ws = tmp_path / "receptor_ws", tmp_path / "ligand_ws"
    receptor_ws.mkdir()
    ligand_ws.mkdir()

    runner = RDockRunner(
        rbcavity_bin=str(real_rbcavity_bin), rbdock_bin=str(real_rbdock_bin),
        obabel_bin=str(real_obabel_bin), n_runs=3,
    )

    receptor = runner.prepare_receptor(
        FIXTURES_DIR / "rdock" / "1YET_receptor.pdb", receptor_ws, rdock_1yet_box,
    )
    assert receptor.path.exists()

    candidate = LigandCandidate(
        identifier="ethanol_rdock", id_source="synthetic_row_index",
        original_format="smiles", smiles="CCO",
    )
    prepared = LigandPreparer(n_conformers=5).prepare(candidate)
    ligand_path = runner.prepare_ligand(prepared, ligand_ws)
    #
    # The real fix (see rdock_runner.py's module docstring): explicit
    # hydrogens segfault real rbdock 2013.1 -- the prepared ligand SD
    # must be heavy-atom-only.
    #
    from rdkit import Chem

    written_mol = next(Chem.SDMolSupplier(str(ligand_path)))
    assert all(atom.GetSymbol() != "H" for atom in written_mol.GetAtoms())

    raw_output = runner.execute(receptor, ligand_path, rdock_1yet_box, ligand_ws)
    assert raw_output.exists()

    #
    # Zero new normalization code (DD-047): flows through the
    # EXISTING, unmodified RDockEngineAdapter, including its real
    # native-chemistry reconstruction path.
    #
    adapter = get_engine_adapter("rdock")
    unit = DockingUnit(path=raw_output)
    assert adapter.identify(unit) == "ethanol_rdock"

    records, failures = adapter.scan_scores([unit])
    assert not failures
    assert len(records) == 3  # n_runs=3
    assert all(r.score.engine == "rdock" for r in records)

    pose = adapter.parse_pose(unit, 1)
    assert pose.atom_count > 0
    assert pose.chemistry is not None  # rDock's native-chemistry path


def test_real_rdock_execution_with_separate_receptor_and_ligand_workspaces(
    tmp_path, real_rbcavity_bin, real_rbdock_bin, real_obabel_bin, rdock_1yet_box,
):
    """
    F-30: the real pipeline prepares the receptor in one temp folder
    (`dock2md_run_receptor_*`) and every ligand in another
    (`dock2md_run_ligand_*`). Running rbdock from the ligand folder with a
    bare `receptor.prm` made it fall back to rDock's bundled data directory
    and fail. The single shared folder in the test above hid that.
    """
    _require_rdock(real_rbcavity_bin, real_rbdock_bin, real_obabel_bin)

    receptor_ws = tmp_path / "receptor_ws"
    ligand_ws = tmp_path / "ligand_ws"
    receptor_ws.mkdir()
    ligand_ws.mkdir()

    runner = RDockRunner(
        rbcavity_bin=str(real_rbcavity_bin), rbdock_bin=str(real_rbdock_bin),
        obabel_bin=str(real_obabel_bin), n_runs=2,
    )
    receptor = runner.prepare_receptor(
        FIXTURES_DIR / "rdock" / "1YET_receptor.pdb", receptor_ws, rdock_1yet_box,
    )
    candidate = LigandCandidate(
        identifier="ethanol_split", id_source="synthetic_row_index",
        original_format="smiles", smiles="CCO",
    )
    prepared = LigandPreparer(n_conformers=5).prepare(candidate)
    ligand_path = runner.prepare_ligand(prepared, ligand_ws)

    raw_output = runner.execute(receptor, ligand_path, rdock_1yet_box, ligand_ws)
    assert raw_output.exists()
    assert raw_output.parent == ligand_ws


def test_rdock_receptor_validation_gate_rejects_bad_conversion(tmp_path, rdock_1yet_box):
    """
    A missing/unresolvable obabel binary must fail `prepare_receptor`
    with an actionable `DockingRunnerError`, never a silent pass-
    through (DD-046's mandatory-gate requirement).
    """

    runner = RDockRunner(obabel_bin="/definitely/not/a/real/obabel")
    with pytest.raises(DockingRunnerError):
        runner.prepare_receptor(
            FIXTURES_DIR / "rdock" / "1YET_receptor.pdb", tmp_path, rdock_1yet_box,
        )
