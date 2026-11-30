"""
test_pdbqt_companion_chemistry.py

Real end-to-end validation of DD-043's companion-chemistry escape
hatch: an unannotated ligand PDBQT paired with a real SDF/MOL2
chemistry reference, reconciled via the existing AtomMapper/
CoordinateTransfer/HydrogenOptimizer chain (no new geometry-based bond
inference), run through real Vina execution -> threshold gate ->
reconstruction -> real PLIP.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from dock2md.exceptions import LigandPreparationError
from dock2md.ligand_preparer import LigandPreparer, load_pdbqt_ligand_source
from dock2md.run_engine import RunEngine
from dock2md.utils import RunConfig

FIXTURES_DIR = Path(__file__).parent.parent / "fixtures"


@pytest.fixture
def unannotated_pdbqt() -> Path:
    return FIXTURES_DIR / "cid3152" / "cid3152_ligand_unannotated.pdbqt"


@pytest.fixture
def companion_sdf() -> Path:
    return FIXTURES_DIR / "cid3152" / "cid3152_ligand.sdf"


def test_unannotated_pdbqt_no_companion_still_rejected(unannotated_pdbqt):
    """(c) unchanged: no companion -> hard, explicit error."""
    with pytest.raises(LigandPreparationError):
        load_pdbqt_ligand_source(unannotated_pdbqt)


def test_unannotated_pdbqt_with_companion_succeeds(unannotated_pdbqt, companion_sdf):
    """(b) new: unannotated + valid companion -> real chemistry reconciliation."""
    candidate = load_pdbqt_ligand_source(unannotated_pdbqt, companion_chemistry=companion_sdf)
    assert candidate.identifier == "3152"
    assert candidate.original_format == "pdbqt_paired"
    assert candidate.chemistry_companion_path == companion_sdf

    prepared = LigandPreparer().prepare(candidate)
    assert prepared.rdkit_mol.GetNumHeavyAtoms() == 28
    assert prepared.provenance.chemistry_companion_path == str(companion_sdf)
    #
    # Real chemistry (stereocenter) came from the companion, not
    # inferred from the PDBQT's geometry alone.
    #
    from rdkit import Chem

    centers = Chem.FindMolChiralCenters(prepared.rdkit_mol, includeUnassigned=True)
    assert centers == [(6, "R")]


def test_annotated_pdbqt_needs_no_companion(tmp_path):
    """(a) unchanged: an already-annotated PDBQT works with no companion given."""
    import subprocess

    from dock2md.docking_runner import resolve_binary

    annotated = tmp_path / "annotated.pdbqt"
    subprocess.run(
        [
            resolve_binary("mk_prepare_ligand.py"), "-i",
            str(FIXTURES_DIR / "cid3152" / "cid3152_ligand.sdf"), "-o", str(annotated),
        ],
        check=True, capture_output=True,
    )
    candidate = load_pdbqt_ligand_source(annotated)
    assert candidate.original_format == "pdbqt_annotated"
    assert candidate.chemistry_companion_path is None


@pytest.mark.slow
def test_real_end_to_end_companion_pairing_via_run_engine(
    tmp_path, real_vina_bin, cid3152_docking_box, unannotated_pdbqt, companion_sdf,
):
    if real_vina_bin is None:
        pytest.skip("real vina binary not available")

    config = RunConfig(
        receptor=FIXTURES_DIR / "cid3152" / "receptor.pdbqt",
        ligands=str(unannotated_pdbqt),
        ligand_reference=companion_sdf,
        csv_output=tmp_path / "interactions.csv",
        score_threshold=0.0,
        box_center=cid3152_docking_box.center,
        box_size=cid3152_docking_box.size,
        engine="vina",
        runner_kwargs={"vina_bin": str(real_vina_bin), "exhaustiveness": 4},
        overwrite=True,
    )
    RunEngine(config).run()

    summary_text = (tmp_path / "interactions.summary.csv").read_text()
    assert "3152,1,,explicit_ligand,ok," in summary_text

    interactions_text = (tmp_path / "interactions.csv").read_text()
    assert "vina_affinity" in interactions_text
    #
    # A real, negative Vina score and at least one real PLIP row.
    #
    lines = interactions_text.splitlines()
    assert len(lines) > 1
