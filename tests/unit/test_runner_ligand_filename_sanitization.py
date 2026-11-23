"""
test_runner_ligand_filename_sanitization.py

DD-058H (scope expanded per the project owner's explicit request for a
repository-wide sweep before committing): the same bug class
`ComplexWriter` had -- a filesystem path built directly from the raw,
unsanitized identifier -- also existed in all 5 docking-engine
runners' `prepare_ligand()` (`vina_runner.py`, `smina_runner.py`,
`gnina_runner.py`, `autodock4_runner.py`, `rdock_runner.py`) and in
`RunEngine`'s own `reference_sdf` workspace path (`run_engine.py`).

This variant is worse than `ComplexWriter`'s: `PreparedLigand.write_sdf`
never calls `mkdir(parents=True)`, so an identifier containing `../`
segments can walk a written file OUTSIDE the intended per-compound
temp workspace entirely (to an already-existing ancestor directory),
not just fail or create an unwanted subdirectory inside it. Proven
here with a real, minimal RDKit molecule and a real per-test temp
workspace -- the resulting path must never leave the workspace,
regardless of separator or traversal characters in the identifier.
"""

from __future__ import annotations

from pathlib import Path

import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from dock2md.autodock4_runner import AutoDock4Runner
from dock2md.gnina_runner import GninaRunner
from dock2md.ligand_preparer import LigandPreparationProvenance, PreparedLigand
from dock2md.rdock_runner import RDockRunner
from dock2md.smina_runner import SminaRunner
from dock2md.vina_runner import VinaRunner

_MALICIOUS_IDENTIFIERS = [
    "../../../evil",
    "a/b/c",
    "x" * 500,
]


def _prepared_ligand(identifier: str) -> PreparedLigand:
    mol = Chem.AddHs(Chem.MolFromSmiles("CCO"))
    AllChem.EmbedMolecule(mol, randomSeed=42)
    provenance = LigandPreparationProvenance(
        identifier=identifier, id_source="synthetic_row_index", original_format="smiles",
        source_table_path=None, source_row_number=None, original_smiles="CCO",
        canonical_smiles="CCO", source_3d="etkdg_generated", embedding_method="ETKDGv3",
        stereochemistry_source="arbitrarily_assigned_during_embedding", force_field=None,
        force_field_variant=None, optimization_status="not_applicable", fallback_used=False,
    )
    return PreparedLigand(identifier=identifier, rdkit_mol=mol, provenance=provenance)


def _assert_stays_in_workspace(path: Path, workspace: Path):
    assert path.parent.resolve() == workspace.resolve(), (
        f"{path} escaped the intended workspace {workspace}"
    )


@pytest.mark.parametrize("identifier", _MALICIOUS_IDENTIFIERS)
@pytest.mark.parametrize("runner_cls", [VinaRunner, SminaRunner, GninaRunner, AutoDock4Runner])
def test_prepare_ligand_sdf_path_stays_in_workspace(monkeypatch, tmp_path, runner_cls, identifier):
    """
    `prepare_ligand()` calls `ligand.write_sdf(workspace / f"...")`
    before ever reaching the engine-specific meeko/binary step --
    stub that step out so this test exercises only the path
    construction, not a real engine binary.
    """

    import dock2md.docking_runner as docking_runner_module

    monkeypatch.setattr(
        docking_runner_module, "_meeko_prepare_ligand_pdbqt",
        lambda sdf_path, pdbqt_path, timeout=None: pdbqt_path,
    )
    # Each runner module imported the function directly into its own
    # namespace -- patch it there too so the runner actually calls the stub.
    for module in (
        __import__("dock2md.vina_runner", fromlist=["_meeko_prepare_ligand_pdbqt"]),
        __import__("dock2md.smina_runner", fromlist=["_meeko_prepare_ligand_pdbqt"]),
        __import__("dock2md.gnina_runner", fromlist=["_meeko_prepare_ligand_pdbqt"]),
        __import__("dock2md.autodock4_runner", fromlist=["_meeko_prepare_ligand_pdbqt"]),
    ):
        monkeypatch.setattr(module, "_meeko_prepare_ligand_pdbqt", lambda sdf_path, pdbqt_path, timeout=None: pdbqt_path)

    workspace = tmp_path / "workspace"
    workspace.mkdir()
    ligand = _prepared_ligand(identifier)
    runner = runner_cls()

    result = runner.prepare_ligand(ligand, workspace)

    _assert_stays_in_workspace(result, workspace)
    assert ".." not in result.parts


@pytest.mark.parametrize("identifier", _MALICIOUS_IDENTIFIERS)
def test_rdock_prepare_ligand_sd_path_stays_in_workspace(tmp_path, identifier):
    """RDockRunner writes real RDKit SD output directly (no meeko step to stub)."""

    workspace = tmp_path / "workspace"
    workspace.mkdir()
    ligand = _prepared_ligand(identifier)
    runner = RDockRunner()

    result = runner.prepare_ligand(ligand, workspace)

    _assert_stays_in_workspace(result, workspace)
    assert ".." not in result.parts
    assert result.exists()
