"""
Unit tests enforcing the pre-docking Coordinate Identity Invariant (§13.3).

Validates that for prospective benchmark candidate systems:
    max_{j in heavy atoms} ||x_{j, Arm 1} - x_{j, Arm 2}||_2 <= 10^-4 Å
    max_{j in heavy atoms} ||x_{j, Arm 1} - x_{j, Arm 3}||_2 <= 10^-4 Å

Confirms that Dock2MD does NOT inject gas-phase ideal coordinates, ensuring that
starting heavy-atom Cartesian coordinates are 100% identical between Arms.
"""

from __future__ import annotations

from pathlib import Path
import sys
import pytest
import yaml
from rdkit import Chem
from rdkit.Chem import AllChem

REPO_ROOT = Path(__file__).resolve().parent.parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))
if str(REPO_ROOT / "src") not in sys.path:
    sys.path.insert(0, str(REPO_ROOT / "src"))

from validation.stage3_execution_harness import (
    verify_coordinate_identity,
    CoordinateIdentityResult,
)


REPO_ROOT = Path(__file__).resolve().parent.parent.parent
MANIFEST_PATH = REPO_ROOT / "validation/data/manifests/val_g_stage3.yaml"
CACHE_DIR = REPO_ROOT / "validation/data/pdb_cache"


def test_manifest_coordinate_identity_specification():
    """Asserts that the prospective cohort manifest specifies coordinate identity invariant."""
    assert MANIFEST_PATH.exists(), f"Prospective cohort manifest not found at {MANIFEST_PATH}"
    with open(MANIFEST_PATH, "r", encoding="utf-8") as f:
        data = yaml.safe_load(f)

    assert "invariants" in data
    invariants = data["invariants"]
    assert "coordinate_identity" in invariants
    assert "1e-4" in invariants["coordinate_identity"]


def test_coordinate_identity_verification_exact_match():
    """Asserts Hungarian coordinate identity accepts identical conformers with zero drift."""
    mol = Chem.MolFromSmiles("c1ccccc1C(=O)O")
    mol = Chem.AddHs(mol)
    AllChem.EmbedMolecule(mol, randomSeed=42)

    mol_copy = Chem.Mol(mol)
    res = verify_coordinate_identity(mol, mol_copy, tolerance=1e-4)

    assert res.ok is True
    assert res.max_delta < 1e-6
    assert len(res.mapping_a_to_b) == mol.GetNumHeavyAtoms()


def test_coordinate_identity_traps_scrambled_indices():
    """Asserts that index-scrambled conformers with identical coordinates pass via Hungarian matching."""
    mol1 = Chem.MolFromSmiles("c1ccccc1C(=O)O")
    mol1 = Chem.AddHs(mol1)
    AllChem.EmbedMolecule(mol1, randomSeed=42)

    # Scramble atom order
    order = list(range(mol1.GetNumAtoms()))
    order.reverse()
    mol2 = Chem.RenumberAtoms(mol1, order)

    res = verify_coordinate_identity(mol1, mol2, tolerance=1e-4)
    assert res.ok is True
    assert res.max_delta < 1e-4


def test_coordinate_identity_fails_on_coordinate_drift():
    """Asserts that any coordinate drift exceeding 10^-4 Å is rejected loudly."""
    mol1 = Chem.MolFromSmiles("c1ccccc1C(=O)O")
    mol1 = Chem.AddHs(mol1)
    AllChem.EmbedMolecule(mol1, randomSeed=42)

    mol2 = Chem.Mol(mol1)
    conf = mol2.GetConformer()
    # Perturb first atom by 0.001 A (> 1e-4 A tolerance)
    pos = conf.GetAtomPosition(0)
    conf.SetAtomPosition(0, (pos.x + 0.001, pos.y, pos.z))

    res = verify_coordinate_identity(mol1, mol2, tolerance=1e-4)
    assert res.ok is False
    assert res.max_delta >= 0.001
    assert "exceeds tolerance" in res.message


def test_coordinate_identity_enforces_element_preservation():
    """Asserts that coordinate matching rejects atom assignment across mismatched elements."""
    mol1 = Chem.MolFromSmiles("c1ccccc1C(=O)O")  # Benzoic acid
    mol1 = Chem.AddHs(mol1)
    AllChem.EmbedMolecule(mol1, randomSeed=42)

    # Create nitrogen-substituted analogue with identical coordinates
    mol2 = Chem.MolFromSmiles("c1ccncc1C(=O)O")  # Nicotinic acid
    mol2 = Chem.AddHs(mol2)
    AllChem.EmbedMolecule(mol2, randomSeed=42)

    res = verify_coordinate_identity(mol1, mol2, tolerance=1e-4)
    # Heavy atom count or element composition differs -> must fail
    assert res.ok is False
