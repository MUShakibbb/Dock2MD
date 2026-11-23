"""M2 regression: `HydrogenOptimizer` must reuse the DD-040 bonded-metal
gate instead of silently falling back to UFF for coordination chemistry.

`LigandPreparer` explicitly rejects a bonded transition/post-transition
metal with no MMFF parameters ("UFF is not a scientifically defensible
fallback for coordination chemistry (DD-040)"). The reconstruction/MD
path runs `HydrogenOptimizer` on the same molecule class -- the gate
must fire there too, loudly (`ChemistryMismatchError`), rather than
silently UFF-optimizing hydrogen positions around the coordinated metal
that PLIP and downstream MD then start from.

Strategy: build a `Ligand` whose RDKit mol carries a bonded Zn and NO
MMFF parameters (monkeypatched `MMFFGetMoleculeProperties` -> None, so
the MMFF branch is skipped without depending on RDKit's real parameter
tables), and assert `optimize()` raises instead of returning a
UFF-optimized ligand. A companion test asserts a metal-free ligand with
no MMFF parameters still takes the UFF fallback (no regression for
legitimate UFF use, e.g. boron).
"""

from __future__ import annotations

import pytest

from dock2md.chemistry import HydrogenOptimizer
from dock2md.exceptions import ChemistryMismatchError
from dock2md.models import Atom, Ligand


def _ligand_from_smiles(smiles: str) -> Ligand:
    from rdkit import Chem
    from rdkit.Chem import AllChem

    mol = Chem.MolFromSmiles(smiles)
    assert mol is not None
    mol = Chem.AddHs(mol)
    AllChem.EmbedMolecule(mol, randomSeed=42)

    atoms = [
        Atom(
            index=i, name=f"A{i}", element=atom.GetSymbol(),
            residue_name="LIG", residue_index=1, chain_id="Z",
            x=0.0, y=0.0, z=0.0,
        )
        for i, atom in enumerate(mol.GetAtoms())
    ]
    return Ligand(
        filename="m2-test", name="M2", rdkit_mol=mol,
        atoms=atoms, bonds=[],
    )


def _no_mmff(monkeypatch) -> None:
    from rdkit.Chem import AllChem

    monkeypatch.setattr(AllChem, "MMFFGetMoleculeProperties", lambda molecule: None)


def test_bonded_metal_without_mmff_is_refused_not_uff_optimized(monkeypatch):
    _no_mmff(monkeypatch)
    ligand = _ligand_from_smiles("O=C(O[Zn])c1ccccc1")
    with pytest.raises(ChemistryMismatchError, match="DD-040"):
        HydrogenOptimizer(ligand).optimize()


def test_metal_free_ligand_without_mmff_still_uses_uff(monkeypatch):
    _no_mmff(monkeypatch)
    ligand = _ligand_from_smiles("OB(O)c1ccccc1")
    optimized = HydrogenOptimizer(ligand).optimize()
    assert optimized is not None
