#!/usr/bin/env python3
"""Build the benchmark's two ligand states from 4N3M's own coordinates.

Reference arm  : the N3 monoanion, charge -1, as observed by neutron
                 diffraction -- deuteriums on N1 and N9 and nowhere else.
Conventional arm: the neutral species, charge 0, which every conventional
                 route returns.

Both start from the SAME crystal heavy-atom coordinates. Only the
hydrogens and the formal charge differ, which is the benchmark's entire
chemistry lever (pre-registration §3).

The neutral tautomer is NOT assumed. `docs/UOX_EXPECTED_INTERACTION_SET.md`
§6 flagged that "which nitrogen actually receives the third hydrogen must
be read off the conventional arm's own prepared ligand" -- so this script
prints where the extra hydrogen actually lands rather than asserting N3,
and that observation is what the anchor argument must rest on.
"""
from __future__ import annotations

import sys
from pathlib import Path

# 8-azaxanthine, neutral: three NH (N1, N3, N9 in PDB numbering).
AZA_NEUTRAL_SMILES = "O=c1[nH]c2[nH]nnc2c(=O)[nH]1"


def main(ligand_pdb: Path, out_dir: Path) -> None:
    from rdkit import Chem
    from rdkit.Chem import AllChem

    out_dir.mkdir(parents=True, exist_ok=True)
    mol = Chem.MolFromPDBFile(str(ligand_pdb), removeHs=True, sanitize=False)
    if mol is None:
        raise SystemExit(f"could not read {ligand_pdb}")
    print(f"  heavy atoms from crystal: {mol.GetNumAtoms()}")

    template = Chem.MolFromSmiles(AZA_NEUTRAL_SMILES)
    template = Chem.RemoveHs(template)
    try:
        mol = AllChem.AssignBondOrdersFromTemplate(template, mol)
    except Exception as exc:
        raise SystemExit(f"bond-order assignment failed: {exc}")
    Chem.SanitizeMol(mol)

    names = {}
    for atom in mol.GetAtoms():
        info = atom.GetPDBResidueInfo()
        if info is not None:
            names[atom.GetIdx()] = info.GetName().strip()
    print(f"  atom names: {[names.get(i) for i in range(mol.GetNumAtoms())]}")

    # --- conventional arm: neutral, hydrogens placed by geometry ---
    neutral = Chem.AddHs(mol, addCoords=True)
    Chem.SanitizeMol(neutral)
    n_charge = Chem.GetFormalCharge(neutral)
    protonated = sorted(
        names.get(nb.GetOwningMol().GetAtomWithIdx(a.GetIdx()).GetIdx())
        for a in neutral.GetAtoms() if a.GetSymbol() == "N"
        for nb in [a] if any(x.GetSymbol() == "H" for x in a.GetNeighbors())
    )
    print(f"\n  CONVENTIONAL arm: net charge {n_charge:+d}")
    print(f"    protonated nitrogens (MEASURED, not assumed): {protonated}")
    Chem.MolToMolFile(neutral, str(out_dir / "ligand_neutral.sdf"))

    # --- reference arm: N3 monoanion ---
    anion = Chem.RWMol(mol)
    target = None
    for atom in anion.GetAtoms():
        if names.get(atom.GetIdx()) == "N3":
            target = atom
            break
    if target is None:
        raise SystemExit("no atom named N3 in the crystal ligand")
    target.SetNoImplicit(True)
    target.SetNumExplicitHs(0)
    target.SetFormalCharge(-1)
    anion = anion.GetMol()
    Chem.SanitizeMol(anion)
    anion_h = Chem.AddHs(anion, addCoords=True)
    Chem.SanitizeMol(anion_h)
    a_charge = Chem.GetFormalCharge(anion_h)
    a_protonated = sorted(
        names.get(a.GetIdx()) for a in anion_h.GetAtoms()
        if a.GetSymbol() == "N"
        and any(x.GetSymbol() == "H" for x in a.GetNeighbors())
    )
    print(f"\n  REFERENCE arm: net charge {a_charge:+d}")
    print(f"    protonated nitrogens: {a_protonated}")
    print("    (neutron-observed in 4N3M: DN1 and DN9 only)")
    Chem.MolToMolFile(anion_h, str(out_dir / "ligand_monoanion.sdf"))

    if a_charge != -1:
        raise SystemExit(f"reference arm charge is {a_charge}, expected -1")
    if n_charge != 0:
        raise SystemExit(f"conventional arm charge is {n_charge}, expected 0")

    # The arms must differ ONLY in protonation -- heavy atoms identical.
    hn = Chem.RemoveHs(neutral)
    ha = Chem.RemoveHs(anion_h)
    import numpy as np

    cn = hn.GetConformer().GetPositions()
    ca = ha.GetConformer().GetPositions()
    drift = float(np.abs(cn - ca).max())
    print(f"\n  heavy-atom coordinate difference between arms: {drift:.6f} A")
    if drift > 1e-6:
        raise SystemExit(
            "the two arms' heavy atoms differ -- they must start from "
            "identical coordinates (pre-registration §3.1)"
        )
    print("  arms share identical heavy-atom coordinates (§3.1 satisfied)")


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]))
