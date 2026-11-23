"""RMSD of VAL-003's MD starting ligand pose to the crystal imatinib (DESIGN.md section 7, preflight (d)).

The VAL-003 archived MD input is a Vina-docked pose rebuilt into the receptor (`docked_sti_pose1_complex.pdb`,
ligand residue `LIG`); the crystal pose is `crystal_STI.sdf` (the deposited 1IEP imatinib, bond orders from the SDF).
Docking does not move the receptor, so both ligands are in the same frame and no superposition is applied. The
ligand's heavy atoms are matched by bond graph (RDKit, symmetry-aware), not by atom name, because the docked file
renames the atoms. This measures how far the MD starts from the crystal pose; it does not rescore anything.

Usage:
    python start_pose_rmsd_val003.py --docked docked_sti_pose1_complex.pdb --crystal crystal_STI.sdf
Prints one JSON object. Exits non-zero if the two ligands cannot be matched.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path


def ligand_block(pdb: Path, resname: str) -> str:
    lines = [ln for ln in pdb.read_text().splitlines() if ln.startswith("HETATM") and ln[17:20].strip() == resname]
    if not lines:
        raise SystemExit(f"no HETATM residue {resname!r} in {pdb}")
    return "\n".join(lines) + "\nEND\n"


def main(argv: list[str] | None = None) -> int:
    from rdkit import Chem
    from rdkit.Chem import AllChem, rdMolAlign

    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--docked", type=Path, required=True)
    parser.add_argument("--crystal", type=Path, required=True, help="crystal ligand SDF (the deposited coordinates)")
    parser.add_argument("--docked-resname", default="LIG")
    args = parser.parse_args(argv)

    crystal = Chem.MolFromMolFile(str(args.crystal), removeHs=True)
    if crystal is None:
        raise SystemExit(f"cannot read {args.crystal}")
    docked_raw = Chem.MolFromPDBBlock(ligand_block(args.docked, args.docked_resname), removeHs=True, proximityBonding=True)
    if docked_raw is None:
        raise SystemExit("cannot read the docked ligand")
    docked = AllChem.AssignBondOrdersFromTemplate(crystal, docked_raw)
    rms = rdMolAlign.CalcRMS(docked, crystal)       # symmetry-aware, no alignment
    report = {
        "docked_file": str(args.docked), "crystal_file": str(args.crystal),
        "heavy_atoms_crystal": crystal.GetNumAtoms(), "heavy_atoms_docked": docked.GetNumAtoms(),
        "heavy_atom_rmsd_angstrom_no_alignment": round(float(rms), 3),
    }
    print(json.dumps(report, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
