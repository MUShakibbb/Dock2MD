"""Reorder so W1 follows the ligand: protein -> ligand -> W1 -> bulk SOL.

Found by the construction qualification. `pdb2gmx` emits the retained
crystallographic water W1 as a SOL molecule immediately after the protein.
Appending the ligand after that leaves SOL split into two blocks --
W1 before the ligand, bulk solvent after -- and `genion` refuses:

    The solvent group SOL is not continuous: index[3]=9373, index[4]=9387

That is the right refusal. The fix is ordering, not a flag: the ligand is
placed before W1 so that every SOL molecule is contiguous.
"""
import sys
from pathlib import Path

work = Path(sys.argv[1])

prot = (work / "prot.gro").read_text().splitlines()
lig = (work / "ligand.acpype/ligand_GMX.gro").read_text().splitlines()
n_prot, n_lig = int(prot[1]), int(lig[1])
prot_atoms, lig_atoms = prot[2:2 + n_prot], lig[2:2 + n_lig]
box = prot[2 + n_prot]

# Split the protein block at the first SOL residue (that is W1).
first_sol = next(
    i for i, line in enumerate(prot_atoms) if line[5:10].strip() in ("SOL", "HOH")
)
protein_only = prot_atoms[:first_sol]
w1_atoms = prot_atoms[first_sol:]
print(f"  protein atoms      : {len(protein_only)}")
print(f"  W1 atoms (moved)   : {len(w1_atoms)}")
print(f"  ligand atoms       : {len(lig_atoms)}")

ordered = protein_only + lig_atoms + w1_atoms
out = ["UOX benchmark system", f"{len(ordered):5d}"] + ordered + [box]
(work / "complex.gro").write_text("\n".join(out) + "\n")

# Mirror the order in [ molecules ].
top = (work / "topol.top").read_text().splitlines()
head, mols = [], []
in_mols = False
for line in top:
    if line.strip().replace(" ", "").startswith("[molecules]"):
        in_mols = True
        head.append(line)
        continue
    (mols if in_mols else head).append(line)

entries = [m for m in mols if m.strip() and not m.strip().startswith(";")]
comments = [m for m in mols if m.strip().startswith(";")]
proteins = [e for e in entries if e.split()[0].startswith("Protein")]
ligands = [e for e in entries if e.split()[0] == "ligand"]
sols = [e for e in entries if e.split()[0] == "SOL"]
# W1's own SOL line is the one with count 1.
w1_line = [s for s in sols if s.split()[1] == "1"]
bulk = [s for s in sols if s.split()[1] != "1"]

new_mols = proteins + ligands + w1_line + bulk
(work / "topol.top").write_text(
    "\n".join(head + comments + new_mols) + "\n"
)
print("  [ molecules ] order: "
      + ", ".join(m.split()[0] + "x" + m.split()[1] for m in new_mols))
