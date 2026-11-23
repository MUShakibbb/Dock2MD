"""
Build the §4.2 EXPERIMENTAL bound state: the zwitterion.
  N13 deprotonated  (sulfonamidate, -1)  : 2H -> 1H
  N14 protonated    (ammonium,     +1)   : 1H -> 2H
  net 0, 35 atoms, 16 H  -- same counts as the neutral form.

Atom order is fixed as: original order, minus the H removed from N13,
then the new H on N14 appended last. The same order is used for the SDF
given to ACPYPE and for the box coordinates, so the two cannot drift.
"""
import warnings; warnings.filterwarnings("ignore")
import numpy as np, os
from rdkit import Chem
import MDAnalysis as mda

SRC = "/mnt/d/Research_works/Dock2MD/Claude/experiments/VAL-005_1CIL/run_output_v1_dd151_replica_05"
NEU = "/mnt/d/Research_works/Dock2MD/Claude/experiments/VAL-005_1CIL/DIAGNOSTIC_dd201_zn_dummy_S1S2"
W = "/mnt/d/Research_works/Dock2MD/Claude/experiments/VAL-005_1CIL/DIAGNOSTIC_dd201_zn_dummy_ZWITTERION"
os.makedirs(W, exist_ok=True)
NH = 1.01  # A

m = Chem.MolFromMolFile(SRC + "/param/ligand.acpype/ligand.sdf", removeHs=False)

def sulfonamide_N(mol):
    for a in mol.GetAtoms():
        if a.GetSymbol() != "N": continue
        for nb in a.GetNeighbors():
            if nb.GetSymbol() == "S" and sum(1 for x in nb.GetNeighbors() if x.GetSymbol() == "O") == 2:
                return a.GetIdx()
def amine_N(mol, exclude):
    for a in mol.GetAtoms():
        if a.GetSymbol() == "N" and a.GetIdx() != exclude:
            return a.GetIdx()

n13, = [sulfonamide_N(m)]
n14 = amine_N(m, n13)
h_on_n13 = [nb.GetIdx() for nb in m.GetAtomWithIdx(n13).GetNeighbors() if nb.GetSymbol() == "H"]
h_on_n14 = [nb.GetIdx() for nb in m.GetAtomWithIdx(n14).GetNeighbors() if nb.GetSymbol() == "H"]
print("N13 idx %d (%dH)  N14 idx %d (%dH)" % (n13, len(h_on_n13), n14, len(h_on_n14)))
assert len(h_on_n13) == 2 and len(h_on_n14) == 1
drop_idx = h_on_n13[-1]                       # 0-based index in the original order

em = Chem.RWMol(m)
em.RemoveAtom(drop_idx)
# indices above drop_idx shift down by one
adj = lambda i: i - 1 if i > drop_idx else i
a13, a14 = em.GetAtomWithIdx(adj(n13)), em.GetAtomWithIdx(adj(n14))
a13.SetFormalCharge(-1); a13.SetNoImplicit(True)
a14.SetFormalCharge(+1); a14.SetNumExplicitHs(1)
mol = em.GetMol(); Chem.SanitizeMol(mol)
mol = Chem.AddHs(mol, onlyOnAtoms=[adj(n14)], addCoords=True)
Chem.SanitizeMol(mol)
print("zwitterion: %d atoms, %d H, net charge %d"
      % (mol.GetNumAtoms(), sum(1 for a in mol.GetAtoms() if a.GetSymbol() == "H"),
         Chem.GetFormalCharge(mol)))
print("SMILES:", Chem.MolToSmiles(Chem.RemoveHs(mol)))
assert mol.GetNumAtoms() == 35 and Chem.GetFormalCharge(mol) == 0
Chem.MolToMolFile(mol, W + "/ligand_zwitterion.sdf")

# ---- box coordinates, same order ----
u = mda.Universe(NEU + "/system_dummy.gro")
lig = u.select_atoms("resname MOL")
names = [a.name for a in lig]
pos = lig.positions.copy()
drop_name = names[drop_idx]
print("dropping %s from N13; appending a new H on N14" % drop_name)

keep = [i for i in range(len(names)) if i != drop_idx]
# place the new N14 hydrogen: opposite the sum of N14's existing bond vectors
i14 = names.index("N2")
nbrs = ["C4", "C9", "H8"]
v = np.zeros(3)
for nb in nbrs:
    d = pos[names.index(nb)] - pos[i14]
    v += d / np.linalg.norm(d)
newh = pos[i14] - NH * v / np.linalg.norm(v)
print("new H placed %.3f A from N2; closest other atom %.3f A"
      % (np.linalg.norm(newh - pos[i14]),
         min(np.linalg.norm(newh - pos[j]) for j in range(len(names)) if j != i14)))

new_names = [names[i] for i in keep] + ["H17"]
new_pos = np.vstack([pos[keep], newh])
np.save(W + "/lig_box_pos.npy", new_pos)
open(W + "/lig_box_names.txt", "w").write("\n".join(new_names))
print("box ligand block: %d atoms, order = original minus %s, new H last" % (len(new_names), drop_name))
