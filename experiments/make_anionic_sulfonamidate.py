import warnings; warnings.filterwarnings("ignore")
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem
import MDAnalysis as mda

SRC = "/mnt/d/Research_works/Dock2MD/Claude/experiments/VAL-005_1CIL/run_output_v1_dd151_replica_05"
SDF = SRC + "/param/ligand.acpype/ligand.sdf"

m = Chem.MolFromMolFile(SDF, removeHs=False)
print("ligand.sdf: %d atoms, %d H, formal charge %d"
      % (m.GetNumAtoms(), sum(1 for a in m.GetAtoms() if a.GetSymbol() == "H"),
         Chem.GetFormalCharge(m)))

# pose check against the solvated box
u = mda.Universe(SRC + "/prep/system_ions.gro")
lig = u.select_atoms("resname MOL")
conf = m.GetConformer()
sdf_xyz = np.array([[conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y, conf.GetAtomPosition(i).z]
                    for i in range(m.GetNumAtoms())])
gro_xyz = lig.positions
print("sdf centroid %s" % np.round(sdf_xyz.mean(axis=0), 3))
print("gro centroid %s" % np.round(gro_xyz.mean(axis=0), 3))
# nearest-neighbour match, sdf -> gro
d = np.linalg.norm(sdf_xyz[:, None, :] - gro_xyz[None, :, :], axis=2)
print("max nearest-neighbour offset sdf->gro: %.4f A" % d.min(axis=1).max())

# find the sulfonamide N: bonded to S that also carries 2 O
target = None
for a in m.GetAtoms():
    if a.GetSymbol() != "N":
        continue
    for nb in a.GetNeighbors():
        if nb.GetSymbol() == "S" and sum(1 for x in nb.GetNeighbors() if x.GetSymbol() == "O") == 2:
            target = a
if target is None:
    raise SystemExit("sulfonamide N not found")
hs = [nb.GetIdx() for nb in target.GetNeighbors() if nb.GetSymbol() == "H"]
print("sulfonamide N idx %d, H count %d" % (target.GetIdx(), len(hs)))
assert len(hs) == 2, "expected the neutral 2H form"

em = Chem.RWMol(m)
em.RemoveAtom(hs[-1])
n = em.GetAtomWithIdx(target.GetIdx())
n.SetFormalCharge(-1)
n.SetNoImplicit(True)
out = em.GetMol()
Chem.SanitizeMol(out)
print("anionic: %d atoms, %d H, formal charge %d"
      % (out.GetNumAtoms(), sum(1 for a in out.GetAtoms() if a.GetSymbol() == "H"),
         Chem.GetFormalCharge(out)))
print("SMILES:", Chem.MolToSmiles(Chem.RemoveHs(out)))
W = "/mnt/d/Research_works/Dock2MD/Claude/experiments/VAL-005_1CIL/DIAGNOSTIC_dd201_zn_dummy_ANIONIC"
import os; os.makedirs(W, exist_ok=True)
Chem.MolToMolFile(out, W + "/ligand_anionic.sdf")
print("written:", W + "/ligand_anionic.sdf")
