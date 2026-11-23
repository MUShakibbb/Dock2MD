"""Prepare rapamycin (RDKit ETKDG conformer) and the receptor for the #523 measurement. Measurement only."""
import csv
import subprocess
import os

from rdkit import Chem
from rdkit.Chem import AllChem

D = "/home/mushakibbb/.claude/jobs/bc308237/tmp/m523/"
BIN = "/home/mushakibbb/miniconda3/envs/dock2md-ci/bin/"
REC = "/mnt/d/Research_works/Dock2MD/Claude/redocking_rerun_2026-11-07/armA/R7/seed101/derived_inputs/receptor_from_complex.pdb"
os.chdir(D)
smi = list(csv.DictReader(open("../macro_rapa/ligands.csv")))[0]["smiles"]
m = Chem.AddHs(Chem.MolFromSmiles(smi))
AllChem.EmbedMolecule(m, randomSeed=7, useRandomCoords=True)
AllChem.MMFFOptimizeMolecule(m, maxIters=2000)
Chem.MolToMolFile(m, "rapa.mol")
env = dict(os.environ, PYTHONNOUSERSITE="1")
for name, extra in (("default", []), ("rigid", ["--rigid_macrocycles"])):
    r = subprocess.run([BIN + "mk_prepare_ligand.py", "-i", "rapa.mol", "-o", f"rapa_{name}.pdbqt", *extra],
                       capture_output=True, text=True, env=env)
    print(name, r.returncode, r.stderr[-300:])
r = subprocess.run([BIN + "mk_prepare_receptor.py", "-i", REC, "-o", "rec", "-p", "-a"],
                   capture_output=True, text=True, env=env)
print("receptor", r.returncode, r.stdout[-300:], r.stderr[-300:])
print(sorted(os.listdir(".")))
