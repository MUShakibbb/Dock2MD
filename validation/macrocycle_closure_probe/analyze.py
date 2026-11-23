"""Closure check from saved Vina outputs. Graph = the molecule in each PDBQT's `REMARK SMILES`, indexed by `REMARK SMILES IDX`."""
import re
import sys
from pathlib import Path

import numpy as np
from rdkit import Chem

D = Path("/home/mushakibbb/.claude/jobs/bc308237/tmp/m523")
for f in sorted(D.glob("out_*.pdbqt")):
    text = f.read_text()
    smi = re.search(r"^REMARK SMILES (\S+)", text, re.M).group(1)
    params = Chem.SmilesParserParams()
    params.removeHs = False
    mol = Chem.MolFromSmiles(smi, params)
    bonds = [(b.GetBeginAtomIdx() + 1, b.GetEndAtomIdx() + 1) for b in mol.GetBonds()]
    ring = {(b.GetBeginAtomIdx() + 1, b.GetEndAtomIdx() + 1) for b in mol.GetBonds() if b.IsInRing()}
    rows = []
    for k, block in enumerate([b for b in text.split("ENDMDL") if "ATOM" in b], 1):
        score = float(re.search(r"REMARK VINA RESULT:\s+(-?\d+\.\d+)", block).group(1))
        pairs = []
        for line in block.splitlines():
            if line.startswith("REMARK SMILES IDX"):
                nums = [int(x) for x in line.split()[3:]]
                pairs += list(zip(nums[0::2], nums[1::2]))
        inv = dict(pairs)  # smiles idx -> pdbqt serial
        xyz = {}
        for line in block.splitlines():
            if line.startswith(("ATOM", "HETATM")):
                xyz[int(line[6:11])] = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
        d = [(float(np.linalg.norm(xyz[inv[i]] - xyz[inv[j]])), (i, j)) for i, j in bonds if i in inv and j in inv]
        worst, where = max(d)
        rows.append((k, score, worst, len(d), len(bonds)))
    print(f.name, "bonds checked", rows[0][3], "of", rows[0][4])
    print("   " + "  ".join(f"p{k}:{s:.1f}/{w:.1f}A{'*' if w > 2.2 else ''}" for k, s, w, _, _ in rows))
