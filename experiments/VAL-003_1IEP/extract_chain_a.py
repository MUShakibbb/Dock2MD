"""
Real, reproducible extraction of chain A from the downloaded 1IEP.pdb
(RCSB, Abl kinase + imatinib/STI) for VAL-003 -- mirrors VAL-001/002's
own precedent of reducing 3HTB to chain A only.

Run: python extract_chain_a.py
Inputs: 1IEP.pdb (downloaded via `curl -sS -o 1IEP.pdb
        https://files.rcsb.org/download/1IEP.pdb`)
Outputs: complex_chainA.pdb (protein chain A + STI chain A, real
         co-crystal coordinates, unmodified), receptor_chainA.pdb
         (protein chain A only, no ligand -- for real docking).
"""

from pathlib import Path

lines = Path("1IEP.pdb").read_text().splitlines(keepends=True)
complex_lines = []
receptor_lines = []

for line in lines:
    if line.startswith(("ATOM", "HETATM")):
        chain = line[21]
        resname = line[17:20].strip()
        if chain != "A":
            continue
        if line.startswith("ATOM"):
            receptor_lines.append(line)
            complex_lines.append(line)
        elif resname == "STI":
            complex_lines.append(line)
    elif line.startswith("END"):
        complex_lines.append(line)
        receptor_lines.append(line)

Path("complex_chainA.pdb").write_text("".join(complex_lines))
Path("receptor_chainA.pdb").write_text("".join(receptor_lines))
print("complex_chainA.pdb:", sum(1 for l in complex_lines if l.startswith(("ATOM", "HETATM"))), "atoms")
print("receptor_chainA.pdb:", sum(1 for l in receptor_lines if l.startswith("ATOM")), "atoms")
