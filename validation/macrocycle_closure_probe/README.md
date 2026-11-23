# Macrocycle closure probe (issue #523, DD-478)

Measures whether Meeko's default macrocycle opening gives ring-opened Vina poses and whether
`--rigid_macrocycles` avoids it, on rapamycin (VAL-012 receptor and box, Vina 1.2.5, Meeko 0.7.1,
exhaustiveness 8, nine modes, seeds 101 to 103).

1. `prep.py`: one RDKit conformer (seed 7), both PDBQT variants.
2. `measure.py`: Vina over the three seeds for each variant.
3. `analyze.py`: the longest bond of the molecule in each PDBQT's `REMARK SMILES`, per pose.

Result (2026-11-09): default 0 of 27 poses closed (longest bond 18.9 to 25.8 A); rigid 27 of 27 closed (1.6 A).
Paths are absolute and are the ones used that day; edit them to rerun. A first draft of the analysis looked up
atoms in the input molecule instead of the PDBQT's own SMILES and reported 1.2 A for every default pose; it is not
included, and `analyze.py` is the corrected version.
