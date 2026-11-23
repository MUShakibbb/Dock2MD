# DD-351 fixture: a thrombin pocket with insertion-coded residues

`thrombin_pocket_reflig.pdb` is the DEKOIS 2.0 thrombin receptor (chymotrypsin
numbering) cut down to the 58 whole residues that have an atom within 7 A of the
docked top pose of the co-crystallized reference ligand, plus that ligand (`LIG`, chain `L`), 970 atoms.
It was cut from the complex file `dock2md screen` wrote for the reference
ligand; atom serials were renumbered to be consecutive and nothing else was
changed. Six of its residues carry an insertion code: Tyr60A, Pro60C, Trp60D,
Lys60F, Glu97A and Arg221A.

It exists because PLIP 3.0.0 rewrites the residue number of every
insertion-coded residue to 0 (DD-350), and a synthetic file would not show
which contacts a real pocket loses or gains when that is corrected.
