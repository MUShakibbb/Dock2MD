# VAL-003 — 1IEP (Abl kinase + imatinib/STI), flexible ligand

Real acquisition + docking validation for `docs/VALIDATION_CORPUS.md`'s
VAL-003 role. See that document's VAL-003 §4 record for the full
writeup; this README only orients the files.

## Files

- `1IEP.pdb` — real RCSB download (`curl -sS -o 1IEP.pdb
  https://files.rcsb.org/download/1IEP.pdb`).
- `STI_ideal.sdf` — real RCSB CCD ideal SDF for STI (imatinib)
  (`curl -sS -o STI_ideal.sdf
  https://files.rcsb.org/ligands/download/STI_ideal.sdf`).
- `extract_chain_a.py` — reproduces `complex_chainA.pdb`/
  `receptor_chainA.pdb` from `1IEP.pdb` (chain A only, same precedent
  as VAL-001/002's 3HTB chain-A extraction).
- `receptor_chainA.pdbqt`/`.box.txt`/`.box.pdb` — via
  `mk_prepare_receptor.py --read_pdb receptor_chainA.pdb -o
  receptor_chainA -p -v --box_center 15.614 53.380 15.455 --box_size
  20 20 20` (box centered on the real co-crystal STI's own centroid).
- `STI_ligand.pdbqt` — via `mk_prepare_ligand.py -i STI_ideal.sdf -o
  STI_ligand.pdbqt`.
- `crystal_STI.sdf` — the real crystal pose's own coordinates
  (`complex_chainA.pdb`'s STI HETATM records) with STI_ideal.sdf's
  bond orders restored via
  `ligand_chemistry_restoration.restore_ligand_chemistry_from_complex`
  (DD-104's mechanism, not `AtomMapper`).
- `docked_STI.pdbqt` — real Vina docking output (manual run,
  exhaustiveness 8, box as above) used for the standalone
  `dock2md build` reconstruction test.
- `reconstructed_complex.pdb/` — `dock2md build -r receptor_chainA.pdb
  -d docked_STI.pdbqt -l STI_ideal.sdf --engine vina` output.
- `val003_redocking/` — `dock2md validate-docking --receptor
  receptor_chainA.pdbqt --crystal-ligand crystal_STI.sdf --dock-ligand
  crystal_STI.sdf --engine vina --exhaustiveness 8` output: **PASS
  (excellent)**, top-scored pose RMSD 0.38 Å.
- `md_basic.yaml` — real MD config, points `complex:` directly at
  `reconstructed_complex.pdb/docked_sti_pose1_complex.pdb` (the
  `dock2md build` output above — an independently-docked pose, never
  passed through `dock2md dock`).
- `run_output/` — symlink to
  `<data-root>/experiments/VAL-003_1IEP/run_output`
  (not committed, per the heavy-file convention).

## Status

**Validated (2026-07-30).** Real, complete 1 ns MD run (GAFF2/GROMACS)
from `reconstructed_complex.pdb` — DD-105 auto-detected the ligand
residue (`LIG`, chain L), no override needed. Most persistent
protein-ligand interaction: hydrogen bond to Met318 in 100% of frames —
the real, published, canonical Abl-kinase hinge-region contact
imatinib is known to make. See `docs/VALIDATION_CORPUS.md` VAL-003 §4
for the full writeup.

**Also serves as VAL-009's evidence (reassessed 2026-07-31, no new
asset needed).** This run's real input — an externally, independently
Vina-docked pose, reconstructed via `dock2md build`, fed straight into
`md run`'s complex mode with no Dock2MD-executed docking step — is
exactly VAL-009's ("already-docked-complex entry point") target
scenario. See `docs/VALIDATION_CORPUS.md` VAL-009 §4.
