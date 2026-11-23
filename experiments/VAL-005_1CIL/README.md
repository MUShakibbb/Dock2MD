# VAL-005 — 1CIL (human carbonic anhydrase II + ETS), metalloprotein

Real acquisition + docking validation + real MD run for
`docs/VALIDATION_CORPUS.md`'s VAL-005 role. See that document's
VAL-005 §4 record for the full writeup; this README only orients the
files. DD-111 (catalytic metal-ion handling, see
`docs/DESIGN_DECISIONS.md`) was implemented same-day to unblock the MD
stage.

## Files

- `1CIL.pdb` — real RCSB download (`curl -sf -o 1CIL.pdb
  https://files.rcsb.org/download/1CIL.pdb`). Single chain, one
  catalytic `ZN`, one `ETS` (dorzolamide-class sulfonamide inhibitor).
- `ETS_ideal.sdf` — real RCSB CCD ideal SDF for ETS (`curl -sf -o
  ETS_ideal.sdf https://files.rcsb.org/ligands/download/ETS_ideal.sdf`).
- `receptor.pdb` — protein-only (chain A, `ATOM` records only).
- `complex.pdb` — protein + `ZN` + `ETS` (full real co-crystal).
- `receptor.pdbqt`/`.box.txt`/`.box.pdb` — via `mk_prepare_receptor.py
  --read_pdb receptor.pdb -o receptor -p -v --box_center -4.320 3.630
  14.548 --box_size 20 20 20` (box centered on the real co-crystal
  ETS's own centroid). Protein-only receptor — the ZN is not present
  for docking (Vina has no native metal-coordination scoring term).
- `ETS_ligand.pdbqt` — via `mk_prepare_ligand.py -i ETS_ideal.sdf -o
  ETS_ligand.pdbqt`.
- `docked_ETS.pdbqt`/`vina.log` — real Vina 1.2.7 docking output
  (exhaustiveness 8, box as above).
- `prepared_complex.pdb` — `dock2md prepare-complex --complex
  complex.pdb --reference-ligand ETS_ideal.sdf` output (ETS
  auto-detected, no override needed — not on PLIP's biolip_list).
- `val005_redocking/` — real `dock2md validate-docking --complex`
  output: **PASS (excellent)**, top-scored pose RMSD 0.47 Å.
- `md_basic.yaml` — real MD config, points at `prepared_complex.pdb`
  (regenerated after DD-111, now includes the Zn²⁺).
- `run_output/` — symlink to
  `<data-root>/experiments/VAL-005_1CIL/run_output`
  (not committed, per the heavy-file convention).

## Status

Validated (2026-07-30). DD-111 (catalytic metal-ion handling)
implemented same day: `md run`'s complex-mode receptor derivation used
to strip every non-protein HETATM (DD-075's contract), including the
catalytic Zn²⁺; it now keeps recognized metal ions, using GROMACS's
own bundled `amber14sb.ff` nonbonded ion support. Real, complete 1 ns
MD run: stable throughout (backbone RMSD second-half std 0.005 nm,
tightest of any system in this corpus so far), and all three
zinc-coordinating histidines from this role's own candidate-selection
checkpoint (His94/His96/His119) show up as real, detected interactions
across the trajectory — see `docs/VALIDATION_CORPUS.md` VAL-005 §4 for
full results.

**Note on `complex.pdb`/`receptor.pdb`:** these were regenerated to
preserve 1CIL's own real `TER` record between the last protein atom
and the Zn²⁺ HETATM line — the first acquisition pass had dropped it,
which made `gmx pdb2gmx` fail ("residues in the chain ... do not have
a consistent type") since it needs an explicit chain break between
protein and a same-chain-ID ion. Not a DD-111 code defect — a
data-preparation detail specific to this system's files.
