# VAL-006 — 1HXW (HIV-1 protease homodimer + ritonavir), multi-chain protein

Real acquisition + docking validation for `docs/VALIDATION_CORPUS.md`'s
VAL-006 role. See that document's VAL-006 §4 record for the full
writeup; this README only orients the files.

## Files

- `1HXW.pdb` — real RCSB download (`curl -sf -o 1HXW.pdb
  https://files.rcsb.org/download/1HXW.pdb`). Real 2-chain assembly
  (A/B, obligate homodimer); one `RIT` (ritonavir) in chain B.
- `RIT_ideal.sdf` — real RCSB CCD ideal SDF for RIT (`curl -sf -o
  RIT_ideal.sdf https://files.rcsb.org/ligands/download/RIT_ideal.sdf`).
- `receptor.pdb` — both chains, protein-only (`ATOM`/`TER` records).
  Deliberately NOT reduced to a single chain, unlike VAL-001-003's
  3HTB/1IEP precedent — this role specifically needs the interface.
- `complex.pdb` — both chains + RIT (full real co-crystal).
- `receptor.pdbqt`/`.box.txt`/`.box.pdb` — via `mk_prepare_receptor.py
  --read_pdb receptor.pdb -o receptor -p -v --box_center 10.783 23.130
  3.858 --box_size 24 24 24` (box centered on the real co-crystal
  RIT's own centroid; 24 A, larger than VAL-003/004/005's 20 A, since
  ritonavir is a larger ligand).
- `RIT_ligand.pdbqt` — via `mk_prepare_ligand.py -i RIT_ideal.sdf -o
  RIT_ligand.pdbqt`.
- `docked_RIT.pdbqt`/`vina.log` — real Vina 1.2.7 docking output
  (exhaustiveness 8, box as above).
- `prepared_complex.pdb` — `dock2md prepare-complex --complex
  complex.pdb --reference-ligand RIT_ideal.sdf` output (RIT
  auto-detected in chain B, no override needed — not on PLIP's
  biolip_list).
- `val006_redocking/` — real `dock2md validate-docking --complex`
  output: **FAIL (poor)**, top-scored pose RMSD 3.90 Å (lowest-RMSD
  pose among the same 9 is 1.25 Å — real evidence of top-scored vs.
  lowest-RMSD divergence, not used for the pass/fail judgment by
  design).

## Status

Validated (2026-07-30). Real, complete 1 ns MD run from the real
crystal pose (`prepared_complex.pdb`, launched once VAL-005's
concurrent production run finished to avoid CPU contention): stable
throughout, and the catalytic Asp25/Asp29 hydrogen bonds — Asp25 being
the single most well-known residue in HIV protease biology, half of
the catalytic dyad this role's own candidate-selection checkpoint
named — held in 100% of analyzed frames. See
`docs/VALIDATION_CORPUS.md` VAL-006 §4 for full results.
