# Docked-pose hand-over: results, 2026-11-12

Protocol: `DOCKED_POSE_HANDOVER_PROTOCOL_2026-11-12.md`, committed in `b3422545` before any output. Generated tables: `DOCKED_POSE_HANDOVER_ANALYSIS_2026-11-12.md`. Evidence entry: `EV-BENCH-301`.

## What was run

- **Tree:** Dock2MD at `fb6083d3c272ae3c6cf2e5b6f19cfef78ca5e042` (`origin/main` `e429fc31` plus the protocol and driver files; `src/` identical to main); the driver checked the import path. Vina 1.2.5, Meeko 0.7.1, Open Babel 3.1.0, RDKit 2026.03.6, 6 threads. Run 13:44 to 14:14 UTC on 2026-11-12 (30 minutes).
- **Systems:** the 32 Astex Diverse systems for which the standalone Vina arm of `EV-BENCH-300` completed at seed 101.
- **Conditions:** P1, Vina poses from a ligand prepared by Meeko (the poses of that earlier arm, unchanged); P2, new Vina runs (same receptor, box, exhaustiveness 8, seed 101) from a ligand prepared with `obabel` (all 32 docked).
- **Poses:** Vina returned fewer than nine modes for some ligands (energy range), so the poses that exist are **250 (P1) and 255 (P2)**. The driver had been told to expect nine; rows for non-existent poses (213 in total) are excluded in the analysis (see Deviations).
- **Check:** for each pose and route the returned ligand's standard InChI (hydrogens removed, stereo from the pose's coordinates) was compared layer by layer with the reference ligand's InChI.

## Results (poses that exist)

| Ligand prepared by | Route | Poses | Identical to the declared ligand | Differs | Refused | Failed |
|---|---|---|---|---|---|---|
| Meeko (P1) | Dock2MD (`build` + `reconstruct-ligand`) | 250 | 250 | 0 | 0 | 0 |
| Meeko (P1) | Meeko export | 250 | 250 | 0 | 0 | 0 |
| Meeko (P1) | Open Babel conversion | 250 | 0 | 235 | 0 | 15 (unreadable) |
| Open Babel (P2) | Dock2MD | 255 | 255 | 0 | 0 | 0 |
| Open Babel (P2) | Meeko export | 255 | 0 | 0 | 246 | 9 (Meeko crash on one system) |
| Open Babel (P2) | Open Babel conversion | 255 | 0 | 239 | 0 | 16 (unreadable) |

1. **Dock2MD returned the declared ligand on all 505 poses, with no refusal and no failure.** This is partly by construction: its chemistry comes from the reference ligand, so identity of atoms, bonds, charges and hydrogens is expected whenever it builds. What the table adds is that nothing was refused or crashed on docked poses from two preparation routes, that the stereochemistry realised by the coordinates matched the reference on every pose, and that the route works on a PDBQT not made by Meeko.
2. **Meeko export is as good as Dock2MD when the ligand was prepared by Meeko (250 of 250), and cannot restore chemistry otherwise:** on the Open Babel-prepared PDBQT it refused 246 poses ("sdf_string does not contain molecular data", the documented consequence of the missing SMILES record) and crashed with a `TypeError` on the 9 poses of one system. This is Meeko's documented scope, not a defect of Meeko.
3. **Open Babel conversion never reproduced the ligand:** 0 of 505. Most differences are the hydrogen count and formula (the united-atom PDBQT drops non-polar hydrogens and bond orders are perceived from geometry); in about 45 % of the poses that differ (106 of 235 and 105 of 239) the stereo layers differ as well; 31 poses could not be read by RDKit. This route is not used to finalise ligand chemistry in practice; it is included as the naive baseline.

## What this study did and did not show

- **It does not show that Dock2MD is more accurate than Meeko on Meeko-prepared poses:** they are equal here. The difference is the reference (any PDBQT can be restored, and a contradiction is refused), not the result on Meeko-prepared input.
- **Stereo gate not exercised.** Vina preserves the input chirality, so no pose realised a different stereoisomer, and the gate had nothing to refuse. The gate's evidence is the 12 registry cases of `EV-BENCH-291`.
- **Limits:** 32 systems, the ones whose receptors the standalone script could prepare (cofactor-free receptors); Vina only; Open Babel 3.1.0 for P2; the reference is the crystal ligand SDF; Dock2MD needs a reference ligand, the other routes need none.

## Deviations from the protocol

1. The driver ran poses 1 to 9 per system; Vina returned fewer for some ligands. The analysis uses the actual pose counts (read from the `MODEL` records) and excludes the 213 rows for non-existent poses. Counting them would have produced 38 and 33 spurious "failures" for Dock2MD and Meeko.
2. Two driver errors were fixed after the smoke test on `1VCJ_IBA` (the `build` output argument is a directory; hydrogens are removed after sanitising), as the protocol allowed; the whole study was then run once.

## Where

`D:/Research_works/Dock2MD/Claude/docked_pose_handover_2026-11-12/` (`results.jsonl`, per-pose files, `analysis.md`, `driver.log`).
