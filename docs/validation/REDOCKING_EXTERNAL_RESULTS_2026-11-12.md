# Redocking on the Astex Diverse Set: results, 2026-11-12

> **Correction, 2026-11-13 (issue #582).** This document said the hydrogen guard (F-C1) "refused the top-scored pose" for `1S3V_TQD` and `1XOQ_ROF`. That was an unverified attribution. The refusal happens before docking (0.5 s against about 10 s for a docking run), when `validate-docking` rebuilds the hydrogens of the crystal ligand's own coordinates to build the reference for the RMSD; the docked poses are identical in `validate-docking` and in `run` (same scores, coordinate difference 0.0 A in a direct check) and reconstruct without refusal; the same two systems complete in `run` (EV-BENCH-304). The heavy-atom RMSD that decides the verdict does not use those hydrogens. The coverage figures (66 of 85 ran, 19 typed refusals, none crashed) are unchanged; what changes is the reason given for 2 of the 19. Whether the guard should apply to the crystal reference is open (issue #582).

Protocol: `REDOCKING_EXTERNAL_PROTOCOL_2026-11-12.md`, committed in `f87ed26a` before any docking output. Generated tables: `REDOCKING_EXTERNAL_ANALYSIS_2026-11-12.md`. Evidence entry: `EV-BENCH-300`.

## What was run

- **Tree:** Dock2MD at `f87ed26aea07b9ada8532194d773d0563887ec4b`, which differs from `origin/main` `5ccb3574` only by the protocol and driver files (`git diff origin/main -- src` is empty); the driver checked that `dock2md` was imported from this worktree. Vina 1.2.5, Meeko 0.7.1, spyrmsd 0.9.0, RDKit 2026.03.6, Open Babel 3.1.0; 6 threads.
- **Data:** the 85 complexes of the Astex Diverse Set from Zenodo record 8278563 (checksums in the protocol), unmodified.
- **Runs:** 765 (85 systems x 3 seeds x 3 arms), 2026-11-12 04:37 to 11:24 UTC (6 h 47 min).
- **Arms:** A the tool (`validate-docking`, default path, expert inputs), B a standalone Meeko + Vina script with the tool's box rule, B25 the same with the published 25 A cube, C the published per-complex Vina results (read, not run).

## Results

Top-scored pose within 2.0 A (symmetry-corrected heavy-atom RMSD):

| Arm | Seed | Ran | Success of 85 (Wilson 95 %) | Success of those that ran |
|---|---|---|---|---|
| A, tool | 101 (primary) | 66 | 47 (55.3 %; 44.7 to 65.4) | 47 of 66 (71.2 %) |
| A, tool | 202 | 66 | 45 (52.9 %) | 45 of 66 |
| A, tool | 303 | 64 | 44 (51.8 %) | 44 of 64 |
| B, script, same box | 101 | 32 | 21 (24.7 %) | 21 of 32 |
| B25, script, 25 A cube | 101 | 32 | 19 (22.4 %) | 19 of 32 |
| C, published Vina | n/a | 85 | 50 (58.8 %; 48.2 to 68.7) | n/a |

The published column reproduces the 58 % printed in the PoseBusters paper (50 of 85), which checks the use of the results file.

1. **Wrapper fidelity.** On the 30 systems that both A and B ran at seed 101, the top-pose outcome agreed on 28 (19 both succeeded, 9 neither); the two that differ are `1N2J_PAF` and `1YGC_905`, one in each direction. At seeds 202 and 303 it agreed on 27 of 29 and 26 of 29. The tool's reported top-pose RMSD matched an independent `spyrmsd` recomputation from its own output SDF in all 196 successful runs (largest difference 0.0000 A). The tool's box matched the script's box to the 3 decimals the report prints (largest difference 0.0005 A).
2. **Against the published result.** On the systems it ran, A had the same top-pose outcome as published Vina on 62 of 66 (seed 101; 60 of 66 and 59 of 64 at seeds 202 and 303). On those 66 systems published Vina succeeded on 43 and A on 47; on the 19 systems A did not run, published Vina succeeded on 7 of 19. The published box (25 A cube) and ours differ, and the published exhaustiveness is in the supplement, which was not readable; a gap is therefore not attributed to the tool.
3. **Coverage, and why.** A ran 66 of 85 systems (seed 101) and refused 19, all with a typed Dock2MD error, **none crashed**: 17 at receptor preparation (Meeko has no template for a cofactor or glycan: HEM in 5 systems, NAG/BMA/MAN glycans in 6, one or two each of PLP, SIN, MRD, FPP/FRU/GLC and BME/CME; or an element without a covalent radius: Hg, V) and 2 because the **hydrogen guard (F-C1) refused the crystal ligand's rebuilt hydrogens before any docking** (`1S3V_TQD`, `1XOQ_ROF`; corrected 2026-11-13, see the note at the top). The bare script gave no check there: it reported a failure for `1S3V_TQD` (6.42 A) and a success for `1XOQ_ROF` (0.76 A); the tool never docked these two, so there is no pose of the tool to compare with.
4. **Intermittent refusals.** At seed 303 two further systems (`1SG0_STL`, `1T9B_1CS`) were refused that ran at seeds 101 and 202. Ten repeated Meeko receptor preparations of `1SG0_STL` failed twice (two different `RuntimeError`s), so the outcome of an identical input varies; filed as #569. The refusal message of the 17 receptor cases buries its cause under Meeko warnings; filed as #568.
5. **Seed consistency.** Outcomes changed across seeds for 5 of 66 systems in A (`1N2J_PAF`, `1N2V_BDI`, `1TOW_CRZ`, `1V4S_MRK`, `1YGC_905`), 3 of 32 in B, 2 of 32 in B25.

## What this study did not show, and cautions

- **Arm B is not a fair measure of what a practitioner can run.** It used Meeko's defaults without flags and did not complete on 53 of 85 systems (unknown residues, mostly crystallisation additives such as SO4, ACT, GOL, EDO that the tool handles, plus cofactors, glycans and element K). Its coverage must not be quoted as "the tool runs more systems than standard practice"; the valid comparison is the 30 systems both ran. A flag-tuned script (deleting residues) was not run.
- **Not a success-rate estimate for new targets.** The Astex set is a cleaned, third-party benchmark; 85 systems; seeds are not independent replicates of the systems.
- **The tool cannot redock cofactor-bearing receptors it cannot prepare** (17 of 85 here). That is a stated limit of this path, not a docking failure.
- Not done: PoseBusters checks of the top poses (optional item 7 of the protocol), the PoseBusters Benchmark set, a larger-exhaustiveness arm.

## Deviations from the protocol

1. The driver labelled any traceback text "crashed". For arm A the tool's own outcome marker (`DOCK2MD_OUTCOME: typed_error`) decides (rule 8): all 59 non-completed A runs carry it, so none is a crash. The driver's original labels (3 "crashed" at seed 101) are in `results.jsonl`; the analysis reclassifies. For arms B and B25 the refused/crashed split is a heuristic; read the two together.
2. Section 5b of the analysis (reasons for A's refusals, the subset analysis) and the 10-repetition Meeko test were added after seeing the results.
3. The smoke test used `1VCJ_IBA` for all three arms; outputs discarded, the system re-run in the study.

## Where

Raw outputs: `D:/Research_works/Dock2MD/Claude/redocking_external_2026-11-12/` (`runs/results.jsonl`, per-system logs, `runs/analysis.md`, `progress.log`).
