# Redocking on an external set: protocol, 2026-11-12

Pre-specified protocol for validating `dock2md validate-docking` (redocking, symmetry-corrected RMSD since DD-214) on an **external, third-party set**: the Astex Diverse Set (85 complexes) as distributed with the PoseBusters paper. It is written and committed **before any docking output of this study exists**; the commit timestamp is the pre-specification record (a public record, so "pre-specified", not "pre-registered").

It closes the gap `EV-BENCH-290` recorded under "Not shown": that study measured 7 corpus systems (5 of 7 passed with the default self-docking), descriptive, N of 7, with no external set. This study does not supersede it; both stay on record.

## 1. Questions (and what is not asked)

1. **Wrapper fidelity.** Does the default `validate-docking` path give the same top-pose outcomes as a standalone AutoDock Vina plus Meeko script run with the same box, Vina settings and seeds? A difference would be a defect or a design effect in preparation, box handling, pose reconstruction or RMSD, and is to be traced, not explained away.
2. **Context.** How does the top-pose success rate compare with the published Vina result on the same 85 complexes (PoseBusters paper: 58 % within 2 Å; box a 25 Å cube at the crystal ligand's centre; exhaustiveness and version in the paper's supplement, not read)?
3. **Failure classes.** How many of the 85 systems succeed, are refused with a typed error, or crash? Refusals are counted apart from crashes (CLAUDE.md rule 8).

Not asked: which docking engine or scoring function is better; any success-rate claim for Dock2MD beyond "this wrapper reproduces a standalone script on this set"; cross-docking; redocking of the PoseBusters Benchmark set (a possible later extension, not part of this protocol).

## 2. Tree, environment, engine

- Source tree: the worktree of the branch that carries this file, from `origin/main` `5ccb3574` or a later commit recorded in each result file; the driver refuses to run unless `dock2md.__file__` lies under that worktree's `src`.
- Invocation: `python -m dock2md validate-docking` only.
- Environment: `PYTHONNOUSERSITE=1`, `PYTHONPATH=<worktree>/src`, interpreter `/home/mushakibbb/miniconda3/envs/dock2md/bin/python`; `PATH` begins with `/usr/bin` because the environment's own `vina` is a broken symlink (recorded in `EV-BENCH-290`). Engine: AutoDock Vina 1.2.5 (`/usr/bin/vina`). Meeko 0.7.1, spyrmsd 0.9.0, RDKit 2026.03.6, Open Babel 3.1.0.
- Threads: `--cpu 6` and `nice -n 10`; machine-specific, never written into package code, YAML or documentation.
- Heavy outputs: `/mnt/d/Research_works/Dock2MD/Claude/redocking_external_2026-11-12/`.

## 3. Data (external, not edited)

Zenodo record 8278563, `posebusters_paper_data.zip` (md5 `f004ac7c4e68317b5348497d2bb6bee6`), CC-BY 4.0; `astex_diverse_set/` with the 85 identifiers of `astex_diverse_set_ids.txt`. Per complex: `<ID>_protein.pdb` (receptor, no ligand, no solvent, cofactors kept), `<ID>_ligand.sdf` (crystal pose: box and RMSD reference), `<ID>_ligand_start_conf.sdf` (a generated conformer: the ligand to dock). Published per-complex Vina results: `posebusters_paper_results.csv` (md5 `a7cbe725e86e412fdfeb3c3e35c566dd`), rows `method == vina`, `dataset == astex`. No complex is removed, repaired or substituted; the denominator is 85.

## 4. Arms

All Vina arms: exhaustiveness 8, 9 modes, seeds **101, 202, 303**. Runs are ordered seed by seed (all 85 at seed 101, then 202, then 303), so a stop leaves complete seeds. **The primary analysis is seed 101;** seeds 202 and 303 are secondary and reported as completed.

- **Arm A (the tool).** `validate-docking --receptor <protein> --crystal-ligand <ligand.sdf> --dock-ligand <ligand_start_conf.sdf> --engine vina --exhaustiveness 8 --num-modes 9 --seed S --cpu 6 --no-figure --quiet -o <dir>`. Box: the tool's autobox from the crystal ligand (bounding box plus 4 A on each side). The top-scored pose's RMSD is the tool's `rmsd` field.
- **Arm B (standalone script, same box).** `mk_prepare_receptor.py --read_pdb <protein> -o rec -p`; `mk_prepare_ligand.py -i <start_conf.sdf> -o lig.pdbqt`; `vina` with a box computed by the script itself from the crystal ligand's heavy atoms by the same rule (bounding box centre, extent plus 4 A each side); `mk_export.py` to SDF; RMSD by `spyrmsd` (heavy atoms, symmetry-corrected, no superposition) against the crystal ligand.
- **Arm B25 (standalone script, the published box).** As B, but the box is a cube of side 25 A centred on the mean of the crystal ligand's heavy-atom coordinates (the rule printed in the PoseBusters paper's Table 3).
- **Arm C (published).** Read, not run: per-complex `rmsd` and `rmsd_within_threshold` of Vina on the Astex set from the results file.

Receptor and ligand preparation in A is the tool's own (it uses Meeko); B and B25 use the Meeko command-line scripts with defaults, so they are the documented practice, not a re-implementation of the tool.

## 5. Outcome definitions (fixed now)

- **Success:** the top-scored pose (model 1) has heavy-atom symmetry-corrected RMSD at most 2.0 A against the crystal ligand. The lowest-RMSD pose is reported only as informational.
- **Classes per system and arm:** succeeded (a ranked pose set and an RMSD), refused (a nonzero exit with a typed Dock2MD error or a Meeko/Vina error message that names the cause), crashed (nonzero exit without a typed cause, a timeout of 3,600 s, or a traceback). Counted separately; the success rate is reported over 85 and over the evaluable systems.
- **Independent RMSD check for A:** the tool's reported top-pose RMSD is recomputed with `spyrmsd` from its own output SDF; the largest difference is reported (EV-BENCH-290 found 0.0000 A on 90 runs).

## 6. Analyses (descriptive; no confirmatory test, no tuned threshold)

1. Success counts and Wilson 95 % intervals per arm and seed.
2. A versus B, same seed: the 2x2 paired table, the discordant systems named, and for each discordant system the cause traced (preparation, box, pose reconstruction, RMSD). Equivalence is reported as "N discordant of 85" with the list; no equivalence margin is tested.
3. A and B25 versus C: success rates and the per-system agreement with the published top-pose outcome; the published box and our box differ, so a gap is not attributed to the tool.
4. Seed consistency (systems whose success changes with the seed).
5. Box check: arm A's reported box against arm B's computed box (largest absolute difference).
6. Run times (not a performance claim).
7. Optional, after the primary results: PoseBusters checks of the top poses of A and B, in the workstation environment where PoseBusters is installed.

## 7. Rules

- No result-based stop; only an invalidating defect stops a run (then the defect is filed, the arm is re-run, and both are reported).
- A package defect found by this study is root-caused and filed (CLAUDE.md rule 0.1), not worked around in the driver.
- Deviations (drivers fixed after a smoke test, a changed timeout, a missing complex) are recorded in the results file with their commit. The smoke test uses complex `1VCJ_IBA`; its outputs are discarded and the system is re-run in the study.
- The published numbers are quoted as published; nothing in `posebusters_paper_results.csv` is edited.

## 8. What the results will and will not support

They can support "on the Astex Diverse Set, the default redocking path of `validate-docking` gave N of 85 top-pose successes at seed 101 (Wilson interval), identical to / differing from a standalone Vina and Meeko script on M systems (traced), against a published Vina rate of 58 % under a different box". They cannot support a success-rate estimate for new targets, any ranking of engines, behaviour for ligands unlike the Astex set, or performance claims.
