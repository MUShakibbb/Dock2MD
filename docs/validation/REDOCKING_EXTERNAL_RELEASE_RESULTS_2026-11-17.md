# External Redocking Release Study Results (`v0.5.0` Release Candidate, 2026-11-17)

**Evidence ID:** `EV-BENCH-307` (companion negative-controls release verification: `EV-BENCH-306`)
**Protocol:** [REDOCKING_EXTERNAL_RELEASE_PROTOCOL_2026-11-17.md](REDOCKING_EXTERNAL_RELEASE_PROTOCOL_2026-11-17.md) (locked before docking execution at commit `c69c356f9441aee3dc3928c74d3686b30e85efdf`, `2026-11-17T15:46:08Z`)
**Detailed Automated Analysis:** [REDOCKING_EXTERNAL_RELEASE_ANALYSIS_2026-11-17.md](REDOCKING_EXTERNAL_RELEASE_ANALYSIS_2026-11-17.md)
**Analysis Script:** [`validation/redocking_external/analyse_release.py`](../../validation/redocking_external/analyse_release.py)
**Measured Source Tree:** `c69c356f9441aee3dc3928c74d3686b30e85efdf` (zero `src/` diff vs `origin/main` `6d2b94f283eb90c2096c3a415abf8de9fab732ae`)
**Execution Window (Arm A, 255 runs):** `2026-11-17T15:46:53Z` (`started.txt`) to `2026-11-17T16:56:42Z` (`finished.txt`, `69.8 min` wall clock, `--cpu 6` sequential execution, `255` unique `(arm, seed, id)` entries in `runs/results.jsonl`)
**Artifact Root (untracked raw runs):** `/mnt/d/Research_works/Dock2MD/Claude/redocking_external_release_2026-11-17/`

---

## 1. Environment & Provenance

- **Host environment:** `dock2md` conda environment (`Python 3.12.13`, `RDKit 2026.03.6`, `Meeko 0.7.1`, `spyrmsd 0.9.0`, `posebusters 0.6.5`), AutoDock Vina `1.2.5` (`/usr/bin/vina`). (GROMACS is not invoked by `validate-docking`.)
- **Arm A (Dock2MD `validate-docking`):** All `255` runs (`85` Astex Diverse Set complexes × `3` seeds: `101`, `202`, `303`) executed cleanly on `c69c356f` (`src/` identical to `6d2b94f2`, post-`DD-489` / `DD-490`) into a freshly created directory (`15:46:53Z`–`16:56:42Z`). Zero runs were carried over from pre-`DD-490` runs.
- **Comparative baselines reused unmodified:**
  - **Frozen Arm B** (from `EV-BENCH-300`, `redocking_external_2026-11-12`): standalone Meeko CLI defaults (`mk_prepare_receptor.py -p`, `mk_prepare_ligand.py`, `mk_export.py`), identical dataset inputs and bounding-box rule (`bbox + 4.0 A` per side = `h - l + 8.0 A`), Vina `1.2.5` (`exhaustiveness=8`, `num_modes=9`), scored by `spyrmsd`.
  - **Frozen Arm B25** (from `EV-BENCH-300`, `redocking_external_2026-11-12`): standalone Meeko CLI defaults + Vina `1.2.5` (`exhaustiveness=8`, `num_modes=9`) using a `25.0 A` cube grid box centered at the crystal ligand heavy-atom centroid (`run_arms.py:66-67,116`), scored by `spyrmsd`.
  - **Arm C (published Vina):** published Astex `method == "vina"`, `dataset == "astex"` benchmark rows read directly from `posebusters_paper_results.csv` (Zenodo `8278563`, md5 `a7cbe725e86e412fdfeb3c3e35c566dd`; paper-defined `25 A` cube box and published settings), not executed by our driver.

---

## 2. Executive Summary

| Metric | Value | Notes |
| --- | --- | --- |
| Arm A outcomes (Seed `101`, primary) | `68` succeeded, `17` refused, `0` crashed | Identical outcome counts (`68/17/0`) across seeds `101`, `202`, `303` |
| Arm A Top-1 `RMSD <= 2.0 A` (intent-to-treat, `n=85`) | `48/85` (`0.565`, Wilson 95% CI `0.459–0.665`) | Seed `202`: `46/85` (`0.541`, `0.436–0.643`); Seed `303`: `47/85` (`0.553`, `0.447–0.654`) |
| Arm A Top-1 `RMSD <= 2.0 A` (among `68` completed) | `48/68` (`70.6%`) | Seed `202`: `46/68` (`67.6%`); Seed `303`: `47/68` (`69.1%`) |
| Arm A Top-1 `RMSD <= 1.0 A` (among `68` completed) | `33/68` | Seed `202`: `31/68`; Seed `303`: `32/68` |
| Arm A Best-of-9 `RMSD <= 2.0 A` (sampling ceiling) | `57/68` (`83.8%`) | Seed `202`: `58/68` (`85.3%`); Seed `303`: `59/68` (`86.8%`) |
| Arm A PoseBusters `0.6.5` (`config="redock"`, Seed `101`) | `68/68` (`100.0%`) PB-valid | `PB-chem 68/68` (`522/522` all reconstructed poses), `PB-intra 68/68`, `PB-inter 68/68` |
| Arm A PoseBusters-valid AND `RMSD <= 2.0 A` | `48/68` (`70.6%`), `48/85` (`0.565`, `0.459–0.665`) | `0` PoseBusters `rmsd_<=_2A` discordances |
| `complex_all_poses.pdb` structural checks (Seed `101`) | `68/68` valid | Verified protein `ATOM` chains, zero blank element columns, disjoint `REF` chain, disjoint `P01..PN` poses chain |
| Arm C (published Vina, `n=85`) | `50/85` (`0.588`, Wilson 95% CI `0.482–0.687`) | `27/85` `RMSD <= 1.0 A`; agrees with Arm A on `64/68` completed (`101`) |
| `DD-489` intermittent template-build retry | `2` live retries (`1J3J_CP6` seed `101`, `1SG0_STL` seed `202`) | `2/2` succeeded after fresh-process retry (`cmd.log` `rc=0`); `0` completion flips across seeds |
| Refusal transparency audit (`51/51` across 3 seeds) | `51/51` emit `DOCK2MD_OUTCOME: typed_error` | Every refusal names explicit root-cause residue/element in `ERROR:` |

---

## 3. Outcomes, Accuracy, Sampling Ceiling, & Fidelity

### 3.1 Multi-Seed Accuracy (`85` Astex Complexes)

| Seed | Arm | Succeeded / Refused / Crashed | Top-1 `<= 2.0 A` (ITT `n=85`) | Wilson 95% CI (ITT) | Top-1 `<= 2.0 A` (Ran) | Top-1 `<= 1.0 A` (Ran) | Best-of-9 `<= 2.0 A` (Ran) |
| --- | --- | --- | --- | --- | --- | --- | --- |
| `101` | A (Dock2MD) | `68 / 17 / 0` | `48/85` (`0.565`) | `0.459–0.665` | `48/68` (`70.6%`) | `33/68` | `57/68` (`83.8%`) |
| `202` | A (Dock2MD) | `68 / 17 / 0` | `46/85` (`0.541`) | `0.436–0.643` | `46/68` (`67.6%`) | `31/68` | `58/68` (`85.3%`) |
| `303` | A (Dock2MD) | `68 / 17 / 0` | `47/85` (`0.553`) | `0.447–0.654` | `47/68` (`69.1%`) | `32/68` | `59/68` (`86.8%`) |
| `101` | Frozen B | `32 / 46 / 7` | `21/85` (`0.247`) | `0.168–0.348` | `21/32` (`65.6%`) | `16/32` | `25/32` (`78.1%`) |
| `202` | Frozen B | `31 / 46 / 8` | `19/85` (`0.224`) | `0.148–0.323` | `19/31` (`61.3%`) | `15/31` | `24/31` (`77.4%`) |
| `303` | Frozen B | `32 / 46 / 7` | `21/85` (`0.247`) | `0.168–0.348` | `21/32` (`65.6%`) | `17/32` | `25/32` (`78.1%`) |
| `101` | Frozen B25 | `32 / 46 / 7` | `19/85` (`0.224`) | `0.148–0.323` | `19/32` (`59.4%`) | `14/32` | `24/32` (`75.0%`) |
| `202` | Frozen B25 | `32 / 46 / 7` | `20/85` (`0.235`) | `0.158–0.336` | `20/32` (`62.5%`) | `18/32` | `25/32` (`78.1%`) |
| `303` | Frozen B25 | `31 / 46 / 8` | `18/85` (`0.212`) | `0.138–0.310` | `18/31` (`58.1%`) | `13/31` | `24/31` (`77.4%`) |
| Ref | Arm C (published Vina) | `85 / — / —` | `50/85` (`0.588`) | `0.482–0.687` | `50/85` (`58.8%`) | `27/85` | `—` |

- **Near-threshold sensitivity:** Zero boundary poses fell in `[1.98, 2.02] A` across Arm A (`boundary poses: none`).
- **Sampling vs. Vina scoring gap & dataset input caveat (Seed `101`):** While Vina top-1 succeeds on `48/68` (`70.6%`), Vina samples a `<= 2.0 A` pose within the reconstructed poses on **`57/68` (`83.8%`)** (`58/68` on `202`, `59/68` on `303`). Nine complexes in Seed `101` sampled a near-native pose without ranking it top-1 (`12` in seeds `202` and `303`): `1JJE_BYS`, `1MEH_MOA`, `1N2J_PAF`, `1S3V_TQD`, `1UOU_CMU`, `1V0P_PVB`, `1XM6_5RM`, `1YWR_LI9`, and `2BR1_PFP`.
  - **Input-file contradiction caveat (`1S3V_TQD`, Protocol §1.1 & §6.1 / `#582`):** `1S3V_TQD` carries a dataset input contradiction (`1S3V_TQD_ligand_start_conf.sdf` draws pyrimidine C2 as tetrahedral `sp3`, whereas `1S3V_TQD_ligand.sdf` is planar; Seed `101` `cmd.log` also records `WARNING: MMFF hydrogen optimization did not fully converge (status 1)`). Consequently, while `1S3V_TQD` docked without crashing after `DD-490` and sampled a `0.36 A` pose at mode 4 (`top-1 = 6.42 A`), it reflects an upstream dataset geometry contradiction rather than a clean Vina-only ranking failure; the remaining `8` systems at Seed `101` are clean Vina scoring-only failures.
- **`DD-444` post-docking H-strain reconstruction filter (`1P62_GEO`):** In Seed `101`, `1P62_GEO` docked `6` poses and reconstructed `4/6` (`2` strained poses omitted by the F-C1 H-guard: pose `2` `H23 is 1.42 A from F14`, pose `3` `H23 is 1.53 A from F14`; top-1 pose `1` passed cleanly with `RMSD = 0.43 A`). Seed `202` kept `5` reconstructed poses (`2` omitted); Seed `303` kept `3` reconstructed poses (`1` omitted). Note that `Best-of-9` for `1P62_GEO` is evaluated over those `4`, `5`, or `3` reconstructed poses rather than unvalidated excluded conformers.

### 3.2 Paired Concordance, Verification Invariants, & Delta vs. `EV-BENCH-300`

- **Arm A vs. Frozen Arm B (`n=32` paired at Seed `101`):** `30/32` concordant (`both pass: 20`, `only A: 1`, `only B: 1`, `neither: 10`; discordant complexes `1N2J_PAF`, `1YGC_905`; two-sided descriptive McNemar `p = 1.0`). Seed `202`: `29/31`; Seed `303`: `29/32`. Conditioned on both completing, this small-`n` comparison measures descriptive concordance only (`Protocol §2`), not statistical equivalence.
- **Arm A vs. Frozen Arm B25:** `30/32` (`101`), `30/32` (`202`), `30/31` (`303`).
- **Arm A vs. Arm C (`n=68` completed by A):** Agree on `64/68` (`101`, `A=48`, `C=44`), `62/68` (`202`), `63/68` (`303`). On the `17` complexes refused by Dock2MD's explicit-receptor preparation, Arm C succeeds on `6/17`.
- **Independent `spyrmsd` recomputation:** Across all `204/204` completed Arm A runs (`68 × 3` seeds), independent symmetry-corrected `spyrmsd` matched reported `RMSD` identically (`max |diff| = 0.0000 A`, `0` errors).
- **Autobox verification:** Comparing Arm A's recorded autobox against frozen Arm B's box at Seed `101` gave `max |diff| = 0.0005 A` (`1GKC_NFH`).
- **Direct release-fix delta vs. frozen `EV-BENCH-300` Arm A:**
  - Seed `101`: `2` complexes changed from `refused` to `succeeded` (`1S3V_TQD`: `top=6.4246 A`, `best=0.3620 A` with the `#582` input-contradiction caveat; `1XOQ_ROF`: `top=0.7509 A`, `best=0.7472 A`).
  - Seed `202`: same `2` recoveries (`1S3V_TQD`: `6.4075 / 0.3636 A`; `1XOQ_ROF`: `0.8030 / 0.8030 A`).
  - Seed `303`: `4` deltas including `+ 1SG0_STL` (`0.3084 / 0.2713 A`) and `+ 1T9B_1CS` (`1.5830 / 1.5830 A`); both `1SG0_STL` and `1T9B_1CS` ran clean on attempt 1 at Seed `303` (the intermittent `EV-BENCH-300` Seed-303 dropouts simply did not recur in those runs), while `1S3V_TQD` and `1XOQ_ROF` reflect `DD-490` crystal-reference H-guard relaxation.

---

## 4. Chemical & Structural Validity (PoseBusters `0.6.5` & Complex PDB)

- **PoseBusters `0.6.5` (`config="redock"`, Seed `101`, `n=68` completed Arm A complexes):**
  - `PB-chem` (sanitization, valence, connectivity, stereo/bond consistency): **`68/68`** top-1 poses (`522/522` across every reconstructed pose in `docking_results.sdf`).
  - `PB-intra` (internal bond lengths, angles, planarity, internal clashes): **`68/68`**.
  - `PB-inter` (protein-ligand & volume overlap): **`68/68`**.
  - **`PB-valid` (all 25 redock checks):** **`68/68` (`100.0%`)**.
  - **`PB-valid AND RMSD <= 2.0 A`:** **`48/68` (`70.6%`)**, **`48/85` (`0.565`, Wilson 95% CI `0.459–0.665`)**, with **`0`** PoseBusters `rmsd_<=_2A` discordances.
  - **Paired Arm B PoseBusters (`n=32`):** Frozen Arm B achieves `32/32` `PB-valid` and `21/32` `PB-valid AND RMSD <= 2.0 A`; on that paired `n=32` subset, both Arm A (`32/32`) and Arm B (`32/32`) are 100% PB-valid (Frozen Arm B writes ligand-only `out.sdf` without `complex_all_poses.pdb`).
- **Complex Output Integrity (`complex_all_poses.pdb`, Seed `101`):** **`68/68` (`100.0%`)** passed `audit_complex_pdb` (`ATOM` protein chains, zero blank element columns, `REF` residue on a disjoint chain, and all `P01..PN` reconstructed pose residues on a separate disjoint chain; `MODEL`/`ENDMDL` tags not checked by `audit_complex_pdb`).

---

## 5. Receptor-Composition Stratification & Refusal Audit

### 5.1 Pre-Specified Receptor Strata (Seed `101`)

| Stratum | Ran / Total | Arm A `<= 2.0 A` (Ran) | Arm A PB-valid (Ran) | Arm C `<= 2.0 A` (on A Ran / All N) |
| --- | --- | --- | --- | --- |
| Standard AA only (no HETATM) | `18 / 18` | `12 / 18` | `18 / 18` | `9/18 (9/18)` |
| Divalent metals (`ZN/MG/CA/MN/FE/CU/CO/NI`) | `21 / 30` | `15 / 21` | `21 / 21` | `14/21 (17/30)` |
| — `< 5.0 A` catalytic metal subset | `10 / 15` | `7 / 10` | `10 / 10` | `6/10 (7/15)` |
| Spectator alkali ions (`NA/K/LI/RB/CS`) | `4 / 6` | `3 / 4` | `4 / 4` | `3/4 (5/6)` |
| Unsupported metals (`Hg/V`) | `0 / 2` | `0 / 0` | `0 / 0` | `0/0 (2/2)` |
| `< 5.0 A` organic cofactor / modified-res / buffer | `17 / 22` | `13 / 17` | `17 / 17` | `13/17 (13/22)` |

*(Complete stratum tables including all 85-system and post-hoc refusal buckets appear in [REDOCKING_EXTERNAL_RELEASE_ANALYSIS_2026-11-17.md](REDOCKING_EXTERNAL_RELEASE_ANALYSIS_2026-11-17.md).)*

### 5.2 Refusal Breakdown (`17` Complex Failures × `3` Seeds = `51` Refusal Events)

- **Cause & audit verdict:** All `17` refused complexes failed explicit-receptor preparation inside Meeko (missing residue templates such as `HEM`, `NAG`, `PLP`, `MAN`, `BMA`, `FPP`; `BME`/`CME` template-build failure; or unsupported metal elements `Hg`/`V` lacking covalent radii). Across all `3` seeds (`51/51` refusal events), **`51/51`** exited with structured `DOCK2MD_OUTCOME: typed_error`, **`0` uncited refusals**, and **`0` silent failures or crashes**.
- **By cited pocket-proximity class (`17` unique refused complexes):**
  - **`4` complexes cited `< 5.0 A` unparameterized pocket hetero species** (`1MMV_3AR`, `1MZC_BNE`, `1P2Y_NCT`, `1R9O_FLP`): descriptive post-hoc `n=4` subset; Arm C passes `0/4` under the published Vina protocol.
  - **`13` complexes cited `>= 5.0 A` distal species** (including `1HVY_D16`, which cited distal `BME` at `17.862 A` and `CME` at `19.437 A` while its catalytic `UMP` at `3.139 A` is parameterizable): Arm C passes `6/13`. This quantifies a concrete post-`v0.5.0` receptor-preparation target (distal `>= 5.0 A` non-pocket hetero stripping outside the binding site).

---

## 6. `DD-489` Stability & Runtime Audit

- **Intermittent template-build retries (`DD-489`):** Across `255` live Dock2MD runs, **`2`** hit Meeko's intermittent receptor-template hydrogen-placement failure (`1J3J_CP6` Seed `101`: `Updated 24 H positions but deleted 26`, retried and succeeded `rc=0`, `RMSD = 0.31 A`, `8` poses, score `-8.8860`; `1SG0_STL` Seed `202`: `Updated 28 H positions but deleted 31`, retried and succeeded `rc=0`, `RMSD = 0.31 A`, `9` poses, score `-10.6610`). Both automatic retries succeeded (`2/2`), and **`0`** completion/refusal flips occurred across seeds (`68/17/0` on `101`, `202`, `303`).
- **Top-1 stochastic variance across seeds:** **`5/68`** completed complexes flipped top-1 `<= 2.0 A` pass/fail across seeds `101/202/303` (`1N2J_PAF`, `1N2V_BDI`, `1TOW_CRZ`, `1V4S_MRK`, `1YGC_905`), matching ordinary stochastic Vina ranking variance.
- **Arm A wall-clock runtime per seed (`85` complexes at `--cpu 6`, descriptive only):**
  - Seed `101`: `24.1 min` (median `14.1 s`, range `3.0–61.7 s`)
  - Seed `202`: `23.0 min` (median `13.9 s`, range `2.1–53.3 s`)
  - Seed `303`: `22.7 min` (median `13.4 s`, range `2.3–52.3 s`)

---

## 7. What This Study Supports & Does Not Support

- **Supports:**
  1. On `MUShakibbb/Dock2MD` `v0.5.0` release candidate source (`6d2b94f2`), `validate-docking` runs with `0` crashes (`255/255` deterministic `succeeded`/`refused`), achieves **`48/68` (`70.6%`)** top-1 `RMSD <= 2.0 A` (`48/85`, `0.565` ITT, Wilson 95% CI `0.459–0.665`; `57/68` `83.8%` best-of-9), and produces **`68/68` (`100.0%`)** PoseBusters `0.6.5` (`config="redock"`) valid top-1 poses (`522/522` reconstructed poses passing chemical identity) alongside `68/68` structurally verified `complex_all_poses.pdb` deliverables (`ATOM` protein chains, non-blank element column, disjoint `REF` and `P01..PN` chains).
  2. On the paired Seed `101` subset where both Dock2MD (`Arm A`) and the default-Meeko standalone Vina script (`Frozen Arm B`) completed (`n=32`), top-1 outcomes are `30/32` concordant (McNemar `p = 1.0`, descriptive), with `max |diff| = 0.0005 A` autobox agreement at Seed `101`; across all `204/204` completed Arm A runs (`68 × 3` seeds), independent `spyrmsd` matched reported RMSD to `0.0000 A`.
  3. `DD-489` automatically recovered both observed live template-build failures (`2/2`) with `0` cross-seed completion flips, `DD-444` excluded strained conformers (`1P62_GEO`), and structured refusals surfaced root-cause residues/elements in `51/51` `typed_error` events.
  4. Companion `EV-BENCH-306` confirms `11/11` negative controls (`NEG-001..NEG-011`) pass in both Python probe and CLI harnesses across both `dock2md` (`RDKit 2026.03.6`) and `dock2md-ci` (`RDKit 2025.09.5`) with `GROMACS 2026.3`.
- **Does not support:**
  1. It does not establish formal statistical equivalence to vanilla Vina (conditioned `n=32` comparison is descriptive), nor does it test non-Astex targets, cross-docking, covalent docking, or `v0.5.0` MD free-energy accuracy.
  2. It does not justify leaving the `13` distal (`>= 5.0 A`) Meeko receptor-template refusals unresolved long-term: where explicit docking without parameterizable distal residues is desired, selective distal-hetero stripping beyond `>= 5.0 A` remains an open post-`v0.5.0` improvement target (`6/13` pass in Arm C).
