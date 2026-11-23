# Release-Tree (`v0.5.0` RC `6d2b94f2`) Anchor Re-Runs & Worked-Example Transcript: Results (2026-11-18)

**Evidence ID:** `EV-BENCH-310`
**Protocol:** [RELEASE_ANCHOR_RERUN_PROTOCOL_2026-11-18.md](RELEASE_ANCHOR_RERUN_PROTOCOL_2026-11-18.md) (locked at commit `6cb2aa636ee06f19eec8c2c6d18453c548e43cad`)
**Measured Source Tree:** `6cb2aa636ee06f19eec8c2c6d18453c548e43cad` (`src/` identical to `origin/main` `fb87691f415bcbb6f08c0b6706cc4ca17de4d81e` / `6d2b94f283eb90c2096c3a415abf8de9fab732ae`)
**Scripts:** [`validation/release_anchor_2026_11_18/run_r1_workstation.sh`](../../validation/release_anchor_2026_11_18/run_r1_workstation.sh), [`run_r1_ci.sh`](../../validation/release_anchor_2026_11_18/run_r1_ci.sh), [`run_draft_h_transcript.py`](../../validation/release_anchor_2026_11_18/run_draft_h_transcript.py), [`compare_r1.py`](../../validation/release_anchor_2026_11_18/compare_r1.py)
**Artifact Root (untracked raw runs):** `/mnt/d/Research_works/Dock2MD/Claude/release_050_validations_2026-11-18/r1_anchor/`

---

## 1. Environment & Sequential Execution Window

- **Workstation (`dock2md` env):** `Python 3.12.13`, `RDKit 2026.03.6`, `Open Babel 3.1.0`, `PoseBusters 0.6.5`, `ACPYPE 2023.10.27`, `AmberTools 24.8`, `GROMACS 2026.3`, `PLIP 3.0.0`, `MDAnalysis 2.10.0`. Sequential execution window: `20:30:39 UTC` to `21:14:46 UTC` (`44m07s`; paired `.sdf` `t4_gated` already completed identically in Study N1 on the same tree).
- **Shipped Lock Environment (`dock2md-ci` env):** `Python 3.12.14`, `RDKit 2025.09.5`, `Open Babel 3.1.0`. Executed `t4_gated` (`138`), `T2 Pop C` (`472`), and `T2 Pop B` (`600`×2). Sequential execution window: `21:14:46 UTC` to `21:23:13 UTC` (`8m27s`).
- *(Negative controls `T1` on `6d2b94f2` across both environments were executed in `EV-BENCH-306` and reproduced `11/11` Python + `11/11` CLI `refused-intended` with `0` crashes.)*

---

## 2. Cohort & Tool Parity Against Prior Anchor Runs (`EV-BENCH-293` / `295` / `279`)

| Component | Cohort Size | Workstation (`RDKit 2026.03.6`) Outcome | `dock2md-ci` (`RDKit 2025.09.5`) Outcome | Diffs (`ws` vs `ci` / vs `2026-11-11` / vs frozen) |
| --- | --- | --- | --- | --- |
| **T4 Gated Builds** | `138` | `117 completed`, `21 refused_typed`, `0 crashed` | `117 completed`, `21 refused_typed`, `0 crashed` | `0` (`ws` vs `ci`) / `0` vs `2026-11-11` |
| **T4 3-Route Audit** | `610` (`138` reg + `472` Pop C) | Exact summary parity vs `2026-11-08` & `2026-11-11` | n/a (PoseBusters outside `dock2md-ci`) | `0` per-subject verdict diffs vs `2026-11-11` (`18/18` genuine deposit flags in `R1`, `17/18` `R2` [`1` `undetermined` = `8YP5_1FM`], `17/18` `R3` [`1` `undetermined` = `8YP5_1FM`]) |
| **T2 Population C** | `472` | `453 success`, `19 refused`, `0 crashed` | `453 success`, `19 refused`, `0 crashed` | `0` (`ws` vs `ci`, `status` & `reason`) / `0` vs `2026-11-11` / `2` vs pre-`DD-375` `EV-BENCH-279` (`10YS_A1DCD`: `success->refused`; `9ZUZ_A1C32`: `crashed->success`) |
| **T2 Population B `P-xtal/F0`** | `600` | `581 OK`, `2 ChiralInversionError`, `1 StereochemicalAmbiguityError`, `16 other_error`, `0 crashed` | `581 OK`, `2 ChiralInversionError`, `1 StereochemicalAmbiguityError`, `16 other_error`, `0 crashed` | `0` (`ws` vs `ci`) / `0` vs `2026-11-11` |
| **T2 Population B `P-tmpl/F0`** | `600` | `541 CFS`, `56 CRASH` (raw driver status label; not decomposed in this rerun JSON), `3 SCE` | `541 CFS`, `56 CRASH`, `3 SCE` | `0` (`ws` vs `ci`) / `0` vs `2026-11-11` |
| **T8 MD Scope Probe Arm 1** | `11` | `1` `ran, nothing absent` (`1LYZ`), `10` `typed refusal` | n/a | `0` classification diffs vs `2026-11-08` & `2026-11-09`; `0` outcome-line diffs vs `2026-11-09` (`3` expected `DD-471`/`DD-474` `PreparationError -> UnsupportedResidueError` class refinements vs `2026-11-08` on `1FD2`, `1MWR`, `1TUP`) |
| **T8 MD Scope Probe Arm 2** | `5` | `2` `ran after recorded alteration` (`1RX2`, `2BAT`), `3` `typed refusal` (`2J5F`, `2RH1`, `3HS4`) | n/a | `0` classification or outcome-line diffs vs `2026-11-09` (`compare_r1.py` compares classifications across `11-08`/`11-09`/new and outcome lines between `11-09` and new; `11-08` outcome lines also match on Arm 2) |

---

## 3. Worked Example (`T3`), Verbatim `DRAFT_H` CLI Transcript, & `T9` Count

- **T3 (`examples/protein-ligand-basic/amber/project.yaml --threads 8`):** Exited `0` in `20m33s` (`em = 44.6 s`, `nvt = 258.4 s`, `npt = 261.5 s`, `production = 654.9 s`; stage sum `1,219.4 s` / `20.3 min`; `GROMACS 2026.3`, `ACPYPE 2023.10.27`, `AmberTools 24.8`, `55,010` atoms, `17,456` water molecules, `6` `CL-`).
  - `run_manifest.json` (`dock2md_version: "0.5.0"`, commit `6cb2aa63`) recorded exact matching SHA-256 digests under `md_stage.input_provenance.user_inputs` for all three input files (`receptor`: `15852d18...`, `complex`: `998b8797...`, `reference_ligand`: `8aa1866e...`).
  - Running inside the activated `dock2md` conda env wrote `ACPYPE -- 24.8` in `CITATION.txt` and `acpype_gaff2 (tool version 24.8)` in `PROVENANCE.md`: `acpype` itself is `2023.10.27`, whereas `24.8` is AmberTools's version captured by `acpype_backend.py:212` (`_probe_ambertools_version`) and rendered under the `ACPYPE` display name in `publication_provenance.py:385,961-965` (filed post-`v0.5.0` as GitHub issue `#602`).
  - All `11` expected output/analysis artifacts (`md.ledger.csv` [`9` lines], `PROVENANCE.md`, `CITATION.txt`, `analysis/report.md`, `rmsd.csv`, `rmsf.csv`, `radius_of_gyration.csv`, `sasa.csv`, `interaction_occupancy.csv`, `frame_interactions.csv`, `retention.csv`) and all `5` analysis PNG figures (`rmsd.png`, `rmsf.png`, `radius_of_gyration.png`, `sasa.png`, `interactions.png`) were generated cleanly and non-empty. Summary metrics: backbone RMSD mean `0.064 nm` (2nd-half std `0.005 nm`), `MOL` Rg mean `0.224 nm`, mean contact retention `0.713` (`A:GLN102` `hydrogen_bond` `100.0%` across `26` frames).
- **`DRAFT_H` Steps 1–5 CLI Transcript (`13` executed steps in `run_draft_h_transcript.py` on `6d2b94f2`):**
  - `dock2md --version` -> `dock2md 0.5.0` (`rc=0`, `0.429 s`).
  - `dock2md doctor --profile md-gromacs` -> `rc=0` with `gmx` on `PATH` (`All checks passed for profile 'md-gromacs'`); `rc=1` without `gmx` (`[MISSING] binary: gmx`).
  - `dock2md detect-ligand ex/docked_complex.pdb` -> `A:JZ4:167   (10 heavy atoms)` (`rc=0`, `0.458 s`).
  - `dock2md reconstruct-ligand` (`0.47 s`) & `prepare-complex` (`0.508 s`) -> `rc=0`, `22` ligand atoms (`10` heavy, `+0`), `22` `HETATM` lines in `prepared_complex.pdb`, citing `RDKit 2026.3.6`.
  - Refusals (`rc=1`, `0` output files written):
    - `wrong_reference_phenol.sdf` -> `CoordinateTransferError`, names `complex ligand 'JZ4'` (`#485` fix verified, `0.45 s`);
    - `wrong_reference_aniline.sdf` -> `CoordinateTransferError`, names `complex ligand 'JZ4'` (`0.456 s`);
    - `empty.pdb` -> `LigandDetectionError`, names `'(none selected)'` (`0.464 s`);
    - `nonexistent.sdf` -> structured `LigandDetectionError` (`DOCK2MD_OUTCOME: typed_error LigandDetectionError`, `ligand_chemistry_restoration.py:586`, `0.483 s`), zero Python traceback (`#480`/`#485` fix verified; note Protocol §3 anticipated `FileMissingError` at `exceptions.py:166`, whereas `#480` intentionally raises `LigandDetectionError`);
    - `python -m negative.runner --case NEG-001` -> `PASS   NEG-001  pass` (`1 of 1 refused correctly`, `rc=0`, `0.424 s`);
    - `dock2md validate-config ex/amber/project.yaml` -> `OK` (`rc=0`, `0.593 s`);
    - `dock2md md run amber/project.yaml --threads 8` without `gmx` -> structured `PreparationError` (`'gmx' was not found on PATH`, `rc=1`, `4.208 s`).
- **`T9` Baseline Effort Count (`t9_effort_count.py` on `6d2b94f2`):** Unchanged (`97` total lines, `38` glue lines, `8` `gmx` invocations, `1` `obabel` complex mode, `1` `acpype`, `25` text utilities; through step 9: `36` glue lines, `6` `gmx`, `8` scientific invocations).

---

## 4. What This Supports & Limits

- **Supports:** Re-establishes current-tree (`v0.5.0` RC `6d2b94f2` / `6cb2aa63`) parity across the core anchor checks: `t4_gated` (`138`), `T2` Pop C (`472`), and `T2` Pop B (`600`×2) in both `RDKit 2026.03.6` and `RDKit 2025.09.5` (alongside `EV-BENCH-306` negative controls), plus workstation-only `T4` 3-route (`610`), `T8` (`11 + 5`), `T3` worked example, verbatim `0.5.0` `DRAFT_H` CLI transcript (`13` steps, `B1-13`), and `T9` counts (`EV-BENCH-307` on the same RC tree). Surfaces GitHub issue `#602` (`CITATION.txt` attaching AmberTools's `24.8` under the `ACPYPE` label).
- **Limits:** `T4` 3-route PoseBusters audit (`610`), `T8`, `T3`, `DRAFT_H`, and `T9` ran only in the workstation `dock2md` (`RDKit 2026.03.6`) environment (`dock2md-ci` ran `t4_gated`, `T2 Pop C`, and `T2 Pop B` only and omits `PoseBusters` and MD analysis extras); re-runs reuse frozen manifests/archives (`L1–L4`), Pop B's `0/592` coordinate-stereo check remains tied to `e28a50b`, and Validation G, UOX, and 5 ns MD were not repeated (`L5`).
