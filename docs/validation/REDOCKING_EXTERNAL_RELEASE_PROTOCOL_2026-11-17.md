# Redocking on an external set (Astex Diverse): release-candidate protocol, 2026-11-17

Pre-specified protocol for validating `dock2md validate-docking` on the **v0.5.0 release-candidate `src/` (`origin/main` `6d2b94f283eb90c2096c3a415abf8de9fab732ae`)** against an **external, third-party benchmark**: the Astex Diverse Set (85 complexes) as distributed with the PoseBusters paper (`Zenodo 8278563`).

This document extends `docs/validation/REDOCKING_EXTERNAL_PROTOCOL_2026-11-12.md` (`EV-BENCH-300`) onto the updated release tree and is **committed together with `validation/redocking_external/analyse_release.py` before any Arm A docking output of this study exists** or `/mnt/d/Research_works/Dock2MD/Claude/redocking_external_release_2026-11-17/` is created. That commit SHA is the pre-specification record.

---

## 1. Motivation and What Changed in `src/` Since `EV-BENCH-300`

Between `EV-BENCH-300` (`5ccb3574`, 2026-11-12) and the release candidate (`6d2b94f2`, 2026-11-17), four documented changes affect `validate-docking` behaviour on this corpus:

1. **DD-490 (issue #582):** `validate-docking` now builds its heavy-atom crystal reference without rebuilding or checking hydrogens (`CoordinateTransfer(..., rebuild_hydrogens=False)`). In `EV-BENCH-300`, `1XOQ_ROF` and `1S3V_TQD` were refused pre-docking by the hydrogen guard on crystal-ligand hydrogens; `1S3V_TQD` also carries an input chemistry contradiction in the dataset file (`ligand_start_conf.sdf` draws pyrimidine C2 as tetrahedral `sp3` while `ligand.sdf` is planar). Both systems should now execute docking cleanly, leaving pose accuracy governed by AutoDock Vina + input geometry rather than a crystal-reference hydrogen guard.
2. **DD-489 (issue #569):** `docking_runner._run_meeko_receptor_command` retries Meeko's intermittent hydrogen-placement traceback (`"H positions but deleted"` or `"Range Error"`) up to `MEEKO_RECEPTOR_MAX_ATTEMPTS = 3` attempts in fresh subprocesses and never retries any other error. In `EV-BENCH-300`, `1SG0_STL` and `1T9B_1CS` (both `FAD` receptors) ran at seeds 101 and 202 but dropped out at seed 303 (`66 -> 64` completed). Across all three seeds on `6d2b94f2`, completion should stabilize and any multi-attempt recoveries will be visible in `cmd.log`.
3. **Issues #568, #586, #592:** `_explain_meeko_receptor_failure` reports the terminal root cause first (missing residue templates by residue ID/name, missing covalent radius by element, or `rcsb.org` network/lookup failure) instead of burying it behind Meeko polymer warnings.
4. **DD-491 (issue #591):** `receptor_template_record` tracks residues for which Meeko downloads CCD definitions from `files.rcsb.org` at runtime (`run`/`dock` manifests; `validate-docking` emits `validation_report.json`).

In addition, `EV-BENCH-300` executed only raw top-1 RMSD fidelity and skipped two analyses that test what Dock2MD actually claims as its contribution: (i) **PoseBusters `0.6.5` (`config="redock"`) chemical, stereochemical, and steric validity of the reconstructed output poses plus structural verification of `complex_all_poses.pdb`** (Protocol `2026-11-12` §6.7, previously marked *"Not done"*), and (ii) **objective stratification of the 85 input receptors by static composition and binding-pocket distance (`< 5.0 Å`)**, separating sampling (`best_rmsd <= 2.0 Å`) from Vina scoring (`top_scored_rmsd <= 2.0 Å`) alongside the full `N = 85` denominator.

---

## 2. Questions & Pre-Specified Verification Criteria (plus Explicit Non-Goals)

1. **Release outcome & coverage on `6d2b94f2`:** Across all `85` Astex Diverse complexes × `3` seeds (`255` runs), how many succeed, refuse with `DOCK2MD_OUTCOME: typed_error`, or crash? Verification criteria fixed before running:
   - `0` crashes (`DOCK2MD_OUTCOME: unexpected_error` or unhandled traceback) across all `255` runs;
   - **DD-490 expectation:** `1XOQ_ROF` and `1S3V_TQD` no longer refuse at the pre-docking H guard and execute docking at all 3 seeds (`68` completed per seed expected vs `66/66/64` in `EV-BENCH-300`);
   - **DD-489 expectation:** intermittent `FAD` receptor dropouts (`1SG0_STL`, `1T9B_1CS`) at Seed 303 do not recur (`cls_flips == 0` across seeds `101, 202, 303`).
2. **Wrapper fidelity & published context:** With the updated tree, does Arm A match frozen Arm B (`2026-11-12` same-box standalone Meeko+Vina script) on shared systems (`paired 2×2` + descriptive McNemar conditioned on both completing), agree with independent `spyrmsd` recomputation (`max |diff|`) and autobox coordinates, and compare transparently with published Vina (`Arm C`)?
3. **Chemical & complex-assembly integrity (`2026-11-12` §6.7):** Do Arm A's reconstructed poses (`docking_results.sdf`) pass PoseBusters `0.6.5` (`config="redock"`) chemical identity (`100%` of reconstructed poses), intramolecular geometry, and intermolecular protein/cofactor clash checks — and does every completed Arm A run emit a valid, element-normalized, chain-separated multi-pose complex (`complex_all_poses.pdb`)?
4. **Sampling vs. ranking separation:** Using the metrics already emitted in `validation_report.json`, how often does Vina sample a near-native pose (`best_rmsd <= 2.0 Å` over reconstructed poses; `failed_poses` from `DD-444` itemized if any) vs rank it first (`top_scored_rmsd <= 2.0 Å`), and which systems are scoring-only failures?
5. **Objective receptor-composition & active-site proximity (`< 5.0 Å`) stratification:** Retaining the full `85`-system denominator as primary, how does Dock2MD perform across static input-PDB structural classes (standard amino acids only; metalloproteins with active-site divalent ions `< 5.0 Å`; spectator alkali `Na/K/Li/Rb/Cs` receptors; unsupported elements `Hg/V`; active-site `< 5.0 Å` organic cofactors/buffers excluding inorganic halides/heavy metals), and how do refused explicit receptors split into `< 5.0 Å` cited offending cofactors, `>= 5.0 Å` cited residues/elements, and uncited/unparsed causes?
6. **Refusal-message & retry verification:** Do `100%` of Arm A refusals emit `DOCK2MD_OUTCOME: typed_error` and surface the offending residue/element root cause in `ERROR:` (`#568/#586/#592`), and how often did `DD-489` trigger multi-attempt retries?

**Explicit non-goals (not claimed):** No claim that Dock2MD improves Vina's scoring function or outperforms published Vina; no omission of refused systems from the `85`-system denominator; no claim that Arm A coverage beats a flag-tuned (`--delete_residues`, `-a`) practitioner script (frozen Arm B used bare Meeko defaults and failed on 53/85 systems, as `EV-BENCH-300` already states); no claim about docking engines other than Vina 1.2.5 or about the PoseBusters Benchmark set (428 systems).

---

## 3. Source Tree, Environment, and Network Precondition

- **Repository state:** Dedicated worktree branched from `origin/main` `6d2b94f283eb90c2096c3a415abf8de9fab732ae` with **zero changes to `src/`** (`git diff 6d2b94f2 -- src` is empty). `run_arms.py` verifies `dock2md.__file__` resolves inside the worktree's `src/`.
- **Environment:** `PYTHONNOUSERSITE=1`, `PYTHONPATH=<worktree>/src`, Python `/home/mushakibbb/miniconda3/envs/dock2md/bin/python`, `PATH` starting with `/usr/bin` (so `/usr/bin/vina` AutoDock Vina 1.2.5 is used ahead of the conda env's broken `vina` symlink). Libraries: RDKit `2026.03.6`, Meeko `0.7.1`, `spyrmsd 0.9.0`, `posebusters 0.6.5`, Open Babel `3.1.0`.
- **Threads & output location:** `--cpu 6` per Vina invocation; sequential execution across 85 systems × 3 seeds. Heavy outputs stored outside git in `/mnt/d/Research_works/Dock2MD/Claude/redocking_external_release_2026-11-17/runs`.
- **Network access:** Meeko `0.7.1` downloads `.cif` chemical component definitions from `files.rcsb.org` at runtime for receptors whose heteroatoms are absent from Meeko's static template table (`DD-491`). Arm A runs with outbound network access enabled so CCD lookup behaves identically to a standard workstation environment; any unexpected network errors are explicitly logged and classified.

---

## 4. Data & Benchmark Arms

- **Input dataset (unmodified):** `/mnt/d/Research_works/Dock2MD/Claude/redocking_external_2026-11-12/` containing Zenodo record 8278563 `astex_diverse_set` (`85` complexes, zip md5 `f004ac7c4e68317b5348497d2bb6bee6`) and `posebusters_paper_results.csv` (`method == "vina"`, `dataset == "astex"`, md5 `a7cbe725e86e412fdfeb3c3e35c566dd`). All `85` IDs of `astex_diverse_set_ids.txt` are preserved untouched; denominator = `85`.
- **Arm A (re-executed cleanly on `6d2b94f2`, all 3 seeds):** `validation/redocking_external/run_arms.py --arm A --seeds 101,202,303 ... --cpu 6`, invoking `python -m dock2md validate-docking --receptor <ID>_protein.pdb --crystal-ligand <ID>_ligand.sdf --dock-ligand <ID>_ligand_start_conf.sdf --engine vina --exhaustiveness 8 --num-modes 9 --seed <S> --cpu 6 --no-figure --quiet`.
  - **Primary seed:** `101`; **Secondary seeds:** `202`, `303`.
- **Arms B, B25, and C (frozen baselines reused unchanged from `EV-BENCH-300`):**
  - **Arm B & Arm B25:** Read from frozen `/mnt/d/Research_works/Dock2MD/Claude/redocking_external_2026-11-12/runs/{B,B25}`. Neither Arm B nor Arm B25 imports or executes any `dock2md` code; they run bare `mk_prepare_receptor.py`, `mk_prepare_ligand.py`, `/usr/bin/vina`, `mk_export.py`, and `spyrmsd` on the identical dataset and workstation binaries. Reusing them avoids 4.25 h of identical external computation without mutating any frozen artifact.
  - **Arm C (published Vina):** Read directly from `posebusters_paper_results.csv` (same `50/85` published benchmark).

---

## 5. Fixed Outcome Definitions & Thresholds

All thresholds follow `EV-BENCH-300` identically (`THRESH = 2.0`, inclusive `<= 2.0 Å`, `THRESH_STRICT = 1.0`, inclusive `<= 1.0 Å`; `validate-docking`'s internal status label uses strict `< 2.0 Å` / `< 1.0 Å`, whereas the benchmark protocol and `analyse_release.py` use inclusive `<= 2.0 Å` matching PoseBusters and audit any boundary pose in `1.98-2.02 Å` to 4 decimals):

- **Completeness precondition:** Official full-corpus execution requires all `85` Astex IDs present at all three seeds `{101, 202, 303}` for Arm A (`255` runs) and frozen Arms B/B25 (`510` runs), with `primary_seed = 101`; `analyse_release.py` aborts if any record or seed is missing (unless explicitly invoked with `--only` for smoke verification).

- **Execution outcome classes per `(arm, seed, system)` (`GEMINI.md` Rule 8):**
  - `succeeded`: exit code `0` and `out/validation_report.json` present (Arm A) or `cls == "succeeded"` (frozen Arms B/B25).
  - `refused` (Arm A): nonzero exit with `"DOCK2MD_OUTCOME: typed_error"` in `cmd.log` (reclassified identically to `analyse.py` so `run_arms.py`'s traceback regex heuristic never masks typed Dock2MD errors).
  - `crashed`: any nonzero exit without `DOCK2MD_OUTCOME: typed_error`, `DOCK2MD_OUTCOME: unexpected_error`, timeout (`3,600 s`), or unhandled exception/driver failure.
- **Pose accuracy definitions:**
  - **Primary ranking accuracy:** `top_scored_rmsd <= 2.0 Å` (model/pose selected by best Vina affinity in `validation_report.json`). Evaluated over `85` (with Wilson 95% CI) and over evaluable (`N_succeeded`).
  - **Strict ranking accuracy:** `top_scored_rmsd <= 1.0 Å`.
  - **Sampling accuracy (PoseBusters/docking ceiling):** `best_rmsd <= 2.0 Å` across all returned modes. Systems where `best_rmsd <= 2.0 Å` and `top_scored_rmsd > 2.0 Å` are classified as **sampling succeeded / Vina scoring failure**.
- **PoseBusters `0.6.5` (`config="redock"`) validity definitions:**
  - Evaluated with `posebusters.PoseBusters(config="redock")` on `pred_sdf`, `true_sdf = <ID>_ligand.sdf`, `cond_pdb = <ID>_protein.pdb`.
  - **Pose selection in `docking_results.sdf`:** Select the top-scored pose row matching molecule name `f"pose_{top_scored_pose}"` (never bare integer indexing in case an intermediate mode was excluded by `DD-444`), and also evaluate chemical identity across **all** reconstructed poses present in `docking_results.sdf`. For Arm B `out.sdf`, select pose 1 (`iloc[0]`, corresponding to top-scored Vina mode 1 as exported by `mk_export.py`, verified against `result.json` minimum affinity).
  - **`PB-chem` (9 checks):** `mol_pred_loaded`, `sanitization`, `inchi_convertible`, `all_atoms_connected`, `no_radicals`, `molecular_formula`, `molecular_bonds`, `double_bond_stereochemistry`, `tetrahedral_chirality`.
  - **`PB-intra` (7 checks):** `bond_lengths`, `bond_angles`, `internal_steric_clash`, `aromatic_ring_flatness`, `non-aromatic_ring_non-flatness`, `double_bond_flatness`, `internal_energy`.
  - **`PB-inter` (9 checks):** `protein-ligand_maximum_distance`, `minimum_distance_to_protein`, `minimum_distance_to_organic_cofactors`, `minimum_distance_to_inorganic_cofactors`, `minimum_distance_to_waters`, `volume_overlap_with_protein`, `volume_overlap_with_organic_cofactors`, `volume_overlap_with_inorganic_cofactors`, `volume_overlap_with_waters`.
  - **`PB-valid`:** All `25` checks (`PB-chem + PB-intra + PB-inter`) strictly `True` (and zero `NaN`/missing booleans; any non-True or `NaN` column is itemized by check name).
  - **Composite pose-quality metric:** `PB-valid AND rmsd <= 2.0 Å` (computed directly using Arm A / Arm B symmetry-corrected top-scored RMSD and also cross-checked against PoseBusters' own `'rmsd_≤_2å'` column).
- **Complex-assembly deliverable (`complex_all_poses.pdb`) checks (Arm A, Seed 101):**
  - File exists and is non-empty;
  - At least one `ATOM` protein line, and zero `ATOM`/`HETATM` lines with blank element column (`columns 77-78` empty);
  - `REF` crystal-reference `HETATM` residue present on a single dedicated chain ID disjoint from protein chain IDs;
  - Every pose recorded in `validation_report.json["poses"]` present as `P{pose:02d}` `HETATM` residue on a second dedicated chain ID disjoint from both protein chain IDs and the `REF` chain ID (matched against `{P{pose:02d}}` for reconstructed poses, never arbitrary `P`-prefixed heteroatoms).
  - Scope note recorded explicitly: `BuildEngine` parses complexes with `include_hetatm=False` by default, so crystallographic `HETATM` ions/cofactors remain in the docking receptor (`rec.pdbqt`) while `complex_all_poses.pdb` writes polymer chains + `REF` + `P01..P{N}` as its visualization/pose overlay artifact.
- **Static input-PDB structural strata (fixed strictly from `<ID>_protein.pdb` + `<ID>_ligand.sdf`, `contact_threshold = 5.0 Å` heavy-atom minimum distance):**
  - Pure standard amino acids only (no non-standard `ATOM`/`HETATM` residues);
  - Metalloproteins carrying divalent/transition metals (`ZN, MG, CA, MN, FE, CU, CO, NI`, both marginal total and active-site `< 5.0 Å`);
  - Spectator alkali-ion receptors (`NA, K, LI, RB, CS`, matching `docking_runner.py`'s auto-strip set);
  - Unsupported heavy-metal elements (`HG`, `V`);
  - Active-site (`< 5.0 Å`) organic cofactors/modified residues/buffers (excluding divalent metals, alkali ions, inorganic halide `CL`, `HG`, and vanadate `VO4`);
  - Post-hoc diagnostic stratification kept clearly labelled separately: within any refused explicit `--receptor` targets, extract the exact residue name(s)/element symbol(s) cited in `ERROR: Dock2MD failed:` (`cited_tokens`) and partition into three mutually exclusive buckets summing to total refusals: (i) cited offending residue/element `< 5.0 Å` (active-site cavity altering if removed), (ii) all cited offending residues/elements `>= 5.0 Å` distal, and (iii) uncited/unparsed distance (never folded silently into distal `>= 5.0 Å`).

---

## 6. Pre-Specified Analysis Plan (`validation/redocking_external/analyse_release.py`)

`analyse_release.py` is committed with this protocol before Arm A runs and generates both `docs/validation/REDOCKING_EXTERNAL_RELEASE_ANALYSIS_2026-11-17.md` and `analysis_summary.json` covering strictly these sections (all descriptive; no confirmatory tests, no tuned cutoffs):

1. **§6.1 Outcome accounting, `top-1` (2.0 Å / 1.0 Å), and `best-of-9` sampling vs. scoring separation** across Arms A (new `101, 202, 303`), frozen B (`101, 202, 303`), frozen B25 (`101, 202, 303`), and Arm C, with full `85` denominator + Wilson 95% CIs and evaluable denominators. Lists every sampling-succeeded / scoring-failed system, reports any `DD-444` excluded broken poses, and records `1S3V_TQD`'s input contradiction.
2. **§6.2 Wrapper fidelity (`A vs B`, `A vs B25`, `A vs C`), independent `spyrmsd` recomputation across all completed Arm A runs (`max |diff|`), autobox coordinate check (`max |diff|`), and Seed-by-Seed delta vs frozen `EV-BENCH-300` Arm A** (confirming `1XOQ_ROF`, `1S3V_TQD`, `1SG0_STL`, `1T9B_1CS`). Paired exact McNemar p-values (`A vs B`, `A vs B25`) are reported as descriptive metrics explicitly conditioned on both arms completing on the same subset, never as unconditional accuracy claims.
3. **§6.3 PoseBusters `0.6.5` (`config="redock"`) chemical, geometric, and clash audit + `complex_all_poses.pdb` invariant verification** at Seed 101 (Arm A top-scored + all-reconstructed poses vs frozen Arm B top-scored pose, including paired systems where both ran).
4. **§6.4 Input-receptor compositional & `< 5.0 Å` active-site proximity stratification** (marginal structural strata across all 85 inputs + Arm A vs Arm C outcome on in-scope vs explicitly refused receptors split by `< 5.0 Å` vs `>= 5.0 Å`).
5. **§6.5 Multi-seed invariance, `DD-489` retry audit, and `#568/#586/#592` refusal-message audit** (verifying `100%` `DOCK2MD_OUTCOME: typed_error`, explicit residue/element naming in `ERROR:`, retry counts across all 255 runs, and cross-seed verdict consistency).
6. **§6.6 Wall-clock run times** (median/min/max per system per arm and seed; explicitly labeled not a performance claim).

---

## 7. Deviations & Invalidating Conditions

- Only a smoke check of `analyse_release.py` (`--only 1VCJ_IBA`, an option unused in the full study) and `run_arms.py` on single complex `1VCJ_IBA` into a temporary `/tmp/` directory is permitted prior to running the 255-run study, and `/tmp/` smoke artifacts are discarded afterward. Any fix to `analyse_release.py` discovered during the smoke test is committed **before** launching Arm A.
- If any Arm A run crashes (`DOCK2MD_OUTCOME: unexpected_error` or unhandled traceback) or reveals a genuine defect in `src/`, stop, document and file the finding (`GEMINI.md` §0.1), and do not silently filter or work around it in `analyse_release.py`.
