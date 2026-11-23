# Stage 2 Pre-Specified Protocol — End-to-End Multi-Target `export-dataset` & Scaffold-CV on `b2eb8c5b`

- **Date:** 2026-11-20/21
- **Pinned Dock2MD source:** `/home/mushakibbb/Gromacs/wt-overnight-b2eb8c5b` (`origin/main` `b2eb8c5b2c26c5edf112c09b1478e96e37a56f83`, `v0.5.0` pre-tag)
- **Frozen analysis script:** `/home/mushakibbb/Gromacs/wt-overnight-b2eb8c5b/benchmark/model_baseline/dd370_baseline.py` (`python -I`, unmodified)
- **Purpose:** Execute the modern (`post-DD-361`, `DD-503`) end-to-end `dock2md chembl retrieve -> dock2md run -> dock2md export-dataset -> scaffold-CV (dd370_baseline.py) -> dock2md md run (Protocol v1, 1.0 ns) -> dock2md export-dataset --md-runs` pipeline across two cofactor-free human single-protein targets outside AChE (`EV-BENCH-265`), verifying byte-level reproducibility, independent cell-by-cell numerical fidelity, general `--label-id-column` join parity (`DD-503`), downstream `pandas`/`sklearn` ingestion, MD occupancy provenance (`DD-384`/`DD-429`), and honest scaffold-split predictive performance against `ECFP4`.

## Fixed Target Selection & Parameters (Locked Before Any SDF Download or Docking)

| Target Key | ChEMBL ID | Protein (UniProt) | Receptor Complex PDB | Autobox Selector | `pchembl.minimum` | Inactives Threshold | Balanced Draw Rule (`seed = 20261120`) |
|---|---|---|---|---|---|---|---|
| `chembl244_fxa` | `CHEMBL244` | Coagulation factor X (`P00742`, human) | `fixtures_main/1LPZ_CMB/CONTROL/complex.pdb` | `Z:LIG:1` (`padding = 4.0` Å) | `8.0` | `>= 10000 nM` (`discordant: exclude_from_both`) | `N_each = min(100, n_actives_sdf, n_inactives_sdf)` (target `100 + 100 = 200`) |
| `chembl2083_fabp4` | `CHEMBL2083` | Adipocyte FABP4 (`P15090`, human) | `fixtures_main/1TOW_CRZ/CONTROL/complex.pdb` | `Z:LIG:1` (`padding = 4.0` Å) | `7.0` | `>= 10000 nM` (`discordant: exclude_from_both`) | `N_each = min(100, n_actives_sdf, n_inactives_sdf)` (expect up to `64 + 64 = 128`) |

1. **Templates:** Every step uses a verbatim copy of the corresponding shipped template (`chembl.yaml`, `workflow_standard.yaml`, `md_standard.yaml`) with only target/path/runtime fields parameterized (`workers: 8`, `docking.timeout: 600`, `docking.seed: 42`, `output.keep_complexes: true`, `output.keep_ligand_structures: true`, `--prepare-batch-size 1`, `md_standard.yaml` `protocol.production_length_ns: 1.0`, `dock2md md run --threads 8`).
2. **Docking export checks (`export_a` vs `export_b` & custom ID parity):**
   - Run `dock2md export-dataset` twice (`export_a`, `export_b`) on `output/interactions.csv` + retrieved `--actives` & `--inactives` metadata CSVs; assert all bundle files match identically by SHA-256.
   - Independent non-`dock2md` checker asserts: `features_binary.csv` and `features_quality.csv` match raw `interactions.csv` and `interactions.summary.csv` across `100%` of cells; `pharmacophore_points.csv` matches `interactions.coordinates.csv`; `murcko_scaffold` matches RDKit `MurckoScaffoldSmiles`; `pchembl_*` columns match raw ChEMBL metadata CSVs; `dataset_manifest.json["inputs"]` SHA-256s match; `pandas`/`scikit-learn` `StandardScaler + LogisticRegression` + `RandomForestClassifier` ingest cleanly with `0` NaNs/infs.
   - Run `dock2md export-dataset` with `--label-id-column custom_compound_id` on renamed copies of the metadata CSVs (`export_custom`) and verify byte-identical `compounds.csv`, `features_binary.csv`, `features_quality.csv`, and `feature_schema.csv` against `export_a`.
3. **Scaffold-CV baseline (`dd370_baseline.py`):**
   - Invoke `python -I .../dd370_baseline.py analyse --export-dir export_a --out-dir dd370_analysis`. Require exit code `0` (scrambled control passes). Report `L` (ECFP4), `I` (interaction matrix), `LI` (combined), `D` (Vina score), `H` (heavy-atom count) 5x5 StratifiedGroupKFold ROC-AUCs and exact contrasts (`LI - L`, `I - L`, `I - D`, `I - H`, `L - D`) without pre-tuning or filtering.
4. **MD selection & occupancy join (`--md-runs`):**
   - Deterministically pick top `2` compounds per target where `activity_class == "active"`, `status == "ok"`, `in_feature_matrix == 1`, valid RDKit `NumRotatableBonds <= 8` (and non-empty kept complex PDB `complexes/<id>_pose1.pdb` + SDF record), sorted by `(float(score_value), identifier)` ascending, deduplicated by canonical `MurckoScaffoldSmiles`.
   - Execute `dock2md md run md_standard.yaml --threads 8` (`Protocol v1`, `1.0` ns, GAFF2/Amber14SB) sequentially on each selected complex, using its verbatim ChEMBL SDF record as `input.complex.reference`.
   - Join via `dock2md export-dataset ... --md-runs md_runs.csv` twice (`export_md_a`, `export_md_b`), asserting byte-identical SHA-256 outputs (`DD-429`), `identity_check == "matches"`, `101` trajectory frames (`0`–`1000` ps), and populated `md_occupancy.csv` / `features_md_occupancy.csv`.
5. **Storage hygiene:** Archive only compact summaries, gzipped CSVs, JSON manifests, cards, and logs (`< 12` MB per target, `< 25` MB Stage 2 total) to `/mnt/d/Research_works/Dock2MD/Claude/overnight_2026-11-20_b2eb8c5b/export_multitarget_modern/`, then immediately delete `/tmp/dock2md_overnight_2026-11-20/stage2/<target>/`.

## Amendment 2026-11-21 (Pre-Registered MD Execution & Reuse Scope)

- **Observed local CPU MD throughput:** After `CHEMBL379397` (`1LPZ` Factor Xa) completed ACPYPE + EM + NVT + NPT and reached `754 / 1,000 ps` (`~6.4 h/ns` total local CPU wall time on 8 OpenMP threads across 7 cores), running all four new `1.0 ns` CPU MD simulations sequentially would require ~24 hours.
- **Approved adjustment (user-authorized on 2026-11-21):**
  1. Complete the in-flight `CHEMBL379397` (`1LPZ` FXa) `1.0 ns` Protocol v1 MD simulation and post-MD analysis cleanly, verify `export-dataset --md-runs` (`1/1`, `identity_check == "matches"`, `frames_analysed == 101`, repeat SHA-256 byte-identical), and halt `task-3425` prior to launching the second FXa compound.
  2. Re-verify multi-compound (`3/3`) `dock2md export-dataset --md-runs` on `b2eb8c5b` (`v0.5.0`) against the three existing `1.0 ns` (`101`-frame) AChE (`4EY7`) Colab MD workspaces (`CHEMBL502`, `CHEMBL4210316`, `CHEMBL1179697` in `experiments/md_pharmacophore_live_2026-10-16/`).
  3. Execute `CHEMBL2083` (`1TOW` FABP4) end-to-end through `chembl retrieve -> run -> export-dataset -> independent cell audit -> dd370_baseline.py analyse -> archive-and-clean` without local CPU MD (`md-and-export` omitted; reported explicitly as not run on FABP4).
