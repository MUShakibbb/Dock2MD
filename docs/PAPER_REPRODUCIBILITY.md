# Reproducing Manuscript Benchmarks (`Dock2MD v0.5.0`)

This guide maps every benchmark, table, and figure reported in the companion *Dock2MD* preprint (*Dock2MD: a declarative workflow enforcing chemical contracts across molecular docking, interaction triage, molecular dynamics, and dataset export*, Research Square, [doi:10.21203/rs.3.rs-11917977/v1](https://doi.org/10.21203/rs.3.rs-11917977/v1); `7` Main Figures, `5` Supplementary Figures, `5` Main Tables) to the exact command or script in this `v0.5.0` repository and its companion Zenodo archives:

- **Preprint (Research Square):** [doi:10.21203/rs.3.rs-11917977/v1](https://doi.org/10.21203/rs.3.rs-11917977/v1)
- **Frozen `v0.5.0` manuscript code archive (Zenodo):** [doi:10.5281/zenodo.24650808](https://doi.org/10.5281/zenodo.24650808) (Concept DOI for all software releases: [doi:10.5281/zenodo.24650807](https://doi.org/10.5281/zenodo.24650807))
- **Benchmarks & tables archive (Zenodo):** [doi:10.5281/zenodo.24582762](https://doi.org/10.5281/zenodo.24582762)
- **UOX `4 × 100 ns` MD trajectories archive (Zenodo):** [doi:10.5281/zenodo.24614485](https://doi.org/10.5281/zenodo.24614485)

## 1. Environment Setup

```bash
conda env create -f environment.yml
conda activate dock2md
pip install -e . --no-deps
dock2md doctor
```

Exact CI package locks (`linux-64`) are shipped under `locks/`. Docking engines (`vina`, `smina`, `gnina`, `autodock4`, `rdock`) and GROMACS are installed separately (e.g., `conda install -c conda-forge vina` or system binaries; `environment-docking.yml` supplies Python/Conda dependencies only); verify available tools with `dock2md doctor --profile docking` or `--profile md-gromacs`.

## 2. Fast-Tier Verification Suites (Verified Directly on `v0.5.0`)

*Code key:* `F0` = reference-anchored `dock2md build --mode md`; `P-tmpl` = template-anchored `reconstruct-ligand`; `C2` = single-fault injection suite; `C3` = 8-item provenance rubric; `C4` = autonomous-agent crossover; `T3` = worked `3HTB/JZ4` MD example; `T8` = MD scope probe.

| Manuscript Item | Scope | Command | Verified `v0.5.0` Result |
|---|---|---|---|
| **Unit & integration suite** | Fast tier (`not slow`) | `python -m pytest -m "not slow" tests/` | `7,883 passed, 27 skipped, 0 failed` (`1,246` across `37` config/ranking/batch-contract modules) |
| **Negative controls (`NEG-001`–`011`)** | Python + CLI refusal checks | `python -m validation.negative.runner` & `python validation/negative_cli/run_negative_cli.py` | `11/11` Python, `14/14` CLI refused (`0` crashes, `0` RDKit-env diffs) |
| **Fig. 3A — 2023–2025 PDB cohort (`Pop B`, `N=600`)** | Reference-anchored builds (`F0` + `P-tmpl`) | `python validation/rerun_population_b_f0_cli.py` & `python validation/rerun_population_b_ptmpl.py` | `F0`: `581/19/0` (`0` unhandled tracebacks); `P-tmpl`: `509` consistent / `3` oracle artefacts / `88` typed refusals (`0` `CONECT` collisions, `0` RDKit-env diffs) |
| **Fig. 2A & Fig. 3A–B — Discrepancy registry (`N=138`)** | `.sdf` + `.mol2` stereochemistry gate (incl. `8BRN/R9X`) | `python validation/independent_stereo_check/run_gated_builds.py` & `run_t4.py` | SDF: `117/21/0` (`12/12` stereo conflicts refused, in-sample); MOL2: `114/24/0` (`0` crashes; `132/132` converter-valid SDF/MOL2 parity) |
| **Fig. 3A — 2026 temporal holdout (`Pop C`, `N=472`)** | Held-out 2026 PDB deposits | `python validation/run_population_c.py` | `452/20/0` (`0` unhandled tracebacks; consistent `436/13/0`, discrepant `16/7/0`, `6/6` observed conflicts; `0` RDKit-env diffs) |
| **Fig. 3C & Table 2 — Synthetic stereo stress-test (`5,371` runs) & explicit-H audit** | `1,210` crystal + `505` Vina poses (`3,026` inversions + `2,339` clean negatives) + `100` Pop B H-flips | `dock2md reconstruct-ligand --pose-file <pose.pdbqt> -l <ref.sdf>` (+ Zenodo bundle `exp1a_m2_posebusters_baseline.py`) | Dock2MD `3,026/3,026` refused (`262/262` held-out systems), `0/2,339` stereo FP (`36/2,339` non-stereo); `505/505` clean docked InChI match; `98/100` explicit-H face flips caught (`0/447` PDB & `0/4,183` DEKOIS wrong-face H) |
| **Fig. 2B, Fig. 4 & Table 3 — `C2` failure injection (`286` runs)** | `26` Astex complexes × `10` fault classes + control (incl. `1TOW/CRZ`) | `validation/failure_injection_c2/scripts/run_c2.py` (+ Zenodo bundle `exp2b_minimal_guards.py` for `M1`/`M2`/`M2'`) | `190/190` named refusals on `19` eligible controls (`0` false positives, `0` crashes; `X1`/`NEG-007` post-fix in-sample) |
| **Fig. S3C & Table S3 — `C3` provenance & `DD-500`/`DD-501`** | Real-tool `run` + `dock` input hashing & stereo policy | `python validation/pre050_verification_2026_11_20/run_c3_dd500_501_verify.py` | `100%` SHA-256 input provenance & stereo policy verified (`7/8` recorded, `1` partial static CI locks) |
| **Fig. S3A — Worked MD example (`T3`, `3HTB/JZ4`)** | End-to-end 50 ps demo GROMACS MD | `cd examples/protein-ligand-basic && dock2md md run amber/project.yaml` | `exit 0` (`run_manifest.json`, `PROVENANCE.md`, `CITATION.txt`) |
| **§3.5, Fig. S5 & Table S4h — Config contracts & thrombin (`3RM2`) triage** | `14` primary + `4` supplemental YAML/CSV faults; `401` thrombin poses × `7` configs | `dock2md validate-config`, `dock2md profile-template`, `dock2md rank --config` (+ Zenodo bundle `demo_b_config_contracts.py`) | `14/14` + `4/4` refused at load (`0.46–0.63 s`), `3/3` valid controls passed, `1/1` wrong-sign warning; `6/6` algebraic/determinism invariants verified |
| **§3.5 — Dataset export (`21` DEKOIS targets)** | `105` bundles, `23,284,872` matrix cells | `dock2md export-dataset` | `105/105` exports, `42/42` byte-identical repeats, `23,284,872/23,284,872` exact cells (`0` mismatches) |

## 3. Frozen Expensive Benchmarks (Content-Identical Protocol in `v0.5.0`)

The following long-running GPU/CPU MD and LLM benchmarks were executed on frozen MD Protocol v1 or pre-release `v0.5.0` release candidates whose underlying protocol and workflow files (`src/dock2md/mdp_generator.py`, `*.mdp.j2`, `src/dock2md/simulation_engine.py`, `src/dock2md/execution_policy.py`, `validation/protocol_identity.py`) are byte-identical in `v0.5.0` (`src/dock2md/md_resume.py` differs only by defensive JSON-read validation on corrupt provenance files under `DD-506`):

- **Fig. 5 — Validation G (`n = 120` + `108`-complex template comparator):** `validation/run_val_g_confirmatory.py`, `validation/val_g_template_comparator.py`.
- **Fig. 6 — Urate oxidase `4 × 100 ns` audit (`4N3M`):** `docs/UOX_BENCHMARK_PREREGISTRATION.md`, `docs/UOX_CAMPAIGN.md`, `experiments/UOX_4N3M/` (raw solvated `4 × 5.6 GB` trajectories archived in the companion Zenodo UOX dataset).
- **Fig. 7 & Table 4 — Three-arm cross-model autonomous-agent crossover (`C4`):** `Claude Sonnet 5.5` + `Gemini 4 Carbon` 36-block, 6-trap repeatability demonstration (`Arm A`, `Arm A+`, `Arm B`; verbatim prompts and per-block telemetry in Additional file 1 Section S7 and the Zenodo benchmark bundle).
- **Supplementary Fig. S1 — `5 ns` MD replicas (`VAL-003`, `VAL-004`, `VAL-006`, `VAL-010`):** `validation/replicas_2026_11/` (solute trajectories preserved in `study_light.tar.gz` in the Zenodo benchmark bundle).
- **Supplementary Fig. S4 — Three-target ChEMBL Murcko-scaffold CV & MD joins (`Table S4f`):** `dock2md export-dataset`, `benchmark/model_baseline/dd370_baseline.py` (`AChE`, `FXa`, `FABP4`).
- *(Architecture & workflow schematics: **Fig. 1** five-stage architecture & central authority-separation contract, **Supplementary Fig. S2** conventional vs declarative workflow schematic, **Supplementary Fig. S3B** Google Colab companion schematic, and **Graphical Abstract** carry no separate benchmark execution step.)*
