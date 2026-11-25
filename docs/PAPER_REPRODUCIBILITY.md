# Reproducing Manuscript Benchmarks (`Dock2MD v0.5.0`)

This guide maps every benchmark and figure reported in the companion *Dock2MD* manuscript to the exact command or script in this `v0.5.0` repository.

## 1. Environment Setup

```bash
conda env create -f environment.yml
conda activate dock2md
pip install -e . --no-deps
dock2md doctor
```

Exact CI package locks (`linux-64`) are shipped under `locks/`. Docking engines (`vina`, `smina`, `gnina`, `autodock4`, `rdock`) and GROMACS are installed separately (e.g., `conda install -c conda-forge vina` or system binaries; `environment-docking.yml` supplies Python/Conda dependencies only); verify available tools with `dock2md doctor --profile docking` or `--profile md-gromacs`.

## 2. Fast-Tier Verification Suites (Verified Directly on `v0.5.0`, `EV-BENCH-318`)

*Code key:* `F0` = reference-anchored `dock2md build --mode md`; `P-tmpl` = template-anchored `reconstruct-ligand`; `C2` = single-fault injection suite; `C3` = 8-item provenance rubric; `C4` = autonomous-agent crossover; `T3` = worked `3HTB/JZ4` MD example; `T8` = end-to-end smoke suite.

| Manuscript Item | Scope | Command | Verified `v0.5.0` Result |
|---|---|---|---|
| **Unit & integration suite** | Fast tier (`not slow`) | `python -m pytest -m "not slow" tests/` | `7,852 passed, 27 skipped, 0 failed` |
| **Negative controls (`NEG-001`–`011`)** | Python + CLI refusal checks | `python -m validation.negative.runner` & `python validation/negative_cli/run_negative_cli.py` | `11/11` Python, `14/14` CLI refused (`0` crashes, `0` RDKit-env diffs) |
| **Fig. 4 — 2023–2025 PDB cohort (`Pop B`, `N=600`)** | Reference-anchored builds (`F0` + `P-tmpl`) | `python validation/rerun_population_b_f0_cli.py` & `python validation/rerun_population_b_ptmpl.py` | `F0`: `581/19/0` (`0` unhandled tracebacks); `P-tmpl`: `509 CFS / 3 SCE / 88 typed refusals` (`0` `CONECT` collisions, `0` RDKit-env diffs) |
| **Fig. 2A & Fig. 4 — Discrepancy registry (`N=138`)** | `.sdf` + `.mol2` stereochemistry gate (incl. `8BRN/R9X`) | `python validation/independent_stereo_check/run_gated_builds.py` & `run_t4.py` | SDF: `117/21/0` (`12/12` stereo conflicts refused); MOL2: `114/24/0` (`0` crashes; `132/132` converter-valid SDF/MOL2 parity: `114` completed / `18` refused) |
| **Fig. 4 — 2026 temporal holdout (`Pop C`, `N=472`)** | Held-out 2026 PDB deposits | `python validation/run_population_c.py` | `452/20/0` (`0` unhandled tracebacks; consistent `436/13/0`, discrepant `16/7/0`; `0` RDKit-env diffs) |
| **Docked-pose reconstruction (`505` poses)** | 32 Astex systems (`250` Meeko + `255` OBabel) | `dock2md reconstruct-ligand --pose-file <pose.pdbqt> -l <ref.sdf>` | `505/505` identical InChI (`0.0 Å` heavy-atom RMSD, `18/18` adversarial probes passed) |
| **Fig. 2B & Fig. 5 — `C2` failure injection (`286` runs)** | `26` Astex complexes × `10` fault classes + control (incl. `1TOW/CRZ`) | `validation/failure_injection_c2/scripts/run_c2.py` | `190/190` named refusals on `19` eligible controls (`0` false positives, `0` crashes) |
| **Fig. 3C — `C3` provenance & `DD-500`/`DD-501`** | Real-tool `run` + `dock` input hashing & stereo policy | `python validation/pre050_verification_2026_11_20/run_c3_dd500_501_verify.py` | `100%` SHA-256 input provenance & stereo policy verified |
| **Fig. 3A — Worked MD example (`T3`, `3HTB/JZ4`)** | End-to-end real GROMACS MD | `cd examples/protein-ligand-basic && dock2md md run amber/project.yaml` | `exit 0` (`run_manifest.json`, `PROVENANCE.md`, `CITATION.txt`) |
| **Table 4 — Dataset export (`21` DEKOIS targets)** | `105` bundles, `23,284,872` matrix cells | `dock2md export-dataset` | `105/105` exports, `42/42` byte-identical repeats, `23,284,872/23,284,872` exact cells (`0` mismatches) |

## 3. Frozen Expensive Benchmarks (Content-Identical Protocol in `v0.5.0`)

The following long-running GPU/CPU MD and LLM benchmarks were executed on frozen MD Protocol v1 or pre-release `v0.5.0` release candidates whose eight underlying protocol and workflow files (`src/dock2md/mdp_generator.py`, `*.mdp.j2`, `src/dock2md/simulation_engine.py`, `src/dock2md/execution_policy.py`, `validation/protocol_identity.py`) are byte-identical in `v0.5.0` (`src/dock2md/md_resume.py` differs only by defensive JSON-read validation on corrupt provenance files under `DD-506`):

- **Fig. 6 — Validation G (`n = 120` + template comparator):** `validation/run_val_g_confirmatory.py`, `validation/val_g_template_comparator.py`.
- **Fig. 7 — Urate oxidase `4 × 100 ns` audit (`4N3M`):** `docs/UOX_BENCHMARK_PREREGISTRATION.md`, `docs/UOX_CAMPAIGN.md`, `experiments/UOX_4N3M/`.
- **Fig. 8 — Cross-model autonomous-agent crossover (`C4`, Table 3):** `Claude Sonnet 5.5` + `Gemini 4 Carbon` matched-pair crossover (6 blocks × 12 fixed cases per arm per model).
- **Fig. 9 — Three-target ChEMBL Murcko-scaffold CV & MD joins (Table 4):** `dock2md export-dataset`, `benchmark/model_baseline/dd370_baseline.py` (`AChE`, `FXa`, `FABP4`).
- **Supplementary Fig. S1 — `5 ns` MD replicas (`VAL-003`, `VAL-004`, `VAL-006`, `VAL-010`):** `validation/replicas_2026_11/`.
- *(Architecture & workflow schematics: **Fig. 1** five-stage architecture, **Fig. 3B** Google Colab companion schematic, and **Supplementary Fig. S2** conventional vs declarative workflow schematic carry no separate benchmark execution step.)*
