# Overnight Cross-Model & Multi-Target Validation Provenance (`b2eb8c5b`, 2026-11-20/21)

Compact drivers, pre-specified protocol, configs, manifests, independent audit reports, and scored summaries backing **`EV-BENCH-315`** (Stage 1) and **`EV-BENCH-316`** (Stage 2), executed on clean merged `origin/main` `b2eb8c5b2c26c5edf112c09b1478e96e37a56f83` (`v0.5.0` pre-tag). Bulky docked poses, SDFs, and MD trajectories were deleted after archival; full trial JSONs remain in `D:/Research_works/Dock2MD/Claude/overnight_2026-11-20_b2eb8c5b/`.

## Contents

- `c4_cross_model/` (**`EV-BENCH-315`**):
  - `run_and_score_c4.py` — self-contained runner and independent scorer for the `n = 6` vs `n = 6` matched-pair Lean C4 cross-model replication (`gemini-4-carbon-high` via `agy -p --sandbox`).
  - `main_scores.json`, `main_summary.md`, `per_trial_table.csv` — complete trial-level outcomes, C3 provenance scores, wall times, and token counts.
- `export_multitarget_modern/` (**`EV-BENCH-316`**):
  - `stage2_protocol_prespec.md` (+ `.sha256`) — pre-specified multi-target protocol (with `2026-11-21` amendment recording the single `1.0 ns` local CPU MD run on `CHEMBL379397`, AChE MD reuse, and no local CPU MD on `CHEMBL2083`).
  - `stage2_summary.json`, `stage2_summary.md` — cross-target matrix exactness, repeat/custom-ID parity, `dd370_baseline.py` 5×5 Murcko-scaffold CV results, and MD occupancy join summaries.
  - `chembl244_fxa/` (`1LPZ` Coagulation Factor X), `chembl2083_fabp4/` (`1TOW` FABP4), `ache_md_reverify/` (`4EY7` AChE 3-run MD re-verification) — shipped-template YAML configs, balanced compound selection manifests, independent cell-by-cell audit reports, `dataset_manifest.json` files, and `dd370_baseline.py` result JSONs.
