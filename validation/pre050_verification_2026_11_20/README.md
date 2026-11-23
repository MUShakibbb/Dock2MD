# Pre-`v0.5.0` Verification Harnesses & Compact Summaries (2026-11-20)

Reproducible drivers, protocols, and compact machine-readable summaries backing **`DD-498`**, **`EV-BENCH-313`** (`678f83cf`, PR `#606`), and **`EV-BENCH-314`** (`b2eb8c5b`, PR `#609`). Bulky per-run workspaces, trajectories, and raw logs remain archived externally under `D:/Research_works/Dock2MD/Claude/`.

| File | Decision / Evidence | Role |
|---|---|---|
| `a1_steric_calibration_2026-11-20.{py,json}` | `DD-498` | Empirical threshold calibration for `steric_clash.py` (`<= 0.50` sum of vdW radii) across clean complexes vs X1 clashes |
| `run_route_d_678f83cf.py` | `EV-BENCH-313` (Study 1) | Full 286-run C2 Route D post-fix verification across all 26 frozen Astex fixtures (`190/190` eligible fault-named stops) |
| `PROTOCOL_C4_LEAN_HANDOVER_2026-11-20.md` | `EV-BENCH-313` (Study 2), `EV-BENCH-315` | Pre-specified Lean C4 matched-pair autonomous-agent handover protocol |
| `setup_lean_main.py`, `run_lean_main.py`, `run_lean_main_companion.py`, `score_lean_main.py`, `c4_sonnet_main_scores.json` | `EV-BENCH-313` (Study 2) | Matched-pair `claude-sonnet-5-5` Lean C4 harness (`n = 6` vs `n = 6`, Fisher `p = 0.002165`) and scored JSON |
| `run_c3_dd500_501_verify.py` | `EV-BENCH-313` (Study 3) | Live Vina + PLIP `run`/`dock` verification for `DD-500` (`--undefined-stereo`) and `DD-501` (`user_inputs` SHA-256 digests) |
| `run_21target_export_validation.py`, `ev_bench_314_validation_summary.json`, `ev_bench_314_per_target_metrics.csv`, `ev_bench_314_validation_report.md` | `EV-BENCH-314` (`DD-503`) | 21-target × 2-engine DEKOIS `export-dataset` operational validation (`157` CLI runs, `23,284,872` exact matrix cells) |
