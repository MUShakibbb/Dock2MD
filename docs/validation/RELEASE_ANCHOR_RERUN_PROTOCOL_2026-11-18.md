# Release-Tree (`v0.5.0` RC `6d2b94f2`) Anchor Re-Runs & Worked-Example Transcript Update: Protocol (2026-11-18)

**Status: pre-specified (Lane 3), locked by commit before any R1 output directory exists.**
**Target source tree:** `origin/main` `fb87691f415bcbb6f08c0b6706cc4ca17de4d81e` (`src/` identical to `v0.5.0` RC `6d2b94f283eb90c2096c3a415abf8de9fab732ae`). **Zero `src/` edits.**

---

## 1. Motivation & Limitations Addressed

Between the earlier full anchor re-runs (`79281d8e` / `EV-BENCH-293` on `2026-11-09` and `9fede317` / `EV-BENCH-295` on `2026-11-11`) and `v0.5.0` RC (`6d2b94f2`), `56` modules under `src/dock2md/` changed (including `chemistry.py`, `parser.py`, `acpype_backend.py`, `md_run_orchestrator.py`, `cli/`, and `resume.py`). While negative controls (`EV-BENCH-306`) and the 85-complex Astex release study (`EV-BENCH-307`) were already executed on `6d2b94f2`, Manuscript Limitation `L5` noted that the anchor studies (`T2`, `T3`, `T4`, `T8`) had not yet been re-measured on the exact `v0.5.0` release `src/` tree, and Call B `B1-13` noted that `DRAFT_H` still quoted `dock2md 0.4.0` and pre-#485 CLI refusal messages.

This bundle executes those anchor studies cleanly and sequentially on `6d2b94f2` across both the workstation environment (`dock2md`, `RDKit 2026.03.6`) and the pinned lock environment (`dock2md-ci`, `RDKit 2025.09.5`).

---

## 2. Included Components (`EV-BENCH-310`)

Every run enforces `PYTHONNOUSERSITE=1`, `PYTHONPATH=<WT>/src` (without Python `-I`), and asserts `dock2md.__file__` resolves inside `<WT>/src`.

1. **T4 Independent 3-Route Stereo Check (Workstation + `dock2md-ci` Gated Builds):**
   - `t4_gated` (`dock2md`, `RDKit 2026.03.6`): reuses Study N1's paired `.sdf` `run_gated_builds.py` output (`<ROOT>/n1_mol2/t4_gated_sdf`, executed on the identical `6d2b94f2` `src/` tree) so `t4_gated` is not computed redundantly.
   - `t4` (`dock2md`): `validation/independent_stereo_check/run_t4.py --out-dir <R1>/t4 --gated-dir <ROOT>/n1_mol2/t4_gated_sdf --obabel /home/mushakibbb/miniconda3/envs/dock2md/bin/obabel --workers 8` (610 systems: `138` Registry + `472` Population C).
   - `ci/t4_gated` (`dock2md-ci`, `RDKit 2025.09.5`): `run_gated_builds.py --workers 8` on the 138 registry entries.
2. **T2 Population C (`472` Systems) & Population B (`600` Systems, Both Arms) across Both RDKit Environments:**
   - Workstation (`dock2md`, `RDKit 2026.03.6`): `run_population_c.py --expect-manifest-sha256 6fe14ac33749466731e717900f71ca27bb6ef6ded68c3ab7b7d49bd87be5f197 --workers 8 --timeout 900`, `rerun_population_b_f0_cli.py`, and `rerun_population_b_ptmpl.py <WT> ... 8`.
   - Shipped lock (`dock2md-ci`, `RDKit 2025.09.5`): identical `run_population_c.py`, `rerun_population_b_f0_cli.py`, and `rerun_population_b_ptmpl.py` passes.
   *(Note: T1 negative controls on `6d2b94f2` across both `RDKit 2026.03.6` and `2025.09.5` are already verified in `EV-BENCH-306` and are cited directly rather than re-run redundantly.)*
3. **T8 MD Scope Probe (Arms 1 & 2, `11` + `5` Systems):**
   - `run_t8.py --gmx /usr/local/gromacs/bin/gmx` (Arm 1, all `11` systems; requires RCSB network access) and `--arm 2` (`5` ligand-detection-stopped systems with `input.complex.resname` specified).
4. **T3 Worked Example End-to-End (`examples/protein-ligand-basic/amber/project.yaml`, `50 ps` GAFF2 MD + All 5 Analyses):**
   - Copied fresh to `<R1>/t3/protein-ligand-basic` and run with `python -m dock2md md run amber/project.yaml --threads 8` (`GROMACS 2026.3`). Verify exit `0`, `run_manifest.json` input SHA-256s match example files, `md.ledger.csv` stage rows complete, and `PROVENANCE.md`, `CITATION.txt`, and `analysis/` CSV+PNG outputs exist and are non-empty.
5. **`DRAFT_H` Fresh CLI Transcript (`v0.5.0` `6d2b94f2`, Steps 1–5):**
   - `run_draft_h_transcript.py` executes every Step 1–5 command (`--version`, `doctor --profile md-gromacs` with and without `gmx`, `detect-ligand`, `reconstruct-ligand`, `prepare-complex`, phenol/aniline/empty/missing-file refusals, `NEG-001`, `validate-config`, and missing-`gmx` `md run` refusal) cleanly against `<WT>/src` and records verbatim outputs + exit codes.
6. **T9 E4 Baseline Glue-Line Count (`6d2b94f2`):**
   - Run `t9_effort_count.py` cleanly against `<WT>` (counting `validation/failure_injection/baseline/{run_baseline.sh,em.mdp,ions.mdp}`) to verify the manual-baseline effort numbers quoted in `DRAFT_J_effort_table.md`.

---

## 3. Pre-Specified Acceptance & Comparison Criteria

`compare_r1.py` checks every step against frozen `EV-BENCH-279` (`27c39e1` / `dd242`) and prior `postfix_rerun_2026-11-11` (`9fede317`), plus `RDKit 2026.03.6` vs `RDKit 2025.09.5` parity:
- `T4` summary sections and per-subject verdicts (`610` cases) match `postfix_rerun_2026-11-11/t4` (`0` unexpected regressions); `t4_gated` matches across RDKit `2026.03.6` and `2025.09.5` (`138/138` classes, `0` crashes).
- `T2 Pop C` (`472/472`) matches frozen `EV-BENCH-279` / `postfix_rerun_2026-11-11` (`0` crashes, identical completion counts and RDKit `2026.03.6` / `2025.09.5` parity).
- `T2 Pop B` (`600/600` in both `P-xtal/F0` and `P-tmpl/F0`) matches `postfix_rerun_2026-11-11` and matches across `RDKit 2026.03.6` and `2025.09.5` (`0` crashes).
- `T8` Arms 1 & 2 match `t8_md_scope_probe_2026-11-08` / `prerelease_rerun_2026-11-09` classifications (`11/11` Arm 1, `5/5` Arm 2), or any changed RCSB/refusal classification is itemized.
- `T3` exits `0`, matches input SHA-256s identically, and emits valid manifest, provenance, ledger, and 5 analysis artifacts.
- `DRAFT_H` confirms `dock2md 0.5.0`, resolved ligand names in `reconstruct-ligand` refusals (PR #485), and typed `FileMissingError` / refusal on `nonexistent.sdf`.
- **Stop-and-report trigger:** Any unexplained regression, crash (`unexpected_error`), or environment mismatch halts and reports rather than repairing outputs.
