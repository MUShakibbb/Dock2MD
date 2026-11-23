# Validation G Stage 3 — re-execution of the 27 #208 systems: pre-execution freeze

*Frozen 2026-09-27, before any of the 27 systems is executed. Defect: issue #208. The record this completes is `EV-BENCH-229` (the DD-244 corrected re-run), which is **not edited**; the combined result becomes a new ledger entry that supersedes it. The owner authorised Gate 6 for these 27 systems on 2026-09-27. This document and `validation/data/manifests/val_g_stage3_rerun_208_freeze.json` are the conditions. Neither may be edited once execution starts; later changes are dated addenda below the line.*

## 1. What changes, and what does not

One thing changes: the harness kekulizes the hydrogen-stripped CCD reference before passing its bonds to the extraction (`extract_crystal_ligand_and_receptor`). Without it, a ring that needs an `[nH]` could not be re-kekulized at sanitization, and 27 of the 120 systems were recorded as `TOOL_LIMIT` "Failed to extract crystallographic ligand".

Everything else is DD-244's freeze, unchanged: the cohort (SHA-256 `87740c5f…`), the exclusions file, the three arms, the endpoints, the tests and α, the Vina settings, and every structure input. The input files were re-verified byte-identical to DD-244's `inputs_sha256` when this freeze was written. The toolchain pins are DD-244's, and any difference in the before/after probe invalidates the run.

## 2. The fix was qualified before this freeze

`validation/qualify_val_g_extraction_208.py` ran the harness's own extraction on all 120 systems, from the frozen caches, with the DD-244 code (`b21add3`) and with the fix (`validation/data/reports/val_g_extraction_208_qualification*.json`):

- **88 of 88** systems that extracted before extract to the identical ligand (isomeric SMILES, coordinates to 10⁻⁴ Å) and the identical receptor PDB (sha256). None changed, and none newly fails.
- **27** systems recover. These are the targets, listed in the freeze JSON.
- **5** still fail, as expected: the 4 legacy chain-name failures, and **9HQZ_FAR, a DD-242 loud refusal** (the deposited geometry leaves a declared double bond ambiguous). The last is chemistry working as designed, not #208, so the defect count is **27, not the 28 first reported**.

## 3. Execution: 27 run, 88 reloaded

The 88 unaffected DD-244 system directories are copied whole, with modification times preserved, into a new output directory. Their `triad_result.json` and `system_provenance.json` are verified against the sha256 in the freeze JSON before start. The harness then reloads those 88 through its ordinary resume path. It re-executes only the 27 targets and the 5 expected failures, which fail again at extraction in seconds. One driver invocation therefore writes the combined 120-system report through the frozen code. That is the mechanical combination, and the DD-244 run directory is not touched.

If any seeded system is re-executed instead of reloaded, or any seeded file's hash differs, the run is invalid.

## 4. Analysis: the same rules, on the combined 120

The report is analysed with `validation/analyze_val_g_stage3_rerun_dd244.py`, which applies DD-244's freeze §3.2 (E), §3.4 (causes), §4 (endpoints on the 120 and on E, the per-arm breakdown, and the EV-BENCH-221 sensitivity comparison), §5.1 and §5.2, unchanged. The 120 stays primary.

**E is predicted to be 109** (82 + 27), provided every target also passes the receptor step. The prediction is not a target: E is whatever the rule gives.

The new entry reports the combined result beside `EV-BENCH-229`'s 82/120 result, and never replaces it silently.

## 5. The caveat that stays

ACPYPE's 600 s timeout makes `PARAM_FAIL` partly a measure of host load (`EV-BENCH-229`: all 8 `PARAM_FAIL`s and every run-to-run verdict difference were timeouts). The 27 run on a different day from the 88. The run starts only when no other heavy job is on the machine, and the load average at start is recorded. `PARAM_FAIL` is still never read as a chemistry outcome.

## 6. Where things go

- **Runs:** `D:/Research_works/Dock2MD/validation_g/stage3_rerun_208/runs/`. This directory must not exist before seeding.
- **Reports:** `validation/data/reports/val_g_stage3_rerun_208_report.{yaml,json}`. The driver's copy onto the tracked `val_g_stage3_report.*` is reverted.
- **Ledger:** a new `EV-BENCH` entry superseding `EV-BENCH-229`.

---

*Addenda (dated, after execution starts) go below this line.*


### Addendum 1 (2026-09-27): execution record

Executed from `1dc279a` (the merge of #210) in a clean detached worktree, with the frozen caches copied in and re-verified. The run started 00:31:10 (+06) at load 1.44 with no other heavy job, and ended 03:34:39 with exit 0 and no restart. After the run, no seeded file had been modified, all 88 seeded hashes still matched, and all 27 targets had records. The before and after toolchain probes differ only in their timestamps. The tracked report copy was restored. Result: `EV-BENCH-230`.
