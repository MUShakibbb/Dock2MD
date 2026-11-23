# Validation G oracle re-score: freeze (DD-446, DD-447)

**Status: FROZEN 2026-10-31, before any variant was computed on the stored arm outputs.** The commit that adds this file is the pre-data record; the results are a later commit that must not edit this file.

## 1. Why this exists

`docs/BENCHMARK_DESIGN.md` §13.5 (lines 2403-2404) says the Tier-2 target charge is both the CCD's and the pH 7.4 state. The executed oracle follows only the CCD half (DD-446). The cohort's pH 7.4 labels have two defects (DD-447). The stored verdicts of `EV-BENCH-230` and `EV-BENCH-231` are not changed by anything here: they stay the results of record. This study asks what the same stored outputs say when the second half of the specification is applied or the charge is set aside. It is a **disclosed deviation analysis**, not a replacement of the primary endpoint.

What was already known when this was written, so a reader can judge independence: the net charges of the stored SDFs of arms 1, 2 and 3 in the `stage3_rerun_dd244` tree (Arm 2 always 0; Arm 1 equal to Arm 3, ionised in 37 of 88); the CCD net charge of every reference (0, except `8K5J_AVJ` +1); the manifest labels of every system; and the `EV-BENCH-230`/`231`/`232` text. **No V1, V2a or V2b outcome of any arm had been computed.** Gate 0 (V0 against the recorded verdicts) was run once, on arms 1-3 of the 208 tree: 108 of 108 agree per arm.

## 2. Inputs (frozen)

| Input | Role | sha256 |
|---|---|---|
| `validation/data/manifests/val_g_stage3.yaml` | cohort, strata, `properties.formal_charge`, CCD hashes | `87740c5f5c9c8dc3a94f17fc63a30161f4b0160540796c5666d894db800fd830` |
| `validation/data/reports/val_g_stage3_rerun_208_report.json` | recorded verdicts, arms 1-3 (`EV-BENCH-230`) | `e32d80db9b41c17a230aa0c09f0eb3223b86b756763b7f3ed17ba2fbff381dd9` |
| `validation/data/reports/val_g_template_comparator_report.json` | recorded verdicts, arms 2, 4, 5 (`EV-BENCH-231`) | `a981f04105fd0ef32e78e2d243a44af8915d80f0d97a10964c7353d0c6059c67` |
| `validation/stage3_execution_harness.py` | the executed oracle (not edited) | `7dfd2f5725abfca7f2151053540ea1ffada2784b00675d65c36d5bf6a3135cae` |
| `validation/rescore_val_g_oracle_variants.py` | the re-score | `1bef2c9abe28fceb3d34a6063faca8d45a8220816982c9f7c42aa3806805da82` |
| `tests/unit/test_val_g_oracle_rescore.py` | pins what each variant means | `4973ab431bc2f2e10ac1a648c754fd818fb90bc4cf0d9be0402a585a2136904e` |

Stored arm outputs: `D:/Research_works/Dock2MD/validation_g/stage3_rerun_208/runs/<system>/{arm1,arm2,arm3}/ligand_armN.sdf` and `.../template_comparator/runs/<system>/{arm2,arm4,arm5}/ligand_armN.sdf`. The CCD reference of a system is `.../stage3_rerun_208/runs/<system>/common/<CCD>_ideal.sdf`, checked against the manifest's `provenance.ccd_sha256`; a mismatch is reported, not repaired. `template_comparator` has no `common/` folder, so its systems use the 208 reference.

## 3. Gate 0

Before any variant is reported, V0 recomputed from the stored SDFs must equal the recorded `tier2_faithful` for every scored arm-system. The script aborts otherwise (`GATE 0 FAILED`) and nothing is written. If it aborts, the stored SDF is not the molecule the oracle saw, and the study stops with that as the finding.

## 4. Variants

All variants are scored on the same molecules. `P_MD(variant)` is `T1 and variant`, with `T1` taken from the recorded `tier1_feasible`; a `TOOL_LIMIT` arm-system has no SDF and counts as invalid.

- **V0** — the executed oracle, unchanged. The primary of record. Disclosed as the executed half of a self-contradictory specification.
- **V1** — protonation-insensitive. The executed oracle with step 4 (per-atom formal charge) switched off and nothing else changed: heavy-atom composition, connectivity, bond orders and stereochemistry at the reference centres. Hydrogens are removed by the oracle, so H counts do not enter. It is built from the harness source with exactly one asserted replacement, so steps 1-3 and 5 are the executed code. It answers: did any arm produce a wrong heavy-atom graph? Charged groups drawn in a different resonance form can still differ at step 3; every V1 failure is listed with its reason and not collapsed.
- **V2a** — V1 and the arm's net formal charge equals the frozen manifest `properties.formal_charge` (the cohort's own pH 7.4 target, computed before any data by `compute_physiological_formal_charge`).
- **V2b** — as V2a with exactly the corrections of DD-447 and no others: `9JVI_A1EDG`, `9JR6_A1L38`, `9JW4_A1EDH` (neutral nitro compounds labelled +1) and `8K5J_AVJ` (a betaine labelled +1 by the early return) to a target of 0.

No new SMARTS, pKa rule or external ionisation predictor is introduced. The amine, amidine, guanidine, phosphate and tetrazole gaps of the frozen rule are **not** corrected and are stated as a limitation of any pH 7.4 reading. `obabel -p 7.4` is itself a SMARTS pKa model, so a hand-written target would be nearly circular in Arm 1's favour.

## 5. Analysis rules

1. **Unit and denominators.** Per arm-system, reported at n = 120 (every cohort system, `TOOL_LIMIT` invalid) and at E = 108 (systems with an Arm 1 verdict), for arms 1-3; n = 108 for the template-comparator arms.
2. **Contrasts, descriptive only.** Exact two-sided McNemar on `P_MD(variant)`: Arm 2 against Arm 1 and against Arm 3 (n = 120 and E = 108); comparator Arm 2 against Arm 4 and Arm 5 (n = 108). No contrast is tested against a confirmatory α, because none of these variants is a pre-specified primary. Arm 3 repeats Arm 1 (same Open Babel call on the same input, coordinate delta 0): it is reported as redundant and is not a second confirmation.
3. **Timeouts.** Recorded outcomes stand: an ACPYPE 600 s timeout is `PARAM_FAIL` and invalid, as in `EV-BENCH-230`/`231`. Separately, `t2_only_all_stored` reports each variant over every stored SDF whatever `T1` was (valid because `T1` is unchanged). Any analysis restricted to pairs where neither arm timed out is post hoc and is labelled so.
4. **Strata.** P_MD per stratum for arms 1 and 2 under every variant.
5. **Every variant is reported whatever it shows.** No variant is promoted to primary and none is dropped. The output is `validation/data/reports/val_g_oracle_rescore_dd446.json`, with the script and input hashes inside it.
6. **Net versus per-atom.** V2 is net-charge only, so a zwitterion with the right net charge passes trivially; this is stated wherever V2 is quoted.

## 6. How each outcome will be read (fixed now)

- **V1 removes Arm 1's advantage gap** (Arm 2 against Arm 1 not different at exact p < 0.05): the manuscript may not claim that Dock2MD preserves heavy-atom chemistry better than conventional preparation. It reports `103/120 against 49/120` only as "agreement with the CCD reference protonation state", and names the residual bond-order or stereo failures from the V1 list.
- **V1 leaves a difference** (p < 0.05 for Arm 2): the residual is a heavy-atom-graph difference. It is reported with its systems and reasons, separately from the charge differences, and not merged into one number.
- **V2a or V2b counts Arm 2's neutral acids and amines as wrong**: the manuscript states plainly that Dock2MD reproduces the reference's protonation state and assigns no pH-dependent ionisation (DN-002), and that the S4 stratum's apparent gain is a consequence of the reference choice. The `EV-BENCH-231` equivalence of Arm 2 with template-aware preparation is read under V1 and V2 as well, and does not depend on this choice unless the contrast changes.
- **V2a and V2b disagree**: both are reported with the four corrected systems named; neither replaces the other.
- **Whatever the result**, the abstract and the Limitations state which of these readings was applied. V0 numbers are never quoted without their reference-state label.

## 7. Not done, by design

No arm is re-run. No stored SDF, report, manifest or reference is edited (DD-195, DD-199). The harness is untouched because the template-comparator freeze pins its hash. The timed-out systems are not re-executed here; that is a separate decision (an idle-host re-run of the 39 comparator timeouts).
