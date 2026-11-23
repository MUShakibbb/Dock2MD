# Validation G ACPYPE timeout supplement: freeze (DD-453)

**Status: FROZEN 2026-10-31, before any of the 49 arm-systems was re-run (one arm-system, `208_29AK_A1J1V_arm2`, was run once into a scratch directory as a smoke test of the script and its result is not used).** The commit that adds this file is the pre-data record; the results are a later commit and must not edit this file.

## 1. Why this exists

`EV-BENCH-230`/`231` recorded 49 arm-systems as `PARAM_FAIL`, every one an ACPYPE 600 s timeout, on a host loaded by CI and other work (`EV-BENCH-231`: load average up to 12). The comparator's "no difference" between Dock2MD and template-aware preparation rests partly on those timeouts: all 9 Arm 2 against Arm 4 discordances and 8 of 9 against Arm 5 are timeouts. The smoke run shows why 600 s was too short for at least some ligands: `29AK_A1J1V` Arm 2 now parameterises successfully in 356 s on this host. This supplement asks what the comparison looks like when those parameterizations are given room to finish.

## 2. What is re-run (frozen)

Every arm-system whose recorded `param_status` is `PARAM_FAIL`, selected mechanically from the two reports:

| Tree | Arms | Count |
|---|---|---|
| `stage3_rerun_208` (`EV-BENCH-230`) | arm 1: 3, arm 2: 4, arm 3: 3 | 10 |
| `template_comparator` (`EV-BENCH-231`) | arm 2: 15, arm 4: 14, arm 5: 10 | 39 |
| Total | 21 distinct systems | **49** |

Each is re-run **once**, with the unchanged `AcpypeDispatcher` (`validation/stage3_dispatchers.py`), the same command (`acpype -i <sdf> -c bcc -a gaff2 -n <net charge> -o gmx -d`), the net charge recorded for that arm-system, on a copy of the stored arm SDF, with a **3600 s** timeout, 4 workers, in the env `dock2md-ci` (the env of the original runs). Stored arm directories are not written to. The host is shared with the CI runner, so it is not guaranteed idle: the load average at the start and end of every job is recorded.

## 3. Inputs and code (frozen)

| File | sha256 |
|---|---|
| `validation/rerun_val_g_param_timeouts.py` | `d14541c2d80d5019cf1fee70518c75f5fa074f6b7385ed4e38897bfa9e6fb45d` |
| `validation/rescore_val_g_oracle_variants.py` (for `mcnemar_exact`) | `1bef2c9abe28fceb3d34a6063faca8d45a8220816982c9f7c42aa3806805da82` |
| `validation/data/reports/val_g_oracle_rescore_dd446.json` (T2 variants, `EV-BENCH-277`) | `e690562b84a986c100ac2de296d9b5f68fb28f4b590b2279fd598e1949445ada` |
| `validation/data/reports/val_g_stage3_rerun_208_report.json` | `e32d80db9b41c17a230aa0c09f0eb3223b86b756763b7f3ed17ba2fbff381dd9` |
| `validation/data/reports/val_g_template_comparator_report.json` | `a981f04105fd0ef32e78e2d243a44af8915d80f0d97a10964c7353d0c6059c67` |
| `validation/stage3_dispatchers.py` | `ec780efb0740941a44c9f0c7f77f62355b802dd6f91389da365cc4530c898589` |

## 4. What is computed

For each re-run arm-system: `tier1_valid`, whether it timed out again, elapsed time, return code and the dispatcher's T1 audit. Then, for variants V0, V1, V2a and V2b of `EV-BENCH-277`: `P_MD = T1 and T2-variant` with **T1 replaced by the re-run outcome for the 49 arm-systems and unchanged for all others, and T2 unchanged** (the stored values of the re-score). Counts per arm and exact two-sided McNemar contrasts (Arm 2 against Arm 1 and Arm 3, n = 120; comparator Arm 2 against Arm 4 and Arm 5, n = 108), side by side with the recorded values. Descriptive only; no confirmatory α; no equivalence margin.

## 5. How each outcome will be read (fixed now)

- **Recorded results stay the results of record.** `EV-BENCH-230`/`231` are not edited; this is a labelled supplement.
- **An arm-system that now parameterises** counts as T1 valid in the supplement. **One that still times out or fails at 3600 s** is reported as a genuine ACPYPE failure of that ligand for every arm in which it occurs; it is not retried and not replaced.
- **If the comparator discordances shrink and the Arm 2 against Arm 4 / Arm 5 contrasts stay non-significant**, the sentence "no difference is detected" may drop the host-load caveat. **If a contrast becomes significant**, it is reported as measured, in whichever direction. No result is called "equivalent".
- **If the headline contrast (Arm 2 against Arm 1) changes under V0**, both the recorded and the supplement values are quoted, and the manuscript uses the recorded one for the primary and the supplement as a sensitivity result.
- **All variants are reported whatever they show.**

## 6. Not done, by design

No docking, no T2 re-evaluation, no re-run of any arm that did not time out, and no stored SDF, report or manifest is edited (DD-195, DD-199). Stripping CONECT records from the Arm 1/3 inputs and re-running is a separate, optional study and is not part of this supplement.
