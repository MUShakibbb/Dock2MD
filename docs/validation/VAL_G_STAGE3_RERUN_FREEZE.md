# Validation G Stage 3 — corrected re-run: pre-execution freeze

*Frozen 2026-09-24, before any re-run system is executed. Decision:
DD-244. Defect: issue #196. Run being corrected: `EV-BENCH-221` / DD-239.
The owner authorised Gate 6 for this re-run on 2026-09-24, on three
conditions: pin the toolchain, freeze the residual-exclusion rule now, and
report the secondary endpoint. This document and
`validation/data/manifests/val_g_stage3_rerun_dd244_freeze.json` are how
those conditions are met. Neither may be edited after execution starts. Any
later change is a dated addendum below the line at the end.*

## 1. What changes, and what does not

Only one thing changes between the runs. The shared receptor step now
passes Meeko the DD-121 altloc (PR #198), and it records Meeko's own output
when it fails.

The following are unchanged:

- the cohort (`val_g_stage3.yaml`, SHA-256 `87740c5f…`, N = 120);
- the exclusions file (`89d4ce2b…`);
- the three arm definitions;
- the endpoints, the statistical tests and the Bonferroni α (0.025);
- the Vina settings (seed 20260916, cpu 8, exhaustiveness 8);
- every structure input. The mmCIF and CCD files are the original run's
  caches, with byte-identity verified and a per-file SHA-256 in the freeze
  JSON. No file is re-fetched, so revisions to PDB entries since
  2026-09-17 cannot enter.

## 2. Toolchain, pinned before the run

The freeze JSON records, for every tool the dispatchers resolve on the run
`PATH`, the path, the reported version and the SHA-256:

| Tool | Version |
|---|---|
| Open Babel (CLI and library) | **3.2.1** (PyPI) |
| AutoDock Vina | 1.2.5 |
| Meeko | 0.7.1 |
| ACPYPE | 2023.10.27 |
| AmberTools | 24.8 (`cuda_None_nompi_py312h3d27ab6_102`) |
| RDKit | 2025.09.5 |
| GROMACS | 2026.3, mixed precision, AVX2_256 |
| Python | 3.12.13 |

The same probe runs again when the re-run finishes. If any path, version
or hash differs, the run is **invalid**. It is not "mostly valid".

The original run recorded none of this. Section 5.4 states how that gap is
handled.

## 3. Denominators and the residual-exclusion rule

### 3.1 The primary analysis is unchanged

The primary endpoint (P_MD = T1 ∧ T2) is computed over **all 120**
systems, exactly as pre-registered. A system that does not reach the
chemistry comparison counts as not valid in every arm, which is the
original harness's own convention. This is the number that supersedes
`EV-BENCH-221`.

### 3.2 A declared companion: the shared-step-evaluable set E

Some failures happen before any arm-specific step. These affect all three
arms identically and carry no information about the arms. E is defined
mechanically, from the re-run's own records. A system is **outside E**
exactly when all three arms carry `TOOL_LIMIT` with the identical `detail`,
and that detail begins with one of these shared-step messages:

- `Failed to retrieve mmCIF coordinates`
- `Failed to resolve CCD ideal template`
- `Failed to extract crystallographic ligand`
- `Receptor preparation failed`

Every other system is in E. That includes every **arm-specific** failure
(`PARAM_FAIL`, `PARAM_CORRUPT`, an arm-level `TOOL_LIMIT` such as a Meeko
ligand atom drop, or a crash inside one arm). Those stay in the denominator
as failures of the arm they happened in, and are **never excluded**.

The report gives P_MD, the McNemar tests and the stratum breakdown on
**both** the 120 and E. The 120 is labelled primary.

### 3.3 The expected size of E is a prediction, not a target

The residual set is predicted to be about 11 systems:

- the 7 Meeko receptor refusals the fix does not address (2 need
  per-residue altlocs, 2 HIS tautomer ties, 2 template failures, 1 unknown
  residue);
- the 4 original ligand-extraction failures.

The actual count is whatever the rule in §3.2 produces. Whether it matches
the prediction or not, the rule does not change. Both numbers are reported.

### 3.4 Every excluded system is listed with a cause, assigned mechanically

For each system outside E, the report lists the tool's recorded output
verbatim and a cause category. The category is the **first** of these
rules that matches the recorded output:

1. `MMCIF_OR_CCD_RETRIEVAL`: the detail begins with `Failed to retrieve` or
   `Failed to resolve`.
2. `LIGAND_EXTRACTION`: `Failed to extract crystallographic ligand`.
3. `HIS_TAUTOMER_TIE`: `HIE`, `HID` and `HIP` all appear in one line of the
   output.
4. `ALTLOC_PER_RESIDUE`: the output contains `wanted_altloc` or
   `alternate location`.
5. `UNKNOWN_RESIDUE`: `unknown residues` or `chemical templates`.
6. `TEMPLATE_MATCH`: `Template matching failed`. It comes after the fatal
   errors above because Meeko also prints it as a warning ("Ignored due to
   allow_bad_res") on receptors that fail for another reason.
7. `OTHER`: anything else, quoted verbatim.

The `TOOL_LIMIT` bucket is **re-derived** from the re-run in this way. The
original run's classifications are not carried over.

## 4. What the report must contain

1. **Every endpoint the pre-registration names**, on the 120 and on E:
   - P_MD, and the supplementary P_MD+EM;
   - P_samp and **P_rank**;
   - the continuous RMSD shifts.
2. **P_rank discussed in the text, whichever way it goes.** In
   `EV-BENCH-221` it went against Arm 2: 17.5% vs 12.5%, p = 0.041.
3. **The full outcome breakdown per arm**: `VALID`, `PARAM_FAIL`,
   `PARAM_CORRUPT` and `TOOL_LIMIT`, not only the rates.
4. **The sensitivity comparison.** Beside the new result, show
   `EV-BENCH-221` as executed, restricted to its 40 shared-step-evaluable
   systems. Label it: *"original run, defective receptor step (DD-244);
   40/120 reached the comparison"*.
5. **The pinned toolchain** (§2), and the before/after probe comparison.

## 5. Consistency checks, declared now

### 5.1 Run-to-run reproducibility on the common systems

For each system in E of both runs (expected: the original 40), compare the
arm verdicts, `formal_charge_assigned`, best and top RMSD, and the Tier 2
result. Every inconsistency is reported as a reproducibility finding. None
is resolved by choosing a run.

### 5.2 Arm 1 ligand identity, which tests the unrecorded Open Babel build

For those same systems, compare each Arm 1 `ligand_arm1.sdf` with the
original. The comparison excludes Open Babel's header line, which carries a
timestamp. Identical bodies support, without proving, that the original ran
the same Open Babel build. Any difference is reported as build or version
dependence, in the sense of `EV-UOX-007`. Either way, the original's Arm 1
silent-error count is quoted with that caveat.

### 5.3 Coordinate identity

The §13.3 invariant (arm coordinates identical to ≤ 10⁻⁴ Å) is re-verified
on every system in E.

### 5.4 Stopping

There is no result-based stopping. Only an invalidation listed in the
freeze JSON stops the run: a toolchain change, an input-hash mismatch, or a
harness crash. A restart after a crash reuses the same output directory,
because the driver resumes from its per-system records, and the restart is
recorded.

## 6. Where things go

- **Runs:** `D:/Research_works/Dock2MD/validation_g/stage3_rerun_dd244/runs/`.
  The directory must not exist at start, because the driver would otherwise
  reload stale per-system results.
- **Reports:** `validation/data/reports/val_g_stage3_rerun_dd244_report.{yaml,json}`.
  The driver's automatic copy onto the tracked `val_g_stage3_report.*` is
  reverted, so the `EV-BENCH-221` record stays as executed.
- **Ledger:** a new `EV-BENCH` entry superseding `EV-BENCH-221`, written
  from the report under these rules.

---

*Addenda (dated, after execution starts) go below this line.*

### Addendum 1 (2026-09-26): one restart, as §5.4 provides

The run was killed at the system level at about 23:09 (+06) on 2026-09-24, with 70/120 systems checkpointed. There was no traceback, and the wrapper never printed its `end` line. On the owner's decision it was restarted at 17:28 (+06) on 2026-09-26, from the same frozen worktree (`b21add3`, clean) into the same output directory. The toolchain probe taken before the restart matched the pre-run probe on all 47 keys. The one interrupted system, 9HWT_A1IX4, left partial artifacts and no `triad_result.json`; it was moved aside unmodified and re-executed fresh. The run ended at 20:58 (+06) with exit 0. The post-run probe matched once the driver's report copy was restored (§6). Full record: `D:/Research_works/Dock2MD/validation_g/stage3_rerun_dd244/RESTARTS.md`. Result: `EV-BENCH-229`.
