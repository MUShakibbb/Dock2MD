# Validation G — template-aware comparator: freeze

**Status: frozen before execution.** This document, the driver
`validation/val_g_template_comparator.py` and the hashes in
`validation/data/manifests/val_g_template_comparator_freeze.json` are merged to
`main` before any cohort system is run. No arm has been executed on any of the
120 cohort systems while this was written. The only real-tool run so far is the
off-cohort mechanics check in §7.

## 1. Question

`EV-BENCH-230` showed Dock2MD's CCD-authoritative ligand (Arm 2) giving an
MD-valid ligand in 103/120 systems against 49/120 for Open Babel perceiving
chemistry from coordinates (Arm 1). Its boundary, in `PUBLICATION_SCOPE.md` (moved out of this repository 2026-10-01; recover with `git show 0e6c22c:docs/PUBLICATION_SCOPE.md`), is
that the comparator is **template-free**. A reviewer will ask the obvious
question: does Dock2MD beat a competent practitioner who *also* uses the CCD
template? This study answers it on the same inputs. It is the fair-comparator
work the 2026-09-08 audit asked for (Phase 3/4), which `EV-BENCH-216` specified
but never ran.

## 2. Arms

All arms start from the same crystal heavy-atom coordinates. They then use the
**unchanged** Stage 3 Meeko → Vina → ACPYPE (T1) → Tier 2 oracle (T2) → EM (T3)
steps and dispatchers.

| Arm | What it is | Recipe |
|---|---|---|
| **Arm 2** | Dock2MD, CCD-authoritative (re-executed) | `Stage3ExecutionEngine._dispatch_arm2`, unchanged: coordinate transfer onto the CCD graph with DD-242's stereo gate; ACPYPE net charge from the CCD |
| **Arm 4** | RDKit template recipe | The crystal ligand reduced to coordinates + connectivity (all bonds single; no aromaticity, charges, explicit H or stereo tags). Then `AllChem.AssignBondOrdersFromTemplate(RemoveHs(CCD ideal), probe)`, `AssignStereochemistryFrom3D`, `AddHs(addCoords=True)`. ACPYPE net charge = the result's formal charge |
| **Arm 5** | Open Babel `-h`, pinned | `obabel -ipdb crystal_ligand.pdb -osdf -O … -h`, on the same file Arm 1 read, **Open Babel 3.2.1**. No pH model. ACPYPE net charge = the result's formal charge |

Arm 2 is re-executed in the same invocation rather than read from
`EV-BENCH-230`. ACPYPE's 600 s timeout fires under host load (every run-to-run
difference in `EV-BENCH-230` was one), and re-execution makes that noise fall
on all three arms together.

Arm 4 is the principal comparator: it is what "use the CCD template" means in
practice. Arm 5 is the audit's second request. It differs from Arm 1 only in
the hydrogen model (`-h` rather than `-p 7.4`), so it tests whether Arm 1's
deficit is Open Babel's pH model or its coordinate-based perception.

## 3. Cohort and inputs

- **Cohort:** the frozen Stage 3 120 (`validation/data/manifests/val_g_stage3.yaml`,
  sha256 `87740c5f…`).
- **Inputs, byte-identical to `EV-BENCH-230`:** each system's
  `common/crystal_ligand.{sdf,pdb}`, `common/<CCD>_ideal.sdf` and
  `common/receptor.pdbqt` from
  `D:/Research_works/Dock2MD/validation_g/stage3_rerun_208/runs/`. Nothing is
  re-fetched or re-extracted, so a later CCD revision cannot enter.
- **Evaluable set:** the systems with a prepared receptor in that directory.
  These are `EV-BENCH-230`'s E, **108** systems. The other 12 are not valid in
  every arm by construction (the 5 extraction and 7 receptor-step exclusions).
  Both denominators are reported; the paired tests are identical on either.

## 4. Endpoints and analysis (pre-specified)

**Primary.** P_MD = T1 ∧ T2, as in `BENCHMARK_DESIGN.md` §13.5.1, with the same
oracle. There are two primary contrasts:

1. **Arm 2 vs Arm 4**
2. **Arm 2 vs Arm 5**

Each is tested with the harness's `compute_mcnemar_paired_test`, the same
function and continuity correction as `EV-BENCH-230`, two-sided, at
**Bonferroni α = 0.025** per contrast.

**Key secondary: silent chemical errors.** Count `PARAM_CORRUPT` per arm (T1
passes, T2 fails: a topology produced at exit 0 that does not match the CCD
chemistry), and list each one with the oracle's reason. This is descriptive,
with no test.

**Secondary.** Two further outcomes:

- **P_rank**, Arm 2 vs Arm 4 and Arm 2 vs Arm 5, McNemar at α = 0.05. This is
  the endpoint where `EV-BENCH-230` found Arm 2 at a small, significant
  disadvantage to Arm 1. Arm 4 carries CCD chemistry by a different route, so
  it shows whether that disadvantage belongs to the chemistry or to Arm 2's
  construction.
- **P_samp.**

**Descriptive only.**

- The per-stratum P_MD.
- The status counts.
- T3 (EM) as a supplementary endpoint.
- Arm 4's heavy-atom coordinate identity against the crystal (expected
  0.000 Å).
- Arm 2 reproducibility: re-executed Arm 2 against `EV-BENCH-230`'s recorded
  Arm 2, per system. Every difference is listed with its cause.

`PARAM_FAIL` from an ACPYPE timeout is not a chemistry outcome. It is counted
as recorded and identified in the report, never re-scored.

## 5. Interpretation, fixed now

The manuscript row changes according to the primary Arm 2 vs Arm 4 result:

- **Not significant.** Dock2MD's CCD pathway is **equivalent in MD validity to
  the practitioner template recipe**. The advantage in `EV-BENCH-230` is the use
  of the template, which Dock2MD automates, checks and refuses on. The claim
  becomes "automates and safeguards what a careful practitioner does", not
  "beats template-aware preparation". Differences in silent errors are
  reported beside it.
- **Arm 2 significantly better.** An advantage over template-aware preparation
  may be claimed, bounded to this cohort and this recipe.
- **Arm 4 significantly better.** Report it as a finding against Dock2MD, name
  the systems, and do not bury it.

Arm 5 is interpreted the same way against Arm 2, and against Arm 1's
`EV-BENCH-230` rate descriptively.

## 6. Execution

- **Authorisation.** The run needs `--authorized` and
  `DOCK2MD_VALG_COMPARATOR_AUTHORIZED=1`. The driver refuses otherwise. It
  also refuses unless `obabel -V` reports **3.2.1**.
- **Environment.** The `dock2md` conda env with `PYTHONNOUSERSITE=1`,
  `PYTHONPATH` set to the merge commit's worktree, and GROMACS 2026.3. Each
  system resumes from its own `comparator_result.json`.
- **Toolchain probe.** The #208 run's `pin_tools.py` probe is recorded before
  and after the run. Any difference in a pinned tool invalidates the run.
- **Stopping.** Only invalidation stops the run: a toolchain change, a crash
  that corrupts a record, or evidence that an input was not the frozen one.
  There is **no result-based stopping** and no interim look at the contrasts.
- **Output.** `D:/Research_works/Dock2MD/validation_g/template_comparator/`, with
  the report copied to `validation/data/reports/` in the results PR.

## 7. Off-cohort mechanics check (done before this freeze)

The driver ran end to end with real tools on two Validation G Stage 2 systems
that are **not** in the Stage 3 120: 10BT/A1C4R and 10QV/SWF (one
stereocentre). Their inputs were built with the harness's own fetch and
extraction functions. All three arms reached `VALID` with net charge 0, and
Arm 4's heavy-atom coordinate delta was 0.0 Å. `obabel -V` reported 3.2.1.
Per-arm times were 11–48 s. Neither system is evidence for the study.

## 8. Code identity

The frozen Stage 3 files differ from `EV-BENCH-230`'s pins only by #212
(`2dbc0ea`), which adds per-arm wall-clock timing and changes no dispatch or
oracle logic. The package source differs from `1dc279a` only in
`cli/md.py`, `openmm_backend.py` and `rdock_runner.py` (#213, text encoding),
none of which is on Validation G's code path. The hashes of every file this run
depends on are in `val_g_template_comparator_freeze.json`.
