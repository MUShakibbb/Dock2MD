# Dock2MD MD Subsystem — Validation Evidence

**Status: reference document, not a design decision.** This document
summarizes what has actually been verified about Dock2MD's MD module
(`DESIGN_DECISIONS.md` DD-063A–DD-070), for use as Methods/Results
support in a future software paper, for reviewer responses, and for
long-term maintenance. Its governing discipline: **distinguish what was
verified by real execution from what is designed or assumed.** A claim
appears here only if a real tool was actually run and a real number was
actually observed; where a claim is a design decision rather than an
empirical result, it is labeled as such rather than presented as
evidence.

---

## 1. Nothing mocked at the subprocess boundary

Every integration test across DD-064A through DD-070 exercises real
external tools — no test mocks `gmx`, `acpype`, `cgenff_charmm2gmx.py`,
MDAnalysis, or PLIP at the subprocess or library boundary. The
concrete real toolchain versions exercised:

| Tool | Version(s) actually used | Role |
|---|---|---|
| GROMACS | 2026.3 | `pdb2gmx`, `editconf`, `solvate`, `genion`, `grompp`, `mdrun`, `make_ndx`, `trjconv`, `sasa`, `check` |
| AmberTools | 24.8 (DD-064A manual verification), 26.0 (DD-064B) | `antechamber`, `parmchk2`, `tleap` (via ACPYPE) |
| ACPYPE | 2023.10.27 | GAFF2 parameterization wrapper |
| CGenFF (web app / program) | Force-field version 5.0 | Novel-ligand atom typing (via a real, project-owner-obtained academic license) |
| Local CHARMM36+CGenFF GROMACS port | `charmm36-feb2026_cgenff-5.0.ff` | Receptor force field for the CGenFF ecosystem |
| `cgenff_charmm2gmx` (Lemkul-Lab) | current at time of testing | Per-ligand CGenFF-to-GROMACS export |
| OpenFF Toolkit / Interchange | 0.18.1 / 0.5.3 | Research-only (DD-064B), not implemented |
| MDAnalysis | 2.10.0 (exact-pinned in `pyproject.toml`) | RMSD, RMSF, radius of gyration, trajectory prep, element guessing |
| PLIP | 3.0.0 (exact-pinned) | Per-frame protein-ligand interaction detection |

Real fixture molecules: PubChem CID 3152 (used across DD-064A,
DD-064A-R, DD-064B as the shared cross-backend comparison ligand),
donepezil (the same compound, differing only in tertiary-amine
protonation state, obtained as real `.str`/`.mol2`/`.err` output from
the live CGenFF web app for DD-064C/D). Real receptor fixtures:
`Final_receptor.pdb` (542 residues, multi-chain, DD-065–068), 3HTB / T4
lysozyme L99A/M102Q (single-chain, public domain, PDB entry 3HTB —
introduced DD-069, reused unmodified for DD-070's apo example).

---

## 2. Manual-verification-before-code discipline

Every implementation checkpoint from DD-065 onward followed the same
real-tool-by-hand-first methodology before any Dock2MD module code was
written — not a one-time practice, a repeated pattern:

- **DD-065 (`PreparationEngine`).** The complete receptor+ligand →
  merge → box → solvate → genion → `grompp` pipeline was run by hand,
  twice (once per backend, ACPYPE and CGenFF), against the real 542-
  residue receptor and a real, correctly-reconstructed docked-pose
  molecule (bond orders assigned from the CID 3152 SDF template against
  a real docked `LIG` HETATM block) — before `preparation_engine.py`,
  `topology_merge.py`, or `solvation.py` existed.
- **DD-066 (`ExecutionPolicy`).** Every real `.mdp` file the checkpoint's
  own verification script produced was validated against real `gmx
  grompp` runs made directly by that script, confirming `ExecutionPolicy`
  itself never needs to invoke GROMACS (a design conclusion tested, not
  assumed).
- **DD-067 (`SimulationEngine`).** A real short-`nsteps` EM run, a real
  NVT run, and a real convergent EM run were performed by hand against
  DD-065's own real, solvated ~104,000-atom system — this is what
  surfaced the EM-produces-no-checkpoint finding (see
  `MD_PROBLEMS_SOLVED.md`) before any stage-handoff code was written.
- **DD-068 (`AnalysisEngine`).** Manual verification against a real,
  short (21-frame) production trajectory — this is what surfaced the
  missing-`.xtc`, MDAnalysis/TPX-incompatibility, and GROMACS
  selection-language findings (see `MD_PROBLEMS_SOLVED.md`) before
  `analysis_engine.py` existed.
- **DD-070 (apo mode).** The full receptor-only pipeline (`pdb2gmx` →
  `editconf` → `solvate` → `grompp`+`genion` → `grompp` → a short real
  em/nvt/npt/production run → `make_ndx`/`trjconv` with no ligand merge
  → RMSD/RMSF/Rg via MDAnalysis) was run by hand against the real,
  already-verified 3HTB receptor before `prepare_apo` or the apo branch
  of `trajectory_preparation.prepare_trajectory` was written — then
  repeated a second time through the actual project module call chain,
  still before the corresponding production code existed.

In every one of these five instances, the manual pass either confirmed
the planned architecture needed no change, or surfaced a real problem
that changed the plan before implementation began (see
`MD_PROBLEMS_SOLVED.md` for the problems this practice found).

---

## 3. Backend-comparison methodology as a reusable evidentiary pattern

Two checkpoints (DD-064A-R, DD-064B) used the same real,
same-fixture, objective-criteria head-to-head comparison methodology
to decide between competing implementation approaches — worth naming
explicitly as a repeatable practice for future backend-adoption
decisions, not just narrating the individual outcomes:

**DD-064A-R** — the original hand-rolled `GAFF2Backend` +
`AmberToGromacsExporter` (DD-064A) vs. a thin `ACPYPEBackend` wrapper,
both run against the identical CID 3152 fixture on the same machine:

| Criterion | Original (`GAFF2Backend`) | `ACPYPEBackend` |
|---|---|---|
| Wall time | 121.4s | 74.7s |
| Code size | 310 non-blank lines, 2 files | 227 lines, 1 file (27% smaller) |
| GAFF2 version reported | same | same |
| Non-zero-penalty terms | 2 | 2 (identical) |
| Atom count | 57 | 57 (identical) |
| Net charge closure | declared charge never verified against summed output (a real DD-063B Invariant 6 gap) | measured ~0.001 AM1-BCC residual, redistributed to exact neutrality automatically |

**DD-064B** — the same fixture run a third way, through OpenFF
Toolkit/Interchange (Sage 2.2.0), for comparison against ACPYPE (not to
select a winner — both are kept as separate, explicitly scoped
ecosystems per the checkpoint's own decision):

| Criterion | ACPYPE (GAFF2) | OpenFF (SMIRNOFF/Sage) |
|---|---|---|
| Wall time (CID 3152, corrected for a charge-recomputation bug found mid-checkpoint) | 74.7s | 156.85s |
| External dependency footprint | ACPYPE CLI + AmberTools | `openff-toolkit` + `openff-interchange` + `openff-forcefields`, plus AmberTools (still required for AM1-BCC) |
| Integration decisions required | few (ACPYPE's CLI encapsulates most of them) | several (explicit `charge_from_molecules`, box-vector handling, export-method selection, provenance capture, aromaticity-model awareness) |

Both comparisons ran on the same machine, against the same fixture,
scored against criteria fixed before the comparison (not
post-hoc-justified), and both are reported with the losing approach's
real numbers included, not just the winner's.

---

## 4. Consolidated real measured numbers

### Test-suite growth across the MD implementation sequence

| Checkpoint | Tests passed | Skipped | Failed | Notes |
|---|---|---|---|---|
| DD-064A | 1,392 | 2 | 0 | First real MD code in the repository |
| DD-064A-R | 1,394 | 2 | 0 | Net +2 (7 added, 5 removed with deleted modules) |
| DD-064D | 1,394 | 2 | 0 | Net +9 from CGenFF backend, offsetting removals elsewhere |
| DD-065 | 1,408 | 2 | 0 | Net +5 (`PreparationEngine`) |
| DD-066 | 1,437 | 2 | 0 | Net +29 (`ExecutionPolicy`) |
| DD-067 | 1,449 | 2 | 0 | Net +12 (`SimulationEngine`) |
| DD-068 | 1,474 | 2 | 0 | Net +25; full run took 3,091.86s (0:51:31) |
| DD-069 | 1,503 | 2 | 0 | Net +29; full run took 3,286.79s (0:54:46) |
| DD-070 | 1,524 (combined: 1,514 first pass + 10 isolated re-verification) | 2 | 0 (after one real test-fixture regression, found and fixed pre-commit) | Net +16 |

### Real system sizes, charges, and runtimes

- Solvated system size, identical receptor/ligand, corrected coordinate
  injection: **104,410 atoms** (ACPYPE/GAFF2 path) vs. **104,413 atoms**
  (CGenFF/CHARMM36 path) — the ~3-atom difference is ordinary
  solvent-packing/`genion` random-selection variance, not a defect.
  (Before the coordinate-injection fix, the same system incorrectly
  solvated to 122,647 atoms — see `MD_PROBLEMS_SOLVED.md`.)
- Net charge closure, both real end-to-end test runs: declared and
  actual net charge both **0.0** (exact neutralization).
- DD-070's real apo-mode system: the 3HTB receptor's real, known net
  charge is **+6 e**, neutralized by **6 Cl⁻** ions (0 Na⁺) — matches
  direct `pdb2gmx` inspection performed during manual verification.
- DD-069's example runtime (`examples/protein-ligand-basic/`, 8
  threads, no GPU, shipped protocol of 20ps NVT + 20ps NPT + 50ps
  production): **~24 minutes end-to-end**; parameterization+preparation
  together under 10s; analysis ~4s; essentially all wall-clock time is
  the real GROMACS MD stages. (Measured on the example receptor without
  a C-terminal `OXT`; the example gained that atom on 2026-09-30,
  DD-283. The figures above are unchanged.)
- DD-070's example runtime (`examples/protein-only-apo/`, same
  receptor, same protocol style): real stage timings **prep 1.9s → MD
  936.1s → analysis 0.8s → manifest 0.0s**. (Measured on the receptor
  without a C-terminal `OXT`; the example gained that atom on 2026-09-30,
  DD-284. The figures are unchanged, and the analysis figures in the next
  bullet share this caveat.)
- DD-070's real analysis output: RMSD mean 0.068 nm; RMSF across 163
  residues, most mobile residue 113 at 0.092 nm; radius of gyration
  mean 1.672 nm (selection `"protein"`, since no ligand exists to
  select by default).

---

## 5. Design assumptions overturned by empirical testing

Reported honestly as real findings — a design surviving contact with
implementation is evidence, but so is one that doesn't:

- **The entire DD-064A implementation was replaced (DD-064A-R).** A
  hand-rolled GAFF2 orchestration (antechamber/parmchk2/tleap +
  a custom GROMACS exporter) was real, tested, and working — and was
  still replaced once a real head-to-head comparison showed a mature,
  peer-reviewed wrapper (ACPYPE) did the same job with identical
  chemistry, faster, in less code, and closed a real charge-integrity
  gap the original had. This is not a case of the original design
  merely being refined — DD-064A-R states explicitly that reimplementing
  orchestration a mature tool already provides was a departure from
  DD-063A's own stated philosophy, corrected once real evidence made
  that visible.
- **DD-063E's provenance design was controlled-revised under DD-067.**
  DD-063E's original architecture-freeze decision was "extend
  `RunManifest` for run-level aggregates, add a new per-compound ledger
  for detail." During DD-067, a richer "Reproducibility Package"
  design (effectively a parallel `SimulationManifest`/directory-tree
  architecture) was proposed and then explicitly rejected by the
  project owner in favor of keeping `RunManifest` as the single
  canonical provenance object — recorded as a deliberate, requested
  revision, not silent architectural drift.
- **A generalization gap surfaced only by testing against a genuinely
  different receptor (DD-069).** Every MD checkpoint from DD-065 through
  DD-068 tested exclusively against one multi-chain receptor. The
  charge-parsing regex that worked correctly for that receptor silently
  failed the moment a genuinely different, single-chain receptor was
  introduced — a real reminder that "passes every existing test" is not
  the same claim as "generalizes correctly," and that new, materially
  different fixtures are themselves a form of validation.
- **OpenFF's aromaticity-model finding (DD-064B) is descriptive, not
  corrective.** Ten aromatic/heteroaromatic ring systems were tested
  against both RDKit and OpenFF's declared aromaticity model,
  confirming a real metadata-level difference (Sage declares
  `OEAroModel_MDL` explicitly; RDKit uses its own default). This was
  confirmed to have no observable effect on actual SMIRNOFF parameter
  assignment (identical LJ parameters on chemically equivalent aromatic
  carbons) — reported as a genuine, harmless finding rather than
  smoothed over or treated as a bug.

---

## 6. `EVIDENCE_LEDGER.md` MD-subsystem entries — RESOLVED (2026-07-19, extended 2026-07-31)

**Originally an open item (as of this document's first draft):** a
case-insensitive search of `docs/EVIDENCE_LEDGER.md` for `GROMACS`,
`PreparationEngine`, `SimulationEngine`, `AnalysisEngine`,
`ParameterizationBackend`, `ExecutionPolicy`, `DD-064`, `DD-069`, and
`DD-070` returned zero matches — the ledger was compiled 2026-07-06 and
last refreshed 2026-07-11, both dates before DD-069/070 landed, and
before it was ever backfilled against DD-064A through DD-068 either.

**Resolved.** A 2026-07-19 backfill added `EVIDENCE_LEDGER.md` §24 (MD
Subsystem Evidence, `EV-MD-001` through `EV-MD-031`), covering
DD-063A-E through DD-100 — every checkpoint this document itself
summarizes now has a corresponding, independently-classified EV entry
there, each traced to a specific test/source location/measured number.
A 2026-07-31 follow-up added §25 (`EV-VALID-002` through `EV-VALID-
008`), backfilling the real, per-system validation-corpus evidence
(`docs/VALIDATION_CORPUS.md` VAL-001 through VAL-009) that this
document's own DD-063–070 architecture-level scope does not cover —
see §7 below.

---

## 7. Validation corpus: real per-system biological evidence (VAL-001–009)

This document (§1–6) validates the MD *subsystem's architecture* —
does each layer (`ParameterizationBackend` → `PreparationEngine` →
`ExecutionPolicy` → `SimulationEngine` → `AnalysisEngine`) work
correctly, in isolation and in combination, against representative
fixtures. `docs/VALIDATION_CORPUS.md` validates a different, later
question: does the complete pipeline, run against real, independently
chosen biological systems, reproduce chemistry a domain reader would
recognize as correct? Both are real evidence; neither substitutes for
the other. Full per-system detail (`docs/EVIDENCE_LEDGER.md` §25,
`EV-VALID-002` through `EV-VALID-008`; `docs/VALIDATION_CORPUS.md` §4)
is not duplicated here — this is a summary index only.

| Role | System | Real outcome |
|---|---|---|
| VAL-001 | 3HTB, apo T4 lysozyme L99A/M102Q | Real apo MD, both GROMACS and OpenMM (EV-MD-012) |
| VAL-002 | 3HTB + JZ4 complex | Real complex MD, both backends (EV-MD-011, EV-MD-016) |
| VAL-003 | 1IEP + imatinib/STI (flexible ligand) | Docking PASS (0.38 Å); real 1 ns MD; Met318 hinge H-bond 100% of frames (published Abl-kinase contact) |
| VAL-004 | 1RA2 + folic acid/FOL (charged ligand) | Docking FAIL (2.09/2.20 Å, honest negative evidence); real 1 ns MD from the crystal pose; Asp27 salt bridge 100% of frames (published DHFR catalytic contact) |
| VAL-005 | 1CIL + ETS (metalloprotein, catalytic Zn²⁺) | Docking PASS (0.47 Å); real 1 ns MD with the Zn²⁺ preserved (DD-111) — but the Zn first shell is NOT held (all three coordinating N within 2.8 Å in 5.0–61.4% of frames across three runs) and the ETS–Zn bond never forms (0.0% at 2.8 Å and 3.5 Å; closest approach 3.743 Å vs crystallographic 1.947 Å). DD-201's gate correctly refuses this system; see DD-273 |
| VAL-006 | 1HXW + ritonavir (obligate homodimer) | Docking FAIL (3.90 Å, honest negative evidence); real 1 ns MD; catalytic Asp25/Asp29 dyad 100% of frames |
| VAL-007 | 3HTB + JZ4 via a fresh CHARMM-GUI export | Two real bugs found+fixed (DD-117, DD-119→DD-123); real 1 ns CHARMM36/CGenFF MD reproduces the same cavity's known hydrophobic contacts, independently of VAL-002's GAFF2 result |
| VAL-009 | Already-docked-complex entry point | Satisfied by VAL-003's own real run (external Vina pose → `dock2md build` → `md run`, no Dock2MD-executed docking step) — no new acquisition |

**Two real, previously-undiscovered bugs were found by this validation
activity, not merely confirmed to be absent:** DD-111 (catalytic metal
ions silently stripped before MD — found via VAL-005, fixed same day)
and DD-123 (`pdb2gmx`'s automatic terminus selection colliding with an
unrelated force-field-port patch name, misdiagnosed at first as DD-119
— found via VAL-007, root-caused and fixed). Both are real defects a
purely architecture-level test (§1–6 above) could not have surfaced,
since both require a genuinely varied, real biological system to
trigger.

---

## 8. The Protocol v1 evidence archive (2026-08-06)

§7's runs are real, and every biological result in that table stands.
What they are *not* is attributable to a named protocol. They were
executed across several months, before DD-136–DD-140 froze the
simulation protocol, and nothing in those run directories records which
generation of the `.mdp` templates produced them. Re-verifying every
pre-existing run directory on this machine — 22 of them — found that
**only 2 verify as Protocol v1** (the rest: `PROTOCOL_DRIFT_DETECTED`
for the GROMACS runs, `NOT_ASSESSABLE` for the OpenMM ones, which
record no `.mdp` at all). That is not a defect in the runs, but it does
mean "1 ns MD reproduced
the published contact" and "1 ns of *Protocol v1* MD reproduced the
published contact" were being treated as the same sentence when they
are not.

Phase A re-ran the corpus under the frozen protocol to close that gap.
The result is a declared archive, and the distinction between it and
§7 is deliberate: §7 is biological evidence, §8 is protocol
attribution, and neither implies the other.

| System | Run | Verdict |
|---|---|---|
| VAL-003 (1IEP/STI) | `experiments/VAL-003_1IEP/run_output_v1` | `PROTOCOL_V1_VERIFIED` |
| VAL-004 (1RA2/FOL) | `experiments/VAL-004_1RA2/run_output_v1` | `PROTOCOL_V1_VERIFIED` |
| VAL-005 (1CIL/ETS) | `experiments/VAL-005_1CIL/run_output_v1` | `PROTOCOL_V1_VERIFIED` |
| VAL-010 (4EY7/E20) | `experiments/VAL-010_4EY7/run_output_v1` | `PROTOCOL_V1_VERIFIED` |
| VAL-012 (1FKB/RAP) | `experiments/VAL-012_1FKB/run_output_v1` | `PROTOCOL_V1_VERIFIED` |

Membership is declared in `validation/protocol_v1_archive.yaml` and
enforced by `validation/archive_protocol_v1.py`, which refuses to emit
the archive unless every member verifies. The verdicts are not
transcribed claims: each is produced by regenerating that run's `.mdp`
files from its own recorded configuration and comparing bytes
(`validation/protocol_identity.py`), so this table can be rebuilt from
the evidence rather than trusted.

**The archive is a statement about protocol, and about nothing else.**
It does not assert that a member's science is sound. VAL-012 is a
member while carrying DD-152's stereo-loss defect under `open_defects`
in `validation/corpus.yaml`: the protocol it ran was v1, and the ligand
it ran on was chemically wrong. Both are true simultaneously, and an
archive unable to say so would be forced to either hide the defect or
discard a valid protocol result.

One system is excluded, in writing rather than by omission:

* **VAL-011 (1OYT/FSN)** — never reached MD. `pdb2gmx` refuses the
  deposit on a missing ARG side-chain atom (`REMARK 470`), correctly.
  The completion-strategy question that raises is DD-154
  `[INVESTIGATION]`, which selects no strategy; the same investigation
  found that the *opposite* incompleteness (`REMARK 465`, missing whole
  residues) is repaired silently by `pdb2gmx` into a 5.2×-stretched
  peptide bond, making the loud refusal the only thing currently
  preventing a silent error in that structure.

**VAL-010 (4EY7/E20) was the second exclusion and is now a member.** It
is worth recording why, because the sequence is the argument for the
gate's design. Its first attempt was blocked by a real Dock2MD defect
(fixed in `1acc1e5`): the DD-109 qualified selector
`CHAIN:RESNAME:RESNUM` was accepted by the interface but never parsed,
so `ligand.resname: "A:E20:604"` matched nothing and RDKit crashed
several frames from the cause. The re-run then produced the situation
that forced this archive to check completion separately from identity —
mid-run, holding only `em.mdp` and `nvt.mdp`, it returned
`PROTOCOL_V1_VERIFIED`. That is the right answer to
`protocol_identity.py`'s question (absent stages do not block a verdict,
since a run may legitimately stop after NPT) and the wrong basis for
archiving, so a member must additionally have reached the end of
production. It reached it at 06:59 on 2026-08-06 and was promoted then.

**Receptor chain gaps (recorded 2026-10-02, DD-154 addendum, DD-311).**
The VAL-010 run in this archive was prepared with two bridged
`REMARK 465` gaps in chain A (PRO 258 to ASN 265, ASP 494 to PRO 498):
`pdb2gmx` joined each with a peptide bond 0.711 and 0.405 nm long at
step 0. Archive membership is unaffected, since it attests the `.mdp`
protocol and says nothing about the receptor, and the run is not edited.
But global protein observables from this run (RMSD, RMSF, radius of
gyration, PCA, DCCM) must not be cited until re-measured with the loops
modelled; ligand-contact observables are expected to be affected only
weakly (the gaps are 2.3 to 3.1 nm from the ligand) and that expectation
has not been measured either.

The remaining exclusion carries a reason in the manifest because the
gate refuses an unaccounted-for run outright — a run present on disk and
mentioned nowhere fails the archive rather than being quietly skipped.
That is the
one property `protocol_identity.py` cannot provide on its own: it
verifies the paths it is given, so an inconvenient run can be omitted
from a command line without any trace, and the archive would then make a
narrower claim than it appears to.

---

## Evidence trail

This document synthesizes `docs/DESIGN_DECISIONS.md` DD-063A through
DD-070 in full, with particular reliance on the real numbers and real
tool-execution details recorded in DD-064A, DD-064A-R, DD-064B,
DD-064C, DD-064D, DD-065, DD-066, DD-067, DD-068, DD-069, and DD-070.
§7 additionally synthesizes `docs/VALIDATION_CORPUS.md` (VAL-001–009)
and `docs/EVIDENCE_LEDGER.md` §25 (`EV-VALID-001`–`008`). §8 is
generated evidence rather than synthesized: its verdicts come from
`validation/archive_protocol_v1.py` reading
`validation/protocol_v1_archive.yaml`, and can be regenerated by
running it. See
`docs/MD_PROBLEMS_SOLVED.md` for the specific defects this validation
activity found and fixed, and `docs/MD_ARCHITECTURE.md` for the
architecture these numbers validate.
