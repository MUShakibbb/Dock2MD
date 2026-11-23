# Redocking re-measurement protocol — 2026-11-07

Pre-specified protocol for a re-measurement of `dock2md validate-docking`
(redocking, symmetry-corrected RMSD since DD-214) on the Dock2MD validation
corpus. This file is written and committed **before any docking run of this
study is executed**; the commit timestamp is the pre-registration record, and
every output directory of the study carries the commit SHA.

It exists because the evidence currently on record for the redocking
capability, `EV-BENCH-284`, is five stored Vina reports on four systems, all
produced before DD-214 wired symmetry-corrected RMSD in, carrying neither
`raw_rmsd` nor `rmsd_basis`, with one run per system, no recorded seed and no
pass rate. That is not a measurement of the capability; it is a set of
anecdotes. Nothing in this protocol changes, deletes or re-interprets those
stored reports — they stay as they are, and this study is a separate,
superseding measurement on one named tree.

## 0. Tree, environment and engine

- Source tree measured: worktree
  `/home/mushakibbb/Gromacs/claude/.claude/worktrees/agent-aca038840c9cc9bc5`,
  branched from `origin/main` at `225c1409b85c73f50c0a9babaf1bfdaedd55ba0a`.
  The study report states the SHA of the commit the runs were executed from
  and prints `dock2md.__file__` to prove which `src/` was imported.
- Package: `dock2md` 0.5.0, invoked as `python -m dock2md` only. The form
  `python -c "from dock2md.cli import main; main()"` is never used: it
  discards the return value, so a failing run reports success.
- Environment: `PYTHONNOUSERSITE=1`,
  `PYTHONPATH=<worktree>/src`, interpreter
  `/home/mushakibbb/miniconda3/envs/dock2md/bin/python`.
- Engine: AutoDock Vina **1.2.5** (`/usr/bin/vina`). Note for the record:
  `/home/mushakibbb/miniconda3/envs/dock2md/bin/vina` is a **broken symlink**
  on this machine (it points at a non-existent
  `.../envs/YOUR_OTHER_ENV/bin/vina`), so the working binary on `PATH` is the
  system one. This is a machine-environment defect, not a package defect, and
  it is recorded here so the engine provenance of the study is unambiguous.
- Supporting libraries: RDKit 2026.03.6, spyrmsd 0.9.0, Meeko 0.7.1,
  Open Babel 3.1.0.
- Threads: `--cpu 8` passed to the engine on every run. This is a
  machine-specific throttle and is never written into package code, shipped
  YAML or documentation.
- Figures are skipped (`--no-figure`) and per-pose complexes are not retained
  (`--keep-pose-complexes` is not passed), because the output volume, not the
  pictures, is the constraint on the destination filesystem.
- Heavy outputs are written under
  `/mnt/d/Research_works/Dock2MD/Claude/redocking_rerun_2026-11-07/`. Only
  small summary tables are copied into `docs/validation/`.

## 1. Systems in scope, and the denominator

The corpus is read from `validation/corpus.yaml` and the per-system
`assets.yaml` manifests, which are authoritative over any prose. A system is
in scope only if a holo complex structure (protein plus the ligand in its
crystallographic pose) and a wwPDB-CCD ideal SDF for that ligand both exist
on disk. No input is constructed, completed or substituted to bring a system
into scope.

### In scope

| Run id | Corpus id | PDB | CCD | Complex input | Reference ligand | Stratum |
|---|---|---|---|---|---|---|
| R1 | VAL-002 | 3HTB | JZ4 | `validation/systems/VAL-002_3HTB_JZ4/inputs/complex_generic.pdb` | `validation/systems/VAL-002_3HTB_JZ4/reference/JZ4_ideal.sdf` | primary; **positive control** |
| R2 | VAL-003 | 1IEP | STI | `experiments/VAL-003_1IEP/complex_chainA.pdb` | `experiments/VAL-003_1IEP/STI_ideal.sdf` | primary (untracked input, see below) |
| R3 | VAL-004 | 1RA2 | FOL | `validation/systems/VAL-004_1RA2_FOL/inputs/complex_generic.pdb` | `.../reference/FOL_ideal.sdf` | primary |
| R4 | VAL-005 | 1CIL | ETS | `validation/systems/VAL-005_1CIL_ETS/inputs/complex_generic.pdb` | `.../reference/ETS_ideal.sdf` | primary; metal stratum (Zn) |
| R5 | VAL-006 | 1HXW | RIT | `validation/systems/VAL-006_1HXW_RIT/inputs/complex_generic.pdb` | `.../reference/RIT_ideal.sdf` | primary |
| R6 | VAL-010 | 4EY7 | E20 | `validation/systems/VAL-010_4EY7_E20/inputs/complex_generic.pdb` | `.../reference/E20_ideal.sdf` | primary |
| R7 | VAL-012 | 1FKB | RAP | `validation/systems/VAL-012_1FKB_RAP/inputs/complex_generic.pdb` | `.../reference/RAP_ideal.sdf` | primary |
| R8 | VAL-013 | 1MRQ | STR | `validation/systems/VAL-013_1MRQ_STR/inputs/complex_generic.pdb` | `.../reference/STR_ideal.sdf` | primary; cofactor stratum (NADP(H) stripped) |
| R9 | VAL-015 | 3HTB (PDB-REDO) | JZ4 | `validation/systems/VAL-015_3HTB_REDO/inputs/complex_generic.pdb` | `.../reference/JZ4_ideal.sdf` | **preparation sub-study**, not in the denominator |
| R10 | VAL-011 | 1OYT | FSN | `validation/systems/VAL-011_1OYT_FSN/inputs/complex_generic.pdb` | `.../reference/FSN_ideal.sdf` | **candidate stratum**, not in the denominator |

R2's inputs live in an experiment directory rather than in
`validation/systems/`, so they carry no checksum in an asset manifest. They
are read-only here; nothing in `experiments/` is written, edited or
regenerated by this study. The weaker provenance of R2's input is reported
with its result.

### Denominator

The primary denominator is **8 distinct protein–ligand pairs**: R1, R2, R3,
R4, R5, R6, R7, R8. VAL-002 and VAL-015 are the same pair (T4 lysozyme
L99A/M102Q + JZ4) arriving through two refinements of 3HTB, so VAL-015 is
reported as a preparation-sensitivity pair with VAL-002 and never counted as
an independent trial. VAL-011 is `status: candidate` in the corpus and is
reported as a declared stratum outside the denominator. Pooled rates are
always reported with the per-system table, never alone.

### Out of scope, with the reason

| Corpus id | Reason |
|---|---|
| VAL-001 | Apo T4 lysozyme. No ligand, so nothing to redock. |
| VAL-007 | CHARMM-GUI export; the surviving artifacts are MD inputs and outputs only. No holo complex PDB and no ligand reference exist on either tree, so the third JZ4 variant cannot be run. Searched: `experiments/VAL-007_3HTB_charmm_gui/` on the WSL tree and on `/mnt/d/Research_works/Dock2MD/Claude/`. |
| VAL-014 | AlphaFold model of carbonic anhydrase 2, apo. No ligand and no reference SDF. |
| VAL-016 | Deliberate placeholder; no assets. |
| NEG-001 … NEG-011 | Negative-control entry points for other capabilities (parser refusals, chain gaps, force-field gaps). None is a protein–ligand redocking system. |

Because VAL-007 cannot be run, the JZ4 preparation sub-study has **two** arms
(3HTB raw and 3HTB PDB-REDO), not three.

## 2. Docking parameters

Fixed for every run of the study, and chosen before any result was seen:

- engine `vina`, exhaustiveness **8**, num_modes **9** — the package defaults,
  because the question is what the shipped capability does, not what it can be
  tuned to do.
- seeds: **101, 202, 303, 404, 505** — five independent seeds per system per
  arm, passed explicitly with `--seed`. `validate-docking` defaults to
  `seed=None`, i.e. the engine's own random seed, so an unseeded run is not
  reproducible; every run here is seeded.
- The package has no replicate loop: one invocation is one run, so five seeds
  means five invocations into five output directories.
- Box: computed by the package from the crystal ligand's own coordinates
  (`compute_reference_autobox`). This is the most favourable possible search
  space and is stated as a limitation rather than defended. It is identical
  between arms A and B by construction, because arm B reuses arm A's crystal
  ligand file as `--crystal-ligand`.
- Receptor: auto-extracted from the complex by the package. Ligand, waters and
  non-metal cofactors are stripped; Zn/Mg/Ca/Mn/Fe are kept; Na/K/Li/Rb/Cs are
  stripped; chain-linked HETATMs are removed. VAL-013's NADP(H) is therefore
  absent from its docking receptor, and VAL-011's sodium and calcium are
  treated differently from each other by that policy. Both are declared, and
  the study reports what was kept and stripped per system from the package's
  own derived receptor.
- Protonation/tautomer: not independently assigned. Ligand chemistry comes
  from the CCD ideal SDF template in both arms, so it is identical between
  arms and across seeds; no protonation state is re-derived. Whatever state
  the CCD carries is the state docked, and that is recorded, not corrected.

**Contingency, pre-specified:** if arm A's ten systems at five seeds exceed
six hours of wall clock, the seed list is truncated to **101, 202, 303** for
*both* arms and *all* systems uniformly, and the truncation is recorded in the
results with the measured wall clock. Seeds are never dropped per system and
never dropped after seeing a result.

## 3. Input mode and reference-ligand source

Every run uses **semi-automatic mode** — `--complex` plus
`--reference-ligand` — so that ligand bond orders and formal charges come
from the wwPDB-CCD ideal SDF template via
`AssignBondOrdersFromTemplate`, not from Open Babel geometry perception.
Fully automatic mode (`--complex` alone) is deliberately not used for the
headline: a wrong perceived bond order makes an RMSD meaningless even when it
computes, and the corpus ships an authoritative template for every in-scope
system.

Arm B uses **expert mode** (`--receptor` + `--crystal-ligand` +
`--dock-ligand`), with the receptor and crystal ligand taken verbatim from the
arm A seed-101 run's `derived_inputs/` directory for that system, so the
receptor, the RMSD reference and the box are byte-identical between the two
arms and the only difference is the docked ligand's 3D structure.

The input mode actually used by each run is read back from the run's own
`validation_report.json` and recorded, rather than assumed from the command
line.

## 4. Arms

**Arm A — crystal-ligand self-dock (the tool's default behaviour).**
In `--complex` mode the package sets
`config.dock_ligand = config.crystal_ligand` (`redocking_validation.py:733`),
so the molecule docked *is the crystal ligand's own file*: the engine inherits
the deposited bond lengths, bond angles and ring conformations, and Vina
samples only torsions. This is the single largest inflation in self-docking
and it is what the shipped command does by default, so it is measured as the
primary arm and labelled for what it is.

**Arm B — ligand rebuilt from the CCD graph.**
For each system the ligand is rebuilt from the CCD ideal SDF's own chemistry:
the isomeric SMILES is taken from the reference SDF, a fresh 3D structure is
embedded with RDKit ETKDGv3 under a seed derived from the run seed, every
rotatable torsion is then set to a uniformly random angle, and the molecule is
given a random rigid-body rotation and a random translation of 5–10 Å from the
crystal centroid. Bond orders, formal charges and stereochemistry are
unchanged from the CCD, so arm B differs from arm A **only** in the ligand's
internal geometry and starting placement. The arm A minus arm B gap is itself
a reported result: it is the size of the free gift that self-docking hands the
engine.

**Arm C — larger box.** Declared **out of scope and why**:
`validate-docking` always computes its box from the crystal ligand and exposes
no box-size or padding option, so a larger-box arm cannot be run through the
package. Constructing it outside the package would measure something other
than the shipped capability. The favourable-box limitation is therefore
reported, not controlled, in this study.

## 5. Endpoints

**Primary endpoint.** The **top-scored** pose's **symmetry-corrected,
heavy-atom, non-superposed** RMSD to the crystal pose, with success at
**< 2.0 Å** (strict `<`; 2.000 Å fails — the package's own band edge,
`REDOCKING_RMSD_ACCEPTABLE_A`). Top-scored, not best-of-N, because a
prospective user has no crystal pose to select against.

**Per-system verdict rule, fixed here before any run.** A system PASSES if
the top-scored pose is < 2.0 Å in a **strict majority of its seeds** (≥ 3 of
5; ≥ 2 of 3 if the contingency in §2 fires). The all-seeds rule (5 of 5) is
reported alongside as a pre-specified sensitivity analysis. The per-system
median and full range of the top-1 RMSD across seeds are reported in every
case, so a system that straddles the threshold is visible as straddling it
rather than resolved by a verdict.

**Secondary endpoints**, each reported separately and never substituted for
the primary:

1. **Best-of-N** — the lowest RMSD among the returned poses. This measures
   *sampling*, not ranking, and is an upper bound only. The package reports it
   as a distinct endpoint (`_classify_sampling_status`, Endpoint A) and so does
   this study.
2. **Raw index-paired RMSD** (`raw_rmsd`) for every pose, alongside the
   corrected value and `rmsd_basis`. Symmetry correction can only lower an
   RMSD, so reporting both makes the size of the correction visible instead of
   leaving it to be inferred — and prevents a metric change from reading as an
   improvement in the docking.
3. **The 1.0 Å band** — the fraction of systems whose top-scored pose is
   < 1.0 Å (the package's "excellent" band), reported as a second point on the
   accuracy curve.
4. **Automorphism count** per ligand, since it bounds how much the symmetry
   correction can do at all.

## 6. Controls

**Positive control.** R1 (VAL-002, 3HTB + JZ4) in arm A. 2-propylphenol is a
small, few-torsion fragment with a near-trivial automorphism group; if it does
not pass, the harness is broken and no other number in the study means
anything.

**Negative control (displaced box).** R1's receptor and ligand, expert mode,
with the `--crystal-ligand` file translated by **+10 Å along x** so that the
box is centred away from the real site, run under
`--allow-unaligned-reference` at seeds 101, 202, 303. The package's own
reported RMSD in that run is against the *displaced* reference and is not the
control's endpoint; the endpoint is the **independently computed** RMSD of the
top-scored pose against the **true** crystal JZ4 pose, which must be
**≥ 2.0 Å**. If a displaced box reproduces the true pose, the measurement is
not measuring pose accuracy.

**Chemistry control.** For every in-scope system, the InChI of the crystal
ligand the package derived from the complex (`derived_inputs/`) is compared
against the InChI of the wwPDB-CCD ideal SDF, both after hydrogen removal.
Any mismatch means that system's RMSD is uninterpretable — a chemistry error
would otherwise masquerade as a pose error — and the system is reported as
chemistry-failed, not as a docking failure.

**Preparation control.** R1 and R9 (3HTB raw and 3HTB PDB-REDO) are run
identically and reported as a preparation-sensitivity pair.

**Metric control.** `rmsd`, `raw_rmsd`, `rmsd_basis` and
`automorphism_count` are recorded for every pose of every run, so the
symmetry-correction contribution is measured rather than asserted.

## 7. Outcome classes

Tallied separately and **never pooled**:

- **succeeded** — the invocation exited 0 and wrote a complete
  `validation_report.json` with a top-scored pose RMSD.
- **refused** — the invocation exited non-zero with a Dock2MD error
  (`ValidationError`, `Dock2MDError` and subclasses): a loud, deliberate
  refusal. A refusal is a feature and is reported as a refusal, with its
  message, never as a docking failure.
- **crashed** — the invocation died with a non-Dock2MD traceback, a signal, or
  produced no report: an unhandled defect.
- **incomplete** — the invocation succeeded but the package's sampling verdict
  is `INCOMPLETE` (DD-444: some non-top-scored pose could not be
  reconstructed, so a sampling FAILURE cannot be attested).

Note the package's own asymmetry, recorded here because it shapes the
denominator: a **non**-top-scored pose that fails reconstruction is excluded
and can turn a sampling FAILURE into INCOMPLETE, whereas a **top-scored** pose
that fails reconstruction raises `ValidationError` and voids the whole run —
which lands in the *refused* class, not the *failed* count.

The denominator for the primary endpoint is **systems attempted**, and any
system that is refused, crashed or chemistry-failed is reported as such and
excluded from the numerator *and* the denominator of the pass rate, with the
exclusion stated in the same table. No refusal is ever counted as a failure
and no failure is ever quietly dropped.

## 8. Intervals

Pass rates are reported as **k/n with the point estimate and two
intervals**: the 95% **Wilson score** interval as the headline and the 95%
**Clopper–Pearson** exact interval as the conservative companion, both
two-sided, computed with `scipy.stats`. The normal approximation is not used:
it is invalid at n ≈ 8 and at p near 1. At this n the interval is wide by
construction — n = 8 distinguishes "the protocol works" from "the protocol is
broken" and nothing finer — so the study makes that bounded claim and no
precise one. The result is explicitly **not** usable to rank engines or
settings.

Intervals are computed on distinct protein–ligand pairs (n = 8), not on
system-seed invocations, because the seeds are replicates of one system and
pooling them would inflate n without adding independent information.

## 9. What would count as this protocol being broken

Pre-specified. If any of the following holds, the study is **not** reported as
evidence for the redocking capability; the cause is root-caused and filed as a
finding (`DD`/`DN`) rather than worked around:

1. **The positive control fails.** R1 arm A does not meet the per-system
   verdict rule. A fragment in a box centred on its own crystal pose is the
   easiest case the corpus contains; failing it indicts the harness, not the
   docking.
2. **The negative control passes.** The displaced-box run's top-scored pose is
   < 2.0 Å from the true crystal pose at any seed. The measurement would then
   be insensitive to where the box is.
3. **A chemistry control mismatches** on a system whose result would otherwise
   be counted. The RMSD reference chemistry is then not the CCD chemistry and
   that system's number means nothing.
4. **Any run lands in the `crashed` class.** An unhandled defect in the
   capability under measurement invalidates the measurement until it is
   root-caused.
5. **The independent RMSD implementation disagrees** with the package by more
   than 0.01 Å on any sampled pose (§10). The primary endpoint is then not the
   quantity the report names.
6. **The input mode read back from a run's own report is not the mode
   intended** for that run. The study would be measuring a different code
   path than it claims.

None of these is resolved by adjusting a threshold, re-running with different
settings until it passes, or editing `src/`. Frozen areas (MD protocol v1,
topology and restraint generation, `protocol_identity*`,
`simulation_engine.py`, `execution_policy.py`, `md_resume.py`) are not touched
by this study at all, and no package source is edited to make any check pass.

## 10. Independent verification of the RMSD

The package computes its headline RMSD with spyrmsd
(`symmrmsd(..., minimize=False)`, `redocking_validation.py:994-1052`). A
sample of at least ten pose-level RMSDs, drawn across at least five distinct
systems and including both arms, is recomputed with an **independent
implementation**: RDKit `rdMolAlign.CalcRMS`, which is symmetry-aware and
performs **no** superposition. (RDKit's `GetBestRMS` is deliberately *not*
used in its default form: it aligns before measuring, which in a redocking
comparison would hide translational error.) Agreement is reported as the
maximum absolute difference; the pre-specified criterion is **≤ 0.01 Å**, and
exceeding it triggers §9.5.

## 11. Outputs and reporting

- Per-run package output under
  `/mnt/d/Research_works/Dock2MD/Claude/redocking_rerun_2026-11-07/<arm>/<run id>/seed<nnn>/`.
- A machine-readable table of every pose of every run (`poses.csv`) and a
  per-run summary (`runs.csv`, `summary.json`) in the same output root.
- A short report in the output root, and **only** the small per-system and
  per-arm summary tables copied into `docs/validation/` in the repository.
- An evidence-ledger entry is **drafted** in the report, with the next free
  `EV-BENCH` number determined by the scan in `CLAUDE.md` §4 after
  `git fetch origin --prune`. It is not appended to the ledger here, and no
  `DD` number is claimed by this study.

The stored `EV-BENCH-284` reports are left untouched. The comparison this
study supports is metric-versus-metric on one tree — `rmsd` against
`raw_rmsd` from the same runs — and **not** a before/after table against
those older runs, which predate DD-214 and carry an index-paired basis.

---

## Amendment 1 (2026-11-07, before the study's first completed run)

The first invocation under this protocol — arm A, R1 (VAL-002), seed 101, the
command exactly as §2 and §3 specify — **refused**, exit 1, with a typed
`ValidationError`:

```
Meeko receptor preparation failed for '.../derived_inputs/receptor_from_complex.pdb':
Error: Creation of data structure for receptor failed.
Details:
- Residues with alternate location: ['A:1', 'A:21', 'A:24', 'A:68', 'A:72',
  'A:80', 'A:96', 'A:102', 'A:147', 'A:154']
Either specify an altloc for each with option wanted_altloc
or a general default altloc with option default_altloc.
```

Per §9 and the project rule against working around a defect, the refusal was
root-caused before anything else was changed. It is a package defect in the
interaction of two mechanisms that each work on their own, and it is reported
as a finding of this study (see the study report, F-R1):

- `reduce_protein_altlocs` (DD-436, `md_receptor_extraction.py:598`) reduces a
  complex's protein to one conformer per atom and keeps **the original line
  verbatim**, so each surviving atom still carries its non-blank altLoc letter
  in PDB column 17.
- `_detect_altloc_conformers` (DD-121, `docking_runner.py:983`) counts a
  residue as ambiguous only when **two or more distinct** non-blank codes
  survive for it, which after the DD-436 reduction never happens.
- `_choose_default_altloc` therefore returns `None`
  (verified directly on the derived receptor: `([], set())` from detection,
  `(None, [], set())` from the choice), no `--default_altloc` is passed to
  Meeko, and Meeko refuses on any non-blank altLoc code whether or not a
  second conformer is present.

The documented DD-121 behaviour — "when omitted and the receptor has altloc
residues, Dock2MD auto-defaults to 'A' itself ... logged via a WARNING naming
every affected residue, never silent" — is therefore dead on the
complex-extraction path, and the auto-extracted receptor of
`validate-docking --complex` cannot be prepared at all for any complex whose
protein carries altLocs. Five of the ten in-scope systems are affected
(altLoc atom counts in the complex input: VAL-002 128, VAL-010 78, VAL-012 14,
VAL-013 6, VAL-015 128; VAL-003, VAL-004, VAL-005, VAL-006 and VAL-011 have
none).

**Amendment, pre-specified before any completed run and applied uniformly.**
Every run of both arms adds `--default-altloc A` — the documented, shipped
flag, set to exactly the value DD-121 says the package would have chosen for
itself. It is applied to **all ten systems**, not only the affected five, so
the protocol stays one protocol; on a receptor with no altLocs it is a no-op,
and that is verified rather than assumed.

Nothing in `src/` is edited, and no threshold or expectation is relaxed. The
defect is recorded as a result in its own right: the default-path invocation
is run once per system at seed 101 **without** `--default-altloc`, and its
outcome class (succeeded / refused / crashed) is tabulated beside the amended
runs, so the measurement of the shipped default is kept rather than replaced.

## Amendment 2 (2026-11-07, before any completed arm A run)

The shipped-default phase of §Amendment 1 surfaced a second, unrelated
refusal. R3 (VAL-004, 1RA2 + folic acid) exited 1 in 0.5 s with a typed
`LigandDetectionError`:

```
No automatic ligand candidate found in '.../VAL-004_1RA2_FOL/inputs/complex_generic.pdb'.
Every HETATM residue considered was excluded:
  A:FOL:161: excluded (common crystallization/cryoprotection artifact (BioLiP list))
Pass --ligand-resname explicitly ...
```

This is a loud, overridable refusal with a named remedy, not a crash, and it
is reported as such (study report, F-R2). It is nonetheless a **false positive
of the BioLiP artifact list on this system**: FOL is dihydrofolate reductase's
own substrate analogue and the reason 1RA2 exists, not a cryoprotectant. The
exclusion list is being applied to a residue that is the biological ligand, so
`validate-docking --complex` cannot redock VAL-004 at all without the
override. That finding stands on its own and is not fixed here.

**Amendment, applied uniformly to every run of both arms.** The ligand residue
is named explicitly with `--ligand-resname` on every system — JZ4, STI, FOL,
ETS, RIT, E20, RAP, STR, JZ4, FSN for R1…R10 — so that automatic ligand
detection is not part of the measured path for any system and the ten runs
differ only in their inputs. VAL-010's corpus manifest records the
chain-qualified selector `A:E20:604` for the full deposit; on
`complex_generic.pdb`, which that manifest states carries E20 as its only
HETATM, the bare resname resolves, and the bare form is what is passed.

The shipped-default phase keeps **neither** override, so the out-of-the-box
behaviour of the command on each system stays measured and tabulated by
outcome class. Nothing in `src/` is edited.
