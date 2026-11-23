# Zn²⁺ model acceptance criteria — PRE-REGISTERED

> **Wording note (2026-10-31).** Where this document says "pre-registered" or "pre-registration", read "pre-specified": the design was fixed in a version-controlled file before its data, but the repository was private, so no public, independently timestamped record exists. The word is kept as the record of what was written. See the standing note in the evidence map of `docs/evidence/EVIDENCE_LEDGER_part4.md`.

**Status:** pre-registration. Committed **before** any candidate model is
assessed, so that selection runs against stable criteria rather than
criteria that drift toward whichever candidate is winning.

**Date:** 2026-09-01. DD-201 §9 is the governing decision; DD-201 landed
on `main` as `fea13d1` before this document was written.

**Scope:** the criteria only. No candidate is named, compared, ranked or
recommended anywhere in this file. The audit that does that is a separate
document, written after this one is committed.

---

## 1. Why this is a separate, prior document

DD-201 §9 records two hard constraints. This file exists to make the
first of them checkable rather than merely asserted:

> Acceptance criteria are pre-registered [...] with thresholds fixed
> *before* candidates are compared.

A criteria section written inside the comparison document is not
pre-registration, however sincerely intended — the thresholds and the
results would share a commit, and nothing would distinguish "we set 2.4 Å
and the model met it" from "the model gave 2.4 Å and we set 2.4 Å". The
git history is the evidence, which is why this lands first and alone.

The second constraint governs how a failure is read:

> No model is selected because it makes VAL-005 run. If a pilot fails the
> pre-set criteria, that is a reportable result about metal-site MD in
> automated pipelines — not a signal to adjust the model or the criteria.

**Amending this file after a candidate has been measured invalidates the
exercise.** If an amendment is genuinely warranted — a criterion turns
out to be unmeasurable, or physically wrong rather than merely
unmet — it must be made in its own commit, with its own justification,
naming what was already known at the time. A threshold may never be
loosened because a candidate missed it.

## 2. Reference window — a spread, not a point

Two independent experimental structures of the same complex. Distances
recomputed from the deposited coordinates (1CIL in §2 of
`VAL-005_REFERENCE_STATE_CURATION.md`, 6BC9 in §4.1):

| Zn ligand | 1CIL (Å) | 6BC9 (Å) |
|---|---|---|
| ETS N13 (sulfonamide N) | 1.947 | 1.985 |
| HIS94 NE2 | 2.013 | 2.034 |
| HIS96 NE2 | 2.078 | 2.064 |
| HIS119 ND1 | 1.978 | 2.087 |

Whole first shell across both entries: **1.947–2.087 Å**. Zn–N13
specifically: **1.947–1.985 Å**. Angles at the zinc across the four
first-shell ligands, 1CIL: **100.7–115.8°**, against an ideal tetrahedral
109.5°.

Thresholds below are set from this spread plus a stated tolerance. They
are deliberately not set at the crystal values themselves: a
finite-temperature MD ensemble is not expected to reproduce a
crystallographic point value, and requiring it would fail every model
including correct ones.

## 3. Criteria

All measured over the production trajectory of a pilot run, on the
existing prepared system, unless a criterion says otherwise. Every
threshold is a **pass/fail gate**, not a score.

### C1 — Zn–ligand distance

Mean Zn–N13 distance over production within **1.80–2.40 Å**.

Upper bound: beyond ~2.4 Å there is no Zn–N coordination bond, only a
contact. Lower bound: below 1.8 Å is shorter than any observed Zn–N
coordination and indicates over-binding, which C6 addresses directly.
The bound is two-sided **on purpose** — a model that collapses the pair
is not passing, it is failing in the other direction, and a
one-sided criterion would score that as success.

### C2 — Coordination occupancy

Fraction of frames with Zn–N13 ≤ **2.8 Å** must be **≥ 90%**.

2.8 Å is the same cutoff the baseline was measured at, so the number is
directly comparable to the recorded 0.0%. Reported at 3.5 Å as well, for
the same reason, but 2.8 Å is the gate.

### C3 — Coordination number

Mean count of first-shell donors within 2.8 Å of the zinc must be
**≥ 3.5 of 4**, and must not exceed **4.5**.

The site is tetrahedral: three histidine nitrogens plus the ligand.
An upper bound is included because a nonbonded model can over-coordinate
by recruiting water into the first shell, which would raise the count
while making the chemistry wrong.

### C4 — The histidine triad

Each of HIS94 NE2, HIS96 NE2, HIS119 ND1 individually **≥ 90%**
occupancy at 2.8 Å, and **all three simultaneously coordinated in
≥ 85%** of frames.

Recorded because the triad is not currently stable either: measured
across three completed trajectories, all-three occupancy is 11.9%, 5.0%
and 61.4%, and His119 ranges 6.9–66.3%. A model that fixes the ligand
contact while leaving the protein side unstable has not represented the
site.

### C5 — Tetrahedral geometry

The six donor–Zn–donor angles among the four first-shell ligands: each
mean within **109.5 ± 20°**, i.e. **89.5–129.5°**.

Wider than the 100.7–115.8° observed in 1CIL, deliberately — that is a
single static structure and a thermal ensemble is broader. A model
passing C1–C4 while failing C5 is holding the right atoms at the right
distances in the wrong arrangement, which is a real and reportable
failure mode for nonbonded models specifically.

### C6 — No unphysical over-binding

Two checks, both required:

- Minimum Zn–N13 distance sampled must not fall below **1.70 Å**.
- The ligand must not contribute **more than one** donor within 2.8 Å
  for more than 10% of frames.

The second guards a specific artifact: a bare −1/+2 pair in a nonbonded
model can collapse into a contact pair, pulling the sulfonamide O11 in
alongside N13. "Coordination retained" must not be accepted as success
without checking it is the *crystal's* coordination — the deposited
structures show N13 as the single ligand donor, with O11 at 2.935 Å,
outside the first shell.

## 4. Pre-dynamics screens

Both are near-zero compute and both run **before** any pilot. They are
eliminating filters, not scored criteria.

### S1 — Compiled-system verification

`gmx dump -s` on the compiled `.tpr` must show the candidate's bonded,
dummy or modified-nonbonded terms **actually instantiated**, with a
non-zero count of the expected term types and the expected number of
particles.

DD-157 discipline: a directive in an input file is not proof of a term in
the compiled system. A candidate that fails S1 has not been tested at
all, and any trajectory from it would be measuring the bare point charge
under a different name.

### S2 — Energy-minimization survival

From the crystal coordinates, after EM only: Zn–N13 ≤ **2.4 Å** and all
three histidine donors ≤ **2.8 Å**.

A model that cannot hold the site through minimization will not hold it
in dynamics. Seconds of compute, and it may eliminate candidates before
any pilot is scheduled.

## 5. Controlled testbed and the baseline

The pilot runs on the existing prepared system at
`experiments/VAL-005_1CIL/run_output_v1_dd151_replica_05/prep/` —
swapping only the zinc parameters and re-running `grompp` holds box,
ions, solvation, protocol and seed identical, so a difference is
attributable to the metal model and not to preparation.

**The negative-control baseline is already measured and must not be
re-measured:** 4.165–4.241 Å mean Zn–N13 at 0.0% occupancy, across three
completed runs. All 24 existing trajectories use that same bare-point-charge
model, so they replicate the baseline rather than adding information.

## 6. What a failure means

If a candidate passes S1 and S2 and then fails C1–C6 in a pilot, the
result is recorded as a finding about metal-site MD in automated
pipelines. It is not grounds for:

- adjusting any threshold in this document;
- selecting a different candidate on the basis that it scored better
  while also failing;
- extending the pilot in the hope the criteria are met later — production
  length is not a meaningful question while the representation is
  unresolved (DD-201 §9);
- proceeding to a long run.

A null result here is publishable and honest. A model chosen because it
unblocked VAL-005 is neither.

## 7. Explicitly outside these criteria

**Ligand protonation state.** Whether the coordinating nitrogen carries
its metal-associated protonation (the anionic sulfonamidate established
from 6BC9) is a separate axis, tested by
`VAL-005_REFERENCE_STATE_CURATION.md` §4. These criteria must be applied
at a **fixed, stated** protonation so that the metal model is the only
variable. Varying both at once measures neither.

**Which model is best in general.** These criteria evaluate fitness for
*this class of site* — a tetrahedral divalent centre with a deposited
first shell that includes the ligand. They are not a general ranking of
metal models.

---

# Addendum D — short-side drift, as a defined observable

**Added 2026-09-01, after S1/S2 were run.** Its own commit, per §1's rule
that an amendment must be made separately and must name what was already
known at the time.

## D.0 What was already known when these thresholds were written

Full disclosure, because it is the only thing that makes this addendum
assessable:

- The tetrahedral cationic dummy model passed S1 and S2.
- Post-EM Zn–N13 = **1.915 Å**, shorter than both crystal values.
- Post-EM Zn–O1 (crystal `O11`) = **2.883 Å**, 0.083 Å outside the
  2.8 Å first-shell cutoff.
- `mdrun` placed the system's maximum force on the Zn core.

**These thresholds are therefore NOT set blind, and must not be presented
as if they were.** What protects them is a different property: they are
derived from the crystal window and a stated allowance, they are
**additional and strictly tightening**, and **not one of them loosens
C1–C6 or replaces any part of it.** §1's prohibition is on loosening a
threshold because a candidate missed it. Nothing here does that.

## D.1 Why an observable rather than a watch item

Two independent signals point the same way — Zn–N13 below both crystal
values, and the system's maximum force sitting on the Zn core — and both
are the predicted signature of a construct with essentially no repulsive
core (ε = 4.184×10⁻⁶ kJ/mol on the core, zero LJ on the dummies).

"Watch the short-side drift" is not falsifiable. Left as a watch item it
would be assessed while looking at pilot results, which is exactly the
failure mode pre-registration exists to prevent. It gets thresholds now.

## D.2 One derivation rule, applied to all three

An earlier draft derived D1 from the crystal window and stated D2 and D3
as bare numbers. That is a real asymmetry: a reviewer could say D1 was
derived and the other two were picked. All three are now stated under one
rule, each with its own sensitivity check.

**The rule.** `threshold = crystal reference − allowance`, with the
allowance set by how mobile the atom is, not by the candidate's result:

| Atom class | Allowance | Justification |
|---|---|---|
| Coordinated donor (restrained by the site) | **0.10 Å** | RMS displacement of a coordinated heavy atom at 300 K is of order 0.1 Å |
| Non-coordinated contact (free to move) | **0.25 Å** | Not held by a coordination bond, so intrinsically more mobile |
| Distribution tail vs its own mean bound | **0.10 Å** | One thermal amplitude below the mean threshold |

Reference values from §2: Zn–N13 **1.947 Å** (1CIL, the lower of the two),
Zn–O11 **2.935 Å**.

**D1 — no systematic over-binding.** Mean Zn–N13 **≥ 1.85 Å**.
Derivation: 1.947 − 0.10 = 1.847, rounded **up** to 1.85 (rounding
tightens). Tests systematic bias, not excursion: a model whose mean sits
below this is not fluctuating around the right answer, it is holding the
wrong one.

> Sensitivity: allowances of 0.05 / 0.10 / 0.15 give 1.897 / 1.847 /
> 1.797. The candidate's 1.915 Å clears all three; the negative control's
> 1.506 Å (§D.4) fails all three. The verdict is independent of the
> allowance across the plausible range.

**D2 — no short tail.** 5th percentile of Zn–N13 **≥ 1.75 Å**.
Derivation: D1's 1.85 − 0.10 (one thermal amplitude) = 1.75. C1 bounds
the mean and C6 bounds the single minimum sampled; neither catches a model
that is mostly fine but spends a real fraction of its time
over-compressed.

> Sensitivity: 1.80 / 1.75 / 1.70 at allowances 0.05 / 0.10 / 0.15.
> **D2 is the one criterion that cannot be exercised at EM** — a
> percentile needs a distribution, and a single minimised structure has
> none. It remains **unexercised until the pilot**, and that is stated
> rather than glossed.

**D3 — the sulfonamide oxygen stays out of the shell.** Mean Zn–O1
(crystal `O11`) **≥ 2.70 Å**.
Derivation: 2.935 − 0.25 = 2.685, rounded **up** to 2.70 (again
tightening). The larger allowance is because O11 is *not* a coordinating
atom in the crystal, so it is not held by a coordination bond and moves
more freely than N13 does.

> Sensitivity: allowances of 0.20 / 0.25 / 0.30 give 2.735 / 2.685 /
> 2.635. The candidate's 2.883 Å clears all three; the incumbent's
> 1.822 Å (§D.4) fails all three.

## D.3 How a D-failure is read

Identically to a C-failure, under §6. If the pilot fails D1, D2 or D3,
that is a reportable finding about nonbonded dummy models with weak
repulsive cores in automated pipelines. It is **not** grounds to relax a
D threshold, to drop the addendum, or to argue that C1–C6 passed so the
D observables were over-strict. They were added because two measurements
predicted this failure mode; if it then occurs, that is the prediction
confirmed, not a criterion miscalibrated.

## D.4 Negative control — does D actually fire?

By the same standard applied to S1/S2: a criterion nothing has ever
failed is not a criterion. **The incumbent cannot validate D**, because it
fails in the opposite direction — at 3.776 Å it is far too *long*, so it
passes an over-binding test trivially. D needed its own control.

**The control.** A deliberately over-binding zinc, built to be rejected
and recorded as a screen-validation artifact, **not a candidate**. Charge
is pushed outward onto the dummies with the construct's net held at
exactly +2.0, so system neutrality and the counterion count are
untouched:

```
published :  core  0.00, dummy +0.50 each   -> net +2.0
control   :  core -1.00, dummy +0.75 each   -> net +2.0
```

Charge rather than σ, deliberately: the published core carries
ε = 4.184×10⁻⁶ kJ/mol, so its Lennard-Jones term is already negligible
and shrinking σ would barely move the site. The binding is Coulombic, so
the Coulombic term is what must be perturbed.

**Result, EM only:**

| | Zn–N13 | Zn–O1 | D1 | D3 | C1 |
|---|---|---|---|---|---|
| incumbent bare +2 | 3.776 | **1.822** | pass | **FIRES** | FIRES |
| candidate dummy | 1.915 | 2.883 | pass | pass | pass |
| **control (over-binding)** | **1.506** | 2.898 | **FIRES** | pass | FIRES |

**D1 fires on the over-binding control** (1.506 Å) and **D3 fires on the
incumbent** (1.822 Å). Both have demonstrated discriminating power, on
different axes and against different controls. **D2 remains unexercised**
and can only be tested in the pilot.

The control also collapsed as designed: EM stalled at machine precision
after 102 steps with a maximum force of 2.09×10⁸ kJ/mol/nm on a *dummy*
particle, and one Zn–D bond stretched to 1.51 Å against its 0.90 Å
equilibrium. Dummies carry no Lennard-Jones, so nothing prevents a
Coulombic singularity once their charge is raised — which is itself a
recorded property of this model class.

**This artifact is not a second candidate.** It exists to be rejected, it
was rejected, and it must not re-enter consideration as a model.

## D.5 A predicted excursion is not a surprise failure

Stated before the pilot so it cannot be read as a post-hoc excuse.

RMS displacement of a coordinated heavy atom at 300 K is of order
**0.1–0.2 Å**. Post-EM, Zn–O1 sits **0.083 Å** outside the 2.8 Å
first-shell cutoff. **O1 crossing 2.8 Å during a pilot is therefore
expected, not anomalous.**

C6 is written as "more than one ligand donor within 2.8 Å for more than
**10% of frames**" precisely for this: it turns on whether O1 *settles*
inside the shell, not on whether it ever enters. D3 is the companion
statement about the mean. A pilot showing occasional O1 excursions with a
mean above 2.70 Å has passed both, and should be reported as passing.

---

# Amendment S2b — construct integrity

**Added 2026-09-01**, in its own commit, after the anionic arm was run.
See `ZN_MODEL_SCREEN_VALIDATION.md` §9.

## Why

S2 as written asks only whether the metal ends up near its donors:
Zn–N13 ≤ 2.4 Å and all three histidines ≤ 2.8 Å. The anionic arm
**passes every one of those terms** (1.799, 1.950, 1.977, 1.966) while
being physically destroyed — ligand N1 collapsed onto dummy D1 at
0.0141 Å, the Zn–D1 bond stretched to 1.787 Å against a 0.90 Å
equilibrium, and EM stalled at machine precision with a maximum force of
1.45×10⁸ kJ/mol/nm.

A model can therefore pass S2 by disintegrating in a way that happens to
leave the metal near its donors. That is a screen that cannot detect a
real failure, which is the one case §1 permits amending for — as
distinct from a candidate merely missing a threshold, which is never
grounds.

**This amendment only tightens.** It adds a requirement; it relaxes
nothing, and no existing S1, S2, C or D threshold changes.

## S2b — the construct must survive its own minimisation

All four required, alongside S2:

1. **Minimiser health.** EM must converge on force, not stall at machine
   precision, and the final maximum force must be below **10⁶
   kJ/mol/nm**. A run terminating at machine precision after a few tens
   of steps is a singularity, not a converged structure.
2. **Internal geometry.** Every metal–dummy (or metal–ligand, for a
   bonded model) distance must remain within **±20%** of its own
   equilibrium value. For the published dummy model that is
   0.72–1.08 Å against 0.90 Å.
3. **No particle fusion.** No two non-bonded particles anywhere in the
   metal construct's first shell may sit closer than **0.5 Å**. Two
   particles at 0.0141 Å are one particle.
4. **Angular integrity.** Mean dummy–metal–dummy angle within **±15°** of
   its equilibrium, i.e. 94.5–124.5° for a tetrahedral construct.

## Applied retrospectively

| | S2 | S2b | verdict |
|---|---|---|---|
| incumbent bare +2 | FAIL | n/a — no construct to check | rejected by S2 |
| dummy + neutral ligand | pass | **pass** (|Zn–D| 0.933–1.003, angles 106.79–111.62°, max force 9.7×10², converged) | proceeds |
| dummy + anionic ligand | pass | **FAIL** — fusion at 0.0141 Å, |Zn–D| 1.787 Å (+99%), machine-precision stall | **rejected** |
| over-binding control | FAIL (C1/D1) | **FAIL** — |Zn–D| 1.51 Å (+68%), max force 2.09×10⁸ | rejected twice |

S2b changes no verdict that was already correct and correctly rejects the
one structure S2 alone would have passed.

## Note on what this does not rescue

S2b makes the *screen* sound. It does not make the anionic arm runnable,
and it is not a fix for the model. The finding in §9.5 stands: the
comparison the benchmark exists to make cannot currently be constructed
under one metal model, and that is a benchmark-design question rather
than a threshold question.
