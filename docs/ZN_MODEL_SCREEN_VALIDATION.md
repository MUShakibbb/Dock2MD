# S1/S2 — screen validation, then application to the dummy candidate

> **Wording note (2026-10-31).** Where this document says "pre-registered" or "pre-registration", read "pre-specified": the design was fixed in a version-controlled file before its data, but the repository was private, so no public, independently timestamped record exists. The word is kept as the record of what was written. See the standing note in the evidence map of `docs/evidence/EVIDENCE_LEDGER_part4.md`.

**Date:** 2026-09-01. §1–§7 use **zero new compute** — artifacts already
on disk plus one read-only `gmx dump`. §8 adds one `grompp` and one
**energy minimisation only**. **No MD was run.**

**Outcome in one line:** both screens work, the incumbent fails S2, and
the tetrahedral cationic dummy model **passes S1 and S2** — which
eliminates nothing from C1–C6 and does not shorten the pilot.

**Criteria:** `ZN_MODEL_ACCEPTANCE_CRITERIA.md` §4 (S1, S2), pre-registered
at `c0c3cd7`. Nothing here amends them.

**Summary:** S1 works and is validated. S2 works and **discriminates
decisively** — the incumbent bare +2 point charge fails it. In doing so
it produced a finding that was not anticipated: **the ligand–zinc
coordination is destroyed during energy minimisation, before any dynamics
run at all.**

---

## 1. Why the screens were validated before being applied

DD-201 §9 sequences the screens before a pilot, on the reasoning that a
model which cannot hold the site through EM will not hold it in dynamics.
That reasoning is sound, but it carries an unexamined assumption: that
the screens can actually tell a good model from a bad one.

A screen that everything passes eliminates nothing and supplies false
confidence. Since we have a model already *known* to fail — the
incumbent, measured at 0.0% occupancy in production — it can be used as a
negative control **on the screens themselves**. If the incumbent passes a
screen, that screen has no discriminating power and must not be relied
on.

This costs nothing: the completed run's own `em.gro` is the post-EM
structure under the incumbent, and its `em.tpr` is the compiled system.
Both already exist.

> This is not a re-measurement of the production baseline, which is
> settled and must not be repeated. It is a different question — does the
> site survive *minimisation* — asked of the same artifacts.

## 2. S1 — compiled-system verification: WORKS

`gmx dump -s em.tpr`, on the `Ion_chain_A2` moleculetype:

```
name="Ion_chain_A2"
atom[0]={type=14, ptype=Atom, m=6.54000e+01, q=2.00000e+00, ...}
type[0]={name="Zn2+_tip3p"}
excls: numLists=1  numElements=1  excls[0][num=1]={0}

Bond: nr: 0        Angle: nr: 0        Constraint: nr: 0
Morse: nr: 0       U-B:   nr: 0        Settle:     nr: 0
Harmonic Pot.: 0   Proper Dih.: 0      Virtual site 1/2/3/N: nr: 0
Restraint Pot.: 0  Improper Dih.: 0    Position Rest.: nr: 0
```

Every bonded, constraint and virtual-site interaction type is zero, and
the moleculetype holds exactly one particle of `ptype=Atom`. The
compiled system confirms what the `.itp` claimed.

**That is the point of S1 and it is now demonstrated rather than assumed**
— DD-157 discipline: a directive in an input file is not proof of a term
in the compiled system, and here the compiled system is the thing that was
read.

**The signature a candidate must show to pass S1** is now concrete: more
than one particle in the metal's moleculetype, `ptype=VSite` or additional
`Atom` entries for the dummies, and non-zero counts under `Bond` and/or
`Constraint` and/or the virtual-site sections. A candidate whose dump
looks like the block above has not been applied, whatever its input files
say.

## 3. S2 — EM survival: WORKS, and the incumbent FAILS it

Zn distances (Å) through the stages of a completed run, all read from
shipped `.gro` files:

| Stage | Zn–N13 | His94 NE2 | His96 NE2 | His119 ND1 | S2 gate |
|---|---|---|---|---|---|
| pre-EM (solvated, ionised) | **1.944** | 2.008 | 2.082 | 1.977 | pass |
| **post-EM (incumbent)** | **3.776** | 1.917 | 1.850 | 1.908 | **FAIL** |
| post-NVT | 4.061 | 2.132 | 1.952 | 2.956 | fail |
| post-NPT | 3.896 | 2.138 | 1.996 | 2.919 | fail |
| end of production | 4.319 | 2.150 | 2.031 | 4.599 | fail |

S2's pre-registered gate is Zn–N13 ≤ 2.4 Å with all three histidines
≤ 2.8 Å. The incumbent enters minimisation at 1.944 Å — crystal-like,
within the 1.947/1.985 Å reference window — and leaves it at **3.776 Å**.

**S2 therefore has real discriminating power.** It rejects a model we
independently know to be wrong, which is the property that makes it worth
running.

## 4. The finding that was not anticipated

**The coordination is lost during energy minimisation, not during
dynamics.**

Every prior statement about this failure, including our own audit,
located it in the trajectory: 0.0% occupancy across production. That
framing is now too generous to the protocol. The ligand–zinc contact is
already broken — 1.944 → 3.776 Å, a 1.83 Å displacement — before a single
dynamics step is taken, in seconds of compute. Production MD did not lose
the coordination; it inherited a structure that had already lost it.

Three consequences.

**It is cheaply detectable.** Any pipeline preparing a coordination-
dependent metalloprotein could catch this at the EM stage for
effectively zero cost. That strengthens the DD-201 case: this is not an
expensive-to-find defect.

**Simulation length was never the variable.** DD-201 already recorded
that 300 ns would reproduce the same absence. It is now stronger than
that — the outcome is fixed before dynamics begins, so no protocol
parameter downstream of minimisation could have changed it.

**The mechanism is visible in the numbers.** Through EM the three
histidines move *closer* to the zinc (2.008→1.917, 2.082→1.850,
1.977→1.908) while the ligand nitrogen recedes. The zinc is not drifting
randomly. That is what a bare +2 point charge should do next to three
polar protein donors and one *neutral* sulfonamide nitrogen, and it
matches Melse et al.'s finding that 12-6 nonbonded models mishandle the
balance between charged and non-charged ligating atoms
(`ZN_MODEL_AUDIT.md` §2).

> **Correction, from the §D.4 measurements.** This section originally
> concluded that the zinc migrates "deeper into the histidine triad and
> **away from the ligand**". That is wrong, and materially so. Measuring
> the sulfonamide oxygen shows **Zn–O1 = 1.822 Å** in the same post-EM
> structure where Zn–N13 is 3.776 Å.
>
> The incumbent does not abandon the ligand. **It re-coordinates through
> the wrong atom** — binding the sulfonamide *oxygen* at 1.822 Å in place
> of the nitrogen the crystal shows at 1.947 Å. The product is not an
> uncoordinated zinc; it is a chemically distinct, incorrect species,
> and it would look coordinated to any check that asks only "is a ligand
> atom near the metal".
>
> This is why C2 is written against **N13 specifically** rather than
> against "a ligand donor", and it is the sharper form of the DD-201
> finding: the failure mode is not merely a missing interaction but a
> plausible-looking wrong one. Note also that C6's second-donor clause
> does **not** catch this — only one ligand atom is inside 2.8 Å, it is
> simply the wrong one.

His119 then degrades progressively over the trajectory
(1.908 → 2.956 → 2.919 → 4.599), which is the triad instability recorded
in the original audit.

## 5. What this does NOT establish

- It does **not** validate any candidate model. No candidate was tested.
- Passing S1 and S2 remains **necessary and not sufficient**. They are
  elimination filters. A model that clears them has met no part of
  C1–C6, and clearing them is not a reason to shorten or skip the pilot.
- It does not change any threshold. The criteria stand as pre-registered.

## 6. Blocker — RESOLVED, see §8

> **Superseded.** This section records the blocker as it stood before the
> parameters were located in US7664625B2. It is kept because it states
> exactly what was missing and why guessing was refused. §8 has the
> resolution and the results. Do not read this section as current.

S1/S2 cannot be run on the tetrahedral cationic dummy model, because a
**complete, citable parameter set is not in hand.**

What is available from open sources: the model's shape — four dummy
particles at the tetrahedral apices, each carrying +0.5 so the site sums
to +2, dummies given a small mass, Zn–dummy separation of order 0.9 Å.

What is **not** available, and cannot be guessed:

- the Zn core's own Lennard-Jones σ/ε *for the dummy model*, which is not
  the plain ion's;
- the Zn–dummy bond force constant;
- the dummy–Zn–dummy angle force constants, or whether the geometry is
  held by constraints instead;
- whether the dummies carry Lennard-Jones terms at all.

These are behind the same publisher 403 wall that limited
`ZN_MODEL_AUDIT.md` (§8 there). **Inventing them is not an option** — a
fabricated parameter set that happened to hold the site would be the
precise failure this entire arc exists to prevent, and it would look like
a success.

Also noted from user forums: tetrahedral zinc dummy models in GROMACS
have known implementation difficulties (constraint errors, and reports
that dummy–dummy interaction handling needs specific treatment). This is
a real integration risk on top of the parameter question.

**What unblocks it:** the parameter table from Pang's tetrahedral zinc
papers, or another published tetrahedral Zn²⁺ dummy set, via institutional
access or the authors' supplementary material. One table is enough; the
harness is otherwise ready.

## 7. Reproduction

All three commands are read-only and touch no run in progress.

- **S1:** `gmx dump -s <run>/sim/em.tpr`, then read the
  `name="Ion_chain_A2"` block — atom count, `ptype`, and the `nr:` counts
  for Bond / Angle / Constraint / Virtual site.
- **S2:** distances between `resname ZN and name ZN` and
  `resname MOL and name N1`, and the three histidine donors, measured in
  `prep/system_ions.gro` (pre-EM) and `sim/em.gro` (post-EM) with
  MDAnalysis under the frame box.
- Run used: `run_output_v1_dd151_replica_05`. GROMACS at
  `/usr/local/gromacs/bin/gmx` (2026.3), not on `PATH`.

---

## 8. S1/S2 applied to the tetrahedral cationic dummy model

The §6 blocker is cleared. Parameters below; screens run; both pass.

### 8.1 Parameter provenance — stated per number

| Parameter | Value (as published) | Source |
|---|---|---|
| Zn core r* | 3.1 Å | US7664625B2 Table 1 |
| Zn core ε | 1×10⁻⁶ kcal/mol | US7664625B2 Table 1 |
| Zn core charge | 0.0 | US7664625B2 Table 1 |
| Dummy charge | +0.5 each | US7664625B2 Table 1 |
| Dummy mass | 0.1 | US7664625B2 Table 1 |
| Dummy r*, ε | 0.0, 0.0 — no LJ, stated explicitly | US7664625B2 Table 1 |
| Zn–dummy bond | K = 540.0 kcal/mol·Å², r_eq = 0.90 Å | US7664625B2 Table 1 |
| D–Zn–D angle | K = 55.0 kcal/mol·rad², θ_eq = 109.50° | US7664625B2 Table 1 |

**Every value came from the patent, and the patent alone.** It was
fetched and read directly rather than taken on report. The patent is a
legitimate, openly accessible primary disclosure by the same inventor,
and for reproducibility its openness is an advantage.

**The peer-reviewed cross-check is OUTSTANDING, not done.** The
scientific source is Pang, *J Mol Model* 1999;5:196–202, which is
paywalled and was not read. The two sources could differ. **Cite the
paper as the scientific source; the patent is what made the table
readable.** Before any adoption beyond screening, the paper must be
obtained and the table compared value by value.

### 8.2 Unit conversion — arithmetic, so it is checkable

AMBER conventions throughout: kcal/mol, Å, and r* = R_min/2 (not σ).
Energy ×4.184 kJ/kcal; length Å→nm ×0.1.

**Both force constants carry a factor of 2**, because AMBER writes
V = K(x−x₀)² while GROMACS writes V = ½k(x−x₀)². Omitting it halves
every force constant, and the result would still compile and still pass
S1 — this is the silent failure mode.

```
bond   kb = 2 × 540.0 × 4.184 × 100         = 451872.0  kJ/mol/nm²
       b0 = 0.90 Å                          =      0.090 nm
angle  kθ = 2 × 55.0 × 4.184                =    460.24  kJ/mol/rad²
       θ0 = 109.50°                          (GROMACS takes degrees)
LJ     r* = 3.1 Å is R_min/2 ⇒ R_min = 6.2 Å
       σ  = R_min / 2^(1/6) = 6.2 / 1.122462 = 5.523572 Å = 0.552357 nm
       ε  = 1×10⁻⁶ × 4.184                   = 4.184×10⁻⁶ kJ/mol
```

Sanity check on the σ trap: **σ = 0.552357 nm, r* = 0.310 nm,
2r* = 0.620 nm — all three different.** σ is neither r* nor 2r*.

Mass is conserved rather than invented: core 65.4 − 4×0.1 = **65.0**, so
the construct still weighs 65.4. Charge: 0.0 + 4×0.5 = **+2.0**.

Dummies placed at 0.090/√3 = 0.051962 nm per axis on the tetrahedral
directions (+++, +−−, −+−, −−+), giving |Zn–D| = 0.090 nm and
D–Zn–D = 109.471°.

### 8.3 Method — only the zinc changed

Built from `run_output_v1_dd151_replica_05/prep/`. Box, ions, solvation,
protein, ligand and all coordinates are the originals; the only edits
are the zinc `moleculetype` and four inserted dummy particles
(54,452 → 54,456 atoms). Same `em.mdp`. The source run was not modified;
work is in `DIAGNOSTIC_dd201_zn_dummy_S1S2/`.

One implementation note: GROMACS requires all `[ atomtypes ]` before the
first `[ moleculetype ]`, and the zinc include sits after the ligand's,
so the types go in a separate file included immediately after the force
field. The first `grompp` failed on exactly this and the fix is
structural, not a parameter change.

### 8.4 S1 — PASS, against a prediction made beforehand

The expected signature was written down **before** `grompp` ran:
5 particles all `ptype=Atom`, `Bond nr: 12`, `Angle nr: 24`,
constraints and virtual sites `0`, charge +2.0. Observed:

```
atom[0] ptype=Atom m=6.50000e+01 q=0.00000e+00  type[0]={name="ZND"}
atom[1..4] ptype=Atom m=1.00000e-01 q=5.00000e-01  type={name="DZ"}
Bond: nr: 12        Angle: nr: 24
Constraint: nr: 0   Settle: nr: 0   Virtual site 1/2/3/N: nr: 0
```

Exact match on every field. Because the numbers were predicted rather
than merely inspected, this is a test the model could have failed — not
an observation that "something changed".

### 8.5 S2 — PASS

| | Zn–N13 | His94 | His96 | His119 | S2 |
|---|---|---|---|---|---|
| pre-EM (shared start) | 1.944 | 2.008 | 2.082 | 1.977 | pass |
| post-EM **incumbent** | **3.776** | 1.917 | 1.850 | 1.908 | **FAIL** |
| post-EM **dummy** | **1.915** | 2.081 | 2.055 | 2.090 | **PASS** |

EM converged in 975 steps with no constraint errors and no instability.

The dummy construct held its own geometry: |Zn–D| 0.933–1.003 Å against
a 0.90 Å equilibrium, D–Zn–D angles 106.79–111.62° with mean **109.45°**
against a 109.50° target.

And — not an S2 criterion, but worth recording — the *real* coordination
geometry came out at donor–Zn–donor angles of **100.4–114.6°**, against
the crystal's **100.7–115.8°**. That is close to superimposable on the
experimental range.

### 8.6 Three cautions that travel with this result

**Passing S1/S2 is not fitness.** No part of C1–C6 has been met. S1 and
S2 are elimination filters; clearing them is not evidence the model
works, and is not a reason to shorten, weaken or skip the pilot. The
pilot runs on its own pre-registered terms.

**EM is the gentlest possible test.** It is a zero-temperature
minimisation from crystal-like coordinates. Holding coordination here is
far easier than holding it at 300 K, and the incumbent's failure to
manage even this says more about the incumbent than the dummy's pass
says about the dummy.

**The over-binding risk is live and is now quantified.** Post-EM Zn–N13
is **1.915 Å — shorter than both crystal values** (1.947, 1.985). It sits
inside C1's 1.80–2.40 Å band and above C6's 1.70 Å floor, so it passes,
but it errs on the short side, which is the direction predicted from the
model carrying essentially no Pauli repulsion (ε = 4.184×10⁻⁶ kJ/mol on
the core, zero LJ on the dummies). `mdrun` also reported the maximum
force in the whole system on atom 4034 — the Zn core itself. **C6 is
therefore the criterion most likely to bind in the pilot, and the
short-side drift should be watched from the first frames**, not
discovered at the end. This was flagged as a stability risk to verify
rather than a transcription error to correct, and that framing was
right: the transcription is confirmed correct, and the risk is real but
did not manifest at EM.

### 8.7 Two geometries that must never be reported together

The construct's internal geometry and the site's coordination geometry
are different measurements with different evidential weight, and merging
them would be a miniature of the error that disqualified the bonded model
as an automatic default.

**Construct geometry — demonstrates construction, not chemistry.**
|Zn–D| 0.933–1.003 Å and D–Zn–D 106.79–111.62° (mean 109.45°) are held
by the construct's *own* bond and angle terms, against its *own* 0.90 Å
and 109.50° targets. They confirm the model was assembled and compiled
correctly. They say nothing whatever about whether the zinc site is
right, and quoting them as evidence of coordination quality would be
circular — the terms were put there to produce exactly that answer.

**Coordination geometry — the meaningful number.** Donor–Zn–donor angles
across the four real first-shell ligands came out **100.4–114.6°**
against the crystal's **100.7–115.8°**. Nothing in the topology forces
this: the ligand, the three histidines and the zinc are not bonded to
each other. This is the observation with evidential content.

Report them separately, always, and never let the first stand in for the
second.

### 8.8 C6 pressure test — measured, zero compute

C6 requires that the ligand contribute no more than one donor inside
2.8 Å. The atom at risk is the sulfonamide oxygen: in the crystal ETS
**O11 sits at 2.935 Å**, outside the first shell but not by much, and
with Zn–N13 already pulled short on a construct with no repulsive core,
it is the atom most likely to fall in.

Identified by bonding rather than by trusting a name mapping: in the MD
ligand the sulfonamide is `S3`, bearing `N1`, `O1`, `O2` and `C1`, so
`O1`/`O2` are the sulfonamide oxygens and `O1` is the crystal's `O11`.

| Zn to | crystal | pre-EM | post-EM (dummy) | change through EM |
|---|---|---|---|---|
| `N1` (coordinating N) | 1.947 | 1.944 | **1.915** | −0.029 |
| `O1` (= crystal `O11`) | 2.935 | 2.933 | **2.883** | **−0.050** |
| `O2` | — | 4.101 | 3.971 | −0.130 |

**C6 holds, and the risk did not materialise at EM.** `O1` closed by
0.050 Å — not material — and remains **outside** the 2.8 Å first shell.
Ligand heavy atoms within 2.8 Å of the zinc: **1**.

Two things to carry forward rather than bank.

*The margin is thin.* `O1` sits 0.083 Å outside the cutoff. Ordinary
thermal motion at 300 K is of that order, so intermittent excursions
inside 2.8 Å should be expected in a pilot. This is precisely why C6 is
written as "more than 10% of frames" rather than a hard zero — the
criterion as pre-registered already anticipates this, and a few
excursions are not a failure.

*The whole sulfonamide is drawn in slightly,* coherently rather than
erratically: N1 −0.029 Å, O1 −0.050 Å, O2 −0.130 Å. Small, consistent,
and in the direction the missing Pauli repulsion predicts.

---

## 9. The anionic arm — run before scheduling the pilot, and it fails

Asked before any pilot: if the dummy model holds N13 coordination even
with the chemically *wrong* neutral ligand, it may be forgiving of
exactly the difference the benchmark exists to measure, and both arms
would show good coordination for a third kind of null.

The answer is neither "it discriminates" nor "both give ~1.9 Å".
**The anionic arm cannot be run with this model at all.**

### 9.1 Method — one variable, and its unavoidable consequence

Built from the neutral dummy arm. Identical box, solvation, protein,
zinc model and ligand pose. Changed: the ligand deprotonated at N13 to
the sulfonamidate established in `VAL-005_REFERENCE_STATE_CURATION.md`
§4.2 (`S([NH-])(=O)=O`, 34 atoms, 15 H), re-parameterised with the same
backend (ACPYPE/GAFF2, AM1-BCC) at net charge −1, verified to −1.0000.
Atom order is preserved across SDF → ITP → box, checked explicitly, so
the pose maps exactly by dropping the one removed hydrogen.

The one unavoidable consequence: with the ligand at −1, the system's
neutralising Cl⁻ is no longer needed and is removed. That is forced by
the charge change, not a free choice, and it is stated rather than
buried.

**A number worth recording on its own.** N1's partial charge moves only
**−1.0287 → −1.2459**. AM1-BCC delocalises most of the formal −1 onto
the sulfonyl oxygens, so the atom-level electrostatic difference between
the two arms at the coordinating nitrogen is ≈0.22 e, not 1.0 e. Any
expectation that the anionic arm binds dramatically harder should be
calibrated against that.

### 9.2 Result — numerical collapse

| | Zn–N1 | Zn–O1 | His94 | His96 | His119 |
|---|---|---|---|---|---|
| dummy + **neutral** (post-EM) | 1.915 | 2.883 | 2.081 | 2.055 | 2.090 |
| dummy + **anionic** (pre-EM) | 1.944 | 2.933 | 2.008 | 2.082 | 1.977 |
| dummy + **anionic** (post-EM) | **1.799** | 3.064 | 1.950 | 1.977 | 1.966 |

Those post-EM numbers look almost reasonable. They are not, and the
distance table is exactly the wrong place to look:

- EM stalled at **machine precision after 32 steps**, maximum force
  **1.45×10⁸ kJ/mol/nm**, on ligand **N1**.
- **N1 has collapsed onto dummy D1 at 0.0141 Å** — the two particles are
  effectively superimposed.
- The Zn–D1 bond has been stretched to **1.787 Å** against its 0.90 Å
  equilibrium, D1 dragged bodily out of the tetrahedron toward the anion,
  while D2/D3/D4 sit at 0.885–0.889 Å.

The cause is structural and was visible in the parameters from the start:
**the dummies carry no Lennard-Jones at all** (r\* = ε = 0, stated
explicitly in the source table). Nothing prevents an anion from falling
onto a +0.5 point charge. The published model tolerates this with a
neutral donor and does not with an anionic one.

This is the same pathology as the §D.4 over-binding control — which was
reached by *raising the dummy charge* rather than by making the ligand
anionic. Two different routes, one failure mode, and it is the model's,
not the ligand's.

### 9.3 A defect in S2, found by this test

**S2 passes this structure.** Its gate is Zn–N13 ≤ 2.4 Å with all three
histidines ≤ 2.8 Å; the collapsed system reads 1.799 and 1.95–1.98, so it
clears on every term while being physically destroyed.

That is a screen defect of the same shape as the one §1 was written to
avoid: S2 asks only about the *answer* number and never checks that the
construct producing it is intact. A model can pass by disintegrating in
a way that happens to leave the metal near its donors.

`ZN_MODEL_ACCEPTANCE_CRITERIA.md` gains **S2b** for this — a
construct-integrity clause. It is a tightening amendment made because the
screen was found unable to detect a real failure, not because a candidate
missed a threshold.

**D1 does catch it** (1.799 < 1.85), and C1 catches it marginally
(1.799 < 1.80, by 0.001 Å — too narrow to rely on). D1 has now fired on
two independent failures reached by different routes, which is stronger
evidence for it than the purpose-built control alone.

### 9.4 The attribution that must not be got wrong

The tempting reading of §4's correction is: *the neutral sulfonamide has
no available nitrogen lone pair, so the oxygen binds instead — wrong
chemistry produces wrong physics.* It is elegant, and **it is refuted by
this repository's own data.**

The dummy model, run on **the same neutral ligand**, gives Zn–N1
**1.915 Å** and Zn–O1 2.883 Å — correct nitrogen coordination. Same
ligand chemistry, same pose, same box; only the metal model differs, and
the coordinating atom differs with it.

**The wrong-atom coordination is attributable to the zinc model, not to
the ligand's protonation state.** Stated explicitly because the
alternative explanation is attractive, is the one a reader will reach
for, and would be a very easy error to publish.

### 9.5 Consequence for the benchmark — go/no-go

**Do not schedule the pilot on this model.** Not because the neutral arm
failed — it passed S1, S2 and the C6 pressure test — but because the
comparison the benchmark exists to make **cannot be constructed**: one of
its two arms does not produce a valid structure at zero temperature, and
nothing is learned by running dynamics on it.

Three options, none of them chosen here:

1. **A dummy variant with Lennard-Jones on the dummies.** Directly
   addresses the cause. Departs from the published parameter set, so it
   would need its own justification and its own validation — it is a new
   model, not a fix.
2. **A different model class for the anionic arm.** Reopens the
   `ZN_MODEL_AUDIT.md` §7 ranking, where 12-6-4 is excluded on GROMACS
   incompatibility and bonded is circular for a docking pipeline.
3. **Re-examine whether the endpoint needs both arms under one metal
   model** — a benchmark-design question, not a parameter question, and
   the one this result most directly raises.

This is a reportable result about metal-site MD in automated pipelines,
which is exactly what the pre-registration said a failure would be. It
cost minutes of compute and was found before a pilot was scheduled rather
than after.

---

## 10. Correction: §9 tested the mono-anion, not the §4.2 state

**§9 built the wrong molecule.** It applied the sulfonamide half of the
§4.2 assignment and not the amine half, producing the **mono-anion**
(N13 deprotonated only, 34 atoms, 15 H, net −1). The experimental bound
state established in `VAL-005_REFERENCE_STATE_CURATION.md` §4.2 is the
**zwitterion**: N13 deprotonated (−1) *together with* N14 protonated
(+1), 35 atoms, 16 H, **net 0**.

The record must not say "the §4.2 experimental state collapses" on the
strength of a molecule that was not the §4.2 state. Rather than argue
that the conclusion transfers, the zwitterion was built and run.

### 10.1 The zwitterion, built correctly

`CC[NH2+][C@H]1C[C@H](C)S(=O)(=O)c2sc(S([NH-])(=O)=O)cc21` — ammonium at
N14, sulfonamidate at N13, **35 atoms, 16 H, net 0**, both stereocentres
retained. Same ACPYPE/GAFF2/AM1-BCC backend, net charge verified
−0.0000.

**This also removes the confound §9 had to declare.** At net 0 the atom
count is unchanged (54,456 → 54,456) and **the neutralising Cl⁻ is
retained**, so the ion count is untouched. The zwitterion arm differs
from the neutral arm in the ligand's protonation and nothing else.

### 10.2 Same failure, on the correct molecule

| | Zn–N1 | Zn–O1 | Zn–N2 | min\|Zn–D\| | max\|Zn–D\| |
|---|---|---|---|---|---|
| dummy + neutral, post-EM | 1.915 | 2.883 | 6.688 | 0.933 | 1.003 |
| dummy + mono-anion, post-EM | 1.799 | 3.064 | 6.930 | 0.885 | 1.787 |
| dummy + **zwitterion**, pre-EM | 1.944 | 2.933 | 6.849 | 0.901 | 0.901 |
| dummy + **zwitterion**, post-EM | **1.520** | 3.010 | 6.890 | 0.903 | **1.520** |

- EM stalled at **machine precision after 140 steps**, max force
  **1.56×10⁸ kJ/mol/nm**, on dummy **D1**.
- Ligand **N1 fused onto D1 at 0.0000 Å** — exact superposition, worse
  than the mono-anion's 0.0141 Å.
- Zn–D1 stretched to **1.520 Å** against 0.901 Å (+69%).

**S2 passes it** (Zn–N1 1.520 ≤ 2.4; His 2.066 / 2.116 / 2.076 ≤ 2.8).
**S2b rejects it** on all three counts — fusion at 0.0000 Å, |Zn–D| far
outside ±20%, machine-precision stall. The second independent
vindication of adding S2b.

N14 sits at **6.89 Å** from the zinc throughout, far too remote to shield
N13 — which is why the mono-anion and the zwitterion fail the same way.
The §9 conclusion transfers, and is now **established rather than
argued**.

### 10.3 Three-layer erasure of the difference the benchmark measures

The AM1-BCC charges are a finding in their own right, and arguably
outrank the collapse.

| Nitrogen | neutral | zwitterion | formal change | **actual Δq** |
|---|---|---|---|---|
| N13 (coordinating) | −1.0287 | −1.2249 | −1 | **−0.196 e** |
| N14 (amine) | −0.8222 | −0.7780 | +1 | **+0.044 e** |

A full unit of formal charge at N13 becomes **0.196 e** at the atom, and
a full unit at N14 becomes **0.044 e** — the ammonium nitrogen barely
moves. AM1-BCC delocalises the formal charges onto the sulfonyl oxygens
and the surrounding framework.

Placed beside `VAL-005_REFERENCE_STATE_CURATION.md` §4.3, this completes
a **three-layer erasure** of exactly the difference this benchmark exists
to measure:

1. **Molecular formula** — identical between experimental and
   conventional states (§4.3, documented).
2. **Net formal charge** — identical, both zero (§4.3, documented).
3. **Partial charge at the coordinating atom** — differs by ~0.2 e, not
   1.0 e. **New here.**

Layers 1 and 2 are properties of the *description*. **Layer 3 is the
parameterization backend doing the erasing**, downstream of a correct
description. That is a general finding about chemistry-aware pipelines:
reference chemistry can be carried faithfully into the topology's formal
charge, hydrogen count and stereochemistry, and still be **substantially
attenuated at the one atom that matters** by the charge model. Any
redesign is constrained by it.

### 10.4 Effect size — check before building another arm

The remaining option (§9.5 option 3) is whether the endpoint can be built
at all under a single metal model. The layer-3 number bears on it
directly, and there is a second, sharper argument available with no
further compute.

**The only arm that ran stably is already at the crystal value.** The
neutral arm — the chemically *wrong* one — gives Zn–N1 **1.915 Å**
against a crystal window of 1.947–1.985 Å. It is not approximately
right; it is **0.032 Å shorter than 1CIL and 0.070 Å shorter than 6BC9**,
i.e. already at or past the experimental distance.

An endpoint asking "does the experimental protonation coordinate better
than the conventional one" therefore has **almost no headroom on the
distance metric**: the conventional state already reproduces the
experimental coordination distance under this metal model, and the
experimental state cannot do meaningfully better than "correct".

Stated with its limit: this is an EM-distance argument, not a
trajectory-occupancy one. Occupancy at 300 K could still separate two
arms whose minimised distances agree, and that has **not** been tested —
and cannot be, under a model where one arm does not survive
minimisation. But combined with a ~0.2 e driving difference at N13, the
expected effect size is small enough that it should be estimated
explicitly **before** another arm is designed. Otherwise the next no-go
arrives after the compute rather than before it.
