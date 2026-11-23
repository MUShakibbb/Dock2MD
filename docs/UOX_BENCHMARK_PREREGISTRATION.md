# Pre-Registration — Urate Oxidase Chemistry-Fidelity Benchmark

> **Wording note (2026-10-31).** Where this document says "pre-registered" or "pre-registration", read "pre-specified": the design was fixed in a version-controlled file before its data, but the repository was private, so no public, independently timestamped record exists. The word is kept as the record of what was written. See the standing note in the evidence map of `docs/evidence/EVIDENCE_LEDGER_part4.md`.

**Status: PRE-REGISTRATION, 2026-09-02. Nothing has been built and
nothing has been run.**

This document fixes the design, endpoints, thresholds and stopping rules
of a two-arm comparison **before** any system is constructed. Its value
is its position in history: it must be committed, and land, before the
first arm exists. A criterion added after results are seen is not a
criterion.

Three items remain **OPEN** and are marked as such. **The run must not
start while any OPEN item is unresolved**, and each must be closed in its
own commit that precedes the build.

## 1. Amendment rule

Binding on this document, and modelled on `ZN_MODEL_ACCEPTANCE_CRITERIA.md`
§1, which this project has already used successfully.

- A threshold may be **tightened** at any time.
- A threshold may **never be loosened**, and no criterion may be removed
  or replaced, because a result missed it.
- An amendment is permitted where a criterion is shown *unable to detect
  a real failure* — a defect in the instrument, not a candidate missing a
  bar. Any such amendment states plainly what was known at the time.
- Amendments land in their own commit, never alongside results.

## 2. System

**PDB 4N3M** — joint neutron/X-ray structure of urate oxidase (UOX) in
complex with 8-azaxanthine (`AZA`), X-ray component 1.9 Å.

> Oksanen E, Blakeley MP, El-Hajji M, Ryde U, Budayova-Spano M. *The
> neutron structure of urate oxidase resolves a long-standing mechanistic
> conundrum and reveals unexpected changes in protonation.* PLoS One
> 2014;9:e86651.

Selected because it satisfies, simultaneously, every requirement that
disqualified the previous exemplar:

| Requirement | Status |
|---|---|
| Ligand protonation directly observed | Neutron; exactly two deuteriums, `DN1` and `DN9` |
| Bound state differs from conventional preparation | **N3 monoanion (−1)** vs neutral from every route tested |
| No metal in the ligand's first shell | Na at 45.8 Å, Cl at 3.44 Å — neither coordinating |
| No cofactor | UOX is cofactor- and metal-independent |
| Known biology with a measurable endpoint | Uricase mechanism; catalytic triad and π-stacking defined |

The monoanion assignment is confirmed twice and independently: measured
here from the deposited deuterium positions, and stated in the literature
as *"the species in the active site was the N3 monoanion of
8-azaxanthine."*

**Oligomeric state — dimer, and this is not optional.** The active site
lies at a protomer interface. Measured on the BIOMT-expanded assembly,
five residues from the neighbouring copy fall within 5 Å of the ligand —
`TYR8, ILE54, ALA56, THR57, ASP58` — and **Thr57 is part of the
K10–T57–H256 catalytic triad**. A monomer model is therefore invalid.
Copies 3 and 4 contribute nothing, so a **dimer is the minimum valid
model**, which also matches the published precedent.

## 3. The two arms

Both arms start from the **same crystal coordinates**. The only intended
difference is how the ligand's chemical state is established.

| | Reference arm | Conventional arm |
|---|---|---|
| Ligand chemistry | **N3 monoanion, −1**, as observed in 4N3M | **Neutral**, as produced by conventional preparation |
| Source | Curated from the neutron structure | Geometry perception + pH model from the pose |
| Coordinates | crystal | crystal (identical) |

The conventional arm's neutrality is **measured, not assumed**: the CCD
ideal for `AZA` is `C4H3N5O2`, net 0, and `obabel -h`, `obabel -p 7.0`
and `obabel -p 7.4` all return net 0 from the pose geometry.

### 3.1 Arm isolation, and the one declared exception

Identical across arms: receptor structure and protonation, ligand heavy-atom
coordinates, box, water model, salt concentration, force field, protocol,
stage lengths, and seed.

**Declared exception.** The arms differ in ligand formal charge (−1 versus
0), so the neutralising counterion count differs by one. This is
unavoidable and is disclosed rather than hidden. Any other difference
between the arms is a **benchmark defect** and must halt the run, not be
absorbed as noise.

The exception is declared as *unavoidable*, which is a different claim
from *harmless*. This document does not assert that a one-ion difference
has no effect; it asserts that it cannot be removed and is therefore
reported. Treating "small" as licence to stop looking is the failure mode
this section exists to prevent.

### 3.1.1 Verification that no further asymmetry entered (added 2026-09-02)

**Amendment, tightening only, per §1.** Added after review observed that
declaring an asymmetry is not the same as verifying no others exist —
§3.1 named a halt condition without specifying how a violation would be
detected, which made it unenforceable. No results existed when this was
written; nothing has been run.

Before production, the two prepared systems are compared directly, and
**every difference must appear in this list or the run halts**:

| May differ | Expected difference |
|---|---|
| Ligand hydrogen count | exactly one (the N3 proton) |
| Ligand formal charge | −1 versus 0 |
| Ligand partial charges | as derived; recorded, not constrained |
| Counterion count | exactly one, in the direction that neutralises |

**Must be identical, and each is checked explicitly:**

- receptor atom count, residue list, and chain composition;
- ligand **heavy-atom** count, elements, and coordinates;
- box vectors and volume;
- water molecule count;
- force-field selection and water model;
- every `.mdp` file — compared **byte for byte**, not by inspection;
- the random seed.

The comparison is performed on the **compiled systems and the generated
inputs**, not on the YAML that produced them — a configuration that reads
identically can still produce divergent systems, which is the standing
lesson of this project's own DD-157 correction (a `define` directive is
not proof of a term in the compiled artifact).

A difference outside the table is a benchmark defect: **halt, report, and
do not proceed by adjusting the table.**

## 4. Protocol

Matched to the published precedent for this exact complex:

> McGregor L, Földes T, Bui S, Moulin M, Coquelle N, Blakeley MP, Rosta E,
> Steiner RA. *Joint neutron/X-ray crystal structure of a mechanistically
> relevant complex of perdeuterated urate oxidase and simulations provide
> insight into the hydration step of catalysis.* IUCrJ 2021;8(1):46–59.
> DOI 10.1107/S2052252520013615.

| Parameter | Value | Basis |
|---|---|---|
| Model | UOX dimer | precedent; and required by §2 |
| Force field / water | ~~CHARMM / TIP3P~~ → **AMBER14SB + GAFF2/AM1-BCC / TIP3P** | **AMENDED 2026-09-03, see §4.1** — the precedent's force field cannot represent the reference arm's chemistry |
| Receptor protonation | **observed (neutron); His104 heuristic** | **AMENDED 2026-09-03, see §4.2** — was unspecified; pdb2gmx's heuristic had mis-assigned catalytic His256 |
| Trajectory length | **100 ns** | precedent |
| Independent trajectories | **2 per arm** | precedent |
| Conditioning discarded | **first 25 ns** | precedent |
| Analysed window | **75 ns per trajectory** | derived |
| Total production | **400 ns** (2 arms × 2 runs × 100 ns) | derived |

**100 ns is adopted as a matched precedent, not as a claim of sufficient
sampling.** The claim this document makes is narrower and is tested in
§7: that *our specific endpoints* are adequately sampled within the
analysed window. The precedent's own observables were torsional and
hydration quantities, which are more sampling-hungry than ours; that
argues 100 ns is conservative here, but it is an argument, not a
measurement, and does not substitute for §7.

### 4.1 Amendment — force field (2026-09-03)

**Amended under §1's third clause:** *"An amendment is permitted where a
criterion is shown unable to detect a real failure — a defect in the
instrument, not a candidate missing a bar."*

**What was known at the time**, stated plainly as §1 requires. Measured
and recorded as `EV-UOX-001`–`004` in `docs/EVIDENCE_LEDGER.md`, from
real CHARMM-GUI / CGenFF 4.0 jobs retained under
`benchmark_data/Validation_MD_Simulation/charmm_gui_jobs/`:

- CGenFF parameterized the reference arm's **N3 monoanion as neutral** —
  `RESI az1 0.000`, atom charges summing to `-0.0000` for a molecule of
  formal charge −1 — with **no warning of any kind**. The mechanism is a
  single mis-typing: the deprotonated N3 was assigned `NG2D1`, a neutral
  sp² imine nitrogen.
- The declaration was not at fault and this was checked before concluding
  anything. The charge is declared and survives at **every** stage before
  CGenFF: the SDF's standard `M  CHG  1   4  -1`, CHARMM-GUI's internal
  `UNITY_ATOM_ATTR charge -1`, a mol2 partial-charge column summing to
  exactly **−1.0000**, and CHARMM-GUI's own perceived structures
  returning canonical SMILES `O=c1[n-]c2[nH]nnc2c(=O)[nH]1` with formal
  charge −1. A mol2 upload and an SDF upload gave byte-identical results.
- The failure is **specific to the anion, not the scaffold**: the neutral
  species returns param penalty **3.000** and charge penalty **1.690**
  (0/14 atoms above 10), against **102.900** and **42.828** (9/13 above
  10) for the anion. CGenFF's own guidance treats penalties above 50 as
  requiring validation and optimization, so the anion is unreliable even
  setting the charge aside.

**Why this is an instrument defect and not a result.** State the defect
precisely, because a loose statement of it would be wrong in a way that
matters.

The defect is one of **representation, not detection**: the
parameterization stack **could not faithfully represent the required
anionic state**, despite receiving an input carrying a −1 formal charge
through three independent encodings. It emitted a neutral molecule and
returned it as the one it was given.

CGenFF did **not** fail to detect a problem. Its penalty score of 102.900
was a loud, quantified signal that it was struggling, and that signal is
part of how this was caught at all. The tool was honest about its
uncertainty while silently emitting the wrong formal charge — two
distinct behaviours, one a success and one a failure, and the evidence
trail must not blur them. Losing that honest signal is itself recorded
below as the second accepted cost of moving away from it.

What §1's clause applies to is the **criterion**, not CGenFF's
self-reporting. Under CHARMM/CGenFF both arms would carry a neutral
ligand; the arms would then be *identical in the only respect this
benchmark varies*, so §7's primary endpoints could not register a
chemistry difference **even if one existed**. That is a criterion
rendered unable to detect a real failure by the instrument beneath it,
which is what the clause permits an amendment for.

The criterion is not being loosened because a result missed it — no
result exists yet, and none was consulted.

**The replacement, and what it costs.** AMBER14SB + GAFF2/AM1-BCC, water
model unchanged at TIP3P. Verified on the same reconstructed ligand:
net charge **−1.0000**, with the charge delocalized across the carbonyl
oxygens and ring nitrogens (most negative O6 −0.698, N1 −0.624, N3
−0.463, O2 −0.433) as a deprotonated cyclic amide should be — a
physically sensible anion, not merely a correct sum.

Three costs are accepted explicitly rather than discovered later:

1. **The precedent's force field is no longer matched.** Every other
   protocol parameter still is — dimer model, 100 ns, 2 independent
   trajectories per arm, first 25 ns discarded, 400 ns total. §4's
   opening claim narrows from "matched to the precedent" to "matched to
   the precedent except in force field, for the stated reason".
2. ~~**The parameterization quality signal is lost.**~~ **Corrected
   2026-09-03 — this cost was overstated and is largely retained.** The
   original text claimed `antechamber` emits no equivalent of CGenFF's
   penalty scores. That is **false**: `parmchk2` writes a penalty score
   against every parameter it could not take by exact analogy, and the
   `.frcmod` for both arms carries them. Measured:

   | | CGenFF | GAFF2 / `parmchk2` |
   |---|---|---|
   | anion, max penalty | **102.9** | **31.9** |
   | neutral, max penalty | **3.0** | **31.9** |
   | asymmetry between arms | **~34×** | **none** |

   So the diagnostic survives, and it says something the CHARMM route
   could not: **GAFF2 treats the two arms comparably.** The single
   highest-penalty term (31.9) is the *same* improper dihedral in both,
   and the anion carries one extra flagged term (`nd-cc-o`, 23.5). Under
   CGenFF the anion was penalised 34× worse than the neutral form, which
   is precisely the bias that made it unusable here.

   The residual cost is narrower and is kept: the two schemes' penalties
   are **not on a common scale**, so "31.9 in GAFF2" cannot be compared
   against "102.9 in CGenFF" as if they measured the same thing. Only the
   within-scheme comparison between arms is meaningful.

   Recorded because the original claim was wrong in a *reassuring*
   direction — it made the amendment sound more costly than it is — and
   an error in that direction still has to be corrected.
3. **AM1-BCC is less well validated for delocalized heteroaromatic
   anions** than for neutral drug-like molecules. The charges above look
   chemically correct; that is an inspection, not a validation.

**Nothing else changes.** §2's system, §3's arms and their isolation
rule, §6's gate, §7's endpoints and §8's success criterion and binding
failure branch are untouched. The construction qualification is re-run on
the amended stack before anything else proceeds.

### 4.2 Amendment — receptor protonation source (2026-09-03)

This document did not say where the receptor's protonation came from.
§3.1 required it to be *identical across arms*, and it was, but identity
is not fidelity: both arms can share the same wrong answer. They did.

**What was found.** The receptor reached `pdb2gmx` with every histidine
named generically `HIS`, so their states were assigned by pdb2gmx's
hydrogen-bond heuristic. Nine of eleven happened to match the neutron
observation. **His256 — the H of the K10–T57–H256 catalytic triad this
document names in §2 — did not:** observed with the proton on ND1, it
was being assigned NE2–H.

The cause was a step that is correct in isolation. 4N3M's deuteriums are
stripped during system construction because no force field names a
deuterium (the ligand-side sibling of this problem is DD-209). But those
deuteriums *are* the protonation observation; nothing else encodes which
nitrogen carries the proton. Stripping them silently converted a
measured quantity into a predicted one, at the residue where it matters
most, in a structure chosen precisely because the quantity is measured.

**What is now specified.** Receptor histidine protonation is taken from
the 4N3M neutron observation and written explicitly into the receptor as
`HID`/`HIE`/`HIP` before it is passed to the package. The mapping is
derived from the deposited D positions, never transcribed. Exactly one
histidine, **His104**, carries no D on either nitrogen; its state is
therefore *unobserved rather than known*, and it is deliberately left
generic for pdb2gmx to assign and disclosed as the single heuristically
assigned residue. Absence of observation is not evidence of a state.

**This amendment only tightens.** It replaces an unstated choice with a
stated one, and replaces a heuristic with a measurement. It adds no
freedom: the arms remain bound by §3.1, and receptor `ATOM` records are
verified byte-identical between them.

**Nothing else changes.** §2's system, §3's arms and their isolation
rule, §6's gate, §7's endpoints and §8's success criterion and binding
failure branch are untouched. The 25 ns technical gate is re-run from
the start on the corrected receptor; the two partial runs made on the
generic-`HIS` receptor are superseded and are not used for anything.

Measurement, residue-level detail and post-correction verification are
recorded as `EV-UOX-006` in `docs/EVIDENCE_LEDGER.md`.

## 5. What counts as a replicate

**The independent trajectories are the replicates.** There are two per
arm.

The dimer carries **two active sites per trajectory**, and both will be
measured — but **the two sites within one trajectory are not statistically
independent replicates** and must never be reported as such. They share a
box, a thermostat and a starting configuration.

Their legitimate use is as an internal consistency check: whether an
observed effect reproduces across both sites of the same run. An effect
appearing at one site and not the other in the same trajectory is a
finding about the measurement, not a halved sample.

## 6. Qualification gate — 25 ns, technical only

Before committing the production budget, run the 25 ns conditioning phase
for both arms and evaluate it as a **technical gate only**.

It exists to catch preparation, parameterization, ligand-retention and
structural failures cheaply. **It is not a biological result and must not
be reported as one, in either direction.** A conditioning phase in which
the reference arm "looks better" is not evidence and does not license
skipping or shortening anything.

Stop and report — do not proceed to production — if either arm shows:

- failed or unstable parameterization, or a refusal from the preparation
  path;
- loss of the ligand from the binding site;
- loss of the dimer interface;
- minimiser or integrator instability, or constraint failures;
- any difference between the arms beyond ligand chemistry and the §3.1
  counterion.

### 6.1 Amendment — diagnostic scope of the gate (2026-09-03)

§6 says the gate is technical only. This amendment says what that permits
in practice, because "technical only" was being read as "look at nothing",
and the gate is supposed to answer a real question: **is a 100 ns
production run likely to yield stable, interpretable sampling?**

**The line is per-arm versus cross-arm, not which observable.** Reading a
quantity *within* one arm to judge whether that trajectory is well behaved
is diagnostics. Comparing the same quantity *between* arms is scoring the
hypothesis, whatever the quantity is called. This distinction is what
makes the rest of this section coherent: §6 already requires checking for
"loss of the ligand from the binding site", which cannot be done without
looking at the ligand.

**Must not be inspected, computed or reported at the gate**

- H5 occupancy (ARG176.NH1 → ligand N3), and the pre-registered
  expected-interaction occupancies generally;
- `reference_interactions` scoring of any kind;
- **any cross-arm comparison of any endpoint quantity** — including
  primary endpoint 2 (`ligand_rmsd`) and secondary endpoint 3 (W1), both
  of which appear in the diagnostic list below and are permitted there
  *per arm only*;
- any analysis whose output reveals whether the reference arm is
  outperforming the conventional arm under the benchmark hypothesis.

**Analysed, per arm, as diagnostics**

1. *Global stability.* Protein backbone RMSD and whether it approaches a
   plateau; potential-energy stabilisation; temperature stability;
   pressure and density behaviour; any systematic drift.
2. *Ligand behaviour.* `ligand_rmsd` read as retention and settling, not
   as a score: does the ligand remain in a physically reasonable pose, is
   there major translation, rotation or a binding-mode change, and is it
   drifting continuously or stabilising?
3. *Active-site structural integrity, without scoring.* W1 retention and
   positional stability in the peroxo hole; integrity of the active-site
   architecture; major residue or ligand rearrangement; ligand
   orientation relative to the starting crystallographic pose; and any
   structural event that would make a 100 ns occupancy comparison hard to
   interpret later.
4. *Time dependence.* Blocks of 0–5, 5–10, 10–15, 15–20 and 20–25 ns,
   asking of each diagnostic observable whether it is approaching a
   plateau or still drifting systematically.

**Required verdict**, one of: **PASS** (stable, suitable for 100 ns
production) / **PASS WITH WARNING** (usable, evidence of slow settling) /
**WARNING** (100 ns may be insufficient, or interpretation may be
difficult) / **FAIL** (instability or structural behaviour needs
investigation before production).

The report must also answer explicitly: *based only on non-endpoint
diagnostic observables, does the 25 ns trajectory give evidence that a
100 ns production trajectory is likely to sample stably and
interpretably?* That answer **must not be converted into a prediction**
about H5 or about the §8 success criterion. A conditioning phase that
"looks promising" remains not evidence, in either direction.

## 7. Endpoints

### Primary

1. **Occupancy of the experimentally supported protein–ligand
   interactions**, per frame over the analysed window.
   **[OPEN-1]** The interaction set itself is not yet fixed — see §9.
2. **Ligand pose stability** — ligand heavy-atom RMSD to the crystal pose
   after receptor superposition.
   **[BLOCKER-1]** Not currently measurable — see §9.

### Secondary

3. W1 catalytic-water retention and position. The precedent identifies a
   structured water in the peroxo hole, stabilised by Thr57 and Asn254
   from *different* protomers, making an O–H···π contact with the ligand.
4. Active-site conformational distributions (Thr57, Asn254 torsions), for
   comparison against the precedent.

**W1 is explicitly secondary and explicitly not a success requirement.**
It is scientifically interesting and it is a plausible modelling risk — a
structured water that leaves changes the site. Neither fact makes it a
gate. **Success or failure of this benchmark must not depend on W1
behaviour**, and a result must not be reinterpreted around it after the
fact.

### Convergence, tested rather than assumed

For each primary endpoint, on each trajectory:

- **cumulative average** over the analysed window, inspected for a
  stable plateau;
- **block averaging** with increasing block size, to estimate the
  statistical error and confirm it is not still shrinking with block
  length at the end of the window.

An endpoint whose cumulative average has not plateaued within the
analysed window is reported as **not adequately sampled**, and no
comparative claim is made on it. Extending the run is permitted; silently
reporting an unconverged endpoint is not.

## 8. Success criterion and the failure branch

**[OPEN-2] RESOLVED 2026-09-03.** The shape was fixed at pre-registration;
the anchor and the numbers are fixed here, before any trajectory of
either arm exists.

### Primary anchor interaction

**H5 — `ARG176(A).NH1 → AZA.N3`.**

H5 is selected because **N3 is the directly altered chemical site**
between the experimentally observed monoanionic reference state and the
conventionally prepared neutral state. The conventional preparation
protonates N3, converting the reference state's hydrogen-bond **acceptor**
into an **N–H donor** — so Arg176's `NH1`, itself a donor, is left
opposing it across 3.00 Å.

That N3 is where the conventional route's third proton actually lands was
**measured from that arm's own prepared ligand**, not assumed:
`docs/UOX_EXPECTED_INTERACTION_SET.md` §6 flagged it as an inference to
be checked, and all three routes §3 names put hydrogens on N1, N3 and N9.

### Primary success criterion

Following the pre-specified conditioning period, H5 occupancy must be:

| | requirement |
|---|---|
| Reference arm | **≥ 50%** |
| Conventional arm | **≤ 20%** |
| Reference − conventional | **≥ 30 percentage points** |
| Reproducibility | **all three, in both independent trajectories** |

Absolute levels are required alongside the difference deliberately. A gap
alone cannot distinguish 95%-vs-60% from 35%-vs-5%, and those are
different scientific claims; an interaction that *inverts* should be
majority-present in one arm and minority in the other.

**Failure to satisfy this criterion is a reportable negative result.** It
does not license extension of production trajectories, replacement of the
anchor interaction, modification of the threshold, or promotion of a
secondary endpoint to primary status.

### What a positive result does and does not show

A positive H5 result demonstrates that **the chemical distinction
survives into dynamics** — that the prepared protonation state is not
annealed away over the analysed window.

It does **not**, on its own, show that the distinction *propagates*.
That is what the broader expected interaction set tests: endpoint 1
already measures all six hydrogen bonds and the stack, so whether the
effect reaches interactions that do not trivially follow from the
protonation is measured, and is simply not the success gate.

The two questions are kept separate on purpose. H5 is the causal test and
is expected to be the easier one; if even H5 shows no difference, the
premise is in serious doubt.

**The failure branch is binding.** If the conventional arm performs
equivalently, that is a **reportable result** — chemistry-aware
reconstruction did not measurably change trajectory-level behaviour for
this system. It is not grounds to extend the run, change the endpoint,
switch the anchor interaction, or promote a secondary endpoint to
primary.

### 8.1 Amendment — execution order, and what may stop production (2026-09-03)

**Execution order.** Production runs
`Arm1-R1 → Arm2-R1 → [interim inspection] → Arm1-R2 → Arm2-R2`,
rather than completing both replicas of one arm before starting the
other. This yields one complete arm-versus-arm comparison earlier.

It is a **scheduling change only and changes no trajectory.** Replica
seeds are deterministic — replica *k* receives `seed + k - 1` — so
`Arm1-R1` is bit-identical whether it runs first or third. Nothing in
§3.1, §4 or §7 is affected.

**No result-based early stop.** An earlier proposal in discussion would
have stopped production if the first replica pair failed to reach
reference ≥50%, conventional ≤20%, Δ ≥30 percentage points. **That rule
is rejected and must not be applied.**

It is formally true that failing the first pair makes "reproduced in both
independent trajectories" unreachable. It is nonetheless the wrong rule,
because it ends the experiment at *n* = 1 with no way to distinguish a
real absence of effect from one unlucky trajectory. The replicas exist
precisely to measure that stochastic variation; using the first one as a
gate on whether to collect the second inverts their purpose and turns
replica 2 into optional confirmation, run only after a favourable look.
The resulting negative would be uninterpretable, and the saving — one
pair of trajectories — does not buy enough to justify weakening the
replication logic the benchmark rests on.

**Replica 2 is part of the pre-registered evidence structure, not a
confirmation step contingent on replica 1.**

**What may stop production.** Only technical or scientific *invalidation*
— conditions under which the remaining replica could not rescue the
interpretation because the experiment itself is broken:

- the ligand permanently leaves the binding site;
- the active site collapses;
- a topology or parameterization defect is discovered;
- a trajectory becomes technically invalid;
- the two arms are found not to differ in the intended chemistry.

An ordinary negative or ambiguous result from the first pair is **not** on
this list and does not stop anything. The interim inspection follows the
frozen analysis plan; absent an invalidation condition above, the second
pair runs.

**This amendment only tightens.** It removes a discretionary early stop
and adds no freedom: §7's endpoints, §8's success criterion and its
binding failure branch are untouched.

## 9. OPEN items — the run must not start while any remains open

**Status as of 2026-09-03: all four items below are closed.** Every one
was closed *before* any trajectory of either arm existed, and each in its
own commit, so the ordering is checkable with
`git merge-base --is-ancestor` rather than asserted.

**[BLOCKER-1] ~~Ligand RMSD is not measurable in the current codebase.~~
RESOLVED.** Closed by the dedicated `ligand_rmsd` capability (PR #73).
Implementation confirmed the vocabulary decision it was designed around:
a general `rmsd_selection` key would have superposed *and* measured on
the same atoms, silently reporting the ligand's **internal conformational
change** to a caller who believed they had measured **pose drift**. The
capability superposes on the receptor and measures on the ligand.

**[OPEN-1] ~~The expected interaction set is not yet enumerated.~~
RESOLVED.** `docs/UOX_EXPECTED_INTERACTION_SET.md` (PR #74) fixes six
hydrogen bonds and one stack at atom level, measured from 4N3M's own
BIOMT-expanded assembly with observed neutron deuterium positions, plus
the per-frame occupancy criteria. Two components this section originally
named were **excluded on measurement**: Asn254 makes no hydrogen bond to
the ligand (its ND2 deuteriums point at `CL402`), and the catalytic triad
does not contact the ligand *as a triad* — Thr57 reaches it through its
backbone amide, which is H6. Both exclusions are tightenings: each would
otherwise have entered the endpoint as a component absent from the
crystal, scoreable only as a loss.

**[OPEN-3] ~~The peroxo hole's occupant is unresolved.~~ RESOLVED.**
Raised by OPEN-1's measurement work and closed by
`docs/UOX_OPEN3_CHLORIDE_RESOLUTION.md` (PR #79): `CL402` is a
condition-dependent competitive inhibitor from that crystal's 0.1 M NaCl,
removed, with the peroxo hole modelled using W1's experimentally observed
geometry from chloride-free 7A0L. Applied identically to both arms.

**[OPEN-2] ~~The success threshold is not yet fixed.~~ RESOLVED
2026-09-03**, in its own commit, before any trajectory exists. Anchor
**H5** (`ARG176(A).NH1 → AZA.N3`); reference ≥ 50%, conventional ≤ 20%,
difference ≥ 30 pp, all three reproduced in both independent
trajectories. Full statement and rationale in §8.

### To verify during qualification, not blocking

- Whether the CHARMM/CGenFF path parameterizes an anionic heteroaromatic
  correctly, and whether the intended −1 survives into the topology.
- The `ACE` acetyl cap on residue 0 will be silently stripped by the
  receptor-derivation path (`MD_PATH_SUPPORT_GAPS.md` G2). Almost
  certainly harmless for a terminal cap; recorded as a known deviation
  rather than discovered later.

## 10. What this benchmark does not claim

- It does not claim 100 ns captures the complete biology of this system.
- It does not claim conventional preparation is erroneous — the neutral
  species is a defensible description of an isolated ligand. The claim
  concerns the difference between an isolated-ligand description and an
  experimentally observed bound state.
- It does not generalise from one complex. One system demonstrates; it
  does not validate.
- It makes no claim about any endpoint reported as not adequately sampled
  under §7.

## 11. Amendment — provenance of §3's Open Babel measurement (2026-09-29)

**Amendment, clarifying only, per §1.** No threshold, criterion, endpoint,
arm definition or piece of text above is changed; §3 stands as written.
This amendment was made after the campaign completed and after every result
existed, and it says so plainly. It changes nothing about any result.

**What §3 said.** *"`obabel -h`, `obabel -p 7.0` and `obabel -p 7.4` all
return net 0 from the pose geometry."* The sentence did not record which
Open Babel build was measured.

**What is now known (2026-09-29).**
- The conventional ligand that production actually used was generated with
  `obabel -p 7.4` under **Open Babel 3.2.1**. It is exactly the species §3
  specifies: neutral C₄H₃N₅O₂, net 0, hydrogens on N1, N3 and N9. Its input
  file is preserved byte-identically in
  `experiments/UOX_4N3M/provenance/production_inputs/` (SHA256 `ebfe4c60…`).
  The 3.2.1 build was present through an unplanned installation (DD-221,
  DD-245).
- The build the project's environment files declare, conda-forge
  `openbabel` **3.1.1**, reports itself as "3.1.0". From the same input,
  `obabel -p 7.4` under that build returns a **+1 species** (13 atoms,
  hydrogens on N1 and N3), not net 0 (`EV-UOX-007` addendum). §3's
  sentence therefore holds for the historical 3.2.1 build. It does not hold
  for `-p 7.4` under the declared build. The other two modes were not
  recorded under the declared build and no claim is made about them here.

**Consequences.**
- The executed arms match this pre-registration: the neutral species of §3
  and the §3.1.1 asymmetry, verified before production.
- The simulations are reproducible from the preserved input files. The
  neutral input cannot be regenerated from the pose with the §3 command in
  the declared environment.
- Nothing in §7 or §8, and no reported value, depends on that regeneration.
  The +1 species is not an arm of this benchmark and was never simulated.
