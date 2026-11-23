# Urate oxidase chemistry-fidelity benchmark — the campaign record

> **Wording note (2026-10-31).** Where this document says "pre-registered" or "pre-registration", read "pre-specified": the design was fixed in a version-controlled file before its data, but the repository was private, so no public, independently timestamped record exists. The word is kept as the record of what was written. See the standing note in the evidence map of `docs/evidence/EVIDENCE_LEDGER_part4.md`.

This is the one document that describes the whole UOX run: what it asked, how
the system was built, what went wrong on the way, how the data was to be
analysed, how it was run, and what it found. It replaces eight separate files
(the list is in "Where each part came from" below).

Read the **pre-registration**, [`UOX_BENCHMARK_PREREGISTRATION.md`](UOX_BENCHMARK_PREREGISTRATION.md),
alongside it. That one stays a separate file, deliberately: it is the frozen
authority, every other part defers to it, the evidence ledger cites it, and
`experiments/UOX_4N3M/validate_production_configs.py` parses it.

## What the campaign asked

Does preparing a ligand as the state neutron diffraction actually observes
change what a simulation shows? The system is urate oxidase (PDB 4N3M, the A+B
dimer) with 8-azaxanthine bound. Two arms differ in exactly one thing:

- **Reference arm.** The N3 monoanion (net −1), produced by the package itself
  (`dock2md reconstruct-ligand`). This arm is the claim under test.
- **Conventional arm.** The neutral form that conventional routes produce
  (`obabel -p 7.4`). This arm is the baseline.

Four runs: two arms × two replicas × 100 ns, seeds 20260903 and 20260904,
AMBER14SB + GAFF2/AM1-BCC + TIP3P. The first 25 ns of each run is discarded;
the analysed window is 25–100 ns.

## What it found

The result is recorded in the evidence ledger as **`EV-UOX-009`**, with the
provenance addendum of 2026-09-29 and a second addendum correcting one printed
rounding. This summary does not replace it; quote the ledger.

- **The pre-registered success criterion was met in both replicas.** The anchor
  is H5, `ARG176(A).NH1 → AZA.N3`. Reference occupancy was 0.992134 and
  0.991601; conventional was 0.000133 and 0.000000; contrasts of 99.20 and
  99.16 percentage points against thresholds of ≥ 50 %, ≤ 20 % and ≥ 30 pp.
  Replicas were never pooled.
- **The convergence rule qualifies that result, and the qualification is part
  of it.** Only H3 is adequately sampled in all four trajectories. For H5 the
  conventional replica 1 is not adequately sampled, so no comparative claim may
  use it; replica 2 is adequate for H5.
- **The central caveat.** Classical MD cannot transfer a proton, so the N3
  protonation state is an input to each arm, not an observable. H5 is not a
  validation of the protonation state; it is a test of the structural
  consequences of having imposed it.
- **Exploratory, labelled as such.** The perturbation is localised to Arg176
  (it moves 1.77 Å; every other declared partner moves ≤ 0.12 Å).
- **Not measured.** W1 (the catalytic water) and the Thr57/Asn254 torsions were
  not measured: a recorded storage trade and an unfrozen definition
  respectively. They must not be replaced by a proxy.

## How it went, in order

| Date | What happened | Where |
|---|---|---|
| 2026-09-02 | Pre-registration committed. The expected interaction set ([OPEN-1]) and the peroxo-hole chloride decision ([OPEN-3]) fixed, before either arm existed. | pre-registration; Parts 1, 2 |
| 2026-09-03 | Construction qualification. Four real construction failures found and fixed. CGenFF was measured parameterizing the −1 ligand **as neutral**, silently, so the force field was amended to AMBER14SB + GAFF2. | Part 3; pre-registration §4.1 |
| 2026-09-04 | 25 ns technical gate diagnostic. A package defect (periodic-image splitting of the dimer) made arm 1's RMSD explode while every physical observable stayed flat. Root-caused as DD-223; the catalytic-water analysis gap became DD-224. | Parts 4, 5 |
| 2026-09-05 | Gate verdict PASS after both fixes, with no MD re-run. | Part 4 |
| 2026-09-07 | Analysis plan frozen before any production trajectory existed. | Part 6 |
| 2026-09-08 | Production runbook written. | Part 7 |
| 2026-09-13 | Storage blocker resolved; phase 1 launched. | Part 7 |
| 2026-09-20/21 | Stage-2 endpoint computed and frozen. | `EV-UOX-009` |
| 2026-09-29 | Ligand-preparation provenance addenda: the neutral comparator was generated under Open Babel 3.2.1, which the declared environment does not reproduce. | pre-registration §11; `EV-UOX-007`, `EV-UOX-009` |
| 2026-10-01 | Campaign closed; the cloud machines were deleted and the data archived. | `GCP_VM_DECOMMISSION_AND_REBUILD.md` |

## Where the data and the frozen artifacts are

- The four runs and their analyses are in the Drive archive described in
  [`GCP_VM_DECOMMISSION_AND_REBUILD.md`](GCP_VM_DECOMMISSION_AND_REBUILD.md),
  which also records the VM configuration needed to run a similar campaign.
- The production ligand inputs of both arms are preserved byte-identically in
  `experiments/UOX_4N3M/provenance/production_inputs/` (reference SHA256
  `3d0290ee…`, neutral comparator `ebfe4c60…`). Reproduce the arms from those
  files; do not regenerate them (see Part 3, §6.1, and the pre-registration §11).
- The frozen Stage-2 artifacts and their hashes are named in `EV-UOX-009`. They
  must not be edited in place.
- Scripts, configs and the machine-readable interaction set are under
  `experiments/UOX_4N3M/`. Some of them cite the former document names below in
  comments and in a free-text `source:` field. They are left as they were
  because the frozen analysis hashed its inputs; use the table below to resolve
  a former name.

## Where each part came from

Eight documents became one, beside the separate pre-registration. The parts are
**unchanged text**: each begins with a box giving its former path, its first commit, and
the exact source blob, and the only edits are demoted heading levels and that
box. Part 8 is the one exception: it is an excerpt, and says what it leaves out.

| Part | Former file | Written | Kind | First commit |
|---|---|---|---|---|
| 1 | `UOX_EXPECTED_INTERACTION_SET.md` | 2026-09-02 | **pre-data**; closes [OPEN-1] | `5d96e6f` |
| 2 | `UOX_OPEN3_CHLORIDE_RESOLUTION.md` | 2026-09-02 | **pre-data**; closes [OPEN-3] | `e21dbbc` |
| 3 | `UOX_CONSTRUCTION_QUALIFICATION.md` | 2026-09-03 | measurement record | `a3a8028` |
| 4 | `UOX_GATE_DIAGNOSTIC_REPORT.md` | 2026-09-04 | measurement record | `6002402` |
| 5 | `UOX_PBC_ROOT_CAUSE_REPORT.md` | 2026-09-04 | measurement record | `6002402` |
| 6 | `UOX_ANALYSIS_PLAN.md` | 2026-09-07 | **pre-data**; frozen | `fce0545` |
| 7 | `UOX_PRODUCTION_RUNBOOK.md` | 2026-09-08 | operations record | `7535fd7` |
| 8 | `UOX_PRODUCTION_HANDOVER.md` (excerpt) | 2026-09-07 | operations record | `fce0545` |

Two further documents were removed earlier in the same cleanup and are not
parts: `UOX_CHARMM_GUI_INSTRUCTIONS.md` (the superseded CHARMM-GUI run sheet) and
`UOX_PRODUCTION_READINESS.md` (the pre-launch storage inventory). Both are in
git history at `0e6c22c`.

**Why the pre-data parts keep their dates.** Parts 1, 2 and 6, and the
pre-registration, are worth something because they were committed before any
production trajectory existed. Part 1 says so itself: "the position of this
commit in history is the evidence". That ordering lives in git history, not in
this file's own date, so the first-commit hashes above are the evidence. Check
one with `git show -s --format=%ad <hash>`; each is a commit made on or before
2026-09-07, six days before production launched on 2026-09-13. The
pre-registration's own first commit is `a1f873b` (2026-09-02).

Two qualifications, so the claim is not stronger than the record. Part 6 was
edited once more on 2026-09-07 (`32baef2`, a correction about what
`radius_of_gyration` measures), still before launch. And the pre-registration
was amended after the data existed: §11 (2026-09-29) records the provenance of
its Open Babel measurement. Its amendments are dated inside it, and
`git log --follow -- docs/UOX_BENCHMARK_PREREGISTRATION.md` lists them.

A reference inside a part to any former file name means the part in this table.
A reference to `UOX_BENCHMARK_PREREGISTRATION.md` means the separate file.

---

> **Formerly `docs/UOX_EXPECTED_INTERACTION_SET.md`.** Pre-data: fixed before either arm existed; closes [OPEN-1].
> First committed `5d96e6f` (2026-09-02). Source: `b213007:docs/UOX_EXPECTED_INTERACTION_SET.md` (blob `6f703574f787`). Text below is unchanged apart from heading levels and this box.

## Part 1 — Expected Interaction Set — Urate Oxidase Chemistry-Fidelity Benchmark

**Closes [OPEN-1] of `UOX_BENCHMARK_PREREGISTRATION.md` §9.**

This document fixes the interaction set named by primary endpoint 1 of the
pre-registration, at atom and residue level, **before any trajectory of
either arm exists**. That ordering is the whole point: an interaction set
assembled after seeing trajectories can be tuned until it agrees with
them, and the endpoint stops being falsifiable. The position of this
commit in history is the evidence, and it is checkable with
`git merge-base --is-ancestor` rather than by assertion.

It does not modify the pre-registration. It supplies the list that §7
endpoint 1 refers to and §9 [OPEN-1] left open. Everything here is
measured from the deposited structure; nothing is transcribed from the
prose of an earlier document, including this project's own.

### 1. How this was derived

From PDB **4N3M** as deposited, expanded to the biological assembly with
the four `REMARK 350` BIOMT operators, which produce copies here labelled
**A** (identity), **B**, **C**, **D**. The ligand analysed is `AZA A 401`,
the copy-A ligand.

4N3M is a joint neutron/X-ray refinement, so hydrogen and deuterium
positions are *observed* rather than placed by a hydrogen-addition tool.
Every hydrogen bond below is therefore measured with a real donor
hydrogen: a D···A distance and an X–D···A angle, not a heavy-atom distance
with an assumed geometry. This is the same property that made 4N3M the
exemplar in the first place, and it applies as much to the protein's
interactions as to the ligand's protonation state.

Criteria used for enumeration, applied to the deposited coordinates:

- **Hydrogen bond**: D···A ≤ 2.6 Å *and* X–D···A ≥ 130°, with donor and
  acceptor on opposite sides of the protein/ligand boundary.
- **Residue proximity**: any heavy atom within 5.0 Å of a ligand heavy atom.
- **Ring stacking**: least-squares planes through the ligand's nine-atom
  ring system and the aromatic ring, compared by centroid separation,
  interplanar angle, perpendicular separation and lateral offset.

The scripts that produce every number in this document are recorded in §8
and depend only on the deposited PDB file, so any reviewer can regenerate
the table without access to this repository's history.

### 2. The assembly, re-measured

The pre-registration states the active site is interfacial and that a
dimer is the minimum valid model. That is confirmed here independently,
not carried forward: within 5.0 Å of the ligand, copy A contributes
`PHE159, LEU170, ARG176, SER226, VAL227, GLN228, ASN254, ILE288` plus
`CL402` and three ordered waters, copy **B** contributes exactly
`TYR8, ILE54, ALA56, THR57, ASP58`, and **copies C and D contribute
nothing whatsoever**. The A+B dimer is therefore both necessary and
sufficient for this active site.

Waters in 4N3M are `DOD` (D₂O), not `HOH`; there are 463 solvent atoms.
Any tooling that finds waters by residue name `HOH` will silently see
none here.

### 3. The expected interaction set

These are the interactions whose per-frame occupancy constitutes primary
endpoint 1. `(A)` and `(B)` denote the protomer copy; `AZA` is the copy-A
ligand throughout.

| # | Donor → acceptor | Heavy-atom d (Å) | D···A (Å) | Angle (°) | Interface |
|---|---|---|---|---|---|
| H1 | `ARG176(A).NH2` → `AZA.O2` | 2.84 | 2.00 | 160 | intra-protomer |
| H2 | `VAL227(A).N` → `AZA.O2` | 2.86 | 2.03 | 164 | intra-protomer |
| H3 | `GLN228(A).NE2` → `AZA.O6` | 2.89 | 2.04 | 177 | intra-protomer |
| H4 | `AZA.N1` (via `DN1`) → `GLN228(A).OE1` | 2.94 | 1.96 | 177 | intra-protomer |
| H5 | `ARG176(A).NH1` → `AZA.N3` | 3.00 | 2.15 | 166 | intra-protomer |
| H6 | `THR57(B).N` → `AZA.N7` | 2.88 | 2.04 | 161 | **inter-protomer** |
| S1 | `PHE159(A)` ring ∥ `AZA` ring | centroid 3.61 | — | interplanar 8.4° | intra-protomer |

For S1 the measured geometry is a centroid separation of 3.61 Å, an
interplanar angle of 8.4°, a perpendicular separation of 3.49 Å and a
lateral offset of 0.91 Å — a near-cofacial parallel stack, essentially
concentric. The ligand's nine-atom ring system is planar to 0.007 Å rms
per atom, so treating it as a single plane is justified rather than
assumed.
`PHE159(A)` is the **only** aromatic ring whose centroid lies within
6.5 Å of the ligand centroid, so S1 is unambiguous.

One further interaction is recorded as **secondary**, consistent with the
pre-registration's treatment of water:

| # | Interaction | Heavy-atom d (Å) | D···A (Å) | Angle (°) |
|---|---|---|---|---|
| W-N9 | `AZA.N9` (via `DN9`) → `DOD633(A).O` | 2.88 | 1.91 | 165 |

`DOD633` is a fully occupied, well-ordered water (B = 18.4 Å², the lowest
of any solvent within 6 Å of the ligand) lying **in** the ligand plane
(perpendicular displacement 0.50 Å, lateral 4.46 Å), hydrogen-bonded to
`ARG176(A).NH1` at 3.39 Å and to three further waters. It is a first-shell
water of the ligand edge. It is **not** the peroxo-hole water W1 of §7
endpoint 3 — see §5.

#### Occupancy, defined now rather than later

For scoring in MD, an interaction H1–H6 is **present in a frame** when the
heavy-atom donor–acceptor distance is ≤ 3.5 Å **and** the donor
hydrogen–acceptor angle is ≥ 130°. S1 is **present in a frame** when the
ring-centroid separation is ≤ 5.0 Å **and** the interplanar angle is
≤ 30°. Occupancy is the fraction of analysed frames in which the
interaction is present, computed per trajectory over the post-discard
window defined by pre-registration §4.

These cutoffs are deliberately looser than the crystallographic criteria
in §1. The tight criteria identify which interactions exist; the loose
criteria score whether a thermally fluctuating trajectory retains them.
Using the enumeration cutoffs as the scoring cutoffs would report decay
that is only thermal motion. Both numbers are fixed here, in advance.

Hydrogen naming will differ between the deposited structure and the MD
topology (`DN1`/`DN9` versus force-field hydrogen names), so occupancy is
evaluated on the donor heavy atom and whichever hydrogen is bonded to it,
not on the deposited atom name.

### 4. What is deliberately excluded, and why

The pre-registration's §9 sketch of this task named "catalytic triad
contacts, Asn254, the π-stacking, and the H-bond network". Two of those
do not survive measurement as *ligand* contacts, and saying so now is the
difference between a falsifiable endpoint and a flattering one.

**Asn254 makes no hydrogen bond to the ligand.** Its closest polar
approach is `ND2` at 3.39 Å to `AZA.N3`, but both of its `ND2` deuteriums
point away from the ligand and towards `CL402` — `DD21···CL` is 2.22 Å.
`OD1` is 5.46 Å from the nearest ligand atom. Asn254 is a genuine
active-site residue and it is 3.39 Å from the ligand, but it contacts the
ligand's *neighbour*, not the ligand. Listing an Asn254–ligand hydrogen
bond in the expected set would have created an endpoint component that
is absent in the crystal and could only ever have been scored as a loss.

**The catalytic triad does not contact the ligand as a triad.** Measured,
`THR57(B).OG1` hydrogen-bonds `LYS10(B).NZ` at 2.89 Å — same protomer as
Thr57 — while `HIS256(A).NE2` is 4.70 Å from `THR57(B).OG1`, too far for a
direct hydrogen bond, and 5.97 Å from the nearest ligand atom. Neither
Lys10 nor His256 falls within 5.0 Å of the ligand in any copy. The triad
is real and it spans the interface, but its ligand-facing member
contributes through the **Thr57 backbone amide** (H6) and through
`OG1`'s contact with the peroxo-hole species (§5) — not through a
triad-to-ligand hydrogen bond. H6 is in the set; a "triad contact" as
such is not.

Excluding these two is a tightening, not a weakening: it removes from the
endpoint the components most likely to be scored as spurious differences.

### 5. Newly surfaced item — the peroxo hole is occupied by chloride

This was found while enumerating the set, and it is recorded here rather
than worked around.

Pre-registration §7 endpoint 3 describes W1 as "a structured water in the
peroxo hole, stabilised by Thr57 and Asn254 from *different* protomers,
making an O–H···π contact with the ligand", taken from the precedent. In
4N3M itself, that site is occupied by **`CL402`, a chloride at full
occupancy**, not by a water:

- perpendicular displacement from the ligand plane **+3.40 Å**, lateral
  offset **0.63 Å** — directly over the ring centroid;
- on the face **opposite** `PHE159(A)`, which sits at −3.49 Å, so the
  ligand is sandwiched between an aromatic ring and an anion;
- hydrogen-bonded by `THR57(B).OG1` at 2.77 Å and `ASN254(A).ND2` at
  3.05 Å (`DD21···CL` 2.22 Å) — **Thr57 and Asn254, from different
  protomers**, which is precisely the description §7 gives of the site.

The site the pre-registration calls the peroxo hole is therefore correctly
identified; only its occupant differs from the precedent. No deposited
water is within hydrogen-bonding distance of both Thr57 and Asn254.

Pre-registration §2 records the chloride as "Cl at 3.44 Å — neither
coordinating". That statement is true in the sense it was made — there is
no metal, and the chloride coordinates nothing — but it reads as
*peripheral*, and the chloride is not peripheral. It is a full-occupancy
anion stacked on the face of the ligand, held by two catalytic residues,
in the site where the mechanism puts O₂.

**This opens a system-setup question that must be settled before either
arm is built, and it is not this document's to settle.** Retaining the
chloride places a −1 anion in van der Waals contact with a −1 ligand in
the reference arm; deleting it leaves the peroxo hole empty at t = 0 and
makes secondary endpoint 3 a question about what fills it. Both are
defensible; they are different experiments. What is not defensible is
deciding it after seeing a trajectory, or deciding it differently in the
two arms — the latter would be an arm-isolation violation under §3.1 and
a halt condition.

Recorded here as **[OPEN-3]**, blocking under the same rule as §9's other
open items. It is raised for the owner's decision and is deliberately not
pre-empted here.

### 6. An observation relevant to [OPEN-2], not a decision on it

Interaction **H5**, `ARG176(A).NH1 → AZA.N3`, has a property the others do
not: the ligand atom is an **acceptor**, and it can only be an acceptor
because N3 is deprotonated. The deposited ligand carries exactly two
deuteriums, `DN1` and `DN9`; the CCD ideal for `AZA` is C₄H₃N₅O₂, three
hydrogens. The conventional arm's neutral species therefore carries one
hydrogen the bound state does not, and on the standard xanthine tautomer
N3 is where it sits — which would turn H5's acceptor into a donor and
oppose two donors across 3.0 Å. H5 would then not merely weaken under
conventional preparation; it would **invert**.

That last step is an inference about what the conventional route
produces, not a measurement, and it is flagged as such: **which nitrogen
actually receives the third hydrogen must be read off the conventional
arm's own prepared ligand** once built, and recorded. If it lands on N7
rather than N3, the reasoning above transfers to a different interaction
and H5's standing as anchor changes. This is cheap to check before any
trajectory and expensive to discover after one.

That makes H5 the structurally obvious anchor. Naming the anchor and
fixing the threshold is [OPEN-2], which the pre-registration requires to
be its own commit, and this document does not make that choice. The
observation is recorded because it was measured here; the decision stays
where §9 puts it.

### 7. Scope

This set defines what is *expected*, from the crystal structure and the
cited literature. It is not a prediction that all of it survives 100 ns in
either arm, and a component lost in **both** arms is a finding about the
force field or the protocol, not about chemistry fidelity. The comparison
in §8 of the pre-registration is between arms, on the same set.

Nothing here relaxes §8's failure branch. If the conventional arm retains
this set equivalently, that is the reportable result.

### 8. Provenance

Every number above is regenerable from the deposited file alone:

```
curl -sSL -o 4n3m.pdb https://files.rcsb.org/download/4N3M.pdb
```

4N3M, joint neutron/X-ray, X-ray component 1.92 Å (`REMARK 2`), one
protein chain in the asymmetric unit, four BIOMT operators,
`AZA A 401` with 13 atoms including `DN1` and `DN9`. Analysis performed
with the BIOMT expansion and criteria described in §1.

Active-site alternate conformations were audited, because an anchor
interaction resting on a partially occupied atom would be a poor choice.
`ARG176(A)` carries an altloc **only on its backbone amide hydrogen**
(alt A, D, occ 0.41 / alt B, H, occ 0.59 — an H/D exchange mixture); its
entire guanidinium group, `NE NH1 NH2` and all four of their deuteriums,
is single-conformer at full occupancy. H1 and H5 are therefore not
altloc-dependent. `GLN228(A)` and `ASN254(A)` each carry one
zero-occupancy backbone `H` (the unoccupied half of the same H/D
mixture), neither within 4 Å of the ligand. `AZA401`, `THR57(B)` and
`PHE159(A)` have no alternate conformations at all.

### 9. Literature

> Oksanen E, Blakeley MP, El-Hajji M, Ryde U, Budayova-Spano M. *The
> neutron structure of urate oxidase resolves a long-standing mechanistic
> conundrum and reveals unexpected changes in protonation.* PLoS One
> 2014;9:e86651.

> McGregor L, Földes T, Bui S, Moulin M, Coquelle N, Blakeley MP,
> Rosta E, Steiner RA. *Joint neutron/X-ray crystal structure of a
> mechanistically relevant complex of perdeuterated urate oxidase and
> simulations provide insight into the hydration step of catalysis.*
> IUCrJ 2021;8:46–59.

---

> **Formerly `docs/UOX_OPEN3_CHLORIDE_RESOLUTION.md`.** Pre-data: decided before either system was built; closes [OPEN-3].
> First committed `e21dbbc` (2026-09-02). Source: `b213007:docs/UOX_OPEN3_CHLORIDE_RESOLUTION.md` (blob `e88b672f582e`). Text below is unchanged apart from heading levels and this box.

## Part 2 — [OPEN-3] — The peroxo-hole chloride: evidence and decision

**Closes [OPEN-3]**, raised in `docs/UOX_EXPECTED_INTERACTION_SET.md` §5 and
blocking under `docs/UOX_BENCHMARK_PREREGISTRATION.md` §9.

**Decision: remove `CL402`, and model the peroxo hole with water, applied
identically to both arms.**

The decision is made on published experimental evidence about what the
chloride *is*, not on structural occupancy and not on what it does to
either arm. §5 records the arm consequences separately and explicitly,
after the decision, because a reader is entitled to check that the
reasoning ran in that order.

### 1. Why occupancy was not sufficient

`CL402` is modelled at full occupancy, 3.40 Å above the ligand ring plane
with a 0.63 Å lateral offset, hydrogen-bonded by `THR57(B).OG1` at 2.77 Å
and `ASN254(A).ND2` at 3.05 Å. That is strong evidence the site is real
and that the chloride genuinely sits in it.

It is not evidence about the *biological status* of the occupant. A
well-ordered ion at a defined site can be a mechanistically relevant
cofactor, a condition-dependent ligand, or a buffer component that
happens to fit a pocket shaped for something else. Occupancy cannot
distinguish these, and treating it as if it could is how a crystallisation
additive becomes a permanent feature of a model.

### 2. The primary structure's own experimental conditions

4N3M was crystallised in **5% PEG 8000, 0.1 M NaCl, 0.1 M Tris·HCl,
pH 8.5** (`REMARK 280`). The entry models exactly one Na and one Cl.

Oksanen *et al.* draw attention to this themselves:

> "It is important to note that the crystallisation conditions included
> 100 mM NaCl."

So the chloride's *presence* is explained by the buffer. That alone still
does not settle its status — an anion supplied by the buffer can occupy a
site that matters. What settles it is what the authors show the chloride
*does*.

### 3. What the primary paper says the chloride does

Chloride in this site is characterised as a **competitive inhibitor**,
and the mechanism of inhibition is explicitly to occupy the site
molecular oxygen would otherwise use:

> "The chloride anion traps the N3 monoanion 8-hydroxyxanthine before any
> electron transfers occur."

> "This means that the inhibitory effect of chloride is not only based on
> replacing the molecular oxygen, but it also blocks the deprotonation of
> the substrate that leads to electron transfer."

And what occupies the site otherwise:

> "When molecular oxygen occupies the W1 site, it can accept the
> electron..."

> "Under anaerobic conditions the molecular oxygen binding site is
> occupied by water."

The site is therefore the O₂-binding peroxo hole; its physiological
occupant is O₂, its anaerobic occupant is water, and chloride is an
*inhibitor* that displaces both.

### 4. The same site, measured across UOX/8-azaxanthine structures

Measured here rather than taken from prose, using one geometric
definition for both entries — the species on the ligand ring face
opposite Phe159, within 4.5 Å of the ring plane and 2.5 Å of the ring
axis. Regenerate with the survey script noted in §7.

| | **4N3M** (Oksanen 2014) | **7A0L** (McGregor 2021) |
|---|---|---|
| Method | joint neutron/X-ray, 1.92 Å | joint neutron/X-ray, **1.33 Å** |
| Ligand | `AZA`, `DN1` + `DN9` only | `AZA`, `DN1` + `DN9` only |
| Crystallisation | 0.1 M NaCl, Tris·HCl pH 8.5 | Tris-**acetate**, PEG, pH 7.6 — **no NaCl** |
| Phe159 face | −3.49 Å | −3.51 Å |
| **Peroxo-hole occupant** | **`CL402`**, occ 1.00, B 30.9 | **`HOH732`**, occ 0.93, B 21.3 |
| perpendicular / lateral | +3.40 / 0.63 Å | +3.37 / 0.42 Å |
| to `THR57.OG1` | 2.77 Å | 2.82 Å |
| to `ASN254.ND2` | 3.05 Å | 3.01 Å |
| Ionic species in entry | Cl⁻, Na⁺ | Na⁺ only |

The site is the same site to within 0.06 Å on every contact. The
*enzyme* is the same, the *ligand* is the same, and the ligand's
protonation is the same. **The only thing that changes is the buffer, and
the occupant changes with it.**

This is the observation occupancy could not supply: chloride at this site
is **condition-dependent**. It appears when chloride is in the
crystallisation liquor and is replaced by the catalytic water when it is
not.

A secondary result worth recording: 7A0L independently confirms the **N3
monoanion** — `DN1` and `DN9` and no third deuterium — at higher
resolution than 4N3M, in a chloride-free crystal. The pre-registration's
central chemical claim now has three independent confirmations rather
than two, and the third is not contingent on the chloride.

### 5. What the precedent itself did

`UOX_BENCHMARK_PREREGISTRATION.md` §4 matches its protocol to McGregor
*et al.* 2021 for this exact complex. That work is 7A0L, and it is
explicit that chloride is an obstacle to studying the real state:

> "Displacement of W1 by chloride in the neutron structures currently
> available precludes obtaining direct information on the catalytic
> water."

They crystallised chloride-free precisely to see W1, report that "W1 is
present as a neutral H₂O molecule" in "the electrostatically positive
peroxo hole above the 8AZA plane", and in their MD:

- modelled **water** in the peroxo hole;
- included **no chloride**;
- added "four K⁺ counterions to neutralize the system" — neutralisation
  only, not physiological salt;
- ran CHARMM/TIP3P, 100 ns, two independent runs.

The protocol this benchmark already committed to copying was run on a
chloride-free system with W1 present. Retaining `CL402` would depart from
the precedent on the single point the precedent was chosen for.

### 6. Decision, and the arm consequences stated separately

**Remove `CL402`. Model the peroxo hole with water. Apply identically to
both arms.**

Classification, in the terms [OPEN-3] asked for: `CL402` is a
**condition-dependent ion of an inhibited state** — buffer-supplied,
mechanistically characterised as a competitive inhibitor, absent from the
same complex crystallised without chloride, and absent from the precedent
this benchmark follows. It is neither a mechanistically relevant
component of the resting complex nor a meaningless packing artifact, and
the middle category is the accurate one.

The sodium is not affected by this decision. `NA401`/`NA402` sits 45.8 Å
away in 4N3M and is present in 7A0L too; it was never part of [OPEN-3].

#### The arm consequence, disclosed rather than used

Removing the chloride also removes an interaction that is **not symmetric
between the arms**: a −1 anion stacked 3.4 Å from the ligand face is a
different electrostatic term against a −1 reference ligand than against a
neutral conventional one. Keeping it would have introduced an
arm-dependent term into what §3.1 requires to be an otherwise identical
environment.

This is recorded because it is true and a reader should know it, and it
is recorded *after* the decision because it played no part in reaching
it. The evidence in §2–§5 is sufficient on its own and points the same
way it would have pointed if the arithmetic had gone the other direction.
Had the evidence supported *keeping* the chloride, the correct action
would have been to keep it and report the asymmetry under §3.1's
declared-exception rule — not to remove it for tidiness.

#### Consequences to carry forward

- Secondary endpoint 3 (W1 retention) becomes **measurable as written**.
  It was previously describing a water that the chosen structure did not
  contain; with the chloride removed and the site solvated, W1 is a real
  observable. It remains **secondary and not a success requirement**.
- §3.1's declared exception is unchanged: the arms still differ in ligand
  formal charge and one counterion, and now in nothing else.
- The expected interaction set (`docs/UOX_EXPECTED_INTERACTION_SET.md`)
  is **unchanged**. It contains no chloride contact — Asn254 was already
  excluded from it, and the reason given there (its `ND2` deuteriums
  point at `CL402`) is a statement about the crystal, not about the
  simulated system. Asn254 stays excluded: it makes no direct hydrogen
  bond to the ligand in the deposited structure, which is the criterion
  the set was built on.

#### Locked

This choice is fixed now, before either system is built, and applies
identically to both arms. It is not to be revisited after seeing a
trajectory, and a difference in outcome between arms is not grounds to
reopen it.

### 7. For the owner — a question this raised, deliberately not decided

7A0L is the same complex, at **1.33 Å** rather than 1.92 Å, chloride-free,
with W1 present, confirming the same N3 monoanion, and it *is* the
precedent structure. Building from 7A0L directly would obtain the
intended state by construction rather than by deleting an ion from 4N3M.

`UOX_BENCHMARK_PREREGISTRATION.md` §2 names 4N3M, and §1 allows
amendments only where they tighten. **Changing the exemplar is not a
tightening**, so it is not proposed here and has not been acted on. It is
recorded because it was found while answering [OPEN-3] and because the
owner may consider it worth an explicit decision. The resolution above
stands on its own either way: whether the system is built from 4N3M minus
the chloride or from 7A0L as deposited, the peroxo hole holds water in
both arms.

### 8. Provenance

- 4N3M and 7A0L as deposited (`files.rcsb.org`), `REMARK 280` for
  crystallisation conditions, `REMARK 2` for resolution.
- Peroxo-hole survey: one geometric definition applied to both entries,
  BIOMT-expanded, script recorded alongside
  `experiments/UOX_4N3M/derive_expected_interaction_set.py`.

> Oksanen E, Blakeley MP, El-Hajji M, Ryde U, Budayova-Spano M. *The
> neutron structure of urate oxidase resolves a long-standing mechanistic
> conundrum and reveals unexpected changes in protonation.* PLoS One
> 2014;9:e86651.

> McGregor L, Földes T, Bui S, Moulin M, Coquelle N, Blakeley MP,
> Rosta E, Steiner RA. *Joint neutron/X-ray crystal structure of a
> mechanistically relevant complex of perdeuterated urate oxidase and
> simulations provide insight into the hydration step of catalysis.*
> IUCrJ 2021;8:46–59. PDB 7A0L.

---

> **Formerly `docs/UOX_CONSTRUCTION_QUALIFICATION.md`.** Measurement record (re-run 2026-09-03; provenance note added 2026-09-29).
> First committed `a3a8028` (2026-09-03). Source: `b213007:docs/UOX_CONSTRUCTION_QUALIFICATION.md` (blob `bc67302a3a33`). Text below is unchanged apart from heading levels and this box.

## Part 3 — UOX benchmark — end-to-end construction qualification

**A zero-MD technical gate, run before any nanoseconds are spent**, so that
the 25 ns stability gate tests physics rather than discovering basic
construction failures.

**Result: both arms build and minimise on the production stack. Four real
construction failures were found and fixed. The force-field blocker that
this gate originally reported is resolved — not worked around: CGenFF was
measured failing and §4 was amended.**

**Re-run 2026-09-03** on AMBER14SB + GAFF2/AM1-BCC + TIP3P, which is now
the pre-registered stack (§4.1 amendment) rather than a path proof, and
with each arm's ligand taken from **its own route** — arm 1 from
`dock2md reconstruct-ligand`, arm 2 from `obabel -p 7.4`.

### 1. The system definition, now fixed

Identical for both arms, receptor-side, and applied once:

| Step | What | Source |
|---|---|---|
| 1 | 4N3M → **A+B dimer** | `dock2md expand-assembly` (DD-203) |
| 2 | **`CL402` removed** | [OPEN-3] |
| 3 | **W1 placed from 7A0L's observed geometry** | `transplant_w1_from_7a0l.py` |
| 4 | Crystallographic D₂O stripped; W1 retained | this document |
| 5 | 17 incomplete side chains rebuilt, per protomer | `rebuild_side_chains.py` |
| 6 | H/D stripped, hydrogens rebuilt by `pdb2gmx` | — |

The arms diverge only at the ligand, and in the one counterion that
divergence forces.

#### W1 was transferred, not invented

Superposition uses the **invariant frame** — the ligand's ring system and
Phe159's ring — and explicitly *not* Thr57 or Asn254, which are what
responds to whatever occupies the site. Fitting on them would drag the
transferred water toward whichever occupant each crystal contained.

That choice was measured, not assumed. Ring alone gives 0.051 Å,
ring + Phe159 **0.049 Å**, adding Thr57's backbone 0.055 Å — the same
answer. Adding Asn254 jumps it to 0.767 Å.

The resulting placement reproduces the site on **unfitted** checks:

| | transferred into 4N3M | as observed in 7A0L |
|---|---|---|
| perpendicular | +3.38 Å | +3.37 Å |
| lateral | 0.39 Å | 0.42 Å |
| to `THR57(B).OG1` | 2.90 Å | 2.82 Å |
| to `ASN254(A).ND2` | 3.04 Å | 3.01 Å |

7A0L is perdeuterated and observed W1's **D1 and D2** directly, so the
water's *orientation* is transferred with its position rather than
guessed — which matters, because this force-field port cannot generate
water hydrogens (§3.2).

### 2. Findings — four real failures the gate caught

**2.1 `pdb2gmx` refuses the deposited structure.** 4N3M's `REMARK 470`
lists 17 residues per protomer with unmodelled side-chain atoms, and
`pdb2gmx` stops on the first: *"the atom OG used in that entry is not
found in the input file."* That refusal is correct and is **not** worked
around with `-missing`, which would build a topology around atoms that do
not exist.

Rebuilding them is *receptor preparation*, which DN-001 rejected as a
package capability precisely because unknown receptor history is the real
risk — so it is an explicit, named step whose output is recorded.
**None of the 34 rebuilt residues is in the pre-registered site** (nearest
are Gln158 and Lys171, sequence-adjacent to Phe159 and Leu170 but outside
it); the script re-checks this and refuses if a site residue is ever
touched.

The missing C-terminal residues 296–301 are **deliberately not modelled**.
That is a real truncation, not an internal gap — so it carries none of the
stretched-peptide-bond risk of DD-154 — and inventing a tail would be
modelling, not preparation.

**2.2 This CHARMM port cannot protonate a crystallographic water.** Its
`solvent.hdb` has entries for H2O2, H3O and TP3M but **none for HOH or
TIP3**, so `pdb2gmx` cannot generate water hydrogens and a retained
crystallographic water must arrive with them. Resolved by transferring
7A0L's observed D1/D2 (§1) rather than by building hydrogens.

**2.3 A retained water placed before the ligand breaks `genion`.**
`pdb2gmx` emits W1 as a `SOL` molecule immediately after the protein;
appending the ligand then leaves `SOL` in two blocks and `genion` refuses:
*"The solvent group SOL is not continuous."* Correct refusal; the fix is
**ordering** — protein → ligand → W1 → bulk — not a flag.

**2.4 (Analysis, not construction.)** The first W1 check reported the
peroxo hole empty. That was a bug in the *check*: both protomers carry a
`PHE159`, and grouping ring atoms by residue number merged two rings into
one centroid 20 Å away. Grouping by contiguous atom blocks fixed it. Worth
recording because it would have failed a perfectly good system, and
because the same trap applies to any per-residue analysis of a multimer.

### 3. What passed

Both arms, from the expanded dimer through to a converged minimisation:

| | reference (monoanion) | conventional (neutral) |
|---|---|---|
| Ligand producer | **`dock2md reconstruct-ligand`** | **`obabel -p 7.4`** |
| Ligand topology | 13 atoms, **Σq = −1.0000 e** | 14 atoms, Σq = 0 |
| Protein topology | charge −0.000 e | charge −0.000 e |
| Solvent | 47 137 waters | 47 133 waters |
| **Counterions** | **1 Na⁺, 0 Cl⁻** | **none** |
| `grompp` | OK | OK |
| EM | converged, F<1000 in **1877** steps | converged in **1762** steps |
| Potential energy | −2.3657 × 10⁶ | −2.3613 × 10⁶ |
| **W1 after EM** | **retained** | **retained** |

The ligand producers are deliberately different and that asymmetry is the
design: arm 1 is the package's **claim**, so its ligand must be the
package's own output; arm 2 is the **baseline** the package is measured
against, so building it outside is correct there.

**§3.1's declared exception is now numerically confirmed rather than
asserted**: the arms differ by exactly one counterion, and by nothing
else.

The intended −1 **survives into the topology** — one of the two things
pre-registration §9 listed to verify at qualification. The other, whether
CGenFF handles an anionic heteroaromatic, is now also answered: it does
not (§4).

#### W1 after minimisation, both arms

| | reference | conventional | 7A0L crystal |
|---|---|---|---|
| perpendicular | +2.93 Å | +3.28 Å | +3.37 Å |
| lateral | 1.30 Å | 1.37 Å | 0.42 Å |
| to `THR.OG1` | **5.40 Å** | 2.77 Å | 2.82 Å |
| to `ASN.ND2` | 2.99 Å | 3.29 Å | 3.01 Å |

**Reproduced.** The first run gave 5.38 Å and 2.76 Å for the same two
numbers, so this is not single-run noise. It is still **not interpreted**,
for the reasons below.

W1 stays in the hole in both. But in the **reference** arm its Thr57
contact lengthens to 5.40 Å during minimisation alone, while the
conventional arm keeps it at 2.77 Å.

**This is flagged, not interpreted.** It is a minimisation rather than
dynamics, on a system whose Asn254 starts in the conformation adapted to
the chloride that [OPEN-3] removed
(its side chain differs from 7A0L's by up to 3.1 Å — a genuine rotamer
difference, neutron-determined in both). Any of those could produce it. It
is recorded here because it is a pre-run observation about the starting
state, and **it must not influence [OPEN-2]**, which remains untouched.

### 4. The force-field blocker, and how it was resolved

This gate originally reported one outstanding blocker: the pre-registered
CHARMM/CGenFF ligand parameterization could not be run locally, so the
first pass used AMBER/GAFF2 as an explicitly labelled path proof.

That blocker is now **resolved by measurement and amendment, not by
working around it.** The CHARMM-GUI / CGenFF route was run for real, on
both arms, and CGenFF was found to parameterize the reference arm's N3
monoanion **as neutral** — `RESI az1 0.000`, charges summing to
`-0.0000`, no warning — while handling the neutral form essentially
perfectly (param penalty 3.000 versus the anion's 102.900). Full evidence,
including the ruling-out of our own declaration as the cause, is
`EV-UOX-001`–`004` in `docs/EVIDENCE_LEDGER.md`.

Under CHARMM/CGenFF **both arms would have carried a neutral ligand** —
identical in the only respect this benchmark varies — so §7's endpoints
could not have registered a chemistry difference even if one existed.
That is an instrument unable to detect the failure it was chosen to
detect, which is exactly the case §1's third clause permits an amendment
for. §4 was amended to AMBER14SB + GAFF2/AM1-BCC + TIP3P in its own
commit, with the three accepted costs stated there — the lost precedent
match, the lost CGenFF penalty diagnostic, and AM1-BCC's weaker
validation for delocalized anions.

**So the stack this gate now runs on is the production stack.** There is
no longer a gap between what was qualified and what will be simulated.

### 5. What this gate does not claim

It does not claim the system is physically stable — that is the 25 ns
gate's job, and it has not been run. It does not claim the pre-registered
force field works. It makes one claim: **the system defined by §1 can be
built, and both ligand states reach a converged minimum with W1 still in
the peroxo hole.**

### 6. Reproducing

```
curl -sSL -o 4n3m.pdb https://files.rcsb.org/download/4N3M.pdb
curl -sSL -o 7a0l.pdb https://files.rcsb.org/download/7A0L.pdb
python3 build_system.py <build-dir> 4n3m.pdb 7a0l.pdb
python3 rebuild_side_chains.py <build-dir>/receptor_dimer_w1.pdb <build-dir>/receptor_fixed.pdb
python3 build_ligand_states.py <build-dir>/ligand_AZA.pdb <build-dir>/ligands
./construction_qualification.sh monoanion -1 <build-dir>
./construction_qualification.sh neutral    0 <build-dir>
```

All under `experiments/UOX_4N3M/`. `--nt 8` is used for `mdrun` on this
machine and is not baked into any shipped code.

#### 6.1 Provenance note (added 2026-09-29; the text above is unchanged)

- **Which route §6 reproduces.** §§1 and 3 record that arm 2's ligand was
  produced by `obabel -p 7.4`, but the command list above does not run that
  route. `build_ligand_states.py` builds both states with **RDKit** from
  the crystal heavy atoms and a declared neutral template (hydrogens on N1,
  N3 and N9), with no Open Babel involved. The `obabel -p 7.4` route is
  `prepare_conventional_ligand.sh`, and it is not listed above.
- **Which build that route needs.** The conventional ligand production
  used was generated by `obabel -p 7.4` under **Open Babel 3.2.1**. Under
  the build the environment files declare (conda-forge `openbabel` 3.1.1,
  self-reporting 3.1.0), the same command on the same input returns a
  **+1 species**, not the neutral one (`EV-UOX-007` addendum). The
  pre-registration's §11 amendment records the same point.
- **What to reproduce from.** The production ligand inputs of both arms are
  preserved byte-identically in
  `experiments/UOX_4N3M/provenance/production_inputs/` (neutral
  comparator SHA256 `ebfe4c60…`). Reproduce the production arms from those
  files; do not regenerate them.

---

> **Formerly `docs/UOX_GATE_DIAGNOSTIC_REPORT.md`.** Measurement record (verdict resolved 2026-09-05).
> First committed `6002402` (2026-09-07; generated 2026-09-04). Source: `b213007:docs/UOX_GATE_DIAGNOSTIC_REPORT.md` (blob `bcaf776662e2`). Text below is unchanged apart from heading levels and this box.

## Part 4 — UOX 25 ns technical gate — §6.1 diagnostic report

**Generated 2026-09-04.** Scope is set by the pre-registration's §6.1
amendment and is deliberately narrow: this asks whether a 100 ns
production trajectory is likely to sample stably and interpretably. It
is **not** evidence for or against the benchmark hypothesis, in either
direction.

**Not inspected.** `interaction_occupancy.csv` and
`frame_interactions.csv` — the pre-registered endpoint quantities —
were not opened. No cross-arm comparison of any endpoint quantity was
made. Each arm is reported on its own; `ligand_rmsd` is primary endpoint
2 and appears below **per arm only**, as a retention diagnostic.

---

### Final Verdict: **PASS** (Resolved 2026-09-05; initial warning cleared)

Initial technical gate on 2026-09-04 yielded a **WARNING** due to two
package-level analysis defects:
1. Trajectory preparation left multimeric complexes split across periodic images (DD-223).
2. Solvent was stripped during preparation, leaving W1 unmeasurable (DD-224).

Both defects were root-caused, implemented into Dock2MD core with regression
tests, and completely re-validated on the existing 25 ns qualification
trajectories without MD re-simulation.

**Does the 25 ns trajectory give evidence that 100 ns will sample stably
and interpretably?** **YES.**
- Molecular dynamics is thermodynamically and structurally sound across both arms.
- The multimeric PBC reconstruction artifact is resolved: zero frames exceed box
  dimensions across all 2501 frames of both arms, and arm 1's 20–25 ns block
  RMSD returned from 1.55 nm to 0.31 nm (continuous with preceding blocks).
- W1 catalytic water site analysis is fully measurable, internally consistent,
  and scientifically interpretable via DD-224.
- The 4 × 100 ns production campaign is cleared to proceed.

This verdict strictly evaluates technical correctness and observable stability.
Per §6.1, it is not converted into any prediction about H5 or about §8's
success criterion.

---

### 1. The finding

Arm 1's protein backbone RMSD and ligand RMSD both explode in the
20–25 ns block, while every physical observable stays flat:

| observable (arm 1) | 15–20 ns | 20–25 ns |
|---|---|---|
| backbone RMSD | 0.2936 ± 0.0286 nm | **1.5514 ± 1.9129 nm** |
| ligand RMSD | 0.1384 ± 0.0318 nm | **1.3532 ± 1.9340 nm** |
| ligand COM displacement | 0.1319 nm | **1.3446 nm** |
| radius of gyration | 0.2132 nm | 0.2133 nm |
| complex SASA | 293.54 nm² | 295.69 nm² |
| temperature | 300.001 K | 299.979 K |
| density | 1005.61 kg/m³ | 1005.70 kg/m³ |

A protein that genuinely moved 1.5 nm would change its radius of
gyration and its solvent-accessible surface. Both are flat to four and
three significant figures respectively. The structure is fine; the
measurement is not.

**The distribution settles it.** Of 501 frames in arm 1's final block:

- median **0.325 nm**, consistent with every preceding block
- **148 frames above 1.0 nm**, maximum **4.73 nm**
- **zero frames between 0.5 and 1.0 nm**

A real structural transition passes through intermediate values. A clean
gap means frames are either read correctly or read as garbage. This is
discrete corruption of ~30% of the block, not physics.

### 2. Cause

The simulation box is **11.49 nm cubic**, half-box 5.75 nm, and the
largest corrupted value is 4.73 nm — a periodic-image displacement, not
a conformational one. The signature is the classic one for a complex
that straddles a periodic boundary: after superposition, RMSD jumps
discretely and flips on and off as the complex diffuses, giving exactly
the bimodal pattern observed.

**Superseded — see `UOX_PBC_ROOT_CAUSE_REPORT.md`.** This section
originally said the pipeline performed no PBC correction. That was
wrong. `trajectory_preparation.py:274` does run
`gmx trjconv -pbc mol -center`. The confirmed defect is that `-pbc mol`
makes each molecule whole *individually* and does not keep separate
molecules (two chains plus ligand) in the same periodic image. Root
cause, scope, fix and validation are in that report.

**Arm 2 is clean — and that is luck, not immunity.** Its backbone RMSD
drifts +0.0045 nm/ns and its ligand RMSD +0.0012 nm/ns across all five
blocks, with no outliers. Its complex simply did not cross a boundary
during 25 ns. Over 100 ns there is four times as much opportunity to do
so, so treating arm 2's cleanliness as evidence the pipeline is safe
would be the wrong lesson.

### 3. What passed

Both arms, on every non-RMSD observable:

- **Thermodynamics.** Temperature 300.0 K with block-to-block variation
  under 0.07 K and drift +0.0003 K/ns. Pressure centred on zero within
  its own (inherently large) fluctuation. Density 1005.6–1005.7 kg/m³,
  drift +0.014 kg/m³/ns. Potential energy drift −12 kJ/mol/ns on
  −1.955 × 10⁶, i.e. 6 × 10⁻⁴ % per ns.
- **Global structure.** Radius of gyration constant to four decimals in
  both arms across all five blocks; complex SASA stable within 1%.
- **Arm 2's ligand.** RMSD 0.092 → 0.110 nm across 25 ns with drift
  +0.0012 nm/ns — a ligand sitting still in its pose.
- **Arm 1's ligand, over the 20 ns before the artifact.** 0.1145 →
  0.1384 nm, i.e. also stable; the artifact is confined to the final
  block.

Equilibration was adequate: the plateau is reached early and holds.

### 4. W1 catalytic-water site analysis (DD-224 resolution)

Secondary endpoint 3 (W1 retention and position in the catalytic peroxo hole)
was initially unmeasurable because `trajectory_preparation.py` stripped solvent.
Per DD-224, Dock2MD now provides an opt-in `prepare_water_trajectory` capability
and `WaterSiteAnalyzer`, separating site occupancy from individual molecule residence.

Measured across both completed 25 ns qualification trajectories (2501 frames)
without MD re-simulation:

| metric | Arm 1 (monoanion) | Arm 2 (neutral) | notes |
|---|---|---|---|
| initial water resid | 27319 (0.344 nm) | 21162 (0.358 nm) | nearest ligand at $t=0$ |
| **site occupancy fraction** | **0.9428** | **0.9596** | fraction of frames with any water in site |
| **reference retention fraction** | **0.0100** | **0.0192** | fraction of frames original W1 molecule remains |
| distinct occupants | 87 | 185 | count of unique water molecules entering site |
| exchange events | 414 | 1016 | transitions between occupants |
| anchor atoms | 16 | 14 | coordinating solute atoms derived at frame 0 |
| impossible states | 0 | 0 | reference in site but unocc = 0; unocc with no resid = 0 |
| consistency check | OK | OK | reference retention $\le$ site occupancy holds strictly |

**Cost overhead measured (not estimated):**
- Disk storage: 1386 MB (solvent-retaining trajectory) vs 89 MB (solute-only) = 15.5×.
- Wall-clock runtime: Preparation 94 s, analysis 28 s over 2501 frames per arm.

Both arms demonstrate consistent, high site occupancy (~94–96%) with physiological
water exchange, proving the analysis pipeline can faithfully measure this
observable.

### 5. Resolution of pre-production actions

1. **PBC correction (DD-223)**: Trajectory preparation was upgraded to sequence
   `-pbc cluster -> -pbc mol -ur compact -center`. Both arms were completely
   re-analysed. Backbone extent max dropped from 16.58 nm to 8.48 nm in arm 1 (0
   frames exceeding box), and arm 1's 20–25 ns block RMSD dropped from
   $1.5489 \pm 1.9118\text{ nm}$ to $0.3098 \pm 0.0249\text{ nm}$ (continuous
   with preceding block). Arm 2 extent max is 8.58 nm (0 frames exceeding box).
   All 9 analysis CSVs present and verified with identical line counts (2502 lines,
   2501 PLIP frames).
2. **Re-check of arm 2**: Verified clean; numbers and extent remain stable.
3. **W1 capability**: Implemented, verified against impossible states, and validated
   end-to-end on both completed arms via DD-224.

All pre-production requirements are met. The technical gate is **PASSED**.

---

### Provenance

**Corrected 2026-09-05.** An earlier version of this section said arm 2's
analysis came from the GPU host. That was true of the FIRST analysis pass
and is no longer true of the numbers reported here: after DD-223, **both
arms were re-analysed on the CPU host** (`md-analysis`, n2-standard-8)
with `md-data` mounted at `/mnt/data`, MD skipped via `resume` in 0.0 s.
Both therefore used the same environment on the shared disk, and the
final numbers for the two arms come from the same machine — which is
what an audit of platform equivalence needs to know.

The MD itself was produced on the GPU host (`md-runner`, g2-standard-8)
for both arms and was not repeated.

Per-arm values are reported side by side because the pre-registration's
§6.1 diagnostic asks for each arm's own stability. **No comparative
inference is drawn from them**, and none may be: the arms are different
systems, W1 is a registered secondary endpoint, and comparing them here
would be exactly the unregistered cross-arm comparison §6.1 forbids.

---

> **Formerly `docs/UOX_PBC_ROOT_CAUSE_REPORT.md`.** Measurement record, generated 2026-09-04.
> First committed `6002402` (2026-09-07; generated 2026-09-04). Source: `b213007:docs/UOX_PBC_ROOT_CAUSE_REPORT.md` (blob `afc155f332c8`). Text below is unchanged apart from heading levels and this box.

## Part 5 — PBC imaging defect — root cause, scope, and validated fix

**Generated 2026-09-04, before any production decision.** Every claim
below was measured, not inferred. Where an earlier statement of mine was
wrong, it is corrected explicitly rather than quietly dropped.

---

### A. Confirmed root cause

**`gmx trjconv -pbc mol` makes each molecule whole individually. It does
not keep separate molecules in the same periodic image.** The analysed
group here (`Protein_MOL`) spans three molecules — two protein chains
and the ligand — so when the dimer diffuses across a box face, the
chains end up in different images and every geometric measurement built
on that frame is meaningless.

**Correction to my first report.** I wrote that the pipeline "does not
appear to make the complex whole and centre it." That was wrong.
`trajectory_preparation.py:274` runs exactly
`trjconv -s … -f … -n … -pbc mol -center`. The defect is not a missing
step; it is that the step chosen is insufficient for a multi-molecule
group. Diagnosing from an RMSD pattern alone would have left that
error standing.

**Direct evidence — spatial extent, which needs no reference structure
and no superposition.** Measured on `whole.xtc`, the file the analyzers
actually read, for arm 1's 2501 frames in an **11.480 nm** box:

| frame set | n | backbone extent (min / median / max) |
|---|---|---|
| RMSD ≤ 1.0 nm | 2353 | 6.575 / **7.606** / 8.481 nm |
| RMSD > 1.0 nm | 148 | 15.058 / **15.332** / 16.579 nm |

The corrupted frames have an extent of ~15.3 nm **inside an 11.48 nm
box**. That is impossible for one connected object; it can only mean the
atoms occupy different periodic images. The two sets do not overlap at
all (good max 8.481, bad min 15.058), which is why the RMSD histogram
showed a clean gap between 0.5 and 1.0 nm — frames are either correctly
imaged or not, with nothing in between.

### B. Affected observables

Every geometric capability consumes the same `prepared_trajectory`
(`analysis_engine.py:321–405`): `rmsd`, `rmsf`, `radius_of_gyration`,
`sasa`, `pca`, `covariance`, `dccm`, `ligand_com`, `ligand_rmsd`,
`dssp`, `clustering`, **and `interaction_persistence` — the PLIP
analysis that produces primary endpoint 1.**

So the whole analysis layer is **exposed**. Exposure is not the same as
demonstrated corruption, and the distinction matters: `radius_of_gyration`
and `sasa` stayed stable across the very frames where RMSD failed, so
impact is **observable-dependent**. What is established is that every
capability reads a trajectory that can be geometrically invalid, and that
at least the superposition-based ones are numerically wrong when it is.
Which of the remaining capabilities are affected, and by how much, is
measured per capability rather than assumed from this one.

What the failure mode does differ in is loudness. Superposition-based
measures (RMSD, RMSF, PCA, covariance, DCCM, clustering) fail visibly —
the numbers go obviously wrong. Distance-based measures fail *quietly*: PLIP computes contacts from coordinates, so in
a split frame the interfacial contacts simply are not found, and the
occupancy is biased downward with no error and no warning. **The UOX
active site is interfacial by construction (§2), which is precisely the
geometry a split dimer destroys.**

Quantifying the interaction impact requires opening
`interaction_occupancy.csv` / `frame_interactions.csv`, which §6.1
forbids at the gate. It is deferred to the owner rather than done here;
the deductive case above stands on the extent measurement alone.

Two capabilities appear insensitive and are worth noting: `sasa` is
computed by `gmx sasa`, which applies its own PBC handling, and
`radius_of_gyration` reported a constant ~0.213 nm in both arms — a
ligand-scale value that does not plausibly describe a 590-residue dimer
and deserves its own check, separately from this defect.

### C. General Dock2MD defect, not UOX-specific

**Category 1 — a package defect.** The failing code is
`trajectory_preparation.py`, which every MD analysis run uses. Nothing
about the UOX configuration selects it, and nothing in the UOX workflow
could have avoided it.

The defect manifests whenever the analysed group spans more than one
molecule *and* diffusion carries them across a boundary — i.e. every
protein–ligand complex, since protein and ligand are separate molecules.
A multi-chain system raises the probability, and a longer trajectory
raises it further.

**Arm 2 is clean, and that is luck, not immunity.** Measured: 2501
frames, extent max 8.583 nm, **zero** frames above 9 nm. Its complex
never crossed a boundary in 25 ns. Over 100 ns there is four times the
opportunity. Reading arm 2 as evidence the pipeline is safe would be the
wrong conclusion.

### D. The fix, and why it is correct

Cluster the molecules into a single image *before* making them whole and
centring:

```
gmx trjconv -s prod.tpr -f prod.xtc -n complex.ndx -pbc cluster    -o clustered.xtc
gmx trjconv -s prod.tpr -f clustered.xtc -n complex.ndx -pbc mol -ur compact -center -o whole.xtc
```

`-pbc cluster` places all molecules of the group in the periodic image
that keeps them mutually closest, which is exactly the property `-pbc
mol` lacks. `-ur compact` then keeps the unit cell compact for the
centred output. This is GROMACS's own documented recipe for multi-chain
complexes, so the geometry work stays in GROMACS rather than being
reimplemented — consistent with the module's stated Implementation
Replacement Principle.

### E. Validation on both existing 25 ns arms — no re-simulation

Applied to arm 1's corrupted region (`-b 20000`, 501 frames), using the
existing trajectory:

| | frames | extent max | frames exceeding box |
|---|---|---|---|
| before | 501 | **16.579 nm** | **148** |
| after | 501 | **7.451 nm** | **0** |

Structure remains continuous — extent min identical at 6.575 nm and
median essentially unchanged (7.107 → 7.054 nm), so the correction
reunited images without distorting anything.

Backbone RMSD over the same frames:

| | mean | sd | max | frames > 1.0 nm |
|---|---|---|---|---|
| before | 1.5489 | 1.9118 | 4.7330 nm | **148** |
| after | **0.3098** | **0.0249** | **0.3807 nm** | **0** |

The corrected block (0.310 ± 0.025 nm) sits alongside its untouched
neighbour (15–20 ns: 0.294 ± 0.029 nm). **The trajectory was stable the
whole time; only the measurement was broken.**

Arm 2, verified independently: zero frames affected, so the fix changes
nothing there. Both arms are therefore accounted for without re-running
any MD — the ledger records all four stages complete and `resume` skips
them in 0.0 s.

### F. W1 — the capability does not exist

Not disabled, not misconfigured, and it did not fail silently. Two
independent reasons:

1. **No water-level analyzer exists in Dock2MD.**
   `DEFAULT_CAPABILITIES` is `rmsd, rmsf, radius_of_gyration, sasa,
   interaction_persistence, thermodynamics, pca, covariance, dccm,
   ligand_com, ligand_rmsd, dssp`. There is no hydration or water
   capability anywhere in `analysis_engine.py`.
2. **The analysed trajectory has no water in it.**
   `trajectory_preparation.py` strips solvent and ions as a deliberate
   part of the same `trjconv` step (its line 47), leaving protein +
   ligand only — 9383 atoms for this system. Even if an analyzer
   existed, it would see no water.

So adding W1 requires both a new capability *and* a change to trajectory
preparation to retain the relevant solvent. This matters beyond
bookkeeping: §7 lists W1 as secondary endpoint 3, so the pre-registration
currently commits to reporting a quantity the package cannot measure.
W1 is explicitly not a success requirement, so this does not block
production — but it should be resolved or the endpoint withdrawn, rather
than left to surface in review.

---

### Category 3 — errors introduced during this run, recorded honestly

- My first diagnostic report asserted the pipeline performed no PBC
  correction. It does; the correction is simply insufficient for a
  multi-molecule group. Corrected in §A.
- My `finish_analysis_vm.sh` matched its own wait condition with
  `pgrep -f "dock2md md run"`, which also matched a leftover shell whose
  command line contained that string. Arm 1's analysis had finished, but
  the finisher waited on a phantom and left the VM running idle. Same
  self-match class as `pkill -f`, which bit this session earlier. The
  wait must key on something that cannot appear in an observer's own
  command line.

---

> **Formerly `docs/UOX_ANALYSIS_PLAN.md`.** Pre-data: frozen before any production trajectory existed.
> First committed `fce0545` (2026-09-07). Source: `b213007:docs/UOX_ANALYSIS_PLAN.md` (blob `4fb3ff13b3ad`). Text below is unchanged apart from heading levels and this box.

## Part 6 — UOX production — frozen analysis plan

**Decided 2026-09-07, before any production trajectory exists.** This
document fixes *how* the 4 × 100 ns production data is analysed, so that
the analysis is executed rather than designed after the numbers are
visible. It adds no freedom to `docs/UOX_BENCHMARK_PREREGISTRATION.md`
and cannot: where the two differ, the pre-registration wins and this
document is the bug.

It exists because the person who ran the qualification will not be
available to analyse the production data. A plan that lives only in a
conversation is not a plan.

---

### 0. The one rule that makes the rest meaningful

**The analysed window is 25–100 ns. The first 25 ns is conditioning and
is discarded** (pre-registration §5, "Conditioning discarded: first
25 ns"; "Analysed window: 75 ns per trajectory").

Every number reported below is computed on that window only. A number
computed over 0–100 ns is not the pre-registered endpoint and must not
be substituted for one, however similar it looks.

---

### 1. What is measured

| # | Endpoint | Status | Capability |
|---|---|---|---|
| 1 | Occupancy of the expected interaction set, per frame | **primary** | `reference_interactions` + `expected_interactions.yaml` |
| 2 | Ligand heavy-atom RMSD to the crystal pose, after receptor superposition | **primary** | `ligand_rmsd` |
| 3 | W1 catalytic-water retention and position | secondary | `water_site` (DD-224) |
| 4 | Active-site torsions (Thr57, Asn254) | secondary | dihedral analysis |

**Endpoint 1 measures the whole set** — all six hydrogen bonds and the
stack in `experiments/UOX_4N3M/expected_interactions.yaml`. The success
gate uses only H5 (§3 below); the rest is measured because whether the
effect *propagates* beyond the directly altered site is the scientifically
interesting question, and it is not the gate.

**W1 is secondary and is not a success requirement.** The
pre-registration states it twice: *"Success or failure of this benchmark
must not depend on W1 behaviour, and a result must not be reinterpreted
around it after the fact."* If storage forces `water_site` off, the
benchmark is still answerable; that trade is recorded in
`docs/UOX_PRODUCTION_READINESS.md` §2 (file removed 2026-10-01; recover with
`git show 0e6c22c:docs/UOX_PRODUCTION_READINESS.md`).

---

### 2. Quality control, before any endpoint is read

Run these on each trajectory. They are technical, they are not the
hypothesis, and they gate whether the endpoint numbers mean anything.

**QC-1 — PBC integrity (DD-223).** Backbone spatial extent, max minus
min coordinate, per frame, against the box vector. **No frame may exceed
the box.** This is the diagnostic that caught the defect in the gate; it
requires no reference structure and no superposition, so it cannot be
confounded by the artefact it detects. A trajectory with frames over the
box has *not* been correctly prepared, and its geometric numbers are
meaningless until it is.

**QC-2 — thermodynamic sanity.** Temperature and density flat over the
analysed window, and complex SASA flat.

**Read `radius_of_gyration` carefully, because it is not what its name
suggests on a complex run.** `RadiusOfGyrationAnalyzer` defaults to
`PreparedTrajectory.ligand_selection`, so on a protein–ligand run the
reported R*g* is the **ligand's**, not the protein's. The gate's
~0.213 nm is correct for 8-azaxanthine and was never a dimer value —
which resolves the "constant ~0.213 nm for a 590-residue dimer" question
DD-223 recorded as unresolved. For protein compactness, pass an explicit
`selection`.

This matters for the artefact argument. A torn complex is diagnosed by
**QC-1's backbone extent** — direct, and requiring no reference
structure — supported by **complex SASA**, which `SASAAnalyzer` does
compute over the full complex. Ligand R*g* would not move if the protein
were split across periodic images, so it cannot carry that argument, and
any reasoning that cites it as protein compactness is mis-attributed even
when its conclusion is right.

**QC-3 — completion.** All four runs reached 100 ns with
`md.ledger.csv` recording every stage complete. A truncated trajectory
is analysed only over the window it actually has, and that is stated.

---

### 3. The success criterion — fixed, and not to be adjusted

**Primary anchor: H5 — `ARG176(A).NH1 → AZA.N3`.**

H5 is the anchor because N3 *is* the chemically altered site: the
conventional preparation protonates it, converting the reference state's
hydrogen-bond acceptor into an N–H donor opposite Arg176's NH1, itself a
donor.

Following the conditioning period, H5 occupancy must satisfy **all** of:

| | requirement |
|---|---|
| Reference arm | ≥ 50% |
| Conventional arm | ≤ 20% |
| Reference − conventional | ≥ 30 percentage points |
| Reproducibility | all three, **in both independent trajectories** |

Absolute levels are required alongside the difference deliberately: a gap
alone cannot distinguish 95%-vs-60% from 35%-vs-5%, and those are
different scientific claims.

**Reproducibility means per-trajectory, not pooled.** Averaging the two
replicas and testing the average would satisfy the letter and destroy the
point — the replicas exist to show the effect is not one lucky
trajectory. Report R1 and R2 separately, and the criterion is met only if
each satisfies all three conditions.

---

### 4. Convergence — tested, not assumed

For **each primary endpoint, on each trajectory** (pre-registration §7):

- **cumulative average** over the analysed window, inspected for a stable
  plateau;
- **block averaging** with increasing block size, to estimate statistical
  error and confirm it is not still shrinking at the end of the window.

**An endpoint whose cumulative average has not plateaued is reported as
"not adequately sampled", and no comparative claim is made on it.**
Extending the run is permitted. Silently reporting an unconverged
endpoint is not.

This is the one place the plan permits more simulation, and it is a
sampling remedy, never a remedy for an unfavourable result.

---

### 5. The interim inspection (§8.1)

After phase 1 (01 arm1-R1, 02 arm2-R1) and before phase 2.

**What it is for:** deciding whether the experiment is *broken*, not
whether it is *going well*. §8.1's list of what may stop production is
exhaustive:

- the ligand permanently leaves the binding site;
- the active site collapses;
- a topology or parameterization defect is discovered;
- a trajectory becomes technically invalid;
- the two arms are found not to differ in the intended chemistry.

**What it may not do.** §8.1 rejects a result-based early stop in terms:
*"That rule is rejected and must not be applied."* An ordinary negative
or ambiguous result from the first pair **is not on the list and stops
nothing**. Absent an invalidation condition, the second pair runs.

The reasoning, preserved because it is what makes the rule hold under
pressure: stopping on the first pair ends the experiment at *n* = 1 with
no way to distinguish a real absence of effect from one unlucky
trajectory, and turns replica 2 into optional confirmation run only after
a favourable look.

**Recording it.** The inspection is recorded by writing
`/mnt/data/uox_production/INTERIM_INSPECTION_DONE` on the VM, stating
who inspected, when, which conditions were checked, and the outcome.
`launch_production.sh 2` refuses to start without it — the gate is
mechanical, not a reminder.

---

### 6. Reporting

Per trajectory, then per arm, then the comparison — in that order, so
that a reader sees the raw material before the claim.

1. QC-1/2/3 results
2. Endpoint 1: per-interaction occupancy over the analysed window, all
   seven components, per trajectory
3. Endpoint 2: ligand RMSD distribution, per trajectory
4. Convergence: cumulative average and block-averaging plots per primary
   endpoint per trajectory
5. **The success criterion evaluated exactly as written in §3**, per
   trajectory
6. Secondary endpoints, reported per arm, explicitly labelled secondary
7. Deviations from this plan, if any, stated as deviations

---

### 7. What must not happen after the data exists

These are the moves that would convert a pre-registered experiment into
a post-hoc one. They are listed so that a future analyst recognises them
as violations rather than as reasonable adjustments.

- **Changing the anchor** from H5 to an interaction that separates better
- **Adjusting the thresholds** (50% / 20% / 30 pp)
- **Pooling the replicas** to satisfy reproducibility
- **Promoting a secondary endpoint** — W1 especially — to primary
- **Extending production** for any reason other than a documented
  convergence failure under §4
- **Reporting the 0–100 ns window** in place of 25–100 ns
- **Re-running an arm** because its result was unfavourable

The pre-registration states the consequence directly: *"Failure to
satisfy this criterion is a reportable negative result. It does not
license extension of production trajectories, replacement of the anchor
interaction, modification of the threshold, or promotion of a secondary
endpoint to primary status."*

**An equivalent conventional arm is a publishable finding.** It would say
that the chemical distinction does not survive into dynamics over this
window — which is a real result about the modelling question this
benchmark was built to ask.

---

> **Formerly `docs/UOX_PRODUCTION_RUNBOOK.md`.** Operations record; closed 2026-10-01.
> First committed `7535fd7` (2026-09-08). Source: `b213007:docs/UOX_PRODUCTION_RUNBOOK.md` (blob `594d9fa009be`). Text below is unchanged apart from heading levels and this box.

## Part 7 — UOX production runbook — 4 × 100 ns chemistry-fidelity benchmark

**Written 2026-09-08 so any session can take over the 4–5 day campaign
without the context that prepared it.** Read `CLAUDE.md` first; it
outranks this document. Where this document and
`docs/UOX_BENCHMARK_PREREGISTRATION.md` differ, the pre-registration
wins and this file is the bug. Companion documents on this branch:
`docs/UOX_PRODUCTION_HANDOVER.md` (the launch mechanics),
`docs/UOX_ANALYSIS_PLAN.md` (the frozen analysis),
`docs/UOX_PRODUCTION_READINESS.md` (storage and blockers; file removed
2026-10-01, recover with `git show 0e6c22c:docs/UOX_PRODUCTION_READINESS.md`).

> **Update 2026-10-01.** The campaign ran to its pre-registered endpoint and is
> closed (`EV-UOX-009`). `md-runner`, `md-analysis` and the `md-data` disk were
> deleted on 2026-10-01, so the `gcloud compute ssh md-runner …` commands and
> `/mnt/data/uox_production` paths below no longer resolve to any machine; they
> are kept as the record of how the campaign was run. The four runs and their
> analyses are in the Drive archive described in
> `docs/GCP_VM_DECOMMISSION_AND_REBUILD.md`, which also records the VM
> configuration for a future campaign.

---

### 1. What this campaign is, in one paragraph

A two-arm comparison of ligand chemistry-aware reconstruction against
conventional preparation, on the urate oxidase (UOX, PDB 4N3M) dimer
with 8-azaxanthine. Arm 1 (reference) carries the neutron-observed
N3-monoanion ligand (−1, produced BY the package via
`dock2md reconstruct-ligand` — arm 1 is the claim under test); arm 2
(conventional) carries the neutral form every conventional route
produces (obabel, the baseline). Four runs: 2 arms × 2 replicas,
100 ns each, seeds 20260903 (R1, the qualified gate's seed) and
20260904 (R2). The 25 ns technical gate (PR #108) already PASSED —
this is the production it qualified. Everything is pre-registered:
`docs/UOX_BENCHMARK_PREREGISTRATION.md` is frozen, thresholds may
never be loosened, and the analysis plan was written before any
production trajectory existed.

### 2. The two launch gates that are the OWNER's, not any agent's

1. **Merge authorization.** PR #110 (production tooling, this branch)
   and PR #111 (DD-223 screen record) are CI-green and unmerged. No
   agent merges without the owner's explicit instruction. The
   launcher refuses any SHA not on origin/main, so PR #110 must merge
   before launch.
2. **Production launch authorization.** Separate from the merge, per
   the DD-223 owner disposition. Running `launch_production.sh` IS
   the act of launching. Do not run it speculatively.

### 3. Pre-launch state (verified 2026-09-08)

- ✅ Four production configs built and validated 30/30 against the
  pre-registration; loader-verified (reference_interactions +
  expected_interactions wired — a builder gap was found and fixed in
  commit d988d4b on this branch).
- ✅ Arm isolation verified **at the compiled level, not only on the
  config text** (§3.1.1; added 2026-09-13). Both arms were rebuilt with
  `dock2md md prepare` and compared on the artefacts themselves:
  receptor `ATOM` records byte-identical (`f6c9ec078d65fc87`), ligand
  heavy-atom coordinates identical, box vectors identical, **47 137
  solvent sites in both**, `prepare.mdp` and `em/nvt/npt.mdp` identical.
  Every difference is on §3.1's declared list — ligand 13 vs 14 atoms
  (one H), charge −1 vs 0, one counterion. The earlier claim that "the
  four configs differ only in comments" was a **config-level** check,
  which the audit correctly flagged as insufficient; this supersedes it.
  The same rebuild showed the compiled system is **byte-identical to the
  qualified gate's**, so the 14 `src/` commits between the gate and
  production did not change system construction.
- ✅ Ligand inputs verified: arm1 SDF = 13 atoms, 2 H, net −1
  (monoanion); arm2 = 14 atoms, 3 H, net 0 (neutral) — the exact
  one-hydrogen asymmetry §3.1.1 requires. Both are the files the
  qualified gate actually ran with (copies in each run dir as
  `reference_ligand.sdf`).
- ⚠️ **Reproducing arm 2's ligand requires Open Babel 3.2.1.** The
  conventional ligand reproduces **exactly** from the deposited
  structures via `UOX_CONSTRUCTION_QUALIFICATION.md` §6 — body md5
  `3ce40f582f8339bef7ad16e66f444840` — **but only under Open Babel
  3.2.1**. Under 3.1.0, from the same input and the same `-p 7.4`, the
  route returns a **+1 cation** (13 atoms) instead of the neutral
  species, with no warning. Check `obabel -V` before re-running
  `prepare_conventional_ligand.sh`; the 3.1.0 build lives in
  `dock2md_clean` on `md-runner`. Full evidence: `EV-UOX-007`.
  - *Note added 2026-09-29 (the text above is unchanged).* The "3.1.0"
    build is conda-forge's **`openbabel` 3.1.1** package — the version every
    `environment*.yml` declares — which reports itself as "3.1.0"
    (`EV-UOX-007` addendum). So the **declared** environment does not
    regenerate arm 2's neutral ligand. The production input itself is
    preserved byte-identically in
    `experiments/UOX_4N3M/provenance/production_inputs/` (SHA256
    `ebfe4c60…`); reproduce the arm from that file, not by regenerating it.
- ✅ PR #110 and #111 CI-green, MERGEABLE.
- ✅ **RESOLVED 2026-09-13 (was: STORAGE BLOCKER).** `md-data` was
  resized to 400 GB (the quota's ceiling — the 500 GB figure above
  would be refused), **and the filesystem grown to match**
  (`sudo resize2fs /dev/nvme0n2`; ext4 grows online). The disk read
  400 GB while `df` still reported 196 GB until that second step — and
  with 139 GB free, phase 1 would have run and phase 2 then refused.
  Now 393 GB total, **328 GB free**. Always verify with `df`, never the
  disk's `sizeGb`.
- ✅ **RESOLVED 2026-09-13 (was: VM TERMINATED).** `md-runner` started
  cleanly and phase 1 launched the same day.

### 4. The seed/resume subtlety (read before touching anything)

Replica 1 carries the gate's seed, so its em/nvt/npt+production
reproduces the gate's 25 ns window deterministically (NVT
gen-vel=yes from the seed; npt/production continuation=yes from the
prior checkpoint). The builder's prose "resumes the gate's
equilibration" is imprecise: `resume: true` in these configs exists
for MID-CAMPAIGN CRASH RECOVERY (same config, same run dir), not
gate-chaining — the package refuses cross-config resume by design
(`md_resume.check_compatible` includes the full protocol dict, and
25→100 ns is a protocol change). A fresh 4 × 100 ns with the first
25 ns discarded (per the frozen analysis plan) is the pre-registered
design and needs no workaround.

**Qualification added 2026-09-14.** The paragraph above is about the
seed making a run deterministic **given a prepared system**, and that
holds. It should not be read as "R1 reproduces the gate's window
bit-for-bit": it does not. `gmx genion` is invoked without `-seed`
(`src/dock2md/solvation.py:294`), so it picks which waters to replace
with ions at random; the live run's `system_ions.gro` differs from the
gate's while the **composition is identical** (150 792 atoms, 141 408
`SOL` lines, 47 137 solvent sites in both). A different starting
microstate follows. This is benign — the ion is a bulk counterion, and
§8.1's claim is about run *order*, not re-preparation — but it means a
re-run of the same inputs will not reproduce these trajectories, which
the manuscript's reproducibility statement must reflect.

### 5. Launch sequence (after owner authorization)

```bash
# 0. verify the branch state
cd /path/to/your/checkout/.claude/worktrees/plip-environment-provenance   # substitute your own checkout root
git fetch origin && git log --oneline -3 origin/main   # PR #110's merge must be visible

# 1. stage the four configs on md-runner (starts NOTHING; refuses if /mnt/data/uox_production exists)
#    The SECOND argument is the CORRECTED receptor -- NOT charmm_gui_upload,
#    which holds the pre-section-4.2 generic-HIS pdbs and is now REFUSED by
#    validate_production_configs.py (DD-234).
bash experiments/UOX_4N3M/stage_production.sh \
    <build-dir> \
    experiments/UOX_4N3M/receptor_observed_protonation

# 2. launch PHASE 1 (runs 01+02, then halts) — THE ACT OF LAUNCHING
experiments/UOX_4N3M/launch_production.sh $(git rev-parse origin/main) 1

# 3. after phase 1 completes (~2 days): the §8.1 INTERIM INSPECTION
#    (docs/UOX_ANALYSIS_PLAN.md 'Interim inspection'), then record it:
gcloud compute ssh md-runner --zone us-central1-b --command \
  'echo "inspected by <who>, <date>, findings: <...>" > /mnt/data/uox_production/INTERIM_INSPECTION_DONE'

# 4. launch PHASE 2 (runs 03+04) — REFUSES until INTERIM_INSPECTION_DONE exists
experiments/UOX_4N3M/launch_production.sh $(git rev-parse origin/main) 2
```

Sequential execution only — one run at a time on the single L4
(concurrent runs invalidate the throughput measurement and put the
arms in GPU contention). Expect **~23 h per run**: the gate's own
ledgers give **~101 ns/day** (25 ns in 21 394 s and 21 413 s on the two
arms), and the live production run measured **102.8 ns/day** — matching
the gate, not beating it. The "76.6 ns/day" figure quoted here
previously was not the gate's measured rate and should not be cited.

### 6. Monitoring (safe; read-only)

```bash
gcloud compute ssh md-runner --zone us-central1-b --command \
  'tail -5 /mnt/data/uox_production/production_progress.log'
```

- `=== 01_... starting ===` / `=== ... exited 0 ===` lines mark run
  boundaries. Non-zero exit = failure; the driver continues to the
  next run anyway — CHECK the log after each boundary.
- A watchdog whose failure mode is silence looks exactly like one
  that works. If you write one, emit on EVERY terminal state.
- NEVER `pgrep -f`/`pkill -f` a pattern matching your own shell.
- NEVER attach/renice/signal the running `gmx mdrun`.
- Cost watch: g2-standard-8 ≈ $0.35/h ≈ $8–9/day; the whole campaign
  ≈ $35–45 of GPU. Stop the VM when a phase completes if the interim
  inspection will wait.

### 7. If something goes wrong

- **A run fails mid-phase**: `resume: true` + relaunching the SAME
  config in the SAME run dir continues from the ledger's last
  completed stage. That is the designed recovery; use it.
- **VM dies / preempted**: restart md-runner (capacity permitting),
  the driver script survives in `/mnt/data/uox_production/run_phase*.sh`,
  re-run it, or relaunch the phase — resume logic picks up.
- **Storage**: the launcher's preflight refuses below the phase's
  need. Grow the disk (online) — do not delete completed runs' outputs.
- **A defect in the running protocol surfaces**: STOP AND REPORT as a
  new finding. Do not fix forward mid-campaign (the DD-157 lesson).
- **Zonal capacity unavailable at phase 2**: runs are deterministic
  per seed; a delay changes nothing scientifically. Wait and retry.

### 8. After the campaign

Follow `docs/UOX_ANALYSIS_PLAN.md` — frozen, pre-registered. The three
most-violated points: analysed window is 25–100 ns (discard each
trajectory's first 25 ns); reproducibility is per-trajectory, never
pooled-across-replicas; run QC-1 (PBC integrity —
`validation/screen_pbc_impact.py`, now backbone + all-atom extent)
before reading any endpoint.

### 9. Provenance notes

- The gate's arms live at `<data-root>/uox_gate_local/` (raw) and
  `vm_rescue_2026-09-07/` (prepared
  trajectories + analysis CSVs + the 5 rescued DD-151 logs) — do not
  delete; the DD-223 evidence substrate is there.
- The four configs' `expected_interactions.yaml` is
  `experiments/UOX_4N3M/expected_interactions.yaml` (tracked),
  derived per `derive_expected_interaction_set.py`.
- Arm 1's ligand MUST come from the package (`reconstruct-ligand`);
  a hand-built substitute voids the claim (the build script refuses
  and that refusal is correct).

### 10. Who owns what during the campaign

- Owner (the user): merge authorization, launch authorization, the
  interim inspection decision, any scientific trade (W1, storage
  option 3).
- Agent: staging, launching on instruction, monitoring, crash
  recovery, reporting at boundaries. Nothing else. No merges, no
  protocol edits mid-flight, no benchmark edits to make a result pass.

---

## Part 8 — Production handover (excerpt)

> **Formerly `docs/UOX_PRODUCTION_HANDOVER.md`.** Operations record, written 2026-09-07 for an agent who was not present for the earlier work.
> First committed `fce0545` (2026-09-07). Source: `b213007:docs/UOX_PRODUCTION_HANDOVER.md` (blob `a7dd19a756cc`). Text below is unchanged apart from heading levels and this box. This is an **excerpt**: it keeps the three sections that are not covered elsewhere — the storage blocker and its options (§3), what must not happen whatever the data says (§6), and the open items inherited on 2026-09-07 (§7). The rest of the handover is superseded by Part 7 or duplicates Parts 6 and 7, and is in git history. Its launch-time estimate of "76.6–98 ns/day" was corrected in Part 7, which records the measured 101–102.8 ns/day.

### 3. The blocker you will hit first

**Production does not fit on `md-data` as it stands.** Measured, not
estimated: a 25 ns arm consumed 13 GB, so 4 × 100 ns needs ~208 GB
against **139 GB available**.

`launch_production.sh` performs a storage preflight and **refuses**
rather than discovering this at 80% of a multi-day run. Resolve it
before launching. Options, in order of least scientific cost, with the
full reasoning in `docs/UOX_PRODUCTION_READINESS.md` §2 (file removed
2026-10-01; recover with `git show 0e6c22c:docs/UOX_PRODUCTION_READINESS.md`):

1. Grow `md-data` (200 GB → ~500 GB). One operation, no scientific content changes.
2. Offload each run on completion.
3. Leave `water_site` off. **This one is a scientific trade and is the
   owner's call, not a default** — §7 permits it (W1 is explicitly not a
   success requirement) but also commits to reporting W1.

### 6. What must not happen, whatever the data says

The success criterion is H5 (`ARG176(A).NH1 → AZA.N3`): reference ≥ 50%,
conventional ≤ 20%, difference ≥ 30 pp, **in both trajectories**.

Failure is a **reportable negative result**. It does not license
extending trajectories, replacing the anchor, moving the thresholds, or
promoting a secondary endpoint. An equivalent conventional arm is a
publishable finding about the modelling question, not a failure of the
work.

Do not stop production on an unfavourable interim look. §8.1 rejects
result-based stopping explicitly; only the listed invalidation conditions
stop a run.

### 7. Known open items you inherit

| Item | State |
|---|---|
| **Retrospective PBC screening (DD-223)** | **Open, formally tracked.** Every pre-fix analysis of a protein–ligand complex ran through the defective path, invisibly. Use the backbone-extent diagnostic to find *which* trajectories are affected; "produced before the fix" is not a finding. |
| **DD-151 screened before further v2 reliance** | Open. Owner condition: the v2 adoption decision must not lean further on that campaign's analysis evidence until its trajectories are screened. |
| Four VAL-010 v2 logs | Absent locally; recoverable — `md-runner` is stopped-not-deleted and the 200 GB `md-data` disk survives. See `experiments/dd151_v1_v2_missing_artifacts.yaml`. |
| DD-214 redocking gate | **Closed.** Wired by PR #107 (`4405c40`): `redocking_validation` imports `symmetry_corrected_rmsd`, classifies status on the corrected value, and carries `raw_rmsd` alongside. DD-214's own amendment saying the gate is unwired predates that merge — verify against the tree, not the amendment. |
| MD-path refusals R1/R3/R6 | Proposals reserved for the owner (DD-212). G1 cannot close until that call. |
| `radius_of_gyration` ~0.213 nm | Constant ligand-scale value reported for a 590-residue dimer. Flagged in DD-223 as a separate unresolved question. |
