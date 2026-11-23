# VAL-005 (1CIL / ETS) — Reference Ligand State Curation Record

**Status, 2026-09-01: the bound-state CHEMISTRY is established (§4,
direct neutron evidence). The FEASIBILITY GATE HAS FAILED (§10): the
catalytic zinc is modelled as a bare non-bonded +2 point charge, and
Zn–N13 coordination is absent in every existing VAL-005 trajectory
(≈4.2 Å, 0% occupancy, against a crystal value of 1.947 Å). The
pre-registered endpoint is therefore not measurable under the current
setup, and no simulation length would change that.**

**The benchmark is NOT frozen, no arm has been constructed, and no
simulation has been run. No production length should be discussed until
the metal representation is physically valid.**

This is not a result and not a conclusion about any pipeline.

This record exists to establish, *before* any benchmark arms are
constructed or any MD is run, what the experimentally supported bound
state of the VAL-005 ligand actually is — and, equally importantly,
which parts of that assignment are measured, which are inferred, and
which are still unsupported by evidence available here.

Nothing in this document asserts that Dock2MD preserves the experimental
state, or that any pipeline is more correct than another. Those are the
questions a benchmark would answer; stating them now would be the
circularity this record is designed to prevent.

## 1. Ligand identity

Established directly from the deposited file
(`validation/systems/VAL-005_1CIL_ETS/inputs/1CIL.pdb`), not from prose:

| Field | Value (as deposited) |
|---|---|
| PDB entry | 1CIL |
| Ligand code | `ETS`, chain A, residue 263 |
| `HETNAM` | (4S-trans)-4-(ethylamino)-5,6-dihydro-6-methyl-4H-thieno(2,3-b)thiopyran-2-sulfonamide-7,7-dioxide |
| `FORMUL` | C10 H16 N2 O4 S3 |
| Heavy atoms | 19 |
| Metal | one Zn²⁺, chain A residue 262 |

The `HETNAM` name is the dorzolamide scaffold. The two nitrogens are
chemically distinct and must not be conflated:

- **N13** — the sulfonamide nitrogen (bonded to S10, which also carries
  O11/O12).
- **N14** — the secondary ethylamino nitrogen (bonded to C5 and C18).

## 2. Deposited structural evidence (measured, not inferred)

The depositors annotated the zinc coordination explicitly. Verbatim
`LINK` records from 1CIL:

```
LINK   NE2 HIS A  94    ZN ZN A 262   2.01
LINK   NE2 HIS A  96    ZN ZN A 262   2.08
LINK   ND1 HIS A 119    ZN ZN A 262   1.98
LINK   ZN  ZN  A 262   N13 ETS A 263  1.95
```

Independently recomputed from the coordinates in this repository:

| Zn ligand | Distance (Å) |
|---|---|
| **ETS N13** (sulfonamide N) | **1.947** |
| HIS119 ND1 | 1.978 |
| HIS94 NE2 | 2.013 |
| HIS96 NE2 | 2.078 |
| ETS N14 (ethylamino N) | **6.847** |

Angles at the zinc across the four first-shell ligands span
**100.7°–115.8°**, consistent with tetrahedral coordination (109.5°).

Two facts follow from the coordinates alone, with no interpretation:

1. **The sulfonamide nitrogen N13 is a first-shell zinc ligand**, at the
   shortest distance in the coordination sphere.
2. **The ethylamino nitrogen N14 is not** — at 6.85 Å it is outside any
   coordination shell.

## 3. What the deposited structure cannot establish

X-ray data at this resolution does not locate hydrogens. `FORMUL`'s
`C10 H16 N2 O4 S3` is a composition label for the neutral molecule, **not
a protonation assignment**, and must not be read as one. The deposited
file therefore fixes *which* nitrogen coordinates the zinc, but not
*how many hydrogens* that nitrogen carries.

This distinction is the whole reason this record exists. Treating
`FORMUL` as a protonation statement would silently import the neutral
form as "experimental", which is exactly the unexamined assumption the
benchmark is meant to test.

## 4. The experimental bound state — ESTABLISHED from direct neutron evidence

**Primary evidence: PDB 6BC9**, a joint X-ray/neutron structure of human
carbonic anhydrase II in complex with dorzolamide.

> Kovalevsky A, Aggarwal M, Velazquez H, Cuneo MJ, Blakeley MP, Weiss KL,
> Smith JC, Fisher SZ, McKenna R. *"To Be or Not to Be" Protonated:
> Atomic Details of Human Carbonic Anhydrase–Clinical Drug Complexes by
> Neutron Crystallography and Simulation.* **Structure** 2018;26:383–390.e3.
> X-ray component 1.80 Å; joint refinement against neutron data.

This is **not** a class-level inference. Neutron crystallography locates
hydrogen and deuterium positions directly, so the protonation state is
*observed in the bound complex* rather than deduced from geometry, from
the free-ligand equilibrium, or from a different inhibitor.

**Identity match is exact, not analogical.** 6BC9's ligand is the same
PDB chemical component as VAL-005's: component ID `ETS`, `HETSYN
DORZOLAMIDE`, the same systematic name, and the same atom naming
(`S1…N13, N14…`). Both entries carry a `LINK` record from the zinc to
`N13`.

### 4.1 What is observed (measured from the deposited 6BC9 coordinates)

35 ETS atoms are modelled — C10, N2, O4, S3, plus 13 H and 3 D.
Hydrogens/deuteriums bonded to each nitrogen, and each nitrogen's
distance to the catalytic zinc:

| Nitrogen | Zn distance | H/D modelled | Bound state |
|---|---|---|---|
| **N13** (sulfonamide) | **1.985 Å** | **1** (`DN31`) | **deprotonated — sulfonamidate, formally −1** |
| **N14** (ethylamino) | 6.913 Å | **2** (`DN4`, `D33`) | **protonated — secondary ammonium, formally +1** |

Zinc coordination sphere in 6BC9, recomputed here:

| Zn ligand | Distance (Å) |
|---|---|
| ETS N13 | 1.985 |
| HIS94 NE2 | 2.034 |
| HIS96 NE2 | 2.064 |
| HIS119 ND1 | 2.087 |

These agree with the independent 1CIL measurements in §2 (1.947 / 2.013 /
2.078 / 1.978 Å), confirming the two entries describe the same
coordination.

### 4.2 The established assignment

**The experimental bound state is a zwitterion with net charge 0:**
N13 deprotonated (sulfonamidate, −1) together with N14 protonated
(ammonium, +1).

Note that N14's bound protonation **contradicts** what the free-ligand
equilibrium would predict — its solution pKa (≈6.35, §4b) implies a
neutral amine at physiological pH. The bound state was therefore
determined from the complex, not inferred from solution chemistry. An
earlier draft of this record proposed "N14 neutral" on exactly that
free-ligand reasoning and was wrong; the error is recorded here because
it is the same error the benchmark exists to expose.

### 4.3 Why net charge and molecular formula cannot validate this

This is the central methodological point of the whole benchmark:

| Representation | N13 | N14 | Net charge | Formula |
|---|---|---|---|---|
| CCD ideal `ETS_ideal.sdf` | 2H, neutral | 1H, neutral | 0 | `C10H16N2O4S3` |
| Conventional V1/V4 (§4a) | 2H, neutral | 1H, neutral | 0 | `C10H16N2O4S3` |
| Conventional V2/V3/V5 (§4a) | 2H, neutral | 2H, **+1** | **+1** | `C10H17N2O4S3⁺` |
| **Experimental bound (6BC9)** | **1H, −1** | **2H, +1** | **0** | **`C10H16N2O4S3`** |

The experimental bound state, the CCD ideal, and two of the five
conventional routes are **identical in net formal charge and identical
in molecular formula** — while being chemically different molecules. The
bound state differs by an **intramolecular proton redistribution**: a
proton moved from the sulfonamide nitrogen to the amine nitrogen, which
changes neither the atom inventory nor the total charge.

This is why both PDB entries still carry `FORMUL C10 H16 N2 O4 S3`: the
composition is genuinely unchanged.

**Consequence for validation.** Net formal charge, molecular formula, a
canonical SMILES computed without explicit protons, or an ordinary
structure/graph comparison are all **insufficient** to distinguish the
experimental bound state from a conventional isolated-ligand
representation. Any check built on them would report a match where the
chemistry differs. The benchmark's critical chemical variable is
specifically the **intramolecular proton redistribution between N13 and
N14**, and every comparison in it must be expressed at that level.

### 4.4 Framing — what is and is not being claimed

This benchmark is **not** "conventional software gets the charge wrong."
That framing is both weaker and less accurate: given an isolated ligand,
the conventional outputs are defensible descriptions of *that* molecule.

The accurate framing:

> Conventional ligand preparation describes the ligand as an **isolated
> molecule**, whereas the experimental bound complex contains a
> **metal-associated protonation state** that the isolated-ligand
> chemistry does not represent. Dock2MD's chemistry-aware reconstruction
> is being tested on whether it can preserve that experimentally
> observed bound-state chemistry.

## 4a. What conventional preparation actually produces (measured)

**Supporting evidence.** This measures what the conventional route
produces; the experimental bound state is established independently in
§4 from 6BC9. This section neither establishes nor is required by that
assignment — it characterises the other side of the eventual comparison.

An earlier draft of this work compared against a single `obabel -p 7`
call. That is a strawman a reviewer would rightly dismiss as a
single-software artifact, so it was replaced with several independently
defensible practitioner workflows. Every variant starts from the
**docking representation** — the 19 heavy atoms with no hydrogens, as a
PDBQT-style pose carries them — and each was measured per nitrogen,
because §4 establishes that net charge alone cannot distinguish
chemically opposite states.

| Route | Net | N13 (Zn-coordinating) | N14 (amino) |
|---|---|---|---|
| CCD ideal `ETS_ideal.sdf` (for comparison) | 0 | 2H, neutral | 1H, neutral |
| V1 `obabel -h` — add H, no pKa model | 0 | **2H, neutral** | 1H, neutral |
| V2 `obabel -p 7` — pKa model | +1 | **2H, neutral** | 2H, +1 |
| V3 `obabel -p 7.4` — pKa model, physiological | +1 | **2H, neutral** | 2H, +1 |
| V4 RDKit perception + `AddHs` | 0 | **2H, neutral** | 1H, neutral |
| V5 PDBQT round-trip, then `-p 7.4` | +1 | **2H, neutral** | 2H, +1 |

**Result: none of the five routes deprotonates N13.** Two toolkits, with
and without a pKa model, with and without a PDBQT round-trip — all assign
`–SO₂NH₂` at the nitrogen the deposited `LINK` record shows coordinating
Zn²⁺ at 1.947 Å. The routes differ from each other only at N14.

A plausible mechanism for the unanimity, stated as interpretation rather
than measurement: each tool prepares the ligand **in isolation from its
metal environment**, and no pKa model applied to a free ligand can
account for a Zn²⁺ 1.9 Å from that nitrogen. If that reading is right,
this is a systematic property of coordinate-based preparation rather
than a defect in any one program — but it is a hypothesis this record
does not test.

**Note on the CCD ideal.** It sits *with* the conventional routes on
N13, not against them. This is independent support for §4's conclusion
that the reference arm must be curated from evidence rather than copied
from the CCD entry: had the CCD ideal been used as the reference, both
arms would have carried a neutral sulfonamide and the benchmark would
have measured nothing.

**What this does and does not support.** Measured: conventional routes
leave N13 protonated and none reproduces the experimentally observed
bound-state protonation established in §4. That is the entire content of
this section — it characterises the conventional side of the comparison.
It is **not** evidence for the bound state, which rests on 6BC9 alone,
and it would remain a valid observation about conventional preparation
even if §4 had concluded differently.

Note also that V1/V4 match the experimental bound state in **both** net
charge and molecular formula while differing from it chemically (§4.3).
A comparison expressed at the formula or net-charge level would therefore
report those routes as correct.

### 4b. Supporting context only — solution pKa

Recorded as **secondary, supporting context**. It is explicitly *not*
the evidentiary basis for the bound-state assignment in §4.2, which
rests on 6BC9.

Dorzolamide's reported solution pKa values are ≈6.35 (secondary amine)
and ≈8.5 (sulfonamide), with the unionized form predominant between
them. These were taken from secondary sources; the primary determination
was not retrievable during curation (publisher access returned HTTP 403),
so **the pKa figures should be treated as unverified supporting context
and must not be cited as primary evidence.**

Their only role here is explanatory: they indicate that an
isolated-ligand equilibrium at physiological pH would need to
*simultaneously* deprotonate a ≈8.5 group and protonate a ≈6.35 group to
reach the observed bound state. No free-ligand protonation model does
that, which is consistent with §4a's five-route result. Nothing in §4.2
depends on these numbers.

## 5. Coordinate consistency

The curated chemistry must correspond to the deposited bound
coordinates. Checks performed:

- The ligand heavy-atom composition in `inputs/1CIL.pdb` (19 atoms)
  matches the reference chemistry file
  `reference/ETS_ideal.sdf` (19 heavy atoms) and the `FORMUL` record.
- The reference file's stereocentres are `[(4,'S'), (6,'S')]`, consistent
  with the `4S-trans` designation in `HETNAM`.

**Atom correspondence — performed 2026-09-01, CONFIRMED.** Matching was
by graph isomorphism rather than by position, because the CCD ideal file
is in its own coordinate frame and positional matching would be
meaningless. Result:

| Deposited atom | Maps to reference atom | Environment |
|---|---|---|
| `N13` | index 12 | bonded to S — the sulfonamide nitrogen |
| `N14` | index 13 | bonded to C only — the amino nitrogen |

The two nitrogens are distinguishable by chemical environment alone (N13
is the only nitrogen bonded to sulfur), so the mapping is unambiguous
regardless of which symmetry-equivalent graph match is chosen.

This confirms that a curated protonation change applied to "the
sulfonamide nitrogen" in the reference file lands on precisely the atom
the deposited `LINK` record names as the zinc ligand — closing the risk
that the curated state and the structural evidence refer to different
atoms.

## 6. Circularity control

The bound-state assignment above is derived from (a) deposited
coordinates and depositor annotations, and (b) inhibitor-class chemistry
recorded independently of this benchmark. It was **not** selected because
it produces a desired outcome for any pipeline, and no pipeline output
was consulted in forming it.

The measurement that motivated this record — that a conventional pH-7
assignment yields **+1** on this ligand — was made before any bound-state
assignment was proposed, and is reported in §4 as an observation about
the conventional route, not as evidence for the reference state.

The remaining honesty risk is gap 1 in §4: transferring acetazolamide
evidence to ETS. Until an ETS-specific source is recorded, the
assignment is a **class-level inference**, and the benchmark definition
must say so in those words.

## 7. Arm isolation requirements (for the benchmark, not yet built)

When the arms are constructed, they must differ in exactly one respect —
the ligand chemical-state representation. Identical across both:
receptor structure and protonation, ligand heavy-atom coordinates, box,
solvation and ions, force-field family, equilibration protocol,
production length, and seed.

Any difference beyond ligand chemical state invalidates the comparison
and must be treated as a defect in the benchmark, not absorbed as noise.

## 8. Pre-registered endpoint

Registered here, before any run, so it cannot be chosen after seeing
results:

- **Primary:** occupancy of the Zn²⁺–N13 coordination over the
  production trajectory.
- **Supporting mechanistic evidence:** occupancy of the His94/His96/
  His119 coordination network (already recorded as VAL-005's
  `known_interactions` in `validation/corpus.yaml`).
- **Secondary diagnostic only:** ligand heavy-atom RMSD. Explicitly not
  a success criterion — a ligand may drift in RMSD while retaining
  coordination, or hold position while losing it.

*Note added 2026-09-28, after registration; the endpoint above is unchanged.*
The His94/96/119 network is no longer recorded as `known_interactions`.
DD-272 (option A, PR #238) re-declared it as a `metal_sites` receptor fact
in `validation/corpus.yaml`, because those three contacts hold with no
ligand present. The parenthetical above was true when this section was
registered and is kept as written.

## 9. Open items blocking freeze

1. ~~Record an ETS/dorzolamide-specific experimental source for the
   sulfonamide protonation state.~~ **CLOSED 2026-09-01.** Established by
   6BC9 (§4) — direct neutron evidence on the same `ETS` chemical
   component in the same enzyme. No longer a class-level inference, and
   the acetazolamide precedent is no longer load-bearing.
2. ~~Resolve the N14 protonation state.~~ **CLOSED 2026-09-01.**
   Established by 6BC9 as **protonated** (2 H/D). Closed *contrary to*
   the assignment previously proposed here from free-ligand pKa — see
   §4.2.
3. ~~Perform the atom-by-atom correspondence check.~~ **CLOSED
   2026-09-01** — confirmed, see §5.
4. **OPEN — Zn model and parameterization feasibility audit.** Not a
   chemistry question, and not answered by anything above.

   The bound-state chemistry is now exceptionally well justified, but
   that does **not** establish that an MD force-field treatment will
   preserve the Zn–N13 interaction well enough for a trajectory-level
   endpoint to be meaningful. If the zinc model cannot hold the
   coordination in *either* arm, the benchmark returns a null result for
   reasons that have nothing to do with ligand chemistry, and the
   expensive run is wasted.

   This audit must establish, before any production run:

   - How the catalytic Zn²⁺ is represented in the chosen force field —
     non-bonded/cationic-dummy/bonded — and whether that representation
     is capable of maintaining a four-coordinate site including a
     ligand-derived nitrogen.
   - Whether the parameterization backend can accept the anionic
     sulfonamidate N13 at all, and what partial charges it assigns to it.
     A backend that silently re-protonates or re-perceives the ligand
     would destroy the very variable under test.
   - Whether the Zn–N13 coordination survives a short, cheap pilot in
     the **reference** arm. If it does not, the endpoint is not
     measurable and the benchmark design must change before, not after,
     the long run.
   - What VAL-005's existing completed v1 runs already show about zinc
     coordination stability, since real trajectories for this system
     already exist and cost nothing to inspect.

5. Only then: freeze the benchmark definition and construct the arms.

**Sequence being followed** (agreed before this record was opened):
VAL-005 selection → experimental-state curation → independent
verification → **Zn-model/parameterization feasibility audit** → freeze
benchmark definition → generate conventional and reference inputs →
verify the chemical difference → run MD → Zn/His interaction analysis.

This record covers curation and verification, now complete for the
chemistry. **No benchmark arm has been constructed and no simulation has
been run.** The feasibility audit in item 4 is the next step, and it is
deliberately placed before the freeze rather than after it.

## 10. Zn feasibility audit — step 1 RESULT: the gate FAILS

Performed 2026-09-01 on **existing completed VAL-005 v1 trajectories
only. No new MD was run.**

### 10.1 What was measured

Zn–ligand and Zn–His distances across three completed v1 production
runs, read from the shipped `.xtc`/`.gro` (MDAnalysis could not parse the
GROMACS 2026 `.tpr`, tpx v138, so the `.gro` supplied topology naming).
The MD ligand is residue `MOL`; its `N1` is the sulfonamide nitrogen
(bonded to the sulfonamide S with two O), i.e. the crystal's `N13`, and
`N2` is the amino nitrogen (`N14`).

| Run | Zn–N1 mean | min | occupancy ≤2.8 Å | His N within 2.8 Å (crystal 3) |
|---|---|---|---|---|
| `run_output_v1_dd151_replica_05` | 4.204 Å | 3.836 | **0.0%** | 2.11 — all three in 11.9% of frames |
| `run_output_v1` | 4.241 Å | 3.743 | **0.0%** | 1.18 — all three in 5.0% |
| `run_output` | 4.165 Å | 3.966 | **0.0%** | 2.61 — all three in 61.4% |

The crystal Zn–N13 distance is **1.947 Å** (§2). In every run the MD
value is ≈4.2 Å and **never once falls within 2.8 Å**. The ligand–zinc
coordination is not drifting; it is absent throughout. His119 is also
unstable, ranging 7–66% occupancy across runs.

Note the ligand in these runs carried the **neutral** CCD-ideal
protonation (`MOL` has 35 atoms, 16 H; `N1` bears two hydrogens), not the
experimental zwitterion of §4.2.

### 10.2 Cause, identified

The catalytic zinc is generated by `pdb2gmx -ff amber14sb -water tip3p`
as a standalone single-atom moleculetype:

```
[ moleculetype ]
Ion_chain_A2        3
[ atoms ]
; residue 262 ZN  rtp ZN   q +2.0
  1  Zn2+_tip3p  262  ZN  ZN  1   2   65.4   ; qtot 2
```

It is a **bare non-bonded +2 point charge with no bonded terms to
anything** — the generic monatomic-ion treatment, applied to a catalytic
metal site. Nothing connects it to His94/His96/His119 or to the ligand.
The site is held only by electrostatics and Lennard-Jones, and the
ligand's sulfonamide nitrogen in these runs is formally neutral, so it
experiences no attraction to the cation at all.

### 10.3 Consequence for the benchmark

**The pre-registered primary endpoint (§8) is not measurable under this
setup.** Both arms would report ≈0% Zn–N13 occupancy at ≈4.2 Å, and the
benchmark would return a null produced by the metal model rather than by
ligand chemistry. Simulation length is irrelevant to this: 300 ns would
reproduce the same absence.

**This does not by itself invalidate the benchmark design.** The observed
failure is chemically consistent with §4's hypothesis — a neutral
nitrogen has no reason to remain bound to Zn²⁺, whereas the experimental
anionic sulfonamidate would experience strong electrostatic attraction
even in a non-bonded model. That is a **hypothesis, not a result**, and
it has not been tested here.

It must not be adopted as the publication protocol without scrutiny: a
bare −1/+2 pair in a non-bonded model can over-bind or form an
unphysical contact pair, and "coordination retained" would itself need
checking against the crystal geometry rather than being accepted as
success.

### 10.4 A distinction that must not be blurred

`validation/corpus.yaml` records that VAL-005 "exposed the metal-ion MD
gap closed by DD-111." DD-111 closed a **preparation** gap — the zinc
surviving receptor processing rather than being silently stripped. It did
**not** address the force-field treatment of the metal site. Those are
different gaps and only the first is closed. This record should not be
read as reopening DD-111.

### 10.5 Status of the remaining feasibility steps

- **Step 1 (existing trajectories) — DONE, FAILED.** Recorded above.
- **Step 2 (parameterization path audit) — NOT STARTED.** Zero compute.
  Must establish what the toolchain generates for an anionic N13 /
  protonated N14 ligand, whether the parameterization backend preserves
  that atom-level protonation or silently re-perceives it, and whether
  the force field can represent the experimental coordination at all.
- **Step 3 (short feasibility pilot) — BLOCKED** on steps 1 and 2. Not to
  be run while the metal model is unresolved.
- **Production length — deliberately undetermined.** Until the metal
  representation is physically valid, trajectory length is not a
  meaningful question and no ns budget should be discussed.

### 10.6 Scope note

Fixing this by adding a zinc-specific special case to make VAL-005 pass
would be inappropriate: it would amount to modifying the package until
the chosen benchmark worked. Any remedy should be capability-driven and
system-agnostic — detecting metal-coordination sites, validating whether
coordination is preserved through system preparation, and failing loudly
when a coordination-dependent system cannot be represented safely —
with VAL-005 then serving as an external validation case rather than the
motivation for a bespoke fix. That work is tracked separately from this
curation record.
