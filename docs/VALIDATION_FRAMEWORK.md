# Dock2MD Validation Framework

**Created 2026-08-02. Status: methodology document, not a design
decision.** This document defines *what Dock2MD's validation is for*,
*what it measures*, and *how the evidence is structured*. Like
`VALIDATION_STRATEGY.md` it is deliberately not a
`DESIGN_DECISIONS.md` entry: it does not change what the software
does, only how the project demonstrates that the software works.

## Where this sits

Three documents and three machine-readable files now divide the
validation problem between them, and the split is deliberate:

| Layer | Artifact | Answers |
|---|---|---|
| Methodology | **this document** | Why validate this way? What counts as evidence? What is the architecture? |
| Policy | [`VALIDATION_STRATEGY.md`](VALIDATION_STRATEGY.md) | On what criteria is a system admitted to the corpus, and how is the corpus maintained? |
| Registry | [`VALIDATION_CORPUS.md`](VALIDATION_CORPUS.md) | Which concrete systems exist, and what was found with each? |
| Implementation | `validation/corpus.yaml` | The same registry, machine-readable. |
| Implementation | `validation/failure_taxonomy.yaml` | The classification every automated result is emitted against. |
| Implementation | `validation/schema/system.schema.json` | The contract each corpus entry's metadata must satisfy. |
| Implementation | `validation/schema/report.schema.json` | The contract every validation run's output must satisfy. |

Nothing in `VALIDATION_STRATEGY.md` is superseded. Its selection
criteria (§3), its external/generated asset split (§4), and its
record-keeping and maintenance rules (§5, §7) remain in force
unchanged. This document sits above it and supplies the reasoning
those rules serve, plus the architecture and metrics they were missing.

---

# Part I — Philosophy

## 1. The conservation claim

Dock2MD is not a docking program and its correctness is not a docking
question. What the software actually promises is narrower and much
easier to falsify:

> Given input chemistry **C**, coordinates **X**, and metadata **M**,
> every Dock2MD transformation **T** must produce output in which
> **C** is preserved exactly, **X** is preserved to stated precision,
> and **M** is either preserved or its loss is explicitly reported.
> Where **T** must *add* information — hydrogens, force-field
> parameters, solvent, ions — the addition must be deterministic,
> documented, and reconcilable, in the sense that the original
> **C**, **X**, **M** remain recoverable from the output plus its
> provenance record.

A second principle, equal in standing to the first, governs how the
evidence for that claim is allowed to exist:

> **The regeneration rule.** Every number this project reports as
> validation evidence must be derivable automatically from
> machine-readable artifacts — the corpus, the taxonomy, the schemas,
> and the emitted reports. If a result cannot be regenerated without
> human transcription, it is not part of the validation evidence.

This is the reproducible-build position applied to scientific claims.
It is what makes the coverage matrices of §12 generated rather than
maintained, what allows two runs to be diffed mechanically when an
engine version changes, and what prevents the gap that opens in most
validation efforts between what was measured and what was written down.
Its practical consequences are worked out in §18b.

The conservation claim itself does real work downstream. It says
immediately that a docking pose 3.9 Å from the
crystal reference is not a Dock2MD failure — VAL-006 records exactly
that outcome and records it correctly, as honest evidence about the
docking engine and the system, not about the software under test. It
says equally that a residue silently renamed during preparation *is*
a failure, even when the MD that follows runs perfectly and produces
a beautiful trajectory. The second case is the dangerous one, because
nothing downstream will ever notice.

Almost every claim, metric, tier, and corpus decision in the rest of
this document is a consequence of those two principles: the first
fixes what must be true of the software, the second fixes what must be
true of the evidence.

## 2. Reconstruction validation as a distinct discipline

The computational structural biology literature has well-developed
validation traditions for docking accuracy, scoring, virtual
screening, pose plausibility, and molecular dynamics. None of them
measures what Dock2MD does. The distinction is worth stating
precisely, because reviewers arriving from any of those traditions
will otherwise assume this is a benchmark paper and evaluate it as one.

```
                        ┌─────────────────────────────────────┐
                        │  external, noisy reference           │
                        ├─────────────────────────────────────┤
  docking validation    │  crystal pose        → RMSD          │
  scoring benchmarking  │  measured affinity   → correlation   │
  virtual screening     │  activity labels     → enrichment    │
  pose prediction       │  crystal + physics   → RMSD + valid  │
  MD validation         │  experimental obs.   → ensemble      │
                        └─────────────────────────────────────┘

                        ┌─────────────────────────────────────┐
                        │  internal, exact reference           │
                        ├─────────────────────────────────────┤
  RECONSTRUCTION        │  the input itself    → conservation  │
  VALIDATION            │                                      │
                        └─────────────────────────────────────┘
```

The structural difference is epistemic, not merely topical. In the
first five rows the reference is external and itself uncertain — a
deposited crystal structure is a model, and for the ligand
specifically it is often a poor one. Shao *et al.* analysed quality
indicators across roughly 643,000 ligands in ~106,000 PDB X-ray
entries and found enormous variance in both goodness-of-fit to
experimental data and deviation from ideal chemical geometry [4], and
Smart *et al.* showed that the LLDF metric used to flag ligand
density outliers can itself give misleading results [5]. Twilight
documents whole classes of peptide ligands modelled into density that
does not support them [21], and Macnar *et al.* catalogue
crystallization-buffer components such as HEPES and MES occupying
sites where a real ligand was assumed [22].

In reconstruction validation the reference is internal and exact.
We know precisely what went in. That is a much stronger position, and
it is why this framework can detect single-atom defects that any
RMSD-based benchmark averages into invisibility.

It also means the oracle problem largely dissolves. Metamorphic
testing exists in scientific software because the expected output
usually cannot be stated in advance [26]. For most of Dock2MD's
surface it can: *output chemistry equals input chemistry* is an exact
oracle. Where it genuinely cannot — force-field parameter values, a
solvated box, an equilibrated trajectory — metamorphic relations and
physical-validity tests take over. The architecture in Part II is
organized around that split.

## 3. Two truth regimes

Both regimes are first-class. They answer different questions and
neither substitutes for the other.

**Regime I — internal consistency.** Input chemistry against output
chemistry. Deterministic, machine-checkable, needs no external
reference, runs in continuous integration, and applies to every system
in the corpus without curation cost. This is the framework's principal
mechanism for *discovering defects*.

**Regime II — external correspondence.** Reconstructed complex
against deposited crystal chemistry, with the wwPDB Chemical Component
Dictionary as the authoritative reference for bond orders and formal
charges [20]; physical plausibility through PoseBusters-class checks
[2]; and interaction recovery against contacts documented in the
primary literature — the Met318 hinge hydrogen bond of VAL-003, the
Asp27 salt bridge of VAL-004, the Asp25/Asp29 dyad of VAL-006. The
His94/96/119 triad of VAL-005 was previously listed here and has been
**removed as validation evidence**: it is a receptor–zinc first shell
that is not held in MD (all three coordinating N within 2.8 Å in
5.0–61.4% of frames across three runs) and is not a ligand contact at
all (PLIP reports it from the zinc's own site, with or without the drug
present). See DD-273 and DD-276. This is the framework's principal
source of *external biological validation*.

Regime II without Regime I is the mistake the field usually makes: a
tool is declared correct because its output reproduces a known
binding mode, while a silent chemistry defect sits underneath.
Regime I without Regime II leaves the software unable to claim it
produces anything biologically meaningful. The two are complementary,
and any statement of results should carry both.

## 4. Evidence strength levels

Mixing evidence types without ranking them is how validation claims
become unfalsifiable. Every piece of evidence this framework produces
is assigned one of five levels, from strongest to weakest:

| Level | Evidence type | Reference | Example |
|---|---|---|---|
| **E5** | Exact internal invariant | The input itself | Canonical SMILES identity; transformation-ledger balance; byte-identical determinism |
| **E4** | Exact differential test | A second run of the same system | Same ligand via two entry points yields identical chemistry; GROMACS and OpenMM topologies agree on atom count and net charge; PDB-REDO pair reconstructs identically |
| **E3** | External reference check | CCD, PoseBusters, MolProbity | Bond orders match the CCD entry; pose passes all PoseBusters geometry checks |
| **E2** | Physical plausibility | Physics, not experiment | `grompp` accepts with zero warnings; minimization converges; single-point energy finite; density in range |
| **E1** | Long-timescale observation | A trajectory | 1 ns run completes; RMSD plateaus; a documented interaction is occupied in *n*% of frames |

The ordering is deliberately counter-intuitive for readers from an MD
background, and worth defending explicitly. A completed 1 ns
simulation showing a stable trajectory (E1) is *weaker* evidence of
software correctness than an exact graph-identity check (E5), because
a trajectory can be perfectly stable while simulating the wrong
molecule. DD-125 is the concrete instance: the OpenMM CHARMM-GUI path
placed the ligand at the coordinate origin, and nothing about the
resulting simulation's mechanics would have objected. Only a
coordinate check catches it, and a coordinate check costs
milliseconds.

The useful summary statement this enables is:

> Every correctness claim Dock2MD makes is supported by evidence at
> level E3 or above. E2 and E1 evidence is reported as corroboration,
> never as the primary basis for a claim.

Levels also govern how results are worded. An E1 observation licenses
"the prepared system runs stably for 1 ns"; it does not license any
statement about the underlying ensemble, for which the published
guidance is a minimum of five to ten replicas [10].

## 5. Scope

### Measured

Chemical-graph identity between the input ligand and every downstream
representation, covering bond orders, formal charges, aromaticity
perception, stereo descriptors, and element assignment.
Atom-count conservation, with every addition and deletion attributable
to a declared operation. Coordinate fidelity, reported as per-atom
maximum deviation rather than RMSD, because RMSD hides single-atom
faults. Metadata survival: chain identifiers, residue names and
numbers, insertion codes, the element column, occupancy, B-factor,
alternate-location indicators, and TER/CONECT semantics. Determinism.
Cross-pathway convergence. Cross-backend topology equivalence. And
failure behaviour — whether the software refuses what it should
refuse, with an actionable message.

### Not measured

Docking pose accuracy as a Dock2MD quality metric. It is reported as
*system characterization*, exactly as `VALIDATION_CORPUS.md` already
does, and never as a pass or fail on the software. Scoring-function
correlation with affinity, and screening enrichment: out of scope
entirely **for this framework**, which is not the same as out of scope
for the project — see the note immediately below. Force-field accuracy
against experiment — Dock2MD consumes
CGenFF, GAFF2, and OpenFF, whose accuracy is characterized in their
own literature [13][14][15]; what is validated here is correct
invocation and correct parameter transfer, not parameter quality.
Binding free energies of any kind. MD ensemble accuracy against
experimental observables, since Dock2MD makes no claim to improve MD
physics.

Stating these exclusions explicitly, with reasons, is itself a
contribution. Sastry *et al.* remains one of the few studies that
isolated structure preparation as an independent variable rather than
letting it disappear into a screening result [1], and the conflation
they were working against is still the norm.

### The project makes a second claim, and this framework does not evaluate it

Everything above serves the conservation claim of §1: that chemistry,
coordinates and metadata survive every transformation or that their loss
is reported. Dock2MD also makes a **ranking claim** — that it produces a
meaningful and explainable ordering of compounds after docking and
interaction analysis. That is a different assertion about a different
part of the software, and it cannot be evidenced by the same means: no
amount of demonstrating that a complex was reconstructed faithfully says
anything about whether the resulting order is useful.

So the ranking claim is evaluated **separately, against an independent
screening benchmark**, and deliberately not here. Enrichment is excluded
from this framework because it is the wrong instrument for the
conservation claim, not because the project declines to measure it. The
two lines of evidence stay apart on purpose: the corpus answers whether
Dock2MD prepares systems correctly, and it is not redefined into a
docking benchmark by the existence of the other claim.

That separation carries an obligation in the other direction too. A
ranking result can never substitute for reconstruction evidence — a
favourable enrichment number obtained on top of a silently mis-built
complex would be exactly the conflation Sastry *et al.* warned about,
arrived at from the opposite side. Regime I remains the precondition,
not a formality the benchmark supersedes.

The ranking claim's design, evidence and acceptance criteria live in
`docs/DESIGN_DECISIONS.md`: DD-049/050/051 for the foundations, DD-178/179
for the current scoring model and its benchmark gate, DD-197 for the
Validation D methodology (proposed, not yet executed) and DD-207 for
author-declared geometric constraints. The benchmark itself is specified in
`docs/BENCHMARK_DESIGN.md` and `docs/BENCHMARK_EVALUATION_SPEC.md`, and
synthesized in `docs/RANKING_SYSTEM.html`. Nothing in this framework
governs them. As of this writing the ranking claim is designed and partly
run (Experiment A, no conclusion drawn), not yet evidenced.

---

# Part II — Validation architecture

## 6. The Transformation Ledger

The framework's keystone is not a test. It is a data structure.

Dock2MD's pipeline is a sequence of transformations, and the
conservation claim of §1 is only checkable if each transformation
declares what it did. The Transformation Ledger makes that declaration
a first-class architectural object rather than an incidental log:
an append-only, event-sourced record in which every stage emits an
entry, and validation becomes reconciliation over the sequence.

Each ledger event records:

```
operation          canonical name of the transformation
stage              pipeline stage that emitted it
inputs             content-addressed identity of every input artifact
outputs            content-addressed identity of every output artifact
atoms_created      count + identity, with the reason for each
atoms_removed      count + identity, with the reason for each
coordinates_changed  which atoms moved, by how much, and why
chemistry_changed    any change to bond order, charge, or stereo (normally empty)
metadata_changed     renames, renumbering, dropped fields — with the mapping
policy_decisions     every choice made under ambiguity (altloc A, His tautomer, ...)
reason             free text, human-readable
```

Validation then reduces to a question that has an exact answer:

```
   input artifact
         │
         ▼
   ┌───────────────┐   emits    ┌──────────────────────┐
   │ transformation │ ────────► │ Transformation Ledger │
   └───────────────┘            └──────────────────────┘
         │                                │
         ▼                                ▼
   output artifact ──────────► reconstruction validator
                                          │
                                          ▼
                              does the accounting balance?
```

The reconciliation is arithmetic, not judgement. Output atom count
must equal input atom count plus the sum of declared additions minus
the sum of declared deletions. Any atom in the output that no ledger
event claims responsibility for is a defect
(`BEHAVIOR.SILENT_GUESS` or `CHEM.*`, depending on what it is). Any
coordinate that changed during an operation that declared no
coordinate change is a defect — that is DD-125's class, reduced to a
one-line assertion. Any chemistry change at all, outside the small set
of operations permitted to make them, is a defect.

This converts an entire family of bugs from "we hope someone notices"
into "the arithmetic must balance." It also produces, as a free
by-product, the provenance record the conservation claim requires for
recoverability, and it dovetails with the existing `md_ledger.py` and
`publication_provenance.py` machinery rather than duplicating it.

Two design notes. First, the ledger must be emitted whether or not
anyone is validating; a ledger that only exists under test would drift
from production behaviour. Second, `policy_decisions` is the field
that makes the silent-failure policy of Appendix C enforceable — a
decision made under ambiguity and not recorded is itself a
`BEHAVIOR.SILENT_GUESS` finding, regardless of whether the decision
was correct.

## 7. Four tiers

| Tier | Name | Runtime | Where it runs | What it covers |
|---|---|---|---|---|
| **T0** | Invariant / synthetic | seconds | Every commit, hosted CI | ~40 hand-built minimal PDB/SDF cases, each probing exactly one challenge. Pure Python, no external binaries |
| **T1** | Fixture regression | minutes | Every commit, hosted CI | Frozen real engine outputs plus gold-standard reconstructions. Parser and reconstruction only, no MD |
| **T2** | Real reconstruction | ~1–4 h | Nightly / pre-release, self-hosted | Full corpus through every entry point to complex output; real RDKit, PDBFixer, PoseBusters; topology generation via `grompp` and OpenMM system build — but no dynamics |
| **T3** | Real MD | days | Release validation, manual | Flagship subset, real MD on both backends, replicas, `physical_validation` [8] |

The load-bearing constraint is that **T0 and T1 must have zero
dependency on GROMACS, OpenMM, CGenFF, or any docking binary.** That
is what makes hosted CI viable at all, and it is achievable because
roughly 85% of the defect classes in `validation/failure_taxonomy.yaml`
are catchable without ever running a simulation. DD-125 needs a
coordinate comparison. DD-124's hydrogen mislabeling needs a graph
comparison. DD-109's ligand-detection regression needs neither
dynamics nor docking. The defects that have actually occurred in this
codebase are, with few exceptions, cheap to catch.

T2 needs the full conda stack and so runs self-hosted or
containerized. T3 is the only tier that requires a multi-day budget,
and by the evidence-level ordering of §4 it is also the tier
contributing the weakest evidence — which is the correct reason to run
it last and least, not a reason to skip it.

## 8. The reconstruction validator

A library, callable identically from tests, from CI, and from a
user-facing command. Each check maps to exactly one failure class in
`validation/failure_taxonomy.yaml` and carries an evidence level.

| Property | Check | Reference | Class | Level |
|---|---|---|---|---|
| Bond orders | RDKit canonical SMILES of output equals reference, H-suppressed | Input ligand or CCD | `CHEM.BOND_ORDER` | E5/E3 |
| Formal charges | Per-atom `GetFormalCharge()` through the atom map; plus net charge | Reference | `CHEM.FORMAL_CHARGE` | E5 |
| Stereochemistry | `AssignStereochemistryFrom3D` → CIP code per centre; E/Z per double bond | Reference | `CHEM.STEREO_CENTER` / `STEREO_BOND` | E5 |
| Atom identity | Element, degree, aromatic flag per mapped atom | Reference | `CHEM.ATOM_IDENTITY` | E5 |
| Atom mapping | Automorphism-aware graph match [24][25]; **fail if more than one valid mapping exists and they disagree on coordinates** | Reference graph | `MAP.AMBIGUOUS` | E5 |
| Coordinate transfer | Per-atom **maximum** deviation, threshold 1e-3 Å | Input coordinates | `COORD.TRANSFER_MISMATCH` | E5 |
| Geometry | Bond lengths and angles; PoseBusters geometry suite [2] | CCD ideal + physics | `COORD.GEOMETRY_DISTORTION` | E3 |
| Hydrogen placement | H count by heavy-atom parent; no H on an impossible parent; element labels correct | Deterministic rules | `HYDROGEN.*` | E5 |
| Ring integrity | SSSR ring count and ring sizes identical | Reference | `CHEM.RING_TOPOLOGY` | E5 |
| Aromaticity | Per-ring aromatic flags identical; Kekulé form round-trips | Reference | `CHEM.AROMATIC` | E5 |
| CONECT | Every intra-ligand bond has a CONECT pair and vice versa | Output self-consistency | `PDBFMT.CONECT_*` | E5 |
| PDB formatting | Strict column-position validation; re-parse own output and compare | PDB specification | `PDBFMT.COLUMN_MISALIGN` | E5 |
| Chain identifiers | Chain-ID set in equals out, or a declared mapping exists; no collision | Input | `META.CHAIN_*` | E5 |
| Residue naming | Every residue name preserved unless in a declared rename table | Input | `META.RESNAME_CHANGED` | E5 |
| Element column | Columns 77–78 populated and consistent with perceived element, 100% of atoms | Derived | `PDBFMT.ELEMENT_COLUMN` | E5 |
| Coordinate precision | No value overflowing `%8.3f`; no scientific notation | PDB specification | `PDBFMT.*` | E5 |
| Duplicate atoms | No two atoms within 0.1 Å; no duplicate (chain, resnum, name, altloc) | Self | `PDBFMT.DUPLICATE_ATOM` | E5 |
| Missing atoms | Per-residue atom set against CCD or force-field rtp expectation | CCD / rtp | `TOPOLOGY.PARAM_MISSING` | E3 |
| Atom accounting | Ledger reconciliation (§6) | Ledger | `BEHAVIOR.SILENT_*` | E5 |
| Metadata preservation | B-factor, occupancy, altloc, insertion code, TER placement, SEQRES consistency | Input | `META.*` | E5 |

---

# Part III — Corpus design

## 9. Corpus optimization: why pathways beat proteins

This section states the framework's central practical claim, because
it is genuinely different from how benchmark suites are normally
assembled and it should not be buried.

**Adding proteins has diminishing returns. Multiplying pathways has
increasing returns.**

The argument is empirical, and the evidence is this project's own
defect history:

| System | Defect found | What actually varied |
|---|---|---|
| VAL-004 (1RA2/FOL) | DD-109 — ligand auto-detection regression, FOL is BioLiP-listed | ligand identity **metadata** |
| VAL-005 (1CIL) | DD-111 — metal-ion MD gap | non-standard bonding |
| VAL-007 (CHARMM-GUI 3HTB) | DD-117 ligand-directory naming; DD-119/DD-123 `ethers.n.tdb` MET1 terminus collision | **input provenance** — same molecule, different origin |
| VAL-007 → OpenMM | DD-125 — ligand placed at the coordinate origin | **backend pathway** |
| DD-124 integration | ligand hydrogen mislabeling | **analysis pathway** |

Not one of these was discovered by varying the ligand's medicinal
chemistry. Every one was discovered by varying provenance, pathway, or
metadata while holding chemistry approximately constant. VAL-007 —
the single highest-yield system in the corpus, three real defects — is
chemically the *least* novel entry it contains. It is 3HTB with JZ4,
the same molecular system as VAL-002, arriving through a different
door.

The reason is structural rather than accidental. Chemistry variation
mostly exercises the same code with different data; the RDKit graph
operations that handle a flexible ligand are the operations that
handle a rigid one. Pathway variation exercises *different code* — a
different parser, a different normalizer, a different backend
adapter — and each of those is an independent opportunity for the
conservation claim to be violated. Marginal information gain from the
*n*th protein falls off quickly. Marginal information gain from the
*n*th pathway does not, because each pathway that has never been run
has never been checked.

This has a direct consequence for corpus construction, and it is the
operating principle for everything in §10–§13: **a system earns its
place by the number of independent reconstruction challenges and
pathways it contributes, never by its biological class.** Where two
candidates cover the same challenge set, taxonomy is the tiebreaker
and nothing more.

It also produces the framework's cheapest and strongest experiment,
described next.

## 10. Provenance multiplication

Take one system whose chemistry is completely known and drive it
through every entry point the software supports. Because the molecule
is identical in every branch, any chemical divergence between branches
is a defect *by construction* — no external reference required, no
curation, no judgement call. This is E4 evidence, and it is nearly
free.

```
                      3HTB + JZ4  (one molecule, known chemistry)
                            │
   ┌──────────┬─────────┬───┴────┬─────────┬──────────┬──────────┐
   │          │         │        │         │          │          │
 EP-1       EP-2      EP-3     EP-4      EP-5       EP-6       EP-7
 Dock2MD   co-crystal external  generic  CHARMM-GUI  apo       batch
 docks     extraction docking   complex   export     (no lig)
   │          │         │        │         │          │          │
   └──────────┴─────────┴───┬────┴─────────┴──────────┴──────────┘
                            │
              ┌─────────────┴─────────────┐
              ▼                           ▼
        TP-1 GROMACS                TP-2 OpenMM
              │                           │
              └─────────────┬─────────────┘
                            ▼
              ┌───────────────────────────┐
              │  is the chemistry the      │
              │  same in every branch?     │
              │  (canonical SMILES,        │
              │   net charge, atom count,  │
              │   coordinates)             │
              └───────────────────────────┘
```

3HTB is scientifically the least interesting protein in the corpus and
operationally the most valuable, precisely because it is cheap enough
to re-enter eight times. A reviewer asking "why T4 lysozyme again?"
should be answered directly: it is the provenance control, and its
scientific ordinariness is what makes the control clean.

## 11. Reconstruction challenge taxonomy

Thirty-one challenges are catalogued in full in **Appendix A** and
mirrored in `validation/corpus.yaml` as controlled tags. They fall into
four groups, and for most purposes the group summary is what matters:

| Group | Theme | Count | Essential | What it stresses | Primary modules |
|---|---|---|---|---|---|
| **A** | Chemical-graph integrity | 11 | 8 | Whether the molecular graph survives: bond orders, aromaticity, stereo, charge, symmetry, fragments, rare elements | `chemistry`, `ligand_chemistry_restoration`, `rdkit_utils`, `ligand_preparer` |
| **B** | Coordinate & geometry integrity | 6 | 5 | Whether positions survive: precision, origin, alternate locations, missing atoms, interface clashes | `receptor_ligand_extraction`, `complex_preparation`, `writer`, `parser` |
| **C** | Provenance & metadata integrity | 10 | 9 | Whether identity survives: input origin, chain IDs, residue naming, ligand detection, non-standard residues, terminus handling | `charmm_gui_project`, `identify_receptor_bound_ligand`, `gromacs_backend`, `topology_merge` |
| **D** | Structural & biological complexity | 12 | 3 | Whether real biological complexity is handled: multimers, metals, cofactors, glycans, covalency, membranes, predicted models | whole pipeline |

Group C carries the highest historical defect yield despite being the
group that adds no new chemistry, which is §9's argument restated in
taxonomy form. Group D contains most of the corpus's *scope
boundaries* — glycosylation, membranes, nucleic acids, covalent
inhibitors — and those are classified rather than excluded, per the
status ladder in §16.

Twenty-one challenges are Essential. **Covering all of them requires
12–14 systems**, since a well-chosen system carries four to eight
challenges at once. Below twelve, pathway independence starts to
break — a single system cannot simultaneously be apo and multi-ligand.
Above sixteen, additions are buying redundancy.

## 12. Workflow pathway coverage

Nine entry points and nine terminal pathways are defined by the
current CLI and module structure.

**Entry points** — EP-1 receptor + ligand, Dock2MD docks · EP-2
co-crystal, ligand extracted in place · EP-3 external docking output
(eight engines) · EP-4 generic pre-made complex · EP-5 CHARMM-GUI
export directory · EP-6 apo receptor, no ligand · EP-7 batch /
multi-ligand · EP-8 AlphaFold model receptor · EP-9 resume from an
interrupted run.

**Terminal pathways** — TP-1 GROMACS topology and MD · TP-2 OpenMM
system and MD · TP-3 static interaction analysis · TP-4 trajectory
analysis suite · TP-5 ranking and score aggregation · TP-6 fingerprint
and dataset export · TP-7 docking validation and redocking · TP-8
publication provenance bundle · TP-9 complex PDB output only.

**Force-field branches** multiply TP-1 and TP-2 — FF-1 CGenFF/CHARMM36,
FF-2 GAFF2/amber14sb, FF-3 OpenFF Sage/amber14sb, FF-4
CHARMM-GUI-supplied parameters with no local parameterization.

The full cross-product is 81 cells, which is the combinatorial trap
`VALIDATION_STRATEGY.md` §2.2 already warns against. The defensible
reduction: every entry point is exercised at least once against TP-1
and once against TP-9; every terminal pathway at least once; every
force-field branch at least once; and the cross-product is exercised
only where code paths genuinely diverge. The one place they
unambiguously do is CHARMM-GUI, which has separate normalization code
for GROMACS (DD-099) and for OpenMM (DD-125's site) — that cross is
mandatory, and it is exactly where two defects already lived.

| # | Pathway | System | Status |
|---|---|---|---|
| W1 | EP-1 → TP-1 (FF-1) | VAL-002 | covered |
| W2 | EP-1 → TP-1 (FF-2) | VAL-003 | covered |
| W3 | EP-1 → TP-1 (FF-3) | cross_ecosystem_donepezil | covered |
| W4 | EP-1 → TP-2 | VAL-003 | ran on pre-DD-124 code — **re-run required** |
| W5 | EP-2 → TP-1 | VAL-004, VAL-006 | covered |
| W6 | EP-3 Vina → TP-1 | VAL-009 (on VAL-003) | covered |
| W7–W12 | EP-3 smina / GNINA / AutoDock4 / rDock / PyRx / GOLD → TP-9 | — | **gap** |
| W13 | EP-4 → TP-1 | DD-102/104 fixtures | fixture-level only |
| W14 | EP-5 → TP-1 (FF-4) | VAL-007 | covered |
| W15 | EP-5 → TP-2 (FF-4) | VAL-007 | covered — found DD-125 |
| W16 | EP-6 → TP-1 | VAL-001 | covered |
| W17 | EP-6 → TP-2 | VAL-001 | covered |
| W18 | EP-7 → TP-9 | — | **gap** |
| W19 | EP-8 → TP-1 | — | **gap** |
| W20 | EP-9 → TP-1 | integration tests only | **gap** |
| W21 | any → TP-4 (GROMACS) | VAL-003–007 | covered |
| W22 | any → TP-4 (OpenMM) | DD-124 | partial — sasa/thermodynamics excluded |
| W23 | any → TP-7 | VAL-003–006 | covered |

Nine real gaps, of which seven (W7–W12, W18) terminate at TP-9 and
need no MD whatsoever. That is the cheapest high-yield work available,
and it targets the engine-parser surface where the GOLD
multi-file-per-compound defect already appeared.

## 13. Minimal publication corpus

Fourteen real systems, eleven negative controls, and roughly forty
synthetic T0 cases. Every system is justified by the *unique*
challenges it adds; none is present for its biological class alone.

### Retained from VAL-001–009, re-roled

| ID | System | Role in this framework | Unique challenges | Pathways |
|---|---|---|---|---|
| VAL-001 | 3HTB apo | Apo pathway | D11, EP-6 | W16, W17 |
| VAL-002 | 3HTB + JZ4 | Baseline and **provenance-multiplication substrate** | A1, A2 | W1 + the EP multiplication set |
| VAL-003 | 1IEP + STI | Flexible ligand; external-docking entry point | ligand.flexible, A4, EP-3 | W2, W4, W6, W21, W23 |
| VAL-004 | 1RA2 + FOL | Charged ligand; BioLiP-exclusion detection | A7, C4 | W5 |
| VAL-005 | 1CIL + ETS | Metalloprotein | D3, A11 | W5 |
| VAL-006 | 1HXW + RIT | Obligate homodimer, interfacial site | D1, C5, C2 | W5 |
| VAL-007 | 3HTB + JZ4, CHARMM-GUI | CHARMM-GUI provenance | C1, C9, FF-4 | W14, W15 |

VAL-008's original role (aromatic / H-bond-rich ligand) is
**dissolved rather than filled**: challenge A4 is already carried by
VAL-003, and interaction-detection sensitivity is a metric, not a
system. VAL-009 remains a *pathway* record attached to VAL-003, which
is what the 2026-07-31 reassessment already concluded.

### Added

| ID | Profile | Unique challenges | Why it earns a slot |
|---|---|---|---|
| VAL-010 | Co-crystal with multiple HETATM groups — real ligand plus buffer (HEPES/MES/GOL) plus ion, and two identical ligand copies | C5, C6, A8 | The ligand-detection cluster produced six DDs; no current system has a genuinely ambiguous HET landscape. Highest expected yield of any addition |
| VAL-011 | Alternate locations, missing side chains, insertion codes, and a non-standard residue (MSE or PTR) — e.g. a Fab or a partly disordered enzyme | B3, B4, B6, C8, D2 | Collapses five Essential challenges into one system. Pure metadata stress, no new chemistry |
| VAL-012 | Symmetric, multi-stereocentre, charged natural product (glycoside or macrolide preferred) | A5, A6, A7, A10, D4 | Highest challenge density available in a single ligand; directly enables resolving DD-103B |
| VAL-013 | Oxidoreductase with a bound cofactor (NAD/FAD/HEME) plus a distinct small-molecule ligand | D4, C6, A11 | Forces the distinction between a receptor-integral non-standard residue and a ligand — untested today |
| VAL-014 | AlphaFold model of an existing corpus target | D8, EP-8 | Free, differential against its experimental counterpart, and probes every metadata-absence path at once [16][17] |
| VAL-015 | PDB-REDO differential pair of an existing entry | differential self-consistency | One extra download of a system already held; yields a genuinely novel E4 test |
| VAL-016 | Halogen-rich plus boronic-acid or rare-element ligand | A9, FF-coverage boundary | Probes element inference and CGenFF penalty surfacing [13] — the "does it warn when it should" path |

Coverage: all 21 Essential challenges and 8 of 12 Optional-High.
Deliberately uncovered — D5 glycosylation (partial via VAL-012), D7
membrane, D12 nucleic acid, D6 covalent (a negative control by design).

### Negative controls

| ID | Input | Expected outcome |
|---|---|---|
| NEG-001 | Ligand with no CONECT and no template | `CHEM.BOND_ORDER` refusal |
| NEG-002 | Two equally plausible ligand candidates, no override | `LIGDETECT.AMBIGUOUS_CANDIDATE`, candidates listed |
| NEG-003 | Missing backbone residues (chain gap) | Refusal (DD-311); there is no `--allow-gaps` flag: the remedy is a modelled loop or a `TER` record (DD-316) |
| NEG-004 | Covalent inhibitor bonded to protein | Detected and refused |
| NEG-005 | Non-standard residue with no force-field entry | `TOPOLOGY.RTP_LOOKUP_FAIL`, actionable message |
| NEG-006 | Metal ion with no available parameters | Refusal (DD-111 boundary) |
| NEG-007 | Truncated docking output | `PARSE.TRUNCATED_INPUT` |
| NEG-008 | Docking output with zero poses | `PARSE.EMPTY_RESULT`, non-zero exit |
| NEG-009 | Chain-ID collision on merge | `META.CHAIN_COLLISION` |
| NEG-010 | Coordinates exceeding PDB field width | `PDBFMT.COLUMN_MISALIGN` |
| NEG-011 | Membrane protein or nucleic-acid complex | Clear unsupported-limitation message, not a crash |

Each asserts error class, message substring, and exit code together,
so that failing for the *wrong reason* is itself a failure.

### Runtime

T0 seconds; T1 minutes; T2 for all fourteen systems and
twenty-three pathways, reconstruction plus topology without dynamics,
approximately two to four hours on a single 8-core workstation; T3 for
a five-system flagship subset across two backends with three replicas
at 1 ns, approximately three to five days.

## 14. Ideal long-term corpus

Thirty-two systems. The fourteen above, plus six for
challenge completion (membrane protein, glycoprotein,
protein–nucleic-acid complex, macrocycle, peptide ligand, and a
low-resolution / ultra-high-resolution pair); eight from the Astex
Diverse Set stratified by ligand difficulty, supplying breadth
statistics at negligible curation cost; four PoseBusters time-split
entries deposited after 2021, guarding against the corpus having been
implicitly tuned to older PDB conventions; three further PDB-REDO
differential pairs; and one extended-CCD / mmCIF-only entry, which
will become Essential rather than optional within the software's
lifetime [27]. Negative controls extend to roughly twenty-five, about
one per `BEHAVIOR.*` and `LIGDETECT.*` class, and the docking-engine
matrix extends to all eight engines against every shape variant for
which real output can be obtained.

Target coverage at that scale is 31/31 challenges, 9/9 entry points,
9/9 terminal pathways, and 4/4 force-field branches.

---

# Part IV — Metrics

## 15. Metric families

Metrics are grouped into four families plus a corroborating tier. The
grouping is not cosmetic: each family maps to one component of the
conservation claim in §1, and every primary metric has a target of
100% by construction, so that any deviation is a defect rather than a
score.

### Chemistry — does **C** survive?

| Metric | Definition | Target | Level |
|---|---|---|---|
| Graph fidelity rate | % of reconstructions whose canonical SMILES equals the reference | 100% | E5/E3 |
| Stereochemistry recovery | % of stereocentres with preserved CIP code | 100% | E5 |
| Charge preservation | % of atoms with preserved formal charge; net charge exact | 100% | E5 |
| Ring & aromaticity correctness | % with identical SSSR and aromatic-flag sets | 100% | E5 |
| Sanitization pass rate | % passing RDKit `SanitizeMol` | 100% | E5 |

### Coordinates — does **X** survive?

| Metric | Definition | Target | Level |
|---|---|---|---|
| Max coordinate deviation | Per-atom maximum \|Δ\|, reported as a distribution | < 0.001 Å | E5 |
| Physical plausibility | PoseBusters pass rate, per-check breakdown [2] | 100% | E3 |

### Metadata — does **M** survive?

| Metric | Definition | Target | Level |
|---|---|---|---|
| Metadata preservation rate | % of runs preserving chain IDs, residue names/numbers, insertion codes, element column, occupancy, B-factor, altloc | 100% | E5 |
| Atom-accounting balance | % of runs where the Transformation Ledger reconciles exactly | 100% | E5 |

### Execution — is the behaviour correct and repeatable?

| Metric | Definition | Target | Level |
|---|---|---|---|
| Topology generation success | `grompp` with zero warnings / OpenMM system built | 100% | E2 |
| Cross-backend equivalence | GROMACS vs. OpenMM agreement on atom count, net charge, per-atom charge, bonded-term count | 100% | E4 |
| Determinism rate | % byte-identical across repeated identical runs | 100% | E5 |
| Negative-control refusal | % of should-fail inputs refused **with the correct error class** | 100% | E5 |
| Pathway coverage | Covered / total from §12 | 23/23 | — |
| Failure-class distribution | Counts per class from the taxonomy | — | — |

### Corroborating (reported, not claimed on)

Minimization convergence; MD completion; 1 ns stability indicators
(RMSD plateau, density within 990–1020 kg/m³, energy drift); wall-clock
per stage; peak memory; disk footprint; test counts and coverage; and
interaction recovery against literature-documented contacts. That last
one is scientifically appealing but rests on a soft reference, so it is
presented as case-study evidence rather than as a rate.

Two framing points. First, primary metrics have a target of 100% and
corroborating metrics have no target — a clean rhetorical position that
avoids looking like a leaderboard. Second, the paper's evidence is not
a table of ones; it is the defect history plus the refusal matrix. A
framework that reports 100% everywhere and has never found anything has
not been shown to work.

**Explicitly excluded as metrics:** docking RMSD to crystal (reported
as system characterization only), affinity correlation of any kind,
and screening enrichment.

---

# Part V — Failure taxonomy

The complete, authoritative classification lives in
`validation/failure_taxonomy.yaml`. It is two-level
(`AREA.SPECIFIC`) with fourteen areas: `CHEM`, `COORD`, `MAP`,
`HYDROGEN`, `META`, `PDBFMT`, `PARSE`, `LIGDETECT`, `TOPOLOGY`,
`BACKEND`, `SIMPREP`, `BEHAVIOR`, `ENV`, and `UNKNOWN`.

Every finding carries `class`, `severity`, `system_id`, `pathway_id`,
`tier`, `evidence_level`, `detected_by`, `observed`, `expected`, and
`expected_failure` — the last of which lets a negative control report
as a *pass* when it correctly fails.

Two areas deserve emphasis because they are routinely omitted from
classification schemes. `BEHAVIOR.*` covers policy violations rather
than crashes — `SILENT_GUESS`, `SILENT_DISCARD`, `SILENT_OVERWRITE`,
`NONDETERMINISTIC`, `MISSING_WARNING`, `WRONG_ERROR_CLASS`,
`UNACTIONABLE_MESSAGE` — and it is where this framework's most
publishable findings live, because those are the failures scientific
software most needs classified and least often classifies. `ENV.*`
covers missing dependencies, unavailable licences, resource
exhaustion, and timeouts; it is excluded from defect rates entirely,
which is what keeps those rates honest. Anything landing in
`UNKNOWN.UNCLASSIFIED` is itself a taxonomy bug and is treated as one.

---

# Part VI — Regression architecture

## 16. Support status ladder

No capability area is declared "out of scope." Each is classified, and
the classification is expected to change as the software evolves:

**Fully supported** — validated end to end, permanent regression
coverage · **Partially supported** — works on a defined subset, with
the boundary documented · **Experimental** — implemented, not yet
validated against real systems · **Current limitation** — known not to
work, with a negative control asserting a clean refusal ·
**Future work** — not implemented, no code path.

Every entry in `validation/corpus.yaml` and every challenge in
Appendix A carries one of these five.

## 17. Directory layout

```
validation/
├── corpus.yaml                       # master registry, one entry per system
├── failure_taxonomy.yaml             # Part V, machine-readable
├── schema/
│   ├── system.schema.json            # contract for each corpus entry
│   └── report.schema.json            # emitted result format
├── systems/
│   └── VAL-003_1IEP/
│       ├── system.yaml               # schema-validated metadata
│       ├── inputs/
│       │   ├── MANIFEST.sha256
│       │   └── 1IEP.pdb
│       ├── reference/                # Regime II ground truth
│       │   ├── ligand_reference.sdf       # from the CCD; bond orders authoritative
│       │   └── known_interactions.yaml    # literature contacts with citations
│       ├── expected/                 # Regime I gold standards
│       │   ├── reconstruction.canonical_smiles
│       │   ├── atom_ledger.json
│       │   ├── topology_summary.json      # counts and charges, not the whole .top
│       │   └── tolerances.yaml            # per-check thresholds, each justified
│       └── pathways/
│           ├── W2_ep1_tp1_gaff2.yaml      # shipped template plus overrides only
│           └── W4_ep1_tp2.yaml
├── negative_controls/
│   └── NEG-004_covalent_ligand/
│       ├── system.yaml
│       ├── input.pdb
│       └── expected_failure.yaml     # error class, message substring, exit code
├── synthetic/                        # T0
│   └── T0-017_altloc_ab/
└── reports/                          # generated, gitignored, published per release
```

Pathway configurations reference the **shipped templates**
(`md_standard`, `md_apo`, `md_charmm`, …) with overrides only, never
ad-hoc YAML. Surfacing template flaws as a side effect of validation
is a deliberate property of the corpus, not an accident.

## 18. Fixture size policy

Gold standards stored in-repo are *summaries*: canonical SMILES
strings, JSON count-and-charge summaries, SHA-256 manifests. All tiny.
Actual PDB inputs live in-repo only below 500 KB, which covers most
single-chain entries. Trajectories, full topologies, and CHARMM-GUI
packages live outside the repository with a manifest and a DOI. This
keeps the repository clonable while leaving every claim verifiable,
and it extends the regenerable-artifact mechanism already established
in `VALIDATION_STRATEGY.md` §4.2.

## 18b. Structured reports

The four machine-readable artifacts form a closed loop, and the report
schema is what closes it:

```
   system.schema.json          (what a corpus entry must declare)
            │
            ▼
      validation run           (emits a Transformation Ledger + checks)
            │
            ▼
   report.schema.json          (what a run must emit)
            │
            ▼
   paper tables · CI dashboards · defect statistics · figures
```

Every validation run emits one JSON document conforming to
`validation/schema/report.schema.json`, carrying the run's identity and
toolchain versions, a Transformation Ledger summary including the
atom-accounting balance and the full list of `policy_decisions`, every
check attempted with its status, evidence level, metric family, and
reference source, every classified failure, and the computed metrics
grouped by the §15 families.

The governing rule is worth stating plainly: **every number the paper
reports must be derivable from a set of these documents without human
transcription.** A metric that cannot be regenerated from reports is
not a result. This is what makes the coverage matrices of §12
generatable rather than hand-maintained, and it is what allows two runs
to be diffed mechanically when an engine version changes.

Three design points that are load-bearing rather than incidental.
Passing checks are recorded, not only failures, because otherwise
"check passed" and "check never ran" are indistinguishable and no rate
is computable. `reference_source` on each check is what separates
Regime I from Regime II mechanically instead of by convention. And
`ENV.*` failures are counted in their own field, so excluding them from
defect rates is enforced by the schema rather than remembered.

## 18c. Version declaration

Compatibility between the machine-readable artifacts is asserted by
field and never inferred from a filename. `failure_taxonomy.yaml`
declares `taxonomy_version`; both schemas declare `schema_version`;
`corpus.yaml` declares `corpus_version` plus the schema and taxonomy
versions it was authored against; and every report declares
`report_version`, `schema_version`, `taxonomy_version`, and
`corpus_version`.

This matters most at the point it is easiest to skip. A failure class
recorded without its taxonomy version becomes uninterpretable the
moment the taxonomy is edited, and two reports are only directly
comparable when their `corpus_version` matches — a major bump means an
expected output changed, which is exactly the situation in which
silently comparing them would be wrong.

## 19. Versioning and regression selection

The corpus is versioned independently of the software, using semantic
versioning. `corpus-1.0.0` accompanies the paper, is frozen, and is
archived with a DOI. Adding a system is a minor bump. **Changing an
expected output is a major bump and requires a recorded
justification** — this is the mechanism that prevents gold standards
from silently drifting to match bugs, and it needs to be enforced
socially as well as procedurally.

Regression selection follows `VALIDATION_STRATEGY.md` §3 criterion 4:
**every system that has ever discovered a defect becomes a permanent
T1 fixture, forever, regardless of redundancy.** On current evidence
the permanent set is the 3HTB+JZ4 CHARMM-GUI export (DD-117, DD-123,
DD-125), 1RA2/FOL (DD-109), 1CIL (DD-111), the generic-PDB fixture
(DD-102, DD-108), and whichever fixture reproduces DD-124's hydrogen
mislabeling. Entries are never deleted, only deprecated with a
recorded reason.

---

# Part VII — Public datasets

Judged solely on value for reconstruction validation, not on the
purpose each was designed for.

| Dataset | Verdict | Reasoning |
|---|---|---|
| **PoseBusters** (tool + 428-complex set) | **Adopt** | Purpose-built for structural and chemical validity, RDKit-based, time-split, openly redistributable [2]; now used inside CHARMM-GUI's own docking front end [19]. Adopt the software unconditionally; use a stratified ~30–50 subset as an extended Regime II set. Do not reimplement its checks — citing it is stronger evidence than a home-grown equivalent |
| **wwPDB Chemical Component Dictionary** | **Adopt as infrastructure** | Not a benchmark; the authoritative reference for ligand bond orders and formal charges [20]. This is the Regime II chemistry oracle |
| **Astex Diverse Set** (85) | **Adopt** | Small, hand-curated for quality and diversity, freely available, long-standing community reference. Best size-to-quality ratio available; ideal as the extended-corpus backbone |
| **PDB-REDO** | **Adopt selectively** | Under-appreciated here: gives the same PDB entry in two re-refined versions, a natural differential (E4) test. If reconstruction differs between them, that is a defect. ~5 pairs |
| **Binding MOAD** | **Use selectively** | Distinguishes biologically relevant ligands from crystallization artifacts — directly useful for challenge C6 [22] |
| **AlphaFold DB** | **Adopt, 1–2 entries** | Free and structurally deficient in exactly the ways that stress this pipeline: no HETATM, no waters, no crystallographic metadata, marginal side-chain detail for docking [16][17] |
| **CASP15 ligand targets** | **Cite methodology** | BiSyRMSD and lDDT-PLI are worth citing for symmetry-corrected evaluation [3]; optionally 1–2 targets |
| **PDBbind** | **Decline** | Its value is affinity labels, which this framework does not measure. Academic registration, no redistribution, known train/test contamination |
| **CASF-2016** | **Decline** | Scoring-function benchmark by construction |
| **DUD-E**, **LIT-PCBA** | **Decline *for this framework*** | Screening benchmarks, so they cannot evidence the conservation claim; DUD-E additionally carries documented decoy bias. This verdict is scoped to reconstruction validation and does **not** rule either out for the separately-scoped ranking claim (§2) — LIT-PCBA in particular is a candidate secondary dataset there, and DEKOIS 2.0 is the primary one |
| **CrossDocked2020** | **Decline for v1** | 22M poses, deliberately imperfect by design, which makes it a poor chemistry reference. Noted as a future robustness source for stress-testing reconstruction of bad poses |
| **Pocketome** | **Decline** | Conformational-ensemble focus |

Declining PDBbind, CASF, and DUD-E *with stated reasons* is a
strength rather than a gap, and it is the cleanest available signal to
reviewers that **the conservation claim is not evidenced by a docking
benchmark**.

The qualifier matters and is not hedging. As originally written this
sentence read "that this is not a docking benchmark", which asserted
something about the whole project rather than about this framework —
and the project does run an independent screening benchmark for its
separately-scoped ranking claim (§2). Left unqualified, the sentence
would have put the two in direct contradiction, with a reviewer
entitled to read the enrichment work as either an admission that the
decline was wrong or a quiet reversal of it. It is neither. The
datasets above are declined as evidence for **this** claim, and the
ranking claim's benchmark is chosen on its own merits.

---

# Part VIII — Implementation roadmap

Ordered by expected defect yield per unit effort, not by document
order.

**Phase 0 — framework instrumentation, no new systems.**
Write `failure_taxonomy.yaml` and `system.schema.json` first, since
everything downstream keys on them. Build the Transformation Ledger
(§6) as a real architectural object. Build the reconstruction
validator (§8) as a library callable from tests, CI, and the CLI.
Adopt PoseBusters and spyrmsd as dependencies rather than
reimplementing them [2][24].

**Phase 1 — harvest the existing corpus.** Highest yield, no
acquisition. Backfill `system.yaml` for VAL-001–007 with challenge
tags and defect history. Run the cross-backend topology diff across
all seven existing systems. Execute provenance multiplication of
VAL-002 through all nine entry points. Re-run the five OpenMM
comparisons on post-DD-124/DD-125 code, since the overnight batch ran
on stale code.

**Phase 2 — close the pathway gaps.** Cheap, no MD. W7–W12: the six
untested engine parsers to TP-9, sourcing real output files and
seeking donated fixtures for Glide and GOLD. W18 (batch/screen) and
W20 (resume) at pathway level. All eleven negative controls.

**Phase 3 — acquire new systems.** VAL-010 and VAL-011 first: highest
challenge density, pure metadata stress, no new chemistry to reason
about. VAL-012 next, since finding the right natural product needs
real search effort — start looking early. Then VAL-013 through
VAL-016.

**Phase 4 — tiering and CI.** Split the suite into T0/T1/T2/T3 under
the no-external-binary constraint on T0 and T1. Wire T0 and T1 into
hosted CI; T2 nightly, self-hosted. Freeze `corpus-1.0.0` and archive
it with a DOI.

**Phase 5 — publication evidence.** T3 flagship MD with replicas [10]
and `physical_validation` [8]. Generate the coverage matrices as paper
figures directly from `corpus.yaml`, never by hand. Fold results into
`EVIDENCE_LEDGER.md`, `MD_VALIDATION_EVIDENCE.md`, and
`PUBLICATION_READINESS.md` (moved out of this repository 2026-10-01; recover
with `git show 0e6c22c:docs/PUBLICATION_READINESS.md`).

Phases 1 and 2 will almost certainly produce more defects than Phase 3
at a fraction of the cost. The pull toward acquisition-first should be
resisted.

**If only one thing is done:** Phase 1's provenance multiplication of
3HTB+JZ4. One system, no acquisition, no MD, an exact oracle, and it
targets the precise defect class that has produced every recent bug.

---

# Part IX — Risks and future work

## 20. Remaining risks

**Gold-standard drift.** The classic failure of this architecture: a
bug appears, the expected output is regenerated to match it, and the
bug is enshrined. Mitigated by §19's major-version rule, which must be
enforced socially as well as procedurally.

**Regime II reference quality.** Crystal ligand chemistry is
unreliable in a non-trivial fraction of the PDB [4][5][21]. When
Dock2MD and a deposited structure disagree, the deposition may be
wrong. Mitigated by preferring the CCD over deposited coordinates as
the chemistry reference, filtering corpus candidates on ligand quality
score [4], and pre-committing to *report* disagreements rather than
resolve them favourably.

**Confounding in flagship systems.** Systems carrying six to eight
challenges are efficient but make attribution harder when one fails.
T0's synthetic cases isolate each challenge singly, which is their
entire purpose; they must not be dropped as redundant.

**CHARMM-GUI non-reproducibility.** A web export cannot be
deterministically regenerated, so VAL-007 is a frozen artifact. If
CHARMM-GUI changes its output conventions, the fixture silently
becomes historical. `VALIDATION_STRATEGY.md` §7 already acknowledges
this; a periodic re-export check should be added.

**Engine version drift.** GNINA in particular is known to change
output between versions. Pinning makes CI stable and
reality-divergent at the same time. Mitigated by pinning for T1 while
running one unpinned "latest" job whose failures are advisory.

**Licensing walls.** Glide and GOLD may remain untestable end to end.
Architecture-only validation is defensible if the substitute evidence
is stated — parser unit tests against real donated output files, plus
an explicit statement that execution was not licensable. Silence is
not defensible.

**Maintenance cost.** Fourteen systems across twenty-three pathways and
four tiers is real ongoing work for a small team. T0 and T1 must stay
fast and dependency-free, or the suite gets skipped and rots.

**Scope leakage toward benchmarking.** Reviewers will ask for PDBbind
and CASF numbers. The §5 exclusion list and the Part VII declines are
the defence, and they are stronger stated proactively than
defensively.

**Metrics that all read 100%.** If every primary metric targets 100%,
a table of 100%s looks either trivial or suspicious. The answer is
that the evidence is the defect history and the refusal matrix, not
the table.

## 21. Future expansion

Cross-tool differential testing against CHARMM-GUI's own pipeline and
against OpenMMDL [18] — does independent software reconstruct the same
chemistry? Property-based and fuzz generation of synthetic PDB inputs
to discover new T0 cases automatically. Mutation testing of the
validators themselves: injecting known defects and confirming the
checks catch them is the strongest available evidence that the
framework works at all. Native mmCIF support ahead of the wwPDB
transition [27]. Automated corpus-health reporting generated from
`corpus.yaml`. A community-contributed system format so users can
submit the structures that broke for them. And extension to AMBER and
CHARMM backends when those become real rather than aspirational.

---

# Appendix A — Full reconstruction challenge taxonomy

Thirty-one challenges. `Ess.` marks Essential for the minimal corpus.

## Group A — chemical-graph integrity

| # | Challenge | Why it matters | Modules | Ess. |
|---|---|---|---|---|
| A1 | Missing CONECT records | PDB ligands routinely lack them; bonds must be inferred or templated. DD-102 caught a real bonds-without-H defect here | `generic_parser`, `ligand_chemistry_restoration` | ✔ |
| A2 | Missing hydrogens | Every crystal ligand. Protonation choice is the largest single source of downstream error [1] | `ligand_preparer`, `chemistry` | ✔ |
| A3 | Ambiguous bond orders (carboxylate, nitro, guanidinium, amide) | Template assignment must not resonance-scramble; the classic PDB representation failure [6] | DD-104 `AssignBondOrdersFromTemplate` path | ✔ |
| A4 | Aromaticity edge cases (tautomeric heterocycles, non-Kekulizable input) | Sanitization failure is a hard stop; a silent Kekulization change is worse | `rdkit_utils` | ✔ |
| A5 | Stereocentres, ≥2 including one that inverts under mishandling | Chirality errors are a documented, classifiable PDB defect class [6]; a primary PoseBusters check [2] | atom mapping, coordinate transfer | ✔ |
| A6 | Symmetric ligands / topological automorphisms | Atom mapping is ill-posed without symmetry correction — the problem spyrmsd [24] and DockRMSD [25] exist to solve. Directly relevant to DD-103B | `AtomMapper`, RMSD metric | ✔ |
| A7 | Formal charge / zwitterion | Lost charge silently changes the neutralizing-ion count | `chemistry`, `solvation`, `parameterization_backend` | ✔ |
| A8 | Multi-fragment ligand, salt, counterion in one record | Largest-fragment heuristics silently discard | `ComplexLigandParser` (still largest-wins per DD-105) | ✔ |
| A9 | Rare or heavy elements (B, Se, Si, As, halogens beyond Cl) | Element inference from atom name fails; force-field coverage gaps | element inference, `cgenff_backend` | — |
| A10 | Macrocycle | Ring-closure geometry, conformer handling, known force-field weak spot | ring perception, parameterization | — |
| A11 | Unusual bond orders (metal coordination, dative, higher-order) | Not expressible in PDB; must be policy, not guess | metal path (DD-111) | — |

## Group B — coordinate and geometry integrity

| # | Challenge | Why it matters | Modules | Ess. |
|---|---|---|---|---|
| B1 | Coordinate precision boundary (large \|x\|, `%8.3f` field width) | Silent truncation, overflow, column-overrun corruption | `writer`, `parser` | ✔ |
| B2 | Non-origin-centred complex | DD-125's exact failure mode | `openmm_backend`, `charmm_gui_project` | ✔ |
| B3 | Alternate locations (altloc A/B) | Ambiguous selection; altloc handling fixed in DD-113–121 | receptor extraction | ✔ |
| B4 | Missing side-chain or backbone atoms | Must be repaired or refused, never silently simulated | `preparation_engine` | ✔ |
| B5 | Steric clash at the reconstruction interface | PoseBusters intermolecular-distance check [2] | complex assembly | ✔ |
| B6 | Insertion codes (antibody-style numbering) | Residue-identity collisions | parser, chain handling | — |

## Group C — provenance and metadata integrity

| # | Challenge | Why it matters | Modules | Ess. |
|---|---|---|---|---|
| C1 | CHARMM-GUI export as input | Three real defects already (DD-117, DD-123, DD-125); CHARMM-GUI is the field's default on-ramp to simulation [19] | `charmm_gui_project`, both backends | ✔ |
| C2 | Chain-ID conflict, >26 chains, blank chain ID | Legacy PDB cannot express it; wwPDB is migrating away from the format [27] | parser, `topology_merge` | ✔ |
| C3 | Duplicate residue name across chains | Ligand-detection ambiguity — the DD-105/107/109/110 cluster | `identify_receptor_bound_ligand` | ✔ |
| C4 | Ligand resname on the BioLiP exclusion list | DD-109's real regression, found via VAL-004 | ligand detection plus override | ✔ |
| C5 | Multiple copies of the same ligand | Which copy? Silent first-wins is a defect | ligand detection | ✔ |
| C6 | Multiple different HETATM groups (ligand + buffer + cryoprotectant) | Parasitic buffer ligands are a documented PDB contamination class [22] | ligand detection, BioLiP filter | ✔ |
| C7 | Structural waters (conserved, bridging) | Keep or strip is a policy question; the crime is not stating which | `solvation`, receptor extraction | ✔ |
| C8 | Engineered mutations, non-standard residues (MSE, PTR, SEP) | rtp lookup failure; MSE→MET silently substitutes sulfur for selenium | `preparation_engine`, `gromacs_backend` | ✔ |
| C9 | Terminal-residue naming collisions | DD-123 was exactly this (`ethers.n.tdb` MET1) | `gromacs_backend` | ✔ |
| C10 | 5-character CCD codes, extended PDB IDs, mmCIF-only entries | Imminent [27]; PDB-only parsers will begin failing on new depositions | parser | — (Essential by v2) |

## Group D — structural and biological complexity

| # | Challenge | Why it matters | Ess. |
|---|---|---|---|
| D1 | Homodimer with interfacial binding site | Cannot be reduced to one chain — VAL-006 | ✔ |
| D2 | Heteromultimer, ≥3 distinct chains | Chain bookkeeping under real complexity | — |
| D3 | Metalloprotein with catalytic metal | DD-111; non-standard bonding, ion parameterization | ✔ |
| D4 | Bound cofactor requiring its own parameters | Separates "ligand" from "receptor-integral non-standard residue" | — |
| D5 | Glycosylation | Carbohydrate linkage records; validated separately by wwPDB [20] | — |
| D6 | Covalent inhibitor | Breaks the receptor/ligand split assumption entirely | — (negative control) |
| D7 | Membrane protein | Lipid bilayer | — (limitation) |
| D8 | AlphaFold receptor | No ligand, no waters, no crystallographic metadata; side-chain detail marginal for docking [16][17] | — |
| D9 | Low resolution (>2.8 Å) | Poor ligand density; Regime II reference unreliable [4][21] | — |
| D10 | Ultra-high resolution (<1.2 Å) with riding hydrogens | Ligand H already present — tests the "do not re-add" path | — |
| D11 | Apo receptor | No-ligand pathway (VAL-001) | ✔ |
| D12 | Nucleic acid in the complex | Almost certainly a limitation | — (limitation) |

---

# Appendix B — Docking-engine robustness

## B.1 Engine-agnostic invariants

One parameterized harness, run against all eight engines — roughly
eighty test cases from a single implementation.

1. Parsed pose count equals pose count in the file.
2. Parsed scores equal file scores, to file precision, in file order.
3. Heavy-atom coordinates parsed equal file coordinates to 0.001 Å.
4. Ligand chemical graph after reconstruction equals the reference
   graph: bond orders, formal charges, stereo.
5. Atom count conserved; no atom created or destroyed unattributed.
6. Element assignment matches the reference for every atom.
7. In multi-pose files, poses are independent — pose *i* is not
   contaminated by pose *i*−1.
8. Empty or zero-pose output produces an explicit failure, never an
   empty success.
9. A truncated file produces an explicit parse error, never a partial
   silent success.
10. Reconstruction is deterministic — two runs byte-identical.

## B.2 Engine-specific concerns

| Engine | Highest-risk specifics | Testable now |
|---|---|---|
| Vina | PDBQT merged non-polar hydrogens, so H count legitimately differs from input; Gasteiger charges in occupancy/B columns; `MODEL`/`ENDMDL` multi-pose; `REMARK VINA RESULT` format | yes |
| smina | Vina-compatible plus custom scoring; `minimize` mode changes coordinates; both SDF and PDBQT output shapes | yes |
| GNINA | CNN scores as extra fields; known version-to-version output drift; SDF property tags | yes |
| AutoDock4 | `.dlg` is unlike everything else — clustered results, RMSD tables, docked-model blocks; AD4 atom types (A, NA, OA, SA, HD) need explicit element mapping | yes |
| rDock | SD output with `<SCORE>` property tags; requires a cavity `.as` file; different coordinate precision convention | yes |
| PyRx | Wraps Vina but rewrites naming and output layout — the DD-091–094 ecosystem-input class | yes |
| GOLD | Multi-file-per-compound (known defect class); `.mol2` with GOLD-specific `@<TRIPOS>` extensions; `bestranking.lst`; affinity-sign semantics still on the backlog | parser only |
| Glide | `.maegz` requires Schrödinger libraries to read; pose-viewer files interleave receptor and ligand | parser only, needs a donated fixture |

Per-engine axes to validate: receptor preparation round-trip; an
explicit atom-type-to-element map with no `Unknown`; recorded
protonation deltas, with hydrogens restored from the reference rather
than re-inferred; coordinate precision matched to *the engine's*
precision, not the writer's; and pose-ordering convention, so that
"pose 1" means the same thing everywhere.

---

# Appendix C — Silent-failure policy

The governing principle: **fail loudly when the software would have to
guess about chemistry; warn when it makes a documented, reversible
choice; continue silently only when the operation is chemically null.**
Chemistry guesses are irrecoverable downstream and produce
plausible-looking wrong science, which is worse than a crash. Every
WARN entry below must also write a `policy_decisions` record into the
Transformation Ledger; a decision made and not recorded is itself a
`BEHAVIOR.SILENT_GUESS` finding.

| Situation | Policy | Justification |
|---|---|---|
| Bond order undeterminable (no CONECT, no template) | **FAIL** | A guessed bond order propagates into the force field and silently changes the molecule; nothing downstream can detect it |
| Multiple valid atom mappings disagreeing on coordinates | **FAIL** | DD-103's open question; ambiguity means the pose is undefined |
| Multiple candidate ligands, no override | **FAIL, listing candidates** | Guessing "largest" produced real regressions (DD-105/109) |
| Ligand resname on the BioLiP exclusion list but clearly the ligand | **FAIL, suggesting `--ligand-resname`** | VAL-004 / DD-109 |
| Altloc present, no selection policy | **WARN**, take A, record it | Universal convention; documented and reversible |
| Missing side-chain atoms | **WARN**, repair via PDBFixer, record every added atom | Repair is standard practice [1]; the ledger makes it auditable |
| Missing backbone or whole residues | **FAIL** (a refusal, DD-311; the design-time `--allow-gaps` option was never shipped: the remedy is a modelled loop or a `TER` record, DD-316) | A chain break changes the simulated molecule; best-practice guidance treats this as a decision point [9] |
| Ambiguous protonation (His tautomer, ligand pKa near 7) | **WARN**, apply documented default, record | Unresolvable without extra computation, but must never be invisible — the largest single preparation-sensitivity factor [1] |
| Non-standard residue with no force-field entry | **FAIL** unless an explicit mapping is supplied | Silent MSE→MET substitutes sulfur for selenium |
| Structural waters present | **WARN**, apply declared policy, record the count | Both keep and strip are defensible; not stating which is not |
| Covalent ligand detected | **FAIL** | The receptor/ligand split is violated; proceeding fabricates a non-covalent complex |
| Chain-ID collision on merge | **FAIL** | Silent renaming destroys the user's ability to map results back |
| Duplicate residue numbering | **WARN**, renumber, emit the mapping table | Recoverable if the mapping is published |
| Metal ion present, no parameters | **FAIL** | DD-111's original gap; silently dropping a catalytic Zn changes the biology |
| Formal charge changes during reconstruction | **FAIL** | Never legitimate |
| Atom count changes unattributably | **FAIL** | Ledger arithmetic must balance (§6) |
| Coordinates change during a non-geometric operation | **FAIL** | DD-125's class |
| CGenFF penalty above threshold | **WARN** with the value | The penalty exists to be surfaced [13][14]; refusing on it is not standard practice |
| Output would overwrite an existing result | **FAIL** unless `--force` | Reproducibility hygiene |
| Engine returned zero poses | **FAIL** | Empty success is the worst failure mode |
| Non-determinism across identical runs | **FAIL** in CI, **WARN** for users | Determinism is a stated claim [12] |

This table is the refusal matrix. Publishing it answers, directly, the
reviewer question "how do you know it is not silently wrong?"

---

# Appendix D — Ligand classification by reconstruction difficulty

Classified by what can go wrong in the graph, not by therapeutic area.

| Class | Reconstruction problem stressed | Ess. |
|---|---|---|
| Fragment (<15 heavy atoms) | Under-determined bond perception; too few atoms for unique graph matching | ✔ |
| Drug-like (15–40 heavy atoms) | Baseline | ✔ |
| Large (>40 heavy atoms) | Conformer handling, PDBQT torsion-tree limits, force-field coverage | ✔ |
| Highly flexible (≥10 rotatable bonds) | Pose and conformer transfer; CASP15 found flexibility the dominant accuracy determinant [3] | ✔ |
| Rigid / fused polycyclic | Ring perception, planarity [2] | ✔ |
| Charged, anionic (carboxylate, phosphate, sulfonate) | Formal-charge preservation, resonance stability, ion count | ✔ |
| Zwitterion | Net-zero charge with two non-zero centres — the "charge silently normalized" class | ✔ |
| Tautomer-ambiguous | The chosen tautomer must be recorded, not re-derived downstream [1] | ✔ |
| Symmetric | Automorphism-degenerate mapping [24][25] | ✔ |
| Multiple stereocentres (≥2) | Inversion detection [6] | ✔ |
| Halogen-rich | Element inference from 4-character PDB atom names (`CL` vs `C`+`L`); halogen-bond detection | ✔ |
| Salt / multi-component | Fragment selection policy | ✔ |
| Metal-containing ligand | Dative bonds unrepresentable; sanitization failure | — |
| Peptide ligand | Ligand or chain? Both defensible; policy must be explicit. A documented PDB error hotspot [21] | — |
| Boronic acid | Rare valence, poor force-field coverage, high CGenFF penalty [13] | — |
| Macrocycle | Ring closure plus conformer | — |
| Glycoside | Linkage stereochemistry; separate wwPDB validation track [20] | — |
| Natural product (dense stereo and rings) | Combines A4, A5, A10 in one molecule — high information gain per system | — |
| High formal charge (\|q\| ≥ 3) | Ion-count arithmetic, box neutralization | — |
| Rare elements (B, Se, Si, As) | Element inference plus force-field coverage | — |
| Unusual bond orders | Representation limits | — |

The single highest-value ligand obtainable is a **charged, symmetric,
multi-stereocentre natural product** — it collapses four Essential
classes into one system. Hunting for that molecule is a better use of
effort than adding four systems (§9).

---

# References

Cited where this framework's recommendations rest on published work
rather than on this project's own defect history. Recommendations
derived from Dock2MD's architecture or from engineering judgement are
marked as such in the text where the distinction matters.

1. Sastry, G. M. *et al.* Protein and ligand preparation: parameters,
   protocols, and influence on virtual screening enrichments.
   *J. Comput. Aided Mol. Des.* **27**, 221–234 (2013).
2. Buttenschoen, M., Morris, G. M. & Deane, C. M. PoseBusters:
   AI-based docking methods fail to generate physically valid poses or
   generalise to novel sequences. *Chem. Sci.* **15**, 3130 (2024).
3. Robin, X. *et al.* Assessment of protein–ligand complexes in CASP15.
   *Proteins* **91**, 1811–1821 (2023).
4. Shao, C. *et al.* Simplified quality assessment for small-molecule
   ligands in the Protein Data Bank. *Structure* **30**, 252–262 (2022).
5. Smart, O. S. *et al.* Validation of ligands in macromolecular
   structures determined by X-ray crystallography.
   *Acta Cryst. D* **74**, 228–236 (2018).
6. Sehnal, D. *et al.* ValidatorDB: database of up-to-date validation
   results for ligands and non-standard residues from the Protein Data
   Bank. *Nucleic Acids Res.* **43**, D369–D375 (2015).
7. Cooper, D. R. *et al.* X-ray crystallography: assessment and
   validation of protein–small molecule complexes for drug discovery.
   *Expert Opin. Drug Discov.* **6**, 771–782 (2011).
8. Merz, P. T. & Shirts, M. R. Testing for physical validity in
   molecular simulations. *PLoS ONE* **13**, e0202764 (2018).
9. Braun, E. *et al.* Best practices for foundations in molecular
   simulations. *LiveCoMS* **1**, 5957 (2019).
10. Knapp, B., Ospina, L. & Deane, C. M. Avoiding false positive
    conclusions in molecular simulation: the importance of replicas.
    *J. Chem. Theory Comput.* **14**, 6127–6138 (2018).
11. Childers, M. C. & Daggett, V. Validating molecular dynamics
    simulations against experimental observables in light of underlying
    conformational ensembles. *J. Phys. Chem. B* **122**, 6673–6689 (2018).
12. Craven, N. C. *et al.* Achieving reproducibility and replicability
    of molecular dynamics and Monte Carlo simulations using MoSDeF.
    *J. Chem. Eng. Data* (2025).
13. Vanommeslaeghe, K., Raman, E. P. & MacKerell, A. D. Automation of
    the CHARMM General Force Field (CGenFF) II: assignment of bonded
    parameters and partial atomic charges.
    *J. Chem. Inf. Model.* **52**, 3155–3168 (2012).
14. Croitoru, A. *et al.* Increasing the accuracy and robustness of the
    CHARMM General Force Field with an expanded training set.
    *J. Chem. Theory Comput.* (2025).
15. Hahn, D. F. *et al.* Current state of open source force fields in
    protein–ligand binding affinity predictions.
    *J. Chem. Inf. Model.* **64**, 5063–5076 (2024).
16. Holcomb, M. *et al.* Evaluation of AlphaFold2 structures as docking
    targets. *Protein Sci.* **32**, e4530 (2023).
17. Scardino, V., Di Filippo, J. I. & Cavasotto, C. N. How good are
    AlphaFold models for docking-based virtual screening?
    *iScience* **26**, 105920 (2023).
18. Talagayev, V. *et al.* OpenMMDL — simplifying the complex:
    building, simulating, and analyzing protein–ligand systems in
    OpenMM. *J. Chem. Inf. Model.* (2025).
19. Suh, D. *et al.* CHARMM-GUI Ligand Docker for molecular docking with
    various docking programs. *J. Chem. Inf. Model.* (2026).
20. Feng, Z. *et al.* Enhanced validation of small-molecule ligands and
    carbohydrates in the Protein Data Bank.
    *Structure* **29**, 393–400 (2021).
21. Weichenberger, C. X., Pozharski, E. & Rupp, B. Twilight reloaded:
    the peptide experience. *Acta Cryst. D* **73**, 211–222 (2017).
22. Macnar, J. M. *et al.* Analysis of protein structures containing
    HEPES and MES molecules. *Protein Sci.* **31**, e4415 (2022).
23. Brown, A. M. *et al.* Robustness in biomolecular simulations:
    addressing challenges in data generation, analysis, and curation.
    *Cell Rep. Phys. Sci.* (2025).
24. Meli, R. & Biggin, P. C. spyrmsd: symmetry-corrected RMSD
    calculations in Python. *J. Cheminform.* **12**, 49 (2020).
25. Bell, E. W. & Zhang, Y. DockRMSD: an open-source tool for atom
    mapping and RMSD calculation of symmetric molecules through graph
    isomorphism. *J. Cheminform.* **11**, 40 (2019).
26. Kanewala, U. & Bieman, J. M. Testing scientific software: a
    systematic literature review. *Inf. Softw. Technol.* **56**,
    1219–1232 (2014); and Kanewala, U. *et al.* Predicting metamorphic
    relations for testing scientific software.
    *Softw. Test. Verif. Reliab.* **26**, 245–269 (2016).
27. wwPDB. PDB entries with extended CCD or PDB IDs will be distributed
    in PDBx/mmCIF format only. RCSB PDB news (2023).
    https://www.rcsb.org/news/feature/63ff72ccc031758bf1c30ff7
