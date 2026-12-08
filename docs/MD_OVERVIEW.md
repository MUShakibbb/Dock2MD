# Dock2MD's Molecular Dynamics Module: A Complete Overview

> **Status note (2026-11-03).** This overview was written when the MD module first shipped (DD-063 to DD-070) and is kept as the design story. Parts of it are history. It describes two force-field ecosystems and five analyses, and lists as "not built yet" OpenFF, principal component analysis, clustering, secondary-structure tracking and cluster job scheduling; all of these now exist (OpenFF since DD-081; PCA, covariance, DCCM, DSSP and optional clustering among the default analyses; Slurm and SSH execution profiles, DD-143), and independent replicas and batches are supported. OpenMM runs as a second validated engine (GAFF2, CHARMM36, OpenFF, apo, CUDA resume; DD-510, EV-BENCH-320). MM/PBSA still refuses, and replica-exchange and free-energy methods remain out of scope. [`FEATURES.md`](FEATURES.md) section 4 is the current inventory; where it disagrees with this file, it governs.

If you only have time to read one document about how Dock2MD runs
molecular dynamics, read this one. It's a condensed, self-contained
walkthrough of the whole module — how it's built, why it's trustworthy,
what actually broke during development and how we fixed it, and what's
here today versus what's still on the roadmap. Six shorter documents
go deeper on each of these topics individually (`docs/MD_ARCHITECTURE.md`,
`docs/MD_CHARMM36_CGENFF_WORKFLOW.md`, `docs/MD_AMBER_GAFF2_WORKFLOW.md`,
`docs/MD_PROBLEMS_SOLVED.md`, `docs/MD_VALIDATION_EVIDENCE.md`,
`docs/MD_SCIENTIFIC_CONTRIBUTION.md` [moved out of this repository 2026-10-01],
`docs/MD_FEATURE_INVENTORY.md`),
and a pointer table at the end tells you which one to open for more
detail. Every fact here still traces back to a specific decision in
`docs/DESIGN_DECISIONS.md` (DD-063 through DD-070) or an exact place in
the source code — condensing the story doesn't mean loosening it. For
how to actually invoke a run, see `docs/USAGE.md` instead; this
document is about how the module works and why it was built this way,
not command syntax.

---

## What this module actually does

Hand Dock2MD a docked ligand pose and a receptor — or just a bare
receptor, for a protein-only study — and one command carries it all
the way to a finished, analyzed GROMACS simulation: parameter
assignment, system preparation, staged equilibration and production,
and trajectory analysis, with nothing left for you to stitch together
by hand in between. It supports two force-field ecosystems (GAFF2 via
AMBER/ACPYPE, and CGenFF via CHARMM36) and two kinds of system
(protein+ligand complexes, and protein-only "apo" systems), and any
combination of the two works — apo mode isn't tied to one force field
or the other.

The whole thing rests on one idea that shows up, in slightly different
words, at every layer of the code: **Dock2MD is only responsible for
what it writes, never for what it merely reads.** It doesn't second-guess
GROMACS's physics, doesn't re-derive a force field ACPYPE or CGenFF
already assigned, and doesn't repeat a validation some other
authoritative tool already performed correctly. What it does own — and
owns completely — is everything about how those pieces get assembled,
checked, and handed off to each other. That one boundary is why the
architecture is shaped the way it is: every component below exists
because it authors something specific, and stops exactly where its
authority should end.

The scope is deliberately bounded, too: protein plus small-molecule
ligand (or protein alone), explicit solvent, standard ions,
single-trajectory classical MD. Membranes, covalent ligands, nucleic
acids, QM/MM, coarse-graining, and ensemble methods like replica
exchange or free-energy perturbation are all explicitly out of scope.
Two of these are checked and refused with an error: membrane pressure
coupling (`semiisotropic`, `surface-tension`, `anisotropic`) and covalently
linked ligands. For the others the module simply has no support, so do not
expect a result; the project has not verified that every such request is refused.
One more is checked on the GROMACS engine (DD-471): a receptor residue the force
field has no building block for, such as DNA, an iron-sulfur cluster, a lipid, a
sugar or a modified residue, is refused by name before `gmx pdb2gmx` runs.

---

## How it works: five stages, one clean handoff at a time

Picture the pipeline as five stations on an assembly line, each one
allowed to build exactly one thing and pass it to the next:

A **parameterization backend** takes your ligand's real chemistry —
bond orders, stereochemistry, charges, none of it re-guessed from raw
coordinates — and assigns real force-field parameters to it, using
either GAFF2 (via ACPYPE) or CGenFF (via CHARMM36). Then the
**preparation engine** takes that parameterized ligand and merges it
with the receptor, builds a solvent box around the whole thing, adds
counter-ions to neutralize it, and runs a real GROMACS check to
confirm the system is actually usable before anything gets simulated.
Next, the **execution policy** looks over the proposed simulation
settings — temperature, timestep, thermostat, pressure coupling — and
decides whether they're scientifically sound. This step never touches
GROMACS itself; it's pure judgment, which is also why it can be tested
thoroughly without ever needing a real simulation to run. Only after
that gate is passed does the **simulation engine** actually invoke
GROMACS, stage by stage — energy minimization, then NVT and NPT
equilibration, then production — checking at each step that the
previous one actually succeeded before moving on. Finally, the
**analysis engine** takes the finished trajectory and computes RMSD,
RMSF, radius of gyration, solvent-accessible surface area, and
frame-by-frame protein–ligand interaction persistence, and writes it
all out as both structured data and a readable report.

Each of those five pieces is its own module rather than being folded
into a neighbor, and the reasoning is consistent throughout: "did I
assign the right force-field parameters" and "did I correctly merge
that into a working GROMACS system" are different questions with
different failure modes, so they live in different places. Likewise,
deciding whether a simulation *should* run and actually *running* it
are kept apart on purpose — that separation is what lets the
scientific-validation logic get tested thoroughly (27 tests) without
ever needing a real GROMACS binary, and it means a future change to
how GROMACS gets invoked can never quietly change what was validated.

Two objects sit at the center of all this handoff. The first,
`PreparedSystem`, is built exactly once by the preparation engine and
never modified again by anything downstream — everything after that
point either reads it or builds something new from it. One property on
it, whether the system actually has a ligand, is the single place
every later stage checks for that fact; nothing downstream cares what
mode you originally asked for in your YAML file, only what was
actually built. The second, `ExecutionPlan`, is the execution policy's
one output and the simulation engine's one input — the settings for
every stage, plus a full record of every judgment call made about
them.

That judgment call itself follows a simple four-way rule: a setting
either gets refused outright because it's internally inconsistent (a
4-femtosecond timestep paired with the wrong bond constraints, for
example), preserved exactly as you declared it (your temperature
target), disclosed with a literature citation because it has a known,
well-documented caveat (using a Berendsen thermostat in the production
stage, cited to Basconi & Shirts, *JCTC* 2013), or refused because
it's simply outside what this module claims to support (semi-isotropic
pressure coupling, a membrane-simulation concept). That fourth category
can only ever be used for genuine scope boundaries — it's not allowed
to stand in for a validation rule nobody's gotten around to building
yet.

One more real GROMACS quirk shaped the architecture in a way worth
knowing about: a real energy-minimization run produces no checkpoint
file at all, even when it finishes successfully, while every stage
after it does. We found this by actually running GROMACS and looking
at what came out, not by reading it in a manual — and it's why the
handoff between stages is coordinates-only right after minimization,
but coordinates-plus-checkpoint everywhere else.

Finally, on provenance: every MD run still produces one `RunManifest`,
the same canonical record Dock2MD already uses for docking runs, just
extended with an MD-specific section. A separate per-compound ledger
tracks stage-by-stage progress in real time — written and flushed
before a stage even starts, not just after it finishes — because that
kind of detail belongs at a different level than the run-wide summary
a manifest is meant to hold. That early write is what makes real
checkpoint continuation possible: if a long production run gets killed
by a walltime limit or a reboot, resuming it doesn't restart from zero
— it picks up from GROMACS's own last checkpoint, the same way you'd
expect from a well-behaved long-running job on a shared cluster. Full
detail on all of this, including the complete data-flow trace and
diagrams, is in `docs/MD_ARCHITECTURE.md`.

---

## Why you can trust the chemistry

Two full documents make this case in detail
(`docs/MD_CHARMM36_CGENFF_WORKFLOW.md`, `docs/MD_AMBER_GAFF2_WORKFLOW.md`),
but the short version is that Dock2MD doesn't try to reinvent either
force-field ecosystem — it automates the same real, established tools
researchers already use by hand.

For CHARMM36/CGenFF, Dock2MD deliberately never submits anything to
CGenFF's web service itself, because that one step — the actual
atom-typing and charge-assignment judgment call — genuinely can't be
automated away; it's the one place a human's scientific judgment is
supposed to sit. What Dock2MD automates is everything after that:
given a researcher's own already-obtained parameter files, it runs the
same conversion tool the community already relies on, works around
three real quirks that tool has (more on those below), and hands the
result off cleanly. We proved this actually works end to end with a
real, novel ligand — donepezil — submitted through a real academic
CGenFF license, producing a system that passed a real GROMACS
validation check with exactly the right atom count for its formula.

For AMBER/GAFF2, the proof is even more direct, because of how this
part of the story actually unfolded. The first working version of this
backend *was* the conventional AmberTools sequence, coded by hand,
step by step — and it worked. We later replaced it with a thin wrapper
around ACPYPE, a mature, peer-reviewed tool that runs the identical
underlying sequence, but only after running both versions side by side
on the same real ligand and confirming they produced identical
chemistry — same force-field version, same parameter-confidence
scores, same atom count. The ACPYPE version also turned out to be
meaningfully faster (75 seconds versus two minutes) and caught a real
charge-rounding gap the hand-written version had missed. That
side-by-side comparison is, in itself, direct evidence that Dock2MD's
automated path and the conventional manual path arrive at the same
place.

Both paths converge on the same final checkpoint regardless of which
force field you chose: a real GROMACS validation run against the
fully assembled system. Nothing proceeds to simulation until that
passes.

---

## What was actually tested, not just assumed

Every single subprocess boundary in this module — GROMACS, AmberTools,
ACPYPE, CGenFF's own conversion tool, MDAnalysis, PLIP — is exercised
for real in testing. Nothing is mocked or stubbed out anywhere in the
chain.

Just as importantly, every major piece was run by hand, against real
tools and real data, *before* a single line of the corresponding
production code was written. That habit is exactly what caught the
checkpoint quirk mentioned above, along with a couple of other real
surprises described in the next section — problems that showed up
during hands-on testing, not ones discovered later by users.

The test suite grew the whole way through this work without ever
losing ground: it started at 1,392 tests when the first real MD code
landed, and stood at 1,524 passing (two skipped, zero failing) by the
time protein-only mode shipped — including catching and fixing one
real regression along the way, a pre-existing test fixture that hadn't
been updated for a new field.

A few concrete numbers give a sense of what "real" means here: solvating
the identical receptor and ligand through both force-field paths
produced systems within three atoms of each other out of over 104,000
— ordinary solvent-packing variance, not a discrepancy — and both
came out exactly charge-neutral. The bundled example system runs
end-to-end in roughly 17 to 24 minutes on one 8-thread CPU machine with no
GPU (two recorded runs; it varies with the machine and its load), and the protein-only example completes its full simulation and
analysis in about 16 minutes.

Two of the implementation decisions along the way — including the
ACPYPE replacement described above — were settled using the same
method: run both real candidates on the same real ligand, on the same
machine, score them against criteria fixed before the comparison
started, and report the losing approach's numbers too, not just the
winner's. And a few design assumptions genuinely didn't survive
contact with reality: the entire first GAFF2 implementation was
replaced once real evidence showed a mature tool did the job better,
a planned provenance design was revised mid-project after a simpler
alternative turned out to fit the codebase better, and a charge-parsing
rule that passed every test against one receptor silently broke the
moment a genuinely different receptor was tried — a good reminder that
passing every existing test isn't the same thing as being correct in
general.

Full toolchain versions, complete comparison tables, and every measured
number live in `docs/MD_VALIDATION_EVIDENCE.md`.

---

## Real problems we ran into, and how we fixed them

Building this module surfaced a genuine handful of surprises — some
from GROMACS itself, some from third-party tools, a couple from our
own early code. All 25 are written up in full in
`docs/MD_PROBLEMS_SOLVED.md`; the ones below are the most
architecturally significant.

**Energy minimization doesn't write a checkpoint file, ever — even
when it finishes cleanly.** A follow-up NVT run does. That's genuine
GROMACS behavior, not a bug on our end, and it's the reason the
handoff between the first two simulation stages looks different from
every handoff after it.

**A newer version of MDAnalysis couldn't read our GROMACS run files at
all.** It raised a flat "your file version isn't supported yet" error,
even though GROMACS's own tools opened the identical file without any
trouble. The fix was simple once we understood it: never hand that
particular file type to MDAnalysis. Every trajectory this module loads
uses the coordinate and trajectory files instead; the run file stays
reserved for GROMACS's own tools.

**Our GROMACS build's selection language couldn't combine the word
"protein" with any logical operator.** Asking it for "protein and
alpha-carbons" or "protein or the ligand" both failed outright, in
either order — we checked carefully to rule out a simple syntax
mistake, and it wasn't one. We worked around it by building combined
groups a different way, through GROMACS's own index-merging tool
instead of a selection expression.

**For a while, no trajectory frames were ever actually being written.**
Before any analysis code existed, we looked directly at the files a
real simulation had produced and found only the minimization step's
output — nothing from any later stage. It turned out the simulation
settings simply never told GROMACS how often to save a frame. One
fix, threaded through from the user-facing protocol setting down into
the actual GROMACS configuration, and we confirmed it produced a real,
correctly-sized trajectory file afterward.

**The CGenFF conversion tool has three separate ways it can mangle a
ligand's identifier.** A long compound name gets silently cut short in
one output file but not another, leaving two files that no longer
agree with each other; the tool's output filenames come from a
different source than you'd expect and can end up containing
characters that are legal on disk but unsafe to work with; and simply
renaming the files afterward isn't enough, because the generated
topology file still references the old names internally and fails
until that internal reference gets rewritten too. All three were only
findable by actually running the tool and watching what it produced —
nothing in its documentation would have predicted them.

**Injecting the ligand's actual docked position turned out to matter a
lot more than expected.** Neither force-field backend reliably carries
the real docked coordinates forward on its own — one of them can, if
handled correctly, and the other ignores them entirely, sourcing its
coordinates from wherever the parameter file happened to come from
instead. Getting this step wrong doesn't just misplace the ligand; it
produces a system that's noticeably larger than it needs to be,
because the simulation box has to stretch to cover the gap between the
receptor and a wrongly-placed ligand. We measured it: about 15% more
atoms than necessary, purely from this one mistake.

**Testing against a second, differently-shaped receptor exposed a real
gap.** Every earlier test had used one particular receptor with
multiple protein chains, and GROMACS happens to print its net-charge
summary a little differently when there's only one chain. Our
charge-reading logic only recognized the multi-chain phrasing, so a
perfectly good single-chain receptor was rejected with a confusing
"couldn't find the charge" error. A small fix, but a useful reminder
that one receptor passing every test doesn't guarantee the next one
will.

---

## What's here today, and what isn't yet

Working today: both force-field ecosystems, full receptor-and-ligand
(or receptor-only) preparation with a real validation gate before
anything simulates, the complete four-way scientific-consistency check
described above, real staged GROMACS execution with correct
checkpoint handling, a crash-safe per-stage ledger with resume that
refuses to continue if your receptor, force field, or protocol
changed underneath it, trajectory analysis across all five metrics
with sensible defaults for protein-only systems, a single structured
provenance record per run, one CLI command that does the whole thing,
and real runnable examples for both a full complex and a protein-only
system.

Deliberately not built yet, and each one a conscious decision rather
than an oversight: a third force-field ecosystem (OpenFF), receptor
cleaning (kept out of this module on purpose — it's a different
responsibility), anything involving membranes, covalent ligands,
nucleic acids, multiple ligands at once, or ensemble/replica sampling
methods, GPU acceleration, cluster job scheduling, secondary-structure
tracking, principal component analysis, clustering, and MM/PBSA
free-energy estimation. Every one of those raises a clear error if you
ask for it — none of them silently do something approximate instead.

The full category-by-category table is in `docs/MD_FEATURE_INVENTORY.md`.

---

## The bigger picture

Stated plainly: the conventional path from a docked pose to a running
simulation normally involves a separate parameter-assignment step,
manual topology merging, manual coordinate handling, manual editing of
generated files, box and solvent setup, per-stage configuration
authoring, and manual trajectory post-processing — usually across
several different tools with no single source of truth tying it all
together. This module does that whole sequence as one command, with
every stage's output checked against the equivalent conventional
practice, and produces full, structured provenance for every run
automatically rather than as something you have to remember to turn
on. None of this is presented as unique — other tools with similar
goals exist and are actively maintained — it's simply an accurate
description of what this implementation actually does, backed by the
evidence above.

The honest limitations: this module handles single-trajectory
classical MD only, and that's not a temporary gap — replica-exchange
and free-energy methods were tested against the underlying architecture
and found to genuinely conflict with its core design, not just
unimplemented. Several common analyses (PCA, clustering, MM/PBSA,
secondary-structure tracking) are deliberately deferred rather than
approximated. The CGenFF/CHARMM36 path has a real licensing constraint
on which *example* can ship with the package — not on the capability
itself, which is fully implemented and works identically for both
complex and protein-only systems.

Two things came up while writing this documentation that are worth
flagging rather than quietly deciding on our own. First, the project's
separate evidence ledger — the document meant to hold detailed
empirical findings for future manuscript use — currently has nothing
in it for the entire MD module, simply because it hasn't been
refreshed since before this work landed. Whether and when to backfill
it is an open question. Second, two architectural principles this
project deliberately held back from calling "settled doctrine" earlier
in the design process — never repeating a validation another
authoritative tool already performs, and always deferring to that
tool's own authority rather than working around it — have since been
tested repeatedly during real implementation and have held up every
time, including a case where a whole component needed zero changes
when protein-only mode was added later. Whether that's now enough
evidence to call them settled is a judgment call worth making
deliberately, not something this document decides on its own.

One more pattern is worth naming simply because it's useful, not
because it needs a decision: the idea of keeping computed results as
plain structured data and treating anything human-readable as a
separate rendering step built on top of it shows up three times in
this module, arrived at independently on three separate occasions
months apart. That's a good sign it's a genuinely reusable idea worth
reaching for on purpose next time, rather than reinventing it again.

Full framing, limitations, and future-extension notes were in
`docs/MD_SCIENTIFIC_CONTRIBUTION.md` (moved out of this repository
2026-10-01; recover with `git show 0e6c22c:docs/MD_SCIENTIFIC_CONTRIBUTION.md`).

---

## Where to go deeper

| Document | What it covers |
|---|---|
| `docs/MD_ARCHITECTURE.md` | The full pipeline, every component's job and why it's separated, the complete data-flow trace, diagrams |
| `docs/MD_CHARMM36_CGENFF_WORKFLOW.md` | The full CHARMM36/CGenFF equivalence argument, preserved chemistry, real validation, honest limitations |
| `docs/MD_AMBER_GAFF2_WORKFLOW.md` | The same, for AMBER/GAFF2 — including the full ACPYPE-replacement story |
| `docs/MD_PROBLEMS_SOLVED.md` | All 25 real problems found and fixed, grouped by pipeline stage |
| `docs/MD_VALIDATION_EVIDENCE.md` | What was verified versus assumed, full toolchain versions, every measured number |
| `docs/MD_SCIENTIFIC_CONTRIBUTION.md` | The full contribution and publication framing, limitations, future directions (moved out of this repository 2026-10-01) |
| `docs/MD_FEATURE_INVENTORY.md` | The complete capability table: implemented, partial, and deferred |
| `docs/USAGE.md` | How to actually run it — CLI syntax, YAML schema, resuming a run |

---

This document draws on `docs/DESIGN_DECISIONS.md` DD-063 through
DD-070 in full, condensed from the seven documents listed above. Every
one of them carries its own complete trail back to specific decisions,
source files, and tests — nothing here introduces a claim that isn't
already sourced in one of those.
