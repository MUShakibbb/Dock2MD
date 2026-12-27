# Dock2MD Design Notes

> **Public release history note:** Public git history begins cleanly at release `v0.5.0`. Commit SHAs cited in pre-`v0.5.0` notes are historical identifiers from the private pre-release development archive (available to editors and reviewers upon request).

Investigated design questions that were answered **no**, or that are not
yet ready for a Design Decision number.

`docs/DESIGN_DECISIONS.md` records what Dock2MD *does* and why. This file
records what Dock2MD deliberately *does not* do, so the same question does
not get re-opened from scratch every few months. A note here is not a
lesser decision — it is a decision that has not yet earned the cost of a
DD number, because DD numbers are permanent and a ledger full of entries
saying "no" is harder to read, not easier.

**Promotion rule.** A note becomes a DD when any of these happen: the
question is asked a third time by someone outside the project; a user
requests it as a feature rather than a question; or the answer changes
from "no" to "yes, in this restricted form." Until then it stays here,
and the note is what you point people at.

**Numbering.** `DN-###`, independent of the `DD-###` sequence. A note
that gets promoted keeps its DN number in a back-reference so old
discussions still resolve.

---

## DN-001 — Receptor optimization / energy minimization inside Dock2MD

**Status: REJECTED, 2026-08-03.** Investigated in response to a proposal
for `docking.receptor_optimization: false | true | auto` plus an
equivalent CLI flag.

### The question

Should Dock2MD minimize or otherwise relax the receptor before docking,
and should it detect automatically whether a receptor has already been
optimized?

### What established practice actually does

Every major docking stack was checked at its receptor-preparation step.
None of them perform unconstrained heavy-atom minimization as part of
preparing a receptor for docking.

The AutoDock family — Vina, Smina, GNINA, AutoDock4 — does not minimize at
all. Vina's own tutorial prepares a PDBQT with polar hydrogens and partial
charges and states its goal as docking "into a *rigid* receptor." GOLD
adds all hydrogens and normalizes X–H distances to average neutron
diffraction values (C–H 1.083 Å, N–H 1.009 Å, O–H 0.983 Å), fixing
*hydrogen* geometry and never touching heavy atoms. PDBFixer adds missing
heavy atoms and builds loops with idealized geometry, then runs a brief
minimization restricted to the newly added atoms to clear clashes;
experimental coordinates shift only slightly. CHARMM-GUI does minimize,
but as the first step of a solvated equilibration protocol, not as
receptor preparation.

Schrödinger's Protein Preparation Wizard is the one preparation pipeline
that minimizes, and it is also the one that constrains it hardest: the
minimization is *restrained*, via harmonic penalties, converging by
default at **0.30 Å heavy-atom RMSD**. That number is the point. It is
designed to relieve strain and clashes without leaving the crystal
geometry — the opposite of what a `receptor_optimization: true` switch
would suggest to a user. Sastry et al. (2013), the study that quantified
this, attributes the enrichment gain to preparation as a whole, and the
steps it enumerates are "add hydrogen atoms, optimize hydrogen bonds,
remove atomic clashes" — protonation and hydrogen-bond network, not
conformational relaxation.

Tools that *do* ship general minimizers keep them structurally separate
from docking preparation, which is the same boundary this note draws.
ChimeraX has a real minimizer (`minimize`, OpenMM `LocalEnergyMinimizer`
with a `LangevinIntegrator`), but its `dockprep` command — the one named
for preparing a structure to dock — does not minimize; the dependency
runs the other way, with `minimize` calling `dockprep` as its own setup.
Chimera's Minimize Structure documentation scopes the tool to "cleaning
up small molecule structures and improving localized interactions within
larger systems," warns it "may not be able to resolve large-scale
distortions," notes it "is in development and has several limitations,"
and states that its Antechamber/GAFF typing handles most small organic
molecules "but not metal complexes, inorganic compounds, or unstable
species" — which alone disqualifies it for the metalloprotein case
Dock2MD validated in VAL-005 under DD-111.

### Why the predicted-structure case does not rescue the feature

The intuitive justification for a minimization switch is that predicted
structures need it. The evidence says predicted structures do need work,
and that minimization is not the work they need.

Scardino et al. (*iScience*, 2023) benchmarked AlphaFold models against
matched experimental structures across 22 targets: enrichment factor at
1% fell to 8.4–8.8 for AF models against roughly 20.5 for the
corresponding PDB structures, native-ligand redocking RMSD was frequently
above 2 Å and sometimes above 10 Å against under 1 Å for the experimental
structures, and high pLDDT gave no protection — the four worst-performing
targets all had pLDDT ≥ 70. Their diagnosis is that "small changes at the
side-chain level of essential ligand-binding residues could have a very
large impact," and their prescription is ligand-steered co-refinement of
the pocket against known ligands, explicitly not force-field
minimization.

Swiss-PdbViewer/DeepView, the tool that popularized "minimize your
protein first," converges on the same answer from the opposite direction.
Its GROMOS96 steepest descent exists to regularize geometry distorted by
joining rigid fragments during homology modeling and to *detect*
conformational errors, and the SWISS-MODEL methodology states plainly
that energy minimization methods "are generally not able to improve the
accuracy of models." The canonical minimizer's canonical justification is
model repair and error detection, targeting a built model — not accuracy
improvement, and not a crystal structure.

### Why `auto` is rejected

Automatic detection of "already optimized" is **scientifically
unreliable**, and Dock2MD's standing policy is that it does not silently
guess (see DD-114's refusal to pick an altLoc, DD-121's refusal to break
an occupancy tie without saying so). Detection here is not literally
impossible in every form — it is unreliable in exactly the way that
policy exists to prevent.

Two questions get conflated. *Where did this file come from* is partly
answerable: OpenMM/PDBFixer output carries a machine-written
`REMARK   1 CREATED WITH OPENMM` line, GROMACS-processed files carry
simulation-box remarks and lose the element columns (already handled by
`ensure_pdb_has_elements`, DD-093), CHARMM-GUI output is effectively
signed by `HSD`/`HSE`/`HSP` residue names plus `TIP3` and `POT`/`CLA`,
and raw RCSB entries retain full header, `SEQRES`, resolution remarks,
altLocs and sub-unity occupancies. But *is this receptor already
optimized* is a different question that those markers do not answer. A
PDBFixer stamp says atoms were added, not whether the caller then ran a
minimizer. A CHARMM-GUI directory may be pre- or post-equilibration. An
RCSB entry may be a re-refined deposition.

The one rigorous physical test is self-defeating. The RMS force gradient
under a force field is near zero at a true minimum of that force field
under those conditions — but a structure minimized under restrained OPLS
shows a large AMBER-vacuum gradient, a structure minimized in explicit
solvent shows a large vacuum gradient, and every crystal structure shows
a large gradient because refinement restraint targets differ from
force-field ideal values. The test therefore recognizes one class
reliably: structures Dock2MD itself minimized under its own force field
and conditions — precisely the case where a provenance stamp is free and
detection is unnecessary. There is also no size-independent absolute
energy threshold for "optimized," and none of the tools surveyed publish
one.

### The genuinely irrecoverable case

There is one place where the stronger word is correct, and it is not
minimization. Preparation tools make **irreversible deletions**, and
erased history cannot be inferred from the surviving file at any
confidence.

ChimeraX `dockprep` defaults to `delSolvent: true`, `delIons: true`,
`delAltLocs: true`, `completeSideChains: Dunbrack`, plus hydrogen
addition and AM1-BCC charges. A receptor that has been through it is a
clean, hydrogenated, entirely plausible PDB that is indistinguishable
from a carefully hand-prepared one — with its ions gone, its alternate
locations silently resolved, and its truncated side chains rebuilt from a
rotamer library and now presented as though experimental.

For Dock2MD specifically that means `delIons: true` would strip the
catalytic Zn²⁺ from a 1CIL-style structure, and VAL-005's validated
His94/96/119 triad depends entirely on an ion the user's preparation tool
removes by default. Dunbrack-rebuilt side chains land in exactly the
binding-site residues Scardino et al. showed dominate enrichment. And
`delAltLocs: true` makes upstream, invisibly, the same choice DD-114 and
DD-121 deliberately refuse to make silently.

This is the broader finding, and it outranks the minimization question:
the real issue is **unknown receptor history**, not whether Dock2MD adds
one more transformation to it.

### Decision

No `receptor_optimization` key, in any form — not `false`, not
`false|true`, not `auto` — and no equivalent CLI flag. `false` is
rejected along with the rest: a key whose only defensible value is its
default is not an API, it is an advertisement for the option nobody
should choose.

The capability already exists in the correct place. `dock2md md run` with
`system.mode: apo` (DD-070, `md_apo.yaml`) runs a real solvated pipeline —
`pdb2gmx` → `editconf` → `solvate` → `genion` → EM → NVT → NPT →
production — which is the defensible way to relax a receptor and is also
the entry point to ensemble docking, which the receptor-flexibility
literature supports over any single relaxed structure. A vacuum
minimization switch inside `docking:` would be a strictly worse
duplicate, and the file-format damage it causes downstream is already
handled by DD-093. The remaining gap was documentation, not code, and is
closed by `docs/USAGE.md` §2.

### Rejected alternatives

Shipping `receptor_optimization: false` alone, as a documented
non-feature — rejected; presence of the key advertises that `true` is a
reasonable thing to turn on.

Restrained minimization at PrepWizard's 0.30 Å criterion — rejected; at
that restraint the operation reduces to clash relief, which PDBFixer
already performs locally on the atoms it adds, and it would still require
Dock2MD to own force-field selection, solvent treatment, and convergence
policy inside the docking path.

Detecting provenance and minimizing only "unoptimized" receptors —
rejected; this is `auto` under another name, and fails for the reasons
above.

### Failure modes recorded for reuse

Optimizing an already-optimized receptor is likely and undetectable, and
compounds drift away from the crystal geometry the scoring functions were
fitted on. Optimizing an emptied pocket is likely, since stripping the
ligand before preparing is the natural order, and it shrinks the cavity —
a documented source of false negatives for medium and large ligands.
Side-chain movement is not a bug but the mechanism, and its direction is
unknown in advance. Reproducibility breaks outright: minimizer output
depends on force-field version, cutoffs, solvent model, platform and
thread count, so `docking.receptor` would stop being a sufficient
description of the run, in direct conflict with DD-130 Rule 1.
Force-field incompatibility bites on non-standard residues, metals and
cofactors, which is the infrastructure `md run` already owns. And the
scope pressure is real — loops, His flips and pH-dependent protonation
are the higher-value preparation steps per Sastry et al., so the first
concession invites the rest.

Of these, the first three and reproducibility have **no mitigation**.

### The invariant this note establishes

> **Inference may improve reproducibility records, but must never alter
> scientific behavior.**

Everything in DN-001 follows from that one line, and it generalizes past
receptors. Dock2MD is allowed to observe, infer, label and record; it is
not allowed to *act* on an inference the user did not make. The moment a
recorded guess reaches a branch, it stops being documentation and becomes
a silent scientific decision — which is the thing the `auto` mode was
rejected for in the first place.

Cite this as **DN-001's invariant** when the same shape recurs elsewhere.

### Direction for a future DD, not part of this rejection

Receptor **provenance recording** is a different feature and a good one:
classify the incoming receptor from the high-confidence markers above,
record the observed evidence and a SHA-256 in `RunManifest`, change no
behavior. It improves reproducibility and fits DD-130's philosophy
directly.

Three constraints if it is built.

**Evidence-first.** The observed markers are the primary field. Any
origin label is a derived convenience, never a substitute for the
evidence it was derived from — a later reader must be able to check what
the label was based on, and disagree with it.

**Name the field for what it is.** Not `detected_source`, which reads as
authoritative. Use **`probable_origin`**, so the epistemic status is
carried by the field name itself rather than by a comment someone has to
go find. The chain is *evidence → inference → confidence*, not truth, and
the schema should say so without annotation:

```yaml
receptor:
  sha256: ...
  observed_markers:
    - HSD/HSE/HSP residue names
    - TIP3 waters
    - SEGID column populated
  probable_origin: CHARMM-GUI
  confidence: high
```

**No code path may ever consume it.** Not `probable_origin`, not
`confidence`, not the markers. Reading any of them in a branch
re-introduces the rejected `auto` detection through the manifest, and
violates DN-001's invariant above. Recording is safe; acting is not.

### Sources

- AutoDock Vina 1.2 basic docking tutorial — https://autodock-vina.readthedocs.io/en/latest/docking_basic.html
- GOLD User Guide (CCDC) — https://www.ccdc.cam.ac.uk/media/gold-1.pdf
- Sastry et al., *J. Comput. Aided Mol. Des.* 27:221–234 (2013) — https://pubmed.ncbi.nlm.nih.gov/23579614/
- Schrödinger Protein Preparation documentation — https://www.schrodinger.com/protein-preparation-wizard
- Scardino et al., *iScience* (2023) — https://pmc.ncbi.nlm.nih.gov/articles/PMC9852548/
- PDBFixer — https://github.com/openmm/pdbfixer
- ChimeraX `dockprep` — https://www.cgl.ucsf.edu/chimerax/docs/user/commands/dockprep.html
- ChimeraX `minimize` — https://www.rbvi.ucsf.edu/chimerax/docs/user/commands/minimize.html
- Chimera Minimize Structure — https://www.cgl.ucsf.edu/chimera/docs/ContributedSoftware/minimize/minimize.html
- SWISS-MODEL / Swiss-PdbViewer methodology — https://academic.oup.com/nar/article/31/13/3381/2904142
- Protein Binding Pocket Optimization for vHTS, *ACS Omega* (2020) — https://pmc.ncbi.nlm.nih.gov/articles/PMC7315428/

---

## DN-002 — Automatic protonation / pH-dependent ionization state assignment

**Status: NOT INVESTIGATED — listed because it is the same class as
DN-001.**

Listed here so the question is visible, not because it has been answered.
Sastry et al. identify protonation and hydrogen-bond network optimization
as the preparation steps that actually move virtual-screening enrichment,
which means this is a *stronger* candidate on the science than DN-001 was
and must not be waved away by citing DN-001's conclusion. The counter-
argument is scope, not merit: it is the same boundary, and PROPKA,
Protonate3D, `pdb2pqr` and the preparation GUIs already own it.

Do not treat this as decided. If it is asked for, investigate it on its
own evidence.

**Update 2026-10-31:** Validation G is the first measured consequence of the
current boundary. Dock2MD reproduces the reference's protonation state and
assigns no pH-dependent ionisation, so it keeps the neutral CCD form of
carboxylic acids, while a conventional `obabel -p 7.4` preparation ionises
them (DD-446, DD-447, `EV-BENCH-277`). That is a disclosed limit, not a
decision to add ionisation; this note stays NOT INVESTIGATED.

---

## DN-003 — Automatic loop / missing side-chain rebuilding

**Status: NOT INVESTIGATED — listed because it is the same class as
DN-001.**

Same standing as DN-002. Note that DN-001 found rebuilt side chains to be
a *risk* Dock2MD cannot detect in incoming receptors, which is an
argument about provenance, not an argument that Dock2MD should do the
rebuilding itself. Prime, Dunbrack-library repair in ChimeraX `dockprep`,
PDBFixer and MODELLER already own this.

---

## DN-004 — Stage-Boundary Runtime Resource Control

**Status: QUEUED, FUTURE FEATURE — design captured 2026-08-11, not yet
authorized for implementation, no DD number claimed.** This differs from
DN-001–003: it is not a rejected question, it is a design worth building
that is deliberately deferred past the currently-running DD-151 campaign.
Per this file's own promotion rule, a user requesting something as a
feature is normally grounds for immediate DD promotion; that step is
explicitly deferred here at the user's own request, to be done at the
start of implementation, not now (see "Implementation timing" below).
Kept here rather than only in the gitignored `WORK_IN_PROGRESS.md` because
this file is tracked and durable, and the feature spans more than one
session's worth of future work.

### The problem

A Dock2MD MD workflow can run for many days (the DD-151 v1-vs-v2 campaign
is the real motivating case: ~10 CPU-days of GROMACS work spread across a
multi-day wall-clock window on a single laptop that the user also needs
for other tasks). GROMACS fixes `mdrun`'s resource allocation
(`-nt`, GPU device) at process launch — there is no live API to change an
already-running process's thread count or GPU assignment. So "let the
user turn threads up when the laptop is free and down when it isn't"
cannot mean true mid-process reassignment; it can only mean applying a
new allocation at the next natural stage boundary.

### Desired user experience

```
dock2md existing-run --nt 10 <workspace>
dock2md existing-run --gpu 0 <workspace>
dock2md existing-run --gpu none <workspace>
dock2md existing-run --nt 10 --gpu 0 <workspace>
```

Exact CLI syntax to be finalized at implementation time; the semantics
below are load-bearing, the flag names are not.

### Core semantics (all confirmed feasible by design, none implemented)

1. **Never interrupt the currently running `mdrun`.** No kill, signal,
   restart, or modification of the executing stage. It finishes with the
   resource allocation it was launched under.
2. **Applied only at stage boundaries** — immediately before
   `SimulationEngine` constructs the *next* stage's `mdrun` command, for
   both the v1 (`run_all_stages`) and v2 (`run_all_stages_v2`) stage
   loops.
3. **Latest request wins, no queue.** `nt=8 → request 10 → request 12 →
   request 8` means the next stage launches at `nt=8`. No history of
   intermediate requests is kept or replayed.
4. **Repeating the current value is a harmless no-op.**
5. **A new request never needs to know about, or interrupt, whatever is
   currently running** — it only ever writes desired state.
6. **Missing/corrupt override state must never crash the run** — falls
   back to the run's original/default resource configuration, with the
   fallback logged.
7. **Provenance-aware**: the run record/manifest should eventually make
   it possible to see which CPU/GPU allocation each stage actually used
   (e.g. `solvent_relax nt=8 gpu=none`, `production_v2 nt=6 gpu=none`) —
   this is *execution metadata*, kept explicitly separate from protocol
   *identity* (DD-153's identity/membership split applies directly here:
   a resource-allocation history must never be mistakable for a
   scientific-parameter history).

### CPU resource control (first target)

`--nt` only, applied per the semantics above. Movement like
`6 → 8 → 10 → 8` across a multi-stage run without restarting anything.
Explicitly not a "highest thread count wins" feature — it exists for
workstation usability, and the DD-151 campaign's own real decision (keep
`nt=8` deliberately below the benchmarked-fastest `nt=10`, to keep the
laptop usable) is the direct motivating precedent for taking the "lower is
sometimes correct" framing seriously rather than defaulting to max.

### GPU resource control (investigate, design, do not build first)

Same stage-boundary constraint applies for the same underlying reason:
GROMACS cannot reassign an already-running `mdrun`'s GPU device either.
Proposed high-level abstraction, deliberately not exposing every
low-level GROMACS GPU/offload flag initially:
- GPU device selection (`--gpu 0`, `--gpu 1`, `--gpu none`, `--gpu auto`)
- CPU thread allocation (already covered above)
- advanced GROMACS GPU/offload settings — remain ordinary config options,
  out of scope for this abstraction unless a later, separate design
  decision expands it

Do not claim `--gpu` alone represents the full GROMACS GPU execution
configuration — it is a device selector, not a complete offload profile.

### Architecture

A small desired-state file inside the run workspace, e.g.
`<workspace>/.resource_override`, written atomically (temp file + rename,
so a stage-boundary reader can never observe a torn value). Read by
`SimulationEngine` only immediately before building a *new* stage's
`mdrun` command — never polled against, or used to manipulate, the
currently running subprocess. No persistent scheduler, no request queue,
no self-restarting simulation. Stateless with respect to request
history — only the latest desired state matters.

### Explicit non-goal — the safety boundary this note exists to draw

**True "change resources immediately, even mid-stage" is out of scope.**
That would require killing and restarting the active `mdrun` and resuming
from a checkpoint, which runs directly into **DD-158**
(`execution.resume` is stage-granular, investigation status,
UNRESOLVED — real evidence exists of a silently-discarded checkpoint in
one observed case). This feature must not be built on top of that
unresolved gap. The honest feature claim is:

> "Change CPU/GPU resource allocation for an active Dock2MD run; the new
> allocation is applied automatically at the next simulation-stage
> boundary without interrupting the current stage."

Not "live GROMACS thread switching." Not "instant GPU switching."

### Scientific-integrity boundary

Execution resources only. Must never silently touch timestep, force
field, topology, restraints, equilibration durations, thermostat/
barostat, production length, analysis definitions, or protocol identity.
Resource allocation is execution metadata, not a scientific parameter —
same category boundary DD-069's own progress-reporting work already
respects (real, measured, execution-layer facts; zero interaction with
`mdp_generator.py`/`execution_policy.py`'s scientific content).

### Validation requirements before this can be considered complete

1. No override present → byte/behavior-identical to current behavior.
2. `--nt` override applies at the next stage.
3. `--gpu` override applies at the next stage.
4. Combined CPU+GPU override applies together.
5. The currently running stage is provably untouched by a request issued
   during it.
6. Repeating an identical request is idempotent.
7. A newer request overwrites an older pending one.
8. Multiple changes before a boundary is reached → only the latest value
   applies.
9. Missing override file → original/default resources used.
10. Corrupt override file → safe fallback, no crash.
11. Atomic write/read round-trip, including a concurrent-write race.
12. v1 stage-loop support.
13. v2 stage-loop support.
14. Explicit interaction test with resume/checkpoint behavior (this is
    where DD-158 must be re-examined, not assumed clear).
15. The actual generated `mdrun` command is asserted against directly —
    not merely a mocked call.
16. GPU path requires real-GPU validation on compatible hardware before
    GPU support is claimed as working — CPU-only testing is not GPU
    validation.
17. Provenance correctly records the actual resource allocation used by
    every stage, not just the run's nominal/original one.

### Positioning (evaluate later, do not claim yet)

Potential framing: "workstation-aware long-running MD execution with
stage-boundary resource control" — the value being that Dock2MD can
safely adapt execution resources across a multi-day, multi-stage workflow
without sacrificing the running stage, protocol integrity, or provenance,
not merely that `-nt` can be changed. **Do not market this as a
differentiator until implementation and real (including real-GPU)
validation are complete.**

### Implementation timing

**Future work. Do not implement while any MD campaign is running,** and
specifically not while DD-151 is active — this note exists precisely so
`simulation_engine.py`, `execution_policy.py`, mdp templates, the DD-151
manifest, and the DD-151 campaign driver stay untouched until the
campaign (and DD-158's resume-semantics question) are settled. When
implementation begins:

1. Claim a DD number using CLAUDE.md §4's collision-check procedure (not
   before — a number claimed now and left unused for weeks is exactly
   the "leaks into source comments" risk that procedure exists to avoid).
2. Re-review `docs/AI_GIT_POLICY.md`/current git discipline.
3. Source-level impact analysis against the then-current
   `simulation_engine.py`/`execution_policy.py`.
4. Implement CPU control first.
5. Validate CPU stage-boundary behavior against the full test list above.
6. Design/implement GPU support as a separate pass.
7. Validate GPU support on real GPU hardware before claiming it works.
8. Document the exact provenance semantics (manifest schema addition).
9. Update user-facing docs/examples.
10. Full regression suite before merging.

Do not silently grow this into a general-purpose job scheduler — the
scope is exactly "resource allocation at a stage boundary," nothing about
run ordering, prioritization, or multi-run coordination.

## DN-005 — CGenFF `force_field.resname` stays required; do not infer it from the `.str`

**Status: REJECTED — investigated and rejected 2026-08-12. Recorded so
the question is not re-opened and re-answered wrongly a second time.**

### The proposal

Make `force_field.resname` optional for the manual CGenFF route
(`str_path` + `mol2_path` + `resname` + `ff_dir`), inferring it from the
`.str` file's own `RESI` record when omitted, and verifying the user's
value against that record when supplied. The argument was symmetry: the
CHARMM-GUI route already derives its ligand resname automatically
(`resolve_charmm_ligand_resname`), the two routes are the same force
field, and Dock2MD has a project-wide "auto-detect, explicit override
always wins" policy (DD-105 → DD-107 → DD-109 → DD-110 → DD-122 →
DD-132) that this entry point appeared to be missing.

### Why it is wrong

The proposal rested on the premise that `resname` restates information
already present in the `.str`. It does not. **`resname` is a
sanitization target, not an identifier that must match anything.**

`cgenff_charmm2gmx.py` derives its output filenames from the `.str`'s
`RESI` token, and that token is arbitrary upstream text. The real,
already-recorded case in this project: donepezil's ParamChem `.str`
carries the RESI token `pubchem:` — colon included — so the tool writes
files literally named `pubchem:.itp`, `pubchem:.prm`, `pubchem:_ini.pdb`.
Separately, `cgenff_charmm2gmx.py`'s `_ini.pdb` writer truncates the
`.mol2`'s `MOLECULE` name to PDB's 4-character `resName` field with no
warning, so `pubchem:3152` becomes `.itp` residue `pubchem:3152` against
`.pdb` residue `pubc` — the cross-file identity break recorded as DD-063B
Invariant 5.

`CGenFFBackend` therefore requires a caller-supplied, already-clean
`resname` (validated 1–4 alphanumeric, `_VALID_RESNAME_RE`), locates the
tool's real output under the raw `RESI`-derived name, and **renames** it
to that clean identifier before returning any path. The `.mol2`'s
`MOLECULE` field is rewritten to `resname` too, with the original
captured verbatim in `backend_run_diagnostics`.

So the raw token and `resname` are **expected to differ, by design**.
Both halves of the proposal break on that:

- **Inference** would yield `pubchem:` on the real donepezil case —
  precisely the filesystem-unsafe identifier the design exists to keep
  out of Dock2MD's own file layout, and it fails the 1–4 alphanumeric
  validation outright.
- **Verification** ("explicit value must match the `.str`, else error")
  would reject donepezil's own real files, which load and run today.

`cgenff_backend.py`'s module docstring already states the intent: it
requires "an explicit, already-clean `resname` … rather than attempting
to auto-sanitize an arbitrary upstream string", because "a
caller-supplied clean identifier is more robust than inventing a
truncation/substitution heuristic here."

### Why the symmetry argument does not carry

The CHARMM-GUI route legitimately auto-detects because its resname comes
from a machine-generated `lig.rtf` produced by a known tool with a known
layout, and it is used as the residue's *actual* name throughout that
path. The manual route's `.str` is arbitrary third-party output whose
identifier may be unusable. Same force field, genuinely different
contract — not an oversight in DD-122's coverage.

### What was actually wrong, and was fixed

The template comment read "must match the `.str`/`.mol2` residue name",
which is what made the field look redundant in the first place. It does
not have to match; it is the clean name Dock2MD uses *instead*. The
comment was corrected rather than the schema.

### Separate defect, deliberately not fixed here

`cgenff_backend._find_resi_token` uses `re.search`, which returns the
first match, while its own error message claims it guards against a
`.str` "that defines more than one molecule". It does not detect that
case at all — a two-molecule `.str` silently uses the first `RESI`.
Recorded here rather than fixed opportunistically during a YAML
configuration redesign; it belongs to whoever next works on
`cgenff_backend.py`, with a test for the multi-`RESI` case.

**Fixed 2026-09-08 (PR #113).** `_find_resi_token` now uses
`re.findall` and refuses any `.str` carrying more than one `RESI`
record with a structured `expected`/`found` error naming every token
found — the silent first-match path no longer exists. The single-RESI
pass-through is pinned byte-identical to the `re.search` behavior
(including the `pubchem:`-style raw token, per the sanitization
contract above), and the missing-RESI refusal is unchanged. Both real
fixture `.str` files (donepezil's `pubchem:`, jz4's `JZ4`) carry
exactly one `RESI` record, so no existing input regresses. Regression
coverage: `tests/unit/test_cgenff_resi_token.py` — the first direct
tests this function has ever had.

## DN-006 — Geometry-perceived ligand chemistry is not available to `md run`

**Status: KNOWN GAP, NOT IMPLEMENTED — recorded 2026-08-12. Not rejected;
it needs a decision nobody has made, and the decision is a scientific one.**

### The gap

`ligand_chemistry_restoration.restore_ligand_chemistry_from_complex_via_geometry(complex_path, ligand_resname)`
perceives bond orders, aromaticity and formal charges directly from the
ligand's own 3D coordinates via Open Babel. **No reference file of any
kind is required.** It was added by DD-113 for `validate-docking`'s
fully-automatic `--complex`-only mode.

`md run` cannot reach it. `_load_docked_mol` calls only the
template-based `restore_ligand_chemistry_from_complex`, so
`ligand.reference` is required for GAFF2 and OpenFF, unconditionally.
(DD-168 made it optional for CGenFF, but that is a *different*
mechanism — the `.mol2` carries **declared** bond orders, so nothing is
perceived from geometry there.)

So "hand Dock2MD a complex and nothing else" works for
`validate-docking` and not for `md run`, and that asymmetry is invisible
from either command's help text.

### Why this is not a simple win

The capability is real and empirically validated — DD-113 confirmed it
against two independent PDB entries (1CIL/`ETS`, 3HTB/`JZ4`), both exact
RDKit canonical-SMILES matches, `ETS` including two stereocentres. But
the author's own bound on it matters more here than there:

> a poor-resolution structure, a near-planar ring where a stereocentre's
> only cue is a small out-of-plane displacement, or an ambiguous
> protonation/tautomer state are all things Open Babel cannot resolve
> from coordinates alone

For `validate-docking` a mis-perception costs a wrong pose check, caught
in seconds. For `md run` it propagates into **parameterization**: wrong
bond orders produce wrong force-field parameters and a silently wrong
multi-hour (or multi-day) trajectory, with nothing downstream positioned
to notice. Same mechanism, materially different consequence.

### What a decision would have to settle

1. Is a template-free `md run` acceptable at all, or does MD's cost
   profile mean an authoritative chemistry template should stay
   mandatory?
2. If accepted, is it opt-in (an explicit key, so the user owns the
   trade) or the automatic fallback when `reference` is absent? Automatic
   is friendlier and strictly more dangerous.
3. Would the run manifest record that chemistry was *perceived* rather
   than *declared*? `ChemistryBasis` already has a `HEAVY_ATOM` value and
   the provenance machinery already carries a chemistry-basis field, so
   the honest-labelling half is largely built.

### Related

- DD-113 — added the geometry path for `validate-docking`.
- DD-168 — proposed making `ligand.reference` optional for CGenFF via the
  `.mol2`'s declared chemistry, then **withdrew it**: nothing validated the
  `.mol2` against the complex being simulated, and the two can encode
  different protonation states (real CID 3152 counterexample in DD-168).
  Deliberately not the same question as geometry perception; do not cite
  either as precedent for the other.
- `docs/MD_YAML_CAPABILITY_MATRIX.md` — records the feature-overview
  document's wording that implies `md run` already has this.

## DN-007 — Shipped templates carry active, runnable, target-specific science

**Status: OPEN FINDING, recorded 2026-08-12. Not fixed here — this is
docking-side template work, deliberately kept out of the MD YAML branch
that surfaced it.**

### The pattern

Several shipped templates ship *example biology in the active
configuration*, not commented out. A user who copies one and edits only
the obvious fields (receptor, ligands) gets a run that either fails
validation on residues their structure does not contain, or — worse —
succeeds and ranks compounds by contacts that mean nothing for their
target. The failure mode is silent and scientific, which is the kind this
project otherwise works hard to avoid.

All four instances below were verified against the current files, not
taken from the review report:

| File | Active example | Consequence of copying unchanged |
|---|---|---|
| `workflow_advanced.yaml` | `ranking.enabled: true` with `important_residues: A:GLU166, A:HIS57` and `binding_site: A:LEU84, A:VAL111, A:MET102` | validation failure on a different receptor, or ranking by irrelevant contacts |
| `workflow_property_ranking.yaml` | `important_residue_coverage` metric active with `A:ASP123`/`A:HIS57` | directly contradicts the file's own stated purpose — reusable cross-target policy |
| `workflow_existing_docking.yaml` | weighted contact-based ranking on illustrative residues | worst case of the three: imported output usually comes from unrelated projects |
| `chembl.yaml` | `target.chembl_id: CHEMBL220` (acetylcholinesterase), 1000 nM threshold | a real retrieval of a real, unrelated dataset |

A related but weaker case: `filtering.yaml` ships
`physicochemical.enabled: true` with `molecular_weight.max: 500` and a
TPSA bound. Those are defensible defaults and the header already points
at the named rule-set recipes in `docs/USAGE.md`, but the *active* values
are not labelled as any particular rule set, so they read as universal
recommendation rather than example.

### Why this is worth a decision rather than a quick edit

The obvious fix — disable ranking by default — is not obviously right.
`workflow_advanced.yaml` is explicitly the "every stable capability"
reference template, and a reference that ships everything switched off
teaches less. The real question is which of these files is a *reference*
(where showing a fully-worked configuration is the point) and which is a
*starting point* (where anything target-specific must be inert). That
distinction is not currently made anywhere, and making it is a design
decision across the whole template set, not a per-file tweak.

Options worth weighing together, not piecemeal:

1. Target-specific keys ship commented, with a "replace before running"
   checklist at the top of each affected file.
2. Placeholder values that *fail validation loudly* rather than running —
   strongest for `chembl.yaml`, where the current value silently
   retrieves real data for the wrong protein.
3. Split each affected file into a generic policy half and a
   target-specific half.

### Also from the same review, and worth separating

- `workflow_minimal.yaml` permits an implicit receptor-centroid docking
  box without saying that is a smoke-test convenience, not a scientific
  choice.
- Two competing property-filter entry points exist (`filtering.yaml` via
  `--filter-config`, and `workflow_property_ranking.yaml`'s inline
  `property_filter`). Both work; neither is documented as the recommended
  one.
- `execution_hpc_slurm.yaml` defaults to `gpus: 1` / `partition: gpu`, so
  a first HPC attempt either fails or consumes a scarce GPU allocation for
  ordinary CPU docking. A CPU-first profile with a separate GPU variant is
  the obvious shape, but it changes a shipped default in the frozen
  dispatch subsystem.

### One correction to the report that produced this note

The review attributed an earlier 19-test failure to "a test-path
isolation defect: those tests accidentally load files from the parent
checkout." The template *path* was correct and did resolve to the
worktree; what came from the parent checkout was the **parser**, because
the editable install's `.pth` points there. Fixed separately — the
template tests now derive their directory from the imported package and
stop the module with an actionable message when the two disagree.

## DN-009 — `dock2md screen`/`interactions` has no internal parallelism at all

**Found by** Validation B Phase 1 (multi-pose DEKOIS re-screen, DD-186's
sibling effort): re-screening 21 targets at ~9x the single-pose volume
(`--pose 1-9` instead of one pose per compound) needed a hand-rolled,
campaign-level thread pool wrapping the unmodified per-target `dock2md
screen` command, purely to get more than one target running at once. That
external workaround exists only because the tool itself has none.

**Verified against current source** (not assumed): `src/dock2md/cli/
analysis.py` and `src/dock2md/cli/docking.py` (which host `screen`/
`interactions`/`rank`) have no `--workers`/`--jobs` flag or anything like
one. `grep` for `ProcessPool|ThreadPool|concurrent\.futures|multiprocessing`
across `interactions_engine.py` returns nothing. The per-compound loop
that drives reconstruction + PLIP (`interactions_engine.py:803`, `for s in
selected:`) is a single, ordinary Python `for` loop — one compound/pose
reconstructed and PLIP-analyzed at a time, strictly sequentially, no
matter how many CPU cores are available.

This is not symmetric with the rest of the package. `run_engine/
coordinator.py`, `run_engine/workers.py`, and `docking_runner.py` all use
real `concurrent.futures`/`multiprocessing` — the **docking** stage (`dock`,
and `run`'s docking half) is already parallelized across compounds via
`execution.workers`. Reconstruction + PLIP, immediately downstream of
docking in the same fused pipeline, is not — an asymmetry that is invisible
on typical single-pose workloads (PLIP is fast enough per-compound that
nobody previously had a reason to look) and became the dominant cost the
moment pose count went from 1 to up to 9 per compound.

**Why this is genuinely embarrassingly parallel, not just "slow":** every
(compound, pose) reconstruction + PLIP call is fully independent — its own
receptor reload, its own ligand file, its own PLIP subprocess, no shared
mutable state between iterations (the only cross-iteration data,
`ranking_representative_keys`, is computed from already-selected records
*before* this loop runs, DD-166). There is no algorithmic reason this loop
could not use the exact same `concurrent.futures`/`multiprocessing` pattern
`run_engine`/`docking_runner` already use one file over.

**Measured cost of not having it, from this session:** the single-pose
canonical DEKOIS dataset (`screen_out/`) took roughly 2 minutes per target
for the `screen` stage (`campaign.py`'s own logs, e.g. `alr2`, `bcl2`
targets, ~2 min each). The multi-pose re-screen (`--pose 1-9`, ~9x the
pose-level work) took ~25-30 minutes per target, single-threaded, real
`/usr/bin/time -v` measurements (e.g. thrombin: 1513s wall / 1302s CPU;
pde5: 1691s wall / 1512s CPU). Run sequentially across 21 targets, that is
roughly 9 hours of wall-clock for work that is, by its own structure,
embarrassingly parallel per (compound, pose) — a real, internal
`--workers`-style parallelism (matching `dock`'s existing
`execution.workers` convention) would plausibly cut that to ~2 hours on
this machine's 14 cores, without campaign-level scripting working around
the gap from outside the package.

**Not implemented now, deliberately.** This is a real capability gap with
a quantified, non-trivial cost — recorded here as a Design Note, not
acted on, because: (1) implementing it mid-Validation-B risks changing the
tool the frozen experiment's data was generated with partway through
generation — exactly the kind of "protocol changes mid-flight" risk this
project's standing discipline treats as something to stop and report, not
work around live; (2) it is an infrastructure/package change, not a
docs-lane one, and needs its own sign-off, test plan, and a decision on
where the `--workers`-equivalent flag lives (`screen`? `interactions`?
both, sharing one implementation the way `dock`'s worker pool is already
shared with `run`?) — design questions this note deliberately leaves open
rather than deciding unilaterally.

**If this recurs** — the next large multi-pose or high-volume screening
campaign hits the same wall — promote this to a DD and implement it, per
CLAUDE.md §4's promotion rule ("a 'do not implement' conclusion is a
Design Note... promote to a DD only if the question recurs").

---

## DN-011 — `_find_binary`'s vina fallback makes every `real_*_bin` fixture return the wrong tool when its own tool is absent

**Status: DOCUMENTED, NOT FIXED, 2026-08-31.** Found while running the
required suite as part of an unrelated docs merge, and confirmed
pre-existing rather than introduced by that work. Recorded here deliberately
uncoupled from the DD-157 `refcoord-scaling` change it was found alongside;
no fix is proposed in this note.

### The defect

`tests/conftest.py`'s `_find_binary` ends with a hardcoded vina fallback
placed **outside** its `for name in candidates` loop:

```python
def _find_binary(*candidates: str) -> Path | None:
    for name in candidates:
        resolved = _shutil.which(name)
        if resolved:
            return Path(resolved)
        for bin_dir in _KNOWN_ENV_BIN_DIRS:
            candidate_path = bin_dir / name
            if candidate_path.is_file():
                return candidate_path
    for path in (Path.home() / "E7" / "vina", Path.home() / "dock" / "vina"):
        if path.is_file():
            return path          # <-- reached for ANY requested binary
    return None
```

Because that final loop is not guarded by which tool was requested, a
lookup for *any* absent binary falls through to it and returns a **vina**
executable. The fallback was presumably intended to help `real_vina_bin`
locate a vina installed outside the conda envs; as written it answers every
caller.

### Why it matters

Every `real_*_bin` fixture routes through this helper — `real_gmx_bin`,
`real_smina_bin`, `real_obabel_bin`, `real_autodock4_bin`,
`real_autogrid4_bin`, `real_rbcavity_bin`, `real_rbdock_bin`. Each one
documents the contract "returns a falsy value if absent, consumer does `if
not fixture: pytest.skip(...)`". That contract is broken: absence is
silently converted into *a different tool*, so the consumer never skips and
instead runs a real-tool assertion against the wrong binary.

This is CLAUDE.md §0 rule 8 in miniature — a genuine absence is being
reported as something other than absence. The failure mode is not merely a
red test; a real-tool test could in principle exercise vina and report a
pass or fail that reads as evidence about a tool that is not installed.

### Confirmed scope, measured not assumed

On this machine `gmx` is not on `PATH` at all (`which -a gmx` returns
nothing), yet `real_gmx_bin` yields `~/E7/vina`. The two consequent
failures are:

- `tests/unit/test_execution_preferences.py::test_detect_gpu_capable_build_real`
- `tests/unit/test_execution_preferences.py::test_gpu_refusal_real_against_this_machines_actual_cpu_only_build`

Both fail identically on `main` at `a6501a9` — verified directly against a
`main` checkout, so they are pre-existing and environment-dependent, not a
regression from any branch in flight. Both should be **skips** on a machine
without GROMACS, and are failures only because of this helper. The
resulting error text is itself the tell: *"Could not determine GPU support
from `/home/mushakibbb/E7/vina --version` output"*.

The other `real_*_bin` fixtures are affected by the same code path but were
not individually exercised here; that breadth is stated as untested scope,
not as a measured claim.

### Why it is not fixed here

Two reasons, both deliberate. First, the fix is not obviously a one-liner:
deleting the fallback outright would change which real-tool tests run on
machines that currently depend on it to find vina, so the correct repair
needs a decision about whether that fallback should be scoped to
`real_vina_bin` alone or removed entirely — a test-policy question, not a
mechanical edit. Second, it surfaced during a documentation merge, and
folding a test-harness behavior change into that work would have mixed two
unrelated changes.

**If this recurs** — or as soon as anyone relies on a `real_*_bin` fixture
skipping correctly — promote to a DD and fix it, scoping the fallback to
the fixture that wanted it.

---

## DN-012 — `protocol.v2.stage_sequence` is validated but never honoured; `5stage_fallback` silently runs the 6-stage sequence

**Status: DOCUMENTED, NOT FIXED, 2026-08-31.** Found while implementing
DD-200, whose whole purpose is to stop scientifically meaningful YAML
settings from being silently ignored — so finding one inside the feature
being exposed is worth recording rather than quietly working around.

### The defect

`protocol.v2.stage_sequence` is a member of the closed `_PROTOCOL_V2_KEYS`
set and is enum-validated in `md_workflow_config.py` against
`{"6stage_canonical", "5stage_fallback"}`. A config selecting
`5stage_fallback` therefore loads cleanly.

It then has no effect. `_STAGES_V2_FALLBACK_5` is defined in
`execution_policy.py` and **referenced nowhere** — a repository-wide search
finds only its own definition. Both `build_plan_v2._validate_all_stages_v2`
and `build_gromacs_plan_v2` iterate `_STAGES_V2_CANONICAL`
unconditionally, with no branch on `stage_sequence` anywhere in the call
path. A user who selects the five-stage fallback gets the six-stage
canonical sequence, with no error, no warning, and no record in the run
that their choice was discarded.

The code comment beside `_STAGES_V2_FALLBACK_5` says selecting it is "an
explicit `protocol.v2.stage_sequence` config choice ... never silently
chosen here". The first half is implemented; the second half describes a
selection mechanism that does not exist.

### Why it matters

DD-157 introduced the five-stage sequence as a documented *cost* fallback
— it merges `solvent_relax` and `thermalize` into one NVT stage doing both
jobs. Selecting it is a methodological decision with a runtime and a
scientific consequence, and it is exactly the kind of setting that must
not be accepted-then-discarded. This is the same failure shape DD-200
refuses for a `v2:` block without `version: v2`, and the same shape the
DD-157 correction found in `define = -DPOSRES` on a `.tpr` carrying no
restraints: the configuration says one thing, the executed artifact does
another, and nothing surfaces the gap.

### Scope, measured

Config-load validation only; no simulation was run to establish this. The
finding is a static one and does not depend on runtime behaviour:
`_STAGES_V2_FALLBACK_5` has no references, so no execution path can reach
it. `6stage_canonical` — the default and the only sequence any real run
has used, including all 39 DD-151 campaign runs — is unaffected and
correct. No published or campaign result is called into question by this
note.

### Why it is not fixed here

DD-200's approved implementation scope is deliberately narrow: one
commented template block, one validation refusal, a documentation update
and their tests. Wiring a second stage sequence into the planner is a
protocol-behaviour change on a frozen file, needs its own authorization,
and would want real validation evidence that the five-stage path produces
what DD-157 says it does — none of which belongs inside a discoverability
change.

In the interim, DD-200's template block marks the key as accepted but not
yet honoured rather than advertising a knob that does nothing.

**If this recurs** — or as soon as anyone actually wants the cost fallback
— promote to a DD, and either implement the branch with evidence or remove
`5stage_fallback` from the accepted enum so the refusal is honest.

---

## DN-013 — RDKit escapes from `LigandPreparer.prepare()` crashed whole batches instead of failing one ligand (issue #63) — FIXED

**Status: FIXED, 2026-09-09.** Filed as GitHub issue #63 from a separate
investigation of #61; fixed the same day on branch
`worktree-gaps-ligand-robustness`. Recorded as a DN rather than a DD
because this is a defect repair with no methodology decision: the
per-ligand failure contract (`LigandPreparationError`, DD-039–045)
already existed and every caller already implemented its half.

### The defect

`prepare()` converted RDKit failures to `LigandPreparationError` in only
one place (`_parse_structure_block`'s `Chem.SanitizeMol`). Three other
failure paths escaped as bare exceptions and took the entire run down:

1. `AllChem.EmbedMultipleConfs` **raises** `RuntimeError` ("Invariant
   Violation … bad direction in linearSearch") for dummy-atom-only
   SMILES such as `**`, `***`, `*=*`, `[1*][2*]`, instead of returning
   an empty list — so the existing `if not conf_ids` guard never ran.
   Reproduced on RDKit 2025.09.5 in the `dock2md` conda env.
2. A zero-atom SDF record parses and sanitizes cleanly, then the same
   embedder call raises `ValueError: molecule has no atoms`.
3. A non-`str` SMILES value (numeric spreadsheet cell reaching the
   loader) raised `AttributeError` on `.strip()`.

One pathological ligand in a library therefore killed a whole
docking/reconstruction run — the exact batch-vs-single-item failure
shape the `CandidatePreparation`/`failure_stage="ligand_preparation"`
machinery exists to prevent.

### The fix

Three-point narrowing in `ligand_preparer.py`, no caller changes:

- `_reject_empty_molecule`: zero-atom and no-heavy-atom mols (only
  hydrogens and/or dummy `*` atoms) are refused immediately after
  parsing, on both the SMILES and structure-block branches — before
  anything can hand them to the embedder.
- `_parse_smiles` type-checks its value, so a numeric/boolean cell
  becomes "SMILES must be text, got int 123", not an `AttributeError`.
- `_embed_and_optimize` wraps `EmbedMultipleConfs` in
  `except (RuntimeError, ValueError)` → `LigandPreparationError` with
  the original as `__cause__`, matching the RDKit-documented "empty
  list" contract with the version-dependent exception reality.

### Behaviour change worth naming

`[H][H]` previously "prepared" successfully (a 2-atom hydrogen molecule
with an ETKDG conformer and MMFF94 parameters — a docking input that
means nothing); it is now refused as having no real heavy atoms. A lone
ion such as `[Na+]` still prepares (one heavy atom) and remains the
force-field gates' to judge. `C*` (real atom + dummy) still reaches the
embedder and is refused by the existing `force_field_unparameterized`
gate.

### Verification

Reproduced all three crash classes against real RDKit before the fix;
after it, every input class raises `LigandPreparationError` with the
messages above. 12 regression tests added in
`tests/unit/test_ligand_preparer.py` (dummy-only SMILES parametrized,
`[H][H]`, zero-atom SDF through the real `load_sdf_ligand_library`,
non-str SMILES types, an `EmbedMultipleConfs` monkeypatched to raise to
pin the wrap independently of RDKit version, and `[Na+]` guarding
over-rejection). Pipeline propagation was already pinned by
`test_run_engine_parallel_helpers.py`, which asserts
`failure_stage == "ligand_preparation"` for a `LigandPreparationError`
from `prepare()`. Fast suite: 4171 passed, 29 skipped, 105 deselected.

Known non-goal, recorded in #63: `EmbedMultipleConfs` can also *hang*
(not crash) on extremely large flexible inputs (`"C"*200` exceeded 60 s
in #63's testing) — a stall, not an exception; no `except` clause
addresses it. No real-world library compound has been shown to trigger
it; it stays an availability note, not a defect, until one is.

---

## DN-014 — The declared Open Babel 3.1.1 cannot be installed on Python 3.13, which `requires-python` allows

**Status: DECIDED 2026-09-29: option (c), implemented by DD-280; (b)
rejected; (a): run 2026-09-29 under the signed-off plan — NOT EQUIVALENT, pin stays at 3.1.1 (EV-BENCH-232).** Opened 2026-09-26 and
filed from the Colab notebook work (colab `FINDINGS.md` F-8). This note
itself implements nothing; see "Decision" at the end. This note records the verified facts and the options so the choice
can be made once and pointed to afterwards.

### What is true today

`pyproject.toml` declares `requires-python = ">=3.12"`. Every
`environment*.yml` pins `python=3.12`, `openbabel=3.1.1` and
`plip=3.0.0`. conda-forge publishes Open Babel 3.1.1 builds only for
Python 3.12 (`py312h8a8b3d1_8`, `py312hbfe4552_9`). For Python 3.13 the
only builds are 3.2.1 (`py313h4a10fa1_0`, `py313hc89c6ae_1`), checked
with `conda search -c conda-forge openbabel` on 2026-09-26. So any
Python 3.13 install runs PLIP on Open Babel 3.2.1, and the package
permits that. Colab's condacolab base environment is Python 3.13, so
every Colab install is in this position.

The version matters. `EV-UOX-007` shows Open Babel 3.1.0 and 3.2.1
returning different protonation states from identical input and
flags. DD-221 found 34 DD-151 campaign runs on `openbabel 3.2.1` against
the declared 3.1.1, and DD-245 (PR #204) dates the canonical
environment's PyPI 3.2.1 install to 2026-08-02.

The runtime contract does not cover it. `plip_environment.py` (DD-222)
refuses a PLIP version other than the pin, but treats Open Babel as
"recorded, never gated". In the code, "recorded" means one INFO log line:
`plip_runner._log_plip_environment` writes `DD-221 PLIP environment:
plip=…, openbabel backend=…`. The `PLIPEnvironment` object is used for
that line and for the PLIP pin check, and nothing else. It never
reaches `run_manifest.json`, `*.run_provenance.json` or `PROVENANCE.md`.
The manifests' `openbabel` dependency field reflects only Dock2MD's own
`obabel` subprocess calls, which DD-221 already distinguished from the
library PLIP uses. A result produced on Open Babel 3.2.1 therefore cannot
be told apart afterwards, from its own records, from one produced on the
declared 3.1.1. DD-222's status wording ("recorded") should be read
with that in mind.

### Options

**(a) Validate on Open Babel 3.2.1 and move the pin.** Re-run the
`EV-UOX-007` comparison across the validation corpus: PLIP interaction
sets and protonation-dependent outputs, 3.1.1 versus 3.2.1, on
identical inputs. Then decide whether 3.2.1 is acceptable as the
declared version. If it is, the pin moves to `openbabel=3.2.1` in every
environment file, Python 3.13 becomes a fully declared platform, and
Colab stops being an exception. The cost is a real validation run and
a written acceptance criterion *before* seeing the result, since
`EV-UOX-007` already shows the two versions differ. The question is
whether the difference matters for Dock2MD's outputs, which needs a
pre-specified threshold, not a post-hoc one. Its result would also be
the evidence needed to interpret the DD-151 campaign's 3.2.1 runs
(DD-245's recorded confound).

**(b) Cap `requires-python` at `<3.13` until (a) is done.** This makes
the declared stack installable everywhere the package claims to
install, and it is a one-line change. The cost is that Colab (Python
3.13) becomes an unsupported platform until either (a) lands or
condacolab 0.2's custom-Python install is usable there. The notebook
work currently depends on Colab. A cap is also an install-time barrier
for any user already on 3.13, and it gives them nothing to do except
downgrade Python.

**(c) Persist the PLIP backend's Open Babel version, and have `doctor`
flag a mismatch.** Write `PLIPEnvironment` (the `openbabel_version`
PLIP actually loaded, at minimum) into `run_manifest.json` and
`PROVENANCE.md`. Add a `doctor` row that reports an installed Open Babel
other than the declared 3.1.1. That row would sit beside the PyPI-shadow
check DD-245 adds, and would be a warning or a failure depending on the
choice between (a) and (b). This does not choose a version. It makes
every future result say which version produced it, closing the gap
DD-222 set out to close. It applies to future runs only; no historical
manifest is edited. It is compatible with either (a) or (b) and is
needed under both, because neither prevents a user's environment from
drifting, as the canonical environment did.

### What the choice depends on

(a) and (b) are alternatives for the *declared* platform; (c) is about
*evidence*, and stands on its own. The inputs to the decision are:
whether Colab must remain a supported platform in the near term (it
rules (b) out); whether a corpus-scale 3.1.1-versus-3.2.1 comparison
is affordable now, given that the DD-151 campaign is still running in
an environment that already has 3.2.1; and whether the campaign's
interpretation needs that comparison anyway. Any of these touches only
environment files, `pyproject.toml`, `run_manifest.py`/`PROVENANCE.md`
generation, `plip_runner.py` and `doctor`. None of them is a file frozen
by CLAUDE.md §5. The comparison run under (a) is new validation work,
and would need its criteria set before it runs.

Related: DD-221 (campaign provenance), DD-222 (the PLIP environment
probe), DD-245 (PLIP/Open Babel conda-only; the canonical-env shadow),
`EV-UOX-007` (3.1.0 vs 3.2.1 protonation divergence).


### Decision (2026-09-29)

The owner chose **(c)**, and DD-280 implements it. PLIP's Open Babel
backend version is recorded in every run's dependency record, and so in
`run_manifest.json`, PROVENANCE.md and CITATION.txt. It goes under its own
key, `plip_openbabel_backend`, not the existing `openbabel` key: that key
means Dock2MD's `obabel` subprocess, a distinction DD-221 drew on purpose.
`dock2md doctor` reports a backend other than the declared one as DIFFERS
without failing.

**(b) is rejected.** Colab runs Python 3.13, so a `<3.13` cap would make
Colab unsupported.

**(a) stays open.** Validating 3.2.1 and moving the pin is new validation
work, and its criteria must be set before it runs.

One fact found while implementing (c) changes how versions have to be
read. conda-forge's `openbabel-3.1.1` package reports itself as **3.1.0**,
through both `OBReleaseVersion()` and `obabel -V`. A correct install
therefore records `plip_openbabel_backend: 3.1.0`. `EV-UOX-007`'s "3.1.0"
build **is** this package: replaying its exact input through it reproduces
the +1 cation, which is recorded in that entry's 2026-09-29 addendum. So
the declared version itself diverges from 3.2.1 on that ligand, and
option (a) now has a concrete test case. DD-280 gives the details.

### Option (a): pre-specified validation plan — SIGNED OFF 2026-09-29 (owner, with amendments)

**Nothing in this section has been run.** It fixes the question, inputs, comparisons, thresholds and the
meaning of each outcome *before* any 3.1.1-versus-3.2.1 data exist. The owner signed it off on 2026-09-29 with
four amendments, which are applied below. **The commit that adds this text, together with
`validation/data/manifests/dn014_option_a_input_manifest.json`, is the pre-specification record.** It is
"pre-specified", not "pre-registered", because the repository is private. Any later change is a dated
amendment made before the affected step runs, never after. The pin does not move before the results exist.

**Question.** For the outputs Dock2MD itself produces through Open Babel, is conda-forge `openbabel` 3.2.1
equivalent to the declared conda-forge 3.1.1 (which self-reports 3.1.0)? The answer decides one thing: whether
the declared pin may move to 3.2.1, making Python 3.13 and Colab declared platforms.

**Builds under comparison.** Both come from conda-forge, never PyPI (DD-245), each in a fresh environment
recorded by `conda list --explicit` plus `sha256` of the `obabel` binary and `libopenbabel`.
- **B-decl:** `openbabel=3.1.1=py312hbfe4552_9`, Python 3.12. The run is valid only if `OBReleaseVersion()`
  returns `3.1.0`.
- **B-cand:** `openbabel=3.2.1=py312hfeebd6e_1`, Python 3.12. The run is valid only if it returns `3.2.1`.
- **Same Python on both sides, so there is no Python covariate.** conda-forge does publish py312 builds of
  3.2.1 (`py312hfeebd6e_1`, `py312h7eb641a_0`; `conda search`, 2026-09-29). The "3.2.1 only for py313"
  statement under *What is true today* above is stale on this point.
- If a py312 3.2.1 build becomes unusable before the run, the py313 build is the fallback. Each discordance is
  then reported with its Python version in the **same table row**, not in a limitations footnote.
- The canonical `dock2md` env's PyPI wheel is **not** a candidate.

**Surfaces tested.** These are the only Open Babel paths on `main` at `ed0ac9f`:
- **S1:** PDB-ligand bond-order perception with hydrogen addition, `obabel <in>.pdb -O <out>.sdf -h`
  (`ligand_preparer.load_pdb_ligand_source`, DD-094). This also serves the geometry route of
  `restore_ligand_chemistry_from_complex_via_geometry`.
- **S2:** multi-record MOL2 splitting, `obabel … -m`.
- **S3:** rDock's receptor → MOL2 and reference → SD conversions (`rdock_runner.py`).
- **S4:** PLIP's interaction perception through its pybel backend, with Dock2MD's `plip_runner` settings
  unchanged.

`-p 7.4` is not a Dock2MD output path. It is measured separately below (C4) because `EV-BENCH-230`'s
interpretation needs it, but it does **not** gate the pin decision.

**Inputs, fixed now.** Every file is SHA256-hashed in `validation/data/manifests/dn014_option_a_input_manifest.json`,
committed with this sign-off. A hash mismatch at run time makes the run invalid.
- **C1 (S1), N = 627.** Both sets are the frozen inputs of their studies.
  - 512 Validation F Population A `population_a_rerun/<ID>/<ID>_coord_only.pdb`: F2-geom's exact input,
    heavy atoms with no CONECT records.
  - 115 Validation G Stage 3 `stage3_rerun_208/runs/<ID>/common/crystal_ligand.pdb`: the 120-system cohort
    minus its 5 recorded deterministic extraction failures.
  - Command per input, per build: `obabel <in>.pdb -O <out>.sdf -h`, which is S1 as `ligand_preparer` calls it.
- **C2 (S2, S3), N = 5.**
  - The three MOL2 fixtures (`cid3152_ligand.mol2`, `ligand_library/multi_record.mol2`,
    `single_record.mol2`), run through S2's `-m` split.
  - `rdock/1YET_receptor.pdb` and `1YET_reference_ligand.sd`, run through S3's three `rdock_runner` calls.
- **C3 (S4): 917 structures per build, 1,834 PLIP runs in total.**
  - **C3a, 8 crystal complexes:** the tracked `validation/systems/<ID>/inputs/complex_generic.pdb` of every
    validated, ligand-bound corpus system that has one (VAL-002, 004, 005, 006, 010, 012, 013, 015).
    Excluded: VAL-001 and VAL-014 (apo), VAL-003 and VAL-007 (no tracked complex input), VAL-011 and VAL-016
    (candidates).
  - **C3b, 9 × 101 = 909 frames:** from each `run_output_v1/sim/production.xtc` (with its `.tpr`) on the D:
    side, for VAL-002, 003, 004, 005, 006, 010, 012, 013 and 015. 101 frames at stride `n_frames // 100` from
    frame 0.
  - This size is fixed here and is not renegotiated after results exist.
- **C4 (descriptive, non-gating), N = 115.** The same 115 Stage 3 files under Arm 1's exact command,
  `obabel -ipdb <in> -osdf -O <out> -p 7.4`, per build: 230 calls.
- **Positive control.** `EV-UOX-007`'s AZA input,
  `benchmark_data/Validation_MD_Simulation/provenance/crystal_ligand_heavy_atoms.pdb` (md5 `eb84c093…`,
  sha256 `969c1c31…`), run as `obabel <in>.pdb -O <out>.sdf -p 7.4` (`prepare_conventional_ligand.sh:52`).
  Expected: B-decl gives +1 with 13 atoms, and B-cand gives neutral with 14 atoms.

**Comparisons.** Atom order is preserved per input, so comparison is atom by atom:
- **S1, C4:** heavy-atom graph and bond orders, per-atom formal charge, hydrogens per heavy atom, net charge.
  Any difference makes that input **discordant**. InChI is recorded alongside.
- **S2, S3:** record count, atom count, and atom types in the written MOL2/SD (SYBYL types for MOL2). A
  record-level difference is discordant.
- **S4:** for each structure or frame, the set of interactions as (type, receptor residue ID, ligand atom
  serials); compared by exact set equality. Per contact and trajectory, the occupancy difference is taken over
  the 101 frames.

**Equivalence criteria.** 3.2.1 is **equivalent** only if all four hold:
1. **S1:** discordant inputs ≤ 1 % of C1, *and* the exact two-sided 95 % Clopper–Pearson upper bound (the
   0.975 quantile) ≤ 3 %. Checked satisfiable at N = 627 before sign-off:

   | discordant *k* | rate | CP 95 % upper | criterion 1 |
   |---|---|---|---|
   | 0 | 0.00 % | 0.59 % | pass |
   | 3 | 0.48 % | 1.39 % | pass |
   | 6 | 0.96 % | 2.07 % | pass |
   | 7 | 1.12 % | 2.29 % | fail (rate) |
   | 12 | 1.91 % | 3.32 % | fail (both) |
   | 15 | 2.39 % | 3.92 % | fail (both) |

   It passes exactly when *k* ≤ 6. The rate cap binds first, and the bound adds nothing below *k* = 12. The
   threshold is reachable, and it is not loosened after results exist.
2. **S2 and S3:** zero discordant records.
3. **S4, crystal complexes:** identical interaction sets in ≥ 99 % of C3a structures (with 8, that means all
   8), and no
   `corpus.yaml` `known_interactions` contact changes from present to absent or back.
4. **S4, frame samples:** every per-contact occupancy difference ≤ 0.02 (2 percentage points), and no
   contact crosses the corpus's own presence threshold in one build but not the other.

Failing any one means **not equivalent**. There is no pooled score and no post-hoc tolerance.

**Validity (not results).** A run is **invalid**, and nothing from it is interpreted, if any of these holds:
- the positive control does not reproduce;
- either build's self-reported version is wrong;
- a manifest hash does not match.

Every cohort runs to completion. There is no result-based early stop, and a crash is recorded as a crash,
separately from a discordance (never pooled).

**What each outcome means.**
- **Equivalent:** the owner *may* move the pin to 3.2.1 in every environment file through a new DD, citing
  this run. `doctor`'s DIFFERS row (DD-280) then follows the new pin. The DD-151 campaign's 3.2.1 PLIP
  outputs (DD-221) are then within tolerance by S4's evidence.
- **Not equivalent:**
  - The pin stays at 3.1.1, and Python 3.13 / Colab remain declared-DIFFERS platforms under DD-280.
  - The list of discordant inputs becomes the documented behavioural difference, cited from the README's
    platform note.
  - The DD-151 3.2.1 runs' PLIP secondary endpoints carry a quantified caveat taken from S4 rather than an
    unquantified one. VAL-010's corpus contacts are `wwpdb_annotation` and are unaffected.
- **C4, whatever the outcome, has a named deliverable:**
  - `validation/data/reports/dn014_c4_arm1_p74_build_sensitivity.json`, holding per-system net charge and
    per-atom formal charges under each build, and discordance against the CCD;
  - a dated **`EV-BENCH-230` sensitivity addendum** reporting how many of Arm 1's 108 EV-BENCH-231-evaluable
    systems disagree with the net-neutral CCD reference under each build (the quantity the 56 "silent
    errors" rest on), with all 115 systems alongside.

  It changes no Stage 3 number and does not gate the pin. The owner declined a Stage 3 re-run in its favour
  (`EV-BENCH-230` addendum, 2026-09-29).

**Cost.**
- About 2 × (627 + 5 × 3 + 115 + 1) single `obabel` calls, minutes of CPU.
- 1,834 PLIP runs on C3, hours of CPU.
- No GPU, no MD, no docking.

**Sign-off (owner, 2026-09-29).** The thresholds are accepted as written. The amendments applied above:
1. C3's size is stated as a number (917 structures per build).
2. Criterion 1's reachability is recorded (the anchor table).
3. C4 has a named deliverable.
4. The Python covariate is removed by using the py312 3.2.1 build.

Input corrections made at sign-off, before any run: C1 is 627, not the "512 + 120" drafted. Validation F's
S1-type inputs are F2-geom's `_coord_only.pdb` files, and Stage 3 has 115 extracted ligands, not 120.

**Amendment 2026-09-29, made after S1–S3, C4 and the positive control had run and before S4 ran.**
- **Criterion 4's second clause has no referent.** It reads "no contact crosses the corpus's own presence
  threshold", but `validation/corpus.yaml` defines no occupancy presence threshold. Its `known_interactions`
  are `wwpdb_annotation` contacts, not occupancy-based. The clause is recorded as **not evaluable**.
  Criterion 4 is assessed on its first clause alone: every per-contact occupancy difference ≤ 0.02. No
  threshold is invented.
- **Implementation choices, fixed before any output was compared:**
  - S1 and C4 compare bond orders with aromaticity perceived, so two Kekulé forms of one structure compare
    equal. Kekulé-only differences are counted and reported separately.
  - Heavy atoms are matched between builds by their unchanged input coordinates.
- **C3b's 909 inputs are the frame PDBs Dock2MD's own trajectory analyzer wrote for each `run_output_v1`.**
  Every trajectory has 101 frames, so the pre-specified stride (`101 // 100 = 1`) selects exactly frames
  0–100. They are hashed, with each run's prepared `whole.gro`/`whole.xtc`, in
  `validation/data/manifests/dn014_option_a_c3b_frames.json`.
  - They were written on 2026-08-05, before DD-238's chain restoration (every frame is one chain, `X`) and
    DD-223's clustering pass.
  - Both builds receive byte-identical files, so the build comparison is unaffected. Absolute contact counts
    from these frames are not a statement about current `main`.
- **Environments.** Both builds are fresh conda-forge envs with Python 3.12.14, `rdkit` 2025.09.5 and `plip`
  3.0.0, differing only in `openbabel` and the transitive libraries each build pulls in. Their explicit lists
  and binary hashes are under `D:/Research_works/Dock2MD/dn014_option_a/envs/`.

### Option (a): result — NOT EQUIVALENT (run 2026-09-29, `EV-BENCH-232`)

**The run is valid.**
- The positive control reproduced: B-decl gives +1 with 13 atoms, and B-cand gives neutral with 14 atoms.
- Both builds self-reported the right version.
- Every input hash matched.
- Both builds were deterministic: re-runs of 87 S1 inputs and of 202 S4 frames matched each build's own first
  output exactly.

| criterion | result | verdict |
|---|---|---|
| 1. S1 discordance | **67 / 627 (10.7 %)**, CP 95 % upper 13.4 %; no crashes | **FAIL** |
| 2. S2, S3 | 6 / 6 concordant | pass |
| 3. S4 crystal complexes | 8 / 8 identical interaction sets; 0 known-contact flips | pass |
| 4. S4 frames (first clause) | max per-contact occupancy difference **0.129** (VAL-005) | **FAIL** |

**Criteria 1 and 4 fail, so 3.2.1 is not equivalent.** Under the outcome rule fixed above, **the pin stays at
3.1.1**, and Python 3.13 / Colab remain declared-DIFFERS platforms (DD-280). No DD is needed to keep the pin.

**What differs.**
- **S1: all 67 discordant inputs are Validation F's coordinate-only PDBs.** These have no CONECT records, so
  bond orders are perceived from geometry.
  - 42 differ in both hydrogen placement and bond orders, 17 in hydrogens only, and 8 in bond orders only.
    They are tautomer and bond-order perception differences.
  - The 115 Stage 3 `crystal_ligand.pdb` inputs, which carry CONECT bond multiplicity, are 0 / 115
    discordant.
  - A further 12 concordant inputs differ only in Kekulé form.
- **S4: 6 of 9 systems are identical** frame by frame in occupancy. The differences are in two systems:
  - **VAL-005 (1CIL, zinc site):** hydrogen bonds from His94, His96 and His119 appear in 3.0 %, 12.9 % and
    6.9 % of frames under 3.1.1, and never under 3.2.1.
  - **VAL-006 (1HXW):** the Asp29 and Asp30 hydrogen-bond occupancies are 0.812 / 0.881 and 0.950 / 0.980.
  - VAL-004 stays within tolerance (0.0099).
  - VAL-003 differs only in ligand atom ids, with equal occupancies.
- **C4 (descriptive):** both builds give the same net charge on all 115 Stage 3 inputs. 51 / 108 evaluable
  inputs differ from the CCD under **both** builds, which reproduces `EV-BENCH-231`'s recorded 51 / 108 for
  3.2.1. Arm 1's `-p 7.4` result on this cohort does not depend on the build (`EV-BENCH-230` sensitivity
  addendum).

**Consequences, as pre-specified.**
- The 67 discordant inputs and the S4 contact table are the documented behavioural difference
  (`validation/data/reports/dn014_option_a_*.json`). The repository README has no platform note, so it is
  cited from `docs/INSTALL.md` §I.
- **DD-151's 3.2.1 PLIP secondary endpoints now carry a quantified caveat.** Four of the campaign's five
  systems are within tolerance in this comparison: VAL-002, VAL-010 and VAL-013 at 0, and VAL-004 at 0.0099.
  VAL-005's zinc-site histidine hydrogen bonds differ by up to 0.129 occupancy.
- The EV-UOX-007 divergence is real but narrow. It did not recur on any of the 115 Stage 3 `-p 7.4` inputs.

Harness: `validation/dn014_option_a/`. Raw outputs: `D:/Research_works/Dock2MD/dn014_option_a/results/`.

---

## DN-015 — A read-side pose/manifest cross-check in `interactions -d` / `rank` is not implemented (deferred from DD-255)

**Status: DEFERRED, 2026-09-27.** Decided by the owner while fixing Colab
finding F-10 (DD-255). Promote to a DD only if a foreign-pose mix recurs from
a source DD-255 does not cover.

### The question

F-10 was a `dock --overwrite` that left a previous run's
`<NNNN>/<index>_<id>/` pose directories in the `-o` folder, which a recursive
`interactions -d` then analysed together with the new run. DD-255 fixes the
write side: `--overwrite` clears the shard layout Dock2MD owns. The remaining
question was whether `interactions -d` (and `rank`) should also refuse any
pose directory the dock run's own records do not list, as defence against
poses copied into the folder by hand.

### Why not now

- `run_manifest.json` lists no compounds. It records funnel *counts*
  (`FunnelCounts`) and `output_paths`; per-compound identity lives only in
  `<csv>.summary.csv` (`ProcessingSummaryRecord`: `identifier`,
  `status="docked"`, `candidate_index`).
- On the `dock --config` path, `-o` maps only to `keep_raw_docking_output`;
  `csv_output` and the manifest come from the YAML and need not sit in the pose
  folder. The only link from the manifest to the per-compound ledger is
  `output_paths.interactions_csv`, stored as given, possibly relative to a
  different working directory.
- `rank` reads `interactions.csv` and `interactions.summary.csv`, never pose
  directories, so a clean `interactions` output already gives a clean ranking.
- With DD-255 in place, Dock2MD's own outputs no longer produce the mix. What
  is left is poses a user placed in the folder deliberately, which a
  "recognise only what the manifest lists" rule would have to guess about.

### What would reopen it

A reproduced mixed-run `interactions`/`rank` result whose foreign poses did not
come from a pre-DD-255 `--overwrite`. The design would then need a
compound-level ledger the pose folder can reach reliably (e.g. the manifest
recording the summary CSV path relative to itself), which is its own decision.

## DN-016 — `dock`'s summary leaves the score columns blank on `docked` and `gated` rows by contract; filling them is an owner decision, not a bug fix

**Status: NOT IMPLEMENTED, 2026-09-28.** Raised by Colab finding F-21
(DD-264 was reserved for a fix). Recorded as a DN because the blank columns
turned out to be a deliberate, enforced contract rather than an omission, so
changing them changes that contract.

### What F-21 observed

`dock` (docking-only) writes `docking_summary.summary.csv` with
`docking_engine, score_name, score_value, score_direction, score_units,
raw_scores_json` empty on every `docked` and `gated` row, although the score
was parsed for the DD-024 gate (a gated row repeats it only inside
`message`, `score=-1.306 threshold=-7.0`). `interactions` and `run` fill the
same columns on `ok`/`zero_interactions` rows.

### Why it is not an accident

- The columns were added by M5 (PR #150, `a2cd1b2`, 2026-09-17) to let
  `dock2md rank` rebuild the ranked population `run` ranks from memory.
  The PR scopes them to "every **post-gate** summary row, `ok` or
  `zero_interactions` alike"; the code comment in
  `run_engine/pipeline.py` (the `summary_record = ProcessingSummaryRecord(`
  block after the cohort analysis) says the same.
- The same PR made the reader enforce the converse:
  `fingerprint_dataset.build_fingerprints` refuses score provenance on a
  `gated`, `filtered` or `docked` row ("Pre/post-analysis rows write no
  score -- refusing to carry it silently"), treating it as a writer bug
  that could mean a mislabelled status. `tests/unit/test_rank_engine.py`
  pins that refusal (`match="terminal status"`).
- The gated and docked branches are shared by `dock` and `run`
  (`_execute_candidate_pipeline`), so filling them in `dock` alone is not
  possible without also changing every `run` summary. `rank` on a `run`
  dataset with any gated compound would then refuse until the reader's
  guard is relaxed.

So the blank columns are a documented, tested contract. What was never
weighed is the docking-only user, for whom the summary is the only table
and it reads like an unscored run.

### What a change would take (for the owner to decide)

1. In `run_engine/pipeline.py`, persist `best.score` provenance on the
   `gated` row and `representative.score` on the `docked` row, with the
   same all-or-nothing columns and no change to the column set or order.
2. In `fingerprint_dataset.build_fingerprints`, replace the terminal-status
   refusal with the same completeness validation the `ok` branch uses
   (DD-240), while still keeping these rows out of every fingerprint
   population.
3. Update the pinned test to assert the new contract, and add one that a
   gated row with complete provenance is still never ranked.

That is a small change, but it reverses an explicit M5 guard, so it needs a
decision that the guard's purpose (catching a mislabelled status) is better
served by status and completeness checks than by forbidding the score.
Until then, the score of a gated compound is in `message`, and the score of
a docked compound is in its `*_out.pdbqt` (`REMARK VINA RESULT`, GNINA
`minimizedAffinity`/`CNNscore`), which `interactions`/`rank` re-read.

### Related, separate defect

F-21's GNINA follow-up (`final_ranking.csv` `gnina_execution_primary_score`
empty on every row) has a different root cause, `rank`'s reconstruction from
disk never setting the field, and is fixed as DD-265.

## DN-017 — A geometric ligand–metal coordination check (e.g. VAL-005's ETS N13–Zn) is not built until something consumes it

**Status: NOT IMPLEMENTED, deliberately, 2026-09-28.** It was deferred by the
owner after DD-272 and DD-276. Recorded as a DN so the idea and its design
constraints are not lost.

### The question it would answer

DD-272's option B was: "does the drug actually bind the metal?". For VAL-005
that means the crystal's ETS N13–Zn bond (1CIL `LINK`, 1.95 Å). PLIP 3.0.0
cannot answer it. It only pairs a site's *own* metals
(`plip/structure/preparation.py:833`), so a drug coordinating a receptor
metal is never a `metal_info` row, for any pose, crystal included. So an
answer has to come from **geometry**: the distance from the ligand's
coordinating atom to the metal, against a stated cutoff. This would
discriminate: the crystal pose gives 1.95 Å, the Protocol v1 MD gives about
4.2 Å and never under 3.743 Å (`METAL_COORDINATION_AUDIT.md` §2).

### Why it is not built

- **Nothing would consume it.** Neither `known_interactions` nor
  `metal_sites` has a code consumer today (DD-181, DD-272). A check with no
  consumer is a declared fact dressed as a check, which is the kind of
  unfalsifiable expectation DD-272 removed.
- **The MD answer already exists.** `METAL_COORDINATION_AUDIT.md` measured
  the ETS–Zn bond at 0.0% occupancy at both 2.8 and 3.5 Å, and DD-201's gate
  refuses the system.
- Scientific capabilities come last in CLAUDE.md §7's priority order.

### What building it would take

Build it together with the **first interaction-recovery consumer**, not
before. When that happens:

- It must be geometric, never a PLIP row match (see above).
- The expectation needs its own schema representation. `known_interactions`'
  `residue` names a protein residue, and here the partner is the metal. A
  ligand-atom-to-metal entry, beside or inside `metal_sites`, fits.
- It is model-free for docking poses, so it does **not** inherit DD-201's
  refusal. It measures the pose, not whether the force field can represent
  the bond.
- The cutoff must be stated and recorded with the result, as the audit did
  (2.8 Å primary, 3.5 Å sensitivity).

Related: DD-111, DD-181, DD-201, DD-272 (option B dropped), DD-276,
`METAL_COORDINATION_AUDIT.md`.


---

## DN-018 — A killed `run` leaves its temporary working directories behind, and the in-process cleanup cannot be made to cover it

**Status: NOT IMPLEMENTED, 2026-10-02.** Investigated after `/tmp` was found to hold thousands of `dock2md_run_ligand_*` folders and a few dozen `dock2md_prep_batch_*` ones. The finding is mostly a test problem (fixed); what is left in the product is recorded here because the remaining fixes touch the execution infrastructure, which needs validation evidence, not argument.

### What was measured

A normal or failing run leaves nothing: with `TMPDIR` pointed at an empty folder, completed runs (every `--keep-*` combination, a forced failure, a library with duplicate and case-differing IDs, a resumed run) left it empty. The working directories are removed in a `finally` (DD-294: always, whether or not a `--keep-*` option copied files out first).

A `kill -9` of the whole process group of a running `run` (workers 2, 5 ligands, killed the moment the batch folder appeared) left **1 `dock2md_prep_batch_*`, 5 `dock2md_run_ligand_*` and 1 `dock2md_run_receptor_*`** behind. `SIGKILL` cannot be handled by any program.

The large numbers were the fast test suite, not users: one run left **300 `dock2md_run_ligand_*` and 1 `dock2md_prep_batch_*`**, from `test_dd126_chunk_scheduling.py` (256, tests that call the chunk-preparation helper directly and never reach the pipeline that deletes the workspace), `test_run_engine_broken_pool.py` (25), `test_run_engine_overwrite_retention.py` (stand-in for the per-compound step), and the one that simulates a crash on purpose
(`test_chunk_replay_after_crash_yields_every_candidate_exactly_once`, which also leaves the batch folder). Suite and CI runs on one machine accumulated about 4,700 in a few hours. `tests/conftest.py` now redirects every test temp directory into one per-session folder that is deleted at the end, and `test_suite_does_not_litter_tmp.py` pins it. Measured after the fix: the three leaking files leave 0 folders in the real `/tmp`.

### What is left in the product, and why it is not changed here

1. **`SIGKILL` / power loss / OOM-kill:** unfixable in-process. Only a sweep of stale folders could address it, and a sweep that deletes by name pattern can delete another live run's folders.
2. **`SIGTERM` (`kill`, Slurm `scancel`, a CI timeout):** Python does not run `finally` blocks on the default `SIGTERM`, so the same folders are left. A handler that raises `SystemExit` in the coordinator and the workers would make the existing `finally` blocks run. This is a change to process control in the dispatch layer.
3. **Abort after chunk preparation:** `_prepare_chunk` creates one workspace per candidate in a chunk up front. When the run aborts (the pool breaks repeatedly, `test_broken_process_pool_aborts_after_repeated_failures`), the candidates prepared but not yet processed never reach the pipeline's `finally`. Measured: 10 folders in that test.

Items 2 and 3 are real but small (a few megabytes per interrupted run), and `CLAUDE.md` §5 freezes execution/dispatch changes without validation evidence. If one is wanted, the evidence is a real run interrupted by `SIGTERM` and by a pool abort, before and after, with the working directories counted.

Leftover folders are safe to delete once no run is active:
`find /tmp -maxdepth 1 -type d -name 'dock2md_*' -mmin +10 -exec rm -rf {} +`

Related: DD-294 (workspaces always temporary), DD-126 (chunked preparation).


## DN-019 — DD-151's VAL-010 numbers: there is nothing to re-check, and what the closed chain gaps do and do not touch

**Status: RECORDED, 2026-10-03. No code. Re-running VAL-010 with the loops modelled is DEFERRED, with the trigger below.**
Written for the follow-up the VAL-010 chain-gap finding left open (DD-154 addendum of 2026-10-02, DD-311): are DD-151's
VAL-010 values affected by the two bridged gaps (chain A PRO 258 to ASN 265 and ASP 494 to PRO 498)?

### The answer

DD-151 holds no VAL-010 values to re-check. The 39-run campaign has not been evaluated against its criteria: no
v1-versus-v2 comparator exists, and no `ligand_rmsd` was computed for any run (DD-200's addendum of 2026-10-03). The only
outcome claim that existed ("only VAL-004 qualifies, the rest are mixed") had no data behind it and has been withdrawn.

When it is evaluated, the gaps cancel to first order. All three DD-151 endpoints compare the two arms of one system, and
every VAL-010 run in both arms carries the same two bridged bonds: the primary (ligand RMSD, median and spread), the
secondary (PHE295 and TYR337 occupancy moving between replicas) and the mechanistic (density and temperature at the start
of production). The gap residues are 2.3 to 3.1 nm from donepezil (the nearest flanking residue, LEU 254, is 1.15 nm), and
density and temperature are bulk properties of about 104,000 atoms.

**One interaction between the protocol and the defect, measured and closed.** v2's restrained minimisation leaves the
bonds more stretched than v1's does, so the arms do not enter equilibration identically. Last frame of each stage, C to N
across the two gaps, nm (v2 replica 01 and v1 `run_output_v1`):

- Start (`system_ions.gro`), both: 0.711 and 0.405.
- v1 after EM 0.137 and 0.135; after NVT, NPT and production 0.131 to 0.135.
- v2 after `minimize` 0.148 and 0.141; after `solvent_relax` 0.138 and 0.132; after `thermalize` 0.133 and 0.134; every
  later stage 0.131 to 0.141.

The extra stretch in v2 is gone by the end of the second stage, before density relaxation, restraint release or
production. A peptide bond's force constant (410,032 kJ/mol/nm^2) is far above a position restraint's (4,000), and each
restrained v2 stage takes its own starting coordinates as the reference, so nothing holds the stretch.

### The DD-157 crash is not explained by the gaps

DD-157's `refcoord-scaling = com` finding rests on VAL-010's reproducible `density_relax` crash. The gaps are not needed to
explain it, and it can be separated from them:

- In the archived single-variable diagnostic (`DIAGNOSTIC_finegrained_density_relax`) the position-restraint energy is
  2.08 kJ/mol at step 0, so no gap strain is loaded into it; the C-rescale scaling factor then oscillates with growing
  amplitude (1.01, 0.98, 1.03, 0.96, 1.08, 0.90, 1.22 at steps 250 to 400), and the restraint energy is 1.47e7 kJ/mol at the
  LINCS failure (step 409). Adding only `refcoord-scaling = com` lets the same 700 steps finish.
- In the real retry that crashed (step 414), none of the rotated bonds listed involves a gap atom (3846-3848, 7407-7409);
  they are scattered through the protein. The nearest, a C-H constraint at atoms 7369-7370 that just passes the 30 degree
  limit, is about three residues before the second gap.
- The counterfactual is in the campaign itself. The two failed attempts of v2 replica 01 had no `refcoord-scaling`; the
  five v2 replicas that completed (a fresh replica 01 and 02 to 05) have `com`, and all five have the gaps bridged.

This is "the gaps are not needed to explain it", not "the gaps played no role". The crash can no longer be reproduced on
`main`: DD-311 refuses VAL-010.

### Every VAL-010 MD number on `main`, classified

| Number | Where | Kind | Depends on the gaps |
|---|---|---|---|
| PHE295 and TYR337 hydrogen bonds at 100% occupancy (101/101 frames) | DD-157 matrix section, DD-221, the DD-151 manifest, history in the corpus note | absolute, ligand-local, one v1 run | expected weakly, not measured; may be cited with that caveat |
| PC1 11.4% and PC2 9.9% | DD-313's figure example on `run_output_v1` | absolute, global | yes; a rendering example, not a result, and not to be cited as one |
| Open Babel 3.1.1 versus 3.2.1 contact differences of 0 | evidence ledger EV-BENCH-232, `PROJECT_STATUS.md` | difference between builds on the same archived frames | no: both builds read the same frames |
| "only VAL-004 qualifies, the rest mixed" | DD-200, `USAGE.md`, capability matrix | v1-versus-v2 outcome | withdrawn (DD-200 addendum), no data |
| 1 ns, 5.184 ns/day, attempt wall times, seeds, `nr = 8262` restraints | corpus `evidence`, DD-157, status file | process, not observables | no |
| 0.711, 0.405, 0.135 nm, 68.3 and 15.1 MJ/mol, 2.3 to 3.1 nm | DD-154 addendum, corpus note | describe the gap itself | n/a |

The Dock2MD-manuscript repository (`main` at `9335b4d`, 2026-10-01) has no VAL-010 number: every non-image file was read.
Of the global observables, the corpus note names "radius of gyration", but the archived `radius_of_gyration.csv` is the
ligand's (about 0.53 nm; the template documents it as ligand compactness on a complex run), so it is not a protein
observable at all.

### What an evaluation of DD-151 has to fix first

The `ligand_rmsd` capability is not DD-151's primary endpoint, in three ways (`structural_analysis.py`, `analysis_engine.py`):

1. Its reference is frame 0 of the analysed trajectory, which is production, not the crystal pose. In both arms frame 0
   comes after equilibration, so it removes the equilibration drift that separates v1 from v2, and biases the comparison
   toward "no difference".
2. It measures `resname <ligand>`, hydrogens included; DD-151 specifies heavy atoms.
3. It superposes on all of `protein and backbone`, including the closed loops on VAL-010.

There is also no `md analyze`, so archived runs (analysed by v0.2.0 code, before DD-223 and DD-308) cannot be re-analysed
through the package, and no comparator. None of this is built here; it is the entry cost of the evaluation.

### Small corrections found on the way

- DD-157's Evidence-3 table has no VAL-010 row although the text says "all five corpus systems"; VAL-010's diagnostics
  ran 700 and 125,000 steps, not the 75,000-step recipe the others used.
- The archived runs consumed `experiments/VAL-010_4EY7/complex_generic.pdb` (chain A and E20, 340,200 bytes), not
  `validation/systems/VAL-010_4EY7_E20/inputs/4EY7_ACD.pdb`; `md_v1.yaml` calls it the corpus asset. Both have the same
  two gaps.

### Re-running VAL-010 with the loops modelled: deferred

Not run, on the advice of an independent review, which this note adopts. One modelled replica compared with the range of
the five bridged v1 replicas cannot show an effect is negligible: a run drawn from the same distribution falls outside
the five-run range by chance with probability 2/6 for each observable. PDBFixer builds the glycine-rich PGGTGG loop
(residues 259 to 264) without sampling conformations, an artefact about as large as the one being measured. The archived
runs cannot be re-analysed with current code. Nothing cites the numbers, and the corpus note (#327) that bars citing them
costs nothing to keep.

**Trigger.** Someone needs a VAL-010 protein-wide number and archived runs can be re-analysed through the package. Then:
at least three modelled replicas against re-analysed bridged runs, scalar observables, and a threshold in physical units
(for example the difference in mean C-alpha RMSD over residues more than five from either gap) fixed before looking.

Related: DD-154 addendum, DD-311, DD-316, DD-151, DD-157, DD-200 addendum, DD-221, DD-313, DN-020.


## DN-020 — `chain_gaps: split`: a configuration key for splitting a gapped receptor is not built

**Status: NOT IMPLEMENTED, 2026-10-03.** The follow-up to DD-311, which refuses a gapped receptor and listed a researcher-chosen
split as a possible feature of its own.

### What was asked

A YAML key that writes each fragment of a gapped chain as its own chain with termini and records it in provenance, so a
researcher could run a gapped receptor without modelling the loop.

### Why not

1. **The choice already has an interface: a `TER` in the input file.** Both engines honour it (DD-303, DD-311, DD-316),
   the split is then part of the input the run is given, and DD-153's concern (a silently repaired receptor is
   reproducible from its `.mdp` files and not from its inputs) does not arise, because the repair is in the input.
2. **It is a scientific choice with a consequence, and the key would hide it.** Measured on VAL-010 through `md prepare`
   (DD-316's evidence): each cut gets a carboxylate beside an ammonium, as far apart as the gap is wide (7.1 and 4.0 A).
   Choosing it is the researcher's, and the refusal messages now say so.
3. **DN-001's boundary.** Dock2MD consumes prepared receptors; a key that rewrites the receptor's chains is receptor
   preparation, as the loop modelling DD-154 declined to build is.
4. **It touches frozen code and sits at the end of the priority order.** Topology generation is frozen under Protocol v1,
   and DD-311 was admitted only as a narrow exception for a refusal.

### What was found instead

Looking at the route turned up a defect on the advice the refusals give: on OpenMM, a `TER`-split chain kept one segment
in analysis and could be torn across periodic images with exit 0. Fixed in DD-316, with a real-file measurement.

### Still unverified

A GROMACS `md run` (not only `md prepare`) of a `TER`-split receptor, and the CHARMM/CGenFF terminus probe with several
fragments. If someone takes the `TER` route on GROMACS, those are the first things to test, on a throwaway copy.

**Promotion.** To a DD if a user asks for the key as a feature, or if the `TER` route proves insufficient in practice (a
case it cannot express). Related: DD-154, DD-303, DD-311, DD-316, DN-001, DN-019.


## DN-021 — `grompp -maxwarn 5` is blanket; measured, it hides one warning at one call site and nothing else today

**Status: NOT IMPLEMENTED, 2026-10-03.** Looked at because an independent review suggested that `-maxwarn 5` could have hidden
the grompp warning explaining VAL-010's DD-157 `density_relax` crash. That premise is wrong, and the measurement is recorded
so the question is not reopened on it.

### The call sites

Four, all `-maxwarn 5`: the pre-genion and post-genion calls in `solvation.py`, and the per-stage calls for Protocol v1 and v2
in `simulation_engine.py`. grompp's output is recorded in the run's provenance, but a warning gates nothing.

### What was measured

GROMACS 2026.3, grompp with `-maxwarn 0` on scratch copies of archived inputs (nothing written into any run):

- **VAL-010's DD-157 diagnostic.** The input without `refcoord-scaling`, the one that crashed, grompps with exit 0, and so
  does the same input with `refcoord-scaling = com`. Neither prints a warning about position restraints, pressure
  coupling or `refcoord-scaling`; the only note is unrelated (`nstcalcenergy`). With C-rescale, GROMACS 2026.3 does not warn
  about this combination, so `-maxwarn 5` did not hide the cause of the crash.
- **Every stage of `run_output_v1` (EM, NVT, NPT, production) and of v2 replica 01 (eight stages).** All twelve exit 0
  with no warning. The v2 stages up to `restraint_release_w3` carry one informational note (removing centre-of-mass motion with
  position restraints).
- **The pre-genion call** (`prepare.mdp` on the solvated system, net charge -9 e): exit 1 with one warning, GROMACS' "Ewald
  electrostatics in a system with net charge", which `genion` removes immediately afterwards. This is the one place the
  tolerance is needed. **The post-genion call** passes at 0.

### Why this is still a note

A blanket tolerance means a warning that appears with a newer GROMACS, a changed `.mdp` or a different force field is
swallowed. `-maxwarn 1` at the pre-genion call and `-maxwarn 0` elsewhere would turn any new warning into a refusal, in
line with refusing when a wrong result can survive. It is not done because it edits execution and preparation code that is
frozen without validation evidence, and the measurement above shows no warning currently being lost.

**Not measured:** other corpus systems, the CHARMM/CGenFF and metal-site (DD-111) routes, which may need warnings the
VAL-010 GAFF2 path does not, other GROMACS versions, and a net-charged system whose neutralisation is configured
differently. A change should be proposed only with that survey.

**Promotion.** To a DD when a hidden warning is shown to have mattered, or when the execution freeze is lifted for another
reason. Related: DD-157 addendum (2026-08-31), DN-019.


## DN-022 — `environment.yml` installs a CUDA PyTorch from PyPI on top of conda's CPU PyTorch, and fills the nightly's disk

**Status: INVESTIGATED, NOT IMPLEMENTED, 2026-10-03. Needs the owner's decision: the candidate fix moves `openff-nagl`.**
Looked at because the handoff of 2026-10-03 said to act if the `tests-full` disk failure recurred, and it has.

### What failed

The scheduled `tests-full` runs of 2026-10-01 (36839269581) and 2026-10-03 (37108483592) died in "Set up conda environment"
with `OSError: [Errno 28] No space left on device`; 09-30 and 10-02 passed. The 09-29 failure was a different one, a docking
test raising `DockingRunnerError: The docking box encloses 0 receptor heavy atom(s)`; the later nightlies passed, and it was
not investigated here.

### Root cause, from the log of run 37108483592

The conda half of `environment.yml` solves `pytorch 2.5.1` (CPU), brought in through `pytorch-lightning`. The pip half
lists `admet-ai>=2.0.1,<2.1`, which requires `torch>=2.8.0`, so pip installs `torch 2.14.1` over it, together with the
CUDA libraries that wheel depends on. The twelve largest wheels alone downloaded about 2.9 GB: torch 555 MB, cuDNN 553,
cuBLAS 423, triton 248, NCCL 216, cuFFT 214, cuSOLVER 201, cuSPARSELt 170, cuSPARSE 146, NVRTC 90, NVSHMEM 60 and cuRAND 60.
Unpacked they are several times that, on a hosted runner.

### It is not only CI

A fresh `conda env create -f environment.yml` does the same. The maintainer's `dock2md` env has conda's `libtorch 2.5.1`
beside PyPI `torch 2.14.0`, fifteen `nvidia-*` packages, `cuda-toolkit`, `cuda-bindings`, `cuda-pathfinder` and `triton`:
`nvidia` 3.2 GB, `torch` 1.2 GB, `triton` 0.9 GB, 5.3 GB in all,
for the ADMET module, which runs on CPU here, and with two PyTorch builds in one environment. `dock2md-ci` escapes because
its conda solve gave `pytorch 2.10.0` (CPU): its `torch` directory is 98 MB.

A comment in `environment.yml` is wrong. Dated 2026-09-30, it says the extras added then were each dry-run first and that
"none replaces a conda-forge package (rdkit, numpy, scipy, pandas and torch stay as they are)". That held against the
environment it was checked in, which already had `pytorch 2.10.0`, and does not hold on a fresh solve. Not edited here.

### The candidate fix, measured by dry-run only

Adding `- pytorch>=2.8` to the conda section. `conda env create --dry-run` (conda 26.7.2, 2026-10-03, two minutes) solves
with exit 0 to `pytorch 2.10.0 cpu_mkl`, the build `dock2md-ci` already has, and pip's constraint is then already met. It
is not a one-package change. Compared with the solve of `environment.yml` as it is on `main`:

- moved: `libtorch` and `pytorch` 2.5.1 to 2.10.0, `mkl` 2024.2.2 to 2025.3.1, `libprotobuf` 5.28.3 to 6.33.5,
  `libabseil`, `tbb`, `mpmath` 1.4.1 to 1.3.0, and **`openff-nagl` and `openff-nagl-base` 0.5.5 to 0.6.1**;
- added: `fmt`, `optree`, `pybind11` (three packages), `onemkl-license`, `libblas`, `libcblas`, `liblapack`;
- not moved: `numpy` 2.4.6, `openmm` 8.5.2, `ambertools`, `rdkit`, `openff-toolkit` 0.18.1.

The NAGL move is why this is the owner's call: it changes what a fresh build of the OpenFF route contains. The two
environments in use already differ there (`dock2md` has 0.5.5, `dock2md-ci` 0.6.1), so the project tests one NAGL and runs
another today. Whether anything on the OpenFF route uses NAGL was not checked.

### Options

1. **Pin `pytorch>=2.8` in `environment.yml`** (recommended). Removes the duplicate for users and the disk failure; a fresh
   build becomes the combination CI already tests. To be shown before merging: the `tests-full` workflow dispatched on the
   branch (it runs on a hosted runner, unlike `tests.yml`) completes its conda setup, and the OpenFF tests pass.
2. **A disk-cleanup step in `tests-full.yml`.** Frees the runner and leaves the user-facing duplicate in place: a
   workaround of the defect, not a fix.
3. **Point pip at the CPU wheel index.** Still two PyTorch builds in one environment, and a new index to maintain.
4. **Drop `admet-ai` and `chemprop` from `environment.yml`.** They were added on 2026-09-30 so that their tests stop
   skipping in CI; dropping them brings the skips back.

### Not measured

A hosted build with the pin (no workflow was dispatched); the solve at another time (conda-forge moves); whether the
profile files are affected (`environment-core.yml`, `-docking.yml`, `-md-gromacs.yml` and `-md-openmm.yml` do not mention
`admet-ai`, `chemprop` or `torch`).

**Promotion.** To a DD when the owner chooses an option; option 1 would carry the dispatch evidence above.
Related: DD-159 (install profiles), DD-245 (conda-only PLIP and Open Babel, the same "pip must not replace a conda package"
rule), DN-021.


## DN-023 — The first macOS run: the fast suite passes on Apple Silicon bar five tests, none of which shows a package defect

**Status: PROMOTED TO `DD-509` (2026-11-30; originally recorded 2026-10-03).** All five original failures are now resolved (including spawn-safe fault injection across all four multiprocessing tests without skipping them and working PyMOL `3.2.0a0` wheels on `macos-15`), Stages 1–3 passed end-to-end on GitHub-hosted `macos-15` (run `46303630646`, `EV-BENCH-319`), and `docs/INSTALL.md`, `README.md`, and `pyproject.toml` now declare experimental Apple Silicon macOS and native Windows CLI support. Historical 2026-10-03 record preserved verbatim below.

### What was run

The manual workflow `tests-macos.yml` (run 37145288477) on a GitHub-hosted `macos-14` Mac (macOS 14.8.9, arm64, Python
3.12.14, conda 26.7.2): the declared `environment.yml` was built, `dock2md doctor` ran, and the fast suite
(`-m "not slow"`) ran. Before that, without a Mac: the conda half of `environment.yml` solves for `osx-arm64` and `osx-64`;
vina 1.2.5, smina, gromacs 2026.3, openmm 8.5.2, ambertools 24.8 and openbabel 3.1.1 exist for both; the pip half has
macOS wheels for both (nine of nine); and the source has no Linux-only system calls, hard-coded Linux paths or GNU-tool
shell-outs.

### What happened

The environment built in 1 min 20 s (OpenMM 8.5.2 as conda-forge's `khronos` build, `libtorch 2.13.0` as a CPU build). `doctor` found
every Python dependency, `obabel` and `acpype`, and reported `gmx`, `vina`, `smina`, `gnina` and `rbdock` missing, which is
right: the job installs no engine. The default multiprocessing start method is `spawn`. The suite finished in 4 min 53 s
with **5,585 passed, 5 failed, 39 skipped, 109 deselected**. The whole job took 6 min 37 s.

### The five failures

**One is a third-party package.** `test_figure_is_on_by_default_and_writes_overlay_png` fails with
`ImportError: dlopen(.../pymol/_cmd.cpython-312-darwin.so): Library not loaded: @rpath/libGLEW.2.1.dylib`, and the library
paths it tried begin with `/Users/Martin/.local/share/mamba/envs/pymol_312/`: conda-forge's macOS `pymol-open-source`
build has its builder's home directory baked into its library search path, and `libGLEW` is not found in this
environment. It affects only `validate-docking --figure`. Not investigated further: whether a `glew` pin or another build
fixes it is unknown.

**Four are tests that assume Linux, not product behaviour.**
`test_chunk_replay_after_crash_yields_every_candidate_exactly_once` and three tests in `test_run_engine_broken_pool.py`
(`..._reconstructs_and_resubmits_once`, `..._aborts_after_repeated_failures`,
`test_one_compound_timeout_does_not_affect_other_workers_or_the_coordinator`) inject their faults by replacing a
module-level worker function in the parent process, which workers inherit when forked and do not when spawned. The first
one's own assertion, "the crash genuinely happened -- not a vacuous pass", is what fails: its flag file is never
written. They also use `/bin/true`, which does not exist on macOS (`/usr/bin/true`), as a fake Vina.

### What this does and does not show

It shows that the declared environment installs and imports on a real Mac and that all but those tests pass. It does not
show that the parallel coordinator recovers from a crashed worker under `spawn`, because the tests that would show it
cannot run there; nor anything about the real engines, because none was installed.

### Not measured

Real Vina, smina and GROMACS on macOS (the `slow` tier); a GROMACS or OpenMM MD run; speed; Intel macOS (`macos-13`);
real parallel docking under `spawn`; whether AutoDock4, gnina and rDock exist for macOS (none is on conda-forge for Linux
either; `doctor` suggests `bioconda` for rDock, not checked). The macOS runner bills at about ten times the Linux rate on
a private repository, so this run cost roughly 70 billed minutes (seven job minutes at that rate; the billing page has the
true figure).

### Options

1. **Make the four tests honest on macOS.** Mark them as needing `fork` and skip them where the default is `spawn`, with
   the reason, and make the fake binary portable (`shutil.which("true")`). Cheap, but it loses coverage of the
   coordinator's recovery on macOS. Keeping it would mean a fault injection that survives `spawn`, which needs a design.
2. **Install the engines in the macOS job** (conda-forge vina, smina, gromacs 2026.3) and run the `slow` docking and
   GROMACS-preparation tests: the first evidence about real parallel docking under `spawn` and about GROMACS on macOS.
3. **The pymol failure:** try a `glew` pin or another `pymol-open-source` build in a throwaway environment, or skip the one
   test and document `--figure` as unavailable on macOS.
4. **Only after 1 to 3,** change `INSTALL.md` and the classifier to "macOS (Apple Silicon): experimental" and list the
   limits (no CUDA, no gnina).

**Promotion.** To a DD when macOS support is declared. Related: DN-022, DD-126 (the chunked pool), DD-058D (the
coordinator's recovery), DD-297 (case-insensitive drives).


---

## DN-024 — GROMACS and ACPYPE output never reaches the terminal: the audit's largest open noise surface is not a defect

**Date:** 2026-10-06. **Conclusion: do not implement.** Recorded because the question was open, prominent and expensive to re-ask, not because anything changed.

**The question.** The CLI log-surface audit measured 130 invocations and left one surface unmeasured, calling it "the largest open noise surface -- the one place a user's terminal could fill with thousands of GROMACS lines": whether Dock2MD swallows `gmx mdrun`'s per-step chatter. It could not be answered at the time because `gmx` was absent from the audit environment.

**Answered two ways, both negative.**

*By reading.* All 24 real `subprocess` call sites in `src/dock2md/` pass `capture_output=True` — counting non-comment `subprocess.<run|Popen|call|check_output|check_call>(` **call expressions**, which is the number this note means. Counting *references* as well (`subprocess.CompletedProcess` annotations, `except subprocess.TimeoutExpired`) gives roughly half as many again; a review arrived at about 36 that way and could not reproduce 24, so the definition is stated rather than left implicit. The substance is unaffected either way: there is no `Popen`, `os.system` or `check_call` anywhere, and the indirect wrappers (`solvation._run`, `docking_runner.run_bounded`, `ssh_backend`) capture too — `simulation_engine` (the `gmx mdrun`/`grompp` path), `preparation_engine`, `solvation`, `restraint_generation`, `trajectory_preparation`, `acpype_backend`, `cgenff_backend`, every docking runner. A 25th apparent match is the string `subprocess.run(timeout=...)` inside a comment in `workflow_config/loader.py`. No site re-emits a captured `stdout`/`stderr` at INFO either; on failure `simulation_engine` includes the last 3000 characters of each in the raised `SimulationError`, which is the right amount at the right moment.

*By running.* A real GROMACS 2026.3 apo run through the shipped-template pipeline — preparation, EM, NVT, NPT, production, analysis, manifest — printed **22 lines in total**, 12 on stdout and 10 on stderr, every one of them Dock2MD's own. GROMACS wrote **700 lines** into `sim/production.log` and a 1.9 MB trajectory in the same run. None of the 700 reached the terminal. Details in `EV-BENCH-243`.

**So there is nothing to fix,** and that is worth stating as plainly as the defects are: this is the strongest "what is genuinely good" result the audit produced. A 10 ns production run writes a far larger log than this 10 ps probe and still shows the user nothing from it.

**Two smaller things the probe did surface, neither fixed here.** Both live in `md_run_orchestrator.py`, which `CLAUDE.md` section 5 freezes, and neither is worth an infrastructure exception on its own:

1. MDAnalysis's own `WARNING: netCDF4 is not available. Writing AMBER ncdf files will be slow.` reaches the user. It is a `WARNING`, so DD-068's `MDAnalysis -> WARNING` suppression lets it through by design, and `--quiet` keeps it (DD-338) — correctly, since `--quiet` keeps warnings. But Dock2MD does not write AMBER ncdf files, so the warning cannot be acted on and is pure noise. It is also now the *only* stderr line of a quiet run, which makes it look important. This is DD-333's shape: a third-party library's own logging, suppressible at the boundary where that library is used.
2. The run's citation line is emitted through the logger, to stderr (`md_run_orchestrator.py:955`). DD-334 settled the opposite for `interactions` and `screen` the same day — one notice, one channel, stdout, because it is report content rather than progress. The MD path is not duplicated, so it is a consistency gap rather than a defect, but it means the same notice arrives on different streams depending on which command produced it.

**Promotion.** To a DD if either item is fixed, which needs the owner's sign-off on touching `md_run_orchestrator.py`. Related: DD-333 (the PLIP equivalent, fixed at the call boundary), DD-334 (the citation channel), DD-338 (`--quiet` for `md run`), DD-068 (the MD workflow's own third-party suppression), `EV-BENCH-243`.

**Addendum (2026-10-06) — both items are now fixed, and the claim was extended to OpenMM.** The owner signed off on the `md_run_orchestrator.py` exception and asked for the work, so this note is promoted as it said it would be: item 1 is **DD-342** and needed no frozen file after all (the filter belongs where logging is configured, not beside DD-068's lines, which would have been too late and on the wrong logger), item 2 is **DD-343** (the one frozen-file edit; the notice goes to stdout and deliberately survives `--quiet`). Measured effect on a real GROMACS run: `--quiet` stderr 1 -> 0 lines.

The note's claim had been established for GROMACS only. A real OpenMM 8.5.2 run of the same probe (CPU platform; 10 stdout and 14 stderr lines, 10 and 5 under `--quiet`) **confirms it for the probed case, with one qualification**. The probe was a single-chain *apo* run, so ligand parametrization — where `openmmforcefields` and OpenFF would speak — never ran; a complex OpenMM run was not measured. On that probe nothing from OpenMM itself, `openmmforcefields` or OpenFF reached the terminal: every line was Dock2MD's own or MDAnalysis's. What does not hold is the stronger reading, "the only third-party line is the netCDF4 one": two further MDAnalysis warnings reached the user from the analysis stage, and survive `--quiet`. That is `DN-025`. `EV-BENCH-244`.


## DN-025 — Two MDAnalysis warnings reach every OpenMM run's stderr; one is harmless only for OpenMM's own `system.pdb`, so suppressing it globally is not obviously safe

**Date:** 2026-10-06. **Conclusion: not fixed here; the options are recorded.** Found while measuring OpenMM's log surface for DN-024, filed instead of folded into DD-342 (`CLAUDE.md` section 0, rule 1: a defect found while doing other work is root-caused and recorded, not routed around).

**What is printed.** On the probed OpenMM `md run` (single-chain apo, CPU platform), during the analysis stage, on stderr and unchanged by `--quiet` (four lines, two warnings). The resid warning should appear on every OpenMM run, since every analysis reads the same `system.pdb`; the DCD warning only where an analysis reads the raw `.dcd`, which `openmm_trajectory_preparation.py` replaces with a re-imaged `.xtc` whenever there is more than one chain or a ligand — so on single-chain apo runs, not on complex runs. Neither of those two statements about other run shapes was measured; the probe was apo.

```
.../MDAnalysis/topology/PDBParser.py:309: UserWarning: PDB file is missing resid information.  Defaulted to '1'
.../MDAnalysis/coordinates/DCD.py:171: DeprecationWarning: DCDReader currently makes independent timesteps by copying self.ts while other readers update self.ts inplace. This behavior will be changed in 3.0 ...
```

GROMACS runs print neither (its trajectory is XTC and its structure a `.gro`/`.tpr`). Both are `warnings`-module warnings, so DD-342's logging filter does not reach them, and both carry the install path of a third-party package.

**Why they appear.**

- *Resid.* OpenMM writes `system.pdb` with solvent numbering that overflows the legacy 4-character field, and MDAnalysis warns. `openmm_backend.py` documents this as harmless — "DD-124's verification found protein and ligand residue identities correct and unique" — and `openmm_trajectory_preparation.py` already suppresses it with `warnings.filterwarnings("ignore", message="PDB file is missing resid information")` in two places (a third ignores every warning). The analysis stage opens the same file again through its own `mda.Universe(structure_path, trajectory_path)` calls (`structural_analysis.py:90`, `dynamics_analysis.py:75/80`, `ligand_dynamics.py:85/94`, `water_analysis.py:113`, `dssp_analysis.py:65`, `clustering_analysis.py:112/199`, `trajectory_interactions.py:344`), where nothing suppresses it. So the suppression exists, was judged safe, and covers some of the places that read the file and not the rest.
- *DCD.* The same `Universe(structure, trajectory)` calls read the OpenMM `.dcd`, and MDAnalysis announces a behaviour change in 3.0 to anyone who does. Dock2MD does not depend on either behaviour; nothing a user can do.

**Why this is not a one-line fix like DD-342.** The resid warning is harmless **only for what the claim was verified on, and that is narrower than this note first said.** DD-124 verified the *protein and ligand* residues of a Dock2MD-written `system.pdb` (and an independent review confirmed it for them); it did not verify the *waters*, and on the probe's own file they are not fine — see `DN-027`. A user's own PDB reaching an MDAnalysis call: if it genuinely lacks resids, every residue defaults to 1, and a per-residue analysis such as RMSF is then wrong without any indication. A process-wide `filterwarnings` installed in `main()` — the DD-342 shape — would hide that case too. The DCD warning has no such hazard.

**Options, for the owner.**

1. *Filter the DCD deprecation globally and scope the resid suppression to the OpenMM analysis path.* Safe; but "the OpenMM analysis path" is the `AnalysisEngine` call site, which is not a small change and is near frozen files.
2. *Filter both globally by message.* One small edit, same shape as DD-342, and accepts the hazard above. Defensible only if every `mda.Universe` a Dock2MD command opens is on a Dock2MD-written file, which has not been audited — and `DN-027` now shows the warning is *not* harmless for a water site even on a Dock2MD-written file, so this option would silence the one signal that points at that defect. Not recommended until `DN-027` is resolved.
3. *Leave it.* The warnings are accurate, if unactionable; the cost is four lines per OpenMM run.

Recommendation: option 1's DCD half now (no hazard), and the resid half **not** until `DN-027` is resolved — the warning is currently the only visible sign of it. Not decided here.

**Owner decision (2026-10-07).** The DCD warning may be scoped; the resid warning stays until `DN-027` is resolved. The DCD half is **DD-345** (a text-and-category `warnings` filter in the installer DD-342 added, no frozen file). The resid half is open by decision, and DD-345's tests pin that it is still shown.

**Promotion.** The DCD half is promoted (DD-345); the resid half waits on `DN-027`. Related: DN-024, DD-342, DD-345, DD-124 (the OpenMM trajectory analysis whose verification the harmlessness claim rests on), DD-068, `EV-BENCH-244`.


## DN-026 — `protocol.seed` does not make a GROMACS run reproducible: `ld-seed` is never set, so the stochastic coupling is reseeded on every run, and two documents say otherwise

**Date:** 2026-10-07. **Conclusion: not fixed here; filed.** Found by an independent review of PR #353 while checking why two runs of identical code and configuration differ (`EV-BENCH-244`), which corrected this entry's first, wrong explanation. `mdp_generator.py` is frozen by MD Protocol v1 (`CLAUDE.md` section 5), so this is a note for the owner, not an edit.

**What was measured.** Two GROMACS runs, identical code, identical config, `seed: 42` (`/home/mushakibbb/dock2md-logaudit/gmx_probe_2026-10-06/run_output_ctrl_a` and `_ctrl_b`): every analysis CSV differs, and so do the energies and pressures in the manifest. NVT's `gen-seed` is 42 in both, so the velocity generator is *not* the source. The EM stage's `gen-seed` differs (`1342162911` against `-548493830`) but EM generates no velocities (`gen-vel: no`). What does differ is **`ld-seed`**, `-1883377677` against `-84709409` in the two NVT logs (the production logs differ too).

**Why.** `ld-seed` is `-1` by default, which GROMACS replaces with a fresh random seed each run. Nothing in `src/` sets it (`git grep ld-seed -- src` is empty) and the manifest records `gen-vel`, `gen-seed` and `gen-temp` but not `ld-seed` (`md_provenance_capture.py`). The coupling the shipped templates use, v-rescale and c-rescale, is stochastic; that the changing `ld-seed` is *what* drives the divergence is inferred from the two logs and from how GROMACS uses it, **not isolated by an experiment** (no run with `ld-seed` pinned was made).

**What is false as written.**

- `mdp_generator.py:364-370` says a declared seed makes "NVT's velocity generation -- the only stochastic step this pipeline introduces at the .mdp level -- reproducible across runs". The velocity generation is; it is not the only stochastic step.
- `docs/USAGE.md:3074` says generated replica seeds are "distinct by construction — two replicas sharing a seed would run identical trajectories while being reported as independent samples". Replicas with *different* `gen-seed` values are already independent through `ld-seed` anyway, so the sentence's reassurance holds; but the converse it implies, that a shared seed gives identical trajectories, does not.

Neither changes a result. They change what a reader is entitled to believe about "same seed, same run".

**Not established.** Whether pinning `ld-seed` would make a run reproducible: multi-threaded GROMACS in mixed precision is not bitwise reproducible in general, so it may not, and that was not tested. Whether this matters for any shipped claim: the corpus runs are replicated (DD-139), which is the correct response to run-to-run variation, and nothing here suggests they are wrong.

**Options.** (1) Correct the two statements and leave behaviour as is. (2) Also record `ld-seed` in the manifest, so the run at least discloses what the coupling used (it is in the `.log` already). (3) Derive `ld-seed` from `protocol.seed` — a change to a frozen protocol, to be weighed against DD-063B's own "given the same seed, not always identical output" invariant, which already concedes the point. Not decided here.

**Owner decision (2026-10-07):** documentation correction and `ld-seed` provenance, **no behaviour change** — options (1) and (2); option (3), deriving `ld-seed` from the seed, was not chosen. Implemented as **DD-347**. The value actually drawn is still not captured (it needs the frozen `simulation_engine.py` call site), and whether pinning `ld-seed` would make a run reproducible is still untested.

**Promotion.** Promoted: DD-347. Related: `EV-BENCH-244`, DD-063B, DD-139, DD-326, DD-347.


## DN-027 — OpenMM's `system.pdb` gives every overflowing water the same resid, so MDAnalysis sees thousands of waters as one residue, and `water_analysis` identifies a water by resid

**Date:** 2026-10-07. **Conclusion: not fixed here; filed, effect on results unverified.** Found by an independent review of PR #353, then reproduced here. It is the other half of `DN-025`: the warning that note discusses is MDAnalysis announcing exactly this.

**What was measured.** On the OpenMM probe's own `prep/system.pdb` (`openmm_probe_2026-10-06/run_output/prep/system.pdb`), loaded with MDAnalysis 2.10.0: **48,669 water atoms in 10,000 water "residues" carrying only 9,833 distinct resids, and the largest "residue" holds 18,672 atoms (about 6,200 waters) under resid 1.** The 163 protein residues are fine (163 distinct resids). OpenMM writes solvent numbering in hybrid-36 once it overflows the PDB field, MDAnalysis cannot read that as a resid, defaults to 1, and merges.

**Why it matters.** `water_analysis.py` (DD-224) follows a structured water site and counts exchanges by `occupant_resid`, taken from `waters[i].resid` (line 187), and it refuses a reference water that matches more than one residue (lines 134-138). A water whose resid collapsed to 1 is indistinguishable, by that identity, from every other collapsed water. DD-124's verification, which `openmm_backend.py:68-72` cites as showing the warning harmless, checked **protein and ligand** identities and says so; it did not cover waters, and `DN-025` first repeated that claim as if it did.

**Follow-up measurement (2026-10-07), running the real `WaterSiteAnalyzer` on the probe's own `system.pdb` and `production.dcd`** (10 frames; the script is off-repo, in the job's scratch). **6,558 of the 16,223 water oxygens (40%) share a resid with another water**, not only resid 1: the overflow wraps repeatedly. Two reference waters, each the water nearest the protein surface, one with a shared resid and one with a unique one, against a ground truth that identifies waters by atom index:

- *Unique-resid reference:* `distinct_occupants` 4 and `exchange_events` 7 with an explicit anchor, identical to the atom-index truth. Fine.
- *Shared-resid reference, explicit 3-atom anchor:* matches the truth, but that site did not exchange in 10 frames (1 occupant, 0 exchanges), so it does **not** test the undercount. **The undercount is established by reading `distinct_occupants`/`exchange_events` (keyed on resid), not by this run.**
- *Shared-resid reference, default anchoring:* **`anchor_atom_count` 98 against 3 to 7, `site_occupancy_fraction` 0.00 against a truth of 1.00, `distinct_occupants` 0, and no refusal.** The default anchor is built from `resid <ref> and (water oxygen)`; with a shared resid that is thousands of waters, so the "site" is 98 protein atoms spread around the system and is never occupied. This is a silent wrong answer, demonstrated.

**Not reachable today, which bounds the harm.** Two independent things stop a user hitting it: `analysis.water_site` cannot be configured through YAML at all (`DN-028`), and `water_site` builds its trajectory from the run's production `.tpr` and `.xtc` through `gmx` (`analysis_engine.py:457-463`), which an OpenMM run does not produce — so an OpenMM water-site analysis would fail loudly even once `DN-028` is fixed. The second is read from the code, not run. So this is a latent hazard rather than a live one, and it becomes live if either door is opened. **Not established:** whether the GROMACS path is unaffected (inferred: it prints no such warning and uses `.gro`/`.tpr` numbering; not checked), and larger systems collapse more waters than this small probe.

**Audit (2026-10-07), as the owner asked ("audit first").**

- *Other `resid`-keyed uses.* Every other analysis that reads resids keys on **protein** residues: `dssp_analysis.py:70` and `dynamics_analysis.py:95` take `resids` of selected `CA`/protein atoms, `structural_analysis.py:219` those of its protein selection, and `trajectory_interactions.py:200` the residues of `protein_selection`. The protein resids on the probe are all distinct (163 of 163) and DD-124 verified protein and ligand identities, so none of them reads a collapsed water. **`water_site` is the only consumer of a water's resid.**
- *How early it starts.* The collapse is not a large-system effect. It begins once solvent numbering passes about 10,000 residues, which almost any solvated system does: the probe is a 163-residue protein in a 1.0 nm box and already has 16,223 waters. Expect it on essentially every OpenMM run; only the visibility differs.
- *GROMACS.* The water-site path reads `water_whole.gro` (`trajectory_preparation.py:476-580`). On the GROMACS probe's solvated system all 14,995 water resids are unique (15,164 residues, maximum resid 15,164). The `.gro` residue field is five digits and wraps past 99,999 residues, so a much larger system could collide too; that is read from the format, not tested.
- *Conclusion.* The hazard is confined to one capability, `water_site`, which today is unreachable from YAML (`DN-028`) and, once reachable, would be refused for OpenMM if `DN-028`'s recommended refusal is adopted. With that refusal there is **no live path** from this defect to a wrong reported number on OpenMM. The warning's remaining value is as a signal for a *future* resid-keyed water analysis, which is a judgment for the owner, not a measured need.

**Options (the audit, option 1 of the first version of this note, is done).** (2) Renumber solvent when writing `system.pdb` so no resid overflows — a change to OpenMM preparation, to be weighed against DD-124. (3) Refuse a water-site analysis on an OpenMM system whose solvent overflowed, instead of computing it. Until one is chosen, **do not suppress the warning** (`DN-025`).

**Promotion.** The audit is done. Option (3) is subsumed by `DN-028`'s recommended refusal (broader: it refuses `water_site` for every OpenMM run, because OpenMM writes no `.tpr`/`.xtc` at all). What remains for the owner is whether (2) is worth doing at all once nothing reachable depends on water resids, and whether the resid warning (`DN-025`, `DD-345`) should then stay. Related: `DN-025`, `DN-028`, DD-124, DD-224, DD-345, `EV-BENCH-244`.


## DN-028 — The `water_site` capability (DD-224) cannot be enabled from YAML: its config block is parsed and used but rejected as an unknown key, and the error that asks for it contradicts the one that rejects it

**Date:** 2026-10-07. **Conclusion: not fixed here; filed with a recommended fix.** Found while auditing `DN-027`. The same drift as the `CONFIG_KINDS` follow-up to DD-336: a list of accepted keys that stopped matching the parser it guards.

**What is measured.** Through `python -m dock2md validate-config`, on the GROMACS and the OpenMM probe configs alike:

- `capabilities: [..., water_site]` with **no** block: `Capability 'water_site' needs 'analysis.water_site.reference' ... Expected: analysis.water_site: {reference: "resname HOH and resid 900"}`.
- The same config **with exactly that block**: `Unknown key(s) ['water_site'] in 'analysis' section. Expected one of: ['capabilities', 'expected_interactions']`.

So the first error names a block the second refuses; there is no YAML a user can write that loads. `analysis.water_site` is read by the loader (`md_workflow_config.py:1826-1835`), carried on the config (`:713-715`) and passed to the analysis engine by `md_run_orchestrator.py:862-864`; only `_ANALYSIS_KEYS` (`:325`, from DD-069, `{"capabilities", "expected_interactions"}`) was never extended when DD-224's parser was recovered (`6002402`).

**Why the tests did not notice.** `tests/unit/test_dd224_water_site.py::test_water_site_without_a_reference_is_refused_at_config_read_time` (line 217) asserts that the *source text* contains `analysis.water_site.reference`; it never loads a YAML. The engine tests build the configuration object directly. Nothing exercises the path from a file to the capability.

**What this does and does not mean.** The analysis code itself was exercised through the engine (DD-224's own tests and `DN-027`'s run of the analyzer), so this is a gap in reachability, not evidence that the analysis is broken; whether it works end to end from a real GROMACS run was **not** tested. It is the second defect found in this capability's wiring in the same week: `DD-344` (merged separately, #354/#355) found that `AnalysisEngine.run` computed `water_site` and returned `None` for it, and records that no test calls `run` with the capability requested. Between them, the YAML path (this note) and the in-memory result (`DD-344`) had never been exercised end to end, which is a stronger reason than either alone to run it once for real before relying on it. It also bounds `DN-027`: a latent hazard there, not a live one.

**Recommended fix (not applied; it changes the public YAML vocabulary, which `CLAUDE.md` section 3 puts in Lane 3, "schemas ... scientific behavior", rather than the ordinary-code lane).** Add `water_site` to `_ANALYSIS_KEYS` and refuse it at config read for `engine: openmm` — the capability needs a production `.tpr`/`.xtc` that OpenMM does not write, so it would otherwise fail late and obscurely, which is the DD-322 case for refusing at read time. A test that loads a real YAML for both outcomes, replacing the source-grep. Order with `DN-027`: opening this door makes `DN-027` live for GROMACS only if the GROMACS path shares the resid problem, which is unchecked.

**Owner decision (2026-10-07):** approve the configuration fix and the explicit OpenMM refusal. Implemented as **DD-346**, as recommended above: the key accepted with a validated block, one shared GROMACS-only set, OpenMM refused at read time. Still open: a real end-to-end `water_site` run, and documenting the block in `docs/USAGE.md`.

**Promotion.** Promoted: DD-346. Related: `DN-027`, DD-224, DD-344, DD-346, DD-069, DD-336 (the `CONFIG_KINDS` drift), DD-322, `EV-BENCH-244`.

**Promotion.** To a DD when the owner approves the vocabulary change. Related: `DN-027`, DD-224, DD-069, DD-336 (the `CONFIG_KINDS` drift), DD-322, `EV-BENCH-244`.

**Update (2026-12-27):** Both remaining open items under **DD-346** are now closed: (1) a real end-to-end GROMACS 2026.3 integration test (`tests/integration/test_dd346_water_site_real.py`) exercises the full YAML → `run_md_workflow` → `prepare_water_trajectory` → `WaterSiteAnalyzer` → `water_site.csv` / `report.md` / `run_manifest.json` path (covering both explicit `site_atoms` and default protein auto-anchoring, plus fixing two non-frozen omissions surfaced during live execution: `analysis_report.py` now renders `result.water_site`, and `water_analysis.py` now calls `dependency_tracking.record_use("mdanalysis", ...)` per DD-172/DD-173); (2) `analysis.water_site` (`reference`, `site_atoms`, `cutoff_nm`), its GROMACS-only / OpenMM refusal behavior, and its outputs are now documented in `docs/USAGE.md` (with a pointer in `Dock2MD Command Reference.md`).

---

## DN-029 — Backbone φ/ψ analysis is not added before submission

**Date:** 2026-10-07. **Conclusion: do not implement now.** Raised by an outside review of the MD analysis layer that listed "no φ/ψ classification" as a gap. Confirmed against `main`: there is no Ramachandran or φ/ψ code under `src/`.

**Why not.** A φ/ψ distribution answers "did the protein's backbone stay physical", and `dssp` (DD-100 slice 4, default-on) and `rmsf` already answer the part of that question a docking-to-MD user asks: did the fold hold, and where did it move. The archived runs are 1.0 ns from a crystal structure under a standard force field, and a Ramachandran plot of that is the force field's plot. It would add a figure, not a finding. It is also the lowest item in the owner's priority order (`CLAUDE.md` section 7: scientific capabilities last), and it is not what the review called blocking.

**What it would cost if wanted.** Little: the pinned MDAnalysis ships a Ramachandran analysis, it needs no ligand, and it would be one more opt-in capability beside `clustering`. That is the reason to record this rather than leave it implied: the refusal is about priority and about not adding an output nobody has asked a question of, not about difficulty.

**Promotion.** To a DD if a reviewer or a user asks for it by name, or if a system enters the corpus whose question is backbone conformation (a loop-modelled receptor, as DN-019 defers for VAL-010, would be one). Related: DD-100, DD-101 (ligand dihedrals, a different and harder problem), DN-019.

---

## DN-030 — The package does not compute significance tests on MD observables

**Date:** 2026-10-07. **Conclusion: do not implement in the package.** The same review listed "no statistical tests / p-values" for MD analysis. Confirmed: `scipy.stats` is used under `src/` only by `redocking_validation.py`, and no module aggregates across replicas.

**Why not.** A p-value needs a pre-stated contrast: which runs, which observable, which test, decided before the data. `md run` analyses one trajectory and cannot know that. A general "compare these runs" command would hand users a test with the contrast chosen after the fact, which is the practice the benchmark specification and DD-197 were written to keep out of this project. The package's job is to report each run's observables with their provenance; the comparison belongs to the study that owns the hypothesis.

**What is actually missing is narrower, and it is not a p-value.** The DD-151 campaign produced 5 v1 and 5 v2 runs on each of five systems and nothing reads them together (DN-019). The honest gap is a per-observable summary across replicas (mean, spread, and the per-replica values), computed by the DD-151 evaluation against endpoints fixed in advance. That is an evaluation script under `experiments/` or `benchmark/`, with its own design and the owner's go-ahead, not an `analysis` capability.

**Promotion.** To a DD when DD-151's evaluation is designed; the replica summary is specified there. A general statistics capability in `analysis_engine.py` should stay rejected unless users report needing it and can say what contrast they would pre-state. Related: DD-151, DD-157, DD-197, DN-019, `docs/BENCHMARK_EVALUATION_SPEC.md`.

---

## DN-031 — MM/GBSA stays a refused capability

**Date:** 2026-10-07. **Conclusion: do not implement.** The review listed "no MM/GBSA" as a gap. This is a recurrence of a boundary DD-068 already drew: `mmpbsa` is in `_DEFERRED_CAPABILITIES` and requesting it raises a clear error. Nothing changed; this note records that the question was asked again and answered the same way.

**Why not.** Three reasons, in order of weight. An end-point free energy from a single 1 ns trajectory per system is not a number this project could defend, and shipping it would put the weakest quantity in the package beside results that were each checked through real runs. It would add `gmx_MMPBSA` and AmberTools' energy programs as a dependency chain to an environment whose size has already broken the nightly once (DN-022, DD-317). And the provenance work already found that `gmx_MMPBSA` returns wrong numbers rather than an error on a trajectory whose periodic boundaries were not removed (`md_provenance_capture.py`, `run_manifest.py`), so a correct integration is more than a subprocess call.

**What the package does instead.** The manifest states the production trajectory's periodic-boundary state (raw `mdrun` output, no post-processing) and warns that a consumer cannot detect that from the file, which is what a user running an end-point method themselves needs to know first. And it refuses the capability by name rather than ignoring it.

**Promotion.** To a DD if the corpus gains replicated runs long enough to make the estimate defensible *and* a user asks. A documented hand-off ("these files are what `gmx_MMPBSA` needs") is a docs change and can be made without one. Related: DD-068, DD-100, DN-022.

---

## DN-032 — DD-348's VAL-010 numbers, classified: the comparison readings survive the bridged chain gaps, the absolute values are not citable as VAL-010 observables, and dropping VAL-010 changes no reading of DD-157's rule

**Date:** 2026-10-08. **Status: RECORDED. No code, no recomputation, no frozen file edited.** The follow-up DN-019 could not do, because when it was written DD-151 had no VAL-010 numbers. DD-348 and `EV-BENCH-247` now give 50 of them, and DD-311's "Not done" list still says "DD-151's VAL-010 absolute values (as opposed to v1-minus-v2 differences) have not been re-checked for dependence on the gaps". This note sorts every VAL-010 number in the tracked ledgers, the corpus file and the manuscript repository into *difference* (both arms carry the same bridged loops, so the artefact cancels to first order) and *absolute* (a property of runs that all carry it), and says what may be cited.

### The facts, re-measured for this note

Read-only on the archived run directories under `/home/mushakibbb/Gromacs/claude/experiments/VAL-010_4EY7/`. The eight that also sit on the D: tree have byte-identical `prep/system.top` and `analysis/trajectory/whole.xtc` there (md5 compared), so the comparator, which read them from D:, saw the same files.

- **All eleven VAL-010 GROMACS run directories carry the two bridged bonds**: `run_output_v1`, v1 replicas 02 to 05, v2 replicas 01 to 05 and the failed `v2_dd151_replica_01_retry1`. In every `prep/system.top` the protein's `[ bonds ]` contains PRO 258 C to ASN 265 N (atoms 3846-3848) and ASP 494 C to PRO 498 N (atoms 7407-7409); in every `prep/system.gro` those distances are 0.711 and 0.405 nm. Ten of the eleven are in DD-348's arms; the retry is not in the manifest and has no production.
- **The bonds are not stretched in production.** Over the 101 production frames of each of the ten scored runs the two C-N distances stay at 0.126 to 0.144 nm, with the same range in both arms (b0 is 0.1335 nm). What the trajectories carry is two loops closed by a covalent bond that does not exist in the protein, not a strained bond. The strain (68.3 and 15.1 MJ/mol of harmonic bond energy at step 0, DD-154 addendum) is released during minimisation; DN-019 measured that v2's restrained `minimize` leaves it slightly larger (0.148 and 0.141 nm) and that this is gone by the end of `solvent_relax`.
- **Where the gaps are relative to what DD-348 measures.** On the reference the comparator uses (`prep/system.gro`), the nearest heavy atom of residues 258 to 265 is 2.45 nm from donepezil's heavy atoms and of 494 to 498 is 2.78 nm. The pocket the primary endpoint superposes on (residues with a heavy atom within 0.8 nm of the ligand, `validation/dd151_comparator.py:60,194-198`) has 54 residues, numbered 72 to 451, none in 254 to 270 or 490 to 502. The gap residues are therefore in neither the fitting set nor the measured group of the primary endpoint. They are in the fitting set of the whole-protein C-alpha sensitivity.
- **The other four systems have no bridged gap.** In `prep/system.gro` of all 40 of their scored runs, no consecutive protein residues have a C-N distance above 0.2 nm. This agrees with DD-311's corpus scan (only VAL-010 and VAL-011 inputs have gaps).

### What the gaps imply for each kind of observable

Ligand pose and RMSD to the crystal pose, pocket-fit: the closed loops can only act through the protein's global response, 2.4 nm or more from the ligand. Expected weak; not measured. Ligand contacts (PLIP occupancy): the same, and the same expectation. Protein RMSD, RMSF, radius of gyration, PCA and DCCM over the whole protein: computed on a structure with two non-native loop closures, and RMSF of the residues flanking each gap is directly constrained by the extra bond. The size is unmeasured, which is why `corpus.yaml` (VAL-010 note), `docs/MD_VALIDATION_EVIDENCE.md` and DN-019 already bar citing them. Energies: any absolute potential energy from these runs belongs to a non-native topology and is comparable only with runs of the same topology; no VAL-010 energy is cited anywhere. Density and temperature: bulk properties of about 104,000 atoms, measured after the strain is gone.

### Every VAL-010 number, classified

| Number | Where | Kind | Status |
|---|---|---|---|
| Per-run primary medians: v1 0.206, 0.183, 0.275, 0.248, 0.100; v2 0.104, 0.195, 0.150, 0.143, 0.085 nm | DD-348 addendum table; `EV-BENCH-247` (EVIDENCE_LEDGER_part4.md:1787); `experiments/dd151_v1_v2_evaluation.json` | absolute, ligand-local, pocket fit | not citable as a VAL-010 observable on its own; usable inside the DD-151 comparison |
| Arm medians 0.206 and 0.143 nm, SDs 0.068 and 0.043 nm | same | absolute (statistics of absolute values) | as above |
| Median difference -0.063 nm, SD ratio 0.63, reading "not shown" | DD-348 table; EV-BENCH-247:1787; JSON `per_system.VAL-010.primary` | difference | citable; the gaps cancel to first order |
| Seed-paired v2 minus v1: -0.079, -0.081, -0.097, +0.043 nm | EV-BENCH-247:1790; DD-348 ("eleven of twelve pairs") | difference | the gaps cancel; but see "pairing" below |
| Whole-protein C-alpha sensitivity: "readings the same" (JSON: -0.064 nm, ratio 0.66) | EV-BENCH-247:1791; JSON `primary_all_ca_fit` | difference, fitting set includes the closed loops | the reading is citable; the absolute values behind it are the most gap-exposed numbers in the evaluation |
| PHE295 occupancy per run: 1.00, 1.00, 0.99, 1.00, 0.74; 1.00, 0.99, 0.86, 0.01, 0.97 | EV-BENCH-247:1792; DD-348 addendum | absolute, PLIP-derived | not citable as a VAL-010 observable; arm-level comparison confounded by DD-221 (below) |
| TYR337 occupancy per run: 1.00, 1.00, 0.88, 1.00, 0.35; 0.18, 0.66, 0.16, 0.46, 0.43, and "v2's occupancy lower throughout" | same | absolute, and a between-arm level comparison | not citable: DD-221 confound, and scored as the wrong interaction type (below) |
| Occupancy SDs 0.114 and 0.426 (PHE295), 0.284 and 0.211 (TYR337); TYR337 "moves less" | DD-348 addendum; EV-BENCH-247:1792; `docs/USAGE.md:3159` | difference of within-arm spreads | gaps cancel; DD-221 reaches it only indirectly; the TYR337 type caveat applies |
| Density drift arm medians 0.394 and 0.252 kg/m^3; ratio 0.64; temperature offset under 0.2 K | EV-BENCH-247:1793; DD-348 addendum | each a within-run difference, then compared across arms | gap dependence expected negligible (bulk, after the strain is released); citable inside the comparison |
| "100 percent for ... VAL-010 in one archived run" | DD-348 "What is and is not pre-specified" | absolute, one v1 run | already classified in DN-019 (first row) |
| 0.711, 0.405, 0.135 nm; 2.3 to 3.1 nm; 5.184 ns/day; 1.0 ns | `validation/corpus.yaml` VAL-010 note and `evidence` | describe the gap, or process | not observables of the system; unaffected |
| Counts only (14 systems, 12 validated) | `docs/PROJECT_STATUS.md:22,38,138` | no VAL-010 measurement | nothing to classify |
| `EV-BENCH-232` (Open Babel builds, differences of 0), `EV-LIMIT-048` (schema) | evidence ledger | difference on the same frames; not an observable | unaffected (DN-019) |

### Two confounds that are not the gaps, and reach VAL-010 alone

Neither is new; both are recorded elsewhere and are not repeated in DD-348 or `EV-BENCH-247`, which is why they belong beside the classification.

**The v2 arm ran on a different host with a different PLIP (DD-221).** Re-read from each run's `run_manifest.json`: all five VAL-010 v1 runs report `plip 3.0.0`, `openbabel 3.2.1` on WSL; all five v2 runs report `plip 3.0.1`, no Open Babel version, on the md-runner VM (`Linux-6.1.0-52-cloud-amd64`). DD-221 bounds it: the primary and mechanistic endpoints are not PLIP-derived; a between-arm *level* comparison of VAL-010 occupancy is confounded; within-arm spreads are not confounded by it directly. DD-348's sentence "with v2's occupancy lower throughout (0.16 to 0.66 against 0.35 to 1.00)" is exactly the level comparison DD-221 says not to make for this system. Machine and protocol also change together for VAL-010's primary and mechanistic endpoints (same GROMACS 2026.3 in both manifests); that is not known to matter and was not examined.

**TYR337 is scored as `hydrogen_bond`, the type the corpus rejected.** The campaign manifest (`experiments/dd151_v1_v2_experiment_manifest.yaml:116`) names "TYR337 hydrogen_bond", taken from `run_output_v1`. `corpus.yaml` replaced that on 2026-08-18 with PDBe's annotation, which reports TYR337 as hydrophobic and cation-pi and specifically not a hydrogen bond, and records it as `pi_cation`. DD-348 used the manifest's types, as it said it would. So the TYR337 row measures a contact the corpus's independent source says is not the known one, and the one contact "that moves less" under v2 (repeated in `docs/USAGE.md:3159`) is that row. DD-348 already notes that both VAL-010 contacts were picked from a v1 run and favour v1 by construction; this is a second and separate reason.

**Pairing.** "Seed-paired" means the same `protocol.seed`. DN-026 records that the seed does not set GROMACS's `ld-seed`, so it does not make two runs share their stochastic history, and for VAL-010 the paired runs also ran on different machines. The paired differences are still differences, and the gaps still cancel in them; the pairing adds less than the word suggests. This applies to all five systems and is noted here only because the VAL-010 pairs are in the table above.

### Recommendation

1. **Do not recompute DD-348 without VAL-010.** VAL-010 reads "not shown" on all three endpoints, so it contributes to no "supports" and no "worse" count. Derived from the published table and not re-run: without it the primary is one supports (VAL-004), one worse (VAL-013), two not shown; the spread is lower under v2 in three of four, one-sided sign test p = 5/16 = 0.31 (0.19 with VAL-010); no system clearly improves on the mechanistic endpoint. DD-157's adoption condition is not met either way and its rejection branch still applies to VAL-013 alone. A recomputation would reproduce this arithmetic and add a second, post-hoc version of a frozen evaluation. If a sentence without VAL-010 is ever wanted, these derived numbers are it, labelled as derived.
2. **Treat the absolute VAL-010 numbers in DD-348 and `EV-BENCH-247` as not citable as observables of acetylcholinesterase with donepezil.** They are valid as inputs to the v1-versus-v2 comparison, where the artefact is common to both arms. Outside it, the ligand RMSD values carry the unmeasured gap effect (expected weak) and the occupancies carry the gap effect, the DD-221 instrument difference and, for TYR337, the wrong interaction type. Lifting this needs DN-019's trigger: loop-modelled replicas against the bridged runs with a threshold fixed before looking.
3. **The difference-type VAL-010 numbers stand** with three caveats stated where they are used: the gaps cancel to first order only (a protocol-by-artefact interaction in how the closed loops relax was measured as closed by the second v2 stage, not shown to be zero); the secondary-endpoint differences carry DD-221; the TYR337 verdict carries the interaction-type caveat. The `USAGE.md` sentence naming TYR337 as the exception is accurate to the evaluation and would be more honest with that caveat; no edit is made here.
4. **No ledger entry is edited.** DD-348 and `EV-BENCH-247` are records of what was computed and stay as written; this note is the qualification. DD-311's open item on "DD-151's VAL-010 absolute values" is answered here. No VAL-010 run can be re-made on `main` as it was: DD-311 refuses the gapped receptor.

### The paper

The manuscript repository (`Dock2MD-manuscript`, `main` at `c0b752c`, 2026-10-08, shallow clone, every tracked file searched for VAL-010, 4EY7, donepezil, acetylcholinesterase, E20, DD-151, DD-348, EV-BENCH-247, replica and the VAL-010 values) contains **no VAL-010 number, absolute or difference**. It cites the campaign twice and only in aggregate: `positioning/PUBLICATION_READINESS.md` lines 244 to 247 ("five replicas per protocol on each of five systems, 50 scored runs, evaluated in `EV-BENCH-247`; it found v2's benefit not shown") and `positioning/PUBLICATION_SCOPE.md` line 66 ("DD-151 campaign" as evidence for reproducible preparation). Both statements hold with or without VAL-010 (recommendation 1). Nothing in the paper needs to change on this account.

### Not checked

- The size of the gap effect on any observable. Nothing here re-ran or re-analysed a trajectory with the loops modelled; "expected weak" for ligand-local observables remains a position from geometry.
- Whether the v1-to-v2 difference is perturbed by the protocols relaxing the closed loops differently, beyond DN-019's measurement of bond length through the equilibration stages and this note's production C-N range.
- The v2 production logs (VAL-010 v2 replicas 02 to 05 have none in this checkout, CLAUDE.md §5); the host and versions above come from the manifests.
- `docs/` files outside the ones named here were searched for VAL-010 mentions, and those carrying numbers are covered by DN-019; no new VAL-010 observable was found in them. PDF or image content in the manuscript repository was not read.

Related: DN-019, DD-154 addendum, DD-311, DD-151, DD-157, DD-221, DD-348, `EV-BENCH-247`, DN-026.

---

## DN-033 — The CHARMM-GUI OpenMM slow test moves to the gap-free 3HTB job; the 4EY7 job becomes a refusal test, and DD-303's `TER` remedy does not work on this route

**Date:** 2026-10-10. **Status: RECORDED; test change made, no package code changed.** Found by the slow-tier sweep on `main` (2026-10-09).

### What was wrong

`tests/integration/test_openmm_backend.py::test_real_charmm_prep_and_full_simulation_all_four_stages` was the only real test of the CHARMM-GUI OpenMM route (DD-090: preparation, minimisation, NVT, NPT, production) and of the DD-125 regression (the ligand kept at its protein-bound position, not at the coordinate origin). Its only fixture was the CHARMM-GUI job `charmm-gui-8471736604` (2026-07-22, acetylcholinesterase with donepezil, 4EY7, the VAL-010 system). Since DD-303 (2026-10-02) OpenMM refuses that job at preparation, before any assertion on the prepared system:
`chain P PRO 258 -> ASN 265 (7.1 A); chain P ASP 494 -> PRO 498 (4.1 A)`, raised from `_refuse_bridged_chain_gaps` inside `prepare_charmm`. Measured on `origin/main` at `2f69618`: failed in 28 s, deterministically (15.7 s in the sweep). The fixture is untracked and the test skips without it, so CI never ran it and nobody saw the failure for eight days. From DD-303 to this note no real test exercised the CHARMM-GUI OpenMM route or DD-125.

### The refusal is correct for this job

CHARMM-GUI's own `step1_pdbreader.psf` for the job bonds PRO 258 C to ASN 265 N and ASP 494 C to PRO 498 N: the job was made without modelling the missing residues, so CHARMM-GUI generated one segment (`generate PROA ... first NTER last CTER`) and closed both loops with a peptide bond. The stretched bonds are in CHARMM-GUI's topology, not an artefact of OpenMM's PDB reader. DD-303 refusing it is the intended behaviour, and the test that asserted the job prepares was asserting something that is no longer, and should not be, true.

### Decision: both, (c)

- **The 4EY7 job becomes a refusal test**, `test_real_charmm_prep_refuses_val010_job_with_chain_gaps`. It asserts that CHARMM-GUI's PSF bonds both pairs and that their lengths are 7.1 and 4.1 A (so the refusal is not a false positive), that `prepare_charmm` raises naming both gaps on chain P, and that no `system.xml` is written. 7.5 s.
- **The four-stage test and the DD-125 assertions move to `charmm-gui-8539542692`** (2026-07-30, T4 lysozyme L99A with JZ4, 3HTB, VAL-002/VAL-007). It is the only other CHARMM-GUI complex job on this machine or under `/mnt/d/Research_works/Dock2MD` (the two under `benchmark_data/.../charmm_gui_jobs/` are a receptor-only and a ligand-only job; the OpenMM campaign's `09_VAL-007_3HTB_charmm_gui` is a copy of the same 3HTB job). `_refuse_bridged_chain_gaps` finds no gap in it. `resolve_charmm_gui_project` already supports it (DD-117 was found on it; `tests/conftest.py::real_charmm_gui_fresh_resname_ligand_dir` points at it), and the DD-125 assertions are written against `charmm_gui_project.ligand_resname`, so they generalise without change. It is also the job whose real OpenMM run (VAL-007) surfaced DD-125 in the first place, so the regression is now tested on the system it was found on. 31 min (EV-BENCH-255).

Assert-the-refusal alone would leave the DD-090 route and DD-125 untested on real data; moving alone would drop the only real-data proof that DD-303 holds on the CHARMM-GUI route. A `TER`-split copy of the 4EY7 job (the GROMACS precedent, DD-311/DD-316 in `test_charmm_gui_gromacs.py`) was not used for the four-stage test: a gap-free job exists, and on this route the `TER` split does not prepare (below).

### Finding: DD-303's `TER` remedy fails on the CHARMM-GUI route

DD-303's message offers two ways out: model the loop, or put a `TER` at each gap. The `TER` route was verified on the apo route only (DD-303 Evidence). On the CHARMM-GUI route, a copy of the 4EY7 job with `TER` inserted after residues 258 and 494 (derived input in the session scratch directory, not committed) passes the gap check and then fails in `addHydrogens`:

`residue PRO 258 (chain P) does not match any residue template ... the set of externally bonded atoms is missing 1 C atom. Is the chain missing a terminal capping group?` (35 s)

`prepare_charmm` does not add a C-terminal OXT at a new chain end (DD-299 does that on the apo and complex routes only), and `charmm36.xml` has no template for a C-terminal residue without one. Two further defects show in the same message: it says the residue "contains a residue amber14 does not define" although this route uses CHARMM36, and it suggests the remedy just tried. So a CHARMM-GUI user refused by DD-303 is told to do something that does not work; the likely way out on this route, re-running CHARMM-GUI's PDB Reader with the missing residues modelled (or with the chain split there, so CHARMM-GUI applies the terminal patches), was not tried. Not fixed here: which remedy the message should give on this route, and whether `prepare_charmm` should add OXT, is a decision for the owner, and the fix belongs in its own DD. No strict-`xfail` test was added, because it would have to assert one of those two answers. **Resolved by DD-360 (2026-10-11):** `prepare_charmm` now adds the terminal oxygen at a cut fragment's end, as DD-299 does on the other routes, so the `TER` route prepares with CHARMM36's charged termini (`EV-BENCH-263`); the refusals on this route now name CHARMM36 and say that the `TER` goes in `step1_pdbreader.pdb`.

### Hypothesis, not tested

DD-090's addendum records that shorter protocols failed with NaN in NVT or NPT on the 4EY7 job (2/2 and 2/3), which is why the test uses `em_nsteps: 2000` and 2 ps stages. Those runs carried both bridged bonds (DN-032 measured 68.3 and 15.1 MJ/mol of bond energy at step 0 for the GROMACS build of the same gaps). That the gaps caused the NaNs is plausible and was not tested; the protocol is unchanged on 3HTB.

### What CI does and does not cover

Neither CHARMM-GUI job is in git. The every-push job (`tests.yml`, `-m "not slow"`) deselects the whole file (checked: 8 deselected). The nightly full suite (`tests-full.yml`, GitHub-hosted `ubuntu-latest`) selects both tests and skips them, because neither directory exists there (checked locally with the directories absent: 2 skipped, reason "real CHARMM-GUI fixture directory not found"). CI therefore covers the CHARMM-GUI route only through unit tests on the resolver, the ligand conversion and the refusal helper; no real CHARMM-GUI system is prepared or simulated on OpenMM in CI. The jobs stay untracked: their `toppar/` (36 to 42 MB) and the ligand `.rtf`/`.prm` are CGenFF/ParamChem-derived, the licensing category this project does not commit (see the comment block above the tests). If CI coverage is wanted, the honest option is a self-hosted-runner-only data directory outside the repository, provisioned once, with the tests' skip turned into a failure when a `DOCK2MD_REQUIRE_REAL_FIXTURES` flag is set; not done here.

### Not checked

Repeatability of the 3HTB four-stage run beyond the runs in EV-BENCH-255; any GPU platform; that the moved test catches a reintroduced DD-125 bug (it is the same assertion code, unchanged, now on data that reaches it); the `TER` route beyond the first failing residue.

Related: DD-090, DD-117, DD-125, DD-299, DD-303, DD-311, DD-316, DN-019, DN-032, EV-BENCH-255.

---

## DN-034 — OpenMM validation status for the paper: label it experimental now; a cutoff-matched five-replica re-comparison on VAL-002 and VAL-004 is the cheapest route to a parity claim

**Date:** 2026-10-10. **Status: RECORDED — recommendation awaiting owner decision. No code, no MD run, no frozen file edited, nothing pushed to the manuscript repository.** Source tree read: `origin/main` `ffedab8`. Written in answer to the question "what may the paper say about OpenMM, and what would it cost to say more?"

### Corrections to the question as posed

Three premises of the brief were checked against the tree before anything else.

- **"The OpenMM-versus-GROMACS comparison predates DD-330": confirmed.** The comparison of record is `EV-BENCH-233` (2026-10-03, `origin/main` `50ebad1`). DD-330 (2026-10-06, commit `13ae9af`) moved the OpenMM non-bonded cutoff from a fixed 1.0 nm to the force field's own (1.2 nm for GAFF2), and the DD-330 addendum to `EV-BENCH-233` says its OpenMM runs "are of a different protocol from a later OpenMM run and are not comparable with one". No OpenMM protein-ligand run of production length exists after DD-330. The only post-DD-330 OpenMM runs are the 10 ps apo probes of `EV-BENCH-241` and the 2 ps CHARMM-GUI stages of `EV-BENCH-255`.
- **"VAL-010 cannot be prepared on OpenMM (DD-303); GROMACS accepts the same gaps (DD-154)": stale since 2026-10-03.** DD-311 made GROMACS refuse the same `REMARK 465` gaps before `pdb2gmx`, at the same 0.2 nm C–N threshold. So VAL-010 (4EY7) cannot be prepared from its deposited receptor on *either* engine. Its archived GROMACS runs predate DD-311 and carry two bridged bonds (DD-154 addendum, DN-032). VAL-010 is therefore not an engine-asymmetry argument against OpenMM. It is out of any cross-engine comparison for a different reason: a fresh run on either engine needs the loops modelled first. The same applies to VAL-011 (1OYT).
- **The memory note's "5 runs on pre-DD-124 code" is `EV-MD-029` (D.6a, 2026-07-22, commit `dd9e942`): confirmed, but it is not the current comparison.** It is three apo 3HTB runs plus one JZ4 complex, analysed before DD-124 (2026-07-31) gave OpenMM a trajectory analysis. Its 2026-09-27 amendment (DD-267) shows the two engines were given different salt (0.15 M against 0.0 M) and an OpenMM box about 30 % smaller. Its density finding cannot be cited. `EV-BENCH-233` superseded it as the comparison of record.

### What the paper says today

The manuscript repository (`Dock2MD-manuscript`, `origin/main` `c0b752c`) was searched for `OpenMM`, `dual backend`, `engine-agnostic` and similar wording. None of the result drafts (`RESULTS_*`, `METHODOLOGY_VALIDATION.md`, `LIMITATIONS_VALIDATION.md`, `DISCUSSION_VALIDATION.md`, `UOX/`) mentions OpenMM, and they barely name an MD engine at all. The internal `positioning/` files contradict each other, and each is stale:

- `positioning/COMPETITIVE_LANDSCAPE.md` lines 83 and 119-122 say Dock2MD is "GROMACS only (OpenMM explicitly scoped as future work, not implemented)". This has been **wrong** since `EV-MD-027` (July 2026), which made OpenMM selectable through the CLI and YAML.
- `positioning/PUBLICATION_READINESS.md` lines 183-189 say "the honest framing for a paper is now 'OpenMM support shipped'", citing `EV-MD-026`–`029`. The capability half holds. The validation half rests on `EV-MD-029`, which DD-267 has since shown to be confounded.
- `positioning/FRAMING_NOTES.md` line 30 quotes an external reviewer's "engine-agnostic, provenance-aware workflow". As a design statement that is true (DD-078/079/080). As a scientific claim it is limited to what the table below supports.

Editing those files is the owner's call. This note does not touch the manuscript repository.

### Claims, evidence and gaps

"Made" means a tracked document asserts it today; "could be made" means a paper might reasonably want it. Package commits are the source tree each entry states.

| # | Claim | Made / could be | Evidence (id, date, source tree) | What it does not cover |
|---|---|---|---|---|
| 1 | OpenMM is a second, user-selectable MD engine behind the same YAML, CLI and manifest | made (`PUBLICATION_READINESS`), contradicted (`COMPETITIVE_LANDSCAPE`) | `EV-MD-026`/`027`/`028` (July 2026); DD-079, DD-088; the 14-configuration campaign of 2026-10-02/03 (11 ran, VAL-005 refused by the DD-201 metal gate, which is engine-neutral at `md_run_orchestrator.py:689`; VAL-010 and VAL-011 refused by DD-303), fixes DD-299..308 | The campaign's outcome table is **not a ledger entry**. It lives only in the off-repo `OPENMM_CAMPAIGN_2026-10/FINDINGS.md` and the 2026-10-03 handoff. Capability, not agreement. |
| 2 | OpenMM and GROMACS give statistically indistinguishable protein, ligand and contact behaviour | could be | `EV-BENCH-233` (2026-10-03, `50ebad1`): VAL-002 and VAL-004, OpenMM ×5 (seeds 42-46, one L4 GPU) against five existing GROMACS v1 runs each, 1 ns; no metric differs at p < 0.05 | **The OpenMM arm is pre-DD-330 (1.0 nm cutoff against GROMACS's 1.2 nm), so the comparison is neither cutoff-matched nor of the protocol the package runs today.** Two systems only. Equivalence is not established (claim 3). Protocols differ (Langevin with 1 ps⁻¹ friction against v-rescale; Monte Carlo barostat against c-rescale; hard cutoff with a dispersion correction against GROMACS's potential-shift). OpenMM boxes are 8.3 % and 32.8 % larger by volume (DD-267 N1). OpenMM replicas share one preparation while GROMACS's VAL-004 arm has five. |
| 3 | Equivalence (not only indistinguishability) | could be | `EV-BENCH-233` interpretation: 90 % CI of the difference within 2.7 / 7.5 % (Rg) and 7.2 / 7.5 % (mean RMSF); only 22.6 / 21.7 % for backbone RMSD and 28.5 / 98.3 % for ligand COM displacement | The margins were read from the data **after the fact** and are exploratory. Ligand metrics would need about 95-100 replicas per arm (`EV-BENCH-233` power addendum). |
| 4 | No systematic engine bias across nine systems | could be | `EV-BENCH-233` interpretation: mean relative difference +1.2 % RMSD (Wilcoxon p 0.57), +0.1 % Rg, −1.8 % RMSF | Seven of the nine are single-run pairs from the first benchmark (`benchmark/summary.csv`, off-repo, not a ledger entry). Their ligand columns were never computed, and VAL-007 and VAL-015 predate the DD-315 ligand-imaging fix. All are pre-DD-330. This is absence of evidence, not evidence of absence. Two single-pair candidates were never replicated: VAL-006 RMSF −15.4 % (z −2.4) and VAL-012 RMSD +32.3 % (z +1.7). |
| 5 | Thermodynamic ensemble parity | could be | `EV-BENCH-233` addendum: potential energy per volume within 0.1 %, DSSP agreement equal | OpenMM runs **0.3-0.4 K warm** on both replicated systems, with a temperature SD 0.78-0.88× GROMACS's. The cause is not established. Density is confounded by box size. `EV-MD-029`'s density gap is confounded by salt and box (DD-267 amendment). No pressure series exists on OpenMM. |
| 6 | Multi-chain proteins | could be | `EV-BENCH-233`: VAL-006 dimer, one OpenMM run through `md run` after DD-308 (RMSD 0.101 against 0.103 nm) | One replica per engine. RMSF profile r is 0.69, and the −15.4 % mean RMSF difference is unreplicated. The DD-308 nearest-chain clustering is exact for dimers only (handoff §4.1). Pre-DD-330. |
| 7 | Runs longer than 1 ns | could be | `EV-BENCH-233`: one OpenMM VAL-004 run of 10 ns | No GROMACS 10 ns reference exists. The ligand pose drifts outside the 1 ns prediction interval from about 2 ns, so every 1 ns comparison samples only the pre-drift window. Pre-DD-330. |
| 8 | Replicas and resume work on OpenMM | could be | `EV-BENCH-233` (five-replica sets; one 2 ns run killed at about 366 ps and resumed); DD-306, DD-325..327, DD-329 (`EV-BENCH-235`..`237`) | **DD-318 [CLOSED — resolved by DD-371]**: a resumed OpenMM stage duplicated up to nine `production.state.csv` rows, which biased any statistic computed from that CSV. Only one kill point was probed; DD-371's truncate-to-checkpoint and continuity check fixed it, and the scenario re-probed clean on `6397d9c` (2026-10-24). DD-326 fixed seed *recording*. Seed *behaviour* is DD-319 (claim 9). |
| 9 | A declared seed reproduces an OpenMM run | could be (it is the kind of statement a methods section makes) | none | **DD-319** (decided 2026-10-24: documented, no code change): an unset seed is the fixed seed 0, and the Langevin integrator is never seeded, so a declared seed does not reproduce a run. Replicas still get distinct seeds. The claim cannot be made. |
| 10 | The run's provenance and methods paragraph describe what OpenMM did | could be | DD-321 (engine named correctly), DD-322 (coupling realisation recorded; non-default GROMACS-only keys refused; `EV-BENCH-240`), DD-330 (cutoff and its source recorded; `EV-BENCH-241`, 2026-10-06, `318ccc8` plus branch) | The `EV-BENCH-233` runs' own `PROVENANCE.md` names GROMACS (pre-DD-321) and records the declared seed (pre-DD-326), so they cannot be quoted as-is. A 4 fs run carries no HMR caveat (**DD-323 [VALIDATED — no code change]**: the behaviour is documented in `docs/USAGE.md` and the record-level caveat stays open with the frozen execution policy; the templates use 2 fs). |
| 11 | The CHARMM-GUI (CHARMM36/CGenFF) route runs on OpenMM | could be | `EV-BENCH-255` (2026-10-10, `2f69618` plus branch): four stages complete on the 3HTB job (32,651 atoms); 4EY7 is refused by DD-303; DN-033 | 2 ps per stage, so this is a mechanics test and not a comparison. `production.dcd` was 0 bytes and the reason was not examined. The `TER` remedy fails on this route (DN-033). No GROMACS comparison exists. On both engines, CHARMM and OpenFF still differ in van der Waals truncation after DD-330 (switching functions). |
| 12 | Both engines handle structural gaps identically | could be | DD-303 (OpenMM, 2026-10-02), DD-311 (GROMACS, implemented 2026-10-03; 132 archived receptors scanned with no false positive) | Neither engine models loops. The `TER` route is verified on OpenMM apo (DD-303) and GROMACS CGenFF preparation (DD-311 addendum), and fails on OpenMM CHARMM-GUI (DN-033). |
| 13 | The same analyses run on both engines | could be | DD-124, DD-305, DD-308, DD-315, DD-316 | `thermodynamics` and `water_site` are refused for OpenMM (they call `gmx`; DD-346, `EV-BENCH-244`). DN-027: OpenMM's `system.pdb` collapses water resids, a latent hazard. OpenMM's DCD has no t = 0 frame, so RMSD references differ by 10 ps. |
| 14 | OpenMM runs are Protocol v1 evidence | not claimable | `docs/MD_VALIDATION_EVIDENCE.md` §8: OpenMM runs are `NOT_ASSESSABLE` by `protocol_identity` (no `.mdp`) | By construction. No OpenMM run can enter the v1 archive, so every corpus claim the paper makes from that archive is a GROMACS claim. |

### Which changes since the last comparison alter results

`EV-BENCH-233`'s tree `50ebad1` already contained DD-306, DD-308 and DD-315. The DDs in DD-316..330 fall into three groups. `openmm_backend.py` itself has changed only in its gap-refusal message since `50ebad1` (`git diff 50ebad1 origin/main`). Every change below reaches the backend through the orchestrator or the loader.

- **Alters the dynamics of a fresh OpenMM run: DD-330 only.** The cutoff goes from 1.0 to 1.2 nm for GAFF2, CGenFF and CHARMM, and from 1.0 to 0.9 nm for OpenFF. Every pre-DD-330 OpenMM number belongs to a different protocol. For GAFF2, DD-330 makes OpenMM *closer* to GROMACS: the same 1.2 nm cutoff, differing only in the shift against the dispersion correction. DD-136's VAL-006 pair (GROMACS) is the only measurement of a 1.0 against 1.2 nm effect, and it lost a catalytic hydrogen bond at 1.0 nm. The size of the effect on OpenMM has not been measured. DD-330 also slows OpenMM, because the cutoff is longer.
- **Alters only what a run records or refuses, not its trajectory:** DD-321 (engine named in provenance); DD-322 (non-default GROMACS-only keys refused; the realisation recorded; shipped-template runs unchanged because only the defaults load, and OpenMM never read them); DD-325, 326, 327 and 329 (the resume gate and resume provenance); DD-316 (analysis of `TER`-split chains, not relevant to single-chain gap-free systems); DD-317 (the environment's PyTorch pin). DD-324 changes GROMACS preparation on `--resume` only, so a fresh GROMACS reference is unchanged. It does matter that `genion` places ions at random: GROMACS replicas carry preparation variance (`EV-BENCH-233` limitation).
- **Unchanged, so they still apply to any new run:** DD-319 (seeding — decided 2026-10-24: documented, no code change; replicas are still distinct), DD-323 (4 fs without HMR; not used), DD-328 (v2 GROMACS provenance; not relevant). DD-318 (state-CSV duplication on resume) was resolved by DD-371 and no longer applies.
- **No DD-320 exists** on any branch (all-branches search, 2026-10-10). The number was skipped and does not hide a missing change.

Later changes do not touch OpenMM dynamics either: DD-342, DD-343 and DD-345 (log surface), DD-346 (the `water_site` refusal), DD-347 (the GROMACS `ld-seed` record).

### Option (a): the honest label, with no new runs

The minimal label that every word of which is supported is **"experimental"**, qualified by what was compared and under which configuration. "Validated on N systems" is not available. The only replicated comparison (N = 2) used a cutoff the package no longer applies, and nothing has been compared since. Saying "validated on two systems" would describe a configuration a reader cannot run. The sentences are in the proposed wording below. They state that every validation result in the paper was obtained with GROMACS. That holds for the archive by construction (claim 14), but it **must be re-checked against the final draft**, because the current drafts name no engine (see "Not checked").

### Option (b): the cheapest re-comparison that would support a parity claim

**Design.** Re-run the OpenMM arm of `EV-BENCH-233` on current `main`, and change nothing else:

- **Systems:** VAL-002 (3HTB + JZ4, GAFF2) and VAL-004 (1RA2 + FOL, GAFF2). Both are gap-free (DD-303 and DD-311 scans), both have five existing GROMACS Protocol v1 runs to reuse (no GROMACS compute), and both were the replicated pair before, so the result isolates DD-330. VAL-010 and VAL-011 are excluded because they cannot be prepared on either engine. VAL-006 (multi-chain) and VAL-012 (largest single-pair RMSD gap) would be the next additions, at about the same cost each, and are not in the minimal set.
- **Runs:** five OpenMM replicas per system (`execution.replicas: 5`), generated from the shipped template as `EV-BENCH-233`'s were, with the protocol the corpus OpenMM configurations use (`experiments/VAL-004_1RA2/md_advanced_openmm.yaml`: 100 ps NVT, 100 ps NPT, 1 ns production, 2 fs, h-bonds), GAFF2, with the cutoff left to the force field (1.2 nm, recorded by DD-330). No `--resume` (DD-318, resolved later by DD-371). Explicit, distinct seeds per replica (DD-319). Optionally, give each replica its own workspace so that preparation variance enters as it does in the GROMACS VAL-004 arm. That costs one extra ligand parameterisation per replica, which is minutes.
- **Metrics, fixed before any run (pre-specified, not pre-registered: no public pre-data artefact is planned).** The primary test is two one-sided tests for equivalence on the second-half per-replica mean, n = 5 against 5, at margins of ±10 % for Rg and mean RMSF. `EV-BENCH-233`'s CIs fell within 2.7-7.5 %, so ±10 % is attainable at this n; the margin is informed by that earlier data and fixed now, before the new runs. The secondary measures are indistinguishability only (Welch and Mann-Whitney, as in `EV-BENCH-233`) for backbone RMSD, ligand pose RMSD and ligand COM displacement; n = 5 cannot give equivalence for these. Also report: the cross-engine against within-engine RMSF-profile r and contact-occupancy r; the mean temperature and its SD (to see whether the 0.3-0.4 K offset survives); and the system size of each engine. The tighter margins and the margin for RMSD are the owner's call. They must be written into the PR that starts the runs, before the first trajectory exists.
- **What it would let the paper say:** "on two protein-ligand systems, five 1 ns replicas per engine, the OpenMM backend's Rg and RMSF were equivalent to GROMACS's within ±10 % and no other metric differed". It would **not** cover ligand-pose equivalence, multi-chain systems, runs beyond 1 ns, the CHARMM or OpenFF families, or reproducibility from a seed (DD-319).

**Compute on this machine (no GPU, OpenMM capped at 6 threads).** The two measured OpenMM CPU rates disagree by about a factor of three, so both are given.

- *Anchor A, `EV-BENCH-241`* (2026-10-06; `taskset -c 0-5`, `OPENMM_CPU_THREADS=6`; FKBP12 apo, GAFF2 at 1.2 nm, at least 26,918 atoms): NVT 2 ps in 64.3 s, NPT 2 ps in 69.0 s, production 10 ps in 343.0 s. That is 34.3 s per ps, or **2.5 ns/day**, with no measurable fixed overhead between the 2 ps and 10 ps stages. Energy minimisation (up to 50,000 steps) took 291 s. The values come from `stage_wall_seconds` in `parity_probes/resume_probes/dd330_validation/ws5_gaff2/run_manifest.json`.
- *Anchor B, `EV-BENCH-255`* (2026-10-10; CHARMM-GUI 3HTB, CHARMM36 at 1.2 nm, 32,651 atoms; thread cap not recorded): 2 ps stages in 3.1-3.7 min, which is **0.8-0.9 ns/day**. Minimisation (2,000 iterations) took about 19.5 min.
- *Scaled to the targets*, linearly in atom count (mildly optimistic, since PME cost grows as N log N): VAL-004 has 51,025 atoms on OpenMM (`EV-BENCH-233`). VAL-002 is about 59,700 by box volume (8.43 nm against 8.00 nm cubic edge), an estimate. Anchor A gives 1.3 ns/day for VAL-004 and 1.1 ns/day for VAL-002. Anchor B gives 0.50-0.60 and 0.43-0.51 ns/day.
- *Total:* 10 replicas × 1.2 ns = 12 ns simulated, plus minimisation (about 5-40 min per replica) and analysis (about 80 s per replica on the L4; CPU not measured). That comes to **about 10 days of continuous wall time on anchor A, and about 24 days on anchor B**, as one sequential job. Ligand parameterisation is minutes (FOL 119 s on the campaign VM). For scale, GROMACS ran the v1 corpus at 6.6-11.5 ns/day at 8-10 threads (Phase A, 2026-08-06), roughly 5-10 times anchor A per atom. None of that is needed here, because the GROMACS arm is reused.
- *Before committing,* a 20 ps VAL-004 OpenMM probe at 6 threads (under an hour) would settle which anchor applies.
- *Off this machine,* the same ten replicas measured 422 s each (equilibration plus 1 ns) on one L4 (`EV-BENCH-233` throughput), so about 1.5-2 GPU-hours in total. GCP is fully decommissioned (all VMs, disks and buckets deleted 2026-10-01 and 2026-10-03), so this adds VM setup and the `cuda-version` pin of DD-304's finding. It has one scientific advantage: it keeps the platform (CUDA) that `EV-BENCH-233` used, so DD-330 is the only variable that changed.

### Recommendation: (a) now; (b) only if the owner wants OpenMM to be a claim of the paper, and then on a GPU

1. **The paper's contribution is not OpenMM.** The framing the project adopted (`positioning/FRAMING_NOTES.md`) places the novelty in chemistry fidelity and provenance at the docking-to-MD boundary. Every validation number the paper reports comes from the GROMACS Protocol v1 archive (claim 14). Calling OpenMM "experimental" costs that argument nothing, while an unsupported parity sentence is a reviewer target.
2. **Even (b) buys a narrow sentence.** It establishes Rg and RMSF equivalence on two GAFF2 systems at 1 ns, and indistinguishability elsewhere. It leaves DD-323's record-level caveat (option (a)) open with the frozen execution policy, as its refusal (option (b)) and HMR (option (c)) already were (DD-318 was resolved by DD-371; DD-319 and DD-323 were decided and documented on 2026-10-24), multi-chain at one replica, CHARMM and OpenFF uncompared, and two OpenMM analysis capabilities refused. "Parity" in the general sense would still not be supportable.
3. **The cost on this machine is 10-24 days of the one workstation.** That is in direct competition with the owner's priority order (CLAUDE.md §7: validation framework and corpus first, scientific capabilities last). On a GPU it is about 2 hours plus setup, which is the only form in which (b) is cheap.
4. **(a) is reversible and (b) can follow it.** If (b) is run later, only the sentence changes.

Before submission, under either option, the two stale `positioning/` statements should be reconciled (owner's repository), and `docs/MD_FEATURE_INVENTORY.md` row "Scientific validation vs. GROMACS" (line 42) should cite `EV-BENCH-233` and DD-330 and not only the confounded `EV-MD-029`. That inventory row is a stale document, not a package defect. It is left for a Lane 1 docs change and not edited here, to keep this PR to the note.

### Proposed manuscript wording

For the Methods (software) section, under option (a):

> Dock2MD can also run the simulation stage with OpenMM (version 8.5) through the same configuration file and provenance records; we treat this backend as experimental. All simulations reported in this paper were run with GROMACS. In an earlier comparison on two protein–ligand complexes (T4 lysozyme L99A/M102Q with 2-propylphenol, and *E. coli* dihydrofolate reductase with folate; five independent 1 ns replicas per engine), no protein, ligand or contact metric differed between the two engines at p < 0.05. That comparison used a 1.0 nm non-bonded cutoff for OpenMM, whereas the released software applies each force field's own cutoff (1.2 nm for GAFF2), and the released configuration has not been compared with GROMACS. The two engines also differ in thermostat (Langevin against velocity rescaling), barostat (Monte Carlo against stochastic cell rescaling) and box construction, so we make no claim of numerical equivalence between them.

For the Limitations section:

> The OpenMM backend has not been validated to the standard of the GROMACS results reported here: its comparison with GROMACS covers two systems at 1 ns under a superseded cutoff setting, multi-chain systems and longer runs were each tested once, and a declared random seed does not yet make an OpenMM run reproducible.

If option (b) is run and its pre-specified equivalence test passes, the third and fourth sentences of the Methods paragraph become (the bracketed values are to be filled in from the new evidence entry):

> On two protein–ligand complexes (…; five independent 1 ns replicas per engine, run with the released configuration), the radius of gyration and mean per-residue RMSF from OpenMM were equivalent to those from GROMACS within a pre-specified ±10 % margin (90 % confidence intervals [x] and [y]), and backbone RMSD, ligand RMSD and ligand displacement did not differ (p > 0.05); with five replicas per engine the study was not powered to establish equivalence for the ligand metrics.

### Not checked

- No MD was run, so the anchor rates are taken from the records as stated. Anchor B's thread count is not recorded in `EV-BENCH-255`, and the OpenMM atom count of anchor A's system is not in its manifest (`system_composition` is null for OpenMM runs).
- The `EV-BENCH-233` numbers were taken from the ledger and not recomputed from the archived outputs (`out2.tgz`, secondary Drive).
- That every result in the final manuscript is a GROMACS result. The current drafts name no engine, so the Methods sentence "All simulations reported in this paper were run with GROMACS" must be verified against the submitted text and the UOX runs' manifests.
- Whether the GROMACS VAL-002 and VAL-004 reference runs of `EV-BENCH-233` are exactly the Protocol v1 archive members. The ledger says "existing v1 runs" and this note does not re-verify them.
- The DD-201 metal gate was read at its orchestrator call site only. It was not run on OpenMM after 2026-10-03.

Related: DD-079, DD-088, DD-124, DD-136, DD-154, DD-267, DD-299..308, DD-311, DD-315, DD-316, DD-318, DD-319, DD-321..330, DD-346, DN-027, DN-032, DN-033, `EV-MD-026`..`029`, `EV-BENCH-233`, `EV-BENCH-234`, `EV-BENCH-240`, `EV-BENCH-241`, `EV-BENCH-244`, `EV-BENCH-255`.

---

## DN-035 — DD-348 decision brief for the owner: keep the thresholds as the evaluation of record, keep v2 opt-in, and report the campaign as a pre-specified (not pre-registered) evaluation whose v2 arm is not the v2 the package ships

**Date:** 2026-10-10. **Status: ACCEPTED 2026-10-11, as written; recorded as DD-358.** (Proposed 2026-10-10.) Docs only. No campaign file, run directory, frozen protocol file or ledger entry was edited; nothing was re-simulated. DD-348 and `EV-BENCH-247` stay as written; this note is the brief they ask for ("adopting or rejecting Protocol v2 is the owner's decision").

The owner is asked three questions. Each has a recommendation and its reasons below, followed by exact wording for the paper, the claims the data do not support, and the one experiment that could change a reading, with its cost.

### What was re-derived, and what the brief this note answers got wrong

Every number here was recomputed from `experiments/dd151_v1_v2_evaluation.json` (tracked, the comparator's output) or read from the run directories under `/mnt/d/Research_works/Dock2MD/Claude/experiments/`, not copied from DD-348 or DN-032.

- **Run count: both 39 and 50 are right, and they count different things.** The campaign status file has 39 entries, all `completed`, and the driver log (`experiments/dd151_campaign_queue.log`) plans "39 (expect 39)". The evaluation JSON scores 50 runs, five per arm per system, of which 11 carry `pre_existing: true` (four VAL-002 and four VAL-013 v1 runs, and one archived v1 run each of VAL-004, VAL-005 and VAL-010). DD-157's frozen matrix (2026-08-09) already says "total_new_runs = 39 (not 50)". The paper must say "50 runs, 39 of them new"; "50 campaign runs" is wrong and "39 runs" undercounts what was scored.
- **Primary endpoint, all five systems:** medians, SDs and readings reproduce DD-348's table exactly (VAL-004 supports, SD ratio 0.27; VAL-013 worse, +0.074 nm; VAL-002, VAL-005, VAL-010 not shown). Spread lower under v2 in 4 of 5, one-sided sign test p = 6/32 = 0.1875.
- **Without VAL-010 (DN-032):** 1 supports, 1 worse, 2 not shown; spread lower in 3 of 4, p = 5/16 = 0.3125. Two of those three "lower" spreads are ratios of 0.95 (VAL-002) and 0.94 (VAL-013), and VAL-005's is 1.01; only VAL-004's spread is materially lower. With four systems the smallest attainable p is 1/16 = 0.0625, so the sign test cannot reach 0.05 whatever the data are.
- **"The owner has not signed off the criteria" is half right.** DD-157's authorization (`a342fc5`, 2026-08-09 16:56 +06) records the owner signing off DD-151's three evaluation criteria and DD-157's decision rule, in their adjectival form. What the owner has not signed off is DD-348's numbers for those adjectives (0.02 nm, 0.05 nm, SD ratio 0.5, four of five systems, density-drift ratio 0.5). DD-348 also added the across-system aggregation ("at least four of five and none worse"); DD-157's rule has no aggregation clause.

### Finding: the v2 arm is two protocols, and 20 of its 25 runs are not the v2 the package ships

Neither DD-348 nor `EV-BENCH-247` records this. Read from each run's `sim/density_relax.mdp`: the five VAL-010 v2 runs carry `refcoord-scaling = com`; the twenty v2 runs of VAL-002, VAL-004, VAL-005 and VAL-013 carry no `refcoord-scaling` line (GROMACS default `no`). All 25 carry the earlier, uniformly applied `gen-vel = yes` amendment in `solvent_relax`. The setting was added after VAL-010's v2 replica 01 crashed in `density_relax` (2026-08-20), was used for VAL-010's v2 runs only (completed 2026-08-26), and was declared **required** for v2 by the DD-157 addendum of 2026-08-31 (`10428e6`). `mdp_generator.py` on `main` emits it for `density_relax` and `restraint_release_w1..w3` (`_V2_REFCOORD_SCALING_COM_STAGES`). So the protocol a user gets with `protocol: version: v2` today ran in the campaign only on VAL-010, the system whose absolute values DN-032 bars from citation. An unmerged DD-157 addendum (`0748bf1`, 2026-08-27, on `origin/docs/dd157-refcoord-gate-correction` and two other branches, not on `main`) said exactly this ("all 20 of their real v2 replicas predate it") and left the ~52 ns re-run undecided; DD-348, written six weeks later, does not mention it.

**Does it touch the one "worse" reading?** VAL-013 is where it matters most. The DD-157 addendum's diagnostics put VAL-013's unfixed `density_relax` restraint energy at a mean of 13,789 kJ/mol against 2,026 fixed, "dramatic", against a modest effect on the other three. The real campaign logs agree. Parsed from each v2 run's `sim/density_relax.log` (252 energy frames each), mean position-restraint energy is 13,824 to 17,019 kJ/mol for the five VAL-013 runs (SD 9,937 to 18,696, maximum 105,051), against 1,035 to 1,065 for VAL-002 and VAL-004, 1,619 to 1,652 for VAL-005, and 3,150 to 3,170 for VAL-010 with the fix. The same VAL-013 runs sit at about 2,000 kJ/mol in `thermalize` and 1,574 to 1,633 in `restraint_release_w1`. So the excursion is confined to `density_relax` and the following stage re-references on its own starting coordinates.

What it did **not** do, measured: displace the ligand. Ligand heavy-atom RMSD to the crystal pose (pocket C-alpha fit, the comparator's method, applied to each stage's final `.gro`) at the end of `density_relax` is 0.022 to 0.034 nm in all five VAL-013 v2 runs, the same range as the other systems (0.024 to 0.048). VAL-013's v2 ligand leaves the pose at `restraint_release_w3` (0.18 to 0.46 nm at its end), where the ligand restraint comes off. So there is no direct evidence that the missing setting caused VAL-013's "worse" reading, and no evidence that it did not: the protein heavy atoms that carried the runaway energy were not examined, nor whether the restrained protein's distortion in `density_relax` carried forward. The reading stands as computed; it describes the v2 that ran, not the v2 that ships.

This is the situation `CLAUDE.md` §5's standing lesson names ("if a real defect surfaces in a protocol while a campaign is live, stop and report it as a new finding. Do not fix it forward"): the fix was applied forward to the one system still to run. It was disclosed in DD-157, and every v2 run is distinguishable by its `.mdp`, so nothing is hidden; but the comparison's v2 arm is not homogeneous and the evaluation does not say so.

A smaller, already-recorded heterogeneity of the same kind: VAL-010's v2 runs ran on the md-runner VM (production about 140 ns/day) with PLIP 3.0.1, its v1 runs on this workstation (about 4.3 to 4.8 ns/day, 8 OpenMP threads) with PLIP 3.0.0 (DD-221, DN-032).

### Pre-registered or pre-specified: the dated record

`Dock2MD` is private (`gh repo view`: `PRIVATE`, created 2026-07-04). The events API shows no `PublicEvent` (a private-to-public switch) in its 90-day window, which covers the whole campaign; there are no gists on the account; no OSF, AsPredicted or Zenodo record for this experiment appears anywhere in `docs/`, `validation/` or `experiments/`. A commit to a private repository is not a public pre-data artifact, so **the word is "pre-specified"**. The 184 uses of "pre-registered" in `docs/` include three about this experiment (DD-157 authorization, `DESIGN_DECISIONS_part4.md:1106` and `:1160`; DD-200, `DESIGN_DECISIONS_part5.md:6059`); those are records and are not edited, but none may be quoted into the paper.

Dates from `git log -S` (author dates, shell clock UTC+06) and the driver log:

| Event | When (+06) | Source |
|---|---|---|
| DD-151 design, adjectival endpoints | 2026-08-06 17:03 | `45155dc` |
| DD-157 decision rule ("Adopt v2 as default iff ...") | 2026-08-06 17:23 | `24d892f` |
| Owner signs DD-151's criteria and DD-157's rule | 2026-08-09 16:56 | `a342fc5` |
| Matrix, reuse of 11 v1 runs, seeds frozen | 2026-08-09 21:43 | `3ebecfe` |
| **First new run starts** (VAL-002 v1 replica 04) | **2026-08-09 21:50:56** | `dd151_campaign_queue.log` |
| `gen-vel` amendment, before any v2 run completed | 2026-08-10 16:45 | `7db28ef` |
| VAL-010 v2 runs with `refcoord-scaling = com` | 2026-08-26 (VM, UTC) | status file |
| `refcoord-scaling` declared required | 2026-08-31 12:22 | `10428e6` |
| DD-348 numeric thresholds | 2026-10-07 01:35 | `2712473` |
| Comparator run; layout fix after results seen | 2026-10-07, after 01:35 | DD-348 addendum |

So: the design, endpoints, sample size and adjectival decision rule were fixed privately before any new run (the frozen matrix by 7.5 minutes), but after the 11 reused v1 runs, which pre-date the design. The numbers that turn the rule into readings were fixed after every run had finished and before the comparison was computed, by the analyst who then computed it. Two protocol changes and one comparator fix happened after the specification.

### Question 1: accept the thresholds as written?

**Recommendation: accept them as the evaluation of record, and say what they are.** Do not replace them.

They were fixed before the comparison, the per-run values are published so a reader can apply others, and any threshold chosen now would be chosen with the table in view, which is the thing DD-348 was written to prevent. Three properties of them belong in the record when they are accepted, because they decide how much the reading can mean:

- **VAL-002 cannot support v2 under them.** Its ligand does not move under either protocol (SD 0.005 nm in both arms, medians 0.061 and 0.063). A 0.5 SD ratio there means 0.0025 nm, below any meaningful resolution of this endpoint. "Four of five" therefore requires every one of the other four systems to support.
- **VAL-010 cannot be re-run on `main`** (DD-311 refuses its gapped receptor), so its "not shown" is fixed.
- Together these make the across-system adoption condition unreachable on the primary endpoint with these five systems, whatever any re-run shows. The thresholds did not decide the outcome; the system choice and the floor did. That is a finding about the design, not a reason to change the numbers.

Signing off also means signing off DD-348's aggregation clause, which DD-157 did not contain. The alternative, declining DD-348's numbers and reporting only the adjectival rule with the table, leaves "worse" and "materially lower" without a definition in the paper; that is weaker, not more neutral.

### Question 2: keep v2 opt-in?

**Recommendation: yes, unchanged: opt-in, experimental, never a shipped default.** Three independent reasons, each sufficient.

DD-157's adoption condition is not met on any reading (one support of five, or one of four without VAL-010; no system clearly improves mechanistically). Its rejection branch applies to VAL-013 on the specified fit. And the shipped v2 has endpoint data on one system only, VAL-010, whose absolute values are not citable (DN-032) and whose difference readings carry the machine and PLIP confound. There is no evidence about the shipped v2 on a gap-free system's ligand pose.

Removing v2 is not recommended either. The `refcoord-scaling` correction is a validated correctness result for restrained pressure-coupled stages (DD-157, 2026-08-31), `USAGE.md` already tells users v2 is not shown to be an upgrade and that choosing it is their reported methodological decision, and removal would touch frozen protocol code for no scientific gain. `USAGE.md:3150-3170` is accurate except that it reports a comparison of "v2" without saying which v2; that sentence should gain the qualification in the wording below when the owner next authorizes a doc change (not made here).

### Question 3: should the campaign be in the paper, and how?

**Recommendation: yes, in the methods/supplement with one sentence in the results; reported as a pre-specified evaluation with its deviations listed, whose one confirmatory output is the decision-rule reading. Everything else from it is descriptive.**

Leaving it out would repeat the error `PUBLICATION_READINESS.md` corrected on 2026-10-08 (the paper said every run was single-replica). Calling it fully exploratory would discard what was genuinely fixed in advance: the endpoints, sample size and rule. Calling it confirmatory without qualification would hide that the thresholds post-date the runs and that the v2 arm is mixed. The confirmatory claim is narrow: "applying the rule fixed before the comparison, the hypothesised benefit was not shown". The seed-paired differences, the sign test, "v2 lower in three systems" and every secondary-endpoint direction are descriptive and must be labelled so.

### Exact wording for the paper

> **Methods.** We compared Dock2MD's default equilibration (Protocol v1, four unrestrained stages) with an opt-in restrained, staged equilibration (Protocol v2) on five systems of the validation corpus (VAL-002, VAL-004, VAL-005, VAL-010, VAL-013), with five replicas per protocol per system and 1.0 ns of production each: 50 runs, of which 39 were run for this comparison and 11 were earlier v1 runs reused under a rule fixed before the new runs began. The endpoints, sample size and an adjectival decision rule were specified in the project's private design record before the first new run; the numeric thresholds that operationalise the rule were specified after all runs had finished and before any comparison was computed. The comparison was therefore pre-specified but not pre-registered: no public record pre-dates the data. The primary endpoint was the ligand heavy-atom RMSD to the crystal pose after superposition on the pocket C-alpha atoms (per-run median over production frames; per-arm median and standard deviation over the five runs). A system supported the hypothesis when the v2 arm median exceeded v1's by no more than 0.02 nm and the ratio of standard deviations (v2/v1) was 0.5 or less, and read worse when the median exceeded v1's by more than 0.05 nm; adoption required support in at least four of five systems and no system worse. Two protocol changes were made during the campaign: initial velocities were generated in the first restrained stage for all v2 runs, and `refcoord-scaling = com` was added to the restrained, pressure-coupled stages after a reproducible failure; the latter applies to the five VAL-010 v2 runs only, so the remaining 20 v2 runs used Protocol v2 without it. VAL-010's v2 runs were executed on a different machine from its v1 runs. All per-run values are reported in Supplementary Table S*n* so that readers may apply other thresholds.
>
> **Results.** On the pre-specified rule the hypothesised benefit of Protocol v2 was not shown: one system supported it (VAL-004), one read worse (VAL-013, a reading that depends on the superposition: with all C-alpha atoms as the fitting set the difference is +0.046 nm, below the 0.05 nm line), and three met neither criterion. Density and temperature at the start of production were equilibrated under both protocols. Protocol v1 remains the default; Protocol v2 is available as an opt-in choice and is not represented as producing better trajectories.
>
> **Limitations.** The runs are 1.0 ns, so the comparison concerns how the two protocols start a short simulation. VAL-013's NADP(H) cofactor is absent from every run of both arms. VAL-010's structure has two unresolved loops that are bridged in every run of both arms; its between-protocol differences are reported, but its absolute values are not interpreted as observables of acetylcholinesterase. Five systems give little power: a one-sided sign test on the direction of the spread cannot fall below p = 0.031, and with four systems below 0.0625.

If the owner prefers the VAL-010-free version, replace the results sentence's counts with "one of four gap-free systems supported it (VAL-004), one read worse (VAL-013), two met neither criterion" and keep the rest. Do not quote the sign-test p (0.19 or 0.31) in the main text; if it appears, it appears in the supplement as descriptive.

### Claims the data do not support

- That Protocol v2 is better, more reproducible or less variable than v1, in general or for any system other than VAL-004, and for VAL-004 only as one system's point reading on the specified thresholds.
- That v2 is harmful or worse in general. The rejection branch applies to VAL-013 alone, on one superposition, in a pocket missing its cofactor, and from the pre-`refcoord-scaling` v2.
- Anything about the v2 that ships today on the four gap-free systems: it was not run on them.
- "Pre-registered", "confirmatory trial", or "replicated benchmark" for this comparison.
- "50 campaign runs" (39 were new) or "seed-paired replicas" as evidence of shared stochastic history (DN-026: the seed does not set `ld-seed`).
- "Spread is lower under v2 in four (or three) of five systems" as a finding: two of those ratios are 0.94 and 0.95, and the test cannot be significant at this size.
- Any statement about occupancy of known contacts improving or worsening under v2: the secondary endpoint shows no reduced variability, VAL-010's contacts were picked from a v1 run, TYR337 is scored as the interaction type the corpus rejected, and VAL-010's arms used different PLIP builds (DN-032).
- Anything about runs longer than 1.0 ns, symmetry-corrected RMSD, VAL-005's zinc triad, or absolute VAL-010 values.
- That the campaign demonstrates reproducible preparation without qualification (`PUBLICATION_SCOPE.md:66`): it completed 39 of 39, but only after two protocol amendments, and four VAL-010 v2 execution logs are not in the checkout (`CLAUDE.md` §5).

### What extra experiment would change the verdict, and at what cost

**Nothing affordable within this design changes the adoption verdict.** As shown under question 1, VAL-002's floor and VAL-010's fixed reading cap supports at three of five, below the four required.

**What a re-run can change: VAL-013's "worse", and which v2 the comparison describes.** Re-running the v2 arm under the shipped protocol, with the same seeds, the frozen comparator and DD-348's thresholds unchanged, declared in a dated entry before the first run, would make the evaluation about the v2 a user can select. Costs from the campaign's own measured wall-clock per v2 run on this workstation (all stages, 2.6 ns simulated, CPU, 8 threads):

- **VAL-013 only** (the reading that can flip): 5 runs × 9.1 to 10.6 h (median 9.9 h) ≈ **50 h, about 2.1 days** serial.
- **All four gap-free systems** (a homogeneous v2 arm): VAL-002 5 × 7.9 h, VAL-004 5 × 5.3 h, VAL-005 5 × 7.0 h, VAL-013 5 × 9.9 h (medians; VAL-004 had one 7.5 h run) ≈ **150 h, about 6.3 days** serial. v1 arms are unchanged and need no re-run.

Either outcome changes the paper's results sentence (VAL-013 "worse" either holds for the shipped v2 or becomes "not shown"), the limitation about the mixed arm disappears, and the adoption reading stays "not met". DD-157's 2026-08-27 branch addendum estimated the same re-run at about 52 ns of `density_relax`-to-production simulation; the wall-clock figures above include every stage.

**What would change the adoption verdict: a new study, not a re-run.** It would need systems in which the ligand moves enough under v1 for a halving of spread to be measurable (VAL-002 shows it cannot), gap-free receptors, the shipped v2, and a public pre-data record (an OSF registration or public gist of the thresholds and system list, zero compute) so that it can be called pre-registered. At the campaign's measured rates (v1 about 2.4 to 6.4 h per run, v2 about 5.3 to 10 h), five new systems × five replicas × two arms is about 25 × 4 h + 25 × 7.5 h ≈ **290 h, about 12 days** serial, consistent with DD-157's original 10.8 to 12 CPU-day estimate. Longer production (the comparison says nothing past 1.0 ns) scales the production share linearly at 4.3 to 12.5 ns/day.

**Recommendation on the experiment:** do the VAL-013-only re-run (2 days) if the paper will state VAL-013's reading; otherwise use the wording above, which states the mixed arm, and spend no compute. The new study belongs after submission.

### Not checked

- Protein-side displacement in VAL-013's v2 `density_relax` (only the ligand pose at each stage's end was measured, from the final `.gro`, not the trajectory).
- Whether the 11 reused v1 runs differ from the 14 new ones in anything but seed and date (DD-157 audited their completeness, not their environment).
- The four VAL-010 v2 execution logs absent from this checkout; the VM's hardware was read from replica 02's `production_v2.log` only.
- Whether the repository was public at any moment before the events API's 90-day window (it was created 2026-07-04; the window starts mid-July). No artifact anywhere suggests it was.
- The manuscript's PDF or image content; only its Markdown was searched (`c0b752c`). It cites the campaign twice, in aggregate (`positioning/PUBLICATION_READINESS.md:244-247`, `positioning/PUBLICATION_SCOPE.md:66`); neither says "pre-registered", and the first says "50 scored runs", which is correct.

Related: DD-151, DD-157 (and its addenda of 2026-08-10, 2026-08-12, 2026-08-31; the unmerged 2026-08-27 addendum `0748bf1`), DD-200, DD-221, DD-311, DD-348, DN-019, DN-026, DN-032, `EV-BENCH-247`.

---

## DN-036 — A frameless `production.dcd` is a short-run artefact, not silent success; but a one-frame trajectory can finish with exit 0 and all-zero RMSF

**Date:** 2026-10-10. **Status: RECORDED; the recommended fix (a) and (b) is implemented by DD-356 (2026-10-11, EV-BENCH-260); the adjacent resume finding below is not.** Asked as a release gate after DN-033: the CHARMM-GUI OpenMM four-stage test left `production.dcd` at 0 bytes and passed. Owner's criterion: Dock2MD reporting success without a usable trajectory in an ordinary supported workflow blocks the release; a test-only artefact does not. Measured on `origin/main` at `ffedab8` (worktree `dock2md-dcd-probe`, `PYTHONPATH=<worktree>/src`, `dock2md.__file__` checked), OpenMM 8.5.2, MDAnalysis 2.10.0, GROMACS at `/usr/local/gromacs`.

### Mechanism (read, then reproduced)

`OpenMMSimulationBackend._run_stage_unguarded` (`openmm_backend.py`) adds `DCDReporter(production.dcd, round(trajectory_interval_ps / dt))` for `production`. OpenMM's `DCDReporter` opens the file in its constructor, writes the DCD header only on the first report, and reports at every multiple of the interval counted from step 0, never at step 0 itself. `DCDFile.writeModel` flushes after each frame, so nothing is lost to buffering. A production stage therefore writes `floor(nsteps / interval)` frames, and a production shorter than one interval leaves a 0-byte file. No flush, close or path defect is involved.

The DN-033 test passes no `trajectory_interval_ps`, so `ExecutionPolicy` supplies its 10 ps default; its 2 ps production is 1000 steps against an interval of 5000. That fully explains the 0 bytes. The test was not re-run here.

Toy check (8 argon atoms, Reference platform, script in the session scratch directory, not committed): nsteps/interval 1000/5000 and 2500/5000 gave 0 bytes and MDAnalysis `OSError: Reading DCD header failed: premature EOF`; 5000/5000 and 6000/5000 gave 1 frame; 10000/5000 gave 2.

GROMACS differs by one frame: `nstxout-compressed` also writes step 0, so a production shorter than one interval leaves a one-frame `.xtc` whose only frame is the production's starting structure (t = 0 ps). It is never empty.

### Shipped templates at default parameters cannot reach it

`md_standard`, `md_apo` and `md_charmm` all ship `production_length_ns: 10.0` and `trajectory_interval_ps: 10.0`: 1000 frames on OpenMM, 1001 on GROMACS. `md quick` and the Colab notebook default to 10 ns with the same 10 ps interval. Getting below two frames takes a user-chosen production shorter than 20 ps, or an interval longer than half the production. Nothing refuses or warns about this: `md_workflow_config.py` checks the key name only, `execution_policy.py` records both values as "preserved as declared", and `md quick --time` sets the production length while leaving the 10 ps interval in place, so `--time 0.005` reaches the zero-frame case.

### Real runs through the package

T4 lysozyme apo (`examples/protein-only-apo/receptor.pdb`, 59,428 atoms after solvation). Each config is `src/dock2md/templates/md_apo.yaml` with only these changes: engine, `em_nsteps`, 2 ps NVT/NPT, the production length, the workspace and, for GROMACS, `nt: 4`. OpenMM used the CPU platform with `OPENMM_CPU_THREADS=4`. Every run was invoked as `python -m dock2md md run <config>.yaml`.

| Run | Production / interval | Trajectory | Stages in ledger | Analysis | Exit |
|---|---|---|---|---|---|
| OpenMM | 5 ps / 10 ps | `production.dcd` 0 bytes | all `completed` | `OSError: Reading DCD header failed: premature EOF found in DCD file`, no manifest | 1 |
| same workspace, `resume: true` | | | 4 skipped | same `OSError` | 1 |
| OpenMM | 12 ps / 10 ps | 1 frame (t = 10 ps) | all `completed` | `ValueError: No covariance information can be gathered from a single trajectory frame` (PCA); rmsd/rmsf/rog CSVs already written | 1 |
| GROMACS (`em_nsteps` 50000, the template default) | 5 ps / 10 ps | `.xtc` 1 frame, t = 0 ps | all `completed` | same PCA `ValueError` | 1 |
| GROMACS 5 ps workspace, `resume: true`, capabilities `[rmsd, rmsf, radius_of_gyration]` | | | 4 skipped | **done**, manifest written | **0** |
| OpenMM 12 ps workspace, same | | | 4 skipped | **done**, manifest written | **0** |

Wall times on a shared, heavily loaded host (load average 8 to 17): OpenMM MD 1258 s (5 ps) and 1675 s (12 ps); GROMACS MD 211 s. A first GROMACS attempt with `em_nsteps: 500` refused at EM (Fmax 5.6e3 > 1000), which is correct behaviour and unrelated to this note.

The two exit-0 runs: `rmsd.csv` has one row (7.3e-8 nm for GROMACS, 5.2e-8 nm for OpenMM), RMSF is 0.0 nm for every residue, `run_manifest.json` lists every stage as `completed`, and `report.md` says "n=1 frames" with no warning. For the GROMACS run that frame is t = 0, so none of the production dynamics are in the trajectory being reported on.

`dock2md md progress` on the 0-byte workspace exits 0 with "No stage currently in progress", which is accurate, since every stage did finish.

### Recheck of the August QA report's ISSUE-1

**Confirmed, still reproduces on current `main`, same condition.** The report (`D:/Research_works/Dock2MD/feature_tests/qa_issues_report.md`, ISSUE-1) found that a production shorter than `trajectory_interval_ps` gives a 0-byte DCD and `premature EOF` at analysis, rc=1. This note reproduces that message and exit code. Two things the report did not note: the ledger marks the production `completed`, so `resume: true` repeats the same crash without end, and the only way out is a fresh workspace.

### Classification

1. **Zero-byte `production.dcd`:** a usability gap, not a correctness defect. Dock2MD does not report success. The run fails at analysis with exit 1, but with an MDAnalysis message that does not name the cause, after an MD run that may have taken hours, and resume cannot recover it. The DN-033 test's 0 bytes is a test-only artefact of the same mechanism.
2. **One-frame trajectory finishing with exit 0:** a correctness defect, outside the default workflow. It needs two non-default choices: a production shorter than two intervals, and an analysis list without `pca`, `covariance` and `dccm`. With the shipped capability lists it fails loudly. On GROMACS the reported "trajectory" is the starting structure, and RMSF of 0 everywhere is published as a result.

### Release verdict under the owner's criterion

**Not release-blocking as the criterion is written.** No shipped template at its defaults, and no default `md quick` or Colab run, produces a zero- or one-frame trajectory. A zero-frame trajectory never reports success on any path tested. Success without a usable trajectory does happen (item 2), but only after the user shortens production below two frame intervals and also drops the covariance-type analyses. That is a supported configuration but not an ordinary one. Whether "supported but non-default" counts is the owner's call; if it does, item 2 blocks. Either way the guard below is cheap and outside the frozen set.

### Recommended fix (not implemented)

- **(a) Refuse at config read, the primary fix.** In `md_workflow_config.py`, and on the `md quick` path in `md_quick_config.py` (it builds `MDWorkflowConfig` without the loader), refuse a protocol whose production yields fewer than N frames after t = 0. On OpenMM that is `floor(production_ps / interval_ps) < N`; on GROMACS it is the same count, because the t = 0 frame is not production dynamics. The message should name both keys and the frame count. N = 2 is the floor that covariance analyses need. Whether to warn at some larger N (say 10) is a choice for the owner, not a measured threshold. This follows the standing rule to refuse rather than warn when a wrong result would survive.
- **(b) Guard at analysis as well.** `openmm_trajectory_preparation.prepare_openmm_trajectory` checks only that the file exists. It should raise an `AnalysisError` naming `production_length_ns`/`trajectory_interval_ps` when the DCD is 0 bytes or has fewer than N frames. `trajectory_preparation.prepare_trajectory` (GROMACS) should do the same on the frame count. This covers configs built outside the loader and existing workspaces, and it turns the endless resume crash into a clear message.
- **Not recommended:** changing `openmm_backend.py` (for example, writing a step-0 frame) or the `.mdp` derivation in `mdp_generator.py`. Both are inside the frozen sets: execution, and Protocol v1. Neither is needed, because the defect is that the configuration is accepted, not how frames are written.

**Blast radius.** (a) and (b) touch four non-frozen modules and no protocol or execution file. Tests that build plans through `ExecutionPolicy` directly with tiny productions (DN-033's test and others in `tests/integration/test_openmm_backend.py`, `test_simulation_engine_real.py` and similar) do not pass through the loader, so (a) does not affect them. (b) would affect any real test that runs analysis on a sub-two-frame production; `test_analysis_engine_real.py` uses tiny productions and was not audited. That is Lane 2 work, and the refusal is a scientific-behaviour change, so it takes a DD.

### Adjacent finding, toy-level only: duplicated frames after a mid-stage OpenMM resume

On resume, the backend reopens `production.dcd` with `append=True` and continues from the last checkpoint, which is saved every `checkpoint_interval_steps` (5000). Frames written after that checkpoint but before the crash are written again. Toy reproduction of the backend's chunk-and-checkpoint pattern (interval 2000, checkpoint 5000, crash at step 9000, run to 10000): expected 5 frames, got 7. At shipped defaults (10 ps at 2 fs = 5000 steps) frames fall on checkpoint boundaries, so only a crash between a frame write and the checkpoint save immediately after it would duplicate one. With an interval shorter than the checkpoint cadence (the bundled examples use 2 ps) a crash duplicates up to `checkpoint / interval - 1` frames. Also toy-level: if the DCD is still 0 bytes when the resume happens (interval longer than the checkpoint cadence, crash before the first frame), `append=True` raises `ValueError: Cannot append to file with invalid DCD header`, a loud failure. Neither was reproduced through the package, and the fix would be in `openmm_backend.py`, the frozen execution area. It needs its own DD with real evidence. EV-MD-028's "correct combined frame count" on a resumed append does not cover this case (whether its run had frames past the last checkpoint is not recorded there).

### Not checked

The DN-033 3HTB test itself was not re-run; its 0 bytes is explained by reading. Complex mode (ligand) runs, `md_standard`/`md_charmm` analysis paths such as PLIP `interaction_persistence` on one frame, and GPU platforms were not run. Protocol v2 (`production_v2`) was not run. Whether the Colab notebook exposes the analysis list, and so whether it can reach item 2, was not checked. Nor was GROMACS `-cpi` appending on resume. The batch path (`md batch`) was not run.

Related: DD-068, DD-124, DD-133, DN-033, EV-MD-028, EV-BENCH-255; QA report ISSUE-1 (August 2026).


## DN-037 — The PDBFixer-modelled 4EY7 receptor behind DD-316's "variant B" has collapsed loop residues; Meeko refuses it, and it is not a usable docking or reference structure

**Date:** 2026-10-16. **Status:** recorded, no code change. Found while building the live chain for DD-384/385.

### Finding

`gap_route_check_2026-10-03/variants/B_modelled.pdb` is 4EY7 with the nine `REMARK 465` residues (PRO259–GLY264, PRO495–ALA497) built by PDBFixer and spliced in (sha256 `8dae2d82…`). DD-316 recorded that it prepares under GROMACS, and that "the loop geometry of variant B was not assessed beyond bond lengths". Measured now, in that file, the carbonyl oxygen of three modelled residues sits inside its own backbone:

| Residue | O–N | O–CA | Normal |
|---|---|---|---|
| PRO259 | 1.59 Å | 1.35 Å | about 2.3 Å and 2.4 Å |
| THR262 | 1.76 Å | 1.56 Å | about 2.3 Å and 2.4 Å |
| GLY263 | 0.89 Å | 1.26 Å | about 2.3 Å and 2.4 Å |

`dock2md run` on this receptor (otherwise the settings of `EV-BENCH-265`) stops with exit 1. Meeko's receptor preparation fails with `AtomValenceException: Explicit valence for atom # 6 O, 3`, which Dock2MD reports with Meeko's own traceback. Meeko infers bonds from distance (`meeko/utils/rdkitutils.py`, `DetermineConnectivity`), so it rejects these residues correctly.

Moving only the three oxygens to carbonyl positions clears that error. Meeko then fails on the residue-linking step at several loop junctions. With the nine residues removed, the file passes. Dock2MD's receptor cleaning removes only the ligand and leaves these coordinates unchanged.

The responsibility lies with the splice (unrelaxed PDBFixer output), not with Dock2MD or Meeko. The build report checked only C–N junction lengths, which is why the defect passed.

### Consequence

DD-316's evidence that the modelled-loop route *prepares* stands; what was prepared is a structure with impossible geometry. That GROMACS minimisation might repair it was not measured. It should not be used as a docking receptor or cited as a well-formed modelled 4EY7.

For the DD-384/385 live chain, the TER-split variant A was used instead. That is the other remedy that Dock2MD's chain-gap refusal offers. Building loops with a modelling tool that relaxes them, and checking more than bond lengths, is left to whoever next needs a whole-chain 4EY7.

### Reproduction

`mk_prepare_receptor.py --read_pdb <cleaned receptor> -o out -p -a --default_altloc A`, the arguments `docking_runner.py` uses, on `md_pharmacophore_live_2026-10-16/docking_modelled/receptor_autobox_cleaned.pdb`. The log is `docking_modelled.log` beside it.

Related: DD-154, DD-311, DD-316, DD-384, DD-385.

---

## DN-038 — `box --ligand-resname` and `prepare-complex --ligand-resname` treat a BioLiP-excluded ligand differently; the three-character-prefix merge in the MD interaction path is already refused (DD-376) and cannot arise in the UOX inputs

**Date:** 2026-10-20. **Status:** recorded, no code change. Raised by the 0142946 release qualification (F-D3, case D-07) and by the review of DD-367.

### Finding 1: the two overrides disagree (F-D3)

`prepare-complex --ligand-resname FOL` accepts a ligand that the BioLiP artifact list excludes (FOL in VAL-004). `box --ligand-resname FOL` refuses the same ligand and asks for the full selector `A:FOL:161`; its error message says so. The difference is where each command looks: a bare name given to `box` is matched only among the residues that survive the BioLiP exclusion (`receptor_ligand_extraction.py`), while a qualified selector bypasses that exclusion. Neither command produces a wrong result.

Making the two behave alike would change a command line that works today. Making `box` accept a bare name for an excluded ligand drops the exclusion for that command; making `prepare-complex` demand the selector breaks command lines that ran before. No existing run needs either change, so neither is made.

### Finding 2: the prefix merge (DD-367) is refused on the MD path

PDB files carry a residue name in three characters, so an OpenFF ligand `MOL0` appears to PLIP as `MOL`. On the MD interaction path, `trajectory_interactions._ligand_own_sites` matches PLIP sites on the residue name alone, so a hetero residue `MOL` would have been summed into the ligand's fingerprint. DD-376 closed that: more than one matching site now raises `AnalysisError` ("Refusing to merge them into one fingerprint"). In `plip_runner`, `select_site` compares the name exactly and refuses more than one match, and the `[:3]` truncation applies only to the ligand's own atoms in `select_ligand_site`.

The UOX files (`UOX_LAUNCH_PACKAGE_2026-09-08/inputs/production_configs/*/complex.pdb`, four runs) hold the ligands `AZ1` (arm 1) and `AZ0` (arm 2), three characters each, with water as the only other hetero residue. The check covers those input files only. The MD frames also contain protein residue variants (HID, HIE, HIP), solvent and ions, which that scan does not see; they were not scanned, and the refusal above would stop a clash. The UOX analysis ran from `3e3a7fb`, before DD-367, so the DD-367 code did not run on it. A four-character name can arise from the OpenFF route (`MOL0`, `MOL1`), which the UOX campaign does not use.

### Consequence

Nothing about the UOX campaign or the paper's systems changes, and no code change is needed for the prefix case: DD-376 already refuses it.

### Reproduction

`grep '^HETATM' <complex.pdb> | cut -c18-21 | sort -u` on each file named above.

Related: DD-276, DD-367, DD-376, DD-390.

---

## DN-039 — `export-dataset` stops here: what it promises, what is deferred, and what is out of scope

**Date:** 2026-10-23. **Status:** recorded scope boundary, no code change by this note (the documentation fixes it found are DD-428). Written at the owner's request to bring the dataset-export work to a stopping point without turning it into a separate product.

### What the export promises

`export-dataset` turns a finished `run` into a bundle that a researcher can inspect and load: compound and pose rows with status, score, SMILES, scaffold and activity labels; binary and graded interaction matrices with a shared schema; typed pharmacophore points; optional MD occupancy for the poses that were simulated; and a manifest and card that say where every number came from. That contract was checked on 2026-10-23 on a real 120-compound AChE run (`pharm_fix_eval_2026-10-22/R_d1`, `origin/main` `b1e1483`):

- every `(identifier, pose)` key is unique;
- the binary and graded matrices share rows, row order and the schema's column order;
- every one of 5,980 matrix cells agrees with the run's `interactions.csv`;
- the 5 failed compounds are rows with their labels but are not in the matrices;
- labels and `pchembl_median` equal the ChEMBL files';
- two exports of the same inputs are byte-identical.

The multi-pose, MD, resume and empty-input paths are covered by DD-421, DD-384, DD-401, DD-407, DD-414 and DD-405 and their tests.

The export does **not** promise that its features improve a model or that its pharmacophore query retrieves actives. On AChE, interaction features added nothing to ECFP4 (DD-370, `EV-BENCH-265`), and the one screening test of the query could not be answered (DD-409, `EV-BENCH-268`, `EV-BENCH-269`). The card and USAGE say both, and DD-428 adds the known class mismatches with Pharmit.

### Deferred (worth doing; not required for the export to be useful)

1. **Fix DD-420 and DD-422 in the query.** On AChE, only an oracle run-time snap-and-merge of hydrophobic points restored own-pose retrieval (`EV-BENCH-271`, 0.17 to 0.82). DD-424 tried to do this without the oracle and failed its frozen specificity criterion (G6; `EV-BENCH-272`). A further attempt needs a new written addendum and, because the first draw shaped the design, a fresh held-out draw.
2. **DD-427**, the nitro `NegativeIon`. It matters only once a query uses negative-ion points.
3. **The DD-409 enrichment test on a searchable query.** It is worth running only after item 1.
4. **Whether interaction features help on other targets.** That is a benchmark question, separate from whether the export is correct.
5. **The representative pose instead of pose 1 for the pharmacophore** (DD-423 left this to the owner).

### Out of scope

- Validating every exported feature for every downstream model.
- Showing that interaction fingerprints beat ECFP4 before the export may be used.
- Benchmarking every target, engine or force field as a condition of export.
- Further pharmacophore redesign rounds without a bounded, pre-written acceptance criterion.

Dock2MD's purpose remains docking to MD. The export reuses what a run already wrote.

Related: DD-362, DD-370, DD-384, DD-385, DD-409, DD-420, DD-421, DD-422, DD-423, DD-424, DD-427, DD-428, `EV-BENCH-265`, `EV-BENCH-269`, `EV-BENCH-271`, `EV-BENCH-272`.

---

## DN-040 — Validation D's ranking claim stays supplementary; no fresh 2D-similarity arm is added before submission

**Status: DECIDED — do not implement (2026-10-31).** Considered after the manuscript-readiness review of 2026-10-30 and an independent Opus review. Promote to a DD only if the question recurs.

**Question.** Validation D reports that fusing docking score with interaction-fingerprint similarity to the co-crystal ligand raises median BEDROC(20) by +0.065 on 20 DEKOIS 2.0 targets (p 0.0266, co-crystal ligand excluded; `EV-BENCH-258`). ECFP4 similarity to that ligand alone gains more (+0.205 over docking alone, post hoc; `EV-BENCH-262`), and Experiment B reuses the same docking. Should a pre-specified 2D-similarity arm and a similarity-capped active subset be added?

**Decision.** No. The ranking result is reported as supplementary and non-confirmatory, in the wording of `EV-BENCH-262`: the gain is not specific to interaction information, and no improved virtual screening is claimed.

**Why.**
- A pre-specified arm cannot be pre-specified on DEKOIS: those results are known, so any arm designed on them is post hoc, exactly as the existing B arms are.
- With about 13 actives per target, a similarity cap leaves too few actives for a stable BEDROC.
- A real test needs fresh targets and days of docking, which is disproportionate for a secondary claim whose headline the paper does not need.
- The only outcome that would change the manuscript is the interaction arm beating the docking-plus-ECFP4 blend on a capped set with an interval above 0, and even that would support only "complementary to 2D similarity".

**Revisit if** the manuscript is to claim ranking value, or a fresh target set with a pre-written acceptance criterion becomes available.

Related: DD-355, DD-359, `EV-BENCH-257`, `EV-BENCH-258`, `EV-BENCH-262`.


---

## DN-041 — Two optional pre-submission studies are not run: a CONECT-stripped Validation G Arm 1/3 re-run, and a wrong-pose MD control

**Status: DECIDED — do not implement (2026-10-31).** Considered after the readiness report listed both as optional extras, with an independent Opus review. Promote to a DD only if the question recurs.

**CONECT-stripped re-run of Arms 1 and 3.** No sentence the manuscript is allowed to write depends on Arms 1 or 3 being coordinate-only. `PUBLICATION_SCOPE.md` already excludes "de novo chemical perception from coordinates" and any claim about chemistry quality "without a template: no arm measured it". The allowed claims are agreement with the CCD protonation state (103 vs 49), no heavy-atom difference detected (103 vs 102) and no difference from template-aware preparation; the last two are conservative for Dock2MD, because the supplied bond orders helped Open Babel. A re-run could only add a new superiority claim, which `EV-BENCH-277` forbids today, so it is a new study, not a blocker. Cost if wanted: only Arm 1 (Arm 3 is the same call on the same input), about 6 hours on an idle host. What it could change: if Arm 1 falls clearly below 102 under V1, a new "coordinate-only perception fails, CCD templating does not" claim becomes available. The manuscript carries a limitation sentence instead: Open Babel (Arms 1, 3 and 5) read a PDB whose CONECT records carried the CCD bond multiplicity, so these comparisons measure protonation handling and template use, not coordinate-only perception, and the shared input favours Open Babel (DD-457).

**Wrong-pose control for the MD contact-persistence result** (4 systems x 3 replicas x 5 ns from poses more than 4 A from the crystal pose, about 9 GPU-hours on one L4). The manuscript never claims that MD tells correct poses from incorrect ones: `PUBLICATION_SCOPE.md` says "MD execution != physical or biological correctness" and excludes universal MD correctness, `LIMITATIONS_VALIDATION.md` claims only persistence of the recorded contacts over 5 ns in three replicas, and `EV-BENCH-276` itself lists anything about docked poses as not shown. The control is required only for a pose-validation claim, and none is made. The limitation sentence: all simulations start from crystallographic or corpus poses and include no incorrect-pose control, so they show that a prepared system runs and keeps its recorded contacts over 5 ns, not that MD distinguishes correct from incorrect poses; contact persistence is not pose fidelity (in one VAL-004 replica the ligand moved 0.87 nm while its anchoring salt bridge held). The starting pose of VAL-003 should be stated beside VAL-004, VAL-006 and VAL-010.

**Revisit if** the manuscript is to claim coordinate-only perception quality, or that MD distinguishes poses.

Related: DD-446, DD-457, `EV-BENCH-231`, `EV-BENCH-276`, `EV-BENCH-277`.

---

## DN-042 — No stereo self-check is added for native-chemistry poses; the DD-242 gate needs the engine's input ligand as a reference

**Status: DECIDED — do not implement (2026-11-01).** Issue #483 step 2, decided on the maintainer's delegation after an independent Opus review. Promote to a DD only if the question recurs.

A pose from an engine that declares native chemistry (rDock/rxDock, GOLD; Glide is refused by `build`) and is built with no separate reference skips `AtomMapper` and `CoordinateTransfer` (`engine.py`, `_reconstruct_md`), hence the stereo and E/Z gate of DD-242. The scope is documented in the README and `docs/FEATURES.md`. The question was whether to add a check of the pose's declared stereochemistry against its coordinates.

**No such check is meaningful.** A check needs two independent sources, and these poses have one. The parsers read the SDF with `Chem.SDMolSupplier(removeHs=False)`; RDKit perceives chirality and double-bond geometry from the 3D coordinates and ignores the molfile parity, chiral-flag and wedge fields. Experiment (RDKit 2025.09.5, a molecule with one stereocentre and one double bond, embedded in 3D): setting every atom parity to 2, the chiral flag to 1 and every bond to a wedge left the CIP labels unchanged (S, E); mirroring the z coordinates flipped the centre (S to R). The rxDock fixture writes parity 0 throughout. A self-check would compare the coordinates with themselves.

**What does give the gate:** supply the engine's input ligand (the molecule that was docked) as the reference, with `-l`. The pose is then built on the reference-chemistry path and DD-242 runs. The README states this.

**Not established:** whether GOLD's ligand flip options (pyramidal nitrogen, amide, ring corners) can change stereochemistry relative to the input ligand, which only the reference path would detect. Not checked: near-planar centres on the native path.

**Update 2026-11-02 (real GOLD 5.3.0 files, `EV-BENCH-285`).** GOLD does write a parity value: on the one stereocentre of a 67-atom ligand the molfile atom block carries parity `2` in all 10 solution files, unlike the rxDock fixture's zeros. The stereochemistry of all 10 poses equals the docked input's (identical isomeric SMILES, centre S), so no flip was observed. This does not change the decision: the parity is constant across ten different coordinate sets, so it is consistent with being copied from the input or derived from the coordinates, and the experiment above shows Dock2MD (through RDKit) ignores it and perceives stereo from coordinates. One ligand with one stereocentre cannot show that GOLD never flips; it only means no evidence for a native-path check has appeared.

**Revisit if** a native-chemistry engine is shown to alter stereochemistry relative to its input, or a fixture shows parity fields that carry information the coordinates do not.

Related: issue #483, DD-242, DD-217, `EV-BENCH-222`.

---

## DN-043 — The identity gate's degree tolerance stays at 4: it is the tolerance for one relocated bond, not for two edges

**Status: DECIDED — do not change (2026-11-01).** Issue #488, decided on the maintainer's delegation after an independent Opus review and a re-run of its experiment. No behaviour changes. Promote to a DD only if a real compound is found whose only obstacle is this tolerance.

`AtomMapper._MAX_DEGREE_SEQUENCE_DELTA` is 4 and `_MAX_RING_COUNT_DELTA` is 1 (`chemistry.py`). DD-199's text and an older code comment said the tolerance is "exactly one mis-perceived edge", which changes the summed degree-rank difference by 2; the constant is 4.

**What the numbers mean** (brute force over every single and double perturbation of aspirin, naphthalene, a cyclopropyl-alkane, donepezil, imatinib and two others, using `ConnectivityMatcher.degree_sequence` and `ring_count`):

| Perturbation | Degree delta | Ring delta |
|---|---|---|
| One spurious or one missing bond | exactly 2 | 0 or 1 |
| One relocated bond (one true bond missed, one spurious bond elsewhere) | 0, 2 or 4 | 0 or 1 |
| Two spurious bonds | 4 | 2 |
| Two missing bonds | 4 | 0, 1 or 2 (2 when both are ring bonds, which the ring gate refuses) |

A relocation is the most plausible single perception error, and it can reach a degree delta of 4; a tolerance of 2 would refuse genuine relocations. Two spurious bonds reach 4 but change the ring count by 2 and are refused by the ring gate. The earlier code note that a relocation could change the ring count by 2 was wrong: edges and vertices are fixed and components change by at most 1. So 4 is the right value for "one perception error", and DD-199's "one edge" describes the addition or removal case.

**Residual:** two missing bonds, at least one acyclic, pass the gate (degree delta 4, ring delta at most 1). The Step 1 and Step 2 matches that follow still have to succeed; whether they reject such pairs was not tested.

**Pinned** by `tests/regression/test_dd199_atommapper_permissive_matching.py::TestIdentityGateTolerance` (the constants, add/remove = 2, relocation at most 4 with ring at most 1 and 4 reached, two additions refused by the ring gate).

**Revisit if** a compound is found where the two-missing-bonds residual lets a wrong pair through, or whose only obstacle is the degree tolerance.

Related: issue #488, DD-199, DD-196, DD-460.

---

## DN-044 — Run-engine F-R6 (out-of-order results lost on a kill) and F-R3 (cores not handed to the last engines) are not fixed before the first release; the cost is documented

**Status: DECIDED — defer the code, record the bound (2026-11-02).** Issue #430, decided on the maintainer's delegation after an independent Opus review of the code and the frozen designs. Promote to a DD, with live evidence, if a campaign loses meaningful work to it.

**F-R6.** `_run_candidates_parallel` (`src/dock2md/run_engine/coordinator.py`) applies results strictly in discovery order: a result that arrives behind an unfinished earlier compound waits in the in-memory `pending` dict (`while next_order_position in pending`) and is lost if the process is killed. `--resume` then re-docks those compounds; it does not lose or duplicate them (the summary CSV is the resume source of truth, DD-058E decision 3, and DD-414 / DD-435 refuse torn per-compound states). So the loss is compute, not correctness. The loss is not bounded by the worker count: one pathologically slow compound can hold every result after it. The 0.4.0 release qualification (R-02) observed 5 compounds re-docked.

**Why no code change now.** Every fix either adds a checkpoint artefact beyond what DD-058E decision 3 chose (the summary CSV as the resume ledger, "no new checkpoint file for the non-ranking case"; the ranking case already has its own state file) or reverses DD-058C's frozen per-artefact ordering table. The smallest safe design found is a spool of held results (one file per candidate index, written with tmp plus `os.replace`, deleted after `_apply_result`, JSON not pickle, loaded by resume for indices absent from the summary and applied in order, malformed files re-docked). It reverses decision 3, needs a DD and a live kill-and-resume run, and has an unverified premise (that every `CompoundResult` field is JSON-safe). Applying results in completion order would break the pinned workers=1 versus workers=N output-order tests (`test_dd395_parallel_chunk_size.py`, `test_dd126_chunk_scheduling.py`). Capping submission run-ahead only bounds the loss and idles workers. That is a poor trade immediately before a public release of frozen infrastructure.

**F-R3.** The engine's `cpu` is fixed in the worker initialiser and all chunks are submitted at once, so engines still running cannot be given the cores freed by finished ones. A per-task `cpu` would need lazy submission and a per-chunk runner override, and running engines still could not grow. DD-395 measured the remaining tail as short. DD-058C has evidence that Vina's result does not depend on `--cpu`; for smina and gnina that was not verified.

**A finding recorded here, not fixed (the file is frozen):** the docstring of `_apply_result` says it is the only writer to `InteractionDatasetWriter`; the property-filter, ADMET and duplicate rejections call `writer.write_summary` directly (`coordinator.py:804, 825, 842`). No behaviour is affected today.

**Test plan if this is ever taken up.** Deterministic: monkeypatch `dock2md.run_engine._worker_execute_chunk` as `test_dd395_parallel_chunk_size.py` does, make chunk 0 slow, raise after K results are held, resume with a counting fake, and assert the resume docks only the unfinished compounds. Live: Vina, about 14 ligands, `--workers 4 --prepare-batch-size 1`, a large flexible ligand first, SIGKILL the process group once `Progress: k/N` shows k at least 4 with compound 0 unfinished, then count summary rows, spool files and `vina` calls on resume against a control on `main`.

**Revisit if** a long campaign re-docks a large share of its work after a kill, or the project takes up a run-engine change for another reason.

Related: issue #430, DD-058C, DD-058E, DD-126, DD-395, DD-414, DD-435, `CHANGELOG.md` known issues (0.4.0).

## DN-045 — Untied alternate-location conformers are recorded, not refused, and `run`/`dock` get no `default_altloc` option yet

**Question (raised by DD-463).** DD-121 justified taking altloc `A` by saying conformer pairs are typically tied at 50/50 occupancy, but the code never reads occupancy. DD-463 now records it. Should `run`/`dock` refuse a receptor whose conformers are not tied, take the higher-occupancy conformer instead, or gain an option to choose?

**Conclusion: none of the three yet. Keep the deterministic tie-break, record the occupancies (DD-463), and revisit on evidence.**

**Why.**
- *Refusing* would stop a run for a receptor that `validate-docking` and every earlier run handled, on the strength of a premise nobody has measured across the corpus. It is a behaviour change in a frozen-adjacent path (receptor preparation feeds the docked result) and would need a corpus count of how many receptors are untied before it is proportionate.
- *Taking the higher-occupancy conformer* changes which atoms are docked against for every untied receptor, so it changes scores and poses; that needs a before/after docking comparison, not an argument.
- *An option* (`docking.default_altloc`) is a new YAML key and CLI flag, a feature with its own DD, and the project's principle is to expose a key only if researchers choose it ("chosen, not reported"). Nobody has yet said they need to; the record now lets them see when they would.
- The Opus probe on corpus 4EY7 found `A` to be the minor conformer for three of four residues (0.43/0.57, 0.45/0.55, 0.44/0.56) and 3HTB nine of ten tied. That is the review's probe, not a committed measurement, so it is a lead and not a finding.

**Revisit if** a committed count over the corpus shows untied altlocs are common, or a docked pose or score is shown to depend on the conformer chosen (the same receptor docked with `A` and with `B`), or a user asks to choose. The first step then is that measurement; the record DD-463 adds is what makes it cheap.

**Unchanged and unverified.** Whether the reconstruction and PLIP path (`docs/USAGE.md` known limitation I) passes every altloc copy through is consistent with the source (no filtering in `plip_runner.py`, `parser.py` or `writer.py` by grep) but was not run on a multi-altloc receptor.

Related: issue #504, DD-114, DD-121, DD-463.

## DN-046 — A DD-199 Step 2 `partial` mapping can cover every atom; its refusal message and its documented meaning said otherwise (wording fixed, behaviour unchanged)

**Found** while root-causing an observation from the DD-461 measurement (2026-11-07): `AtomMapper.map_with_status()` returned `partial` with `matched_count` equal to `reference_heavy_count` for `10YS_A1DCD` (39 of 39). The Step 2 fallback (`_mcs_partial_fallback`, `bondCompare=CompareAny`) ignores bond orders, so it can pair every atom while dropping a bond; the code labels any such result `partial` (a pose whose perceived graph is not an exact isomorphism of the reference), which is deliberate and stays.

**Two defects of wording, not of outcome.** (a) `AtomMapper.map()` then raised "...so 0 reference atom(s) could not be placed:" followed by an empty list, which is untrue; the recorded 2026-11-02 refusal text for `10YS_A1DCD` has this form. (b) The `MappingResult` docstring defined `partial` by atom count, which an N/N partial contradicts, and `match_fraction` is 1.0.

**Decision.** Keep the `partial` label and the refusal (an inexact graph match must not be accepted). `map()` now says that every atom can be paired but the perceived bonds are not the reference bonds when nothing is unmatched; the docstring now defines `partial` as "not an exact bond-graph match" and warns against inferring completeness from the count. No recorded outcome changes (EV-BENCH-222, -279 unchanged). Every production caller uses `map()`, which accepts only `complete` (`chemistry.py` `map`), so no consumer treated an N/N partial as complete; callers of `map_with_status()` outside the tests were not found.

**Not done.** The number of reference bonds missing from the perceived graph is not added to the note.

Related: DD-199, DD-460, DD-461, EV-BENCH-279.

## DN-047 — `cofactor_policy: refuse | strip` is not added before 0.5.0: it needs the MD orchestrators and the resume snapshot, which earlier decisions treat as frozen

**Question (MD scope audit, 2026-11-08; pre-finalisation register PF-2.4).** The MD complex route strips non-metal cofactors from the receptor and records the removal (DD-210: a WARNING per named cofactor, an INFO line per other heteroatom residue); the prepared system then does not represent the holo form. Should a `cofactor_policy: refuse | strip` key let a user turn that strip into a refusal, in the way `metal_site_policy: refuse | acknowledge` (DD-201) does for coordination sites?

**Conclusion: not before the 0.5.0 tag. Recorded as a limitation; the owner decides whether the files below may be edited.**

**Why.**
- The policy has to travel from the YAML to the receptor extraction. Measured on `origin/main` 2026-11-09: `derive_protein_only_receptor` is called from `md_run_orchestrator.py` and `md_prepare_orchestrator.py` (and from `redocking_validation.py`), and `metal_site_policy` reaches the run through `md_workflow_config.py`, both orchestrators, `md_resume.py`'s configuration snapshot (DD-329) and `md_provenance_capture.py`. DD-210 and DD-433 both left the orchestrator call sites unchanged for this reason and call them frozen ("needs the frozen `md_run_orchestrator.py` and `md_prepare_orchestrator.py` callers", DD-433); `md_resume.py` is on the frozen list in `CONTRIBUTING.md`. The pre-0.5.0 fixing session's rule is to stop and record when a fix needs a frozen file, not to edit it.
- A new YAML key is a public-configuration change (the YAML interface was closed with three permanent invariants) and needs its own DD, a schema entry and documentation, which is more than a fix.
- Nothing wrong is produced silently today: the removal is logged per cofactor at WARNING and the message says the prepared system will not represent the holo form. The gap is that a user cannot ask Dock2MD to stop instead; the T8 probe found no case in which a cofactor was dropped without a statement.

**What was done instead.** DD-471 refuses, by name and before `pdb2gmx`, residues the force field cannot build (clusters, lipids, sugars, modified residues, DNA), which covers the cases where a missing building block would stop the run anyway. The DD-210 WARNING remains the statement for a named cofactor that is stripped, and the limitation is disclosed in the manuscript's limitations register (L20).

**Revisit if** the owner authorises edits to the two orchestrators and the resume snapshot, or a user needs the refusal. The design then follows `metal_site_policy`: default `strip` so every existing run is byte-identical, `refuse` raises a typed error listing what DD-210 would remove, and the key goes into the DD-329 snapshot so a resumed run cannot change policy.

Related: DD-201, DD-210, DD-329, DD-433, DD-471, issue none; `MD_SCOPE_AND_CHARMM_GUI_AUDIT_2026-11-08.md` (manuscript repository).

**Update 2026-11-09 (superseded by DD-475).** The owner authorised the edits this note waited on, and the key is implemented as DD-475 with two departures from the design sketched above, both from measurement: it is named `heteroatoms.policy` and it refuses every non-water heteroatom residue that would be stripped, not the DD-210 `cofactor` class. That class is a list of 13 names with no `NAP`, `COA`, `NAG` or `SIN`, and it fires on none of the 22 corpus complex files, including the two that carry `NAP`. The text above is kept as written.

## DN-048 — `compare` stays an uncorrected pairing RMSD; the symmetry-corrected value is `validate-docking`'s

**Question (fresh-install review of 2026-11-12, F5).** `dock2md compare` pairs the ligand atoms of two complexes by name (or, when names do not all match, by perceived connectivity) and reports a heavy-atom RMSD that is not corrected for symmetry-equivalent atoms, while `validate-docking` has reported a symmetry-corrected value since DD-214. For a symmetric ligand (a flipped ring, a rotated carboxylate) `compare` can therefore report a larger number than `validate-docking` for the same pair. Should `compare` use the corrected value too?

**Conclusion: not now. Documented instead; revisit on demand.**

**Why.**
- Nothing is silently wrong. `compare` prints how it paired the atoms (`method`), and the value is an upper bound for a symmetric ligand. Its help text and `docs/USAGE.md` now say so and point to `validate-docking` (#577).
- Using the corrected value changes a reported number, and `compare` has no bond graph of its own to correct with: it reads atoms from two PDB files, so it would have to build a molecule from perceived connectivity first, and a wrong perception would then change the number silently in the other direction. `validate-docking` works from the ligand's own chemistry (DD-214), which is the safer place for the correction.
- The two commands answer different questions (the same compound built by two pipelines versus a pose against a reference), so one reported value is not obviously the right one for both.

**What was done instead.** `compare --help` and `docs/USAGE.md` state that the value is not symmetry-corrected and name `validate-docking` for the corrected one.

**Revisit if** a user needs a corrected `compare`; the design would then reuse `symmetry_corrected_rmsd` on molecules built from the pairing the command already prints, report both numbers, and keep the uncorrected one as the headline until a DD says otherwise.

## DN-049 — `prepared_receptor_sha256` stays audit-only: it is recorded in `run_manifest.json` and is not part of the resume fingerprint

**Question (pre-0.5.0 review of 2026-11-17, P6).** DD-491 records, when Meeko had to build a residue template from a definition it downloaded from rcsb.org, the SHA-256 of the receptor PDBQT it produced (`run_stage.receptor_preparation.meeko_templates.prepared_receptor_sha256`). Should that hash also be compared on a resume (a field of `run_provenance.json`, the resume fingerprint), so that a run is refused when the receptor the second invocation prepares differs from the one the first prepared?

**Conclusion: no. The hash stays in `run_manifest.json`, where it is evidence, and is not a resume condition.**

**Why.**
- The hash does not exist when the fingerprint is written or checked. A fresh run writes `run_provenance.json` before the receptor is prepared (`run_engine/coordinator.py`, the `RunProvenance.capture(...).write(...)` call, then `prepare_receptor` a few dozen lines later), and a resume compares it (`check_compatible`) before that too. The fingerprint holds what an invocation is *asked* to use (receptor path, box, engine settings); the hash is an *output* of preparing the receptor, and it depends on a remote file.
- Comparing it therefore needs one of two changes, and both touch the resume machinery that is frozen (infrastructure freeze): move the compatibility gate behind receptor preparation, so a resume that is going to be refused has already run Meeko and fetched the definition; or write the hash into `run_provenance.json` after the first invocation's preparation, which breaks the rule that the file is written once and afterwards receives only the completion stamp (`mark_run_completed`, DD-135). An interrupted run writes no manifest, so there is no other place the first invocation's hash could be read from on resume.
- There is no evidence that the hash varies. DD-491 recorded that all 19 local runs of FAD receptors gave one md5; the record exists so that a difference would be visible if it ever happens, not because one was seen.
- A refusal would give the user nothing to change: the cause would be a remote file, and the only remedy is to start the run again.

**What was done instead.** DD-491 records the hash and the residues in the manifest, so two runs of the same receptor can be compared after the fact. A manifest is written only on success (the record is absent for a run that failed), and nothing is added for a receptor whose residues Meeko already knows.

**Revisit if** two preparations of the same receptor are shown to produce different hashes, from a changed rcsb.org definition between the invocations of one run or between two runs. The design would then write the hash into `run_provenance.json` after preparation, compare it at the next resume after the receptor is prepared again, name the residues in the refusal, and carry its own DD stating the change to the write-once rule and the evidence that it was needed.

## DN-050 — Ligand-protein steric overlap outside covalent distance is not checked (gap found by `EV-BENCH-312`; **promoted to `DD-498`, implemented in PR `#606`**)

**Question (2026-11-19).** Should `build`, `md prepare` or `dock` refuse or warn when a ligand atom lies closer to a protein heavy atom than van der Waals contact allows, but farther than the covalent-contact check of `receptor_ligand_extraction.py` (`_COVALENT_CONTACT_FACTOR` 1.15 of the covalent-radius sum) reaches?

**Evidence.** `EV-BENCH-312`, block 2, class X1: the whole ligand was moved rigidly until its closest atom to a protein heavy atom was 2.0 A away (a severe overlap; the covalent check fired at 1.0 A and did not at 2.0 A). Dock2MD completed `md prepare` silently on 19 of 19 complexes; the tutorial script (17 of 17) and StreaMD (19 of 19) also completed silently; PoseBusters 0.6.5 flagged `minimum_distance_to_protein` on 26 of 26.

**Original status (2026-11-19): open.** No code was changed when this note was opened. Options considered: (a) a minimum-distance check with refuse or warn, with a threshold chosen from the corpus so that hydrogen-bond contacts (about 2.5 to 3.0 A) are never refused; (b) an optional PoseBusters call; (c) leave overlap to PoseBusters or the user and say so in the documentation.

**Resolution (2026-11-20): promoted to `DD-498` (PR `#606`, `678f83cf`, verified in `EV-BENCH-313`).** Implemented option (a) as a typed pre-solvation steric overlap refusal (`src/dock2md/steric_clash.py`, threshold `< 0.75` of the sum of van der Waals radii matching PoseBusters' `clash_cutoff: 0.75`, calibrated in `validation/pre050_verification_2026_11_20/a1_steric_calibration_2026-11-20.{py,json}`). Post-fix C2 Route D verification (`EV-BENCH-313`) closed class X1 from `19/19` silent completions to `19/19` fault-named refusals with `0/19` false positives on fault-free controls. See `DD-498` in `docs/decisions/DESIGN_DECISIONS_part8.md` for the authoritative specification.
