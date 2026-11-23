# The AMBER/GAFF2 MD Workflow in Dock2MD

**Scientific equivalence to conventional practice, not an
approximation of it.** This document answers the same question
`docs/MD_CHARMM36_CGENFF_WORKFLOW.md` answers for CGenFF, for the
AMBER/GAFF2 ecosystem instead: when Dock2MD parameterizes a ligand for
GAFF2-based MD, is the result the same thing a researcher would get by
hand through AmberTools, or a shortcut? The evidence here is unusually
direct, because this pathway has its own internal history: Dock2MD
initially *did* hand-roll the conventional AmberTools command sequence
directly, then replaced that implementation with a thin wrapper around
a mature, peer-reviewed tool once a real, evidence-based comparison
showed the wrapper was strictly better along every measured axis. That
replacement, and the evidence behind it, is itself part of this
document's case for equivalence.

Scope note: this document covers the AMBER/GAFF2 parameterization and
preparation pathway specifically. The CHARMM36/CGenFF pathway is
documented separately in `docs/MD_CHARMM36_CGENFF_WORKFLOW.md`; the
architecture both pathways share (`PreparationEngine`, `ExecutionPolicy`,
`SimulationEngine`, `AnalysisEngine`) is documented in
`docs/MD_ARCHITECTURE.md`; CLI/YAML usage is documented in
`docs/USAGE.md` §8c and is not repeated here.

---

## 1. The conventional workflow this replicates

A researcher preparing a novel small-molecule ligand for GAFF2/AMBER
MD by hand today runs, roughly, the following AmberTools sequence:

1. `antechamber` — assigns GAFF2 atom types and AM1-BCC partial charges
   to the ligand, given its structure and net charge.
2. `parmchk2` — checks the assigned parameters against AMBER's GAFF2
   parameter database and flags any missing/analogized bonded terms
   (reported as a penalty score, conceptually the same idea as CGenFF's
   penalty scoring, from an independent ecosystem).
3. `tleap` — assembles the final parameter/topology files, reporting a
   summary of errors, warnings, and notes.
4. A separate export step (historically ParmEd, or a hand-written
   converter) to translate the AMBER-native `prmtop`/`inpcrd` pair into
   GROMACS `.top`/`.gro` format.
5. Manual merge into a receptor topology, coordinate handling, and
   `.top` editing — the same manual system-assembly burden the CGenFF
   pathway has, independent of which force field produced the ligand
   parameters.

This is the real tool sequence Dock2MD's GAFF2 pathway automates.

---

## 2. What Dock2MD actually does — and its own internal equivalence test

**The first implementation (DD-064A) hand-rolled exactly this sequence
directly** — a `GAFF2Backend` calling `antechamber` → `parmchk2` →
`tleap`, plus a custom `AmberToGromacsExporter` performing step 4 via
ParmEd. This was real, tested, working code, verified end-to-end by
hand against a real ligand (PubChem CID 3152) using a freshly installed
AmberTools 24.8 before any Python was written, then implemented and
covered by 11 tests exercising the real binaries with nothing mocked.

**It was then deliberately replaced (DD-064A-R)** — not because it was
broken, but because a real, head-to-head, same-fixture comparison found
that ACPYPE (Alan W. Silva & Wim F. Vranken, *BMC Research Notes* 2012,
5:367), a mature, peer-reviewed, widely used tool that already wraps
this exact `antechamber`/`parmchk2`/`tleap` sequence plus GROMACS
export in one command, produced **identical chemistry** faster and in
less code:

| Criterion | Hand-rolled `GAFF2Backend` (DD-064A) | `ACPYPEBackend` (DD-064A-R) |
|---|---|---|
| Real wall time, CID 3152 | 121.4 s | 74.7 s |
| Code size | 310 non-blank lines across 2 files | 227 lines, 1 file (27% smaller) |
| GAFF2 force-field version reported | same | same |
| Non-zero-penalty bonded terms found | 2 | 2 (identical) |
| Atom count | 57 | 57 (identical) |
| Charge-integrity closure | declared net charge never independently verified against the summed per-atom output (a real DD-063B Invariant 6 gap) | measured a real ~0.001 e AM1-BCC residual and redistributed it to exact neutrality automatically |
| GROMACS export | separate exporter, ParmEd dependency | ACPYPE's own `-o gmx` output, read directly, no separate exporter |

This is the concrete, quantified evidence this document's equivalence
claim rests on: **Dock2MD's current GAFF2 pathway is not merely
"inspired by" the conventional AmberTools sequence — it was tested
side-by-side against a from-scratch reimplementation of that exact
sequence, on the same real ligand, and found to reproduce the same
chemistry while being measurably faster, smaller, and more correct on
charge integrity.** The replacement itself is a direct, evidenced
application of DD-063A's own governing philosophy — Dock2MD should wrap
a mature tool rather than reimplement orchestration that tool already
provides — being tested against the project's first attempt and found
to hold.

**`ACPYPEBackend.parameterize()`** (`src/dock2md/acpype_backend.py`)
runs exactly one real subprocess: `acpype -i ligand.sdf -c bcc -a gaff2
-n <net_charge> -o gmx -d`, then parses ACPYPE's real, unmodified log
output (`acpype.log`, `leap.log`, penalty lines, the charge-rebalance
note) for provenance. `to_gromacs_topology()` reads ACPYPE's own
already-produced `ligand_GMX.itp`/`ligand_GMX.gro` directly — no second
tool, no re-derivation.

---

## 3. Preserved chemistry

The same no-re-perception invariant applies here as for CGenFF
(DD-063A, DD-063B Invariant 2): GAFF2 atom typing and AM1-BCC charge
assignment are ACPYPE's/AmberTools' job, consumed by Dock2MD exactly as
produced, never re-derived. One real investigation was performed and
resolved before trusting ACPYPE's internals: `ACPYPE.getChirals()` was
traced directly in the installed `topol.py` source and confirmed to
exist only for CNS-format output classification (its own docstring
states `"for CNS only!"`) — its result never feeds back into the
GROMACS/AMBER topology Dock2MD actually consumes, confirmed by direct
source inspection rather than assumed safe from the tool's public
interface alone.

`AmberToGromacsExporter`'s enforcement of DD-063B Invariant 5
(topology-coordinate correspondence — comparing native atom count to
exported `.gro` atom count) carries forward unchanged into
`ACPYPEBackend.to_gromacs_topology`, which reads the real NATOM value
directly from the native `prmtop`'s `%FLAG POINTERS` section and
compares it against the exported `.gro`'s own atom count, raising
`ParameterExportError` on any mismatch.

---

## 4. Parameter provenance

Every provenance field on `NativeLigandParameters` is a required
constructor argument, never an optional field silently left unset —
directly motivated by DD-058F1's own history (`dock2md_version` was a
real schema field left unpopulated at three construction sites before
that checkpoint closed it; the same discipline is applied here from the
start). Two independent version axes are captured separately, the same
shape DD-064C later found independently necessary for CGenFF: the
AmberTools *package* version and the GAFF2 *force-field* version vary
independently and are recorded as two separate fields, not conflated.

AmberTools binaries have no reliable `--version` flag (`tleap --version`
prints an option-parsing error, not a version string) — confirmed
directly, not assumed. `ACPYPEBackend._probe_ambertools_version` uses
`conda list --json ambertools` as the reliable version source instead,
falling back to the literal string `"unknown"` (never silently omitted)
if conda is unavailable.

**Penalty scores are preserved verbatim.** `parmchk2`'s own
`"same as X, penalty score= N.N"` output is captured directly into
`NativeLigandParameters.parameter_quality_notes`, and `tleap`'s own
summary line (`Exiting LEaP: Errors=N; Warnings=N; Notes=N`) is
captured verbatim into `backend_run_diagnostics` — `Errors>0` raises
`ParameterizationError` immediately, since a real `tleap` error means
the topology was not actually assembled correctly.

---

## 5. Coordinate handling

`ACPYPEBackend.parameterize()` writes the ligand to
`workspace/ligand.sdf` from whatever RDKit molecule conformer it is
given, meaning its coordinate output *does* follow the caller's input
conformer — unlike the CGenFF pathway, where the pre-obtained `.mol2`
always wins regardless of what conformer is passed. This distinction
was confirmed directly, not assumed, during DD-065's manual verification:
the same real docked-pose molecule produced ACPYPE output at the real
docked coordinates, while the reference CID 3152 fixture (a generic
PubChem conformer) produced output at that conformer's own arbitrary
coordinates. Because this behavior is backend-specific and not
guaranteed, `PreparationEngine` applies the same uniform,
backend-neutral `topology_merge.inject_ligand_coordinates` step to
every backend regardless — confirmed structurally never to branch on
`backend_identity` — rather than relying on any one backend's
particular coordinate-passthrough behavior (see
`docs/MD_ARCHITECTURE.md` and `docs/MD_PROBLEMS_SOLVED.md` for the
quantified ~15% system-size consequence of skipping this step).

---

## 6. Topology generation and validation performed

Unlike the CGenFF pathway, GAFF2/ACPYPE requires no separate rename/
`.top`-text-rewrite step — ACPYPE's own `-o gmx` output already carries
consistent, self-referencing filenames, and `to_gromacs_topology()`
reads it directly. The one real structural investigation performed
before adopting ACPYPE as the sole implementation was whether it could
correctly replace `PreparationEngine`'s eventual consumer role without
a materially different architecture — resolved by also investigating
and rejecting BioSimSpace as an alternative: direct inspection of the
installed `BioSimSpace._SireWrappers.Molecule` class found no RDKit
interoperability of any kind (no `fromRDKit`/`toRDKit`, only an
outward-only `.smiles()` method), meaning adopting it would require
re-reading already-validated chemistry through Sire's independent
parser — the same risk class DD-001 measured as dangerous for
OpenBabel (0 of 12 aromatic atoms recovered correctly, ~42% of bond
orders wrong, on a real fixture). This was a real, evidence-based
rejection, not an assumption.

Every prepared system, GAFF2 or CGenFF, then passes through the same
real, decisive GROMACS validation gate described in
`docs/MD_ARCHITECTURE.md`: `solvation.validate_with_grompp`, a real
`gmx grompp` run against the fully merged, solvated, neutralized
system.

---

## 7. Limitations, stated candidly

**AmberTools/ACPYPE's `sqm` semi-empirical QM step is not thread-count
controllable from Dock2MD.** Confirmed directly via process inspection
(`ps`: 14 threads, ~850% CPU on a 14-core machine) — `acpype`'s
internal `sqm` call auto-parallelizes via OpenMP/BLAS with no CLI flag
of its own to bound it. This is deliberately left as an
environment-level concern (bound with `OMP_NUM_THREADS` etc. in the
calling shell) rather than hardcoded into `ACPYPEBackend` as a package
default — an explicit, corrected decision: an early fix that hardcoded
a `max_threads` default inside the backend was reverted once it was
recognized as baking a specific machine's tuning into the package
itself.

**No universal default between GAFF2 and CGenFF is designated.**
Consistent with the same non-decision DD-064B made for OpenFF: which
force-field ecosystem is "right" for a given project is a scientific
judgment the researcher makes, not one Dock2MD's architecture forces —
both are equally first-class `ParameterizationBackend` conformers.

**AM1-BCC charge assignment carries the same well-documented,
field-level accuracy characteristics as any AM1-BCC-based charge
scheme** — a general characteristic of the method (not a Dock2MD
limitation), consumed as-is per this pathway's own no-re-perception
invariant, and not adjudicated or improved upon inside Dock2MD.

---

## 8. Downstream compatibility

The `.itp`/`.top`/`.gro` files ACPYPE produces integrate with
`PreparationEngine` identically to the CGenFF pathway
(`docs/MD_ARCHITECTURE.md`), with `ExecutionPolicy` (DD-066) applying
GAFF2/AMBER's own documented non-bonded convention — plain cutoff
scheme, `DispCorr=EnerPres` — as opposed to CHARMM36's force-switch
treatment, following each force field's own established practice
rather than one Dock2MD-invented default for both.

---

## 9. Validated at scale / real example

`examples/protein-ligand-basic/amber/` is a fully self-contained,
bundled, runnable example (T4 lysozyme L99A/M102Q + JZ4 ligand, PDB
entry 3HTB — Boyce, Mobley, Rocklin, Graves, Dill & Shoichet, 2009),
including a complete, real, executed `run_output/` tree — every
intermediate ACPYPE, GROMACS, and analysis artifact from a real run is
present in the repository, not just documented. This is possible for
GAFF2/ACPYPE (unlike CGenFF) precisely because AmberTools/ACPYPE
output carries no comparable redistribution restriction. Measured real
runtime: roughly 17 to 24 minutes end-to-end at the shipped protocol (8 threads, no
GPU; two recorded runs, varying with machine and load), with parameterization and preparation together completing in
under 10 seconds — essentially all wall-clock time is the real GROMACS
MD stages, not the parameterization step this document concerns
itself with.

---

## Evidence trail

Findings in this document trace to `docs/DESIGN_DECISIONS.md` DD-001
(the OpenBabel/geometry-inference risk measurement, reused here as
evidence for the BioSimSpace rejection), DD-058F1 (the provenance-
optional-field precedent), DD-063A, DD-063B, DD-064A (the original
hand-rolled implementation), DD-064A-R (the ACPYPE replacement and its
head-to-head evidence), and DD-066 (`ExecutionPolicy`'s GAFF2/AMBER
non-bonded treatment). Implementation detail is in
`docs/MD_ARCHITECTURE.md`; the shared pipeline architecture and the
full backend-comparison methodology are documented further in
`docs/MD_VALIDATION_EVIDENCE.md`; the real, bundled, executed example is
`examples/protein-ligand-basic/amber/`.
