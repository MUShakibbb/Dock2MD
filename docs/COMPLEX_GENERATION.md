# Complex Generation in Dock2MD

**Dock2MD's core scientific differentiator.** Every other subsystem —
docking-engine orchestration, PLIP interaction analysis, fingerprinting,
ADMET filtering, ranking — exists to feed or consume one thing: a
chemically faithful, MD-ready protein–ligand complex, reconstructed
from a docking engine's raw pose output. This document describes how
that reconstruction actually works, what it guarantees, how it compares
to established tools, and what it's for.

Scope note: this document describes the reconstruction *pipeline*
(docked pose → chemistry reconstruction → coordinate transfer →
receptor merge → output PDB). It does not describe docking itself
(engine orchestration, scoring, box setup) or the downstream
interaction/fingerprint/ranking subsystems, which are documented
separately in `USAGE.md`.

---

## 1. The problem this solves

Docking engines are excellent at search and scoring, and poor at
chemistry. AutoDock Vina and its derivatives (Smina, GNINA, AutoDock4)
work natively in PDBQT — a format that strips a ligand down to
atom-typed coordinates. Bond order, aromaticity, formal charge, and
stereochemistry are **not present** in a raw docked pose at all. A
docking engine hands back *where* the atoms ended up, never *what
molecule they actually are*.

Turning that raw pose into something usable — for visualization, for
MD parameterization, for a publication figure — means answering a
question docking output alone cannot answer: which docked atom is
which chemical atom, and what is it actually bonded to? Get this wrong
and you get a structurally plausible-looking but chemically corrupted
complex: a mis-assigned double bond, a flipped stereocenter, an
aromatic ring silently reduced to alternating single bonds.

This is the exact problem Dock2MD's complex generation pipeline is
built to solve, and solve verifiably — not by guessing from geometry,
but by treating chemistry and geometry as two separate, independently
verified concerns.

---

## 2. The pipeline

```
docked pose (coordinates only)
        │
        ▼
 reference chemistry            (SDF / MOL2 / PDBQT+embedded-SMILES,
        │                        or, for validated engines, the pose's
        │                        own native chemistry)
        ▼
   atom mapping                 (name → positional → graph-isomorphism,
        │                        each cross-checked against the others;
        │                        then a gated perception retry, DD-199)
        ▼
 coordinate transfer            (only XYZ moves; bonds, charges,
        │                        aromaticity untouched)
        ▼
 hydrogen optimization          (MMFF94/UFF, heavy atoms frozen)
        │
        ▼
 bond-topology verification     (reconstructed vs. reference, bond-for-
        │                        bond; refuses to proceed on mismatch)
        ▼
 receptor merge + write         (byte-preserving receptor passthrough +
                                  standards-compliant ligand block)
```

### 2.1 Reference chemistry — never inferred from geometry

For every engine whose native output carries no chemistry (the entire
AutoDock family — Vina, Smina, GNINA, AutoDock4), Dock2MD requires a
chemically authoritative reference: an SDF or MOL2 file, or a `.pdbqt`
reference ligand carrying an embedded `REMARK SMILES` /
`REMARK SMILES IDX` annotation. This reference is parsed once via
RDKit and is the **sole source of truth** for bond order, aromaticity,
formal charge, and stereochemistry for that compound.

A `.pdbqt` reference with no embedded SMILES is rejected outright —
there is no silent fallback to inferring bonds from 3D geometry. This
is a deliberate, evidence-backed decision (see §5): geometry-based bond
perception was tested directly against a real committed fixture and
found to recover 0 of 12 aromatic atoms correctly and get ~42% of bond
orders wrong.

For a small number of engines whose own pose format has been
individually, empirically validated to carry trustworthy chemistry —
currently rDock/rxDock and Schrödinger Glide — the docked pose's own
chemistry is trusted directly, and this step is skipped. This is a
narrow, per-engine allowlist, not a general "any SD-like format is
trustworthy" assumption.

### 2.2 Atom mapping — three cross-checked strategies, then two gated fallbacks

Once a reference molecule and a docked pose both exist, Dock2MD has to
determine which reference atom corresponds to which docked atom. This
is genuinely hard: PDBQT preparation reorders atoms into a ROOT/BRANCH
torsion-tree structure, real files routinely have ambiguous atom names
(every carbon literally named `C`), and there is no format-level
guarantee that two independently-written files agree on either naming
or ordering.

Dock2MD tries three strategies, each stricter than a naive
"best-effort" match:

1. **Name matching.** Direct atom-name correspondence. Ambiguous
   (duplicated) pose names are excluded from consideration rather than
   guessed at.
2. **Positional (file-order) fallback**, for whatever remains
   unmatched — accepted *only* if it agrees with every name match
   already found, and the element sequence matches exactly.
3. **Geometry-perceived connectivity graph isomorphism**, for a pose
   whose torsion-tree reordering defeats positional matching entirely
   (the common real case for any ligand with more than one rotatable
   fragment) — accepted *only* if it, too, agrees with every existing
   name match.

If any two strategies disagree, that is treated as a genuine structural
problem — the wrong ligand paired with this pose, a dropped atom — and
mapping fails loudly with a specific, actionable error. It never
silently guesses. This cross-checking is stricter than a plain
template-assignment approach: a naive match can silently mis-pair
symmetric atoms (two equivalent methyl groups, for instance); Dock2MD's
design is specifically built to catch that class of silent error.

Failing loudly is the right default, and it is also not always the
right *final* answer. Two real compounds — `pygl-out`'s cognate ligand
and `erbb2`/`ZINC23172771` — exhausted all three strategies on poses
whose geometry was independently confirmed valid, because a single
mis-perceived bond in the pose's geometry-derived graph is enough to
defeat exact isomorphism. DD-199 therefore adds two further steps,
reached *only* once all three above have already failed, and both
sitting behind a mandatory gate:

**Step 0 — the identity gate.** Before any more permissive matching is
attempted at all, the reference and the pose must agree on heavy-atom
count and on the exact multiset of heavy-atom elements. Ring count and
degree-sequence multiset are also compared, tolerant of exactly one
mis-perceived bond and no more. A pair that fails this gate is refused
outright: the premise of every fallback below is that these are the
same molecule, and a pair that might not be the same molecule is
exactly the case where a permissive match would produce a confident
wrong answer.

**Step 1 — bond-perception retry.** The pose's connectivity is
re-perceived with alternate covalent-radius scale factors and matched
again under the *same* exact-isomorphism matcher. Nothing about the
strictness of the match changes; what changes is the input graph. A
Step 1 success is a full bijection and is reported as `complete`,
identical in meaning to a strategy-3 success. This is the step that
resolves `erbb2`/`ZINC23172771`, at 31/31 heavy atoms, deterministically.

**Step 2 — MCS partial match, opt-in only.** If Step 1 also fails, a
maximum-common-substructure match can produce a *partial* correspondence
with an explicit match fraction and an explicit list of unmatched
reference atoms; a candidate covering too few atoms is rejected rather
than accepted at low confidence. **This result is never returned by
`AtomMapper.map()`**, and is therefore unreachable from every shipped
CLI path. It is exposed solely through the opt-in `map_with_status()`,
for a caller that has decided, explicitly, what a partial reconstruction
means for its own analysis. The historical contract — a full mapping or
a loud `MissingHeavyAtomError` — is unchanged for everything that ships.

That split is deliberate and is the whole design. Steps 0 and 1 recover
cases that were only ever failing because of a perception artifact, and
give back a mapping that is exact; they are safe to fold into the
unconditional path precisely because they loosen nothing. Step 2 trades
certainty for coverage, so it is kept behind a door that no production
caller opens.

### 2.3 Coordinate transfer — geometry moves, chemistry doesn't

Only the docked XYZ coordinates are copied onto the reference
molecule's own RDKit conformer. Bonds, formal charges, and the
reference's original aromaticity perception are never touched. The
reference's own already-sanitized RDKit molecule is reused rather than
rebuilt from scratch, specifically to avoid a subtle failure mode: a
naive rebuild can re-derive a *different but still chemically valid*
aromaticity perception for fused or heteroaromatic ring systems, which
would then spuriously fail the bond-topology check in §2.5 even though
nothing about the actual chemistry changed.

### 2.4 Hydrogen optimization

Docking poses commonly omit hydrogens entirely, or carry only polar
ones. After coordinate transfer, hydrogen positions are relaxed with
an MMFF94 force field (UFF as a fallback when MMFF parameters aren't
available), with every heavy atom frozen in place. This is a local
geometry refinement — it never re-derives chemistry, only H-atom
placement consistent with the now-docked heavy-atom scaffold.

### 2.5 Bond-topology verification

With validation enabled (the default), the fully reconstructed
ligand's bond topology is diffed, atom-for-atom and bond-for-bond,
against the original reference. Any discrepancy raises a hard,
descriptive error rather than producing a silently-wrong complex. This
exists as a regression safety net — nothing in the pipeline is
*supposed* to alter bonds — and catches a future implementation change
that accidentally would.

### 2.6 Receptor merge and standards-compliant output

The receptor is written back essentially byte-for-byte from its
original file — every field Dock2MD didn't need to touch (coordinates,
occupancy, B-factor, residue identity, altLoc) survives unchanged. Two
targeted corrections are applied to that passthrough:

- **Serial renumbering** for the ligand block is computed from the true
  maximum serial across *every* ATOM/HETATM/TER record in the receptor
  file, not just the last atom — avoiding a duplicate-serial collision
  that a naive "last atom + 1" approach would produce.
- **Element-column correction**: when the receptor was supplied as
  `.pdbqt`, its native atom-type codes (`OA`, `HD`, `NA`, `A`, …) are
  replaced with true wwPDB element symbols in the output, using the
  same resolved element the parser already computed — a byte-preserving
  patch of exactly the two-character element field, nothing else.

The ligand block is freshly, precisely formatted to the wwPDB v3.30
column specification, and additionally carries:

- **CONECT records**, generated directly from the reconstructed
  molecule's own RDKit bond graph — never geometry-perceived. Every
  atom's record lists all of its bonded partners (the spec's own fully
  symmetric convention, verified directly against the current wwPDB
  format guide), with correct multi-record continuation for any atom
  needing more than four connection slots, and bond order represented
  by repeating a partner's serial once per integer bond order (the
  same convention RDKit's own PDB writer uses, confirmed to round-trip
  correctly).
- **A deterministic, collision-free ligand chain ID.** Rather than
  hardcoding a chain letter, Dock2MD checks the receptor's own chain
  IDs and picks an unused one (defaulting to `L`, falling back through
  a fixed, documented priority order) — a real, non-hypothetical
  concern for antibody/Fab receptor structures, which commonly use
  chain `L` for the light chain.

---

## 3. Multi-engine support, two reconstruction routes

Dock2MD reconstructs complexes from six docking engines — **AutoDock
Vina, Smina, GNINA, AutoDock4, rDock/rxDock, and Schrödinger Glide** —
through exactly one of two routes:

| Route | Engines | What happens |
|---|---|---|
| **Reference-reconciliation** | Vina, Smina, GNINA, AutoDock4 | Full pipeline: atom mapping → coordinate transfer → hydrogen optimization → bond-topology verification against a separately-supplied reference |
| **Native-chemistry** | rDock/rxDock, Glide | The pose's own chemistry is trusted directly (per-engine empirically validated); atom mapping and bond-topology verification are skipped since there is no separate reference to reconcile against — only hydrogen optimization still runs |

Both routes converge on the same writer and the same standards-
compliant output — CONECT generation, element-column correction, and
deterministic chain selection apply identically regardless of which
engine produced the pose.

---

## 4. Feature summary

- Six supported docking engines, one consistent output contract
- Reference-ligand chemistry sourced from SDF, MOL2, or PDBQT with
  embedded SMILES — real, tool-verified chemistry, never
  geometry-guessed bond order
- Triple-fallback, cross-checked atom mapping (name → positional →
  connectivity graph isomorphism), plus a gated bond-perception retry
  that recovers exact mappings lost to a single mis-perceived bond —
  and an opt-in partial-match path that no shipped CLI can reach
- Coordinate-only transfer — bonds, charges, and stereochemistry are
  structurally guaranteed untouched
- MMFF94/UFF hydrogen-position optimization with heavy atoms frozen
- Bond-topology regression verification, on by default
- Byte-preserving receptor passthrough with two targeted, evidence-
  driven corrections (serial renumbering, element-column fix)
- wwPDB v3.30-compliant ligand formatting, verified column-for-column
  against the actual specification
- Ligand CONECT records generated from the real bond graph, with
  correct continuation-record and bond-order-multiplicity handling
- Deterministic, collision-free ligand chain-ID selection
- Fails loudly, never silently, on any genuine structural ambiguity —
  no auto-desalting, no auto-neutralization, no guessed stereochemistry

---

## 5. Scientific novelty — how this compares

An independent scientific audit (DD-061A, full source review plus
literature and established-tool comparison) found that Dock2MD's core
architecture — reference-ligand-as-template plus coordinate transfer —
is the same strategy the AutoDock ecosystem's own modern successor
tool, **Meeko**, independently converged on: embed authoritative
chemistry once, then transfer only coordinates onto it. This is
explicitly the scientifically preferred approach relative to tools that
still guess bond order from raw docked geometry (notably **OpenBabel**,
whose own documentation acknowledges this as an unreliable heuristic
for some molecules).

This was verified directly, not assumed: geometry-based bond-order
inference (RDKit's `rdDetermineBonds`), run against a real committed
reference compound, recovered 0 of 12 aromatic atoms correctly and got
approximately 42% of bond orders wrong, while contradicting the known
formal charge. Dock2MD's reference-template approach avoids this
failure mode by construction.

Where Dock2MD goes further than the reference-template pattern alone:

- **Triple cross-checked atom mapping**, rather than a single
  template-assignment pass — catching silent mismatches (e.g.
  symmetric-atom mis-pairing) that a naive template match would not.
- **A bond-topology verification step** after reconstruction — a
  regression safety net most reference-template pipelines don't
  include.
- **wwPDB-spec-verified output**, including a fully symmetric CONECT
  convention confirmed directly against the current wwPDB format
  guide, and continuation-record handling for hypervalent atoms
  confirmed (via direct comparison) to be more complete than RDKit's
  own default PDB writer, which uses a more compact but less
  spec-literal one-directional listing convention.
- **A confirmed, previously undocumented correctness gap closed**: when
  a receptor is supplied as `.pdbqt`, its AutoDock-native atom-type
  codes were, before this work, written verbatim into the wwPDB
  element column of the output complex — invisible to casual
  inspection, but a real compliance defect for any strict
  element-column reader. This is fixed and verified against a real
  receptor fixture (2,106 changed lines, confirmed to differ *only* in
  the element field, zero coordinate/serial/residue differences).

---

## 6. Downstream compatibility

Dock2MD's output is designed around the pathway it explicitly targets
— MD parameterization — while remaining genuinely usable by the wider
structural-biology tool ecosystem:

- **GROMACS / AMBER (AmberTools) / CHARMM-GUI**: ligand topology is
  built from a separate SMILES/SDF/mol2 parameterization step in every
  one of these pipelines — none of them read `CONECT` records from a
  complex PDB at all (confirmed for GROMACS specifically, which
  ignores them outright). Dock2MD's output requires no avoidable
  cleanup here.
- **PyMOL / ChimeraX / VMD**: opening the bare complex file directly
  (no companion topology) now benefits from real CONECT records —
  closing the one gap where these tools would otherwise fall back to
  distance-based bond perception, the same class of unreliable
  heuristic Dock2MD's own reconstruction is built to avoid internally.
- **OpenMM / PDBFixer**: PDBFixer specifically consults CONECT records
  to recognize any residue it doesn't already know by name — which
  every small-molecule ligand is, to PDBFixer. Dock2MD's CONECT output
  serves this path directly.

---

## 7. Validated at scale

Beyond fixture-level testing, Dock2MD's reconstruction pipeline has
been exercised against a real ~1,735-compound docking library
(`docs/DHODH_TOP20_BENCHMARK.md`, deleted 2026-10-01 — its summary is
`EV-PLIP-102`, and the full report survives only in git history,
`git show 0e6c22c:docs/DHODH_TOP20_BENCHMARK.md`): of 312 compounds carried through
reconstruction, 294 (94.2%) succeeded. The remaining 18 failures were
root-caused to a single, isolated PDBQT column-parsing edge case
(already fixed) — and, critically, every one of the 18 failed *loudly*
with a specific, typed error rather than silently producing a
mismatched complex. Verified directly: all 18 affected references
shared the specific chemistry the bug touched (a two-letter halogen
element); zero of the 294 successful reconstructions were silently
affected.

The same benchmark measured real end-to-end throughput: reconstruction
plus PLIP interaction analysis for the 294 successful compounds
completed in 43.19 s total, single process, sequential — 433.4
compounds/minute, 0.138 s/compound (`docs/DHODH_TOP20_BENCHMARK.md`
§6, deleted 2026-10-01; the throughput figures are no longer in the working
tree and trace only to that file in git history). Reconstruction and PLIP share one per-compound loop with no
sub-stage timing hook, so the two cannot be separately measured; the
combined figure is reported rather than an invented split.

---

## 8. Use cases

- **Preparing docking hits for MD** — the primary, designed-for use
  case: a chemically faithful, MD-ready complex from any of six
  supported docking engines, with no manual chemistry cleanup step.
- **Publication-ready structural figures** — complexes open cleanly and
  correctly in PyMOL/ChimeraX/VMD without a companion topology file,
  now that ligand CONECT records are present.
- **Cross-pipeline validation** — the `compare` command computes
  heavy-atom RMSD between a Dock2MD-reconstructed complex and one built
  by another tool, for the same compound in the same pocket.
- **Virtual-screening triage at scale** — batch reconstruction across
  an entire docking library, with per-compound failure isolation (one
  bad file never aborts a batch) and explicit, typed errors for every
  genuine ambiguity, never a silent guess.
- **Multi-engine workflows** — a consistent complex-generation contract
  regardless of which of the six supported docking engines actually
  produced the pose, so downstream analysis (interactions, fingerprints,
  ranking) never has to special-case the docking engine.
- **Automated interaction screening** — at the measured 433.4
  compounds/minute (§7), reconstruction is fast enough to sit inside an
  unattended, fully automated screening funnel rather than being a
  slow, manually-triggered step between docking and interaction
  analysis.
- **A quick checkpoint for manual interaction inspection** — the same
  speed and determinism make it practical to run on a single compound
  of interest, on demand, when a chemist wants to open one hit's
  corrected, MD-ready complex and inspect its interactions directly,
  without waiting on or re-running a full batch.

---

## Evidence trail

Findings in this document trace to `docs/DESIGN_DECISIONS.md` (DD-001,
DD-061A, DD-061B, and DD-199 for §2.2's Step 0/1/2 fallbacks),
`docs/EVIDENCE_LEDGER.md`, and `docs/DHODH_TOP20_BENCHMARK.md` (deleted 2026-10-01, see §7). Where a comparison to an external tool
is made, it reflects a literature/documentation review conducted as
part of DD-061A, not an internal assumption.
