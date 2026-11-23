# Dock2MD Validation Strategy

> **Scope note (added 2026-08-02).** This document is the **policy**
> layer: it governs *on what criteria* a system is admitted to the
> corpus and how the corpus is maintained. The **methodology** layer —
> what validation is for, what counts as evidence, the tier
> architecture, metrics, and failure taxonomy — now lives in
> [`VALIDATION_FRAMEWORK.md`](VALIDATION_FRAMEWORK.md). Nothing here is
> superseded; the framework supplies the reasoning these rules serve.
> The concrete registry remains
> [`VALIDATION_CORPUS.md`](VALIDATION_CORPUS.md) (human-readable) and
> `validation/corpus.yaml` (machine-readable).
>
> One refinement the framework makes to §2 below: the three coverage
> axes are correct, but the empirical defect history says **workflow
> (§2.3) and format/provenance (§2.2) should be weighted above
> chemistry/biology (§2.1)** when choosing what to add next — see
> framework §9.

**Status: methodology document, not a design decision.** This
document defines *how* Dock2MD's validation corpus is selected,
organized, and maintained. It is deliberately not a
`DESIGN_DECISIONS.md` entry: it does not change what the software
does or how it behaves, only how the project demonstrates that the
software works. Selection criteria are fixed first; concrete flagship
systems (PDB IDs, ligand identities, etc.) are chosen afterward,
against this criteria — not the other way around, to avoid
retroactively justifying convenient choices.

This document is written before any flagship system is chosen. Where
a concrete example would normally go, a placeholder (`TBD`,
"representative kinase") is used until Phase 2 below is executed.

---

## 1. Objectives

Validation and benchmarking answer different questions and should not
be conflated:

- **Validation** demonstrates that Dock2MD produces scientifically and
  technically correct results across the range of inputs it claims to
  support (chemistry, file formats, workflows).
- **Benchmarking** measures performance (runtime, resource use,
  scaling) on a small, deliberately fixed subset of validated
  workflows — it is not trying to be representative of chemical
  diversity.

**Out of scope for this document:** algorithm-level accuracy claims
(e.g., "does Vina dock correctly") — Dock2MD orchestrates third-party
engines and does not re-validate their published accuracy. Dock2MD's
validation responsibility is that it invokes those engines correctly,
parses their real outputs correctly, and carries chemistry through the
pipeline without corruption.

---

## 2. Validation dimensions

Coverage is tracked along three independent axes. A single flagship
system typically contributes to more than one axis at once, but each
axis is satisfied on its own terms — "we have 10 proteins" is not by
itself evidence of format or workflow coverage.

### 2.1 Chemistry / biological diversity

Answers: *does Dock2MD work across representative molecular
chemistry?*

Representative categories (not an exhaustive list, and not all
categories require a dedicated system if one flagship system already
covers several):

| Category | Why it matters |
|---|---|
| Small rigid ligand | Minimal-complexity baseline |
| Flexible ligand (high rotatable-bond count) | Conformer/pose handling |
| Charged ligand | Electrostatics, protonation-state handling |
| Aromatic/ring-rich ligand | Ring perception, aromaticity |
| H-bond-rich (polar) ligand | Interaction-detection sensitivity |
| Macrocycle (if encountered) | Geometry/ring-closure stress case |
| Metalloprotein / metal cofactor | Non-standard bonding, parameterization edge case |
| Multi-chain protein | Chain handling in reconstruction |
| Apo protein (no ligand) | No-ligand workflow path |

### 2.2 File-format / input-ecosystem diversity

Answers: *can Dock2MD consume what its documented ecosystem support
claims it can?*

This axis is about **parser regression coverage**, not chemical
novelty — the same ligand structure re-exported in a different format
or from a different tool version is a distinct, valid test case here.

Sub-areas:
- **Ligand input formats**: SDF, MOL2, PDB, PDBQT, SMILES, CGenFF
  `.str`, CHARMM-GUI export.
- **Receptor input variants**: plain PDB, PDB with/without waters,
  multi-chain, cofactor-containing, missing-residue.
- **Docking engine output variants**, per currently-supported engine
  (Vina, smina, GNINA, AutoDock4, PyRx, GOLD, rDock — see
  `DESIGN_DECISIONS.md` for the authoritative engine list). Coverage
  target per engine is the set of *legitimately different output
  shapes real users produce*, not repeated runs of the same shape.
  Examples of shape variation to cover, not exhaustively:
  - single-pose vs. multi-pose output in one file
  - one-file-per-compound vs. multi-file-per-compound (the concrete
    case that exposed a real defect in Dock2MD's GOLD handling before
    this axis was tracked deliberately — see `DESIGN_DECISIONS.md`
    DD-096 area and the fix committed for GOLD's multi-file-per-compound
    handling)
  - top-pose-only export vs. full-results export
  - version-to-version output differences where they are known to
    diverge (e.g., across GNINA versions), when observed in practice
    rather than hypothesized

Do not combinatorially cross every ligand × every format × every
engine. Pick the minimal set of shape variants per engine that a real
user has been observed (or is reasonably expected) to produce; see
§4.2 for the corresponding acceptance rule.

### 2.3 End-to-end workflow diversity

Answers: *does the complete pipeline work, not just each stage in
isolation?*

Workflow cases should collectively exercise every supported user entry
point, not only the canonical PDB → dock → MD path — Dock2MD also
supports entry points such as an already-docked complex, a
CHARMM-GUI-prepared system, and an apo (no-ligand) system, and each
needs its own workflow case rather than being treated as a variant of
the canonical path.

A workflow case exercises a full path, e.g.:

```
PDB → prepare receptor → dock → complex reconstruction →
parameterization → MD → analysis → report
```

Workflow cases are the only ones benchmarking should draw from (§6).
Representative workflow shapes to cover:
- Protein + co-crystallized ligand → dock → reconstruct → MD
  (the primary, most-used path)
- Apo protein → MD without docking
- CHARMM-GUI-prepared system → GROMACS run (validates DD-099's
  normalization path)
- A docking-engine-output-only entry point (user already has docking
  results from outside Dock2MD, feeds them into reconstruction/MD)

---

## 3. Dataset selection criteria

A candidate system is added to the corpus only if it satisfies at
least one of the following, and the reason is recorded (§5):

1. It exercises a chemistry category (§2.1) not already covered by an
   existing flagship system, **or**
2. It exercises a file-format/parser shape (§2.2) not already covered,
   **or**
3. It exercises an end-to-end workflow path (§2.3) not already
   covered, **or**
4. It is the minimal fixture needed to reproduce and regression-guard
   a real defect that was found and fixed (a parser bug, a
   reconstruction edge case, etc.) — regardless of whether it also
   satisfies 1–3.

A candidate is **not** added merely because it is a well-known protein,
a convenient existing download, or "more coverage can't hurt." Every
entry must trace to at least one of the four reasons above, recorded
per §5.

---

## 4. External vs. generated assets

The corpus has two distinct layers, and they are tracked and licensed
differently.

### 4.1 External reference assets

Sourced from public repositories, used as-is or minimally prepared:

| Source | Role |
|---|---|
| RCSB PDB | Primary source for receptor structures, and — via co-crystallized ligands — for known-pose ligand/complex validation. Preferred over independently-sourced ligands because a known binding pose is a stronger validation signal than a synthetic pairing. |
| PubChem / ChEBI | Standalone ligand identifiers (SDF/SMILES) for parser-only tests where no PDB co-crystal ligand fits. |
| CHARMM-GUI (official tool) | A small number of real CHARMM-GUI exports, specifically to validate DD-099's GROMACS-normalization path. |
| PDBbind (if used at all) | Only a small curated subset, if binding-affinity-labeled complexes are needed for docking benchmarking — subject to §4.3 licensing constraints. |

Preference order when a category can be satisfied more than one way:
real PDB co-crystal structure > independently sourced protein +
independently sourced ligand > synthetic/hand-built structure. Hand
building a structure is a last resort for a category no public dataset
covers.

### 4.2 Generated (internal) artifacts

Produced by actually running Dock2MD and its supported engines against
the external references above, then frozen as permanent fixtures:

- Docking engine outputs (one real run per engine per required shape
  variant, per §2.2 — not synthesized by hand)
- MD trajectories and intermediate topology/coordinate files
- Reports, analysis outputs, benchmark timing data

These become the actual regression fixtures (e.g. under
`formats/<engine>/<shape>/`, `workflows/<case>/`). Reproducibility
matters more than the underlying `docs/` document is trying to reason
about parsing formats — whenever practical, a generated artifact
should be regenerable from its documented external reference plus a
recorded command, so a fixture is a cache of a real run rather than an
unreproducible one-off.

### 4.3 Licensing

- Cite PDB IDs and PubChem/ChEBI identifiers rather than redistributing
  bulk external data unnecessarily.
- Any PDBbind-derived subset used publicly must respect PDBbind's
  academic-use license terms; do not redistribute PDBbind files
  themselves in a public repository — cite and document provenance
  instead.
- Prefer openly redistributable inputs (RCSB PDB entries are public
  domain / open access) wherever a category can be satisfied that way.

---

## 5. Corpus record-keeping

Every corpus entry (external reference or generated artifact) is
recorded with, at minimum:

- Identifier (PDB ID, PubChem CID, or internal fixture path)
- Purpose: which selection-criteria reason(s) from §3 it satisfies,
  stated concretely (not just "diversity") — e.g. "flexible ligand,
  charged, two aromatic rings; GNINA multi-pose parser test"
- Date added and who/what added it
- If generated: the command/workflow used to produce it, so it can be
  regenerated

This is the information that answers "why does this fixture exist" five
years from now, and it is what actually prevents the corpus from
becoming an unstructured pile of test cases.

---

## 6. Benchmark methodology

Benchmarking uses **only** entries from the workflow axis (§2.3), and
only a small, fixed number of them — benchmarking measures performance
on a few representative end-to-end paths, not chemical breadth. Adding
a benchmark case follows the same §3 selection-criteria discipline: a
new benchmark case must exercise a workflow shape not already timed,
not simply add another data point on an already-covered shape.

---

## 7. Corpus maintenance

- A new flagship system, format fixture, or workflow case is added
  only when it satisfies at least one §3 criterion — coverage growth
  must be traceable, not incidental. A candidate may satisfy multiple
  §3 criteria at once, but duplicating coverage an existing entry
  already provides is not, by itself, sufficient justification for
  adding another one.
- Existing entries are not replaced or deleted without recording why
  in the same change (a fixture superseded by a better-documented
  equivalent, a defect fixture no longer relevant because the
  underlying bug class was structurally eliminated, etc.).
- Generated artifacts are kept regenerable from their documented
  external reference plus a recorded command whenever practical (§4.2);
  where that is impractical (e.g. a real CHARMM-GUI web export that
  cannot be scripted), the artifact itself is the fixture and is
  preserved rather than regenerated.
- This document's criteria (§3) govern additions; if a change to the
  criteria themselves is needed, that is a deliberate edit to this
  document, not an implicit one made by adding an exception-case entry.

---

## 8. Execution phases

1. **Phase 1 (this document).** Freeze objectives, dimensions,
   selection criteria, and record-keeping/maintenance rules before any
   concrete system is chosen.
2. **Phase 2.** Curate flagship systems against §3's criteria; replace
   this document's placeholders with concrete identifiers and record
   each per §5.
3. **Phase 3.** Execute validation and benchmarking; generate the
   internal artifacts described in §4.2.
4. **Phase 4.** Feed the resulting evidence into `EVIDENCE_LEDGER.md`,
   the documentation overhaul, and publication materials
   (`PUBLICATION_READINESS.md`, `COMPETITIVE_LANDSCAPE.md`; both moved out of
   this repository 2026-10-01, recover with `git show 0e6c22c:docs/<file>`).

No flagship systems are selected in this document. See Phase 2 for
that step.
