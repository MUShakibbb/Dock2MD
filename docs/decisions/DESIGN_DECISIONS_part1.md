# Dock2MD Design Decisions — part 1 of 8

Contains **84 entries**, `DD-001` through `DD-061B` in ledger order.

Part numbering is **sequential, not numeric**. The ledger is not in
DD-number order — it has 13 inversions (DD-069 sits after DD-158,
DD-241 before DD-226, and so on) — so a filename asserting a numeric
range such as `_139-177` would be a lie: part 4 contains DD-069. Each
part therefore states its real first and last entry here and in the index.

Index and reading instructions: [`docs/DESIGN_DECISIONS.md`](../DESIGN_DECISIONS.md).

```bash
grep -n '^## DD-<n>' docs/decisions/*.md   # locate one entry
```

---

## DD-001 — PDBQT reference chemistry: embedded SMILES over geometry inference

**Decision.** For `.pdbqt` reference-ligand files, chemistry (bond
order, aromaticity, formal charge) is read from the file's own
embedded `REMARK SMILES` annotation via RDKit, never inferred from
3D geometry.

**Rejected alternative.** Geometry-based bond-order inference
(`rdDetermineBonds`) — evaluated against the real, committed CID 3152
fixture and found to recover 0/12 aromatic atoms correctly, get ~42%
of bond orders wrong, and contradict the known formal charge.

**Evidence.** `EV-CHEM-001` (architectural decision, informed by a
prior empirical comparison); `EV-CHEM-002` (embedded `SMILES IDX`
gives a complete, verified atom correspondence across all 1,557 real
matched compounds in the DHODH dataset).

**Consequence.** A `.pdbqt` reference file without an embedded
`REMARK SMILES`/`REMARK SMILES IDX` annotation is rejected outright —
there is no silent geometry-based fallback (see `EV-LIMIT-023`).

---

## DD-002 — `REMARK H PARENT` deliberately not used

**Decision.** Hydrogens on PDBQT reference ligands are always
regenerated via RDKit's `AddHs(addCoords=True)` plus the existing
`HydrogenOptimizer`, never read from the file's own `REMARK H PARENT`
lines.

**Rejected alternative.** Parsing `REMARK H PARENT` directly for a
faster, no-recomputation hydrogen placement.

**Evidence.** `EV-CHEM-003` — for a real multi-hydrogen reference
ligand (`rank_1_Mol_0.pdbqt`), the simplest sequential-pair reading of
`REMARK H PARENT` disagreed with the file's own heavy-atom identity
for one of three pairs. Its exact semantics could not be established
with confidence from the examples available.

**Consequence.** Sidesteps an ambiguous format detail entirely rather
than guessing at its meaning, at the cost of recomputing hydrogens
RDKit could otherwise have skipped.

---

## DD-003 — `chemistry_basis` kept distinct from `BuildMode`

**Decision.** `BuildMode` (`auto`/`md`/`visualization`) describes how
`build`/`batch` reconstructed a complex (a CLI/config concept).
`ChemistryBasis` (`reference_chemistry`/`heavy_atom`) is a separate,
persisted scientific-provenance label answering what chemistry an
interaction-analysis dataset relied on.

**Rejected alternative.** Reusing `BuildMode.MD` as the persisted
provenance value.

**Evidence.** `EV-ARCH-001`.

**Consequence.** No molecular dynamics simulation runs anywhere in
Dock2MD — labeling provenance `"md"` would overclaim, so the two
concepts stay independently named even though they're often set
together.

---

## DD-004 — `interactions`/`screen` are MD-only by policy, not PLIP limitation

**Decision.** `InteractionsConfig`/`ScreenConfig` reject any `mode`
other than `md` (including `auto`).

**Rejected alternative.** Allowing heavy-atom-only reconstruction to
feed PLIP analysis, since PLIP can technically process it.

**Evidence.** `EV-ARCH-002`, grounded in `EV-PLIP-101` — a real,
chemistry-sensitive MD-vs-heavy-atom PLIP divergence case (N=4, one
divergence; a preliminary observation, not a proven-common failure
mode).

**Consequence.** This is a precautionary policy given limited
evidence, not proof that divergence is common — documented explicitly
as such (`EV-LIMIT-017`) so it isn't later mistaken for a stronger
empirical claim than it is.

---

## DD-005 — Two-field provenance: `chemistry_basis` + `ligand_source`

**Decision.** Provenance is tracked as two independent fields rather
than one combined enum.

**Rejected alternative.** A single combined provenance field (e.g.
`"reference_chemistry_from_pubchem"`).

**Evidence.** `EV-ARCH-003` — `chemistry_basis=heavy_atom` implies
`ligand_source=docking_pose` deterministically, but
`chemistry_basis=reference_chemistry` can independently pair with any
of three resolution sources (explicit ligand, `--ligand-dir` match,
PubChem), each independently useful for debugging.

**Consequence.** The two fields are not fully redundant; keeping them
separate preserves information a combined field would collapse.

---

## DD-006 — Transient-by-default interaction analysis

**Decision.** `interactions`/`screen` reconstruct each compound/pose
in-memory and discard it after PLIP analysis; nothing is written to
disk unless `--keep-complexes`/`--keep-plip-output` is explicitly
given. PLIP's own input is a `tempfile.TemporaryDirectory`, always
cleaned up.

**Rejected alternative.** Writing every reconstructed complex/PLIP
report to disk by default.

**Evidence.** `EV-ARCH-004` (source inspection + empirical
zero-permanent-files tests).

**Consequence.** A large-library run's disk footprint is bounded by
its CSV outputs alone, not by one file per compound/pose — raw
docking output normalizes into an ephemeral intermediate, not a
persisted artifact.

---

## DD-007 — PLIP's Python API used directly, never subprocess/XML-scraping

**Decision.** `plip_runner.py` calls PLIP's own `PDBComplex`/
`analyze()` objects directly — the same in-memory field-extraction
classes PLIP itself uses to build its text/XML reports.

**Rejected alternative.** Shelling out to PLIP's CLI and parsing its
human-readable or XML report output.

**Evidence.** `plip_runner.py` module docstring.

**Consequence.** PLIP is an optional runtime dependency — every PLIP
import is deferred into the function that needs it, so the rest of
Dock2MD works without PLIP installed, and normalization is immune to
PLIP's report-formatting changes.

---

## DD-008 — Candidate eligibility resolved before score-based selection

**Decision.** `resolve_candidate_eligibility` runs once per compound
identity, immediately before `select_records`, deciding whether a
resolvable reference exists (ligand-dir match, explicit ligand, or a
filename-resolvable PubChem CID) — before any `--top-percent`/
`--top-n`/`--score-cutoff` ranking happens.

**Rejected alternative.** Ranking all discovered candidates first,
then discarding any that later fail reference resolution — which
would silently shrink "top 20%" to mean less than the intended
population.

**Evidence.** `EV-HARDEN-003` — confirmed on the real 1,735-compound
DHODH dataset: pointing `--top-percent 20` directly at the raw
directories reproduces the exact intended selection (312 of the 1,557
chemistry-eligible compounds, not 312 of 1,735).

**Consequence.** "Top N%" means top N% of the population that can
actually proceed through reconstruction/PLIP, never top N% of every
discovered file.

---

## DD-009 — Feature-policy filtering happens after PLIP, as a downstream view

**Decision.** Interaction-type/residue `FeaturePolicy` filtering is
applied only when fingerprints are constructed from an already-written
`interactions.csv` — never as an upstream filter on which interactions
PLIP computes or writes.

**Rejected alternative.** Filtering interaction types/residues before
or during PLIP analysis, to save PLIP runtime and `interactions.csv`
size for a known-narrow analysis question.

**Evidence.** `EV-LIMIT-020` — explicitly documents that this is a
deliberate, permanent design choice: `interactions.csv` is meant to
remain the complete, unfiltered evidence layer.

**Consequence.** A filtered fingerprint run over a large library costs
the same PLIP time as an unfiltered one; the tradeoff is accepted so
that no interaction evidence is ever discarded before it's recorded.

---

## DD-010 — Fixed/frozen `FeatureSchema` cannot silently expand

**Decision.** In fixed-schema mode, a feature observed in a dataset
but absent from the supplied schema is excluded from the matrix and
separately reported — never silently added as a new column.

**Rejected alternative.** Auto-expanding the schema to include any
newly observed feature, for convenience.

**Evidence.** `EV-HARDEN-004` — including a genuine two-dataset
integration test (schema derived from dataset A, reused unmodified
against a different dataset B) confirming identical column order, the
absent feature zero-filled, the outside-schema feature excluded and
reported, and `schema_id` unchanged.

**Consequence.** A schema saved for one training run and reapplied to
new data produces a matrix with guaranteed-stable column identity —
the entire point of a "frozen" schema for downstream ML use.

---

## DD-011 — `matrix.csv`/`pairwise.csv` remain provenance-free by design

**Decision.** `matrix.csv` (one-hot feature matrix) and `pairwise.csv`
(all-pairs Jaccard matrix) carry no `chemistry_basis`/`feature_policy`
columns at all — unlike every other Dock2MD output — while still
*enforcing* homogeneity of both before writing any row.

**Rejected alternative.** Adding provenance columns to these two
exports as well, matching `fingerprints.csv`/`comparison.csv`.

**Evidence.** `EV-PROV-008`, `EV-POLICY-014` (the homogeneity gate);
tracked residual gap: `EV-LIMIT-006`.

**Consequence.** `matrix.csv`/`pairwise.csv` are pure numeric exports
meant for direct ML/spreadsheet consumption (no comment rows, no
mixed dtypes to strip before use); `fingerprints.csv` remains the
human-readable, fully provenance-carrying ledger of the same data.
Distinguishing chemistry basis from these two files alone is
impossible by construction — a known, accepted limitation, not an
oversight.

---

## DD-012 — Compound identity is dataset-native, never coerced to a type

**Decision.** A Dock2MD compound identifier is an arbitrary string,
native to whatever docking library was supplied — never required to
be numeric, never coerced to `int`, and not inherently a PubChem CID.

**Rejected alternative.** Treating any all-numeric identifier as an
implicit PubChem CID.

**Evidence.** `EV-IDENT-001` section header (stated explicitly as an
architectural decision); `EV-IDENT-006` (generic identifiers never
heuristically treated as a PubChem CID).

**Consequence.** PubChem CID resolution (`--fetch-pubchem`/
`--identifier-source pubchem`) remains a separate, optional,
explicit-opt-in mechanism — a library using arbitrary internal IDs
(`rank_1_Mol_0`, `compound_042`, ...) is never silently misinterpreted.

---

## DD-013 — Identity matching uses ordered exact strategies only, never fuzzy

**Decision.** `DirectoryMatcher`/`CompoundIdentity` resolve a
docking-output-to-reference match through a fixed, deterministic
suffix-stripping and prefix-detection sequence; anything ambiguous
raises `AmbiguousLigandMatchError` rather than guessing.

**Rejected alternative.** Fuzzy/similarity-based filename matching for
libraries with inconsistent naming.

**Evidence.** `EV-IDENT-003` (ambiguous reference-match rejection);
reaffirmed during the multi-docking-engine architecture audit
(Task 6): "no fuzzy matching, no silent guessing" was an explicit
design constraint carried forward, not re-derived from scratch.

**Consequence.** A naming collision is always a visible, actionable
error, never a silent mismatch that could pair the wrong reference
chemistry with a docking pose.

---

## DD-014 — Output safety: fatal upfront preflight, not partial-write-then-fail

**Decision.** Every multi-output command checks all of its intended
output paths for existing-file/path-collision conflicts *before*
processing a single compound — a conflict anywhere blocks the entire
run before any output file is created.

**Rejected alternative.** Writing outputs as they're produced and
failing only when a specific file collision is reached.

**Evidence.** `EV-SAFE-001`–`004` (existing-file blocking, sibling-CSV
atomicity, fingerprint multi-output ordering, `ScreenEngine`'s
upfront-block-before-any-`BuildEngine.reconstruct()`-call).

**Consequence.** A user is never left with a partially-overwritten
output set from a run that failed partway through; the known residual
gap is a TOCTOU race under concurrent invocations (`EV-SAFE-005`,
architectural, not empirically triggered).

---

## DD-015 — `RunManifest` funnel counts separate compound-vs-pose units explicitly

**Decision.** Every funnel stage count in `FunnelCounts` is named
`*_compound_count` or `*_pose_count` explicitly — never a generic,
unit-ambiguous name.

**Rejected alternative.** Generic names like `discovered_count`/
`eligible_count`, inferring which population unit applies from
context.

**Evidence.** `EV-HARDEN-009` — an earlier version mixed file-level
(`discovered_candidate_count=1735`) and pose-level (`eligible_count`
computed from pose records) counts under generic names, discovered
during real-benchmark reconciliation.

**Consequence.** The identity-level funnel
(`1735 → 1557 → 312 → 312 → 312 → 312`) and the pose-level counts can
both be reported without either being mistaken for the other.

---

## DD-016 — Screen manifest composed semantically, never by summing

**Decision.** `combine_screen_manifest` takes the interactions
sub-manifest's `funnel` as-is and copies in only the fingerprint
sub-manifest's genuinely new `fingerprint_count` field — it never
dict-sums shared numeric fields between the two sub-manifests.

**Rejected alternative.** The original `RunManifest.merge`, which
dict-summed every shared field between sub-manifests.

**Evidence.** `EV-HARDEN-010` — summing would double-count entities
both the interactions and fingerprint sub-engines observed, since they
aren't disjoint populations.

**Consequence.** A `screen` run's manifest can never silently inflate
a shared lifecycle count by combining two views of the same entities.

---

## DD-017 — `DockingPose` is the docking-engine normalization boundary

**Decision.** `DockingPose`/`Atom` (in `models.py`) are the one point
where engine-specific docking-output parsing ends and fully
engine-neutral processing (atom mapping, coordinate transfer,
reconstruction, PLIP, fingerprinting) begins.

**Rejected alternative.** None seriously considered — this was
discovered to already be true by tracing actual call paths (not
inferred from naming), rather than designed fresh: `AtomMapper`/
`CoordinateTransfer` take only `Ligand`/`DockingPose` and never
re-inspect the source file's format; a docking pose's own atom charge
is never consumed downstream (the final ligand's charge comes from
the *reference* `Ligand`, not the pose).

**Evidence.** Multi-docking-engine architecture audit, Task 4 (design
report, this repository's chat history — not yet a numbered
`EV-ADAPT-*` entry, since it is source-inspection evidence about
pre-existing code, not evidence about anything built in that
checkpoint itself).

**Consequence.** Adding a second docking engine only requires a parser
that can *produce* a `DockingPose` — nothing downstream needs to
change, confirmed by `EV-ADAPT-003`'s zero-regression extraction.

---

## DD-018 — One small `DockingEngineAdapter` protocol, not four

**Decision.** `docking_engine_adapter.py` defines a single
`DockingEngineAdapter` protocol (`discover`/`identify`/`scan_scores`/
`parse_pose`/`engine_name`), with `VinaEngineAdapter` as its only
conformer.

**Rejected alternative.** Four separate public protocols
(`DockingResultDiscovery`, `DockingIdentityParser`,
`DockingScoreScanner`, `DockingPoseParser`) plus a composing facade —
considered explicitly in the architecture audit.

**Evidence.** `EV-ADAPT-003`. With only one engine implemented, four
single-conformer ABCs would be speculative public surface; a future
engine sharing Vina's PDBQT grammar (e.g. Smina) can still reuse the
concrete helper functions (`discover_pdbqt_files`, `CompoundIdentity`,
`DockingPoseParser`) without those helpers needing to be public
protocols themselves.

**Consequence.** If a second engine's implementation later needs
genuinely independent discovery/identity/score/pose components (e.g.
because it shares only some of Vina's conventions), the protocol can
be split at that point with real evidence for where the seams belong
— not guessed at now with none.

---

## DD-019 — Normalized `DockingScore`/`ScoreDirection` replaces hardcoded ranking assumptions

**Decision.** Every docking score is represented as a validated
`DockingScore(engine, name, value, direction, units)`, with
`ScoreDirection` a closed two-member enum (`LOWER_IS_BETTER`/
`HIGHER_IS_BETTER`) consumed directly by ranking/cutoff logic.

**Rejected alternative.** A free-form string for score direction —
rejected specifically because a typo'd string could silently corrupt
ranking with no validation to catch it.

**Evidence.** `EV-ADAPT-001` (the object itself, self-validating);
`EV-ADAPT-002` (ranking/cutoff now branch on `direction` instead of
hardcoding ascending/`<=`; Vina's own results are unchanged).

**Consequence.** A future engine whose score is higher-is-better (e.g.
a CNN-based score) can be ranked correctly without touching
`score_selection.py`'s ranking logic itself — only a new adapter needs
to construct the right `DockingScore`.

---

## DD-020 — `vina_score` external CSV naming retained, internal representation generalized

**Status: superseded by DD-027 once a real second engine (rDock) existed to justify the rename — kept for history.**

**Decision.** Every CSV column is still literally named `vina_score`
(`interactions.csv`, `fingerprints.csv`, `comparison.csv`,
`screening.csv`, `retention_detail.csv`, `docking_scores.csv`); only
the *internal* representation (`DockingPose.score`,
`DockingScoreRecord.score`) was migrated to `DockingScore`.

**Rejected alternative.** A full external rename now (e.g. to
`score_value`/`score_name`/`score_direction` columns everywhere) —
considered and explicitly rejected for this checkpoint.

**Evidence.** `EV-ADAPT-004` — audited every affected file (~10
production files, ~15 tests); found no documented external
compatibility promise (package never tagged/released/published) but
judged a full rename out of scope for an adapter-extraction
checkpoint with no second engine's CSV yet to concretely need a
different label. `docking_scores.csv` does gain new, additive
`docking_engine`/`score_name`/`score_direction` columns so provenance
is explicit without renaming anything.

**Consequence.** Tracked explicitly as a naming debt (`EV-LIMIT-008`,
`EV-LIMIT-028`) with a concrete trigger for revisiting it: the
checkpoint that implements a second docking engine, when a real
non-Vina score would otherwise need to be written under a
Vina-labeled column.

---

## DD-021 — `DockingEngineAdapter` and a future `DockingRunner` are separate concepts

**Decision.** `DockingEngineAdapter` only reads and normalizes
*existing* docking-output files. A future `DockingRunner` (executing
docking software — Vina, Smina, ... — against prepared ligands) is
an entirely separate, unimplemented concept.

**Rejected alternative.** Designing one combined abstraction that
both executes docking and normalizes its output.

**Evidence.** Multi-docking-engine architecture audit, Task 9 (design
report, this repository's chat history).

**Consequence.** A future raw-ligand-to-docking execution layer can be
added without touching the adapter boundary at all — a `DockingRunner`
would produce output that some `DockingEngineAdapter` already knows
how to read, not a new, conflated interface.

---

## DD-022 — Smina recommended as the second-engine validation target, not Glide/GOLD/DOCK6/rDock or GNINA alone

**Decision.** If/when a second docking engine is implemented, Smina
should come first — specifically as an architecture-validation
exercise, not a scientific-capability expansion — followed by GNINA,
before any structurally different (non-PDBQT) ecosystem.

**Rejected alternative.** Starting with a structurally different
ecosystem (Glide, GOLD, DOCK6, rDock) to "really" prove engine
neutrality, or with GNINA alone.

**Evidence.** Multi-docking-engine architecture audit, Task 7 (design
report, grounded in current Vina/Smina/GNINA/Glide/rDock documentation
research). Smina's atom-record grammar is byte-identical to Vina's —
it isolates the abstraction test to exactly one seam (the
`DockingScoreScanner`/REMARK-grammar layer) at near-zero risk to the
mature reconstruction/PLIP/fingerprint pipeline. GNINA is needed next
specifically because it forces `ScoreDirection.HIGHER_IS_BETTER` and
multi-term scores to actually be exercised, which Smina alone would
never test. Glide/GOLD's commercial licensing is also a concrete
blocker for shipping real test fixtures for those engines.

**Consequence.** Sequencing is Smina → GNINA → (optionally) a
structurally different ecosystem, each step validating one specific
part of the adapter design before spending effort on a bigger jump.

---

## DD-023 — [PROVISIONAL / FUTURE-FACING] Static interaction backend scope: PLIP now, ProLIF deferred

**Status: PROVISIONAL / FUTURE-FACING — not backed by any Dock2MD
comparative benchmark. Recorded now as a scope boundary, not a
result.**

**Decision.** Dock2MD's `interactions`/`screen` pipeline uses PLIP for
static, single-pose docked-complex interaction generation. ProLIF is
not currently integrated anywhere in the codebase. ProLIF is deferred
as a *possible* future backend specifically for MD-trajectory/
frame-wise fingerprinting, if and when Dock2MD gains a trajectory
analysis workload — not for today's static-pose analysis.

**Rejected/deferred alternative.** Integrating ProLIF now, either
alongside or instead of PLIP, for static-pose interaction generation.

**Rationale.** ProLIF is designed around frame-wise analysis of MD
trajectories (many frames of one system over time) — a materially
different workload from Dock2MD's current single-static-pose analysis.
Adopting it now would require a trajectory-oriented input model
Dock2MD does not yet have (no MD execution or frame iteration exists
anywhere in the codebase today).

**Explicit non-claims.** This entry does **not** claim PLIP is
scientifically superior to ProLIF for any purpose — the two tools
target different workloads, not competing solutions to the same one.
It does **not** claim PLIP-derived and ProLIF-derived fingerprints are
interchangeable or directly comparable; if both ever coexist in
Dock2MD, that would require its own dedicated cross-validation, which
has not been performed and is not implied here.

**Evidence.** None yet. `ProLIF` does not appear anywhere in the
current codebase or `docs/EVIDENCE_LEDGER.md` — this entry records a
forward-looking scope boundary, not a benchmarked result. Should be
revisited, and backed by a real `EV-*` entry, only once genuine
MD-trajectory output exists for Dock2MD to analyze.

**Consequence.** Today, "interaction fingerprint" always means a
PLIP-derived, single-static-pose fingerprint. Nothing in current
output, naming, or documentation should be read as trajectory-aware or
as pre-validated against a future ProLIF-based equivalent.

---

## DD-024 — [PLANNED / NOT IMPLEMENTED] Future streaming docking analysis: absolute engine-aware threshold, not top-percent/top-N

**Status: PLANNED ARCHITECTURAL DECISION for a future docking-execution
pipeline — not an implemented feature, not an empirical claim, and not
a change to any current behavior.**

**Decision.** Once Dock2MD gains a docking-execution layer (a future
`DockingRunner`, per DD-021) with true streaming downstream analysis
(processing each docking result as it is produced, before the full
candidate population is known), that streaming mode will select
candidates via an absolute, engine-aware docking-score threshold
(`DockingScore.value` compared against a fixed cutoff, interpreted via
`DockingScore.direction` per DD-019) — never `--top-percent`/`--top-n`.

**Rejected alternative.** Applying `--top-percent`/`--top-n`-style
ranking to a true streaming pipeline.

**Rationale.** Top-percent/top-N ranking requires knowing the complete
candidate population before any single candidate can be correctly
confirmed selected or rejected (this is exactly why the eligibility
stage runs before ranking today — see DD-008). A genuinely streaming
pipeline, by definition, does not have the complete population
available upfront: an early candidate cannot be correctly ranked
against candidates not yet produced. An absolute threshold needs no
such completeness — each candidate is evaluated independently against
a fixed cutoff as it arrives.

**Scope boundary.** This decision applies **only** to a future
true-streaming mode fed by a future docking-execution pipeline. It
does **not** change any existing behavior: current `interactions`/
`screen` batch workflows retain `--score-cutoff`, `--top-percent`, and
`--top-n` exactly as they are today — all three remain available,
mutually exclusive, and entirely unaffected by this decision.

**Evidence.** None yet. No docking-execution pipeline or streaming
mode exists in Dock2MD today; this is a planned decision to guide a
future design, not a claim about current behavior or a benchmarked
result.

**Consequence.** When a `DockingRunner`/streaming mode is eventually
designed, `--top-percent`/`--top-n` should not be offered there (or
should be explicitly documented as batch-only), and the streaming
path's selection logic should be built directly on the
`DockingScore`/`ScoreDirection` contract already established in
Checkpoint 1 (DD-019), not on a new, separate scoring representation.

---

## DD-025 — rDock chosen as the actual first second-engine implementation, refining DD-022

**Decision.** rDock/rxDock, not Smina, was implemented as Dock2MD's
actual second docking-engine adapter.

**Relationship to DD-022.** Not a reversal — DD-022's own reasoning
already flagged Smina as merely proving "another PDBQT dialect," and
recommended it only because Checkpoint 1 hadn't yet proven the
non-score seams (pose-format parsing, non-filename identity,
chemistry trust) needed real evidence. A dedicated real-rDock-fixture
audit (obtaining and running real rDock 2013.1 against a real system,
PDB 1YET/geldanamycin) produced exactly that evidence before
implementation began, making rDock the well-justified, evidence-backed
first choice once that audit existed — DD-022's Smina/GNINA sequencing
recommendation for engines *after* the first one is unaffected.

**Evidence.** The rDock/rxDock architecture-audit report (real
fixture, real self-run `rbcavity`/`rbdock`); `EV-ADAPT-006`,
`EV-ADAPT-009`, `EV-ADAPT-010`.

**Consequence.** Smina/GNINA remain the recommended next adapters
(per DD-022's own reasoning: proving score-scanning-seam reuse, then
`ScoreDirection.HIGHER_IS_BETTER`/multi-term scores against a real
engine) — not implemented in this checkpoint.

---

## DD-026 — `DockingPose.chemistry`: the smallest correct model extension for a validated-chemistry pose format

**Decision.** `DockingPose` gains one additive field,
`chemistry: Optional[Ligand] = None`, populated only by an adapter
whose native pose format has been empirically validated (on at least
one real system) as a trustworthy chemistry source in its own right.

**Rejected alternative.** None seriously considered beyond the
original proposal from the architecture audit — implementation
confirmed the originally-proposed shape was correct without needing
redesign.

**Evidence.** `EV-ADAPT-009` (model extension + reconstruction
branch), `EV-ADAPT-010` (real end-to-end confirmation).

**Consequence.** `BuildEngine._reconstruct_md` branches: when no
external reference was resolved but `docking_pose.chemistry is not
None`, reconstruction uses it directly, skipping `AtomMapper`/
`CoordinateTransfer` (built specifically to reconcile a *separate*
reference file's chemistry with untrusted docking-pose coordinates —
inapplicable when the pose's own chemistry is already trusted).
`HydrogenOptimizer`, `ComplexValidator`, and output-safety checks are
never bypassed for this path. Vina's `chemistry` is always `None` —
zero behavior change.

---

## DD-027 — Generic score-schema migration completed once a real second engine existed

**Decision.** With rDock implemented, the `vina_score` naming debt
(DD-020) was resolved: every score-carrying CSV (`interactions.csv`,
`fingerprints.csv`, `comparison.csv`, `screening.csv`,
`retention_detail.csv`, `docking_scores.csv`) now carries five
explicit columns (`docking_engine`/`score_name`/`score_value`/
`score_direction`/`score_units`) instead of one Vina-labeled column.

**Rejected alternative.** Continuing to defer the rename further, or
adding a `vina_score` backward-compatibility alias alongside the new
columns — rejected since no external compatibility promise exists
(package never tagged/released/published) and an alias would
perpetuate exactly the debt this migration exists to close.

**Evidence.** `EV-ADAPT-007`.

**Consequence.** `matrix.csv` deliberately keeps only `score_value`
(not the full five-column set), preserving its minimal, mostly-numeric
export character — a documented exception, not an oversight.
`docking_scores.py::read_score_csv`'s required `--scores-input` column
is now `score_value`; a plain manifest omitting the other four is
labeled with the active `--engine`'s own identity, never silently
assumed to be Vina.

---

## DD-028 — `BuildEngine`/`StructureLoader` adapter injection closes the Checkpoint-1-deferred reconstruction bypass

**Decision.** `BuildEngine` now accepts an injected `engine_adapter`
(defaulting to `get_engine_adapter(config.engine)`); `StructureLoader`/
`BatchLoader` require an explicit `adapter` parameter (no default —
`parser.py` cannot import `docking_engine_adapter.py` without
circularity) instead of hardcoding `ParserFactory.docking()` ==
`DockingPoseParser()`.

**Rejected alternative.** Leaving `BuildEngine`'s reconstruction path
Vina-hardwired (Checkpoint 1's explicit scope boundary) — no longer
acceptable once a second engine's poses actually needed to flow
through `build`/`batch`/`interactions`/`screen`'s shared reconstruction
code.

**Evidence.** `EV-ADAPT-008`.

**Consequence.** `InteractionsEngine` passes its own adapter instance
into its internal `BuildEngine`, so discovery/identity/scoring and
reconstruction pose-parsing can never disagree about which engine is
active. Vina's behavior is unchanged (default adapter is
`VinaEngineAdapter`, identical to the previous hardcoded path).

---

## DD-029 — Mixed-identity-per-file explicitly rejected, not solved

**Decision.** An rDock/rxDock SD/SDF file containing more than one
distinct compound identity is rejected with a clear error — Dock2MD
does not attempt to process the distinct compounds separately from one
file.

**Rejected alternative.** Splitting a mixed-identity file internally
into per-compound groups and processing each independently.

**Rationale.** The one-file-one-compound assumption is threaded
throughout `interactions_engine.py` (discovery, identity resolution,
candidate eligibility, per-file duplicate-identity checking) — safely
generalizing it would require rewriting that assumption everywhere it
appears, not a contained change within the adapter itself. Per the
audit's own explicit stop-condition ("implementation would require
broad unrelated rewrites"), failing explicitly is the correct choice
for this checkpoint.

**Evidence.** `EV-ADAPT-006` (synthetic mixed-identity rejection
test); `EV-LIMIT-030`.

**Consequence.** A user whose rDock/rxDock workflow concatenates
multiple ligands into one SD file must split it into one file per
compound before using Dock2MD — documented as a known limitation, not
silently mishandled.

---

## DD-030 — `--engine` is explicit and identical across all four docking-input commands, never auto-detected

**Decision.** `--engine {vina,rdock}` (default `vina`) is added
identically to `build`, `batch`, `interactions`, and `screen` — the
four commands that consume docking output. No auto-detection is
implemented.

**Rejected alternative.** Auto-detecting the engine from file
extension or content — rejected per the architecture audit's own
Task 8 guidance: file extension alone is not a reliable signal (both
engines could plausibly share `.sd`/`.sdf`-adjacent conventions in the
future), and detection evidence would need to be unambiguous or
explicitly refuse to guess — not yet designed or validated.

**Evidence.** `EV-ADAPT-011`.

**Consequence.** Every existing invocation without `--engine` is
completely unaffected (default `"vina"`), preserving DD-030's
predecessor design goal from the architecture audit: simplicity for
existing users, explicit provenance for anyone using a new engine.

---

## DD-031 — Smina and GNINA implemented together, in one checkpoint, per a real-fixture audit finding a shared architecture

**Decision.** Smina and GNINA were audited together against real
self-run output (Smina 2020.12.10 via conda-forge; GNINA v1.1 CPU-only
via its GitHub-release static binary — no license barrier exists for
either, unlike Glide/GOLD) before any implementation, and implemented
together in one checkpoint once that audit confirmed a shared
architecture: both reuse Dock2MD's existing, unmodified
`DockingPoseParser` entirely for atom/coordinate parsing (confirmed
empirically — the existing parser read both real output files
correctly with zero changes), and only their score-scanning/ranking
layers differ. Glide and GOLD remain explicitly out of scope for this
checkpoint, per DD-022/DD-025's own sequencing.

**Relationship to DD-022/DD-025.** Continues, rather than reopens,
the audit-before-implementation discipline DD-025 established for
rDock — extended here to two engines evaluated jointly specifically
because the audit's own finding (shared atom-grammar reuse) was the
thing that justified a joint checkpoint, not an assumption made in
advance of evidence.

**Evidence.** The Smina/GNINA real-fixture architecture-audit report
(real Smina 2020.12.10 and real GNINA v1.1 CPU-only, both self-run
against the real CID 3152 fixture); `EV-ADAPT-012`–`EV-ADAPT-015`.

**Consequence.** Smina's adapter is materially smaller than GNINA's
(no re-ranking logic, one score term) — the joint checkpoint did not
force artificial symmetry between the two; each adapter's complexity
reflects what its own real output actually required (see DD-033).

---

## DD-032 — GNINA's default primary score is `CNNscore`, matching its own empirically observed default pose ordering; user-configurable via `--gnina-score`

**Decision.** Of GNINA's three real score terms
(`minimizedAffinity`/`CNNscore`/`CNNaffinity`), `CNNscore` is the
default `--gnina-score` Dock2MD ranks/selects on. All three exist
independently on every pose; the default was chosen because a real,
unmodified GNINA run's own `MODEL` ordering was confirmed, empirically,
to already follow `CNNscore`'s rank — matching the tool's own apparent
intent rather than an arbitrary Dock2MD preference.

**Rejected alternative.** Defaulting to `minimizedAffinity` for
consistency with Vina/Smina/rDock's shared physics-based-affinity
convention — rejected because it would silently diverge from what a
user running bare `gnina` and reading its own console output would
expect as "the" score, without an explicit flag telling them so.

**Evidence.** `EV-ADAPT-012` (real run: CNNscore descends
monotonically 0.957→0.838 in raw `MODEL` order; the same file's
`minimizedAffinity` values are not sorted at all).

**Consequence.** A user who wants physics-based-affinity ranking
instead must pass `--gnina-score minimizedaffinity` explicitly — never
inferred, never silently mixed across a batch.

---

## DD-033 — GNINA pose rank is always computed explicitly, regardless of which score is selected as primary — never conditionally

**Decision.** Unlike Smina (whose raw `MODEL` order is confirmed to
already be rank order, unconditionally, for every score it has — it
only has one), GNINA's pose rank is **always** computed explicitly
against whichever score `--gnina-score` selects, exactly mirroring
rDock's `_rank_file` approach — never conditionally skipped just
because the *default* selection (`CNNscore`) happens to already match
raw file order.

**Rejected alternative.** Trusting raw `MODEL` order whenever
`--gnina-score cnnscore` (the default) is active, and only re-ranking
for the other two choices — rejected because it would make `--pose
N`'s meaning ("the Nth-best pose") silently depend on an unrelated
flag: the same `--pose 1` could mean two different real poses purely
because of which `--gnina-score` was passed, with no ranking-mechanism
difference visible to the user.

**Evidence.** `EV-ADAPT-012` (real run: `CNNscore` and
`minimizedAffinity` rankings are confirmed to disagree — the best
`CNNscore` pose is not the best `minimizedAffinity` pose); `EV-ADAPT-013`
(re-ranking confirmed to select genuinely different underlying docked
coordinates for "pose 1" depending on which primary score is active).

**Consequence.** GNINA's adapter is structurally closer to rDock's
(mandatory explicit ranking) than to Smina's or Vina's (trusted raw
order) — the PDBQT-family atom-grammar similarity to Smina/Vina does
not imply the same ranking-trust guarantee; each engine's ranking
behavior is verified on its own evidence, never assumed by format
family.

---

## DD-034 — GNINA's non-primary score terms are preserved as an additive, audit-only `raw_scores` field on `DockingScoreRecord`, never added to `DockingScore` itself

**Decision.** `DockingScoreRecord` gains one additive field,
`raw_scores: Optional[dict[str, float]] = None`, populated only by
GNINA (the only adapter with more than one real score term per pose),
preserving whichever two of its three terms were not selected as
primary. Surfaced as one additive JSON column in `docking_scores.csv`
only. `DockingScore` itself is untouched — it remains a single-score
object (`engine`/`name`/`value`/`direction`/`units`) for every engine.

**Rejected alternative.** Redesigning `DockingScore` into a
multi-score object (e.g. a list/dict of named scores) so every score
term could be ranked/compared symmetrically — explicitly rejected per
direct instruction: no such redesign without source-level evidence
proving it necessary, and none was found. Every other adapter
(Vina/Smina/rDock/rxDock) has exactly one real score term; GNINA's
extra two terms are needed for audit/provenance, not for ranking or
selection, which only ever needs one value plus one direction.

**Evidence.** `EV-ADAPT-013`, `EV-ADAPT-014` (real `docking_scores.csv`
output confirmed to carry a populated `raw_scores` JSON column for
every real GNINA row).

**Consequence.** Selection/ranking logic in `score_selection.py` needed
zero changes — it still only ever reads `record.score`. A user who
wants the non-primary terms for their own downstream analysis has them
available in the audit CSV, without Dock2MD ever needing to decide how
to rank across three simultaneous scores.

---

## DD-035 — Smina needs no re-ranking machinery; its adapter is deliberately smaller than GNINA's or rDock's

**Decision.** `smina_parser.py` reuses `DockingPoseParser` for atoms
and adds only a lightweight score-line scanner (`REMARK
minimizedAffinity`) — no sorting/ranking pass, since Smina's own raw
`MODEL` order is confirmed, empirically, to already be rank order
(matching Vina's own guarantee).

**Rejected alternative.** Building Smina's adapter around the same
`_rank_file`-style explicit-ranking machinery as rDock/GNINA "for
consistency" — rejected as unjustified complexity: Smina has exactly
one score term and its own file format already guarantees rank order,
so an explicit re-ranking pass would do nothing but redundantly
re-derive the order the file already has.

**Evidence.** `EV-ADAPT-012` (real run: 5 modes' `minimizedAffinity`
values already descend in raw file order, -11.75/-11.55/-11.20/-10.56/
-10.53).

**Consequence.** Confirms that "shares Vina's PDBQT atom grammar"
(true for Smina, GNINA, and Vina alike) is a separate question from
"raw record order is trustworthy rank order" (true for Vina and Smina,
false for GNINA) — each adapter's complexity is justified by its own
engine's real behavior, not by which other engines it happens to share
a file format with.

---

## DD-036 — `DockingUnit`: a compound-level discovery/identity handle, generalized to support container-backed engines without redesigning the adapter Protocol's shape

**Decision.** A real, authentic Schrödinger Glide `_pv.maegz` output
file (obtained from another researcher, no redistribution restriction,
acknowledgment owed to them — see EV-ADAPT-016) was inspected directly
and confirmed to hold ONE receptor block plus ~490,000 ligand-pose
blocks in a SINGLE physical file — a genuine, real-world "multi-
compound container" output pattern, not a hypothetical one. Every
adapter implemented before this checkpoint (Vina, rDock/rxDock, Smina,
GNINA) assumes one physical file IS one compound, with `discover()`
returning `Path`s and `identify()`/`scan_scores()`/`parse_pose()`
taking a `Path` directly. That assumption cannot represent Glide's
real output shape at all.

`DockingUnit` (`models.py`) — a frozen `(path, entry_index=None)` pair
— is introduced as the one thing threaded through
`discover()`→`identify()`→`scan_scores()`→`parse_pose()` instead of a
bare `Path`. `entry_index` stays `None`, always, for every currently
implemented (file-backed) adapter — a lossless, zero-behavior-change
wrap of the same `Path` those adapters already used. A future
container-backed adapter (e.g. Glide) can return many units sharing
one `path`, distinguished by an adapter-defined `entry_index` —
`DockingUnit` makes no assumption about what that integer actually
addresses inside the container.

**Rejected alternative.** Requiring a container-backed engine's output
to be pre-split into one small file per compound before Dock2MD could
process it (a `dock2md glide-split` conversion step), keeping the
Protocol itself untouched. Initially proposed, then explicitly
rejected: forcing a real, confirmed production output pattern (a
490,000-compound file) through a workaround that would create
hundreds of thousands of temporary files contradicts Dock2MD's planned
large-library/streaming direction, and treats a genuine engine output
model as an inconvenience to be engineered around rather than
supported directly.

**Scope of this checkpoint.** `DockingUnit` and its threading through
every existing call site (`docking_engine_adapter.py`'s Protocol and
all 4 concrete adapters; `parser.py`'s `check_no_duplicate_docking_identities`/
`DirectoryMatcher.find`/`StructureLoader.load`/`BatchLoader.jobs`;
`docking_scores.py`'s `DockingScoreRecord.container_entry`;
`engine.py`'s `BuildEngine`; `interactions_engine.py`'s
`_run_single`/`_run_batch`/`_run_with_score_selection`/
`_resolve_and_process`; `BuildConfig.container_entry`/
`InteractionsConfig.container_entry`) is implemented and tested this
checkpoint. **No Glide adapter is implemented.** The real `_pv.maegz`
fixture proved the container pattern is real and motivated the
abstraction; it did not, by itself, justify committing to Glide's
exact per-compound indexing scheme (block offset vs. internal index
vs. something else) inside one checkpoint — that remains a Glide-
adapter-specific implementation detail for a future, separate
checkpoint, per DD-022/DD-025/DD-031's own audit-before-implementation
sequencing.

**One latent bug fixed as part of this change, unrelated to Glide.**
`DirectoryMatcher.find()` hardcoded `CompoundIdentity.from_docking_filename()`
internally rather than using the active engine adapter's own
`identify()` — masked for every engine implemented so far only because
each one's filename-derived identity happens to already agree with its
real, adapter-computed identity (rDock/rxDock's identity is embedded
in file content, not just the filename, but in practice never
disagreed with the filename in any real fixture inspected). `find()`
now accepts an optional, precomputed `identity` string (defaulting to
the previous filename-only behavior for every existing caller that
doesn't pass one), and every internal caller that already has the
adapter's own computed identity (`BatchLoader.jobs()`,
`InteractionsEngine._resolve_and_process`, `candidate_eligibility.py`)
now passes it explicitly.

**Evidence.** `EV-ADAPT-016` (real ~490,000-entry Glide `_pv.maegz`
inspection; `DockingUnit` implementation and threading; zero-
regression full-suite confirmation).

**Consequence.** Every one of the 464 pre-existing tests passes
unmodified in behavior (two tests asserting `discover()`'s exact old
`list[Path]` return shape were updated to unwrap `.path`, since that
return-type change is this decision's explicit, intended surface —
not a regression). 10 new tests (`test_docking_unit.py`) prove the
abstraction itself: a synthetic `FakeContainerAdapter` (no real Glide
fixture/adapter required) confirms `BatchLoader.jobs()` correctly
yields multiple `ParserResult`s from `discover()` returning multiple
units that share one physical `path`, that
`check_no_duplicate_docking_identities` does not confuse distinct
container entries sharing a path for a duplicate file, and that it
still correctly rejects a genuine identity collision between two
container entries.

---

## DD-037 — `GlideEngineAdapter`: identity/pose/score semantics chosen from real, empirically-resolved ambiguity, not from documentation alone

**Decision.** A `GlideEngineAdapter` was implemented against the real
`_pv.maegz` fixture (see DD-036/EV-ADAPT-016), using `DockingUnit`
(one unit per resolved compound identity, all sharing one container
`path`, distinguished by `entry_index`) rather than a split-to-files
workaround. Every non-obvious semantic choice below was resolved by
directly inspecting real data, not assumed from Schrodinger's public
documentation (which does not fully specify these fields) — see the
Glide real-fixture-semantics audit report and `EV-ADAPT-017`.

**Identity.** The raw `s_m_title` string, VERBATIM (including any
LigPrep `.0`/`.1`/`.2` state suffix) — never normalized/collapsed. A
real confirmed case shows suffix assignment is not globally consistent
across separate occurrences of what may be the "same" state; treating
each distinct title string as its own identity is the conservative
choice, consistent with Dock2MD's project-wide principle of never
inferring identity from geometry/chemistry, only from the docking
output's own recorded label (the same principle `CompoundIdentity`
already applies to every other engine).

**The identity safety net — `(title, atom_count, chemistry_signature)`,
not `(title, atom_count)` alone.** Real data proved title alone is NOT
always chemically unambiguous: the bare title `ZINCfh000001o3o9`
covers a 43-atom docked structure (two exact-duplicate occurrences)
AND, separately, a chemically DIFFERENT 42-atom structure, in the same
real file. An earlier version of this adapter grouped by
`(title, atom_count)` alone to fix this — but a follow-up, explicitly
requested hardening pass ("distinct structures can share the same
atom count") proved THAT was also insufficient. A dedicated, full-
file audit (all 490,243 real ligand blocks; 62.2s unsanitized pass 1)
found 33,839 real `(title, atom_count)` groups with 2+ entries, and
**12,883 of them (38%) contain chemically DIFFERENT structures despite
matching on both title and atom count** — not a rare edge case. Every
differing group split into exactly 2 distinct structures (never 3+),
consistent with LigPrep enumerating a tautomer/regiochemistry pair
under one shared title with no distinguishing suffix. Real docking
scores for these pairs differ by 0.000–5.704 kcal/mol (mean 0.615;
over half differ by >0.5 kcal/mol) — real, scientifically meaningful
differences that score alone cannot reliably flag either (some pairs
tie exactly).

The adapter therefore groups by
`(title, atom_count, chemistry_signature)`, where the signature is a
deterministic RDKit-derived value: `Chem.SanitizeMol` +
`Chem.AssignStereochemistryFrom3D` (stereochemistry derived from the
REAL DOCKED 3D CONFORMER — never from the file's embedded
`s_st_Chirality_*` LigPrep tags, which describe the INPUT 2D
structure's parity, not the actual docked structure) + canonical
isomeric SMILES (`Chem.MolToSmiles(..., isomericSmiles=True)`, which
captures connectivity, stereochemistry, formal charge, and isotopes
together — nothing stripped beforehand). The signature is computed
ONLY for entries in a `(title, atom_count)` group that actually has
2+ members — the common case (a title/atom_count pair with exactly
one real entry, the large majority) never pays this cost, keeping
discovery cheap for the population that doesn't need disambiguation.
A signature-computation failure (a real, confirmed possibility — a
genuine RDKit valence error was found elsewhere in the full file) is
treated as its own always-unique identity, never silently merged with
anything else, since it could not be verified. The first-seen variant
(by whichever discriminator actually distinguished it — atom_count,
signature, or both) keeps the bare title; every later distinct variant
gets a Dock2MD-assigned `#2`/`#3`/... suffix (never a real Glide/
LigPrep convention — documented as such). This was not a hypothetical
precaution: the real subset fixture committed under
`tests/fixtures/glide/` was extended with a real, confirmed example of
exactly this case (`ZINCfh000000hqm0`, two real 25-atom
regiochemistry isomers at the original file's blocks 162/849, real
scores -7.460/-7.004), and dedicated tests
(`test_variant_disambiguation_matches_real_atom_counts`,
`test_variant_disambiguation_catches_same_atom_count_different_chemistry`)
pin both cases.

**Rejected alternative (canonical SMILES from the file's own 2D/parity
data, without 3D re-perception).** Considered and rejected: trusting
the embedded `s_st_Chirality_*` LigPrep tags directly instead of
deriving stereochemistry from the real 3D conformer. Rejected because
those tags describe the INPUT structure's parity (pre-docking), not
necessarily the actual docked 3D geometry's stereochemistry — the
conformer is the ground truth for what Glide actually produced and
Dock2MD actually reconstructs from; a chemistry signature meant to
distinguish real docked structures must be derived from that same
ground truth, not a separate, earlier-stage annotation.

**Rejected alternative (score-based disambiguation).** Considered and
rejected: using "does the score differ" as a cheaper proxy for "is the
chemistry different," avoiding RDKit signature computation entirely.
Rejected because the real audit found exact score ties within
differing-chemistry groups — score alone cannot reliably distinguish
them.

**Pose semantics.** `i_i_glide_posenum`/`i_i_glide_confnum` are
confirmed EMPIRICALLY NOT usable as a pose-rank field (no correlation
with score rank or file position across a real 31-entry sample
spanning the whole file); `i_i_glide_lignum` is confirmed a campaign-
wide, not per-file, monotonic index. Dock2MD's "pose N" therefore
means the Nth OCCURRENCE of one resolved identity, IN FILE ORDER —
never these Glide-internal bookkeeping fields. For the ~89% of
identities with exactly one real occurrence, this is indistinguishable
from every other engine's "pose 1" convention; for the rest, "pose 2"
genuinely means "the second time this exact identity's exact structure
appeared in the file" (usually an exact duplicate, per real evidence —
see EV-ADAPT-017).

**Score.** `r_i_docking_score` (falling back to `r_i_glide_gscore` if
ever absent — the two were confirmed identical in every one of 31 real
sampled entries, 0 divergences). `units="kcal/mol"` is asserted from
Glide's own well-established published documentation convention, NOT
derived from anything inside the file itself (no unit string appears
anywhere in a real `_pv.maegz` file) — this is a materially different
evidentiary basis than rDock's score, which uses `units=None` because
no such external convention could be confidently cited; Glide's is
citable, so an explicit unit is asserted here.

**Native chemistry.** `provides_native_chemistry = True` — real
Maestro ligand blocks carry complete bond order/formal charge/explicit
hydrogens (confirmed via RDKit sanitization succeeding without
`AddHs()`, unlike rDock/rxDock's own output). Unlike rDock's `True`
(cross-validated against an INDEPENDENT reference ligand on a real
system, PDB 1YET), this is validated via INTERNAL consistency only
(RDKit sanitization + correct real formula/charge) — no independent
reference exists for this fixture; recorded as a real evidentiary
scope difference, not glossed over.

**`container_backed` protocol flag.** A single physical `_pv.maegz`
file is never one compound, even though it is not a directory —
breaking every other engine's "a single file is a single-compound
input" assumption baked into `InteractionsEngine.run()`'s dispatch and
`_candidate_docking_units()`. Rather than inferring this from file
content or extension, the adapter declares it explicitly
(`container_backed = True`, `False` for every other adapter) — the
smallest, most explicit fix, mirroring how `provides_native_chemistry`
already works. `build` (which reconstructs exactly one named compound)
is explicitly rejected for a `container_backed` engine with an
actionable error directing the user to `interactions`/`screen`; `batch`
needed no change at all — it already iterates purely through
`discover()`.

**Rejected alternative (build support via a new `--compound-id`
selector).** Considered and rejected for this checkpoint: would add
real CLI/config surface (a new selector flag, disambiguation against
`--container-entry`) to support a corner case (`build` against a
container) when the realistic, intended Glide workflow — screening a
whole HTVS container through `interactions`/`screen` — already works
completely. Recorded as `EV-LIMIT` rather than spending scope on it.

**Performance: discovery is a real, one-time text-adjacent (RDKit,
unsanitized) linear pass, not a hand-rolled Maestro text parser.**
Considered and rejected: writing a bespoke state-machine text scanner
for speed, avoiding RDKit's per-block graph-construction overhead
entirely. Rejected in favor of reusing RDKit's own already-correct
Maestro parser (via `Chem.MaeMolSupplier(..., sanitize=False)` for the
lightweight discovery/scoring pass, full `Chem.SanitizeMol()` only for
the one specific entry `parse_pose()` actually needs) — consistent
with this project's established preference for reusing a proven parser
over reimplementing one, and lower-risk given Maestro's real format
edge cases (multi-line quoted values, nested sub-blocks) that a
hand-rolled scanner would need to get right. Real, measured cost: see
`EV-ADAPT-017`.

**Performance: a resumable, monotonic supplier cache, found necessary
by direct measurement, not assumed necessary in advance.** The first
working `parse_glide_pose()` implementation reopened the container
from scratch on every call — a real benchmark on a 50,000-real-block
slice measured this at ~28ms for an early block but ~5.5 SECONDS for a
late one (linear in block position), meaning a full sequential batch
run over N compounds would cost O(N²), not O(N) — genuinely infeasible
at real (~490,000-entry) scale. Fixed by caching one resumable,
forward-only supplier iterator per container path, resumed across
calls when requests arrive in non-decreasing block order (the real
order `discover()`/`BatchLoader`/`InteractionsEngine._run_batch`
already iterate in) and falling back to a correctness-preserving
restart-from-scratch only for genuinely out-of-order access. Confirmed
by re-measurement: sequential cost dropped to a flat ~0.3ms/call
average across all 45,871 identities in the same 50,000-block slice —
an O(N) total cost. This was found and fixed DURING this checkpoint's
own real-fixture validation, not deferred as a known limitation, since
it would otherwise make the adapter unusable at its own realistic
scale.

**Performance: the chemistry-signature discovery pass reintroduced,
then fixed, the exact same non-monotonic-access class of defect —
found by direct measurement, not assumed away a second time either.**
The first working chemistry-signature pass (added for the identity
hardening above) computed signatures by iterating candidate blocks
GROUPED BY TITLE — but a title's repeat occurrences can sit anywhere
later in the file, so this requested blocks out of ascending order
across different titles, defeating the resumable supplier cache's
one-sequential-pass guarantee for the exact same reason the original
`parse_glide_pose()` defect did. Caught by direct re-benchmarking on
the same real 50,000-block slice (the fix run hung well past 5 minutes
where the fixed version completes in ~13s) rather than assumed correct
from the docstring's own claim. Fixed by collecting ALL candidate
block indices FIRST, sorting them ascending, and computing every
signature in that single monotonic pass BEFORE any per-title
regrouping — restoring the one-sequential-pass guarantee. Confirmed by
re-measurement: full discovery (pass 1 + the selective chemistry-
signature pass 2 together) on the real 50,000-block slice: 13.18s,
82.4MB peak memory delta (up from the pass-1-only 6.16s/76.2MB
measured before this hardening pass -- the chemistry-signature pass
adds real, but now linear, not quadratic, cost). Extrapolated (not
directly measured) full-file (~490,243-entry) cost: ~129s discovery,
~808MB peak memory -- consistent with an independent full-file
measurement (a dedicated audit fork's direct, non-extrapolated run:
62.2s pass 1 + 75.9s pass 2 = 138.1s on the real full file, 33,839
real (title, atom_count) candidate groups, 68,855 candidate blocks,
12,883 groups, 38%, genuinely chemically heterogeneous). Sequential
`parse_pose()` cost is unaffected by this change (re-confirmed: flat
~0.3ms/call average, unchanged from the earlier fix).

**Evidence.** `EV-ADAPT-017` (real semantics audit + implementation +
performance findings), `EV-ADAPT-018` (real end-to-end pipeline:
reconstruction/PLIP/fingerprint/selection), `EV-ADAPT-019` (real full-
file chemistry-signature-collision audit; resumable-cache non-
monotonic-access validation), `EV-LIMIT-036`–`EV-LIMIT-040`.

**Consequence.** 35 Glide tests (27 unit + 8 integration), all against
either the real committed subset fixture (extended with a real,
confirmed same-title+atom_count-but-different-chemistry example,
`ZINCfh000000hqm0`) or synthetic edge cases the real subset cannot
exercise (receptor-count anomalies). Full 509-test suite passes with
zero behavior change for Vina/rDock/Smina/GNINA.

**Hardening: nitrogen stereocenters excluded from the chemistry
signature -- audited and found harmless to real data, applied anyway
as a real, known-risk precaution.** `AssignStereochemistryFrom3D`
perceives stereo purely from geometry, with no concept of
configurational STABILITY -- a free amine nitrogen pyramidally
inverts on a nanosecond timescale at room temperature (real,
established chemistry) and is not a stable, prepared-state-
distinguishing property the way a carbon stereocenter's configuration
is. Left unfiltered, this was a real theoretical risk of a pose-
dependent identity artifact: the same prepared molecule, docked/
minimized twice, could show a flipped nitrogen pyramidal sense purely
from which local geometry the optimization settled into, and get
incorrectly split into two identities. A dedicated audit of all 19
real (title, atom_count) groups with matching topology but differing
full signature found this did NOT actually happen anywhere in the
real file -- every one remained genuinely distinct (a real carbon or
other stable stereocenter difference was always independently
present) even after nitrogen stereo was stripped and re-checked. The
filter (`_strip_unstable_nitrogen_stereo`) was applied to the
production signature anyway: it is zero-cost, does not reduce
discriminating power for any real case found, and removes a real
failure mode for data not yet seen. Deliberately a coarse rule
(excludes every nitrogen stereocenter, not only genuinely free ones)
-- correctly distinguishing a rare, truly constrained/bridged
nitrogen from an ordinary free amine would need real ring-strain
analysis not justified by any evidence found. 3 new synthetic
mechanism tests (the real fixture has no nitrogen-stereocenter case to
exercise this against) confirm the filter collapses a nitrogen-only
difference while preserving a genuine carbon-stereocenter difference,
and that it is a true no-op for the real fixture's own cases (none of
which involve nitrogen stereo).

**Evidence.** `EV-ADAPT-020` (real full-file nitrogen-stereo audit;
mechanism validated on synthetic molecules mirroring the real pattern
found). Full 512-test suite passes with zero regressions elsewhere.

---

## DD-038 — `AutoDock4EngineAdapter`: independent GA runs are poses, ranked explicitly; cluster metadata preserved as auxiliary provenance, never collapsing the pose population

**Decision.** A real, authentic AutoDock4 4.2.6 + AutoGrid4 4.2.6 run
(bioconda, genuine compiled binaries) was self-run against the
established real CID 3152 receptor fixture before any implementation
(20 independent GA runs, `rmstol 2.0` clustering enabled) -- see the
AutoDock4 real-output audit report and `EV-ADAPT-021`. `.dlg` output
is one file per compound, closer in shape to rDock than to Glide (no
`DockingUnit` container semantics needed -- `entry_index` stays
`None`). Every real `DOCKED:`-prefixed atom/coordinate block is
byte-identical Vina-style PDBQT after stripping the literal 8-
character `"DOCKED: "` prefix -- confirmed empirically, and the
existing `DockingPoseParser` is reused completely unmodified (the
target run's stripped block is written alone to a small real
temporary file, then parsed exactly as any Vina/Smina/GNINA/AutoDock4
PDBQT block would be).

**Poses = all N independent runs, never the clustered representatives.**
AutoDock4 genuinely distinguishes two real concepts: independent GA
runs (1..N) and clusters (runs grouped by RMSD, ranked by best member
energy). A real, later section of the same file --
`"LOWEST ENERGY DOCKED CONFORMATION from EACH CLUSTER"` -- duplicates
coordinates for only the (fewer) cluster representatives, but
confirmed empirically to OVERWRITE the atom-type column with an RMSD
value, corrupting element assignment if ever parsed as atoms; this
section is never read here at all, for either atoms or scores.
Dock2MD's `pose_number` addresses ALL N real runs, ranked explicitly
by score (raw run order confirmed empirically NOT to be rank order --
Run 1=-11.67, Run 2=-11.38, Run 3=-11.35, Run 4=-11.69 kcal/mol on the
real fixture) -- the same principle rDock/GNINA already established.
Real cluster rank/sub-rank/size/intra-cluster-RMSD/reference-RMSD
(parsed from the real RMSD TABLE section, whose data rows are
reliably identified by AutoDock4's own literal `"RANKING"` grep-marker
token at line end) are preserved as auxiliary, audit-only metadata in
`DockingScoreRecord.raw_scores`, mirroring GNINA's pattern -- never
read by ranking/selection logic.

**Rejected alternative (pose = cluster representative only).**
Considered and explicitly rejected per the audit's own finding:
collapsing to only the 3 real cluster representatives is a lossy,
one-way transformation (a user who wants only cluster representatives
can already filter post-hoc using the preserved cluster metadata; the
reverse -- recovering individual runs from only 3 saved
representatives -- is not possible). Matches every other Dock2MD
engine's "pose N addresses the full available population" convention.

**Score.** "Estimated Free Energy of Binding" -- confirmed
`lower_is_better` both empirically (real cluster ranking order) and
from the official AutoDock4 User Guide. `kcal/mol` units are
confirmed printed LITERALLY in the real output text itself -- the
strongest evidentiary basis of any engine adapted so far (stronger
than Glide's doc-only inference; rDock's SCORE was left unasserted
for lack of any citable convention at all). Secondary real terms
(Ki, intermolecular/vdW+Hbond+desolv/electrostatic/internal/
torsional/unbound energies) preserved in `raw_scores`, mirroring
GNINA. Ki's real printed unit genuinely varies (AutoDock4 auto-scales
pM/nM/uM/mM to keep the number in a convenient range) -- normalized to
Molar (`ki_molar`) before storage so `raw_scores` is never silently
unit-ambiguous across records.

**Native chemistry.** `provides_native_chemistry = False` -- same
AutoDock-atom-typed, no-bond-order limitation as Vina/Smina/GNINA,
confirmed empirically (no improvement over Vina's own PDBQT). A
reference ligand is always required, exactly as for Vina/Smina/GNINA.

**Architecture fit.** Fits `DockingEngineAdapter`/`DockingUnit` with
zero contract changes -- `container_backed = False`,
`entry_index` stays `None` throughout. `DockingPoseParser` doesn't
recognize AutoDock4's own score lines (only Vina's `REMARK VINA
RESULT:`), so `.score` is set explicitly after reuse -- the same
established pattern Smina/GNINA already use for the identical reason.

**Evidence.** `EV-ADAPT-021` (real self-generated AutoDock4 output
audit + implementation; real end-to-end reconstruction/PLIP/
fingerprint/selection). `EV-LIMIT-041`–`EV-LIMIT-043`.

**Consequence.** 28 new tests (20 unit + 8 integration), all against
either the real committed fixture or synthetic edge cases it can't
exercise (missing clustering section, malformed score lines, Ki
unit-scale variety). Full 540-test suite passes with zero behavior
change for Vina/rDock/Smina/GNINA/Glide.

---

## DD-039 — Ligand-input preparation: preserve existing valid 3D by default; force-field optimization is opt-in

**Decision.** When a ligand input already carries valid 3D coordinates
(e.g. a real SDF/MOL2 conformer), Dock2MD's future preparation layer
preserves those coordinates by default. Force-field re-optimization of
an already-valid conformer is opt-in, never automatic.

**Rejected alternative.** Always running MMFF94 (or any force field)
over every ligand input before engine-native preparation, regardless
of whether it already has valid 3D coordinates.

**Rationale.** Real-fixture evidence: re-optimizing CID 3152's real,
already-valid deposited SDF conformer with MMFF94 moved heavy atoms
0.41 Å RMSD for no scientific gain — a real, measurable, unjustified
perturbation of a perfectly good input. Silently changing a user's
supplied geometry by nearly half an Angstrom has no justification when
nothing was wrong with it to begin with.

**Scope boundary.** This decision governs ligand *input already
carrying 3D coordinates only*. SMILES/2D-only input has no existing 3D
to preserve and always requires embedding — see DD-041.

**Evidence.** `EV-PREP-006` (real MMFF94 re-optimization RMSD
measurement on the real CID 3152 conformer).

**Consequence.** The future preparation-provenance manifest records
`source_3d` as `input` (preserved, unmodified) vs. `etkdg_generated`
(newly embedded) so downstream consumers can always tell which
happened, per compound.

---

## DD-040 — Force-field fallback boundary: MMFF94 default, UFF only for organic-adjacent parameter gaps, explicit error for bonded metals

**Decision.** MMFF94 (not MMFF94s — no observed difference on any
real/constructed molecule tested) is the default force field for any
ligand-preparation step that does require optimization or embedding
(per DD-039/DD-041). UFF is a permitted fallback **only** when MMFF94
lacks parameters for an otherwise organic/organic-adjacent structure
(e.g. boron). Any ligand containing a **bonded** transition/post-
transition metal must raise an explicit preparation error rather than
silently falling back to UFF.

**Rejected alternative.** Treating UFF as a universal fallback
whenever MMFF94 fails, regardless of the reason for the failure.

**Rationale.** Real, constructed edge-case tests: a boronic acid has
no MMFF94 boron parameters but optimizes successfully under UFF — a
scientifically reasonable, narrow gap-filling use. A bonded
organometallic fragment (`O=C(O[Zn])c1ccccc1`, one connected
component) fails **both** MMFF94 and UFF (`UFFTYPER: Unrecognized atom
type: Zn+2`) — confirming UFF does not meaningfully cover real
coordination chemistry, and any apparent "success" on a disconnected
metal counter-ion is a degenerate no-op (no bonds to parameterize),
not evidence of real capability.

**Evidence.** `EV-PREP-006` (real MMFF94/UFF parameterization tests on
real edge-case SMILES, including the real bonded-Zn failure).

**Consequence.** The preparation-provenance manifest records
`force_field`/`variant` and `fallback_used` per ligand; a ligand that
fails both MMFF94 and UFF for a bonded-metal reason is rejected with
an explicit `failure_reason=force_field_unparameterized`, never
silently skipped or passed through with an unoptimized/invalid
geometry.

---

## DD-041 — ETKDGv3 multi-conformer embedding for SMILES/no-3D ligand input, with an explicit stereochemistry-provenance flag

**Decision.** Ligand input with no existing valid 3D (bare SMILES, or
2D-only structures) is embedded via RDKit ETKDGv3 with roughly 10–20
conformers, each optimized (per DD-040), and the lowest-post-
optimization-energy conformer selected. Any stereocenter left
unspecified by the input SMILES that ETKDG must resolve during
embedding is explicitly flagged in provenance as arbitrarily assigned.

**Rejected alternative.** A single ETKDGv3 embed with no multi-
conformer search; silently accepting whatever enantiomer ETKDG/Open
Babel happens to assign to an unspecified stereocenter.

**Rationale.** Real benchmark on CID 3152's own SMILES: a single embed
reaches 91.6 kcal/mol best MMFF94 energy; a 10-conformer search reaches
83.7 kcal/mol (a real, material 8.9 kcal/mol improvement) at negligible
cost (0.5 s); 50 conformers found no further improvement over 10.
Separately, and not part of the original audit hypothesis: embedding a
real stereocenter-bearing SMILES with its stereo marker deliberately
stripped causes **both** RDKit ETKDG and `obabel --gen3d` to silently
assign one arbitrary enantiomer, with no warning from either tool —
a genuine scientific-integrity hazard for any future SMILES-only
ligand-input path if left unflagged.

**Evidence.** `EV-PREP-007` (real ETKDGv3 conformer-count benchmark;
real demonstration of silent arbitrary stereo assignment by both
RDKit and Open Babel).

**Consequence.** The preparation-provenance manifest records
`embedding_method` (ETKDGv3 + conformer count + seed) and
`stereochemistry_source` (`input` vs.
`arbitrarily_assigned_during_embedding`) per ligand — the latter is a
scientific-integrity field, not cosmetic, and must never be silently
omitted for a compound with an unspecified stereocenter.

---

## DD-042 — Meeko preferred over generic Open Babel as the default engine-native ligand/receptor PDBQT preparation tool

**Decision.** Meeko (`mk_prepare_ligand.py`/`mk_prepare_receptor.py`)
is the default tool for producing engine-native PDBQT for the
AutoDock-family engines (Vina, AutoDock4, Smina, and — provisionally,
pending real verification per DD-046 — GNINA). Generic Open Babel
conversion remains available for non-PDBQT routes (e.g. MOL2 for
rDock, SDF↔MOL2 round-trips) where no chemistry-annotation gap exists.

**Rejected alternative.** Using generic `obabel` as the default PDBQT
generator for every engine, matching the ad hoc pattern observed in
the real `runner_audit_inputs/` files.

**Rationale.** Real, direct comparison on both the real CID 3152
ligand and the real `Final.pdb` receptor: Meeko embeds
`REMARK SMILES`/`REMARK SMILES IDX` (ligand) enabling safe future
chemistry reconstruction; generic `obabel` embeds neither. Meeko also
writes spec-correct PDB occupancy (1.00) where `obabel` writes 0.00.
On the receptor side, both tools produce structurally interchangeable
PDBQT (same atom count/coordinate frame/polar-H convention), but their
partial-charge assignments diverge sharply from each other and from
the real pre-existing `Final.pdbqt` — confirming charge-model choice
must be a deliberate, Meeko-anchored default, not whatever a given
converter happens to default to.

**Evidence.** `EV-PREP-003` (real receptor-conversion tool comparison)
and `EV-PREP-005` (real ligand-conversion-route comparison).

**Consequence.** The future preparation layer's `engine_native_prep_
tool` provenance field defaults to `meeko` for AutoDock-family engines;
Open Babel remains the tool of record for rDock's MOL2 route and for
lossless SDF↔MOL2 conversions, where Meeko does not apply.

---

## DD-043 — Ligand PDBQT accepted as a Dock2MD preparation-source input only when chemistry-annotated or paired with a companion reference file

**Decision.** A raw ligand PDBQT is accepted directly as Dock2MD
ligand-library input only if it carries a `REMARK SMILES` (or
equivalent Meeko-style) annotation, or is explicitly paired with a
companion chemistry-source file (SDF/MOL2/SMILES) supplying the
reference chemistry. An unannotated, unpaired PDBQT is rejected as a
preparation source with an actionable error.

**Rejected alternative.** Accepting any ligand PDBQT unconditionally
as input, on the theory that engines dock PDBQT natively anyway.

**Rationale.** This is the same rule already established for
reference-ligand reconstruction (`EV-CHEM-001`/`EV-LIMIT-023`), now
directly confirmed to apply equally to ligand-preparation input: a
real, direct reverse-conversion attempt on the real, unannotated CID
3152 PDBQT (`Conformer3D_CID_3152.pdbqt`) produced open-valence/
radical atoms via geometry-only bond perception and silently lost the
real R stereocenter. An engine can still legitimately *dock* an
unannotated PDBQT — it doesn't need bond-order information to run —
but Dock2MD's downstream reconstruction/PLIP/fingerprint pipeline
always needs reliable chemistry, which an unannotated bare PDBQT
cannot supply. Requiring a companion reference file elsewhere in
Dock2MD's architecture (rather than only accepting annotated PDBQT) is
consistent with how a docked-pose PDBQT is already treated separately
from its reference-ligand chemistry source throughout the existing
adapter architecture.

**Evidence.** `EV-PREP-001` (real chemistry-loss confirmation on the
real CID 3152 PDBQT) and `EV-PREP-005` (real failed reverse-conversion
attempt).

**Consequence.** Dock2MD's future ligand-input contract distinguishes
two roles per ligand — the engine-execution input (may be PDBQT) and
the reference-chemistry source (must be annotated PDBQT, or SDF/MOL2/
SMILES) — never conflating "the engine can dock this file" with "this
file is a safe chemistry source."

---

## DD-044 — Tabular SMILES-library ligand input: explicit/safe-allowlist column selection, synthetic row-based identity fallback, no silent auto-correction

**Decision.** CSV, TSV, `.smi`/`.smiles`, and XLSX are first-class
supported ligand-library input formats. Column selection for tabular
formats uses an explicit `--smiles-column`/`--id-column` CLI contract,
with auto-detection restricted to a narrow, unambiguous allowlist
(`{smiles, canonical_smiles, isomeric_smiles}` for the SMILES column;
`{id, cid, compound_id}` for the identifier column, exact match only).
Any ambiguity (more than one allowlist match) is a hard error, not a
silent pick. A table with no identifiable ID column falls back to a
synthetic `row_<n>` identity, explicitly marked
`id_source=synthetic_row_index` in provenance — never a guessed
column.

**Rejected alternative.** Fuzzy/heuristic column-name guessing (e.g.
picking any column whose header contains "smiles" or "id" as a
substring), or silently defaulting to the first column.

**Rationale.** Real testing against the real `smiles.xlsx` (single,
unambiguous `SMILES` column, no ID column at all) confirms the
allowlist approach resolves the real file correctly. A real,
constructed 2-column file carrying both `smiles` and `isomeric_smiles`
headers confirmed that broader/fuzzier auto-detection would produce a
genuine ambiguity Dock2MD must refuse to silently resolve. CSV/TSV
delimiter must follow strictly from the file extension (no sniffing) —
confirmed no safe default sniffer exists in the tooling tested. XLSX
carries two real extra risks CSV/TSV do not: multiple sheets (requires
a single-sheet guard or explicit `--sheet` selector) and live formula
cells (must be read as evaluated literal values via `data_only`, and a
formula cell should be flagged/rejected rather than silently trusted,
since its cached value can desync from its expression) — neither risk
was present in the real file tested, but both are realistic for other
real XLSX libraries.

**Evidence.** `EV-PREP-008` (real workbook audit), `EV-PREP-009` (real
column-selection/ambiguity/CSV-TSV-.smi round-trip tests), `EV-PREP-
010` (real end-to-end 14-row pipeline plus one real Vina execution).

**Consequence.** The future tabular-library preparation manifest
records `source_table_path`, `source_row_number`, `id_source`,
`original_identifier`, `original_smiles`, and `canonical_smiles` per
row, building on the ligand-preparation provenance schema from
DD-039–041.

---

## DD-045 — Cross-cutting no-silent-chemistry-correction policy

**Decision.** Dock2MD's future preparation layer never silently
merges duplicate identifiers, renames/reassigns identity, protonates,
neutralizes, desalts, or chooses between stereoisomers without an
explicit, documented, auditable policy decision recorded in
provenance. Every such case either (a) proceeds with the input exactly
as supplied plus a provenance flag, or (b) is rejected with an
actionable error — never a silent transformation.

**Rejected alternative.** Convenience auto-correction (e.g. always
neutralizing charged input, always keeping only the largest fragment
of a salt, always merging rows that share an identifier) on the theory
that it produces a "cleaner" library with less user friction.

**Rationale.** Real, constructed edge-case tests: a charged carboxylate
SMILES (`CC(=O)[O-]`) parses and prepares perfectly well as-is — its
charge is frequently the scientifically intended protonation state,
and silent neutralization would change the chemistry being screened
without the user's knowledge. A salt (`CC(=O)[O-].[Na+]`) is a real,
common case that must not be silently reduced to its largest fragment
by default, for the same reason. This generalizes the identity-
integrity posture already established for docking-output identity
matching (`EV-IDENT-*`, `DD-012`/`DD-013`: identity is dataset-native
and matched by ordered exact strategies, never fuzzy/coerced) to the
new ligand-preparation context.

**Evidence.** `EV-PREP-011` (real+synthetic edge-case policy
determination: charged species, salts, duplicate identifiers).

**Consequence.** Duplicate IDs pointing at genuinely different
chemistry is a hard error (data-integrity fault); duplicate IDs
pointing at identical chemistry is allowed but flagged; duplicate
structures under different IDs is allowed but flagged, never merged;
salts/disconnected fragments are rejected by default, with an explicit
opt-in largest-fragment policy as the only sanctioned alternative;
charged input is preserved as-is by default.

---

## DD-046 — Per-engine execution-preparation differences: AutoDock4's mandatory grid-map stage, rDock's mandatory `rbcavity` validation gate, GNINA treated as provisional

**Decision.** The future per-engine execution-preparation pipeline
accounts for three real, engine-specific differences beyond file
format: (1) AutoDock4 requires a mandatory `autogrid4` grid-map
precomputation stage before `autodock4` can run at all — the pipeline
must pre-flight-check that grid maps exist rather than letting the
engine fail opaquely; (2) rDock/rxDock receptor MOL2 preparation
requires a mandatory post-conversion `rbcavity` validation gate before
`rbdock` is invoked, since a generic Open Babel MOL2 conversion is
confirmed to fail for at least one real receptor even though it
succeeds for another; (3) every GNINA-specific preparation/execution
claim is treated as provisional (Smina-equivalent, by lineage) until
independently verified against a real GNINA binary — never silently
promoted to a confirmed contract.

**Rejected alternative.** Treating all five engines' receptor
preparation as uniformly "convert to PDBQT/MOL2 and go," with no
engine-specific pre-execution validation step.

**Rationale.** Real CLI inspection confirms AutoDock4 never reads a
receptor file directly — `autodock4 -p <dpf>` depends entirely on
pre-computed grid maps from a separate `autogrid4` pass. Real,
reproducible testing confirms a generic-Open-Babel-converted receptor
MOL2 works for the repo's existing real 1YET rDock fixture but
segfaults `rbcavity` for the real `Final.pdb`-derived receptor — a
real, receptor-dependent failure whose root cause was not isolated
within audit budget (see `EV-LIMIT-045`), meaning Dock2MD cannot trust
any given conversion is safe without checking. No GNINA binary exists
anywhere in the audit environment (confirmed via `conda list` and a
filesystem-wide search), so no GNINA-specific claim in this checkpoint
carries empirical weight — extending it beyond "provisional" would
misrepresent untested assumptions as verified fact.

**Evidence.** `EV-PREP-003` (real AutoDock4/Vina/Smina CLI contract
comparison), `EV-PREP-004` (real reproduced `rbcavity` segfault),
`EV-PREP-012`/`EV-LIMIT-044` (GNINA unavailability).

**Consequence.** The future `DockingRunner` (per DD-021) cannot treat
"receptor successfully converted to the target format" as sufficient
evidence the receptor is ready to dock — AutoDock4 additionally needs
a grid-map-exists check, and rDock additionally needs an `rbcavity`-
succeeds check, both as explicit pre-execution gates with actionable
errors on failure, not silent pass-through into a possible crash.

---

## DD-047 — [IMPLEMENTED] Common preparation + `DockingRunner` architecture for Vina/AutoDock4/Smina/GNINA/rDock

**Status: IMPLEMENTED. Originally recorded as a planned architectural
decision for the future docking-execution layer, per DD-021's original
prediction, before any engine-by-engine implementation began. All five
conformers (`VinaRunner`, `AutoDock4Runner`, `SminaRunner`,
`GninaRunner`, `RDockRunner`) now exist in `src/dock2md/` and are
real-binary-verified — see the Implementation addendum below and
`EV-RUN-001` through `EV-RUN-008`. This status line was stale until the
2026-07-19 EVIDENCE_LEDGER consistency audit caught it: the entry's own
"Implementation addendum" already documented a completed,
evidence-backed implementation while the header still said
`[PLANNED / NOT IMPLEMENTED]`.**

**Decision.** One shared orchestration pipeline handles all five
execution engines, with per-engine variation confined to three narrow,
already-identified seams — never five independent, duplicated
pipelines:

1. **Common `LigandPreparer`** (100% shared across all five engines):
   table/file row → stable identity (DD-044) → RDKit parse/sanitize/
   canonicalize → preserve-existing-3D-or-ETKDGv3-embed (DD-039/041) →
   MMFF94-or-UFF-or-explicit-error (DD-040) → a provenance record
   (`original_format`, `conversion_route`, `source_3d`,
   `embedding_method`, `stereochemistry_source`, `force_field`+
   `variant`, `optimization_status`, `fallback_used`). This stage never
   auto-desalts, auto-neutralizes, or silently resolves stereochemistry
   without flagging it (DD-045), and produces one canonical, engine-
   agnostic 3D `Ligand` — not yet an engine-native file.

2. **One `DockingRunner` Protocol, one conformer per engine**
   (`VinaRunner`, `AutoDock4Runner`, `SminaRunner`, `GninaRunner`,
   `RDockRunner`), mirroring `DockingEngineAdapter`'s existing
   one-small-protocol shape (DD-018) rather than several ABCs:
   - `prepare_receptor(receptor_path, workspace) -> PreparedReceptor`
     — runs once per batch, not once per ligand. This is where every
     engine-specific extra validation lives: AutoDock4's mandatory
     `autogrid4` grid-map pass, rDock's mandatory `rbcavity` validation
     gate (DD-046), and the Meeko-preferred receptor PDBQT/MOL2 route
     (DD-042). Returns an engine-native, validated receptor handle —
     never a bare converted file assumed safe.
   - `prepare_ligand(ligand: Ligand, workspace) -> Path` — takes the
     `LigandPreparer`'s shared, already-embedded/optimized 3D `Ligand`
     and writes only the final engine-native file (Meeko PDBQT for the
     AutoDock family, rDock's SD/MOL2 route for rDock) — the one place
     per-engine chemistry-format code exists at all.
   - `execute(receptor, ligand_path, box, workspace) -> Path` — builds
     the real CLI invocation (`vina --receptor ... --ligand ...`,
     `autodock4 -p <dpf>` after its own `autogrid4` pass, `smina`,
     `rbdock -r <prm> -p <ligand>`, GNINA treated Smina-equivalently
     but provisional per DD-046/`EV-LIMIT-044`) and returns the path to
     whatever raw output file that real engine produced.

3. **Zero new normalization code.** The raw output path from step 2 is
   handed directly to the *already-implemented, already-tested*
   `DockingEngineAdapter` for that same engine (`get_engine_adapter`,
   unchanged) — the exact same adapter that reads pre-existing Vina/
   AutoDock4/Smina/GNINA/rDock output today. `DockingRunner` produces
   files; it never parses or normalizes its own output. This is
   DD-021's original prediction realized directly: "a `DockingRunner`
   would produce output that some `DockingEngineAdapter` already knows
   how to read, not a new, conflated interface."

**Streaming score gate.** Per ligand, immediately after normalization:
an absolute, engine-aware `DockingScore` threshold (DD-024) decides
whether to proceed to reconstruction/PLIP/fingerprinting for that
compound — never `--top-percent`/`--top-n`, which require the full
candidate population upfront and are structurally incompatible with a
true streaming pipeline (DD-024's own rationale, unchanged). Compounds
that fail the threshold are recorded (score, reason) and never
reconstructed — this is the entire point of gating before
reconstruction/PLIP rather than after.

**Reconstruction/PLIP/fingerprint/ML-output stage.** Fully unmodified
existing code (`BuildEngine`, PLIP integration, fingerprinting, fixed-
schema matrix output) — a compound that passes the score gate is
handed to this pipeline exactly as any pre-existing docking-output
compound is today. No new reconstruction/PLIP logic is implied by this
design.

**Per-compound failure isolation.** Preparation failure, execution
failure, and post-execution pipeline failure for one ligand never
aborts the batch — extending the existing `EV-FAIL-001`/`EV-FAIL-002`
per-compound isolation precedent to the two new failure surfaces
(ligand preparation, engine execution) that don't exist in the current
read-only-adapter pipeline.

**Temporary-file lifecycle.** Transient by default, matching the
existing `--keep-complexes`/`--keep-plip-output` convention (DD-006):
each ligand's prepared file, raw engine output, and any engine-scratch
files live in a per-ligand `tempfile.TemporaryDirectory`, cleaned up
immediately after that ligand's full pipeline (prepare → execute →
normalize → gate → reconstruct → PLIP) completes, success or failure.
Two new opt-in flags, `--keep-prepared-inputs`/`--keep-raw-docking-
output` (Path, default `None`), retain them for debugging — nothing
persists by default, exactly as reconstructed complexes and PLIP
output don't today.

**Rejected alternative.** Five independent, engine-specific pipelines
duplicating the reconstruction/PLIP/fingerprint/gate logic per engine;
or one monolithic class combining execution and normalization,
considered and already rejected once at the adapter-boundary level by
DD-021 — this decision extends that same boundary rather than
crossing it.

**Evidence.** `EV-PREP-001` through `EV-PREP-012` (the full docking-
execution input/preparation audit), `DD-021`, `DD-024`, `DD-039`
through `DD-046` (every preparation-policy decision this architecture
composes, unchanged by this entry — DD-047 only arranges them into one
pipeline, it does not revise any of them).

**Consequence.** Implementation, when it proceeds, adds exactly one
new small `DockingRunner` protocol/conformer per engine plus one
shared `LigandPreparer`/`ReceptorPreparer` pair and one orchestrating
`RunEngine` — it does not touch `DockingEngineAdapter`,
`BuildEngine`'s reconstruction path, PLIP integration, fingerprinting,
or fixed-schema output at all. Per DD-021/DD-046, GNINA's runner
conformer should be implemented last and treated as provisional until
verified against a real GNINA binary, not first.

**Implementation addendum (real, evidence-backed).** All five
conformers were implemented and (four of five, real-binary-verified;
GNINA structural-only) validated end-to-end — see `EV-RUN-001` through
`EV-RUN-008`. The `DockingRunner` protocol's three-method shape
(`prepare_receptor`/`prepare_ligand`/`execute`) proved sufficient
exactly as designed — no method signature changed. Two real, engine-
internal defects were found and fixed narrowly, entirely within
`prepare_receptor`/`prepare_ligand`, without touching the protocol:
(1) AutoDock4 — Meeko's generated GPF unconditionally lists boron/
silicon atom types that real AutoGrid4 4.2.6 rejects; stripped before
`autogrid4` runs. (2) rDock — real `rbdock` 2013.1 segfaults on a
ligand SD carrying full explicit hydrogens, regardless of receptor;
`RDockRunner.prepare_ligand` now writes heavy-atom-only SD for this
engine specifically. Neither finding required revising DD-047's
architecture — both are exactly the kind of "per-engine chemistry-
format code" the design already anticipated living inside
`prepare_ligand`/`prepare_receptor`.

---

## DD-048 — Reference-ligand autobox mode: extrema-midpoint center, extent+padding size, all atoms, native rDock site-mapper

**Decision.** `DockingBox` gains an optional reference-ligand autobox
mode, computed by a new `reference_box.py` module
(`compute_reference_autobox`), alongside the existing explicit
`center`/`size` construction (DD-047, unchanged, zero regression).
Box geometry is fixed and evidence-backed:

* **Center** = the per-axis coordinate-EXTREMA MIDPOINT
  (`(min+max)/2`), never the coordinate centroid.
* **Size** = the per-axis coordinate EXTENT (`max-min`) plus
  `2 * padding` (default padding 4.0 A, matching Smina's own real
  `--autobox_add` default).
* **All atoms, including hydrogens**, are used.
* A dedicated, coordinate-only reference reader accepts real 3D SDF/
  MOL2 (via RDKit) and real PDB/PDBQT — including an UNANNOTATED
  PDBQT — via a small, purpose-built fixed-column text reader,
  deliberately not routed through Meeko (which hard-fails on an
  unannotated PDBQT). Rejected outright: multi-record references,
  disconnected/salt references, missing/non-finite coordinates, and
  SMILES/2D-only references — a conformer is never freshly embedded
  to invent binding-site coordinates.
* A universal, NEVER-silently-clamped box-dimension safety bound
  (`MIN_BOX_DIMENSION=8.0`, `MAX_BOX_DIMENSION=50.0` Angstrom) applies
  to every `DockingBox`, explicit or autobox-derived — an out-of-range
  box is a hard, explicit error.
* For rDock specifically, reference-ligand mode uses the real, native
  `REF_MOL`/`RbtLigandSiteMapper` site-mapper mechanism (shaping the
  cavity around the real reference ligand's own geometry) rather than
  degrading it back into `RbtSphereSiteMapper`'s simple center+radius
  sphere. rDock's pre-existing explicit-box `RbtSphereSiteMapper` path
  is completely unchanged.
* Structured `BoxProvenance` (mode, reference path/format, padding,
  computed center/size) is attached to `DockingBox.provenance`
  (`None` for explicit-box construction, zero behavior change); rDock's
  chosen site-mapper is recorded on `PreparedReceptor.site_mapper`.
  Neither is consumed by anything yet — this checkpoint only ensures
  the information exists in one structured, accessible place for a
  later YAML/run-manifest checkpoint.

**Rejected alternative.** Using the coordinate CENTROID as the box
center (considered and rejected — it does not match real Smina/Meeko
autobox behavior, confirmed by direct comparison, EV-BOX-002).
Silently clamping an out-of-range box to the min/max bounds instead of
rejecting it (rejected — a clamped box is not the box the real input
geometry actually implies, the same class of scientific-correctness
bug DD-045 already rules out for chemistry). Routing PDB/PDBQT
reference reading through Meeko for consistency with the engine-native
preparation path (rejected — Meeko hard-fails on an unannotated
PDBQT, which this mode must support). Converting rDock's reference-
ligand mode back into `RbtSphereSiteMapper`'s center+radius sphere for
implementation simplicity (rejected — this would discard the real,
more scientifically correct native mechanism the audit specifically
found, confirmed via direct `libRbt.so` symbol inspection).

**Evidence.** `EV-BOX-001` (real per-format coordinate reading and
rejection policy), `EV-BOX-002` (real Meeko `--box_enveloping` exact
match; real Smina `--autobox_ligand`/`--randomize_only` statistical
match), `EV-BOX-003` (real `libRbt.so` symbol confirmation of
`RbtLigandSiteMapper`'s real parameters; real end-to-end rDock native-
site-mapper docking), `EV-BOX-004` (real per-engine autobox execution
re-verification across all five engines, including a real AutoDock4
workspace-path defect found and fixed during this same
re-verification — see below).

**Consequence.** `RunConfig`/the `run` CLI gain `--autobox-ligand`
(mutually exclusive with `--box-center`) and `--box-padding`. Vina/
Smina/GNINA/AutoDock4 need zero runner code changes — they already
consume `DockingBox.center`/`.size` generically. `AutoDock4Runner`
received one real, unrelated bug fix surfaced by this checkpoint's
mandatory re-verification pass (absolute, not relative, paths for the
receptor's grid-map files in the generated DPF — `RunEngine` prepares
the receptor and each ligand in separate workspaces, which a bare
relative filename cannot resolve across; see `EV-BOX-004`).
`RDockRunner.prepare_receptor` gained a `use_native_site` branch,
selecting `RbtLigandSiteMapper`+`REF_MOL` for reference-ligand mode
and leaving the existing `RbtSphereSiteMapper` explicit-box path
byte-for-byte unchanged.

---

## DD-049 — [IMPLEMENTED] Master Dock2MD workflow YAML and ranking layer: accepted metrics/strategies, eligibility/ranking separation, compound-level representative pose, GNINA source-verified directions

**Status: IMPLEMENTED (was PLANNED). The checkpoint below is now
realized in `ranking.py`, `workflow_config.py`, the `run --config`
CLI path, and `RunEngine`'s ranking/eligibility/manifest integration,
validated end-to-end against the real `~/E7/vina` binary — see
`EV-RANK-006`. The original planned text is retained verbatim as the
accepted contract; the two small, genuine implementation-time design
decisions (score-based-only `primary_metric`; compounds that fail
before producing a fingerprint appear in `interactions.summary.csv`,
not `final_ranking.csv`) are recorded in `EV-RANK-006`, not by
rewriting the contract below.**

**Decision — layering.** Three conceptually separate stages, in this
order, none collapsed into another: **(1) streaming gate** — the
existing absolute, pre-reconstruction `DockingScore` threshold
(DD-024), unchanged, not final ranking. **(2) eligibility** — hard
biological/user-defined requirements, evaluated after reconstruction/
PLIP, compiled onto the *existing* `FeatureRequirement`/`Expression`/
`AllOf`/`AnyOf` engine with zero new predicate types (confirmed by
direct source audit, `EV-RANK-004`) — a compound failing eligibility
is recorded with `interaction_eligibility_pass=false` (column renamed
from an earlier `eligibility_pass` draft by DD-050 §3, to disambiguate
this biological/interaction eligibility from the pre-existing,
unrelated reference-CHEMISTRY eligibility in `candidate_eligibility.py`)
and a reason, kept fully traceable in output, but never enters the
eligible ranking population or receives a `final_rank`. **(3) ranking** — applied only to the
eligible population, composed of named metrics (below) combined by a
named strategy (below); never one opaque invented "Dock2MD score."

**Decision — accepted v1 ranking metrics.**

| Metric | Formula | Direction | Role |
|---|---|---|---|
| `docking_score` | the engine's own `DockingScore.value` | engine-owned (`ScoreDirection`), **never user-overridable** — a user-supplied direction override for a known native metric is a hard validation error | Primary (default) |
| `docking_score_per_heavy_atom` | `docking_score.value / heavy_atom_count` | inherits `docking_score.direction` unchanged (dividing a signed value by a positive integer preserves sign/orientation) | Secondary/tie-breaker only |
| `key_contact_satisfaction` | `satisfied_defined_contacts / total_defined_contacts` (unweighted) or `Σ(weight_i·satisfied_i) / Σ(weight_i)` (weighted, weights are explicit user provenance) | higher_is_better, unitless, [0,1] | Component or lexicographic primary |
| `fingerprint_similarity` | existing, already-validated Jaccard mechanism (`retention.py`), reused directly | higher_is_better, [0,1] | Component |
| `cnn_score` (GNINA only) | GNINA's own `CNNscore` | higher_is_better | Component |
| `cnn_affinity` (GNINA only) | GNINA's own `CNNaffinity` | **higher_is_better** — real, source-verified (`EV-RANK-001`), corrects an external report's `lower_is_better` claim | Component |
| `minimized_affinity` (GNINA only) | GNINA's own Vina/Smina-lineage empirical term | lower_is_better, kcal/mol (real unit label, `EV-RANK-003`) | Component |

**`docking_score_per_heavy_atom` — corrected terminology and a
corrected mathematical claim (this entry supersedes an earlier,
imprecise draft statement made during the audit phase).** This is a
**docking-derived, size-normalized metric** — explicitly NOT classical
experimental ligand efficiency (which is defined from experimental
affinity/free energy, a different real quantity Dock2MD does not
measure). Dividing `docking_score.value` by a positive
`heavy_atom_count` **preserves the native score's DIRECTION**
(sign/orientation: a lower-is-better docking score yields a
lower-is-better derived metric) — it does **not** preserve ligand
*ordering*. Changing the relative ordering of ligands with different
heavy-atom counts is the entire scientific purpose of a size-
normalized metric; claiming it "preserves ordering" would misstate
what the metric is for. Missing `heavy_atom_count` for one candidate
→ `docking_score_per_heavy_atom: null` for that row only, never fatal
to the run.

**Decision — deferred/rejected metrics.** `cnn_vs` (`CNNscore x
CNNaffinity`) is **deferred**, not exposed in v1 — real secondary
sources describe it consistently, but a direct search of GNINA's own
current source (`main.cpp`) and plain `README.md` did not surface an
explicit definition within this checkpoint's effort (`EV-RANK-002`);
per explicit instruction, insufficiently primary-sourced claims are
not frozen into a schema. Generic `interaction_count` is **excluded**
from the v1 vocabulary — "more PLIP interactions = better ligand" is
not literature-supported as a default assumption (a ligand with many
generic hydrophobic contacts is not necessarily more biologically
meaningful than one satisfying a single catalytic contact). Raw
energetic "interaction bonuses" (`bonus: 1.0`/`+2` added to a docking
score) are **rejected outright** — no physical basis, never kcal/mol,
never added to `DockingScore.value`; `key_contact_satisfaction` is the
sole accepted replacement concept.

**Decision — accepted v1 ranking strategies, exact algorithms.**

- **`single`** (renamed from an earlier `primary_only` draft for
  clarity) — rank solely by one declared metric.
- **`lexicographic(metrics=[m1, m2, ...])`** — sort by `m1` (its own
  direction); **only among exact ties on `m1`** does `m2` break the
  tie; and so on. The ordered list **is** the semantics — Dock2MD
  never infers whether the user means ordinary tie-breaking
  (`[docking_score, key_contact_satisfaction]`, rarely triggers on
  continuous scores) or genuine hierarchical biological-first
  prioritization (`[key_contact_satisfaction, docking_score]`); the
  user must state the order deliberately.
- **`rank_sum`** — unweighted Borda-style rank aggregation, **using
  AVERAGE (fractional) rank for ties, not ordinal rank broken by
  `compound_id`** (this entry corrects an earlier draft that proposed
  breaking equal metric values by `compound_id` before aggregation —
  rejected, because that would let an arbitrary identifier change a
  ligand's component rank or consensus score for two ligands with a
  genuinely equal metric value, which is not defensible). Tied values
  at raw positions 1, 2, 2, 4 receive ranks 1, 2.5, 2.5, 4 (the
  standard average-rank/fractional-ranking convention, consistent
  with common rank-aggregation practice, e.g.
  `scipy.stats.rankdata`'s own default `method="average"`). Each
  metric is rank-converted within the *eligible* population only,
  direction-corrected so rank 1 is always "best" per that metric's own
  direction, then summed ascending-wins. Missing value for one metric
  on one compound excludes that compound from *that metric's* ranking
  pass only (documented), not the whole strategy. `compound_id` may
  serve only as a **deterministic FINAL tie-breaker**, applied only
  after every ranking metric's average rank AND the final aggregated
  value remain tied — never used to perturb a per-metric rank before
  aggregation.
- **`weighted_rank_sum`** (same average-rank tie policy as `rank_sum`)
  — `Σ(weight_i · rank_i)`, weights non-negative finite and summing
  to 1.0 (validation error otherwise), ascending-wins. Explicitly
  named to distinguish it from, and never conflated with, weighted
  RAW-score summation or weighted NORMALIZED-score summation — neither
  of those is accepted, since summing kcal/mol, a [0,1] CNN score, and
  a unitless satisfaction fraction has no defensible common scale;
  only rank-based weighting is scientifically safe here.

**Deferred strategy.** `exponential_consensus_rank` (ECR) — real,
published, but more complex; deferred to a later checkpoint, not
rejected.

**Decision — compound-level ranking, one row per compound.** Ranking
operates at the compound level; `final_ranking.csv` contains **exactly
one row per compound, never more**. The representative pose for that
row is the pose that is best under the ranking layer's own declared
primary metric, generalizing the *existing* compound-mode
representative-pose selection already implemented in
`score_selection.py` (DD-008/EV-ADAPT-002) to accept the ranking
layer's primary metric and direction rather than assuming it is always
the adapter's native `DockingScore`. When `ranking.primary.type:
docking_score` (the default), this is byte-identical to today's
existing behavior. When ranking by a GNINA-specific metric that
differs from the execution-time `--gnina-score` primary (e.g. ranking
by `cnn_affinity` when execution used `CNNscore`), the ranking layer's
own primary metric governs representative-pose selection for that
compound — all three real GNINA terms are already preserved per-pose
in `raw_scores`, so this requires no new score-capture mechanism, only
a different selection key. This must be recorded explicitly in the
run manifest so it is never ambiguous which pose "the compound's
score" refers to.

**Rejected alternative.** One universal invented "Dock2MD score"
(rejected per explicit instruction — hides the ranking components
behind an opaque number). Arbitrary weighted raw-score/normalized-
score summation (rejected — no defensible common scale across kcal/mol,
[0,1] CNN scores, and unitless satisfaction fractions). Ordinal-rank-
plus-`compound_id`-tie-break for `rank_sum` (rejected, see above —
lets an arbitrary identifier change a scientifically tied ranking).
Exposing `cnn_vs` on secondary-source evidence alone (rejected — not
primary-sourced within this checkpoint, deferred instead).

**Evidence.** `EV-BOX-005` (autobox provenance-completeness
clarification, this same checkpoint). `EV-RANK-001` (real, source-
verified GNINA `CNNaffinity` direction, correcting an external
report). `EV-RANK-002` (`cnn_vs` found insufficiently primary-sourced,
deferred). `EV-RANK-003` (`minimizedAffinity` real unit label,
lineage-consistent direction). `EV-RANK-004` (existing-architecture
reuse audit: `FeatureRequirement`/`Expression`, `score_selection.py`
compound-mode, Jaccard retention, `RunManifest` stage-detail pattern
all directly reusable, one small additive gap identified —
`evaluate_expression_detailed()` for a structured
`interaction_eligibility_failure_reason` (column renamed by DD-050 §3),
not yet implemented).

**Consequence.** The next implementation checkpoint should build, in
this order: the YAML parser/validator (strict unknown-key rejection;
hard errors for GNINA-only metrics under a non-GNINA engine,
interaction-derived metrics with `interactions.enabled: false`,
eligibility without interaction/fingerprint data, missing fingerprint
reference, conflicting box definitions, a user-supplied direction
override on a known native metric, `weighted_rank_sum` with
non-finite/negative/non-summing-to-1.0 weights, and fewer than two
metrics for `lexicographic`/`rank_sum`); the small
`evaluate_expression_detailed()` extension; the `single`/
`lexicographic`/`rank_sum` strategies and the `docking_score`/
`docking_score_per_heavy_atom`/`key_contact_satisfaction`/
`fingerprint_similarity`/GNINA-component metrics (minus `cnn_vs`); and
`final_ranking.csv` (`final_rank, compound_id, pose,
interaction_eligibility_pass, interaction_eligibility_failure_reason`
(both renamed from `eligibility_pass`/`eligibility_failure_reason` by
DD-050 §3)`, docking_engine, primary_score_name,
primary_score_value, primary_score_direction, heavy_atom_count,
docking_score_per_heavy_atom, key_contact_satisfaction,
key_contact_details, fingerprint_similarity, minimized_affinity,
cnn_score, cnn_affinity, ranking_strategy, final_ranking_value,
tie_break_reason` — deliberately no single opaque final score column).
Explicitly deferred: `weighted_rank_sum`'s own additional validation
surface if it proves more complex in practice, `exponential_consensus_
rank`, `cnn_vs`, generic `interaction_count`, pocket-mode boxing, and
per-engine advanced/passthrough native-config editing beyond
read-or-generate.

---

## DD-050 — [IMPLEMENTED] Frozen DD-049 spec corrections: heavy-atom persistence prerequisite, `run`-path manifest provenance, interaction-eligibility naming, key-contact/chain/similarity semantics, and additive strict validation

**Status: IMPLEMENTED (was PLANNED). All eight corrections below are
realized and validated — see `EV-RANK-006`. This record does not add a
new feature; it freezes eight precise corrections/clarifications to
DD-049 surfaced by a direct source-cross-checked capability audit
(`EV-RANK-005`), so the implementation builds against an unambiguous
contract. DD-049 remains the parent decision; where a correction changes
a DD-049 detail (§3's column rename), DD-049's own text is corrected
inline to point here rather than being left to silently disagree, per
this project's "correct, don't silently supersede" ledger discipline.**

**§1 — `heavy_atom_count` persistence is a hard prerequisite for
`docking_score_per_heavy_atom`.** The metric is unchanged:
`docking_score.value / heavy_atom_count`, direction inherited unchanged
from the native docking score (a signed value over a positive integer
preserves orientation — NOT ligand ordering, and explicitly NOT
classical experimental ligand efficiency, exactly as DD-049 already
states). The correction is an availability contract, because
`Ligand.heavy_atom_count` is currently computed in memory but persisted
to NO output CSV (`VERIFIED IN CODE`: populated in `parser.py`/
`engine.py`/`glide_parser.py`/`rdock_parser.py`, absent from every
writer). Therefore: (a) persisting `heavy_atom_count` to the per-pose
output is a prerequisite of this metric, not an optional extra;
(b) missing `heavy_atom_count` for ONE compound → that compound's
`docking_score_per_heavy_atom` is `null` for that row only (DD-049's
existing rule, retained); (c) missing `heavy_atom_count` for the ENTIRE
run/data source → a hard validation/ranking-startup error, never a
silently all-`null` metric masquerading as a computed tie-breaker.

**§2 — the `dock2md run` path gains `RunManifest` provenance before or
together with the ranking layer.** `RunEngine` currently emits NO
manifest at all (`VERIFIED IN CODE`: `RunManifest(` is constructed only
in `interactions_engine.py`/`fingerprint_engine.py`, never in
`run_engine.py`), so DD-049's own requirement to "record explicitly in
the run manifest ... which pose the compound's score refers to" has no
vehicle today. This is closed by REUSING the existing `RunManifest` /
stage-detail architecture (`run_manifest.py`, the same pattern
`EV-RANK-004`/`EV-HARDEN` already identified as the correct extension
point) — never a new, parallel provenance system. The manifest records
at minimum: effective workflow configuration; engine; ranking strategy;
declared ranking metrics with their directions; execution-time GNINA
primary score (when engine is GNINA); final-ranking representative-pose
primary metric; eligibility configuration; box provenance (from the
already-populated `BoxProvenance` / `PreparedReceptor.site_mapper`,
DD-048/EV-BOX-005); and output paths.

**§3 — interaction-eligibility naming, disambiguated from the
pre-existing reference-chemistry eligibility.** The user-facing YAML
section stays `eligibility:` (researcher-legible). But internally and in
`final_ranking.csv` the columns are renamed to
`interaction_eligibility_pass` and
`interaction_eligibility_failure_reason` (superseding DD-049's
`eligibility_pass`/`eligibility_failure_reason`, corrected inline in
DD-049 above). Rationale: `candidate_eligibility.py` already exists and
means reference-CHEMISTRY eligibility ("does this candidate have a
resolvable reference ligand") — an unrelated axis (`VERIFIED IN CODE`).
An unqualified `eligibility_pass` column would be genuinely ambiguous
between the two. `candidate_eligibility.py` is NOT renamed or
repurposed; the biological/interaction concept simply carries the
explicit `interaction_` prefix wherever it is written.

**§4 — `key_contact_satisfaction` missing/empty/weight semantics.**
Formula unchanged: `satisfied_contacts / total_defined_contacts`
(unweighted) or `Σ(weightᵢ·satisfiedᵢ) / Σ(weightᵢ)` (weighted). Frozen
rules: (a) an empty configured key-contact set is a configuration
validation error (mirrors `FeatureRequirement.__post_init__`'s existing
empty-set rejection, `VERIFIED IN CODE`) — never a silent `0/0`;
(b) weights must be finite and non-negative, with total weight strictly
`> 0`; (c) when interaction/fingerprint generation FAILS or the required
interaction data is unavailable for one compound,
`key_contact_satisfaction` is `null` for that compound, NEVER `0.0` —
technical failure must not be recorded as biological non-satisfaction;
(d) that `null` then follows DD-049's existing missing-metric rank
policy (excluded from THAT metric's rank pass only, not from the whole
strategy).

**§5 — residue/chain resolution happens at the config boundary, leaving
the predicate model canonical.** Canonical predicate syntax stays
chain-qualified (`A:ASP123`), and `requirement_expression.py`'s
predicates continue to validate that canonical form unchanged
(`VERIFIED IN CODE`: `ExactFeaturePredicate`/`ResidueEngagementPredicate`
already reject a chainless key via `parse_feature_key`/
`parse_residue_key`). A chainless YAML token (`ASP123`) is accepted ONLY
if the receptor context resolves it to exactly one residue identity:
zero matches → hard resolution error; the same residue identity present
in more than one chain → hard ambiguity error demanding explicit chain
qualification. This normalization runs at the YAML/config boundary
(producing a canonical chain-qualified key before any predicate is
constructed), never by weakening the predicate model. A small ADDITIVE
resolution helper is permitted only if implementation proves one is
needed; the existing predicate contract is not changed to accommodate
chainless input.

**§6 — `fingerprint_similarity` reuses the GUARDED retention path.** The
metric is unchanged: binary Jaccard, `higher_is_better`, `[0,1]`. The
correction pins WHICH entry point: the ranking layer reuses
`retention.compute_retention` (or exactly its compatibility guards),
which enforces `require_matching_chemistry_basis` and
`require_matching_feature_policy` before comparing (`VERIFIED IN CODE`,
`retention.py` calls both). It must NOT call the bare
`fingerprint.jaccard_similarity` primitive directly, which performs no
such check and would let fingerprints built under incompatible
chemistry-basis/`FeaturePolicy` be silently compared.

**§7 — two additive strict-validation decisions.** Beyond DD-049's own
enumerated startup errors, the YAML validator also: (a) rejects an
engine-specific option declared under the wrong engine (e.g. a
GNINA-only option with a non-GNINA engine — generalizing the existing
"`--gnina-score` only used with `--engine gnina`" CLI contract,
`VERIFIED IN CODE`); and (b) rejects duplicate ranking-metric
declarations. Explicitly NOT reclassified: rejection of
`--top-n`/`--top-percent` as a streaming score gate remains owned by the
existing DD-024 gate layer (`RunConfig`'s absolute-threshold-only
streaming design, `VERIFIED IN CODE`) — it is NOT a DD-049/DD-050
ranking rule and must not be documented as one.

**§8 — strict execution-vs-ranking GNINA pose distinction.** Two
orderings stay separate and BOTH are recorded in provenance (§2):
(1) the execution-time GNINA primary chosen by `--gnina-score`, which
governs how `gnina_parser._rank_gnina_file`/`parse_gnina_pose` number
physical MODELs (`VERIFIED IN CODE`: `pose_number` there is already a
rank under the execution primary); and (2) the final-ranking
representative-pose primary metric. When they differ (e.g. execution on
`CNNscore`, ranking on `cnn_affinity`), the ranking layer selects the
representative PHYSICAL pose using its OWN primary metric — read from the
per-pose `raw_scores` already captured (`DockingScoreRecord.raw_scores`,
`VERIFIED IN CODE`) — and never assumes `pose_number == 1` from the
execution ordering is the representative.

**Rejected alternative.** Leaving DD-049's `eligibility_pass` column name
unqualified (rejected — genuinely ambiguous against
`candidate_eligibility.py`'s existing reference-chemistry concept).
Emitting an all-`null` `docking_score_per_heavy_atom` when
`heavy_atom_count` was never persisted (rejected — a silent null column
misread as "computed but tied" is the same silent-degradation class this
project rules out elsewhere). A new provenance system parallel to
`RunManifest` (rejected — the existing stage-detail architecture is the
identified reuse point, `EV-RANK-004`). Guessing a chain for a chainless
residue token in a multi-chain receptor (rejected — a silent wrong-chain
resolution is a scientific-correctness error; hard ambiguity error
instead). Calling the bare `jaccard_similarity` primitive from ranking
(rejected — bypasses the chemistry-basis/`FeaturePolicy` compatibility
guards `compute_retention` enforces).

**Evidence.** `EV-RANK-005` (direct source-cross-checked capability
audit establishing all eight corrections: `heavy_atom_count`
computed-but-unpersisted, `RunEngine` emits no manifest,
`candidate_eligibility.py` naming collision, `FeatureRequirement`
empty-set precedent, predicate chain-qualification enforcement,
`compute_retention` guard vs. bare-primitive gap, `--gnina-score`
execution-vs-ranking pose coupling).

**Consequence.** No change to DD-049's accepted metric/strategy
vocabulary or to any of the eight corrections' underlying math. The
implementation checkpoint's build order (DD-049's Consequence) gains two
explicit prerequisites AHEAD of the ranking strategies: (1) persist
`heavy_atom_count` to the per-pose output (§1), and (2) add reused
`RunManifest` provenance to the `run` path (§2). The `final_ranking.csv`
schema is DD-049's, with the two §3 column renames applied. All other
corrections (§4–§8) are validation/selection-time contracts consumed by
the YAML validator, the ranking metric functions, and provenance —
adding no new production module beyond those DD-049 already names.

---

## DD-051 — [IMPLEMENTED] Follow-up: normalized missing-metric aggregate,
`--config` CLI-override completeness, exact-duplicate key-contact
rejection, and `key_contact_details`

**Status: IMPLEMENTED and validated (`EV-RANK-007`). This entry closes
three underspecifications and one implementation gap identified by a
post-DD-049/DD-050 adversarial design audit (commit `4e4c744`). It does
NOT claim any of the four semantics below were frozen at DD-049/DD-050
time — they were not; each was either genuinely unspecified (§1, §2) or
a real, unimplemented promise (§4) or an unaddressed omission (§3).
DD-049/DD-050's own text is left as written; this entry is the explicit
follow-up, not a silent rewrite of history.**

**§1 — `rank_sum`/`weighted_rank_sum` aggregate is a normalized mean of
available component ranks, not a raw sum.** DD-049's text ("a missing
metric excludes that compound from that metric's ranking pass only, not
the whole strategy") was compatible with several different aggregation
formulas and never specified one; the shipped implementation used an
unnormalized sum, which was found to reward missing data (a compound
missing one of two metrics could out-rank a compound with complete,
merely-mediocre data on both — proven by direct computation on the
shipped code, not by inspection alone). Frozen formula:

```
rank_sum:
    aggregate_rank_value = sum(available component ranks)
                            / count(available component ranks)

weighted_rank_sum:
    aggregate_rank_value = sum(weight_i * rank_i for available metrics)
                            / sum(weight_i for available metrics)
```

A missing component metric excludes the compound from that metric's rank
pass only (DD-049, unchanged); contributes to NEITHER numerator NOR
denominator; is never imputed as rank 0, as worst rank, or by any other
substitute value. If the denominator is `0` (no requested metric has an
available component rank for that compound, OR every available
component happens to carry a configured weight of exactly `0.0`),
`aggregate_rank_value = None`/missing, and the compound sorts last
(existing behavior, unchanged).

**Worked example** (2 compounds, `metrics=[metric_1, metric_2]`):
A has `metric_1` rank 1, `metric_2` missing; B has `metric_1` rank 2,
`metric_2` rank 1.
- `rank_sum` (unweighted): A = `1/1 = 1.0`; B = `(2+1)/2 = 1.5`.
- `weighted_rank_sum` (weights `[0.7, 0.3]`): A = `(0.7·1)/0.7 = 1.0`;
  B = `(0.7·2 + 0.3·1)/(0.7+0.3) = 1.7`.

**This is an intentional, real numeric behavior change for
`rank_sum`, even for compounds with COMPLETE metric coverage.** Every
raw sum is divided by the same constant (`count(declared metrics)`)
across every fully-covered compound in a run, so relative ORDERING among
fully-covered compounds is unchanged, but the numeric
`aggregate_rank_value` itself is NOT — e.g. two ranks `1` and `2` now
report an aggregate of `1.5`, not the previous `3`. Documentation and
tests must state this precisely; claiming "full-coverage values are
unchanged" for `rank_sum` would be false. For `weighted_rank_sum`,
because `workflow_config._parse_weights` already validates configured
weights sum to `1.0`, a fully-covered compound's denominator is always
`1.0`, so its numeric aggregate IS unchanged from the prior (sum) formula
in that specific case.

**Coverage provenance (`final_ranking.csv`).** Two new integer columns,
present for every ranked row: `ranking_metrics_requested_count` (constant
per run — `len` of the declared `ranking.metrics` list; populated for
every row, eligible or not, since it is a property of the run's
configuration, always known) and `ranking_metrics_available_count`
(how many of those metrics had a non-missing value for THIS compound;
populated only for eligible/ranked rows — blank for ineligible rows,
matching every other per-computation column's existing ineligible-row
convention, since ranking metrics are never computed for an ineligible
compound in the first place). Deliberately two explicit integers, never
a combined opaque `"N/M"` string (auditability/filterability). **Coverage
is provenance/explainability only — it is never consulted for scientific
ordering or as a tie-break.** Scientific ordering remains governed
exclusively by the configured ranking strategy and the existing frozen
`compound_id`-absolute-final-tie-break semantics (DD-049).

**§2 — `--config` CLI-override completeness for `--engine`,
`--gnina-score`, `--box-padding`, `--box-size`, `--n-conformers`.**
These five flags previously had non-`None` argparse defaults on the
`run` subcommand, so `_run_run_workflow` could not distinguish "the user
explicitly passed this flag" from "argparse's own default" — all five
were silently excluded from CLI-override participation, meaning e.g.
`dock2md run --config workflow.yaml --engine gnina` silently used the
YAML's (or default) engine, with no error and no warning. This
contradicted the `--config` help text's own already-written claim
("CLI > YAML > native > defaults"), which was true for every other
scalar (`receptor`, `ligands`, `output`, `score_threshold`, `box_center`,
`keep_*`) but false for these five.

**Decision.** All five flags now default to `None` at the parser level
(mirroring `--box-center`'s existing pattern); an explicit CLI value
overrides its YAML value; an omitted CLI flag never overrides YAML. For
the plain, no-`--config` legacy path, an omitted flag falls back to
`RunConfig`'s own dataclass field default (`vina`/`cnnscore`/`4.0`/
`20×20×20`/`15`) via simply not passing the kwarg — behaviorally
unchanged from before this entry. `box_size`/`box_padding` are companion
TUNING parameters, not competing box "definitions" (only `box_center`/
`autobox_ligand` participate in DD-048's hard-conflict rule); a CLI
`--box-size`/`--box-padding` now overrides whichever size/padding value
was otherwise resolved — previously this only worked when the CLI ALSO
supplied `--box-center`/`--autobox-ligand`; a YAML-sourced box's
size/padding could not be overridden at all. `--gnina-score` and
`--n-conformers` previously had NO code path reading them from
`cli_overrides` in `workflow_config.py` at all (not merely a `cli.py`
gap) — `--n-conformers` in particular has no YAML representation
whatsoever (`docking.*`'s schema never declared it), so its CLI override
overrides the native `RunConfig` default only, not a YAML value.

**No engine-change warning is added.** The precedence is explicit,
deterministic, and fully auditable via `RunManifest`'s
`effective_configuration` (below) — an additional warning was considered
and explicitly rejected as unnecessary noise for a deterministic,
already-documented precedence rule.

**RunManifest provenance.** `workflow_config.load_workflow_config`'s
`effective_configuration` dict is now sourced from the CONSTRUCTED
`RunConfig` object's own fields (`run_config.engine`,
`run_config.gnina_score`, `run_config.n_conformers`,
`run_config.box_padding`) rather than the pre-construction local
variables — provably the actual resolved value `RunEngine` will run
with, never a parser sentinel, whether it came from an explicit CLI
override, the YAML, or the native default. `box_size`/`box_center` were
already correctly captured via `RunStageDetail.box_size`/`box_center`
(sourced from the resolved `DockingBox`, DD-050 §2) and needed no change.
An explicit `--engine` override also correctly flows into every
engine-specific validation downstream (GNINA-only metric legality,
wrong-engine tuning options) because `workflow_config.py`'s `engine`
local variable is resolved once, early, before any validation that
depends on it.

**§3 — exact-duplicate key contacts are a hard configuration error.**
`KeyContactSet.__post_init__` validated weights and non-emptiness but
never checked for duplicate contacts; `KeyContact.predicate`/`Expression`
are frozen dataclasses with structural equality, so an exact-duplicate
canonical predicate (after chain resolution, DD-050 §5) silently summed
into `key_contact_satisfaction`'s ratio. In isolation this is
mathematically a no-op (a duplicated contact's presence cancels in its
own numerator/denominator contribution), but alongside other, distinct
contacts it silently and opaquely inflates the duplicated contact's
RELATIVE weight share versus the others — an undocumented, error-prone
substitute for the already-existing explicit `weight` field.

**Decision.** The workflow-config loader rejects a declared key contact
whose canonicalized predicate structurally equals one already seen,
raised as `WorkflowConfigError` during configuration loading —
regardless of whether the two declarations' `weight` values match or
differ (an ambiguous intent either way: which weight did the user
mean?). This generalizes the already-frozen DD-050 §7(b) duplicate-
ranking-metric-declaration rejection to key contacts, rather than
inventing a new philosophy. Duplicates are never merged, never
weight-summed, and never tolerated as an alternative weighting
mechanism.

**Explicitly out of scope (documented limitation, not a defect).** A
generic residue contact (`ResidueEngagementPredicate`, "any interaction
at residue X") and an interaction-type-specific contact for the SAME
residue (`ExactFeaturePredicate`, "hbond at residue X") compile to
DIFFERENT predicate objects and are NOT caught by this equality-based
check, even though the generic contact is trivially satisfied whenever
the specific one is (a subsumption, not an equality, relationship). Both
remain legal, independent declarations in v1. Detecting this would
require semantic subsumption analysis this codebase has never needed
elsewhere; deferred, not rejected.

**§4 — `key_contact_details` implemented.** DD-049's Consequence section
already promised a `key_contact_details` column in `final_ranking.csv`;
it was never implemented (`ranking.py`/`workflow_config.py` had zero
references to it prior to this entry) — a real gap between the ledger
and the shipped code, not a design decision to drop it.

**Decision — representation.** `KeyContactSet.details_json(query)`
produces a compact, deterministic JSON array (`json.dumps(...,
separators=(",", ":"))`), one object per CONFIGURED key contact in
declared order: `{"contact": <canonical description>, "weight": <float>,
"satisfied": <bool>}`. `"contact"` reuses the existing
`describe_expression()` YAML-vocabulary formatter (e.g. `"residue
A:ASP123 engaged"`, `"feature ..."`, `"all_of(...)"`) — never an
internal Python class name (`ResidueEngagementPredicate` etc. never
appear in output), consistent with the project's existing
`eligibility`/`key_contacts_text` convention. For a valid query
fingerprint, every configured contact receives a real `true`/`false`
`"satisfied"` value (a valid fingerprint with zero satisfied contacts
correctly serializes every entry `"satisfied": false` — this is a real,
biologically-meaningful non-satisfaction result, not a technical
failure). For a TECHNICAL fingerprint failure (`query_fingerprint is
None` — reconstruction/PLIP never produced one), `key_contact_details`
is `""` (empty string, the same blank convention every other missing/
technical-failure column in `final_ranking.csv` already uses) — NEVER a
JSON array recording every contact as unsatisfied, which would
misrepresent an unknown/unattempted result as a known biological
negative (the same "technical failure ≠ biological non-satisfaction"
principle DD-050 §4(c) already established for `key_contact_satisfaction`
itself, applied consistently to its companion explainability column).
CSV quoting is standard `csv.DictWriter` `QUOTE_MINIMAL` behavior — no
manual escaping; the embedded JSON's commas/quotes are escaped exactly
as any other CSV field content would be, and round-trip losslessly
through `csv.DictReader` + `json.loads()`. Column position: immediately
follows `key_contact_satisfaction` in the fieldname order (DD-049's
originally promised position), present only when
`key_contact_satisfaction` is an actually-declared ranking metric.

**Rejected alternative (§1).** Worst-rank/below-worst-rank imputation
for missing components (rejected — conflates "unknown" with "known bad",
the same anti-pattern DD-050 §4(c) already rejected for
`key_contact_satisfaction`'s raw value). Excluding a compound from the
whole aggregate strategy when any one component is missing (rejected —
directly contradicts DD-049's explicit "not the whole strategy"
guarantee; would need to supersede that sentence, not merely add to it).
Coverage as a tie-break input (rejected — coverage is provenance, not a
scientific ranking criterion; would silently reward or punish
data-completeness as if it were itself evidence of ligand quality).

**Rejected alternative (§2).** Rejecting the five flags outright when
`--config` is used (rejected — inconsistent with every other scalar's
already-established CLI-overrides-YAML precedence; adds friction without
added safety). YAML-always-wins-with-conflict-hard-error (rejected —
requires the same sentinel fix as the accepted policy PLUS new
mismatch-detection logic, for no established benefit; inconsistent with
house convention, which reserves hard-conflict treatment for the
box specifically as a deliberate, narrow, safety-critical exception).

**Rejected alternative (§3).** Merge-and-sum-weights (rejected —
contradicts the project's repeated no-silent-auto-correction discipline,
DD-045). Merge-only-if-weights-match (rejected — weaker than outright
rejection for no real benefit; an exact duplicate is almost always a
copy-paste error regardless of whether the weights happen to match).
Preserve duplicates as an intentional weighting mechanism (rejected — an
explicit `weight` field already exists and does this correctly and
transparently).

**Evidence.** `EV-RANK-007` (full empirical implementation/validation
record: 108 focused DD-051 tests + the full 729-test suite green).
Direct computation of the worked example against the
shipped (pre-this-entry) `_rank_aggregate` (`src/dock2md/ranking.py`),
confirming the old aggregate values (`3.0`/`1.7` under the old sum
formula for the weighted case, `1.7` coincidentally unaffected since
weights already summed to `1.0`, but `3.0` for the unweighted case where
the bias was demonstrated). Direct read of `cli.py`'s `run` subparser
argument defaults and `_run_run_workflow`'s override-construction loop
confirming the five-flag gap. Direct read of `workflow_config.py`
confirming `gnina_score`/`n_conformers` had zero `cli_overrides` read
sites prior to this entry (not merely a `cli.py`-side omission). Direct
read of `KeyContactSet.__post_init__` confirming no duplicate check
existed, and of `ExactFeaturePredicate`/`ResidueEngagementPredicate`/
`AllOf`/`AnyOf`'s `@dataclass(frozen=True, slots=True)` definitions
confirming structural equality/hashability is already available for free.
Direct grep confirming `key_contact_details` had zero references in
`ranking.py`/`workflow_config.py` prior to this entry despite DD-049's
Consequence section naming it.

**Consequence.** `src/dock2md/ranking.py`: `_rank_aggregate` (normalized
mean), `CompoundRankingRow.key_contact_details` (new field),
`KeyContactSet.details_json` (new method), `_base_fieldnames`/
`write_final_ranking_csv` (two coverage columns + `key_contact_details`
column). `src/dock2md/workflow_config.py`: `_resolve_box` (box_size/
box_padding CLI-override scope widened to the YAML-box and no-box
branches), `gnina_score`/`n_conformers` CLI-override wiring,
`effective_configuration` sourced from the constructed `RunConfig`,
exact-duplicate key-contact rejection. `src/dock2md/cli.py`: five
argparse defaults changed to `None`, `_run_run`'s conditional kwarg
construction (defaults still applied via `RunConfig`'s own dataclass
fields), `_run_run_workflow`'s override loop extended. No change to
DD-024's absolute-threshold streaming-gate semantics, DD-050 §8's
representative-pose primary-metric semantics, or the eligibility
hard-gate semantics — none of those are touched by this entry.

---

## DD-052 — [IMPLEMENTED] YAML configuration architecture freeze: capability-oriented namespaces, reserved `meta:`/`execution:`/`extensions:`, template/init philosophy, capability-isolation invariant

**Status: PLANNED ARCHITECTURAL DECISION for Dock2MD's long-term public
configuration API — no `dock2md init` command, no package-shipped
templates, no `meta:`/`execution:`/`extensions:` keys, and no
`schema_version` field exist anywhere in `src/dock2md/` yet. Recorded
now, before any future capability (flexible docking, property filters,
resume/parallel/distributed execution, MD handoff, protein ensembles)
is designed, so each of those lands inside an already-frozen namespace
and versioning contract rather than negotiating one ad hoc. The schema
already accepted by `run --config` today (DD-049/DD-050/DD-051) is
unchanged by this entry — every key name in the current
`docs/examples/workflow.yaml` (`receptor`, `ligands`, `output`,
`docking`, `score_gate`, `eligibility`, `ranking`) stays exactly as
shipped; this entry only adds forward-reserved namespaces and states
the rules future sections must follow.**

**Decision.**

1. **YAML is optional forever; the CLI is fully supported forever.**
   No command may require `--config`. Simple, single-compound/
   single-batch commands (`build`, `compare`, `interactions`,
   `fingerprint`) stay CLI-native indefinitely; a user need never learn
   YAML exists to use them.

2. **Configuration is capability-oriented, never engine-oriented.**
   Top-level sections name pipeline stages (`docking`, `score_gate`,
   `eligibility`, `ranking`, `output`, and future siblings), never a
   docking engine. Engine identity stays a leaf value
   (`docking.engine: vina`), exactly as shipped today; engine-specific
   options stay flat under the capability section they tune, validated
   against the selected engine at load time (the existing
   `gnina_score`/`ga_run`/`n_runs` pattern, unchanged).

3. **Existing namespace names are preserved as-is.** `output:` and
   `interactions:` are NOT renamed to `outputs:`/`interaction_analysis:`
   — an earlier draft of this review proposed that rename; it is
   superseded here. No genuine architectural benefit was identified for
   the rename, and it would have forced the schema-versioning policy in
   §9 below to handle a deprecation case on its very first version for
   no scientific or structural gain. Any future rename proposal needs
   its own affirmative justification, not "consistency" alone.

4. **Three namespaces are reserved now, populated later, never
   implemented by this entry:**
   - **`meta:`** — general document/workflow-level metadata: schema
     version, creation info, and any future descriptive field about the
     workflow file itself (not about the science it configures).
   - **`execution:`** — how the pipeline runs, not what it computes:
     resume/checkpoint, single-machine parallel execution, distributed
     execution, cloud execution. Structurally separate from stage
     sections so a workflow stays portable across execution modes
     without touching scientific configuration.
   - **`extensions:`** — experimental or plugin-style capabilities that
     have not yet earned a stable, named top-level section. A capability
     here carries no stability guarantee and no `schema_version`
     deprecation obligation until it graduates to its own real section
     via a future DD — this is the escape hatch that keeps genuinely
     stable sections (§2) from being where premature or speculative
     capabilities get bolted on.
   No key is added under any of the three without its own future DD.

5. **Boolean features use native YAML `enabled: true`/`enabled: false`**
   — never `FEATURE_NAME = 0`/`1` or other integer/string encodings.
   Matches the shipped `interactions.enabled` precedent. An on-by-
   default capability gets an explicit `enabled:` flag; an opt-in-only
   capability (no sensible default) is toggled by section presence/
   absence alone — the two mechanisms are never combined on one
   capability.

6. **Every configurable capability is self-documenting**: a one-line
   purpose comment (why the capability exists, not a restatement of its
   name), a computational-cost warning only where the cost is real and
   non-obvious, a screening-vs-small-dataset note only where that
   tradeoff is genuine, and mutually-exclusive alternatives shown as
   commented-out copy-paste siblings — the density already demonstrated
   in `docs/examples/workflow.yaml`'s box/ranking sections, generalized
   as the required standard for every future section.

7. **Dock2MD ships three tiered templates as installed package
   resources** (`workflow_minimal.yaml` — docking only, no gate/
   eligibility/ranking; `workflow_standard.yaml` — docking + score_gate
   + ranking with one strategy; `workflow_advanced.yaml` — every
   supported capability, doubling as the living schema reference).
   `docs/examples/` is kept in lockstep with (or generated from) these
   shipped templates rather than maintained as a second, independently-
   evolving copy.

8. **Package installation never creates files.** Project initialization
   is an explicit, separate command, `dock2md init [--template
   minimal|standard|advanced]` (default `minimal`), which scaffolds a
   working project — `workflow.yaml` plus `receptor/`, `ligands/`,
   `output/` directories and a minimal `README.txt` — not merely a bare
   config file. `init` refuses to overwrite an existing `workflow.yaml`
   without an explicit force flag.

9. **Schema versioning:** `schema_version` lives inside `meta:`
   (`meta.schema_version`), not at document root — direct consequence
   of §4 making `meta:` the reserved home for document metadata; a
   root-level field would create a second, competing home the moment
   `meta:` holds anything else. It is an independent monotonic integer,
   decoupled from Dock2MD's own package release version, incremented
   only on schema-affecting (semantic-change or removal) edits — most
   package releases touch it not at all. A workflow file missing
   `meta.schema_version` is treated as pre-policy legacy, not an error.

10. **Backward compatibility policy:** additive changes (new optional
    section, new optional field) never bump `schema_version` and are
    always compatible — the default, preferred change class. Semantic
    changes (an existing key's meaning changes) and removals both bump
    `schema_version` and pass through a one-full-minor-package-version
    warn-then-error deprecation window — matching the project's existing
    v0.5/v0.6/v1.0 release granularity — never a silent behavior change.
    Every schema-affecting change gets a dated migration-record entry
    keyed by `schema_version`.

11. **CLI/YAML per-command coexistence is deliberately left open**,
    not frozen. `run` supports `--config` today; the other six commands
    stay CLI-only today; either may change per command in the future,
    decided case by case as a real reproducibility need emerges — not
    speculatively pre-designed now. Two things do freeze regardless: no
    command may ever require YAML, and any future YAML-supporting
    command uses the existing, unmodified precedence rule (CLI > YAML >
    engine-native default > Dock2MD default; a physical value given in
    both is a hard conflict, never silently merged).

12. **Future capabilities are always a new sibling top-level section**,
    never a redesign of an existing one. Structurally recursive/tree-
    shaped configuration (predicate trees, multi-stage pipelines,
    ensembles — `eligibility` today) is YAML-only from the day it
    ships and never grows a CLI-flag equivalent, matching the
    already-established shape of `eligibility.mandatory`.

13. **Capability isolation invariant (new):** capabilities communicate
    only through public pipeline interfaces — never by one capability's
    configuration reading or depending on another capability's internal
    YAML layout. Concretely: `ranking.key_contacts` and
    `eligibility.mandatory` each define their own independent residue/
    interaction-type structures today — `ranking` does not parse or
    reach into `eligibility`'s predicate tree to derive its contacts,
    and never should. This is distinct from, and does not prohibit,
    a **pipeline-data** dependency: `eligibility` and
    `key_contact_satisfaction` both require PLIP interaction data to
    exist, which is a dependency on `interactions`' pipeline *output*,
    not on `interactions:`'s YAML field structure, and remains fully
    permitted. The rule under this entry is narrow and specific:
    section A's config parser may never import, inspect, or branch on
    section B's raw YAML/field layout to do its own job.

14. **Two prior scientific invariants are restated, unchanged, as part
    of this freeze, not revised by it:** streaming/interaction
    admission uses an absolute docking-score threshold only — never
    top-N, top-percent, percentile, or any population-relative
    selection (DD-024, unchanged). With ranking disabled, Dock2MD
    reports representative docking-score ordering only — no
    interaction-derived ranking substitutes for it.

**Rejected alternative.** Engine-oriented top-level namespaces
(`gnina:`/`vina:`/`rdock:`) — rejected; would duplicate every shared
concept (box, exhaustiveness) once per engine block and requires a user
to know their engine before reading the schema, breaking the
engine-agnostic adapter/runner boundary the rest of the architecture is
built on (DD-018/DD-021). Integer/string-encoded feature flags
(`FEATURE_NAME = 0/1`) — rejected; ambiguous under different YAML
parser boolean-coercion rules and fails silently on a typo'd value
instead of the hard, immediate type error a native boolean gives.
Renaming `output:`→`outputs:` and `interactions:`→`interaction_analysis:`
— rejected this checkpoint; no genuine architectural benefit found, and
it would manufacture the schema-versioning policy's first deprecation
case out of pure naming preference. Auto-creating `workflow.yaml` at
`pip install` time — rejected; a side-effecting file write during
install is surprising and actively unwelcome in shared HPC/module-tree
or container-build install contexts, and frequently happens far from
where the user will actually run jobs. `schema_version` at document
root — rejected in favor of `meta.schema_version`, redundant with and
competing against the reserved `meta:` namespace `§4` already
establishes. Freezing the current CLI-only-for-six-commands/
YAML-for-`run` split permanently — rejected; the split reflects today's
implementation, not a principled boundary, and pre-committing every
future command's YAML support now would be designing ahead of an actual
need.

**Evidence.** Direct read of `src/dock2md/cli.py` (`_build_command`
through `_run_command`, `subparsers.add_parser` call sites) confirming
seven subcommands exist and only `run` accepts `--config`. Direct read
of `docs/examples/workflow.yaml` confirming the shipped schema is
already capability-organized (`docking.engine` as a leaf value, no
engine-named top-level section), already uses `enabled: true` for
`interactions`, already uses "OPTIONAL — remove to disable" inline
documentation, and uses `output:`/`interactions:` (not the plural/
expanded forms considered and rejected above) as of `main@05cce3c`.
Direct read of `docs/ENGINEERING_ROADMAP.md` §5/§8 (untracked,
same review cycle) independently flagging "two parallel configuration
systems" and "no engine-plugin mechanism" as technical debt, and its
§4 guiding principles (engine-agnostic, explainability over opaque
scores, no hidden heuristics) which this entry's namespace and
capability-isolation rules generalize to the configuration surface
itself. No test suite or implementation code was run or written for
this entry — it is a design-only architecture checkpoint, consistent
with `DD-047`'s own precedent at the time this entry was written (DD-047
was itself planned-but-unimplemented then; it was later implemented and
real-verified, see `EV-RUN-001` through `EV-RUN-008` and DD-047's own
header, corrected to `[IMPLEMENTED]` during the 2026-07-19
EVIDENCE_LEDGER consistency audit).

**Consequence.** No code changes accompany this entry. It becomes the
contract against which the following future, separately-scoped
implementation checkpoints are designed and reviewed, each earning its
own DD when scheduled: `dock2md init` and the three shipped templates
(§7/§8); `meta.schema_version` plus the migration-record mechanism
(§9/§10); the first key introduced under `execution:` (resume/
checkpoint, per the roadmap's open v0.6 question) or `extensions:`;
and every future capability section (`flexible_docking`,
`property_filters`, `protein_ensembles`, `md_handoff`, distributed
execution). Each of those future DDs must state which top-level
namespace it occupies and, where it touches more than one capability,
must demonstrate compliance with the §13 capability-isolation
invariant rather than assume it. `run --config`'s currently-accepted
schema (DD-049/DD-050/DD-051) requires zero migration under this entry
— every key it already accepts keeps its existing name and meaning.

**Status reconciliation (repository cleanup checkpoint, no technical
content above changed).** Every implementation checkpoint this entry's
Consequence section anticipated has since shipped: DD-052A (`init` +
three templates, §7/§8), DD-052B-1 (`meta.schema_version`, §9),
DD-052B-2 (strict null/type/path-aware validation hardening the whole
schema), DD-052C (the `enabled:` mechanism generalized per §5, plus
`output.keep_complexes`/`output.keep_raw_docking_output`), DD-053
(the separate existing-docking-analysis YAML surface), and DD-053A
(final template UX/capability-coverage pass) — see their own entries
below. The `execution:`/`extensions:` namespaces (§4) remain
reserved-but-empty, which is this entry's intended steady state, not
an open gap — no future capability has yet needed either one. Tag
corrected from `[PLANNED / NOT IMPLEMENTED]` to `[IMPLEMENTED]`
accordingly; no decision, rejected alternative, or evidence above was
altered.

## DD-052A — [IMPLEMENTED] `dock2md init` and three package-shipped workflow templates

**Status: IMPLEMENTED.** Delivers DD-052 §7/§8: `dock2md init
[--template minimal|standard|advanced] [--overwrite]` scaffolds a
working project (`workflow.yaml`, `receptor/`, `ligands/`, `output/`,
`README.md`) from templates shipped as installed package resources
under `src/dock2md/templates/`, never written at `pip install` time.
`init` refuses to overwrite an existing `workflow.yaml` without
`--overwrite`.

**Decision.** Three tiers only (`minimal`/`standard`/`advanced`,
default `minimal`), matching DD-052 §7 exactly — no fourth tier added
speculatively. Templates are real package data
(`[tool.setuptools.package-data]` in `pyproject.toml`), not generated
at runtime, so they are reviewable and diffable like any other source
file.

**Rejected alternative.** Auto-creating `workflow.yaml` at install
time — rejected per DD-052 §8, unchanged. A fourth "everything"
template beyond `advanced` — rejected; `advanced` already doubles as
the living schema reference (DD-052 §7).

**Evidence.** `src/dock2md/project_init.py`
(`ProjectInitConfig`/`ProjectInitializer`/`TEMPLATE_NAMES`); commit
`05f9bdb`; `tests/unit/test_project_init.py`.

**Consequence.** Establishes the template files DD-052B-1/DD-052B-2/
DD-052C/DD-053A subsequently extend in place, rather than each
introducing a parallel example file.

## DD-052B-1 — [IMPLEMENTED] `meta:`/`schema_version` schema foundation

**Status: IMPLEMENTED.** Delivers DD-052 §9: `meta.schema_version` is
optional (a workflow file missing `meta:` entirely is treated as
pre-policy legacy, not an error); when `meta:` is present,
`schema_version` is required inside it and validated as a strict
positive integer. `meta:` lives at document root as its own reserved
namespace, never colliding with `receptor`/`ligands`/`output`/etc.

**Decision.** Validation only — no schema-version-gated behavioral
branching yet, since no schema-affecting change has shipped that would
need one (DD-052 §10's migration-window policy stays dormant until a
real semantic-change or removal happens).

**Rejected alternative.** A root-level `schema_version` field —
rejected per DD-052 §9, unchanged; `meta.schema_version` is the only
form accepted.

**Evidence.** `src/dock2md/workflow_config.py`
(`_META_KEYS`, `_validate_schema_version`); commit `df407d0`;
`tests/unit/test_workflow_config.py`.

**Consequence.** Every template shipped by DD-052A carries
`meta: {schema_version: 1}`, establishing the convention new templates
must follow.

## DD-052B-2 — [IMPLEMENTED] Strict null/type/path-aware configuration validation

**Status: IMPLEMENTED.** Hardens `load_workflow_config` against
silent misconfiguration with no new capabilities: an explicit YAML
`null` for a section that would otherwise be legitimately absent (e.g.
`output: null`) is now a hard, path-aware type error rather than being
silently treated as "section absent." Added strict helpers
(`_require_optional_mapping`, `_require_bool`, `_require_number`,
`_require_number_list`) used throughout the loader, each reporting the
exact dotted YAML path of the offending key.

**Decision.** Fail fast, in document order (meta → receptor/ligands →
output → docking → score_gate → interactions), never fall through to a
downstream default when a present-but-wrong-shaped value could hide a
typo.

**Rejected alternative.** Coercing null/absent to the same code path
uniformly — rejected; an explicit `null` is a stronger signal of user
intent (or a real typo) than a key's outright absence, and conflating
them can silently discard a value the user meant to keep.

**Evidence.** `src/dock2md/workflow_config.py`; commit `950922f`;
`tests/unit/test_workflow_config.py` (grew to cover every null/type
fail-fast path).

**Consequence.** No schema keys added or removed; purely a robustness
hardening pass that DD-052C's `enabled:`/`_require_int` additions
build on directly.

## DD-052C — [IMPLEMENTED] `enabled:` flag generalization and output-retention YAML exposure

**Status: IMPLEMENTED.** Generalizes DD-052 §5's `enabled: true`/
`enabled: false` mechanism (previously only `interactions.enabled`,
DD-049) to `score_gate`, `eligibility`, and `ranking`: explicit
`enabled: false` makes the whole section behave exactly as if absent,
regardless of any other keys still present in it; an omitted `enabled`
key preserves pre-existing behavior unchanged (presence = on). Also
exposes `output.keep_complexes`/`output.keep_raw_docking_output`
through YAML — the same `RunConfig` fields the CLI's
`--keep-complexes`/`--keep-raw-docking-output` already set, with
identical CLI > YAML precedence as every other scalar in the schema.

**Decision.** `enabled:` is purely additive and non-destructive —
never the only way to disable a section (removing the section still
works identically). `--keep-prepared-inputs` stays CLI-only, out of
scope — not named alongside the other two retention flags.

**Rejected alternative.** Making `enabled:` the sole disable mechanism
(deprecating section removal) — rejected; would break every existing
workflow file that disables a section by deleting it, with no
compensating benefit.

**Evidence.** `src/dock2md/workflow_config.py`
(`_SCORE_GATE_KEYS`, `_require_int`, per-section `enabled` handling);
commit `e9642a9`; `tests/unit/test_workflow_config.py`.

**Consequence.** `score_gate`'s absolute-threshold-only semantics
(DD-024) and `ranking`'s one-representative-pose model (DD-050 §8) are
unchanged — `enabled:` only toggles a section on/off, it does not
alter what an enabled section is allowed to express.

## DD-053 — [IMPLEMENTED] Existing-docking-analysis workflow YAML and strict pose-expression grammar

**Status: IMPLEMENTED.** Adds `dock2md interactions --config
workflow.yaml` (`src/dock2md/analysis_workflow_config.py`), a
minimal, deliberately SEPARATE YAML surface from `run --config` —
different command, different config object (`InteractionsConfig`, not
`RunConfig`), different top-level keys — for analyzing docking output
that already exists on disk. Reuses the existing
`_validate_score_selection_options` validator rather than duplicating
it. Introduces a strict pose-expression grammar,
`parser.parse_pose_expression` (`1`, `1-3`, `1,2,4`, `1-3,7` — rejects
duplicates, descending ranges, zero/negative indices, overlapping
ranges), built on a shared `parse_pose_token` helper extracted from
the pre-existing, deliberately lenient CLI `PoseSelector.parse` so
both parsers read one token the same mechanical way.

**Decision.** Population-aware selection (`threshold`/`top_percent`/
`top_n`) is exposed here — never on `run`— specifically because this
command reads a directory of already-complete docking output, unlike
`run`'s per-candidate streaming execution. Multi-pose selection stays
out of `run`'s pipeline entirely.

**Rejected alternative.** Adding `top_percent`/`top_n` to `run`'s
`score_gate` — rejected; violates DD-024's absolute-threshold-only
streaming gate, which requires knowing every candidate's score before
a population-relative decision can be made, impossible mid-stream.
Multi-pose selection inside `run`'s ranking — rejected; violates
DD-050 §8's one-representative-pose-per-compound model, which has no
per-pose filtering hook.

**Evidence.** `src/dock2md/analysis_workflow_config.py`,
`src/dock2md/cli.py` (`--config`, `_run_interactions_config`),
`src/dock2md/parser.py` (`parse_pose_token`,
`parse_pose_expression`; commits `09cf925`, `7a408b4`); commit
`a33eb8d`; `tests/unit/test_analysis_workflow_config.py`,
`tests/unit/test_pose_selection.py`.

**Consequence.** Establishes a second, intentionally independent
workflow-YAML schema alongside `run --config`'s — future analysis-only
commands (`screen`/`fingerprint`/`compare`) are expected to extend
`analysis_workflow_config.py`, not `workflow_config.py`.

## DD-053A — [IMPLEMENTED] Workflow template final UX and capability-coverage pass

**Status: IMPLEMENTED.** Closes template/documentation gaps found by
auditing all four shipped templates against actual production
capability, with no schema or architecture changes: ships
`workflow_existing_docking.yaml` (DD-053's `interactions --config`
surface had no packaged template until this checkpoint); demonstrates
`ligand_reference` (DD-043) for the first time, in
`workflow_advanced.yaml`; demonstrates `ga_run`/`n_runs`/`gnina_score`
as commented alternatives; adds explicit `enabled: true` to
`workflow_standard.yaml`'s `score_gate`/`ranking`, matching
`workflow_advanced.yaml`'s existing pattern; cross-references all four
templates' entry points (fresh docking / existing docking output /
existing complexes) in their headers.

**Decision.** `enabled: false` is the demonstrated, preferred way to
show a section as toggleable in templates; section removal remains
equally valid and is never deprecated.

**Rejected alternative.** Restructuring `run_manifest`/
`keep_complexes`/`keep_raw_docking_output` into `{enabled, file}`
objects — rejected; those are bare `Optional[Path]` fields, and
wrapping them would break every existing workflow file that sets one
as a bare path string, directly contradicting this checkpoint's own
backward-compatibility constraint.

**Evidence.** `src/dock2md/templates/workflow_advanced.yaml`,
`workflow_minimal.yaml`, `workflow_standard.yaml`,
`workflow_existing_docking.yaml`; commit `9645226`;
`tests/unit/test_analysis_workflow_config.py`
(`test_shipped_existing_docking_template_parses`).

**Consequence.** Declared the FINAL workflow-template checkpoint for
this cycle — future template changes are scientific-capability-driven,
not further UX passes on the existing four files.

## DD-054A — [IMPLEMENTED] Flexible docking configuration schema and validation

**Status: IMPLEMENTED.** Delivers the configuration layer for DD-054's
frozen flexible-docking architecture: a new optional
`flexible_docking:` top-level section in `run --config`'s workflow YAML
(`src/dock2md/workflow_config.py`) carrying exactly the two fields
DD-054 froze — `enabled` (required whenever the section is present,
strict boolean) and `residues` (required *iff* `enabled: true`, a
non-empty list of strings). Residue resolution reuses the existing
DD-050 §5 primitives verbatim (`_split_residue_token`/
`_read_receptor_residue_index`/`_resolve_residue_key`) — no new residue
grammar or parser. Both chain-qualified (`A:ARG132`) and chainless
(`ARG132`, resolved against the real receptor iff unambiguous) syntax
are accepted, per DD-054's residue-syntax revision. Declared residue
order is preserved exactly in the resolved output; a residue that
resolves to an already-declared canonical residue (including across
mixed chainless/chain-qualified forms of the same residue) is rejected
as a duplicate, naming both occurrences; an empty or whitespace-only
residue identifier is rejected with a dedicated error — both checks run
before any receptor-preparation code is reached.

**Decision.** Execution stays explicitly refused: `dock2md run
--config` fails immediately and cleanly (`_run_run_workflow` in
`cli.py`) whenever `flexible_docking.enabled: true`, stating that
receptor preparation is not implemented yet. This checkpoint touches
no `DockingRunner`, engine runner, scoring, or ranking code — the
schema is frozen and fully validated ahead of DD-054B's execution
implementation, deliberately not delivered together with it.

**Rejected alternative.** Inventing a new residue-token grammar for
this section — rejected; reuses the existing DD-050 §5 mechanism
exactly, per DD-054's revised residue-syntax recommendation, rather
than creating a second, competing grammar. Silently accepting
`flexible_docking.enabled: true` and running a rigid-receptor dock
anyway — rejected; DD-054's own architecture required a loud,
immediate execution failure instead of quietly ignoring a configured
capability.

**Evidence.** `src/dock2md/workflow_config.py` (`_FLEXIBLE_DOCKING_KEYS`,
the `flexible_docking` parsing block); `src/dock2md/cli.py`
(`_run_run_workflow`'s execution-refusal guard);
`src/dock2md/templates/workflow_advanced.yaml`; `docs/USAGE.md`
(`### Flexible docking` section); `tests/unit/test_workflow_config.py`,
`tests/unit/test_cli_workflow_overrides.py`,
`tests/unit/test_analysis_workflow_config.py`; commit `5a56f4c`.

**Consequence.** `flexible_docking` is a fully valid, resolvable,
non-executable configuration surface today. DD-054B is expected to wire
`WorkflowConfig.flexible_docking_residues` into `RunConfig`/`RunEngine`
and implement the Meeko-based receptor-splitting `prepare_receptor`
step per engine, removing the `_run_run_workflow` refusal once it does
— governed by DD-054's engine-support matrix (rDock unsupported,
GNINA/AutoDock4 provisional), not renegotiated here.

## DD-054B — [IMPLEMENTED] Flexible receptor preparation via Meeko

**Status: IMPLEMENTED.** Delivers real receptor preparation for
`flexible_docking` (DD-054/DD-054A schema) for `vina`/`smina`/`gnina`:
`DockingRunner.prepare_receptor` gains a `flexible_residues` parameter
(default `()`, zero behavior change for the rigid-only path); when
non-empty, a new shared helper
(`_meeko_prepare_flexible_receptor_pdbqt` in `docking_runner.py`) runs
Meeko's native split-receptor mechanism
(`mk_prepare_receptor.py --read_pdb <r.pdb> -o <basename> -p -f
<chain:resnum>,...`), confirmed against the real, installed Meeko 0.7.1
and the real `vina`/`smina`/`gnina` binaries' shared `--receptor`/
`--flex` CLI convention. Canonical residue keys (`A:ARG132`, DD-050 §5)
are re-split via the existing `_split_residue_token` (no new grammar)
only to drop the residue name Meeko's `--flexres` rejects. The two
resulting files are always `<receptor_workspace>/receptor_rigid.pdbqt`
and `<receptor_workspace>/receptor_flex.pdbqt` — deterministic
filenames, verified independent of residue count/order, inside the
same per-run temporary workspace `RunEngine.run()` already creates for
the rigid-only path (unchanged lifecycle: deleted at run end unless
`--keep-prepared-inputs`/`--keep-raw-docking-output` is passed).
`autodock4`/`rdock` reject `flexible_residues` inside their own
`prepare_receptor` with a clear, engine-specific `DockingRunnerError`
(mirroring the existing mandatory-gate pattern, DD-046), never a silent
no-op. The DD-054A CLI-level execution refusal (`_run_run_workflow` in
`cli.py`) is removed now that real preparation exists;
`WorkflowConfig.flexible_docking_residues` is plumbed through
unchanged onto `RunConfig.flexible_residues`, which `RunEngine.run()`
passes to `prepare_receptor`. A follow-up verification pass confirmed
(empirically, no production change needed) that an unavailable Meeko
binary already surfaces a clean `DockingRunnerError` via the existing
shared `resolve_binary` gate — never a raw `FileNotFoundError` or
Python traceback.

**Decision.** Only `vina`/`smina`/`gnina` get real flexible-receptor
support in this checkpoint, per DD-054's engine-support matrix.
`autodock4` (no AutoDockTools install in this environment to prepare a
DPF `flexres` field) and `rdock` (no general side-chain flexibility
mechanism) both fail loudly and immediately instead. No ranking,
interaction-analysis, fingerprint-generation, eligibility, or YAML
schema code was touched — this checkpoint is execution-layer plumbing
only.

**Rejected alternative.** A second, engine-agnostic flexible-receptor
abstraction layered above each runner — rejected; the existing
`DockingRunner.prepare_receptor` seam (DD-047) already isolates
per-engine receptor preparation, so a `flexible_residues` parameter on
that same method is the smaller, more consistent change. Copying the
generated rigid/flex files into the ligand-preparation call sites
per-candidate — rejected; receptor preparation runs once per batch
(DD-047), unchanged by this checkpoint.

**Evidence.** `src/dock2md/docking_runner.py`
(`_meeko_prepare_flexible_receptor_pdbqt`, `DockingRunner.prepare_receptor`
protocol); `src/dock2md/vina_runner.py`, `smina_runner.py`,
`gnina_runner.py` (`prepare_receptor`/`execute` branching);
`src/dock2md/autodock4_runner.py`, `rdock_runner.py` (rejection guards);
`src/dock2md/utils.py` (`RunConfig.flexible_residues`);
`src/dock2md/run_engine.py`; `src/dock2md/workflow_config.py`;
`src/dock2md/cli.py` (refusal removed); `docs/USAGE.md`;
`src/dock2md/templates/workflow_advanced.yaml`;
`tests/unit/test_flexible_receptor_prep.py`,
`tests/unit/test_docking_runner.py`,
`tests/unit/test_cli_workflow_overrides.py`,
`tests/unit/test_workflow_config.py`; commit `0246b14`.

**Consequence.** `flexible_docking.enabled: true` now runs real
Meeko-based flexible-receptor docking for `vina`/`smina`/`gnina`. DD-054C
remains open for AutoDock4 DPF `flexres` support (rDock has no viable
path — architecturally unsupported, not deferred) and for any future
run-manifest provenance recording which residues were treated as
flexible for a given run.

## DD-054C — [IMPLEMENTED] Flexible docking end-to-end validation and pose-parser fix

**Status: IMPLEMENTED.** Real end-to-end validation of the full
flexible-docking pipeline (`workflow.yaml` → Meeko receptor preparation
→ docking → reconstruction → PLIP → eligibility → ranking) against the
real `cid3152` receptor and a real, pocket-adjacent flexible residue
(`A:ARG296`), for all three supported engines. Found and fixed one real
implementation bug: real Vina 1.2.7's `--flex` output embeds the moved
flexible RECEPTOR residue's atoms inside the SAME `MODEL`/`ENDMDL`
block as the ligand pose, delimited by `BEGIN_RES`/`END_RES`
(confirmed by direct inspection of real raw output) — a shape that did
not exist anywhere in Dock2MD's test corpus before this checkpoint,
since no prior checkpoint had run real flexible docking end-to-end.
`DockingPoseParser` (`parser.py`, shared by all three engines via
`VinaEngineAdapter.parse_pose`/`parse_smina_pose`/`parse_gnina_pose`)
read every `ATOM` record in that span as a ligand atom, causing
`MissingHeavyAtomError` during reconstruction for 100% of
flexible-docking compounds — a real, complete pipeline failure for
every candidate, not an edge case. Fixed by skipping the
`BEGIN_RES`...`END_RES` span during pose parsing (one function,
`~15`-line diff). A real 14-compound Vina library run confirmed 14/14
succeeding after the fix (0/14 before), with a full ranked
`final_ranking.csv` produced and a schema byte-identical to the
equivalent rigid run.

A follow-up cross-engine verification (requested explicitly, before
committing) found a real, previously-unconfirmed format difference:
real Smina 2020.12.10 and real GNINA v1.1, invoked the way
`SminaRunner`/`GninaRunner` invoke them (no `--out_flex`), never write
a `BEGIN_RES`/`END_RES` block into the main `--out` file at all —
confirmed by direct raw-output inspection (zero occurrences across
real Smina/GNINA runs that nonetheless dock the flexible residue
correctly; real Vina 1.2.7 has no `--out_flex` equivalent and always
embeds the block). The parser's per-line `BEGIN_RES`/`END_RES` check
is therefore correct and necessary for Vina, and a safe, correct
no-op for Smina/GNINA and for rigid-mode output on all three engines
— confirmed both by code inspection (the check only ever triggers on
a literal `BEGIN_RES` line) and by three new regression tests
(embedded single block, multiple embedded blocks, and a
rigid-output-unaffected control). No further production change was
required.

**Decision.** Fix the shared pose parser only — the smallest change
that closes the real gap, touching no `DockingRunner`, YAML schema,
ranking, or eligibility code. `flexible_docking` for `vina`/`smina`/
`gnina` is validated end-to-end and working.

**Rejected alternative.** Feeding the flexible residue's actual docked
conformation back into reconstruction/PLIP so interaction analysis
reflects the flexed geometry — rejected here; DD-054's own frozen
architecture requires zero interaction-analysis changes, and doing so
would be a new capability, not a bug fix, explicitly out of this
checkpoint's scope. Documented as a known limitation instead: flexible
docking currently affects the DOCKING SCORE calculation only —
reconstruction and PLIP always read the original, static
`receptor.pdb`, never the residue's docked position. Per-engine
special-casing of the parser (e.g. a Vina-only code path) — rejected;
the existing per-line `BEGIN_RES` check is already engine-agnostic and
provably correct for all three, so a special case would only add
complexity without fixing anything.

**Evidence.** `src/dock2md/parser.py` (`DockingPoseParser._parse_pose`);
`tests/unit/test_pdbqt_atom_type_parsing.py`
(`test_docking_pose_parser_skips_embedded_flexible_residue_block`,
`test_docking_pose_parser_skips_multiple_embedded_flexible_residue_blocks`,
`test_docking_pose_parser_rigid_output_unaffected_by_begin_res_handling`);
real validation runs: a 14-compound Vina library against the real
`cid3152` receptor/box (rigid and flexible, both fully ranked), and
real 3-compound Smina/GNINA flexible runs; commit `f3ca2b8`.

**Consequence.** Flexible docking for `vina`/`smina`/`gnina` is now
validated end-to-end and safe to use in production. Known limitations
carried forward, not addressed here: interaction analysis/reconstruction
never reflects the flexed receptor conformation (DD-054's own frozen
scope); AutoDock4/rDock remain unsupported (DD-054B); the run manifest
does not record per-run flexible-residue provenance.

## DD-055A — [IMPLEMENTED] Descriptor-based property filtering

**Status: IMPLEMENTED.** Implements DD-055's frozen `property_filter`
architecture: one whole-library, embedding-free RDKit descriptor-
filtering pass (`apply_property_filter` in `ligand_preparer.py`),
inserted immediately after the existing duplicate-integrity validation
and before receptor preparation, ligand preparation, or docking — the
exact position DD-055 PART 1/3 specified. Every candidate's raw
chemistry (SMILES or an already-3D `sdf_block`) is parsed once into an
IMPLICIT-hydrogen RDKit `Mol` via a new shared helper,
`_parse_candidate_mol` (also refactored into `_cheap_canonical_smiles`,
DD-045's pre-existing duplicate-integrity pre-pass, with zero behavior
change there). Supports `molecular_weight`, `logp` (Crippen), `tpsa`,
`rotatable_bonds`, `hbd`, `hba`, `heavy_atom_count`, and
`formal_charge`, each accepting optional `min`/`max`; every enabled
descriptor AND-combines, rejecting on the first violated descriptor in
declaration order (no OR, no invert, per DD-055 PART 6). `alerts`/
`rules` remain architecturally reserved by DD-055 but are hard "Unknown
key" errors here — not implemented, not present in the shipped
template.

Real finding during implementation: RDKit's own `NumRotatableBonds`/
`NumHAcceptors` (cross-checked directly against `Lipinski`/
`rdMolDescriptors`) give DIFFERENT, inflated answers on an
explicit-hydrogen `Mol` versus implicit, for the identical molecule
(confirmed empirically on real aspirin SMILES: 2 rotatable bonds/3 HBA
implicit vs. 3/4 explicit) — the implicit-hydrogen `Mol`
`_parse_candidate_mol` returns is the scientifically correct,
RDKit-canonical input for these two descriptors, not an arbitrary
convention choice.

Rejections are reported through the EXISTING `ProcessingSummaryRecord`/
`writer.write_summary()` mechanism (`status: filtered`,
`failure_stage: property_filter`, naming the descriptor/observed
value/violated threshold) — no second reporting system. A new
`FunnelCounts.property_filter_rejected_compound_count` field is
additive (`None`-default, zero regression to existing manifest
consumers). `filtered_indices` are original-list indices, never
re-enumerated, so the pre-existing `duplicate_flags` mapping (also
original-index-keyed) stays correctly aligned — verified directly with
a spy test on `_process_one_candidate`.

**Pre-commit follow-up verification (requested explicitly before
staging) found and fixed one real gap:** receptor preparation (a real
Meeko subprocess) ran unconditionally even when `property_filter`
rejected every discovered candidate, wasting real work and risking a
receptor-preparation failure for a run with nothing left to dock.
Fixed by guarding `prepare_receptor` with `if filtered_indices or not
candidates:` — receptor preparation and docking are now skipped
entirely, with a clear informative log message, exactly when
candidates existed but `property_filter` rejected all of them. The `or
not candidates` clause is necessary and was added after a first-pass
fix (unconditionally skipping whenever `filtered_indices` was empty)
regressed two pre-existing DD-054B tests that correctly expect receptor
preparation to still run for an ALREADY-empty ligand library — a
different, pre-existing scenario unrelated to `property_filter`, now
covered by a dedicated regression test distinguishing the two. Run
manifest accounting was confirmed already internally consistent by
construction (`apply_property_filter`'s `passed`/`rejections` indices
always cover every candidate exactly once, so
`discovered_compound_count == property_filter_rejected_compound_count
+ len(filtered_indices)` holds unconditionally) and verified
empirically end-to-end, including the all-rejected edge case
(`run_manifest.json` writes cleanly with `receptor_site_mapper` absent,
`final_ranking.csv` written with zero rows rather than crashing).

**Decision.** Only `descriptors` is implemented, exactly as DD-055
scoped for this checkpoint — no alerts, no rules, no BBB/ADMET
prediction, no YAML redesign, no naming changes. Filtering happens
once, upfront, on the raw candidate list; everything downstream
(receptor preparation, flexible docking, per-ligand preparation,
docking, reconstruction, PLIP, eligibility, ranking) is unmodified
except for operating on a smaller candidate list.

**Rejected alternative.** Adding explicit hydrogens before descriptor
computation (matching an earlier, incorrect verification pass during
DD-055's architecture phase) — rejected once cross-checked against
`Lipinski`/`rdMolDescriptors`; would have shipped wrong rotatable-bond
and HBA counts. Skipping receptor preparation whenever
`filtered_indices` is empty, without distinguishing "library was empty
to begin with" — rejected; regresses pre-existing, intentional
DD-054B behavior for an unrelated scenario.

**Evidence.** `src/dock2md/ligand_preparer.py`
(`_parse_candidate_mol`, `apply_property_filter`,
`PROPERTY_FILTER_DESCRIPTOR_NAMES`); `src/dock2md/workflow_config.py`
(`_PROPERTY_FILTER_KEYS`, the `property_filter` parsing block);
`src/dock2md/utils.py` (`RunConfig.property_filter`);
`src/dock2md/run_engine.py` (pipeline integration, the
receptor-preparation guard); `src/dock2md/run_manifest.py`
(`FunnelCounts.property_filter_rejected_compound_count`);
`src/dock2md/templates/workflow_advanced.yaml`; `docs/USAGE.md`;
`tests/unit/test_property_filter.py`,
`tests/unit/test_property_filter_pipeline.py`,
`tests/unit/test_workflow_config.py`,
`tests/unit/test_analysis_workflow_config.py`; commit `b37669b`.

**Consequence.** `property_filter.enabled: true` now removes compounds
before ligand preparation/docking for every engine, based on
deterministic, real RDKit descriptors. DD-055B remains open for
`alerts` (PAINS/Brenk/REOS) and `rules` (Lipinski/Veber/Ghose,
expanding to the same descriptor-threshold validation/evaluation path
implemented here — never a second filtering engine, per DD-055's own
stated principle). ADMET/BBB prediction remains explicitly deferred to
its own future sibling top-level section, per DD-052 Rule 12.

## DD-054D — [IMPLEMENTED] Receptor-embedded autobox for co-crystallized ligands

**Status: IMPLEMENTED.** Extends DD-048's reference-ligand autobox with
a second way to obtain reference-ligand coordinates: `--autobox-receptor`/
`docking.box.autobox_receptor: true` automatically identifies a
receptor PDB's own co-crystallized small-molecule ligand, computes the
box from its coordinates using DD-048's exact, unmodified extrema-
midpoint + padding algorithm (extracted into a new shared
`_box_from_coordinates` in `reference_box.py`), removes *only* that
ligand into a cleaned receptor — protein, waters, ions, and every other
cofactor preserved byte-for-byte, the original receptor file never
modified — and prepares the cleaned receptor for docking. The existing
external-file `--autobox-ligand` workflow (DD-048) is completely
unaffected and remains fully supported as a coexisting, independent
mode; the three box-definition modes (`center`/`autobox_ligand`/
`autobox_receptor`) are mutually exclusive, enforced identically for
both CLI and YAML sources.

Automatic detection (`receptor_ligand_extraction.py`,
`identify_receptor_bound_ligand`) scans every HETATM group and
excludes, in order: water, any group covalently connected to the
protein backbone (detected via real `LINK` and `CONECT` records —
covering modified residues, glycans, covalent inhibitors, and
coordinated cofactors with one unified structural check, not a
per-molecule blocklist), metal ions and PLIP's own curated
crystallization-artifact list (`biolip_list` — reused directly, zero
new dependency or competing exclusion data), and finally
disconnected/non-finite candidates (same salt-rejection policy DD-045
already applies). Exactly one survivor is auto-selected; zero or
multiple survivors is a hard, explicit error naming every candidate —
never a guess. This policy was verified, before implementation began,
against a focused real-PDB survey (4EY7, 1ATP, 4HHB, 1CA2, 1IGT, 1BSG,
1D3Z, 193L, 1LDM, 3HTB, 6LU7, 1HVR — typical inhibitor complexes,
ATP/ADP, NAD/FAD, heme, metal ions, glycans, multi-ligand structures,
covalent inhibitors), which surfaced a real gap a `biolip_list`-only
design would have missed (modified residues/glycans/HEM are LINK-
bonded, not biolip-listed) and confirmed multi-position ligands in one
asymmetric unit (a real, common ambiguity, not a rare edge case) — not
designed around the single structure (`Minimized_4ey7.pdb`) that
motivated the checkpoint.

Disambiguation (`--autobox-receptor-ligand`/
`docking.box.autobox_receptor_ligand`) accepts two forms, added after
an explicit pre-commit UX review: a bare residue name (e.g. `E20`),
matched only against candidates that already survived automatic
exclusion (erroring, with every fully-qualified choice listed, if
that's zero or ambiguous); or the fully-qualified, colon-delimited
`CHAIN:RESNAME:RESNUM` (e.g. `A:E20:604`), an explicit override that
bypasses exclusion entirely, recovering a real ligand that happens to
share a HETID with a common crystallization additive (confirmed for
real on two independent structures: OXM/1LDM, and BEN/3PTB found
during final stress-testing). Either form still refuses a covalently-
linked group regardless of how it was selected — a structural safety
check, not a heuristic. Every excluded HETATM group is logged even on
a clean, unambiguous success, not just on error, after a real
6LU7-based finding that a genuine covalent inhibitor can be correctly
excluded while a second, unrelated small molecule is silently
auto-selected as the sole survivor — technically correct, but
invisible to the user without this audit trail.

The cleaned receptor is always written to
`<output-dir>/receptor_autobox_cleaned.pdb`, regardless of `--keep-*`
retention flags — preprocessing provenance, not an optional docking
artifact — and is exclusive to this mode (never written by the
explicit-box or external-file-autobox modes, verified by two dedicated
real-binary integration tests). It is structurally independent of the
separate, system-tempdir prepared-receptor workspace `keep_prepared_inputs`
governs, so its introduction changes no pre-existing retention
behavior (verified by a real-binary integration test that captures and
checks the actual workspace path). Run manifests record which HETATM
group was selected (`run_stage.box_provenance.receptor_ligand_id`) and
the cleaned receptor's path (`run_stage.output_paths.cleaned_receptor`).

Real end-to-end verification: the real `Minimized_4ey7.pdb` this
checkpoint was designed against (automatic detection, correct autobox,
correct cleaning, real Meeko preparation, real Vina docking, correct
manifest provenance); a synthetic-ligand-injected real fixture
(`tests/fixtures/cid3152/receptor_with_ligand.pdb`) for CI; and, as a
final pre-commit stress test, a freshly-downloaded, completely
unmodified RCSB structure (3PTB, bovine trypsin) exercising real
waters, a LINK-coordinated Ca²⁺ ion, and a real ligand (benzamidine)
that is itself `biolip_list`-listed — end to end through real Meeko
preparation and real Vina docking, both compounds docking successfully
with real PLIP interactions recorded.

**Decision.** A dedicated, unambiguous `CHAIN:RESNAME:RESNUM` grammar
for the disambiguation token, not the existing `CHAIN:RESNAMENUM`
grammar `flexible_docking`/`eligibility`/`key_contacts` already share
(DD-050 §5) — reversed mid-review after empirically confirming that
grammar's non-greedy regex is genuinely ambiguous for ligand HETIDs
ending in a digit (`_split_residue_token('A:E20604', ...)` silently
returns resname `'E'`, not `'E20'`), a case that never arises for
amino acid codes but is common for real ligand codes. v1 intentionally
stops at one hop of covalent-bond tracing and does not recursively
follow multi-residue glycan chains or branched covalent networks.

**Rejected alternative.** Reusing `flexible_docking`/`eligibility`/
`key_contacts`' existing residue-token grammar for disambiguation —
rejected after the ambiguity above was found; a second, dedicated
grammar was the smaller, evidence-based departure rather than fixing
or special-casing a grammar three other capabilities already depend
on. Making the bare-name disambiguation form bypass exclusion like the
fully-qualified form does — rejected; the bare form is a convenience
over the auto-detection candidate pool, not a second override
mechanism, so a user cannot accidentally select an excluded artifact or
covalent inhibitor just by typing its HETID. Deferring box resolution
into `run()` uniformly for every box mode (simpler code) — rejected;
existing tests assert `RunEngine._box` is populated immediately after
construction for the pre-existing modes, so only the new
`autobox_receptor` mode defers.

**Evidence.** `src/dock2md/receptor_ligand_extraction.py` (new —
`identify_receptor_bound_ligand`, `extract_and_clean_receptor`,
`_parse_receptor_ligand_selector`); `src/dock2md/constants.py` (LINK-
record column slices); `src/dock2md/docking_runner.py`
(`BoxProvenance.receptor_ligand_id`); `src/dock2md/reference_box.py`
(`_box_from_coordinates` extraction); `src/dock2md/utils.py`
(`RunConfig.autobox_receptor`/`autobox_receptor_ligand`);
`src/dock2md/workflow_config.py` (`_resolve_box` three-mode handling);
`src/dock2md/cli.py` (`--autobox-receptor`/`--autobox-receptor-ligand`);
`src/dock2md/run_engine.py` (pipeline integration, deferred box
resolution, cleaned-receptor write, manifest provenance);
`src/dock2md/templates/workflow_advanced.yaml`; `docs/USAGE.md`
("Docking box" section); `tests/unit/test_receptor_ligand_extraction.py`
(24 tests), `tests/unit/test_workflow_config.py`,
`tests/unit/test_cli_workflow_overrides.py`,
`tests/integration/test_autobox_receptor_execution.py` (6 real-binary
tests); `tests/fixtures/cid3152/receptor_with_ligand.pdb`; full suite
1048 passed; commit `e0ffd61`.

**Consequence.** A receptor PDB with its co-crystallized ligand still
present can now be docked directly, with no separate export step,
alongside the existing external-file workflow — both are first-class,
permanently supported paths (`docs/USAGE.md` presents receptor-embedded
autobox as the recommended default when applicable, external-file
autobox as the alternative for full manual control). Known limitations
carried forward, not addressed here: covalent-bond detection is one hop
only, not recursive; a receptor with protein-residue alternate
locations (`altLoc`) fails Meeko preparation regardless of box mode
(confirmed identical on a real, completely unmodified RCSB structure,
3HTB, before any DD-054D processing at all) — a pre-existing Meeko
integration gap, not an autobox feature, tracked as a future
enhancement (automatic/configurable altLoc selection during receptor
preparation) rather than DD-054D scope.

## DD-056B — [IMPLEMENTED] ADMET-AI backend integration and BBB filtering

**Status: IMPLEMENTED.** Implements the deployment architecture DD-056A's
research checkpoint settled on: an optional `dock2md[admet]` extra
(`admet-ai>=2.0.1,<2.1`) wrapping the third-party ADMET-AI package
(MIT code, CC-BY-4.0 weights, bundled inside its own ~14 MB PyPI
wheel — verified directly against the real wheel's METADATA/LICENSE.txt,
never assumed) as a single multi-task inference backend, never bundled
into Dock2MD itself and never a bespoke downloader — `pip` resolves and
caches `admet-ai`'s own already-versioned, already-weights-included
artifact. Only BBB permeability (`admet_prediction.bbb`) is validated,
filtered on, and reported in this checkpoint; ADMET-AI's own model
predicts roughly 41 TDC endpoints in the same batched forward pass, but
every other endpoint name (`hia`, `pgp`, `cyp*`, `herg`, `ames`, `dili`)
is a hard "Unknown key" YAML error today — deliberately reserved for its
own future checkpoint, identical discipline to DD-055's `alerts`/`rules`
reservation for `property_filter`.

Pipeline position: `admet_prediction` runs immediately after
`property_filter` (DD-055A) and before receptor preparation — on
`property_filter`'s SURVIVORS only, one batched `predict_admet_batch()`
call for the whole remaining library, never per-compound (confirmed
against ADMET-AI's own `admet_model.py` source: a real PyTorch
`DataLoader` is built over the full input list). A candidate whose
chemistry can't even be parsed passes through unfiltered, identical
precedent to `apply_property_filter`. Rejections are reported through
the EXISTING `ProcessingSummaryRecord` mechanism — no second reporting
system — `status="filtered"`, `failure_stage="admet_prediction"`, with
the observed probability and configured threshold both inside the free-
text `message` field, exactly mirroring how `property_filter` already
reports its own threshold failures. `admet_prediction.enabled: true`
with the optional dependency missing fails immediately, at the top of
`RunEngine.run()`, before any candidate discovery — driven by the master
switch alone, independent of whether any individual endpoint underneath
is itself enabled, never silently treated as disabled.

**Decision.** `admet-ai` is version-RANGED (`>=2.0.1,<2.1`), not exact-
pinned like `plip`/`meeko`/`openpyxl` — Dock2MD only calls it as a
black-box batched-inference engine (SMILES in, a probability column
out) and never reproduces its published benchmarks, so it does not need
the same byte-for-byte reproducibility those three have earned through
real, tested API reliance. This was verified, not assumed: `pip index
versions admet-ai` confirms 2.0.1 is a genuine bugfix release over
2.0.0, and diffing both real wheels directly shows `admet_model.py`/
`constants.py` — the only files this integration depends on — are
BYTE-IDENTICAL between them (the only change was packaging metadata: a
dropped unused `tdc` extra, an added license-file field). `admet-ai`
requires Python ≥3.11, confirmed to be a strict SUBSET of (less
restrictive than) Dock2MD's own `requires-python = ">=3.12"` — this
extra does not reduce Dock2MD's supported Python versions at all.
`ADMET_ENDPOINT_COLUMNS`' `"bbb": "BBB_Martins"` orientation (does a
high probability mean permeable or non-permeable) was verified against
ADMET-AI's own `plot.py` source, never trusted from the column name
alone: its "Blood-Brain Barrier Safe" radar-chart metric computes
`max_percentile - BBB_Martins_percentile` — the identical inversion
pattern it applies to `hERG` and `ClinTox` (both confirmed-bad-when-high
liabilities) for their own "...Safe"/"Non-Toxic" entries — which is only
internally consistent if raw `BBB_Martins` means "higher = MORE
permeable." `probability_min` (reject a candidate whose predicted
probability falls below the configured threshold) is therefore the
scientifically correct default direction for BBB, confirmed rather than
assumed. `ADMETModel(include_physchem=False, drugbank_path=None)` is
constructed deliberately, not with ADMET-AI's own defaults — read
directly from `admet_model.py`'s `predict()`/`_add_drugbank_percentiles`
source, this skips ADMET-AI's own physicochemical-descriptor computation
and DrugBank-percentile ranking, neither of which Dock2MD needs, for
real per-compound compute savings on top of the batching itself.

**Rejected alternative.** Bundling ADMET-AI's weights into Dock2MD
itself, or building a bespoke `dock2md models install` downloader —
both rejected per DD-056A: ADMET-AI's own PyPI packaging already IS a
small (14 MB), versioned, weights-included artifact, so a custom
downloader would duplicate work for no benefit, and the real "bloat"
risk is the transitive `torch`/`chemprop` dependency chain, not the
weights, which the optional-extra boundary already isolates. A typed
`PredictionResult` dataclass in place of `predict_admet_batch`'s raw
`dict[str, float]` return — considered, deliberately deferred: the
function already returns every raw ADMET-AI column, not just BBB's, and
`admet_backend.py` carries zero endpoint-specific logic (only the data-
only `ADMET_ENDPOINT_COLUMNS` mapping), so a future checkpoint can
extend the exposed endpoint set without touching this module either
way; revisit only if a concrete ergonomic need appears. An "exactly one
of `probability_min`/`probability_max`" YAML rule for future liability
endpoints (hERG, confirmed by the same orientation evidence above to
need the OPPOSITE direction from BBB) — not adopted; the natural,
precedent-consistent generalization when that lands is
`endpoint_thresholds: dict[str, tuple[Optional[float], Optional[float]]]`,
mirroring `apply_property_filter`'s own `(min, max)` shape exactly,
documented at `apply_admet_filter` but not implemented in this
checkpoint (BBB is min-only, per DD-056B's frozen scope).

**Evidence.** `src/dock2md/admet_backend.py` (new); `src/dock2md/
exceptions.py` (`ADMETPredictionError`); `src/dock2md/ligand_preparer.py`
(`apply_admet_filter`); `src/dock2md/run_engine.py` (fail-fast check,
pipeline integration, reporting); `src/dock2md/run_manifest.py`
(`admet_prediction_rejected_compound_count`); `src/dock2md/utils.py`
(`RunConfig.admet_prediction_enabled`/`admet_endpoint_thresholds`);
`src/dock2md/workflow_config.py` (schema/validation); `src/dock2md/
templates/workflow_advanced.yaml`; `docs/USAGE.md`, `docs/INSTALL.md`
(the latter documents the empirically-confirmed, `pip install -e .
--dry-run`-verified risk that installing this extra without `--no-deps`
on the conda-forge path re-triggers the exact PLIP/Open-Babel PyPI-
shadowing problem `--no-deps` exists to prevent, plus `admet-ai`'s own
`rdkit>=2025.9.5` floor as a second, independent version of that same
risk); `tests/unit/test_admet_backend.py`, `test_admet_filter.py`,
`test_admet_prediction_pipeline.py` (65 tests, new), `test_workflow_
config.py` (+19 schema-validation tests), `test_analysis_workflow_
config.py` (top-level-key vocabulary guard updated, same precedent as
`property_filter`'s own addition). `tests/unit/` in full: 961 passed, 1
skipped (a real-inference smoke test, `pytest.importorskip`-guarded —
`admet-ai` could not be installed in this sandbox; a 526 MB `torch`
wheel download stalled repeatedly against this environment's network).
`tests/regression/`: 24 passed. Targeted real-Vina integration
(`test_run_engine.py`, `test_workflow_pipeline.py` — the files that
actually exercise this checkpoint's `run_engine.py` changes against a
real docking engine): 17 passed. Commit `fc57f87`.

**Consequence.** BBB permeability filtering is available today via
`admet_prediction.bbb` in any `dock2md run --config` workflow, requiring
only `pip install "dock2md[admet]"` (or the standalone `admet-ai`
install for conda-forge users, per `docs/INSTALL.md`) on top of an
otherwise-unchanged, still-lightweight default Dock2MD install.
`admet_backend.py`'s batched-call contract and `ADMET_ENDPOINT_COLUMNS`
mapping are already shaped for DD-056C/D/E to extend without backend
rework — only YAML schema, validation, and reporting-message text
change per future endpoint. Known limitations carried forward, not
resolved here: the remaining `tests/integration/` real-single-engine
files (`vina`/`smina`/`gnina`/`autodock4`/`rdock` runner tests, autobox
execution tests) were not re-run in this sandbox this checkpoint — one
of them (real GNINA CNN scoring, CPU-only, no GPU available here) ran
for 30+ minutes on a single 3-atom ligand without completing. This
checkpoint's diff has zero overlap with any `docking_runner.py`/
`vina_runner.py`/`gnina_runner.py`/etc. file, so regression risk is low,
but this is flagged as genuinely unverified, not quietly omitted. hERG/
Ames/DILI/CYP orientation (all expected to need `probability_max`, per
DD-056B's own BBB-orientation evidence) is unverified and explicitly
NOT assumed from this checkpoint's findings — each must be independently
confirmed against ADMET-AI's own source before its own future
checkpoint ships, not inferred from BBB's confirmed direction alone.

## DD-056C — [IMPLEMENTED] ADMET min/max filtering engine, HIA and hERG

**Status: IMPLEMENTED.** Generalizes DD-056B's min-only BBB filtering
into the full `probability_min`/`probability_max`/both engine the
DD-056A architecture always anticipated (its own frozen design note,
carried in `ligand_preparer.py` since DD-056B), and adds the first two
new endpoints: HIA (`probability_min`) and hERG (`probability_max` —
the first opposite-direction endpoint). `apply_admet_filter`'s
`endpoint_thresholds` becomes `dict[str, tuple[Optional[float],
Optional[float]]]`, mirroring `apply_property_filter`'s own `(min,
max)` shape and message format exactly ("is below the configured
minimum"/"exceeds the configured maximum") — no new validation
language invented, per DD-056C's own frozen decision to reuse
`property_filter`'s proven convention rather than an "exactly one of
min/max" rule.

`workflow_config.py` gained a shared `_validate_admet_endpoint_block()`
helper, validating `bbb`/`hia`/`herg` identically (at least one of
`probability_min`/`probability_max` required when enabled, `min` must
not exceed `max`) — a future endpoint (DD-056D) is one
`_ADMET_ENDPOINT_NAMES` tuple entry plus one `ADMET_ENDPOINT_COLUMNS`
mapping, never new validation logic. The top-level "which endpoint is
required" rule generalized correctly, closing a real gap along the
way: `admet_prediction.enabled: true` now requires "at least one of
bbb/hia/herg enabled" rather than "bbb specifically" (which only ever
held because bbb was the sole possible endpoint in DD-056B) —
`admet_prediction: {enabled: true, bbb: {enabled: false}}` now
correctly rejects as a real misconfiguration (same spirit as
`property_filter`'s own non-empty-descriptors rule) instead of
silently succeeding as a no-op, while an existing bbb-only YAML
validates identically to before (explicit regression test).

**Decision.** HIA's orientation (`probability_min` — higher predicted
probability is desirable, better absorption) rests on the near-
universal literature convention for this exact named Hou et al.
dataset, not an explicit TDC page statement — flagged as high-
confidence-by-convention, distinct from hERG's orientation, which is
independently source-confirmed the same way BBB's was: ADMET-AI's own
`plot.py` inverts `hERG` identically to `BBB_Martins`/`ClinTox` when
building its "safe" radar metrics, only consistent if raw `hERG` means
"higher = more channel-blocking, a liability" — confirming
`probability_max` (reject above threshold) as the correct direction,
and confirming DD-056B's own prediction that an opposite-direction
endpoint would eventually need this generalization. A post-
implementation audit (before commit, per the user's own request) added
two further guarantees, both verified with dedicated tests rather than
asserted: multi-endpoint evaluation order is deterministic — fixed by
`_ADMET_ENDPOINT_NAMES`'s tuple order, never by YAML document key order
or Python dict hashing (proven with a YAML that declares `herg` before
`bbb` and confirms `bbb`'s violation is still reported first) — and
every `probability_min`/`probability_max` boundary comparison is
inclusive with no floating-point surprises (`prediction == min`,
`prediction == max`, and `prediction == min == max` all pass, tested
with the literal value 0.70 specifically, not just a generic boundary).

**Rejected alternative.** An "exactly one of `probability_min`/
`probability_max`" YAML rule — rejected per DD-056A/DD-056B's own
frozen decision; every endpoint accepts both simultaneously (an
inclusive-range reject), identical to `property_filter`'s descriptor
blocks, so users learn one filtering language across the whole
project. Silently raising a raw `KeyError` if a future admet-ai release
renames a column (e.g. `HIA_Hou` -> `HIA`) — rejected once flagged in
review; `apply_admet_filter` now checks every configured endpoint's
column against a real sample prediction before the per-candidate loop
and raises `ADMETPredictionError` naming the endpoint and expected
column instead.

**Evidence.** `src/dock2md/admet_backend.py` (`ADMET_ENDPOINT_COLUMNS`
+`hia`/`herg`, orientation comments); `src/dock2md/ligand_preparer.py`
(`apply_admet_filter` min/max generalization, missing-column guard);
`src/dock2md/workflow_config.py` (`_validate_admet_endpoint_block`,
`_ADMET_ENDPOINT_NAMES`, generalized top-level rule); `src/dock2md/
utils.py`; `src/dock2md/templates/workflow_advanced.yaml`; `docs/
USAGE.md` (also reworded threshold-example language per review: "Dock2MD
does not recommend universal ADMET probability cutoffs. Appropriate
thresholds depend on the screening objective and model calibration.");
`tests/unit/test_admet_backend.py`, `test_admet_filter.py`,
`test_admet_prediction_pipeline.py`, `test_workflow_config.py` (65
tests across the four files, net growth from DD-056B's 27, including
the boundary-audit, missing-column, and deterministic-order tests
added during the pre-commit review pass). `tests/unit/` in full: 984
passed, 1 skipped (real-inference smoke test, `pytest.importorskip`-
guarded — `admet-ai` still not installed in this sandbox).
`tests/regression/`: 24 passed. Targeted real-Vina integration
(`test_run_engine.py`, `test_workflow_pipeline.py`): 17 passed. Same
known limitation as DD-056B: the remaining `tests/integration/`
real-single-engine files were not re-run this session (pre-existing
sandbox performance constraint; zero diff overlap with any docking-
engine execution code). Commit `6754376`.

**Consequence.** `admet_prediction` now supports `bbb`, `hia`, and
`herg`, with the filtering engine itself considered complete and
proven in both directions — DD-056D (P-gp inhibition + all five CYP
isoforms) and DD-056E (Ames + DILI) are expected to be close to
mechanical: new `_ADMET_ENDPOINT_NAMES`/`ADMET_ENDPOINT_COLUMNS`
entries, YAML/docs/tests, no engine work. CYP1A2/2C19/2C9/2D6
inhibition orientation remains inferred (not independently TDC-page-
confirmed) from CYP3A4's explicitly-confirmed direction via same-
source/same-assay extrapolation (Veith et al.) — still not verified
per-isoform as of this checkpoint. P-gp inhibition direction IS
explicitly TDC-page-confirmed already (DD-056C's own endpoint-semantics
audit). Ames/DILI orientation is explicitly TDC-page-confirmed
(`AMES`: "predict whether it is mutagenic (1) or not mutagenic (0)";
`DILI`: "predict whether it can cause liver injury (1) or not (0)") —
both `probability_max`, not yet implemented.

## DD-056D — [IMPLEMENTED] P-gp inhibition and CYP450 isoform endpoints

**Status: IMPLEMENTED.** Exposes the six remaining pharmacokinetic/
drug-drug-interaction endpoints DD-056A's audit identified:
`pgp_inhibition`, `cyp1a2`, `cyp2c19`, `cyp2c9`, `cyp2d6`, `cyp3a4` —
all `probability_max` (inhibition/liability probabilities, higher
undesirable). This checkpoint confirms DD-056C's own prediction in
full: exposing a new endpoint really is mechanical once the min/max
engine exists. **Zero changes** to `ligand_preparer.py`, `run_engine.py`,
`run_manifest.py`, or `utils.py` — only `admet_backend.py`'s
`ADMET_ENDPOINT_COLUMNS` mapping and `workflow_config.py`'s
`_ADMET_ENDPOINT_NAMES`/`_ADMET_PREDICTION_KEYS` sets were touched. The
shared `_validate_admet_endpoint_block()` validator and
`apply_admet_filter()`'s generic per-endpoint loop needed no changes at
all — 8 files changed total (down from DD-056C's 10), matching the
"pure endpoint mapping + schema + validation + docs + tests, no
backend/filtering/reporting/manifest work" scope the checkpoint was
given.

**Decision.** Column names (`Pgp_Broccatelli`, `CYP1A2_Veith`,
`CYP2C19_Veith`, `CYP2C9_Veith`, `CYP2D6_Veith`, `CYP3A4_Veith`)
confirmed against `admet-ai`'s bundled `admet.csv`, then independently
cross-checked a second way during a post-implementation audit: the
exact same names appear in `admet_ai/resources/data/drugbank_approved.csv`
(ADMET-AI's own precomputed predictions for the DrugBank set, generated
by its own `predict()` pipeline) — stronger evidence that these are
real predict()-time column names, not just registered metadata task
IDs. `pgp_inhibition` and `cyp3a4` orientation are TDC-page-confirmed
directly (Pgp: "inhibitors of Pgp can be used to overcome multidrug
resistance"; CYP3A4: inhibiting it "would mean poor metabolism to this
drug and other drugs"). `cyp1a2`/`cyp2c19`/`cyp2c9`/`cyp2d6` follow the
same Veith et al. CYP inhibition assay family as `cyp3a4` (one unified
screening campaign across all five isoforms), applied consistently —
flagged in code comments as the evidence tier that differs from
`cyp3a4`'s own direct page confirmation, not silently presented as
equally certain.

A post-implementation, pre-commit review pass (two rounds) added
several permanent guarantees rather than one-time manual checks: a
`pytest.importorskip`-guarded regression test
(`test_real_predict_output_contains_every_configured_column`) asserting
a real `predict()` call's output contains every configured
`ADMET_ENDPOINT_COLUMNS` value — this will run for real in any
environment with the extra installed, locking backend compatibility
permanently rather than trusting the metadata-table cross-check alone;
missing-column test coverage extended to `pgp_inhibition` specifically
(a different TDC dataset family than the CYP_Veith tasks `cyp3a4`
already covered); an explicit "DD-056E extends this mapping with
ames/dili" comment at the extension point; and a live trace (not just
a passing test) confirming all nine endpoints propagate as the exact
SAME dict object through `WorkflowConfig` → `RunConfig` →
`effective_configuration` — no copy/drift possible between them.

**Rejected alternative.** None — this checkpoint's own explicit
constraints (no backend redesign, no new filtering logic, no reporting
or manifest changes, no convenience aliases, no `any_cyp_inhibition`)
were all satisfied without needing to reconsider any of them; there was
no design decision left to make.

**Evidence.** `src/dock2md/admet_backend.py` (`ADMET_ENDPOINT_COLUMNS`
+6, orientation/extension-point comments); `src/dock2md/workflow_config.py`
(`_ADMET_PREDICTION_KEYS`/`_ADMET_ENDPOINT_NAMES` +6, zero new
validation code); `src/dock2md/templates/workflow_advanced.yaml`
(category-grouped: CNS/drug transporter/CYP450/cardiotoxicity — pure
formatting, no schema change); `docs/USAGE.md` (endpoint-purpose table,
orientation rationale reworded per review to lead with "orientation
follows the Veith CYP inhibition assay family used by ADMET-AI, applied
consistently," evidence-tier detail kept in code comments);
`tests/unit/test_admet_backend.py`, `test_admet_filter.py`,
`test_admet_prediction_pipeline.py`, `test_workflow_config.py`
(parametrized over the five CYP isoforms rather than five duplicated
bodies, per the "don't duplicate validator logic" principle extended to
tests; schema validation, endpoint mapping, filtering, pipeline,
reporting, 9-endpoint AND-combine, deterministic order re-verified with
a PK endpoint declared out of YAML order, missing-column protection for
two distinct dataset families). `tests/unit/` in full: 1021 passed
(up from 984), 2 skipped (both real-inference tests,
`pytest.importorskip`-guarded — `admet-ai` still not installed in this
sandbox). `tests/regression/`: 24 passed. Same known limitation as
every prior DD-056 checkpoint: the remaining `tests/integration/`
real-single-engine files were not re-run this session (pre-existing
sandbox performance constraint; zero diff overlap with any
docking-engine execution code, unchanged since DD-056C). Commit
`f60a146`.

**Consequence.** `admet_prediction` now supports nine endpoints across
three scientific categories (CNS: `bbb`/`hia`; drug transporter/CYP450
metabolism: `pgp_inhibition`/`cyp1a2`/`cyp2c19`/`cyp2c9`/`cyp2d6`/
`cyp3a4`; cardiotoxicity: `herg`) with the filtering engine fully
proven across every combination exercised so far. DD-056E (Ames + DILI,
both `probability_max`, both TDC-page-confirmed already per DD-056C's
own audit) is expected to be the smallest remaining checkpoint — two
endpoints, same mechanical pattern, no new evidence-tier caveats to
carry forward since both are directly confirmed. A repo-wide check for
leftover `pgp_inhibitor` (the retired pre-DD-056C name) found none;
one pre-existing informal `pgp` shorthand in DD-056B's own already-
committed historical text was found and deliberately left unedited,
per this project's own established norm of never rewriting a prior
entry's text (DD-051's own precedent: "DD-049/DD-050's own text is left
as written").

## DD-056E — [IMPLEMENTED] Ames and DILI, completing the ADMET v1 endpoint set

**Status: IMPLEMENTED.** Adds the final two toxicity endpoints —
`ames`, `dili` — completing DD-056A's original 11-endpoint architecture-
audit scope in full: BBB, HIA, hERG, P-gp inhibition, all five CYP450
isoform inhibitions, Ames, DILI. Both new endpoints use `probability_max`
and are directly TDC-page-confirmed, not inferred — no evidence-tier
caveat to carry forward, unlike CYP1A2/2C19/2C9/2D6's same-family
extrapolation from `cyp3a4`. Confirms DD-056D's own pattern held for a
second, final round: only `admet_backend.py`'s column mapping and
`workflow_config.py`'s endpoint name/key sets were touched; zero changes
to `ligand_preparer.py`, `run_engine.py`, or `utils.py`. `run_manifest.py`
shows a diff only because of a comment correction (see below) — no field
or logic changed.

**Decision.** Column names (`AMES`, `DILI`) confirmed the same two-source
way DD-056D established: directly against `admet-ai`'s `admet.csv`, and
independently cross-checked against `drugbank_approved.csv`. Orientation
for both confirmed directly from TDC's own dataset page text: AMES —
"predict whether it is mutagenic (1) or not mutagenic (0)"; DILI —
"predict whether it can cause liver injury (1) or not (0)". This
checkpoint's own explicit scope excluded a combined/aggregate toxicity
score, OR logic across toxicity endpoints, weighted scoring, report-only
mode, and CSV prediction export — each reserved for its own future DD if
ever pursued at all, never folded in "while already touching the file."
Locked in with a test confirming `toxicity_score`/`any_cyp_inhibition`/
`pgp_substrate`/the retired `pgp_inhibitor` are all still hard "Unknown
key" errors.

While updating documentation, three genuinely stale references were
found and fixed rather than deferred to the planned cross-cutting audit,
since they were cheap and already found during the mechanical pass:
`docs/INSTALL.md` and `docs/USAGE.md`'s top-of-file capability table
both still said "BBB only" (never updated across DD-056C/DD-056D); a
`run_manifest.py` field comment said the same (comment-only fix, no
field or logic touched). `DESIGN_DECISIONS.md`'s own DD-056B/DD-056C/
DD-056D entries are deliberately left unedited, consistent with this
project's established norm — DD-056D's "nine endpoints" text was
accurate when written and remains historical record, not something this
entry corrects in place.

**Rejected alternative.** None — identical to DD-056D, every explicit
constraint this checkpoint was given (no backend redesign, no new
filtering logic, no reporting/manifest changes beyond a comment, no
convenience aliases) was satisfied without needing to reconsider any of
them.

**Evidence.** `src/dock2md/admet_backend.py` (`ADMET_ENDPOINT_COLUMNS`
+2, orientation comments); `src/dock2md/workflow_config.py`
(`_ADMET_PREDICTION_KEYS`/`_ADMET_ENDPOINT_NAMES` +2, zero new
validation code); `src/dock2md/templates/workflow_advanced.yaml`,
`docs/USAGE.md`, `docs/INSTALL.md` (toxicity section added; stale
"BBB only" text corrected); `src/dock2md/run_manifest.py` (comment
only); `tests/unit/test_admet_backend.py`, `test_admet_filter.py`,
`test_admet_prediction_pipeline.py`, `test_workflow_config.py`
(endpoint mapping, schema validation, `probability_max` filtering,
pipeline integration, missing-column coverage for both endpoints
separately, 11-endpoint coexistence at both the schema and real-pipeline
level, backward compatibility). Final pre-commit verification (7 points,
each confirmed with direct evidence, not re-assertion): all 11 endpoints
traced live as the literal same dict object through `WorkflowConfig` →
`RunConfig` → `effective_configuration`; zero endpoint-specific branches
anywhere in the filtering engine (grep-confirmed — the only endpoint-
specific knowledge in the entire module is `ADMET_ENDPOINT_COLUMNS`);
zero leftover legacy naming repo-wide (`pgp_inhibitor`, bare `pgp`,
`toxicity_score`, `any_cyp_inhibition` only ever appear as deliberate
rejection-test strings); `bbb`+`hia` and `bbb`+`cyp3a4` combinations
(not covered by an existing named test) verified live for both reject
and pass paths; full backward compatibility re-confirmed for
BBB-only/HIA-only/hERG-only/the complete 11-endpoint configuration.
`tests/unit/` in full: 1037 passed (up from 1021), 2 skipped (both
real-inference tests, `pytest.importorskip`-guarded — `admet-ai` still
not installed in this sandbox). `tests/regression/`: 24 passed. Targeted
real-Vina integration (`test_run_engine.py`, `test_workflow_pipeline.py`):
17 passed. Same known limitation as every prior DD-056 checkpoint: the
remaining `tests/integration/` real-single-engine files were not re-run
this session (pre-existing sandbox performance constraint; zero diff
overlap with any docking-engine execution code). Commit `07bdc0c`.

**Consequence.** The ADMET module's endpoint-implementation phase is
complete: all 11 endpoints from DD-056A's original scope are
implemented, validated, filtered on, and reported identically through
one proven generic engine. No further ADMET endpoint checkpoints are
planned. The next step is a cross-cutting, whole-module usability audit
(installation flow, optional-dependency behavior, documentation
completeness, YAML usability, CLI UX, pipeline ordering, reporting,
manifest, failure modes, performance, reproducibility, backward
compatibility — treating the module as one finished product, not seven-
plus independent endpoints) before the module is considered v1
feature-complete. Explicitly deferred past that point, not designed:
prediction CSV export / report-only mode, confidence-calibration
guidance, P-gp substrate (no model currently exists for it), and any
ADMET endpoints beyond this 11-endpoint v1 scope.

## DD-056F — [IMPLEMENTED] Cross-cutting ADMET module audit — ADMET v1 complete

**Status: IMPLEMENTED.** Not an implementation checkpoint — a whole-
module usability audit, treating the ADMET subsystem (all 11 endpoints,
DD-056B through DD-056E) as one finished product rather than eleven
independent correctness checks. Explicit ground rules: no new
capabilities, no architecture changes, no endpoint expansion; fix only
genuine usability/consistency/robustness/documentation issues actually
found, each with concrete justification. Confirmed via `git diff
--stat`: zero touches to `run_engine.py`, `run_manifest.py`, or
`workflow_config.py`'s validation logic — the architecture and engine
DD-056C generalized held completely.

**Decision.** Seven real issues found and fixed: a stale test count in
`docs/INSTALL.md` (claimed 118, real collected count is 1181); the
`DependencyMissingError` message unconditionally suggesting `pip
install "dock2md[admet]"`, which is unsafe for anyone on this project's
own documented conda-forge `--no-deps` path (can silently corrupt
`openbabel`) — the caveat now lives in the runtime message itself, not
only in documentation a user might not read before copy-pasting from an
error; `bbb.enabled: true` in the workflow template and `USAGE.md`'s
example, a DD-056B leftover inconsistent with every other endpoint and
with the section's own master switch (verified against this template's
own established convention — `score_gate`/`eligibility`/`ranking` demo
fully "on," `property_filter`/`flexible_docking` demo fully "off" —
before concluding this was a genuine inconsistency, not a style
choice); asymmetric DD-checkpoint tagging across the template's
category-group comments; `ADMETPredictionError`'s missing-column guard
having no `fix_suggestion`, unlike `DependencyMissingError`'s own
pattern; and `USAGE.md`'s "Reporting" paragraph still saying "configured
minimum" only, never updated when `probability_max` shipped in
DD-056C.

Three further findings were considered and deliberately left unchanged,
reasoning recorded rather than silently skipped: `run_manifest.json`'s
`admet_endpoint_thresholds` serializes as bare `[min, max]` arrays with
no field labels — but `property_filter_thresholds` (DD-055A) already
uses the identical shape, so fixing only the ADMET side would introduce
a *new* inconsistency, not resolve one, directly contradicting
DD-056C's own explicit principle of reusing `property_filter`'s
convention rather than inventing a new one; any fix here belongs to a
project-wide manifest-format decision, not this audit's ADMET-only
scope. The openbabel-shadowing caveat is independently worded in both
`INSTALL.md` and `USAGE.md` — currently consistent, not contradictory,
and intentional redundancy for a high-consequence warning a user might
encounter from either document. `dock2md init`'s scaffolded README
never names ADMET — checked against precedent (it doesn't name
`property_filter`/`flexible_docking`/`eligibility`/`ranking` either),
consistent with that document's own deliberately minimal scope.

**Rejected alternative.** None beyond the three considered-and-kept
items above — this checkpoint's own ground rules (no architecture
changes, no new capabilities) left no design decision to make beyond
which findings were real versus cosmetic-but-consistent-with-precedent.

**Evidence.** `docs/INSTALL.md`, `docs/USAGE.md`, `src/dock2md/
admet_backend.py`, `src/dock2md/ligand_preparer.py`, `src/dock2md/
templates/workflow_advanced.yaml` (all six prose/wording/consistency
fixes); `tests/unit/test_admet_backend.py`, `test_admet_filter.py` (2
new regression tests for the two behavioral fixes — the conda-caveat
wording and the fix_suggestion text; the four prose-only fixes needed
no new tests). Verification performed live, not by re-assertion: real
dependency-missing and missing-column errors triggered and read in
full; real malformed-YAML cases (non-mapping section, wrong types, bad
enum) confirmed to raise clean `WorkflowConfigError`s, never a raw
traceback; an empty ligand library with `admet_prediction` enabled
confirmed to complete gracefully; all 11 endpoints present-but-disabled
confirmed to raise the "no endpoint enabled" error with the full valid-
key list shown; a realistic typo (`cyp3a` for `cyp3a4`) confirmed to
produce an "Unknown key" error listing every valid option, not a
confusing message. `tests/unit/` in full: 1039 passed (up from 1037), 2
skipped (real-inference tests, `admet-ai` still not installed in this
sandbox — unchanged limitation, not addressed by this audit).
`tests/regression/`: 24 passed. Commit `c648e53`.

**Consequence.** The ADMET module's endpoint-implementation AND
usability-polish phases are both complete. **ADMET v1 is
production-ready**: 11 endpoints (BBB, HIA, hERG, P-gp inhibition, all
five CYP450 isoform inhibitions, Ames, DILI), one fully generic
filtering engine, consistent terminology and documentation across every
active surface, graceful and actionable failure modes verified for
every edge case tested. No further ADMET feature development is
planned — the module is frozen except for genuinely new capabilities
explicitly requested in the future (P-gp substrate if a model ever
becomes available, additional endpoints, report-only mode, prediction
CSV export, confidence-calibration guidance), never for incremental
polishing. The DD-056 series (A through F) — research, architecture,
backend integration, engine generalization, two rounds of mechanical
endpoint exposure, and a final whole-module audit — is now closed.

## DD-057 — [IMPLEMENTED] Documentation & Engineering Roadmap Refresh

**Status: IMPLEMENTED (2026-07-18).** Queued behind real feature work
as this entry originally specified, and picked up only once that work
(DD-058 through DD-070, plus this session's own hardening pass) had
compounded the original staleness far beyond what it already was at
recording time. Triggered by the project owner explicitly, in the same
session as a pre-v1.0 readiness review (README/USAGE.md/RunManifest
accuracy audits, three commits closing real gaps) that surfaced
`docs/ENGINEERING_ROADMAP.md` itself as "the most out-of-date artifact
found" — two of its three "Must fix" technical-debt items (no parallel
execution, README staleness) were already resolved and undocumented as
such, exactly the failure mode this entry's own Rejected Alternative
warned about (a document that looks current but silently isn't).

**Decision.** `docs/ENGINEERING_ROADMAP.md` (untracked as of this
entry — never committed to the repository) is a substantial strategic
document — product positioning, differentiation, a v0.5/v0.6/v1.0
milestone roadmap, explicit non-goals, open owner decisions, and a
technical-debt triage — but it is a frozen snapshot from `main@05cce3c`
("post DD-048–DD-051"), predating DD-052 (the YAML configuration
architecture), the entire DD-054 series (flexible docking,
receptor-embedded autobox), DD-055/DD-055A (property filtering), and
the complete DD-056 series A–F (the ADMET module, now v1-complete).
Its own cited facts (51 DDs, 174 EV entries, 736 tests) are all stale
by a wide margin. DD-057's scope, when actually implemented, is a
**comprehensive refresh** — re-examining and rewriting section 2
("Current architecture") to include DD-052/054/055/056 as shipped
subsystems, section 3 ("Product position") to check whether
differentiation claims still hold now that property filtering and
ADMET prediction exist, section 5 ("Roadmap") to reconcile v0.5/v0.6/
v1.0 milestones against what has actually shipped since (property
filtering and flexible docking were not on this roadmap at all, yet
both are done), and section 8 ("Technical debt") to re-triage given
the current state — not a bolt-on addendum listing what changed since.

**Rejected alternative.** A quick "Completed since this snapshot" note
appended to the existing document without touching the stale sections
underneath it — rejected when raised during the DD-056F closeout
discussion: leaves the product-positioning, milestone, and technical-
debt sections silently inaccurate underneath a patch, which is worse
than visibly stale, since a reader would reasonably assume an
addended document is otherwise current.

**Evidence.** A direct, fresh read of `docs/ENGINEERING_ROADMAP.md` in
full, cross-checked against real, current counts rather than trusting
either the document's own stale figures or this session's memory of
earlier ones: 102 real `## DD-` entries in this file (not 51), 223
unique `EV-*` identifiers in `docs/EVIDENCE_LEDGER.md` (not 174), 1552
tests collected (not 736, and not the 1181 cited when this entry was
first recorded). Every "deferred by design" claim added to the
refreshed roadmap was verified against a real, quoted DD citation
before being written down (a genuine architectural freeze), not
inferred from a feature's mere absence from the codebase — several
candidates (an OpenMM backend, batch MD orchestration) were found to
have no such citation and were classified "not yet decided" instead,
exactly the distinction DD-063A/DD-063B's own authority-attribution
discipline would demand applied to this roadmap document too.

**Consequence.** All four sections this entry scoped for a
comprehensive (not bolt-on) rewrite -- section 2 ("Current
architecture"), section 3 ("Product position"), section 5 ("Roadmap"),
and section 8 ("Technical debt") -- were rewritten in place, along with
section 1's stale counts/claims, two of section 7's seven "Open owner
decisions" that DD-058D/DD-058E had already answered, and section 9's
closing assessment (no longer "scale is the one reason not to choose
Dock2MD" now that DD-058's series closed that gap; MD automation is a
second real pillar, not a future promise). Section 5 no longer
duplicates `docs/V1_RELEASE_CRITERIA.md`'s own near-term checklist --
it now points to that document as the authoritative v1.0 list and
scopes itself to what comes after. The real, newly-surfaced gaps this
refresh found while re-triaging section 8 (no MD execution timeout, no
batch MD orchestration, solvation parameters fully hardcoded, zero
`EVIDENCE_LEDGER.md` EV-entries for the entire MD subsystem, two
independently-maintained MD/docking config-validator vocabularies) are
recorded there, not invented for this entry -- each traces to this
session's own audit or `EVIDENCE_LEDGER.md`'s own text.

## DD-058A — [PLANNED / NOT IMPLEMENTED] Large-scale workflow audit — pain points at 10,000–1,000,000 compound scale

**Status: RESEARCH-ONLY AUDIT — no code changes, no files modified.**
Following DD-056F's closure of the ADMET module, the project owner
named "docking workflow" as the first of five post-ADMET priorities,
then sharpened it to a specific question before any work started:
where are the remaining pain points running 10,000 to 1,000,000
compounds through Dock2MD end-to-end, and which of them block a
confident v1.0 release versus being deferrable polish? Scoped
deliberately broader than docking mechanics alone — checkpoint/resume,
very large library handling, workspace management, reproducibility,
failure recovery, throughput/performance, and HPC scheduling — since
all seven bear directly on whether a 1M-compound run is something a
user can actually trust and recover from, not just something that
eventually finishes.

**Decision.** Direct audit of `src/dock2md/run_engine.py`,
`ligand_preparer.py`, `run_manifest.py`, `interactions_engine.py`,
`fingerprint_engine.py`, and the five docking-engine adapters
(`vina_runner.py`, `smina_runner.py`, `gnina_runner.py`,
`rdock_runner.py`, `autodock4_runner.py`) against each of the seven
areas, findings classified P0 (blocks confident 10k–1M-scale use,
required before v1.0), P1 (real improvement, release can proceed
without it), or P2 (defer to v1.1+):

- **P0 — No subprocess timeout on any docking-engine call.** None of
  the five runner adapters pass `timeout=` to `subprocess.run` (e.g.
  `vina_runner.py:122`). A single hung docking process on a
  pathological ligand/receptor combination blocks the entire batch
  indefinitely with no detection or recovery — the failure-isolation
  machinery below (item 5) never even gets a chance to run.
- **P0 — Zero parallelism anywhere in the codebase.** Confirmed by
  grep: no `multiprocessing`, `concurrent.futures`, `joblib`, thread
  pool, or `--jobs`/`--workers` flag anywhere in `src/dock2md/`. Every
  candidate is processed fully sequentially in
  `RunEngine.run()`'s single `for` loop (`run_engine.py:301-451`,
  per-candidate work at 432-438). At a conservative 10-30s/compound,
  1,000,000 compounds is 115-350 CPU-days with no speedup available —
  the dominant scale bottleneck by a wide margin.
- **P0 — No checkpoint/resume.** `RunEngine.run()` discovers all
  candidates once and iterates them in-process with no persisted
  completion state; nothing in `cli.py`, `workflow_config.py`, or
  `utils.py` references "resume" or "checkpoint". Killing a
  1,000,000-compound run at compound 900,000 means starting over from
  zero on restart. (`InteractionDatasetWriter` does write completed
  rows incrementally, so results aren't lost — but nothing reads that
  file back to skip already-done identifiers.)
- **P1 — `--keep-prepared-inputs`/`--keep-raw-docking-output` create
  one unsharded directory per compound.** `_preserve()`
  (`run_engine.py:856-866`) writes one destination subdirectory per
  identifier with no hashed/sharded prefixing; at 1M compounds this
  risks inode exhaustion and unusable directory listings on most
  filesystems. The default (no retention flags) is unaffected — each
  candidate's `tempfile.mkdtemp` workspace is cleaned up in a `finally`
  block immediately after processing (lines 561-565).
- **P1 — `RunManifest.dock2md_version` is a real schema field that is
  never populated.** None of its three construction sites
  (`run_engine.py:837`, `interactions_engine.py:289`,
  `fingerprint_engine.py:315`) pass `dock2md_version=`; `_drop_none`
  silently omits it from every manifest ever written. A run
  reproduced months later has no record of which Dock2MD version
  produced the original results — a real reproducibility gap in an
  otherwise solid provenance system (seeds, effective configuration,
  and box provenance are all captured correctly).
- **P1 — Full in-memory candidate list, untested at 1M scale.** All
  five library loaders (`ligand_preparer.py:292-540`) materialize a
  complete `list[LigandCandidate]` up front rather than streaming.
  Likely tolerable — `LigandCandidate` is lightweight metadata, and 3D
  conformer generation is already lazy per-candidate inside the loop
  (line 469), so memory doesn't scale with 3D structures — but never
  verified at real 1M scale.
- **P2 — No HPC/SLURM/job-array scheduling.** Reasonably deferred: with
  zero in-process parallelism (P0 above) still unaddressed, adding
  cluster scheduling on top would just distribute the same
  single-threaded bottleneck rather than fix it.

Failure recovery (item 5 of the original seven areas) was audited and
found **already solid, no gap**: every pipeline stage in
`_process_one_candidate` is individually try/excepted, one compound's
failure never aborts the batch, and every failure is logged to the
summary CSV with stage and exception message — matching the documented
`EV-FAIL-001`/`EV-FAIL-002` invariants.

**Rejected alternative.** Framing this narrowly as a "docking
workflow" checkpoint (docking mechanics only) — rejected by the
project owner explicitly, in favor of the broader end-to-end framing
above, since checkpoint/resume, reproducibility, and workspace
management are just as load-bearing for a trustworthy 1M-compound run
as docking throughput itself.

**Evidence.** Direct code audit only — no tests added or run under
this entry, consistent with its research-only status. Findings above
are traceable to specific `file:line` locations, not estimated.

**Consequence.** Proposes the following implementation checkpoints,
sequenced by dependency rather than by priority number alone. Revised
once by the project owner after reviewing this entry (2026-07-14) —
splitting parallel execution into a dedicated architecture checkpoint
before implementation (mirroring DD-054/DD-056's own discipline), and
explicitly decoupling checkpoint/resume from a hard *architectural*
dependency on parallel execution (it must be designed to work in both
sequential and parallel modes; it is only sequenced after parallel
execution as a practical/integration convenience, not because resume
semantics require the parallel engine to exist first):

- **DD-058B — Subprocess timeout + hang isolation.** Add a
  configurable per-compound docking timeout to all five runner
  adapters; a timeout becomes an ordinary `docking_execution` failure
  reusing the existing per-compound failure-isolation path, not a
  batch-level hang. Self-contained, low-risk, sequenced first since it
  is independent of everything else below.
- **DD-058C — Parallel execution architecture.** Research/design-only
  checkpoint, no implementation: process pool vs. thread pool choice,
  ordering guarantees, deterministic ranking under concurrent
  completion, logging, progress reporting, writer synchronization
  (`InteractionDatasetWriter` and the in-place funnel-count mutation,
  e.g. `self._funnel.selected_compound_count += 1`, both currently
  assume single-threaded sequential execution), temporary-workspace
  ownership under concurrent workers, and reproducibility guarantees
  under non-deterministic completion order. Ends with a frozen design,
  not code — mirrors DD-054A/DD-056A's own architecture-freeze-first
  pattern.
- **DD-058D — Parallel execution implementation.** Implements
  DD-058C's frozen design: worker-based parallelism (likely
  `concurrent.futures.ProcessPoolExecutor`, since docking work is
  CPU-bound via subprocess) across the per-compound loop in
  `RunEngine`/`InteractionsEngine`/`FingerprintEngine`, with a
  `--jobs`/`workers:` YAML knob.
- **DD-058E — Checkpoint/resume.** Designed to work in both sequential
  and parallel execution modes (not parallel-only). Sequenced after
  DD-058D for practical integration convenience — easier to build
  against a stable, already-shipped execution model — not because the
  resume mechanism is architecturally coupled to parallelism. Persist
  a lightweight per-compound completion ledger (plausibly reusing the
  summary CSV's existing identifiers as the source of truth) and add a
  `--resume` flag that skips already-recorded identifiers on restart.
- **DD-058F — Provenance/workspace hardening (mechanical).** Two
  small, independent fixes: populate `dock2md_version` at all three
  `RunManifest(...)` construction sites, and shard `--keep-*` output
  directories (e.g. a two-level hash prefix) once compound count
  crosses a configurable threshold, or at minimum document the
  unsharded-directory risk. Low-risk, can land independently of the
  rest of the series.
- **DD-058G — Whole-subsystem scale audit (closing checkpoint).** Once
  B–F land, validate against a real large-library end-to-end run
  (stress tests, interruption tests, resume tests, failure recovery,
  a million-compound simulation if not an actual million-compound run)
  that the fixes hold up under actual load — same shape as DD-056F's
  closing usability audit for ADMET.

**Separately, DD-059A — Interaction/fingerprint correctness audit
(research-only)** is proposed as a sibling series, not part of DD-058:
the project owner assessed that ranking depends on fingerprint/PLIP
correctness, which has never had a dedicated audit, and elected to
require this before v1.0 even though MD automation (never
independently audited either) was explicitly *not* required for v1.0 —
Dock2MD's core value chain (library → docking → filtering → ranking →
export) does not depend on MD, which remains downstream/optional, so
MD-automation audit is recommended for v1.1 rather than required for
v1.0 absent a real correctness problem surfacing first. DD-059A's
scope: PLIP edge cases, fingerprint determinism, retention, similarity,
and ranking integration — concluding "no changes needed" is an
explicitly acceptable outcome, same as DD-056F's own three
considered-and-kept findings.

No implementation has occurred under this entry. This audit — as
revised above — is the evidence base for `docs/V1_RELEASE_CRITERIA.md`.

## DD-058B — [IMPLEMENTED] Subprocess timeout + hang isolation for all five docking-engine runners

**Status: IMPLEMENTED.** First implementation checkpoint in the
DD-058 large-scale-workflow series (DD-058A's P0 finding #1). Adds a
configurable, engine-agnostic per-compound docking timeout so a single
hung `vina`/`smina`/`gnina`/`autodock4`/`rdock` subprocess becomes an
ordinary per-compound `docking_execution` failure — reusing
`RunEngine`'s existing failure-isolation path (`run_engine.py:480-484`,
unchanged) — instead of blocking an entire large-library run
indefinitely.

**Decision.** `timeout: Optional[float] = None` added to all five
`DockingRunner` constructors (`VinaRunner`, `SminaRunner`,
`GninaRunner`, `RDockRunner`, `AutoDock4Runner`) via `get_docking_runner`'s
existing generic `**kwargs` passthrough (`docking_runner.py:447-469`,
unmodified) — no protocol change needed, matching every other
per-engine tuning knob's existing wiring convention
(`exhaustiveness`/`n_runs`/`ga_run` etc.). Each runner's `execute()`
now passes `timeout=self.timeout` to its own `subprocess.run(...)`
call and catches `subprocess.TimeoutExpired`, re-raising as
`DockingRunnerError` with a message naming the ligand and the
configured timeout. Default is `None` (no timeout, byte-identical
behavior to before this checkpoint) — an explicitly opt-in capability,
matching this project's own established convention for new knobs
(flexible_docking, every ADMET endpoint, property_filter all default
disabled/unset rather than silently changing existing-workflow
behavior).

Scoped to `execute()` only — the per-compound docking subprocess call
identified as the P0 risk — not `prepare_receptor()`'s own subprocess
calls (Open Babel conversion, `rbcavity`/`rbdock` dry-run validation,
`autogrid4`/`mk_prepare_receptor.py`), which run once per batch, not
once per compound, and are a materially smaller hang risk at scale;
timeout coverage for receptor preparation is deliberately left for a
future checkpoint if it ever proves necessary, not silently assumed
unneeded forever.

YAML exposure: new `docking.timeout` key (seconds), valid for every
engine alike (`_ENGINE_RUNNER_OPTIONS`, `workflow_config.py`) — unlike
the engine-specific tuning knobs, which are hard-rejected under the
wrong engine, `timeout` is accepted identically across all five since
a hang is an engine-agnostic risk, not an engine-specific concept.
Validated with the same `_require_number` strictness already used for
box/threshold values (not the unvalidated raw-passthrough convention
`exhaustiveness`/`n_runs`/`ga_run` use) — a deliberate departure,
justified because `timeout` feeds `subprocess.run`'s `timeout=`
parameter directly (a wrong type raises a raw `TypeError` deep inside
a runner) rather than being formatted into a command-line string like
every other engine option (where any type coerces safely via `str()`).
An explicit `docking.timeout: 0` or negative value is a hard
`WorkflowConfigError` at load time, never a silent no-op.

**Rejected alternative.** A single project-wide default timeout
(applied even when unconfigured) — rejected: this codebase's own
established pattern for every prior optional capability is opt-in
default-off, and AutoDock4's `ga_num_evals`-driven search effort in
particular can legitimately run for a long time on a large or flexible
ligand; guessing a "safe" default risked silently truncating
legitimate long-running dockings for users who never asked for a
timeout at all.

**Evidence.** `src/dock2md/{vina,smina,gnina,rdock,autodock4}_runner.py`
(timeout kwarg + `TimeoutExpired` handling in each `execute()`),
`src/dock2md/workflow_config.py` (`docking.timeout` key, per-engine
legality, `_require_number`+positivity validation),
`src/dock2md/templates/workflow_advanced.yaml` (documented, commented
example). New test coverage: `tests/unit/test_runner_timeout.py` (all
five runners — a mocked `TimeoutExpired` becomes `DockingRunnerError`
with the configured timeout named in the message; confirms the
timeout value is actually forwarded to `subprocess.run`; confirms the
default is `None`) and six new cases in `tests/unit/test_workflow_config.py`
(accepted for all five engines, absent-by-default, non-number
rejected, zero rejected, negative rejected, combined with an
engine-specific option). `tests/unit/` in full (conda `dock2md`
environment, so `obabel` and the other optional-tool binaries the
existing suite already depends on resolve correctly): 1056 passed, 2
skipped (unchanged, real-`admet-ai`-inference tests) — 5 more passing
than DD-056F's last recorded count, matching the 5 new test files/cases
added here exactly. `tests/regression/`: 24 passed, unchanged.

**Consequence.** The P0 hang risk DD-058A identified (finding #6a) is
closed. `RunEngine`'s per-compound failure isolation (already solid,
per DD-058A's own audit) now extends to hangs, not just crashes/bad
input — a large-library run can no longer stall indefinitely on one
pathological ligand once a user sets `docking.timeout`. Next in the
DD-058 series: DD-058C (parallel execution architecture, design-only),
the P0 throughput gap — still fully sequential as of this checkpoint,
unchanged by this entry.

## DD-058C — [PLANNED / NOT IMPLEMENTED] Parallel execution architecture freeze (design only)

**Status: DESIGN FREEZE — research/design-only checkpoint, same
spirit as DD-052/DD-056A. No production code, tests, or documentation
beyond this entry were touched; `RunEngine` remains fully sequential
until DD-058D implements what is frozen here.** Reached through two
rounds of evidence-grounded audit (full 13-question architecture
report, then a targeted six-item follow-up addendum covering worker
count policy, the `CompoundResult` shape, `BrokenProcessPool` handling,
a picklability audit, worker-local initialization, and per-artifact
ordering guarantees) plus a final project-owner review that refined
three points before freezing. Framing carried through both rounds:
Dock2MD is an orchestrator of external docking executables — nearly
all wall-clock time is spent inside `vina`/`smina`/`gnina`/`autodock4`/
`rdock`/PLIP subprocesses, not Python computation — so the design
targets coordinating many independent external-process launches, not
parallelizing Python calculation.

**Decision — recommended architecture.**
`concurrent.futures.ProcessPoolExecutor`, one worker task per compound
(the same granularity `_process_one_candidate` already uses — no
finer slicing), each worker running that compound's entire pipeline
(ligand prep → engine execution → reconstruction → PLIP →
normalization) and returning one small immutable `CompoundResult`
object; a single coordinator process (structurally close to today's
`RunEngine.run()` loop) performs every write, every funnel-count
increment, and every ranking-row accumulation — workers never touch
`InteractionDatasetWriter`, `self._funnel`, or `self._ranking_rows`.

**Shared-state audit — three real problems found, everything else
already safe.** Direct review of every object `_process_one_candidate`
touches found exactly three pieces of currently-shared mutable state
that are unsafe under any concurrency model: `self._funnel`
(unsynchronized `+=` across ~11 call sites), `InteractionDatasetWriter`
(one open, unsynchronized file handle), and — the most valuable single
finding of this audit — `self._build_engine`/`self._build_config`'s
mutate-then-read pattern (`run_engine.py:582-587`: `_process_one_candidate`
mutates `config.docking`/`config.ligand`/`config.container_entry`
immediately before `self._build_engine.reconstruct(pose)` reads those
same fields back — two workers sharing one `BuildEngine` would race
silently, one worker reconstructing another's docking output with no
error). Everything else was confirmed already safe by direct field-level
inspection, not assumption: `self._runner` (all five engine adapters,
read-only after `__init__`), `self._ligand_preparer` (same seed reused
per candidate, never a shared RNG stream — already deterministic),
`self._engine_adapter`, `PreparedReceptor`/`DockingBox` (frozen
dataclasses), and per-candidate `tempfile.mkdtemp` workspaces (OS-atomic
unique allocation, reconfirming DD-058A). This is deliberately a
narrower fix than "parallelize the whole engine" — three specific
objects stop being shared, nothing else changes.

**Worker ownership.** One worker owns, for its task's lifetime: one
`LigandCandidate` (read-only input), its own fresh per-compound
workspace (unchanged pattern), one docking subprocess, and its own
freshly-constructed `BuildEngine` (never the coordinator's or another
worker's — this is the concrete fix for the race above).

**Determinism and the ordering table.** `final_rank` is already
content-derived and worker-count-independent by design —
`_assign_ranks_by_key` (`ranking.py:465-495`) sorts by
`(primary_key(row), compound_id)`, never by processing order (this
predates DD-058C and needed no change). The one real gap found:
`final_ranking.csv`'s ineligible-row block is written in raw arrival
order, unlike the sorted eligible block. Frozen per-artifact ordering
guarantees, replacing any blanket "sort by index" rule:

| Artifact | Ordering guarantee |
|---|---|
| `interactions.csv` | Original candidate-discovery order (`filtered_indices` order) |
| `interactions.summary.csv` | Original candidate-discovery order |
| `final_ranking.csv` — eligible/ranked block | Ranking order (`final_rank` ascending) — already guaranteed, unchanged |
| `final_ranking.csv` — ineligible block | `compound_id` ascending (new frozen decision, matches `_compound_id_final_order`'s existing tie-break convention) |
| Run manifest | N/A — no ordered per-compound entries exist |

Scoped to `RunEngine`'s own outputs; `InteractionsEngine`/
`FingerprintEngine` are not parallelized by this checkpoint (see
Future extensibility below).

**`CompoundResult` — reuses existing dataclasses, invents nothing
parallel.** Sketch (not code, frozen shape for DD-058D):
`candidate_index` (int, the ordering key), `identifier`,
`summary_record: ProcessingSummaryRecord | None`,
`interaction_records: list[InteractionRecord]`,
`ranking_row: CompoundRankingRow | None`, `funnel_deltas: dict[str, int]`
(keyed by `FunnelCounts`' own existing field names, not a new
vocabulary), `status`/`failure_stage` (mirroring
`ProcessingSummaryRecord`'s existing value sets exactly), and
`preserved_paths: dict[str, Path] | None` (only under `--keep-*`
flags). Per-compound log lines do **not** ride on this object — they
go through the separate logging-queue mechanism below, so failures
stay visible near-real-time rather than only surfacing when
`as_completed()` picks up a finished task.

**Funnel counting.** Moves entirely to the coordinator: each
`CompoundResult.funnel_deltas` is applied to `self._funnel` by the
coordinator alone, once per completed task — order-independent by
construction, never mutated inside a worker.

**Writer architecture.** `interaction_dataset.py` needs zero changes —
same single call site, just fed from the coordinator's
`as_completed(futures)` loop (reassembled by `candidate_index` per the
ordering table above) instead of directly inline in a sequential loop.
`RunManifest.write()` remains single-writer, called once after the
loop, unchanged.

**Logging.** `multiprocessing.Queue` + `QueueHandler` in workers, one
`QueueListener` in the coordinator draining to the existing, unchanged
logging configuration — avoids interleaving, preserves near-real-time
visibility (explicitly rejecting per-compound log batching, which
would contradict DD-058A's own "failures visible promptly" finding).
Per-compound-identifier prefixing preserves human readability under
interleaved completion order.

**Progress reporting (added at final freeze).** One frozen rule:
**progress reflects completed compounds, not submitted compounds, and
remains monotonic regardless of worker count.** Prevents DD-058D from
reinventing progress semantics ad hoc.

**Worker count policy — principle frozen, formula left open.**
`workers:` YAML knob, default `1` (today's unchanged sequential
behavior), explicit opt-in above that — mirrors DD-058B's `timeout`
precedent for new engine-agnostic execution knobs. Confirmed by direct
inspection: none of the five runners pass any CPU/thread flag today,
so a bare sequential run already lets Vina/Smina/GNINA consume every
core — real, not theoretical, oversubscription risk once `workers > 1`.
Frozen principle, refined at final review to avoid over-committing to
one formula: **when `workers > 1`, Dock2MD automatically limits
engine-internal CPU usage so the default configuration does not
oversubscribe the machine; the exact allocation algorithm (e.g.
`--cpu = cpu_count() // workers` for the three engines that support a
native CPU flag) is an implementation detail that may evolve without
changing the public `workers:` interface.**

**Worker-local initialization — concept frozen, `BuildEngine` is the
first application, not the only one.** Refined at final review from
"cache `BuildEngine` specifically" to the general rule: **workers may
construct and cache immutable, reusable helper objects during worker
initialization (via `ProcessPoolExecutor`'s `initializer=`) rather
than rebuilding them per compound.** `BuildEngine.__init__` itself does
no file I/O (confirmed by direct inspection of `engine.py:64-79` —
constructing `ComplexWriter`/`StructureLoader`/the engine adapter is
cheap), so the justification isn't construction cost — it's avoiding
~1M redundant constructions while satisfying the "never share across
workers" rule. A second, incidental application of the same rule found
during the picklability audit: `resolve_binary()`
(`docking_runner.py:39-64`) calls `shutil.which()` fresh inside every
`execute()` call today (already true in the current sequential
engine, pre-existing, not introduced by this checkpoint) — worth
resolving once per worker via the same mechanism while DD-058D is
already touching this code, not a new architectural decision.

**Picklability audit.** Every object `_process_one_candidate` touches
was checked against its real field definitions. Confirmed cleanly
picklable: `LigandCandidate` (string/`Optional[Path]`/`Optional[int]`
fields only, no RDKit `Mol` anywhere — reconfirms DD-058A's "lightweight
metadata" finding), `PreparedReceptor` (every `extra` value across all
five engines' actual construction sites is a `Path`), `DockingBox`,
all five runner instances, `LigandPreparer`, and the engine adapters.
Only two objects are genuinely not picklable —
`InteractionDatasetWriter` (open file handles) and the module logger —
and the recommended design never passes either into a worker anyway,
for independent reasons already covered above. `BuildEngine` is
picklable in principle but must never be shared regardless (the
mutate-then-read race, not a pickling problem) — reconstruct fresh per
worker per the initialization rule above.

**Failure isolation and `BrokenProcessPool` — REVISED at final review,
supersedes the initial addendum recommendation.** Ordinary per-compound
failures are unchanged: each worker runs the same try/except structure
`_process_one_candidate` uses today and returns a `CompoundResult`
with `status="failed"`/`failure_stage` set, exactly matching
`_record_failure`'s existing semantics. A worker **process crash**
(`BrokenProcessPool`) is explicitly a different failure class and must
not be handled by silently auto-replacing the dead worker and
continuing — `BrokenProcessPool` typically means the whole executor
has become invalid, not that one unlucky worker died. Frozen policy,
distinguishing four failure classes that a naive "just continue"
governor would blur together (ligand failure vs. docking-engine
failure vs. Python-worker death vs. an unstable execution environment):
ordinary docking failures use existing per-compound isolation, as
always; a worker crash triggers **one controlled pool-reconstruction
attempt with the unfinished tasks resubmitted once**, continuing
normally if that succeeds; if pool failures recur beyond a configurable
threshold, **the run terminates with a clear error** stating the
execution environment appears unstable, rather than continuing to
silently reconstruct the pool indefinitely or masking a systemic
problem (e.g. a receptor/box configuration that reliably crashes every
worker that touches it) as an ever-growing pile of ordinary per-compound
failures.

**Checkpoint compatibility (informs, does not design, future
checkpoint/resume).** Because `CompoundResult` is already keyed by
`candidate_index` and the coordinator already reassembles/writes by
that index rather than completion order, a future resume mechanism
only needs to persist "which indices already have a result" (plausibly
reusing `interactions.summary.csv`'s existing identifiers) and filter
`filtered_indices` against that set before submitting tasks — no new
indexing scheme required beyond what this design already needs for
correctness.

**Future extensibility.** `InteractionsEngine`/`FingerprintEngine`
share the identical discovery-loop-writer shape and even reuse
`InteractionDatasetWriter` directly — the same coordinator/worker split
applies if/when they're parallelized later. Property filtering/ADMET
prediction are architecturally different (already batched, whole-library
calls before the per-candidate loop begins) — not covered by this
design without adaptation, noted so a future reader doesn't assume
automatic coverage.

**Memory scaling.** `self._ranking_rows`' whole-eligible-population
retention (required by any global-ranking strategy, which cannot rank
compound 1 against compound 1,000,000 without having seen both) is an
inherent cost of ranking, not introduced or fixed by this checkpoint —
flagged for a real measurement during DD-058G's large-run validation,
explicitly out of DD-058C's scope. No other unnecessary in-memory
retention was found; `InteractionDatasetWriter` is confirmed
streaming/flush-per-row by its own module docstring.

**Rejected alternatives.** `ThreadPoolExecutor` — correctly overlaps
subprocess-wait time (GIL releases around blocking syscalls) but
doesn't force the shared-state discipline a process boundary gets for
free, and RDKit's GIL behavior during embedding is unverified for full
parallelism; could be revisited later if process-pool overhead proves
measurably problematic, but that should be evidence-driven in DD-058D,
not assumed now. `multiprocessing.Pool` — same underlying primitive as
`ProcessPoolExecutor`, strictly worse ergonomics (no native `Future`s,
clunkier error propagation) — no reason to prefer it. `asyncio` —
wrong tool for CPU/subprocess-bound work at Dock2MD's concurrency
ceiling; would require rewriting every blocking call for no benefit
over a process pool. A single project-wide default `workers` value
above 1 — rejected for the same reason DD-058B rejected a default
timeout: every prior optional capability in this codebase defaults
off/unchanged, and guessing a "safe" worker count risked silently
changing behavior for users who never asked for parallelism.

**Evidence.** Purely a research/design audit — no code, tests, or
files were changed under this entry. Findings are grounded in direct
reads of `run_engine.py` (full trace of `RunEngine.run()` and
`_process_one_candidate`), `docking_runner.py`, all five runner
adapters, `ligand_preparer.py`, `interaction_dataset.py`,
`run_manifest.py`, `ranking.py`, and `engine.py` (`BuildEngine`), with
real `file:line` citations throughout both audit rounds, reviewed and
refined by the project owner across three rounds (initial 13-question
report, a six-item follow-up addendum, and this final refinement pass)
before freezing.

**Consequence.** DD-058D (parallel execution implementation) is scoped
to implement exactly what is frozen here — pool type, worker ownership,
`CompoundResult` shape, coordinator-only writer/funnel/ranking
ownership, the per-artifact ordering table, the revised
`BrokenProcessPool` policy, the worker-initialization-caching principle,
the `workers:` YAML knob, and the progress-reporting rule — without
revisiting any of these decisions absent a genuine architectural
contradiction discovered during implementation. No changes are required
to any of the five `DockingRunner` adapters, `LigandPreparer`,
`docking_engine_adapter.py`, or the per-candidate workspace lifecycle —
all already confirmed safe as-is. `RunEngine` remains fully sequential
until DD-058D lands.

## DD-058D — [IMPLEMENTED] Parallel execution engine (`ProcessPoolExecutor`, `execution.workers`)

**Status: IMPLEMENTED.** Implements DD-058C's frozen architecture
essentially mechanically, as that checkpoint intended — no design
decisions were revisited during implementation. `config.workers == 1`
(default) is byte-for-byte the pre-DD-058D sequential engine;
`workers > 1` is new, additive, opt-in parallel execution via
`concurrent.futures.ProcessPoolExecutor`.

**Decision.** `src/dock2md/run_engine.py`'s per-compound pipeline
(previously `RunEngine._process_one_candidate` +
`_reconstruct_and_analyze` + `_accumulate_ranking_row`, all reading
`self.*`) was extracted into one module-level function,
`_execute_candidate_pipeline`, taking every dependency as an explicit
argument and returning one immutable `CompoundResult` (DD-058C's
frozen shape — wraps `ProcessingSummaryRecord`/`InteractionRecord`/
`CompoundRankingRow` verbatim, invents nothing parallel) instead of
writing/mutating directly. **Both execution modes call this exact same
function** — the sequential path (`RunEngine._process_one_candidate`,
kept as a thin wrapper with its original signature, since two existing
tests monkeypatch it directly) with `self`'s own dependencies, the
parallel path with a worker's own freshly-constructed dependencies —
so the two modes cannot silently drift apart into two competing
implementations. `RunEngine._apply_result` is the sole place that ever
writes to `InteractionDatasetWriter`, increments `RunEngine._funnel`,
or appends to `RunEngine._ranking_rows` (DD-058C §5/§6) — called
immediately per compound on the sequential path, or by the parallel
coordinator once results are reassembled into original order.

**Parallel coordinator** (`RunEngine._run_candidates_parallel`): one
`ProcessPoolExecutor` task per compound via a tiny per-task callable
(`_worker_execute_one(candidate_index, candidate)`), with everything
else a worker needs (ligand preparer, runner, engine adapter,
`BuildEngine`, receptor, box, ranking/eligibility context, retention
flags) established ONCE per worker process by `_init_worker` (called
via `ProcessPoolExecutor(initializer=...)`) and stored in
worker-process-local globals — reconstructed fresh from plain scalar
config on every worker (the same `get_docking_runner(**kwargs)`/
`get_engine_adapter(...)` pattern already used elsewhere), never by
pickling and sharing the coordinator's own already-built instances.
Each worker's `BuildEngine` is its own — the concrete fix for
DD-058C's central finding (the mutate-then-read race). Completions are
reassembled into original candidate-discovery order via a small
reorder buffer (`pending: dict[order_position, CompoundResult]`,
flushed through `next_order_position`) before every write — proven,
not just intended, by a real end-to-end test below.

**`BrokenProcessPool` — DD-058C's revised policy, implemented exactly
as frozen.** Ordinary per-compound failures are unchanged (same
try/except structure, now inside `_execute_candidate_pipeline`,
returning a `CompoundResult` with a `"failed"` summary status). A
worker **process crash** is caught as `concurrent.futures.process.
BrokenProcessPool` around the `as_completed` loop: the coordinator
reconstructs the pool once and resubmits only the compounds that were
still in flight (tracked via `still_running`, a `dict[order_position,
candidate_index]` populated before each submission batch); if pool
failures recur beyond `_MAX_POOL_RECONSTRUCTIONS` (frozen at 1, an
internal constant, not YAML-exposed), the run aborts with a
`DockingRunnerError` stating the execution environment appears
unstable, rather than retrying indefinitely or masking a systemic
problem as an ever-growing pile of ordinary per-compound failures.

**Worker count and CPU throttle.** New `execution.workers` YAML key —
the first key populated under DD-052's reserved `execution:` namespace
("how the pipeline runs, not what it computes"), added to
`RunConfig.workers` (default `1`, validated positive). `workflow_config.py`
gained `_EXECUTION_KEYS = {"workers"}`; `_TOP_LEVEL_KEYS` gained
`"execution"`. DD-058C's frozen non-oversubscription *principle*
(exact formula deliberately left as an implementation detail) is
implemented as `_apply_cpu_throttle`: when `workers > 1` and the
engine is `vina`/`smina`/`gnina` (confirmed via each real binary's
own `--help` output that all three accept a native `--cpu` flag;
`autodock4`/`rdock` don't parallelize a single docking run internally
the same way) and the user hasn't already set `cpu` explicitly,
`cpu = max(1, os.cpu_count() // workers)` is injected into that
worker's runner construction. `vina_runner.py`/`smina_runner.py`/
`gnina_runner.py` each gained a `cpu: Optional[int] = None`
constructor kwarg (mirrors DD-058B's `timeout` kwarg precedent
exactly) appending `--cpu <N>` to the command only when set — `None`
(the default, `workers == 1`) preserves each engine's own
auto-detect-every-core behavior unchanged.

**Logging.** `_init_worker` attaches a `logging.handlers.QueueHandler`
to each worker process's root logger; the coordinator runs a
`QueueListener` draining into its own already-configured handlers for
the duration of the parallel run. No change to any existing
`logger.info`/`logger.warning` call site was needed — every per-compound
message already names the compound identifier as its own first
argument, satisfying DD-058C's readability requirement without new
prefixing code.

**Progress reporting.** One `logger.info("Progress: %d/%d compound(s)
complete.", ...)` call per completed (not submitted) task inside the
coordinator's completion loop — monotonic by construction, regardless
of worker count, per DD-058C's frozen rule.

**Bundled, independent fix: `final_ranking.csv` ineligible-block
ordering (DD-058C §4's one real determinism gap).**
`write_final_ranking_csv` (`ranking.py`) now sorts its `ineligible`
argument by `compound_id` before writing, matching
`_compound_id_final_order`'s own existing tie-break convention — the
eligible/ranked block was already content-sorted and unaffected. This
closes the ordering gap regardless of worker count and needed no
DD-058D-specific plumbing beyond the one-line sort.

**Rejected alternative.** None beyond what DD-058C already rejected
(`ThreadPoolExecutor`, `multiprocessing.Pool`, `asyncio`, a non-1
default `workers`) — this checkpoint's own ground rule (implement the
frozen design, don't revisit it) left no new design decision to make.

**Evidence.** `src/dock2md/run_engine.py` (the pipeline
extraction, `CompoundResult`, worker infrastructure, coordinator),
`src/dock2md/{vina,smina,gnina}_runner.py` (`cpu` kwarg),
`src/dock2md/utils.py` (`RunConfig.workers`),
`src/dock2md/workflow_config.py` (`execution.workers`),
`src/dock2md/ranking.py` (ineligible-block sort). New tests:
`tests/unit/test_run_engine_parallel_helpers.py` (14 cases —
`_apply_cpu_throttle` in isolation, `_execute_candidate_pipeline`
across every failure/gated/success branch with mocked dependencies,
`_apply_result`'s write/count/accumulate behavior);
`tests/unit/test_run_engine_broken_pool.py` (2 cases — a REAL
`os._exit(1)` worker crash, not mocked, proving both the
reconstruct-and-resubmit-once success path and the abort-after-
threshold path, per the DD-058C addendum's explicit "needs real
testing" instruction); `tests/integration/test_run_engine_parallel.py`
(4 cases against the real `~/E7/vina` binary and the real CID 3152
fixture — critically,
`test_real_parallel_execution_matches_sequential_output_exactly` runs
the SAME real library with `workers=1` and `workers=4` and asserts
byte-identical `interactions.csv`/`interactions.summary.csv`, empirically
proving DD-058C's central determinism requirement rather than only
arguing for it by code review; a real-Vina experiment performed before
writing this test also confirmed empirically that a fixed `--seed`
makes real Vina 1.2.7 output identical across different `--cpu` values,
which is what makes this comparison meaningful at all). Full suite:
`tests/unit/`: 1096 passed (up from 1056), 2 skipped, unchanged
limitation. `tests/regression/`: 24 passed, unchanged.
`tests/integration/`: 122 passed (up from 118), including the real
parallel-execution suite — zero regressions anywhere, including every
existing real-docking test exercising the now-shared
`_execute_candidate_pipeline` via the unchanged sequential default.

**Consequence.** DD-058A's P0 throughput gap is closed: Dock2MD can
now dock a large library using multiple worker processes, with
`RunEngine`'s per-compound failure isolation, output ordering, and
funnel/ranking counts all empirically proven independent of worker
count. `docs/V1_RELEASE_CRITERIA.md`'s "parallel execution
implementation" item moves to Done. Sequenced next per the confirmed
DD-058 roadmap: DD-058E (checkpoint/resume, designed for both
sequential and parallel modes, sequenced after this checkpoint for
integration convenience only — `CompoundResult`'s `candidate_index`
keying and the coordinator's already-required reassemble-by-index
logic mean resume needs no new indexing scheme beyond what this
checkpoint already built for correctness, per DD-058C §11), then
DD-058F (provenance/workspace mechanical polish), then DD-058G
(closing large-scale validation).

**Pre-commit review addendum (project owner, same session).** Three
checks requested before committing, none requiring a design change —
all addressed within this same checkpoint rather than deferred:

1. **`execution.workers` discoverability.** `docs/USAGE.md` gained a
   new "Parallel execution (`execution.workers`, DD-058C/DD-058D)"
   subsection under §8a (`run`): `workers: 1`'s backward-compatibility
   guarantee, why increasing it helps (Dock2MD spends nearly all
   runtime inside external subprocesses), the automatic `--cpu`
   throttle for `vina`/`smina`/`gnina`, and its interaction with
   `docking.timeout`.
2. **`docking.timeout` × `execution.workers` interaction — verified,
   not just asserted.** Two new tests, both real: `tests/integration/
   test_run_engine_parallel.py::test_real_docking_timeout_under_
   parallel_execution_isolates_failure_and_keeps_coordinator_healthy`
   sets `docking.timeout=0.001` against the real `~/E7/vina` binary
   with `workers=3`, so every worker's real subprocess hits
   `subprocess.TimeoutExpired` simultaneously — the run still
   completes cleanly, every compound recorded as an ordinary
   `docking_execution` failure, no hang, no `BrokenProcessPool`, no
   lost/duplicated compound. `tests/unit/test_run_engine_broken_pool.py
   ::test_one_compound_timeout_does_not_affect_other_workers_or_the_
   coordinator` proves the precise "one fails, others succeed" case
   deterministically (deciding by `candidate_index`, passed explicitly
   per task — a real, genuine multi-worker `ProcessPoolExecutor` run,
   not the mocked-away fake-worker pattern the `BrokenProcessPool`
   tests use for crash simulation) and confirms an ordinary per-compound
   failure never touches pool health, unlike a real process crash.
3. **Output ordering guarantees, documented as a project contract, not
   just implemented.** The same per-artifact table from this entry's
   own Decision section (`interactions.csv`/`interactions.summary.csv`
   = discovery order, `final_ranking.csv` ranked block = rank order,
   ineligible block = `compound_id` ascending, manifest = N/A) is now
   reproduced in `docs/USAGE.md` where a user actually configuring
   `execution.workers` will see it, alongside the progress-reporting
   monotonicity guarantee.

Full suite after this addendum: `tests/unit/`: 1097 passed (up from
1096), 2 skipped. `tests/regression/`: 24 passed, unchanged.
`tests/integration/`: 123 passed (up from 122). Zero regressions.

## DD-058E — [IMPLEMENTED] Checkpoint/resume architecture freeze and implementation

**Status: DESIGN FREEZE — research/design-only checkpoint, same
spirit as DD-058C.** No production code, tests, or documentation
beyond this entry were touched. Reached through a design-first
question set (the project owner's own nine questions — resume
granularity, what's checkpointed, atomicity, checkpoint frequency,
parallel coordination, append-vs-rewrite, compatibility, failure
semantics, UX), an initial pass answering them grounded in the real
`RunEngine`/`InteractionDatasetWriter`/`RunManifest`/`ranking.py` code,
and one further addendum specifically resolving ranking-state handling
after the project owner rejected the initial answer for a real
provenance-correctness reason, not a style preference.

**Decision — frozen rules, in the order the questions were asked.**

1. **Resume granularity: compound-level only.** `CompoundResult`
   (DD-058C/D) is already atomic per compound — no sub-compound stage
   state exists anywhere to resume into.

2. **`candidate_index` is the canonical execution identity for every
   resume-related artifact — not just a resume implementation detail.**
   `identifier` remains descriptive metadata only, never a resume key.
   Forced by DD-045's own existing invariant: duplicate identifiers
   with different chemistry are explicitly permitted in a library, so
   `identifier` alone cannot disambiguate "already done" against a
   library containing duplicates. `ProcessingSummaryRecord` gains a new
   `candidate_index` column for this reason — a real, deliberate schema
   addition, not an oversight being corrected.

3. **What's checkpointed: `interactions.summary.csv` itself is the
   resume ledger — no new checkpoint file for the non-ranking case.**
   It already receives one flushed row per compound, before any later
   compound is touched, via the existing coordinator-only write path
   (DD-058C §5). No new state format, no synchronization surface
   against a second source of truth.

4. **Atomicity: robust-to-truncation, not corruption-proof.** A power
   failure mid-row can leave a malformed trailing CSV line (`write_summary`
   flushes but never fsyncs, unchanged by this entry). Resume must
   validate the last row's field count on read and discard/reprocess
   that one compound if malformed, rather than refuse the whole
   resume — the failure blast radius is one compound, matching every
   other per-compound failure-isolation guarantee in this codebase.

5. **Checkpoint frequency: every compound, for free.** A direct
   consequence of decision 3 — since the ledger already writes once
   per compound, there is no separate "checkpoint interval" concept to
   design, tune, or expose.

6. **Parallel coordination: the coordinator only — already true, not a
   new rule.** Workers never touch `InteractionDatasetWriter`
   (DD-058C's existing invariant); resume introduces no new
   coordination surface.

7. **Output files: a genuine third write mode is needed.**
   `InteractionDatasetWriter` always opens `"w"` (truncate) today, and
   `output_preflight.py` only distinguishes "must not exist" from
   "overwrite" (truncate) — resume needs a third: open in append mode,
   validate the existing header before trusting the file, never write
   a duplicate header. `final_ranking.csv`/the run manifest are not
   streamed and are not resumed by appending — both are recomputed
   fresh at the end from the complete (post-resume) population, exactly
   as today, contingent on ranking state being available per decision
   8 below.

8. **Ranking state: persisted directly, reconstruction from output
   CSVs REJECTED.** This revises this entry's own first-pass answer —
   recorded here because the correction itself is worth preserving, not
   only the final decision (mirrors this project's own established
   practice of documenting a corrected hypothesis rather than silently
   replacing it, e.g. `rdock_runner.py`'s module docstring). The
   rejected approach: reconstruct `CompoundRankingRow`/
   `InteractionFingerprint` per compound from already-written
   `interactions.csv` rows at resume time. Rejected because
   `InteractionFingerprint.feature_policy_id`/`feature_policy`
   (`fingerprint.py:540-541`, required, validated non-blank) have no
   source anywhere in `interactions.csv`'s columns — reconstruction
   could only re-derive them via `FeaturePolicy.default()` at resume
   time, which silently assumes Dock2MD's default feature policy never
   changed between the original run and the resume, a real
   reproducibility risk, not a mere implementation inconvenience.
   (Secondary findings that independently would have complicated
   reconstruction, not the deciding ones: grouping `interactions.csv`
   rows back into one fingerprint per compound has the same
   duplicate-identifier ambiguity decision 2 already fixed, requiring
   `candidate_index` on a second, more widely-consumed output file; a
   `zero_interactions` compound has zero rows in `interactions.csv`,
   an edge case reconstruction would have to special-case.)

   **Frozen instead: `ranking_state.jsonl`**, one JSON object per
   completed, ranking-relevant compound, written by the coordinator
   immediately after each compound (mirroring `interactions.summary.csv`'s
   own existing per-compound streaming pattern exactly — not a new
   write pattern), keyed by `candidate_index`, carrying exactly
   `CompoundRankingRow`'s *input* fields (`compound_id`,
   `representative_pose`, `docking_score`, `heavy_atom_count`,
   `raw_scores`, `query_fingerprint`, `interaction_eligibility_pass`/
   `_reason`, `gnina_execution_primary`) — never `final_rank`/
   `metric_values`/`component_ranks`/`aggregate_value`/`tie_break_reason`,
   which `CompoundRankingRow`'s own existing comment already marks
   "filled by the ranking pass," recomputed from the complete
   population after every resume regardless, same as a non-resumed run.
   Written only when `ranking_active`.

   **Explicitly scoped, frozen as its own rule to prevent scope creep:**
   `ranking_state.jsonl` exists solely to support resume when ranking
   is enabled. It is NOT a public output artifact, analysis format, or
   interchange format — never documented as something a user imports,
   exports, edits, or relies on for third-party compatibility. Its
   schema may change across Dock2MD versions without a deprecation
   path, unlike `interactions.csv`/`final_ranking.csv`.

   **Append-only, frozen as its own rule.** `ranking_state.jsonl` is
   never rewritten in place during execution — same crash-safety and
   recovery shape as `interactions.summary.csv`, no new write pattern
   introduced anywhere in this checkpoint.

9. **Compatibility: fail fast on the FIRST mismatch among ALL of the
   following**, not just the effective `RunConfig` originally proposed
   — strengthened at final review: (a) `dock2md_version` (blocked on
   DD-058F1, see below), (b) `interactions.summary.csv`'s header
   compared against the current `ProcessingSummaryRecord.FIELDNAMES`,
   (c) `interactions.csv`'s header compared against the current
   `InteractionRecord.FIELDNAMES`, (d) `ranking_state.jsonl`'s schema,
   when present, (e) the effective `RunConfig` (receptor, box, engine,
   `runner_kwargs`, score threshold, property filter, ADMET
   thresholds) snapshotted from the original run. Header comparison
   against the already-existing `FIELDNAMES` tuples was chosen
   deliberately over adding a new explicit schema-version field to
   either CSV: it reuses data that already exists, needs no new
   version-number bookkeeping, and gives the identical protection —
   any column drift between the Dock2MD version that wrote a file and
   the version resuming it is a direct, immediate mismatch. Refuse by
   default on any mismatch, with a clear error naming which check
   failed; an explicit override flag for a deliberate reconfigured
   resume is future scope, not frozen here. This makes resume
   deterministic and refuse-by-default, never "best effort."

10. **Failure semantics: resume all non-terminal compounds.** Reframed
    at final review from "rerun failures" to name the actual model:
    terminal statuses are `ok`, `zero_interactions`, `gated`,
    `filtered` — none of these are failures, and none are re-attempted
    on resume. `failed` is the one non-terminal status; only `failed`
    rows are re-attempted.

11. **UX: explicit only.** New `execution.resume: true` YAML key /
    `--resume` CLI flag — the second key under DD-052's own reserved
    `execution:` namespace, which explicitly anticipated "resume/
    checkpoint" as a future occupant back when that namespace was
    frozen empty. Never automatic/implicit. Hard-conflicts with
    `--overwrite` (contradictory intents — resume expects existing
    files and appends to them, overwrite expects existing files and
    destroys them). Degrades gracefully to an ordinary fresh run if
    `--resume` is passed but no prior output exists yet — never an
    error for a first invocation.

**Rejected alternative.** Reconstructing ranking state from output
CSVs (decision 8) — see above; this is the one place this entry
revised its own first-pass conclusion mid-discussion, driven by a real
provenance-correctness finding (`feature_policy_id`/`feature_policy`
have no CSV-derivable source) rather than a preference change. No
other alternative was seriously considered for the remaining ten
decisions.

**Evidence.** Grounded in direct reads of `interaction_dataset.py`
(`ProcessingSummaryRecord`/`InteractionRecord`/`InteractionDatasetWriter`,
confirming `"w"`-only truncating writes and flush-without-fsync),
`output_preflight.py` (confirming only two existing preflight states,
neither of which is "append"), `run_manifest.py` (confirming
`RunManifest.write()`'s single non-atomic `json.dump`, and confirming
`dock2md_version` is a real, currently always-`None` field), and
`ranking.py`/`fingerprint.py` (`CompoundRankingRow`'s input-vs-
ranking-pass-computed field split; `InteractionFingerprint`'s required
`feature_policy_id`/`feature_policy` fields with no CSV-derivable
source — the decisive evidence for decision 8). No code, tests, or
files were changed under this entry.

**Consequence.** Resequences the confirmed DD-058 roadmap: DD-058F
splits into **DD-058F1** (populate `dock2md_version` at all three
`RunManifest(...)` construction sites — no longer "provenance polish,"
now an explicit DD-058E prerequisite, since decision 9's compatibility
check is inert without it) → **DD-058E** (this entry's implementation)
→ **DD-058F2** (the remaining original DD-058F scope: sharding
`--keep-*` retention directories). DD-058G (closing large-scale
validation) and DD-059A (interaction/fingerprint correctness audit,
independent sibling) are unaffected. Implementation of DD-058F1 begins
immediately following this entry; DD-058E's own implementation is
scoped to exactly the eleven decisions above, with no further design
iteration expected absent a genuine contradiction discovered during
implementation.

---

**Implementation (same entry, DD-058F1 landed first as its own
checkpoint).** Tag corrected from `[PLANNED / NOT IMPLEMENTED]` to
`[IMPLEMENTED]` — the freeze above and the implementation below share
one DD number, mirroring DD-052's own status-reconciliation precedent
rather than splitting into a second entry, since the project owner's
own roadmap treated resume as one checkpoint (unlike DD-058C/DD-058D's
deliberate architecture/implementation split for parallel execution).
Implements exactly the eleven frozen decisions above; no design
decision was revisited during implementation.

**New/changed surface, mapped to the decisions above:**

- **Decision 2 (`candidate_index` as canonical execution identity).**
  `ProcessingSummaryRecord` (`interaction_dataset.py`) gained a new
  `candidate_index: Optional[int] = None` field, appended last to
  `FIELDNAMES` (same "existing DictReader-based readers unaffected"
  convention `heavy_atom_count` already established). Every
  construction site in `run_engine.py` (`_log_and_build_failure`, the
  gated/success paths inside `_execute_candidate_pipeline`, and the
  pre-loop property_filter/ADMET rejection writes) now passes the real
  original-library index — including `RunEngine._process_one_candidate`
  itself, which had been passing a placeholder `candidate_index=-1`
  since DD-058D (harmless before this entry, since nothing read it;
  a real bug waiting to surface once resume needed it, caught and
  fixed here before it ever shipped user-visibly).
- **Decision 3/4 (summary CSV as the ledger, malformed-row tolerance)
  and decision 10 (resume all non-terminal compounds).** New
  `src/dock2md/resume.py`: `read_completed_candidates` re-derives
  `{candidate_index: row}` for every TERMINAL row
  (`ok`/`zero_interactions`/`gated`/`filtered`) from
  `interactions.summary.csv`, discarding only a malformed *trailing*
  row (a non-trailing malformed row still refuses, loudly — corruption
  beyond the single-crash pattern resume is designed to tolerate).
  `compute_resumed_funnel_deltas` re-derives the funnel contribution
  each already-done compound originally made (selected/rejected/
  reconstruction/plip/eligible/ineligible), so a resumed run's manifest
  reflects the TRUE cumulative population, not just newly-processed
  compounds — `discovered_compound_count`/`property_filter_rejected_
  compound_count`/`admet_prediction_rejected_compound_count` need no
  such reconstruction, since the deterministic pre-docking filters
  simply rerun over the full candidate list on every invocation
  regardless of resume.
- **Decision 7 (append, with header validation).**
  `InteractionDatasetWriter.__init__` gained a `resume: bool = False`
  parameter — a genuine third preflight outcome alongside "must not
  exist"/"overwrite": both files must already exist, their headers are
  validated against the current `FIELDNAMES` tuples (byte-for-byte,
  not just column count) before any row is trusted, and new rows are
  appended (`"a"` mode), never a duplicate header written.
- **Decision 8 (`ranking_state.jsonl`, persisted not reconstructed,
  scoped and append-only).** `resume.py`'s `RankingStateWriter`/
  `read_ranking_state`: one JSON object per completed, ranking-relevant
  compound, keyed by `candidate_index`, carrying exactly
  `CompoundRankingRow`'s *input* fields (never the ranking-pass-computed
  ones, which are recomputed from the full resumed population
  regardless). `DockingScore`/`InteractionFingerprint` serialize via
  small dedicated `_to_dict`/`_from_dict` helpers — real evidence this
  was the right call, found only while writing the round-trip test:
  `InteractionFingerprint.__post_init__` independently validates that
  `feature_policy_id` is the actual SHA-256-derived hash of
  `feature_policy`, a consistency check reconstruction-from-CSV could
  never have satisfied without literally re-deriving the same policy
  object DD-058E's own design rejected relying on.
- **Decision 9 (fail fast on ANY mismatch: version, both CSV headers,
  ranking-state schema, effective RunConfig).** New
  `resume.RunProvenance`: captures `dock2md_version` +
  `_snapshot_effective_config` (receptor/box/engine/`runner_kwargs`/
  score threshold/property filter/ADMET thresholds — deliberately
  excludes `workers`/`keep_*`/`overwrite`/`resume` itself, execution-mode
  knobs already proven not to affect scientific output by DD-058C).
  Written via write-to-temp-then-`os.replace` (atomic, decision 4's own
  principle extended to this file) exactly once, on every FRESH
  (non-resumed) run, and never touched again — including by a later
  resume of that same run — so a run that crashes before ever reaching
  `RunManifest.write()` (workflow-only, end-of-run-only, and therefore
  useless for this purpose) still leaves something for `--resume` to
  validate against. CSV/ranking-state header comparisons happen where
  those files are actually opened, same "refuse rather than silently
  misparse" discipline as the version/config check.
- **Decision 11 (explicit, `--resume`/`execution.resume`, conflicts
  with `--overwrite`, degrades gracefully).** New `RunConfig.resume`
  (default `False`, validated mutually exclusive with `overwrite` in
  `__post_init__`); new `execution.resume` YAML key (`_EXECUTION_KEYS`
  gained `"resume"`, alongside DD-058D's `"workers"` — the two keys
  DD-052 explicitly anticipated for this namespace); new `--resume`
  CLI flag on the `run` subcommand, threaded through both the plain
  and `--config` invocation paths (`--resume` OR `execution.resume:
  true` turns it on — no `--no-resume` counterpart, matching every
  other `store_true` flag's shape). `RunEngine.run()`'s
  `is_resuming = self.config.resume and interactions_csv.exists() and
  summary_csv.exists()` is the one flag every resume-specific branch
  gates on; `self.config.resume` alone is never re-checked after that
  point — a `--resume` with nothing to resume from behaves identically
  to a fresh run, including writing a fresh `RunProvenance`.

**Rejected alternative.** None beyond what the freeze already rejected
— implementation surfaced no genuine contradiction with the frozen
design.

**Evidence.** `src/dock2md/resume.py` (new), `src/dock2md/
interaction_dataset.py` (`candidate_index` field, resume-mode writer),
`src/dock2md/run_engine.py` (resume orchestration in `run()`,
`candidate_index` threaded through every `ProcessingSummaryRecord`
construction site, `_ranking_state_writer` wired into `_apply_result`),
`src/dock2md/utils.py` (`RunConfig.resume`), `src/dock2md/
workflow_config.py` (`execution.resume`), `src/dock2md/cli.py`
(`--resume` flag, both invocation paths). New tests: `tests/unit/
test_resume.py` (24 cases — every `resume.py` function in isolation,
plus `InteractionDatasetWriter`'s resume-mode header validation and
missing-file refusal); `tests/unit/
test_run_engine_resume_orchestration.py` (mocked, no real docking —
proves a `failed` compound is genuinely re-invoked on resume while a
`gated` compound is not, directly exercising decision 10 at the
`RunEngine.run()` orchestration level); 3 new cases in `tests/unit/
test_cli_workflow_overrides.py` (`--resume` reaches
`load_workflow_config`'s `cli_overrides`; omitted defaults to `False`;
`--resume --overwrite` together reach `RunConfig` and are refused
there, not silently resolved by argparse). **Real, end-to-end proof**
(`tests/integration/test_run_engine_resume.py`, real `~/E7/vina`, real
CID 3152 fixture): a run split into two invocations — an initial
partial run over a subset of a real library, then `--resume` over the
FULL library — produces **byte-identical**
`interactions.csv`/`interactions.summary.csv` to one uninterrupted run
over the full library; a second real test proves the same for
`final_ranking.csv` with ranking active (`ranking_state.jsonl`
round-tripping correctly); a third confirms `--resume` with no prior
output degrades gracefully to an ordinary successful run. Full suite:
`tests/unit/`: 1103 passed (up from 1075), 2 skipped.
`tests/regression/`: 24 passed, unchanged. `tests/integration/`: 126
passed (up from 123, +3 real resume tests). Zero regressions anywhere,
including every existing real-docking test exercising the now-larger
`_execute_candidate_pipeline`/`run()` via the unchanged
`resume=False` default path.

**Consequence.** DD-058A's third and final P0 finding (checkpoint/
resume) is closed — Dock2MD can now recover a large library run
interrupted by a crash, timeout, or manual stop without redoing
already-completed work, with empirically-proven byte-identical output
regardless of how the work was split across invocations.
`docs/V1_RELEASE_CRITERIA.md`'s "checkpoint/resume" item moves to
Done. Next in the DD-058 series: **DD-058F2** (the remaining original
provenance/workspace polish — sharding `--keep-*` retention
directories), then **DD-058G** (closing large-scale validation against
all of DD-058B through DD-058F2 together). DD-059A (interaction/
fingerprint correctness audit) remains an independent sibling, not
blocked by this entry.

---

**Pre-commit review addendum (project owner, same session).** Two
checks requested before committing — both real gaps in the original
implementation, not stylistic requests:

1. **Resume provenance in the manifest.** The original implementation
   left no trace, in the run's own output, that it had ever been
   resumed. `RunStageDetail` (`run_manifest.py`) gained
   `resume_used: Optional[bool]`/`resumed_compound_count: Optional[int]`
   — `None`/absent (dropped by `_drop_none`) for every ordinary run,
   matching every other optional field's convention; populated from
   `RunEngine._resume_used`/`_resumed_compound_count`, tracked at the
   same point `is_resuming`/`completed` are already computed, so no
   new bookkeeping was needed beyond exposing what the coordinator
   already knew.
2. **`ranking_state.jsonl` cleanup after success.** Implemented as
   requested — deleted in `run()`'s own `finally` block, gated on a
   new `run_completed_successfully` flag that only becomes `True`
   after every real completion step (ranking finalized, manifest
   written) has already succeeded, so a genuine crash/interruption
   (the `finally` block still runs, but the flag never got set) always
   leaves it in place for a later `--resume`.

   **This surfaced a real correctness bug during implementation, caught
   by the review's own integration test, not by inspection.** Deleting
   `ranking_state.jsonl` after ANY successful run — including one that
   only ever intended to cover a smaller candidate set — means a LATER
   `--resume` attempt that discovers a larger library would find
   `completed` compounds in `interactions.summary.csv` but no
   `ranking_state.jsonl` to reconstruct their ranking contribution
   from, silently finalizing an empty/wrong `final_ranking.csv` instead
   of erroring. Fixed by refusing loudly instead: if ranking is active
   and `completed` is non-empty but `ranking_state_path` doesn't exist,
   `RunEngine.run()` now raises `DockingRunnerError` explaining the
   prior run already finished and there is nothing left to resume,
   before any silent data loss can occur. The bug was found because
   the addendum's own integration test initially simulated "an
   interrupted run" by discovering a smaller candidate list and letting
   that run complete normally — which is a legitimately different,
   already-done run from Dock2MD's own point of view, not an
   interruption. The test was rewritten to simulate a REAL crash (an
   uncaught exception raised mid-run via a monkeypatched
   `_execute_candidate_pipeline`, never reaching
   `run_completed_successfully = True`) — the same distinction the fix
   itself depends on.

**Evidence.** `src/dock2md/run_manifest.py` (`RunStageDetail.resume_used`/
`resumed_compound_count`), `src/dock2md/run_engine.py`
(`self._resume_used`/`_resumed_compound_count` tracking,
`run_completed_successfully` flag, the ranking-state-missing refusal
check). New tests: `tests/unit/test_run_engine_resume_orchestration.py`
(`test_resume_refuses_when_ranking_state_missing_but_compounds_completed`,
`test_manifest_records_resume_provenance`);
`tests/integration/test_run_engine_resume.py`'s ranking test rewritten
to crash via a real uncaught exception rather than a truncated
candidate list, additionally asserting `ranking_state.jsonl` survives
the crash and is removed after the resumed run's real completion.
Full suite after this addendum: `tests/unit/`: 1105 passed (up from
1103), 2 skipped. `tests/regression/`: 24 passed, unchanged.
`tests/integration/`: 126 passed, unchanged count (one test rewritten,
not added). Zero regressions.

## DD-058F1 — [IMPLEMENTED] Populate `dock2md_version` at every `RunManifest` construction site

**Status: IMPLEMENTED.** Split out of the original DD-058F scope
(provenance/workspace polish) by DD-058E's own review: version
compatibility is part of resume *correctness*, not polish, so this
piece lands as a prerequisite before DD-058E's implementation, not
after. Small and mechanical, exactly as scoped.

**Decision.** `RunManifest.dock2md_version` (`run_manifest.py:260`) was
a real schema field that had been `None` in every manifest ever
written since it was added — DD-058A found this, DD-058E's design
review escalated it from a polish item to a hard prerequisite. Fixed
at every site that constructs a fresh `RunManifest`: `RunEngine.
_write_run_manifest` (`run_engine.py`), `InteractionsEngine`
(`interactions_engine.py`), `FingerprintEngine`
(`fingerprint_engine.py`), and `combine_screen_manifest`
(`run_manifest.py`) — all four now pass `dock2md_version=__version__`
(`dock2md.__version__`, from `dock2md.constants.VERSION`).
`RunManifest.from_dict` already correctly read `dock2md_version` back
from a payload — only fresh construction was ever missing it.

**Rejected alternative.** None — this is a straightforward gap-fill
with one obviously correct value (the currently-installed package
version) and no design choice to make.

**Evidence.** `src/dock2md/run_engine.py`,
`src/dock2md/interactions_engine.py`,
`src/dock2md/fingerprint_engine.py`,
`src/dock2md/run_manifest.py` (`combine_screen_manifest`). New tests:
`tests/unit/test_run_manifest.py::test_every_run_manifest_construction_site_sets_dock2md_version`
(a structural guard — scans every `RunManifest(` call site in the
three engine modules and fails if a *future* call site is ever added
without `dock2md_version=`, rather than relying on someone noticing
it's silently absent from written JSON, exactly how this gap survived
undetected the first time) and
`test_combine_screen_manifest_populates_dock2md_version`; extended
`tests/unit/test_property_filter_pipeline.py::test_property_filter_removes_every_candidate_manifest_and_ranking_stay_consistent`
to assert it on a real `RunEngine.run()` manifest. `tests/unit/`: 1075
passed (up from 1073), 2 skipped. `tests/regression/`: 24 passed.
Real-manifest integration tests (`test_workflow_pipeline.py`,
`test_rdock_pipeline.py`, `test_autobox_receptor_execution.py`): 26
passed. Zero regressions.

**Consequence.** DD-058E's compatibility check (decision 9) now has a
real, populated field to compare against. DD-058E implementation
proceeds next.

## DD-058F2 — [IMPLEMENTED] Retained-output correctness and provenance polish

**Status: IMPLEMENTED.** A research-only audit ran first (fork-based,
same discipline as DD-058A/DD-058C), which reframed this checkpoint's
own scope: the original DD-058A framing ("unsharded `--keep-*`
directories break at 1M-compound scale") was real but understated —
the audit found a genuine, pre-existing **correctness bug**, not a
scale-only concern, and the project owner explicitly endorsed
reframing the checkpoint around fixing it first, with scalability as
the side benefit of the same fix.

**Decision — the central finding.** Every `--keep-*` retention
mechanism (`_preserve()` for `keep_raw_docking_output`/
`keep_prepared_inputs`, `ComplexWriter` for `keep_complexes`) was keyed
by `identifier` alone. DD-045 explicitly permits duplicate identifiers
(same chemistry, different library rows) — with any `--keep-*` flag
set, a second compound sharing an identifier **silently overwrote the
first's retained files** (`_preserve`'s `mkdir(exist_ok=True)` merge,
`ComplexWriter`'s hardcoded `overwrite=True`). The same collision
happens on a case-insensitive filesystem (default on Windows/macOS)
even without a true DD-045 duplicate. This predates the entire DD-058
series and was silent — no error, no log warning, just quietly wrong
output.

**Fix: candidate_index-based sharding, the same principle DD-058E
already established.** New `_retention_subdir(root, candidate_index,
identifier)` (`run_engine.py`) computes
`root / f"{index // 1000:04d}" / f"{index}_{sanitized_identifier}"`.
`candidate_index` (never `identifier`) is the actual uniqueness
guarantee — unique by construction, already the run's own canonical
ordering key (DD-058C/DD-058E's own established principle, extended
here to a third artifact family) — the sanitized identifier suffix
exists purely for human readability when browsing the directory. New
`_sanitize_identifier_for_filesystem`: any character outside
`[A-Za-z0-9_-]` becomes `_` (runs collapse to one), lowercased (a
cosmetic normalization removing an inconsistency case-insensitive
filesystems already can't see, not itself the safety mechanism —
`candidate_index` is), bounded to 80 characters so a pathological
identifier can't meaningfully threaten Windows' `MAX_PATH` even with
sharding's extra directory depth, falling back to a fixed placeholder
if an identifier sanitizes to nothing.

All three retention mechanisms route through this one shared helper:
the four `_preserve()` call sites inside `_execute_candidate_pipeline`
now pass `_retention_subdir(keep_raw_docking_output/keep_prepared_inputs,
candidate_index, identifier)` instead of `root / identifier`;
`--keep-complexes` required a small, deliberately narrow addition to
`ComplexWriter.write()` — a new optional `destination_directory`
parameter (`writer.py`), defaulting to `None` (preserving this
general-purpose class's exact existing behavior for every OTHER
caller — `build`/`batch`/`interactions`/`screen` all use `ComplexWriter`
with no `candidate_index` concept at all, and were never touched) — so
sharding is entirely `RunEngine`'s own opt-in usage of a small,
backward-compatible extension point, not a change to a shared class's
default contract.

**Sharding scheme evaluated and chosen, alternatives rejected.**
Candidate-index-based two-level sharding (`{index // 1000:04d}/`)
chosen over: hash-based sharding (rejected — no benefit over an
already-unique, already-computed index; harder for a human to predict
which bucket a compound landed in) and fixed-size-bucket-by-count-at-
write-time (rejected — equivalent to index-bucketing with extra,
unneeded bookkeeping to maintain a separate counter).

**Backward compatibility — a real, accepted cost, documented rather
than flagged.** Today's flat `<keep_dir>/<identifier>/` layout changes
for every user. This is deliberately NOT hidden behind an opt-in flag:
per the project owner's own framing, this is a bug fix (silent data
loss), not a new capability — preserving the old layout as a
selectable option would just let users opt back into the collision.
Documented in `docs/USAGE.md`'s new "Retained-output layout" section
(§8a) with the exact glob-pattern migration a user with an existing
script needs (`<keep_dir>/*/` → `<keep_dir>/**/`).

**Resume + sharding interaction — verified before implementation, per
the project owner's explicit request, then re-verified empirically
after.** Resume already filters `filtered_indices` to exclude
already-`completed` `candidate_index` values *before* the per-compound
loop starts (DD-058E) — since `_preserve()`/`ComplexWriter.write()`
calls only ever happen inside that loop, a resumed run structurally
cannot call either for an already-completed index, regardless of
whether the layout is flat or sharded. Confirmed both by direct code
inspection (this entry's own evidence) and by a real integration test
(`test_real_resume_appends_into_sharded_layout_without_touching_prior_shards`)
that induces a genuine crash mid-run, then resumes, and asserts every
file that existed before the resume is still present with
byte-identical content — resume appends new shard directories, it
never rewrites, moves, or re-copies existing ones.

**Manifest and preflight fixes (smaller, mechanical, same audit).**
`RunStageDetail.output_paths` gained `keep_prepared_inputs`/
`keep_raw_docking_output` (only `keep_complexes` was ever recorded
before — a real gap: a user reviewing a manifest months later had no
record of whether/where raw docking output or prepared inputs were
retained), same "absence means disabled, resolved path means enabled"
convention `keep_complexes` already established. `--keep-*` roots now
participate in `run()`'s existing `check_output_collisions`/
`check_existing_outputs` preflight — previously exempt, the one class
of Dock2MD-written output that could silently merge into
already-existing content while every other output got upfront
protection. Per the project owner's own framing ("everything written
automatically should participate in the same overwrite/collision
policy... users shouldn't have one class of outputs protected and
another silently merged"), this is the FULL policy (both checks), not
collision-detection alone — a fresh (non-`--overwrite`,
non-`--resume`) run now refuses if a named `--keep-*` directory already
exists, exactly like `interactions_csv` already does.

**Explicitly NOT changed, findings confirmed as non-issues by the
audit.** Sequential/parallel/timeout workspace cleanup (all verified
safe, unchanged). Resume's interaction with already-retained output
(no duplication found). Most existing provenance fields (already
adequate post-DD-058F1). General cross-platform path handling beyond
the sanitization/sharding fix above.

**Rejected alternatives (explicitly recommended against by the
audit, endorsed without change).** Streaming
`resume.read_completed_candidates` instead of loading the full summary
CSV into memory — real implementation complexity (would need to
restructure the malformed-trailing-row-tolerance logic, which
currently relies on knowing which row is last) for a one-time, bounded
(~500MB at 1M-compound scale) cost that is not a demonstrated
bottleneck; revisit only if DD-058G's real large-scale validation
measures an actual problem. Engineering around the bounded
`BrokenProcessPool` orphaned-workspace leak (at most one or two stray
temp directories per run, holding only transient files) — a
documentation note (added to `docs/USAGE.md`) is proportionate; a
crash-handler mechanism to externally track and clean up worker
workspaces would be disproportionate engineering for the actual risk.
A `--no-shard` backward-compatibility flag for `--keep-*` layout —
rejected as a category error: this is a bug fix, not a capability
toggle, and a flag would let users opt back into silent data loss.

**Evidence.** `src/dock2md/run_engine.py` (`_sanitize_identifier_for_filesystem`,
`_retention_subdir`, all 8 `_preserve()` call sites, the `--keep-complexes`
call site, `output_roles`/preflight registration, `output_paths`
additions), `src/dock2md/writer.py` (`ComplexWriter.write`'s new
optional `destination_directory` parameter). New tests: `tests/unit/
test_run_engine_retention.py` (18 cases — sanitization edge cases,
sharding/disambiguation logic in isolation, the extended preflight,
manifest field wiring); `tests/integration/test_run_engine_retention_real.py`
(renamed from `test_run_engine_retention.py` by DD-058H — see that
entry) (2 real-Vina cases — duplicate identifiers no longer collide across
all three retention mechanisms; a real crash-then-resume proves
sharded content is appended to, never rewritten). Existing `--keep-complexes`
integration tests (`test_run_engine.py`, `test_workflow_pipeline.py`)
updated from flat to recursive glob patterns to match the new layout
— a real, expected behavior change, not a regression; all pass.
`tests/unit/`: 1123 passed (up from 1105), 2 skipped. `tests/regression/`:
24 passed, unchanged. `tests/integration/`: 128 passed (up from 126,
+2 new real retention tests), including every existing `--keep-*`
test updated to the new layout. Zero regressions.

**Consequence.** The DD-058F2 checkpoint was not split — per the
audit's own explicit judgment (endorsed by the project owner without
change), there was exactly one genuinely independent, risky piece of
work (the sharding/correctness fix); the manifest and preflight
additions were small, mechanical, low-risk additions landing in the
same checkpoint. `docs/V1_RELEASE_CRITERIA.md`'s remaining DD-058F2
scope item moves to Done. Next in the DD-058 series: **DD-058G**
(closing large-scale validation against DD-058B through DD-058F2
together — stress/interruption/resume/failure-recovery tests, a
million-compound simulation if not an actual million-compound run).
DD-059A (interaction/fingerprint correctness audit) remains an
independent sibling, not blocked by this entry.

## DD-058G — [VALIDATED — no code change] Whole-subsystem large-scale validation audit

**Status: RESEARCH-ONLY VALIDATION AUDIT — no code changes, no files
modified.** The closing checkpoint of the DD-058 execution-engine
series: a comprehensive stress/scale audit of the whole stack
(DD-058B through DD-058F2 together, not any one piece in isolation),
run strictly as validation rather than optimization — the project
owner's explicit framing going in was that this checkpoint's job was
to find real problems with evidence, not manufacture work.

**Scope.** Ten sections covering subprocess timeout behavior under
real load, parallel-execution correctness at scale, checkpoint/resume
integrity across interruption patterns, retention-directory sharding
under large N, manifest/provenance completeness, binary-resolution
cost, memory behavior of the ranking engine, filename/path safety,
cross-platform (WSL2-primary) behavior, and an explicit, required,
unhedged production-readiness verdict statement.

**Findings — zero P0 blockers.** Nothing found rises to "blocks a
confident 10k–1,000,000-compound run." Two real, measured P1 findings:

- **P1 — `resolve_binary()` has no caching.** Every runner's
  `execute()` called it fresh, once per compound, each call doing a
  real `shutil.which()` PATH re-scan. Measured directly (not
  estimated): an initial N=2,000-call sample and a follow-up
  N=100,000-call background measurement independently agreed at
  ~28,900 µs/call average, extrapolating to **~8 hours of pure
  PATH-rescan overhead on a real 1,000,000-compound run** — worst on
  WSL2, Dock2MD's own officially-supported platform (`docs/
  V1_RELEASE_CRITERIA.md`'s cross-platform tier).
- **P1 — `ComplexWriter.write()`'s filename construction still uses
  the raw, unsanitized identifier.** DD-058F2 sanitized the
  *directory*-sharding side of `--keep-*` retention
  (`_retention_subdir`) but never reached this class's own *filename*
  construction — a real, reproducible gap in the same bug class
  DD-058F2's own audit found: an identifier containing `/` silently
  creates unintended nested directories, and an unbounded-length
  identifier can push the full path past Windows' `MAX_PATH`. Affects
  every caller of `ComplexWriter` (`build`/`batch`/`interactions`/
  `screen`/`run`), not just `RunEngine`'s retention path — DD-058F2
  only reached the one call site it was scoped to fix.

**Explicitly deferred, not treated as blocking.** The ranking engine's
full in-memory candidate/score structures measured at ~3.5 GB at
1,000,000-compound scale (real `tracemalloc` profiling, not
estimated) — a real number, but not a demonstrated problem at the
memory scale of the machines Dock2MD actually targets; the project
owner explicitly declined to optimize this without a real benchmark
showing it as an actual limitation. Two smaller P2 items (a reorder
buffer, streaming summary-file loading) — classic "optimize when
needed," left alone. A related raw-identifier path in
`interactions_engine.py`'s `--keep-plip-output` destination
(`self.config.keep_plip_output / f"{identifier}_pose{pose}"`, line
893) was outside this audit's examined surface — flagged here as a
known, deferred instance of the same bug class for a future
checkpoint, not fixed under DD-058G or DD-058H.

**Verdict.** Dock2MD's execution engine (DD-058B–DD-058F2) is sound
for confident production use at 10,000–1,000,000-compound scale.
Neither P1 finding is a correctness blocker on its own — the binary-
cache cost is pure wasted wall-clock time, not incorrect output, and
the filename gap requires a pathological identifier to trigger — but
both are real, and closing them cleanly before declaring the
execution engine finished was judged worth one final, tightly-scoped
checkpoint rather than carrying them forward as open findings.

**Consequence.** No `docs/V1_RELEASE_CRITERIA.md` item changes state
from this audit alone (validation only, no code). Directly motivates
**DD-058H** (binary-resolution caching + complete filename
sanitization), the checkpoint that closes the DD-058 series.

## DD-058H — [IMPLEMENTED] Binary-resolution caching and repository-wide filename sanitization (execution engine closed)

**Status: IMPLEMENTED.** The final, deliberately tightly-scoped
checkpoint closing the DD-058 execution-engine series: fix DD-058G's
two measured P1 findings, add tests proving both, update docs — and
explicitly nothing else. Per the project owner's own framing: "It's
really a polish checkpoint... cache binary resolution, complete
filename sanitization, tests, docs if necessary. Then close the
execution engine."

**Decision 1 — binary-resolution caching, module-level
`functools.lru_cache`.** The project owner asked one question before
implementation: where should the cache live — module-level,
`BuildEngine`, runner, or worker-local? Their own stated instinct was
worker-local, "no shared mutable global state," consistent with the
rest of DD-058's concurrency design. Resolved by direct inspection
rather than by picking a location and hoping: `ProcessPoolExecutor`
workers are genuinely separate OS processes with separate memory —
already empirically proven by DD-058D's own real `os._exit()` crash
tests — so a plain module-level `@functools.lru_cache(maxsize=None)`
on `resolve_binary(name, *, override=None)` (`docking_runner.py`) is
*already* worker-local with zero explicit plumbing: each worker
process gets its own independent cache purely as a consequence of
process isolation, with no shared mutable state across workers.
Cache key is `(name, override)`, not `name` alone — a different
override for the same binary name must not return a stale resolution
(proven by `test_resolve_binary_cache_distinguishes_different_overrides`).
`functools.lru_cache` never caches a raised exception, so a failed
resolution is never permanently poisoned — a transient PATH problem
on one call doesn't block every later retry.

**Decision 2 — filename sanitization completed, not duplicated.**
Per the project owner's explicit framing: "It isn't just Windows
compatibility. It's another manifestation of the same principle
established in DD-058F2: user identifiers are descriptive metadata,
not filesystem paths. If one remaining code path still uses raw
identifiers, then DD-058F2 is only partially complete." The
sanitizer (`sanitize_identifier_for_filesystem`) moved from a local
`run_engine.py` helper to a new public function in `writer.py` — the
correct non-circular home, confirmed by direct import-graph
inspection: `writer.py` is a true leaf module (imports only
`.exceptions`/`.models`), while `run_engine.py` already depends on it
transitively via `engine.py`. `ComplexWriter.write()`'s filename
construction now calls it (`f"{safe_identifier}_pose{pose}_{suffix}.pdb"`
instead of the raw `identifier`) — a deliberate, universal fix
affecting every caller of this class (`build`/`batch`/`interactions`/
`screen`/`run`), not just `RunEngine`'s retention path, matching the
project owner's instruction that the principle be applied completely.
`run_engine.py`'s `_retention_subdir` now imports the shared function
instead of maintaining its own duplicate copy.

**Decision 3 — repository-wide sweep, requested before commit, found
six more violations of the same invariant.** Before approving the
commit, the project owner asked for one more check: grep the entire
repository for any remaining filename/path construction that
interpolates an identifier without routing through the shared
sanitizer, framing the checkpoint's real deliverable as an invariant
("any filesystem path derived from a user/library identifier must be
sanitized before becoming part of a path"), not a fixed list of call
sites. The sweep did **not** come back clean: all five docking-engine
runners' `prepare_ligand()` (`vina_runner.py`, `smina_runner.py`,
`gnina_runner.py`, `autodock4_runner.py`, `rdock_runner.py`) and
`RunEngine`'s own `reference_sdf` workspace path (`run_engine.py`)
built a per-compound temp-workspace filename directly from the raw
identifier — the same bug class as `ComplexWriter`, found by the same
pattern the checkpoint had just fixed there.

**This variant is worse than `ComplexWriter`'s.**
`PreparedLigand.write_sdf` (`ligand_preparer.py`) never calls
`mkdir(parents=True)`, so a `/`-containing identifier doesn't silently
create an unwanted subdirectory (it fails with an opaque RDKit error,
still isolated per-compound by existing failure handling) — but an
identifier containing `../` segments produces a path that, when
opened, walks *out of* the per-compound `tempfile.mkdtemp()` workspace
to whatever already-existing ancestor directory those segments land
on, writing the SDF/PDBQT file there instead. A real path-escape, not
a cosmetic issue, and strictly more severe than the bug this
checkpoint was originally scoped to fix. Per the project owner's own
framing, this was folded directly into DD-058H rather than split into
a DD-058I: "the same root bug appearing in additional call sites...
not a feature extension or scope creep."

**Fix: identical pattern, one line per site.** Each of the six sites
now computes `safe_identifier = sanitize_identifier_for_filesystem(...)`
before building the workspace path — `rdock_runner.py` is the one
exception needing care: `heavy_only.SetProp("_Name", ligand.identifier)`
correctly keeps the *raw* identifier (chemistry metadata written
inside the SD file, not a path), only the `out_path` filename is
sanitized. Proven with a new test file
(`tests/unit/test_runner_ligand_filename_sanitization.py`, 15 cases —
3 malicious identifiers `["../../../evil", "a/b/c", "x"*500]` × 5
runner classes) asserting the resulting path's parent, after
`.resolve()`, is still exactly the intended workspace directory — not
merely that the string looks sanitized.

**Repository-wide sweep confirmed clean after the fix.** Re-run after
the six fixes: `grep`-based checks for `workspace / identifier`,
`Path(..., identifier)`, `identifier + "..."`, `os.path.join(...,
identifier)`, and every `f"...{...identifier...}..."` pattern across
`src/dock2md/*.py` found no remaining path construction from a raw
identifier, with exactly one intentional exception (below). Every
other identifier-attribute usage found is a dict/set key, error
message, CSV cell value, dataclass field, sort key, or `SetProp`
chemistry metadata — none a filesystem path.

**Explicitly out of scope, flagged not fixed.**
`interactions_engine.py`'s `--keep-plip-output` destination (line
893, `self.config.keep_plip_output / f"{identifier}_pose{pose}"`) has
the same raw-identifier vulnerability class, for a different feature
DD-058G's audit did not examine. Left unfixed here to honor the
project owner's explicit "tightly scoped... shouldn't become another
DD-058A-sized effort" instruction — a known, deferred finding for a
future checkpoint, not silently missed. This is now the **one and
only** remaining instance of the pattern in the repository, confirmed
by the sweep above.

**A real test-pollution bug found by actually running the suite, not
assumed safe.** Adding the cache broke
`test_meeko_prepare_flexible_receptor_pdbqt_missing_meeko_raises_clean_error`:
an earlier test in the same pytest process
(`test_meeko_prepare_flexible_receptor_pdbqt_real`) had already
cached a real successful resolution for `"mk_prepare_receptor.py"`,
silently bypassing this test's `monkeypatch.setattr(shutil.which, ...)`
simulation of a missing binary. Fixed with explicit
`resolve_binary.cache_clear()` calls bracketing the test. Caught only
by running the full file, not by reasoning about the 3 direct
`resolve_binary` tests in isolation — consistent with this project's
standing discipline of verifying empirically rather than assuming a
change is safe.

**A real regression found by running the full integration suite.**
`tests/integration/test_run_engine_retention_real.py`'s
`test_real_duplicate_identifiers_no_longer_overwrite_retained_output`
(written for DD-058F2) globbed for `DUPLICATE_pose*_complex.pdb`
against an identifier of `"DUPLICATE"` — DD-058H's lowercasing broke
this glob (`duplicate_pose*_complex.pdb` on disk), the test's
directory-sharding assertions were unaffected. Fixed by updating the
glob pattern to match the new, deliberately-lowercased filename; no
production code changed as a result of this fix.

**A real CI-only failure, unrelated to this checkpoint's own changes,
caught only once these commits actually reached CI.** DD-058A through
DD-058F2 had accumulated locally, unpushed, for the whole series —
this checkpoint's push was the first time any DD-058 commit ever ran
against GitHub Actions' `python -m pytest tests/` (the whole tree
collected in one process). That immediately surfaced a real,
pre-existing DD-058F2 bug: `tests/unit/test_run_engine_retention.py`
and `tests/integration/test_run_engine_retention.py` shared an
identical basename. Every other unit/integration test pairing in the
repository already used distinct names (`test_gnina_runner.py` /
`test_gnina_runner_real.py`, `test_run_engine_parallel_helpers.py` /
`test_run_engine_parallel.py`) — confirmed by a repo-wide duplicate-
basename check, this was the ONLY collision anywhere in `tests/`.
With no `__init__.py` anywhere in the test tree, pytest's rootless
import mode has no way to tell two identically-named modules in
different directories apart once both are collected in the same
session — invisible when running `tests/unit/` and `tests/
integration/` as separate invocations (this project's own local
verification habit), only surfacing when the whole tree runs as one,
exactly what CI does and what the local verification for every prior
DD-058 checkpoint never happened to replicate. Fixed by renaming the
integration file to `test_run_engine_retention_real.py`, matching the
`_real` suffix this repository already uses elsewhere for real-binary
integration tests (`test_gnina_runner_real.py`) — zero behavior
change, `git mv` preserved history.

**Evidence.** `src/dock2md/docking_runner.py` (`resolve_binary`
cache), `src/dock2md/writer.py` (`sanitize_identifier_for_filesystem`
moved here, `ComplexWriter.write` filename fix), `src/dock2md/
run_engine.py` (`_retention_subdir` now imports the shared function,
`reference_sdf` workspace path sanitized), `src/dock2md/vina_runner.py`/
`smina_runner.py`/`gnina_runner.py`/`autodock4_runner.py`/
`rdock_runner.py` (`prepare_ligand()` workspace filename sanitized in
each). New tests: `tests/unit/test_docking_runner.py`
(`test_resolve_binary_caches_by_name_and_override`,
`test_resolve_binary_cache_distinguishes_different_overrides`, plus
the `cache_clear()` fix to the pre-existing missing-binary test); new
`tests/unit/test_writer.py` (sanitization edge cases moved from
`test_run_engine_retention.py`, plus three new tests specifically
proving the `ComplexWriter` bug fix: path-separator escape
prevention, filename length bounding, normal-case preservation); new
`tests/unit/test_runner_ligand_filename_sanitization.py` (15 cases —
3 malicious identifiers × 5 runner classes, real RDKit molecules,
proving the resulting workspace path can never resolve outside the
intended per-compound temp directory). `tests/unit/`: 1143 passed, 2
skipped (up from 1123). `tests/regression/`: 24 passed, unchanged.
`tests/integration/`: 128 passed (one pre-existing test updated for
the lowercasing behavior change, zero production regressions),
including real-Vina retention/resume tests and real docking runs
through all five re-sanitized engine adapters.

**Consequence.** The DD-058 execution-engine series is closed. Every
P0 and P1 finding from DD-058A through DD-058G has been addressed or
explicitly, transparently deferred with a stated reason (the ~3.5 GB
ranking-memory figure, the two P2 items, and `interactions_engine.py`'s
`--keep-plip-output` raw-identifier gap — now the repository's one
and only remaining unsanitized-identifier-to-path instance, confirmed
by a repository-wide sweep). `docs/V1_RELEASE_CRITERIA.md`'s
large-library-behavior item is updated to reflect DD-058G's real
measurement. Per the project owner's own sequencing: DD-059A
(interaction/fingerprint correctness audit) begins next.

## DD-059A — [VALIDATED — no code change] Interaction/fingerprint correctness audit

**Status: RESEARCH-ONLY AUDIT — no code changes, no files modified,
confirmed via `git status` at the end of the audit.** The first
checkpoint after DD-058's execution-engine series closed, per the
project owner's own required-for-v1.0 sequencing (`docs/
V1_RELEASE_CRITERIA.md`): "ranking depends on it directly — 'no
changes needed' is an acceptable outcome, but the audit itself must
happen." Same discipline as DD-058A/DD-058G: evidence-grounded,
explicit unhedged verdict, no manufactured findings.

**Foundation, confirmed by direct inspection first.** Dock2MD's
interaction detection is a real wrapper around the installed **PLIP
3.0.0** library (`plip_runner.py` calls `PDBComplex`/`analyze()`/
`BindingSiteReport` directly, DD-007/DD-023) — not a bespoke
geometric reimplementation. This reframes the audit: "scientific
correctness" of hydrogen bonds/π-stacking/salt bridges/etc. is
primarily a question of whether PLIP's own defaults are used
unmutated (confirmed: zero `plip_config` mutations anywhere in the
repository) and whether PLIP's methodology still reflects literature
consensus, not about auditing bespoke code. The genuinely
Dock2MD-authored surface — and therefore where an implementation bug
was actually likely to live — is the fingerprint layer
(`fingerprint.py`, `fingerprint_dataset.py`, in-worker fingerprint
construction in `run_engine.py`), where deepest scrutiny was spent.

**Confirmed correct, by real evidence, not code reading alone.**
Ran the actual `plip_runner.py` wrapper against a real fixture
(`tests/fixtures/cid3152`) and compared its output directly against
raw, standalone PLIP `PDBComplex`/`BindingSiteReport` output on the
identical file — exact match, zero data loss or miscounting in the
wrapper. Ran the actual fingerprint-construction → CSV-serialization
path three times in separate subprocesses with different
`PYTHONHASHSEED` values and different feature-insertion orders —
byte-identical output and `feature_policy_id` every time, because
every serialization site sorts (`sorted(fp.features)`) before writing
or hashing, never iterating the underlying `frozenset` directly.
Answers the four questions this audit was asked to resolve, all
empirically: identical complexes cannot produce different
fingerprints; equivalent interaction sets cannot hash differently;
fingerprints are invariant to atom/insertion ordering; duplicates are
removed correctly (plain `set()` accumulation collapses atom-level
PLIP rows to the same residue+type). Ranking-time (`_build_query_
fingerprint`) and offline fingerprint construction share one
`canonical_feature_key` implementation — no second, driftable
parallel path.

**The one real finding with actual user-facing impact.** Water-bridge
and metal-coordination interactions are **structurally impossible to
detect under Dock2MD's default settings.** `ProteinParser` strips
every `HETATM` record (crystallographic waters, metal ions,
cofactors) unless `--include-hetatm` is passed (default `False` on
every command); PLIP is therefore never given the atoms these two
categories require. Before this audit, this flag had zero CLI help
text anywhere and was never explained in `docs/USAGE.md` — a user
reading Dock2MD's own feature description of "8-category PLIP
interaction detection" would reasonably assume all 8 work by default.
This is a documentation/discoverability gap, not an incorrect-output
bug: the six other categories (hydrogen bonds, hydrophobic contacts,
π-stacking, π-cation, salt bridges, halogen bonds) are fully available
by default and unaffected.

**Two smaller, real caveats, not bugs.** Fingerprints are
deliberately residue-level (`chain:residue:interaction_type`), so two
distinct poses of a symmetric ligand — or two distinct binding modes
in a symmetric/pseudo-symmetric pocket — that happen to contact the
same residue set with the same interaction types produce identical
fingerprints; an inherent granularity tradeoff already partially
documented (`docs/USAGE.md` §13.F pre-dates this audit) but not
previously connected explicitly to the symmetric-pose case.
Alternate-location (altloc) atoms are parsed and preserved but never
filtered anywhere in the codebase (confirmed via repo-wide grep) —
every physical altloc copy passes through to docking preparation and
PLIP unfiltered, undocumented as a limitation before this audit.

**Zero implementation bugs found.** Everything probed either checked
out under real evidence or reduced to a documentation/coverage gap,
never incorrect output.

**Honest gaps, flagged rather than papered over.** Ranking-path
fingerprint determinism across `workers=1` vs `workers>1` rests on
code-level reasoning (shared implementation with the already-proven-
deterministic offline path), not the same empirical bar DD-058D/E set
for interaction records themselves — the existing real parallel-
determinism test never configures a workflow with ranking active, so
it never directly exercises `_build_query_fingerprint` across worker
counts. Comparison against ProLIF/ODDT/BINANA/Arpeggio is
literature-based only (none are installed in this environment; PLIP
is the only real interaction-detection backend present or integrated,
per DD-023). `tests/fixtures/` has essentially one real receptor-
ligand system reused throughout the suite — DD-054D's own real
structural-diversity survey (kinase, metalloprotein, covalent
inhibitor, protease, real RCSB pulls) was never leveraged to validate
interaction-detection *correctness* specifically (only autobox
ligand-*identification*), and has zero GPCR/membrane-protein coverage.
Cross-platform (Windows/macOS) reproducibility cannot be tested from
this Linux/WSL2 environment.

**Explicitly not proposed, restraint matching DD-058G's own
precedent.** No checkpoint proposed for altloc filtering, covalent
docking support, or building a new structural-diversity benchmark
suite — none rose to a level with evidence of actual (as opposed to
theoretical) user impact, and manufacturing checkpoints to fill a
template would violate the same restraint the project owner praised
in DD-058G.

**Verdict.** Not yet fully at the stated success criterion
("understand the scientific validity, limitations, reproducibility,
and benchmarking status... well enough to define the remaining work
before a publication-quality v1.0") — specifically because the
water/metal default-off behavior was previously undocumented, no
empirical structural-diversity validation of interaction *correctness*
exists, and the ranking-path determinism claim doesn't yet meet this
project's own established empirical bar. But the gap is narrow: the
fingerprint layer itself (hashing, ordering, deduplication, policy
provenance) is confirmed correct by real evidence, and the PLIP
wrapper introduces no fidelity loss. Closing what remains is a small,
well-scoped documentation checkpoint (DD-059B) plus an optional future
benchmark-diversity effort — not a redesign.

**Consequence.** Directly motivates **DD-059B** (documentation-only:
`--include-hetatm` CLI help text and USAGE.md coverage, the
symmetric-pose fingerprint caveat, altloc pass-through behavior).

## DD-059B — [IMPLEMENTED] Interaction-limitation documentation (water/metal, fingerprint granularity, altloc)

**Status: IMPLEMENTED, documentation-only.** Closes DD-059A's one
finding with real user-facing impact. Per the project owner's explicit
scope: "No implementation. No new flags. No behavioral changes." —
zero lines of `src/dock2md/*.py` logic changed; only `--include-hetatm`'s
existing five `argparse` definitions gained `help=` text (previously
none), and `README.md`/`docs/USAGE.md` gained explanatory prose. No
existing behavior altered for any user.

**CLI help text.** All five `--include-hetatm` definitions
(`build`/`batch`/`interactions`/`screen`/`run` in `cli.py`) — none had
`help=` text before this checkpoint — now carry identical text
explaining what the flag retains and, specifically, that it's required
for `water_bridge`/`metal_complex` detection. Verified by rendering
`dock2md <cmd> --help` for all five commands.

**`docs/USAGE.md`.** §1 (Core Concepts)'s "PLIP interaction records"
bullet now notes the water/metal exception inline. §7's feature-policy
section clarifies that "all 8 known interaction types" describes what
the *feature policy* permits, not which types actually appear in a
given `interactions.csv` — a dataset built without `--include-hetatm`
simply has zero water/metal rows to include, not a restriction. §13
(Scientific-use warnings) gained two new items: **H** (water-bridge/
metal-coordination requires `--include-hetatm`, the other six
categories unaffected) and **I** (altloc atoms parsed and preserved,
never filtered). Existing item **F** (residue-level fingerprint
granularity) extended to explicitly name the symmetric-ligand/
symmetric-pocket collision case DD-059A identified, plus practical
guidance (compare poses directly or inspect raw PLIP records if
pose-level discrimination matters).

**`README.md`.** The "PLIP protein-ligand interaction analysis" key
capability bullet gained a parenthetical pointing to the
`--include-hetatm` requirement and `docs/USAGE.md` §13, rather than
letting the unqualified "PLIP protein-ligand interaction analysis"
phrasing imply all categories are available by default.

**Evidence.** `src/dock2md/cli.py` (5 `help=` additions),
`README.md`, `docs/USAGE.md` (§1, §7, §13.F/H/I). No test changes
needed (help text is not asserted anywhere in the test suite;
confirmed via `grep` for `include-hetatm` and `include_hetatm` across
`tests/`). Full suite unaffected: `tests/unit/`: 1143 passed, 2
skipped, unchanged from DD-058H. `python -m pytest tests/` (CI's exact
invocation) confirmed green after this checkpoint.

**Consequence.** Per the project owner's own explicit framing: "I
would stop touching interactions unless a real bug appears." DD-059A
found none. The interaction/fingerprint subsystem is closed alongside
the DD-058 execution-engine series. Completed major subsystems as of
this checkpoint: docking workflow, flexible docking, property
filtering, ADMET filtering, parallel execution, resume/checkpointing,
interaction engine, and now its own documented limitations. Next per
the project owner's proposed sequence: **DD-060A** (whole-product
usability/repository audit), then publication-quality outputs, then MD
automation, then DD-057 (engineering roadmap refresh).

## DD-060A — [VALIDATED — no code change] Whole-product usability and v1.0-readiness audit

**Status: RESEARCH-ONLY AUDIT — no code changes, no documentation
edits, no commits, confirmed via `git status` at the end of the
audit.** Explicitly not another architecture review — DD-058
(execution engine) and DD-059 (interaction/fingerprint correctness)
already covered implementation correctness. This checkpoint evaluates
the product experience end to end: Discover → Install → Understand →
Configure → Run → Interpret outputs → Reproduce → Publish, as an
experienced computational chemist installing Dock2MD for the first
time and deciding whether to adopt it.

**A. High-impact usability issues, both real and reproduced live.**

- **No way to point Dock2MD at a non-default docking-engine binary,
  from either the CLI or workflow YAML.** `resolve_binary()`'s own
  docstring already states the override mechanism exists precisely
  because real engine binaries commonly live outside `PATH` (separate
  conda envs, hand-compiled installs) — but grep across `cli.py` found
  no `--vina-bin`-style flag, and `workflow_config.py`'s
  `_ENGINE_RUNNER_OPTIONS` allow-list contained no binary-path key for
  any of the 5 engines. Reproduced live: a bad-config YAML's "allowed
  keys" list under `docking:` confirmed no such key exists anywhere.
- **A missing/typo'd receptor file crashes with a raw, unhandled
  Python traceback**, reproduced live via `dock2md run --config` with
  a nonexistent receptor and no explicit box (the default, most common
  box mode). Directly contradicts `docs/INSTALL.md` §F's own stated
  standard ("never a raw traceback") and hits on the single most
  common first-run mistake.

**B. Polish opportunities, deliberately kept short.** `workflow_config.py`
never uses this project's own `fix_suggestion=` error convention (0 of
87 raise sites) despite being the module a new user's first YAML
mistake actually lands in. `docs/USAGE.md` has no internal
table-of-contents despite 2,247 lines / 13 sections. `README.md`'s
capability list is dense enough to exhaust a real first-time reader's
five-minute budget before reaching "how do I run this," though the
opening two paragraphs are already good. The 4th YAML template
(`workflow_property_ranking.yaml`) is invisible from `dock2md init
--help`. Zero citation guidance exists anywhere for Dock2MD or its
real scientific dependencies (PLIP, RDKit, Vina/Smina/GNINA/AutoDock4/
rDock, ADMET-AI). `docs/examples/` has exactly one file (config only,
no data) — no single runnable end-to-end example exists.

**C. Already excellent — explicitly named so it is not "fixed"
unnecessarily.** `docs/INSTALL.md` is the template the rest of the
product's docs should read like (platform tiering stated up front,
exact ordered steps, real cause-and-effect for every gotcha, not just
assertion). CLI help-text coverage is 100% across all 123
`add_argument` call sites (programmatically checked, not sampled) —
DD-059B's fix was complete, not partial. YAML templates are
well-commented, and the minimal → standard → advanced tiering is a
real, sensible on-ramp. `EVIDENCE_LEDGER.md`/`DESIGN_DECISIONS.md` are
correctly, explicitly self-scoped as internal — no real duplication
problem with user-facing docs.

**D. Intentionally left alone, recorded so it isn't re-raised.**
`workflow_property_ranking.yaml` not being wired into `--template` is
a deliberate, already-documented design choice (`docs/USAGE.md` §8b) —
only its discoverability from `--help` is a real gap, not the design
itself. `docs/DHODH_TOP20_BENCHMARK.md` already correctly self-labels
as draft, not a citable methods template. DD-059A's `--include-hetatm`/
fingerprint-granularity documentation re-verified still accurate.

**E. Proposed follow-up — one checkpoint, not several.** **DD-060B**:
docking-engine binary discoverability + first-run error hardening,
directly closing both §A findings. Everything in §B explicitly NOT
proposed as a checkpoint — bundling it in would violate this project's
own established "one well-scoped checkpoint over several small ones"
preference (DD-058G/DD-059A precedent), and none of it blocks or
meaningfully confuses a user the way §A's two findings do.

**Consequence.** Directly motivates **DD-060B**.

## DD-060B — [IMPLEMENTED] Docking-engine binary discoverability and first-run error hardening

**Status: IMPLEMENTED.** Closes both of DD-060A's §A findings. Per
the project owner's explicit scope: expose an already-implemented
capability (no new binary-discovery logic, no new PATH-searching
behavior), and hunt down every raw-traceback-producing user-supplied-
file boundary — not just the receptor case the audit happened to
reproduce first, per the project owner's own explicit scope expansion:
"Don't stop at the receptor if the same raw traceback pattern appears
elsewhere... it's worth checking the other user-supplied files too."

**Part 1 — binary-path override, exposed through the workflow YAML,
no CLI flag.** `_ENGINE_RUNNER_OPTIONS` (`workflow_config.py`) gained
one key per real executable each engine's runner constructor already
accepted as an optional override kwarg (`vina_bin`/`smina_bin`/
`gnina_bin`/`autodock4_bin`+`autogrid4_bin`+`mk_prepare_receptor_bin`/
`rbcavity_bin`+`rbdock_bin`+`obabel_bin`) — zero new discovery logic,
purely exposing `get_docking_runner(**kwargs)`'s already-existing,
already-documented passthrough (its own docstring already named
"binary-path overrides for any of them" as a supported use case).
YAML-only, matching every other engine-tuning knob in this section
(`exhaustiveness`/`num_modes`/`ga_run`/etc. are also never CLI flags)
— confirmed by grep that none of them appear in `cli.py` either.
New `_require_string` validator (mirroring `docking.timeout`'s own
DD-058B precedent: a wrong-type YAML value would otherwise reach
`Path(override)` inside `resolve_binary()` and raise a raw `TypeError`
instead of a clean `WorkflowConfigError` at load time). `_DOCKING_KEYS`
(the top-level allow-list gating entry into the per-engine check at
all) updated in lockstep — a real, easy-to-miss second location, since
it is a manually-duplicated literal set, not derived from
`_ENGINE_RUNNER_OPTIONS`'s own union.

**A real bug found and fixed while implementing Part 1:**
`resolve_binary()`'s override path had a latent, unrelated
executable-permission bug, found while verifying the override
mechanism end to end. `shutil.which(override)` correctly returns
`None` for a path that exists but lacks the execute bit — the OLD
fallback (`Path(override).is_file()`) never checked executability, so
a non-executable file silently "resolved" successfully anyway, only
to fail later with a raw `PermissionError` deep inside
`subprocess.run`. Fixed to distinguish "missing entirely" from "exists
but not executable," the latter naming the exact `chmod +x` fix.
Verified against every case the project owner explicitly asked for:
absolute path, relative path, a path with embedded spaces, a symlink,
a nonexistent path, and a permission-denied (non-executable) path —
all six behave correctly, six real tests added.

**Part 2 — first-run error hardening, audited and fixed at every
user-supplied-file boundary, not just the receptor.** The real root
cause behind DD-060A's reproduced traceback: `RunEngine`'s box-
resolution code (receptor-centroid default, reference-ligand autobox,
receptor-embedded autobox) and `workflow_config.py`'s config-load-time
receptor-residue-index resolution all do their OWN raw file reads,
entirely bypassing `build`/`batch`/`interactions`/`screen`'s already-
safe, shared `ProteinParser`/`BaseParser.validate()` path (confirmed
by direct trace: that shared path already raised a clean
`FileMissingError` for a missing receptor — the real, deeper bug
found in this audit is that even THAT already-typed exception still
printed a full traceback, addressed below). Six call sites fixed, each
checked exactly where the file is actually about to be read (not
unconditionally at construction — see the design note below):

- `_compute_receptor_centroid` (`run_engine.py`) — the default box
  mode, the exact scenario DD-060A reproduced.
- `identify_receptor_bound_ligand` (`receptor_ligand_extraction.py`)
  — receptor-embedded autobox.
- `read_reference_coordinates` (`reference_box.py`) — reference-
  ligand autobox, the shared dispatch point before any format-specific
  reader runs.
- `_read_receptor_residue_index` (`workflow_config.py`) — config-load
  time, reached whenever eligibility/`ranking.key_contacts`/
  `flexible_docking` need chain resolution; re-raises as
  `WorkflowConfigError` specifically so it inherits `cli.py`'s
  already-existing clean `parser.error()` handling for that exception
  type, rather than needing new plumbing.
- `discover_ligand_candidates` (`ligand_preparer.py`) — a real,
  separate finding from checking "the other user-supplied files too"
  per the project owner's explicit request: a permission-denied or
  directory `--ligands` path (as opposed to a genuinely nonexistent
  one, which is deliberately, correctly treated as a literal SMILES
  string — confirmed as intentional, existing behavior, left
  unchanged) previously reached a raw `open()` inside a format-
  specific loader.
- `BuildEngine.run()`'s single-pose path (`engine.py`) — a second,
  intermediate traceback dump found only by actually reproducing the
  original bug via the CLI, not by reasoning about `main()`'s handler
  in isolation: `build` unconditionally logged a full traceback via
  `logger.exception()` for ANY failure before re-raising, even an
  already-typed, already-clean exception — a redundant dump that
  survived even after the top-level fix below. `run_batch()`'s own,
  separately-audited per-job `logger.exception(...); continue` pattern
  (and three other, similar sites in `interactions_engine.py`/
  `run_engine.py`) were explicitly checked and left untouched — all
  are genuine "log verbosely and continue" per-item failure isolation
  across a whole batch/library, the same already-praised architecture
  DD-058A validated, not a fatal first-run failure path.

**The highest-leverage single fix: `cli.py`'s `main()` top-level
exception handler.** Discovered by reproducing the ALREADY-typed
`FileMissingError` case via `dock2md build` (which already routed
through the protected `ProteinParser` path) and finding it STILL
printed a full traceback — proving the bug was never really "the
receptor path specifically," it was that `main()`'s `except Exception`
branch called `logging.exception()` (always attaches a full traceback)
for every exception uniformly, regardless of whether it was already a
clean, typed, actionable Dock2MD error or a genuinely unexpected
internal bug. Fixed with a new `except Dock2MDError` branch
(`.error()`, no traceback) ahead of the existing `except Exception`
branch (`.exception()`, traceback preserved) — every `Dock2MDError`
subclass across the whole codebase (`WriterError`, `DockingRunnerError`,
`FileMissingError`, `LigandPreparationError`, etc.) benefits
immediately, not just the specific call sites touched above. Genuinely
unanticipated exceptions still get a full traceback — a real internal
bug is never silently hidden, only already-actionable errors are
spared the noise.

**Design note: reactive (point-of-use) checks, not eager
(construction-time) validation — a real regression found and
corrected during implementation.** An earlier version of this fix
validated the receptor unconditionally at the top of
`RunEngine.__init__`, before any box-resolution mode ran. Running the
full unit suite (not just the new tests) surfaced 44 real failures:
a large fraction of this project's own existing unit tests construct
a `RunConfig` with a placeholder receptor path that is deliberately
never created on disk, relying on an explicit `box_center` (which
never reads the receptor for box purposes) plus mocked receptor
preparation to avoid needing a real file. Eager validation broke this
established, legitimate test pattern for scenarios that never actually
touch the file. Corrected by moving each check to the exact point the
file is about to be opened — mirroring `identify_receptor_bound_ligand`/
`read_reference_coordinates`'s own natural per-mode boundaries — which
fixes the real bug (every mode that DOES read the file now fails
cleanly) without being stricter than the old code ever was for modes
that don't.

**Evidence.** `src/dock2md/docking_runner.py` (`resolve_binary`
executable-permission fix), `src/dock2md/workflow_config.py`
(`_require_string`, `_ENGINE_RUNNER_OPTIONS`/`_DOCKING_KEYS` binary
keys, `_read_receptor_residue_index` fix), `src/dock2md/run_engine.py`
(`_require_readable_file`, `_compute_receptor_centroid` fix),
`src/dock2md/reference_box.py` (`read_reference_coordinates` fix),
`src/dock2md/receptor_ligand_extraction.py`
(`identify_receptor_bound_ligand` fix), `src/dock2md/ligand_preparer.py`
(`discover_ligand_candidates` fix), `src/dock2md/engine.py` (`build`'s
single-pose exception handling), `src/dock2md/cli.py` (`main()`'s
`Dock2MDError` branch). New tests: `tests/unit/test_workflow_config.py`
(binary-override acceptance/rejection, 12 cases), `tests/unit/
test_docking_runner.py` (executable-permission fix + absolute/
relative/spaces/symlink/nonexistent cases, 5 new cases),
`tests/unit/test_dd060b_error_hardening.py` (new file, 16 cases —
every fixed call site directly, plus two real subprocess-level CLI
invocations proving no "Traceback" string reaches stdout/stderr for a
missing receptor via `build`/`run`, plus a direct regression guard for
the eager-vs-reactive design correction above). Documentation:
`docs/USAGE.md` (new "Docking-engine binary overrides" subsection,
full key table, override-resolution rules), `src/dock2md/templates/
workflow_advanced.yaml` (commented-out binary-override example,
matching the template's existing style). `tests/unit/`: 1176 passed,
2 skipped (up from 1143). `tests/regression/`: 24 passed, unchanged.
`python -m pytest tests/` (CI's exact single-process invocation):
confirmed green.

**Consequence.** Both of DD-060A's §A findings are closed. Per the
project owner's own instruction, usability work is now deliberately
frozen — not revisited unless a real bug is found, a real user reports
a real problem, or a specific future checkpoint (e.g. DD-057's roadmap
refresh) surfaces a concrete need. Next: publication-quality outputs,
then MD workflow automation, then DD-057.

---

## DD-061A — [VALIDATED — no code change] Complex-generation scientific audit

**Status: RESEARCH-ONLY AUDIT — no code changes, no documentation
edits, no commits, confirmed via `git status` at the end of the
audit.** DD-058/DD-059/DD-060 already covered execution-engine
robustness, interaction/fingerprint correctness, and whole-product
usability. This checkpoint asks a different question, the project's
own stated scientific differentiator: does Dock2MD's complex-
generation pipeline (docked pose -> chemistry reconstruction ->
coordinate transfer -> receptor merge -> output PDB -> MD readiness)
already produce the highest-quality protein-ligand complex realistically
achievable without running MD, and how does it compare to established
tools (Meeko, AutoDockTools, OpenBabel, RDKit's own template-matching,
PyMOL/ChimeraX, Schrödinger Glide/LigPrep, GOLD)?

**A. Confirmed strengths.** The reference-ligand-as-template +
coordinate-transfer architecture (`chemistry.py`: `AtomMapper` ->
`CoordinateTransfer` -> `HydrogenOptimizer` -> `BondOrderPreserver`) is
architecturally the same strategy the AutoDock ecosystem's own modern
tool, Meeko, independently converged on (embed authoritative chemistry,
transfer only coordinates) — and is explicitly superior to OpenBabel's
geometry-guessing bond perception, corroborated both by Dock2MD's own
in-repo evidence (DD-001: geometry-based inference recovered 0/12
aromatic atoms and ~42% wrong bond orders on the real CID 3152 fixture)
and by external literature review conducted during this audit. The
triple-fallback atom-mapping strategy (name -> positional, cross-
checked -> geometry-perceived graph isomorphism, cross-checked), the
bond-order-preservation regression check (on by default), the
per-engine empirical-validation gating for "native chemistry" trust
(rDock validated against one real system, Glide similarly), and the
real-scale DHODH benchmark (94.2% reconstruction success; the 5.8%
failure root-caused to one isolated, already-fixed PDBQT column-parsing
bug, failing loudly via `MissingHeavyAtomError` rather than silently
mismatching) are all confirmed, evidence-backed strengths, not general
praise.

**B. Scientifically questionable areas, evidence-confirmed.**
- No `CONECT` records were ever written for the ligand, despite
  Dock2MD holding a fully bonded RDKit molecule in memory at write
  time — harmless for the GROMACS/AMBER/CHARMM-GUI pathway Dock2MD
  targets (none read `CONECT` from a complex PDB; ligand topology comes
  from a separate SMILES/SDF/mol2 parameterization step), but a real
  gap for PyMOL/ChimeraX/VMD/PDBFixer opened directly against the bare
  complex file.
- A genuinely new finding, confirmed directly against the real
  `tests/fixtures/cid3152/expected_complex.pdb` fixture: when the
  receptor is supplied as `.pdbqt`, the final complex's receptor
  element column (wwPDB columns 77-78) carries the AutoDock atom-type
  token (`OA`, `HD`, `NA`, `A`, ...) verbatim, not the true element —
  the parser already resolves the correct element into `Atom.element`
  for its own use, but `ComplexWriter`'s verbatim-line passthrough
  never wrote that correction back. Never previously documented or
  covered by any test.
- The ligand's chain ID is hardcoded to `"L"`, never checked against
  `Protein.chain_ids` — a real collision risk (not hypothetical) for
  antibody/Fab receptor structures, which commonly use chain `L` for
  the light chain.
- `BondOrderPreserver`'s regression safety net only runs on the
  reference-reconciliation route (Vina/Smina/GNINA/AutoDock4); the
  native-chemistry route (rDock/rxDock, Glide) has no separate
  reference to diff against, so two of six supported engines get no
  automatic per-run topology check — a deliberate, documented
  consequence of the architecture, not a hidden defect.

**C. Opportunities, literature-supported only.** Emit ligand `CONECT`
from the already-built RDKit mol; reuse the parser's already-resolved
element for the receptor's element column; auto-select an unused
ligand chain ID; adopt PoseBusters-style (Chemical Science, 2024)
structural/chemical plausibility checks against Dock2MD's own
reconstructed complexes (not docking accuracy), using PDBbind/
CASF-2016 redocking triples as realistic input, since RMSD-based
benchmarks don't catch chemically implausible structures.

**D. Left alone, correctly (recorded so it isn't re-raised).** No
automatic pH-dependent protonation/tautomer assignment — correct given
DD-045's "never silently auto-correct ambiguous chemistry" philosophy
and the literature consensus that protonation-state assignment is a
judgment call, not an automatable one. MMFF/UFF hydrogen-only refit
with heavy atoms frozen — standard, appropriate practice. rDock's
pre-docking hydrogen-stripping workaround — a real, reproduced
`rbdock` segfault workaround, unrelated to final chemistry fidelity
(hydrogens are regenerated post-docking regardless). PubChem's
3D-first/2D-logged-fallback fetch order — the one place in the whole
pipeline with a directly measured stereochemistry-loss risk, already
transparently logged, not silently absorbed. Dropped PDB header/SEQRES
metadata and the unused PDB `CHARGE` column — neither is chemically
load-bearing for the MD-prep pathway Dock2MD targets.

**E. Proposed follow-up — one checkpoint, not several.** **DD-061B**:
complex-output standards compliance (ligand `CONECT`, receptor
element-column correction, deterministic ligand chain-ID selection) —
the writer-layer fixes from §B/§C. PoseBusters-style validation
deliberately NOT bundled into this checkpoint (a benchmarking/testing
effort, not an output-layer fix) — recommended, not implemented, per
this project's own "one well-scoped checkpoint over several small
ones" precedent (DD-058G/DD-059A/DD-060A).

**Consequence.** Directly motivates **DD-061B**.

---

## DD-061B — [IMPLEMENTED] Complex-output standards compliance (CONECT, element column, chain ID)

**Status: IMPLEMENTED.** Closes DD-061A's §B/§C findings exactly, and
only those. Explicit scope: the final complex-output layer (`writer.py`)
only — chemistry reconstruction, atom mapping, coordinate transfer,
hydrogen optimization, topology verification, parsing, MD preparation,
docking, interaction analysis, fingerprinting, and ranking are all
untouched, confirmed by direct diff before commit.

**Part 1 — ligand `CONECT` records** (`build_ligand_conect_lines`,
`writer.py`). Sourced from `ligand.rdkit_mol` only — never geometry-
perceived; returns empty for visualization-mode ligands (no reconciled
bond graph exists there at all). Verified directly against the current
wwPDB v3.30 Format Guide's CONECT record (not assumed from RDKit's
behavior or general familiarity): fully symmetric per-atom listing and
multi-record continuation for atoms needing more than 4 slots are both
spec-mandated — "All atoms connected to the atom ... are listed", "each
bond indicated is given twice", "a second CONECT record with the same
atom serial number ... will be used" — and implemented exactly as
described. Bond order (single/double/triple), by contrast, is
explicitly outside the spec's scope: CONECT is a plain connectivity
graph to wwPDB, with no multiplicity concept at all. Representing it by
repeating a bonded partner's serial once per integer bond order (after
Kekulizing a COPY of the molecule, never the original) is a deliberate,
evidence-informed convention — the same one RDKit's own `MolToPDBBlock`
writer uses, confirmed empirically (a real aromatic-ring + double-bond
molecule, round-tripped through RDKit's own `MolFromPDBBlock` with
`proximityBonding=False`: bond count, molecular formula, and
aromatic-bond count all matched exactly) — not an official wwPDB
requirement, but not prohibited either, and strictly more informative
than a spec-minimal single listing that would silently discard exactly
the double-bond/aromaticity information this checkpoint exists to
preserve.

**A false claim caught and corrected before it shipped:** an early
draft of this function's own docstring claimed RDKit's own
`MolToPDBBlock` writer "silently drops overflow partners past 4 slots"
for a hypervalent atom. Tested directly with a synthetic 5-coordinate
phosphorus molecule before leaving that claim in the codebase — it was
false (RDKit correctly emits a continuation record; the earlier read
had mistaken RDKit's own more compact "list each bond from only the
higher-serial side" convention for lossy truncation). Corrected to
state the real, verified distinction: both conventions carry the same
graph, this implementation's is simply the fully-symmetric, more
directly spec-literal one.

**Part 2 — receptor element-column correction**
(`_patch_receptor_element_column`, `writer.py`). Rewrites only the
trailing two-character element field of an already-formatted
ATOM/HETATM line, using `Protein.atoms`' already-resolved
`Atom.element` — never re-derived. Deliberately not a fixed
`line[76:78]` slice, since `parser.py`'s own `_extract_pdbqt_atom_type`
already documents that field can shift one column left in real files (a
negative partial charge is one character wider than a positive one);
the fix instead targets the last two characters of the line's
significant content, safe regardless of that shift. A genuine no-op
whenever the existing field already matches (case-insensitively) — only
a confirmed mismatch is ever rewritten.

**A real bug found and fixed by the test suite itself, not by
inspection:** `_patch_receptor_element_column`, called directly on a
TER line while writing its own unit tests, corrupted unrelated
residue-number digits — it had been relying entirely on its caller's
record-type gate rather than checking its own input. Hardened with an
internal `if line[:6].strip() not in ("ATOM", "HETATM"): return line`
guard, so the function is safe to call in isolation, not only correct
by virtue of how its one caller happens to use it today.

Verified end to end against the real `tests/fixtures/cid3152/
receptor.pdbqt` fixture: a full line-by-line diff against the
pre-checkpoint reference output confirmed exactly 2,106 lines changed,
every single one differing ONLY in its trailing element field (`OA` ->
` O`, `HD` -> ` H`, etc.), plus exactly 57 new `CONECT` lines appended
(one per ligand atom) — zero coordinate, serial, occupancy, B-factor,
or residue differences anywhere.

**Part 3 — deterministic ligand chain-ID selection**
(`resolve_ligand_chain_id`, `writer.py`). Priority: `"L"` first
(unchanged behavior when unclaimed) -> the full reverse uppercase
alphabet (`"Z"` down to `"A"`, skipping `"L"`) -> reverse lowercase ->
digits. Chosen deliberately over just the tail few letters (`X`/`Y`/`Z`)
or the alphabet's second half (`M`-`Z`): real depositions letter chains
forward and sequentially from `A`, so searching from the opposite end
gives the largest practical safety margin against collision for the
common case, without needing to know in advance how many chains a
given receptor uses; committing to the FULL reverse alphabet (25
candidates after `L`) rather than a truncated tail set gives adequate
headroom for genuinely multi-chain receptors (multi-subunit assemblies,
several cofactors each on their own chain, capsid/ribosome-style
depositions), which are real, not hypothetical. Purely a function of
`Protein.chain_ids` — deterministic, so an identical receptor always
yields an identical ligand chain. Raises the new `ChainIDExhaustionError`
(a `WriterError` subclass) if all 62 candidates are occupied, rather
than silently colliding. Verified end to end via a real receptor (the
cid3152 fixture) relabeled to chain `L`, simulating an antibody-light-
chain-style collision — correctly fell back to `Z`.

**A repository-wide grep for hardcoded chain-`"L"` assumptions**
(requested during review, before commit) found no regression — every
other `"L"` reference in the codebase is an upstream construction-time
default (`Atom.chain_id="L"` set when a `Ligand` is first built by
`parser.py`/`rdkit_utils.py`/`rdock_parser.py`), unaffected by the
writer's dynamic, format-time-only override, which never mutates the
underlying `Atom` objects. It did surface one real, pre-existing,
explicitly out-of-scope observation: `plip_runner.py`'s
`serialize_complex_for_plip` writes its own independent temporary PDB
for PLIP (never reusing `ComplexWriter`, for unrelated OpenBabel-
compatibility reasons already documented in that module) and always
uses `atom.chain_id` verbatim, with no collision check — the same risk
class DD-061A found in the main writer, in a different module, never
touched by this checkpoint. PLIP's own ligand/protein distinction is
chain-independent (HETATM-record- and residue-template-based), so this
does not corrupt interaction detection, but the reported
`ligand_chain`/`protein_chain` metadata fields could show identical
letters in that collision scenario. Left alone deliberately, per this
checkpoint's own explicit scope boundary — a candidate for a future,
narrowly-scoped follow-up if it ever proves to matter in practice, not
addressed here.

**Evidence.** `src/dock2md/writer.py` (`build_ligand_conect_lines`,
`_patch_receptor_element_column`, `resolve_ligand_chain_id`, plus
wiring into `PDBFormatter.atom_line`, `PDBWriter.add_original_protein`,
`PDBWriter.add_ligand`, `ComplexWriter.write`), `src/dock2md/
exceptions.py` (`ChainIDExhaustionError`). New tests: `tests/unit/
test_dd061b_output_compliance.py` (new file, 23 cases — CONECT bond-
count/round-trip fidelity across two real-shaped molecules, double-bond
duplication, hypervalent-atom continuation, visualization-mode no-op,
atom-count-mismatch safety; element-column fix/no-op/TER-safety/
two-letter cases; chain-ID default/collision/determinism/exhaustion;
full `ComplexWriter` integration). `tests/regression/
test_reconstruction_regression.py`: the one pre-existing test affected
(`test_standalone_build_output_md5`, a frozen byte-exact checksum) had
its expected MD5 deliberately updated, the change verified line-by-line
against the pre-checkpoint reference before updating — not assumed —
and the reason recorded directly in that test's own docstring. Manual
end-to-end validation (not committed as tests) confirmed CONECT
generation works identically across all three engine routes: PDBQT
reference-reconciliation (cid3152), rDock native-chemistry (1YET), and
Glide native-chemistry. Full suite: **1,354 passed, 2 skipped
(pre-existing, unrelated), 0 failed.**

**Consequence.** Closes DD-061 (complex-generation scientific quality).
Per the project owner's own instruction, complex-generation work is now
deliberately frozen — not revisited unless a real bug is found, a
wwPDB standard changes, an upstream RDKit/Meeko behavior change
surfaces, reviewer feedback arrives, or new scientific evidence
emerges. Next: publication-quality outputs, then MD workflow
automation, then DD-057.

---

