# Ranking Configuration Redesign — Biological-Intent YAML

**Status: ARCHITECTURALLY FROZEN — reviewed and approved by the project
owner across three review rounds; implementation IN PROGRESS.** This
document went through the same discipline DD-052 (YAML configuration
architecture freeze) and DD-063A–D (MD architecture) did: a scientific-
policy decision this consequential was frozen as a reviewed DD only
after the project owner actually saw and responded to every real
tradeoff below, not implemented ahead of that review. Frozen means no
further semantic debate about *what* the redesign is — see §13/§14. See
`docs/DESIGN_DECISIONS.md` DD-074 (Addendum 3) for the full frozen
decision record. Implementation proceeds as five separate, reviewable
checkpoints (§14, reserved as DD-074A–DD-074E): **DD-074A (schema &
parser), DD-074B (eligibility layer), DD-074C (metric vocabulary), and
DD-074D (documentation & templates) are DONE**; only DD-074E (cleanup)
remains, correctly gated on Release N+1 and not yet started.

**The single most important finding from researching this proposal:**
most of what the request asks for **already exists**, correctly
implemented, under different names. This is not a "build new
capability" redesign — it is mostly a **vocabulary layer** over
mechanisms that are already real, already tested, and already
scientifically sound. That materially lowers the risk and the amount
of new code this would need, and it changes the shape of the
"backward compatibility" question from "can we keep the old behavior"
(yes, trivially — the behavior isn't changing) to "can we keep the old
*spelling* working at the same time as the new one" (see §7).

---

## 1. What already exists vs. what would be genuinely new

| Proposed concept | Real status |
|---|---|
| `binding_requirements.essential_residues` (eligibility gate) | **Already exists**, as `eligibility.mandatory` (`all_of`/`any_of`/`residue`/`interaction_type`, `workflow_config.py`). Ineligible compounds are already excluded from ranking before it runs, kept in `final_ranking.csv` with no `final_rank` (DD-049). This is a renaming/reframing of real, shipped, tested behavior. |
| `important_residues` / `important_residue_coverage` (weighted ranking contribution) | **Already exists**, as `key_contacts` + the `key_contact_satisfaction` metric (`ranking.py`). Already per-residue weighted (`weight: 2.0` today). Renaming, not new capability. |
| `interaction_similarity` (rename of `fingerprint_similarity`) | **A real, accurate rename.** The current name is arguably *wrong*: it is not an RDKit/cheminformatics molecular fingerprint at all — it is a Jaccard/Tanimoto-equivalent overlap over a sparse set of real interaction-feature keys (`"chain:resname+resnum:interaction_type"`, e.g. `"A:PHE295:hydrogen_bond"`). `interaction_similarity` describes what it actually measures more precisely than the current name does. |
| `hydrogen_bonds` (typed interaction-type count as a ranking metric) | **Genuinely new as a ranking metric**, though trivial to compute — the per-pose interaction-feature set (`CompoundRankingRow.query_fingerprint.features`) already carries every real interaction's type; a hydrogen-bond count is one filter over data already on the row. Resolved to ship, scoped to docking-time ranking only — see §6 for why this is distinct from DD-049's rejected generic `interaction_count`, and §1a for why an MD-derived "occupancy" variant is a separate, deferred item. |
| `binding_site_coverage` / `important_residue_coverage` (fraction of a named residue list actually engaged) | **Genuinely new.** No existing code computes "what fraction of these N residues does this pose touch" against an arbitrary named list — `retention.py`'s own "residue-level retention" concept compares against a *reference ligand's fingerprint*, not a *named residue list*. Same cheap underlying primitive as `hydrogen_bonds` (a filter over `features`), but the coverage-fraction shape itself doesn't exist today. |
| `primary_metric` tie-breaking | **Already exists, unchanged.** No redesign needed here at all. |

---

## 1a. Two workflow contexts — docking-time ranking vs. MD-time analysis

**Added in response to project-owner review.** This distinction was
implicit in the original draft and needed to be explicit: Dock2MD has
two real, currently *unconnected* pipelines that both touch
"interactions," and this proposal is about only one of them.

- **Docking-time ranking** (`ranking.py`, this proposal's actual
  subject) compares **many candidates**, each represented by exactly
  **one pose** (the best/representative docked pose). Every metric it
  can use must be computable from that single pose alone.
- **MD-time analysis** (`AnalysisEngine`/`trajectory_interactions.py`,
  DD-068) runs on **one compound at a time** (MD has no batch
  orchestration today — see `docs/ENGINEERING_ROADMAP.md` §5, since moved out of this repository 2026-10-01; `git show 0e6c22c:docs/ENGINEERING_ROADMAP.md`) and
  produces a **trajectory** — many frames of the same one compound.
  Anything "persistence"/"occupancy"-shaped is a real, meaningful
  concept only here, because only here does a time dimension exist.

| Metric | Docking ranking | MD analysis |
|---|:---:|:---:|
| `docking_score` | ✔ real today | ✖ not a trajectory quantity |
| `interaction_similarity` | ✔ real today (vs. a reference pose) | possible (vs. a reference frame — `retention_by_frame` already computes exactly this, DD-068) |
| `hydrogen_bonds` (single-pose typed count) | ✔ proposed here (§6) | limited — one frame's count is a snapshot, not the interesting quantity |
| `hydrogen_bond_occupancy` / `persistent_hydrogen_bonds` (fraction of frames a specific H-bond is present) | ✖ no single-pose equivalent exists | ✔ real, computable data already exists (see §6) — not yet surfaced anywhere |
| `important_residue_coverage` / `binding_site_coverage` | ✔ proposed here | possible, same data shape as docking case, per-frame |
| RMSD | ✖ no docking equivalent | ✔ already implemented (`AnalysisEngine`, unrelated to ranking) |

**The real, load-bearing finding this table forces into the open:**
nothing in Dock2MD today lets an MD-derived quantity (occupancy,
persistence, RMSD) flow back into `ranking.py`'s `final_ranking.csv`.
The two pipelines never talk to each other — docking produces
`interactions.csv` and ranks on it; MD consumes a *docked pose*
(already through ranking, or chosen by hand) and produces its own,
separate `analysis/report.md`, which nothing downstream reads
programmatically. Making an MD-derived metric part of `ranking:` would
require a **new cross-pipeline data flow** (which candidates get
MD-simulated before ranking, how their results get joined back into
the ranking table, what happens to candidates nobody ran MD on) — a
real architectural question substantially bigger than adding a metric
name, and explicitly **out of scope for this proposal**. §6 below
therefore scopes `hydrogen_bonds` to the docking-ranking context only,
and treats the MD-side occupancy metric as a distinct, smaller,
separately-scoped future enhancement to `AnalysisEngine`'s own report
output — not a `ranking.py` metric.

---

## 2. Redesigned YAML schema

```yaml
# =====================================================================
# BINDING REQUIREMENTS (optional -- replaces/renames today's
# `eligibility:` section; enabled: false or omission behaves exactly
# as if this section were absent)
# =====================================================================
binding_requirements:
  enabled: true
  mode: filter            # optional, default shown -- filter | penalize (§6a, new
                           # in this revision). filter = today's exact real behavior,
                           # unchanged: a compound failing any essential residue is
                           # excluded from ranking (final_rank left blank). penalize
                           # keeps the compound in the ranked population and instead
                           # turns satisfaction into a real, rank-normalized ranking
                           # metric (essential_residue_satisfaction) -- see §6a for
                           # the full mathematical treatment. Opt-in; omitting `mode`
                           # entirely reproduces today's behavior byte-for-byte.
  essential_residues:
    - residue: A:ASP123
      interaction: hydrogen_bond      # must be satisfied -- ALL entries are AND'd
    - residue: A:HIS57
      interaction: pi_stacking
  # Need OR-logic (e.g. "either this salt bridge OR that one")? Use
  # complex_requirements: below instead -- see §4.4 for why this
  # section deliberately does NOT support nested boolean trees.

# ---- escape hatch for genuine AND/OR trees (today's real `eligibility:`
# schema, renamed for consistency; leaf key unified to 'interaction' like
# every other new-vocabulary section, DD-074A follow-up review -- the one
# real mechanism difference from `eligibility:` itself, which keeps
# 'interaction_type' forever) ----
# complex_requirements:
#   enabled: true
#   mandatory:
#     all_of:
#       - residue: A:ASP123
#         interaction: hydrogen_bond
#       - any_of:
#           - residue: A:GLU166
#             interaction: salt_bridge
#           - residue: A:HIS57

# =====================================================================
# RANKING (optional -- enabled: false or omission behaves exactly as
# if this section were absent)
# =====================================================================
ranking:
  enabled: true
  strategy: weighted_rank_sum        # single | lexicographic | rank_sum | weighted_rank_sum
  primary_metric: docking_score      # deterministic tie-break, unchanged concept

  metrics:
    docking_score:
      weight: 0.35                   # binding affinity estimate (kcal/mol-scale, engine-native)
    interaction_similarity:
      weight: 0.20                   # overlap with a known active's real interaction pattern
                                      # (requires reference_compound: below)
    hydrogen_bonds:
      weight: 0.15                   # count of real hydrogen-bond interactions this pose forms
    binding_site_coverage:
      weight: 0.15                   # fraction of the declared binding-site residues engaged
    important_residue_coverage:
      weight: 0.15                   # fraction of weighted important residues satisfied
                                      # (see important_residues: below)
  # Weights are required for weighted_rank_sum, must sum to 1.0
  # (tolerance 1e-6, identical to today's real enforcement), and are
  # REJECTED on any other metric -- unchanged validation discipline.

  important_residues:                 # optional -- contributes to
    - residue: A:GLU166               # important_residue_coverage above,
      weight: 2.0                     # renames today's key_contacts:
    - residue: A:HIS41
    - residue: A:TYR54

  binding_site:                       # optional -- contributes to
    residues:                         # binding_site_coverage above
      - A:LEU84
      - A:VAL111
      - A:MET102
      - A:TYR170

  reference_compound:                  # optional -- renames today's
    interactions_csv: reference/interactions.csv   # fingerprint_reference:,
    identifier: known_binder                        # required iff
    pose: 1                                          # interaction_similarity is a metric
```

Every renamed key is a **1:1 structural rename** of an existing,
already-validated real config shape — `important_residues`/
`binding_site.residues`/`reference_compound` compile to exactly the
same internal objects `key_contacts`/`fingerprint_reference` do today.
No new boolean-expression parser, no new eligibility engine, no new
fingerprint algorithm.

---

## 3. Rationale, section by section

**`binding_requirements.essential_residues`.** A medicinal chemist's
first question about a hit is rarely "what's its rank" — it's "does it
even touch the residues that make this pocket interesting." Framing
this as a *requirement*, not a *weighted preference*, matches how
eligibility already works internally (excluded from ranking, not
merely penalized) — the rename makes the YAML say what the mechanism
already does, rather than requiring a reader to already know that
`eligibility:` and `ranking:` are functionally different gates.

**`ranking.metrics` (nested `{weight: N}` form).** Reads as "this
metric matters this much" directly, rather than requiring a reader to
mentally zip two parallel lists (`metrics: [...]` / `weights: [...]`)
by position — a real, if minor, error-proneness reduction (a
reordering of one list without the other today would silently
mis-assign weights; the nested form makes that class of error
impossible by construction).

**`important_residues` / `binding_site`.** Splitting these into two
named concepts (rather than one generic "residues that matter" list)
reflects a genuine biological distinction the current schema already
half-encodes but doesn't name: `key_contacts` today already means
"these specific residues, weighted, individually" (closer to
"important residues"), while nothing today means "the whole declared
active site, as a set" (closer to "binding site"). The redesign gives
the second concept an actual name instead of requiring a user to
approximate it by listing every active-site residue as an unweighted,
equal-weight `key_contacts` entry.

**`reference_compound`.** Renames `fingerprint_reference` for the same
reason as `interaction_similarity` above — "does it resemble a known
inhibitor's real binding pattern" is what a chemist asks; "does it
have high fingerprint similarity" requires already knowing this project's
internal vocabulary for what "fingerprint" means here (a real,
confirmed point of confusion: it is not a molecular fingerprint).

---

## 4. Mathematical description of the ranking algorithm

**Unchanged from today, confirmed directly against `ranking.py`** —
this proposal does not touch the math at all, only the names users
attach to each term.

For each metric `m` requested in `ranking.metrics`, over the population
of compounds that passed `binding_requirements` (today: `eligibility`):

1. Compute each compound's **raw** value for `m` (a docking score in
   kcal/mol, a similarity in [0,1], a hydrogen-bond count, a coverage
   fraction — genuinely different units, on purpose).
2. Convert to a **fractional rank** within the eligible population
   (`scipy.stats.rankdata`, `method="average"` — ties share the mean
   rank of the tied positions). This is the step that makes step 3
   mathematically valid: ranks are always dimensionless and always
   comparable, regardless of what unit the raw metric was in.
3. For `weighted_rank_sum`, the final aggregate for one compound is

   ```
   final_rank_score = Σ(weight_m · rank_m) / Σ(weight_m over metrics actually available for this compound)
   ```

   — a **normalized weighted mean of ranks**, never a sum of raw
   values, and never zero-filled for a metric that's genuinely
   unavailable for one compound (e.g. `interaction_similarity` with no
   real interactions to compare) — an unavailable metric is excluded
   from that compound's own weight-sum renormalization, so it neither
   helps nor hurts a compound that couldn't be scored on it (DD-051's
   own frozen "never silently reward a missing metric" rule).
4. `rank_sum` is the unweighted case of the same formula (`weight_m =
   1` for every requested metric). `single`/`lexicographic` are
   degenerate cases (one metric only; a strict ordered tie-break
   sequence) using the same underlying rank machinery.

**This invariant is explicitly preserved by this proposal, not just by
accident of not touching the code:** a docking score in kcal/mol, a
hydrogen-bond count, and a coverage fraction in [0,1] are never added,
multiplied, or otherwise combined as raw numbers anywhere in this
design. Every one of them is rank-normalized before combination, full
stop.

**§6a's `essential_residue_satisfaction` (`binding_requirements.mode:
penalize`) fits this exact same formula, not a special case.** Its raw
value is a fraction in `[0, 1]` (satisfied essential residues ÷ total
declared), computed once per compound, then fractional-ranked over the
population exactly like every other metric before entering step 3 —
never a raw multiplier or subtraction applied against another metric's
value. The only thing `penalize` mode changes is *which compounds are
in the ranked population at all* (all of them, vs. `filter` mode's
hard exclusion) — it introduces no new mathematical operation.

---

## 5. Validation rules

Mirroring today's real enforcement exactly, extended to the new metric
shapes:

- `weighted_rank_sum` requires every metric in `ranking.metrics` to
  declare a `weight`; every other strategy rejects a `weight` key
  outright (unchanged).
- Declared weights (for `weighted_rank_sum`) must sum to `1.0` within
  a `1e-6` tolerance — the exact existing `WEIGHT_SUM_TOLERANCE`
  constant, reused, not reinvented.
- `important_residue_coverage`/`binding_site_coverage` each require at
  least one residue declared in their respective source list
  (`important_residues`/`binding_site.residues`) — an empty list is a
  hard config error, not a silent "always 0% coverage."
- `interaction_similarity` requires `reference_compound` to be present
  — unchanged from today's `fingerprint_reference` requirement.
- `hydrogen_bonds`/coverage metrics do **not** validate `interaction`/
  `interaction_type` strings against a hardcoded enum at config-load
  time — confirmed this is *already* today's real behavior (`residue`/
  `interaction_type` in `eligibility`/`key_contacts` are free strings,
  never checked against a fixed PLIP-type list at YAML-parse time).
  This is deliberate, not an oversight to fix: PLIP itself is the
  authoritative source of which interaction types are real; Dock2MD
  has never duplicated that validation, and this proposal doesn't
  start now. A typo'd interaction type simply never matches any real
  feature key, silently contributing 0 — the same real, already-
  accepted behavior `key_contacts`/`eligibility` have today, not a new
  risk this redesign introduces.
- `essential_residues` entries require both `residue` and
  `interaction` — same requirement `eligibility`'s leaf nodes already
  have for `residue`+`interaction_type`.
- `binding_requirements.mode` (new, §6a) accepts only `filter`/
  `penalize`; any other value is a hard config error. Omitted defaults
  to `filter`.
- `essential_residue_satisfaction` (only reachable when `mode:
  penalize` is set) follows the exact same weight-declaration rule as
  every other `weighted_rank_sum` metric — no special-cased default
  weight, consistent with it having no meaning at all under `mode:
  filter`.

---

## 6. Hydrogen bonds — resolved by project-owner review, not left open

**DD-049 explicitly rejected a generic `interaction_count` ranking
metric** — verbatim: *"more PLIP interactions is better" is not
literature-supported as a default assumption* — and separately
rejected raw energetic interaction bonuses outright, with **no
kcal/mol contribution to `DockingScore.value`, ever**.

The original version of this proposal left the `hydrogen_bonds`
question open between two options. **Project-owner review resolved
it directly, with reasoning this document adopts as the frozen
position:** a raw, unqualified interaction count is rejected again,
for the same reason DD-049 gave it the first time — twelve weak
hydrophobic contacts are not more meaningful than three conserved
hydrogen bonds, so "more contacts of any kind" stays rejected. Hydrogen
bonds are scientifically distinct from that rejected generic shape,
not a narrower version of it: medicinal-chemistry literature routinely
reports hydrogen-bond count, persistence, and occupancy as independent,
biologically meaningful quantities in their own right (not as a proxy
for "total contact count") — a specific, well-characterized interaction
type is a genuinely different claim from "any PLIP interaction,
undifferentiated."

**Decision: `hydrogen_bonds` ships, scoped narrowly to docking-time
ranking (§1a), computed exactly as originally specified** — a real,
single-pose count of `:hydrogen_bond`-suffixed feature keys already
present on `CompoundRankingRow.query_fingerprint.features`. This is
**not** a reintroduction of DD-049's rejected `interaction_count`: it
counts one named, literature-characterized interaction type, never
"interactions of any kind."

**A second, real, evidenced finding from this review round:**
`AnalysisEngine`'s existing `interaction_persistence` capability
(`trajectory_interactions.py`, DD-068) already computes exactly the
richer, MD-appropriate quantity the project owner asked about —
`TrajectoryInteractionResult.fingerprints: dict[int, InteractionFingerprint]`
is a real, already-produced per-frame fingerprint for every analyzed
frame of a real trajectory. A real `hydrogen_bond_occupancy` (fraction
of analyzed frames in which a specific `:hydrogen_bond` feature key is
present) is directly computable from data Dock2MD already has, with
zero new upstream computation — this is not speculative. **It is,
however, out of scope for `ranking.py`** per §1a's own finding: MD
results don't flow back into docking-time ranking today, and building
that cross-pipeline flow is a materially bigger, separate architectural
question. The correct, narrowly-scoped home for
`hydrogen_bond_occupancy`/`persistent_hydrogen_bonds` is a future,
smaller enhancement to `AnalysisEngine`'s own `analysis/report.md`
output (a single-compound MD report, not a cross-compound ranking
metric) — tracked here as a real, concrete, deliberately-deferred
follow-up, not folded into this proposal's own implementation scope.

For **docking-only workflows** (no MD run for the candidate), a simple
`hydrogen_bonds` count is the right, available signal. For workflows
that do run MD on their top candidates, `hydrogen_bond_occupancy` in
the MD report is the stronger signal, once that separate, smaller
enhancement exists — the two are complementary, not competing, exactly
matching the project owner's own framing.

---

## 6a. Eligibility mode: `filter` vs. `penalize` — new in this revision

**Added directly in response to project-owner review**, which asked
whether "essential residue missing → discard" should always be the
only option, or whether some screening workflows would prefer a softer
treatment.

**Proposed design**, consistent with this proposal's own frozen
mathematical philosophy (§4) — a penalty is never a raw score
adjustment, it becomes a real, rank-normalized metric like every other:

- **`mode: filter`** (default, unchanged from today's real
  `eligibility` behavior byte-for-byte): a compound failing any
  `essential_residues` entry is excluded from the ranked population
  entirely — kept in `final_ranking.csv`, `final_rank` left blank,
  exactly as `eligibility.mandatory` already does today.
- **`mode: penalize`** (new, opt-in): a compound failing an essential
  residue is **not** removed from the ranked population. Instead,
  Dock2MD computes a real `essential_residue_satisfaction` value for
  every compound (the fraction of declared `essential_residues`
  actually satisfied — `1.0` for a compound satisfying all of them,
  `0.0` for none), and this value participates in ranking as a genuine
  additional metric — rank-normalized over the population exactly like
  `docking_score`/`hydrogen_bonds`/every other metric (§4), never a raw
  subtraction or multiplier applied to another metric's value. Because
  it is now a real ranking metric, it needs a real weight — declared
  explicitly by the user in `ranking.metrics`, exactly like any other
  metric; there is no invented default weight for it, since a user who
  didn't ask for `penalize` mode never sees this metric appear at all.

**Backward compatibility:** `mode` defaults to `filter`, so every
existing config (once migrated to the new section names, §8) behaves
identically to today whether or not it ever mentions `mode`. Nothing
about `penalize` mode changes `filter` mode's own behavior.

**What this proposal does NOT resolve:** whether `penalize` mode is
scientifically advisable for any given screening workflow is a
methodology choice for the researcher configuring the run, not
something Dock2MD adjudicates — consistent with this project's own
"Dock2MD validates internal consistency, never scientific judgment
calls" boundary (DD-063B's own restatement of a discipline this project
already holds elsewhere). Dock2MD's job is to make both options real,
correct, and clearly documented; which one is right for a given
campaign is the researcher's call.

---

## 7. Default weights, with justification (proposed, not empirically tuned)

```yaml
docking_score:               0.35
interaction_similarity:      0.20
hydrogen_bonds:               0.15
binding_site_coverage:        0.15
important_residue_coverage:   0.15
```

**Explicitly not an empirically-validated allocation** — no benchmark
in this project has tuned these weights against real enrichment data,
and this document does not claim otherwise; every number below is a
qualitative starting point, not a fitted parameter. Strengthened in
this revision, per explicit project-owner request, to state *why each
number*, not only why the relative ordering:

- **`docking_score` — 0.35, the plurality.** This is the one metric
  every candidate always has, unconditionally: it needs no reference
  compound, no named residues, no additional configuration. It
  directly reflects the docking engine's own predicted binding
  affinity — the primary, field-standard ranking signal in virtual
  screening methods sections generally — and the highest weight
  reflects that it is both the least assumption-laden metric available
  and the one most readers of a resulting methods section will expect
  to see dominate. Not weighted higher than 0.35 specifically because
  DD-024/DD-049's own standing position is that docking score alone is
  a known-imperfect proxy for real binding, which is the entire reason
  this project's ranking system exists rather than sorting by score
  alone.
- **`interaction_similarity` — 0.20, second-highest.** When a real
  known-active reference is supplied, "does this candidate's real
  interaction pattern resemble a compound already confirmed to bind"
  is a strong, complementary prior to a docking score — it directly
  encodes pharmacophore-consistency with confirmed biology, information
  a docking score alone cannot express. Weighted below `docking_score`
  specifically because it is conditional (only meaningful when
  `reference_compound` is supplied) and depends on the reference's own
  quality, whereas `docking_score` is unconditionally available and
  engine-validated.
- **`hydrogen_bonds` — 0.15.** Hydrogen bonding is one of the most
  literature-characterized specific interaction types for engagement
  quality — not a proxy for total contact count (§6) — but it is a
  single interaction-type count, a narrower signal than either metric
  above, hence a lower weight than either.
- **`binding_site_coverage` — 0.15.** Answers "does this pose actually
  occupy the declared active site broadly," a real, useful sanity
  signal (a pose with a good docking score but almost no active-site
  engagement is a red flag), but a coarser, lower-resolution signal
  than a specific typed interaction or a curated important-residue
  list — a breadth measure, not a quality measure, hence weighted
  alongside `hydrogen_bonds` rather than above it.
- **`important_residue_coverage` — 0.15.** A curated, user-declared
  subset (unlike the full binding site) — in principle a stronger
  signal than blanket site coverage because a researcher chose those
  specific residues for a reason, but weighted the same as
  `binding_site_coverage` here rather than higher because this
  document has no real evidence basis to justify preferring one
  coverage-shaped metric over the other by default; a researcher who
  has that evidence for their own target should raise this weight
  explicitly, not rely on an invented default distinction.

**These are the real, working defaults only when a user supplies no
explicit weights of their own** — every weight remains independently
user-configurable, unchanged from today's `weighted_rank_sum`
philosophy of "declared, not invented." If `binding_requirements.mode:
penalize` (§6a) is used, `essential_residue_satisfaction` has no
default weight at all — it must be declared explicitly, since it only
exists in the ranking population when a user has opted into `penalize`
mode in the first place.

---

## 8. Backward compatibility assessment

**The underlying mechanism is unchanged, so no existing RUN produces
different results.** The compatibility question is entirely about
whether an existing **YAML file** keeps parsing. It does not, as
written, for two real, confirmed reasons:

1. **Section/key renames are not aliases by default.** `eligibility:`
   → `binding_requirements:`, `key_contacts:` → `important_residues:`,
   `fingerprint_reference:` → `reference_compound:`,
   `fingerprint_similarity` → `interaction_similarity` are all real,
   breaking renames as literally specified above.
2. **`weighted_rank_sum`'s weight shape changes structurally** — from
   two parallel lists (`metrics: [...]`, `weights: [...]`, matched by
   position) to one nested mapping (`metrics: {name: {weight: N}}`).
   This is not a rename, it is a schema-shape change; no amount of
   key-aliasing alone fixes it.

**Migration policy, resolved by project-owner review — a two-release
deprecation, not an overnight break and not an indefinite dual-
vocabulary carry:**

- Bump `meta.schema_version` (already a real, existing field —
  `DD-052/DD-052B-1`) from `1` to `2` for any document using the new
  section names.
- **Release N (the release that ships this proposal): both
  vocabularies accepted, old vocabulary triggers a warning, nothing
  fails.** The config loader accepts **both** simultaneously, keyed
  off which section names are actually present — `eligibility:`+
  `key_contacts:`+`fingerprint_reference:`+list-form `weights:` on one
  side, `binding_requirements:`+`important_residues:`+
  `reference_compound:`+dict-form `metrics:` on the other. Mixing the
  two vocabularies **in the same document** stays a hard config error
  (never silently merged) — that part is not a deprecation question,
  it was never going to be allowed. A document using only the old
  vocabulary parses and runs exactly as it does today, but emits a
  structured warning (not a failure, not a change in ranking output):

  ```text
  Warning: 'eligibility' is deprecated and will be removed in a future
  major release. Use 'binding_requirements' instead.
  Warning: 'key_contacts' is deprecated and will be removed in a future
  major release. Use 'important_residues' instead.
  Warning: 'fingerprint_reference' is deprecated and will be removed in
  a future major release. Use 'reference_compound' instead.
  Warning: list-form 'metrics'/'weights' is deprecated and will be
  removed in a future major release. Use the nested
  'metrics: {name: {weight: N}}' form instead.
  ```

  One warning per deprecated key actually present, printed once at
  config-load time (same mechanism this project already uses for its
  other structured, non-fatal diagnostics — not a new logging
  subsystem).
- **Release N+1 (the next major release after N): old vocabulary
  removed.** `docs/USAGE.md`, the shipped templates, and every example
  in this repository are updated to the new vocabulary only by then —
  a real deadline, not an open-ended "eventually." Removing the old
  vocabulary at the *next* major release (not N+2 or later) bounds how
  long the loader carries two parsers for the same real concepts,
  while still giving every existing workflow YAML a full release cycle
  to migrate under a working, warned-not-broken config.
- This is the same two-step shape (warn-without-breaking, then remove
  on the next major boundary) this project already reaches for when it
  needs to change a surface without an overnight break — applied here
  for the first time to a YAML *vocabulary* rather than a code API, but
  not a new kind of decision for this project to make.

### Terminology mapping (old → new)

| Previous term | New term | Reason |
|---|---|---|
| `eligibility` | `binding_requirements` | Names the biological question ("does this pose satisfy the binding requirements") instead of the mechanism ("is this candidate eligible for ranking"). |
| `eligibility.mandatory` | `binding_requirements.essential_residues` (common case) / `complex_requirements.mandatory` (AND/OR-tree escape hatch) | Splits the one generic boolean-tree schema into a simple named-list common case plus an explicitly-labeled escape hatch for genuine AND/OR logic (§2), rather than requiring every user to read nested-tree syntax for the common "all of these must hold" case. |
| `key_contacts` | `important_residues` | Uses the term a structural biologist already reaches for ("important residues in this pocket") rather than an internal implementation noun ("contacts"). |
| `key_contact_satisfaction` | `important_residue_coverage` | Same real formula (§12 flags this rename's one caveat: "satisfaction" and "coverage" are subtly different framings of an identical `Σ(weight·satisfied)/Σ(weight)` computation — the freezing DD should state explicitly that the rename carries no formula change). |
| `fingerprint_reference` | `reference_compound` | Removes "fingerprint" from user-facing vocabulary entirely — confirmed (§1) to be a real source of confusion, since the underlying comparison is not an RDKit/cheminformatics molecular fingerprint. |
| `fingerprint_similarity` | `interaction_similarity` | Same reasoning as above, applied to the metric name a user actually writes into `ranking.metrics`. |
| list-form `metrics: [...]` / `weights: [...]` | nested `metrics: {name: {weight: N}}` | Removes a real, structural error class (a reordering of one list without the other silently mis-assigns weights today) rather than being a pure rename — the one migration item that is a schema-shape change, not just a spelling change (§8, item 2 below). |
| `residue` (leaf key) | *unchanged* | Already plain biological vocabulary; not part of this migration. |
| `interaction_type` (leaf key, `eligibility`/`key_contacts` only) | `interaction` (leaf key, every NEW-vocabulary section only) | **Not a deprecation** — `eligibility`/`key_contacts` keep `interaction_type` forever (old, frozen vocabulary, no warning needed for this specific spelling); `interaction` is simply the leaf spelling every new section (`essential_residues`/`complex_requirements`/`important_residues`) uses. Resolved by DD-074A follow-up review, correcting this table's original "unchanged everywhere" framing — see §12's own updated row and `docs/DESIGN_DECISIONS.md` DD-074A's follow-up addendum. |

---

## 9. Required implementation changes (not yet made)

- `workflow_config.py`: new section parsers for `binding_requirements`/
  `important_residues`/`binding_site`/`reference_compound`, each
  compiling to the exact same internal objects `eligibility`/
  `key_contacts`/`fingerprint_reference` already produce today (no new
  `Expression`/predicate machinery for the common case — see §4.4's
  `complex_requirements` escape hatch for where the existing nested
  boolean-tree parser would still be needed, renamed but otherwise
  untouched).
- `ranking.py`: two new metric implementations,
  `hydrogen_bonds`/`binding_site_coverage`/`important_residue_coverage`
  (three metrics, two new computation shapes — a typed count and a
  coverage fraction — both trivial filters over
  `CompoundRankingRow.query_fingerprint.features`, the same real data
  every existing metric already reads). No change to `_fractional_ranks`/
  `_rank_aggregate` — the new metrics plug into the exact same
  rank-then-combine pipeline as `docking_score`/`fingerprint_similarity`
  do today.
- `hydrogen_bonds` is resolved (§6, ship it, docking-ranking-scoped) --
  no longer a blocker to this implementation item.
- `binding_requirements.mode` (§6a): `filter` reuses today's exact
  eligibility-exclusion code path unchanged; `penalize` adds one new,
  small computation (`essential_residue_satisfaction`, a real fraction
  per compound) that plugs into `ranking.py`'s existing metric registry
  exactly like any other metric -- no new aggregation logic, per §4's
  own confirmation that this fits the existing formula unchanged.
- `schema_version` dual-vocabulary support (§8) in `workflow_config.py`'s
  top-level document validation, including the per-deprecated-key
  structured warning emission (§8's exact warning text) — one warning
  per old-vocabulary key actually present, never a failure, never a
  change to ranking output.
- Removal of the old-vocabulary parser at the next major release
  (§8) is a separate, later, already-scheduled follow-up item, not
  part of this checkpoint's own implementation scope — tracked in
  `docs/ENGINEERING_ROADMAP.md` [moved out of this repository 2026-10-01] once this checkpoint lands, so it
  isn't silently forgotten between releases.
- New unit tests mirroring the existing `ranking.py`/`workflow_config.py`
  test files' own structure and rigor (weight-sum validation, the
  rank-then-combine formula, the two-vocabulary-mixed-in-one-document
  rejection, coverage-fraction correctness against a known fixture,
  `mode: filter` producing byte-identical output to today's real
  `eligibility` behavior, `mode: penalize` correctly keeping a
  requirement-failing compound in the ranked population with a real
  `essential_residue_satisfaction` value, each deprecated key emitting
  its exact documented warning and nothing else changing).
- **Explicitly deferred, not part of this implementation's scope**
  (§6): `hydrogen_bond_occupancy`/`persistent_hydrogen_bonds` as a
  future `AnalysisEngine`/`analysis/report.md` enhancement -- real,
  buildable from data `trajectory_interactions.py` already produces,
  but a separate checkpoint, not bundled into the ranking-vocabulary
  redesign this proposal scopes.

---

## 10. Documentation changes (not yet made)

- `docs/USAGE.md` §8a: the "Modular YAML sections" table and the
  eligibility/ranking prose sections rewritten around the new
  vocabulary as primary, with a short "Migrating from the old
  vocabulary" note carrying the §8 terminology-mapping table and
  stating the real two-release deprecation window plainly (old
  vocabulary works and is warned-about in this release; removed next
  major release) — not just "still accepted," which would understate
  the real deadline.
- `src/dock2md/templates/workflow_advanced.yaml`: `ranking`/
  `eligibility` sections rewritten in the new vocabulary (see §11 for
  the exact proposed replacement block) — the "living schema
  reference" template should demonstrate the vocabulary this project
  wants new users to actually learn.
- A new `docs/RANKING_SCIENTIFIC_METHODOLOGY.md` (or a section inside
  the existing `docs/COMPLEX_GENERATION.md`-style scientific-rationale
  documents this project already maintains) — the mathematical
  description (§4) and the DD-049 tension discussion (§6) belong in a
  durable, citable document a future manuscript's methods section
  could point to, not only in this proposal file.
- `docs/DESIGN_DECISIONS.md`: the real freezing DD, once the project
  owner has resolved §6 and reviewed the rest of this document — this
  proposal's own DD-074 entry is a pointer, not the freeze itself.

---

## 11. Example `workflow_advanced.yaml` ranking section (proposed replacement)

```yaml
# =====================================================================
# BINDING REQUIREMENTS (optional -- enabled: false or remove section
# to disable). A compound failing this is kept in final_ranking.csv
# but gets no final_rank -- never silently dropped from the output.
# =====================================================================
binding_requirements:
  enabled: true
  mode: filter                     # optional, default shown -- filter | penalize.
                                    # penalize keeps a requirement-failing compound in
                                    # the ranked population instead of excluding it --
                                    # see docs/RANKING_REDESIGN_PROPOSAL.md §6a
  essential_residues:
    - residue: A:ASP123
      interaction: hydrogen_bond
    - residue: A:HIS57
      interaction: pi_stacking
  # Need OR-logic across requirements? See complex_requirements: in
  # docs/USAGE.md -- deliberately not supported here, kept simple for
  # the common "all of these matter" case.

# =====================================================================
# RANKING (optional -- enabled: false or remove section to disable)
# =====================================================================
# Named metrics + named strategy -- never one opaque score. Applies
# only to compounds that pass binding_requirements above (mode: filter),
# or all compounds (mode: penalize).
ranking:
  enabled: true
  strategy: weighted_rank_sum      # single | lexicographic | rank_sum | weighted_rank_sum
  primary_metric: docking_score    # deterministic tie-break

  metrics:
    docking_score:
      weight: 0.35                 # real binding-affinity estimate, engine-native units
    interaction_similarity:
      weight: 0.20                 # overlap with reference_compound's real interaction pattern
                                    # (NOT a molecular/RDKit fingerprint -- an interaction-pattern
                                    # comparison; requires reference_compound: below)
    hydrogen_bonds:
      weight: 0.15                 # real count of hydrogen-bond interactions this pose forms --
                                    # a specific, literature-characterized interaction type, NOT
                                    # a generic interaction count (DD-049 still rejects the latter;
                                    # see docs/RANKING_REDESIGN_PROPOSAL.md §6)
    important_residue_coverage:
      weight: 0.15                 # weighted fraction of important_residues: satisfied
    binding_site_coverage:
      weight: 0.15                 # fraction of the declared active site actually engaged

  important_residues:               # optional -- individually weighted; requires at
    - residue: A:GLU166             # least one entry iff important_residue_coverage
      weight: 2.0                   # is a requested metric
    - residue: A:HIS57

  binding_site:                     # optional -- the declared active site as a whole;
    residues:                       # requires at least one entry iff binding_site_coverage
      - A:LEU84                     # is a requested metric
      - A:VAL111
      - A:MET102

  reference_compound:                # required iff interaction_similarity is a metric
    interactions_csv: reference/interactions.csv
    identifier: known_binder         # optional if the dataset has exactly one fingerprint
    pose: 1                          # optional
```

---

## 12. Should any current metric names be renamed? (explicit discussion)

| Current name | Recommend renaming? | Reasoning |
|---|---|---|
| `fingerprint_similarity` → `interaction_similarity` | **Yes.** | Not just friendlier — more *accurate*. The current name actively misleads a reader into assuming an RDKit/cheminformatics molecular fingerprint is involved; it is not. |
| `key_contact_satisfaction` → `important_residue_coverage` | **Yes, with a caveat.** | The proposed name is clearer, but "satisfaction" (binary-per-contact, weighted) and "coverage" (fraction-of-list) are subtly different framings of the *same real formula* (`Σ(weight·satisfied)/Σ(weight)`) — worth confirming in the freezing DD that the rename doesn't imply a formula change it isn't making. |
| `docking_score` / `docking_score_per_heavy_atom` | **No.** | Already plain, accurate, biologically legible language — not implementation jargon. Renaming these would be change for its own sake. |
| `cnn_score` / `cnn_affinity` / `minimized_affinity` (GNINA-only) | **No.** | These are the real, literal names GNINA itself uses for its own output fields — renaming them would make Dock2MD's YAML *less* legible to a reader cross-referencing GNINA's own documentation, the opposite of this proposal's goal. |
| `residue` / `interaction_type` (leaf keys) | **Superseded by DD-074A follow-up review — see below.** | This row's original "No" recommendation was reconsidered once implementation exposed a real inconsistency it would have caused: `essential_residues` (§2/§11's own reviewed examples) already used `interaction`, so keeping `interaction_type` everywhere else in the new vocabulary would have meant three new sections (`essential_residues`/`complex_requirements`/`important_residues`) spelling the same concept two different ways. Resolved: `interaction` is now the leaf key across every NEW-vocabulary section, uniformly; `residue` is unaffected (never had a rename question). `eligibility`/`key_contacts` (old, frozen, deprecated) keep `interaction_type` forever — this resolution only ever touched brand-new sections with no prior document written against them, so it carries none of the backward-compatibility cost a rename normally would (see `docs/DESIGN_DECISIONS.md` DD-074A's follow-up addendum for the full reasoning and implementation). |

---

## 13. Summary — what this proposal actually is

Not a new ranking engine. Not a new eligibility engine. Not a new
similarity algorithm. It is a **vocabulary redesign** over already-
correct, already-tested machinery, plus **three genuinely new
metrics/mechanisms** (`hydrogen_bonds`, `binding_site_coverage`/
`important_residue_coverage`, and `binding_requirements.mode:
penalize`'s `essential_residue_satisfaction`) that reuse existing data
structures and the existing rank-then-combine formula unchanged.

**Resolved by this revision, following project-owner review — no
longer open questions:**
- `hydrogen_bonds` ships, scoped to docking-time ranking, distinguished
  explicitly from DD-049's rejected generic `interaction_count` (§6).
- The docking-ranking/MD-analysis workflow-context distinction is now
  explicit (§1a), including the real finding that MD-derived
  "occupancy" metrics are technically buildable today but belong in a
  separate, smaller `AnalysisEngine` enhancement, not this proposal's
  own scope.
- Eligibility gained a concrete `filter`/`penalize` mode design (§6a),
  fully consistent with the existing rank-then-combine mathematics,
  backward-compatible by construction (`filter` is the unchanged
  default).
- Default weights (§7) now carry per-metric scientific rationale, not
  only relative ordering.
- §8's migration policy is now concrete, not deferred: both
  vocabularies accepted with structured per-key deprecation warnings
  in the release that ships this proposal, old vocabulary removed at
  the next major release — plus a full old→new terminology mapping
  table (§8) a reader can use directly, without reconstructing it from
  the rest of the document.

**Nothing remains open in this proposal that the project owner has not
already resolved.** Every question this document originally posed —
vocabulary, eligibility mode, default-weight rationale, and migration
policy — now has a stated, reasoned answer, consistent with this
project's own frozen mathematical philosophy (§4) throughout.

**This proposal is now ARCHITECTURALLY FROZEN**, per explicit project-
owner review (`docs/DESIGN_DECISIONS.md` DD-074, Addendum 3) — the same
treatment `DD-052`'s YAML configuration architecture freeze received
before `DD-052A`–`DD-052C` implemented it in separate, reviewable
pieces. Freezing means: no further semantic debate about *what* the
redesign is — vocabulary, eligibility mode, default weights, and
migration policy are all settled as written above. Discussion from here
forward is scoped to *how* the frozen design gets implemented
faithfully (§14), not whether any of the above changes.

---

## 14. Implementation checkpoint plan (reserved: DD-074A–DD-074E)

**DD-074A DONE (`docs/DESIGN_DECISIONS.md` DD-074A). DD-074B–E not
started.** Recorded here, and mirrored in `docs/DESIGN_DECISIONS.md`'s
DD-074 Addendum 3 and `docs/ENGINEERING_ROADMAP.md` §5 [moved out of this repository 2026-10-01], so the frozen
design has a concrete, sequenced path to real code rather than sitting
as one large, hard-to-review PR — mirroring how `DD-052A`–`DD-052C`
implemented the `DD-052` YAML architecture freeze in separately
reviewable pieces. Each checkpoint below is scoped to a single
responsibility, must ship with its own tests (mirroring this project's
own real-verification discipline — no mocked GROMACS/PLIP boundaries,
no unsupported claims), and is committed as its own DD entry, not
folded into DD-074 itself.

- **DD-074A — Schema & parser. DONE.** New `binding_requirements`/
  `complex_requirements`/`important_residues`/`reference_compound`/
  nested `metrics: {name: {weight: N}}` vocabulary parsed in
  `workflow_config.py`. Old-vocabulary parsing kept working unchanged,
  each deprecated key (§8's terminology table) emitting its documented
  structured warning. Mixed old/new vocabulary in one document is a
  hard config error. No `ranking.py`/`candidate_eligibility.py`
  behavior touched — schema-and-parsing only, every new section
  compiling to the exact same internal objects the old sections already
  produced. **Two real corrections found during implementation** (full
  detail in DD-074A's own DD entry): `binding_site:` is deliberately
  NOT accepted yet (deferred whole to DD-074C, alongside
  `binding_site_coverage`, the only thing it could back — accepting it
  now would create a section with no valid consumer); and
  `essential_residues`' leaf key is `interaction` (per this document's
  own §2/§11 examples), not `interaction_type` as §12's more general
  discussion suggested. **Follow-up review resolved this fully, not
  partially:** `interaction` is now the leaf key across EVERY new-
  vocabulary section (`essential_residues`, `complex_requirements`,
  `important_residues` alike) — the initial split (only
  `essential_residues` renamed) was a real, avoidable inconsistency,
  fixed with zero backward-compatibility cost since neither
  `complex_requirements` nor `important_residues` had any real document
  written against them yet. §12's leaf-key table below is superseded on
  this one point for new-vocabulary sections; `eligibility`/
  `key_contacts` (old, frozen, deprecated) keep `interaction_type`
  forever, unaffected. `interaction_similarity`/`important_residue_coverage`
  also shipped in DD-074A as pure name aliases (zero new computation),
  narrowing DD-074C's real remaining scope below.
- **DD-074B — Eligibility layer. DONE.** `binding_requirements.mode:
  filter | penalize` implemented. `filter` unchanged since DD-074A
  (byte-identical to today's `eligibility` behavior). `penalize` adds
  `essential_residue_satisfaction`, reusing `KeyContactSet` verbatim
  (every predicate weight fixed at 1.0) rather than a new type -- the
  same real formula `key_contact_satisfaction`/`important_residue_coverage`
  already use, reducing to a plain matched/total fraction. `mode:
  penalize` never gates (`eligibility_expression` stays `None`); zero
  lines changed in `run_engine.py`'s per-candidate worker pipeline --
  only the existing `rank_compounds(...)` call site in `_finalize_ranking`
  gained the new `essential_residues` argument, identically to how
  `key_contacts` already flows through. Confirmed at a real,
  vina-executed end-to-end level
  (`tests/integration/test_workflow_pipeline.py::test_workflow_binding_requirements_penalize_mode_never_gates`),
  not only in unit tests. No changes to `candidate_eligibility.py`
  (a different, unrelated module -- the reference-chemistry-resolution
  eligibility stage, not this one) -- an initial misnaming in this
  checkpoint's own sketch, corrected during implementation.
- **DD-074C — Metric vocabulary. DONE. Narrower than originally sketched
  (see DD-074A above).** `hydrogen_bonds`/`binding_site_coverage` (the
  two genuinely new metrics, plus the `binding_site:` schema deferred
  from DD-074A) implemented in `ranking.py` as real metrics over
  `CompoundRankingRow.query_fingerprint.features` (§1, §6).
  `interaction_similarity`/`important_residue_coverage` do NOT need
  work here — they shipped as pure aliases in DD-074A.
  `_fractional_ranks`/`_rank_aggregate` untouched — every new metric
  plugs into the existing rank-then-combine pipeline, not a parallel
  one. `final_ranking.csv` and any manifest/report field naming that
  surfaces these metrics updated to match.
- **DD-074D — Documentation & templates. DONE.** `docs/USAGE.md` §8a
  gained a durable "Ranking-configuration vocabulary: new vs. old"
  section (new vocabulary as primary, old vocabulary via the migration
  note, §8's terminology table reproduced there for users updating
  existing workflow YAMLs); `src/dock2md/templates/workflow_advanced.yaml`
  fully migrated to `meta.schema_version: 2` and the new vocabulary
  (`complex_requirements` for its AND/OR-tree example, since
  `binding_requirements` is flat-only; nested-dict `metrics:` with all
  five real metrics from §11's own example). `workflow_minimal.yaml`/
  `workflow_standard.yaml` deliberately left untouched -- neither has any
  content the new vocabulary would change. `docs/examples/workflow_legacy_v1.yaml`
  also deliberately left untouched -- a different, independently-pinned
  file whose purpose is demonstrating the old vocabulary, which remains
  fully supported through Release N+1.
- **DD-074E — Cleanup (Release N+1 only, not part of the same release as
  A–D).** Old-vocabulary parser paths, the alias-handling logic, and the
  deprecation-warning machinery removed from `workflow_config.py`, per
  §8's two-release policy. Explicitly **not scheduled to start until
  Release N (DD-074A–D) has actually shipped** — recorded here so it
  isn't silently forgotten, not because it is ready to begin now.

No checkpoint above changes `_fractional_ranks`, `_rank_aggregate`, or
any DD-049/DD-051 invariant (never combine raw metrics of different
units, no generic `interaction_count`, no raw energetic score bonuses,
never zero-fill a missing metric) — every one of them is a vocabulary,
schema, or additive-metric change over the same frozen mathematics
(§4), confirmed at each individual checkpoint's own review, not just
asserted once here.
