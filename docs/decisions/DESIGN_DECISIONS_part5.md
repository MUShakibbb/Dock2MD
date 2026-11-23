# Dock2MD Design Decisions — part 5 of 8

Contains **28 entries**, `DD-178` through `DD-205` in ledger order.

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

## DD-178 — [IMPLEMENTED] Ranking metrics get a real off switch, relative weights, and self-contained configuration

**Status: PROPOSED, 2026-08-17.** Raised by the project owner while
reading `workflow_advanced.yaml`, in two parts: *"in ranking, I am not
clear about gnina scores such as cnn_score ... is it like (in line
`primary_metric: docking_score`) user will be able to replace cnn_score
with docking score? Then it should be transparent"* and *"some people
may not have any important residue coverage, but our design seems it
mandatory to put it here for using Ranking feature. We should enable
the feature of that every metric should be turn off, and when someone
turn off a metric then the weight of the metric automatically
redistributed to remaining metrics."*

Both halves were investigated against the shipped parser before any
design work, and both were confirmed. The second one is a real defect.

### What was measured first

Every claim below was produced by loading real configurations through
`load_workflow_config` — not by reading the template's comments, which
is what created the confusion in the first place.

**GNINA scores were never missing.** `primary_metric: cnn_score` loads
successfully under `engine: gnina`, and is refused under `engine: vina`
with `ranking.primary_metric 'cnn_score' is GNINA-only but the engine
is 'vina'`. `cnn_score` also works as a *weighted metric*, not only as
the pose selector. The legal set for that line is `docking_score`,
`docking_score_per_heavy_atom`, `cnn_score`, `cnn_affinity`,
`minimized_affinity`; interaction-derived metrics are rejected there
because selecting a representative pose by them would require PLIP on
every pose before one has been picked. So the owner's reading of the
line was correct, and the capability is real — what failed was
*transparency*: the value set lived in a prose comment two lines above
and in a commented-out "also available" list, while the line itself
read as though `docking_score` were the only word that belonged there.

**Turning a metric off does not work.** `important_residues` is
correctly conditional — required exactly when
`important_residue_coverage` is a metric, and rejected when present
without it — so a user with no known important residues *can* delete
both. But the weights then refuse the run:

- drop the metric, leave the other three weights alone →
  `ranking.metrics[*].weight must sum to 1.0 (within 1e-06); got 0.8`
- drop it and hand-renormalize to 0.50/0.25/0.25 → accepted
- keep the metric but set `weight: 0.0` → same sum refusal, and even if
  it passed, the metric would still demand its `important_residues`
  block, so it is not an off switch either
- disable enough metrics to leave one → `strategy 'weighted_rank_sum'
  requires at least two metrics, got 1`

So switching one metric off means doing arithmetic on all the others,
and switching off enough of them additionally forces a `strategy`
change. That is the defect.

**A third finding, unlooked-for.** `strategy: single` has no check that
exactly one metric is declared. `_rank_single` uses `spec.metrics[0]`,
so `strategy: single` with the four metrics the template ships is
accepted and ranks the entire screen by whichever metric happens to be
written **first in the file**, silently discarding the other three —
`docking_score` first ranks by `docking_score`, and moving
`binding_site_coverage` to the top of the same list ranks by
`binding_site_coverage` instead. Silent, and sensitive to nothing more
than the order the keys were typed in.

This is in scope rather than a separate note because the refusal
message this DD adds for "only one metric left" points the user at
`strategy: single`; telling someone to switch to a strategy that
silently ignores most of their configuration would make the fix worse
than the defect.

One thing that is *not* a defect, checked at the same time because an
earlier measurement of it was wrong: declaration order is preserved
end to end, and weights stay correctly paired with their metrics
(`{hydrogen_bonds: 0.3, docking_score: 0.7}` resolves to exactly
that). An initial probe appeared to show the parser reordering metrics
alphabetically; that was an artifact of the probe writing its YAML with
`yaml.safe_dump`, which sorts keys by default, not behaviour of the
parser. Re-measured with hand-written YAML in a known order. Worth
recording because the same trap will catch the next person who builds a
config fixture with `safe_dump` and then reasons about ordering.

### The decision

Four changes, approved by the project owner, plus one addition argued
for below.

**1. `enabled: false` on an individual metric, and only when false.**
A metric remains ON by being listed — presence enables, exactly as
`docs/YAML_DESIGN_PRINCIPLES.md` principle 3 requires. `enabled: false`
is an *additive* affordance written only when a metric is off; no
`enabled: true` appears anywhere in the shipped template. This matters
because a mechanical per-item `enabled: true/false` on every metric
would be 12 lines to express one bit of information, and principle 3
explicitly rejects a second way to say what presence already says.

The switch nonetheless earns its place under principle 2's own test —
it encodes something no present field does: *keep this metric's tuned
weight and its target-specific biology configured, but exclude the term
from the ranking function.* Commenting the metric out cannot express
that without deleting the configuration, which is precisely the
argument `filtering.yaml`'s category switches were granted on ("fine
for a file written from scratch but not for toggling a category a user
already configured").

Principle 3 currently sorts individual items into two kinds — a
magnitude you compare against (presence-based) or a separately-costed
invocation (its own `enabled`). A ranking metric is neither: it is a
**coefficient in a scoring function**, cheap to compute, whose meaning
is *relative to the other coefficients*. That is a third category the
principle did not anticipate, and it is the reason the presence-only
rule is insufficient here. `docs/YAML_DESIGN_PRINCIPLES.md` should gain
that third category; it currently lives on the unmerged PR #16 branch
and must be amended there, not from this branch.

**2. Weights become relative, normalized over the enabled metrics.**
Effective weight of enabled metric *i* is `w_i / Σ(enabled w)`. The
hard sum-to-1.0 error is withdrawn.

The compatibility argument is the strong one: **any configuration valid
today already sums to 1.0, so proportional normalization is a no-op for
it.** No existing run changes its results. What is genuinely given up
is that the sum check would catch a `0.04`-for-`0.40` typo; that is
accepted, because with relative weights those two are different
legitimate intents and no checker can distinguish them — the old check
caught the typo only as a side effect of a constraint that existed for
a different reason. `NaN`/`inf`/negative/boolean weights are still hard
errors, and a total of zero across the enabled metrics is a new hard
error, since it names no ranking function at all.

Normalization must never be silent, and the mechanism for that is the run
manifest: `RunStageDetail.ranking_weights` is populated from
`RankingSpec.weights`, which holds the **normalized** values, so
`output/run_manifest.json` records the ranking function that actually ran
rather than the ratios that were typed. That needed no new code — it
follows from normalizing in the parser rather than at ranking time, which
is a reason to prefer that placement.

A printed line when normalization changes a value was considered and
deliberately not added. `workflow_config.py` has no logging of any kind: it
is a pure parser, and giving it an I/O side effect for this one case would
cost more in architecture than it buys in visibility, given the manifest
already carries the authoritative record.

**3. Refuse, never auto-fall-back, when the enabled count stops fitting
the strategy.** Explicit owner decision. Auto-switching `strategy` when
disabling drops a user to one metric would be a silent change to the
science of the run. The refusals name the fix:

- fewer than two enabled under `lexicographic`/`rank_sum`/
  `weighted_rank_sum` → refuse, naming the enabled metric and offering
  `strategy: single`
- more than one enabled under `single` → refuse, naming the count and
  offering `enabled: false` or a multi-metric strategy. **This closes
  the third finding above.**
- zero enabled under any strategy → refuse

**4. The placeholder guard becomes scope-aware.** `reject_placeholders`
currently walks the whole document before any section is parsed, so a
metric switched off while still holding `residues: [A:***]` would
refuse a run that never reads those residues. The guard now skips any
subtree of a mapping carrying `enabled: false`. This is stated
structurally and therefore applies package-wide, not as a ranking
special case — `binding_requirements: {enabled: false, essential_
residues: [A:***]}` benefits identically. It is also what
`docs/YAML_DESIGN_PRINCIPLES.md` principle 4 already demands: a section
present with `enabled: false` must be a *true* no-op, and refusing to
start over its contents is not a no-op.

**5. (Addition, beyond what was approved.) Each metric's companion
configuration moves inside the metric.** `ranking.important_residues`
becomes `ranking.metrics.important_residue_coverage.residues`;
`ranking.binding_site.residues` becomes
`ranking.metrics.binding_site_coverage.residues`;
`ranking.reference_compound` becomes
`ranking.metrics.interaction_similarity.reference_compound`.

This is proposed rather than assumed, and it is separable — items 1–4
work without it. Three reasons it is worth taking:

It is what makes item 4 *structural*. With the companion blocks as
distant siblings of the metric that consumes them, a scope-aware
placeholder guard needs a hardcoded metric→section dependency map — a
second place to keep in sync, which is the kind of thing this ledger
keeps recording as the cause of defects. With them nested, "skip
disabled subtrees" is the entire rule.

It deletes an error class instead of validating it. The current parser
needs two symmetric errors — block without metric, metric without block
— because the two can drift apart. Nested, they cannot drift.

It lets the shipped template be runnable as shipped. The two
biology-dependent metrics can ship visible, fully shaped, and
`enabled: false`, with their `***` residues intact and inert. Today the
template cannot run at all until five placeholders are edited, which
was the owner's original complaint ("some people may not have any
important residue coverage") in its most concrete form.

The cost is real and worth stating: `ranking.important_residues` is
currently a prominent top-level section that the template flags as the
only values Dock2MD cannot guess, and nesting makes it deeper. That is
mitigated by keeping the "YOUR TARGET'S BIOLOGY" framing attached to
the nested blocks, and by the locality argument — nested, the residues
cannot be read without the metric that consumes them being right there.

`enabled: false` also *subsumes* principle 8's `# [OFF]` pattern for
anything with a real block: `interaction_similarity` was commented out
only because its `reference_compound` points at a file that will not
exist yet, and a disabled block is inert, so it can now ship visible
and switched off instead. Principle 1 (configuration visually dominant)
prefers that, and principle 8's `# [OFF]` remains correct for shapes
with no `enabled` of their own.

### Backward compatibility

Per principle 5, every old spelling keeps parsing forever, not for a
deprecation window: sibling `ranking.important_residues`, the older
`ranking.key_contacts`, `ranking.binding_site`,
`ranking.reference_compound`/`ranking.fingerprint_reference`, and the
old list-form `metrics:` + `weights:` pair. All are rewritten into the
new shape by a normalization layer, never by a second parser. Declaring
the same thing in both the old and the new place is a hard "define it
in exactly one place" error, never a merge and never last-one-wins.

The equivalence is proved by test, not asserted: the same intended
configuration loaded through both spellings must produce an identical
resolved config object, and the shipped template's resolved ranking
must match its pre-DD-178 values for every metric it still enables.

### Open, deliberately not decided here

Whether `binding_site_coverage.residues` should accept per-residue
weights. `ranking.py` fixes every binding-site predicate weight at 1.0
by design, and honouring a weight there would change what the coverage
fraction means — a scientific change, not a UX one. A `weight` key on a
binding-site residue is therefore refused with that explanation rather
than silently ignored.

### What was built

`workflow_config.py` gained one translation layer and one shared check, and
no second parser. `_normalize_dd178_ranking` runs before anything else looks
at the section: it drops every metric carrying `enabled: false` along with
whatever companion section that metric owns, and hoists each surviving
metric's companion block from inside the metric out to the sibling position
the existing compile paths already read. Every downstream rule —
GNINA-only legality, interaction-derived-while-interactions-disabled,
`primary_metric`, the residue compilers, the "configured but unused"
guards — therefore runs unchanged and reasons only about enabled metrics.

`_check_metric_count` owns the strategy/count rules for both vocabularies
and runs on the PUBLIC metric names, before weights are validated. That
ordering is deliberate: "your strategy does not fit how many metrics are on"
is a more fundamental problem than "this weight is not valid for that
strategy", and showing the second one first sent the user chasing weights
while the real problem was the strategy.

`_parse_weights` normalizes instead of demanding a unit sum, and refuses a
total of zero. `template_placeholders._walk` skips any subtree whose mapping
carries `enabled: false`, exported as `is_disabled_block` so the template
linters in `test_project_init.py` reuse the predicate rather than restating
it. `rank_engine._ranking_names_residues` replaces a three-key lookup that
would no longer see nested residues — missing that would have handed
`_build_ranking` an empty receptor index and turned a resolvable `A:GLU166`
into a spurious "no such residue" refusal on `dock2md rank`.

`workflow_advanced.yaml`'s ranking section was rewritten around all of it.

### Two things this DD's own tests caught in it

**The refusal was not actionable.** "Set `strategy: single`" walked the user
straight into a second error, because `single` rejects a `weight:` and the
weights were still sitting there. Found by writing a test that followed the
advice literally (`test_6_and_following_that_advice_exactly_makes_the_config
_valid`) and watching it fail. The message now names the weights too.

**The first "disabled metrics are not validated" test passed for the wrong
reason.** It used a nonexistent residue `Z:NOPE999` as the thing that should
be ignored — but a fully-qualified residue is accepted by the compile path
regardless (the receptor index only disambiguates *bare* names), so the test
would have passed whether or not disabled subtrees were skipped. Its
negative control is what exposed this: the control asserted the same input
is refused when the metric is ON, and it did not refuse. Rewritten around an
exact-duplicate contact, which DD-051 really does reject.

### Verification

`pytest -m "not slow"`, `PYTHONPATH` set to this worktree's `src` (the
editable install's `.pth` points at the canonical checkout, so a bare
`pytest` in a worktree measures a different source tree — see `CLAUDE.md` §8).

- `tests/unit/test_dd178_ranking_metric_switches.py`: **23 passed** — new.
- The affected suites together (`test_dd178_*`, `test_template_placeholders`,
  `test_project_init`, `test_workflow_advanced_template_dd165`,
  `test_workflow_config`, `test_workflow_config_ranking_vocabulary`):
  **432 passed**.
- Full suite: **3293 passed, 23 failed, 31 skipped**. Every one of the 23 was
  reproduced on pristine `origin/main` source with the same test files, so
  none is attributable to this change: `mk_prepare_ligand.py` and other
  external binaries are absent from the active conda environment
  (`test_dd126_*`, `test_ligand_preparer`, `test_pdb_ligand_source`,
  `test_pdbqt_companion_chemistry`, `test_redocking_validation`), plus the
  known `test_run_engine_broken_pool`/`test_run_engine_resume_orchestration`/
  ADMET/property-filter failures. `test_rdock_runner` passes in isolation
  both before and after, and fails only in the full run — ordering flake.

**Non-vacuity, by mutation.** Seven guards were broken one at a time in a
scratch copy of `src/` and the committed tests re-run against the broken
copy. All seven were caught; the unmutated control passed all 432:

| Mutation | Result |
|---|---|
| metric `enabled` ignored entirely | 16 failed |
| weights returned raw, not normalized | 5 failed |
| `single` count check removed | 3 failed |
| placeholder guard no longer skips disabled subtrees | 3 failed |
| all-zero weights accepted | 1 failed |
| companion block not dropped with its disabled metric | 1 failed |
| binding-site `weight` silently ignored | 1 failed |

The all-zero mutation initially SURVIVED, at 90 passed / 0 failed — its test
lives in `test_workflow_config.py`, which was missing from the first
mutation run's file list. Recorded because it is the failure mode mutation
testing exists to catch and the one that looks most like success: a guard
reported as covered by a harness that was not running its test.

### Superseded tests

Three tests pinned rules this DD withdrew, and each was updated deliberately
rather than deleted or loosened:

- `test_weighted_rank_sum_weights_must_sum_to_one` → `test_weights_are_
  relative_and_normalized`, plus a new test that a set already summing to 1.0
  is returned byte-identical (the backward-compatibility guarantee) and one
  that an all-zero set is refused.
- `test_nested_metrics_weights_must_sum_to_one` → the same change in the
  nested-vocabulary suite.
- `test_shipped_template_ranking_spec_matches_original_defaults` (DD-165's
  pin, which explicitly said a change here must be a deliberate new DD —
  this is that DD) now expects the two enabled metrics, and additionally
  asserts the surviving metrics keep their DECLARED RATIO: 0.40 : 0.20 is
  2 : 1 before and after normalization.

`workflow_advanced.yaml` also left `test_shipped_templates_with_target_
specific_science_are_unrunnable_unedited`, because it is now runnable as
shipped. Its safety did not disappear, it moved: two new tests assert that
the biology metrics ship `enabled: false`, and that switching one ON without
replacing its `***` refuses at load time.

### Follow-on, not done here

`docs/YAML_DESIGN_PRINCIPLES.md` needs principle 3's third category (a
coefficient in a scoring function, distinct from both a comparison threshold
and a separately-costed invocation). That file is on the unmerged PR #16
branch and must be amended there, not from this one.

A metric's resolved name is still its INTERNAL one: a config written with
`important_residue_coverage` records `key_contact_satisfaction` in the run
manifest, so provenance names a metric that appears nowhere in the user's
file. Noticed while investigating the transparency half of this DD, left
alone as a separate concern — fixing it changes manifest output, which is a
compatibility question of its own.

---

## DD-179 — [IMPLEMENTED — scoring only, default OFF; numerical defaults still uncalibrated] Geometry-aware ranking: distance and angle quality for explicitly named interactions

**Status: IMPLEMENTED (scoring), 2026-08-18 — default OFF, numerical
constants provisional.** This entry was written first as a design record
with no implementation, by explicit project-owner instruction; the scoring
was then reviewed and approved and built the same day. §6 is the
implementation addendum. Read the split as:

| | |
|---|---|
| **Built and shipped** | §1's frozen decisions, both scoring paths, both metrics, the YAML surface. Default OFF everywhere. |
| **Built but provisional** | Every number in §2 — σ, kernel shape, per-type optima and cutoffs. Internal to `geometry_quality.py`, module-private, exposed by no YAML key. |
| **Not started** | §3's calibration experiment, which is what turns a provisional constant into a defensible default. |

Nothing in §2 has been calibrated, so **no value in this DD is a
scientific default yet**. That is tolerable only because none of them can
influence a run that has not explicitly switched geometry on — proved, not
asserted, in `tests/unit/test_dd179_defaults_never_touch_geometry.py`
(see §6). Until §3 runs, a published claim must not rest on a geometry-
weighted ranking.

Source material: `D:/Research_works/Dock2MD/Publication/
DISTANCE_SCORING_DESIGN.md` (2026-08-17), a literature comparison of
three candidate designs, itself marked "DO NOT IMPLEMENT yet". This DD
records which of its conclusions the project is adopting, which numbers
remain open, and what evidence would close them. The scientific direction
below is the project owner's, stated after reading that document.

The problem in one line: the ranking layer grades interactions by
**presence** — `hydrogen_bonds` is a count, `important_residue_coverage`
is binary satisfaction, `binding_site_coverage` is a fraction of residues
touched — so a 2.8 Å hydrogen bond and a 4.0 Å one are worth exactly the
same, and a pose that merely reaches a residue scores like one that
engages it properly.

### What the code already provides, and what it throws away

Checked before designing, because it changes the size of the work by a
lot.

**The geometry is already measured and already persisted.**
`plip_runner.normalize_interactions` populates
`InteractionRecord.distance` and `.angle` for every interaction type it
normalizes — H…acceptor distance and donor angle for a hydrogen bond,
centre-of-charge distance for a salt bridge, ring-centroid distance and
angle for π-stacking, and so on — with every *additional* PLIP number for
that row (donor–acceptor distance, π-stack offset, a water bridge's
second angle) preserved verbatim in `details` rather than discarded. Both
`distance` and `angle` are columns in `interactions.csv`
(`interaction_dataset.py`). So neither option in the source document
needs new PLIP work, a new subprocess, or a dataset schema change.

**The fingerprint is where it is lost.** `fingerprint.canonical_feature_
key` reduces an interaction to `"{chain}:{resname}{resnum}:{interaction_
type}"` — for example `"A:PHE295:hydrogen_bond"` — and
`ranking.build_query_fingerprint` builds a `frozenset` of those strings.
Every geometry-blind consequence follows from that one reduction:
`interaction_similarity` is `compute_retention(...).jaccard_similarity`
over two such sets, and `KeyContactSet.satisfaction()` takes only
`query: InteractionFingerprint` and computes
`Σ(wᵢ·satisfiedᵢ)/Σ(wᵢ)` with `satisfiedᵢ ∈ {0,1}` from a predicate
against that set.

This is the single most useful finding for scoping. **Both** metrics the
owner wants geometry in are blocked by the **same** root cause, so one
change — carrying distance and angle alongside the feature key — unlocks
both, and neither metric needs its own geometry plumbing.

### 1. Decisions frozen now

These are settled and should not be reopened without new evidence.

**1a. No global geometry.** Distance and angle scoring applies to
exactly two places: interactions the user has explicitly named under
`important_residue_coverage`, and reference-anchored features in
`interaction_similarity`. It is **not** added to
`binding_site_coverage`, and there is no free-standing "geometry score"
metric. Binding-site coverage answers "how much of the pocket does this
pose engage", which is a question about extent, not quality; grading it
geometrically would also double-count against the two metrics above.
The source document's §10 left extending this to `binding_site_coverage`
open — this DD closes it as **no**.

**1b. `1/d` is rejected outright**, as scientifically invalid rather
than merely suboptimal. Closer is not better once an interaction has
formed: a 2.0 Å hydrogen bond is not stronger than a 2.8 Å one (the
optimum is ~2.7–3.1 Å), so a reciprocal rewards unphysically compressed
geometry and assigns near-infinite scores to clash-scale separations. It
is also unbounded, which no weighted-rank-sum term may be.

**1c. Every geometric score is bounded [0,1]**, with appropriate
geometry scoring high, progressively poorer geometry scoring lower, and
anything outside the interaction's valid detection range scoring exactly
0. Zero slope at the optimum — the score must not change sharply for
distance differences smaller than the pose error that produced them.

**1d. PLIP detection is the gate.** An interaction PLIP did not detect
scores 0, with no separate re-detection path in Dock2MD. Detection stays
PLIP's job with its own literature-derived distance *and angle* criteria;
Dock2MD grades quality only *inside* the detected range. This makes
"absent → 0" automatic rather than a rule that has to be enforced
separately, and it keeps Dock2MD from second-guessing a tool it has
already delegated detection to.

**1e. Scoring is interaction-specific, never one rule for all types.**
A hydrogen bond, a salt bridge, a hydrophobic contact and a π-stack
measure different quantities between different objects — donor…acceptor,
centre-of-charge, atom–atom, ring-centroid — over different ranges, and
differ in whether direction means anything at all. A universal distance
rule is invalid by construction. Where an interaction is directional
(hydrogen bond, halogen bond, π-stacking, π-cation, water bridge, metal
coordination) angle and orientation must eventually be scored too;
hydrophobic contact is distance-only by nature.

**1f. Hybrid source, reference first.** For a given residue + interaction
type: if the reference compound provides an *observed* geometry for that
feature, the candidate is scored by similarity to that observed geometry.
Where no reference geometry exists — which is the whole of
`important_residue_coverage` used without a reference compound — the
fallback is normalized satisfaction within the interaction-specific
PLIP/literature range. The fallback is what keeps the feature usable at
all rather than dead without a reference.

**1g. Default OFF, everywhere, permanently opt-in.** Current binary
behaviour is preserved exactly when the feature is not switched on: with
geometry off, quality ≡ 1 and every formula below reduces to today's
arithmetic, so no existing ranking moves. This is a DD-178-style
`enabled: false` block, not a new default.

**1h. Geometry improves an existing metric; it does not become a new
one.** Inside `important_residue_coverage`, quality multiplies presence
*before* the weighted fraction is taken —
`Σ(wᵢ·satisfiedᵢ·qualityᵢ)/Σ(wᵢ)` — so the metric keeps its meaning, its
name, its weight and its [0,1] range. Inside `interaction_similarity`,
geometry weights the feature overlap rather than sitting beside it. No
new top-level ranking metric is added by this DD.

**1i. The per-residue weight stays out of the shipped template.**
DD-178 removed it from the visible UX and this DD does not bring it back:
weighting individual residues remains supported and documented as
something the user types, and enabling geometry must not make the normal
ranking configuration any more involved than it is today.

### 2. Parameters that require benchmark calibration — deliberately NOT frozen

Each of these is a number or a policy that would look rigorous while
actually being a guess, so none of them gets a shipped default until §3
produces evidence. This is the part of the design most likely to be
probed by a reviewer, and picking now would be the single easiest way to
make the feature rank on docking noise while appearing principled.

**2a. Kernel shape.** Cosine ramp versus Gaussian. The source document
offers both — a cosine ramp from optimum to detection boundary for the
literature-range fallback, a Gaussian around the reference geometry for
the reference-anchored path — and there is no a-priori reason the two
paths must share a shape.

**2b. σ, the tolerance width.** The binding constraint is pose error, not
chemistry: Vina-family top-pose RMSD to crystal is ~1.5–3.0 Å (Eberhardt
et al., *JCIM* 2021), which is the same magnitude as the *width* of the
optimal ranges being graded. Any kernel narrower than the pose error
ranks on docking error rather than biology. σ ≈ 1.5–2.0 Å is the source
document's starting suggestion, to be calibrated against the pilot's own
measured top-pose RMSD distribution rather than adopted.

**2c. Whether σ is constant across interaction types.** Almost certainly
not — a halogen bond's σ-hole directionality and a hydrophobic contact's
broad, shallow preference do not deserve the same tolerance — but "one σ
per type" multiplies the number of uncalibrated constants by eight, so
this is itself a calibration question, not an assumption.

**2d. Angle: default-on or opt-in, and its weight.** The proposal is to
ship distance-only first with angle strictly opt-in, and σ_θ (≈20° as a
starting point) equally uncalibrated. Angle matters *more* than distance
for halogen bonds and is meaningless for hydrophobic contacts, so a
single angle policy across types is as suspect as a single σ.

**2e. Per-type optimal distances.** The literature ranges in the source
document's §3 (H-bond 2.7–3.1 Å; salt bridge 3.0–4.0 Å; hydrophobic
3.0–4.0 Å; π-cation 3.4–4.5 Å) are real and cited, but a reviewer will
ask "why 2.8 and not 3.0". Where a reference geometry exists this
question does not arise, which is a further argument for the
reference-anchored path being primary.

**2f. π-stacking offset, and multi-atom relays.** π-stacking quality is
not a centroid distance — offset and angular deviation carry the
parallel-displaced-versus-T-shaped distinction. Water bridges are a
multi-atom relay with two distances and two angles. Both are recorded as
out of scope for a first implementation, not solved.

### 3. Proposed validation experiment

The feature ships only if it *improves* enrichment, not merely changes
it. Anything less is a plausible-sounding metric with no evidence.

Add a ranking arm to the DEKOIS benchmark, now specified in-tree in
`docs/BENCHMARK_DESIGN.md` (see §13 on this citation), comparing three configurations over the
same poses — no re-docking, since the geometry is already in the
interaction rows:

1. the docking-score baseline,
2. binary `interaction_similarity` (today's behaviour),
3. geometry-weighted `interaction_similarity` (this design).

Arm 3 is run across the candidate kernel shapes and σ values from §2
rather than at one guessed setting; the calibration output *is* the
choice of default. The pilot's own top-pose RMSD distribution is measured
in the same pass and is what σ must be justified against — this is the
one experiment that can distinguish "grades biology" from "grades pose
error", and it is cheap because it re-ranks existing output.

Reporting requirement: enrichment must be reported per target, not only
pooled. A geometric weighting that helps on average while degrading
specific targets is a different and more interesting result than a
uniform gain, and pooling would hide it.

The primary claim this feeds is H1 in `NOVELTY_CLAIMS.md`
(chemistry-faithful, explainable ranking); the quality-scale idea is
precedented — SPLIF (Da & Kireev, *JCIM* 2014,
[10.1021/ci500319f](https://doi.org/10.1021/ci500319f)) introduced
distance-resolved interaction similarity and showed it beats binary IFP
in virtual-screening enrichment, and IFP rescoring (Marcou & Rognan,
*JCIM* 2007) showed reference-anchored interaction geometry improves
ranking. Dock2MD's contribution is not the idea but making it
declarative, per-interaction-type and explainable.

### 4. Dependency — the reference geometry has to exist

The reference-anchored path (1f, and the primary half of the design)
requires the reference compound's *observed* distances and angles. Today
`ranking.metrics.interaction_similarity.reference_compound` accepts only
`interactions_csv`, and a third-party CSV cannot be relied on to carry
geometry at all.

This is a real prerequisite, and it is the strongest argument for the
pending change that would let `reference_compound` accept a structural
reference (a complex, or receptor + pose) processed by Dock2MD's own
pipeline: not that a CSV is inconveniently unpredictable, but that only
our own analysis *guarantees the reference geometry is present and was
measured the same way as the candidate's*. Comparing a candidate distance
against a reference distance produced by another tool's conventions would
be a category error.

That change is not part of this DD and is still open on one point — a
bare complex PDB carries no ligand chemistry, and Dock2MD has never
derived chemistry from a structure alone (DD-171, DN-008;
`workflow_existing_docking.yaml` requires `ligand_dir` for exactly this
reason), so the complex form needs an accompanying chemistry reference or
must be dropped in favour of receptor + pose, whose pose file carries its
own chemistry.

### 5. Explicitly out of scope

No change to `binding_site_coverage` (1a). No new top-level ranking
metric (1h). No re-detection of interactions (1d). No MD-derived
occupancy or persistence — that is a trajectory concept and belongs to
the analysis pipeline, not to docking-time ranking, which sees exactly
one pose per compound.

Two conditions were written here as prohibitions and one has since been
met: the YAML shape and the scoring logic WERE reviewed and approved
(2026-08-18) before any code was written, which is what unblocked §6. The
other stands unchanged and is not time-limited: **no shipped numerical
default until §3 has produced one.** The constants that exist today are
provisional and internal, never defaults in the scientific sense.

### 6. Implementation addendum (2026-08-18)

The scoring in §1 is now built, approved by the project owner after review
of the YAML surface and both equations. §2's parameters remain uncalibrated
and §3's experiment remains unrun — the feature ships **default OFF** and no
numerical default is exposed.

**`geometry_quality.py`** is the whole scientific core, and it is a pure
module: `quality_within_range` (Path B, the cosine ramp from the
interaction's literature optimum to PLIP's detection cutoff),
`quality_against_reference` (Path A, a Gaussian centred on the reference's
observed geometry), and `best_quality_within_range` (the max rule). σ, the
kernel constants and the per-type optima live there as module-private
values, deliberately not exported and deliberately not configurable.

**The geometry travels with the fingerprint.** `InteractionFingerprint`
gained a `geometry` field — sorted, hashable, defaulting to empty — built by
one shared `build_geometry_index` so the live path
(`build_query_fingerprint`, from interaction records) and the offline path
(`build_fingerprints`, from interactions.csv) cannot drift into two notions
of the same fingerprint's geometry.

**It also had to survive a resume**, which is the one non-obvious hazard
here and the same class of defect DD-135 recorded: geometry is a ranking
INPUT once the feature is on, so a checkpoint that dropped it would make a
resumed run rank differently from an uninterrupted one, silently, and only
for the restored compounds. `_fingerprint_to_dict`/`_fingerprint_from_dict`
round-trip it, and a checkpoint written before the field existed still
resumes and simply carries no geometry.

**Which metrics grade geometry rides on `RankingSpec`** as a
`GeometryScoring`, rather than as its own argument threaded through every
ranking signature — it is part of "what ranking was asked for" in the same
way the strategy and the weights are, and a second channel would be a second
thing to keep in sync with the resolved config.

One check was written and then removed as **dead code**, recorded because
the reasoning generalizes: a "geometry enabled on a metric that is not
ranked on" error cannot fire, since `geometry:` lives inside its metric and
is only read for an enabled one. A geometry block inside a *disabled* metric
is inert along with the rest of that block — which is DD-178's rule, and the
reason its switch is worth having.

**Verification.** `pytest -m "not slow"`, `PYTHONPATH` set to the worktree's
own `src`. 21 tests in `test_dd179_geometry_quality.py` pinning the four
properties (bounded; never `1/d`; flat at the optimum; interaction-specific),
19 in `test_dd179_geometry_scoring_integration.py` covering the wiring, the
config surface and the shipped template. Full suite: **3333 passed, 23
failed, 31 skipped** — the same 23 pre-existing failures as before this
change, in the same files, every one already reproduced on pristine
`origin/main` (missing external binaries in the active conda environment,
plus known flakes).

The test that matters most is the group asserting **off is bit-identical**:
geometry may be present on every new fingerprint, and while the feature is
off it must change nothing, for any distance including a poor one. A scoring
change that quietly altered existing rankings would invalidate results the
project has already produced, so that is the precondition for shipping this
at all, not a nicety.

**The provisional constants are unreachable by default, and that is
tested.** This is the condition the whole "implemented but uncalibrated"
position rests on, so it is demonstrated rather than argued.
`geometry_quality`'s scoring functions have exactly two call sites in the
package, both inside `ranking.py`, and both sit behind an explicit gate:
`KeyContactSet.satisfaction` computes quality only under `if use_geometry:`,
and `geometry_weighted_similarity` returns the plain Jaccard value before
touching geometry when it is off. `use_geometry` comes from
`RankingSpec.geometry`, which is `GEOMETRY_OFF` unless a `geometry:
{enabled: true}` block was written, and no shipped template writes one.

`tests/unit/test_dd179_defaults_never_touch_geometry.py` proves it by
making every `geometry_quality` entry point raise, then running real
ranking with geometry disabled and fingerprints that DO carry geometry
data. It also carries the negative control that gives those tests meaning:
with geometry ON the patched functions are reached and do raise, so a
broken fixture cannot make the suite look green. A final test pins that σ,
the kernel constants and the per-type table stay module-private, so
exposing one later is a deliberate act rather than a rename.

Still open and unchanged: everything in §2, the §3 experiment, and the §4
dependency on `reference_compound` accepting a structural reference — until
that lands, Path A can only anchor to a reference loaded from a previous
Dock2MD `interactions.csv`, which does carry the geometry columns.

### 7. `reference_compound` — revised design (2026-08-18)

§4 recorded that the reference-anchored path needs a structural reference.
The first draft of that interface made an explicit chemistry file mandatory
on the complex form, put PLIP inside config loading, and assumed the pose
had to be an SDF. The project owner challenged all three. Investigating each
changed two of them and confirmed the third, so the reasoning is recorded
here rather than only the outcome.

**7a. Explicit chemistry is NOT required for the complex form.**

The draft's argument was DD-171/DN-008: Dock2MD never derives ligand
chemistry from a structure alone. That principle is real, but it does not
apply here, and the reason is specific: **PLIP only ever reads a PDB.**
`PLIPRunner.analyze` calls `PDBComplex.load_pdb`, and a PDB cannot carry
bond orders at all. Handing PLIP a chemistry-restored complex does not give
it bond orders either — `prepare_complex` writes a PDB too. So requiring a
chemistry file on this form would require something that provably cannot
reach the consumer.

What chemistry restoration *does* put into a PLIP input is explicit
hydrogens (`prepare_complex` applies `Chem.AddHs` unconditionally) and clean
element columns. That is a real but narrow benefit, and it is worth exposing
as an **option**, not a requirement: candidates reach PLIP with explicit
hydrogens, so a reference whose ligand has none is being treated
asymmetrically in exactly the interaction type most sensitive to it. A user
whose complex already carries hydrogens — as any complex Dock2MD itself
produced does — needs nothing extra.

The empirical comparison this conclusion would ideally rest on (PLIP on a
bare complex versus the same complex chemistry-restored) could **not** be
run here: every attempt failed inside PLIP's own loader, on the committed
`tests/fixtures/cid3152/expected_complex.pdb`. **The claim in 7a is
therefore argued from the code path, not measured**, and the measurement is
left for the DD-179 §3 benchmark.

That failure was chased down rather than assumed, because the first two
explanations for it were both wrong and both plausible:

* *Not* the `serialize_complex_for_plip` condition (a `.pdbqt`-derived
  receptor carrying AutoDock atom-type codes where PDB expects the element).
  DD-061A found exactly that, and **DD-061B already fixed it** —
  `ComplexWriter.add_original_protein` now patches the column via
  `_patch_receptor_element_column`. Checked on the current fixture: protein
  and ligand lines are both 80 columns with a correct element field
  (`' N'`, `' O'`).
* *Not* a malformed Dock2MD file. OpenBabel parses the same content
  directly without complaint (5054 atoms).

Isolating column by column: blanking the non-standard charge field
(cols 67-76) does **not** help, while truncating the line before the element
column makes PLIP accept the file.

**Corrected 2026-08-18, and the correction matters more than the finding.**
An earlier revision of this paragraph concluded the trigger was "inside
PLIP's own correction pass in this environment", and tied it to the cluster
of PLIP/OpenBabel-adjacent failures on pristine `origin/main`. That is
retracted. PLIP loads and analyses a minimal hand-written receptor+ligand
PDB here without complaint, so **PLIP is working**; the failure is specific
to this file, and blaming the environment was the comfortable answer rather
than the measured one.

Two of the intermediate measurements were also invalid, for a reason worth
recording because it will catch someone else: they ran from a scratch
directory containing a file named `bisect.py`, which shadows the standard
library's `bisect` and so breaks `import random` for any process started
there. Every result from that directory read as a PLIP failure regardless of
input. Re-measured from a clean directory.

What survives: PLIP loads a minimal complex and does not load this one. The
cause is still unidentified. It is **not currently reachable** — the
pipeline serializes the in-memory `Complex` and never re-reads the written
file — but it must be identified before any campaign that feeds saved
structures back through PLIP, which is exactly what a geometry-calibration
campaign would do.

**Dock2MD's own pipeline is unaffected**, and the reason is worth stating
because it is exactly the design point 7c turns on: the run pipeline never
round-trips a complex through a file on the way to PLIP. It serializes the
in-memory `Complex` with `serialize_complex_for_plip` every time. The moment
a user-supplied complex becomes an INPUT, that stops being automatic — which
is the argument for 7c.

**7b. The pose may be any format the pipeline already reads, and
`reference_ligand` is required only when that format is not enough.**

No new rule is needed, because `generic_parser` already decides this and
documents why. A `.sdf`/`.sd`/`.mol2` pose is used directly **iff** it has
both a real bond table AND at least one explicit hydrogen; anything else —
`.pdb`, `.pdbqt`, or a heavy-atom-only SDF extracted from HETATM records —
falls through to coordinates-only and requires a companion reference ligand.
That predicate exists because trusting a bonds-but-no-hydrogens file
silently produces a hydrogen-less complex, "reintroducing the exact defect
class DD-082/083 already found and fixed".

So `reference_ligand:` is optional, and the condition under which it becomes
required is the one the package already enforces everywhere else. Reusing
that predicate rather than writing a second one is the whole point: two
notions of "is this chemistry sufficient" would drift.

**7c. Reference preparation and PLIP move OUT of config loading.**

The draft resolved the reference to an `InteractionFingerprint` inside
`_load_reference_fingerprint`, during `load_workflow_config`. The owner
asked whether that is really necessary. It is not, and the investigation
above is the clearest argument against it: a user-supplied `complex.pdb`
generally **cannot be handed to PLIP as-is**. It has to be read, normalized
and re-serialized through `serialize_complex_for_plip` first — which is
preparation work, with a subprocess-equivalent cost and its own failure
modes, sitting in a module that today has no logging and no I/O beyond
reading the files it validates.

The split is therefore:

* **Config load** validates only: exactly one form is present, every named
  path exists, the pose suffix is one the pipeline reads, and
  `reference_ligand` is present when the pose form cannot supply chemistry
  on its own. All cheap, all pure, all the kind of error worth catching in a
  second rather than an hour.
* **Execution** resolves the reference to a fingerprint, immediately before
  ranking needs it: normalize the structure, run PLIP through the same path
  the candidates use, build the fingerprint with the same
  `build_query_fingerprint`.

This is also what makes the comparison meaningful. The reason to prefer a
structural reference over an arbitrary CSV is that Dock2MD analysed it the
same way it analysed the candidates; that guarantee comes from running the
*same* pipeline, which only exists at execution time.

The `interactions_csv` form stays resolvable at config load — it is two file
reads and no analysis — but it will follow the same deferred path for
uniformity rather than keeping a second resolution point.

**7d. Still exactly three forms.** No `mode:` key, no fourth top-level
reference type. The form is chosen by which of `complex` / `receptor` /
`interactions_csv` is present, exactly one is allowed, and
`reference_ligand` is one optional companion with ONE meaning in both
structural forms: "here is what the ligand actually is". Config keys:

    complex, receptor, pose, reference_ligand, interactions_csv,
    identifier, pose_index

`pose_index` replaces the draft's overloaded `pose:`-as-integer for the
interactions_csv form. The draft kept `pose: 1` there for backward
compatibility while `pose:` meant a FILE in the receptor form; that
overload was defensible only because the forms are mutually exclusive, and
it is not worth defending. The old `pose:` integer spelling keeps parsing
inside the `interactions_csv` form forever (principle 5), so no existing
config breaks.

**Superseded by §9-§11 and now implemented.** This section records the
design as it stood mid-review; §8 removed the receptor, §9 removed the
stored-dataset form and the complex form, and §11 is the shape that
shipped. The code landed after the owner approved that final shape.

### 8. `reference_compound` — the receptor is not an input (2026-08-18)

Project-owner observation, offered tentatively ("as I am not 100%
confident") and correct: a reference interaction profile is only comparable
against the **same receptor**, so `receptor:` has no business being an input
to `reference_compound` — the workflow already declares one.

Checking it turned up more than a redundant key.

**8a. The same-receptor requirement is real.** A fingerprint feature is
`"{chain}:{resname}{resnum}:{interaction_type}"` — `A:PHE295:hydrogen_bond`.
`interaction_similarity` is set overlap between two such collections, so the
comparison presupposes that `A:PHE295` denotes the same residue of the same
protein on both sides. Against a different receptor — or the same protein
in a different PDB entry, a renumbered construct, or with different chain
IDs — the overlap is still computable, still bounded, still looks like a
similarity, and means nothing.

**8b. Nothing enforces it.** `compute_retention` guards exactly two things
before comparing: matching `chemistry_basis` and matching `FeaturePolicy`.
Neither is about the receptor, and `InteractionFingerprint` carries **no
receptor provenance whatsoever** — no path, no hash, no numbering identity.
So today a reference loaded from any `interactions.csv` at all is compared
without objection.

This is the failure shape this ledger keeps recording: silent, scientific,
and plausible-looking on the way out. It is **out of scope for DD-179** and
is recorded here as a finding to fix on its own terms — the fix is receptor
provenance on the fingerprint plus a third guard in `compute_retention`
alongside the two that already exist, so a mismatched reference is refused
rather than quietly scored.

It also sharpens what DD-179 should ship: adding `receptor:` to
`reference_compound` would have *invited* exactly the mismatch nothing
currently catches, by making a second receptor easy to name.

**8c. Two forms, not three.** With the receptor coming from the workflow,
`complex:` and `receptor + pose` collapse into one input — the known
binder's **pose** — because the only thing either was ever supplying was
ligand coordinates:

    pose: reference/known_binder.sdf     # or .mol2 / .pdb / .pdbqt
    reference_ligand: reference/lig.sdf  # only when the pose lacks chemistry

A pose file that happens to contain the protein (a crystal complex PDB) is
still just a pose file: the ligand is picked out by the same auto-detection
`prepare_complex` already uses (DD-105's `resolve_ligand_resname`), and its
protein records are ignored. That is a real simplification rather than a
renaming — one key instead of three, and no way to express the unsafe case.

The `complex:` spelling is therefore dropped before it ever shipped. It was
in §7 for one turn and never implemented; keeping it would mean either
ignoring a receptor the user explicitly named (confusing) or honouring it
(unsafe, per 8b).

**8d. The final shape.**

    reference_compound:
      pose: reference/known_binder.sdf      # ONE of the two forms
      reference_ligand: reference/lig.sdf   # optional, see 7b

      # interactions_csv: reference/out.csv # a PREVIOUS Dock2MD run
      # identifier: known_binder
      # pose_index: 1

Exactly one of `pose:` / `interactions_csv:` is present. The receptor is
never named here and always comes from the workflow's own `receptor:` —
which is worth stating in the template, because "which receptor was this
reference measured against" is precisely the question 8b shows nothing else
is answering.

### 9. `reference_compound` — one input (2026-08-18)

Third and final simplification from the project owner, and the design is now
one key.

**9a. `interactions_csv:` is dropped from the interface.** Its rationale was
"reuse a previous Dock2MD run", but a previous run's reference is reachable
from that run's own pose file, so the CSV form bought a second input shape
for something the pose form already does. Dropped as complexity without
value.

**It keeps parsing forever.** `ranking.reference_compound.interactions_csv`
and the older `ranking.fingerprint_reference` are shipped spellings and
principle 5 is permanent, not a deprecation window: existing configs load
unchanged. What changes is that the template stops advertising them, exactly
as DD-178 handled the sibling companion sections. Dropping the *advertised*
option and dropping *support* are different acts, and only the first one is
happening.

**9b. Multi-pose input, first pose taken, user not asked — with one real
distinction.** The owner's instruction is that Dock2MD should not make the
user declare whether their file holds one pose or many. That is right, and
mostly already true, but "take the first" means two different things:

* A **docking output** (`.pdbqt` with `MODEL` blocks) is *ordered by score*.
  Pose 1 is the top pose by construction, so taking it silently is reading
  the file's own convention, not guessing. `parser.py` already reads
  MODEL-framed PDBQT with a pose index (DD-148), so this needs no new
  semantics.
* A **structure ensemble** (a multi-`MODEL` `.pdb`, an NMR deposition,
  alternate locations) carries no such ordering. "First" there is file
  order, which means nothing scientifically. The existing code refuses on
  precisely this ambiguity — `identify_receptor_bound_ligand` performs
  "multi-MODEL/altLoc rejection, refuses on real ambiguity instead of
  guessing", and DD-102 left multi-record selection for generic formats
  explicitly unresolved rather than picking a semantics.

So: **take pose 1 silently for docking-output PDBQT; keep the existing
refusal for an ambiguous multi-model PDB.** That honours the instruction
where it applies — the user is never asked to declare single-versus-multi —
without silently picking a member of an unordered ensemble, which is the one
case where a wrong pick is invisible and changes the reference the entire
ranking is anchored to.

**9c. `.pdb` is the example, and `reference_ligand` is the normal companion,
not an exotic one.** A co-crystal ligand is the commonest thing a user will
have to hand, so the template shows a `.pdb`. That has a consequence worth
stating in the template rather than discovering: a deposited ligand PDB
generally carries heavy atoms only — no bond table and no hydrogens — which
is exactly the case `generic_parser` classifies as coordinates-only and for
which a companion chemistry file is required. `reference_ligand:` will
therefore be needed *most* of the time with a `.pdb` or `.pdbqt` pose, and
rarely with a real `.sdf`/`.mol2`.

This is not a new rule being introduced for the reference; it is the same
predicate (`bonds and has_hydrogens`) the pose pipeline already applies,
existing because trusting a bonds-but-no-hydrogens file silently produced
hydrogen-less complexes (DD-082/083).

**9d. Final shape — one input.**

    reference_compound:
      pose: reference/known_binder.pdb      # pdb | pdbqt | sdf | mol2
      reference_ligand: reference/lig.sdf   # what the ligand IS; needed
                                            # whenever the pose has no bond
                                            # table + hydrogens of its own

No form selection, no `mode:`, no receptor (§8), no CSV. The receptor is the
workflow's own; a pose file containing protein records has its ligand picked
out by the existing auto-detection and its protein ignored; a multi-pose
docking file contributes its first pose.

### 10. Receptor mismatch — concern withdrawn, and what replaces it (2026-08-18)

§8b recorded that nothing enforces the same-receptor requirement, and a
separate DD was proposed for it. **That proposal is withdrawn**, on the
project owner's reasoning, which is correct and worth stating because it is
the argument for the whole §9 simplification:

Once `reference_compound` is a pose and nothing else, **both sides of the
comparison are generated by Dock2MD against the same receptor** — the
workflow's own. The reference complex is built from `receptor:` plus the
supplied pose, analysed by the same PLIP path as every candidate, and
fingerprinted by the same `build_query_fingerprint`. `A:PHE295` therefore
cannot denote two different residues, because there is only one receptor in
the run. The guard §8b asked for would be checking an invariant the design
now enforces structurally, which is always the better way to get one.

The danger was **specific to importing a precomputed profile**: an
`interactions_csv` whose feature keys were produced elsewhere, against a
receptor Dock2MD never saw. Removing that input removes the route.

Two things survive, and neither justifies the withdrawn DD.

**10a. The legacy CSV spelling still parses.** §9a keeps
`interactions_csv`/`fingerprint_reference` working forever for existing
configs, so the imported-profile route — and with it the §8b hazard —
remains reachable by anyone already using it. It is unadvertised, it is not
what any new config will do, and it is bounded to that one spelling. Worth
knowing, not worth a safety feature: a user on the old spelling is using a
dataset they produced. If it is ever revisited, §8b's analysis and the
residue-existence check proposed there are the starting point.

**10b. The real residual is coordinate frame, not residue numbering.**
This one is new, and it is the honest replacement for the withdrawn concern.

A pose is used **as supplied**. Dock2MD does not superpose it onto the
receptor. So a co-crystal ligand lifted from a different PDB entry of the
same protein — exactly the input §9c makes the headline example — is in
*that* entry's coordinate frame, and dropping it into this workflow's
receptor without aligning first puts it somewhere meaningless. Numbering is
not the problem here; geometry is. The two structures can agree perfectly on
residue identity and still be in different frames.

Note the asymmetry with the old concern: a numbering mismatch produced a
plausible-looking similarity, whereas a frame mismatch produces a ligand
sitting in solvent, which yields few or no interactions. That is far more
visible, and the existing floor already catches the worst of it — a
reference that produces no fingerprint at all is already a hard error.

What remains uncaught is the middle: a partly-overlapping frame giving a
handful of spurious contacts. The cheap, honest mitigation is documentation
plus the existing floor — the template must say the pose is used as-is and
must already be aligned to `receptor:`. A superposition step would be a real
feature with real choices (what to align on, how to report RMSD), and is not
proposed here.

### 11. Final user-facing shape (2026-08-18, approved)

    interaction_similarity:       # contact overlap with a known binder
      enabled: false
      weight: 0.20
      reference_compound:
        pose: reference/known_binder.pdb   # pdb | pdbqt | sdf | mol2;
                                           # analysed against `receptor:` above,
                                           # and used AS-IS -- align it first
        # Needed only when the pose carries no bond table + explicit
        # hydrogens of its own, which a deposited co-crystal PDB usually
        # does not:
        # reference_ligand: reference/ligand.sdf
      geometry:
        enabled: false

`reference_ligand` ships commented out rather than shown alongside `pose:`.
Displaying both made a conditional input look mandatory, and the normal
reader should see one input. This is the `# [OFF]` pattern
(`docs/YAML_DESIGN_PRINCIPLES.md` principle 8) used for what it is for: a
real, valid, commented-out shape that is copy-uncomment-done, rather than a
prose footnote describing a key the reader has to reconstruct.

### 12. The PLIP loading failure, diagnosed (2026-08-18)

§7a left this unidentified and flagged it as blocking any campaign that
feeds saved structures back through PLIP. It is now understood, and it is
**ours, not PLIP's**.

**What OpenBabel actually objects to.** Instrumenting PLIP's own parser and
handing its output to OpenBabel directly produces the message the wrapped
`SystemExit` was hiding:

    columns 77-78 should contain the element symbol of an atom,
    but OpenBabel found '  ' (atom 4)

**Why columns 77-78 are blank.** A receptor supplied as `.pdbqt` carries an
AutoDock partial-charge field in columns 67-76, which pushes the atom-type
token to the end of the line rather than into 77-78.
`ComplexWriter.add_original_protein` passes those receptor lines through
verbatim — deliberate, so `build`/`batch` reproduce the source faithfully —
with DD-061B patching the element. Run on a real fixture line:

    before  '...  1.00 68.26    -0.271 OA '   cols 77-78 = ' O'
    after   '...  1.00 68.26    -0.271  O '   cols 77-78 = '  '

DD-061B fixed the element's **value** (`OA` -> `O`, correctly, from the
parser's own resolved `Atom.element`) but preserved its **position** at the
end of the line. Its docstring is explicit that the field is "always the last
two characters of the line's significant content", which is true of the
PDBQT-derived token — and is exactly the assumption a PDB reader does not
share, because the format is column-addressed. The value became right while
the position stayed wrong, so the file went from "wrong element" to "no
element", which OpenBabel rejects outright.

The committed `tests/fixtures/cid3152/expected_complex.pdb` still carries
1636 raw AutoDock codes (`OA` 748, `HD` 864, `SA` 13, `NA` 11), so it
predates DD-061B; but the patched form is not readable either, which is the
finding that matters. This is a real defect in Dock2MD's written output, not
a stale fixture.

**PLIP's own repair cannot save it, and makes it worse.** `fix_pdbline`
recognizes AutoDock codes and rewrites them with
`pdbline.strip()[:-2] + ' ' + element + '\\n'`, which assumes the code is the
last token with no charge field after the B-factor. With our layout the
replacement lands outside 77-78 as well, and because that branch appends a
newline while the function also returns `pdbline + '\\n'`, it injects one
blank line per converted atom — 1636 of them here.

**Scope.** Not reachable through the running pipeline: `serialize_complex_
for_plip` builds a clean PDB from the in-memory `Complex` rather than
re-reading the written file, which is why every existing PLIP path works and
no test covers this. It IS reachable by anyone who opens a `--keep-complexes`
output in another tool, by the DD-179 §11 `pose:` reference if pointed at a
Dock2MD-written complex, and by any calibration campaign that re-analyses
saved structures. That last one is why this blocked the geometry work.

**Proposed fix, as its own DD** (bug-fix/feature separation): write the
element into columns 77-78, the position the format defines, rather than
into the last two characters of whatever the source line happened to be.
That means normalizing the receptor passthrough's trailing fields instead of
preserving them byte-for-byte — which is a deliberate narrowing of
`add_original_protein`'s fidelity promise and needs to be decided as such,
not slipped in. A conformance test (every written ATOM/HETATM line carries a
non-blank element in 77-78, and the result loads in OpenBabel) is the
acceptance criterion.

**Two measurement lessons**, recorded because both produced confident wrong
answers earlier in this same investigation: a scratch directory containing
`bisect.py` shadows the standard library and makes every subprocess started
there fail in a way that reads as a PLIP failure; and PLIP wraps the real
cause in `SystemExit(1)` via `sys.exit`, so the actionable OpenBabel message
only appears when its parser is driven directly.

### 13. Addendum (2026-08-18; rebased 2026-09-23): the ranking claim is scoped, and §3's citation was stale

Three corrections from a read-only audit of the benchmark plan against the
implementation, made before any DEKOIS compute was scheduled. Rebased onto
the September benchmark record: where that changed a statement, the change
is noted inline.

**1. §3's citation of the benchmark plan was wrong, and the plan was not in
this repository.** §3 cited `BENCHMARK_ENRICHMENT_PLAN.md`. The plan
current in August was `BENCHMARK_EXECUTION_PLAN.md` (2026-08-17), which
superseded it and sat with it in the out-of-tree `Publication/` directory.
This is worth recording rather than silently fixing. An audit searched
every branch and all history for the cited name, found nothing, and
concluded the file had never existed. That conclusion was exhaustive
within the repository and wrong outside it. **An untracked specification
cannot be versioned against the code it specifies, and this is what that
costs**: the name drifted, the citation went stale, and nothing could detect
it. *Since resolved:* the design is now in-tree as
`docs/BENCHMARK_DESIGN.md` (with `docs/BENCHMARK_EVALUATION_SPEC.md`), and
§3 cites that.

**2. §3's three arms cannot be built from `dock2md rank`'s inline flags.**
The inline path builds only `{strategy, metrics}` and has no slot for a
fingerprint reference or a geometry block, so arms 2 and 3 are refused with
"… is a ranking metric but no 'reference_compound' was configured"
(`workflow_config/ranking.py`). All three arms must be driven by
`rank --config <yaml>` over one shared `interactions.csv`. This was verified
against the parser, not inferred: arms 2 and 3 build identically except that
`geometry.interaction_similarity` flips from False to True, which is the
entire geometry contrast. The parser also selects old or new vocabulary from
the *shape* of `metrics`, not the metric name. The nested-mapping form marks
the new vocabulary, so `fingerprint_reference` can never be combined with
it. The benchmark uses the new vocabulary throughout.

**3. The ranking claim is now explicitly scoped, and does not redefine the
corpus.** The audit found a real conflict, not a wording problem.
`VALIDATION_FRAMEWORK.md` Part VII declined DUD-E and LIT-PCBA and closed by
calling that "the cleanest available signal to reviewers that this is not a
docking benchmark". Meanwhile this DD gates Geometry on exactly such a
benchmark, and the plan lists LIT-PCBA as a secondary dataset. On the
project owner's decision (2026-08-18), the project makes **two** separately
scoped claims:

* the **conservation** claim, evidenced by the validation corpus;
* the **ranking** claim, that Dock2MD produces a meaningful and explainable
  ordering after docking, **to be evaluated** independently on DEKOIS.

It is evaluated, not yet evidenced. Experiment A
(`BENCHMARK_DESIGN.md` §8.4) is complete and deliberately draws no
conclusion. Validation D, which carries the pre-registered retrieval
question (§4.5; DD-197), is designed but not executed. The framework's §2
and Part VII now say so, and its dataset declines are re-scoped to
reconstruction validation, not reversed.

The separation is symmetric, and both halves matter. Enrichment cannot
evidence the conservation claim. A favourable enrichment number obtained
over a silently mis-built complex would be worthless, so Regime I remains
the precondition for the benchmark, not something it supersedes.

---

## DD-180 — [IMPLEMENTED] A written complex must carry its element in PDB columns 77-78, not at the end of the line

**Status: IMPLEMENTED, 2026-08-18.** Bug fix, split out of DD-179 per this
project's bug-fix-versus-feature separation: found while diagnosing what
blocked the geometry-calibration campaign (DD-179 §12), but a real,
independently reusable defect in Dock2MD's own complex output.

### The bug

A receptor supplied as `.pdbqt` carries an AutoDock partial-charge field in
columns 67-76. A negative charge is one character wider than a positive one,
so the atom-type token ends up at columns 78-79 — past the element field
entirely. `ComplexWriter.add_original_protein` passes receptor lines through
verbatim (deliberate: `build`/`batch` reproduce the source faithfully), and
DD-061B patched the element within that passthrough.

DD-061B fixed the element's **value** and preserved its **position**. Its
docstring states the field is "always the last two characters of the line's
significant content", which is true of the PDBQT token and is exactly the
assumption a column-addressed format does not share. Measured on a real
fixture line:

    before  '...  1.00 68.26    -0.271 OA '   columns 77-78 = ' O'
    after   '...  1.00 68.26    -0.271  O '   columns 77-78 = '  '

So the file went from carrying the *wrong* element to carrying *no* element,
and OpenBabel refuses it outright:

    columns 77-78 should contain the element symbol of an atom,
    but OpenBabel found '  ' (atom 4)

PLIP inherits that refusal, and its own repair cannot save the file:
`fix_pdbline` recognizes AutoDock codes but assumes the token is last on the
line with no charge field after the B-factor, so its replacement misses
77-78 as well — and because that branch appends a newline while the function
also returns one, it injects one blank line per converted atom (1636 on the
committed fixture).

### Why nothing caught it

The running pipeline never re-reads the file it writes.
`serialize_complex_for_plip` builds a clean PDB from the in-memory `Complex`
for analysis, so every PLIP path works and no test exercised the written
artifact as an *input*. The defect is reachable from outside that loop: a
`--keep-complexes` output opened in PyMOL/ChimeraX/MDAnalysis, DD-179 §11's
`pose:` reference pointed at a Dock2MD-written complex, and any campaign
that re-analyses saved structures — which is what surfaced it.

That is the general lesson worth keeping: **an output format is only really
tested when something reads it back.** A writer test that inspects the
writer's own data structures cannot see this class of defect.

### The decision

Write the element right-justified into columns 77-78, blanking the old token
wherever it sat, and pad the record to the full 80 columns (which
`PDBWriter._append` already does to every line anyway).

This **narrows `add_original_protein`'s byte-fidelity promise**, and that is
the substantive choice here rather than the code. Receptor lines are no
longer reproduced byte-for-byte when their element field is misplaced. The
narrowing is deliberate and bounded: an already-conformant line — element
correct and already in columns 77-78, which is every `.pdb`-sourced receptor
line — is still returned **byte-identical**, so the churn falls only on files
that were unreadable anyway. Fidelity to a source that no standard reader
accepts is not a property worth keeping.

Non-atom records, unresolved serials, and lines too short to hold the field
are untouched, exactly as before.

### Verification

`pytest -m "not slow"`, `PYTHONPATH` set to this worktree's `src`.

`tests/unit/test_dd180_element_column.py`: 10 tests. The one that carries
the weight is `test_3_a_repaired_complex_is_readable_by_openbabel` — the
others describe column positions, but only that one asserts the file can be
*parsed*, which is the property that was silently lost and the reason the
rest matter.

Measured end to end on the committed fixture, which previously failed:

| | before | after |
|---|---|---|
| atom records with a blank element field | 1636 | **0** |
| OpenBabel | refuses | reads 5054 atoms |
| PLIP `load_pdb` + `analyze` | `SystemExit(1)` | succeeds, site `LIG:L:1` |

Full suite unchanged against its pre-existing baseline.

### Follow-on

`tests/fixtures/cid3152/expected_complex.pdb` still contains the raw
AutoDock codes — it predates DD-061B and is a committed expected-output
artifact. It is left as-is here deliberately: regenerating it is a separate
change with its own review surface, and the repair is exercised against it
in-test rather than by rewriting the fixture, which keeps the "before" state
available as evidence.

This unblocks DD-179 §12: saved Dock2MD complexes are now re-readable, which
was the stated precondition for the geometry-calibration campaign. No
calibration has been started and no geometry default has changed.

---

## DD-181 — [IMPLEMENTED] The validation corpus names interactions in the package's own vocabulary

**Status: IMPLEMENTED, 2026-08-18.** Found by DD-179's coverage audit, which
is the first work that tried to compare curated corpus interactions against
PLIP output. Split out per bug-fix-versus-feature separation: it is a
corpus-integrity defect, independent of geometry scoring.

### The defect

`validation/schema/system.schema.json` enumerated eight interaction types
for `known_interactions`. Six matched `fingerprint.KNOWN_INTERACTION_TYPES`
exactly. Two did not:

| corpus schema | package produces |
|---|---|
| `hbond` | `hydrogen_bond` |
| `metal_coordination` | `metal_complex` |

Six-of-eight agreement is precisely why this survived: any casual reading
confirms the vocabularies "match".

Nothing consumed the field, so nothing broke — the schema itself says so:
"`known_interactions` currently has no code consumer, so this is a
constraint on the first one written." The damage would have arrived with
that first consumer. An interaction-recovery metric comparing curated
ground truth against PLIP output would have scored a *perfect* reproduction
of a hydrogen bond or a metal contact as a total miss, silently, and the
resulting "geometry does not improve recovery" conclusion would have been an
artefact of two spellings.

### The intended mapping, established rather than assumed

The project owner's instruction was explicit: do not silently assume the
names are equivalent. They are, and the evidence is in the package's own
source rather than in inference. `fingerprint.py`, immediately above
`KNOWN_INTERACTION_TYPES`:

> anything else (a spelling variant like **'hbond'**, 'pi-stack',
> 'hydrophobic_contact', or a typo) is a dataset-integrity error, not
> silently accepted or normalized here — normalization already happened
> once, upstream, on purpose.

So `hbond` is not an alternative vocabulary with a legitimate claim to a
translation layer; the package names it as a *variant of the canonical
spelling* and as an integrity error. `metal_coordination` is the same
relationship: the chemistry term for what PLIP reports and
`plip_runner.normalize_interactions` emits as `metal_complex`.

That determines the fix. **Correct the corpus and schema; do not add a
mapping.** A read-time translation would directly contradict "normalization
already happened once, upstream, on purpose", and would leave two live
vocabularies to keep in sync forever.

### What `known_interactions` actually is

The audit also had to establish whether this field is suitable ground truth
for the proposed interaction-recovery metric. The schema defines it as
"Regime II reference contacts. Each must cite a source; an uncited
interaction is not evidence."

It is therefore **sparse and external by construction, not exhaustive**.
Measured: 9 curated entries across 5 of 14 systems, while PLIP detects 8-43
interactions per system in the same structures. That gap is not a corpus
defect — a paper names the contacts that matter, not every contact.

The consequence for the campaign is a real constraint on the metric:
`known_interactions` supports a **recall** question ("did we reproduce the
contacts an external source attested?") and cannot support a **precision**
question ("is every contact we found real?"). PLIP finding 43 contacts where
the corpus lists 1 is not 42 false positives.

**Seven of the nine entries are usable as external evidence** (`source:
literature`). The other two are VAL-010's, with `source: md_v1_own_run`, and
the schema is emphatic about them: "An `md_v1_own_run` entry must never be
promoted to an oracle expectation — doing so asserts our output against
itself." Its note records that this exact confusion already happened once, a
"VAL-010's Phe295/Tyr337 literature contact" claim traced back to a
pre-VAL-010 docking fixture. Any recovery metric must exclude them, and a
test now pins that the distinguishing field stays populated.

So the usable external ground truth is **7 contacts across 4 systems** —
which is a further, independent reason the campaign's primary evidence has
to be measured geometry from experimental co-crystals rather than this
field.

### What changed

The two schema enum values, five `type: hbond` and three
`type: metal_coordination` entries in `corpus.yaml`, and the version fields
(`corpus_version` 0.2.0-draft → 0.2.1-draft, `schema_version` 1.2.0 →
1.3.0). A label correction, not a change to any `expected_outcomes` value,
so it is a minor bump under the corpus's own versioning rule.

`tests/unit/test_dd181_corpus_interaction_vocabulary.py` binds the schema
enum to `KNOWN_INTERACTION_TYPES` as set equality, so adding a type to
either side alone now fails a test. That binding is the actual fix; the
relabelling is just today's instance of the drift it prevents.

### Not in scope

The sparsity of `known_interactions` is characterized above but not
"fixed" — it is what the field is for. Whether to curate more contacts per
system is a corpus-strategy question for its own decision, not something to
settle inside a vocabulary correction.

---

## DD-182 — [IMPLEMENTED] Geometry grades the quantity each interaction's thresholds are actually defined over — or does not grade it at all

**Status: IMPLEMENTED, 2026-08-18.** First result of DD-179's calibration
campaign, and it changed the model before any parameter was fitted. Both
findings came from measuring the validation corpus, not from reading the
code.

The campaign's first step was an evidence review of each graded interaction
type. Two of the first three reviewed turned out to be scoring the wrong
thing, in opposite directions: one penalized correct geometry, the other
flattered incorrect geometry. Neither was a tuning error.

### 1. Hydrophobic: presence-only, the distance ramp removed

PLIP defines a hydrophobic contact as **any pair of qualified carbon atoms
within 4.0 A, with no angle criterion**. Hydrophobic association is driven
by buried surface area rather than a preferred pair separation (Kauzmann
1959; Chandler 2005), so there is no optimal C...C distance to grade
against — a distance ramp measures the wrong quantity by construction.

The removed ramp was worse than unsupported. Its full-marks plateau was
`d <= 3.0 A`, and the C...C van der Waals contact distance is **3.40 A**
(2 x 1.70 A, Bondi 1964). The plateau therefore sat **0.4 A inside van der
Waals contact** — it described a steric clash as ideal geometry.

Measured against 58 hydrophobic contacts in 8 experimental co-crystals of
the corpus:

| | |
|---|---|
| observed range | 3.35 - 3.99 A (median 3.75) |
| contacts inside the "optimal" plateau | **0 of 58** |
| scored below q = 0.5 | **51 of 58** |
| scored q = 1.0 | **0 of 58** |

The distribution begins exactly at van der Waals contact and fills the
window to PLIP's cutoff, which is what a contact criterion should look
like. Switching geometry on would have penalized almost every
experimentally observed hydrophobic contact, and ranked a pose *lower* for
reproducing crystal geometry correctly.

`hydrophobic` therefore scores a flat 1.0 whenever detected. A steric-clash
check remains a real idea, and an explicit project-owner decision keeps it
**out** of this metric: if wanted it belongs in a structural-quality feature
of its own, not inside a score called "hydrophobic geometry".

**`PRESENCE_ONLY_TYPES` and `UNGRADED_TYPES` are deliberately separate
sets.** Both score 1.0, and merging them would lose the distinction that
matters: hydrophobic is presence-only *permanently* — a ramp would need new
evidence that an optimum exists, not a better guess at one — while
pi_stacking and water_bridge have a real geometry that simply has not been
built.

### 2. Hydrogen bond: graded on donor-acceptor, not H...acceptor

Every literature figure in the table — optimum 2.7-3.1 A (Desiraju &
Steiner 1999; Jeffrey 1997), cutoff 4.1 A (Hubbard & Haider 2001) — is a
**donor...acceptor** distance. `InteractionRecord.distance` holds PLIP's
**H...acceptor** distance, which is shorter by roughly the donor-hydrogen
bond length. The model was grading one quantity against the other's
thresholds.

This did not look like a bug, which is what makes it worth recording: the
mismatch *flattered* the model. Measured over the same 80 experimental
hydrogen bonds, the median offset is **0.79 A**:

| | H...A (before) | D...A (corrected) |
|---|---|---|
| median | 2.32 A | 3.11 A |
| scored q = 1.0 | 67 / 80 (84%) | 43 / 80 (54%) |
| scored q < 0.5 | 1 / 80 | 20 / 80 |

An earlier reading of this evidence concluded "the current model is broadly
right here". It was right, for the wrong reason: 79% of H...A distances sat
inside a plateau built for D...A, so the metric scored almost everything
perfect regardless of quality and looked healthy doing it.

On the correct quantity the model discriminates, and the parameters are
vindicated *as D...A figures*: the D...A distribution centres at 2.8-3.2 A,
exactly the cited optimum, and **0 of 80** exceed the 4.1 A cutoff.

**Implementation.** `plip_runner` already preserved the donor-acceptor
distance verbatim in `details` (`dist_d_a=...`), so nothing new is measured
and **no conversion factor is introduced** — an explicit instruction, and
the right one: an approximation would have replaced a known mismatch with an
unknown one.

`geometry_quality.scoring_distance()` is the single definition of "the
distance geometry grades", used by both the live path
(`ranking.fingerprint_from_records`) and the offline CSV path
(`fingerprint_dataset.build_fingerprints`). Two notions of that would be
exactly the drift DD-181 had just finished removing elsewhere.

`InteractionRecord.distance` keeps its documented meaning, deliberately.
Redefining it would change every hydrogen-bond row in every
`interactions.csv` and silently break comparability with datasets already
produced — a high price for a field whose current definition is not wrong,
merely not the one geometry needs.

**Missing history is ungraded, never guessed.** A dataset whose `details`
predates this field yields `None`, which means ungraded (q = 1.0). Falling
back to the H...acceptor distance would silently reintroduce the exact
mismatch this exists to remove.

### 3. Salt bridge: unchanged, and explicitly uncalibrated

13 contacts across 5 systems, observed 3.39-5.35 A (median 4.42) against
the current 4.0 A optimum / 5.5 A cutoff. Only 31% fall inside the plateau,
so the optimum looks tight — but 13 observations can say that without being
able to say what the right value is.

4.0 / 5.5 stands as literature-supported (Barlow & Thornton 1983, extended
by PLIP) and **uncalibrated**, pinned by a test so that changing it later
has to be a deliberate act rather than a drive-by improvement.

### Status of the six graded types after this DD

| type | treatment | basis |
|---|---|---|
| hydrogen_bond | distance-graded on **D...A** | literature-supported; experimentally CHECKED against 80 measured contacts — not formally calibrated |
| salt_bridge | distance-graded | literature-supported; **uncalibrated** (13 contacts) |
| hydrophobic | **presence-only** | no distance optimum exists to grade |
| metal_complex | distance-graded | literature-supported; **uncalibrated** — see §4 |
| pi_cation | distance-graded | literature-supported; **uncalibrated** — see §4 |
| halogen_bond | distance-graded | literature-supported; **uncalibrated** — see §4 |

No formal calibration procedure has been run for ANY type. "Checked against
the corpus" and "calibrated" are different claims and §5 keeps them apart.

The wider point this DD establishes: **"geometry-aware" does not have to
mean "distance-scored".** Whether a distance signal is scientifically
meaningful is a per-type question the evidence answers, and for at least one
type the answer is no. That is a stronger design than applying one
mathematical scheme uniformly, and it means no type is owed a distance score
merely for being in the list.

Geometry remains OFF by default. No numerical parameter has been fitted, and
the DEKOIS benchmark remains untouched.

### Deferred idea — a configurable interaction profile as the similarity reference

Raised by the project owner 2026-08-18, recorded here so it is not lost.
**Not scheduled and not designed**; DD-179 §11's `pose:` reference stands
unchanged.

The observation behind it is a real limitation of a pose-only reference: a
reference pose is one molecule's actual contacts, and a standard drug does
not necessarily make every contact a user considers desirable. Anchoring
`interaction_similarity` to a pose therefore hard-codes one compound's
particular pattern as the target, including its gaps.

The proposal is to let the user supply the reference as an **interaction
profile** instead — a shipped CSV template, alongside the YAML templates,
listing the interaction options Dock2MD can read and count for ranking, in
the same vocabulary the package already produces (DD-181). The user edits it
to describe the pattern they actually want, rather than the pattern one
ligand happens to have.

The supporting half matters as much as the feature: rather than asking a
user to author that file from nothing, a CLI command would take the complex
inputs Dock2MD already accepts (receptor + pose, a co-crystal complex, or
any other supported complex-generation route), run PLIP, and emit the
profile as a starting template to edit.

Explicitly **not** a return to accepting an arbitrary third-party
`interactions.csv`. That form was dropped in §9a precisely because an
arbitrary CSV carries unknown provenance and may not even carry the geometry
columns; a Dock2MD-generated, Dock2MD-vocabulary template edited by the user
is a different thing, and its provenance stays ours.

Two questions to answer before designing it, both of which the campaign's
findings bear on directly: whether a hand-edited profile can carry the
per-interaction **geometry** DD-179's reference-anchored path needs (a user
declaring "I want a hydrogen bond to GLU166" has stated no distance), and
what `interaction_similarity` means when the reference is a wish rather than
a measurement.

### 4. The remaining three types, assessed (2026-08-18)

Same evidence-first treatment, same two questions in order: does a
defensible distance signal exist at all, and does the corpus contain enough
evidence to calibrate one? For all three the answer to the second is no —
and for two of them the first answer is more interesting than the sample
size.

**`metal_complex` — one optimum is chemically wrong, not merely imprecise.**
8 contacts, 2 systems, 1.98-2.90 A. But they are not eight samples of one
quantity:

| system | metal | distances |
|---|---|---|
| VAL-005 | **Zn** | 1.98, 2.01, 2.08 |
| VAL-011 | **Ca** | 2.55, 2.65, 2.65, 2.69, 2.90 |

Two elements, cleanly separated, with no overlap. Zn-ligand coordination
sits near 2.0 A and Ca-O near 2.4-2.7 A, which is ordinary coordination
chemistry (Harding 2001 tabulates these per metal, not as one figure). The
current single 2.4 A optimum splits the difference and therefore fits
neither: it penalizes Zn for being correctly short and Ca for being
correctly long.

This is the finding, and it outlives the sample size: **the defensible model
for metal coordination is per-element**, and a single distance is wrong in
principle. Two elements from two structures cannot build that table, so
2.4/3.0 stays as a conservative literature model, explicitly uncalibrated,
with the per-element requirement recorded as the shape any future model must
take.

**`pi_cation` — distance alone is questionable, and the better quantity is
already measured.** 3 contacts, 3 systems (3.72, 3.80, 5.43 A) — far too few
to fit. More usefully, PLIP records an **offset** for every one of them
(1.59, 1.18, 1.43 A): the perpendicular displacement from the ring centroid,
already preserved in `details`.

A cation 5.43 A from a centroid with 1.43 A offset is a different geometry
from one directly above the ring at the same centroid distance, and a
centroid distance alone cannot distinguish them. That makes pi-cation
resemble pi-stacking — where DD-179 already declined to grade on centroid
distance for exactly this reason — more than it resembles a hydrogen bond.
4.5/6.0 stays conservative and uncalibrated; the offset should be carried
into any future model rather than re-derived.

**`halogen_bond` — no evidence, and the least suitable type for a
distance-only model.** Zero observations: the corpus contains no halogenated
ligand. Nothing about the current 3.3/4.0 pair has been checked against
anything.

PLIP's own criteria say why this matters beyond the empty sample:
`HALOGEN_ACC_ANGLE 120`, `HALOGEN_DON_ANGLE 165`, `HALOGEN_ANGLE_DEV 30`.
The sigma-hole makes this the most angle-dominated of the eight types, so a
distance-only model is less defensible here than anywhere else. It remains
in place as a conservative literature value and is **not** a validated
halogen-bond geometry model; it should not be described as one.

### 5. Status of every type, stated precisely

An earlier draft of this record called hydrogen_bond the one "calibrated"
type. That was an overstatement, corrected here on the project owner's
challenge: no formal calibration procedure has been run for any type. What
exists for hydrogen bonds is a literature model that has been **checked
against 80 experimental contacts and found consistent with them** — which is
weaker than calibration and stronger than assumption, and worth naming
accurately because the distinction is exactly what a reviewer will probe.

| type | treatment | status |
|---|---|---|
| hydrogen_bond | distance-graded on D...A | literature-supported; **experimentally checked** against 80 contacts |
| salt_bridge | distance-graded | literature-supported, uncalibrated (13 contacts) |
| hydrophobic | **presence-only** | no distance optimum exists to grade (DD-182 §1) |
| metal_complex | distance-graded | literature-supported, uncalibrated; **per-element model needed** |
| pi_cation | distance-graded | literature-supported, uncalibrated; **distance alone questionable, offset available** |
| halogen_bond | distance-graded | literature-supported, uncalibrated; **no corpus evidence, angle-dominated** |
| pi_stacking | ungraded | real geometry not yet implemented |
| water_bridge | ungraded | real geometry not yet implemented |

So Geometry is a **partially evidence-supported model**, not a universally
calibrated one, and it must be described that way in any publication claim.

### 6. What this means for the campaign

The campaign continues rather than pausing, on the project owner's decision
and for a sound reason: Geometry does not need every type individually
calibrated to be worth having. The question the DEKOIS stage answers is
whether the **complete implementation as it stands** improves ranking
without systematic harm from the uncalibrated classes — with the parameters
above frozen, and with no tuning against the benchmark under any
circumstances.

If DEKOIS surfaces a problem traceable to one interaction class, the
response is to investigate that class, not to adjust a global parameter
until the aggregate number improves. That distinction is the difference
between validation and fitting.

Geometry remains OFF by default throughout, and stays that way until the
DEKOIS results and every acceptance criterion in DD-179 §3 have been
evaluated.

## DD-183 — [IMPLEMENTED, item 2 SUPERSEDED BY DD-188] Ranking output explainability (interaction_similarity details, DScore), weight-renormalization visibility, a ranking-config preflight, reference-compound marking, and two new existing-docking inputs

**Decision.** Seven related, small changes to what ranking *reports* and
*when it validates* — none of them touch Geometry (DD-179) defaults or
scoring, and none introduce score-space blending across `weighted_rank_sum`'s
rank-space aggregate.

**1/2. `interaction_similarity` explainability, and no more silent
overwrite.** `compute_metric_value`'s `METRIC_FINGERPRINT_SIMILARITY` branch
used to call `geometry_weighted_similarity`, which internally computed a full
`RetentionComparison` (`retention.py`) and then discarded everything except
`jaccard_similarity` — so geometry ON silently replaced the binary value, and
neither value's matched/missed feature breakdown ever reached
`final_ranking.csv`. `compute_metric_value` now calls `compute_retention`
directly, stashes the `RetentionComparison` on
`CompoundRankingRow.reference_retention`, and stores the geometry-weighted
number (when `geometry.interaction_similarity` is on) in a SEPARATE
`interaction_similarity_geometry` row attribute — the returned/stored metric
value is unconditionally the binary Jaccard similarity. `final_ranking.csv`
gains `fingerprint_similarity_geometry` (empty unless geometry is on) and
`fingerprint_similarity_details` (a compact JSON object: `matched`,
`reference_total`, `matched_features`, `missed_features` — all sourced from
`RetentionComparison.shared_features`/`lost_reference_features`/
`reference_feature_count`, never a parallel structure).

**3. `DScore`.** `100 × (N − r) / (N − 1)`, `r` a fractional/average rank
position (1 = best) over the eligible/ranked population, `N` its size.
`r` differs by strategy, and this is the one real design decision the
prompt left open: `single` uses the metric's own `_fractional_ranks`
(already computed as an aggregate-strategy intermediate, now reused for
`single` too); `rank_sum`/`weighted_rank_sum` use the fractional rank
POSITION of the already-computed `aggregate_value` (a new
`_fractional_ranks_of` helper, factored out of `_fractional_ranks`) —
deliberately a rank position over the existing aggregate, never a second,
independently-drifting aggregate; `lexicographic` gets no `dscore` column at
all (no meaningful scalar behind a lexicographic order). `N == 1` → `100.0`.
Ties share an identical DScore by construction (average rank), which can put
even a shared-best compound below 100.0 — documented, not a bug.

**4. Weight-renormalization is now visible.** `_parse_weights`'s own
docstring already claimed "the EFFECTIVE weights are recorded in the run
manifest and echoed when they differ from what was written" — neither
existed. `_parse_weights` now returns `(effective_weights, written_weights,
warning)`; the warning is threaded into the SAME `deprecation_warnings` list
`_build_ranking`/`load_workflow_config` already carry to the CLI's existing
`for warning in ...: print(f"Warning: {warning}")` sites (both `run` and the
standalone `dock2md rank`, since `load_rank_config` calls `_build_ranking`
directly) — no second warning channel. `RankingSpec` gains `written_weights`;
`RunStageDetail` (run_manifest.py) gains `ranking_weights_written`, populated
only when it differs from the effective `ranking_weights` already recorded.

**5. `dock2md validate-config` (new command, `validate_config.py`).** Audited
every ranking-related config-time check the prompt listed as "already fail
fast" directly against the source (schema/keys/types, strategy/metric
compatibility, weights, GNINA-only-under-wrong-engine, `reference_compound.
pose` file existence, receptor-residue resolution, output-path collisions) —
confirmed true, all in `load_workflow_config`/`_build_ranking`, unchanged.
The one confirmed remaining gap: `reference_resolution.
ensure_reference_fingerprint`'s POSE-form path (`ReferenceCompoundSpec.
is_pose_form`) does a real complex build + PLIP run only at execution
(`RunEngine._finalize_ranking`) — a pose that exists and passes cheap
validation can still be unparseable or yield zero interactions, surfacing
only after docking. (The legacy `interactions_csv`-form reference already
resolves eagerly at config load — confirmed no second gap there.)
`validate_workflow_config` runs both tiers — the existing cheap, PLIP-free
`load_workflow_config` (fail-on-first, unchanged, so `run` sees identical
behavior), then, only if that passes and a pose-form reference is
configured, one real PLIP call proving it resolves — and combines both
outcomes into one `ValidationReport`.

**5 follow-up (same day, project-owner requirement): automatic wiring,
shipped.** The initial pass shipped `validate-config` as an opt-in,
explicitly-invoked command only — the project owner's requirement was
stricter: `run`/`interactions --config` must run the identical preflight
automatically and silently before docking/PLIP begins, with no dependence
on the user remembering to invoke a separate command, AND the preflight's
resolved reference must be reused (not re-resolved) by the ranking pass
that needs it later in the same run.

Mechanically: `resolve_reference_preflight(workflow, *, receptor, engine)`
(new, `validate_config.py`) is now the ONE function every caller shares —
`validate_workflow_config`'s tier-2 check calls it (catching its exception
into a report), and `RunEngine`/`InteractionsEngine` each gained a
`_run_reference_preflight()` method calling the SAME function directly
(letting a real failure propagate as the `Dock2MDError` subclass it already
is, straight out of `run()`, before any candidate discovery/docking/
reconstruction begins — placed immediately after the existing DD-056B
admet-availability fail-fast check, the same "before any expensive work"
slot). Both engines cache the result on `self._resolved_reference_
fingerprint`/`self._reference_preflight_done`; `_finalize_ranking` reuses
the cache instead of calling `ensure_reference_fingerprint` (and therefore
running PLIP) a second time — verified directly by a call-counting test,
not just by code inspection. A direct `ensure_reference_fingerprint` call
remains in `_finalize_ranking` as a defensive fallback ONLY for a caller
that reaches it without going through `run()` first; neither shipped entry
point ever takes that branch.

This closes the "no cheap way to verify without a real GROMACS/PLIP
fixture" gap the first pass cited: the fast tests exercise `InteractionsEngine`
(which needs no docking engine to construct, unlike `RunEngine`) with
`ensure_reference_fingerprint` monkeypatched, proving the real ordering/
caching contract — preflight runs and can reject before the expensive
work starts, and it runs exactly once per run — without needing real PLIP
or GROMACS in the test itself.

**6. `is_reference_compound` column.** Always present in `final_ranking.csv`
(`"false"` for every row of a run with no reference configured, same
convention as `interaction_eligibility_pass`). Set by matching the
RESOLVED reference fingerprint's `(identifier, pose)` against each ranked
row's `(compound_id, representative_pose)` — i.e. by the identity Dock2MD's
own reconstruction/PLIP pipeline produced, not by a user-typed identifier
field re-entered separately (which could silently drift out of sync).
Covers the benchmark case where a co-crystal ligand is docked as part of its
own library and would otherwise trivially self-match at rank 1 with nothing
marking it as the reference.

**7. `workflow_existing_docking.yaml` / `dock2md interactions` gain two
alternative inputs to `docking:`.** Corrected mid-design: this is an INPUT
option, not a ranking-section option (the ranking section itself already
reads any reference the same way regardless of how the interactions.csv
population was produced).

- `complex_directory:` (+ CLI `--complex-dir`) — a directory of already-
  reconstructed complex PDBs. Skips `BuildEngine.reconstruct` entirely;
  still runs PLIP directly on each file (`InteractionsEngine.
  _run_complex_directory`, the same "PLIP on an already-complete complex"
  pattern `reference_resolution.py`'s own `_analyze` already uses for one
  pose). One file = one compound, always pose 1, filename stem =
  identifier. Config loading REFUSES `ranking:` combined with
  `complex_directory:` — an already-built complex carries no docking score,
  so `docking_score`/GNINA-term ranking metrics have no data source in this
  mode; interaction-derived metrics would be fine but the line was drawn at
  the whole section rather than a partial, confusing per-metric carve-out.
- `interactions_csv_input:` (+ CLI `--interactions-csv-input`) — an
  already-finished interactions.csv (+ its `.summary.csv` sibling),
  required to be schema-equivalent to what `dock2md interactions` itself
  produces (checked against the real `InteractionRecord.FIELDNAMES` header,
  not a hand-rolled schema — the same contract the ranking-reference
  `interactions_csv` input and `dock2md rank` already enforce). Skips
  reconstruction AND PLIP entirely — validates the header, copies the pair
  through to the configured output paths. Does not require `receptor:`.
  When `ranking:` is active, rebuilds `CompoundRankingRow`s straight from
  the copied files via `rank_engine.reconstruct_ranking_rows` — the SAME
  function `dock2md rank` already uses for exactly this "resume ranking
  from persisted artifacts" case, not a second implementation.
- `InteractionsConfig` (`utils.py`): `receptor`/`docking` are now
  `Optional[Path]`, joined by the two new optional fields; `__post_init__`
  enforces exactly one of `docking`/`complex_directory`/
  `interactions_csv_input`, and `receptor` required unless
  `interactions_csv_input` is the input. `InteractionsEngine.__init__` only
  constructs `BuildEngine` when `docking` is the active mode (it requires a
  real docking path). `selection:` (top_percent/top_n/threshold) is
  meaningless for both new modes — it exists to gate which candidates get
  reconstructed+PLIP'd BEFORE that work happens, and both new modes either
  skip that work entirely or have already had it done — so it is silently
  inapplicable there, never an error, per explicit instruction to keep the
  skip logical rather than announced.

**Explicitly out of scope, per the original request:** no restriction added
on combining `interaction_similarity` with `hydrogen_bonds`/
`important_residue_coverage`/`binding_site_coverage` (recorded as a known,
deliberately-undecided overlap — a future ranking-template design question);
no Geometry default/parameter change; no score-space blending; no "top
compound = 1.000" relative score (DScore is a rank-position scale, not that).

**Verification.** Targeted fast unit/integration tests added alongside each
item (ranking metrics/strategies, DD-178 weight tests, a new
`test_dd183_validate_config.py`, a new
`test_dd183_interactions_input_modes.py`, `analysis_workflow_config.py`
input-mode tests) — all passing locally, plus the full `pytest -m "not
slow"` suite run before landing. `complex_directory`'s own PLIP-running loop
has no fast-test coverage (needs a real complex + PLIP subprocess); covered
by the config-validation and schema-header tests instead, consistent with
this project's existing "real GROMACS/PLIP runs are `slow`-marked" split.

## DD-184 — [IMPLEMENTED] Meeko flexible-macrocycle glue/ring-closure atom
types (`CG<n>`/`G<n>`) are silently mis-parsed as blank-element heavy
atoms, causing `MissingHeavyAtomError` on otherwise-complete poses

**Found by** the DEKOIS Validation-A reconstruction robustness study
(`benchmark/dekois-phase1`, 21 real targets, 8,420 real docking poses, zero
redocking). 333 poses (3.95%) refused reconstruction with
`MissingHeavyAtomError`; every one of the 8 currently-failing DEKOIS targets'
refusals and most of the 13 passing targets' refusals trace to this single
defect.

**Mechanism.** `_extract_pdbqt_atom_type` (`parser.py`) accepts only a
1–2-character alphabetic token as an AutoDock atom-type suffix, by design
(its own docstring: an absent type column must return `""` so callers fall
back to name-based inference, rather than misreading an unrelated field).
Meeko's flexible-macrocycle output — emitted whenever a ring is treated as
flexible for docking (see population note below) — breaks one ring C–C bond
and represents it with two atom-type tokens the guard has never seen: `CG<n>`
(the real, retained ring-closure carbon; kept but stripped of its element by
the current guard) and `G<n>` (a virtual glue pseudo-atom placed at the
*other* real endpoint's coordinates, purely to preserve local geometry for
scoring — not a real ligand atom at all). Both contain digits, so the guard
returns `""`, `_resolve_autodock_element("")` returns `""`, and both enter
the parsed pose as extra, blank-element "heavy" atoms. This corrupts the
pose's heavy-atom count/identity **before** `AtomMapper` ever runs
correspondence, tripping `_graph_fallback`'s `len(reference_heavy) !=
len(pose_heavy)` short-circuit — so even a fully complete, correctly docked
pose is refused. `AtomMapper`'s own name → positional → graph-connectivity
cascade (`chemistry.py`) is not at fault and is not touched by this fix.

**Verified population, not assumed.** Confirmed the atom-type vocabulary is
exactly `{CG0, CG1, G0, G1}` across the entire 21-target corpus — consistent
with AutoDock/Meeko's macrocycle algorithm only ever breaking a C–C bond, so
`CG<n>` resolves to carbon unambiguously with no other-element case to
handle. 332 of 8,420 ligand pose files (3.94%) carry a `CG<n>`/`G<n>` token
anywhere — matching the 3.95% failure rate and every one of the 21
per-target failure counts almost exactly (mdm2 33/33, alr2 15/15, gr 22/22,
igf1r 22/22, jnk2 22/22, parp-1 24/24, prkcq 25/25, rock-1 22/22, vegfr1
21/21, etc.). An initial RDKit ring-size≥8 proxy for "macrocycle" caught only
49/8,420 (0.6%) — a real ~6.8× undercount, reconciled by measuring ring size
directly on the 332 glue-affected ligands: 287/332 (86%) have their largest
ring at exactly 7 atoms, not ≥8; Meeko's actual flexibility threshold is
ring≥7, and a corpus-wide ring≥7 count (379/8,420, 4.50%) lands in the same
order of magnitude as the true, ground-truth population. The presence of a
`CG<n>`/`G<n>` token in the pose file — not any ring-size proxy — is the
correct and only reliable membership test.

**Fix, verified against the real cascade before implementation.** Whitelist
(not relax) the guard: `CG\d+` → element `C`; `G\d+` → excluded from the
atom list entirely (not counted as heavy, not offered to `AtomMapper`). No
other token's resolution changes — `_extract_pdbqt_atom_type`'s
misread-an-unrelated-field protection stays intact for every other case.
Verified **in-process only, nothing committed** by monkeypatching
`_extract_pdbqt_atom_type`/`_resolve_autodock_element` for one interpreter
session and re-running the real, unmodified `AtomMapper(ligand, pose).map()`
(the actual production name → positional → graph cascade, no reimplementation)
across all 333 failures: 332/333 (99.7%) now succeed, spanning all 8
currently-failing targets at 100%. The one residual case
(`erbb2/ZINC23172771`) has no glue tokens, already-equal heavy-atom counts,
and still fails — a distinct, genuine DD-103-territory correspondence
failure, kept out of this fix's scope. DD-103A was implemented, tested, and
rejected for a real regression; this residual case is not folded into a
rushed correspondence change to reach 333/333.

**Blast radius, checked rather than assumed.** `_extract_pdbqt_atom_type` is
shared by `ProteinParser._parse_pdbqt`, `LigandParser._parse_pdbqt_reference`
and `DockingPoseParser._parse_pose`. No receptor `.pdbqt` file exists
anywhere in the DEKOIS campaign data (receptors are read as `.pdb`), so this
campaign exercises zero receptor blast radius. For receptors in general:
Meeko's flexible-macrocycle glue-atom mechanism is a ligand-preparation
feature; standard protein side-chain rings (Pro/His/Phe/Tyr/Trp) are far
below any macrocycle-flexibility threshold and are not broken by Meeko's
flexible-residue (`--flexres`) preparation. This is a reasoned argument, not
an empirical test against a real flexible-receptor PDBQT with a macrocyclic
residue — flagged as an open item if one is ever encountered.

**Pre-registered acceptance criteria — written before running any of them
against the recovered set. The corpus consequence is already known** (this
fix flips all 8 currently-failing DEKOIS targets and would grow the
provisional ranking corpus from 13 to 21 targets) **and that knowledge
cannot be un-had; pre-registration, not blinding, is what protects this
decision.** Target count, the ≥95% coverage gate, enrichment, and ranking
performance are explicitly NOT consulted below or at any point before this
DD's status is updated to reflect a real freeze decision.

**A caveat about how this is recorded, stated plainly rather than implied.**
This DD's criteria were drafted and reviewed, in conversation, before the fix
was implemented or run against the recovered set — but this DD, the
`parser.py` fix, and its tests all landed in a single commit (`9963934`), so
the git history alone cannot demonstrate that ordering the way a "DD commit,
then implementation commit" sequence would. Pre-registration is the only
protection left here (blinding became impossible the moment the corpus
consequence was known), so this is recorded as an honest limitation of the
record rather than an implied guarantee the history doesn't carry. Future
findings of this shape should commit the DD alone first, then the
implementation, so the timestamp itself carries the ordering claim.

1. Molecular identity: canonical isomeric SMILES of the reconstructed
   ligand exactly matches the reference SDF.
2. Atom correspondence: the `AtomMapper` bijection is complete (every
   reference heavy atom mapped) and injective (no docking atom used twice).
3. Bond connectivity/order: `AssignBondOrdersFromTemplate` output matches
   reference bond orders.
4. Formal charge: net and per-atom formal charge matches reference.
5. Stereochemistry: tetrahedral centers and double-bond stereo
   (DD-152's `stereo_bonds` field) match reference exactly, zero tolerance.
6. Aromaticity: RDKit aromaticity perception agrees with reference
   post-sanitize.
7. **Heavy-atom coordinate preservation — the hard gate.** Reconstruction
   must not move docked heavy atoms. Expected result for a pure
   input-parsing fix: 0.000 Å median AND max displacement on every one of
   the 332 recovered cases. Any measurably non-zero displacement is treated
   as a stop, not a tolerance to widen — it would mean the fix did more than
   correct atom-type parsing.
8. Regression rule: if this fix changes any chemistry-check result on a
   previously-passing, non-glue-token compound, or converts any existing
   refusal into a chemically unverified complex, that is a regression, not
   an improvement, regardless of what it does to target count.

**Status.** `[IMPLEMENTED]`. Fix landed: `_extract_pdbqt_atom_type`,
`_resolve_autodock_element`, and a new `_is_macrocycle_glue_atom_type`
predicate (`parser.py`), applied identically at all three call sites
(`ProteinParser._parse_pdbqt`, `LigandParser._parse_pdbqt_reference`,
`DockingPoseParser._parse_pose`). New unit/integration coverage in
`tests/unit/test_pdbqt_atom_type_parsing.py` (synthetic broken-macrocycle
fixtures, all three parsers, the narrow-whitelist boundary case). Full
`pytest -m "not slow"`: 3643 passed, 26 skipped, 104 deselected, 2 failed —
both failures (`test_execution_preferences.py::test_detect_gpu_capable_
build_real`, `::test_gpu_refusal_real_against_this_machines_actual_cpu_
only_build`) are pre-existing, environment-dependent GPU-detection tests
with no relation to PDBQT parsing; unaffected by this change.

**Acceptance criteria (§ above), evaluated against the real, unmodified
`AtomMapper`/`CoordinateTransfer` pipeline (chemistry.py) with the now-fixed
parser.py, no monkeypatching:**

- **332/333 (99.7%) real `AtomMapper.map()` calls now succeed** —
  identical to the pre-implementation, in-process-only estimate, same
  per-target breakdown, same one residual case (`erbb2/ZINC23172771`).
- **Criterion 7 (coordinate preservation), measured, not assumed:**
  9,866 heavy-atom displacement measurements across all 332 recovered
  cases — **median 0.000000 Å, max 0.000000 Å**, exactly the pre-registered
  expectation for a pure input-parsing fix.
- **Criteria 1/3/4/5/6 (molecular identity, bond order, formal charge,
  stereochemistry, aromaticity), measured independently via canonical
  isomeric SMILES** (RDKit `isomericSmiles=True`, zero tolerance) comparing
  `CoordinateTransfer`'s output against the reference ligand for all 332
  cases: **332/332 exact matches, 0 mismatches.** Consistent with, and now
  confirmed rather than merely inferred from, `CoordinateTransfer.transfer()`
  never re-sanitizing or re-perceiving chemistry — it copies coordinates
  (`conformer.SetAtomPosition`) onto a `deepcopy` of the reference's own
  untouched RDKit mol; bonds, formal charges, and stereo tags are the
  reference's own, never recomputed from the new (docked) geometry.
- **Criterion 2 (atom correspondence)** is structurally guaranteed by
  `AtomMapper.map()`'s own construction (a complete, injective mapping or
  an exception — no other return is possible), exercised by every one of
  the 332 successes above.
- **Criterion 8 (regression rule), checked at the population level, not
  assumed:** the glue-token blast-radius scan (332/8,420 pose files) is an
  exact 1:1 match to the 332 recovered failures — every glue-token-bearing
  file was already failing before this fix, and no non-failing (previously
  passing) compound in the 21-target corpus carries a `CG<n>`/`G<n>` token.
  This fix therefore touches zero previously-passing complexes by
  construction, not merely by absence of observed change.

**Freeze decision.** All eight pre-registered criteria pass on real,
measured evidence, gathered without reference to target count, the ≥95%
gate, enrichment, or ranking performance — none of which were computed
before this freeze. This reconstruction fix is frozen as the validated
version on chemistry grounds alone. The corpus consequence (all 8
currently-failing DEKOIS targets recover; the provisional ranking corpus
would grow from 13 to 21 targets) was known in advance and is recorded
here for transparency, not as a justification. The ≥95% coverage gate has
not yet been applied and awaits the user's review of this record.

**Corpus regeneration (step 3-4 of the post-freeze sequence).** The frozen
`screen_out/` per target was built with the buggy parser, so applying the
coverage gate required regenerating `screen_out` for all 21 targets from the
**unchanged, frozen** `poses_clean`/`ligands` directories (no redocking) with
the DD-184-fixed parser, per the user's explicit sequencing: archive before
regenerate, verify before gating, gate exactly once.

- **Archived, not deleted.** Every target's original `screen_out/` was left
  in place untouched; regenerated output was written to a new
  `screen_out_dd184/` directory per target, never overwriting or removing the
  original. Command shape mirrors `campaign.py`'s own `stage_screen()` exactly
  (`dock2md screen --receptor ... --docking poses_clean --ligand-dir ligands
  --engine vina --reference-id REFLIG --reference-pose 1 --keep-complexes
  --summary-bundle --run-manifest --feature-schema-output -o screen_out_dd184
  --overwrite`), with `PYTHONPATH` pointed at the DD-184-fixed source tree
  instead of the pre-fix one.
- **Checksums re-verified after regeneration, not merely trusted:**
  `sha256sum -c checksums.sha256 --ignore-missing` against the ORIGINAL
  `screen_out/` in every target sampled (mdm2, vegfr1) reports zero
  mismatches — the archived baseline is provably untouched by this operation.
- **Before/after, all 21 targets, all 8,420 poses:**

  | metric | before (buggy parser) | after (DD-184 fix) |
  |---|---|---|
  | total failures | 333 (3.95%) | 1 (0.01%) |
  | recovered | — | 332 |
  | newly-failing (regressions) | — | **0** |
  | remaining failure | — | 1 (`erbb2/ZINC23172771`, the pre-identified DD-103-territory residual, unchanged) |

  Per-target: every one of the 8 previously-failing targets (vegfr1, rock-1,
  jnk2, igf1r, gr, parp-1, prkcq, mdm2) now shows 0 failures; erbb2 goes from
  6→1 (its 5 glue-token cases recovered, its 1 non-glue case unchanged, exactly
  as predicted). Every other target goes to 0. Zero unexpected new failures
  anywhere in the corpus — the fix's effect is confined exactly to the
  332-member population identified before implementation.

**The ≥95% coverage gate has still not been applied.** Regeneration is
recorded here as the input this DD authorizes for that gate, not as the gate
itself — the gate application and its resulting corpus are a separate,
explicit step, to be applied exactly once and reported alongside the original
3.95% refusal rate.

**A second, distinct residual, found by row-count invariance rather than by
failure-count alone.** `mdm2`'s `screen_out_dd184/interactions.summary.csv`
has 400 rows against a 401-compound `library.smi` — every other target has
exactly 401. The missing compound, `ZINC20156954`
(`C#C[C@]1(O)[C@H]2[C@H](c3ccccc3)[N@H+]3CN4[C@H](c5ccccc5)[C@@H]1[C@@]2([C@@H]4c1ccccc1)[C@@H]3c1ccccc1`,
a heavily fused, multiply-stereocentered cage structure with a protonated
bridgehead nitrogen), never reaches `poses/0000`, `poses_clean`, or `ligands`
at all — traced to `dock.log`: `WARNING: Failed 'ZINC20156954' at stage
'ligand_preparation': LigandPreparationError: ETKDGv3 3D embedding failed (0
of 15 conformers generated)`. This is an RDKit 3D-conformer-generation
failure on a genuinely strained cage system, occurring **before docking**,
hence entirely outside reconstruction, `AtomMapper`, and everything DD-184
touches. It is the corpus's one genuine Class-A-like case (a real upstream
loss, distinct from a correspondence failure) and is recorded here rather
than left as an unexplained row-count gap. It does not affect the coverage
gate (mdm2 still passes at 99.75%) and this DD does not attempt to fix it —
it belongs to ligand-preparation/embedding robustness, a different problem
than atom-type parsing.

**The corpus now has exactly two residuals, of distinct kinds:**

| compound | stage | cause | affected by DD-184? |
|---|---|---|---|
| `erbb2/ZINC23172771` | reconstruction (`AtomMapper`) | correspondence failure, equal heavy-atom counts, no glue tokens — genuine DD-103 territory | no |
| `mdm2/ZINC20156954` | ligand preparation (pre-docking) | RDKit ETKDGv3 3D-embedding failure on a strained cage structure | no |

**Step 5 — the ≥95% coverage gate, applied exactly once, to the regenerated
corpus, with no enrichment computed:**

| target | library | ok | coverage | gate | in original (buggy-parser) 13-target corpus? |
|---|---|---|---|---|---|
| alr2 | 401 | 401 | 100.00% | PASS | yes |
| bcl2 | 401 | 401 | 100.00% | PASS | yes |
| cox2 | 401 | 401 | 100.00% | PASS | yes |
| er-beta | 401 | 401 | 100.00% | PASS | yes |
| erbb2 | 401 | 400 | 99.75% | PASS | yes |
| **gr** | 401 | 401 | 100.00% | PASS | **no — newly admitted** |
| hiv1pr | 401 | 401 | 100.00% | PASS | yes |
| hmgr | 401 | 401 | 100.00% | PASS | yes |
| **igf1r** | 401 | 401 | 100.00% | PASS | **no — newly admitted** |
| itk | 401 | 401 | 100.00% | PASS | yes |
| **jnk2** | 401 | 401 | 100.00% | PASS | **no — newly admitted** |
| **mdm2** | 401 | 400 | 99.75% | PASS | **no — newly admitted** |
| p38-alpha | 401 | 401 | 100.00% | PASS | yes |
| **parp-1** | 401 | 401 | 100.00% | PASS | **no — newly admitted** |
| pde5 | 401 | 401 | 100.00% | PASS | yes |
| pnp | 401 | 401 | 100.00% | PASS | yes |
| **prkcq** | 401 | 401 | 100.00% | PASS | **no — newly admitted** |
| pygl-out | 401 | 401 | 100.00% | PASS | yes |
| **rock-1** | 401 | 401 | 100.00% | PASS | **no — newly admitted** |
| thrombin | 401 | 401 | 100.00% | PASS | yes |
| **vegfr1** | 401 | 401 | 100.00% | PASS | **no — newly admitted** |

**Gate result: 21/21 targets pass. Zero fail.** The final ranking corpus is
**21 targets** — up from the buggy-parser corpus's 13. The gate excludes
nothing under the fixed parser; it excluded 8 of 21 targets under the buggy
one. **Both numbers belong together in any report of this result**: the gate
did real discriminating work before DD-184, and continues to be the same,
unmodified, pre-existing rule — it was never loosened, relaxed, or tuned to
admit these 8 targets. What changed was the reconstruction input feeding it,
fixed on chemistry grounds established before this gate was ever computed.

**The original refusal rate — 333/8,420 (3.95%) — is restated here
explicitly and must accompany any report of the 21-target corpus.** Reporting
the 21-target corpus without the 13-target figure and the 3.95% baseline
beside it would make a real, verified defect fix look like an unexplained
corpus expansion; reporting them together is both more accurate and the
stronger claim.

**Ranking corpus frozen at 21 targets, effective this entry.** Enrichment,
ranking, and the E0/E1/E2 comparator study remain explicitly out of scope for
this DD and were not computed here.

**Supersession: `screen_out_dd184/` promoted to be the canonical `screen_out/`
(option (a), deliberately, before any consumer read it).** Left as two
live directories with no naming convention saying which was authoritative,
`benchmark/run_experiment_a.py` would have silently read the buggy-parser
dataset — the exact silent-wrong-input failure this whole exercise exists to
prevent, one command away from happening. Chosen over repointing consumers
because it requires no changes to any of the six existing `screen_out`
call sites (`run_experiment_a.py` lines 104/105/106/127/136/274) or to any
future consumer that doesn't yet exist; the canonical name always means the
canonical data, with no convention a future reader has to already know.

For all 21 targets, per target:
- `screen_out/` (pre-DD-184) → renamed to `screen_out_prefix184_baseline/`
  ("pre-fix-184" — never deleted, permanently retained as the reproducibility
  baseline for the before/after in this record).
- `screen_out_dd184/` → renamed to `screen_out/` (now canonical).
- **Checksums generated fresh for both, side by side, not derived by
  editing the old manifest's path strings:** `checksums.sha256` now covers
  `library.smi`/`labels.csv`/`{t}_ref.sdf`/`poses/`/`screen_out/` computed
  directly against the POST-rename canonical layout;
  `checksums_prefix184_baseline.sha256` covers the same base files plus
  `screen_out_prefix184_baseline/`, computed directly against the archived
  layout. Both manifests were re-verified with `sha256sum -c
  <manifest> --ignore-missing` against the actual on-disk files for all 21
  targets after promotion — zero mismatches, everywhere, both manifests.
  (`poses/` is intentionally listed in both manifests — it never changed, so
  its hashes are identical in both; this is deliberate duplication for
  standalone verifiability of each pairing, not an inconsistency.)
- One operational note for the record: `rock-1`'s top-level `screen_out`
  directory could not be `rename()`d directly (`PermissionError: [Errno 13]`,
  reproducible via both Python and shell `mv`, no Linux process held it open
  — a DrvFs/Windows-side handle, not a Linux lock). Worked around by moving
  its *contents* individually into the new archive directory instead of
  renaming the directory inode itself, then promoting `screen_out_dd184/`
  the same way; verified identical final layout and checksum result to
  every other target. No data was at risk at any point — the failure mode
  was "rename refused," not "file corrupted or lost."
- `benchmark/run_experiment_a.py`'s `discover_targets()` requirements
  (`{t}_ref.sdf`, `labels.csv`, `step0_redock/validation_report.json`,
  `screen_out/interactions.csv`, `screen_out/interactions.summary.csv`,
  `screen_out/run_manifest.json`, `checksums.sha256`) confirmed present for
  all 21 targets post-promotion — the analysis entry point now reads the
  DD-184-fixed data with zero code changes required, exactly as intended.

`EXPERIMENT_A_RUNBOOK.md` is updated with the same supersession note (see
that file's own changelog entry) so a reader who starts there, not here,
still learns which directory is which.
## DD-185 — [IMPLEMENTED] `dock2md dock`'s own output directory cannot be
consumed directly by `dock2md screen` — three confirmed defects, no code
changed yet

**Status note 2026-11-07:** the heading's "no code changed yet" describes Phase 1 only; Fixes 1-3 landed (final status below; `parser.py`, `writer.py`).

**Found by** asking whether the DEKOIS Validation-A benchmark dataset can be
reproduced by anyone who installs Dock2MD, using only released commands. It
cannot. Reproducing it today requires `campaign.py`'s `build_clean_dirs`, an
~30-line derivation step that lives only on one machine, under no test, in no
repository. It exists to work around three real package defects, all
confirmed below against `origin/main` (`4329631`, DD-184's merge commit —
current at the time of writing) by live reproduction, not by reading code
alone. Measured from
`/home/mushakibbb/Gromacs/claude/.claude/worktrees/md-yaml-template-gaps/
.claude/worktrees/dn008-cgenff-chemistry-source/.claude/worktrees/phase1`
with `PYTHONPATH=$PWD/src`, confirmed to differ from `origin/main` in exactly
one file (`parser.py`, missing only DD-184's own patch — irrelevant to this
investigation, which never touches the macrocycle glue-token code path).

### Defect 1 — duplicate-identity collision (CONFIRMED, live)

`dock`'s own docking-engine runners (`vina_runner.py:112`, and identically
in `smina_runner.py`/`gnina_runner.py`/`autodock4_runner.py`/
`rdock_runner.py`) write the prepared ligand input as `<id>.pdbqt` and the
docked pose as `<id>_out.pdbqt` into the SAME per-compound workspace
directory, which `RunEngine`'s retention path (`_preserve(raw_output.
parent, ...)`, `run_engine/pipeline.py`) then copies WHOLESALE into `dock`'s
`-o` output — confirmed on real frozen data: `poses/0000/0_bdb50013212/`
contains `bdb50013212.pdbqt`, `bdb50013212.sdf`, AND
`bdb50013212_out.pdbqt` together.

`discover_pdbqt_files` (`parser.py:1168`, the single shared implementation
used by both `BatchLoader` and `VinaEngineAdapter.discover`) recursively
globs every `*.pdbqt` under a `--docking` directory with no distinction
between the two. `CompoundIdentity.from_docking_filename` strips the `_out`
suffix, so `bdb50013212.pdbqt` and `bdb50013212_out.pdbqt` both normalize to
`bdb50013212`, and `check_no_duplicate_docking_identities`
(`interactions_engine.py:588`/`909`) raises before any analysis begins.

**Reproduced live:** `dock2md screen --docking <raw dock output
directory>/poses/0000 ...` against real hmgr data:

```
ERROR: Dock2MD failed: Screen workflow failed at stage 'interactions':
Compound identity 'bdb50013212' is produced by more than one docking unit:
['bdb50013212.pdbqt', 'bdb50013212_out.pdbqt']. Rename the files so each
docking-output compound has a unique dataset-native identity.
```

A loud, typed, immediate failure — not silent. But it means the raw output
of `dock2md dock` cannot be pointed at `dock2md screen --docking` at all,
for any compound, without a manual filtering step first.

### Defect 2 — no directory-shaped chemistry source (CONFIRMED, live, with a
correction to the framing)

`screen`'s reference-ligand resolution (`interactions_engine.py`'s
`_resolve_and_process`) tries exactly three tiers, in order: `explicit_
ligand` → `self._directory_matcher` (built ONLY when `--ligand-dir` is
given, from a single flat directory) → PubChem CID resolution → failure.
There is no tier that looks for a same-stem `.sdf`/`.mol2` file beside the
docking `.pdbqt` itself — which is exactly how `dock`'s own retained output
is shaped (`poses/0000/<compound>/<compound>.pdbqt` +
`<compound>.sdf` + `<compound>_out.pdbqt`, all in the same directory, one
directory per compound). Pointing `--docking` there without `--ligand-dir`
finds no reference ligand for any compound.

**Reproduced live**, on a directory with defect 1 already worked around
(only `_out.pdbqt` files present, real hmgr/bdb50013212 data), with
`--ligand-dir` omitted: every compound fails individually at
`ligand_resolution` (`No reference ligand available for
'bdb50013212_out.pdbqt' (identifier 'bdb50013212')`) — matching the "fails
individually" half of the original framing. The second half needs a
correction: the run does not exit 0 *silently*. It prints `ERROR: Dock2MD
failed: ... No valid fingerprint found for reference identifier 'REFLIG'
pose 1` to stderr — a real, visible error — **but the process's own exit
code is still 0** (confirmed via a true subprocess call, not merely
catching `main()`'s return value in-process). `interactions.csv` is written
with exactly one line, the header, zero data rows. So: not silent in the
log, but silent in the one signal an automated caller (a script checking
`if rc != 0`, exactly campaign.py's own pattern) would actually check. This
is the more precise, more dangerous version of the original claim, and
worth its own line in this record: **`screen`'s exit code does not reflect
this failure mode**, independent of the ligand-dir question. It recurred in
Defect 3's reproduction below too, so it is not a one-off.

### Defect 3 — identifier case lost on write, before any comparison happens
(CONFIRMED, live)

`sanitize_identifier_for_filesystem` (`writer.py:56`) lowercases every
identifier — by its own docstring, deliberately, "not itself the safety
mechanism" (only the special-character stripping is). It is called by
EVERY docking-engine runner's `prepare_ligand` (`vina_runner.py:112` and
the four siblings) to name the PREPARED ligand and, transitively (`out_path
= workspace / f"{ligand_path.stem}_out.pdbqt"`, `vina_runner.py:143`), the
DOCKED POSE file too. So `REFLIG` (as declared in `library.smi`) is written
to disk as `reflig.pdbqt`/`reflig.sdf`/`reflig_out.pdbqt` — confirmed on
real data: `poses/0000/400_reflig/` contains exactly these three lowercase
filenames, nothing uppercase anywhere.

`CompoundIdentity.from_docking_filename` (parser.py) is explicitly
documented as case-preserving — "Case is preserved throughout -- never
silently lowercased" — and it keeps that promise faithfully; the case was
already gone from the FILENAME itself by the time this function ever sees
it. `find_reference` (`fingerprint_dataset.py`)'s reference lookup is an
exact string comparison, `fp.identifier == identifier`, comparing the
lowercase filename-derived identity against `--reference-id`'s value
verbatim as typed (`REFLIG`, matching `library.smi`'s case).

**Reproduced live, isolated from defects 1 and 2** (a minimal two-compound
directory: real REFLIG + real bdb50013212 `_out.pdbqt` files, real
`--ligand-dir` with both `.sdf` companions present): the interaction stage
succeeds and logs `'reflig' pose 1: 19 interaction(s) recorded` — lowercase,
confirming where the case was actually lost — then fails at the fingerprint
stage: `No valid fingerprint found for reference identifier 'REFLIG' pose
1`. Exit code: 0 (same finding as Defect 2).

**Independent corroboration:** `campaign.py`'s `build_clean_dirs` docstring
already names this exact defect as reason #3 for its own existence
("canonicalize the reference to uppercase REFLIG so its identity matches
`--reference-id REFLIG` at the retention stage") — the workaround script
already knew about this defect; this DD is the first time it is confirmed
against the package directly, live, rather than inferred from the
workaround's own comment.

### What a user can do today, and exactly where it breaks

`dock2md dock -o poses/` → `dock2md screen --docking poses/ ...`, the
natural two-command sequence a released-Dock2MD user would try, fails at
Defect 1 for the first compound whose workspace retained both its prepared
input and its docked pose (i.e., every compound, always, under the current
retention behavior) — before any reconstruction or analysis happens. A user
who manually filters to `*_out.pdbqt` only gets past Defect 1 and hits
Defect 2 (silent-by-exit-code, header-only `interactions.csv`) unless they
also flatten every compound's `.sdf` into a single directory for
`--ligand-dir` — at which point they have manually reinvented roughly two-
thirds of `build_clean_dirs` by hand. Defect 3 then silently breaks any
run using `--reference-id` whose declared case doesn't survive
`sanitize_identifier_for_filesystem`'s lowercasing — REFLIG being the
concrete, load-bearing, guaranteed-to-recur example, since DEKOIS-style
benchmark conventions use an uppercase reference-ligand identifier by
design.

### Proposed minimal fixes (not yet implemented — Phase 1 is verify-and-
propose only)

Preferred over any larger output-layout redesign, per instruction; each is
scoped to the specific ambiguity/round-trip failure, not a general
behavioral change:

1. **Defect 1.** Teach `discover_pdbqt_files` (parser.py, the single shared
   implementation both callers already use) to drop a bare `<id>.pdbqt`
   from its result set whenever a docking-output-suffixed sibling
   (`<id>_out.pdbqt`, or any of `DOCKING_OUTPUT_SUFFIXES`) exists in the
   same directory — treating that pairing as strong, specific evidence the
   bare file is Dock2MD's own prepared-input leftover, not an independent
   docked pose an external tool produced. A bare `.pdbqt` with no such
   sibling is untouched (today's behavior for genuinely external/standalone
   docking output is preserved exactly).
2. **Defect 2.** Add one new resolution tier to `_resolve_and_process`
   (`interactions_engine.py`), between the existing `--ligand-dir` tier and
   PubChem: if no match yet, try `DirectoryMatcher(dock_file.parent).find
   (dock_file, identity=identifier)` — the exact same matching logic
   `--ligand-dir` already uses, just scoped to the docking file's own
   parent directory instead of a separately-specified one. Existing
   `--ligand-dir` behavior is unchanged (it still runs first and still
   wins); this only adds a fallback for the co-located-companion case
   `dock`'s own output already is. Naive per-file re-scanning of the same
   parent directory should be memoized (cache `DirectoryMatcher` by
   resolved parent path) to avoid O(n) rebuilds when many docking files
   share one flat directory — a real cost for a large flat corpus, not a
   correctness issue, worth doing at implementation time.
3. **Defect 3.** Add a `lowercase: bool = True` parameter to
   `sanitize_identifier_for_filesystem` (default preserves every existing
   caller's behavior with zero change) and pass `lowercase=False`
   specifically at the docking-engine runners' `prepare_ligand`/output-
   naming call sites (`vina_runner.py`, `smina_runner.py`,
   `gnina_runner.py`, `autodock4_runner.py`, `rdock_runner.py` — the five
   sites sharing this exact pattern). This is the narrowest place to stop
   the lowercasing: only the docking-output-facing filename round-trips
   back into an identity comparison later; every other caller (e.g.
   `ComplexWriter`'s final human-facing complex filenames) writes a
   terminal artifact nothing re-parses for identity, so lowercasing there
   remains harmless and unchanged. Special-character stripping (the
   documented actual safety mechanism) is untouched everywhere.
4. **Also worth fixing alongside, found during reproduction, not one of
   the three original defects:** `screen`'s exit code does not reflect a
   `ligand_resolution`/`fingerprint`-stage total failure (Defects 2 and 3
   both exited 0 with a printed `ERROR:` line). Any automated caller
   checking `rc != 0` — campaign.py's own pattern — would not notice this
   failure mode at all. Flagged here for the record; not scoped into this
   DD's fix unless the user wants it folded in, since it is a distinct
   defect (CLI exit-code contract) from the three directory/identity
   issues above.

**Explicitly NOT proposed:** removing lowercasing from
`sanitize_identifier_for_filesystem` globally (broader blast radius across
every caller, contradicts nothing in this defect but changes more surface
than needed); relaxing `check_no_duplicate_docking_identities` or
`discover_pdbqt_files`'s general suffix rules beyond the specific
sibling-pairing case; case-insensitive reference-identifier comparison in
`find_reference` (would mask the actual defect rather than fix its cause,
and contradicts `from_docking_filename`'s own documented case-preservation
invariant).

### Proposed regression tests

- **Defect 1:** a synthetic docking directory containing both `<id>.pdbqt`
  and `<id>_out.pdbqt` for the same compound, asserting `discover_pdbqt_
  files`/`VinaEngineAdapter.discover` returns exactly one unit, plus an
  end-to-end test that `dock2md screen --docking <dir>` (no manual
  filtering) does not raise `DuplicateCompoundIdentityError`.
- **Defect 2:** a synthetic per-compound directory (`.pdbqt` + `.sdf`
  companion, same stem, same directory, no `--ligand-dir` passed) asserting
  reconstruction succeeds using the co-located companion.
- **Defect 3:** a synthetic compound identified `REFLIG` end-to-end through
  `dock` (or the runner's `prepare_ligand` directly) into `screen
  --reference-id REFLIG`, asserting the retained pose filename preserves
  case and the reference lookup succeeds.
- **The end-to-end regression test the user specifically asked for:** one
  test that runs `dock2md dock -o <dir>` then `dock2md screen --docking
  <dir> ...` with NO intermediate derivation step of any kind, asserting
  `interactions.summary.csv` has one row per input compound with
  `status == "ok"` for a chemically well-formed, non-adversarial fixture
  set — the literal claim this whole DD exists to make true.
- A test pinning the CLI exit-code gap found alongside (item 4 above), if
  that fix is folded into this DD's scope.

**Status.** `[PROPOSED]`. No code changed. Awaiting approval to proceed to
implementation (Phase 2): implement the three minimal fixes (and item 4, if
approved), add the tests above, run `pytest -m "not slow"`, then confirm the
21-target DEKOIS dataset regenerates end-to-end via `dock2md dock` →
`dock2md screen` alone, from the unchanged frozen poses, with old-vs-new
failures and zero regressions reported — mirroring DD-184's own verification
discipline.

### Phase 2 — implemented, tested, and a scope correction to "Defect 4"

**Fixes 1-3 implemented, each exactly as scoped above; item 4 was NOT
folded in.** Independent verification (by the user, with a true subprocess
and `RC=$?` captured directly, no pipe) showed the package's own exit-code
contract is already correct: `dock2md screen ...` and `python -m dock2md
screen ...` both return 1 on this failure class today, unmodified — both
wrap `main()` in `sys.exit()` (the console-script entry point via
`[project.scripts]`, and `__main__.py` explicitly). The exit-code-0 result
both this DD and the user's own independent check first found came from
`python -c "from dock2md.cli import main; main()"`, which discards `main()`
's return value since nothing wraps it in `sys.exit()`. **Reclassified:
Defect 4 is not a package defect. No code change was made for it.**

**But the underlying risk is real, and it lives in the harness, not the
package.** `campaign.py::stage_screen`/`stage_dock` used exactly that
`-c "...main()"` invocation and gated on `if rc != 0` — a gate that cannot
detect this failure class, because the invocation it wraps discards the
signal the gate depends on. This already happened once, concretely: the
original pre-DD-184 screen runs produced a header-only `interactions.csv`
for every target, and that was caught by a human inspecting the CSV, not
by `campaign.py`'s own success/failure detection. Under the `-c "...main()"`
invocation, that failing run returned 0 and its stage was marked `done`.

**Fixed in the harness, not the package** (both call sites in
`campaign.py`): `{PY} -c "from dock2md.cli import main; main()"` →
`{PY} -m dock2md`, which uses the same `sys.exit(main())` wrapper the real
console script does. `rc != 0` is now a meaningful gate. (`run_experiment_a.py`
was already correct — it invokes `["dock2md", "rank", ...]`, the real
console-script entry point, not the `-c` pattern.)

**Integrity record, for the completed DD-184 campaign specifically:** the
runner's own `rc` gate was unreliable for this failure class throughout
that campaign, so its "stage marked done" record is not, on its own,
evidence the stage actually succeeded. What actually established the
21-target dataset's soundness was **direct, artifact-level verification, not
the runner's report**: per-target row-count equality (8,420 poses in, 8,420
summary rows out, checked explicitly), full `sha256sum -c` checksum
verification against every file in both the canonical and archived
manifests (zero mismatches, all 21 targets), and the explicit before/after
failure-count comparison recorded in DD-184. No silent failure escaped into
the final dataset — and that conclusion rests on measurement of the
artifacts themselves, not on anything `campaign.py` reported about its own
run.

### Phase 2 verification: real, live, at scale — with a corrected claim

Running `dock2md screen --docking poses/0000 ...` directly against the raw,
unmodified `dock2md dock` output (no `--ligand-dir`, no `build_clean_dirs`-
equivalent derivation of any kind) surfaced a genuine, corpus-wide finding
that changes what this verification can honestly claim.

**The frozen poses carry lowercase identities throughout, not just for
`REFLIG`.** Checked directly: `poses/0000/0_bdb50013212/` (lowercase) vs.
`library.smi`/`labels.csv`'s `BDB50013212` (uppercase) -- every compound,
not an isolated case. This is Defect 3's exact mechanism, already fired,
baked into the filenames of data that predates this fix by construction.
Fix 3 stops the *next* `dock` run from doing this; it cannot repair a
filename `dock` already wrote under the old code, and redocking to fix it
is explicitly prohibited. `screen --reference-id reflig` (the value
actually on disk, not `REFLIG`) is not a workaround for this run --
it is simply the correct value for what is actually there.

**What this run establishes, and what it does not:**

- **Establishes:** Fixes 1 and 2 work at scale, against real frozen data,
  across all 21 targets and 8,420 real poses -- `screen` consumes `dock`'s
  own retained output directory directly, with zero
  `DuplicateCompoundIdentityError`s and zero external ligand-directory
  requirement. This is the substantive claim DD-185 exists to make.
- **Does NOT establish:** byte-reproduction of the canonical (DD-184)
  dataset. It cannot -- the canonical dataset's uppercase identities came
  from `build_clean_dirs`'s explicit uppercase canonicalization step,
  exactly the external derivation this exercise exists to eliminate. A
  dataset whose identities were never uppercased in the first place has no
  package-level path back to that canonicalization without redocking.
- **Fix 3 is verified fresh, not retroactively.** The real, slow,
  end-to-end test (`test_dd185_dock_screen_no_derivation.py`) docks fresh
  with the fixed package and passes clean -- correct case throughout,
  because that data was written *with* the fix. That is the correct,
  honest evidence for Fix 3, not a run against poses docked before it
  existed.

**The reproducibility claim that actually matters, restated correctly:**
the artifact that reproduces the DEKOIS dataset with released Dock2MD
commands and no external script is **library + receptor + the frozen
docking settings/seed**, not the frozen poses themselves. A user who docks
fresh from those with the fixed package gets correct identities
everywhere and needs no derivation step at all -- proven by the real
end-to-end test above. The frozen poses remain the audit trail and the
archive: evidence of what was actually run, not the recommended entry
point for reproducing it.

**Explicitly not done, and why:**
- The frozen pose filenames were not renamed to uppercase. That would edit
  a checksummed frozen dataset (the reproducibility baseline this whole
  project has been careful to preserve) to make a verification run pass.
- No case-insensitive identifier matching was added to `find_reference` or
  anywhere else. Already listed above under "Explicitly NOT proposed", for
  the same reason it stays excluded here: it would mask Defect 3 rather
  than fix it, and would reintroduce the two-halves failure shape (read
  side patched, write side quietly wrong) this project has hit before.
- No redocking.

**Noted for later, out of scope for this DD:** the frozen
`poses/docking_summary.csv`'s sidecar record already carries the correct,
uppercase `identifier` alongside `candidate_index` -- the authoritative
identity survived there even where the retained filenames lost it. A
future manifest-authoritative design, where `screen`/`interactions` can
resolve identity from that sidecar record instead of from filenames alone,
would make even pre-fix-docked poses fully reproducible without redocking.
That is the larger output-contract redesign this DD deliberately avoided;
recorded here as the natural follow-on, not undertaken now.

### Final verification result — all 21 targets, real frozen data

`dock2md screen --docking poses/0000 --reference-id reflig ...` (lowercase,
matching what the frozen poses actually carry -- see above), no
`--ligand-dir`, no derivation step of any kind, against the fixed package:

| metric | result |
|---|---|
| targets run | 21/21, all succeeded |
| `DuplicateCompoundIdentityError` | zero, anywhere |
| `--ligand-dir` used | never -- co-located resolution alone |
| total poses | 8,420 |
| `status == ok` | 8,419 |
| `status == failed` | 1 |

Per-target: every target 401/401 `ok` except `erbb2` (400/401 -- its one
failure is the pre-identified, unrelated DD-103-territory correspondence
case, unchanged) and `mdm2` (400/401 rows -- its one missing row is the
pre-identified upstream `ZINC20156954` ligand-preparation loss, unchanged).
**Both residuals are exactly the same two compounds DD-184 already
identified and classified** -- this run neither introduces a new failure
nor obscures either existing one. Canonical dataset checksums
(`screen_out/`, `screen_out_prefix184_baseline/`) re-verified after this
run: zero mismatches, confirming this verification touched neither.

**This is the real, live, at-scale confirmation of Fixes 1 and 2's claim:**
`dock2md screen` consumes `dock2md dock`'s own raw retained output directory
directly, across all 21 targets and 8,420 real poses, with zero identity
collisions and with no external ligand-chemistry directory required at all.
As established above, this run does not and cannot demonstrate
byte-reproduction of the canonical (uppercase-identity) dataset -- that
claim is carried instead by the real, fresh, end-to-end test
(`test_dd185_dock_screen_no_derivation.py`), which docks from scratch with
the fixed package and needs no case workaround because nothing wrote a
lowercase identity to disk in the first place.

**Status.** `[IMPLEMENTED]`. Fixes 1-3 landed, tested (unit + one real
slow end-to-end test), and verified against real frozen data at full
21-target/8,420-pose scale. Defect 4 reclassified, not fixed in-package;
the harness (`campaign.py`) invocation risk it exposed is fixed instead.
The reproducibility claim this DD set out to establish -- "anyone who
installs Dock2MD can reproduce this dataset from the frozen inputs, with no
workaround script" -- now holds for **library + receptor + frozen
settings**, proven by real fresh docking through the fixed package; it does
not and need not hold for the specific, already-lowercased frozen pose
files, which remain the audit trail rather than the reproduction path.

## DD-186 — [IMPLEMENTED] `dock2md rank` violated `write_final_ranking_csv`'s own documented contract on multi-pose input

**Found by** wiring compound-level pose redundancy reduction into `dock2md
rank` ahead of Validation B, which re-screens the frozen DEKOIS corpus with
`--pose all`/`--pose 1-9` and therefore needs `rank` to handle a genuinely
multi-pose `interactions.csv` for the first time.

**This is a contract-violation fix, not a new feature**, and belongs
alongside DD-185 as the same defect shape recurring a fourth time in this
project: a documented invariant that one caller silently does not honour.
DD-185 found it twice (`from_docking_filename` promised case preservation
while `writer.py` lowercased it; `dock`'s `_out` naming was designed for
`screen` while `dock` also retained the input that collided with it). This
DD found it a third time in the design (below) and a fourth time in the
process of fixing it (see the `raw_scores` note at the end).

### The defect

`ranking.write_final_ranking_csv`'s docstring states its contract
unambiguously:

> Write exactly one row per compound.

`run_engine.coordinator.RunEngine._finalize_ranking` satisfies this by
construction: `interactions_engine.py:807` (DD-166) reduces every
compound's poses to one representative, via `ranking.select_pose_cohort`,
*before* any `CompoundRankingRow` is ever built.

`rank_engine.reconstruct_ranking_rows` did not. It builds one
`CompoundRankingRow` per **fingerprint row** — one per interactions.csv
row, i.e. one per (compound, pose) — and never called
`select_pose_cohort`/`select_representative_record`. On a single-pose
dataset this is invisible (one row per compound either way). On a
multi-pose dataset — exactly what Validation B's Phase 1 re-screen
produces — `dock2md rank` silently let one compound occupy several ranks
in `final_ranking.csv`, contradicting the file's own documented contract.

### The fix

`RankEngine.run()` now always reduces `reconstruct_ranking_rows`' output to
one representative row per compound before ranking `final_ranking.csv`, via
a new `rank_engine.reduce_to_representative()` that groups rows by
`compound_id` and calls `ranking.select_representative_record` on each
group — reusing DD-132/DD-134's single owner of "which pose does this
compound contribute" unchanged, not a second implementation. A compound
with one pose passes through unchanged (a one-record cohort has nothing to
choose between).

**No on/off switch on `final_ranking.csv`.** An early design draft proposed
`ranking.pose_reduction.enabled` (default true) as an explicit switch,
mirroring existing `enabled:` blocks elsewhere in the ranking schema. That
was the wrong shape once the framing was corrected: `final_ranking.csv`
either honours its documented contract or it does not — there is no
legitimate "off" state for a file whose own docstring promises one row per
compound, and shipping one would let a config sanction the exact violation
this DD exists to close. Compatibility is not a reason to keep the switch
either: you cannot break compatibility with behaviour the code already
says it doesn't have.

**Pose-level detail is never discarded — it moves to a separate,
explicitly-requested file, not a mode.** A new optional `RankConfig.
pose_level_ranking_csv` (`--pose-level-ranking-csv` CLI flag / `--config`'s
top-level `pose_level_ranking_csv` key, same ad-hoc-key pattern
`final_ranking_csv`/`interactions_csv` already use for `dock2md rank
--config`) triggers a second `rank_compounds`/`write_final_ranking_csv`
call over the *unreduced* rows — every analysed pose, ranked independently,
one row per (compound, pose), its own honest "one row per pose" contract,
never mixed into `final_ranking.csv`. `None` (the default) means it is
simply not computed or written — no cost paid unless asked for. This
resolves "preserve pose-level output" more cleanly than a mode ever would:
the artefact that deliberately does not reduce poses cannot be mistaken for
the compound-reduced ranking, because it does not live in the same file.

**The representative pose is already traceable for free.**
`CompoundRankingRow.representative_pose` and the `representative_pose`
column in `final_ranking.csv` already existed (`ranking.py`
`_base_fieldnames()`); the bug was that it was previously "whichever pose
this un-reduced row happened to be," not an actual selection. Once
`reduce_to_representative` performs the real selection, that same existing
column tells you which pose was chosen — no new column needed, and
Validation B's "how often is the representative not pose 1?" question is
answerable directly from `final_ranking.csv`. This is corroboration, not
just convenience: a column with no meaningful value under the violating
path, sitting unused in the writer's fieldnames since before this DD,
is evidence the writer was always designed for compound-reduced output --
"one row per compound" was the intended contract from the start, not a
docstring someone wrote loosely and never enforced.

**The reduction logs when it fires** (`RankEngine.run`, `logger.info`):
pose-level row count in, compound row count out, poses eliminated, and the
`primary_metric` that decided it. Silent when a dataset is already one pose
per compound (nothing to reduce), so a normal single-pose run produces no
new log noise.

### The anti-circularity guard, unchanged and re-verified

`ranking.POSE_SELECTABLE_METRICS = ALL_METRICS - INTERACTION_DERIVED_METRICS`
already excludes `fingerprint_similarity`/`interaction_similarity`,
`key_contact_satisfaction`, `essential_residue_satisfaction`,
`binding_site_coverage`, and `hydrogen_bonds` from ever selecting a
representative pose — enforced in two independent places, both reused
unchanged: `workflow_config/ranking.py:602-611` rejects an
interaction-derived `ranking.primary_metric` at config-load time (before
`rank_engine` even runs), and `ranking._record_metric_value` raises
`RankingError` for anything outside `{docking_score,
docking_score_per_heavy_atom} | GNINA_ONLY_METRICS` inside
`select_pose_cohort`/`select_representative_record` itself. Choosing the
pose that best matches a reference fingerprint and then scoring that same
pose by its match to that fingerprint is circular — it would manufacture
enrichment out of pose multiplicity, invisibly, because every arm improves
together. `reduce_to_representative` adds no third check and needs none;
both existing ones already cover its only entry point
(`cfg.spec.primary_metric`), and a regression test
(`test_interaction_derived_metric_cannot_select_pose_via_reduce_to_
representative`) proves the `select_representative_record` path rejects it
directly, independent of config-time validation.

### A fourth instance of the same defect shape, found while fixing the third

`docking_scores.DockingScoreRecord.raw_scores`'s docstring claimed:

> is never read by ranking/cutoff/selection logic, which always operates on
> `score` alone

`ranking._record_metric_value` — selection logic, called from inside
`select_pose_cohort`/`select_representative_record` — reads it directly for
GNINA terms (`gnina_term_value(record.score, record.raw_scores, ...)`,
`ranking.py:811`) whenever the declared primary metric differs from a
pose's own execution-time primary score. Trusting the docstring makes the
next finding (below) look harmless; reading the code shows it isn't. The
docstring is corrected in this DD as a one-line fix, on the standing rule
that a known-wrong documented invariant is never left in place because
fixing it is out of the current task's scope.

**The gap the wrong docstring was hiding, left as a documented limitation,
not fixed here:** `rank_engine.reconstruct_ranking_rows` hardcodes
`raw_scores=None` on every `CompoundRankingRow` it builds (no GNINA
non-primary term is recoverable from `interactions.csv`/`.summary.csv`
alone today). If `reduce_to_representative`'s primary metric is a GNINA
term that differs from a pose's own execution-time primary score,
`gnina_term_value` cannot recover it and `_record_metric_value` returns
`None` for every candidate in the cohort — which `select_pose_cohort`
already treats as **no pose has a value for the primary metric**, raising
`RankingError` loudly rather than silently misranking. Verified, not
fixed: correct behaviour under a real constraint, not a new bug introduced
by this DD, and out of scope for it.

### Validation B's arms, unambiguously mapped

| Arm | Reads |
|---|---|
| B0 (top-pose-only, canonical dataset) | `final_ranking.csv` from pose-1-filtered input |
| B1 (compound-reduced, the scientific comparison) | `final_ranking.csv` from multi-pose input |
| B2 (pose-level, the artefact demonstration) | `pose_level_ranking_csv` |

B2 living in a different file rather than a mode is load-bearing, not
cosmetic: the artefact demonstration — how much apparent enrichment pose
multiplicity manufactures when one compound occupies several ranks — can
never be mistaken for a valid enrichment result, because it does not live
in the primary artefact at all.

### Proof that Experiment A/B are untouched: byte-identical, not "equivalent"

Experiment A (the frozen Geometry ablation) and Experiment B both rank the
canonical `interactions.csv` via `dock2md rank` — and that canonical
dataset is pose-1-only (verified: the `pose` column has exactly one
distinct value). For that shape, every compound's cohort has exactly one
member, so `reduce_to_representative` has nothing to choose between and
must be a true identity operation. "Should be a no-op" is a reasoning
claim; a frozen experiment needs a proof, because equivalent content in a
different row order is not a no-op for anything downstream that diffs or
checksums the file.

`test_single_pose_input_is_byte_identical_before_and_after_dd186` proves
it directly: build a pose-1-only dataset with compound identifiers in
deliberately non-alphabetical insertion order (`MID`, `FIRST`, `LAST` —
chosen specifically so a reordering side-effect of grouping by
`compound_id`, e.g. an accidental sort or a dict-of-sets somewhere in the
reduction path, would be caught by row order, not just by content), run
the real post-DD-186 `RankEngine`, and separately reproduce the exact
pre-DD-186 code path (`rank_compounds` called directly on
`reconstruct_ranking_rows`'s unreduced output, with no
`reduce_to_representative` step at all). **The two `final_ranking.csv`
files are byte-identical** (`out_after.read_bytes() == out_before.
read_bytes()`), not merely equivalent in content. This is what lets this
DD state, rather than assume, that Experiment A's Geometry comparison and
Experiment B are provably unaffected by this change.

### Regression tests

`tests/unit/test_dd186_pose_reduction.py`: single-pose input (Experiment
A/B's canonical shape) is **byte-identical** before and after this change;
`final_ranking.csv` is exactly one row per compound on multi-pose input;
the retained row is the best under a pose-selectable primary metric; a
single-pose compound is unchanged; ties break by lowest pose number;
`pose_level_ranking_csv`
preserves every analysed pose and is never written unless requested;
reduction never mutates a retained row's per-pose score (proven by object
identity, not just value equality); reduction never duplicates a compound;
the reduction log fires only when it actually changes something; an
interaction-derived metric is rejected both at config-load time and
directly inside `reduce_to_representative`; pose and compound identifiers
stay cross-checkable between the two output files; `pose_level_ranking_csv`
threads correctly through `load_rank_config`; and a mutation-style test
proves the throwaway `DockingScoreRecord` adapter's unused placeholder
fields (`docking_file`, `score_source`) never influence which pose wins.

**Status.** `[IMPLEMENTED]`. `docking_scores.py`, `rank_engine.py`,
`cli/docking.py` changed; `workflow_config/schema.py`'s `_OUTPUT_KEYS` was
deliberately NOT touched -- `pose_level_ranking_csv` is `dock2md rank`-only
(the ad-hoc `--config` key pattern that command already uses for
`final_ranking_csv`/`interactions_csv`), not a `run --config` YAML key,
because the fused pipeline never has multi-pose `CompoundRankingRow`s to
rank in the first place (DD-166 reduces earlier than that). No shipped
config template changed for the same reason. `docs/Dock2MD Command
Reference.md` updated for the new `dock2md rank` flag.

## DD-187 — [IMPLEMENTED] Experiment A's `dock2md rank` invocations never passed `--receptor`

**Found by** executing Experiment A's Stage 2 (`--run-rank`) for the first
time against the real, 21-target frozen DEKOIS corpus. It failed on the very
first target (thrombin, arm g0) before writing a single `final_ranking.csv`.

### The defect

The g0/g1 arm templates (`benchmark/configs/experiment_a/{g0_geometry_off,
g1_geometry_on}.yaml`) use the pose form of `reference_compound`: a path to
the target's crystal-crystallized ligand SDF, not a pre-computed interaction
fingerprint. Resolving that form into an `InteractionFingerprint` requires
reconstructing the complex and running PLIP against the workflow's receptor
(`reference_resolution.py:ensure_reference_fingerprint`) — without one, it
refuses loudly rather than guessing. `run_experiment_a.py`'s
`rank_command()` built every `dock2md rank` invocation from `--config
--interactions -o --overwrite` and never supplied `--receptor`, so every
invocation hit that refusal.

This went undetected until real execution because
`tests/unit/test_benchmark_arm_invariants.py` only parses the arm configs
(`_build_ranking`) — it never runs a real `dock2md rank` against a real
receptor, so the missing flag had no test surface to fail against.

A second, adjacent gap: the frozen DEKOIS dataset directories
(`campaign/DEKOIS/<target>/`) carry no receptor artifact and none is listed
in `checksums.sha256`. The receptor that actually produced every pose in the
dataset lives in a sibling, unchecksummed tree —
`benchmark_data/extracted/DEKOIS2/<target>/protein/<target>_protein.pdb` —
that `campaign.py` reads directly at docking time but that Experiment A's
frozen-dataset definition never absorbed.

### Why this is not a provenance gap

`screen_out/run_manifest.json` — itself covered by `checksums.sha256` — 
records the exact `--receptor` argument the original `screen` invocation
used, in `provenance.command_line`. The frozen tree therefore already names
its own receptor, by its own checksummed record, and always did: the poses
could not exist without that exact file. Ranking against it is not reaching
outside the frozen boundary; it is reading what the frozen boundary already
names. What was missing was integrity — knowing the file's content had not
changed since — not provenance.

### The fix

`run_experiment_a.py` gained `extract_receptor_path(target_dir)`, which
reads `screen_out/run_manifest.json`, parses `provenance.command_line` with
`shlex`, and returns the `--receptor` argument's path — refusing loudly
(not falling back to a guessed convention) if the manifest carries no
provenance, no `--receptor` argument, or the named file no longer exists on
disk. `rank_command()` now takes that path and appends `--receptor <path>`
to every arm invocation. The receptor path is resolved once per target and
shared identically between g0 and g1, so the ablation's one-variable
property is unaffected.

The integrity gap is closed without touching any existing frozen artifact:
a new sidecar manifest, `campaign/DEKOIS/receptor_checksums.sha256`
(standard `sha256sum` format, one line per target's receptor, generated
2026-08-24), hashes each of the 21 receptors in place. `checksums.sha256`
itself is untouched and needs no re-verification.

### Verified

Manual, real execution for one target (thrombin, both arms) after the fix:
PLIP resolved the reference pose against the real receptor (13 reference
interactions, 10 binding-site residues), both arms wrote `final_ranking.csv`
with 401 ranked compounds in identical rank order and identical
`docking_score` values, differing only in the presence of g1's
`fingerprint_similarity_geometry` column — confirming the receptor fix does
not disturb the g0→g1 comparison. `sha256sum -c
receptor_checksums.sha256` passes for all 21 receptors.

### Regression tests

`tests/unit/test_run_experiment_a_receptor.py`: `extract_receptor_path`
reads the frozen provenance correctly; refuses when the `--receptor`
argument is absent from `provenance.command_line`; refuses when
`provenance.command_line` itself is missing; refuses when the recorded
receptor file no longer exists on disk rather than guessing a substitute;
`rank_command()` includes the `--receptor` flag with the given path.

**Status.** `[IMPLEMENTED]`. `benchmark/run_experiment_a.py` changed (no
frozen scientific content — the g0/g1 templates, target set, and ranking
weights are untouched). New sidecar file
`campaign/DEKOIS/receptor_checksums.sha256` (data, not tracked in this
repo). Test gap noted for future benchmark work: arm-invariant tests should
eventually include one real, non-slow `dock2md rank` execution so a wiring
defect like this one fails in CI rather than at first real run.

## DD-188 — [IMPLEMENTED] Supersedes DD-183 item 2 — `interaction_similarity`'s Geometry never reached ranking

**Found by** re-executing Experiment A's Stage 2 after DD-187: with
`--receptor` fixed, all 21 targets ranked successfully, but g0 and g1
produced **byte-identical row order on 21/21 targets**. An adjacent-rank
inversion count (a structural sort-order check, no activity labels, no
enrichment) on g1's own output confirmed which column it actually sorted
on: 0 inversions against `fingerprint_similarity` (the plain binary value),
3,739 against `fingerprint_similarity_geometry` (the geometry-weighted
value). g1 was ranking on the binary column throughout.

Had Stage 3 run against these outputs, it would have reported BEDROC/EF/AUC
deltas of exactly zero across all 21 targets and concluded Geometry adds no
information — a false null, indistinguishable in its own output from a real
negative result, since arm parity, population identity, and row counts all
checked out clean. This was caught before `--evaluate`, per the
pre-registration hold.

### Root cause: not a wiring gap this time — a documented, deliberate DD-183 decision

`compute_metric_value`'s `METRIC_FINGERPRINT_SIMILARITY` branch
(`ranking.py`) computed the geometry-weighted value and stashed it on
`row.interaction_similarity_geometry`, but **unconditionally returned the
plain binary Jaccard value** as the metric's own value — the value
`rank_compounds()` sorts on and `write_final_ranking_csv` writes into the
`fingerprint_similarity` column. There was no `METRIC_` constant for the
geometry-weighted value at all: it existed only as a diagnostic column,
never as something a ranking config could select. This was DD-183 item 2,
verbatim: *"The metric's own return value stays the plain binary Jaccard
similarity unconditionally — geometry NEVER overwrites it."*

DD-183's stated purpose for that change was real and correct: the
pre-DD-183 code called `geometry_weighted_similarity`, which internally
computed a full `RetentionComparison` and then discarded everything except
one scalar — so geometry ON silently replaced the binary value with no
visibility into either the binary value or the matched/missed feature
breakdown. DD-183 fixed that explainability defect correctly.

What DD-183's own text never flags is that the same change also silently
disconnected `interaction_similarity`'s geometry from ranking entirely —
which directly contradicts DD-179, the DD that introduced Geometry: *"Both
metrics the owner wants geometry in are blocked by the same root cause, so
one change... unlocks both [`interaction_similarity` and
`important_residue_coverage`]."* `important_residue_coverage`'s geometry
path was never touched by DD-183 and still genuinely feeds ranking today
(`key_contacts.satisfaction(..., use_geometry=geometry.important_residues)`).
`interaction_similarity`'s never did, from the moment DD-183 landed. No DD
before this one records that as a known consequence — it was found by
Experiment A actually executing the ablation, not by design review.

### The fix

`compute_metric_value`'s `METRIC_FINGERPRINT_SIMILARITY` branch now returns
the geometry-weighted value when `geometry.interaction_similarity` is on
(so it, and therefore ranking, reflects DD-179's intent) while keeping
everything DD-183 fixed: the binary value and the matched/missed breakdown
are never lost. `final_ranking.csv` gains `fingerprint_similarity_binary` —
**always** the plain binary Jaccard value, unconditionally, regardless of
geometry — alongside the existing `fingerprint_similarity_geometry` (still
empty unless geometry is on, still a duplicate of the ranked value when it
is, so sort order stays reproducible from the file without
cross-referencing `fingerprint_similarity`). Column layout:

| Column | Geometry OFF | Geometry ON |
|---|---|---|
| `fingerprint_similarity` (ranked) | binary | geometry-weighted |
| `fingerprint_similarity_binary` (new) | binary | binary |
| `fingerprint_similarity_geometry` | empty | geometry-weighted |

Nothing DD-183 fixed is reverted: both values are always visible, in their
own columns, for every row where the metric was computed.

### Verified

`tests/unit/test_ranking_metrics.py::test_fingerprint_similarity_ranks_on_geometry_weighted_value_when_geometry_is_on`
proves the metric-level mechanism directly (a reference-observed 2.9 Å bond
vs. a 4.1 Å reproduction: geometry value < binary value, binary value still
recoverable via `row.reference_retention.jaccard_similarity`).

`tests/unit/test_benchmark_arm_invariants.py::test_g0_and_g1_produce_different_rankings_when_geometry_disagrees_with_binary`
is the regression test the original ablation design lacked: it runs the
REAL shipped G0/G1 `RankingSpec`s against two synthetic candidates with
identical binary similarity (a real tie) but diverging geometry, with
compound identifiers chosen so alphabetical tie-break order is the
*opposite* of the geometry-preferred order — so a silent no-op (like the
pre-fix behaviour) and a working geometry effect cannot be confused by
coincidence. G0 ties and breaks alphabetically; G1 must reverse that order
on geometry alone. Asserted on ordering, not on column presence.

Real execution: full 21-target Stage 2 re-run after this fix (see
`WORK_IN_PROGRESS.md`/session report for the numbers) replaces the g1
outputs that were ordered by the wrong column.

### The test-gap pattern, named

This is the fifth package defect DEKOIS Validation A has surfaced
(DD-184, DD-185, DD-186, DD-187, now DD-188), and every one was invisible
to a passing test suite before real execution. The recurring
shape: existing tests assert **structure** (configs parse, differ by one
key, columns exist, files have the right shape) rather than **effect**
(the structural difference changes the actual output). `test_benchmark_arm_
invariants.py`'s own `test_g0_and_g1_differ_only_by_geometry` is a clean
example — it has passed since before DD-187, on arms where the geometry key
it asserts is present could not possibly change a ranking. Worth treating
as its own standing review question for future ranking-metric work: does a
new or changed metric have a test that proves the metric can move a rank,
not merely that its config parses.

### Regression tests

`tests/unit/test_ranking_metrics.py`: geometry-off Jaccard path unchanged;
geometry field stays `None` when geometry is off; an ungraded match (no
geometry measurements) scores identically under both paths but the field is
still populated; a graded match with diverging query/reference geometry
makes the ranked value differ from — and be lower than — the binary value,
with the binary value still recoverable; `write_final_ranking_csv` emits
`fingerprint_similarity_binary` correctly.

`tests/unit/test_benchmark_arm_invariants.py`: the new ordering-divergence
test above, run against the real shipped G0/G1 configs.

**Status.** `[IMPLEMENTED]`. `src/dock2md/ranking.py` changed (`compute_
metric_value`, `write_final_ranking_csv`, `CompoundRankingRow` docstring).
No frozen scientific content changed — the g0/g1 arm configs, target set,
and ranking weights are untouched; Experiment B's production config still
has its `geometry:` block commented out (`geometry.interaction_similarity`
stays `False` there), confirmed rather than assumed, so this fix has no
effect on Experiment B. `final_ranking.csv`'s schema gains one column
(`fingerprint_similarity_binary`) whenever `fingerprint_similarity` is a
declared ranking metric.

## DD-189 — [IMPLEMENTED] `evaluate_enrichment.py`'s CLI defaults matched neither real input file

**Found by** the first real Stage 3 execution (`--evaluate`, after DD-187
and DD-188), attempted the moment Experiment A's re-ranked, geometry-correct
output was ready. It refused immediately, before scoring a single target:

```
EvaluationError: .../thrombin_g0_final_ranking.csv: column 'identifier'
not found; available: [..., 'compound_id', ..., 'fingerprint_similarity', ...]
```

### The defect, in three parts

1. **`--id-column` defaulted to `identifier`.** Real `final_ranking.csv`
   (`ranking.write_final_ranking_csv`) has never used that name — the
   identifier column is `compound_id`. `labels.csv` genuinely does use
   `identifier`.
2. **One shared `--id-column` fed both files.** `main()` passed the same
   `args.id_column` to `read_ranking_csv` (real column: `compound_id`) and
   `read_labels_csv` (real column: `identifier`). Since those two real
   schemas differ, no single value was ever correct for both at once — the
   interface itself could not be satisfied, independent of what the default
   was set to.
3. **`--score-column` defaulted to `ranking_score`.** No column by that
   name exists in real output either. The correct column depends on
   strategy: `write_final_ranking_csv` names it after the metric itself for
   `single` (`fingerprint_similarity` for Experiment A's arms), and
   `aggregate_rank_value` for `rank_sum`/`weighted_rank_sum` (confirmed
   directly in `write_final_ranking_csv`, recorded here for Experiment B,
   which uses `weighted_rank_sum` and will need this exact name).

`EXPERIMENT_A_RUNBOOK.md` documented the same wrong schema
(`identifier`/`ranking_score`) as fact, independently of the code — whoever
wrote it never ran `dock2md rank` for real before describing its output.
Both the code's defaults and the docs describing them were wrong in the
same direction, which is why neither caught the other.

### Why this survived every existing test

`tests/unit/test_benchmark_arm_invariants.py`'s DD-183-marker tests
(`test_reference_is_read_from_dock2mds_own_marker` and neighbours) call
`read_ranking_csv` directly against **hand-written** fixtures using the
header `identifier,ranking_score` — the same wrong names, chosen to match
what the test author believed the schema was, never checked against a real
`dock2md rank` output. Those tests proved the function agrees with its own
fixtures, not with the tool. This is the sixth instance of that exact
shape in this project (see DD-188's "test-gap pattern, named" section) —
now confirmed, not merely observed once: a real end-to-end fixture is the
only kind of test this class of defect cannot pass while broken.

### The fix

`evaluate_enrichment.py`'s CLI:

- `--id-column` split into `--ranking-id-column` (default `compound_id`,
  read by `read_ranking_csv`) and `--labels-id-column` (default
  `identifier`, read by `read_labels_csv`) — two flags because the two
  files have two different real schemas, not a naming preference.
- `--score-column` is now **REQUIRED, with no default.** A default was
  rejected even after the id-column fix, on the reasoning that "the raw
  metric name" is only correct for Experiment A's `single`-strategy arms;
  Experiment B's `weighted_rank_sum` arms need `aggregate_rank_value`
  instead, and a default tuned to Experiment A would have silently
  evaluated the wrong ordering for Experiment B — the same failure shape
  one level down, avoided by forcing every caller to state its answer
  rather than inherit one experiment's.
- `run_experiment_a.py`'s `eval_cmd` now passes `--score-column
  fingerprint_similarity` explicitly (Experiment A's real, single ranked
  metric).
- `EXPERIMENT_A_RUNBOOK.md` corrected: real column names, the `--receptor`
  flag DD-187 added, and the now-required `--score-column`.

### Regression test

`tests/unit/test_benchmark_arm_invariants.py::test_evaluate_enrichment_runs_end_to_end_against_a_real_dock2md_rank_output`
is the real end-to-end fixture the existing marker tests were missing: it
builds `final_ranking.csv` via the REAL `rank_compounds` +
`write_final_ranking_csv` (the exact functions `dock2md rank` calls, not a
hand-written CSV), a real `labels.csv`, and runs `evaluate_enrichment.
main()` — the same CLI entry point `run_experiment_a.py` invokes — asserting
it reads both files and produces real enrichment numbers rather than
refusing on a column-name mismatch.

### The pattern, now confirmed rather than merely named

DD-184, DD-185, DD-186, DD-187, DD-188, DD-189 — six package defects, every
one surfaced by DEKOIS Validation A actually running the pipeline for the
first time, and every one invisible to a passing test suite beforehand.
The recurring shape is now unambiguous across all six: tests asserted
**structure** (files parse, configs differ by one key, columns exist,
CSVs have the right shape) and documentation described **intended**
behaviour, while neither was ever checked against what the code actually
produces when run for real. The benchmark has functioned as a better test
of Dock2MD than Dock2MD's own test suite — worth a standing design note
once Experiment A's report lands, not just six one-off fixes.

**Status.** `[IMPLEMENTED]`. `benchmark/evaluate_enrichment.py`,
`benchmark/run_experiment_a.py`, `benchmark/EXPERIMENT_A_RUNBOOK.md`
changed. No statistical logic touched — BEDROC/EF/AUC computation, tie
policy, the Wilcoxon floor, arm-parity refusal, gate thresholds, and
reference exclusion are all unchanged; this DD is entirely I/O
column-name plumbing, the same class of fix as DD-187.

## DD-190 — [IMPLEMENTED] `is_reference_compound` never fired for a pose-form reference; the resulting cross-check was dead code

**Found by** auditing Stage 3's own diagnostic output after it first
succeeded: `is_reference_compound` read `false` on every row of every one of
the 42 real `final_ranking.csv` files, including REFLIG's own row.

### The defect

`rank_compounds()` marks `is_reference_compound` by matching `row.
compound_id == reference_fingerprint.identifier` (DD-183 item 6). For a
pose-form reference, `reference_resolution._reference_identifier()`
returned `Path(spec.pose_path).stem` unconditionally — e.g. `"thrombin_ref"`
for `thrombin_ref.sdf` — which has no relationship to `"REFLIG"`, the
identifier the SAME compound was actually docked and screened under in the
frozen corpus. `_validate_reference_pose()` additionally REFUSED an
`identifier:` override for the pose form outright (`"only applies to the
stored-dataset form"`), so there was no way, even via config, to correct
this. The marker could not fire for Experiment A's input shape by
construction, not by accident of one wrong value.

### What this did NOT do: contaminate Stage 3's numbers

**Stated plainly, because the first read of this finding overstated it:**
tracing the exclusion path (not just the marker) shows `evaluate_enrichment.
py`'s `evaluable_set()` excludes by `TargetInputs.reference_id`, not by the
marker column, and `main()` sets that field to the MANIFEST's own declared
`reference_id` (`run_experiment_a.py`'s `build_manifest()` always sets it to
`"REFLIG"`) whenever no marker is detected. Verified directly, all 21
targets: `declared_ref='REFLIG'`, `marked=None` on both arms,
`excluded_from_evaluable=True`, `n_evaluable` = total − 1 (or − REFLIG being
absent from one arm, N/A here) in every case. **REFLIG was excluded from
every BEDROC/EF/AUC/ROC-AUC computation already reported.** The defect's
real cost is not a wrong result; it is a dead safety net (below).

### The dead safety net

`main()` already contains a cross-check: if the manifest's `declared`
reference and a CSV's `detected` marker disagree, refuse rather than let one
silently win. With the marker permanently unable to fire, `detected` was
always `None`, so that check could never trigger — a typo'd, renamed, or
stale `reference_id` in a future manifest would have silently produced
`reference_id = None` → `evaluable_set()` excludes nothing → the reference
scored as an ordinary compound, exactly the pre-registration violation spec
§3.0 exists to prevent, with **no error, only a quieter report**. That
silent path is what this DD closes, not a correction to already-reported
numbers.

### The fix, both halves

**1. The marker now can fire.** `ReferenceCompoundSpec` gains
`ranked_compound_id: Optional[str] = None` (pose-form-only), parsed from a
NEW `reference_compound.compound_id` config key — deliberately a different
key from the existing `identifier`, which selects WHICH fingerprint inside
a multi-fingerprint `interactions_csv` (the stored-dataset form only) and
means something else entirely. `_reference_identifier()` now prefers
`ranked_compound_id` when given, falling back to the pose file's stem
otherwise (unchanged, backward-compatible default). The g0/g1 arm templates
now declare `compound_id: REFLIG`, identically in both — the campaign's
fixed reference-compound naming convention, not a per-target substitution.

**2. The safety net now bites.** `evaluate_enrichment.py`'s `main()` refuses
(rather than silently proceeding with `reference_id = None`) whenever a
target has neither a declared `reference_id` nor a detected marker. Spec
§3.0 requires the reference excluded; a run that cannot identify one now
says so instead of quietly scoring it as an ordinary compound.

### The metric-ceiling observation

Recording per the finding that surfaced it: REFLIG's own binary
`interaction_similarity` against its own crystal-derived reference — the
practical best case for a *correct* pose, since it is that reference —
ranges from **0.318 to 1.000 across the 21 targets** (median ≈0.55), not
close to 1.0 in general:

| Target | Ceiling | Rank | Target | Ceiling | Rank |
|---|---|---|---|---|---|
| gr | 1.000 | 1 | itk | 0.600 | 4 |
| alr2 | 0.900 | 1 | vegfr1 | 0.563 | 9 |
| erbb2 | 0.857 | 1 | rock-1 | 0.545 | 10 |
| prkcq | 0.875 | 1 | bcl2 | 0.500 | 87 |
| p38-alpha | 0.778 | 1 | hmgr | 0.500 | 28 |
| pnp | 0.778 | 1 | mdm2 | 0.500 | 2 |
| igf1r | 0.700 | 1 | parp-1 | 0.500 | 13 |
| cox2 | 0.667 | 1 | pde5 | 0.500 | 3 |
| jnk2 | 0.647 | 1 | pygl-out | 0.350 | 78 |
| thrombin | 0.417 | 87 | er-beta | 0.364 | 15 |
| hiv1pr | 0.318 | 59 | | | |

This explains the Stage 3 report's "reference below rank 1" diagnostic on
12/21 targets with no pipeline fault: PLIP contact detection is
threshold-based, so a sub-Angstrom pose deviation flips borderline contacts,
and Jaccard similarity over a small (~10-feature) reference set drops
sharply from a handful of flipped features. It bears directly on how any
`interaction_similarity` result — Geometry on or off — should be read, and
is independent of the marker defect above.

### Regression tests

`tests/unit/test_dd179_reference_compound.py`: `compound_id` is accepted on
the pose form and reaches `ReferenceCompoundSpec.ranked_compound_id`;
defaults to `None` when absent; `_reference_identifier` prefers it over the
pose file's stem when given, and falls back to the stem unchanged when not.

`tests/unit/test_benchmark_arm_invariants.py`: `evaluate_enrichment.main()`
refuses when neither a declared `reference_id` nor a detected marker
identifies the reference; refuses when a declared `reference_id` disagrees
with a detected marker; proceeds when only the marker identifies it (no
declared `reference_id` needed).

**Status.** `[IMPLEMENTED]`. `src/dock2md/workflow_config/schema.py`,
`src/dock2md/workflow_config/types.py`,
`src/dock2md/workflow_config/reference_compound.py`,
`src/dock2md/reference_resolution.py`, `benchmark/evaluate_enrichment.py`,
`benchmark/configs/experiment_a/{g0_geometry_off,g1_geometry_on}.yaml`
changed. No frozen scientific content changed — `compound_id` is a
bookkeeping identity, not a scientific parameter, and is identical between
G0 and G1. Real, full 21-target Stage 2 re-run after this fix confirms
`is_reference_compound` now reads `true` on REFLIG's row in every target's
output.

## DD-191 — [IMPLEMENTED] `canonical_feature_key` did not normalize chain/resname case

**Found by** the interaction_similarity validation battery (documented in
`docs/BENCHMARK_DESIGN.md` §8.1): `"A:TRP286:pi_stacking"` and
`"A:trp286:pi_stacking"` compared unequal, so a candidate's contact and the
reference's contact on the same residue would silently fail to match and
score that shared interaction as absent (Jaccard 0.0 contribution) instead
of present, whenever the two sides' casing happened to differ. Recorded
initially as "minor, non-blocking" because PLIP's real output is uppercase
in practice — filed as a defect anyway, per CLAUDE.md §0 rule 1: a known
issue gets closed, not carried as a permanent, undocumented assumption,
and this is the third case-handling defect in this project's history after
DD-185's identifier lowercasing and its underlying write-side/read-side
invariant mismatch.

### The fix

`fingerprint.canonical_feature_key` now normalizes `chain` and `resname` to
uppercase before building the key. `interaction_type` is deliberately NOT
touched: it is drawn exclusively from `KNOWN_INTERACTION_TYPES`, an
internal, project-controlled vocabulary rather than external upstream data
with its own casing history, and stays validated (refused if unrecognized)
rather than normalized. The both-empty Jaccard edge case (`1.0` for two
empty fingerprints) is untouched — correctly guarded by reference
resolution elsewhere, out of scope here by design.

### Blast radius, checked before changing anything

Every caller of `canonical_feature_key` traced (`fingerprint_dataset.py`,
`ranking.py`, `trajectory_interactions.py` build keys through it;
`retention.py`/`interaction_occupancy.py` only decode via
`parse_feature_key`, a pure string splitter with no case assumption of its
own — unaffected). No existing test asserted on preserved mixed-case
output; every existing `canonical_feature_key` test call already used
uppercase inputs.

**A related, separate case gap exists and is explicitly OUT OF SCOPE
here**: `workflow_config/residues.py`'s `_resolve_residue_key` (the
compiler for `important_residue_coverage`/`key_contact_satisfaction`'s
user-configured residue selectors, e.g. `important_residues: {residue:
"A:trp286"}`) builds its match string directly from the raw YAML token,
never through `canonical_feature_key` and never normalized either — so a
lowercase-typed selector still would not match an uppercase PLIP feature
today. This is a different code path with a different blast radius
(receptor-derived resolution, a separate compiled-predicate structure) and
was not part of this ticket's ask; recorded here so it is not
independently rediscovered later.

### Verified

Real data, not assumed: all 21 real frozen DEKOIS targets'
`interactions.csv` (`protein_chain`/`protein_resname` columns) contain
**zero non-uppercase values** across ~15 distinct residue names per
target — confirms the "PLIP emits uppercase" premise directly rather than
trusting it.

**Byte-identity check, same discipline as DD-186**: built feature keys with
both the OLD and NEW logic over every real interaction row in all 21
targets' frozen `interactions.csv` — **80,285 rows, 0 mismatches**. The fix
is confirmed to change nothing about any already-computed benchmark result,
including Experiment A's Stage 3 report (§8.4).

### Regression tests

`tests/unit/test_fingerprint_math.py`: chain-case and resname-case
variants resolve to the identical canonical key; a mixed-case variant of
both normalizes correctly; `interaction_type` case is NOT normalized
(still refused, pinning the scope boundary); a case-differing candidate
and reference score Jaccard **1.0**, not 0.0 — asserted on the similarity
OUTCOME, the actual failure mode, not merely on string equality.

**Status.** `[IMPLEMENTED]`. `src/dock2md/fingerprint.py` changed
(`canonical_feature_key` only). No frozen benchmark dataset, arm config,
weight, or `screen_out*` directory touched. Confirmed zero effect on every
already-reported benchmark number (byte-identity check above).

## DD-192 — [IMPLEMENTED] Compound-level pose-aggregation is a distinct, unresolved question from pose selection — scoped before any sweep runs

**Found by** Validation B Phase 2, after the corrected primary-endpoint result
(B0 and B1 produce the same ranking, bracketed, equal-slot, 21/21 targets)
raised a follow-on question DD-134 already anticipated but did not decide:
if a single representative pose can never differ from pose 1 under
`docking_score` selection on Vina-only data, does the multi-pose ensemble
carry any recoverable interaction information at all, reached by a route
other than selection?

### What DD-134 decided, and what it explicitly deferred — quoted

DD-134's statistical argument for barring interaction-derived metrics from
`primary_metric` (pose **selection**):

> The ordering is also, necessarily, **pre-analysis**. `POSE_SELECTABLE_METRICS`
> ... has always refused interaction-derived metrics as `primary_metric`, and
> its recorded justification was mechanical: choosing by hydrogen-bond count
> "would require per-pose PLIP". This entry removes that obstacle, so the
> justification must be replaced... **It survives on statistical grounds.**
> Selecting the pose with the best hydrogen-bond count out of N and then
> reporting that count is optimizing over N draws and reporting the maximum
> as an estimate; the reported value is biased upward by construction, and
> the bias grows with N. **Post-selection inference is the failure, not
> per-pose PLIP's cost.**

DD-134's own scope statement, on compound-level **aggregation** of pose-level
data:

> **Not in scope.** ... Aggregate pose-derived columns in `final_ranking.csv`
> (consensus contacts across the cohort, pose-count of a given interaction)
> are **the natural next entry and are deliberately absent from this one** —
> they are compound-level *summaries of* pose-level data, which is exactly
> the boundary that **deserves its own deliberate crossing rather than being
> smuggled in alongside the mechanism.**

**Reading both together.** DD-134 formally decided selection only and
explicitly deferred aggregation as a separate, undecided design question —
there is no existing ruling to route around. But the statistical argument it
gives for barring selection is not selection-specific: it is a generic
claim about reporting a value derived from optimizing over a compound's own
N draws. A `max(fingerprint_similarity)` over a compound's poses 1..k is
arithmetically the identical operation to DD-134's own worked example
(`max(hydrogen_bond_count)`), substituting one per-pose metric for another —
if the argument bars one, it bars the other for the identical reason. A
`union(matched_features)` over poses 1..k is a different operation (not a
selection at all) but inherits an analogous problem: a union across k poses
is monotonically non-decreasing in k, so its value is also an order
statistic that grows with N by construction, independent of true activity.

**Verdict: not barred by ruling, not clean either.** DD-134 leaves the
question open on paper while simultaneously handing over the argument that
would close it, unapplied to this case. This DD does not resolve that
argument by reasoning about it further — a design that could "argue its way
past" a stated statistical concern would be exactly the smuggling DD-134's
own scope note warns against. It is resolved empirically, by construction of
the study itself (below), before any conclusion is drawn.

### The correction that shaped the design: a rank-based endpoint is necessary but not sufficient

An earlier draft of this reasoning held that order-statistic inflation
"hits actives and decoys identically, so it cannot change relative rank."
That is wrong for a **non-uniform** shift: `max`/`union` over k draws is a
random variable realized *independently per compound* — one compound's max
jumps on a given draw and another's does not, purely by chance. Ranks
**do** change under pure noise. What survives is weaker: under the null (no
true activity-correlated signal), the recovery-vs-k curve is flat **in
expectation** but grows **increasingly noisy** with k, because each
additional draw is another independent chance for some compound's
order statistic to jump. A single observed rise in the curve therefore
cannot, by itself, be distinguished from a lucky realization of that noise.
The rank-based endpoint (recovery, not raw aggregated score) remains the
right choice — it is the only framing where a *shared* inflation across
actives and decoys would produce no rise at all — but it is not, on its
own, sufficient to separate signal from a noisy null. A **label-permutation
null band** closes that gap: permute activity labels, recompute the entire
k-sweep under the identical `max`/`union` arithmetic and identical draws,
repeat, and take the envelope (5th/95th percentile, fixed before running).
The permutation preserves the number of draws, the value distribution, and
the aggregation arithmetic exactly, and destroys only the label
association — labels are used to build the null, never to select or
aggregate anything. A real curve **inside** the band is order statistics,
however convincing its slope looks in isolation; **outside** the band is
signal, with the margin measuring it.

### Anti-circularity, stated explicitly — a different guard than DD-134's

The reference fingerprint is fixed externally (the crystal ligand) before
any scoring, and no activity label enters `max`/`union` computation at any
point — the identical procedure applies to every compound and every decoy
blind to its label; labels are joined only at evaluation, after ranking.
This is not the failure `POSE_SELECTABLE_METRICS` exists to prevent — that
guard is about choosing the pose that best matches a reference and then
scoring by match to that same reference, for a pose identity used
everywhere downstream (ranking, retention, eligibility). **No pose is
designated "the representative" for anything outside this one endpoint
under this design.** `max`/`union` are single-purpose scoring functions
built and consumed only by this study. The concern that remains after this
guard is satisfied is the statistical one above, addressed by the
permutation null, not by an anti-circularity argument.

### Falsification criterion — pre-registered

> The multi-pose hypothesis is **not supported** if the k-dependent
> aggregation produces no improvement over k=1 that lies outside the
> label-permutation band, under the pre-specified ranking endpoint, after
> accounting for tie uncertainty and pose diversity.

Target-level and pooled-aggregate effects are reported separately; a
pooled effect driven by one or two targets is not the same finding as a
consistent one.

### Validity gate, run and reported BEFORE the sweep — Phase 2A

A flat curve is not automatically a negative result. Vina's poses 1-9 for
one compound are typically local variations near the same docked minimum,
not independent samples of distinct binding modes — if a compound's own
poses are already near-degenerate, there is nothing for `max`/`union` to
aggregate over, and a flat curve would mean "there was nothing to test,"
not "aggregation doesn't help." Phase 2A characterizes this directly,
before Phase 2B's sweep runs, on the existing frozen `screen_out_multipose/`
data only (no redocking, no new PLIP):

- within-compound pairwise heavy-atom RMSD spread across poses 1-9;
- growth of the `matched_features` set from k=1 to k=9;
- active vs. decoy aggregated-score distributions at each k, to show where
  any separation originates, not just whether it exists.

**A flat sweep curve accompanied by near-zero pose diversity is an invalid
study, not a negative result**, and that verdict must be reachable before
Phase 2B is interpreted. If Vina's poses are near-degenerate on this
corpus, that is itself a real, reportable finding about single-engine pose
generation — and it would mean the multi-pose question genuinely requires
GNINA rescoring or a second engine, not a different aggregation rule on the
same poses.

### Structure

- **Phase 2A — characterization.** Pose diversity, feature growth, score
  distributions. Gate: is there anything to aggregate? Runs and is reported
  on its own.
- **Phase 2B — pre-registered k-sweep.** k=1..9, `max` and `union`, unique
  active recovery at the frozen spec's cutoffs, tie brackets, permutation
  null band. **Requires explicit sign-off; does not run on Phase 2A landing.**
- **Phase 2C — interpretation.** Only after 2A and 2B are both in.

### The existing Phase 2 result is preserved, not superseded

B0 and B1's identity under `docking_score` selection (DD-134's mechanism,
confirmed empirically: 7 differing similarity values across 8,419 compounds
corpus-wide, `representative_pose = 1` for all 401 thrombin compounds,
bracketed unique-active-recovery identical at both cutoffs) remains a valid,
recorded finding about representative-pose selection under single-engine
scoring. This DD does not rerun, overwrite, or reinterpret it. It answers a
narrower, different question — does *aggregation*, which selects no
representative and feeds nothing downstream, carry information selection
structurally cannot reach.

### Scope and constraints, unchanged from Phase 1/2

No redocking. No new PLIP. No modification of any `screen_out*` directory
or its checksums. No change to the frozen spec, arm configs, ranking
weights, the target set, or Experiment A. Phase 2A and 2B are read-only
analyses over already-frozen, already-checksummed `screen_out_multipose/`
data.

### Phase 2A result — gate PASSES, corrected mechanism

Executed across all 21 targets, read-only, heavy-atom RMSD parsed directly
from the already-frozen `poses/0000/*_out.pdbqt` files (no redocking, no new
PLIP). **Pose diversity rules out near-degeneracy corpus-wide**: median
max-RMSD (poses 2-9 vs. pose 1) ranges 4.9-12.7 Å across targets (corpus
median 8.23 Å); independently re-verified by the owner on three targets
(thrombin 8.39 Å, jnk2 12.51 Å, pygl-out 7.98 Å), with even the
*least*-diverse compound in each sample 4.5-5.7 Å from pose 1. Essentially
0% of compounds anywhere in the corpus have their most-different pose
within 2.0 Å of pose 1.

**Correction to the mechanism, made before this record could mislead a
reader.** An earlier draft read this as one thrombin compound's rotatable
substituent sampling different orientations while an anchored ring stayed
in place. That does not generalize and is very likely wrong as the general
case: at 8-12 Å median in binding-site boxes roughly 18-25 Å across, poses
2-9 are predominantly **the whole ligand sitting in a substantially
different placement within the pocket**, not local conformational variants
of one placement. The diversity conclusion is unchanged, and if anything
strengthened by the correction — but the mechanism record is fixed here so
it is not repeated in Phase 2C.

Feature-union growth is real and large: pooled mean
`|union(matched_features)| / reference_total` goes 0.394 (k=1) → 0.718
(k=9), consistently across all 21 targets (per-target k=9 range 0.60-0.92).
The active/decoy mean score gap at k=1 vs. k=9 is **mixed, not a corpus
pattern** — pooled means roughly flat (`max`: 0.069→0.071; `union`:
0.101→0.093), 10/21 targets narrowing and 11/21 widening or unchanged under
each rule. Full per-target data:
`validation_b_phase2a_output/phase2a_characterization.json`.

### Guard 1 — feature-union growth is not evidence, with or without labels

If later poses occupy different placements in the pocket, they contact
*different* reference residues purely as a mechanical consequence of
occupying different space — `|union|` grows whether or not the compound is
a true binder, and a scattered decoy's poses inflate it exactly the same
way. **The 0.394→0.718 growth above is reported as a magnitude, not as
evidence of ensemble information, and must not be cited as support for the
multi-pose hypothesis without the permutation null (Phase 2B) beside it.**
This is precisely the order-statistic inflation this DD already flagged for
`max`; Phase 2A confirms `union` needs the identical control, not a lighter
one, because unions are monotonic in k by construction regardless of what
generates the ensemble.

### Guard 2 — what a positive result would mean, pinned before 2B runs

**A positive `union` result** would mean: *actives' pose ensembles cover
more of the reference interaction pattern, in aggregate, than decoys'
ensembles do*. It would **not** mean *"poses 2-9 contain the true binding
mode"* — union is a coverage statistic over the whole ensemble, not a claim
about any single pose's correctness, and this design cannot distinguish
"the true mode is somewhere in the ensemble" from "many wrong poses each
contribute a few correct contacts by chance."

**A positive `max` result** is closer to the original hypothesis: it would
mean some non-top pose matches the reference better than the top pose does,
for actives more than for decoys. This has a plausible mechanism already on
record in this project, not just in principle: Step-0 redocking found
dhfr's top-scored pose at 2.567 Å from the crystal pose while pose 2 sits
at 0.337 Å, and cdk2's top-scored pose at 7.48 Å against a best alternative
of 3.65 Å (§3.5, Step-0 evidence) — real, already-observed cases of a
better pose hiding below rank 1. `max` is testing whether that phenomenon,
known to exist geometrically, also shows up as recoverable interaction
information.

These two claims are different and must be reported as such in Phase 2C —
a positive `union` result does not license language about "finding the
right pose," and a positive `max` result does not generalize to "the
ensemble as a whole is informative."

### Phase 2B — approved, statistic pre-declared before execution

**Primary endpoint**: unique active compounds recovered at the frozen
spec's cutoffs (1%, 5%), pessimistic/optimistic bracket — identical
methodology to Phase 2, compound-level population held constant across k
(no B2-shaped equal-slot problem: aggregation never changes population
size, only score).

**The single pre-declared global statistic**, computed separately for each
(aggregation rule, cutoff) pair — `{max, union} x {1%, 5%}`, four
statistics, never pooled across rules or cutoffs into one number:

```
T = max over k in {2..9} of [ recovery(k) - recovery(1) ]
```

under the pessimistic tie policy (headline; optimistic computed alongside
as the bracket). Maximizing over k is itself a multiple-comparison
operation, so **the null must maximize over exactly the same k range** —
each permutation's null statistic is `max over k in {2..9} of
[null_recovery(k) - null_recovery(1)]`, not a per-k comparison. This is
what makes the comparison honest: T asks "the best gain the real data
shows at any k," and the null asks "the best gain pure chance would show at
any k," on equal footing.

**Permutation construction.** Activity labels are shuffled within each
target's own population (fixed compound count and active count per
target — never across targets), **≥ 10,000 permutations**. Compound
scores/ranks do not depend on labels at all (`max`/`union` are computed
once from geometry and PLIP output, before any label is consulted), so a
permutation draw is a re-count against a fixed score-ordering, never a
re-run of scoring or ranking.

**Pooling rule.** `T_pooled = sum over 21 targets of T_t`, matching the
simple-sum convention Phase 2's own aggregate table already used across
targets. The null distribution of `T_pooled` is built by drawing one
independent per-target permutation per joint draw and summing, 10,000 joint
draws. Per-target `T_t` against its own per-target null is also reported
(the falsification criterion requires target-level and pooled effects
separately, never only the pooled number).

**Threshold.** One-sided (the hypothesis is directional — multi-pose
*improves* recovery, not merely differs): observed `T_pooled` is called
outside the band if it exceeds the null distribution's 95th percentile,
`p < 0.05`. The per-target diagnostic view uses the same one-sided 95th
percentile of that target's own null.

### Phase 2B result — four pre-registered tests, family-wise corrected, both brackets complete

Executed across all 21 targets, `N_PERMS = 10,000`, seed fixed
(`SEED = 20260825`). Pooled (`T_pooled = sum over 21 targets`), pessimistic
headline:

| rule @ cutoff | T_pooled | null 95th pct | p | uncorrected (α=0.05) |
|---|---|---|---|---|
| max @1% | 3.0 | 4.00 | 0.1896 | no |
| max @5% | 16.0 | 13.00 | 0.0157 | yes |
| union @1% | 10.0 | 4.00 | 0.0000 | yes |
| union @5% | 13.0 | 12.00 | 0.0327 | yes |

**Family-wise correction, applied because it was missing from the first
report of these numbers.** `{max, union} x {1%, 5%}` are four coequal,
pre-registered statistics, never pooled into one — pre-registration
prevents post-hoc *selection* among them, but does not remove the
family-wise error rate of running four simultaneous tests at α=0.05
(~19% chance of at least one false positive by chance alone). Bonferroni
applied (`α_corrected = 0.05/4 = 0.0125`) — conservative and parameter-free,
chosen after the fact because it introduces no additional post-hoc
flexibility, not because a correction method was pre-registered (it should
have been, and is now, in writing, before any further test on this data):

**Only `union @1%` survives Bonferroni under the pessimistic bracket**
(p=0.0000). `max @5%` (p=0.0157) and `union @5%` (p=0.0327) do not — both
were reported as "outside the band" in an earlier draft of this record
without the family-wise correction applied; that was a real error in the
record, not a difference of judgement, and this replaces it.

**The optimistic bracket, completed with the identical permutation draws**
(same seed, same per-target label shuffles — this is the second half of
the pre-registered bracket, not a new test):

| rule @ cutoff | T_pooled (opt) | null 95th pct (opt) | p (opt) | Bonferroni (opt) |
|---|---|---|---|---|
| max @1% | 5.0 | 7.00 | 0.2832 | no |
| max @5% | 22.0 | 18.00 | 0.0090 | **yes** |
| union @1% | 24.0 | 27.00 | 0.2381 | no |
| union @5% | 61.0 | 50.00 | 0.0004 | **yes** |

**No (rule, cutoff) pair survives Bonferroni under both brackets
simultaneously.** `union @1%` survives pessimistic only; `max @5%` and
`union @5%` survive optimistic only; `max @1%` survives neither. This is
the direct, numerical answer to the tie-sensitivity concern raised before
this bracket was completed — the result is not merely "wide," it inverts
which statistic looks significant depending on tie-break policy, for three
of the four tests. Per-target (uncorrected) outside-band counts, both
policies: `max@1%` 1/21 (pess), 1/21 (opt); `max@5%` 3/21, 4/21; `union@1%`
4/21, 3/21; `union@5%` 3/21, 5/21 — no pair reaches even a bare majority of
targets under either policy.

Full per-target and per-draw data:
`validation_b_phase2b_output/phase2b_sweep.json`.

**Phase 2B's headline, corrected.** "One of four survives Bonferroni" was
still the wrong summary, for the same reason the family-wise correction was
needed in the first place: it reports the pessimistic bracket's count as if
it were the answer, when the bracket comparison already shows that count is
an artifact of which tie policy is read. Experiment A's own BEDROC result
was gated on exactly this logic — significance that flips with tie policy
is a granularity effect, not an arm effect, and is reported as such rather
than as a survival count. Phase 2B's headline is: **no tie-robust evidence
of multi-pose signal** — not "one of four survives," which invites the
over-read the bracket exists to prevent.

**Status.** `[PROPOSED]`. Phase 2A: gate PASSES (recorded above). Phase 2B:
both brackets complete, family-wise corrected, headline is no tie-robust
signal — recorded above, numbers only. Phase 2C (interpretation, including
any synthesis of the pessimistic/optimistic disagreement or a conclusion
about adopting multi-pose analysis) has not started and is out of scope
for this update.

**Status.** `[IMPLEMENTED]`. Phase 2A (characterisation) and Phase 2B
(pre-registered k-sweep with label-permutation null) both ran under this
entry and are reported above. Outcome: **no tie-robust multi-pose signal** —
no (rule, cutoff) pair survives the family-wise correction under both tie
policies. The header carried `[PROPOSED]` after the work completed; corrected
here. That is the third header/status drift in this family (DD-184, DD-191,
this one), which is why a Status line now exists rather than the header alone
carrying the state.

---

## DD-193 — [IMPLEMENTED] Biological-site annotation survey result, a pocket-validation design rule, and a residue-level ablation confirming the prediction against multi-pose signal

**Found by** asking whether a follow-on study could score poses against
experimentally-established binding-site residues instead of the reference
ligand's interaction fingerprint — the natural next question once DD-192's
Phase 2B returned no tie-robust evidence for pose aggregation. That
follow-on is only viable if genuinely independent annotation exists for
this corpus; this DD records the survey that checked, a design rule the
survey's own findings force, and a cheaper pre-registered test to run
before committing to the expensive one.

### Survey result: viable, not free, not fully mechanical

Read-only survey (RCSB polymer-entity API, UniProt REST API, PDBe SIFTS
mapping, targeted literature search) across all 21 targets, using no
activity labels, no DEKOIS actives, no Dock2MD output, and no
`screen_out*` data. Full per-target data and citations:
`experiments/validation_b_annotation_survey.json`.

**17/21 targets have genuine Tier-2 (UniProt/machine-curated) annotation**
at the biologically relevant pocket; **4/21** (er-beta, gr, bcl2, mdm2)
require Tier-3 (cited primary literature), because none of the four have a
classical active site to begin with (two nuclear-receptor LBDs, two
protein-protein-interaction grooves) — the shortfall clusters exactly by
structural class, with zero exceptions in either direction.

Two known traps were checked for explicitly and resolved correctly,
independently re-verified by the owner:

- **pygl-out** (allosteric): UniProt carries exactly 3 binding-site
  features, all tagged `ligand: AMP`, zero `ACT_SITE` features. A rule
  keyed on `ACT_SITE` alone would have found nothing and wrongly rejected
  this target; the ligand-identity tag correctly identifies the allosteric
  pocket where the real reference ligand (26B) binds, ~34-42 Å from the
  catalytic/purine sites.
- **bcl2/2W3L**: independently confirmed chimeric (PDB entry title:
  "Crystal Structure of Chimaeric Bcl2-xL") — RCSB's own cross-reference
  understates this as plain P10415. Reported as an ambiguity, not silently
  resolved to one accession.

### The design rule the survey forces: pocket validation, not pocket derivation

**mdm2 generalizes into a required rule, not a one-off caveat.** UniProt
*does* carry `Binding site` features for mdm2 (305/308/319/322) — but they
coordinate a structural Zn²⁺ ion elsewhere in the protein, not the p53
groove the DEKOIS ligands actually occupy. This is not unique to mdm2:
alr2's Tier-2 features are its NADP⁺/G6P cofactor site, and hmgr's and
pnp's are likewise cofactor sites — aldose-reductase inhibitors bind
*adjacent to* NADP⁺, not at it. Using "UniProt `BINDING` exists" as a
blanket sufficiency test is unsafe corpus-wide; mdm2 is only the most
extreme case of a pattern that recurs.

**The rule: every target's annotated residue set must be checked to refer
to the pocket the ligands actually occupy, before it is used for anything.**

**This is a validation, not a derivation, and the distinction is the whole
reason the rule is legitimate rather than a return to the thing this study
exists to avoid.** Checking "does this already-independently-sourced
residue set correspond to the pocket in question" is a binary sanity check
with a yes/no outcome, run once per target, on external grounds (ligand
identity tags, literature, the structure's own annotation) — it never
looks at DEKOIS poses, activity labels, or Dock2MD output to make that
determination. Defining the residue set *from* proximity to the docked or
reference ligand is the circular thing this whole survey exists to move
past — it would smuggle the reference-ligand-derived definition back in
under a different name. The pocket-validation check and the
reference-ligand-proximity shortcut are structurally different operations
that happen to sound similar; a reviewer would reasonably ask for this
distinction to be explicit, so it is recorded here rather than left
implicit.

### Sequencing: a cheaper, pre-registered ablation before the expensive study

The survey's own honest cost accounting: ~10 targets need full
per-residue SIFTS resolution beyond this survey's coarse offset check, the
4 Tier-3 targets need literature residue lists pre-registered with
citation before use, and jnk2 (DFG-out reference pocket) and parp-1 (two
unrelated domains) need a documented, defensible choice of which annotated
pocket applies. That is real prerequisite work, not a weekend's typing.

**A cheaper test answers whether that work is worth doing at all, using
data already in hand.** `interaction_similarity` is currently computed
over the full `chain:resname:resnum:interaction_type` feature — a
residue-level metric (biological-site or otherwise) is a coarsening of the
same measurement to `chain:resname:resnum` alone, dropping
`interaction_type`. Both a biological-site metric and a
same-poses-different-granularity metric are coarsenings of the identical
underlying quantity; the biological-site version is simply coarser still
(~5-10 residues per target versus ~10 full features).

**Pre-registered prediction, stated before any number exists:** dropping
`interaction_type` increases the rate of exact ties (fewer distinct
feature identities to distinguish compounds by), and Phase 2B's own
result was that tie-robustness — not raw pooled significance — is exactly
what failed. The prediction is therefore that this coarsening makes
tie-robustness **harder to achieve, not easier**, and that a k-sweep run
under this metric is *more* likely to fail the tie bracket than Phase 2B's
`max`/`union` on the full feature, not less.

**Decision rule, fixed now:** if this cheaper, residue-and-type-dropped
coarsening also fails the tie bracket (by the identical DD-192
methodology — pessimistic/optimistic bracket, Bonferroni-corrected,
family-wise across whatever statistics are pre-registered for it), that is
strong evidence the expensive biological-site study fails for the same
structural reason (tie granularity), without needing to run it. If it
instead shows tie-robust signal, that is real justification for building
the biological-site study, entered with evidence that an effect exists
rather than hope that annotation will reveal one.

**This ablation is pre-registered here, in writing, before execution —
consistent with DD-192's own discipline — and does not run without
explicit sign-off, exactly as Phase 2A/2B did not.**

### The standing limit on how many coarsenings get tried

Phase 2B's honest answer was no tie-robust multi-pose signal. Every
follow-on since has asked whether a *different* metric reveals one — the
residue-level ablation above is the second such ablation (after
`max`/`union` aggregation itself). **Two well-motivated ablations is
reasonable pre-registered secondary analysis. A third would need a
stronger justification than "the first two did not show it,"** because at
that point the exercise becomes exactly what pre-registration exists to
prevent: trying metrics until one clears, then reporting only that one.
This limit is recorded now, before a third ablation could be proposed
under time pressure to find a positive result.

### Scope and constraints, unchanged

Read-only survey work only in this DD. No scoring, no enrichment
computation, no design of the biological-site study itself (deferred until
its prerequisites — SIFTS resolution, Tier-3 citation lists, jnk2/parp-1
pocket choices — are actually done, and only if the residue-level ablation
justifies it). No modification of any `screen_out*` directory, the frozen
spec, arm configs, ranking weights, the target set, or Experiment A. No
activity labels used anywhere in the survey.

### Residue-level ablation result — prediction confirmed

Executed exactly as pre-registered above: `N_PERMS = 10,000`, seed fixed
(`SEED = 20260826`, distinct from Phase 2B's), identical methodology to
DD-192 in every respect except the feature key (`chain:resname+resnum`,
`interaction_type` dropped). Pooled, both brackets, Bonferroni-corrected
(`α_corrected = 0.05/4 = 0.0125`):

| rule @ cutoff | p (pessimistic) | Bonferroni | p (optimistic) | Bonferroni |
|---|---|---|---|---|
| max @1% | 0.0040 | yes | 0.1539 | no |
| max @5% | 0.0002 | yes | 0.0332 | no |
| union @1% | 0.0061 | yes | 0.0658 | no |
| union @5% | 0.0143 | no | 0.0228 | no |

**No `(rule, cutoff)` pair survives Bonferroni under both tie policies —
`tie_robust_pairs = []`.** Every pessimistic-significant result fails to
reproduce under the optimistic bracket, the identical pattern DD-192 found
at the finer granularity. Per-target outside-band counts stay a minority
everywhere (`max@1%` 2/21 pess, 1/21 opt; `max@5%` 3/21, 1/21; `union@1%`
2/21, 4/21; `union@5%` 4/21, 3/21).

**The predicted mechanism is directly visible, not inferred.** Reference
residue counts (5-13 per target) leave only 5-13 achievable score values
at k=1, producing tie groups up to 175/400 (44 %) of a target's population
sharing one identical score (mdm2, prkcq, parp-1, itk all exceed
150/400). Full per-target diagnostic and per-draw data:
`validation_b_dd193_residue_ablation_output/residue_level_ablation.json`.

**Decision rule applied: residue-level fails the bracket, exactly as
predicted.** This closes the biological-site study on evidence: its
prerequisite cost (per-residue SIFTS resolution for ~10 targets, cited
Tier-3 lists for 4, a documented pocket choice for jnk2/parp-1) does not
need to be paid, because the failure traces to the same structural cause
— tie granularity — one level coarser than DD-192's already-negative
result, not to a defect specific to the interaction-similarity feature.

**This is a clean negative, not a disappointment.** The prediction was
recorded before any number existed, pointing against the hoped-for
outcome, and it held — that is a stronger, more trustworthy result than
an unpredicted positive would have been, and it is exactly what
pre-registration is for. Validation B now holds two genuine negatives,
found independently and by different methods: representative-pose
selection cannot exploit the pose ensemble under Vina-only `docking_score`
scoring (DD-192's B0=B1 result), and no tie-robust multi-pose signal
exists at either metric granularity tested, full-feature or residue-level
(DD-192's `max`/`union` sweep, this ablation). Together they make **GNINA
rescoring the concrete prerequisite** for ever answering the multi-pose
question differently on this corpus — not a dead end, a named next
requirement.

**The standing limit from this DD's own text applies now.** Two
well-motivated coarsenings (interaction-derived aggregation, now
residue-level) have both returned no tie-robust signal. A third
coarsening of the same measurement would need a stronger justification
than "the first two did not show it" — that justification has not been
offered and this DD does not propose one.

**Status.** `[IMPLEMENTED]`. Annotation survey complete (17/21 Tier-2,
4/21 Tier-3, both known traps independently re-verified). Pocket-validation
design rule adopted. Residue-level ablation executed exactly as
pre-registered; prediction confirmed, no tie-robust signal, recorded
above. Biological-site study itself remains not designed and not started
— this result is the reason, not a deferral.

---

## DD-194 — [IMPLEMENTED] Promotion/demotion diagnostic — a decomposition of DD-192's own statistic, not a third coarsening

**Found by** asking why Phase 2B returned no tie-robust signal despite
Phase 2A recording real, large pose-ensemble diversity (median max-RMSD
4.9-12.7 Å) and real feature-union growth (pooled mean 0.394 → 0.718,
k=1 → k=9). A flat or tie-fragile pooled statistic is consistent with two
very different mechanisms: (a) additional poses genuinely help almost
nothing, active or decoy alike, or (b) additional poses move compounds in
and out of the top-cutoff slots substantially, but actives and decoys
churn at similar rates, so the net pooled effect washes out even though
real movement is happening underneath it. DD-192's `T` statistic cannot
distinguish these — it reports a net pooled gain, not who moved. This DD
designs the diagnostic that can, restricted to why the existing negative
result looks the way it does; it does not reopen whether multi-pose
aggregation works.

### This is explicitly not the disallowed third coarsening

DD-193 closed with a standing limit: two well-motivated coarsenings of the
same underlying measurement (interaction-feature level, then residue
level) both returned no tie-robust signal, and a third would need
justification stronger than "the first two did not show it." This DD does
not propose a third metric, a third granularity, or a new significance
test of "does multi-pose work." It reuses the **identical** score
sequences DD-192 already computed (`max`/`union` aggregation over
`interaction_similarity`, full-feature granularity, unchanged cutoffs) and
asks a different question of the same numbers: not "is the pooled net
gain outside the null band," but "which compounds moved, in which
direction, by label." It is a decomposition of an already-run measurement,
not a new one.

### Fixed comparison point: k=1 vs. k=9, not a k-sweep

DD-192's `T` maximizes over `k in {2..9}` because it is asking whether
*any* ensemble size shows a gain. This diagnostic is not hunting for a
best `k` — it asks the plainer question "does the full ensemble help,"
so it fixes the comparison at **k=1 (single pose, the existing baseline)
vs. k=9 (the full ensemble)**, for each of the four already-tested
`(rule, cutoff)` pairs: `{max, union} x {1%, 5%}`. No new multiple-
comparison machinery over `k` is introduced.

### The diagnostic: per-compound status classification

For each `(rule, cutoff)` pair, every compound is classified by comparing
its top-`cutoff`% membership at k=1 against k=9, using the identical
tie-bracket definition already fixed in DD-192/193 (pessimistic headline,
optimistic alongside):

- **Promoted** — outside the top-`cutoff`% at k=1, inside it at k=9.
- **Demoted** — inside the top-`cutoff`% at k=1, outside it at k=9.
- **Unchanged** — same membership status at both.

Classified independently for actives and decoys. Raw contingency counts
(`promoted`/`demoted`/`unchanged` x `active`/`decoy`) are reported in full,
per target and pooled — this is the descriptive layer the user asked for
directly, and it stands on its own even before any significance test is
read.

### Primary statistic — pre-registered before execution

Rates, not raw counts, carry the comparison, because actives and decoys
are present in very different numbers per target (DEKOIS ratio is
target-dependent, typically ~1:20-1:30) and a raw-count comparison would
just measure population size.

```
promotion_rate(class) = promoted(class) / eligible_out(class)   # eligible_out = not in top-cutoff% at k=1
demotion_rate(class)  = demoted(class)  / eligible_in(class)    # eligible_in  = in top-cutoff% at k=1

NS(class) = promotion_rate(class) - demotion_rate(class)         # net upward drift, k=1 -> k=9

Delta = NS(active) - NS(decoy)
```

`Delta` is the single pre-declared statistic per `(rule, cutoff)` pair —
four statistics, `{max, union} x {1%, 5%}`, matching DD-192/193's family
size exactly, never pooled into one number across rules or cutoffs. It
directly answers the question as posed: does the ensemble move actives
toward the top-cutoff% net more than it moves decoys there, accounting for
losses in both directions.

**Permutation null**, identical construction to DD-192/193: activity
labels shuffled within each target's own population (fixed compound count
and active count per target, never across targets), `N_PERMS >= 10,000`,
`SEED = 20260827` (fixed now, distinct from Phase 2B's `20260825` and
DD-193's `20260826`). Membership at k=1 and k=9 does not depend on labels
(computed once from geometry/PLIP output before any label is consulted),
so each permutation draw is a re-classification against a fixed
membership sequence, never a re-run of scoring.

**Pooling.** `Delta_pooled` computed the same way DD-192 pools `T`: one
independent per-target permutation per joint draw, summed across the 21
targets, `>= 10,000` joint draws for the null. Per-target `Delta_t`
against its own per-target null is reported alongside — required, not
optional, exactly as DD-192's falsification criterion demanded target-level
and pooled effects be reported separately.

**Threshold.** One-sided (the question as posed is directional — do
additional poses recover more actives than they promote decoys, not
merely differ): observed `Delta_pooled` outside the band if it exceeds the
null's 95th percentile, `p < 0.05`, both tie-policy brackets computed from
the identical permutation draws. Family-wise Bonferroni across the four
`(rule, cutoff)` statistics, `alpha_corrected = 0.05/4 = 0.0125`, applied
from the start this time (DD-192 had to retrofit this after the fact;
recorded here in writing before any number exists so that mistake is not
repeated).

### Guards — what each outcome would and would not mean

**A significant `Delta` here does not reopen or reverse Phase 2B's
headline.** Phase 2B's finding (no `(rule, cutoff)` pair survives
Bonferroni under both tie brackets, on the pooled net-gain statistic `T`)
stands regardless of what this diagnostic shows. A significant `Delta`
would mean: actives drift toward the top-cutoff% at a higher net rate than
decoys do, even though the pooled net gain wasn't large or tie-robust
enough to move `T` outside its own band. That is a real, reportable
partial signal explaining *why* the pooled result looks the way it does —
it is not license to reverse the pooled conclusion, and Phase 2C must
reconcile both numbers explicitly rather than lead with whichever looks
better.

**A null `Delta` mechanistically confirms Phase 2B**, not merely fails to
contradict it: it would mean the substantial churn Phase 2A already
documented (large RMSD spread, large feature-union growth) moves actives
and decoys in and out of the top-cutoff% at statistically indistinguishable
rates — i.e., the churn is symmetric noise riding on real geometric
diversity, exactly the order-statistic-inflation mechanism DD-192's Guard 1
already flagged for `union`, now shown to apply to promotion/demotion
directly rather than inferred from aggregate score growth alone.

**This diagnostic will not be followed by a fifth attempt at this
question.** If `Delta` is also null, that closes the "why" question on the
same evidentiary standard DD-193 already applied to its own follow-on: two
independent decompositions (this one, and DD-193's residue-level
coarsening) both returning null is the answer, not a reason to keep
looking for a metric that shows something.

### Scope and constraints

Read-only over the already-frozen, already-checksummed
`screen_out_multipose/` data — no redocking, no new PLIP, no modification
of any `screen_out*` directory, the frozen spec, arm configs, ranking
weights, or the target set. Reuses DD-192's own score computation path
where possible rather than reimplementing `max`/`union` independently, to
rule out a second implementation producing silently different numbers.
Does not touch Experiment A. Does not change or supersede Phase 2B/2C's
recorded result.

**Does not execute until the user confirms this diagnostic definition and
the `Delta` statistic above are frozen** — consistent with Phase 2B's own
"requires explicit sign-off; does not run on landing" discipline.

### Result — executed exactly as pre-registered, family-wise corrected, both brackets complete

Executed across all 21 targets, `N_PERMS = 10,000`, `SEED = 20260827`,
`dd194_promotion_demotion.py`, reusing `phase2b_sweep.py`'s own
`build_target_arrays()` unmodified. Pooled (`Delta_pooled = sum over 21
targets`), Bonferroni corrected from the start (`alpha_corrected =
0.05/4 = 0.0125`):

| rule @ cutoff | Delta_pooled (pess) | p (pess) | Bonferroni | Delta_pooled (opt) | p (opt) | Bonferroni |
|---|---|---|---|---|---|---|
| max @1% | 6.56 | 0.9999 | no | 7.83 | 0.9982 | no |
| max @5% | 6.54 | 0.7889 | no | 6.59 | 0.5077 | no |
| union @1% | 9.82 | 1.0000 | no | 15.12 | 0.3736 | no |
| union @5% | 3.30 | 0.9973 | no | 13.29 | **0.0036** | **yes** |

**No `(rule, cutoff)` pair survives Bonferroni under both tie brackets
simultaneously.** `union@5%` clears correction under the optimistic bracket
only (p=0.0036); the identical statistic under the pessimistic bracket is
nowhere close (p=0.9973). This is the same bracket-flip pattern DD-192's
own Phase 2B result showed for three of its four pairs — a tie-granularity
artifact, not a real effect, by the same reasoning already established
there. **Headline: no tie-robust `Delta` signal.** This reproduces Phase
2B's headline at the promotion/demotion decomposition, not merely fails to
contradict it.

**The pooled contingency counts (pessimistic membership, real data, no
permutation) are the descriptive layer and stand regardless of the
significance test above:**

| rule @ cutoff | active promoted | active demoted | decoy promoted | decoy demoted |
|---|---|---|---|---|
| max @1% | 6 | 10 | 51 | 47 |
| max @5% | 16 | 16 | 264 | 264 |
| union @1% | 1 | 8 | 68 | 61 |
| union @5% | 16 | 25 | 283 | 274 |

**Reading this against the guards fixed above, before any number
existed.** This is the null-`Delta` case described there, and it holds:
promotion/demotion churn is real and large in absolute terms — matching
Phase 2A's already-recorded feature-union growth and pose-diversity
findings — but it is not tie-robustly asymmetric between actives and
decoys. If anything, the raw (unweighted, non-rate) counts point the wrong
way at three of four cutoffs: actives are net *demoted* more than promoted
at `max@1%` (net -4), `union@1%` (net -7) and `union@5%` (net -9), while
decoys net *gain* membership at the identical cutoffs (+4, +7, +9
respectively) — an exact mirror-image, as the fixed population size at
each cutoff requires. Only `max@5%` is flat for both classes (net 0/0).
None of these raw-count differences are large relative to the rate-based
permutation null (which is why `Delta` itself stays inside the band at
every pair but `union@5%`'s tie-fragile one) — reported here as the
mechanistic picture the diagnostic exists to supply, not as a second,
uncorrected significance claim riding on the same data.

**What this adds to Phase 2B, stated precisely.** Phase 2A already showed
the ensemble is diverse and the feature union grows substantially. Phase
2B showed the net pooled recovery gain from that diversity is not
tie-robustly distinguishable from chance. This diagnostic shows *why* in
mechanistic terms: the churn Phase 2A documented moves large numbers of
compounds in and out of the top-cutoff% slots (up to 283+274=557 decoy
moves at `union@5%` alone), but that churn is close to symmetric between
actives and decoys, and where it is not perfectly symmetric, it leans
slightly toward *net cost* to actives rather than net benefit, at three of
four measurements. **This does not reverse Phase 2B — Phase 2B remains
the primary result.** It is a mechanistic explanation consistent with, and
slightly sharper than, "no signal": the ensemble's real geometric
diversity does not translate into a bias that favors actives, and the
weak directional lean visible in raw counts, where present, runs against
the multi-pose hypothesis rather than for it.

**Per the standing limit already stated above, and DD-193's before it**:
this diagnostic will not be followed by a fifth attempt at the multi-pose
question. Two independent decompositions of the same underlying result
(DD-193's residue-level coarsening, this promotion/demotion diagnostic)
both return null. Full per-target data:
`validation_b_dd194_output/dd194_promotion_demotion.json`.

### Closing synthesis — the coherent story, and the claim it does and does not license

Read together, Phase 2B and this diagnostic tell a coherent story that is
worth stating once, precisely, so it does not have to be reconstructed
from two separate result blocks later:

> Additional poses contain substantial structural and interaction
> diversity (Phase 2A), but that diversity is not preferentially
> associated with active compounds in this benchmark, and therefore does
> not improve compound-level enrichment under the aggregation strategies
> tested (Phase 2B), nor does it preferentially promote actives into the
> top-ranked slots when the two most common failure modes — noise and tie
> sensitivity — are controlled for (this diagnostic).

**What this licenses for the manuscript, stated narrowly and deliberately
— this is the sentence to reuse, not a paraphrase of it:**

> In this DEKOIS benchmark and under the evaluated aggregation schemes,
> additional Vina poses did not provide tie-robust improvement in
> active-compound retrieval and showed no statistically robust
> preferential promotion of actives.

**What it does not license: a claim that multi-pose analysis is
generally harmful, or harmful at all.** The 3-of-4 adverse-direction lean
in the raw contingency counts is real and reported above, but it is
explicitly *not* tie-robust — `Delta` itself stays inside the permutation
band at every pair except the tie-fragile `union@5%`. It is descriptive,
mechanistic evidence for *why* Phase 2B came back flat, not a second,
independent negative finding about multi-pose analysis in general. Writing
"multi-pose hurts screening" would overclaim past what a non-significant,
direction-only observation supports — the correct, defensible claim is the
absence of benefit, not the presence of harm.

### The full record of what closes this line

Validation B's multi-pose hypothesis has now been tested at every level
this project committed to trying, and no further level is proposed:

1. representative-pose selection vs. multi-pose (DD-134/DD-192's B0=B1
   finding);
2. feature-level aggregation, `max`/`union` (DD-192 Phase 2B);
3. residue-level aggregation (DD-193's ablation);
4. pose-diversity adequacy, the validity gate before any of the above
   could be trusted (DD-192 Phase 2A);
5. the label-permutation null, distinguishing signal from order-statistic
   noise (DD-192/193/194, shared machinery);
6. tie-robustness across a pessimistic/optimistic bracket (DD-192/193/194,
   shared machinery);
7. the active/decoy promotion-demotion mechanism (this DD).

Every one of the seven returned null or tie-fragile-only. **No fifth — no
further — attempt at this question follows this diagnostic.** GNINA
rescoring remains the named prerequisite (DD-193) for ever answering the
multi-pose question differently on this corpus, not a reason to keep
testing aggregation rules on Vina-only data.

**Status.** `[IMPLEMENTED]`. Diagnostic executed exactly as pre-registered.
No tie-robust `Delta` signal — reproduces Phase 2B's headline at this
decomposition. Raw contingency counts recorded above as the mechanistic
explanation; where asymmetric, they lean against the multi-pose hypothesis,
not toward it, but do not by themselves support a "multi-pose is harmful"
claim. Phase 2B/2C remain the primary, unreversed result of Validation B.
The manuscript-safe framing above is the closing statement for this line
of investigation.

---

## DD-195 — [IMPLEMENTED] GNINA rescoring implementation for Validation D (D1/D3 CNN arms)

**Found by** DD-193's closing paragraph naming GNINA rescoring as "the
concrete prerequisite" for the multi-pose question, and `docs/BENCHMARK_DESIGN.md`
§4.3 leaving the rescoring implementation as an explicit open question ("an
implementation decision to be made and recorded — not assumed to work").
This DD makes that decision, backed by real commands run against the real
frozen campaign data and the real (unmodified) `GninaEngineAdapter`/`gnina_parser.py`
ingestion path — not by inspecting `--help` and guessing.

### What D1/D3 actually need rescored — verified against the real frozen dataset, not assumed

§4.2 requires "one dataset, one set of poses." Checking what D0/D2 (the
existing Experiment B arms) actually rank against, in `screen_out/interactions.csv`
and `screen_out/retention_detail.csv` (real cox2 data, all 401 compounds):
every single compound's `pose` column is `1`. D0/D2 never used the 9-pose
ensemble (`screen_out_multipose/`, Validation B's separate dataset) — the
benchmark arms rank pose 1 only (Vina's own top-scored mode per compound).

**This means D1/D3 need a CNN score for exactly one pose per compound —
the same pose 1 D0/D2 already rank — not all 9 poses.** Scale: 21 targets
x ~401 compounds (mdm2 has 400) = **8,420 compounds, 8,420 rescoring calls**,
not 8,420 x 9. This is the load-bearing fact that keeps D1 comparable to D0
and D3 comparable to D2 — rescoring any other pose (e.g. GNINA's own
best-CNN-scored pose from the ensemble) would silently turn D1/D3 into a
different experiment (CNN-driven pose *selection*, not CNN-driven pose
*scoring*) that confounds two things §4.3 requires kept separate.

### The verified command

Empirically run against real cox2 receptor/pose data (this repo's own
Meeko-prepared receptor PDBQT, `compound zinc06099489`'s real pose 1 from
`poses/0000/`), using the CPU-only GNINA v1.1 binary already verified
working in this project (`gnina_runner.py`'s EV-RUN-009):

```
gnina --receptor <target>.pdbqt --ligand <compound>_pose1.pdbqt \
      --score_only --cnn_scoring rescore --cnn <PINNED_MODEL> \
      --cpu <N> -o <compound>_out.pdbqt
```

Verified facts, not assumptions:

1. **`--score_only` refuses multi-MODEL PDBQT input** ("Unexpected
   multi-MODEL input. Use vina_split first?") — including a *single*
   MODEL/ENDMDL-wrapped block. The input must have MODEL/ENDMDL stripped
   (a one-line filter over the frozen `_out.pdbqt`'s pose-1 block; the
   frozen file itself is never touched, only read).
2. **No search-space box is required or accepted for `--score_only`** —
   confirmed by omitting `--center_x/y/z`/`--size_x/y/z` entirely and
   getting a real score, not an error.
3. **Atom coordinates are unchanged in the output** — verified
   coordinate-for-coordinate identical between input pose and
   `--score_only` output. This is the empirical confirmation that
   `--score_only` (unlike `--minimize`, which must NOT be used here)
   really does satisfy "rescoring changes no geometry" (§4.3).
4. **Output is genuinely GNINA-scored, not a silent Vina fallback**: real
   output carries `REMARK minimizedAffinity -6.33110666`, `REMARK CNNscore
   0.772198617`, `REMARK CNNaffinity 5.78116465` — the exact three-term
   grammar `gnina_parser.py`'s docstring documents from its own prior real
   fixture run.
5. **The existing, unmodified ingestion path reads it with zero package
   changes** — confirmed by calling the real `dock2md.gnina_parser.scan_gnina_scores`
   (the same function `GninaEngineAdapter.scan_scores` calls) directly on
   the real rescored output file: it returns a correct `DockingScoreRecord`
   with `score.name='CNNscore'`, `score.value=0.772198617`,
   `direction=HIGHER_IS_BETTER`, and both other terms preserved in
   `raw_scores`. `identify_gnina_file` uses filename identity exactly like
   Vina/Smina, so output files must be named `<compound>_out.pdbqt`.
6. **Deterministic on CPU** — identical `CNNscore`/`CNNaffinity` across
   `--cpu 1` and `--cpu 8` reruns of the same pose. GPU determinism is
   unverified here (no GPU on this machine) and should be spot-checked on
   the VM with a repeated single-compound run before the batch.
7. **`--score_only` measured cost: ~4.1s/compound on this machine's CPU
   (single L4-less core budget)** → 8,420 compounds extrapolates to ~9.6h
   single-threaded CPU-only. This is the number that justifies the GPU
   VM; the real GPU throughput must be measured on the VM itself, not
   assumed from this CPU number.

### Which GNINA score(s) — resolved against `docking_engine_adapter.py`, not assumed

`GninaEngineAdapter`'s default `primary_score` and the CLI's own
`--gnina-score` default are both `cnnscore` — matching GNINA's own
documented default pose-ordering behavior. **`CNNscore` is therefore the
D1/D3 ranking input.** `minimizedAffinity` and `CNNaffinity` are captured
automatically in every rescored file's REMARK lines regardless (the parser
always extracts all three into `raw_scores`) — no separate decision is
needed to "preserve" them; they come along for free and are available for
audit/sensitivity checks without a second rescoring pass.

### Output location — new directory, frozen inputs untouched

Per this campaign's own established discipline (`rescreen_multipose.py`:
"Writes ONLY into `<target>/screen_out_multipose/` — never touches
`screen_out/`"), the rescoring pass:

- **Reads** `<target>/poses/0000/<idx>_<id>/<id>_out.pdbqt` (pose 1 only,
  MODEL/ENDMDL-stripped in a temp copy) — never modifies it.
- **Writes** `<target>/gnina_rescore_pose1/<idx>_<id>/<id>_out.pdbqt` — a
  new sibling directory, mirroring the existing subdirectory layout
  exactly for 1:1 auditability against `poses/0000/`.
- **Never touches** `poses/`, `screen_out/`, `screen_out_multipose/`, or
  any other existing campaign directory.
- Fed into D1/D3 via `dock2md screen --receptor <target>.pdb --docking
  <target>/gnina_rescore_pose1 --engine gnina --gnina-score cnnscore
  --reference-id reflig --reference-pose 1 ...` — the same shape as the
  existing `rescreen_multipose.py`/`campaign.py` invocations, just a new
  `--docking` directory and `--engine gnina`. **No package code changes
  required or proposed** — confirmed by item 5 above.

### Execution shape — external script, mirrors existing precedent exactly

An external, resumable, `.done`-marker-driven Python script
(`gnina_rescore_pose1.py`), sibling to `rescreen_multipose.py` and
`campaign.py` in `campaign/DEKOIS/`, per-target:

1. Strip MODEL/ENDMDL from each compound's pose-1 block (read-only against
   `poses/0000/`).
2. Invoke the verified `gnina --score_only --cnn_scoring rescore` command
   above via subprocess, real binary, real GPU on the VM.
3. Write the GNINA-format output to `gnina_rescore_pose1/`.
4. Record wall-clock cost, same pattern as `rescreen_multipose_cost.json`.

This sidesteps the infrastructure freeze (CLAUDE.md §5) entirely — no
`simulation_engine.py`/`mdp_generator.py`/dispatch/scheduler file is
touched, no `dock2md` package file is touched. It is a new, standalone
script consuming existing, frozen, read-only inputs and an existing,
unmodified ingestion path.

### Two open questions — resolved by a pre-registered VM dry-run procedure, not by this DD alone

Both need real VM evidence this machine cannot produce (no GPU). The
selection rule for each is fixed **here, in writing, before the dry run
runs** — exactly the pre-registration discipline DD-192/193/194 already
apply — specifically so that neither choice can later be justified by
"it happened to score better on the validation compounds," which would
contaminate D before it starts. **Owner's explicit instruction, recorded
verbatim as the constraint on both selections below: choose by which
binary/model loads, uses the GPU, runs deterministically, and fits
memory/runtime — never by which one produces better enrichment or
ranking on any compound in the corpus.**

1. **Which GNINA binary/version.** Three candidates exist locally:
   `gnina.v1.1` (CPU-verified working, older), `gnina.1.3.2`, and
   `gnina.cuda12.8.static` (GPU-intended, untested anywhere in this
   project so far). **VM procedure:** `nvidia-smi` to confirm the L4 is
   visible, then a one-compound `--score_only` smoke test with each of
   the three binaries in turn, checking (a) does it load without a
   missing-library error, (b) does `nvidia-smi` show real GPU utilization
   during the call (not silent CPU fallback), (c) wall-clock time, (d)
   output correctness (same three REMARK terms, same ingestion check as
   item 5 above). **Do not assume the newest binary is automatically
   best** — freeze whichever binary is the first, in the order listed
   above, to pass all four checks; if more than one passes, prefer the
   fastest with confirmed GPU utilization.
2. **Which `--cnn` model to pin.** GNINA ships several
   (`crossdock_default2018[_1..4]`, `general_default2018[_1..4]`,
   `dense[_1..4]`, `default2017`), including ensemble variants
   (`PREFIX_ensemble`), and GNINA's own documented default ensemble
   composition has changed across GNINA generations — the binary's bare
   `--cnn`-omitted default cannot be trusted without checking which
   generation's default the frozen binary actually ships. This is exactly
   the kind of "changing this makes a new dataset" parameter `campaign.py`
   already freezes explicitly for Vina (`ENGINE`, `EMBED_SEED`,
   `BOX_PADDING`). **VM procedure, on the frozen binary from step 1:** run
   the same one-compound smoke test across a small set of candidate `--cnn`
   values (the frozen binary's own default/no-flag case, plus 2-3 named
   alternatives), comparing only load success, GPU utilization, per-compound
   runtime, determinism (repeat once, diff scores), and memory footprint at
   the batch's expected concurrency. **Default preference, absent a concrete
   blocker (fails to load, non-deterministic, excessive runtime/memory):
   the frozen binary's own default ensemble** — GNINA's stated design intent
   for that default is balancing pose-prediction performance and runtime,
   and `--cnn_scoring rescore` (already pinned above) is GNINA's own
   least-computationally-expensive CNN mode, so deviating from the
   binary's default model needs a concrete operational reason, not a
   preference.

**Stop condition, explicit:** after this dry-run procedure completes, report
binary+model+the four measured properties for each candidate back to the
owner and freeze the choice in this DD's text. **Do not proceed to the
8,420-compound batch** on that report alone — the batch runs only after
this DD is re-confirmed with the frozen binary/model recorded, exactly
as the owner instructed.

### Result — binary, concurrency, and CNN model frozen, on real GPU evidence

Executed on a GCP `g2-standard-16` VM (NVIDIA L4, 23GB VRAM, driver
610.57.04) against the real cox2 receptor and 10 real frozen poses from
`poses/0000/`. Binary selection used a single-compound smoke test (load,
GPU utilization via continuous 200ms `nvidia-smi` sampling, determinism)
followed by a full concurrency sweep (C=1,2,4,8,12, extended to 16,20 for
the two survivors) measuring throughput, peak GPU/CPU utilization, peak
VRAM, and failures — never CNN scores.

**Single-compound smoke test**, all three binaries, 10/10 success, genuine
GPU execution confirmed (nonzero utilization/memory samples during the
call, not just clean library loading), fully deterministic across reruns:

| Binary | Real version | Runtime/compound (C=1) | Peak VRAM (C=1) |
|---|---|---|---|
| `gnina.v1.1` | v1.1, Dec 2023 | 0.82s | 2.8GB |
| `gnina.1.3.2` | v1.3.2, Jul 2025 | 1.6s | 300MB |
| `gnina.cuda12.8.static` | **v1.3.3**, Jun 2026 | 1.6s | 300MB |

**Concurrency sweep result — the decisive evidence.** v1.1's per-process
speed advantage does not survive concurrency: it hits a hard VRAM wall
(23GB card) with real failures at C=8 (3/160) and catastrophic failure
(223/240, 93%) at C=12. Its genuinely stable ceiling is **C=4, 3.13
compounds/s, 0 failures**. `gnina.1.3.2` and `gnina.cuda12.8.static`
track each other almost exactly at every concurrency level (same VRAM,
same throughput within noise) and never failed once across the entire
C=1→20 sweep. Both plateau at **C=16** (GPU utilization saturates at
95-98%; C=20 shows a small regression, confirming the plateau rather than
an artifact of an undersized sweep):

| Binary | Max stable throughput | At C | GPU util | CPU busy | VRAM | Failures, full sweep |
|---|---|---|---|---|---|---|
| `gnina.v1.1` | 3.13 c/s | 4 | 99% | 22% | 11.3GB | 0 through C=4; real OOM failures from C=8 |
| `gnina.1.3.2` | 3.75 c/s | 16 | 97% | 79% | 4.9GB | 0 across C=1→20 |
| `gnina.cuda12.8.static` | 3.81 c/s | 16 | 95% | 80% | 4.9GB | 0 across C=1→20 |

**Binary frozen: `gnina.cuda12.8.static` (real version v1.3.3, built Jun
2026), at concurrency 16.** Selected by the owner on operational grounds
alone (max stable throughput, zero observed failures, newest tested
build) — no CNN score or enrichment number entered this decision at any
point, consistent with the pre-registered rule above.

**CNN model: the frozen binary's own default (no `--cnn` override).**
`--cnn` flag enumeration on this binary lists more variants than v1.1
shipped (`all_default_to_default_1_3_{1,2,3}`,
`crossdock_default2018[_1..4]`, etc.), confirming the default composition
differs by GNINA generation exactly as the owner anticipated. The default
was already exercised extensively by the concurrency sweep above (400+
calls at the final concurrency levels alone, 0 failures, fully
deterministic). A one-off comparison against a named single model
(`crossdock_default2018`) confirmed the default behaves as a distinct
(likely ensemble) configuration — different score, same load success, no
blocker — with no concrete reason (failure to load, nondeterminism,
excessive cost) to deviate from the binary's own default, so per the
pre-registered default-preference rule it is frozen as-is: **no `--cnn`
flag in the production command.**

**Frozen production command, batch-ready:**

```
gnina --receptor <target>.pdbqt --ligand <compound>_pose1_bare.pdbqt \
      --score_only --cnn_scoring rescore \
      -o <target>/gnina_rescore_pose1/<idx>_<id>/<id>_out.pdbqt
```

run at up to 16 concurrent processes per target, using
`gnina.cuda12.8.static` with the CUDA-12 runtime stack assembled via pip
wheels documented above (LD_LIBRARY_PATH pointing at the venv's
`nvidia/{cudnn,cuda_runtime,cublas,cufft,cusparse,cusolver,nvtx}/lib`
directories; `nvidia-nvtx-cu12` pinned to `12.4.127`, not latest, because
the current release dropped the legacy `libnvToolsExt.so.1` SONAME this
binary needs).

### Production batch result — 8,420 compounds, 21 targets

Executed with the frozen command above, `gnina.cuda12.8.static` at
concurrency 16, on the GCP L4 VM. Real, resumable, per-target driver
(`gnina_production_rescore.py`), `.done`-marker discipline, state tracked
in JSON.

**8,088 of 8,420 compounds (96.1%) successfully rescored. 332 failed
(3.9%), and every one of those 332 fails identically**: `"CG0" is not a
valid AutoDock type` — GNINA's parser rejects a custom PDBQT atom type
present in the frozen Vina pose files themselves. Confirmed empirically,
not assumed:

- The `CG0`/sibling-type atoms exist in the real, frozen `poses/0000/`
  source files (checked directly), not introduced by this DD's pose-1
  extraction step.
- Present in **every one of the 21 targets**, range 2 (hmgr) to 33 (mdm2)
  per target — a corpus-wide property, not one target's anomaly.
- Root cause: a Meeko macrocycle "glue atom" typing convention (used for
  ring-closure bookkeeping in flexible macrocycle docking) that Vina/Smina
  tolerated at docking time but GNINA's stricter AutoDock-family parser
  does not accept at rescoring time.
- **Not remapped or patched.** The owner's explicit instruction: doing so
  would modify the input population and could distort CNN scores,
  compromising the clean D1/D3 comparison. The 332 are recorded as a real,
  separate gap — possibly related to the pre-existing
  `worktree-dd-meeko-macrocycle-glue-parse` branch — not silently excluded
  and not folded into this DD's own scope.
- Every successful output verified against the real, unmodified
  `dock2md.gnina_parser.scan_gnina_scores` (5 samples across different
  targets in the dry run; the full 8,088 were checksummed post-run).

**Archival.** All 8,420 output files (8,088 real + 332 empty failure
stubs GNINA itself leaves behind) checksummed (`sha256sum`), transferred
off the VM as a single tarball (not per-file `scp` — measured too slow
for thousands of small files), and extracted into
`<target>/gnina_rescore_pose1/` for all 21 targets on the source
machine's persistent disk. `poses/0000/`, `screen_out/`, and
`screen_out_multipose/` were not touched. VM stopped (not deleted)
afterward; both disks intact.

### Scope and constraints

Read-only against `poses/0000/`, `screen_out/`, `screen_out_multipose/`,
and every other existing campaign artifact. No redocking. No change to
`gnina_runner.py`, `docking_engine_adapter.py`, `gnina_parser.py`, or any
other package file — verified unnecessary, not merely unattempted. No
change to D0-D3 arm definitions, the primary endpoint, or the rank-based
blend discipline (§4.1, §4.4, §4.5 unchanged). Does not execute beyond a
tiny (one-target, ~10-compound) dry run until the user confirms the two
open questions above and signs off on this DD — consistent with the
DD-192/193/194 pre-registration discipline already established for this
benchmark.

---

## DD-196 — [CLOSED — resolved by DD-199] Fix `AtomMapper`'s reconstruction failure on structurally challenging ligands

> **Status corrected 2026-09-04.** The marker above read `[PROPOSED]`.
> A candidate direction was selected and shipped by DD-199. The body
> below is preserved exactly as written and predates that selection —
> see the reconciliation amendment at the end of this entry.

**Found by** DN-010's own promotion rule: DN-010 documented one instance
of `AtomMapper` (`chemistry.py`) failing all three of its correspondence
strategies on `pygl-out`'s cognate ligand during the GNINA Step-0
redocking companion to DD-195, and stated explicitly that "if a second,
independently-discovered ligand hits the same three-strategy `AtomMapper`
failure... that is grounds to promote this from a documented
single-instance limitation to a DD proposing an actual fix." That second
occurrence has now happened, in a different pipeline stage, on a
different compound: `ZINC23172771` in `erbb2`, during the real `screen`
pass that produced DD-195's D1/D3-ready dataset.

**Status: proposal only. No fix implemented. `AtomMapper` unmodified.
No failed compound rerun. The 8,087-compound D1/D3 dataset (frozen
separately, checksummed, see `gnina_screen_all_FROZEN_manifest.json` /
`gnina_screen_all_checksums.sha256`) stands exactly as generated,
`ZINC23172771` excluded, not patched in.**

### The two documented occurrences

| | `pygl-out` (DN-010) | `erbb2` / `ZINC23172771` (this DD) |
|---|---|---|
| Pipeline stage | Step-0 redocking RMSD reconstruction | `screen`'s interaction reconstruction (D1/D3 dataset build) |
| Input | Freshly-docked GNINA pose (real docking search) | `--score_only`-rescored pose (geometry unchanged from frozen Vina pose) |
| Failure | All three correspondence strategies fail; `MissingHeavyAtomError` | Identical: `"Missing docking heavy atoms"` at the `reconstruction` stage |
| Independent confirmation the geometry itself is valid | Yes — `AssignBondOrdersFromTemplate` + symmetry-aware RMSD, 1.217 Å, under gate | Not yet attempted for this compound |
| Ligand property implicated | 9 rotatable bonds, real local symmetry (two equivalent trimethylphenyl rings) | Not yet characterized — see "What this DD does not yet know" |

Two independent compounds, two different pipeline entry points into the
same code (`AtomMapper.map()`), the same three-strategy failure sequence
(name → positional → graph-isomorphism, all three exhausted before
raising). That repetition, not either instance alone, is what DN-010's
own promotion rule was written to catch.

### What this DD does not yet know

DN-010 characterized `pygl-out`'s ligand in detail (heavy-atom count
verified both sides, rotatable-bond count, explicit local symmetry, an
independent RMSD). **`ZINC23172771` has not been given the same
treatment.** Before any fix is designed, this DD's first real content
gap is: does `ZINC23172771` share `pygl-out`'s combination of high
flexibility and local symmetry, or is this a structurally distinct
failure mode that happens to hit the same three strategies for a
different underlying reason? Answering that is prerequisite work, not
yet done, and matters directly to whether one fix addresses both cases
or two separate fixes are needed.

Also unknown: **true prevalence across the full dataset.** Two instances
are known because they were noticed — `pygl-out` from a 21-target
redocking companion, `ZINC23172771` from an 8,087-compound screen pass
that was not specifically audited for this failure class beyond noting
the row-count discrepancy. A systematic count (grep every target's
`gnina_screen_out.log` for `"Missing docking heavy atoms"`) has not been
run. Two known instances almost certainly does not mean exactly two.

### Candidate fix directions — sketched, not chosen, not implemented

None of the following is proposed as *the* fix. They are recorded so the
next session doesn't start from zero, and so a real decision — not a
default — picks one.

1. **A fourth, more permissive graph-matching pass.** The current graph
   fallback requires an exact bijection between the docked pose's
   RDKit-perceived bond graph and the reference ligand's known bonds. A
   looser match (e.g. tolerating a small number of unmatched atoms, or
   retrying `rdDetermineBonds` with different distance thresholds before
   giving up) might resolve cases where the raw docked geometry is just
   distorted enough to trip strict isomorphism. Risk: silently accepting
   a wrong mapping is worse than failing loudly — `AtomMapper`'s own
   docstring is explicit that this is deliberate, not an oversight, so
   loosening it needs real justification, not just "the current version
   fails here."
2. **Use Meeko's own atom-correspondence metadata directly**, instead of
   re-deriving correspondence from scratch. Real PDBQT files written by
   `mk_prepare_ligand.py` carry a `REMARK SMILES IDX` line that in
   principle encodes an exact atom-index correspondence back to the
   ligand's canonical SMILES. **Explored during this DD's own diagnostic
   work and found non-trivial**: the index values in that REMARK line
   did not resolve cleanly against a naive "position in the canonical
   SMILES atom order" interpretation (values exceeded the heavy-atom
   count), and the semantics were not reverse-engineered successfully
   in the time spent. If this is pursued, understanding Meeko's actual
   indexing convention — not guessing at it — is the prerequisite, and
   that investigation was explicitly abandoned in favor of the geometry-
   based `AssignBondOrdersFromTemplate` approach for DN-010's diagnostic
   RMSD, which does work but was applied by hand, once, outside the real
   pipeline.
3. **Accept and flag a lower-confidence reconstruction** rather than
   failing outright, when name and positional matching both fail but a
   partial (not full) graph match is available — e.g. reconstruct the
   atoms that do match, flag the compound's row as `partial_reconstruction`
   in the output, and let downstream analysis decide whether to include
   or exclude it, rather than the current binary success/`MissingHeavyAtomError`.
   This changes the schema (a new status column) and needs its own design
   pass on what "downstream analysis" is supposed to do with a partial
   row — not a small change.
4. **Do nothing programmatic; document and exclude.** Keep `AtomMapper`
   exactly as-is, and instead invest in the survey from "What this DD
   does not yet know" above — if the true prevalence is very low (a
   handful of compounds out of thousands) and concentrated in
   structurally unusual outliers, documenting and excluding may be the
   right cost/benefit call rather than adding matching-strategy
   complexity for a small number of cases.

### Prevalence survey — resolves the open question above, real numbers not estimates

The "true prevalence across the full dataset" gap this DD opened with has
been closed by a read-only survey of every real `gnina_screen_out.log`
across all 21 targets (no reruns, no code changes): grepped for the
failure signature and any variant.

**Result: exactly one occurrence in the 8,088-compound-attempt D1/D3
screen dataset — `ZINC23172771` in `erbb2` — and no other target shows
it.** Reported by population, not pooled, because the two known
instances come from different populations with different denominators:

| Population | Occurrences | Rate |
|---|---|---|
| D1/D3 screen dataset (8,088 attempted, library compounds, 21 targets) | 1 (`erbb2`/`ZINC23172771`) | 1/8,088 ≈ 0.012% |
| Step-0 redocking companion (21 cognate crystal ligands, DN-010) | 1 (`pygl-out`) | 1/21 ≈ 4.8% |

The failure signature is identical in both — same exception
(`MissingHeavyAtomError`), same `stage='reconstruction'`, same message
format — confirming one defect class, not two coincidentally similar
ones, even though prevalence differs sharply between the two populations.

One unrelated anomaly was found and ruled out during the same survey:
`vegfr1`'s log carries a benign PLIP-internal `RuntimeWarning: invalid
value encountered in arccos` (a floating-point domain edge case in an
interaction-angle calculation, `plip/basic/supplemental.py:116`) that
caused no exclusion — `vegfr1` built all 380 fingerprints cleanly.
Different code path (PLIP geometry, not `AtomMapper`), unrelated to this
DD.

**Owner's assessment on this evidence: DD-196 is worth recording as a
real edge-case defect, but the prevalence survey shows it is not
currently a material threat to the validity of the 8,087-compound D1/D3
analysis.** One compound out of 8,088 attempted is excluded for a
diagnosed, understood reason, not an unknown one, and the rest of the
dataset's integrity is unaffected. This does not close the DD or rule
out fixing it later — it settles the "how urgent is this" question
against the survey's real numbers rather than the two-instance alarm
that motivated opening it, and shifts candidate direction 4 (document
and exclude) from merely plausible to evidence-backed as the currently
justified choice, without formally selecting it over the others above.

### Scope and constraints

`chemistry.py`/`AtomMapper` is not modified by this DD. No compound is
rerun or reclassified. DD-195's frozen 8,087-compound dataset (`gnina_
screen_all_FROZEN_manifest.json`, `gnina_screen_all_checksums.sha256`)
is unaffected and stands as generated — `ZINC23172771` stays excluded
in that dataset regardless of what this DD eventually decides. This DD
does not authorize implementation; it exists to make the recurrence
and the candidate directions explicit and reviewable before anyone
picks one.

Related: DN-010 (the first documented occurrence and the promotion rule
this DD exists because of), DD-195 (the rescoring campaign whose D1/D3
dataset surfaced the second occurrence), DD-152 (`AssignBondOrdersFromTemplate`,
the tool DN-010's independent diagnostic reused and that candidate
direction 2 above references).

### DD-196 amendment (2026-08-27) — `ZINC23172771` characterized; closes the "what this DD does not yet know" gap with a corrected answer

A standalone investigation document (outside this ledger, not a DD/DN)
attempted the characterization this DD's original text flagged as
missing, and reported that `ZINC23172771`'s reference SDF has "~58 heavy
atoms" against a "~30 heavy atom" docked pose — proposing, on that basis,
that the reference and the docked pose might describe two different
molecules (a correspondence defect distinct from `pygl-out`'s). That
count was independently re-derived from the frozen files themselves and
is **wrong**, not merely unconfirmed:

- `erbb2/ligands/ZINC23172771.sdf`'s V2000 header reads `62 64` atoms
  total; the first 31 atom lines are heavy atoms, the remaining 31 are
  explicit hydrogens. Tallied by element: **C23 N4 O3 S1 = 31 heavy
  atoms.** (The "~58" figure appears to have counted the 62-atom total
  as if it were a heavy-atom count.)
- `erbb2/poses_clean/ZINC23172771.pdbqt` is a 9-model multi-pose file.
  The "~30" figure appears to have come from grepping `ATOM`/`HETATM`
  lines across all 9 overlaid models rather than isolating one. Model 1
  alone carries its own canonical SMILES in a `REMARK SMILES` line —
  `CC[NH+](CC)[C@@H](CNC(=O)CCNC1=NS(=O)(=O)c2ccccc21)Cc1ccccc1` — which
  parses to the same composition, **C23 N4 O3 S1 = 31 heavy atoms**,
  exactly matching the reference.
- The frozen failure log (`erbb2/gnina_screen_out.log`) lists 31 named
  reference atoms as unmatched (`Missing docking heavy atoms: C1...C31`
  etc.), consistent with 31 = 31, not a count mismatch.

**Corrected answer to this DD's open question:** `ZINC23172771` shares
`pygl-out`'s exact defect profile — duplicate, unnumbered `C`/`N`/`O`
atom names defeating name-match, followed by graph-isomorphism
exhaustion — with matching heavy-atom counts on both sides. It is **not**
evidence of a reference↔pose molecular-identity mismatch. That broader
correspondence-guard question (whether `AtomMapper` should ever
independently sanity-check that a reference and a pose describe the same
molecule, for cases not yet observed) remains open in principle, but is
not established by this compound and must not be cited as if it were.

Separately, re-examining `pygl-out`'s companion Vina redocking run
(same log directory, same 37-heavy-atom reference) found that the
*identical chemotype* graph-matches successfully from Vina's pose
geometry (RMSD 1.56 Å, PASS) while failing from GNINA's pose geometry.
Since it is the same ligand either way, local symmetry / search-budget
exhaustion alone does not fully explain the GNINA-side failure — one
plausible mechanism is that `ConnectivityMatcher.perceive_adjacency`
(pure interatomic-distance bond perception via RDKit
`rdDetermineBonds.DetermineConnectivity`, no chemistry priors) perceives
a slightly different bond graph from GNINA's specific coordinates, and
because the graph fallback demands an *exact* full isomorphism with zero
tolerance for a single wrong or missing edge, one perception error is
enough to fail the whole match. This does not change the "not currently
material" prevalence assessment above, but it does bear on candidate
direction 1: a permissive/partial graph-matching pass is more clearly
relevant to *both* documented occurrences than this DD's original text
credited, since it targets a mechanism (isomorphism brittleness) common
to both, rather than being a fix aimed at `pygl-out`'s symmetry alone.

This amendment changes no status: DD-196 remains `[PROPOSED]`,
`AtomMapper` remains unmodified, DD-195's frozen 8,087-compound dataset
is untouched. See DD-199 for a design-only elaboration of the permissive-
matching direction this amendment reopens as the more clearly relevant
candidate.

### DD-196 reconciliation (2026-09-04) — resolved by DD-199; this entry is closed

This entry's status marker was still `[PROPOSED]` eight days after the
work that resolves it merged. The marker has been corrected to
`[CLOSED — resolved by DD-199]`; nothing in the body above was rewritten
or removed. The original header line read, verbatim:

> `` ## DD-196 — [PROPOSED] Fix `AtomMapper`'s reconstruction failure on structurally challenging ligands ``

Verified against `origin/main` at `34117a4`, by reading the source rather
than the ledger.

**Why this closes.** DD-196's own scope paragraph states its purpose
exactly: it "does not authorize implementation; it exists to make the
recurrence and the candidate directions explicit and reviewable **before
anyone picks one**." A direction has now been picked, implemented,
reviewed and merged. The entry's job is done, and leaving it `[PROPOSED]`
invites a future session to re-open a question that has been answered.

**What was actually shipped, and by whom.** DD-199, branch
`fix/dd199-atommapper-permissive-matching`, PR #50, merged 2026-08-27,
merge commit `28fcf65` (implementation `53149c1` + review-driven Step 2
robustness fix `fb8fb6e`). `chemistry.py` grew 1,271 → 2,004 lines.

It implements **two** of this entry's four candidate directions, not one,
plus a guard neither of them proposed:

- **Step 1 = candidate direction 1.** Retry bond-graph perception at
  alternate distance thresholds, still demanding a *full exact*
  isomorphism (`chemistry.py:745`). This addresses direction 1's
  stated risk — "silently accepting a wrong mapping is worse than failing
  loudly" — by never loosening the isomorphism requirement itself, only
  the perception that feeds it.
- **Step 2 = candidate direction 3.** MCS-based partial matching,
  returned as `mapping_status="partial"` with its match fraction and
  unmatched-atom list, never silently promoted to `"complete"`, and
  reachable only through an opt-in `map_with_status()`
  (`chemistry.py:777`). Direction 3's open design question — "what is
  downstream analysis supposed to do with a partial row" — was answered
  by making the partial result impossible to consume by accident rather
  than by adding a status column to an existing schema.
- **An identity gate, proposed by neither direction** (`chemistry.py:710`).
  Before *either* permissive step is attempted, the reference and pose
  must agree on heavy-atom count, elemental composition, ring count and
  degree sequence, within a tolerance of exactly one mis-perceived edge.
  A pair that fails the gate is refused outright and reports the original
  name-match failure.

**Direction 4 was never selected, and this reconciliation does not
retroactively make it the loser of a contest it was not entered in.**
This entry's own prevalence survey shifted direction 4 ("document and
exclude") "from merely plausible to evidence-backed as the currently
justified choice, **without formally selecting it over the others**". The
later DD-196 amendment of 2026-08-27 then reopened direction 1 as "more
clearly relevant… since it targets a mechanism (isomorphism brittleness)
common to both" occurrences. DD-199 followed that reopening. The
prevalence finding (1/8,088 in the screen population, 1/21 in the
redocking companion) is unaffected by any of this and still stands as
measured.

**What remains open, named so it is not mistaken for closed:**

1. **`pygl-out` (DN-010, the first of this entry's two occurrences) is
   UNVERIFIED against the fix.** DD-199's own addendum records that the
   original GNINA pose no longer exists on disk, so only the *mechanism*
   was demonstrated, never confirmed against that specific case.
   `erbb2`/`ZINC23172771` — the second occurrence, the one this entry was
   promoted for — is confirmed fixed (`complete`, 31/31, deterministic).
   One of two documented occurrences is verified; the other cannot be,
   and no future session should read "DD-196 closed" as "both cases
   confirmed".
2. **The strict path has no identity check.** DD-199's identity gate
   guards only the permissive fallbacks. The broader question this
   entry's amendment flagged — whether `AtomMapper` should ever
   independently sanity-check that a reference and a pose describe the
   same molecule — remains open for strategies 1-3, exactly as that
   amendment left it. It was not established by `ZINC23172771` and must
   still not be cited as if it were.
3. **DD-199's own post-merge sequencing, steps 2-5, has not been run.**
   That is DD-199's to carry, not this entry's, and it is why DD-199's
   corrected marker is qualified rather than a bare `[IMPLEMENTED]`.

**What this reconciliation does not do.** It does not touch
`AtomMapper`, does not re-run any compound, and does not authorize any
change to DD-195's frozen 8,087-compound population — DD-199's addendum
is explicit that an engineering correction is not a scientific-population
correction, and closing this entry grants no exception to that.

---

## DD-197 — [IMPLEMENTED] Validation D evaluation methodology (D0-D3, N=21) — design only, extends principles, does not inherit Experiment A/B's frozen scope

**Note 2026-11-07:** gate 6 (reference resolution <= 2.8 A) is not implemented in `apply_target_gates` (`benchmark/validation_d/evaluate_enrichment_reference.py`, gates 1-5 only); whether it was applied by hand when targets were chosen is not recorded. This is a second deviation beside the one in the status note.

Status updated 2026-10-11: [PROPOSED] -> [IMPLEMENTED]. PR #195 (2026-09-24) landed Validation D D0-D4 (benchmark/validation_d/, configs cite DD-197); results in EV-BENCH-257/258/259, DD-355; PR #202. The body's 'design only, no rank executed' wording is historical. Executed with one deviation from the method stated here: the reference ligand was counted as an active (DD-355); the reference-excluded analysis is primary (EV-BENCH-258).

**Found by** discovering, while preparing to run D1/D3's actual enrichment
analysis, that `docs/BENCHMARK_EVALUATION_SPEC.md` and its execution
tooling (`benchmark/run_experiment_a.py`, `benchmark/evaluate_enrichment.py`)
govern only **Experiment A** (`g0`/`g1` Geometry ablation) and
**Experiment B** (`baseline`/`dock2md`, Vina-only) — both scoped to the
**3-target Phase-1 pilot**, frozen deliberately at that size (spec §0.1:
"Phase 1 deliberately stays at 3 targets... expanding a sample for the
purpose of crossing a significance threshold is sample-size chasing, and
it is rejected here"). Validation D (`BENCHMARK_DESIGN.md` §4, the design
DD-195 extends) runs on the 21-target `EXPANDED_CANDIDATE_POOL` and adds
two GNINA CNN arms — a scope the frozen spec's own contrast table (its
§2) does not list and was never written to cover.

**Explicit framing, at the owner's direction: this DD extends the
established *principles* (endpoint definitions, tie-bracket discipline,
validity gates, permutation methodology already used elsewhere in this
project) to a genuinely new, separately-defined 21-target/4-arm
methodology — it does not silently graft D0-D3 into the old N=3
Experiment A/B contrast structure, and does not claim continuity with
Phase 1's own frozen result.** Phase 1 (Experiment A/B) stays exactly as
frozen, its own N=3 scope, its own report, untouched by this DD.

**Status: design only. No `rank` command executed for real. No enrichment
number computed. This DD does not authorize execution — consistent with
`run_experiment_a.py`'s own built-in dry-run gate and the DD-192/193/194
pre-registration discipline already established in this project.**

### Two real prerequisite gaps, found and stated, not glossed over

1. **Experiment B (D0/D2's Vina-only ancestor) has never actually been
   run.** Only its configs exist (`benchmark/configs/experiment_b/
   baseline_docking_score.yaml`, `dock2md_production.yaml`). D1/D3
   extend an experiment whose own D0/D2 halves are unexecuted. This DD's
   methodology therefore covers all four arms freshly, not "D1/D3 added
   to an existing B result" — there is no existing B result to add to.
2. **Arm parity has a real, non-obvious consequence at 4 arms.** The
   frozen spec's own §3 requires the evaluated compound set to be
   identical across every arm of a running experiment: "a compound is
   evaluable only if every arm produced a finite ranking score for it...
   non-evaluable compounds are dropped from every arm simultaneously,
   never from one." DD-195's 332 macrocycle-parser exclusions and
   DD-196's 1 `AtomMapper` exclusion (`erbb2`/`ZINC23172771`) block D1/D3
   for those 333 compounds. **This means D0 and D2 must also drop those
   333 compounds for the D0-D3 comparison**, even though Vina scored them
   without incident — not because D0/D2 have a technical problem with
   them, but because a 4-arm comparison is only fair over the compounds
   every arm actually produced a score for. This is stated here, in
   writing, before any ranking is computed, so it cannot be discovered
   as a convenient post-hoc exclusion later.

### Endpoints — unchanged from the established principles

**Primary: BEDROC(α=20)**, one value per (target, arm), computed under
both tie policies (below). **Secondary, reported for every arm on every
target without exception: EF@1%, EF@5%, ROC-AUC** — EF@1% remains
non-authoritative at this library size (~400 compounds/target,
`~4 compounds` in the top 1%, per the frozen spec's own §1.1 reasoning,
which applies identically here since the library size is unchanged from
Phase 1).

### Contrasts — pre-registered, exactly two, matching `BENCHMARK_DESIGN.md` §4.1's own stated hypotheses

| Contrast | Question |
|---|---|
| **D2 vs D0** | Does the interaction-based (Dock2MD) ranking carry information beyond the raw Vina docking score? |
| **D3 vs D1** | Is that information already captured by a learned (CNN) scoring function, or does it add beyond GNINA's own score? |

**D1 vs D0 and D3 vs D2** (CNN scoring vs. Vina scoring, in isolation)
are useful and will be reported descriptively — per-target values, no
significance claim — but are **not** pre-registered contrasts and do not
enter the statistical procedure below. Adding them as tested hypotheses
after the fact would be exactly the kind of post-hoc contrast-selection
the pre-registration discipline exists to prevent; they were not named
as primary questions in `BENCHMARK_DESIGN.md` §4.1, so they do not become
primary questions here.

**One paired observation = one target** (spec §2, unchanged): N ≤ 21,
exact value set by §6.1 validity gates below, and the 333-compound arm-
parity exclusion is a per-compound matter, not a per-target one — it
does not by itself remove a target from N.

### Tie handling — characterise, then decide, per the spec's own §5.3 principle

Do not assume either the Experiment-A granularity-confound scenario or
the Experiment-B "probably fine" scenario applies. **Compute tie
diagnostics (distinct score count, tie-group fraction, largest tie group,
distinct values in top 5%) for all four arms, on every target, before
deciding whether the pessimistic/optimistic bracket is load-bearing
here.** D1/D3 introduce a new element the existing spec never
characterized — GNINA `CNNscore` is a high-precision float (essentially
untied in practice, per every real value observed so far in this
campaign's own data) — but `weighted_rank_sum` operates on **rank
positions**, which can produce real ties in aggregate rank when two
compounds' component ranks collide, regardless of how fine the underlying
scores are. This must be measured, not assumed either way.

**If ties are found to be non-trivial in any arm** (by the same
diagnostic thresholds the frozen spec already uses), the pessimistic
(decoys-first-within-tie) headline / optimistic (actives-first) bracket
applies, with the same decision rule: a contrast whose sign does not
survive both brackets is reported as **"not separable from
tie-breaking,"** not resolved in favor of either arm.

### Statistical procedure — two complementary tests, per the owner's explicit direction

Both are computed for each of the two pre-registered contrasts, on the
per-target BEDROC delta.

**1. Paired Wilcoxon signed-rank test.** At N up to 21, this is legitimate
under the frozen spec's own §0.1 rule (eligible at N ≥ 6) — unlike Phase
1's N=3, where it was explicitly prohibited. Two-sided, exact where
feasible, reported with its p-value and the actual N (after §6.1 gates,
which may be < 21).

**2. Permutation test**, mirroring the methodology already established
and validated in this project for Validation B (DD-192/193/194): activity
labels shuffled within each target's own population (fixed compound count
and active count per target, never across targets), `N_PERMS >= 10,000`,
a fixed and recorded seed distinct from every prior seed used in this
project (`20260825`, `20260826`, `20260827` are already claimed — the
next seed for this DD is chosen and recorded at execution time, not
guessed now), pooled across the 21 targets the same way DD-192 pools its
own statistic. This is the same style of robustness check DD-192-194
already validated on this exact codebase and corpus; reusing it here
gives Validation D two independently-motivated tests that must agree,
rather than resting on the Wilcoxon test alone.

**A contrast is reported as a real effect only if:**
- both the pessimistic and optimistic tie-bracket versions agree in sign
  (if tie diagnostics found brackets load-bearing at all), **and**
- both the Wilcoxon and permutation tests clear the corrected significance
  threshold below, **and**
- the direction is consistent between the two tests.

Any of these failing is reported honestly as a null or an equivocal
result — matching this project's own standing practice (DD-192's "no
tie-robust pairs," DD-194's "no tie-robust `Delta` signal," both reported
as clean negatives, not smoothed over).

**Multiple-comparison correction.** Two pre-registered contrasts (D2-D0,
D3-D1), each tested by two methods (Wilcoxon, permutation) — Bonferroni
applied across the **2 contrasts** (not across methods, which are
complementary checks of the same hypothesis, not separate hypotheses):
`alpha_corrected = 0.05 / 2 = 0.025`. This mirrors the frozen spec's own
choice not to correct across Experiment A and B (pre-registered as
separate questions) while still correcting within a family that shares
one underlying question — D2-D0 and D3-D1 are two instances of "does
Dock2MD's ranking add information," which is exactly the kind of family
DD-192's own family-wise correction was built for, and the frozen spec's
own no-correction-across-experiments reasoning does not apply within a
single experiment's own contrast pair.

### Validity gates — spec §6.1, adapted, not reinvented

All six of the frozen spec's gates apply, since the 21-target pool are
"future targets" relative to Phase 1 in the spec's own words (§6.1 gate 6
explicitly scopes the ≤2.8 Å resolution requirement to targets selected
after the Phase-1 frozen dataset — this pool qualifies):

1. Redocking gate: top-scored Vina redock RMSD ≤ 2.0 Å (the frozen
   dataset's own docking engine — this is Step-0's Vina result, already
   on file for all 21 targets, not the separate GNINA Step-0 companion
   DN-010/DD-196 concern, which is diagnostic, not gate-defining, here).
2. Coverage floor: ≥ 95% of the input library retained through the
   discover→...→fingerprint funnel, per `--run-manifest`.
3. Reference resolved: `REFLIG`'s fingerprint is non-empty, for both the
   Vina (`screen_out/`) and GNINA (`gnina_screen_out/`) interaction sets
   — a target where GNINA's reference reconstruction fails but Vina's
   doesn't (or vice versa) is a real, reportable per-target gate failure,
   not something to paper over by falling back to the other engine's
   value.
4. Arm parity: identical evaluated compound set across all four arms, per
   the 333-compound consequence stated above.
5. Label integrity: every evaluated compound carries exactly one DEKOIS
   label, ≥ 5 actives among evaluated compounds **after** the 333-compound
   exclusion — this must be checked per target at execution time, not
   assumed; a target that had ≥ 5 actives before the exclusion could in
   principle drop below that floor if its excluded compounds happen to
   be disproportionately active. Not yet checked.
6. Reference-structure quality: ≤ 2.8 Å resolution, per D9's guidance,
   applying to this pool as "future targets."

**A target failing any gate is excluded from all four arms**, the failing
gate recorded, and reported in the paper — not dropped silently. No
Phase-1-style waiver is pre-granted here; if a target needs one, it is
argued and recorded the same way COX-2's was, not inherited from Phase 1
by default.

### What this DD does not decide

Whether Geometry enters any D-arm's ranking is not addressed here —
`BENCHMARK_DESIGN.md` §4.6 already settled that Geometry enters as its
own arm within D, not as a modifier of D2/D3, so Experiment A's
gate-Geometry-into-B logic (spec §0.4) does not transfer here unmodified
either; if/how a Geometry arm's result should gate anything in D is left
for whoever executes this DD to state explicitly, not inherited.

### Scope and constraints

No code executed beyond what already produced the frozen `gnina_screen_out/`
data (DD-195/read-only downstream analysis, already complete). No `dock2md
rank` invocation for real. No enrichment number computed. Vina's D0/D2
`screen_out/` data is read-only in this DD — if it doesn't already exist
per target (unconfirmed — Experiment B was never run), producing it is
prerequisite work this DD does not itself authorize starting. Does not
modify `AtomMapper`, `evaluate_enrichment.py`, or any frozen Phase-1
artifact. Phase 1's own Experiment A/B report, once it exists, is
unaffected by anything in this DD.

Related: `docs/BENCHMARK_EVALUATION_SPEC.md` (the frozen spec this DD
extends the principles of, without inheriting its N=3 scope), DD-195 (the
GNINA rescoring campaign and 8,087-compound dataset this methodology will
evaluate), DD-196/DN-010 (the 333-compound arm-parity consequence stated
above), DD-192/193/194 (the permutation methodology reused here).

---

## DD-198 — [IMPLEMENTED] Validation D, arm D4: curated-site contact score (CSCS) substantially reduces DD-193's cardinality/tie problem but does not improve ranking over CNNscore — a frozen negative result

**Status: IMPLEMENTED (metric + real execution), RESULT FROZEN, 2026-08-26.**
Real GNINA `interactions.csv` for all 20 defensible targets; no synthetic
or placeholder data in any reported number. This entry closes the D4 arm
of DD-197's Validation D methodology.

### 1. The question, and why it needed its own arm

DD-193's residue-level ablation (`key_contact_satisfaction`-style, binary
per-residue satisfaction over a curated biological site) failed on
tie-robustness grounds: a 5–13-residue curated set has only `|S|+1`
achievable values, and tie groups reached **44% of a target's population**
in that ablation. That failure was diagnosed as structural (a cardinality
ceiling), not a defect specific to which residues were chosen — DD-193
reasoned this would recur for any binary-satisfaction curated-site metric,
but did not test a continuous alternative.

DD-197's own D2-vs-D0/D3-vs-D1 contrasts (weighted-rank-sum blends of
`docking_score`/CNNscore with `interaction_similarity`, a reference-
anchored fingerprint-Jaccard metric) left a separate, adjacent question
open, surfaced by an explicit post-hoc audit of what D3 actually measures:
`interaction_similarity` is similarity to **one observed reference
ligand's** contact pattern, not an independent measure of biological-
interaction quality. D3's null result (DD-197) therefore could not answer
whether a genuinely independent, reference-free biological-site
representation adds anything beyond CNNscore — it answered a narrower
question (does similarity-to-REFLIG add anything), which DD-197's own
D3-audit distinguished explicitly from the broader one.

D4 was designed, as a direct extension of DD-197's methodology (same
population, same BEDROC/EF/ROC-AUC endpoints, same Wilcoxon+permutation+
Bonferroni discipline), to test the two open questions together: **(a)**
can a curated biological-site metric be made continuous enough to escape
DD-193's cardinality failure, and **(b)** does the resulting metric add
ranking information beyond CNNscore, independent of any reference ligand.

### 2. The metric — Curated-Site Contact Score (CSCS)

Composed from `geometry_quality.py`'s (DD-179) existing, evidence-checked
distance-quality primitives, deliberately **not** by reusing `ranking.
KeyContactSet.satisfaction(use_geometry=True)` unmodified — that path
grades every type in `geometry_quality._DISTANCE_GEOMETRY`, which still
includes `metal_complex`/`pi_cation`/`halogen_bond` under DD-179's wider
"ship uncalibrated, evaluate as a whole" licence. D4 is a standalone,
pre-registered hypothesis test and does not inherit that licence, so a
narrower, explicit restriction was built instead (`src/dock2md/
curated_site_score.py`).

**Reconciled against DD-179/DD-182's own evidence before implementation**
(a design-level audit performed before any code was written): only two of
the eight PLIP interaction types have a reference-independent distance
model DD-182 found scientifically defensible —

- `hydrogen_bond` (D···A distance, checked against 80 real contacts) and
- `salt_bridge` (literature-supported, uncalibrated but not falsified,
  13 contacts).

The other six were each individually ruled out by DD-182's own evidence,
not by convenience: `hydrophobic`'s distance ramp was built, measured
against 58 real contacts, and found to penalize correct geometry (0/58
scored full quality); `metal_complex`'s single optimum conflates Zn/Ca
chemistry; `pi_cation` grades the wrong quantity (distance instead of the
offset PLIP already measures); `halogen_bond` has zero corpus evidence and
is angle-dominated; `pi_stacking`/`water_bridge` have no reference-
independent model built at all.

**Formula** (`curated_site_score.py`, `CONTINUOUS_TYPES = {hydrogen_bond,
salt_bridge}`):

```
for residue r in curated site S:
    quality(r) = max over every interaction feature detected at r of:
        - best_quality_within_range(type, geometry) if type in CONTINUOUS_TYPES
        - 1.0 (presence only) for every other detected type
        - 0.0 if r has no detected interaction at all

CSCS = sum(quality(r) for r in S) / |S|         # bounded [0, 1]
```

No new distance/angle constants were introduced — `best_quality_within_
range`/`quality_within_range`/`scoring_distance` are imported and called
verbatim from `geometry_quality.py`. CSCS has no dependency on `REFLIG`, no
reference-compound argument, and no DEKOIS-label dependency anywhere in its
definition (pinned by a signature-inspection test, not merely asserted in
prose).

**D4 configuration**: `weighted_rank_sum`, `docking_score` (CNNscore,
weight 0.40) + `curated_site_contact_score` (weight 0.60) — the identical
0.40/0.60 split D2/D3 used, carried forward unchanged and not re-tuned at
any point in this arm's design or after seeing any result.

### 3. Curated-site annotation — methodology and a real, in-flight correction

Every curated residue set was built from independent sources (UniProt
`ACT_SITE`/`BINDING` features, published structural/enzymology literature,
DD-193's own prior survey) **before** any interaction/ranking/label data
was consulted, and verified against the real receptor coordinates the
campaign's own frozen `gnina_screen_out/complexes/*.pdb` files contain —
never the reverse.

This produced two real, in-flight corrections, both found and fixed
*before* any real D4 ranking was executed, neither triggered by or
adjusted in response to a ranking result:

- **A five-target numbering-offset error** (`p38-alpha`, `erbb2`, `hmgr`,
  `igf1r`, `prkcq`): an original SIFTS-API-derived offset, anchored to the
  wrong PDB entry, was replaced with the correct offset-0 (full-length
  UniProt) numbering after independent confirmation against real receptor
  coordinates and well-documented catalytic/hinge landmarks (e.g.
  p38-alpha's Lys53/Glu71/Met109/Asp168; HMGCR's Glu559/Asp653/Lys691/
  Asp767, matching the original 2000 crystal-structure paper).
- **An annotation-scope error** (`itk`): the original 7-residue set
  conflated the real ATP-binding/catalytic site (369, 391, 482 — UniProt
  `BINDING`/`ACT_SITE`, confirmed present in the resolved kinase domain)
  with 4 residues of an unrelated N-terminal Btk-type zinc-finger
  regulatory motif (121, 132, 133, 143 — also real ITK residues, but not
  part of an ATP-pocket definition, and absent from this kinase-domain-
  only construct for that structural reason, not by error). Corrected to
  the 3-residue ATP-pocket-only set.

Two genuine, disclosed structural-completeness gaps (not numbering or
scope errors) were also found and retained as-is: `cox2` (residue 607
lies beyond the resolved C-terminal coordinate range, 6/7 residues
usable) and `hmgr` (residues 865/866/870 unresolved in this construct's
coordinates, 7/10 usable).

**Evidence tiers, preserved explicitly rather than flattened**: 7 targets
coordinate-verified in this audit (Tier 1); 9 targets SIFTS-mapped or
independently biology-verified but not individually re-checked against
raw coordinates (Tier 2); `mdm2` a mixed Tier 2/3 case (numbering
Tier-2-strength, underlying residue identities Tier-3-cited, Kussie et
al. 1996); `bcl2`/`er-beta`/`gr` remain **Tier 3 — literature citation
only, not independently coordinate-verified**, and must not be presented
as equivalent in strength to the Tier 1/2 targets in any downstream
write-up.

### 4. Population and exclusions

21 real pool targets (`EXPANDED_CANDIDATE_POOL.json`). **`jnk2` excluded
architecturally** — its bound reference ligand (BIRB796) is a confirmed
Type II/DFG-out inhibitor; the canonical ATP-site annotation does not
apply to this binding mode, and no defensible DFG-out back-pocket residue
list was obtainable. 20 targets have a defensible curated site.

**20 real D4 rankings were executed** — every target with a defensible
curated site, including `mdm2`. **19 of those 20 entered inferential
analysis**: `mdm2` ranked successfully but was excluded at the analysis
stage by DD-197's own pre-existing gate 5 (4 actives among evaluable
compounds < 5) — an orthogonal, pre-existing gate, not introduced by D4
and not a consequence of CSCS's definition.

### 5. Statistical procedure — identical to DD-197's own machinery, one new contrast

BEDROC(α=20) primary endpoint (EF@1%/EF@5%/ROC-AUC computed alongside, not
separately reported here), pessimistic/optimistic tie-bracket (both
reported; identical in every included target here since CSCS's real tie
fraction was low enough that the two brackets never diverged), paired
Wilcoxon signed-rank test, within-target permutation test (label shuffle
inside each target's own fixed compound/active count, N=10,000, seed
**20260830** — fixed, distinct from DD-197's own D0_D2/D1_D3 seeds
20260828/20260829), combined significance rule (**both** Wilcoxon and
permutation must clear threshold — `max()`, never `min()` — a
project-level fix already recorded in DD-197's own execution history),
Bonferroni α = 0.05 with a per-contrast threshold of **0.025**, applied
conservatively to this new, standalone contrast at the same per-contrast
strictness DD-197's own two-contrast family used, not the less
conservative uncorrected 0.05 a lone new test would otherwise receive.

D4 used the real production ranking pathway: `RankEngine`
(`src/dock2md/rank_engine.py`), the identical class `dock2md rank` itself
instantiates, performed the actual interaction-row reconstruction,
pose-reduction, `rank_compounds()` call, and `write_final_ranking_csv()`
for every target — the real, unmodified, already-tested engine, not a
parallel or approximated one. The curated-site configuration itself was
instantiated programmatically (`CuratedSite`/`RankingSpec` objects
constructed directly in Python) rather than through a YAML file, because
the workflow YAML schema does not yet expose `ranking.curated_site` as a
config key. `RankConfig` gained a `curated_site` field and both
`rank_compounds()` call sites in `RankEngine.run()` were updated to thread
it, mirroring `binding_site`'s existing wiring exactly — the config-input
surface is smaller than production `dock2md rank` supports today, the
ranking computation itself is not.

### 6. Result — the two claims, kept separate

**Claim A — the representation-level objective was achieved.** CSCS's
real, empirical tie diagnostics across all 19 included targets:

| | DD-193's original binary metric | D4 (CSCS), real |
|---|---|---|
| Largest tie group | up to 44% of population | 1–3 compounds |
| Fraction of population in ties | up to 0.44 | 0.00–0.13 (most under 0.05) |

Two targets (`cox2`, `igf1r`) show **zero** ties at all (389/386 fully
distinct values). This is a direct, measured resolution of DD-193's own
diagnosed defect, checked empirically per the reconciliation's own
requirement ("tie robustness remains an empirical, pre-registered
criterion", not assumed from the formula's shape) — **confirmed**, not
merely designed-for.

**Claim B — D4 did not demonstrate an improvement over D1 under the
pre-registered combined decision rule; the observed effect was
predominantly negative.**

| Target | n | D1 BEDROC | D4 BEDROC | Δ (D4−D1) |
|---|---|---|---|---|
| cox2 | 389 | 0.799 | 0.256 | −0.543 |
| hmgr | 399 | 0.718 | 0.230 | −0.488 |
| parp-1 | 377 | 0.589 | 0.199 | −0.391 |
| thrombin | 389 | 0.560 | 0.176 | −0.384 |
| itk | 386 | 0.308 | 0.077 | −0.231 |
| pde5 | 387 | 0.364 | 0.142 | −0.222 |
| p38-alpha | 381 | 0.513 | 0.325 | −0.188 |
| vegfr1 | 380 | 0.319 | 0.178 | −0.141 |
| prkcq | 376 | 0.249 | 0.099 | −0.151 |
| igf1r | 379 | 0.135 | 0.055 | −0.081 |
| erbb2 | 395 | 0.379 | 0.331 | −0.049 |
| pygl-out | 391 | 0.030 | 0.035 | +0.005 |
| rock-1 | 379 | 0.197 | 0.209 | +0.012 |
| alr2 | 386 | 0.099 | 0.117 | +0.019 |
| bcl2 | 397 | 0.344 | 0.394 | +0.049 |
| hiv1pr | 394 | 0.421 | 0.498 | +0.077 |
| gr | 379 | 0.136 | 0.232 | +0.096 |
| er-beta | 384 | 0.453 | 0.565 | +0.112 |
| pnp | 393 | 0.369 | 0.534 | +0.165 |

**13 of 19 targets negative, 6 positive.** Pooled permutation delta (mean
of per-target deltas): **−0.123**.

**Test sidedness, resolved from the actual implementation and DD-197's
own pre-registration, not assumed.** DD-197's text is explicit that the
**Wilcoxon signed-rank test is two-sided** (confirmed in the real output:
`'alternative': 'two-sided'`) — Wilcoxon p = **0.0494** (exact, N=19).
The **permutation test, as actually implemented in
`permutation_test_contrast()` (unchanged from the function DD-197's own
D0-D2/D1-D3 contrasts used), computes a one-sided, upper-tail statistic**
— `P(null_pooled >= observed_pooled)` — which directly operationalizes
the pre-registered hypothesis direction ("does the second arm improve on
the first"), not a general two-sided difference test. This was true of
DD-197's original contrasts too and is not a D4-specific deviation.
Permutation p = **1.0000** is the correct value this construction
produces when the observed pooled effect sits in the negative tail of the
null distribution — verified directly against the per-target deltas
before being accepted, given this project's own prior D2/D3
sign-inversion defect in this exact machinery. The two tests are
**testing compatible hypotheses under DD-197's pre-registered combined
rule**: Wilcoxon (two-sided) establishes that D1 and D4 differ; the
permutation test's one-sided construction, together with the sign of the
observed pooled delta, establishes the *direction* of that difference.
Combined decision, per DD-197's rule (both tests must clear threshold):
p = max(0.0494, 1.0000) = **1.0000**. **Bonferroni: does not survive**
(α_corrected = 0.025).

### 7. Frozen negative-result declaration

**D4 did not demonstrate an improvement over D1 under the pre-registered
combined decision rule; the observed effect was predominantly negative**
(13 of 19 targets, pooled permutation delta −0.123). This is the
pre-registered negative-result outcome the D4 design's own Part 5
anticipated ("D4 worse than D1 is also a valid, reportable outcome, not
something to explain away") before any real number existed.

**No post-hoc tuning, reweighting, residue-set modification, or
scoring-curve iteration was performed in response to this result.** The
0.40/0.60 weight blend, the `CONTINUOUS_TYPES` restriction, and every
curated residue set were fixed before real ranking ran and remain
unchanged after it. This entry records the result exactly as computed.

**The representation-level and hypothesis-level findings are distinct and
must not be conflated in any future citation of this work**: CSCS
*substantially reduced* DD-193's cardinality ceiling (Claim A, confirmed
empirically); CSCS's ranking signal, once made continuous, still did not
demonstrate an improvement over CNNscore alone on this benchmark under
the pre-registered decision rule (Claim B, the negative result). A reader
who only sees "D4 failed" would be missing that the specific defect
DD-193 identified was, in fact, substantially reduced.

### 8. Scope of the negative result — explicitly bounded

This result is scoped to **this specific formulation** (CSCS restricted to
two DD-182-defensible interaction types, this specific curated-residue
annotation set, this specific 0.40/0.60 weighting, this specific GNINA/
DEKOIS corpus) and **must not** be read as evidence that interaction-aware
or biological-site-aware ranking is ineffective in general. In particular:
it says nothing about a formulation using all eight interaction types
(untested, and DD-182's own evidence argues several of them are not
currently defensible to include); nothing about a different weighting;
nothing about a different corpus; and nothing about `interaction_
similarity`/D3's reference-anchored approach, which tests a different
question entirely (similarity to one observed ligand, not an independent
biological-site definition) and was already closed as its own null result
in DD-197.

### 9. Files

- `src/dock2md/curated_site_score.py` — the CSCS metric, new.
- `src/dock2md/ranking.py` — `METRIC_CURATED_SITE_CONTACT_SCORE` wired
  into `compute_metric_value`/`rank_compounds` (uncommitted prior to this
  DD; committed alongside it).
- `src/dock2md/rank_engine.py` — `RankConfig.curated_site` threaded
  through `RankEngine.run()`'s two `rank_compounds()` call sites.
- `tests/unit/test_curated_site_score.py` — 24 synthetic unit tests
  (every interaction type, H···A vs D···A handling, zero/multi-contact,
  max-per-residue aggregation, determinism, REFLIG/label/ranking-output
  independence). Full regression suite: 292 passed, 0 failed
  (`pytest -m "not slow"`, `PYTHONPATH` set to this worktree's own `src`).
- Real output: 20 real `final_ranking.csv` files (D4 arm), one real
  `d4_report.json` analysis report — paths recorded in
  `WORK_IN_PROGRESS.md`/session notes, not duplicated into this DD.

---

## DD-199 — [IMPLEMENTED — post-merge sequencing complete; step 4 not triggered; DD-195 stays frozen] `AtomMapper` permissive-graph-matching hardening
> **Marker advanced 2026-09-06 (second advance, same day).** It read,
> verbatim: `[IMPLEMENTED — code merged; step 2 done; post-merge
> sequencing steps 3-5 outstanding]`. The owner has since made step 3's
> materiality decision — not material, step 4 not triggered — see the
> step 3 record at the end of this entry. **Step 5 does not close:**
> DD-195's frozen population stays frozen permanently, which is a
> standing constraint rather than a completed step.

> **Marker advanced 2026-09-06.** It read, verbatim: `[IMPLEMENTED —
> code merged; post-merge sequencing steps 2-5 outstanding]`. Step 2's
> targeted impact assessment has now been run — see the step 2 record
> at the end of this entry. Step 3 (materiality) remains the owner's
> §8 decision; steps 4-5 remain binding and untouched.

> **Status corrected 2026-09-04.** The marker above read `[PROPOSED]`
> and the title carried "— design only, not implemented" for eight days
> after PR #50 merged the implementation, contradicting this entry's own
> addendum below. See the reconciliation amendment at the end.

**Found by** the DD-196 amendment above closing its "what this DD does
not yet know" gap: `ZINC23172771` shares `pygl-out`'s exact defect
profile (name ambiguity → graph-isomorphism exhaustion, matching
heavy-atom counts both sides), which reopens DD-196's candidate direction
1 (a more permissive graph-matching pass) as more clearly relevant to
both occurrences than DD-196's original text credited. This DD elaborates
that direction into a concrete, reviewable algorithm, per the owner's
explicit request to determine whether a high-confidence, buildable fix
exists — not merely to record another possible workaround.

**Status: design only. `AtomMapper` unmodified. No compound rerun. No
ranking recomputed. No frozen data touched. This DD does not authorize
implementation — it exists so a real decision, not a default, picks
whether and how to build this.**

### Proposed algorithm: a 4th strategy, tried only after strategies 1-3 exhaust

Two new steps, both gated behind a mandatory sanity check, appended after
today's `_map_by_name` → `_positional_fallback` → `_graph_fallback`
sequence. Nothing about the existing three strategies changes; this is
strictly additive and only ever reached when all three already failed.

**Step 0 — Reference↔pose molecular-identity sanity gate (mandatory,
runs before any permissive matching is attempted).** Compare (a) heavy-atom
count and (b) the multiset of heavy-atom elements between the reference
and the pose. If either disagrees, refuse immediately with the existing
`MissingHeavyAtomError` (or a new, more specific exception naming the
mismatch) — do **not** attempt a permissive match. This is the guard the
standalone investigation document's (now-corrected) claim was gesturing
at, and it costs nothing on the two known real cases, since both already
have matching counts and composition — but it is real protection against
a future case that genuinely is a different molecule, which neither
known occurrence currently exercises (see required tests below).

**Step 1 — Retry bond-graph perception with alternate thresholds, still
under the existing exact-isomorphism matcher.** `ConnectivityMatcher.
perceive_adjacency` currently calls `rdDetermineBonds.DetermineConnectivity`
once, with default covalent-radius scaling. Retry with a small, fixed set
of alternate scale factors (e.g. default ±5%, ±10%) and accept the first
variant whose perceived graph satisfies the *existing* strategy 3 exact
bijection against the reference. This targets geometry-perception
fragility specifically — a single mis-perceived bond from one threshold
choice — rather than loosening the isomorphism requirement itself, so
when it succeeds it inherits strategy 3's existing correctness guarantee
unchanged. This is the more likely fix for `pygl-out` if the mechanism
identified in the DD-196 amendment (GNINA's specific pose coordinates
tripping a distance threshold that Vina's coordinates for the same
ligand do not) is the real proximate cause.

**Step 2 — Permissive maximum-common-substructure (MCS) matching, only if
Step 1 still fails.** Run RDKit `rdFMCS`-style subgraph matching between
the reference's known bond graph and the best available perceived-bond
graph from the pose, using the same element+degree local-signature
invariants the existing graph fallback already uses for candidate
pruning. Require the match to cover at least a fixed minimum count of
heavy atoms (an absolute atom count, not a percentage — a percentage
threshold behaves inconsistently across small vs. large ligands) and
record the exact set of matched/unmatched reference atom indices.

**Step 3 — A partial match is never silently promoted to a full result.**
A Step 2 match produces a new status distinct from today's binary
pass/`MissingHeavyAtomError` — e.g. `PARTIAL_RECONSTRUCTION` — carrying
both the match fraction (`29/31 atoms matched`) and RMSD computed only
over the matched subset. The reconstruction gate becomes two conditions,
both required: the existing RMSD threshold (computed on the matched
subset) **and** a minimum match-fraction threshold. Failing either still
excludes the compound exactly as today — this is additive, not a
loosening of the full-match path. Downstream consumers (`dock2md rank`,
CSCS, enrichment scripts) must explicitly opt in to accepting
`PARTIAL_RECONSTRUCTION` rows; by default they are excluded exactly like
today's `MissingHeavyAtomError` rows, so no existing frozen analysis
changes behavior by this shipping.

### Does one fix genuinely cover both occurrences? — evaluated, not assumed

The two cases share a defect *class* (name ambiguity, exact-isomorphism
exhaustion) but the evidence does **not** support assuming they share one
proximate cause, and this DD does not paper over that:

- `pygl-out`'s failing pose is a **freshly-docked GNINA search result**.
  The DD-196 amendment's mechanism hypothesis (GNINA-specific coordinates
  tripping `rdDetermineBonds`' distance threshold) is plausible here and
  directly testable by Step 1, because the same chemotype's Vina-docked
  pose (different coordinates, same ligand) already graph-matches
  successfully.
- `erbb2`/`ZINC23172771`'s pose is explicitly **not** a fresh GNINA
  search — DD-196's own table records it as a `--score_only`-rescored
  pose, i.e. GNINA scored Vina's already-frozen coordinates without
  moving them. Those are literally **Vina's own coordinates**, the same
  engine whose `pygl-out` pose graph-matched fine. That weakens the
  "GNINA-specific geometry perception" explanation for *this* case: if
  Vina-produced coordinates were generically graph-matching-friendly,
  this compound's own Vina coordinates should have been too, unless
  something about `ZINC23172771` itself (not the engine) is the
  proximate cause. Its own SMILES (`CC[NH+](CC)[C@@H](CNC(=O)CCNC1=NS(=O)
  (=O)c2ccccc21)Cc1ccccc1`, recovered from its pose's `REMARK SMILES`
  line during this audit) does carry a monosubstituted phenyl ring — a
  real, if milder, local-symmetry motif compared to `pygl-out`'s two
  trimethylphenyl rings — which is consistent with a symmetry-driven
  isomorphism failure independent of which engine produced the pose.
  **This has not been confirmed** (no independent diagnostic RMSD has
  been attempted for this compound, per DD-196's original text, still
  true here) and is flagged as an open question, not a conclusion.

**Consequence for this design:** Step 1 (threshold retry) is expected to
plausibly resolve `pygl-out` but is not expected, on current evidence, to
resolve `ZINC23172771` — its coordinates are already Vina's, unchanged by
GNINA. Step 2 (MCS matching) is the step actually load-bearing for
`ZINC23172771`, and for any case whose failure is genuine structural
symmetry rather than geometry perception. **One algorithm (the 4-step
sequence above) may cover both, but not via the same step for the same
reason** — this should be validated per-compound (see tests below), not
asserted.

### Symmetry tie-breaking — an unresolved design gap, not a detail

Local ring symmetry (either ligand) means multiple distinct atom
correspondences can each satisfy Step 2's MCS coverage threshold equally
well, with no principled way yet specified to prefer one over another.
An arbitrary or search-order-dependent tie-break would make the matched
RMSD non-reproducible across reruns — unacceptable for a validation
pipeline that reports numbers. This DD does not resolve this; it flags
it as a prerequisite sub-decision (e.g. a deterministic canonical-rank
tie-break, or refusing and tagging genuinely ambiguous ties as their own
status rather than picking one) that must be settled before Step 2 is
implemented, not discovered during implementation.

### Chemistry-fidelity and CNN-score integrity

This design touches only `AtomMapper`'s post-docking RMSD/interaction
**correspondence** logic — it never reads or rewrites PDBQT atom types,
and is unrelated to DD-195's forbidden atom-type remap (that decision
concerns GNINA's *scoring* input; this concerns Dock2MD's *analysis*
output after scoring already happened). No frozen pose file, checksum,
or CNN score is touched by anything in this design.

### Risks

1. **False-permissiveness risk** — accepting a chemically wrong partial
   mapping that happens to satisfy the MCS coverage threshold. Mitigated
   by Step 0 (count/composition must already match) and Step 3 (never
   silently promoted to a full-confidence result; explicit opt-in
   downstream).
2. **Non-determinism** — see symmetry tie-breaking above; must be closed
   before implementation, not treated as a follow-up.
3. **Regression risk to the frozen 8,087-compound dataset** — this must
   be strictly additive; strategies 1-3's behavior on every
   currently-passing compound must be byte-identical, verified by
   re-running the full dataset (read-only, no rescoring) and diffing
   outcomes.
4. **Runtime cost** — threshold retries and MCS search only run on
   already-exhausted cases (2 known occurrences out of 8,109 attempts
   across both populations), so aggregate cost is negligible; must not
   be allowed to run on the hot (already-succeeding) path.

### Required tests before any implementation is authorized

1. Full-dataset regression: strategies 1-3 produce byte-identical
   outcomes on all currently-passing compounds after this code is added
   but before any new step is reached.
2. Real-fixture test on `pygl-out`'s actual frozen files: verify whether
   Step 1 alone recovers an exact match; if not, verify Step 2 reaches a
   partial match with a sane, correctly-tagged match fraction and RMSD.
3. Real-fixture test on `ZINC23172771`'s actual frozen files: same,
   expected to require Step 2 rather than Step 1 per the analysis above —
   a result showing Step 1 alone resolves it would falsify this DD's own
   mechanism reasoning and should be treated as a signal to revisit it.
4. Synthetic adversarial test: a deliberately mismatched reference/pose
   pair (different heavy-atom count and/or composition) to prove Step 0
   refuses loudly. Neither known real occurrence exercises this path, so
   without a synthetic case the guard would ship untested.
5. Synthetic symmetric-ligand test: a small molecule with genuine
   multiple graph automorphisms, to prove the tie-break rule is
   deterministic and documented, not incidental.
6. Determinism test: run the new fallback path twice on identical input;
   outputs (matched-atom set, RMSD, status) must be identical.
7. Post-implementation prevalence re-survey: re-grep every target's
   `gnina_screen_out.log` for the failure signature and report the new
   pass/`PARTIAL_RECONSTRUCTION`/fail breakdown, replacing DD-196's
   pre-fix prevalence table rather than leaving it to look current.

### Scope and constraints

`chemistry.py`/`AtomMapper` is not modified by this DD. No compound is
rerun or reclassified. DD-195's frozen 8,087-compound dataset is
unaffected regardless of what this DD eventually decides. This DD does
not authorize implementation, does not choose between "implement this"
and DD-196's candidate direction 4 (document-and-exclude) — it exists so
that choice, if and when it is made, is made against a concrete design
rather than a one-line sketch.

### DD-199 amendment (2026-08-27) — identity safety, partial-status schema, and RMSD/status coupling, tightened on review

Owner review of the draft PR identified one real gap and two places the
original text described the right behavior without pinning it down
precisely enough to implement against. All three are closed here before
any implementation is authorized.

**1. Step 0's count/composition check is a necessary but not sufficient
identity safeguard — closed with a second, independent invariant.**
Two constitutional isomers (same heavy-atom count, same element
multiset, different connectivity — e.g. an ortho- vs. meta-substituted
ring) would pass the original Step 0 unchanged while genuinely being
different molecules, and neither known real occurrence exercises this
case, so the gap would have shipped untested. Step 0 is revised to add a
second check, run once Step 1 (or Step 2) has produced *any* candidate
perceived bond graph for the pose: compare the reference's known **ring
count** and **degree-sequence multiset** (the sorted list of each heavy
atom's bond count) against the same invariants computed from the
candidate perceived graph. Both must match before a Step 1 threshold-
retry result or a Step 2 MCS partial result is accepted at all — a
mismatch on either invariant refuses the same way an atom-count mismatch
does, before any RMSD is even computed. This does not require solving
full isomorphism (that already failed); it only requires the perceived
graph, which the pipeline already produces as an intermediate. It is
still not a complete identity oracle (two isomers with the same ring
count and degree sequence are conceivable, if rare), but it is a real
second, independent signal beyond composition alone, and is cheap
because it reuses graph structure the algorithm already builds.

**2. `mapping_status` is now an explicit, required three-state field —
not an implicit status inferred from which strategy succeeded.** Every
`AtomMapper.map()` outcome (success or failure) carries
`mapping_status ∈ {complete, partial, failed}`:
- `complete` — strategies 1-3 (today's exact matchers) or Step 1's
  threshold retry succeeded: every reference heavy atom is matched,
  unchanged from today's existing semantics.
- `partial` — Step 2's MCS fallback produced a match covering some but
  not all reference heavy atoms, and passed the revised Step 0's
  ring-count/degree-sequence check.
- `failed` — every strategy exhausted (today's `MissingHeavyAtomError`
  path, and Step 0's identity-invariant refusal, both land here).

Downstream code must switch on `mapping_status` explicitly; it must
never be inferred from the presence or value of an RMSD number alone.
Any consumer (`dock2md rank`, CSCS, enrichment scripts) that does not
explicitly branch on `mapping_status == "partial"` treats `partial`
identically to `failed` by default — the same "opt-in only" rule as
before, now stated against a named field rather than a described status.

**3. RMSD is never reported, compared, or gated without its
`mapping_status` traveling alongside it.** The existing ≤2.0 Å
reconstruction threshold retains its original meaning **only** when
`mapping_status == "complete"`. A `partial` result's RMSD (computed over
the matched subset only, as already specified) is a different quantity
measured over a different atom set and must never be compared against
the same ≤2.0 Å threshold as if it were the same measurement — doing so
is exactly the "previous hard failure becomes a misleading
apparently-valid RMSD" failure mode this amendment exists to foreclose.
`partial` rows carry their own two-part gate (match-fraction threshold
AND RMSD-on-matched-subset threshold, both from the original text) and
must be labeled as measuring a subset everywhere they are surfaced —
in any table, log line, or downstream record, the match fraction
accompanies the RMSD, not as an optional extra field.

These three points sharpen the design; they do not change its scope or
authorize implementation. `AtomMapper` remains unmodified.

Related: DD-196 (the proposal and prevalence survey this elaborates one
candidate direction from), DN-010 (the first documented occurrence),
DD-195 (the frozen dataset this must never regress), DD-152
(`AssignBondOrdersFromTemplate`, the independent-diagnostic tool whose
approach Step 1/2 partly generalizes into the real pipeline).

### DD-199 addendum (2026-08-27) — post-merge sequencing: an engineering fix is not automatically a scientific-population correction

Implementation of this DD's design landed as a real code change (branch
`fix/dd199-atommapper-permissive-matching`, PR #50: commits `53149c1`
implementation + `fb8fb6e` a code-review-driven Step 2 robustness fix),
targeted-validated against the real erbb2/ZINC23172771 occurrence
(CONFIRMED fixed: `complete`, 31/31, deterministic) and 64 pre-existing
AtomMapper/reconstruction tests (byte-identical, zero regression) plus
17 new tests. `pygl-out` (DN-010) remains explicitly UNVERIFIED against
its historical failure -- the original GNINA pose no longer exists on
disk; only the mechanism was demonstrated, not confirmed against that
specific case. This addendum does not restate that work; it records the
sequencing decided for what happens *after* PR #50, before this DD's
existence is allowed to touch anything DD-195 froze.

**The constraint, stated explicitly:** `AtomMapper`'s hardening from
this DD **must not silently modify or expand DD-195's frozen 8,087-
compound D0-D4 population**, and merging PR #50 does **not** by itself
authorize any change to that population. A reconstruction fix is an
**engineering correction** -- `AtomMapper` behaves more correctly now --
which is a categorically different thing from a **scientific-population
correction** -- changing which compounds' results feed the frozen
D0-D4 analysis and its conclusions. The two are easy to conflate exactly
because they touch the same code path, and DD-195 was itself frozen
specifically to prevent this class of retroactive drift (see DD-195's
own scope and constraints); this DD does not get an exception from that
discipline just because it fixes a defect DD-195's own prevalence survey
already characterized as low-materiality.

**The required sequence, in order, none skippable:**

1. **PR #50 review and merge.** Ordinary code review on the
   implementation itself -- already targeted-validated, per above --
   completes first, on its own engineering merits, with no scientific
   question attached.
2. **Targeted impact assessment (read-only, not yet authorized to run
   here).** Once merged, determine concretely: does the hardened
   `AtomMapper` recover any compound that DD-195's frozen 8,087-set (or
   any other frozen D0-D4 population) excluded specifically because of
   the `MissingHeavyAtomError`/`stage='reconstruction'` failure class
   DD-196/DD-199 diagnosed? This is a survey question (re-run
   reconstruction, read-only, against the same frozen poses that
   already produced the frozen logs -- no rescoring, no new docking),
   not a decision to change anything yet.
3. **Materiality judgment.** If the assessment finds recoveries, decide
   whether they are numerous/material enough to warrant new validation
   work at all. DD-196's own prevalence survey already found this
   defect at 1/8,088 (0.012%) in the screen population and 1/21 (4.8%)
   in the much smaller redocking companion -- a repeat of that same
   survey post-fix, not a fresh guess, is what answers this.
4. **If (and only if) justified: a new, separately documented
   population and analysis.** Any newly-recovered compounds do not get
   folded into the existing frozen 8,087-set or its existing results.
   A new validation population is defined and documented on its own
   terms -- its own DD, its own explicit compound list, its own
   analysis plan -- stated and reviewed BEFORE execution, exactly as
   DD-197 already requires for any Validation D methodology.
5. **The original D0-D4 results stay frozen, unconditionally.** No step
   above authorizes retroactively regenerating or overwriting DD-195's
   existing frozen manifest/checksums/results. If new validation work
   happens, it stands alongside the frozen population as new, separately
   labeled evidence -- never as a silent replacement or an in-place
   correction of what DD-195 already froze.

**What this addendum does not do:** it does not run the impact
assessment, does not touch DD-195/DD-197/DD-198, does not touch any
D0-D4 data or manuscript file, and does not modify `AtomMapper` or any
other implementation. It is a sequencing record only, so that a future
session picking up DD-199 after PR #50 merges does not skip straight to
"the fix works, therefore rerun the benchmark" without first asking
whether anything the frozen population depends on actually changed.

### DD-199 reconciliation (2026-09-04) — header corrected; it contradicted this entry's own addendum for eight days

This entry's status marker and title asserted the opposite of what the
addendum four screens above it records. The header has been corrected;
nothing in the body was rewritten or removed. It read, verbatim:

> `` ## DD-199 — [PROPOSED] `AtomMapper` permissive-graph-matching hardening — design only, not implemented ``

**The contradiction, stated plainly.** The addendum dated 2026-08-27 in
this same entry opens "Implementation of this DD's design landed as a
real code change… PR #50". The header above it read "design only, not
implemented" from that date until 2026-09-04. A reader who trusted the
header — the thing `grep '^## DD-'` returns, and the thing a status
sweep reads — got the wrong answer for eight days, from a document whose
whole purpose is to be authoritative.

**Verified independently of the ledger**, against `origin/main` at
`34117a4`:

- PR #50, merged 2026-08-27T17:58:58Z, merge commit `28fcf65`.
- `src/dock2md/chemistry.py` is 2,004 lines (was 1,271).
- The design's three named parts are all present and reachable: the
  identity gate at `chemistry.py:710`, Step 1's alternate-threshold
  retry at `745`, Step 2's MCS partial fallback at `777`, and the
  `mapping_status` values `complete` / `partial` / `failed` on
  `MappingResult`.
- 30 source references to `DD-199` across `chemistry.py`, plus the
  `_MAX_RING_COUNT_DELTA` / `_MAX_DEGREE_SEQUENCE_DELTA` calibration
  constants and their documented future-calibration note.

**Why the corrected marker is qualified rather than a bare
`[IMPLEMENTED]`.** This entry's own addendum defines a five-step
post-merge sequence, "in order, none skippable", of which only step 1
(review and merge) is done. Steps 2-5 — the read-only impact assessment
against DD-195's frozen population, the materiality judgment, and the
rule that any newly-recovered compounds get their own separately
documented population rather than being folded into the frozen 8,087-set
— have not been run. A bare `[IMPLEMENTED]` would invite precisely the
shortcut that addendum was written to forbid: "the fix works, therefore
rerun the benchmark." The marker now says code-merged and sequencing
outstanding, which is the true state of both halves.

**Unchanged by this correction.** `pygl-out` (DN-010) remains UNVERIFIED
against the fix — the original GNINA pose no longer exists on disk.
DD-195's frozen population is untouched. No compound has been re-run.

### DD-199 step 2 (2026-09-06) — targeted impact assessment: the exclusion set is one compound, and it is recovered

**Sequence state after this entry: step 1 done, step 2 done, steps 3-5
outstanding.** Step 3 (the materiality judgment) is a scientific
decision under `AI_GIT_POLICY.md` §8 and is deliberately *not* made
here. Nothing frozen was written, no compound was rescored, no docking
was re-run, and DD-195's population is untouched.

**Measured tree:** `origin/main` at `2618386`, with the worktree's
`src/` verified byte-identical to that commit (`git diff --stat
origin/main -- src/` empty), per CLAUDE.md §8's rule that a worktree
measurement must name its source tree.

#### The instrument had to change, and that is itself a finding

The addendum's step 2 inherits DD-196's survey method: grep every real
`gnina_screen_out.log` for `"Missing docking heavy atoms"`. Re-running
that grep reproduces DD-196's result exactly — **one target, `erbb2`,
two matching lines, both the same compound** (`ZINC23172771` pose 1: one
`WARNING: Failed ... at stage 'reconstruction'` and its consequent
`Excluded from fingerprints (failed)`).

But the log grep **cannot see the whole population**. Only **20** of the
21 targets have a `gnina_screen_out.log` on this machine; `cox2` has a
complete `gnina_screen_out/` output directory and no screen log. The 20
available logs account for 7,699 attempted poses, not 8,088 — so
DD-196's stated denominator was never reachable from the instrument
DD-196 named. The survey's *answer* was right; its *coverage* was 20/21
and undeclared. Recording that rather than quietly working around it,
per CLAUDE.md §0.1.

The gap closes with a better instrument that was already there. Every
one of the **21** targets carries a `gnina_screen_out/run_manifest.json`
(DD-135's provenance artifact), and each records
`reconstruction_success_count` and `reconstruction_failure_count`
directly. That is structured, per-run, and complete where the log grep
is textual and partial.

#### Result — the manifest survey, all 21 targets

Summed across every target's manifest: **8,088 poses attempted, 8,087
reconstruction successes, 1 reconstruction failure.** The successes
equal DD-195's frozen population exactly, and the single failure is
`erbb2`/`ZINC23172771`. `cox2` — the target the log grep could not
reach — records **389 attempted, 389 succeeded, 0 failed**, so its
absence from the log survey concealed no failure.

**The exclusion set for the `MissingHeavyAtomError` / `stage='reconstruction'`
class is therefore exactly `{erbb2/ZINC23172771}`, n = 1 of 8,088
(0.012%)** — independently confirming DD-196's prevalence number by a
second, wider method.

#### Result — does the hardened `AtomMapper` recover it?

Yes, and against the real frozen inputs rather than test fixtures. The
frozen reference `erbb2/ligands/ZINC23172771.sdf` (md5
`955d20e849016e3ecba1d5e1984056b3`) is byte-identical to the committed
regression fixture `tests/fixtures/dd199_atommapper/zinc23172771_ref.sdf`;
the frozen pose files were read directly rather than via any fixture.
`AtomMapper(...).map_with_status()` on current `main` returns:

- `gnina_poses_clean/ZINC23172771.pdbqt` (md5 `98f2749a…`, the gnina
  screen's own input): `mapping_status="complete"`, **31/31** heavy
  atoms mapped, `unmatched_reference_atoms=[]`
- `poses_clean/ZINC23172771.pdbqt` (md5 `c6b693fb…`):
  `mapping_status="complete"`, **31/31**, none unmatched

Deterministic across three repeated runs of both files (six results,
identical).

**It is recovered by Step 1, not Step 2.** The emitted diagnostic reads
"resolved via an alternate bond-perception threshold, still a full exact
isomorphism". This matters for the sequencing: the result is a
`complete` match, so **Step 3's rule that a partial match is never
silently promoted to a full result is not engaged at all**, and the
recovery does not depend on the MCS fallback or on the
`_MAX_RING_COUNT_DELTA` / `_MAX_DEGREE_SEQUENCE_DELTA` calibration
constants whose future calibration this DD flagged as unsettled.

#### `pygl-out` (DN-010) — the prior claim is confirmed, not superseded

Checked rather than assumed: `pygl-out/gnina_step0_redock/` contains
only `stdout.log`, and no pose file for that compound exists anywhere
under its target directory (`pygl-out_ref.sdf`, the reference, does
survive). The addendum's statement that the original GNINA pose no
longer exists on disk is **CONFIRMED**. DN-010 remains UNVERIFIED
against the fix, by absence of evidence rather than by evidence of
absence. Note also that `pygl-out` records **0** reconstruction failures
in the screen population — DN-010's failure belongs to the Step-0
redocking companion, a different population, and the two must not be
pooled.

#### What step 2 does and does not settle

It settles the factual question the addendum posed: exactly one compound
was excluded for this failure class, and the hardened `AtomMapper`
recovers it completely and deterministically.

It does **not** decide step 3. Whether one recovered compound in 8,088
(0.012%) is material enough to warrant new validation work is a
scientific judgment reserved to the owner under §8, and "the fix works,
therefore rerun the benchmark" is precisely the shortcut the addendum
was written to forbid. The evidence a step-3 decision needs is now on
the table: n=1, 0.012%, a `complete` rather than `partial` recovery, and
a frozen population whose 8,087 successes are unchanged by any of it.

Steps 4 and 5 are untouched and remain binding: any newly-recovered
compound gets its own separately documented population, and DD-195's
existing frozen manifest, checksums and results are not regenerated or
overwritten under any outcome.

### DD-199 step 3 (2026-09-06) — owner's materiality decision: not material; step 4 is not triggered

**Decided by the owner** on the step 2 evidence directly above: the one
recovered compound is **not material enough to warrant new validation
work**. Step 4 is therefore **not triggered**, and no new validation
population is defined.

The evidence the decision was made on, restated so the record stands on
its own: exactly one compound (`erbb2/ZINC23172771`) out of 8,088
attempted poses (0.012%) was excluded for the
`MissingHeavyAtomError` / `stage='reconstruction'` class; current `main`
recovers it as a `complete` 31/31 mapping, deterministically, via Step 1
rather than Step 2's MCS fallback; and DD-195's 8,087 frozen successes
are unchanged by any of it.

**What this closes.** With step 3 decided against triggering step 4, the
five-step post-merge sequence is complete as a sequence: step 1 (review
and merge) done, step 2 (targeted impact assessment) done, step 3 (this
decision) done, step 4 not triggered by that decision. **Step 5 was
never conditional and does not close** — DD-195's existing frozen
manifest, checksums and results are not regenerated or overwritten,
under this outcome or any other. It stands as a permanent constraint on
that population, not as a step that was completed.

**The distinction the sequence existed to protect, now on the record.**
`AtomMapper` is more correct than it was; that is an **engineering
correction**. Which compounds feed DD-195's frozen D0-D4 analysis is a
**scientific-population** question, and this decision leaves that
population exactly as generated. `ZINC23172771` stays excluded in the
frozen dataset. A future reader finding that the code now maps it
successfully should read this entry rather than infer that the frozen
results are stale: the exclusion is a historical fact about how that
dataset was produced, not a defect in it.

Nothing about this decision forecloses revisiting the question if the
recovery rate ever changes — a new prevalence measurement, not this
one, would be what reopens it.

---

## DD-200 — [IMPLEMENTED] Making the v1/v2 protocol choice explicit in YAML — discoverability only, not adoption

Status updated 2026-10-11: [PROPOSED] -> [IMPLEMENTED]. PR #59 (2026-08-31, titled docs-only but carrying commits 137a119 and 9161a0e) implemented it: live `protocol.v2:` block in src/dock2md/templates/md_standard.yaml and md_charmm.yaml, no refusal in md_workflow_config.py (DD-200 revised-semantics comment). The body's 'not implemented' wording is historical.

**Status: PROPOSED, design only, not implemented.** No template, schema,
CLI or protocol behavior is changed by this entry. Implementation is
explicitly gated on the user's review of this design, per CLAUDE.md §5's
standing rule that v2's presence on `main` is not license to build on it.

### The question

Protocol v2 is implemented, schema-validated, and reachable from YAML
today, but no shipped artifact mentions it. Should the v1/v2 choice be
made visible in the shipped templates, and if so, how — without changing
the default, and without implying an adoption decision the evidence does
not support?

### What was measured first, because the answer changes the design

The starting assumption was that a v2 YAML interface would need to be
designed. It does not: it already exists and already works. Verified
through the real loader (`load_md_workflow_config`) rather than by
reading the source, on `main` at `1b78e6b`:

| Probe | Result |
|---|---|
| A `protocol.version: v2` config with all eight `v2:` keys set to non-default values | Loads; every key parsed |
| Do those values reach the planner? | `restraint_release_w1` receives `force_constant_kj_mol_nm2 = 1800.0` and `stage_length_ps = 190.0` — exactly the YAML's values, not the defaults |
| An unknown key inside `v2:` | Rejected: `Unknown key(s) ['not_a_real_key'] in 'protocol.v2' section` |
| A non-monotonic release ladder | Rejected: "must be monotonic decreasing (DD-157 §5)" |
| A `v2:` block with `version` left at `v1` | **Loads silently. The block is present and never used.** |

So the schema work is done. What is missing is discoverability, and one
defect-shaped gap (the last row).

### The eight keys stay exactly as they are

`opening_force_constant_kj_mol_nm2`, `restraint_release_ks`,
`rmsd_tolerance_nm`, `stage_sequence` (`6stage_canonical` |
`5stage_fallback`), `solvent_relax_length_ps`, `thermalize_length_ps`,
`density_relax_length_ps`, `restraint_release_window_ps`.

This proposal adds no key, removes no key, and renames nothing. The
existing decision to keep `protocol.v2` a separate closed set rather than
folding it into `protocol.advanced` is endorsed and left untouched: v2's
vocabulary (a restraint ladder, RMSD gates, per-stage lengths) is not
`advanced`'s vocabulary (one key, one v1 `.mdp` field, selected because
the reporting literature treats it as Essential for v1's four-stage
protocol), and merging them would corrupt `advanced`'s closed-set meaning
for v1 users who never touch v2. Each of the eight also passes the
"chosen, not reported" test — a researcher genuinely picks a restraint
strength, a release ladder and stage lengths; they are not incidental
values that merely appear in a Methods section.

### What is proposed

**1. `v1` remains the default.** `_DEFAULT_PROTOCOL_VERSION` stays `v1`.
A config that says nothing about protocol version gets v1, unchanged,
byte-identical to today.

**2. v2 is an explicit opt-in.** The only way to obtain v2 is to write
`protocol.version: v2` deliberately. No CLI flag, no template default, no
inference.

**3. Shipped templates may expose v2 only as commented, documentational
configuration.** The idiom already exists in this schema and is pinned by
`test_advanced_block_with_every_key_commented_is_a_safe_no_op`:
`md_standard.yaml` ships `advanced:` fully commented at the values
already in use, so uncommenting a line unchanged does nothing. Applied
here, a template would carry a commented `# version: v1` line and a
commented `v2:` block at defaults. Uncommenting any `v2:` key unchanged
remains a no-op; the single line that changes behavior is
`version: v2`, which is precisely the explicit opt-in point 2 requires.

**This is discoverability, not adoption.** The commented block exists so
that a user reading the template learns the choice exists and can find
its parameters, not because the project recommends taking it. No shipped
template, CLI default or example will *set* `version: v2` — consistent
with CLAUDE.md §5's existing prohibition, which this proposal does not
seek to relax.

**4. A `v2:` block without `version: v2` is rejected, not warned about.**
This is the measured gap above. A config carrying scientifically
meaningful settings — a restraint ladder, stage lengths — that are
silently discarded is a worse outcome than a refusal: the user has
expressed an inconsistent configuration and believes it took effect. The
refusal belongs with the other closed-set checks in
`_validate_protocol_v2_block`'s caller, and should name both the block
found and the `version` value that made it inert. This follows the
project's standing preference for a loud refusal over a silent no-op, the
same reasoning DD-154 records for `pdb2gmx`'s chain-gap behavior and the
DD-157 correction records for `define = -DPOSRES` on an unrestrained
`.tpr`.

### What this explicitly does not claim

**No claim that v2 is universally superior to v1.** The DD-151 campaign
is complete (39/39 runs), and on DD-151's own pre-registered criterion —
lower ligand-RMSD median *and* materially lower variance — only one of
the five corpus systems (VAL-004) cleanly qualifies. The rest are mixed.
Nothing in this proposal reinterprets that as an adoption decision, and
DD-151's decision rule is untouched.

**The documented rationale is the validated restrained-NPT correction,
not improved trajectory quality.** What is actually established is
parameter-level: `refcoord-scaling = com` is required for the restrained,
pressure-coupled stages, because its absence produced VAL-010's
reproducible `density_relax` failure and its presence reduced
restraint-energy instability across all five corpus systems under
controlled, active-restraint diagnostics (DD-157 addendum, 2026-08-31).
That is an equilibration-stage correctness result. It is not evidence
that v2 yields better biological or trajectory outcomes than v1, and any
user-facing guidance written from this DD must not imply that it is.

**Guidance this supports, stated conservatively:** v1 is the default and
the baseline — appropriate for reproducibility and for comparison with
the original workflow. v2 is available for users who specifically want
the corrected restrained-equilibration pathway, particularly where
pressure-coupled position restraints are in use. Choosing v2 is not
represented as producing better results.

### Scope and sequencing

Implementation is **not** authorized by this entry. On review and
explicit authorization, the change set would be: one commented block in
the shipped template(s), one validation refusal, their tests, and — in
the *same* approved documentation change, never independently — an update
to `docs/MD_YAML_CAPABILITY_MATRIX.md`, whose current "**stay absent**
pending DD-151" recommendation was written while that campaign was live.
That condition is now discharged, but discharged heterogeneously rather
than in favor of adoption; the matrix must be updated to say that, and
must not be edited to read as though DD-151 concluded in v2's favor.

Related: DD-151 (the comparison whose adoption decision stays open),
DD-157 (the protocol and the `refcoord-scaling` correction this
discoverability rests on), DD-138 (`protocol.advanced`'s closed-set
rationale, deliberately not extended here), DD-127 (one YAML vocabulary,
and discoverability as a completion criterion), DD-154 (loud refusal over
silent success).

**DD-200 amendment (2026-08-31) — Protocol v2 is force-field agnostic, so
`md_charmm.yaml` carries the same block; and the block's layout was
reworked after review.**

**Force-field agnosticism, verified rather than assumed.** v2 has no
force-field branch anywhere in its path: `build_plan_v2` resolves policy
through `get_receptor_policy(prepared_system.force_field_family)` — the
identical call v1's `_validate_all_stages` already makes — and
`restraint_generation.py` contains no force-field reference at all, since
restraints are generated from atom indices rather than from typing.
Confirmed behaviorally by loading `md_charmm.yaml` (`force_field_family
= CGenFF`) with `version: v2`: **accepted**, exactly as `md_standard.yaml`
(`GAFF2`) is. v2's only gates are `engine: gromacs` and a complex system.

`md_charmm.yaml` therefore receives the same commented block.
`md_apo.yaml` deliberately does **not**: apo is out of v2's scope, and
loading it with `version: v2` is correctly refused
(*"requires a complex (docked/co-crystallized) system"*). Shipping a
commented block there would advertise a configuration that cannot run.

**Layout, revised on review.** The first implementation put roughly
thirty lines of explanatory prose inline in the `protocol:` section. That
was the wrong call: a reader scanning for a knob has to wade through
justification to reach it, and comment density is a real usability cost
in a file humans skim. The `openmm:` section's existing idiom is the
better model — a terse block where the keys live, and the background
elsewhere.

The block in `protocol:` is now three lines of orientation plus the nine
commented keys, with a pointer to a `PROTOCOL v2` section at the end of
the file carrying what v2 is, when to pick it, and the explicit
non-superiority statement. Same content, same guarantees, roughly a third
of the inline volume. None of DD-200's substantive decisions changed —
v1 still default, still commented-only, still refused without
`version: v2` — and every added template line remains a comment or blank
in both templates, mechanically verified.

**DD-200 amendment (2026-08-31, second) — REVISED SEMANTICS: the `v2:`
block ships as live YAML at its defaults, its presence does not activate
v2, and the "block without `version: v2`" hard refusal is WITHDRAWN.
Design revision; supersedes the corresponding parts of the entry above.
Not yet implemented — recorded for review before any code changes.**

**What is being reversed, and why.** The entry above shipped the `v2:`
block commented out and made an uncommented block a hard error, on the
reasoning that scientifically meaningful settings must never be accepted
and then discarded. On review the owner rejected the commented form as
poor configuration UX: a wall of `#` is not readable, hides the actual
parameter values behind prose, and forces the reader to un-comment
before they can even see what v2 offers.

The replacement keeps the same goal — no silent surprises — but reaches
it by making the *selector* prominent rather than by refusing the block.

**The revised design.**

```yaml
protocol:
  version: v1        # v1 (default) | v2

  v2:                # Only read when version: v2 -- see PROTOCOL v2 below
    opening_force_constant_kj_mol_nm2: 4000.0
    restraint_release_ks: [2000.0, 1000.0, 0.0]
    rmsd_tolerance_nm: [0.2, 0.3]
    stage_sequence: 6stage_canonical
    solvent_relax_length_ps: 250.0
    thermalize_length_ps: 250.0
    density_relax_length_ps: 500.0
    restraint_release_window_ps: 200.0
```

The resulting truth table, which the implementation must satisfy exactly:

| Config | Result |
|---|---|
| no `version`, no `v2:` | v1 (unchanged) |
| `version: v1` + `v2:` block | **v1; the `v2:` block is inert, no error** |
| `version: v2` + `v2:` block | v2, using those values |
| `version: v2`, no `v2:` block | v2, using the code's standard defaults |

**Why the refusal is withdrawn, not merely relaxed.** Under this UX it
would be self-contradictory: the shipped template itself carries a live
`v2:` block with `version: v1`, so the refusal would make Dock2MD's own
default template fail to load. The two decisions cannot coexist, and the
live block is the one the owner chose.

The original concern is answered differently. A discarded setting was
dangerous when the block was invisible and its dependency undocumented —
a user could write one having never seen the selector. Here the selector
sits directly above the block, at the top of the same section, and the
block's own comment states that it is read only under `version: v2`. The
dependency is declared where the user is already looking rather than
enforced by refusal.

**The residual risk, stated rather than hidden.** A user who edits the v2
parameters and forgets to change `version` still gets no effect from
those edits, and now gets no error either. That is a real, accepted
trade: it buys the ability to prepare a v2 configuration while still
running v1, which is a legitimate and common workflow. It is accepted
deliberately, not overlooked.

**Shipping the block at tested defaults is what makes this safe.** Every
value in the block is the same default the code already applies when the
key is absent, so a user who switches `version: v1` → `v2` without
touching anything else gets exactly the standard, validated v2 protocol.
Missing or ignoring a parameter cannot produce a broken run. `version:
v2` with no block at all is equally safe for the same reason.

**Explicitly not doing.** No `enabled:` key and no second selector —
`protocol.version` remains the one and only way v2 is chosen, so there is
nothing that can drift out of agreement with it. The eight-key
`protocol.v2` schema is unchanged: no key added, removed or renamed. This
amendment changes only which of those keys are visible in the shipped
templates, and deletes a validation rule that the previous amendment
added.

**Precision about "v1 unchanged".** v1 *execution* remains byte-identical
— the v2 keys are read by no v1 code path, and the generated `.mdp` for
every v1 stage is unaffected (already verified byte-for-byte across all
four v1 stages). What does change is the *resolved config dictionary*: it
will now contain an inert `v2` mapping for a template-derived v1 run
where previously it contained none. Two existing tests assert the old
shape (`md_standard`'s pinned `cfg.protocol ==` equality, and the
`advanced`-block no-op test's `"v2" not in cfg.protocol`) and must be
updated to match, deliberately and with this amendment cited — not
quietly relaxed.

**Implementation scope, on authorization.** Ship the live `v2:` block in
`md_standard.yaml` and `md_charmm.yaml` (not `md_apo.yaml`, where v2 is
refused); make `version: v1` live at its default alongside it; delete the
DD-200 refusal added in `md_workflow_config.py`; replace its two tests
with tests proving the v2 parameters are genuinely inert under v1 —
asserting on the resolved v1 execution plan, not merely that no exception
was raised; keep the type, monotonic-ladder and unknown-key validation of
the `v2:` block itself, which still applies whenever the block is
present and is what continues to catch typos; and update
`MD_YAML_CAPABILITY_MATRIX.md` in the same change. No protocol-physics
change, no CLI change, no MD.


### Addendum (2026-10-03) — the DD-151 outcome sentence in this entry has no data behind it

"What this explicitly does not claim" above says that on DD-151's criterion
"only one of the five corpus systems (VAL-004) cleanly qualifies. The rest are
mixed." The same sentence reached `docs/USAGE.md` and the `protocol.v2` section
of `docs/MD_YAML_CAPABILITY_MATRIX.md` as a statement of result. Searched for on
2026-10-03 against `origin/main` `50ebad1` and both `experiments/` trees, nothing
backs it:

- **No comparator exists.** DD-157 listed a v1-versus-v2 comparator in
  `validation/` as tooling still to be built. No such code is on `main`; the only
  DD-151 code is the campaign driver, `experiments/run_dd151_v1_v2_experiment.py`.
- **No commit reports a result.** Of the 44 commits whose message mentions DD-151,
  the only one that states an outcome is the commit that introduced the sentence
  (`e985e4f`, 2026-08-31), and it gives no data for it.
- **The primary endpoint was never computed by the package for these runs.** The
  `ligand_rmsd` capability was added on 2026-09-02 (`ada9bf6`), after the campaign
  finished on 2026-08-26. The only `ligand_rmsd.csv` files under either
  `experiments/` tree belong to the October 2026 OpenMM campaign; none is in a
  DD-151 run directory.

The sentence may come from an analysis made in a session and never recorded. If
so it cannot be reproduced from this repository, and it has to be redone before
it is used again.

**What this changes.** The sentence is withdrawn from `docs/USAGE.md` and
`docs/MD_YAML_CAPABILITY_MATRIX.md`, which now say that the campaign has not been
evaluated. It is not replaced by a different result. The entry above is left as
written, because the ledger is append-only. DD-151's decision rule and the
adoption question are untouched and remain the owner's.

---

## DD-201 — [ACCEPTED] Metal-coordination sites: detect, validate, and refuse rather than silently emit an incapable system

**Status note 2026-11-07 (verified against the tree, `225c1409`):** implemented in `metal_coordination.py` (the refusing `gate_structure`, extended by DD-456); the successor metal-model audit named in the body is not done. `ACCEPTED` in the header is historical.

**Status:** **ACCEPTED 2026-09-01, approved for implementation.** The
freeze boundary is ruled (§7: not §5-frozen, but Lane 3) and the Lane 3
scientific gate is passed. The corpus status change in §8 remains its own
decision, to be taken with the implementation. Approval is conditioned on
the capability staying **generalizable**: a VAL-005-specific workaround
would invalidate the exercise.

**Evidence:** `docs/METAL_COORDINATION_AUDIT.md` (2026-09-01), which
re-derives and confirms `docs/VAL-005_REFERENCE_STATE_CURATION.md` §10.
Defect confirmations and the §8 blast radius were verified independently
against source and against every corpus asset.

### 1. The defect

For a coordination-dependent metalloprotein, Dock2MD emits a system that
is internally consistent, passes every check the package performs, and
runs to completion — and in which the ligand–metal coordination that
defines the complex cannot form. `pdb2gmx` renders the metal as a bare
+2 point charge with no bonded terms (audit §3); measured Zn–ligand-N
occupancy across three completed VAL-005 runs is 0.0% at both 2.8 Å and
3.5 Å, against a crystallographic 1.947 Å (audit §2).

The failure is not that the model is nonbonded. A nonbonded ion is a
legitimate published first cut, and DD-111 chose it deliberately and said
so. The failure is that **nothing in the package can tell the difference
between that model succeeding and that model failing**, so the choice is
never surfaced, never validated, and never falsifiable.

Three specific holes, all confirmed in source (audit §4–§5):

- `scan_metal_ions` builds its proximity scan from `ATOM` records only,
  so the docked ligand — written as `HETATM` — is excluded by
  construction. On real 1CIL it reports His94/96/119 and is silent about
  the 1.947 Å ligand contact.
- Its result reaches one caller, which logs it and discards it. No
  coordination observation can gate anything.
- The metal↔ligand `LINK` — the depositor's explicit statement that this
  is a coordination complex — is read and reaches nothing.
  `_find_covalently_linked_keys` retains only the HETATM↔protein-`ATOM`
  pattern, which is **correct for its own purpose**: it exists to find
  covalently-linked HETATMs so they can be excluded from ligand
  selection, and a coordination link is not that. The defect is not a
  wrong filter, and "the LINK parser is broken" would be an inaccurate
  description a maintainer should push back on. The defect is that this
  is the package's only `LINK` consumer, so evidence it legitimately
  discards for its own purpose is collected by no other consumer.

And the corpus oracles assert on residue and heavy-atom counts, which
cannot distinguish a bare point charge from a modelled metal centre. They
detect a zinc that was *deleted*; they cannot detect a zinc that cannot
*coordinate*.

**The precise shape of the gap, stated in the corpus's own terms.** The
corpus already carries NEG-006, "Metal ion with no available
parameters", at `support_status: partially_supported` with
`expected_failure: {class: TOPOLOGY.PARAM_MISSING}`. The audit shows why
that rule can never fire on the real failure: parameters for zinc **do**
exist — `Zn2+_tip3p` is a first-class `amber14sb.ff` ion residue, which
is exactly what made DD-111 cheap. Every rule the package has is
conditioned on parameters being *absent*.

> There is no rule for parameters that exist but cannot represent the
> site.

That sentence is the gap. It is not a missing-parameter problem and it
will not be caught by any amount of strengthening the missing-parameter
path; a parameter set can be complete, valid, and load without error
while being incapable of the chemistry the system is for. DD-201 adds
the missing predicate: not *are there parameters?* but *can the model
in force represent the coordination this system depends on?*

### 2. What this decision is not

**Not a reopening of DD-111.** DD-111 closed a *presence* gap and its
docstring explicitly scoped bonded and cationic-dummy models out as "open,
unimplemented refinements if a real run shows the ion drifting out of its
coordination geometry". That condition has now been met. This is the
successor DD-111 named, not a reversal of it.

**Not zinc handling.** Nothing below names zinc, carbonic anhydrase, or
VAL-005. Every rule is expressed over `constants.METALS` and over
evidence present in the input structure.

**Not a fix that makes VAL-005 pass.** VAL-005 would, under this design,
*refuse* — which is the correct outcome for a system whose coordination
the package cannot represent. Making it run is explicitly not a goal, and
a version of this work that ended with VAL-005 producing a trajectory
should be treated as having gone wrong.

### 3. Governing principle

> Silently producing an unusable metalloprotein system is worse than
> refusing to produce one.

Refusal is the default. Proceeding requires the user to say so.

### 4. Design

**4.1 A coordination site is detected from evidence, not assumed.**

A new module (`metal_coordination.py`) derives, for every single-atom
residue in `METALS` surviving receptor derivation, a `CoordinationSite`
record carrying: the metal identity (chain, resname, resnum, element);
its first-shell donors; and the provenance of each donor.

Donors come from two independent sources, both recorded:

- **Deposited annotation.** Every `LINK` record naming the metal, in
  *either* argument position, against *any* partner record type. This
  repairs the HETATM↔HETATM hole in §1 and is the highest-confidence
  evidence available, because a human depositor asserted it.
- **Geometry.** Heavy atoms of donor elements (N, O, S, Se, and the
  halides) within an element-aware first-shell cutoff, scanned over
  **all** heavy atoms — protein `ATOM`, ligand, and cofactor `HETATM`
  alike. The existing `ATOM`-only scan is the bug; the replacement is
  record-type-agnostic by construction.

The cutoff is derived per metal–donor element pair rather than being one
global number, and the existing 3.0 Å / 5.0 Å heuristics are retained
only for the `isolated` warning they already drive.

**4.2 The discriminator: is the ligand in the first shell?**

This is the single classification that drives every downstream decision,
and it is what makes the capability fire on real coordination-dependent
systems and stay silent on ordinary ones:

- A site with **no ligand atom in its first shell** — a structural
  Ca²⁺, a crystallization Na⁺, a distant Mg²⁺ — is *not*
  coordination-dependent with respect to this calculation. Behaviour is
  unchanged from today: preserve, log, proceed. This is the overwhelming
  majority of metal-bearing systems and they must not regress.
- A site with **a ligand atom in its first shell** makes the system
  coordination-dependent: the interaction under study *is* the metal
  coordination, and a model that cannot represent it cannot answer the
  question being asked.

An ordinary ligand system with no metal at all never reaches this code.

**4.3 The gate.**

When a ligand-coordinating site is detected and the metal model in force
cannot represent it — which today is unconditionally true, since the only
model is the bare nonbonded ion — preparation **refuses**, before any
parameterization or MD is dispatched.

The refusal must name the site, the donors and their evidence, the model
in force, why that model cannot represent the site, and the available
options. It must not be a bare exception. A `Dock2MDError` subclass with
the project's existing `expected`/`found`/`fix_suggestion` shape.

Escape hatch, opt-in and recorded:

| `metal_site.policy` | Behaviour |
|---|---|
| `refuse` (default) | Refuse, as above |
| `acknowledge` | Proceed under the nonbonded model, with a prominent warning, and stamp the run manifest with the acknowledgement and the sites it covers |

`acknowledge` exists because a nonbonded first cut is a defensible
published choice — but it becomes a *choice*, made by a named user and
recorded in provenance, rather than a silent default. There is no
`ignore`.

**4.4 Post-run falsifiability.**

A coordination oracle that measures first-shell occupancy over a produced
trajectory against the site's reference geometry, so that a completed run
can be checked rather than assumed. This closes the hole in §1: a run
that lost its coordination becomes detectable evidence instead of a
plausible-looking result. It reports occupancy and distance
distributions; it does not itself pass or fail a scientific claim.

**4.5 Documentation corrections.**

The claims in audit §5 overstate what DD-111 established and are amended
in the same change: `validation/corpus.yaml`'s VAL-005 rationale,
`VALIDATION_FRAMEWORK.md`'s A11 attribution and its "metal ion present,
no parameters" rule (which is conditioned on *missing* parameters and
therefore never fires on the real failure mode), `DESIGN_NOTES.md`, and
`experiments/VAL-014_AF_CAH2/md_apo_v1.yaml`.

### 5. Metal model — deliberately not selected here

A defensible metal model is required to *proceed* with a
coordination-dependent system; it is not required to *detect* one or to
*refuse* one. Selecting a model now, in the same change that was prompted
by a single failing system, is exactly the failure mode this DD is
constrained against — the selection would be made to make VAL-005 run.

The three candidates are recorded with their published merit so that a
later, separately-evidenced DD can choose among them on the science:

- **Bonded model** (MCPB.py [3]). Explicit bonds, angles and RESP charges
  for the metal centre. Reproduces coordination geometry by construction
  and is the reference treatment where the first shell is known and does
  not exchange. Costs a QM step per site, fixes the coordination topology
  so ligand exchange cannot occur, and requires knowing the correct first
  shell *before* simulating — which is precisely what a benchmark may be
  trying to measure.
- **Cationic dummy atom** (Pang [1]). Four cationic dummies placed
  tetrahedrally around the metal impose the orientational requirement
  while leaving the site formally nonbonded, so ligand exchange remains
  possible. Well established for tetrahedral divalent sites.
- **12-6-4 nonbonded** (Li & Merz [2]). Adds the ion-induced-dipole
  \(1/r^4\) term the 12-6 form omits, reproducing hydration free energy
  and ion–oxygen distance simultaneously for +2 and higher. The smallest
  departure from the current model and the cheapest, but it imposes no
  orientational requirement.

For a tetrahedral divalent site whose first shell is deposited and where
exchange is not the object of study, the cationic-dummy model is the
strongest prior — it enforces geometry without freezing the topology. It
is recorded as a prior, not a decision.

Reference-state chemistry is a separate axis from the metal model and is
**not** decided here: whether a coordinating donor should carry its
metal-associated protonation is the question
`VAL-005_REFERENCE_STATE_CURATION.md` §4 exists to test, and this DD must
not prejudge it.

### 6. Tests, before any benchmark use

The capability must be proven to fire on a real coordination-dependent
system and not to fire on ordinary ligand systems. Written first:

- **Fires.** Real 1CIL: the site is detected, the ligand donor at 1.947 Å
  is in the first shell with both `LINK` and geometric provenance, and
  preparation refuses under the default policy.
- **The specific regression.** The first-shell scan finds a donor written
  as `HETATM`. This is the §1 bug and it gets a test that fails against
  today's `ATOM`-only scan.
- **The dropped `LINK`.** A metal↔ligand `LINK` in either argument order
  is retained.
- **Does not fire — no metal.** Every existing non-metal corpus system
  prepares byte-identically. Regression breadth matters more than depth
  here.
- **Does not fire — metal present, not ligand-coordinating.** **VAL-011**
  (1OYT, thrombin) is a real corpus negative control and no synthetic
  fixture is needed. Measured 2026-09-01: its Na⁺ and Ca²⁺ first shells
  contain only protein backbone carbonyl O and waters (Na⁺: ARG221 O
  2.40 Å, LYS224 O 2.46 Å, four HOH; Ca²⁺: LYS169 O 2.69 Å, THR172 O
  2.65 Å, three HOH), with no FSN atom in either. Its thirteen `LINK`
  records are all metal↔protein or metal↔water and none names the
  ligand. Both metals must preserve today's behaviour exactly.

  **Why that stability is the point, not a coincidence.** The
  classification holds for both `1OYT.pdb` and the water-stripped
  `complex_generic.pdb` — and the water counts genuinely differ between
  them (Na⁺ 4 → 0, Ca²⁺ 3 → 0) while the ligand classification does not
  move. The discriminator is insensitive to *precisely the
  transformation that differs between the two asset forms*. That is what
  makes it safe to gate on rather than merely correct on one file: a
  first-shell rule that counted waters, or that thresholded on
  coordination number, would flip between these two representations of
  the same structure. Asserting this invariance is itself a test.
- **The escape hatch.** `acknowledge` proceeds and stamps provenance;
  the refusal message names site, evidence, model and options.
- **Negative control.** The refusal is a real refusal — exit code and
  error class asserted in isolation, per the `$?`-after-a-pipe rule.

`pytest -m "not slow"` with `PYTHONPATH=$PWD/src`. The two known
`test_execution_preferences.py` failures (DN-011) are unrelated and out
of scope.

### 7. Freeze boundary — RULED: not frozen, but Lane 3

Ruled 2026-09-01, on review of the audit.

**Not §5-frozen.** §5 names `simulation_engine.py`,
`execution_policy.py`, `mdp_generator.py`, `*.mdp.j2`,
`restraint_generation.py`, `validation/protocol_identity*.py`,
`md_resume.py`, and topology generation. This design touches none of
them. Its footprint is a new `metal_coordination.py`, the
`scan_metal_ions`/`filter_out_ligand_lines` pair in
`md_receptor_extraction.py`, a second `LINK` consumer, an MD-workflow
config key, and docs. `md_receptor_extraction.py` derives the receptor
PDB upstream of `pdb2gmx` — it is *input preparation*, not topology
generation.

**The distinction that resolves the caution.** The concern was that a
gate feeding a frozen stage changes that stage's behaviour. It does not:
a refusal gate leaves the generated topology **byte-identical for every
system that still passes**. It changes which systems are accepted, not
what is produced for an accepted system. That is a scope change, not a
protocol change, and the freeze is about protocol.

**But it is squarely Lane 3** under AI_GIT_POLICY — scientific behaviour
and validation-corpus interpretation — so it needs the scientific
decision gate. That gate is this DD. Implementation is therefore blocked
on approval of DD-201, **not** on a §5 exception, and no §5 exception
should be requested for it.

### 8. Corpus consequence — VAL-005's recorded status must change

`validation/corpus.yaml` records VAL-005 as `status: validated`,
`support_status: fully_supported`, `regression_permanent: true`. Under
this design VAL-005 **refuses**. That is a direct contradiction inside a
file CLAUDE.md §2 makes authoritative over all prose about the corpus,
and it cannot be left to be discovered later. Implementation must
therefore include the corpus status change, and that change is **its own
Lane 3 decision** — recorded here as a required part of the work, not
pre-decided.

What "validated" meant for VAL-005 was that the metal survived
preparation, which is true and remains true. What it did not mean, and
was read as meaning, is that the coordination was represented. The
amended record has to separate those two.

**Blast radius — measured, not estimated (2026-09-01).** Across every
`inputs/*.pdb` in `validation/systems/`, exactly two systems carry a
metal in `METALS`:

| System | Metals | Ligand in first shell? | Gate |
|---|---|---|---|
| VAL-005 (1CIL) | Zn²⁺ | **Yes** — ETS `N13` 1.947 Å, `O11` 2.935 Å; deposited `LINK` | **refuses** |
| VAL-011 (1OYT) | Na⁺, Ca²⁺ | No — backbone carbonyl O and waters only | proceeds unchanged |

`metal_complex` appears three times in the whole corpus, all three
VAL-005's His94/96/119. So the gate would refuse VAL-005 and nothing
else currently in the corpus, and VAL-011 doubles as the real negative
control §6 requires.

### 9. Successor — the Zn²⁺ model audit, scoped here so it is not lost

DD-201 gives Dock2MD the ability to *refuse*. It does not give it the
ability to *proceed*. A defensible metal model is the successor work,
and it is a **literature audit first, with no implementation and no MD**
— covering validated bonded, cationic-dummy and 12-6-4 approaches,
compared on scientific validity, compatibility with the actual
GROMACS/ACPYPE workflow, reproducibility, and implementation burden.
Li & Merz is one input, not the presumed answer.

Two hard constraints, recorded now because they are worthless if written
after the comparison starts:

1. **Acceptance criteria are pre-registered.** Distance, coordination
   occupancy, coordination number, His94/96/119, and tetrahedral angles,
   with thresholds fixed *before* candidates are compared — so the model
   is selected against stable criteria rather than criteria that drift
   toward whichever candidate is winning. The two crystal structures give
   a tolerance *window*, not a point: 1CIL 1.947 Å with angles
   100.7–115.8°, and 6BC9 1.985 Å. Thresholds come from that spread.
2. **No model is selected because it makes VAL-005 run.** If a pilot
   fails the pre-set criteria, that is a reportable result about
   metal-site MD in automated pipelines — not a signal to adjust the
   model or the criteria.

Leverage that exists before any new compute:
`run_output_v1_dd151_replica_05/prep/` is a controlled testbed — swapping
only the zinc parameters and re-running `grompp` holds box, ions,
solvation, protocol and seed identical. The negative-control baseline is
already measured (4.165–4.241 Å at 0.0%, three runs); all 24 existing
trajectories use that same model, so they replicate the baseline rather
than adding information and must not be re-measured. Two near-zero-cost
filters precede any dynamics: `gmx dump -s` on the compiled `.tpr` to
confirm the candidate's bonded/dummy terms actually instantiated — DD-157
discipline, since a directive in an input file is not proof of a term in
the compiled system — and an EM-only run to check whether crystal
coordination survives minimization. A model that cannot hold the site
through EM will not hold it in dynamics, and that filter alone may
eliminate candidates.

Sequence: implement DD-201 with tests → model audit with pre-registered
criteria → EM/`tpr` screening on the existing prep → short pilot → long
run only if the pilot passes on its own terms.

### 10. VAL-005's role

VAL-005 is an **external validation case** for this capability, never its
motivation. The capability is specified from the general defect —
coordination evidence discarded, coordination never validated,
incapable systems emitted silently — and VAL-005 is the system that
demonstrates the detector fires correctly. The publication benchmark
blocked on this work remains blocked until the metal model question in §5
is settled on its own evidence.

---

## DD-202 — [IMPLEMENTED] `METALS` is incomplete, and DD-201's gate inherits the gap

> **Status corrected 2026-09-04.** The marker above read `[PROPOSED]`.
> The set is now versioned, widened from 12 names to 56, and checked
> against the force field by a test rather than against prose — see the
> amendment at the end of this entry, which also records why §5's
> preferred direction (2) was rejected.

**Status:** PROPOSED. No implementation. Found while implementing DD-201;
deliberately kept out of that change's scope.

**Evidence:** measured 2026-09-01, this ledger entry's own §2.

### 1. The defect

`constants.METALS` ships twelve residue names:

```
CA CD CO CU FE HG K MG MN NA NI ZN
```

`md_receptor_extraction.py`'s own DD-111 docstring documents fourteen,
naming `FE2` and `CU1` explicitly as preserved and stating that the set
matches "GROMACS's own bundled `amber14sb.ff` `[ ZN ]`-style single-atom
ion residue entries exactly". Both `FE2` and `CU1` are absent from the
code. The documentation and the constant disagree, and the code is the
side that is wrong: `FE2` and `CU1` are real, current PDB chemical
component IDs for Fe(II) and Cu(I), used by real depositions.

The consequence is the exact defect DD-111 was created to close, still
live for those two names: a structure that deposits its iron as `FE2`
has that iron **silently stripped** during receptor derivation.

### 2. Measured

Built with exact wwPDB column offsets (a first attempt with
hand-spaced columns misread `FE2` as `FE` and had to be discarded — the
residue-name field is columns 18-20 and eyeballing it is not reliable):

| Residue | Survives receptor derivation | DD-201 gate detects coordination |
|---|---|---|
| `ZN` | yes | yes |
| `FE` | yes | yes |
| **`FE2`** | **no — silently stripped** | **no** |
| **`CU1`** | **no — silently stripped** | **no** |

### 3. The part that matters most: DD-201 inherits the blind spot

`metal_coordination.detect_coordination_sites` keys off the same
`constants.METALS`. So for `FE2` and `CU1` the new gate **does not
fire** — a coordination-dependent Fe(II) site is neither preserved nor
refused. The system is silently built without its metal, which is
precisely the outcome DD-201 exists to prevent.

This is a finding about DD-201's own design, not only about the
constant. A capability whose scope is defined by a single hand-maintained
set is exactly as complete as that set, and nothing in the package
detects when the set is wrong. Any fix must address that, not merely
append two strings — otherwise the next missing ion reproduces this
entry.

### 4. What O3 does, and why it is the right shape

`validation/phase1/entry_points.py` defines its own `_METAL_IONS`,
independently, and it **does** include `FE2` and `CU1` (along with
`MO`, `W`, `V`, `SR`, `BA`, `AL`, `PT`, `AU`, `AG`, `LI`, `CS`, `RB`).
Its comment states the reason, and it anticipated this situation
exactly:

> Deliberately defined here rather than imported from
> `dock2md.md_receptor_extraction.METALS` [...] The canonical reference
> must not depend on the software under test: if Dock2MD's list were
> missing an element, a shared definition would drop the same ion on
> both sides and O3 would pass by construction. An independent list is
> the whole point of a reference, and a disagreement between the two is
> a finding rather than a bug in this file.

So the oracle is architecturally capable of catching this loss, and the
decision to keep the reference independent is vindicated. **Do not
"fix" DD-202 by making the two sets share a definition** — that would
convert a detectable defect into an undetectable one.

The reason it has not caught it is coverage, not capability: no corpus
system deposits `FE2` or `CU1`. Across every
`validation/systems/*/inputs/*.pdb`, the only metals present are
VAL-005's Zn and VAL-011's Na and Ca.

### 5. Shape of the remedy, not yet decided

Three candidate directions, to be chosen on review rather than here:

1. **Complete the set** against the force field actually in use, and add
   a test asserting `METALS` agrees with the bundled `amber14sb.ff` ion
   residues — so the constant is checked against ground truth rather
   than against a docstring.
2. **Derive rather than maintain**: read the supported ion residues from
   the force field at run time. Removes the hand-maintained set as a
   failure mode entirely, at the cost of a force-field read.
3. **Fail loudly on the unknown**: a single-atom `HETATM` whose element
   is metallic but whose residue name is unrecognised is already
   reported by `_UNSUPPORTED_METAL_ELEMENTS`, but only as a warning, and
   `FE2`/`CU1` do not reach it because their *element* is known. Widen
   the unrecognised-ion path so an unmodellable metal cannot leave
   silently.

(1) is the smallest fix and leaves the class of defect open. (2) is the
only one that removes the failure mode rather than patching an instance
of it. Whichever is chosen, the corpus needs a system that actually
deposits a non-canonical metal residue name, or this stays untested.

### 6. Scope

Not folded into DD-201. That change is a coordination gate; this is the
ion inventory it is scoped by. They interact — §3 — but fixing an
incomplete constant inside a change about coordination would blur what
each was validated against.

### DD-202 amendment (2026-09-04) — implemented as a versioned, force-field-checked set; runtime derivation considered and rejected

Implemented. `METALS` goes from 12 names to **56**, is now **versioned**,
and is **re-derived from the force field by a test** rather than
maintained against a docstring. 10 new tests,
`tests/unit/test_dd202_metal_coverage.py`. Full suite **4008 passed, 28
skipped, 0 failed** (`pytest -m "not slow"`, `PYTHONPATH=$PWD/src`)
against a 3998-test baseline on the same checkout — the ten new tests,
zero regression from the widening.

### Which of the three candidate remedies, and why not the one this DD preferred

This entry's §5 offered three directions and noted that **(2) derive
rather than maintain** "is the only one that removes the failure mode
rather than patching an instance of it". Direction (2) was built out on
paper and **rejected**, on a ground that only became visible once the
consumer's requirement was known:

**A runtime-derived set is less reproducible, not more.** Reading the
supported ion residues from the installed force field at run time makes
the scope of a scientific gate depend on which GROMACS happens to be on
the machine. Two runs months apart, or on two machines, would then be
scoped differently with nothing recording that they were — which is the
precise failure `VALIDATION_FRAMEWORK.md` §19 describes and which the
DD-213 benchmark independently asked to be protected from: a `pass` on a
metal-proximal system means a materially different thing depending on
whether the gate could see that metal, so an undated set makes
incomparable numbers look comparable.

So the fix takes **(1)'s frozen set plus (1)'s force-field test**, and
adds the versioning that neither direction included:

- the set is a constant, so a run's scope is fixed and recordable;
- a **test** re-derives it from `amber14sb.ff`'s own `ions_*.itp` files
  and fails if the two disagree — which is what actually closes §3's
  complaint that "nothing in the package detects when the set is wrong",
  without making run-time behaviour depend on the local install;
- coverage is **versioned with history**, so the question a result
  consumer actually has is answerable.

### The version contract

```python
METALS_COVERAGE_VERSION = "2"
METAL_COVERAGE_HISTORY = {"1": <the DD-201-era twelve>, "2": <current>}
metal_coverage(version=None) -> frozenset
metal_was_covered(residue_name, version=None) -> bool
```

`_METALS_V1` is frozen and must never be edited: it is the record of
what every version-1 result was scoped by. `metal_was_covered("FE2",
"1")` is `False` and `metal_was_covered("FE2", "2")` is `True`, which is
exactly the distinction that makes two runs comparable or not. A test
pins that history is append-only — coverage may widen, but a name that
was in scope at some version may never leave it, or a recorded result
becomes unreadable. An unknown version raises rather than falling back
to the current set: a caller asking about a version this build does not
know must not be told "covered" on the strength of a newer one.

### Why the whole force-field set, and not a curated list of plausible metals

56 names includes lanthanides and actinides that no realistic deposition
in this project's domain will carry. That is deliberate. Membership is
now an **objective, re-checkable property** — "a single-atom ion residue
the bundled amber14sb.ff defines a `[ moleculetype ]` for, whose element
is a metal" — and a curated "biologically plausible" list would
reproduce precisely the failure mode this entry documents, with better
taste and the same outcome. The v1 set was a curated list of plausible
metals. It is how `FE2` went missing.

The six single-atom ion residues the force field defines that are **not**
metals — `F`, `CL`, `BR`, `I`, `H3O`, `NH4` — are named in an explicit
`NON_METAL_MONATOMIC_IONS` constant so the exclusion is a stated,
testable decision. A test asserts each is still defined by the force
field, so the exclusion cannot become silently vacuous.

### Measured, and a nuance worth recording

All 12 v1 names are present in the force field, so nothing had to be
removed — the set was incomplete, never wrong. Of the union across the
six bundled water models (62 single-atom ion residues), five are
water-model-specific: `AG`, `CU1`, `H3O`, `NH4`, `TL`. **`CU1` — one of
this entry's two headline cases — is defined in `ions_tip3p.itp` and not
in every water model.** The union is used rather than the intersection,
deliberately: preserving an ion that the chosen water model cannot
parameterize produces a loud `pdb2gmx` failure, while stripping it
produces the silent wrong system this entry exists to stop. DD-154's
lesson — the loud failure is the only thing preventing the silent one.

### §4's warning was heeded

`validation/phase1/entry_points.py`'s independent `_METAL_IONS` is
**not** touched and does **not** import from `constants`. This entry is
explicit that making the two share a definition "would convert a
detectable defect into an undetectable one", and that remains true: the
O3 oracle's value is that it can disagree.

### Two documentation defects corrected

- `md_receptor_extraction.py`'s DD-111 docstring enumerated fourteen
  names and asserted the set matched the force field "exactly". It did
  not, and naming `FE2`/`CU1` there while they were absent from the code
  is how the gap survived review. The enumeration is **removed** rather
  than corrected — an inventory in prose is the thing that drifted, and
  the test is now the statement of record.
- `_UNSUPPORTED_METAL_ELEMENTS`'s comment described its contents as
  metals "Dock2MD does not model", which the widening makes false for
  about thirty of them. Re-documented as what it now is: a net under the
  name-based set, catching a metal element deposited under a residue
  name `METALS` does not recognise. The overlap is harmless because
  `scan_metal_ions` tests `resname in METALS` first and only falls
  through on the else branch — verified, not assumed.

### A third and fourth hand-maintained metal set, found while doing this

§3 says "a capability whose scope is defined by a single hand-maintained
set is exactly as complete as that set". There are more than one.
`parser.py` imports `constants.METALS` and then **shadows it twice with
function-local sets of its own** (lines 770 and 820), both of which
include `CL` — a halide — and both of which are matched against the
*element* field rather than the residue name, unlike the canonical set.

Checked before reporting: both are indented inside `_parse_pdb` and
`_parse_pdbqt`, so they are local shadows and do **not** clobber the
module-level import that line 1329 uses. **No active defect** — the
values feed informational `has_metals` flags only. Recorded because a
third and fourth divergent copy of the concept is exactly the shape §3
warns about, and because a future reader who sees `METALS` in
`parser.py` will reasonably assume it is the canonical one.

### Still open

- **§5 option 3, the refusal.** `_UNSUPPORTED_METAL_ELEMENTS` still
  warns rather than refuses, and is still hand-maintained, so a metal
  that is in neither set still leaves silently. Widening that into a
  refusal is a behavioural change to a scientific gate and is
  deliberately not made here. **Measured 2026-10-25** (addendum below):
  the refusal would refuse nothing that exists, and the recommendation
  is to scope it on coordination rather than on mere presence.
- **Corpus coverage.** §5's closing line stands unaddressed: no corpus
  system deposits `FE2`, `CU1`, or any non-canonical metal residue name,
  so the widened coverage is checked against the force field but not
  exercised end-to-end by a real system. Across every
  `validation/systems/*/inputs/*.pdb` the only metals remain VAL-005's
  Zn and VAL-011's Na and Ca.
- **Other force fields.** The test checks `amber14sb.ff`. CHARMM36 ships
  a different ion set, and `METALS` is currently force-field-agnostic in
  a way that is now explicitly checked against exactly one of them.

### Addendum (2026-10-25): section 5 option 3 measured -- the refusal would refuse nothing that exists, and should be scoped on coordination

NEG-006 (DD-430) is the regression check this section's option 3 needs, and it still fails on `main` (`fcc1c06`): a molybdenum ion 2.4 A from a CYS SG is stripped from the derived receptor with a log warning only. This addendum measures what a refusal would actually do, so the choice can be made on numbers rather than on the shape of the risk.

**The path today.** `scan_metal_ions` puts the ion in `unsupported` -- its element `MO` is in `_UNSUPPORTED_METAL_ELEMENTS` (48 names) while its residue name `MO` is not in `METALS` (56 names) -- and `_report_metal_scan` warns. `filter_out_ligand_lines` then strips it, because preservation is name-based (DD-111). Nothing refuses, so the system is built without its metal and the run's record says only that a warning was logged.

**Measured corpus impact.** Every PDB in the working tree and the canonical MD inputs plus `validation/systems` were scanned per single-atom `HETATM` residue, each classified as preserved (`resname in METALS`), warned-and-stripped, or silent (a metallic element in neither set). The metal/non-metal split uses a chemistry classification held independently of Dock2MD's own sets, so the scan can disagree with the package the way section 3 asks an oracle to.

| Scope | Files | Preserved | **Would newly refuse** | Out of scope (nonmetal) |
|---|---|---|---|---|
| Canonical MD inputs + `validation/systems` | 1,114 | 12 (`ZN` x6, `CA` x3, `NA` x3) | **0** | 2,427 |
| Every PDB in the working tree | 2,230 | 165 (`ZN` x91, `CA` x37, `NA` x37) | **0** | 43,689 |

So a refusal is a **pure safety net**: it changes the behaviour of no input that exists, including none of the files recorded evidence was gathered from. The preserved ions are `ZN`, `CA` and `NA`, all inside `METALS`, and are unaffected.

**What the refusal would not fix by itself.** `_UNSUPPORTED_METAL_ELEMENTS` is itself hand-maintained, and the comment beside it says so: a metal whose *element* is missing from that set leaves **completely silently** -- no warning, no strip notice. Widening the refusal on membership in a hand-maintained set would reproduce section 3's failure mode with better taste, which is precisely what this entry's amendment rejected for `METALS`. The refusal must therefore be scoped on the element being metallic, with that classification frozen, versioned and re-derived by a test, the way `METALS` now is.

**The options, with what each does to NEG-006 and to a real input.**

1. **Refuse every unrecognised metallic ion.** A single-atom `HETATM` whose element is metallic and whose residue name is not in `METALS` is refused, naming residue, chain, resnum, element and the putative coordinating residues `scan_metal_ions` already computes. NEG-006 passes. Corpus: 0 newly refusing. A user carrying a crystallization artifact they do not want is blocked.
2. **Refuse only a coordinated one** (recommended). The same, but only when a protein atom falls within `_COORDINATION_CUTOFF_A` (3.0 A). NEG-006's ion is 2.4 A from CYS SG, so it still refuses and the control still passes, while an isolated ion stays a warning. This scopes the gate on the property that makes the loss matter -- a coordinated metal is part of the binding site, an isolated one is a likely artifact -- and it is the smallest behavioural change that closes the class rather than an instance.
3. **Document and leave.** USAGE and the card state the limit. NEG-006 keeps failing and stays pinned as the regression check for a future change. The silent wrong system stays reachable for any input that carries one.
4. **Preserve instead of refuse.** Widen `METALS` so the ion is kept and `pdb2gmx` refuses if it cannot parameterize it -- DD-154's lesson, and this amendment's stated reason for using the force-field union rather than the intersection. But `METALS` is scoped to what the bundled `amber14sb.ff` defines and `MO` is not among its 56 names, so this is a force-field-coverage decision rather than a section 5 option.

**Recommendation: option 2**, with two conditions that apply to option 1 as well.

- **Scope the metal test on derived chemistry, not a hand-maintained set.** `_UNSUPPORTED_METAL_ELEMENTS` is re-derived by a test from the force field and a frozen element classification, in the pattern this amendment established for `METALS`; otherwise the widened refusal inherits the blind spot it is meant to close.
- **Name an escape hatch.** The repo's precedent is an explicit opt-in recorded as output-changing (`structure.allow_salts`, and `resume.py`'s list of output-changing flags), so the field would be recorded for resume compatibility and the refusal would name it, the way DD-311's refusal suggests loop modelling or `TER`.

Either option is Lane 3: it changes what complex and apo mode do with such inputs, so the corpus check above is the required evidence and `preparation_engine.py` stays untouched (CLAUDE.md section 5). The choice is the owner's; NEG-006 is the regression check and is already in place, so the change is verifiable the day it is made.

## DD-203 — [IMPLEMENTED — Phase 1] No shipped path builds a biological assembly: the correct input is refused, the wrong one is accepted silently

> **Status corrected 2026-09-04.** The marker above read `[PROPOSED]`.
> The title states the defect **as found**; it is no longer true of the
> package. The `**Status:**` line and the `grep -ril biomt src/` evidence
> in the body below are preserved as written and are both now stale. See
> the reconciliation amendment at the end of this entry.

**Status:** PROPOSED — diagnosis only, no implementation. Raised as a
**blocking OPEN item** against the UOX benchmark
(`docs/UOX_BENCHMARK_PREREGISTRATION.md` §9), because that benchmark
cannot be validly constructed through the current package path.

### What was found

The UOX benchmark requires a dimer. This is not a preference: the active
site of PDB 4N3M is interfacial, and the pre-registration's §2 states a
monomer model is invalid. Measured independently while enumerating the
expected interaction set (DD-203's sibling work, `652d4dc`), the
neighbouring protomer contributes `TYR8, ILE54, ALA56, THR57, ASP58`
within 5 Å of the ligand, and one of the six pre-registered hydrogen
bonds — **H6, `THR57(B).N → AZA.N7` at 2.88 Å** — exists *only* across
that interface. Thr57 also forms one wall of the site the mechanism uses
for O₂.

4N3M's asymmetric unit contains **one** protein chain. The dimer exists
only after applying the `REMARK 350` BIOMT operators.

**`grep -ril biomt src/` returns nothing.** There is no assembly
expansion anywhere in the package.

The two inputs a user would reasonably try both fail, in opposite and
individually reasonable ways:

- **The asymmetric unit** (`4N3M.pdb`, one chain, one MODEL) is
  **accepted without comment** and builds a *monomer*. Nothing in the
  package knows a dimer was required, so half the active site — the
  entire copy-B contribution, H6 included — is simply absent from the
  system. No gate fires.
- **The RCSB-prebuilt assembly** (`4N3M.pdb1`) is **loudly refused**:
  `receptor_ligand_extraction.py:423` raises *"carries 4 MODEL records --
  automatic receptor-embedded ligand detection requires exactly one
  structure/pose."*

That refusal is correct and should stay. Verified by download, RCSB
encodes this assembly as four `MODEL` records in which **every copy
carries chain ID `A`, with identical atom serial numbers and identical
residue numbers**. Accepting that file would make the canonical
`CHAIN:RESNAME:RESNUM` selector (DD-109, DD-122, DD-145) match **four
different ligands** for `A:AZA:401` — precisely the identifier ambiguity
those decisions exist to prevent, and the same two-halves selector defect
recorded before. Most readers would also treat the MODELs as trajectory
frames rather than chains.

So the net position is the bad one: **the scientifically correct input is
rejected, and the scientifically wrong input is accepted silently.**

### Why this is a defect and not a missing feature request

This is the DD-201 shape. There, `pdb2gmx` emitted a catalytic zinc as a
bare +2 point charge and the coordination that defined the complex could
not form — and the defect was never that a nonbonded ion is the wrong
model, it was that *nothing in the package could tell the difference
between that model succeeding and that model failing*.

Here likewise: building a monomer from a single-chain deposit is a
defensible default for most entries. The defect is that when the
biological unit is load-bearing, nothing surfaces the choice. The system
is silently a different system, and every downstream number — occupancy,
ligand RMSD, the arm comparison — is computed faithfully on the wrong
model.

It is worse than DD-201 in one respect. A missing coordination shows up
as 0.0% occupancy if someone looks. A missing protomer removes the
*partner atoms themselves*, so an interaction that cannot form is
indistinguishable from one the run never had a chance to form.

### Scope of the claim

This is **not** limited to the UOX benchmark. Any deposit whose
biological unit requires symmetry expansion is affected. The corpus's
existing multichain rule is framed around "a PDB entry with more than one
chain" (`docs/VALIDATION_CORPUS.md` §VAL-006) — a framing that is correct
for the entries selected under it, all of which ship their chains
explicitly, and which simply does not reach entries whose second chain
exists only under BIOMT. VAL-006 is not wrong; its scope never included
this case.

### Consequence for the benchmark — blocking

Under the standing rule that validation must run through shipped
templates and shipped paths, hand-assembling the dimer with an ad-hoc
script and calling the result a Dock2MD validation is exactly the
off-repo workaround pattern that previously hid three real package
defects (`build_clean_dirs` → DD-185). It is therefore **not** available
as a way to keep the benchmark moving.

Qualification and production must not proceed until the scope of a fix is
decided. Recorded against the pre-registration as a blocking OPEN item.

### Not decided here

Whether to implement, and how far. Expansion is mechanically simple;
the questions that need answering first are whether a general
implementation can assign copy identities without reintroducing the
ambiguity above, and whether selecting a *subset* of an assembly (the
A+B dimer rather than the deposited tetramer) is a mechanical step or a
scientific choice that must be stated rather than inferred. Deliberately
left open.

### Evidence

- `grep -ril biomt src/` → no hits; only `docs/` prose.
- `4N3M.pdb`: 5,100 atoms, one chain, one MODEL, four BIOMT operators.
- `4N3M.pdb1`: 20,400 atoms, four MODELs, all chain `A`, duplicate atom
  serials and residue numbers (verified by download).
- Copy-B contribution and H6 geometry: `652d4dc`,
  `experiments/UOX_4N3M/derive_expected_interaction_set.py`.
- Refusal site: `src/dock2md/receptor_ligand_extraction.py:423`.

### DD-203 reconciliation (2026-09-04) — Phase 1 shipped; this entry's headline evidence has since inverted

Phase 1 of this entry's fix merged two days after the entry was written,
and the status marker was never moved. It has been corrected to
`[IMPLEMENTED — Phase 1]`; nothing above was rewritten or removed. The
header read, verbatim:

> `## DD-203 — [PROPOSED] No shipped path builds a biological assembly: the correct input is refused, the wrong one is accepted silently`

and the `**Status:**` line in the body still reads "PROPOSED —
diagnosis only, no implementation". Both are preserved as the record of
what was true when the defect was found. Neither is true of the package
now.

**The headline evidence has inverted.** This entry rests on one check:
"`grep -ril biomt src/` returns nothing. There is no assembly expansion
anywhere in the package." That grep now returns
`src/dock2md/biological_assembly.py` and `src/dock2md/cli/reconstruction.py`.
This is worth stating loudly rather than quietly amending, because a
single grep is exactly the kind of evidence a later reader re-runs to
confirm a DD is still live — and re-running it now gives the opposite
answer to the one printed in the entry above.

**What shipped.** PR #75, "DD-203 Phase 1 — biological-assembly expansion
with explicit chain subsetting", merged 2026-09-02T10:53:44Z, merge
commit `62db7c2`. Verified against `origin/main` at `34117a4`:

- `src/dock2md/biological_assembly.py` — applies `REMARK 350` BIOMT
  operators.
- `dock2md expand-assembly` (`src/dock2md/cli/reconstruction.py:676`) —
  expansion is an explicit upstream command, never a side effect of
  loading a config or running a pipeline.
- `receptor_assembly:` in the workflow schema
  (`workflow_config/schema.py:138`, `loader.py:383`), with `keep_chains`
  **required** whenever the block is present — no default. The block is a
  declaration the loader verifies against the receptor file's own
  provenance, so a config claiming chains A+B over a monomer on disk is
  refused rather than producing a confident, fully-reported run on the
  wrong system.
- `tests/unit/test_biological_assembly.py` — 26 tests, every structure a
  small synthetic PDB; no docking engine, no MD, no network.

**The refusal this entry said should stay, stayed.** The multi-MODEL
guard at `receptor_ligand_extraction.py:424` is untouched and is now
pinned by `test_receptor_ligand_extraction_still_refuses_multi_model`.
Rather than relaxing it, expansion emits a **single-MODEL file whose
chain IDs are unique by construction**, which the existing receptor path
consumes unchanged. The `CHAIN:RESNAME:RESNUM` ambiguity this entry
warned about (DD-109 / DD-122 / DD-145) is therefore avoided by
construction, not by exception.

**This entry's "Not decided here" questions were both answered, and
answered in the direction the entry pointed.** It left open "whether a
general implementation can assign copy identities without reintroducing
the ambiguity above" — yes: the identity operator keeps the deposited
chain IDs and every other operator draws the next unused ID walking BIOMT
serials in ascending order, deterministically. And "whether selecting a
*subset* of an assembly… is a mechanical step or a scientific choice that
must be stated rather than inferred" — it was resolved as a scientific
choice that must be stated: `keep_chains` has no default, and there is no
distance rule anywhere in the module, tested from both sides (a distant
chain is kept when named; a near chain is dropped when not).

**Verified on the real structure**, per PR #75: expanding 4N3M gives
`A = BIOMT 1, B = 2, C = 3, D = 4`, and the A+B dimer reproduces the
pre-registered geometry exactly — `THR57(B).N → AZA.N7` at 2.88 Å and
`ARG176(A).NH1 → AZA.N3` at 3.00 Å.

**What this reconciliation does not claim.** It does not close the
blocking OPEN item this entry raised against
`docs/UOX_BENCHMARK_PREREGISTRATION.md` §9. That item belongs to the
pre-registration and is its owner's to close under its own amendment
rule; this ledger can record that the package gap is filled, and nothing
more. Note also that PR #75's own description states the UOX benchmark
"remains blocked — this is one of the two gates it needs", the other
being DD-204 — which has since also merged (see its own reconciliation
below).

## DD-204 — [IMPLEMENTED — Phase 2 + follow-up] Interaction occupancy is scored against the trajectory's own frame 0, never against an externally defined experimental set

> **Status corrected 2026-09-04.** The marker above read `[PROPOSED]`.
> The `**Status:** PROPOSED — diagnosis only, no implementation` line in
> the body below is preserved as written and is now stale: both
> diagnosed halves shipped in PRs #76 and #78. See the reconciliation
> amendment at the end of this entry.

**Status:** PROPOSED — diagnosis only, no implementation. A scientific
analysis capability gap, not a blocker for system construction (that is
DD-203).

### What was found

`docs/UOX_BENCHMARK_PREREGISTRATION.md` §7 defines primary endpoint 1 as
occupancy of the **experimentally supported** protein–ligand
interactions. `docs/UOX_EXPECTED_INTERACTION_SET.md` (`652d4dc`) fixes
that set at atom level, in advance, from neutron-derived geometry.

Nothing in the package can score against it. Two independent reasons.

**1. The reference is the trajectory's own first frame.**
`TrajectoryInteractionAnalyzer` folds each frame's PLIP output into an
`InteractionFingerprint` and compares it "against a fixed reference
frame's fingerprint" — `reference_frame: int = 0`. That measures
*retention relative to where this simulation happened to start*, which is
the minimised and equilibrated model, not the crystal.

For a two-arm chemistry-fidelity comparison this is not a weaker version
of the right measurement; it is a different one. If conventional
preparation shifts the interaction pattern before dynamics begins, each
arm is scored against **its own** starting point, and both arms can
report high retention while retaining *different sets*. The endpoint
would be satisfied by an arm that faithfully preserved the wrong
structure — the exact unfalsifiability the pre-registration's ordering
discipline exists to prevent.

**2. Occupancy is resolved to residue, not to atom.**
`interaction_occupancy.py` (DD-100 Tier B) already produces the right
*shape* of output — per-residue, per-interaction-type occupancy such as
`LYS42 / hydrogen_bond / 91%`. But it derives its keys by reversing
`fingerprint.canonical_feature_key`, whose format is
`"{chain}:{resname}{resnum}:{interaction_type}"`. Atom identity is
discarded at that layer.

The consequence is specific and serious for this benchmark. Two of the
six pre-registered hydrogen bonds are **both** Arg176 hydrogen bonds:

- H1 — `ARG176(A).NH2 → AZA.O2`, 2.84 Å
- H5 — `ARG176(A).NH1 → AZA.N3`, 3.00 Å

Both collapse to the single feature `A:ARG176:hydrogen_bond`. H5 is the
structurally obvious anchor precisely *because* it is the one that
inverts under a neutral ligand — N3 can only accept while deprotonated —
and it is the one the current occupancy path **cannot distinguish from
H1**. A run could lose the anchor entirely and report unchanged Arg176
occupancy.

### The data is not missing — it is dropped

`InteractionRecord` (`interaction_dataset.py`) already carries
`protein_atom_ids` and `ligand_atom_ids`, populated from PLIP and written
to `interactions.csv`. Atom-level identity survives normalisation and is
lost only when the fingerprint feature key is built.

That distinction matters for the eventual fix: this is an aggregation gap,
not an instrumentation gap. No new PLIP calls, and no second analyzer —
`TrajectoryInteractionAnalyzer` should remain the single source of truth
for what exists in each frame, as its own docstring and DD-100 Tier B's
design both insist.

### Blast radius constraint on any fix

`canonical_feature_key` has **40 references across six modules**
(`retention.py`, `fingerprint_dataset.py`, `ranking.py`,
`interaction_occupancy.py`, `trajectory_interactions.py`,
`fingerprint.py`), and its format is load-bearing for Jaccard similarity,
retention comparison, the ranking fingerprints and the frozen DEKOIS
`interactions.csv` corpus. DD-191 already had to repair identity bugs in
this key.

**Changing it is therefore not the fix.** Any atom-resolved key must be
*additive*, leaving existing behaviour byte-identical. Recorded here so
the constraint is not rediscovered during implementation.

### What a correct measurement would have to report

Stated as a requirement, not a design:

- occupancy **per pre-registered interaction**, atom-resolved, against
  the external set — not against frame 0;
- interactions in the expected set that are **absent throughout**, which
  is the falsifiability half: an endpoint that can only report what it
  observes cannot report a loss;
- the distinction between *not present* and *not measurable* — if the
  partner atoms are absent from the system, as under DD-203, that must
  not be reported as an occupancy of zero.

The last point is where DD-203 and this decision meet. A monomer would
report H6 at 0% occupancy, which reads as a scientific finding about
Thr57 and is in fact an artefact of a system missing the residue.

### Not decided here

Whether to implement, and whether the expected set is expressed as a
config surface, a dataclass, or a file format. Deliberately left open
pending the scope decision.

### Evidence

- `trajectory_interactions.py:155-177` — reference-frame comparison,
  `reference_frame: int = 0`.
- `interaction_occupancy.py:41-72` — occupancy keyed on
  `(residue, interaction_type)`.
- `fingerprint.py:98-110` — `canonical_feature_key` format.
- `interaction_dataset.py:86-95` — `protein_atom_ids` /
  `ligand_atom_ids` present on every record.
- `grep -rn canonical_feature_key src/ tests/ | wc -l` → 40.
- H1/H5 geometry: `docs/UOX_EXPECTED_INTERACTION_SET.md`.

### DD-204 reconciliation (2026-09-04) — both diagnosed halves shipped; the fix is additive, and that distinction is load-bearing

Both halves of this entry's diagnosis were implemented and merged, and
the status marker was never moved. It has been corrected to
`[IMPLEMENTED — Phase 2 + follow-up]`; nothing above was rewritten or
removed. The header read, verbatim:

> `## DD-204 — [PROPOSED] Interaction occupancy is scored against the trajectory's own frame 0, never against an externally defined experimental set`

and the `**Status:**` line in the body still reads "PROPOSED —
diagnosis only, no implementation". Both are preserved as the record of
what was true when the gap was found.

**What shipped.** Two merges, verified against `origin/main` at
`34117a4`:

- PR #76, "DD-204 Phase 2 — external experimental interaction-reference
  scoring", merged 2026-09-02T10:53:53Z, merge commit `5b7701e`.
- PR #78, "DD-204 follow-up — real-PLIP serial qualification + analysis/
  YAML exposure", merged 2026-09-02T13:56:07Z, merge commit `93456ee`.

`src/dock2md/interaction_reference.py` scores each frame's interactions
against an **externally declared** expected set rather than against the
trajectory's own frame 0, and resolves at **atom** level
(`protein_atom` / `ligand_atom` fields, matched against each
observation's atom sets). It detects nothing of its own:
`TrajectoryInteractionAnalyzer` remains the single source of truth for
what exists in each frame, no new PLIP calls are made, and no parallel
analysis path is introduced. All that is added is aggregation against a
set someone wrote down in advance — which is what this entry's own text
called for when it observed that "the data is not missing — it is
dropped", and that the fix is therefore an aggregation gap rather than a
detection gap.

The module reports four outcomes and refuses to collapse two of them:
`OBSERVED`, `ABSENT`, `NOT_MEASURABLE` — the partner atoms are not in the
analysed system at all, so no statement is possible — and separately,
interactions observed but never expected, reported as `unexpected` rather
than discarded. Keeping `ABSENT` and `NOT_MEASURABLE` apart is the
analysis-layer counterpart of DD-203's construction-layer refusal: a
model missing a residue reports every interaction to that residue at 0%
occupancy, which reads exactly like a scientific finding and is in fact
an artefact of the system.

**The fix is additive, and anyone reading occupancy through the old path
still gets residue resolution.** This is the part most likely to be
misread as more closed than it is. `fingerprint.canonical_feature_key` —
with ~40 call sites — is **unchanged**, and still emits
`"{chain}:{resname}{resnum}:{interaction_type}"`. Atom resolution arrives
as a *sibling* function, `canonical_atom_feature_key`
(`fingerprint.py:162`), deliberately additive. Consequently
`interaction_occupancy.py` (DD-100 Tier B) still reverses the
residue-level key (`interaction_occupancy.py:44-45`, `78-80`) and still
**cannot distinguish this entry's H1 from H5** — both Arg176 hydrogen
bonds, both collapsing to `A:ARG176:hydrogen_bond`. What changed is that
a path now exists which can; what did not change is the path that could
not. A study that wants atom-level occupancy must go through
`interaction_reference.py` and declare its expected set. Reading the
older occupancy output and assuming DD-204 fixed it would reproduce
exactly the failure this entry documents.

**What this reconciliation does not claim.** It does not close any item
in `docs/UOX_BENCHMARK_PREREGISTRATION.md`; that document is its owner's
to amend. It records only that the package capability this entry
identified as missing now exists, and states precisely which part of the
old path it did not replace.

## DD-205 — [IMPLEMENTED] Curated interaction-profile CSV as a third `reference_compound` form for `interaction_similarity`, plus `dock2md profile-template`

**Status:** implemented, real-tested — shipped via PR (Lane 3 scientific
change; `dd205-interaction-profile-csv` branch, never merged to `main`).
Implemented and unit-tested in the `dock2md` conda env: 28 dedicated DD-205
tests pass and the full `tests/unit` suite (`-m "not slow"`) is green. The
only failing unit tests on this CPU-only box are two GPU-build detection
tests in `test_execution_preferences.py`, which are environmental and
unrelated to this change.

### The gap

`interaction_similarity` previously had exactly two ways to name its
reference: a `pose:` (Dock2MD reconstructs the known binder and runs PLIP on
it) or an `interactions_csv:` (a stored Dock2MD dataset). **Both describe one
OBSERVED molecule.** That is the limitation: a reference pose is often a
standard drug, and a standard drug does not necessarily form every
interaction a project actually cares about. A reference derived from it can
only ever ask "does this candidate look like that drug?" — it cannot require
a contact the drug itself omits.

A curated profile inverts the question. It declares the interactions a
candidate is *expected to form*, so a project can demand contacts its
reference ligand happens not to make. It is authored intent, not an
observation — which is why it is treated differently from an analysis
result throughout (see the `curated_profile` chemistry basis below).

### Three `reference_compound` forms

All three are resolved at config load and yield an `InteractionFingerprint`
to compare every candidate against:

* `pose` — the known binder's docked / co-crystal pose; Dock2MD analyses it
  against the workflow's own receptor at execution. Validated at config load,
  analysed at execution.
* `interactions_csv` — a stored Dock2MD interactions dataset; resolved at
  config load via `build_fingerprints`.
* `profile_csv` (DD-205) — a hand-authored curated profile (the new
  `src/dock2md/interaction_profile.py` module + shipped template
  `src/dock2md/templates/interaction_profile.csv`). Resolved at config load
  via `build_profile_fingerprint` — two file reads, **no receptor, no PLIP,
  no reconstruction** — so it is usable even in entry points that have no
  receptor at all.

Legacy precedence is preserved: a block may name both `pose` and
`interactions_csv`, and the stored dataset wins (so
`docs/examples/workflow_legacy_v1.yaml`, which pins `pose: 1` beside
`interactions_csv`, still loads — a backward-compat test pins it). The new
`profile_csv` form is deliberately **standalone**: it must not be mixed with
`pose` or `interactions_csv`, because the reference would otherwise be
ambiguous (score against the curated intent, or against the measurement?).
An empty block (only companion keys such as `ligand_reference`) is a hard
error.

### `dock2md profile-template` (supplementary CLI)

`cli/reconstruction.py` gains a `profile-template` command that runs the
existing `InteractionsEngine` PLIP pipeline over a receptor+pose or a
co-crystal, then writes the observed feature set out as a starter
`interaction_profile.csv` (via `write_interaction_profile`). The template
records the *same* contacts the scorer compares against, so editing it down
to the interactions a project wants is a natural authoring step. No second
PLIP path was invented — the CLI reuses `InteractionsEngine`.

### Decisions

**D1 — the chemistry-basis gate is lifted for curated profiles.**
`compute_retention` gains an `enforce_chemistry_basis: bool = True` keyword
(default `True`, so every existing caller is unchanged). A curated profile
is stamped `chemistry_basis="curated_profile"`
(`CURATED_PROFILE_CHEMISTRY_BASIS`); `require_matching_chemistry_basis`
exists to stop one *analysis tier* being compared against another, and a
curated profile is not an analysis tier at all — nothing was measured to
produce it. So the gate has nothing to compare and exempting it is the
intent, not a loophole. The feature-*policy* gate below still applies and
still passes.

**D2 — curated profiles are scored by desired coverage, not Jaccard.**
`ranking.compute_metric_value`'s `fingerprint_similarity` branch detects a
curated reference (`is_curated_profile`) and returns
`reference_retention_fraction` = `|Q ∩ R| / |R|` — the fraction of the
*declared* desired interactions the candidate actually forms — rather than
Jaccard `|Q ∩ R| / |Q ∪ R|`. Jaccard rewards forming *extra* interactions;
for a curated profile the extras are undefined (the profile names intent,
not a measured molecule), so coverage of the declared set is the meaningful
metric. This is exactly the `reference_retention_fraction` already computed
by `compute_retention` (retention.py:304), so no new math was introduced.

**D-geometry — decided (owner, 2026-09-02), as amended by DD-207:
GRADING is rejected for a curated profile; author-declared ACCEPTANCE
BANDS are allowed.** Read the paragraph below with that split in mind — its
conclusion about grading holds exactly as written, and its blanket
"presence/absence, permanently" framing does not. The distinction is spelled
out in the amendment that follows it.

The question raised against this DD was whether a curated profile is
*enough* given that `canonical_feature_key`
(`chain:resname resnum:interaction_type`) carries no distance or angle, so
neither the default metric nor DD-179's `geometry:` toggle can grade a
curated reference. The answer, **for grading**, is that this is the correct
scope rather than a gap: a curated profile is **authored intent, not a
measurement**, and a user cannot honestly author a measurement they never
took. Columns that fed a *grading ramp* with no measurement behind it would
let the scorer grade against a number nobody measured. Geometry grading
therefore stays owned by the `pose:` / `interactions_csv:` forms, which have
real PLIP measurements. The consequence for the toggle is recorded as
**DD-206**: the combination is now refused at config load rather than
silently ignored.

**Amended by DD-207 (2026-09-02).** The word "permanently" in this
decision's original heading was correct for GRADING and wrong as a blanket
statement, and the heading above has been corrected so a later reader is not
misled by it. The original reasoning conflated two operations: *grading*
against a measured reference, which a curated profile genuinely cannot
support, and *declaring an acceptance criterion*, which needs no measurement
and is standard structure-based pharmacophore practice — a pharmacophore
feature's tolerance is authored by the modeller, not inherited from a
measurement.

So `distance`/`angle` columns are **not** rejected outright, as the original
wording implied. They are rejected as a grading input and allowed as a
filter, which is what DD-207 implements: a band decides whether a declared
interaction *counts*, never how well it scores. This leaves both of this
DD's real conclusions intact — grading still requires a measured reference,
and DD-206's refusal of `geometry:` on a curated profile still stands.

**D3 — CLOSED by DD-208 (2026-09-02).** The statement below that `weight`
is "parsed and ignored" described a silent trap, not a neutral default: the
column was advertised in the shipped template and discarded without warning,
so a populated cell produced an unweighted ranking the author believed was
weighted. A populated `weight` is now refused and the column has been
withdrawn from the shipped template; weights are deferred rather than
rejected forever, and DD-207's geometric bands are the physically grounded
way to express the same emphasis. `comment` remains silently ignored, which
for a comment is correct behavior rather than an oversight.

**D4–D5 — open.** Identifier/relabel semantics and template authoring
conventions are tracked in `interaction_profile_feature_design.md` and
remain open for owner sign-off; neither blocks this implementation, which is
deliberately the minimal curated-form + CLI surface.

### Why no `ReferenceCompoundSpec.profile_csv` field

`profile_csv` is resolved into an `InteractionFingerprint` at config load,
exactly like `interactions_csv` — it never needs a `ReferenceCompoundSpec`
(the `pose`-only structure carrying receptor / pose / compound identity).
Keeping it out of `types.py` means one fewer parallel path and one fewer
thing to keep in sync; `reference_compound.py` dispatches the three forms and
returns the fingerprint either way.

### Blast radius / safety

`canonical_feature_key` (`fingerprint.py:98`) is load-bearing for Jaccard,
retention, ranking and the frozen DEKOIS corpus. The curated profile is a
*thin view over that exact key*: every CSV row becomes a key built by
`canonical_feature_key` (blank chain → `_` placeholder), validated against
`KNOWN_INTERACTION_TYPES` (closed 8-type vocabulary: hydrogen_bond,
hydrophobic, pi_stacking, pi_cation, salt_bridge, halogen_bond, water_bridge,
metal_complex). Nothing about the key format changed; a typo fails loudly at
config load instead of silently fragmenting one feature into two.

### Validation

* `tests/unit/test_dd205_interaction_profile.py` — 28 tests: parse /
  validate / build / round-trip; config-load dispatch (profile_csv resolves
  to an `InteractionFingerprint` with `curated_profile` basis; mutual
  exclusion of `pose_index` / `ligand_reference` / `compound_id`; missing
  file; unknown interaction type; identifier relabel); D1/D2 coverage math;
  shipped template round-trips; both workflow YAMLs advertise the new form.
* Full `tests/unit` (`-m "not slow"`): green. The two failing
  `test_execution_preferences.py` GPU tests are environmental (CPU-only box),
  not regressions.

### Evidence

* `src/dock2md/interaction_profile.py` — new module
  (`CURATED_PROFILE_CHEMISTRY_BASIS`, `is_curated_profile`,
  `read_interaction_profile`, `build_profile_fingerprint`,
  `write_interaction_profile`).
* `src/dock2md/workflow_config/reference_compound.py` —
  `_load_reference_fingerprint` 3-form dispatcher; `_validate_reference_profile`.
* `src/dock2md/workflow_config/schema.py` — `profile_csv` added to
  `_FINGERPRINT_REFERENCE_KEYS`.
* `src/dock2md/retention.py` — `compute_retention(..., enforce_chemistry_basis=True)`.
* `src/dock2md/ranking.py` — curated branch returns `reference_retention_fraction`.
* `src/dock2md/cli/reconstruction.py` + `cli/__init__.py` — `profile-template` command.
* `src/dock2md/templates/interaction_profile.csv` — shipped curated-profile template.
* `src/dock2md/templates/workflow_advanced.yaml` /
  `workflow_existing_docking.yaml` — `[OFF] reference_compound:` / `profile_csv:`
  advertising the new form.


