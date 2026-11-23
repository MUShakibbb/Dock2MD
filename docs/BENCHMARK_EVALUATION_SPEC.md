# DEKOIS Ranking Benchmark — Frozen Evaluation and Statistical Specification

> **Wording note (2026-10-31).** Where this document says "pre-registered" or "pre-registration", read "pre-specified": the design was fixed in a version-controlled file before its data, but the repository was private, so no public, independently timestamped record exists. The word is kept as the record of what was written. See the standing note in the evidence map of `docs/evidence/EVIDENCE_LEDGER_part4.md`.

**Status: PRE-REGISTRATION. Frozen before any DEKOIS data is downloaded,
docked, analysed or scored (2026-08-18).** Nothing in this document may be
changed after the first enrichment number is computed. If something here
turns out to be wrong, the correct response is to record the deviation with
its reason and report both the pre-registered and the revised analysis —
never to silently substitute the second for the first.

Governs **two separate experiments**, both re-ranking one frozen docking
dataset (§0.3). Configs live under `benchmark/configs/`.

| | Experiment A — Geometry ablation | Experiment B — final benchmark |
|---|---|---|
| **Question** | Does the Geometry layer add information beyond interaction similarity? | Does the final Dock2MD ranking beat conventional docking-score ranking? |
| **Arms** | `g0` geometry OFF vs `g1` geometry ON | `baseline` docking_score vs `dock2md` production ranking |
| **Differs by** | exactly one key | the whole ranking method |
| **Role** | validation / **supplementary** | manuscript's **primary** benchmark |
| **Status** | runs first | gated on A (§0.4) |

**They are separate on purpose.** The earlier design put docking-score,
similarity and geometry in one three-arm comparison; that conflated two
different scientific questions, and neither answer came out clean. Experiment
A is an *ablation* of one component. Experiment B is a *method comparison*.
Mixing them meant a single result had to serve both, which it cannot.

**Experiment A is supplementary, not the headline.** The manuscript's main
story is Experiment B — conventional docking versus Dock2MD ranking. The
Geometry ON/OFF comparison belongs in a validation subsection, an ablation
figure, or supplementary material. It exists to justify a design choice, not
to carry the paper.

---

## 0.0 Scope amendment (2026-08-20): this benchmark is MD-free

**Amended before any DEKOIS data was downloaded, docked or scored**, which is
the only point at which a pre-registration may be changed. No enrichment
number existed when this was written; nothing below is a response to a result.

The campaign is **completed and interpreted without any molecular dynamics.**
`BENCHMARK_EXECUTION_PLAN.md` §A.1 carried a second hypothesis —

> **H2 (MD validity)**: interaction persistence over MD trajectories tracks
> the retention ranking better than the docking-score ranking

— and §A.6 a supporting MD case study. **Both are removed from scope**, not
deferred within it, because the available compute cannot support a defensible
MD claim and a weak one is worse than none.

**What this costs, stated plainly.** The benchmark can no longer say anything
about whether the interactions it ranks on *persist* in a dynamic system. A
contact that PLIP finds in a single docked pose may be transient, and this
campaign cannot distinguish a durable interaction from a fortuitous one. That
limitation belongs in any write-up.

**What survives untouched, and why that is the whole benchmark.** Both
experiments are re-rankings of one frozen, statically-analysed dataset:

- **Experiment A** (`g0` vs `g1`) asks whether geometric weighting of
  interaction similarity improves enrichment. Its endpoints — BEDROC, EF,
  ROC-AUC over known actives and property-matched decoys — are computed
  entirely from docked poses and their PLIP interactions. MD never entered it.
- **Experiment B** (`baseline` vs `dock2md`) asks whether the production
  ranking beats docking score. Same data, same endpoints, same independence.

Neither hypothesis was ever *about* MD. H2 was a separate claim that would
have used the same compounds; dropping it removes a claim rather than
weakening the two that remain.

**The ranking claim is therefore unaffected.** `VALIDATION_FRAMEWORK.md` §2
scopes it as "Dock2MD produces a meaningful and explainable ordering of
compounds after docking and interaction analysis" — a statement about
*ordering*, evidenced by enrichment against a labelled actives/decoys set.
Nothing in it references dynamics.

**Interpretation rule, pre-registered.** No conclusion from this campaign may
be phrased in terms of interaction stability, residence, persistence, or
binding-mode durability. Those are MD claims and this campaign has no MD.
Conclusions are about **enrichment of known actives over property-matched
decoys under a stated ranking configuration**, and are worded that way.

If MD compute becomes available later, an MD study is a **separate campaign
with its own pre-registration**, never a retrofit onto these results.

---

## 0. Structural rules and measured constraints

§0.1 and §0.2 were measured before freezing, not assumed; they bound the
conclusions available at Part B's reduced scale. §0.3 and §0.4 are structural
rules that both experiments inherit.

### 0.1 At 3 targets, the paired Wilcoxon test cannot produce significance

The exact two-sided Wilcoxon signed-rank test on N paired observations has a
floor on its achievable p-value, set by the number of possible sign
assignments (2^N) and independent of effect size:

| N targets | best achievable two-sided p |
|---|---|
| 3 | **0.2500** |
| 4 | **0.1250** |
| 5 | **0.0625** |
| 6 | 0.0312 |
| 8 | 0.0078 |
| 10 | 0.0020 |

**At N=3 the most extreme possible result — every target favouring one arm,
by any margin — yields p = 0.25.** N≥6 is the minimum for α=0.05 to be
reachable at all.

**Consequences, pre-registered explicitly (project owner's decision,
2026-08-18):**

1. **The paired Wilcoxon signed-rank test is not inferentially usable at
   N=3** and will not be presented as though it were.
2. **Phase 1 reports descriptively**: every per-target metric value, every
   per-target delta, the median effect, and a bootstrap CI.
3. **No claim of statistical significance will be made from Phase 1**, in
   the paper or anywhere else, whichever way the deltas fall.
4. **The Wilcoxon test becomes eligible only at N ≥ 6 independent targets**,
   and is not computed below that threshold.
5. **Phase 2 supplies the inferential test if — and only if — the Phase 1
   pilot justifies expansion** on its own descriptive merits.

**Phase 1 deliberately stays at 3 targets.** The obvious response to §0.1's
table is to add targets until the test can fire, and that response is
rejected here: expanding a sample for the purpose of crossing a significance
threshold is sample-size chasing, and it would convert an honest pilot into a
result engineered to be publishable. Targets are added if the science
warrants a wider claim, never to move a p-value. If Phase 1's descriptive
result is unconvincing, that is information, and the correct response is to
say so.

This is a limitation of the reduced scale, disclosed rather than discovered
later. A reader must not be able to mistake "no significant difference" for
"tested and found equivalent" when the test could not have returned
significance under any data — which is precisely why point 4 forbids
computing it rather than merely cautioning about it.

### 0.2 Tie-breaking alone can determine the result — an Experiment A hazard

**Scoped deliberately: this concerns Experiment A.** The mechanism below
depends on the two arms differing in score *granularity*, which is a property
of the g0/g1 contrast specifically. Experiment B compares a continuous docking
score against a rank-blend and has a different tie structure entirely — its
tie analysis must be derived on its own terms (§5.3), not inherited from here.
Copying this rule across without checking would be cargo-culting a safeguard
into a place its reasoning does not reach.

RDKit's scoring functions consume a list **already sorted best-first** and
neither sort nor resolve ties. Tie policy is therefore entirely the
evaluation script's choice, and it is result-determining. On 100 compounds
with 10 actives and *every score identical*:

| tie policy | EF@1% | BEDROC(α=20) |
|---|---|---|
| optimistic (actives first within a tie) | 10.00 | 1.0000 |
| pessimistic (actives last within a tie) | 0.00 | 0.0000 |

Identical underlying scores; opposite conclusions.

**This is not symmetric across the arms, which makes it a confound rather
than merely a nuisance.** `g0` scores binary interaction similarity — a
ratio of small integer counts, producing heavy ties, with many compounds at
exactly 0. `g1` weights each shared contact by a continuous geometric
quality, which **breaks those ties by construction**. A naive comparison
would therefore credit Geometry for improvements that came from nothing but
finer score granularity.

**Consequence, pre-registered:** §4 specifies pessimistic tie-breaking for
every headline number, an optimistic pass as a mandatory sensitivity
bracket, and per-arm tie diagnostics reported alongside every result. **If
the `g0` → `g1` delta does not survive the pessimistic–optimistic
bracket, it is reported as attributable to tie-breaking rather than to
Geometry.** That determination is made by this rule, fixed now, not by
judgement after seeing the numbers.

**The confound is demonstrated, not merely anticipated.**
`tests/unit/test_benchmark_arm_invariants.py` constructs two arms carrying
the *same* underlying signal, differing only by jitter that breaks ties — so
the ground truth is "no real difference". Under the pessimistic headline
policy the tie-broken arm nonetheless scores a **higher** median BEDROC with
a bootstrap CI excluding zero, because breaking a tie group that mixes
actives and decoys rescues actives from the bottom of it. Read alone, that is
indistinguishable from Geometry working. The bracket rule returns *not
separable from tie-breaking* on it, and the test fails if it ever stops
doing so.

### 0.3 One docking campaign, frozen, reused by both experiments

**Docking and PLIP run ONCE per target for the entire campaign.** Every arm of
both experiments is a re-ranking of that one dataset via `dock2md rank
--config`, never a re-run.

```
DEKOIS library
      |
  ONE docking campaign  ---> poses + saved complexes
      |
  ONE screen/PLIP pass  ---> interactions.csv + frozen feature schema
      |
      +--------------------------+
      |                          |
 Experiment A               Experiment B
 g0 vs g1                   baseline vs dock2md
```

This is not merely an efficiency measure. Docking is stochastic: if the two
experiments docked separately, a difference between them could come from the
docking rather than from the ranking, and nothing downstream could tell the
two apart. Re-ranking one frozen dataset removes that confound by
construction.

**Obligations this creates.** The docked poses, saved complexes,
`interactions.csv` and feature schema are **frozen artifacts**: checksummed
once, recorded in the run manifest, and reused unchanged. If any of them is
regenerated, **both** experiments must be re-run — a partial refresh would
silently compare arms computed against different inputs. The evaluation
script records input checksums for exactly this reason (§8).

### 0.4 Experiment A gates Geometry's place in Experiment B

Experiment A runs **first**, because whether the production ranking includes
Geometry is precisely what it decides:

- **Robust benefit in A** (surviving the §4 tie bracket) → Geometry is enabled
  in Experiment B's production arm.
- **No benefit, or a benefit that does not survive the bracket** → Geometry
  stays out of the production ranking.

`benchmark/configs/experiment_b/dock2md_production.yaml` therefore ships with
its `geometry:` block **written but commented out**, so the decision is one
visible line rather than a hidden default.

**Experiment B is not blocked by a negative A.** If Geometry fails, B still
runs — with Geometry off. The two experiments answer different questions, and
B's question stands regardless of A's answer. Geometry does not enter the
production ranking merely because it was built.

---

## 1. Primary and secondary endpoints

**Primary endpoint: BEDROC with α = 20.0**, one value per (target, arm).

α = 20 places roughly 80% of the score's weight in the top ~8% of the ranked
list, which is the region a screening campaign actually acts on. Chosen
before seeing data and not varied afterwards: reporting BEDROC at several α
and selecting the flattering one is a well-known way to manufacture a
result, and is prohibited here.

**Secondary endpoints**, reported for every (target, arm) without exception:

- **EF@1%** — enrichment factor in the top 1%
- **EF@5%** — enrichment factor in the top 5%
- **ROC-AUC** — whole-list ranking quality

All four are reported for every arm of the running experiment, on every
target, whether or not
they favour the hypothesis. Selective reporting of endpoints is prohibited.

### 1.1 EF@1% is coarse at Part B's library size — declared in advance

EF is `(actives in top X% / compounds in top X%) / (total actives / total
compounds)`.

At Part B's reduced size (~400 compounds/target, DEKOIS's ~30:1 decoy ratio,
so ~13 actives) the top 1% is **4 compounds**. EF@1% can therefore take only
about five distinct values, and each single active moving in or out of the
top 4 shifts it by ~7.7 units. It is nearly a step function of one or two
compounds' placement.

EF@5% (≈20 compounds) is materially more stable and is the more informative
of the two at this scale.

**EF@1% is a secondary metric only and does not drive any conclusion.** It is
reported for completeness and comparability with the screening literature,
which conventionally quotes it. It is not used as a tie-breaker between arms,
no claim rests on it alone, and a contrast in which EF@1% points one way
while BEDROC and EF@5% point the other is reported as **equivocal** rather
than resolved in EF@1%'s favour. At four compounds' granularity it is closer
to a count of how many actives landed in the top four than to a stable
estimate of enrichment.

---

## 2. What constitutes one paired observation

**One paired observation = one target.**

For a contrast between arms A and B, target *t* contributes exactly one pair:

    ( metric(A, t), metric(B, t) )

N = number of targets passing §6's validity gates. Compounds are **not** the
unit of pairing: the endpoints are per-target scalars computed over a whole
ranked list, and treating compounds as independent observations would inflate
N by three orders of magnitude while ignoring within-target correlation.

**One contrast is pre-registered per experiment**, and results from the two
experiments are **never pooled** — they answer different questions on
different arm pairs:

| Experiment | Contrast | Question | Gates |
|---|---|---|---|
| **A** | `g0` vs `g1` | Does Geometry contribute beyond interaction similarity? | whether Geometry enters Experiment B's production arm (§0.4) |
| **B** | `baseline` vs `dock2md` | Does the final Dock2MD ranking beat conventional docking-score ranking? | the manuscript's primary claim |

Each contrast pairs on targets, and `N` is counted per experiment. **The N=3
descriptive-only rule of §0.1 applies to BOTH**: Experiment B has a single
contrast over the same three targets, so it inherits the same limit and makes
no significance claim either. Neither experiment escapes §0.1 by having fewer
contrasts than the old design.

---

## 3. The compound set must be identical across arms

Every arm of both experiments re-ranks one `interactions.csv` produced by a single docking
pass and a single PLIP pass, so the population is shared by construction. The
evaluation script nonetheless **enforces** it:

1. Build the candidate set as the compounds present in the shared
   `interactions.csv` for that target.
2. A compound is **evaluable** only if every arm produced a finite ranking
   score for it.
3. **Non-evaluable compounds are dropped from every arm simultaneously**,
   never from one.
4. The script **refuses to emit results** if the arms' evaluated sets
   are not identical after this step. A silent per-arm population difference
   would make the comparison meaningless while looking normal.

### 3.0 The reference compound is excluded from enrichment

The reference is the target's co-crystallized ligand, and
`BENCHMARK_EXECUTION_PLAN.md` §A.3 Step 1 docks it **as part of the library**.
It therefore lands in `interactions.csv`, gets ranked like anything else, and
scores similarity **1.0 against itself** — taking rank 1 trivially in every
arm that uses interaction similarity.

**Rule, pre-registered:**

1. The reference pose **defines the reference fingerprint**. That is its job.
2. The reference compound is **excluded from the enrichment population** in
   every arm of both experiments, identically. It contributes to no BEDROC,
   EF or AUC value.
3. It **remains in the ranking output** as a sanity diagnostic. It should
   appear at rank 1 with similarity ≈ 1.0; if it does not, the fingerprint
   pipeline is broken and the target's result is void.
4. Its exclusion is recorded per target in the run manifest — the count and
   the identifier — so the evaluated population is never silently different
   from the ranked one.

**Why this does not weaken the benchmark.** The reference at rank 1 proves
only that a fingerprint matches itself; it says nothing about ranking quality.
Ranking quality is measured against the dataset's **known actives as the
positive class** and its property-matched **decoys as the negative class** —
tens of independent positives per target rather than one self-match. That is
what BEDROC and EF evaluate, and it is a far stronger test than any single
molecule could provide.

Keeping the reference visible while excluding it from the statistics gives
both: a free end-to-end pipeline check, and an enrichment number computed on a
population the reference is not a member of.

### 3.1 Zero is a value; missing is not

A compound that docked and reproduced none of the reference's interactions
has similarity **0.0** — a real measurement, retained and ranked last. This
is categorically different from a compound with no data, and the two must
never be merged. Conflating them would delete the true negatives that make
enrichment meaningful.

---

## 4. Tie handling

Ranked lists are built by sorting on the arm's metric, **descending in
goodness** (engine-aware: for Vina, more negative docking score is better).

**Primary (headline) policy — pessimistic.** Within any group of exactly
equal scores, decoys are placed **before** actives. Every headline BEDROC,
EF and AUC uses this. It yields the lower bound of what the ranking can
claim and cannot be inflated by coarse scores.

**Mandatory sensitivity pass — optimistic.** The same computation with
actives placed **first** within each tie group, giving the upper bound. Both
bounds are reported for every (target, arm, metric).

**Prohibited:** random tie-breaking, input-order-dependent tie-breaking, and
average-rank substitution. The first two make results depend on file order
or a seed; the third produces a number that corresponds to no achievable
ranking a user could obtain.

**Tie diagnostics**, reported per (target, arm):

- number of distinct score values
- fraction of compounds in any tie group of size > 1
- size of the largest tie group
- number of distinct score values within the top 5%

**Decision rule, fixed now.** For Experiment A's contrast, if the sign of
the `g0` → `g1` delta is not the same under both the pessimistic and optimistic
policies, the result is reported as **"not separable from tie-breaking"**
and does not support enabling Geometry — regardless of the pessimistic
number's magnitude.

---

## 5. Statistical procedure

**Per target**, for each arm: BEDROC(α=20), EF@1%, EF@5%, ROC-AUC, under
both tie policies.

**Per contrast**, across targets:

1. Per-target delta `d_t = metric(B, t) − metric(A, t)`.
2. Report every `d_t` individually. **Per-target results are always shown**,
   never only a pooled summary — an aggregate that improves on average while
   degrading on a target is a different finding from a uniform improvement,
   and the two must be distinguishable.
3. Median delta with a **bootstrap 95% CI** (10,000 resamples over targets,
   seed fixed and recorded in the run manifest).
4. **If and only if N ≥ 6**: exact two-sided paired Wilcoxon signed-rank on
   the `d_t`, reported with its p-value and N. Below N=6 the test is
   **not computed and not reported**, per §0.1 — reporting a p-value that
   could not have fallen below 0.25 invites exactly the misreading §0.1
   describes.
5. Zero differences (`d_t == 0`) are retained and handled by the exact test's
   standard zero-handling; the count of exact zeros is reported separately,
   since a tie at the target level is itself informative.

No multiplicity correction is applied across the two experiments' contrasts,
because they are pre-registered as answering separate questions rather than as
a family of tests of one hypothesis. This is stated so the choice is visible;
if a reviewer prefers a correction, both contrasts' raw p-values are reported
and it can be applied post hoc.

### 5.3 Experiment B's tie analysis is derived, not inherited

§0.2's bracket rule exists because `g0` and `g1` differ in score
*granularity* — binary similarity ties heavily, geometry-weighted similarity
does not — so an apparent improvement can be manufactured by tie-breaking
alone. That reasoning is specific to Experiment A.

Experiment B compares a continuous docking score against a weighted rank
blend. Its tie structure is different and must be characterised on its own
terms rather than assumed:

1. **Report the same tie diagnostics** (§4) for both of B's arms. They are
   cheap and they are what makes the question answerable at all.
2. **Determine from those diagnostics** whether either arm carries a tie
   structure heavy enough for the granularity mechanism to operate. A
   continuous docking score over hundreds of distinct values typically does
   not; a rank blend over two components may, where component ranks collide.
3. **If it does**, apply the pessimistic/optimistic bracket and the same
   decision rule. **If it does not**, record that finding explicitly — do not
   silently omit the analysis, and do not present the bracket as though it had
   been applied when it was unnecessary.

The rule is therefore "characterise, then decide", pre-registered now, rather
than a bracket copied across on the assumption that a safeguard designed for
one contrast transfers to another.

---

## 6. Validity gates — when a target counts, and when the run counts

### 6.1 A target is included only if all of these hold

Each is checked and recorded **before** any enrichment number for that target
is computed:

1. **Redocking gate** — top-scored (never best-of-N, per DD-097) pose of the
   crystallographic ligand is ≤ **2.0 Å** heavy-atom RMSD from the deposited
   pose.
2. **Coverage floor** — the discover → match → eligible → select →
   reconstruct → PLIP → fingerprint funnel retains ≥ **95%** of the input
   library, from `--run-manifest`.
3. **Reference resolved** — the target's `reference_compound` pose yielded a
   non-empty interaction fingerprint. An empty reference makes similarity
   trivially zero for every compound and is a failed target, not a result.
4. **Arm parity** — every arm of the running experiment produced rankings over an identical
   evaluated compound set (§3).
5. **Label integrity** — every evaluated compound carries exactly one
   DEKOIS active/decoy label, and the target has ≥ 5 actives among evaluated
   compounds. Below that, EF@1% has no meaningful denominator.

6. **Reference-structure quality (future targets only)** — the crystallographic
   reference pose is determined at resolution ≤ **2.8 Å** (per D9's resolution
   guidance). This gate applies to targets selected **after** the Phase-1 frozen
   dataset and is **not retroactive** to the three Phase-1 targets
   (thrombin/3RM2 1.23 Å · p38-alpha/1OUK 2.50 Å · cox2/1CX2 3.0 Å), which were
   selected under gates 1–5.

**Phase-1 reference-quality waiver (recorded 2026-08-21, before Experiment A).**
COX-2 / 1CX2 is 3.0 Å (RCSB: data completeness 57.4 %, reported
pseudo-translational symmetry), above the D9 2.8 Å line. It is granted a
pre-Experiment-A waiver and retained as a **co-equal** third target — it is
**not** demoted to secondary/exploratory status, and must not be reclassified by
any future result. The waiver is recorded before any enrichment is computed, so
it does not post-hoc-fit results. Rationale: COX-2 is the unique new-class target
(membrane enzyme, vs protease + kinase) passing the redocking and coverage gates;
no screened alternative clears redock + resolution + coverage at once (AR fails
coverage 93.27 %, PPARγ fails redock 3.23 Å, HSP90 was un-preparable). All three
Phase-1 targets are **reported individually**; with N = 3 this is a
**descriptive pilot**, not a significance claim.

A target failing any gate is **excluded from all arms**, with the failing
gate recorded. Excluded targets are reported in the paper, not dropped
silently.

### 6.2 The benchmark run as a whole

**Successful run:** ≥ 3 targets pass §6.1, every arm of the experiment completed on every
included target, the frozen feature schema was reused unchanged across
targets, and the arm configs' checksums match those recorded in the run
manifest.

**Failed run:** any of the above unmet. A failed run produces **no
enrichment claim of any kind** — not a partial one, not a preliminary one.

**Explicitly not a failure:** a valid run whose result does not support H1,
or does not support Geometry. That is a finding, and it is reported with the
same prominence a positive result would receive. Geometry remaining OFF
because the benchmark did not support it is a successful outcome of this
process.

---

## 7. What this benchmark cannot conclude

Stated in advance so it is not negotiated afterwards.

- **It cannot validate reconstruction.** A favourable enrichment number over
  a mis-built complex is worthless. Regime I of `VALIDATION_FRAMEWORK.md` is
  the precondition, not something this supersedes.
- **It cannot calibrate any Geometry parameter.** Every σ, range and kernel
  is frozen before the campaign. If a result is poor and traceable to one
  interaction class, the response is to investigate that class — never to
  adjust a constant until the aggregate improves. That distinction is the
  difference between validating and fitting.
- **At Phase 1's 3 targets it cannot establish significance** (§0.1), and it
  cannot generalise beyond the target classes sampled.
- **It cannot separate similarity's contribution from the reference pose's
  quality** on a single reference. A target whose crystal ligand is atypical
  of its actives may depress arms 2 and 3 for reasons unrelated to the
  ranking model.

---

## 8. Reproducibility requirements

The evaluation script is version-controlled and run **identically** for all
arms of both experiments — one script, one invocation shape, no per-arm
branches. It
records into a run manifest: input ranking CSV checksums, arm config
checksums, DEKOIS dataset version and per-target IDs, the bootstrap seed,
tie policy for each reported number, library and Dock2MD versions, and every
§6.1 gate outcome per target.

Every number in the resulting figures and tables must be regenerable from
those artifacts by re-running the script. This is `VALIDATION_FRAMEWORK.md`
§1's regeneration rule applied to the ranking claim: a number that cannot be
regenerated without human transcription is not evidence.
