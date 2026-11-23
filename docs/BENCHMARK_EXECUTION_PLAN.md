# Benchmark Execution Plan — Full and Reduced Versions

> **Wording note (2026-10-31).** Where this document says "pre-registered" or "pre-registration", read "pre-specified": the design was fixed in a version-controlled file before its data, but the repository was private, so no public, independently timestamped record exists. The word is kept as the record of what was written. See the standing note in the evidence map of `docs/evidence/EVIDENCE_LEDGER_part4.md`.

**Status: internal working document (2026-08-17), not for push/release.**
Written to reconcile three prior planning artifacts against real hardware
constraints:

- `BENCHMARK_ENRICHMENT_PLAN.md` (Kimi K3, 2026-08-14) — the detailed
  DEKOIS 2.0 / LIT-PCBA enrichment experiment design. Scientifically sound,
  compute-heavy as written.
- `Update validation and benchmark.txt` (ChatGPT + user, 2026-08-11) — the
  original software/validation-only schedule that first identified the
  DD-151 campaign as the pacing constraint.
- `Benchmark_plan.docx` (ChatGPT, older) — corpus-philosophy discussion
  (three-dimensional validation matrix: chemistry / format / workflow
  diversity). Already satisfied by the shipped `validation/corpus.yaml`
  (14 VAL systems as of 2026-08-18: VAL-001–007 and VAL-010–016, of which
  12 are `validated`, VAL-011 is held at `candidate` on DD-154, and VAL-016
  is an intentional placeholder); not re-litigated here.

This document has two parts: **Part A** is the original enrichment plan,
refined (dates/assumptions corrected, nothing structurally cut). **Part B**
is a reduced version sized to the actual remaining hardware budget. Part B
is the recommended execution path; Part A is preserved in full as the
scientific reference and as the source for Phase 2/3 expansion if time and
compute allow later.

## 0. Hardware reality that drives every decision below

Single workstation. One CPU pool (`nt=8`), one GPU, shared between whatever
runs. As of 2026-08-17:

- **DD-151 v1-vs-v2 campaign**: 21/39 runs complete, run 22/39
  (`VAL-005_1CIL_v1_replica_02`) in progress. Pace since start (2026-08-10,
  restarted after a pause 2026-08-13): roughly 1 run per 5–10 hours,
  faster for v1 (4-stage, hours) than v2 (8-stage restrained, up to ~10h).
  Remaining: 18 runs across VAL-005 and VAL-010. **Realistic finish:
  2026-08-20 to 2026-08-22.**
- This campaign currently owns the entire CPU/GPU budget. Nothing else
  compute-heavy should be scheduled concurrently — not because of a policy
  restriction (CLAUDE.md §5's frozen-file rule governs *code*, not
  scheduling), but because a second CPU-bound job on the same 8 cores would
  slow the campaign's per-run wall-clock and risk contention-induced
  timeouts.
- Anything **not** CPU/GPU-bound (writing scripts, curating datasets,
  downloading structures, designing evaluation code) can run in parallel
  today at zero cost to the campaign.

---

## Part A — Refined Original Plan (Kimi K3 enrichment design, full scope)

Unchanged in substance from `BENCHMARK_ENRICHMENT_PLAN.md`; corrected here
only where a date, assumption, or resource estimate no longer matches
reality.

### A.1 Objective and hypotheses

- **H1 (screening enrichment)**: Dock2MD's interaction-retention ranking
  beats docking-score ranking on early-enrichment metrics (BEDROC, EF1%)
  across a multi-target benchmark, significant under a paired test.
- ~~**H2 (MD validity)**: interaction persistence over MD trajectories
  tracks the retention ranking better than the docking-score ranking.~~
  **WITHDRAWN 2026-08-20, before any data existed.** The available
  compute cannot support a defensible MD claim, and a weak one is worse
  than none. See `BENCHMARK_EVALUATION_SPEC.md` §0.0. **H1 is unaffected**
  -- it was never an MD hypothesis.

### A.2 Datasets

- **Primary**: DEKOIS 2.0, 81 targets, property-matched decoys (~30 per
  active), each with a co-crystallized reference ligand. Preferred over
  DUD-E (known decoy-bias reviewer complaint).
- **Secondary**: LIT-PCBA, 15 targets, community-standard unbiased VS
  benchmark. Run only after DEKOIS results are stable.
- **Pilot shortlist (8 targets)**: Thrombin, Factor Xa, CDK2, p38α, EGFR,
  PPAR-γ, COX-2, HSP90 — chosen for target-class diversity (serine
  proteases, kinases, nuclear receptor, membrane enzyme, chaperone) and
  each with a high-resolution co-crystallized structure.

### A.3 Per-target pipeline (full, all 8 pilot targets, full compound lists)

**Step 0 — Protocol validation (pre-registered gate).** Redock the
crystallographic ligand into its own site; grade top-scored pose RMSD
(never best-of-N, per DD-097). Exclusion threshold: >2.0 Å heavy-atom RMSD,
registered before any enrichment number is computed.

```bash
dock2md validate-docking --complex crystal_complex.pdb -o validation/ --overwrite
```

**Step 1 — Dock the full library.** Actives + decoys + the co-crystallized
ligand itself (becomes the retention reference). No score gate; autobox
from the crystal ligand.

```bash
dock2md dock -r receptor.pdb --ligands library.sdf \
  --autobox-ligand crystal_ligand.sdf --box-padding 4 \
  --engine vina -o poses/ --overwrite
```

**Step 2 — Interaction analysis + retention comparison**, one pass, full
bundle output:

```bash
dock2md screen -r receptor.pdb -d poses/ --ligand-dir ligands/ \
  --engine vina --reference-id <crystal_ligand_id> --reference-pose 1 \
  --summary-bundle --run-manifest --feature-schema-output schema.json \
  --keep-complexes \
  -o benchmark/data/DEKOIS/<target>/screen_out/ --overwrite
```

**`--keep-complexes` is mandatory and is not a convenience flag.**
Reconstructed complexes are **transient by default** — `dock2md screen`'s own
help says "nothing permanent is written unless `--keep-complexes` is given."
Without it the campaign completes, the complexes are discarded, and the loss is
discovered only when Experiment B needs them, by which point the docking that
produced them is gone too. It writes each complex under
`<output>/complexes/`.

Freeze the feature schema on the first target, reuse
(`--feature-schema-input schema.json`) for every subsequent target.

#### Step 2b — The frozen artifact set

Everything both experiments consume is written once, into one place per
target, and never regenerated:

```
benchmark/data/DEKOIS/
└── <target>/
    ├── receptor.pdb
    ├── crystal_ligand.sdf           reference pose (defines the fingerprint)
    ├── library.sdf                  actives + decoys + the crystal ligand
    ├── poses/                       Step 1 output
    └── screen_out/
        ├── complexes/               <-- RETAINED, --keep-complexes
        ├── interactions.csv         <-- every arm re-ranks THIS
        ├── interactions.summary.csv
        ├── feature_schema.json      frozen on target 1, reused thereafter
        ├── run_manifest.json        the discover->fingerprint funnel
        └── checksums.sha256
```

**The retention rule, stated operationally rather than as an aspiration:**

1. `complexes/`, `interactions.csv`, its summary sibling and
   `feature_schema.json` are **permanent benchmark artifacts**. They are
   written by the single Step 1/Step 2 pass and are **not** regenerated by
   any later stage.
2. **Experiment B consumes the same `complexes/` and the same
   `interactions.csv` as Experiment A**, without re-docking and without
   reconstructing complexes again. Experiment B is a `rank --config` re-run,
   nothing more.
3. `checksums.sha256` is written immediately after Step 2 and **verified
   before each experiment** — see Step 2c. The evaluation script records the
   verification in its own manifest, so the check is auditable afterwards too.
4. **If any frozen artifact is regenerated, both experiments must be re-run.**
   A partial refresh would leave Experiment A's numbers computed against one
   dataset and Experiment B's against another, while presenting them as a
   single campaign.

The reason for the strictness is that the failure it prevents is invisible.
Docking is stochastic; two campaigns over the same library produce different
poses. If Experiment B silently re-docked, its comparison against Experiment
A's conclusions would be meaningless in a way no downstream check could
detect — the numbers would look entirely normal.

**Do not regenerate the complexes to tidy an output directory.** That is the
realistic way this goes wrong — not a deliberate re-run, but a cleanup. If the
complex-generation path changes at all, `old complexes ≠ new complexes`, and
the correct response is to declare a **new frozen dataset** and re-run every
arm of both experiments against it, not to mix.

#### Step 2c — The provenance chain, written once and verified before each experiment

`checksums.sha256` covers the **whole chain**, not just the complexes, so
"Experiment B used Experiment A's dataset" is a checkable fact rather than a
claim:

| Artifact | Why it is in the chain |
|---|---|
| `receptor.pdb` | a different receptor changes every interaction |
| `crystal_ligand.sdf` | defines the reference fingerprint both experiments compare against |
| `library.sdf` | the evaluated population, actives and decoys |
| `poses/` | docking is stochastic; these are one unrepeatable draw |
| `complexes/` | the retained artifacts Experiment B consumes |
| `interactions.csv` + `.summary.csv` | what every arm actually re-ranks |
| `feature_schema.json` | a changed schema changes what similarity means |
| `run_manifest.json` | the coverage funnel behind gate 2 |
| the four arm configs | a changed weight or flag is a different experiment |

Written in standard `sha256sum` format, deliberately — a reviewer can verify
it with `sha256sum -c` and no Dock2MD installation:

```bash
cd benchmark/data/DEKOIS/<target>
find receptor.pdb crystal_ligand.sdf library.sdf poses complexes screen_out \
     -type f | sort | xargs sha256sum > checksums.sha256
sha256sum -c checksums.sha256          # re-verify at any time
```

The evaluation script verifies the chain **before computing any metric** when
a target declares `frozen_dataset`, and refuses on any mismatch or missing
file rather than warning. `--require-frozen-dataset` makes the declaration
itself mandatory, which is the right setting for the manuscript run: it turns
"the inputs are the frozen ones" from an assumption into a checked
precondition.

The refusal message names what changed and says what to do about it — re-run
both experiments against the new dataset — because the tempting response to a
checksum failure is to override it, and that is precisely the action that
destroys the comparison.

**Step 3 — Re-rank the frozen dataset, once per arm.** Docking and PLIP run
**once** per target for the whole campaign; every arm of both experiments is a
`dock2md rank` re-run over that one `interactions.csv`.

**Two experiments, run in order.** Experiment A first, because it decides
whether Geometry belongs in Experiment B's production arm. Both read the SAME
frozen `interactions.csv` written in Step 2 -- no re-docking, no complex
reconstruction.

```bash
T=benchmark/data/DEKOIS/<target>          # the frozen artifact set (Step 2b)

# EXPERIMENT A — Geometry ablation (runs now; supplementary/validation result)
dock2md rank --config benchmark/configs/experiment_a/g0_geometry_off.yaml \
  --interactions $T/screen_out/interactions.csv -o $T/rankings/g0.csv --overwrite
dock2md rank --config benchmark/configs/experiment_a/g1_geometry_on.yaml \
  --interactions $T/screen_out/interactions.csv -o $T/rankings/g1.csv --overwrite

# EXPERIMENT B — final benchmark (NOT run yet; the manuscript's primary result)
dock2md rank --config benchmark/configs/experiment_b/baseline_docking_score.yaml \
  --interactions $T/screen_out/interactions.csv -o $T/rankings/baseline.csv --overwrite
dock2md rank --config benchmark/configs/experiment_b/dock2md_production.yaml \
  --interactions $T/screen_out/interactions.csv -o $T/rankings/dock2md.csv --overwrite
```

| | Experiment A | Experiment B |
|---|---|---|
| **Question** | Does Geometry add information beyond interaction similarity? | Does the final Dock2MD ranking beat conventional docking? |
| **Control arm** | `g0` — `interaction_similarity`, geometry absent | `baseline` — `docking_score` |
| **Test arm** | `g1` — same, `geometry.enabled: true` | `dock2md` — `weighted_rank_sum`, docking rank 0.40 + similarity rank 0.60 |
| **Differs by** | exactly one key | the whole ranking method |
| **Role** | **supplementary** / ablation figure | **primary** manuscript benchmark |

Experiment A is deliberately an ablation of one component: docking score is
**absent** from both its arms, so the contrast isolates Geometry rather than
mixing in a second question. Experiment B is a method comparison and is the
paper's headline; the Geometry ON/OFF story belongs in supplementary material.

**Experiment B's weights apply to RANK POSITIONS, not raw scores.**
`weighted_rank_sum` computes `Σ(wᵢ·rankᵢ)/Σ(wᵢ)`, so 0.40/0.60 means docking
contributes 40% of the *ranking decision* — not `0.40 × docking_score + 0.60 ×
similarity`. Rank-space is deliberate: −9.2 kcal/mol and a 0.85 similarity have
no common unit. This distinction must survive into the manuscript.

**`--config` is mandatory; the inline `--metric`/`--strategy` flags cannot
express these arms.** Verified against the parser: the inline path builds only
`{strategy, metrics}` and has no slot for a reference or a geometry block, so
any similarity arm refuses with *"interaction_similarity is a ranking metric
but no 'reference_compound' was configured."* Only the docking-score baseline
would run inline — the dangerous case, a benchmark that silently produces one
arm and errors on the rest.

*Arm invariants (what makes these ranking comparisons rather than pipeline
comparisons):* every arm consumes the **same** receptor, the **same** docked
poses, the **same** PLIP `interactions.csv` and frozen feature schema, and the
**same** `reference_compound` pose wherever one is used.
`primary_metric: docking_score` is pinned in **all four** — it selects the
representative pose *before* ranking, so a difference there would mean the arms
ranked different poses. (The code independently prevents the worst version:
`interaction_similarity` is not in `POSE_SELECTABLE_METRICS` and cannot become
the pose selector by mistake.) `tests/unit/test_benchmark_arm_invariants.py`
enforces all of this in CI.

**The reference compound is excluded from enrichment.** Step 1 docks the
co-crystallized ligand as part of the library, so it lands in the rankings and
scores 1.0 against itself. It defines the fingerprint and is dropped from the
evaluated population, while remaining visible as a rank-1 sanity diagnostic —
see `BENCHMARK_EVALUATION_SPEC.md` §3.0.

*Vocabulary is pinned to the NEW nested-mapping form* — `interaction_similarity`
with `reference_compound` — in every config. The parser selects old-vs-new
vocabulary from the metrics **shape**, not the metric name, so the
nested-mapping form makes the old `fingerprint_reference` key unusable and
mixing the two is refused outright. Pinning one vocabulary removes the
possibility of an arm silently parsing under the other.

**Step 4 — Enrichment evaluation**: ROC-AUC, BEDROC (α=20, headline
metric), EF1%, EF5%, via `rdkit.ML.Scoring.Scoring.CalcBEDROC`, one
version-controlled evaluation script run identically for all three
rankings. The script does not exist yet — Dock2MD contains no enrichment
code, deliberately — and writing it is Phase 0 work.

### A.4 Statistics

Per-target table (both arms of the running experiment × 4 metrics);
primary endpoint BEDROC,
paired Wilcoxon signed-rank test across targets, median delta + bootstrap
95% CI. Secondary: same on EF1%; AUC reported for completeness. Exclusion
rules (Step 0 RMSD gate, §A.5 coverage floor) pre-registered before
unblinding.

The **two contrasts are pre-registered separately and are not pooled** into
one comparison. Experiment A (`g0` vs `g1`) tests Geometry; Experiment B
(`baseline` vs `dock2md`) tests the final ranking method. They answer
different questions on different arm pairs, and only Experiment A gates the
Geometry default — a result of the form "the arms differ somewhere" would not
license changing it.

### A.5 Bias controls (full set)

1. **Reference-analog control** — report every metric twice: full library,
   and excluding ECFP4 Tanimoto ≥ 0.8 analogs of the reference ligand.
2. **No score gating pre-comparison** — `--score-threshold` omitted from
   Step 1 by design; a gated variant may be a separate practical-workflow
   figure, never mixed into the main comparison.
3. **Coverage reporting** — discover → match → eligible → select →
   reconstruct → PLIP → fingerprint funnel per target from
   `--run-manifest`; pre-registered coverage floor ≥95%, below which a
   target is excluded.
4. **Engine robustness** — repeat the full pilot with `smina`; claim should
   be engine-independent; per-engine breakdown as supplementary table.
5. **Docking stochasticity** — 3 seeds on 2 pilot targets, report Spearman
   ranking stability across seeds; if unstable, fix seeds everywhere and
   say so.

### A.6 MD case study (H2) -- WITHDRAWN, retained as a record

**Not part of this campaign.** H2 was withdrawn before any DEKOIS data
existed (spec §0.0); the design below is kept so a future, separately
pre-registered MD campaign has a starting point, and so the withdrawal is
visible rather than silently absent. **Nothing in this campaign depends on
it, and no result may be interpreted in terms of interaction persistence,
residence or binding-mode durability.**

The original design, for that future use:

2 targets from the pilot (CDK2 + one non-kinase), top-5 compounds from
**each** ranking (dedupe overlap, ~7–10 complexes per target), 50 ns
production each. Endpoint: PLIP interaction persistence over the
trajectory (DD-100 analysis suite) and ligand RMSD, compared between
retention-ranked and score-ranked cohorts.

### A.7 Compute budget (original estimate, single workstation, unchanged)

| Stage | Scale | Estimate |
|---|---|---|
| Docking (pilot) | 8 targets × ~1,250 cmpd | 1–2 days (Vina, 8 cores) |
| screen/PLIP (pilot) | same | 1–2 days |
| Ranking + evaluation | trivial | minutes |
| Engine-robustness repeat (smina) | same as docking | +2–3 days |
| MD case study | ~16–20 runs × 50 ns | 1–2 weeks on one GPU |

**Total, full scope: roughly 3–4 weeks of exclusive compute**, sequential
on this hardware (no second GPU, no cluster). This is what makes Part A
unworkable as an immediate next step — it assumes a compute budget the
DD-151 campaign is currently occupying, and even after the campaign ends,
3–4 weeks exclusive is more than "final validation and benchmarking before
publication" should cost on one workstation.

### A.8 What this generates for the paper (unchanged)

Fig 1 (automation comparison), Fig 2 (benchmark workflow), Fig 3 (paired
per-target BEDROC), Table 1 (per-target AUC/BEDROC/EF1%/EF5% + analog-
excluded pass), Fig 4 (MD interaction persistence), Supplementary (YAML
configs, interactions.csv, rankings, run manifests, evaluation script,
Zenodo DOI).

### A.9 Open decisions (unchanged, still open)

1. Reference pose for retention: redocked vs. crystal-pose. Prototype
   both on one target.
2. Headline retention metric: fingerprint similarity vs. exact-feature
   retention score — pick after seeing pilot variance.
3. LIT-PCBA scope: full 15 vs. documented subset.
4. Whether GNINA (CNN scoring) joins the engine-robustness pass.

---

## Part B — Reduced Plan (recommended execution path)

Same experimental logic as Part A — same steps, same statistics, same bias
controls where they're cheap — with three deliberate cuts to fit the real
compute budget: fewer targets, smaller per-target libraries, and two of
the five bias controls deferred rather than run up front.

### B.1 What's cut and why

| Cut | Part A | Part B | Why |
|---|---|---|---|
| Pilot target count | 8 | **3** | Still spans protease / kinase / non-kinase classes; 8→3 is roughly a 2.7x reduction in docking+PLIP volume on its own |
| Per-target library size | ~1,250 cmpd (full DEKOIS target) | **300–500 cmpd** (subsampled actives + property-matched decoys) | Further ~2.5–4x reduction; subsampling keeps the property-matching, just fewer decoys per active |
| Engine-robustness (smina repeat) | Run on full pilot | **Deferred** to Phase 2 | +2–3 days for a robustness claim that's supplementary, not load-bearing for H1 |
| Docking-stochasticity (3-seed) | Run on 2 targets | **Deferred** to Phase 2 | Same reasoning — strengthens the paper, doesn't gate it |
| MD case study scale | 2 targets × 7–10 cmpd × 50 ns (16–20 runs) | **1 target × top-3 cmpd × 20–30 ns** (3 runs) | ~6x fewer runs, ~2x shorter each ≈ order-of-magnitude less GPU time |
| DEKOIS full / LIT-PCBA | In scope | **Explicitly deferred, "future work"** | 81 + 15 targets is a follow-on paper's worth of compute, not needed for a first submission's methodology claim |

Kept unchanged: Step 0 RMSD gate, no-score-gating rule, coverage-floor
reporting, reference-analog exclusion, BEDROC as headline metric, paired
Wilcoxon statistics, feature-schema freeze-and-reuse discipline. These are
what make the result defensible, and none of them cost meaningful compute.

### B.2 Phase 0 — now, while DD-151 is still running (zero compute cost)

Everything here is I/O, scripting, or curation — none of it touches the
CPU pool the campaign needs.

- Pick the 3 pilot targets: **Thrombin** (protease, deep literature, clean
  site), **CDK2** (kinase, hinge-binding — the strongest retention
  signal), and **COX-2 or PPAR-γ** (non-kinase, hydrophobic-pocket
  contrast). Confirm exact DEKOIS 2.0 IDs and structure quality at
  download time.
- Subsample each target's DEKOIS actives/decoys down to 300–500 compounds,
  preserving the property-matched decoy ratio.
- Write the BEDROC/EF/AUC evaluation script (version-controlled, one
  script for every arm of both experiments) — pure code against the schema Dock2MD
  already emits.
- Write the `rank --config` arm YAMLs (§A.3 Step 3) and check each parses
  before any target is docked. **Done** — the four configs live under
  `benchmark/configs/experiment_{a,b}/` and CI asserts their invariants.
  Worth having done early: every similarity arm is inexpressible inline, so a
  config error would otherwise surface only after the docking and PLIP compute
  was already spent.
- Freeze the feature schema definition ahead of the first real
  `--feature-schema-output` run.
- Fix the frozen artifact layout (§A.3 Step 2b) and confirm `--keep-complexes`
  is in the Step 2 command for every target. Complexes are transient by
  default, so omitting it silently discards the artifacts Experiment B
  depends on -- and the omission is only discovered once the docking that
  produced them is gone.
- Reuse `DHODH_TOP20_BENCHMARK.md`'s [deleted 2026-10-01; recover with
  `git show 0e6c22c:docs/DHODH_TOP20_BENCHMARK.md`] existing real 1,557-compound run
  as-is for the automation-claim figure (Fig 1 / §A.8) — do not rerun it,
  nothing in this plan changes what it already demonstrated.

### B.3 Phase 1 — after DD-151 finishes (~2026-08-20 to 08-22), full CPU available

- Step 0 redock-and-grade on the 3 crystal ligands — trivial, minutes.
- Step 1 docking: 3 targets × ~400 cmpd ≈ 1,200 poses, Vina, 8 cores —
  **hours, not days**.
- Step 2 `screen`/PLIP pass — similarly **hours**.
- Step 3 three rankings via `rank --config` over the one shared
  `interactions.csv` (baseline / similarity / geometry) — minutes.
- Step 4 BEDROC/EF1%/EF5%/AUC evaluation, paired Wilcoxon across the 3
  targets — minutes. (Note: 3 targets is a thin N for a paired
  nonparametric test; report the numbers honestly and treat statistical
  significance as provisional until Phase 2 widens N — this is a real
  limitation of the reduction, not hidden by it.)
- Reference-analog exclusion pass and coverage-floor report — cheap
  filtering over data already produced, no new compute.

**Estimated Phase 1 wall-clock: 1–2 days total**, entirely after the
campaign's CPU is free again.

### B.4 Phase 2 — optional, gated on Phase 1 results

Only pursued if Phase 1's BEDROC delta looks real and directionally
supports H1.

- ~~MD case study: 1 target × top-3 compounds (dedupe across the arms compared)
  × 20–30 ns — a few GPU-days, not weeks.~~ **WITHDRAWN** (spec §0.0);
  revisit only as a separate campaign with its own pre-registration.
- If time/compute allow afterward: smina engine-robustness repeat, 3-seed
  stochasticity check, expansion from 3 → the full 8-target pilot list.

### B.5 Explicitly deferred to "future work" in the paper

Full DEKOIS 2.0 (81 targets), LIT-PCBA (15 targets), the 2-target/16–20-run
MD case study at full scale. A tools paper's reviewers expect a sound,
bias-controlled methodology and a credible pilot result — not a completed
benchmark at DUD-E/DEKOIS-publication scale. Framing these as pre-
registered future work is a defensible, common pattern, not a weakness to
hide.

### B.6 Timeline summary

| Date (approx.) | Event |
|---|---|
| Now – 2026-08-20/22 | Phase 0 (dataset curation, script writing) in parallel with DD-151's remaining ~18 runs |
| 2026-08-20/22 | DD-151 campaign finishes; full CPU/GPU freed |
| +1–2 days | Phase 1 (3-target reduced pilot, real BEDROC/EF numbers) complete |
| Decision point | Go/no-go on Phase 2 based on Phase 1 result |
| +3–5 days (if Phase 2 pursued) | Reduced MD case study complete |

**Total added exclusive-compute cost versus Part A: roughly 2–7 days
instead of 3–4 weeks**, with the expensive parts (full DEKOIS, LIT-PCBA,
full-scale MD, engine-robustness, seed-stability) explicitly deferred
rather than silently dropped — they remain in Part A above as the record
of what a fuller version of this study looks like, to execute later if the
publication timeline allows or a reviewer asks for it.
