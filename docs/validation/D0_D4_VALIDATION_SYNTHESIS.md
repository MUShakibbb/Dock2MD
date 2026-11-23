# D0-D4 Validation Synthesis

> **Wording note (2026-10-31).** Where this document says "pre-registered" or "pre-registration", read "pre-specified": the design was fixed in a version-controlled file before its data, but the repository was private, so no public, independently timestamped record exists. The word is kept as the record of what was written. See the standing note in the evidence map of `docs/evidence/EVIDENCE_LEDGER_part4.md`.

> **Results at a glance** (added 2026-09-24; restates §1, adds nothing):
>
> | Contrast | Status | Result |
> |---|---|---|
> | D2 vs D0: Vina + Dock2MD rank fusion vs Vina | specified before running (DD-197) | **positive**: +0.090 BEDROC, p = 0.00233, survives Bonferroni |
> | D3 vs D1: CNNscore + reference similarity vs CNNscore | specified before running (DD-197) | **null**: −0.004, p = 0.869 |
> | D4 vs D1: CNNscore + curated-site contact score vs CNNscore | decision rule from DD-197; D4 design recorded with its result (DD-198) | **negative**: 13/19 targets worse, pooled −0.123, combined p = 1.0000 |
> | D2 vs D1 | **post hoc** | descriptive only (§2) |
>
> One of the three specified contrasts is positive. **D4, the curated-site
> contact score in `curated_site_score.py`, is the newest ranking module, and
> it did not improve on CNNscore.** It lost its own test.
>
> On "pre-registered": DD-197 was committed 2026-08-26 14:42 (+06), stating
> no ranking had yet run. It was not published before the results existed
> (it reached `main` on 2026-08-30), so the ordering rests on the local
> commit record. D4's design first appears in git beside its result.

**Provenance.** This document:

- synthesizes the frozen D0-D4 validation outputs (all five ranking arms,
  every per-target BEDROC/EF/ROC-AUC/tie-diagnostic number below) into one
  unified record;
- is derived exclusively from existing validation reports and ranking
  files already produced by prior, separately-authorized work -- see
  "Reproducibility" below for the exact artifacts;
- **contains no new ranking experiment**: no `dock2md rank` invocation, no
  docking, no reranking, and no modification of any D0-D4 output was
  performed to produce it;
- treats the D2-vs-D1 comparison (Section 2) as **exploratory/descriptive
  throughout**, because it was never pre-registered in DD-197 or DD-198 --
  no p-value, confidence interval, or significance label is attached to it
  anywhere in this document;
- is intended as the **canonical bridge between the frozen validation
  record (DD-195/196/197/198) and manuscript preparation** -- the
  Results-section numbers should trace back to this file, and this file's
  numbers trace back to the artifacts listed in "Reproducibility."

This document is **not itself a design decision**: no new scientific
conclusion is recorded here beyond what DD-197 and DD-198 already froze,
it is not a substitute for either DD, and it does not modify them. Section
5's "manuscript-level interpretation" is explicitly a **synthesis/
manuscript-oriented interpretation of already-frozen results**, not a new
scientific decision or claim requiring its own DD. Reviewed and approved
2026-08-26; intended as a standing reproducibility record, kept
indefinitely, not deleted after manuscript use.

**Source discipline**: every number below is read from files already on
disk (`validation_d_output/validation_d_report.json`,
`validation_d_output/d4_report.json`, and the frozen `*_final_ranking.csv`
files under `validation_d_output/rankings/`). The only new computation
performed is the D2-vs-D1 descriptive pass (Section 2), which reuses
DD-197's own `evaluate_enrichment_reference.py` functions verbatim against
the already-frozen D1/D2 ranking files -- no `dock2md rank` invocation, no
input modified, no weight touched. This document records analysis only;
it does not itself alter DD-197 or DD-198.

## Reproducibility

Every artifact this synthesis depends on, with its **real, verified**
location (inspected directly, not assumed):

**In this repository** (`docs/DESIGN_DECISIONS.md`):
- **DD-195** (`## DD-195`, GNINA rescoring implementation for Validation D)
- **DD-196** (`## DD-196`, `AtomMapper` reconstruction-failure tracking)
- **DD-197** (`## DD-197`, Validation D methodology; pre-specifies the
  D2-vs-D0 and D3-vs-D1 contrasts this synthesis reports in Section 1)
- **DD-198** (`## DD-198`, arm D4/CSCS; records the D4-vs-D1
  contrast this synthesis reports in Section 1)

**On the frozen campaign data drive**
(`/mnt/d/Research_works/Dock2MD/benchmark_data/campaign/DEKOIS/`, outside
version control by this project's own convention for heavy MD/docking
output — see `AGENTS.md`):
- `gnina_screen_all_checksums.sha256`, `gnina_screen_all_FROZEN_manifest.json`,
  `receptor_checksums.sha256`, `gnina_rescore_pose1_MANIFEST`,
  `gnina_step0_redock_MANIFEST` — real, existing checksum/manifest files
  covering the frozen GNINA screen/rescore/redock outputs this synthesis's
  D1/D3/D4 arms read from.
- Per-target `<target>/gnina_screen_out/interactions.csv` (D1/D3/D4) and
  `<target>/screen_out/interactions.csv` (D0/D2) — the real interaction
  datasets every arm's ranking was computed from.
- `EXPANDED_CANDIDATE_POOL.json` — the authoritative 21-target pool.

**Not currently in either location — a real gap, disclosed rather than
worked around**: the five arms' `final_ranking.csv` files (104 real files:
84 from the original D0-D3 run plus 20 from D4), and the four analysis
reports this synthesis's numbers were read from
(`validation_d_report.json`, `d4_report.json`, `d2_d1_descriptive_report.json`,
and the D0-D3 rankings' own `rankings_checksums.sha256` — which covers
only the original 84 D0-D3 files, not the 20 D4 rankings added later)
currently exist **only inside this Claude Code session's job scratch
directory**, not in the repository and not on the D: drive campaign data
store. That location is ephemeral and is cleaned up when the job is
deleted. **These artifacts should be copied to a durable location
(e.g. the campaign data store, or `D:\Research_works\Dock2MD\Publication\Important`
per your own earlier note) before this session ends, or the numeric
results in this document will outlive the files that produced them.**
This has not been done as part of this edit, since it is a real action
beyond "create only `docs/validation/D0_D4_VALIDATION_SYNTHESIS.md`" —
flagged here for your decision.

**Analysis/orchestrator scripts**: the scripts that produced these
results (`run_validation_d.py`, `run_d4_rank.py`, `run_d4_analysis.py`,
`run_d2_d1_descriptive.py`, `build_curated_sites.py`,
`evaluate_enrichment_reference.py`) also exist **only in this session's
job scratch directory, not in the repository**. Verified by directly
searching the repository (`find ... -iname "run_validation_d*.py" ...`)
before writing this section — no such file exists in the repo today. If
long-term reproducibility of the exact commands is wanted, these scripts
would need to be committed somewhere in the repository (e.g. under an
`experiments/` or `scripts/` directory) as a separate, deliberate action;
none is proposed or performed here.

> **Correction, 2026-09-24: both gaps above are closed, and the two
> paragraphs are kept as written for history.**
>
> - **Rankings and reports.** The 104 rankings and 3 reports are archived,
>   byte-identical and checksummed, in
>   `D:/Research_works/Dock2MD/Publication/Important/D0_D4_validation_archive/`
>   (`D0_D4_ARCHIVAL_MANIFEST.md`). The whole original session scratch
>   (job `60d914a2`: `validation_d_output/`, the D4 design and
>   reconciliation documents, the DD drafts and the arm configs) is copied
>   beside it with original file times preserved:
>   `…/Important/validation_d_session_scratch_60d914a2/`.
> - **Scripts.** The orchestrator scripts are in `benchmark/validation_d/`
>   (PR #195). `evaluate_enrichment_reference.py`, which they load from
>   their own directory, was missing. It is now committed there. It is
>   byte-identical to `benchmark/evaluate_enrichment.py` at `238e6cd`
>   (2026-08-24, DD-190), which stayed unchanged until DD-230 altered it
>   on 2026-09-11. The spec it implements,
>   `docs/BENCHMARK_EVALUATION_SPEC.md`, is unchanged since then.
> - **Two further files the scripts need were never committed.** Both are now
>   committed from the scratch copy:
>   - `curated_sites_resolved.json` is D4's frozen residue-set input. It is
>     read by `run_d4_rank.py` and `run_d4_analysis.py`, and was written by
>     `build_curated_sites.py` at 20:43:54, 65 s before the first D4 ranking.
>   - `build_synthetic_fixture.py` is the self-test support for
>     `run_validation_d.py --synthetic-test`.
> - **The four arm configs, as run, are now in
>   `benchmark/validation_d/configs/`** (pass `--config-dir` there). They
>   define D0–D3.
>   - D0 (`baseline_docking_score.yaml`) is identical to
>     `benchmark/configs/experiment_b/`.
>   - **D2's `dock2md_production.yaml` is not.** The run used REFLIG from
>     each engine's own interaction table as the similarity reference
>     (`identifier: REFLIG`, `interactions_csv`, `pose: 1`). That is DD-197's
>     gate 3 definition. Experiment B's committed file uses the crystal
>     ligand SDF instead. The D2 and D3 configs were edited at 15:30 on
>     2026-08-26: after DD-197, and 8 min before the rankings. This brings
>     them into line with DD-197; it is not a change after results.
>     **Rebuilding D2 from the experiment_b config would use a different
>     reference.**
>   - D1 and D3 were never committed anywhere before now.
>
> With these files, `run_validation_d.py --synthetic-test` runs end to end
> from committed code (2026-09-24, exit 0).

---

## 0. What is confirmatory/pre-specified vs. exploratory/post-hoc

*Corrected 2026-09-24. This table said "Pre-registered" for all three rows.
Pre-registration needs a public, timestamped record made before the data;
git holds none for these contrasts. The basis for each row is stated
instead.*

*The original session files, archived with their times preserved (see
Reproducibility), agree with that basis. All times are 2026-08-26 (+06),
from the local clock:*

- *The evaluator was last modified at 14:24 and DD-197 was committed at
  14:42. The 84 D0–D3 rankings were generated at 15:38–15:39.*
- *`D4_design_proposal.md` was last modified at 20:43:41. The 20 D4
  rankings were generated at 20:44:59–20:45:01, 78 s later.*

*These are local, editable file times, not a public pre-data record.
They support "specified before running". They do not upgrade it to
"pre-registered".*

| Comparison | Status | Basis |
|---|---|---|
| D2 vs D0 | **Pre-specified, confirmatory** | Contrast and decision rule in DD-197, committed 2026-08-26 14:42 (+06) stating no ranking had run. Not published before the results (reached `main` 2026-08-30). |
| D3 vs D1 | **Pre-specified, confirmatory** | Same as D2 vs D0 (DD-197). |
| D4 vs D1 | **Pre-specified contrast and rule; implementation recorded with the result** | Contrast and decision rule from DD-197. D4's implementation (residue sets, CSCS formula) first appears in git at 21:48, beside DD-198's result at 21:50. |
| **D2 vs D1** | **Post-hoc, descriptive/exploratory — never pre-registered** | This synthesis |

No inferential test (Wilcoxon, permutation, Bonferroni) is presented for
D2 vs D1. Reporting one now, after all other results are known, would be
exactly the kind of retroactive confirmatory framing this project's own
standing discipline (DD-192/193/194/197's "report as clean negatives, not
smoothed over") exists to prevent. Only descriptive statistics (per-target
values, deltas, median/mean, direction counts) are reported for this pair.

---

## 1. The three previously established, pre-specified results — reconstructed, not recomputed

### D2 vs D0 (Vina + Dock2MD ranking vs. Vina score alone) — DD-197

- **Population**: N = 20 of 21 (`mdm2` excluded, gate 5: 4 actives < 5).
  `jnk2` **is included** here (D0/D2 do not depend on a curated site).
- **Result**: median BEDROC delta = **+0.090** (bootstrap 95% CI
  [0.017, 0.176]), Wilcoxon p = **0.00233** (two-sided, exact, N=20).
  **Bonferroni: survives** (α_corrected = 0.025).
- **Conclusion (as frozen)**: Dock2MD's interaction-aware ranking
  **improves on raw Vina docking score**.

### D3 vs D1 (GNINA CNNscore + REFLIG interaction-similarity vs. CNNscore alone) — DD-197

- **Population**: same N = 20 (`mdm2` excluded, `jnk2` included).
- **Result**: median BEDROC delta = **−0.004** (bootstrap 95% CI
  [−0.054, 0.042]), Wilcoxon p = **0.869**. **Bonferroni: does not
  survive.**
- **Conclusion (as frozen)**: no evidence that similarity to REFLIG's own
  interaction fingerprint adds anything beyond CNNscore. DD-197's own
  audit further established that `interaction_similarity` specifically
  measures similarity to **one observed reference ligand**, not an
  independent biological-interaction-quality signal — the null result is
  about that narrower question.

### D4 vs D1 (GNINA CNNscore + independent curated-site CSCS vs. CNNscore alone) — DD-198

- **Population**: N = 19 of 21 (`mdm2` excluded via the same gate 5;
  `jnk2` **excluded architecturally** — no defensible curated ATP-site
  exists for its DFG-out reference ligand, a D4-specific exclusion
  unrelated to `mdm2`'s).
- **Result**: 13/19 targets negative BEDROC delta, pooled permutation
  delta = **−0.123**. Wilcoxon p = 0.0494 (two-sided); permutation p =
  1.0000 (one-sided, upper-tail, testing the pre-specified improvement
  direction — correctly reflects the negative pooled effect, not a
  computation error). Combined p = 1.0000. **Bonferroni: does not
  survive.**
- **Two distinct claims (kept separate, per DD-198)**: CSCS
  **substantially reduced** DD-193's tie/cardinality problem (44% max tie
  fraction → 0–13%, confirmed empirically); it **did not demonstrate an
  improvement** over CNNscore alone under the pre-specified combined
  rule, with the observed effect predominantly negative.

---

## 2. The missing comparison — D2 vs D1, descriptive/exploratory

**Population**: N = 20 of 21 (`mdm2` excluded via the same gate 5 as
D2-vs-D0/D3-vs-D1; `jnk2` **included** — this comparison, like D0/D2/D1/D3,
does not depend on a curated site). Same population D2-vs-D0/D3-vs-D1
already used — no denominator change.

### Per-target BEDROC(α=20), EF@1%, EF@5%, ROC-AUC and D2−D1 deltas

| Target | n | D1 BEDROC | D2 BEDROC | Δ BEDROC | Δ EF@1% | Δ EF@5% | Δ AUC |
|---|---|---|---|---|---|---|---|
| pygl-out | 391 | 0.030 | 0.488 | **+0.458** | +13.96 | +8.38 | +0.406 |
| igf1r | 379 | 0.135 | 0.285 | +0.150 | 0.00 | +4.27 | +0.207 |
| cox2 | 389 | 0.799 | 0.923 | +0.125 | 0.00 | +2.78 | +0.106 |
| alr2 | 386 | 0.099 | 0.206 | +0.108 | 0.00 | +2.76 | +0.071 |
| gr | 379 | 0.136 | 0.176 | +0.040 | 0.00 | +1.42 | −0.013 |
| erbb2 | 395 | 0.379 | 0.394 | +0.015 | 0.00 | +1.41 | +0.074 |
| pnp | 393 | 0.369 | 0.379 | +0.010 | 0.00 | −1.40 | +0.137 |
| er-beta | 384 | 0.453 | 0.453 | +0.0003 | +6.86 | −1.37 | +0.028 |
| jnk2 | 379 | 0.196 | 0.191 | −0.005 | −6.77 | 0.00 | +0.122 |
| prkcq | 376 | 0.249 | 0.233 | −0.017 | 0.00 | 0.00 | +0.014 |
| rock-1 | 379 | 0.197 | 0.166 | −0.031 | −7.29 | 0.00 | +0.322 |
| vegfr1 | 380 | 0.319 | 0.249 | −0.069 | −6.79 | 0.00 | −0.136 |
| p38-alpha | 381 | 0.513 | 0.420 | −0.093 | −13.61 | 0.00 | +0.107 |
| itk | 386 | 0.308 | 0.200 | −0.108 | 0.00 | −2.76 | −0.038 |
| parp-1 | 377 | 0.589 | 0.481 | −0.108 | 0.00 | −3.05 | +0.064 |
| bcl2 | 397 | 0.344 | 0.230 | −0.114 | −14.18 | −1.42 | +0.049 |
| pde5 | 387 | 0.364 | 0.175 | −0.188 | −13.82 | −4.15 | −0.147 |
| hmgr | 399 | 0.718 | 0.500 | −0.218 | 0.00 | −5.70 | −0.002 |
| thrombin | 389 | 0.560 | 0.328 | −0.232 | −8.10 | −3.24 | −0.128 |
| hiv1pr | 394 | 0.421 | 0.186 | −0.235 | −19.70 | −5.91 | +0.026 |

**Summary**: **8 of 20 targets positive (D2 > D1), 12 of 20 negative
(D1 > D2)**, 0 exact ties. Median ΔBEDROC = **−0.0239**. Mean ΔBEDROC =
**−0.0257**. No formal significance test is reported (see §0).

**Reading this table**: the single large positive outlier (`pygl-out`,
+0.458) is real and not excluded (§6 safeguard: no cherry-picking) — it
also corresponds to D1's own near-floor BEDROC there (0.030, the weakest
CNNscore result in the whole 20-target set), so D2's improvement at that
target is partly a "low baseline to improve on" effect, stated here rather
than left implicit. Excluding it does not flip the direction of the
median (still negative), so it is not doing all the work of the negative
median either.

**A distinction worth stating explicitly, to avoid a misreading of §3's
master table**: the master table's D1/D2 column medians (0.354 vs. 0.267,
a 0.087 gap) and this section's median of **per-target D2−D1 deltas**
(−0.024) are two different statistics and are not expected to agree. The
former is the difference between two independently-computed medians
(median-of-D1 minus median-of-D2, order-statistics on two separately
sorted lists); the latter is the median of twenty individual, paired
target-level differences. The paired statistic is the correct one for
characterizing "how much does D2 change relative to D1 per target," and
is the number reported as the headline descriptive result in §0/§2;
the larger-looking column-median gap in §3 should not be read as a second,
larger effect size — it reflects the same twenty numbers arranged
differently, not additional evidence.

**Characterization, consistent with both statistics**: D2 was
**competitive with CNNscore overall, but CNNscore had the better
descriptive performance on this corpus** — the difference is not
presented as statistically significant, since D2 vs D1 was exploratory/
post-hoc. Target-specific differences ran substantially in both
directions (D2 well ahead on `pygl-out`, +0.458; well behind on `hiv1pr`,
−0.235, and `thrombin`, −0.232) — **D2 was not a failure; it was a
weaker overall arm than CNNscore on this corpus, while clearly
outperforming its own Vina baseline** (§1, D2 vs D0).

---

## 3. Unified D0–D4 master comparison table (BEDROC α=20)

> **Primary pre-specified contrasts**: D2−D0, D3−D1, D4−D1 (§1).
> **Exploratory cross-arm comparison**: D2 vs D1 (§2).
> The table below is a **descriptive overview of all five arms side by
> side, not a five-way inferential experiment.** No p-value, CI, or
> significance claim attaches to any comparison drawn directly from this
> table except the three pre-specified pairs already reported in §1; any
> other pairwise reading of it (e.g. D0 vs D3, D2 vs D4) is unregistered
> and, like D2-vs-D1, would need to be labeled and treated as exploratory
> if used.

Populations differ per arm exactly as frozen (§1); cells are blank where
a target was excluded for that specific arm-set, not zero.

| Target | D0 (Vina) | D1 (CNNscore) | D2 (Vina+D2MD) | D3 (CNNscore+REFLIG-sim) | D4 (CNNscore+CSCS) |
|---|---|---|---|---|---|
| thrombin | 0.535 | 0.560 | 0.328 | 0.348 | 0.176 |
| p38-alpha | 0.209 | 0.513 | 0.420 | 0.359 | 0.325 |
| cox2 | 0.838 | 0.799 | 0.923 | 0.851 | 0.256 |
| alr2 | 0.284 | 0.099 | 0.206 | 0.132 | 0.117 |
| bcl2 | 0.205 | 0.344 | 0.230 | 0.275 | 0.394 |
| er-beta | 0.328 | 0.453 | 0.453 | 0.454 | 0.565 |
| erbb2 | 0.110 | 0.379 | 0.394 | 0.554 | 0.331 |
| gr | 0.102 | 0.136 | 0.176 | 0.187 | 0.232 |
| hiv1pr | 0.182 | 0.421 | 0.186 | 0.371 | 0.498 |
| hmgr | 0.050 | 0.718 | 0.500 | 0.731 | 0.230 |
| igf1r | 0.304 | 0.135 | 0.285 | 0.233 | 0.055 |
| itk | 0.078 | 0.308 | 0.200 | 0.268 | 0.077 |
| jnk2 | 0.189 | 0.196 | 0.191 | 0.187 | *excluded* |
| mdm2 | *excluded (gate 5) in every arm* | | | | |
| parp-1 | 0.223 | 0.589 | 0.481 | 0.567 | 0.199 |
| pde5 | 0.030 | 0.364 | 0.175 | 0.268 | 0.142 |
| pnp | 0.174 | 0.369 | 0.379 | 0.444 | 0.534 |
| prkcq | 0.223 | 0.249 | 0.233 | 0.175 | 0.099 |
| pygl-out | 0.200 | 0.030 | 0.488 | 0.290 | 0.035 |
| rock-1 | 0.070 | 0.197 | 0.166 | 0.204 | 0.209 |
| vegfr1 | 0.185 | 0.319 | 0.249 | 0.261 | 0.178 |
| **Median** | **0.195** | **0.354** | **0.267** | **0.282** | **0.209** |
| **N** | 20 | 20 | 20 | 20 | 19 |

EF@1%/EF@5%/ROC-AUC per-target values for all five arms are in the
per-target dumps already generated (`d0_d3_per_target_dump.txt`,
`d4_report.json`); omitted from this table for width, available if wanted
for the manuscript's supplementary table.

**Arm key** (restated per your framing):

| Arm | Method |
|---|---|
| D0 | Vina docking score |
| D2 | Vina + Dock2MD interaction-aware ranking |
| D1 | GNINA CNNscore |
| D3 | GNINA CNNscore + REFLIG interaction similarity (reference-anchored) |
| D4 | GNINA CNNscore + independent curated-site CSCS (reference-independent) |

---

## 4. The three questions, kept explicitly separate

**Q1 — Does Dock2MD improve conventional Vina scoring?** → **D2 vs D0**.
**Yes, confirmatory.** Median BEDROC delta +0.090, Wilcoxon p = 0.0023,
survives Bonferroni.

**Q2 — Does Dock2MD interaction information add value on top of GNINA
CNNscore?** → **D3/D4 vs D1**. **No, for both formulations tested.**
Neither D3 (reference-anchored similarity) nor D4 (independent curated-
site quality) demonstrated an improvement over CNNscore alone under their
respective pre-specified rules.

**Q3 — Which complete ranking system performs better overall, D2 or D1?**
→ **the new D2-vs-D1 comparison.** **Descriptively, D1 > D2 on this
corpus** (12/20 targets favor D1, median delta −0.024), but this has
**no confirmatory status** — it was never pre-registered, and the effect
size is small relative to Q1's registered result.

**Q3 does not follow from Q1 or Q2, and is not inferred from them here.**
Q1 establishes Dock2MD's ranking helps *Vina*, in isolation. Q2
establishes Dock2MD's tested interaction metrics do not help *GNINA
CNNscore*, in isolation. Neither logically determines whether the
*complete* D2 system beats the *complete* D1 system — that requires
comparing D2 to D1 directly, which is exactly what was missing and is now
supplied descriptively in §2. The two facts turn out to point the same
qualitative direction here (CNNscore alone is a strong baseline; adding
Dock2MD's ranking on top of either engine does not clear it), but that is
an empirical finding of the direct comparison, not a deduction from Q1/Q2.

---

## 5. Manuscript-level interpretation

**This section is a synthesis/manuscript-oriented interpretation of the
already-frozen results above, not a new scientific decision or claim.**
Every number it references was established in Sections 1-3 (which trace
to DD-197/DD-198) or Section 2 (exploratory); nothing here asserts a new
finding beyond how to present the existing ones. Draft, for your edit.

**The anchor sentence** — the precise framing this synthesis commits to,
chosen deliberately over the stronger but unsupported "Dock2MD ranking is
inferior to CNNscore":

> **Dock2MD's ranking layer demonstrated measurable benefit when applied
> to Vina docking scores, but the same ranking framework did not
> demonstrate incremental benefit when applied to GNINA CNNscore. In the
> direct exploratory comparison, CNNscore alone was descriptively stronger
> than the Vina-plus-Dock2MD configuration.**

> Across a 20–21-target DEKOIS-derived benchmark, Dock2MD's interaction-
> aware ranking significantly improved enrichment over raw Vina docking
> score (median ΔBEDROC(α=20) = +0.090, Wilcoxon p = 0.0023, N = 20,
> surviving Bonferroni correction; DD-197). The same ranking machinery,
> applied on top of GNINA's CNNscore, did not demonstrate a corresponding
> improvement — neither when anchored to a reference ligand's own
> interaction fingerprint (D3; median ΔBEDROC = −0.004, p = 0.869) nor
> when driven by an independently curated, reference-free biological-site
> contact score (D4; 13/19 targets negative, pooled ΔBEDROC = −0.123,
> combined p = 1.000; DD-198). A direct, exploratory (non-pre-registered)
> comparison of the two complete ranking systems, Vina-plus-Dock2MD-
> ranking (D2) versus CNNscore-alone (D1), found CNNscore alone
> descriptively ahead on this corpus (12 of 20 targets favoring D1,
> median ΔBEDROC = −0.024) — a small, unregistered effect reported for
> completeness rather than as a confirmed finding. Taken together, these
> three results suggest a pattern of **base-score dependence** rather than
> a uniform verdict on interaction-aware ranking: Dock2MD's ranking layer
> improves a weaker base scorer (Vina + Dock2MD > Vina) but did not
> demonstrate the same incremental benefit on a stronger one (CNNscore +
> Dock2MD ≈/below CNNscore alone) — consistent with GNINA's CNNscore
> already encoding structural/interaction information whose contribution
> leaves comparatively less room for the current ranking layer to add.
> Whether some other interaction-aware formulation could close that gap
> is not addressed by this data and is not claimed either way.

**Handling each possible outcome objectively, as instructed**:
- *If D2 > D1 pooled*: would have been reported as a positive, possibly
  important result quantifying the advantage. **Not the case here** —
  descriptively D1 leads.
- *If D1 > D2 pooled*: reported clearly. **This is the observed
  direction** (12/20, median −0.024), stated as descriptive, not proof —
  never as "D2 is inferior," which the data does not establish.
- *If similar/no clear separation*: the magnitude here (median −0.024,
  8/20 vs 12/20) is closer to "no clear separation" than to a large,
  decisive gap — the manuscript language above already reflects this by
  calling it "small" and "descriptive."

**The base-score-dependence reading, stated as its own point**: the
qualitative pattern — Dock2MD's ranking helping Vina but not
demonstrably helping CNNscore — is consistent with a base-score-dependent
effect, not a fixed property of the ranking layer itself. This is offered
as the most defensible interpretation the data supports, not as an
established mechanism; no experiment here directly tests *why* CNNscore
leaves less room to improve on.

**What D3 and D4 each add, kept distinct**: D3 tests whether ranking
by similarity to one observed reference ligand's contacts helps — a
question about *reproducing a known binder's pattern*. D4 tests whether
an independently curated, reference-free definition of "correct"
biological contacts helps — a question about *chemical/biological
correctness independent of any single observed ligand*. Both returned
null/negative results, but they are different hypotheses about different
kinds of interaction information, tested on different metric formulations
(D3: binary/geometry-weighted Jaccard against REFLIG; D4: CONTINUOUS_TYPES-
restricted CSCS against a curated site) — **the combined evidence bounds
what has been tested, not what is possible.** It is not evidence that
interaction-aware ranking is inherently ineffective; it is evidence that
these two specific, real formulations did not clear CNNscore's bar on
this corpus.

**Why D4's negative result is methodologically the stronger of the two**,
worth stating explicitly for the manuscript: D4 was not merely a metric
that happened to fail to improve ranking — it specifically targeted and
resolved a known, previously diagnosed defect first. The trajectory is
**DD-193 identified a cardinality/tie problem → CSCS was redesigned to
address it → the tie problem was substantially reduced, confirmed
empirically (44% max tie fraction → 0–13%) → the resulting, now-continuous
metric still did not improve ranking over CNNscore.** That sequencing
matters: the negative result cannot be attributed to the metric being
technically incapable of producing a fine-grained ranking (the tie data
rules that out directly) — it is a negative result about the *biological
hypothesis* itself, on a representation that was independently confirmed
to be working as designed. That is a materially stronger claim than a
negative result from an untested or still-coarse metric would be.

---

## 6. Safeguards checklist (confirming, not asserting)

- No `dock2md rank` invocation was made in producing this synthesis
  (verified: only `read_ranking_csv` calls against existing files).
- No frozen `final_ranking.csv` was modified.
- No weight, curated residue set, or scoring formula was touched.
- No new metric was introduced.
- No docking was run.
- All 21 pool targets appear somewhere in this synthesis; none silently
  dropped — `mdm2` and `jnk2`'s exclusions are stated explicitly per arm,
  not omitted from the tables.
- D2-vs-D0, D3-vs-D1, D4-vs-D1 are reported exactly as their respective
  DDs froze them — no numbers recomputed, no conclusions altered.
- D2-vs-D1 is clearly and repeatedly labeled descriptive/post-hoc, never
  given a p-value or a "survives"/"significant" label.

---

Nothing has been committed. This is the complete analysis and proposed
manuscript framing for your review, per your instruction to see it before
anything is written to DD-197/DD-198 or elsewhere.
