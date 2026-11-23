# Experiment A — Geometry ablation — runbook

**Status: front-end built, NOT executed.** This runbook documents how to run
Experiment A once the owner authorizes it. Until then, `run_experiment_a.py`
defaults to `--dry-run` and computes nothing.

Spec authority: `docs/BENCHMARK_EVALUATION_SPEC.md` (frozen pre-registration).
The evaluation script that consumes this pipeline's output is
`benchmark/evaluate_enrichment.py`.

---

## The question

> Does the Geometry layer add information beyond interaction similarity?

Arms (they differ by **exactly one key** — the geometry flag):

| arm | config | meaning |
|-----|--------|---------|
| `g0` | `configs/experiment_a/g0_geometry_off.yaml` | `interaction_similarity`, Geometry **OFF** (binary presence/absence) |
| `g1` | `configs/experiment_a/g1_geometry_on.yaml` | `interaction_similarity`, Geometry **ON** (each shared contact weighted by geometric quality) |

Both re-rank the **one frozen** `interactions.csv` from the single docking/PLIP
pass (spec §0.3). Docking score is the representative-pose selector only; it is
absent from the ranking metric by design, so this is a clean ablation of
Geometry, not a comparison against docking (that is Experiment B).

## The frozen pilot set (co-equal, never reclassified by results)

- thrombin / 3RM2 (1.23 Å)
- p38-alpha / 1OUK (2.50 Å)
- cox2 / 1CX2 (3.0 Å) — **reference-quality waiver recorded in spec §6.1 gate 6**;
  kept co-equal; the waiver is pre-Experiment-A and non-retroactive. COX-2 is
  **not** dropped or demoted on the basis of any enrichment result.

AR (1E3G) is excluded by the §6.1 coverage gate and retained as an
input-robustness finding; it is not part of the benchmark.

## One frozen dataset — the load-bearing rule

Docking and PLIP ran ONCE. Every arm of both experiments is a **re-ranking** of
that one dataset via `dock2md rank` (spec §0.3). The frozen artifacts
(`poses/`, `screen_out/`, retained `complexes/`, `checksums.sha256`) are
**never regenerated**. If any of them changes, both experiments must be re-run
against the new dataset — a partial refresh silently compares arms over
different inputs. `evaluate_enrichment.py --require-frozen-dataset` re-checks
the checksums before scoring, and refuses on any mismatch.

**The frozen dataset is experimental data for the manuscript. Do not treat
`poses/`, `screen_out/`, or `complexes/` as disposable intermediates.**

**DD-184 supersession (2026-08-23), recorded here as well as in
`docs/DESIGN_DECISIONS.md`, so a reader who starts at this runbook — not the
DD ledger — still gets it.** A real parser bug (Meeko flexible-macrocycle
glue/ring-closure atom-type tokens mis-parsed as blank-element heavy atoms)
caused 333/8,420 (3.95%) of poses to refuse reconstruction across the corpus.
DD-184 fixed the bug and the corpus was **regenerated then promoted in
place**: `screen_out/` now IS the DD-184-fixed, regenerated dataset (21/21
targets, 1/8,420 remaining failure, `erbb2/ZINC23172771`, a distinct
DD-103-territory case, unrelated to this fix). The pre-fix data was archived,
never deleted, at `screen_out_prefix184_baseline/` per target, with its own
freshly-generated `checksums_prefix184_baseline.sha256`. `checksums.sha256`
was regenerated to match the promoted (fixed) `screen_out/` — every path in
this runbook and in `run_experiment_a.py` that says `screen_out/` now reads
the DD-184-fixed dataset with no code change required. If Experiment A had
been executed before this promotion, it would have silently scored the
buggy-parser dataset; it was not (this runbook's own status line above
confirms: front-end built, not executed), so no re-run is owed for that
reason. `evaluate_enrichment.py --require-frozen-dataset`'s checksum check
still applies and now validates against the promoted dataset.

## The pipeline (what `run_experiment_a.py` does)

1. **Instantiate per-target configs.** The template YAMLs carry one placeholder,
   `reference_compound.pose: REPLACE_ME/crystal_ligand.sdf`. For each target it
   is substituted with that target's crystal reference ligand
   (`<campaign>/<target>/<target>_ref.sdf`) — a file *path*, not a scientific
   parameter. Nothing else in the file moves, so g0 and g1 stay identical except
   for the geometry key.
2. **Rank both arms.** For each target:
   `dock2md rank --config <g0> --interactions <target>/screen_out/interactions.csv -o <out>/<target>_g0_final_ranking.csv --receptor <target's DEKOIS2 protein.pdb, DD-187> --overwrite`
   and the same with `g1`. `dock2md rank` reads the frozen `interactions.csv`
   (+ its `.summary.csv` companion) and writes `final_ranking.csv` with columns
   `compound_id`, `is_reference_compound`, and one column per declared ranking
   metric (`fingerprint_similarity` for Experiment A's `single`-strategy
   arms; an aggregate strategy like Experiment B's `weighted_rank_sum` also
   gets `aggregate_rank_value`) — verified directly against real output
   (DD-189); NOT `identifier`/`ranking_score`, an assumed schema that was
   never checked against a real run.
3. **Build the manifest.** `run_experiment_a.py` assembles
   `experiment_a_output/manifest_experiment_a.json`: per target, the two ranking
   CSV paths, `labels.csv`, §6.1 gate evidence pulled from the frozen artifacts
   (top-scored redock RMSD from `step0_redock/validation_report.json`; coverage =
   `reconstruction_success_count / discovered_compound_count` from
   `screen_out/run_manifest.json`; reference fingerprint size = distinct
   interaction types for REFLIG in `interactions.csv`), `reference_id: REFLIG`,
   and the frozen-dataset checksum pointer.
4. **Evaluate.** `evaluate_enrichment.py --manifest ... --experiment A
   --require-frozen-dataset --score-column fingerprint_similarity`
   (DD-189: `--score-column` has no default and must always be stated;
   `--ranking-id-column`/`--labels-id-column` default correctly to
   `compound_id`/`identifier` and normally need no override) computes
   BEDROC(α=20), EF@1%, EF@5%, ROC-AUC under **both** pessimistic and
   optimistic tie policies, applies the §6.1 gates, and contrasts `g0 -> g1`.

## Metrics & decision rule (spec §1, §4, §0.4)

- Primary endpoint: **BEDROC(α=20)**, one value per (target, arm).
- Secondaries (every arm, every target): EF@1%, EF@5%, ROC-AUC.
- Tie policy: **pessimistic is the headline**; optimistic is the mandatory
  sensitivity bracket (spec §4). g0 (binary similarity) ties heavily; g1
  (geometry-weighted) is continuous and breaks those ties by construction — so a
  naïve g0→g1 improvement could be a granularity artefact, not Geometry working.
- **Decision rule (mechanical, spec §4):** if the sign of the median `g0 -> g1`
  delta is **not** the same under both tie policies, the result is reported as
  *"not separable from tie-breaking"* and does **not** support enabling Geometry,
  regardless of the pessimistic number's magnitude.
- **Experiment A gates Geometry's place in Experiment B** (spec §0.4): a robust
  benefit surviving the bracket → uncomment `geometry:` in
  `configs/experiment_b/dock2md_production.yaml`; otherwise leave it commented
  out. A negative A does **not** block B — B still runs, with Geometry off. The
  0.40/0.60 production weights are frozen and untouched regardless of A's outcome.

## Running it (authorization required)

```bash
# 1) Dry-run (default): discovers inputs, substitutes configs, prints the exact
#    commands + assembled manifest. Executes NEITHER rank NOR evaluate.
python benchmark/run_experiment_a.py

# 2) Authorized run — owner go-ahead required to start Experiment A:
python benchmark/run_experiment_a.py --run-rank --evaluate
```

`--run-rank` executes `dock2md rank` for both arms (re-ranking the one frozen
dataset — allowed; it does not dock or modify the frozen data). `--evaluate`
invokes `evaluate_enrichment.py` and is the enrichment analysis — owner
authorization required, and it must not be run before the ranking CSVs exist.

## What is deliberately NOT done here

- No docking, no PLIP, no re-dock.
- No change to the frozen dataset, the target set, or the g0/g1 configs' science.
- No change to the Experiment B production config.
- No significance claim: at N=3 the paired Wilcoxon cannot reach p<0.05
  (best achievable p = 0.25), so it is neither computed nor reported (spec §0.1).
  Experiment A reports descriptively: every per-target metric, every per-target
  delta, the median delta with a bootstrap 95% CI (10k resamples, fixed seed).
