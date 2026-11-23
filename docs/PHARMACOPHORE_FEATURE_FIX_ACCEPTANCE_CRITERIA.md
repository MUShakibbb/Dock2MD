# Pharmacophore feature correction (DD-420 + DD-422): plan and acceptance criteria

**Status: frozen before implementation.** Written 2026-10-22, after EV-BENCH-271 and before any line of the correction exists. The criteria below may be tightened by a dated addendum. They may not be loosened, and no addendum may be written after the implemented arm has been searched. The repository is private, so this is **pre-specified, not pre-registered**. Its commit is the timestamp.

**Direction.** On 2026-10-22 the owner preferred a combined run-time correction of both findings, as a separate, separately validated task. A wider radius (DD-420 option 3) stays as a benchmarked fallback and is not the target. Disabling hydrophobics (option 2) is not pursued. This document does not implement anything. The implementation is Lane 3: it changes a written schema and scientific behaviour.

## What is being fixed

`export-dataset --pharmacophore` (DD-385) writes two kinds of query point that Pharmit can never match on the molecule they came from:

- **Hydrophobic (DD-420).** PLIP's ligand-side point is one carbon atom. Pharmit perceives hydrophobic features as group centroids: SMARTS for rings, branched terminals and chain fragments, clustered at 2.0 Å (`pharmarec.cpp`, `hydrophobic[]`, `Pharma(5, …, 2.0)`). Two carbons of one group can also become two query points, and Pharmit matches each query point to a distinct feature.
- **Aromatic (DD-422).** PLIP accepts any sufficiently planar ring for π-stacking and π-cation. Pharmit's `Aromatic` needs aromatic atoms (`a1aaaaa1`, `a1aaaa1`).

EV-BENCH-271 measured both on 99 AChE compounds. On queries with a hydrophobic switched on, a compound's query finds its own pose 17% of the time. An oracle snap-and-merge to Pharmit's own centroids gives 82%. Aromatic points on non-aromatic rings explain 17 of the oracle's 22 remaining misses.

## Intended behaviour (what the implementation must do, not how)

1. **Hydrophobic groups at run time.** Where PLIP runs (`plip_runner.py`), the structure is available. For each hydrophobic contact, the run records which ligand hydrophobic group the contact atom belongs to, and that group's centroid, both perceived by Dock2MD's own code. The perception follows Pharmit's published hydrophobic patterns and 2.0 Å clustering, applied to the same structure PLIP read. It must not call Pharmit.
2. **Ring aromaticity at run time.** For each π-stacking contact, and each π-cation contact whose ring is on the ligand, the run records whether that ring's atoms are aromatic in the perception of the structure PLIP read.
3. **Schema.** Both go into the DD-361 coordinates sidecar as new columns, next to the existing point. Nothing existing is renamed or removed. The run's provenance records the perception's name and version.
4. **Export.** Where the new columns are present:
   - A hydrophobic point is placed at its group centroid.
   - Points of one compound in the same group become one point before cross-compound clustering.
   - A point on a non-aromatic ring is left out of the Pharmit query and counted, as halogen and metal points are. Mapping it to `Hydrophobic` instead is unmeasured; it may be reported as a secondary arm but is not the shipped behaviour.
5. **Old runs.** Where the new columns are absent (any run made before the change), the export behaves exactly as today. It says once that the pharmacophore uses the pre-correction representation, and the manifest and card record it. Nothing is silently re-derived. A resume that would mix sidecars with and without the columns is refused.
6. **Unchanged.** Interaction rows, fingerprints, feature matrices, `compounds.csv`, ranking and MD selection. The change is the pharmacophore's point positions, its point set, and the sidecar columns that carry them.
7. **Provenance and documentation.**
   - The card and USAGE say how each class's coordinates are derived.
   - The manifest names the representation (`pre-correction` or the new version).
   - A DD entry records the decision.
   - Pharmit's SMARTS are reused under its BSD-3 option with attribution. Pharmit is dual BSD-3/GPL-2; Dock2MD is MIT. The licence is checked in the implementing PR before merge.

## Acceptance criteria (gating; all must hold)

The evaluation reuses EV-BENCH-271's design:

- the same 120 identifiers, workflow, `docking.seed` 20261021 and Pharmit build `49d2c0a`;
- single-compound queries (`min_support` 1.0, `max_enabled` 5);
- a Pharmit database of all included poses.

Pharmit is the search engine and a diagnostic only. The implemented arm uses Dock2MD's outputs alone. Two runs are compared: **R**, `origin/main` at implementation time without the change, and **I**, the implementing branch. Both are fresh, uninterrupted, into new directories. EV-BENCH-271's files are read, never modified. **G3 to G6 are computed on EV-BENCH-271's 99 included identifiers with its loader, so the database and population are fixed in advance.** The improved loader below gives a second, reported population.

- **G0 Reproduction.** R's `interactions.csv` holds the same rows as EV-BENCH-271's, compared as sorted row sets: with 8 workers, rows are written in completion order. R's `ok` summary rows match EV-BENCH-271's the same way. R's shipped-arm endpoints, computed with EV-BENCH-271's `analyse.py` loader and inclusion, equal EV-BENCH-271's A0 exactly. If G0 fails, stop and report: the baseline has moved.
- **G1 No collateral change.** I's `interactions.csv`, summary, `compounds.csv` and feature matrices hold the same rows as R's, compared as sorted row sets. Only the sidecar's new columns and the pharmacophore outputs may differ.
- **G2 Named control.** CHEMBL2007996 is run through I with EV-BENCH-270 round 2's workflow and seed. Its single-compound query, built from I's own sidecar, retrieves its own docked pose from a database of that pose plus round 2's 50 conformers. The number of conformers retrieved is reported.
- **G3 Hydrophobic subset.** On the 78 identifiers where EV-BENCH-271's A0 switched on a hydrophobic, I's own-pose retrieval is **≥ 0.65** of searchable queries, and searchable is **≥ 0.95**. The threshold 0.65 is A0 plus 75% of the oracle's gain: 0.167 + 0.75 × (0.816 − 0.167).
- **G4 Aromatic.**
  - No Aromatic point in any of I's queries lies within 0.25 Å of the centroid of a ring that RDKit, on the loaded pose, does not perceive as aromatic.
  - On the 21 identifiers without a hydrophobic in A0, I's own-pose retrieval is **≥ 0.85**. EV-BENCH-271 attributes 7 of the 8 misses there to DD-422.
- **G5 Overall.** I's own-pose retrieval over all searchable included queries is **≥ 0.80**, with searchable **≥ 0.95**. That is above the hydrophobic-only oracle's 0.773, so G5 cannot pass on the hydrophobic correction alone.
- **G6 Specificity.** Mean other compounds returned per searchable query on the 78-subset is **≤ 5.0**. That is no worse than the loosest export-only arm measured (radius 2.0 Å, 4.83); A0 is 1.15 and the oracle 9.11. The mean is used because A0's median is 0, which made EV-BENCH-271's median rule degenerate. Reported alongside, not gating: median, 90th percentile, and the fraction of other hits sharing the query's Murcko scaffold.
- **G7 Held-out population.** G3 to G6 also hold on a second, disjoint draw of 120 from DD-370's `selection.csv`: seed 20261023, excluding EV-BENCH-271's 120. That draw's subsets are defined by its own R shipped-arm queries. It guards against a correction tuned to the first 99.
- **G8 Unit tests in CI**, none needing Pharmit or a docking engine:
  - CHEMBL2007996's complex gives hydrophobic group centroids within 0.25 Å of the Pharmit-perceived centroids, stored as a fixture JSON from `pharmit --cmd pharma`;
  - a tacrine-like complex records its saturated ring as non-aromatic, and the export leaves that point out and counts it;
  - an old sidecar (no new columns) gives an export byte-identical to today's apart from the representation note;
  - a mixed-schema resume is refused;
  - fingerprints are unchanged.

## Reported, not gating

- **Exclusions.** EV-BENCH-271 excluded 16 poses that its analysis loader could not read: Open Babel PDBQT to SDF, then template bond orders. 11 of them were nitrogen valence errors. Before any search, the analysis loader is improved where possible, for example by reading the kept complex the run wrote. Every exclusion in R and I is then reported by reason. The loader is analysis tooling and is fixed and checksummed before I is searched. G3 to G6 are recomputed on that larger population and reported, not gated. G7's held-out draw uses the improved loader from the start.
- **PositiveIon.** 16 of 17 PositiveIon points have no Pharmit counterpart. Their cause is investigated and reported.
- **Acceptor misses.** The two H-bond acceptor misses are investigated and reported.
- Each is filed as its own DD or DN if a cause is found. Neither is fixed under this plan.
- **Arm split.** I_H (hydrophobic correction only) and I_A (aromatic only) are derived from I's sidecar by the analysis script, to attribute the gain.

## Order of events

1. This document is committed.
2. The correction and its G8 tests are implemented in a Lane 3 PR with a DD entry. CI runs the full suite.
3. The analysis script (G0–G7 computation, the improved loader, the held-out draw) is written. Its sha256 goes in a dated addendum here, committed **before** R or I is searched.
4. R and I run. Results are recorded as an EV-BENCH entry against these criteria, pass or fail.
5. **Merging the correction is the owner's decision.** If any gating criterion fails, the correction is not shipped: the EV entry records the failure, and the owner chooses between DD-420 option 3 (the benchmarked fallback) and a further iteration under a new addendum.

**Related:** DD-420, DD-422, DD-385, DD-361, EV-BENCH-270, EV-BENCH-271.

## Addendum 1 (2026-10-22, before any implementation): denominators, frozen memberships, leakage

This addendum tightens; it loosens nothing. It answers review points on eligibility and leakage.

### Frozen memberships

These files are in `/mnt/d/Research_works/Dock2MD/Claude/experiments/pharm_fix_heldout_2026-10-22/`, outside version control. Each is identified by its sha256.

- `ev271_included_hydrophobic_on.txt` (78 identifiers, `2f55886e…71c8`) and `ev271_included_no_hydrophobic.txt` (21, `75865bbd…f2ab`) are EV-BENCH-271's included compounds, split by whether its A0 query switched on a hydrophobic. They are the G3, G4 and G5 populations for the first draw.
- `heldout_drawn.txt` (120 identifiers, `c45f0c6f…7f92`) is the G7 draw. It was produced by `draw.py` (`900b1a11…b825`) with EV-BENCH-271's procedure: `sorted(random.Random(seed).sample(sorted_ids, 120))` over DD-370's `selection.csv`, here with seed 20261023, over the 290 identifiers not in the first draw. The script first checks that the first draw reproduces exactly. Membership was fixed on 2026-10-22, before any line of the correction existed.

### Denominators

These replace any looser reading of G3 to G6.

- **Own-pose retrieval** for a subset is the number of subset members whose query retrieves their own pose, divided by **all members of the subset**. A query with fewer than three switched-on points counts as not retrieved, and so does a member whose query cannot be built. So a change that makes queries unsearchable cannot raise the rate.
- **Searchable fraction** has the same denominator. It stays a separate gate (≥ 0.95).
- **Other compounds returned** is averaged over the subset's searchable queries only, since an unsearchable query returns nothing. That cannot flatter the mean beyond the 5% the searchable gate allows.
- **Exclusions do not move between R and I.** The first draw's populations are the frozen files above. A compound in them that fails or loses its pose in I's run counts as not retrieved and unsearchable. It is not dropped. G1 makes such a change a failure anyway.
- **Held-out draw.** The included set is fixed from R's run and the improved loader, written to a file with its sha256 in a dated addendum, before I is searched. Its subsets are fixed from R's shipped queries in the same addendum.

### Leakage

- The held-out identifiers are not docked, analysed or inspected during development.
- The held-out runs (R and I) start only after the implementing PR's commit is fixed and recorded, by sha, in a dated addendum.
- Any change to the implementation after held-out results have been seen voids G7. It needs a new held-out draw, from identifiers outside both draws, under a new addendum.
- The first draw's 99 may be used during development, since its results are already published in EV-BENCH-271. G3 to G6 on it are therefore development-set results. **G7 is the only independent test.**

### Baseline

G0 already requires R to reproduce EV-BENCH-271's A0 under EV-BENCH-271's `analyse.py` (sha256 `1ab1f7a2…7bca`), loader and inclusion. Each endpoint is reported for R and I side by side, by subset and overall, on both draws:

- own-pose retrieval;
- searchable fraction;
- mean, median and 90th percentile of other compounds returned, and the share of them sharing a Murcko scaffold with the query;
- aromatic-point correctness (G4's check);
- every exclusion by reason;
- G1's row-set comparison.

## Addendum 2 (2026-10-22, before any implementation): what the held-out draw does and does not represent

This addendum tightens reporting; it changes no threshold.

**Composition.** From membership alone, with no docking and no search (`composition.py` in the held-out folder):

- DD-370's selection: 410 identifiers, 205 actives and 205 drawn inactives.
- The first draw: 55 actives and 65 inactives.
- The held-out draw: 63 actives and 57 inactives.

**Scope.**

- Both draws come from one target (AChE, 4EY7) and one curated selection (DD-370's ChEMBL actives and drawn inactives).
- A frozen held-out set protects against tuning on its results. It does not show that the correction generalises beyond that selection, to other targets or to other chemistry. Results are reported with that limit stated.
- Neither a pass nor a fail on G7 is a claim about other targets.

**Reported with the results.** For each draw:

- the selection procedure (above and in Addendum 1);
- every exclusion by reason;
- the actives/inactives split of the included set;
- the number of distinct Murcko scaffolds, and how many of the held-out draw's scaffolds also occur in the first draw. Shared scaffolds make the held-out test independent in membership but not fully independent in chemistry;
- the rotatable-bond distribution, since EV-BENCH-270's flexible compounds behaved differently.

**Stop rule, restated.** If any gating criterion fails on either draw, the correction is not shipped, and nothing is tuned against the held-out results. A further iteration needs a new addendum and a new held-out draw (Addendum 1).

## Addendum 3 (2026-10-22, before any R or I run or search): implementation and analysis fixed

This addendum records what is evaluated and how, before any evaluation run or search. It changes no criterion.

**Sources.**

- **I** is DD-424's commit `945c3a0` on `feat/dd424-pharmacophore-feature-correction`, run from a detached worktree at that commit (`dd424-eval-I`).
- **R** is `origin/main` `b1e1483`, the merge of #441, run from a detached worktree (`dd424-eval-R`). Its `src/` and `benchmark/` equal those of the tree EV-BENCH-271's analysis was re-run on.
- The held-out runs use these same two commits. **Any change to I after held-out results are seen voids G7** (Addendum 1).

**Scripts and inputs.** These are in `/mnt/d/Research_works/Dock2MD/Claude/experiments/pharm_fix_eval_2026-10-22/`, sha256 below:

- `scripts/setup.py` `e38aab27…e6e1e`. It writes one workflow per arm. Each is EV-BENCH-271's workflow with the paths changed and `keep_complexes: true` added, which the improved loader needs and docking does not use. It also copies the held-out draw's records from DD-370 exactly as EV-BENCH-271's setup did; the concatenated records hash to `f50a9b98…c1a0`.
- Workflows:
  - `R_d1` `c36d5ede…3dc4`;
  - `I_d1` `cd28bd55…7818`;
  - `R_d2` `b0c379b6…09baf`;
  - `I_d2` `107c947a…7818`;
  - `I_ctl` `b01145ee…bf`.
- `scripts/run_arms.sh` `1a232ada…8059` runs and exports each arm with its own source and records the commit. It does no search.
- `scripts/evaluate.py` `5177d588…434`. It builds the single-compound queries with the arm's own package code, loads poses (`ev271` or `improved` loader), builds the database of included poses, searches, and writes per-compound rows. For I it also writes the attribution arms H_only and A_only, which are reported, not gated.
- `scripts/gates.py` `b90aebe3…679` applies G0, G1 and G3–G6 with Addendum 1's denominators and the frozen thresholds, and writes the reporting tables.
- `scripts/control_g2.py` `ca25d3c0…e1e` covers G2.
- `scripts/subsets_from_R.py` `711911ba…712` fixes a draw's subsets from R's shipped queries.

**Dry run, on already-published data only.** `evaluate.py` and `gates.py` were run on EV-BENCH-271's own files with the shipped code and the `ev271` loader. They reproduce EV-BENCH-271's A0 per compound: 13/78, 13/21, 26/99, with means of other compounds 1.154 and 0.143. G0's per-compound check passes on it. No DD-424 output, and nothing of the held-out draw, was searched.

**Order.**

1. Run `R_d1`, `I_d1`, `I_ctl`, `R_d2`, `I_d2`, in that order.
2. Evaluate the first draw with the `ev271` loader (gating, with `--g0`), then with the `improved` loader (reported).
3. Run G2.
4. Evaluate `R_d2` with the `improved` loader, and fix its included set and subsets with `subsets_from_R.py`. Commit Addendum 4 with their sha256.
5. Only then evaluate `I_d2` and run `gates.py` for G7.

**Addendum 3, correction (2026-10-22, still before any run or search).** Three of the abbreviated checksums above were mis-copied: `setup.py`, `R_d1` and `I_d1`. The full sha256 values below are authoritative. The files are unchanged; only their transcription was wrong.

```
e38aab27ab49f5ddd8cef2ef4a20655934554a636f82b64841dd9a5e309313e1  scripts/setup.py
1a232ada2e904090e119477fb6deb15eb859cc334521634fd85ea61913538059  scripts/run_arms.sh
5177d5881bc32fbd71f8d9d94337763977156f3746f7248c474e43b56e6c3434  scripts/evaluate.py
b90aebe375b04345f350393c51a965b8948d8aacc1cce45dea7aa73605d84679  scripts/gates.py
ca25d3c045c98f3dc0ba49443b9c50527c2d57a21dd92782434bc56c96ee6e1e  scripts/control_g2.py
711911ba17e6e985cddc8031507e01d47bc5f858de131c361f6f8476436d8712  scripts/subsets_from_R.py
c36d5eded1e0568adcdf38db3897c3acae4ed20aeb08453ffce5e503d9ebd8cd  R_d1/workflow.yaml
cd28bd55fd6f6b9b64126dcf0eea7c80a1f2f958181e7589830f5cee2b333dc4  I_d1/workflow.yaml
b0c379b6bce5e9603cecc106ab3f90645721f3e9cfe7a135fd528840e2c09baf  R_d2/workflow.yaml
107c947ab0fd49845b5d5a2ffd5688fe97069e6f11f0c648d6d3a663626c7818  I_d2/workflow.yaml
b01145ee23e853a205e1d3fca4d1d678892880384db97f34b61ebf155f1c09bf  I_ctl/workflow.yaml
f50a9b989666d086b6f49d470dd999b2b45997c0158a5993486b47ab1316c1a0  ligands_d2/*.sdf, concatenated in sorted path order
```

## Addendum 4 (2026-10-22, after the first draw's result): the stop rule applied; deviations recorded

This addendum records what happened. It changes no criterion and no threshold. The result is `EV-BENCH-272`.

**What ran as frozen.** All five arms ran on the recorded commits, and every `run` exited 0. CI on #443 passed first. `export-dataset` exited 0 for `R_d1`, `I_ctl` and `R_d2`. **For `I_d1` it exited 1**: "No pharmacophore feature is shared by at least 50% of the 115 compound(s)". It wrote no `export/` directory. This document did not anticipate an export refusal. G1 compares I's `compounds.csv` and feature matrices with R's, and none exist, so **G1 fails on the letter**. Under the stop rule, the correction is not shipped.

**Deviations.** None changes a criterion; all are labelled diagnostic, not gating.

1. `I_d1`'s run was re-exported by I's own source with `--pharmacophore-min-support 0.05` into `diagnostic_I_d1_min_support_0.05/`, which links to `I_d1/output`. `I_d1/` itself is untouched. The single-compound queries that G3–G6 use do not depend on the whole-set query's support threshold. That export's `compounds.csv` and feature matrices equal R's (G1's file comparison passes on them).
2. The frozen `evaluate.py` and `gates.py` were run on that directory, first with the `ev271` loader (with `--g0`), then with the `improved` loader, which is reported only under Addendum 1. The scripts that did this are `scripts/diag_after_i_d1_refusal.sh` and `scripts/diag_improved_d1.sh`.
3. A post-hoc check, `scripts/diag_ring_swap.py`, was written after G4's violations were seen. It found that the `ev271` loader puts tacrine's aromatic bonds on the saturated ring. That defect is in the analysis tool, not in DD-424, and is filed as DD-425.

**What was not done.** The order's step 4 (fix `R_d2`'s subsets) and step 5 (search `I_d2`) were not carried out. The first draw had already failed G6, which is a real failure under either loader, so searching the held-out draw could not change the outcome. **The held-out draw has not been searched by I.** `I_d2`'s docking run was left to finish. Its export ran and refused, as on the first draw (116 compounds), so nothing of it was searched. *Corrected 2026-10-23: this first said "not exported".* That refusal is a held-out result that has been seen, so by Addendum 1 ("any change to I after held-out results are seen voids G7") this draw cannot serve for a changed I: an iteration needs a new addendum and a new held-out draw.

**Checksums** (in `/mnt/d/Research_works/Dock2MD/Claude/experiments/pharm_fix_eval_2026-10-22/`). The five frozen scripts were re-verified against Addendum 3 after the diagnostics ran.

```
40e5d6bd53cc1a5801633be0209c39579c28f382be886f82f4f5d30d505f3832  scripts/diag_after_i_d1_refusal.sh
ce990c21ad39c05e6d0a62f6cac25c775ce4b8ff9cc3a81eecf9cc934bb00369  scripts/diag_improved_d1.sh
62563c6afbe9a2b8ccb02f3fd98d5db4b4e9c8ae1ef1f0505fb7d3c32279249e  scripts/diag_ring_swap.py
a5265245fceb76562483056c31041ed7f289675b871c8477bd9b14c0050f0046  I_d1/export.log
03d6961eb2aa53dfbc99a6441213c290f2eb428aaa947f7f8b671905f132122d  diagnostic_I_d1_min_support_0.05/gates_d1_ev271_DIAGNOSTIC.json
f7e1f39d3912e8b3b26a1799d2a047207e8e7c6118b4938aae34d60159e3fbe9  diagnostic_I_d1_min_support_0.05/gates_d1_improved_DIAGNOSTIC.json
3ce2e5c61d88468fc6e86c434529b4db3348a536a5674cd7dc9ffc8ee8c57a99  diagnostic_I_d1_min_support_0.05/d1_improved_subsets_hydrophobic_on.txt
7c7529a6b3f79d7ef1dbc96ba90e1750d522dc6d924556c6227cfcf901afd70f  diagnostic_I_d1_min_support_0.05/d1_improved_subsets_no_hydrophobic.txt
f6f49c2420c4bd9740b65160a419b8f7a6ff6366ea0360382795aae3f245d141  I_ctl/g2.json
```
