# DD-409 · Pharmit feasibility (the Pharmit-build part of the entry's validation item 4)

DD-409 fixes that the matcher is Pharmit, **built and run locally**, and that if it cannot be built
or run, a re-implementation is a different test and the entry must be amended first. This directory
records whether it can be built here. It does not run the test.

**Status, 2026-10-21: the build works, and a hand-made self-retrieval check passes. The DD-409
validation items are not done.**

| Shown | Not yet done |
|---|---|
| `dkoes/pharmit` builds and runs on Ubuntu 24.04 (WSL2) without root, from the commits pinned in `build_pharmit_local.sh` (the script checks each out and verifies it). | Self-retrieval on a **real** training active against 50 other compounds (DD-409 validation 1). |
| It reads a `pharmacophore.json` written by `src/dock2md/pharmacophore_query.py` (DD-385), builds a database with `pharmit --cmd dbcreate` and searches it with `--cmd dbsearch`. | The label-scrambled control (validation 2) and the data checks (3) on the real population. |
| On a synthetic example (one molecule; a 5-feature query taken from its own conformer 0 at `min_support` 1.0; a database of its 50 ETKDGv3 conformers plus 50 other molecules): 16 hit records, **14 of the 50 target conformers** (including conformer 0 at RMSD 0.001 Å, molecule id 0 in Pharmit's output) and 2 records of near-miss decoys, with RDKit 2025.09.5. A reviewer's re-run with RDKit 2026.03.6 gave 18 target conformers and 20 records and also passed: ETKDG conformers differ between RDKit versions even with the same seed. | The analysis script's synthetic-signal smoke test and the 25-fold run (validation 4). Nothing has been computed on the DD-370 population. |

**Disclosure.** Of the DD-370 population, only the existence and size of the export files were listed
and the SHA-256 of `compounds.csv` was computed (it begins `2cf2ac57`, as DD-409 records). No content
was read and no query was built from it. The smoke check uses no compound of that population; this
cannot be verified from the files alone.

## What the check does and does not tell you

- It is the easiest case: a query taken from the molecule's own conformer. It shows that Pharmit
  parses the file and finds the conformers that can be superposed on the query, not that the query
  will rank held-out actives.
- Specificity is only weakly tested. An earlier version of this check used 12 distinct, mostly tiny
  decoys, none of which hit; that said little, because they lack the features. The current decoys
  are 20 distinct SMILES, of which 8 are near-misses sharing some of the target's features, and **2
  near-miss records do satisfy the query**. That is expected (a longer-linker analogue has the same
  features) and is reported, not asserted either way.
- Pharmit treats each conformer as a separate molecule (100 conformations, 100 molecules). DD-409
  scores a compound by its lowest RMSD over its conformers; the analysis script does the grouping
  itself, by the `__c<k>` suffix of the conformer name, and the grouping is tested there. Pharmit's
  behaviour with conformers that share one name is not used.
- Only 14 of 50 target conformers satisfy the query. A compound with no conformer hit has no row in
  Pharmit's output, which is the "non-hits tied last" case. Whether 50 conformers cover real,
  flexible compounds is a property of the real run, not of this check.
- The build needed patches and flags (marked `DEVIATION` in `build_pharmit_local.sh`): static
  `cgicc`/`fcgi2`, Boost 1.84 with GCC 11 and `-std=gnu++14`, a BitMagic include shim, forced
  includes, and smina's `Boost_USE_STATIC_LIBS` line. **The script also deletes the conda env's
  `include/eigen3` and replaces it with a symlink to smina's bundled Eigen**; the env is private to
  this build. Pharmit's own source is not edited.
- The script is a consolidated record of steps that were run (the environment was built in two steps),
  **not run again as a single script**. The pins and the smina patch check were added after the build and
  are untested until someone does.

## Run the smoke check

```bash
PYTHONNOUSERSITE=1 PYTHONPATH=<checkout>/src python benchmark/pharmacophore_enrichment/pharmit_selfretrieval_smoke.py /tmp/selfret
```

It exits non-zero unless both Pharmit commands succeed, the query has an enabled feature, and at
least one target conformer is retrieved. The decoy hit count is printed, not asserted. The conformer
set depends on RDKit's ETKDG, so counts differ between RDKit versions (see above). DD-409 fixes the seed but
not the RDKit or Pharmit version, so the real run records both.

## Next (own PRs, in DD-409's order)

1. The analysis script and its tests, with the planted-signal smoke test committed **before the
   script reads any real point** (validation 4).
2. Then, and only then, the data checks and the self-retrieval on a real training active
   (validation 1 and 3), the label-scrambled control (2), the real run, and the `EV-BENCH` entry.

Related: DD-385, DD-409, DD-370, `EV-BENCH-265`.
