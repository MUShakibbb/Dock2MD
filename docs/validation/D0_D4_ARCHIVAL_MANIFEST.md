# D0-D4 Validation Archival Manifest

**Purpose.** Records exactly where every artifact behind
`docs/validation/D0_D4_VALIDATION_SYNTHESIS.md` (synthesis commit
`5f37ce6`) now permanently lives, with checksums, so the chain
`GitHub DDs -> synthesis -> analysis scripts -> frozen ranking outputs ->
checksums -> permanent archive` is traceable without relying on any
ephemeral session storage. This document performs no new analysis and
reruns nothing — it is a record of a copy-and-checksum operation only.

## A + B. Ranking outputs and analysis reports — archived, checksummed

**Permanent location**:
`D:\Research_works\Dock2MD\Publication\Important\D0_D4_validation_archive\`
(`/mnt/d/Research_works/Dock2MD/Publication/Important/D0_D4_validation_archive/`
from this WSL environment).

| Category | Count | Archive subpath |
|---|---|---|
| Final ranking CSVs (all 5 arms, all targets) | 104 | `rankings/` |
| Analysis reports (D0-D3 contrasts, D4 contrast, D2-vs-D1 descriptive) | 3 | `reports/` |

**Checksums**:
- `checksums/D0_D4_archive_sha256_manifest.txt` — a fresh SHA-256 over
  every one of the 107 archived files (104 rankings + 3 reports),
  generated at the archive location.
- `checksums/original_D0_D3_rankings_checksums.sha256` — the pre-existing
  checksum file from the original D0-D3 run, preserved as-is; it covers
  only the original 84 D0-D3 rankings (not the 20 D4 rankings added
  later), which is why the fresh manifest above was generated to cover
  all 107 files rather than relying on it alone.

**Integrity verification performed**: the SHA-256 hash set of the 107
files at their original (ephemeral) session-scratch location was compared
against the hash set of the 107 files at the new permanent archive
location. **Result: identical, 107/107.** The copy is byte-exact; nothing
was altered in transit.

**Role in D0-D4 validation**: these are the exact `final_ranking.csv`
files (`rank_engine.RankEngine`/`dock2md rank` output) and the exact
`evaluate_enrichment_reference.evaluate_target()`-derived JSON reports
that every number in `D0_D4_VALIDATION_SYNTHESIS.md` and in DD-197/DD-198
was read from. No originating git commit applies to these — they are
real, frozen data artifacts, not repository source, and were never
intended to be version-controlled (matching this project's own
`AGENTS.md` convention of routing heavy MD/docking output to the D:
drive rather than git).

## C. Analysis/orchestrator scripts — preserved in the repository

Copied to `benchmark/validation_d/` (this commit), the established
location for this class of orchestrator script (alongside the existing,
already-committed `benchmark/run_experiment_a.py` and
`benchmark/evaluate_enrichment.py`, which `run_validation_d.py` itself
extends per its own docstring):

| File | SHA-256 (as committed) | Role |
|---|---|---|
| `run_validation_d.py` | `f675ecc03fa72e978b848ca046bd4a263f8acfa0d07c5fe55453dd22957a52a8` | D0-D3 execution orchestrator (DD-197): config instantiation, real `dock2md rank` invocation, permutation test + Bonferroni, produced the 84 D0-D3 rankings and `validation_d_report.json`. |
| `run_d4_rank.py` | `5de5a8865ffcd2f77034e71803e2b896787daa15f7d7206d13e9b00cb4bce029` | Real D4 ranking execution (DD-198): builds `CuratedSite`/`RankingSpec` directly and drives `RankEngine` for all 20 defensible targets, produced the 20 D4 rankings. |
| `run_d4_analysis.py` | `035b771ab514465a68422dbc8f0baeb92d6c87734f7bdee216d8b0a31a036885` | D1-vs-D4 pre-registered statistical analysis (DD-198): produced `d4_report.json`. |
| `run_d2_d1_descriptive.py` | `4a2fbb269f83a177071829e1907be1f273d70823996976cb92fee57aa00a9268` | D2-vs-D1 exploratory/descriptive analysis (synthesis Section 2, never pre-registered): produced `d2_d1_descriptive_report.json`. |
| `build_curated_sites.py` | `aeb4aea1fb5c5f0c6a1679256b4a3c8bce6f443c9eb3c094347465881eceb828` | Resolved exact `{chain}:{resname}{resnum}` residue keys for D4's curated sites from real interactions.csv/receptor coordinates (Part 1/1a/1b/1d of the D4 design), feeding `run_d4_rank.py`. |

**Not archived, and why — disclosed rather than silently omitted**: two
other scripts existed alongside these at execution time
(`evaluate_enrichment_reference.py`, `run_experiment_a_reference.py`) and
were checked byte-for-byte (`md5sum`) against the already-committed
`benchmark/evaluate_enrichment.py` and `benchmark/run_experiment_a.py` —
**both are exact duplicates**, confirmed identical, so they are not
re-archived; `run_validation_d.py`'s own import of
`evaluate_enrichment_reference.py` (relative to its own directory) should
be understood as importing `../evaluate_enrichment.py`'s real functions,
the file it was always a copy of. Two further dependencies used only for
`run_validation_d.py --synthetic-test` (`build_synthetic_fixture.py`) and
an intermediate cache (`curated_sites_resolved.json`, `run_d4_rank.py`'s
resolved-residue-key cache, itself derived from `build_curated_sites.py`
and reproducible by rerunning it) were not archived — they are
regenerable/test-only, not required to understand or verify the real
results. **As archived here, these five scripts are a provenance record
of what was run and how, not a guaranteed-turnkey-executable package**;
reconstructing a working environment would additionally need the two
duplicate files restored to the same relative directory (trivial — they
are the existing `benchmark/` files) and, for `run_d4_rank.py`, a fresh
`curated_sites_resolved.json` regenerated by `build_curated_sites.py`.

## Summary chain

```
docs/DESIGN_DECISIONS.md (DD-195/196/197/198)
        |
docs/validation/D0_D4_VALIDATION_SYNTHESIS.md  (commit 5f37ce6)
        |
benchmark/validation_d/*.py  (this commit -- 5 scripts, checksummed above)
        |
D:\...\Publication\Important\D0_D4_validation_archive\
    rankings/    (104 files)   reports/  (3 files)
    checksums/D0_D4_archive_sha256_manifest.txt  (107 entries, verified against source)
```

Nothing was rerun to produce this manifest. No frozen ranking output, no
DD, and no synthesis document was modified in producing it.
