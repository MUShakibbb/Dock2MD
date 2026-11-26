# Dock2MD Design Decisions — part 9 of 9

Contains entries from `DD-508` onward in ledger order. **This is the open part:**
new entries are appended here, so it states no entry count and no last entry. A
count in this line changed in every concurrent DD pull request and conflicted in
every one. `tests/unit/test_dd_status_headings.py` still pins the first entry.
When this part nears GitHub's render limit, start part 10 and give this part the
closed-range form its siblings use (`Contains **N entries**, `DD-508` through
`DD-x``), in the same change.

Part numbering is **sequential, not numeric**. The ledger is not in DD-number
order — it has 13 inversions (DD-069 sits after DD-158, DD-241 before DD-226,
and so on) — so a filename asserting a numeric range such as `_139-177` would be
a lie: part 4 contains DD-069. Each part therefore states its real first and
last entry here and in the index.

Index and reading instructions: [`docs/DESIGN_DECISIONS.md`](../DESIGN_DECISIONS.md).

```bash
grep -n '^## DD-<n>' docs/decisions/*.md   # locate one entry
```

---

## DD-508 — [IMPLEMENTED] Fix `ranking.py` missing-`metrics` tuple unpack crash and `md_batch_orchestrator.py` `analysis/` CSV path mismatch

**Date:** 2026-11-27
**Status:** Implemented (`fix/dd508-ranking-and-batch-combined`)
**Lane:** Lane 2 (workflow config loader, MD batch comparative analysis reader, stale docstring cleanup; zero frozen MD Protocol v1 or execution-infrastructure files touched)

### Finding

Full-codebase pre-release audit of `v0.5.0` (`e65dea3`) surfaced two live defects:
1. **Unhandled `ValueError` in `workflow_config/ranking.py`:** When a workflow `ranking:` block declared a new-vocabulary sibling key (`important_residues`, `binding_site`, or `reference_compound`) without a mapping-form `metrics:` block (or with `metrics: null` / non-dict), `_detect_ranking_vocabulary` selected `"new"`, `_normalize_dd178_ranking` returned a 2-tuple `(ranking, ())` at line 245, and `_build_ranking` unpacked 3 values at line 546 (`ranking, disabled_metrics, geometry`), raising `DOCK2MD_OUTCOME: unexpected_error ValueError` instead of a typed `WorkflowConfigError`. Even after fixing arity, `_check_metric_count(strategy, tuple(ranking["metrics"]), ...)` at line 551 would raise `KeyError`/`TypeError`, and an empty `metrics: {}` erroneously hit the `"Every ranking metric is switched off"` error with an empty list `()`.
2. **`md batch` `combined/` comparative plots could not locate real `md run` CSV outputs:** `md_batch_orchestrator.py` (`_read_time_column`, `_read_residue_series`, `_write_combined_analysis`) looked for `<item_dir>/rmsd.csv`, `radius_of_gyration.csv`, `sasa.csv`, and `rmsf.csv` at the item root, whereas `md_run_orchestrator.py` passes `replica_spec.workspace / "analysis"` to `AnalysisEngine.run` — placing real CSVs at `<item_dir>/analysis/*.csv` (single-replica) or `<item_dir>/replica_NN/analysis/*.csv` (multi-replica). Unit tests masked this by writing CSVs directly to `item_dir`, causing real `multiple_ligands` batches to print `"no comparable scientific result"` and skip writing `combined/`.
3. **Stale docstring:** `requirement_expression.py`'s module docstring still claimed it was `"NOT yet wired"` despite production `complex_requirements` wiring in `workflow_config/loader.py`.

### Decision

1. **`workflow_config/ranking.py`:** Return the consistent 3-tuple `(ranking, (), GEOMETRY_OFF)` in `_normalize_dd178_ranking` when `raw_metrics` is not a `dict` (updating its return annotation/docstring), refuse empty `metrics: {}` (`not disabled`) with `"ranking.metrics (nested-mapping form) must be a non-empty mapping."`, and assert `isinstance(ranking.get("metrics"), dict)` in `_build_ranking` before `_check_metric_count` so missing/non-mapping `metrics:` raises typed `WorkflowConfigError` while keeping the `disabled_metrics` error path intact when all declared metrics are switched off (`enabled: false`).
2. **`md_batch_orchestrator.py`:** Add `_resolve_csv_path` (preferring `<dir>/analysis/<filename>` and falling back to flat `<dir>/<filename>` for backwards compatibility) and `_resolve_analysis_dirs` (resolving canonical `<item>/analysis/`, falling back to flat CSVs if `analysis/` is empty, and resolving multi-replica `<item>/replica_NN/analysis/` with `NN >= 01` as separate labelled curves `f"{label} (replica_NN)"` without pooling while printing an explicit skip note if any `replica_NN/` lacks `analysis/`), keeping canonical color/linestyle assignment fixed across all combined plots and preserving `_detect_same_receptor` RMSF gating.
3. **Docstring:** Update `requirement_expression.py` docstring to reflect production `complex_requirements` wiring.

### Evidence

- New regression suite `tests/unit/test_dd508_ranking_and_batch_combined.py` (`13` tests covering missing/non-dict/empty `metrics:`, `validate-config` CLI `exit 1` with `DOCK2MD_OUTCOME: reported_failure exit_code=1` and zero `unexpected_error`, all-disabled metrics preservation, canonical `<item>/analysis/` CSV resolution, multi-replica curve preservation, skip-note on partial replica missing `analysis/`, empty `analysis/` flat fallback, canonical-over-flat preference, and different-receptor RMSF gating).
- Verified directly on the existing real integration workspace `/home/mushakibbb/Gromacs/md_batch_integration_test/batch_workspace/item_01/analysis/` (`rmsd.csv`, `radius_of_gyration.csv`, `rmsf.csv` all resolved).
- Full branch non-slow test suite (`pytest -m "not slow" -n 4 --dist worksteal tests/`, `PYTHONPATH=$PWD/src PYTHONNOUSERSITE=1`, `dock2md` env on `PATH`, base `origin/main @ 89c9525d`): **`7,877 passed, 29 skipped, 0 failed`** (`239.49 s`; `2` `requires_gromacs` skips without `/usr/local/gromacs/bin` on `PATH` + `27` baseline skips).
- Independent read-only adversarial diff review (`Claude Opus 5.5 (High)`, `0` Blocking, `2` Medium, `5` Low — all resolved above: removed public-only `PAPER_REPRODUCIBILITY.md`, added empty `metrics: {}` guard, added partial-replica skip note, tightened `_REPLICA_DIR_RE`, added empty-`analysis/` flat fallback, and aligned evidence wording). Related: DD-178, DD-183, DD-507.
