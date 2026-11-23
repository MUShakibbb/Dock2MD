# EV-BENCH-314 — Multi-Target Operational Validation of `dock2md export-dataset`

- **Worktree:** `/home/mushakibbb/Gromacs/wt-export-dataset-validation` (`git HEAD = 2c0baa45be31e3aacad8ea6402a80361711b1e9c`, dirty=False)
- **Imported package:** `/home/mushakibbb/Gromacs/wt-export-dataset-validation/src/dock2md/__init__.py`
- **Targets (21 paired DEKOIS Vina+GNINA):** `alr2, bcl2, cox2, er-beta, erbb2, gr, hiv1pr, hmgr, igf1r, itk, jnk2, mdm2, p38-alpha, parp-1, pde5, pnp, prkcq, pygl-out, rock-1, thrombin, vegfr1` (`ar` excluded: Vina-only)
- **Core exports:** `105/105` (`21` × [Vina pose-1, GNINA pose-1, GNINA→Vina schema, Vina multi-pose, Vina multi-pose→pose-1 schema])
- **Repeatability (SHA-256 byte-identity):** `42/42`
- **Custom `--label-id-column` equivalence (`alr2`, `cox2`, `thrombin`):** `3/3`
- **Cross-engine & pose-1 schema alignment:** `42/42` (`6` zero-padded missing schema cols across GNINA→Vina; `359` extra multi-pose features omitted and logged in `observed_outside_schema` across multi-pose→pose-1)
- **Cell-by-cell matrix audit:** `23,284,872` cells verified (`11,642,436` binary + `11,642,436` quality; 0 mismatches) across `166,523` matrix rows (`176,156` compound/pose rows, `1,443,401` interaction rows)
- **ML ingestion (`pandas` + `scikit-learn`):** `63/63` pose-1 bundles loaded cleanly with 0 NaNs/infs
- **Negative-control refusals:** `6/6` typed `ModelDatasetError` refusals with zero partial directories created

See `validation_summary.json` and `per_target_metrics.csv` for full machine-readable numbers.
