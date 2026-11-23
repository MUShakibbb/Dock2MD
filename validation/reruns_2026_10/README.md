# Re-run scripts, 2026-10-25/26 (EV-BENCH-275, EV-BENCH-274)

The scripts that produced the numbers in `EV-BENCH-275` (and the before/after of `EV-BENCH-274`), committed so the
evidence does not rest on files outside the repository. They are one-off measurement scripts, not part of the package
and not run by CI. Several read archived run directories that exist only on the workstation (`experiments/`, on D:);
paths are absolute where the data is, and each script's docstring says what it needs.

| Script | What it measures | Needs |
|---|---|---|
| `mdp_default_equality.py` | Whether `md_standard`/`md_charmm` explicit protocol values give byte-identical `.mdp` files to the minimal-config defaults (the `md_basic` era), through the shipped generator | the repo only |
| `zn_his.py`, `zn_n1.py` | Zn first shell, sulfonamide N1/O1 and Glu106 over the five VAL-005 v1 runs | `experiments/VAL-005_1CIL/` |
| `val011_checks.py` | VAL-011: the 147-150 gap, amidinium-Asp189 distance, RMSD | the VAL-011 run workspace |
| `dd223_repro.sh`, `dd224_water_repro.sh` | Replay of the `trjconv` passes on real trajectories (DD-437): fails when the analysed group is not a prefix of the system | `experiments/` runs, `gmx` |
| `dd437_package_check.py` | The package's own `prepare_trajectory` on the same runs, under whichever source tree `PYTHONPATH` selects | `experiments/` runs, `gmx` |

`validation/systems/VAL-011_1OYT_FSN/derive_complex_prepared.py` (DD-438) lives with its system.

Run with `PYTHONNOUSERSITE=1 PYTHONPATH=<tree>/src`, and say which tree you measured.
