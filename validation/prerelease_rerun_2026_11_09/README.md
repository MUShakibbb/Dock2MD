# Pre-tag re-runs of 2026-11-09 (EV-BENCH-293)

Drivers (`run_*.sh`) and read-only comparison scripts (`*_compare*.py`, `*_bytes.py`, `*_conect.py`, `pdb_diff.py`,
`extract_probe.py`) behind EV-BENCH-293. Paths are absolute and are the ones used that day; edit them to rerun.
Outputs are on `D:/Research_works/Dock2MD/Claude/prerelease_rerun_2026-11-09/`.

- `run_prerelease.sh`: T4 (gated builds, `run_t4.py`), T1, T3, T8 arms 1 and 2, workstation environment (RDKit 2026.03.6).
- `run_t2.sh`, `run_t2_ci.sh`: Populations C and B under the workstation environment, then under the shipped one (`dock2md-ci`, RDKit 2025.09.5).
- `run_ci_rdkit.sh`: T1 and the T4 gated builds under RDKit 2025.09.5.
- `run_slow.sh`: the slow tier (`-m slow`) on the same tree.
- The comparison scripts read the frozen results of 2026-11-02 / 2026-11-08 and the new ones, and write nothing.
