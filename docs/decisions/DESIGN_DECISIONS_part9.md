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

---

## DD-509 — [IMPLEMENTED] Cross-platform macOS (Apple Silicon) and native Windows CLI support, and migration to GitHub-hosted multi-OS CI

**Date:** 2026-11-30
**Status:** Implemented (`feat/macos-windows-support`, PR `#1` on `MUShakibbb/Dock2MD`; promotes `DN-023`)
**Lane:** Lane 2 + packaging/CI portability (`0` frozen MD Protocol v1 files, `0` frozen execution/resume/dispatch infrastructure files, and `0` Validation G freeze-manifest files modified)

### Context & Problem

Through `v0.5.0`, Dock2MD only verified Linux (`Ubuntu 24.04` native/WSL2) on a self-hosted runner (`tests.yml`), while `DN-023` (2026-10-03) recorded five macOS fast-suite failures (four `fork`-only multiprocessing tests + broken `pymol-open-source` `libGLEW` rpath) and left native Windows (`win-64`) unsupported. Expanding to Apple Silicon macOS and native Windows CLI while migrating CI to GitHub-hosted runners (`ubuntu-24.04`, `macos-15`, `windows-latest`) surfaced concrete software-environment defects without requiring any change to MD scientific behavior:
1. **Windows process management & console encoding:** `run_engine/termination.py` referenced Unix-only `signal.SIGKILL` and POSIX `ps`/`kill`; `md_progress.is_process_alive` relied on POSIX `os.kill(pid, 0)`; `cli/__init__.py` wrote UTF-8 glyphs to default Windows `cp1252` consoles; 18 non-frozen `subprocess.run(..., text=True)` call sites defaulted to locale encoding instead of `encoding="utf-8", errors="replace"`.
2. **Windows filesystem & checkout portability:** `writer.sanitize_identifier_for_filesystem` allowed Windows reserved device names (`CON`, `PRN`, `AUX`, `NUL`, `COM1`–`COM9`, `LPT1`–`LPT9`); `preparation_engine.py` directory symlinks failed without Windows Developer Mode; default Windows Git `core.autocrlf=true` corrupted LF bytes on SHA-256-pinned validation assets and pushed 3 ledger part files over GitHub's 512 KB render limit (`184` Windows CI failures); `validation/acquire_population_c.py:dump_manifest` hashed LF bytes while writing OS-native CRLF; `validation/archive_protocol_v1.py:_scan_run_dirs` emitted Windows backslashes instead of manifest POSIX relative paths.
3. **Upstream `win-64` packaging boundary & OpenMM lazy import:** `ambertools`, `acpype`, and `openmmforcefields` have no `win-64` conda-forge builds, whereas `openmm=8.5.2`, `parmed=4.3.1`, `openff-toolkit=0.18.1`, `rdkit=2025.09.5`, `plip=3.0.0`, `openbabel=3.1.1`, `pymol-open-source`, and `smina=2020.12.10` (separate env due to `libboost 1.82` vs RDKit's `1.86`) all install natively on `win-64` alongside official `vina_1.2.5_win.exe`. Top-level `from openmmforcefields.generators import SystemGenerator` in `openmm_backend.py` blocked importing OpenMM apo/simulation/resume on `win-64` (`22` Windows test failures/errors).
4. **Multiprocessing `spawn` & case-insensitive filesystems:** Both macOS (`darwin`) and Windows (`win32`) default to `spawn` (never `fork`) and case-insensitive filesystems (APFS / NTFS). Four fault-injection tests patched worker functions in the parent process or called `/bin/true`, and `test_dd404_model_dataset_template.py`'s synthetic `_docked_files` helper bypassed `assign_file_stems` on `["ABC", "abc"]`.

### Decision

1. **Zero frozen scientific/infrastructure files touched:** Keep `mdp_generator.py`, `*.mdp.j2`, `topology_merge.py`, `restraint_generation.py`, `validation/protocol_identity*.py`, `simulation_engine.py`, `execution_policy.py`, `md_resume.py`, `dispatch/*`, and all four SHA-256-pinned Validation G freeze files at `0` lines diff.
2. **Non-frozen cross-platform portability fixes:**
   - `run_engine/termination.py` & `md_progress.py`: add Win32 `ctypes.WinDLL("kernel32", use_last_error=True)` Toolhelp process-table inspection and `OpenProcess`/`GetExitCodeProcess` liveness checks, `_FORCE_KILL_SIGNAL = getattr(signal, "SIGKILL", signal.SIGTERM)`, and cycle-safe `descendant_pids`.
   - `writer.py`: append trailing `_` to Windows reserved device stems (`CON`, `PRN`, `AUX`, `NUL`, `COM1`–`9`, `LPT1`–`9`) uniformly across all OSes.
   - `cli/__init__.py` & `docking_runner.py` & 18 subprocess sites: reconfigure `win32` stdout/stderr with `errors="replace"`, emit Windows-appropriate executable permission hints (no `chmod +x`), and pass explicit `encoding="utf-8", errors="replace"` to all non-frozen `text=True` subprocess calls.
   - `cli/doctor.py`: add `_PLATFORM_HINT_OVERRIDES` / `_platform_hint()` for `win32` and `darwin` without altering `_CHECKS`/`_OPTIONAL_CHECKS`.
   - `preparation_engine.py`: use `symlink_to(..., target_is_directory=True)` with `win32` `shutil.copytree` fallback on `OSError`.
   - `openmm_backend.py`: lazy-import `openmmforcefields.generators.SystemGenerator` via `_import_system_generator()` inside `prepare()` and guard missing `charmm/charmm36.xml` in `prepare_charmm()` with actionable `DependencyMissingError` naming `openmmforcefields` and WSL2, enabling native Windows OpenMM apo preparation, simulation, and resume.
   - `validation/acquire_population_c.py` & `validation/archive_protocol_v1.py`: 1-line portability fixes (`newline="\n"` in `dump_manifest`; `.as_posix()` in `_scan_run_dirs`).
   - `.gitattributes`: enforce LF (`* text=auto eol=lf`, explicit scientific/JSON/YAML/CSV/Markdown/Python patterns; CRLF for `.bat`/`.cmd`/`.ps1`).
3. **Platform environments & GitHub-hosted CI:**
   - Keep `environment.yml` for Linux (`ubuntu-24.04`) and macOS Apple Silicon (`macos-15`, `osx-arm64`), keeping `pymol-open-source` under `pip:` (PyPI publishes working `cp312` wheels for both `manylinux_2_35_x86_64` and `macosx_12_0_arm64`, avoiding conda-forge's `linux-64` `qt-main`/`libpq` conflict with `rdkit=2025.09.5`).
   - Add `environment-windows.yml` for native `win-64` (preserving `DD-245`/`DD-280` conda-only `plip=3.0.0` + `openbabel=3.1.1` + conda-forge `pymol-open-source`, omitting only `ambertools`, `acpype`, and `openmmforcefields`).
   - Migrate `.github/workflows/tests.yml` to GitHub-hosted `ubuntu-24.04`; upgrade `.github/workflows/tests-macos.yml` to `macos-15` with four parallel jobs (`fast-and-docking`, `md-openmm-and-prep`, `md-gromacs-apo`, `md-gromacs-complex`) covering Stages 1–3 of `docs/MACOS_SUPPORT_PLAN.md`; add `.github/workflows/tests-windows.yml` on `windows-latest` covering `environment-windows.yml`, PowerShell + `cmd.exe` `doctor`, the fast suite, real Windows Vina/Smina/`spawn`/retention docking, and real OpenMM apo MD + resume.
4. **Spawn-safe & cross-platform tests:** Refactor all 5 `spawn`-sensitive test suites to survive `spawn` without skipping them on macOS/Windows, fix Windows path/env/quoting/case-collision/mocking assumptions across test modules, and add `tests/unit/test_dd509_cross_platform_portability.py`.
5. **Honest platform declarations:** Declare **experimental** Apple Silicon macOS full-stack support (CPU MD; no CUDA/gnina; Intel Macs unverified) and **experimental** native Windows CLI support (docking, reconstruction, PLIP analysis, ranking, dataset export, OpenMM apo MD; WSL2 required for ACPYPE/GAFF2/GROMACS/OpenMM complex MD) in `docs/INSTALL.md`, `README.md`, and `pyproject.toml`.

### Evidence

- Full multi-OS GitHub-hosted CI pass on commit `785eb0c4c2d521a5890e1cfb57f9e9d282fa1415` (`EV-BENCH-319`):
  - **Linux (`ubuntu-24.04`, run `46303630609`):** `7,860 passed, 68 skipped, 0 failed` (`4m12s`).
  - **macOS Apple Silicon (`macos-15`, macOS `15.8.2`, `arm64`, run `46303630646` — all 4 parallel jobs green):** `pymol available: True`, `spawn`, OpenMM `['Reference', 'CPU', 'OpenCL']`, GROMACS `2026.3-conda_forge` (`ARM_NEON_ASIMD`), all 3 `doctor` profiles pass; Stage 1 fast suite `7,863 passed, 65 skipped, 0 failed` (`4m22s`); Stage 2 real Vina/Smina/`spawn`/retention `14 passed` (`2m12s`); Stage 3a real ACPYPE/GROMACS-prep/OpenMM `19 passed, 3 deselected` (`22m10s`); Stage 3b end-to-end GROMACS apo MD `exit 0` (`25m22s` MD + `18.4s` analysis); Stage 3c end-to-end GROMACS protein-ligand GAFF2 MD + PLIP persistence `exit 0` (`2.6s` ACPYPE + `26m13s` MD + `21.7s` analysis).
  - **Native Windows (`windows-latest`, `win-64`, run `46303630723`):** `environment-windows.yml`, PowerShell + `cmd.exe` `doctor --profile docking` pass; fast suite `7,815 passed, 111 skipped, 0 failed` (`5m19s`); real Vina `1.2.5`/Smina `2020.12.10`/`spawn`/retention `14 passed` (`1m24s`); real OpenMM `8.5.2` apo MD + resume `3 passed, 6 deselected` (`1m58s`).
- Independent cross-model portability audit (`Claude Sonnet 5.5 High`, swarm worker `xplat-auditor`) verified 64-bit Win32 `PROCESSENTRY32W` layout, zero frozen files touched, and caught four pre-push test/workflow edge cases, all resolved prior to `EV-BENCH-319`. Related: `DN-023`, `DD-245`, `DD-280`, `DD-297`, `DD-317`, `EV-BENCH-319`.

## DD-510 — [IMPLEMENTED] OpenMM CHARMM36 nonbonded/solvation parity fixes, stale XTC offset clearing, and promotion of OpenMM from Experimental to Stable

**Date:** 2026-12-07. **Status: IMPLEMENTED.** PR `#7` (squash-merged at `356cd71192f35af421b88e149be1ca13dafd7161`), PR `#8` (squash-merged at `c84f7fad1b7a72a1ffea3622a5c383e9deb9968a`), docs promotion PR `#10`. Evidence: `EV-BENCH-320`. **0 frozen MD Protocol v1 files touched.**

### Context & Defects Resolved

During a 25-run Colab T4 CUDA GPU validation campaign across `VAL-002` (`GAFF2` and `OpenFF`), `VAL-004` (`GAFF2`), `VAL-006` (`GAFF2` homodimer), `VAL-001` (`apo`), `VAL-002` CUDA `SIGTERM` resume, and `VAL-007` (`CHARMM36`), all non-CHARMM arms matched GROMACS Protocol v1, while `VAL-007` (`CHARMM36`) lost the diagnostic `P:GLN102` H-bond (`0.6600, 0.0200, 0.0000`, median `0.0200` vs GROMACS v1 `0.9802`). Seed-matched ablation isolated four root causes:

1. **CHARMM36 nonbonded mismatch (`openmm_backend.py`):** `prepare_charmm()` omitted `switchDistance=1.0 * unit.nanometer` and left `useDispersionCorrection=True` and `CustomNonbondedForce.useLongRangeCorrection=True`, whereas GROMACS CGenFF (`ForceFieldPolicy["CGenFF"]`) uses `Force-switch` (`1.0–1.2 nm`) and `DispCorr=no`. Switching nonbonded settings alone (`Arm 1`, `6c3305b5`) did not restore `P:GLN102` (`0.0000, 0.0000, 0.0800`).
2. **CHARMM36 `Modeller.addSolvent` exclusion-radius collapse (`openmm_backend.py`):** OpenMM's `Modeller.addSolvent` reads solute vdW radii solely from `NonbondedForce` (`eps != 0`), whereas `charmm/charmm36.xml` places all LJ parameters on `CustomNonbondedForce` (`NonbondedForce` had `eps != 0` on `0/2,636` solute atoms, i.e., `eps == 0` on all `2,636/2,636` CHARMM solute atoms). `addSolvent` fell back to `waterRadius = 1.768 A`, packing ~90 waters `<2.5 A` from solute atoms and 3–4 waters inside the dry `3HTB` binding pocket (`2.35 A` from `JZ4`).
3. **CHARMM36 `<UreyBradley>`/`<NBFixPair>` duplications & stale XTC resume offsets:** Duplicated `AmoebaUreyBradleyForce` terms on `JZ4` (`68` vs `39` bonds), 73 duplicated base `CLGR1`/`BRGR1` `NBFixPair` entries, and stale `.xtc` frame offsets on resumed runs corrupted concatenated trajectory timing.

### Decision

1. Align CHARMM36 OpenMM system creation with GROMACS (`switchDistance=1.0 nm`, `useDispersionCorrection=False`, `CustomNonbondedForce.useLongRangeCorrection=False`).
2. Wrap `_add_solvent` with a scoped `_SolventRadiusForceFieldProxy` supplying valid solute vdW exclusion radii for CHARMM36 without mutating the production force field, deduplicate base CHARMM36 `<UreyBradley>`/`<NBFixPair>` terms, and invalidate prep fingerprint caches cleanly (PR `#8`, `c84f7fad`).
3. Clear stale `.xtc` offsets cleanly during resume regeneration (PR `#7`, `356cd711`).
4. Promote **OpenMM** (`md run --engine openmm`) from `Experimental` to **`Stable`** in `README.md`, `docs/FEATURES.md`, `docs/MD_OVERVIEW.md`, and `CHANGELOG.md` (superseding `DN-034`'s earlier provisional `Experimental` label based on `EV-BENCH-320`).

### Consequences

- Causal `Arm 2` (`eb13bf36` / PR `#8`) cleared all interior water overlaps (`0` waters `<3.0 A` of solute or `<5.0 A` of `JZ4`) and restored `VAL-007` `P:GLN102` H-bond parity to **`0.9800`** (`[0.9800, 0.9800, 0.9900]`) vs GROMACS v1 **`0.9802`** (`p = 0.7609`). Related: `DN-034`, `DD-488`, `EV-BENCH-233`, `EV-BENCH-263`, `EV-BENCH-320`.

## DD-511 — [IMPLEMENTED] Protocol v2 refinement (receptor-aligned RMSD gate, 100->target_T annealing, 1000->400->100->0 ladder) and promotion from Experimental to Stable (opt-in)

**Date:** 2026-12-07. **Status: IMPLEMENTED.** PR `#9` (`fix/protocol-v2-refinement`, squash-merged at `57677a32bb1df0a3ee91053f3ec7c0356608fb6b`), docs promotion PR `#10`. Evidence: `EV-BENCH-321`. **0 frozen MD Protocol v1 files touched (`generate_mdp`, `resolve_stage_settings`, `build_plan`, `*.mdp.j2`, and `test_protocol_v1_frozen.py` remain unchanged).**

### Context & Defects Resolved

A 22-run pre-refinement Colab GPU revalidation campaign (`VAL-013`, `VAL-004`, `VAL-003`, `VAL-006`) after the `refcoord-scaling=com` fix (`DD-358`) passed all technical checks (`22/22` `rc=0`) but yielded `0/4` DD-348 `supports`, `3/4` `not_shown`, `1/4` `worse` (`VAL-013`, `+0.0563 nm`, `p=0.0317`), and `11/16` false `w3` gate alerts (`V2_VAL003` `1/3`, `V2_VAL004` `5/5`, `V2_VAL006` `1/3`, `V2_VAL013` `4/5`). Inspection uncovered three concrete Protocol v2 engineering defects:

1. **False-positive `w3` raw-frame RMSD gate (`simulation_engine.py`):** `_ligand_heavy_atom_rmsd_nm` compared unaligned raw `.gro` coordinates after PBC jumps/tumbling without receptor alignment or multi-chain unwrapping (`11/16` false alarms).
2. **Duplicate `300 K` `gen-vel=yes` bypassing gradual heating (`mdp_generator.py`):** Both `solvent_relax` and `thermalize` drew fresh `300 K` Maxwell velocities (`continuation=no`), discarding `solvent_relax` velocities instead of warming smoothly.
3. **Overly steep `4000 -> 2000 -> 1000 -> 0` restraint release (`execution_policy.py`, `md_standard.yaml`, `md_charmm.yaml`):** Created sudden restraint relaxation shocks.

### Decision

1. **Receptor-aligned PBC-unwrapped `w3` RMSD gate (`simulation_engine.py`):** Rewrite `_ligand_heavy_atom_rmsd_nm` to unwrap receptor chains sequentially via minimum-image continuity and nearest-contact cluster linking (`> 8.0 A` split guard), Kabsch-align the receptor (`CA` with heavy-atom fallback), and measure ligand heavy-atom RMSD without fitting the ligand onto itself.
2. **True `100 K -> target_T` annealing (`mdp_generator.py`):** Restrict `_V2_GEN_VEL_STAGES` / `_V2_CONTINUATION_NO_STAGES` to `{"solvent_relax"}`, hold `solvent_relax` at `min(100.0, target_T)`, and splice a 3-point GROMACS annealing ramp (`0 -> 0.8*len -> len`, `100.0 -> target_T -> target_T`) with `continuation=yes`, `gen-vel=no` into `thermalize` (`generate_mdp` v1 path untouched).
3. **Softened default ladder (`execution_policy.py`, `md_standard.yaml`, `md_charmm.yaml`):** Update defaults to `opening_force_constant_kj_mol_nm2 = 1000.0` and `restraint_release_ks = (400.0, 100.0, 0.0)`.
4. **Promote Protocol v2 to `Stable (opt-in)` while preserving v1 as frozen default:** Update `README.md`, `CONTRIBUTING.md`, `docs/FEATURES.md`, `docs/USAGE.md`, `CHANGELOG.md`, and template header comments (`EV-BENCH-321`). Do **not** change `protocol.version: v1` in any shipped template or CLI default.

### Consequences

- Refined 12-run Colab GPU validation (`EV-BENCH-321`) eliminated all `w3` false positives (`0/12`), verified smooth `100 -> 300 K` annealing (`12/12`), raised DD-348 `supports` from `0/4` to **`2/4`** (`VAL-004` SD ratio `0.145`, `VAL-003` SD ratio `0.297`), cleared `VAL-013`'s `worse` verdict (`0/4` `worse`), and raised mechanistic `clearly_improves` from `0/4` to **`2/4`**. Protocol v1 remains untouched and default. Related: `DD-151`, `DD-157`, `DD-348`, `DD-358`, `EV-BENCH-247`, `EV-BENCH-321`.

## DD-513 — [IMPLEMENTED] Physical Windows 11 Pro validation fixes (PowerShell `BABEL_DATADIR`, non-admin symlink fallback, clean-Windows `awk`, non-NVIDIA OpenMM GPU `doctor` & `NEG-011`) and promotion of native Windows CLI from Experimental to Verified

**Date:** 2026-12-26. **Status: IMPLEMENTED.** Branch `fix/dd513-windows-physical-validation` (over `origin/main` @ `4207c7a1153b671d46c6606dcf26cbce1990f3af`, `v0.5.1`). Evidence: `EV-BENCH-322`. **0 frozen MD Protocol v1 files touched; independent adversarial diff audit + re-audit `CLEAN` (`0` Blocking, `0` Medium, all `10` findings resolved).**

### Context & Defects Resolved

Executing full end-to-end validation on a physical Windows 11 Pro machine (`10.0.26300` Build `26300`, `64-bit`, NTFS, standard non-admin user, default PowerShell `5.1.26100.10248` & `cmd.exe`, AMD Ryzen 7 5700G `8C/16T`, `11.9 GB` RAM, AMD Radeon Graphics `gfx90c`, Driver `31.0.21923.11000`, fresh Miniforge3 `conda 26.11.0`/`mamba 2.10.0`, `environment-windows.yml`, separate `dock2md-smina`, official `vina_1.2.5_win.exe`) surfaced four concrete defects on `4207c7a` that GitHub Actions `windows-latest` (`EV-BENCH-319`) had masked:

1. **P0 Silent PLIP interaction loss under PowerShell `conda activate dock2md`:** conda-forge `openbabel=3.1.1` on `win-64` installs only `openbabel_activate-env_vars.bat` (no `.ps1`), leaving `BABEL_DATADIR` unset under PowerShell `conda activate` (`tests-windows.yml` only ran `conda run` via `cmd.exe`). Without `BABEL_DATADIR`, Open Babel silently failed to load `atomtyp.txt`/`bondtyp.txt` and failed to perceive thiazole aromaticity on `1HXW` ritonavir (`CC1=[N]=C(SC1)`), silently dropping `pi_cation` with exit `0` (`test_dd361_plip_coordinates_real.py`: `2 failed, 15 passed` under PowerShell `conda activate` vs `17/17` under `conda run`).
2. **P1 Non-admin Windows symlink privilege failure (`WinError 1314`):** `restraint_generation.py:insert_posres_lig_include()` (Protocol v2 only; `0` Protocol v1 files touched) failed `6` fast-suite tests (`test_simulation_engine_v2_edr_evidence_nonfatal.py` [4], `test_simulation_engine_v2_posre_discovery.py` [2]) under a standard non-admin Windows account (`windows-latest` runs elevated).
3. **P2 Clean-Windows `awk` dependency in test suite:** `tests/unit/test_validation_driver.py:429` shelled out to Unix `awk`, failing with `FileNotFoundError` (`1` failure) when MSYS2 `usr\bin` is absent.
4. **P2 Non-NVIDIA GPU `doctor` mislabel & OpenMM `NEG-011` crash:** `doctor.py:_openmm_gpu_row()` emitted `[BROKEN]` with an `nvidia-smi`/`cuda-version` hint on AMD Radeon `CUDA error (801)` despite working `OpenCL` (`gfx90c`). In `openmm_backend.py`, `NEG-011` (`protein+DNA`) escaped as `unexpected_error ZeroDivisionError` in `modeller.addHydrogens`.

### Decision

1. **Windows `BABEL_DATADIR` auto-resolution & CI guard:** Add `ensure_win32_openbabel_datadir()` (`plip_environment.py`, verifying `atomtyp.txt` and `bondtyp.txt`) and wire it into `cli/__init__.py:main()`, `plip_environment.py:_openbabel_backend()`, `plip_runner.py` (`analyze`, `plip_id_to_file_serial`, `normalize_interactions`), `receptor_ligand_extraction.py:_biolip_exclusion_sets()`, `ligand_preparer.py:_run_obabel_bounded()`, and `doctor.py:_openbabel_backend_row()`, plus `env=external_engine_env()` in `docking_runner.py:probe_binary_version()` and non-verbose `WARNING (DD-513):` visibility in `doctor.py:run_doctor()`. Add a permanent unset-`BABEL_DATADIR` `test_dd361_plip_coordinates_real.py` regression check to `.github/workflows/tests-windows.yml`.
2. **Non-admin Windows symlink fallback (Protocol v2 only):** In `restraint_generation.py:insert_posres_lig_include()`, handle `win32` `PermissionError`/`winerror==1314` with a `shutil.copy2` fallback, stale-copy refresh, and `SameFileError` guard (`0` Protocol v1 files touched).
3. **Clean-Windows `awk` fallback in test suite:** Add byte-equivalent `_filter_val002_complex_bytes` fallback in `tests/unit/test_validation_driver.py` when `awk` is absent (with CRLF normalization when native `win32` `awk` is present).
4. **Non-NVIDIA OpenMM GPU `doctor` reporting & OpenMM `NEG-011` refusal:** Refine `doctor.py:_openmm_gpu_row()` to emit `[INFO]` with `DD-261` CPU-ICD/`--device gpu`/driver visibility caveats and HIP no-device markers while preserving `[BROKEN]` for PTX/toolkit mismatches (`DD-304`). In `openmm_backend.py`, add `_refuse_nucleic_acid_residues()` (raising `UnsupportedResidueError` across `prepare_apo`/`prepare`/`_prepare_charmm_receptor` while disambiguating monatomic Uranium ion `"U"` from `constants.METALS`), `addHydrogens`-scoped `catch_zero_division=True` in `_explain_receptor_template_failures`, and `force_field="CHARMM36"` in `prepare_charmm`.
5. **Promote native Windows CLI (`win-64`, PowerShell 5.1+ and `cmd.exe`) from `Experimental` to `Verified` within its `win-64` boundary:** Update `README.md`, `docs/INSTALL.md`, and `CHANGELOG.md` (preserving historical `DD-509`, `DN-023`, and `[0.5.1]` untouched), stating explicitly that `environment-windows.yml` covers docking, reconstruction, PLIP interaction analysis, ranking, filtering, ADMET-AI, PyMOL figures, dataset export, and OpenMM apo MD on CPU/OpenCL, while WSL2 remains the platform for ACPYPE/GAFF2, OpenFF AM1-BCC parameterization, GROMACS MD, OpenMM complex MD, and CUDA GPU MD. Keep macOS Apple Silicon as `Experimental`.

### Consequences

- On physical Windows 11 Pro under PowerShell `5.1` `conda activate dock2md` (starting with `BABEL_DATADIR=''`) and `cmd.exe`, post-fix verification achieved `exit 0` on `doctor --profile docking`, **`7,976 passed, 116 skipped, 0 failed`** (`740.74 s`) on the full fast suite, `24 passed, 8 skipped, 0 failed` (`140.78 s`) on real Vina/Smina/`spawn`/NTFS/DD-126/autobox/DD-283/DD-284 integration tests, `3 passed, 6 deselected, 0 failed` (`94.92 s`) on OpenMM `8.5.2` apo 4-stage MD + resume, `89 passed, 6 skipped, 0 failed` (`154.73 s`) on docking/PLIP/ADMET, `42 passed, 3 skipped, 0 failed` (`69.87 s`) on PyMOL figures, full E2E CLI + live multi-worker interrupt/resume + OpenMM apo MD on CPU (`152.66 s`) and AMD Radeon `OpenCL` `--device auto` (`92.91 s`, `1.64x` speedup), `11/11` typed CLI negative-control refusals (`0` `unexpected_error`), and `9/9` non-GROMACS T0 Python runner cases (`EV-BENCH-322`). Related: `DD-245`, `DD-261`, `DD-280`, `DD-304`, `DD-361`, `DD-471`, `DD-473`, `DD-509`, `EV-BENCH-319`, `EV-BENCH-322`.
