# Multi-Worker, Multi-Cycle `SIGKILL` Resume, Tail Integrity (`DD-492`), Overwrite Recovery (`DD-493`), & `dock` Provenance (`DD-494`): Protocol (2026-11-18)

**Status: pre-specified (Lane 3), locked by commit before any N2 output directory exists.**
**Target source tree:** `origin/main` `fb87691f415bcbb6f08c0b6706cc4ca17de4d81e` (`src/` identical to `v0.5.0` RC `6d2b94f283eb90c2096c3a415abf8de9fab732ae`). **Zero `src/` edits.**

---

## 1. Motivation & Limitations Addressed

In `EV-BENCH-304` Part B (`1TOW_CRZ`, 10 ligands), interrupt-and-resume correctness was measured only for **single-worker (`workers: 1`), single-cycle `SIGKILL`** recovery. Three subsequent gaps and three pre-`v0.5.0` fixes (`5f7d7dd8`, `be4a88b9`, `b1f0714c`) remained without an end-to-end real-engine validation study (Manuscript Limitations `L50`, `L55`):
1. Multi-worker (`workers > 1`) completion and multi-cycle `SIGKILL` -> resume -> `SIGKILL` -> resume on the same run;
2. `DD-492`: refusal (with zero bytes appended or modified) when resuming a checkpoint whose trailing CSV or `ranking_state.jsonl` line was cut mid-record or stripped of its trailing newline (`\n`);
3. `DD-493`: clearing prior completion artifacts (`run_manifest.json`, `PROVENANCE.md`, `CITATION.txt`, `final_ranking.csv`, plus `interactions.ranking_state.jsonl` when present) at `--overwrite` start so interrupting the overwriting run remains resumable via `resume: auto`;
4. `DD-494` & `b1f0714c`: `dock` command truthful `PROVENANCE.md` / `run_manifest.json` (`command: "dock"`, `dock_only: true`, zero false reconstruction/PLIP claims), `dock --resume`, and bidirectional cross-mode refusal (`run` <-> `dock`).

---

## 2. System, Library, & Threading Control (`workers.py:33-51`)

- **Receptor & Box:** `1TOW_CRZ` (`astex_diverse_set/1TOW_CRZ/1TOW_CRZ_protein.pdb`), autobox on `1TOW_CRZ_ligand.sdf` with `padding: 4.0` (matching `EV-BENCH-304` Part B).
- **Primary Library (`N = 24`):** First `24` Astex start-conf ligands (excluding `1TOW_CRZ`) among the `32` `EV-BENCH-304` systems sorted by `(heavy_atom_count, sid)` (`seed: 101`, `engine: vina`, `exhaustiveness: 8`, `num_modes: 9`, `poses_per_compound: 3`, `ranking: weighted_rank_sum` over `docking_score` `0.5`, `docking_score_per_heavy_atom` `0.2`, `interaction_similarity` `0.3` referenced to `1TOW_CRZ_ligand.sdf`).
- **Secondary Subset (`N = 6`):** First `6` ligands from the same sorted list (used for `N2-C` Run 1 prior completed run and `N2-D` `dock` stage-only tests).
- **Important Engine Control (`src/dock2md/run_engine/workers.py:33-51`):**
  When `workers == 1`, Vina uses its default thread count; when `workers == 4`, `_apply_cpu_throttle` sets `cpu = max(1, os.cpu_count() // 4)` (`3` threads per Vina worker on this 14-CPU host) and workers return compounds out of input order. Consequently, **`workers: 1` and `workers: 4` each carry their own uninterrupted duplicate baseline pair (`W1_U1` / `W1_U2` and `W4_U1` / `W4_U2`)**, and `workers: 4` outputs are compared canonically (sorted by row content/keys) as well as verifying `24` unique `candidate_index` entries and exact `final_ranking.csv` parity.

---

## 3. Experimental Arms (Executed Sequentially, No CPU Contention)

### Arm `N2-G`: Uninterrupted Determinism Gate (`W1_U1`, `W1_U2`, `W4_U1`, `W4_U2`)
- Run two uninterrupted `24`-ligand passes at `workers: 1` (`W1_U1`, `W1_U2`) and two at `workers: 4` (`W4_U1`, `W4_U2`).
- Record exact elapsed times and verify whether canonicalized `interactions.summary.csv`, `interactions.csv`, `interactions.coordinates.csv`, and `final_ranking.csv` match between `U1` and `U2` within each worker configuration (`workers=1` and `workers=4`).

### Arm `N2-A`: Multi-Cycle Real `SIGKILL` Resume (`W4_MC_rep1`, `W4_MC_rep2`, `W1_MC`)
- Progressive summary-row kill thresholds drawn once before execution by fixed PRNG (`random.Random(20261118)`): `k1 in [4, 6]`, `k2 in [10, 12]`, `k3 in [16, 18]` (keeping `k3 + 4 < 24` so even 4 parallel workers finish short of `24`).
- For each run (`W4_MC_rep1` with `workers: 4`, `W4_MC_rep2` with `workers: 4`, and `W1_MC` with `workers: 1`):
  1. Launch `python -m dock2md run --config ...` in a dedicated process group (`start_new_session=True`), poll `interactions.summary.csv` data rows every `0.05 s`, and send `SIGKILL` to the process group when rows `>= k1`. Record flushed rows at kill, manifest absence, and trailing-newline state.
  2. Re-launch identical command (`execution.resume: auto`), `SIGKILL` at `>= k2`.
  3. Re-launch identical command, `SIGKILL` at `>= k3`.
  4. Re-launch identical command and allow run to finish (`rc == 0`).
- **Natural Mid-Write Exception Policy:** If a real `SIGKILL` happens to interrupt mid-write inside `_apply_result` (triggering `DD-492` or `DD-435` typed refusal on resume), record that event faithfully as a real safety refusal with byte verification (never hide or silently retry). Otherwise verify `0` lost or duplicate `candidate_index` rows, canonicalized `interactions.summary.csv` / `interactions.csv` / `interactions.coordinates.csv` / `final_ranking.csv` equal the corresponding `U1` baseline, `run_manifest.json` records `resume_used == True` & `resumed_compound_count > 0`, and `PROVENANCE.md` discloses the resumed run.

### Arm `N2-B`: Synthetic Truncated-Tail Integrity (`DD-492`)
- Capture one clean `workers: 4` checkpoint killed cleanly at `k >= 10` (`N2-B_base`), verifying `interactions.summary.csv`, `interactions.csv`, `interactions.coordinates.csv`, and `interactions.ranking_state.jsonl` all exist with intact trailing `\n`.
- Copy `N2-B_base/out` into `5` isolated directories (`B1`..`B5`) and inject exact single-file tail defects:
  - `B1_summary_midrow`: cut last row of `interactions.summary.csv` mid-field (retaining `>= 1` intact row before it);
  - `B2_summary_no_newline`: strip only the final `\n` byte from the last row of `interactions.summary.csv`;
  - `B3_interactions_midrow`: cut last row of `interactions.csv` mid-field;
  - `B4_coordinates_midrow`: cut last row of `interactions.coordinates.csv` mid-field;
  - `B5_ranking_state_midline`: cut last line of `interactions.ranking_state.jsonl` mid-JSON-object.
- Record SHA-256 of every file in each directory before launching `python -m dock2md run --config ...`.
- Verify: `rc != 0`, `DOCK2MD_OUTCOME: typed_error` (`WriterError`), error message names the truncated artifact/state, and **post-run SHA-256 of every file in the directory is byte-identical to pre-run**.

### Arm `N2-C`: Interrupted `--overwrite` Recovery (`DD-493`)
1. Run `6`-ligand subset (`workers: 4`) to completion (`rc == 0`) inside `N2-C/out`; verify `run_manifest.json`, `PROVENANCE.md`, `CITATION.txt`, and `final_ranking.csv` are present (`Run1_artifacts_present == True`).
2. Launch `24`-ligand run (`workers: 4`, `N2-C/out`) with `--overwrite` in the same directory; wait until `run_manifest.json` from `Run1` has been cleared and `interactions.run_provenance.json` reflects the fresh launch (`mtime > launch_time`), then `SIGKILL` its process group once `interactions.summary.csv` holds `>= ks[1]` rows (`10..12`, strictly above `Run1`'s `6` rows).
3. Inspect `N2-C/out` **before** resuming: verify `run_manifest.json`, `PROVENANCE.md`, `CITATION.txt`, and `final_ranking.csv` from `Run1` are absent (`False`) and `interactions.run_provenance.json` has `completed_at is None`.
4. Resume with `python -m dock2md run --config ...` (without `--overwrite`; `resume: auto`). Verify `rc == 0`, canonical outputs match `W4_U1` across all `24` ligands, `run_manifest.json` shows `resume_used == True`, and `PROVENANCE.md` contains `"Resumed run: yes"`.

### Arm `N2-D`: `dock` Stage-Only Provenance, `dock --resume`, & Cross-Mode Refusals (`DD-494` + `b1f0714c`)
Using the `6`-ligand subset (`workers: 2`, `seed: 101`, `poses_per_compound: 1`, `interactions.enabled: true`, `ranking.enabled: false` so the exact same workflow YAML drives both `dock --config` and `run --config` with `dock_only` as the sole mode difference):
1. `D1_uninterrupted`: `python -m dock2md dock --config ... --overwrite` -> verify `rc == 0`, `run_manifest.json` has `"command": "dock"`, `run_stage.dock_only is True`, `effective_configuration.interactions_enabled is False`, `PROVENANCE.md` contains **zero** occurrences of `"reconstructed into MD-ready"`, `"PLIP"`, or `"Complexes reconstructed successfully"` and reports `"- Docking random seed: 101"` and `"- Docking exhaustiveness: 8"`.
2. `D2_kill_and_resume`: `python -m dock2md dock --config ... --overwrite` -> `SIGKILL` at `>= 2` `docked` summary rows:
   - Cross-mode refusal `dock -> run`: record SHA-256s of all files in `D2/out`, invoke `python -m dock2md run --config ...`, assert `rc != 0`, `DOCK2MD_OUTCOME: typed_error`, reason names `dock_only`, and all checkpoint SHA-256s remain byte-identical.
   - Resume via `python -m dock2md dock --config ... --resume auto`: assert `rc == 0`, canonical `interactions.summary.csv` & pose files match `D1_uninterrupted`, `run_manifest.json` has `command == "dock"`, `dock_only is True`, `resume_used is True`, and `PROVENANCE.md` includes `"- Resumed run: yes"` with zero false reconstruction/PLIP claims.
3. `D3_run_to_dock_refusal`: run the same `6`-ligand `dock_cfg` with `python -m dock2md run --config ...`, `SIGKILL` at `>= 2` summary rows, record SHA-256s of all files in `D3/out`, invoke `python -m dock2md dock --config ... --resume auto`, assert `rc != 0`, `DOCK2MD_OUTCOME: typed_error`, reason names `dock_only`, and all checkpoint SHA-256s remain byte-identical.

---

## 4. Pre-Specified Acceptance & Stop-and-Report Criteria

- `0` crashes (`DOCK2MD_OUTCOME: unexpected_error` or unhandled traceback) across all sub-arms.
- Both gate baselines (`W1_U1 == W1_U2` and canonical `W4_U1 == W4_U2`) match identically before attributing any `W4_MC`/`W1_MC` difference.
- All completed multi-cycle `SIGKILL` resumes (`W4_MC_rep1`, `W4_MC_rep2`, `W1_MC`) match their same-worker baseline identically with `24/24` unique `candidate_index` rows, `0` duplicates, and valid `final_ranking.csv` recomputation.
- `5/5` synthetic truncated-tail checks (`DD-492`) refuse cleanly with zero byte modifications.
- `N2-C` (`DD-493`) clears `4/4` stale completion artifacts at overwrite startup and resumes cleanly to match `W4_U1`.
- `N2-D` (`DD-494` + `dock --resume`) produces truthful docking-only manifests/provenance, exact resume parity, and `2/2` cross-mode refusals with zero byte modifications.
- **Stop-and-report trigger:** Any `unexpected_error`, silent data loss/duplication, or silent file corruption under `DD-492..494` stops execution immediately before R1.
