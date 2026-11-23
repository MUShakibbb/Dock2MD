# Multi-Worker, Multi-Cycle `SIGKILL` Resume, Tail Integrity (`DD-492`), Overwrite Recovery (`DD-493`), & `dock` Provenance (`DD-494`): Results (2026-11-18)

**Evidence ID:** `EV-BENCH-309`
**Protocol:** [MULTIWORKER_RESUME_AND_PROVENANCE_PROTOCOL_2026-11-18.md](MULTIWORKER_RESUME_AND_PROVENANCE_PROTOCOL_2026-11-18.md) (locked at commit `6cb2aa636ee06f19eec8c2c6d18453c548e43cad` before any run output directory existed)
**Measured Source Tree:** `6cb2aa636ee06f19eec8c2c6d18453c548e43cad` (`src/` identical to `origin/main` `fb87691f415bcbb6f08c0b6706cc4ca17de4d81e` / `6d2b94f283eb90c2096c3a415abf8de9fab732ae`)
**Scripts:** [`validation/multiworker_resume/run_mw_resume.py`](../../validation/multiworker_resume/run_mw_resume.py), [`validation/multiworker_resume/analyse_mw_resume.py`](../../validation/multiworker_resume/analyse_mw_resume.py)
**Artifact Root (untracked raw runs):** `/mnt/d/Research_works/Dock2MD/Claude/release_050_validations_2026-11-18/n2_mw_resume/`

---

## 1. Environment, System, & PRNG Kill Schedule

- **Environment:** `dock2md` conda env (`Python 3.12.13`, `RDKit 2026.03.6`, `PLIP 3.0.0`, `Vina 1.2.5`).
- **System:** Receptor `1TOW_CRZ` (`astex_diverse_set`), autobox (`padding = 4.0 A`), `24`-ligand Astex start-conf library (first `6` used for `N2-C` Run 1 and `N2-D`), `seed = 101`, `exhaustiveness = 8`, `num_modes = 9`, `poses_per_compound = 3`, `weighted_rank_sum` ranking (`docking_score` 0.5, `docking_score_per_heavy_atom` 0.2, `interaction_similarity` 0.3).
- **Pre-fixed PRNG (`random.Random(20261118)`) progressive kill targets:** `ks = [6, 10, 17]`.

---

## 2. Results by Experimental Arm

### 2.1 Arm `N2-G` — Uninterrupted Determinism Gate (`W1_U1/U2`, `W4_U1/U2`)
- **`workers = 1` (`W1_U1` `201.18 s`, `W1_U2` `203.17 s`):** Canonical CSVs (`interactions.summary.csv`, `interactions.csv`, `interactions.coordinates.csv`, `final_ranking.csv`), `24/24` unique `candidate_index` rows, and raw `.pdbqt` pose MD5s identical (`True`).
- **`workers = 4` (`W4_U1` `222.88 s`, `W4_U2` `220.01 s`, `cpu = 3` per Vina worker per `workers.py`):** Order-insensitive canonical CSVs, `final_ranking.csv`, `24/24` unique `candidate_index` rows (`0` duplicates), and raw `.pdbqt` pose MD5s identical (`True`).

### 2.2 Arm `N2-A` — Multi-Cycle Real `SIGKILL` & Resume (`W4_MC_rep1`, `W4_MC_rep2`, `W1_MC`)

| Run | Workers | Rows at Kill (3 cycles) | Final Status & Elapsed | Output Match vs. Uninterrupted (`W4_U1` / `W1_U1`) | `ranking_recompute` (`n=24`) | `run_manifest` & `PROVENANCE.md` |
| --- | --- | --- | --- | --- | --- | --- |
| `W4_MC_rep1` | `4` | `[6, 12, 17]` (all real kills) | `succeeded` (`rc=0`, `115.18 s`) | Canonical CSVs, `final_ranking.csv`, poses `True` (`24` unique, `0` dup) | `bad=0/0/0/0`, `ok=True` | `resume_used=True`, `resumed_compound_count=17`, `funnel_selected=24`, `"Resumed run: yes"` |
| `W4_MC_rep2` | `4` | `[6, 12, 17]` (all real kills) | `succeeded` (`rc=0`, `116.35 s`) | Canonical CSVs, `final_ranking.csv`, poses `True` (`24` unique, `0` dup) | `ok=True` | `resume_used=True`, `resumed_compound_count=17`, `funnel_selected=24`, `"Resumed run: yes"` |
| `W1_MC` | `1` | `[6, 10, 17]` (all real kills) | `succeeded` (`rc=0`, `99.43 s`) | Canonical CSVs, `final_ranking.csv`, poses `True` (`24` unique, `0` dup) | `ok=True` | `resume_used=True`, `resumed_compound_count=17`, `funnel_selected=24`, `"Resumed run: yes"` |

### 2.3 Arm `N2-B` — Synthetic Truncated-Tail Integrity (`DD-492`, `5/5` Pass)

Captured a clean `workers = 4` checkpoint (`N2B_base`, killed at `k=10` with all 4 checkpoint files newline-terminated and `summary_rows == ranking_state_lines`) and injected five single-file tail defects into isolated copies:

| Case | Target File | Defect Mode | Refusal Outcome & Class | Names File & Tail Cause | All File SHA-256s Unchanged |
| --- | --- | --- | --- | --- | --- |
| `B1_summary_midrow` | `interactions.summary.csv` | Cut last row mid-field | `refused` (`WriterError`) | `True` / `True` | **`True`** |
| `B2_summary_no_newline` | `interactions.summary.csv` | Strip trailing `\n` | `refused` (`WriterError`) | `True` / `True` | **`True`** |
| `B3_interactions_midrow` | `interactions.csv` | Cut last row mid-field | `refused` (`WriterError`) | `True` / `True` | **`True`** |
| `B4_coordinates_midrow` | `interactions.coordinates.csv` | Cut last row mid-field | `refused` (`WriterError`) | `True` / `True` | **`True`** |
| `B5_ranking_state_midline` | `interactions.ranking_state.jsonl` | Cut last JSONL line mid-object | `refused` (`WriterError`) | `True` / `True` | **`True`** |

Every single attempt refused cleanly with `DOCK2MD_OUTCOME: typed_error WriterError`, named both the affected file and the trailing-line/newline defect, and modified zero bytes (`0` glued rows).

### 2.4 Arm `N2-C` — Interrupted `--overwrite` Recovery (`DD-493`)
1. Completed `6`-ligand `Run1` (`20.74 s`), verifying all `4` completion artifacts (`run_manifest.json`, `PROVENANCE.md`, `CITATION.txt`, `final_ranking.csv`) existed.
2. Launched `24`-ligand `Run2 --overwrite` (`workers = 4`) in the same output directory, confirmed fresh overwrite startup (`saw_fresh_overwrite_start = True`), and sent `SIGKILL` at `12` flushed rows (`66.39 s`).
3. Post-kill inspection confirmed **`4/4` completion artifacts from `Run1` removed** and `interactions.run_provenance.json` had `completed_at = None`.
4. Resuming with `dock2md run --config ...` (`resume: auto`) succeeded (`rc=0`, `174.72 s`), matched `W4_U1` identically across canonical CSVs, `final_ranking.csv`, and poses (`24/24`, `0` duplicates), and recorded `resume_used=True` with `PROVENANCE.md` disclosure.

### 2.5 Arm `N2-D` — `dock` Stage-Only Provenance, `dock --resume`, & Cross-Mode Refusals (`DD-494`, `b1f0714c`)
- **`D1` uninterrupted `dock --config` (`6` ligands, `workers=2`, `seed=101`, `19.98 s`):** `rc=0`, `command: "dock"`, `run_stage.dock_only: true`, `effective_configuration.interactions_enabled: false`. `PROVENANCE.md` contains `"Docking random seed: 101"` and `"Docking exhaustiveness: 8"` and **zero** occurrences of `"reconstructed into MD-ready"`, `"Complexes reconstructed successfully"`, or `"PLIP"`.
- **`D2` interrupted `dock` (`SIGKILL` at `2` `docked` rows, `6.74 s`) + `run` cross-mode refusal + `dock --resume auto` (`15.34 s`):**
  - Invoking `dock2md run --config ...` on the `dock` checkpoint refused (`rc=1`, `WriterError` naming `mismatched field(s): ['dock_only']`) with **all checkpoint SHA-256s unchanged (`True`)**.
  - Resuming with `dock2md dock --config ... --resume auto` succeeded (`rc=0`), reproduced `D1` `interactions.summary.csv` & poses identically, recorded `command: "dock"`, `dock_only: true`, `resume_used: true`, `resumed_compound_count: 2`, and emitted truthful docking-only `PROVENANCE.md` containing `"- Resumed run: yes"` with zero false reconstruction/PLIP claims.
- **`D3` reverse cross-mode refusal (`run` checkpoint -> `dock --resume auto`):** Invoking `dock2md dock --config ... --resume auto` on a `2`-row `run` checkpoint refused (`rc=1`, `WriterError` naming `mismatched field(s): ['dock_only']`) with **all checkpoint SHA-256s unchanged (`True`)**.

---

## 3. What This Supports & Limits

- **Supports:** Closes Limitations `L50` & `L55` gaps on `workers > 1` (`4` workers), multi-cycle `SIGKILL` recovery (`3` cycles × `2` replicates + `1`-worker control), `DD-492` truncated-tail refusal (`5/5` targets), `DD-493` interrupted `--overwrite` recovery, `DD-494` `dock` stage-only `PROVENANCE.md`, `dock --resume`, and bidirectional `dock` <-> `run` refusal on `v0.5.0` RC `6d2b94f2`.
- **Limits:** Measured on `1TOW_CRZ` with Vina `1.2.5` (`24` Astex ligands, `seed = 101`); does not test edited input file contents sharing identical paths/identifiers, arbitrary concurrent filesystem mutations outside Dock2MD, or `interactions.enabled: false` via `run` (which shares the same `dock_only` gate in `loader.py` and is covered by unit tests).
