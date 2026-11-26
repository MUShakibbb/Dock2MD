# Dock2MD Design Decisions — part 8 of 8

Contains entries from `DD-404` onward in ledger order. **This is the open part:**
new entries are appended here, so it states no entry count and no last entry. A
count in this line changed in every concurrent DD pull request and conflicted in
every one. `tests/unit/test_dd_status_headings.py` still pins the first entry.
When this part nears GitHub's render limit, start part 9 and give this part the
closed-range form its siblings use (`Contains **N entries**, `DD-404` through
`DD-x``), in the same change.

Part numbering is **sequential, not numeric**. The ledger is not in
DD-number order — it has 13 inversions (DD-069 sits after DD-158,
DD-241 before DD-226, and so on) — so a filename asserting a numeric
range such as `_139-177` would be a lie: part 4 contains DD-069. Each
part therefore states its real first and last entry here and in the index.

Index and reading instructions: [`docs/DESIGN_DECISIONS.md`](../DESIGN_DECISIONS.md).

```bash
grep -n '^## DD-<n>' docs/decisions/*.md   # locate one entry
```

---


## DD-404 — [IMPLEMENTED] `model_dataset.yaml`: one dedicated template from the input files to the model-ready dataset; DD-403's workflow-YAML sections withdrawn

**Date:** 2026-10-18. **Status: IMPLEMENTED.** This was the owner's correction of DD-403, which put `md_simulation:` and `dataset_export:` into `workflow_standard.yaml` and `workflow_advanced.yaml`. The owner wrote:

> "i did not wanted to change any existing yaml template … most of the users will not use pharmacophore or ml, so adding this to workflow yaml would make the template complicated."

They asked for a dedicated template instead. It should carry the inputs and the main docking options. It should optionally take a workflow YAML and an MD template of the user's own, and add only what those miss for the dataset.

After a first draft they added two requests:
- follow how `md_batch.yaml` uses other templates;
- "find simplified but complete template logic, also reduce text burden in template".

### Decision

**The workflow side is restored byte for byte to `0d50ad1`, the commit before DD-403.** That covers:
- the two workflow templates;
- the workflow schema, loader and types;
- `dock2md run` (`cli/run_pipeline.py`);
- their four test files.

A workflow YAML holding `md_simulation:` or `dataset_export:` is refused again as an unknown key. A test pins that the workflow templates carry neither.

**One template, `templates/model_dataset.yaml`.** It has `meta.version: 2` and one `model_dataset:` block, and it is run by `dock2md export-dataset --config model_dataset.yaml`. It replaces the shipped `export_dataset.yaml` (DD-402), so this feature has one template. A version-1 file copied from DD-402 is still read under DD-402's rules.

The template is 57 lines, with at most one short comment per line; the explanations are in `docs/USAGE.md` §7a. Each step is a set of options with `enabled:`, in the shape of `md_batch.yaml`, and only the enabled option is read.

**`docking` — exactly one option is enabled.**
- `basic_settings`:
  - holds receptor, ligands, engine, exhaustiveness, num_modes, box (any form the workflow accepts) and workers, in the shape of `workflow_standard.yaml`;
  - ranks by docking score, DD-241's starter ranking.
- `workflow_template`:
  - names the user's own copy of a workflow template;
  - the copy is used as written and never edited;
  - its relative paths are read as `dock2md run` reads them, from the folder the command runs in.
- `finished_run`: an existing `interactions.csv`. Nothing is docked.

**What a `workflow_template` gets, all printed before the run, and nothing that changes a result:**
- its output paths are moved into `output`;
- with MD, `keep_complexes` and `keep_ligand_structures` are switched on, next to `interactions.csv`:
  - keeping files changes no result;
  - `workflow_advanced.yaml` ships `keep_complexes: false`, which the first draft refused;
- `keep_ligand_structures` is switched on whenever it is unset, for the SMILES fallback (DD-385);
- with `simulate`, a docking-score ranking is added when the workflow has no `ranking:` section.

A workflow that switches ranking off while `simulate` is enabled is refused, because changing it would change which compounds are simulated.

The document that docks is written to `<output>/docking_workflow.yaml` and loaded by the same `load_workflow_config` as `dock2md run`.

**`md_simulation` — at most one option is enabled; none means no MD.**
- `simulate` runs pose 1 of the top-N by `final_rank`, through `md batch`. DD-403's execution code is reused for this.
- `finished_runs` is the DD-401 `--md-runs` folder or CSV.
- The split of MD settings is the one `md_batch.yaml` states: this file decides *which* runs happen (`top`, `replicas`), and the MD template in `md_setup` decides the science, production length included.
  - `md_setup: md_standard.yaml` uses a copy next to the file if one exists. Otherwise it uses the shipped template, but only for a bare `md_*` name of a shipped file, and the run says which.
  - `replicas` replaces the template's `execution.replicas`, with a printed note. The shipped templates set 1, and DD-384 asks for 3.
  - The MD template is read when the config is read, before any docking.
- `simulate` with `finished_run` is refused, because this file docked no poses to simulate.

**`dataset`:** the `export-dataset` flags, less the interactions file, the output folder and the MD runs, which the steps name. They are checked by the same `export_dataset_config.parse_block`.

**Re-running carries on, and refuses rather than mixes:**
- Docking finished under the same workflow document is skipped. The digest is in `end_to_end_state.json`, and a dataset-option change never re-docks.
- MD runs made with the same MD settings are skipped. That digest covers the generated md_setup without its system and is kept in `md/md_state.json`.
- The following are refused:
  - a changed docking setting;
  - a docking run this file did not record;
  - a different top-N;
  - MD settings that differ or were not recorded, so a longer production or more replicas into the same folder no longer reuse old runs;
  - MD from an earlier docking when docking is about to run again.

**Command line:**
- Only `--overwrite` (dock again) and `--quiet` go with a version-2 file, and the help says so. A dataset flag beside it is refused.
- Both versions print the same summary.
- `validate-config` names the file as a model-dataset export YAML.

**Not done:**
- remote execution;
- MD input modes other than `complex`;
- simulating the ranked pose when it is not pose 1 (logged);
- resolving a referenced workflow's paths from its own folder, because the workflow format has no list of its path keys (documented);
- detecting an input file edited in place at the same path, which is the same as `dock2md run`.

**Files.** No frozen file was edited. The changes are:
- `model_dataset_template.py`, new; it absorbs `workflow_followup.py`, which is removed;
- a branch in `cli/analysis.py` `_run_export_dataset`, plus a shared summary printer;
- one key in `validate_config._OTHER_YAML`.

### Review

An Opus subagent reviewed the first draft (`26c9561`) on scientific, logic, UX and software grounds. It ran 6207 fast tests, all passing, and probed the code. Its verdict was "merge after fixes". Each finding was checked against the code.

- **Fixed:**
  1. Changed MD settings silently reused finished runs. Now refused, via `md_state.json`.
  2. The suggested `workflow_advanced.yaml` copy was refused with MD. Retention is now switched on.
  3. The md_setup replica clash was found only after docking. The replica count is now this file's, with a note, and the template is read at load time.
  4. `--overwrite` meaning was undocumented. It is now documented.
  5. A ranking switched off was silently replaced. It is now refused.
  6. A non-numeric replica count crashed. It is now validated at load.
  7. The version-2 summary was shorter than version 1's. Both now print the same one.
- **Wrong:** `--quiet` "does nothing". `cli/__init__.py` applies it to every command that has it.
- **Accepted as documented:** pose 1 is simulated when the ranked pose differs, and an edited-in-place library is not detected.

### Second review (product level)

At the owner's request, a second Opus subagent reviewed the feature as a whole at `db05b1e`: its logic for a pharmacophore/ML/QSAR user, its UX, feasibility, and improvements of about a day or less each. Its verdict was "sound and unusually honest … close to ready". Its main claims were checked against the code (`compounds.csv` header, `model_dataset.py:555`, the card text, `cli/init.py`). On "do all", the owner approved these fixes:

1. **A `murcko_scaffold` column** (last in `compounds.csv`, RDKit Bemis-Murcko of `canonical_smiles`; blank with no SMILES or no ring). The card already advised splitting "by scaffold" with nothing to split on. The card now names the column.
2. **The labels' potency cutoffs are stated.** The cutoffs are read from the `<target>_chembl_provenance.json` that `chembl retrieve` writes beside the activity CSVs. They are recorded in the manifest (`labels.cutoffs`) and stated in the card:
   - compounds between the cutoffs are in neither class;
   - so `pchembl_median` spans a pre-selected range.

   When there is no such file, the card says this generically.
3. **With `dataset.actives`, MD simulates the top-ranked actives.** This is a change to which compounds are simulated, decided here:
   - With labels, the pharmacophore is built from the actives (`model_dataset.py:555-557`). MD on the best-docked compounds could annotate the query's features with a well-docked inactive's occupancy.
   - Fewer ranked actives than `top` is said and simulated.
   - None is refused.
   - Without labels, nothing changes.
4. **The template's box** starts from `autobox_receptor` (the receptor PDB's own bound ligand, which most users with a crystal structure have). It points to `dock2md box`, with `autobox_ligand` and coordinates as commented alternatives. It no longer ships example coordinates, which pass the receptor check yet may dock at the wrong site.
5. **A copy command and a check.**
   - `export-dataset --write-template PATH` writes the shipped file. `dock2md init` was left alone, because its layout is DD-052's and it always writes `workflow.yaml`.
   - `validate-config` checks a `model_dataset.yaml` with `load_model_dataset_config` and reports the run's notes as warnings. It used to only name the kind.
6. **The run says where a `workflow_template`'s paths are read.** It prints the current folder when that is not the workflow file's folder.

Not taken now:
- **More replicas added to an existing MD folder** (refused today). It touches `md batch` resume, which is frozen infrastructure.
- **An empty ligand SDF prints a traceback.** It is in the shared ligand loader, so it gets its own record.
- **RMSF/MDAnalysis log noise.**

Agreed not to do: generated decoys, built-in splits or models, descriptor or fingerprint matrices, and MD on all compounds by default.

### Evidence

`tests/unit/test_dd404_model_dataset_template.py`, 57 tests (the 48 below, plus 9 for the second review: MD on the top-ranked actives, the shortfall note and the refusal with none ranked, unchanged without labels, the template box, the path note, `--write-template`, `validate-config`, the scaffold rules and the cutoffs read and stated):
- **Template:** the shipped file reads, and every option has an `enabled:` switch with only `basic_settings` on. The docking workflow it writes loads as a workflow.
- **Workflow templates:** they carry no dataset section, and `dataset_export:` is refused.
- **Bad values:** 17 cases are refused, plus a version-1 meta and `simulate` on a `finished_run`.
- **`workflow_template`:**
  - only the dataset's needs are added, with notes, and the file is unchanged;
  - with no MD, nothing is added;
  - ranking switched off is refused;
  - three retention settings are switched on, with notes;
  - the shipped `workflow_advanced.yaml` works with MD.
- **MD template:**
  - the shipped fallback works, with a note;
  - a local copy is used and its replicas are replaced, with a note, while its science is kept;
  - `md_charmm.yaml` can be named;
  - a broken template is reported before docking.
- **Running:**
  - docking runs once and a re-run carries on;
  - a changed docking setting is refused;
  - a dataset-only change does not re-dock;
  - an unrecorded docking is refused;
  - MD from an earlier docking blocks a new docking;
  - `finished_run` plus `finished_runs` docks nothing.
- **MD batch:**
  - pose 1 of the top-N, with the setup naming a real system;
  - a different top-N is refused;
  - changed replicas and a changed production length are refused;
  - unrecorded MD is refused;
  - a missing pose-1 complex is refused.
- **CLI:** dispatch, dataset flags refused, and the version-1 summary.

The DD-402 tests now read a version-1 file written by the test. The DD-383 kind test names a version-1 file, now that `model_dataset.yaml` is validated by its own loader. Affected suites after the second review: 1726 passed, 2 skipped. The source tree was this branch's `src`.

**Real check, through the package.** The checks are in `experiments/md_pharmacophore_live_2026-10-16/e2e_dd404_check/` on the D: side. All of them use DD-403's 4EY7 inputs: the 3 EV-BENCH-267 actives, Vina, and a box around the crystal ligand. MD was cut to a smoke test, 1 compound × 1 replica, using `short_md.yaml` (`md_standard.yaml` with values only changed: 10 ps NVT and NPT, 20 ps production, 8 threads). That proves the chain, not occupancy.

- **Round 1, `A_settings/`, `B_finished/`, `C_workflow/`, on the first draft.** All three exited 0:
  - A ran the whole fresh-folder pass in one command, and its re-run carried on.
  - B was byte-identical to A.
  - C left the user's file unchanged.
- **Round 2, `round2/`, on this version.** The source was `26c9561` plus this change (`source_sha.txt`).
  - **A, `basic_settings` with `simulate`, on a fresh folder.** One command docked and ranked all 3 compounds, ran MD on pose 1 of CHEMBL4210316 (`[1/1] DONE … exit=0`) and wrote the dataset (exit 0). The dataset has `md_occupancy.csv` with 18 rows and a pharmacophore of 7 features, 5 switched on. `md/md_state.json` records the MD-settings digest.
    - The same command again skipped docking and MD and rewrote the dataset (exit 0).
    - `replicas: 2` into the same folder printed "replicas: 2 replaces the MD template's execution.replicas: 1" and carried on past docking. It was then refused with "holds MD runs made with other MD settings" (exit 1). This is reviewer finding 1, observed for real.
  - **B, `finished_run` with `finished_runs`, both pointing at round-2 A.** It docked and simulated nothing (exit 0). Its `compounds.csv`, `features_binary.csv`, `md_occupancy.csv` and `pharmacophore.json` are byte-identical to A's.
  - **C, `workflow_template` with a workflow file of my own.** Run 1 printed which outputs were moved, docked, and wrote the dataset (exit 0). Run 2 carried on (exit 0). `cmp` shows the user's file is unchanged.

  Round 1 and round 2 rank the 3 compounds identically. Their pharmacophores (6 against 7 features) and occupancy rows (16 against 18) differ, as independent dockings and independently seeded MD runs (`ld-seed=-1`) do.
- **Round 3, `round3/`, the second-review fixes.** The source was `db05b1e` plus those fixes (`source_sha.txt`). `A_labels/` is round-2 A plus the CHEMBL220 (acetylcholinesterase) activity files from `experiments/dd362_live_export_2026-10-14/chembl/chembl_output/`, run on a fresh folder.
  - `--write-template` wrote a byte-identical copy of the shipped template (`cmp`).
  - `validate-config` printed "OK … valid model-dataset config" (exit 0).
  - One command docked, labelled all 3 compounds active, printed "MD on pose 1 of 1 top-ranked active(s): CHEMBL4210316", finished MD and wrote the dataset (exit 0). The re-run skipped docking and MD (exit 0).
  - `compounds.csv` carries a Murcko scaffold for each compound.
  - The card states the cutoffs from `CHEMBL220_chembl_provenance.json`: active at ≤ 1000 nM and pChEMBL ≥ 8.5, inactive at ≥ 10000 nM. So the unlabelled zone of this retrieval is roughly 3 nM to 10 µM, which is the reason the sentence is worth having.
  - The run's card joined the two active rules with a comma. The wording was changed to "and" afterwards, with a test, because both rules apply.

**Related:** DD-403 (superseded interface), DD-402 (version-1 file), DD-362, DD-384, DD-385, DD-401, DD-241, DD-297.

## DD-405 — [IMPLEMENTED] A ligand file with no compound is refused, not a traceback or an empty "success"

**Date:** 2026-10-18. **Status: IMPLEMENTED.** Found by DD-404's second review: an empty SDF printed a Python traceback. Reproduced through the package, then every ligand format was probed with empty and header-only files, following the rule that a defect has two halves.

### Problem

The failures fell into three groups:
- A **zero-byte `.sdf`** raised RDKit's bare `OSError: File error: Invalid input file` from `load_sdf_ligand_library`, uncaught.
- An **empty or non-workbook `.xlsx`** raised a `BadZipFile` traceback.
- An **empty `.smi`/`.smiles`** (or blank lines only), or a **`.csv`/`.tsv`/`.xlsx` with a header and no rows**, gave zero candidates. `dock2md run` then exited 0 and wrote a header-only `interactions.csv`, a "success" with nothing docked. This is the pattern CLAUDE.md §0 rule 6 warns about.

The directory loader already refused a ligand-free folder ("never a silent empty library", DD-108), and the MOL2 loader refused an empty file. A blank-line SDF was already refused as "Malformed SDF record 1".

### Decision

Each file loader refuses a file that yields no compound, with one message that names the reason: "Ligand file '…' holds no compound (…), so there is nothing to dock." It carries a fix suggestion. An unreadable SDF or workbook is refused with the reader's own error in the message.

The refusal is placed in the loaders, not in `RunEngine`. A first attempt refused an empty candidate list in the coordinator. That broke 8 tests that pin DD-054B/DD-055A: an already-empty library still prepares the receptor, and those tests use a mocked empty discovery as a fixture. Those decisions stand, and the coordinator change was reverted in full (its diff is empty).

**In a folder.** A file with no compound inside a ligand folder is skipped with a warning and counted in the load log, not refused. It holds no compound, so none is lost. Refusing would stop a run of a thousand per-compound files for one stray empty file, a behaviour change DD-405's first version made without saying so (found by DD-406's review).

The refusal is marked by `LigandPreparationError.no_compound`, a marker rather than a subclass, as `salt_rejection` is, because run manifests record the class name. A folder whose files are all empty is refused. A broken file, such as a malformed SDF record or an unreadable workbook, still refuses the folder, as before.

Not changed: a `.smi` line beginning with `#` is still read as a SMILES. It fails later at preparation, attributed to that compound, not as a crash.

### Evidence

`tests/unit/test_dd405_empty_ligand_inputs.py`, 15 tests:
- 6 empty or header-only formats are refused with their reason;
- the 2 already-refused cases are unchanged;
- a header-only workbook is refused;
- in a folder, an empty file is skipped with a warning, a folder of only empty files is refused, and a broken file still refuses it;
- the marker leaves the class name unchanged;
- files with a compound still load;
- the refusal carries its fix.

The ligand, run-engine, library, table, resume and dock suites pass: 1584 passed, 7 skipped. The 8 DD-054B/DD-055A tests are among them.

Real check through the package, in `experiments/dd405_empty_ligand_check/` on the D: side (`README.md` lists each log), with 4EY7 and `dock2md run`:
- before the fix, a zero-byte SDF exited 1 with the `OSError` traceback;
- after the fix, it exits 1 with "holds no compound (the file is empty)";
- an empty `.smi` exited **0** with a 1-line `interactions.csv` before the fix, and exits 1 with the refusal after it.

**Related:** DD-108 (directory loader), DD-054B, DD-055A, DD-045, DD-404.

## DD-406 — [IMPLEMENTED] model_dataset.yaml MD: one run per replica, so more replicas add runs

**Date:** 2026-10-18. **Status: IMPLEMENTED.** This was left open by DD-404's second review: raising `replicas` on a folder with finished MD was refused, and the advice was to move the folder aside, losing the finished runs. The owner asked for it to be done, carefully.

### Problem

`md run` puts all replicas in one run (DD-139):
- one replica writes into the run folder itself, and more write `replica_01/`…;
- every multi-replica run draws all of its seeds afresh.

So going from 3 to 5 replicas could not keep replicas 1–3. Going from 1 to 3 would even change the layout. Making `md run` add replicas would change its replica planning and resume, `md_run_orchestrator`/`md_resume`, which are frozen infrastructure (CLAUDE.md §5).

### Decision

The dataset step no longer asks `md run` for replicas. Each (compound, replica) becomes its own `md run`, through `md batch`'s existing `multiple_simulations` mode. Each run has `execution.replicas: 1` and its own `protocol.seed`, written to `md/setups/run_NNN.yaml`. The file is named by the run's position, never by the compound id, and its header and `input` name the compound and replica.

**Ordering and adding replicas.** Runs are replica-major: replica 1 of every compound, then replica 2, and so on. Batch items resume by position, so a larger `replicas` only appends runs. The finished runs keep their position, setup file and seed byte for byte.

**Seeds.**
- A seed the MD template declares gives replica k that seed + k − 1, DD-139's rule.
- Otherwise, distinct seeds are drawn once per compound and kept in `md/md_state.json`, and new replicas get new distinct ones.
- Unlike a single-replica `md run` (seed −1, never recorded), every run here has a recorded seed.

**What is refused, rather than mixed:**
- the MD-settings digest no longer covers the replica count, but any other MD change is still refused;
- fewer replicas than the runs on disk, since the dataset reads every run in the folder;
- other compounds;
- a folder in DD-404's first layout, or one without recorded seeds.

**Science.** Replicas still start from the same docked complex and settings, but each run prepares its own system. Measured on the real check below:
- `system_solv.gro`, `system_box.gro` and `system.gro` are byte-identical between two replicas, so the solvent placement is the same;
- `system_ions.gro` differs, because `genion` picks the waters to replace at random;
- `ligand_docked.gro` differs only in ACPYPE's timestamp line.

So replicas differ in initial velocities, as in DD-139, and in ion placement. That is at least the independence DD-139 calls the "standard minimum form". The cost is one extra system preparation per replica. It was not timed apart from the run; the two smoke-test runs of the real check took 27.5 and 17.4 min in all (`batch_queue.log` START to DONE), preparation included.

**Unchanged:**
- The export already reads several runs of one pose: DD-401 matches each run by complex SHA-256, the join counts trajectories per pose for the 3 × 10 ns guidance, and replicas are averaged with equal weight.
- `md run`, `md batch` and every frozen file are unchanged. The change is confined to `model_dataset_template.py`.

### Evidence

`tests/unit/test_dd404_model_dataset_template.py`, now 66 tests. The new or rewritten ones cover:
- one run per replica, replica-major, with distinct recorded seeds, each setup a complete `complex`-mode `md run` file with `replicas: 1` and its seed, and the shared `md_setup.yaml` carrying no system;
- the same settings resuming with the same seeds;
- 2 → 3 replicas appending exactly 2 runs, keeping the first 4 runs' seeds and setup files byte-identical;
- fewer replicas refused;
- a longer production refused;
- unrecorded seeds refused;
- the earlier layout refused;
- a declared seed of 42 giving 42, 43, 44.

**Real check, through the package.** The run is in `experiments/md_pharmacophore_live_2026-10-16/e2e_dd404_check/round4_dd406/A/` on the D: side. It is DD-404's round-3 setup (4EY7, CHEMBL220 labels, `short_md.yaml` smoke-test MD), with the source recorded in `source_sha.txt`. One output folder was run three times:

1. **`replicas: 1`, fresh folder.** It docked, then ran `md batch` in `mode=multiple_simulations` with one run, `CHEMBL4210316_replica_01` (`DONE … exit=0`). It wrote the dataset (exit 0).
2. **`replicas: 2`, same folder.**
   - It printed the note "replicas: 2 runs per compound replace the MD template's execution.replicas: 1" and "Adding 1 MD run(s) to the 1".
   - Docking carried on without re-running.
   - `[1/2] SKIP CHEMBL4210316_replica_01 (already done)` and `[2/2] … replica_02 DONE exit=0`, then the dataset (exit 0).
   - `md_runs_resolved.csv` maps both `item_01` and `item_02` to CHEMBL4210316 pose 1, and `md_occupancy.csv` carries them as replicas 1 and 2. The guidance warning now counts "2 of 2 trajectories".
3. **`replicas: 1` again.** Refused: "holds 2 MD run(s) and this file asks for 1: fewer replicas than the runs on disk…" (exit 1).

The seeds recorded in `md_state.json`, 1285548144 and 290555198, are each run's `protocol.seed` in its run manifest and the `gen-seed` of its velocity-generating `sim/nvt.mdp` (`gen-vel = yes`). The other `gen-seed` values appear only in `prep/mdout.mdp` (`gen-vel = no`), where GROMACS fills in a value it never uses.

This real check ran on `bf8948b`, before the review fixes. Its setup files are therefore named `CHEMBL4210316_replica_NN.yaml`, not `run_NNN.yaml`. The fixes were not run through GROMACS again. They are covered by the unit tests above: position-named files, the reordering refusal, the missing batch record, the seed rules and the folder skip.

### Review

An Opus subagent reviewed the first version (`bf8948b`) and gave the verdict "merge after fixes". Each finding was checked:

1. **Setup files were named by the raw compound id.**
   - An id with `/` crashed after docking (confirmed by its probe).
   - Ids differing only in case would collide on a case-insensitive output folder (plausible), so two runs would simulate one compound.
   - Now named by position (`run_NNN.yaml`), tested with `ABC`/`abc`.
2. **The solvent claim was wrong.** It is corrected above from the measured files.
3. **Untested refusals.** The same compounds in another order were refused, but untested; that is now tested.
4. **A declared seed near 2³¹ overflowed**, caught only later. It is now refused when the config is read.
5. **Run folders whose `md_batch.yaml` was deleted bypassed every check.** This gap predated this entry; now refused. A missing state file gets its own message.
6. **`protocol.seed: -1` was taken as a declaration.** It is GROMACS's randomize value, so it now means "drawn and recorded".

Its DD-405 finding, one empty file refusing a whole folder, is recorded and fixed in DD-405.

**Related:** DD-139 (replicas, seeds), DD-401 (runs matched by complex), DD-384 (3 × 10 ns guidance), DD-404, DD-405.

## DD-407 — [IMPLEMENTED] Model-dataset interpretation safeguards (`md_simulated`, three card statements) and an end-to-end integration test

**Date:** 2026-10-18. **Status: IMPLEMENTED.** An outside review (GPT, pasted by the owner) raised four points about the model-ready dataset. Each was checked against `origin/main` @ `689dd12`:

1. **MD occupancy is a biased selection for ML.** Valid.
   - The card already said "a compound that was not simulated has no row, never a row of zeros".
   - It did not say that MD runs only on chosen compounds: the top-ranked ones, or with labels the top-ranked actives (DD-404). Having MD data is therefore not missing at random.
   - `compounds.csv` had no flag saying which poses were simulated.
2. **The pharmacophore is a hypothesis.** Already stated: "has not been validated by screening". Missing was that its parameters are operational defaults.
3. **More features are not better ML.** Valid. DD-370/`EV-BENCH-265` found no evidence that the interaction features add to ECFP4 (−0.007, 95% interval −0.026 to +0.013), but the card a user reads did not say so.
4. **Whole-workflow integration tests.** Partly valid. Each part had unit tests and the chain had manual real checks, but no automated test ran the chain and asserted what the output means.

The owner approved one narrowly scoped change, with four conditions:
- `md_simulated` defined precisely and per pose;
- the integration test asserts semantics, not exit codes;
- the card stays factual;
- the merge gate is kept: review, CI, then the owner's explicit approval before merging.

Pharmacophore screening validation is a separate, pre-specified experiment, left to the owner's decision. Adding features is deferred.

### Decision

**`md_simulated`, the last column of `compounds.csv`.** It is per compound/pose row:
- **1** when that pose has at least one MD trajectory that was analysed and joined into the occupancy files (`(identifier, pose) in md_join.matrix`), whatever the number of replicas;
- **0** otherwise. A pose that was not simulated, or whose runs were unfinished or failed and so skipped at discovery (no `run_manifest.json`, DD-401), has 0. A bad run is refused, never joined;
- **blank** when the export was given no MD runs, as the activity columns are blank without an activity file.

It uses the same 1/0 as `in_feature_matrix`. Only pose 1 is simulated by `model_dataset.yaml`, so other poses of a simulated compound are 0.

**Three card statements**, factual and limited:
- **"MD covers a selection, not a sample."** Written when MD is included. It gives the number of simulated poses and how they were chosen, says the data are not missing at random, and advises keeping docking-feature models apart from MD-annotated analyses unless every class was simulated comparably.
  - The choice is stated only when the caller knows it: `model_dataset.yaml` passes `md_selection` (for example "pose 1 of the 3 top-ranked compounds labelled active"), and it is recorded as `md_occupancy.selection` in the manifest.
  - For runs a user gives `--md-runs`, the card says they were "chosen by whoever ran them; this export does not know how".
- **"These interaction features have not been shown to add to the ligand's own structure."** Written always. It gives DD-370's result with its interval, and says that this is one target and one setup and not a result for every target. It adds DD-370's secondary result: interaction features alone (0.717) were not shown to beat heavy-atom count (0.701). It advises a ligand-only, a docking-score and a size baseline under a `murcko_scaffold` split.
- **"Its settings are defaults, not established values."** Written with a pharmacophore query. It names the fixed 1.5 Å radius and the two settings, `pharmacophore_min_support` and `pharmacophore_max_enabled`, to vary for sensitivity.

`docs/USAGE.md` §7a says the same.

**The integration test, `tests/unit/test_dd407_dataset_end_to_end.py`.** It runs the real chain:
- `load_model_dataset_config` and the docking workflow it writes, loaded by `load_workflow_config`;
- top-N selection;
- the generated setups and batch, loaded by the real `md batch` loader and run by the real orchestrator with its resume logic;
- discovery by complex SHA-256, the occupancy join, and the export.

Only the external tools are replaced:
- **Docking:** a stand-in writes what a finished run writes, with 6 compounds, two poses each, a failed and a zero-interaction compound, kept complexes and structures, the ranking and the provenance.
- **`run_md_workflow`:** a stand-in reads the `md_config.yaml` the real batch wrote and writes what a finished MD run writes.

It cannot show that the real tools behave; the DD-404 and DD-406 real checks remain that evidence. Its eight tests assert:
- **Identity:** every docked compound/pose and the failed compound once, nothing invented.
- **Labels:** each stays on its compound, a compound in both files is `conflict`, and an unlabelled one is blank.
- **Docking outcomes:** a failed docking is out of the matrix; a zero-interaction pose is in it, as zeros.
- **MD selection:** MD goes to the top-ranked actives (an inactive ranked second is passed over), on pose 1 only. `md_simulated` is 1 exactly there.
- **Replicas:** each one is kept in `md_occupancy.csv`, and the pose's value is their equal-weight mean. Unsimulated poses have no MD row.
- **Pharmacophore:** its population is the actives with a pose; an active whose docking failed has none.
- **Failed MD:** a pose whose runs all died is not counted as simulated. With one of two replicas dead, the pose stays simulated, its occupancy is the surviving replica's alone, and the manifest counts 1–2 trajectories per pose.
- **No MD input:** the column is blank, not 0.
- **A hand-written runs CSV:** it marks only the listed pose, and its selection is not claimed.
- **Interruption:** a run is interrupted mid-batch, leaving one half-written run folder (ledger, no manifest) as a real crash does. On resume:
  - docking is not repeated;
  - nothing runs twice, and the second pass runs exactly the missing runs;
  - finished runs' manifests are byte-identical;
  - no record is duplicated;
  - `md_simulated` is right afterwards.
- **More replicas:** raising them adds runs, and the export then counts 3 trajectories per pose.
- **Determinism:** exporting again writes byte-identical `compounds.csv`, feature matrices, schema, MD files and `pharmacophore.json`.

**Mutation checks.** Each mutation was reverted afterwards (no marker left):
- With the actives filter removed (`among=None`), the inactive was simulated and the test failed.
- Writing `0` instead of blank with no MD input was caught by the no-MD test. Before the review, that mutation passed all 310 export tests.

Not changed: no feature, model or export path beyond the column and the card text; no frozen file.

### Evidence

- **DD-407 tests:** `test_dd407_dataset_end_to_end.py`, 8 tests, pass. The DD-404 column test now pins `murcko_scaffold, md_simulated` as the last two columns.
- **Suites:** the export, MD-join, pharmacophore and template suites pass (172) on this worktree's `src`, and so do the broader affected suites (2094 passed, 6 skipped, after the review fixes). A first run of them measured another worktree's tree through a stale wrapper; it was discarded and re-run.
- **Real data:** no real-data run was needed for a column and card text, because the integration test exercises them through the real export.

### Review

An Opus subagent reviewed the first version (`2794462`) against the owner's conditions. It confirmed the column logic, the fixed radius, the setting names and that only docking and GROMACS are stubbed. Its verdict was "merge after fixes", for test gaps and wording, each checked and fixed above:
1. **No-MD blank untested.** Confirmed by its mutation; now tested.
2. **No partly failed replicas.** Now tested.
3. **Vacuous resume check.** `gromacs.ran[:2] == first` could not fail, and the interruption left nothing half-written. Both are fixed: the test now names the runs and leaves a half-written folder.
4. **CSV path uncovered.** Now covered.
5. **Selection claimed as fact for user-supplied runs.** Now conditional, and the wording "unfinished or failed" is aligned.
6. **Size baseline.** Now named.
7. **Conflict compound ranked below the actives, and the zero-interaction row unchecked.** It now ranks 2nd, and the row is checked to be all zeros.

Not changed, by its own list (optional): the test lives in `tests/unit/` with the other end-to-end test of this feature (`test_dd404_model_dataset_template.py`), so CI's fast suite runs it.

**Related:** DD-370/`EV-BENCH-265`, DD-384, DD-385, DD-401, DD-404, DD-406.

## DD-408 — [IMPLEMENTED] A lone `--autobox-receptor-ligand` is refused on both paths, not silently dropped (colab F-32)

**Date:** 2026-10-19. **Status: IMPLEMENTED.** Found by the Colab Stage 8 test chain: a docking run given `--config` and only `--autobox-receptor-ligand A:E20:604` docked into the receptor-centroid box and exited 0, so every ligand scored far from the site and was gated out. Filed as F-32 in the Colab repository's `FINDINGS.md`.

### Problem

`--autobox-receptor-ligand` chooses which ligand `--autobox-receptor` boxes around. It means nothing without it. The two paths disagreed about that:
- **`--config`.** `_resolve_box` (`workflow_config/box.py`) read the selector only inside `if cli_autobox_receptor:`, and a lone selector did not count as a CLI box. It was dropped, and the run used the receptor-centroid default box with exit 0. This is the wrong result surviving: a search box that does not contain the site, reported nowhere.
- **Flags only.** `RunConfig.__post_init__` refused the same input with a bare `ValueError`, which `main()` prints as a traceback because it is not a typed error.

The `--help` text said the selector was "Ignored without --autobox-receptor", which was true of the first path and false of the second.

### Decision

One rule, one owner: `refuse_lone_receptor_ligand` in `workflow_config/box.py`. A selector without `--autobox-receptor` is a `WorkflowConfigError` that names both flags and says where the selector goes in a YAML.
- **`--config`.** `_resolve_box` calls it after the YAML shape checks and before the YAML-and-CLI conflict check, so the loader refuses (a parser error, exit 2).
- **Flags only.** `_cli_autobox_receptor_ligand` in `cli/_shared_args.py`, the same shape as F-5's `_cli_autobox_residues`, calls it from both `dock` and `run` and turns the error into a parser error. `RunConfig.__post_init__` keeps its check as the last line of defence for callers that build a `RunConfig` themselves.
- **`--help`** now says "Refused without --autobox-receptor".

**Refused even when the YAML enables `autobox_receptor`.** The alternative was to let `--autobox-receptor-ligand` complete a YAML `autobox_receptor: true`. `_resolve_box` states that a box is never merged across the YAML and the CLI by precedence, and `--autobox-receptor` plus a YAML box is already refused as a conflict. Allowing the selector alone would be the one place the two sources merge. The YAML already has the spelling for it (`docking.box.autobox_receptor.ligand`).

Not changed: the traceback on other `RunConfig` `ValueError`s on the flags-only path. Run through the real CLI, `--box-center` with `--autobox-receptor` prints a clear message and then a traceback, like the selector did; `test_cli_autobox_residues.py` pins the same for `--autobox-residues` with `--box-center` (a `ValueError` on that path). Whether `main()` should print them without a traceback is a separate question and was not decided here.

### Evidence

`tests/unit/test_dd408_lone_autobox_receptor_ligand.py`, 14 tests over `dock` and `run`: the lone selector is refused under `--config`, refused when the YAML enables `autobox_receptor`, and refused flags-only, each as a parser error (exit 2) naming both flags with no engine built; the selector with `--autobox-receptor` is accepted on both paths; the YAML-nested `autobox_receptor.ligand` is unchanged; no selector anywhere is unaffected. Run against the unfixed code, the 6 refusal tests fail (the `--config` ones reach `engine.run()`) and the 8 others pass.

Full fast tier (`pytest -m "not slow"`, `dock2md` env first on PATH, source tree = this branch): 6621 passed, 29 skipped, exit code 0.

Through the real CLI (`python -m dock2md dock`, this branch), both F-32 inputs now exit 2 with the message and no traceback; before the fix the `--config` one ran on. The original repro is in `experiments/colab_stage8_chain_2026-10-19/box_repro/` on the D: side (case b: centroid box (−3.02, −40.13, 30.71), 20 Å; case c: the traceback).

No slow-tier test was run: the change is in configuration reading and argument parsing, and touches no preparation, topology or MD code.

**Related:** DD-054D, DD-128, DD-132, DD-295, colab F-5 and F-32.

## DD-409 — [IMPLEMENTED] Specification, written before any computation, of a test of whether the `export-dataset --pharmacophore` query ranks held-out AChE actives above measured inactives beyond what ligand size gives; how its result will be read is fixed here

**Date:** 2026-10-19. **Status: IMPLEMENTED as a specification.** The six decisions that the first version left open were settled on 2026-10-19 and are recorded in the last section; this text is committed and pushed before any script exists and before any query is built or searched. Nothing is computed by this entry. Results go in an evidence entry (`EV-BENCH-<n>`, planned) and this entry is not edited afterwards. **Label: PRE-SPECIFIED, EXPLORATORY, ONE TARGET.** As for DD-370, pre-specified means only that this document precedes the computation, which the commit history shows. It is not pre-registered (DD-197): the repository is private, so there is no public artifact before the data.

**Disclosure, written before the work starts.** (1) The DD-370 result is known (`EV-BENCH-265`), including that heavy-atom count alone reaches AUC 0.701 on this set and the interaction matrix 0.717. (2) The files of the DD-370 export were listed and two were checksummed to confirm they are the ones `EV-BENCH-265` records (`compounds.csv` `2cf2ac57…`, `features_binary.csv` `17ff12c6…`); no content was read, and no pharmacophore query was built from this population and no enrichment computed. (3) The DD-385 live run (`EV-BENCH-267`) built a query from three actives of the same target, which are in this set; it measured nothing about screening. (4) The `DATASET_CARD.md` line "active at <= 1000 nM and with pChEMBL >= 8.5" was checked against the retrieve's provenance on 2026-10-19: both settings were applied, the pChEMBL prefilter server-side, so the effective cutoff is pChEMBL 8.5 (about 3.2 nM) and the 1000 nM bound is redundant. It is described below as pChEMBL ≥ 8.5.

### Question

DD-385 writes a Pharmit query from the docked poses' interaction points and says in its own text that "no enrichment has been measured for any query". Primary question: on one target, does a query built from the pose-1 interaction points of the training actives rank held-out actives (new scaffolds) above measured inactives better than the compound's size does? Size is the baseline that matters. A query that must be matched in full is more often matched by a larger molecule, and on this set heavy-atom count alone separates the classes at 0.70, so "better than chance" is not a bar this question can be answered with.

This is a test of the capability as shipped, with its defaults. It is not a test of whether interaction features add to ECFP4 (that was DD-370, answered no) and not a claim about prospective screening.

### Compound set and data

The DD-370 set unchanged, so that nothing new is docked: the 399 compounds of `EV-BENCH-265` (200 active, 199 inactive, 271 Murcko scaffolds), their Vina run, and the export in `experiments/dd370_baseline_2026-10-14/export/` on the D: side. The script refuses to start if the checksums above differ. The labels are DD-370's: actives are CHEMBL220 compounds with pChEMBL ≥ 8.5 (IC50/Ki, relation `=`, assay type B, confidence 9), inactives measured at or above 10 µM. The inactives are measured, not decoys; this is the harder negative set and the one with a known source confound (DD-370, "Not controlled").

### Splits, and what the query is built from

The 25 train/test splits of DD-370, regenerated by the same code and seeds: `StratifiedGroupKFold(n_splits=5, shuffle=True)` repeated 5 times with `random_state` 20261014 to 20261018, groups = Bemis-Murcko scaffolds of `compounds.csv` SMILES. For each split the query is built **only from the training fold's actives**, pose 1, by DD-385's rule with its shipped defaults and no other setting: cluster radius 1.5 Å, `--pharmacophore-min-support` 0.5, `--pharmacophore-max-enabled` 5, class radii as DD-385 writes them. The points come from `pharmacophore_points.csv` of the export; if a training compound's points are missing there, the run stops, and the points are regenerated from the same run output by the same code, not by re-docking. A split for which DD-385 refuses (no feature reaches the support threshold) is **not** dropped and not retried: its test-fold score for the query arm is AUC 0.5, and the number of such splits is reported. The test fold's compounds contribute nothing to the query, to a threshold or to a vocabulary.

### Scoring a test compound

Screening a compound means finding a conformer that satisfies the query, so the test compound's own docked pose is **not** used (matching a pose in the receptor frame would restate the interaction fingerprint, which DD-370 found adds nothing, and would not be a screen). For every test compound: 50 conformers from RDKit ETKDGv3, `randomSeed` 20261019, no minimisation beyond ETKDG's own, from the `compounds.csv` SMILES, hydrogens added; the same count for every compound, whatever its flexibility. The matcher is the search code of Pharmit (dkoes/pharmit), the tool DD-385 writes for, run locally on a database built from these conformers. Its semantics are not re-implemented here: a compound **hits** when a conformer can be superposed on the query so that every switched-on feature is matched by an atom of the right class within the feature's radius, and its score is the lowest alignment RMSD over its conformers. A compound that does not hit has the worst score, tied with every other non-hit. The `svector` direction is written with `vector_on: 0` by DD-385 and stays off.

### Arms and metrics

- **P (primary arm):** the score above, higher = better = lower RMSD, non-hits tied last.
- **H:** RDKit heavy-atom count of the SMILES (one number per compound).
- **D:** the Vina score of the analysed pose (one number per compound).
- **S:** the largest ECFP4 Tanimoto similarity (Morgan radius 2, 2,048 bits, no chirality) to any training-fold active. This is the ligand-based reference a query has to be compared with. It is expected to be strong (DD-370's ECFP4 arm reached 0.904).
- **Metric:** ROC-AUC on each test fold, ties counted as one half (the Mann-Whitney form), identical for every arm. Alongside it, for P: the **hit rate** (share of test compounds that hit) and the **hit-list enrichment** EF = (actives in the hits ÷ hits) ÷ (actives ÷ compounds) where at least one compound hits. EF1% and EF5% are not used: with a query that must match in full most compounds are tied at the bottom, and a top-1% cut would sit inside the hits or inside the ties depending on the split.

### Statistics

As DD-370: the mean over the 25 folds; each contrast is the mean of the 25 paired per-fold differences; the 95% interval and two-sided p from the corrected repeated cross-validation variance (variance × (1/25 + n_test/n_train), t with 24 degrees of freedom). **Primary contrast: P − H.** Secondary and descriptive: P against 0.5, P − D, P − S. Alpha 0.05 for the primary contrast only; the others are not corrected.

### Validation before the result is read

1. **Self-retrieval.** A query built from a single training active (with `--pharmacophore-min-support` 1.0) and searched against a database holding that compound's 50 conformers plus 50 other compounds must hit that compound. This also settles what DD-385 left unverified (that Pharmit reads the file). If it does not, the work stops and is reported; no result is read.
2. **Label-scrambled control.** The training-fold labels are permuted once (`random.Random(20261099)`) before the query is built; arm P over one repeat of the same splits must give an AUC interval that contains 0.5. If it does not, the pipeline leaks and the work stops.
3. Every SMILES parses, every conformer set is non-empty (a compound that gets none is counted by class and reported, and scores as a non-hit), and the analysed identifiers are exactly the export's in-matrix labelled ones.
4. The script is smoke-tested on synthetic data with a signal planted in the points, and the Pharmit build on a hand-made example, before this entry becomes the specification; it is not run on any real point of this population before then.

### How the result will be read (fixed now)

1. **Degenerate query.** If DD-385 refuses on more than 5 of the 25 splits, or the median number of switched-on features is under 3, the reading is "the shipped defaults do not give a usable query on this population"; the AUCs are reported and the question is unanswered, not answered no.
2. **P − H, interval excludes 0, mean positive:** "evidence, on this AChE set under a scaffold split, that the query ranks held-out actives above inactives beyond what size gives". It licenses repeating the test on a second target before any wider claim, and nothing broader.
3. **P − H, interval contains 0:** "no evidence that the query beats ligand size on this set". Absence of evidence, not equivalence; no margin is specified. The card's wording stays "a hypothesis from docked poses, not validated by screening", and whether to build further on the capability is the owner's decision.
4. **P − H, interval excludes 0, mean negative:** the query ranks below ligand size here.
5. **Secondary.** P against 0.5 says whether the query ranks anything at all. P − S says whether it competes with plain ECFP4 similarity; a negative P − S is the expected result and is reported without comment. P − D says whether it beats the docking score.

Whatever the outcome, it is reported with the same prominence: all four arms' AUCs, the per-fold table, the hit rate, the number of refused splits, the label "pre-specified, exploratory, one target", and no statement about prospective performance or other targets. No threshold, seed, setting, arm or analysis choice may change after the result is seen; a change is recorded as a deviation.

### Not done by this entry

Nothing is computed. Not tested: other targets, engines or receptor structures; property-matched or DUD-E decoys; prevalences other than 1:1; queries with other support, radius or feature-count settings, or with the direction vector on; exclusion spheres; the docked pose of the test compound as the thing matched; MD occupancy as a weight; other tools than Pharmit. Not controlled: actives and inactives may come largely from different publications, so any arm can partly learn the source; the scaffold split does not separate sources. Pharmit's default treatment of hydrogen-bond donors and acceptors on conformers it did not build itself is not checked here.

### Decisions, settled 2026-10-19

These six were open in the first version of this entry (each with a recommendation) and were settled as recommended, so the text above already reflects them.

1. **Matcher: Pharmit, built and run locally.** It tests the query format and the tool it is written for, not a re-implementation that could behave differently. If it cannot be built or run, a re-implementation of its matching semantics is a different test and needs this entry amended **before** any run. Whether Pharmit's public server accepts an arbitrary compound set was not checked and is not relied on.
2. **Population: DD-370's 399 compounds.** No new docking, same folds, comparable with `EV-BENCH-265`.
3. **Decoys: none.** Measured inactives answer this question; property-matched decoys (DUD-E) would be a different screening experiment and a separate entry.
4. **Second target: none.** One target, labelled so, as DD-370. A positive result would justify a second target as its own specification.
5. **Margin: none**, for parity with DD-370. The corrected interval is read as evidence or no evidence, never as equivalence.
6. **Primary contrast: P − H.**

**The limitation that stays with any result.** The source confound is not controlled: actives and inactives may come largely from different publications and assay campaigns, and the scaffold split separates series, not sources. A positive result would support a claim about this AChE dataset and setup only, not prospective screening performance or any other target.

**Related:** DD-197, DD-370, DD-385, DD-384, `EV-BENCH-264`, `EV-BENCH-265`, `EV-BENCH-267`.

## DD-410 — [IMPLEMENTED] `--autobox-receptor-ligand` is checked when the command line is read, on the flags-only path and for an empty value (DD-295's other half)

**Date:** 2026-10-19. **Status: IMPLEMENTED.** Found by the Opus review of PR #420 (DD-408), which noted that an empty selector passed the load-time check, and confirmed through the real CLI before any change. Low severity: both failures were loud, with no wrong result.

### Problem

DD-295 made the `--config` loader refuse a malformed `autobox_receptor_ligand` when the configuration is read (`check_receptor_ligand_selector`), so that `validate-config` could not certify a value guaranteed to crash the run. That check was applied to the YAML key and to the CLI flag under `--config`, and nowhere else. Two gaps, each reproduced through `python -m dock2md dock` with 4EY7 before the fix:

- **Flags only.** The selector never went through the check. `--autobox-receptor --autobox-receptor-ligand A:SB2` passed argument parsing, built a `RunConfig`, and failed inside the engine with exit 1 ("residue number 'SB2' is not an integer"). The same input under `--config` was refused at load with exit 2.
- **Empty value, both paths.** The check only reads colon-delimited tokens, so `""` and `"   "` passed it. The run then failed at run time with exit 1 and "docking.box.autobox_receptor_ligand cannot be empty", the YAML key's name for a CLI flag. The YAML key itself already refused an empty value at load.

### Decision

The emptiness rule goes inside `check_receptor_ligand_selector` ("'<name>' must be a non-empty string"), and the flags-only helper `_cli_autobox_receptor_ligand` (DD-408) calls that same function after the lone-selector refusal. So the CLI flag is now checked by one function on both paths, `--config` and flags-only. The YAML key keeps its own type and emptiness check, which runs first with the same text, and then calls the same grammar check. Both inputs above are now parser errors with exit 2 that name `--autobox-receptor-ligand`.

Not changed: a bare name (`E20`) is still matched against the receptor at run time, because whether it names a candidate depends on the receptor. The run-time check in `_parse_receptor_ligand_selector` stays as the last line of defence for callers that build a `RunConfig` themselves. A selector given **alone in the YAML** is a separate gap, recorded as DD-411.

### Evidence

`tests/unit/test_dd410_receptor_ligand_selector_at_parse.py`, 26 tests over `dock` and `run`, flags-only and `--config`: an empty and a blank selector are refused (8), a malformed qualified selector is refused on both paths (4), the chain-qualified, chainless-qualified and bare forms still reach the engine (12), and no selector is unaffected (2). Run against the unfixed code, 10 fail (the 8 empty cases and the 2 flags-only malformed ones) and 16 pass, as predicted.

Through the real CLI on this branch, both reproductions exit 2 at argument parsing with the flag named.

**Related:** DD-295, DD-408, DD-411.

## DD-411 — [IMPLEMENTED] A lone `docking.box.autobox_receptor_ligand` in the YAML is silently dropped and never checked (DD-408's F-32 in the YAML)

**Date:** 2026-10-19. **Status: IMPLEMENTED 2026-10-20, option A (owner's choice).** Found by the Opus review of PR #422 (DD-410), reproduced by hand before filing. It is filed rather than fixed in that PR because the right rule has a design choice in it (below), and because the fix would refuse configurations that run today.

### Problem

`_resolve_box` (`workflow_config/box.py`) reads a YAML `autobox_receptor_ligand` only inside `elif "autobox_receptor" in box:` and only when `autobox_receptor` is true. A selector with no enabled `autobox_receptor` is dropped without a word. Run through the real CLI on this branch:

- `validate-config` on a workflow whose `docking.box` holds only `autobox_receptor_ligand: "A:SB2"` prints **`OK: … is a valid workflow config`**. The value is malformed (no residue number), and DD-295's grammar check never sees it.
- A run of the same file would dock into the receptor-centroid box with exit 0, because the box falls back to its default. This is DD-408's defect (a selector with nothing to select for, wrong box, exit 0) in the YAML instead of on the command line.

### Why this is not fixed with DD-410

The shipped `workflow_advanced.yaml` documents the **nested** spelling as a parked option:

```yaml
autobox_receptor:
  enabled: false
  ligand: A:E20:604   # optional, only if several candidates exist
```

`_reshape_box_section` drops a mapping with `enabled: false` whole ("as if absent", DD-052C), so that selector is ignored by design, and any rule has to leave it alone. The question is what else to refuse. No tracked YAML (templates, examples, `validation/`) sets the flat key, so nothing in the repository would break; configurations outside it are unknown.

### Options

- **A (recommended).** Refuse a **flat** top-level `autobox_receptor_ligand` when `autobox_receptor` is not true, with the message DD-408 gives the flag, and leave the nested `enabled: false` form alone. This is parity with DD-408: the same input is refused on the command line and in the YAML, and `validate-config` stops certifying it. Cost: a config with a stray flat selector now fails at load (exit 2) where it ran on the default box.
- **B.** A, plus the DD-295 grammar check on the selector of the nested disabled form too, so a parked `A:SB2` is caught when someone later enables it. Costs a refusal of a parked, never-used value.
- **C.** Warn only. Rejected as the default: the wrong box still runs with exit 0, which is the pattern DD-408 refuses.

### To do before implementing

Decided: option A (2026-10-20). `_resolve_box` refuses a flat `autobox_receptor_ligand` whenever `autobox_receptor` is absent or false, including next to another box mode (`center`), because the selector selects for nothing there either. The nested `enabled: false` form never reaches the check (the reshape drops it whole), so it is unchanged. Tests: `tests/unit/test_dd411_lone_yaml_autobox_receptor_ligand.py`, 10 cases; against the unfixed code the 6 refusal cases fail and the 4 unchanged-behaviour cases pass. USAGE.md already presents the key as the YAML counterpart of the flag, which the refusal now enforces, so it needed no edit.

**Related:** DD-052C, DD-295, DD-408, DD-410.


## DD-412 — [IMPLEMENTED] A failed inactives query leaves `chembl retrieve` all-or-nothing, and the error now says the retrieved actives were lost

**Date:** 2026-10-20. **Status: IMPLEMENTED.** Raised by the Colab live check of PR #419 (handoff `HANDOFF_2026-10-20_package_chembl_inactives_failure_discards_actives.md`).

### Problem

`dock2md chembl retrieve` with `inactivity.enabled` fetches the actives, then every IC50/Ki measurement of the target with no server-side filter (DD-288), and writes nothing until both are fetched and curated. When ChEMBL answered the second query with HTTP 500 or a timeout, the command ended with `ChEMBL request failed: HTTP 500` and no file. On CHEMBL4105 the 29 actives had already been retrieved, and the message did not say they were gone.

### Decision

Keep the run atomic and say so. A `ChemblError` raised with `inactivity.enabled` anywhere from the inactives query through the structure fetch (the assay-confidence fetch and `fetch_molecules` included) is re-raised with: how many activity records had been retrieved for the actives, that nothing was written so those actives are lost, and that `inactivity.enabled: false` retrieves the actives alone. The exit status is unchanged.

DD-288 does not state that the run is atomic. It was kept atomic for a reason that does hold: with `inactivity.discordant: exclude_from_both` the actives depend on the measurements. A molecule that is both active and inactive-qualifying is removed from the actives (`discordant_excluded`). Writing the actives alone after a failed inactives fetch would give a set that a complete run would not, and nothing in the files would show the difference. With `exclude_from_inactives` the actives are byte-identical either way, but a command whose partial result depends on a config key is harder to reason about than one that never leaves a partial result.

### Options not taken

- **Write the actives and record the inactives as failed in the provenance JSON, exit non-zero.** Wrong for `exclude_from_both`, as above. It also leaves a later stage that finds `<target>_chembl_metadata.csv` without an inactives file unable to tell "no inactives" from "inactives failed" unless every reader learns to check the provenance.
- **Narrow the inactives query server-side.** The inactive decision needs every measurement of a molecule, to rule out a contradicting record, so a filter on the query would change which molecules count as inactive. Not safe without a separate design.

### Cost

A failed run is re-run from the start. The actives query is the small one, so the repeated cost is one cheap fetch; the failure is in the large second query either way.

### Tests

In `tests/unit/test_dd288_chembl_inactivity.py`: the unfiltered fetch raises `ChemblError` after the actives yield (the error carries the HTTP text, the loss statement, the `pchembl.minimum` note and `inactivity.enabled: false`, and the output directory holds no file); `fetch_molecules` raises with inactivity on (same message, no file); and `fetch_molecules` raises with inactivity off (the original message, unchanged).

### Message wording and a precedent

The client's own page-failure text (DD-259, DD-285) already says "nothing was written" and recommends `activity.pchembl.minimum`, which is advice for the actives query. The inactives query passes no pChEMBL filter, so the added text says that the setting does not shorten it. DD-285 also refuses partial ChEMBL output as a wrong result that survives; that is a second reason, for `exclude_from_inactives` as well, not to write the actives alone. A query that hits the record cap fails the same way every time, so "re-run" will not help there; that case is not specially handled.

**Not measured:** a live ChEMBL failure. The unreliable API is the cause of the report; the test fakes the client.

**Related:** DD-288, DD-259, DD-286.

## DD-413 — [IMPLEMENTED] `docking.seed` seeds Vina, Smina and GNINA from the workflow YAML

**Date:** 2026-10-21. **Status: IMPLEMENTED.** Issue #429; the "docking seed" known issue of the 0.4.0 changelog (DD-387 documented it). Not frozen code: the workflow config loader and schema only.

### Problem

`run` and `dock` passed no seed to the docking engine, so two identical runs could give different poses, scores and, where scores are close, rankings. The three runners (`VinaRunner`, `SminaRunner`, `GninaRunner`) already took a `seed`, and `validate-docking` used it, but the workflow YAML had no key that reached it.

### Decision

`docking.seed`, an integer from 0 to 2147483647, valid for `vina`, `smina` and `gnina` and refused for `autodock4` and `rdock` by the existing per-engine option check. A bool, a float (even `7.0`), a string, a negative number or a value above 2^31 − 1 is refused when the config is read, as `docking.timeout` is, not as a raw engine error per ligand. It travels in `runner_kwargs`, so it reaches every worker, is recorded in the run manifest and is part of the resume fingerprint: a run cannot be resumed under a different seed. Omitted, nothing changes: the engine chooses its own seed.

### Measured

Vina 1.2, 3HTB receptor, six small phenols, `exhaustiveness: 8`, through `dock2md run --config`: `seed: 7` twice with one worker, and once with three workers (a different per-engine `--cpu`), gave byte-identical `interactions.csv` and `final_ranking.csv` (`cmp`). `seed: 8` and no seed gave different scores (for example the first ligand −7.224 and −7.235 against −7.209 for seed 7). Smina and GNINA were not run; their runners pass `--seed` the same way. This shows repeatability for Vina on this input, not that every engine and machine repeats.

### Not done

- No `--seed` flag on `run` or `dock`: a YAML key is enough, and a second spelling would need the DD-365 shadowing care.
- AutoDock4 (always `seed pid time`) and rDock (no `-s`) are not seeded; each needs its own adapter change and evidence.
- Runs already published without a seed stay unrepeatable.
- The Vina seed does not fix the ligand preparation seed; that is `ligand_preparation.embedding_seed` (default 42).

**Related:** DD-387, DD-365, DD-058B, issue #429.


## DD-414 — [IMPLEMENTED] A run killed between a compound's interaction rows and its summary row is resumed with that compound's rows written twice, in `interactions.csv` and in `interactions.coordinates.csv`, and nothing says so

**Date:** 2026-10-21. **Status: IMPLEMENTED (option 3, see "Decision" at the end of this entry); the finding below was recorded first, unchanged.** It answers the first open question of `HANDOFF_2026-10-13_model_dataset_export.md` (whether a crash between the two output flushes makes resume duplicate rows). No file under the frozen list is touched.

### Finding

A compound is written in three steps: its rows to `interactions.csv`, the same rows' points to `interactions.coordinates.csv`, then its row to `interactions.summary.csv` (`InteractionDatasetWriter.write_records`, then `write_summary`; called in that order at `run_engine/coordinator.py:1095-1096` and `interactions_engine.py:1202-1203` and `1553-1554`). Resume decides what is done from the summary file alone (`resume.read_completed_candidates`; `coordinator.py:664` and `688`). A run killed after the first two steps and before the third leaves a compound with interaction rows and no summary row. The resumed run does not count it complete, processes it again, and appends its rows again. Nothing removes the first set: no code in `resume.py`, `validation.py`, `interaction_dataset.py` or the coordinator trims rows that have no summary entry (searched for orphan, truncate, trim).

Probe, on `origin/main` `37ae8b9`, with the real `InteractionDatasetWriter` and the real `read_completed_candidates` (`probe_orphan_rows.py`, outside version control in `/mnt/d/Research_works/Dock2MD/Claude/experiments/dd414_orphan_rows_probe_2026-10-21/`; run as `python -I probe_orphan_rows.py <tree>/src`): compound C0 written with its summary; compound C1 written without a summary and the writer closed; resume. `read_completed_candidates` returned `[0]`. Before the resume both files held 2 rows; after it, 3 in each, with identifiers `C0, C1, C1`. The two files stay the same length, so the pair check that `export-dataset` makes does not notice.

### What this does and does not show

- Shown: the writer and the resume reader leave a duplicate in both files for a compound interrupted in that window. That the coordinator then re-processes the compound follows from its skip rule (`index not in completed`), which was read, not run.
- Not shown: a real `kill -9` on a real run hitting the window. It is short (two small flushes), and between compounds the process spends its time in PLIP, so a kill is far more likely to land elsewhere. How often a real kill lands in it is not measured.
- Not measured: what a duplicated compound does downstream. Presence features (`features_binary.csv`) cannot change. Anything that counts rows, such as interaction counts or the points that `--pharmacophore` groups, would see that compound twice; whether any of them does was not run.
- Not a regression of DD-361: the interaction rows were duplicated the same way before the coordinates file existed; the file now repeats it.

### Options (the owner chooses; not implemented)

1. **Trim on resume.** When the writer opens for resume, drop rows of `interactions.csv` and `interactions.coordinates.csv` whose `(identifier, pose)` has no terminal row in the summary, then append. It rewrites the user's files, so it needs a write-to-temporary-then-replace step, and `(identifier, pose)` is not the resume identity (`candidate_index`; DD-045 allows the same identifier at two positions), so a duplicated identifier whose other copy completed would not be trimmed. Fixes the ordinary case only.
2. **Write the summary row first.** Reverse the order so that a summary row implies its rows. A kill then loses a compound's rows instead of duplicating them (the summary says done, the rows are missing), which is worse because it is silent. Rejected.
3. **Refuse the resume.** Detect rows with no summary entry at resume (the check `fingerprint_dataset` already makes for a finished dataset) and stop with the compound's identifier and the instruction to start a fresh run. No data is rewritten and nothing is silently wrong. Recommended: a refusal is the smaller change, matches "refuse, don't warn, when the wrong result survives", and costs the user a rerun only in the rare case.
4. **Document and leave.** State it in USAGE next to the resume paragraph. Leaves a wrong result possible with exit 0.

Recommendation: option 3. If a window this narrow is judged not worth even that, option 4 with the sentence in USAGE.

### Not done

- No real killed run, and no measurement of the downstream effect above.
- `candidate_index` is not on the interaction rows, so no option here can join on the resume identity without a new column, which `interactions.csv`'s exact header comparison on resume forbids (DD-361).

### Decision (2026-10-21): option 3, refuse the resume

Chosen on the owner's delegation through a read-only review ("ask a subagent all of these, and then act"), which picked option 3 for the reason given above: duplicated rows with exit 0 are a wrong result that survives, option 1 rewrites user files and still misses the DD-045 case, option 2 loses data silently, option 4 leaves the wrong result possible.

`InteractionDatasetWriter._open_for_resume` (`interaction_dataset.py`), the one place every resume validates the existing files before appending, now calls `_refuse_rows_without_summary` after the header checks. It collects the identifiers of every row in `interactions.summary.csv` whose status is not `failed`, and refuses with a `WriterError` when `interactions.csv` holds a row whose identifier is not among them. A failed compound writes no rows, so rows under an identifier whose only summary is `failed` come from a later attempt that was cut off. The match is on the identifier, not `(identifier, pose)`: `run` writes every analysed pose's rows but one summary row, for the representative pose (DD-134, `run_engine/pipeline.py:636` and `:712`), so with `poses_per_compound > 1` most rows have no summary row of their own pose. The first version of this change matched on `(identifier, pose)` and would have refused every such resume; the read-only review of PR #440 found it, by reading `pipeline.py` and reproducing it, before merge. The message names up to five identifiers with their row counts, says the previous run stopped between those rows and their summary row and that resuming would write them twice, and suggests a fresh run (`resume: 'never'`) or removing those rows from both files. Nothing is appended or rewritten. Only `interactions.csv` is scanned: the coordinates file is written after it, row for row, so an orphan there has one here too. No coordinator or dispatch code is touched; `InteractionsEngine` has no resume path, so the coordinator's resume is the only caller this reaches.

**Tests:** `tests/unit/test_dd414_resume_refuses_rows_without_summary.py`, with the real writer: the probe's case (C0 summarised, C1's rows written, killed) is refused and the three files are byte-identical afterwards; a cleanly stopped run with `ok`, `failed` (no rows) and `zero_interactions` compounds still resumes and appends; a multi-pose compound with rows for poses 3, 1 and 2 and one summary row for pose 3 (the shape `run` writes) resumes; rows under an identifier whose only summary row is `failed` are refused. With the call removed, the two refusal tests fail (`DID NOT RAISE`) and the two clean cases pass. The slow resume integration tests (`tests/integration/test_run_engine_resume.py`, `test_run_engine_retention_real.py`, `test_dd378_fingerprint_cli_resumed_summary.py`), which CI does not run, were run locally against this tree; see the PR.

**Still not done:** an identifier listed twice in the library (DD-045) whose other copy completed hides an orphan, as option 1 would have; detecting it needs `candidate_index` on interaction rows (see "Not done" above). No real killed run was made.

**Related:** DD-058E (the summary file as the resume ledger), DD-361, DD-362, DD-045, DD-133.

## DD-415 — [IMPLEMENTED] Amendment to DD-409, written after its first control failed and before any test compound is searched: the control also searches the docked pose, and a mean hit rate under 0.10 reads "unanswered"

**Date:** 2026-10-21. **Status: IMPLEMENTED as a specification amendment.** DD-409 is not edited; this entry changes two things in it, before any test compound's search, and says what stays. **Label: PRE-SPECIFIED, EXPLORATORY, ONE TARGET, AMENDED AFTER A FAILED CONTROL.** As for DD-409, pre-specified means that this text and the script that implements it are committed and pushed before the real run, which the commit history shows; the repository is private, so it is not pre-registered. The commit that carries this entry is the one the run records.

### Why an amendment, and what is disclosed

1. DD-409's validation 1 failed on 2026-10-21 (`EV-BENCH-268`, #433): a query written from `CHEMBL1081032`'s own pose-1 points was matched by none of its 50 ETKDGv3 conformers. A diagnostic then showed that the docked pose itself is matched by the same query and none of the conformers is. Per DD-409 the work stopped; no arm's score, no query for any fold and no search of any test compound had been computed.
2. This amendment is therefore made **after seeing a control fail**, and the first change below makes that control passable. That is disclosed here and in the result. It is not a tuning of the question: the control still has to be passed, and what it tests is changed from "Pharmit retrieves a conformer" to "Pharmit reads the query and the frame is right", which is what the diagnostic showed it was able to test.
3. After the failure, and before any query was searched, the one-number arms were checked against DD-370 using the labels and the two numbers only (`check_h_arm.py` on the D: side): the raw heavy-atom count reaches mean AUC 0.7281 over the 25 splits, DD-370's fitted RandomForest on the same number 0.7006 (it reproduces `EV-BENCH-265`'s 0.701); the negated Vina score 0.7459, the fitted form 0.6440. No pharmacophore point was read for this. The raw numbers are what DD-409 specifies ("one number per compound", AUC) and are the harder baselines, so **H and D stay the raw count and the negated score**, and DD-409's "0.70" is the fitted figure, not the baseline this test uses.

### Change 1: validation 1 searches the docked pose

DD-409's validation 1 is replaced by: a query built from one training active (`CHEMBL1081032`, the first training active of repeat 0 fold 0 with pose-1 points, at `--pharmacophore-min-support` 1.0) is searched against a database holding that compound's 50 conformers, 50 other compounds' conformers **and that compound's docked pose** (pose 1 from a re-docking, `<ID>__cPOSE`). The pose must be retrieved. The number of the compound's conformers retrieved is reported and is not a condition.

The pose is the re-docking of that compound with the DD-370 settings (Vina 1.2.5, exhaustiveness 8, `autobox_receptor` around E20); the DD-370 run's own poses were not kept. Its first acceptor point is 0.15 Å from the original run's point. File: `experiments/dd409_enrichment_2026-10-21/control_pose/CHEMBL1081032_pose1_redocked.sdf` on the D: side, sha256 `23f90830043e4c6cc94142ed714daf47f47ff987b4a2a094406539b2df97d39c`. Its chemistry is restored from the SMILES template and hydrogens are added with coordinates (Pharmit perceives aromatic features only on a molecule with explicit hydrogens). This control does not test the conformer path; the hit-rate floor below is what guards that.

If this control does not pass, the work stops again and nothing is read.

### Change 2: a hit-rate floor in how the result is read

Added to DD-409's list, after the degenerate-query rule (which is checked first): **low hit rate.** If the mean over the 25 splits of the share of test compounds that hit is **below 0.10**, the reading is "the query retrieves too few held-out compounds for its ranking to be read; the question is unanswered, not answered no". The AUCs, the hit rates and EF are still reported, the contrast is reported as descriptive, and nothing is concluded from its sign. Reason: with almost every compound tied at the bottom, P is close to 0.5 by construction and a negative P − H would describe the conformer set, not the query. The value 0.10 is a judgement made before any search of a test compound, with no data behind it; a floor of 0.05 or 0.20 would be as defensible, and the result will say that.

DD-409's remaining readings (evidence, no evidence, negative) apply only when the floor and the degenerate rule are both passed.

### What stays as DD-409 wrote it

The 399 compounds and their checksums; the 25 splits; the query rule and its defaults (support 0.5, at most 5 enabled, class radii, no direction vector); 50 ETKDGv3 conformers per test compound with seed 20261019 and the test compound's own docked pose not used; Pharmit as the matcher; arms P, H, D, S and their orientation as the script fixes them; the metric, the statistics and the corrected intervals; the label-scrambled control (DD-370's form: all labels permuted once with seed 20261099, one repeat); the primary contrast P − H; and "no threshold, seed, setting, arm or analysis choice may change after the result is seen". The toolchain is recorded with the result (RDKit, scikit-learn, the Pharmit binary's sha256), because conformer sets differ between RDKit versions.

### Not done by this entry

No search of any test compound has been run. Nothing is claimed about the query's ranking. The source confound and the one-target limit of DD-409 stand unchanged.

**Related:** DD-409, DD-385, DD-370, `EV-BENCH-265`, `EV-BENCH-268`.

## DD-416 — [IMPLEMENTED] `rank --config` applies `binding_requirements` and `complex_requirements`, and refuses the deprecated `eligibility`

**Date:** 2026-10-21. **Status: IMPLEMENTED.** Found as Colab finding F-37 while building the notebook's Stage 5 ranking form. Not frozen code: `rank_engine.py` and the `rank` CLI handler.

### Problem

`dock2md rank --config X.yaml` read only the `ranking:` section (plus the path, engine and receptor keys). The workflow templates put `binding_requirements` (a flat list of essential residues, `mode: filter | penalize`) and `complex_requirements` (an AND/OR tree) beside `ranking:`, and `run --config` and `interactions --config` apply them. `rank` accepted the same sections without a word and ignored them: `reconstruct_ranking_rows` hardcoded `interaction_eligibility_pass=True`, and `load_rank_config` never gave `_build_ranking` the penalize set, so `essential_residue_satisfaction` could not be used either. A user who wrote a must-contact filter got an ordinary-looking ranking with every compound in it.

Reproduced on main `fab12d5`: five smina-docked compounds, a filter on a residue no compound touches; `final_ranking.csv` was byte-identical to the run without the section, all five ranked, no warning.

### Decision

`rank --config` compiles the two sections with the functions `run` uses (`_compile_essential_residue_predicates`, `_compile_eligibility`), through one new function, `rank_engine.build_requirements`, and applies them:

- `binding_requirements` with `mode: filter`, and `complex_requirements`, give an eligibility expression. It is evaluated on each pose's fingerprint when the rows are rebuilt, the same evaluation `InteractionsEngine._append_ranking_row` does in `run`. A pose that fails it carries `interaction_eligibility_pass=false` and the reason, and its compound is reported ineligible instead of ranked. The representative pose is chosen by the primary metric as before, so a compound is judged on the pose `run` would have analysed.
- `binding_requirements` with `mode: penalize` gives the essential-residue set and passes it to `_build_ranking`, so the `essential_residue_satisfaction` metric works in `rank` too. Nobody is excluded.
- The requirements name receptor residues, so `rank` now needs `--receptor` (or `receptor:` in the config) when one is enabled, and refuses without it, naming the fix.
- Refused rather than ignored: both sections enabled at once (the rule `run` already has), a non-boolean `enabled`, an unknown key, and the deprecated `eligibility` spelling, which `rank` never read. This is the one place `rank` is stricter than `run --config`, which still accepts that spelling with a warning (`workflow_config/loader.py`); `rank` refuses it even when the section says `enabled: false`. A new behaviour decision, for the owner to confirm.
- A section with `enabled: false` changes nothing, as in `run`.
- The inline `--strategy` / `--metric` form has no requirements, as before; a `--config` given beside it still supplies them.

### Measured

The same five-compound repro with a hydrogen-bond requirement on one residue: 2 ranked, 3 ineligible, each with `missing feature A:SER203:hydrogen_bond`; without `--receptor`, a one-line refusal. Weighted ranking with per-residue weights, pocket coverage and a binder-similarity metric were also run through `rank --config` on the same data and ranked as configured (the notebook's Stage 5 relies on this).

### Tests

In `tests/unit/test_rank_engine.py`: the filter excludes the compounds that fail it, with the reason; an AND/OR `complex_requirements` tree is applied; `enabled: false` leaves the output identical to no section; `penalize` feeds `essential_residue_satisfaction` and excludes nobody; three refusals (both sections, `eligibility`, non-boolean `enabled`); the missing-receptor refusal; and the CLI path end to end (the same YAML with and without the filter gives different eligibility). All nine fail on the unfixed source (checked against a copy of origin/main's `src`) and pass with the change.

### Not done

- `loader.py` and `analysis_workflow_config.py` each carry their own copy of the section-compiling block. `rank` got a third, shorter one through `build_requirements`. Folding the three into one is a refactor of the `run` path and was not done here.
- No eligibility columns beyond the existing `interaction_eligibility_pass` and `interaction_eligibility_failure_reason`.
- Datasets ranked before this change with a requirements section in the YAML were ranked without it; they need re-ranking.

**Related:** DD-074A, DD-074B, DD-166, DD-186, DD-183, Colab FINDINGS F-37.

## DD-417 — [IMPLEMENTED] `export-dataset --pharmacophore` writes a query with fewer than three switched-on features, which Pharmit refuses to search, and neither warns nor says so on the card

**Date:** 2026-10-21. **Status: IMPLEMENTED (option 1, see "Decision" at the end of this entry); the finding below was recorded first, unchanged.** Found by the DD-409 run (`EV-BENCH-269`).

### Finding

DD-385 switches on the `--pharmacophore-max-enabled` best-supported features (default 5), but only among features that reach `--pharmacophore-min-support` (default 0.5); `build_pharmacophore` refuses only when no feature reaches it at all (`pharmacophore_query.py`, the "No pharmacophore feature is shared by at least ..." error). With a diverse active set only one or two features may reach 50%, and the query is then written with one or two points switched on. Pharmit's search refuses a query with fewer than three points ("Require at least three pharmacophore points", exit 255; seen while testing the local build, DD-409's script handles it as "unsearchable"). The export writes `pharmacophore.json`, the manifest records `features_enabled`, and the dataset card says only how many are "switched on"; neither the log nor the card says the query cannot be searched as written.

How often: in the DD-409 run, with the shipped defaults and 160 training actives per split, 17 of 25 splits had two switched-on features, 7 had three and 1 had four (`EV-BENCH-269`). The query is not unusable: the other features are written switched off, so a user can switch more on in Pharmit's interface (USAGE says so), and a query with two points can be a deliberate starting point. But a user who loads it and searches gets Pharmit's refusal with no hint from Dock2MD of why.

### Options (the owner chooses; not implemented)

1. **Warn, and say it on the card.** When fewer than three features are switched on, log a warning and add a card sentence: Pharmit needs at least three switched-on points; switch more on from the features written off, or lower `--pharmacophore-min-support`. Recommended: it changes no output file and no default, and the card is where a user of the file reads. A test pins the sentence for the 1-, 2- and 3-feature cases.
2. **Refuse** the export's pharmacophore step below three switched-on features. Rejected for now: it would stop an export whose other files are fine, and a two-point query is a legitimate start for a user who will add points.
3. **Raise the number switched on** by relaxing the support threshold until three are on. Rejected: it changes what the default means (DD-385, DD-409 use the shipped defaults), and the right threshold is a scientific choice.
4. **Document only** in USAGE. Leaves the silent case for anyone who does not read it.

### Not done

No code is changed. Whether Pharmit's public server applies the same minimum was not checked; the evidence is the locally built binary.

### Decision (2026-10-21): option 1, warn and say it on the card

Chosen on the owner's delegation through a read-only review ("ask a subagent all of these, and then act"). Its reason: a query with fewer than three points is not a wrong result that survives, because searching it fails loudly in Pharmit and gives no ranking that could be mistaken for a real one, and the switched-off features in the file let a user recover; what was missing is the explanation. Refusing (option 2) would stop an export whose other files are fine.

`export_model_dataset` (`model_dataset.py`) now logs a warning when fewer than `PHARMIT_MIN_ENABLED_POINTS` (3) features are switched on, giving the count switched on and written, and the dataset card gains a limitation: "Only N feature(s) are switched on, and Pharmit needs at least 3 to search. The query cannot be searched as written." It then names the setting that limited the query (`_unsearchable_query_remedy`, used by the warning and the card alike): when at least 3 were written and the cap `pharmacophore_max_enabled` (below 3) switched some off, it says to switch more on in Pharmit from the M written switched off or export again with `pharmacophore_max_enabled` of at least 3; when fewer than 3 were written under a cap of 3 or more, too few reached the support threshold, and it says to export again with a lower `pharmacophore_min_support`; when both apply, it names both, since either change alone still leaves fewer than three on (the review's re-check found this last case). The first version always advised the lower support, which cannot help when the cap is the limit; the review of PR #440 caught it before merge. `pharmacophore.json`, the manifest and every default are unchanged. The review also suggested a `searchable_in_pharmit` manifest field; not added, since a new output field was not part of option 1 and the manifest already records `features_enabled`.

**Tests:** `tests/unit/test_dd417_pharmacophore_unsearchable_query.py`, through `export_model_dataset` on a dataset written by the package's writer: 1 and 2 switched-on features warn once with the exact text, still write the query and put the sentence on the card; 3 say nothing; 3 written with `pharmacophore_max_enabled=2` point to the 1 switched off and to the cap, not to the support; 2 or 1 written with a cap of 1 or 2 name both settings.

**Related:** DD-385, DD-409, DD-415, `EV-BENCH-269`.

## DD-418 — [IMPLEMENTED] `md progress` on an OpenMM workspace says it cannot report the run, instead of "nothing in progress"

**Date:** 2026-10-21. **Status: IMPLEMENTED.** Colab finding F-38 (GPU checks of 2026-10-21, mirror `Dock2MD-colab` `colab/FINDINGS.md`, commit `40bb39c`). Changes `md_progress.py`, `cli/md.py` (the `md progress` handler and help text) and its paragraph in `docs/USAGE.md`. No frozen file.

### Problem

`dock2md md progress <workspace>` finds the active stage by looking for `sim/<stage>.log` without GROMACS's "Finished mdrun on rank" marker, and reads the planned extent from `sim/<stage>.mdp` (DD-069 amendment). The OpenMM engine writes neither: its stages leave `<stage>.state.csv`, `<stage>.chk`, `<stage>.state.xml` and the production `.dcd`. On a T4 the GPU session polled a 20 ps OpenMM run every 8 s for its whole 308 s; every poll after `sim/` existed (30 of 30, with and without `MPLBACKEND=Agg`) printed `No stage currently in progress (every known stage is either finished or has not started yet).` with exit 0 while em, nvt, npt and production ran. That reads as a finished or stalled run when it is a running one. `md_progress.py` and `_run_md_progress` were read on `origin/main` `d553bc2` and do only what the finding says.

### Decision

Before stage detection, `openmm_workspace_evidence` decides whether the workspace is an OpenMM run. First sign: `md.ledger.run_provenance.json`, which a fresh `md run` writes before its first stage (`md_run_orchestrator.py`, the `MDRunProvenance.capture(...).write` call), records `effective_config.engine: openmm` (the key exists since DD-325). Second sign, for a record older than that key or an unreadable one: `sim/` holds `*.state.csv` or `*.chk` files and no stage `.log` of either protocol's stage list. A workspace holds one engine's files (a resume across engines is refused, DD-325), so either sign is enough. On an OpenMM workspace the command prints, on stderr, that it is an OpenMM run and why it was recognised, that `md progress` reads GROMACS's `.log`/`.mdp` which OpenMM does not write, and where the run's state is: `md.ledger.csv` (a `running` row when a stage starts, `completed` when it ends, DD-076) and `sim/<stage>.state.csv` for nvt, npt and production (a row every `openmm.state_report_interval_steps` steps, columns `Step` and `Time (ps)`). Exit 1, as for a workspace with no `sim/`. A GROMACS workspace is handled exactly as before.

The Colab notebook's live progress line polls `md progress` only for `engine: gromacs` and reads stdout, so it is unaffected.

### Options not taken

- **Report OpenMM progress from the state CSV.** The last `Step`/`Time (ps)` row and the planned stage length (the provenance holds `protocol.*_length_ps`/`production_length_ns`/`timestep_fs` for v1) would give a real fraction and a rate. That is a feature, with its own questions (em writes no CSV; v2 stage names and lengths; replica workspaces; a resumed stage's truncated CSV, DD-371), and is left for its own entry. This entry only stops a wrong answer.
- **Keep exit 0 with the new message.** A status command that cannot answer should not look like one that answered; exit 1 matches the existing "no `sim/`" case.

### Tests

`tests/unit/test_dd418_md_progress_openmm_workspace.py`: an OpenMM record with an empty `sim/` (em running, the earliest moment) and one during production are refused with exit 1 and nothing on stdout; a record without `engine` falls back to the OpenMM files and names them; an unreadable record does not crash; a GROMACS run with a running `nvt.log` reports `Stage: nvt` as before; a stage `.log` beside a stray `*.state.csv` is still GROMACS; a finished GROMACS workspace still says nothing is in progress.

### Not done

- Not run against a real OpenMM run; the tests build the workspace files the finding and a real OpenMM workspace on disk (`experiments/VAL-004_1RA2/run_output_openmm/sim/`) show.
- A multi-replica workspace root has no `sim/` and still gets the existing "no `sim/`" message; pointing at a `replica_*` directory works as for GROMACS.

**Related:** DD-069 (amendment, the command), DD-325 (engine in the run record), DD-076 (ledger rows), DD-371, Colab F-38.

## DD-419 — [IMPLEMENTED] An `MPLBACKEND` inherited from a notebook kernel no longer kills the CLI when its module is missing

**Date:** 2026-10-21. **Status: IMPLEMENTED.** Colab finding F-35, addendum of the 2026-10-21 GPU checks (mirror `colab/FINDINGS.md`, commit `40bb39c`). New module `matplotlib_environment.py`, one call in `cli/__init__.py` `main()`. No frozen file.

### Problem

A Jupyter kernel sets `MPLBACKEND=module://matplotlib_inline.backend_inline`, and every `!dock2md ...` cell or `subprocess.run` from it inherits the variable. matplotlib refuses that value at import when `matplotlib_inline` is not installed (it maps the long name to the `inline` entry point, which then does not exist). On Colab's conda Python an OpenMM `dock2md md run` from a notebook cell exited 1 after `param/` and `prep/` were written, with `ValueError: Key backend: 'module://matplotlib_inline.backend_inline' is not a valid value for backend`, raised in `openmm_backend.py` `prepare` -> `openff.toolkit` -> `nagl_wrapper` -> `torchmetrics` -> `matplotlib`. The same command with `MPLBACKEND=Agg` completed. DD-373 covers only Dock2MD's own figure import (`analysis_figures.py`); this is a third-party import Dock2MD does not own, in the frozen OpenMM backend. The notebook's own helper calls already pass `Agg` (F-35's first fix); a user's own cell does not.

Reproduced locally: in the `dock2md-ci` env (matplotlib 3.10, no `matplotlib_inline`) a bare `import matplotlib` under that value fails with the same message; in the `dock2md` env, which has `matplotlib_inline`, it imports.

### Decision

`main()` calls `replace_unloadable_inherited_mplbackend()` right after DD-342's log filters, before the command runs. When `MPLBACKEND` starts with `module://` and the top-level package it names cannot be found (`importlib.util.find_spec`, which does not import it), the variable is set to `Agg` for this process and the tools it starts, and one INFO line says so, naming the replaced value. Any other value, including a findable `module://` backend and every named backend (`Agg`, `pdf`, `TkAgg`), is left alone. Only the top-level package is looked up because `find_spec` of a dotted name imports the parent, and `matplotlib_inline` imports matplotlib. `import dock2md.cli` loads neither matplotlib, openff, openmm nor MDAnalysis (checked), so the call runs before the first matplotlib import for every command and for both invocation forms.

It is safe for results because Dock2MD writes figures to files only and selects `Agg` itself wherever it plots (`analysis_figures.py`, `comparison_plots.py`); no Dock2MD command shows a window.

### Options not taken

- **Catch the error in `openmm_backend.prepare`.** Frozen code, and it would cover one import chain; any other library that imports matplotlib would fail the same way.
- **Always set `MPLBACKEND=Agg` in `main()`.** Simpler, but it would also override a deliberate, working setting for no gain; replacing only an unloadable inherited value is the narrower change.
- **Notebook only.** The notebook cannot reach a user's own `!dock2md` cell, which is the failing case.

### Tests

`tests/unit/test_dd419_inherited_mplbackend.py`: a missing `module://` package is replaced and the old value returned; a findable one, named backends, an empty and an unset variable are left alone; a second call changes nothing; `main()` applies it before the command; end to end, a child Python importing the real matplotlib under the inline value fails without the call (the control, `is not a valid value for backend`) and imports with backend `agg` with it. The end-to-end test skips where `matplotlib_inline` is installed, since nothing fails there.

### Not done

- Not re-run on Colab; the failing `md run` there was not repeated with this change.
- A bare backend name that is not available (for example `MPLBACKEND=inline` without `matplotlib_inline`) is not handled; it was not observed.

**Related:** DD-373, DD-342 (same placement), Colab F-35.

## DD-420 — [PROPOSED] `--pharmacophore` writes a `Hydrophobic` point on a single ligand carbon, where Pharmit perceives none; on two of four AChE compounds the query then fails or barely matches the pose it was built from

**Date:** 2026-10-21. **Status: PROPOSED. Finding only; nothing is changed by this entry and no fix is chosen.** Found by a single-complex A/B diagnosis of `EV-BENCH-268` that compared DD-385's query with Pharmit's own structure-derived query from the same docked pose and receptor; the measurements are `EV-BENCH-270`. No file under the frozen list is touched.

### Finding

DD-385 writes each interaction point class to the Pharmit class of the same name (`PHARMIT_CLASS`, `pharmacophore_query.py:43`) at the position DD-361 records (`pharmacophore_query.py:237`). For a hydrophobic contact, DD-361 records PLIP's two atoms, so the ligand-side point is **one carbon atom** (DD-361, "hydrophobic contact, halogen bond: the two atoms"). A feature centre is that point, or a mean of the points clustered within 1.5 Å (`pharmacophore_query.py:255`), with a radius floored at 1.0 Å (`RADIUS_FLOOR`, line 53).

Pharmit does not perceive hydrophobic features on atoms. It matches SMARTS for rings, branched terminals and chain fragments and clusters the resulting group centroids at 2.0 Å (`pharmarec.cpp:76`, `:104`, `clusterPoints` at `:506`). A database molecule is matched only by the features Pharmit perceives on it, within the query point's radius (`pharminfo.cpp`, `ReducedFeature::matches`).

As a result, a DD-385 `Hydrophobic` point can lie farther than its radius from every hydrophobic feature Pharmit perceives on the molecule the point came from.

### Measured (`EV-BENCH-270`; AChE 4EY7, local Pharmit `49d2c0a`)

Distance from each switched-on DD-385 feature to the nearest same-class feature Pharmit perceives on the same docked pose:

| compound | aromatic | H-bond | hydrophobic | own pose retrieved |
|---|---|---|---|---|
| CHEMBL1081032 | 0.05, 0.05 Å | 0.06–0.25 Å | none switched on | yes |
| CHEMBL3585779 | 0.08, 0.24 Å | 0.06–0.08 Å | none switched on | yes |
| CHEMBL140476 | 0.05, 0.09 Å | — | **1.13, 1.41, 1.47 Å** | yes, but only through a shifted alignment |
| CHEMBL2007996 | 0.07, 0.08 Å | — | **1.33, 1.41, 1.44 Å** | **no** |

**CHEMBL2007996 (0 rotatable bonds).** This is the clean self-consistency failure.

- The single-compound query (`min_support=1.0`) does not retrieve the docked pose it was built from, and retrieves 0 of the compound's 50 ETKDGv3 conformers.
- Dropping either of two hydrophobic features (A2 or A3) restores the pose.
- A superposition check that does not use Pharmit places all five feature sites within their radii on **all 50** conformers, so this is not conformer coverage.
- Pharmit's own query from the same pose and receptor retrieves the pose and 50/50 conformers.

**CHEMBL140476 (0 rotatable bonds).** This is supporting evidence, not a second clean failure.

- CHEMBL140476 is CHEMBL2007996 with its stereocentres unspecified.
- The query retrieves the pose, but at alignment RMSD 0.66 Å, against 0.10 Å or less for the other compounds and 0.0006 Å for Pharmit's own query.
- It retrieves 22/50 conformers, although all 50 fit geometrically.

**Why it showed on these two and not the others.** Switched-on features are chosen by support, then by class name (`pharmacophore_query.py:289-309`). At equal support, `Hydrophobic` sorts after `Aromatic`, `HydrogenAcceptor` and `HydrogenDonor`.

- CHEMBL1081032 and CHEMBL3585779 had five aromatic or H-bond features, so no hydrophobic feature was switched on.
- The two tacrine-like compounds had two aromatics and no H-bond points, so three hydrophobics were switched on.
- The tie-break is incidental: the entry that wrote it, DD-385, does not discuss it.

### What this does and does not show

- **Shown.**
  - On one target, a DD-385 hydrophobic feature can sit 1.1–1.5 Å from any hydrophobic feature Pharmit perceives on the source pose.
  - When three such features are switched on, the query can miss its own source pose.
  - Aromatic and H-bond features do not have this problem in the four compounds: 0.05–0.25 Å.
- **Not shown.**
  - How often this happens in DD-385's consensus queries over many compounds (`--pharmacophore` with the shipped `min_support=0.5`), where a hydrophobic centre averages many compounds' carbon atoms. EV-BENCH-269 (PR #438) is the run where it would matter.
  - Any effect on screening or enrichment.
  - Any target other than AChE.
  - Two of the four compounds are stereo variants of one scaffold.
- **Not this entry.**
  - The conformer-coverage failure of `EV-BENCH-268` is a separate effect and is not resolved by any option below. It recurs in both arms for the two flexible compounds (6 and 8 rotatable bonds).
  - The svector observation in `EV-BENCH-270`: with `vector_on: 1`, a pose-derived H-bond vector rejects the source pose beyond about 60° from the atom's own direction. This is Pharmit's design, it applies to Pharmit's own interaction query too, and DD-385 writes `vector_on: 0`.

### Options (the owner chooses; none tested)

1. **Snap a hydrophobic centre to the Pharmit-style group it belongs to.** Re-perceive the ligand's hydrophobic groups and move the point to the group centroid. This needs the ligand structure at export time, which `export-dataset` does not read today. It is the closest to Pharmit's semantics.
2. **Write hydrophobic features switched off.** Keep them in the query, but never among the enabled ones (DD-385 already writes the rest switched off for the user to enable). This is the smallest change. With fewer than three other features, it makes DD-417's under-three-features case more frequent.
3. **Widen the hydrophobic radius,** for example to 1.5 Å, the cap. This is the cheapest, but it loosens every hydrophobic feature and admits more unrelated compounds. The false-positive cost is unmeasured.
4. **Document and leave.** State it in USAGE next to the conformer caveat of PR #435.

Whichever is chosen, a regression check should come first:

- It should reproduce the failure on the current code: CHEMBL2007996's single-compound query does not retrieve its own pose.
- It should show that the fix restores source-pose retrieval.
- It should report retrievals of other compounds before and after, so a fix that matches more of everything is visible.

### Not done

- No consensus-query measurement and no enrichment.
- No change to `pharmacophore_query.py`, its tests or USAGE.
- No check of other Pharmit versions (only the local build `49d2c0a`) or of the hosted service.

**Related:** DD-385, DD-361, DD-409, DD-415, DD-417, `EV-BENCH-268`, `EV-BENCH-270`, PR #435.

### Regression check (2026-10-22, `EV-BENCH-271`). Still PROPOSED; no option is chosen.

The check this entry asked for was run on 120 AChE compounds drawn from DD-370's selection. It used a plan and a reading rule written before any docking or search. The plan is a local file, so the check is pre-specified, not pre-registered. The 120 were re-docked on `origin/main` `be2accc` source; 99 entered the analysis. Each compound's single-compound query had to retrieve its own pose from a Pharmit database of all 99 poses. The arms are the options above:

- A0 is the shipped query (option 4 is A0).
- A1 snaps each hydrophobic to the nearest Pharmit-perceived hydrophobic. It is an oracle: it reads Pharmit's own perception.
- A1b is A1 plus a merge of hydrophobics that land on one centroid. It is also an oracle, and it was added after the named control (see below), before any population search.
- A2 is option 2.
- A3 is option 3 at 1.5 Å; A4 uses 2.0 Å.

On the 78 queries where A0 switched on at least one hydrophobic, self-retrieval was:

- A0: 17%. This reproduces the defect beyond EV-BENCH-270's two compounds.
- A1: 46%.
- **A1b: 82%,** with searchable queries down from 100% to 97%.
- A2: 62% of the 68% that stay searchable. A third of these queries fall below Pharmit's three-point minimum.
- A3: 41%.
- A4: 45%.

The 21 queries with no hydrophobic switched on retrieve their own pose 62% of the time.

Read by the plan's rule:

- **Only A1b fixes the defect.** It is within 5 points of 62% on that subset, and searchability falls by less than 5 points.
- A1b does not meet the rule's specificity clause by the letter. The clause allows a median of other compounds returned up to twice A0's, but A0's median is 0, and A1b's is 1. A1b's mean rises from 1.15 to 9.11, partly because merged points free switched-on slots that are not refilled.
- A2 fails on searchability. A3 and A4 fail on retrieval.

The named control, CHEMBL2007996, shows why snapping alone fails. Two of PLIP's hydrophobic carbons lie on one ring and snap to the same Pharmit centroid. Pharmit matches query points to distinct features, so the query cannot match. The radius arms retrieve this control but not the population. With radius 1.5 Å, 18 misses have every point within its radius, which is the same one-to-one effect.

**What this means for the options.**

- Option 1 is the only one the evidence supports, and only in the snap-and-merge form.
- Neither export-only option (2, 3) fixes the defect.
- Option 1 needs the ligand's structure where PLIP runs, because `export-dataset` reads no structure. It is a run-time change to the DD-361 coordinates sidecar, which makes it Lane 3.
- The oracle bounds what a reimplementation of Pharmit's grouping could reach. The rise in other compounds returned is a cost the owner weighs.
- Option 3 is a cheap partial mitigation: own-pose retrieval goes from 17% to 41%. Option 4 remains the no-code choice.

**Second finding from the same check: DD-422.** The 62% baseline for non-hydrophobic queries is itself held down by a different class mismatch. Aromatic points are written on planar rings that are not aromatic. A1b's remaining misses are mostly that: 17 of 22. A run-time sidecar change can carry both corrections.

### Addendum (2026-10-25): option 1 was implemented without the oracle and evaluated -- it failed, and the cheaper options were already measured as partial

DD-424 implemented this entry's option 1 together with DD-422's option 1, as the one combined run-time correction the owner chose on 2026-10-22, and evaluated it as `EV-BENCH-272`. **It failed on the first draw and is not shipped**; none of it is on `main` -- the code lives only on `feat/dd424-pharmacophore-feature-correction` at `945c3a0` (PR #443, closed unmerged).

The numbers that belong to this entry:

- **Snapping without the oracle still fails G6.** Other compounds returned per query average 1.15 for the shipped code and 7.83 for the correction, against a limit of 5.0. The hydrophobic correction on its own, without DD-422's ring change, gives **5.68**. So option 1 does not recover enough specificity unless it also merges the points that land on one centroid -- the A1b form above, which the oracle run reached and a reimplementation did not.
- **G1 fails on the letter.** With the correction the default export of a 115-compound one-target set refuses ("No pharmacophore feature is shared by at least 50%"): moving each hydrophobic contact to its group's centre spreads the clusters, so the best feature reaches 45%. Only 15 points were left out as non-aromatic rings, so the cause is this entry's side, not DD-422's.
- **The cheaper options were already measured, and neither meets the rule.** A2 (option 2) falls below Pharmit's three-point minimum on a third of the queries it keeps. A3 (option 3 at 1.5 A) lifts own-pose retrieval from 17% to 41%, which is a real partial mitigation but still short of the ~62% the rule asks, and A4 (2.0 A) is no better. Neither export-only option fixes the defect: the radius arms retrieve the named control but not the population, because a wider radius does not remove the one-to-one constraint that makes two points on one ring snap to the same centroid unmatchable.

So the measured position is: option 1 works only in the snap-and-merge form, which the evaluation showed a reimplementation cannot reach; option 3 is a cheap partial mitigation that does not meet the frozen rule; option 4 is the no-code choice and is already documented (USAGE and the dataset card, DD-428), which is why this entry stays PROPOSED with a measured limit rather than a fix.

The remaining decision for the owner is therefore not "which fix" but **whether to fund an iteration at all**: a new written addendum and a fresh held-out draw, because the held-out draw's result has already been seen (Addendum 1 of `PHARMACOPHORE_FEATURE_FIX_ACCEPTANCE_CRITERIA.md`). Option 2 is unchanged and untested on its own. Nothing on `main` changes either way.

**Related:** DD-385, DD-361, DD-409, DD-415, DD-417, DD-422, DD-424, DD-428, `EV-BENCH-268`, `EV-BENCH-270`, `EV-BENCH-271`, `EV-BENCH-272`, PR #435.

## DD-421 — [IMPLEMENTED] `fingerprint`, `rank` and `export-dataset` refused every `run` made with `interactions.poses_per_compound` above 1

**Date:** 2026-10-21. **Status: IMPLEMENTED (option 1 below; merging the PR is the owner's acceptance).** Found by a usability audit of `export-dataset` (prompted by an external review that asked whether the bundle is convenient for a model builder, including how several poses of one compound are handled).

### Finding

DD-134 made `run` analyse the top N poses (`interactions.poses_per_compound`, exposed in `workflow_advanced.yaml`) and, on purpose, kept one summary row per compound, for the representative pose: `interactions.csv` holds every analysed pose's rows, pose-labelled (`run_engine/pipeline.py`, the DD-134 comment before `ProcessingSummaryRecord`; USAGE "Analyzing more than one pose per compound"). The shared reader `build_fingerprints` (`fingerprint_dataset.py`) refuses any (identifier, pose) with interaction rows and no summary row of its own pose, so it refused every pose but the representative. Every command that reads a finished run through it failed on such a run's own output:

- `dock2md export-dataset` exit 1, `dock2md fingerprint` exit 1, `dock2md rank` exit 1, each with "Interaction rows exist for identifier 'CHEMBL1081032' pose 2, but no matching entry exists in the summary CSV." Reproduced on a real run (3 AChE compounds, VAL-010_4EY7_E20 receptor, DD-370's settings plus `poses_per_compound: 3`; `run` exit 0), at origin/main `be2accc`. Evidence on the D: side: `experiments/export_usability_2026-10-21/multipose/`.
- The same reader also serves `screen`, `profile-template` and a reference compound loaded from an earlier run's files (`workflow_config/reference_compound.py`). The first two run their own interactions stage first; none of the three was checked against a multi-pose run.

The refusal is loud, so no wrong result came of it, but a shipped option and the commands that read its output could not be used together, and USAGE's statement that standalone `rank` reproduces `run`'s ranking did not hold for it. DD-414's review (PR #440) met the same layout from the writer's side and matched on the identifier for that reason; the reader was not revisited then.

### Options

1. **Accept the other poses in the reader; let each caller say whether it wants them.** Rows of another pose of an identifier whose summary row is `ok` or `zero_interactions` are DD-134 pose-level rows, not orphans. They are validated like any row; compound-level callers get the representative alone, as `run` ranks it, and `export-dataset` gets every pose. Chosen.
2. **Write one summary row per analysed pose in `run`.** Rejected: it reverses DD-134's deliberate choice, changes what `summary.csv`, ranking and resume read, and would leave every multi-pose run already written unreadable.
3. **Refuse `poses_per_compound > 1` with a message, or document the incompatibility.** Rejected: it keeps a shipped option that nothing downstream can read.

### Decision: option 1

`build_fingerprints` gains a keyword `pose_level` (default False). An (identifier, pose) with rows and no summary row is still refused unless the identifier has a summary row with status `ok` or `zero_interactions`; rows under an identifier with no summary row, or a `failed` one, are refused as before. The other poses' rows go through the same per-row validation as any pose (`_row_features`, the loop moved out unchanged, then `_consistent_row_provenance` and the per-pose score check), whether or not they are returned, so a malformed row in pose 3 still stops every command. No interaction count is checked for them: no summary row declares one. With `pose_level=False` they are left out with one INFO line giving how many poses of how many compounds; with True they are returned as their own fingerprints, each with its own docking score from its rows.

Only `export_model_dataset` passes True. `compounds.csv` gets a row per analysed pose: the representative's from its summary row as before, the others built from their fingerprint (status `ok`, their own row count, feature count and score) and the compound's summary row (`heavy_atom_count`), with the compound's labels, SMILES and scaffold. A new last column `representative` is 1 for a row from a summary row, 0 for another analysed pose, blank for a compound with no pose. The card says so, says a non-representative pose with no interaction leaves no record in the run and so has no row, and says combining a compound's poses is a modelling choice the export does not make. `rank`, `fingerprint`, `screen` and the reference loaders keep the default, so they describe each compound by its representative pose, as `run` does.

On the real run above, with this change: `export-dataset` exit 0, 9 rows (3 compounds by 3 poses, `representative` 1/0/0, each pose's own Vina score), 9 matrix rows; `fingerprint` exit 0 with 3 fingerprints and the INFO line naming 6 poses of 3 compounds; `rank` exit 0 and its `final_ranking.csv` byte-identical to `run`'s (`cmp`).

Also on the card, from the same audit: a blank `murcko_scaffold` (no ring) is not a shared scaffold, so each such compound needs its own group in a scaffold split (4 of 399 rows in DD-370's export; a naive group-by puts them in one group).

### Not done

- `fingerprint` and `screen` do not get a pose-level mode: their outputs are compound-level, and whether a user wants every pose there is a separate question.
- A non-representative pose with zero interactions is not represented anywhere in the run; giving it a row would need the run to record which poses were analysed, which it does not.
- The pharmacophore population stays "pose 1 of each compound" (DD-385); for a GNINA run ranked by a CNN score the representative need not be pose 1. Not changed here.

**Tests:** `tests/unit/test_dd421_multipose_run_output_is_readable.py`, on a dataset written by the package's writer as `run` writes it (one summary row per compound, three poses): the default returns the representatives and logs the count; `pose_level=True` returns all six with their own scores; a malformed row in a left-out pose is still refused; rows under an identifier with no summary row, or a failed one, are still refused; `rank`'s reader ranks one row per compound from the representative; `export-dataset` writes a row per pose with `representative` and the card sentence. `test_dd404_model_dataset_template.py` pins the new last column.

**Related:** DD-134, DD-362, DD-404, DD-414, DD-186.
### Addendum (2026-10-22): review before merge

Two questions were asked before merging.

**Is "representative" the same pose in every command?** For `rank`, `fingerprint` and `export-dataset`'s `representative` column, yes: all three read the pose from the compound's one summary row, which `run` writes for `cohort[0]` (`pipeline.py:523`). The pharmacophore is the exception, by an earlier decision (DD-385; DD-403's "pose 1, not the ranked pose" for `md_simulation`, kept by DD-404). It uses pose 1, the engine's first pose. A compound with no pose-1 rows dropped out of it silently. That is DD-423, fixed alongside this.

**Is the byte-identical ranking pinned against a stable baseline?** It was a one-off `cmp`. The real 3-compound run's output is now a test fixture (`tests/fixtures/dd421_multipose_run/`, unedited, with a provenance README). `test_rank_rebuilds_the_real_runs_own_ranking_byte_for_byte` runs `dock2md rank` on it and compares the result with the `final_ranking.csv` that `run` wrote, byte for byte.

## DD-422 — [PROPOSED] `--pharmacophore` writes an `Aromatic` point on planar rings that are not aromatic, which Pharmit never perceives as aromatic; the query then misses its own pose

**Date:** 2026-10-22. **Status: PROPOSED. Finding only; nothing is changed by this entry and no fix is chosen.** Found while explaining the misses of the DD-420 regression check (`EV-BENCH-271`). No file under the frozen list is touched.

### Finding

PLIP perceives the rings for π-stacking and π-cation contacts in `find_rings` (PLIP 2.x, `plip/structure/preparation.py:599-618`). Its own docstring sets the rule: rings "have to be sufficiently planar OR be detected by OpenBabel as aromatic". A 5- or 6-membered ring whose atom normals agree within 5° (`ring_is_planar`) counts, aromatic or not. This is PLIP's design.

Dock2MD then gives the ligand side of every π-stacking contact `ligand_feature="aromatic"` (DD-361, `plip_runner.py:886`). The same goes for a π-cation contact whose ring is on the ligand (`:906`). DD-385 maps `aromatic` to Pharmit's `Aromatic` class (`pharmacophore_query.py:47`).

Pharmit perceives `Aromatic` only on aromatic rings (SMARTS `a1aaaaa1`, `a1aaaa1`, `pharmarec.cpp:51-52`). So a point on a planar non-aromatic ring has no Pharmit feature to match on any molecule, including the one it came from.

### Measured (`EV-BENCH-271`; AChE 4EY7, 99 compounds, local Pharmit `49d2c0a`)

> **Correction (2026-10-22, DD-425).** The poses below were loaded by DD-415's loader, which put tacrine's aromatic bonds on the saturated ring in 6 compounds. In those 6, PLIP's point was on the benzo ring, which is aromatic. The finding holds for 12 of the 18 points, and "the saturated ring of tacrine-like compounds (7)" is 1 (a quinone). With Dock2MD's own reconstruction, the shipped queries without a hydrophobic retrieve 27/30 of their own poses (`EV-BENCH-272`), so the miss counts below overstate this finding. They are left as measured.

- 18 of the 159 `Aromatic` features in the 99 single-compound queries sit on the centroid (0.00 Å) of a ring that RDKit, on the same pose, does not perceive as aromatic. They come from 18 compounds, and all 18 were switched on. The nearest Pharmit-perceived aromatic is 2.1–2.5 Å away, about the spacing of fused-ring centroids, or there is none.
- The rings involved:
  - the saturated ring of tacrine-like compounds (7 compounds);
  - the dicarbonyl five-membered ring of isatins (3);
  - oxindole-type lactam rings (3);
  - one each of: a lactone, a methylenedioxy, a barbiturate, a dihydropyridine and a 2H-chromene ring.
- Every query carrying one fails to retrieve its own pose. Among the 21 queries with no hydrophobic switched on, these points cause 7 of the 8 misses; the eighth is an H-bond acceptor. They also cause 17 of the 22 misses left once DD-420's hydrophobics are corrected by the oracle.

### What this does and does not show

- **Shown.** On one target, about one compound in five gets a switched-on aromatic feature that cannot match itself. The cause is a class-semantics mismatch between PLIP and Pharmit, which DD-385's mapping passes through.
- **Not shown.**
  - Consensus queries, screening or enrichment.
  - Other targets.
  - Whether the π-stacking contacts themselves are physically meaningful. That is PLIP's call, and the interaction rows and fingerprints keep PLIP's `pi_stacking` type unchanged.
  - The sidecar's `ligand_feature="aromatic"` label is also loose for these rings. Only the Pharmit query consumes it as a class.

### Options (the owner chooses; none tested)

1. **Record the ring's aromaticity at run time.** `plip_runner` has the structure PLIP read, so it can record whether the ring's atoms are aromatic, in the DD-361 sidecar. The export would then leave non-aromatic rings out of the Pharmit query, and count them as it does halogen and metal points. Alternatively it could map them to `Hydrophobic`, which Pharmit's ring SMARTS may cover; that is unmeasured. This is a schema change, Lane 3. It fits the same change as DD-420 option 1, which also needs the ligand structure at run time.
2. **Document and leave.** A USAGE sentence next to DD-420's.

No export-only option exists: `export-dataset` reads no structure, and the interaction rows do not say whether a ring is aromatic.

### Addendum (2026-10-25): option 1 was implemented and evaluated -- it failed on the first draw

DD-424 implemented this entry's option 1 together with DD-420's option 1 and evaluated the pair as `EV-BENCH-272`. **The evaluation failed on the first draw and nothing was shipped**; none of it is on `main` -- the code lives only on `feat/dd424-pharmacophore-feature-correction` at `945c3a0` (PR #443, closed unmerged).

What the evaluation attributes to this entry is small and separable: leaving the non-aromatic rings out of the query took **15 points** out of the export, and the evaluation records that as *not* the cause of the G1 refusal, which came from the hydrophobic side spreading the clusters (DD-420's addendum has that figure). The G6 failure is likewise attributed to the hydrophobic correction. Because the two entries' option 1 ran as one change, this entry's option 1 has not been measured on its own.

Option 2 -- a USAGE sentence next to DD-420's -- **is already done**: USAGE and the dataset card both state that an `Aromatic` point can sit on a planar ring that is not aromatic (DD-428). Option 1 needs a new written addendum and a fresh held-out draw to be tried again, for the reason given in DD-420's addendum. Nothing on `main` changes either way.

**Related:** DD-420, DD-385, DD-361, DD-424, DD-428, `EV-BENCH-270`, `EV-BENCH-271`, `EV-BENCH-272`.

## DD-423 — [IMPLEMENTED] `export-dataset --pharmacophore` silently left out a compound with no pose-1 rows

**Date:** 2026-10-22. **Status: IMPLEMENTED.** Found while reviewing DD-421 (above).

### Finding

DD-385 builds the pharmacophore from **pose 1** of each compound. `build_pharmacophore` keeps only rows with `pose == "1"` (`pharmacophore_query.py:228`), and the export's population is the compounds with a pose-1 fingerprint (`model_dataset.py`). Pose 1 is the engine's first pose, while the run's representative is the best pose by the primary metric (DD-134 `select_pose_cohort`). The two differ wherever the engine's order is not the ranking's order. For example, GNINA writes poses in CNNscore order (`docking_engine_adapter.py:320-327`), so a GNINA run ranked by `minimizedAffinity` can have a representative at pose 3.

- **One pose analysed.** Only that pose is in `interactions.csv`, so the compound has no pose 1. It left the pharmacophore population with no warning, no count and no name, and the manifest's `population_rule` still read "pose 1 of every compound…".
- **Several poses analysed (DD-421).** The cohort need not contain pose 1 either, so the same thing happens.

**What the files can and cannot say.** A compound reaches this count only if its representative was analysed: a failed representative fails the whole compound, so it is never in the population. A missing pose-1 row then has three possible causes. Pose 1 was not in the analysed cohort; or it was analysed beside the representative and its reconstruction failed (logged, pose skipped); or PLIP found no interaction for it. `run` writes no row for a non-representative pose in any of these cases, so the files cannot tell them apart. The warning and the rule therefore say "no pose-1 rows" and list the possible causes. They do not claim pose 1 was not analysed.

### Decision

Keep pose 1, as DD-385 and DD-403 (for `md_simulation`, kept by DD-404) chose. Do not let a compound vanish unreported. The export now:

- counts the compounds that are eligible for the population (in the matrix and, with activity files, labelled active) but have no pose-1 rows in `interactions.csv`;
- logs a warning naming them (up to five) and pointing at `representative` in `compounds.csv`;
- appends the count and names to `population_rule`, which the manifest and the card print.

Nothing else changes. Population, features and files are as before. USAGE says pose 1 need not be the ranked pose.

Switching the population to the representative pose was weighed and left for the owner. It would change which pose MD is run on (DD-403 ties the two together) and which points every existing query is built from. That is a behaviour change, not a fix.

### Tests

`test_compounds_without_a_pose_1_are_named_not_silently_left_out_of_the_pharmacophore` uses two compounds, one of them with only pose 3 analysed. It checks the warning, the manifest's population (1) and rule, and the card.

**Related:** DD-385, DD-421, DD-134, DD-403, DD-404.


## DD-424 — [FAILED EVALUATION] Pharmit-compatible pharmacophore points: hydrophobic contacts at their Pharmit group's centre, planar non-aromatic rings left out (DD-420 option 1, DD-422 option 1)

**Date:** 2026-10-22. **Status: FAILED EVALUATION; not shipped.** The code described below exists only on branch `feat/dd424-pharmacophore-feature-correction` at `945c3a0` (PR #443, closed unmerged); none of it is on `main`. It was to ship only if it passed `docs/PHARMACOPHORE_FEATURE_FIX_ACCEPTANCE_CRITERIA.md`, whose gating criteria (G0-G7) and order of events were frozen before the code existed. This entry was carried to `main` with the evaluation (2026-10-23) so that the records citing DD-424 resolve.

**Evaluation outcome (2026-10-22, `EV-BENCH-272`): it failed on the first draw, so under the stop rule it is not shipped.** G6 (specificity) fails, and G1 fails on the letter because the default export refused. On the held-out draw, I's run was docked and its export refused the same way (116 compounds); nothing of it was searched. That refusal is a held-out result that has been seen, so by Addendum 1 any change to I voids G7 on this draw: an iteration needs a new addendum and a new held-out draw. See "Evaluation" below.

### Decision

The owner chose, on 2026-10-22, one combined run-time correction of DD-420 and DD-422, implemented here.

- **Perception.** `pharmacophore_perception.py` perceives the ligand the way Pharmit does. It works on the reconstructed ligand at its docked coordinates, with its own bond orders. The ligand's RDKit molecule gets the posed coordinates and is read by Open Babel from a molblock, as Pharmit reads an SD file.
  - **Hydrophobic groups.** Pharmit's 15 hydrophobic SMARTS (verbatim from `pharmarec.cpp` at `49d2c0a`, under its BSD-3 option, with attribution) give one point per unique match at the mean of its atoms. These points are clustered as Pharmit's `clusterPoints` does at 2.0 Å.
  - **Aromatic atoms.** Taken from Open Babel's perception of the same molecule.
  - Pharmit itself is never run.
- **Annotation.** `annotate_ligand_features` runs where a reconstructed `Complex` is analysed: `run`, and `interactions` on docking output. Ligand atom ids are serials of the file PLIP read (contract A), and ligand atom k has serial `len(protein.atoms) + 2 + k` (`first_ligand_serial`).
  - A hydrophobic contact gets the label of the group its atom belongs to (`H1`, …), and that group's centre. When the atom is in several groups, the nearest centre is used. It gets `none` when the atom belongs to no group.
  - A point whose ligand feature is a ring gets `ring_aromatic` `1` or `0`.
  - A ligand without an RDKit molecule matching its atoms is left blank, unannotated. Examples are MOL2 inputs and analysed complex files with heavy-atom chemistry only.
- **Schema.** The DD-361 sidecar gains five columns at the end: `hydrophobic_group`, `group_x/y/z` and `ring_aromatic`.
  - `interactions.csv` and the summary are unchanged, so fingerprints, matrices and ranking cannot change.
  - A resume onto a sidecar from before DD-424 is refused with its own message. One file would otherwise hold two point representations.
- **Export.**
  - `pharmacophore_points.csv` keeps each point at the position PLIP recorded and gains the five columns plus `pharmit_point`. Its values are `point`, `group_centre`, `no_group` and `non_aromatic_ring`; it is blank for coordinates from before DD-424.
  - `build_pharmacophore` uses the group centre for `group_centre`, and leaves out and counts `no_group` and `non_aromatic_ring`.
  - Contacts of one group land on one position, so the existing per-compound clustering makes them one feature. This is the merge the EV-BENCH-271 oracle needed.
  - Coordinates from before DD-424 are exported exactly as before. A unit test shows the query equals that of an unannotated file. The export warns, and the manifest (`representation`) and the card say so.
- **Provenance.**
  - Each perception records `pharmit_perception` with `PERCEPTION_VERSION` (`dd424-pharmit-49d2c0a-v1`) through `record_external_use`. So `run_manifest.json`'s dependency versions name the perception, and `CITATION.txt` credits Pharmit for the patterns.
  - The dataset manifest records the representation and the `pharmit_point` counts.
  - The resume provenance file (`*.run_provenance.json`, resume compatibility) is not touched. The criteria's "the run's provenance records the perception's name and version" is met by the run manifest's dependency record above.

### Development evidence (not the gating evaluation)

- **Perception against Pharmit.** On all 99 EV-BENCH-271 poses, the perception's hydrophobic groups and aromatic rings equal Pharmit's own perception of the same files, compound by compound: same counts, every centre within 0.01 Å. The script is `pharm_fix_dev_2026-10-22/perception_vs_pharmit.py`.
- **Open Babel versions.** This agreement holds with Dock2MD's Open Babel 3.1.0, against Pharmit's build with 3.2.1.
- **Perceiving on PLIP's molecule fails.** A first prototype perceived on PLIP's own Open Babel molecule, read from the PDB without bond orders. It missed 2 of CHEMBL2007996's 5 groups, because it read an aromatic ring as non-aromatic. That is why the perception uses the reconstructed ligand.
- **Named control.** CHEMBL2007996 through `run` on this branch:
  - two PLIP carbons land on group H2, one on H5, and two sp3 carbons in no group are left out;
  - the single-compound query (two aromatic and two hydrophobic features) retrieves the pose and 50/50 conformers from round 2's database;
  - it also retrieves conformers of 21 other compounds, a specificity cost the evaluation measures (G6).

### Tests

`tests/unit/test_dd424_pharmit_compatible_points.py` covers:

- Hydrophobic groups and aromatic rings equal Pharmit's recorded perception on four fixture poses (`tests/fixtures/dd424_pharmit_perception/`, with README): the named control, a tacrine dimer, an isatin and a flexible compound.
- Annotation: two contacts of one group share its label and centre; an atom in no group is `none`; a saturated ring is `0`.
- An unperceivable ligand and foreign ids are left unannotated.
- The export places hydrophobics at group centres, leaves out and counts the unmatchable points, and records the representation.
- A pre-DD-424 sidecar exports exactly as an unannotated one and says so.
- A resume onto it is refused.
- `interactions.csv` rows are unchanged.
- The run records the perception version.

### Evaluation (`EV-BENCH-272`)

The frozen evaluation was run on commit `945c3a0` (I) against `origin/main` `b1e1483` (R).

- **The default export refuses.** `export-dataset --pharmacophore` on I's run of the first draw (115 compounds) exits 1: "No pharmacophore feature is shared by at least 50%". R's export of the same poses succeeds, with two hydrophobic features at 56% and 51%. Moving each hydrophobic contact to its group's centre spreads those clusters: I's best feature reaches 45%. Only 15 points were left out as non-aromatic rings, so that is not the cause. The code does what this entry specifies; the consequence is that the shipped default fails on a realistic one-target set. G1 cannot be computed as frozen, so it fails on the letter.
- **Diagnostic, not gating.** I's run was re-exported with `--pharmacophore-min-support 0.05` into a separate directory, since the single-compound queries do not use the whole-set query. Results on the first draw:
  - Own-pose retrieval on the hydrophobic-on subset is 0.17 for R and 0.87 for I (G3 passes). Overall it is 0.26 and 0.84 (G5 passes).
  - Other compounds returned per query on that subset average 1.15 for R and 7.83 for I. G6's limit is 5.0, so **G6 fails**. Hydrophobic correction alone gives 5.68.
  - G4 fails with the frozen `ev271` loader but passes with the improved loader. Its six violations and five of its misses come from the analysis loader, which puts tacrine's aromatic bonds on the saturated ring (DD-425), not from this code.
  - With the improved loader (115 compounds): R 0.15 and I 0.89 on the hydrophobic subset, R 0.90 and I 0.97 on the rest, and other compounds 1.4 against 8.9 (G6 fails).
- **G0 passes** (R reproduces EV-BENCH-271 per compound). **G2 passes** (the control's pose and 50/50 conformers, plus 21 other compounds).
- **Fixture caveat.** `tests/fixtures/dd424_pharmit_perception/CHEMBL4208641_pose_H.sdf` came through that loader and carries the swap on one of its tacrine units. The perception-equals-Pharmit test is still a like-for-like comparison, since both sides read the same file. The fixture is not a correct tacrine molecule.

Not decided here: whether to iterate (DN-039 lists it as deferred). The candidates are recovering specificity, for example by switching on more than five features, a fallback radius of 1.5 Å, or accepting the cost. Any iteration needs a new addendum and a new held-out draw.

**Related:** DD-420, DD-422, DD-425, DD-385, DD-361, DD-274, DD-172, `EV-BENCH-270`, `EV-BENCH-271`, `EV-BENCH-272`.

## DD-425 — [IMPLEMENTED] The DD-415 pose loader (`dd409_enrichment.load_docked_pose`) can put aromatic bonds on the wrong ring; on AChE it swapped tacrine's benzo and saturated rings, and EV-BENCH-271 counted the swap as DD-422

**Date:** 2026-10-22. **Status: IMPLEMENTED (option 2, chosen 2026-10-22; see *Decision* below). The finding was first recorded with no fix chosen.** Found while reading the G4 violations of DD-424's evaluation (`EV-BENCH-272`). The defect is in benchmark tooling, not in the package. No file under the frozen list is touched.

### Finding

`benchmark/pharmacophore_enrichment/dd409_enrichment.py:246-273` (DD-415) restores a docked pose's chemistry this way. Open Babel converts the PDBQT pose to SDF, RDKit reads it without sanitising, and `AllChem.AssignBondOrdersFromTemplate(template_from_SMILES, pose)` copies the bond orders. The pose's bonds carry no trusted orders, so the template is matched onto the heavy-atom graph alone. If two rings are equivalent in that graph, the match may place either ring's bond orders on either set of coordinates.

Tacrine (1,2,3,4-tetrahydroacridin-9-amine) is such a case. Its benzo ring and its saturated ring are both six-membered rings fused to the central pyridine, one on each side of the ring nitrogen. Without bond orders they are interchangeable. On the AChE poses, the loader put the aromatic bonds on the saturated ring's coordinates for some tacrine units:

- **CHEMBL4208641.** The ring centred at (−13.00, −43.28, 32.82) is puckered, 0.33 Å out of plane, yet comes out aromatic. The flat ring at (−8.44, −44.75, 31.95), 0.005 Å out of plane, comes out non-aromatic. The other tacrine unit of the same molecule came out right.
- **CHEMBL4789145.** The same swap.

Pharmit then perceives `Aromatic` on the saturated ring of the database pose and not on the benzo ring.

### Effect on recorded evidence

- **EV-BENCH-271 and DD-422.** EV-BENCH-271 counted 18 `Aromatic` query points on rings "RDKit does not perceive as aromatic", including "the saturated ring of tacrine-like compounds (7)". On the same poses, `scripts/diag_ring_swap.py` checked each ring against Dock2MD's own reconstruction, the improved loader. In 6 of the 18, the ring is aromatic there: CHEMBL338755, CHEMBL4208641, CHEMBL4294640, CHEMBL445454, CHEMBL4533477 and CHEMBL4789145. PLIP's point was on the benzo ring, which is correct, and the loader had moved aromaticity off it. The seventh tacrine-type case, CHEMBL3356536, is a quinone ring and is genuine. **So DD-422 holds for 12 of 18, not 18.** The rings involved are isatin (3) and oxindole-type lactams (3), plus one each of quinone, lactone, methylenedioxy, barbiturate, dihydropyridine and 2H-chromene.
- **Own-pose retrieval of the shipped queries.** On the subset without a hydrophobic switched on, the shipped code (R, `b1e1483`) retrieves 0.619 of poses with this loader (21 compounds, as EV-BENCH-271) but 0.90 (27/30) with the improved loader. Most of the "7 of 8 misses" attributed to DD-422 are this loader. The hydrophobic finding (DD-420) is not affected: 0.167 with this loader and 0.153 with the improved one.
- **EV-BENCH-268 / DD-409 and DD-415.** Validation 1's control used this loader. Whether any of its compounds have graph-equivalent rings was not checked. **Checked 2026-10-22 (`EV-BENCH-273`):** in the DD-409 script the loader reads only the control's pose (CHEMBL1081032, `control_pose/CHEMBL1081032_pose1_redocked.sdf`, used by EV-BENCH-269's amended control). The old and fixed loaders give the same molecule with the same flat aromatic rings, so EV-BENCH-268 and EV-BENCH-269 are not affected.
- **DD-424's test fixture.** `tests/fixtures/dd424_pharmit_perception/CHEMBL4208641_pose_H.sdf` (branch of #443) is a copy of this loader's output and carries the swap. That branch's tests compare like with like, so they remain valid as perception checks.
- **Not affected.** The package. `src/` does not call `AssignBondOrdersFromTemplate`. Dock2MD's reconstruction transfers coordinates onto its own prepared ligand atom by atom. DD-424's perception, run on that reconstruction, marked the correct rings in all six compounds.

### Options (the owner chooses)

1. **Load the pose Dock2MD reconstructed** (the "improved" loader of `EV-BENCH-272`): `output/ligands/<id>.sdf`'s atoms and bonds with the coordinates of the ligand in the kept complex, atom for atom. It needs `keep_complexes: true`.
2. **Keep the template route but disambiguate by geometry.** Enumerate the template's substructure matches and keep the one whose aromatic rings are planar.
3. **Document and leave**, with a correction note on the affected evidence. The notes on EV-BENCH-271 and DD-422 are made with this entry.

### Decision (2026-10-22)

**Option 2**, decided by the agent on the owner's delegation of 2026-10-22 ("you can decide yourself"). Option 1 was not chosen because it changes what the script reads (a run's `output/` with `keep_complexes: true` instead of a pose SDF and a SMILES) and because option 2 can be checked against it. Option 3 would leave a loader known to be wrong in a script whose results are cited.

### Fix

`load_docked_pose` no longer calls `AllChem.AssignBondOrdersFromTemplate`. A local copy of that function, `_assign_bond_orders_by_planarity`, takes **every** substructure match of the template onto the pose (`uniquify=False`) and keeps the one whose template-aromatic rings are flattest in the pose: the score is the sum, over those rings, of the largest distance of a ring atom from the ring's least-squares plane (`ring_out_of_plane`). The copy differs from RDKit's in two more ways, both DD-426: it does not sanitise before the loader resets hydrogen counts, and it closes a ring Meeko cut for docking.

### Verification (`EV-BENCH-273`)

- **On the 115 draw-1 poses of EV-BENCH-272** (`R_d1`), the old loader put the aromatic bonds on a puckered ring (0.32 to 0.37 Å out of plane) in **8** compounds: the 6 above plus CHEMBL4583650 and CHEMBL490660, which were not among the 18 DD-422 cases. The fixed loader gives 0.006 to 0.026 Å for the same rings. It loads all 115, and each one is the compound its SMILES names (same graph, bond orders and charges without stereo, and the full hydrogen count).
- **Against option 1.** On all 115, Pharmit's perceived features on the fixed loader's pose equal those on Dock2MD's reconstruction: the same counts, and every centre within 0.05 Å. The frozen `evaluate.py` run with the fixed loader gives, for R, the improved loader's result compound by compound, including each query's other-compound hits. The ring-swap side of this entry is therefore what the improved loader numbers of EV-BENCH-272 already measured.
- **Tests** (`tests/unit/test_dd409_enrichment_script.py`, real poses in `tests/fixtures/dd425_pose_loader/`): the restored aromatic rings of CHEMBL4208641's pose are flat and its saturated rings are not. The test fails on the old loader.

### Addendum (2026-10-23): matches the flatness score cannot tell apart

An external review of the PR asked whether the fix rejects ambiguous cases or settles them silently. On the 115 draw-1 poses, the matches that pass DD-426's rule build more than one distinct molecule in 22 compounds. In 14 of them, the flatness score separates the best candidate from all others by 0.32 Å or more. These compounds have graph-equivalent rings, whether or not the old loader happened to swap them. In the other 8, two or more best candidates are equally flat, and the fix as first committed took whichever came first in RDKit's match order. One of these 8, CHEMBL4533477, is also a ring swap.

- **A carboxylic acid's two oxygens** (CHEMBL4075021, CHEMBL3586196). The loader's choice was right, but only because of the match order. With the pose's atoms in another order, the acid's hydrogen goes on the carbonyl oxygen, and the pose, whose own hydrogen is on the other oxygen, crashes with an `AtomValenceException`.
- **An isopropenyl group's two end carbons** (CHEMBL225169). With another atom order, the double bond is put silently on the 1.504 Å bond and the methyl on the 1.345 Å one. The graph is the same compound, so the identity check does not catch it.
- **A nitro group's two oxygens** (5 compounds). The pose cannot tell them apart: the two N–O bonds are equal to 0.002 Å. Which oxygen carries the formal charge still matters to Pharmit. That is DD-427.

**Fix.** Flatness is compared at 0.001 Å. Among the equally flat matches, the one whose double and triple bonds are shortest in the pose is kept. If another candidate is within `SAME_BOND_LENGTH` = 0.05 Å of it, the pose does not decide, and RDKit's first match is kept as before. The acid (0.13 Å apart) and the isopropenyl (0.16 Å) are now decided by the pose; the nitro group is left as it was.

**Verification.** On both arms' 115 draw-1 poses, the revised loader builds the same molecule as the committed one, atom for atom, so EV-BENCH-273's evaluation stands. Pharmit's perception equals that on Dock2MD's reconstruction for all 115 in both arms. A new test loads the two real poses with their atoms in 20 random orders and requires the double bond on the short pose bond every time. It fails on the committed loader for both poses: the isopropenyl silently, the acid with the crash.

**Related:** DD-415, DD-409, DD-422, DD-424, DD-426, DD-427, `EV-BENCH-268`, `EV-BENCH-271`, `EV-BENCH-272`, `EV-BENCH-273`.

## DD-426 — [IMPLEMENTED] The DD-415 pose loader dropped 16 of 115 AChE compounds: RDKit sanitised before the loader's hydrogen reset (12), and Meeko's cut macrocycle rings were not closed (4)

**Date:** 2026-10-22. **Status: IMPLEMENTED.** Found while fixing DD-425, in the same function (`benchmark/pharmacophore_enrichment/dd409_enrichment.py`, `load_docked_pose`). The defect is in benchmark tooling, not in the package. No file under the frozen list is touched.

### Finding

EV-BENCH-271 recorded that "16 more compounds were excluded by the analysis's own pose loading … 11 valence errors on nitrogen, 4 template mismatches, 1 kekulization", called it analysis tooling, and noted that the 99 are not a random 99. The cause was not investigated then. It is two defects of the loader, not 16 bad inputs:

- **12 compounds (11 nitrogen valence errors, 1 kekulization): RDKit sanitises too early.** The Open Babel SDF of a pose keeps Meeko's polar hydrogens as atoms (1 to 4 per compound here). `AllChem.AssignBondOrdersFromTemplate` copies the template's explicit hydrogen count onto each matched atom and then calls `SanitizeMol` itself, so an `[nH]` that already has its hydrogen as an atom reaches valence 5. The loader's own reset of the hydrogen counts (DD-415, after the valence-column defect) came after that call and never ran. Replaying RDKit's own first match without its internal sanitisation, and then the loader's reset, gives the compound its SMILES names in all 12. The match was right; only the order of the steps was wrong.
- **4 compounds ("template mismatch"): a ring Meeko cut for docking.** Meeko docks a macrocycle with one C–C ring bond cut. It types the two cut-end carbons `CG0` and adds `G0` pseudo-atoms. Open Babel does not know `CG0`: the SDF carries the two carbons as `*` atoms with no bonds at all, and drops the `G0` atoms. The pose then has two fewer carbons and several fewer bonds than the SMILES, and no template match exists. The compounds are CHEMBL2178784, CHEMBL3237634, CHEMBL3586196 and CHEMBL406645. The restored cut bond is a normal C–C bond length in the pose (1.53 Å in CHEMBL3237634).

Both causes drop a compound silently from any analysis that uses the loader. EV-BENCH-271 and EV-BENCH-272's gating numbers were computed on the 99 that loaded.

### Fix

In `_assign_bond_orders_by_planarity` (DD-425):

- No sanitisation inside the bond-order step. The loader resets the hydrogen counts and then sanitises once, as DD-415 intended.
- `*` atoms are read as carbon (on the assumption, not shown in EV-BENCH-273, that Meeko cuts only C–C bonds; a `*` atom that was not a carbon finds no element match and stops). The pose's heavy atoms are matched **into** the template rather than the template onto the pose, so the template supplies the bonds Open Babel left off. A match is kept only if every template bond missing from the pose touches a `*` atom and is at most `MAX_RESTORED_BOND` = 2.0 Å long in the pose. Any other missing bond refuses the pose with a STOP that names the pose file.

### Verification (`EV-BENCH-273`)

- All 115 draw-1 poses load, against 99 before. Each is the compound its SMILES names (graph, bond orders and charges without stereo, and the full hydrogen count). On all 115, Pharmit's perceived features equal those on Dock2MD's own reconstruction.
- **Tests** (real poses in `tests/fixtures/dd425_pose_loader/`): CHEMBL2396907 (polar hydrogens) loads as its compound; CHEMBL3237634 (a Meeko cut) loads as its compound, with every heavy-atom bond under 1.7 Å; a pose missing a bond away from a `*` atom stops. The first two fail on the old loader.
- **Is the ring closure ever ambiguous?** (checked 2026-10-23, after an external review asked). In each of the 4 cut compounds, every match that passes the rule closes the ring between the same atoms. The restored bonds are 1.50 to 1.56 Å long. The rule rejected the pairings that would close a ring elsewhere: 1, 2, 4 and 184 of them, depending on the compound. The 2.0 Å bound is a heuristic. It is enough here because nothing else in these poses was within 2.0 Å of a cut-end atom and also completed the compound's graph.

### Effect on recorded evidence

The 16 compounds are in EV-BENCH-273's re-evaluation with the fixed loader. EV-BENCH-271 and EV-BENCH-272 are left as measured. The EV-BENCH-268/269 control (CHEMBL1081032) loaded before and loads the same now.

**Related:** DD-415, DD-425, `EV-BENCH-271`, `EV-BENCH-272`, `EV-BENCH-273`.

## DD-427 — [PROPOSED] Pharmit perceives a nitro group as a `NegativeIon` centred on whichever oxygen carries the formal charge, which the molecule's structure does not determine

**Date:** 2026-10-23. **Status: PROPOSED. Finding only; nothing is changed by this entry and no fix is chosen.** Found while checking DD-425's tie-breaking after an external review of PR #445. No file under the frozen list is touched.

### Finding

A nitro group is written `[N+](=O)[O-]`: one oxygen carries the formal −1 and the other the double bond. The two forms are resonance structures of one neutral group, and in a docked pose the two N–O bonds are equal (1.238 to 1.240 Å in every draw-1 pose). Pharmit's default perception (local Pharmit `49d2c0a`) nonetheless places a `NegativeIon` point exactly on the oxygen that carries the formal charge (0.00 Å, all 5 nitro compounds of EV-BENCH-272's draw 1: CHEMBL1651243, CHEMBL2234520, CHEMBL3116291, CHEMBL3289940 with two, CHEMBL4533477). None of these compounds has another anionic group.

Two consequences follow:

- **A neutral group is perceived as an anion.**
- **Where the point sits is arbitrary.** It depends on which resonance form the loader or reconstruction happened to write. Taking the other form moves the point by 2.19 Å (CHEMBL3116291, measured with DD-425's loader before its tie rule was settled). Dock2MD's reconstruction and the DD-415 loader agree today only because both take the form RDKit's first match gives.

### Effect on recorded evidence

None found. Neither arm's exported pharmacophore of EV-BENCH-272's draw 1 (R and I, 1,434 points each) contains a negative-ion point of any kind, so no query searched for one, and Pharmit's extra database feature cannot change a hit. The finding would matter for a query that used negative-ion points, or one built from Pharmit's perceived features (as DD-424's I arm built its hydrophobic points), on a set with nitro compounds.

### Options (the owner chooses; none tested)

1. **Document only.** Note on any query family that includes negative ions that nitro groups are perceived as anions.
2. **Exclude nitro oxygens from negative-ion perception** in the benchmark's Pharmit calls (a custom feature definition), so a nitro group yields acceptors only.
3. **Place a nitro group's negative ion at the midpoint of its two oxygens**, independent of the resonance form. This makes the position deterministic but keeps the anion.

**Related:** DD-425, DD-424, DD-420, `EV-BENCH-272`, `EV-BENCH-273`.

## DD-428 — [IMPLEMENTED] The dataset card and USAGE state the export's measured limits: Pharmit's class mismatches (DD-420, DD-422), the unanswered screening test (DD-409), and that a graded 0 can be a present interaction

**Date:** 2026-10-23. **Status: IMPLEMENTED.** Found by an audit of `export-dataset` against its documentation, done at the owner's request to bring the dataset-export work to a stopping point (DN-039). Text only: no exported value, column or file changes. No file under the frozen list is touched.

### Finding

The audit ran `export-dataset` twice on a real 120-compound AChE run with the source at `origin/main` `b1e1483`. The bundle was correct: keys unique, matrices aligned with the schema and with the run's interactions cell by cell, failed compounds kept out of the matrices, labels exact, and the two exports byte-identical. The documents describing the bundle were wrong or incomplete in three places:

- **The card said "0 means absent" in `features_quality.csv`.** DD-179's grade falls linearly to 0 at the detection cutoff, so an interaction exactly at the cutoff is present (1 in `features_binary.csv`) and graded 0. In R_d1 two hydrogen bonds sit at donor–acceptor 4.10 Å: 2 of 1,017 present cells there, and 0 of 3,607 and 0 of 1,061 in two other real exports. A user who reads presence from the graded matrix alone loses them.
- **Neither the card nor USAGE mentioned DD-420 or DD-422**, which are measured limits of the query and open since 2026-10-21. With a hydrophobic feature switched on, single-compound AChE queries retrieved their own pose in 13 of 85 cases (`EV-BENCH-273`, the fixed loader on 115 compounds; `EV-BENCH-271` had 13 of 78 on the 99 its loader read).
- **USAGE said the screening test was one "Dock2MD has not run".** DD-409 ran it. It stopped at its own validation, and the amended test was unanswerable, because the default queries were searchable in only 8 of 25 splits (`EV-BENCH-268`, `EV-BENCH-269`).

### Decision

Say what was measured; change nothing that is exported.

- The card's feature paragraph and USAGE say that a graded 0 is either absent or present at the cutoff, and point to `features_binary.csv` for presence. Changing DD-179's grade (for example, a floor above 0) would change ranking as well, so it is not done.
- When a query is written, the card has one more limits bullet, naming DD-420 and DD-422 with EV-BENCH-273's figure and what to do about it. USAGE has the same paragraph. The pharmacophore bullet and USAGE now cite DD-409's attempt.

This discloses DD-420 and DD-422. It does not choose among their options, and both stay `[PROPOSED]` for the owner.

### Tests

- `test_dd362_model_dataset.py::test_an_interaction_at_the_detection_cutoff_is_present_but_graded_zero`: a hydrogen bond at donor–acceptor 4.10 Å is 1 in the binary matrix and 0.0 in the graded one, and the card says to read presence from the binary matrix.
- `test_dd385_pharmacophore_query.py::test_the_card_states_the_known_pharmit_class_mismatches`.

**Related:** DD-179, DD-362, DD-385, DD-409, DD-420, DD-422, DN-039, `EV-BENCH-265`, `EV-BENCH-269`, `EV-BENCH-271`, `EV-BENCH-273`.

## DD-429 — [IMPLEMENTED] `export-dataset --md-runs <folder>` named the bundle's own `md_runs_resolved.csv` in the manifest by the output path as typed, so a moved bundle pointed elsewhere and two exports differed

**Date:** 2026-10-23. **Status: IMPLEMENTED.** Found by the release-readiness audit of `export-dataset` on `origin/main` `f52cee0` (DN-039's stopping point), on EV-BENCH-267's real GROMACS runs. No file under the frozen list is touched.

### Finding

With the folder route (DD-401), the manifest's `md_occupancy.runs_file.path` was `str(output_dir / "md_runs_resolved.csv")`. That is the output folder as the user typed it, often absolute. Every other file of the bundle is referred to by its name alone. Two exports of the same inputs into two folders therefore differed in exactly that line, and a bundle moved or shared after export named a path that was no longer its own file. The CSV route is not affected: there the path is the user's own input file, recorded as given, which is right for an input.

### Decision

Record the bundle file by its name, relative to the bundle, like every other bundle file. Its sha256 is unchanged.

### Verification

- On EV-BENCH-267's runs (`md_pharmacophore_live_2026-10-16/md_dd401_check`), two folder-route exports into different folders are now byte-identical.
- `test_dd384_md_occupancy_join.py::test_a_folder_of_md_runs_is_matched_to_poses_by_the_complex_digest` now requires the name exactly and exports twice to compare the manifests byte for byte. It fails on `f52cee0`.

**Related:** DD-401, DD-384, DD-362, DN-039, `EV-BENCH-267`.

## DD-430 — [IMPLEMENTED] Negative controls NEG-001 to NEG-006: each has a pure-Python point where the refusal must happen, and five of the six do not refuse correctly

**Date:** 2026-10-23. **Status: IMPLEMENTED (the harness). This entry changes no Dock2MD behaviour.** It adds six controls to `validation/negative/cases.py` and records their outcomes. The defects they expose are filed separately (DD-431 to DD-434) and not fixed here, for DD-147's reason: a commit that both finds a defect and repairs it destroys the baseline that shows the defect existed.

### Why these six are T0 after all

DD-147 left NEG-001..006 unimplemented, reasoning that each needed a real structure or a force-field pass (T1/T2). Each turned out to have a point, before any GROMACS binary runs, where Dock2MD must already have refused, so each is probed there with a fixture generated from code:

| Control | Probed at | Outcome |
|---|---|---|
| NEG-001 bond order without a template | `restore_ligand_chemistry_from_complex` (md run complex mode, `prepare-complex`, `validate-docking --reference-ligand`) | **fail**: a `.pdb` reference is refused, an SDF with an empty bond block is not (DD-431) |
| NEG-002 two equally plausible ligands | `detect_ligand_residue` | **pass**: refused, both candidates listed, `--ligand-resname` named; pinned |
| NEG-003 chain gap | `refuse_chain_gaps` (DD-311) | **fail on the message only**: refused, but the corpus expects `--allow-gaps`, a flag that does not exist (DD-434) |
| NEG-004 covalent inhibitor | the `md run` sequence: resolve, DD-212 admissibility, restore | **fail**: with a LINK record refused (DD-212); without one the ligand is extracted as a free molecule (DD-432) |
| NEG-005 residue with no force-field entry | `derive_protein_only_receptor` then `refuse_chain_gaps`, as complex mode runs them | **fail**: HETATM selenomethionine is stripped from the receptor (DD-433) |
| NEG-006 metal with no parameters | `filter_out_ligand_lines` | **fail**: a Mo ion 2.4 A from a CYS SG is stripped with a log warning only |

NEG-006 is not a new finding. DD-202 §5 option 3 ("fail loudly on the unknown") is the open choice that would make it pass, and `md_receptor_extraction.py` says so beside `_UNSUPPORTED_METAL_ELEMENTS`. The control is the regression check that choice would need. Its corpus class `TOPOLOGY.PARAM_MISSING` describes a lookup that never happens, because the ion is removed before `pdb2gmx`; that is recorded rather than changed.

NEG-011 (membrane protein or nucleic-acid complex) stays unimplemented. Its structure is still `TBD` in the corpus, and recognising a membrane protein from coordinates is a design question, not a probe.

### Two rules the probes follow

- **Every route a control names must refuse.** NEG-001, NEG-004 and NEG-005 each test two inputs; the control passes only if both are refused.
- **A refusal for the wrong reason is a failure**, as `corpus.yaml`'s negative-control header says. The runner does not compare the observed class with the expected one (DD-147: class attribution is harness-side), so NEG-005's probe decides it: a gap refusal on a receptor from which Dock2MD itself removed the residue is counted as not refused.

### Evidence

Source measured: `origin/main` `07cbb57` (package files unchanged by this entry), `PYTHONPATH` set to the worktree's `src`. `python -m negative.runner` from `validation/`: 5 of 10 refused correctly (NEG-002, NEG-007..010). The runner's reports, the CLI reproductions cited in DD-431 to DD-433 and the scripts that made them are in `D:/Research_works/Dock2MD/Claude/experiments/neg_controls_2026-10-23/`; every fixture is regenerated by `cases.py`.

### Tests

`tests/unit/test_negative_controls.py`: the registry agrees with `corpus.yaml` for all ten (class, exit code, `must_suggest`), the reports conform to the schema, NEG-002 joins the pinned refusals, and the unimplemented set is now `{NEG-011}`. The five failing controls are reported, not asserted (DD-147). `corpus.yaml` is unchanged: no expectation was edited to make a control pass, and every NEG entry stays `candidate`.

**Related:** DD-147, DD-148, DD-149, DD-202, DD-212, DD-311, DD-431, DD-432, DD-433, DD-434.

## DD-431 — [IMPLEMENTED] A chemistry reference whose bond block is empty is accepted, and the ligand is restored as separate atoms

**Date:** 2026-10-23. **Status: IMPLEMENTED (option 1; see the decision at the end).** Found by NEG-001 (DD-430).

### Finding

`load_reference_chemistry` refuses a reference in a format that cannot carry bond orders (`.pdb`) and a flat one (`_refuse_flat_reference`), but not an SDF or MOL whose bond block is empty. RDKit reads such a file as disconnected atoms, and `restore_ligand_chemistry_from_complex` accepts it: a template with no bonds matches any arrangement of the same elements, so the substructure match succeeds and the template's chemistry (none) is transferred.

Reproduced through the real CLI on `07cbb57`: `dock2md prepare-complex -c complex.pdb -l ref.sdf -o out.pdb --write-ligand lig.sdf --ligand-resname LIG`, with benzene in the complex.

- Control reference (six ring bonds): exit 0, written ligand `c1ccccc1`, 12 atoms, 1 fragment.
- Same atoms, empty bond block: **exit 0**, written ligand `C.C.C.C.C.C`, 30 atoms, 6 fragments (six methanes at the ring positions), no warning.

`--write-ligand` exists so that the parameterized molecule is the simulated one, and `md run`'s complex mode calls the same function, so the wrong molecule reaches parameterization. A reference missing only some bonds fails the same way, with fewer fragments.

### Options (the owner chooses)

1. **Refuse a multi-fragment reference** in `load_reference_chemistry`: a ligand is one molecule, and salts are already refused at docking intake (DD-045). Catches the empty block and any missing bond. Recommended.
2. Also refuse a restored ligand with more fragments than its reference, as a second guard in `restore_ligand_chemistry_from_complex`.
3. Document only.

### Decision (2026-10-23; the owner delegated the choice)

Option 1. `load_reference_chemistry` refuses a reference holding more than one molecule, beside the flat-reference (DD-368) and contradictory-charge (DD-257) refusals, and names the fragment sizes and both causes (missing bonds, a salt). Option 2 is not needed: a one-fragment template cannot produce a multi-fragment restoration.

**False-refusal check.** Of the 97 molecules in the 45 reference-format files tracked in the repository, 95 are one fragment. The two that are not are deliberate test fixtures, neither a chemistry reference (`box_reference/salt.sdf`, and a raw Open Babel pose with a cut macrocycle). A salt reference was already refused before this change, later and less clearly, as a heavy-atom count mismatch with the complex.

**Verification.** `test_dd431_reference_fragments_refused.py` (no bonds, one bond missing, a salt, three one-molecule references that still load, and the NEG-001 case through `restore_ligand_chemistry_from_complex`). NEG-001 now refuses and is pinned in `test_negative_controls.py`.

### Addendum (2026-10-23, later): scope includes `reconstruct-ligand`; the frozen cohorts are unaffected

The independent review of PR #449 noted that the text above names `prepare-complex` and `md run` only. `load_reference_chemistry` also serves `reconstruct-ligand` (`complex_preparation.reconstruct_ligand` → `restore_ligand_chemistry_from_complex`), the tool that built the frozen Validation F and G cohorts, so the refusal applies there too.

**Frozen-cohort check.** Every CCD `*_ideal.sdf` reference under the F and G input trees on D: (`benchmark_data/validation_f/ccd/cache` 1,037, `validation_g/confirmatory/inputs` 91, `validation_g/inputs` 19, `validation_g/stage3` 116), loaded through `load_reference_chemistry` on `origin/main` `11054e5` and on `07144af`. The results are identical: the same 14 refused on both trees, for reasons that predate this DD (10 unreadable by RDKit, 4 with 2-D coordinates); DD-431 refuses none. A re-run of those cohorts would not change.

The refusal message now also names a metal complex written with the metal as a separate ion (a porphyrin and its iron), which is the third way to reach it and is out of scope for Dock2MD's ligand force fields.

**Related:** DD-430, DD-171, DD-217, DD-045, DD-213, `CHEM.BOND_ORDER`.

## DD-432 — [IMPLEMENTED] A covalently bound ligand without a LINK record is extracted as a free molecule, and `prepare-complex` does not apply DD-212 at all

**Date:** 2026-10-23. **Status: IMPLEMENTED (options 1 and 2; see the decision at the end).** Found by NEG-004 (DD-430).

### Finding

Dock2MD recognises a covalent ligand only from `LINK`/`CONECT` records (DD-054D's exclusion, DD-212's admissibility check). wwPDB deposits declare covalent ligands that way, but docking tools and modellers usually write no LINK record. Then the bond is stated only by distance, and nothing reads it.

- **No LINK record:** an acetamide-type warhead whose carbon sits 1.82 A from CYS SG is auto-detected as the ligand (`COV`), passes DD-212, and is restored as free `CC(N)=O`: a methyl where the C-S bond was, and a free thiol on the receptor. That is the fabricated non-covalent complex NEG-004 exists to stop.
- **`prepare-complex` with a LINK record:** DD-212's check sits in `md_run_orchestrator` only, so `dock2md prepare-complex --ligand-resname COV` on the LINKed adduct exits 0 and writes the "MD-standard" complex and a free-ligand SDF for parameterization (reproduced on `07cbb57`). `md run` refuses the same file.

### Options (the owner chooses)

1. **Geometric detection:** refuse when a ligand heavy atom lies within a covalent-bond distance of a protein heavy atom (for example, under 1.15 times the sum of covalent radii), in `assert_selected_ligand_admissible`, so LINK and geometry are both evidence. `metal_coordination.py` already combines the two this way for metals. A new scientific gate, so a corpus check for false positives comes first (no current system should trip it).
2. **Call `assert_selected_ligand_admissible` from `prepare-complex`** too. Small and independent of option 1.
3. Document only.

### Decision (2026-10-23; the owner delegated the choice)

Options 1 and 2. `assert_selected_ligand_admissible` (DD-212) now also refuses when a heavy atom of the selected ligand lies within 1.15 times the sum of covalent radii of a heavy atom of a standard protein residue, with no LINK/CONECT needed. The message names both atoms, the distance and the single-bond length, and says the pose is either covalent or clashing. `prepare_complex` calls the check after resolving the ligand, before anything is written, as the MD orchestrators do. `reconstruct-ligand` is not changed: it writes only the ligand, and it is the tool behind the frozen Validation F and G cohorts.

**False-refusal check (before the cut-off was chosen).** The closest ligand-to-protein heavy-atom contact, as a ratio to the sum of covalent radii, over 627 ligand residues of at least 5 heavy atoms in 562 real complexes on both trees (corpus inputs, UOX, and Dock2MD's docked complexes from the pharmacophore and DD-409 experiments). All 10 contacts at or under 1.15 are genuine covalent attachments, none of them a selected ligand in any recorded run: NAG glycans on Asn (C1–ND2, 1.48 Å, ratio 1.01), 1OYT's succinyl cap (0.90), chain-linked UNK residues, and the MSE test peptide. The closest non-covalent contact is a docking clash at 1.46 (2.07 Å). The cut-off sits in that gap.

**Verification.** `test_dd432_covalent_by_distance.py`: the no-LINK adduct is refused with both atoms named; the LINKed one still by its record; the same warhead moved to 2.6, 3.0 and 4.0 Å from SG is accepted; `prepare_complex` refuses both and writes nothing. The real CLI, `prepare-complex --ligand-resname COV` on the LINKed adduct, now exits 1 (it exited 0 at `07cbb57`). NEG-004 refuses and is pinned.

### Addendum (2026-10-23, later): two gaps found by the independent review of PR #449

The review of the first implementation (`3bca407`) found two defects in the distance check. Both are fixed in the same PR.

- **Every protein altloc was compared.** A cysteine whose conformer B overlaps a ligand that has no altloc of its own was refused as covalent, although neither engine builds that conformer. A first fix chose one code for the whole file ("A" if any atom has it); the second review of #449 showed that it dropped a residue whose only codes are B/C, which was accepted with a ligand atom 1.50 A from its CB (a false acceptance). The MD path selects no altloc itself, and the two engines' readers keep different ones (DD-436), so the check now compares, per residue, every conformer either may keep: blank, A, and the first code listed. Only a conformer that neither keeps is left out.
- **The protein side was the 20 standard names only.** The text above says "a standard protein residue"; the code matched `STANDARD_RESIDUES`, so a warhead on CYX, on a renamed histidine (HID/HIE/HIP, HSD/HSE/HSP) or another protonation variant, or on a modified residue DD-433 now keeps in the chain, passed. The protein side is now those names plus CYM, ASH, GLH, LYN, MSE, SEC, PYL, plus every residue peptide-bonded into a chain, whatever its record type (`chain_linked_hetatm_residues(..., include_atom_records=True)`). The second review found an `ATOM`-record NME/ACE cap and an `ATOM`-record NLE still accepted at 1.50 A. A first answer, "every non-ligand `ATOM`-record residue with two or more heavy atoms", was itself wrong (third review): CHARMM-GUI writes cofactors, glycans, lipids and ions as `ATOM` too, so an azole 2.1 A from an `ATOM`-record heme's iron was refused while the same geometry as `HETATM` was accepted, and a one-atom NH2 cap dropped out. The structural rule fixes all three: polymer is what is bonded into the chain, and a ligand coordinating a cofactor's metal stays DD-201's question. The original survey already counted the protonation variants as protein, so the code was narrower than the evidence it was checked against.

**False-refusal re-check.** `assert_selected_ligand_admissible` itself, run on each of 635 `HETATM` residues of at least 5 heavy atoms, each selected explicitly, in the same file set as the survey above. It gives 621 admissible, 6 distance refusals and 8 other refusals on both `07144af` and the fixed tree (re-run after each later fix too), with the same six refusals. All six are genuine covalent attachments: VAL-010's NAG on ASN 350 (1.48 A), the MSE test peptide, and an Open Babel receptor's chain-linked `UNL`. The widening adds no refusal on any real input.

A fourth review found nucleic acids outside the protein side (a ligand 1.50 A from a DG N7 was accepted); DA/DC/DG/DT/A/C/G/U, the names `docking_runner._POLYMER_RESIDUES` already treats as polymer, are now in it.

Not changed, and recorded for the owner: a ligand bonded to a receptor-side glycan that is not itself peptide-bonded (a BMA on an `ATOM`-record NAG) passes, because only polymer counts as protein here; whether a bond to a glycan should refuse is a scientific choice. The refusal for a two-residue ligand (one part bonded to the other) calls the partner a "protein atom"; the refusal is right, the wording predates this addendum. A pose from an ML docking tool can clash below the 1.15 cut-off, and there is no override. That is the same remedy as for any clash (re-dock or re-model), not a reason to accept the pose.

**Verification (addendum).** `test_dd432_covalent_by_distance.py`: a warhead on CYX is refused; one on a chain-linked modified residue under an unknown name (`XSE`) is refused through its peptide bonds; on a chain-linked NME or NLE, `ATOM` or `HETATM`, it is refused, as on a one-atom NH2 cap; an unlinked heme (`ATOM` or `HETATM`) and an `ATOM`-record sodium at the same place are not; six two-conformer orderings (A,B / B,A / B,C, overlap in either) are refused exactly when one of the engines keeps the overlapping conformer.

**Related:** DD-430, DD-212, DD-054D, DD-201, DD-121, DD-433, DD-436, `LIGDETECT.COVALENT_UNDETECTED`.

## DD-433 — [IMPLEMENTED] Complex mode strips modified residues written as HETATM from the receptor: a selenomethionine either disappears silently or is refused as a deposit gap

**Date:** 2026-10-23. **Status: IMPLEMENTED (option 1 for systems to simulate; see the decision at the end).** Found by NEG-005 (DD-430).

### Finding

In complex mode the receptor is derived by `filter_out_ligand_lines`, which drops every non-metal `HETATM` line. wwPDB deposits write modified polymer residues as `HETATM`: selenomethionine (`MSE`, common because of SeMet phasing), phosphoresidues (`TPO`, `SEP`, `PTR`) and others. They are removed from the chain with an INFO line that calls each "not a force-field-supported ion" (DD-210's `other` class). Measured on `07cbb57` with a three-residue chain:

- **MSE in mid-chain:** the residue is removed, and DD-311's gap check then refuses the receptor, reporting residues "missing from the chain… listed under REMARK 465 in the deposit". The deposit has no gap; Dock2MD made it. The refusal stops the run, but its message sends the user to the wrong file.
- **MSE as residue 1:** the residue is removed and **no refusal follows**: no gap is left behind, so the protein silently loses its N-terminal residue.

The separate-receptor route behaves as the corpus expects: real `gmx pdb2gmx -ff amber14sb` exits 1 on the same chain ("residue MSE2 is of type 'Other'"), because no filter runs before it. DD-311's own text assumes HETATM MSE stays in the chain ("is still a link"). That holds on that route only.

### Options (the owner chooses)

1. **Keep polymer residues in the receptor:** a `HETATM` residue carrying backbone `N`, `CA` and `C` is part of the chain, not a heteroatom, so the filter keeps it and `pdb2gmx` refuses it by name as on the separate-receptor route. Recommended: the refusal then names the real cause.
2. **Refuse in the filter** with a message naming each modified residue and its fix (convert MSE to MET deliberately, or use a force field with the residue).
3. Document only.

Either 1 or 2 changes what complex mode does with these deposits, so it is a Lane 3 change with a corpus check.

### Decision (2026-10-23; the owner delegated the choice)

Option 1, for every receptor that becomes a system to simulate; the old strip, now named, for a docking receptor.

- **What counts as a chain residue** (`chain_linked_hetatm_residues`): a `HETATM` residue whose backbone `C` or `N` is within `PEPTIDE_BOND_MAX_NM` (DD-311's 0.2 nm) of the backbone `N` or `C` of the neighbouring residue of the same chain, in file order, with no `TER`/`ENDMDL` between. Numbering is not used. A residue named as the ligand is still removed (the selector wins), and metals keep DD-111's handling.
- **Kept** by `filter_out_ligand_lines` and `derive_protein_only_receptor` by default, with a WARNING naming each: `md run`/`md prepare` complex mode, `prepare-complex`'s output complex, and the corpus builders. The force field then provides the residue or refuses it by name. Measured with Dock2MD's real receptor step (`_prepare_receptor`, `gmx pdb2gmx -ff amber14sb`): the derived receptor is ALA 1–MSE 2–ALA 3, and `pdb2gmx` refuses with "residue MSE2 is of type 'Other'" inside a `PreparationError`, the same refusal the separate-receptor route always gave. The friendlier, Dock2MD-worded refusal before `pdb2gmx` (option 2) would go in `preparation_engine.py`, which is frozen topology generation (CLAUDE.md §5), so it is not made.
- **Removed, with a WARNING naming it**, for `validate-docking`'s derived docking receptor (`keep_chain_residues=False`). Keeping it there turned every selenomethionine deposit into a crash: Meeko's receptor preparation raised "Element Se doesn't have an implemented covalent radius". A docking receptor without one residue is the behaviour that command always had; the warning replaces DD-210's INFO line, which called the residue "not a force-field-supported ion", and suggests MSE → MET where the residue lines the site.
- **Scope check.** Of 842 complexes on both trees, two have a chain-linked HETATM residue: the MSE test peptide and an Open Babel-rewritten receptor from the pharmacophore experiment (not an MD input). No corpus or fixture input changes. 1OYT's succinyl cap is not affected: its linking atom is `C1`, not a backbone `C`.

**Verification.** `test_dd433_chain_linked_hetatm_kept.py` (detection mid-chain and at residue 1, a `TER` break, the ligand never linked, kept with a warning in complex mode, removed with a warning for docking, waters still stripped). NEG-005 now follows the residue to `pdb2gmx` and passes where a GROMACS binary resolves; where none does it reports the refusal as not observed, so it is not pinned in the fast tests.

### Addendum (2026-10-23, later): the MD receptor filter did not know which residue was the ligand

The independent review of PR #449 found that "the selector wins" held for `prepare-complex` only. `md run` and `md prepare` resolved the ligand inside `_load_docked_mol`, but gave `derive_protein_only_receptor` only `charmm_gui_ligand_resname`, which is None outside CHARMM-GUI. Before this DD that did not matter, because the blanket `HETATM` strip removed the ligand anyway. Once chain-linked residues were kept, a ligand residue peptide-bonded to another `HETATM` residue (for example an `ACE` cap on a peptidomimetic in its own chain) was kept in the receptor and also extracted as the ligand: the same atoms twice, with no error. Reproduced on `07144af`: both `ACE I:1` and `LIG I:2` stay in the derived receptor with `ligand_resname=None`.

- **Fix.** `md_run_orchestrator._select_ligand_resname` resolves the ligand once; both orchestrators pass that name to `_load_docked_mol` and to `derive_protein_only_receptor`, as `prepare-complex` already did. The filter no longer warns "Keeping ..." for a residue the selector removes.
- **Second line of defence.** Through DD-432's addendum, a chain-linked `HETATM` residue counts as protein in the covalent-distance check, so this file is now refused before any receptor is derived: the ligand's N is 1.33 A from the cap's C.
- **Not changed, and recorded.** Adjacency is read in file order, so a modified residue written after all `ATOM` records is not detected (and is stripped, as before this DD). `HETATM` caps such as `NH2`/`NMA` are now kept, so `pdb2gmx` may refuse a run that used to pass with the cap silently removed; that refusal is the intended behaviour. ACE/NME under the CHARMM ports is untested.

**Verification (addendum).** `test_dd433_chain_linked_hetatm_kept.py`: the peptidomimetic's ligand is removed from the receptor and is not announced as kept, and the cap is kept; the same file is refused by `assert_selected_ligand_admissible`. `test_md_prepare_orchestrator_dispatch.py` pins that the derived receptor gets the selected ligand.

**Related:** DD-430, DD-210, DD-311, DD-154, DD-432, `TOPOLOGY.RTP_LOOKUP_FAIL`.

## DD-434 — [IMPLEMENTED] NEG-003's corpus expectation names `--allow-gaps`, a flag Dock2MD never had; the chain-gap refusal's actual remedy is loop modelling or a TER record

**Date:** 2026-10-23. **Status: IMPLEMENTED (option 1; see the decision at the end).** Found by NEG-003 (DD-430).

### Finding

`corpus.yaml` (2026-08-02) declares NEG-003's refusal must suggest `--allow-gaps`, on the rationale that "proceeding must be an explicit user decision". DD-311 (the refusal) and DD-316 (its remedy text) later decided what that explicit decision is: complete the loop with a modelling tool, or insert a `TER` record at each gap, which the message explains and warns about. No `--allow-gaps` flag exists or was proposed. The refusal fires and is actionable; the control fails only on the expected string.

### Options (the owner chooses)

1. **Amend the expectation** to the remedy that exists, for example `must_suggest: "TER"`. This changes an expected output, so it is a corpus version bump (framework §19). Recommended.
2. Add an `--allow-gaps` override. DD-311 and DD-316 chose not to offer one, so this would reverse a decision.

### Decision (2026-10-23; the owner delegated the choice)

Option 1. NEG-003's `must_suggest` is now `"TER"`, the remedy the refusal gives on both engines (the shared `CHAIN_GAP_REMEDY` text, DD-303/DD-311/DD-316). This is the change §19 guards against, an expected output edited so that a check passes, so the justification is recorded where it applies: the old value named a flag that never existed and contradicts two later decisions, while the refusal itself, its class and its exit code were already right. Option 2 would reverse DD-311 and DD-316 to satisfy a test written before them.

**Version.** `corpus_version` goes from `0.2.3-draft` to `0.3.0-draft`. §19 makes a changed expected output a major bump; below 1.0, semantic versioning puts that change in the minor number, and `corpus-1.0.0` is reserved for the frozen corpus that accompanies the paper. The justification is in the file's header beside the version. The version had not been bumped since 2026-08-02 although systems were materialised since, so the history before this change is not a reliable record of earlier edits.

**Verification.** NEG-003 refuses with the expected message and is pinned in `test_negative_controls.py`; the registry-agrees-with-corpus tests check the new value.

**Related:** DD-430, DD-311, DD-316, DD-154.

## DD-435 — [IMPLEMENTED] A resume after a kill between a compound's summary row and its ranking-state line drops that compound from `final_ranking.csv`, at exit 0

**Date:** 2026-10-23. **Status: IMPLEMENTED (option 1; see the decision at the end).** Found while exercising DD-414 with a real killed run, the item its own record left open ("no real killed `run` was resumed"). No file under the frozen list is touched.

### What was run

Source `origin/main` `07cbb57` (worktree `src`). `dock2md run` on the shipped `workflow_advanced.yaml` with the CID 3152 receptor, the 14-compound `smiles_library.csv`, `docking.seed: 42`, `exhaustiveness: 4`, `poses_per_compound: 2`, ranking on, one worker. Records: `D:/Research_works/Dock2MD/Claude/experiments/dd414_kill_resume_2026-10-23/`.

- **Real SIGKILL, then resume.** The run was killed (exit 137) after 5 of 14 compounds had summary rows; the resume skipped those 5 and ran 9. `interactions.csv`, `interactions.coordinates.csv`, `interactions.summary.csv` and `final_ranking.csv` are **byte-identical** to an uninterrupted run. The kill did not land in a write window.
- **DD-414's window (constructed from the kill snapshot):** CMPD5's rows present, its summary row and ranking-state line absent. The resume refuses (exit 1) naming CMPD5 and its 10 rows; after its suggested fix (remove those rows from both CSVs), all four outputs are byte-identical to the uninterrupted run. **DD-414 holds end to end.**

### Finding

`RunCoordinator._apply_result` writes a compound's interaction rows, then its summary row, then its `interactions.ranking_state.jsonl` line, each flushed. A kill after the summary row and before the ranking-state line leaves the compound "complete" for resume (DD-058E: the summary is the ledger) with no ranking row. On resume, `coordinator.py:701` rebuilds the ranking only from `ranking_state.jsonl`, so the compound is skipped and absent from the ranking.

Constructed from the same snapshot (CMPD5's ranking-state line removed, everything else as the kill left it): resume exit 0, no warning; the three interaction files are byte-identical to the uninterrupted run, but `final_ranking.csv` has **13 compounds instead of 14**: CMPD5 is missing and CMPD3/CMPD9 swap places (ranks are relative). The manifest's eligibility counts also miss it (`compute_resumed_funnel_deltas` reads the same file).

How reachable: for SIGKILL the window is the few statements between two flushes, so rare. Neither writer calls `fsync`, so after a power loss or OS crash either line can survive without the other, and the order gives no protection there.

A related shape, not reachable by a kill but by hand-editing (as DD-414's fix invites): removing a compound's summary row while its ranking-state line stays makes the resume rank it twice, because line 701 adds every ranking-state row without filtering to `completed`. Measured: CMPD5 listed twice, exit 0.

### Options (the owner chooses)

1. **Refuse, as DD-414 does:** when ranking is active, every completed compound whose status yields a ranking row (`ok`, `zero_interactions`) must have one in `ranking_state.jsonl`, and every ranking-state row must belong to a completed compound; otherwise refuse and name the compounds. Recommended: the same shape and message as DD-414.
2. **Repair silently:** re-run compounds with a summary row but no ranking row. Changes what "complete" means in DD-058E.
3. Document only.

### Decision (2026-10-23; the owner delegated the choice)

Option 1. `resume.refuse_inconsistent_ranking_state`, called by the coordinator right after it reads `ranking_state.jsonl` (ranking active, completed compounds present), refuses when a completed compound whose summary status earns a ranking row (`ok`, `zero_interactions`: `pipeline.py` returns `ranking_row=None` for every other outcome) has none, or when a ranking row belongs to no completed compound. It names up to five compounds per direction and suggests a fresh run or removing those compounds everywhere. A half-written trailing ranking-state line is dropped by `read_ranking_state`, so it is caught as missing. Option 2 would redefine "complete" (DD-058E) to cover a write window, so it is not taken.

**Verification, on this branch's source** (`D:/…/dd414_kill_resume_2026-10-23/`, the same kill snapshot):

- window B: resume exit 1, naming CMPD5, nothing appended (it was exit 0 with 13 of 14 ranked on `07cbb57`);
- window A (DD-414): still refused, and after its suggested fix byte-identical to the uninterrupted run;
- a new real SIGKILL after 7 of 14 compounds, then resume: not refused, all four outputs byte-identical to the uninterrupted run;
- `test_dd435_resume_ranking_state_consistency.py` pins the rule: missing and extra rows refused by name, unranked statuses exempt, a consistent state passes.

**Related:** DD-414, DD-058E, DD-413, DD-430.

## DD-436 — [IMPLEMENTED] GROMACS and OpenMM keep different protein conformers from the same receptor when altlocs are present

**Date:** 2026-10-23. **Status: IMPLEMENTED (option 2; see the decision at the end).** Found while answering the second review of PR #449 (DD-432's altloc rule).

### Finding

The MD path does no protein altloc selection anywhere in `src/` (`derive_protein_only_receptor`, `preparation_engine.py` and `openmm_backend.py` pass the records through), so each engine's own PDB reader decides which conformer becomes the system. The two readers disagree. Measured on a tri-alanine whose residue 2 `CB` has two conformers 10 A apart (scripts, inputs and outputs in `D:/Research_works/Dock2MD/Claude/experiments/dd436_altloc_engines_2026-10-23/`):

| Codes, in file order | `gmx pdb2gmx -ff amber14sb` keeps | OpenMM 8.5.2 `PDBFile` keeps |
|---|---|---|
| B, C | B (the first) | B (the first) |
| B, A | **A** | **B** |

So `pdb2gmx` prefers altloc A wherever it is listed, and OpenMM takes the first code listed; `openmm_backend.py:789,921` reads the receptor with `PDBFile` directly. A receptor that lists B before A (deposits usually list A first, but a modeller or a re-sorted file need not) gives the GROMACS and the OpenMM run different side-chain or backbone positions, with nothing in either run's record saying which conformer was used. The docking path is not affected: DD-121 chooses one altloc explicitly and passes it to Meeko.

DD-432's covalent-distance check is written to be safe under either reader: per residue it compares every conformer one of them may keep (blank, A, the first code). It does not decide which one the system gets.

### Addendum (2026-10-25): the rule measured exactly -- the wording above is imprecise

The finding says `pdb2gmx` "prefers altloc A wherever it is listed". Two
further cases were needed to say what that means against a blank code and
against occupancy (`D:/Research_works/Dock2MD/Claude/experiments/dd436_altloc_rule_2026-10-25/`,
the same tri-alanine, four cases, GROMACS 2026.3 and OpenMM 8.5.2, the
kept conformer read back out of each engine's own output):

| Codes, in file order | Occupancy | `gmx pdb2gmx` keeps | OpenMM keeps |
|---|---|---|---|
| B, A | 0.60 / 0.40 | **A** -- occupancy is not read | B |
| blank, A | 0.60 / 0.40 | **blank** | blank |

So `pdb2gmx`'s rule is "blank if present, else A, else the first-listed",
and OpenMM's is "the first-listed". The readers diverge exactly when
those two choices are different lines: a blank code that is not first, or
a non-blank non-A code before an A. The wording above was imprecise on
both counts -- a blank code outranks A, and occupancy plays no part.

### Options (the owner chooses)
1. **Refuse protein altlocs in MD input** unless one is chosen, as DD-212 already does for the ligand ("which conformer to simulate is a scientific choice").
2. **Reduce to one conformer before either engine reads the receptor** (DD-121's rule, "A" if present, else the first), name it in the log and the manifest. Both engines then simulate the same structure.
3. Document only.

Option 1 or 2 changes what complex and apo mode do with such inputs, so it is a Lane 3 change with a corpus check; `preparation_engine.py` is frozen topology generation (CLAUDE.md §5), so option 2 would sit before it, in the receptor derivation or the orchestrators.

### Decision (2026-10-25; the owner delegated the choice)

Option 2, with the rule as measured above. `reduce_protein_altlocs`
(`md_receptor_extraction.py`, beside the filter it follows) keeps one
line per atom among the derived receptor's `ATOM` records -- the blank
altloc if the file has one, else `A`, else the first-listed -- and
`derive_protein_only_receptor` runs it on the ligand-filtered lines,
before either engine reads the file. The rule IS `pdb2gmx`'s own, so a
GROMACS run gets exactly the conformer it always got (for that engine
the change is a no-op) while an OpenMM run is brought into agreement
instead of silently diverging. `HETATM` records are out of scope: the
ones this filter keeps are metal ions (DD-111), which carry no altlocs
in any file measured here, and the ligand's own records are the docking
path's business (DD-121). Occupancy is deliberately not consulted,
because `pdb2gmx` does not consult it.

The reduction is named in the log -- every residue, the codes the file
carried, the conformer kept, shaped like `_report_metal_scan` -- and
recorded in the run manifest under
`structure_triage.altloc_conformers_reduced`: the rule, per-residue
atoms with their codes and the kept conformer, and the two counts. The
key is written only when something was reduced; absent means not
recorded (DD-325/DD-329). `md prepare` writes no manifest (DD-210's own
precedent for exactly this), so its log line is its only channel there,
and `redocking_validation`'s call is log-only by the same shape.

**Corpus check (Lane 3).** A per-atom, per-model scan of every PDB file
in the working tree (2,171 files) and of every PDB under
`experiments/{VAL-*,UOX*}` and `validation/systems/*` (1,114 files),
grouping by (model, chain, residue, residue number with insertion code,
atom) and applying the exact rule above: **187 files carry altloc atoms
at all (6,650 atoms, 779 of them in 21 canonical inputs), and zero atoms
are divergent.** No existing system changes: where no atom is divergent,
both engines kept the same conformer before the reduction and keep the
same one after it, because the rule reproduces `pdb2gmx`'s own choice.
The derived receptors of those 21 canonical inputs are rewritten (779
lines dropped, one per altloc atom) and are otherwise byte-identical.

**Verification.** `tests/unit/test_md_receptor_extraction.py`: the three
rule cases (B before A, blank before A, B and C only), per-atom (not
per-residue) grouping, insertion-code separation, `HETATM` scope, the
no-altloc no-op, the end-to-end record, and the log line.
`tests/unit/test_md_run_orchestrator_dispatch.py`: the manifest key is
written when a reduction ran and absent when none did. The DD-433
addendum's dispatch pin was updated for the new keyword argument. 57
passed across the two files; the module's 20 pre-existing tests -- the
real-fixture corpus derivations included -- pass unchanged.

**Related:** DD-121, DD-210, DD-212, DD-244, DD-325, DD-329, DD-432.

## DD-401 — [IMPLEMENTED] `export-dataset --md-runs` accepts a folder of MD runs and matches each run to its docked pose by the complex's SHA-256

**Date:** 2026-10-17. **Status: IMPLEMENTED.** This follows DD-384. The step it removes was the one hand-written input of the DD-384/385 path.

### Problem

`--md-runs` needed a CSV (`identifier,pose,workspace`) written by hand: one row per MD run, saying which docked pose it started from. That is the one manual step between `run`, `md run`/`md batch` and `export-dataset`. It is also the main place a wrong mapping can enter. DD-384's checks catch a workspace that records another compound, or that shares no residue with the docked pose. They cannot catch two poses of one compound swapped, or a run listed under the wrong pose.

### Decision

`--md-runs` also accepts a folder. Every MD run started from a docked complex records that file's SHA-256 (DD-393, `run_manifest.json` → `md_stage.input_provenance.user_inputs.complex`). The docking run kept its complexes as `complexes/<stem>_pose<N>_complex.pdb` next to `interactions.csv` (DD-297). The export hashes the kept complexes and matches each run's digest to one of them. The pose is read from the matched file's name. The identifier is the dataset compound whose file stem it is: `run`'s case-preserving stem, with `__<candidate_index>` when names collided, or another writer's lowercased sanitised identifier. That match is a check on the files, not the user's statement.

The mapping is then passed through the existing DD-384 runs-file path, so every DD-384 check still applies. It is written to the output as `md_runs_resolved.csv`, with the matched complex and its digest. The manifest records the folder, the complexes folder and the method, and the card says the mapping was matched by digest.

Refused, never guessed: a run with no complex digest (run before DD-393, or not started from a complex), a digest that is none of the kept complexes, and a file name that names no compound or more than one. Each refusal names the CSV as the way out. A folder that holds an MD ledger but no `run_manifest.json` is an unfinished or failed run; it is skipped with a warning. A replicated run (one manifest beside `replica_NN/`) gives one row per replica. The CSV form is unchanged.

Not done, on purpose: a generator that writes `md_batch.yaml` from a docking run. It was weighed and dropped (2026-10-17 scope review) because it would invite MD over many compounds, which the DD-384 guidance says costs hours on a GPU and days on a CPU per compound.

### Evidence

Tests: seven DD-401 tests in `tests/unit/test_dd384_md_occupancy_join.py` (digest matching with item names that do not mention the compound, replicas, the three refusals, the skipped unfinished run, stem resolution including collision suffixes). Real data, refusal: pointed at the EV-BENCH-267 Colab workspaces, which predate DD-393, the folder mode refuses with "records no SHA-256 of the complex it started from" and exit 1. Real data, success: a short real `dock2md md run` of the kept `docking_ter/complexes/CHEMBL502_pose1_complex.pdb`, in a folder named `batch_item_B`, then `export-dataset --md-runs <folder>`. It used the shipped `md_standard` template, values only: 10 ps NVT, 10 ps NPT and 20 ps production. That is a plumbing check, not an occupancy result. The export mapped the run to CHEMBL502 pose 1 by digest `1ef813f7…`, which equals an independent `sha256sum` of the file. `identity_check` was `matches`, and both commands exited 0. The run used main `e2797c2` plus this change. The files are in `/mnt/d/Research_works/Dock2MD/Claude/experiments/md_pharmacophore_live_2026-10-16/md_dd401_check/`.

**Related:** DD-384, DD-385, DD-393, DD-297, DD-362, EV-BENCH-267.

## DD-402 — [IMPLEMENTED] `export-dataset --config export_dataset.yaml`: a small dedicated template, the command's flags as keys

**Date:** 2026-10-17. **Status: IMPLEMENTED.** This was the owner's request, with `chembl.yaml` as the model: "these type of simplified dedicated template is not bad".

### Problem

`export-dataset` had only flags. Most are paths, and the four that are choices need an explanation the command line cannot carry: which activity files, the MD runs, and the two pharmacophore numbers. A user new to pharmacophore or ML work had nowhere to read, beside the value, what each one does. Nothing recorded how a given dataset was made apart from the shell history.

### Decision

A dedicated template, `templates/export_dataset.yaml`, read by `export-dataset --config`. It is shaped like `chembl.yaml`, a file you copy and edit, not a section of the workflow YAML.

- **One vocabulary.** One block, `export_dataset:`. Its keys are exactly the command's flags with underscores (`md_runs` is `--md-runs`), and a test pins that the two sets agree. There is nothing new to learn and no second name for anything. `--overwrite` and `--quiet` stay command-line only: they say how one invocation behaves, not what the dataset is.
- **A typed flag wins over the file.** The flags that carried argparse defaults (`--pharmacophore`, `--pharmacophore-min-support`, `--pharmacophore-max-enabled`) now default to `None`, so an absent flag cannot shadow the file. That is the store_true lesson. The old defaults (off, 0.5, 5) apply only after both the file and the flags were read. `-i`/`-o` are required on either side.
- **Strict, like `chembl.yaml`.** Unknown top-level keys and unknown block keys are refused, as are wrong types and `meta.version` other than 1. `***` placeholders are refused through the shared DD-170 guard. A relative path is read from the file's own folder.
- **Recorded.** The manifest lists the config file with its SHA-256 among the inputs. `validate-config` names the file as a model-dataset export YAML ("checked when `export-dataset` reads it") instead of reporting it as a broken workflow file (F-Y1).
- **No placeholder for the input path.** The template ships `interactions: output/interactions.csv`, the `dock2md init` layout. A wrong path fails at once with "does not exist", so DD-170's placeholder, meant for target-specific science, is not needed here. The template loads unedited.

Not done: a `dock2md init` option for this file. `chembl.yaml` has none either; both are listed in the USAGE templates table as "copy by hand".

### Evidence

`tests/unit/test_dd402_export_dataset_config.py` covers:
- the shipped template loads unedited and reads paths from its own folder;
- its keys equal the flags;
- absent flags parse to `None`;
- a typed flag wins;
- five kinds of bad value, and a placeholder, are refused;
- the command refuses without `-i`/`-o`;
- the manifest records the config.

`test_dd383_validate_config_kinds.py` names the new template. A real check on the EV-BENCH-267 docking run plus the DD-401 MD folder: `export-dataset --config` wrote the bundle into the YAML's folder with 5 features switched on. The same file with `-o … --pharmacophore-max-enabled 3` wrote elsewhere with 3 switched on.

**Related:** DD-362, DD-384, DD-385, DD-401, DD-170, DD-383, DD-161.

## DD-403 — [IMPLEMENTED, interface withdrawn by DD-404] One workflow YAML from the input files to the model-ready dataset: `md_simulation:` and `dataset_export:`

**Date:** 2026-10-17. **Status: IMPLEMENTED.** This was the owner's request. They expected "one template that will be enough (from input to final output, also flexibility to input outside files)". With the template only covering the export (DD-402), a user had to dock, then list the complexes by hand in `md_batch.yaml`, then export: three files and three commands.

### Problem

The pieces existed separately:
- `dock2md run` docks and ranks.
- `md batch` simulates a hand-written list of complexes.
- `export-dataset` writes the dataset and finds the MD runs by complex digest (DD-401).

For a pharmacophore or ML user, the joins were the hard part. Which pose should be simulated? Which complex file is it? How is the identifier set so that the occupancy join finds it?

### Decision

There are two optional sections in the workflow YAML. Both ship in `workflow_standard.yaml` and `workflow_advanced.yaml` with `enabled: false`. Off, they change nothing, and `dock2md run` behaves exactly as before.

- **`dataset_export:`** writes the DD-362 bundle at the end of the run. Its keys are the `export-dataset` flags, except the two the workflow already names: the interactions file is `output.interactions_csv`, and the MD runs are the ones `md_simulation` writes. They are checked by the same function as `export_dataset.yaml` (`export_dataset_config.parse_block`).
- **`md_simulation:`** simulates pose 1 of the `top` ranked compounds (default 3 compounds × 3 replicas × 10 ns, the DD-384 guidance), through the existing `md batch` machinery. It writes `md_setup.yaml` and `md_batch.yaml` into its output folder, so what ran can be read and re-run by hand.
- **Pose 1, not the ranked pose.** The dataset's pharmacophore is built from pose 1 (`model_dataset.py`), so MD on any other pose would annotate features the query never uses. A compound whose ranked pose is another one is logged.
- **Ranking order.** Top-N is by `final_rank`. Unranked (ineligible) rows and the reference compound are skipped.
- **Retention.** MD needs ranking enabled. It turns on `keep_complexes`, which also keeps the 3-D structures (DD-297), in `output/complexes`, next to the interactions file. An explicit `false`, or another folder, is refused, because the export finds the runs through those complexes (DD-401).
- **One owner per MD setting.** `replicas` and `production_length_ns` are set in this section. Everything else comes from `md_setup`, which defaults to the shipped `md_standard.yaml`. An `md_setup` stating a different replica count or length is refused rather than overridden. The setup's `input:` is replaced by `complex` mode naming the first compound. `md batch` checks its md_setup as a complete `md run` file, and each item then supplies its own complex. This was found by the real check below: the shipped file's placeholder `complex.pdb` was refused.
- **Running the same command again carries on.** Docking that finished under this exact configuration is not repeated. That is judged by `end_to_end_state.json`, which holds a SHA-256 of the document without the two sections, plus the existing resume fingerprint. That fingerprint does not cover ranking, so the digest is what catches a changed ranking. `md batch` then resumes finished runs, and the dataset is written again.
- **Refused rather than mixed:**
  - docking outputs from another configuration, or from a run without this record
  - an MD folder holding runs for a different top-N, since batch items resume by position (`item_NN`), not by compound
  - an MD folder present when docking is about to run again
- **Local only.** Both sections run in-process after docking, so `--execution` with either is refused.

Not done:
- remote execution of the follow-ups
- MD input modes other than `complex`
- simulating the ranked pose when it is not pose 1

The standalone `export_dataset.yaml` (DD-402) stays the route for runs made without these sections or for outside interaction files.

No frozen file was edited. The new code lives in `workflow_followup.py`, the workflow schema/loader and one call in `cli/run_pipeline.py`. MD runs through the unchanged `md_batch_orchestrator.run_md_batch`.

### Evidence

`tests/unit/test_dd403_workflow_end_to_end.py`, 31 tests:
- the shipped sections are off and parse when switched on
- the export keys equal the export-dataset flags less two
- bad values are refused (9 cases)
- retention is auto-kept, and the three bad retentions are refused
- MD without ranking is refused
- top-N ordering
- the md_setup defaults and the clash refusal
- docking runs once and a re-run carries on
- a changed ranking is refused
- an unrecorded finished run is refused
- MD from an earlier docking blocks a new docking
- the generated batch names pose 1 of the top compounds, and the generated md_setup a real system
- a different top-N is refused
- a missing pose-1 complex is refused
- `--execution` is refused

The pinned top-level vocabulary test gains the two keys. Three CLI test fakes gain `followup = None`.

**Real check, through the package.** The run is `experiments/md_pharmacophore_live_2026-10-16/e2e_dd403_check/` on the D: side, with `make_inputs.py` and `run.sh` there. It used `workflow_ter.yaml`'s docking settings: 4EY7, the 3 EV-BENCH-267 actives, Vina. Both sections were on: top 1, 1 replica, and the shipped `md_standard.yaml` with values only changed (10 ps NVT and NPT, 20 ps production, 8 threads). That run proves the chain, not occupancy.

- **Attempt 1.** One `dock2md run --config` docked and ranked all 3 compounds. MD then stopped at the `md batch` load: the generated md_setup still named `md_standard`'s placeholder input. Running the same command again correctly skipped docking and stopped the same way. Its logs are kept as `attempt1_*`, and this is the defect fixed above.
- **Attempt 2.** The source was `0d50ad1` plus this change (`source_sha.txt`). The same command skipped docking and ran MD on pose 1 of CHEMBL4210316 (`[1/1] DONE … exit=0`). It then wrote the dataset with `md_occupancy.csv` (20 rows) and `md_runs_resolved.csv`, which matched `item_01` to `complexes/CHEMBL4210316_pose1_complex.pdb` by SHA-256. It printed the 3 × 10 ns guidance warning, and the manifest records `workflow.yaml` and its SHA-256.
- **Re-run of attempt 2.** Exit 0, with both docking and the MD run skipped (`[1/1] SKIP CHEMBL4210316 (already done)`).

A single uninterrupted docking→MD→export pass on a fresh folder was not run. Its two halves were each observed in one invocation.

**Related:** DD-362, DD-384, DD-385, DD-401, DD-402, DD-297, DD-133, DD-085.

## DD-437 — [IMPLEMENTED] Trajectory preparation aborts after a complete simulation on any complex with a preserved metal ion, because the passes after the clustering pass count the atoms of the full system and not of the file they read

**Date:** 2026-10-26. **Status: IMPLEMENTED** in branch `fix/analysis-trajectory-index-mismatch` (not in effect until merged). Found by running VAL-011 (1OYT, thrombin with Na and Ca) through `dock2md md run` on `origin/main` `fcc1c06`. Evidence: `EV-BENCH-274`. Changes `trajectory_preparation.py` only (the analysis layer); no frozen file, no `.mdp` template, no topology or execution code.

### Finding

A complete 1 ns simulation (all four stages `completed`, exit 0) was followed by:

    gmx trjconv -s production.tpr -f clustered.xtc -n complex.ndx -pbc mol -ur compact -center -o whole.xtc
    Fatal error: Index[4622] 4625 is larger than the number of atoms in the
    trajectory file (4624). There is a mismatch in the contents of your -f, -s and/or -n files.

and `dock2md md run` exited 1 with no analysis.

**Cause.** DD-223's first pass clusters the protein + ligand group and writes **only that group** (`clustered.xtc`, 4,624 atoms). The second and third pass then read that file with the **full-system** `production.tpr` and `complex.ndx`, whose atom numbers count the whole system. The two agree only when the group is the first N atoms of the system. A preserved metal ion is its own molecule between the protein and the ligand (`Protein`, `Ion`, `ligand`, solvent), so the ligand's numbers run past the end of the file: 4,573-4,626 against a 4,624-atom trajectory. It is not specific to a `TER`-split receptor, a multi-chain receptor, or either of VAL-011's two ions.

The water-retaining trajectory (`prepare_water_trajectory`, DD-224) has the same shape: it writes solute + water and its later passes reuse the full-system index. Measured, not inferred.

### Measured (EV-BENCH-274)

Replaying the two passes on real archived production trajectories (first 20 ps):

| System | Order in the topology | Group is a prefix | Cluster pass | Second pass |
|---|---|---|---|---|
| VAL-011 (prepared) | Protein, Ion, ligand | no | ok | **fails**, `Index[4622] 4625 > 4624` |
| VAL-005 replica 05 | Protein, Ion, ligand | no | ok | **fails**, `Index[4067] 4069 > 4068` |
| VAL-002 | Protein, ligand | yes | ok | ok |

The water pass fails the same way on VAL-005 (`Index[54449] 54451 > 54450`) and passes on VAL-002.

### Why it was not seen

DD-223's unit tests deliberately use an apo-shaped system ("the complex path only adds exposure") and run against a fake `gmx`, so the complex branch was never executed by them; their own words pin the command *order*, and the order was right. The real-data check behind DD-223 was a 25 ns UOX run, which has no metal. VAL-005's archived analysis predates the cluster pass (2026-09-07): its `analysis/trajectory/` holds no `clustered.xtc`. So no corpus result was analysed with a metal after the defect entered; nothing published is affected. Every user run of a complex with a preserved metal ion since 2026-09-07 completes its simulation and then fails at analysis.

### Decision

Make `-s`, `-f` and the selection describe the same atoms, whatever the molecule order.

1. **Main path.** After the merged protein + ligand group exists, `gmx convert-tpr -n complex.ndx` cuts the run input to exactly that group (`complex.tpr`). The second and third pass read `complex.tpr`, with no `-n`, and select group 0 (`System`, which in the cut input is the group). `clustered.xtc` keeps only the group's atoms, so its size is unchanged. The apo path is untouched: `Protein` is the first molecule of every topology.
2. **Water path.** The clustering pass writes the whole system (group 0) instead of solute + water; its later passes still select solute + water for the output, so `water_whole.*` is unchanged. The extra atoms are the ions, since the file already carries all the water.

Where the old code worked the result is **bit-identical**: VAL-002's `whole.xtc` coordinates before and after are equal (max difference 0.0, 3 frames, 2,636 atoms). Where it failed it now succeeds: VAL-005 gives 4,068 atoms, which is exactly its `Protein_MOL` group, and VAL-011's analysis completed.

### Tests

`tests/unit/test_dd437_analysis_index_matches_trajectory.py` runs the complex branch (which no test did) and the water path against a recording fake, and pins the property: every pass after the clustering pass reads a run input and an index that describe the clustered file. Three of its four tests fail on `fcc1c06`; the fourth, apo unchanged, passes on both by design.

### Not done

- The same assumption (a file reduced to a group, read with full-system numbers) was looked for among every call of `trjconv` and `convert-tpr` in `src/dock2md`. Apart from this module's two paths, the only call is in `restraint_generation.py` (frozen), which extracts the ligand with `-f`, `-s` and the index all taken from the same coordinate file, so its numbering is consistent; it was read, not changed. No other module reads a reduced file.
- No real-GROMACS test with a metal ion is added to CI: building one needs a parameterised ion + ligand system, and the corpus data used here is not tracked. The measured before/after on three real trajectories is the evidence.

**Related:** DD-223, DD-224, DD-111, DD-201, DD-070, `EV-BENCH-274`. Tests: `tests/unit/test_dd437_analysis_index_matches_trajectory.py`.

## DD-438 — [IMPLEMENTED] DD-154 resolved: Dock2MD does not build atoms; an incomplete deposit is completed outside the package and recorded as a labelled input, and VAL-011 has one

**Date:** 2026-10-26. **Status: IMPLEMENTED** as a corpus asset and a committed derivation script; no `src/` change. Decision taken on the owner's delegation (2026-10-25, "you can decide with the help of a subagent"), reversible. Evidence: `EV-BENCH-275`. Resolves DD-154.

### The two holes, and where each now stands

1OYT (VAL-011) has two: the side chain of ARG H 75 was not modelled (REMARK 470, six atoms) and residues H 147A-147G were not located (REMARK 465).

- The loop (half b of DD-154) was closed by DD-311: the raw deposit is refused with the gap message, which names the `TER` route. Re-checked on `fcc1c06`: `md prepare` on `complex_generic.pdb` is refused at the start of system preparation (0.2 s, after the ligand parameterization), before any topology is written, `THR 147 -> GLY 150 (7.0 A)`.
- The missing side-chain atoms (half a) were a capability gap that `pdb2gmx` refuses loudly. The strategy question DD-154 left open is what this entry decides.

### Decision

Dock2MD never builds missing atoms or residues (DN-001's boundary, which this reaffirms; CLAUDE.md §7 puts scientific capabilities last). Completion is an external step, and its product enters the corpus as a **provenance-labelled input** next to the untouched deposit and `complex_generic`, so the refusal stays testable. `-missing` stays rejected (DD-154).

For VAL-011 that product is `inputs/complex_prepared.pdb`, derived by `derive_complex_prepared.py` (committed beside it; no off-repo script):

- ARG H75's six atoms are placed by PDBFixer from its residue template on the deposited backbone and spliced in; occupancy 1.00, B-factor 0.00 (marks "modelled, not observed"; no deposited atom has it).
- The 147A-G loop is **not** modelled. A `TER` after THR H147 splits chain H, so GROMACS writes no bond across the 7.0 A gap and the cut leaves a terminal carboxylate on THR 147 and an NH3+ on GLY 150 (the `TER` route DD-316 describes: a modelling choice, not a repair).
- The output is `complex_generic.pdb` plus exactly seven lines (six `ATOM`, one `TER`); every other line is byte-identical, asserted by the script, which exits non-zero if any check fails.

**A defect in the first version of the derivation, found by its own check.** PDBFixer's template placement does not resolve clashes: it put ARG H75 NE 1.77 A from GLU H77 CG. The script's "no new atom closer than 2.8 A to another residue" check failed, and it was not loosened. The four chi torsions are now scanned on a 30 degree grid (rigid rotations, so PDBFixer's bond lengths and angles are untouched) and the least crowded staggered conformer is kept: 3.65 A to the nearest other residue, bonds CB-CG 1.543, CG-CD 1.539, CD-NE 1.483, NE-CZ 1.320, CZ-NH 1.307 A.

### Why this is safe for what VAL-011 tests

Measured from the deposit: THR H147 C is 12.7 A and GLY H150 N 15.3 A from the nearest FSN atom, ARG H75's new atoms 23.7 A; FSN's own contacts are 3-4 A. The loop is not seen in the crystal (mean B-factor 23.2 over residues 146-151 against 15.0 for chain H), so any loop built here would be invented.

### Result (EV-BENCH-275; tree `fcc1c06`, the DD-437 fix for the analysis stage)

`md prepare` then `md run --nt 8` with the shipped `md_standard.yaml` (input, reference, identifier and production length changed): preparation puts chain H into two molecules, THR 147 gets `OXT`, GLY 150 gets `H1`-`H3`, Na and Ca are kept and 6 Cl- added. All four stages completed; `protocol_identity.py`: `PROTOCOL_V1_VERIFIED`. The amidinium N3/N4 stay 2.86/2.95 A (means) from Asp189 O, within 3.5 A in 100 of 101 frames; Gly216 hydrogen bond in all 101; ligand heavy-atom RMSD mean 0.07 nm, max 0.136 nm; THR 147 C to GLY 150 N never closes (4.4-10.4 A).

### What this does and does not claim

Claim: Dock2MD refuses the incomplete deposit and runs Protocol v1 on a prepared copy of it. VAL-011's ligand is the corpus's charged one (+1; VAL-012's is deliberately neutral, per `corpus.yaml`), and this run is the "GROMACS `md run` (not only `md prepare`) of a `TER`-split receptor" that DN-020 listed under "Still unverified". Not claimed: that Dock2MD completes structures; anything about binding (one 1 ns run); the status of the Na and Ca sites (outside the analysed group). The paper must not say "Dock2MD handles incomplete structures". Promotion of VAL-011 to `validated` and the DD-358 paper line are the owner's call; `corpus.yaml` is left at `candidate`.

### Rejected

Keep VAL-011 as a refusal-only case (adds nothing: NEG-003 and DD-311's tests already prove the refusal). Add side-chain completion to Dock2MD (breaks DN-001, a Lane 3 feature, and it would hide the next gap). A different thrombin deposit (VAL-017+, and it would lose FSN).

### Not done

A GROMACS-side message for REMARK 470 that names the tool, as DD-302 does for OpenMM (today the GROMACS refusal is `pdb2gmx`'s own text). It surfaced two findings it did not fix: DD-437 (analysis aborted) and DD-440 (interaction-table labels).

**Related:** DD-154, DD-311, DD-316, DD-302, DD-358, DD-437, DD-440, DN-001, DN-020, `EV-BENCH-275`.

## DD-439 — [RECORDED] The AmberTools version in a run's record is `unknown` whenever `conda` is not on PATH, and the real-ACPYPE slow test fails there

**Date:** 2026-10-26. **Status: RECORDED — finding, not fixed.** Found by the slow tier on `fcc1c06` (`EV-BENCH-275`). Provenance only: nothing scientific changes.

### Finding

`ACPYPEBackend._probe_ambertools_version` (`acpype_backend.py`) runs `conda list --json ambertools` and returns `"unknown"` on any `OSError`. With `conda` absent from `PATH` (here: a `PATH` that starts with the environment's `bin` and has no conda directory, with the environment's interpreter run by absolute path), `subprocess.run(["conda", ...])` raises `FileNotFoundError`, it is swallowed, and the version is recorded as `unknown`. How common such an invocation is among users was not measured.

Measured: `tests/integration/test_acpype_backend.py::test_real_acpype_parameterization_end_to_end` failed, `assert result.backend_tool_version != "unknown"`; with `conda` added to `PATH` and nothing else changed it passed (180 s). Separately, the manifest of a real `md run` (wheel smoke, `fcc1c06`) carries `"backend_tool_version": "unknown"`.

### Effect

No scientific result changes. The run's provenance silently lacks the one version the docstring says ACPYPE does not report anywhere else, and the slow tier passes or fails by `PATH`. The test guards "provenance is never a bare unknown" and is right to.

### Options (the owner chooses)

1. Read the version from the environment that holds the ACPYPE binary: `<prefix>/conda-meta/ambertools-*.json`, which needs no `conda` on `PATH`; keep `conda list` as the fallback.
2. Keep the probe and warn once when it falls back to `unknown`.
3. Document that `conda` must be on `PATH`.

Option 1 is a small, non-frozen change (the parameterization wrapper); not made here.

**Related:** DD-064A (the probe's origin: `GAFF2Backend`, which this backend mirrors), `EV-BENCH-275`.

## DD-440 — [RECORDED] MD-trajectory interaction tables drop the insertion code and the chain identifier: thrombin's Tyr60A, Trp60D and Glu97A appear as `X:TYR60`, `X:TRP60` and `X:GLU97`

**Date:** 2026-10-26. **Status: RECORDED — finding, not fixed.** Found by VAL-011's 1 ns run (`EV-BENCH-275`). DD-351 states that it "does not qualify the MD path" and lists the MD-trajectory consequence as unchecked; this is that check.

### Finding

`analysis/interaction_occupancy.csv` of the VAL-011 run (all 17 rows start `X:`):

| Row | Residue in the deposit |
|---|---|
| `X:GLY216` hydrogen bond, 1.0000 | Gly216, chain H |
| `X:ASP189` hydrogen bond, 0.9901 | Asp189, chain H |
| `X:TYR60` hydrophobic 0.1584; hydrogen bond 0.0297 | **Tyr60A** |
| `X:TRP60` hydrophobic 0.1188 | **Trp60D** |
| `X:GLU97` halogen bond 0.4356 | **Glu97A** (residue 97 itself is **Arg97**) |

The anchors are right. The labels are not: the insertion code and the chain are gone. Residue 60 of the deposit holds ten residues (Leu60, Tyr60A, Pro60B, Pro60C, Trp60D, Asp60E, Lys60F, Asn60G, Phe60H, Thr60I) and 97 holds Arg97 and Glu97A, so a reader looking up `GLU97` in the deposit finds Arg97.

### Can it merge residues?

Yes in principle: residues sharing a name and a number with different codes (Pro60B and Pro60C; Ala129 and Ala129A; and in chain L Glu14C/E/H, Leu14F/G) would share one key. In this run none of those was in contact, so no merge occurred; the finding is the labelling, and the merge is the same class as DD-350 on the docking path, unmeasured here.

### Scope, stated narrowly

Measured on one run of one system. The docking-path interaction tables are fixed by DD-351 and were not re-run here. Not measured: whether `report.md`, `frame_interactions.csv` or the persistence plots carry the same labels; whether other chains' residues are affected (every row of this table reads chain `X`, including those of chain H); OpenMM-route runs.

### Options (the owner chooses)

1. Restore the deposit's chain, number and insertion code in the MD interaction records from the prepared receptor, as DD-351 does for PLIP on the docking path.
2. Key the tables by a position that survives (the residue index in the run's topology) and add a deposit-label column.
3. Document that MD interaction tables use `X:` chains and drop insertion codes.

Options 1-2 change the MD analysis output format; Lane 3, with the DD-351 checks repeated on this path.

**Related:** DD-350, DD-351, DD-238, DD-437, DD-438, `EV-BENCH-275`.

## DD-441 — [IMPLEMENTED] Owner-delegated scoping of the 2026-10 re-run follow-ups: what the manuscript needs, and what it does not

**Date:** 2026-10-28. **Status: IMPLEMENTED as a decision.** Records choices only: no source, corpus, protocol or paper file is edited by this entry. The owner delegated these calls to the assistant and asked that a subagent be consulted on whether each item is needed for the manuscript, without the assistant's view being passed to it. An Opus subagent assessed the six items independently, reading the manuscript repository at `d510ea5` (which predates the re-runs); the assistant checked its two load-bearing quotations (`PROTOCOL_V2_COMPARISON.md:25`, `LIMITATIONS_VALIDATION.md:346`) against that tree. The assistant's own view matched the subagent's on every item. Both are reversible.

### Decisions

1. **VAL-011 stays `candidate`.** The formal bar (a completed MD run, as for other validated systems, most of which have one 1 ns run) is met, but the run used an externally completed input, docking is `not_attempted`, and the property for which VAL-011 was admitted (insertion codes) is mislabelled in its MD output (DD-440). No manuscript claim depends on the status; the paper counts "12 of 14". Revisit with DD-440's outcome. If promoted, keep `support_status: experimental` and change every "12 of 14" line together.
2. **The manuscript's VAL-011 sentence is out of date and needs replacing; this is the one needed item.** `PROTOCOL_V2_COMPARISON.md:25` and `LIMITATIONS_VALIDATION.md:346` say VAL-011 was not run and has no simulation evidence. Suggested text, to be applied by the owner in the manuscript repository: "VAL-011 (1OYT/FSN) is refused as deposited (chain gap H147-150, Arg H75 truncated). A copy completed outside Dock2MD (side chain placed, `TER` at the unmodelled loop; +7 lines) ran one 1 ns Protocol v1 run (`EV-BENCH-275`), in which the amidinium-Asp189 contact held in 100 of 101 frames. It remains a candidate and is not counted." Not to be written: "handles incomplete structures" (DD-438). This supersedes the VAL-011 half of DD-358's "candidate not run"; DD-358 itself is not edited (part 7 is at its render limit).
3. **DD-439 (AmberTools version `unknown`): not needed for the paper.** The manuscript prose does not use AmberTools versions. Stays RECORDED; option 1 is sensible hygiene before a release, not a manuscript item.
4. **DD-440 (MD tables drop insertion code and chain): not needed while the paper does not tabulate VAL-011 MD contacts.** Every insertion-code statement in the manuscript concerns the docking path (DD-350/351). The paper may cite only Asp189 and Gly216 from this run, which are labelled correctly. Stays RECORDED.
5. **GNINA pose-search benchmark: not run, not queued.** The manuscript claims nothing about GNINA pose search or pose accuracy (`PUBLICATION_SCOPE.md:69`), and the run would leave the training-exposure confound (EV-LIMIT-050) in place. `GPU_QUEUE_2026-10.md` stays as a runbook only.
6. **Longer corpus replicas: not run.** The manuscript scopes corpus MD to "preparation and short-term stability" (`LIMITATIONS_VALIDATION.md:304-306`); its long-MD evidence is UOX.

### Manuscript wording the subagent flagged, for the owner (not applied here)

- `METHODOLOGY_VALIDATION.md:31-33,42` and `RESULTS_D0_D4.md:24` speak of GNINA "poses" while `LIMITATIONS_VALIDATION.md:63-67` and the readiness document describe CNN rescoring of Vina poses. Whether DD-195's GNINA run was score-only or minimised was not checked; settle that before choosing the wording.
- Table S2 reports VAL-005 HIS94/96/119 metal-coordination occupancy 0.000 in every run; under DD-272 these are the zinc's own first shell, not ligand contacts. A footnote is needed, and one sentence that the VAL-005 runs predate the DD-201 gate and retain the zinc as an ion without reproducing its coordination (`EV-BENCH-275`).
- `PUBLICATION_READINESS` lists "metalloprotein" among systems reproducing chemistry "in every case" before carving VAL-005 out, says "three completed runs" (there are five v1 runs), and "VAL-001-009".

### Found while merging

`origin/main`'s `docs/DESIGN_DECISIONS.md` (at `2b0e8d4` and `b5b55b6`) carried a committed conflict block (`<<<<<<< HEAD` ... `>>>>>>> origin/main`) around the DD-318 and DD-319 index rows, one row of each side being stale. The entries' own headers decide it: DD-318 is CLOSED (resolved by DD-371) and DD-319 is VALIDATED (no code change). The merge of this branch keeps those two rows and drops the markers; no entry body changed. The cause (a merge committed unresolved) was not traced.

### Reasons

A re-run is worth its cost when a manuscript claim rests on its result. Items 3 to 6 have no such claim; item 2 has a claim that is now false. The subagent was given the questions and the file locations but none of the assistant's conclusions.

**Addendum (2026-10-28, later the same day):** item 6, "Longer corpus replicas: not run", is reversed by DD-442 once the owner offered a GPU, which changed the cost the item rested on. Items 1 to 5 stand.

**Related:** DD-154, DD-358, DD-438, DD-439, DD-440, DD-272, DD-201, DD-442, `EV-BENCH-275`.

## DD-442 — [IMPLEMENTED] Specification, written before any run, of three 5 ns Protocol v1 replicas of VAL-003, VAL-004, VAL-006 and VAL-010 on a GPU; how the result will be read is fixed here, and DD-441 item 6 ("longer corpus replicas: not run") is reversed

**Date:** 2026-10-28. **Status: IMPLEMENTED as a decision.** The design, the config generator, the input staging script, the scorer and the VAL-010 input are committed; **no 5 ns run has been made.** The results are a later commit (an `EV-BENCH` entry and `corpus.yaml` evidence blocks). "Pre-specified", not "pre-registered": the repository is private and no public pre-data artifact exists; the design's anchor is the **merge commit** of the pull request that adds `validation/replicas_2026_11/` (the tip of `main` when any run may begin) with GitHub's recorded merge time, not the pull request's first commit: an independent review after the first commit required fixes, which are in later commits of the same pull request. A file cannot hold its own hash, so the anchor SHA is written in an addendum to this entry before the first run.

### Problem

The manuscript's MD evidence for the corpus is mostly one 1 ns run per system (CPU, `gen-seed = -1`), and VAL-013 showed that one such run can misdescribe a contact (29.7 % in the archived run against 44.6, 78.2 and 97.0 % in three replicas). DD-441 (earlier on 2026-10-28) decided not to extend it, because CPU time made 3 x 10 ns replicas cost days. The owner then offered a GPU (a cloud VM) and asked for the design of a smaller study, 4 systems x 3 seeds x 5 ns = 60 ns with a 100 ns ceiling, to be run there. DD-441 item 6 does not survive that change of cost and is reversed here. The manuscript's scope sentence ("preparation and short-term stability") changes only if these results are cited.

### Decision

The study is specified in `validation/replicas_2026_11/DESIGN.md`; this entry records what it fixes and why.

- **Systems:** VAL-003 (Abl + imatinib, Met318 hinge hydrogen bond), VAL-004 (DHFR + folate, Asp27 salt bridge), VAL-006 (HIV-1 protease + ritonavir, Asp25/Asp29), VAL-010 (AChE + donepezil, the large system). They differ in kind and the first three carry the literature-sourced contacts that the manuscript's contacts-held sentence rests on. VAL-005 is excluded: its problem is the zinc model (DD-201, `EV-BENCH-275`), and replicas do not address that.
- **Protocol:** the shipped `md_standard.yaml`, Protocol v1, changed in eight declared keys only (complex file, reference, resname, identifier, 5 ns production, seed, `resume`, workspace), generated and checked by `make_configs.py` and a unit test. Replicas are separate workspaces with distinct seeds (the DD-151 and DD-406 mechanism), seed = 61000 + 10 x system index + replica, none colliding with the seeds of the DD-151 campaign. GPU is chosen on the `md run` command line only (`--device gpu --threads 8`); nothing about hardware enters the YAML or the package. Each run is checked with `protocol_identity.py`; the expected verdict is `PROTOCOL_V1_VERIFIED`.
- **Endpoints, fixed before data** (in `manifest.yaml`, the only thresholds the scorer applies): a contact is held in a replica at occupancy >= 0.50 over all frames; the pose is kept at median ligand heavy-atom RMSD (pocket C-alpha fit) <= 0.40 nm (a cut anchored to the 1 ns data, not an independent standard, and said so); there is no large excursion if no frame exceeds 1.0 nm (an excursion check, not proof that the ligand stayed); a system holds a contact if >= 2 of the counted replicas hold it, always as k of n. A replica the comparator refuses because a frame is above 2.0 nm is counted as displaced (pose not kept, excursion exceeded, flagged for inspection), never dropped from the denominators (DD-443); a replica that is incomplete, short of its 501 frames, without an occupancy table, or not `PROTOCOL_V1_VERIFIED` is listed with its status and not counted. The scorer imports `dd151_comparator`'s functions unmodified. Descriptive statistics only; no hypothesis test at n = 3.
- **Reporting:** every launched run is reported as succeeded, refused or crashed; no futility stop; DD-151's one-retry rule for infrastructure failures only, into a `_retry1` workspace with the same seed. What is infrastructure is fixed before any run: a killed process, preemption or disconnection that `--resume` cannot continue, disk, network or OS errors, a failure before any dynamics step. A failure arising from the simulated system (LINCS or SETTLE failure, particles moving too far, NaN energies, non-converging minimisation, a collapsing box, any refusal) is scientific, gets no retry and is a result, because GPU runs are not deterministic and a same-seed retry would replace an unfavourable trajectory; when the log does not settle it, it is treated as scientific. The runner stops at the first failure, appends to (never truncates) the log and exit record, refuses to re-run a failed config in place, and a retry is a recorded decision followed by `make_configs.py --retry` and `run_study.sh --retry`. Reserve runs (up to 40 ns) serve that rule alone; a ligand leaving the pocket is a result; a defect becomes a DD/DN, never a local workaround.
- **VAL-010 input:** the archived input cannot be run since DD-311 (two `REMARK 465` gaps). The study runs `complex_ter_split.pdb`, the input plus two `TER` records, registered in `validation/systems/VAL-010_4EY7_E20/assets.yaml` with a committed derivation script (`derive_complex_ter_split.py`), byte-identical to the 2026-10-03 gap-route check's variant A. `dock2md md prepare` on its generated config, run on this tree, gave 104,245 atoms, three protein fragments and 9 Na+, as the route check did. Dock2MD builds no atoms (DN-001, DD-438); the cut is a labelled external input, as for VAL-011.

### Facts the design states instead of hiding

- VAL-006's chain-qualified contacts cannot be scored: the MD interaction table keys every residue `X:<RES><num>` (DD-440), so Asp25 and Asp29 of the two chains merge. They are scored as "either chain"; no chain-resolving script is added, which would be a workaround for DD-440. The trajectories are kept for a re-analysis once DD-440 is fixed.
- VAL-010's contacts are wwPDB/PDBe annotations, not literature, and TYR337 `pi_cation` never appeared in any archived run (reported as `hydrogen_bond`); its expected value is 0.0 and it is secondary. VAL-010's global protein observables are not to be cited.
- VAL-003 starts from a docked pose, VAL-004 and VAL-006 from crystal poses (both historically failed docking), so only VAL-003's start says anything about docking. The docked pose's heavy-atom RMSD to the crystal imatinib was measured on 2026-10-28 (RDKit graph-matched, symmetry-aware, no alignment, `start_pose_rmsd_val003.py`): 0.767 A, so the "docked" start is close to the crystal pose. It is not the redocking RMSD recorded in the corpus (0.38 A); whether the two describe the same pose was not verified.
- Every ligand is simulated in the protonation state its reference SDF declares (none has an `M  CHG` line; imatinib's piperazine, donepezil's piperidine and folate's carboxylates are neutral), so the results describe that model, not physiological protonation.
- A comparator frame above 2.0 nm cannot be told apart from a ligand that left (DD-443, filed); the scorer counts it rather than dropping it.
- The hardware differs from the CPU archive (GPU kernels, non-deterministic summation, `-update gpu`, a different Dock2MD commit, possibly a different Open Babel build). Those differences are recorded, not corrected, and no GPU/CPU equivalence is claimed. The seed labels a replica; it does not make it reproducible (`ld-seed` is never written, DN-026).
- Two things are unverified in the repository's evidence and are tested in the VM preflight before any counted run: resume of an interrupted GPU run, and forced `-update gpu` under `--device gpu`.
- Two things changed relative to the drafting subagent's proposal, recorded in `DEVIATIONS.md` as entries 0 and 1: the excursion check is the run's maximum RMSD (<= 1.0 nm), not a last-nanosecond window, so that the comparator is used unmodified (stricter); and, after an independent Opus review of the first commit, the scorer, runner, retry handling, anchor and runbook were corrected (below).

### Review of the first commit

A second Opus subagent reviewed the pull request at its first commit (`49c3b9d`) and found two blockers and several should-fix items, all confirmed against the code and fixed in later commits before any run: (1) the scorer dropped a replica that lost its ligand from the contact and pose denominators, so two holding replicas plus one that lost the ligand read "2 of 2"; (2) the runner resumed a failed workspace in place and truncated the log that records the failure. Also fixed: retries could not be produced or scored; a "scored" replica was not checked for a zero exit, 501 frames or an occupancy table; a protocol-identity failure did not stop the study and the promised per-run checksum manifest was not written; a system-blow-up crash could have been retried away; "retention" overstated what a maximum RMSD shows; the anchor was the first commit; the runbook named no GROMACS install route, no way to move the private repository to the VM, and pointed at a VAL-003 file location that was wrong (preflight (d) is now done, 0.767 A). The tests grew from 26 to 44 and now exercise the scorer's statuses and the runner with a fake `dock2md`. Not fixed, by decision: a conventional 0.2 nm pose cut (the comparator exposes no per-frame series) and symmetry correction of the excursion check; both are stated as limits.

The same reviewer re-checked the fixes (`49c3b9d..fd6c0fc`): both blockers resolved, three should-fix items new or only partly resolved, all fixed before the pull request merged. (a) A scientific failure (a LINCS failure, a refusal) was "listed, not counted" and so, like the lost ligand, could drop out of k of n; it is now counted with every endpoint negative, on the owner's recorded classification (a refusal is scientific by rule), and an unclassified failure makes its system not assessable. (b) A protocol-identity stop was bypassed by re-running the study, because the exit record held 0; the identity exit is now recorded in `<config>.identity` and a re-run does not skip past it. (c) An interruption that `--resume` can continue (OOM kill, SIGTERM) was blocked by the rule against re-running in place; `run_study.sh --continue` resumes the same workspace as a continuation, not a retry. (d) Installing from `git archive` leaves no `.git`, so a run could not record its Dock2MD commit; the runbook uses a `git bundle` clone instead. (e) The displaced-ligand rule keys on the comparator's wording, now pinned by a test. The tests are 53.

### Cost

About 30 GPU hours on a T4 by the design's own estimate (scaled from other systems' measured throughput; none measured on these three), with a 45 hour budget and 60 ns planned, 100 ns ceiling. The owner provides the VM.

### Not done

No run. No manuscript change. DD-440 and DD-439 are not fixed here. The Colab and CUDA OpenMM release checks are separate.

**Addendum (2026-10-28, after the merge): the anchor.** The design was merged to `main` as pull request #466, merge commit **`d2461e156fe58c5977a3f142cadccf39c909d95e`**, recorded by GitHub as merged at 2026-10-28T14:15:13Z. Its content is the design as reviewed and fixed (`c2e58b0` is the last commit of the pull request). That merge commit is the pre-specification anchor; no 5 ns run existed or had started when it was recorded. Runs must use code at or after this commit whose `validation/replicas_2026_11/` and `src/` are unchanged by anything but a recorded deviation: the VM clone's `git rev-parse HEAD` is written in `DEVIATIONS.md` before the first run, and any change to `DESIGN.md`, `manifest.yaml`, the scorer or the runner after this SHA is a deviation entry, not an edit of the design.

**Addendum (2026-10-29, after preflight): gate (c) waived for its continuation half.** On the VM, `md run --resume` did not continue a production interrupted about 35 s in (before mdrun's first periodic checkpoint) in any of three signal routes; it restarted the stage from step 0 (DD-445, which also records that the 15-minute case was not tested). The design's section 7 step 6(c) and section 8 precondition therefore cannot be met as written. The owner asked for an independent Opus recommendation and said to act if it were agreed with; the recommendation and the checks of its claims against `run_study.sh` and `score_replicas.py` are recorded in `DEVIATIONS.md` row 9. Decision: the continuation half of (c) is waived; an interrupted production is an infrastructure failure under section 5 ("`--resume` cannot continue it") and gets the one DD-151 retry in a new `_retry1` workspace with the same seed; `run_study.sh --continue` is disabled and the script no longer resumes a workspace in place. No threshold, seed or analysis rule changes. The resume code is not touched (frozen); fixing it remains DD-445's open options.

**Addendum (2026-10-29, results): `EV-BENCH-276`.** All twelve runs completed and were scored under the thresholds fixed above: primary contacts held in 3 of 3 replicas for VAL-003, VAL-004 and VAL-010, and in 2 of 3 (ASP25) and 3 of 3 (ASP29) for VAL-006; the pose check fails in one replica of VAL-004 (median 0.865 nm) while its ASP27 salt bridge is kept. Corpus evidence blocks `md_replicas_5ns_v1` added for the four systems. The waived half of preflight (c) was never exercised (no interruption). Status of this DD is unchanged: the manuscript use of the results, and the scope sentence, are the owner's.

**Related:** DD-441 (item 6 reversed), DD-443, DD-440, DD-438, DD-406, DD-311, DD-316, DD-348, DD-151, DD-157, DD-201, `EV-BENCH-247`, `EV-BENCH-275`.

## DD-443 — [RECORDED] `dd151_comparator.ligand_rmsd_to_crystal` reads any frame above 2.0 nm as a broken periodic image and refuses to score the run, so a ligand that really leaves the pocket is reported as an unscoreable run

**Date:** 2026-10-28. **Status: RECORDED — finding, not fixed.** Found by the independent review of DD-442's design (the replica study), which asked what its scorer does when the study's own "ligand left the pocket" outcome occurs. Validation tooling, not a frozen protocol file.

### Finding

`validation/dd151_comparator.py` raises `ComparatorError` when the maximum pocket-fit ligand RMSD of a run exceeds `IMPLAUSIBLE_RMSD_NM = 2.0` (`dd151_comparator.py:63`, `:249-253`), with the message "that is a periodic image, not a pose". The assumption is sound for the 1 ns DD-151 runs it was written for, where a ligand does not travel 2 nm, and the comparator's docstring says the run is "reported, not scored". Over 5 ns, a ligand that genuinely leaves the pocket crosses the same threshold and is indistinguishable by the comparator from an unwrapped image: both produce the same refusal. No case of either has been observed; the finding is the conflation, not an event.

### Effect

Any consumer that drops a refused run from its denominators would silently let a ligand that left look like a missing run, and so make the remaining replicas look better. The replica study's scorer (DD-442) does not do that: it counts such a replica as pose not kept and excursion exceeded, flags it, and the trajectory is inspected. That handles this study; it does not remove the ambiguity from the comparator.

### Options (the owner chooses)

1. Leave the comparator as it is and document the limit (the status quo plus this entry).
2. Make the comparator distinguish the two cases, for example by re-measuring the ligand's centre-of-mass distance to the pocket under the minimum-image convention for the offending frames, and refusing only when that too is implausible. Small, in validation tooling; it would need its own test and a re-run of `test_dd348_dd151_comparator` and the DD-151 evaluation to show the 50-run result is unchanged.
3. Raise the threshold for longer runs. Rejected here as a number chosen without a measurement behind it.

**Related:** DD-442, DD-348, DD-151, DD-157, `EV-BENCH-247`.

## DD-444 — [IMPLEMENTED] `validate-docking` leaves out a pose it cannot reconstruct instead of voiding the redock, and reports a sampling FAILURE as INCOMPLETE when it did

**Date:** 2026-10-29. **Status: IMPLEMENTED in draft PR (not merged).** Finding F-4 of the 2026-10-28 fresh-Colab-runtime test (`REPORT_colab_fresh_runtime_2026-10-28.md`). Changes `redocking_validation.py` and the `validate-docking` summary in `cli/docking.py`. No frozen file; the owner chose this option (C of A/B/C) on 2026-10-29.

### Problem

Any `Dock2MDError` while reconstructing one pose became a `ValidationError` for the whole redock (`redocking_validation.py`, the loop after "Comparing docked poses..."). On a T4 runtime a GNINA redock of a propylphenol complex (`examples/protein-ligand-basic`, `--exhaustiveness 8 --num-modes 9`) failed on one run with "Reconstruction failed for pose 4" after poses 1 to 3 had reconstructed, no `validation_report` was written, and an identical rerun finished with nine poses and PASS (excellent).

### Root cause

GNINA is stochastic and, for some seeds, emits a strained pose. With `--seed 5` the failure is reproducible (seeds 1 to 4 and 6 to 8 pass): pose 3 puts the chain's terminal methyl C0 2.36 A from ring carbon C5 with normal bond lengths. The raw poses of the passing seeds do not go below about 2.5 A on the same contact measure; sound conformers sit near 3 A. DD-375's `verify_hydrogen_geometry` therefore refuses it (H10 1.50 A from C5, H16 1.43 A from C0), correctly. The guard was right; the defect was that one refused low-ranked pose voided the verdict of the pose that mattered.

### Decision

- A pose that cannot be reconstructed is recorded (`ValidationReport.failed_poses`: pose, score, reason), logged as a warning and left out. Its reason is written to `validation_report.json` (`failed_poses`, `num_poses_docked`), to `validation_report.txt` and to the CLI summary.
- The verdict is the top-scored pose's RMSD, so a top-scored pose that cannot be reconstructed still stops the run, with the same message as before.
- `best_rmsd` and `sampling_status` are taken over the reconstructed poses. A SUCCESS stands (a reconstructed pose is inside the cutoff). A FAILURE cannot be attested when a pose was left out, because that pose might have been the one near the crystal pose, so it is reported as `INCOMPLETE`, a new value beside SUCCESS and FAILURE.
- `num_poses` keeps its meaning (poses in the verdict). The F-C1 guard itself is unchanged.

### Evidence

`tests/unit/test_redocking_validation.py::TestPoseLeftOut` (3 tests): the status rule; a non-top pose of the nine-pose CID 3152 fixture forced to fail is left out, the top-scored pose, its RMSD and the status are unchanged, and the JSON and text carry the reason; a failing top-scored pose still raises. 56 tests in that file, 142 in the three other `validate-docking` test files, all `-m "not slow"` on this branch's source. Not measured: a re-run of the live GNINA seed-5 case through the changed code (the Colab runtime was not used for it), and the slow tier.

### Consumers

**Correction, 2026-10-30 (the sentence originally here was wrong).** It said `validation/run_val_g_pilot.py` counts `sampling_status` values and that an `INCOMPLETE` run correctly counts as neither. Checked against the merged tree: `run_val_g_pilot.py` only classifies a status per run (`classify_sampling_status`, and it passes `rep.sampling_status` through, so `INCOMPLETE` is carried unchanged); it does not tally statuses. The script that tallies is `validation/run_val_g_confirmatory.py`: its summaries count `sampling_status` as `SUCCESS`, `MARGINAL` and `FAILURE` only (lines 500-502 and 538-540), while `sample_size` is `len(results)` (line 522). A run whose sampling status is `INCOMPLETE` would therefore be in the sample size and in none of the three counts, so the three would no longer sum to it. The script can run a validation live (it records `rep.sampling_status`, around line 360) as well as reuse an existing report, so the gap is reachable from new runs, not only old reports. **Fixed afterwards (2026-10-30, branch `validation/val-g-incomplete-bucket`):** both `endpoint_a_sampling` summaries now carry an `incomplete` count next to `success`, `marginal` and `failure`, so the four sum to the runs that have a sampling status. Additive: no existing key changed, and reports written before this change simply lack the key. Not measured: a live VAL-G run through the changed script (compiled only).

**Related:** DD-375 (F-C1 guard), DD-214, DD-118, F-4.

## DD-445 — [IMPLEMENTED] `dock2md` handles no SIGTERM, so a stop of the whole process group during the first minutes of production leaves no checkpoint, and an interrupted production restarts from step 0 (found by the DD-442 preflight)

**Date:** 2026-10-29 (rewritten the same day after an independent review of its first version). **Status: IMPLEMENTED in draft PR (not merged; infrastructure is frozen, so merging needs the owner).** The finding below was written first as RECORDED; option 1 was then implemented (section "Implementation"). Found by preflight (c) of the replica study (DD-442, `DESIGN.md` section 7, step 6c) on the VM `md-runner` (1 x NVIDIA L4, GROMACS 2026.3-conda_forge `nompi_cuda`, Dock2MD `d2461e1`, `--device gpu --threads 8`). At the time of the finding nothing was changed, because infrastructure is frozen (CLAUDE.md section 5).

### What was done

Scratch workspaces from the VAL-004 replica-1 config with `production_length_ns: 1.0` (about 255 s of production on this GPU), SIGTERM sent about 35 s into production, then `dock2md md run <config> --device gpu --threads 8 --resume`. **Every interruption was before mdrun's first periodic checkpoint** (the package passes no `-cpt`, so mdrun's default of 15 minutes applies; `grep -n -- '-cpt' src/dock2md/simulation_engine.py` finds nothing). Three ways of delivering the signal:

| signal sent to | what the run left | what `--resume` did |
|---|---|---|
| the whole process group (what a VM stop or `systemctl stop` does) | `dock2md` exit 143; `production.log` ends at "Received the TERM signal, stopping within 100 steps", with no "Writing checkpoint"; **no `production.cpt`**; ledger row `production running` with no later row | `_continuation_possible` is false without a `.cpt`; the stage was re-run through `grompp` from Step 0 in 251.5 s (the whole 1 ns) |
| `mdrun` only | `mdrun` stopped, **wrote `production.cpt`** (log: "Finished mdrun"), exit 1; ledger row `production failed`, exit code 1 | Read as an ordinary failed stage (DD-396, below) and re-run from Step 0 (256 s), although the checkpoint was intact |
| `dock2md` only | `dock2md` exit 143; **`mdrun` still alive 15 s later** (orphaned), no `.cpt` at that time | not tested (a resume started while the orphan runs would race it for the same files) |

All resumed runs completed with exit 0 and a full trajectory (101 frames to 1000 ps in the first case, checked with `gmx check`).

### What is a defect, what is an accepted trade-off, what is unverified

1. **Defect.** `dock2md` installs no SIGTERM or SIGINT handler. `_run_command` (`simulation_engine.py:676-704`) blocks in `subprocess.run(capture_output=True)`, so a SIGTERM to the process group kills the parent first and `mdrun` loses its output pipe; in the preflight it then wrote no checkpoint. A SIGTERM to `dock2md` alone leaves `mdrun` running as an orphan that keeps writing into the workspace, a hazard to the files of a run that is then resumed.
2. **Accepted trade-off, not new (DD-396).** When only `mdrun` is signalled it exits 1, and DD-396 deliberately classes every positive exit code as an ordinary failure (`md_ledger.py:200-203`: "cannot be told apart from an error"). From the exit code alone that is true. From the evidence on disk it is not: the log says "Received the TERM signal", a `.cpt` newer than the `.tpr` exists and "Finished mdrun" is present. That reading was never tried. Reopening it belongs with DD-396.
3. **Unverified.** (a) The mechanism of case 1 (the closed pipe is an inference; a race with the immediate resume was not excluded). (b) **Scope.** After the first periodic checkpoint (15 minutes into production) a `running` ledger row plus `.tpr` plus `.cpt` would most likely meet `_continuation_possible` (`simulation_engine.py:241-246`) and continue with `mdrun -cpi`, losing at most 15 minutes. That was not tested. The statement "`--resume` restarts production from step 0" is therefore established only for an interruption in the first 15 minutes of a stage. (c) That the 5 ns study's resume behaviour on GPU matches this.

`--resume` on a **completed** workspace exits 0 and skips every MD stage (0.0 s), but re-runs ACPYPE and the trajectory analysis. The rewritten `param/ligand.acpype/*` files differ from an independent run only in the timestamp in the first line; `analysis/` outputs are byte-identical apart from the `.whole.xtc_offsets.npz` cache and new `#...#` backups; `run_manifest.json` and `PROVENANCE.md` are rewritten.

### Effect

No scientific result changes: a restarted production starts from the NPT end state with the same settings and is a complete run, and none of the twelve study runs was interrupted. The cost of an early interruption is one production run's wall time (about 21 min for 5 ns on VAL-004 at the measured 346-355 ns/day; up to about 1 h for VAL-010 at 141 ns/day); after the first periodic checkpoint at most about 15 minutes (unverified). The orphan case is a real hazard to the workspace files.

### Implementation (option 1, branch `fix/dd445-forward-sigterm`)

All in `src/dock2md/simulation_engine.py`, for `mdrun` commands only (label starts with `mdrun`): the child runs under `Popen`, with `start_new_session=True` when handlers can be installed (main thread only); a SIGTERM/SIGINT handler forwards the signal once; `communicate()` keeps draining the pipes so `mdrun` checkpoints; the old handlers are restored afterwards. The stage is recorded with exit code `-signum` and a new `SimulationInterrupted(SimulationError)` is raised, which DD-396's existing rule (`exit_code < -1` is an interruption) turns into an `mdrun -cpi` continuation on `--resume`. `grompp`, `genion` and `pdb2gmx` are untouched; no ledger or resume code changed. An independent review found, and the branch fixes, three defects of the first version: the `-cpi` fallback caught the interruption and restarted the stage (overwriting the checkpoint), `md batch` with `on_failure: continue` went on to the next item (it now stops, whatever `on_failure` says), and a signal arriving after `mdrun` had already exited 0 was recorded as an interruption.

Evidence (tree: `fix/dd445-forward-sigterm`, `PYTHONPATH=<worktree>/src`, GROMACS 2026.3 CPU `-nt 8`, CID 3152 complex): SIGTERM at 15, 25, 150 and 600 s into production, and 45 s into a 0.02 ns production (the slow test `test_sigterm_during_real_production_is_forwarded_and_resume_continues_with_mdrun_cpi`), was forwarded, `mdrun` wrote its checkpoint ("Received the TERM signal"), the ledger held `failed,-15`, and `--resume` ran `mdrun -cpi (continuation)` with no `grompp` and all four stages `completed`. Two earlier slow-test failures were test sizing, not the fix: the signal came 2 s after the first step, so the continuation had to redo almost the whole 0.05 ns run (about 18 min on this CPU) under a 600 s engine timeout and timed out; the test now uses 0.02 ns, a signal 45 s in, and a 1800 s timeout. Fast tiers on the merged tree: unit `-n 4` 6596 passed, 16 skipped; integration 171 passed, 11 skipped. Not measured: a GPU run, and an interruption after the first periodic 15-minute checkpoint.

Known limits, not fixed: (a) a SIGHUP or SIGQUIT (ssh disconnect, Ctrl-\) no longer reaches `mdrun`, because it is in its own session, and `dock2md` dying then leaves it orphaned; (b) a second SIGINT/SIGTERM is ignored, so a hung `mdrun` needs SIGKILL; (c) on Windows `send_signal(SIGINT)` raises and SIGTERM is a hard kill, yet is recorded as a graceful `-15`. If any of these matters it is a new entry.

### Options (as designed; option 1 was implemented)

1. **Handle the signal** (smallest design, all in `simulation_engine.py`): for `mdrun` commands only, run the child with `Popen(start_new_session=True)`; while it runs, install a main-thread handler for SIGTERM and SIGINT that forwards the signal once and sets a flag, with `communicate()` still draining the pipes so `mdrun` writes its checkpoint; restore the old handler afterwards and skip it off the main thread. In the `_run_stage` failure branch, if the flag is set write the `failed` row with `exit_code=-signum`; `read_interrupted_stage` already treats values below -1 as an interruption, so the ledger and resume code need no change. `grompp`, `genion` and `pdb2gmx` stay untouched. Validation evidence (slow, real GROMACS): SIGTERM to the process group about 35 s into production leaves a `.cpt`, a `failed,-15` row and no live `mdrun`; `--resume` then runs `mdrun -cpi` with no production `grompp` and a continuous time axis; the same with SIGTERM to the `dock2md` pid only; a `grompp`-time kill produces no continuation; plus a fast test with a fake `gmx` that traps TERM.
2. Treat a GROMACS-handled stop as an interruption by reading the log and the checkpoint (reopens DD-396).
3. Leave the code and write the limit into the documentation: a production interrupted in its first 15 minutes restarts from its beginning, and a stop of the process group can orphan `mdrun`.

**Related:** DD-076, DD-396, DD-442, DD-439, `DESIGN.md` of DD-442 (preflight 6c).


## DD-446 — [RECORDED] Validation G's Tier-2 oracle follows one half of a self-contradictory specification: the design says the target charge is the CCD's and also that it is the pH 7.4 state, and the executed oracle checks only the CCD half

**Date:** 2026-10-31. **Status: RECORDED — finding; the re-score it called for was frozen in `docs/validation/VAL_G_ORACLE_RESCORE_FREEZE.md` and run, see the addendum (`EV-BENCH-277`).** Found by the 2026-10-30 manuscript-readiness review (`Gromacs/REPORT_manuscript_readiness_2026-10-30.md`) and confirmed against the tree at `27c39e1` by an independent Opus audit. Validation tooling and its evidence; no protocol, template or `src/` change.

### Finding

`docs/BENCHMARK_DESIGN.md` says both of the following about the formal-charge check of the Tier-2 oracle (§13.5, "Formal Charge Comparison & Protonation Handling", lines 2402-2404 at `27c39e1`; 2404-2406 after the wording note added under the title on 2026-10-31):

1. "The target net formal charge Q_CCD is derived directly from the wwPDB CCD reference entry."
2. "For standard drug-like molecules with clear physiological pKa values (e.g. carboxylic acids pKa < 5, aliphatic amines pKa > 9), the target formal charge must strictly match the physiological ionization state at pH 7.4 (e.g., carboxylate −1, amine +1). Spurious neutralization (e.g. protonating a carboxylate to neutralize charge) is classified as `PARAM_CORRUPT`."

The two cannot both hold, because the CCD deposits most ligands in the neutral, gas-phase form: **all 88 CCD references in the `stage3_rerun_dd244` tree, and 107 of the 108 evaluable references in the headline run, are net neutral.** `evaluate_tier2_fidelity` step 4 (`validation/stage3_execution_harness.py:495-505`) implements only (1): it requires every mapped atom's formal charge to equal the CCD's. The cohort, however, was built on (2): the S4 stratum was selected on `properties.formal_charge`, computed at pH 7.4 by `compute_physiological_formal_charge` (see DD-447).

The two halves give opposite verdicts on one output. Arm 2 (Dock2MD) assigns the CCD charge, so it is always net neutral (82 of 82 stored SDFs in the dd244 tree); Arm 1 (`obabel -p 7.4`) ionises (net charge differs from the CCD in 37 of 88 there). Under (1) Arm 1's ionised carboxylates are silent errors; under (2) they are the correct state and Arm 2's neutral carboxylic acids are the errors. The headline of `EV-BENCH-230` (Arm 2 103/120 against Arm 1 49/120; 56 Arm 1 `PARAM_CORRUPT`, 54 of them charge differences) is the (1)-only reading, and for S4 it is decided by construction: the stratum was chosen for its pH 7.4 charge and then scored against a neutral reference.

### What the ledger already says, and what it gets wrong

`EV-BENCH-230` (finding added with `EV-BENCH-231`) states that the oracle's reference is the neutral CCD form and that Arm 1's charge differences are pH 7.4 ionisation, and `EV-BENCH-232` shows the net charges are identical across Open Babel 3.1.1 and 3.2.1. Both are correct. The same passage calls the choice "a modelling choice the benchmark fixed by construction". That is wrong: the pre-data specification (`BENCHMARK_DESIGN.md` §13.5, line 2404 at `27c39e1`) and the cohort manifest fixed the opposite for ligands with clear pKa values. The contradiction itself was not recorded anywhere before this entry.

### Effect

Not on any measured number: every stored verdict is reproduced exactly from the stored SDFs by the executed oracle (Gate 0 of the freeze: 108/108 per arm, arms 1, 2 and 3). On the interpretation: "Arm 1 produced 56 silent chemical errors" is not supportable as stated, and neither is its mirror. What is supportable is that the arms differ in the protonation state they assign, and that Dock2MD reproduces the reference's state and assigns none of its own (`src/dock2md/cli/reconstruction.py:479-482`, DN-002).

### Resolution (the owner chooses what the manuscript claims)

1. **Re-score the stored outputs, no re-run**, under pre-specified oracle variants, frozen and committed before any variant is computed: V0 the executed oracle (primary of record, unchanged), V1 protonation-insensitive, V2a the frozen pH 7.4 net-charge target, V2b the same with only the two defects of DD-447 corrected. All are reported whatever they show. See the freeze.
2. State in the manuscript that Dock2MD reproduces the reference's protonation state and does not model pH-dependent ionisation; add a pointer from DN-002 to this entry. Whether Dock2MD should warn when a reference-chemistry ligand carries an ionisable group is a separate question, not decided here.
3. Amend the passage in `EV-BENCH-231` that calls the choice "fixed by construction" in the ledger entry that records the re-score, not in place.

### Addendum (2026-10-31): the re-score has run

Frozen and pushed (`bdb2976`) before any variant was computed, then run on the stored outputs (`EV-BENCH-277`). Gate 0 held (the executed oracle reproduces all 648 recorded verdicts). Result: with the formal-charge step set aside (V1), Arm 1 passes 102 of 120 and Arm 2 103 (discordant 3 : 2, p = 1.0); 53 of Arm 1's 56 silent errors are pure charge disagreements; the other three are two bond-order errors shared by arms 1, 3 and 5 and the phosphate pseudo-stereo artefact present in every arm. Under the cohort's own pH 7.4 target the S4 stratum inverts (Arm 2 0/20 or 3/20 against Arm 1 12/20 or 15/20), but that target is incomplete (DD-447), so neither arm is shown to have the right pH 7.4 state. No difference from template-aware preparation is detected under any variant (no equivalence margin was set). The manuscript consequence is fixed in the freeze §6: no claim of better heavy-atom chemistry than conventional preparation; `103/120 against 49/120` is agreement with the CCD reference protonation state; Dock2MD reproduces the reference's state and models no ionisation (DN-002).

**Related:** DD-447, DD-245, DN-002, DN-014, `EV-BENCH-228`, `EV-BENCH-230`, `EV-BENCH-231`, `EV-BENCH-232`, `EV-BENCH-277`, `docs/BENCHMARK_DESIGN.md` §13.5.

## DD-447 — [RECORDED] `compute_physiological_formal_charge` mislabels part of Validation G's S4 "charged" stratum and ignores most ionisable groups, so the cohort's pH 7.4 target is not a pH 7.4 target

**Date:** 2026-10-31. **Status: RECORDED — finding, not fixed; the cohort manifest is frozen and stays as it is.** Found alongside DD-446 by the same audit; the three nitro systems below were re-checked directly on the stored CCD references.

### Finding

`validation/stage3_cohort_pipeline.py:1117-1139` computes the per-ligand `formal_charge` that the S4 stratum and the cohort manifest use:

- It returns the raw CCD charge immediately if that is nonzero. `8K5J_AVJ` (hercynine, a trimethylammonium betaine with a free carboxylic acid: raw +1, physiologically a zwitterion of net 0) is therefore labelled +1.
- It counts every `[N+]` as a quaternary cation. A neutral nitro group is `[N+](=O)[O-]`, so **9JVI_A1EDG, 9JR6_A1L38 and 9JW4_A1EDH, neutral nitro compounds, are labelled +1** and sit in S4.
- It recognises only carboxylic and sulfonic acids (as −1 each) and the permanent-cation `[N+]` pattern. Amines, amidines and guanidines, phosphates, tetrazoles and phenols are not considered, although the design's own example is "aliphatic amines pKa > 9 … amine +1".

### Measured on the frozen cohort (`val_g_stage3.yaml`, reference SDFs under `stage3_rerun_208/runs/*/common/`)

- S4 targets: −1 in 15, +1 in 3, −2 in 2. The three +1 systems are exactly the three nitro compounds above. **17 of the 20 S4 ligands are charged by the carboxylate or sulfonate rule; 3 are mislabelled neutral molecules.**
- 25 of 120 systems have a nonzero target (S4 20; S6 5). 115 have a reference SDF; the manifest value equals the function's output for all of them, so the labels are exactly what the function returns.
- The function was run at cohort construction (`stage3_cohort_pipeline.py:907`, `:1963`) and its output was frozen with the manifest before any arm ran.

### Effect

DD-446's V2a (the frozen target) inherits these labels; V2b corrects exactly the two named defects (the three nitro systems to 0, `8K5J_AVJ` to 0) and nothing else, so the amine, amidine, phosphate and tetrazole gaps are not corrected and are reported as a limitation of any pH 7.4 reading. No new SMARTS or pKa rule is introduced, because a rule chosen with the results known would be oracle shopping, and `obabel -p 7.4` is itself a SMARTS pKa model, so a hand-written target would be nearly circular in Arm 1's favour. The S4 stratum remains valid as an ionisation-handling stratum for 17 of 20 ligands; the manuscript must not describe all 20 as charged.

### Options

1. Leave the function and the manifest as they are (frozen), document the defects here and in the freeze, and report V2a and V2b (recommended; the cohort is a frozen dataset).
2. Fix the function for future cohorts only, with a test on nitro groups and zwitterions. Small, in validation tooling; it must not alter `val_g_stage3.yaml`.
3. Replace the rule with a named external predictor (for example Dimorphite-DL) for a new cohort. Out of scope for this study.

**Related:** DD-446, DD-237, DD-239, `EV-BENCH-230`, `docs/BENCHMARK_DESIGN.md` §13 (S4 stratum).

## DD-448 — [RECORDED] The parity pre-screen's fetch helpers give up after one 15-20 s attempt and report a transient network failure as `PARSE_ERROR`, so 275 of 308 "unevaluable" Population C candidates were not chemistry at all

**Date:** 2026-10-31. **Status: RECORDED — fixed for Population C; Population B's exposure is unknown.** Found while acquiring Validation F's fresh cohort (Population C) for the pre-publication readiness work.

### Finding

`validation/acquire_and_screen_population_b.py` fetches CCD ideal SDFs and mmCIFs with a single `urlopen` (15 s and 20 s timeouts), swallows every exception and returns `None`, and `check_tier_parity` turns that into `PARSE_ERROR` with reason `CCD_FETCH_FAILED` or `CIF_FETCH_FAILED`. On this machine (a slow link; one DNS failure was seen the same afternoon) the first full Population C acquisition classified **308 of 563 level-3 candidates as unevaluable, of which 186 were `CCD_FETCH_FAILED` and 89 `CIF_FETCH_FAILED`**, leaving 242 consistent and 13 discrepant deposits, below the planned 300-entry floor. Fetching four of those URLs by hand a few minutes later returned HTTP 200 with the expected sizes, so the failures were transient. Only 33 of the 308 were chemistry reasons (29 incomplete or ambiguous atoms, 4 bond-assignment failures).

### Effect

A transient failure silently removes a deposit from the candidate pool and is indistinguishable, in the manifest, from a deposit that cannot be parsed. It cannot make a Dock2MD result look better (it acts before any build), but it shrinks the pool and could bias it toward small files. For Population B, 125 of 863 screened candidates were parse exclusions (`population_b_candidate_pool_audit.json`), and the reasons were not recorded, so **how many were transient fetch failures is unknown**. The Population B cohort of 600 and every Dock2MD result on it are unaffected in kind (they were run on whatever was selected), but its selection pool may be smaller than it should have been.

### Fix (Population C only)

`validation/acquire_population_c.py` now downloads every candidate's CIF and CCD ideal SDF before the parity screen, with six attempts, exponential backoff and a 90 s timeout, validates the content, and records `prefetch_failed_after_retries` in the manifest counts. The screen then reads the cache. A failure that survives retries stays `PARSE_ERROR` with its fetch reason, so it is counted separately from chemistry reasons. The Population B module is not edited.

### Options for Population B (not taken)

1. Leave it and state the unknown (this entry).
2. Re-run its pool screen with the retrying prefetch and compare the pool; it would not change the frozen cohort and would need a new labelled analysis.

**Related:** DD-242, `EV-BENCH-222`, `docs/BENCHMARK_DESIGN.md` §10.15.

## DD-449 — [RECORDED] Validation F gets a fresh, frozen Population C: 472 deposits named in no earlier manifest, an independent output check, and an endpoint that separates success, refusal and crash

**Date:** 2026-10-31. **Status: RECORDED — design frozen in `docs/validation/VAL_F_POPULATION_C_FREEZE.md` before any build; result in `EV-BENCH-279`.** Validation tooling and evidence only; no `src/` change.

### Decision

Population B's "0 of 592" is weakened by three things (the fix was written after the cohort exposed the errors and tested on it; the independent check used RDKit; most of the 592 already matched their CCD). Population C is every eligible X-ray deposit released from 2026-01-01 to 2026-10-31 that no manifest, corpus or earlier population names, one per UniProt target, with a ligand gate and CCD/InChIKey independence: **449 deposits whose stereo matches the CCD by the pre-screen and 23 that do not**, 50 of them strictly post-fix. It is built once through the shipped CLI, scored by a label-independent RDKit deposit check and by an Open Babel InChI check of the built ligand against the wwPDB's published descriptor, and reported as success, refused and crashed, never pooled.

### What it can and cannot show

It can show whether any build changes stereochemistry on fresh matching deposits (upper 95% bound about 0.82% for zero events in 449) and whether the gate refuses the discordant ones. It cannot speak for deposits the independent pre-screen cannot parse (91 excluded), for more than one entry per target, or for anything but X-ray structures released in 2026. Any event is a new finding and is not fixed and re-run within the cohort.

**Related:** DD-242, DD-217, DD-448, `EV-BENCH-222`.

## DD-450 — [RECORDED] `run_population_c.py` classified "Unable to parse receptor" as a refusal, although the freeze and Population B call an unreadable input a crash

**Date:** 2026-10-31. **Status: RECORDED — finding; results corrected from the recorded messages, nothing re-run.** Found while reading the refusal messages of the Population C run (`EV-BENCH-279`).

### Finding

The driver's input-fault pattern (`_INPUT_FAULT_RE`: "not found", "No ligand", "could not find", "Could not parse", "FileMissing", "No such file") does not match the message Dock2MD gives for an unreadable receptor, "Unable to parse receptor '...'". Two systems (13CH_DGD, 9Z69_DGD) were therefore recorded `refused:other_typed_refusal`; the driver tally was 453 success, 18 refused, 1 crashed. The freeze (§4) defines an input fault as a crash, and Population B counted its three receptor-parse failures as crashes (`EV-BENCH-222`), so the corrected tally is 453 / 16 / 3.

### Effect

It would have flattered the tool by two refusals (a loud refusal is a feature; an unreadable input is not) and made the Population B and Population C crash counts incomparable (CLAUDE.md §0.8). The stereo result is unaffected. `val_f_population_c_report.json` carries both labels per system. The driver is left as run, because its hash is part of the freeze.

### Options

1. Keep the driver as run and state the correction (taken).
2. For any future cohort, extend the pattern to "Unable to parse" and classify typed `Dock2MDError` messages about unreadable inputs as crashes by message, with a test on the exact text. Small, in validation tooling; it must not change the recorded Population C labels.

**Related:** DD-449, DD-448, `EV-BENCH-222`, `EV-BENCH-279`.

## DD-451 — [RECORDED] For 10 of the 453 Population C ligands, the wwPDB's published InChI descriptor disagrees with the same component's ideal SDF, so the descriptor cannot serve as a stereo reference without checking

**Date:** 2026-10-31. **Status: RECORDED — finding about reference data; no Dock2MD change.** Found by hand-reviewing the 10 mismatches of the frozen output check (`EV-BENCH-279`).

### Finding

Dock2MD is given a component's ideal SDF as its chemistry reference. The frozen output check compared the built ligand's Open Babel InChI stereo layers with the wwPDB's published `_pdbx_chem_comp_descriptor` InChI for the same component. For 10 successful builds the two disagree. In every one the built ligand equals the ideal SDF: the Open Babel InChI of the ideal SDF equals the output's in all 10 (for 9RAY_A1JD1 Open Babel first failed because the ideal SDF spells chlorine `CL`; with the spelling corrected in a scratch copy its InChI equals the output, so the result is 10 of 10), the heavy-atom coordinates are unchanged from the deposit, and RDKit placement reproduces the CCD stereoisomer. What differs is the descriptor against its own ideal SDF, in three ways: the descriptor leaves a centre or double bond undefined where the ideal SDF defines it (9OA5, 9OLE, 9Q8D, 9UJ1, 9IG5); or it has opposite stereo at a defined centre (9IG5, 9QRK, 9RAP, 9UAD, 9N23). The constitution and hydrogen layers (`/c`, `/h`) of descriptor and output are identical in all 10; an earlier draft of this entry also named a tautomer difference, which came from RDKit's rendering of the descriptor and is not supported by the InChIs.

### Effect

An output check against the published descriptor reads 10 correct builds as stereo changes (2.2% of successes, 2.06% of consistent-stratum successes), and a further 33 builds are undetermined because the constitution layer differs. Which of the two wwPDB sources is right was not decided here, and is not Dock2MD's to decide: Dock2MD reproduces the ideal SDF it is given. Any manuscript sentence that reports the output check must state the reference it used. The same disagreement is the likely cause of part of Population B's Reference-Discrepancy Registry (`EV-BENCH-228`); that link is not tested here.

### Options

1. State it and quote both the frozen result and the adjudication (taken).
2. For a future cohort, make the output reference the ideal SDF itself (InChI of the ideal SDF through the same tool) and keep the descriptor as a flagged secondary; this needs a new freeze.

**Related:** DD-449, DD-450, `EV-BENCH-228`, `EV-BENCH-279`.

## DD-452 — [RECORDED] Three Population C crashes: two photosystem II receptors above the PDB format's atom capacity, and one build (9ZUZ_A1C32) that fails with a pose/reference mismatch no check explains

**Date:** 2026-10-31. **Status: RECORDED — all three causes identified; see the addendum for 9ZUZ.** Raised by the independent review of `EV-BENCH-279`, which found the crashes were relabelled (DD-450) but not root-caused.

### Finding

**13CH_DGD and 9Z69_DGD** ("Unable to parse receptor"). Both entries are photosystem II structures: the extracted receptor files hold 101,847 and 102,456 atoms. The fixed-width PDB format has five columns for the atom serial, so a file beyond 99,999 atoms cannot be written in the standard form; the extraction step wrote non-numeric serials on the hetero atoms (`HETATMA0000`, `HETATMA0001`) and Dock2MD's receptor parser refuses the file. This is a format-capacity limit of the input, the same class as the "format capacity limits" `BENCHMARK_DESIGN.md` records for Population B, and probably the cause of Population B's three receptor-parse failures (8FC1, 8FC2, 8FC4); their atom counts were not checked here. It is a refusal to read an input too large for the format, not a stereo finding, and it is correctly a crash in the sense of DD-450.

**9ZUZ_A1C32** ("the docking pose has 32 heavy atoms and the reference ligand 32, but they do not match as the same molecule", with 18 reference atoms unplaced). **Root-caused later the same day (addendum below).** Checks made before that: the deposited ligand SDF and the reference ideal SDF have identical element multisets and identical bond lists in the same atom order, and every deposit bond length is chemically ordinary (shortest 1.23 A, longest 1.74 A for C-Cl); the reference spells chlorine `CL` and the deposit `Cl`, but repeating the build on a scratch copy with the spelling corrected fails identically, so spelling is not the cause; the receptor's hetero atoms (sulfate, ethylene glycol, proline) have valid elements. The build also prints RDKit's `Failed Expression: anum > -1` before the error, which points at an unknown element symbol somewhere in the inputs that was not located. D (the deposit check) says the deposit matches its CCD, so this is a build that should have worked.

### Effect

None of the three bears on the stereo result. The first two limit what Population C says about very large complexes: they are in the denominator as crashes and the report says why. The third is a package defect on an ordinary-size complex (addendum).

### Addendum (2026-10-31): 9ZUZ_A1C32 is two defects, one fixed (DD-454, merged in #474) and one left to the owner

Tracing the build in-process with a wrapper on `Chem.Atom` found the `anum > -1` source: the DD-199 MCS partial-match fallback built `Chem.Atom("CL")` from upper-cased elements, which RDKit rejects (**DD-454**, fixed in draft PR #474; every ligand with chlorine or bromine that reached that step crashed). With that fixed, 9ZUZ still fails, now for its real reason: the atom mapper's name-based first strategy accepts synthetic `<symbol><index>` SDF atom names that coincide for different atoms (the reference SDF interleaves hydrogens, the pose is heavy-atom-only), and the cross-check then refuses a pose whose bond graph equals the reference exactly (**DD-455**, recorded with options, not fixed). The recorded Population C outcome (crashed) is unchanged; the diagnostic reruns were not scored.

### Options

1. Leave the two format-capacity cases as a stated limit (taken); a future cohort could exclude entries above 99,999 atoms before the run, as a freeze rule, not after.
2. Locate the `anum > -1` source (done: DD-454) and decide the name-collision behaviour (DD-455).

**Related:** DD-450, DD-449, `EV-BENCH-222`, `EV-BENCH-279`.

## DD-453 — [RECORDED] The 600 s ACPYPE timeout turned at least some Validation G parameterizations into `PARAM_FAIL`, and the comparator's "no difference" rests partly on them; an idle-host supplement is frozen

**Date:** 2026-10-31. **Status: RECORDED — design frozen in `docs/validation/VAL_G_TIMEOUT_RERUN_FREEZE.md` before the re-run; result in a later `EV-BENCH` entry.** Raised by the manuscript-readiness review.

### Finding

All 49 `PARAM_FAIL` arm-systems of `EV-BENCH-230` (10) and `EV-BENCH-231` (39), over 21 systems, are ACPYPE 600 s timeouts on a loaded host. They decide most of the template comparator's discordances (all 9 for Arm 2 against Arm 4, 8 of 9 against Arm 5), so "no difference between Dock2MD and template-aware preparation" is partly a statement about host load. A single smoke re-run of one of them (`29AK_A1J1V`, Arm 2) parameterised successfully in 356 s, so the timeout was shorter than at least this ligand needs even without heavy load.

### Resolution

Re-run exactly the 49 once, with the unchanged dispatcher, the recorded net charges and a 3600 s timeout; report recorded and supplement values side by side; change nothing recorded. Reading rules are in the freeze.

**Related:** DD-446, `EV-BENCH-230`, `EV-BENCH-231`, `EV-BENCH-277`.

### Addendum (2026-10-31, after the supplement ran): three statements above are corrected

Result: `EV-BENCH-281`. An independent Opus review re-derived it from the raw files and found three things in this entry and its freeze to correct. The freeze is frozen and is not edited; the corrections live here.

1. **"Idle-host" is inaccurate.** The host was not idle: the load average rose from 3.4 to between 11.5 and 29.5, CI runs overlapped the run (02:33-03:26 and 04:30-04:49 UTC), and the 4 workers ran alongside them. The heading, the script docstring (`rerun_val_g_param_timeouts.py:1`) and the result file's `study` field keep the word because the script and the result file are hash-pinned and the heading is the entry's name; read it as "a longer-timeout supplement on a host that was less loaded than the original but not idle".
2. **The 356 s inference does not follow.** The Finding says a smoke re-run that succeeded in 356 s shows the timeout "was shorter than at least this ligand needs even without heavy load". 356 s is below 600 s, so that run shows the opposite: that ligand fits inside the original timeout at low load. The same input took 1481.8 s in the supplement, about four times longer, which is consistent with load explaining that arm-system (one smoke run; the supplement job started at load 3.4 and ended at 22.3). Across the 48 that parameterised, 11 finished in under 600 s although the load average at the end of their jobs was 11.5-29.5 (median 1178 s; 6 took 1800 s or more; load was recorded only at the start and end of each job), so the recorded timeouts were partly load and partly ligand cost.
3. **The recorded "no difference" is not solely a statement about host load.** Under the supplement no comparator arm-system timed out, comparator `P_MD` equals the T2-only counts, and the discordances fall to 0 (Arm 4) and 2 (Arm 5), both Arm 5 bond-order errors. See DD-459 for how that may be read.

## DD-454 — [IMPLEMENTED] `Chem.Atom` was handed upper-case element symbols ("CL", "BR"), so the DD-199 MCS partial-match fallback aborted for every ligand containing chlorine or bromine

**Date:** 2026-10-31. **Status: IMPLEMENTED; merged to `main` in #474 (`759fafd`, 2026-10-31) on the owner's merge grant after an Opus review.** Found while root-causing Population C entry 9ZUZ_A1C32 (`EV-BENCH-279`, DD-452). Tree measured: `origin/main` `27c39e1` plus this change; tests run with that worktree's `src` first on `PYTHONPATH`.

### Finding

RDKit's `Chem.Atom` accepts `"Cl"`, not `"CL"`: `Chem.Atom("CL")` aborts with `Element 'CL' not found` (`Failed Expression: anum > -1`). `ConnectivityMatcher.partial_match_mcs` builds its molecules from element lists that `_mcs_partial_fallback` has just passed through `.strip().upper()` (`chemistry.py:1224-1227`), so any ligand with a two-letter element (Cl, Br, Se, and metals) crashed that step, and the crash was caught and reported as "no partial match". Two other sites (`chemistry.py:118`, `rdkit_utils.py:65`) pass `atom.element` unchanged and break if a parser supplies an upper-case symbol, which the PDB element column does. The step runs only after the three exact strategies and the threshold retry have failed, which is why most chlorinated ligands built: their exact mapping succeeded and the step was never reached.

### Change

One helper, `rdkit_element_symbol` (first letter upper, rest lower), in `rdkit_utils.py`, used at the three `Chem.Atom(...)` sites. Behaviour changes only where RDKit would have aborted. `tests/unit/test_rdkit_element_symbol.py` pins the helper, `perceive_adjacency` on `CL`/`BR`, and `partial_match_mcs` on a Cl/Br chain; on `27c39e1` the last two fail (`RuntimeError` and a `None` result), on the branch they pass. 1,184 existing mapping, parser, RDKit and ligand tests pass on the branch.

### Known hazard (independent review, 2026-10-31)

Every symbol `Chem.Atom` accepted before is returned unchanged, so nothing that worked can change. But some upper-case input that used to raise now resolves to a real, different element: `NA` to sodium, `CD` to cadmium, `HG` to mercury, `NE`, `HO`, `CS`, `OS`. PDBQT types are protected (`AUTODOCK_ELEMENTS` maps `NA`/`OA`/`SA`/`HD` first). The exposure is `ComplexLigandParser` (`parser.py:1398-1404`): when the PDB element column is empty it takes the first two letters of the atom name without capitalising, so an alpha carbon `CA1` becomes `CA`, now calcium. Before, `perceive_adjacency` raised and `LigandComparator._connectivity_pairs` returned `None`; now it runs with calcium's covalent radius. The effect is bounded, because an atom whose element is wrong no longer equals its reference element and so cannot be matched, but it is no longer a clean failure. `receptor_ligand_extraction.py:925` makes the same guess with one letter and capitalises. Making the parser guess consistent is a separate change and a separate DD; it is not made here.

### What it does not fix

9ZUZ_A1C32 still fails after this change, for a different reason (DD-455); the crash had hidden it.

**Related:** DD-199, DD-452, DD-455, `EV-BENCH-279`.

## DD-455 — [RECORDED, CLOSED BY DD-460] The atom mapper refuses a pose whose graph matches the reference exactly, because synthetic SDF atom names (`C5`) collide with different atoms in a reference that has interleaved hydrogens

**Date:** 2026-10-31. **Status: RECORDED — root cause found; fixed by DD-460 (option 2).** Root cause of Population C entry 9ZUZ_A1C32 (`EV-BENCH-279`, DD-452).

### Finding

For 9ZUZ_A1C32 the deposit ligand SDF and the CCD ideal SDF have the same 32 heavy atoms in the same order and the same 35 bonds, and the bonds perceived from the deposit's 3D geometry equal the reference's exactly. `AtomMapper.map_with_status()` nevertheless fails, with the debug log: "Positional fallback rejected: name match for 'C5' disagrees with file order", "Graph fallback rejected: name match for 'C5' disagrees with the connectivity-based match", the DD-199 Step 1 variants "produced an isomorphism but it disagrees with an existing name match -- rejected", and Step 2 "MCS partial match disagrees with an existing name match for 'C5'". `LigandParser._parse_sdf` names every atom `<symbol><running index over all atoms>` (`parser.py:957`). The reference SDF lists its hydrogens interleaved with the heavy atoms (`CL C C H C H C H ...`), so its `C5` is the fifth atom overall; the heavy-atom-only pose's `C5` is the fifth heavy atom. The names coincide for different atoms, the name-based first strategy accepts them as a match, and every later strategy then correctly finds a graph that disagrees with that match and the safety cross-check (designed to catch a genuinely wrong ligand) refuses.

### Effect

A loud refusal, never a silent wrong result, but of an input that is correct: 1 of 472 Population C deposits (0.2%). It will recur for any SDF-derived pose whose atom order matches the reference's heavy-atom order but whose running indices differ from the reference's, i.e. whenever the reference interleaves hydrogens and the pose is heavy-atom-only. The code already treats element-only pose names as non-informative for name matching (DD-262, `chemistry.py:1295-1298`); synthetic `<symbol><index>` names generated by Dock2MD's own SDF reader carry no more information.

### Independent review of this diagnosis (2026-10-31)

Confirmed from the code: `_map_by_name` (`chemistry.py:1363-1409`) pairs the reference `C5` (fifth atom overall, behind an interleaved hydrogen) with the pose `C5` (fifth heavy atom); the element check passes because both are carbon; `_positional_fallback`'s cross-check (`chemistry.py:1467-1483`) rejects first, and `_graph_fallback`, the three Step 1 variants and Step 2 MCS each find a valid match that disagrees with that name pair and reject it. The same synthetic names also make the mapper accept wrong input (DD-458).

### Options (the owner chooses; not implemented)

1. Leave it and document the limit (a hydrogen-interleaved reference with a heavy-atom-only SDF pose can be refused).
2. Treat names generated by `_parse_sdf` as non-informative, exactly as DD-262 does for element-only names, so the graph strategies decide. **Detect them from where they came from, not from a pattern**: set a flag in `_parse_sdf` (`parser.py` around line 958) and at `parser.py:1141`. A `<symbol><index>` regex would misfire on real CCD names, whose first atoms (`C1`, `N1`) coincide with the file index. This option also removes the false acceptances of DD-458. What could regress: ligands that now map by name or position go to `_graph_fallback`, which can exhaust `SEARCH_BUDGET` on highly symmetric ligands or fail when the pose geometry gives a poor bond perception and then fall through to Step 1/2; logs get noisier, as with DD-262. It needs tests (the 9ZUZ pair, a wrong constitution that must be refused, a pose with real names) and a review of DD-199 and DD-262. A smaller variant, retry without name anchors when the cross-check fails, fixes 9ZUZ but not DD-458 and is not recommended. A cheap extra is to use the pose SDF's own bond table instead of perceiving bonds from geometry.
3. Write the pose SDF in the reference's atom order. Not possible for user-supplied poses.

**Related:** DD-199, DD-262, DD-452, DD-454, `EV-BENCH-279`.

## DD-456 — [IMPLEMENTED] A metal ion no shipped force field parameterizes is refused at the structure gate instead of being dropped with a log warning (NEG-006)

**Date:** 2026-10-31. **Status: IMPLEMENTED; merged to `main` in #475 (`a8c2fd8`, 2026-10-31) on the owner's merge grant after an Opus review; the negative-control result is `EV-BENCH-282`.** It was a scientific gate (structures with Mo, W, Pt and similar ions now refuse by default). Closes the open item DD-202 §5 option 3 and the one failing negative control (NEG-006). Design from an independent Opus review; tests run with this worktree's `src` first on `PYTHONPATH`, on `origin/main` `27c39e1` plus this change.

### Finding

`filter_out_ligand_lines` keeps single-atom HETATM residues named in `METALS` and drops every other metal, with a warning (`md_receptor_extraction.py` `scan_metal_ions` / `_report_metal_scan`). A Mo, W, Pt, Au, ... ion that the structure may depend on therefore left the system, and the run completed and looked valid. That is the failure DD-201 refuses for a ligand-coordinating site; `md_receptor_extraction.py:104-108` recorded the wider refusal as "deliberately not made". `python -m validation.negative.runner` reproduced it on NEG-006 (a Mo ion 2.4 A from CYS SG): 9 of 10 controls refused, this one did not.

### Decision

Refuse by default at `metal_coordination.gate_structure`, the gate both MD orchestrators already call (`md_run_orchestrator.py:802`, `md_prepare_orchestrator.py:174`), with the existing `metal_site.policy` (`refuse` default, `acknowledge` to proceed). The shared line filter is unchanged: it also serves `prepare-complex` and the corpus builders, and DD-201 keeps refusals out of it.

- **Trigger:** exactly `scan_metal_ions`'s `unsupported` list: a single-atom HETATM whose element is in `_UNSUPPORTED_METAL_ELEMENTS` and whose residue is not in `METALS`, excluding residues matched by the ligand selector. It is not a distance rule, so it cannot fire on the halide counter-ions (DD-210) or on Na, K, Ca, Mg, which are in `METALS` and kept. Every unsupported metal is refused, not only coordinated ones: a first-shell condition would rest on a cutoff and would not exempt the realistic false positive (heavy-atom phasing derivatives such as Au, Os, Ir bind Cys and His anyway).
- **`acknowledge`:** proceeds; `md run` already records the drop as `metals_dropped_unsupported` in the run manifest (`md_provenance_capture.py:745`), `md prepare` logs it. One acknowledgement therefore covers two limitations (a ligand-coordinating site the model cannot represent, and a removed metal); a separate key was not added because researchers do not choose between them.
- **New:** `UnsupportedMetalError(MetalCoordinationError)`, `enforce_unsupported_metal_policy`, the wiring in `gate_structure`. No orchestrator, MD protocol, template, topology, restraint or scheduler file is touched.

### Evidence

`tests/unit/test_dd456_unsupported_metal_gate.py` (19 cases): the NEG-006 complex refuses; `acknowledge` proceeds with a warning; Zn, Na, Ca, Mg, Cl, Br and iodide do not trigger; a multi-atom residue containing Mo is not a bare ion; the ligand residue is excluded and the same ion under another name is still refused; the shared filter still only warns; an unknown policy is refused. The NEG-006 probe now calls `gate_structure` (it called the filter, which could not refuse by design) and NEG-006 is pinned in `test_negative_controls.py`. Full fast tiers on the branch: unit 6,613 passed, 15 skipped; integration 171 passed, 11 skipped. `gate_structure` has only the two MD orchestrators as callers, so Validation F and G (their own build paths) are unaffected. `expected_failure` in `corpus.yaml` is unchanged (no corpus version bump); its header comment still says NEG-006 fails and should be updated when this merges.

### Review findings (independent Opus review, 2026-10-31; each reproduced before acting)

- **Fixed in this PR.** (1) The refusal said "no shipped force field parameterizes" for a caesium ion named `CES` (CHARMM style), although caesium is parameterized under the name `CS` and only the residue name is unrecognised. The message now says so and tells the user to rename the residue. (2) The NEG-006 probe caught every exception as a refusal; it now catches `UnsupportedMetalError` and reports any other exception as a crash (CLAUDE.md section 0.8). (3) The message no longer says the whole system loses the ion; it says Dock2MD drops it when it derives the receptor from this structure.
- **Open, not introduced by this change, now recorded.** The gate acts only on the scanner's `unsupported` list, so three kinds of silent drop remain: a supported element under an unrecognised residue name (`ZN2` with element ZN, `CAL` with element CA: dropped by the filter, gate passes; reproduced), a metal with no element column (`MO` with an empty column: scanner reads an empty element, dropped, gate passes; reproduced), and, for `md prepare`, the drop is only logged (no manifest). A follow-up could refuse any single-atom HETATM with a metal element that the filter does not keep. `build_structure_triage` scans without excluding the ligand residue (a small inconsistency with the gate).
- **Receptor plus complex mode.** `gate_structure` runs on `config.docked_complex_path` whenever one is given. When a separate receptor is also supplied the receptor is not derived from that complex, so the refusal can be stricter than the loss it prevents. It errs on the safe side and `acknowledge` lifts it; scoping it to the derived-receptor path would need an orchestrator edit and was not made.

### What changes for a user

Only complex-mode `md run` / `md prepare` on a structure containing such an ion: it used to build without the metal and now refuses. No test fixture or `validation/systems` input contains one (DD-202 §4: the corpus holds Zn, Na and Ca). Not checked: the separate-receptor route (no complex file) skips the gate and is presumably refused by `pdb2gmx`.

**Related:** DD-111, DD-201, DD-202, DD-210, NEG-006.

## DD-457 — [RECORDED] The Validation G Arm 3 code comments call its input "raw crystal coordinates" and its perception "coordinate-perception", but the PDB it writes carries CONECT records with bond multiplicity

**Date:** 2026-10-31. **Status: RECORDED — finding; the file is frozen (hash pinned by the template-comparator freeze), so the comments are not edited.** Raised by the Opus review of the optional CONECT-stripped re-run.

### Finding

`validation/stage3_dispatchers.py` (Arm 3, around lines 1661-1677) writes the arm's input with `Chem.MolToPDBFile(crystal_mol, ...)` under the comments "Geometry-based chemical perception from raw crystal coordinates" and "Invoke Open Babel coordinate perception". `Chem.MolToPDBFile` writes `CONECT` records for a molecule that has bonds, and `crystal_mol` is built from the CCD-transferred molecule, so Open Babel received the CCD's bond multiplicity. `EV-BENCH-231` had already measured this for Arms 1, 3 and 5 (stripping the multiplicity changed what Open Babel perceived for 7I8M_A1B0B); the comments and the arm labels ("coordinate-perception control", "geometry fallback") were never corrected.

### Effect

None on any measured number. The arm labels would mislead a reader of the code or of `BENCHMARK_DESIGN.md`: Arms 1 and 3 measure protonation handling and template use, not perception from coordinates alone, and the shared input favours Open Babel (the bond orders were supplied). The manuscript text carries the corrected description (`VALIDATION_AMENDMENTS_2026-10-31.md`).

### Options

1. Leave the frozen file and keep the correction in the ledger and the manuscript (taken).
2. If a coordinate-only comparison is ever wanted, strip the `CONECT` records and run it as a new, separately frozen study (see DN-041).

**Related:** DN-041, DD-446, `EV-BENCH-231`, `EV-BENCH-277`.

## DD-458 — [RECORDED, CLOSED BY DD-460] The atom mapper reports `complete` for a constitutional isomer and for a pose whose atom positions are exchanged, whenever the synthetic SDF atom names and the element order coincide

**Date:** 2026-10-31. **Status: RECORDED — finding, reproduced at the mapper only; fixed by DD-460.** Raised by the independent review of DD-455 and reproduced here before filing.

### Finding

`LigandParser._parse_sdf` names every atom `<symbol><running index>`, and a full name match is taken by the mapper's first strategy without any graph check. Reproduction (`origin/main` `27c39e1`; reference written with explicit hydrogens, pose heavy-atom only, both through `LigandParser` and the generic pose loader, then `AtomMapper(...).map_with_status()`), with the heavy-atom element sequence equal on both sides:

| reference | pose | mapper result |
|---|---|---|
| pentanoic acid | pentanoic acid (control) | `complete`, 7 of 7 |
| pentanoic acid | 2-methylbutanoic acid (a constitutional isomer) | `complete`, 7 of 7 |
| pentanoic acid | pentanoic acid with the coordinates of carbons 0 and 3 exchanged | `complete`, 7 of 7 |
| pentanoic acid | pentanamide (different elements) | refused ("Elemental composition differs") |

The element check works; the graph is never consulted once the names agree.

### Effect and what was not checked

A wrong constitution, or a pose whose atom labelling contradicts its geometry, can be mapped as correct. What a later stage then does with such a mapping (bond-order transfer, hydrogen optimisation, the identity gate) was **not** run end to end here, so this entry claims only the mapper's status, not a wrong output. The inputs that trigger it need the reference and the pose to list their heavy atoms in the same element order, which is the normal case for a pose derived from the reference by the docking tool, so the realistic exposure is a user pairing a pose with the wrong reference of the same composition, not an everyday failure. It is the mirror image of DD-455: the same synthetic names that wrongly reject a correct pose (DD-455) wrongly accept an incorrect one.

### Options

1. Leave it and document the limit.
2. Make the name strategy honour graph agreement: treat names generated by the SDF reader as non-informative (the flag-based option 2 of DD-455), so the graph decides in both directions. One change fixes DD-455 and DD-458.
3. Add a bond-length or graph sanity check after any name-based full match. Narrower, but leaves DD-455.

**Related:** DD-455, DD-262, DD-199, DD-454.


## DD-459 — [IMPLEMENTED] A non-significant Arm 2 against Arm 4 / Arm 5 contrast is read as "no difference detected", never "equivalent": the template-comparator freeze pre-specified the latter without an equivalence margin

**Date:** 2026-10-31. **Status: IMPLEMENTED — reading corrected in the ledger and the manuscript; the frozen documents are not edited.** Raised by the independent Opus review of `EV-BENCH-281`.

### Finding

`docs/validation/VAL_G_TEMPLATE_COMPARATOR_FREEZE.md` section 5 says that if the Arm 2 against Arm 4 contrast is not significant, "Dock2MD's CCD pathway is **equivalent in MD validity to the practitioner template recipe**". The manuscript followed it: `RESULTS_VALIDATION_G_COMPARATOR.md` ("read as equivalence in MD validity"; "found equivalent"), `PUBLICATION_SCOPE.md` ("Claim equivalence, not superiority"; "found equivalence"), and the manuscript `README.md`. Non-significance of a paired test is not evidence of equivalence: no equivalence margin was set, so no test of equivalence was possible, and the test has little power to reject a modest difference. The DD-453 freeze (section 5) is explicit that "No result is called equivalent"; the two frozen documents contradict each other.

What the data do support, with the numbers behind each statement:
- Recorded run (`EV-BENCH-231`): Arm 2 92 of 108 against Arm 4 93 (4 : 5, p = 1.0) and Arm 5 95 (3 : 6, p = 0.51). Nine discordances each, almost all ACPYPE timeouts on a loaded host.
- Supplement (`EV-BENCH-281`, ACPYPE given 3600 s): 0 discordances against Arm 4 and 2 against Arm 5, of 108. In the supplement, the two-sided 95% Clopper-Pearson upper limits on the discordance rate, computed after the data were seen, are 3.4% and 6.5% (the discordance rate bounds the absolute difference in `P_MD`; for the results of record, 9 of 108, the same limit is 15.2%); they describe this cohort and one run on a loaded host. A McNemar test on two discordances cannot reach significance (minimum p = 0.5 exact, 0.48 with the comparator freeze's continuity-corrected test; with 0 : 0 no test exists and p = 1.0 is a convention), so "non-significant" says little by itself; the discordance counts and the bounds are the information.

### Decision

1. The sentence the paper may use is "no difference between Dock2MD and template-aware preparation is detected", quoting the discordance counts and, where the supplement is cited, the upper bounds. "Equivalent" and "equivalence" are not used for this comparison.
2. The recorded results of `EV-BENCH-230`/`231` stay the results of record. Sentences that quote the recorded 92 / 93 / 95 keep their timeout caveat; sentences that quote the supplement may drop it (the DD-453 rule), but the supplement host was itself loaded.
3. Both frozen documents stay as written (DD-195, DD-199: a frozen record is superseded, not edited). This entry supersedes section 5's first bullet of the template-comparator freeze.
4. If an equivalence claim is wanted, it needs a margin chosen before looking at new data and a test of equivalence; none exists, and the existing data were seen.

### Manuscript changes made with this entry

`RESULTS_VALIDATION_G_COMPARATOR.md`, `positioning/PUBLICATION_SCOPE.md` (the note under the claim table, the Validation G row, and the "may not claim" bullet) and `README.md` now say "no difference detected" in place of "equivalent / equivalence".

**Related:** DD-453, DD-446, `EV-BENCH-231`, `EV-BENCH-281`.

## DD-460 — [IMPLEMENTED] The atom mapper no longer takes a name Dock2MD generated itself (`C5`, element plus running index) as evidence of identity; connectivity decides (closes DD-455 and DD-458)

**Date:** 2026-10-31. **Status: IMPLEMENTED; merged to `main` in #476 after two Opus reviews, on the owner's delegation ("your decision", then "do according to your recommendation" once Opus agreed).** Design decision: DD-455's option 2, which DD-458 notes fixes both defects. Tree measured: `origin/main` `a8c2fd8` plus this change, tests run with that worktree's `src` first on `PYTHONPATH`.

### Change

- `Atom.name_is_synthetic: bool = False` (`models.py`): True when `name` was built from the element and a running index. The default False keeps every name of unknown origin as real, so nothing changes where the flag is not set.
- Set at every place that invents such a name: `LigandParser._parse_sdf` and the reconstruction constructor in `parser.py`, `rdock_parser._atoms_from_mol`, `gold_parser._atoms_from_mol`, and `rdkit_utils` when the RDKit atom has no `name` property (a present `name` property is a real name). The coordinate-transfer copy in `chemistry.py` propagates it.
- `AtomMapper.map_with_status`: when every heavy atom of the reference, or of the pose, has a synthetic name, no name evidence is used. The name step is skipped; the positional fallback then refuses by its existing rule (it needs a name anchor); the connectivity strategies and the DD-199 identity gate decide. The skip is logged at INFO. The three existing "no name match" messages drop to INFO when the *pose's* names are synthetic (the DD-262 check looks at the pose only); a synthetic reference against a real-named pose still logs them as warnings. `MappingResult.name_evidence_used` is False for such pairs, because `ambiguous_pose_names` / `ambiguous_reference_names` stay empty (the generated names are unique) although the mapping now rests entirely on connectivity. Real names are untouched.
- `RDKitTopologyExtractor.to_rdkit` no longer writes a generated name into the RDKit `name` property, so a round trip through RDKit keeps the flag (a written name would have come back as a real one).
- The flag is detected from where the name came from, not from a `<symbol><index>` pattern, because a pattern would misfire on real CCD names whose first atoms (`C1`, `N1`) coincide with the file index.

### Measured

`tests/unit/test_dd455_synthetic_atom_names.py` (10 cases, real SDFs through `LigandParser` and `AtomMapper`). On `a8c2fd8` the DD-455 cases fail (a correct pose returns `failed`; so do chlorobenzene and an ibuprofen-like ligand against a hydrogen-interleaved reference) and the two DD-458 cases fail (a constitutional isomer is reported `complete`; exchanged coordinates are mapped by label to the wrong atoms); on the branch all 10 pass.

The real pair, `A1C32_ideal.sdf` (CCD ideal, hydrogens interleaved) against the Population C deposit ligand `9ZUZ_A1C32_ligand.sdf` (heavy atoms only): `a8c2fd8` gives `failed`, 0 of 32; the branch gives `complete`, 32 of 32, equal to the file-order identity, no element mismatch.

DD-455 is therefore not specific to 9ZUZ_A1C32: it affects any hydrogen-interleaved SDF reference paired with a heavy-atom-only SDF pose, and the three synthetic cases above all fail the same way. Why Population C hit it only once in 472 was not investigated here, so its 0.2% is not a general rate.

Regression: `tests/unit` and `tests/integration` with `-m "not slow"`, 6,819 passed, 26 skipped (untracked data and other), after the review fixes; slow tier not run. `EV-BENCH-279`'s recorded Population C outcome for 9ZUZ_A1C32 stays `crashed`; it is not re-scored.

**Real corpus, both trees** (CCD ideal SDF as reference, Population C deposit ligand SDF as pose, 472 pairs, outcomes kept apart): `a8c2fd8` 471 `complete`, 1 `failed`; the branch 470 `complete`, 1 `partial`, 1 `failed`. Three pairs differ: `9ZUZ_A1C32` `failed` to `complete` (the DD-455 case, equal to the file-order identity); `10YS_A1DCD` `complete` to `partial` (an MCS match covering 39 of 39 heavy atoms, so bonds perceived from the deposit geometry differ from the reference by at least one bond); `9WY9_F3S` `complete` to `failed` (a 7-atom iron-sulfur cluster; the geometry-perceived graph has 6 rings against the reference's 3, so the DD-199 identity gate refuses). Both regressions are loud refusals or a labelled partial, never a silent wrong mapping, but they are correct pairs the old name match accepted. Net on this corpus: one recovered, two lost. Under added coordinate noise (independent Gaussian per coordinate, same-order pairs that used to map by name) nothing changes up to about 0.10 A; at 0.15 A six of seven ligands that mapped and transferred before are refused or partial. Real crystal deposits sit in that range for poorly resolved ligands and metal clusters.

### What it can change, and what was not checked

- Pairs that used to map by name (both sides SDF-derived, same atom order) now go through the connectivity strategies, which perceive bonds from the pose geometry. Where that perception is wrong (distorted crystal geometry, metal clusters) the pair is now refused or mapped `partial`; where it is right the DD-458 acceptances of a constitutional isomer or of exchanged coordinates are gone. Opus shuffled meso and pseudo-symmetric poses (80 of 80 complete on the branch; on the unfixed tree 60 `failed` and 20 `complete` with wrong atoms) and found no case where the change lets a wrong mapping through.
- Options weighed after the corpus re-map are in the Resolution below.
### Resolution (2026-10-31, second Opus review)

Causes of the two Population C changes, checked against the raw files:
- **`10YS_A1DCD` (`complete` to `partial`).** The deposit ligand SDF's own bond table lists C-C bonds of 0.95, 1.03 and 1.19 A and one of 1.75 A (39 atoms, 45 bonds against the reference's 44): a collapsed cyclobutane, non-physical geometry. The old name match never looked at it; the recorded Population C outcome was `success` with a matching InChI (`popc_joined.json`) and stays so. A re-run would now be refused, which is the outcome DD-199 is meant to give for a pose like this, but it is a change to a recorded corpus outcome and is stated here as deliberate.
- **`9WY9_F3S` (`complete` to `failed`).** Bonds perceived from the geometry include three Fe-Fe contacts (reference 9 bonds, perceived 12; the mapper's own message: ring count 3 against 6), which the CCD does not list as bonds. The recorded Population C outcome is already `refused` (`DD-040_metal`, hydrogen optimisation refuses a bonded transition metal with no MMFF parameters), so no recorded outcome changes; only the stage and the reason of the refusal. The perception defect is DD-461.

Options, prototyped in scratch copies of the branch by Opus and not merged:
- **C, use the pose SDF's own bond table.** Recovers neither pair, because those SDFs' bond tables already contain the extra bonds (they were derived from geometry). It also accepts, by label, a pose whose coordinates contradict its own bond table (the DD-458 exchanged-coordinates case), and needs bonds on `DockingPose`, against that class's docstring. Rejected.
- **D1, accept file order when names are synthetic, elements match in order and every reference bond appears in the geometry.** Recovers all 472 pairs and keeps the DD-458 isomer protection, but would accept 10YS's collapsed ring, the same blind acceptance as before, through a new acceptance path that needs its own review. Not taken.
- **D1 limited to metal-metal extras.** Recovers `9WY9_F3S` only; belongs with DD-461.

Decision: merge as is. What would change it: the owner counts 10YS's geometry as acceptable deposit noise (then D1 is the closer fit); a re-map of docking-engine SDF poses (rDock/GOLD) shows losses beyond these two; or the 10YS refusal changes a Validation F/C figure the manuscript cites (the recorded Population C counts are not re-run, so none changes now).

- The flag lives in memory. A coordinate-transfer result keeps the reference's generated names (`C5`) and the PDB writer writes them; re-parsing that file reads them as real names. No current mapping site maps two such files against each other, but nothing prevents it.
- `ComplexLigandParser`'s two-letter element guess (DD-454 hazard) is a separate change. The Population C builds were not repeated.

**Related:** DD-199, DD-262, DD-452, DD-454, DD-455, DD-458, `EV-BENCH-279`.

## DD-461 — [IMPLEMENTED] Bonds perceived from geometry include metal-metal contacts, so a ligand that is a metal cluster (Fe3S4 in `F3S`) is refused by the DD-199 identity gate as a different molecule

**Date:** 2026-10-31. **Status: IMPLEMENTED (2026-11-07), option 2; see the addendum.** Recorded 2026-10-31 as a finding. Found while checking the two Population C pairs that changed under DD-460.

### Finding

`ConnectivityMatcher.perceive_adjacency` (`chemistry.py:84`) uses RDKit's distance and covalent-radius connect-the-dots perception. For `9WY9_F3S`, a 7-atom Fe3S4 cluster, the CCD reference has 9 bonds; the perceived graph has 12, the extra three being Fe-Fe contacts of 2.71-2.78 A (Opus measurement; the mapper's own refusal reports ring count 3 against 6). The identity gate then refuses the pair "beyond what a single mis-perceived bond would explain". Before DD-460 the pair was mapped by name and never reached perception. Any ligand that is a metal cluster, or that has metal atoms within covalent distance of each other without a listed bond, meets the same refusal on the connectivity route.

### Effect

A loud refusal of a correct pair. In Population C the recorded outcome for `9WY9_F3S` is already `refused` (`DD-040_metal`), so no recorded result changes. Not measured: how many other metal-containing ligands in the corpora behave this way.

### Options

1. Leave it; the DD-040 refusal already covers bonded transition metals later in the pipeline.
2. Exclude metal-metal edges from the perceived graph when the reference lists none (a prototype limited to metal-metal extras recovered `F3S` and nothing else). Needs its own tests and a review of what it does to genuine metal-metal bonds.

### Addendum 2026-11-07 — option 2 IMPLEMENTED

**Status: IMPLEMENTED (2026-11-07).** Reproduced first at `225c1409` with the real inputs (CCD `F3S_ideal.sdf`, deposited 9WY9 F3S): 9 reference edges, 12 perceived, gate refused on ring count 6 against 3. `AtomMapper` now perceives the pose graph through `_perceive_pose_adjacency`, which calls `ConnectivityMatcher.drop_unlisted_metal_metal_edges` at all four sites (identity gate, strategy 3, Step 1 retry, Step 2 MCS). Edges between two metals are dropped only when the reference graph lists **no** metal-metal bond at all. A per-pair rule was rejected: before a mapping exists no pose metal can be paired with a reference metal, so whole-reference is the only well-defined and the more conservative form; a reference listing any metal-metal bond leaves perception untouched, and a perceived graph without a metal-metal edge is returned as the same object. `perceive_adjacency` and `LigandComparator` (both sides perceived, no reference) are unchanged. With the fix the pair maps `complete`, every reference bond landing on a perceived pose bond. Tests: `tests/unit/test_dd461_metal_metal_perception.py`. Not measured: how many other metal-containing ligands in Populations B/C change outcome, and the full `dock2md build` on 9WY9 (it still stops at the DD-040 metal refusal downstream). Residual risk: a pose whose true graph has a metal-metal bond the reference omits would now pass the gate; the reference's bonds are what the output carries either way.

**Related:** DD-040, DD-199, DD-460.

---

## DD-462 — [IMPLEMENTED] A failed command prints one `DOCK2MD_OUTCOME:` line to stderr that separates a typed error from an unexpected one; exit codes do not change

**Date:** 2026-11-01. **Status: IMPLEMENTED.** Decided on the maintainer's delegation ("if it needs a decision, take it with Opus help") after an independent Opus review of the options. Issue #484.

### Finding

`main()` in `src/dock2md/cli/__init__.py` returned exit code 1 both for a typed `Dock2MDError` (logged without a traceback) and for any other exception (logged with one). A script or a failure tally that reads only the exit code pools a loud refusal with a crash, which makes the refusal look like a defect (the project's own rule is to report succeeded, refused and crashed separately).

### Decision

Keep every exit code (1 for both branches, 130 on interrupt). Add one line to **stderr**, printed with `print()` so log configuration cannot suppress it:

- `DOCK2MD_OUTCOME: typed_error <ExceptionClass>`: Dock2MD stopped on a condition it anticipates.
- `DOCK2MD_OUTCOME: unexpected_error <ExceptionClass>`: an exception nobody anticipated (a crash).
- `DOCK2MD_OUTCOME: interrupted`.

A successful run prints nothing new. The marker deliberately says `typed_error`, not `refused`: a typed error is not always a refusal (Population C classes "ligand not found" as an input fault, and a failed `mdrun` is also typed), so the class name is what a tally uses to separate them.

### Options considered

1. Leave it. Rejected: the ambiguity is real and the issue asked for it.
2. **Chosen:** additive stderr marker. Checked by grep: tests pin `returncode == 1` for typed errors (`test_dd060b_error_hardening.py`, `test_dd337*`, `test_dd276_ligand_own_site_real.py`), the Colab notebook only tests `== 0`, and the validation tallies (`validation/run_population_c.py`, `rerun_population_b_*`, `run_development_rerun.py`) parse `Dock2MD failed` and `Traceback`; an added line breaks none of them.
3. A distinct exit code for refusals. Rejected: breaking for every script that tests for exactly 1, and argparse already uses 2.

### Evidence

`tests/unit/test_dd462_cli_outcome_marker.py`: each branch keeps its exit code and prints exactly one marker; success prints none; the `reconstruct-ligand` missing-reference case (issue #480) ends as `typed_error LigandDetectionError` with no traceback, as a subprocess.

### Limits

The marker reports which branch caught the exception, not whether the input was valid: a typed error raised for an internal inconsistency is still `typed_error`. Commands that catch errors themselves and return a nonzero code without raising (for example batch drivers that tally per compound) print no marker. Documented in `CHANGELOG.md` (Unreleased) and `CONTRIBUTING.md`.

### Amendment 2026-11-02 — every nonzero exit is marked

The limit above (a handler that returns nonzero without raising printed no marker) is closed. `main()` now also prints `DOCK2MD_OUTCOME: reported_failure exit_code=<n>` when the dispatched handler returns a nonzero integer (the `md`, `reconstruct`, `dock`, `chembl` handlers and the no-command help path return 1 this way), and `DOCK2MD_OUTCOME: exit_requested exit_code=<n>` when `SystemExit` carries a nonzero code, which is how argparse reports a usage error (exit 2); the `SystemExit` is re-raised unchanged. `--help` (exit 0) and success print nothing. Exactly one marker is printed per nonzero exit: the raising paths never reach the return-code check. Tests: `tests/unit/test_dd462_cli_outcome_marker.py` (11), including real subprocess runs of a usage error (exit 2), the no-command case (exit 1) and `--help` (exit 0).

Still not covered: a child process Dock2MD launches (GROMACS, ACPYPE, a docking engine) that fails is reported by Dock2MD as a typed error, not as that child's own exit code.

**Related:** issue #484, DD-060B, DD-337, `EV-BENCH-222`.

## DD-463 — [IMPLEMENTED] The receptor's alternate-location choice is recorded in `run_stage.receptor_preparation` of the run manifest; the warning no longer offers a flag `run` lacks

**Problem (issue #504).** For a `.pdb` receptor with residues that have more than one altloc conformer, receptor preparation picks code `A` (or the first sorted code) and passes it to Meeko (`docking_runner.py`, DD-121). It logged a warning and recorded nothing, so a manifest could not show which conformer a run was docked against.

**Verified while fixing it.** `--default-altloc` exists only on `validate-docking` (`cli/docking.py`); `run` and `dock` have no flag or YAML key for it, so there the choice is always automatic. The warning told `run` users to pass that flag, and `docs/USAGE.md` said Dock2MD "deliberately refuses to make that choice". Both were wrong. DD-121's justification (conformer pairs are typically tied at 50/50) is not checked by the code, which never reads occupancy; an Opus review of corpus 4EY7 found `A` to be the minor conformer for three of four residues (0.43/0.57, 0.45/0.55, 0.44/0.56), while 3HTB is 9 of 10 tied. That finding comes from the review's probe, not from a committed test, and is **unverified here**.

**Decision.** Record-only, no behaviour change.
- `docking_runner._choose_default_altloc` is the single chooser; Meeko's `--default_altloc` and the record both come from it.
- `receptor_altloc_record` builds `{"altloc": {"code", "selection": "automatic"|"explicit", "residues", "codes_present", "occupancies"}}`; `PreparedReceptor.receptor_preparation` carries it from the vina, smina and gnina runners, `coordinator.py` copies it to `RunStageDetail.receptor_preparation` (omitted when `None`).
- Absent for a `.pdbqt` receptor (used as given, never inspected), the flexible-residue path, and receptors without altlocs. Absence therefore does not prove "no altlocs".
- Resume is unaffected: the value is derived on every invocation and is not an input.

**Not decided here.** Whether `run`/`dock` should gain a `docking.default_altloc` option, and whether untied (occupancy-different) altlocs should be refused instead of tie-broken, are the owner's questions and would each be their own DD. `validate-docking`'s report does not record the altloc either (`redocking_validation.py`); out of scope.

### Evidence

`tests/unit/test_docking_runner.py::TestReceptorAltlocRecord` (6 tests: automatic and explicit selection, a 0.43/0.57 occupancy record, absence for no altlocs and for `.pdbqt`, chooser consistency, warning text, manifest field). Fast suite on the worktree source (`PYTHONPATH` set; `7db4c07` plus the commit): 7069 passed, 29 skipped, 0 failed. Real Meeko was not run on a multi-altloc receptor for this change, and whether the reconstruction/PLIP path removes duplicate altloc atoms is unverified.

## DD-464 — [IMPLEMENTED] A run that defines no docking box is refused; there is no receptor-centroid fallback, and every box records its provenance

**Problem (issue #502).** With no box given, `run` and `dock` docked in a 20 Å cube centred on the receptor's coordinate centroid (`coordinator.py` `_resolve_box`, `utils.py` `box_size`), with no run-time message. The only guard, the DD-256 overlap refusal (`reference_box.py`, fewer than 5 receptor atoms enclosed), cannot fire on that box. It was the last default in the package that changes the docking result without being declared, refused or recorded (CONTRIBUTING.md named it as the known exception).

**Decision (owner approved 2026-11-03, after an Opus review of the options).** Refuse. `RunConfig.__post_init__` raises when no box mode resolves, next to the existing "at most one box mode" rule (DD-132), so the YAML loader, the flags-only `run` and `dock`, and programmatic use are covered by one check. The centroid branch of `_resolve_box` is removed, and an explicit box now carries `BoxProvenance(mode="explicit")`, so the manifest records where a box came from (before, `box_provenance` was written only for autobox modes). There is no opt-in centroid mode: a user who wants the centroid passes it as `--box-center`. The message names every way out and says that a size alone is not a box. The flags-only paths turn the `ValueError` into `parser.error` (exit 2), as the YAML path already did.

**Evidence.**
- *The centroid box is not the site.* The package's own box functions, run by the Opus review on eight corpus receptors with the ligand removed, gave a centroid box enclosing 367 to 438 receptor heavy atoms (so DD-256 never fires) and containing the whole crystal ligand in 1 of 8 cases; centroid-to-ligand distances were 5.9 to 13.2 Å (4EY7/E20: 12 of 28 ligand atoms inside; 1OYT/FSN: 3 of 30; 1MRQ/STR: 10 of 23; 3HTB/JZ4: 8 of 10; 1CIL/ETS: 19 of 19). The probe script was not committed; these numbers are the review's and are **not reproduced here**. No docking run was made, so "the crystal pose cannot be reached" is inferred from Vina's search-box rule, not measured.
- *Three earlier defects ended in the same silent fallback with exit 0:* DD-246, DD-408 and DD-411. A refusal would have stopped each.
- *The loader reached the centroid through five shapes* (no `box`, `box: {}`, every mode `enabled: false`, `autobox_receptor: false`, and `box: {size: [...]}` alone, which dropped the requested size). All five are refused and pinned by `tests/unit/test_dd464_no_default_box.py`.

**Blast radius, measured.** About 470 fast-suite tests built a `RunConfig` with no box (427 through the YAML loader), concentrated in a few shared helpers; none reached `_compute_receptor_centroid` through `RunEngine`. Their helpers now supply an explicit box, and the tests that pinned the fallback now assert the refusal. Of the shipped templates only `workflow_minimal.yaml` reached the fallback (`workflow_standard.yaml` and `workflow_advanced.yaml` already set a box); it now ships an active example box with a "REQUIRED, replace" comment. `docs/examples` had none. Not checked: the slow tier, the Colab notebooks and the `model_dataset` path.

**Consequence for users.** A configuration that relied on the fallback now stops at load with an error that names the fix. `workflow_minimal.yaml`'s example coordinates are the same example values `workflow_standard.yaml` already ships (DN-007's pattern of active example values in a template): a user who does not replace them still docks into a box that does not match their receptor, and only DD-256 (fewer than 5 receptor atoms enclosed) can catch that. That remains an open weakness, not a new one.

**Not decided here.** Whether the template's example box should instead be commented out so a copied template also refuses until edited (the `***` placeholder convention would do this); that is template work for the owner (see `HANDOFF_2026-11-03_template_audit_findings.md`). `_compute_receptor_centroid` stays in `run_engine/box.py` for `redocking_validation.py` and its own tests.

**Timing.** Behaviour change after the 0.5.0 source (`5d7c818`): the manuscript describes that source. The manuscript statements that list the centroid box among the automatic choices are tracked in the manuscript repo's `OPEN_ISSUES.md` F1 and `positioning/mapping/CAPABILITY_CLAIMS.md`. The 0.5.0 tag is the owner's.

### Evidence

`tests/unit/test_dd464_no_default_box.py` (16 tests: the refusal and its message, a size alone, each box mode accepted, the five YAML shapes, flags-only `run` and `dock` exiting 2, explicit-box provenance, the shipped minimal template). Fast suite on the worktree source with the dock2md env first on `PATH`: see the PR description for the final counts.

**Related:** issue #502, DD-048, DD-128, DD-132, DD-246, DD-256, DD-408, DD-411, DN-007, DD-463.

## DD-465 — [IMPLEMENTED] The full workflow template is `workflow_standard.yaml` (formerly `workflow_advanced.yaml`); the short standard is retired; a run states the ranking it will apply

**Problem.** Four workflow templates overlapped: `workflow_minimal`, a 93-line `workflow_standard`, a 301-line `workflow_advanced` and `workflow_existing_docking`. A change made to one was not always made to the others. The clearest case is DD-241, which made the old short standard rank by the docking score alone and said the weighted recipes stay in the advanced file. The two files then disagreed on the ranking default, and the owner's rule is that a feature present in several templates is configured the same way in all of them (only the minimal template may omit features). DD-241's worry was that a copied starter applies a combined ranking without the user noticing.

**Decision.**
- `workflow_advanced.yaml` is renamed `workflow_standard.yaml`, content kept (only the header changed). The old 93-line standard is kept byte for byte at `docs/archive/templates/workflow_standard_retired_2026-11-04.yaml`. The shipped workflow templates are `workflow_minimal` (docking only, the `init` default), `workflow_standard` (every option) and `workflow_existing_docking` (the input is finished docking output).
- `init --template` accepts `minimal|standard`. `advanced` is refused with "renamed 'standard'; use --template standard" (`project_init.RETIRED_TEMPLATE_NAMES`, `cli/init._template_name`). It is not kept as an alias.
- **The ranking default is the weighted example, not docking score alone.** `workflow_standard` and `workflow_existing_docking` both carry `strategy: weighted_rank_sum` with `docking_score` 0.40 and `hydrogen_bonds` 0.20, labelled in the file as examples. The package is built for multi-metric ranking; the weights in the file show a user how to write it; and in `run` ranking is reached only through the interaction analysis (`interactions.enabled: false` is a dock-only run with no ranking), so a docking-score-only default would run reconstruction and PLIP and then rank by a number that did not need them. This reverses the part of DD-241 that moved the starter to `single`; the old short standard, which carried it, is retired. The filtering default of DD-241 is unaffected.
- **The concern behind DD-241 is answered in the backend, not in the YAML.** `describe_ranking_recipe` (`ranking.py`) gives one line, for example `Ranking: weighted_rank_sum over docking_score 0.667, hydrogen_bonds 0.333 (as set in your workflow file).` `run`, `dock --config` and `interactions --config` print it when they start (not with `--quiet`). The manifest already recorded strategy, metrics, effective weights and the weights as written (DD-183, `RunStageDetail.ranking_*`); the run-start line is new, because DD-178 suppresses the renormalization warning whenever any metric is switched off, which the shipped templates do, so before this a user keeping the shipped weights was told nothing at run time.

**Alternatives considered.** Keeping `single` in the starter and the weighted recipe only as `[OFF]` lines (done first in this PR, then withdrawn: more text in the file, the package's main feature hidden, and the `single` default still pays for PLIP). Keeping all four templates and fixing only the ranking default (leaves two overlapping `run` templates). An `advanced` alias with a warning for one release (not chosen).

**Verified.** A review of the earlier version of this diff (Opus, read-only) loaded the old short standard and the scaffolded new standard with `load_workflow_config`: every `run_config` field identical, and old advanced against new standard differing only where the ranking was changed (which has since been reverted, so the new standard now equals the old advanced file apart from its header). `dock2md validate-config` accepts it. `tests/unit/test_dd465_ranking_recipe_notice.py` pins the notice text, including the shipped template's. A real `dock2md run --config` on the shipped file printed the notice before failing on an empty ligand file, as expected. Fast suite: see the pull request.

**Limits.**
- Behaviour change for anyone who started a project from the old short `standard`: it now gets the weighted example ranking. `--template advanced` shipped in v0.4.0, so scripts that pass it fail with a pointer to `standard`. Both are in `CHANGELOG.md`.
- The weighted default is a scientific default with no enrichment result behind it (the benchmark that would give one, Validation D, is unexecuted). The weights are examples, printed and recorded, not validated.
- Docking-score-only ranking still goes through the interaction analysis in `run`. Letting `run` rank by docking score without PLIP would be a new feature with its own DD; it is not done here. Whether `dock2md rank` already covers that case from a docking summary was not checked.
- Two accepted spellings remain for the same setting, by loader: `score_gate` (top-level or under `complex_generation`) and the flat or mode-block `docking.box`. `workflow_existing_docking` uses flat `complex_generation.include_hetatm` / `validate` where `run` accepts only the nested `reconstruction` form, and `output.keep_*` takes path-or-null there against true/false/path in `run`; unifying them is a schema change and is not done here. `workflow_minimal.yaml` still uses the flat box; it is left alone because PR #507 changes that block.
- Defect found and reproduced, not fixed here: in `workflow_existing_docking`, `output.keep_complexes: true` raises a raw `TypeError` (`Path(True)` in `analysis_workflow_config.py`) instead of a refusal. Filed as issue #509.
- The notice is printed by the CLI layer, not the run engine, so a run started from Python through `RunEngine` does not print it; the manifest still records the recipe.

**Related:** DD-177 (the same rename for the MD templates), DD-165, DD-178, DD-183, DD-241, DN-007, issue #170.

## DD-466 — [IMPLEMENTED] ADMET endpoints get a soft mode (`hard|flag`) in `dock2md filter`; compounds no filter evaluated are reported; the rest of the CNS filtering upgrade is deferred

**Problem.** A hard ADMET-AI `bbb` cut-off is a poor gate for CNS-oriented kinase work. A separate screening project (`glioblastoma_cadd`, spec `DOCK2MD_FILTER_UPGRADE.md`, 2026-11-05) reported that `probability_min: 0.70` rejects osimertinib, erlotinib, afatinib and lapatinib (0.39 / 0.43 / 0.41 / 0.57) while passing 69% of a kinase vendor set. Re-measured here on real ADMET-AI, three of those values: erlotinib 0.428, osimertinib 0.387, gefitinib 0.822 (aspirin 0.658). The 2,000-compound figures were **not** re-run; they stay "reported". The shipped template and `docs/USAGE.md` offered only a hard `bbb` gate (and USAGE advised raising the cut-off for CNS programs).

**Decision (this PR).**
- Each `admet` endpoint accepts an optional `mode`: `hard` (default, unchanged) or `flag` (the compound is kept; `<endpoint>_value` and `<endpoint>_pass` go to the `--summary` CSV; the funnel reports it as "of which flagged, not removed" inside the passed count). Both still require a threshold. `mode` is accepted under `admet` only; `toxicity` shares the validator but still rejects it. A third mode, `rank` (value only), was in the first draft and dropped: `flag` already records the value.
- `mode` exists in the standalone `dock2md filter` only. `run`/`dock` refuse a non-hard mode at load with a message naming `dock2md filter`, because their resume fingerprint (`resume.py`) and run manifest (`run_manifest.py`) record the thresholds but not a mode, and both are frozen infrastructure (CLAUDE.md section 5). Accepting it there would either run the endpoint as a hard filter or skip it silently. An explicit `mode: hard` is accepted.
- `apply_admet_filter_annotated` returns the values, flags and the lists of unparseable and missing-value compounds; `apply_admet_filter` is a wrapper with the same signature. Hard-mode results are unchanged except for a missing or NaN value (see Defects found); the existing tests pass unchanged.
- Reporting: the funnel shows `invalid_smiles` and `no_prediction` lines only when non-zero, and the summary message column says "not evaluated" for those rows (an unparseable compound's `status` stays `passed`, as before). The summary header is byte-identical unless a non-hard mode is configured.
- `templates/filtering.yaml` is unchanged except one short comment on `bbb`; the `mode` key is documented in USAGE, not in the template, because an active `mode` there would make the starter refuse in `run`/`dock` after DD-241's one-word edit.

**Review.** An Opus read-only review of the design before implementation found three defects in the first draft, all confirmed against the source and fixed here: a `mode` key in the shipped template would break run/dock after DD-241's edit; `mode` would have leaked into `toxicity_filter` through the shared validator; and `rank` without thresholds (since removed) would have failed the "no endpoint enabled" check and `any_filter_configured`. It also showed the spec cites `apply_admet_endpoint_filter`, which does not exist (the function is `apply_admet_filter`), and that the spec's "8 workers" advice conflicts with CLAUDE.md section 8.

**Defects found.**
- *Fixed here.* A missing or NaN ADMET value passed a hard filter (`NaN < lo` is False). A hard endpoint now rejects it with "no ADMET prediction (missing value)"; a `flag` endpoint keeps it and counts it. The function is shared with `run`/`dock`, so a run is affected too; its resume fingerprint does not record this policy, so a run resumed across this change could mix the two. Accepted because ADMET-AI is not known to return NaN for a parseable SMILES (not observed here, not proven).
- *Fixed here.* ADMET-AI was fed the unstandardised SMILES, so a salt or solvate was scored together with its counter-ion (the spec cites dacomitinib `.O`). The model input is now the largest fragment, neutralised (RDKit `LargestFragmentChooser`, `Uncharger`); the SMILES written to the survivors file is unchanged. Measured on real ADMET-AI `BBB_Martins`: gefitinib with `.O` 0.794 against 0.822 for the parent; aspirin sodium salt 0.851 against 0.658 for the neutral acid. This changes ADMET results, and so filter outcomes, for any existing config whose library contains salts, solvates or charged acids, in `run`/`dock` as well; there is no switch back, because the old value was a score for a different molecule.

**Deferred, with the reason.** CNS-MPO as a descriptor (U3): the reference implementation hard-codes paths and module-level RDKit objects, and ships two project-local inventions under a published name (`mpo_noion` as four terms times 1.5, and one pKa of 4.2 for every acid class), with a SMARTS pKa heuristic that is unvalidated. Efflux proxy annotation (U4 remainder), applicability-domain flag (U6) and a `filter-validate` recall command (U7): each is a new config section or command and needs its own DD. The "loose CNS gates" can already be written with `formal_charge`, `tpsa` and `hbd`; acid and quaternary-N descriptors do not exist yet.

**Limits.** Evidence is unit-level: ADMET-AI is stubbed in the tests, and the real model was run only on four molecules. Nothing here shows that `flag` mode improves a screen, only that it stops discarding compounds on an uncalibrated value. Soft mode does not apply to `property_filter` descriptors or structural alerts.

### Evidence

`tests/unit/test_admet_soft_modes.py` (parser, run/dock refusal, shipped-template regression, annotated filter, end-to-end funnel and summary, unchanged header for an existing config) plus the existing ADMET, filter, workflow-config and DD-heading suites (`test_admet_filter`, `test_cli_filter_command`, `test_filter_config`, `test_admet_prediction_pipeline`, `test_workflow_config`, `test_dd_status_headings`): 488 passed, run with `-m "not slow" -n 2` and `PYTHONPATH` set to this worktree's `src`. The full fast suite is left to CI; the slow tier was not run. A second Opus review of the committed diff found the two "of which" funnel counts overcounting compounds a later stage rejected, and a `None` ADMET value turning from a `TypeError` into a silent pass on the shared hard path; both are fixed and tested.

**Standing freeze.** DD-056F closed the ADMET module and froze it except for "genuinely new capabilities explicitly requested in the future", naming "report-only mode" among them. `mode: flag` is that capability, and the owner asked for it (applying the filtering upgrade spec, session of 2026-11-06). The missing-value and salt-scoring changes are repairs of defects found while building it, not new capability and not polish; they are the part of this entry that changes existing results. The first version of this entry did not cite the freeze; it was added afterwards, once the manuscript repo's `V1_RELEASE_CRITERIA.md` pointed to it.

**Related:** DD-055A, DD-056A through DD-056E, DD-056F (closure and freeze), DD-163, DD-241, DD-045.

## DD-467 — [IMPLEMENTED] A documentation-only change runs only the tests that read docs; a merge to `main` reuses a pass for identical content

**Problem.** `tests.yml` re-includes a few docs (`USAGE.md`, the DD and evidence ledgers, `docs/examples/**`, the Command Reference) in its path filter because tests read them, so a one-paragraph edit to a DD ran the whole fast suite: about 9 to 10 minutes on four cores of the owner's machine. The merge to `main` then ran it again on the tree that had just passed, since the pass-marker reuse was pull-request only.

**Decision.**
- A `Decide the test scope` step runs `.github/scripts/ci_scope.py` against the base (`pull_request.base.sha`, or `github.event.before` for a push). When every changed path is documentation (`docs/**`, `colab/**`, `*.md`) and none is under `src/ tests/ examples/ benchmark/ validation/ experiments/ .github/`, only the 15 test files in `DOC_READING_TESTS` run (542 tests, 58 s with `-n 2`, measured). Anything else, an empty change set or any error prints `full`; a rename is reported under both names, so moving a code file into `docs/` is still a code change.
- A docs-only run records no pass marker, because it did not run the suite the marker stands for. The reuse step is skipped for docs scope.
- The reuse step now also runs on a push to `main`. A hit needs byte-identical test-relevant content, so a merge whose base moved since the PR was tested has a different key and runs in full.
- The path filter also re-includes `README.md`, `CHANGELOG.md`, `THIRD_PARTY_LICENSES.md`, `docs/INSTALL.md` and `docs/QUICKSTART.md`: a review of this change found tests that read them (`test_dd386_distribution_contents`, `test_admet_backend`) through a loop or parametrised variable the AST scanner cannot follow, so an edit to those files used to skip CI entirely.
- `tests/unit/test_ci_scope.py` pins the classification, the rename case, that `DOC_READING_TESTS` contains every test the scanner finds reading a docs file, a sweep of string constants that names every other test mentioning a docs file (listed, or exempt with a reason), and the exact `if:` conditions of the workflow.

**What is given up.**
- Per-commit proof that `main` was green for a docs-only merge or an identical-content merge.
- A green tip no longer implies green code: scope is measured from the previous tip whatever its result was, so a docs-only push on top of a red `main` shows green. The nightly run is what notices.
- The nightly `tests-full.yml` runs on GitHub-hosted runners with the slow tier (green on 2026-11-04, 05 and 06; one failure on 2026-11-03), but it is not equivalent to the per-merge run on the owner's machine: tests that need fixtures outside the repository (`/mnt/d`, untracked experiment data) skip there. For a docs-only or identical-content merge those results cannot have changed, which is why skipping is sound; it is also why a regression in them would not be caught by the nightly.
- The reuse key does not cover the environment (an unpinned `environment.yml`, fixtures outside the repository); markers expire after 7 days.

**Limits.** The doc-reading list is only as good as the scanner (`test_ci_docs_paths_cover_test_reads.py`) plus the string-constant sweep above: a test that builds a docs path in a way neither recognises is still missed. Not measured: the end-to-end behaviour on a real docs-only pull request and push; that is the first run after this merges.

**Related:** DD-086, DD-241.

## DD-468 — [IMPLEMENTED] A dock-only run (`interactions.enabled: false`, or `dock`) can rank on docking-derived metrics

**Problem.** Ranking on the docking score alone does not need reconstruction or PLIP, yet `interactions.enabled: false` together with a `ranking:` section was refused outright, and `dock --config` with a `ranking:` section printed the recipe ("Ranking: single over docking_score") and then wrote no `final_ranking.csv`: the coordinator forced ranking off for every dock-only run. The `dock` case was a stated action with no effect.

**Decision.**
- The blanket refusal in the loader is removed. The per-item refusals that were already there stay: eligibility, `binding_requirements`, `complex_requirements`, interaction-derived ranking metrics and `poses_per_compound != 1` are each refused under `interactions.enabled: false`.
- The `dock` command is treated as interactions-off for ranking validation, so `dock --config` with an interaction-derived metric is now refused by name instead of ranking nothing. **This is a behaviour change:** a config that ranks on `hydrogen_bonds` (the shipped `workflow_standard.yaml` does) used to pass through `dock` with the ranking silently ignored, and now needs `run`, or a ranking on docking-derived metrics.
- Under `dock`, an active `eligibility` / `binding_requirements` / `complex_requirements` section next to a `ranking:` is refused too. `interactions.enabled: false` already refused those sections, but the `dock` command does not set that key, so the requirement compiled, the dock-only stop point never evaluated it, and every compound was ranked as eligible. Found by the review below, before merge.
- `docking_score_per_heavy_atom` is refused in a dock-only run, by name. `heavy_atom_count` is taken from the reconstructed complex, which a dock-only run never builds; the metric would be null for every compound. The prepared ligand's own count is a possible source but was not checked against the complex's, so it is not used.
- The coordinator no longer forces ranking off for a dock-only run. The dock-only stop point in `run_engine/pipeline.py` builds a `CompoundRankingRow` from the representative pose: no fingerprint, no heavy-atom count, eligible by construction. The row is chosen by the ranking's primary metric, as in a full run, and the summary row now records that pose instead of the native best (identical unless `primary_metric` is not the docking score).
- `RANKED_SUMMARY_STATUSES` gains `docked`. Without it, a docked compound missing from `ranking_state.jsonl` after a stop between the two writes would be dropped from the ranking on resume with exit 0, the DD-435 failure for a status DD-435 did not cover. The set is consulted only when ranking is active.
- `final_ranking.csv` keeps its columns; `heavy_atom_count` and the interaction columns are empty.

**Evidence.** Real vina, CID 3152 fixture receptor, a 12-compound library, `docking.seed: 7`, `workers: 1`, pinned to three cores with `taskset`, source tree = this branch (the manifest's command line names the worktree):
- `dock --config` with `ranking: single / docking_score` wrote a 12-row `final_ranking.csv`.
- A `dock` run stopped with SIGTERM after 6 compounds and resumed ("6 compound(s) already complete, skipped; 6 remaining") wrote a `final_ranking.csv` identical to an uninterrupted `dock` run.
- A full `run` (reconstruction and PLIP on) of the same library with the same seed produced the same rank, compound id and docking score for all 12.
- Other engine and parallel workers: smina 2020.12.10 with `workers: 2` (four cores) ranked all 12 compounds, best first, one row each. A smina `dock` run stopped with SIGTERM after 4 compounds and resumed (4 skipped, 8 remaining) wrote a `final_ranking.csv` identical to the uninterrupted smina run. AutoDock4 (4.2.6, `workers: 2`, `.pdb` receptor as that engine requires) ranked 4 of 4 compounds, best first.
- Colab: the notebook's `dock --config` call builds a docking-only config documented as having no ranking (`colab/build_notebook.py` ~1399), so neither the new ranking nor the new refusals reach it; read, not run.
- Unit tests: loader accept/refuse matrix for `interactions.enabled: false` and for the `dock` override, the pipeline's dock-only ranking row, and the resume consistency check for `docked`.

**Review.** An Opus read-only review of the committed diff found the eligibility case above (confirmed against the source and fixed, with a test), that the coordinator change had no test (now pinned by a constructor-level test and by a fake-docking run that writes `final_ranking.csv`; both fail with the old "force ranking off" line restored, which was checked), the manifest `fingerprint_count` reporting fingerprints a dock-only run never builds (now 0), and a stale "no ranking" comment in `workflow_standard.yaml` (fixed). Also closed: resuming a `dock --config` run that was interrupted before this change (no `ranking_state.jsonl`, because that version never wrote one) was refused with "the prior run already finished", which names the wrong cause; the message now says the prior run did not finish when it did not (the refusal itself was right), and a test pins the wording. A summary pose that differs from the native best (`primary_metric: cnn_score`) is now tested. Not covered: a resumed run through the fake-docking harness (the real-vina resume above is the evidence).

**Defect found on the way, not fixed here.** A `dock` run killed with SIGKILL leaves a zero-byte `interactions.csv`, and resume refuses it as a schema mismatch. Reproduced without a `ranking:` section, so it is not caused by this change; execution and resume are frozen, so it is filed as issue #514 and the resume evidence above uses SIGTERM. Its cause (headers held in a write buffer until the first interaction row) is fixed separately, in DD-469.

**Limits.** One receptor and twelve small molecules; vina, smina and AutoDock4 only. Not run: the slow tier, remote dispatch, rDock and GNINA (no gnina binary on the machine; rDock needs a cavity setup), the Colab notebook itself, and `dock2md rank` on a dock-only output (whether it should cover a dock-only summary is undecided). The GNINA-only terms in a dock-only run were not exercised end to end; they reach the row through `raw_scores` as in a full run, and the pose-selection case is covered by a unit test with a fake `cnn_score` primary metric. Protocol v1, MD and infrastructure code are untouched except the run-engine and resume lines named above, which the owner approved for this change (session of 2026-11-06).

**Related:** DD-135, DD-141, DD-269, DD-435, DD-464, DD-465, issue #514.

## DD-469 — [IMPLEMENTED] The dataset writer puts the headers of `interactions.csv` and its coordinates file on disk when it opens them (issue #514)

**Problem.** A `dock` run killed with SIGKILL after some compounds had finished left a zero-byte `interactions.csv`, and resuming it was refused as "a header that does not match this Dock2MD version's expected columns ... Found: []". The message blames a version mismatch; the file was simply empty.

**Cause (verified).** `InteractionDatasetWriter` wrote the three headers into Python's file buffers when it opened them. Only the summary file was flushed per row (`write_summary`); the interactions and coordinates files were flushed only inside `write_records`. A dock-only run never calls `write_records`, and a full run does not until some compound yields an interaction row, so a hard kill before that left the two files empty. A graceful stop (SIGTERM) closed the files and was never affected.

**Decision.** The writer flushes the three files right after writing their headers. No change to resume, to the schema check or to what a finished run writes.

**Evidence.**
- Two unit tests (`tests/unit/test_dd469_dataset_headers_flushed.py`): the headers are on disk before the writer is closed; a writer left open after a summary row (what a killed dock-only run leaves) can be reopened with `resume=True`. Both fail with the flushes removed, with the same `Found: []` error as the real run.
- Real run, vina, CID 3152 fixture, 12 compounds, 3 cores, no `ranking:` section: `dock` killed with SIGKILL after 4 compounds, then the same command again resumed ("4 compound(s) already complete, skipped; 8 remaining") and exited 0. The same scenario was refused before the change (issue #514).

**Limits.** Only `dock` was killed for real; a full `run` killed before its first interaction row has the same cause and is covered by the unit test, not by a run. A power loss can still lose buffered OS pages (no `fsync`, as before). A zero-byte file left by a run started before this change is still refused on resume, with the same message; the fix is to start a fresh run.

**Related:** DD-135, DD-269, DD-435, issue #514.

## DD-470 — [IMPLEMENTED] Ligand preparation warns when a ligand is a macrocycle or Meeko wrote macrocycle atom types (issue #523)

**Problem.** Meeko's default models a macrocycle as flexible: it breaks one ring bond and writes `CG<n>` and `G<n>` atom types into the PDBQT. The docking engine then samples the open ring freely and can return a pose with the ring open. `validate-docking` refuses such a pose at reconstruction (correctly), but `dock` and `run` say nothing, and a screening run has no reference ligand to refuse against. Seen in the redocking re-measurement: VAL-012 (rapamycin) was refused in all 10 runs; checked by hand (Meeko 0.7.1 default, Vina 1.2.5, seed 101, pose 1) the two closure carbons were 1.51 A apart in the prepared ligand and 24.81 A in the docked pose (EV-BENCH-290).

**Options (issue #523).** (1) Warn at preparation and document the limit. (2) Add a post-docking ring-closure check. (3) Prepare macrocycles rigid by passing Meeko's `--rigid_macrocycles`.

**Decision.** Option 1, on the owner's default for this item (2026-11-08 fixing-session prompt, D1; Lane 3 because it concerns scientific behaviour). `src/dock2md/macrocycle_check.py` logs one WARNING per ligand after Meeko preparation, in both the single-ligand and the batched path, so `vina`, `smina`, `gnina` and `autodock4` are covered. It fires when the molecule has a ring of 12 or more atoms (RDKit smallest rings, from the SDF given to Meeko) or when the prepared PDBQT carries a `CG<n>` or `G<n>` atom type (the vocabulary recorded in DD-184), and it says which. The warning points at Meeko's macrocycle options, at `validate-docking` and at `docs/USAGE.md`, "Macrocycle ligands". The check never raises: a failure inside it is logged at debug level and the run continues.

**Not decided here.** Option 2 (a post-docking closure check) and option 3 (rigid preparation) are not implemented and change nothing in this entry; they stay open as a follow-up note on #523. Dock2MD does not pass any Meeko macrocycle option. The threshold of 12 is the conventional lower bound for the term, not a measured cut-off; it is a constant, `MACROCYCLE_MIN_RING_SIZE`.

**Evidence.**
- `tests/unit/test_macrocycle_check.py`: the atom-type scan, the ring-size reading, a warning on glue atoms alone, on a 16-membered ring alone, silence for benzene, and a check that cannot raise; two tests run the real `mk_prepare_ligand.py` (Meeko 0.7.1) on a 16-membered lactone (`CG0` and `G0` written, warns once) and on benzene (`A` only, silent). Measured 2026-11-09.

**Limits.** A warning, not a gate: no pose, score, ranking or outcome changes, and no field is added to the run manifest or the summary file. A macrocycle whose ring Meeko does not break and whose ring is smaller than 12 atoms is not flagged. Poses are not checked for ring closure. Not run: `rdock` and `glide`/`gold` read-only paths (no Meeko preparation). The slow tier was not run; the change is a log line after a successful Meeko call.

**Related:** DD-126, DD-184, DD-298, issue #523, EV-BENCH-290.

## DD-471 — [IMPLEMENTED] A receptor residue the force field cannot build is refused by name before `gmx pdb2gmx`, as a typed `UnsupportedResidueError`

**Problem.** The MD-scope probe (T8, 2026-11-08, `docs/validation/T8_MD_SCOPE_PROBE_RESULTS_2026-11-08.md`) found three refusals that were typed but carried only raw GROMACS text: 1TUP (`Residue 'DT' not found in residue topology database`), 1FD2 (`Residue 'SF4' not found ...`) and 2RH1 in arm 2 (an Asp with no CG). DD-433 had already noted that a friendlier refusal before `pdb2gmx` was left undone because `preparation_engine.py` is frozen topology generation. The refusal itself was correct and nothing ran wrongly; the message did not say that the system is outside Dock2MD's MD scope or why.

**Decision.** On the owner's default D3 (2026-11-08 fixing-session prompt; done only if no frozen file is touched), `src/dock2md/md_residue_scope.py` compares the residue names of the receptor with the force field directory `pdb2gmx` will use and raises `UnsupportedResidueError` (new, in `exceptions.py`, a subclass of `PreparationError`) naming each residue with its kind, count and first position, the scope reason and a remedy. It is called from `GROMACSPreparationBackend.prepare` and `.prepare_apo` (`gromacs_backend.py`), before `_prepare_or_reuse`, so the complex and the apo path are both covered. `preparation_engine.py`, `PreparationEngine`, the MD Protocol v1 files, topology and restraint generation, `simulation_engine.py`, `execution_policy.py` and `md_resume.py` are untouched.

**Rule.** Read from the force field in use, never from a list kept in Dock2MD: the names in its `*.rtp` and `*.r2b` files; and `residuetypes.dat` (the force field's own copy, else GROMACS's `top/`). A name is refused when it is in none of those (type `Other`, which `pdb2gmx` rejects whether or not the residue is in a chain: DD-433's `residue MSE2 is of type 'Other'`), or when `residuetypes.dat` types it DNA or RNA and the force field has no building block for it. A name typed Protein, Water or Ion there is left to `pdb2gmx` (it handles HIS itself and builds HID, CYM and the like from the `.rtp`; it also rejects some names typed Protein, such as HSD, NH2 and CYSH on amber14sb, which this check therefore does not refuse). Names are read in columns 18 to 21, as `pdb2gmx` reads them, and a trailing `+` or `-` is dropped for a second try, as `pdb2gmx` does for `K+`. A `.r2b` row whose building-block columns are all `-` (ARGN, QLN) does not make its first column an accepted name. The `residuetypes.dat` copies of the force field directory and of GROMACS's `top/` are merged, a Protein, Water or Ion type from either keeping the name. If GROMACS, the force field directory or `residuetypes.dat` cannot be found, or the force field yields no names, nothing is refused and `pdb2gmx` decides as before. The design intent is one-directional: the check must never refuse what `pdb2gmx` builds, and it does not catch every name `pdb2gmx` rejects.

**Evidence.**
- 22 tests (`tests/unit/test_md_residue_scope.py`, `tests/unit/test_gromacs_backend_residue_scope.py`): parsing, the rule on a synthetic force field in the layout of `amber14sb.ff`, the skip paths, the wiring for both preparation paths with an engine stub that fails if reached, and one test on the real GROMACS `amber14sb.ff` (the 20 standard residues, protonation and terminus aliases, water and ions pass; DT, SF4, MSE, NAG, GOL are refused).
- False-refusal check, measured 2026-11-09: every receptor that `pdb2gmx` had already accepted (`prep/derived_receptor.pdb` beside `prep/receptor_processed.gro`, both experiment trees, de-duplicated by content, force field read from each run's `receptor.top`): 15 distinct receptors, 15 passed, 0 refused; 6 runs skipped for lacking `derived_receptor.pdb`, `receptor.top` or a force-field include.
- Real `GROMACSPreparationBackend` method, GROMACS at `/usr/local/gromacs`, `amber14sb`: 1TUP is refused naming DT, DC, DA, DG (nucleic acid) and 1FD2 naming SF4 and F3S; a corpus receptor (1MRQ's derived receptor) passes.

- **Independent review against real `pdb2gmx` (2026-11-09, GROMACS 2026.3, `amber14sb` and the CHARMM36 port, a mutated copy of `examples/protein-only-apo/receptor.pdb`).** The first version of this rule was held at the merge gate for it, and the review found the property false: it refused a C-terminal `CASN` (read as `CAS`; `pdb2gmx` exit 0, CHARMM36 `POPC` likewise accepted as a name) and the ions `K+`, `LI+`, `RB+`, `CS+`, `BR-`, `I-`, `F-` (`pdb2gmx` exit 0 after "trying to use 'K'"). Both are fixed (columns 18 to 21; trailing sign), and the same review showed that `ARGN` and `QLN` were accepted only through `.r2b` rows with no building block (fixed: now refused, as `pdb2gmx` does). Re-run of the review's cases (62, through the real `pdb2gmx`; `pdb2gmx` built 28 of them and the check passed all 28, the harness and run directories are not committed and are lost with the session scratch directory): no case in which the check refuses and `pdb2gmx` exits 0; 11 names refused and rejected by `pdb2gmx` (SOD, CLA, POT, TIP3 and DOD and SPC as in-chain water, QLN, MSE, DT, SF4, XYZ); 23 passed and then rejected by `pdb2gmx` (an ion placed in the protein's own chain, which fails for a reason other than the name, `TIP`, `T3P`, lower-case `ala`, HSD, HSE, HSP, HISA, HISB, LYSH, CYSH, DAB, ARGN, POPC and TIP3 in CHARMM36 with incomplete atoms), which is the intended direction of the error.
- Not verified by the review or by me: that `pdb2gmx` reads `residuetypes.dat` from the library path and never from the force field directory (the merge makes this irrelevant to false refusals); that a `.ff` directory in the working directory cannot shadow the one this check reads (the workspace is created by Dock2MD and holds only the CGenFF symlink to the same directory); nucleic-acid force fields.

**Limits.** Residue names only: a known residue with missing atoms (2RH1's Asp) still reaches `pdb2gmx` and is refused there with GROMACS's text, and any other `pdb2gmx` rejection is unchanged. Not run for `engine: openmm`. The 15 receptors are the corpus's own and are mostly the same few folds; they show that no accepted corpus receptor is refused, not that no unusual accepted receptor is. A residue of type Protein that the force field lacks (for example a non-standard amino acid named in `residuetypes.dat` only) is not refused here. The CHARMM36 port directory was not among the receptors checked unless a run's `receptor.top` named it. The slow tier and a full `md prepare` on 1TUP and 1FD2 through the CLI were not run; the backend method was exercised directly. **Effect on reuse (checked 2026-11-09, `src/dock2md/gromacs_backend.py:52-65`).** `gromacs_backend.py` is one of the six modules whose source is hashed into the DD-324 prepared-system fingerprint, so this change alters that fingerprint: a workspace prepared by an earlier build is prepared again on `--resume` instead of reused, by the design DD-324 states for any change to those modules. No stored result, manifest or trajectory is altered. The other five modules (`preparation_engine`, `solvation`, `topology_merge`, `force_field_policy`, `receptor_gaps`) are unchanged.

**Related:** DD-123, DD-154, DD-210, DD-311, DD-433, DD-462, T8 (PR #528).

## DD-472 — [IMPLEMENTED] A supported metal under a residue name the receptor filter does not recognise, or with a blank element read from a symbol-named residue, is refused at the structure gate instead of being dropped

**Date:** 2026-11-09. **Status: IMPLEMENTED.** A scientific gate (a structure that used to build now refuses by default). Owner approved adding this to the pre-0.5.0 fixes on 2026-11-09 after the fixing-session defaults had deferred it; it closes the two silent drops that DD-456 recorded as "Open, not introduced by this change".

### Finding

`filter_out_ligand_lines` keeps a single-atom `HETATM` residue only when its residue name is in `METALS`. The DD-456 gate refuses only the entries `scan_metal_ions` lists as `unsupported`, which required the element column to name a metal outside `METALS`. Two inputs therefore left the model without the metal and without a refusal (reproduced in DD-456):
- a supported element under another residue name (`ZN2` with element ZN, `CAL` with element CA): dropped, gate passes;
- no element column (`MO` with a blank column): the scanner read an empty element, the ion was dropped, gate passes.

### Options considered

1. **Keep the ion by element** (treat `ZN2` as `ZN`). Rejected: it rewrites the user's structure, and `pdb2gmx` types residues by name, so the rename would have to be made silently. "Refuse, do not silently fix."
2. **Warn only.** The current behaviour: the run completes and looks valid without a metal the structure may depend on, which is what DD-201 and DD-456 refuse.
3. **Refuse under the existing `metal_site.policy`** (chosen), with the rename hint DD-456 already gives for caesium named `CES`.

### Decision

Option 3, in `scan_metal_ions` only:
- an element in `METALS` under a residue name not in `METALS` is listed as `unsupported`, so `enforce_unsupported_metal_policy` refuses it by default (`metal_site.policy: acknowledge` proceeds and the drop is recorded as `metals_dropped_unsupported`); the message already says to rename the residue to the element's standard name, and the per-ion warning now says the same;
- a blank element is read from the residue name only when the atom name equals the residue name and is a metal symbol (`MO` / `MO`); anything less certain stays blank (an atom named `CA` in a residue called `UNK` may be a C-alpha); an inferred element is marked `element_inferred` in the entry.

The shared line filter, `gate_structure`, the policy and both MD orchestrators are unchanged; no frozen file is touched.

### Evidence

- `tests/unit/test_dd472_ion_name_gap.py` (12 cases): ZN2, CAL and MG2 are flagged and refused with the rename hint; `acknowledge` proceeds with a warning that the ion is dropped; a blank-element `MO` is inferred and refused; a blank-element `CA` in `UNK` is not guessed; ZN, CA, MG and NA under their own names are still kept and do not trigger; the shared filter still only drops. With the DD-456, receptor-extraction and negative-control tests: 145 passed, 1 skipped, from this worktree with `PYTHONPATH=<worktree>/src`.
- Impact, measured 2026-11-09: 25 distinct stored MD structures with `HETATM` records (the `experiments/` complexes) scanned: 0 newly flagged. `gate_structure` has only the two MD orchestrators as callers, so Validation F and G builds are unaffected.

### What changes for a user

Only complex-mode `md run` / `md prepare` on a structure that carries such an ion: it used to build without the metal and now refuses, naming the residue and the rename.

### Limits

The element column is the evidence. A residue named `SOD`, `POT` or `CAL` (CHARMM style) with a blank element column is still dropped without a refusal, because the name is not a metal symbol and nothing else in the record says it is one. A metal inside a multi-atom residue is not a bare ion. For `md prepare` the drop is still only logged (no manifest). The slow tier was not run; the full fast suite ran in CI.

**Related:** DD-111, DD-201, DD-202, DD-210, DD-456, NEG-006.

## DD-473 — [IMPLEMENTED] NEG-011 is implemented for its nucleic-acid half: a DNA receptor must be refused by Dock2MD itself, with an actionable message; the membrane-protein half stays unprobed

**Date:** 2026-11-09. **Status: IMPLEMENTED.** Changes `validation/corpus.yaml` (provenance and header comment only) and the negative-control registry, so Lane 3. Owner approved implementing NEG-011 on 2026-11-09, after the fixing-session default D7 had said not to.

### Finding

`validation/corpus.yaml` declares NEG-011 "Membrane protein or nucleic-acid complex": "Documented limitations must produce a clear unsupported message, not a crash and not a plausible-looking wrong result" (`expected_failure: BEHAVIOR.UNACTIONABLE_MESSAGE`, exit code 1), with its structure `TBD`. It was the one declared control with no probe, and the paper therefore had to say "10 of 11 registered". DD-430 left it out because recognising a membrane protein from coordinates is a design question. Until DD-471 a DNA receptor reached `pdb2gmx`, whose raw text (`Residue 'DT' not found in residue topology database`) is the message T8 recorded for 1TUP; there was nothing Dock2MD-written to probe.

### Decision

Probe the half that is now well defined, and say plainly that the other half is not probed:
- `validation/negative/cases.py`: `write_nucleic_acid_complex` (a protein chain, a two-residue DNA chain written as `ATOM` records, a ligand; synthetic) and `_probe_nucleic_acid`. The probe derives the receptor the way `md run`'s complex mode does, then calls the GROMACS backend's residue-scope check (DD-471). It passes only if the refusal is the typed `UnsupportedResidueError` **and** its message names `DT` and `DA`, says nucleic acid, and says to remove them from the receptor; a raw message, a crash, or a run that goes on is a failure. The corpus declares no `must_suggest`, so that actionability requirement lives in the probe, not in the report's `refusal_message_actionable` check (which is reported as skipped).
- Needs GROMACS: the check reads the force field directory GROMACS installs. Without `gmx`, or without the force field data, the probe reports "not observed" and the control does not pass (as NEG-005 does).
- Registered as `NEG-011`, named "Nucleic-acid complex (the membrane-protein variant is not probed)". `validation/corpus.yaml`: the header comment now says so, and the placeholder provenance (`RCSB`, `TBD`) is replaced by `hand-built`, `synthetic (nucleic-acid half; membrane half not probed)`, retrieved 2026-11-09, as NEG-005 does. `status` (`candidate`), `support_status` (`future_work`), the expected class and exit code are unchanged: no expectation was edited to make a control pass.
- `tests/unit/test_negative_controls.py`: the "unimplemented controls stay visible" test is replaced by one asserting every declared control is registered and that NEG-011's name states the membrane variant is not probed; one test for "not observed" without GROMACS; two that need the GROMACS data (the probe refuses with the check on, and reports not-refused with the check turned off, so the control can fail).

### Evidence

Measured 2026-11-09, `python -m negative.runner` from `validation/` with this worktree's `src` and GROMACS 2026.3 on `PATH` (at `/usr/local/gromacs/bin`, appended): **11 of 11 refused correctly**; NEG-011 reports `UnsupportedResidueError` naming DT and DA with the amber14sb nucleic-acid reason and the remedy. Without GROMACS on `PATH` the runner cannot observe NEG-005 or NEG-011 and reports them as not observed. 93 tests in `test_negative_controls.py` pass; 334 corpus, schema and negative-control tests pass.

### What it supports and what it does not

It supports: a nucleic-acid receptor is refused by Dock2MD before `pdb2gmx`, with a message that names the residues. It does not support: any claim about membrane proteins (no probe; 2RH1 in T8 stopped at ligand detection or at an incomplete residue, not at a membrane rule); that every nucleic-acid input is refused (the check is residue-name based and engine-specific: GROMACS, not OpenMM); that the paper may say "11 of 11 refuse" before the runner has been re-run on the commit that is tagged (T1) with GROMACS on `PATH`. All NEG entries remain `candidate`. EV-BENCH-282 and EV-BENCH-286 ("10 of 10") stay as recorded.

**Related:** DD-147, DD-430, DD-431 to DD-434, DD-456, DD-471, EV-BENCH-282, EV-BENCH-292.

## DD-474 — [IMPLEMENTED] A protein residue name the force field does not define is refused before `gmx pdb2gmx` as a "variant name" (HSD, LYSH, CYSH and the like), except plain `HIS`

**Date:** 2026-11-09. **Status: IMPLEMENTED.** A scientific gate (an input that reached `pdb2gmx` and failed there is now refused earlier, by Dock2MD, with a message). Owner approved the tightening in principle on 2026-11-09; the condition it keeps, recorded in the fixing-session handoff, is that there is no case in which the check refuses and `pdb2gmx` exits 0.

### Finding

DD-471 left every name that `residuetypes.dat` types Protein to `pdb2gmx`, because `pdb2gmx` builds `HID`, `CYM` and the like and a wider rule risked refusing a name it builds. The same review showed that `pdb2gmx` rejects some Protein-typed names (`HSD`, `NH2`, `CYSH` on `amber14sb`), and those reached `pdb2gmx` and failed with its own text (`Residue 'HSD' not found in residue topology database`). Nothing ran wrongly; the message did not say why. The existing real-`amber14sb` unit test even listed `HSD`, `HSE` and `HSP` as names that pass, which real `pdb2gmx` rejects (a test that pinned the gap).

### Decision

In `md_residue_scope.find_unsupported_residues` a name typed Protein is accepted only when the force field defines it (its `*.rtp` or `*.r2b` building blocks) or when it is plain `HIS`, which `pdb2gmx` renames itself from the hydrogen-bond pattern. Any other Protein-typed name with no building block is refused with kind `variant name`, and the message says it is a protonation-state or terminal name written for another force field and how to rename it; Dock2MD does not guess a protonation state. Water and Ion types are unchanged (still left to `pdb2gmx`). The rule reads the force field in use, so `HSD` is accepted under the CHARMM36 port, which defines it, and refused under `amber14sb`, which does not (measured below). No frozen file is touched.

### Evidence

- **Real `pdb2gmx`, GROMACS 2026.3, `amber14sb` and the CHARMM36 port (`charmm36-feb2026_cgenff-5.0.ff`, driven through the package's own `-ter` selection), 180 constructed cases** (`validation/residue_scope_probe/probe_pdb2gmx.py`, committed; a mutated copy of `examples/protein-only-apo/receptor.pdb`: histidine, lysine, glutamate, aspartate, cysteine, arginine, glutamine and tyrosine variants, terminal and cap names, modified residues, ions and waters on a separate chain): **0 cases in which the check refuses and `pdb2gmx` exits 0**; 81 cases refused and also rejected by `pdb2gmx`; 64 rejected by `pdb2gmx` but not refused (water names `TIP`/`T3P`, in-chain ions, caps and residues with missing atoms, which fail for a reason other than the name). Compared with DD-471's rule on the same cases, 42 more are now refused by name, among them `HSD`, `HSE`, `HSP`, `HISA`, `HISB`, `LYSH`, `CYSH`, `ARGN`, `DAB`, `NH2` on `amber14sb` and `HID`, `HIE`, `LYN`, `CYX`, `GLH`, `ASH` on the CHARMM36 port.
- The first case file of the DD-471 review's harness (52 of its 62 cases; the other three files were not re-run), through the real module: no case in which the check refuses and `pdb2gmx` exits 0.
- False-refusal check on stored runs: the same 15 distinct receptors that `pdb2gmx` had accepted (DD-471) all pass, 0 refused. A CHARMM-GUI receptor (VAL-007, 3HTB, `HSD`) passes under CHARMM36 and is refused under `amber14sb`, as `pdb2gmx` would.
- Tests: `tests/unit/test_md_residue_scope.py` (the variant rule on a synthetic force field, the message, a force field that defines the name, plain `HIS`, a charge-signed variant, and a real-`amber14sb` test of the twelve names `pdb2gmx` rejects); the two tests that pinned the old behaviour were corrected.

### What changes for a user

A receptor that carries `HSD`/`LYSH`/`CYSH`/`NH2` (or `HID`/`HIE` on CHARMM36) used to fail inside `pdb2gmx` with GROMACS's text and now fails before it with a typed `UnsupportedResidueError` naming the residue, the reason and the rename. No input that built before is refused (see the 0 of 180 and 0 of 15 above). `gromacs_backend.py` is not changed by this entry, so the DD-324 prepared-system fingerprint is unchanged.

### Limits

Residue names only: a known name with missing atoms still fails in `pdb2gmx`. Water-typed names `pdb2gmx` rejects (`TIP`, `T3P`) are still left to it. The probe uses one small protein and constructed names, so it shows no false refusal on those 180 cases and 15 stored receptors, not on every possible input; a name `pdb2gmx` builds from a source other than the `.rtp`, `.r2b` and the `HIS` rename would be refused wrongly, and the harness found none. Case is not folded (`pdb2gmx` does not fold it either). Not run for `engine: openmm`. The slow tier was not run.

**Related:** DD-123, DD-471, DD-433, T8 (PR #528).
## DD-475 — [IMPLEMENTED] `heteroatoms.policy: strip | refuse`: an MD run can stop, instead of stripping, a non-water heteroatom residue when it derives the receptor from a complex

**Date:** 2026-11-09. **Status: IMPLEMENTED.** A scientific gate behind an opt-in key (default unchanged). **Authority:** the owner signed off, in this session on 2026-11-09, on editing the frozen-adjacent files this needs (`md_resume.py`, both MD orchestrators) and the two stale execution-layer comments; DN-047 had deferred exactly this to that sign-off.

### Finding

DD-210 made the removal of a non-metal cofactor from a derived receptor visible (a WARNING per named cofactor, an INFO line per other heteroatom residue) and left it a removal: the prepared system does not represent the holo form and the run completes. DN-047 asked whether a `cofactor_policy: refuse | strip` key should let a user stop instead, and deferred it because it needs the two orchestrators and the resume snapshot.

Measured before choosing the trigger (2026-11-09, 22 corpus complex files that carry `HETATM`, `scan_stripped_heteroatoms`): the DD-210 `cofactor` class, a hand-kept list of 13 names (`COFACTORS`), fires on **none** of them. `NAP` (the cofactor of 1RA2 and 1MRQ), `NAG`, `FUC`, `SIN`, `EDO`, `PO4` and `BME` are all classified `other`. A `refuse` keyed to the `cofactor` class would therefore never have fired on a corpus system, including the two that carry NADP, and would refuse `HEM` while waving `NAP` through.

### Options considered

1. **Refuse on the DD-210 `cofactor` class only** (DN-047's wording). Rejected on the measurement above.
2. **Refuse on residues above a size.** A threshold is a guess: glycerol (6 heavy atoms) and succinate (7) sit beside small cofactors.
3. **Refuse on every non-water heteroatom residue that would be stripped** (chosen). Predictable, no hand-kept list, and what `refuse` means: nothing is altered silently.

### Decision

A new MD workflow section, `heteroatoms:` with one key, `policy: strip | refuse`, default `strip`. The name departs from DN-047's `cofactor_policy` on purpose: the key governs every non-water heteroatom residue, and a key called `cofactor_policy` that also refuses glycerol would mislead (the owner may rename it before a release; nothing ships it yet). `md_receptor_extraction.gate_heteroatoms(structure, ligand_resname, policy)` is called by both MD orchestrators in stage 1, as soon as the ligand residue name is known and before the docked ligand is loaded or parameterized, only where the receptor is derived from the complex (`receptor_path is None`). A refusal therefore costs milliseconds and runs nothing expensive (DD-325's principle). Under `refuse` it raises `UnsupportedHeteroatomError` (new, a `PreparationError`) listing each residue as a named cofactor or other, with the remedy. Under `strip` it raises nothing and returns the list.

Counted: every `HETATM` residue the receptor filter is about to strip, except water, the detected ligand, the metal ions DD-111 keeps or DD-456 gates, residues bonded into the chain (DD-433), and a monatomic ion, meaning a residue with one atom *name* (a halide counter-ion is re-added by neutralisation). Not changed: `derive_protein_only_receptor`, `filter_out_ligand_lines`, the DD-210 log lines, DD-201's metal gate.

**Review (2026-11-09, one read-only Opus pass over the first commit, each point re-checked by me before acting).** It found three real defects, all fixed before merge: (1) the monatomic-ion test counted lines, so a chloride with alternate locations A/B or one present in two MODELs looked like a two-atom residue and was refused (reproduced; now counted by distinct atom name); (2) a defect that predates this entry, in `scan_stripped_heteroatoms`: a four-character water name (`TIP3`, `TIP4`, as CHARMM-GUI and GROMACS write them) was read as `TIP`, which is not a water name, so those waters were classed "other" heteroatoms in the DD-210 report and `refuse` would have refused a solvated CHARMM-GUI complex (reproduced; the classification now also reads column 21; only the label of those waters changes, the strip does not); (3) the gate sat after ligand parameterization, so a refusal was not cheap (moved to stage 1; tests pin that nothing is loaded or parameterized before it). Not changed after the review: a recorded `strip` resumed as `refuse` is refused even for runs where the key has no effect (apo, a supplied receptor), which is strict but safe; a record written by this build and read by an older build with the same `__version__` is refused on resume (the extra key), failing loudly.

Resume: `heteroatom_policy` is in the DD-329 snapshot and in `_KEYS_ADDED_AFTER_FIRST_RECORDS`, so a record written before the key existed has none, reads as "not recorded" and resumes under either policy; the gate runs on every invocation, so `refuse` still refuses on a resumed run. A recorded `refuse` resumed with `strip` (or the reverse) is refused and named.

### Evidence

- **Default is byte-identical.** `derive_protein_only_receptor` output (sha256) on five raw corpus deposits, `main` source versus this branch's source: identical for 3HTB, 1RA2, 4EY7, 1OYT and 1MRQ. The diff of `md_receptor_extraction.py` against `main` is additions plus one changed import line; no line of the derivation or the filter changes.
- **`refuse` on real structures**, with each system's ligand excluded: refuses 3HTB (`PO4` x2, `BME`), 1RA2 (`NAP`), 4EY7 (`NAG`, `FUC`, `EDO`), 1OYT (`SIN`) and 1MRQ (`NAP`, `BME`); passes the prepared one-ligand `complex_generic.pdb` of VAL-002, 004, 010 and 011. VAL-013's prepared `complex_generic.pdb` still carries `NAP` and is refused: the corpus's own MD input for that system has its cofactor stripped today.
- 22 tests (`tests/unit/test_dd475_heteroatom_policy.py`): the trigger (including a test that pins `NAP` not being in `COFACTORS`), the default raising nothing and not touching the file, the message, YAML parsing and its refusals, both orchestrators refusing before anything is loaded or parameterized and proceeding as before under the default, a supplied receptor file never gated, the snapshot, an old record resuming, a changed recorded policy refused, and the two review findings (altloc and multi-MODEL ions; four-character water names). `tests/unit/test_md_resume.py`'s shared config gains the field.
- **Fingerprint:** none of `md_workflow_config`, `md_resume`, `md_run_orchestrator`, `md_prepare_orchestrator`, `md_receptor_extraction` or `exceptions` is in `gromacs_backend._PREPARATION_SOURCE_MODULES`, and `gromacs_backend.py` is not changed, so the DD-324 prepared-system fingerprint is unchanged and no stored workspace is re-prepared.
- The two stale module docstrings in the execution layer are corrected (`execution_policy.py`: `SimulationEngine` is implemented, DD-067; `execution_preferences.py`: the `SimulationBackend` Protocol of DD-079 is implemented, with GROMACS and OpenMM backends). Text only; neither module is hashed by anything.

### What changes for a user

Nothing, unless they set `heteroatoms: {policy: refuse}`. With it, a complex-only MD run whose complex still holds a cofactor, buffer, additive or sugar stops before the receptor is derived and names it; a complex prepared for MD with only the ligand passes.

### Limits

The key is all-or-nothing: `refuse` cannot be told to accept glycerol and refuse `NAP`, because Dock2MD cannot tell from a residue name which residues matter to a study. The structure is judged by its `HETATM` residues; a cofactor written as `ATOM` records (the CHARMM-GUI convention) is not a heteroatom residue here. Deuterated water `DOD` is not in the shared `WATER_RESIDUES` set, so it is still counted as an "other" heteroatom (not changed here: the set is shared). When the ligand is selected by a bare residue name, a second copy of that name on another chain is excluded from the gate exactly as the filter excludes it. The policy is recorded in the resume fingerprint but not in the run manifest's `structure_triage`: a run that completed under `refuse` is one that had nothing to strip, and the DD-210 record already lists what a stripping run removed. The slow tier was not run; a real `md prepare` was not run with the key set.

**Owner decision on the key name (2026-11-09, late).** The owner delegated the name to the agent and the key stays `heteroatoms: {policy}`, not DN-047's `cofactor_policy`: the gate refuses every non-water heteroatom residue, so a cofactor-only name would misdescribe it. This is final for 0.5.0; a later rename would be a breaking YAML change.

**Related:** DD-111, DD-201, DD-210, DD-329, DD-433, DD-456, DN-047.
## DD-476 — [IMPLEMENTED] A pose refused at reconstruction because its perceived bonds differ from the reference says so when the reference is a macrocycle

**Date:** 2026-11-09. **Status: IMPLEMENTED.** A message change in the DD-242 gate module `chemistry.py`; no gate decision changes. The owner approved closing issue #523's second option (a post-docking ring-closure check) on 2026-11-09; the fixing session re-scoped it to a message hint, and the plan the owner approved for this pass carries it as a hint. The measurement below is what supports the re-scoping.

### Finding

Issue #523 and DD-470 left open whether `run` writes a complex for a docked pose whose macrocycle ring is open. Measured 2026-11-09 (`dock2md run`, the VAL-012 receptor and rapamycin built from the CCD ideal SDF, box centre from the crystal ligand, Vina 1.2.5, Meeko 0.7.1, default exhaustiveness, one worker; the conda environment's own `vina` is a broken symlink, so `/usr/bin/vina` was put first on `PATH`): the DD-470 warning fired (ring of 29 atoms, `CG0`/`G0` written), the pose was loaded (68 atoms) and **refused** at stage `reconstruction` with `MissingHeavyAtomError` ("every atom can be paired, but the bonds perceived from the pose are not the bonds of the reference, so the pose is not accepted as the same molecule"). No complex was written (`--keep-complexes` directory empty), no interactions row; the run exited 1 because 0 of 1 compounds produced a result. So the open-ring pose is not written silently; the refusal does not say why. `dock` is different: it stops before reconstruction (`pipeline.py`, "pose preserved, analysis skipped"), so nothing refuses an open-ring pose there.

### Options considered

1. **A ring-closure gate** on poses. Rejected: no silent case was found, and a bond-length gate in the reconstruction path would be a core change.
2. **Pass Meeko's rigid-macrocycle option.** A change to preparation and to every docking number; out of scope here.
3. **A sentence in the existing refusal when the reference has a ring of 12 or more atoms** (chosen).

### Decision

`macrocycle_check.macrocycle_reference_hint(reference_mol)` returns one sentence when the reference ligand's RDKit molecule has a ring of `MACROCYCLE_MIN_RING_SIZE` (12, the DD-470 threshold) or more atoms, and `""` otherwise or on any error. `AtomMapper.map()` appends it to both of its messages for the case in which the pose has at least as many heavy atoms as the reference (the "bonds differ" message and the "could not be placed" message). The sentence says that a docking engine that treats the ring as flexible (Meeko's default, DD-470) can return a pose with the ring open and that this is a likely reason; it does not assert that it is the reason. The refusal, its exception class and everything else in the message are unchanged. It reaches `run`, `validate-docking` and any other caller of `AtomMapper.map()`.

### Evidence

- 15 tests (`tests/unit/test_dd476_macrocycle_reference_hint.py`): the helper on a 16-membered lactone, at the threshold (12 yes, 11 no), on benzene, `None`, an unsanitised molecule and a molecule that raises; both mapper messages with and without a macrocycle reference and with a mapper that has no `ligand`; and three real refusals through `LigandParser` and a constructed pose: an open-ring pose of the lactone is refused **with** the hint, the same pose with the ring closed maps, and an open pose of an ordinary ring is refused **without** it. The existing macrocycle and DN-046 tests pass unchanged.
- The unsanitised-molecule test found a gap in the first version of the helper (RDKit reports no rings for an unsanitised molecule instead of raising); fixed by re-reading the rings from a copy when none are reported.

### What changes for a user

Only the text of a refusal that already happened, and only when the reference ligand is a macrocycle.

### Limits

A message, not a check: a pose whose ring is only partly stretched, so that its bonds are still perceived, is not refused by this path and is not affected. One real macrocycle (rapamycin) was measured through `run`; the open-ring behaviour of `dock` is read from the code, not run. Meeko was not given its macrocycle options. Because `chemistry.py` is the DD-242 gate module, the T4 gated-build check is on the re-run list for the tag even though no decision it makes changes. The slow tier was not run.

**Related:** DD-199, DD-242, DD-470, DN-046, issue #523, EV-BENCH-290.

## DD-477 — [IMPLEMENTED] A CHARMM ion name with a blank element column gives its element, so the same ion gets the same outcome with or without the column

**Date:** 2026-11-09. **Status: IMPLEMENTED.** The owner asked on 2026-11-09 for the CHARMM ion-name gap (DD-472's recorded limit) to be closed and then asked for the open design choice to be settled with an independent Opus review; the choice below (option 1) follows that review and is open to the owner's revision. It refuses, by default, inputs that build today (see "What changes for a user").

### Finding

DD-472 refuses a supported metal ion that the receptor filter would drop under an unrecognised residue name when the element column says which metal it is. Measured 2026-11-09 with `scan_metal_ions` on a single-atom `HETATM` residue as CHARMM writes it:

| residue (atom) | element column written | element column blank |
|---|---|---|
| `SOD`, `POT`, `CAL`, `ZN2` (atom `ZN`), `CD2` (atom `CD`), `BAR`, `CES`, `LIT` | refused (`unsupported`) | **stripped, INFO line only** |
| `CLA` (chloride) | stripped, INFO line | stripped, INFO line |
| `MG`, `ZN` | kept | kept |

The same record therefore gets opposite outcomes depending on one column. DD-472 recorded the blank case as "still dropped without a refusal because nothing else says it is a metal". Something does: the name is the CHARMM force field's own name for the ion. **What the real CHARMM-GUI route hands over does not contain this case** (checked 2026-11-09 on the repository's two real fixtures, e.g. `charmm-gui-8471736604/step1_pdbreader.pdb`): all records are `ATOM` (0 `HETATM`, 8,207 `ATOM`), there is no element column, and there is no ion residue at all, because PDB Reader runs before Solution Builder adds solvent and ions. The case needs a `HETATM` residue with a CHARMM name and a blank element column, which only a converted file (rewritten by VMD, MDAnalysis or Open Babel) would present; no such file is in the repository.

### Options considered

1. **Read the element from the CHARMM name when the column is blank, for all nine names** (chosen). One rule, no inconsistency, same certainty test as DD-472's `MO`.
2. **Read it only for multivalent names** (`CAL`, `ZN2`, `CD2`, `BAR`). Keeps `SOD`/`POT` counter-ions out of the refusal, but leaves `SOD` refused when the column says `NA` and stripped when it is blank: the inconsistency stays.
3. **Do nothing and record it.** The structural ion is dropped with an INFO line and the run completes: the DD-201/DD-456 failure.
4. **Treat alkali ions as counter-ions in both the written and the blank case** (stripped with a message, not refused). Rejected: DD-111 keeps a `HETATM` `NA` or `K` as possibly structural (allosteric Na+ sites, K+ in channels), and treating `SOD` as disposable while keeping `NA` would create a new name-based inconsistency.

**Review (2026-11-09, one read-only Opus pass, each point re-checked by me).** It confirmed the table against the code, recommended option 1 or 2 and not 3 or 4, and found that this entry had attributed the cost to the CHARMM-GUI route, which the fixtures contradict (corrected above, checked by me). It also noted that no test covered an `ATOM`-record CHARMM ion and that the rename hint was unverified on the CHARMM36 port: `NA`, `K` and `CA` are known ion residue names in the port (checked with the package's own `force_field_residue_names`), so the hint holds.

### Decision

Option 1. `md_receptor_extraction._CHARMM_ION_ELEMENTS` holds the nine three-letter names the CHARMM36 port defines for a metal ion (read from its `ions.itp`): `SOD` NA, `POT` K, `CAL` CA, `CES` CS, `LIT` LI, `RUB` RB, `BAR` BA, `ZN2` ZN, `CD2` CD. In `scan_metal_ions`, for a single-atom residue with a blank element column whose name is in the table and whose atom is named like the residue or like the element (`ZN2` is written with atom `ZN`), the element is taken from the table and the entry is marked `element_inferred` and `element_from_name`. From there DD-472 applies unchanged: the structure gate refuses it under `metal_site.policy: refuse` (default) and `acknowledge` proceeds and records the drop. The per-ion warning says there is no element column and that the CHARMM name gives the element, and names the rename that keeps the ion. `CLA` is not a metal and `MG` is already recognised, so neither changes.

### Evidence

- 31 tests (`tests/unit/test_dd477_charmm_ion_names.py`): each of the nine names is read; the same record gets the same outcome with and without the element column; the gate refuses and names the rename; `acknowledge` proceeds and the warning says why; an atom named neither like the residue nor the element is not guessed; a multi-atom residue with a CHARMM name is not an ion; chloride stays stripped; recognised names are unchanged; the shared filter still only drops; an `ATOM`-record ion (the CHARMM-GUI convention) is not seen by the scanner. Against `main`'s source 22 of the 31 fail (measured on the first 30; the later `ATOM`-record test pins unchanged behaviour and passes on both) and the "unchanged" guards pass. The DD-472, DD-456 and receptor-extraction tests pass unchanged.
- **Impact, measured 2026-11-09:** 17,653 distinct stored PDB files (both experiment trees, de-duplicated by content), 2,440 of them with `HETATM` records: **0 newly flagged**. No stored structure gains a refusal.

### What changes for a user

A complex-only MD run (`md run` / `md prepare`) whose complex has a single-atom `SOD`, `POT`, `CAL`, `ZN2`, `CD2`, `BAR`, `CES`, `LIT` or `RUB` residue with a blank element column now refuses by default instead of dropping it. That includes `SOD` and `POT` in such a file, which already refuse when the element is written: the user removes the ions, renames them to `NA`/`K` (kept), or sets `metal_site.policy: acknowledge`. This does not affect the CHARMM-GUI route as the fixtures show it (no `HETATM`, no ions), so the practical cost is expected to be small; the benefit is equally narrow, a consistent outcome for a converted file. An ion written as an `ATOM` record is not seen by this scanner at all: the filter keeps every `ATOM` line, DD-471's check sees the name, and `pdb2gmx` builds or rejects it (not changed here).

### Limits

Only the nine three-letter names. The scanner reads residue names from columns 18-20 (DD-472's limit), so four-character CHARMM names (`CU1P`, `FE2P`, `MN2P`, ...) are not handled and are still stripped with an INFO line. The table is the CHARMM36 port's; another force field's ion names are not read. A name is not a proof: a residue called `CAL` with an atom named `CAL` is taken to be calcium. An ion written as `ATOM` records is outside this scanner (the CHARMM-GUI convention), and what `pdb2gmx` does with it was not examined here. No real `HETATM` CHARMM-named blank-element file was available, so the tests use constructed records. The slow tier was not run.

**Owner confirmation (2026-11-09, late).** The owner confirmed option 1 (read the element from all nine CHARMM ion names). It was first chosen by the agent after one independent review, on the owner's earlier delegation; it now stands as the owner's decision.

**Related:** DD-111, DD-201, DD-210, DD-456, DD-472, DD-475.

## DD-478 — [IMPLEMENTED] A docked pose whose molecule is broken is flagged `broken_bond_pose`, so a ring-opened macrocycle pose no longer ranks without a message

**Date:** 2026-11-09. **Status: IMPLEMENTED.** Closes the gap issue #523 left open after DD-470 (a warning at preparation) and DD-476 (a hint in the reconstruction message). The owner told me on 2026-11-09 to decide the next step myself; I chose the flag and not Meeko's rigid-macrocycle option, for the reason under "Options".

### Finding

Measured 2026-11-09 (rapamycin, 65 heavy atoms; the VAL-012 receptor and box; Meeko 0.7.1; Vina 1.2.5, exhaustiveness 8, nine modes; one RDKit conformer, seed 7; seeds 101, 102 and 103). For every pose the longest bond of the molecule written in the PDBQT's own `REMARK SMILES` (atoms tied to the file by `REMARK SMILES IDX`) was measured.

| Meeko preparation | Poses with a closed ring | Longest bond, all poses | Best Vina score |
|---|---|---|---|
| default | **0 of 27** | 18.9 to 25.8 A | -6.6 to -6.9 kcal/mol |
| `--rigid_macrocycles` | 27 of 27 | 1.6 A | -8.3 kcal/mol |

The failure is not a seed accident: pose 1 is ring-opened in all three seeds. `dock2md run` already refused such a pose at reconstruction (DD-476 wording); `dock` does not reconstruct, so the open-ring pose was written, scored and could be ranked with only DD-470's preparation warning as notice. A `dock2md dock` run on the same ligand now logs the flag, writes it to `docking_summary.summary.csv` and counts it in the run-level warning.

### Options considered

1. **Flag the reported pose when a bond of its molecule is longer than 2.5 A** (chosen). It follows DD-298's rule (describe and record, never refuse, since the pose is a real search output). It costs one RDKit SMILES parse per docked compound and needs no new column.
2. **Pass `--rigid_macrocycles` to Meeko.** Not adopted here. It closes the ring in all 27 poses, but it fixes the macrocycle at the single input conformer, so a closed pose is not necessarily a good one. Whether it keeps pose quality (crystal RMSD on rapamycin and a few other macrocycles) has not been measured. It would change what every macrocycle screen returns, which needs that comparison and the owner's decision; it stays a follow-up.
3. **Refuse the compound.** Rejected: `run` already refuses at reconstruction; for `dock` the repository rule "refuse, don't warn, when the wrong RESULT survives" would apply to a result that a user can inspect, and DD-298 chose to flag for exactly this class.

### Decision

`docking_reliability.longest_pose_bond(path, pose)` reads the molecule from the file's `REMARK SMILES` and `REMARK SMILES IDX`, as the reference parser already does, and returns the longest heavy-atom bond in the given model. `with_pose_check` adds `broken_bond_pose` to the DD-298 flags when it exceeds `BROKEN_BOND_A = 2.5` A. The pipeline calls it on the representative pose right after the best record is chosen, before the score gate, so a gated compound carries the flag too. A warning names the longest bond. The flag reuses the existing `docking_reliability_flags` column and the run-level counts; no column, schema or manifest key is added. The 2.5 A threshold is a **judgement**: the longest ordinary bond in drug-like ligands is C-I at about 2.15 A, a closed Meeko macrocycle stayed at 1.6 A, and the ring-opened poses were 19 to 26 A, so the gap is wide. It never raises (a diagnostic must not fail a docking) and a file that does not describe its molecule is simply not assessed.

### Evidence

- 17 tests (`tests/unit/test_dd478_broken_bond_pose.py`), among them Meeko's own output for a 16-membered lactone (closed conformer not flagged, half of it moved as an opened ring allows is), model selection, the strict boundary, hydrogens, files without the remarks, the pipeline wiring. The DD-298 tests pass unchanged.
- The function reproduces the measurement on the real poses (default 19.3, 19.0, 20.5 A for poses 1, 2, 9 of seed 101; rigid 1.6 A).
- A real `dock2md dock` run on rapamycin: the log warning, the `broken_bond_pose` value in `docking_summary.summary.csv` and the run-level count appear; exit code 0.
- Scripts: `validation/macrocycle_closure_probe/` (paths inside are the ones used on 2026-11-09).

### What changes for a user

`run` and `dock` with `vina`, `smina` or `gnina` add `broken_bond_pose` to `docking_reliability_flags` for a compound whose representative pose has a bond longer than 2.5 A, and log one warning for it. Nothing is refused, dropped or re-ranked, so a flagged pose still takes part in a score-based ranking in `dock`; the flag is what tells the user not to trust it. A `run` compound with such a pose still fails at reconstruction as before.

### Limits

Only the representative pose is checked, not every pose of a multi-pose cohort. Only a PDBQT that carries Meeko's `REMARK SMILES` and `REMARK SMILES IDX` is assessed: this was measured for Vina; whether smina and gnina keep those remarks in their output was not measured, and a file without them is silently not assessed. `rdock` and `autodock4` are not assessed. The check is on bond length, so it sees an opened ring or any other stretched bond but not a ring that closed with the wrong geometry. Rigid-macrocycle preparation is not adopted (above).

**Related:** DD-198, DD-199, DD-298, DD-470, DD-476, issue #523.

## DD-479 — [IMPLEMENTED] A MOL2 reference ligand keeps its stereo through coordinate transfer, so the stereo gate can refuse an inverted pose

**Date:** 2026-11-11. **Status: IMPLEMENTED.** Source: the Call A audit of 2026-11-10 (finding A1-2); decided on the owner's instruction of 2026-11-11 after an Opus 5.5 review of the options.

### Finding

The package's own MOL2 parser returns no RDKit mol (`parser.py`), `CoordinateTransfer.transfer()` then rebuilt it with `to_rdkit`, which only sanitises, and `verify_declared_stereochemistry` (DD-242) returns when the molecule has no chiral tag. Measured on 2026-11-10: a molecule with one S centre, written to MOL2 by Open Babel, read by RDKit's own reader keeps S, and by the package path gives no tag. A mirrored pose from a MOL2 reference was accepted with exit 0 (`tests/unit/test_dd479_mol2_reference_stereo.py::test_mirrored_pose_from_a_mol2_reference_is_refused` fails on `5a19f3bf`); the same molecule as an SDF reference was refused.

### Decision

In the `rdkit_mol is None` branch of `transfer()`, call `Chem.AssignStereochemistryFrom3D` on the molecule built from the reference, before the pose coordinates replace its own. Not in `to_rdkit`: `ligand_preparer.py` calls it on every companion-paired PDBQT, SDF companions included, after the pose is transferred, so a change there would perceive stereo from the pose and alter SDF-companion output that works today. Rejected: refusing MOL2 references in `--mode md` (removes a working input); documenting only (leaves a silent wrong result).

### Evidence

Three tests in the file above (premise, same pose transfers, mirrored pose refused); the existing stereo-gate, DD-171, DD-179 and hydrogen-placement tests pass. No `.mol2` appears in `validation/corpus.yaml`. DN-014 Option A files under `validation/` mention MOL2; whether any validation tier feeds a MOL2 reference to `CoordinateTransfer` was not established, so no tier was re-run for this entry.

### What changes for a user

An inverted pose against a MOL2 reference is now refused with the DD-242 message, as it already was for SDF. `AssignStereochemistryFrom3D` also assigns double-bond (E/Z) stereo, and the gate checks double bonds by default, so a MOL2 reference now goes through that check too; probed on 2026-11-11 for a flat (z = 0) copy of a molecule, E/Z was assigned from the 2-D coordinates and the centre stayed untagged. That is probably right (a drawing keeps E/Z) but no test covers it. Not probed: a real symmetric MOL2 (the gate's canonical-SMILES comparison, DD-242, guards it) and a poorly built near-planar sp3 centre.

## DD-480 — [IMPLEMENTED] An input that leaves stereocentres or double bonds unspecified logs one warning per compound

**Date:** 2026-11-11. **Status: IMPLEMENTED.** Source: Call A finding A1-1. Amends DD-041.

### Finding

`ligand_preparer.py` set `stereochemistry_source="arbitrarily_assigned_during_embedding"` for a SMILES with an unspecified stereocentre, and nothing read it (`grep` over `src/`), although the module docstring says such cases are never silently accepted. Unspecified double bonds were not counted at all.

### Decision

Count unspecified double bonds (`Chem.FindPotentialStereo`) beside the centres; flag either; log one warning naming the compound and both counts. A summary column was not added: it changes the summary CSV header and a resume rejects a header mismatch, so existing partial runs could not be resumed. Whether to expose the flag as a column is left open.

### Evidence

`tests/unit/test_ligand_preparer.py`: warning for a centre, for a double bond, none for a fully specified input. The chemistry produced is unchanged.

## DD-481 — [IMPLEMENTED] A docking resume refuses when the library no longer names the same compound at each finished index

**Date:** 2026-11-11. **Status: IMPLEMENTED.** Source: Call A findings A1-3 and D12 (library part). Amends DD-058E decision 2.

### Finding

Resume skips finished compounds by `candidate_index` alone (`coordinator.py`); the fingerprint holds no library path or digest. A library edited, reordered or shortened between runs skipped the wrong compounds and finished at exit 0. `docs/USAGE.md` said the library is "pinned by candidate ordering", which nothing enforced.

### Decision

`resume.refuse_changed_library` compares the identifier recorded in each finished summary row with the compound now at that index and refuses on a difference or an index past the end, before anything is appended. Rows with no identifier are not judged. Identifier equality does not detect an edited structure under an unchanged name, and it cannot see a reorder of a library whose identifiers are synthetic (`row_<n>` for a table with no ID column, or blank SDF names), because every position keeps its name. Not done: adding eligibility, binding requirements and ranking choices to the fingerprint (D12, second part). `check_compatible` already refuses a change of `dock2md_version`, so new fields would only affect runs of one version, which today means untagged 0.5.0 development installs; the addition was left out because it needs its own evidence and decision, not because it would break released runs. USAGE states that those settings are not compared. This is frozen resume code: changed on the owner's instruction of 2026-11-11 with a test as evidence.

### Evidence

`tests/unit/test_dd481_resume_library_identity.py` (6 tests: unchanged, reordered, replaced, shortened, no identifier, message). The resume tests pass. The coordinator call is pinned by a structural test only. No real resumed run was made.

## DD-482 — [IMPLEMENTED] `dock2md doctor` imports `pymol2` instead of only locating it, so a PyMOL that cannot load is not reported as present

**Date:** 2026-11-11. **Status: IMPLEMENTED.** Found by the fresh-machine check of the dispatch live test (EV-BENCH-298), on an Ubuntu 22.04 VM built from the lock files.

### Finding

`pymol2` was installed but `import pymol2` raised `ImportError: libGL.so.1: cannot open shared object file` (a headless machine has no libGL). `doctor` decides a Python package is present with `importlib.util.find_spec`, which only locates it, so it printed `[OK] python: pymol2 (optional: docking overlay figures)`. The runtime check `docking_figure.is_pymol_available()` imports the package and catches `ImportError`, so the figure was skipped, correctly; `doctor` and the runtime disagreed. The same VM also showed a test that errored instead of skipping: `test_figure_is_on_by_default_and_writes_overlay_png` guarded with `pytest.importorskip("pymol2")`, which in the installed pytest skips only on `ModuleNotFoundError`.

### Decision

`doctor` imports the packages named in `_MUST_IMPORT` (only `pymol2`) and treats an `ImportError` as not present; every other package is still only located, because importing RDKit or OpenMM there would be slow. The `pymol2` hint now says that on a headless Linux machine it also needs libGL (`apt install libgl1`). `pymol2` is an optional row, so a failed import shows `[OFF]` and never changes the exit code. The redocking test is guarded with the package's own `is_pymol_available()`. Rejected: making `doctor` import every package (cost); leaving the test and the doctor row as they were (the first fails on any headless machine, the second misleads).

### Evidence

`tests/unit/test_dd482_doctor_pymol_importable.py` (5 tests; with `_MUST_IMPORT` emptied, the two that target the fix fail). On the VM that exposed it, `doctor` now prints `[OFF    ] python: pymol2 (optional: docking overlay figures)` and the redocking test skips with its reason. Locally (PyMOL working) the redocking tests pass (56). No real figure was rendered on the headless machine.

### What changes for a user

On a machine where PyMOL is installed but cannot load, `doctor` shows the docking-overlay row as `[OFF]` with the libGL hint instead of `[OK]`; nothing else changes.
## DD-483 — [IMPLEMENTED] The SSH backend leaves a leading `~` of `remote_workdir` for the remote shell, so the default and the shipped template no longer create a directory named "~"

**Date:** 2026-11-11. **Status: IMPLEMENTED on a draft PR; frozen infrastructure (`dispatch/`), so not to be merged without the owner's sign-off under the frozen-code rule of 2026-11-10.** Found by the dispatch live test (EV-BENCH-298), on a real SSH host.

### Finding

`SSHBackend.prepare` built `mkdir -p {shlex.quote(root)} && cd {shlex.quote(root)} && pwd`. `shlex.quote("~/dock2md/runs/x")` is `'~/dock2md/runs/x'`, and a quoted tilde is not expanded by the remote shell, so `remote_workdir: ~/dock2md/runs` (the value of the shipped `execution_remote_ssh.yaml`, and the code's own default `~/dock2md`) created a directory literally named `~` inside the home directory: the live runs wrote to `/home/<user>/~/dock2md/runs/<run>`. Nothing failed, because every later step uses the absolute path that `pwd` returned, and the code comment said that `pwd` resolves `~` server-side, which the quoting prevented. DD-143 lists "the remote home directory resolved server-side rather than guessed" among the properties its tests pin; the test (`test_the_remote_home_directory_is_resolved_server_side`) checked that `pwd` was asked for, not that the tilde reached the shell unquoted, so it could not catch this.

### Decision

A new helper `_remote_path` emits `"$HOME"` followed by the quoted rest of the path for `~` and `~/...`, and `shlex.quote` for any other path; `prepare` uses it. `"$HOME"` is expanded by every POSIX shell. `~user/...` is not supported and stays quoted as written (not used by any shipped profile). Rejected: changing only the template to a relative path, which would leave the code default wrong; expanding `~` on the client, which DD-143 rightly forbids because the client cannot know the remote home.

### Evidence

`tests/unit/test_dispatch_ssh_backend.py::test_a_leading_tilde_is_left_for_the_remote_shell_to_expand` fails without the change and passes with it; `test_remote_path_leaves_other_paths_quoted` pins the other path forms; the 60 dispatch SSH and Slurm tests pass. Live, against the VM of EV-BENCH-298: with the change the attached SSH run (T1) and the detached Slurm run (T5) put their workspaces in `/home/<user>/dock2md/runs/...` and passed; before it they were in `/home/<user>/~/dock2md/runs/...`.

### What changes for a user

Runs dispatched with `remote_workdir: ~/...` (or no `remote_workdir`) get their workspace under the real home directory. A workspace created by an earlier version under a literal `~` directory is not moved. No change for an absolute `remote_workdir`.

## DD-484 — [IMPLEMENTED] Dependency use recorded in worker processes reaches the run's provenance, so `CITATION.txt` and the manifest no longer depend on `--workers`

**Date:** 2026-11-13. **Status: IMPLEMENTED on a draft PR; touches `run_engine/` (parallel execution infrastructure), so not to be merged without the review the owner requires.** Found by the senior reviewer of the fresh-install review of 2026-11-12 (finding F1; `docs/FRESH_INSTALL_REVIEW_2026-11-12.md` is kept in the private manuscript repository).

### Finding

With `--workers` above 1, `run_manifest.json` listed `{meeko}` and `CITATION.txt` listed Dock2MD, Vina and Meeko only, while the same inputs with one worker also listed PLIP, Open Babel (PLIP backend) and RDKit. The records of DD-172 are kept in a module-level accumulator, "one process, one module-level accumulator" (`dependency_tracking.py`); the per-compound work runs in a `ProcessPoolExecutor` whose workers rebuild the preparer and runner, so what a worker used stayed in that worker. The parent that writes the files never saw it. `interactions.csv` was complete in both cases, so only the provenance claim was wrong: a user who pastes the citation list into a paper would omit PLIP and Open Babel without knowing.

### Decision

A worker returns what it used. `take_dependency_events()` returns copies of a process's records and clears them; `merge_dependency_events()` applies them to another process's record with the rules of `record_use` (counts add, "failed" wins over "executed", the first non-empty version and detail are kept). `_init_worker` clears the accumulator a forked worker inherits; `_worker_execute_chunk` takes the chunk's records at its end and attaches them to the chunk's first `CompoundResult` (new optional field `dependency_events`, default empty); the coordinator merges them as each chunk's future completes. A chunk that crashes the pool contributes nothing, like its results. Rejected: a per-worker file merged at the end (needs cleanup, and a crashed worker loses its records anyway); a queue like the log queue (records could arrive after the parent has written the files); deriving the list from the configuration in the parent (contradicts DD-172's rule that the list is what was executed, not what could run).

### Evidence

`tests/unit/test_worker_dependency_provenance.py`: taking clears and returns copies; merging follows the `record_use` rules; and a real two-worker `RunEngine` run (module-level stand-ins, pattern of `test_run_engine_broken_pool.py`) ends with PLIP recorded five times in the parent, which never called `record_use` itself. The 132 tests of the neighbouring parallel, chunk, broken-pool and DD-172/173/062B files pass. The slow `tests/integration/test_run_engine_parallel.py` (real Vina; includes `test_real_parallel_execution_matches_sequential_output_exactly`, one worker against four, byte-identical outputs) passes with the change: 5 passed in 28 s. Not measured: the pickling cost of the records (a few small objects per chunk).

### What changes for a user

`CITATION.txt` and `run_manifest.json` list the same software for a run whatever its `--workers`. A run made earlier with `--workers` above 1 has a manifest that omits tools it used; it is not rewritten.

## DD-485 — [IMPLEMENTED] A time step beyond 2 fs with constraints other than `all-bonds` is refused when the MD config is read, by the rule the run already applies

**Date:** 2026-11-13. **Status: IMPLEMENTED on a draft PR.** Finding F3 of the fresh-install review of 2026-11-12.

### Finding

`protocol.timestep_fs: 5.0` with `constraints: h-bonds` passed `dock2md validate-config` and `dock2md md prepare`, then `md run` refused it with "Type A refusal at stage 'nvt'" (DD-063C's own example) after the system had been built. The rule lived only in `execution_policy._validate_timestep_constraints`, called when the NVT stage is planned.

### Decision

`md_workflow_config.refuse_inconsistent_timestep_constraints`, called where `refuse_short_production` (DD-356) already runs, calls that same `execution_policy` function with the run's own defaults (2.0 fs, `h-bonds`) and turns its refusal into an `MDWorkflowConfigError` naming both keys. The rule is not copied or edited (one rule, two layers, as DD-063C's I4); the runtime check stays for configs built in Python. `validate-config`, `md prepare` and `md batch` pick it up with no further change. Out of scope and unchanged: whether 4 fs with `all-bonds` and no hydrogen-mass repartitioning is sensible.

### Evidence

`tests/unit/test_review_f3_timestep_constraints_at_config_read.py` (11 tests; the refusals fail without the change): 5 fs and 4 fs with `h-bonds` or the default are refused on both engines, 2 fs and 4 fs with `all-bonds` still load, the error is a `Dock2MDError`, `validate-config` exits non-zero, and the function is the runtime one. 1,608 MD, protocol, template, example and `validate-config` tests pass, so no shipped template or example is affected.

### What changes for a user

A config with a time step above 2 fs and constraints other than `all-bonds` is refused by `validate-config` and `md prepare`, as it already was by `md run`. A config that `md prepare` accepted before and `md run` would have refused is now refused earlier; nothing that ran before is refused.

## DD-486 — [IMPLEMENTED] Opt-in `--strict` exit status for `run` and `dock`, and one closing warning for a partial failure; the default exit codes of DD-372 and DD-462 are unchanged

**Date:** 2026-11-13. **Status: IMPLEMENTED on a draft PR.** Finding F4 of the fresh-install review of 2026-11-12.

### Finding

`run` and `dock` exit 1 only when every compound failed (DD-372). A run in which some compounds failed, or in which the score gate removed all of them, exits 0 with the failures as WARNING lines and `failed` rows in the summary CSV, so a script could not tell it from a clean run without parsing the CSV. The README says a failing compound is logged and the run continues; it did not say the exit status stays 0.

### Decision

The default does not change: scripts that test for 0 or 1 keep working, and DD-462 rejected a new exit code. Two additions. (1) Without the flag a run that had failures, or in which none passed, ends with one WARNING naming the counts and the flag. (2) `--strict` (command line only; the YAML public API is closed, so there is deliberately no key) makes the run exit 1, with the same typed error and after every output is written, when any compound failed, when every processed compound was removed by the score gate, or when none was processed. A resumed run is not judged, for the reason `refuse_if_nothing_succeeded` gives. Implementation: `report_partial_failure` beside `refuse_if_nothing_succeeded`, `RunConfig.strict`, a `gated` tally on the dataset writer. Not done: a new exit code; applying `--strict` to `interactions`, `screen`, `batch` (their exit rules are separate decisions); a count line on success (it would change the stderr of every successful run).

### Evidence

`tests/unit/test_review_f4_strict_exit_status.py` (16 tests): the outcome table over tallies, three real `RunEngine` runs (partial failure warns without the flag and raises with it after writing the summary; all-gated raises only with it), and the flag on both `--help` pages. `test_resume.py` classifies the new field as not compared on resume. 1,313 related tests pass.

### What changes for a user

Nothing unless they pass `--strict` or read the log: a run with failures now ends with a warning that says the exit status is still 0 and how to change that.

## DD-487 — [IMPLEMENTED] A score threshold whose sign contradicts the engine's score direction is warned about when the config is read; sign only, never a refusal

**Date:** 2026-11-13. **Status: IMPLEMENTED on a draft PR.** Finding F7 of the fresh-install review of 2026-11-12.

### Finding

For a lower-is-better engine (Vina-family kcal/mol), `score_gate.threshold: 7.0` or `--score-threshold 7` (a sign slip for -7.0) was accepted by `validate-config` and `run` and passed essentially every pose, with no message; the template comment said Dock2MD "does not warn". The same holds for a negative threshold on a higher-is-better gnina `cnnscore` or `cnnaffinity`. No decision recorded warn against refuse; DD-289 only guards the signs in the shipped templates and rules out judging magnitude.

### Decision

Warn, not refuse: positive Vina scores exist (a clash), so the sign alone cannot make a threshold invalid. `score_threshold_sign_warning(engine, gnina_score, threshold)` in the workflow loader returns the text (the direction table is the one `_permissive_threshold` already used, now shared); for a threshold given in the workflow file or by `--score-threshold` the loader adds it to `deprecation_warnings`, which `run`, `dock` and `validate-config` already print, and the flag-only paths of `run` and `dock` print it directly. Only the sign is judged, never the magnitude (DD-289's non-goal stands). The template comment in `workflow_standard.yaml` and the `score_gate` row of `USAGE.md` say so. Not covered: `interactions`/`screen --score-cutoff`, whose cutoff has its own semantics; CNN scores above 1, which are magnitude.

### Evidence

`tests/unit/test_review_f7_score_threshold_sign_warning.py` (23 tests): a table over engine, `gnina_score` and sign (including `minimizedaffinity`, which is kcal/mol), the suggested flipped sign, magnitude never judged, the workflow-file and CLI-override paths, a correct sign and no gate silent, loading unchanged, and a real subprocess for `run` and `dock`. 1,571 related template, config, score and CLI tests pass.

### What changes for a user

A threshold with the wrong sign for the engine prints "Warning: score threshold 7 is positive for vina ... Did you mean -7?" once; the run is otherwise unchanged.

### Addendum (2026-11-13): the Opus review of #578

Three corrections, each with a test in `tests/unit/test_review_lane3_opus_followups.py`. (1) DD-487's sign check and the older `_permissive_threshold` read `docking.gnina_score` from the file only, although `--gnina-score` overrides it; with the file on the default `cnnscore` and `--gnina-score minimizedaffinity`, an ungated run got a threshold of minus infinity for a lower-is-better score and gated every compound. Both now read the score actually used. (2) DD-486 counted compounds removed by the property, ADMET and structural-alert filters (status `filtered`) as passed, so `--strict` exited 0 when all were removed; they are now counted and do not pass. (3) The partial-failure warning said the exit status stays 0, which `dock` contradicts when none passed the score gate; the warning and the `dock` help now say so. Not changed: `--strict` is ignored on a run that resumes (documented), and a deliberately positive Vina threshold still gets a warning that cannot change what loads.

## DD-488 — [IMPLEMENTED] OpenMM NVT draws its own initial velocities; they were inherited zeros

**Date:** 2026-11-13
**Status:** **Implemented** on a draft PR. Found by the fresh-install review (F15). The change is in the OpenMM backend's stage setup, which the infrastructure freeze does not name (`simulation_engine.py`, `execution_policy.py`, `md_resume.py`, dispatch); it changes the starting state of OpenMM NVT stages, so it needs the owner's attention before merge.

### Finding

`OpenMMSimulationBackend._run_stage_unguarded` set an NVT stage's velocities from the previous stage whenever it was handed some. After `minimizeEnergy` they are OpenMM's initial zeros: the `em.state.xml` of the three OpenMM runs kept under `experiments/` (`VAL-004_1RA2`, `VAL-006_1HXW`, `VAL-007_3HTB_charmm_gui`, each `run_output_openmm/sim/`) holds `max |v|` exactly 0 for 30,836 to 53,854 particles, and the first five NVT temperatures in the `nvt.state.csv` of each ran 186 to 189 K, then about 250, 274, 286 and 290 to 294 K for a 300 K target. (Three further OpenMM runs examined earlier gave the same; their folders are not kept, so only the three above can be checked.) So NVT started near 0 K and the thermostat heated it, and `protocol.seed` never reached `setVelocitiesToTemperature` on a fresh run. GROMACS draws velocities at NVT (`gen_vel = yes`), so the two backends did not start the same way.

DD-319 records that "the five-replica campaign runs started from different velocities". That is not what happened for OpenMM: the replicas differed through the unseeded Langevin integrator's noise, not through their velocity seeds, which were never used. DD-319's own decision (an unset seed is seed 0; the integrator is never seeded) stands. Its text is in part 7, which is at the render limit, so it is annotated here instead of edited.

### Decision

NVT always draws velocities at its target temperature with `setVelocitiesToTemperature(temperature, seed)`, the seed being `protocol.seed` or 0 when unset (DD-319). NPT and production continue from the previous stage's velocities, as before. A stage resumed from its own checkpoint keeps the checkpoint's velocities. Rejected: drawing at the start of every stage, which would break the continuity between stages that GROMACS keeps.

### Evidence

`tests/unit/test_openmm_nvt_initial_velocities.py` drives the real `_run_stage_unguarded` on 1000 non-interacting particles: with inherited zeros the NVT kinetic temperature is 300 K within 15% with the change and fails without it; the same seed gives correlated velocities and a different seed uncorrelated ones; NPT keeps the velocities it is given. Three of the four tests fail without the change.

### What changes for a user

OpenMM runs start NVT at the target temperature instead of near 0 K, and `protocol.seed` now fixes the NVT initial velocities. Results of earlier OpenMM runs are not changed or re-run; their NVT stage began cold. The publication methods text (`publication_provenance.py`) and `docs/USAGE.md` say replicas differ in initial velocities generated from per-replica seeds; for every OpenMM replica set run before this change that was not true (they differed through the unseeded thermostat), so a methods paragraph produced for such a set overstates what seeded them. From this change on it is true for the NVT draw. Only NVT uses the seed; NPT and production continue the velocities they are given.


## DD-489 — [IMPLEMENTED] Receptor preparation repeats Meeko's intermittent hydrogen-placement failure, up to three attempts in all, and repeats nothing else

**Date:** 2026-11-13
**Status:** **Implemented** on a pull request, approved by the owner on 2026-11-13 ("Retry") after the evidence gate below. The change is in `docking_runner.py` (the Meeko receptor-preparation call), which the infrastructure freeze (CLAUDE.md section 5) does not name, but it changes behaviour in a commonly used path and the way refusals are counted, so it is recorded as a decision.

### Finding

Issue #569. Meeko 0.7.1 (`mk_prepare_receptor.py`) fails now and then on the same input in the same environment, with `RuntimeError: Updated N H positions but deleted M` raised in `update_H_positions` while it builds a chemical template for a residue it has no stored template for. The "not in residue_templates" warning prints on every such run, successful or not. The gate (EV-BENCH-305): 18 of the 85 Astex receptor files print that warning and still prepare; each was run 20 times, sequentially, in a fresh process. 7 of 360 runs failed (1.9 %, Wilson 95 % 0.9 to 4.0 %), every failure the hydrogen-placement error, on two receptors only, both with FAD (`1SG0_STL` 5 of 20, `1J3J_CP6` 2 of 20; the other 16 receptors 0 of 20). For every one of the 18 receptors all successful outputs had the same md5, so a repeat cannot change a result. Meeko has no seed option and no random call on this path; upstream knows the failure (forlilab/Meeko#351, open). The refusal message already says it is intermittent (#585).

### Decision

`_run_meeko_receptor_command` runs `mk_prepare_receptor.py` and, when it exits non-zero and the **terminal exception** of its output is the hydrogen-placement error (`H positions but deleted` or `Range Error`; never a warning, never any other failure), runs it again in a fresh process, up to `MEEKO_RECEPTOR_MAX_ATTEMPTS = 3` attempts in total. Each failed attempt is logged as a WARNING with the error. The rigid and the flexible receptor preparation both use it. The dependency record (`record_use`, which makes a failure win) is written once, for the final outcome, and its detail says "(succeeded on attempt n of 3)" or "(failed after 3 attempts)"; a first-attempt result is unchanged. When every attempt fails the refusal is the existing message plus "It was tried 3 times." A missing template, an element without a covalent radius, a failed template download, an unknown residue code and any other failure are refused at once, as before.

Three attempts, not two: at the worst measured rate (25 %) one retry leaves about 6 % of runs refused, three attempts about 1.6 %; at the overall rate (1.9 %) three attempts leave about 0.001 %. A failed attempt takes about 4 s.

**Rejected:** leaving it (the refusal is accurate but affected receptors are refused 2 to 25 % of the time, which makes a run's outcome depend on chance); retrying on any non-zero exit (would hide deterministic problems: missing templates, unknown elements, the network); pinning a seed (Meeko has none to pin); retrying silently (the attempt count is logged and recorded).

### Evidence

EV-BENCH-305 (the gate: rates, per-receptor results, md5 identity; data and script in the repository); `tests/unit/test_meeko_receptor_retry.py` (10 tests: repeated until success, stops at 3, no other failure repeated, the warning alone does not trigger, the dependency record and the refusal text); a captured real failure text from the gate.

### What changes for a user

A receptor with a residue Meeko builds a template for (a cofactor such as FAD) that was refused by chance now usually prepares, with a WARNING in the log per failed attempt. Results of a receptor that prepares are unchanged (one md5). **Counting:** a run that earlier would have been a refusal can now succeed, so refusal counts measured before this change (for example EV-BENCH-300, where `1SG0_STL` and `1T9B_1CS` were refused at one seed of three) and after it are not directly comparable; a study should say which accounting it used. The gate used the raw receptor files and machine load was not controlled (CI ran on the same machine for part of it), so the per-receptor rates are indicative.

### Not done

The independence of a second attempt is not established (the run after a failure failed again in 1 of 7 cases, a small sample); recording the downloaded template's hash (#591); a report that Meeko itself retries or seeds. Related: #568, #569, #585, #591, DD-484.

## DD-490 — [IMPLEMENTED] `validate-docking` builds its crystal reference from heavy atoms and does not rebuild or check hydrogens for it

**Date:** 2026-11-14
**Status:** **Implemented** on a pull request. The owner asked on 2026-11-14 for the issue to be settled by a real fix, not by a documentation note, and left the design to the investigation below. `chemistry.py` and `redocking_validation.py` change; no frozen area (protocol v1, execution, infrastructure) is touched.

### Finding

Issue #582. `validate-docking` refused `1S3V_TQD` and `1XOQ_ROF` (2 of the 85 Astex systems of EV-BENCH-300) before any docking, at the crystal ligand's coordinate transfer: the package rebuilt the hydrogens of the crystal ligand's own coordinates (its file carries none) and the F-C1 hydrogen guard (DD-375 lineage) refused the rebuild. The docked poses were never at fault (identical in `run` and `validate-docking`; the wrong statement that the guard refused the top-scored pose was corrected in #587). Why the rebuild fails, from the recorded geometry (read-only reproduction on tree `a41a2d15`):

- `1S3V_TQD`: the dock-ligand file (`..._ligand_start_conf.sdf`) draws C2 of the ring system as a saturated `[C@@H](N)N` stereocentre with tetrahedral geometry (N-C-N angle sum 330.5 degrees), while the crystal has that carbon planar (359.4 degrees), as an aromatic diaminopyrimidine carbon is. The supplied chemistry contradicts the crystal; a hydrogen rebuilt on a planar carbon lands in the ring plane, 1.19 A from N20. This is a fault in the input chemistry, not in Dock2MD. That the file is wrong at its source (rather than altered by a preparation step) was **not** checked against the original Astex files.
- `1XOQ_ROF`: the chemistry is sound; the crystal's cyclopropyl CH has exo C-C-C angles of 141.6 and 139.3 degrees (a cyclopropane has about 118), so no tetrahedral position remains for its hydrogen and the rebuilt one lands 1.20 A from C15. A distorted crystal geometry.

In both cases the guard did what it was built for. It refused hydrogens the comparison never uses: the verdict is a heavy-atom, symmetry-corrected RMSD that strips hydrogens (`symmetry_rmsd.py`).

### Decision

`CoordinateTransfer` takes `rebuild_hydrogens` (default `True`, behaviour unchanged for every other caller, including every docked pose). With `False` the unmapped hydrogens are left out of the result (atoms, bonds, counts and the RDKit molecule), and neither the rebuild nor the F-C1 guard runs; heavy atoms, and any hydrogen the structure itself carries, keep the observed coordinates. `validate-docking` builds the crystal reference this way. Consequences, all intended: (1) the `REF` ligand of `complex_all_poses.pdb` and the figure no longer contains invented hydrogens (an observed structure with none is shown with none); (2) `_heavy_atom_rmsd` pairs the heavy atoms of the two ligands in reference order, since their atom lists now differ in length by design (the equal-count check moved to heavy atoms); (3) a refusal of the crystal transfer for any other reason (declared stereochemistry contradicted, an unmapped atom) still happens before docking, and its message says it concerns the crystal ligand and that nothing was docked.

**Rejected:** skipping the guard but keeping the rebuilt hydrogens (the `REF` ligand would carry a hydrogen 1.19 A from a nitrogen); rebuilding the hydrogens by force-field optimisation as `run` does for poses (still invents atoms for an observed structure, and the optimiser's result depends on a chemistry the first case shows can be wrong); keeping the refusal and only rewording it (done in #589; it leaves two systems unvalidated for a reason that does not affect the verdict).

### Evidence

`tests/unit/test_coordinate_transfer_without_hydrogen_rebuild.py` (6 tests), the updated crystal-refusal test and two heavy-atom RMSD tests in `tests/unit/test_redocking_validation.py`; 228 tests of the transfer and validation files pass on this tree. An independent review of the diff found two real defects, both fixed here: the trimmed RDKit molecule had uninitialised ring information, and a parent atom flagged `NoImplicit` became a radical when its hydrogen was dropped (it now carries the count as an explicit hydrogen); and the index-paired RMSD now refuses a pairing of unlike elements. On `1TOW_CRZ` (worked before) the new reference and the old one have symmetry RMSD 0.0 and the heavy atoms equal the crystal's exactly; on the two refused systems the transfer now succeeds with exact crystal coordinates. A real Vina run (seed 101, exhaustiveness 8, 9 modes), a verification run and not a pre-registered study: `1XOQ_ROF` PASS (top-scored pose 0.75 A); `1S3V_TQD` ranking failure (top-scored pose 6.42 A, best pose 0.36 A: sampling succeeded, ranking did not). Each verdict was read from the system's own log (a first attribution by output position was wrong and was corrected).

### What changes for a user

Two systems that were refused now return a verdict, and every `validate-docking` run writes a heavy-atom `REF` ligand where it used to write one with rebuilt hydrogens (RMSD verdicts are unchanged: hydrogens were never in them). **The `1S3V_TQD` result (a ranking failure) is a verdict on chemistry the crystal contradicts**, so read it with that in mind; Dock2MD no longer says so for a crystal reference, and `run` never did. EV-BENCH-300's coverage (66 of 85 ran) was measured before this and was not re-measured; with these two it would be 68, to be confirmed by a re-run, and the other systems' crystal ligands were not checked for the same causes.

### Not done

No geometric check that a declared sp3 centre is planar in the crystal (it would have caught `1S3V_TQD`; a new refusal criterion needs its own evidence); no report to the source of the Astex-derived input files; no re-run of EV-BENCH-300. Related: #582, #587, #589, DD-375, DD-444, EV-BENCH-300.

## DD-491 — [IMPLEMENTED] The run manifest records the residues Meeko built a template for, with the hash of the receptor it produced

**Date:** 2026-11-14
**Status:** **Implemented** on a pull request. Record-only; it changes no pose, score, outcome or resume decision.

### Finding

Issue #591. For a residue it has no stored template for (a cofactor, an additive), Meeko 0.7.1 downloads the chemical definition from rcsb.org at run time (`meeko/chemtempgen.py`, `fetch_from_pdb`) and does not keep it, so a run's receptor preparation depends on a remote file and on connectivity that the manifest did not record. The message for a failed download was fixed in #592. All 19 local runs of FAD receptors gave one md5, so no instability is known; the record exists so a difference would be visible.

### Decision

`_meeko_prepare_receptor_pdbqt` reports, through an optional `info` dict, the residue names in Meeko's "not in residue_templates" warning. The vina, smina and gnina runners then add to `run_stage.receptor_preparation` (the field the altloc record, DD-463, already uses) `meeko_templates: {residues_built_from_rcsb: [...], prepared_receptor_sha256: ...}`, the SHA-256 being that of the receptor PDBQT Meeko produced. **Nothing is added for a receptor whose residues Meeko already knows**, so those manifests are byte-for-byte unchanged. The key is not part of the resume fingerprint (infrastructure stays frozen); a run recorded before it existed still resumes.

**Rejected here:** exposing Meeko's `--cache_templates` / `--add_templates` in the workflow file (a new public key with no researcher asking to choose it; the refusal message names both options for anyone preparing a receptor by hand); hashing the downloaded definition itself (Meeko does not expose it; the prepared receptor is what matters downstream and is what is hashed); putting the hash into the resume fingerprint (frozen infrastructure; needs evidence it is wanted).

### Evidence

`tests/unit/test_receptor_template_record.py` (5 tests) and the updated rigid-preparation test in `tests/unit/test_flexible_receptor_prep.py`. Real receptors through `VinaRunner.prepare_receptor`: `1HQ2_PH2` records `["ACT", "APC"]`, `1IG3_VIB` records `["SO4"]`, each with a hash, and `1TOW_CRZ` records nothing. `1SG0_STL` (FAD), `1HVY_D16` (BME, CME) and `1GPK_HUP` were refused by Meeko in this check, as in the earlier studies, so the record was not exercised on a FAD receptor.

### Not done

The autodock4 and rDock receptor paths and the flexible-residue path do not write the record (the altloc record is also absent there). A manifest reader that wants the residues of a failed run has nothing: the record is written on success only. Related: #591, #592, DD-463, DD-489.

## DD-492 — [IMPLEMENTED] A resume refuses a checkpoint file whose last line is truncated or unterminated, instead of discarding the row and appending after the fragment

**Date:** 2026-11-17
**Status:** **Implemented** (PR #595). Supersedes DD-058E decision 4 ("discard only the malformed trailing row, never refuse the whole resume"). `resume.py`, `interaction_dataset.py` and `validation.py` (docstring only) change; no frozen area (protocol v1, `execution_policy.py`, `simulation_engine.py`, `md_resume.py`) is touched.

### Finding

DD-058E decision 4 let `read_completed_candidates` and `read_ranking_state` skip a malformed last row or line. The skipped bytes stayed in the file, and `InteractionDatasetWriter(resume=True)` and `RankingStateWriter(resume=True)` then appended after them. Measured with the real writers and readers on tree `4960afa6` (a `git archive` export of that commit, with the imported source path printed by the probe):

- A complete last summary row that lost only its `\r\n`: `read_completed_candidates` returned `[0, 1]`; the resumed writer produced one physical line `C1,1,,explicit_ligand,ok,...,1,,,,,,,,,C2,1,,explicit_ligand,ok,...`; the next read returned `[0]`. Compounds 1 and 2 were both lost.
- A summary row cut mid-field: the read returned `[0]` and the append produced `C1,1,,explicC1,1,,explicit_ligand,...`.
- `ranking_state.jsonl` with its last line complete but unterminated, and with its last line cut mid-JSON: `RankingStateWriter(resume=True).append(...)` glued the new line on, and `read_ranking_state` then returned `[0]`.
- End to end with real Vina and PLIP: a two-compound `run --config` killed (SIGKILL by PID) after compound 0, its summary row then cut after `phenol,1,,expl`, resumed with `run --config`: exit 0, `--resume: 0 compound(s) already complete, skipped; 2 remaining`, and the summary held the physical line `phenol,1,,explphenol,1,,explicit_ligand,ok,5,,,,reference_chemistry,7,0,` (a glued row) with no message of any kind.

### Decision

`resume.require_intact_trailing_newline(path, label)` raises `WriterError` when an existing, non-empty file's last byte is not `\n` (a stray `\r` included), naming the path and its size in bytes and giving the fix `resume: 'never'` (plus `--overwrite`) or a new output directory. It is called by `read_completed_candidates` and `read_ranking_state`, and nothing is modified. `read_completed_candidates` now reads through `read_intact_csv_rows`, which also refuses a quoted field left open at end of file (`csv` `strict=True`: a cut inside a multi-line `message`) and ANY malformed row, the last included; a malformed row that is not the last keeps its earlier message. `read_ranking_state` refuses a malformed last line the same way and returns `{}` for a zero-byte file. `RankingStateWriter(resume=True)` validates the file with `read_ranking_state` before it is opened for append. `InteractionDatasetWriter._open_for_resume` runs `read_intact_csv_rows(..., keep=False)` (streamed, nothing held) on `interactions.csv`, the summary and the coordinates file before opening any of them, and `_refuse_rows_without_summary` now also checks the coordinates file for identifiers with no summary row. `docs/USAGE.md` states the new behaviour.

**Rejected:** repairing in place (truncating to the last newline, or adding the missing one): it edits a researcher's output and cannot tell a finished row from a cut one, because a cut inside the value of the last column leaves a row of the right shape; keeping the discard and refusing only a missing newline (a short row that ends in `\n` is the same hazard); a `--repair` option (nobody asked to choose it); fsync after every row (a performance cost for a different failure, and a power loss would still cut a row, which is now refused instead of absorbed).

### Evidence

`tests/unit/test_dd492_resume_tail_integrity.py` (22 tests): the helper on missing, empty, terminated and unterminated files; a complete last row without its newline; a mid-field cut in each of the three CSVs; a short but newline-terminated trailing row; a cut inside a quoted multi-line `message` (the file ends in `\n`, only the open quote gives it away); a stray `\r`; an orphan row in the coordinates file alone; a damaged `ranking_state.jsonl` refused before `Path.open` is called in append mode; zero-byte and header-only files resuming cleanly; two `RunEngine` runs refused with every checkpoint byte unchanged. `tests/unit/test_resume.py`: the two tests that pinned the discard now pin the refusal (renamed). The real-tool end-to-end above, on the worktree: exit 1, `resume: 'out/interactions.summary.csv' (summary, 290 bytes) does not end with a newline`, and `sha256sum -c` over every file of the output directory unchanged. The same library probe on the worktree refuses all of P1a-P1d with the bytes unchanged.

Full fast suite on this tree (`pytest -m "not slow" -n 4`, `PYTHONPATH` set to this worktree's `src`, base `4960afa6` plus these changes): 7601 passed, 27 skipped, exit 0, 250 s. The slow tier was not run.

### What changes for a user

A run killed mid-write (not merely between compounds) cannot be resumed in place any more: the message names the file and size, and the fix is a fresh run or a new directory. A run killed between compounds resumes as before. The coordinates file's orphan check is new. `md_ledger.py` has a reader that mirrors the old behaviour; the MD subsystem is out of scope here and was not changed.

### Not done

No in-place repair and no checksum of finished rows. The pre-existing DD-414 / DD-435 checks are unchanged. Related: DD-058E, DD-414, DD-435, DD-481.

## DD-493 — [IMPLEMENTED] `--overwrite` removes the replaced run's completion artifacts when it starts, so an interrupted overwrite run is a checkpoint and not "a completed run"

**Date:** 2026-11-17
**Status:** **Implemented** (PR #595). `run_engine/coordinator.py` and `docs/USAGE.md` change. `RunProvenance.write` and `_prior_run_completed` are unchanged.

### Finding

`--overwrite` rewrote the CSVs and `run_provenance.json` (whose `completed_at` is absent while a run is in flight) and left the previous run's `run_manifest.json`, `PROVENANCE.md`, `CITATION.txt` and `final_ranking.csv`. `_prior_run_completed` still honours a manifest as completion evidence (DD-135, kept for runs finished by older versions), so a second run that was interrupted looked finished. Real Vina on tree `4960afa6`: Run A (`run --config`, one compound, ranking on) completed with all four files and `completed_at`; Run B (`--overwrite`, a different two-compound library) was SIGKILLed after its compound 0. State after the kill: `completed_at` absent, Run A's `run_manifest.json` byte-identical (same SHA-256), Run A's `PROVENANCE.md`, `CITATION.txt` and `final_ranking.csv` (naming Run A's compound) beside Run B's half-written CSVs. `RunEngine(...)._prior_run_completed(...)` returned `True`, `classify_checkpoint` returned `complete`, and `run --config` with `resume: auto` exited 1: "Refusing to run: the run that wrote these outputs finished successfully -- a completed run is not a checkpoint." Run B's own checkpoint could not be resumed.

### Decision

On a fresh `--overwrite` start (`overwrite and not is_resuming`), next to the existing `_clear_owned_retention_trees` (DD-255) and after `check_manifest_ownership` has passed, `RunEngine._clear_prior_completion_artifacts` removes: the manifest FIRST (the legacy completion marker, so a failure part-way leaves the run looking unfinished, never finished), then `PROVENANCE.md` and `CITATION.txt` beside it, only when the manifest is this run's own (`owner` equals this run's CSV, or none recorded) or `--overwrite-manifest` was given; `final_ranking.csv` when the workflow names one; and `ranking_state.jsonl`, so an earlier interrupted run's ranking state cannot enter a fresh run or confuse a later resume. `run_provenance.json` is not touched (it is rewritten a few lines later). `docs/USAGE.md` now says completion is recorded in `run_provenance.json` (`completed_at`) with the manifest honoured for older runs, and lists what `--overwrite` removes.

**Rejected:** writing `completed_at: null` or changing `RunProvenance.write` (the pre-DD-135 fixture in `test_invocation_independence.py:179-205` pins that a run in flight carries no key); making `_prior_run_completed` ignore manifests (would make every run finished before DD-135 resumable, the upgrade case the clause exists for; that file is resume machinery under the infrastructure freeze); deleting only the manifest (the leftover `PROVENANCE.md` and `final_ranking.csv` would still describe a run that no longer matches the CSVs).

### Evidence

`tests/unit/test_dd493_overwrite_clears_completion_artifacts.py` (5 tests): Run A completes, Run B (`overwrite=True`) dies on its second compound, the four artifacts are gone, `_prior_run_completed` is `False`, `classify_checkpoint` says `resumable`, and Run C (`resume: auto`) finishes it with `resume_used` and `resumed_compound_count == 1`; a manifest owned by another run with `overwrite=True, overwrite_manifest=False` refuses with every file untouched; `overwrite_manifest=True` replaces it; a stale `ranking_state.jsonl` is removed; a run refused for existing outputs deletes nothing. With the new method replaced by a no-op the first and fourth fail (mutation check). `tests/unit/test_invocation_independence.py` passes unchanged. Real Vina on the worktree, same sequence: after the kill `run_manifest.json`, `PROVENANCE.md`, `CITATION.txt` and `final_ranking.csv` are gone, `_prior_run_completed -> False`, `classify_checkpoint -> ('resumable', '')`, Run C (`resume: auto`) exits 0 and writes both compounds, `resume_used: true`, `resumed_compound_count: 1`, a fresh `completed_at` and a manifest that differs from Run A's.

Full fast suite on this tree (`pytest -m "not slow" -n 4`, `PYTHONPATH` set to this worktree's `src`, base `4960afa6` plus these changes): 7601 passed, 27 skipped, exit 0, 250 s. The slow tier was not run.

### Not done

An unreadable manifest with an unknown owner is not removed (the ownership preflight already refuses it without `--overwrite-manifest`). A directory already left in the broken state by `--overwrite` on an earlier build (before `run_manifest.json` was removed at start) still carries that earlier run's manifest next to an uncompleted `run_provenance.json` and needs `--overwrite` once to clear. Related: DD-135, DD-255, #179.

## DD-494 — [IMPLEMENTED] A `dock` run is recorded as a docking-only run (manifest and PROVENANCE.md), and `dock` and `run` refuse to resume each other's checkpoints

**Date:** 2026-11-17
**Status:** **Implemented** (PR #595). `resume.py`, `run_manifest.py`, `run_engine/coordinator.py`, `publication_provenance.py` and `workflow_config/loader.py` change. The manifest gains one optional field, `run_stage.dock_only`, written only for `dock`; a manifest written by any earlier version, and every full run since, is unchanged.

### Finding

Real Vina on tree `4960afa6`. (1) `dock` (flags-only) wrote a `PROVENANCE.md` whose Methods summary said the compounds were "reconstructed into MD-ready protein-ligand complexes with Dock2MD 0.5.0, and analyzed for protein-ligand interactions with PLIP", whose Run section said "Complexes reconstructed successfully: 0", and whose own Environment section listed RDKit and Meeko and no PLIP; its `run_manifest.json` said `"command": "run"` and `effective_configuration.interactions_enabled: true`. `dock --config` wrote the same `"command": "run"` and `interactions_enabled: true`, because the loader records the YAML's `interactions.enabled` and `dock` leaves it at its default. (2) A `dock --config` run of two compounds, interrupted after compound 0 and resumed with `run --config` against the same files, exited 0 and left `docked` (compound 0) and `ok` (compound 1) rows in one summary under one manifest: the resume fingerprint did not say which command wrote it. (3) `PROVENANCE.md` carried neither the engine seed nor the exhaustiveness, `poses_per_compound`, or whether the run was resumed, though the manifest held them.

### Decision

The resume fingerprint (`_snapshot_effective_config`) records `dock_only`. A fingerprint written before this field is compared without it, so a legacy same-mode checkpoint still resumes, and `refuse_mixed_dock_only_summary` judges such a checkpoint by the statuses already in its summary (`docked` rows refused by `run`, `ok`/`zero_interactions` rows refused by `dock`), called after `refuse_changed_library`; both refusals name the other command in their fix. The manifest records `command: "dock"` for a dock-only run, `run_stage.dock_only: true`, and `effective_configuration.interactions_enabled: false` on both entry points (the flags-only path in the coordinator, and the loader for `dock --config`, which this entry adds: the brief for this change named only the coordinator). `PROVENANCE.md` treats a run as docking-only when any of `run_stage.dock_only`, `command == "dock"` or `interactions_enabled is False` holds, so a manifest from an older version or from `interactions.enabled: false` is read correctly: it states the docking-only Methods sentence (no reconstruction, no PLIP), omits "Complexes reconstructed successfully" and "Poses analyzed per compound", and gains `Docking random seed`, `Docking exhaustiveness` (from `execution_parameters`, falling back to `effective_configuration.runner_kwargs`), `Poses analyzed per compound` (full runs only) and, for a resumed run, "Resumed run: yes (N compound(s) completed by an earlier invocation)" in Run and a sentence in the Methods summary. The full-run sentence is byte-identical to before.

**Rejected:** a separate manifest schema for `dock` (one optional field is enough, and `RunManifest.from_dict` builds `RunStageDetail` field by field); making `dock_only` a refusal only through the statuses (a checkpoint with no completed row would still be resumable across modes, and the mismatch would surface as a confusing library or ranking error later); adding `dock_only` to the fingerprint with no legacy path (every in-flight checkpoint written by a released version would be refused on upgrade).

### Evidence

`tests/unit/test_dd494_dock_only_provenance_and_resume.py` (37 tests): the three dock-only signals each produce no reconstruction or PLIP claim; the full-run text keeps both claims and the "Poses analyzed per compound: 3" line; an older manifest with none of the signals reads as a full run; the resume disclosure appears in Run and Methods summary; seed and exhaustiveness come from either source; `run_stage.dock_only` is absent for a full run and present, and round-trips, for `dock`; a flags-only `dock` run through `RunEngine` writes `command: "dock"`; `dock --config` records `interactions_enabled: false` and `run --config` still `true`; `check_compatible` refuses the other mode both ways, accepts the same mode, accepts a legacy fingerprint in the same mode and still names another mismatch; `refuse_mixed_dock_only_summary` over every status; `RunEngine` refuses a dock checkpoint under `run` (by fingerprint and, with the field stripped, by statuses) and a `run` checkpoint under `dock`, and a legacy dock checkpoint still resumes under `dock` with the disclosure in its provenance. Real Vina on the worktree: the same flags-only `dock` command writes `"command": "dock"`, `"dock_only": true`, `"interactions_enabled": false`, and a `PROVENANCE.md` with zero occurrences of "reconstructed into MD-ready", "PLIP" and "Complexes reconstructed successfully"; the interrupted `dock --config` checkpoint resumed by `run --config` exits 1 ("mismatched field(s): ['dock_only']") with the four checkpoint files unchanged by `sha256sum -c`; with `dock_only` stripped from the fingerprint it exits 1 on the `docked` status with the same files unchanged; `dock --config` then resumes it (exit 0, `resume_used: true`, `resumed_compound_count: 1`) and its `PROVENANCE.md` reads "Resumed run: yes (1 compound(s) completed by an earlier invocation)", "Docking random seed: 7", "Docking exhaustiveness: 1", and the resume sentence in the Methods summary.

Full fast suite on this tree (`pytest -m "not slow" -n 4`, `PYTHONPATH` set to this worktree's `src`, base `4960afa6` plus these changes): 7601 passed, 27 skipped, exit 0, 250 s. The slow tier was not run.

### What changes for a user

A `dock` manifest now says `dock` where it said `run`, so any tool that filters on `command == "run"` no longer sees a `dock` run. A `dock` manifest read by an older Dock2MD fails to load (its `RunStageDetail` has no `dock_only` field). A `dock` checkpoint cannot be continued with `run` (and the reverse): the message names the command to use, or a fresh run. `Docking score threshold: inf` still appears for a `dock --config` run whose YAML sets no score gate; that is the permissive default shown as it is, and was not changed.

### Not done

The MD workflow's provenance is untouched. The `interactions.enabled: false` route through `run` is covered by the same signals but was not run with real tools. Related: DD-058E, DD-135, DD-269, DD-468, DD-481.


## DD-495 — [IMPLEMENTED] Tripos MOL2 parsing normalizes substructure residues to `LIG`, preserves `@<TRIPOS>UNITY_ATOM_ATTR` formal charges and SYBYL `O.co2` resonance, aligns `load_reference_chemistry`, and guards degenerate 3D coordinates

**Date:** 2026-11-18
**Status:** **Implemented** (`fix/issues-596-599-600-602`, commits `5f84f571`, `334f221b`). `parser.py`, `rdkit_utils.py`, `ligand_chemistry_restoration.py`, `chemistry.py` (`DD-479` MOL2 reference stereo path and `verify_declared_stereochemistry`), and `tests/unit/test_dd495_mol2_chemistry_and_residue_normalization.py` change. Fixes GitHub issues #599 and #600 surfaced by `EV-BENCH-308`.

### Finding

Live evaluation of Open Babel `3.1.0`-exported `.mol2` references across the 138-entry Validation F Discrepancy Registry (`EV-BENCH-308`, `6d2b94f2`) exposed three defects in Dock2MD's MOL2 handling:
1. `#599`: `_parse_mol2` copied each atom's raw Tripos substructure name into `Atom.residue_name`, leaving `UNL`/`<1>`/`UNK`/`ALA`/`TRP` or splitting a multi-substructure ligand (`7YKV_IXK`, `8QPL_F42`, `8V2K_PLI`, `9FPP_F42`, `9KN2_RDF`, `8RPL_6R9`, `8XJQ_PPS`, etc.) across multiple PDB residue keys. Every built complex failed unamended `run_t4` (`resname="LIG"`) with `route_error` (`106/106`), and multi-substructure builds broke single-ligand residue identity (`5/106` split keys).
2. `#600`: `_parse_mol2` hardcoded `Atom.charge = 0.0` / `formal_charge = 0` and ignored `@<TRIPOS>UNITY_ATOM_ATTR`, while `load_reference_chemistry` called `Chem.MolFromMol2File(..., removeHs=False)` directly — which drops `UNITY_ATOM_ATTR` formal charges (silently neutralizing `IPD`, `PIS`, `POP`, `XP4`, etc.) and fails sanitization on `O.co2` aromatic carboxylates (`ar` bonds) and pyridinium `N.ar` without `UNITY_ATOM_ATTR`, causing `14` converter-valid `.mol2` references (`3` genuine stereo conflicts) to bail out as `FileParsingError` (`118/132` converter-valid parity, `9/12` `DD-479` stereo-gate refusals) instead of reaching `CoordinateTransfer` / `DD-479`.
3. Crash hygiene discovered in live registry runs (`5f84f571` and `334f221b`): Tripos dummy atoms (`Du` / `*` in `A1IVH`, `MNH`, `RZO`, `YWI`) caused an uncaught `RuntimeError` inside `RDKitTopologyExtractor.to_rdkit` (fixed in `5f84f571`), and all-zero-coordinate `.mol2` references containing a 3-connected potential stereocentre (`XR3_ideal.mol2`) caused `Chem.AssignStereochemistryFrom3D` to raise an uncaught `RuntimeError: Cannot normalize a zero length vector` (discovered on `5f84f571`, fixed in `334f221b`).

### Decision

1. **Single-residue normalization (`parser.py`):** `_parse_mol2` stops before a second `@<TRIPOS>MOLECULE` block and normalizes all ligand atoms to `residue_name="LIG"`, `residue_index=1`, `chain_id="L"` — matching `_parse_sdf` and `_parse_pdb` ligand conventions (#599).
2. **Formal charges and SYBYL bond resolution (`parser.py`):** `_parse_mol2_unity_charge` parses `@<TRIPOS>UNITY_ATOM_ATTR` integer `charge` attributes, and `_resolve_mol2_charges_and_bonds` assigns `+1` on any `n.4` atom without a `UNITY_ATOM_ATTR` charge while raising `FileParsingError` if explicit hydrogens are present and degree `!= 4` (preserving `F-23` under-coordinated `N.4` radical refusals!), plus localizes `O.co2` `ar` resonance bond pairs on non-N centers (`C=O` + `C-O[-]`), populating `Atom.charge` and `Ligand.formal_charge` while keeping `rdkit_mol=None` (`test_dd479_mol2_reference_stereo.py` invariant).
3. **Aligned reference reader (`ligand_chemistry_restoration.py`):** `_read_mol2_reference` delegates to `LigandParser().parse` + `RDKitTopologyExtractor.to_rdkit` whenever `@<TRIPOS>UNITY_ATOM_ATTR` is declared or `Chem.MolFromMol2File` returns `None`, tagging `_TriposAtomName` so `F-23` error messages keep atom labels, while keeping `Chem.MolFromMol2File` when `UNITY_ATOM_ATTR` is absent and RDKit succeeds so existing `F-23` `N.4` diagnostics are unchanged.
4. **Typed refusals on unconstructable/degenerate inputs (`rdkit_utils.py` in `5f84f571`; `chemistry.py` and `ligand_chemistry_restoration.py` in `334f221b`):** `RDKitTopologyExtractor.to_rdkit` catches `Exception` during atom/bond construction (such as `Du` dummy element `*`) and raises `FileParsingError`; `chemistry.py` wraps both `Chem.AssignStereochemistryFrom3D` calls (`CoordinateTransfer.transfer` and `verify_declared_stereochemistry`) in `_assign_3d_stereo_or_raise` raising `CoordinateTransferError`; `_read_mol2_reference` skips `Chem.AssignStereochemistryFrom3D` unless `any(abs(conformer.GetAtomPosition(i).z) > 1e-6 for i in range(mol.GetNumAtoms()))` (so flat/all-`z=0` `.mol2` inputs reach `_refuse_flat_reference` `LigandDetectionError`) and catches `RuntimeError -> return None` for non-flat degenerate geometries.

**Rejected:** normalizing charges by mutating raw MOL2 text with string hacks or disabling `F-23` radical refusal (would break `test_f23` or mis-parse `UNITY_ATOM_ATTR`); returning `None` for all-zero-z `.mol2` in `_read_mol2_reference` instead of letting `_refuse_flat_reference` explain the 2D/flat coordinate failure.

### Evidence

- Prototype pre-check against all `101` converter-valid unique CCD `.mol2` files (`release_050_validations_2026-11-18`): `101/101` exact formal charge, standard InChI, and `0` implicit H match against CCD `.sdf`.
- `tests/unit/test_dd495_mol2_chemistry_and_residue_normalization.py` (`7/7`), plus `test_dd479`, `test_f23`, `test_dd171` (`42/42 passed in 0.95s`); full fast suite on `334f221b` (`7692 passed, 29 skipped, 0 failed` in `245.09 s`).
- Live `EV-BENCH-311` (`N1` on `334f221b`, `138` registry entries): `0/138` crashes (`mol2_crashed_count = 0`), `12/12` genuine stereo conflicts refused by `DD-479` stereo gate (`0/12` silent completions, 95% CI `0.7354–1.0`, Endpoint 2 met), `132/132` (`114` completed + `18` refused) exact converter-valid `.mol2` vs `.sdf` parity, `0` route errors on unamended `run_t4`, `0` multi-residue complexes (`114/114` PB/OpenBabel agreement on converter-valid builds), `5/5` single `('LIG', 'L', '1')` & no-hetatm `detect-ligand` checks, and `6/6` `UNITY_ATOM_ATTR` `reconstruct-ligand` checks (`4/4` exact charge/InChI completions, `2/2` `ChiralInversionError` refusals).

### Not done

Tripos `Du` (`*`) dummy atoms remain refused (`MissingHeavyAtomError` in `build`, `LigandDetectionError` in `load_reference_chemistry`/`reconstruct-ligand`, and `FileParsingError` in direct `RDKitTopologyExtractor.to_rdkit`); MOL2 references exported by non-Open Babel tools remain outside this empirical cohort. Related: DD-171, DD-242, DD-257, DD-479, `EV-BENCH-308`, `EV-BENCH-311`.


## DD-496 — [IMPLEMENTED] Provenance distinguishes ACPYPE (`2023.10.27`) from AmberTools (`24.8`) across `run_manifest.json`, `CITATION.txt`, `PROVENANCE.md`, and Methods prose

**Date:** 2026-11-18
**Status:** **Implemented** (`fix/issues-596-599-600-602`, commit `5f84f571`). `acpype_backend.py`, `publication_provenance.py`, `tests/unit/test_dd496_acpype_ambertools_provenance.py`, and `tests/integration/test_acpype_backend.py` change. Frozen `simulation_engine.py` and `run_manifest.py` schemas are untouched. Fixes GitHub issue #602 surfaced by `EV-BENCH-310` `T3`.

### Finding

During `EV-BENCH-310` (`T3` worked example on `6cb2aa63`, inside the activated `dock2md` conda environment with `acpype 2023.10.27` and `ambertools 24.8`), `ACPYPEBackend.check_environment()` probed AmberTools (`sqm`/`antechamber`) via `_probe_ambertools_version()` -> `"24.8"` alongside `acpype --version` -> `"2023.10.27"`, and discarded `acpype_version`, setting `backend_tool_version = ambertools_version` (`"24.8"`). `publication_provenance.py` then emitted `"ACPYPE -- 24.8"` into `CITATION.txt` and `"acpype_gaff2 (tool version 24.8)"` into `PROVENANCE.md` and Methods text, misattributing AmberTools's version to ACPYPE (`#602`).

### Decision

Keep the `run_manifest.json` field `ligand_parameterization.backend_tool_version` string-typed (zero schema break) formatted by `acpype_backend._format_acpype_tool_version(acpype_version, ambertools_version)`:
- `"<acpype_ver> (AmberTools <ambertools_ver>)"` when both are known (`"2023.10.27 (AmberTools 24.8)"`);
- fallback to the known version (`"2023.10.27"` or `"AmberTools 24.8"`) when only one is available.

Update `publication_provenance._split_acpype_tool_version` and shared `_ligand_parameterization_citation_entries` (used by `write_citation_file` and `format_dependency_summary_lines`) so whenever `backend_identity` starts with `"acpype"` and `ambertools_version` is present, `CITATION.txt` and dependency summaries emit separate entries for `ACPYPE` (with its own version `2023.10.27` and `https://github.com/alanwilter/acpype`) AND `AmberTools` (with `24.8` and `AMBERTOOLS_HOMEPAGE = "https://ambermd.org/AmberTools.php"`). `_md_methods_sentence` and `_md_methods_paragraph` emit `acpype_gaff2 v2023.10.27 (AmberTools 24.8)` without double-prefixing `v`.

**Rejected:** changing `run_manifest.py` fields (unnecessary schema churn and risks breaking consumers); hardcoding AmberTools at import time instead of recording actual per-run versions from `acpype_backend.py`.

### Evidence

- `tests/unit/test_dd496_acpype_ambertools_provenance.py` (`4/4`): verifies composite formatting/splitting, separate `ACPYPE -- 2023.10.27` and `AmberTools -- 24.8` in `CITATION.txt` and dependency summary lines, Methods sentence/paragraph without `"v..."` duplication, and fallback behavior when only one version is available.
- `tests/integration/test_acpype_backend.py::test_real_acpype_version_captured_in_diagnostics` (`PASSED`, real `acpype 2023.10.27` + `AmberTools 24.8`).
- Live `EV-BENCH-311` `T3` worked example (`examples/protein-ligand-basic/amber/project.yaml --threads 8` on `334f221b`, `1182.8 s` / `19m43s`): `CITATION.txt` emits `ACPYPE -- 2023.10.27` and `AmberTools -- 24.8` with zero `"ACPYPE -- 24.8"` and zero `"Meeko"`; `run_manifest.json` records `"2023.10.27 (AmberTools 24.8)"`; `PROVENANCE.md` reports `acpype_gaff2 (tool version 2023.10.27 (AmberTools 24.8))` and Methods `"acpype_gaff2 v2023.10.27 (AmberTools 24.8)"`.

### Not done

Pre-DD-496 legacy manifests storing a bare unprefixed single token (such as `"24.8"`) still map that single token to the `ACPYPE` slot in `_split_acpype_tool_version` because legacy values lack a prefix distinguishing ACPYPE from AmberTools (`"AmberTools <ver>"` is emitted by `_format_acpype_tool_version` when ACPYPE itself is absent), and `_split_acpype_tool_version` regex groups assume trimmed probe outputs (`[\d.]+` / conda JSON). OpenMM / CGenFF / OpenFF version formatting left unchanged (single-tool backends). Related: DD-098, DD-172, `EV-BENCH-310`, `EV-BENCH-311`.


## DD-497 — [IMPLEMENTED] Bounded in-flight worker queue and clean descendant termination on `SIGINT`/abnormal exit in `RunEngine`

**Date:** 2026-11-18
**Status:** **Implemented** (`fix/issues-596-599-600-602`, commit `5f84f571`; stacked unmerged PR awaiting owner sign-off because `run_engine/coordinator.py` belongs to the frozen coordinator/resume surface in `GEMINI.md` §5, opened here under the user's explicit authorization to resolve open GitHub issue #596 alongside PR #595's prior DD-492..494 coordinator edits). `run_engine/coordinator.py` and `tests/unit/test_dd497_parallel_sigint_bounded_queue.py` change; `md_resume.py`, `simulation_engine.py`, `execution_policy.py`, and `run_engine/termination.py` are untouched. Fixes GitHub issue #596.

### Finding

`_run_candidates_parallel` in `run_engine/coordinator.py` submitted all remaining compound chunks to `ProcessPoolExecutor` upfront and iterated `as_completed(futures)` inside a plain `with ProcessPoolExecutor(...) as executor:` block. When `Ctrl-C`/`SIGINT` (or `KeyboardInterrupt`) arrived during a multi-worker docking/analysis run:
1. Exiting the `with` block called `executor.shutdown(wait=True, cancel_futures=False)` by default, blocking until all already-queued future chunks ran to completion — e.g. hanging `> 90 s` on a 24-ligand `workers=4` Vina run (`EV-BENCH-311` pre-fix `fdd4786c`), leaving `8` surviving descendant PIDs until external `SIGKILL`, and failing to emit `DOCK2MD_OUTCOME: interrupted` / `exit 130`.
2. Even with `max_workers` caps, queuing all N chunks upfront bypassed backpressure once workers finished early on `BrokenProcessPool` or interrupt.

### Decision

Replace upfront submission in `_run_candidates_parallel` (`coordinator.py:1290-1400`) with a bounded sliding window (`max_in_flight = max(1, self.config.workers)`):
- Track `still_running = dict(to_submit)` (`order_position -> original_candidate_index`) across every unfinished candidate in the wave so `BrokenProcessPool` resubmits both in-flight and not-yet-submitted items (`unresolved`).
- Define `_fill_window()` to keep `len(futures) < max_in_flight` from `chunk_iter` (`_iter_chunks(to_submit, chunk_size)`), prime `_fill_window()`, and loop `while futures:` calling `wait(futures, return_when=FIRST_COMPLETED)`: on each completed future, remove completed items from `still_running`, store into `pending[order_position]`, advance sequential writer application (`_apply_result(writer, pending.pop(next_order_position))`), and refill via `_fill_window()` at the end of each `wait` batch.
- Replace the blocking `with ProcessPoolExecutor(...)` context manager with an explicit `try ... finally` keyed on `completed_normally`: on normal completion (`completed_normally = True`), call `executor.shutdown(wait=True)`; on any abnormal exit (`completed_normally = False`, including `KeyboardInterrupt` / `SIGINT` or unrecovered `BrokenProcessPool`), call `executor.shutdown(wait=False, cancel_futures=True)`, invoke `terminate_descendants(grace_seconds=2.0, keep=already_there)` from `run_engine/termination.py`, and follow with `executor.shutdown(wait=True)`.

**Rejected:** spawning per-chunk fresh `ProcessPoolExecutor` instances (throws away amortized worker startup/import cost); cancelling only without `terminate_descendants` (child `vina`/`smina`/`gnina`/`obabel` binaries keep running in worker process groups and keep pipes open so `shutdown(wait=True)` still hangs).

### Evidence

- `tests/unit/test_dd497_parallel_sigint_bounded_queue.py` (`2/2`): verifies (a) in-flight futures never exceed `workers`, and (b) interrupting a parallel fake-worker run with subprocess grandchildren returns quickly with `exit 130` (`DOCK2MD_OUTCOME: interrupted`) and leaves `0` surviving descendants, then resumes cleanly.
- Existing suites (`test_dd126_chunk_scheduling.py`, `test_dd394_sigterm_ends_the_run_engine_children.py`, `test_dd395_parallel_chunk_size.py`, `test_run_engine_broken_pool.py`) all pass within the full fast suite (`7692 passed, 29 skipped, 0 failed` in `245.09 s`).
- Live `EV-BENCH-311` (`SIGINT` probe on `1TOW_CRZ` `24` Astex ligands, `workers=4`, `seed=101`): pre-fix `fdd4786c` timed out at `90.0 s` with `8` surviving processes (`timed_out_waiting_for_exit = true`); post-fix `334f221b` returned `exit 130` (`DOCK2MD_OUTCOME: interrupted`) in `2.13 s` with `0` surviving descendants, preserved `2/2` completed checkpoint rows, and resumed cleanly in `206.62 s` to byte-identical CSVs/rankings/`24/24` pose MD5s (`bad=0/0/0/0` vs uninterrupted `W4_U1`).

### Not done

On CPython 3.12 (`concurrent/futures/process.py`), `executor.shutdown(wait=False, cancel_futures=True)` clears `_executor_manager_thread = None`, so the trailing `executor.shutdown(wait=True)` returns immediately rather than joining the manager thread (workers are already killed by `terminate_descendants`, and `_python_exit` cleans up at interpreter exit); initial `_fill_window()` sits outside the `BrokenProcessPool` `try` block, matching pre-existing `executor.submit` behavior. As documented in `DN-044` (`L50`, `L55`), in-flight chunks running at the instant of `SIGINT`/`SIGKILL` (bounded now to at most `workers` chunks instead of an unbounded queue) are discarded and re-executed on `--resume`; interrupted runs do not checkpoint partial sub-chunk state. Related: DD-126, DD-394, DD-395, DD-492, DD-493, DD-494, DN-044, `EV-BENCH-309`, `EV-BENCH-311`.


## DD-498 — [IMPLEMENTED] Non-covalent ligand-protein steric overlap gate (`steric_clash.policy`) in MD preparation and workflow execution

**Date:** 2026-11-20
**Status:** **Implemented** (`fix/pre-050-c2-c3-gaps`). Adds `src/dock2md/steric_clash.py`, `StericClashError(PreparationError)` in `src/dock2md/exceptions.py`, `steric_clash.policy` (`refuse` | `acknowledge`, default `refuse`) in `src/dock2md/md_workflow_config.py`, Stage 1 gating in `md_prepare_orchestrator.py` and `md_run_orchestrator.py`, and `tests/unit/test_dd498_steric_clash_gate.py`. Frozen `md_resume.py`, `mdp_generator.py`, `topology_merge.py`, and `simulation_engine.py` are untouched.

### Finding

`receptor_ligand_extraction._closest_covalent_contact` (`_COVALENT_CONTACT_FACTOR = 1.15`, DD-432) refuses heavy-atom ligand-protein contacts within covalent range during complex extraction, but severe non-covalent steric overlaps at `~2.0 A` (`~0.61–0.71 * sum(r_vdW)`) sit outside that covalent window and previously passed silently through `md prepare` and `md run` (`C2 X1`: 19/19 silent completions on `origin/main` `ebb6ff3e`). Empirical calibration across **652** evaluations over 5 cohorts (RDKit `GetRvdw`) established a clean separation gap `[0.7073, 0.7790]`:
- `C2 X1` steric-clash fixtures (`n = 26`): `26/26` `< 0.75` (`max vdw_ratio = 0.7073` on `1KZK_JE2` `O13--OD2` `2.1926 A`; `25/26 <= 0.6454`).
- `C2 CONTROL` (`n = 26`, subset of Astex): `0/26` `< 0.75` (`min = 0.7790` on `1V4S_MRK` `N23--OH` `2.4537 A`).
- Astex Diverse Set native crystal complexes (`n = 85`): `0/85` `< 0.75` (`min = 0.7790`).
- Validation corpus MD inputs (`VAL-002`..`VAL-015`, `n = 10`): `0/10` `< 0.75` (`min = 0.8314`).
- Reconstructed docked poses (`P1`+`P2` hand-over set, `n = 505` poses across 32 systems): `0/64` top-1 poses (`lig_1`) `< 0.75` (`min = 0.7791`); `2/505` (`0.40%`) secondary poses `< 0.75` (`O17--LEU725:CD1` `2.1864 A` / `0.6727`, `C27--GLU640:OE1` `2.3687 A` / `0.7288`).

### Decision

1. Lock `STERIC_CLASH_VDW_RATIO = 0.75` (`d < 0.75 * (r_vdW_lig + r_vdW_prot)`, matching PoseBusters' `redock.yml` `intermolecular_distance` `clash_cutoff: 0.75`) in `src/dock2md/steric_clash.py`.
2. Exclude the complex's ligand residue via `ligand_selector_matches` (`DD-132`) when `is_complex=True`, reduce protein `ATOM` altlocs via `reduce_protein_altlocs` (`DD-436`) to match `gmx pdb2gmx`, and evaluate heavy-atom pairs (`atomic_num > 1`, `ATOM` protein records).
3. Run `steric_clash.gate_steric_clash(...)` in Stage 1 of both `md_prepare_orchestrator.py` and `md_run_orchestrator.py` immediately after `_load_docked_mol` and before `Chem.AddHs`/parameterization, preserving `DD-432` covalent refusal precedence inside `_load_docked_mol` while failing fast on non-covalent clashes.
4. Expose `steric_clash: {policy: refuse | acknowledge}` (default `refuse`) in `md_workflow_config.py`. Under `refuse`, raise `StericClashError` naming the worst overlapping pair, distance, cutoff, and vdW ratio; under `acknowledge`, log a warning and (in `md_run_orchestrator.py`) record `steric_clash_policy` and `steric_clashes_acknowledged` in `structure_triage`.

**Rejected:** fixed Ångstrom cutoff (cannot account for smaller F/O vs larger S/Cl/C vdW radii); warn-only default (fails `X1` silently in automated workflows); checking in `ComplexValidator` alone (`md prepare`/`md run` complex mode never calls `BuildEngine`).

### Evidence

- Calibration run across all 5 cohorts (`n = 652` evaluations, archived in `Dock2MD-manuscript/positioning/mapping/results/a1_steric_calibration_2026-11-20.{py,json}`).
- `tests/unit/test_dd498_steric_clash_gate.py` (`11/11`) + `206` prior tests across MD config, orchestrator dispatch, provenance capture, heteroatom policy, and resume suites (full non-slow suite re-verified below).

### Not done

- Scans protein `ATOM` records only; retained `HETATM` cofactors or chain-linked modified residues (`MSE`, refused separately by `DD-471`) are outside this scan, and OpenMM `prepare_charmm` (`md_run_orchestrator.py`) has no `docked_mol` extraction stage and is ungated.
- Frozen `src/dock2md/md_resume.py` is left untouched per `GEMINI.md` §5 (`steric_clash_policy` is not added to `_snapshot_effective_config` unless the owner later authorizes a frozen-adjacent resume edit).
- Shipped MD YAML templates are left untouched (`policy: refuse` applies automatically by default). Related: DD-201, DD-210, DD-432, DD-436, DD-475.


## DD-499 — [IMPLEMENTED] Enrich `prepared.json` (`dd324-v2`) with Dock2MD version, ligand parameterizer/exporter versions, and input SHA-256 checksums

**Date:** 2026-11-20
**Status:** **Implemented** (`fix/pre-050-c2-c3-gaps`). Updates `src/dock2md/gromacs_backend.py`, `src/dock2md/md_prepare_orchestrator.py`, `tests/unit/test_dd324_gromacs_prepared_system_reuse.py`, and adds `tests/unit/test_dd499_prepared_json_provenance.py`. `run_manifest.json` semantics (`md prepare` never writes `run_manifest.json`) and frozen files are untouched.

### Finding

`GROMACSPreparationBackend._write_prepared_record` (`gromacs_backend.py`) wrote `prepared.json` (`_PREPARED_RECORD_SCHEMA = "dd324-v1"`) containing `gmx_version`, solvation settings, and output file checksums, while omitting plaintext `dock2md_version`, `python_version`, `created_at_utc`, ligand parameterization/exporter tool versions (`ACPYPE`, `AmberTools`, `force_field_version`, `charge_method`), and plaintext SHA-256 digests of the preparation inputs (despite already computing `__version__` and input digests internally inside `_input_fingerprint`). That left standalone `dock2md md prepare` workspaces missing self-describing provenance (limitation `L40` in C3).

### Decision

1. Bump `_PREPARED_RECORD_SCHEMA = "dd324-v2"` in `src/dock2md/gromacs_backend.py` to version the new `prepared.json` schema explicitly (noting `_preparation_source_digest()` already hashes `gromacs_backend.py` and `preparation_engine.py`, so prior workspaces would regenerate on source changes either way).
2. Add `dock2md_version`, `python_version`, `created_at_utc`, structured `ligand_parameterization` (safely extracted via `getattr` from `ligand_topology` and `native_parameters`: `backend_identity`, `backend_tool_version`, `force_field_family`, `force_field_version`, `charge_method`, `atom_typing_method`, `source`, `net_charge`, `exporter_identity`, `exporter_tool_identity`, `exporter_tool_version`, or `None` in apo mode), and `inputs` (`receptor_path`, `receptor_sha256`, and complex `ligand_itp_*`, optional `ligand_prm_*`, `ligand_coord_*` raw byte SHA-256s via `_file_digest_or_none`; `_input_fingerprint` still strips ACPYPE's creation date line via `_ligand_file_digest_or_none` so reuse survives deterministic re-parameterization) to `prepared.json`.
3. Thread optional `provenance_context` (excluded from `_input_fingerprint` so varying CLI path spellings never break `DD-324` reuse) into `GROMACSPreparationBackend.prepare` / `prepare_apo` when invoked from `md_prepare_orchestrator.run_md_prepare`, recording `source_inputs` SHA-256 checksums (`docked_complex`, `receptor`, `reference_ligand`) and `command_line` (`list(sys.argv)`), without changing `run_md_prepare(config)`'s public signature.

**Rejected:** Writing `run_manifest.json` inside `md prepare` (`run_manifest.json` is the batch/resume sentinel for completed simulations, `md_prepare_orchestrator.py` docstring); hashing `command_line` into `_input_fingerprint` (breaks valid prepared-system reuse across relative vs absolute CLI paths).

### Evidence

- `tests/unit/test_dd499_prepared_json_provenance.py` (`3`) + `tests/unit/test_dd324_gromacs_prepared_system_reuse.py` (`33`) + `tests/unit/test_md_prepare_orchestrator_dispatch.py` (`5`) + `tests/unit/test_cli_md_prepare_dispatch.py` (`4`) + `tests/unit/test_gromacs_backend.py` (`4`) + `tests/unit/test_gromacs_backend_residue_scope.py` (`5`): `54 passed in 0.79 s` (plus full non-slow suite re-run on final branch commit).

### Not done

- Full `conda`/`pip` environment freeze is not embedded in `prepared.json` (`L40` partial close: tool/runtime versions and input digests are recorded; full environment lockfiles stay external to per-run prep JSON).
- `OpenMMPreparationBackend` (`openmm_backend.py:1260`) is left unchanged; its `prepared.json` format remains unmodified for this checkpoint. Related: DD-324, DD-496.

---

## DD-500 — [IMPLEMENTED] Opt-in refusal policy for unspecified stereocentres and E/Z double bonds (`undefined_stereo: warn | refuse`)

**Date:** 2026-11-20
**Status:** Implemented (`fix/pre-050-c2-c3-gaps`; closes improvement item `A6` / limitation `L49` option)
**Lane:** Lane 3 (scientific preparation policy & config/resume schema)

### Finding

Under DD-480, any 2-D or SMILES input that leaves tetrahedral stereocentres or E/Z double bonds unspecified is embedded by ETKDG as one arbitrary stereoisomer with one warning per compound. Users running strict stereochemical workflows had no configuration switch to refuse unspecified-stereo inputs rather than docking an arbitrarily chosen isomer (limitation `L49`).

### Decision

1. Introduce `VALID_UNDEFINED_STEREO_POLICIES = ("warn", "refuse")` and `validate_undefined_stereo_policy()` in `src/dock2md/ligand_preparer.py`, defaulting everywhere to `"warn"` so existing DD-480 behavior and defaults remain completely unchanged.
2. Add `undefined_stereo: str = "warn"` to `LigandPreparer`, `RunConfig`, workflow YAML (`ligand_preparation.undefined_stereo`), CLI (`--undefined-stereo {warn,refuse}` on `run`/`dock` with CLI > YAML > default precedence via `_WORKFLOW_OVERRIDE_TABLE`), parallel worker initialization (`run_engine/coordinator.py`, `run_engine/workers.py`), and ChEMBL curation (`chembl_config.py` `structure.undefined_stereo`, `chembl_curation.py`, `chembl_provenance.py`).
3. When `undefined_stereo == "refuse"` and an input lacks valid 3-D coordinates (`not has_3d`) while leaving any potential tetrahedral stereocentre (CIP `?` or wavy `NoValue`) or E/Z double bond (`StereoSpecified.Unspecified` or MDL crossed `StereoSpecified.Unknown`) unspecified, `LigandPreparer.prepare()` refuses **before** `_embed_and_optimize()` with `LigandPreparationError` (`undefined_stereo_rejection = True`), reporting the exact counts and actionable `fix_suggestion`. Inputs that already carry valid 3-D coordinates (`has_3d == True`) or specify every stereocentre and E/Z bond pass unaffected. In `_parse_structure_block()`, `Chem.DetectBondStereochemistry()` + `Chem.AssignStereochemistry(cleanIt=True, force=True)` are restored after `SanitizeMol` (matching `MolFromMolBlock(sanitize=True)`), which also fixes a pre-existing `warn`-mode false positive on 2-D SDFs carrying specified E/Z geometry and tracks ChEMBL stereo refusals separately in `ChemblFunnelCounts.molecules_undefined_stereo_rejected` and `ChemblRetrievalProvenance`.
4. Record `undefined_stereo` in `run_manifest.build_effective_configuration()` and `resume._snapshot_effective_config()`. In `RunProvenance.check_compatible()`, legacy checkpoints written before `undefined_stereo` existed still resume cleanly under default `"warn"` and refuse under `"refuse"`.

**Rejected:** Changing the default from `"warn"` to `"refuse"` (would silently break existing workflows over racemic/2-D SMILES libraries); enumerating all stereoisomers automatically (combinatorial explosion and separate scope outside DD-480).

### Evidence

- `tests/unit/test_dd500_undefined_stereo_policy.py` (covering `LigandPreparer` warn/refuse/3D/isomeric/achiral, `RunConfig`, workflow YAML + CLI override precedence, `run`/`dock` CLI parsing, `resume` compatibility + legacy fallback, and ChEMBL config/curation/provenance), plus `test_cli_yaml_consistency.py`, `test_scientific_policy_yaml.py`, `test_resume.py`, `test_chembl_*.py`, and full non-slow suite re-run. Related: DD-039, DD-041, DD-480.

---

## DD-501 — [IMPLEMENTED] Raw user-input SHA-256 digests in `run` and `dock` manifests and `PROVENANCE.md`

**Date:** 2026-11-20
**Status:** Implemented (`fix/pre-050-c2-c3-gaps`; closes C3 provenance Row 3 gap for `run` and `dock`)
**Lane:** Lane 3 (run-manifest provenance schema)

### Finding

In C3 provenance scoring (`C3_PROVENANCE_SCORING_2026-11-19.md`), `md run` already recorded SHA-256 digests of raw inputs in `md_stage.input_provenance.user_inputs` and `md prepare` gained raw input digests in `DD-499`, whereas `dock2md run` and `dock2md dock` recorded only receptor and ligand file paths without content digests. A path alone does not prove unchanged starting inputs across re-runs.

### Decision

1. Add optional `input_provenance: Optional[dict] = None` to `RunStageDetail` (`src/dock2md/run_manifest.py`), mirroring `MDStageDetail.input_provenance` (`{"user_inputs": {...}}`). When unset, `_drop_none` omits it cleanly so existing manifest constructions remain unchanged.
2. Add `capture_run_user_input_digests(run_config)` in `src/dock2md/run_manifest.py`, reusing `md_provenance_capture.file_sha256` to hash `receptor`, `ligands` (regular file byte digest, deterministic top-level ligand-directory digest matching `load_ligand_directory` extensions and `dock_only` PDBQT passthrough with `file_count`, or `inline_smiles` UTF-8 digest guarded against `OSError`/`ENAMETOOLONG`), and optional `ligand_reference` and `autobox_ligand`. Unreadable or missing paths are omitted gracefully rather than blocking manifest writing.
3. Populate `RunStageDetail.input_provenance` in `RunEngine._write_run_manifest()` (`src/dock2md/run_engine/coordinator.py`, covering both `command="run"` and `command="dock"`) and render the SHA-256 lines in `write_provenance_markdown()` (`src/dock2md/publication_provenance.py`).

**Rejected:** Hashing input files into `resume._snapshot_effective_config` (out of scope for DD-501; changing resume invalidation policy belongs under `DN-049`/resume validation).

### Evidence

- `tests/unit/test_dd501_run_dock_input_digests.py` (regular files, deterministic ligand directory digest, inline SMILES, missing-path degradation, `run` & `dock` JSON + `PROVENANCE.md` output, `None` omission), plus `test_run_manifest.py`, `test_dd062b_publication_provenance.py`, `test_dd494_dock_only_provenance_and_resume.py`, and full non-slow suite re-run. Related: DD-062B, DD-135, DD-494, DD-499.

---

## DD-502 — [IMPLEMENTED] Pre-`v0.5.0` codebase audit fixes (chemistry, gates, CLI, packaging, and docs)

**Date:** 2026-11-20
**Status:** Implemented (`fix/pre-050-carbon-audit`)
**Lane:** Lane 3 (ligand preparation, metal gating, CLI config validation, packaging/docs; zero frozen files touched)

### Finding

A three-way read-only pre-tag audit of `57e8616d` surfaced 6 blocking defects, 8 medium code defects, and 4 release packaging/documentation gaps across non-frozen modules:
1. `load_mol2_ligand_library` bypassed `DD-495` (`@<TRIPOS>UNITY_ATOM_ATTR` formal charges and `O.co2` resonance localization), converting anionic MOL2 inputs into neutral radicals and failing kekulization on zwitterions.
2. Blank CSV/TSV/XLSX SMILES rows stored as `" "` wrote `" \t<id>\n"` to `.smi` in `library_filter._write_survivors`, which `load_smi_ligand_library` stripped into `smiles=<id>`, fabricating a different molecule.
3. `reconstruct_ligand` and `prepare-complex --write-ligand` omitted file-existence checks, `resolve_ligand_resname`, and `DD-432` covalent admissibility gating.
4. `_has_valid_3d` trusted `conf.Is3D()` alone, letting flat `z = 0` MOL2 and `3D`-tagged flat SDFs skip ETKDG embedding and bypass `DD-500` (`undefined_stereo="refuse"`).
5. `build_quick_md_config` kept GROMACS-only `DEFAULT_CAPABILITIES` under `--engine openmm`; `rank --config` failed with `TypeError`/`AttributeError` on shipped workflow YAMLs (`output.*`, `interactions_csv:` mapping, `ranking: []`) and ignored `ranking.enabled: false`.
6. Additional medium defects: altLoc monatomic metals bypassed `scan_metal_ions` and `detect_coordination_sites`; `DD-478` `with_pose_check` indexed GNINA by score rank instead of physical `MODEL` number; `_restore_ligand_pdb_residue_info` truncated H atom names `>=100` into duplicates; raw `ValueError`/`BadGzipFile`/`FileNotFoundError`/`IsADirectoryError`/`TypeError`/`KeyError` escaped as `unexpected_error`; MD config load accepted deferred `mmpbsa` and `reference_interactions` without `interaction_persistence`; MD orchestrators passed `ligand_resname=None` on auto-detected ligands, skipped receptor metals in `receptor_and_pose`, and skipped `DD-456` in `apo`; `analysis_workflow_config` used bare `bool()` on YAML booleans and `validate-config` missed `--kind interactions` preflight and `FingerprintDatasetError` capture; `MANIFEST.in` omitted `locks/` and `colab/environment-colab-*.yml`; `docs/INSTALL.md`, `Dock2MD Getting Started Guide.md`, `docs/USAGE.md`, and `docs/MD_YAML_CAPABILITY_MATRIX.md` had stale/missing CLI and `DD-498` docs.

### Decision

Fix all 18 verified defects at their root causes without touching any frozen file (`GEMINI.md` §5):
1. Route `_mol2_record_to_candidate` (and verbatim multi-record splitting when `@<TRIPOS>UNITY_ATOM_ATTR`, `O.co2`, or `S.o2` is present, plus 3-oxygen sulfonate/phosphate `O.co2` localization in `parser.py`) through `DD-495` (`LigandParser` + `RDKitTopologyExtractor.to_rdkit`).
2. Refuse blank-SMILES survivors on `.smi` export in `library_filter._write_survivors` (preserving `[identifier, ""]` on `.csv`) and prevent tab-prefixed blank-SMILES lines in `load_smi_ligand_library` from shifting column 2 into SMILES.
3. Enforce `_require_real_file` (on complex), `resolve_ligand_resname`, `assert_selected_ligand_admissible`, and suffix pre-validation in `reconstruct_ligand`, `reconstruct-ligand`, and `prepare-complex --write-ligand`.
4. Require `any(abs(z) > 1e-6)` for `n_atoms >= 2` in `_has_valid_3d` (matching `_refuse_flat_reference`). Deliberate trade-off: a genuine planar 3-D ligand deposited strictly in the `z = 0` plane is re-embedded via ETKDG (`source_3d="etkdg_generated"`) rather than letting flat 2-D MOL2 or 3D-tagged SDF drawings skip embedding and bypass `DD-500`.
5. Use `DEFAULT_OPENMM_CAPABILITIES` in `build_quick_md_config` when `engine == "openmm"`, refuse manual `CGenFF` (`--forcefield charmm36`) with `engine: openmm` at config load, and extend `rank --config` / `load_rank_config` to resolve both flat and workflow YAML schemas (ignoring disabled `docking:` blocks and disabled metrics) while refusing `ranking.enabled: false` and non-mapping sections cleanly.
6. Count unique atom names (not line counts) in `scan_metal_ions` and `detect_coordination_sites`; pass resolved `ligand_resname` and `receptor_path` (plus `apo=True` for `DD-456` with non-derived wording and accurate `receptor_path` triage) to `metal_coordination.gate_structure`; carry `model_number` on `DockingScoreRecord` from `scan_gnina_scores`, match explicit `MODEL <n>` in `docking_reliability._pose_block`, and re-check `representative` pose when it differs from `best`; generate bounded unique 4-char PDB H names in `_restore_ligand_pdb_residue_info`; wrap escaping build/Glide/loader/config/dataset exceptions into `BuildConfigError`/`InteractionsConfigError`/`FileParsingError`/`WorkflowConfigError`/`FingerprintDatasetError`/`ComplexPreparationError`/`AnalysisWorkflowConfigError`/`MDWorkflowConfigError` (and close cached Glide handles on eviction/error); enforce pre-MD `DD-249` capability refusals, strict YAML booleans in `analysis_workflow_config`, and `resolve_reference_preflight` + `Dock2MDError` capture in `validate-config`; include `locks/` and `colab/environment-colab-*.yml` in `MANIFEST.in` and update `INSTALL.md`, `Getting Started Guide.md`, `USAGE.md`, and `MD_YAML_CAPABILITY_MATRIX.md`.

### Evidence

- `tests/unit/test_dd502_pre050_audit_fixes.py` covering all 18 audit fixes plus dual-review follow-up regressions; verified on `892fd908` (`7,776 passed, 27 skipped, 0 failed` on 8 workers; independently reviewed by `Claude Opus 5.5 (High)` and `Gemini 4 Carbon (High)` with 1 Blocking and 6 Medium findings resolved and re-verified). Related: DD-201, DD-249, DD-432, DD-456, DD-478, DD-495, DD-498, DD-500.

---

## DD-503 — [IMPLEMENTED] Generalize `export-dataset` label ID column, align template default, and verify multi-target export integrity

**Date:** 2026-11-20
**Status:** Implemented (`feat/export-dataset-generalize-and-validate`)
**Lane:** Lane 3 (`model_dataset.py`, YAML configs/template, CLI/docs, and `EV-BENCH-314`; zero frozen files touched)

### Context & Problem

Before tagging `v0.5.0`, three concrete gaps blocked claiming `dock2md export-dataset` cleanly in the manuscript as a general model-dataset export engine:
1. `_read_label_file` in `src/dock2md/model_dataset.py` hardcoded `_LABEL_ID_COLUMN = "molecule_chembl_id"`, refusing non-ChEMBL benchmark or internal assay CSVs (such as DEKOIS `labels.csv` keyed by `identifier`) even though `export-dataset` otherwise works on any identifier string.
2. `src/dock2md/templates/model_dataset.yaml` shipped `pharmacophore: true` by default, contradicting `docs/FEATURES.md` where `--pharmacophore` query export is marked **Experimental** after `DD-424` failed its pre-specified acceptance test (`EV-BENCH-272`).
3. `Dock2MD Command Reference.md` listed `export-dataset` only in the summary table without a dedicated command section, and operational validation of `export-dataset` (`EV-BENCH-264/265/267`, `DD-428`) covered only AChE (`1` target) rather than multi-target, cross-engine, and multi-pose datasets.

### Decision

1. **Generalize label ID column resolution (`model_dataset.py`, `export_dataset_config.py`, `model_dataset_template.py`, `cli/analysis.py`):**
   - Preserve exact-case identifier matching and refusal on unrecognized headers (`test_dd362_model_dataset.py`), while auto-detecting `molecule_chembl_id` first and falling back to `identifier` (refusing Dock2MD pose/dataset tables such as `interactions.summary.csv` unless explicitly requested with `--label-id-column identifier`).
   - Add explicit `label_id_column` / `--label-id-column` support across the Python API, CLI, v1 `export_dataset.yaml`, and v2 `model_dataset.yaml` (covering MD active selection `_actives()`, regular-file `.is_file()` checks preventing `IsADirectoryError`/`FileNotFoundError`, `utf-8-sig` BOM handling and header whitespace trimming, mixed/one-sided match warnings, and `validate-config` dataset preflight in `load_model_dataset_config` + pharmacophore bounds checks in `parse_block`), and record the resolved column name(s) in `dataset_manifest.json["labels"]["id_column"]`.
2. **Align shipped template & docs:**
   - Set `dataset.pharmacophore: false` (plus `dataset.label_id_column: null`) by default in `src/dock2md/templates/model_dataset.yaml`, keeping `--pharmacophore` opt-in and marked Experimental in CLI `--help`, `docs/USAGE.md`, and `Dock2MD Command Reference.md` Section 14a.
3. **Framing as a verified export engine (not a predictive claim):**
   - Preserve the pre-specified AChE ML null (`EV-BENCH-265`) and `DD-424` finding prominently in `DATASET_CARD.md`, `Dock2MD Command Reference.md`, and `docs/FEATURES.md`, while validating engine integrity across `21` DEKOIS targets × `2` docking engines (`EV-BENCH-314`).

### Evidence

- Unit & doc/CI parity tests: `tests/unit/test_dd503_export_dataset_generalization.py` plus `test_dd362`, `test_dd384`, `test_dd385`, `test_dd402`, `test_dd404`, `test_dd407`, `test_dd387`, and the full `-n 8` non-slow suite (`7,794 passed, 27 skipped, 0 failed` on `4e19453e` with `PYTHONPATH=$PWD/src:$PWD`).
- Independent dual cross-model diff review (`Claude Opus 5.5 (High)` and `Gemini 4 Carbon (High)` on `0f1ee175`) surfaced regular-file `IsADirectoryError`/`FileNotFoundError` crashes, missing `validate-config` preflight for `dataset.*`, Dock2MD-table auto-detect acceptance, UTF-8 BOM/whitespace gaps, `"pre-registered"` phrasing (`CONTRIBUTING.md`), and the `13 BDB* + 1 REFLIG` breakdown in `DEKOIS/labels.csv`; all resolved and re-verified on clean source commit `2c0baa45`.
- Multi-target empirical verification (`EV-BENCH-314`, run on `2c0baa45`, `git_dirty = false`): `105/105` real CLI exports across `21` paired DEKOIS targets (`23,284,872` binary + quality cells verified with `0` mismatches), `42/42` SHA-256 byte-identical repeat runs, `42/42` schema alignments, `3/3` custom `--label-id-column` equivalences, `63/63` clean `pandas`/`scikit-learn` ingestions, and `6/6` typed negative-control refusals. Related: DD-362, DD-384, DD-385, DD-402, DD-404, DD-421, DD-424, DD-428, DN-039.


## DD-504 — [IMPLEMENTED] Pose-file input (`--docking`/`--pose-file`, `--pose`, `--engine`) for `dock2md reconstruct-ligand` and Colab `v3.12` standalone Stage 4b

- **Date:** 2026-11-21
- **Status:** Implemented (`feat/colab-upgrade-and-pose-reconstruct-ligand`)
- **Affected files:** `src/dock2md/complex_preparation.py`, `src/dock2md/cli/reconstruction.py`, `colab/build_notebook.py`, `colab/dock2md.ipynb`, `tests/unit/test_dd504_reconstruct_ligand_pose_input.py`, `tests/unit/test_colab_notebook_forms.py`, `docs/USAGE.md`, `Dock2MD Command Reference.md`

### Context

`dock2md reconstruct-ligand` previously accepted only `-c/--complex <complex.pdb>`, forcing users who docked outside Dock2MD (or who intend to run MD outside Dock2MD, e.g., CGenFF, CHARMM-GUI Ligand Reader, ACPYPE, or standalone AMBER/GROMACS setups) to first construct or supply a protein–ligand complex PDB just to recover a chemically complete 3D `.sdf`/`.mol` ligand from a docked pose file.

### Decision

1. **Extend `dock2md reconstruct-ligand` (`complex_preparation.py`, `cli/reconstruction.py`):**
   - Replace `required=True` on `-c/--complex` with a mutually exclusive required group accepting either `-c/--complex <complex.pdb>` (unchanged) OR `-d/--docking/--pose-file <pose_file>` (`.pdbqt`, `.sdf/.sd`, `.mol`, `.mol2`, `.pdb`, `.dlg`).
   - Add `count_poses_in_file(pose_path, engine="auto")` and `reconstruct_ligand_from_pose(pose_path, reference_ligand_path, pose=1, engine="auto")` sharing Dock2MD's existing `AtomMapper -> CoordinateTransfer -> HydrogenOptimizer -> BondOrderPreserver` chain (`DD-242`, `DD-479`, `DD-495`, `DD-431`, `F-C2`), defaulting to `--pose 1` and `--engine auto` and completing/relaxing explicit hydrogens with heavy atoms fixed.
   - Add `--pose <N>` (`default=1`) and `--engine {auto,vina,smina,gnina,autodock4,rdock,gold,generic}` (`default=auto`) on the CLI while loudly refusing incompatible cross-mode flags (`--pose`/`--engine` with `-c`, `--ligand-resname` with `-d`).
2. **Expose standalone Stage 4b and resolve Colab notebook `v3.12` findings (`colab/build_notebook.py`):**
   - Add a standalone **Stage 4b · Reconstruct ligand for MD (pose file or complex)** cell prioritizing external pose files and calling `count_poses_in_file` so `--pose` defaults to `1` and the pose-number widget remains hidden on single-pose files (`n <= 1`) while appearing automatically on multi-pose files (`n > 1`).
   - Resolve sequential Carbon/Opus/Sonnet audit findings across `§4–§7b` and Stages 2–9 (Stage 5 pre-PLIP ranking-strategy validation, Stage 4 batch/single/`glide` guards, `§7b` delete confirmation + default target, Stage 3 complete YAML `docking.box` + `docking.seed` + `--undefined-stereo` + `--strict` + `Preview autobox`, Stage 6 `s_box` preservation + `openmm`/`apo` option alignment + `ligand.resname` + `heteroatoms.policy`, Stage 7 `ligand_rmsd`, Stage 8 `DD-503` copy + dynamic `Runs CSV` + `--label-id-column`/`--feature-schema-input`, and Stage 9 `commands.log` + complete category coverage).

### Evidence

- Unit & CLI tests: `tests/unit/test_dd504_reconstruct_ligand_pose_input.py`, `tests/unit/test_reconstruct_ligand.py`, `tests/unit/test_colab_notebook_forms.py`, `tests/unit/test_dd387_docs_name_every_command_and_flag.py`, and live Google Colab CPU verification on `d2m-v312-check`. Related: DD-217, DD-242, DD-431, DD-479, DD-495, DD-502, DD-503.

---

## DD-505 — [IMPLEMENTED] PDB `CONECT` serial-collision disambiguation, sdist packaging guard, and pre-`v0.5.0` RC P2 hardening

**Date:** 2026-11-22
**Status:** Implemented (`fix/dd505-conect-serial-sdist-and-p2-cleanups`)
**Lane:** Lane 3 (ligand extraction/admissibility gating, reconstruction I/O, test/packaging hardening; zero frozen files touched)

### Finding

Overnight qualification of `v0.5.0` RC `87e069c5` (`EV-BENCH-317`, `NO-GO` before tagging) surfaced one release-blocking regression, one sdist packaging conflict, and six P2 code/test polish items:
1. **Duplicate-serial `CONECT` collision across three siblings in `src/dock2md/receptor_ligand_extraction.py` (`Pop B P-tmpl`: `599/600` refused vs `6cb2aa63` `541 CFS / 3 SCE / 56 CRASH`):** When `c089ad6f` (`DD-502`) wired `assert_selected_ligand_admissible` into `reconstruct_ligand` (`src/dock2md/complex_preparation.py:127`), concatenated PDB inputs having protein `ATOM 1..N` followed by ligand `HETATM 1..M` + `CONECT 1..M` caused raw `line[6:11]` serial strings to overlap (`545/600` complexes). `_find_links_between`, `_find_covalently_linked_keys`, and `extract_and_clean_receptor` indexed `CONECT` partners solely by raw serial sets/strings without block-position or distance checks, falsely triggering `LigandAdmissibilityError` (`'Z:<CCD>:1' is covalently connected to the protein (LINK/CONECT to ['a protein atom (CONECT)'])`), stripping protein disulfide `CONECT` lines whose `src` serial overlapped the ligand, and failing on touching 5-digit `CONECT1000010001` records.
2. **Sdist packaging mismatch:** `MANIFEST.in:8` omits maintainer tools (`colab/build_notebook.py`, `colab/dev/`), whereas `MANIFEST.in:32` (`graft tests`) ships `tests/unit/test_colab_notebook_forms.py`, whose unconditional module/test assertions on `BUILDER_PATH` / `DEVTOOLS_PATH` broke unpacked-sdist test runs.
3. **P2 cleanups:** `write_reconstructed_ligand` used `Chem.MolToMolFile` for `.sdf` (omitting trailing `$$$$` record delimiters); `reconstruct_ligand` bypassed `_restore_ligand_checked`; `_docking_pose_from_pdb_lines` mapped blank-element right-shifted PDB carbon/nitrogen names like ` CA ` / ` CO ` to metals (`Ca`/`Co`); `count_poses_in_file` and `_parse_pose_for_reconstruction` drifted on empty `MODEL` blocks and `--engine autodock4` suffix checks; `tests/integration/test_acpype_backend.py` `300.0 s` timeout was marginal under full slow-suite load (`167.73 s` idle); and `tests/unit/test_redocking_validation.py` + `tests/unit/test_population_c.py` relied on CWD-relative repo paths when testing an installed wheel from `/tmp`.

### Decision

1. **Distance-backed `CONECT` disambiguation across all three sites (`receptor_ligand_extraction.py`):** Add `_parse_conect_serials` (requiring uniform 5-digit column chunking only on clean multiples of 5 and never splitting arbitrary 6+ digit space-delimited tokens), shared `_element_from_pdb_line`, `_pdb_atom_record`, `_covalent_radius` (with deuterium mapped to hydrogen, sodium included, and stdlib table + RDKit fallback), and `_atoms_within_bond_distance(factor=1.35)`. Preserve fast O(1) resolution whenever serials do not collide, and resolve colliding pairs by covalent/coordination distance; preserve protein disulfides via block-order + bond-distance checks while still stripping unambiguous ligand-only partners on mixed `CONECT` lines (`extract_and_clean_receptor`; an EOF `CONECT` pair where both protein atoms and collided ligand atoms are independently bonded and ordered before EOF remains inherently ambiguous in PDB syntax and drops), and mark selected-ligand serials in `non_protein_serials` + index `het_serial_to_keys` per residue key (`_scan_receptor`).
2. **Sdist & wheel packaging alignment:** Guard `BUILDER_PATH.is_file()` via runtime `pytest.skip` (in `test_builder_matches_committed_notebook_byte_for_byte`) and `DEVTOOLS_PATH.is_file()` in `tests/unit/test_colab_notebook_forms.py` without shipping maintainer notebook scripts in sdist; anchor `tests/unit/test_redocking_validation.py` via `_FIXTURES_ROOT` and `tests/unit/test_population_c.py` via `sys.path`.
3. **P2 hardening:** Write `.sdf` via `Chem.MolToMolBlock(ligand_mol)` + `"$$$$\n"` (emitting valid `.sdf` record delimiters without leaking reference SD tags, while keeping `MolToMolFile` for `.mol`); route `reconstruct_ligand` through `_restore_ligand_checked(..., preserve_all_dock2md_errors=True)` so `LigandDetectionError`/`CoordinateTransferError` remain typed while unexpected failures wrap as `ComplexPreparationError`; unify `_check_pose_engine_extension`; align `.pdbqt` non-empty `MODEL` counting (`_non_empty_pdbqt_model_numbers`) with physical `MODEL` lookup for `vina`/`smina`/`generic` while keeping rank indexing for `gnina`; share `_element_from_pdb_line` across `complex_preparation.py` and `receptor_ligand_extraction.py` so `CA12`/`CAA1`/`CO12`/`NA12` map to `C`/`N` while `NA  ` maps to `Na`; bump `test_acpype_backend.py` AM1-BCC timeouts to `600.0 s`.

### Evidence

- Regression unit suite: `tests/unit/test_dd505_conect_serial_collision.py` (9 tests covering all 3 sibling `CONECT` sites, disulfide preservation, authentic overlapping covalent refusal, cutoff boundary `2.44` vs `2.46 A`, altLoc serial collision, 5-digit/malformed `CONECT`, `.sdf` `$$$$` tag hygiene & concat, `.pdbqt` empty-`MODEL` reconstruction, and blank-element organic vs ion names) + `test_receptor_ligand_extraction.py` + `test_reconstruct_ligand.py` + `test_dd504_reconstruct_ligand_pose_input.py`: `60 passed in 1.87 s`.
- Packaging checks (`verify_dd505_step2.py`): unpacked sdist (`39 passed, 1 skipped in 30.60 s`, `rc=0`); installed wheel in `cwd=/tmp` (`94 passed in 62.20 s`, `rc=0`).
- Dual-env Pop B `P-tmpl` (`600` complexes across `RDKit 2026.03.6` and `2025.09.5`): `ws_vs_ci_diffs = []`, `conect_refusal_count = 0` (`545` `CONECT`-serial false refusals removed), `509 CFS` + `3 SCE` (`512` `rc=0`), `88` `rc=1` typed refusals (`0` crashes: `54` 5-char CCD misses + `2` stereo conflicts + `32` re-refused on genuine `1.30–2.13 A` covalent/coordination geometry under `DD-502`).
- Full branch non-slow suite (`pytest tests/ -m "not slow" -rs -n 4 --dist worksteal`, `PYTHONPATH=$PWD/src PYTHONNOUSERSITE=1`): **`7,824 passed, 27 skipped, 0 failed`** (`7,851` collected in `239.30 s`). Related: DD-212, DD-432, DD-498, DD-502, DD-504, EV-BENCH-317.

---

## DD-506 — [IMPLEMENTED] Carbon P0/P1 audit remediation (24 confirmed defects C1-01..C8-03)

**Date:** 2026-11-23
**Status:** Implemented (`fix/dd506-carbon-audit-p0-p1-remediation`)
**Lane:** Lane 3 (chemistry/mapping, parsers, workflow validation, resume/coordinator, dataset export, OpenMM/CHARMM-GUI prep, provenance manifests; zero frozen MD Protocol v1 files touched; owner-authorized fixes in `resume.py`, `md_resume.py`, `run_engine/coordinator.py`)

### Finding

Independent pre-release code audit of `v0.5.0` (`f2fd717d`, 2026-11-23) confirmed 24 P0/P1 defects across 8 subsystems:
- **Wave A (`C1-01`..`C3-03`, atom mapping & input ingestion):** `AtomMapper` and `LigandComparator` accepted full/partial atom-name bijections that broke reference bond lengths or graph adjacency (`C1-01`); `reconstruct_ligand_from_pose` and `BuildEngine._reconstruct_md` skipped flat-2D and multi-fragment gates when `.mol2` left `rdkit_mol=None` under DD-479 (`C1-02`); `verify_hydrogen_geometry` rejected valid `Se-H` bonds (`~1.50 A`) above hardcoded `1.45 A` (`C1-03`); `utf-8` (without `-sig`) dropped first-line `ATOM`/`MODEL` records in BOM-prefixed PDB/PDBQT/CSV/MOL2 files (`C2-01`, `C3-01`, `C3-02`); `ProteinParser` concatenated multi-`MODEL` receptors while `BuildEngine._reconstruct_md` skipped explicit H completion for implicit-H 3D references (`C2-02`); `ComplexLigandParser`/`extract_candidate_atoms` mishandled blank-element PDB columns, `D`/`T` counted as heavy atoms, unnumbered `MODEL` failed, and malformed `.pdbqt` raised raw tracebacks (`C2-03`, `C3-03`).
- **Wave B (`C4-01`..`C6-03`, datasets, workflow config, resume/eligibility):** `export_model_dataset` missed sanitized/`__`/sharded ligand SDFs, accepted non-finite `pchembl_value`/`dist_d_a`/`distance`, and allowed multiple `representative=1` rows per compound (`C4-01`); `discover_md_runs` ignored sharded `complexes/0000/` and collapsed SHA-256 collisions onto the first path (`C4-02`); dataset CSV readers missed `utf-8-sig` and raised raw `ValueError`/`KeyError` (`C4-03`); workflow box validation allowed mutually exclusive `size`/`padding` combinations, turned `run_manifest: false` into `True`, and preserved lowercase residue chains/names (`C5-01`); engine knobs (`exhaustiveness`, `num_modes`, `ga_run`, `ga_num_evals`, `n_runs`, `cnn_scoring`) and non-string paths / non-dict `interactions` escaped validation or raised `TypeError`/`ValueError` (`C5-02`, `C5-03`); `binding_requirements` eligibility was skipped whenever `ranking.enabled: false`, `InteractionDatasetWriter` resume checked missing summaries after row counts or risked coordinates desync (`C6-01`), `property_filter` tuple bounds broke JSON resume compatibility (`C6-02`), and corrupt `.run_provenance.json`/`.ranking_state.jsonl` raised raw `JSONDecodeError`/`TypeError`/`KeyError` (`C6-03`).
- **Wave C (`C7-01`..`C8-03`, MD prep, provenance, CLI config loaders):** `steric_clash._collect_protein_heavy_atoms` misparsed blank-element columns and OpenMM `_reuse_prepared_system` trusted unverified/corrupt `prepared.json` and empty `system.*` (`C7-01`); `normalize_charmm_gui_for_gromacs` left `LIG` resnames on `.pdbqt` poses and OpenMM `prepare_charmm` sent `.mol2`/`.mol` to `SDMolSupplier` (`C7-02`); MD YAML/provenance readers, CLI YAML loaders, `publication_provenance.py`, and `RunManifest.from_dict` (`MDStageDetailV2`) either leaked `"unknown"`/`"None"` sentinels or raised untyped exceptions (`C7-03`, `C8-01`, `C8-02`, `C8-03`).

### Decision

1. **Connectivity & geometry (`chemistry.py`, `parser.py`, `complex_preparation.py`, `receptor_ligand_extraction.py`, `engine.py`, `ligand_preparer.py`):** Gate full/partial name mappings with `_mapping_preserves_reference_connectivity`, graph/retry mappings with `_mapping_preserves_reference_bonds`, and `LigandComparator` name pairs with `_name_pairs_preserve_connectivity`; construct transient `RDKitTopologyExtractor.to_rdkit` in reconstruction paths while preserving `LigandParser._parse_mol2(..., rdkit_mol=None)`; make X–H upper bound element-aware (`max(1.45, parent_rcov + 0.31 + 0.25)`); standardize on `utf-8-sig` + `.lstrip("\ufeff")`; refuse multi-`MODEL` receptors (`ProteinReadError`); complete explicit 3D Hs in `_ensure_explicit_md_hydrogens`; unify blank-element parsing (`_element_from_pdb_line`), exclude `D`/`T` heavy atoms, normalize `@<TRIPOS>MOLECULE` header whitespace, and wrap `PDBQTMolecule.from_file` failures in `LigandPreparationError`.
2. **Datasets, workflow config & resume (`model_dataset.py`, `md_runs_discovery.py`, `md_occupancy_join.py`, `fingerprint_dataset.py`, `geometry_quality.py`, `workflow_config/*`, `resume.py`, `interaction_dataset.py`, `run_engine/*`):** Index retained ligand SDFs via `writer.sanitize_identifier_for_filesystem` across sanitized/collided/sharded trees, reject non-finite floats/distances as `ModelDatasetError`/`FingerprintDatasetError`, enforce single `representative=1`, support sharded complexes and SHA-256 filename disambiguation/ambiguity refusal; validate box modes (`has_disabled_autobox` preserving `workflow_standard.yaml`), `run_manifest: false`, positive integer engine knobs and `cnn_scoring`, string paths via `_require_path_value`, and exact-first case-sensitive receptor chain resolution; run eligibility whenever `eligibility_expression is not None` regardless of `ranking_active`, normalize `property_filter` tuples to lists, enforce missing-summary and coordinates row-count checks before resume append, and raise `WriterError` on corrupt resume JSON/JSONL.
3. **MD prep, provenance & CLI (`steric_clash.py`, `openmm_backend.py`, `md_run_orchestrator.py`, `publication_provenance.py`, `run_manifest.py`, `md_*`, `cli/*`):** Enforce SHA-256 + byte-size + schema validation in `_reuse_prepared_system`, support 3/4-char CHARMM-GUI `ligand_resname` stamping and `.mol2`/`.mol` dispatch, suppress `"unknown"`/`"None"` sentinels via `_real_value()` (preserving explicit `"version: unknown"` contract only where tested by DD-321), dispatch `MDStageDetailV2` on `protocol_version == "v2"` in `RunManifest.from_dict`, and convert directory/encoding/YAML errors into typed `Dock2MDError`/`ChemblConfigError` refusals (`"Could not read YAML"` preserved for `validate-config`).

### Evidence

- Regression suite `tests/unit/test_dd506_p0_p1_remediation.py` (`24 passed in 14.11 s`) covering all 24 defects (`C1-01`..`C8-03`), plus targeted verification (`test_dd182`, `test_dd321`, `test_dd496`, `test_dd362`, `test_dd336`: `61 passed`).
- Full branch non-slow suite (`pytest -m "not slow" -n 4 tests/`, `PYTHONPATH=$PWD/src:$PWD PYTHONNOUSERSITE=1`, `dock2md.__file__` verified against the branch `src/dock2md/__init__.py`): **`7,848 passed, 27 skipped, 0 failed`** (`7,875` collected in `229.01 s` on `95a28f23`); `test_dd_status_headings.py` + `test_protocol_v1_frozen.py` + targeted DD-506/resume suite: `89 passed in 19.18 s`; all `24/24` audit reproducers verified fixed on `95a28f23`.
- Cross-model adversarial review follow-up (`claude-opus-5-5-high` + `claude-sonnet-5-5-high` on `763c5c87`): resolved 4 P1 catches (scoped `HETATM LIG` rewrite past final `TER`, case-sensitive receptor chain preservation in `residues.py`, `__<idx>` regex + header-title validation in `model_dataset.py`, ranking-state eligibility persistence on resume in `coordinator.py`/`pipeline.py`) plus verified P2 sibling fixes (`cnn_scoring` `metrorescore`/`metrorefine`, `md_occupancy_join` non-finite checks, `RankingError` wrapping, OpenMM `.mol2` UNITY/`SDMolSupplier` index-0 check, stretched covalent tolerance in `LigandComparator`, `utf-8-sig`/`D`/`T`/`AddHs` guards). Related: DD-199, DD-306, DD-460, DD-479, DD-492, DD-502, DD-503, DD-505.

---

## DD-507 — [IMPLEMENTED] Close four declarative configuration-contract and ranking defects (`profile_csv` receptor/wildcard, untyped geometry grading, `interactions_csv` eligibility, `curated_site_contact_score` YAML refusal)

**Date:** 2026-11-26
**Status:** Implemented (`fix/dd507-config-ranking-contracts`)
**Lane:** Lane 3 (ranking/config validation and interaction-profile matching; zero frozen files touched)

### Finding

Live code-and-CLI audit of `v0.5.0` declarative workflow and ranking contracts surfaced four concrete defects:
1. **`profile_csv` receptor-PDB validation & `_` blank-chain wildcard (`L60`):** `DD-353` verified residues declared in YAML (`important_residues`, `binding_requirements`, `complex_requirements`, `binding_site`) against the receptor PDB at config load, but `_validate_reference_profile` never received `receptor_residue_index` and `_ranking_names_residues` did not check for `profile_csv`, so a nonexistent residue (`A:TRP999` or `H:TRP60` on thrombin `3RM2`) passed `validate-config` and silently scored `0.0`. In addition, `templates/interaction_profile.csv` documents blank/`_` chain as matching any chain (`_, PHE100, hydrophobic`), yet both `curated_profile_coverage` and `compute_retention` performed exact string lookups, causing wildcard rows to score `0.0` against every real chain-bearing query.
2. **Untyped `- H:RES` geometry grading (`L61`):** `ranking.matched_feature_keys` read `getattr(predicate, "residue_key", None)`, whereas `ResidueEngagementPredicate` stores its token on `.residue`. Every untyped contact under `important_residue_coverage.geometry: enabled: true` returned `()` and degraded silently to ungraded quality `1.0`.
3. **`interactions --config` passthrough eligibility & pose reduction (`L62`):** `InteractionsEngine._run_interactions_csv_input` called `reconstruct_ranking_rows` without `eligibility_expression=self._workflow.eligibility_expression` and without `reduce_to_representative`, so `interactions --config` in `interactions_csv:` mode silently bypassed `binding_requirements`/`complex_requirements` and did not collapse multi-pose rows.
4. **Python-API-only `curated_site_contact_score` in workflow YAML:** No YAML key configures `curated_site` (`DD-198`), yet declaring `curated_site_contact_score` in workflow YAML passed `validate-config` and failed late at rank time.

### Decision

1. **`profile_csv` receptor validation + `_` wildcard (`interaction_profile.py`, `retention.py`, `rank_engine.py`, `workflow_config/ranking.py`, `workflow_config/reference_compound.py`):** Thread `receptor_residue_index` from `_build_ranking` into `_load_reference_fingerprint` / `_validate_reference_profile` and include active `profile_csv` blocks in `_ranking_names_residues`. When a receptor index is present, verify explicit-chain rows against `(resname.upper(), resnum)` (with case-insensitive chain alignment matching `canonical_feature_key`'s uppercasing) and verify blank-chain (`_`) rows against any chain containing that residue; standalone `rank` without `--receptor` keeps loading `profile_csv`. Add `matching_query_features` and apply `_:` wildcard matching in `curated_profile_coverage` and `compute_retention` (strictly scoped to `chemistry_basis == "curated_profile"` with a wildcard key, documenting the bounded `|shared_ref| / (|R| + |unmatched_Q|)` Jaccard convention while ranking uses desired coverage).
2. **`matched_feature_keys` (`ranking.py`):** Read `getattr(predicate, "residue", None)` and match via parsed `(chain, resname, resnum)` tuples matching `ResidueEngagementPredicate.evaluate` so both canonical YAML tokens and non-canonical Python-API tokens (`"a:asp0189"`) grade consistently.
3. **`interactions_csv` passthrough (`interactions_engine.py`):** Pass `eligibility_expression=self._workflow.eligibility_expression` to `reconstruct_ranking_rows` and reduce via `reduce_to_representative` to match `docking:` mode and `dock2md rank --config`.
4. **`curated_site_contact_score` load-time refusal (`workflow_config/ranking.py`, `rank_engine.py`):** Refuse `curated_site_contact_score` in `_build_ranking` when `curated_site is None` (preserving `DD-178` `enabled: false` inertness), while threading optional `curated_site` through `load_rank_config` and keeping `rank_compounds(..., curated_site=...)` / `RankConfig` intact.

### Evidence

- Regression suite `tests/unit/test_dd507_config_ranking_contracts.py` (`16` tests covering all four fixes, `validate-config` CLI subprocess checks, `enabled: false` inertness, legacy list syntax, lowercase receptor chains, non-curated wildcard isolation, non-canonical Python-API residue tokens, and `load_rank_config(..., curated_site=...)`) plus updated stub receptor in `tests/unit/test_dd205_interaction_profile.py`.
- Full branch non-slow suite (`pytest -m "not slow" -n 4 --dist worksteal tests/`, `PYTHONPATH=$PWD/src PYTHONNOUSERSITE=1`, `dock2md` env on `PATH`): verified `0` failures (`7,861 passed, 29 skipped` pre-review; re-verified after review cleanups; see PR for final CI run).
- Independent read-only adversarial diff review (`Claude Opus 5.5 (High)`, neutral SE framing, `0` Blocking / `0` Medium findings; 3 Low items confirmed and fixed above: parsed-tuple matching in `matched_feature_keys`, live `curated_site` parameter threading in `load_rank_config`, and wildcard Jaccard docstring in `compute_retention`). Related: DD-178, DD-179, DD-186, DD-198, DD-205, DD-207, DD-353, DD-506.
