# Dock2MD Design Decisions — part 7 of 8

Contains **107 entries**, `DD-293` through `DD-385` in ledger order. It was the open part
until it reached GitHub's render limit; new entries go in part 8.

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

## DD-293 — [IMPLEMENTED] `final_ranking.csv` records the execution-time score for every engine: `gnina_execution_primary_score` becomes `execution_primary_score`

**Date:** 2026-10-01
**Status:** **Implemented (draft PR, 2026-10-01).** See "Decision" and "Evidence and scope" below.

### Problem

`final_ranking.csv` has one fixed header, and that header named a column
`gnina_execution_primary_score` (DD-050 §8: the native per-pose score that
governed execution-time pose numbering, kept apart from
`representative_pose_primary_metric` so a reader can tell which pose "the
compound's score" refers to). Every producer filled it only when the engine
was GNINA: `run` (`run_engine/pipeline.py`), `interactions`
(`interactions_engine.py`), `rank` (`rank_engine.py`, DD-265) and the run
manifest (`run_engine/coordinator.py`) each carried the same
`if engine == "gnina"` gate. So a run with any of the other six supported
engines (`vina`, `smina`, `autodock4`, `rdock`, `glide`, `gold`) shipped a
GNINA-named column that was blank on every row. A reported vina run had 0 of
302 rows populated.

The blank was not a silent failure, but it was a false statement. Read by
header alone, a vina file says GNINA was involved and scored nothing, which
is the reverse of the truth on exactly the methodological detail the column
exists to record.

DD-265 fixed the GNINA half for `rank` and wrote the opposite for everyone
else: "Every other engine keeps `None`", and
`test_rank_leaves_it_empty_for_other_engines` pinned it. That was the gate,
turned into a test.

### Decision

Rename the column to `execution_primary_score` and fill it for every engine
with the native score name: `vina_affinity`, `minimizedAffinity`,
`CNNscore`/`CNNaffinity`, `free_energy_of_binding`, and so on. `docking_engine`
sits beside it, so the pair is self-describing.

It is derived, not stored. The execution primary score is, by definition, the
name of the row's own native `docking_score` (`_gnina_score` already stamps
every GNINA pose with the primary it was scanned with, and
`gnina_term_value` already dispatches on that name).
`CompoundRankingRow.execution_primary` is therefore a property over
`docking_score.name`, and the four per-path gates are deleted rather than
widened. `run`, `interactions` and `rank` cannot disagree, and a future
engine cannot be left blank by a forgotten gate.

The run manifest field is renamed the same way (`execution_primary_score`).
It is read from the run's own ranking rows so it matches the CSV. GNINA keeps
its configured `--gnina-score` as the fallback when no row was collected, so
a ranking-off GNINA manifest is unchanged.

The resume checkpoint is deliberately not renamed. Its field set is a pinned
invariant (`test_ranking_state_fieldnames_unchanged_by_dd134`: a change
"breaks every in-flight run on upgrade and should be a deliberate DD"). The
key `gnina_execution_primary` keeps its name and now carries the derived
value; the reader ignores it. A checkpoint written by older code with `null`
for a non-GNINA engine therefore resumes with the correct name, derived from
the `docking_score` it also holds.

### Consequences

This is an output-schema change: anything reading `gnina_execution_primary_score`
from `final_ranking.csv` or the run manifest must read `execution_primary_score`.
In-repo, only tests read it. Recorded evidence is not edited:
`benchmark/data/experiment_b/reference_path_check.details.json` still shows
`"gnina_execution_primary_score": ""` on every row, which is the defect as
measured, and the CHANGELOG and earlier DD text describe the column as it was.

`process_compound` (`run_engine/pipeline.py`) still takes `engine_name` and
`gnina_score`, now unused there. Removing them changes a signature that
worker processes call, which is outside this fix; left for a cleanup that has
its own reason to touch that function.

### Evidence and scope

New `tests/unit/test_dd293_execution_primary_all_engines.py`, run against
unmodified `origin/main` `0e6c22c` first: the `rank` path failed for all six
non-GNINA engines and passed for GNINA, and a real `interactions` run on the
committed vina fixture (real reconstruction, real PLIP) failed. The blank-column
guard named `gnina_execution_primary_score` as the only offending column for
each of the six, so no second engine-gated column was hiding behind it. After
the change the whole matrix passes.

The same module is the guard for the class. For every supported engine, no
header column of `final_ranking.csv` may be blank on every row unless it is on
a short, commented list of columns that are blank because there is nothing to
say (`interaction_eligibility_failure_reason`, `tie_break_reason`), and no
column may carry one engine's name. It also round-trips the checkpoint for
every engine, including a pre-change `null`.

Not exercised: a real `run` with a docking binary (slow-marked; the `run` path
shares the same property and CSV writer), and the six non-vina engines through
a full `interactions` run (the `rank` path covers their CSV output).

## DD-294 — [IMPLEMENTED] A `--keep-*` root holds one role of file, and per-ligand and receptor workspaces are always temporary

**Date:** 2026-10-02
**Status:** **Implemented (draft PR, 2026-10-02).** Scope: role separation inside the existing retention roots, and the temp lifecycle. The typed top-level output tree is a separate decision, not made here.

### Problem

A screening run's `prepared_inputs/2_s0003/` held `S0003.sdf`, `S0003.pdbqt`,
`S0003_out.pdbqt` and `s0003_reference.sdf` in one folder. Reproduced on
unmodified `origin/main` `0e6c22c` with a real five-ligand 1A9U subset
(`python -m dock2md run`, vina, shipped `workflow_advanced.yaml` adapted only in
paths):

- Every `--keep-*` root received the same four files per compound.
  `prepared_inputs/` therefore held the docking *pose* (`S0003_out.pdbqt`), and
  `raw_docking/` held the inputs. Cause: `_preserve` copied the whole per-ligand
  workspace, unfiltered, into each retention root.
- `s0003_reference.sdf` is byte-identical to `S0003.sdf` (both are
  `PreparedLigand.write_sdf` of the same molecule; `cmp` says identical), so it
  was a pure duplicate, in lower case because `pipeline.py` sanitises with the
  lower-casing default while the runners pass `lowercase=False`.
- With any `--keep-*` flag set, the ligand workspaces and the receptor workspace
  were never deleted. After a clean exit with all three switches on, `TMPDIR`
  still held 5 `dock2md_run_ligand_*` directories and a `dock2md_run_receptor_*`
  one: a third copy of every retained file, and `docking_runner.py` documented
  the receptor one as "never copied elsewhere". With every switch off `TMPDIR`
  was empty, so the temporary path worked and only the retained path leaked.
- Handing Dock2MD a user's own 3-D SDF still retained a second SDF per compound.

### Decision

Roles are decided from the two paths the pipeline already holds, by file stem,
never by a filename pattern (a compound called `foo_out` has the input
`foo_out.pdbqt` and the pose `foo_out_out.pdbqt`):

| Root | Receives |
|---|---|
| `prepared_inputs/<leaf>/docking_input/` | the engine's docking input (`.pdbqt`, `.dpf`, rDock `.sd`) |
| `prepared_inputs/<leaf>/structure_3d/` | the 3-D SDF, **only when Dock2MD generated or changed it** |
| `prepared_inputs/receptor/` | the prepared receptor the engine docked against |
| `raw_docking/<leaf>/` | the raw engine output (`_out.*`) and its chemistry SDF |

`*_reference.sdf` is never retained. The workspaces are always removed, after
the copies above have been made.

"Unchanged" is decided by comparing the prepared molecule with the user's own
record (element, connectivity and coordinates of every atom), not from
provenance. `source_3d == "input"` and `optimization_status == "preserved_no_opt"`
are necessary but not sufficient: the largest-fragment policy removes a
counter-ion and still leaves `source_3d == "input"`, and then the docked
molecule is no longer the user's file. Any doubt retains the structure.
A byte hash would not work either: for a user SDF the prepared file had identical
atoms, elements and coordinates but different bytes in four of five cases
(atom-block stereo-parity flags).

`--keep-prepared-inputs` accepts the bare form its two siblings already had and
resolves through the one `_resolve_retention`, rather than requiring a
directory.

### Consequences

The SDF stays beside the pose in `raw_docking/<leaf>/`. `interactions -d`,
`screen`, `batch` and `build --mode md` find a pose's chemistry only in the
pose file's own directory (DD-185, DD-263), and a PDBQT pose cannot be
re-analysed without it. Retained `raw_docking/` therefore still mixes one SDF
with the pose; that ends only when a pose index replaces directory adjacency
(DD-270 deferred one). Checked: `interactions -r 1A9U.pdb -d raw_docking/`
re-analysed all five retained poses (exit 0, 57 interaction rows).

No per-compound record of where a skipped structure came from is written:
`PROVENANCE.md` names the library file once, per run, and each compound keeps
its identifier, which is the only link back. The pose index of the follow-up
layout decision is where a per-compound source path and hash belong.

The retained tree changes shape, so scripts that read
`prepared_inputs/<leaf>/<id>.pdbqt` directly must read
`prepared_inputs/<leaf>/docking_input/<id>.pdbqt`. DD-255's `--overwrite` scan
is unaffected: it owns the `<leaf>` directory and removes it whole, and
`receptor/` is neither a shard nor a leaf.

Existing retained trees are not migrated; a resume writes new compounds in the
new shape beside old ones.

### Evidence and scope

`tests/unit/test_dd294_retention_roles.py` (22 tests). The lifecycle test was
checked by restoring the old `finally` condition: it then fails for exactly the
three configurations that keep something, and passes with the fix. A full
`pytest -m "not slow"` on this branch: 5280 passed, 28 skipped, 0 failed
(source tree `wt-dd294`, `0e6c22c` plus this change, `dock2md.__file__`
confirmed).

Re-run through the package after the change: with a SMILES library the five
compounds each retain `docking_input/S0003.pdbqt`, `structure_3d/S0003.sdf` and
a `raw_docking/` pose plus SDF; with a user SDF no `structure_3d/` is written;
`TMPDIR` is empty after both.

Not changed here: the top-level run layout (results, provenance, receptor and
cleaned-receptor files side by side), `docking_summary.csv` placement for
`dock -o`, and MD's flat per-stage files in `sim/`. Not exercised: a
non-vina engine through a real run (the role split is covered at unit level for
AutoDock4 and rDock file sets). The screen that prompted this ran from the
Colab dev mirror (`dock2md-colab`, `colab-dev` `08130c0`, not in this
repository); the behaviour was reproduced on `main`.

## DD-295 — [IMPLEMENTED] A qualified ligand selector is checked when the configuration is read, by one grammar

**Date:** 2026-10-02
**Status:** **Implemented (draft PR, 2026-10-02).**

### Problem

A reviewer of a real screening run reported that `docking.box.autobox_receptor.
ligand: A:SB2` passes `dock2md validate-config` and then fails at run time with
"residue number 'SB2' is not an integer"; only `A:SB2:800` worked. Verified on
unmodified `origin/main` `0e6c22c`, `validate-config` exit status for each
token:

| Token | Before | After |
|---|---|---|
| `A:SB2` | 0 | 1 |
| `A:B:C:D` | 0 | 1 |
| `A:SB2:x` | 0 | 1 |
| `A:SB2:800`, `SB2:800`, `SB2` | 0 | 0 |

One detail of the report was wrong and is corrected here: `A:SB2:800` is not the
only working form. A bare residue name (`SB2`) and the chainless
`RESNAME:RESNUM` (`SB2:800`) are valid by design (DD-054D, DD-109).

Three gaps, not one. The YAML loader checked only "non-empty string" for both
the mapping and the flat form; the `--autobox-receptor-ligand` flag was not
checked at all; and `validate-config`'s tier-2 preflight is a PLIP reference-pose
check that never looks at the box ligand. So the command that exists to say
"this config will run" certified a configuration that was guaranteed not to.

The grammar itself had two owners that had drifted. `receptor_ligand_extraction.
_parse_receptor_ligand_id` rejects a four-part token; `ligand_chemistry_
restoration._parse_qualified_ligand_selector`, documented as "kept identical on
purpose", read `A:1:x:y` as `A:1` (only the first two parts) and raised
`IndexError` on a colon-free token. The second one backs the MD `ligand.resname`
key, which had the same missing config-time check.

### Decision

`ligand_selector.parse_qualified_ligand_selector` is the one grammar. It is
stdlib-only because the second parser was never simply imported from the first:
that import would pull `reference_box` and `docking_runner` into a leaf module.
Both parsers now call it and re-raise as their own error class
(`DockingRunnerError`, `LigandDetectionError`); the YAML loader
(`workflow_config/box.py`, mapping form, flat form and the CLI flag) and
`md_workflow_config` (`ligand.resname`) call it at read time. A token with no
colon is a bare residue name and is not parsed, as before.

The two-part error now says which half was misread. A bare "residue number
'SB2' is not an integer" points at the number when the real mistake is that
`A:SB2` was read as `RESNAME:RESNUM`; when the first part is one character the
message adds that it was read that way and that `A:SB2:<residue number>` is the
chain form.

### Consequences

A configuration that carried a malformed selector and was never run now fails at
`validate-config`/`run --config` instead of at the box step. No configuration
that ran before is refused: every token the old parsers accepted without error
is still accepted, except a four-or-more-part MD selector, which the second
parser used to read as a different, shorter one (`A:1:x:y` as `A:1`) instead of
refusing it.

Checked here, not run: whether the token names a residue that exists in the
receptor. That needs the receptor and stays at run time; `validate-config` does
not open it for this key.

### Evidence and scope

`tests/unit/test_dd295_ligand_selector.py` (49 tests): the grammar table, the
YAML mapping form, flat form and CLI flag, MD `ligand.resname`, and a parity test
asserting both consumers agree with the shared grammar on every token in the
table, so the two cannot drift again silently. The behaviour table above was
measured by running `dock2md validate-config` on the same six config files
against pristine `origin/main` source and against this branch.

Not changed: the CHAIN:RESNAMENUM residue grammar used by `flexible_docking`,
`eligibility` and `key_contacts` (a different, known-ambiguous grammar,
`docs/USAGE.md` "Disambiguating explicitly"); `charmm_gui.ligand_resname`, which
names a CHARMM-GUI directory and does not use this grammar.

## DD-296 — [IMPLEMENTED] A retained pose keeps its ligand's chemistry in `chemistry/`, not beside the pose

**Date:** 2026-10-02
**Status:** **Implemented (draft PR, 2026-10-02).** Supersedes the "Consequences" paragraph of DD-294 that kept the SDF beside the pose.

### Problem

DD-294 separated the roles in a `--keep-*` root but left one mixed folder:
`raw_docking/<leaf>/` held the pose (`S0003_out.pdbqt`) and `S0003.sdf` side by
side. It was a stated compromise, not a design: `interactions -d`, `screen`,
`batch` and `build --mode md` find a pose's chemistry only in the pose's own
directory (DD-185, DD-263), and a PDBQT pose carries no bond orders or
stereochemistry, so without the SDF a kept pose cannot be re-analysed. The
owner asked whether the SDF should sit there, and the answer was no.

### Decision

The SDF is written to `raw_docking/<leaf>/chemistry/<id>.sdf`. The pose
directory holds the pose only.

**No reader changes.** `parser.DirectoryMatcher` builds its index with
`directory.rglob("*")`, so `ColocatedLigandResolver`, which scopes the matcher
to the pose's own directory, already finds `chemistry/<id>.sdf` exactly as it
found a sibling `<id>.sdf`. Output written before this change, with the SDF
beside the pose, still resolves. A first draft added an explicit second lookup
in the resolver; it duplicated what the matcher already did, and the test that
asked it to prefer the sibling could not pass, because with both present the
recursive index finds two candidates and the resolver correctly declines to
guess. It was removed. The writer and the readers share no constant, so
`tests/unit/test_dd296_pose_chemistry_folder.py` pins the behaviour.

**The pose folder keeps its own copy, even of an unchanged user SDF.** This is
the one place a user's structure is copied, and it is deliberate: `dock -o
poses/` produces nothing but that folder, so it has to stay analysable if the
library is moved or edited. `prepared_inputs/` still never copies it (DD-294).

### Alternative considered and rejected

A pointer instead of a copy: a per-run pose index mapping each pose to
`prepared_inputs/<leaf>/structure_3d/<id>.sdf` or, for an unchanged user SDF, to
the user's library with a content fingerprint. Rejected before it was built,
for two reasons found while tracing the readers. First, when the library is
SMILES and only `--keep-raw-docking-output` is set, no SDF exists anywhere to
point at, so a generated structure would have to be written somewhere anyway.
Second, a pointer makes a kept pose depend on an external file staying put and
unmodified, and the loader stores `sdf_block` re-serialised by RDKit rather than
the user's text, so a byte or text hash could not verify it across RDKit
versions; a molecule fingerprint could, but only by reading a record out of a
multi-molecule library at resolve time. Both costs buy only "no second copy of
a structure that is a few kilobytes". The owner chose the folder.

### Consequences

`raw_docking/<leaf>/` no longer mixes roles. A script that globbed
`raw_docking/<leaf>/*.sdf` must read `raw_docking/<leaf>/chemistry/*.sdf`. A
resumed run writes new compounds in the new shape beside old ones.

### Evidence and scope

Real run through the package (5 ligands, 1A9U, vina, all three switches on):
each pose directory holds `S000n_out.pdbqt` and `chemistry/S000n.sdf`;
`interactions -d raw_docking/` re-analysed all five compounds (54 rows);
`batch -d raw_docking --mode md` logged `ligand_source=ligand_colocated` from
`chemistry/` for each and built all five complexes; `TMPDIR` was empty
afterwards. Seven resolver tests; the existing DD-185 and DD-263 tests pass
unchanged.

Not changed: the retained `prepared_inputs/` and `complexes/` shapes, and the
top-level per-run files, which the owner wants left where they are.

## DD-297 — [IMPLEMENTED] Retained outputs are one folder per kind of file, every compound's files side by side, each kind its own switch

**Date:** 2026-10-02
**Status:** **Implemented (draft PR, 2026-10-02).** Supersedes DD-270's flat-leaf layout, DD-296's `chemistry/` sub-folder, the per-compound-directory part of DD-058F2, and DD-294's rule that an unchanged user SDF is not copied. DD-294's role separation and always-temporary workspaces stand.

### Problem

DD-294 and DD-296 separated the roles inside each retained compound's directory
(`prepared_inputs/<n>_<id>/docking_input/`, `raw_docking/<n>_<id>/chemistry/`),
and the owner's review of the real output was that this was the wrong shape
altogether: sub-folders under sub-folders, one per compound. The intent was the
opposite. Things that exist once per run stay in the main folder; things
produced for every ligand go in one folder per KIND of file, holding all
compounds' files side by side, so that moving all the complexes is one folder
and not one per compound ("without scripting he needs to move complexes one by
one; marking all is not possible"). A second requirement came with it: every
kind must be switchable off, from the YAML and the command line, with the
structure generated into a temporary workspace, used, and deleted unless that
kind's switch is on.

The earlier shape came from reading "per-ligand things go in folders" as one
folder per ligand, which was my misreading; the DD-294/296 text above this entry
is accurate about what was built.

### Decision

```
<out>/  final_ranking.csv interactions.csv interactions.summary.csv run_manifest.json
        interactions.run_provenance.json PROVENANCE.md CITATION.txt receptor_autobox_cleaned.pdb
<out>/complexes/       <stem>_pose<N>_complex.pdb    keep_complexes            --keep-complexes
<out>/poses/           <stem>_out.<pdbqt|dlg|sd>     keep_raw_docking_output   --keep-raw-docking-output
<out>/ligands/         <stem>.sdf                    keep_ligand_structures    --keep-ligand-structures
<out>/docking_inputs/  <stem>.<pdbqt|dpf|sd>         keep_prepared_inputs      --keep-prepared-inputs
<out>/receptor.pdbqt   engine-prepared receptor      keep_prepared_inputs   (main folder, not a sub-folder)
```

No per-compound directory and no `<index>_` prefix. A folder exists only if its
switch is on; `true` derives it next to the results file through the one
`_resolve_retention` (DD-131), and an explicit path is still accepted.
`retention_layout: sharded` keeps its meaning and now buckets inside each kind
folder (`poses/0001/`). `dock -o DIR` makes `DIR` the run folder: `DIR/poses/`,
`DIR/ligands/`, `DIR/docking_summary.csv`.

**The prepared receptor is a file in the main folder, not a `receptor/` folder.**
It exists once per run, so by the same rule as the CSVs it sits beside them (next
to `receptor_autobox_cleaned.pdb`), under the engine's own names
(`receptor.pdbqt`; `receptor_rigid.pdbqt`/`receptor_flex.pdbqt` for flexible
docking; rDock's parameter files). AutoDock4's grid maps (`.map`, `.fld`, `.xyz`,
`.glg`, about ten files) are regenerable intermediates and are not copied, so they
do not clutter the results folder. A first version used a `receptor/` folder; the
owner asked for it to go.

**Every kind has an off switch on the command line.** The CLI could not turn off
what a YAML turned on: the override table forwards only values that are not
`None`, and `--keep-complexes false` would have been a folder named "false".
Each kind now has `--no-keep-…` (`--no-keep-complexes`,
`--no-keep-raw-docking-output`, `--no-keep-ligand-structures`,
`--no-keep-prepared-inputs`) writing `False` to the same destination.

**`ligands/` is its own key with a coupled default.** A pose is a PDBQT, which
carries no bond orders or stereochemistry; re-analysing it or handing it to MD
needs the 3-D SDF. So `keep_ligand_structures` unset means ON whenever poses or
complexes are kept, and OFF otherwise (keeping only docking inputs does not pull
it in). An explicit `false` is honoured, because the structure was only ever
generated temporarily and not keeping it is a legitimate choice, and it logs one
warning, at the single place the configuration is read (the YAML loader and the
direct CLI path share `_resolve_ligand_structures`), that kept poses then cannot
be re-analysed. It is a key of its own rather than part of `keep_prepared_inputs`
because researchers choose it independently: it is the common deliverable for a
SMILES library, while docking inputs are a specialist audit artifact.

**`ligands/` is complete, including an SDF the user supplied unchanged.** This
reverses DD-294. A multi-record library cannot be matched to a compound by file
name, so a `ligands/` folder with gaps would break `batch -l` and
`interactions` for exactly the compounds the user supplied themselves. The
owner's earlier "do not copy the same file" concern is met by the off switch
and by the folder being the one place the structure is kept, not by omission.
`_user_structure_unchanged` and its tests are removed.

**File names.** One stem per compound, decided once for the whole discovered
library by the coordinator (`run_engine/file_stems.py`) and carried on
`LigandCandidate.file_stem`, so no worker signature changed and a resume that
reads the same library reproduces the names. `stem = sanitize(id,
lowercase=False)`: case-preserving, because pose names round-trip into
`CompoundIdentity.from_docking_filename`, which is case-preserving (DD-185), and
so that one compound has one name in every folder. Identifiers are grouped by the
case-folded stem and every member of a group of more than one gets
`__<candidate_index>`; none keeps the bare name. That rule replaced a first
proposal of "suffix only the duplicates", which fails four ways found in review:
different IDs collide after sanitising (`CHEMBL 25`/`CHEMBL_25`) and after the
80-character cap, not only when equal; `Abc`/`abc` are one file on a
case-insensitive drive; a real ID such as `foo__3` can collide with a generated
suffix; and `ComplexWriter` writes with overwrite on, so a collision would be
silent. The final stems are checked unique case-insensitively and a library that
still collides is refused before any docking.

**Reading poses back.** `ColocatedLigandResolver` searches the pose's own
directory first (recursive, so output from before this change still resolves,
including a `chemistry/` sub-folder), then the `ligands/` folder next to the
`poses/` folder (one level further up when the poses are sharded). No flag is
needed: `interactions -d out/poses` and `batch -d out/poses --mode md` work as
before, which keeps the DD-185/DD-263 promise that `dock` output goes straight
to the next command. Re-analysis reports the file stem (`Abc__0`) as the
identifier.

**`--overwrite` and resume.** DD-255 proved ownership from the `<index>_<id>/`
directory shape, which a flat folder does not have. Ownership is now the file
NAME: a regular file matching the kind's pattern (`*_pose<N>_complex.pdb`,
`*_out.<ext>`, `*.sdf`, `*.pdbqt|dpf|sd|mol2`, or `NNNN/` shards holding only
those) is Dock2MD's and is removed; anything else, a per-compound folder from
an older version included, refuses the overwrite before anything is deleted,
across every kind folder. This is weaker than proof by shape: a file the user
puts in a kind folder under a matching name is removed, which is what DD-255
already said, that `--overwrite` owns the path it declares. Kind folders must be
separate: none may be nested in another or be the results folder, which the
exact-equality collision check did not catch. A resume adopts the layout already
on disk and never mixes flat and sharded in one folder (DD-270, rewritten for
files).

### Alternatives rejected

- `chemistry/` inside the pose folder (DD-296): a second copy of `ligands/`, and
  rDock discovery matches `*.sd` and `*.sdf` recursively, so it risks reading a
  structure as a docking output (inferred from source, not run).
- A pose index pointing at the user's library: no home for a generated structure
  when only poses are kept, and poses then depend on external files.
- Folding `ligands/` into `keep_prepared_inputs`: ties a common deliverable to a
  specialist one, and keeping inputs alone would still leave poses unreadable.
- A `file_stem` column in `interactions.summary.csv`, recommended in review as
  an exact compound-to-file map: not built. Names are recomputed from the
  library, which resume already requires to be unchanged, and it would touch the
  summary schema and its reader. Revisit if a compound-to-file map is needed.

### Consequences

This changes where `true` points (`raw_docking/` becomes `poses/`,
`prepared_inputs/` becomes `docking_inputs/`) and the shape under them, so
existing configurations that say `true` write to different folders; DD-131's
"backward compatibility: total" does not hold for retained-output locations. An
explicit path keeps working but now receives files, not compound directories.
Existing retained trees are not migrated. The three permanent YAML invariants
(templates load with only required inputs; active features are self-contained;
`[OFF]` blocks stay valid YAML) hold: the new key is in the schema and the
template carries it as an `[OFF]` line.

**Colab.** `colab/build_notebook.py:880-886` sets `keep_raw_docking_output` to a
poses folder that also holds the summary CSV, which the new overlap check
refuses, and its stages 4 and 5 read `<poses>/…` assuming the old shape. It is
maintained in the Colab dev mirror and is not changed here; it needs the
`dock -o` shape.

### Evidence and scope

Real runs through the package on this branch (5 ligands, 1A9U, vina, 8 workers):
all four folders hold 5 flat files and `TMPDIR` is empty afterwards; a library of
`Abc`, `abc`, `S0003`, `S0003` (same chemistry), `S0004` gives `Abc__0`,
`abc__1`, `S0003__2`, `S0003__3` and `S0004` identically in all four folders;
`interactions -d poses` re-analysed it to 59 rows, equal to the run's own 59, and
`batch -d poses --mode md` built the complexes, both with no flag; `--no-keep-
complexes --no-keep-raw-docking-output` beat a YAML that had everything on and
left only `docking_inputs/` and `receptor.pdbqt` in the main folder; `--no-keep-ligand-structures` left
poses and complexes, no `ligands/`, and one warning; sharded gave
`ligands/0000/…`; `--overwrite` over a finished run reproduced the same names;
with a stray `NOTES.txt` in `poses/` it refused, exit 1, deleting nothing; and a
run killed after two poses and resumed finished with the same names as an
uninterrupted run (5 poses, 5 complexes, 5 ligands).

Tests: `test_dd297_file_stems.py`, `test_dd297_keep_switches.py`,
`test_dd297_pose_chemistry_lookup.py`, and the rewritten retention, overwrite and
role tests.

Not done: an rDock or AutoDock4 run (the role split is covered at unit level for
their file sets); Windows/case-insensitive filesystems beyond the grouping rule;
the `file_stem` summary column.

## DD-298 — [IMPLEMENTED] A docked ligand outside Vina's reliable domain is flagged and recorded, never refused

**Date:** 2026-10-02
**Status:** **Implemented (draft PR, 2026-10-02).** Diagnostic only. `final_ranking.csv` does not carry the flags yet (see "Not done").

### Problem

A real screen (vina 1.2.5, exhaustiveness 8, box autoboxed from the co-crystal
ligand) redocked eritoran (MW 1314, 64 rotatable bonds) into TLR4/MD-2 at 5.41 A
RMSD, in about 20 minutes for one ligand, and nothing said the result should not
be trusted. Dock2MD computes MW, rotatable bonds and heavy atoms for the opt-in
property filter, but no part of docking, `run`, `validate-config` or the docs
tells a user that a ligand is outside the domain where the engine is reliable.
The only box check is that each edge lies in 8-50 A; nothing compares the ligand
to the box.

An Opus review (high effort, read-only) established what actually happens, so the
decision does not rest on a guess:

- It was not a silent truncation. Meeko 0.7.1 has no torsion cap: a 73-heavy-atom
  chain (69 RDKit rotatable bonds) was written as `TORSDOF 70` with 70 `BRANCH`
  records and no warning. Vina 1.2.5 has no torsion limit either; its only size
  message is a search-volume warning (> 27000 A^3). The search ran in full and
  could not succeed, so the defect is that it is silent, not that it is wrong.
- Search effort grows with flexibility (`heuristic = movable_atoms + 10*DOF`,
  `vina.cpp`), about six times that of a drug-like ligand at 64 torsions, which
  explains the run time. Exhaustiveness (independent runs) stays at 8.
- The 32-torsion limit belongs to AutoDock4 (`MAX_TORS`), not Vina.
- Meeko's `TORSDOF` and RDKit's rotatable-bond count differ, so the check keys on
  `TORSDOF`, read from the PDBQT the engine was given.

### Decision

Describe and record, do not refuse. `docking_reliability.py` computes, for each
ligand about to be docked by vina, smina or gnina, its `TORSDOF`, its longest
heavy-atom span, and the flags below. The repo rule "refuse, don't warn, when the
wrong RESULT survives" targets corrupted or misattributed results; here the pose
is a real search output that is merely less trustworthy, and refusing would block
legitimate exploratory docking of large ligands.

| Flag | Condition | Provenance |
|---|---|---|
| `flexible_ligand` | `TORSDOF` > 10 | Li, Leung & Wong 2014 (istar, PLoS ONE 9:e85678), PDBbind v2012 core set, N=201, 2 A criterion: Vina succeeded on 114/201, mean rotatable bonds 7.30 in successes and 10.82 in failures, "no greater than 10 ... has a higher chance to succeed". Read via the figure metadata. A trend, not a cliff. |
| `outside_benchmarked_torsions` | `TORSDOF` > 32 | **Judgement.** AutoDock4's hard limit and the top of Trott & Olson's 2010 test set (0-32, from a search snippet, unverified). Not a measured failure point; no source read gives a Vina success curve beyond about 20 rotatable bonds. |
| `ligand_exceeds_box` | longest heavy-atom span > largest box edge | **Judgement.** Conservative: a ligand can fold, so the prepared conformer's span is an upper bound on how compact it can get. |

There is deliberately no molecular-weight or heavy-atom threshold: the literature
read gives no basis for one, and torsions plus box fit cover the two mechanisms.
The thresholds are constants in `docking_reliability.py`, each with its source or
its "judgement" label next to it.

**Recording.** Per compound, three columns appended to `interactions.summary.csv`
(the established append-only convention): `torsdof`, `ligand_span_a`,
`docking_reliability_flags` (`;`-separated, blank = none), written for compounds
that docked, whether they ranked, produced no interactions, were gated, or were
docked in dock-only mode. Per run, `docking_reliability_flag_counts` in the run
manifest and ONE aggregated warning in the log, both counted from the whole
summary CSV so a resumed run includes what an earlier invocation docked. Absence
of the manifest field means nothing was flagged or the check does not apply, not
that every ligand was in-domain on another engine.

Engine scope is vina, smina and gnina. AutoDock4 is excluded: its torsion limit
is a hard 32 and what it does beyond that was not tested here, so it is not
assumed to behave like Vina.

### Not done, and why

- **`final_ranking.csv` does not carry the flags.** The ranking checkpoint
  (`ranking_state.jsonl`) has a hard schema match (`_RANKING_STATE_FIELDNAMES`),
  which DD-293 treated as a pinned invariant; adding a field breaks in-flight
  resumes and needs evidence, not argument. A ranked list therefore does not show
  a flag; join on `compound_id`/`candidate_index` with the summary CSV. Revisit
  if that proves a real gap.
- **No measurement of where Vina accuracy falls off by `TORSDOF`.** That needs
  redocking the PDBbind core set or CASF-2016 through `validate-docking`, binned
  by torsions (0-5, 6-10, 11-15, 16-20, 21-32, >32) at exhaustiveness 8 and 64,
  and would turn the 32 cutoff from judgement into evidence. Also unsettled
  whether eritoran failed on search or on scoring (score the crystal pose with
  `vina --score_only` and compare it with the best docked score).
- No hint to raise exhaustiveness when a flagged ligand is docked at 8, which
  Eberhardt et al. 2021 (Vina 1.2.0) recommend for macrocycles of about 20
  rotatable bonds.
- A diagnostic must not fail a docking: `assess_docking_reliability` never raises
  and an unreadable summary yields no counts, not a failed run.

### Evidence

Real run through the package (5 ligands, 1A9U, vina): the three long-chain fatty
acids were flagged `flexible_ligand` (`TORSDOF` 15, 16, 17), quercetin (6) and the
sterol (7) were not, each flag logged once per compound and once in aggregate
("3 of 5 docked compound(s) ..."), the three columns were populated in the summary
CSV, and the manifest recorded `{"flexible_ligand": 3}`. A real Meeko preparation
of a 73-carbon chain gave `TORSDOF` > 32 and both torsion flags
(`test_dd298_docking_reliability.py`, which asserts the embedding succeeded so it
cannot pass vacuously). Threshold boundaries (10, 11, 32, 33, 64), the box rule,
engine scope and failure tolerance are unit-tested.

## DD-299 — [IMPLEMENTED] OpenMM preparation adds the missing C-terminal OXT instead of crashing on a real deposit

**Date:** 2026-10-02
**Status:** **Implemented (draft PR, 2026-10-02).** Covers the apo and complex routes; the CHARMM-GUI route is deliberately not touched.

### Problem

Found by the OpenMM bug-finding campaign (`experiments/OPENMM_CAMPAIGN_2026-10/`,
finding F-2). `OpenMMPreparationBackend` strips every hydrogen and calls
`Modeller.addHydrogens`, which raises `No template found for residue N (XXX) ...
missing 1 C atom. Is the chain missing a terminal capping group?` for any protein
chain whose last residue has no `OXT`. Many RCSB deposits have none. Of the first
11 corpus systems prepared through `md prepare --engine openmm` on CPU, 7 failed
this way (3HTB x4, 1IEP, 4EY7, 1OYT), and every system whose input carried an OXT
(1RA2, 1HXW) prepared. GROMACS accepts the same files because `pdb2gmx` builds the
terminus.

It was reported as an unhandled `ValueError` traceback with OpenMM's own text and no
Dock2MD guidance, so it counts as a crash, not a refusal. It had been seen before:
the earlier VAL-003 (GLN273) and VAL-005 (PHE255) OpenMM runs died on it while their
wrapper logs said `exit 0`. DD-283/284 fixed only the two shipped example receptors
by adding the OXT to the files, which left the backend defect in place.

### Decision

Add the OXT in the backend, not in the user's file. `_cap_missing_c_terminal_oxt`
runs right after the hydrogens are stripped, on the apo and complex routes. For each
protein chain whose last residue has C, CA and O and none of `OXT/OT1/OT2/O1/O2`, it
adds an `OXT`, bonded to C, placed trigonally in the CA-C-O plane at 0.125 nm.

- **Only the terminal oxygen.** Missing side-chain atoms and missing residues are not
  repaired; a PDB cannot be assumed to want that (DD-154).
- **Not silent.** The cap is logged and written to `prep/terminal_caps.json`
  (`added_oxt: [{chain, resname, resid}]`), and the file exists only when something
  was added. `PreparationProvenance` is frozen (DD-079), so the record sits beside
  the system it changed rather than inside the frozen type.
- **No new dependency.** `pdbfixer` is not declared in any environment file, so using
  it would have changed the DD-159 profile. The geometry is a few lines.
- **The topology is rebuilt, not appended to,** because `Atom.index` must equal
  iteration order and the OXT belongs directly after its own residue.
- **CHARMM-GUI route untouched.** A CHARMM-GUI job arrives already terminal-patched.

### Not done

- The CHARMM-GUI route is not covered, because nothing there has been seen to fail.
- N-termini are not handled; none has failed (amber14 accepts a bare N-terminal
  residue and `addHydrogens` builds the charged amine).
- Chain gaps and missing side-chain atoms (VAL-011) are a separate matter.

### Evidence

`tests/unit/test_openmm_terminal_oxt.py` (4 tests, about 12 s): removing the single OXT
from the 1YET fixture and rebuilding it places the new atom within 0.5 A of the crystal
OXT with a 120 degree O-C-OXT angle and a 0.125 nm bond; atom indices match iteration
order; an existing OXT is left alone; and `prepare_apo` on the OXT-less receptor
fails on `origin/main` (`573f175`) with the error above and prepares with the fix,
writing the sidecar. Through the package, `dock2md md prepare --engine openmm` on the
six corpus systems that crashed (3HTB apo, 3HTB + JZ4 with GAFF2 and OpenFF, the
3HTB PDB-REDO complex, 1IEP + imatinib, 4EY7 + donepezil) now exits 0 and each
sidecar names the capped residue (ASN163, ASN163, ASN163, ASN163, GLN498, ALA542).
Preparation only: no MD has yet run on these.

## DD-300 — [IMPLEMENTED] A visible `ff_dir: null` is accepted on engine: openmm's CHARMM-GUI routes, like an omitted key

**Date:** 2026-10-02
**Status:** **Implemented (draft PR, 2026-10-02).**

### Problem

Found by the OpenMM bug-finding campaign (`experiments/OPENMM_CAMPAIGN_2026-10/`,
finding F-1). `md_charmm.yaml` ships `force_field.charmm36.ff_dir` with a value, and
DD-167 section 8 says a visible `null` must equal omission so a user can switch the
template to another route by nulling the keys that route does not use. For the
CHARMM-GUI inputs on `engine: openmm`, `ff_dir` is not used (OpenMM reads the job's own
`rtf`/`prm` and the bundled `charmm36.xml`), so a user switching the template to that
route nulls it. The loader then refuses the config:

```
Unknown key(s) ['ff_dir'] in 'force_field' section.
Expected one of: ['family']
```

Omitting the key instead of nulling it loads fine, so the value is not the problem, only
its presence. The sibling keys (`ligand_name`, `cgenff_charmm2gmx_script`, `err_path`)
were fixed for exactly this by DD-251; `ff_dir` was missed because it is copied by a
different line.

### Cause

On the CHARMM-GUI branch of `_normalize_dd167_vocabulary` (`md_workflow_config.py`),
`_copy_present(chosen, translated, {"ff_dir": "ff_dir"})` deliberately preserves an
explicit null. On `engine: openmm`, `_reject_unknown("force_field", ff_section,
_FORCE_FIELD_CHARMM_KEYS)` then tests key presence against a set that has no `ff_dir`.
The message is also misleading: it lists the legacy layout's `family`, not the key the
user can safely write.

### Decision

On the CHARMM-GUI branch, copy `ff_dir` only when it is not null. An absent key is what
the rest of the loader already treats as "not given": on `engine: openmm` nothing needs
it, and on `engine: gromacs` the existing "`force_field.ff_dir` is required" refusal
still fires, identically for null and for omission. A live `ff_dir` on OpenMM is still
passed through and still refused as before.

### Not done

- The "Expected one of" text still names only the legacy-layout key. It is correct for a
  genuinely unknown key and was not changed here.

### Evidence

`tests/unit/test_md_dd167_vocabulary.py` (4 new tests, both CHARMM-GUI routes): on
`engine: openmm`, `ff_dir: null` loads and yields the same config as omission; on
`engine: gromacs`, `ff_dir: null` still raises the `force_field.ff_dir` requirement. On
`origin/main` (`573f175`, and the same source on `7c4cca8`) the two OpenMM tests fail with
the error above and the two GROMACS tests pass, so the change does not touch GROMACS.
Through the package, `dock2md validate-config --kind md` on the campaign's VAL-007
CHARMM-GUI config with `ff_dir: null` exits 1 before and 0 after.

## DD-301 — [IMPLEMENTED] OpenMM honours `protocol.constraints` and `protocol.advanced.cutoff_nm` instead of accepting and ignoring them

**Date:** 2026-10-02
**Status:** **Implemented (draft PR, 2026-10-02).** The default cutoff is deliberately unchanged (see "Not done").

### Problem

Found by the OpenMM bug-finding campaign (`experiments/OPENMM_CAMPAIGN_2026-10/`,
findings F-3 and F-4), first from a code read and then measured through the package.
Every OpenMM `createSystem` call hard-coded `constraints=HBonds` and a 1.0 nm cutoff, and
`_CONSTRAINT_MAP` was defined but never used, although the module docstring says the
setting is honoured. The orchestrator never passed either value to the preparation
backend, which is where the `System` is built.

Measured on VAL-002 (3HTB + JZ4, GAFF2) with `md prepare --engine openmm`, reading the
serialized `prep/system.xml`:

| Config | Constraints in the System | Cutoff |
|---|---|---|
| default (h-bonds) | 58,130 | 1.0 nm |
| `constraints: all-bonds`, `timestep_fs: 4.0` | 58,040 (same mode, not more) | |
| `advanced.cutoff_nm: 1.2` | | 1.0 nm |

The `all-bonds` case matters most. The config validator requires
`constraints: all-bonds` for any timestep above 2 fs, so a user who follows that rule
got a 4 fs simulation with only X-H bonds constrained and nothing said so. The run exits 0
and the wrong result survives, which is the "refuse, don't warn" class.

### Decision

Honour both, with the smallest plumbing. `OpenMMPreparationBackend` takes `constraints`
(default `h-bonds`, mapped through the existing `_CONSTRAINT_MAP`) and `cutoff_nm`
(default 1.0 nm) and uses them at all three sites: the apo `createSystem`, the complex
`SystemGenerator`, and the CHARMM-GUI `createSystem`. `_build_preparation_backend` passes
them from `config.protocol`, so `md run` and `md prepare` both get them. An unknown
`constraints` value and a non-positive cutoff are refused when the backend is built.

`execution_policy.py` (frozen) is not touched: the plan already carries these values to
the simulation side, and the preparation side reads the raw `config.protocol` dict.

### Not done

- **The default cutoff is still 1.0 nm,** not each force field's own value (DD-136: GAFF2
  1.2, OpenFF 0.9 with switching, CHARMM 1.2 with force-switch). Changing it moves every
  OpenMM result, so it is a separate decision. A CHARMM run on OpenMM still gets no
  force-switch distance.
- The other protocol keys the code read found ignored on OpenMM (`tcoupl`, `pcoupl`,
  `tau_t_ps`, `tau_p_ps`, `compressibility_bar`, `emtol_kj_mol_nm`,
  `energy_output_interval_ps`) are not addressed and not yet probed. They ship as visible
  defaults in the template, so refusing on presence would break every OpenMM run; refusing
  only non-default values needs its own design.
- The realised constraints and cutoff are not recorded in `PreparationProvenance` (frozen,
  DD-079); they are readable from `prep/system.xml`.

### Evidence

`tests/unit/test_dd301_openmm_constraints_cutoff.py` (11 tests): on a real small
preparation, `all-bonds` adds more than 500 constraints over the default, `cutoff_nm: 1.2`
yields a 1.2 nm `NonbondedForce` with the constraint mode unchanged, and the defaults are
unchanged. Bad values are refused. The YAML reaches the backend through the real
`load_md_workflow_config` and `_build_preparation_backend`, not just the constructor. The
"before" numbers in the table above were measured on unfixed source (`573f175`).

## DD-302 — [IMPLEMENTED] An OpenMM receptor with missing atoms is refused with the residue named, not a raw `ValueError`

**Date:** 2026-10-02
**Status:** **Implemented (draft PR, 2026-10-02).** Fixes the crash only; late detection and chain gaps are not covered (see "Not done").

### Problem

Found by the OpenMM bug-finding campaign (`experiments/OPENMM_CAMPAIGN_2026-10/`,
finding F-5). VAL-011 (1OYT, thrombin) has an arginine cut back to CB (`REMARK 470`). On
`engine: openmm`, `md prepare` ran for 1,353 s (almost all of it ligand parameterisation) and then died in
`SystemGenerator.create_system` with

```
ValueError: No template found for residue 96 (ARG). The set of heavy atoms matches ALA,
but the residue is missing 1 H atom. You may be able to add it with Modeller.addHydrogens()...
```

That is a crash (an unhandled exception and a traceback), not a refusal, and it is hard to
act on: the index is OpenMM's 0-based position, not the deposit's residue number (96 versus
the real residue), the cause is not named, and the suggestion to call `addHydrogens` is
misleading because the backend already does. GROMACS refuses the same input cleanly (DD-154:
`pdb2gmx` names the missing atom).

### Decision

`_explain_receptor_template_failures` wraps the six calls that can raise this (`addHydrogens`
and `createSystem`/`create_system`, on the apo, complex and CHARMM-GUI routes) and re-raises
as `PreparationError`. The message names the residue by chain and deposit number, repeats
OpenMM's own reason minus the misleading hint, says the likely cause (missing atoms: look at
`REMARK 470` and `REMARK 465`), and says what Dock2MD does and does not repair (only a
terminal OXT, DD-299; never side-chain atoms or residues). The original exception stays as
`__cause__`. A `ValueError` that is not a template failure passes through untouched.

No repair is attempted: DD-154 has not selected a completion strategy, and silently inventing
side-chain atoms would be the wrong default.

### Not done

- **Late detection.** The refusal still comes after ligand parameterisation, because on the
  complex route the receptor is only derived inside stage 3, so a user with a slow ligand
  waits for it before learning the receptor is unusable. Checking earlier means reordering the
  orchestrator, which is outside this change and needs its own decision.
- **Chain gaps are not detected.** A `REMARK 465` gap is a different and worse defect: OpenMM
  bonds across it silently (campaign finding F-7, with measurements). This entry does not
  address it, and it will not be reached for a receptor that fails here first.

### Evidence

`tests/unit/test_dd302_openmm_receptor_template_refusal.py` (3 tests): truncating a real
arginine in the 1YET fixture to CB reproduces the VAL-011 signature on unfixed source
(`ValueError: ... residue 35 (ARG) ... matches ALA`) and now raises `PreparationError` naming
`ARG 36 (chain A)`, `REMARK 470` and `DD-154`, with the `ValueError` kept as `__cause__`; an
unrelated `ValueError` is not swallowed; an intact receptor still prepares. Through the
package, `dock2md md prepare --engine openmm` on that receptor exits 1 with a traceback
before and exits 1 with no traceback and the named residue after.

### Addendum (2026-10-03) — the 1,353 s figure was inflated by CPU contention

The Problem section above says the VAL-011 `md prepare` "ran for 1,353 s (almost all of it ligand
parameterisation)" and the Not-done section treats waiting for it as a real cost. The figure is true of
that run but misleading about its cause: the local sweep was running two `sqm` processes at once, each
using all 14 OpenMP threads of a 14-core machine, so both ran far slower than either would alone.

Re-run alone, with 4 threads, on merged `main` (through the package, `md prepare --engine openmm`),
VAL-011 ends in 55 s and VAL-010 in 50 s, each by the DD-303 gap refusal. So the refusal does come after
ligand parameterisation, but that costs about a minute on a normal host, not twenty. The decision is
unchanged; the late-detection item in "Not done" is a much smaller problem than stated. Timings taken
with two parameterisations at once are not evidence of how long one takes.

## DD-303 — [IMPLEMENTED] OpenMM refuses a receptor with a missing-residue gap instead of bridging it with a stretched peptide bond

**Date:** 2026-10-02
**Status:** **Implemented (draft PR, 2026-10-02), on the project owner's decision.** OpenMM only; GROMACS is untouched (DD-154).

### Problem

Found by the OpenMM bug-finding campaign (`experiments/OPENMM_CAMPAIGN_2026-10/`, finding F-7)
while fixing F-5, whose crash had been hiding it. OpenMM's `PDBFile` joins consecutive residues
of a chain with a peptide C-N bond whatever their distance, so a `REMARK 465` gap (residues the
deposit does not model) becomes a stretched bond that survives into the `System`. Nothing in
Dock2MD checks for it.

Measured, through the package and on real files:

- The corpus 1OYT input (VAL-011): chain H residue 147 is bonded to 150 across 6.97 A. It is
  the only inter-residue C-N bond over 2 A among 279.
- A real receptor (the 1YET fixture) with chain A residues 100-105 removed:
  `dock2md md prepare --engine openmm` exited 0 with no message, and the built `System` held a
  harmonic bond C99-N106 with equilibrium length 1.33 A and k = 410,032 kJ/mol/nm^2 between
  atoms 13.36 A apart, about 3e5 kJ/mol of strain at step 0, which minimisation resolves by
  pulling the chain together.

This is a wrong result that survives with exit 0, the worst class found in the campaign. DD-154
documents the same defect for GROMACS (`pdb2gmx` bridges gaps silently) and deliberately selected
no strategy.

### Decision

Refuse, naming the gap (the project owner's choice, 2026-10-02, from refuse / break the chain /
document only). `_refuse_bridged_chain_gaps` runs right after the hydrogen strip on all three
routes (apo, complex, CHARMM-GUI), before ligand work or any costly step. It looks at every
inter-residue C-N bond and refuses if any is longer than 0.2 nm (a real one is 0.133 nm), listing
each as `chain A THR 99 -> LYS 106 (13.4 A)` with the likely cause (`REMARK 465`) and the two
ways out: complete the loop with a modelling tool, or give each fragment as its own chain (a `TER`
record between them, which `PDBFile` does not bridge).

Only C-N pairs are examined, so disulfides, glycan links and ligand bonds are unaffected. Nothing is
repaired and no chain is split on the user's behalf.

### Corpus consequence

Scanning every corpus receptor input with the helper: no gap in VAL-001/002/003/004/005/006/012/
013/014/015 (so the earlier OpenMM runs of VAL-004 and VAL-006 are not affected), but:

- **VAL-011 (1OYT)**: chain H THR 147 -> GLY 150 (7.0 A).
- **VAL-010 (4EY7)**: two, chain A PRO 258 -> ASN 265 (7.1 A) and ASP 494 -> PRO 498 (4.0 A).

VAL-010 therefore stops being preparable on OpenMM until its gaps are modelled or split. Whether the
GROMACS VAL-010 runs carry the same two bridged bonds has NOT been checked here; DD-154 reports that
`pdb2gmx` bridges gaps, so it is worth checking before those results are relied on.

### Not done

- GROMACS is unchanged: it still bridges gaps (DD-154), so OpenMM now refuses what GROMACS accepts.
- No gap handling beyond refusal (modelling the loop, or splitting the chain automatically).
- The 0.2 nm threshold is a judgement, not a measured boundary; it sits well above the real 0.133 nm
  and well below the shortest gap seen (4.0 A).

### Evidence

`tests/unit/test_dd303_openmm_chain_gap_refusal.py` (5 tests): the real tracked 1OYT input is refused
naming chain H 147 and 150 at 7.0 A; an intact receptor is accepted; a real receptor with a 6-residue
gap is refused at the start of `prepare_apo` (no `system.xml` written); the same receptor with a
`TER` at the gap is accepted by the check; and that `TER` receptor then prepares end to end, the new
C-terminus getting its OXT (DD-299), which verifies the way out the refusal message recommends. Through the package, `md prepare --engine openmm` on the gap receptor
exits 0 and builds `system.xml` before, and exits 1 with no traceback and no `system.xml` after.

### Addendum (2026-10-03) — VAL-010 and VAL-011 on merged `main`

Through the package on merged `main`, `dock2md md prepare --engine openmm` refuses VAL-010 in 50 s
(`chain A PRO 258 -> ASN 265 (7.1 A); chain A ASP 494 -> PRO 498 (4.0 A)`) and VAL-011 in 55 s
(`chain H THR 147 -> GLY 150 (7.0 A)`), each with exit 1 and no traceback. Before DD-303, VAL-010 was
prepared with exit 0 in 307 s (with DD-299 applied) while carrying both bridged gaps, and VAL-011 crashed
with a traceback (DD-302).

### Addendum (2026-10-10) — the CHARMM-GUI route: the refusal holds, the `TER` way out does not

The real CHARMM-GUI job for 4EY7 (`charmm-gui-8471736604`) is refused on OpenMM, correctly: CHARMM-GUI's own
PSF bonds across both gaps. The slow test that had prepared it since DD-090 failed from this DD onward unseen
(the fixture is untracked, so CI skips it); it is now a refusal test, and the four-stage and DD-125 coverage moved
to the gap-free 3HTB job (DN-033, EV-BENCH-255). The `TER` remedy this DD recommends was verified on the apo
route only. On the CHARMM-GUI route a `TER`-split copy of the job fails next, in `addHydrogens`, at the new
C-terminus PRO 258 (no OXT is added on this route, and the message names amber14). The likely way out there,
re-running CHARMM-GUI with the residues modelled, was not tried. Recorded in DN-033; no code changed.

## DD-304 — [IMPLEMENTED] `dock2md doctor` creates a real OpenMM GPU context and reports a CUDA platform that is registered but unusable

**Date:** 2026-10-02
**Status:** **Implemented (draft PR, 2026-10-02), on the project owner's decision** (doctor check plus a docs note; no change to the environment files).

### Problem

Found by the OpenMM bug-finding campaign (`experiments/OPENMM_CAMPAIGN_2026-10/`, finding F-6)
on a fresh GCP L4 host (driver 580.178.04, CUDA 13.0). `conda env create -f
environment-md-openmm.yml` resolved `cuda-version 13.4`, because the file does not constrain it
(nvrtc 13.4, openmm 8.5.2 `py312ha28768a_0`). OpenMM listed `Reference, CPU, CUDA, OpenCL`, but
creating a CUDA context failed:

```
CUDA: Error loading CUDA module: CUDA_ERROR_UNSUPPORTED_PTX_VERSION (222)
```

OpenMM's runtime-compiled kernels, built by NVRTC 13.4, use a PTX version the 13.0 driver cannot
load. `dock2md md run --device gpu` then correctly refused (DD-261 held: loud, no silent CPU
fallback), but `dock2md doctor` printed `[OK] python: openmm` and nothing about the GPU, so the first
sign of trouble was a failed run. It is the same family as the Colab "CUDA pin" finding, on an
ordinary GPU host. Pinning `cuda-version=12.9` fixed it (a real CUDA context on the L4 afterwards).

### Decision

`doctor` gains one row, `openmm: GPU platform (CUDA/HIP) can create a context`, shown only when
OpenMM imports and a CUDA or HIP platform is registered (so a CPU host sees nothing new). It builds a
real one-particle `Context` on that platform, the step that fails. `OK` prints the device name;
`BROKEN` prints OpenMM's error and the fix: read the driver's CUDA version from `nvidia-smi` and
`conda install cuda-version=<that or lower>` in the environment (12.9 worked for a CUDA 13.0 driver),
or use `--device cpu`. `docs/INSTALL.md` gets the same note.

The row is informational and never changes `doctor`'s exit code, like the DD-280 Open Babel row: a
CPU-only MD user on a machine with a broken GPU stack is legitimate.

The environment YAML is left alone, as decided. A pin that is right for driver 580 is wrong for an
older or newer driver, which is also why the Colab notebook needed per-runtime handling.

### Not done

- New installs still resolve an unconstrained CUDA toolkit; the user now finds out from `doctor`
  instead of from a failed run, but still has to run the `conda install`.
- `--device auto` on such a host was not exercised; whether it silently runs on CPU is unverified.
- Only CUDA and HIP are checked, as in DD-261; OpenCL is not.
- `cuda-version=12.9` is the only fix verified, on one driver. The row says "that or lower" and
  names 12.9 as the case that worked.

### Evidence

`tests/unit/test_dd304_doctor_openmm_gpu.py` (6 tests) uses a fake `openmm` module, since the suite
has no GPU: no row on a CPU host or without OpenMM; `OK` with the device name; `BROKEN` for the exact
failure text captured on the VM, with `nvidia-smi`, `cuda-version` and `--device cpu` in the advice;
and `doctor` exits 0 when only the GPU row is broken. On a CPU host the real `dock2md doctor` shows no
GPU row. The failing configuration itself was not reproduced a second time (the VM environment is
already pinned); the message in the test is the one logged by the failed run.

## DD-305 — [IMPLEMENTED] OpenMM trajectory analysis identifies the ligand in the system the backend built, instead of re-detecting it with the input-structure detector

**Date:** 2026-10-03
**Status:** **Implemented (draft PR, 2026-10-03).**

### Problem

Found by the OpenMM bug-finding campaign (`experiments/OPENMM_CAMPAIGN_2026-10/`, finding F-8), on the
first GPU pass of VAL-004 (1RA2, folate). The 1 ns simulation completed (EM, NVT, NPT and a 100-frame
production trajectory), then the analysis step failed and the run exited 1:

```
ERROR: Dock2MD failed: No automatic ligand candidate found in '.../prep/system.pdb'.
Every HETATM residue considered was excluded:
  9833 water molecule(s) excluded
  4:NA:1: excluded (metal ion) ...
```

`prepare_openmm_trajectory` found the ligand with `detect_ligand_residue`, the BioLiP-based detector
that exists to pick a ligand out of a *crystallographic input* and so excludes known additives and
cofactors. FOL is on that list, which is exactly why VAL-004 needs an explicit `ligand.resname` (DD-109).
The user's selector was honoured for preparation and parameterisation and then dropped: nothing in the
OpenMM analysis path ever received it. This is the "selector defects have two halves" failure again, in
a consumer nobody audited. Any OpenMM run whose ligand the detector excludes completes the simulation
and then fails, so the compute is spent and no analysis is produced.

### Decision

Find the ligand structurally. The system analysed here is one the backend built itself: protein, the one
ligand it merged in, water and counter-ions (heteroatoms are stripped from the receptor, and a metal the
model cannot represent is refused earlier, DD-201). `_prepared_ligand_residue_name` returns the one
HETATM residue name that is not solvent or an ion the backend can add (`HOH`, `WAT`, `SOL`, `NA`, `CL`, `K`
and their force-field spellings). Anything other than exactly one is refused, listing what was found; it
never guesses. No selector needs to be plumbed through `AnalysisEngine`, and a chain-qualified selector
cannot disagree with OpenMM's renumbering of the merged residue.

The GROMACS analysis path is unchanged: it reads the ligand name from the ligand's own `.itp`, so it
never used the detector on a built system.

### Not done

- `detect_ligand_residue` itself is untouched; it is right for input structures.
- Multiple ligands are still not supported on OpenMM, so "exactly one" is the correct contract, and a
  second HETATM species is reported rather than picked from.
- The residue-name list for ions is the set the backend writes today; a new ion species would need to be
  added there. An unlisted ion would be reported as a second candidate, not silently chosen.

### Evidence

`tests/unit/test_openmm_trajectory_preparation.py` (6 tests): a system with `FOL` is resolved to `FOL`,
and the same file is shown to be refused by `detect_ligand_residue` (so the reproducer is real); `RIT` and
`STR` with `K` and `CL` are handled; no ligand and two ligands are refused with the names listed. Before
the fix, VAL-004 on the GPU VM completed its simulation and then failed in analysis as quoted above.

## DD-306 — [IMPLEMENTED] OpenMM reuses a prepared system that already exists for identical inputs, so `--resume` stops replacing it under a finished trajectory

**Date:** 2026-10-03
**Status:** **Implemented (draft PR, 2026-10-03).** Fixes resume and makes re-preparation idempotent; it does not make OpenMM preparation deterministic.

### Problem

Found by the OpenMM bug-finding campaign (`experiments/OPENMM_CAMPAIGN_2026-10/`, finding F-9), while
verifying DD-305 on the GPU VM. VAL-004's simulation had completed, and only its analysis had failed
(DD-305). Re-running with `md run --resume` on a copy of that workspace printed
`[3/6] System preparation ... done (124.3 s)`: **resume re-ran preparation**. Then
`[4/6] Molecular dynamics (resuming after 4 completed stage(s)) ... done (2.9 s)` skipped the finished
stages, and the analysis failed:

```
The topology and DCD trajectory files don't have the same number of atoms!
Topology number of atoms 50914
Trajectory: .../sim/production.dcd Number of atoms 51394
```

Checksums before and after: `prep/system.pdb` and `prep/system.xml` both changed, `sim/production.dcd` did
not. The pair no longer matched.

The cause is that `Modeller` is not deterministic. Three preparations of one receptor (the 1YET fixture,
no ligand) gave three different systems, 33,705 / 33,761 / 33,764 atoms, so even the number of waters
differs; hydrogen placement varies as well as solvation. Seeding Python's `random` and NumPy did not make
it reproducible, so the randomness is not reachable from outside. Re-preparing is therefore never a way to
get the same system back.

The failure above was loud only because the atom counts happened to differ. A resume into a stage
checkpoint loads that checkpoint into whatever system was just built, and a count that happens to match
would be accepted. The experiment used a copy of the workspace; resuming in place would have overwritten
the original run's `system.pdb` and `system.xml`.

### Decision

A system that exists for identical inputs is the system, and is reused.

- `_input_fingerprint` digests everything that determines the built system: the route's own inputs
  (receptor file bytes; for a complex, the ligand's mol block with coordinates, its force-field family,
  net charge and resolved small-molecule force field; for CHARMM-GUI, every job file read), the solvation
  record and its OpenMM realisation, and this backend's protein force-field files, constraints, cutoff and
  the OpenMM version.
- `_write_prepared_system` writes `prep/prepared.json` last (fingerprint, net charge, ions added,
  resolved solvation, force-field labels), so an interrupted preparation never leaves a record vouching for
  half-written files.
- `prepare_apo`, `prepare` and `prepare_charmm` compute the fingerprint before any costly step and return
  the earlier `PreparedSystem` when `system.xml`, `system.pdb` and a matching record exist. The complex
  routes re-attach the ligand parameters the caller passes in, which are cheap and deterministic.
- When the fingerprint differs, or the record or either file is missing or unreadable, the record and any
  stale `terminal_caps.json` are removed before the rebuild starts.

It lives entirely in the OpenMM backend. The orchestrator and `md_resume.py` are untouched, and so is
`execution_policy.py`.

### Not done

- **OpenMM preparation is still non-deterministic.** Two fresh workspaces still get different systems, and
  replicas that each prepare separately differ. Replicas within one `run` reuse a single preparation, as
  before.
- **Reuse is by workspace.** It does not help a user who deletes `prep/` and re-runs.
- **A mid-stage resume** was not exercised end to end here. The mechanism (the same files are loaded)
  covers it, but the checkpoint-into-system pairing is verified only through the finished-stages path.
- The input fingerprint covers what the backend reads. If a future input is added to a route and not to its
  fingerprint, a changed value would be reused silently; the three fingerprint sites are the place to look.

### Evidence

`tests/unit/test_dd306_openmm_reuse_prepared_system.py` (9 tests, real preparations of the 1YET fixture):
two fresh workspaces differ (skipped, not failed, if OpenMM ever becomes deterministic); preparing twice in
one workspace returns byte-identical `system.pdb` and `system.xml` and the same provenance; a changed solvation
distance, or an edited receptor, rebuilds; a missing or corrupt record, or a missing `system.pdb`, is not
trusted and is rebuilt; a stale record is removed before a rebuild; and the ligand topology the caller passes
is re-attached on reuse. Through the package, VAL-004's complex route is re-run on the GPU VM after the merge
(see the campaign findings).

## DD-307 — [IMPLEMENTED] `dock --engine rdock` runs `rbdock` from the receptor workspace, so the receptor files it was prepared with are the ones it finds

**Date:** 2026-10-03
**Status:** **Implemented (draft PR, 2026-10-03).** Fixes every rDock ligand failing in `dock`; does not change what rDock computes.

### Problem

Found in the Colab dev mirror (F-30). `dock --engine rdock` failed for every ligand at `docking_execution`:
`Error opening <env>/share/rdock-2013.1-1/data/receptors/receptor.prm`, then "0 of N ligand(s) were
successfully docked". It is present on `v0.2.0` and `0e6c22c`, so it predates DD-294..298.

`RDockRunner.prepare_receptor` writes `receptor.prm`, `receptor.mol2` and `receptor.as` into the receptor
workspace (`dock2md_run_receptor_*`). `RDockRunner.execute` ran `rbdock -r receptor.prm` with
`cwd=workspace`, the per-ligand folder (`dock2md_run_ligand_*`). rbdock resolves a bare file name against its
cwd and then against its own bundled data directory, found no `receptor.prm` in the ligand folder, and fell
back to the bundled path. The prm also names `receptor.mol2` and `receptor.as` by bare name, so passing only
an absolute `-r` would have moved the failure one file along.

The existing rDock tests prepared the receptor and the ligand in one shared folder, where the bare names
resolve. Nothing exercised the split the real pipeline always has.

### Decision

`execute` runs rbdock with `cwd` set to the receptor workspace (the parent of the prepared `receptor.prm`),
and passes the ligand (`-i`) and the output root (`-o`) as absolute paths, so the output still lands in the
ligand's workspace. The receptor workspace is only read, so concurrent ligands share it safely.

Rejected: rewriting `receptor.prm` to hold absolute paths. It would make the prm, which is a preserved
artefact, machine-specific, and the cwd change fixes all three files with no change to what is written.

### Not done

- `dock` exiting 0 when nothing docked was reported for `v0.2.0` in F-30. It is already fixed: `b216a3c`
  (2026-08-31, in `v0.3.0-rc.1` onward) makes `dock` exit 1 with "0 of N ligand(s) were successfully docked",
  covered by `tests/unit/test_cli_dock_command.py`. Re-checked on this branch with a library whose every
  ligand fails preparation: exit 1 for both `--engine rdock` and `--engine smina`. Only `v0.2.0` is affected.
- The other rDock tests (`test_rdock_runner.py`, `test_autobox_execution.py`) still use one shared folder.
  They are not wrong, but they cannot catch this class of defect.

### Evidence

`tests/integration/test_rdock_runner.py::test_real_rdock_execution_with_separate_receptor_and_ligand_workspaces`
(real rbdock 2013.1, separate receptor and ligand folders) and
`tests/integration/test_rdock_dock_cli.py` (the real `dock` command, two ligands). Both fail on the
unfixed `execute` with the F-30 error and pass with the fix. The F-30 reproduction (3HTB example receptor,
`--box-center 22.71 -25.26 -3.28 --box-size 20 20 20`, three small ligands) docks 3 of 3.

## DD-308 — [IMPLEMENTED] OpenMM trajectory analysis places the chains of a multi-chain protein, and the ligand, at their minimum images before any analyzer reads the trajectory

**Date:** 2026-10-03
**Status:** **Implemented (draft PR, 2026-10-03).** Multi-chain proteins only; single-chain systems are untouched.

### Problem

Found by the OpenMM-vs-GROMACS benchmark of the bug-finding campaign
(`experiments/OPENMM_CAMPAIGN_2026-10/`, finding F-10). Eight of nine paired systems agreed with their GROMACS
1 ns reference (backbone RMSD within about 0.01 nm, Rg within 1 to 4 percent, per-residue RMSF profiles
correlating at r = 0.81 to 0.91). VAL-006, the HIV-1 protease homodimer, did not: OpenMM's final backbone
RMSD was 3.23 nm against GROMACS' 0.125 nm, its mean RMSF 0.666 nm against 0.071 nm, and the RMSF profile
correlated at r = -0.19. The run exited 0.

Measured on the real trajectory (`production.dcd` with `system.pdb`, box edge 93.6 A):

- the two chains' centres were 75.3 A apart on frame 0 (a bound dimer is about 22 A, which was also the
  minimum seen), more than half a box apart in 95 of 100 frames, with frame-to-frame jumps of up to 55 A;
- the ligand was up to 47.8 A from the protein's centre, so it had left in another image as well.

OpenMM's `DCDReporter` wraps by molecule, and each chain of a protein is its own molecule, so a dimer's chains
land in different periodic images. `prepare_openmm_trajectory` passed that straight to the analyzers. Every
whole-protein analysis (RMSD, RMSF, PCA, covariance, DCCM) and every ligand-distance analysis was an artifact.
DD-129 re-centres on the protein for PLIP only, and does not help when the protein itself is split. GROMACS
handles this with `trjconv -pbc cluster` (DD-223); the OpenMM path never got an equivalent.

### Decision

For a protein with more than one chain, write a processed trajectory in which the chains are whole together, and
point the analyzers at it. `_write_chains_whole` places each chain, as a rigid unit, at the minimum image (box
vector, triclinic boxes included, via MDAnalysis `minimize_vectors`) of its nearest already-placed neighbour,
choosing the next chain greedily by distance, and places the ligand at its minimum image next to the nearest
chain. Waters and ions are left exactly as written, because the water-site analysis (DD-224) needs them. The
output is an XTC (it stores each frame's time, as the GROMACS path's output does) named
`production_chains_whole.xtc` in `<workspace>/trajectory`; the structure file is unchanged because the atoms are.
The AnalysisEngine passes that workspace, as it already did for GROMACS.

A single-chain protein is not touched, so its results and run time are unchanged.

### Not done

- **Chains are clustered by centre distance to the nearest placed chain.** For a large oligomer whose extent
  approaches half the box, a chain's nearest placed neighbour could be across a boundary from where a human would
  place it; for dimers and similar small assemblies this is exact. Not exercised on an oligomer larger than a dimer.
- **A chain that is itself broken across the box** is not repaired; OpenMM's per-molecule wrapping keeps each chain
  whole, which is what this relies on.
- Multiple ligands are still unsupported on OpenMM, so only the one ligand is placed.
- Previously run OpenMM analyses of multi-chain systems are wrong and must be re-run; none of the corpus' existing
  OpenMM runs other than the campaign's VAL-006 is known to be multi-chain.

### Evidence

`tests/unit/test_dd308_openmm_multichain_whole.py` (6 tests, synthetic systems): split chains and ligand are brought
back together in a cubic and in a dodecahedron-like triclinic box; each chain keeps its internal geometry; waters
are not moved; a single-chain protein is left alone and writes nothing; and a multi-chain protein gets the file in
the workspace with the structure and selections unchanged.

On the real VAL-006 trajectory (through the new function, 1.5 s for 100 frames): the chain-chain distance goes from
22 to 78 A to 22.0 to 23.2 A, the ligand-protein distance from up to 47.8 A to at most 5.4 A, and the backbone RMSD
from a final 3.23 nm to 0.106 nm (mean 0.100 nm), against GROMACS' 0.125 nm final and 0.103 nm second-half. A
full re-run of VAL-006's analysis through `md run` was not done: the cloud VM had already been deleted.


## DD-309 — [IMPLEMENTED] An unknown `force_field` key is reported in the layout the user wrote, not the one the loader translated it into

**Date:** 2026-10-02
**Status:** **Implemented (draft PR, 2026-10-02).**

### Problem

The message half of campaign finding F-1 (DD-300 fixed the null-versus-omission half and recorded this as "Not
done"). A user writing the `force_field.<block>` layout who supplies a key that does not apply to their input mode
and engine was told:

```
Unknown key(s) ['ff_dir'] in 'force_field' section.
Expected one of: ['family']
```

`family` is not a key of the layout they are writing (it is `enabled` there), and `force_field` is not the section
they wrote (it is `force_field.charmm36`). Reproduced for `engine: openmm` with a CHARMM-GUI input plus `ff_dir`, and
for an apo run with `force_field.gaff2.acpype_bin`.

### Cause

`_normalize_dd167_vocabulary` rewrites the new layout into the older `force_field.family` shape before any
validation, so the later `_reject_unknown("force_field", ...)` calls (eight of them, one per family/mode/engine
branch) see and describe the older shape.

### Decision

The loader records, before normalising, whether the document used the new `force_field.<block>` layout. The eight
force-field refusals go through `_reject_unknown_force_field`, which for the new layout names the section
`force_field.<block>` and lists the valid keys translated back: `family` is `enabled`, `resname` is `ligand_name`,
and `str_path`/`mol2_path` are left out because they live under `input.<mode>`. The offending key is still named.
The older layout's message is unchanged and still correct there. Which keys are accepted is unchanged: this only
changes what the refusal says.

### Not done

- The keys listed are those that apply to the input mode and engine in use, which is the useful set, but the
  message does not explain why a listed-elsewhere key (for example `acpype_bin` in apo mode) does not apply.

### Evidence

`tests/unit/test_md_dd167_vocabulary.py`, three new tests (openmm + CHARMM-GUI routes, apo + gaff2, and the legacy
layout, whose message must not change). On `origin/main` (`4e196fd`) the first two fail with the message above and
the legacy test passes. With the change, `test_md_dd167_vocabulary.py`, `test_md_templates.py` and
`test_md_workflow_config.py` pass (229 tests, `PYTHONPATH=$PWD/src`, tree `wt-unknown-key`).

## DD-310 — [IMPLEMENTED] `md run` announces each replica's analysis report instead of looking for a top-level one

**Date:** 2026-10-02
**Status:** **Implemented (draft PR, 2026-10-02).**

### Problem

Reported to this pass as "`cli/md.py` prints `workspace/analysis/report.md` even with `replicas > 1`". Checked
against `origin/main`: that is not what happens. The line is guarded by `report_path.exists()`, so it prints
nothing rather than a wrong path. The real defect is the omission: with `execution.replicas > 1` each replica writes
`<workspace>/replica_NN/analysis/report.md` and no top-level report exists, so a multi-replica run finishes with
`MD run complete. Manifest: ...` and no word about any of its reports.

### Decision

The layout is decided in one place, `md_replicas.replica_workspaces(replicas, workspace)`, which `build_replica_plan`
now uses too. `md run`'s completion message looks for `analysis/report.md` under each of those directories and
prints each one that exists, labelled with the replica (`Analysis report (replica_02): ...`). A single-replica run
prints exactly the line it always did. The helper needs no seeds, so announcing reports does not draw random seeds
that `build_replica_plan` would.

### Not done

- A replica whose analysis did not run prints nothing, as before; no "missing report" line is added.

### Evidence

`tests/unit/test_cli_md_execution_dispatch.py`, four new tests: both replicas' reports are announced and labelled;
only the replicas that wrote one are named and no top-level report is claimed; the single-replica line is unchanged;
`replica_workspaces` equals `build_replica_plan`'s workspaces for 1 and 3 replicas. Against `origin/main`'s source
(`4e196fd`) three fail and the single-replica test passes; with the change 281 tests pass (`-k "replica or dispatch"`,
`PYTHONPATH=$PWD/src`, tree `wt-replica-report`).

## DD-311 — [IMPLEMENTED] GROMACS refuses a receptor whose chain has a missing-residue gap, as OpenMM does (DD-303)

**Date:** 2026-10-02
**Status:** **Implemented (2026-10-03), on the owner's go-ahead for the recommendation below, under the narrow
topology-freeze exception its evidence section justifies.** Proposed 2026-10-02 as a recommendation only; the Opus
second opinion the owner asked for supported refusal and added the points marked "(review)" below.

### Problem

DD-154 found that `pdb2gmx` bridges a `REMARK 465` gap with a real peptide bond and exits 0, leaving the message `Long
Bond` on stdout as the only trace, and DD-303 made OpenMM refuse the same input. Its addendum (DD-154, 2026-10-02)
now shows the GROMACS half is not hypothetical: VAL-010's archived runs carry two such bonds (0.711 and 0.405 nm at
step 0). So the two engines disagree on the same receptor: OpenMM refuses VAL-010 in 50 s, GROMACS runs it and
reports `PROTOCOL_V1_VERIFIED`. Scanning the corpus inputs found gaps in VAL-010 (chain A 258-265, 7.1 A; 494-498,
4.0 A) and VAL-011 (chain H 147-150, 7.0 A), and none in the ten others scanned (VAL-001 to 006 and 012 to 015; VAL-007 and VAL-016 were not in that scan).

### Options

1. **Refuse (recommended).** Before `pdb2gmx`, find every intra-chain backbone C(i) to N(i+1) pair farther apart than
   a peptide bond can be and stop, naming the chain, the residues and the distance, as `_refuse_bridged_chain_gaps`
   does for OpenMM (cut-off 0.2 nm there; a real C-N is 0.1335 nm). Disulfides, glycan links and ligand bonds are not
   C-N pairs and are not examined. The user then completes the loop or supplies each fragment as its own chain.
2. **Break the chain at each gap.** Hand `pdb2gmx` separate chains so each fragment gets its own termini. It runs, but
   it decides something scientific on the user's behalf (charged artificial termini at the cut, 7 A from each other),
   would make GROMACS and OpenMM differ again, and is the repair-by-default that DD-154 argued against.
3. **Document only.** Keep bridging and record it in provenance. The run completes, verifies and is wrong, which is
   the failure shape DD-154 names; recording it makes the error findable, not absent.

Option 1 is recommended because it is the only one under which the two engines give the same answer, it matches the
project owner's DD-303 choice, and DD-154's own ordering says the detection question is the bug and belongs on its own
short path, separate from the rebuild-or-model feature question that stays open there.

### Where the detection could read from

`pdb2gmx` already prints `Long Bond (a-b = x nm)` and `PreparationEngine._prepare_receptor` (`preparation_engine.py`)
holds that stdout in a local variable when it reads the total charge. Reading it is observation, not action (DN-001).
It would not need a new geometry parser, but it depends on a message format GROMACS may change; measuring C-N
distances in the input PDB, or in `receptor_processed.gro` as the DD-154 audit did, does not. The choice is for the
implementer and is not decided here.

### Consequences if accepted

- **VAL-010 stops being preparable on GROMACS until its gaps are modelled or split**, as on OpenMM today, and
  VAL-011 would be refused for its gap as well as its missing ARG atoms. Its archived runs would stay as recorded
  evidence (they are not to be edited) but would need a note: a `validation/corpus.yaml` `open_defects` entry and a
  line in `docs/MD_VALIDATION_EVIDENCE.md` section 8 that the member's receptor carried two bridged gaps. Both are
  corpus and evidence-record changes and are held for the owner (`validation/` is never Lane 1).
- A refusal changes behaviour for any user whose receptor has a gap and who has been getting results. That is the
  intent; whether to announce it in a changelog is the owner's.
- The DD-151 v1-versus-v2 campaign's VAL-010 runs are unchanged, and the addendum records that the gaps are common
  to both arms.

### Not decided here

- The cut-off. 0.2 nm follows DD-303 so the engines agree; the smallest bridged distance found in the corpus is 0.405 nm.
- Whether a user may opt out. OpenMM has no opt-out and this recommends none.
- Whether to quantify the effect on VAL-010's global observables (RMSD, RMSF, PCA) by re-running with the gaps split.
  That is an experiment, not a precondition for the refusal.

### Evidence

Measured, not argued: DD-154's addendum of the same date (bond lengths and energies, all eleven runs). The OpenMM
refusal's behaviour is DD-303's. No test was written because no code is proposed to change.

### Implementation (2026-10-03)

`receptor_gaps.py` finds the gaps and `PreparationEngine._prepare_receptor` calls it first, before `pdb2gmx` and before
the DD-123 terminus probe (itself a `pdb2gmx` run). Both entry points, `prepare` and `prepare_apo`, go through it.

- **Geometric, not numeric (review).** A gap is a backbone C(i) to N(i+1) pair farther apart than 0.2 nm, the cut-off
  DD-303 uses, so the two engines agree. Residue numbering is not consulted (schemes jump legitimately) and
  `pdb2gmx`'s `Long Bond` message is not parsed (its wording and threshold are not ours).
- **Follows what `pdb2gmx` itself does.** A `TER` record or a change of chain identifier ends a chain, so a receptor whose
  fragments are separated by `TER` is not refused; waters, ions, glycans and ligands neither create nor hide a gap; a
  modified residue written as `HETATM` (selenomethionine) is still a link; the first alternate location wins.
- **No opt-out that keeps the bridge (review).** Bridging while recording it is option 3 behind a flag: the run still
  finishes, verifies and is wrong.
- **Resume.** Preparation is repeated on `--resume` (it is never ledger-resumed), so the refusal applies there too. That
  is deliberate: an interrupted run of a gapped receptor should not be continued silently. No corpus run is in flight,
  and the complete VAL-010 archives are not re-prepared by anything.
- **The message points at a fix that works.** On the real VAL-010 receptor with a `TER` inserted at each gap, `gmx
  pdb2gmx` exits 0, prints no `Long Bond`, and writes three separate `Protein_chain_*` molecule types. Not run through the
  full Dock2MD preparation, so what the later stages do with such a topology is untested here.

### Evidence (2026-10-03)

- **The frozen boundary.** The change adds a check ahead of an unchanged code path, so a gap-free receptor takes exactly
  the path it took. Measured through the package, `dock2md md prepare` on the bundled apo receptor from `origin/main`
  (`d5a72f5`) and from this branch: the non-comment content of `receptor.top` (including the `[ molecules ]` counts) is
  identical; `posre.itp`, `prepare.mdp` and the bodies of `receptor_processed.gro`, `system_box.gro` and `system_solv.gro`
  are byte-identical (only GROMACS's random title quote and its path/date comments differ); `system_ions.gro` differs
  only in where `genion` randomly places the ions. `protocol_identity` and the `.mdp` templates are untouched.
- **No false positive on real data.** Of the 132 `derived_receptor.pdb` files archived under `experiments/` (both the WSL
  and the D: trees), exactly VAL-010 (19 files, two gaps each) and VAL-011 (2 files, one gap each) have gaps; VAL-002, 003,
  004, 005, 006, 007, 012, 013 and 015 have none. That also answers the DD-154 addendum's scan-coverage caveat: VAL-007's
  prepared receptor is clean (its original CHARMM-GUI job directory is not on this disk). Every gap-free corpus input,
  including the VAL-014 AlphaFold model, scans clean, and the three gaps are found at 0.711, 0.405 and 0.697 nm, the
  distances the archived GROMACS topologies carry.
- **Fixtures.** `Final_receptor.pdb`, which the real-GROMACS integration tests prepare, is gap-free. Three tracked
  fixtures have gaps (`cid3152/receptor.pdb`, the same 4EY7 system; `glide/6wha_receptor.pdb`; the truncated
  `plip_metal_real/2CPP_heme_site.pdb`), but they feed docking, PLIP and box tests and never reach
  `PreparationEngine`.
- **Tests.** `tests/unit/test_dd311_chain_gap_refusal.py` (29): the edge cases above, the refusal's wording, both engine
  entry points refusing before any subprocess runs, the two real corpus systems at the measured distances, and every other
  corpus input gap-free.

### Not done

- **A researcher-chosen split (review).** `chain_gaps: split`, writing each fragment as its own chain with termini and
  recording it, is a scientific choice with its own consequences and is a feature, not part of this bug fix; it gets its
  own DD if wanted. The message points at the `TER` route meanwhile.
- **`prepare_charmm` is not covered.** It consumes a CHARMM-GUI job's own files and does not run `pdb2gmx`.
- **The effect on VAL-010's global observables is still unmeasured.** The records PR notes that they are not to be cited
  until re-measured with the loops modelled.
- **DD-151's VAL-010 absolute values** (as opposed to v1-minus-v2 differences) have not been re-checked for dependence on
  the gaps.


### Addendum (2026-10-03) — one untracked fixture does reach `PreparationEngine`

The "Fixtures" paragraph above says the tracked fixtures with gaps never reach `PreparationEngine`, and that the
real-GROMACS integration tests use the gap-free `Final_receptor.pdb`. It did not cover the untracked CHARMM-GUI job
`charmm-gui/charmm-gui-8471736604`, which `tests/integration/test_charmm_gui_gromacs.py` prepares through GROMACS. That
job is the same 4EY7 system (acetylcholinesterase and donepezil, chain `P`, 8,150 protein atoms) and its receptor has
the same two gaps (PRO 258 to ASN 265, 7.1 A; ASP 494 to PRO 498, 4.1 A). From DD-311 on,
`test_real_charmm_gui_directory_prepares_successfully_through_gromacs` fails with the refusal. It went unnoticed
because the test needs untracked licensed data, so it is skipped in CI and in the hosted nightly. Found on 2026-10-03
by running the real CGenFF, CHARMM-GUI and OpenFF tests locally for DD-317; it fails identically in the old
environment (`torch 2.14.0+cu130`) and in the clean one (`torch 2.10.0`), so it is not an effect of that change.

The refusal is the intended behaviour; the test was stale. It now asserts the refusal for the receptor as it is, and
prepares a copy split with `TER` at each gap (found with `find_chain_gaps`, chain identifier kept), the route the
refusal recommends. Evidence, with the real `cgenff_charmm2gmx.py`, `pdb2gmx`, `editconf`, `solvate` and `genion`:
4 passed and 1 skipped in the file (the skipped one needs two Windows-side CHARMM-GUI directories); the split receptor
prepares to three `Protein_chain_*` moleculetypes and net charge 0. This is the first real CHARMM36/CGenFF evidence for
the `TER` route, which DD-316 listed as unverified. Still not verified: which termini the CHARMM family chooses at the
cuts, and an `md run` of this system.

## DD-312 — [IMPLEMENTED] `dock2md doctor --profile`: a complete profile install can pass

**Date:** 2026-10-02
**Status:** **Implemented (draft PR, 2026-10-02).**

### Problem

Raised as a product gap after the OpenMM campaign: `dock2md doctor` exits 1 on a complete `md-openmm` install,
because the docking engines and `gmx` are counted as failures. That is by design (`run_doctor`'s docstring: a missing
optional tool is normal and the exit code lets scripts gate on it), but it surprises a script that wants to know
"is the environment I just built usable?", and no single profile installs every tool.

### Decision

A new `--profile {all,docking,md-gromacs,md-openmm}` flag; the default, `all`, is today's behaviour byte for byte
(the existing doctor tests are unchanged and pass). With a named profile only the tools that profile needs can fail
the run. What each needs is read off the shipped environment files (DD-159), not guessed: the shared base (RDKit,
PyYAML, PLIP, Open Babel and its not-shadowed check), plus `meeko`/`openpyxl` for docking, `MDAnalysis`/`gmx`/`acpype`
for `md-gromacs`, and `MDAnalysis`/`acpype`/`openmm`/`openmmforcefields`/`openff.toolkit` for `md-openmm` (which, unlike
`md-gromacs`, does not need `gmx`). Tools outside the profile are still listed, as `ABSENT` and not `MISSING` so a
script that greps for MISSING is not misled, and never affect the exit code. The Open Babel backend and OpenMM GPU
rows stay informational in every mode.

Docking engines are installed by no environment file and a user runs one or two, so the docking profile asks for at
least one complete engine (vina, smina, gnina, rbdock+rbcavity, or autodock4+autogrid4) rather than all five; one half
of rDock is not an engine.

### Not done

- `md-gromacs` does not require `openff.toolkit`, although its environment file installs it, because it is needed only
  for `force_field.family: OpenFF` (the existing footer says so). A user who runs that family checks with `all`.
- `gmx` is looked up on `PATH` only; a GROMACS reachable only through `execution.gmx_bin` reads as missing, as it
  already did under `all`.
- Profiles are not a cross-check of `pyproject.toml`'s extras; the environment files are the source.

### Evidence

`tests/unit/test_dd312_doctor_profile.py` (14 tests): a complete `md-openmm` install (no `gmx`, no engine) exits 1 under
`all` and 0 under its profile; the same for `md-gromacs` without OpenMM; a missing required tool fails each profile
with a fix hint; out-of-profile tools print `ABSENT`; one engine passes the docking profile and half of rDock does
not; the default output is unchanged; an unknown profile is refused; the flag is wired through the CLI; and every tool
a profile requires is installed by that profile's `environment-<profile>.yml` (parsed, so the tables cannot drift from
the files). On `origin/main` the module does not import (`run_doctor` has no `profile`). The four doctor-related test
files (43 tests: this one, `test_no_risk_ux`, `test_dd304_doctor_openmm_gpu`, `test_dd280_plip_openbabel_backend`) pass with the change (`PYTHONPATH=$PWD/src`, tree `wt-doctor`).

On this machine, through the package: `dock2md doctor --profile md-openmm` exits 0 and `--profile all` exits 1;
`--profile md-gromacs` exits 1 because `gmx` is not on this shell's `PATH`.

## DD-313 — [IMPLEMENTED] `md run` draws a figure for each analysis CSV it wrote; `md plot` gains `ligand_rmsd`

**Date:** 2026-10-02
**Status:** **Implemented (draft PR, 2026-10-02).** Touches `md_run_orchestrator.py` (see "Scope" below).

### Problem

Raised as a product gap after the OpenMM campaign. `dock2md md run` writes analysis CSVs and `report.md` and no figure
at all; a figure needed the separate `dock2md md plot`, which accepted only `rmsd`, `rmsf`, `radius_of_gyration` and
`sasa`. A user reading "MD to figures" would run `md run`, find tables, and have no way to know a second command exists
or that PCA, DSSP, ligand RMSD and interaction occupancy could not be plotted by it at all.

### Decision

**Per-run figures.** A new `analysis_figures.write_analysis_figures(analysis_dir)` reads the CSVs `AnalysisEngine`
already wrote and writes PNGs to `<analysis>/figures/`: `rmsd`, `ligand_rmsd`, `radius_of_gyration`, `sasa` (the ligand
column, as `md plot` does), `rmsf`, `pca` (PC1 against PC2 coloured by time, axes labelled with each component's share
of variance from `pca_variance.csv`), `dssp` (residue against time, three classes: helix H/G/I, strand E/B, other) and
`interactions` (the top 20 occupancies, as bars). It uses the typography and palette of `comparison_plots.py`, so a
`md run` figure and a `md plot` figure belong to one publication. It does no analysis and never alters a value.
`md_run_orchestrator` calls it after the analysis stage, once per replica, and `report.md` gains a `## Figures` list
of relative links (names only, so the report's captioning invariant stands).

**Absent versus malformed.** A CSV that does not exist is not drawn and is not a failure (that capability was not
requested). One that exists but lacks the expected columns, or has a header and no rows, is reported and any
half-drawn file is removed, so a figure on disk always means a figure that was drawn. Without matplotlib nothing is
drawn (it belongs to the MD extras, not to the analysis).

**Never fatal, never silent.** Like `PROVENANCE.md` (DD-098), a figure that cannot be drawn must not fail a finished
simulation. Each failure is logged as a warning naming the figure and the reason, rather than swallowed.

**`md plot`.** `ligand_rmsd` is added (`ligand_rmsd.csv` has the same two columns as `rmsd.csv`), with its own
comparison writer, so ligand RMSD can be overlaid across runs like backbone RMSD. The two tests that pinned the
registry to exactly four metrics are updated for this; they enforced the earlier decision, not a requirement.

### Scope

`md_run_orchestrator.py` is touched: about ten lines after `write_analysis_report_markdown`, plus one import. It is
not the execution policy, dispatch or scheduler that `CLAUDE.md` section 5 freezes, and it changes no
simulation, topology, restraint or protocol behaviour, only adds files after analysis. The edit is isolated in one
hunk so it can be reviewed as such.

### Not done

- **`pca`, `dssp` and `interactions` are not added to `md plot`.** They are drawn per run only. A PCA basis is computed
  per run, so two runs' projections share no axes and an overlay would look like a comparison and not be one; DSSP is
  a residue-by-time table, not a series; and an interaction-occupancy comparison is a different figure (grouped bars
  by residue) that deserves its own decision if someone wants it.
- **`md run` does not print the figures' location.** `report.md` lists them, and the CLI already announces the report.
  Printing the figures directory from `cli/md.py` belongs after DD-310 (the replica report announcement), which edits
  the same lines.
- **PNG only.** TIFF and SVG (the `md plot` formats) are not written per run.
- `thermodynamics`, `covariance`, `dccm`, `ligand_com`, clustering and water-site CSVs have no figure.
- The RMSD figure is titled "RMSD" and not "backbone RMSD": the CSV does not record its selection.

### Evidence

`tests/unit/test_dd313_analysis_figures.py` (7 tests, synthetic CSVs in the writers' real columns): every recognised
CSV gets a valid PNG; an absent CSV is neither drawn nor a failure and a missing analysis directory is not created; a
CSV with the wrong columns is reported, leaves no file, and does not stop the others; a header-only CSV is a failure;
a malformed variance file costs only the axis percentages; the report lists figures only when given some.
`tests/unit/test_md_run_orchestrator_dispatch.py` (2 new tests, and the report double now declares `figures`): the
figures are drawn in the replica's `analysis/` directory and listed in the report; a figure failure is logged and the
run still completes. `tests/test_md_plot.py` pins the new five-metric registry. 114 tests pass across the affected files
(`PYTHONPATH=$PWD/src`, tree `wt-figures`, `-m "not slow"`); on `origin/main` the new module does not exist.

On a real run: the VAL-010 `run_output_v1/analysis/*.csv` (101 frames, 530 residues) gave seven PNGs in 1.7 s with no
failures, which were opened and checked by eye (DSSP residue-by-time map, PC1/PC2 scatter with the 11.4% / 9.9%
variance labels, 12 interaction bars led by PHE295 and TYR337 hydrogen bonds, RMSD trace). `dock2md md plot
ligand_rmsd.csv --out ...` exits 0 and writes the CSV, TIFF and SVG. Not done: a full `md run` through real GROMACS or
OpenMM; the orchestrator is covered by its mocked dispatch tests.

### Addendum (2026-10-03) — `md run` names the figures directory

The "Not done" item above ("`md run` does not print the figures' location") is done now that DD-310 has merged. The
completion message prints `Analysis figures: <replica>/analysis/figures` under the `Analysis report` line, labelled
`(replica_NN)` when `replicas > 1`, and only when a PNG is on disk: the rule the report line already follows, so a
dispatched or detached run, or one whose figures all failed, claims nothing. Nothing about what is drawn changes.
Evidence: three tests in `tests/unit/test_cli_md_execution_dispatch.py`; against the source of `d73ac25` the two that
expect the line fail and the one that expects silence passes, and all 18 tests of the file pass with the change
(`PYTHONPATH=$PWD/src`, tree `wt-md-figures`).

## DD-314 — [IMPLEMENTED] A visible `null` on `acpype_bin`/`offxml` equals omission in apo mode, as everywhere else

**Date:** 2026-10-02
**Status:** **Implemented (draft PR, 2026-10-02).**

### Problem

Found while verifying DD-309's message fix, and recorded here rather than left in chat. DD-167 section 8 says a visible
`key: null` must equal omitting the key, because the templates show optional keys as `null` so a reader can see the whole
surface. `md_standard.yaml` ships `force_field.gaff2.acpype_bin: null`. A user who switches that template's input to
`apo` (a ligand-free run) and leaves the null in place was refused:

```
Unknown key(s) ['acpype_bin'] in 'force_field' section.
```

while the same file with the line deleted loads. The same holds for `force_field.openff.offxml: null`. Complex mode
accepts both forms. This is the class DD-251 and DD-300 fixed for the CHARMM36 keys; these two keys were copied by a
different line.

### Cause

`_normalize_dd167_vocabulary` copied `acpype_bin` and `offxml` with `_copy_present`, which deliberately preserves an
explicit null. Apo mode's loader then refuses the PRESENCE of any ligand-parameterization key (there is no ligand), so a
preserved null looked like a supplied value.

### Decision

Copy each of the two keys only when it is not null. In complex mode a null and an absent key already resolve to the same
thing (`_require_optional_string`), so nothing changes there. In apo mode a real value is still refused, since it
parameterizes a ligand that does not exist.

### Not done

- Other optional keys were not audited for the same presence-versus-null asymmetry beyond the ones this change touches;
  the CHARMM36 keys were fixed by DD-251/DD-300.

### Evidence

`tests/unit/test_md_dd167_vocabulary.py`, 6 new test cases: a null `acpype_bin` (gaff2) and `offxml` (openff) in apo load
like omission (both fail on `origin/main` `4e196fd`); a real value is still refused in apo; a real value still reaches the
config in complex mode (these four pass before and after). The three config/template test files pass (`PYTHONPATH=$PWD/src`,
tree `wt-apo-null`).


## DD-315 — [IMPLEMENTED] OpenMM trajectory analysis places the ligand of a single-chain complex at its minimum image too (DD-308 scope correction)

**Date:** 2026-10-03
**Status:** **Implemented (2026-10-03).** Corrects DD-308's scope; no other behaviour changes.

### Problem

Found by the second pass of the OpenMM-vs-GROMACS benchmark (campaign finding F-11, `benchmark_v2.py`), the first
to compare ligand metrics: the earlier benchmark was protein-only, and its ligand branch silently skipped because
the GROMACS runs have no `ligand_rmsd.csv`. DD-308 said "a single-chain protein is not touched". That is true of
the protein and false of the ligand, which is its own molecule and so is wrapped by `DCDReporter` independently
of the protein whatever the chain count. `prepare_openmm_trajectory` re-imaged only when `n_chains > 1`.

Measured on the campaign's real trajectories (box edge 84.5 A and 83.9 A):

- VAL-015: the ligand was up to 78.0 A from the protein centre on 53 of 100 frames; its true minimum-image
  distance was 10.7 to 11.7 A throughout. Ligand COM displacement (second-half mean) came out at 3.7 to 4.5 nm
  against GROMACS' 0.066 nm; ligand RMSD averaged 4.5 nm.
- VAL-007: the same on 22 of 100 frames (12 jumps of about a box edge in the COM series).
- VAL-003 and VAL-002, VAL-004, VAL-012, VAL-013: no frame affected, so their numbers stand.

The protein RMSD of both affected runs was normal (0.08 to 0.09 nm), so the ligand was bound and the ligand
numbers were an imaging artifact, every one of them exit 0.

### Decision

Re-image whenever the system has a ligand, not only when it has several chains: `_write_chains_whole` already
handles one chain (no chain to place, the ligand placed at its minimum image next to that chain). An apo
single-chain protein is one molecule and is still left untouched. The existing test that pinned "a single-chain
protein is left alone" had a fixture whose ligand was split by a box vector, so it enforced the wrong scope; it now
asserts the ligand is brought back, and a separate test keeps the apo case untouched.

### Evidence

`tests/unit/test_dd308_openmm_multichain_whole.py`: the new single-chain-complex test fails on `origin/main`
`6e5f740` and passes with the change; the other six pass before and after (run with `PYTHONPATH=$PWD/src`, tree
`wt-f11`).

Through the package on the real campaign DCDs (`prepare_openmm_trajectory`, then `LigandCOMAnalyzer`): ligand to
protein distance 10.7 to 11.7 A on VAL-015 and 10.1 to 11.7 A on VAL-007; second-half ligand COM displacement
VAL-015 0.054 nm (was 4.48; GROMACS 0.066), VAL-007 0.052 nm (was 3.7; GROMACS 0.062), VAL-003 0.047 nm
(unchanged; GROMACS 0.120, a genuine difference, not an artifact).

### Not verified

A full `md run` on a GPU. Ligand RMSD itself was not re-computed (the COM series and distances were). Results of
any earlier single-chain OpenMM complex run whose ligand crossed a boundary are wrong and need re-analysis.


### Addendum (2026-10-03, independent post-merge review)

An independent reviewer re-ran the change on the real trajectories (the 53 of 100 and 22 of 100 frame counts, the 10.7 to 11.7 A and 10.1 to 11.7 A distances and the
after-fix COM values all reproduce) and found the following, which corrects the text above.

- **The "before" statistic was mixed.** VAL-015's ligand COM displacement was 8.41 nm as a second-half mean and 4.48 nm over the whole run; VAL-007's was 3.71 nm
  (second half) and 1.88 nm (whole run). The "was 4.48" and "3.7 to 4.5" above, and the 4.5 in the CHANGELOG bullet and the commit message, paired a whole-run mean with
  second-half after-fix means. Like for like, second-half mean: VAL-015 8.41 to 0.054 nm (GROMACS 0.066), VAL-007 3.71 to 0.052 nm (GROMACS 0.062). The error was larger
  than stated, not smaller.
- **"Ligand RMSD 4.5 nm" is OpenMM's whole-run mean pose RMSD** (its own `ligand_rmsd.csv`), which has no GROMACS counterpart because the GROMACS runs write none.
  The index row set it beside 0.07, a GROMACS ligand COM displacement; the row now says COM displacement.
- **A complex whose receptor has no protein atoms regressed.** Extending re-imaging to every complex made `_write_chains_whole` index `chains[0]`, so a receptor in which
  MDAnalysis selects no protein (a nucleic acid, or only non-standard residues) raised a bare `IndexError` after a completed simulation, where DD-308's gate had returned
  the raw trajectory. Reproduced on `origin/main` `6a63970`. The gate is now `n_chains > 1 or (n_chains == 1 and a ligand)`, a warning says the ligand cannot be placed, and
  `test_a_complex_with_no_protein_atoms_is_left_alone` pins it (fails before, passes after).
- **Cost, which DD-308's "run time unchanged" no longer holds for.** Every complex now writes an XTC and regenerates it on each analysis. Measured on VAL-015's real
  trajectory (59,930 atoms, 100 frames, raw DCD 69 MB): 5.8 s wall, 224 MB peak resident, 21.8 MB XTC. Apo single-chain proteins are unchanged.
- **Two tests changed, not one.** `test_prepare_openmm_trajectory` also fails on the pre-fix source (it asserted the raw DCD path); the empty stub DCD in that module was
  replaced by a real one-frame DCD because the file is now read. The stub's `CRYST1` record had the wrong column widths (MDAnalysis warned "Failed to read CRYST1") and is fixed.
- **"VAL-003 is a genuine difference, not an artifact" was too strong.** It rests on one GROMACS replica; it shows only that OpenMM's imaging is not the cause of the gap.
- **"No frame affected" for VAL-002, VAL-004, VAL-012 and VAL-013** was inferred from the absence of box-sized jumps in the COM series, not from their raw DCDs (only 04,
  05 and 09 were extracted). A constant per-trajectory image offset would not make a jump. What argues against one is that each of those ligands is in persistent contact
  with the protein (7, 6, 13 and 5 contacts at occupancy 0.5 or more), which a ligand a box vector away could not be. The batch-2 note that the fix "holds over 1000 frames"
  on VAL-004 is weak evidence, since VAL-004 was never affected.
- **Module docstring corrected.** `openmm_trajectory_preparation.py` still said no re-wrapping step is needed; it now says it is needed for multi-chain proteins and ligands.


## DD-316 — [IMPLEMENTED] OpenMM trajectory analysis places the fragments of a `TER`-split chain, and the gap refusals say what the `TER` route costs

**Date:** 2026-10-03
**Status:** **Implemented in the pull request that adds this entry (2026-10-03); not in effect until it is merged.**
Changes analysis code and the wording of two refusal messages; no preparation, topology or protocol behaviour changes.

### Problem

The refusals of DD-303 (OpenMM) and DD-311 (GROMACS) tell a researcher with a gapped receptor to "give each fragment as
its own chain (a TER record between them)". Taking that advice on OpenMM leaves a defect behind it. `system.pdb` is
written by `PDBFile.writeFile(..., keepIds=True)`, which puts a `TER` after every topology chain and keeps the chain
letter, so the fragments of one chain keep one letter and a blank segment id and MDAnalysis reads them as ONE segment.
`_protein_chain_groups` grouped by segment and returned one group; DD-308's placement had nothing to place, while
`DCDReporter` wraps each fragment as its own molecule. Whole-protein analyses (RMSD, RMSF, PCA, DCCM) of such a run
would be computed on fragments a periodic image apart, with exit 0: the failure DD-308 measured on VAL-006.

A second gap in the same advice: neither message said what a cut costs. Every fragment gets charged termini, a
carboxylate beside an ammonium as far apart as the gap is wide, and the advice to "give each fragment its own chain"
invites a new chain letter, which relabels the fragment's residues in interaction tables (they follow the receptor's
chain identifiers, DD-238).

### Decision

1. **Chains are the `TER` blocks the backend wrote.** `_protein_chain_groups(universe, structure_path)` splits each
   segment at the `TER` records of `system.pdb`. A file with no `TER` keeps one group per segment, so DD-308's fixtures
   and any structure not written by OpenMM behave as before. If the file's ATOM/HETATM count does not match the atoms
   MDAnalysis read, the TER blocks cannot be matched and grouping falls back to segments with a logged warning. Every
   consumer (`_write_chains_whole`, the `n_chains` test in `prepare_openmm_trajectory`) goes through this one function.
2. **One remedy text for both engines.** `receptor_gaps.CHAIN_GAP_REMEDY`, used by `refuse_chain_gaps` and
   `_refuse_bridged_chain_gaps`, offers loop modelling first (the chain stays whole), then a `TER` at each gap keeping
   the chain identifier, and states the charged-termini consequence and that it is the researcher's modelling choice.
3. **A `chain_gaps: split` configuration key is not built.** See DN-020: a `TER` in the input file already expresses
   and records the choice, on both engines.

### Evidence

All on `origin/main` `6e5f740` unless stated; inputs are VAL-010's `complex_generic.pdb` (sha256 `34b90c96...c6357`, the
file every archived run consumed), checks under
`/mnt/d/Research_works/Dock2MD/Claude/experiments/VAL-010_4EY7/gap_route_check_2026-10-03/` (new directory; no archived
run touched).

- **The advice prepares, on both engines.** `dock2md md prepare` on the shipped `md_standard.yaml` with only the input,
  ligand, workspace and engine changed (the OpenMM copies also drop the GROMACS-only `sasa` and `thermodynamics`
  analyses, which `engine: openmm` refuses by design):

  | receptor | GROMACS | OpenMM |
  |---|---|---|
  | original, both gaps bridged | refused, DD-311 (after ligand parameterization, 120 s) | refused, DD-303 (134 s) |
  | A: `TER` after PRO 258 and ASP 494, chain ID kept | prepared, 3 `Protein_chain_*` moleculetypes | prepared, OXT added to PRO 258, ASP 494, ALA 542 |
  | B: PRO 259-GLY 264 and PRO 495-ALA 497 modelled by PDBFixer 1.12.0 | prepared, 1 moleculetype | prepared |

  Variant A on GROMACS: C258-N265 stays 0.711 nm and C494-N498 0.405 nm with no bond between them; PRO 258 and ASP 494
  carry OXT, ASN 265 carries H1-H3, PRO 498 carries H1-H2; net charge unchanged (declared -9 e, 9 Na+, as the archived
  run). Variant B: 539 protein residues, no C-N above 0.2 nm, the four junctions 0.1315-0.1363 nm, declared -8 e and 8 Na+
  (the missing residues include LYS 496). The nine missing residues were read from the deposit's own `REMARK 465`
  (RCSB `4EY7.pdb`, sha256 `6bca2109...cdbd2`). The loop geometry of variant B was not assessed beyond bond lengths.
- **The defect, on the real file.** The OpenMM `system.pdb` of variant A has `TER` after PRO 258, ASP 494 and ALA 542
  (then the ligand, water and ions). The old grouping returns 1 group (8,150 atoms, residues 4-542); the new one returns
  3 (residues 4-258, 265-494, 498-542), whose atoms sum to the protein's.
- **The consequence, on a synthetic system.** `tests/unit/test_dd316_openmm_ter_split_chain_groups.py` (three `TER`
  fragments of one chain, one displaced by a box vector from frame 1 on): before the change a displaced fragment ends up
  72.0 A from its neighbour where 12.0 A is right, and the apo case leaves the DCD as written; after it every case is
  placed. Run before the change on `50ebad1` (`PYTHONPATH=$PWD/src`, worktree `wt-ter-split`): 3 behavioural failures and
  3 signature errors, the fixture-reproduces-the-defect test passes.
- **Tests.** After the change: the new file plus `test_dd308_openmm_multichain_whole.py`,
  `test_openmm_trajectory_preparation.py`, `test_dd303_openmm_chain_gap_refusal.py` and
  `test_dd311_chain_gap_refusal.py`: 57 passed. Full `pytest -m "not slow" tests`: exit 0, 5,600 passed, 26 skipped
  (22 for untracked data), 109 deselected, in 6 min 37 s; tree `wt-ter-split` at `21ab45b` plus this change, `dock2md`
  env first on `PATH`, `dock2md.__file__` confirmed inside that tree.

### Not verified

- **No OpenMM MD of a `TER`-split system was run.** The grouping defect is measured on a real `system.pdb` and the
  placement on a synthetic trajectory; that the production DCD of such a run actually has fragments in different images
  rests on DD-308's measurement of the same mechanism (VAL-006), not on this system.
- **No GROMACS `md run` of a `TER`-split receptor was run**, only `md prepare`. That EM, equilibration, production and
  analysis handle a multi-moleculetype receptor is read from the code (Protocol v2 restraint discovery takes every
  `posre*.itp`; `trjconv -pbc cluster` then `-pbc mol` act on the `.tpr`'s molecules; selections use `protein`) and was
  not run. VAL-006 (two chains) is the only multi-moleculetype receptor that has gone through GROMACS here.
- **The CHARMM/CGenFF terminus probe (DD-123)** with several fragments was not run. DSSP computes an amide hydrogen for
  the residue after each cut as if the chain continued; the same holds for any multi-chain system.
- **The chain-label statement in the message** (a new chain letter relabels the fragment in interaction tables) is read
  from `_chain_ids_from_counts`, not run.

Related: DD-303 and DD-311 (the refusals whose advice this makes safe to follow), DD-308 and DD-315 (the placement this
extends), DD-305 (identify things in the system the backend built, not by re-detection), DD-154 (the silent bridge),
DD-238 (chain labels in interaction tables), DN-020 (why no `chain_gaps: split` key).


## DD-317 — [IMPLEMENTED] `environment.yml` declares `pytorch>=2.8` in its conda half, so pip no longer installs a CUDA PyTorch over conda's CPU one

**Date:** 2026-10-03
**Status:** **Implemented in the pull request that adds this entry (2026-10-03).** The owner chose option 1 of DN-022.

### Problem

DN-022 has the measurements. The conda half of `environment.yml` solved `pytorch 2.5.1` (CPU); the pip half's
`admet-ai>=2.0.1,<2.1` needs `torch>=2.8.0`, so pip installed `torch 2.14.x` and about 2.9 GB of CUDA wheels over it.
That filled the hosted `tests-full` runner's disk on 2026-10-01 and 2026-10-03 (`No space left on device` in conda setup),
and is 5.3 GB, two PyTorch builds, in the maintainer's own `dock2md` env. A comment in the file said torch stays as it
is on a fresh solve; that held only against an environment that already had `pytorch 2.10.0`.

### Decision

Add `- pytorch>=2.8` to the conda dependencies, with a comment that says why, and correct the comment that said torch
is untouched. Nothing else in the file changes, and the profile files (`environment-core.yml`, `-docking.yml`,
`-md-gromacs.yml`, `-md-openmm.yml`) do not mention torch.

The pin makes a fresh build converge, the hosted nightly included, on the combination the self-hosted `dock2md-ci`
env happens to have (`pytorch 2.10.0`, `openff-nagl 0.6.1`); it does not make the environment "match CI", because CI
builds from this same file. It moves `openff-nagl` 0.5.5 to 0.6.1, `mkl`, `libprotobuf` and a few others, as DN-022
lists. Nothing in Dock2MD's `src/` or `tests/` mentions NAGL, and the only installed package that requires it is
`openff-toolkit` (floor `>=0.5.2` in `dock2md-ci`), which is pinned exactly and does not move, so this is the solver
re-resolving a transitive dependency under the new `libtorch`, not a choice about the OpenFF route.

### Evidence

- `conda env create --dry-run` (conda 26.7.2, 2026-10-03) on the edited file: exit 0, `pytorch 2.10.0 cpu_mkl`.
- **The hosted run.** `tests-full` dispatched on this branch (run 37129290267, ubuntu-latest, 46 min 37 s of tests).
  "Set up conda environment" passed in 1 min 56 s, where the failing runs died in about 1.5 minutes. In its whole log
  there is no download of a `torch`, `nvidia-*` or `triton` wheel. Conda linked `pytorch-2.10.0-cpu_mkl` and
  `libtorch-2.10.0`; `pip list` shows `torch 2.10.0`, no `nvidia-*` package, `openff-nagl 0.6.1`,
  `openff-toolkit 0.18.1`, `admet_ai 2.0.1`.
- **The suite on that environment:** 5,658 passed, 71 skipped, 4 deselected, **2 failed**. Both failures are real-Vina
  retention tests that pin layouts DD-297 superseded
  (`test_real_duplicate_identifiers_no_longer_overwrite_retained_output` and
  `test_real_resume_appends_into_sharded_layout_without_touching_prior_shards`). They fail the same way on `main`'s
  source with the old environment (a worktree identical to `origin/main` apart from `environment.yml`), so they do not
  come from this change. The product is correct (duplicates are kept as `DUPLICATE__0_*` and `DUPLICATE__1_*`); the nightly
  had not reached them since 2026-10-02 because the 10-01 and 10-03 runs died in conda setup. Updated in #336.
- Skips by requirement in that run: `requires_gromacs` 19 (17 missing untracked data), `requires_docking` 9 (missing
  binary), other 43. The real OpenFF integration tests (`test_openff_backend.py`, 5) and the OpenFF unit tests passed on
  the new environment. The real CGenFF and CHARMM-GUI integration tests (`test_cgenff_backend.py`,
  `test_charmm_gui_gromacs.py`) were skipped for missing untracked data, so the pin is not shown against them here.
- Affected tests locally: `test_dd245_plip_conda_only.py` (the one test that reads `environment.yml`) and the CI
  docs-path test, 9 passed.

### Not done, and follow-ups

- **The maintainer's `dock2md` env is not repaired by this.** It still has conda's `libtorch 2.5.1` beside PyPI
  `torch 2.14.0` and its `nvidia-*` wheels (5.3 GB) until it is rebuilt from the edited file (dry-run first), or the PyPI
  `torch`, its `nvidia-*` wheels and `triton` are uninstalled and `conda install "pytorch>=2.8"` is run, followed by a
  check that `import torch` and `admet-ai` work. Not done here; it changes an environment people are using.
- Whether anything on the OpenFF route uses NAGL at runtime was not traced; the suite result above is the evidence that
  it still works.
- The solve is dated 2026-10-03; conda-forge moves.

Related: DN-022 (the measurements and the options), DD-159 (install profiles), DD-245 (pip must not replace a conda
package), DD-297 (the layout the two stale tests described).


### Addendum (2026-10-03) — the pin on the CGenFF and CHARMM-GUI routes, and the maintainer's environment

Two items the entry above left open are now closed. Thread limit 8 for every run below.

**A clean build, locally, with the licensed data.** `conda env create -f environment.yml` on the merged file
(conda 26.7.2) gives `pytorch 2.10.0` from conda-forge (CPU, `torch.version.cuda` is `None`), `torch` 98 MB, no `nvidia`
or `triton` directory, 3.8 GB in all, `openff-nagl 0.6.1`, `openff-toolkit 0.18.1`, and `chemprop 2.2.4` (inside the
`<2.3` pin of DD-258). In it, with the untracked CGenFF, CHARMM-GUI and donepezil data of the canonical checkout
symlinked into a throwaway worktree at `main`: the real CGenFF integration tests (9) and OpenFF tests (5) passed, and
so did the two CHARMM-GUI tests that do not prepare a receptor. One CHARMM-GUI test failed and one skipped (it needs two
Windows-side directories). The failure is not this change: the real CHARMM-GUI job is the 4EY7 system with the same two
gaps, which DD-311 refuses, and it fails identically in the old environment (`torch 2.14.0+cu130`). The test was stale
and is fixed in #338, with an addendum to DD-311. After that fix the same file passes with the real
`cgenff_charmm2gmx.py`, `pdb2gmx`, `editconf`, `solvate` and `genion`. So the pin is now shown against the CGenFF and
CHARMM-GUI routes, which the hosted run had to skip.

**The maintainer's `dock2md` environment is repaired.** Not by the route named above: a `conda install "pytorch>=2.8"`
dry-run in that 338-package environment was still solving after 9.5 minutes. Instead the PyPI CUDA `torch 2.14.0` was
replaced by the CPU build of the same version from PyTorch's CPU index (`torch 2.14.0+cpu`, a 196 MB wheel, installed
with `--no-deps`), and the 19 packages only it needed were uninstalled (`triton`, fifteen `nvidia-*`, `cuda-toolkit`,
`cuda-bindings`, `cuda-pathfinder`). About 4.5 GB was freed. `pip check` reports the same two `openbabel` notes as
before; `import torch`, `admet_ai` and `chemprop` work; and the fast suite on that environment passes (exit 0, 5,613
passed, 16 skipped, 109 deselected, tree `main` at `6a63970`). This touched only that local conda environment, not
`environment.yml` or any file in the repository, and the workstation has no NVIDIA GPU visible, so the CUDA wheels
there were never usable. Once the environment was confirmed fine, the pre-repair backup (package lists and step logs,
68 KB; the CUDA wheels themselves were never copied) was deleted at the maintainer's request, together with the pip
download cache that still held the CUDA wheels (3.4 GB) and the four CUDA/NVIDIA entries of conda's package cache
that conda listed as unreferenced (0.5 GB). What is left in that environment, and not touched:

- conda's `libtorch 2.5.1` still sits beside the pip `torch`, so it still has two PyTorch builds, though no CUDA stack;
  a rebuild from `environment.yml` removes that too.
- `openff-nagl` is still 0.5.5 there while `dock2md-ci` and every fresh build have 0.6.1.
- `chemprop` is 2.3.1 there, above the `<2.3` pin of DD-258 that `environment.yml` declares.

**A GPU user keeps CUDA PyTorch.** The CPU build above is what a machine without a CUDA driver gets: conda-forge chooses
the build from the `__cuda` virtual package. A dry-run of the merged `environment.yml` with `CONDA_OVERRIDE_CUDA=12.4`
(a simulated CUDA machine) solves to `pytorch 2.10.0 cuda129_mkl_py312` with the CUDA 12.9 `libtorch`, `libcublas` and
`nccl`, so a user with a GPU gets a CUDA PyTorch from conda-forge, not the PyPI CUDA wheels that used to be laid over
conda's `pytorch 2.5.1`. Nothing in `src/` calls a torch device API: `torch` appears only in the ADMET backend, which
defers the `admet_ai` import, and the package's GPU paths (`--device gpu`) are OpenMM's and GROMACS's.

## DD-318 — [CLOSED — resolved by DD-371] `--resume` of an interrupted OpenMM stage duplicates `StateDataReporter` rows between the last checkpoint and the kill

**Date:** 2026-10-03
**Status:** **Closed — resolved by DD-371 (2026-10-15); re-verified 2026-10-24.** The Decision below's candidate was implemented as DD-371 (truncate the state table and DCD to the checkpoint before appending; a continuity check requires strictly increasing steps). A live re-probe of this entry's scenario on `6397d9c` (openmm on CPU; SIGKILL at 12 state rows, past the 10 ps checkpoint; `--resume`, rc 0) gave exactly the 20 planned rows, steps 500 to 10000 strictly increasing, no duplicates, and a 10-frame DCD: not reproducible.

### Problem

Probe on `origin/main` 50ebad1: VAL-004 for 2 ns, SIGKILL at about 366 ps of production, then `md run --resume`. It exits 0, reuses the prepared
system (md5 of `prep/system.pdb` and `system.xml` identical before and after, DD-306), and the production DCD has exactly 200 frames with strictly
increasing time and no duplicates. `production.state.csv` has 2006 rows for 2000 ps: times 361 to 366 ps are written twice and the time column
steps backwards once (366 then 361).

`openmm_backend.py` writes a `StateDataReporter` row every 500 steps (1 ps) and a checkpoint every 5000 steps (10 ps), and on resume appends
(`append=resumed`) while the run restarts from the last checkpoint. So a kill between checkpoints always duplicates up to nine rows. The DCD
has the same 5000-step interval as the checkpoint, so it escaped here only because the kill landed between frames; a kill in the instant after a
frame is written and before its checkpoint is saved would duplicate one frame. That window is a hypothesis, never exercised.

### Decision

None yet. Candidate: on resume, truncate `production.state.csv` (and, to close the hypothesis, the DCD) to the checkpoint's time before appending.
Open questions for the owner: whether any reader of the CSV assumes monotonic time (not checked), and whether the DCD window justifies
truncating the trajectory too.

### Evidence

`EV-BENCH-233` and `experiments/OPENMM_CAMPAIGN_2026-10/FINDINGS.md` (F-13), one kill point only. The production DCD's 200 frames, strictly increasing time and absence of duplicates were re-verified from the archived run (`parity_probes/logs/b05_dcd_check.out`).

### Not verified

Other kill points, other stages (nvt, npt), GROMACS resume parity, and which analyses read the state CSV. The fix's remaining gaps are in DD-371's "Not done".


## DD-319 — [VALIDATED — no code change] OpenMM seed handling: an unset seed is the fixed seed 0, and the Langevin integrator is never seeded

**Date:** 2026-10-03
**Status:** **Validated — no code change** (2026-10-24, option (d); see Resolution). Probed (campaign F-12), low severity, unchanged and now documented in `docs/USAGE.md`; a behaviour change, (a) to (c), stays open.

### Problem

Probe, OpenMM 8.5.2 on the Reference platform with a 125-particle Lennard-Jones box (not a package run): `setVelocitiesToTemperature(T, 0)` returns
identical velocities every call, no seed returns different ones, and seed 1 differs from seed 0. A `LangevinMiddleIntegrator` without
`setRandomNumberSeed` gives different trajectories from the same start and velocities, and one seeded 7 gives identical ones.

In the package (`openmm_backend.py`, the production-stage velocity setup), an unset `protocol.seed` becomes `None` and then seed 0, so every
unseeded single OpenMM run starts from identical velocities; GROMACS uses -1, which is random. `setRandomNumberSeed` is never called, so a
declared seed does not make an OpenMM run reproducible, as `gen_seed` alone does not for GROMACS.

Replicas are not affected: `md_replicas.resolve_replica_seeds` gives distinct per-replica seeds (declared + k - 1), and the five-replica campaign
runs started from different velocities. The handoff's hypothesis that replicas are not independent is therefore not confirmed.

### Decision

Option (d) was taken on 2026-10-24: leave as is and document it. The options not taken: (a) draw a random velocity seed when none is declared, for parity with GROMACS; (b) seed the integrator from the stage seed so a declared seed reproduces a run; (c) both. (b) would make OpenMM stricter than the GROMACS path.

### Evidence

`EV-BENCH-233` and campaign `FINDINGS.md` (F-12); the probe script and its output are `parity_probes/seed_probe.py` and `parity_probes/logs/seed_probe.out` (the standalone Lennard-Jones probe, not a package run).

### Not verified

Reproducibility of a full OpenMM run on the GPU platform with a seeded integrator (the CUDA platform is not bit-reproducible by default).

### Resolution (2026-10-24)

Option (d): no code change. The behaviour is unchanged and is now stated in `docs/USAGE.md` (the `seed` row, the `engine: openmm` keys paragraph, the §8c example). Re-verified on `6397d9c`, adding one point the 2026-10-03 probe did not record: `seed: -1`, GROMACS's randomize sentinel, is the fixed seed 0 under OpenMM.


## DD-321 — [IMPLEMENTED] The provenance, methods paragraph and citation of an OpenMM run name GROMACS as the engine

**Date:** 2026-10-03
**Status:** **Implemented** (2026-10-03, option (a); see Resolution), in a draft PR awaiting the owner's merge. Found by reading the provenance of the campaign's own OpenMM runs (campaign F-15). The entry was first filed as the owner's call because a remedy that changed the manifest would be Lane 3; option (a) changes no manifest and `publication_provenance.py` is not a frozen file, so it was made as a bug fix on that reading. The owner's go-ahead is not recorded here: the merge of that PR is it. Revised after an independent review, which showed the manifest does carry an engine discriminator (see Problem).

### Problem

Every OpenMM run's publication-facing text names GROMACS as the simulation engine. In the batch-2 run `b03_VAL-004_x5` (`engine: openmm`, Dock2MD 0.3.0rc2, main `50ebad1`):

- `PROVENANCE.md` line 8 reads "MD engine: GROMACS (openmm 8.5.2.dev-36a30cb)" and line 39 "GROMACS version: openmm 8.5.2.dev-36a30cb".
- The methods paragraph, which tells the reader to paste it into a manuscript, begins "Molecular dynamics simulations were performed with GROMACS openmm 8.5.2.dev-36a30cb".
- `CITATION.txt` lists "GROMACS openmm 8.5.2.dev-36a30cb" with `https://www.gromacs.org/`, and no OpenMM entry.

Cause, read from source: `publication_provenance._md_engine_identity` returns GROMACS whenever `md_stage.gromacs_version` is truthy, on the stated premise (a DD-098 follow-up comment) that the field is "populated for GROMACS only". `md_run_orchestrator` fills it for OpenMM too, with the OpenMM version string (`gmx_version=_openmm_version_string()`; the orchestrator's own comment points at DD-079's status note), so the premise is false and the inference always answers GROMACS. The tests that cover this build the OpenMM case with `gromacs_version=None` (`tests/unit/test_dd098_md_provenance.py`, two places), a state no real run produces, so they pass while the real output is wrong.

The manifest does carry an engine discriminator the builder does not use. `md_stage.execution` (DD-261, campaign F-17; `run_manifest.py`) is `{"engine": "openmm", "device_preference": ..., "platform": ...}` for an OpenMM run (verified in the batch-2 manifests) and `None` for a GROMACS run. An earlier draft of this entry said the manifest had no engine field; that was wrong, and the author had printed the `execution` key and overlooked it.

The GROMACS-specific wording is not the only false statement in that file. It also records `tcoupl='v-rescale'` and `pcoupl='c-rescale'` as "preserved as declared" for a run that used neither (see DD-322).

### Decision

None yet. Options: (a) key `_md_engine_identity` on `md_stage.execution["engine"]` when present, falling back to GROMACS only when it is absent, which needs no manifest change and leaves GROMACS manifests as they are; manifests written before DD-261 have `execution` unset, so a fallback on the `openmm` prefix of `gromacs_version` is still needed for them; (b) add an explicit `engine` field to `MDStageDetail` and `MDStageDetailV2` (schema addition, version bump, default for old manifests); (c) infer from the version string's `openmm` prefix alone, which works today and is fragile. Whichever is chosen, the OpenMM case needs a real test fixture (`gromacs_version` and `execution` set as the backend sets them), a `CITATION.txt` entry for OpenMM, and the methods paragraph reviewed for other GROMACS-only phrasing.

### Evidence

`EV-BENCH-234`; campaign `FINDINGS.md` F-15; the generated files of the batch-2 runs (`results_batch2/b03_VAL-004_x5/PROVENANCE.md`, `CITATION.txt`, `run_manifest.json`, the last showing `md_stage.execution.engine = "openmm"`); `src/dock2md/publication_provenance.py` (`_md_engine_identity`), `src/dock2md/md_run_orchestrator.py`, `src/dock2md/openmm_backend.py` (`_openmm_version_string`), `src/dock2md/run_manifest.py` (`MDStageDetail.execution`); DD-079, DD-261.

### Resolution (2026-10-03)

Option (a), with the version-prefix fallback the Decision paragraph asked for. `publication_provenance._md_engine_key` answers "openmm" or "gromacs" from, in order: `md_stage.execution["engine"]` (DD-261); an `openmm` prefix on `gromacs_version` (an OpenMM manifest written before DD-261); a bare truthy `gromacs_version` (GROMACS, including the word "unknown" a failed probe records). With nothing recorded the answer stays OpenMM, as before. A new `_md_engine_version` drops the backend's own "openmm " prefix, so the text reads "OpenMM 8.5.2.dev-36a30cb" and not "OpenMM openmm 8.5.2.dev-36a30cb". Every consumer now goes through these two functions: the methods sentence, the software sentence, the `CITATION.txt` entry (which gets the OpenMM homepage that was already in the table), the "MD engine:" line, and the label of the version line in the Molecular Dynamics section, which read "GROMACS version:" unconditionally and now names the engine. No manifest field is added or changed, and a GROMACS manifest renders exactly as before.

Tests: `tests/unit/test_dd321_openmm_provenance_engine.py` builds the OpenMM stage as the backend does (the version string in `gromacs_version`, `OpenMMResolvedExecution.as_manifest_dict()` in `execution`), with and without `execution`, and also pins the GROMACS case, the failed-probe case, the precedence of the recorded engine over the version string, and the no-version case. Against the unfixed `origin/main` source 12 of its 14 tests fail; the other two are the GROMACS and failed-probe cases, which were never wrong. The two DD-098 tests that covered OpenMM with `gromacs_version=None` now use the realistic stage, so the fixture no longer pins a state no real run produces.

Checked on real output: `CITATION.txt` and `PROVENANCE.md` regenerated from the batch-2 manifests `b03_VAL-004_x5` and `b01_VAL-006_rerun` (both `execution.engine = "openmm"`, `gromacs_version = "openmm 8.5.2.dev-36a30cb"`) contain no occurrence of "GROMACS". The citation lists "OpenMM 8.5.2.dev-36a30cb" with https://openmm.org/, the run section reads "MD engine: OpenMM (8.5.2.dev-36a30cb)", and the methods paragraph begins "Molecular dynamics simulations were performed with OpenMM 8.5.2.dev-36a30cb". The methods paragraph of those runs has no other GROMACS-only clause: the paragraph is built only when `effective_mdp` or `system_composition` was captured, the clauses that name GROMACS settings (the PME grid, LINCS, the thermostat groups) read `effective_mdp`, and an OpenMM run records neither field (`_build_openmm_stage_detail`), so it falls back to the one-sentence form. The regenerated paragraph above confirms that for the two real manifests; the other clauses were not each read.

Not changed: the "Validation history" lines that record `tcoupl` and `pcoupl` as preserved for an OpenMM run (DD-322); the solvation sentence, which states the declared margin and not how OpenMM realised it (DD-267 decision N1); and `CITATION.txt` still carries no literature reference for any tool, GROMACS or OpenMM, because the file says Dock2MD does not bundle citation text for third-party tools.

### Not verified

Whether any OpenMM-derived text was already used in a manuscript or a shared report; and the behaviour on a real manifest written before DD-261 (the fallback is covered by a constructed stage only, since no such OpenMM manifest is archived).


## DD-322 — [IMPLEMENTED] `engine: openmm` accepts and ignores eight GROMACS-vocabulary protocol keys, and the plan records two of them as 'preserved as declared'

**Date:** 2026-10-03
**Status:** **Implemented** (2026-10-05; see Resolution), as option (a) on the owner's decision of that day: the run records what OpenMM used, and a non-default value of a key OpenMM does not read is refused when the config is read. It touches the execution path and the YAML public API, which are closed or frozen, so the evidence is `EV-BENCH-240`. Probed through the package (campaign F-16). Revised after an independent review of the first filing.

### Problem

`engine: openmm` accepts a set of GROMACS-vocabulary protocol keys, carries most of them into the execution plan, and never uses them. Probed on `origin/main` `6a63970`. The OpenMM probe config (`parity_probes/inputs/nondefault_openmm.yaml`) set `tcoupl: nose-hoover`, `pcoupl: parrinello-rahman`, `timestep_fs: 4.0`, `constraints: all-bonds` and `advanced:` `tau_t_ps: 5.0`, `tau_p_ps: 20.0`, `compressibility_bar: 1.0e-6`, `emtol_kj_mol_nm: 10.0`, `energy_output_interval_ps: 0.5`:

- `dock2md validate-config --kind md` returns "OK ... is a valid md config" (exit 0), with no engine-specific warning.
- `ExecutionPolicy.build_plan` builds the plan and carries tau_t, tau_p, compressibility, emtol and the energy interval into the stage protocols. Its validation outcomes are only partly informative: `tcoupl` and `pcoupl` are recorded as "preserved as declared", `pcoupltype` as "within declared scope" (it only checks for membrane types), and the other five keys carry no outcome line at all.
- `openmm_backend.py` reads only `trajectory_interval_ps`, `timestep_fs`, `seed`, `pressure_bar`, `temperature_k`, the stage and production lengths, `constraints`, `advanced.cutoff_nm` (DD-301) and `em_nsteps`. It builds a `LangevinMiddleIntegrator` and a `MonteCarloBarostat`, minimises with OpenMM's default tolerance, and reports state every 500 steps. `tcoupl`, `pcoupl`, `pcoupltype`, `tau_t_ps`, `tau_p_ps`, `compressibility_bar`, `emtol_kj_mol_nm` and `energy_output_interval_ps` have no effect.
- OpenMM has its own keys for part of this: `openmm.friction_per_ps` (Langevin friction), `openmm.checkpoint_interval_steps`, `openmm.state_report_interval_steps` and `openmm.platform` (`md_workflow_config.py`, applied in `md_run_orchestrator.py`). The defaults, 1.0 per ps and 500 steps, are what the probe runs used. None of the GROMACS-vocabulary keys is mapped to them.

GROMACS honours the same keys. A separate GROMACS run (`parity_probes/inputs/run_keys.yaml`) used different non-default values of them (`tau_t_ps: 1.0`, `tau_p_ps: 5.0`, `compressibility_bar: 1e-5`, `emtol_kj_mol_nm: 500`, `energy_output_interval_ps: 0.5`, `cutoff_nm: 1.0`, all-bonds at 2 fs, the same two coupling-algorithm names) and its `.mdp` files carry `tau-t = 1.0`, `tau-p = 5.0`, `compressibility = 1e-5`, `emtol = 500.0`, `nstenergy = 250`, `rvdw = rcoulomb = 1.0`, `tcoupl = nose-hoover` and `pcoupl = parrinello-rahman`. Of these only the cutoff is also honoured by OpenMM (DD-301); the silent no-op is specific to OpenMM for the rest.

The harm reaches the provenance even without non-default values: the shipped templates declare `tcoupl: v-rescale` and `pcoupl: c-rescale`, and an OpenMM run's `PROVENANCE.md` states both as "preserved as declared" for a run that used a Langevin thermostat and a Monte Carlo barostat (see DD-321).

### Decision

Option (a) was chosen on 2026-10-05; see Resolution. The options were: (a) engine-aware realization: for OpenMM the plan and provenance record what was actually used (the Langevin-middle integrator, its friction, the Monte Carlo barostat and its frequency), and the GROMACS-only keys are refused when set to anything other than the shipped default, so the visible defaults still load; (b) map the keys that have a clean OpenMM counterpart: `energy_output_interval_ps` to `openmm.state_report_interval_steps` is a unit conversion at the timestep, while `tau_t_ps` to `openmm.friction_per_ps` is not an equivalence between thermostats and would need its own justification (DD-136's study found the cutoff-sensitivity literature silent, and the same caution applies); (c) leave the behaviour and state it in the OpenMM documentation. A refuse-on-presence rule is not available, because the template defaults for `tcoupl` and `pcoupl` are visible keys.

### Evidence

`EV-BENCH-234`; campaign `FINDINGS.md` F-16; `experiments/OPENMM_CAMPAIGN_2026-10/parity_probes/` (configs, generated `.mdp` files, logs); `src/dock2md/execution_policy.py` (`MDStageProtocol`, `_validate_thermostat_barostat`, `_validate_pcoupltype`), `src/dock2md/openmm_backend.py`, `src/dock2md/md_workflow_config.py` and `src/dock2md/md_run_orchestrator.py` (the `openmm:` keys).

### Not verified

That the OpenMM thermostat and barostat are what a user would want in place of the declared ones; the effect of the unread keys on results (a 14 ps probe cannot show it); and whether DD-138 (which put the coupling constants on the engine-neutral plan) intended OpenMM to read them.

### Resolution (2026-10-05)

Option (a). Three parts.

**Refusal at config-read time** (`md_workflow_config.py`). For `engine: openmm`, `protocol.tcoupl`, `pcoupl`, `pcoupltype` and `protocol.advanced.tau_t_ps`, `tau_p_ps`, `compressibility_bar`, `emtol_kj_mol_nm`, `energy_output_interval_ps` are refused when set to anything but their default; the refusal names every offending key, its value, the default, what OpenMM does instead, and says that `engine: gromacs` honours the key. The defaults are the ones the shipped templates declare (`v-rescale`, `c-rescale`, `isotropic`; `tau_t_ps` 0.1, `tau_p_ps` 2.0, `compressibility_bar` 4.5e-5, `emtol_kj_mol_nm` 1000.0), so no shipped template and no corpus OpenMM YAML is refused (a test runs the refusal over their `protocol:` blocks). The default is compared without regard to case or padding, as GROMACS and `ScientificValidator` read these names (`V-rescale`, the spelling of the GROMACS manual, is the default too). `energy_output_interval_ps` has no default, so any value is refused for OpenMM and the message points to `openmm.state_report_interval_steps`. The table of defaults lives beside the key sets in `md_workflow_config.py` and is pinned to `ExecutionPolicy`'s own defaults by a test, so a changed default cannot leave the refusal refusing the new default or accepting the old. The check runs on the engine after the command-line override is applied, so `--engine openmm` over a YAML that says gromacs reaches it too. A visible `null` `advanced:` block still loads.

**No false outcome** (`execution_policy.py`). `ScientificValidator.validate_stage` and `ExecutionPolicy.build_plan` take `engine` (default `"gromacs"`, so every GROMACS caller is unchanged, which a test pins by comparing the two plans). For OpenMM the three coupling keys it does not read produce no validation outcome (the Type D membrane refusal of `pcoupltype` still applies to either engine, for a config that did not come through the loader): the DD-063C taxonomy has no type for "the engine realised this differently", and a Type B "preserved as declared" outcome states a protocol the run did not use. The engine-neutral plan still carries the values (they can only be the defaults now); only the claim is gone.

**What OpenMM used is recorded and stated.** `md_stage.execution` of an OpenMM run gains a `realization` entry (`md_run_orchestrator._openmm_execution_record`): `LangevinMiddleIntegrator`, the friction read from the backend object that ran (`openmm.friction_per_ps`, default 1.0), `MonteCarloBarostat (isotropic)` with its frequency read from OpenMM's own default (25 steps), and the minimiser (OpenMM `LocalEnergyMinimizer`, default tolerance). `PROVENANCE.md` states it in a "Coupling (OpenMM)" line in the Run section and says the GROMACS coupling keys are not used by this engine. A manifest written before this change has no `realization` and renders no such line.

Tests: `tests/unit/test_dd322_openmm_protocol_keys.py`, 35 tests. With the names the change adds given placeholders on `origin/main` `8162d2e`, 18 fail and 17 pass; removing the engine skip and the refusal fails 12. The 236 existing tests of the execution policy, the config loader, the orchestrator dispatch, DD-321 and DD-167 pass unchanged. Evidence is `EV-BENCH-240`.

An independent review (2026-10-05) found, and this revision fixes: a default spelt in another case (`V-rescale`) or with padding was refused although it loaded and ran before; `tcoupl: null` was reported as an unread key instead of by the type check; the Type D membrane refusal of `pcoupltype` was skipped at plan time for OpenMM; the test count of the existing tests was wrong (it included the new ones); and leftover text of the Proposed state.

This is a behaviour change to the YAML public API: a config that set one of these keys to a non-default value under `engine: openmm` loaded and ran before and is refused now. That is the point (the value was never used), and it is in the CHANGELOG.

What is not done: the Colab notebook still offers a thermostat (`nose-hoover`) and a barostat (`parrinello-rahman`) dropdown whatever the engine, so a notebook run with `engine: openmm` and either choice is now refused (`colab/FINDINGS.md` F-30); the other OpenMM gaps of this family are separate entries (DD-319 the seed, DD-323 the 4 fs caveat, DD-318 the state CSV); the OpenMM cutoff default is decided separately; `tau_t_ps` is not mapped to `openmm.friction_per_ps` (different quantities, DD-136's caution). Not verified: a non-default `openmm.friction_per_ps` through a real run (the record reads it from the backend object, covered by a unit test), the CHARMM-through-OpenMM route, and a multi-replica OpenMM run.

## DD-323 — [VALIDATED — no code change] A 4 fs run without hydrogen mass repartitioning is accepted by both engines and records no caveat; protocol identity already keeps it out of v1 evidence

**Date:** 2026-10-03
**Status:** **Validated — no code change** (2026-10-24, option (d)). The behaviour is unchanged and is now stated in `docs/USAGE.md`: no hydrogen mass repartitioning exists on either engine (GROMACS runs without `-heavyh`; the OpenMM backend has no hydrogen-mass option), a 4 fs `all-bonds` run is accepted, and protocol identity already keeps it out of v1 evidence (DD-153). The record-level caveat (option (a)) stays open with the frozen execution policy (CLAUDE.md section 5).

### Problem

Archival identity and user-facing execution treat a 4 fs timestep differently, and only the second says nothing about it.

- DD-153 and `validation/protocol_identity.py` already keep a 4 fs run out of v1 evidence: `timestep_fs` is classed as protocol-shaping, because "a 4 fs run is a different physical model (it requires HMR, which Dock2MD does not implement), so it must not be archivable as v1 evidence". That rule is enforced where it belongs.
- The execution policy (DD-063C, `execution_policy._validate_timestep_constraints`) refuses a timestep above 2 fs only when the constraints are not `all-bonds`. `timestep=4.0fs, constraints='all-bonds'` is recorded as "internally consistent" and run. Nothing in the plan, the manifest or the generated provenance says that no hydrogen mass repartitioning was applied. The OpenMM backend has no hydrogen-mass option (no `hydrogenMass` argument) and GROMACS is run without `-heavyh` (no HMR option anywhere in `src/`).

So a user can declare 4 fs with `all-bonds`, both engines take it, and the record of the run reads as an ordinary protocol. Probed on `origin/main` `6a63970`, apo FKBP12, 26,918 atoms, through `md run`:

- OpenMM (CPU) integrates at 4 fs: the production state reporter writes a row every 500 steps and the rows are 2.00 ps apart (1.00 ps at 2 fs), and the manifest records the "internally consistent" outcome. 10 ps of production: mean temperature 301.3 K (SD 1.2) at 4 fs against 299.1 K (SD 3.2) at 2 fs with h-bonds.
- GROMACS 2026.3, 20 ps of production with energy output every 0.05 ps: temperature 300.37 K (SD 1.73) at 4 fs against 299.76 K (SD 2.03) at 2 fs; potential energy -350,355 against -349,439 kJ/mol (about 1.3 SD); conserved-energy drift -84 against +31 kJ/mol per ps (opposite signs, noise-limited at this length).

Both engines ran to completion with no error or warning. At this length the probe shows no detectable effect, so it neither confirms nor refutes the HMR requirement; the claim that 4 fs without HMR is a different physical model rests on DD-153, not on this data.

### Decision

Option (d) taken 2026-10-24: no code change — the behaviour is now documented in `docs/USAGE.md` (the `timestep_fs` coupled-check bullet). Options (a) (record the caveat in the validation outcomes and provenance), (b) (refuse above 2 fs on both engines) and (c) (implement HMR — a v2 protocol change) all touch the frozen execution policy or the protocol itself and stay open.

### Resolution

Option (d): no code change. The behaviour is unchanged and is now stated in `docs/USAGE.md` (the `timestep_fs` coupled-check bullet), which also carries the DD-153 archival point. The record-level caveat (option (a)) stays open with the frozen policy.

### Evidence

`EV-BENCH-234`; campaign `FINDINGS.md` F-17; `experiments/OPENMM_CAMPAIGN_2026-10/parity_probes/` (configs, state CSVs, manifests, `.mdp` and `.edr` files); `src/dock2md/execution_policy.py`; `validation/protocol_identity.py`; DD-153 (`DESIGN_DECISIONS_part4.md`).

### Not verified

Stability or accuracy at 4 fs over a production-length run (the probes were 10 to 20 ps on a 107-residue protein with no ligand); a protein-ligand complex at 4 fs; and how the GROMACS conserved-energy drift scales with run length. A converged answer needs the multi-nanosecond runs this probe deliberately avoided.


## DD-324 — [IMPLEMENTED] GROMACS preparation is not repeatable (genion places ions randomly) and `md run --resume` re-runs it, replacing the prepared system under a finished trajectory

**Date:** 2026-10-03
**Status:** **Implemented** (2026-10-05; see Resolution), as option (a): the prepared system is reused when its inputs are identical, as DD-306 does for OpenMM. Probed through the package (campaign F-18). The preparation backend is infrastructure (frozen, CLAUDE.md section 5), so the owner decided this on 2026-10-05; the genion seed of option (b) was not chosen.

### Problem

GROMACS preparation is not repeatable, and `md prepare` and `md run --resume` repeat it. Probed on `origin/main` `6a63970` with FKBP12 apo (26,918 atoms, net charge +1 e, so one chloride is added):

- Three identical preparations gave byte-identical coordinate bodies for `receptor_processed.gro`, `system_box.gro` and `system_solv.gro` (`pdb2gmx`, `editconf` and `solvate` are deterministic), but three different `system_ions.gro` bodies (md5 56f16969, a3a1e2e0, d2427d76): `gmx genion` places the neutralizing ion at a random water, and Dock2MD passes it no seed.
- `md prepare` into an existing workspace replaced `prep/system_ions.gro` (56f16969 to 8e73388b).
- `md run --resume` into a finished 14 ps run reported "System preparation ... done (0.5s)" first, then "resuming after 4 completed stage(s)", and replaced `prep/system_ions.gro` (d7b33746 to 9de8644f). `sim/production.xtc` (md5 15ce6574) and `sim/production.tpr` (fed9c92f) were byte-identical before and after.

So the simulated trajectory stays self-contained and the analysis stays valid, because the stage inputs are the `.tpr` and `.gro` files of the stages already run. What is lost is provenance: the prepared system on disk is no longer the one that was simulated. The orchestrator's own comment says the preparation step "is never itself ledger-resumed". On OpenMM the same behaviour replaced a system under a finished trajectory and gave wrong analysis, which is why DD-306 reused the prepared system; GROMACS escapes the worse consequence only because it carries state in the `.tpr`.

### Decision

None yet. Options: (a) reuse an existing prepared system when the inputs fingerprint-match, as DD-306 does for OpenMM, which is the engine-neutral fix; (b) pass `genion` a seed derived from the run so preparation is repeatable; (c) leave it and record in the provenance that `prep/` may postdate the trajectory. (a) and (b) can be combined.

### Evidence

`EV-BENCH-234`; campaign `FINDINGS.md` F-18 (two of the quoted md5s, 56f16969 and d7b33746, were printed to the console and the workspace was then overwritten by the action under test, so they are recorded only in `parity_probes/summaries/CONSOLE_RECORDED_VALUES.txt` and are not archived; the others are in `parity_probes/summaries/`); `experiments/OPENMM_CAMPAIGN_2026-10/parity_probes/` (configs, logs, md5 records of the three preparations); `src/dock2md/md_run_orchestrator.py` (the resume path); DD-306.

### Not verified

A resume that interrupts a stage part-way (only the finished-run path was run), whether a re-prepared topology could ever differ in composition from the original (it should not, since `genion` only swaps a water for an ion), and neutral systems, where `genion` adds nothing and the preparation may be fully repeatable.

### Addendum (2026-10-03) — a resume that interrupts a stage part-way (EV-BENCH-235)

The "Not verified" list above named a part-way interruption. It was probed on `origin/main` `fe99715` with the same FKBP12 apo system, a 40 ps GROMACS production stage, interrupted after about 1 MB of trajectory, once with SIGKILL and once with SIGINT sent to the process group (what Ctrl-C does). Both resumes exit 0 and give a valid trajectory (41 frames, 0 to 40 ps, strictly increasing time, no duplicate times, 26,918 atoms), and both again replaced `prep/system_ions.gro`, so the finding above stands unchanged for interrupted runs. SIGKILL left the stage `running` with no checkpoint, because the first checkpoint of a run this short is written only at the end (Dock2MD sets no checkpoint interval, so `mdrun` uses its 15-minute default), and the stage re-ran from step 0. SIGINT made `mdrun` write a checkpoint and exit; Dock2MD recorded the stage as `failed`, and the resume again re-ran it from step 0 and did not use the checkpoint (`production.log` of both resumes: `init-step = 0`, no "Reading checkpoint", the only "Writing checkpoint" at step 20000, the end; archived under `p3_interrupt/recheck/`). That a stage-granular resume throws away a usable checkpoint is DD-158's observation, made there on a production stage of a replicated run; this probe adds only that the checkpoint a SIGINT leaves is equally unused. Still not verified: neutral systems, where `genion` adds nothing.

### Addendum (2026-10-04) — a refused resume no longer rewrites `prep/` (DD-325)

DD-325 (b) moved the compatibility check ahead of preparation, so an invocation that `--resume` refuses no longer replaces the prepared system. An accepted resume still re-ran preparation at that point; the Resolution below closes that.

### Resolution (2026-10-05)

Option (a), in `GROMACSPreparationBackend` (`gromacs_backend.py`), wrapping the unchanged `PreparationEngine`. No seed is passed to `genion`: that edits `solvation.py`, and the owner chose reuse alone. After a preparation the backend writes `prep/prepared.json`: a fingerprint of the inputs, the fields of the `PreparedSystem` (paths relative to `prep/`, net charges, ions, GROMACS version, resolved solvation), and a checksum of every file the engine wrote or rewrote during the call. A later call, whether `md run --resume`, `md prepare`, or a fresh run into the same workspace, reuses the system when the schema and fingerprint agree and every recorded file still has its checksum. Otherwise it removes the record first and prepares afresh, which is what always happened. Reuse never raises: an unreadable record, a missing file or a fingerprint that cannot be built means a normal preparation, and a record that cannot be written costs only the later reuse.

The fingerprint holds the mode (apo or complex), the SHA-256 of the receptor file, the force-field family, the resolved solvation, the `ff_dir` overrides, the GROMACS version string, a schema tag, dock2md's version and a SHA-256 of the source of the modules that build the system (`preparation_engine`, `solvation`, `topology_merge`, `force_field_policy`, `receptor_gaps` and the backend itself). For a complex it also holds the ligand's topology, parameter and coordinate files, the paths of the topology and parameter files, its net charge, and the docked pose's elements and coordinates. The ligand files are digested with ACPYPE's creation line left out. The first real complex run showed why: ACPYPE writes "created by acpype ... on <date>" as line one of each file and the orchestrator re-parameterises on every invocation, so the raw digest changed on each resume and nothing was ever reused. The unit tests, which use stable fake files, did not show it. Only that line is dropped, so a change of parameters or coordinates still regenerates. The merged topology includes the ligand `.itp` and `.prm` from outside `prep/` by the path they were given, so those files are covered by the fingerprint's digest of their content and by their path, not by the record's checksums; the path matters because a copied workspace would otherwise reuse a topology that still points into the original, and fail or silently use the original's ligand once that is changed. The `ff_dir` overrides enter the fingerprint by path, not by the content of the force-field directory, so an edit inside a force-field directory that has the same path is not noticed (topologies include the force field by reference, so most edits reach the run anyway).

What reuse skips, and why that is acceptable: the receptor chain-gap refusal (DD-311) and the terminus probe of `pdb2gmx` do not run again on a reused system. The same receptor bytes passed them when the record was written, by the same preparation code, which is why that code's version and source digest are in the fingerprint. The first version of this change relied instead on the resume gate refusing a different dock2md version. That gate covers only `--resume`; `md prepare` and a fresh run into an old workspace have none, `__version__` is fixed across development commits, and the package's own refusal message tells the user to start a fresh run, so a system built before a fix such as DD-311 could have been reused by exactly the run the message recommends. A change to any of those modules now means a normal preparation.

Tests: `tests/unit/test_dd324_gromacs_prepared_system_reuse.py`, 32 tests with a fake engine that writes a different `system_ions.gro` on every call. Against the unfixed source, with the names the change adds given placeholders so the module imports, 7 fail and 25 pass. The 25 are controls that regenerate or fall back, and cannot fail on source that never reuses; their value is against a later change that reuses too much, and the three that pin the ligand path, dock2md's version and the preparation source were checked by removing each input from the fingerprint, which made exactly those three fail. Evidence is `EV-BENCH-238`.

An independent review (2026-10-05) found, and this revision fixes, the missing version and source digest, the missing ligand paths, a fingerprint built outside the guard (an unreadable file raised a raw error from the backend instead of the engine's own message), and gaps in the tests (a `.prm`, the net charge and the `ff_dir` override). It also found a stale comment in `preparation_engine.py` (`_prepare_receptor`: "Preparation is repeated on `--resume`, so this applies there too"), which is no longer true of the backend. That file is under the preparation freeze and was not edited; the comment is for the owner to correct.

One consequence to know: a fresh run into a workspace that already holds a matching `prep/prepared.json` now reuses that system instead of drawing a new ion placement. A new, independent system for the same inputs needs a new workspace or the removal of `prep/prepared.json`.

The one visible change to a fresh run: `prep/` gains `prepared.json`.

### Addendum (2026-10-05) — the record keeps the order of `ions_added`

Found while checking DD-327 (a) on a real resume. `prepared.json` was written with sorted keys, so a reused system listed its ions as "1 CL, 0 NA" in `PROVENANCE.md` where the fresh preparation listed "0 NA, 1 CL". The record keeps insertion order now (the fingerprint, a hash, still sorts), and `test_a_reused_system_lists_its_ions_in_the_order_the_fresh_preparation_did` fails without that.

## DD-325 — [IMPLEMENTED] `md run --resume` accepts a changed engine, box or ion setting, because the resume fingerprint omits them, and its compatibility check runs after preparation has already rewritten `prep/`

**Date:** 2026-10-03
**Status:** **Implemented** (2026-10-04; options (a), (b) and (c), see Resolution). Probed through the package (campaign F-20). The change is in execution-path code (`md_resume.py`, the step order in `md_run_orchestrator.py`; infrastructure freeze, CLAUDE.md section 5) and was made on the owner's conditional go-ahead: proceed if it improves the package without invalidating existing validations. `EV-BENCH-236` is the evidence that it does not.

### Problem

`md_resume._snapshot_effective_config` is the record `--resume` compares a new invocation against. It holds `mode`, `receptor_path`, `identifier`, `docked_complex_path`, `reference_ligand_path`, `force_field_family` and `protocol`, and nothing else. It does not hold the engine, any `solvation` value, or any `openmm.*` value. Probed on `origin/main` `fe99715` (FKBP12 apo, 26,918 atoms; GROMACS 2026.3, OpenMM 8.5.2 on CPU, 6 threads):

- **The gate, without any MD.** Seven configurations were loaded through the package's own loader and checked with `MDRunProvenance.check_compatible` against a record captured from the base OpenMM configuration. An unchanged configuration passes (the control) and `temperature_k` 300 to 310 is refused (the other control). These all pass: `--engine gromacs` over an `engine: openmm` run, `solvation.box.distance_nm` 0.9 to 1.5, `solvation.box.type` cubic to dodecahedron, `solvation.ions.concentration_m` 0 to 0.15, and `openmm.friction_per_ps` unset to 5.0.
- **A changed box margin on a finished GROMACS run rewrites the run's description and leaves the run alone.** The 0.9 nm run was resumed with the margin set to 1.5 nm. It exited 0 ("resuming after 4 completed stage(s)"). `prep/system_ions.gro` went from a 6.5124 nm box to 7.7124 nm. `production.xtc`, `production.tpr`, `production.gro` and `production.cpt` were byte-identical, and the trajectory still has 26,918 atoms. The regenerated `run_manifest.json` now says `box_distance_nm` 1.5 and 45,761 atoms, 14,699 waters and a 458.7 nm³ box (the run had 26,918 atoms, 8,418 waters, 276.2 nm³), and the methods paragraph in `PROVENANCE.md`, which tells the reader to paste it into a manuscript, says "solvated in a cubic box with a 1.5 nm solute-to-edge margin, containing 14699 TIP3P water molecules ... giving 45761 atoms in a 458.7 nm³ box". The recorded description is of a system that was never simulated: the "System composition" section of `PROVENANCE.md` introduces its numbers as "The system as actually built and simulated, read from the solvated topology and coordinate files -- measured, never recomputed from the requested configuration", and the methods paragraph, which the file tells the reader to "edit ... as needed for a manuscript's methods section", carries the same numbers. Nothing flags the mismatch (the command line in `PROVENANCE.md` does show `--resume` and the YAML name, but not that the box differs from the run's).
- **A changed engine fails, loudly but confusingly, after writing into the workspace.** An OpenMM workspace resumed with `--engine gromacs` ran GROMACS preparation (files such as `system_box.gro` and `system_ions.gro` appeared in `prep/` beside OpenMM's `system.pdb` and `system.xml`), skipped the four stages as complete, and then failed in analysis, exit 1: "No production trajectory found at .../production.xtc. The production stage completed but wrote no '.xtc' -- its ExecutionPlan settings must include 'trajectory_interval...'", which blames the plan and never mentions the engine. The reverse (a GROMACS workspace resumed with `--engine openmm`) wrote `prepared.json`, `system.pdb` and `system.xml` into the GROMACS `prep/` and failed in the MD stage with an uncaught `ValueError: Invalid input string`, exit 1, with a traceback: `openmm_backend.run_all_stages` tried to read the GROMACS coordinate file recorded in the ledger as OpenMM XML. The trajectory and checkpoint of the original run were unchanged in both (checksums), and the manifest still named the original engine.
- **A refused resume still rewrites `prep/`.** The gate sits in `md_run_orchestrator` after the preparation step. With `temperature_k` 310 against a 300 K record, the run printed "System preparation ... done (0.4s)", then refused ("this invocation's MD config does not match the prior run"), and `prep/system_ions.gro`, `system_box.gro` and `system_solv.gro` all had new checksums.
- **`openmm.friction_per_ps` on a part-way OpenMM resume (read from source, not run).** `openmm_backend.py` builds the Langevin integrator from the current configuration's friction and then calls `loadCheckpoint`, so the resumed segment of an interrupted stage would run with the new friction while the earlier segment ran with the old one, in one trajectory, with no record. Other `openmm.*` keys (`platform`, the checkpoint and state-report intervals) are operational and must stay out of any fingerprint: switching platform is the normal way to continue after a GPU fault.

### Decision

None yet. Options: (a) add `engine`, the `solvation` mapping and `openmm.friction_per_ps` to the snapshot. A record written before the change lacks those keys, so a missing key must mean "not recorded, do not compare" and not "mismatch", or every run started under the same version string becomes unresumable (`check_compatible` already refuses a different `dock2md_version`, so this scope is the only one at stake); (b) run the compatibility check before preparation, so that an incompatible invocation touches nothing, and so that the check does not depend on preparation being repeatable (DD-324); (c) when the engine differs, say so in the message, instead of letting the failure surface as a missing `.xtc` or "Invalid input string". (a) and (b) can be combined, and DD-324 option (a), reusing a fingerprint-matched prepared system, would make a changed box refuse by itself.

### Evidence

`EV-BENCH-235`; campaign `FINDINGS.md` F-20; `experiments/OPENMM_CAMPAIGN_2026-10/parity_probes/resume_probes/` (`snapshot_gate.py` and its output, the before and after manifests and `PROVENANCE.md` of the box-margin probe, the engine-switch and refused-resume logs and checksums); `src/dock2md/md_resume.py` (`_snapshot_effective_config`, `check_compatible`), `src/dock2md/md_run_orchestrator.py` (the order of preparation and the gate), `src/dock2md/openmm_backend.py` (integrator construction, `loadCheckpoint`); DD-306, DD-324.

### Resolution (2026-10-04)

**(b) The gate runs before preparation.** `run_md_workflow` builds the replica layout (`build_replica_plan`, a pure function of the configuration) and checks every replica's record right after the configuration is normalised, before any preparation. The check inside the replica loop is gone and the resume-point construction after it is unchanged. A refusal now touches nothing: it costs milliseconds and leaves `prep/` and `sim/` checksum-identical. An accepted resume still re-runs preparation (DD-324).

**(a) The fingerprint holds more.** `_snapshot_effective_config` also holds `engine`, `solvation` and `openmm` (`friction_per_ps`, `small_molecule_forcefield_overrides`, `protein_forcefield_files`), JSON-normalised so a tuple compares equal to the list the record reads back as. The two force-field selections go in with friction because they decide the force field and sit in the same section. The operational keys (`platform` and the checkpoint and state-report intervals) are left out on purpose: switching platform is how a run continues after a GPU fault. A record that lacks one of the three new keys is not compared on it ("not recorded", not "was None"), so records written before this change stay resumable; the `dock2md_version` check is unchanged.

**(c) The message names the cause.** The refusal lists only the leaves that differ (`solvation.box.distance_nm = 0.9` against `= 1.5`) and, for an engine change, says a workspace holds one engine's files and to use a new workspace. Its first line is unchanged.

Checked (`EV-BENCH-236`). All 86 real recorded provenance files found are accepted when unchanged, still refuse a changed protocol, and accept any value of the new keys: 74 corpus records from dock2md 0.1.0 and 0.2.0, which the version check already refuses to resume, and 12 batch-2 replica records from 0.3.0rc2. Through the package, the 0.9 to 1.5 nm box-margin resume that exited 0 and rewrote the run's description is now refused before preparation with `prep/` and `sim/` checksum-identical, a temperature change is refused without touching `prep/`, and an OpenMM-to-GROMACS switch is refused naming `engine = 'openmm'` and `'gromacs'`.

Not covered. A record written before this change cannot show an engine, box or ion change, because those were not recorded; an engine switch from such a record still fails as it did. `solvation` is the declared mapping, so adding an explicit value equal to the default counts as a change (conservative, as `protocol` already is). Other scientific configuration is still outside the fingerprint and was not probed: `openff_offxml`, `cgenff_*`, `metal_site_policy`, `ligand_resname_override`, `charmm_gui_*` and `replicas`. The same fix applies to each: add it to the snapshot, and let an absent key mean "not recorded".

### Not verified

The consequence of a changed `openmm.friction_per_ps` on a part-way OpenMM resume (source only); a part-way GROMACS resume with a changed box (expected to fail in `grompp` on an atom-count mismatch, not run); replicated runs, where each replica has its own provenance file; and which of the other `solvation` fields (water model, box type, ion species) change the prepared system in ways the rest of the fingerprint would not already catch.

## DD-326 — [IMPLEMENTED] A replica's own workspace records the declared seed, not the seed that replica ran with

**Date:** 2026-10-03
**Status:** **Implemented** (2026-10-04; see Resolution), under the same conditional go-ahead as DD-325. Found while checking the batch-2 replica runs (campaign F-21). Low severity.

### Problem

In the batch-2 run `b03_VAL-004_x5` (five OpenMM replicas, declared seed 42, replicas seeded 42 to 46 by `resolve_replica_seeds`), the top-level `run_manifest.json` lists `md_stage.replicas` seeds 42, 43, 44, 45, 46, and the replica table in the top-level `PROVENANCE.md` says the same. But `replica_03/md.ledger.run_provenance.json` records `effective_config.protocol.seed = 42`, as do all five replicas, and it is the only place a seed appears anywhere in the replica workspace (`grep -rl seed replica_03` finds only that file). A replica workspace read on its own, for instance after being copied out of the study directory, states a seed that replica did not run with. The top-level files are correct, so the run as a whole is not misreported.

The file is also the `--resume` fingerprint, and the snapshot is taken from the base configuration, so putting the replica's seed into `effective_config.protocol.seed` would change what the gate compares and is not safe on its own (it would need `capture` and `check_compatible` to take the replica's configuration together).

### Decision

None yet. Candidate: write the replica's label and seed as a separate top-level object in `md.ledger.run_provenance.json`, outside `effective_config`, so the fingerprint is untouched. Open question: whether a single-replica run needs the same field (its declared and actual seed coincide).

### Evidence

`EV-BENCH-235` and campaign `FINDINGS.md` F-21; the batch-2 outputs `results_batch2/b03_VAL-004_x5/` (`run_manifest.json`, `PROVENANCE.md`, `replica_0*/md.ledger.run_provenance.json`); `src/dock2md/md_replicas.py` (`resolve_replica_seeds`); DD-319.

### Resolution (2026-10-04)

`MDRunProvenance` gains an optional `replica` object (`label`, `index`, `seed`), written beside `effective_config` and never inside it, and only when the run has more than one replica; the orchestrator fills it with each replica's own seed. A single-replica record is what it was (apart from DD-325's three keys), `read` returns `None` for a record without the object, and `check_compatible` ignores it, so the fingerprint is untouched and an earlier multi-replica record still resumes. Checked with the fake-engine orchestrator: replicas 1 to 3 record seeds 42, 43 and 44 while `effective_config.protocol.seed` stays 42 in all three, and a multi-replica resume is accepted. Not run with a real multi-replica simulation. A multi-replica resume from a record written before this change has no `replica` object, because a resume does not rewrite the record.

### Not verified

Replica workspaces of GROMACS runs (where `sim/*.mdp` may carry the seed as `gen-seed`), and whether any reader of `md.ledger.run_provenance.json` other than `--resume` uses the seed.

## DD-327 — [IMPLEMENTED] `md run --resume` rebuilds the manifest and `PROVENANCE.md` from the stages it re-ran, so a resumed GROMACS run loses the effective parameters, equilibration evidence and commands of the stages it skipped

**Date:** 2026-10-03
**Status:** **Implemented** (2026-10-05) for GROMACS: option (b), the disclosure, shipped on 2026-10-04 under the same conditional go-ahead as DD-325, and option (a), restoring the content, on 2026-10-05 on the owner's decision (persist each stage's captured detail when the stage runs, merge it back on resume). The OpenMM side of (a) is not done; see the Resolution. Found while checking a reviewer's question about the box-margin probe (campaign F-22), probed through the package.

### Problem

`simulation_engine` captures the effective `.mdp` of a stage immediately after that stage's own `grompp` (DD-137), inside the path that runs the stage. A stage a resume skips is never captured, nothing reads the earlier stages back, and the manifest and `PROVENANCE.md` are rebuilt from what the resume invocation ran. Probed on `origin/main` `fe99715` (FKBP12 apo, GROMACS 2026.3, 6 threads):

- **Resuming a finished run with the configuration unchanged** (fresh 2+2+10 ps run, then `md run --resume`; exit 0 both times): `PROVENANCE.md` goes from 20 section headings to 17. "Effective simulation parameters", "Equilibration evidence" and "Commands executed" are gone, and `run_manifest.json` no longer has the `effective_mdp` and `equilibration_evidence` keys the fresh run had (they are absent, not null), `commands_executed` is empty and `stage_wall_seconds` is `{}` (`derived_parameters` and `system_composition` survive), and the "Stage status" lines lose their wall times ("em: completed (10.8s)" becomes "em: completed"). The two-line methods paragraph loses its PME, cutoff and long-range dispersion-correction sentences and the LINCS order and iteration count, which are built from `effective_mdp`; it still names LINCS and the thermostat. The analysis is unaffected: `analysis/rmsd.csv` has the same checksum (24abd020) for the fresh run, the unchanged resume and the 1.5 nm box-margin resume of DD-325.
- **Resuming a run interrupted part-way** (SIGKILL and SIGINT during a 40 ps production stage, DD-324 addendum): all 20 headings are kept, but the effective-parameter table has only the `production` column, "Commands executed" lists only the production `grompp` and `mdrun`, and "Equilibration evidence" covers only production. The em, nvt and npt stages ran, completed and are in the ledger; "Stage status" still lists them as completed, but the parameter table, the commands table and the equilibration evidence omit them.

The `--resume` command line is recorded in `PROVENANCE.md`, but nothing says that sections describe only part of the run. The regenerated file replaces the earlier one, so the first invocation's fuller document is overwritten.

### Decision

None yet. Options: (a) persist each stage's captured effective `.mdp` and commands in the workspace when it is captured (next to `md.ledger.csv`), and merge them on resume, so a resumed run documents all its stages; the equilibration evidence is computed from each stage's `.log` (DD-150), which stays on disk, but it reads `ref-t` from the captured effective `.mdp`, so it depends on the same capture; (b) at minimum, say in the manifest and in `PROVENANCE.md` that the run was resumed and which stages the sections cover, so a missing section is not read as "not captured" (DD-133 already records `resume_used`, `resumed_compound_count` and `checkpoint_state` in the docking manifest so that resume behaviour is reproducible from the manifest alone); (c) leave the earlier `PROVENANCE.md` in place and write the resumed one beside it. (a) restores the content; (b) is the minimum that stops the document describing part of a run as the whole of it.

### Evidence

`EV-BENCH-235`; campaign `FINDINGS.md` F-22; `parity_probes/resume_probes/p5_resume_provenance_sections/` (fresh, unchanged-resume and box-resume `PROVENANCE.md`, manifests and `rmsd.csv`) and `p3_interrupt/recheck/` (the two interrupted-then-resumed `PROVENANCE.md`); `src/dock2md/simulation_engine.py` (`_capture_effective_mdp`, called after each stage's `grompp`); DD-137.

### Resolution (2026-10-04)

**(b) is shipped.** The manifest gains an optional `resume` record on `MDStageDetail` and `MDStageDetailV2` (`resumed`, `stages_reused`, `stages_executed`, `interrupted_stage`, and `stages_continued` when a stage really continued from a checkpoint), built in the orchestrator from the resume point it already holds. In a multi-replica run each replica's entry in `md_stage.replicas` carries its own record, only when that replica was resumed (a `None` there would be written as `"resume": null`, because the manifest's `None`-dropping does not recurse into lists). It is ordered by the known stage sequence (v1's four stages, v2's eight, and the merged stage of v2's 5-stage fallback), because the order in which `stage_status` receives the stages a resume skipped is not run order (the first end-to-end resume of a finished run recorded `nvt, em, production, npt`; the unit tests had missed it because their fake `stage_status` was already in order). `PROVENANCE.md` gets a "Resumed run" section straight after the Molecular Dynamics summary list. It says which stages were reused, which this invocation executed, that the effective-parameters table, the commands table, the stage wall times and the equilibration evidence cover only the executed stages, and that the earlier invocation's `PROVENANCE.md` and `run_manifest.json` were overwritten; the methods summary gets one sentence. For a multi-replica run the section lists every replica and names the first replica as the one whose per-stage detail the document shows, because describing replica 1 alone could say "executed: none" while another replica ran production. An interrupted stage is called continued from its checkpoint only when the record's `stages_continued` lists it, and otherwise "run again from its start" (a SIGKILL inside `mdrun`'s 15-minute default checkpoint interval leaves no checkpoint). A run that was not resumed is unchanged: no `resume` key, no trace in its documents, the same 20 headings and the same manifest keys as a fresh run of the previous code.

For a protocol-v2 run only the manifest record exists: `PROVENANCE.md` cannot be rendered for a v2 manifest at all (DD-328), so the "Resumed run" section never appears there.

**(a) is not done.** The tables, commands, wall times and equilibration evidence of the stages a resume did not execute are still absent from the resumed document and manifest. It now says so instead of staying silent, but the content is not restored. DD-133 already records `resume_used` and `resumed_compound_count` in the docking manifest, which is the precedent for (b).

Checked through the package (`EV-BENCH-236`): resuming a finished GROMACS run records `stages_reused` em, nvt, npt, production and nothing executed; a SIGKILL-interrupted production resumes to a 41-frame trajectory with `stages_reused` em, nvt, npt, `stages_executed` production and `interrupted_stage` production, and the document says production "was run again from its start".

### Resolution of (a) (2026-10-05)

Option (a), in `simulation_engine.py`. When a GROMACS stage completes (v1 and v2), `_write_stage_record` writes `<sim workspace>/stage_records/<stage>.json`: that stage's effective `.mdp` (DD-137), its equilibration evidence (DD-150), its commands with their exit codes and wall times, and whether it was continued from a checkpoint. When a stage starts, `_discard_stage_record` removes the record an earlier run of that stage left, so a run that fails to write its own record cannot have a stale one restored in its place. Writing never raises. On `--resume`, `_restore_stage_records` reads back the record of every completed stage the resume skips, in run order, into the same `SimulationRun` fields that a stage running would have filled, so `build_md_stage_detail` and the document builder see these four items of a resumed run as they see them in a fresh one. A record is restored only if it is the record of the run the ledger describes: the stage runner writes one timestamp into both the stage's `completed` ledger row and the record (`completed_at`), and a resume restores a record only when that equals the timestamp of the stage's last `completed` row (`md_ledger.read_last_completed_timestamps`), so a record left by another run of the stage (a different configuration, an older checkout that does not clear it) is never restored. With no ledger to check against nothing is restored. A stage with no usable record (a run made before this change, a record of another schema or stage, a damaged file, another run's record) is left absent, as it always was.

The manifest's `resume` record gains `stages_restored` and `stages_not_restored`, only when at least one stage was restored; a resume that restores nothing keeps the DD-327 (b) record and wording byte for byte. The "Resumed run" section and the methods sentence now say that restored stages are described from the records written when they ran (`stage_records/`) and that the four items cover them, and name any stage that has no record and is still missing. A continuation by an earlier invocation is restored with its stage, and `stages_continued` still means only the stages this invocation continued.

Two defects found by running it for real, both fixed with tests that fail without the fix. The first version wrote the records with sorted keys, so a restored stage's parameter table listed its rows alphabetically where a fresh stage lists them in `mdout.mdp` order; the records now keep insertion order. The same cause had made the `prepared.json` of DD-324 read "1 CL, 0 NA" where a fresh preparation reads "0 NA, 1 CL" (DD-324's addendum). And the "Stage status" list of a resumed document came back as `nvt, npt, em, production`, because `ResumePoint.completed_stages` is a frozenset and `stage_status` was filled in its iteration order, which differs between processes; this predates the change (DD-327 (b) worked around it in the record) and is now fixed at the source, `_in_run_order`.

What this does not give back. The first invocation of an interrupted stage never completed, so it wrote no record: the `grompp` and `mdrun` of the killed attempt are not in `commands_executed`. A stage finished by an `mdrun -cpi` continuation ran no `grompp` in the invocation that finished it, so nothing captured its effective `.mdp`; its record holds only the continuation's commands, and a record with no effective `.mdp` is not restored (the stage is named in `stages_not_restored`, and a later resume describes it as absent, as before). The other fields of a run are not restored either: `checkpoint_lineage` and `produced_artifacts` (both versions), and for protocol v2 `restraint_k_per_stage`, `rmsd_gate_flags` and `density_temperature_at_production_start`, so the manifest of a resumed run still differs from a fresh one in those. The earlier invocation's `PROVENANCE.md` is still overwritten, as the document says. OpenMM is not covered: `openmm_backend.run_all_stages` has the same shape and would need the same two calls and its own resume probe; its resumed manifest still describes only the stages that invocation executed, and says so through the (b) wording.

Tests: `tests/unit/test_dd327a_stage_records.py`, 43 tests. On `origin/main` `236b960`, with the names the change adds given placeholders so the module imports, 41 fail and 2 pass. Removing the ledger-timestamp check, or the rule that a record needs an effective `.mdp`, fails exactly the tests that pin them. The existing DD-327 (b) and DD-098 tests pass unchanged. Evidence is `EV-BENCH-239`.

An independent review (2026-10-05) found, and this revision fixes: records were not bound to the ledger (a record left by another run of a stage could be restored into a later run's document; the binding by `completed_at` above closes it); a stage finished by a checkpoint continuation was counted as restored although it has no parameters (it is not restored now); the "covers" sentence did not hold for such a stage, and said "the run did not write one" of a record that may equally have failed to write or be damaged; the multi-replica methods sentence decided from the first replica alone; and the index row, the CHANGELOG line and the sentence "exactly as they see a fresh one" overclaimed.

### Not verified

OpenMM (its manifest records neither `effective_mdp` nor `equilibration_evidence` on any run, but it does record `commands_executed`, `stage_wall_seconds` and `checkpoint_lineage` from the invocation's own run, and `run_all_stages` does not record skipped stages, so the same partial coverage is likely there; read from source, not probed, and (a) was not applied to it); whether the stage commands and wall times of skipped stages are recoverable from the ledger alone; and which reader, if any, depends on the dropped fields.

## DD-328 — [IMPLEMENTED] `PROVENANCE.md` cannot be written for a protocol-v2 run: `write_provenance_markdown` raises on `MDStageDetailV2`

**Date:** 2026-10-03
**Status:** **Implemented** (option (a), 2026-10-24). Re-probed on head `6397d9c` (a bare `MDStageDetailV2` manifest through `write_provenance_markdown` still raised `AttributeError` on `derived_parameters`, line 465) and fixed with tolerant reads in `publication_provenance.py` -- the `getattr` form `md_stage.execution` already uses -- so a v2 run renders every section it can fill and omits the two v1-shaped sections with no v2 analog. What a v2 document should additionally say (the DD-157 restraint ladder) stays a protocol-v2 question. Regression test `tests/unit/test_dd328_provenance_v2.py`; 261 renderer-related tests pass.

### Problem

`publication_provenance._equilibration_production_summary` reads `md_stage.derived_parameters`, which `MDStageDetailV2` does not have. Building a `RunManifest` around `MDStageDetailV2(force_field_family="GAFF2")` and calling `write_provenance_markdown` raises `AttributeError: ... has no attribute 'derived_parameters'` (line 372 on `origin/main` `18f201f`). The orchestrator writes `PROVENANCE.md` best-effort, inside a `try`/`except` that logs a warning, so a v2 run completes and simply has no `PROVENANCE.md`. The real campaign output `experiments/VAL-004_1RA2/run_output_v2_dd151_replica_01` has `CITATION.txt` and `run_manifest.json` and no `PROVENANCE.md`.

Consequences: a v2 run has no methods paragraph or environment record in the document the package tells a reader to paste from, and the DD-327 (b) "Resumed run" section can never appear for a resumed v2 run (the `resume` record exists in its manifest only).

### Decision

Option (a) taken 2026-10-24: the renderer reads V2 fields tolerantly, so a v2 run gets a document with the sections it can fill. (b) (adding the fields -- changes a frozen manifest shape) and (c) (leave it, say so) were not taken.

### Evidence

Reproduction in `EV-BENCH-236`'s review (a `MDStageDetailV2` manifest through `write_provenance_markdown`, run on the base source and on the branch); `experiments/VAL-004_1RA2/run_output_v2_dd151_replica_01` (no `PROVENANCE.md`); `src/dock2md/publication_provenance.py` (`_equilibration_production_summary`), `src/dock2md/run_manifest.py` (`MDStageDetailV2`), `src/dock2md/md_run_orchestrator.py` (the best-effort `try`/`except`); DD-098, DD-151, DD-157, DD-327.

### Not verified

Whether any v2 run ever produced a `PROVENANCE.md` (earlier code may have), and whether the warning is visible in a v2 run's log. (The first question -- which other renderer functions fail -- is answered: none.)

### Resolution

Tolerant reads at the four `derived_parameters` sites in `publication_provenance.py` (equilibration/production summary, system-construction and methods paragraphs, user-vs-derived section), matching the existing tolerant read of `md_stage.execution`; no manifest shape changed. A v2 run omits the two v1-shaped sections rather than rendering placeholders (the renderer's omit-never-invent rule). The regression test renders a full v2 document end-to-end, which also answers the entry's first "not verified": no other renderer read fails on `MDStageDetailV2`.


## DD-329 — [IMPLEMENTED] `md run --resume` accepted a changed ligand source, force-field file, CHARMM-GUI project or metal-site policy, and a switch between the one-replica and the multi-replica layout

**Date:** 2026-10-05
**Status:** **Implemented** (2026-10-05; see Resolution), under the infrastructure exception the owner gave for the resume work of DD-325 to DD-327. Found by reading `md_resume._snapshot_effective_config` after DD-325, which named these keys as still outside the fingerprint (handoff of 2026-10-04); the consequence was not probed before the fix, so this entry claims the closed gap and not an observed wrong result.

### Problem

DD-325 widened the resume fingerprint to the engine, the `solvation` mapping and the scientific `openmm.*` values. The keys that decide the chemistry of the system were still absent: `chemistry_basis`, `ligand_source`, `ligand_resname_override`, `openff_offxml`, the five `cgenff_*` inputs, the CHARMM-GUI project and ligand residue name, and `metal_site_policy`. A resume that changed any of them passed `check_compatible`, for the reason a changed box did before DD-325, and rebuilt the run's description around inputs that had never been simulated.

`replicas` could not simply be added to the fingerprint. Each replica workspace holds its own record, so a resume that switches layout looks in the wrong place: a one-replica resume of a multi-replica run finds no record in the workspace root, and a multi-replica resume of a one-replica run finds none in `replica_01/`. Either starts a fresh run beside the old one, silently.

### Decision

The five keys join the snapshot (`ligand`, `openff_offxml`, `cgenff`, `charmm_gui`, `metal_site_policy`) under DD-325's rule that a key absent from an older record means "not recorded" and is not compared. Tool locations (`acpype_bin`, `cgenff_charmm2gmx_script`) and every `analysis_*` key stay out, as `gmx_bin` does, because they do not change the simulated system. The CHARMM-GUI entry holds every resolved file of the project (`directory`, `complex_pdb`, `ligand_sdf`, `ligand_mol2`, `ligand_rtf`, `ligand_prm`, the two CGenFF base files), not only its directory: in split mode the directory is the receptor's, and on the OpenMM route the ligand comes straight from the project's other paths, so no other key would show a change. The layout switch is a separate check, `md_resume.check_replica_layout_for_resume`, called from the orchestrator's DD-325 gate before the per-replica checks. It refuses only a layout that has no record while the other layout has one; a workspace holding records of both (a fresh run of one layout into a workspace an earlier run of the other had used, which nothing prevents) stays resumable under the layout that has its own record, because refusing it would leave no replica count that works. A change of count within the multi-replica layout (3 to 5, 5 to 3) is not refused: replicas are independent runs seeded declared + k - 1, and each replica already present is checked against its own record.

### Resolution (2026-10-05)

Implemented as decided. `_KEYS_ADDED_BY_DD325` became `_KEYS_ADDED_AFTER_FIRST_RECORDS`, with the DD that added each key beside it. Refusals name the key that changed (`metal_site_policy = 'refuse'` against `'acknowledge'`) and the layout refusals say which layout the prior run recorded.

Tests: `tests/unit/test_dd329_resume_fingerprint_chemistry.py`, 27 tests. Against the unfixed source the file does not collect, because `check_replica_layout_for_resume` cannot be imported; with that one function stubbed to a no-op on an extract of `fe7176b`, 20 fail and 7 pass. The 7 are the controls: the unchanged configuration, tool locations staying out of the fingerprint, the three count changes within the multi-replica layout, the matching or empty workspace, and the workspace holding both layouts; each guards against over-refusing and could not fail on source that refuses nothing. The shared test configuration in `tests/unit/test_md_resume.py` gained the new fields, as DD-325 did when it added its keys. The fast suite is recorded in `EV-BENCH-237`.

An independent review (2026-10-05) found, and this revision fixes, two defects of the first version: a layout check that refused every replica count for a workspace holding records of both layouts, and a CHARMM-GUI entry that held only the project directory.

Evidence is `EV-BENCH-237`.

### Not verified

CHARMM-GUI, CGenFF and OpenFF resumes through a real run: only the apo GAFF2 route was run, and the refusals of those keys are covered by unit tests on the snapshot. For CHARMM on GROMACS, `normalize_charmm_gui_for_gromacs` runs before the gate and writes `prep/charmm_gui_ligand.str` (and, for a `.pdbqt` pose, builds into `prep/`), so a refused CHARMM resume can still rewrite part of `prep/`; this predates DD-329 and was not probed. `cgenff.str_path` is on that route always `<workspace>/prep/charmm_gui_ligand.str`, so it cannot show a change of the ligand's content; the project files can. A resume of a multi-replica run interrupted before its second replica wrote a record (the layout check then sees only `replica_01`, which is enough to detect the switch). Whether a user could want a count change to be refused as well.


## DD-330 — [IMPLEMENTED] An OpenMM run's non-bonded cutoff is the force field's own (DD-136) unless declared, and the cutoff in effect is recorded

**Date:** 2026-10-06
**Status:** **Implemented** (2026-10-06), on the owner's decision of 2026-10-05 that OpenMM follows `ForceFieldPolicy.cutoff_nm`, as `engine: gromacs` has always done. This moves the result of every OpenMM run (see Consequence), so it is stated here and not left to the CHANGELOG. DD-301 had left the question open: "moving it to each force field's own value (DD-136) would change every OpenMM result and is a separate decision."

### Problem

`OpenMMPreparationBackend` built every system at a 1.0 nm cutoff whatever the force field (`openmm_backend.py`, the fallback `cutoff_nm = 1.0` of DD-301). `engine: gromacs` takes the cutoff from `ForceFieldPolicy.cutoff_nm` (DD-136): GAFF2, CGenFF and CHARMM 1.2 nm, OpenFF 0.9 nm. DD-136's isolation study measured, on VAL-006 with a seed-matched pair, that 1.0 nm destroyed a catalytic hydrogen bond that 1.2 nm keeps; every GAFF2 OpenMM run so far was built at 1.0 nm.

Nothing recorded it. A real OpenMM run's `run_manifest.json` and `PROVENANCE.md` contain no cutoff at all; the serialized `NonbondedForce` of the same run has `cutoff="1"`. (An early suspicion of this work, that the plan recorded the force field's 1.2 nm while the system was built at 1.0 nm, was wrong: the plan's value is not rendered anywhere for OpenMM, so the record was absent, not false.)

### Decision

Option (a) of the owner's choice: for `engine: openmm`, the cutoff is `protocol.advanced.cutoff_nm` when declared (DD-301, unchanged) and otherwise the force field's own value; the backend's 1.0 nm stays as the fallback for a caller that builds it directly, which `test_default_is_unchanged_h_bonds_and_one_nm` still pins. The cutoff in effect and where it came from are recorded.

### Resolution (2026-10-06)

`md_workflow_config.openmm_nonbonded_cutoff(config)` (the orchestrator imports it as `_openmm_nonbonded_cutoff`) returns the cutoff and its source (`protocol.advanced.cutoff_nm` or `force-field policy (DD-136)`); `_build_preparation_backend` always passes it to the OpenMM backend, so every `createSystem` site (DD-301) builds at it. The OpenMM `execution.realization` record of DD-322 gains `nonbonded_cutoff_nm` and `nonbonded_cutoff_source`, and `PROVENANCE.md` has a "Non-bonded (OpenMM)" line: "PME, cutoff 1.2 nm (from force-field policy (DD-136))". DD-306's input fingerprint already holds the cutoff, so a workspace prepared at 1.0 nm prepares again at the new value and is not reused (a test pins it). `engine: gromacs` is untouched.

**Resuming a run built before this change.** The cutoff is not a function of the YAML's visible keys, so the first version of this change had a hole: an interrupted OpenMM run started before it (a 1.0 nm system on disk) passed the resume gate, because the config was unchanged, and preparation then saw 1.2 nm and regenerated the system under the trajectory it describes, the failure DD-306 and DD-324 exist to prevent. The effective cutoff (`openmm_nonbonded_cutoff`, in `md_workflow_config.py` beside the config, shared by the orchestrator and the fingerprint) is now in the resume fingerprint under `openmm.nonbonded_cutoff_nm`, for OpenMM only. A record written before this holds none; such a run was built at the cutoff it declared or at 1.0 nm, so that is what the record counts as. The refusal says so and how to carry on: the hint, given only when the cutoff is the single difference, names the cutoff the run was built at (`protocol.advanced.cutoff_nm: 1.0` for a run that declared nothing, the declared value for one that did, and for a record written after this change the value it recorded). Because the effective value is compared, `protocol.advanced.cutoff_nm` is taken out of the protocol comparison for OpenMM on both sides, otherwise declaring the cutoff the run already used would be refused as a changed `advanced` block; every other `advanced` key is still compared. A record that predates the `openmm` keys altogether (written before DD-325, so it does not say it was OpenMM) is treated the same way, with the keys it does not hold filled from the invocation so that they stay "not recorded, not compared": the first version of this change accepted such a record, which an independent review showed to be the same hole (any OpenMM run made between DD-306 and DD-325 on `main`, and any run of the v0.3.0-rc.2 release). Three DD-325 tests that pinned "a pre-DD-325 record is accepted whatever the new keys now are" keep that property for the keys they exercise, and their OpenMM configurations now declare `cutoff_nm: 1.0`, the cutoff such a run was built at. What is not changed: preparation still regenerates whenever DD-306's fingerprint differs, so a different trigger of that mismatch would reopen the hole; making the OpenMM preparation refuse to regenerate under an existing ledger is the root-cause fix and is not done here.

One existing assertion changed: `test_an_unset_protocol_keeps_the_defaults_through_the_real_loader` (DD-301) asserted a 1.0 nm backend for an unset cutoff through `md run`; it pinned the decision this entry supersedes, and now asserts 1.2 nm (GAFF2), with a comment saying so.

Tests: `tests/unit/test_dd330_openmm_ff_cutoff.py`, 38 tests, including a real preparation checked on the serialized `NonbondedForce` and the resume cases. On `origin/main` `318ccc8`, with a placeholder for the function the change adds, 24 fail and 14 pass; breaking the policy lookup fails 13, taking the cutoff out of the fingerprint fails 10, and dropping the handling of a record with no `openmm` key fails 1. Evidence is `EV-BENCH-241`.

An independent review (2026-10-06) found, and this revision fixes: the pre-DD-325 record above; a resume hint that named 1.0 nm whatever the recorded cutoff was (it told a user whose run had been built at 1.2 nm, or after this change, to declare 1.0); a crash on a damaged record; a code comment in `openmm_backend.py` that still said 1.0 nm was the independent default; and documentation inaccuracies.

### Consequence

**Every OpenMM result before this change was produced at 1.0 nm** and is a different protocol from a run after it: the five-replica comparisons and the 10 ns run of `EV-BENCH-233`, the OpenMM runs of the parity probes of `EV-BENCH-234`, `EV-BENCH-235` and `EV-BENCH-236` (those entries mix GROMACS and OpenMM runs; the statement is about the OpenMM ones), the OpenMM runs of `EV-BENCH-240` (built on `8162d2e`), and every OpenMM corpus comparison. Their values are unchanged and are not wrong; they answer a different question. A comparison of OpenMM against GROMACS that mixes the two, or that treats the earlier ones as cutoff-matched, is mistaken. The decision is the owner's; the cost is that earlier OpenMM numbers cannot be pooled with later ones.

### Not matched, and not changed

Matching the cutoff does not make the van der Waals treatment match. A real OpenMM system has PME electrostatics, a hard cutoff, OpenMM's dispersion correction on and no switching function (`method="4"`, `dispersionCorrection="1"`, `useSwitchingFunction="0"` in the serialized force). GROMACS applies, per force field, Potential-shift with `EnerPres` (GAFF2), Force-switch from 1.0 nm with no dispersion correction (CGenFF, CHARMM) and Potential-switch from 0.8 nm with none (OpenFF). So a GAFF2 OpenMM run is close to its GROMACS counterpart, and a CHARMM or OpenFF one still differs in how the interaction is truncated. Implementing a switching function in the OpenMM backend is a separate decision.

### Not verified

The size of the effect on any observable (nothing was measured here; DD-136's VAL-006 pair is the only evidence, for GROMACS); a protein-ligand complex or the CHARMM family through a real OpenMM run (the cutoff reaches the backend by unit test for every family); a GPU platform.


## DD-331 — [IMPLEMENTED] `interactions` exited 0 having produced a header-only CSV when every compound failed, so a `&&` chain advanced on total failure

**Date:** 2026-10-06
**Status:** **Implemented** (2026-10-06; see Resolution). Found by the CLI log-surface audit of 2026-10-05/06 (finding #2 of 14), measured against `origin/main` at `318ccc8`, and re-measured here on a worktree of the same commit.

### Problem

`InteractionsEngine.run()` is annotated `-> None` and `CLI._run_interactions` ended `InteractionsEngine(config).run()` then `return 0`, unconditionally. There was no channel from the engine to the exit code except an exception, and the engine raised none when every unit failed: per-compound failures are caught, recorded as a `ProcessingSummaryRecord` with `status="failed"`, logged at `WARNING`, and the loop continues. That per-item isolation is correct and is not what this entry changes.

What it produced is a command that reported success having analyzed nothing. Measured, one unit, a receptor path that does not exist:

```
$ dock2md interactions -r nope.pdbqt -d <valid> -l <valid> -o v.csv ; echo $?
INFO: Interactions CSV: v.csv
INFO: Summary CSV: v.summary.csv
WARNING: Failed '3152' pose 1 at stage 'reconstruction': FileMissingError: File not found: nope.pdbqt
0
```

`v.csv` held its header row and nothing else. `v.summary.csv` correctly recorded `status=failed` — the data layer knew, the exit code did not. So

```bash
dock2md interactions -r "$R" -d "$D" -o out.csv && next_stage
```

ran `next_stage` on an empty dataset, and the only signal was a `WARNING`, the one level `--quiet` suppresses. `tests/integration/test_dd276_ligand_own_site_real.py` happened to pin exactly that shape: it asserted `returncode == 0` for a refused complex while passing `--quiet`, so the behaviour it recorded was an exit-0 run with a header-only CSV and nothing at all on either stream.

The package already contradicted itself here. DD-263, extended by DD-278, made `batch` fail for the identical condition, and said why in the source: "every compound skipped or failed is a failed command, not a success with an empty output folder." `screen` did exit 1, but only from its *later* fingerprint stage, which means stage 1 had already produced an empty dataset silently and the error named the wrong stage.

### Decision

`interactions` obeys DD-263's rule. `InteractionDatasetWriter` counts what it is handed — `summarized`, and `succeeded` for every row whose status is not `"failed"` — and `InteractionsEngine.run()` raises `Dock2MDError` when `summarized` is non-zero and `succeeded` is zero. `main()` maps that to exit 1 and reports it as a clean two-line refusal, with no traceback.

Three things about the shape, each chosen against a plausible alternative:

The guard is "nothing succeeded", not "no interaction rows were written". A `zero_interactions` compound is a valid PLIP analysis that legitimately found nothing, and `ProcessingSummaryRecord` already distinguishes it from `failed`; counting it as a failure would make a genuine no-interactions dataset start exiting 1. `succeeded` therefore tests `status != "failed"` rather than enumerating the success statuses, so a status added later is not silently read as a failure.

Partial success stays exit 0, exactly as a partially-built `batch` does. One compound through is a result.

The raise is last, after the ranking finalization, the run manifest and the citation summary. Every artifact the run would otherwise write is still written, unchanged, and the summary CSV's `failed` rows remain the detailed record; only the exit code moves. The alternative — refusing before those steps — would deny a user the `--run-manifest` they explicitly asked for precisely when they most need the provenance of a failed run. `interactions_csv_input` mode returns before the guard: it copies an already-finished dataset and attempts nothing of its own to judge.

### Resolution (2026-10-06)

Implemented as decided, in `interaction_dataset.py` (the two counters) and `interactions_engine.py` (the guard). Re-measured on the repro above: exit 1, the message `interactions: no compound/pose was analyzed successfully -- 0 of 1 processed unit(s) produced a result`, no traceback, and both CSVs still on disk with the `failed` row intact.

A deliberate consequence inside `screen`: stage 1 wraps `engine.run()` and converts a raise into `ScreenError`, so a wholly-failed screen now fails at stage `'interactions'` rather than reaching the fingerprint stage and blaming it. That is the correct attribution and it is why this entry does not also touch `screen`.

`tests/integration/test_dd276_ligand_own_site_real.py` was amended rather than left passing against the old contract. Its `returncode == 0` was incidental scaffolding on the way to DD-276's real subject (which site reaches the records), not a decision about exit codes; the property its comment named — "a per-file refusal is a failure row, not a crash" — is now asserted directly, as the absence of a traceback and the presence of both CSVs, instead of being inferred from an exit code. That is strictly stronger than what it checked before.

Tests: `tests/unit/test_dd331_interactions_exit_code.py`, 8 tests — the all-failed run through the real parser and engine, artifacts surviving the refusal, and the five counter cases (zero, all-failed, `zero_interactions`, partial, and each non-failed status). The partial-success path's real protection is the pre-existing `tests/integration/test_failure_isolation.py`, which runs one succeeding and one failing compound through real PLIP and still passes unchanged: that is the false-positive guard, and it is better evidence than a synthetic case.

Evidence is `EV-BENCH-242`.

### Not verified

Whether any user script depends on the old exit 0 for a wholly-failed run. This is a behaviour change at the CLI boundary and is the one part of this entry that could surprise someone; it is argued above from DD-263's existing rule rather than from a survey of callers. The `interactions --config` path shares `run()` and is therefore covered, but was exercised only through the standalone path's tests.



## DD-332 — [IMPLEMENTED] A per-compound failure in `batch` printed a full Python traceback, 26 lines per compound, for an expected data condition

**Date:** 2026-10-06
**Status:** **Implemented** (2026-10-06; see Resolution). Finding #1 of the CLI log-surface audit of 2026-10-05/06; measured on `origin/main` at `318ccc8` and re-measured here.

### Problem

`BuildEngine.run_batch` caught bare `Exception` per job and called `logger.exception`, which is `logger.error` plus the traceback. Measured on 14 compounds, all failing: **368 stderr lines, 14 tracebacks**, about 26 lines per compound — eight `INFO` progress lines, roughly ten traceback frames, and the summary row.

Every one of the 14 was a `MissingHeavyAtomError`, which descends `MissingAtomError` → `MappingError` → `Dock2MDError`: a typed, expected, already-actionable per-compound data condition saying which heavy atoms the reference lacked. Three costs followed. The volume is unusable at scale — a thousand compounds at a 5% failure rate is about 500 tracebacks and 1300 lines of stack frames interleaved with the results. Every frame repeated the absolute checkout path, the one genuine dev-path leak in the audit's 108 runs as against four false positives where the package was correctly echoing the user's own input path. And a stack trace for ordinary bad input trains a reader to ignore stack traces, which is how the real internal defects they exist to expose get missed.

The information was already there. The line after the log appends a clean one-liner to `outcome.failed`, which `_report_batch_outcome` prints (DD-278). The traceback added nothing.

This also contradicted a decision taken deliberately two call sites above. `engine.py`'s single-compound path catches `Dock2MDError` and re-raises it untouched specifically so the CLI reports it cleanly, and says so: DD-060B, "there's no benefit to a full traceback for an already-typed, already-actionable error; it just buries the real message." The batch worker undid that for the many-compound case.

### Decision

Split the handler by type rather than converting it wholesale.

A `Dock2MDError` is logged with `logger.error`, with the exception text interpolated into the message, so nothing that previously appeared only in the traceback's last line is lost. An untyped exception keeps `logger.exception` and its traceback, because there the traceback *is* the diagnostic: an unexpected error in the batch worker is a real internal defect. Both branches append the identical `outcome.failed` entry and `continue`, so F-7's outcome accounting and the batch isolation DD-263 relies on are untouched.

The audit's own recommendation was the one-word change `.exception` → `.error` at this site, and that is rejected here: the site catches `Exception`, so a single change would have silently destroyed the traceback for genuine internal bugs as well. The audit separately, and correctly, warned against a repo-wide sweep of `logger.exception`; the same reasoning applies within this one handler. Its further suggestion to change `engine.py`'s single-pose site is also rejected — that one catches a *non*-`Dock2MDError` and re-raises, which is exactly the case a traceback belongs to. (The audit's claim that the neighbouring `except Dock2MDError:` had "no re-raise" is simply wrong; it re-raises, with DD-060B's comment attached.)

### Resolution (2026-10-06)

Implemented as decided. Re-measured on the same 14-compound fixture: **368 stderr lines → 144, 14 tracebacks → 0, dev-path occurrences → 0**, exit code still 1 (DD-263's "built nothing" refusal is unaffected). The actionable detail survives and is more prominent than before, now that it is on the `ERROR` line itself rather than at the foot of a stack:

```
ERROR: Failed to process 'CMPD1.pdbqt' pose 1: Missing docking heavy atoms: C1, C2, O4, O12, O13
```

This also closes the worst half of the audit's finding #5: `--quiet` on a failing batch previously still emitted 70 traceback frames, because `--quiet` raises the root logger to `WARNING` and `logger.exception` logs at `ERROR`. Those frames are gone for typed failures. Adding `--quiet` to `md run`/`md prepare`, the other half of #5, is an interface addition and is deliberately not done here.

Tests: `tests/unit/test_dd332_batch_failure_logging.py`, 5 tests, driving the real `_run_batch` with an injected failure — no traceback and the detail preserved for a typed error, the traceback retained for an untyped one, and the outcome accounting identical for both.

Evidence is `EV-BENCH-242`.

### Not verified

The fixture behind the measurement is pathological by construction: 14 unrelated SMILES-derived ligands paired against one 28-heavy-atom pose, so atom correspondence genuinely cannot match and the package was right to refuse each one. The finding is not that it refused but that refusing cost 26 lines and a stack trace instead of one. A real screen's failure mix was not measured, so the 61% reduction is a figure for an all-failing batch, not a prediction for a typical run.



## DD-333 — [IMPLEMENTED] PLIP's own INFO logging reached the user on every non-MD command, eight lines per compound, one of them naming a deleted file

**Date:** 2026-10-06
**Status:** **Implemented** (2026-10-06; see Resolution). Findings #8 and #9 of the CLI log-surface audit; both measured on `318ccc8` and re-measured here.

### Problem

PLIP logs its internals at `INFO` — `PDB structure successfully read`, `analyzing one ligand`, `binding site atoms in vicinity (7.5 A max. dist: 96)`, `protonated structure written to <path>`, and more — and `main()`'s `logging.basicConfig(level=logging.INFO)` let all of it through. Measured on one compound through `interactions --complex-dir`: thirteen stderr lines, of which **eight were PLIP's and five Dock2MD's own**. At one PLIP invocation per compound that is roughly 4000 lines of third-party internals on a 500-compound screen.

One of those lines is worse than noise. `protonated structure written to /tmp/dock2md_plip_bgr5f0nb/receptor_with_ligand_protonated.pdb` names a file inside the `TemporaryDirectory` the run deletes on exit: verified absent immediately afterwards, with no `/tmp/dock2md_plip_*` remaining. Dock2MD reported writing a file that did not exist by the time a reader could look for it, under a random name that also makes two otherwise identical runs un-diffable. This was the audit's finding #9 and, unlike its four R7 false positives, it is a genuine one — the path is not the user's own input being echoed back.

Dock2MD already had the fix, in one place. `md_run_orchestrator` has raised PLIP's logger to `WARNING` since DD-068. Its comment also explains why it is applied there rather than globally: the verbosity is "specific to the MD workflow's own real verbosity, not a blanket policy for every Dock2MD command." That premise is what measurement refuted. `interactions`, `screen` and `run` call PLIP once per compound and leak the same lines at the same rate; the verbosity is PLIP's, not the MD workflow's. The decision was right and its scope was reasoned from an assumption that happened not to hold — which is the ordinary way a source comment goes stale.

### Decision

Move the suppression to the PLIP call boundary, `plip_runner`, rather than into `cli/__init__.py`. Every command that actually invokes PLIP gets it; every command that does not is untouched; and the original decision's "not a blanket policy for every Dock2MD command" constraint is honoured exactly, which a global `basicConfig` change would have violated.

Applied once per process, latched, for the reason the PLIP environment probe beside it is: a screen calls `analyze()` thousands of times, and turning one process-level fact into thousands of `setLevel` calls is how the environment probe's own comment says a real warning gets trained out of a reader. The latch is cleared by `reset_plip_environment_cache`, so a test that varies the environment gets a clean slate; the level itself is deliberately not restored there, since clearing the latch only means the next `analyze()` re-applies it.

MDAnalysis, which `md_run_orchestrator` quiets on the same two lines, is left alone: the non-MD paths do not use it.

### Resolution (2026-10-06)

Implemented as decided. Re-measured on the same single compound: **13 stderr lines → 6** (five Dock2MD `INFO` lines and the citation line), all eight PLIP lines gone, including the deleted-tempdir path, so finding #9 closes with finding #8 and needed no separate change. Both output CSVs are byte-identical before and after — `diff` clean on the interactions and summary files — confirming this is a log-surface change and nothing else. Verified through `screen` as well, where stage 1 now reports its 12 interactions with no PLIP chatter around them.

Tests: `tests/unit/test_dd333_plip_logging_quieted.py`, 5 tests — the level after a real `PLIPRunner.analyze`, the latch and its reset, and a real `interactions` subprocess asserting that none of PLIP's five signature strings reaches either stream while Dock2MD's own `interaction(s) recorded` line still does.

Evidence is `EV-BENCH-242`.

### Not verified

Whether a user ever wants PLIP's per-compound detail back. There is no `--verbose` or `--debug` flag in the package to hang it on, and the MD workflow has suppressed the same lines unconditionally since DD-068 without a way to restore them, so this follows that precedent rather than inventing an escape hatch. If one is ever wanted it should cover both paths at once. PLIP's `WARNING` and `ERROR` records are unaffected and were not separately exercised.



## DD-334 — [IMPLEMENTED] A successful `screen` restated the citation notice verbatim; with `--run-manifest`, four times across two channels

**Date:** 2026-10-06
**Status:** **Implemented** (2026-10-06; see Resolution). Finding #10 of the CLI log-surface audit; measured on `318ccc8` and re-measured here.

### Problem

Two independent defects multiplied one line.

`ScreenEngine` runs `InteractionsEngine` as its stage 1 and prints its own combined `Dependencies used (please cite)` summary once every stage has finished. The embedded stage printed its own as well, under DD-173's rule that the concise summary is cheap when there is no `--run-manifest` to hang a full citation report off. That rule is right for a standalone `interactions` run and wrong for a stage whose caller is about to print the same thing, so a successful screen repeated the line byte-identically as its second line of output.

Separately, both `_write_run_manifest` sites — `interactions_engine` and `screen_engine`, independently — did `logger.info(line)` and `print(line)` on the same string, putting one notice on stderr and on stdout. With `--run-manifest` the two defects compounded: four emissions across two channels, measured two on stdout and two on stderr.

Neither was suppressible. `--quiet` raises the root logger to `WARNING` and does nothing to `print`, so the audit's earlier "`--quiet` verified working" note — taken from `build` — did not cover this case.

### Decision

One notice, one owner, one channel.

The owner is whichever engine will not have its output composed by someone else. `InteractionsEngine` takes an `emit_citation_summary` keyword, defaulting to `True` so DD-173's standalone behaviour is exactly unchanged, and `ScreenEngine` passes `False` for its stage 1.

The channel is stdout. The line is report content rather than progress, it is what the no-manifest branch has always used, and the audit found stdout to be the clean parseable channel with zero contamination in 108 runs. So the `logger.info` half of each duplicated pair goes and the `print` stays. Dropping the `print` instead would have moved a citation obligation onto the stream users redirect away.

### Resolution (2026-10-06)

Implemented as decided. Re-measured on a real successful screen over the committed CID 3152 fixture: **two emissions → one**, on stdout, with zero on stderr. With `--run-manifest`: **four across two channels → one** on stdout, retaining the `full citation list:` form that points at `CITATION.txt`. A standalone `interactions` run still prints exactly once, as it always did.

Tests: `tests/unit/test_dd334_citation_summary_single_emission.py`, 4 tests — a real screen and a real `screen --run-manifest` subprocess counting emissions per stream, the standalone engine still emitting once, and the embedded seam emitting not at all.

Evidence is `EV-BENCH-242`.

### Not verified

Whether anything parses the citation line off stderr. Moving it to a single stream is a change in where a consumer would find it, and no survey of consumers was made; the line's content is unchanged and `CITATION.txt`/`PROVENANCE.md` remain the machine-readable record, which is the argument for considering the stderr copy redundant rather than load-bearing. `run`'s own citation path goes through `cli/__init__.py`'s generic emitter, which was not touched and was not measured for duplication.



## DD-335 — [IMPLEMENTED] `validate-config --quiet` was advertised and did nothing

**Date:** 2026-10-06
**Status:** **Implemented** (2026-10-06; see Resolution). Finding #13 of the CLI log-surface audit, which also corrected the audit's own earlier count of `--quiet` coverage.

### Problem

`cli/docking.py` declared `--quiet` on `validate-config` with the help text "Suppress INFO-level log messages". The handler, `_run_validate_config`, never read `args.quiet`, and emits no log records at all — every line is `print`. Output was byte-identical with and without the flag, on both passing and failing configs.

The generic `--quiet` handling in `cli/__init__.py` does fire for this command and does raise the root logger to `WARNING`; there is simply nothing logging for it to act on. So the flag was not broken wiring so much as a published contract with no implementation behind it.

This is worse than the sixteen commands that have no `--quiet` at all, where the absence is honest and, for short fixed-output commands like `doctor` and `init`, correct. It also revises the audit's Layer A figure of "12 commands have `--quiet`" downward: eleven working, one advertised and dead, sixteen absent.

### Decision

Keep the flag and make it true, rather than withdraw a documented option.

On this command it now means what it means everywhere else in the package — drop the informational line, keep warnings and errors — which is the faithful analogue of raising the root logger to `WARNING` for a handler whose output is all `print`. The `OK: '<config>' is a valid <kind> config.` line is suppressed; every `Warning:` and `Error:` line is not; the exit code is untouched. That leaves `--quiet` returning exactly the verdict a script wants: the exit code, plus anything that went wrong.

The help text is rewritten to say that, instead of describing log levels this command does not have.

### Resolution (2026-10-06)

Implemented as decided. Verified through the real CLI on shipped templates: `validate-config workflow_minimal.yaml` prints its `OK:` line and exits 0; with `--quiet` it prints nothing and exits 0; `--quiet` on a config that fails validation still prints the full `Error:` line and exits 1.

Tests: `tests/unit/test_dd335_validate_config_quiet.py`, 5 tests, including one that asserts the flag changes the output at all — the precise defect, since the two were previously byte-identical — and one that pins errors surviving it.

Evidence is `EV-BENCH-242`.

### Not verified

The two other `validate-config` findings from the same audit layer are deliberately left open and are not addressed here. Finding #12: `--kind` accepts only `auto|workflow|md` and all three reject the shipped `md_batch.yaml`, although `md batch` parses that file — MD-batch is a third YAML kind this command has no name for, which is a feature gap needing its own design rather than a flag fix. Finding #14: `init --template advanced` scaffolds a project that `validate-config` then refuses, because `workflow_advanced.yaml` carries `autobox_receptor` and so forces a receptor read at a tier where the other templates only reference the path; with a receptor present all three templates pass, so this is defensible as specified and is recorded rather than changed.


## DD-336 — [IMPLEMENTED] `validate-config` could not name, and so could not check, the MD-batch YAML — including the shipped `md_batch.yaml`

**Date:** 2026-10-06
**Status:** **Implemented** (2026-10-06). Finding #12 of the CLI log-surface audit, measured on `318ccc8` and fixed on `cc88483`.

### Problem

`md batch` has had its own YAML since DD-167 — the four mode blocks `multiple_ligands`, `multiple_simulations`, `parameter_sweep` and `custom_per_run_settings`, exactly one enabled. `validate-config --kind` offered `auto|workflow|md`, and all three rejected the shipped `src/dock2md/templates/md_batch.yaml`:

```
auto            -> Could not tell whether this is a workflow or an MD YAML
--kind md       -> Unknown key(s) ['combined_results','multiple_ligands',...]
--kind workflow -> Unknown key(s) [...the same...]
```

`dock2md md batch md_batch.yaml` parsed the same file without complaint, reaching a genuinely missing `reference_ligand.sdf`. So the command whose documented job is checking an overnight configuration before it runs could not check one of the package's own templates, and the error it gave for the attempt was misleading: "unknown keys" is what you say about a typo, not about a file you are holding against the wrong schema entirely.

### Decision

`md-batch` becomes the third kind, detected the way DD-249 already decided the first two are: from the loader's own key set, never a third hand-maintained list. `md_batch_config.VALID_MODES` is that set.

`detect_config_kind` generalizes from a two-way comparison to "exactly one kind's distinctive keys appear", keeping the existing refusal semantics unchanged — ambiguous or unrecognized still returns `None` and the caller refuses rather than guessing. Each kind's keys have the other two subtracted. The three sets are disjoint today and a test pins that, but subtracting rather than asserting keeps the detection honest if a key is ever added to two of them.

Validation runs `load_batch_spec`, the same load-only call `md batch` makes first, so the command keeps its contract: the check the real command would do, with nothing built or run. Both `BatchConfigError` and `MDWorkflowConfigError` are caught, because `load_batch_spec` raises its own type for the batch document and lets the referenced `md_setup`'s type through unchanged — and a batch file whose `md_setup` is wrong is a failure of that batch file, which is the whole point of validating before an overnight job.

### Resolution (2026-10-06)

Implemented as decided. The shipped `md_batch.yaml` is now detected as `md-batch` by `auto` and reports the file it genuinely references and the user has not supplied (`reference_ligand.sdf`), exit 1 — identical to what `md batch` reports, and no longer a spurious key complaint. The other shipped templates still detect as before.

Tests: `tests/unit/test_dd336_validate_config_md_batch.py`, 9 tests — the three key sets being disjoint, the batch template detected, the md and workflow templates unchanged, the parser choice, a structurally invalid batch file, the no-kind refusal naming all three kinds, and `CONFIG_KINDS` matching the parser.

That last test exists because the first version of this change missed `CONFIG_KINDS`, the module-level tuple naming the kinds: the parser was updated to four and the constant was left declaring three. An independent review found it. The tuple is deliberately repeated in `cli/docking.py` rather than imported — `validate_config` pulls in `workflow_config`, `fingerprint` and `reference_resolution`, and `cli/docking.py` imports it lazily inside the handler so the CLI does not pay for that chain on every invocation just to describe a flag — so the duplication is real and needed a test to hold the two together rather than a comment asking the next person to remember.

Evidence is `EV-BENCH-243`.

### Not verified

Whether a batch YAML could be written that `load_batch_spec` accepts but `md batch` later rejects — the two now share one call, so this would be a defect in that call rather than in the detection. Audit finding #14 (`init --template advanced` scaffolds a project `validate-config` then refuses, because `autobox_receptor` forces a receptor read at a tier where the other templates only reference the path) is still deliberately not changed: with a receptor present all three templates pass, so it is defensible as specified.


## DD-337 — [IMPLEMENTED] An ordinary bad `md batch` config printed a Python traceback, because `BatchConfigError` was not a `Dock2MDError`

**Date:** 2026-10-06
**Status:** **Implemented** (2026-10-06). Found while implementing DD-336, not by the audit.

### Problem

`BatchConfigError` derived from `ValueError`. `main()`'s DD-060B handler reports a `Dock2MDError` as one clean line and keeps tracebacks for genuinely unexpected failures, so this class fell through to `except Exception` and every ordinary bad batch config exited with a full stack. Measured, a config with no mode enabled: eight frames above a message that was already complete and actionable —

```
dock2md.md_batch_config.BatchConfigError: No batch mode is enabled -- exactly one
of ('multiple_ligands', 'multiple_simulations', 'parameter_sweep',
'custom_per_run_settings') must have 'enabled: true'.
```

This is DD-332's failure mode one level up, and the command contradicted itself: `MDWorkflowConfigError`, which `md_batch_config` lets through unchanged from a referenced `md_setup`, has been a `Dock2MDError` since it was written. So one `md batch` invocation reported the same class of user mistake in two different ways depending on which half of the file it was in.

### Decision

`class BatchConfigError(Dock2MDError, ValueError)`. `Dock2MDError` is added so the CLI reports it the way it reports every other config error; `ValueError` stays in the bases so anything catching it keeps working. Nothing in `src/` relies on the `ValueError` base — the two `except ValueError` sites in `md_batch_orchestrator` guard `float()` calls on CSV rows — but it is part of the class's observable shape and costs nothing to keep.

No message changes: the text was never the problem.

### Resolution (2026-10-06)

Implemented as decided. The same invocation now prints one `ERROR: Dock2MD failed: No batch mode is enabled ...` line, exit 1, no traceback, no internal paths.

Tests: `tests/unit/test_dd337_batch_config_error_is_typed.py`, 5 tests — both base classes, no traceback and no internal path through the real CLI, and the message surviving intact.

Evidence is `EV-BENCH-243`.

### Not verified

Whether other `ValueError`-based error types elsewhere in the package have the same gap. This one was found by following DD-336's code path, not by a sweep; a sweep of exception base classes against the DD-060B handler is worth doing and was not done here.


## DD-338 — [IMPLEMENTED] `md run` and `md prepare`, the most verbose commands in the package, were the ones without `--quiet`

**Date:** 2026-10-06
**Status:** **Implemented** (2026-10-06). The remaining half of audit finding #5; its other half (tracebacks surviving `batch --quiet`) was closed by DD-332.

### Problem

Of 28 leaf commands, 12 carried `--quiet` and 16 did not. For most of the 16 that is correct — `doctor`, `init` and friends print a short fixed report and have nothing to suppress. `md run` (21 options) and `md prepare` (12) are the opposite case: the longest-running and most verbose commands in the package, and the ones a user is most likely to tee to a file for a multi-day job. They had no `--quiet` at all.

### Decision

Add the flag to both. `cli/__init__.py` already raises the root logger to `WARNING` for any command carrying it — that is what the `getattr(args, "quiet", False)` idiom is for — so the INFO suppression comes free with the flag's existence.

The stage announcements need their own gate: `progress.StageProgress` uses `print`, deliberately (DD-069 rejected scraping `mdrun`'s output to synthesize a percentage, and chose plain prints over a progress-bar dependency), so the logging switch cannot reach it.

That gate lives in `progress.py` as a module-level switch, not as a constructor argument. Every `StageProgress` is built inside `md_run_orchestrator` / `md_prepare_orchestrator`, which `CLAUDE.md` section 5 freezes; threading a parameter through them would make an infrastructure edit out of a purely presentational change. Setting a flag in the small reporter module does not, and both orchestrators are untouched.

What `--quiet` does **not** suppress: warnings, errors, and the result a run ends with — the manifest, report, figures and provenance paths. The flag means "drop the progress narration", never "hide the outcome", which is the contract DD-335 settled for `validate-config` on the same day.

### Resolution (2026-10-06)

Implemented as decided. Measured on a real GROMACS 2026.3 apo run (the `EV-BENCH-243` probe): **stderr 10 lines -> 1**, the eight stage lines and the INFO citation line gone, stdout unchanged at 11 lines with every output path still printed. The one surviving stderr line is MDAnalysis's own `netCDF4 is not available` warning, correctly kept — it is a `WARNING`, and `--quiet` keeps warnings.

Tests: `tests/unit/test_dd338_md_quiet.py` — the flag on both commands and its default, stage lines printed and silenced, a failing stage still propagating its exception while silent, timing still measured, the switch round-tripping, and both handlers actually applying and clearing it.

Those last two exist because a review found the first version tested the flag and the gate but nothing in between: deleting both `set_quiet(...)` calls from `cli/md.py` left every test green. The flag existed, the gate worked, and nothing connected them.

Evidence is `EV-BENCH-243`.

### Not verified

Whether the stdout block (`Execution Environment` and the output paths) should also be suppressible. It is the run's result, so it is deliberately kept, but a user who wants literally nothing but the exit code has no way to get it. `md batch`, `md init`, `md progress` and `md plot` still have no `--quiet`; only the two the finding named were changed.


## DD-339 — [IMPLEMENTED] The DD-199 identity-gate refusal was written for a maintainer, not for the user reading it

**Date:** 2026-10-06
**Status:** **Implemented** (2026-10-06). Finding #6 of the CLI log-surface audit.

### Problem

A refused permissive match logged:

```
WARNING: DD-199 identity gate refused a permissive match for 'CMPD1': Heavy-atom
count differs: reference has 13, pose has 28. This is the signature of a genuine
reference/pose correspondence problem, not something a permissive match should
paper over. Reporting the original name-match failure rather than attempting
Step 1/Step 2.
```

Two different problems in one line. The wrapper names a DD number, an internal gate and two internal strategy numbers — none of which a user can act on or look up. The reason ends with a paragraph arguing why the gate ought to exist, which is addressed to whoever might someday weaken it and is of no use to someone who just needs to know that their two files disagree.

### Decision

Say what is wrong and what to do about it; leave the justification in the code, where it already was.

The warning becomes "Reference and pose for 'X' do not describe the same molecule, so no atom mapping was attempted: <reason> Check that the reference ligand file matches this docking pose — a wrong `--ligand`/`--ligand-dir` file is the usual cause." The DD-199 reference moves to the comment directly above it, which is where a maintainer looks.

The reason keeps its measurement and drops its argument. The `"Heavy-atom count differs"` prefix is deliberately unchanged: the reason string also becomes `MappingResult.note` and reaches the summary CSV, and tests pin that prefix.

### Resolution (2026-10-06)

Implemented as decided, in `chemistry.py`. Behaviour is identical — the gate refuses exactly what it refused before; only the sentences changed.

The first version of the replacement was itself wrong, and a review caught it. It read "Reference and pose for 'X' do not describe the same molecule, so no atom mapping was attempted ... a wrong `--ligand`/`--ligand-dir` file is the usual cause", which overclaims three ways: mapping *was* attempted (name matching and the graph match both ran and failed before this point — only the looser fallbacks are skipped); not every reason reaching this line is an identity mismatch (two are connectivity-perception failures, and the ring-count and degree-sequence checks are tolerant heuristics over a graph this method's own docstring calls imperfect); and a wrong file is the usual cause of a count or composition mismatch, not of a perception failure. Replacing maintainer jargon with a friendlier sentence had made the message easier to read and less true, which is a worse defect than the one being fixed. It now says what happened — mapping failed and no looser match was tried — carries `identity_reason` for which case it is, and makes the file hint conditional.

Tests: covered in `tests/unit/test_dd339_341_failure_reporting.py` — the reason still carries the measurement and the pinned prefix, and no longer carries the design argument.

Evidence is `EV-BENCH-243`.

### Not verified

The other `_identity_gate` reasons (elemental composition, ring count, degree sequence) were read and left alone: they state measurements already. Whether "do not describe the same molecule" is the right phrase for a near-miss caused by one mis-perceived bond, which is the case DD-199's tolerance exists to recover from — it is accurate for the refusals that reach this line, since the gate has already decided they are not recoverable.


## DD-340 — [IMPLEMENTED] `screen` restated every failure at three levels

**Date:** 2026-10-06
**Status:** **Implemented** (2026-10-06). Finding #3 of the CLI log-surface audit.

### Problem

One failed compound in a `screen` produced three lines about itself: a stage-1 `WARNING` naming the identifier, pose, stage and message; a stage-2 `WARNING` ("Excluded from fingerprints (failed)") naming the same four things; and the closing `ERROR`. The audit's estimate for 500 compounds with half failing is about 1000 lines restating roughly 250 distinct causes.

The stage-2 line is not redundant in general. `fingerprint` also runs standalone, and there it is the only report a user gets — it reads a summary CSV that some earlier, possibly separate, invocation wrote, so without it nobody hears which compounds were dropped.

### Decision

The same seam DD-334 used the same day: `FingerprintEngine` takes `report_failed_rows`, defaulting to `True` so standalone behaviour is unchanged, and `ScreenEngine` passes `False` because its stage 1 has already reported those exact failures.

The count is not suppressed — the "Built N fingerprint(s) (M failed compound/pose skipped)" line above the loop is emitted either way, so a screen still says how many were dropped, and `interactions.summary.csv` remains the per-row record.

### Resolution (2026-10-06)

Implemented as decided, in `fingerprint_engine.py` and `screen_engine.py`.

Tests: in `tests/unit/test_dd339_341_failure_reporting.py` — a standalone run reporting each excluded row, an embedded run reporting none, the count line surviving either way, and `ScreenEngine` constructing its stage with reporting off.

The first version's two tests only asserted that the constructor stored the flag, which a review pointed out would pass with `screen_engine.py` reverted — they tested the parameter, not the behaviour or the wiring. They now drive the real `run()` far enough to reach the excluded-rows loop, and drive `_run_fingerprint_stage` with a stubbed engine to pin what `ScreenEngine` actually passes.

Evidence is `EV-BENCH-243`.

### Not verified

The 1000-line figure is the audit's arithmetic for a 500-compound screen, not a measurement: the fix was verified on the seam and on the committed single-compound fixture, not on a large failing screen. The closing `ERROR` is unchanged and still restates the stage that failed, which is correct — it is the command's exit message, not a per-compound line.


## DD-341 — [IMPLEMENTED] `batch` stated one root cause once per compound, because the recorded reason embedded the compound's own identifier

**Date:** 2026-10-06
**Status:** **Implemented** (2026-10-06). Finding #4 of the CLI log-surface audit.

### Problem

Fourteen compounds skipped for one cause — no `-l/--ligand-dir` was passed — produced 32 stderr lines: fourteen live `WARNING: Skipping ...` lines, fourteen `  skipped <name>: ...` summary lines repeating the same sentence, and the closing error.

The audit read this as the summary block being redundant with the warnings. It is not, and DD-278 added that block deliberately, because the warnings alone are suppressible and "otherwise visible only as log warnings". The actual cause is narrower and was only visible once the obvious fix was tried and did nothing: `BatchLoader._skip` records one string for both purposes, and that string embeds the compound's own identifier twice. Fourteen jobs with one cause therefore recorded fourteen *distinct* reasons, and no amount of grouping in the reporter could tell they were the same.

### Decision

Separate the two audiences `_skip` was serving with one string. `reason` becomes the groupable shared cause and is what gets recorded; `detail` is the per-compound wording and is what gets logged live. `detail` defaults to `reason`, so every other call site is unchanged.

`_report_batch_outcome` then groups by reason: one line per distinct cause, followed by the names. A group of one is formatted exactly as before, which is both the common case and what DD-278's tests pin.

The live warnings keep the specific filenames and stay one per compound. They are a feed, and per-item is right for a feed — a user watching a thousand-compound batch wants to see skips as they happen, with the exact file to add. The summary is a report, where repetition is just length.

### Resolution (2026-10-06)

Implemented as decided, in `parser.py` and `cli/reconstruction.py`. Measured on the same fourteen-compound fixture: **32 stderr lines -> 20**, with the shared cause stated once and all fourteen names listed. Nothing is dropped.

A review of the first version found that "a group of one is formatted exactly as before" was false in it: a lone skip printed the *groupable* reason, so it showed the literal `'<identifier>.sdf'/'<identifier>.mol2'` placeholder and had lost its `(identifier 'X')` prefix — the end-of-run line for a single compound was strictly less useful than before the change, which is the opposite of the intent. `BatchLoader._skip` now records both strings (`(name, reason, detail)`) and the reporter prints `detail` when a group turns out to hold one job, so that claim is now true and tested by comparing the whole line rather than its prefix. `failed` entries still carry two elements and fall back to the reason, which for them is already per-compound.

Tests: in `tests/unit/test_dd339_341_failure_reporting.py` — one cause summarized once, every name still printed, the live warnings keeping their per-compound filenames, and a single skip formatted exactly as before.

Evidence is `EV-BENCH-243`.

### Not verified

Only the `--mode md` chemistry skip was given a separate `detail`; the other `_skip` call sites still pass one string and group only when their reasons happen to coincide (the "no matching reference ligand found in '<dir>'" reason does, since the directory is shared). Failed jobs — as opposed to skipped ones — carry `(pose N) <exception text>`, which varies per compound, so they rarely group; that was left alone rather than normalized, because an exception's text is not Dock2MD's to restructure.


## DD-342 — [IMPLEMENTED] MDAnalysis's "netCDF4 is not available" record reached every MD run's stderr, and was the only line `md run --quiet` printed there

**Date:** 2026-10-06
**Status:** **Implemented** (2026-10-06). The first of the two items DN-024 recorded and deferred. It needed **no frozen file**: the fix lives in a new `third_party_logging.py` and one call in `cli/__init__.py`, so no infrastructure exception is being claimed here (DD-343, which does edit `md_run_orchestrator.py`, claims its own).

### Problem

Every real MD run, on either engine, printed on stderr:

```
WARNING: netCDF4 is not available. Writing AMBER ncdf files will be slow.
```

Dock2MD never writes AMBER ncdf files, so a user can do nothing with it. Since DD-338 added `--quiet`, it was also the *only* line a quiet GROMACS run printed to stderr (10 lines -> 1), which made the one piece of unactionable noise look like the one thing worth reading. `--quiet` keeps warnings deliberately (DD-335, DD-338), so the flag could not be the fix.

### Decision

Drop that one record with a `logging.Filter` and leave everything else alone.

Three properties of the record fixed where the filter has to sit, and the first two contradict the obvious placement:

- **It is a logging record, not a `warnings` warning.** MDAnalysis calls `logging.getLogger("MDAnalysis.coordinates.AMBER").warning(...)`; the `WARNING: ` prefix is `main()`'s own `basicConfig` format. So the tool is a log filter, not `warnings.filterwarnings` (the shape `openmm_trajectory_preparation.py` uses for a different message). This was checked against `MDAnalysis/coordinates/TRJ.py:151` in the installed 2.10.0, not assumed from the format.
- **A logger's filters run only for records that logger originates.** A filter on the parent `"MDAnalysis"` logger never sees a record emitted on the child, so DD-068's `MDAnalysis` line was the wrong place even before timing is considered. The filter is on `MDAnalysis.coordinates.AMBER`.
- **It is emitted at import time**, inside a module-level `except ImportError`. A filter installed beside DD-068's two lines in `md_run_orchestrator` would run after that import and miss it.

MDAnalysis is imported lazily, inside functions, by every analysis module, and `import dock2md.cli` does not load it, so installing the filter in `main()` immediately after `logging.basicConfig` runs before the first `import MDAnalysis` for every command and both invocation forms. That also answers the question DD-333 raised for PLIP: nine modules import MDAnalysis (`clustering_analysis`, `dssp_analysis`, `dynamics_analysis`, `ligand_dynamics`, `openmm_trajectory_preparation`, `simulation_engine`, `structural_analysis`, `trajectory_interactions`, `water_analysis`), so a per-call-boundary fix would have needed repeating at each; one filter at the point logging is configured covers them all.

The logger's *level* is not touched. DD-068 keeps MDAnalysis at `WARNING` because its other warnings can matter, and raising it to `ERROR` would hide them. The filter matches the message text by prefix, so a different warning on the same logger still appears.

### Resolution (2026-10-06)

Implemented as decided. Measured on real runs of the `EV-BENCH-243` probe, GROMACS 2026.3 and OpenMM 8.5.2 on the CPU platform:

- **GROMACS `md run`:** stderr 10 -> 8 lines (the netCDF4 line, plus the citation line which DD-343 moved). **GROMACS `md run --quiet`: stderr 1 -> 0 lines.** A quiet run now writes nothing at all to stderr.
- **OpenMM `md run`:** the netCDF4 line gone. **OpenMM `md run --quiet`: stderr 5 -> 4 lines.** The four that remain are not this message — see DN-025.

Tests in `tests/unit/test_dd342_md_log_surface.py`: the record is dropped; the same logger's other warnings, a sibling module's, and `MDAnalysis` itself still reach the user; the level stays unset; installing twice leaves one filter; `main()` installs it; and, in a fresh interpreter against the real library, `import MDAnalysis` prints no `netCDF4` line (skipped where `netCDF4` is installed, because then there is nothing to emit). A control test with no filter proves the record exists to be dropped. Removing the `install_third_party_log_filters()` call from `main()` fails the `main()` test and nothing else, which is the connection that test exists to pin.

Evidence is `EV-BENCH-244`.

### Not verified

`netCDF4` itself being installed. In that case MDAnalysis emits nothing and the filter is inert, which is the intended outcome, but the fresh-interpreter test skips rather than proving it. A *different* MDAnalysis version may reword the message, in which case the prefix match stops matching and the line returns: the test that would notice is the fresh-interpreter one, which only runs where `netCDF4` is absent. The filter is installed by `main()`, so a program that imports Dock2MD modules directly, without `main()`, does not get it; that is the same boundary DD-068 and DD-338 already have.


## DD-343 — [IMPLEMENTED] An MD run's "Dependencies used" notice went to stderr through the logger, where `interactions` and `screen` print the same notice to stdout

**Date:** 2026-10-06
**Status:** **Implemented** (2026-10-06). **Edits frozen infrastructure** (`md_run_orchestrator.py`, `CLAUDE.md` section 5): one statement, on the owner's explicit request of 2026-10-06 — they read DN-024's two deferred items, chose them, and asked for the work to be handed to a fresh session. The bar section 5 sets is evidence, not argument; the evidence is `EV-BENCH-244`. The second of the two items DN-024 deferred.

### Problem

`md_run_orchestrator.py` reported what a run used with `logger.info(...)`, so the notice arrived on **stderr**. DD-334 (the same day) settled the opposite for `interactions` and `screen`: the citation notice is report content, not progress, so it belongs on **stdout**, once. The same notice therefore arrived on a different stream depending on which command produced it, and anything scripting it had to handle both.

Unlike DD-334's case this one was **not duplicated** — measured, one emission — so it was a consistency gap and not a defect, and nothing here "fixes a duplication". (A second reader of this entry should not look for one.)

### Decision

Print it, exactly as DD-334 does, with the text unchanged: `Dependencies used: ... (full citation list: <path>)`. Nothing parses the string; `publication_provenance.py:923` mentions it only in a docstring, and the other writers of the same text are `run_engine/coordinator.py` (the docking `run`, left alone) and the two DD-334 sites.

**`--quiet` does not suppress it. This is the decision, not an oversight.** Moving the line from `logger.info` to `print` changes its `--quiet` behaviour: the logger path was silenced by the root-logger switch, a `print` is not. The two readings were:

- *Match `interactions`.* DD-334's standalone `interactions` prints the line with `print`, so it survives `--quiet`. The MD run then behaves the same, which is the point of the change.
- *Silence it under `--quiet`.* Defensible, since the notice is not a warning or an error.

The first is chosen, for the reason DD-338 already wrote into `progress.py`: `--quiet` means "drop the progress narration", never "hide the outcome", and the run's results are the manifest, report, figures and provenance paths, all of which a quiet run still prints. The citation pointer is a fifth result of the same kind, and the one a user needs to be able to find when writing up the work. It is also a single line on stdout, which is the stream a script reads, so it costs a quiet run nothing it was trying to avoid.

For a run executed through the dispatch layer the line is emitted wherever the orchestrator runs, exactly as the `logger.info` it replaces was; this entry does not re-route it.

**`md batch` is affected too, and the first version of this entry did not say so.** `md_batch_orchestrator.py:326` calls `run_md_workflow` once per item, so a batch now prints one `Dependencies used` line per item on **stdout**, interleaved with its own progress, where it previously printed them on stderr. `md batch` has no `--quiet` (DD-338 left it out), so there is no switch that silences them. The lines are accurate and per-item, so this is not a defect, but N identical notices are noise of exactly the kind this arc removes, and a batch-level fix (state it once, after the summary, as `screen` does under DD-334) is the natural follow-up. It is not done here because it touches the batch orchestrator and wants its own decision.

### Resolution (2026-10-06)

Implemented as decided: one statement changed in `md_run_orchestrator.py`. `CITATION.txt` and `PROVENANCE.md` are unchanged by construction (the line is emitted after both are written) and unchanged on comparison (`EV-BENCH-244`). Measured on real runs: the notice appears on stdout **exactly once** for GROMACS and for OpenMM, with and without `--quiet`, and on neither stderr nor the logger. GROMACS stdout 11 -> 12 lines, stderr 10 -> 8 (the netCDF4 line, DD-342, and this one).

Tests in `tests/unit/test_dd342_md_log_surface.py`, driving the real `run_md_workflow` tail with stubbed engines: on stdout exactly once, absent from stderr and from the logger, present with `--quiet` and without it, absent when no dependency was recorded. Reverting the change fails exactly those three cases and none of the netCDF4 ones.

### Not verified

A run dispatched to another machine (DD-143/144) or `--detach`ed: the line is printed where the orchestrator runs, so for a remote run it would appear in the remote's output rather than the invoking terminal, as the logger line did. That was not exercised. The docking `run`'s equivalent (`run_engine/coordinator.py`, still `logger.info`) was deliberately not changed — it is the docking path, outside the MD subsystem this entry covers — so one command family still differs; it is a candidate for the same treatment, not a decision made here.


## DD-344 — [IMPLEMENTED] `AnalysisEngine.run` computed `water_site` and returned `None` for it; `ligand_dynamics.py` advertised a dihedral analysis that was never built

**Date:** 2026-10-07
**Status:** **Implemented** (the fix merged 2026-10-06 in #354, `bbfdfe0`, without a ledger entry; this entry records it and tightens its test).

### Problem

Two defects, both found by an outside read of the analysis layer, both confirmed against `origin/main` at `80fdd6d` before anything was changed.

`AnalysisResult` has declared `water_site: Optional[WaterSiteSeries]` since DD-224. `AnalysisEngine.run` computed the series and wrote `water_site.csv`, and then built its return value from every other capability and left `water_site` out. A caller that requested the capability got the file on disk and `None` in the object, which is the one state the dataclass's own docstring rules out: a field is `None` "when its capability was not requested". No code in `src/` or `tests/` read the attribute, which is why nothing failed.

The module docstring of `ligand_dynamics.py` said the module provides centre-of-mass displacement "and dihedral evolution". It provides only the first. `analysis_engine.py` already said dihedral evolution was "deliberately NOT added -- deferred to DD-101", so the two files contradicted each other and the engine was the correct one.

### Decision

Return what was computed, and make the omission impossible to repeat quietly. The fix is one keyword in the return statement. The guard is a test that every field `AnalysisResult` declares is a keyword of the `AnalysisResult(...)` call that `run` returns.

The docstring now describes the module as it is and names DD-101 as where dihedral evolution lives.

### Resolution (2026-10-07)

#354 added `water_site=water_site` and rewrote the docstring. Its two tests searched the source text of `run` for `"<field>="`. That search cannot see `rmsd` being dropped, because `"rmsd="` is also a substring of `ligand_rmsd=`. Both tests now read the keyword names from the syntax tree, and also require exactly one `return AnalysisResult(...)` in `run`, so a second return path added later is caught rather than ignored. The `DD-XXX` placeholder #354 left in the two docstrings is replaced by this number.

Checked by mutation, in this branch's own source tree: with `rmsd=rmsd` deleted from the return statement the guard fails naming `['rmsd']`, and with it restored `tests/unit/test_dd224_water_site.py` passes, 15 of 15.

### Not verified

These are tests of the source, not of behaviour: no test calls `run` with `water_site` requested and inspects the returned object, because that needs a prepared trajectory with solvent retained. The on-disk `water_site.csv` path is unchanged and was not re-measured. Whether any user-facing document repeats the dihedral claim was not surveyed here.


## DD-345 — [IMPLEMENTED] MDAnalysis's `DCDReader` deprecation notice reached every single-chain apo OpenMM run, and `--quiet` did not stop it

**Date:** 2026-10-07
**Status:** **Implemented** (2026-10-07), on the owner's decision of 2026-10-07 on `DN-025`: the DCD warning may be scoped, and the missing-resid warning is kept until `DN-027` is resolved. It needs **no frozen file** (`third_party_logging.py`, the module DD-342 created).

### Problem

`DN-025` recorded two MDAnalysis `warnings`-module warnings on the probed OpenMM run, surviving `--quiet`. This is the second: MDAnalysis announcing that `DCDReader` will stop copying timesteps in 3.0. Dock2MD depends on neither behaviour, and nothing a user can do changes it. It appears wherever an analysis reads the raw `.dcd`, which `openmm_trajectory_preparation.py` replaces with a re-imaged `.xtc` whenever there is more than one chain or a ligand; so on single-chain apo runs.

### Decision

Ignore it with `warnings.filterwarnings("ignore", message=<prefix>, category=DeprecationWarning)`, installed by the same `install_third_party_log_filters()` DD-342 added and so from `main()` as well. Unlike the netCDF4 record this one is a `warnings` warning, which is filtered when raised, so it has none of the import-time subtlety; it is matched on text **and** category, so another `DeprecationWarning`, or the same text as a `UserWarning`, still appears.

**The missing-resid warning is deliberately not touched, and a test pins that.** It is the only visible sign of `DN-027` (OpenMM's `system.pdb` gives overflowing waters the same resid; a water-site analysis then silently returns a wrong answer). Silencing it is a decision with a failing test, not a side effect of a broad filter.

### Resolution (2026-10-07)

Implemented as decided. Tests in `tests/unit/test_dd344_dcd_warning_filter.py`: the notice is dropped; the resid warning is kept; another `DeprecationWarning` and the same text in another category still appear; installing twice adds one filter; and, in a fresh interpreter against the real library, writing and reading a real DCD prints the notice without the filter (the control) and nothing with it. Removing the `filterwarnings` call fails exactly the drop test and the end-to-end test.

### Not verified

A full OpenMM `md run` after the change. The end-to-end test reads a real DCD through the real MDAnalysis, but it is not the pipeline; the expected effect is OpenMM `--quiet` stderr 4 -> 2 lines (the resid warning only), and was not re-measured. A different MDAnalysis version may reword the notice, which the fresh-interpreter test would report as a skip rather than a failure.


## DD-346 — [IMPLEMENTED] The `water_site` capability could not be enabled from YAML on either engine, and `engine: openmm` was never refused for it

**Date:** 2026-10-07
**Status:** **Implemented** (2026-10-07), on the owner's decision of 2026-10-07 on `DN-028`: approve the configuration fix and an explicit OpenMM refusal. A change to the public YAML vocabulary (`CLAUDE.md` section 3, Lane 3). It touches `md_workflow_config.py` and `analysis_engine.py` and **no frozen file**.

### Problem

Measured through `dock2md validate-config`, on the GROMACS and the OpenMM probe configs alike. Declaring `water_site` as a capability with no block was refused: `Capability 'water_site' needs 'analysis.water_site.reference' ... Expected: analysis.water_site: {reference: ...}`. Declaring exactly that block was refused: `Unknown key(s) ['water_site'] in 'analysis' section. Expected one of: ['capabilities', 'expected_interactions']`. No YAML a user could write loaded, so the capability (DD-224) was unreachable through `md run`.

The loader reads `analysis.water_site` and the orchestrator consumes it; only `_ANALYSIS_KEYS` was never extended when DD-224's parser was recovered (`6002402`). The test that should have caught it, `test_dd224_water_site.py::test_water_site_without_a_reference_is_refused_at_config_read_time`, asserts that the *source text* contains `analysis.water_site.reference`; it never loads a file.

The second half is the same drift in a different list. The loader derived its GROMACS-only set as `DEFAULT_CAPABILITIES - DEFAULT_OPENMM_CAPABILITIES`, which can only ever name a *default* capability. `water_site` is opt-in, so it was not in it, yet it builds its trajectory from the production `.tpr` and `.xtc` through `gmx make_ndx`/`gmx trjconv`, which an OpenMM run does not produce. With the first half fixed, an OpenMM config requesting it would have loaded and failed late and obscurely, after the simulation.

### Decision

- Add `water_site` to `_ANALYSIS_KEYS` and give the block its own closed key set (`reference`, `site_atoms`, `cutoff_nm`) with the loader's usual typed checks: unknown keys refused, `reference` and `site_atoms` non-empty strings, `cutoff_nm` a positive number. The block was previously read with no validation at all, so a typo such as `cutoff:` was silently ignored and a string cutoff would have crashed during analysis.
- Export one public `GROMACS_ONLY_CAPABILITIES` from `analysis_engine.py`, now `{thermodynamics, sasa, water_site}`, and have the loader import it instead of deriving its own, the discipline DD-249 already applies to `LIGAND_REQUIRED_CAPABILITIES`. `DEFAULT_OPENMM_CAPABILITIES` is unchanged in value because `water_site` was never a default. The private name the engine and existing tests use is kept as an alias.
- Refuse `water_site` for `engine: openmm` when the file is read, in the same structured form as `thermodynamics` and `sasa`, naming why.

A block declared without the capability stays accepted and inert: nothing is built unless the capability is enabled.

### Resolution (2026-10-07)

Measured through the real CLI on the same two configs. GROMACS with the block: refused as an unknown key before; `OK: ... is a valid md config.` (exit 0) after. OpenMM with the block: refused as an unknown key before (for the wrong reason, and the same refusal GROMACS got); after, refused for the right one: `'analysis.capabilities' requested ['water_site'], which orchestrate a real GROMACS subprocess directly (... or the production .tpr/.xtc that water_site is built from) -- no OpenMM-native implementation exists yet`, with the usual Expected/Found/Suggestion block, exit 1.

Tests in `tests/unit/test_dd346_water_site_yaml.py`, every one loading a real file through `load_md_workflow_config`: the block loads with all three fields, with only the reference, and without the capability; the capability alone is still refused naming the block; six malformed blocks are refused with the right reason; a non-mapping block is refused; OpenMM refuses it and still accepts other capabilities; the loader and the engine hold the same set object; the OpenMM default set is unchanged. Reverting each fix: removing `water_site` from `_ANALYSIS_KEYS` fails 9 of 16; restoring the old derived set fails the OpenMM test with `DID NOT RAISE`, which is the original gap reproduced, and the shared-set test.

### Not verified

**A real end-to-end `water_site` run.** This makes the capability configurable; it does not show it works. `DD-344` (merged separately) fixed a different defect in the same capability, `AnalysisEngine.run` returning `None` for it, and records that no test calls `run` with it requested. The two together mean the path from a YAML file to a written `water_site.csv` has still never been exercised for real, which is worth doing once on a solvent-retaining GROMACS run before the capability is relied on.

When an OpenMM config requests `water_site` without the block, the user is told first that the reference is missing and, after adding it, that OpenMM is refused: the existing missing-reference check runs before the engine check. Both refusals are at read time, so nothing is lost, but the order is not the kindest. `water_site` is also not described in `docs/USAGE.md`; the capability list there does not mention it, so a user cannot learn the block's shape except from the refusal message.


## DD-347 — [IMPLEMENTED] `protocol.seed` fixes the initial velocities and nothing else; the documents said it made a run reproducible, and the seed that governs the dynamics was recorded nowhere

**Date:** 2026-10-07
**Status:** **Implemented** (2026-10-07), on the owner's decision of 2026-10-07 on `DN-026`: correct the documentation and record `ld-seed`; **no behaviour change**. It includes a **comment-only edit to frozen `mdp_generator.py`** (`CLAUDE.md` section 5), proven code-neutral below; `simulation_engine.py` and every `.mdp` template are untouched.

### Problem

Measured in `EV-BENCH-244`: two GROMACS runs of identical code and configuration with `seed: 42` differ in every analysis CSV. NVT's `gen-seed` is 42 in both, so the velocity generator is not the source; the source is `ld-seed = -1`, which GROMACS replaces with a fresh random seed on every run and which reseeds the stochastic v-rescale / c-rescale coupling the shipped templates use. Nothing in `src/` sets it. That the changing `ld-seed` is *what* drives the divergence is inferred from the two logs and from how GROMACS uses it, not isolated by a run with it pinned.

Five passages said otherwise: the comment in `mdp_generator.py` ("the only stochastic step this pipeline introduces at the .mdp level"), three in `docs/USAGE.md` (the `protocol.seed` example, its table row, and the Replicas "Seeds" paragraph, which also said a shared seed gives "identical trajectories" and that recorded seeds make "the whole set reproducible"), and the `md_replicas.py` docstring. And the manifest's effective-parameters table recorded `gen-seed` and not `ld-seed`, so a run's own methods record did not say its dynamics were unpinned.

### Decision

- Correct all five passages: the seed reproduces the starting velocities and not the dynamics; two runs of one seed differ; use replicas, not a seed, to measure that variation; a replica re-run from its recorded seed starts from the same velocities and diverges.
- Record `ld-seed` in `_RECORDED_MDP_KEYS` (`md_provenance_capture.py`, not frozen). `mdout.mdp` echoes the value *in force*, `-1`, so the table now states that the thermostat seed was not pinned, beside `gen-seed`.
- **Not done, by decision: deriving `ld-seed` from `protocol.seed`.** That would change the scientific behaviour of a frozen protocol, and the owner chose "no behaviour change". It was also not shown to give reproducibility: multi-threaded GROMACS in mixed precision is not bitwise reproducible in general.

### Resolution (2026-10-07)

The `mdp_generator.py` edit is comments only: the file's AST, which excludes comments, is **identical before and after** (compared with `ast.dump`). `tests/unit/test_dd347_ld_seed_provenance.py`: the key is recorded; the value in force is captured from an `mdout.mdp` beside `gen-seed`, in order; an underscore spelling is normalised; an absent key is omitted, not invented; and `PROVENANCE.md` renders the `ld-seed` row. Removing the key fails exactly the three capture tests. The protocol-frozen, `.mdp`-generator, DD-098 provenance and replica suites pass unchanged.

### Not verified

**The value a run actually drew.** `ld-seed` is recorded as `-1` ("randomized"), which is true and is what a reader needs, but the seed GROMACS replaced it with is only in `<stage>.log` and is not captured. Capturing it needs the stage-record call site in frozen `simulation_engine.py` (or a log parse at report time, which does not work for a run whose logs are not local); neither was done. Whether the divergence disappears with `ld-seed` pinned was not tested. Other documents may repeat the reproducibility claim; the passages above are the ones found by searching `docs/USAGE.md`, `mdp_generator.py` and `md_replicas.py` for "reproducib", "same seed" and "only stochastic", and nothing wider was searched.

## DD-348 — [IMPLEMENTED] The DD-151 campaign is evaluated by a comparator built to DD-157's description, with the decision rule's adjectives given numbers before any comparison is computed

**Date:** 2026-10-07
**Status:** **Proposed.** The specification and the comparator are committed here before the comparator has been run on any campaign run. The results, when they exist, go in an addendum below and in the evidence ledger; this section is not edited afterwards. Adopting or rejecting Protocol v2 is the owner's decision and is not made by this entry.

### Problem

The DD-151/DD-157 campaign finished on 2026-08-26: 39 new runs, which with 11 earlier v1 runs give five v1 and five v2 replicas on each of five systems. It has never been evaluated. DN-019 records that no v1-versus-v2 comparator exists, and the one outcome sentence that circulated ("only VAL-004 qualifies") had no data behind it and was withdrawn. A review of the project in October 2026 read the corpus file alone and concluded "single-replica MD everywhere", which is false, and which nobody could answer with a number.

Two things stood between the runs and a result.

DD-157 lists the tooling as "needed (new, in `validation/`)": a comparator that aggregates per-system, per-replica series. It was not built. The package's own `ligand_rmsd` capability is not DD-151's primary endpoint: it measures against production frame 0 rather than the crystal pose, includes hydrogens, and superposes on the whole backbone.

DD-157's decision rule is stated in adjectives: "equal-or-lower median", "materially lower cross-replica variance", "worse", "clearly improves". None has a number. A rule read for the first time with the results in view can be made to say either thing.

### Decision

Build the comparator DD-157 describes (`validation/dd151_comparator.py`) and fix the numbers now.

**What it reads.** Only what `dock2md md run` wrote into each run's workspace, so that every input is the package's own output: the PBC-corrected complex trajectory (`analysis/trajectory/whole.xtc`), the complex as prepared before any minimisation (`prep/system.gro`, which is the crystal pose), `analysis/interaction_occupancy.csv` and `analysis/thermodynamics.csv`. Which runs form each arm comes from the campaign's frozen manifest, which names no retry directory, so none is in either arm. The comparator refuses a run whose manifest names the other protocol.

**Primary endpoint.** For every production frame, superpose the frame on the reference by the C-alpha atoms of the pocket (residues with a heavy atom within 0.8 nm of a ligand heavy atom in the reference) and take the RMSD of the ligand's heavy atoms to their reference positions, with no fitting of the ligand. A run's value is the median over its frames. An arm's centre is the median of its five run values and its spread is their sample standard deviation.

- "Equal-or-lower median": v2's arm median exceeds v1's by no more than 0.02 nm.
- "Worse": v2's arm median exceeds v1's by more than 0.05 nm.
- "Materially lower cross-replica variance": SD(v2) / SD(v1) is 0.5 or less.
- A system *supports* the hypothesis when the first and third hold, is *worse* when the second holds, and otherwise the hypothesis is *not shown* for it.
- Across systems the hypothesis is supported when at least four of the five systems support it and none is worse.

**Secondary endpoint.** For the contact each system is known by (GLN102, HIS222, ASP27, the HIS94/96/119 triad, PHE295 and TYR337, with the interaction types the manifest gives), the occupancy fraction of each run and its standard deviation across the five runs of an arm. "Moves less" is SD(v2) below SD(v1). Two outcomes are named in advance because they are likely: *ceiling*, when both arms have an SD under 0.02 and there is nothing to reduce, and *not assessable*, when no run in either arm reports the contact at all.

**Mechanistic endpoint.** From each run's density and temperature series: the absolute difference between mean density over the first 100 ps of production and mean density from 500 ps on, and the absolute offset of mean temperature over the first 100 ps from 300 K. A system *clearly improves* when the v2-to-v1 ratio of arm-median density drift is 0.5 or less and v2's temperature offset is not larger. Across systems, four of five.

**Reading DD-157's rule.** Its adoption condition is met when the primary is supported across systems, or the mechanistic clearly improves across systems while no system's primary is worse. Its rejection branch applies to any system whose primary is worse.

**One inferential number, with its floor stated.** A one-sided exact sign test on "spread is lower under v2" across the five systems. With five systems its smallest possible p is 1/32 = 0.031, reached only if all five agree. It is reported and carries no claim beyond that.

**What is reported regardless.** Every run's value for every endpoint, the same primary computed with a whole-protein C-alpha superposition, and the runs that could not be scored with the reason. A reader who rejects these thresholds can apply their own.

### Why these numbers

They are judgement, and that is the point of writing them down first. 0.02 nm is about the scatter one expects in a median ligand RMSD between otherwise identical runs and far below anything structural. 0.05 nm is where a difference in pose starts to be visible. A halving of the spread is the smallest change that five-against-five could plausibly distinguish from nothing: an F test at that size needs a ratio of standard deviations near 0.4 to reach 0.05. Four of five follows the corpus's habit of not letting one system carry a claim.

### What is and is not pre-specified

The thresholds and the comparator were written after the runs finished and before any v1-versus-v2 comparison was computed. They are "specified before the comparison", not "pre-registered": nothing public pre-dates the runs except DD-151's and DD-157's adjectives.

Known when this was written: the campaign manifest's `known_contact` lines, which quote occupancies of the *earlier v1* runs (VAL-013's HIS222 at 29.7, 44.6, 78.2 and 97.0 percent; 100 percent for VAL-004 and VAL-010 in one archived run each). Not known: any ligand RMSD to the crystal pose for any campaign run, and any analysis output of any v2 run.

The comparator was developed against three runs that are not in the campaign (`VAL-003/run_output_v1`, `VAL-005/run_output`, `VAL-004/run_output_dd136`), which is how its handling of the ligand's renumbered residue was found. Their values were seen; none is a campaign value.

### Not verified

The ligand RMSD has no symmetry correction, so a flipped ring counts as displacement in both arms alike. All runs are 1.0 ns: the comparison is about how the two protocols start a short run, and says nothing about longer ones. VAL-013's NADP(H) cofactor is stripped in every run of both arms (DD-157's own caveat), and VAL-010's two chain gaps are bridged in every run of both arms (DN-019). The eleven earlier v1 runs include five with an unset seed, so the arms are not fully seed-paired; the paired subset is in the output for whoever wants it.

Tests: `tests/unit/test_dd348_dd151_comparator.py`, on invented numbers, pins each threshold and the three branches of DD-157's rule.

Related: DD-151, DD-157, DD-153, DN-019, DD-200, DN-030 (in review as part of #356: significance tests belong to the study, not the package).

### Status (2026-10-08): IMPLEMENTED

The comparator was built and run, which is what this entry decided. The v2 adoption decision is the owner's and has not been made; this entry never made it.

### Addendum (2026-10-07): the comparison was computed. On these thresholds DD-157's adoption condition is not met, and its rejection branch applies to one system

The specification above was pushed as `2712473` at 01:35 (+06) on 2026-10-07 and the comparator was run after that. All 50 runs were scored, 101 production frames each. Numbers are in `EV-BENCH-247` and in `experiments/dd151_v1_v2_evaluation.json`.

**One deviation, made after results were visible, and what it did not touch.** The first run scored 44 of 50. The comparator refused the six earlier v1 replicas of VAL-002 and VAL-013 because it looked for `run_manifest.json` and `prep/system.gro` inside each replica's directory, and a multi-replica run keeps both one level up, shared by its replicas. With two v1 runs scored in each of those systems, neither system was scored at all. The comparator now looks in the run and then in its parent (`shared_file`). No threshold, endpoint, selection or arm changed, and the 44 runs scored the first time have identical values in the second run, checked field by field. At the moment of the fix the v2 values of both systems and two v1 values of each were already on screen, so this is recorded as a deviation and not as part of the specification.

**Primary endpoint** (ligand heavy-atom RMSD to the crystal pose; arm median and SD over five runs, nm):

| System | v1 median | v2 median | v1 SD | v2 SD | SD ratio | Reading |
|---|---|---|---|---|---|---|
| VAL-002 | 0.061 | 0.063 | 0.005 | 0.005 | 0.95 | not shown |
| VAL-004 | 0.209 | 0.139 | 0.108 | 0.029 | 0.27 | supports |
| VAL-005 | 0.134 | 0.097 | 0.039 | 0.039 | 1.01 | not shown |
| VAL-010 | 0.206 | 0.143 | 0.068 | 0.043 | 0.63 | not shown |
| VAL-013 | 0.183 | 0.258 | 0.042 | 0.039 | 0.94 | worse |

One system supports the hypothesis, one is worse, three do not show it. The spread is lower under v2 in four of five systems, which a one-sided sign test puts at p = 0.19. In three systems v2's median is lower by 0.04 to 0.07 nm, and in the seed-paired runs of VAL-004, VAL-005 and VAL-010 v2 is lower in eleven of twelve pairs; in VAL-013 it is higher in all four pairs, by 0.07 to 0.11 nm. VAL-002's ligand does not move under either protocol.

**VAL-013's "worse" depends on the superposition.** With every C-alpha as the fitting set the difference is +0.046 nm, under the 0.05 nm line, and the system reads "not shown". The pocket fit was the specified one and stands; the sensitivity is stated because the reading turns on it. VAL-013 is also the system whose NADP(H) cofactor is stripped in every run of both arms, so its pocket is not the physiological one.

**Secondary endpoint.** Occupancy does not move less under v2. GLN102 in VAL-002: SD 0.015 under v1 and 0.130 under v2 (two v2 runs at 0.73 and 0.76 against 0.96 to 1.00 otherwise). PHE295 in VAL-010: 0.114 and 0.426 (one v2 run at 0.01). TYR337 in VAL-010: 0.284 and 0.211, the one contact that moves less, with v2's occupancy lower throughout (0.16 to 0.66 against 0.35 to 1.00). HIS222 in VAL-013: 0.379 and 0.391. ASP27 in VAL-004 is 1.00 in all ten runs (ceiling). The HIS94/96/119 triad of VAL-005 is reported by no run in either arm, so it is not assessable from the package's interaction output: those histidines coordinate the zinc, not the ligand.

A caution on VAL-010 that belongs beside its numbers: PHE295 and TYR337 were chosen as the "known contacts" from one archived v1 run in which both sat at 100 percent (DD-157). A contact picked from a v1 run favours v1 by construction.

**Mechanistic endpoint.** No system clearly improves. Density at the start of production is within 0.1 to 0.6 kg/m^3 of the run's settled density under both protocols, on a density near 1000, and mean temperature within 0.2 K of 300 K under both. The ratio of density drift is 1.79, 0.99, 2.96, 0.64 and 0.64. Both protocols enter production equilibrated by this measure, so the hypothesis DD-151 called the most likely to hold has nothing to act on.

**Reading against DD-157's rule.** The adoption condition is not met: the primary is supported in one system of five, the mechanistic in none. The rejection branch ("the restrained-equilibration hypothesis is not supported for this system class") applies to VAL-013 on the specified fit. Nothing here says v2 is harmful in general: it is at least as close to the crystal pose in four of five systems. It says the campaign does not show the benefit DD-151 hypothesised.

**What this does and does not settle.** It settles that the project has replicated MD, five runs per protocol on five systems, read together and reported with their spread. It does not settle the default: that is the owner's decision, and nothing about how v2 is offered changes here. It does not license any edit to the frozen protocol files.

**Not verified.** The thresholds are one analyst's, written the same day; the per-run table is there so they can be replaced. No symmetry correction on the RMSD. 1.0 ns runs.

**Checked independently.** The primary endpoint was recomputed for three runs with MDAnalysis's own `rms.RMSD` class (pocket C-alpha fit, ligand heavy atoms as the group selection) and agrees with the comparator to 1e-8 nm: `VAL-003/run_output_v1` (outside the campaign), and the two most extreme campaign values, VAL-013 v2 replica 02 (0.3415 nm) and VAL-004 v1 replica 03 (0.3556 nm).


## DD-349 — [IMPLEMENTED] Hand-picked residues are tested against interaction similarity on the Vina dataset; the arms, residue sets and tests are fixed before any of these rankings is computed

Status updated 2026-10-11: [PROPOSED] -> [IMPLEMENTED]. PR #359 (2026-10-07) ran the pre-committed specification (no deviation, per the addendum in this entry); results in the DD-349 addendum and benchmark/data/dd349/report_residue_arms.json. IMPLEMENTED here means executed as specified, not that a feature shipped.

**Status: PROPOSED, 2026-10-07. This section is the specification. It was committed and pushed before `run_residue_arms_on_vina.py` was run with `--run`. Results are added below it as an addendum.**

### The question

The owner raised it on 2026-10-07: every DEKOIS arm that uses interaction information ranks by `interaction_similarity`, similarity to the contact pattern of one reference ligand. A researcher who knows the target would instead type the residues that matter. Would that rank better, and how limited is the similarity metric?

What exists already:

- Experiment A, Experiment B and Validation D's D2 and D3 all use `interaction_similarity`. No arm on the Vina dataset uses named residues.
- DD-193's residue-level ablation used the reference ligand's own contact residues, not hand-picked ones.
- DD-198 (arm D4) used hand-curated sets, on GNINA CNNscore only, and was worse than CNNscore alone in 13 of 19 targets. Its sets came from UniProt `ACT_SITE`/`BINDING` annotation and enzymology literature. Read as a medicinal chemist would read them, several are not ligand-recognition sets: thrombin's is the catalytic triad (His57, Asp102, Ser195) without Asp189, Gly216 or Gly219; HIV-1 protease's is one residue (Asp25 of one chain); the kinase sets (erbb2, igf1r, itk, prkcq, rock-1, vegfr1) contain no hinge residue. So D4 did not test what the owner is asking about.

### Arms

All are re-ranks of each target's frozen Vina `screen_out/interactions.csv`. No docking is run.

- `baseline`: docking score alone. Experiment B's baseline ranking file, reused.
- `similarity`: 0.40 docking score + 0.60 `interaction_similarity` to the crystal ligand. Experiment B's production ranking file, reused.
- `residues_literature`: 0.40 docking score + 0.60 `important_residue_coverage` over `benchmark/validation_d/literature_hotspot_sites.json`, through `dock2md rank` with a YAML config.
- `residues_annotation`: the same over DD-198's `curated_sites_resolved.json`, unchanged.
- `cscs_literature`, `cscs_annotation`: 0.40 docking score + 0.60 curated-site contact score (DD-198's metric) over the same two sets. Descriptive only; no test attaches to them.

`important_residue_coverage` is used at the settings a shipped workflow template gives it: presence of any contact with the residue, geometry off. The 0.40/0.60 split is the one every earlier arm used and is not varied.

### The literature residue sets

Written on 2026-10-07 by the assistant, from general knowledge of each target family: hinge, catalytic lysine and DFG aspartate for the kinases; the specificity pocket for the proteases; the polar clamp for the nuclear receptors. Each key was checked against the campaign receptor file for the residue name at that chain and number. Sixteen targets have their own set. For bcl2, hmgr, pnp and pygl-out none was written and the annotation set is reused. The er-beta and gr sets are identical to the annotation sets.

These sets are an assistant's draft. The owner has not reviewed them, and a result that uses them says so. *Added 2026-10-07 after the result:* the file is kept as the record of this exploratory study and is not a confirmatory benchmark set. A confirmatory experiment needs independently justified, owner-reviewed sets and a specification frozen before the relevant benchmark outcomes are seen.

### Tests

The machinery is DD-197's, unchanged: BEDROC(alpha = 20) per target, one paired observation per target, exact two-sided Wilcoxon signed-rank, a within-target label permutation (10,000 draws, one-sided for improvement), the larger of the two p-values taken, and both tie policies reported. Four contrasts, Bonferroni-corrected to 0.0125 each:

1. `baseline` to `residues_literature` (seed 20261007)
2. `similarity` to `residues_literature` (seed 20261008)
3. `baseline` to `residues_annotation` (seed 20261009)
4. `similarity` to `residues_annotation` (seed 20261010)

Population: the 20 targets with an annotation set (jnk2 has none), less any target void under DD-232's reference-path check (p38-alpha), less any target failing the evaluator's existing gates (mdm2 is expected to fail the five-actives gate). A compound counts only if every arm scored it.

Reading rule, fixed now: "hand-picked residues rank better than similarity" is supported only if contrast 2 survives the corrected threshold under both tie policies. Anything else is reported as not shown. A residue arm that ties heavily (DD-193's finding for presence-only metrics over few residues) is reported with its tie fraction and both brackets, and is not rescued by choosing a bracket.

### Descriptive diagnostics, no tests

Per target: the reference fingerprint's composition by interaction type; which named residues the reference ligand does and does not contact; BEDROC of each raw column used alone (docking score, similarity, coverage); the rank correlation between similarity and coverage.

### What is already known, and what this cannot be

This is exploratory, not confirmatory. The D0 to D4 per-target results were published in `docs/validation/D0_D4_VALIDATION_SYNTHESIS.md` and were read before this was written. One row of Experiment B's thrombin production ranking was seen while checking column names; it names the reference ligand's contacts, which include Asp189, Gly216 and Gly219. Experiment B's report had not been opened when this was committed. The literature sets were written by the same assistant that had read those results. A positive result here would justify a properly specified test with owner-reviewed residue sets; it would not be a benchmark claim.


### DD-349 addendum: result (2026-10-07)

Run after the specification above was pushed (commit `fd0a987`), with `src/` identical to `origin/main` at `41f0d3c`. 19 targets entered every contrast: the 20 with an annotation set less `p38-alpha` (void under DD-232). `mdm2` passed the actives gate here, so the population is one larger than expected. No deviation from the specification.

**Named residues did not rank better than interaction similarity.** Median BEDROC over the 19 targets: docking score alone 0.151, similarity 0.254, literature residues 0.193, annotation residues 0.154.

| Contrast | Better / worse | Median change (95% interval) | Wilcoxon p | Permutation p | Survives 0.0125 |
|---|---|---|---|---|---|
| baseline to literature residues | 11 / 8 | +0.034 (-0.019 to 0.076) | 0.275 | 0.0055 | no |
| similarity to literature residues | 6 / 13 | -0.027 (-0.058 to 0.054) | 0.441 | 0.998 | no |
| baseline to annotation residues | 8 / 11 | -0.009 (-0.033 to 0.049) | 1.000 | 0.848 | no |
| similarity to annotation residues | 4 / 15 | -0.036 (-0.165 to -0.002) | 0.018 | 1.000 | no |

By the reading rule fixed above, "hand-picked residues rank better than similarity" is not shown, and the observed direction is the other way in 13 of 19 targets. The two tie policies agree to within 0.005 BEDROC on every arm and target, so ties do not explain this: once blended with docking score at 0.40, the residue arms have at most three compounds tied.

**Which residues are named matters, and that part of the owner's concern holds.** The literature sets beat the annotation sets on the targets where they differ most in kind: thrombin 0.380 against 0.114, igf1r 0.379 against 0.214, parp-1 0.447 against 0.154, hiv1pr 0.386 against 0.275, erbb2 0.134 against 0.054, vegfr1 0.225 against 0.117. They lose on prkcq (0.078 against 0.302). DD-198's negative result for curated sites therefore reflects its residue sets at least in part, and should not be read as a result about hand-picked residues in general.

**Literature residues beat similarity in six targets and lose clearly in others.** Better: hiv1pr (0.386 against 0.284), igf1r (0.379 against 0.199), parp-1 (0.447 against 0.319), pnp (0.396 against 0.267), thrombin (0.380 against 0.326), vegfr1 (0.225 against 0.118). Worse by a wide margin: cox2 (0.370 against 0.837), hmgr (0.085 against 0.459), pde5 (0.027 against 0.190), erbb2 (0.134 against 0.254). On thrombin neither recovers docking score alone (0.480).

**What the similarity term is, from the diagnostics.** It is the Jaccard overlap between a pose's (residue, interaction type) features and the crystal ligand's. The reference fingerprints hold 5 to 16 features, and in 16 of 19 targets half or more of them are hydrophobic contacts, each counted the same as a hydrogen bond or salt bridge. It takes 24 to 80 distinct values per target. Residue coverage over 1 to 12 residues takes 2 to 8 distinct values and cannot rank on its own (used alone, its BEDROC moves between 0.00 and 0.82 on bcl2 depending on how ties are broken); it only works blended with docking score. The two terms are weakly related: rank correlation between similarity and literature coverage is between -0.04 and 0.59, median 0.21.

**Limits.** Exploratory, as stated above. One assistant-drafted residue set per target, not reviewed by the owner. Presence-only coverage at the shipped default; the geometry-graded form was not run. Thirteen actives per target, so one or two compounds move a target's BEDROC visibly. Thrombin's similarity arm carries DD-350's merged keys; its named residues (Asp189, Gly216, Gly219) do not. The curated-site contact score arms were computed as planned and differ little from the coverage arms (medians 0.223 and 0.149); they are in the report and carry no test.

**Where the evidence is.** `benchmark/data/dd349/report_residue_arms.json`; rankings and logs in `~/dock2md-residue-arms-2026-10-07/`.

## DD-350 — [INVESTIGATED — resolved by DD-351] PLIP renumbers every insertion-coded residue to 0, so distinct residues share one interaction key; one benchmark target (thrombin) is affected

**Status: PROPOSED, 2026-10-07. A finding with its root cause. No code is changed and no dataset is regenerated.**

### What was observed

While reading Experiment B's thrombin ranking, the reference fingerprint listed a contact with `H:TRP0`. The thrombin receptor has no residue 0. It uses chymotrypsin numbering, with 23 insertion-coded residues (60A to 60I, 97A, 184A, 186A to 186D and others), and the contact is with Trp60D.

In the frozen Vina dataset (`thrombin/screen_out/interactions.csv`), 620 of 3,283 interaction rows (18.9 percent) carry `protein_resnum` 0, under six keys: `H:TRP` 323 rows, `H:TYR` 195, `H:ASP` 52, `H:GLU` 25, `H:LYS` 22, `H:PRO` 3. Five of those keys merge residues that are different residues in the structure:

- `H:TYR0` is Tyr60A and Tyr184A
- `H:ASP0` is Asp60E and Asp186A
- `H:LYS0` is Lys60F and Lys186D
- `H:GLU0` is Glu97A and Glu186B
- `H:PRO0` is Pro60B and Pro60C

The 60-loop and the 186-loop are on different sides of the pocket, so a contact with one is counted as the same feature as a contact with the other.

Of the 22 targets with a frozen Vina dataset, thrombin is the only one affected. `cox2` and `pde5` each have one insertion-coded residue and no row at residue 0; the other 19 have no insertion codes.

### Root cause

PLIP 3.0.0, not Open Babel and not this package's reconstruction. The reconstructed complex file that Dock2MD hands to PLIP keeps `TRP H 60D`. PLIP's own input-fixing step (`plip/structure/preparation.py`, `fix_pdbline`) reads columns 23 to 27 as the residue number, fails to convert `60D` to an integer, and writes `0` in its place. The file PLIP then analyses (`plipfixed.*.pdb`) reads `TRP H 0`. Checked directly: Open Babel 3.1.0 on the original receptor reports 60 for these residues and no residue numbered 0; PLIP run on one campaign complex produced the `plipfixed` file with the 0.

### What the ledger said, and why it is corrected here

`EV-LIMIT-001` and the docstring of `fingerprint.canonical_feature_key` describe this as a limitation of Open Babel's `GetNum()` that "could" cause residue-identity ambiguity for receptors with insertion codes. Both the cause and the size are different from that description: the number is lost in PLIP's line fixer, the result is 0 and not the bare residue number, and the collision is present in a benchmark dataset.

### Consequences

- **Interaction similarity on thrombin** compares features in which five keys are merged. Thrombin is the target where the production ranking loses most against docking score in Experiment B (BEDROC 0.480 to 0.326). Whether the merge contributes to that is not known; it was not tested.
- **A user cannot name an insertion-coded residue.** `important_residue_coverage` with `H:TRP60D` cannot match, because the data says `H:TRP0`.
- **MD analysis** uses the same PLIP path for per-frame interactions; a trajectory of a protein with insertion codes would show the same merged keys. Not checked here.
- Residues without insertion codes are unaffected, on every target.

### Not done, and why

The frozen thrombin dataset is not regenerated and no ranking is recomputed (CLAUDE.md §5: a frozen dataset is superseded, never overwritten). No fix is made. The options, for the owner:

1. Before calling PLIP, write the complex with insertion-coded residues renumbered to unused integers, and map PLIP's residue numbers back afterwards; carry the insertion code in the feature key.
2. Refuse, at read time, a receptor with insertion codes for any step that builds interaction fingerprints, with a message naming the residues.
3. Leave it and state the limit in the documentation with thrombin as the measured case.

Option 1 changes the feature keys of any receptor with insertion codes, so thrombin's benchmark numbers would need a superseding run.

### Disposition recorded 2026-10-07

A review relayed by the owner on 2026-10-07 recommends option 1, in a pull request of its own and not in the one that records this finding: write the receptor with collision-free, PLIP-safe residue numbers, run PLIP, and restore the original residue number and insertion code in the feature identity; then rerun the thrombin benchmark as a superseding dataset. Its reasons: an insertion code is a legitimate structural identifier, collapsing it to residue 0 is a correctness problem for interaction fingerprints, and documenting the limit would leave the representation ambiguous. Refusing such receptors is the fallback only if preserving identity proves disproportionately costly. This is recorded as the recommended direction. It is not implemented, and the status above is unchanged until the owner confirms it as the decision.

Until then this entry stands as a limitation and a finding:

- **No causal claim.** Nothing here shows that the merged keys cause thrombin's loss in Experiment B, or any other benchmark number.
- **Experiment B is not rerun.** EV-BENCH-249 is preserved as executed. It is a valid frozen result with a narrow claim, and one of its 20 targets (thrombin) was computed from fingerprints with this defect. It is not a benchmark unaffected by it. Rerunning it before the fix is decided, implemented and superseded properly would turn a frozen result into a moving one.
- **DD-349 is hypothesis-generating only**, and its thrombin similarity arm carries the same defect.

**Resolved 2026-10-07 by DD-351**, which implements option 1 and reports what changed in the thrombin data. The text above is left as written when no fix existed.

**Related:** EV-LIMIT-001, DD-349, DD-221.

## DD-351 — [IMPLEMENTED] Insertion-coded residues keep their identity through PLIP: PLIP reads a copy with collision-free residue numbers, and the real number and insertion code are restored in every record and feature key

**Status: IMPLEMENTED, 2026-10-07.** Option 1 of DD-350, taken on the owner's instruction of 2026-10-07 to proceed with the recommended direction. The frozen thrombin dataset is untouched; a superseding dataset stands beside it.

### What changed

1. **PLIP's input** (`plip_runner.plip_safe_residue_numbers`, called from `PLIPRunner.analyze`). When the complex file has an insertion code, PLIP is given a copy in which each insertion-coded residue carries an integer no other residue of its chain uses (above the chain's highest number, or below its lowest when the four-column field has no room above) and a blank insertion code. Only the residue-number columns differ from the original: atom serials, names and coordinates are the same, so DD-274's atom-id contract is unaffected. A file with no insertion code is passed to PLIP itself, as before. When a chain has no unused numbers left, the analysis is refused with a message; PLIP is not allowed to merge the residues.
2. **The way back** (`normalize_interactions`). The map from substitute number to real number travels on PLIP's own interaction objects, so it survives the site filtering callers do. Each record gets its real residue number back.
3. **The residue number may carry the insertion code.** `protein_resnum` is an integer for an ordinary residue and the text `60D` for an insertion-coded one. That gives the feature key `H:TRP60D:hydrophobic` and the `interactions.csv` value `60D`. The key parsers (`parse_feature_key`, `parse_residue_key`), the dataset reader, the residue resolver for YAML (`important_residue_coverage`, eligibility, key contacts) and the curated-profile parser all accept it, so a user can name `H:TRP60D`. Every key that existed before parses the same way; a new optional trailing letter is the only addition to the grammar.

### What it does to real data: thrombin, re-screened

The DEKOIS thrombin poses were re-screened with the campaign's own command from this branch (`d4b81d9`) into `thrombin/screen_out_dd351/`, beside the frozen `thrombin/screen_out/`. An unfixed re-run from `origin/main` (`4ed204f`) was made as a control, so that the difference reported is the fix and not two months of other changes.

The defect was not only in the labels. PLIP's analysis itself was wrong where residues had been merged:

- **Rows at residue 0:** 620 of 3,283 in the frozen table, 0 of 3,266 in the superseding one. 553 rows are the same contact with its real residue restored (Trp60D 320, Tyr60A 194, Glu97A 25, Lys60F 11, Pro60C 3).
- **52 salt bridges to "ASP 0" do not exist.** They are in the frozen table and in the control, and gone after the fix, with no salt bridge to Asp60E or Asp186A in their place: PLIP had built one charged group out of two aspartates far apart. Salt bridges in the table fall from 118 to 68.
- **Real contacts PLIP had suppressed appear:** 19 hydrophobic contacts with Tyr60A, 12 with Trp60D, 8 rows with Arg221A (6 hydrogen bonds, 2 salt bridges), 6 with Lys60F. PLIP keeps one contact per ligand atom and residue number, and with the residues merged at 0 one real contact displaced another.
- **The crystal ligand's reference fingerprint** gains a Tyr60A contact (10 features become 11, with `H:TRP0` now `H:TRP60D`).

### What it does to the benchmark number, and what it does not show

Thrombin, BEDROC (alpha = 20), Experiment B's two frozen configurations:

| Dataset | Docking score alone | Production ranking |
|---|---|---|
| frozen (as in EV-BENCH-249) | 0.480 | 0.326 |
| control, unfixed, current source | 0.480 | 0.325 |
| superseding, fixed | 0.480 | 0.335 |

**The defect does not explain thrombin's loss.** The production ranking is still far below docking score alone on this target after the fix. The question DD-350 left open is answered: no.

**EV-BENCH-249 is not changed.** Experiment B stays recorded as executed. With thrombin's superseding value its 20 per-target changes would be the same in sign for every target, so the count (15 better, 5 worse) stands; the pooled statistics were not recomputed and are not replaced. A recomputation of Experiment B on a dataset in which thrombin is superseded is a separate, labelled act for the owner to ask for.

### How this may be stated

Recorded 2026-10-07 from a review relayed by the owner. Defensible: *the insertion-code defect was corrected, and a superseding thrombin rerun showed that correcting it did not materially alter the qualitative Experiment B conclusion for thrombin.* Not defensible: that the defect had no effect. It changed thrombin's interaction records substantially (620 mislabelled rows, 52 salt bridges that do not exist, about 45 suppressed contacts); it did not explain the ranking disadvantage observed for this target. EV-BENCH-249 remains the frozen Experiment B result, unchanged. EV-BENCH-251 records a superseding thrombin dataset and does not replace any Experiment B number.

DD-351 does not qualify the MD path. The MD-trajectory consequence and VAL-011's historical evidence are unchecked, as listed under "Not done", and nothing here should be read as having examined them. `autobox_residues` is a separate question with its own entry (DD-352).

### Checks

- **Independence of the substitute numbers.** Twenty real thrombin complexes were analysed twice, with substitutes placed above the chain and below it. Eighteen gave identical records. The two that differed did so in one hydrogen bond between residues without insertion codes, and repeating the identical run reproduced the same kind of difference: this is PLIP's own run-to-run variation, already recorded as `EV-LIMIT-024`, and it is about 3 rows in 3,270 here.
- **The fix is what removes residue 0.** With `plip_safe_residue_numbers` switched off, the fixture's Trp60D contact comes back as `TRP 0` and the new test fails.
- **Upstream behaviour is pinned.** One test asserts that PLIP's own parser still writes residue 0 for the fixture. When a PLIP release reads insertion codes, that test fails and the copy can be removed.
- `tests/unit/test_dd351_plip_insertion_codes.py` (26 tests) and a real 970-atom thrombin pocket fixture. The whole `not slow` suite passes on this branch's source: 5,988 passed, 28 skipped. Running it exposed one defect in the first version of this change (the copy was written into a directory that did not exist yet), found through VAL-011, a thrombin structure in the validation corpus.

### Not done

- **`docking.box.autobox_residues`** still selects by residue number alone, so naming residue 60 takes 60A to 60I with it. It builds a box and no fingerprint; it is documented in `docs/USAGE.md` and left as it is.
- **MD trajectories.** A GROMACS topology has no insertion codes, so per-frame analysis never met this defect in that form. Whether residues that shared a number in the input PDB stay distinguishable through `pdb2gmx` was not examined.
- **VAL-011** (thrombin, 1OYT) goes through the fixed path in the test suite. Whether any recorded evidence for it used residue-0 keys was not examined.
- **Other PLIP-based records already in the ledger** for receptors with insertion codes were not searched for.
- **`LINK` records** are renumbered in the copy; `SSBOND` records are not.

**Related:** DD-350, DD-274, DD-349, EV-LIMIT-001, EV-LIMIT-024, EV-BENCH-249, EV-BENCH-251.

### Addendum (2026-10-08): thrombin's GNINA table and Validation D

DD-351 was applied to thrombin's Vina table only (EV-BENCH-251). The GNINA table that feeds D1, D3 and D4 kept 599 of 3,188 rows at residue 0. A survey of all 21 DEKOIS receptors and the corpus found thrombin the only affected Validation D target (cox2 and pde5 have one insertion-coded residue each, 16 Å from the reference ligand, and no rows at residue 0; of the corpus only VAL-011, also thrombin, has insertion codes). Thrombin's GNINA table was re-screened into a new directory and thrombin re-ranked against a same-tree control: D2 moves by +0.034 and D3 by −0.010 in BEDROC, D0 and D1 do not move (EV-BENCH-254). This is a labelled recomputation; the frozen directories and the pooled statistics are unchanged. The thrombin values read from the published report do not reproduce under the current tree even on the frozen tables, which is unexplained and listed under "Not shown" in EV-BENCH-254.

## DD-352 — [IMPLEMENTED] `docking.box.autobox_residues` cannot name an insertion-coded residue, and a bare number selects every residue that shares it. Fixed: number and insertion code are matched together

**Status: IMPLEMENTED, 2026-10-08 (option 1). Recorded 2026-10-07 as a finding with a measurement; fixed in the same PR series before the 0.3.0 release.** Kept apart from DD-351 on purpose: that entry concerns interaction fingerprints, this one the docking box.

### What was measured

`reference_box.compute_residue_autobox` on the DEKOIS thrombin receptor, whose chain H has ten residues numbered 60: Leu60 and the insertion-coded Tyr60A, Pro60B, Pro60C, Trp60D, Asp60E, Lys60F, Asn60G, Phe60H and Thr60I.

| Selector | What happens |
|---|---|
| `H:60` | Accepted. The box encloses all ten residues (91 heavy atoms, 12.6 by 16.3 by 16.8 A before padding). Nothing says so. |
| `H:LEU60` | Refused: "residue name does not match the receptor ... (found TYR); (found PRO); ...". The correct name of residue 60 cannot be used. |
| `H:TRP60D` | Refused as malformed. |
| `H:TRP60` | Refused by the name check. |

### Root cause

`_parse_residue_token` reads the number as the trailing digits of the token, so a trailing insertion-code letter is not a number. `compute_residue_autobox` matches receptor atoms on chain and columns 23 to 26 alone and never reads column 27, so every residue sharing the number matches; the name check then compares the one expected name against all of them.

### Consequences

- A box asked for by number on such a receptor is larger than the residue named, silently. On thrombin the 60-loop is a wall of the active site, so the box is misplaced as well as enlarged.
- No insertion-coded residue can be selected at all, and neither can the plain residue that shares its number, when a name is given.
- Receptors without insertion codes are unaffected.

### Options, for the owner

1. Accept `CHAIN:RESNAMENUM` and `CHAIN:NUM` with a trailing insertion-code letter, match on the number and the insertion code together, and treat a bare number as the residue with a blank insertion code only. This is the same spelling DD-351 gives feature keys (`H:TRP60D`).
2. Keep the grammar and refuse a bare number that matches more than one residue, naming them.
3. Leave it and keep the sentence in `docs/USAGE.md`.

Option 1 changes which atoms `H:60` selects on a receptor with insertion codes, so any box recorded for such a receptor from a bare number would differ afterwards.

### Not checked

Whether any recorded run used `autobox_residues` on a receptor with insertion codes. The other box modes (`autobox_ligand`, `autobox_receptor`, explicit centre and size) do not select by residue and were not examined.

### Resolution (2026-10-08)

Option 1 was taken. `_parse_residue_token` now returns `(chain, resname, resnum, insertion_code)` and `compute_residue_autobox` matches receptor atoms on chain, number and column 27 together, so `H:60` is the residue with a blank code only (Leu60 on thrombin), `H:TRP60D` and `H:60D` name residue 60 with code D, and the name check compares against that one residue. A selector naming an absent code (`H:60Z`) is reported as not found. Box provenance records the spelling including the code. Receptors without insertion codes behave exactly as before. The YAML and CLI resolver in `workflow_config/residues.py` sits in front of this function and also had to accept a number followed by a code (`H:60D`); a pre-merge review found it refused that spelling, and a test now goes through it. Residue names that begin with a digit (`1PE`) still parse.

**Behaviour change, deliberate:** a bare number on a receptor that carries insertion codes now selects fewer atoms than it did. The previous result was a box around every residue sharing the number, which no user could have intended.

**Not checked, now answered:** no recorded run, experiment, benchmark or validation system uses `autobox_residues` (searched `experiments/`, `benchmarks/`, `validation/`; the only hits are the commented template line in `workflow_advanced.yaml` and the Colab notebook), so no recorded box changes.

**Tests:** `tests/unit/test_autobox_residues.py` (`test_dd352_*`) cover the parser, the blank-code-only rule, selecting a coded residue by name, a name mismatch against a coded residue, and an absent code. The pre-existing parser tests were updated for the four-element return.

**Related:** DD-128, DD-350, DD-351.

## DD-353 — [IMPLEMENTED] A chain-qualified residue that does not exist in the receptor is refused at config load, and the fingerprint filters warn; the metric built on it no longer silently never matches

**Status: IMPLEMENTED, 2026-10-08 (option 1). Found while validating residue selection after DD-351 and DD-352 (EV-BENCH-252); fixed on branch `fix/dd353-chain-qualified-residue-check`, evidence EV-BENCH-253.**

### What was measured

On the superseding thrombin dataset, through the CLI, from `origin/main` at `41081bd`. Thrombin's residue 60 is a leucine; Trp60D and Tyr60A are separate residues.

| Where | Selector | What happens |
|---|---|---|
| `ranking` `important_residue_coverage` | `H:TRP60`, `H:TYR60D`, `H:ASP999` | Accepted. Coverage is 0 for all 401 compounds. No message. |
| the same | `TRP60`, `ASP999` (no chain) | Refused at config load: "matches no residue in the receptor". |
| `dock2md fingerprint --residues` | `H:TRP60` | Accepted. All 401 fingerprints come out empty. |
| `dock2md fingerprint --require-features` | `H:TRP60:hydrophobic` | Accepted. |
| `docking.box.autobox_residues` | `H:TRP60`, `H:TYR60D` | Refused: "residue name does not match the receptor ... (found LEU)". |
| `flexible_docking.residues` | `H:TRP60` | Not run end to end. The token is reduced to `H:60` before Meeko is called, and Meeko given `H:60` makes Leu60 flexible. |

### Root cause

`workflow_config.residues._resolve_residue_key` checks a residue against the receptor only to find its chain. A token that already carries a chain passes through unchanged, so its name and number are never compared with the receptor, although the receptor index is in hand at that point. The fingerprint filters have no receptor and compare against nothing. The docking box is the one consumer that does compare the name, in its own code.

### Why it matters

A hand-typed residue list is the input DD-349 and the owner's question of 2026-10-07 are about. One mistyped number or name in a chain-qualified residue produces a metric that is zero for every compound, which ranks nothing and looks like a result. The chainless spelling of the same mistake is refused, so the stricter-looking form is the unguarded one. And the same mistake is refused by the docking box and accepted by the ranking of the same run.

### Options, for the owner

1. At config load, when a receptor is given, check a chain-qualified residue against it and refuse one that is absent, naming what the receptor has at that chain and number. For `dock2md fingerprint`, which has no receptor, refuse or warn when a named residue appears in no row of the dataset.
2. Warn in those cases and continue.
3. Leave it.

Under option 1 a configuration that names a residue absent from its receptor stops loading. Such a configuration is already not doing what it says.

**Related:** DD-050, DD-349, DD-351, DD-352, EV-BENCH-252.

### Implementation (2026-10-08)

Option 1, as recommended. `_resolve_residue_key` (`workflow_config/residues.py`) now checks a chain-qualified token against the receptor index whenever one was given, and raises `WorkflowConfigError` naming what the receptor has at that chain and number ("chain H residue 60 is LEU", "chain H has no residue 999", "the receptor has no chain Z"). Every consumer of that function is covered by the one change: eligibility, `binding_requirements`/`complex_requirements`, `key_contacts`/`important_residues`, `binding_site`, `flexible_docking.residues`, the named form of `autobox_residues`, standalone `rank` and the analysis config. An empty index means no receptor was given, and the token passes as before.

`dock2md fingerprint` has no receptor and cannot refuse: a mistyped `--residues`/`--exclude-residues`/`--require-features` residue is indistinguishable from a real residue no compound contacts. It now logs one warning per residue that appears in no interaction row, and still writes its output. This is a warning on purpose; refusing would block valid runs.

Five existing tests relied on the old behaviour and were changed. Three built a stub receptor that lacked the residues their config named (`test_committed_example_workflow_parses`, `..._still_parses_without_meta`, `test_flexible_docking_duplicate_exact_residue_rejected`); the stub now has them. `test_existing_docking_ranking_with_requirements` used the non-existent `Z:ZZZ999` as an unsatisfiable requirement; it now uses the real `A:ALA6`, which the ligand does not hydrogen-bond, and still ends ineligible. `test_nonexistent_residue_refused_before_docking` (four cases) expected the box computation to be the first refusal; the refusal now comes at config load, exit 2.

The first version of this fix missed the form the shipped templates use. `workflow_config/loader.py` read the receptor index only when `ranking` named residues at its top level, so residues nested in a metric (`metrics.important_residue_coverage.residues`) reached the resolver with an empty index and the check was skipped, the same silent zero as before. A review of the diff found it. The loader now uses `rank_engine._ranking_names_residues`, which `dock2md rank` already used for this. The same change fixes an older false refusal: a valid chainless `GLU166` in the nested form used to be rejected with "matches no residue in the receptor". Both are pinned in the test file.

Three slow-tier tests in `tests/integration/test_workflow_pipeline.py` also used the non-existent `Z:LYS999` as an unsatisfiable residue and failed on main after this change; they were not caught because the PR ran the fast tier only. The slow sweep of 2026-10-09 found them; they now use the real `A:ALA6`, which the ligands do not engage.

Not done: the missing DD-352 warning when a bare `H:60` leaves 60A to 60I out of the box; `rank` run without `--receptor` (no index, no check). Tests: `tests/unit/test_dd353_chain_qualified_residue_check.py`.

## DD-354 — [ACCEPTED] Dock2MD stays MIT-licensed; PLIP and Open Babel (GPL-2.0-only) remain separately installed dependencies, and Dock2MD itself never distributes them

**Status: ACCEPTED, 2026-10-08.** The maintainer delegated the position to the assistant on 2026-10-08 ("you decide these, you know better on licence policy") after `THIRD_PARTY_LICENSES.md` (merged in #362) laid out the facts. **This is a project policy resting on a technical reading of the licence texts. It is not legal advice and has not been reviewed by a lawyer or a licensing office.**

### Decision

1. The licence stays **MIT**. No relicensing to GPL.
2. PLIP (3.0.0) and Open Babel (3.1.1) stay **separately installed, conda-only dependencies**. Dock2MD's repository, its source release and any PyPI upload contain none of their code, and no pip extra lists them (DD-245).
3. The imports stay as they are: PLIP is imported in process, lazily, in `plip_runner.py`. **No change to a subprocess call to PLIP's command-line program is made**, because it would be a package change that needs its own evidence that results are unchanged (PLIP already shows run-to-run variation, `EV-LIMIT-024`), and it would not by itself settle the question the licence turns on.
4. **Dock2MD never distributes a bundle that contains it together with PLIP or Open Babel**: no container image, conda-pack archive, virtual-machine image or environment tarball is attached to a release, a DOI deposit (Zenodo) or a paper's supplement. Environment YAML files, which list names and versions and no binaries, may be. The Colab notebook installs PLIP from conda-forge into the user's own runtime at run time and ships none of it.
5. The disclosure in `THIRD_PARTY_LICENSES.md` and the README licence paragraph stand as the user-facing statement. The document must describe PLIP as **required at runtime by every install profile but absent from pip metadata** (DD-245), not as optional.

### Why

- Publishing MIT source that imports a GPL library, with the library installed by the user, is common practice. The Free Software Foundation's own reading is that a program which loads a GPL library into its process forms a combined work with it, and that the GPL's duties attach when that combined work is **distributed**; MIT code is GPL-compatible, so the combination can be distributed under the GPL. Dock2MD distributes neither PLIP nor a bundle containing it, so the duty has no occasion to arise. Whether a lazy import counts as that combination is argued both ways and untested in court; this decision does not rely on the answer.
- Relicensing to GPL would bind every downstream user and every dependent tool to a copyleft licence in order to resolve a question that does not arise while nothing is bundled. A relicence would also have to choose a GPL version, and `THIRD_PARTY_LICENSES.md` records why that choice is not free (PLIP is GPL-2.0-only).
- The alternative of a subprocess call is weaker coupling but is not a clean answer either: the FSF treats sufficiently intimate communication as a combined work too, and it costs a code change on the interaction path the benchmark results rest on.

### What would change this

Any of: a request to distribute a prebuilt environment, container or archive containing both; a publisher or repository whose terms require the supplement to be self-contained; a conda-forge feedstock or other package that bundles PLIP; or an opinion from a licensing office that the in-process import alone obliges GPL. Any of these reopens the decision, and the options are then to relicense or to move PLIP behind a process boundary.

### Not checked

The licence of the CHARMM36 files the CHARMM routes download, the wwPDB CCD terms, and whether Google's Colab base image adds terms (all listed in `THIRD_PARTY_LICENSES.md`). No legal review. Whether a DOI minted by a GitHub release (source archive only) raises any issue was not looked up.

**Related:** DD-245, `THIRD_PARTY_LICENSES.md` (added by #313, merged 2026-10-07, edited in #362).

---

## DD-355 — [RECORDED] Validation D's published numbers count the co-crystal reference ligand as an active on every target, because the rankings were made by a source tree that did not mark the reference; provenance resolved, pooled statistics not recomputed, the reading is the owner's decision

**Date:** 2026-10-10. **Status: RECORDED — finding. Decision taken 2026-10-11 (see the last section); the follow-up work it lists is not done. No code changed, no frozen file edited.** Evidence: `EV-BENCH-257`.

### Finding

`EV-BENCH-254` left unexplained why the published thrombin BEDROC values (D0–D3 0.535 / 0.560 / 0.328 / 0.348, 389 evaluable, 12 actives) do not reproduce under the current tree (0.5385 / 0.5939 / 0.2516 / 0.2803, 388 and 11). The cause is the reference compound. Every DEKOIS target's library contains the redocked co-crystal ligand `REFLIG`, and every `labels.csv` labels it active (`REFLIG,1`). `evaluate_enrichment.evaluable_set` removes the reference only when `read_ranking_csv` finds a row with `is_reference_compound = true`. That column was added by #29 (`ca69592`, 2026-08-19, DD-183). `run_validation_d.py` ranks with `PYTHONPATH=REPO_ROOT/src`, and `REPO_ROOT` is hard-coded to the canonical checkout, which at the time of the run (2026-08-26) was on branch `docs/validation-framework`. That branch forked from `main` at `373577e` (2026-08-12) and does not contain #29: its `ranking.py` writes no `is_reference_compound` and no `dscore` column, matching the archived CSV header exactly. So no reference was identified, and `REFLIG` stayed in the population as an active, in every arm of every target. The D4 analysis (`run_d4_analysis.py`) takes the reference from the same column and D4's configuration declares none, so D4 also keeps it (EV-BENCH-256 found the D4 half; it did not explain D0, D2 and D3).

This contradicts the evaluator's own design (`evaluable_set`'s docstring: "the reference defines the fingerprint and is excluded from the enrichment population") and `BENCHMARK_EVALUATION_SPEC.md` §3.0 point 2. DD-197, which governs Validation D and still carries a stale `[PROPOSED]` header, says nothing about the reference either way, and DD-232's deviation concerns §3.0 point 3 (the rank-1 self-check) in Experiment B, not this. Nothing in the record shows the inclusion was chosen.

### What is established, and how

- **Byte-for-byte reproduction** of all four archived thrombin rankings (`D0_D4_validation_archive/rankings/thrombin_D{0..3}_final_ranking.csv`, checksums matching the archive manifest) by `dock2md rank` from the `5477d3d` tree of that branch (ranking code identical to `8f76bb8`, the DD-197 commit) on the frozen tables.
- **The current evaluator reproduces every published D0–D3 value** from the archived rankings as they are, and the same-tree control values when `REFLIG` is excluded; the control's own rankings give the published values when it is kept. The two sets of rankings order compounds identically; only the reference marking differs. Fresh same-tree controls on cox2 and pde5 behave the same way.
- **All 20 included targets carry `REFLIG` in their published population** (n_evaluable one higher, n_actives one higher than with it excluded). Per-target BEDROC moves by up to about 0.1 in either direction when it is removed (largest: alr2 D1 0.098 → 0.001, gr D0 0.102 → 0.004).

### What is not established

Whether any pooled statistic (D2−D0, D3−D1, D4−D1, the permutation tests, Bonferroni verdicts) changes. The pooled 21-target statistics were deliberately **not** recomputed.

### Decision needed (owner)

(a) Keep the published analysis as the record, disclose the inclusion as a deviation from §3.0, and report a reference-excluded analysis beside it, labelled as such (DD-232's pattern); (b) treat the published analysis as superseded by a reference-excluded recomputation; (c) rule that including the redocked co-crystal ligand as an active was acceptable for Validation D, and say so in the methods. Until decided, every D0–D4 number in the manuscript carries the caveat (manuscript repository, 2026-10-10). Separately, `run_validation_d.py` hard-codes `REPO_ROOT` to the canonical checkout, so the source tree it measures is whatever that checkout has checked out; that is how a branch without #29 produced published numbers. Making the orchestrator take its source tree explicitly and record its commit is a small Lane 2 change, not done here.

**Addendum, 2026-10-11 (EV-BENCH-258).** A labelled sensitivity analysis of the pooled statistics with `REFLIG` excluded on all 20 included targets now exists (current main engine, frozen tables; and a second variant with the DD-351 thrombin table), and D4 with the reference forced out of the evaluation. D3 minus D1 stays null and D4 minus D1 stays non-significant after Bonferroni; D2 minus D0 falls from Wilcoxon p 0.0023 to 0.0266 on the frozen tables (above the Bonferroni alpha 0.025) and to 0.0240 with the DD-351 thrombin table (below it). This is evidence for the owner's decision, not a decision: the status stays as above, awaiting owner decision, and no published number was changed.

**Related:** DD-183, DD-190, DD-197, DD-198, DD-232, `EV-BENCH-254`, `EV-BENCH-256` (#372), `EV-BENCH-257`, `EV-BENCH-258`, `BENCHMARK_EVALUATION_SPEC.md` §3.0.

### Decision (2026-10-11, taken on the owner's delegation; reversible)

The reference-excluded analysis is the primary Validation D analysis. The published run (reference counted as an active) is reported as a labelled supplementary analysis, not as the result.

Reasons. (1) The method the project stated before the run excludes the reference: the validation spec section 3.0 (commit 03f8a41, 2026-08-20, six days before the run), the evaluator's docstring and the manuscript's methods all say so; the as-executed run departed from that method through a tooling accident, and the reference-excluded result is the less favourable one. (2) The reference is the similarity query of D2 and D3, so counting it as an active scores a compound against itself. (3) The reference is not a prospective test compound.

Primary: variant A of EV-BENCH-258 (reference excluded, frozen tables). Variant B (with thrombin's PLIP-corrected tables, DD-351) and the as-executed run are reported beside it. The D2 minus D0 claim is worded as a point estimate with its interval and both p-values, not as "survives Bonferroni": the Wilcoxon p is 0.027 on the frozen tables and 0.024 with the corrected thrombin table, either side of 0.025 by one rank-sum unit. The spec's word "pre-registered" is wrong for a private repository; "pre-specified" is used.

Other validations (audit of 2026-10-11): Experiment A, Experiment B and Validation B exclude the reference by name; Validations A, F, G and UOX have no active/decoy population. Still affected: D4 (`run_d4_analysis.py` takes the reference only from rankings that never mark one, so it cannot exclude it on main today) and the D2 minus D1 descriptive pass.

Open follow-up, in order: regenerate the Validation D tables and the manuscript's results from variant A; make `run_validation_d.py`, `run_d4_analysis.py` and `run_d2_d1_descriptive.py` pass the reference explicitly and refuse when it is labelled active but not resolved, and record the source-tree commit with each run; recompute D2 minus D1 and the EF/AUC secondaries with the reference excluded; a 2D-similarity-to-REFLIG baseline arm (D2 uses a known active's binding mode and D0 does not); commit the Validation B evaluator scripts, which live outside the repository.
**Related:** DD-183, DD-190, DD-197, DD-198, DD-232, `EV-BENCH-254`, `EV-BENCH-256` (#372), `EV-BENCH-257`, `BENCHMARK_EVALUATION_SPEC.md` §3.0.

## DD-356 — [IMPLEMENTED] A production shorter than two trajectory intervals is refused when the config is read, and a production trajectory with fewer than two frames is refused at analysis

**Status: IMPLEMENTED, 2026-10-11. Implements the fix DN-036 recommends; branch `fix/md-frame-guard`, evidence EV-BENCH-260.**

### Problem

DN-036 measured two outcomes of a production shorter than two trajectory intervals. On OpenMM a production shorter than one interval leaves a 0-byte `production.dcd`, because `DCDReporter` reports at every full interval and never at step 0. Every stage is marked `completed`, analysis then fails with MDAnalysis's "Reading DCD header failed: premature EOF", which names neither setting, and `resume: true` repeats the same failure because the production is not rerun. A production of one interval gives a one-frame trajectory (on GROMACS, a production shorter than one interval gives a one-frame `.xtc` holding only the starting structure). With `pca`, `covariance` and `dccm` left out of the analysis list, that run finished with exit 0, RMSF 0.0 nm for every residue and no warning: success without a usable trajectory. Nothing refused the configuration: the loader checked the key names only, and `md quick --time` set the production length while leaving the 10 ps interval in place, so `--time 0.005` reached the zero-frame case.

### Decision

**Refuse at config read, on both engines.** `md_workflow_config.refuse_short_production` refuses a protocol whose production leaves fewer than `MIN_PRODUCTION_FRAMES = 2` frames after t = 0. It is called by `load_md_workflow_config` after the protocol's types are checked, so `md run`, `md prepare`, `md batch`, `validate-config` and the Colab notebook (which writes a YAML and runs `md run`) all reach it, and by `md_quick_config.build_quick_md_config`, which builds `MDWorkflowConfig` without the loader. The error names `protocol.production_length_ns` (or `--time` on the quick path) and `protocol.trajectory_interval_ps`, the frame count, and the minimal fix: the shortest production that works at the declared interval, and the longest interval that works at the declared production (on the quick path, which cannot set the interval, only the production). Refused, not warned, because the wrong result survives otherwise.

**The count is the backends' own arithmetic.** `nsteps = max(1, round(production_ps / dt))` and `interval = max(1, round(trajectory_interval_ps / dt))`, as `openmm_backend.py` and `mdp_generator.py` compute them, with `ExecutionPolicy`'s defaults (2 fs, 10 ns, 10 ps) when a key is omitted; a test pins those defaults to `ExecutionPolicy._stage_settings`. OpenMM writes `nsteps // interval` frames. GROMACS writes one more, at step 0, which is the production's starting structure and not production dynamics, so the count after t = 0 is the same `nsteps // interval` on both engines and one rule serves both. Both were measured on toy systems (OpenMM 8.5.2 `DCDReporter`, GROMACS 2026.3 `nstxout-compressed`; EV-BENCH-260). Protocol v2's `production_v2` uses the same two keys and the same arithmetic, so the rule covers it unchanged.

**Two is the threshold** because it is the minimum the fluctuation analyses need: RMSF over one frame is exactly zero, and PCA, residue covariance and DCCM have no covariance to compute. Whether to warn at some larger count is a separate choice for the owner, not a measured threshold, and is not made here.

**Refuse at analysis as well.** `trajectory_preparation.require_analysable_frames` counts the frames of the production trajectory with MDAnalysis's low-level `DCDFile`/`XTCFile` readers (nothing is written beside the simulation output) and raises `AnalysisError` below `MIN_ANALYSIS_FRAMES = 2`, naming both settings and saying that a fresh workspace is needed because resume reuses the completed production. `prepare_openmm_trajectory` calls it on `production.dcd` (a 0-byte file counts as 0 frames, so the MDAnalysis header error no longer reaches the user); `prepare_trajectory` calls it on `production.xtc` or `production_v2.xtc` before any `trjconv` pass. This covers what the config gate cannot: a workspace from before this change, and a configuration built outside the loader. Here the threshold is two frames in the file, the arithmetic floor, so a GROMACS trajectory of one interval (the start frame and one more) passes this guard although the config gate would have refused its configuration.

**The analyzers refuse one frame too.** `RMSFAnalyzer` and the shared alignment step of `PCAAnalyzer`, `ResidueCovarianceAnalyzer` and `DCCMAnalyzer` raise `AnalysisError` ("needs at least 2 frames") on a one-frame trajectory instead of returning zeros (RMSF), a zero or NaN matrix (covariance, DCCM) or MDAnalysis's own `ValueError` (PCA). This covers callers that never pass through the trajectory preparation.

No frozen file changed: `openmm_backend.py`, `mdp_generator.py`, the `.mdp` templates, `execution_policy.py`, `simulation_engine.py` and `md_resume.py` are untouched.

### What was checked against the change

Every tracked YAML in the repository with a `protocol:` block (75 blocks: the shipped templates `md_standard`, `md_apo` and `md_charmm`, the bundled examples, `validation/corpus.yaml`, `validation/protocol_v1_archive.yaml` and the committed experiment configs) gives at least 10 frames after t = 0; none is newly refused. The lowest are the bundled examples and `cross_ecosystem_donepezil` (0.05 ns at 2 ps, 25 frames) and `VAL-007_3HTB_charmm_gui/md_advanced_openmm.yaml` (0.1 ns at 10 ps, 10 frames). The test configs written in Python were checked by running the suites. The historical records of DD-083-era `md quick --time 0.002` runs (EV-MD-018, EV-MD-021) describe configurations that are now refused; they are records of past runs and were not edited.

Existing tests changed: the `test_openmm_trajectory_preparation.py` fixture wrote a one-frame DCD and now writes two, and the `test_dd223_pbc_cluster.py` harness wrote an empty `production.xtc` and now writes a two-frame one. Both had been exercising the path DD-356 now refuses.

### Not done

- **Duplicated frames after a mid-stage OpenMM resume** (DN-036's adjacent finding) stays out of scope. The fix belongs in `openmm_backend.py`, the frozen execution area, and it needs its own DD with evidence from a run through the package.
- **No warning at a larger frame count.** Owner's choice (above).
- **The GROMACS analysis guard counts the step-0 frame** (see Decision). Making it require two frames after t = 0 would assume every `.xtc` it is given starts at step 0, which was not checked for resumed or appended runs.
- **No end-to-end run of the analysis guard through `md run`.** Through the CLI the config gate now refuses the configuration first, so the analysis guard is reached only by an older workspace or a configuration built in code; it is covered by unit tests on synthetic DCD/XTC files and was run on the toy trajectories OpenMM and GROMACS wrote (EV-BENCH-260).

**Related:** DN-036, DN-033, DD-068, DD-124, DD-133, EV-BENCH-255, EV-BENCH-260. Tests: `tests/unit/test_dd356_production_frame_floor.py`.

Open follow-up, in order: regenerate the Validation D tables and the manuscript's results from variant A; make `run_validation_d.py`, `run_d4_analysis.py` and `run_d2_d1_descriptive.py` pass the reference explicitly and refuse when it is labelled active but not resolved, and record the source-tree commit with each run (done: DD-357, which also points the scripts at an explicit `--repo-root`); recompute D2 minus D1 and the EF/AUC secondaries with the reference excluded; a 2D-similarity-to-REFLIG baseline arm (D2 uses a known active's binding mode and D0 does not); commit the Validation B evaluator scripts, which live outside the repository.

## DD-357 — [IMPLEMENTED] The Validation D scripts declare the reference ligand and exclude it by construction, refuse when it cannot be excluded with certainty, take their source tree as an argument and record its commit

**Date:** 2026-10-11. **Status: IMPLEMENTED.** Follows DD-355's decision of 2026-10-11, which made the reference-excluded analysis primary and listed this change as open follow-up. Evidence: `EV-BENCH-261`. Numbered DD-356 (and EV-BENCH-260) in this PR's first two commit messages; renumbered when #381 merged its own DD-356 and EV-BENCH-260 first.

### Problem

`run_validation_d.py`, `run_d4_analysis.py` and `run_d2_d1_descriptive.py` learned which compound is the reference only from the `is_reference_compound` column of the ranking files. D0, D1 and D4 rankings never mark one, and no ranking made by a tree without #29 (DD-183) marks one, so on the archived rankings and on every D4 evaluation the evaluator was told "no reference" and kept `REFLIG`, labelled active in every DEKOIS `labels.csv`, in the evaluated population (DD-355). Nothing refused. Separately, `run_validation_d.py` ranked with `PYTHONPATH` pointing at a hard-coded canonical checkout and `run_d4_rank.py` imported from a hard-coded worktree that no longer exists, and no report said which tree produced it; that is how a branch without #29 produced the published numbers unnoticed. Experiment A and B already declare `reference_id = "REFLIG"` and were not affected.

### Decision

1. **Declared, not inferred.** Each script takes `--reference-id` (default `REFLIG`, as Experiment B) and passes it to the evaluator for every target, whatever the rankings mark, so `evaluable_set` drops it by construction. Shared code is in `benchmark/validation_d/reference_exclusion.py`.
2. **Refused, not warned** (exit 2, no report written): an empty declaration; a ranking that marks a different compound than the one declared; the declared reference labelled active but present in no ranking; the declared reference present in neither the labels nor any ranking (a wrong id would otherwise exclude nothing); and, after evaluation, a population that still contains the reference or whose `n_evaluable` / `n_actives` differ from an independent recomputation ("finite in every arm, minus the reference"). The evaluator's gates are unchanged.
3. **Provenance recorded, never refused on.** Every report gets a `provenance` block: the reference id; the file `dock2md` is actually imported from under the ranking environment, with that tree's git commit, branch and dirty state; the scripts' own tree; sha256 of each script loaded; the Python and numpy/scipy/rdkit/pandas versions; argv. `run_d4_rank.py` writes the same block to `d4_rank_provenance.json` next to its rankings.
4. **Source tree is an argument.** `--repo-root` (default: the repository containing the script) replaces the hard-coded canonical checkout in `run_validation_d.py` and the hard-coded worktree in `run_d4_rank.py`; `--campaign-root`, `--ranking-dir`, `--out` (and `--out-dir` for D4 ranking) replace the hard-coded paths of the D4 and D2-versus-D1 scripts.
5. Two small enabling changes. `run_validation_d.py --analyze` without `--run-rank` now analyses the rankings already in `<out>/rankings` (before, it returned before analysis), so a published ranking set can be re-evaluated without re-ranking. Its `--config-dir` default now points at `configs/`, where the templates have lived since `3a9b39f`; the old default failed with `FileNotFoundError`, including in `--synthetic-test`. The synthetic fixture is unchanged: its 20-compound slices of cox2, alr2 and thrombin already contain `REFLIG`, labelled active, so `--synthetic-test` exercises the exclusion.

### Not done

- **The published reports were not regenerated by this PR.** The archived D0 to D4 reports and rankings are untouched; regenerating the Validation D tables and the manuscript from variant A remains DD-355's first follow-up.
- **The 2D-similarity-to-`REFLIG` baseline arm is not added.**
- `rank_order_for_arm` still orders tied compounds by set iteration order, so the permutation p and observed pooled delta move in the third or fourth decimal with `PYTHONHASHSEED` (`EV-BENCH-258`, Not shown). Unchanged here; with a fixed seed old and new code agree exactly (`EV-BENCH-261`).
- The rank subprocess `PATH` is still the `dock2md` conda env of this machine.

**Related:** DD-355, DD-183, DD-190, DD-197, DD-198, `EV-BENCH-258`, `EV-BENCH-259`, `EV-BENCH-261`.

## DD-358 — [IMPLEMENTED] Owner decisions of 2026-10-11: DD-348's thresholds stand as the evaluation of record and Protocol v2 stays opt-in, the campaign is reported as pre-specified with its deviations, and VAL-016 is dropped from the paper's claims while VAL-011 is listed as a candidate not run

**Status: IMPLEMENTED as a decision, 2026-10-11.** The owner delegated both decisions to the assistant on 2026-10-11 and asked that they be recorded rather than re-argued. Both are reversible. Docs only: no source, campaign file, run directory, frozen protocol file, `validation/corpus.yaml` or evidence-ledger entry was edited. "Implemented" means the decision is applied to the paper text in the manuscript repository (`Dock2MD-manuscript`) and to DN-035's status line, not that any package behaviour changed.

### Problem

DD-348 and `EV-BENCH-247` evaluated the DD-151 campaign (Protocol v1 against v2, five replicas per arm, five systems) and said that adopting or rejecting v2 is the owner's decision. DN-035 (2026-10-10) was the brief for that decision and was left `[PROPOSED — awaiting owner sign-off]`. Until it was answered the paper could not say how to word the campaign, and its candidate text still described the corpus without saying which systems were not run. Two things in particular were open: whether DD-348's numeric thresholds (0.02 nm, 0.05 nm, SD ratio 0.5, four of five systems, density-drift ratio 0.5) are the evaluation of record, and what the paper says about VAL-011 and VAL-016.

### Decision

**1. Protocol v2 and the campaign (DN-035 accepted as written).**

- DD-348's thresholds stay as the evaluation of record. They were fixed before the comparison was computed; any threshold chosen now would be chosen with the table in view. The per-run values are published so a reader can apply others. Accepting them includes accepting DD-348's across-system aggregation clause ("at least four of five and none worse"), which DD-157 did not contain.
- Protocol v1 stays the default. Protocol v2 stays opt-in and experimental and is never a shipped default. DD-157's adoption condition is not met; this decision does not reopen it.
- The campaign is reported in the paper, in the methods and supplement with one results sentence, as a **pre-specified** evaluation (never "pre-registered": the repository is private and no public pre-data record exists) with its deviations listed. Its one confirmatory output is: applying the rule fixed before the comparison, the hypothesised benefit was not shown. The seed-paired differences, the sign test, spread directions and every secondary-endpoint direction are descriptive and labelled so.
- The paper states: "50 runs, of which 39 were new" (not "50 campaign runs"); that 20 of the 25 v2 runs ran without `refcoord-scaling = com`, so the v2 arm is mixed and is not the v2 the package ships today; that VAL-013's "worse" reading depends on the superposition (all-C-alpha fit gives +0.046 nm, below the 0.05 nm line, against +0.074 nm on the pocket fit) and on the pre-fix v2; that VAL-010's absolute values are not interpreted (DN-032) and its arms differ in host and PLIP build; that production was 1.0 ns; and that power is low (the one-sided sign test cannot fall below p = 0.031 with five systems, 0.0625 with four).
- The paper does not claim v2 is better, and does not claim it is harmful.
- The optional VAL-013-only re-run under the shipped v2 (about 50 h on this workstation, DN-035) is **not scheduled**. It is recorded as the one experiment that could change the VAL-013 reading, to be run only if the owner wants the paper to state VAL-013's reading for the shipped v2.
- DN-035's status line is changed from proposed to accepted, with a pointer to this entry.

**2. Corpus scope.**

- VAL-016 stays a deliberate placeholder (`validation/corpus.yaml` records the decision in its header and in the entry) and is dropped from the paper's claims: the corpus is reported without it.
- VAL-011 (1OYT, thrombin with FSN) is held at `candidate` and is listed in the paper as a candidate not run, with the reason: it cannot be run by either engine without modelling its gap, and it has no downstream evidence.

### The five statements the paper makes (owner requirement, 2026-10-11)

1. The pre-specified comparison did not demonstrate a benefit for Protocol v2.
2. The tested v2 arm was heterogeneous: 20 of its 25 runs omitted `refcoord-scaling = com`, which is now required for v2.
3. Therefore VAL-013's "worse" result is not clean evidence that the shipped v2 is worse.
4. No conclusion about v2's general harm or superiority is warranted.
5. The campaign comprises 50 runs, 39 of them new, and remains part of the reported evidence.

The optional VAL-013-only re-run under the shipped v2 (about 50 workstation hours) is not scheduled. It becomes worthwhile only if the manuscript needs a specific claim about VAL-013 under the shipped protocol.

### Reasons

- The thresholds decided nothing about the outcome: VAL-002's ligand does not move under either protocol (SD 0.005 nm in both arms), so it cannot support v2 under a 0.5 SD ratio, and VAL-010 cannot be re-run on `main`, so "four of five" was unreachable on the primary endpoint with these five systems whatever any re-run shows. That is a finding about the design, not a reason to change numbers.
- Opt-in is right on three independent grounds, each sufficient: the adoption condition is not met on any reading; the rejection branch applies to VAL-013 on the specified fit; and the shipped v2 has endpoint data on one system only (VAL-010), whose absolute values are not citable. Removal is not warranted: the `refcoord-scaling` correction is a validated correctness result and removal would touch frozen protocol code.
- Leaving the campaign out would repeat the error the manuscript's readiness document corrected on 2026-10-08 (that every run was single-replica). Calling it confirmatory without qualification would hide that the thresholds post-date the runs and that the v2 arm is mixed.
- VAL-011 verified against `validation/corpus.yaml` (entry VAL-011, status `candidate`, notes dated 2026-08-18): `gmx pdb2gmx` refuses 1OYT on a missing ARG side-chain atom (`REMARK 470`, DD-154), the run directory holds preparation artifacts and no trajectory, and `protocol_v1_archive.yaml` lists it under exclusions. Separately DD-303 (OpenMM) and DD-311 (GROMACS) refuse its chain gap, chain H THR147 to GLY150 (7.0 A); DD-311's corpus scan found gaps only in VAL-010 and VAL-011. DD-154 is still `[INVESTIGATION]` with no strategy selected, which is the unblocking condition the corpus entry names. Its insertion codes are the reason it was admitted (DD-350/351 fixed PLIP's handling of them).
- VAL-016 is a placeholder with `identifier: "TBD"`, no assets and no run; a claim cannot rest on it.
- Status of the corpus at the time of writing, read from `validation/corpus.yaml`: 14 systems, 12 `validated` (VAL-001 to 007, 010, 012 to 015) and 2 `candidate` (VAL-011, VAL-016).

### Not done

- No threshold was changed; none of DD-348, DD-157, `EV-BENCH-247` or the evaluation JSON was edited.
- The VAL-013-only re-run was not scheduled or run; neither was the homogeneous four-system v2 re-run (about 150 h) or a new, pre-registered study (about 290 h).
- `USAGE.md`'s sentence reporting the comparison of "v2" without saying which v2 was not edited (it needs the owner's separate authorisation for a doc change; DN-035 gives the wording).
- `validation/corpus.yaml` was not edited. VAL-011's own remark that DD-154 owns its blocked pathway is unchanged, and DD-154 was not advanced.
- Not checked: protein-side displacement in VAL-013's v2 `density_relax`; whether the 11 reused v1 runs differ from the 14 new ones in anything but seed and date; the manuscript's PDF or figure content (only Markdown was edited and searched).

**Related:** DD-151, DD-154, DD-157, DD-200, DD-303, DD-311, DD-316, DD-348, DN-032, DN-034, DN-035, `EV-BENCH-247`.

### Addendum (2026-10-12): threshold versus cap

Wording check across this entry, `PROTOCOL_V2_COMPARISON.md`, Methods and Results found one distinction that the paper must keep apart. The four-of-five rule is the **pre-specified adoption criterion** (DD-348; DD-157 adoption condition). The maximum-support limitation (VAL-002's ligand does not move under either protocol, SD 0.005 nm in both arms, so it cannot support v2; VAL-010 cannot be re-run on `main`) explains **why this campaign could not satisfy that criterion**: support was capped at three of five systems against the four required. Neither fact shows that Protocol v1 is scientifically superior to v2; the statements 1 to 5 above stand unchanged, and "benefit not demonstrated" is not "evidence of harm". No threshold, number or earlier statement in this entry is changed.

## DD-359 — [IMPLEMENTED] Specification, written before any computation, of a post-hoc exploratory 2D-similarity-to-REFLIG baseline for Validation D (arms B1 and B2); how its result will be read is fixed here

**Date:** 2026-10-11. **Status: IMPLEMENTED as a specification** (this entry is the specification; it was committed before the baseline was computed; results go in an evidence entry, `EV-BENCH-262`, and this entry is not edited afterwards). **Label: POST-HOC, EXPLORATORY.** The arms were conceived after the Validation D results (published, and the reference-excluded re-analysis of `EV-BENCH-258`) were known. They are not pre-registered and not pre-specified in the sense of DD-197; "pre-specified" below means only that this document precedes the B computation, which a reviewer can check from the commit history. Follows DD-355's decision of 2026-10-11, whose open follow-up list names this baseline ("D2 uses a known active's binding mode and D0 does not").

### Question

D2 (and D3) score each compound by the similarity of its interaction fingerprint to that of the co-crystal reference ligand `REFLIG`; D0 uses no information about `REFLIG` at all. A reviewer will ask whether plain 2D chemical similarity to the same reference gives the same gain as D2 over D0. If it does, D2's gain is not evidence that the interaction fingerprint of the docked pose adds anything.

### Arms (everything not stated here is the Validation D setting, unchanged)

- **B1** (the matched arm). D2's scoring with the interaction-similarity term replaced by a 2D term: `weighted_rank_sum` of 0.40 times the rank of the Vina docking score and 0.60 times the rank of the ECFP4 Tanimoto similarity to `REFLIG`. Ranks are average (fractional) ranks, rank 1 best, as in `ranking._rank_aggregate`; the aggregate is `(0.40 r_dock + 0.60 r_sim) / 1.00`; lower aggregate is better; the arm's score column is that aggregate, as for D2 (`aggregate_rank_value`). The weights are D2's, not tuned.
- **B2.** The ECFP4 Tanimoto similarity to `REFLIG` alone, higher is better.
- **D0 and D2** are the Validation D arms, recomputed by the same pipeline from the frozen tables with the reference excluded (variant A of `EV-BENCH-258`), and used as the comparators. D1 and D3 are carried through the evaluation only so that the evaluated population stays the one Validation D uses (finite in every arm, minus `REFLIG`); they are not contrasted.

### Fingerprint and structures

- ECFP4 is the RDKit Morgan fingerprint, radius 2, 2048 bits, bit vector (not count), `rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)` with default atom invariants and **no chirality**; similarity is the Tanimoto coefficient. Stereochemistry therefore does not enter. Fixed now; radius, length, counts and chirality are not varied.
- Library compounds: the SMILES in each target's frozen `library.smi` (the file the screen was built from), parsed and sanitised by RDKit, hydrogens removed as RDKit does by default.
- The query: `REFLIG`, taken from the campaign's reference ligand file `<target>_ref.sdf` in the target's campaign directory (the redocked co-crystal ligand as supplied to the campaign; the same structure as the campaign's `ligands/REFLIG.sdf`), read with `MolFromMolFile(removeHs=True)` and sanitised. It was checked before this specification that, on all 20 targets, the ECFP4 of `<target>_ref.sdf` and of the `REFLIG` SMILES in `library.smi` have Tanimoto 1.0, so the choice of the two sources cannot matter; a computed value below 1.0 for either source on any target is reported, not silently resolved.
- The docked pose of `REFLIG` is not used: ECFP4 is topological, and the 3D reference pose is D2's own query, not B's.
- Docking score: the Vina `docking_score` of each compound's representative pose, as D0 and D2 use it, read from the rankings that the Validation D pipeline writes from the frozen `screen_out/interactions.csv` tables. Lower is better.

### Population, ranking set and ties

- B1 and B2 are defined on the compounds that appear in D2's ranking for the target (the docking-scored population; erbb2 has 400 of its 401 library compounds there). A compound without a docking score or without a parsable structure has no B score and is dropped from every arm by the evaluator's own rule (finite in every arm).
- As in D2, the rank passes include `REFLIG` (it takes similarity rank 1 in B1 and B2, as it does in D2) and it is then excluded from the evaluated population and from the labels, exactly as in variant A (`--reference-id REFLIG`, `reference_exclusion.py`, DD-357). Same 20 targets, same gates (redock RMSD, coverage, reference feature count, actives), same labels.
- Ties in the similarity or in the aggregate are not broken by compound id: the evaluator's tie policies apply, headline = pessimistic, optimistic reported. Tied similarities get shared average ranks inside B1.
- Metric: BEDROC alpha 20, pessimistic ties (headline), per target; paired by target; the pooled endpoint is the median per-target delta with its percentile bootstrap 95% interval (`bootstrap_median_ci`, spec seed), exact two-sided Wilcoxon signed-rank (`contrast`), and the one-sided within-target label-permutation test of `run_validation_d.permutation_test_contrast` (10,000 permutations); a contrast's Bonferroni p is the larger of the two, as in Validation D. `PYTHONHASHSEED=0` is set, because tie order in the permutation test depends on it (`EV-BENCH-258`, Not shown). Permutation seeds, fixed now: D0 to B1 20261011, D0 to B2 20261012, B1 to D2 20261013, B2 to D2 20261014; D0 to D2 keeps 20260828.
- Contrasts (delta = second arm minus first): **B1 minus D0, B2 minus D0, D2 minus B1, D2 minus B2**, and D2 minus D0 for reference. D2 minus B1 is the primary contrast (same blend, same weights, only the similarity term differs); D2 minus B2 is secondary. Alpha: the Validation D Bonferroni alpha, 0.025, per contrast; the stricter 0.05/4 = 0.0125 for the four new contrasts is also stated. No threshold, weight, fingerprint parameter or analysis choice may be made or changed after the B results are seen. A deviation is recorded as one.

### Validation before B is read

The pipeline must first reproduce variant A of `EV-BENCH-258`: per-target D0 and D2 values equal to every stored digit on all 20 targets (thrombin 0.5385 and 0.2516, cox2 0.8203 and 0.9149 as anchors), D2 minus D0 Wilcoxon W 46, p 0.026642; and the pipeline's own B1 aggregate recomputation, run on D2's own `fingerprint_similarity_rank` column in place of ECFP4, must reproduce D2's `aggregate_rank_value` column exactly. If either fails, the work stops and is reported; B is not read.

### How the result will be read (fixed now)

The endpoint of each contrast is the median per-target BEDROC delta and its bootstrap interval; p values are descriptive in an exploratory analysis.

1. **D2 minus B1, interval contains 0:** "no evidence that the interaction fingerprint adds beyond 2D similarity to the same reference". This is absence of evidence, not equivalence; no equivalence margin is pre-specified and none is claimed. It is the reading regardless of the p values.
2. **D2 minus B1, interval excludes 0 and the median is positive:** "evidence, in this benchmark, that the interaction fingerprint of the docked pose adds to 2D similarity at these weights". If it also clears the Bonferroni alpha (0.025; also say whether it clears 0.0125) the word "evidence" is kept; if not, it is "nominal, not surviving correction".
3. **D2 minus B1, interval excludes 0 and the median is negative:** 2D similarity to the reference outperforms D2 here, and D2's gain over D0 is not specific to the interaction fingerprint.
4. **B1 minus D0 and B2 minus D0:** if the interval of B1 minus D0 excludes 0 and is positive, "2D similarity to a known active, blended with the docking score at D2's weights, also improves on docking alone" (so D2 minus D0 is not specific to interaction similarity). If the interval contains 0, 2D similarity does not show the gain. B2 minus D0 reads the same way for similarity alone.
5. **D2 matches 2D similarity** is claimed only if D2 minus B1 has an interval containing 0 **and** B1 minus D0 has an interval excluding 0 on the positive side. Otherwise "match" is not said.
6. D2 minus B2 is read as in 1 to 3, as the secondary view (similarity alone, no docking term).

Whatever the outcome, it is reported with the same prominence, the per-target deltas are shown, the label is "post-hoc, exploratory", and nothing is said about prospective performance. The outcome does not change Validation D's primary analysis (DD-355 decision).

### Not done by this entry

The B arms are not computed by this entry. No other fingerprint (count, atom-pair, MACCS), no reference conformer or 3D shape similarity, no weight sweep, no GNINA-based B arm (B uses Vina, as D0 and D2), and no change to any frozen table, ranking or report.

**Related:** DD-355, DD-357, DD-197, DD-198, `EV-BENCH-258`, `EV-BENCH-259`, `EV-BENCH-261`, `EV-BENCH-262` (planned for the result).
## DD-360 — [IMPLEMENTED] On the CHARMM-GUI OpenMM route a `TER`-split receptor now prepares: a fragment cut at a gap gets the terminal oxygen DD-299 already adds on the other routes, and the refusals there name CHARMM36 and the file to edit

**Date:** 2026-10-11. **Status: IMPLEMENTED.** Resolves DN-033 finding 1. Branch `fix/openmm-charmm-ter-gap`, evidence `EV-BENCH-263`. Changes `openmm_backend.py` only (the OpenMM preparation module; OpenMM is experimental). No frozen file is touched: `mdp_generator.py`, the `.mdp` templates, GROMACS topology and restraint generation, `protocol_identity*.py`, `execution_policy.py`, `simulation_engine.py` and `md_resume.py` are unchanged.

### Problem

DD-303 refuses a receptor whose chain is bridged across a `REMARK 465` gap, and its message (shared with GROMACS, `receptor_gaps.CHAIN_GAP_REMEDY`) offers two ways out: model the loop, or put a `TER` at each gap. On the CHARMM-GUI route (`prepare_charmm`) the second did not work. A copy of the 4EY7 job (`charmm-gui-8471736604`) with `TER` after PRO 258 and ASP 494 passed the gap check and was refused about 35 s later in `addHydrogens`: PRO 258 matched no template, "missing 1 C atom. Is the chain missing a terminal capping group?". Reproduced on `origin/main` `3bc7e43` (38 s). DD-299 adds the missing terminal `OXT` on the apo and complex routes only, and `charmm36.xml` has no template for a C-terminal residue without one. The refusal also said the residue was one "amber14 does not define", on a route that uses CHARMM36. A CHARMM-GUI user refused by DD-303 was told to do something that fails, and then given a wrong force-field name.

### Decision

**(b) Cap the new C-termini on this route, as DD-299 does on the others.** `prepare_charmm`'s receptor steps move into `_prepare_charmm_receptor(modeller, forcefield)`, which strips hydrogens, refuses a bridged gap (DD-303), calls the existing `_cap_missing_c_terminal_oxt` (DD-299), and rebuilds hydrogens. Capped residues are recorded in `terminal_caps.json` beside `system.xml`, as on the other routes.

Why this is correct for CHARMM36 here, and not a silent change of the science:

- **This route never reads the PSF.** The System is built by graph-matching `step1_pdbreader.pdb` against `openmmforcefields`' `charmm/charmm36.xml`; the PSF, which for this job bonds across both gaps, plays no part. The chain's real C-terminus already reaches the CTER-patched template this way: CHARMM-GUI writes it as `OT1`/`OT2`, OpenMM's PDB reader names them `O`/`OXT`, and the graph matches `CTER`. A cut fragment's end with `C`, `O` and the added `OXT` is the same graph, so it gets the same template. It is the only C-terminal patch that matches that graph: `CNEU` carries a hydrogen on the acid, and `CT1`, `CT2` and `CT3` carry other heavy atoms. `addHydrogens` gives each new start an ammonium, which matches `NTER` (or `PROP` for proline, as at PRO 498).
- **Measured, not assumed.** On real coordinates from the job, each added terminus has exactly the charges and Lennard-Jones types of CHARMM-GUI's own C-terminus in the same file (C +0.34, both oxygens −0.67), and each residue's net charge is that of a charged terminus (CTER −1, NTER and PROP +1). On the full TER-split job, PRO 258 −1, ASN 265 +1, ASP 494 −2, PRO 498 +1, system net charge 0 (`EV-BENCH-263`).
- **It is what the remedy text already says and what GROMACS does.** `CHAIN_GAP_REMEDY` states that a `TER` gives "charged termini at each cut". On GROMACS the same TER-split job prepares with `pdb2gmx`'s default charged termini (DD-311/DD-316, `test_charmm_gui_gromacs.py`). It is also what CHARMM-GUI's own default `first NTER last CTER` would give each segment.
- **No input that prepared before changes.** A chain-final amino-acid residue with no terminal oxygen matched no CHARMM36 template, so every input that is now capped was refused before. An end already carrying `OXT`/`OT1`/`OT2` is left alone, and a chain whose last residue is not an amino acid (a separate cap residue, a ligand, water) is not touched.

`HSD`, `HSE` and `HSP` join `_AMINO_ACID_RESNAMES`: OpenMM's PDB reader renames HSD and HSP to HIS but keeps HSE, so a fragment ending on an HSE would otherwise go uncapped and be refused.

**(a) The messages on this route are corrected as well.** `_explain_receptor_template_failures` takes the force-field name and says "CHARMM36" on this route ("amber14" elsewhere, unchanged), and the DD-303 refusal on this route appends a note: the route reads `step1_pdbreader.pdb`, not the PSF, so the `TER` goes in that file; each new end gets CHARMM36's charged terminal patches, as the chain's own ends did; re-running CHARMM-GUI's PDB Reader with the missing residues modelled keeps the chain whole. The log line of `_cap_missing_c_terminal_oxt` no longer names amber14.

### What was checked against the change

The `TER`-split 4EY7 job prepares through `prepare_charmm` (160 s, 87,528 atoms, net charge 0) and then completes minimisation (2,000 iterations), NVT, NPT and production (2 ps each) with the protocol of the four-stage test, with finite energies and positions throughout and 298 K at the end of production (`EV-BENCH-263`). The slow CHARMM-GUI tests pass: the gap-free 3HTB four-stage test (3,574 s, on six cores shared with the run above), the 4EY7 refusal test (14 s) and the new TER-split preparation test (211 s). The fast suite passes (6,103 passed, 25 skipped).

### Not done

- **Neutral caps.** A researcher who wants neutral termini (ACE/CT3) at a cut has to build them in CHARMM-GUI; whether this route then prepares CHARMM-GUI's ACE/CT3-patched residues was not tested.
- **The PSF is still not read.** A TER-split `step1_pdbreader.pdb` and the job's PSF disagree (the PSF bonds across the gaps); this route never consulted the PSF, so nothing new is lost, but nothing compares them either.
- **The HSE addition has no test of its own**; no fixture has a fragment ending on HSE.
- **No new run length or repeat.** The end-to-end run is one 2 ps-per-stage run; it shows the system is stable enough to integrate, not anything about its dynamics.
- **CI does not cover the real-job path.** The unit tests (`tests/unit/test_dd360_openmm_charmm_ter_split.py`) run on every push, on 46 heavy atoms copied from the job, using `charmm36_protein.xml` for speed (2 s against 98 s; all three pass with either file). The real-job test (`test_real_charmm_prep_of_the_val010_job_split_at_its_gaps_with_ter`, slow) skips in CI, which does not have the untracked CHARMM-GUI job (DN-033).

**Related:** DN-033, DD-090, DD-299, DD-303, DD-311, DD-316, `EV-BENCH-255`, `EV-BENCH-263`.


---

## DD-361 — [IMPLEMENTED] The 3D position of every interaction is kept and written to `interactions.coordinates.csv`, a row-aligned companion of `interactions.csv`; the interaction CSV's own columns do not change

**Date:** 2026-10-13. **Status: IMPLEMENTED** on branch `worktree-plip-interaction-coordinates`; not merged. Changes `interaction_dataset.py`, `plip_runner.py`, and one preflight entry each in `interactions_engine.py`, `screen_engine.py` and `run_engine/coordinator.py`. No frozen file is touched (`CLAUDE.md` §5): nothing in the MD protocol, topology, restraints or MD execution. This is a new output file, so it is a schema decision and the merge is the owner's.

### Problem

`interactions.csv` says what each protein-ligand interaction is (residue, type, atom ids, distance, angle) but not where it is. A structure-based pharmacophore is a set of typed points in space, so the interaction data could not feed one. PLIP already reports the point on each side of every interaction; `normalize_interactions` unpacked those fields into throw-away names (`_ligcoo`, `_protcoo`, `_watercoo`, `_metalcoo`, `_targetcoo`) and dropped them.

The atom ids that were kept do not recover the positions afterwards. They are serials of the file PLIP was given (DD-274), and that file is a temporary PDB deleted when the compound is done, unless `--keep-plip-output` or `--keep-complexes` was set for the run. A dataset produced with the default settings has no file left for the ids to index.

### Decision

Keep the points on `InteractionRecord` (`ligand_coords`, `protein_coords`, `water_coords`) and write them to a companion file next to the interaction CSV, named by one rule (`InteractionDatasetWriter.derive_coordinates_path`: `interactions.csv` gives `interactions.coordinates.csv`). The file has one row per `interactions.csv` row, in the same order. Each row repeats the columns that identify the interaction (identifier, pose, protein and ligand residue, interaction type, atom ids), so the file can also be read alone, and adds `ligand_x/y/z`, `protein_x/y/z` and `water_x/y/z` in Angstrom.

What a point is, per type, is PLIP's definition and is not reinterpreted:

- hydrogen bond: the donor and acceptor heavy atoms. The `distance` column of `interactions.csv` is hydrogen to acceptor, so the two points are separated by the donor-acceptor distance that `details` carries as `dist_d_a`, not by `distance`;
- hydrophobic contact, halogen bond: the two atoms;
- salt bridge, pi-stacking, pi-cation: the centre of the charged group or ring on each side;
- water bridge: the ligand atom, the protein atom, and the water in `water_x/y/z`;
- metal complex: the metal on the ligand side and its coordinating atom on the protein side, the same assignment DD-271 fixed for the atom ids.

Coordinates are in the frame of the complex that was analysed. For docking output that is the receptor's frame, so points from different compounds docked to one receptor are directly comparable, which is what building a consensus pharmacophore needs. Values are rounded to three decimals, the precision of the PDB file: PLIP returns group centres as means with float noise (`45.873000000000005`), which would otherwise make the file differ byte for byte between platforms for the same pose. A blank cell means PLIP assigned no point; it is never written as zero.

### Why a companion file and not new columns

`interactions.csv`'s header is compared exactly, in three places: on resume (`InteractionDatasetWriter._validate_header`), when a finished file is supplied to `--interactions-csv-input`, and when one is used as a ranking reference (`_require_interaction_csv_header`). Nine more columns would make every interaction CSV written so far unreadable by this version, including the frozen benchmark datasets (DD-195, DD-199), which may not be regenerated to fit. Putting the numbers into the free-text `details` column would avoid that but would change the bytes of every row of every new file and hide numeric data inside a string. A companion file changes nothing that exists: after this change `InteractionRecord.FIELDNAMES` is the same tuple, and the repository already keeps per-run companions beside the interaction CSV under the same naming pattern (`interactions.summary.csv`, `interactions.run_provenance.json`, `interactions.ranking_state.jsonl`).

Recomputing the points later from the atom ids was the other option and was rejected for the reason given under Problem: the file the ids index is gone by default.

### Behaviour that follows

- **Always written.** It is not opt-in. An output that exists only when a flag was remembered is the situation this entry starts from.
- **Not silently replaced.** The file takes part in the same existing-output and collision checks as the other two (`interactions`, `run`/`dock`, `screen`): a run without `--overwrite` stops before any work if it exists.
- **Resume.** If the dataset being resumed has a coordinates file, its header is checked and rows are appended. If it has none (it was started before this change), none is started and a warning says so: a file begun mid-run would lack every compound already processed and would read as complete. An absent file is the truthful result.
- **`--interactions-csv-input`** copies the source's coordinates file when it has one and accepts a source without one.
- **A malformed point is refused, not blanked.** A point that is present but is not three finite numbers raises before either file gains a row for that compound, so the two files cannot disagree about a compound's interaction count through this path.

### What was checked

Source tree: this branch, based on `origin/main` `0142946`; conda env `dock2md` (PLIP 3.0.0, Open Babel backend 3.1.0).

- **Real PLIP, three structures** (`tests/integration/test_dd361_plip_coordinates_real.py`, 16 tests): the 2CPP heme site, 4EY7 donepezil and 1HXW ritonavir, together giving seven of the eight interaction types. The oracle is the input file, not PLIP: each kept point equals the position (or centroid) in the file of the atoms the record's own ids name, the water point equals the position of the water the record names, and the separation of the two points reproduces the recorded distance to PLIP's two decimals. Swapping the two sides in the normalizer makes the position test fail (mutation run, then reverted).
- **Writer and engine behaviour** (`tests/unit/test_dd361_interaction_coordinates.py`, 21 tests): row alignment, unchanged `FIELDNAMES`, blanks for absent points, refusal of malformed points, refusal to replace an existing file, both resume cases, the header check, and the `--interactions-csv-input` copy.
- **Through the CLI:** `dock2md interactions --complex-dir <dir with the 2CPP site> --ligand-resname HEM --include-hetatm` exits 0 and writes 16 interaction rows and 16 coordinate rows.
- **Fast suite** (`pytest tests -m "not slow" -n 4`): 6129 passed, 28 skipped, 1 failed before the fix below. The failure was `test_screen_produces_exactly_six_default_outputs`, which pins the default file list of `screen`; it now expects seven and is renamed. No other test changed. On the final tree: 6144 passed, 28 skipped, 0 failed.

### Not done, and not known

- **No pharmacophore is produced.** This entry keeps the data a pharmacophore export needs; the export itself (feature typing on the ligand side, clustering across compounds or frames, a Pharmit or similar file) is a separate decision.
- **No ligand-side feature role column.** Whether the ligand atom is the donor or the acceptor, positive or negative, is still only in `details` (`protisdon`, `protispos`, `protcharged`). A consumer has to read it from there.
- **Halogen bonds are untested on real PLIP output.** No structure in the repository gives PLIP one. The branch is the same two-point unpacking as the others.
- **The slow tier was not run.** No test marked `slow` was executed for this change.
- **MD trajectories write no coordinates file.** `trajectory_interactions` calls the same normalizer, so its records now carry points in memory, but each frame is re-centred before PLIP sees it and nothing there writes or uses them. Whether those per-frame points are in a frame that is comparable between frames was not examined.
- **Row alignment after a crash.** The two files are flushed one after the other, so a crash between the flushes can leave the last compound in `interactions.csv` and not in the coordinates file. That compound has no summary row and is processed again on resume. Whether the rows it already left in `interactions.csv` are then duplicated was not checked here; if they are, that predates this change and the coordinates file would inherit it. The repeated identifying columns allow a join that does not rely on row order.
- **Existing datasets gain nothing.** Their coordinates were never stored and are not reconstructed.

### Addendum, 2026-10-13: the ligand's role is written too

Written the same day, before merge, when DD-362 needed it. The coordinates file gains one column, `ligand_feature`, between the identifying columns and the points: `donor`, `acceptor`, `hydrophobic`, `aromatic`, `positive`, `negative`, `halogen` or `metal` (a closed vocabulary, `LIGAND_FEATURES`). It is what PLIP's own flags say (`protisdon`, `protispos`, `protcharged`), stated once where the record is made. This resolves "No ligand-side feature role column" above. It could not have been left to consumers: a water bridge's `details` never carried `protisdon`, so the role of a water-bridged ligand atom was not recoverable from `interactions.csv` at all, and adding it to `details` would have changed that file's bytes.

Checked against chemistry that does not come from PLIP (`test_the_ligand_role_matches_what_the_chemistry_of_each_site_allows`): the heme's propionates are always the `negative` side of its salt bridges, donepezil's and ritonavir's rings are the `aromatic` partner (ritonavir is neutral, so the cation of its pi-cation contact is the protein's). Hydrogen-bond and water-bridge roles are only checked to be one of `donor`/`acceptor`; which of the two is PLIP's protonation call and has no independent oracle here.

The frame statement above is now measured as well: in DD-362's real-docking test every exported point lies within 0.01 Å of an atom of its own pose in the Vina output file (ring centres within a ring radius).

**Related:** DD-204, DD-271, DD-274, DD-275, DD-351, DD-058E, DD-133, DD-183, DD-195, DD-199, DD-362.


---

## DD-362 — [IMPLEMENTED] `dock2md export-dataset`: a finished interaction dataset as a model-ready bundle (activity labels, a binary and a graded feature matrix on one column schema, typed pharmacophore points, a dataset card)

**Date:** 2026-10-13. **Status: IMPLEMENTED** on branch `worktree-plip-interaction-coordinates`; not merged. New module `model_dataset.py`, new command in `cli/analysis.py`, one exception class. Read-only over existing outputs; no frozen file is touched (`CLAUDE.md` §5). Requested by the owner on 2026-10-13: give people who build QSAR, machine-learning or pharmacophore models the input they need, without building models in Dock2MD, and in a form the tools underneath do not already give.

### Problem

Each tool Dock2MD drives sees one stage. PLIP reports the interactions of one complex. A docking engine reports scores. ChEMBL reports activities for molecules it has never seen in a pocket. A model builder needs these on one row per compound, and today writes that join by hand from five files with three different shapes. The parts exist in Dock2MD's outputs and share one key, the compound identifier, which `chembl retrieve` sets to the ChEMBL molecule id in the SDF it writes.

Two things a hand-written join usually gets wrong were the reason to do it in the package: a failed compound becomes a row of zeros, indistinguishable from a compound that makes no contacts; and one activity value appears per compound with no trace of how many measurements it replaced.

### Decision

A new read-only command, `dock2md export-dataset -i interactions.csv -o <dir> [--actives CSV] [--inactives CSV] [--feature-schema-input CSV]`, writes seven files.

- **`compounds.csv`**, one row per compound and pose, for every processed compound including failed ones: status, `in_feature_matrix`, docking score with its engine and direction, and the activity columns.
- **`features_binary.csv`** and **`features_quality.csv`**, the same rows and columns. Columns are the existing residue-level feature keys (`chain:residue:interaction_type`). The second file holds DD-179's literature-range grade in [0, 1] of the best interaction behind each feature, on the donor-acceptor distance for hydrogen bonds (DD-182), exactly as ranking computes it. Only `ok` and `zero_interactions` compounds are rows.
- **`feature_schema.csv`**, the columns, in the format `fingerprint --feature-schema-input` already reads, so a second dataset can be exported on the same columns.
- **`pharmacophore_points.csv`**, one row per interaction: the ligand's role and position (DD-361), the protein-side point, the feature key and the grade.
- **`dataset_manifest.json`** (inputs with SHA-256, counts, unmatched identifiers, features outside a supplied schema) and **`DATASET_CARD.md`** (what each column means and what the data cannot support).

### The activity label, which is the part with a scientific choice in it

DD-161 deliberately computes no aggregate. `chembl_curation.py` states the rule: "No aggregation (median/mean/best-of) is computed in v1 -- assay contexts differ too much for that to be scientifically defensible without a stated, reviewed reconciliation rule, which is explicitly out of scope for this feature", and a molecule "is never collapsed into one 'active' label". `chembl retrieve` is unchanged and still keeps one row per activity record. A model table needs one row per compound, so the export reduces a molecule's records. The rule below is **stated here and has not been reviewed**, which is the condition DD-161 set; it is written so that the reduction is visible:

- `pchembl_median` is the median of **ChEMBL's own** `pchembl_value` for the molecule. Nothing is recomputed. A record ChEMBL gave no pChEMBL (a censored `<` value) is never converted into one;
- `pchembl_min`, `pchembl_max`, `n_pchembl_values`, `n_activity_records`, `activity_types`, `n_assays` and `n_documents` are written beside it, and the card tells the reader to filter on them;
- `activity_class` is `active` or `inactive` by which file the molecule came from (the DD-288 inactive set is a separate file), and `conflict` when it is in both. Neither label is chosen for the user.

**This is a §8 item for the owner** (`docs/AI_GIT_POLICY.md`): a median across assays and activity types is a modelling convention, not a measurement, and DD-161 declined to compute one without a reviewed rule. Merging this entry is that review; until then the rule is a proposal. It is offered here because the alternative is every user computing their own median with none of the counts. If the owner prefers no aggregate, the columns to drop are the three `pchembl_*` ones; the counts and class stand without them.

### Refusals

The join is where a silent wrong result would come from, so:

- an activity file that matches **no** identifier stops the export (the usual cause is a library whose identifiers are not ChEMBL ids), rather than writing a dataset with every label blank;
- a coordinates file that does not correspond to `interactions.csv` row for row, checked on every identifying column of every row, stops the export, rather than attaching points to the wrong interactions;
- a dataset with no feature at all stops the export unless a schema is supplied;
- existing files in the output directory are not replaced without `--overwrite`, and nothing is written when any of the above fails.

Unmatched identifiers in either direction are not an error (a docked library is usually not exactly the retrieved set); they are counted in the manifest and the card.

### What was checked

Source tree: this branch; conda env `dock2md` (PLIP 3.0.0).

- **Real docking output** (`tests/integration/test_dd362_export_dataset_real.py`, 3 tests): three Vina poses of CID 3152 through `InteractionsEngine` and real PLIP, then the export. Three labelled rows with their own scores; the binary matrix equals the feature set recomputed from `interactions.csv` rows; every point lies on an atom of its own pose in the Vina file.
- **The export's rules** (`tests/unit/test_dd362_model_dataset.py`, 17 tests), on datasets written by the package's own writer: failed compounds are listed and are not matrix rows; the graded matrix separates a 2.9 Å from a 3.9 Å hydrogen bond that the binary matrix cannot; schema reuse gives identical columns; the label reduction and its counts; `conflict`; each refusal; inputs untouched; byte-identical output on a second run; the CLI command.
- **Through the CLI** on the 2CPP site and on the CID 3152 poses with an activity file: exit 0, seven files.
- **Fast suite** on the final tree (`pytest tests -m "not slow" -n 4`): 6165 passed, 28 skipped, 0 failed.

### Not done, and not known

- **Molecular dynamics is not joined.** Interaction occupancy over a trajectory is the feature no dependency offers across compounds, and it is the natural next column set. It lives in per-system MD workspaces keyed differently from a docking run, and DD-204 records that occupancy is currently scored against the trajectory's own first frame; joining it needs its own decision.
- **No pharmacophore model and no third-party format.** The points file is a table. Clustering into consensus features, exclusion volumes, and a Pharmit/LigandScout/RDKit file are not written.
- **The activity files used in tests are hand-written**, in the column layout of `chembl retrieve`'s metadata CSV. No live ChEMBL retrieval was run and joined end to end, so the claim that a docked `chembl retrieve` SDF carries matching identifiers through `run` rests on reading `chembl_curation.py`, not on a run.
- **Never run on a dataset of realistic size.** The largest export here is three poses. The matrices are streamed row by row but all fingerprints are held in memory, as `fingerprint` already does.
- **Pose correctness is not assessed**, and the card says so. Features of a wrong pose are wrong features.
- **Residue-level features only.** Atom-resolved keys (DD-204) are not exported.
- **Whether a model built on this beats a ligand-only baseline is unknown** and is not claimed.
- **The slow tier was not run.**

### Addendum, 2026-10-14: the live end-to-end run

The claim above that rested on code reading only, that a ChEMBL molecule id survives `run` as the compound identifier and joins its label, is now checked live (`EV-BENCH-264`): `chembl retrieve` on CHEMBL220, 50 actives and 50 measured inactives docked into 4EY7 with Vina, then `export-dataset` with both metadata files. An independent checker found every identifier, label, pChEMBL statistic, docking score and matrix row consistent with the inputs.

The run found one defect on the way. The first export exited 1, because a compound that failed to dock carries a blank pose and `build_fingerprints`, which this command reads through, refused it. That reader is shared with `fingerprint` and the defect is on `main`, so it is fixed separately (DD-369, #392) and merged into this branch. `test_a_compound_that_never_docked_is_listed_without_a_pose` pins the export side; the original fixture's failed compound had pose 1, which is why the tests above did not meet it.

Two of the "not done" items above change: the export has now been run on a live ChEMBL retrieval, and at 100 compounds rather than three poses. It has still not run to completion on hundreds; the stopped 1,625-ligand attempt is described in `EV-BENCH-264`, with the execution defects it exposed.

### Owner decision, 2026-10-16: the median rule is approved

The owner approved the activity-label rule above as written, which is the reviewed reconciliation rule DD-161 asked for. `pchembl_median` stays the median of ChEMBL's own `pchembl_value`, never recomputed, with censored records never converted, and it is always written beside `pchembl_min`, `pchembl_max` and the counts. `activity_class` still comes from the file a molecule came from, not from the median. The rule applies to `export-dataset` only. `chembl retrieve` still keeps one row per activity record and computes no aggregate. The "no aggregate" alternative was offered and not chosen.

**Related:** DD-161, DD-162, DD-179, DD-182, DD-204, DD-288, DD-361.


---

## DD-363 — [IMPLEMENTED] `md batch` refuses a ligand entry field its `md_setup` input mode cannot place, instead of dropping it and simulating the `md_setup`'s own system under the entry's name

**Date:** 2026-10-14. **Status: IMPLEMENTED.** Finding F-A1 of the 0142946 release-qualification campaign (`REL-QUAL-0142946`, test A-01). Changes `md_batch_config.py` only; no frozen file is touched.

### Problem

A `multiple_ligands` entry written in the `receptor_and_pose` vocabulary (`protein:` + `docked_ligand:`) over a `complex`-mode `md_setup` (the shipped `md_standard.yaml`) was accepted by `validate-config` and by `md batch` (exit 0, the item marked completed under its own name). `_ligand_override` copied only the entry keys that the active mode's `_INPUT_MODE_KEYS` contains and ignored the rest, so the merged `item_01/md_config.yaml` kept the base `complex.pdb`, and the log said "Detected ligand residue: JZ4" for an entry that named a different ligand. The wrong system was simulated and reported as the right one. A mismatching `reference` was refused only by accident, by the heavy-atom identity gate.

The same silent drop applied to a mistyped key (`refrence:`), to a key that is valid elsewhere but not in the active mode (`charmm_gui_output` over a `complex` base), and, in the legacy branch, to `receptor`/`pose`. Keys the mode does accept but the placement tuple does not list (`ligand_chemistry`, `chemistry_basis`, `ligand_source`, the `charmm_gui_split` fields) were dropped too.

### Decision

**Refuse, naming the entry.** After building the override, `_ligand_override` raises `BatchConfigError` for any entry field that was not placed and is not batch bookkeeping (`name`, `id`, `identifier`, `enabled`). A field whose value is `None` is not an error: `None` already means "auto-detect, do not override". The message names the entry, the dropped fields in the spelling the user wrote, the active input mode and the fields that mode accepts. Both the `input:` branch and the legacy branch are covered.

**At config-read time.** `validate-config --kind md-batch` calls only `load_batch_spec`, never `expand_batch`, so a check in `expand_batch` alone would let `validate-config` say OK on a file `md batch` then refuses. `load_batch_spec` therefore runs `_ligand_override` once over each enabled `multiple_ligands` entry; a disabled entry is not checked.

**Re-targeting the mode was rejected.** Switching the base to `receptor_and_pose` when an entry names `protein` would be a guess about which system the researcher meant, with a scientific consequence.

**An entry that places no system file is refused too.** An independent review found the same wrong result with nothing dropped: `{name: LIG3}` (or only `None` values) leaves the `md_setup`'s own file in force, so two such entries ran the same `complex.pdb` under two names. An entry must now place one of the mode's system files (`file`, `receptor`, `pose`, `directory`; `complex` in the legacy vocabulary).

### Other batch kinds

`parameter_sweep` and `custom_per_run_settings` merge raw overrides, and the per-item loader's unknown-key check already rejects a key the mode does not accept; `multiple_simulations` loads each file through the real loader. A guard test pins that the first two refuse; no code changed there.

### What was checked

Six of the ten new tests fail on `origin/main` (`83072d5`) source and pass with the change; the other four are guards that must keep passing. The existing batch, DD-336 and DD-337 tests pass unchanged.

### Not done

- **Valid-but-unplaced keys are refused, not supported.** An entry that carries `ligand_chemistry`, `chemistry_basis`, `ligand_source` or `charmm_gui_split` fields is now refused. Placing them is a feature and gets its own entry if wanted.
- **`validate-config --kind md-batch` does not expand `parameter_sweep` and `custom_per_run_settings` items**, so a bad value in one (a negative `production_length_ns`) is refused by `md batch` per item, before any `gmx` call, but reported OK by `validate-config`. Found by the review; not changed here.
- **The batch document has no unknown-key check at the top level** (finding H-03). Separate surface, not changed here.

**Related:** DD-167, DD-336, DD-337, finding F-A1.


---

## DD-364 — [IMPLEMENTED] A numeric `protocol:` value that is not a number, not finite, or outside the range in which it means anything is refused when the config is read

**Date:** 2026-10-14. **Status: IMPLEMENTED.** Findings F-Y5 and F-Y6 of the 0142946 release-qualification campaign (tests Y-04 to Y-07). Changes `md_workflow_config.py` and `md_quick_config.py`; `mdp_generator.py` (frozen) is not touched.

### Problem

The loop that reads `protocol:` checks type only, and a string passes it for every key. Measured with real runs (`tests/Y-04_07/md/_rt*.yaml`): `production_length_ns: -1.0` passed `validate-config` and generated `nsteps = -500000`, which `mdrun` treats as unlimited, so the run continues until it is killed (F-Y5). `timestep_fs: 0` raised a raw `ZeroDivisionError` after 43 s and `timestep_fs: "ten"` a raw `TypeError` after 49 s, both once the system had been built (F-Y6). `temperature_k: -5` was refused only by `grompp`, also after 43 s. DD-356's frame arithmetic hides the negative length, because it returns "no usable number" for it and leaves the range check to a validator that did not exist.

### Decision

**One check, in the same config-read pass as DD-356.** `validate_protocol_numbers` runs before `refuse_short_production` in the loader (`md run`, `md prepare`, `md batch`, `validate-config`) and in the `md quick` path, which builds its config without the loader. The rule table `_PROTOCOL_NUMERIC_RULES` states each key's kind and lowest allowed value:

- Greater than zero: `production_length_ns`, `timestep_fs`, `temperature_k`, `trajectory_interval_ps`.
- Zero or more: `nvt_length_ps`, `npt_length_ps`, `pressure_bar`. Zero is a real setting for a skipped equilibration phase or an unpressurised system, so it is not refused.
- Integer, zero or more: `em_nsteps`. Integer, any sign: `seed` (GROMACS reads -1 as "draw one").

A string, a boolean, a float where an integer is required, `nan` and `inf` are refused with the key, the value found and the range expected.

**Refused at read time, not left to the engine**, because the wrong result survives: an unlimited run does not fail, it runs.

### What was checked

23 of the 34 new tests fail on `origin/main` (`83072d5`) source and pass with the change; the rest are in-range cases that must keep loading and the shipped templates. The DD-356 tests pass unchanged. The real `validate-config` command refuses the Y-04_07 probes (negative production, negative temperature, zero timestep, string numbers) with exit 1 in under a second, before any `gmx` call.

### Not done

- **`protocol.tcoupl` and `solvation.ions.positive`/`negative` are not checked.** The source holds no list of allowed values for them (`tcoupl: magic` is still refused only by `grompp` after 43 s, and `ions.positive: XX` is accepted and recorded as `XX: 0`). A list would be a second copy of GROMACS's, so it is left as a separate decision.
- **`production_length_ns` has no upper bound.**

**Related:** DD-249, DD-356, finding F-Y5, F-Y6.


---

## DD-365 — [IMPLEMENTED] `--embedding-seed` no longer overrides the YAML's `ligand_preparation.embedding_seed`

**Date:** 2026-10-14. **Status: IMPLEMENTED.** Finding F-Y4 of the 0142946 release-qualification campaign. Changes `cli/_shared_args.py`, `cli/docking.py` and `cli/run_pipeline.py`; no frozen file is touched.

### Problem

`--embedding-seed` had argparse `default=42`. `dock --config` and `run --config` forward every override-table entry whose parsed value is not `None` (DD-142), so the default was always forwarded and always replaced the YAML's own `ligand_preparation.embedding_seed`. A YAML with `embedding_seed: 7` ran with 42 and the manifest recorded 42, with no message. It is the `store_true`-shadows-YAML defect (DD-054D) again, in a scalar form.

### Decision

**The flag defaults to `None`.** An unset flag then forwards nothing and the YAML value, or `RunConfig`'s default of 42, is used. The two flags-only paths (`dock` and `run` without `--config`) construct `RunConfig` directly from the parsed arguments, so they resolve `None` to the default in one helper, `_cli_embedding_seed`, rather than each restating 42. An explicit `--embedding-seed` still wins over the YAML, as the help text of `--n-conformers` already describes for its own flag.

### What was checked

Verified through the caller's exact invocation (`CLI().parser.parse_args(["dock"|"run", "--config", ...])`, `_collect_workflow_overrides`, `load_workflow_config`): YAML 7 gives 7, nothing given gives 42, an explicit flag 3 over YAML 7 gives 3. Four of the eight new tests fail on `origin/main` (`83072d5`) source; the other four pin behaviour that must not change. The existing CLI and YAML consistency tests pass.

### Not done

- **The seed is not recorded differently.** The manifest already records the effective seed; it was recording the wrong one.

**Related:** DD-054D, DD-141, DD-142, finding F-Y4.


---

## DD-366 — [IMPLEMENTED] `interactions --config` refuses the flags it does not read, instead of ignoring them

**Date:** 2026-10-14. **Status: IMPLEMENTED.** Finding F-Y2 of the 0142946 release-qualification campaign. Changes `cli/analysis.py` and the one sentence of `docs/USAGE.md` that described the behaviour; no frozen file is touched.

### Problem

`_run_interactions_config` hands the YAML to `load_existing_docking_config` with three overrides, `overwrite`, `quiet` and `overwrite_manifest`, and reads nothing else from the command line. `-o`, `--run-manifest`, `--include-hetatm`, `--pose` and `--engine` were accepted by the parser and dropped: `interactions --config wf.yaml -o mine.csv` wrote the YAML's CSV path and exited 0, and `--pose 1-3` analysed whatever poses the YAML named. The help text and USAGE said every other flag "is ignored", which is accurate and is the defect: the run does not do what its command line says and nothing tells the user.

### Decision

**Refuse, not honour.** Honouring each flag would need a per-field merge between the command line and the YAML in a loader that has none (its own docstring calls it "a natural future enhancement"), and each field has its own rule (`--pose` has a stricter YAML grammar, `--engine` selects a read-only format). Refusing is one check, makes the wrong result impossible, and costs a user who typed the flag one edit. A flag counts as given when it is **present** on the command line: `CLI.parse` records the raw arguments and the check re-parses them with every interactions flag's default swapped for a sentinel. (The first version compared values with a bare parse and was wrong: the config path reads the YAML, never the parser defaults, so `--engine vina` over a YAML saying `engine: gnina` was ignored and not caught. An independent review found it.) The message names every such flag in one line, and it fires before the YAML is loaded. `--overwrite`, `--overwrite-manifest` and `--quiet` are the three the path reads, and stay honoured.

### What was checked

On `origin/main` (`83072d5`) source six of the first ten new tests fail: each of the five flags is refused with exit 2 before anything is loaded or run, several together are named in one message, and a bare config and the three honoured flags still reach the engine. Four more pin the review's case, a flag given with its default value (`--engine vina`, `--pose 1`, `--mode md`, `--gnina-score cnnscore`). The existing analysis-workflow, DD-183 and CLI-consistency tests pass. The real command refuses `-o other.csv --pose 1-3 --engine smina` with exit 2 and one line.

### Not done

- **The other YAML-driven commands were not audited** for the same drop.

**Related:** DD-053, DD-142, finding F-Y2.


---

## DD-367 — [IMPLEMENTED] The ligand-site ownership check compares the residue name as the PDB format carries it, so the OpenFF route's `MOL0` is found

**Date:** 2026-10-14. **Status: IMPLEMENTED.** Finding F-M1 of the 0142946 release-qualification campaign (test M-02). Changes `trajectory_interactions.py` only; no frozen file is touched.

### Problem

On the OpenFF route the ligand residue is named `MOL0` (Interchange). `trajectory_interactions` writes each frame to a PDB for PLIP, and the PDB residue-name field is three characters wide, so PLIP saw `MOL` and keyed its site `MOL:X:164`. `_ligand_own_sites` (DD-238) compared the key's name with the full topology name `MOL0`, found no site, and the check that refuses to score a dataset that is not the ligand's own site stopped the run: MD completed, analysis exited 1 with `PLIP reported 1 binding site(s) but none for the ligand residue 'MOL0'`. The shipped `md_standard.yaml` with only `force_field.openff.enabled: true` reproduced it on 3HTB/JZ4. `docs/CROSS_ECOSYSTEM_CONSISTENCY.md` records `MOL0` working earlier, so this is a regression of the DD-238/DD-271..276 ownership check, not a long-standing gap.

### Decision

**Compare on the name the PDB can carry.** `_ligand_own_sites` truncates the topology name to the PDB field width before comparing with PLIP's key; the refusal message prints both forms. The check stays: a PLIP site that is not the ligand's still stops the run, and no path falls back to "every site". The topology name is not changed, because it is the name GROMACS and MDAnalysis use and the trajectory selections depend on it.

**The other consumers were checked.** `ligand_residue_name` also feeds the `resname` selection of the prepared trajectory, the structural analysis, the report and the OpenMM preparation; all of them read the topology or the GRO/PSF, which keep the full name, and none passes through the PDB field. PLIP's key is the only place the truncated name appears. The non-MD PLIP callers (DD-276) take the name from the user, and a four-character name there (`--ligand-resname MOL0` against a file MDAnalysis wrote) is still refused loudly because no site matches; it was not changed.

### What was checked

The premise is a test, and the review corrected my first version of it: MDAnalysis's writer keeps all four characters of `MOL0` (the fourth spills into the chain column), and it is the reader, Open Babel, that returns `MOL`; the test reads a `MOL0` line through Open Babel. One of the seven new tests fails on `origin/main` (`83072d5`) source (the four-character selection); the rest pin names of three characters or fewer, no match, and no ligand name.

End to end (added with DD-368, after the fix): the shipped `md_standard.yaml` with only `force_field.openff.enabled: true` on 3HTB/JZ4, run with the fixed source (`--threads 8`, 2 ps NVT, 2 ps NPT, 4 ps production), completes all six stages and analysis, where it exited 1 before. `frame_interactions.csv` holds 36 rows and `interaction_occupancy.csv` 11, the first being `A:GLN102` hydrogen bond at 1.0 and `A:LEU84` hydrophobic at 1.0. The OpenFF route on FOL was not re-run.

### Not done

- **Residues sharing a three-character prefix are not told apart** (a ligand `MOL0` and a hetero residue `MOL`, or a second Interchange molecule `MOL1`): their sites are merged into the ligand's where the old check refused. The key carries nothing else to separate them, and refusing on more than one match would also refuse a ligand present in several copies. Raised by the review, not changed.

**Related:** DD-238, DD-271 to DD-276, finding F-M1.


---

## DD-368 — [IMPLEMENTED] A ligand reference with two-dimensional coordinates is refused when it is read

**Date:** 2026-10-14. **Status: IMPLEMENTED.** Finding F-C2 of the 0142946 release-qualification campaign (tests C-06, M-01f). Changes `ligand_chemistry_restoration.py` only; no frozen file is touched.

### Problem

`prepare-complex` with a reference SDF whose atoms all sit at z = 0 (a 2D drawing, tested on E20 and JZ4) exited 0 with ligand hydrogens 1.3 to 1.4 A from heavy atoms that are not their parents and the stereocentre's 3D parity inverted. The reference is the chemistry source and the hydrogens and parity are taken from its frame, and a 2D file has wedge bonds where a geometry should be. On the MD path the damage is smaller: energy minimisation repaired it on FOL (stereo parity matched the reference after EM; one anomalous hydrogen after EM, none after MD), a single system. It is still a wrong starting structure disclosed nowhere, so the refusal covers both paths.

### Decision

**Refuse in the one place a reference is read.** `load_reference_chemistry` (the single reader for `.sdf`, `.mol` and `.mol2`, used by `prepare-complex` and the MD preparation) raises `LigandDetectionError` when the reference has atoms and every z is 0 (within 1e-6 A), naming the file and saying how to get a 3D one. The test is the coordinates, not the file's dimension tag, because a 2D export can be tagged `3D`; a reference with no conformer at all is left alone. Embedding a 3D conformer for the user was rejected: it would invent a geometry that the researcher designated no source for.

**Two fixtures were flat by accident.** `test_heavy_atom_only_charged_reference_is_accepted` built its reference with `Compute2DCoords`, and `test_restoration_preserves_heavy_atom_metadata` used a three-atom chain with z = 0. Neither is about dimensionality, and both now use 3D coordinates.

### What was checked

Three of the four new tests fail on `origin/main` (`83072d5`) source: a 2D reference with and without hydrogens, and one tagged `3D`; a 3D reference with and without hydrogens still loads. The full fast suite was run: before the two fixtures were changed, five tests failed, all of them these flat fixtures.

### Not done

- **A genuinely planar molecule whose exported z values are all exactly 0 is refused too** (benzene lying in the xy plane). Such a file carries a usable geometry; it is refused anyway because a 2D drawing cannot be told from it by coordinates alone. The message names the cause, and a z offset of any size passes.
- **F-C1** (hydrogens on the wrong face for docked poses, `build --mode md`) is a different defect: its references are 3D.

**Related:** DD-087, DD-209, DD-257, finding F-C2.


---

## DD-369 — [IMPLEMENTED] `fingerprint` refused every `run` dataset that recorded a failed or filtered compound, because it read the blank pose `run` writes for a compound that never docked as a malformed value

**Date:** 2026-10-14. **Status: IMPLEMENTED.** Branch `fix/fingerprint-blank-pose-rows`, from `origin/main` `83072d5`. Changes `fingerprint_dataset.py` and `fingerprint_engine.py`. No frozen file is touched; the writer side (`run_engine/`, frozen execution code) is unchanged.

### Problem

`run` and `dock` write one `interactions.summary.csv` row per compound. A compound that never produced a pose has `pose` blank: every per-compound failure (`run_engine/pipeline.py`, `_log_and_build_failure`, `pose=None`) and every pre-docking filter rejection (`run_engine/coordinator.py`, property, ADMET and structural-alert filters, status `filtered`). `build_fingerprints` parsed every summary row's pose as an integer before looking at its status, so a single such row made it raise `Malformed pose value '' for identifier '<id>'`. Everything that reads a dataset through it inherits the refusal: `dock2md fingerprint`, and on PR #388 `dock2md export-dataset` (DD-362).

Found live, not by reading: a 100-compound AChE run (`chembl retrieve` → `run`, 4EY7, Vina, `/mnt/d/Research_works/Dock2MD/Claude/experiments/dd362_live_export_2026-10-14/`) had one compound fail at `docking_execution`; `export-dataset` and `fingerprint` both exited 1 on the finished dataset, with 99 good compounds in it. Since failures are routine in a screen and `run` deliberately never aborts on one, the reader refused the normal case. It went unnoticed because the existing failure-isolation test (`test_failure_isolation.py`) goes through `interactions`, which records a failure with pose 1, and the unit tests build every failed row with a pose.

A second reader had the same assumption: the reference-status lookup in `FingerprintEngine.run` called `int(row["pose"])` on every summary row with the reference's identifier, so a poseless row for that identifier (a duplicated library entry that failed) raised a raw `ValueError` with a traceback.

### Decision

**The reader accepts the blank pose exactly where the writer means "no pose", and nowhere else.** A summary row whose pose is blank or whitespace and whose status is `failed`, `gated`, `filtered` or `docked` (the four statuses `build_fingerprints` already excludes from every fingerprint population) is reported as failed, in summary-file order, with no (identifier, pose) identity. Everything else is unchanged:

- A blank pose on `ok`, `zero_interactions` or an unknown status is still `Malformed pose value`. Those rows need a pose.
- An interaction row for a compound whose only summary row is poseless is still refused as having no summary entry.
- A poseless `gated`/`filtered`/`docked` row that carries score provenance is still refused; the check moves into `_refuse_terminal_score`, shared by the posed and poseless paths, so there is one copy of the rule.
- Two poseless rows for one identifier are both reported. Without a pose there is no identity to collide on, and each is a separate library candidate (DD-045 flags a duplicated identifier, never drops it).

The reference lookup skips poseless rows. The "Excluded from fingerprints" warning prints `pose (none)` for them instead of `pose ,`.

The writer is not changed. A blank pose is the true value for a compound that never docked, and `export-dataset` already expects it (`model_dataset.py` reads `pose or 0`). Writing a placeholder pose would have invented one.

### What was checked

`tests/unit/test_dd369_blank_pose_summary_rows.py` (10 cases) and `tests/integration/test_dd369_fingerprint_cli_poseless_rows.py` (2, through the `dock2md fingerprint` CLI on files written with the package's own `FIELDNAMES`). On the unfixed tree 7 of the 10 unit cases and both CLI cases fail with the live error; the 3 that pass are the refusals that must not change. The reference-lookup CLI case was also run with only the `fingerprint_engine.py` guard removed: it fails with the raw `ValueError`. Fast suite on this branch (`PYTHONPATH` = its `src`, `-n 4`): 6,119 passed, 28 skipped, 0 failed. The slow tier was not run; no slow test reads a poseless summary.

### Not done

- **Other summary readers were checked by search only.** `grep` for integer parses of a summary pose finds only these two sites; `rank` and `screen` were not exercised on a poseless dataset.
- **The live dataset is re-exported on PR #388**, which carries DD-362; it is not reproduced here.

**Related:** DD-024, DD-045, DD-058D, DD-340, DD-362.


---

## DD-370 — [IMPLEMENTED] Specification, written before any computation, of a test of whether docking-interaction features predict AChE activity beyond the ligand's own structure; how its result will be read is fixed here

**Date:** 2026-10-14. **Status: IMPLEMENTED as a specification.** This entry was committed and pushed before the compound set below was docked and before any model was trained on any Dock2MD interaction data; results go in an evidence entry (`EV-BENCH-265`, planned) and this entry is not edited afterwards. **Label: PRE-SPECIFIED, EXPLORATORY, ONE TARGET.** Pre-specified means only that this document precedes the computation, which the commit history shows; it is not pre-registered (DD-197). Disclosure: the files of a 100-compound export of the same target (`EV-BENCH-264`) had been opened to check identifiers and labels; no model, AUC or class-wise feature statistic was computed from them, and their compounds are a subset of the set below.

### Question

DD-361/362 turn a docking run into a feature matrix a model can be trained on. Whether those features carry information about activity that the ligand's own 2D structure does not is unknown (DD-362, "Not done"). The remaining steps of that arc (an MD-occupancy join, a pharmacophore file) are worth building only if they do. Primary question: on one target, does adding the interaction fingerprint to ECFP4 improve a classifier that separates potent actives from measured inactives, under a split that does not reward memorising chemical series?

### Compound set

- **Source:** the `chembl retrieve` output of `EV-BENCH-264`, unchanged: CHEMBL220 (human AChE), ChEMBL_37, actives with pChEMBL at or above 8.5 (IC50/Ki, relation `=`, assay type B, confidence 9, quality filters on), measured inactives at or above 10 µM, discordant compounds excluded from both. `CHEMBL220_chembl.sdf` has 205 records, `CHEMBL220_chembl_inactives.sdf` 1,420.
- **Selection:** all 205 actives, and 205 inactives drawn uniformly without replacement from the 1,420 by `random.Random(20261014).sample` over record indices, kept in file order. Records are copied byte-for-byte (`benchmark/model_baseline/dd370_baseline.py select`). The 1:1 ratio is a choice for statistical power on a fixed docking budget, not a claim about screening prevalence.
- **Labels:** `export-dataset --actives --inactives` with the full, unedited metadata CSVs; a row enters the analysis only if it is in the feature matrix (status `ok` or `zero_interactions`) and labelled `active` or `inactive`. Excluded rows are counted by reason and class and reported.

### Docking and export

The `EV-BENCH-264` workflow unchanged (copy of `workflow_standard.yaml`; receptor `validation/systems/VAL-010_4EY7_E20/inputs/complex_generic.pdb`; `autobox_receptor` on `A:E20:604`, padding 4 Å; Vina, exhaustiveness 8, `num_modes` 9, pose 1 analysed; `workers: 8`), with two scheduling settings that change no docking input: `--prepare-batch-size 1` (DD-126's compatibility mode; byte-identical prepared files by DD-126 invariant I-1), used because of the chunking defect recorded as REL-QUAL F-R1, so that results are written per compound and the run can resume; and `docking.timeout: 1800` seconds per compound, so that one pathological ligand cannot hold the run (F-R3). A compound that times out or fails is a per-compound failure, excluded from every arm; failures are reported by class, and if their class split differs from the set's, that is stated as a possible bias. Docking is not seeded (REL-QUAL F-D6); one run is made and used.

### Arms (features), model and split

- **L:** ECFP4 from the ChEMBL canonical SMILES in `compounds.csv`: RDKit Morgan, radius 2, 2,048 bits, bit vector, no chirality.
- **I:** the binary interaction matrix `features_binary.csv` of the export, columns as written (the observed vocabulary of this dataset, derived without labels).
- **LI:** L and I concatenated.
- **D:** the Vina score of the analysed pose (one column).
- **H:** RDKit heavy-atom count of the same SMILES (one column). D and H are there because a docked ligand's contact count grows with its size, and size and docking score alone may separate the classes.
- **Model, every arm:** `RandomForestClassifier(n_estimators=500, max_features="sqrt", min_samples_leaf=1, class_weight=None)`, scikit-learn defaults otherwise, `random_state = 1000 × repeat + fold`. No tuning, no feature selection, no scaling.
- **Split:** `StratifiedGroupKFold(n_splits=5, shuffle=True)`, repeated 5 times with `random_state` 20261014 to 20261018; groups are Bemis-Murcko scaffolds of the same SMILES (`MurckoScaffoldSmiles`, no chirality); an acyclic compound is its own group. Every arm sees the same 25 train/test splits. A test or training fold without both classes stops the analysis; the seeds are not changed to avoid it.
- **Metric:** ROC-AUC of the predicted probability on each test fold.

### Statistics

For each arm, the mean of the 25 fold AUCs; for each contrast, the mean of the 25 paired per-fold differences. The 95% interval and two-sided p use the corrected repeated cross-validation variance (Nadeau and Bengio 2003; Bouckaert and Frank 2004): variance of the 25 values times (1/25 + n_test/n_train), t with 24 degrees of freedom. Contrasts, delta = first minus second: **LI − L (primary)**; I − L, I − D, I − H, L − D (secondary, descriptive). Alpha 0.05 for the primary contrast only; secondary p values are descriptive and not corrected.

### Validation before the result is read

1. **Label-scrambled control:** labels permuted once (`random.Random(20261099)`), arms I and L run through one repeat of the same split; each AUC interval must contain 0.5. If not, the pipeline leaks and the work stops and is reported; the real result is not read.
2. Every analysed compound's SMILES parses in RDKit, and the analysed identifiers are exactly the export's in-matrix labelled ones.
3. The script was smoke-tested on synthetic data with a signal planted in I only before this entry (it recovered I and LI above L, and the scrambled control was at 0.5); it was not run on any real interaction data before this entry was committed.

### How the result will be read (fixed now)

1. **Ceiling.** If arm L's mean AUC is 0.95 or higher, the reading is "ECFP4 already separates these actives from these inactives; this set cannot show what interaction features add", whatever the delta. The question is then unanswered, not answered no.
2. **LI − L, interval excludes 0, mean positive:** "evidence, on this AChE set under a scaffold split, that docking-interaction features add to ECFP4". This licenses continuing the DD-361/362 arc (MD occupancy, pharmacophore output) on this evidence, and nothing broader: one target, one engine, one receptor structure, potent-versus-inactive classification.
3. **LI − L, interval contains 0:** "no evidence that the interaction features add to ECFP4 on this set". Absence of evidence, not equivalence; no margin is specified and none is claimed. The arc's next steps are then not justified by this result; what to test next (a harder set, another target, a series-internal potency task) is the owner's decision.
4. **LI − L, interval excludes 0, mean negative:** adding the interaction features makes the classifier worse here.
5. **Secondary.** I − L says whether interactions alone rival the ligand's structure; I − D and I − H whether the interaction matrix is more than docking score or size. If I − H's interval contains 0 while I is above chance, the reading is "I's signal is not shown to exceed what size alone gives". L − D compares structure with docking score.

Whatever the outcome, it is reported with the same prominence, with all five arms' AUCs and the per-fold table, the label "pre-specified, exploratory, one target", and no statement about prospective performance or other targets. No threshold, seed, parameter, arm or analysis choice may change after the result is seen; a change is recorded as a deviation.

### Not done by this entry

Nothing is computed by this entry. Not tested here: other targets, engines or receptor structures; graded (DD-179) features; atom-resolved keys; poses beyond the first; any other model, fingerprint or tuning; regression on pChEMBL; decoys instead of measured inactives; prevalence other than 1:1. Not controlled: actives and inactives may come largely from different publications and assay campaigns, so any arm can partly learn the source rather than activity; the scaffold split removes shared series between train and test, not shared sources, and no document-grouped split is run.

**Related:** DD-161, DD-197, DD-288, DD-359, DD-361, DD-362, DD-369, DD-126, `EV-BENCH-264`, `EV-BENCH-265` (planned).

### Result, 2026-10-16 (`EV-BENCH-265`)

The test was run as specified. Across 399 compounds (200 active, 199 inactive, 271 scaffolds), LI − L = −0.007 (95% interval −0.026 to +0.013, p 0.49). The scrambled-label control passed and the ceiling rule was not reached (L 0.904). The reading is rule 3: **no evidence that the interaction features add to ECFP4 on this set.** This is absence of evidence, not equivalence. The arc's next steps are not justified by this result, and what to test next is the owner's decision. Interactions alone (I 0.717) are not shown to exceed what heavy-atom count gives (H 0.701; I − H +0.016, interval −0.061 to +0.093).

There were three deviations, each recorded in `EV-BENCH-265`. The host's memory guard stopped the first docking invocation, which was resumed with the owner's approval. The resume re-attempted 6 first-pass failures, as DD-058E designs, and two of them then docked. The export's failure count was inflated by a summary-reader defect, which is filed as DD-378 and does not touch the analysed rows. No threshold, seed, parameter, arm or analysis choice was changed after the result was seen.

**Related (added):** DD-378, `EV-BENCH-265`.

### Owner decision, 2026-10-16: the arc continues as a capability

Rule 3 left the next step to the owner. The owner directed that the DD-361/362 arc continue to its planned feature: MD occupancy columns in `export-dataset`, then a pharmacophore query file. That is a decision to build those capabilities, not a reading of this result. No document, card or help text may cite DD-370 as evidence that interaction features, docked or MD-derived, improve activity prediction. Whether MD occupancy adds what the docked pose did not is a separate question, which would need its own pre-specified test.

### Record note, 2026-10-16 (PR #395 review)

The sections after **Related** are appended. The specification above them is byte-identical to `c198362`, which is what "not edited afterwards" refers to. The review found two more deviations, now recorded in `EV-BENCH-265` as (4) and (5). Five compounds that finished in the first invocation were not saved and were docked again on the resume (REL-QUAL-0142946 F-R6). The two compounds that docked on the resume, deviation (2), had first timed out while the host was loaded, so which compounds time out depends on the host. The re-docked five would have been analysed either way, only with first-pass poses. No threshold or analysis choice changes.


---

## DD-371 — [IMPLEMENTED] An OpenMM resume cuts the trajectory and state table back to the checkpoint before it appends, and a stage whose output is not the plan's fails

**Date:** 2026-10-15. **Status: IMPLEMENTED.** Finding F-O1 of the 0142946 release-qualification campaign (tests O-03 on the CPU platform, CL-02 on a Colab T4). Changes `openmm_backend.py` only. OpenMM is the experimental engine; GROMACS is not affected (G-04 passed with 301 unique frames).

### Problem

`md run --resume` after a kill during production, with at least two checkpoints written, exited 0 with a trajectory and state table that repeat output. `Simulation.loadCheckpoint` restores `currentStep` to the last checkpoint (3000 in the campaign), but `production.dcd` and `production.state.csv` had been written continuously and held output up to the kill (step 4000). The reporters were reopened with `append=True` and wrote steps 3500 and 4000 a second time. A 40-frame plan ended with 42 frames (202 against 200 on the T4), and the state table's steps ran 3000, 3500, 4000, 3500, 4000. DCD carries no time, so MDAnalysis assigned a monotonic one and analysis succeeded on the discontinuous trajectory: the wrong result is a correct-looking one. The code's comment said `append=resumed` was "confirmed empirically" to continue the file correctly; that held only when the kill left no output past the last checkpoint.

### Decision

**Truncate to the checkpoint, then append.** On a resumed production, `_truncate_dcd_to_frames` cuts the DCD to the `currentStep // report_interval` frames the checkpoint covers, and `_truncate_state_table_to_step` drops the state rows after `currentStep`. The DCD is cut in place, byte for byte in the layout `openmm.app.DCDFile` writes (header, then fixed-size frames, with the frame count patched at offset 8), so OpenMM's own append logic continues the file it would have continued. The frame count is taken from the file's size, not the header, because a process killed inside a write leaves the header one ahead of a partial frame; the partial frame is cut with the rest. A trajectory that holds fewer frames than the checkpoint covers is refused: it is behind the checkpoint and cannot be continued honestly.

**A continuity check after every stage but EM.** `_check_stage_continuity` requires the trajectory to hold exactly `nsteps // report_interval` whole frames and the state table's steps to strictly increase, and raises `SimulationError` otherwise, which marks the stage failed through the existing handler. This guards the next unknown cause of the same symptom, not only this one. Refusing `--resume` for OpenMM production was the other option; truncation was chosen because it keeps the capability and the check makes a wrong continuation fail loudly.

### What was checked

Thirteen unit tests use a real three-particle OpenMM system on the CPU platform with the same two reporters, periodic and not, killed at three points: without the fix a resume reproduces the campaign's picture (more frames than planned, non-monotonic steps, and the continuity check refuses it); with it the file holds exactly the planned frames, steps strictly increase to the last, MDAnalysis reads it, a torn trailing frame is cut, and a trajectory behind the checkpoint is refused.

The campaign's own repro, run with this source (`tests/O-03`, 3HTB/JZ4, GAFF2, `checkpoint_interval_steps: 1500`, `state_report_interval_steps: 500`, 40 ps production, SIGKILL after the ninth state row, then `md run --resume`): the resume exits 0 and `production.dcd` holds **40 frames** (the plan's; 42 before) and `production.state.csv` holds 40 rows at steps 500 to 20000, strictly increasing (before: repeated 3500 and 4000). The kill left 8 data rows and the resume continued from the checkpoint. The CUDA case (CL-02) was not re-run; the code path is the same.

### Found by review and by the slow tier, fixed here

The first version of the continuity check failed a normal, non-resumed production shorter than one trajectory interval: `DCDReporter` opens a 0-byte file and writes its header only at the first report, so `_dcd_layout` raised "not a DCD file" although zero frames were expected. The slow integration tests (0.02 ps production with the 10 ps default interval) hit it and an independent review predicted it; the CLI is shielded by DD-356, direct backend callers are not. A zero-frame plan with an absent or empty file is now continuous. A resume killed before the first frame leaves an empty file and now starts the trajectory afresh instead of appending to it. The review also found that the unit tests exercised the helpers but not their wiring; three tests now call the backend's own stage runner on a killed run (and fail with the truncation calls removed, checked), and a stale comment that called `append=resumed` safe as it stood was corrected.

### Not done

- **A resume inside NVT/NPT is covered only by the existing slow test** (`test_interrupted_nvt_resumes_from_real_partial_checkpoint`); the state-table truncation and the continuity check run for those stages too, but the trajectory is production's alone. EM has no continuity check.
- **The step-0 position of the DCD header's last-step field is not rewritten** by the truncation; OpenMM rewrites it on the next frame.
- **No analysis change.** An existing run directory that already holds a duplicated trajectory is not detected afterwards; it fails the continuity check only if it is resumed again.

**Related:** DD-076, DD-133, DD-306, finding F-O1.


---

## DD-372 — [IMPLEMENTED] `run` exits with an error when every compound it processed failed

**Date:** 2026-10-15. **Status: IMPLEMENTED.** Finding F-D4 of the 0142946 release-qualification campaign (test D-09). Changes `run_engine/coordinator.py`; no frozen file is touched.

### Problem

With a fake `vina` that exited 1, wrote nothing, wrote junk or wrote a truncated file, `dock2md run` exited 0 for every one: stderr carried a warning per compound and "0 ranked", the manifest's funnel had no failure count, and the generated methods text still described docking, reconstruction and PLIP. `interactions` (DD-331) and `batch` (DD-263, DD-278) already treat "everything failed" as a failed command, so `run && next_stage` advanced on a run that produced nothing. The per-compound failures were recorded faithfully in `interactions.summary.csv`, and no wrong row was written; the defect is the exit code.

### Decision

**The same rule, from the same tally.** `InteractionDatasetWriter` already counts `summarized` and `succeeded` rows (DD-331; "succeeded" means the status is not `failed`, so a compound filtered before docking, gated by its score or analysed to `zero_interactions` is not a failure). `run` calls `refuse_if_nothing_succeeded(writer, resuming=...)` last, after the manifest, `PROVENANCE.md` and the resume fingerprint have been written, so every artifact exists exactly as before and only the exit code changes, as in DD-331. A run in which everything was filtered, or nothing was discovered, is not refused.

**A resumed run is not judged.** Its writer's tally holds only the compounds that invocation re-attempted; the earlier invocation's successes are in the file but not in the count, so a resume whose remaining compounds all fail again would be reported as a run that produced nothing.

**Six tests pinned the old behaviour by accident.** Fake runs in `test_admet_prediction_pipeline`, `test_property_filter_pipeline` and `test_run_engine_resume_orchestration` fail every compound (the receptor file is never written) while testing something else (funnel counts, resume semantics, the manifest). They now expect the error and keep their original assertions.

**`dock` gets it too.** `dock` calls the same engine, so an all-failed `dock` now reports this message (naming no command) instead of its own `dock: 0 of N ligand(s) were successfully docked`; the exit code was already 1 there.

### What was checked

Two of the four new tests fail on `origin/main` source: an all-failed run raises and still writes its summary with both `failed` rows; one failure among gated compounds, and an all-gated run, do not raise; the helper ignores an empty run and a resumed one.

### Not done

- **An all-failed run is still stamped complete, so re-running it needs `overwrite`.** It was before (it exited 0); an independent review suggested raising before the stamp so the natural retry resumes. `_prior_run_completed` also accepts the manifest as completion evidence, so that needs the manifest withheld or the resume classification changed, which is resume machinery and not this finding. Open decision for the owner.
- **The manifest's funnel still has no docking-failure count, and the methods text still describes the stages as run.** Those are the other two thirds of F-D4; the failed rows in the summary CSV remain the only record of how many failed.
- **`run` on the process pool (`workers > 1`) was not run end to end with every compound failing**; it shares `_apply_result` and the same writer.

**Related:** DD-263, DD-278, DD-331, finding F-D4.


---

## DD-373 — [IMPLEMENTED] An unusable matplotlib backend no longer aborts a finished run

**Date:** 2026-10-15. **Status: IMPLEMENTED.** Finding F-K2 of the 0142946 release-qualification campaign (test CL-03, Colab). Changes `analysis_figures.py` only.

### Problem

`write_analysis_figures` guards its matplotlib import against `ImportError` only. On Colab, where a misconfigured `MPLBACKEND` makes the import or the backend selection raise something else, `md run` exited 1 after the simulation and the analysis CSVs had completed; a resume with a valid backend recovered it with MD skipped. DD-313 intends figures to be best-effort ("a figure that cannot be drawn must never fail a finished simulation, but it is reported, not swallowed"), and every other undrawable figure honours that through the `failed` mapping.

### Decision

Any exception other than `ImportError` from the import and backend selection is returned as `({}, {"figures": "matplotlib is unusable (<type>: <message>)"})`, which `md_run_orchestrator` already logs as a warning. A missing matplotlib stays silent, as documented (it is an optional dependency of the MD extras). The frozen orchestrator is not touched. The exact Colab failure was not reproduced; the test makes `matplotlib.use` raise, which is the same call site.

**Related:** DD-313, finding F-K2.


---

## DD-374 — [IMPLEMENTED] The receptor-side heteroatom strip message no longer reads as the ligand being dropped

**Date:** 2026-10-15. **Status: IMPLEMENTED.** Finding F-K5 of the 0142946 release-qualification campaign (test CL-03). Changes `md_receptor_extraction.py` (a log message) only.

### Problem

Deriving the protein-only receptor from a complex whose ligand is a `HETATM` residue logs `Stripping heteroatom residue JZ4 A:167 (30 atoms) -- not a force-field-supported ion and not parameterized`. The ligand is stripped from the receptor on purpose and re-added from the pose, but the message does not say so, and the receptor derivation cannot tell a docked ligand from any other heteroatom when no ligand name is passed (the default convention), so the line cannot be made conditional.

### Decision

The message says what is being derived and what happens in the ligand case: `... from the receptor -- not a force-field-supported ion and not parameterized here. (If this is the docked ligand, it is re-added from the pose.)`. Level and condition are unchanged. Passing the ligand name into the derivation, which would let the line be suppressed for the ligand, needs the frozen `md_run_orchestrator.py` and `md_prepare_orchestrator.py` callers and is not done.

**Related:** DD-210, finding F-K5.


## DD-375 — [IMPLEMENTED] `CoordinateTransfer` places the ligand's hydrogens from the pose, and refuses a hydrogen inside the heavy-atom tripod

**Date:** 2026-10-16. **Status: IMPLEMENTED.** Finding F-C1 of the 0142946 release-qualification campaign (test C-03). Changes `chemistry.py` (`CoordinateTransfer`, two new functions). No frozen file.

### Problem

`CoordinateTransfer.transfer()` sets each mapped atom to its docking-pose coordinates. A hydrogen is not in the mapping, so it kept the reference conformer's coordinates, which are in another frame. `HydrogenOptimizer` then fixed the heavy atoms and ran 200 MMFF steps on hydrogens that were nowhere near their parents. On all nine docked RIT poses of VAL-006 (`build --mode md`), one to three of four stereocentres had the hydrogen on the same side as the three heavy neighbours, 1.45 to 1.5 A from two heavy atoms, with exit 0 and only an MMFF "did not fully converge" warning. Heavy atoms were exact, so DD-242's declared-stereochemistry check, which judges a hydrogen-stripped copy, passed. FOL and ETS passed by luck of a reference conformer close to the pose. The same function serves `interactions --mode md`, so the wrong geometry reaches PLIP too.

### Decision

After the DD-242 check, `replace_unmapped_hydrogens` rebuilds every hydrogen bound to a mapped heavy atom from that atom's neighbours (`AddHs(addCoords=True)` on a copy without those hydrogens). Atom order, names and bonds are untouched, only coordinates move. A hydrogen the pose itself carries (a docking engine's polar hydrogens) is mapped and kept. The parent is told to expect exactly the hydrogens removed (RDKit's valence-based count gives none for a neutral aromatic nitrogen, `[nH]`, which the review of this PR found left the N-H in the reference frame for indole, tetrazole, uracil and pyridones). A parent whose hydrogens still do not come back in the same number is left as it was and logged, and the bond-length check refuses the result. `verify_hydrogen_geometry` then refuses any hydrogen on a mapped parent whose bond to the parent is outside 0.9 to 1.45 A (a hydrogen the rebuild missed stays in the reference frame, far away) or that is closer than 1.6 A to a heavy atom it is not bonded to (sound geometry is above 1.9 A; the qualification poses were at 1.45 to 1.5 A) with a `CoordinateTransferError`, so a failure of the rebuild cannot be silent either. A heavy atom left unmapped keeps its reference coordinates; that mixed frame is not judged here.

Which rebuilt position goes to which hydrogen of one atom is taken from the reference: for an atom with two heavy neighbours the signed volume (neighbour 1, neighbour 2, H) of the reference conformer decides, so the two hydrogens of a CH2 are not exchanged. A methyl or amine hydrogen, equivalent by rotation, is taken in index order. On the CID 3152 fixture this changes the `build` output by 10 hydrogen lines (same coordinate set, exchanged within a parent atom: four ring CH2 pairs and one methoxy methyl pair); for the CH2 checked (C6) the old output had the prochiral pair exchanged relative to the reference and the new one matches it. `test_standalone_build_output_md5` is updated with the line-by-line account in its docstring.

### Evidence

The new test builds a reference and a pose from two conformers of a three-centre molecule; with the rebuild disabled it fails (a hydrogen 5.47 A from its parent). The real command on the nine RIT poses of the qualification, run from this branch: the independent `pdb_ligand_stereo.py` reads the stereo of all 9 outputs as equal to the reference (they were 9/9 unequal); FOL and ETS still match. Not measured: the effect on PLIP fingerprints or MD of poses built before this change.

**Related:** DD-217, DD-242, finding F-C1 (F-C2 was the 2D-reference form, DD-368).

### Addendum (2026-10-16): scope of the results built before this change

The defect is in every path that rebuilds a pose through `BuildEngine` and `CoordinateTransfer`: `build`, `dock`, `run`, `interactions --mode md`, the redocking validator, and the MD PDBQT-plus-companion input (`ligand_preparer.py`). Heavy-atom results (RMSD, docking scores, rankings) are unaffected. Results that use hydrogen positions (donor-hydrogen contacts, MD started from such a complex) may be, and are to be treated as superseded until rebuilt; the effect on fingerprints was not measured. Complexes that `md run` builds from a crystal or other experimental pose place their hydrogens with `AddHs` and do not use this path. Checked read-only with the qualification's `pdb_ligand_stereo.py` (EV-BENCH-266): the VAL-006 corpus `prepared_complex.pdb` matches the reference stereo; the stored VAL-006 redocking output does not for four of nine poses. No frozen record was edited.

## DD-376 — [IMPLEMENTED] The ligand's PLIP site is refused when more than one site carries its residue name

**Date:** 2026-10-16. **Status: IMPLEMENTED.** Known gap from the review of DD-367 (PR #391). Changes `trajectory_interactions.py` (`_ligand_own_sites`). No frozen file.

### Problem

DD-367 compares the ligand's residue name cut to the three characters a PDB file holds, so an OpenFF `MOL0` selects PLIP sites keyed `MOL:...`. Every key whose name matches was kept. A hetero residue named `MOL` beside the ligand would give two sites, and both were summed into one fingerprint with no sign of it. The caller refused only when no site matched. Not seen on a real input; the OpenFF route names its ligand `MOL0` and receptor heteroatoms are stripped, so it needs a receptor residue called `MOL`.

### Decision

`_ligand_own_sites` raises `AnalysisError` when more than one site matches, naming the ligand's topology name, the name as PLIP sees it and the matching keys. A merged fingerprint is a wrong result that survives, so it is a refusal. One matching site, none (the existing caller check), and an apo trajectory are unchanged. A second ligand of the same name would be refused too; Dock2MD's MD path has one ligand residue per system.

**Related:** DD-238, DD-367.


## DD-377 — [IMPLEMENTED] A missing production trajectory is no longer blamed on `trajectory_interval_ps` alone

**Date:** 2026-10-16. **Status: IMPLEMENTED.** The message half of finding F-G2 of the 0142946 release-qualification campaign (test G-05). Changes `trajectory_preparation.py` and `openmm_trajectory_preparation.py` (error text). No frozen file; the execution and resume code that causes F-G2 is not touched.

### Problem

`md run --resume` trusts the ledger's "completed" and does not re-check a stage's files. With `production.xtc` removed it skipped MD in 0.1 s and analysis then failed with "wrote no '.xtc' -- its ExecutionPlan settings must include 'trajectory_interval_ps'", although the interval was set. The message named one cause for a condition with two.

### Decision

The message states that the stage is recorded as completed, and names both causes: the file was removed or moved after the run (and a resume does not re-check files), or the run wrote none, which needs `trajectory_interval_ps`. The exception type and condition are unchanged. Making a stage count as complete only when its files exist, and having `--resume` refuse when they do not, is the frozen-infrastructure half of F-G2 and waits for the owner.

**Related:** DD-356, finding F-G2 (F-G1).


---

## DD-378 — [IMPLEMENTED] Every reader of `interactions.summary.csv` counted a compound that failed and then docked on `--resume` as failed too, and a compound that failed twice as two failures

**Date:** 2026-10-16. **Status: IMPLEMENTED.** Branch `fix/summary-superseded-failed-rows`, stacked on DD-369's `fix/fingerprint-blank-pose-rows` (`f8e34fa`), which edits the lines next to this fix.

### Problem

The summary is also `run`'s resume ledger (DD-058E decision 3), and it is only appended to. `--resume` re-attempts every `failed` compound (decision 10) and appends the new outcome. The earlier `failed` row stays in the file, so after a resume one compound can have two rows: a `failed` row and an `ok` row, or two `failed` rows. DD-058E fixes how resume reads the file and says nothing about the other readers. All of them read every row as an outcome.

Found live on the DD-370 run, 410 AChE compounds docked into 4EY7 with Vina. A host memory guard stopped the first invocation with 116 compounds checkpointed. The `--resume always` invocation re-attempted that pass's 6 failures. Two of them docked, and four failed again. The summary ended with 416 rows for 410 compounds. `export-dataset` (DD-362) then wrote 416 rows to `compounds.csv` and a dataset card reading `Status: {"failed": 17, "ok": 399}`, but only 11 compounds had failed. CHEMBL243056 and CHEMBL243062 appeared as both failed and ok. `fingerprint` logged the same overcount ("3 failed compound/pose skipped" for one failed compound in the new CLI test, on `f8e34fa`). The feature matrices and the ranking were right, because they read only `ok` rows, or `ranking_state.jsonl`.

### Decision

The fix is in the readers, not in `run`. Rewriting the ledger on resume would change the frozen execution path (CLAUDE.md §5) and its crash-tolerance rules (DD-058E decisions 4 and 7). The shared reader `fingerprint_dataset.read_summary_rows` now drops a `failed` row when a later row has the same `candidate_index`, because the later row is the outcome. The key is `candidate_index`, not `identifier`, for two reasons: identifiers need not be unique (DD-045), and every pose of one compound shares an index. Only `failed` rows can be superseded, because no other status is re-attempted. A compound that failed twice keeps its last `failed` row, with that attempt's stage and message. A row with no `candidate_index` is never dropped; `interactions` writes such rows, as did runs before DD-058E.

All the readers go through this one function, so they are all fixed at once: `fingerprint`, `rank`, `screen`'s job tally, reconstruction, the reference-compound lookup and, through `build_fingerprints`, `export-dataset` once DD-362 merges. `resume.read_completed_candidates` has its own reader and is unchanged.

### Tests

`tests/unit/test_dd378_superseded_failed_summary_rows.py` has seven tests: a retried success listed once, a twice-failed compound counted once, poses kept, the same identifier on two candidates not merged, rows with no index kept, a non-failed row never superseded, and a CSV round trip into `build_fingerprints`. `tests/integration/test_dd378_fingerprint_cli_resumed_summary.py` runs the real CLI on the resumed shape and fails on `f8e34fa`. The 49 test files that touch these readers all pass with the fix (793 tests).

### Not done

- **`run`'s own manifest and funnel counts on a resumed run were not audited**; they are frozen execution code. DD-372 already declines to judge a resumed run's tally.
- **The DD-370 export was not regenerated.** Its analysis reads only matrix rows and is unaffected. Its card's failure count is corrected in `EV-BENCH-265`, not by editing the frozen output.
- **No `run` was driven through a real stop and resume in a test.** The file shape comes from the live run and the package's record classes.

**Related:** DD-045, DD-058E, DD-331, DD-362, DD-369, DD-370, DD-372, `EV-BENCH-265`.

## DD-379 — [IMPLEMENTED] A pose that is the wrong molecule is no longer refused as "Missing docking heavy atoms"

**Date:** 2026-10-16. **Status: IMPLEMENTED.** Finding F-D5 of the 0142946 release-qualification campaign (test C-04). Changes `chemistry.py` (`AtomMapper.map`, error text). No frozen file.

### Problem

`build` refused a pose with the right number of heavy atoms but the wrong elements (C-04's N/C and O/C swaps) with "Missing docking heavy atoms: <all 32 names>". Nothing is missing; the atoms are there and do not form the reference molecule. The reader looks for absent atoms.

### Decision

When the pose has at least as many heavy atoms as the reference, `AtomMapper.map` says so: the pose has N heavy atoms and the reference M, they do not match as the same molecule (elements or bond graph), and K reference atoms could not be placed. "Missing docking heavy atoms" stays for a pose that has fewer. The exception type, the condition and every caller's handling are unchanged.

### Evidence

New test builds a pose from the DD-199 `zinc23172771` fixture with one element changed: on `origin/main` the message is "Missing docking heavy atoms: ...", here it names the mismatch; a pose with atoms removed still gets the old wording.

**Related:** DD-196, DD-199, finding F-D5.

## DD-380 — [IMPLEMENTED] `box` and the receptor-ligand selection count heavy atoms without the hydrogens

**Date:** 2026-10-16. **Status: IMPLEMENTED.** Finding F-D2 of the 0142946 release-qualification campaign (test D-07). Changes `receptor_ligand_extraction.py`. No frozen file.

### Problem

`dock2md box` reported `heavy_atom_count` 68 for VAL-012's rapamycin, whose residue has 65 non-hydrogen atoms and three explicit hydrogens (HO1, HO3, HO6). The count was the number of coordinate lines. The box itself was right (centre and size matched an independent bounding box on all seven systems); only the label, the `heavy atoms` figure in the candidate list and `RECEPTOR_LIGAND` messages were wrong.

### Decision

The residue records its heavy-atom count at parse time: a line is a hydrogen when its element columns (77-78) say H or D, or, without them, when the atom name's first letter after any leading digits is H or D (the fallback `reference_box` already uses). The box coordinates are unchanged, so no box moves.

### Evidence

`box --complex experiments/VAL-012_1FKB/complex_generic.pdb --ligand-resname A:RAP:108 --format json` reports 65 (68 before). Two new tests (with and without an element column) fail on `origin/main`.

**Related:** DD-054D, finding F-D2.

## DD-381 — [IMPLEMENTED] The docking environment installs `spyrmsd`, and `doctor --profile docking` checks it

**Date:** 2026-10-16. **Status: IMPLEMENTED.** Findings F-P4 and the spyrmsd part of F-P5 of the 0142946 release-qualification campaign (tests P-02, P-06). Changes `environment-docking.yml` and `cli/doctor.py`. No frozen file.

### Problem

`validate-docking` refuses without `spyrmsd`. The pyproject `docking` extra lists it, but `environment-docking.yml`, the conda profile for docking, did not, and `doctor --profile docking` had no row for it. A user who built the conda profile and ran `doctor` saw everything pass, then met the refusal on a documented command.

### Decision

`environment-docking.yml` installs `spyrmsd>=0.9.0,<0.10` (the pyproject range). `doctor` gets a `spyrmsd` row with its install hint, and the `docking` profile requires it. The existing test that ties each profile's required tools to its environment file now knows the name. The rest of F-P5 (rows for scipy, matplotlib, admet-ai, pymol and others) is not done: those are not needed by a profile's commands in the way `spyrmsd` is, and each row would be a decision about what a profile requires.

**Related:** DD-159, DD-312, findings F-P4, F-P5.

## DD-382 — [IMPLEMENTED] `md batch` and `validate-config --kind md-batch` build every item before anything runs

**Date:** 2026-10-16. **Status: IMPLEMENTED.** A gap recorded in the review of DD-363 (PR #390). Changes `md_batch_config.py` (`batch_item_errors`), `md_batch_orchestrator.py` and `validate_config.py`. The batch orchestrator is not on the frozen list; `md_run_orchestrator.py` is untouched.

### Problem

`load_batch_spec` checks the batch document and the shared `md_setup`. What a `parameter_sweep` run or a `custom_per_run_settings` item changes was first built and loaded by `md batch` when the loop reached that item. A bad value in item N (`production_length_ns: -1.0`, `timestep_fs: 0`) therefore stopped the batch at N, after items 1..N-1 had run, possibly for hours, and `validate-config --kind md-batch`, whose job is to catch exactly that ahead of an overnight run, passed the file.

### Decision

`batch_item_errors(items)` runs the real MD loader over every item of the expanded batch, each from a temporary directory with its workspace pointed there, so nothing is written beside the batch file, and returns one message per bad item, `item #N 'id': <the loader's message>`. `validate-config` reports all of them. `run_md_batch` calls it before it creates the batch root or starts item 1 and raises `BatchConfigError` naming how many items are invalid and why. A resumed batch (`--resume`) does not check an item it will skip as done, because it skips that item without loading it; a file deleted or a loader tightened since then must not block the items still to run (found in the review of PR #399). A batch whose items are all valid runs exactly as before. A bad item now aborts the batch even with `on_failure: continue`; on `origin/main` the build sat outside the try, so it crashed there anyway.

### Evidence

Tests: a sweep with a good and a bad run (item 2 reported, item 1 not), three runs with two bad (both reported), a `custom_per_run_settings` item, nothing written beside the batch file, and `md batch` on a good-then-bad sweep raises before `run_md_workflow` is called and before the output root exists.

**Related:** DD-336, DD-337, DD-363, DD-364.

## DD-383 — [IMPLEMENTED] `validate-config` knows the existing-docking YAML and names the YAML it has no kind for

**Date:** 2026-10-16. **Status: IMPLEMENTED.** Findings F-Y1 and F-Y3 of the 0142946 release-qualification campaign (tests P-03, Y-08). Changes `validate_config.py` and the `--kind` choices in `cli/docking.py`. No frozen file.

### Problem

`interactions --config` reads an existing-docking YAML (`workflow_existing_docking.yaml`), a different schema from the workflow YAML, and no `--kind` accepted it: `auto` said it could not tell, `--kind workflow` reported unknown keys. The filtering, ChEMBL and execution-profile YAML have no kind either, and because each starts with `meta:`, a key the workflow YAML also has, `auto` took them for workflow files and reported "Unknown key(s) in 'workflow' section". That sends the reader to repair a file that is not wrong.

### Decision

A fifth kind, `interactions`, checks the file with `load_existing_docking_config`, the call `interactions --config` makes first; it is detected from `analysis_workflow_config._TOP_LEVEL_KEYS` minus the other kinds' keys, the same rule DD-249 and DD-336 use. A file whose top-level keys include ones only a filtering (`physicochemical`, `druglikeness`, `structural_alerts`, `toxicity`, `admet`), ChEMBL (`target`, `activity`, `quality`, `assay`, `inactivity`, `structure`) or execution-profile (`backend`, `cleanup`, `remote_workdir`, `scheduler`) file has is refused under `auto` with a message that names the file type and says `filter`, `chembl retrieve` and `--execution` check it when they read it. Adding checking kinds for those three would be a feature with its own entry; this fixes the misleading message. The "could not tell" message names the fourth kind and the three that have none. Every shipped template of a known kind is pinned not to be taken for one of these. A file with any other top-level key of a known kind (`receptor`, `ligands`, `force_field`...) is never called "other": a workflow with a typo such as `toxicity:` still gets the workflow loader's `Unknown key(s)` message. The keys the workflow and existing-docking schemas share (`docking`, `ranking`...) still mark a workflow file when nothing else does, as they did before the `interactions` kind existed (both found in the review of PR #399).

**Related:** DD-249, DD-336, findings F-Y1, F-Y3.

## DD-386 — [IMPLEMENTED] The source distribution carries the documents, examples and tests, and the wheel carries the third-party licence statement

**Date:** 2026-10-16. **Status: IMPLEMENTED.** Findings F-P1, F-P2 and F-P3 of the 0142946 release-qualification campaign (test P-01). One change fixes all three, so they share this entry and commit. Changes `pyproject.toml` (`license-files`), a new `MANIFEST.in`, `README.md` and `docs/QUICKSTART.md`. No frozen file.

### Problem

The qualification built the wheel and the sdist from a clean `git archive` of the commit. The sdist held none of `CHANGELOG.md`, `CITATION.cff`, `THIRD_PARTY_LICENSES.md`, `examples/`, `docs/` or the `environment*.yml` files, and exactly two of about 380 test files (`tests/test_md_batch.py`, `tests/test_md_plot.py`: setuptools' default test glob) with no `conftest.py` and no fixtures, so it could not run any test and read as a suite that was not there. The wheel's dist-info carried `LICENSE` alone. The README and `docs/QUICKSTART.md` tell the reader to run `dock2md md run examples/protein-ligand-basic/amber/project.yaml`, a path that exists in a clone and in neither artifact.

### Decision

- `license-files = ["LICENSE", "THIRD_PARTY_LICENSES.md"]`: the wheel's `dist-info/licenses/` carries the statement DD-354 names as the user-facing disclosure (PLIP and Open Babel are GPL-2.0-only and separately installed; Dock2MD distributes none of their code). The file is text; DD-354 item 2 and item 4 (no bundle with PLIP) are unaffected.
- `MANIFEST.in` adds to the sdist the top-level documents, the environment files, `examples/`, `docs/` and all of `tests/` (fixtures and conftest included), and excludes bytecode. All of `tests/` or none: a partial suite is worse than none.
- The wheel cannot carry `examples/` and does not try. The README and the quickstart now say it is in the repository and the sdist, not the wheel, and to clone or unpack to follow the first workflow. Shipping examples as package data would be a new feature with its own decision (what `dock2md init` would then do with them).

### Evidence

Built with `setuptools.build_meta` from this tree: the sdist (5.1 MB) holds 466 files under `tests/`, 65 under `docs/`, 15 under `examples/`, `CHANGELOG.md`, `CITATION.cff`, `THIRD_PARTY_LICENSES.md` and the five `environment*.yml`; the wheel's `dist-info/licenses/` holds both licence files. `graft` follows the filesystem, not git: built from a checkout where the examples had been run (104 MB of `run_output/` with trajectories), the first version of `MANIFEST.in` would have added about 108 MB (found in the review of PR #401); it now prunes `run_output/` and excludes trajectory and run-state files under `examples/`, and the same tree gives a 5.1 MB sdist with none of them. Releases are still to be built from a clean clone. Six unit tests pin the inputs (the build writes into the source tree, so it is measured by hand). Not done: a CI job that builds and inspects the artifacts (the T-class item), and running the sdist's tests from an unpacked sdist, which needs a clean environment.

**Related:** DD-354, DD-069, findings F-P1, F-P2, F-P3.

## DD-387 — [IMPLEMENTED] The documentation names every command and flag, says what is not seeded, and says when a killed stage resumes from its checkpoint

**Date:** 2026-10-16. **Status: IMPLEMENTED.** Findings F-D1, F-D6 and F-G4 of the 0142946 release-qualification campaign (tests Y-10, D-08, G-04a), corrected together because all three are documentation only. Changes `README.md`, `docs/USAGE.md`, `Dock2MD Command Reference.md`, `docs/MD_FEATURE_INVENTORY.md` and one new test. No source file.

### Problem

- **F-D1.** A mechanical diff of the live `--help` against the documents found `doctor`, `md prepare` and `md plot` absent from the Command Reference and `box`, `detect-ligand`, `prepare-complex`, `expand-assembly`, `reconstruct-ligand`, `chembl`, `md prepare`, `md progress`, `md plot` and `doctor` absent from `docs/USAGE.md`; about 26 options (among them `--complex-dir`, `--interactions-csv-input`, `--execution-dry-run`, `--detach`, `md progress --pid --v2`, `md plot --series --label`, `doctor --verbose --profile`) were named nowhere. The README said "Twelve top-level subcommands" and "Version 0.1.0" for a CLI with 23 commands at 0.3.0, and gave `pytest tests/` as the test command, which runs the slow tier (hours, real GROMACS) and a test count that was a month old.
- **F-D6.** `run` and `dock` pass no seed to the docking engine (Vina, Smina and GNINA each choose their own, AutoDock4 is run with `seed pid time`, rDock with no `-s`), so two identical runs can differ; the documents said nothing, and `--embedding-seed` reads as if it made a run repeatable.
- **F-G4.** `docs/MD_FEATURE_INVENTORY.md` and `docs/USAGE.md` called mid-stage `-cpi` continuation "automatic" for any interrupted stage. It is automatic when `dock2md` itself was interrupted (the ledger row is `running`). When only `mdrun` is killed the row is `failed` (exit code -9 for a SIGKILL; 1 when `mdrun` stops itself after a SIGTERM or SIGINT, checked on GROMACS 2026.3 in the review of PR #402), `-cpi` is not tried and the stage restarts from step 0 (G-04a; G-04b, where both were killed, continued from the checkpoint).

### Decision

The Command Reference gets index rows, a section and flag tables for each missing command and the missing flags, and its `validate-config` section lists the five kinds. `docs/USAGE.md` gets section 8e, which describes the eleven smaller commands from their own `--help` text. The README lists all 23 commands, drops the stale version and count, and gives `python -m pytest -m "not slow"`. `docs/USAGE.md` gets "Reproducibility: what is and is not seeded" and the Command Reference a note under `dock`. The resume text in `docs/USAGE.md` and the inventory says when continuation applies and what a killed-`mdrun` resume does. `tests/unit/test_dd387_docs_name_every_command_and_flag.py` fails when a parser command is named in neither document, when a long option of any command appears in neither (outside `==SUPPRESS==` ones), or when the README's command list or count falls behind. It does not check the prose is right.

Whether to give `run` and `dock` a docking seed, and to make a killed-`mdrun` stage continue from its checkpoint, are separate changes: the second is in the frozen execution code. This entry documents the behaviour as it is.

**Related:** DD-076, DD-133, DD-336, DD-383, findings F-D1, F-D6, F-G4.

## DD-388 — [IMPLEMENTED] Three test files no longer read repository paths relative to the working directory

**Date:** 2026-10-16. **Status: IMPLEMENTED.** The T-class finding of the 0142946 release-qualification campaign (test P-05). Changes three test files and adds one test. No source file.

### Problem

The qualification ran the fast suite against an installed wheel from a scratch directory: 6,025 passed, 27 skipped and 17 failed. Every failure was a cwd-relative path (`Path("validation/data/manifests/...")`, `Path("docs/BENCHMARK_DESIGN.md")`, `Path("tests/fixtures/...")`) in `test_validation_f_pilot_consistency.py`, `test_val_g_pilot_consistency.py` and `test_redocking_validation.py`; run from the repository root with the same wheel those files passed. The tests assumed the directory they were started in, so they failed for a reason that says nothing about the product.

### Decision

The three files take their paths from their own location (`Path(__file__).resolve().parents[N]`), as the other tests in the suite already do. A new test scans `tests/` and fails on a `Path("tests|validation|docs|src|examples|experiments/...")` or `open(...)` literal that would resolve against the cwd (comments and quoted prose are skipped). Eleven of the three files' tests fail on `origin/main` when started from another directory and pass here; from the repository root all three files pass (68 passed). Not done: `test_md_templates.py` still skips under a wheel install, because it reads files only a checkout has, and no CI job builds and installs the artifact (the packaging check of DD-386 is the nearest thing); both need a decision on what the wheel is expected to contain.

**Related:** DD-386, finding T-class (P-05).

## DD-389 — [IMPLEMENTED] `PROVENANCE.md`'s Configuration section says where an MD run's configuration is recorded

**Date:** 2026-10-16. **Status: IMPLEMENTED.** Finding F-V1 of the 0142946 release-qualification campaign (test G-01). Changes `publication_provenance.py` (`write_provenance_markdown`). No frozen file.

### Problem

`PROVENANCE.md`, the methods record written beside an MD run, had a "## Configuration" heading with nothing under it: the lines under it were docking-run values (box, ranking strategy, embedding seed, score threshold), and an MD run has none. The run's configuration is in `md.ledger.run_provenance.json` and its effective `.mdp` values are in the Molecular Dynamics section further down, but nothing in the section said so.

### Decision

For an MD run the section now states both: the effective `.mdp` values of each stage are in the Molecular Dynamics section below, and the configuration the run was started with is in `md.ledger.run_provenance.json` in the workspace. A run with nothing to report under that heading gets "Not recorded for this run." instead of an empty heading. Nothing is computed or added to the manifest.

Not done: F-V2, the hash of the user's own input files. The MD record hashes the derived receptor only; adding the complex and reference-ligand hashes means capturing them where the run starts (`simulation_engine.py`'s `_build_input_provenance`, frozen), so it needs the owner's decision on the infrastructure exception. The "Dock2MD git commit: Not available" line for a wheel install is correct, since a wheel has no commit.

**Related:** DD-172, DD-347, finding F-V1, finding F-V2.

## DD-390 — [ACCEPTED] Frozen-code changes are allowed only as additive checks and record fields, behind the UOX campaign's `.mdp` identity gate

**Date:** 2026-10-16. **Status: ACCEPTED.** Decided by the project owner on 2026-10-16 after a read-only review of the UOX campaign record, in answer to the question of how to treat findings that sit in frozen code (`CLAUDE.md` §5) when the campaign (4 runs of 100 ns, two arms by two replicas, 400 ns in all) cannot be repeated and the package is to be published. The owner authorised the work on F-G1/F-G2, F-K4 and F-V2 under this entry and declined a trajectory-level re-audit of the archived campaign.

### Decision

1. **The campaign is pinned, not touched.** The MD ran from commit `b36065f` and its analysis from `3e3a7fb`; neither carries a tag, and the run records say version 0.2.0 with "git commit: Not available". Annotated tags `uox-md-b36065f` and `uox-analysis-3e3a7fb` are to be created and pushed by the owner and cited in the paper with the source-manifest hash recorded in `uox_production/environment.txt`. Archived directories are never re-analysed in place and never edited.
2. **The identity gate is a permanent test.** `validation/data/uox_campaign_identity/` holds, for the four runs, `md.ledger.run_provenance.json` and the em/nvt/npt/production `.mdp` (116 KB). `tests/unit/test_uox_campaign_protocol_identity.py` runs `validation/protocol_identity.py` on each and requires `PROTOCOL_V1_VERIFIED` for every stage. Together with `test_protocol_v1_frozen.py` it must stay green on any pull request that touches `mdp_generator.py`, a `*.mdp.j2`, topology or restraint generation, or the identity module. Verified on `main` at `fd7cab8`: all four runs, all four stages, byte-identical.
3. **What a change to a frozen file may be.** Additive only: a new check that refuses, or a new record field. It must leave every generated `.mdp`, topology and `grompp`/`mdrun` command line unchanged for the campaign's configurations, and `resume: true` behaviour unchanged. Anything that changes a generated file, an argument, a default or a seed is behaviour-changing and needs the owner's decision and a new, labelled campaign.
4. **Never acceptable:** changing the v1 `.mdp`, topology or restraint output; adding `ld-seed` or genion seeding to v1 retroactively; making Protocol v2 the default; changing the endpoint instruments (`3e3a7fb` analysis, `uox_atom_resolved_recovery.py`) for the frozen result; editing archived artifacts; re-running UOX to correct anything.
5. **The paper states, as limitations:** trajectories are not bitwise reproducible (`ld-seed` was not written, genion is unseeded; DD-347), the second arm was generated under Open Babel 3.2.1 (already disclosed), and the exact code that ran, with the statement that the released version regenerates the identical `.mdp` set. The runbook's "deterministic per seed" wording is wrong.

### What the review found (read-only; the subagent's account, not re-measured here except item 2)

None of F-G1/F-G2, F-K4, F-V2, F-G4 or F-R1..R3 affects the campaign's data: each of the four runs has one running and one completed row per stage, exit 0, no failed or resumed rows; production is a single `mdrun` of 50,000,001 steps; all four configurations say `resume: true`; PLIP read 10,001 frames per run. F-C1 (hydrogens in `CoordinateTransfer`) is not on the `md run` path, which restores chemistry and calls `AddHs`. A resume of an archived UOX directory under current `main` may be refused, since the resume fingerprint now covers more (DD-325, DD-329).

### Addendum (2026-10-17): what is recorded about the unseeded parts, read from the archive

Read from the archive (`d2m_archive`), small files only, nothing modified:

- **The `ld-seed` each run drew is in its `production.log` header** (the `.mdp` records the request, `-1`): run 01 `1222603749`, run 02 `2013060159`, run 03 `-285429779`, run 04 `-17615381`. DD-347's note that the drawn value was "not captured" is true of the manifest and false of the archive. The velocity seed (`gen-seed`, 20260903 and 20260904) applies to the NVT stage (`gen-vel = yes`); production and NPT start with `gen-vel = no`. Thermostat `v-rescale`, barostat `c-rescale`, `dt = 0.002`, `nsteps = 50000000`.
- **`gmx genion` was not seeded, and the ion positions it chose are preserved.** Each run's `prep/system.top`, `prep/system.gro` and `sim/production.tpr` are archived with SHA-256 in `SHA256SUMS_A_source_files.txt`, so the exact starting microstate of every production run can be re-used, and a rebuild from the input structure cannot give the same ion positions.
- **Trajectory integrity has three independent records:** the SHA-256 of each `production.xtc` taken in place before upload (`SHA256SUMS_B_raw_production_xtc.txt`), the sizes on the remote (5.60 GB each), and PLIP reading 10,001 of 10,001 frames per run with none unmeasurable (`R2_COMPLETE_STATUS.txt`). A 22 GB re-download adds a fourth, and is not needed unless a reviewer asks.
- **Not recorded anywhere I could read:** the Dock2MD commit in the run records (they say 0.2.0 and "Not available"). The commit comes from `environment.txt` (`b36065f`, per the earlier review) and is why the tags in decision 1 matter.

Suggested wording for the paper, for the owner to edit: "Production dynamics used a stochastic thermostat and barostat (v-rescale, c-rescale) whose random seed GROMACS drew at launch; the four drawn seeds are reported in the Supplement (production.log headers), and the gen-seed values that set the initial velocities were 20260903 and 20260904. Counter-ion positions were chosen by gmx genion without a seed; the exact solvated, ionised starting structures and run input files used are archived with SHA-256 checksums. Simulations are therefore reproducible in distribution from the archived run input files, not bitwise."

**Related:** DD-347, DD-151, DD-325, DD-329, DD-354, `docs/UOX_CAMPAIGN.md`.

## DD-391 — [IMPLEMENTED] A stage is `completed` only if its output files exist, and a resume refuses when the files it would start from are gone

**Date:** 2026-10-17. **Status: IMPLEMENTED.** Findings F-G1 and F-G2 of the 0142946 release-qualification campaign (test G-05). Changes `simulation_engine.py` (frozen infrastructure) under DD-390: additive, a check that refuses. No `.mdp`, topology, restraint or command-line change.

### Problem

A stage was recorded `completed` when `mdrun` exited 0. G-05 deleted `production.gro` and `production.log` after a clean `mdrun` and the run still exited 0, with a ledger row pointing at a file that was not there and `equilibration_evidence.production = {}`. A resume trusted the ledger the same way: with `production.xtc` removed it reported "resuming after 4 completed stage(s)", skipped the simulation in 0.1 s and failed in analysis with a message that blamed a missing setting (the message is DD-377).

### Decision

After a stage's `mdrun` (and after a `-cpi` continuation) the stage runner, v1 and v2, calls `_check_stage_outputs`: `<stage>.gro`, `.log` and `.edr` must exist and be non-empty; so must `.cpt` for every stage but minimization; and `.xtc` when the `.mdp` the stage was run with sets `nstxout-compressed` above 0 (production). If not, the stage is recorded `failed` (the existing failure path writes the `failed` ledger row) with a message naming the files. The check reads no content. A stage that passes it is the stage that was recorded `completed` before.

A resume that still has stages to run now checks, before running any command, that the files the next stage starts from (the last completed stage's `.gro` and `.cpt`) exist, and refuses with a message about the resume. A resume with nothing left to run (analysis only) is not asked for them; analysis names a missing trajectory itself. Nor is a resume that continues the interrupted stage from its own `.tpr` and `.cpt`: `mdrun -cpi` reads those, never the previous stage's files, so the first version of this check, which refused it, would have stopped a resume that works (found in the review of PR #405). Known narrow gap: `mdrun -cpi` on a stage that had already reached its last step exits 0 and writes no `.gro` (measured on GROMACS 2026.3), so a kill landing between the final checkpoint and the final-coordinates write now fails that stage on resume, where it used to be recorded completed; the window is milliseconds and the stage can be rerun.

### Safeguards (DD-390)

`tests/unit/test_uox_campaign_protocol_identity.py` and `test_protocol_v1_frozen.py` pass: the generated `.mdp` is unchanged for all four campaign runs. `test_the_commands_the_engine_runs_are_unchanged` pins the `grompp`/`mdrun` argument lists. The campaign's four runs each have all four stages' files and `resume: true`, so none would be refused or re-run. Real-GROMACS evidence (GROMACS 2026.3, 2026-10-17, the PR #405 tree): the slow tier for the stage runner (`test_simulation_engine_real`, `test_protocol_v2_real_execution`, `test_simulation_engine_resume_real`, `test_md_cli_contract`, `test_execution_policy_grompp`) gave 5 passed and 8 skipped for missing untracked data. The qualification's G-05 fault-injection wrapper (`checks/gmx_fault.sh`, real `mdrun`, then the damage, exit status 0) on the short `md_standard` protocol: the clean control completes and exits 0, so the check refuses no legitimate run; `rm_gro` and `rm_log` at production, which exited 0 silently in the qualification, now exit 1 with the file named; `empty_edr` and `rm_xtc` at production exit 1 at the stage (they were caught later, in analysis, before); `no_run` at production and at NPT exit 1 naming every missing file, at the stage that did nothing (production's was blamed on `trajectory_interval_ps` and NPT's on the next stage's `grompp`). In each the ledger holds `failed` for that stage and `completed` for those before. The recorded input hash of `complex.pdb` equals an independent `sha256sum` (DD-393).

Not done: F-G4 (a killed `mdrun` is recorded `failed (-9)` and restarts from step 0; documented, DD-387), which would change which command a resume runs.

**Related:** DD-076, DD-377, DD-387, DD-390, findings F-G1, F-G2.

## DD-392 — [IMPLEMENTED] `md run` without `--resume` refuses a workspace whose ledger records a completed stage, instead of deleting the ledger

**Date:** 2026-10-17. **Status: IMPLEMENTED.** Finding F-K4 of the 0142946 release-qualification campaign (test G-04). Changes `md_run_orchestrator.py` (frozen as edit-on-request; edited on the owner's request under DD-390). A refusal only; no generated file or command line changes.

### Problem

`resume: false` is what every shipped template says. On a workspace whose ledger already held completed stages, `md run` deleted `md.ledger.csv` and started over: the record of the earlier run was lost, the finished stages were run again, and nothing said so. GROMACS keeps `#file#` backups of the trajectory, not of the ledger. Re-running the same command in the same directory, which is what a user does after an interrupted job, was enough.

### Decision

Before anything is prepared (beside the DD-325 resume gate), a run that is not a resume looks at each replica workspace's ledger. If it holds a `completed` row for the run's identifier it raises `MDResumeError`, naming the stages, and says how to continue (`--resume`), where else to run (`output.workspace`), and how to start over on purpose (delete `md.ledger.csv` and `md.ledger.run_provenance.json` in that workspace). A ledger with no completed row (a first attempt that failed in its first stage) is still replaced; a fresh workspace and every resume are unaffected. Any compound's completed row counts, not only this run's identifier, so a rerun with a changed ligand identifier cannot delete the ledger; a ledger that cannot be read is refused too, not replaced (both found in the review of PR #405). Flows that rerun into the same workspace with `resume: false` now stop with this message: `md batch` on an existing root (use `md batch --resume`, or a new `--workspace-root`), `md run` repeated in the same directory, and the Colab notebook's Run MD cell run twice with the same workspace field. No new flag or key: a deliberate restart is a deliberate deletion, so it cannot happen by repeating a command.

### Safeguards (DD-390)

The UOX campaign's four configurations say `resume: true`, so they take the resume branch and are untouched; the identity gate passes. `md batch` runs each item in its own `item_NN/` workspace and reaches this check per item.

**Related:** DD-325, DD-076, DD-390, finding F-K4.

## DD-393 — [IMPLEMENTED] The MD record hashes the input files the user supplied

**Date:** 2026-10-17. **Status: IMPLEMENTED.** Finding F-V2 of the 0142946 release-qualification campaign (test G-01). Changes `md_run_orchestrator.py` and `publication_provenance.py`; the frozen `simulation_engine.py` is not touched. A new record field only.

### Problem

The manifest's `input_provenance` held the SHA-256 of the receptor Dock2MD derives from the complex and nothing about the files the user supplied (the complex, the reference ligand). "The same input" was a path coincidence, which paths do not guarantee (they are reused and edited in place), and the reproducibility checklists ask for the starting files to be identifiable. The UOX campaign did record its input hashes, but outside the package (`SHA256SUMS_A`).

### Decision

When the manifest is assembled, `input_provenance.user_inputs` maps each input role (`receptor`, `complex`, `reference_ligand`, `cgenff_str`, `cgenff_mol2`) the run was given to its path and SHA-256, and `PROVENANCE.md` lists them under "Starting structure". A file that is absent or unreadable is left out. The field is added to the record after the run; it is not part of the resume fingerprint, so no resume is refused or accepted differently, and no generated file or command line changes.

### Safeguards (DD-390)

Additive record field; the identity gate passes. Not done: hashes of files inside a CHARMM-GUI project directory, which is a directory and not one of the roles above.

**Related:** DD-137, DD-390, finding F-V2.

## DD-394 — [IMPLEMENTED] A SIGTERM to `run` or `dock` ends the workers and engine processes the run started

**Date:** 2026-10-17. **Status: IMPLEMENTED.** Finding F-R2 of the 0142946 release-qualification campaign (test R-01). Changes `run_engine/coordinator.py` (`RunEngine.run`, frozen infrastructure, edited on the owner's request under DD-390) and adds `run_engine/termination.py`. Docking side only: no MD file, no generated file.

### Problem

`kill <pid>`, a supervisor and a wrapper that signals only the main process send `SIGTERM` to that one process. Python then exits (143) without running any cleanup: the `ProcessPoolExecutor` workers and the `vina`/`smina`/`gnina`/`obabel` processes they started keep running with the main process gone (re-parented to `init`; the qualification found them 20 minutes later). `Ctrl-C` was unaffected (the terminal signals the whole foreground group) and so is a cgroup-based scheduler; the rest were not.

### Decision

`RunEngine.run` wraps its work in `terminate_children_on_sigterm`. For the duration of a run, in the main thread only, a `SIGTERM` terminates the processes the run started (descendants found with `ps -A -o pid=,ppid=`, or `/proc` where `ps` is missing; `psutil` is not a declared dependency), waits up to 5 s, kills what is left, and exits 143, so the run's `finally` blocks (result writer, log listener) still run. Further `SIGTERM`s are ignored while it cleans up; the previous handler is restored afterwards. The sequential path (`workers: 1`) is covered too, since its engine process is a child as well. MD runs are not touched.

The first version had three defects, found by an independent review of PR #406 and fixed before merge:

1. **A forked worker inherited the handler, and an unsignalled run could hang.** When a worker dies abruptly (OOM, segfault) the standard library `SIGTERM`s the surviving workers while it recovers the pool (DD-058C); a busy worker ran the handler, swallowed the signal, ignored every later one, and the recovery blocked forever. The handler now acts only in the process that installed it; in any other it restores the default action and re-delivers the signal, so a worker dies as it always did. A regression test drives a real broken pool under the handler (it hangs with the first version and recovers now).
2. **The signal could be swallowed.** `plip_runner` catches `(Exception, SystemExit)` around a PLIP call, so a `SIGTERM` during PLIP on the default single-worker path was recorded as a failed compound and the run carried on, ignoring `SIGTERM`. The handler now raises `RunTerminated`, a `BaseException` that neither clause catches, and the context manager turns it into `SystemExit(143)`.
3. **A handler it could not restore.** `signal.getsignal` is `None` for a handler not installed from Python and `signal.signal(..., None)` raises; nothing is installed in that case.

It also kills only what the run started: processes present when the run began (a background job started by an earlier notebook cell, when `RunEngine.run` is used in-process) are left alone. In an IPython kernel `SystemExit` is caught by the kernel, so a `SIGTERM` that used to end the kernel now ends the run and leaves the kernel up.

### Evidence

A real parallel run (`run --workers 2 --prepare-batch-size 1`, eight ligands, `/usr/bin/vina`), `kill -TERM` of the main PID once `vina` was running. Control, `main`'s source: exit 143, and 2 workers and 2 `vina` processes still running 12 s later. With the handler (checked on the final version): exit 143, none left. Tests with real processes: a stand-in run with a child and a grandchild exits 143 after running its cleanup with both gone; a real `ProcessPoolExecutor` with a crashing worker recovers under the handler; a broad `except` cannot swallow the signal; only what the run started is killed; the handler is removed afterwards, not installed off the main thread, and not installed over a handler it cannot restore; the process table falls back to `/proc` without `ps`.

Not done: F-R1 (a worker returns a 32-compound chunk at a time) and F-R3 (cores per engine fixed when the pool starts). A resume after a SIGTERM works as for any interrupted run (DD-058E).

**Related:** DD-058C, DD-058E, DD-126, DD-390, finding F-R2.

## DD-395 — [IMPLEMENTED] With several workers the preparation chunk shrinks so every worker gets about four

**Date:** 2026-10-17. **Status: IMPLEMENTED.** Findings F-R1 and F-R3 (the chunk-size half) of the 0142946 release-qualification campaign (tests R-01, R-02). Changes `run_engine/coordinator.py` (frozen infrastructure, edited on the owner's request under DD-390). Scheduling only.

### Problem

DD-126 chose 32 ligands per preparation call to amortise the ~1.55 s engine start. With `workers > 1` that chunk is also the unit of scheduling, progress and the resume checkpoint: a worker docks and analyses all 32 compounds before it returns any of them. On 100 compounds and 8 workers there were 4 chunks, so 4 workers ran and 4 cores idled; the first rows reached `interactions.csv` and the resume checkpoint only after some worker had docked 32 in a row (a 22-minute run lost everything to a SIGTERM before one existed); and a single slow compound held up 31 finished ones behind it.

### Decision

In the default (auto) case a parallel run sizes the chunk as `ceil(compounds / (workers x 4))`, never above the 32 DD-126 chose and never below 1, so each worker gets about four chunks. An explicit `--prepare-batch-size` (a hidden, CLI-only flag; there is no YAML key) is used as given, and `workers <= 1` keeps 32. The run-level log line reports the size in use. The chunk remains a scheduling unit only, so DD-126's invariants (I-3, I-7, I-10) hold: the same compounds, in the same order, with the same per-compound work, and the BrokenProcessPool recovery re-chunks the unfinished compounds as before. The price is a larger share of the engine start per ligand, which matters only when docking takes seconds; a large library keeps 32.

Known limitation (found in review, pre-existing, not introduced here): with `docking.timeout` set, the batched Meeko call is given `timeout x ligands in the chunk` as one budget, so a ligand that needs more than the timeout can finish inside a large chunk because faster ligands lend it time, and fail when prepared alone or in a small chunk. Small chunks are now the normal case for libraries under 1,024 compounds on 8 workers, so such a ligand can flip from success to an `engine_native_preparation` failure; the default `docking.timeout` is none and Meeko takes about 0.08 s per ligand, so it needs a timeout set close to a real preparation time. `docs/USAGE.md`'s statement that `--prepare-batch-size` is byte-identical at every value is true of the output except in that case.

Not done: F-R3's other half, the per-engine core count fixed at `cpu_count // workers` when the pool starts. With smaller chunks the tail in which fewer chunks than workers remain is short, which was most of the idle time; handing freed cores to running engines would need the engine's `--cpu` to change mid-run.

### Evidence

A real parallel run (`run --workers 4`, 24 ligands, `/usr/bin/vina`, same receptor and box). Control, `main`: one chunk, 1 `vina` at a time, no output row until the end, 215 s. This change: chunks of 1, 4 `vina` at a time, first rows at 47 s, 157 s. The 12 summary rows (identifiers and statuses) are identical in the two runs. Docking is unseeded, so scores differ run to run. Unit tests pin the sizing for the qualification case and a range of library and worker counts.

**Related:** DD-126, DD-058C, DD-058E, DD-390, findings F-R1, F-R3.

## DD-396 — [IMPLEMENTED] A stage whose `mdrun` was killed by a signal is continued from its checkpoint on resume

**Date:** 2026-10-17. **Status: IMPLEMENTED.** Finding F-G4 of the 0142946 release-qualification campaign (tests G-04a, G-04b). Changes `md_ledger.py` (`read_interrupted_stage`, frozen infrastructure, edited on the owner's request under DD-390). A resume-only change: no generated `.mdp`, topology or command line, no fresh run affected.

### Problem

DD-076 continues an interrupted stage from its own checkpoint (`mdrun -cpi`), but identifies it only by a ledger row `running` with no later row, which is what `dock2md` itself being killed leaves. When only `mdrun` is killed and `dock2md` stays alive (an out-of-memory kill is `SIGKILL`), `dock2md` writes `failed` with the signal's negative exit code, and `--resume` treated that as an ordinary failure: the stage restarted from its first step and a valid checkpoint was ignored. In G-04a that discarded 16 minutes (a step-40,640 checkpoint); on an 80 ns-class production it would discard hours. The trajectory was still correct (301 unique, strictly increasing frames), so this is lost compute, not a wrong result.

### Decision

`read_interrupted_stage` also returns a stage whose last row is `failed` with an exit code below `-1` (a signal), so `build_resume_point` hands it to the engine as `interrupted_stage` and the existing DD-076 path attempts `mdrun -cpi` against the stage's own `.tpr` and `.cpt` when both exist, falling back to a full restart of the stage if they do not or if `-cpi` fails. `-1` is not a signal: it is the ledger's placeholder for "no exit code" (a stage that failed before any command ran, and every OpenMM failure, which runs in-process and writes `failed,-1`), and continuing those would replay a failure no checkpoint can recover from; the first version of this change did, and an OpenMM resume could then fail the same way forever (found in the review of PR #408; only `SIGHUP` is lost by excluding it). A positive exit code stays a failure: it is a failure `mdrun` reported, including its graceful stop after `SIGTERM`/`SIGINT` (measured on GROMACS 2026.3: exit 1, indistinguishable from an error). A stage later finished, or failed again for its own reason, is not returned.

### Safeguards (DD-390)

Resume-only and additive in effect: the continuation is the same `mdrun -cpi` DD-076 already runs for a `running` row, with the same fallback. A fresh run, a stage that completed and the UOX campaign's four archived runs (every stage `completed`, no `failed` row) are unaffected; the identity gate passes.

### Evidence

Real GROMACS 2026.3 (the G-05 `md_standard` system, 50 ps production): a wrapper `SIGKILL`s production's `mdrun` after a checkpoint exists and then kills itself, so `dock2md` records `failed` / `-9`. `md run --resume`: "attempting checkpoint continuation of interrupted stage 'production'", the log says "Restarting from checkpoint, appending to previous log file", `continued_stages: [production]`, the final trajectory has 51 frames, all unique and strictly increasing, 0.0 to 50.0 ps. Unit tests: the ledger reader on the signal, self-reported, finished-later and failed-again cases; `build_resume_point`; and the engine running `mdrun -cpi` (not `grompp`) for such a ledger.

**Related:** DD-076, DD-387, DD-390, DD-391, finding F-G4.

## DD-397 — [IMPLEMENTED] An all-failed run's refusal says the run is recorded as complete and how to run it again

**Date:** 2026-10-17. **Status: IMPLEMENTED.** Finding F-E1-adjacent ("an all-failed `run` is stamped complete") of the 0142946 release-qualification campaign. Message only, in `run_engine/coordinator.py`.

### Problem

When every compound fails, `refuse_if_nothing_succeeded` (DD-372) exits non-zero, but all outputs are written and the run is recorded as complete. Running the same command again after fixing the cause is refused as a finished run, and the refusal says the earlier run "finished successfully", which is misleading when every compound failed.

### Decision

The recorded state is left alone: changing the resume check (`_prior_run_completed`) would alter resume semantics for a rare case, out of proportion to the value. The refusal instead says that every output was still written, that the run is recorded as complete, and that running it again after fixing the cause needs `--overwrite`.

### Evidence

`test_the_refusal_says_how_to_run_it_again` in `tests/unit/test_dd372_run_exit_code_when_all_fail.py`.

## DD-398 — [IMPLEMENTED] The template tests run against an installed wheel, and a test builds the wheel and reads it

**Date:** 2026-10-17. **Status: IMPLEMENTED.** Finding F-P (artifact checks) of the 0142946 release-qualification campaign. Tests only.

### Problem

`tests/unit/test_md_templates.py` skipped its whole module whenever the imported package was not the one in the test file's own `src/` tree. Pointed at an installed wheel (no `src/` beside the tests) that is always true, so the wheel's templates were never validated. Nothing in the suite built the wheel, so a packaging regression (templates, MDP templates, licence files missing from `package-data` or `license-files`) was visible only to a manual build.

### Decision

The skip now applies only when the tests' checkout has its own `src/` tree and the imported package is a different one; with no `src/`, the installed package is the artifact under test. A new `slow` test, `test_the_built_wheel_carries_templates_mdp_and_licences`, builds the wheel from a copy of the source (a setuptools build writes into the tree) and checks that it holds the four MD templates, the four stage `.mdp.j2` files and both licence files. Isolation is off and nothing is downloaded, so a failed build fails the test; it skips only when `setuptools` or `wheel` cannot be imported. Not added: a CI job, since the self-hosted runner's fast job excludes `slow` and a separate job would cost a runner slot per PR for one assertion set; the slow tier covers it.

### Evidence

Measured from the PR worktree (`PYTHONPATH=<worktree>/src`, dock2md-ci): the new test passes. Case 3, by hand: the wheel built from `git archive HEAD` was installed with `pip install --target` into an empty directory, `test_md_templates.py` was copied to a directory with no `src/`, and with only that directory on `PYTHONPATH` (`dock2md.__file__` inside it) 67 tests passed instead of the module skipping.

## DD-399 — [IMPLEMENTED] `dock2md_version` is the version of the source tree that runs, not of the last editable install

**Date:** 2026-10-17. **Status: IMPLEMENTED.** Found by the DD-384/385 live run (EV-BENCH-267). One module, `constants.py`.

### Problem

`constants.VERSION` came from `importlib.metadata.version("dock2md")`, the version recorded when the package was last installed. With an editable install, that is the version of the tree the install points at, not necessarily the code that is running. CLAUDE.md §8 says to run worktrees with `PYTHONPATH=<worktree>/src` because of that same install pointer. Run that way, every artifact recorded the other tree's version. In EV-BENCH-267 the worktree declared 0.3.0 (`b794edf`), the editable install pointed at a checkout declaring 0.2.0, and `run_manifest.json`, `PROVENANCE.md`, `CITATION.txt` and the dataset card all said 0.2.0. The git commit in `PROVENANCE.md` was right, so the record contradicted itself. CI is exposed in the same way (its `pip install -e .` moves the pointer). A user with one ordinary install is not affected.

### Decision

When `constants.py` sits in a src-layout dock2md checkout (`<root>/src/dock2md/constants.py` beside `<root>/pyproject.toml` whose `[project] name` is `dock2md`), `VERSION` is that file's `[project] version`. Otherwise, as before, it comes from the installed metadata, then the `0.0.0+unknown` sentinel. `pyproject.toml` stays the one hand-maintained value. An installed wheel has no `pyproject.toml` beside it, so its behaviour is unchanged, and an editable install of the same tree gives the same value either way. A missing, unreadable or foreign `pyproject.toml` falls through to the metadata rather than failing the import.

Artifacts already written are left as they are. They are provenance (CLAUDE.md §5), and their git commit, where recorded, identifies the tree.

### Evidence

`tests/unit/test_dd399_version_from_running_tree.py`: the version equals the running checkout's `pyproject.toml`; a src-layout tree supplies its own; no file, another project's, no version, invalid TOML or a non-src-layout path all fall back. Control on the same host and environment: imported through `PYTHONPATH` from the unfixed #400 worktree (pyproject 0.3.0), `VERSION` is `0.2.0`; from this branch, `0.3.0`.

**Related:** DD-062B, DD-172, DD-385, EV-BENCH-267.

## DD-400 — [IMPLEMENTED] `doctor` names the optional tools a single feature needs

**Date:** 2026-10-17. **Status: IMPLEMENTED.** Finding F-P5 (the doctor rows) of the 0142946 release-qualification campaign. `cli/doctor.py`; read-only output.

### Problem

`doctor` had rows for the core packages and binaries but none for scipy, matplotlib, parmed, admet_ai, ssh or sbatch. A user without one of them learned it only when the feature that imports it failed.

### Decision

A second table, `_OPTIONAL_CHECKS`, lists the tools one feature needs (clustering: scipy; figures: matplotlib; OpenMM systems and CHARMM-GUI projects: parmed; the ADMET filter: admet_ai, with the chemprop cap DD-258 requires in its hint; docking overlay figures: pymol2; remote execution: ssh; Slurm submission: sbatch). Each is printed as `OK` or `OFF` with the feature that needs it and a fix hint, and is never counted: the exit code and every profile are unchanged, because a machine without Slurm is complete for everything else. `OFF` is a new word on purpose: the existing test (DD-312) pins that default-profile output carries no `ABSENT`, a profile-only term. A test checks that each listed name is something the package actually imports or runs.

Not added, because nothing in the package imports or runs them directly: networkx, chemprop (reached through admet_ai), antechamber and sqm (they appear only in comments; acpype runs them). scipy and matplotlib are in both MD extras but not in the profile requirements, so under an MD profile they show `OFF` and are not counted. The Colab environment cell counts `[OK` lines in the `doctor` output, so its OK count rises by the optional tools present.

### Evidence

Fast suite from the worktree. `dock2md doctor` on this machine lists the six rows with sbatch `OFF`, exit code as before.

## DD-384 — [IMPLEMENTED] `export-dataset --md-runs`: MD interaction occupancy joined to the docked poses it started from, with "not measurable" kept apart from "absent"

**Date:** 2026-10-16. **Status: IMPLEMENTED** on branch `feat/export-md-occupancy`, from `origin/main` `b794edf`. The owner directed on 2026-10-16 that the DD-361/362 arc continue to this capability (DD-370 addendum). It is not justified by DD-370's result, and no text cites DD-370 as evidence that MD-derived features predict activity.

### Why

The owner's aim (2026-10-13) was output for model builders that no dependency gives alone. PLIP reports contacts in one structure, Vina scores a pose, and GROMACS writes a trajectory. Whether a docked contact persists under simulation is only known once the three are joined, and DD-362 left that join to "its own decision" (DD-362, "Not done").

### What the files allow

An MD workspace never records which docked compound and pose it started from. `input.*.identifier` defaults to `LIG` (DD-167), and older workspaces analysed before DD-238 name every residue chain `X`. The mapping is therefore the user's, written as one CSV row per trajectory (`identifier,pose,workspace`). The design was reviewed before implementation (an independent review with four must-fix findings, all adopted).

### Decision

Read-only over each workspace's own outputs:
- `analysis/interaction_occupancy.csv`, which is residue-level, keyed by `canonical_feature_key`.
- `analysis/retention.csv`, one row per analysed frame, which is occupancy's exact denominator.
- The reference frame's `analysis/interactions/frame_N/complex.pdb`, which is the structure PLIP was given and says which residues the simulated system has.
- `analysis/frame_interactions.csv`, `md.ledger.csv` and `run_manifest.json`.

Nothing is re-analysed, and no MD code changes.

- **Absent and not measurable are different values (DD-204).** For each docked or MD-observed feature, occupancy is `frames_present / frames_analysed` when the residue exists in the simulated system: 0 means it was never seen. When the residue is not in the system the value is blank. A pose that was not simulated has no matrix row.
- **Replicas** are rows that share `(identifier, pose)`. The matrix holds the mean of per-trajectory fractions, each trajectory with equal weight and frames not pooled. The long table keeps each one. A workspace listed twice is refused. A parent folder holding `replica_*` is refused with the way out.
- **Refused**, before anything is written:
  - the pose is not a matrix row
  - the workspace records another compound of this dataset
  - none of the docked pose's residues is in the simulated system; this check is per run, so one mis-mapped run among good ones is caught, and its message names both chain sets
  - a frame count above the analysed frames, or a written fraction that the two files do not reproduce (they come from different analyses)
  - occupancy, retention or frame structures are missing
  - a different occupancy header
- **Warned and recorded:**
  - an identity that cannot be confirmed (`LIG`, or an unrelated name)
  - a first analysed frame sharing no feature with the docked pose
  - force fields or time spans that differ across runs

  The manifest records, per run: the identity check, the frames analysed and their time span, the Jaccard between the docked pose and the first analysed frame, the engine record, and checksums.
- **Outputs**, only with `--md-runs`: `md_occupancy.csv` (one row per trajectory and feature: `in_docked_pose`, `in_schema`, `residue_in_md_system`, frames, fraction and time span) and `features_md_occupancy.csv` (the docking matrix's columns, plus `n_replicas`). `compounds.csv` is unchanged. The card replaces "Molecular dynamics results are not included" with what occupancy is and is not: analysed frames from the equilibrated start, residue-level keys, force-field against PLIP hydrogens, and a user-asserted mapping.

### Tests

`tests/unit/test_dd384_md_occupancy_join.py`, 15 tests, on workspaces with the real file headers:
- the join itself, with blank versus 0
- a docked contact lost in MD
- replica averaging (equal weight, not pooled)
- no row for a pose that was not simulated
- the chain-`X` refusal, and one bad run among good ones
- another compound's workspace, and the `LIG` warning
- a pose not in the matrix, and a workspace listed twice
- a replica parent folder, mismatched analyses, and missing frame structures
- unchanged output without the flag

### Not done

- **Occupancy stays residue-level.** Two hydrogen bonds to one residue are one key (DD-204), and DD-204's atom-level `reference_occupancy.csv` is not joined.
- **Protocol version is not read**, because the workspace manifest does not carry it as a top-level field. Runs under v1 and v2 are therefore not told apart beyond their force field and time span.
- **No convergence measure.** Occupancy describes the trajectories given.

**Related:** DD-204, DD-238, DD-167, DD-139, DD-361, DD-362, DD-370, DD-385.

---

## DD-385 — [IMPLEMENTED] `export-dataset --pharmacophore`: a consensus Pharmit query from the docked poses' interaction points

**Date:** 2026-10-16. **Status: IMPLEMENTED** on branch `feat/export-md-occupancy`, with DD-384. This is a capability by the owner's direction (DD-370 addendum), not a predictive claim.

### Why

DD-362 wrote one typed point per interaction and left clustering "to the tool you load them into". No common tool reads that table, so the step from Dock2MD's output to a screening query was the user's own code. Pharmit was chosen because its parser and example queries are public. The point reader is `readPharmaPointsJSON` in `dkoes/pharmit` `src/pharmarec.cpp`, and the example is `web/examples/cox2.json`, so the file can be written to what Pharmit reads rather than to a guessed schema. LigandScout `.pml`, MOE `.ph4` and Phase files have no public specification to write against.

### Decision

- **Population:** pose 1 (the engine's top pose) of every compound labelled `active` when activity files are given. If none has a matrix row, the export is refused. With no activity files, every matrix compound's pose 1 is used, and the manifest and card say so.
- **Classes:** donor → `HydrogenDonor`, acceptor → `HydrogenAcceptor`, hydrophobic → `Hydrophobic`, aromatic → `Aromatic`, positive → `PositiveIon`, negative → `NegativeIon`. Pharmit has no halogen or metal class, so those points are counted and not written.
- **Clustering, per class, deterministic:**
  1. The seed is the unassigned point with the most distinct compounds within 1.5 Å among the unassigned points, recomputed after each removal. Ties are broken by coordinates, identifier, feature key, then row.
  2. Its cluster is the unassigned same-class points within 1.5 Å.
  3. The centre is the mean over compounds, each compound averaged first, so one compound with many contacts does not pull it.
  4. Support is the share of the population with a point in the cluster.
  5. A same-class feature whose centre lies within 1.5 Å of a better-supported one is dropped.

  Point order does not change the file (tested).
- **Written:** features with support of at least `--pharmacophore-min-support` (default 0.5). If none reaches it, the export is refused.
  - The radius is the RMS spread, floored at the radius Pharmit's own examples use for the class (0.5 for donor and acceptor, 1.0 hydrophobic, 1.1 aromatic, 0.75 ions) and capped at 1.5 Å.
  - The `--pharmacophore-max-enabled` best supported (default 5) are switched on, and the rest are written switched off. Pharmit requires every switched-on feature to match, so a query with ten switched on finds nothing.
- **Direction:** donor and acceptor get `svector`, the mean ligand-to-partner unit vector. Water bridges are excluded, because their partner is the protein atom beyond the water. The vector is written with `vector_on: 0`: what Pharmit's vector means relative to a partner was not verified, so it is offered but not imposed. Aromatic has none, because Pharmit's aromatic vector is a ring normal.
- **With `--md-runs`:** each feature gets `md_compounds` and `residue_occupancy_mean`, the mean over simulated compounds of the occupancy of the member contacts' residue keys. It is named residue-level because another ligand group touching the same residue counts too. Occupancy is reported, never used to switch features on or off.
- **Outputs:** `pharmacophore.json` holds `{"points": [...]}` with only the keys Pharmit's reader and web client use. `pharmacophore_features.csv` holds support, point count, residues, MD columns and vector. The manifest records the rule, radius, thresholds and counts. The card calls the query a hypothesis from docked poses of one receptor, not validated by screening. Populations under three compounds get a card warning and a log warning.

### Tests

`tests/unit/test_dd385_pharmacophore_query.py`, 19 tests:
- support and the threshold
- no class mixing
- per-compound centring
- pose 1 and population only
- halogen and metal counted
- donor direction with water bridges skipped, and no direction for aromatic
- no two same-class centres within 1.5 Å (spheres of features 1.5 to 3 Å apart can still overlap; only the centres are kept apart)
- the enabled cap
- independence from point order
- the refusal when nothing passes
- Pharmit keys only
- through the export: actives, no labels, no flag, settings out of range, and a small population

### Not done

- **Not loaded into Pharmit in a test.** The file follows Pharmit's parser and its example; loading a points-only session in the web client is unverified.
- **Not validated by screening.** No enrichment has been measured for any query.
- **Exclusion spheres from the receptor are not written.**

### Addendum (2026-10-16): review fixes before merge

The PR review of #400 found five defects in DD-384/385 as first committed, all fixed on this branch:

- **Card.** The "No `pharmacophore_points.csv`" line had moved under the `--pharmacophore` branch, so a default export that did write points said it had none. It is back under the points condition, and a test pins it.
- **Clustering cost.** Re-scoring every unassigned point before each seed made the clustering grow faster than the square of the point count (5,000 points: 15 s; 20,000: minutes). Neighbours now come from a 1.5 Å grid, and each point's support is updated as points are assigned, with the best seed taken from a heap. The rule above is unchanged: 20 parametrized tests compare the result with the rule written out directly, including snapped coordinates that give ties and pairs exactly 1.5 Å apart. 5,000 points take 0.45 s, and 20,000 dense points 8.4 s.
- **Blank chain (DD-384).** Residues read from the MD frame wrote a blank chain as an empty string, while feature keys use `_` (`BLANK_CHAIN_PLACEHOLDER`). An all-blank receptor was refused as a chain mismatch. On a mixed one, blank-chain contacts were written as not measurable. They now use the same placeholder.
- **Replica manifest (DD-384).** A replicated `md run` keeps `run_manifest.json` beside its `replica_NN/` folders, so a replica row had an empty engine record and the force-field comparison skipped it. A replica folder now falls back to its parent's manifest.
- **`--overwrite`.** An earlier export's `md_occupancy.csv` or `pharmacophore.json` stayed beside a manifest and card that no longer listed them. With `--overwrite`, a known optional output this export does not write is removed. Without it, the always-written manifest already refuses the directory.

Also fixed: two runs, one without frame times, raised `TypeError` in the time-span comparison.

Left as designed: the DD-384 mapping check needs only one docked residue in the simulated system. It is meant to catch a wholesale naming mismatch (chain X), not a partial one. Partial disagreement is visible per feature as `residue_in_md_system = 0`.

**Related:** DD-361, DD-362, DD-384, DD-370.

### Addendum (2026-10-17): live run, DD-384 and DD-385 (EV-BENCH-267)

Three docked AChE actives, donepezil among them, each had 1 ns of GROMACS MD and went through `export-dataset --md-runs --pharmacophore` with no hand step. The join, its identity check and the Pharmit query were written as specified. The run also showed what occupancy cannot say. Docked donepezil sat 8.8 Å from its crystal pose and kept its own contacts for the whole run, including a Tyr124 hydrogen bond the crystal-pose replicas never form. It never formed the crystal's Phe295 hydrogen bond. So the dataset card's MD paragraph now says that a high occupancy shows a pose kept its contacts, not that the pose is right. A test pins that sentence. The run also exposed DD-399: `dock2md_version` is read from the installed distribution, not from the tree that ran.

### Addendum (2026-10-17): the export states how much MD it was given, and warns below three 10 ns runs per pose (DD-384)

The dataset card's MD paragraph now states the number of trajectories, their lengths and how many there are per simulated pose. The manifest records the same as `trajectory_length_ns`, `trajectories_per_pose` and `guidance`. When any trajectory is shorter than 10 ns, or any pose has fewer than three trajectories, the export logs a warning and the card adds a bullet. The bullet says those runs are below the guidance and that their occupancy should be read as a smoke test. Nothing is refused: the user chooses how much MD to run, and the record says what that choice supports.

The thresholds are guidance taken from the literature, not a tuned parameter. Guterres and Im (*J. Chem. Inf. Model.* 2020, 60, 2189; checked against the paper) re-scored docked poses with three 100 ns replicas per complex. Truncated to 10 ns, the ligand-RMSD ROC AUC was already 0.807 against 0.832 at 100 ns and 0.683 for docking alone. They also found that 100 ns does not refine poses more than 5 Å wrong. EV-BENCH-267 is the local case: one 1 ns run of a pose 8.8 Å off kept its contacts. The shipped `md_standard` template already produces 10 ns of production, and `execution.replicas: 3` supplies the replicas. USAGE ("How much MD") says so and adds that MD occupancy annotates pharmacophore features but does not select or validate them.

Tests: `test_a_single_short_run_is_flagged_as_a_smoke_test` and `test_three_runs_of_ten_ns_meet_the_guidance` in `tests/unit/test_dd384_md_occupancy_join.py`.

### Addendum (2026-10-17): a SMILES for every docked compound, and the card shows how to load the bundle (DD-362 export)

Until now, `compounds.csv` had a `canonical_smiles` only when a ChEMBL activity file supplied one. A user who docked their own library got a dataset with no structures, the first thing a model builder looks for. When no activity file gives a SMILES, the export now computes RDKit's canonical isomeric SMILES from the docked ligand's `ligands/<identifier>.sdf`. `run` keeps that file by default whenever poses or complexes are kept (`keep_ligand_structures`, DD-297). A new last column, `smiles_source` (`activity_file`, `ligand_sdf` or blank), says which source was used, and the manifest counts them. Stereo is read from the 3-D structure, which is the stereoisomer that was docked and that the features describe. The card says that a centre the input left unspecified gets the docked configuration, and that ChEMBL's and RDKit's canonical forms can differ as strings. The card also gains a five-line pandas snippet: features as `X`, labels as `y`, and compound groups for a grouped split. The snippet was checked on the 399-row DD-370 export, which has failed rows.

Test: `test_smiles_come_from_the_activity_file_first_then_the_runs_ligand_sdf` in `tests/unit/test_dd362_model_dataset.py`. Live check: the EV-BENCH-267 export, re-run without activity files, gives SMILES for all three compounds from `ligands/`.
