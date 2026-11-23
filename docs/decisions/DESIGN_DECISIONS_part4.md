# Dock2MD Design Decisions — part 4 of 8

Contains **40 entries**, `DD-139` through `DD-177` in ledger order.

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

## DD-139 — [IMPLEMENTED] Replicas: one trajectory is one sample, and Dock2MD could only ever produce one

The reporting audit found exactly one **mandatory** item Dock2MD could not satisfy at all. Every other gap was a value that was hardcoded, unrecorded, or unexposed — fixable by reading or surfacing something that already existed. This one was a missing capability: JCIM's guidelines require at least three replica simulations, "ideally starting from different coordinates and velocities", with the statistical variance discussed, and the reproducibility checklist asks the same in its convergence section. `dock2md md run` produced exactly one trajectory per invocation.

The practical consequence was worse than the missing feature. A user following the guidelines had to orchestrate replicas outside the tool — and Dock2MD's provenance then described one run of three as though it were the whole study, with no field anywhere indicating otherwise.

### What "independent" is allowed to mean here

Replicas share the prepared system — same topology, same solvated box, same ions — and differ in their initial velocities, drawn fresh per replica from the Maxwell-Boltzmann distribution at the target temperature using that replica's own seed.

This is deliberately **not** described as "different starting coordinates", even though the guidelines mention those first. Generating genuinely distinct starting conformations is a scientific decision with real content — which conformations, from where, sampled how — and it belongs to the user, not to a replica counter. Claiming coordinate independence while only varying velocities would be the more impressive and less honest description. Velocity independence is what one prepared system can express truthfully, and it is the standard minimum the field uses.

### The one real decision: seeds when none was declared

Three cases, and only the third required judgment.

With `protocol.seed` declared, replica *k* uses `seed + k - 1` — consecutive rather than hashed, so a reader reproducing the work can see the relationship between the manuscript's stated seed and the per-replica values without running anything.

With one replica and no declared seed, the result is GROMACS's own `-1` randomize sentinel, exactly as before. A single-replica run must be the run it always was.

With **more than one replica and no declared seed**, Dock2MD draws distinct seeds itself and records them, rather than handing every replica `-1`. Passing `-1` would be the smaller change and would produce genuinely independent replicas — whose seeds nobody would ever learn. That defeats the reason the replicas were requested: the guidelines ask for replicas *and* for seeds to be disclosed. Drawing them here makes the whole set reproducible from `run_manifest.json` alone. This changes no existing behaviour, because multi-replica runs did not previously exist.

Generated seeds are distinct by construction, and that is asserted as a property rather than assumed. Two replicas sharing a seed would run identical trajectories while being reported as independent samples — an error that inflates apparent confidence and is completely invisible in the output.

### Single-replica runs are untouched, structurally

`build_replica_plan(1, ...)` returns the workspace **itself**, not a `replica_01/` subdirectory. No existing path, example, documented output layout, or downstream tool changes for the default case, and `md_stage` in the manifest remains what it always was. Multi-replica runs write `replica_01/`, `replica_02/` … each with its own `sim/`, `analysis/` and ledger, and the manifest gains a `replicas` table alongside — additive, never a reshape.

The zero padding is not cosmetic: unpadded names sort `replica_10` before `replica_2`, which silently reorders every listing a reader compares replicas in.

`md_stage` deliberately stays the **first** replica rather than becoming a list or an aggregate. Every existing consumer keeps working, and the `replicas` table is what tells a reader that `md_stage` is one of several rather than the study — an absent table means a single-replica run, which is exactly the distinction a reviewer needs.

### What this entry does NOT do

It does not compute cross-replica statistics. Aggregating RMSD or interaction occupancy across replicas — with the error bars that make aggregation meaningful — is a genuine analysis capability with its own decisions about what to pool and how, and folding it in here would bundle an analysis feature into an execution one. Each replica produces its own complete analysis report; combining them is the next entry's problem, not this one's, and stating that boundary is better than shipping a half-considered mean.

It also does not refuse a single-replica run. Dock2MD states the three-replica requirement in its own documentation and records what was actually run, but enforcing a journal's submission policy at the tool level would be exactly the authority over scientific validity DD-063A forbids. Exploratory and method-development runs are legitimate.

Related: DD-063A (the no-authority-over-scientific-validity invariant that keeps this from refusing single runs), DD-063B Invariant 4 (seed semantics, extended per replica), DD-069 (the orchestrator restructured here), DD-137 (the provenance section this adds a replica table to), DD-076 (the resume path, now per replica).

## DD-140 — [IMPLEMENTED] The Methods section becomes an output, not a sentence to expand by hand

DD-136 fixed the science, DD-137 recorded it, DD-138 exposed the part worth choosing, DD-139 made replicates possible. This entry is what all four were for: `PROVENANCE.md` now emits a Methods section a researcher can read, check, and adapt — rather than one sentence naming the engine and force field, with everything else left to be reconstructed from a JSON manifest by hand.

The change is small in code and large in what it produces, because the hard part was never the prose. It was that most of these sentences **could not have been written at any length** before DD-137: the box the system actually ended up in, the water count, the PME grid spacing, the LINCS order, the constraint algorithm, the coupling groups — none of it was recorded anywhere.

### What the paragraph states

System construction (box type, margin, water model and count, ions, total atoms, box volume) · force fields for protein and ligand, with the parameterization tool, its version and the charge model · electrostatics (PME, real-space cutoff, grid spacing, order) · van der Waals treatment (cutoff, modifier, switch point, dispersion correction) · constraints and the algorithm with its expansion order and iterations · minimization (algorithm, step ceiling, force criterion) · equilibration split (NVT then NPT, with lengths) · production (length, timestep, temperature with thermostat and coupling constant **and the groups it was applied to**, pressure with barostat and coupling constant) · replicas and their seeds · sampling interval and resulting frame count · engine and version.

That list is the Essential bucket of the reporting checklists, in order, in prose.

### Two rules govern every clause

**A value that was not captured is omitted, never rendered as `unknown` or a plausible default.** A Methods section is a factual claim about what was run. A confident-sounding placeholder is worse than a shorter paragraph, because a reader cannot tell the difference between a value that was recorded and one that was invented to fill a slot. This is asserted directly: with the ligand, solvation and input blocks removed, the paragraph contains neither `None` nor `unknown`, and the clauses that do have data survive their neighbours' absence.

**Nothing is computed from anything except recorded fields.** No re-derivation, no inference about what probably happened. The single computed value is the production frame count, and it comes from the two declared numbers that determine it rather than from counting a trajectory — the renderer touches no files.

### The fallback keys off capture, not off success

An OpenMM run — and any run recorded before DD-137 — carries neither the effective `.mdp` nor the system composition, so most clauses would be empty and a paragraph missing its middle reads worse than the single sentence it replaced. Those runs fall back to `_md_methods_sentence`, which is retained unchanged for exactly this purpose.

The condition is deliberately **the presence of the DD-137 capture markers**, not "did any clause succeed". Keying off success would let one stray force-field clause suppress the fallback and emit a one-line paragraph in its place — which is precisely what the first implementation did, and what the fallback test now pins.

This also means the committed example manifests, which predate DD-137, keep rendering exactly the sentence they always did. That is correct rather than unfortunate: their runs genuinely did not record the values the paragraph would claim, and re-rendering them as a full Methods section would be asserting facts about simulations nobody measured.

### Wording is a correctness concern here

Three details are not cosmetic, because this text is intended to be pasted into a manuscript. GROMACS echoes `Lincs` in `mdout.mdp`; the algorithm's published name is LINCS, and that is what a Methods section says. The water model is rendered as `TIP3P`, not as the lowercase GROMACS filename token. Ion and iteration counts are pluralized against their actual value, so a paragraph never reads "1 iteration(s)" or "1 CL ions".

### What this deliberately does not do

It does not write the convergence or equilibration-assessment discussion the checklists also require ("is an evaluation presented showing the property being measured has equilibrated?"). That is an argument about results, made from analysis a human has looked at — not a fact about configuration, and not something a generator should ghostwrite. Dock2MD states what was run; whether it converged remains the author's claim to make.

Related: DD-137 (the capture without which none of this could be written), DD-136 (the coupling groups now named in the thermostat clause), DD-138 (the advanced parameters that appear when set), DD-139 (the replica and seed clause), DD-098 (which wired these artifacts into `md run`), DD-062B (the renderer and its "edit this paragraph" contract).

## DD-141 — [IMPLEMENTED] A workflow file can finally express a reproducible run: DD-130 Rule 2, `dock_only`, and the last unresolved audit rows

DD-130 opened with a contradiction the project held against itself: `embedding_seed` is recorded in the run manifest *because it is reproducibility-relevant*, and has no YAML representation, so the file users are told to version-control cannot state it. Rule 1 (record it) shipped. Rule 2 — decide, for every manifest-recorded parameter, whether it belongs in the workflow file — was deferred. This entry is Rule 2, and it closes the Interface Consistency Audit's finding R1: *the workflow file cannot express a reproducible run.*

Six parameters were manifest-recorded, classified in the audit's Part B as **"Scientific policy"** with DD-130 as their source, and reachable only from the command line: `allow_salts`, `optimize_existing_3d`, `include_hetatm`, `n_conformers`, `embedding_seed`, `validate`. After DD-135 made provenance invocation-independent, they were the last thing that was not — a user could commit a workflow YAML, re-run it exactly, and get different chemistry.

### The premise correction that shapes the resume section

The execution brief for this entry stated that it changes `effective_configuration`, that existing checkpoints therefore become incompatible, and that the DD must document why. **Verified against source: that is not true, and the reason is worth recording rather than quietly working around.**

All six parameters are *already* keys in `run_manifest.build_effective_configuration` (DD-130 Rule 1 put them there) and *already* keys in `resume._snapshot_effective_config` — five since DD-058E, `validate` since the DD-133 addendum. Exposing them in YAML adds no key to either dictionary. A workflow that does not set them produces byte-identical values from `RunConfig`'s own defaults, and therefore a byte-identical fingerprint.

**Existing checkpoints remain compatible.** What changes is that a YAML can now *cause* a mismatch by setting a value the original run did not — which is the fingerprint working as designed, not a migration cost. This is the third time in this milestone that a "this will break checkpoints" assumption has needed checking against source, and the second time it was wrong; the pattern is that adding a *key* breaks checkpoints while adding a *way to set an existing key* does not.

One new key does enter `effective_configuration` (`ligand_input`, below), and that genuinely does not affect resume either: the manifest's `effective_configuration` and the resume fingerprint are separate dictionaries built by separate functions, a distinction DD-135 Decision 4 already had to name.

### Placement: two sections, mirroring pipeline stages

The YAML's existing top-level sections are stages — `docking`, `score_gate`, `interactions`, `ranking`. The six parameters split cleanly by consumer, and the split matches two stages the vocabulary never had names for:

**`ligand_preparation:`** — `smiles_column`, `id_column`, `sheet`, `allow_salts`, `optimize_existing_3d`, `n_conformers`, `embedding_seed`. Everything that turns a library file into dockable 3D ligands. The first three reach `discover_ligand_candidates`, the last four reach `LigandPreparer`; from a user's position that is one stage, and splitting it into "reading" and "preparing" would add a namespace to express a distinction only the call graph cares about.

**`complex_reconstruction:`** — `include_hetatm`, `validate`. Both reach `BuildConfig`, and both decide what the analysis stage is given: `include_hetatm` decides whether waters and metals survive to be seen at all (without them PLIP cannot report `water_bridge` or `metal_complex`), and `validate` decides which reconstructed complexes are admitted. Named for the codebase's own term (`BuildEngine.reconstruct`) rather than `complex:`, which would collide with the existing `complex_requirements` section — a real ambiguity, not a stylistic one.

Two sections rather than one: mixing "how the ligand library is read" with "how the protein–ligand complex is built and checked" under a single `preparation:` heading would put the receptor-side and ligand-side questions in the same box. Two rather than four: DD-134 declined a seventh namespace for one key, and the same reasoning applies to splitting these further.

Every key is CLI-overridable on the existing CLI > YAML > default precedence, with no new merge rule. `--no-validate` maps to `validate: false`, the one place where the flag's name and the key's name differ, because the flag negates and the key states.

### `dock_only`: one way to say it, by making the existing key true

There were two spellings of "dock only", and one of them was a lie. `interactions.enabled: false` is documented in USAGE.md as "disable PLIP" and in `workflow_advanced.yaml` as the switch for "a docking-and-score-only run". It has **no runtime effect whatsoever** — `RunEngine` never reads it. It is a parse-time guard that rejects interaction-derived ranking metrics and nothing more. Meanwhile `dock_only`, which really does skip reconstruction, PLIP and ranking, was reachable only as `--dock-only`.

The fix is not a new key. `interactions.enabled: false` now sets `RunConfig.dock_only`, so the documented meaning becomes the real one and there is exactly one YAML spelling. This is the right direction because the two statements are the same statement: reconstruction exists only to feed PLIP, so "do not analyse interactions" *is* "stop after docking". Adding a separate `dock_only:` key beside a broken `interactions.enabled` would have left two spellings, one of which still lied.

Three consequences are handled explicitly rather than left to surprise:

*It requires somewhere to put the poses.* `RunConfig.__post_init__` has always required `keep_raw_docking_output` for a dock-only run, because the preserved poses **are** the deliverable. `interactions.enabled: false` without `output.keep_raw_docking_output` is therefore refused at parse time, in the parser's own vocabulary rather than by letting `RunConfig`'s message surface with a field name no YAML user has seen.

*It ends ranking, not just interaction-derived ranking.* Before this entry, `interactions.enabled: false` alongside `ranking: {primary_metric: docking_score}` parsed happily and ranked, because the key did nothing. It is now refused, rather than silently producing no `final_ranking.csv`. That refusal is the honest form of the behaviour change: any document combining them was already relying on the key being inert.

*The existing guards were already correct.* The four parse-time rejections keyed on `interactions_enabled` — interaction-derived metrics, `poses_per_compound != 1`, `eligibility`, `binding_requirements`/`complex_requirements` — all state exactly what a dock-only run cannot have. They needed no change, which is evidence the key's *intended* meaning was always this one.

### Part B's unresolved rows, resolved

**`top_n` / `top_percent` on the run path — REJECTED, not deferred.** These select a fraction of a population, and `dock2md run` is a streaming, one-candidate-at-a-time pipeline (DD-024) that does not have the population until it is finished. DD-024 chose an absolute, engine-aware threshold for exactly this reason and recorded that `--top-percent`/`--top-n` are "structurally incompatible with this command's streaming design". Exposing them in YAML would require either buffering every candidate (abandoning streaming) or applying them to a partial population (a silently wrong answer). They remain available on `screen`, where the whole population genuinely exists. This is a rejection on architectural grounds and should not be revisited without revisiting DD-024.

**`id_column` / `smiles_column` / `sheet` — EXPOSED.** The audit called them "arguably dataset binding rather than protocol", and that framing is what kept them unresolved. It does not survive contact with the actual failure: the workflow file already declares `ligands:`, and a file that names its input but cannot say which column of it holds the SMILES has not specified its input. Changing `smiles_column` changes which molecules are docked — that is not binding, it is the experiment. They join `ligand_preparation:` and are recorded in `effective_configuration`, which also closes DD-130's open question 1 for these three keys (a YAML key absent from the manifest is the mirror-image gap: settable but unrecorded).

They stay **out** of the resume fingerprint, keeping the DD-133 addendum's recorded classification unchanged: the library's contents are pinned by `candidate_index` ordering, and `ligands` itself is excluded on the same grounds. Changing this would be its own decision.

### What this does not do

`prepare_batch_size` stays CLI-only, and its existing justification is now the stronger one by contrast: it produces byte-identical output at every value (DD-126 measured this), so exposing it would ask users to configure something that cannot change their results. `keep_prepared_inputs` stays CLI-only per DD-052C's own scope. CLI/YAML flag asymmetries in the other direction — `--autobox-residues` and `--workers` having no CLI flag — are deliberately not touched here; they are their own entry.

### Verification

Every claim is pinned by a test rather than argued. That all six parameters are now reachable from YAML is asserted by loading a document that sets each to a non-default value and reading them back off `RunConfig`. That the two entry points remain equivalent is asserted by building the same run both ways and comparing `build_effective_configuration` outputs for equality — the DD-135 property, re-checked under the new keys. That resume stays invocation-independent is asserted by capturing a fingerprint from a YAML-configured run and checking it against the equivalent flags-only `RunConfig`, in both directions.

The checkpoint-compatibility claim is asserted directly, because it is the one the brief expected to fail: a fingerprint captured before these keys existed — simulated by a config using only defaults — still validates against a config parsed from a YAML that sets none of them.

Related: DD-130 (Rule 2, which this completes; Rule 1 and its classification pass supplied Part B), DD-135 (invocation independence, whose shared `build_effective_configuration` these keys flow through automatically), DD-024 (the streaming design that rejects run-path `top_n`/`top_percent`), DD-133 addendum (the resume-fingerprint classification these keys leave unchanged), DD-126 (`prepare_batch_size`'s byte-identical justification), DD-052C (`keep_prepared_inputs`' scope), `docs/INTERFACE_CONSISTENCY_AUDIT_2026Q3.md` (R1 and Part B).

## DD-142 — [IMPLEMENTED] One owner for CLI→YAML overrides, the last two missing flags, and `admet_prediction` → `admet_filter`

The last API-consistency entry. DD-141 made every scientifically meaningful option expressible in YAML; this makes the two interfaces agree, and then the workflow API is closed.

The rule it establishes, and which the tests enforce rather than restate:

> Every scientifically meaningful workflow option is expressible from both YAML and the CLI, unless it is deliberately excluded and the exclusion is recorded.

### The defect that made this more than a naming pass

`dock --config` and `run --config` each build their own `cli_overrides` dictionary, by hand, from two hand-maintained lists of attribute names. **The lists have diverged.** `run` forwards `allow_salts`, `optimize_existing_3d`, `include_hetatm`, `validate` and `embedding_seed`; `dock` does not. So `dock --config wf.yaml --include-hetatm` parses the flag, accepts it, and silently discards it — producing a run with no water or metal atoms and no warning.

This is DD-130's original bug, still live in the sibling command. DD-130 fixed it in `run` by adding five names to `run`'s list, which is exactly the repair that guarantees the next occurrence: the fix was applied to a copy rather than to the thing that was copied.

DD-141 then reproduced it a third time from the other direction. It added `smiles_column`, `id_column` and `sheet` as YAML keys and taught the parser to accept them as overrides — but **neither** command forwards them, so `run --config wf.yaml --smiles-column SMILES` is accepted and dropped. The flag existed, the key existed, the parser was ready, and the one line joining them was missing in two places at once.

Three occurrences of one defect is not three mistakes. It is a missing owner.

A fourth was found *by the property test written for this entry*, not by inspection: `--ligand-reference` reached `RunConfig` on the flags-only paths and was silently dropped under `--config`, because the parser consulted only the document for that key. It had been that way since the flag existed. That the test found it before the entry shipped is the argument for writing the property rather than the four fixes.

### Decision 1 — one collector, two callers

`_collect_workflow_overrides(args)` is now the single place a parsed argument namespace becomes a `cli_overrides` dictionary. Both `dock` and `run` call it; neither maintains a list. It is driven by one table of `(attribute, override key, forwarding rule)`, where the rule is one of three kinds rather than ad-hoc `if` statements:

- **scalar** — forwarded when not `None`, which is how an unset scalar flag is spelled.
- **store_true** — forwarded *only when true*. An omitted `store_true` flag defaults to `False`, and forwarding that `False` would silently override a YAML `true`. This is DD-054D's rule for `--autobox-receptor`, now applied uniformly instead of being restated at each site.
- **inverted** — `--no-validate` forwards `validate: false`, the one flag whose name negates the key it sets.

The command-specific parts stay with their commands: `dock` still forces `dock_only: True` and maps `--output` to `keep_raw_docking_output`, because those are what `dock` *is*, not overrides it happens to share.

The result is that adding a flag to `_add_docking_target_args` or `_add_docking_engine_args` and adding its name to the one table is the whole job. A test asserts the property directly — every CLI flag on the shared helpers is either in the table or in an explicit, named exclusion set — so the fourth occurrence of this defect fails the suite instead of shipping.

### Decision 2 — the two missing flags, and one DD-141 left behind

`--autobox-residues` joins the other three box modes in `_add_docking_target_args`, taking the same chain-qualified tokens as the YAML key (`A:41`, `A:HIS41`), space-separated. Its absence was the asymmetry the DD-127→134 audit found: three of the four box modes had flags, and the fourth was YAML-only for no recorded reason. `validation.validate_exclusive_box_modes` already owns mutual exclusion (DD-132), so the new flag needs no exclusivity logic of its own — it participates by existing.

`--workers` joins `_add_docking_engine_args`, mirroring `execution.workers`. `--resume` already existed for the sibling key in the same YAML section, which is what made the gap visible.

`--poses-per-compound` is added in the same pass. It is DD-134's key, scientifically meaningful by that entry's own argument, and had no flag — the same class of gap as the two named above, found by the same audit, and excluded from it only by an accident of when each was noticed.

### Decision 3 — `admet_prediction` → `admet_filter`, alias not rename

The section is renamed to sit alongside `property_filter`, which it is the direct analogue of: both remove compounds before docking, one by computed descriptors and one by predicted endpoints. `admet_prediction` names the mechanism; `admet_filter` names what it does to your library, and matches the vocabulary already used one section above.

**`admet_prediction` keeps working, indefinitely, emitting a deprecation warning** through the existing `WorkflowConfig.deprecation_warnings` channel that DD-074A built for exactly this — no new mechanism, and the warning is printed by the CLI's existing `Warning:` convention. Declaring both is an error rather than a merge, matching how `eligibility`/`binding_requirements` and every other paired spelling in this parser behave.

**The internal names do not change.** `RunConfig.admet_prediction_enabled` and `admet_endpoint_thresholds` keep their names, and so do the `effective_configuration` and resume-fingerprint keys built from them. This is the load-bearing part of the decision, and it is deliberate rather than lazy: those two keys are compared by `resume._snapshot_effective_config`, so renaming them would make every existing checkpoint refuse to resume — and worse, a run configured with `admet_filter` would not resume against an identical run configured with `admet_prediction`, because the fingerprint would encode which *spelling* was used rather than what was computed.

The alias therefore normalises in the parser, before any config object exists. By the time a `RunConfig` is constructed the two spellings are indistinguishable, which is what makes them genuinely equivalent rather than merely both accepted. A test asserts that equivalence in both directions.

### What stays CLI-only or YAML-only, deliberately

The rule above says "unless deliberately excluded and recorded", so the exclusions are recorded here rather than left as absences:

**YAML-only, no flag.** Structured configuration that a flag cannot express without inventing a mini-language: `ranking` (strategy, metrics, weights), `eligibility`/`binding_requirements`/`complex_requirements` (nested AND/OR contact expressions), `property_filter.descriptors` and `admet_filter`'s eleven endpoints (per-key min/max pairs), `flexible_docking.residues`. Engine-tuning knobs that belong to one engine — `ga_run`, `ga_num_evals`, `n_runs`, `cnn_scoring`, `timeout` — plus DD-060B's binary-path overrides, which that entry already recorded as YAML-only.

**CLI-only, no key.** `prepare_batch_size`, because DD-126 measured that it produces byte-identical output at every value, so a YAML key would ask users to configure something that cannot change their results. `keep_prepared_inputs`, per DD-052C's own scope. `--config`, `--overwrite`, `--quiet` and `--output`, which describe this invocation rather than the experiment — the ephemeral/persistent line DD-130 drew.

### Resume compatibility

Unchanged, and this is checkable rather than asserted: no key enters or leaves `effective_configuration` or `_snapshot_effective_config`, because the alias normalises before either is built and the three new flags set fields that already existed. Existing checkpoints resume. A run written with `admet_filter` resumes against the identical run written with `admet_prediction`.

### Verification

The single-owner property is the one worth testing, so it is tested as a property: every flag defined on the two shared parser helpers must appear in the override table or in a named exclusion set, which fails on a future flag added without wiring. Alongside it, `dock --config` and `run --config` are asserted to produce identical overrides from identical arguments — the divergence that started this entry, pinned so it cannot silently return. The alias is tested for equivalence, for the deprecation warning, and for the both-spellings-at-once refusal.

Related: DD-130 (whose Rule 1 fix this generalizes from one command to the mechanism), DD-141 (whose input-binding keys were left unforwarded), DD-127 (which deferred the `admet_filter` rename and required it be an alias migration), DD-074A (the deprecation-warning channel reused here), DD-054D (the store_true forwarding rule now applied uniformly), DD-132 (box-mode exclusivity, which `--autobox-residues` joins without new logic), DD-128 (`autobox_residues`), DD-134 (`poses_per_compound`), DD-058D (`execution.workers`), DD-126/DD-052C/DD-060B (the recorded exclusions).

## DD-143 — [IMPLEMENTED] Execution becomes an infrastructure layer: the same workflow, run anywhere, without the workflow knowing

Every entry before this one concerns what Dock2MD computes. This one concerns where it computes it, and its whole purpose is to keep those two questions from ever meeting again.

> A workflow file describes the science and nothing else. An execution profile describes the environment and nothing else. Neither file changes when the other does, and neither one can name a key belonging to the other.

The rule is stated as a property rather than an intention because it is enforced by a test that reads the source: `dock2md.dispatch` imports nothing from `workflow_config`/`md_workflow_config`, and the two schemas' allowed-key vocabularies are asserted disjoint apart from `meta`. A promise in a docstring erodes the first time a key is convenient in the wrong file; a promise that fails the suite does not.

### The shape of the problem, and the shape that was rejected

The obvious implementation of remote execution is to parse the workflow file, find `receptor:` and `ligands:`, upload each, and rewrite the paths. It is also the wrong one. It makes the execution layer a consumer of the scientific schema, so every workflow key added afterwards becomes a latent remote-execution bug — a new path setting that nobody remembers to teach the uploader about, failing silently on a cluster months later.

The unit of transfer is therefore a **directory**: the one containing the workflow file. It is uploaded whole, the ordinary `dock2md run` command runs inside it on the far side, and results come back. This works without any schema knowledge because `load_workflow_config` already resolves relative paths against the config file's own directory, so an unmodified `receptor: receptor/receptor.pdb` resolves identically at `~/dock2md/runs/<id>/`.

What that model cannot survive is a config that reaches outside its directory — an absolute `/home/me/data/receptor.pdb`, or `../shared/library.sdf`. Those files do not exist on the execution host, and the failure must happen locally, before any bytes move.

The obvious implementation of *that* check would be to look at `receptor`, then `ligands`, then `ligand_reference`, and so on — which would hardcode the scientific schema into the very layer this entry exists to keep clear of it, and would silently stop covering any path key added later. So the check is **structural**: it walks the resolved config object's dataclass fields, at any depth, and requires every `Path`-valued one to live under the staging root. A path setting added to `RunConfig` next year is covered on the day it is added, by nobody's effort. `dispatch/staging.py` consequently imports nothing from the config modules at all — the caller passes the already-loaded object — which is what makes the separation guard a real check rather than a courtesy.

Local runs are exempt from the check, and this is the single most important backward-compatibility detail in the module. Nothing is being relocated, so an absolute input path is valid and always was; refusing it would break existing users for no reason.

### Decision 1 — `DispatchEngine` is the universal entry point, because attached local is a direct call

Every `dock2md run` passes through `DispatchEngine`, including a bare invocation with no `--execution` profile. One path means logging, provenance, cancellation, retrieval-on-failure and progress reporting are written once and are automatically true for every backend that will ever exist, rather than implemented for SSH, forgotten for Docker, and half-implemented for whatever follows.

This was not the first proposal. The first proposal entered the dispatch layer only when a profile was supplied, on the argument that routing a bare invocation through a backend means re-invoking `dock2md` as a subprocess of itself — which would change exit codes, tracebacks, signal handling and the progress writer, all user-visible. **That argument was wrong, and the correction is the load-bearing part of this entry.** It conflated two independent things. The process boundary is a property of SSH and of detached execution; it is not a property of the lifecycle. `LocalBackend` in attached mode implements `submit()` as *calling* `RunEngine(config).run()` in this interpreter — no fork, no serialization, no argv round trip. Behaviour is preserved by construction, because the call is literally the one `cli.py` made before this layer existed.

The invariant, stated so it cannot be eroded by a later convenience:

> An attached local dispatch calls the run entry point directly, in this process. It never re-invokes `dock2md` as a subprocess.

`LocalBackend` refuses rather than substituting a subprocess when no in-process form is supplied, precisely so the fallback that would break this cannot happen quietly.

The corollary is the visible one. A `RunEngine` failure propagates **as itself**: a `DockingRunnerError` stays a `DockingRunnerError`, with its message and its suggested fix, because there was no boundary for anything to be lost across. `JobFailedError` exists only for a run that genuinely crossed a process boundary, where an exit code and a log tail are the truthful maximum any backend can report. One execution path, two error vocabularies — not one path and one pretend vocabulary. This asymmetry is a real limit of remote execution rather than a design choice, and it is documented rather than smoothed over.

One consequence had to be handled explicitly: `DispatchEngine` emits nothing by default. A bare `run` now passes through it, so any unconditional progress line — "workspace: …", "job completed" — would be new output on a command whose observable behaviour must not change. The CLI supplies an emitter only when a profile was given, which is exactly when the user has asked to be told where their run is happening.

Also worth recording: this is only safe *now*. DD-141 made a workflow file able to express a reproducible run, and DD-142 gave CLI→YAML overrides a single owner. Before those two, a command could not round-trip to argv without silently dropping a flag, and a universal dispatch path would have had a hole in it.

### Decision 2 — a backend is a transport; a scheduler is job control

Slurm is deliberately **not** a sibling of SSH.

A backend answers "how does Dock2MD reach the machine that will run this command" (`local`, `ssh`; later Docker, cloud). A scheduler answers "how is the command queued once that machine is reachable" (`none`, and `slurm` next). They compose as a product rather than nesting as a hierarchy.

A `SlurmBackend` beside an `SSHBackend` would have to reimplement connection handling, and `PBSBackend` would reimplement it a third time — while still being unable to express `backend: local, scheduler: slurm`, which is exactly what you have when you are already sitting on a login node. Factored this way, every `Scheduler` is six methods that produce or parse a string, perform no I/O, and do not know whether their output will run here or at the end of an SSH pipe. Adding PBS costs one such class and touches no transport code at all.

`backend: slurm` survives as a **profile spelling** and is normalized by the loader to the pair it means. Users think "I run on Slurm"; the code needs "SSH transport, Slurm job control"; the alias table is the one place either vocabulary has to know about the other.

`DirectScheduler` — the no-scheduler conformer — is a real implementation rather than a null object. Launching a process that survives the SSH connection closing (`setsid`, so it does not die with the session's process group on `SIGHUP`) and then reliably learning its exit code afterwards is genuine work: a PID vanishes identically whether a run finished, crashed, or was killed, and PIDs are reused, so the job script records its own exit code to a file. That file turns three indistinguishable situations into one number.

### Decision 3 — file transfer is abstracted, and `scp` is refused with its reason

Two conformers ship, which is what justifies the abstraction existing at all under this project's "abstract only after the pattern repeats" restraint (DD-080/DD-084A). `rsync` is the default: incremental, and resumable after an interrupted transfer. `tar` streamed over the same SSH connection is the portable fallback, needed because `rsync` is genuinely absent from many compute nodes and from nearly every minimal container.

`transfer.method: scp` is rejected, with an error that says why rather than merely that. `scp` has no exclusion mechanism at all, so a profile's `upload.exclude` could only be honoured by ignoring it — which, for a project directory that has ever held a trajectory, means silently uploading gigabytes the user explicitly asked to skip. Accepting the spelling and quietly discarding its semantics is the failure mode this project has spent DD-130/DD-141/DD-142 removing from the workflow API; it is not being introduced here.

Transport is the system `ssh`/`rsync` through `subprocess`, not a Python SSH library. This is the established pattern for every external tool Dock2MD drives — `gmx`, `smina`, `plip`, `acpype`, `cgenff_charmm2gmx.py` all go through `resolve_binary` + `subprocess` — and here it also inherits `~/.ssh/config`, `ProxyJump`, agent forwarding, Kerberos and `ControlMaster` multiplexing for free, adds no dependency to a package that pins its dependencies hard, and keeps every action reproducible by hand. For a tool whose premise is reproducibility, "you can paste this command yourself" outweighs typed exception classes. A `paramiko`/SFTP conformer plugs in behind `FileTransfer` without touching backend code.

Two SSH options are load-bearing rather than stylistic. `BatchMode=yes` is always set, because without it a host-key or password prompt turns a detached 24-hour run into a process blocked forever on stdin that nobody is watching; a test asserts it is present. `ControlMaster` multiplexing is always set, because a dispatch opens one connection per poll for hours, and most clusters rate-limit authentications.

### Decision 4 — defaults chosen against the failure that actually hurts

Four defaults are scientific judgements, not neutral choices, and are recorded as such.

**A failed run still downloads its output.** `transfer.download.on_failure` defaults to true. The case that matters is a long simulation killed at its walltime limit, where the partial output is the entire value of the hours already spent; a framework that discards it is worse than no framework.

**A failed workspace is never cleaned up**, whatever the cleanup policy says. `cleanup: remove` means "tidy up after a successful run", never "destroy the only record of why this failed". For the same reason, a *submission* failure leaves the populated workspace in place — an uploaded, unsubmitted workspace is the most useful thing to have when debugging a rejected scheduler request, and it can be retried without re-uploading.

**`UNKNOWN` is tolerated for several consecutive polls before it becomes failure.** It is a real transient state: the gap between a Slurm job leaving `squeue` and appearing in `sacct`, or one flaky network moment. Treating the first occurrence as failure would abort healthy twenty-hour runs. The tolerance is counted in polls rather than seconds so it scales with whatever `poll_interval` the user set.

**Trajectories are not downloaded by default.** They are the expensive class — routinely gigabytes — and pulling them across a login node by default would make a first remote run a bad experience.

Two profile documents are refused outright that YAML would happily accept. `resources:` with no scheduler is an error, not a silent ignore: CPUs, memory, GPUs, walltime, partitions and accounts are requests a *scheduler* grants, and a profile declaring `walltime: 24:00:00` and then running `nohup` has expressed an expectation nothing will honour — twenty-four hours later being the worst possible moment to discover it. And `cleanup: remove` together with `download.results: false` is an error: individually reasonable, together they delete a run's only copy of its own output.

`environment:` (modules, conda environment, prelude) ships in v1 rather than being deferred as polish, because without it the feature demonstrates well and fails on every real cluster. A non-interactive SSH session sources no login profile — most `.bashrc` files short-circuit at the top for non-interactive shells — so `module`, `conda activate` and the user's own exports are simply absent. `conda activate` in particular is a shell function defined by a hook, not a binary on `PATH`, which is the single most common way a remote job dies instantly. Every other part of this layer could be built incrementally; this part is load-bearing on contact with reality.

### CLI

`--execution PROFILE.yaml` selects a profile; its presence is the only thing that changes which backend the engine resolves. `--execution-dry-run` prints the workspace, the transfer filters, the exact remote command line and the generated job script, and connects to nothing — the way to debug a cluster profile without spending a queue slot. `--detach` submits and returns the job id and workspace.

`--execution` requires `--config`, because a dispatch stages the config file's own directory and names it on the far side; the flags-only invocation has no such file. That invocation still goes through the same lifecycle — there is one execution path, with no exceptions — it simply cannot be dispatched anywhere.

The remote command line is derived from the user's actual `sys.argv` rather than rebuilt from parsed values. Rebuilding it field by field would mean maintaining a second, silently drifting copy of every flag `run` accepts — precisely the defect DD-142 removed for CLI→YAML overrides, and one whose failure mode here is a remote run that quietly omits a flag and produces different science. Two edits are applied and no others: the three dispatch-only flags are dropped, since they describe this invocation rather than the remote one, and `--config` is rewritten to its path relative to the staging root.

### Provenance

A remote run writes its `run_manifest.json` and `PROVENANCE.md` on the machine that actually executed it, and they are downloaded with the rest of the results. They therefore record the real execution host, which is correct: the science happened there. A stage-decomposing design would have got this wrong. No dispatch metadata is added to those artifacts — where a run was dispatched from is execution information, and this entry's whole rule is that execution information does not enter scientific provenance.

### Enabled, not built

Nothing below has a configuration key, a placeholder, or a disabled class. Each brings its own vocabulary when it ships.

- **Slurm submission.** The `Scheduler` seam exists and `DirectScheduler` conforms to it; `SlurmScheduler` is the only missing piece, and it should touch no existing file. That property is this entry's own falsifiable claim about the factoring.
- **PBS, LSF, Docker, Apptainer, and cloud backends.** What the two-axis factoring is for.
- **`dock2md md run --execution`.** The extension most worth doing after Slurm, since a long MD job is the workload that most wants a cluster. Deliberately out of scope here: proving the architecture on one command first is cheaper than proving it on two.
- **A `notifications:` section.** Explicitly considered and rejected as a *reserved* namespace. An empty placeholder is configuration for an unimplemented capability, and the mechanism that makes reserving it unnecessary already exists: purely additive keys do not gate on a schema-version bump (see `workflow_config.py`'s note at the `binding_site` addition), so `notifications:` can be added later at `schema_version: 1` without breaking a single existing profile.

### What is tested

Around ninety tests, none of which touch a network: `SSHBackend` takes its subprocess runner by injection, so the argv it builds — the thing worth testing — is fully observable, and the staging plan is pure enough that `--execution-dry-run` is a complete preview rather than an approximation.

The backward-compatibility invariant is tested directly rather than by proxy: an attached dispatch is asserted to run in the same process ID, to emit nothing on either stream, and to let the original exception propagate with its own type and message. An absolute input path is asserted still to work locally.

The separation guard reads the source with `ast` and asserts no dispatch module *imports* the scientific layer — not "does not currently call", since an import is the smallest unit of coupling that can grow — and asserts the two schemas' key vocabularies disjoint in both directions. The mirror check is the one more likely to fire: someone adding `host:` or `walltime:` to a workflow file because it was convenient.

The rest pin the properties whose absence fails silently or expensively: `BatchMode=yes` always present, connection multiplexing enabled, a per-dispatch subdirectory always created (two runs sharing a working directory would interleave outputs and each other's checkpoints), the remote home directory resolved server-side rather than guessed, the trailing slash that distinguishes copying a directory's contents from copying the directory, `ssh` exit 255 classified as a connection failure rather than a job failure, a dropped poll classified `UNKNOWN` rather than `FAILED`, and download-on-failure actually occurring. Two profile-loader defects were found by these tests during the entry's own implementation: an explicit `scheduler: none` was indistinguishable from an omitted one and so could not contradict `backend: slurm`, and an empty `meta:` block skipped version validation entirely because truthiness cannot tell "opted in and forgot the version" from "no meta block".

Related: DD-141 and DD-142 (which made a reproducible run expressible from a file and gave overrides one owner, the precondition for a universal dispatch path), DD-085 (`execution_preferences`, device/thread intent — a different layer from this one, and the reason this package is named `dispatch`), DD-066 (`execution_policy`, the scientific gatekeeper, likewise), DD-080/DD-084A (the abstract-only-after-the-pattern-repeats restraint applied to `FileTransfer`), DD-132 (a single semantic owner for a rule checked at more than one layer, the pattern the separation guard follows), DD-130 (accepting a flag and silently discarding it — the failure mode `scp` is refused to avoid), DD-073 (`resolve_binary`, the external-tool policy the SSH transport follows).

### DD-143 addendum — [IMPLEMENTED] Phase 5: Slurm, and what implementing it proved about the factoring

Written as an addendum rather than as DD-144 because no architectural decision changed. Slurm was implemented to falsify DD-143's central claim — that job control and transport are separate axes, so adding a scheduler costs one class and nothing else — and the claim held. What follows is the evidence, including the one place it did not.

**The protocols were not touched.** `DispatchEngine`, `backend.py` (the `ExecutionBackend` protocol and every value type), and the six-method `Scheduler` protocol have a zero-line diff across the whole of phase 5. `SlurmScheduler` opens no connection, performs no I/O, imports no backend, and does not know whether its `sbatch` will run on this machine or at the end of an SSH pipe. Its thirty-nine tests need no cluster, no `sbatch` binary and no network, which is the same claim stated as a property: if a scheduler test had needed a connection, the axes were not separate.

**Two implementation changes were required, neither of them a decision.** `_render_body` — the shared job-script helper — gained a `directives` parameter, because `#SBATCH` lines must sit between the shebang and the first executable line. Every batch scheduler stops scanning for directives at the first command, and one placed a line too late is not an error but silently ignored, which is the worse outcome; the shared helper now owns that placement so no scheduler has to remember it. This is a parameter on a module-internal function, not a change to the protocol, and it is the concrete form of "the two scripts differ by a header, not by their structure" — asserted directly by a test that finds the entire `DirectScheduler` body inside the Slurm one.

The second is `build_scheduler(profile)`, hoisted into `scheduler.py` as the single owner of "which scheduler does this profile mean".

**The defect that hoisting fixed is the honest part of this addendum.** `SSHBackend` had a private `_build_scheduler`; `LocalBackend` had none and hardcoded `DirectScheduler()`. So `backend: local, scheduler: slurm` — submitting from a login node you are already sitting on — silently ignored the scheduler and ran the job directly on that node. That combination is the exact case DD-143 used to argue Slurm must be a scheduler rather than a backend, since a `SlurmBackend` sibling of `SSHBackend` could not express it. **The argument was right and the implementation did not honour it**, which is a defect in one call site rather than in the factoring, but it is precisely the kind of duplication that makes a correct factoring look wrong a year later. It was found by implementing Slurm, not by review, and it is the strongest argument in this addendum for building the second conformer rather than reasoning about it.

`LocalBackend.preflight` gained the submit-binary check `SSHBackend` already performed remotely, asked of this machine — `scheduler: slurm` on a laptop with no `sbatch` is now refused before a workspace exists.

**Monitoring is where the real work was**, and it is worth recording because it is the part a future scheduler will need to copy the shape of rather than the code. `squeue` is authoritative while a job is queued or running, then the job leaves it entirely within about a minute. `sacct` holds the final state, but only where the accounting database is configured, and its record can lag the exit by seconds. Neither is sufficient. Each poll therefore consults three sources in one round trip, ordered by trustworthiness: `squeue`; then the exit-code file the job script already writes, which needs no accounting database at all and is immune to lag; then `sacct`, reached only when a job left the queue *without* recording an exit code — precisely the case that means it was killed, and the only place `TIMEOUT`, `OUT_OF_MEMORY`, `NODE_FAIL` and `CANCELLED` are distinguishable. Silence from all three yields `UNKNOWN`, never `FAILED`: a slow accounting database must not abort a healthy twenty-hour run, and that tolerance belongs to `DispatchEngine`, which already owned it, not to a parser. Slurm's own state string is preserved verbatim, so `CANCELLED by 1001` reaches the user as `CANCELLED by 1001` — the string they will find in their cluster's documentation.

Resource directives are emitted only for declared fields. A default invented here would be a request the user never made, which on a shared cluster is someone else's job not starting. `cpus: N` becomes `--ntasks=1 --cpus-per-task=N`, because Dock2MD runs one process that may use many cores; `--ntasks=N` would start N independent copies of the same run, each overwriting the others' output.

**One existing test was rewritten rather than deleted.** `test_no_shipped_template_declares_an_unimplemented_capability` asserted that no shipped template offered a `scheduler:` key at all, which was correct while none was implemented. It now asserts the same rule against the current implemented set, so a future PBS template fails it until `PBSScheduler` exists. Deleting it once it became inconvenient would have removed the guard that makes checklist point 3 enforceable; this is the DD-132 lesson about stale tests applied to the test that was about to become stale.

Everything else in DD-143 stands unamended. The remaining "enabled, not built" list is unchanged except that Slurm has moved off it: PBS, LSF, Docker, Apptainer and cloud backends, and `dock2md md run --execution`, which is now the next work and is the extension most worth doing, since a long MD job is the workload that most wants a cluster.

## DD-144 — [IMPLEMENTED] `md run --execution`: the execution layer absorbs a second command without moving

DD-143 phase 5 tested the execution architecture against a second *scheduler*. This entry tests it against a second *command* — one whose workload has nothing in common with docking: hours of GPU simulation instead of minutes of CPU, gigabyte trajectories instead of CSVs, and its own checkpoint semantics.

> The primary acceptance criterion was architectural, not behavioural: `dock2md md run` had to reuse `DispatchEngine`, the `ExecutionBackend` protocol and the `Scheduler` protocol **unchanged**. If it could not, that was to be recorded as evidence and become its own decision — never a mid-implementation redesign.

**All three are unchanged**, and that is now enforced rather than asserted. `test_dispatch_interfaces_frozen.py` pins every method signature of both protocols, `DispatchEngine`'s constructor and its single public method, the fact that `DispatchEngine` has exactly one public method, and the fact that it contains no branch on which backend it holds. Written out literally rather than derived, so that changing the source and changing the expectation are two separate, visible acts. A later change that genuinely needs one of these to move fails this test, and that failure is the evidence for a new DD.

The dispatch layer also learned nothing about MD. `dock2md.dispatch` still imports nothing from `md_workflow_config` or `md_run_orchestrator`, and its export list is frozen too — if absorbing a second command had required exporting something new, the layer would have been incomplete rather than reusable.

Three things were required in the CLI. None of them is architecture.

### The one real decision: a trajectory default that depends on the command

`transfer.download.trajectories` was a `bool` defaulting to `false`. That default is right for `dock2md run`, which produces no trajectories at all and would otherwise pull gigabytes of nothing across a login node. It is wrong for `md run`, where the trajectory *is* the scientific result — dispatching a twenty-four-hour simulation to a cluster and retrieving everything except the trajectory would be a default that was correct one command over.

The field became `Optional[bool]`, where `None` means *the profile did not say*. That third state is load-bearing: collapsing it back into a bool would make an explicit `trajectories: false` on an MD run indistinguishable from silence, and the command default would silently overrule an explicit instruction — the exact failure mode DD-130, DD-141 and DD-142 spent three entries removing from the workflow API. The profile still knows nothing about commands. It records what the user asked for, including "did not ask"; the caller supplies the default for its own command.

This is a change to a profile *value type*, not to any of the three frozen interfaces, and it is named here rather than left to be discovered.

**A real defect followed from it, and was found by an end-to-end dry run rather than by any unit test.** Both shipped templates were written when only `dock2md run` existed, and both declared `trajectories: false` explicitly. Because an explicit value rightly beats the command default, the shipped HPC/Slurm profile — the one whose `gpus: 1` and `walltime: 24:00:00` exist precisely for MD — would have silently discarded the trajectory of every MD run submitted with it. Both templates now leave the key unset, which is what lets one profile serve both commands correctly, and a test pins that a shipped profile never decides this for the user. The unit tests could not have caught this: they build bare profiles, and the bug lived in the shipped text.

### Artifact reporting moves from "after execution" to "after retrieval"

`md run` prints the manifest, report and provenance paths when it finishes. Those lines are unchanged in text and order, but now run after the dispatch has *retrieved* results rather than after the command has executed. For an attached local run the two moments are identical. For a dispatched run the files exist locally only once `download` has happened, and for `--detach` they do not exist locally at all — printing a local path then would be a confident lie about a file sitting on another machine.

### The Quick MD CLI cannot be dispatched, and says so first

`md run --complex ... --ligand ...` has no workflow file, and a dispatch stages a workflow file's own directory. Refused, with a message naming both commands' spellings rather than one.

The refusal is made **before** the config is built, and that ordering was a defect found by testing. The Quick MD path constructs and validates its config first, so `md run --complex missing.pdb --execution p.yaml` reported `'--complex' does not point to a real file` — true, and useless, because the invocation was never dispatchable at all. The check now has one owner called from two places, rather than a message duplicated at both.

Two smaller pieces of plumbing: the three dispatch flags are now added by one shared helper instead of being written out per command (the same divergence DD-142 removed for override lists — two copies of help text drift, and the stale one is the one nobody reads), and `_remote_argv` rewrites *any argv token that resolves to the config file* rather than special-casing `--config`. `run` names its workflow file with a flag and `md run` takes it positionally; resolving the path is spelling-agnostic by construction, and a third command inventing a fourth spelling costs nothing.

### Enabled, not built

Three MD-specific capabilities are deferred, each with the reason it is a decision rather than plumbing. None has a configuration key.

- **Remote resume.** A job killed at its walltime leaves GROMACS checkpoints in the remote workspace, and `md run --resume` cannot reach them. Resuming means either re-dispatching into the *same* workspace, or pulling checkpoints back and resuming locally — which defeats the purpose of having dispatched.
- **Workspace reuse.** Every dispatch creates a fresh per-dispatch directory, which is what makes concurrent runs safe and is therefore the same decision as remote resume, not a separate one.
- **Replica job arrays.** `replicas: N` (DD-139) runs sequentially inside one job. The natural scheduler form is one array job with N tasks, which would require `Scheduler` to grow a concept of cardinality and `JobHandle` to mean something other than one job. That is the first thing that would genuinely challenge the interface DD-143 phase 5 validated, which is exactly why it is deferred rather than attempted here: it earns its own entry, and the evidence for it should come from wanting it, not from anticipating it.

### What is tested

Sixteen new tests across two files, plus the two template guards. No GROMACS starts: `run_md_workflow` is monkeypatched throughout, consistent with this project's rule that real MD belongs in a marked slow test or a validation run and never in the default suite.

The backward-compatibility assertions mirror DD-143's: a bare `md run` executes in the same process ID, prints its artifact lines with identical text, and lets an `MDWorkflowConfigError` propagate with its own type. The command-aware default is tested in three directions — `md run` retrieves trajectories, `run` still excludes them, and an explicit profile value beats both. The portability preflight is confirmed to cover `MDWorkflowConfig`'s path fields with no MD-specific code at all, which is the first independent test of DD-143's claim that the check is structural rather than key-driven.

Related: DD-143 (the layer this reuses, and its phase-5 addendum, which tested the same claim against a second scheduler), DD-139 (replicas, whose job-array form is deferred above), DD-142 (the duplicated-list defect this avoided twice, once for help text and once for the dispatchability check), DD-069/DD-075 (the `md run` config and Quick MD CLI paths this dispatches).


## DD-145 — [IMPLEMENTED] The validation asset schema: a corpus that says what its systems mean, and now also what they are made of

The corpus could describe a system and could not point at it. `corpus.yaml` records why VAL-002 was admitted, which reconstruction challenges it carries, and what its expected outcomes are. Stream B's `phase1/` modules consume normalized in-memory records and compare them. Between those two layers there was nothing at all: no statement of which files a system consists of, no way to know a file is the file the corpus means, and no mapping from a file to the entry point that consumes it. `validation/systems/` did not exist. Framework §17 draws the directory layout as an ASCII sketch, which is a picture rather than a contract, and the word "asset" appears exactly once in the framework's 1287 lines, pointing at `VALIDATION_STRATEGY.md` §4's external/generated split.

This entry is that missing layer. It is deliberately the *only* one: an entry-point builder that opened a path of its own choosing would introduce a second, unhashed, undeclared source of bytes into a run whose entire value rests on knowing exactly what it read.

**On the number.** DD-144 is not free in practice. A concurrent MD session had declared it for `md run --execution` before this was written, and this project has already paid for one number collision — two decisions claimed DD-129, and the one on `main` kept it. Leaving a gap is cheaper than repeating that, so this is DD-145 and 144 belongs to the other session.

### Decision 1 — example-first, and the schema changed because of it

The choice was to specify the schema abstractly, against the framework's §17 sketch, or to materialize one system and derive the schema from what it actually needed. VAL-002 (3HTB + JZ4) was materialized first: it is the designated provenance-multiplication substrate, the cheapest entry, and needs no MD.

This was not a stylistic preference, and it is worth recording precisely what it changed, because an abstract schema would have been wrong in three specific ways.

**`expected/` would have been required, and VAL-002 does not have one.** §17's layout gives every system an `expected/` directory holding Regime I gold standards. VAL-002 needs none — provenance multiplication's whole premise is that the reference is the canonical branch rather than a curated golden file, so there is no expected output to store. A schema that required `expected/` would have forced the first system to invent one. It is optional, and the first instance is the reason.

**`tolerances.yaml` would have been a second rule owner.** §17 puts per-system tolerances on disk. There is exactly one tolerance in this system — `COORDINATE_EQUIVALENCE_TOLERANCE_A`, owned by `compare.py` — and writing it into a YAML file too would create precisely the duplicated-owner drift DD-132 exists to prevent. No tolerance fields are in the schema. When a second system genuinely needs a different threshold, that is a decision with a real instance behind it.

**`MANIFEST.sha256` would have duplicated the hashes.** §17 shows a manifest file alongside the inputs. The hash lives inline in `assets.yaml`, once, because a manifest file plus a YAML field is two records of the same fact with nothing keeping them in agreement. §17's `MANIFEST.sha256` is superseded rather than merely unimplemented.

The strongest argument for example-first, though, is what materializing VAL-002 exposed about the reference itself, below.

### Decision 2 — the reference is not a branch, and must not be

DD-129 names EP-2, the deposited co-crystal, as the canonical reference. Materializing it revealed that "EP-2" was naming two different things: the *ground truth*, and a *branch produced by the software*. Building the reference with the same code a branch exercises would mean a defect in that code moves both sides together, and every oracle agrees for the wrong reason. That is not hypothetical — DD-104 through DD-110 is an entire defect cluster in ligand detection, which is exactly the step in question.

So the two are now separate objects. The **canonical reference** is assembled by `entry_points.build_canonical_reference` from declared assets alone, with no `dock2md` import anywhere in its construction: chemistry from the wwPDB CCD entry for JZ4 (framework Part VII names the CCD as the Regime II chemistry oracle), pose and receptor topology read from the deposit by fixed-column PDB parsing. **EP-2 is a branch**, running `detect_ligand_residue`, `identify_receptor_bound_ligand`, `extract_and_clean_receptor` and `restore_ligand_chemistry_from_complex` — the same functions `prepare-complex`, `md run --complex` and `validate-docking --complex` call, so a defect there is one a user would hit.

This is why `canonical_reference.ligand` in the manifest states the ligand's fully-qualified identity (`A:JZ4:167`) from the deposit. The reference declines to ask Dock2MD which residue the ligand is; the branch is measured on whether it gets the same answer.

The chemistry comparison is not circular, though it looks adjacent to it: both sides derive bond orders from the same CCD file, but the reference reads it directly while the branch reaches it through `AssignBondOrdersFromTemplate` against a PDB-derived graph. That function can match the wrong substructure embedding and transfer bond orders onto the wrong atoms — DD-087 is exactly that defect, in exactly that function. The oracle asks whether the round trip survived, which is a real question with a recorded failure mode.

Reading a PDB for the reference is done by column slicing rather than RDKit or MDAnalysis, for the same reason: O3 asserts what the *file* says about chains, residues and sequence, and a parser that silently repairs, renumbers or drops records would make the oracle measure the parser's opinion instead.

### Decision 3 — a separate schema, and a pointer rather than an inline list

`asset.schema.json` is a third machine-readable artifact rather than new fields on `system.schema.json`. The two answer different questions — what a system *means* versus where its *bytes* are — and they change on different occasions: adding a file to a system does not change what the system claims, while changing an expected output is a major corpus bump (framework §19).

`system.schema.json` gains exactly one key, `assets`, and it is a **string pointer** to the system's directory, not an embedded list. An inline list would be a second copy of the manifest, free to disagree with it. The manifest, correspondingly, restates none of the registry's metadata — no `selection_rationale`, no `challenges`, no `expected_outcomes` — and a test asserts that absence rather than trusting it.

### Decision 4 — the size policy is enforced, not documented

Framework §18 is encoded as two rules with one owner, in `loader._policy_violations`:

A 500 KB ceiling on in-repo assets, and — separately — three roles refused in-repo **categorically, at any size**: `trajectory`, `topology`, `charmm_gui_package`. The second rule is not redundant with the first. A small trajectory is still a trajectory, and admitting one because it happens to fit under the ceiling establishes the precedent that makes a repository unclonable a year later. Both are errors rather than warnings: the policy exists to keep the repository clonable, and a warning everyone learns to scroll past enforces nothing.

`sha256` is required for **every** asset, in-repo and external alike. Integrity is not conditional on where a file lives; an out-of-repo asset is the case where verification matters most. Directory assets hash as SHA-256 over their sorted per-file manifest, defined once in `loader.hash_directory` because that hash has no canonical meaning until someone picks one, and two callers picking differently would produce two hashes for the same intact package — which reads as corruption.

Out-of-repo assets resolve against a cache root from `$DOCK2MD_VALIDATION_ASSET_CACHE`. That is an environment variable rather than a corpus field because the cache location is a property of the machine, and writing it into a committed manifest would make the manifest unusable on every other machine. An asset that is not cached is **unavailable, not an error** — a contributor without the full archive must still be able to load the corpus and run everything else.

The DOI §18 requires is optional in the schema and reported as a release-readiness *warning*. An asset cannot carry the DOI of an archive that does not exist yet; requiring one now would make every out-of-repo asset unusable until the corpus is frozen. It becomes a blocker at freeze time (§19), which is when it is real.

One thing was deliberately not done: VAL-002's CHARMM-GUI package carries its **real** measured hash, over the 78 files actually on disk, not a placeholder. A manifest whose integrity field is invented is worse than one with no integrity field, because it looks checkable.

### Decision 5 — the version story, across three artifacts now

§18c says compatibility is asserted by field and never inferred from a filename. Applied here: `asset.schema.json` declares `schema_version`; every `assets.yaml` declares the `asset_schema_version` it was authored against; `corpus.yaml` declares `asset_schema` and `asset_schema_version` alongside the schema and taxonomy versions it already declared.

The loader accepts a manifest whose **major** matches the reader's and whose **minor is no greater**. The asymmetry is the point. A minor bump is additive, so this reader understands every key an older manifest can contain; a *newer* manifest may carry keys this reader would ignore without noticing, and an ignored key in an integrity manifest is precisely the silent failure the version declaration exists to make impossible.

Adding `assets` to `system.schema.json` bumps it to 1.1.0, and `corpus.yaml` now declares 1.1.0 — a corpus still claiming 1.0.0 while using a 1.1.0 key is exactly the drift this mechanism is for. The corpus itself goes to `0.2.0-draft`: a minor bump, since no expected output changed.

### Decision 6 — Stream B's flat imports are preserved, and the seam is made explicit

`phase1/`'s modules import each other flatly (`from normalize import ...`), so they run with `validation/phase1` on `sys.path` rather than as a package. Converting them to a package would have been a behaviour change to modules this entry has no reason to touch.

The convention is kept, and the seam it depends on is made explicit in exactly one place — `driver.py` inserts `validation/phase1` and `validation/` onto `sys.path` at import — rather than remaining an implicit property of the caller's working directory. `loader.py` sits at `validation/`, not inside `phase1/`, because it is the corpus-wide asset layer rather than a phase-1 concern, and it imports nothing from `dock2md` and nothing from `phase1/`. It is a leaf, which is what lets it be a shared contract instead of one more consumer with an opinion.

### What runs today

`python validation/phase1/driver.py VAL-002` loads and hash-verifies the manifest, builds the canonical reference, runs EP-2 through Dock2MD's real code, compares all three oracles, and emits a `report.schema.json`-valid document in about 0.4 s. EP-2 passes O1 (canonical SMILES `CCCc1ccccc1O`, matching the CCD), O2 (heavy-atom RMSD 0.0 Å against the deposited pose) and O3.

The other six entry points have no builders yet, and each contributes three explicitly **skipped** checks carrying its reason — 21 checks total, 3 pass, 18 skip. That is not padding. Framework §18b makes the distinction a schema-level obligation: a check absent from a report and a check that passed are indistinguishable to every consumer downstream, so silence is not a status. An entry point silently missing from the registry would be indistinguishable from one that succeeded.

### Verification

Sixty-eight tests. The ones that matter most assert the oracles **can fail** — a differential test unable to detect a divergence passes forever and proves nothing, and this project has already been bitten by a property test that inherited the blind spot of the defect it was written for. So each oracle is handed a deliberately corrupted branch: a ligand displaced 5 Å (`COORD.TRANSFER_MISMATCH`, RMSD 5.0), a ligand collapsed to the origin (`COORD.ORIGIN_COLLAPSE`, DD-125's own signature, classified as itself rather than as a large RMSD), a substituted molecule (`CHEM.*`), a lost chain (`META.CHAIN_LOST`) — and the findings are required to survive into the report's `failures` with `detected_by` naming a check that exists.

The policy rules are asserted against manifests built to break them: an over-ceiling asset, each of the three categorical roles at one byte, an escaping `../` path, a same-size-different-content file, a declared byte count that disagrees, a newer minor version, both major-version directions, a duplicate asset id, a reference naming an undeclared asset, a manifest claiming the wrong system. A corrupted copy of the real VAL-002 asset is required to stop a run outright.

### Deferred, with named triggers

**`explicit_hydrogen_count` will produce false `HYDROGEN.EXCESS` findings** for any entry point that adds hydrogens. O1 compares that field, while `normalize.py`'s own docstring calls hydrogen addition "a protonation choice, not a coordinate defect" — an inconsistency inside Stream B, not introduced here. It cannot fire today: EP-2 is heavy-atom-only on both sides, matching `restore_ligand_chemistry_from_complex`'s own normalization (DD-083, DD-087). It becomes real with the first hydrogen-adding branch, which is EP-5, and is Stream B's decision to make rather than this entry's.

**O2 is order-sensitive and not symmetry-corrected**, as `compare.py` already records. Correct for pose-preserving branches, where atom order should be preserved and a permutation is itself a defect; `spyrmsd` is required before the oracle is trusted anywhere order may legitimately permute.

**EP-1, EP-3, EP-4, EP-5, EP-6 and EP-7 have no builders.** Each is registered with its required asset roles so its absence is reported. EP-5 additionally waits on the CHARMM-GUI package being archived with a DOI.

**The Transformation Ledger (§6) is still unbuilt**, so `report["ledger"]` stays absent rather than fabricated — the same call `report_builder` already made. `BranchResult.transformations` is populated for EP-2 in a shape the ledger can absorb, which makes the later wiring a wiring change rather than a redesign.

Related: DD-129 (Stream B's provenance-multiplication design, whose reference/branch conflation this resolves; note that entry is separately mis-numbered against `main`'s pushed DD-129 and belongs to the session that owns it), DD-132 (one owner per rule — the reason there is no `tolerances.yaml` and no `MANIFEST.sha256`), DD-087 and DD-083 (the bond-order-template defects O1 is asking about), DD-125 (the origin-collapse class O2 detects), DD-104–DD-110 (the ligand-detection cluster the reference declines to trust), DD-107 (the single detector EP-2 exercises), DN-001 (unknown receptor history — why the corpus input is the unmodified RCSB deposit rather than a convenient re-export), `docs/VALIDATION_FRAMEWORK.md` §17/§18/§18b/§18c/§19, `docs/VALIDATION_STRATEGY.md` §4/§5.

### Addendum (2026-08-04) — architecture audit, and the one real defect it found

The five questions asked of this entry before building on it were: is the loader the only asset resolver; can anything bypass the schema; does every future entry point naturally start from the loader; is any hashing or resolution duplicated; and is every system self-contained. Four answered yes on inspection. The third did not, and the reason is worth recording because it was invisible to every test that existed.

**The defect: one broken builder destroyed the whole run.** `driver.run_system` caught `BranchUnavailable` and nothing else. Any other exception from a builder — an RDKit condition, a parser error, a `KeyError` on a malformed asset — propagated out of the loop and aborted the run, discarding the evidence every branch that had already succeeded produced. With one implemented entry point this was invisible; with seven it means an unlucky EP-3 silently costs the results of six working branches. It was found by writing a builder that raises and running it, not by reading the code.

`report.schema.json` had carried the fix's vocabulary since it was written: a check status of `error`, described as "the check itself could not run, which is not the same as the check failing", and an outcome status of `error` that "must never be silently counted as a pass". Both were unreachable. A schema field nothing can produce is indistinguishable from one nobody needs, which is how it survived review.

The repair adds `errored`/`error_detail` to `ComparisonResult` and maps them through the report builder. This does change Stream B, which this entry otherwise preserves — recorded here as a deliberate exception rather than left implicit. It is additive: both fields default to false/None, every existing construction is unaffected, and no previously-passing behaviour changes. Reporting a crash as `skipped` was rejected outright, because a skip asserts a deliberate decision not to participate, and labelling a crash as one is a false statement about why evidence is missing. The run's outcome becomes `error` whenever any check errored — individual passing branches keep their own `pass` status, but a partially-executed run is never reported as clean.

**Three boundaries are now guarded at the source rather than trusted.** The properties this entry claims are mostly about code that does not exist yet — six unwritten builders — so no runtime test can constrain them. That is exactly the situation DD-132 met when a message-based audit missed a third duplicated implementation and only a source-level guard found it. So: no module other than `loader.py` may construct a path to an `assets.yaml`; no builder may call `open()` or build a `Path` from a literal, or hardcode a structure filename, since every byte must come from an `Asset` the loader hashed; and `build_canonical_reference` may not import `dock2md`, which is this entry's central claim and would otherwise be a comment. Each guard was confirmed to fail against a deliberate violation before being kept — the first version matched the word "assets.yaml" in prose and would have flagged its own documentation.

**On the one duplicated hash.** `md_provenance_capture.file_sha256` and `loader._hash_file` both SHA-256 a file, and they stay separate. They are not one rule written twice: `file_sha256` returns `None` when a file cannot be read, because MD provenance degrades rather than raising, while the loader must refuse — a corpus that hashed what it could and continued would produce evidence about an unknown input. Unifying them would also make `loader.py` import from `dock2md`, breaking the leaf property that lets it be a contract both sides trust. Recorded so the next reader does not "fix" it.

**`validation/reports/` is now gitignored**, per §17's "generated, gitignored, published per release". `driver.py --output` had been writing untracked JSON into the working tree.

Everything else held. `loader.py` is the sole reader of an asset manifest and imports neither `dock2md` nor Stream B; `load_manifest` validates against the schema and checks the version on every path into the system, with no bypass; in-repo assets are confined to their system directory by an explicit containment check rather than by a path pattern alone; and the two remaining deferrals — `explicit_hydrogen_count` and O2's atom correspondence — are unchanged, still carrying their triggers.

---

## DD-150 — Provenance completes the reproducibility contract: equilibration evidence, protonation, PBC state [IMPLEMENTED]

**Status:** implemented, tested, `2785 passed`. Capture-only — **no scientific behaviour changes, no new YAML keys.**

### Why this DD exists

The 2026-08-04 literature/design study established something DD-137 had only half-used: the reproducibility contract for a molecular-dynamics run is not a matter of taste, it is a published, citable checklist — *Reliability and reproducibility checklist for molecular dynamics simulations*, **Commun Biol 6 (2023)**, PMC10014944. Read as a specification rather than as advice, it says exactly what a provenance file owes a reader.

Against that specification Dock2MD scored well and failed in one revealing way. Items 4a–4d — the system-composition table, the setup parameters, software versions, input files — were answered in full by DD-137. Item **1a** was not answered at all:

> *"Is an evaluation presented in the text to show that the property being measured has equilibrated in the simulations (e.g., time-course analysis)?"*

`PROVENANCE.md` recorded, in considerable detail, **what protocol ran**. It never recorded **why anyone should believe the system equilibrated under it**. Those are different claims, and only the second is evidence. Item 4b's "protonation state" was missing for a related reason: it was *determined* on every run this project has performed and *reported* on none of them.

The third item comes from the package survey rather than the checklist. `gmx_MMPBSA` requires a trajectory with periodic boundaries removed and warns that an untreated one "could generate inconsistent results" — it does not raise, it returns wrong numbers quietly. A consumer cannot detect PBC treatment from a trajectory. The producing tool is the only honest source of that fact, and Dock2MD was not stating it.

### What shipped

**1. Equilibration evidence** (`md_equilibration_evidence.py`, new). A half-vs-half drift test on each stage's own GROMACS `.log`: a quantity is converged when its second-half mean differs from its first-half mean by no more than one of its own standard deviations, and temperature must additionally settle within 1 K of the run's reference.

**2. Protonation and terminus assignment** (`parse_protonation_states`). Reads the `; residue N RES rtp BLOCK q CHARGE` annotations `pdb2gmx` writes — its own record of the building block it selected.

**3. Trajectory PBC state** (`PBC_STATE_RAW_MDRUN`). A declaration, not a reading: Dock2MD writes `mdrun` output untouched, and says so, with the `gmx trjconv` incantation a consumer needs.

### Invariants

1. **No scientific behaviour changes.** No `.mdp` key is written differently; no YAML key is added. Every value reported was already determined by runs this project has already performed.
2. **Never fails a run.** Every capture path returns empty rather than raising. A non-converged verdict is a *reported fact*, not an error — the user owns the scientific call, and a tool that refused to report an inconvenient trajectory would be worse than one that never looked.
3. **The judgment boundary holds.** `md_provenance_capture.py` states its own invariant: pure parsers, no subprocess, **no scientific judgment**. Thresholds are scientific claims, so all of them live in the new module. Parsers stayed where parsers live.
4. **No subprocess.** Evidence comes from the `.log`, not the `.edr`, so the whole module remains testable with no GROMACS install.
5. **Unknown is distinguished from default.** A file that does not record a fact is never reported as one where nothing was changed.

### The measurement that changed the design

The first implementation applied one convergence test to every quantity in every stage. Run against the five corpus systems with real MD output, **NVT potential energy came back DRIFTING on 5 of 5** — VAL-003 at 10.5σ, VAL-004 at 7.0σ, VAL-005 at 7.3σ, VAL-006 at 8.3σ, VAL-007 at 5.9σ.

Those runs are not defective. The verdict was. NVT's job is to bring a minimized system to the reference temperature; while it does, the potential energy climbs as kinetic energy enters and the solvent reorganizes. It is *supposed* to still be moving. Judging NVT on potential-energy convergence is the same category error as judging energy minimization on temperature — which is why `em` is not in the assessed stage list either.

**A criterion that fires on 5 of 5 correct runs is not a strict criterion, it is a broken one.** It trains the reader to ignore the artifact, which is worse than having no artifact. So `_STAGE_OBJECTIVES` now declares what each stage is *accountable* for; everything else is still measured and still printed, but carries no verdict. After the fix, 14 of 15 stage verdicts across the corpus read converged, and the one that flags — VAL-007's NPT at 1.30σ, with its production stage clean — is a real signal rather than noise.

This generalizes past this DD, and is the same trap as `feedback_stale_tests_pin_superseded_decisions` seen from the other side: **a check that always fires and a check that never fires are equally uninformative.** Calibrate against known-good data before shipping a criterion.

### Two defects found by doing the work

**Residue names are not a protonation record for AMBER.** The first `parse_protonation_states` read residue names from the `.gro`. That works for CHARMM — `HSD`/`HSE`/`HSP` appear literally — but the GROMACS AMBER ports write **every histidine as `HIS`** whichever variant was built. On VAL-005, carbonic anhydrase, whose His94/96/119 zinc triad is the entire point of the system, it reported "all residues default": a confident, false claim. The `rtp` annotation says `NHIE`, and the atom list confirms it. Corrected to read the annotation, which also yields termini and per-residue charge for free. **A provenance reader that cannot distinguish "the default was used" from "this file does not record it" will eventually report the second as the first.**

**Single-chain topologies keep their atoms inline.** `pdb2gmx` only splits chains into separate `.itp` files for a multi-chain system, so scanning only `#include`s returned UNKNOWN for the simplest and most common case (found on VAL-004). The topology itself is scanned first now.

### Deliberately not done

- **Density is not assessed, and says so.** It is absent from the `.log` energy table and lives only in the `.edr`, which would need `gmx energy` and would break invariant 4. Reported as NOT ASSESSED rather than derived from a box volume and a reconstructed mass — inventing evidence to fill a gap is the failure mode this DD exists to prevent.
- **Pressure is reported but never judged.** Instantaneous pressure fluctuates by hundreds of bar in a system this size; a drift test on it reports noise, and a verdict built on it would be confident nonsense. The barostat's correctness shows in volume and density, which this module cannot see.
- **No gating.** Nothing refuses to run, and no test pins a corpus system's verdict. Pinning VAL-007's NPT would convert a measurement into a regression test of today's trajectory.

### Enabled, not built

The `posre_*.itp` files `pdb2gmx` already writes are present in every prepared workspace and **are never activated** — no `define = -DPOSRES` appears anywhere in `mdp_generator.py`. Dock2MD's NVT and NPT are fully unrestrained, and the entire validated corpus was produced that way.

That is a protocol question, not a reporting one, and it is **deliberately out of scope here**. It becomes **DD-151 — Protocol v2**, on the user's explicit sequencing decision (2026-08-04): freeze and document Protocol v1 first, then introduce restrained equilibration as a *versioned* protocol with its own corpus and a direct v1-vs-v2 comparison, rather than silently changing the meaning of existing evidence. The naming follows HTMD's `equilibration_v3`/`production_v6`, where changing defaults changes the protocol's identity instead of quietly altering old runs.

---

## MD Protocol v1 — FROZEN (2026-08-04)

Not a new DD — a status declaration about the ones already recorded, on the same terms as the execution-layer freeze.

Protocol v1 is complete: validated defaults, an evidence-based non-bonded cutoff (DD-136), protocol provenance (DD-137), a closed `protocol.advanced` surface (DD-138), replicas (DD-139), publication-grade Methods generation (DD-140), and equilibration/protonation/PBC provenance (DD-150). Every scientific claim this project makes rests on trajectories produced by exactly this protocol.

**Mechanical half: `tests/unit/test_protocol_v1_frozen.py`.** It pins `npt` and `production` `.mdp` output literally and asserts that no stage emits `define`/`POSRES`. `test_mdp_generator.py` already pinned `em` and `nvt`; **production was unpinned until now**, which is the stage whose parameters determine the physics of every analyzed frame — a freeze that left it open was not a freeze. The pin was mutation-tested (a one-character edit to `production.mdp.j2` fails it) rather than assumed to work.

**If one of those tests fails, the failure is the decision point**: revert, or promote the change to a new protocol generation. Editing the expected string to match new output is the one response that defeats the file's purpose.

Changing MD scientific behaviour from here lands as **Protocol v2** — versioned after HTMD's `equilibration_v3`/`production_v6`, with its own corpus and a direct v1-vs-v2 comparison — never as a quiet default flip, because the existing corpus would silently change meaning without changing name.

**Order of work after the freeze**, revised by the user once the freeze had landed and superseding the earlier "literature review next" plan: (1) complete the validation corpus, VAL-010…VAL-016; (2) **publish or archive Protocol v1's validation evidence under v1's name**; (3) perform the literature review described below; (4) design Protocol v2; (5) only then implement DD-151. Step 2 is the new one and the one most easily skipped — until v1's evidence is archived as v1's, every later result reopens the question "which protocol produced this?", which is precisely what the freeze exists to close.

**DD-151, restrained equilibration, is v2's first item.** The engineering estimate is worth stating plainly: `gmx pdb2gmx` already writes `posre_*.itp` into every prepared workspace, so the machinery is present in every run this project has ever performed and only the `define = -DPOSRES` is missing. **The implementation is small; the validation burden is large.** DD-151 should therefore open with a literature-backed rationale — CHARMM-GUI's staged restraint release, BioSimSpace's restrained-by-default equilibration, HTMD, OpenMM, current methodology papers — a statement of what scientific question each restraint stage answers, and objective validation criteria defined *before* any code. It should begin "here is the protocol we intend to validate", not "here is code that adds restraints".

## DD-151 — [AUTHORIZED 2026-08-09 — experiment approved; v2 default adoption NOT decided] Protocol v2: restrained, staged equilibration as a versioned protocol

**Scope.** This entry is the *design* of Protocol v2. It opens with the protocol we intend to validate, not with code that adds restraints. Implementation is explicitly gated: (a) the objective validation criteria below need user sign-off, and (b) any change to the frozen execution/dispatch/scheduler layer or to `protocol_identity.py` requires validation evidence, not argument (DD-150 freeze; infrastructure FROZEN).

**Two corrections to the earlier (2026-08-04) study, carried forward.** The original Protocol v2 rationale leaned on two premises the review overturned:
1. *BioSimSpace is not restrained-by-default.* `Protocol.Equilibration` takes `restraint=None` as its constructor default; the `force_constant = 10 kcal mol⁻¹ Å⁻²` we recorded is only used **if you ask** for restraints. The true gap is one of *expressiveness* — BioSimSpace exposes a first-class restraint vocabulary (backbone / heavy / all, plus explicit index lists) that Dock2MD lacks — not of defaults.
2. *The Ge & Mobley BRD4 equilibration preprint (ChemRxiv 2021) is RETRACTED.* Do not cite it. Its abstract claimed different equilibration schemes caused "dramatic differences in sampled configurations … in production runs," but the retraction notice could not be read (ChemRxiv 403) and the claim has no strong peer-reviewed backing for protein–ligand contact occupancy. So the "equilibration scheme materially changes production observables" claim currently has **no** literature anchor — and that absence is itself a finding.

**Force-constant survey, normalized to kJ mol⁻¹ nm⁻²** (the only unit GROMACS reads; the ~500× spread below is invisible when every package reports in its own units):

| Source | Restrained atoms | k (kJ mol⁻¹ nm⁻²) | ≈ kcal mol⁻¹ Å⁻² | Schedule |
|---|---|---|---|---|
| GROMACS `genrestr` default | solute heavy | 1000 | 2.4 | flat, on/off |
| CHARMM-GUI step6.1→6.6 | backbone / sidechain separately | 4000 → 50 | 9.6 → 0.12 | 6-stage ladder |
| AMBER tutorials | solute heavy | 2100–4200 | 5–10 | 3–5 stage ladder |
| BioSimSpace (when requested) | backbone / heavy / all | 4184 | 10 | flat |
| Menzer et al. end-point FE (54 complexes) | protein + ligand | 8.4 | 0.02 | flat, through production |

Three things fall out of the table. (i) The strong end is more consistent than it looks: CHARMM-GUI's 4000 and AMBER/BioSimSpace's ~4184 are the same number in different units — **~10 kcal mol⁻¹ Å⁻² is the cross-package consensus for the opening restraint**. (ii) The GROMACS tutorial default Dock2MD would inherit for free, 1000 kJ mol⁻¹ nm⁻², is **4× weaker than consensus and is applied without a ladder** — it exists because `genrestr` writes it, not because anyone chose or measured it (the "reported, not chosen" pattern). (iii) Menzer's 0.02 kcal mol⁻¹ Å⁻² is **not a contradiction** — it is a different object: a restraint held *through the measurement window*. Their finding across 54 complexes is that restraints reduce equilibration time and statistical inefficiency but suppress conformational sampling and monotonically bias entropy estimates; 0.02 kcal mol⁻¹ Å⁻² is what they recommend for a restraint you intentionally keep on. That is the sharpest boundary in the survey: **restraints that persist into production are a different object from restraints released before it.**

**ACEMD/HTMD is on a different axis.** Its ligand restraint is a *flat-bottom* potential (~10 Å wide) whose stated purpose is to *prevent the ligand from diffusing* — a boundary condition, not a harmonic bias that holds a pose. It must not be blended into one "restraint strength" knob with the harmonic protocols above.

**What scientific question each stage answers.** Each stage exists because a specific initial-condition artifact needs to decay, and each has a distinct end condition:

- *Minimization* — "are there atom pairs whose forces would make the integrator unstable?" End: `emtol` (already recorded). Restraints keep minimization working on the solvent shell it was built to fix, rather than relieving crystallographic strain that isn't strain at all.
- *Solvent relaxation* (the stage v1 does not have — its NVT is doing double duty) — "has the water box, placed geometrically, become a liquid?" End: a **density plateau**, not temperature. The solute is irrelevant to this question and should be held still so it doesn't confound it.
- *Thermalization* — "does the velocity distribution match the target temperature?" End: a **temperature plateau**. This is the highest-kinetic-shock moment (gen-vel), and it is the one stage DD-150's evidence artifact already assesses correctly.
- *Density / barostat relaxation* — "has the box converged to the ensemble's volume?" End: **density**. A barostat acting on a still-mobile solute couples box scaling to solute motion. **Our evidence module currently reports density as NOT ASSESSED, because we read the `.log` rather than the `.edr`** — a known gap to close in the v2 evidence work.
- *Restraint release* — "does the structure stay in the pocket once nothing is holding it?" End: the pose remains. This is the only stage with no analogue in v1, and it carries the actual scientific claim: a docked pose that is only in the pocket because a spring was holding it, released abruptly, is misread as a "stable pose" observation; a *graded* release turns it into a measurement.
- *Production* — answers the user's question. Nothing should be restrained.

**The case for Protocol v2, stated without the retracted paper.** v1 collapses several of these jobs into a single NVT/early-NPT stage with one end condition (temperature), and its equilibration-evidence artifact can therefore only assess the one job that stage is named after. v2 is not "other packages restrain" — it is "one stage is doing many jobs with one stop condition, and the evidence can't see the others."

**The v2 design — four questions, four end conditions, plus production:**

1. **Minimize**, solute restrained at the consensus **~4000 kJ mol⁻¹ nm⁻²** (not GROMACS's 1000 default).
2. **NVT thermalization**, restraints held. End: temperature plateau.
3. **NPT density relaxation**, restraints held. End: density.
4. **NPT restraint release, graded** — the new stage; the scientific claim. End: pose persists.
5. **Unrestrained production.**

**Two design points argued for specifically.**
- *The ligand needs its own macro.* `pdb2gmx` does **not** write a ligand `posre.itp`; CHARMM-GUI's default schedule notably omits ligand restraints, and users have reported exactly the ligand-conformation-drift failure that omission produces. The ligand restraint file must be generated manually via `gmx genrestr` on a ligand-only index group, guarded by its own `#ifdef POSRES_LIG` block, independent of the protein's `-DPOSRES`.
- *Units are declared in the config in GROMACS units, not in a comment.* The survey above shows a ~500× spread invisible when everyone reports in their own units; the v2 config must state `k` in kJ mol⁻¹ nm⁻² explicitly.

**Protocol identity (the HTMD lesson).** The prior study's instinct — steal HTMD's naming, where a protocol version lives in the *type identity* — applies here more than anywhere: `production_v1` and `production_v2` should be the **same name**, differentiated by version, so a v2 run is never silently read as v1. This is a change to `protocol_identity.py` (DD-153's surface), which sits in the FROZEN execution layer — it proceeds only with validation evidence, not argument.

**Equilibration detection is a reporting instrument, not a gate.** Chodera's automated equilibration detection (JCTC 2015, ~200 citations) picks the truncation point maximizing effectively uncorrelated samples; it is the standard, but Clark et al. (JCTC 2024) find Chodera-equivalent heuristics truncate early (biasing results) while more autocorrelation-aware variants truncate late and variably, and conclude that **none of the methods reliably detect insufficient sampling**. So an automated detector tells you where to *start* analysis; it cannot *certify* that equilibration occurred. This is the DD-150 lesson from the other direction: a criterion firing on every good run is broken, and a criterion that always says "equilibrated" is equally uninformative.

**Replicas are not a detail.** Knapp et al. (JCTC 2018, 281 citations, 310,000 ns) conclude that conclusions from single simulations are often not reproducible, and offer a rule of thumb of **5–10 replicas**. Three is the floor for *reporting* a result (it matches the Comm Biol checklist and the `md_advanced.yaml` note); five is closer to the floor for *detecting a protocol difference*. A v1-vs-v2 comparison at n=1 per system would be uninterpretable either way. **Cost, stated plainly: n=5 replicas × 2 protocols × 5 archived systems = 50 production runs.** At the corpus's mean protocol length this is tractable; anything longer is not, locally.

**Objective validation criteria — PROPOSED *evaluation criteria*, not results.** These are the rubric v2 will be judged against. They are *not* accepted facts and *not* the outcome of any run. They remain PROPOSED and are awaiting user sign-off before any `.mdp` change. The "predicts" statements below are **hypotheses to be tested by the v1-vs-v2 comparison**, not statements of what v2 does.

- *Primary endpoint — ligand heavy-atom RMSD to the crystal pose over production, per system.* Hypothesized: v2 yields **equal-or-lower median** and **materially lower cross-replica variance** than v1.
- *Secondary endpoint — contact-occupancy reproduction of the literature contacts the corpus already validates per system* (VAL-004's Asp27 salt bridge; VAL-005's His94/96/119 triad; VAL-010's Phe295/Tyr337). Hypothesized: occupancies **move less between replicas** under v2.
- *Mechanistic endpoint — density and temperature at the start of production.* Hypothesized: v2 reaches both **earlier and holds them tighter**. This is the most likely to hold even if the endpoints above show nothing, and it is the one the current evidence module cannot yet assess (reads `.log`, not `.edr`).

**What is decided vs. open.** Decided by this design: the staged structure (minimize → thermalize → density → graded release → production), the consensus opening force constant (~4000 kJ mol⁻¹ nm⁻²) declared in GROMACS units, the independent `POSRES_LIG` macro, and the HTMD-style versioned naming. **Open and blocking implementation:** (1) user sign-off on the three validation criteria above; (2) an infrastructure exception (with validation evidence) for the `protocol_identity.py` version bump; (3) closing the `.edr`-vs-`.log` density-evidence gap. The v1-vs-v2 comparison, run to these criteria, is worth doing for its own sake — it is the second universally-practiced parameter choice (after the cutoff, DD-136) found to lack controlled evidence, and the comparison is the only way to learn whether restrained equilibration actually changes protein–ligand contact occupancy.

Related: DD-150 (equilibration evidence, the freeze, the `.log`-not-`.edr` density gap), DD-136 (the cutoff finding — same "universally practiced, uncontrolled" shape), DD-138 (`protocol.advanced` closed surface), DD-137 / DD-139 (provenance, replicas), DD-153 (protocol identity — the versioned naming), DD-145 (the corpus that supplies the 5 archived systems and the literature contacts), DD-152 (stereo), DD-156 (ACPYPE charge tolerance — the honesty-of-claims precedent this entry follows), DD-146 (provenance multiplication). Sources: GROMACS/BioExcel protein–ligand setup; CHARMM-GUI GROMACS pipeline; AMBER tutorials (Rizzo Lab); BioSimSpace `Equilibration` API; ACEMD/HTMD μ-opioid equilibration; Chodera 2015 (JCTC, automated equilibration detection); Clark et al. 2024 (JCTC, truncation-point assessment); Menzer et al. 2019 (J Comput Chem, end-point FE restraints); Knapp et al. 2018 (JCTC, replica reproducibility). **Ge & Mobley 2021 (ChemRxiv) is RETRACTED — do not cite.**

## DD-152 — [IMPLEMENTED] Double-bond configuration is lost in ligand chemistry restoration, and the coordinates carried it the whole time

**Found by VAL-012 (1FKB + rapamycin), which is committed as a failing system rather than a passing one.** Its `chemistry_identity` check fails on EP-2 and EP-4 with coordinates exact at 0.0 Å and receptor topology intact. Rapamycin's four E-configured double bonds — `(23,24)`, `(25,26)`, `(27,28)`, `(38,39)` against the wwPDB CCD's `RAP_ideal.sdf` — come back from `restore_ligand_chemistry_from_complex` as `STEREONONE`. No warning is emitted, nothing raises, and the molecule is otherwise correct: 65 heavy atoms, C51H79NO13, all 15 tetrahedral centres present and correctly assigned.

**The mechanism, traced rather than inferred.** `AllChem.AssignBondOrdersFromTemplate` transfers bond ORDERS from the template. Bond STEREO is not among the properties it copies, and the function does not claim to copy it. The tetrahedral centres survive only because RDKit perceives tetrahedral chirality from 3D coordinates during `SanitizeMol` — double-bond geometry is not perceived there, and is not perceived anywhere else in this path, because `Chem.AssignStereochemistryFrom3D` is never called. That is the entire defect: one missing call in `restore_ligand_chemistry_from_complex`, immediately after the existing `SanitizeMol` (`ligand_chemistry_restoration.py:389`; this entry originally cited `:211`, which points into the selector helpers and was wrong when written).

**The information was never absent.** This is what makes the defect worth a DD rather than a note. The ligand's own HETATM records carry the real bound geometry, and that geometry determines the configuration of every one of those four bonds unambiguously. Dock2MD read the coordinates, kept them exactly, and then discarded a chemical fact they fully determined. Adding the call recovers all four E-bonds, leaves the 15 tetrahedral centres unchanged, and makes `Chem.MolToSmiles` of the restored molecule match the CCD reference EXACTLY — verified directly against VAL-012's assets before this entry was written.

**Perceived from 3D, not copied from the template — and the distinction is the point.** The template is the CCD entry and does carry authoritative stereo, so transferring its double-bond configuration onto the restored molecule would also make the SMILES match. It would be wrong. The pose's own conformer is the ground truth for what was actually docked or actually deposited; a template transfer would print the CCD's answer regardless of what the coordinates said, and would therefore *launder* a genuine stereo inversion produced upstream into a silent match. Dock2MD already settled this question once, in `glide_parser.py:381`, which derives stereo from the real 3D conformer and explicitly refuses the file's own embedded chirality tags for exactly this reason. The restoration path should follow the precedent the project already set, not invent a second answer.

**Blast radius: three production callers, not one.** `complex_preparation.py:138` (`prepare-complex`), `redocking_validation.py:360` (`validate-docking` with `--reference-ligand`), and `md_run_orchestrator.py:123` (`md run --complex`) all reach the same function. Every ligand with double-bond stereo that has passed through any of those three has lost it. The practical consequence is bounded but real: the restored molecule is written to SDF and handed to ACPYPE/antechamber for parameterization, and a written SDF with unspecified double-bond configuration is a weaker record of what was simulated than the input deserved. No corpus MD run to date is invalidated — VAL-001…VAL-007's ligands have no double-bond stereocentres at all, which is precisely why seven validated systems did not find this and the eighth did.

**Why no earlier system could have caught it.** JZ4 has no stereocentre of any kind; ETS and donepezil have tetrahedral centres only; FSN has four tetrahedral centres and no stereogenic double bond. The corpus's chemistry oracle was, up to VAL-012, only ever asked about a class of stereochemistry that happens to be perceived for free. This is the argument for corpus diversity stated as evidence rather than as principle: the defect was not subtle, it was simply unreachable.

**A second defect, in the oracle — and the diagnosis above was half wrong.** O1 classified this as `CHEM.ATOM_IDENTITY`, which is wrong: no atom identity diverges. But the original framing — that O1 "only compared canonical SMILES" and so missed the defect — does not survive contact with the code. `canonical_smiles` is built with `isomericSmiles=True` and compared with zero tolerance, so O1 **always detected** this defect. What it could not do was **name** it. A branch losing only double-bond geometry diverges in no other field, so the finding fell through to `canonical_smiles`, the last-resort row of `_CHEMISTRY_CLASS_BY_FIELD`, and was reported under the catch-all. Detection and classification are separate capabilities, and only the second was missing.

Repaired structurally rather than by special-casing: `NormalizedLigand` gains a `stereo_bonds` field, and the taxonomy gains a `stereo_bonds → CHEM.STEREO_BOND` row placed **above** `canonical_smiles`. Ordering is the whole fix — the same row placed below the catch-all would leave the field computed, the divergence detected, and the report still misnaming an atom-level defect, with every other test passing. `test_a_pure_bond_stereo_loss_is_named_and_not_merely_detected` pins the order, not merely the row's existence. The field is built from `FindPotentialStereo` (not `FindPotentialStereoBonds`) so a lost assignment reports as `Unspecified` at a site that still exists, rather than as a site that vanished; atom indices are excluded for the same reason they were excluded from `stereocentres` under DD-145, since RDKit returns one bond as `(23,24)` from the CCD and `(24,23)` from the PDB-extracted copy of the same molecule.

**What the archived simulation actually ran on — measured before the source was touched.** The question that decides whether this is a localized repair or a scientific provenance problem is not "is the restored molecule different?" (it obviously is, in RDKit metadata) but "did the missing stereochemistry reach the MD input?" Answered by parameterizing VAL-012's ligand twice, before and after the fix, and diffing the whole ACPYPE chain. The SDF handed to ACPYPE **does** differ, in exactly four lines, all of them the V2000 bond block's stereo column — `' 25 24  2  3'` became `' 25 24  2  0'`. Antechamber does not read that column. Downstream of it, everything is byte-identical: `sqm.in` (sha `dc97814f1b53f967` both arms), every atom-type file, and the 1335 lines of bonds/pairs/angles/dihedrals with zero diff. The before-fix arm reproduces the archived Protocol v1 `.itp` and `.gro` byte-for-byte apart from acpype's timestamp comment. **The restoration defect affected chemical annotation only; downstream parameterization and topology generation were unchanged for VAL-012.** No corpus MD run is invalidated — and that now rests on measurement rather than on the observation that VAL-001…VAL-007's ligands have no stereogenic double bonds.

One wrinkle worth recording because it looked at first like the fix's doing. Charges moved on 7 of 144 atoms, ≤0.001 e, none of them near the four stereogenic bonds. Three further `sqm` runs on the *before* arm's own byte-identical `sqm.in` reproduced the *after* arm's heat of formation rather than the before arm's, all three taking the `pseudo_diag=0` branch. sqm benchmarks its diagonalization routines against wall-clock time and switches on the result, so identical input yields load-dependent charges. The unfixed input reproduces the "fixed" numbers, which excludes this repair as the cause. That is a real finding about parameterization reproducibility and it is **not DD-152's** — written up separately, since folding it in here would attribute a pre-existing property of ACPYPE to a stereo fix.

**Both open questions closed, one of them by correcting a claim in this entry.** `restore_ligand_chemistry_from_complex_via_geometry` — the template-free sibling — was described above as untestable because "Open Babel is not installed in the `dock2md` environment here." That was simply false: obabel is present in `dock2md`, `dock2md_ci_repro`, `rdock` and `smina_gnina`. Tested directly, the geometry path already yields all four `STEREOE` bonds and an exact isomeric-SMILES match to the CCD, because it ends at `MolFromMolBlock`, which perceives stereo from the 3D molblock. It needs no change, and it doubles as the control proving the input geometry was never ambiguous — the template path discarded a fact its sibling reads without difficulty. On nitrogen stereo: `AssignStereochemistryFrom3D` also perceives it, and `glide_parser.py` strips it via `_strip_unstable_nitrogen_stereo` because free amine "chirality" is not a stable property. The corpus-wide assertion answers this empirically — every system's every branch now matches its reference on `stereocentres`, `stereo_bonds` and isomeric SMILES, so no spurious nitrogen centre appears on any corpus ligand. No strip is added on speculation; if a system ever produces one, that test fails and names it.

**Why a green suite did not catch this, which is the transferable lesson.** `test_every_systems_reference_agrees_with_its_own_ccd_entry` *is* stereo-sensitive — `MolToSmiles` is isomeric by default — but it validates only the **reference**, which is built from the CCD template directly and never traverses the restoration path at all. Every branch-level test that existed compared `stereocentres`, and tetrahedral stereo is precisely the half that survives for free. A test can be sensitive to the right property and still be pointed at the one object that cannot exhibit the defect. The repair therefore adds `test_every_branch_preserves_stereochemistry_for_every_system`, parametrized over the corpus so a new system extends it with no edit here.

**Status, and why it is separate from VAL-012's commit.** VAL-012 landed first, as the baseline that independently demonstrates the defect, with the failure declared in `corpus.yaml`'s `open_defects` and asserted-as-failing by `test_no_open_defect_declaration_is_stale`. That declaration was not a pinned expectation — it was scaffolding with an expiry date, and this DD owned removing it.

The mechanism worked exactly as designed, and is worth recording as evidence rather than as intent. With the repair applied and the declaration still in place, the full suite reported precisely one failure — `test_no_open_defect_declaration_is_stale[VAL-012]` — which is the corpus refusing to keep asserting a defect that no longer exists. Deleting the block was the response to that signal, not a step taken alongside the fix. VAL-012 now passes with 0 blocking / 0 major / 0 minor, its reported SMILES carrying `/C=C(\C)` and `/C=C/C=C/C=C/`, and `chemistry_identity` flipping fail→pass on both EP-2 and EP-4. Suite: 2879 passed, 0 failed.

The regressions were themselves negative-controlled before being trusted. With `AssignStereochemistryFrom3D` temporarily disabled, `test_val012_recovers_all_four_rapamycin_double_bonds` and `test_every_branch_preserves_stereochemistry_for_every_system[VAL-012]` both fail on the intended assertion (`'Unspecified:NoValue' != 'Specified:Bond_Trans'`) and nothing else does — so they pin this defect rather than merely coexisting with it.

Related: DD-145 (the corpus that found this, and the `open_defects` mechanism), DD-083/DD-087 (the two prior corrections to this same restoration call, both about the substructure match rather than what it transfers), DD-113 (the geometry sibling, and its stated reliability bounds), DD-147 (a failing control is evidence, and promotion is the repairing DD's obligation), `validation/failure_taxonomy.yaml` `CHEM.STEREO_BOND`.

---

## DD-153 — [IMPLEMENTED] Protocol identity is a tested property of an archived run, and it is not the same property as protocol membership

**The freeze proved only half of what it appeared to prove.** `tests/unit/test_protocol_v1_frozen.py` (DD-150's companion, commit `7fb291a`) pins `npt.mdp` and `production.mdp` literally and asserts no stage emits `define`/`POSRES`. What it establishes is that *the generator still emits Protocol v1* — a statement about the code as it stands today, and about nothing else. It says nothing whatever about any trajectory already on disk. A run performed last month was produced by whatever the generator emitted last month, and until now the repository recorded no way to determine which generation that was. Every archived corpus result therefore rested on an undocumented assumption about its own provenance, which is precisely the question the freeze exists to close.

`validation/protocol_identity.py` closes the other half. Given a completed `md run` output directory it regenerates the `.mdp` files from that run's own recorded configuration, through the shipped production path, and compares them to the files the run actually used. Composed with the freeze test the argument is complete:

    freeze test:  generator == Protocol v1
    this module:  this run's .mdp == generator(this run's config)
    -------------------------------------------------------------
    therefore:    this run's .mdp == Protocol v1

**Both halves are required, and the second is worthless without the first.** If `test_protocol_v1_frozen.py` ever fails, every `PROTOCOL_V1_VERIFIED` verdict this module has already emitted silently becomes a statement about an unknown protocol. They are deliberately kept in two places because they fail for different reasons and at different times: the freeze test fails when someone edits a template, and the verifier fails when it is pointed at a run from an earlier generation. Neither can substitute for the other, and a session tempted to merge them should read this paragraph first.

**Two questions, not one — and conflating them was the first design.** *Protocol identity* asks whether a run can be regenerated exactly from its recorded configuration. *Protocol membership* asks whether a run is admissible as evidence for the frozen protocol. These are related and they are not the same property, so the utility returns four verdicts rather than a boolean. `PROTOCOL_V1_VERIFIED` is reproducible and is v1. `PROTOCOL_V1_WITH_DECLARED_OVERRIDES` is reproducible and is not v1. `PROTOCOL_DRIFT_DETECTED` is neither, and means the recorded provenance no longer regenerates what ran. `NOT_ASSESSABLE` is the honest answer for a directory that cannot answer the question at all — every OpenMM run in the corpus lands here, having neither `.mdp` files nor a provenance record, and reporting them as either verified or drifted would be a claim the evidence does not support.

**The middle state is the one that earns its keep.** `VAL-006_1HXW/run_output_cutoff10` — the 1.0 nm arm of DD-136's cutoff experiment — regenerates byte-perfectly, because it declared `protocol.advanced.cutoff_nm = 1.0` and provenance recorded it. Nothing drifted; the run is honest, exactly reproducible, and scientifically necessary. But 1.0 nm is the cutoff that destroyed VAL-006's Asp29 catalytic hydrogen bond, which is why DD-136 was reverted in `5929f01`. A utility returning a single "verified" would let that negative control be archived as canonical Protocol v1 evidence, which is exactly the mislabeling this module exists to prevent.

**Membership is decided by override *effect* and never by override *signal*, and the rule names no parameter.** A run is Protocol v1 if every difference between it and the regenerated frozen protocol is fully explained by values declared in its own recorded effective configuration. That is tested by regenerating twice — once from the recorded protocol, and once with protocol-shaping declarations stripped so the generator falls back to the shipped defaults — and comparing three texts. Disk differing from the as-run regeneration is drift; the as-run regeneration differing from the stripped baseline is a declared override; agreement throughout is v1.

The generic formulation is not merely more elegant than a parameter-specific check, it is more correct, and the difference showed up immediately on real data. An earlier draft looked for the *presence* of a `cutoff_override_nm` signal. `VAL-006_1HXW/run_output_cutoff12` declares `cutoff_nm = 1.2` — already GAFF2's own value, declared only because it is the reference arm of an experiment whose control declared 1.0 — so a signal-based check demoted it, and it is **one of only two runs in the entire corpus that is Protocol v1**. A declaration that changes no output must not demote a run, and only an effect-based test gets that right.

**`_FREE_RUN_INPUT_KEYS` is the module's only classification, and its default direction is the safe one.** It enumerates the `protocol` keys the freeze deliberately declines to pin — temperature, stage lengths, seed, and the two output-cadence keys — and **everything absent from it is treated as protocol-shaping**. Misclassification is asymmetric, which is why the default falls that way: calling a shaping key free would let a genuinely different run be archived as v1 silently, whereas calling a free key shaping merely demotes a legitimate run to `WITH_DECLARED_OVERRIDES`, which is visible and correctable. This is also what makes the rule survive Protocol v2 without edits. When v2 exposes `define = -DPOSRES`, a thermostat algorithm, or PME settings as explicit overrides, a run declaring any of them demotes out of v1 automatically, because the logic never enumerated what v1 *is* — only what it leaves free.

Two departures from the freeze test's own docstring are deliberate and both conservative. `timestep_fs` is **not** free here: a 4 fs run is a different physical model requiring HMR, which Dock2MD does not implement, so it must not be archivable as v1 evidence — the freeze test lists it as user-set because it pins one representative combination, which is a statement about the pin's coverage rather than about protocol membership. The two output-cadence keys **are** free, because they change only how often frames and energies are written and never the trajectory's physics.

**Regeneration rather than a key allowlist, because an allowlist cannot see a key nobody thought to add.** The obvious implementation compares a hand-maintained list of protocol-defining keys. That was in fact tried first, by hand, during the DD-136 revert, and it missed a real difference: VAL-003's original `run_output/sim/production.mdp` carries an `rlist = 1.2` line that the current template does not emit at all. The keys that reach such a list are exactly the ones someone already had in mind. Regeneration has no list and therefore no blind spot — anything that differs, differs. It also means this module holds **no copy of the protocol**: there is no second home for Protocol v1's values to drift out of sync with the templates, because the comparison is against `generate_mdp` itself.

**Normalization turned out to be unnecessary, and that is a finding rather than an omission.** The plan called for stripping timestamps and comments before comparing. `generate_mdp` emits neither — its only comment is the fixed `; Dock2MD-generated: <STAGE>` header — and `SimulationEngine` (`simulation_engine.py:367`) writes the returned string verbatim with no header, footer or trailing metadata. The comparison is consequently byte-for-byte with nothing normalized away, which is strictly stronger than the normalize-then-compare that was designed. GROMACS's own `mdout.mdp` *is* full of timestamps and echoed defaults, which is precisely why the module reads `sim/<stage>.mdp` — Dock2MD's input — and never `mdout.mdp`.

**Replay uses the real production path and a deliberately minimal stand-in.** The three calls are `ExecutionPolicy.build_gromacs_plan` → `resolve_stage_settings` → `generate_mdp`, in that order, with no substitutions, which is what makes this a regeneration rather than a reconstruction; `md_resume._snapshot_effective_config` records `dict(config.protocol)` verbatim, so what is replayed is exactly what the orchestrator originally handed the planner. The one substitution is `_ProtocolOnlySystem`, a frozen dataclass with a single `force_field_family` field, because that is the entirety of what `ExecutionPolicy` reads off a `PreparedSystem` — two sites, both the same attribute, with no file I/O. Building a real `PreparedSystem` would mean inventing topology paths, coordinate paths and a whole `PreparationProvenance` for a code path that reads none of them. The seam is intentional and loud: if `ExecutionPolicy` ever starts reading a second field, this raises `AttributeError` on the first run rather than quietly verifying against a wrong plan.

**Calibrated against real corpus data before being trusted, per DD-150's lesson that a criterion firing on every correct run is broken rather than strict.** Run across all 18 completed directories, the verdicts separate cleanly: VAL-003/004/005/006 `run_output` and `_dd136` plus VAL-007 `run_output` report `DRIFT`; `VAL-006/run_output_cutoff12` and `VAL-007/run_output_dd136` verify; `VAL-006/run_output_cutoff10` is `WITH_DECLARED_OVERRIDES`; the four OpenMM runs are `NOT_ASSESSABLE`. This independently confirmed the archival roadmap's premise — **only two runs in the corpus were Protocol v1** — and is what put VAL-003/004/005 into Phase A's re-run list.

The distinction the calibration sharpened is worth stating on its own, because it is the reason the middle verdict exists. `run_output_cutoff10` and `VAL-005/run_output_dd136` both ran at 1.0 nm and produce an identical two-line deviation from the frozen protocol. One *declared* the value, and provenance recorded it, making 1.0 nm a run input. The other inherited it because the shipped default moved underneath it, and declared nothing, making the same number drift. A verifier that judged the `.mdp` files alone could not tell these apart; one that regenerates from provenance separates them without being told they differ.

**Exit codes are a policy and not a scientific judgement.** `main` returns non-zero for everything except `VERIFIED`, because the question it answers is "may this directory be archived as Protocol v1 evidence?" For `WITH_DECLARED_OVERRIDES` that non-zero means *not eligible for the v1 archive* and says nothing about whether the run is valid — DD-136's control arm is a good run, a reproducible run, and a necessary one; it simply is not v1. Read the verdict, never the exit code alone. The intended dispositions are: `VERIFIED` archive; `WITH_DECLARED_OVERRIDES` reproducible, keep, do not archive under v1's name; `DRIFT` investigate or re-run; `NOT_ASSESSABLE` manual review.

**The tests were mutation-tested three ways rather than assumed, because a verifier whose own tests cannot detect a broken verifier is decoration.** Blinding the file comparison kills the drift tests; blinding either the strip or the free-key classification kills the membership tests — different tests, different reasons, which is the evidence that the two properties are genuinely independently checked. All 19 fixtures are synthetic and built in `tmp_path`: the real corpus runs are heavy, machine-specific and live outside the repository on the D: drive, so they are calibration data and deliberately not test dependencies.

Related: DD-136 (the cutoff change, its revert, and the two-arm experiment this verifier learned to tell apart), DD-138 (`protocol.advanced` as the closed user-override block), DD-150 and commit `7fb291a` (the freeze and its literal pins — the other half of this proof), DD-135 (`run_provenance.json`, without which no run would be assessable), DD-066/DD-080 (the `resolve_stage_settings`/`generate_mdp` split this replays through), DD-151 (Protocol v2, whose runs this will demote out of v1 without modification).

---

## DD-154 — [INVESTIGATED — resolved by DD-438] Incomplete deposited structures: the loud refusal and the silent repair

**Status: design investigation, not a decision. No strategy is selected here and
no code is proposed.** This entry exists because VAL-011 produced evidence that
outgrew DN-003's stub, and because the evidence turned out to describe two
different problems that a single "add side-chain completion" feature would have
conflated. Promoting DN-003 to a DD follows the standing rule that a Design Note
becomes a Design Decision on recurrence; what follows is the recurrence and what
it actually showed.

**The reported symptom.** `VAL-011_1OYT` (thrombin + FSN) fails Phase A at
receptor preparation. `gmx pdb2gmx` exits non-zero with

    Residue 70 named ARG of a molecule in the input file was mapped
    to an entry in the topology database, but the atom CG used in
    that entry is not found in the input file.

GROMACS's sequential residue 70 is chain H ARG 75 in the deposit's own
chymotrypsinogen numbering — the two numbering schemes differ, which is why the
error message cannot be grepped for directly. That residue carries N, CA, C, O
and CB and nothing else. The deposit declares this itself:

    REMARK 470 MISSING ATOM
    REMARK 470   M RES CSSEQI  ATOMS
    REMARK 470     ARG H  75    CG   CD   NE   CZ   NH1  NH2

The truncation is byte-identical in the raw `1OYT.pdb` and in the corpus's
filtered `complex_generic.pdb`, so the corpus filter is exonerated. Dock2MD has
no side-chain completion step, so a system that passes every Phase-1 oracle
cannot reach MD. **This half is a capability gap and it is not a defect** — the
pipeline refuses, loudly, with a non-zero exit and a message naming the atom.
Nothing incorrect is produced.

**What the investigation found underneath it, which is a defect.** 1OYT also
carries thirty `REMARK 465` lines — whole *unlocated residues*, a different
category from unmodelled side-chain atoms — including chain H 147A through 147G.
`pdb2gmx` said nothing about those, because it failed on the ARG first. Probing
past the refusal (a throwaway copy with ARG H 75 renamed to ALA, which it
already structurally is) shows what happens when the loud failure is removed:

    THR 147 CA -> GLY 150 CA   8.20 A     (backbone gap in the deposit)
    THR 147 C  -> GLY 150 N    6.97 A     (the atoms pdb2gmx bonds)

`pdb2gmx` **succeeds**, exit 0, and writes a real peptide bond between THR147's
C and GLY150's N into `probe_Protein_chain_H.itp` — a bond 5.2x its equilibrium
length. It emits exactly one line of protest,

    Long Bond (2392-2394 = 0.696576 nm)

and then proceeds. A walk of every consecutive residue pair in the generated
chain-H topology finds **zero** missing peptide bonds: as far as the topology is
concerned chain H is continuous, and the seven absent residues have been closed
up rather than represented as a break. Energy minimization would then pull that
bond to 0.1335 nm, dragging two genuinely separated segments of the protein
together, and every downstream observable would be computed on the result. No
stage after preparation has any way to know this happened.

**The warning is already in a string the code reads.** `PreparationEngine.
_prepare_receptor` (`preparation_engine.py:606`) runs `pdb2gmx` with
`capture_output=True` and, on `returncode != 0`, raises with both streams
attached. On `returncode == 0` it extracts the total charge from
`result.stdout` via `_TOTAL_CHARGE_RE` — deliberately, so the net charge is
read from GROMACS's own output rather than recomputed — and discards everything
else. `Long Bond` appears on that same stdout. So this is not a missing-capture
problem requiring new plumbing; the evidence is present in a local variable at
the moment of the decision and is dropped. (`Total charge` is stdout-only;
`Long Bond` is written to both streams.)

A second, smaller gap compounds it: `pdb2gmx`'s output is not persisted to any
archived run directory. `run_output_v1/*` contains `sim/*.log` from `mdrun` and
`prep/` artifacts, but no capture of the preparation subprocesses, so a
`Long Bond` warning leaves no trace even in a completed, archived,
`PROTOCOL_V1_VERIFIED` run. An earlier scan of the Phase A runs for
`"long bond"` returned six clean results and was a **false negative** for this
reason; the finding above was established by measuring backbone C→N distances in
each `prep/receptor_processed.gro` instead.

**The Phase A archive is clean, and this was checked rather than assumed.** All
four systems that reached `pdb2gmx` — VAL-003, VAL-004, VAL-005, VAL-012 — have
zero backbone C→N distances above 0.25 nm (equilibrium is 0.1335 nm). VAL-010
and VAL-011 never produced a `receptor_processed.gro`. No archived v1 result is
affected.

**Why the two halves must not be solved together.** They fail in opposite
directions and therefore have opposite urgency. Missing side-chain atoms produce
a refusal: the user is told, nothing wrong is archived, and the cost is that a
valid system cannot run. Missing residues produce a silent repair: the run
completes, verifies, archives, and is wrong. A feature that "handles incomplete
structures" by adding a rebuilder would fix the first and *mask* the second,
because the rebuilt structure would sail past the same undetected gap. Per the
standing separation of bug fixes from features, the detection question is the
bug and belongs on its own short path; the rebuilding question is the feature
and is what the rest of this entry is about.

Detection also sits on the safe side of DN-001's invariant — *inference may
improve reproducibility records, but must never alter scientific behavior.*
Reading a warning GROMACS already emitted and refusing, or recording it, is
observation. Choosing coordinates for atoms the experiment did not see is
action, and is exactly what that invariant governs.

**`pdb2gmx -missing` is rejected, and the reason is specific.** It suppresses
the completeness check so a topology is built around the hole: the residue keeps
its ARG identity and its ARG charge distribution while lacking the atoms that
carry most of that charge. That is not a repaired structure but a chemically
incoherent one, and it converts a loud, correct refusal into a silent, wrong
success — the same failure shape as the chain-gap defect above, deliberately
adopted. It must not be used as the quick fix for VAL-011.

**The strategy space, stated without a choice being made.** These do genuinely
different things and the differences are scientific, not ergonomic:

- **Reduce** adds hydrogens and optimizes their placement. It does not build
  missing heavy atoms and so does not address either half.
- **SCWRL4** predicts side-chain conformations on a fixed backbone from a
  rotamer library. Squarely aimed at the `REMARK 470` half; no loop building.
- **PDBFixer** (OpenMM) adds missing heavy atoms and can build short missing
  loops. Addresses both halves, with modest quality for longer gaps.
- **MODELLER** does full comparative modelling including loops, with the
  strongest loop protocol of the list and the heaviest licensing and runtime
  cost.
- **Rosetta** loop modelling and side-chain repacking, highest quality and
  highest cost, and a large dependency to take on.
- **Dunbrack-library repair as in ChimeraX `dockprep`** is what DN-001 already
  identified as a *risk in incoming receptors* Dock2MD cannot detect. That was
  an argument about unknown provenance, and it is not an argument that Dock2MD
  should perform the rebuilding itself — the distinction matters and DN-003
  already records it.

Three questions have to be answered before any of these is a candidate, and
this entry deliberately answers none of them. Whether Dock2MD should build
atoms at all, or should refuse with a message naming the tool to use — the DN-001
boundary, which held that Dock2MD consumes prepared receptors rather than
preparing them, and which was decided for optimization rather than for
completion. Whether a rebuilt receptor can enter the validation corpus as
evidence at all, given that oracle claims would then rest partly on predicted
coordinates. And how a rebuild would be recorded, since a run whose receptor was
silently completed is not reproducible from its inputs, which is DD-153's
concern arriving from a new direction.

**What VAL-011 should do in the meantime.** It stays failing, and it stays in the
corpus, under DD-152's `open_defects` mechanism — the precedent that a system
committed as FAILING is evidence rather than an embarrassment. It must not be
worked around by editing the validation asset: the truncation is in the deposit,
and a corpus that quietly repairs its own inputs stops being able to discover
this class of problem. Nor should the ARG be completed by hand to "unblock" it,
which would walk it straight into the chain-gap defect this investigation only
found by doing exactly that.

Related: DN-001 and its invariant (the receptor-preparation boundary, and why
recording is safe where acting is not), DN-003 (the stub this promotes, and its
note that rebuilt side chains are a provenance risk rather than a mandate),
DD-152 (`open_defects`, and VAL-011's disposition), DD-153 (protocol identity —
a silently repaired receptor is reproducible from its `.mdp` files and not from
its inputs), DD-123 (the previous time a `pdb2gmx` behaviour was misdiagnosed
before its real cause was found), DD-111 (VAL-005's Zn triad, the standing
example of a preparation step destroying real chemistry).


### Addendum (2026-10-02) — "No archived v1 result is affected" is wrong for VAL-010

The paragraph above, "The Phase A archive is clean", says VAL-010 and VAL-011 never produced a
`receptor_processed.gro`. That was true when it was written for VAL-011 and is **wrong for VAL-010**, whose
`run_output_v1` completed on 2026-08-06 (`PROTOCOL_V1_VERIFIED`, `docs/MD_VALIDATION_EVIDENCE.md` §8). Found by the
OpenMM campaign's DD-303 (a scan of the corpus inputs for `REMARK 465` gaps), then measured on the GROMACS runs
themselves; nothing here is inferred from the OpenMM side.

**What the VAL-010 GROMACS topology contains.** Every VAL-010 run's `prep/system.top` (`Protein_chain_A`, `[ bonds ]`)
carries two peptide bonds between non-sequential residues: PRO 258 C to ASN 265 N (atoms 3846-3848) and ASP 494 C to
PRO 498 N (atoms 7407-7409). That topology was read for `run_output_v1`. The other ten run directories (v1 replicas
02-05, v2 replicas 01, 01_retry1 and 02-05; eight of the eleven are also on the D: tree) were checked through their
`receptor_processed.gro` and `system_ions.gro`, which give the same two stretched C-N distances to the third decimal.

**Strain at step 0.** In `receptor_processed.gro` and `system_ions.gro` the two C-N distances are 0.711 nm and 0.405 nm;
amber14sb's C-N bond is b0 = 0.1335 nm, kb = 410,032 kJ/mol/nm^2 (read from the installed `ffbonded.itp`). The harmonic
bond term alone is 68.3 MJ/mol and 15.1 MJ/mol; angle and dihedral terms across the gap are not counted.

**What minimisation did.** v1 EM (converged, Fmax < 1000, 1,038-1,335 steps across the five v1 runs) pulled the bonds to
0.134-0.137 nm; v2's `minimize` to 0.148 and 0.141 nm in the replica checked. The flanking C-alpha atoms moved up to
0.27 nm (ASN 265), falling below 0.05 nm within about three residues. EM's step-17 SETTLE message
(`sim/step17b.pdb`) is a water about 6 nm from either gap and is unrelated. The final frames of the v1 runs' NVT, NPT and production stages keep them at 0.127-0.137 nm.

**Which results depend on it.** The closed loops are part of the system in every VAL-010 trajectory, v1 and v2 alike, so
they are constant across the v1-versus-v2 comparison rather than a difference between its arms. The gap residues are
2.3-3.1 nm from donepezil at the start (the nearest flanking residue, LEU 254, is 1.15 nm), so ligand-contact
observables are expected to be affected weakly. Global protein observables computed on that structure (RMSD, RMSF,
radius of gyration, PCA, DCCM) are computed on an artificially closed loop; the size of that effect has **not** been
measured. Not affected: VAL-010's corpus contacts (`wwpdb_annotation`, independent of MD) and its `PROTOCOL_V1_VERIFIED`
membership, which attests the `.mdp` protocol and nothing about the receptor. The Dock2MD-manuscript repository has no
VAL-010 number to correct (its only DD-151 mention is the generic `positioning/PUBLICATION_SCOPE.md` row).

**Not checked.** The nine runs' `analysis/` outputs were not re-derived without the gaps, so "weakly affected" is a
position from geometry, not a measurement. VAL-011 has no MD run to check. Whether any run outside the corpus bridged a
gap is unknown; DD-311 proposes the detection that would say.

**Addendum, 2026-10-26: resolved by DD-438.** Half (b), the silent chain-gap repair, was closed by DD-311's detection. Half (a) and the strategy question this entry left open are decided in DD-438: Dock2MD does not build atoms; an incomplete deposit is completed outside the package and recorded as a labelled input, and VAL-011 now has one (`complex_prepared`). Nothing above is edited.

---

## DD-155 — [IMPLEMENTED] A selector grammar with two implementations, and the repair that briefly made it worse

**The defect as reported, and the defect as found.** VAL-010 failed with a `Boost.Python.ArgumentError` raised from inside `Chem.RemoveHs`, several frames from its cause: `select_ligand_lines` compared the whole selector token against the three-character residue-name column, so DD-109's qualified form `A:E20:604` matched nothing, the PDB block was empty, and `MolFromPDBBlock` returned `None`. That reading is correct and incomplete. The parsing gap was one symptom of a structural fact — **the selector grammar had two independent implementations**, and only one of them was in the failing traceback.

**The repair made the other half worse before it made it better.** `1acc1e5` taught `select_ligand_lines` the grammar. It did not teach `md_receptor_extraction.filter_out_ligand_lines`, which removes that same residue to derive the protein-only receptor. Selecting the ligand and removing the ligand are two halves of one operation, and a disagreement between them is not a failure — it is a duplicated ligand:

```
'LIG'        ligand=2  receptor_kept=2  LIG_left_in_receptor=0
'A:LIG:604'  ligand=2  receptor_kept=4  LIG_left_in_receptor=2
```

The qualified form extracted the ligand correctly *and* left it standing in the receptor, so the prepared system carried the same atoms twice with no error raised anywhere. For one commit, a loud crash had been converted into a silent scientific error on the path the fix did not cover. That is the more important finding, and it was not visible from the traceback, the failing system, or the fix's own passing tests — only from asking which other code reads the same token.

**Why a `HETATM` ligand was never affected, and why that is not reassurance.** `filter_out_ligand_lines` strips every non-metal `HETATM` unconditionally, so Dock2MD's own reconstructed complexes were saved incidentally by a rule that has nothing to do with selectors. The exposed case is a ligand written as plain `ATOM` records — the CHARMM-GUI `step1_pdbreader.pdb` convention, and the entire reason that function accepts a residue name at all. A guard that happens to cover the common case while the uncommon case is the one the parameter exists for is not a guard.

**One owner, per DD-132.** The grammar now lives in `ligand_chemistry_restoration.ligand_selector_matches`, a single predicate both callers read; `select_ligand_lines`'s bare and qualified branches are expressed through it as well, so the two cannot drift apart again. It deliberately answers only "does this line belong to the named residue" — refusing an *ambiguous* selector requires the whole file and stays with the callers that have it. The import direction is acyclic: `ligand_chemistry_restoration` depends only on `constants` and `exceptions`.

Not imported from `receptor_ligand_extraction._parse_receptor_ligand_id`, which implements the same grammar for `docking.box.autobox_receptor_ligand`, for the reasons recorded at `_parse_qualified_ligand_selector`: that module raises `DockingRunnerError`, the wrong class for an MD-side selection failure, and the import would pull `reference_box` → `docking_runner` into a leaf module. Two implementations therefore remain, held identical by intent rather than by construction. That is a smaller version of the defect this entry records and is named here rather than hidden — the case for unifying them is real, and it is deferred because it requires moving an exception hierarchy, not because it is unnecessary.

**Scope: every consumer of the token, not every resname comparison.** `--ligand-resname` is declared at five CLI sites and consumed at six. `validate-docking --complex` resolves one token and feeds it to *both* halves, and `prepare-complex` reaches the same pair — those are the affected paths. `build --ligand-resname` was already correct because it delegates to `identify_receptor_bound_ligand` rather than reimplementing the grammar; delegation is what kept it out of trouble, which is the same argument as the single owner above. The many other `line[17:20]` comparisons in the codebase read *detected* resnames, never a user-supplied selector, and are correctly untouched.

**Verification.** Four new tests in `test_qualified_ligand_selector.py` cover the receptor side: an `ATOM`-record ligand stripped for all three selector forms, the select/remove partition (every atom record in exactly one output), removal taking only the named copy when two are present, and a malformed selector refused rather than degrading to "matches nothing". Mutation-tested against the pre-fix implementation — restoring `resname == ligand_resname` fails exactly those four and leaves the other fourteen passing. Note that the partition test does *not* fail for a `HETATM` ligand, which is the incidental-rescue point made above and the reason the fixtures use `ATOM` records. Full suite: 2,865 passed, 2 skipped.

**What this cost, and what it bought.** VAL-010 re-ran through the repaired path, completed 1 ns, and verified as `PROTOCOL_V1_VERIFIED` — the first Protocol v1 evidence produced through the corrected selector, and the fifth member of the archive (DD-153). The corpus found a defect that affects any user writing `CHAIN:RESNAME:RESNUM`, not only the corpus asset that exposed it.

Related: DD-109 (the grammar this implements), DD-132 (one owner per rule — the principle the defect violated and the repair applies), DD-107 (ligand-detection unification, the same argument applied to detection rather than selection), DD-153 (the archive VAL-010 rejoined), DD-145 (the corpus that surfaced it), DD-147/148/149 (the standing pattern: a validation artifact finds a source defect, and the repair is in source).

---

## DD-156 — [DIAGNOSED — NO REPAIR PROPOSED] ACPYPE parameterization is not bit-reproducible, and the cause is a timing benchmark inside sqm

**Found while proving something else.** DD-152's archive-impact experiment parameterized VAL-012's rapamycin twice — before and after a stereochemistry fix — to establish whether the fix reached the MD input. It did not: `sqm.in` was byte-identical between the two arms, sha `dc97814f1b53f967`, as were every atom-type file and all 1335 lines of bonds, pairs, angles and dihedrals. But the partial charges moved on 7 of 144 atoms, by at most 0.001 e.

That is the interesting result, and it very nearly got attributed to the wrong cause. A charge difference appearing in the same experiment as a chemistry fix reads as a consequence of the chemistry fix.

**Excluded by experiment rather than by argument.** Three further `sqm` runs were performed on the *before* arm's own unmodified `sqm.in`. All three agreed with each other on everything but timing, and all three reproduced the *after* arm's heat of formation (−579.45046518) rather than the *before* arm's (−579.45053507). The unfixed input reproduces the "fixed" numbers, so the stereo repair cannot be the cause. The three reruns also all took the `pseudo_diag=0` branch, as the after arm had.

**The mechanism is in sqm itself.** sqm benchmarks its diagonalization routines at runtime and selects between them on measured wall-clock time, announcing the outcome as `Setting pseudo_diag=0 for optimum performance`. Which branch wins depends on how loaded the machine is while the job runs. Two invocations on byte-identical input therefore take different numerical paths and converge to slightly different charges. This is a property of AM1-BCC parameterization as shipped, not a Dock2MD defect, and not something Dock2MD can pin without reaching inside AmberTools.

**The consequence, which is about how claims are worded.** The archived VAL-012 topology holds the `pseudo_diag=1` variant, so re-running it on a differently-loaded machine will not reproduce it byte-for-byte, and a verifier asserting byte equality on `.itp` charge columns would report drift where none exists. Any reproducibility claim about *parameterization* needs a charge tolerance — 0.001 e is the observed magnitude, so a threshold at or above that is the honest floor — while topology (atom types, connectivity, bonded terms) is reproducible byte-for-byte and can be asserted as such. The distinction is between two properties that a single "reproducible" verdict would conflate, which is the same shape as DD-153's split between protocol *identity* and protocol *membership*.

**Deliberately no repair here.** Nothing is proposed: not a tolerance-aware comparator, not a pinned sqm build, not a serialized parameterization queue. This entry records a measured property of a dependency so that a future reproducibility claim is not written in a form the tooling cannot honour. `validation/protocol_identity.py` today asserts nothing about ligand parameterization, so nothing is currently wrong; the trap is only sprung by extending it to cover topologies, and this exists to be read before that happens.

Related: DD-152 (the experiment that surfaced this, and which deliberately does not fold it in — attributing a pre-existing property of ACPYPE to a stereo fix would have been a false causal claim), DD-153 (protocol identity, and the precedent for splitting one verdict into properties that fail for different reasons), DD-145 (the corpus whose assets made a controlled before/after possible at all).

## DD-157 — [AUTHORIZED 2026-08-09 — implementation of the three blockers approved; scope limited to the controlled experiment] Protocol v2 Implementation Proposal

**Scope.** This is the *how* for Protocol v2; DD-151 is the *why* (rationale + PROPOSED evaluation criteria). It specifies the concrete changes to `mdp_generator.py`, the `.mdp.j2` templates, the topology/posre assembly, `protocol_identity.py`, and `run_provenance.json`, plus the migration and validation plan. **No `.mdp.j2`, no `mdp_generator.py`, no topology code is to be changed until (a) this proposal is signed off and (b) DD-151's three evaluation criteria are accepted.** This entry is design-only.

**Status gate (carried from DD-151).** Three blockers: (1) sign-off on the three evaluation criteria; (2) an infrastructure exception (with validation evidence) for the `protocol_identity.py` version bump, which lives in the FROZEN execution layer (DD-150/DD-153); (3) closing the `.edr`-vs-`.log` density-evidence gap (DD-150/DD-151) so the mechanistic endpoint is assessable.

**What v1 actually does (grounding, verified this session).** Four stages only — `em`, `nvt`, `npt`, `production` — generated by `mdp_generator.generate_mdp` from `resources/mdp/{em,nvt,npt,production}.mdp.j2`. Current defaults: `em_nsteps=50000` (steep, `emtol=1000`), `nvt_length_ps=100`, `npt_length_ps=100`, `production_length_ns=10`. **No `define` line is emitted by any template and no `POSRES` block is included in the assembled topology** — `grep` for `define`/`posres`/`POSRES` across `src/dock2md/` returns nothing. So v1 equilibration is *unrestrained*: the `posre_*.itp` files `pdb2gmx` writes into the prepared workspace are never `#include`d under `#ifdef POSRES`, and `gmx grompp` is never told `-DPOSRES`. This is exactly the missing `define = -DPOSRES` DD-151 identifies.

### 1. Exact stage sequence

Canonical v2 chain (six stages). DD-151's "what each stage answers" lists six jobs; this realizes all six as distinct `.tpr` stages so each has its own stop condition:

| # | Stage | Template | Ensemble | `define` | Restraint k | End condition |
|---|---|---|---|---|---|---|
| 0 | `minimize` | `em` | — | `-DPOSRES -DPOSRES_LIG` | 4000 | `emtol` reached |
| 1 | `solvent_relax` | `nvt` | NVT | `-DPOSRES -DPOSRES_LIG` | 4000 | **density** plateau |
| 2 | `thermalize` | `nvt` | NVT | `-DPOSRES -DPOSRES_LIG` | 4000 | **temperature** plateau (gen-vel) |
| 3 | `density_relax` | `npt` | NPT | `-DPOSRES -DPOSRES_LIG` | 4000 | **density** at target |
| 4 | `restraint_release` | `npt` | NPT | `-DPOSRES -DPOSRES_LIG` | 4000→2000→1000→0 (ladder) | pose persists (RMSD gate) |
| 5 | `production` | `npt` | NPT | *(none)* | 0 | analysis only |

Cost variant (documented, not default): merge stages 1–2 into one NVT (`solvent_relax` doing both density + temperature, restraints held). This is the 5-stage chain DD-151's "four questions + production" summary describes. **Recommendation: keep the six-stage split as canonical** — the reviewer's central critique is that v1 collapses several jobs into one stage with one stop condition, so splitting is the point. The merge is a fallback only if the replica-validation cost (§12) proves prohibitive; decide it *before* implementation, not during.

Note on template reuse: `solvent_relax`/`thermalize` both map to the `nvt.mdp.j2` body (differ only by length + end-condition metric); `density_relax`/`restraint_release`/`production` all map to `npt.mdp.j2`. The stage *name* drives ordering and `define`, not a new template body.

### 2. Stage durations (PROPOSED; confirm against the v1 defaults above)

Durations are **maximum caps with data-driven stop conditions**, per the Chodera/Clark lesson (automated equilibration detection is a reporting instrument, not a gate): a stage ends when its end condition is met *or* the cap is hit.

| Stage | Nominal | Hard cap | Stop condition |
|---|---|---|---|
| `minimize` | 50000 steps (inherit v1) | — | `emtol=1000` |
| `solvent_relax` | 250 ps | 500 ps | liquid density plateau (~1.0 g/cm³ for water) |
| `thermalize` | 250 ps | 500 ps | temperature plateau at `ref-t` |
| `density_relax` | 500 ps | 1 ns | box density at target |
| `restraint_release` | 3 × 200 ps = 600 ps | 1 ns | per-window pose-RMSD gate (below) |
| `production` | inherit v1 (`production_length_ns`, default 10 ns; corpus may override) | — | — |

These lengthen v1's 200 ps total equilibration substantially; the lengthened equilibration is itself the hypothesis under test (the mechanistic endpoint).

### 3. Restraint targets (atoms)

- **Protein:** heavy atoms only (matches `genrestr`'s "solute heavy" default and the survey consensus). No hydrogen restraints. Refinement option: backbone-only for the soft release windows (CHARMM-GUI distinguishes backbone/sidechain); out of scope for v1 of v2.
- **Ligand:** all heavy atoms (the ligand is small; restraining H is pointless and would over-constrain).
- Both guarded independently: protein under `#ifdef POSRES`, ligand under `#ifdef POSRES_LIG`.

### 4. Force constants

- **Opening k = 4000 kJ mol⁻¹ nm⁻²** (≈ 10 kcal mol⁻¹ Å⁻²) — the cross-package consensus from DD-151's survey (CHARMM-GUI 4000, AMBER/BioSimSpace ~4184). Declared in **GROMACS units** in the config (the survey's central lesson: a ~500× spread is invisible when everyone reports in their own units).
- Held at 4000 through stages 0–3.

### 5. Restraint-release schedule

- Stages 0–3 hold k=4000 (both protein + ligand).
- Stage 4 (`restraint_release`) is a graded NPT ladder of **three sub-windows**, each its own `.tpr`:
  - W1: k=2000
  - W2: k=1000
  - W3: k=0 (free — `posre` files written empty, define retained, so inclusion is a no-op)
- The ladder is **monotonic decreasing**. Each window ends on a per-system gate: ligand heavy-atom RMSD to the *start-of-release* pose must stay within a tolerance (PROPOSED 0.2–0.3 nm). If a window exceeds tolerance, it **holds and flags** — that is the actual measurement: a pose that needs the spring to stay put is revealed, not laundered into a "stable" observation.
- Production: `define` drops `-DPOSRES`/`-DPOSRES_LIG` entirely; zero restraints.
- The decreasing k lives in the **posre.itp *content***, not in `define` (GROMACS `define` cannot carry a force constant). So `define = -DPOSRES -DPOSRES_LIG` stays constant through stages 0–4; only the included posre file's `fc` changes between windows.

### 6. POSRES_LIG generation

- `pdb2gmx` does **not** write a ligand `posre.itp` (it only writes `posre_Protein.itp`), and CHARMM-GUI's default schedule notably omits ligand restraints — the exact omission that produces ligand-conformation drift. So v2 must generate the ligand restraint explicitly.
- New pipeline step (after complex assembly): build a **ligand-only index group** (by the ligand's residue name) and run `gmx genrestr -f <ligand.gro> -n <ligand>.ndx -o posre_Ligand.itp -fc <k>`. This is a **new artifact** (`posre_Ligand.itp` + a ligand `.ndx`) the prepare step must emit — v1 emits neither.
- Generated at each ladder k, **paired with the protein posre at the same k** (so both move together down the ladder), and guarded by `#ifdef POSRES_LIG` in the topology, independent of `-DPOSRES`.

### 7. Topology changes

- Preserve pdb2gmx's protein `#ifdef POSRES\n#include "posre_Protein.itp"\n#endif` in the assembled complex topology (the merge step must not strip it).
- Add `#ifdef POSRES_LIG\n#include "posre_Ligand.itp"\n#endif` to the topology (new).
- The release ladder changes the **content** of `posre_Protein.itp` / `posre_Ligand.itp` between windows (regenerated with decreasing `fc`); the topology and `define` are unchanged across the ladder.
- For k=0 windows and production, the posre files are written empty (or the define is dropped), so no restraint is applied.

### 8. MDP template changes (`resources/mdp/*.mdp.j2`)

- Add a **conditionally-emitted `define` block** to `em`/`nvt`/`npt`/`production` templates, mirroring the existing `pressure_block`/`trajectory_block` pattern:
  ```
  {define_block}
  ```
  rendered as `define = -DPOSRES -DPOSRES_LIG\n` only when restraints are active for that stage. **When empty, no `define` line is written → v1 output is byte-identical** (preserves DD-138's pinned `test_mdp_generator.py` assertions). This is the single most important backward-compatibility guarantee.
- ~~Optional: `refcoord-scaling = com` when restraints are on (so center-of-mass motion doesn't fight the restraint). PROPOSED; off by default.~~ **SUPERSEDED (2026-08-31) — see the addendum "`refcoord-scaling = com` is required, not optional" at the end of this DD.** This line is retained for chronology, but it is no longer the scientific characterization of this parameter: `refcoord-scaling = com` is **required** for the amended restrained, pressure-coupled stages, not optional, and the stated rationale (center-of-mass motion "fighting" the restraint) is not the operative mechanism.
- No other change to the four template bodies.

### 9. `mdp_generator.py` changes

- Extend the accepted stage set beyond `em/nvt/npt/production` to the v2 names (`solvent_relax`, `thermalize`, `density_relax`, `restraint_release`), each **mapped to the existing `nvt`/`npt` template bodies** (no new template text).
- `resolve_stage_settings` / `generate_mdp` accept a per-stage `define` and `restraint_k`, and emit the `define_block` when present. The release windows carry their own `restraint_k` (2000/1000/0); the held stages carry 4000.
- The `ExecutionPlan`/per-stage settings gain `define`, `restraint_k`, and a `release_windows` list (k per window). v1 plans populate none of these → empty define → identical `.mdp`.
- No scientific judgment is added here (DD-080/DD-138 invariant: this module formats only).

### 10. Backward compatibility

- **v1 runs are byte-for-byte unchanged**: no `define` emitted, same four stages, same `.mdp` text → `test_mdp_generator.py` pinned literals still pass.
- v1 stage names (`nvt`/`npt`) remain valid; v2 adds names alongside them.
- **Protocol identity** (DD-153): v1 = `production_v1`, v2 = `production_v2` (HTMD-style versioned naming, the identity lives in the *type*, not silently in parameters). Recognizing the v2 stage sequence as `production_v2` is a change to `protocol_identity.py`, which sits in the **FROZEN execution layer** — it proceeds only with an infrastructure exception backed by validation evidence (the reviewer's gate), not argument.

### 11. Provenance / versioning impact

- `run_provenance.json` (DD-135) gains, per v2 run: `protocol_version` (`v2`), the restraint ladder (`restraint_k` per stage/window), `define` per stage, restraint targets (atom set), `posres_lig` present (bool), and the opening force constant. This is what makes a v2 run *never* silently readable as v1.
- Provenance multiplication (DD-146): v2 introduces a new cohort — `production_v2` — alongside `production_v1`. Each v2 production run is one of **n=5 replicas × 2 protocols × 5 systems = 50** production runs in the validation.
- **The `.edr`-vs-`.log` density gap (DD-150/DD-151) must be closed** as part of v2: the evidence module currently reads `.log` for density and reports it NOT ASSESSED. To judge the mechanistic endpoint, it must read density from the **`.edr`** (energy file). This is a separate, required change in the evidence/analysis layer, not in `mdp_generator.py`.

### 12. Migration strategy from v1

- v2 is **opt-in**: selected via `protocol: v2` (or `equilibration: restrained`) in the MD config / `protocol.advanced`. Default stays `v1` until v2 is validated and a separate decision flips it.
- This is a **new protocol choice, not an override of v1's parameters** — the `protocol.advanced` closed surface (DD-138) is unaffected. v2 does not silently change the meaning of existing v1 evidence.
- No migration of existing runs; v1 corpora remain valid under v1's name. The v1-vs-v2 comparison is a *new* experiment, not a re-run.

**Validation experiment design.**
- *Systems*: 5 archived systems from the v1 corpus with literature contacts already validated — VAL-004 (1RA2, Asp27 salt bridge), VAL-005 (1CIL, His94/96/119 triad), VAL-010 (4EY7, Phe295/Tyr337), plus two further DD-145 corpus systems (exact pick TBD from the five archived systems).
- *Replicas*: n=5 per protocol per system (Knapp et al. 2018 floor for detecting a protocol difference; three is only the reporting floor). 5 v1 + 5 v2 × 5 systems = **50 production runs**.
- *Per v2 run*: the six-stage restrained equilibration above; per v1 run: the current four-stage unrestrained equilibration.
- *Metrics* (the DD-151 PROPOSED evaluation criteria, restated as the rubric):
  - Primary: ligand heavy-atom RMSD to crystal pose over production — v2 hypothesized equal-or-lower median **and** materially lower cross-replica variance than v1.
  - Secondary: contact-occupancy reproduction of the literature contacts above — occupancies hypothesized to move less between replicas under v2.
  - Mechanistic: density & temperature at production start (read from `.edr`) — v2 hypothesized earlier + tighter. (Most likely to hold even if the others show nothing.)
- *Tooling needed (new, in `validation/`)*: a v1-vs-v2 comparator that aggregates per-system, per-replica RMSD series and contact occupancies, and the `.edr`-based density reader (closes the DD-150 gap). PLIP + RMSD analyzers already exist and are reused.
- *Decision rule (PROPOSED, honesty-of-claims per DD-156)*:
  - Adopt v2 as default **iff** the primary endpoint shows equal-or-lower median RMSD **and** materially lower cross-replica variance, OR the mechanistic endpoint clearly improves while primary is not worse.
  - If primary + secondary show nothing but mechanistic improves → v2 is "innocuous but unproven": keep as opt-in, **do not** flip the default.
  - If primary is *worse* under v2 → v2 is rejected; the restrained-equilibration hypothesis is not supported for this system class.

**What is decided vs. open (this proposal).** Decided: the six-stage sequence, opening k=4000 declared in GROMACS units, the independent `POSRES_LIG` macro + `gmx genrestr` generation, the posre-content (not define) release ladder, the byte-identical v1 `.mdp` via conditional `define_block`, and the opt-in migration. **Open / blocking:** (1) sign-off on DD-151's three evaluation criteria; (2) the `protocol_identity.py` infrastructure exception (validation-evidence-backed); (3) the `.edr` density-evidence fix; (4) the 5-vs-6 stage cost decision; (5) the exact release-window count/tolerances and the two remaining validation systems.

Related: DD-151 (v2 rationale + PROPOSED evaluation criteria — the *why* this implements), DD-150 (equilibration evidence, the freeze, the `.log`-not-`.edr` density gap), DD-153 (protocol identity — the versioned `production_vN` naming, FROZEN), DD-138 (`protocol.advanced` closed surface; byte-identical `.mdp` guarantee), DD-135 (`run_provenance.json`), DD-146 (provenance multiplication), DD-145 (the corpus supplying the 5 archived systems + literature contacts), DD-136 (the cutoff — same "universally practiced, uncontrolled" shape), DD-156 (honesty-of-claims precedent this entry follows), DD-080/DD-066/DD-073 (mdp_generator split, template resources). Sources: GROMACS `grompp`/`genrestr` docs; CHARMM-GUI GROMACS pipeline (staged restraint release); AMBER/BioSimSpace restraint vocabularies; Knapp et al. 2018 (JCTC, replica reproducibility — 5–10 rule); Chodera 2015 & Clark et al. 2024 (equilibration detection as reporting, not gate); Menzer et al. 2019 (end-point FE restraints). **Ge & Mobley 2021 (ChemRxiv) is RETRACTED — do not cite.**

**Authorization (2026-08-09).** User signed off on DD-151's three evaluation criteria as the pre-registered rubric and authorized proceeding on the three DD-157 blockers (`protocol_identity.py` version handling, `.edr`-based density evidence, Protocol v2 implementation per this proposal), with these terms binding on implementation:

- This is authorization to conduct the controlled experiment, **not** approval to make Protocol v2 the default.
- Protocol v1 templates, its pinned `test_mdp_generator.py`/`test_protocol_v1_frozen.py` literals, and existing archived v1 evidence (`validation/protocol_v1_archive.yaml`) must remain byte-identical and untouched.
- v2 must be explicitly versioned/opt-in (`protocol: v2` / `production_v2`), never a silent change to v1's meaning.
- The three criteria, the n=5×2×5 sample size, and the decision rule (DD-157 §"Validation experiment design") may not be silently modified mid-experiment. If an implementation limitation makes a criterion unmeasurable as specified, implementation stops and reports rather than substituting a different metric.
- Before the 50-run experiment begins, report: implementation changes made; tests passed; exact v1/v2 configuration; systems and replica count; estimated compute cost; how each of the three endpoints will be calculated; confirmation v1 is unchanged.
- No merge to `main` and no v2 default adoption without explicit user review of the experimental results.

**Implementation landed (2026-08-09, `4a748fb`).** All of DD-157's infrastructure built as parallel v1/v2 structures per the user's explicit architecture mandate — see `WORK_IN_PROGRESS.md`'s session record and the plan at `/home/mushakibbb/.claude/plans/twinkly-greeting-clover.md` for the full design. `pytest -m "not slow"`: 2789 passed, 7 pre-existing failures (VAL-014 apo-driver gap, confirmed unrelated via `git stash`). Archive gate still admits all 9 v1 members unchanged. One real defect found and fixed during implementation: v2's production stage originally reused the literal name `production`, byte-identical in output to v1's own — this made v1's completely unmodified `protocol_identity.py` falsely report `PROTOCOL_V1_VERIFIED` for a v2 run (confirmed by direct testing). Fixed by renaming to `production_v2` throughout, which also actually wires the "protocol version lives in the type name" naming this entry only described.

**Existing-v1-reuse audit and frozen experiment matrix (2026-08-09).** Before scheduling any Protocol v2 production runs, the user asked for an audit of whether already-completed v1 replicas (many 1 ns runs performed for v1 validation, predating this experiment) could count toward the n=5 v1 reference arm rather than assuming 50 fresh runs. Real inventory, not assumed — `validation/protocol_v1_archive.yaml` plus direct filesystem checks (`production.{xtc,edr,gro,log}` confirmed present for every candidate run and every replica subdirectory):

*Five systems (approved, replacing the original "3 named + 2 TBD" list):* **VAL-002, VAL-013, VAL-004, VAL-005, VAL-010** — five distinct biological targets. VAL-015 deliberately excluded even though it has an equal-sized existing replica set: it is the same biological system as VAL-002 (a PDB-REDO re-refinement of the identical crystal, same protein/ligand), so including both would spend two of five slots on one target and weaken the generalization the experiment is for.

*VAL-010's literature-contact provenance, resolved rather than assumed.* This entry's own "VAL-010's Phe295/Tyr337" citation traced to `tests/fixtures/cid3152` — a pre-VAL-010 Vina/PLIP docking fixture against the same donepezil/human-AChE system (confirmed by matching receptor residue identity at positions 86/286/295/337), not from VAL-010's own admission, which never ran a docking/PLIP step (`corpus.yaml`: `docking.verdict: not_attempted`). Better evidence existed unused: VAL-010's own archived Protocol v1 run already computed real per-frame contact occupancy from the actual crystal-pose MD (`run_output_v1/analysis/interaction_occupancy.csv`). Both PHE295 and TYR337 register `hydrogen_bond` at 100.00% occupancy (101/101 frames) — correcting the docking fixture's `hydrogen_bond`/`hydrophobic` split, which described a docked pose, not the crystal-pose trajectory this experiment actually uses. Recorded as `corpus.yaml`'s new `known_interactions` block for VAL-010 (`9fc9f74`).

*VAL-013's NADP(H)-stripping limitation* (documented in `protocol_v1_archive.yaml`'s VAL-013 note) is preserved as an explicit experimental caveat, not fixed as part of this experiment — the cofactor is silently stripped by the pipeline in every existing VAL-013 run and will be stripped identically in every new v1 and v2 run on this system, so it does not bias the v1-vs-v2 comparison; it does mean VAL-013's absolute occupancy numbers are not fully physiological, and any report of VAL-013 results must say so.

*Rule for pre-existing data.* An eligible pre-existing v1 trajectory contributes to the v1 reference arm's n=5, but is permanently labeled as pre-existing reference-arm data in every place it is counted or reported — never redescribed as having been generated as part of this experiment.

*Frozen 5×5 matrix (approved; changing it needs new explicit approval):*

| System | v1 replicas (existing + new) | v2 replicas (new) |
|---|---|---|
| VAL-002 (3HTB/JZ4, T4 lysozyme L99A) | 4 existing (1 archived, seed unset + 3 replicas, seeds 20260807/08/09) + **1 new** | **5 new** |
| VAL-013 (1MRQ/STR, NADP-dependent enzyme; NADP(H)-stripping caveat applies) | 4 existing (1 archived, seed unset + 3 replicas, seeds 20260809/10/11) + **1 new** | **5 new** |
| VAL-004 (1RA2/FOL, DHFR) | 1 existing (archived, seed unset) + **4 new** | **5 new** |
| VAL-005 (1CIL/ETS, carbonic anhydrase II) | 1 existing (archived, seed unset) + **4 new** | **5 new** |
| VAL-010 (4EY7/E20, acetylcholinesterase) | 1 existing (archived, seed unset) + **4 new** | **5 new** |

new_v1_runs = 1+1+4+4+4 = **14**. new_v2_runs = 5×5 = **25**. **total_new_runs = 39** (not 50).

*Frozen seed policy.* Where a v1 replica has a known, reproducible seed (the archived runs used `gen-seed = -1`, GROMACS's own randomize-per-run default, and are therefore NOT reproducible — labeled PRE-EXISTING/unset below, never paired), the corresponding v2 replica uses the **identical seed**, so any difference between them is attributable to the protocol, not to different initial velocities:

| System | v1 replica | seed | status | matching v2 replica seed |
|---|---|---|---|---|
| VAL-002 | archived | `-1` (unset) | PRE-EXISTING, unreproducible | v2 r5 = `50002` (no match possible) |
| VAL-002 | replica_01/02/03 | `20260807`/`20260808`/`20260809` | PRE-EXISTING | v2 r1/r2/r3 = same seeds |
| VAL-002 | replica_04 | `50001` | **NEW** | v2 r4 = `50001` |
| VAL-013 | archived | `-1` (unset) | PRE-EXISTING, unreproducible | v2 r5 = `50012` (no match possible) |
| VAL-013 | replica_01/02/03 | `20260809`/`20260810`/`20260811` | PRE-EXISTING | v2 r1/r2/r3 = same seeds |
| VAL-013 | replica_04 | `50011` | **NEW** | v2 r4 = `50011` |
| VAL-004 | archived | `-1` (unset) | PRE-EXISTING, unreproducible | v2 r5 = `50025` (no match possible) |
| VAL-004 | replica_02/03/04/05 | `50021`/`50022`/`50023`/`50024` | **NEW** | v2 r1/r2/r3/r4 = same seeds |
| VAL-005 | archived | `-1` (unset) | PRE-EXISTING, unreproducible | v2 r5 = `50035` (no match possible) |
| VAL-005 | replica_02/03/04/05 | `50031`/`50032`/`50033`/`50034` | **NEW** | v2 r1/r2/r3/r4 = same seeds |
| VAL-010 | archived | `-1` (unset) | PRE-EXISTING, unreproducible | v2 r5 = `50045` (no match possible) |
| VAL-010 | replica_02/03/04/05 | `50041`/`50042`/`50043`/`50044` | **NEW** | v2 r1/r2/r3/r4 = same seeds |

New seeds are plain fixed integers (`5000N` scheme), not calendar dates, so the seed identity is independent of whichever future date the runs actually launch on.

*Recomputed wall-clock estimate*, using each system's own measured v1 throughput (never one corpus-wide figure) and v2's real per-run simulated-time cost (1.6 ns of DD-157 staged equilibration + the same 1 ns production v1 uses = 2.6 ns total, ≈2.2× v1's ≈1.2 ns/run — restraint force evaluation does not meaningfully change ns/day): new v1 ≈ 2.2 CPU-days, new v2 ≈ 8.6 CPU-days, **total ≈ 10.8–12 CPU-days of serial wall-clock** on this single CPU-only machine (a range, not a point estimate, per this project's own "never use one per-system time estimate" rule).

**Confirmed:** none of the above changes DD-151's three pre-registered evaluation criteria, the n=5×2×5 target, or the decision rule. It only resolves which existing runs count toward the v1 arm, corrects one system's literature-contact provenance, and reduces the new-run count from an assumed 50 to 39.

**No MD runs have been launched under this reuse plan.** This addendum is the pre-experiment report the 2026-08-09 authorization requires, covering systems/replicas/seeds/compute cost; scheduling the 39 new runs is the next step, pending the user's go-ahead.

**Amendment (2026-08-10): `solvent_relax` generates initial velocities.** The campaign launched per the addendum above. Run 1/39 (VAL-002 v1 replica_04) completed cleanly; run 2/39 (VAL-002 v2 replica_01, the campaign's first v2 run) failed. Diagnosing that failure surfaced three unrelated real implementation defects (`GROMACSSimulationBackend.run_all_stages_v2` never wired to the real CLI dispatch path; `posre_Ligand.itp` written with global instead of moleculetype-local atom indices, plus a missing grompp `-r` flag; a hardcoded single-`posre.itp` assumption that breaks on any receptor pdb2gmx splits into multiple moleculetypes, found on VAL-005's Zn2+), all fixed as ordinary bug fixes with no protocol-scientific content. This addendum concerns a fourth, different-in-kind finding, uncovered only after those three were fixed.

*The original failure.* With the wiring/indexing bugs fixed, `minimize` converged normally (Fmax 904.8, comparable to v1's own 881.9 on the identical system, same `emtol=1000`) but `solvent_relax` — the first restrained NVT stage, shipped as `gen-vel = no`, `dt = 2 fs` — failed with LINCS constraint errors beginning ~step 225/125,000 (0.46 ps in), escalating to unphysical (hundreds-of-nm) bond lengths within four steps.

*VAL-002 `gen-vel=yes` full-duration rescue.* An isolated, single-variable diagnostic — identical coordinates, topology, restraint files, dt, constraints, thermostat, seed; only `gen-vel: no → yes` — ran the complete 125,000/125,000 steps (250 ps) with zero LINCS warnings, temperature 299.9 ± 2.2 K, restraint energy flat at 918 ± 48 kJ/mol, ligand C1–H1 bond length unchanged (0.111 → 0.109 nm) end to end.

*VAL-002 `dt=1fs` diagnostic — supporting evidence only.* A second isolated diagnostic (`gen-vel` held at `no`, only `dt: 2fs → 1fs`, `nsteps` unchanged at 125,000, so 125 ps of possible coverage) ran stable through 11,901 steps (11.9 ps) before being deliberately stopped once the result was decisive — zero LINCS warnings. This supports reading the failure as a numerical-integration sensitivity, not a topology defect, but was **not** adopted as the fix: weaker evidence (11.9 of a possible 125–250 ps, never run to completion) and real added cost (`dt=1fs` doubles this stage's step count for the same physical duration).

*VAL-005 cross-system diagnostic, unchanged recipe.* VAL-005 (1CIL, human carbonic anhydrase II + ETS, catalytic Zn2+/DD-111 — chemically and topologically distinct from VAL-002: a multi-moleculetype receptor vs. VAL-002's single chain) ran the **unmodified shipped** `gen-vel=no`/`dt=2fs` recipe successfully through the full `solvent_relax` (250 ps), `thermalize` (250 ps), `density_relax` (500 ps), and partway into `restraint_release_w1`/`w2`, zero LINCS warnings throughout, before being deliberately stopped once the comparison question was answered. **This disproves "gen-vel=no is universally unstable"** — the original instability is system-dependent, not a general DD-157 defect.

*VAL-005 `gen-vel=yes` full-duration validation gate.* Before amending the shipped default, a third isolated diagnostic — VAL-005, otherwise identical to its own successful baseline run above, only `gen-vel: no → yes` for `solvent_relax`, `dt` unchanged at 2 fs — ran the complete 125,000/125,000 steps (250 ps): zero LINCS warnings, temperature 299.9 ± 2.3 K, restraint energy flat at 1017 ± 53 kJ/mol. This closes the gate the amendment required: VAL-002 (originally failed) succeeds under `gen-vel=yes`, and VAL-005 (originally already succeeded) *also* succeeds under `gen-vel=yes` — introducing the change does not visibly disturb a system that never needed it.

*The change, and what it does not establish.* This amendment does not establish that the original `gen-vel=no` recipe is universally unstable; rather, it replaces it because `gen-vel=yes` is the only tested change that demonstrated full-duration stability on the system that exposed the failure, while also demonstrating full-duration stability on a chemically and topologically distinct system that was already stable under the original recipe.

*Exact protocol change.* `solvent_relax`: `gen-vel: no → yes` (`gen-temp`/`gen-seed` as already specified per-run — these fields were already emitted unconditionally, just previously inert). **Unchanged:** `dt` (2 fs), opening restraint force constant (4000 kJ/mol/nm²), restraint ladder, `constraints`/LINCS, EM tolerance, thermostat, the `thermalize`/`density_relax`/`restraint_release`/`production_v2` stage definitions, the 8-stage sequence, and every other DD-157 parameter. Implemented as a one-line change to `mdp_generator.py`'s `_V2_GEN_VEL_STAGES` constant (`{"thermalize"}` → `{"solvent_relax", "thermalize"}`).

`solvent_relax` generating initial velocities does not make `thermalize` redundant: `thermalize` remains DD-157's dedicated temperature-convergence/equilibration window under the thermostat with restraints still active, not merely the point where velocities first exist. Generating initial velocities consistent with the specified target temperature before restrained integration begins removes a numerical-stability failure mode in `solvent_relax`; it does not substitute for `thermalize`'s own convergence criterion.

*Effect on DD-151's endpoints and campaign structure.* None. The primary (ligand RMSD), secondary (contact occupancy), and mechanistic (density/temperature at production start) endpoints, their decision rule, and the n=5×2×5 sample size are all unaffected — the change is confined to `solvent_relax`'s initial-velocity handling, upstream of every endpoint's measurement window. No adaptive fallback, no per-system protocol selection, and no automatic parameter tuning were introduced; every v2 run in the campaign follows the identical, uniformly-applied amended recipe.

*Provenance.* `gen-vel`/`gen-temp`/`gen-seed` are already `.mdp`-text fields `protocol_identity_v2.py` compares — no new field was needed; a run generated under the amended recipe is honestly distinguishable from one generated under the original DD-157 text by the `.mdp` content itself.

*Disposition of prior runs.* `run_output_v2_dd151_replica_01` (VAL-002's original failing run) and every diagnostic workspace (`VAL-002_3HTB_JZ4/DIAGNOSTIC_genvel_isolation/`, `DIAGNOSTIC_dt1fs_genvel_no/`; `VAL-005_1CIL/dd157_amendment_check/run_output_v2_baseline_check/`, `DIAGNOSTIC_genvel_isolation/`) are preserved on disk, untouched, as the evidentiary record for this amendment. None counts as an experimental v2 replica toward DD-151's 39-run count.

**Regression coverage:** `tests/unit/test_protocol_v2_shape.py::test_gen_vel_stages_generate_initial_velocities`/`test_gen_vel_stays_no_for_every_other_stage` (pure-Python, pins the amended `_V2_GEN_VEL_STAGES` scope); `tests/integration/test_protocol_v2_real_execution.py` (real GROMACS, confirms `gen-vel = yes` reaches the real `solvent_relax.mdp` through the actual CLI path, and that `thermalize`/`density_relax` scope is unaffected). Full `pytest -m "not slow"`: 2940 passed, 7 pre-existing unrelated failures (VAL-014 apo-driver gap + one corpus.yaml/schema drift predating this work), zero regressions. Protocol v1's archive gate re-verified: all 9 members still `PROTOCOL_V1_VERIFIED`, unchanged.

**The 39-run campaign has not been resumed.** This amendment authorizes implementing the change (done, this addendum records it); restarting the campaign under the amended protocol is a separate, still-pending step.

**DD-157 addendum (2026-08-12) — recording a process deviation: the implementation reached `main` before the authorized experiment was review-complete.** This addendum's own "Authorization (2026-08-09)" body text is explicit: *"This is authorization to conduct the controlled experiment, not approval to make Protocol v2 the default,"* and *"No merge to `main` and no v2 default adoption without explicit user review of the experimental results."* Commit `2424759` (PR #2, merged 2026-08-10, titled "promote AI_GIT_POLICY.md to active default Git/GitHub policy" — a title that did not reflect its actual scope) squash-merged essentially the entirety of `docs/validation-framework` as it then stood into `main`, including the full v2 implementation (`execution_policy.py`, `restraint_generation.py`, `edr_reader.py`, `run_manifest.py`, `SimulationRunV2`, `run_all_stages_v2`, `mdp_generator.py`'s `generate_mdp_v2`) and this file's own DD-151/157 entries. At merge time only 1 of the campaign's 39 planned runs had completed; as of this addendum 5 of 39 have completed and the campaign is still actively running (from its own `docs/validation-framework` checkout, independent of `main` — see below) — it is not review-complete now either. PR #2's own description stated "Scientific Motivation: N/A — pure repository-governance change, no scientific/MD content touched," which its actual 240-file, 89,405-insertion diff contradicts; that mischaracterization is the most likely reason this went unreviewed as a scientific change at merge time.

**Containment audit findings, not a fix.** (1) No commit merged to `main` after `2424759` depends on any v2-only module — verified by grepping every file touched by every subsequent merged PR against the full v2 symbol set; zero matches except one unrelated `run_manifest.py` provenance field. (2) v2 execution is not reachable by accident: `md_run_orchestrator.py` only activates it via an explicit `protocol: version: v2` key that no shipped template sets, and no CLI flag exists for it on `md run`. (3) The live 39-run campaign consumes an editable install pointed at the `docs/validation-framework` checkout, not `main` — the premature merge did not cause it to run, and it does not depend on the merged `main` code either way.

**Disposition: retained, not reverted, per the user's explicit decision.** Reverting `2424759` would also remove unrelated, load-bearing work merged in the same squash (the validation framework, `dispatch/`) and would not affect the already-independently-running campaign; the containment findings above show the premature merge created a governance deviation without an accompanying scientific-safety gap. The implementation stays on `main`, explicitly marked as present-but-not-default (`CLAUDE.md` §5, corrected same day). No v2 default adoption, shipped-template change, or further v2 extension is authorized by this addendum — that remains gated on the user's own review of the campaign's eventual results, a decision this addendum does not make and does not bring closer to being made.

Related (DD-157 addendum, 2026-08-12): DD-151 (the experiment this authorization and its still-open review gate both belong to), the two read-only audits this addendum summarizes (not separately numbered).

**DD-157 addendum (2026-08-31) — `refcoord-scaling = com` is required, not optional. A parameter-level correction, explicitly not a protocol-level adoption decision.**

This addendum corrects the characterization of `refcoord-scaling` given in §8 above, which described it as *"Optional … PROPOSED; off by default"* and attributed its purpose to keeping center-of-mass motion from "fighting" the restraint. That line is struck through in place and retained for chronology; it is no longer the scientific characterization of this parameter.

**The corrected statement.** `refcoord-scaling = com` is **required** for the amended restrained, pressure-coupled equilibration stages — `density_relax` and `restraint_release_w1/w2/w3`. It is not an optional refinement, and its stated rationale was wrong: the operative mechanism is that under barostat coupling the box is rescaled while an unscaled restraint reference is not, so restrained atoms are progressively pulled away from a reference that no longer corresponds to the current box, producing a restraint-energy runaway. Center-of-mass motion is not the driver.

**Evidence 1 — a reproducible failure in its absence.** VAL-010 crashed reproducibly in the restrained-NPT `density_relax` stage with the setting absent (GROMACS default `no`). Adding `refcoord-scaling = com` to the four restrained, pressure-coupled stages resolved it, and VAL-010 was subsequently re-run fresh and complete under the corrected setting without recurrence.

**Evidence 2 — the first round of stability gates could not have tested this, and a `define` line is not proof of a restraint.** A read-only audit of every standalone stability-gate `.tpr` (`gmx dump -s` on the *compiled* file, not the loose `.mdp`/`.itp` inputs, which were stale) found **zero active restraint interactions** in all eight VAL-002 gate files, all eight VAL-004 gate files, and the single VAL-005 and VAL-013 gate files. In each case `define = -DPOSRES` was set, but the `posre.itp`/`posre_Ligand.itp` supplied carried a force constant of `0.0`, so `grompp` instantiated no restraint at all. Only VAL-010's own diagnostic was genuinely restrained (`nr = 8262`, `fcA = 4000`). Those gates therefore carried no evidence about a restrained, pressure-coupled stage, and the diagnostics below were run to replace them. The real 39-run campaign dataset is a separate and unaffected code path, independently confirmed still genuinely restrained (VAL-002's real `density_relax.tpr`: `nr = 2602`, `fcA = 4000`). The standing lesson: `define = -DPOSRES` alone must never be treated as evidence that restraints are active — verify `nr > 0` and the expected `fcA` on the compiled `.tpr`.

**Evidence 3 — controlled, single-variable diagnostics with verified-active restraints on all five corpus systems.** Each diagnostic started from that system's own real `thermalize` checkpoint, reconstructed `posre` files at `fcA = 4000` on the exact atom indices the real campaign used, and changed **only** `refcoord-scaling = com` (plus `nsteps` truncated to 75,000 = 150 ps), confirmed by `diff` against the real `density_relax.mdp` in every case. A verification gate was passed before every launch: `gmx dump -s` confirming a `Position Rest.` count exactly matching that system's own real campaign `density_relax.tpr` (VAL-002 `nr=2602`, VAL-004 `nr=2536`, VAL-005 `nr=4080`, VAL-013 `nr=5186`, VAL-010 `nr=8262`), `fcA = 4.00000000e+03`, and `refcoord-scaling = COM`. All completed cleanly with zero LINCS warnings.

| System | Unfixed mean (kJ/mol) | Unfixed SD | Fixed mean | Fixed RMSD | Effect |
|---|---|---|---|---|---|
| VAL-013 | 13,789 | 12,426 | 2,026 | 93.7 | mean ~6.8x lower, SD ~133x lower — dramatic |
| VAL-002 | 1,022 | 125 | 1,030 | 55.5 | mean unchanged, SD ~2.3x lower — modest |
| VAL-004 | 1,053 | 129 | 1,061 | 56.3 | mean unchanged, SD ~2.3x lower — modest |
| VAL-005 | 1,595 | 191 | 1,615 | 81.1 | mean unchanged, SD ~2.4x lower — modest |

**Reading the pattern without overclaiming it.** Every system shows reduced restraint-energy instability under `refcoord-scaling = com`, but not by one magnitude: VAL-002/004/005 show a mild, consistent ~2.3–2.4x tightening of the standard deviation on top of an already-low and already-flat mean, while VAL-013's mean itself drops by roughly an order of magnitude. This is consistent with — not proof of — two distinct effects: a small general smoothing present everywhere, plus a separate and much larger correction specific to whatever made VAL-013 erratic. Notably, VAL-013's box volume is essentially flat in both the unfixed and fixed traces, so the compression-only account of the mechanism is incomplete for that system. That is recorded as an open mechanistic question, not resolved by assumption. No mechanism is asserted beyond what these numbers show.

**Scope — what this addendum does not do.** This is a parameter-level correction only. It is **not** evidence that Protocol v2 should become the default, and it does not make, advance, or weaken that decision. DD-151's v1-vs-v2 adoption decision and its pre-registered decision rule are untouched; v2's adoption and default status remain a separate, unresolved question gated on the user's own review of the campaign results, exactly as the 2026-08-12 addendum above records. These are mechanism diagnostics on `density_relax` only — they are not DD-151 endpoint measurements and say nothing about ligand RMSD, contact occupancy, or any other DD-151 endpoint. Nothing here authorizes a shipped-template change, a CLI default, or any further extension of v2. `mdp_generator.py`, the `*.mdp.j2` templates, and all other protocol code remain unmodified by this addendum; no production stage was run and no DD-151 endpoint result was touched or reinterpreted.

Related (DD-157 addendum, 2026-08-31): DD-151 (whose adoption decision this deliberately does not touch), DD-111 (VAL-005's Zn²⁺ multi-moleculetype receptor, which required three reconstructed restraint files), and the §8 line this supersedes.

## DD-158 — [INVESTIGATION] `execution.resume` is stage-granular, and whether it should be finer is a provenance question before it is a code one

**Status: observation with measurement, no repair proposed and none implied.** This lands in frozen infrastructure (CLAUDE.md §5: execution/dispatch/scheduler changes need validation *evidence*, not argument), and the evidence below is the beginning of that case rather than enough of it. It is written down because the observation lived only in `WORK_IN_PROGRESS.md`, which is gitignored and whose own protocol is to delete a section when its work lands — the batch4 work has landed, so the note had to move here or be lost.

**What was observed.** The batch4d queue was relaunched on 2026-08-08 with `execution.resume: true` after an earlier interruption. For VAL-002's three-replica set, replicas 01 and 02 were correctly recognized as already complete and only their analysis re-ran (45 s and 42 s). Replica 03 had been interrupted mid-production with a clean `production.cpt` on disk at step 312000 of 500000. It restarted production from step 0 and recomputed the whole thing, about 2.5 hours of wall clock.

**The evidence, and the reading that nearly went wrong.** The relaunched `production.log` reports `init-step = 0` with `nsteps = 500000`, and contains no `Reading checkpoint file` line anywhere — `grep -c` returns 0. Together those say `-cpi production.cpt` was not passed to `mdrun`; the checkpoint was not consulted, not consulted-and-rejected.

The trap is one line up. The same log contains `continuation = true` at line 245, which reads exactly like a resume confirmation and is not one. It sits inside the mdp parameter dump and is the TPR's own flag marking production as continuing the nvt→npt→production chain — it is `true` on every production run this project has ever done, including ones that were never interrupted. Anyone auditing this by searching the log for the word "continuation" will conclude resume worked. The load-bearing signals are `init-step` and the presence or absence of `Reading checkpoint file`.

**Why nothing was stopped or patched mid-run.** The science is unaffected, and this is worth stating precisely rather than waving at. Replica 03 is *defined* as a full 500,000-step production from its own velocity seed (20260807+2). That is what it now is. The discarded 312,000 steps were generated from a byte-identical specification, so nothing that was recomputed differs from what it replaced. The cost is wall clock and nothing else, which is why interrupting a running queue to fix it would have been the more expensive mistake.

**The design question comes before any code, and it is not the obvious one.** The framing "resume is broken, pass `-cpi`" assumes finer-grained resume is wanted. It may not be. A production that ran 312,000 steps, stopped, and continued from a checkpoint is a *different provenance object* from one that ran 500,000 steps straight through: different numbers of integrator restarts, a different pattern of `.edr` and `.xtc` append boundaries, and — under the DD-156 result — no guarantee that the two are bit-comparable even in principle. `run_manifest.json` currently has no field that could record which of the two a given trajectory is. Adding `-cpi` without adding that field would make archived runs quietly heterogeneous in a way `protocol_identity.py` cannot see and the archive cannot declare, which is precisely the failure shape DD-153 split protocol *identity* from protocol *membership* to avoid.

So the ordering is: decide whether a checkpoint-resumed production is an acceptable archive member at all; if it is, decide how the manifest says so; only then decide whether `-cpi` gets passed. A defensible outcome of this investigation is that stage-granular resume is correct as it stands and the real defect is that it never says out loud that it is discarding a checkpoint — a log line at the point of discard would convert 2.5 silent hours into an informed choice, and needs none of the above to be settled.

**Deliberately not claimed here.** That the same behaviour affects the equilibration stages (untested — only production was observed), that it affects non-replica runs (untested), or that the ~2.5 h figure generalizes to any other system. One replica of one system on one machine is what was measured.

Related: DD-153 (identity vs membership — the split this would otherwise blur), DD-156 (why "just re-run it, it's the same input" is not a safe assumption in this project), DD-135 (`run_provenance.json`, and the precedent that an opt-in provenance artifact turned out to be load-bearing for resume correctness), DD-133 (the `auto|always|never` resume surface this observation is about), DD-150 (the Protocol v1 freeze whose archive membership rules make the provenance question sharp).

## DD-069 — Amendment (2026-08-10): a structured, out-of-process progress/ETA monitor

**Status: IMPLEMENTED.** This amends, and does not silently override, DD-069's decision (2) that "progress reporting is real stage-transitions-and-elapsed-time only, never a fabricated percentage bar." That rationale stands unchanged for `progress.py`/`StageProgress`, which still prints exactly what it printed before this amendment. What follows is additive: a second, independent mechanism answering a question DD-069 did not consider — progress *within* a single, hours-long stage.

**Why this isn't the thing DD-069 rejected.** DD-069's objection was to tail-parsing mdrun's free-text, per-version-varying prose (the same aversion recorded in `plip_runner.py`) to synthesize a number that isn't real. The mechanism here is different in kind, not just in care: every mdrun `.log` file (v1 and v2 alike) contains a periodic, fixed-format two-line numeric block —

```
           Step           Time
         172000      344.00000
```

— written every `nstenergy` steps. **Correction made during push-readiness review (2026-08-10):** this was initially written as "Dock2MD itself sets `nstenergy` for every stage" — checked against a real generated `.mdp` from the live campaign run and that overstates it. `mdp_generator.py`'s `_ENERGY_OUTPUT_BLOCK_TEMPLATE` (DD-138) is written **only when the scientist explicitly declares `energy_output_interval_ps`**; no shipped template or campaign config does, so every stage so far has inherited GROMACS's own default (`nstenergy = nstlog = 1000` steps, confirmed via `mdout.mdp`, GROMACS's own effective-parameter dump). The corrected claim: the cadence is a real, stable GROMACS default when Dock2MD doesn't override it, and becomes an explicit Dock2MD-controlled value on the same interval (`nstenergy = nstlog`) the moment a user does set `energy_output_interval_ps` — either way it is a known, predictable step count going in, never an unpredictable one discovered by parsing. The denominator (`nsteps`, `dt`) needs no parsing at all — both are in the `.mdp` Dock2MD itself wrote before the stage started. And the codebase already treats this same `.log` file's text as authoritative for a correctness-critical decision with real consequences (`SimulationEngine._check_em_convergence`, which gates whether a run proceeds to the next stage at all) — a live progress *display* is strictly lower-stakes than a gate the project already trusts this file for.

**Architecture: out-of-process and read-only, by requirement, not just preference.** `SimulationEngine._run_command` (`simulation_engine.py`) calls `subprocess.run(..., capture_output=True)`, which blocks until mdrun exits and buffers all output in memory — the calling process has no live view of a running stage's stdout, and this amendment does not change that. It doesn't need to: mdrun writes `{stage}.log` to disk continuously regardless of how its stdout is captured, so a wholly separate reader polling that file needs zero changes to `simulation_engine.py`, `execution_policy.py`, `mdp_generator.py`, any `*.mdp.j2` template, the v2 restraint/protocol code, or the DD-151 campaign driver/manifest. Confirmed directly: the new module was pointed at the live, actively-running `production_v2.log` of the DD-151 campaign's first restarted v2 run while `mdrun` held the file open, with no interaction with that process.

**What it reports, and what it refuses to report.** New module `src/dock2md/md_progress.py`:
- `parse_last_step_time(log_text)` — the *last* Step/Time block in the text (not the first — load-bearing for `-cpi`-continued logs, which append rather than overwrite, so an early block from before a checkpoint restart must not be read as current).
- `read_planned_stage_extent(mdp_text)` — `nsteps`, `dt` from the stage's own generated `.mdp`.
- `detect_active_stage(sim_dir, stage_order)` — the latest stage in `stage_order` (v1's `_STAGE_ORDER` or v2's `_STAGE_ORDER_V2`, both imported, not re-declared) whose `.log` exists and does not yet contain `"Finished mdrun on rank"` — the same real completion marker GROMACS itself writes, which (bonus, unplanned) also carries a real measured `Performance: ... ns/day` line for any stage that has already finished.
- `StageProgress` — for a time-based stage: `progress_fraction = current_time_ps / planned_time_ps`, rate in ns/day from two polls' `(time_ps, wall_clock)` deltas (or, if the stage already finished, GROMACS's own reported `Performance:` line — real, not estimated), and an ETA labeled with an explicit `confidence` (`"unknown"` with fewer than two same-stage samples, `"low"`/`"moderate"` beyond that — never a bare number with no confidence attached). For `minimize` (EM): reported as **step fraction of budget**, explicitly not a time fraction — DD-063C's convergence criterion means `nsteps` is a budget the stage may finish under, not a target duration, and labeling it as such was one of chatgpt's/the project owner's explicit requirements for this amendment.
- No number is fabricated when the required input is absent (dead process, log not yet written, stage already complete, or fewer than the required samples for a rate) — those states are reported as such, not filled in.

**No new persistent state.** Every call recomputes from files that already exist (`.mdp`, `.log`) plus a liveness check (`psutil`/`ps` on the recorded PID where available) — no progress database, no new provenance artifact, echoing DD-158's own caution against adding stateful surface before its underlying design question is settled.

**CLI surface:** `dock2md md progress <workspace>` (new subcommand under the existing `md` group, `cli.py`) — read-only, takes an already-running or already-completed workspace directory, prints one stage's status. Does not start, stop, resume, or otherwise touch any simulation.

**Explicitly not implemented (design C, rejected per the investigation's own recommendation):** no persistent run-state store, no campaign-wide dashboard, no change to `run_manifest.json`'s schema. Overall multi-stage ETA, where reported, sums the *current* stage's live estimate with the *measured* (not historical/hardcoded) durations of this same run's already-completed stages — never a project-wide historical average, since this session's own DD-151 campaign run already demonstrated materially different throughput between its equilibration and production stages.

**Verification:** confirmed against real, already-on-disk logs from the live DD-151 campaign run (completed-stage logs for `minimize`/`solvent_relax`/`thermalize`/`density_relax`/`restraint_release_w1`/`restraint_release_w2`, and the actively-writing `production_v2.log`) without interacting with the running `mdrun` process (PID unaffected, campaign queue log unaffected, `dd151_v1_v2_experiment_status.yaml` unaffected). Unit tests cover: last-vs-first Step/Time block selection (the `-cpi`-continuation case), EM step-budget vs. time-fraction framing, a log with no Step/Time block yet (fresh stage), a `.log` containing `"Finished mdrun on rank"` (completed stage, real `Performance:` line used instead of an estimate), and a dead-process case.

**Scope boundary, restated because it matters here specifically:** this amendment touches exactly `docs/DESIGN_DECISIONS.md`, `src/dock2md/md_progress.py` (new), `src/dock2md/cli.py` (new subcommand only), and its own new test file. It does not touch, and was verified not to touch, `simulation_engine.py`, `execution_policy.py`, `mdp_generator.py`, any `.mdp.j2` template, `validation/protocol_identity*.py`, the DD-151 manifest, or the DD-151 campaign driver — the currently-running 39-run campaign is unaffected by this change, by construction, not merely by intent.

Related: DD-069 (the original decision this amends), DD-158 (the sibling investigation this deliberately avoids repeating the "add persistent state before the design question is settled" mistake of), DD-151/DD-157 (the live campaign this was built to observe without disturbing).

---

## DD-159 — [AUTHORIZED — packaging architecture frozen; implementation not yet started] Three install profiles, and membership by execution path rather than by feature label

**The complaint this answers.** Every install of Dock2MD — `pip install dock2md` plus `environment.yml` — pulls in the full scientific stack regardless of what the user actually intends to do: PLIP and its Open Babel dependency, MDAnalysis, Meeko, and (via conda) ACPYPE, AmberTools, OpenFF, OpenMM, OpenMMForceFields, ParmEd, all unconditionally. A user who only wants to run docking and rank poses installs the entire MD ecosystem, including two alternative simulation backends, before they can run a single command. Small, unrelated tasks then fail on missing packages the user never knew they needed, or never intended to use. This is a packaging problem, not a code problem: every heavy import in the codebase (`plip`, `MDAnalysis`, `meeko`, `openpyxl`) is already function-local, never at module top level — confirmed directly by grep across `src/dock2md`, not assumed. The fix is entirely in `pyproject.toml`'s `dependencies`/`optional-dependencies` and in `environment.yml`; no source restructuring is in scope or needed.

**Three user-facing profiles, not the eight-to-ten a purely capability-granular design would produce.** `docking`, `md-gromacs`, `md-openmm`. This is a deliberate simplification of the finer-grained internal groupings a fully generic packaging model would suggest (per-engine extras, per-force-field extras) down to the three scientific sections the project's own user actually distinguishes between. Finer internal splits (e.g. `docking` further divided by which docking engine's Python-side support is needed) remain available to add later without violating this DD, as long as they nest inside one of the three user-facing profiles rather than replacing them.

**Membership follows the executed code path, not the conceptual label "docking" vs. "MD."** This is the one substantive correction the investigation produced, and the reason this DD does not simply codify the first draft. The naive assignment — PLIP and MDAnalysis are "MD analysis" packages, so they belong only to the MD profiles — is contradicted directly by `src/dock2md/run_engine.py`, the docking/ranking engine itself: it imports `plip_runner`/`fingerprint` (`run_engine.py:97,118`) to build per-candidate interaction fingerprints for reference-interaction-retention ranking, which `pyproject.toml`'s own package description names as a headline docking capability, not a fringe one. Excluding PLIP from `docking` would break that feature for every user who installs only the docking profile.

The second correction concerns OpenMM specifically. `md_run_orchestrator.py:593` calls `AnalysisEngine.run(...)` unconditionally after simulation for both `engine=gromacs` and `engine=openmm` — trajectory analysis is not a separate opt-in step, it is part of `md run` itself. `AnalysisEngine.run()` branches only on trajectory *preparation* (`prepare_trajectory` via a real `gmx trjconv` subprocess for GROMACS, vs. `prepare_openmm_trajectory` at `openmm_trajectory_preparation.py:118`, which imports `MDAnalysis` directly); both paths converge on the identical `PreparedTrajectory` contract and the same analyzer set. The capability restriction for OpenMM, `_GROMACS_ONLY_CAPABILITIES = {"thermodynamics", "sasa"}` (`analysis_engine.py:168-173`), excludes only the two capabilities that shell out directly to `gmx energy`/`gmx sasa` — not because of any Python-dependency gap. `interaction_persistence` (the PLIP-backed capability) is a default capability for both engines; the code's own comment states every other default capability is "pure MDAnalysis/PLIP, engine-agnostic once a real `PreparedTrajectory` exists." So `md-openmm` requires MDAnalysis and PLIP/Open Babel exactly as `md-gromacs` does.

A `openmm_backend.py` docstring (its DD-124-checkpoint comment, roughly lines 59-62) asserts the opposite — that `AnalysisEngine` integration for OpenMM "is NOT implemented" and that `md_run_orchestrator.py` "explicitly skips analysis for `engine=openmm`." That claim is stale: `analysis_engine.py` cites DD-124 directly as the change that wired OpenMM into the shared `AnalysisEngine` path, and the orchestrator code contradicts the docstring outright. This is recorded here as a documentation discrepancy found during the dependency audit, per this project's standing rule that another artifact's prior claim is a hypothesis to verify, not a fact — the stale comment itself is **not** authoritative and must not be used to justify a different dependency split. Fixing that comment is separate housekeeping, out of scope for this DD.

**Frozen membership table:**

| Dependency / capability | `docking` | `md-gromacs` | `md-openmm` |
|---|:---:|:---:|:---:|
| Dock2MD core, RDKit | ✅ | ✅ | ✅ |
| Meeko, OpenPyXL | ✅ | ❌ | ❌ |
| PLIP, Open Babel | ✅ (retention ranking, `run_engine.py`) | ✅ (`interaction_persistence`) | ✅ (`interaction_persistence`) |
| MDAnalysis | ❌ | ✅ | ✅ |
| GROMACS (external binary) | ❌ | ✅ required | ❌ |
| ACPYPE / AmberTools | ❌ | as selected | ❌ |
| CGenFF tooling | ❌ | as selected | ❌ |
| OpenMM, OpenMMForceFields, ParmEd, OpenFF | ❌ | ❌ | ✅ |

**Governing rules for implementation.**

1. **Shared membership is allowed and expected.** A dependency belongs to every profile whose actual execution path requires it; three appearances in `pyproject.toml`'s `optional-dependencies` for PLIP/Open Babel is not duplication to be engineered away, it is the dependency graph being represented honestly.
2. **External engines stay external.** GROMACS, Vina, GNINA, Smina, AutoDock4, rDock, and any future docking/simulation engine remain binaries the user installs and Dock2MD detects — never a pip/conda dependency Dock2MD installs on the user's behalf. This DD does not introduce or authorize any installer, downloader, or `dock2md doctor` command; it freezes the dependency *architecture* only.
3. **Core-minimality.** Installing one profile must not pull in a dependency that belongs exclusively to a different profile. `docking` must never require GROMACS/OpenMM/MDAnalysis; `md-gromacs` must never require OpenMM/OpenMMForceFields/ParmEd; `md-openmm` must never require GROMACS-only tooling.
4. **No source change.** Every heavy import remains function-local exactly as already written. This DD concerns `pyproject.toml`'s `dependencies`/`optional-dependencies` and `environment.yml` only — no `.py` file changes, no behavior change, no new CLI surface.
5. **Force-field sub-selection stays granular under `md-gromacs`.** ACPYPE/AmberTools, CGenFF tooling, and OpenFF remain independently selectable within the GROMACS profile (as `cgenff`/`admet`/`figure` already are today) rather than all becoming mandatory just because a user wants any GROMACS capability at all.

**What this DD does not decide.** Lockfiles, a `dock2md doctor` diagnostic command, containers, and an installer/planner (`dock2md setup`) were all raised during the investigation (originating from an external dependency-strategy report reviewed for this decision) and are explicitly out of scope here — none of them change dependency *membership*, which is the only thing this DD freezes. Any of them may become their own future DD.

**Verification performed before freezing.** All membership claims above were checked directly against source (`grep`/`Read` on `run_engine.py`, `md_run_orchestrator.py`, `analysis_engine.py`, `openmm_trajectory_preparation.py`, `openmm_backend.py`, `pyproject.toml`, `environment.yml`), not inferred from either external report. No `pyproject.toml`, `environment.yml`, or source file was modified as part of this investigation or this entry.

Related: none yet — this is the first packaging/dependency-architecture DD. Implementation (the actual `pyproject.toml`/`environment.yml` split) is tracked as follow-up work, not part of this entry.

---

## DD-159 — Amendment (2026-08-11): ACPYPE/AmberTools is not GROMACS-exclusive

**The error.** The frozen membership table marked `ACPYPE / AmberTools` as `❌` for `md-openmm`, on the assumption that GAFF2 parameterization was coupled to the GROMACS simulation backend. It is not.

**The evidence, found during implementation.** `md_run_orchestrator.py`'s `_build_backend()` (lines 129-135) selects the `ParameterizationBackend` — `ACPYPEBackend` (GAFF2), `OpenFFBackend`, or `CGenFFBackend` — purely from `config.force_field_family`. The function has no dependency on `config.engine` at all; the same orchestrator, the same selection logic, runs ahead of either simulation backend. `openmm_backend.py`'s own docstring corroborates this is exercised in practice, not merely theoretically possible: OpenMM complex-mode preparation handles "GAFF2/OpenFF ligands," and states the ligand "is parameterized twice on this path, once by `ACPYPEBackend`/`OpenFFBackend` for provenance, again here [`openmmforcefields.generators.SystemGenerator`] for the actual `System`." So selecting `force_field_family: GAFF2` with `engine: openmm` genuinely invokes ACPYPE/AmberTools — `md-openmm` cannot omit that dependency and still support GAFF2 ligands.

**What was checked to avoid overcorrecting.** CGenFF was also candidate for the same correction, and is not: the same `openmm_backend.py` docstring states CGenFF ligands "are refused outright" on the OpenMM complex-prep path ("their native format is CHARMM `.str`/`.mol2`, not `SystemGenerator`-consumable input"). That table cell (`CGenFF tooling: ❌` for `md-openmm`) was correct as frozen and is unchanged.

**The corrected principle.** The parameterization-ecosystem axis (GAFF2/OpenFF/CGenFF) is orthogonal to the simulation-engine axis (GROMACS/OpenMM), with exactly one coupling: CGenFF is refused outright on the OpenMM path. Everywhere else, "which force-field family" and "which simulation engine" are independent choices, and dependency membership must follow the parameterization choice, not assume it tracks the engine choice.

**Corrected table (supersedes the `ACPYPE / AmberTools` row of the original table only):**

| Dependency / capability | `docking` | `md-gromacs` | `md-openmm` |
|---|:---:|:---:|:---:|
| ACPYPE / AmberTools | ❌ | as selected (`force_field_family: GAFF2`) | as selected (`force_field_family: GAFF2`) |
| CGenFF tooling | ❌ | as selected (`force_field_family: CGenFF`; refused outright for `engine: openmm`) | ❌ (refused outright) |

All other rows of the original frozen table are unaffected and remain as written.

Related: DD-159 (the entry this amends).

---

## DD-159 — Amendment (2026-08-11): rule #3 governs Dock2MD's own dependency declarations, not the transitive closure

**The ambiguity.** Governing rule #3 ("Installing one profile must not pull in a dependency that belongs exclusively to a different profile") can be read as a promise about the complete install footprint — every package a `conda`/`pip` solve ultimately pulls in. Fresh, real conda solves of all three profile files (`environment-docking.yml`, `environment-md-gromacs.yml`, `environment-md-openmm.yml`, each built from a clean environment, not inferred) show that reading cannot be honored.

**The evidence.** `md-gromacs` and `md-openmm` both install `openmm`, `parmed`, and `openpyxl`, verified by tracing each to its actual declaring package in `conda-meta/*.json`, not assumed:

- `openmm` is declared as a dependency by `openff-toolkit`, `openff-interchange`, and `openff-units` themselves.
- `parmed` is declared as a dependency by both `acpype` and `ambertools` themselves.
- `openpyxl` is declared as a dependency by `pandas`, itself pulled in by the scientific stack.

None of these are Dock2MD declarations — grep confirms Dock2MD's own source imports `openmm`/`parmed` nowhere outside `openmm_backend.py`, and neither `pyproject.toml` nor any `environment-*.yml` file declares `openmm`/`parmed`/`openpyxl` for `md-gromacs`. They arrive solely because `md-gromacs` and `md-openmm` both require ACPYPE/AmberTools and OpenFF-Toolkit/OpenFF-Interchange (per this DD and its first amendment), and those upstream packages carry their own dependency graphs Dock2MD does not control. Removing them would mean dropping GAFF2 or OpenFF support from one MD profile — a scientific-capability decision, not a packaging one, and outside this DD's scope.

**The corrected rule.** Governing rule #3 is narrowed to what Dock2MD actually controls:

> Installing one profile must not cause Dock2MD to **declare or import** a dependency exclusive to a different profile. This governs `pyproject.toml`'s `optional-dependencies` membership and Dock2MD's own source-level imports — the boundary this DD's membership table describes. It does not, and cannot, guarantee that no package in one profile's transitive install footprint coincides with a package another profile also happens to require; upstream packages' own dependency graphs are outside Dock2MD's control once a shared scientific-capability package (ACPYPE/AmberTools, OpenFF-Toolkit/Interchange) is required by more than one profile.

**What this does not weaken.** Every isolation guarantee this DD actually makes at the Dock2MD-declaration level is unchanged and was reconfirmed by the same fresh solves:

- `meeko`/`openpyxl`(-as-declared)/PLIP's docking usage remain declared only where DD-159's table says — `meeko` is absent from both MD profiles' conda-meta as a *direct* Dock2MD declaration (its presence in an MD profile would be a real bug; none was found).
- `MDAnalysis` remains absent from `docking`'s dependency closure entirely (confirmed: no `MDAnalysis` in the `docking` env at all, not even transitively).
- `GROMACS` remains external and is not installed by any profile file (unchanged, unaffected by this amendment).
- `OpenMM` remains a `md-openmm`-only *Dock2MD-declared* capability — its incidental presence in `md-gromacs`'s install footprint is the transitive case this amendment documents, not a case of Dock2MD treating OpenMM as an `md-gromacs` capability. `openmm_backend.py` is still never imported, never invoked, and never reachable from any `md-gromacs`-selected code path.
- Shared dependencies (PLIP/Open Babel across all three; MDAnalysis across both MD profiles; ACPYPE/AmberTools and OpenFF across both MD profiles per the first amendment) remain shared exactly where DD-159's table says, for the reasons already recorded there.

**Verification.** Fresh `mamba env create` for all three profile files, each from a clean environment, each confirmed to solve with no conflicts; `dock2md --help` and each profile's required imports (`meeko`/`plip`/`openpyxl` for `docking`; `MDAnalysis`/`plip`/`openff.toolkit`/`openff.interchange` for `md-gromacs`; `MDAnalysis`/`plip`/`openmm`/`openmmforcefields`/`parmed`/`openff.toolkit` for `md-openmm`) confirmed working in each; cross-profile absence confirmed for `meeko`/`openpyxl`(direct-declaration sense) from both MD profiles and `MDAnalysis` from `docking`. No `pyproject.toml`, `environment-*.yml`, or source file was modified as part of this amendment.

Related: DD-159 (the entry this amends), DD-159's 2026-08-11 ACPYPE/AmberTools amendment (the reason `md-gromacs` and `md-openmm` share the packages whose transitive closures this amendment documents).

---

## DD-159 — Housekeeping amendment (2026-09-09): stale dependency and OpenMM-analysis claims corrected

Two comments that the original dependency audit itself identified as
time-sensitive had outlived the changes they anticipated. This amendment
records their correction; no dependency membership or execution-path
behavior changes here.

1. DD-214 has landed, and `redocking_validation.py` now reaches
   symmetry-corrected RMSD through `symmetry_rmsd.py`. `spyrmsd` is
   therefore declared in both the `validation` and `docking` extras under
   this DD's execution-path rule. The `pyproject.toml` explanation and
   `_require_spyrmsd` docstring now describe that current state, and the
   missing-dependency guidance points docking users to
   `pip install "dock2md[docking]"` rather than the now-wrong
   validation-only suggestion.
2. The stale `openmm_backend.py` statements that `AnalysisEngine`
   integration was absent and the orchestrator skipped OpenMM analysis
   contradicted the current implementation. DD-124's
   `prepare_openmm_trajectory` produces the shared `PreparedTrajectory`
   contract from `system.pdb` and `production.dcd`; the orchestrator calls
   `AnalysisEngine` for both engines; and OpenMM refuses only the two
   capabilities that still invoke GROMACS subprocesses
   (`thermodynamics`, `sasa`). No `trjconv` analog is needed because
   OpenMM's periodic `DCDReporter` wraps by molecule center at write time,
   verified against real retained trajectories. The remaining MDAnalysis
   "missing resid information" warning was verified as solvent numbering
   overflow; protein and ligand residue identities used by the analyzers
   remain correct and unique.

Verification was a source trace across `pyproject.toml`,
`symmetry_rmsd.py`, `md_run_orchestrator.py`, `analysis_engine.py`,
`openmm_trajectory_preparation.py`, and `openmm_backend.py`; tests do not
pin any corrected prose. The edits reconcile documentation and install
guidance with already-shipped behavior only.

---

## DD-160 — [IMPLEMENTED] `--filter-config`: property/ADMET filtering split into an optional second YAML

**The complaint this answers.** `workflow_advanced.yaml`'s `property_filter`/`admet_filter` sections (8 RDKit physicochemical descriptors, 11 ADMET-AI endpoints) occupied a large block of "STEP 2 of 5" ahead of the docking/ranking configuration those steps actually exist to run, making the master workflow file harder to navigate for users who use filtering heavily. This is a configuration-*location* change only — no new filtering capability, no renamed leaf keys, no changed thresholds.

**Investigation before design.** A source trace (not assumption) established that the semantics this refactor was asked to provide already existed almost verbatim in `workflow_config.py`: `property_filter.enabled` and `admet_filter.enabled` already gate their sections; individual descriptor/endpoint keys were already independently omittable with documented safe no-op absence (`ligand_preparer.py` — an empty/missing threshold dict is a no-op by design); unknown keys were already hard-rejected via `_reject_unknown`. Filtering was confirmed to run pre-docking only (before `docking`/`score_gate`/`ranking`), never touching ranking-score computation. `admet_filter`'s only dependency is the `dock2md[admet]` pip extra, lazily imported at call time, confirmed orthogonal to DD-159's three conda profiles. This meant the refactor was genuinely low-risk: relocate two sections into a second file, reusing the parser's existing validation unchanged.

**Design.** A new optional template, `templates/filtering.yaml`, with two top-level sections — `physicochemical` (renamed from `property_filter` only at this file's boundary) and `admet` (renamed from `admet_filter`). Both keep the existing `enabled` vocabulary (not renamed to `enable`) and ADMET stays a single flat 11-endpoint section — no `toxicity`/`druglikeness`/`structural_alerts` subsections were introduced, since only hERG/AMES/DILI of the 11 ADMET-AI endpoints are toxicity-specific and Dock2MD has no independently implemented toxicity/structural-alert engine; inventing that hierarchy now would imply a capability that does not exist. `--filter-config PATH` was added to the `run` and `dock` subcommands only (`workflow_config.py`'s two `load_workflow_config` call sites) — `rank` consumes only post-docking artifacts via `load_rank_config` and never reads these sections, so it was deliberately not given the flag.

**Merge, not new validation.** `_merge_filter_config()` (`workflow_config.py`) loads the second YAML, validates its top-level keys against `_FILTER_CONFIG_TOP_LEVEL_KEYS = {meta, physicochemical, admet}`, and folds `physicochemical`/`admet` into the main document under their existing `property_filter`/`admet_filter` names *before* any of the existing property_filter/admet_filter validation runs — so everything downstream (RunConfig construction, RunEngine's pre-docking filtering pass, resume fingerprinting) is unmodified and cannot distinguish a split config from an inline one.

**Explicit-only, no auto-discovery, no silent merge.** `--filter-config` is never inferred from a conventional filename in the working directory — an unrelated `filtering.yaml` left in a run directory must never be silently picked up. If a section is defined in *both* `--config`'s workflow YAML and `--filter-config` (including the legacy `admet_prediction` spelling), that is a hard `WorkflowConfigError`, never a merge — silent merging would create provenance ambiguity about which file actually governed a run. Omitting `--filter-config` entirely is fully backward compatible: `property_filter`/`admet_filter` written inline in the workflow YAML keep working exactly as before.

**Behavioral equivalence, proven not asserted.** `tests/unit/test_filter_config.py::TestBehavioralEquivalence` builds the same filtering configuration two ways — inline in one file, split across `--config`/`--filter-config` — and asserts the resolved `RunConfig.property_filter`, `admet_prediction_enabled`, `admet_endpoint_thresholds`, and `WorkflowConfig.effective_configuration` are identical between the two. Since RunEngine's docking/ranking/interaction-fingerprinting pipeline reads only those already-resolved values, this is sufficient to establish that the split changes no scientific result — deliberately stronger than testing that both files merely parse.

**Explicitly not part of this DD.** No ChEMBL/activity-data feature (a hypothetical future `chembl.yaml` is a separate, later capability, not scoped here). No new filtering science, no toxicity/druglikeness/structural-alert engine. No change to `rank`, `interactions`, MD, or any frozen infrastructure.

**Files touched:** `src/dock2md/workflow_config.py` (`_merge_filter_config`, `_load_filter_config_document`, `load_workflow_config(filter_config=...)`), `src/dock2md/cli.py` (`--filter-config` on `run`/`dock`, mutual dispatch guards requiring `--config`), `src/dock2md/templates/filtering.yaml` (new), `src/dock2md/templates/workflow_advanced.yaml` (STEP 2 shrunk to a pointer, `property_filter`/`admet_filter` sections removed from the shipped example — still valid inline per backward compatibility, just no longer the shipped default), `tests/unit/test_filter_config.py` (new).

**Verification performed.** `tests/unit/test_filter_config.py` (13 new tests: behavioral equivalence, no-filter-config legacy path, mutual exclusion in both directions, missing/invalid/unknown-key filter-config file handling) plus the full pre-existing `property_filter`/`admet_filter`/workflow-config/CLI-consistency/resume/project-init/template-off-block suites, all re-run against this change: 447 passed, 2 pre-existing environment failures (`mk_prepare_ligand.py` missing from `PATH`) reproduced identically against the unmodified codebase, confirming they are unrelated to this change.

Related: DD-055/DD-055A (property_filter architecture), DD-056/DD-056A–F (ADMET architecture), DD-127 (one configuration vocabulary — governs metric naming across template tiers, not file count; does not constrain this split), DD-159 (dependency profiles — confirmed orthogonal, untouched by this DD).

## DD-161 — [IMPLEMENTED] ChEMBL active-compound acquisition/curation (`dock2md chembl retrieve`/`resolve-target`)

**Why this belongs in Dock2MD.** DD-160's own "explicitly not part of this DD" note names a future `chembl.yaml` as the next capability outside its scope — this DD is that capability. Dock2MD has RDKit-based ligand standardization/3D-embedding/deduplication (`ligand_preparer.py`), a docking-ready SDF writer, and a chemical-property/ADMET filtering stage (`filtering.yaml`, DD-160), but no way to acquire a scientifically curated, evidence-preserving compound library FROM a real bioactivity database in the first place — every existing entry point assumes the user already has a SMILES/SDF library. ChEMBL is the natural first source: a public, well-documented bioactivity database with a stable REST API and an open standardized-activity data model. This closes the acquisition gap ahead of filtering/docking/MD, and separately produces an ML-ready curated dataset (the metadata CSV) as a first-class output, not an afterthought.

**Investigation before design (source-traced, not assumed).** `cli.py` uses one `argparse` subparser per command with an established nested-group pattern (`md run|init|progress`) — `chembl retrieve|resolve-target` reuses it exactly. `ligand_preparer.py` already has the entire chemistry pipeline this feature needs: `LigandCandidate`/`PreparedLigand` dataclasses, `LigandPreparer.prepare()` (RDKit sanitization + ETKDG 3D embedding), `validate_duplicate_integrity` (DD-045's real dedup logic), and `write_batch_sdf` — none of it reimplemented here. `workflow_config.py`'s hand-rolled validation idiom (`_require_mapping`/`_reject_unknown`/strict-typed leaf helpers, no schema-validation dependency) is the house convention `chembl_config.py` mirrors for `chembl.yaml`. `run_manifest.py`'s `capture_..._provenance() → frozen dataclass → _drop_none/asdict → JSON` idiom is mirrored by `chembl_provenance.py`, with `chembl_curation.ChemblFunnelCounts` as this feature's own distinct funnel shape (never merged into `FunnelCounts`, which encodes the docking/PLIP identity lifecycle, not activity curation). Critically, `pubchem_client.py` was found to already be a complete, working template for exactly this feature's network layer: a stdlib-`urllib`-only client with bounded exponential-backoff retry on transient failures (429/500/502/503/504, `URLError`) and immediate raise on permanent ones (400/404) — `chembl_client.py`'s `_get` is a direct application of that same discipline. No `requests`/`httpx`/any HTTP library exists anywhere in `src/dock2md` before this change, and none was needed here either.

**ChEMBL API findings that shaped the design.** Base URL `https://www.ebi.ac.uk/chembl/api/data/`; pagination via `limit`/`offset` with a `page_meta.next` absolute-path URL (followed via `urllib.parse.urljoin`, never hand-computed offsets); no documented hard page-size maximum or numeric rate limit exists, so this client self-throttles (bounded page size, sequential single-threaded requests, bounded retry) as defensive engineering, not because ChEMBL mandates a number. `/status.json` gives a live `chembl_db_version`/`chembl_release_date` — the actual provenance anchor, since the REST API has no way to pin a query to a past release (`chembl.yaml`'s `source:` section is deliberately informational-only; the real version is captured at retrieval time). Target lookup by UniProt accession (`target_components__accession=`) can return multiple candidates (a single protein, a complex it participates in, a family) — confirming ambiguity is a real, not hypothetical, risk, which is exactly why `resolve-target` exists as a separate, read-only, non-feeding command. pChEMBL has an exact official rule (ChEMBL FAQ): `pchembl_value = -log10(molar value)`, computed by ChEMBL only for `standard_type ∈ {IC50, XC50, EC50, AC50, Ki, Kd, Potency, ED50}` with `standard_relation == "="` and `standard_units == "nM"` — used verbatim here, never recomputed; this is why a qualifying record can legitimately carry `pchembl_value = null`. The `/activity` endpoint's own schema does NOT carry structure fields (`canonical_smiles` lives on `/molecule`), so `chembl_curation.curate_activities` takes a separately-fetched `molecule_structures` mapping rather than assuming activity records are self-contained. The official `chembl_webresource_client` Python package was evaluated and rejected: it requires `requests`/`requests-cache`/`easydict` as mandatory dependencies and defaults to a local SQLite response cache that can silently serve stale data across runs unless explicitly disabled — a reproducibility risk, not merely a dependency-count objection.

**Activity/eligibility semantics (the scientific core).** Eligibility is evaluated PER ACTIVITY RECORD, never per molecule (`chembl_curation.evaluate_activity_record`): `standard_type` must be in the configured set; `standard_relation` must be in the configured allowed set (relations are never treated as interchangeable — a record's own reported relation is the comparison applied against the threshold, so `IC50 <= 1500 nM` correctly fails a `<=1000 nM` threshold, and `IC50 > 10000 nM` is rejected at the relation-membership check, never reaching the threshold comparison at all; one deliberate exception: `"="` compares with `<=`, not literal equality — an exact measurement of 800 nM correctly satisfies a 1000 nM threshold, since comparing an exact value for equality against an arbitrary cutoff would make the threshold meaningless for "=" evidence, which is the majority of real ChEMBL records); unit normalization covers only ChEMBL's documented molar-concentration units (`pM`/`nM`/`uM`/`mM`/`M` → canonical `nM`) — a mass/volume unit (e.g. `ug.mL-1`, which needs a molecular weight to convert) is rejected with an explicit `unsupported_unit:<unit>` reason, never silently dropped or converted; a configured `pchembl.minimum` rejects a record with `pchembl_value = null` as `missing_pchembl`, distinct from `pchembl_below_minimum` — missing is never treated as zero. A molecule is RETAINED iff it has at least one qualifying activity record; every qualifying record for a retained molecule is preserved as its own row in the metadata CSV — **no aggregation (median/mean/best-of) is computed in v1**, per explicit user direction during design review: assay contexts differ too much for a reconciliation rule to be scientifically defensible without its own separate, reviewed design. `assay.organism`/`assay.target_type`, when configured, are checked ONCE against the single explicit target itself (`validate_target_identity`, run before any activity retrieval) — not per-activity-record, since one `chembl.yaml` run queries exactly one target and its organism/type are invariant across every activity for it; a mismatch refuses the whole run rather than silently retrieving data for the wrong target.

**Target resolution stays deliberately narrow.** `chembl.yaml` accepts only an explicit `target.chembl_id` — no name/UniProt auto-resolution feeds a retrieval run directly. `dock2md chembl resolve-target --uniprot <accession>` is a separate, strictly informational command: it prints every candidate target's `target_chembl_id`/`pref_name`/`target_type`/`organism` and NEVER selects one automatically, exactly the design-review requirement (an automatic UniProt→single-target selection risks silently retrieving the wrong target's activity data entirely). The user copies the exact ID they intend into their own `chembl.yaml`.

**Server-side pre-filtering (network politeness, not a semantics change).** `iter_activities` accepts optional `standard_types`/`standard_relations`/`pchembl_minimum`, applied as ChEMBL query parameters (`standard_type__in`, `standard_relation__in`, `pchembl_value__gte`) when the config's own corresponding fields are set. This is provably lossless: it is the IDENTICAL predicate `evaluate_activity_record` re-checks client-side, so it can only reduce transferred records, never silently admit or exclude anything the unfiltered client-side pass wouldn't have decided identically — confirmed by a live query (CHEMBL220/AChE, `standard_type=Ki, standard_relation="=", pchembl_value>=9.0`): 1,970 raw Ki records for that target without pre-filtering, 49 with it, identical scientific result. Passing none of the three (the default, unfiltered path) reproduces exactly the old behavior.

**Dependency decision: none.** `chembl_client.py` is stdlib `urllib.request`/`urllib.parse`/`json` only, following `pubchem_client.py`'s exact precedent. No `pyproject.toml` change, no new DD-159 profile membership — this feature adds zero mandatory or optional dependencies to Dock2MD.

**Separation from `filtering.yaml`/`workflow_advanced.yaml` (deliberate, three-file architecture).** `chembl.yaml` governs DATA ACQUISITION / BIOACTIVITY CURATION — which ChEMBL compounds and activity evidence enter a dataset at all, decided entirely before any chemical-property/ADMET filtering or docking/ranking ever runs. `filtering.yaml` (DD-160) governs chemical-property/ADMET filtering of a compound library that already exists. `workflow_advanced.yaml` governs docking/ranking. No filtering logic is duplicated: the ChEMBL curator's output SDF round-trips through the existing, unmodified `load_sdf_ligand_library`, so a curated library flows into `dock2md run --config workflow.yaml --filter-config filtering.yaml` with zero special-casing.

**Structure handling.** Deliberately reuses `ligand_preparer.py` end to end rather than a second chemistry implementation: each retained molecule's ChEMBL canonical SMILES becomes one `LigandCandidate`, run through the unmodified `validate_duplicate_integrity` (a duplicate STRUCTURE under two different ChEMBL molecule IDs is flagged, never merged — two ChEMBL entries collapsing to the same parent structure is real, useful provenance) and `LigandPreparer.prepare()` (RDKit sanitization + ETKDGv3 3D embedding). A molecule whose 3D preparation fails is dropped from the SDF but — when `structure.require_structure: false` — still retained as a metadata-only row; a molecule with no ChEMBL structure at all is either excluded outright (`require_structure: true`) or kept metadata-only (`false`), an explicit config choice, never an implicit default (`chembl.yaml` requires this key).

**Output and reproducibility.** Three artifacts per `retrieve` run, under `output.directory`: `<target>_chembl.sdf` (one 3D entry per retained molecule with a usable structure), `<target>_chembl_metadata.csv` (one row per QUALIFYING ACTIVITY, deterministically ordered by `molecule_chembl_id` then `activity_id` — re-running the same query against the same ChEMBL release is byte-identical), and `<target>_chembl_provenance.json` (`chembl_provenance.ChemblRetrievalProvenance`: the resolved query, live `chembl_db_version`/`chembl_release_date`, retrieval timestamp, and the full funnel — activities retrieved/qualifying, per-reason rejection counts, molecules considered/retained/rejected-by-reason). Nothing here relies on an undocumented ChEMBL API default: every filter this feature applies is an explicit, user-stated `chembl.yaml` field.

**Network/offline behavior.** `chembl` is the only Dock2MD command group requiring network access; every other command (build/dock/run/md/rank/...) is completely unaffected and needs none. `ChemblError` (a `Dock2MDError` subclass, `exceptions.py`) covers permanent failures and exhausted-retry transient ones; `ChemblConfigError` (a plain `Exception`, mirroring `WorkflowConfigError`'s own convention) covers `chembl.yaml` parse/validation failures, caught locally in `cli.py` via `self.parser.error(...)`.

**Testing.** `tests/unit/test_chembl_config.py` (15 tests: schema validation, unknown-key rejection, missing-required-field rejection, relation-symbol validation, non-enum `target_type` pass-through). `tests/unit/test_chembl_curation.py` (24 tests: unit normalization table, per-activity eligibility including the "never treats relations as equivalent" case and the "missing pChEMBL ≠ zero" case, target-identity confirmation, multi-activity-per-molecule evidence preservation, `require_structure` true/false behavior, duplicate-structure flagging, deterministic CSV output). `tests/unit/test_chembl_client.py` (11 tests: retry/backoff vs. immediate-raise, `page_meta.next` pagination, the `max_records` refusal, batched molecule-structure lookup, the optional server-side pre-filter's URL construction and its default no-op). `tests/unit/test_chembl_provenance.py` (2 tests: full field capture, JSON round-trip with `_drop_none`). `tests/unit/test_chembl_cli.py` (4 tests: `resolve-target` never auto-selects and prints every candidate, end-to-end mocked `retrieve` producing all three output files with every qualifying activity preserved, target-identity-mismatch refusal). `tests/integration/test_chembl_live.py` (3 tests, `@pytest.mark.network`, excluded from the default suite by a new `pytest_collection_modifyitems` hook in `tests/conftest.py` requiring an explicit `--run-network` flag — `pytest -m "not slow"` alone does NOT run these): live `/status`, live target-identity confirmation against CHEMBL220's known facts, and a deliberately bounded (`page_size=5`, `itertools.islice(..., 5)`) real activity pull plus structure lookup — run and passing against the real ChEMBL service during this implementation.

**Scope explicitly excluded (per user direction, one-week ceiling).** No activity aggregation/statistical reconciliation (median/mean/best-of across multiple measurements) — an explicit, reviewed eligibility rule only, with all qualifying evidence preserved. No local ChEMBL database or bulk-download ingestion. No ML training. No literature mining, target prediction, or GUI. No elaborate assay-quality scoring — `assay.organism`/`assay.target_type` are passed through as direct filter values, never turned into an invented confidence score. `target_type` is not validated against a closed enum (no single official ChEMBL page enumerates one).

**Files touched:** `src/dock2md/chembl_client.py`, `src/dock2md/chembl_config.py`, `src/dock2md/chembl_curation.py`, `src/dock2md/chembl_provenance.py` (all new), `src/dock2md/exceptions.py` (`ChemblError`), `src/dock2md/cli.py` (`chembl retrieve`/`resolve-target` subcommands), `src/dock2md/templates/chembl.yaml` (new), `tests/conftest.py` (`--run-network` option + `network`-marker skip hook), `pyproject.toml` (`network` marker registered), `tests/unit/test_chembl_config.py`, `tests/unit/test_chembl_curation.py`, `tests/unit/test_chembl_client.py`, `tests/unit/test_chembl_provenance.py`, `tests/unit/test_chembl_cli.py`, `tests/integration/test_chembl_live.py` (all new).

**Verification performed.** 57 new offline tests (config/curation/client/provenance/CLI, all mocked, zero network access) plus 3 live-network tests (`--run-network`, run and passing against the real ChEMBL API: `/status`, CHEMBL220 target-identity confirmation, a deliberately bounded 5-record activity+structure pull). Full pre-existing suite (`pytest -m "not slow"`): 2,974 passed, 30 failed, 31 skipped, 103 deselected — every failure independently confirmed pre-existing and unrelated to this change (`mk_prepare_ligand.py`/Meeko missing from this environment's `PATH`, the already-documented VAL-014 apo-driver gap, a corpus jsonschema mismatch, a hardcoded-checkout-path assumption in two ligand/redocking tests) — none reference any ChEMBL file, and a targeted `-k "cli"` run (146 tests) confirms zero interference with existing CLI dispatch/argparse wiring.

**Real bounded demonstration retrieval (this session, live ChEMBL, not mocked):** target CHEMBL220 (Acetylcholinesterase, confirmed Homo sapiens/SINGLE PROTEIN), `activity.types: [Ki]`, `relation.allowed: ["="]`, `threshold: 1 nM`, `pchembl.minimum: 9.0` (server-side pre-filtered from ChEMBL's raw 1,970 Ki records for this target down to 49 transferred, per the pre-filtering optimization above). Result: 49 activities retrieved, 48 qualifying (1 rejected as `threshold_not_satisfied`), 40 molecules considered and retained, 35 with a real prepared 3D SDF entry (5 rejected as `structure_preparation_failed` — genuine multi-fragment salts, correctly refused by DD-045's existing policy rather than silently split — and correctly still present as metadata-only rows, per `require_structure`'s per-molecule contract). The metadata CSV independently confirms multi-activity evidence preservation in real data: e.g. `CHEMBL208599` carries 3 distinct Ki measurements (0.026/0.026/0.67 nM, 3 different `assay_chembl_id`s) as 3 separate rows, never collapsed. This same demonstration surfaced and fixed a real bug ahead of merge: the initial `"="` → `operator.eq` mapping made an exact measurement's threshold check compare for literal equality against the configured threshold value instead of `<=`, which would have made `threshold` nearly meaningless for `"="` evidence (the majority of real ChEMBL records) — fixed to `"="` → `operator.le`, with a new regression test (`test_exact_relation_compares_le_against_threshold_not_equality`) and a documented rationale in `chembl_curation.py`.

Related: DD-160 (`filtering.yaml` — the sibling file this DD is deliberately separate from; DD-160's own text named this exact future capability), DD-159 (dependency profiles — confirmed untouched; zero new dependencies), DD-045 (`validate_duplicate_integrity`, reused unmodified), DD-126 (batched ligand preparation — same `LigandPreparer`/`write_batch_sdf` machinery reused here), DD-098/DD-131/DD-132 (provenance/manifest conventions this DD's `chembl_provenance.py` mirrors).

## DD-161 — Amendment (pre-merge PR review): relation semantics, target-vs-assay organism, and funnel double-counting

A pre-merge review of PR #6 found three real defects in the implementation above, none requiring a design change to the architecture, DD number, or scope — all fixed in the same PR before merge.

**1. `">"`/`">="` could classify a weak record as qualifying.** `activity.threshold` is an upper-bound potency cutoff, but the original `_RELATION_OPERATORS` mapping let `">"`/`">="` reach the threshold comparison literally, applied against the record's own reported value. If a user placed `">"` in `activity.relation.allowed`, a record reported as `"IC50 > 10000 nM"` against a `1000 nM` threshold evaluated `10000 > 1000 = True` — qualifying, backwards for an "active ≤ threshold" dataset, and the same `threshold` field could silently mean opposite things depending on which relations were also allowed. Fixed by restricting `chembl_config.SUPPORTED_RELATIONS` to `{"<", "<=", "="}` only — `">"`/`">="` are now rejected outright at `chembl.yaml` load time with an explanatory error, never merely left unreachable by convention. A lower-bound/negative-control threshold model remains a genuinely separate scientific concept, out of scope here, not an alternate reading of this field.

**2. `assay.organism`/`assay.target_type` validated the wrong ChEMBL field.** ChEMBL distinguishes `TARGET_ORGANISM` from `ASSAY_ORGANISM` as genuinely different fields (a recombinant human protein expressed in non-human cells can have target organism = Homo sapiens, assay organism = Mus musculus) — confirmed against ChEMBL's own data-deposition-guide field documentation. The implementation exposed these as `assay.organism`/`assay.target_type` in `chembl.yaml` while validating them against the fetched TARGET record (`validate_target_identity`), a real naming/semantics mismatch, not cosmetic. DD-161 v1 does not implement per-activity assay-level organism/type filtering at all — the only thing ever checked is the single explicit target's own identity, once, before any retrieval. Fixed by moving `organism`/`target_type` into the `target:` block (`target.organism`, `target.target_type`), removing the `assay:` top-level section entirely, and renaming `ChemblConfig.assay_organism`/`assay_target_type` → `target_organism`/`target_type`. No `assay:` section exists in the schema as of this amendment.

**3. Funnel double-counting: a molecule could be simultaneously "retained" and "rejected".** `curate_activities` could increment `molecules_rejected_by_reason["structure_preparation_failed"]` for a molecule whose activity evidence was ALSO counted in `molecules_retained` — an internally contradictory funnel, and ambiguous given `structure.require_structure: true`'s stated contract. Fixed by splitting the funnel into disjoint concepts: `molecules_excluded_by_reason` (a considered molecule absent from the dataset in ANY form — currently only `"no_structure"` under `require_structure: true`) vs. `molecules_missing_sdf_by_reason` (a RETAINED molecule, present in the metadata CSV, with no SDF entry — `"no_structure_metadata_only"` when `require_structure: false` and no structure was ever attempted, or `"structure_preparation_failed"` when RDKit sanitization/3D embedding genuinely failed, e.g. a rejected salt), plus an explicit `molecules_with_sdf` count. `molecules_considered == molecules_retained + sum(molecules_excluded_by_reason.values())` and `molecules_with_sdf == molecules_retained - sum(molecules_missing_sdf_by_reason.values())` now both hold by construction, and are exercised by `test_funnel_never_double_counts_a_molecule_as_retained_and_excluded`.

**Verification.** All three fixes re-verified against real, live ChEMBL (CHEMBL220, same query as the original demonstration): identical 49/48/40/35 counts, now reported with `molecules_excluded_by_reason: {}` and `molecules_missing_sdf_by_reason: {"structure_preparation_failed": 5}` — no contradiction. 5 new/updated regression tests added (`test_lower_bound_relation_rejected_with_explanation` ×2, `test_target_organism_and_type_are_target_fields_not_assay`, `test_target_identity_organism_is_target_field_not_assay`, `test_exact_relation_compares_le_against_threshold_not_equality`, `test_funnel_never_double_counts_a_molecule_as_retained_and_excluded`). Full suite re-run: same 30 pre-existing/unrelated failures, zero ChEMBL regressions (2,982 passed vs. 2,974 before this amendment, reflecting the added tests).

A fourth, non-blocking review point (`LigandCandidate.id_source="user_supplied"` for a ChEMBL-originated identifier) was resolved by documentation only — see the comment at its construction site in `chembl_curation.py` — since extending the shared `id_source` vocabulary would touch every existing `ligand_preparer.py` caller for a cosmetic distinction with no behavioral effect.

**Merged 2026-08-11, PR #6, merge commit `0ab05abdd487e8264eda69455b5c03fbfee227ff`.** DD-161's scope is FROZEN as documented above and in the original entry — no further capability is added to `chembl.yaml`/`chembl retrieve`/`resolve-target` without a new, separately-reviewed DD.

**Deferred (future work only — not scheduled, not authorized, no implementation started):**
- Assay-type filtering (ChEMBL's `assay_type` B/F/A/T/P/U — distinct from `activity.standard_type`)
- Surfacing ChEMBL's own `data_validity_comment`/`potential_duplicate` activity-record fields as additive metadata columns
- Target-name resolution in `resolve-target` (alongside the existing UniProt-accession lookup)
- An explicitly-labeled, clearly-distinguished-from-ChEMBL's-own-`pchembl_value` derived-potency column for records ChEMBL's own pChEMBL rule doesn't cover
- Molecular fingerprints (Morgan/ECFP)
- Chemical-diversity/Tanimoto-similarity analysis
- Dataset visualization (potency/property distributions, outlier plots) — a hypothetical future `chembl analyze`, never `retrieve`

## DD-162 — [IMPLEMENTED] `chembl.yaml` data-quality and assay-type/confidence filters

**Why this belongs here, and why it wasn't part of DD-161.** After DD-161 merged, a capability audit (source-traced against the actual `chembl_client.py`/`chembl_curation.py`, not assumed) found that ChEMBL's `/activity` resource is denormalized: every activity record `iter_activities` already retrieves carries `data_validity_comment`, `potential_duplicate`, `standard_flag`, and `assay_type` fields, all of which DD-161's `evaluate_activity_record` read past without consulting. Two items on DD-161's own "deferred future work" list — assay-type filtering and surfacing `data_validity_comment`/`potential_duplicate` — turned out to require zero new ChEMBL fetches, just consulting data already in memory. `confidence_score` is the one exception: it lives on ChEMBL's `/assay` resource, not `/activity`, so exposing it needed one new batched fetch, symmetric with `fetch_molecules`. This DD promotes exactly those items — and only those — from DD-161's deferred list to implemented, per user direction after reviewing the audit; DD-161 itself is unmodified and stays frozen as documented.

**Design constraint (user-set, non-negotiable for this DD): additive only.** No key DD-161 shipped (`structure.require_structure`, `output.format`, `target.organism`/`target.target_type`, etc.) is renamed or restructured. Both new blocks — `activity.quality` and the top-level `assay:` section — are entirely optional; omitting either reproduces DD-161's exact original behavior byte-for-byte, including zero extra network calls. This was verified directly: `test_quality_and_assay_omitted_reproduce_dd161_defaults` and `test_retrieve_never_fetches_assays_when_confidence_filter_unset` (the latter monkeypatches `ChemblClient.fetch_assays` to raise `AssertionError` if called at all, then runs a full `chembl retrieve` with no `assay:` section and asserts success).

**`activity.quality` (all three sub-keys optional, default `false`/off):**
- `exclude_invalid` — rejects a record whose `data_validity_comment` is non-null (reason `invalid_data_quality`). ChEMBL populates this field with values like "Outside typical range" or "Potential transcription error" for records it has flagged as questionable; a null value means ChEMBL raised no concern.
- `exclude_potential_duplicates` — rejects a record where ChEMBL's own `potential_duplicate` flag is set (reason `potential_duplicate`).
- `require_standard_flag` — rejects a record where ChEMBL's `standard_flag` is falsy, i.e. the record was not successfully standardized against ChEMBL's own standard units/values pipeline (reason `standard_flag_not_set`).

**`assay:` (top-level, optional; distinct from and never reusing DD-161's rejected `assay.organism`/`assay.target_type` naming — see DD-161's amendment for why that collision was a real bug):**
- `types` — filters on ChEMBL's own `assay_type` field (B=Binding, F=Functional, A=ADMET, T=Toxicity, P=Physicochemical, U=Unassigned), already present on every activity record retrieved — no extra fetch (reason `assay_type_not_allowed`). Passed through as raw filter values, same pass-through discipline as `target.target_type` (no closed enum enforced).
- `confidence_score_min` — filters on `/assay`'s `confidence_score` field (ChEMBL's assay-to-target confidence score, 0–9). Configuring this triggers exactly one extra batched `ChemblClient.fetch_assays()` call per `retrieve` run (new method, `assay_chembl_id__in`/`only=assay_chembl_id,confidence_score`, identical batching/pagination shape to `fetch_molecules`), over the distinct `assay_chembl_id`s already present in the retrieved activities — never a fetch per-record. A record whose assay has no `confidence_score` at all fails this filter explicitly (`missing_assay_confidence`), same "missing is never treated as passing/zero" discipline DD-161 already applies to `pchembl_value` — confirmed by `test_assay_confidence_missing_is_not_treated_as_passing`.

**Evaluation order in `evaluate_activity_record`.** The three quality checks and the assay-type check run immediately after the existing `relation_not_allowed` check (they don't depend on parsing `standard_value`/`standard_units`, so failing fast there avoids unnecessary unit-normalization work); the assay-confidence check runs after the threshold comparison, alongside pChEMBL, since both are additional evidence-quality gates on an already-qualifying value. `curate_activities` now accepts an optional `assay_confidence_scores: dict[assay_chembl_id, Optional[float]]` parameter (default `None`, treated as empty) and looks up each record's own `assay_chembl_id` in it before calling `evaluate_activity_record` — confirmed keyed correctly, not accidentally by `molecule_chembl_id`, by `test_curate_activities_looks_up_assay_confidence_by_assay_chembl_id` (two molecules, two different assays, two different confidence scores, only the higher-confidence one's molecule survives).

**Template and documentation.** `templates/chembl.yaml` gained both new blocks as commented-out examples (consistent with the existing commented-out `pchembl:` example) and had several of its heaviest rationale comments trimmed to a single line pointing at `docs/DESIGN_DECISIONS.md` DD-161/DD-162 instead of re-explaining the "why" inline — the file should primarily answer "what can I configure," not restate this ledger's own reasoning; the CLI's `chembl retrieve --help` description gained one clause naming the new optional filters.

**Explicitly not part of this DD (per user direction, same audit that scoped this DD):** Morgan/ECFP fingerprints, Tanimoto/diversity analysis, molecular descriptors, dataset visualization, ML train/test splitting, configurable duplicate-drop behavior, and salt-stripping/structure-normalization policy changes remain deferred — the last two in particular are explicit reversals of DD-045's "flag, never drop/split" policy, not additive config, and stay out of scope regardless of how small such a change might look as a diff.

**Files touched:** `src/dock2md/chembl_config.py` (`activity.quality`/`assay` optional sections, `ChemblConfig` gains `quality_exclude_invalid`/`quality_exclude_potential_duplicates`/`quality_require_standard_flag`/`assay_types`/`assay_confidence_score_min`), `src/dock2md/chembl_curation.py` (`evaluate_activity_record` gains the four new checks plus an `assay_confidence_score` parameter; `curate_activities` gains `assay_confidence_scores`), `src/dock2md/chembl_client.py` (`fetch_assays`, new), `src/dock2md/cli.py` (`_run_chembl_retrieve` conditionally calls `fetch_assays` only when `assay.confidence_score_min` is set; help text), `src/dock2md/templates/chembl.yaml` (new commented blocks + comment trims), `tests/unit/test_chembl_config.py` (7 new tests), `tests/unit/test_chembl_curation.py` (12 new tests), `tests/unit/test_chembl_client.py` (2 new tests), `tests/unit/test_chembl_cli.py` (2 new tests).

**Verification.** 26 new offline tests (all mocked/hand-built fixtures, zero network access), full DD-161+DD-162 ChEMBL suite: 83 passed. Full pre-existing non-slow suite (`pytest -m "not slow"`) re-run to confirm zero regressions from this change.

Related: DD-161 (the frozen foundation this DD adds to, not modifies), DD-045 (`validate_duplicate_integrity` — explicitly NOT touched by `exclude_potential_duplicates`, which rejects a record ChEMBL itself flagged, a different concept from DD-045's structure-level duplicate detection across retained molecules).

Each would need its own design review (activity semantics, provenance impact, scope boundary against `filtering.yaml`) before implementation — none is authorized by this note.

## DD-163 — [IMPLEMENTED] `filtering.yaml` UX redesign + broadened physicochemical/druglikeness/structural-alert/toxicity filtering

**The complaint this answers.** DD-160's `filtering.yaml` was a config-location split only — real capability was unchanged (8 physicochemical descriptors, 11 flat ADMET-AI endpoints), and the file read like documentation with YAML embedded in it rather than a scannable configuration surface. A prior investigation (this session, chat-only, no code touched) audited what could be added at effectively zero cost: RDKit already ships QED (druglikeness) and FilterCatalog (PAINS/Brenk/NIH/ZINC structural alerts) as core, always-installed functionality — no new dependency, real literature provenance, previously left on the table only because DD-160 explicitly declined to invent a category hierarchy for a capability that didn't yet exist. It now does.

**UX principle (user-set, hard requirement).** Every major category gets `enabled: true/false` — visually a real configuration line in any YAML-highlighting editor, not prose. Individual numeric filters (physicochemical descriptors, QED) are enabled by PRESENCE, disabled by commenting out — never a redundant per-item `enabled`. Individual catalog/endpoint entries (structural-alert catalogs, ADMET/toxicity endpoints) DO get their own `enabled`, because each is an independent model/catalog invocation with its own cost, not a plain magnitude — same shape ADMET endpoints already used. Comments in the shipped template stay to one line; full rationale lives here, not in the YAML.

**New physicochemical descriptors (`ligand_preparer.py`, `_property_filter_descriptor_functions`).** `fraction_csp3` (Lovering et al. 2009 — sp3-carbon fraction, "escape from flatland"), `ring_count`, `aromatic_ring_count` (`rdMolDescriptors.CalcNumRings`/`CalcNumAromaticRings`), `stereocenter_count` (`Chem.FindMolChiralCenters(includeUnassigned=True, useLegacyImplementation=False)` — RDKit's own current-recommended perception, not the deprecated legacy path). All four reuse `apply_property_filter`'s existing whole-library, min/max, AND-combining pass unchanged — zero new execution machinery.

**Druglikeness (`druglikeness_filter`, new top-level key).** RDKit's own `QED.qed()` (Bickerton et al. 2012, Nature Chemistry), used verbatim, never recomputed or reweighted — added as a 9th descriptor in the SAME `_property_filter_descriptor_functions` dict, so `qed` is reachable two ways: directly as `property_filter.descriptors.qed` (dual-spelling precedent, `admet_filter`/`admet_prediction`), or via the new, more visible `druglikeness_filter.qed`. `druglikeness_filter.qed`'s threshold is merged into the SAME `property_filter_thresholds` dict `apply_property_filter` consumes — configuring `qed` in both places in one document is a hard `WorkflowConfigError` ("exactly one place"), never a silent merge, identical discipline to every other DD-160-era dual-spelling rule. This means druglikeness needed ZERO new RunEngine wiring, funnel field, or resume comparison — it rides entirely on `property_filter`'s existing ones.

**Named rule-set presets (Lipinski/Veber/Ghose/Egan/Muegge/Rule-of-Three).** NOT implemented as code — every one of them is a threshold COMBINATION over descriptors `property_filter` already exposes (molecular_weight/logp/hbd/hba/tpsa/rotatable_bonds), achievable today purely in YAML. Inventing named preset keys would imply these are independent scientific predictors, which the user's own framing explicitly rejected ("rule-based filters over molecular properties," not predictors). Documented as example recipes in `docs/USAGE.md` instead of new schema surface — this is the same "already supported, zero implementation" finding the prior audit made.

**Structural alerts (`structural_alert_filter`, new top-level key; `apply_structural_alert_filter`, new function).** Four catalogs, all shipped inside core RDKit's own `rdkit.Chem.FilterCatalog.FilterCatalogParams.FilterCatalogs` enum (confirmed against the installed `rdkit==2025.09.5`: `PAINS`, `BRENK`, `NIH`, `ZINC` all present) — zero new dependency, each a real literature-provenance alert set (PAINS: Baell & Holloway 2010; Brenk: Brenk et al. 2008; NIH/ZINC: their own published screening-deck exclusion lists), never an invented SMARTS pattern. Catalogs OR-combine (a candidate is rejected if it matches ANY enabled catalog — a fundamentally different combination rule from physicochemical's AND, since each catalog is an independent alert list, not a magnitude threshold on the same scale). Verified empirically: rhodanine (`O=C1CSC(=S)N1`, a textbook PAINS scaffold) is rejected by PAINS; aspirin is NOT flagged by PAINS but IS flagged by BRENK (`phenol_ester`) — confirming the catalogs are genuinely independent, not merged into one combined ruleset. `apply_structural_alert_filter` mirrors `apply_property_filter`/`apply_admet_filter`'s exact shape (whole-library, embedding-free, original-index-in/out, unparseable candidates pass through unfiltered) and required a real new RunEngine pass: `run_engine.py` runs it on `admet_prediction`'s survivors, with its own funnel field (`FunnelCounts.structural_alert_rejected_compound_count`), its own `ProcessingSummaryRecord.failure_stage="structural_alert_filter"` reporting, and its own entry in `resume._snapshot_effective_config` (a resumed run configured with a different catalog set must never silently produce a heterogeneous dataset — same rationale already established for `property_filter`/`admet_endpoint_thresholds`).

**Toxicity (`toxicity_filter`, new top-level key).** hERG/AMES/DILI are NOT a separate toxicity engine — they are the exact same three ADMET-AI endpoints `admet_filter`/`admet_prediction` already implement (DD-056C/E), now also reachable under a more visible, dedicated top-level section. `_validate_admet_endpoint_block` (DD-056C) was generalized with an optional `section_name` parameter (default `"admet_prediction"`, unchanged for every existing call) so `toxicity_filter.herg`'s errors report under their own section's path rather than `admet_prediction.herg`'s. Resolved thresholds merge into the SAME `admet_endpoint_thresholds` dict and drive the SAME single batched ADMET-AI call `apply_admet_filter` already makes — configuring the same endpoint (e.g. `herg`) under both `toxicity_filter` and `admet_filter`/`admet_prediction` in one document is a hard error, never a silent double-filter or two separate model calls. Zero new RunEngine wiring: toxicity rides entirely on ADMET's existing pass, funnel field, and resume comparison.

**`filtering.yaml`'s `physicochemical:` section dropped its `descriptors:` wrapper.** The user's requested shape is flat (`physicochemical: {enabled: true, molecular_weight: {max: 500}}`), not nested (`physicochemical: {enabled: true, descriptors: {molecular_weight: {max: 500}}}`). `property_filter` itself — the INLINE `workflow_advanced.yaml` key this merges into — keeps its own established `descriptors:` wrapper completely unchanged (not reopened by this DD). `_reshape_physicochemical_section` (new, `workflow_config.py`) bridges the two: if a `descriptors:` key is present in `filtering.yaml`'s `physicochemical:` block, it passes through UNRESHAPED (an existing DD-160 `filtering.yaml` written against the original nested shape keeps working, byte-for-byte); otherwise every sibling key of `enabled` is treated as a flat descriptor entry and wrapped into `descriptors:` before merging. Both spellings proven to resolve identically (`test_flat_style_resolves_same_as_nested_descriptors_style`).

**Shipped template redesign (`templates/filtering.yaml`).** Rewritten to the requested compact/scannable shape: every category has `enabled:`, comments are one line, full rationale points at this entry instead of restating it inline. Defaults reproduce DD-160's exact original shipped behavior: `physicochemical.enabled: true` with `molecular_weight`/`tpsa` active (identical thresholds), everything else — `druglikeness`, `structural_alerts`, `toxicity`, `admet` — ships `enabled: false`. This is a deliberate, explicit change from the OLD template's shipped default (`admet: enabled: true` with `herg`/`ames`/`dili` individually `enabled: true`, meaning a brand-new project initialized from that template silently ran ADMET-AI toxicity filtering by default, including its `pip install "dock2md[admet]"` dependency requirement, without the user ever having made that choice) — considered a real fix, not a regression, and does not affect any config a user has already written (the template is a starting point copied once at `project init`; an existing user's own `filtering.yaml` on disk is untouched by this diff and continues to load exactly as it always has, per requirement #7).

**Backward compatibility, proven not asserted.** `test_shipped_template_parses_and_matches_original_defaults` loads the real shipped file and asserts `property_filter == {"molecular_weight": (None, 500.0), "tpsa": (None, 140.0)}`, `structural_alert_catalogs == ()`, `admet_prediction_enabled is False` — the exact DD-160 resolved state. Every new section defaults to fully absent/disabled when omitted (`test_druglikeness_filter_absent_is_fully_backward_compatible`, `test_structural_alert_filter_absent_is_a_no_op`, `test_toxicity_filter_absent_is_fully_backward_compatible`) — an existing inline `property_filter`/`admet_filter`/`admet_prediction` section, split or not, is unaffected byte-for-byte.

**Explicitly deferred (per user direction).** Aqueous solubility (ESOL or any other predictive regression equation) — not implemented; it is a predictive model, not a lookup or catalog membership test, closer to DD-161's "never silently recompute a scientific value" caution than the additions above, and the user explicitly said not to implement it merely because it would be easy. Fingerprints/Morgan/ECFP, Tanimoto diversity selection, ML train/test splitting, visualization, arbitrary/unsourced SMARTS alerts, and any new toxicity model requiring a new heavy dependency remain out of scope, unchanged from DD-160/DD-162's own deferred lists.

**Files touched:** `src/dock2md/ligand_preparer.py` (4 new descriptors + `qed`, `apply_structural_alert_filter` + `STRUCTURAL_ALERT_CATALOG_NAMES`, new), `src/dock2md/workflow_config.py` (`druglikeness_filter`/`structural_alert_filter`/`toxicity_filter` top-level keys, `_reshape_physicochemical_section`, `_validate_admet_endpoint_block(section_name=...)` generalized, `_merge_filter_config` extended for `druglikeness`/`structural_alerts`/`toxicity`), `src/dock2md/utils.py` (`RunConfig.structural_alert_catalogs`), `src/dock2md/run_engine.py` (new structural-alert pass: funnel, resume filtering, `ProcessingSummaryRecord` reporting), `src/dock2md/run_manifest.py` (`FunnelCounts.structural_alert_rejected_compound_count`, `structural_alert_catalogs` in `build_effective_configuration`), `src/dock2md/resume.py` (`structural_alert_catalogs` in `_snapshot_effective_config`), `src/dock2md/templates/filtering.yaml` (redesigned), `tests/unit/test_property_filter.py` (+5), `tests/unit/test_structural_alert_filter.py` (new, 8 tests), `tests/unit/test_workflow_config.py` (+18), `tests/unit/test_filter_config.py` (+11, including the shipped-template test).

**Verification.** New/updated test files run in isolation: 351 passed (property_filter, structural_alert_filter, workflow_config, admet_filter, filter_config, cli_yaml_consistency). `test_resume.py::test_every_run_config_field_is_classified_for_resume` (DD-133/DD-134's own completeness property, stated over ALL of `RunConfig`, not just the field that prompted it) passes unmodified — `structural_alert_catalogs` is correctly classified as resume-compared, not silently unclassified. Full pre-existing `pytest -m "not slow"` suite re-run to confirm zero regressions from this change.

Related: DD-160 (the file-boundary split this DD broadens, not replaces), DD-055/DD-055A (`apply_property_filter`, reused unmodified by both new descriptors and `qed`), DD-056/DD-056A–E (`apply_admet_filter`/`_validate_admet_endpoint_block`, reused unmodified by `toxicity_filter`), DD-133/DD-134 (resume completeness property, extended to the new field), DD-161/DD-162 (the ChEMBL-side precedent for "audit before implement" and "additive, not a schema rename").

## DD-164 — [IMPLEMENTED] `chembl.yaml` UX redesign — scope explicitly limited to the ChEMBL template/parser, not `filtering.yaml`

**The complaint this answers.** DD-161/DD-162's `chembl.yaml` had real functionality but the wrong information density for a configuration template: long `# =====` banners, multi-line explanations of ChEMBL API behavior, and paragraph-length scientific rationale inline, crowding out the actual configuration. Same UX complaint as DD-163's `filtering.yaml`, deliberately scoped separately per explicit user instruction — this DD touches only `chembl_config.py`/`templates/chembl.yaml`, never `filtering.yaml` or its own architecture.

**Template: 133 lines → 47 lines**, functionally equivalent. Every long inline explanation was moved to this entry (or was already here) rather than restated in the YAML; the template keeps only short, one-line operational comments (`# upper-bound potency cutoff`, `# example: Acetylcholinesterase`). The `source:` section (previously shown with a multi-paragraph comment about why it's informational-only) is dropped from the shipped example entirely — it remains fully supported by the parser (unchanged, still optional, still validated), just no longer part of the template a fresh project starts from, since it never carried a real configuration decision (`source.database` can only ever be `"chembl"`).

**Section-level `enabled`, applied deliberately, not mechanically (per explicit user direction).**
- `activity.enabled` (new, accepted key): included for visual consistency with every other major section, but `activity` cannot actually be disabled — a `chembl retrieve` run always needs its own evidence criteria. `enabled: false` is therefore a hard `ChemblConfigError`, never a silent no-op; `enabled: true` or the key's absence both behave identically to DD-161's original (always-required) `activity` block. This is the one section where `enabled` is accepted purely for template symmetry, not because a real "off" state exists — documented here explicitly rather than left implicit, since it is a deliberate exception to the "only add `enabled` where it's a real switch" rule the rest of this DD follows.
- `quality.enabled`/`assay.enabled` (new, accepted keys): a real, meaningful whole-section toggle — `enabled: false` disables the section regardless of what its individual sub-keys still say, so a user can flip a filter category off without deleting or commenting out three lines. Both default to `true` when the section is present without an explicit `enabled` key, exactly reproducing DD-162's original behavior for a config written before this DD existed.
- `structure`: deliberately gained **no** `enabled` key. `require_structure` already IS the section's one meaningful switch (`true`: exclude a structureless molecule outright; `false`: retain it metadata-only) — a second `structure.enabled` on top of it would be the exact "fake `enabled` added for the visual effect alone" the user's own spec warned against (their own worked example: `threshold: {enabled: true, value: 1000}` is unnecessary unless the schema independently benefits). This is a deliberate, documented divergence from the worked example in the originating request, which explicitly permitted it ("this is an example of the visual philosophy, not an instruction to blindly change the schema").

**`quality` promoted from `activity.quality` to its own top-level section, dual-spelling preserved.** The requested visual hierarchy groups `quality` and `assay` as parallel, independently-toggleable top-level filter categories alongside `activity` — `assay` was already top-level since DD-162, so promoting `quality` to match makes the file internally consistent (both describe attributes of retrieved activity records, at the same conceptual level, and both are now toggled the same way). `activity.quality` (DD-162's original nested spelling) keeps working completely unmodified as a deprecated alias — configuring the same section under both spellings in one document is a hard error ("exactly one place"), identical discipline to every other dual-spelling section already in this codebase (`admet_filter`/`admet_prediction`, DD-163's `druglikeness_filter`/`toxicity_filter`). No `ChemblConfig` dataclass field changed; both spellings resolve to the exact same `quality_exclude_invalid`/`quality_exclude_potential_duplicates`/`quality_require_standard_flag` fields.

**`assay`'s "present but empty" guard preserved, refined for the new `enabled: false` case.** DD-162 already refused an accidental empty `assay: {}` (guarding against a user who thinks writing the section alone does something). That guard still fires when `assay` is present with `enabled: true` or absent and carries neither `types` nor `confidence_score_min` — but is correctly skipped when `enabled: false` is explicit, since `assay: {enabled: false}` alone is now a legitimate, intentional "off" state, not an accidental omission (this is exactly the case the shipped template itself uses, with `types`/`confidence_score_min` shown commented out underneath).

**No scientific-semantics change of any kind.** ChEMBL activity interpretation, `<`/`<=`/`=` relation handling, threshold semantics, pChEMBL handling (missing vs. below-minimum), quality-filter field meanings, assay-filter field meanings, target-identity confirmation, structure-requirement behavior, per-activity evidence preservation, provenance capture, and output format are byte-for-byte unchanged — `chembl_curation.py`/`chembl_client.py`/`chembl_provenance.py` were not touched at all by this DD; only `chembl_config.py`'s parsing/validation and the shipped template changed.

**Scope explicitly excluded (per user direction).** `filtering.yaml` and its own architecture (DD-163) — not touched, not reopened, not broadened by this DD. No new ChEMBL capability: no fingerprints, Morgan/ECFP, Tanimoto similarity, diversity selection, RDKit descriptor filtering, ML dataset splitting, visualization, new toxicity prediction, arbitrary chemical alerts, or new databases.

**Files touched:** `src/dock2md/chembl_config.py` (`_TOP_LEVEL_KEYS` gains `quality`; `_ACTIVITY_KEYS` gains `enabled` + keeps `quality` for the deprecated alias; `_QUALITY_KEYS`/`_ASSAY_KEYS` gain `enabled`; new `activity.enabled` guard; quality dual-spelling resolution; assay `enabled` gate + refined empty-check), `src/dock2md/templates/chembl.yaml` (redesigned, 133→47 lines), `tests/unit/test_chembl_config.py` (13 new tests: `activity.enabled` true/rejected-false, top-level `quality` parsing/enabled-false-no-op/enabled-absent-default/dual-spelling-conflict, legacy nested spelling still works, `assay.enabled` false-no-op/false-alone-valid/true-still-requires-a-filter/absent-default, shipped-template functional-equivalence check).

**Verification.** Full ChEMBL suite (config/curation/client/cli/provenance, all offline/mocked): 95 passed. `test_shipped_template_matches_original_dd161_dd162_defaults` confirms the redesigned, 47-line template resolves to the byte-identical `ChemblConfig` DD-161/DD-162's original 133-line template produced. Every DD-162 test using the original nested `activity.quality` spelling and the original bare `assay:` (no `enabled` key) passes unmodified, proving backward compatibility was proven, not merely asserted. Full pre-existing `pytest -m "not slow"` suite re-run to confirm zero regressions elsewhere.

Related: DD-161/DD-162 (the frozen ChEMBL foundation this DD restyles, never re-opens scientifically), DD-163 (the same UX complaint, addressed for `filtering.yaml` — deliberately kept as a separate DD/PR per explicit user scope instruction, no shared code between the two beyond the general "dual-spelling, define in exactly one place" discipline both already followed).

## DD-165 — [IMPLEMENTED] `workflow_advanced.yaml` capability audit + UX redesign — zero parser changes

**The complaint this answers.** The same UX problem DD-163/DD-164 fixed in `filtering.yaml`/`chembl.yaml`, but here the stakes were higher: `workflow_advanced.yaml` exposes the main docking configuration. Real, already-implemented functionality was invisible — `ligand_preparation`, three of four box-definition modes, every engine-specific tuning option (`gnina_score`, AutoDock4 GA parameters, rDock `n_runs`, `timeout`, binary-path overrides), and several ranking metrics (`docking_score_per_heavy_atom`, gnina's `cnn_score`/`cnn_affinity`/`minimized_affinity`) sat behind `# [OFF]` blocks or a single mention buried in a comment, while `complex_reconstruction`/`poses_per_compound` were buried mid-file with no visual grouping.

**Source-traced audit first (per explicit user instruction), before touching the template.** Read `workflow_config.py`'s full key-set vocabulary (`_BOX_KEYS`, `_DOCKING_KEYS`/`_ENGINE_RUNNER_OPTIONS`, `_LIGAND_PREPARATION_KEYS`, `_COMPLEX_RECONSTRUCTION_KEYS`, `_RANKING_KEYS`) and `ranking.py`'s metric vocabulary (`ALL_METRICS`, `GNINA_ONLY_METRICS`) directly, rather than trusting the old template's own comments. Findings that shaped the redesign:

- Box mutual exclusivity (`center`/`autobox_ligand`/`autobox_receptor`/`autobox_residues`) is already enforced by **presence**, with a clear conflict error — confirmed at `workflow_config.py`'s box-parsing block. A `mode:` selector field was considered (per the user's own worked example) and explicitly rejected: it would duplicate an already-real, already-tested switch, which is exactly the "fake switch" Principle 2 of `docs/YAML_DESIGN_PRINCIPLES.md` warns against. The four methods stayed presence-based; only their visibility/comments changed.
- `cnn_score`/`cnn_affinity`/`minimized_affinity`/`docking_score_per_heavy_atom`/`interaction_similarity` are already fully implemented, already reachable through the existing `ranking.metrics` YAML shape (`_parse_metrics_new_vocabulary`) — the old template just never showed them outside one throwaway comment. No parser change needed; only exposure.
- `ligand_preparation`/`complex_reconstruction` were considered for an added `enabled:` flag (matching the user's own example) and explicitly **rejected** after inspection: neither section gates a pipeline stage that can be skipped independently — ligand preparation always runs (these keys only override its defaults), and complex reconstruction always runs whenever `interactions:` is enabled (these keys only tune `include_hetatm`/`validate`). An `enabled:` flag here would not control anything a reader could verify by reading the section, and risked being misread as "skip this stage entirely" when it would not — the second sanctioned-exception pattern DD-164 established (`chembl.yaml`'s `structure:`) applied here as a straightforward rejection, not a new exception. A parser change was drafted, tested, and then reverted once this was recognized (see Verification).
- A `complex_generation:` wrapper section bundling `ligand_preparation`/`complex_reconstruction`/`poses_per_compound` (per the user's own suggestion) was also considered and rejected: `poses_per_compound` lives under `interactions:` because it genuinely is an interaction-detection-cost knob (PLIP re-runs per pose), not a complex-generation one; moving it would require real schema changes with no discoverability gain over clear section-header comments making the pipeline order (`docking → complex generation → interaction analysis → ranking → output`) visually obvious without inventing a new top-level section.

**What actually changed: zero parser/schema changes, one template redesign.** Every capability audited above was already reachable through the existing `_TOP_LEVEL_KEYS`/`_DOCKING_KEYS`/`_BOX_KEYS`/`_RANKING_KEYS` vocabulary. `src/dock2md/workflow_config.py` is untouched by this DD. `src/dock2md/templates/workflow_advanced.yaml` was rewritten, 309→204 lines:

- Header/banner shortened from a 21-line explanation to 7 lines; long API-behavior/rationale prose removed in favor of one-line comments and pointers to `docs/USAGE.md`/`docs/DESIGN_DECISIONS.md`.
- `ligand_preparation` promoted from "commented out with a wall of rationale" to a compact, fully-visible `# [OFF]` block (its own real capability, kept OFF by default exactly as before — `_LIGAND_PREPARATION_KEYS` unchanged).
- Box: all four modes now visible together (one active, three `# [OFF]`), same presence-based exclusivity, comments cut to one line each.
- Engine-specific tuning: every option (`gnina_score`, `ga_run`/`ga_num_evals`, `n_runs`, `timeout`, all seven `*_bin` overrides) grouped under one clearly labeled block instead of scattered `# [OFF]` lines with no organizing header.
- `complex_reconstruction` kept exactly as `_COMPLEX_RECONSTRUCTION_KEYS` already defines it (no `enabled:`), given its own visible header comment explaining what always runs vs. what these two keys merely tune.
- `ranking.metrics` gained a one-line "also available" note naming every real metric the old template only implied (`docking_score_per_heavy_atom`, gnina's three CNN-derived metrics, `essential_residue_satisfaction`), so nothing in `ALL_METRICS` is undiscoverable from the template alone.
- Section-header banners (`DOCKING` / `COMPLEX GENERATION & INTERACTION ANALYSIS` / `RANKING` / `OUTPUT` / `EXECUTION`) make the pipeline order scannable without a new schema section.

**Verification.** A parser change adding `enabled:` to `_LIGAND_PREPARATION_KEYS`/`_COMPLEX_RECONSTRUCTION_KEYS` was implemented, confirmed to parse, then deliberately reverted (see rejection reasoning above) — `git status`/`git diff` on `workflow_config.py` confirm zero net change from `origin/main`. The redesigned template was loaded through the real `load_workflow_config` (with a fake receptor carrying every residue the template names) and its resolved `effective_configuration`/`RankingSpec` compared key-for-key against the pre-redesign template's own resolution: identical on every key, including the `RankingSpec` (`weighted_rank_sum`, same four metrics, same weights). `tests/unit/test_workflow_advanced_template_dd165.py` (new, 6 tests) pins this: zero deprecation warnings, the exact `RankingSpec`, that `score_gate`/`binding_requirements`/`flexible_docking` stay off by default (DD-127 policy) while `complex_reconstruction`/`interactions`/`ranking` stay active, and that the box's four modes remain exactly one active / three `[OFF]`. `tests/unit/test_template_off_blocks.py`'s existing 12 tests (syntactic validity + known-key check of every `[OFF]` block across all shipped `workflow_*.yaml` templates) pass against the redesigned file — one header-comment wording fix was needed (a literal `[OFF]` substring inside prose was being misread by the extractor as a real block marker; reworded, not a test change). `tests/unit/test_project_init.py`'s generic shipped-template suite (target-specific-gates-off, gate-examples-kept, loads-with-only-required-inputs, no-undeclared-path) passes unmodified against the redesigned file. Full pre-existing `pytest -m "not slow"` suite re-run to confirm zero regressions elsewhere.

**Scope explicitly excluded (per user direction).** `filtering.yaml`/`chembl.yaml` — not touched (DD-163/DD-164 already closed). No scientific-algorithm change: every capability surfaced was already real and already implemented before this DD; this is presentation only.

Related: DD-163/DD-164 (`docs/YAML_DESIGN_PRINCIPLES.md`'s first two applications — this is the third, and the first to conclude a proposed `enabled:`/wrapper-section addition should be rejected rather than added), DD-074A/DD-074B/DD-074C (the ranking-vocabulary/`binding_requirements`/`complex_requirements` new-vocabulary sections this DD only re-surfaces, never re-opens), DD-054D/DD-128 (the box autobox modes), DD-058B/DD-060B (per-compound timeout, binary-path overrides), DD-141 (`ligand_preparation`/`complex_reconstruction` themselves).

**DD-165 addendum 1 — follow-up audit round, four fixes.** A second review pass raised four concrete claims, each checked against source rather than accepted or dismissed on the reviewer's word:

- **`cnn_scoring`** (gnina's real `--cnn_scoring` docking option, legal per `_ENGINE_RUNNER_OPTIONS["gnina"]`) was genuinely missing from the template's engine-tuning block — added as an `[OFF]` example, passed through verbatim (unvalidated at load time, matching the code's own documented treatment of every other engine-tuning scalar).
- **`gnina_score`'s comment** named 2 of `GNINA_SCORE_CHOICES`' 3 values (missing `minimizedaffinity`) — fixed.
- **"`key_contact_satisfaction`/`fingerprint_similarity` missing from ranking"** — checked and found **not a real gap**: both are already present under their real DD-074A public names (`important_residue_coverage` active as a metric; `interaction_similarity` the existing `[OFF]` example). Added one comment line stating the alias explicitly so the reviewer's own re-derivation error can't recur.
- **Section grouping** — `score_gate`/`complex_reconstruction` split into their own `COMPLEX GENERATION` banner; `interactions`/`binding_requirements`/`complex_requirements` into their own `INTERACTION ANALYSIS` banner (real dependency order preserved: requirements still follow detection, since they read PLIP's interaction data). `poses_per_compound`'s explanation shortened and moved inline.

Zero parser changes in this addendum; `effective_configuration`/`RankingSpec` equivalence re-verified after each edit; all 68 template tests re-run green.

**DD-165 addendum 2 — `output:` section audit, one new capability exposed.** Requested: determine which of `interactions_csv`/`final_ranking_csv`/`run_manifest`/`keep_complexes`/`keep_raw_docking_output` can safely become a real `enabled: true/false`+`path` pair, without inventing a fake switch or silently changing a requirement. Traced each against `workflow_config.py` directly (not `workflow_config.py`'s own comments):

- **`output.interactions_csv`** — unconditionally required by the parser (`load_workflow_config`, line ~1824: `if not interactions_csv: raise WorkflowConfigError(...)`) regardless of `interactions.enabled`. Traced further into `run_engine.py`: `InteractionDatasetWriter` is opened for *every* run and receives every candidate's `ProcessingSummaryRecord` (property-filter rejections, ADMET rejections, gate failures, etc.), not only PLIP records — it is the single ledger of record for every compound's fate (DD-131/DD-132), not an optional interaction-report. **Must remain mandatory.** An `enabled:` key here would be a fake switch with no real "off" state to reach.
- **`output.final_ranking_csv`** — conditionally required: `load_workflow_config` only demands it `if "ranking" in document and ranking_enabled` (line ~2410). Already fully expressed by presence + `ranking.enabled`; there is no additional independent state an `enabled:` key on `final_ranking_csv` itself could add. **No change.**
- **`output.run_manifest`** — mandatory by design (DD-062B: "always written for a workflow run"; the YAML key only ever chooses *where*, defaulting to `true` → a fixed sibling path when absent). **Must remain mandatory; no change.** One **pre-existing defect found and reported, not fixed in this DD**: the resolution `run_manifest=run_manifest_path if run_manifest_path else True` (workflow_config.py) means a user who explicitly writes `output.run_manifest: false` — a reasonable guess, since the two `keep_*` fields next to it really are booleans — gets the *opposite* of what they asked (`False` is falsy, so the manifest is written at its default location anyway, silently). This is a latent type-strictness gap (the key's real contract is "path string or absent," never boolean, but nothing rejects a boolean at load time), independent of this DD's presentation-only scope. Flagged for the user to decide whether it warrants its own DD; not touched here.
- **`output.keep_complexes`/`output.keep_raw_docking_output`** — already a real, independent true/false/path tri-state (`_resolve_retention`, DD-131/DD-052C). Correctly implemented already; not duplicated with a nested `{enabled, path}` shape, which would only add a second way to say the same thing.
- **`output.keep_prepared_inputs`** — found to be a **genuinely missing, already-implemented capability**: the fourth member of the same true/false/path retention family (`RunConfig.keep_prepared_inputs`, `--keep-prepared-inputs` on the CLI), deliberately scoped out of DD-052C's YAML exposure only because it wasn't one of the two items requested at the time (comment at that call site said so explicitly) — not because it needed different treatment. Exposed now: `"keep_prepared_inputs"` added to `_OUTPUT_KEYS`, folded into the same `_resolve_retention` loop as its two siblings (same CLI > YAML precedence, same `("prepared_inputs")` default-subdir convention), the now-redundant CLI-only assignment line removed. `docs/USAGE.md` updated in three places that previously stated "stays CLI-only."

No fake `enabled:` flags were added to `interactions_csv`/`final_ranking_csv`/`run_manifest` — each was checked against the parser and found to have no independent on/off state to expose; a short comment now states why inline, so the question doesn't have to be re-asked. `tests/unit/test_workflow_config.py`'s `test_output_keep_prepared_inputs_not_a_yaml_key` (a DD-052C scope-pin test) was superseded — not silently broken — by four new tests proving the new behavior: YAML value resolves, `true` derives the default subdir, absence is a safe no-op, and CLI still overrides YAML. Full `effective_configuration`/`RankingSpec`/`RunConfig.keep_*` equivalence re-verified against the pre-DD-165 template (all `None`, matching); 318 tests across the affected files pass.

**DD-165 addendum 3 — four real schema changes, superseding "zero parser changes" where a fake-switch objection no longer applied.** The prior two addenda concluded several template gaps could be fixed with visibility-only edits and rejected two proposed schema additions (`box.mode`, `ligand_preparation.enabled`) as fake switches. A subsequent review correctly identified that this reasoning conflated "the shipped example's resolved values happen to be a no-op either way" with "the switch itself is fake" — the two are different claims, and the first does not imply the second. Re-examined against that correction, four real, additive, backward-compatible schema changes were implemented, each proven safe before shipping in the template:

1. **`ligand_preparation.enabled`** (real, not fake, on reflection). A user who has already written custom `smiles_column`/`n_conformers`/etc. can now toggle the whole section off with one flag instead of deleting every line — exactly the same capability `score_gate`/`interactions`/`flexible_docking`'s own `enabled` already gives their sections, and genuinely useful the moment a real value differs from the default (the earlier no-fake-switch objection only held for the *shown template example*, where every value already equals the true default). `_LIGAND_PREPARATION_KEYS` gained `enabled`; `enabled: false` short-circuits the whole section exactly as if absent. Backward compatible: no `enabled` key defaults to `true` (unchanged behavior for every existing config). Template: the section is now real, visible, `enabled: false`-by-default YAML instead of a `# [OFF]` block. Proven via 5 new tests (`test_scientific_policy_yaml.py`) covering enabled:false-ignores-custom-values, enabled:true-applies-them, absent-section, no-enabled-key-backward-compat, and wrong-type rejection.

2. **Box modes as visible `{enabled, ...}` mappings.** Each of the four box-definition modes (`center`/`autobox_ligand`/`autobox_receptor`/`autobox_residues`) may now ALSO be written as a mapping with its own `enabled` and payload key (`coordinates`/`file`/`ligand`/`residues` respectively), instead of only the flat scalar/list/bool shape. New `_reshape_box_section` (called once, at the top of `_resolve_box`) normalizes the new shape to the identical flat shape the rest of `_resolve_box` — and everything downstream of it (`RunConfig`, `resume.py`, `run_manifest.py`, CLI overrides) — already implements and already has full test coverage for; none of that downstream code changed. The two shapes are distinguished by type alone (mapping vs. not), never ambiguous for a single key, so both may appear in the same document for different modes. `size`/`autobox_receptor_ligand` may be given either at the box top level (old spelling) or nested inside the owning mode's mapping (new spelling) — never both ("define in exactly one place", same discipline as every other dual-spelling in this module). The real presence-based exclusivity check (`validate_exclusive_box_modes`) is completely untouched — a `box.mode:` selector field, considered explicitly, was rejected again: it would still just duplicate this already-real, already-tested switch. 12 new tests (`test_workflow_config.py`) cover both enabled states, the absent-enabled-defaults-true case, missing-required-payload-key errors, unknown-key rejection, both dual-spelling conflicts, and mixed-shape exclusivity.

3. **`complex_generation:` as an organizational alternate spelling.** Groups `score_gate`, `complex_reconstruction` (as `reconstruction`), and `interactions.poses_per_compound` under one visually-adjacent section, addressing the complaint that "how many poses get built into complexes" was too easy to miss under `interactions:`. New `_merge_complex_generation_section`, called once at the very top of `load_workflow_config`, merges each present sub-key into its exact flat-key equivalent before any other section is parsed — zero new `RunConfig` field, zero new runtime behavior; `complex_generation` is deleted from the document immediately after merging, so every existing code path downstream sees only the flat keys it already knows. Same "exactly one place" conflict discipline for all three merged values. `complex_generation.enabled` is accepted for visual consistency (the sanctioned exception `docs/YAML_DESIGN_PRINCIPLES.md` Principle 2 already documents for `chembl.yaml`'s `activity.enabled`) but **`enabled: false` is a hard, clearly-worded error**, not a silent no-op: complex generation has no independent on/off state of its own — it always runs exactly when `interactions.enabled` does, and a flag that appeared to control something it doesn't would be the fake switch this whole audit exists to prevent. 8 new tests cover the grouped form, flat-vs-grouped equivalence, the `enabled: false` rejection, all three dual-spelling conflicts, absence, and unknown-key rejection.

4. **`binding_requirements`/`complex_requirements` may coexist, visibly, side by side.** The three-way exclusivity among `eligibility` (deprecated)/`binding_requirements`/`complex_requirements` was previously keyed on mere *presence* — shipping both new-vocabulary forms in one template so a reader could see and compare them was a hard error even with one plainly `enabled: false`. Relaxed to key on *active* count instead: each section's own `enabled` (default `true`, unchanged) is resolved first; the conflict fires only when more than one resolves active. The three compile branches were changed from presence-driven (`if _binding_present: elif _complex_present:`) to active-driven (`if _binding_active: elif _complex_active:`) dispatch — but the OLD `eligibility` deprecation warning is deliberately kept presence-driven (`if _eligibility_present:`), reverting a first-pass mistake that would have silently dropped the warning for a disabled-but-present `eligibility` section, caught by the existing `test_old_eligibility_disabled_still_emits_deprecation_warning`, which is a completely independent, already-established contract this change must not touch. The template now ships both `binding_requirements` and `complex_requirements` visibly, each `enabled: false`, each individually turn-on-able. 4 new tests cover both-disabled-coexist, exactly-one-enabled-compiles-it, both-enabled-rejected, and the three-way (not just two-way) exclusivity remaining intact against `eligibility`.

**Files touched (this addendum only):** `src/dock2md/workflow_config.py` (`_LIGAND_PREPARATION_KEYS` gains `enabled` + gating; `_BOX_CENTER_MAPPING_KEYS`/`_BOX_AUTOBOX_LIGAND_MAPPING_KEYS`/`_BOX_AUTOBOX_RECEPTOR_MAPPING_KEYS`/`_BOX_AUTOBOX_RESIDUES_MAPPING_KEYS` + `_reshape_box_section`; `_COMPLEX_GENERATION_KEYS` + `_merge_complex_generation_section`; `_TOP_LEVEL_KEYS` gains `complex_generation`; eligibility/binding_requirements/complex_requirements dispatch changed from presence- to active-driven), `src/dock2md/templates/workflow_advanced.yaml` (ligand_preparation visible; box modes visible as mappings; complex_generation wrapper; both requirement forms visible), `tests/unit/test_scientific_policy_yaml.py` (+5), `tests/unit/test_workflow_config.py` (+24: 12 box, 8 complex_generation, 4 coexistence), `tests/unit/test_analysis_workflow_config.py` (pinned-vocabulary set gains `complex_generation`), `tests/unit/test_project_init.py` (`score_gate` assertion moved to its new nested location), `tests/unit/test_workflow_advanced_template_dd165.py` (box-mode assertion updated for the mapping shape).

**Verification.** `effective_configuration`/`RankingSpec`/`RunConfig.box_center`/`box_size`/`autobox_receptor`/`keep_*` equivalence re-verified against the pre-DD-165 template after every one of the four changes (all identical). Full `pytest -m "not slow"`: 2969 passed, 22 failed (the same documented pre-existing baseline throughout this DD — Meeko `mk_prepare_ligand.py` missing from PATH, the VAL-014 apo-driver gap, a corpus jsonschema mismatch — none touching workflow_config/ranking/this template).

Related: addenda 1/2 above (the two rejected proposals this addendum revisits and, in two of four cases, reverses after correcting the underlying reasoning), DD-127 (target-specific gates ship off by default — `score_gate`/`binding_requirements`/`complex_requirements` all still do, now nested or coexisting), DD-074A/DD-074B (the `binding_requirements`/`complex_requirements`/`eligibility` vocabulary this addendum only relaxes the coexistence rule for, never reopens scientifically), DD-054D/DD-128 (the box modes now visible), DD-052C (the `enabled: false == absent` idiom this addendum extends to `ligand_preparation`/`complex_generation`).

## DD-166 — [IMPLEMENTED] `workflow_existing_docking.yaml` UX rebuild — same DD-165 design language, separate execution architecture, real capability gap closed

**Investigated first, twice, before any implementation.** The initial idea — unify `workflow_advanced.yaml` and `workflow_existing_docking.yaml` under one `docking.enabled: true/false` switch — was investigated and rejected: `dock2md run` (→ `RunConfig` → `RunEngine`) and `dock2md interactions --config` (→ `InteractionsConfig` → `InteractionsEngine`) are genuinely different CLI entry points, different config dataclasses, different engine classes; population-aware selection (`top_percent`/`top_n`/`threshold`) is architecturally exclusive to the finished-file case by explicit prior design (`analysis_workflow_config.py`'s own docstring, citing DD-024/DD-053: meaningful only because the whole population is known up front, never true for `run`'s streaming pipeline); `pose` (literal index/range into a finished file) and `complex_generation.poses_per_compound` (ranking-metric-ordered cohort selection) are confirmed different concepts that must stay separate fields. Complex reconstruction and PLIP invocation were already shared code between both paths before this DD — there was materially less duplication to eliminate than the premise assumed, since ranking/requirements were never part of `InteractionsConfig` to begin with. Decision: keep the two execution architectures separate; unify only the **YAML UX/design language** — the same visual hierarchy, banner style, `enabled:` philosophy, and comment density DD-165 established for `workflow_advanced.yaml`, applied to `workflow_existing_docking.yaml`'s own, genuinely different schema.

**A second investigation, before touching anything, found the real motivating gap.** `InteractionsConfig` (`utils.py:350-410`) already implements 11 real, CLI-flag-backed fields with zero YAML representation: `engine`, `gnina_score`, `include_hetatm`, `validate`, `fetch_pubchem`, `identifier_source`, `keep_complexes`, `keep_plip_output`, `scores_input`, `scores_output`, `run_manifest`. `--config` mode explicitly ignores every CLI flag except `--overwrite`/`--quiet` (`cli.py:387-389`) — meaning a user who reaches for `--config` for its own stated benefits (a version-controlled, reviewable, re-runnable workflow file) could not express any of these eleven real capabilities at all. Same shape of gap DD-165 found and fixed for `keep_prepared_inputs` in `workflow_advanced.yaml`, larger here.

**One proposed field rejected after verification, exactly the discipline this checkpoint asked for.** `--mode` was drafted for exposure (it's a real CLI flag, `choices=["auto", "md", "visualization"]`), then checked against `InteractionsConfig.__post_init__` (`utils.py:476-487`) directly: any value other than `"md"` is a hard `ValueError` for this command specifically — "authoritative interaction analysis requires MD reconstruction only," per a documented empirical finding (a real hydrogen-bond partner reassignment observed between MD and visualization reconstruction of the identical pose). `mode` therefore has no real choice space here despite argparse listing three — exposing it in YAML would be presenting a fake choice, so it is deliberately never added to `_TOP_LEVEL_KEYS`, pinned by `test_mode_is_not_a_yaml_key`. A second near-miss: `keep_complexes`/`keep_plip_output` were checked against `run`'s `output.keep_complexes` (a `true`/`false`/path tri-state, DD-131) before assuming the same shape applies — confirmed different: `InteractionsConfig`'s two fields are `Optional[Path]` with no `true`-means-default-subdir sugar (the CLI flags are plain `type=Path`, never `action="store_true"`), so the YAML shape matches that exactly (a path, or absent/`null`) rather than copying `run`'s richer convention onto a field that doesn't support it.

**Implementation — purely additive, zero renames.** `src/dock2md/analysis_workflow_config.py`: `_TOP_LEVEL_KEYS` gains `engine`/`gnina_score`/`complex_generation`/`identifier`/`scores_input`; `_OUTPUT_KEYS` gains `keep_complexes`/`keep_plip_output`/`scores_output`/`run_manifest`; new `_COMPLEX_GENERATION_KEYS` (`include_hetatm`/`validate`, grouped for visual-family consistency with `workflow_advanced.yaml`'s `complex_generation.reconstruction` — no `enabled`/`poses_per_compound`/`score_gate` here, since neither has a real corresponding capability on this path) and `_IDENTIFIER_KEYS` (`fetch_pubchem`/`source` — two independent, already-real fields, neither requiring the other); `_SELECTION_KEYS` gains `enabled` (default `true`, the same "false == as if absent" idiom `score_gate`/`interactions`/`ligand_preparation` already use). Every new value threads straight into the existing `InteractionsConfig(...)` construction at the bottom of `load_existing_docking_config` — no `InteractionsConfig`/`InteractionsEngine` change needed anywhere; every field was already fully implemented and consumed, this is pure YAML-surface wiring. `gnina_score`'s legality is deliberately left as permissive as the CLI already is: `docking_engine_adapter.get_engine_adapter`'s own documented contract is "ignored for every engine except gnina," so no new, stricter upfront rejection was added for a non-gnina engine + `gnina_score` combination — matching existing CLI behavior exactly rather than introducing new validation behavior beyond wiring.

**Template redesign**, matching DD-165's visual language exactly (banners, `enabled:` philosophy, one-line comments, long rationale moved to this entry): INPUT → EXISTING DOCKING OUTPUT → POSE SELECTION → COMPLEX GENERATION → IDENTIFIER RESOLUTION → SELECTION → OUTPUT. `selection.enabled` ships `false` (DD-127 policy: a policy-shaped gate must default off in a shipped template, example values kept, same treatment `score_gate` already gets) — a real behavior change from the pre-DD-166 template, which shipped `top_percent: 20` **active**; `complex_generation`/`identifier` ship as real, visible, active mappings with Dock2MD's own true defaults (verified: showing them active is a no-op, same reasoning already established for `run`'s `complex_generation.reconstruction`). `scores_input` and the four new `output.*` keys ship as literal `null` rather than commented out — verified first that `document.get(key)` treats an explicit YAML `null` identically to the key's total absence for every one of these five scalar fields (confirmed empirically before choosing this over a comment), so this is genuinely visible-not-hidden, never an aesthetic `null` layered over different real semantics. `mode` never appears at all, per the finding above.

**Tests.** 19 new tests in `tests/unit/test_analysis_workflow_config.py`: engine/gnina_score (including glide/gold accepted read-only, an invalid engine rejected), `mode` confirmed absent from the schema, `complex_generation`/`identifier` each covering active/absent/unknown-key, `scores_input`, all four new `output.*` keys (present/absent), and `selection.enabled`'s full safety-invariant set (false-is-a-no-op-even-with-values-present, true-applies-them, absent-defaults-active, wrong-type-rejected). One existing test updated, not silently broken: `test_shipped_existing_docking_template_parses` previously asserted `top_percent == 20` (the template's old active-by-default behavior); now asserts `top_percent is None` with an explicit comment citing the DD-127 policy change, plus new assertions for every other section's real defaults. All other 44 pre-existing tests pass completely unmodified — every new key is genuinely new, so no dual-spelling/deprecation machinery was needed anywhere in this DD, unlike almost every `workflow_advanced.yaml` DD-165 round.

**Scope explicitly excluded.** No change to `workflow_advanced.yaml`, `filtering.yaml`, or `chembl.yaml`. No execution-architecture unification (see investigation above — deliberately rejected). No new scientific behavior, no new GOLD/Glide scoring functions (per the first investigation: no engine-specific score fields exist anywhere in the codebase for either engine beyond the generic `docking_score`; their richer per-file metadata — `Gold.PLP.Fitness`-style source property, `Gold.Version` — is captured in `raw_scores`/`score_property` but explicitly audit-only, never read by ranking/selection; `scores_output`, now exposed, is the correct generic mechanism for surfacing it, not an invented `gold_score`/`glide_score` field).

**Verification.** Full smoke test covering all new/changed shapes run against the real loader before writing pytest tests (backward-compat old-style config, engine/gnina_score, complex_generation, identifier, all four output keys, scores_input, selection.enabled's four safety-invariant shapes, unknown-key rejection, `mode` rejected as unknown). `tests/unit/test_analysis_workflow_config.py`: 64 passed (45 original + 19 new). `tests/unit/test_project_init.py` (the generic shipped-template suite that already excludes this file's different loader): unaffected. Full `pytest -m "not slow"` re-run to confirm zero regressions elsewhere.

**DD-166 addendum — full canonical ranking/requirements on the existing-docking path, converging with `run`'s, per explicit CLAUDE.md §5 infrastructure-freeze exception granted for this checkpoint.** The base DD-166 work above closed a real YAML-surface gap; this addendum closes a real *capability* gap the reviewer correctly identified: `InteractionsConfig` had (and, before this addendum, still had) no ranking or requirements field at all, meaning a user who docked externally could reconstruct/PLIP through `dock2md interactions` but never reach Dock2MD's ranking machinery. Two feasibility investigations (forked, not implemented blind) preceded any code change, establishing: (1) `InteractionsEngine` never builds an `InteractionFingerprint` — it discards `records` immediately after writing them — but `run_engine.py`'s existing `_build_query_fingerprint` is a pure function of exactly the same `records` shape, directly reusable once relocated; (2) memory is not a scaling concern at the "100,000 compounds" scale the reviewer named (a fingerprint is tens of short strings, not a scoring-record-sized structure); (3) the real constraint is that ranking needs ONE representative pose per compound, and `InteractionsEngine`'s default (non-score-selection) code paths have no such concept — `pose: 1-3` there means "report all 3 as independent rows," so ranking can only cleanly attach to the score-selection pre-pass (`_run_with_score_selection`), which already resolves one `DockingScoreRecord` list per compound identity; (4) GOLD/Glide's engine-owned `ScoreDirection` already flows correctly into `ranking.metric_direction()` with zero engine-specific code — no compatibility blocker for either.

**Implementation, in the order the plan specified, tested after each step:**

1. **`ranking._build_query_fingerprint` → `ranking.build_query_fingerprint`** (module-level function, unchanged body, moved out of `run_engine.py`). Purely a relocation: `ranking.py` already imported `InteractionFingerprint`; gained `FeaturePolicy`/`canonical_feature_key` (from `fingerprint.py`, already a dependency elsewhere) and `ChemistryBasis` (from `utils.py` — checked first for a reverse circular import risk; none exists, `utils.py` does not import `ranking.py`). `run_engine.py` imports it back under its old private name (`build_query_fingerprint as _build_query_fingerprint`) — the one call site at its original line is byte-for-byte unchanged. Verified cosmetic, not behavioral, by running `test_rank_engine.py`/`test_ranking_metrics.py`/`test_ranking_strategies.py`/`test_multipose_analysis.py` (76 tests) plus the real-binary integration suite unmodified — all pass.

2. **`InteractionsWorkflowConfig`** (new, in `analysis_workflow_config.py`, not `utils.py`) — the existing-docking analog of `workflow_config.WorkflowConfig`, wrapping `InteractionsConfig` plus `ranking_spec`/`eligibility_expression`/`key_contacts`/`essential_residues`/`binding_site`/`reference_fingerprint`/`final_ranking_csv`. Not new fields directly on `InteractionsConfig`: `InteractionsConfig` lives in `utils.py`, which `ranking.py` now imports (step 1) — adding a `RankingSpec` field to `InteractionsConfig` would require `utils.py` to import `ranking.py` back, a circular import. Mirrors the `RunConfig`/`WorkflowConfig` split for the identical reason, not a new pattern. `__getattr__` delegates to the wrapped `InteractionsConfig`, so every one of the 64 pre-existing `load_existing_docking_config(...).poses`-style callers (all of `test_analysis_workflow_config.py`) kept working with zero test changes — confirmed by running the full file before writing a single new test.

3. **Ranking/requirements parsing reuses `workflow_config.py`'s own compile functions directly** (`_build_ranking`, `_compile_eligibility`, `_compile_essential_residue_predicates`, `_read_receptor_residue_index`, plus the `_BINDING_REQUIREMENTS_KEYS`/`_VALID_BINDING_REQUIREMENTS_MODES` constants) — imported, never re-implemented, the strongest form of "reuse, never duplicate" this codebase's dual-spelling discipline has established (stronger than DD-165's own "parallel-but-not-duplicated" functions, because there is no parallel copy at all here). This deliberately supersedes `test_existing_docking_config_is_independent_of_workflow_config`'s prior assertion of zero coupling — not silently broken: replaced with `test_existing_docking_config_reuses_but_never_duplicates_ranking_compile_functions`, which asserts the import exists AND that none of the three function names are locally redefined, preserving the real invariant that matters (one-way reuse, never a second implementation) while correcting the invariant that no longer held (zero coupling). `workflow_config.py`'s own `_TOP_LEVEL_KEYS`/schema is untouched — confirmed by `test_run_workflow_config_top_level_keys_unaffected` passing unmodified.

4. **`InteractionsEngine.__init__` gains `*, workflow: Optional[InteractionsWorkflowConfig] = None`**, mirroring `RunEngine.__init__`'s own `workflow` parameter exactly. `_process_one` now returns a new `ProcessOneResult` (`records`/`docking_score`/`heavy_atom_count`/`raw_scores`) on success instead of `None` — every existing early-return failure path is unchanged (`None`, exactly as before), and every caller that ignores the return value (`_run_single`/`_run_batch`, the two paths ranking never reaches) sees zero behavior change. `_run_with_score_selection` gains a second, independent representative-pose-resolution pass — deliberately independent from `select_records`'s own compound-mode collapsing, which picks by raw score direction, not necessarily the declared `ranking.primary_metric` (e.g. `gnina_score: cnnscore` execution default vs. a declared `primary_metric: cnn_affinity`) — using `ranking.select_pose_cohort`, the exact same function `run_engine.py` calls for `complex_generation.poses_per_compound`. `run()`'s dispatch condition gains `self._ranking_active` alongside `score_selection_active`, so `ranking.enabled: true` alone (no population `selection:` policy) still routes through the pre-pass, since that is the only place a representative pose is resolvable. New `_finalize_ranking`, near-identical to `RunEngine._finalize_ranking`, calls `rank_compounds`/`write_final_ranking_csv` — the same functions, same call shape (`rank_compounds` returns the ranked list alone; ineligible rows are the caller's own filter over the accumulated rows, a shape bug caught immediately by the first real end-to-end test run, fixed before any test was declared passing).

**The core convergence guarantee, stated precisely.** `interactions.csv` is unaffected by ranking being active — it still holds one row per literal pose `pose:` selected, exactly as before. `final_ranking.csv` collapses to one row per compound, chosen by `select_pose_cohort` from among those literal poses using the declared `primary_metric` — the identical function, identical selection semantics `run`'s `poses_per_compound` already uses. `binding_requirements`/`complex_requirements` gate `interaction_eligibility_pass` via the identical `requirement_expression.evaluate_expression_detailed` call `run_engine.py` makes. No second ranking implementation exists anywhere in this codebase after this addendum.

**Tests.** Real, end-to-end (no mocking of reconstruction or PLIP) integration tests in new `tests/integration/test_existing_docking_ranking.py`, against the committed CID 3152 fixture set (`cid3152_receptor`/`cid3152_docking`/`cid3152_ligand` — already used by `test_reconstruction_regression.py` without a docking binary, since PLIP itself needs none): full ranking end-to-end (asserts `interactions.csv` still holds all 3 selected literal poses while `final_ranking.csv` holds exactly one row, `final_rank == 1`), `binding_requirements` gating an ineligible compound out of `final_rank` while it stays in the CSV, ranking disabled producing no `final_ranking.csv` at all, and a convergence test constructing one `CompoundRankingRow` through the exact same `build_query_fingerprint`/`rank_compounds` calls both engines make and asserting the results agree. All 4 pass against real PLIP output. Full broader integration+regression suite (`tests/integration/`, `tests/regression/`, `-m "not slow"`) re-run: 128 passed, 8 failed (the same class of pre-existing environment gaps documented throughout this project — Meeko `mk_prepare_ligand.py` missing from PATH, PDB-ligand-reading fixtures, rDock's Open Babel dependency — none touching anything this addendum changed).

**Scope discipline maintained.** No change to any ranking metric's definition, no new scoring formula, no change to `workflow_advanced.yaml`'s own behavior (the one shared function relocation is verified cosmetic, not behavioral), no touch to `filtering.yaml`/`chembl.yaml`. The CLAUDE.md §5 infrastructure-freeze exception this addendum required was requested and explicitly granted before any `run_engine.py`/`interactions_engine.py` edit, not assumed.

Related: DD-165 (the design-language source this DD applies, and the precedent for the `null`-vs-absence verification discipline, the `enabled:false`-DD-127 policy, and the "verify a proposed field is a real choice before exposing it" discipline that caught `mode`), DD-053 (Part A/B — the original minimal-architecture existing-docking loader and shared pose-expression parser this DD extends, never re-architects), DD-131 (`run`'s `keep_complexes` tri-state, explicitly NOT reproduced here since `InteractionsConfig`'s fields don't support it), DD-024 (the streaming-pipeline constraint that makes population-aware selection exclusive to this path).

Related (addendum): the two feasibility-audit forks this addendum is built on (not separately numbered — their findings are fully absorbed into the implementation notes above), DD-134 (`select_pose_cohort`'s own origin, the cohort-selection mechanism this addendum reuses unchanged for a second caller), DD-050 §8 (representative-pose selection, the concept `select_pose_cohort` generalizes and this addendum now shares across both engines), DD-074A/DD-074B (`binding_requirements`/`complex_requirements`/`eligibility` — reused via the same compile functions, never reopened), DD-053 (this module's own "reuse, never duplicate" founding discipline, now applied at its strongest to date).

**DD-166 addendum 2 — ranking-section visual symmetry corrected; GOLD/Glide/AutoDock4 score audit made explicit, not merely asserted.** The prior addendum's `ranking:` template block, despite reusing the canonical parser correctly, was a *visually reduced* copy of `workflow_advanced.yaml`'s own ranking section (2 active metrics + a prose "Also available" list, vs. `workflow_advanced.yaml`'s 4 active metrics + the identical prose list) — the same DD-165 "don't hide a real capability behind a comment" lesson this whole file family was built on, missed on a re-application. Also, the claim that GOLD/Glide's richer score metadata is "audit-only" had been *stated* twice without being *shown* — the user correctly pushed back a third time that this was insufficient.

**The audit, this time performed and shown, not asserted:** traced `gold_parser.py`, `glide_parser.py`, and `autodock4_parser.py` directly. GOLD: exactly one real fitness score per file, auto-discovered from whichever `Gold.<X>.Fitness` tag the file itself declares (`gold_parser.py:111,163,173,239`) — more than one such tag in one file/group is a hard parse error, confirming there is no *choice* to expose, only auto-discovery; other groups' fitness tags land in `raw_scores` as cross-file audit context, never a same-file alternative. Glide: `r_i_docking_score` (`glide_parser.py:129`) is the preferred, more complete score — by Schrodinger's own documentation it equals `gscore + Epik state penalty (+ strain correction if enabled)`; `r_i_glide_gscore` (`glide_parser.py:130`) is used only as a fallback when `docking_score` is absent from the file, not a second independently meaningful metric — the two happened to match in every sampled fixture only because that fixture's state penalty was 0.0, not because they are definitionally identical. AutoDock4: "Estimated Free Energy of Binding" (`autodock4_parser.py:97`) is the one real, rankable score; intermolecular/internal/torsional energy terms (`autodock4_parser.py:106-110`) are captured into `raw_scores` with the same explicit "never used for ranking" comment GNINA's non-primary terms already carry. **Conclusion confirmed, now with file:line evidence: GNINA is the only supported engine with more than one genuinely selectable, independently meaningful score** (`cnn_score`/`cnn_affinity`/`minimized_affinity`, each with its own real `gnina_score` selector) — every other engine has exactly one native score, with any additional captured terms explicitly audit-only by the parser's own design, not by an omission in this DD. No `gold_score`/`glide_score` field was invented, because none would control anything real.

**Template fix.** `workflow_existing_docking.yaml`'s `ranking:` section is now a byte-level structural mirror of `workflow_advanced.yaml`'s: same 4 active metrics (`docking_score`/`hydrogen_bonds`/`important_residue_coverage`/`binding_site_coverage`, same weights), the identical "Also available" comment block, the identical `[OFF] interaction_similarity`/`reference_compound` blocks, the identical `important_residues`/`binding_site` example blocks. `ranking.enabled` changed from `false` to `true`, matching `workflow_advanced.yaml`'s own choice exactly — ranking is not one of DD-127's target-specific gates (`score_gate`/`binding_requirements`/`complex_requirements` are; `workflow_advanced.yaml`'s own ranking ships active despite naming example target-specific residues, and this template now follows that same precedent rather than inventing a stricter one). The GOLD/Glide/AutoDock4 finding is now stated directly in the template itself, next to `gnina_score:` and again inside the `ranking.primary_metric` comment, not left for a reader to infer from source or take on faith from a DD entry alone.

**Verification.** `effective_configuration`-equivalent check: the redesigned template's resolved `RankingSpec` (`strategy=weighted_rank_sum`, `metrics=(docking_score, hydrogen_bonds, important_residue_coverage, binding_site_coverage)`, `weights=(0.4, 0.2, 0.2, 0.2)`) matches `workflow_advanced.yaml`'s own resolved spec on every field. `test_shipped_existing_docking_template_parses` updated (not silently broken) to assert the new active-ranking-by-default state with an explicit comment explaining the DD-127-policy reasoning, exactly as the prior addendum's `selection.enabled` change was documented. All 4 real end-to-end tests in `test_existing_docking_ranking.py` re-run unmodified and still pass (their own explicit configs, not the template, so unaffected by the template default flip). Full `tests/unit -m "not slow"` and the real-binary integration suite re-run to confirm zero regressions.

Related (addendum 2): DD-165 (the "visible YAML, not a comment" principle this addendum re-applies after a first-pass miss), DD-127 (confirms ranking itself is not a target-specific gate, unlike the three sections that are), the two source-audit passes above (gold_parser.py/glide_parser.py/autodock4_parser.py, now cited directly rather than summarized).

**DD-166 addendum 3 — full A–F scoring audit re-run against external authoritative documentation, not just source; two corrections found, zero parser/ranking changes needed.** Addendum 2's audit traced Dock2MD's own parsers but never checked them against the docking engines' own documentation — the user asked for exactly that (GOLD's CCDC user guide, Schrodinger's Glide docs, AutoDock4's scoring model) across all seven supported engines (GOLD/Glide/AutoDock4/GNINA/Vina/Smina/rDock), distinguishing engine scoring functions (A) from output score terms (B), Dock2MD's parsed fields (C), scientifically rankable scores (D), audit-only metadata (E), and anything needing new parser support (F).

**Findings.** GOLD (CCDC docs): the fitness function (GoldScore/ChemScore/ASP/ChemPLP) is chosen at docking-run time, and GOLD's own output tags the score with the function actually used (e.g. `Gold.PLP.Fitness`) — the field name already encodes the run's choice, so `gold_parser.py`'s auto-discovery of whichever single `Gold.<X>.Fitness` tag is present is scientifically correct as designed, not a missed selection mechanism (category A/B collapse into one field by construction; no F). AutoDock4 (AutoDock4 user guide): vdW/H-bond/electrostatic/desolvation/torsional-entropy terms are documented as weighted components summed into the one composite "Estimated Free Energy of Binding" — components (B/E), never alternative scoring functions (A); current design (primary ranked, components audit-only in `raw_scores`) is correct. GNINA: CNN score/CNN affinity/minimized (Vina-based) affinity confirmed architecturally distinct computations (classifier network / regression network / physics-based force field respectively), not decomposed terms of one function — confirms the existing multi-score treatment is the one genuine case. Vina/Smina/rDock: single native score per pose, no alternative scoring function exposed at the output-parsing level, confirmed against each tool's own scoring documentation.

**The one real correction (Glide, category D nuance): `r_i_docking_score` is not merely "equal to" `r_i_glide_gscore`.** Per Schrodinger's own KB documentation, `docking_score = gscore + Epik state penalty (+ strain correction if enabled)` — they differ whenever either correction is non-zero. Addendum 2's own template comment and DD text overstated this as "empirically identical... not a second metric," which was only true of the specific sampled fixture (state penalty = 0.0 in every entry), not a general property. `glide_parser.py`'s own module docstring (lines 25-33) was already worded correctly (states the fixture-specific sample fact, not a universal claim) and needed no change; the overstated claim existed only in this DD's own addendum-2 text and in the template's `ranking.primary_metric` comment — both corrected in place. No behavior change: `r_i_docking_score` was already preferred with `r_i_glide_gscore` as fallback-when-absent, which matches Schrodinger's own recommendation exactly.

**Bottom line.** No parser or `ranking.py` vocabulary change was warranted by this pass — GNINA remains the only engine with more than one genuinely independent, user-selectable score, now confirmed against both source and each engine's own authoritative documentation rather than source alone. The other actionable finding was the missing `dock2md fingerprint` cross-reference on the existing-docking path: `workflow_advanced.yaml` already carried a "NEXT STEP: INTERACTION FINGERPRINT ANALYSIS" block after `output:`, `workflow_existing_docking.yaml` did not, despite both paths writing `interactions.csv`/`interactions.summary.csv` through the identical `InteractionDatasetWriter` (confirmed by source: both `interactions_engine.py` and `run_engine.py` import and call the same class) — added as a byte-identical block. Also confirmed and left alone as genuine (not missing) architectural asymmetry: `InteractionsEngine` has no `workers`/`resume`/parallel-execution machinery at all (grepped clean) and no `interactions.enabled` dock-only-run equivalent (the command's sole purpose already *is* interaction analysis) — `workflow_existing_docking.yaml` correctly has no `execution:` section and no `interactions.enabled` switch, not an omission to fix.

Related (addendum 3): addendum 2 (the source-only audit this pass extends to external documentation and where the one wording correction was found), DD-165 (the fingerprint cross-reference block this addendum mirrors byte-for-byte from `workflow_advanced.yaml`).

## DD-167 — [IMPLEMENTED] `enabled:` mode blocks for MD `input:` and `force_field:`, merging CGenFF and CHARMM into one family

**Status: IMPLEMENTED, 2026-08-12.** A public-config-API vocabulary
change, backward compatible permanently. No default, no resolved
behavior, and no frozen file changed: all four shipped templates resolve
to a byte-identical `MDWorkflowConfig` and `ExecutionPolicy` plan through
the new spelling, verified field-by-field against a pre-change snapshot
with the comparator itself negative-controlled.

### The problem

The MD YAML expressed one decision — "what am I feeding this run" —
across five unrelated top-level keys. `complex:` meant one shape,
`receptor:` + `ligand.docked_complex` another, `system.mode: apo` a
third, `charmm_gui:` a fourth. Which one was active could only be worked
out by noticing which keys happened to be present. `force_field.family:`
had the same problem one level down: an enum whose companion keys sat
beside it rather than under it, so `str_path`/`mol2_path`/`offxml`/
`acpype_bin` were all visible at once while at most one group applied.

This is the mutually-exclusive-shape problem `docking.box`'s four modes
already solved with `enabled:` blocks in `workflow_advanced.yaml`. The MD
config had the same problem and a worse answer.

`enabled:` here is a **real** switch under
`docs/YAML_DESIGN_PRINCIPLES.md` principle 2, not one invented for
syntax highlighting: each mode carries its own companion keys, and no
existing field already encodes "this mode is the active one."

### The merge: `CGenFF` and `CHARMM` were never two force fields

The old schema exposed four families. Two of them are the same one.
`force_field_policy.py`'s `CGenFF` and `CHARMM` entries are field-for-field
identical — `charmm36-feb2026_cgenff-5.0`, TIP3P, Force-switch,
`rvdw_switch_nm` 1.0, cutoff 1.2 nm — and the module's own comment says
so: "the SAME underlying CHARMM36/CGenFF science ... just a different
Dock2MD-internal pipeline." On GROMACS the distinction does not even
survive to execution: `md_run_orchestrator.normalize_charmm_gui_for_gromacs`
rewrites a CHARMM-GUI project into exactly the CGenFF input shape, and
"the general else branch then runs completely unmodified, never learning
a CHARMM-GUI directory was involved."

Making the user choose between them leaked Dock2MD's internal plumbing
into their config. The new vocabulary has one `charmm36:` block, and the
**provenance route follows from which input mode is enabled** — stated
once, never twice:

| enabled input mode | route | internal family | engines |
|---|---|---|---|
| `complex` / `receptor_and_pose` | you supply `.str` + `.mol2` | `CGenFF` | gromacs |
| `charmm_gui` | the job supplies parameters *and* structures | `CHARMM` | gromacs, openmm |

Restating `str`/`mol2`/`resname` under `charmm36:` while the CHARMM-GUI
mode is enabled is a hard error, not a harmless duplicate — the job
already supplies them.

### The new spelling

```yaml
force_field:
  gaff2:      {enabled: true,  acpype_bin: null}
  charmm36:   {enabled: false, str: ..., mol2: ..., resname: ..., ff_dir: ...}
  openff:     {enabled: false, offxml: openff-2.2.0.offxml}

input:
  complex:            {enabled: true,  file:, identifier:, reference:, resname:, ...}
  apo:                {enabled: false, receptor:, identifier:}
  receptor_and_pose:  {enabled: false, receptor:, pose:, identifier:, reference:, ...}
  charmm_gui:         {enabled: false, directory:, identifier:, ligand_resname:}
```

Ligand identification moved *into* the input mode that owns it, rather
than living in a separate `ligand:` section: the ligand is part of the
input, and `resname` is only meaningful for the modes where
auto-detection applies.

### Implementation: normalization, not a second parser

`_normalize_dd167_vocabulary` rewrites a new-spelling document into the
pre-DD-167 shape before any other key is read, so exactly one validation
path exists. Two parsers would drift; this cannot. It is the same
reasoning that makes `normalize_charmm_gui_for_gromacs` a preprocessing
layer rather than a second execution branch.

For a document not using the new spelling the function returns the
document unchanged, byte-identical — which is what makes the
compatibility permanent rather than a deprecation window (principle 5).

### Compatibility rules

- Every pre-DD-167 spelling parses forever. Proven by
  `test_old_and_new_spellings_resolve_to_the_same_config`, which resolves
  the same intended configuration both ways and asserts the resolved
  objects match field for field, across four input shapes.
- Mixing the two spellings in one document is a hard, clearly-worded
  error ("define it in exactly one place"), never a merge or a
  last-one-wins.
- `enabled` must be a real YAML boolean. `enabled: "true"` is refused
  rather than silently accepted as truthy — the ambiguity this
  vocabulary exists to remove.
- Exactly one mode per block, enforced in both directions (none enabled,
  more than one enabled).
- A missing required key is reported under its **new** name
  (`input.complex.reference`), not its internal translation.

### Not included

- No Protocol v2 key in any shipped template; v2 remains experimental
  (CLAUDE.md §5).
- `force_field.resname` stays required and is NOT inferred from the
  `.str` — investigated and rejected, see DN-005.
- `cgenff_backend._find_resi_token`'s multi-`RESI` defect is recorded in
  DN-005, deliberately not fixed here.

### DD-167 amendment (2026-08-12) — placement, naming, and the derived identifier

Three corrections after review of the first implementation. All are
vocabulary/UX changes; none alters resolved behavior except the one
identifier change recorded at the end.

**1. `.str`/`.mol2` moved from `force_field.charmm36` into the input
mode.** They are files the user supplies describing their own molecule —
the same category as `file`/`reference`/`directory`. The CHARMM-GUI job
directory is the *other* route to exactly these parameters and was
always an input, so keeping the two routes in different sections was
incoherent. Supplying them while a non-`charmm36` force field is enabled
is now a hard error rather than silently ignored.

**2. `force_field.charmm36.resname` renamed to `ligand_name`.** `resname`
already meant something unrelated one block away: `input.<mode>.resname`
selects *which residue is the ligand*, while this value is the clean 1-4
alphanumeric name Dock2MD *renames CGenFF's output to*, and is expected
to differ from the identifier inside the supplied files (DN-005). Same
word, two unrelated meanings, one screen apart.

It stays under `force_field` rather than becoming a general
`ligand.name`, on source-traced evidence: `ACPYPEBackend` and
`OpenFFBackend` have no such parameter at all — only `CGenFFBackend`
takes it, and only because the external `cgenff_charmm2gmx.py` derives
its output filenames from an arbitrary token in the `.str`. It is a
workaround for one tool's filename behavior, not a Dock2MD-wide ligand
identity. Promoting it would imply all three families use it and would
create a requirement in one section conditional on another.

The old `resname` spelling parses forever; supplying both is a hard
"define it in exactly one place" error.

**3. `input.<mode>.identifier` is now optional in every mode.** It is a
bookkeeping label — the ledger's `compound_id`, the resume key, the
provenance and manifest name. Source-traced: it **never** constructs a
filesystem path, and the ledger it keys is workspace-scoped
(`replica_spec.workspace / "md.ledger.csv"`), so it cannot collide across
runs that do not already share a workspace — and two systems sharing one
workspace already clobber `prep/`, `param/` and `sim/` regardless. There
is therefore no safety argument for demanding it.

When omitted it is derived: ligand-bearing modes fall back to `LIG` (the
Quick MD CLI's existing default); ligand-free modes take the stem of the
input they were given, so `carbonic_anhydrase.pdb` names the run
`carbonic_anhydrase`. Deliberately *not* a fixed `apo` string, which
would give every apo run one ledger identity. An explicit value always
wins.

This is **not** the case DN-005 rejected. That value is written into
topology and coordinate files under a 1-4 alphanumeric constraint and can
corrupt a multi-hour run; this one is a label that cannot change a
result. `ligand_name` is deliberately **not** derived from `identifier` —
`identifier` carries no such format constraint, so `my_ligand` would fail
confusingly at parameterization time.

`input.apo` now takes `file:` rather than `receptor:`, matching
`input.complex.file` (`receptor:` is still accepted).

**One intentional resolved-config change.** `md_apo.yaml` no longer
states an identifier, so it resolves to `receptor` (the stem of its
placeholder `receptor.pdb`) instead of the former hardcoded
`my_receptor_apo`. This is the point of the change — a user dropping in
their own file gets their own name with nothing to configure. Every other
resolved value across all four templates is byte-identical to the
pre-DD-167 baseline.

## DD-168 — [IMPLEMENTED] Input modes are file sets, and a CGenFF run needs no reference `.sdf`

**Status: IMPLEMENTED, 2026-08-12.** Builds on DD-167. No default or
scientific-parameter change; the four shipped templates resolve
identically to the pre-DD-167 baseline apart from the one intentional
`md_apo` identifier change already recorded in DD-167's amendment.

### Input modes are complete file sets

DD-167's first pass had one `complex` mode with `.str`/`.mol2` as
optional extras hanging off it. That hid the actual question a user is
answering, which is "**which files do I have?**" The modes are now the
real, distinct file sets the machinery consumes:

| Mode | Files | Force field | Engines |
|---|---|---|---|
| `complex` | `complex.pdb` + `reference.sdf` | gaff2, openff | gromacs, openmm |
| `complex_cgenff` | `complex.pdb` + `.str` + `.mol2` | charmm36 | gromacs |
| `receptor_and_pose` | `receptor.pdb` + `pose.pdb` + `reference.sdf` | gaff2, openff | gromacs, openmm |
| `receptor_and_pose_cgenff` | the above + `.str` + `.mol2` | charmm36 | gromacs |
| `charmm_gui` | the job directory | charmm36 | gromacs, openmm |

Apo deliberately keeps ONE mode: its input is fixed at a single receptor
file, and the force-field block carries the only real choice, so a
`apo_cgenff` variant would differ in nothing a user supplies.

Enabling `charmm36` alongside a mode that carries no parameter files is
now refused with an error naming the mode that does.

### WITHDRAWN — making the reference `.sdf` optional for CGenFF

This entry originally made `ligand.reference` optional when
`force_field.family == "CGenFF"`, treating the CGenFF `.mol2` as the
authoritative bond-order template on the reasoning that CGenFF had
already consumed it and it carries declared bond orders and explicit
hydrogens. **That change has been withdrawn. An independent reference
`.sdf` is required for every force-field family, as it was before.**

It was withdrawn because the safety property this entry claimed was never
implemented. The original text asserted that dropping the SDF *improved*
the cross-check, "effectively comparing the parameter files against the
complex actually being simulated." It does not. The only comparison in
that path is `CGenFFBackend.parameterize`'s heavy-atom count check
against `rdkit_mol` — and once the `.mol2` becomes the restoration
template, `rdkit_mol` is *derived from* the `.mol2`, so that check
compares the file to itself. It is circular, and it runs after
restoration in any case. **A statement of a safety guarantee that does
not exist is worse than an unfinished feature**, so it is corrected here
rather than quietly dropped.

The counterexample is real, reproduced against committed fixtures through
the unmodified production path (`restore_ligand_chemistry_from_complex`,
reached from `md_run_orchestrator._load_docked_mol`). For donepezil
(PubChem CID 3152) the project holds both an SDF and a real,
externally-obtained CGenFF `.mol2` **of the same compound** — and they
encode different protonation states:

    SDF   28 heavy atoms, formal charge  0   ...CC1CCN(Cc3ccccc3)CC1)C2
    MOL2  28 heavy atoms, formal charge +1   ...CC1CC[N+](Cc3ccccc3)CC1)C2

Not an RDKit parsing artifact: atom `N1` is typed `N.4` in the `.mol2`
text itself — SYBYL's own designation for a positively charged sp3
nitrogen. This is ordinary practice, not a broken file: a CGenFF
submission is often prepared at the physiologically relevant protonation
state while a docking-input SDF is not.

Against the real docked complex, the SDF route restores correctly
(charge 0, 28 atoms) and the `.mol2` route raises
`AssignBondOrdersFromTemplate: ValueError: No matching found`. The loud
crash is the *fortunate* case. The unfortunate one is a charge or
protonation difference that still permits a substructure match — there
the wrong net charge would propagate silently into parameterization and
topology, which is precisely the "silently wrong multi-hour run" this
entry's own text worried about for geometry perception (DD-113) while
failing to consider it for this format substitution.

### What a future attempt would have to establish

Optional-reference support remains a legitimate design problem, not a
rejected idea. The obstacle is that **the `.mol2` cannot serve as both
the artifact under validation and the independent reference validating
it.** A future entry would need an actual consistency check between the
supplied parameter files and the ligand present in the docked complex,
covering at minimum heavy-atom identity and connectivity, bond-order
compatibility, an explicit formal-charge/protonation comparison, and
unambiguous atom correspondence — failing loudly *before* parameterization
rather than after, and recording the resolved protonation state in
provenance. Whether a deliberate docking-vs-parameterization protonation
difference should then be expressible as an explicit, recorded user
override is a separate question, and one worth settling only after the
strict default exists.

### Still explicitly not geometry perception

Worth keeping distinct even now that the `.mol2` route is withdrawn,
because the two are easily conflated. DD-113's
`restore_ligand_chemistry_from_complex_via_geometry` *perceives* chemistry
from 3D coordinates; the withdrawn `.mol2` route read **declared** bond
orders from a file. Both were unsafe here, but for different reasons —
the `.mol2` route because nothing validated it against the complex, and
geometry perception because coordinates alone cannot resolve
protonation/tautomer state or a near-planar stereocentre. Geometry
perception remains unavailable to `md run` (DN-006) and would need its own
decision; it must not be reached for by analogy to this withdrawal.

## DD-169 — [IMPLEMENTED] Resolve the CGenFF converter from a directory, not just an exact filename

**Status: IMPLEMENTED, 2026-08-12.** Additive; no default, schema, or
scientific behavior change. Generic external-binary resolution is
untouched.

### The friction

`force_field.cgenff_charmm2gmx_script` accepted only a path to the `.py`
file, or the exact string `cgenff_charmm2gmx.py` on `PATH`. Both are
awkward for the way the tool is actually distributed: it is a **separate
Lemkul Lab repository** (`github.com/Lemkul-Lab/cgenff_charmm2gmx`), so
users *clone* it — which puts nothing on `PATH` and leaves them holding a
directory. Meanwhile the historical MacKerell distribution used variant
filenames (`cgenff_charmm2gmx_py3_nx2.py` and friends), which the `PATH`
lookup would never find. So the common case required knowing an exact
filename for a file the user had just downloaded.

Nothing about this was unsafe — it was avoidable work.

### What it accepts now

1. No value → `PATH`, canonical name. (unchanged)
2. A **file** → that file, under any name. Explicitly naming a legacy
   variant is allowed: that is a user's choice, not a guess.
3. A **directory** → the canonical `cgenff_charmm2gmx.py` inside it;
   failing that, exactly one script in `legacy_scripts/`.

`~` and environment variables are expanded first, since a hand-written
config routinely contains them.

**Legacy variants are never guessed between.** They target different
Python/NetworkX generations, so selecting by filename could produce an
import-time failure that looks like a Dock2MD bug. When the canonical
script is absent and several legacy candidates exist, resolution refuses
and lists them. A canonical script sitting *beside* `legacy_scripts/` is
the normal upstream layout and is not treated as ambiguous — the
canonical one wins outright.

Implemented as a CGenFF-specific narrowing step that reduces an override
to a concrete file and then hands it to the same shared `resolve_binary`
policy every other external tool uses. `resolve_binary` itself is
unchanged, so no other tool's resolution semantics moved.

### Provenance improvement

The converter's own `check_versions()` prints the two CGenFF versions it
compared — one from the user's `.str`, one from the force-field port.
Dock2MD previously captured only the mismatch *boolean*; it now records
the **numbers**, plus which converter file actually ran, in the exported
topology's `exporter_tool_identity`.

`exporter_tool_version` remains `"unknown"`, deliberately. Verified
against the real script: it defines no `__version__`, prints no version
banner, and its `pyproject.toml` carries a placeholder (`version =
"0.1.0"`, `description = "Add your description here"`) that would be
misleading to record as a release identity. A git commit exists only if
the user cloned rather than downloaded. Recording `"unknown"` is the
honest answer, and DD-073 already chose it.

### Also audited, and empty

The converter exposes **no configuration surface**: exactly four
positional arguments and no flags (`if len(sys.argv) != 5`). There is no
hidden converter option Dock2MD could expose, so none was invented.

### Documentation

`docs/MD_CHARMM36_CGENFF_WORKFLOW.md` now separates the three external
components — CGenFF/ParamChem (parameters, MacKerell/SilcsBio), the
CHARMM36 GROMACS port (`ff_dir`, MacKerell), and the converter (Lemkul
Lab) — with the authoritative source for each, and states that the
converter is **not** inside the force-field port. That last point was
verified against a real port directory, and an earlier template comment
of mine had it wrong.
## DD-170 — [IMPLEMENTED] Shipped templates must not run unedited: the `***` placeholder guard

**Status: IMPLEMENTED, 2026-08-12.** Prompted by an external review of the
docking templates and by DN-007, which recorded the pattern without fixing
it. No scientific default changed.

### The problem

Several shipped templates carried illustrative **biology in their active
configuration**, not commented out:

- `workflow_advanced.yaml` and `workflow_existing_docking.yaml` ranked
  with `important_residues: A:GLU166, A:HIS57` and a `binding_site` of
  `A:LEU84/A:VAL111/A:MET102`, under `ranking.enabled: true` with both
  residue-based metrics weighted 0.20.
- `chembl.yaml` shipped `target.chembl_id: CHEMBL220` live, so an
  unedited run really did retrieve acetylcholinesterase data.

A user copying one and editing only the obvious fields (receptor,
ligands) got either a validation failure on residues their structure does
not contain, or — worse — a **successful run ranked by contacts that mean
nothing for their target**. Silent and scientific: the failure mode this
project works hardest to avoid.

### Why not just comment them out

Commenting hides real capability, against
`docs/YAML_DESIGN_PRINCIPLES.md` principle 1, and the same argument that
made `cgenff_charmm2gmx_script` a visible `null` rather than a `#` line
applies here. The values stay **visible and unrunnable** instead.

### The convention

`***` inside a string marks a placeholder. Deliberately not a plausible
residue, accession or path, and greppable.

**It must never START an unquoted YAML scalar.** `*` opens an alias, so
`key: ***` and `reference: ***.sdf` raise `ScannerError: while scanning
an alias` — a parser error that tells the user nothing about what they
forgot to edit. Verified directly rather than assumed. Every shipped use
is prefixed (`A:***`, `CHEMBL***`), which parses cleanly, and
`test_no_shipped_template_starts_a_scalar_with_the_sentinel` enforces
that across every template.

Detection is substring-based on the sentinel only. A lone `*` is NOT a
placeholder: it is legal inside real values (glob-ish filenames, SMARTS
patterns), and a guard that fired on those would be worse than none.

### Where it runs

`template_placeholders.reject_placeholders` is called immediately after
parsing, ahead of all validation, in **four** loaders: `workflow_config`,
its filter-config loader, `chembl_config`, and `analysis_workflow_config`.

That last one matters: without it, an unedited
`workflow_existing_docking.yaml` failed with `malformed residue selector`
from the residue validator instead of the actionable message. The guard
running *first* is the whole point — an unedited template costs a second,
not a ChEMBL round trip or a docking run.

Every offending path is reported at once, so a user fixes them in one
pass:

```
4 placeholder(s):
  ranking.important_residues[0].residue: A:***
  ranking.binding_site.residues[0]: A:***
  ...
```

### `workflow_property_ranking.yaml` removed

Its stated purpose was reusable cross-target scientific policy, yet it
shipped target-specific residues — contradicting itself. Both halves are
now covered better elsewhere: chemical policy by `filtering.yaml` via
`--filter-config` (DD-160/DD-163), ranking policy by
`workflow_advanced.yaml` for a fresh run or
`workflow_existing_docking.yaml` for docking output from elsewhere.

Confirmed safe to remove by tracing: it was never a `dock2md init
--template` choice (`TEMPLATE_NAMES` has only minimal/standard/advanced),
and no test referenced it. Only `docs/USAGE.md` needed updating; the
`DESIGN_DECISIONS`/audit mentions are append-only history and were left
alone.

### Tests

Fifteen new, covering detection at depth, the lone-`*` counter-case, the
singular/plural message, that the three affected templates are refused
unedited, that `workflow_minimal`/`workflow_standard` are NOT, and the
YAML-alias rule. Five existing suites now substitute real values before
loading a template — the same pattern they already used for real
receptor/ligand paths — so they still prove the templates parse.

### Not addressed here

DN-007's smaller items remain open: `workflow_minimal.yaml`'s unlabelled
implicit centroid box, the two competing property-filter entry points,
and `execution_hpc_slurm.yaml`'s GPU-by-default profile.
## DD-171 — [IMPLEMENTED] `reference:` is a designated chemistry source, not a file format

Status updated 2026-10-11: [PROPOSED] -> [IMPLEMENTED]. PR #18 (2026-08-13) merged the `reference:` designated-chemistry-source reader; src/dock2md/ligand_chemistry_restoration.py (DD-171 block), md_workflow_config.py, tests/unit/test_dd171_reference_chemistry_source.py on origin/main. The body already said IMPLEMENTED; only the title token was stale.

**Status: IMPLEMENTED, 2026-08-13.** Approved at revision 2 after review;
implemented against exactly the tests specified below. Written following DD-168's withdrawal and a read-only audit
which established that the question DD-168 got wrong was *provenance*,
not *format*.

### What DD-168 got wrong, precisely

DD-168 made `ligand.reference` optional for CGenFF and silently promoted
the user's `mol2:` parameterization input to serve as the chemistry
template. It was withdrawn: the CGenFF `.mol2` and the reference `.sdf`
for the same compound (donepezil, CID 3152) encode **different protonation
states** (`N.4`, +1, versus neutral), and nothing validated one against
the other.

The mistake was not "MOL2 is an unsuitable format." It was **"Dock2MD
decided, on the user's behalf, which of their files was authoritative."**
Everything below is built on that distinction.

### Two findings that constrain the design

**1. Every existing MD route already has an independent chemistry
reference — including CHARMM-GUI.** This was the strongest argument
*against* requiring one, and it does not survive checking.
`normalize_charmm_gui_for_gromacs` sets
`reference_ligand_path=project.ligand_sdf`, and a CHARMM-GUI job directory
**must** contain exactly one `.sdf` in its ligand folder or loading fails
with a missing-file error. `charmm_gui_project.py` states the role split
outright:

- `ligand_sdf` — *"chemically-complete ligand bond-order reference"*
- `ligand_mol2` — *"ligand coordinates in the format
  `cgenff_charmm2gmx.py` itself reads"*

CHARMM-GUI therefore does not show that a reference is unnecessary. It
shows that a reference can be **auto-discovered** rather than typed.
Nothing in Dock2MD currently runs complex-mode MD without one.

**2. The complex cannot validate protonation, so a reference can never be
inferred.** A PDB carries coordinates, atom names and residue names — no
bond orders, no formal charges, no protonation or tautomer state. That
absence is why chemistry restoration exists at all. A `.mol2`-versus-complex
consistency check could establish heavy-atom count, connectivity and
geometry, but **provably not** the property that differed in CID 3152.

"Promote the `.mol2` automatically, but validate it" is therefore not
merely unimplemented — it is unachievable. The missing information is not
in the complex to begin with.

---

## Rule 1 — `reference:` is required, and always user-designated

`reference:` remains **required** for every complex-based route. It is the
**user-designated, chemically complete ligand reference**, used to restore
bond orders, aromaticity and formal charge onto the ligand coordinates
found in the complex.

**"Chemically complete" is defined narrowly, and deliberately:**

> a representation carrying sufficient chemical information for Dock2MD to
> reconstruct the ligand's intended molecular graph and the chemical
> properties the downstream reconstruction and parameterization path
> requires.

It does **not** mean, and must never be read as meaning, that the
representation is biologically correct — that its protonation state,
tautomer, stereochemistry or formal charge is the right one for the
target. Dock2MD cannot establish any of those from the complex
(finding 2). "Complete" here is a statement about *information content*,
not about *scientific correctness*.

## Rule 2 — never infer a reference

**No parameterization input is ever automatically promoted to
`reference:`.** Not `mol2:`, not `str:`, not any future input. This is a
first-class rule of this entry, not a consequence of one.

These two configurations are deliberately different, and the second
**must fail**:

```yaml
# Valid -- the user has declared which file defines the chemistry.
input:
  complex_cgenff:
    file: complex.pdb
    mol2: ligand.mol2
    str: ligand.str
    reference: ligand.mol2

# INVALID -- a mol2 is present, but nothing was designated.
input:
  complex_cgenff:
    file: complex.pdb
    mol2: ligand.mol2
    str: ligand.str
    # reference omitted -> refused
```

Rule 2 is what makes Rule 3 safe. Widening formats without it would
reintroduce DD-168 through a different door.

## Rule 3 — the accepted formats are extensible

`reference:` is not an SDF-only field. See "Format status" below for what
is established versus candidate.

---

## What `reference:` guarantees — and what it does not

> `reference:` supplies the chemical representation Dock2MD treats as
> authoritative. Its protonation state, formal charge, tautomer, bond
> orders, aromaticity and stereochemistry are **preserved**, not
> scientifically corrected.
>
> Dock2MD does **not** determine whether the designated protonation state,
> tautomer, charge or stereochemistry is appropriate for the target. It
> cannot: the complex does not carry that information (finding 2).

The responsibility split, stated so a future reader cannot mistake it:

| Party | Responsibility |
|---|---|
| User | "I explicitly designate this molecule as the chemistry I want simulated." |
| Dock2MD | "I will preserve that chemistry faithfully, and refuse if I cannot map it safely onto the complex." |

This is a deliberately strong boundary. It is also the only defensible
one, given that the CID 3152 case proves a protonation state cannot be
checked against a PDB.

---

## Format status

**Nothing here is a promise of support.** A format is advertised only
after it passes the acceptance criteria below.

| Format | Status | Reader | Evidence |
|---|---|---|---|
| `.sdf` | **Supported** | `Chem.SDMolSupplier` | established path, behaviourally unchanged |
| `.mol2` | **Supported** | `Chem.MolFromMol2File` | earned — see the acceptance run below |
| `.mol` | **Supported** | `Chem.MolFromMolFile` | earned — see the acceptance run below |

### Acceptance run — measured, per format

Run against the committed CID 3152 fixtures. A same-species `.mol2` was
added (`tests/fixtures/cid3152/cid3152_ligand.mol2`) so criterion 9 tests
the *format* rather than a species difference — the CGenFF `.mol2` used in
DD-168's counterexample is a genuinely different protonation state, and
pairing it with a neutral complex would have measured the wrong thing.

| | `.sdf` | `.mol` | `.mol2` |
|---|---|---|---|
| heavy atoms | 28 | 28 | 28 |
| bonds | 31 | 31 | 31 |
| aromatic atoms | 12 | 12 | 12 |
| formal charge | 0 | 0 | 0 |
| stereocentres | (6, R) | (6, R) | (6, R) |
| maps onto the complex | yes | yes | yes |
| unsupported/unreadable refused | yes | yes | yes |

All three agree on every property Dock2MD relies on, and all three restore
onto the real docked complex identically. `.mol2` and `.mol` are therefore
advertised — on measured evidence, not on "RDKit can read it".

The earlier one-compound caveat stands as a *scope* statement: this is one
molecule, and MOL2's known weaknesses (SYBYL `ar` kekulisation, no declared
chirality flag) are real. What the run establishes is that the format is
viable as a designated reference, not that every MOL2 in existence will
parse.

The wording that matters:

> A MOL2 can serve as an explicitly designated chemistry source **if its
> parsed representation satisfies the same validation requirements** as
> any other format.

Not "MOL2 is chemically equivalent to SDF." It is not, in general.

### Evidence so far, and its limits

Measured on the real CID 3152 pair rather than assumed: reading the CGenFF
`.mol2` through RDKit recovers aromaticity and stereochemistry identically
to the SDF —

    SDF   COc1cc2c(cc1OC)C(=O)[C@H](CC1CCN(Cc3ccccc3)CC1)C2
    MOL2  COc1cc2c(cc1OC)C(=O)[C@H](CC1CC[N+](Cc3ccccc3)CC1)C2

They differ *only* in the protonation that genuinely differs between the
files. Lowercase aromatic carbons and the `[C@H]` stereocentre are both
perceived correctly from the `.mol2`.

**This is one compound. It is evidence, not proof, and must not be
generalised.** RDKit's MOL2 parser is weaker than its SDF parser in ways
that will not show up here: SYBYL `ar` bond types must kekulise, and MOL2
carries no explicit chirality flag, so stereochemistry is perceived from
coordinates rather than declared. `.mol` is proposed on lineage (the same
connection-table format as `.sdf`), with no measured evidence at all.

### Acceptance criteria — format-independent

A candidate format is advertised only when it demonstrably:

1. parses successfully, or fails loudly;
2. yields correct heavy-atom identity;
3. yields correct connectivity;
4. yields correct bond orders;
5. yields correct aromaticity;
6. preserves formal charge;
7. preserves stereochemistry where the format can represent it;
8. handles coordinates appropriately for its role as a template;
9. maps successfully onto the complex's ligand;
10. fails loudly on malformed or ambiguous input rather than guessing.

Criterion 7 is deliberately conditional: a format that cannot *declare*
stereochemistry (MOL2) is held to what it can represent, and that
limitation is documented rather than papered over.

---

## Reader architecture

One normalization layer, dispatching on suffix, returning an RDKit `Mol`
or raising a structured error. Everything downstream
(`AssignBondOrdersFromTemplate`) is already format-agnostic — it takes a
`Mol`, not a path.

Deliberately *not* the shape DD-168 used. That version was a private
helper whose docstring claimed a safety property it did not implement.
This one makes **no authority claim at all**: it reads whatever file the
user designated. The designation is what confers authority, not the
reader.

## Error handling

- Unsupported suffix → structured refusal at **config load**, naming the
  supported set. Not a parser traceback, not a late failure.
- Unreadable by its format's reader → structured refusal naming the file
  and reader, at load time.
- `reference:` absent → unchanged: required, per-mode error already
  implemented.

## Provenance

A real gap to close, found while auditing rather than assumed:
`_md_system_description` records the reference file's name only in the
receptor+pose branch — in **complex mode it returns early** with just the
complex filename, so the chemistry reference is never named in
`PROVENANCE.md` for the most common route. `chemistry_basis` exists but is
a free-text label (`"reference_chemistry"`), not a file identity.

This proposal requires recording, for every complex-based run:

```yaml
reference:
  path: ligand.mol2
  format: mol2
  formal_charge: +1        # AS PARSED FROM THE DESIGNATED REFERENCE
```

`formal_charge` is **the charge present in the file the user designated**.
It is explicitly *not* a claim that Dock2MD validated this as the
biologically correct charge for the target — Dock2MD cannot make that
claim (finding 2). The field name and its documentation must both make
that unambiguous, so no future reader interprets the record as
"Dock2MD determined the ligand should be +1."

## Backward compatibility

Purely additive. Every existing config names an `.sdf` and behaves
identically; `reference:` is already format-agnostic in name, so no
spelling changes. CHARMM-GUI auto-discovery is untouched — it continues to
find the job's own `.sdf`.

---

## Tests required before implementation is accepted

**Primary — these establish the scientific properties:**

1. **Protonation preservation.** Reference A (neutral) and reference B
   (protonated), same complex coordinates → A yields neutral chemistry, B
   yields protonated chemistry, and **neither is silently converted into
   the other**. Proves the reader does not normalise chemistry.
2. **Same file, two roles.** `mol2: ligand.mol2` + `reference: ligand.mol2`
   → works. Proves a file's role comes from explicit configuration, not
   from its name or context.
3. **Never infer.** `mol2:` present, `reference:` omitted → refused. This
   is the DD-168 regression test; it must fail if anyone reintroduces
   automatic promotion.
4. **Provenance.** The reference path, format, and as-parsed formal charge
   are recorded, with the charge attributed to the reference rather than
   to Dock2MD.

5. **Cross-format chemistry equivalence.** Given independently prepared
   reference files representing the *same chemical state*, their
   normalized chemistry must agree on the properties Dock2MD actually
   relies on: atom identity, connectivity, bond orders, aromaticity,
   formal charge, and stereochemistry where the format can represent it.

   Deliberately **not** "byte-identical output" or "identical canonical
   SMILES" alone — different representations may legitimately serialize
   differently while describing the same species, and a test that demands
   string equality would fail for reasons that have nothing to do with
   chemistry. Compare the properties, not the serialization.

**Supporting — these prove the plumbing:**

6. `.sdf` reference → restoration succeeds (current behaviour, unchanged).
7. `.mol2` reference → passes test 5 against a `.sdf` of the same species.
8. `.mol` reference → same, **and only then is `.mol` advertised**.
9. Unsupported format → clear pre-flight error naming the supported set.

Each candidate format must additionally satisfy the ten acceptance
criteria above before appearing in user-facing documentation or templates.

## Not proposed here

- Geometry-perceived chemistry for `md run` — still DN-006, still out.
- Any automatic consistency check between a `.mol2` and the complex —
  established above as unachievable for the property that matters.
- An explicit "my docking and parameterization protonation states differ"
  override. Under this design it is unnecessary: designating the reference
  *is* that declaration.

## DD-172 — [IMPLEMENTED] Execution-based dependency-use tracking: `CITATION.txt`/`PROVENANCE.md` report what a run USED, not what is installed

### The defect

`run_manifest._detect_dependency_versions()` (DD-062B) unconditionally
probed `importlib.metadata` for a fixed set of packages (RDKit, PLIP,
Open Babel, Meeko, ADMET-AI, MDAnalysis) and wrote every one that
happened to be importable into `RunProvenanceDetail.dependency_versions`
— regardless of whether that specific run ever touched them. A pure-MD
apo run with RDKit installed reported "this run used RDKit"; a run with
`interactions_enabled: false` still cited PLIP; a batch docking run
that never triggered `admet_prediction` still cited ADMET-AI whenever
it happened to be on `sys.path`. `CITATION.txt`/`PROVENANCE.md`
(`publication_provenance.py`) rendered this list verbatim, so both
consumer-facing provenance artifacts inherited the bug.

Separately, `md_stage.ligand_parameterization` (DD-067/DD-140) already
carried the REAL parameterization backend a run invoked (`backend_
identity`/`backend_tool_version`, populated only from an actual
`AcpypeBackend`/`CGenFFBackend` execution) — but `write_citation_file`
never read it, so a run that genuinely called ACPYPE never cited it.
Both directions of the same defect: installed-but-unused software was
over-reported, and actually-used software was under-reported.

The docking engine (`run_stage.engine`/`engine_version`, from
`DockingRunner.get_version_info`) was never part of this bug — that
field was always populated from the engine binary this run actually
resolved and executed, not from an installed-package scan.

### The fix

New module `dependency_tracking.py`: a per-process recorder
(`record_use`/`record_external_use`/`get_used_dependencies`/
`reset_dependency_tracking`), plus the centralized `DEPENDENCY_
REGISTRY` (name/category/homepage/package-name) `publication_
provenance.py` now looks up instead of maintaining its own second copy.

Usage is recorded at the REAL invocation boundary, never inferred from
configuration or from a successful import:

| Dependency | Recorded at |
|---|---|
| RDKit | `LigandPreparer.prepare()`, past the one early-exit guard that doesn't touch chemistry |
| PLIP | `PLIPRunner.analyze()` — both the success path and the caught-exception path (a failed PLIP call is still a used one) |
| Meeko | The four `_meeko_prepare_*` subprocess launchers in `docking_runner.py` (ligand, batch ligand, receptor, flexible receptor) — the single choke point shared by Vina/Smina/GNINA/AutoDock4 |
| Open Babel | The two `obabel` subprocess sites in `ligand_preparer.py` (multi-record MOL2 split, PDB bond-order perception) |
| ADMET-AI | `predict_admet_batch()` |
| MDAnalysis | `structural_analysis._load_universe()` (RMSD/RMSF/Rg/SASA's shared `Universe` construction) |
| ACPYPE / CGenFF | Read directly from `md_stage.ligand_parameterization` at `write_citation_file` time — already real per-run evidence, just previously unrendered |

`RunEngine.run()` and `run_md_workflow()` each call
`reset_dependency_tracking()` at entry — one Dock2MD CLI invocation
runs one workflow in one process, so a module-level accumulator reset
per top-level entry point is sufficient; no contextvar/thread-local
indirection needed for a single-threaded, one-workflow-per-process CLI.

`run_manifest._detect_dependency_versions()` now reads the recorder
instead of scanning installed packages. A dependency that was used but
whose version probe failed is still reported, as `"unknown"` — visible,
never silently dropped (both `CITATION.txt` and `PROVENANCE.md` render
this as "(version unknown)" / "used, version unknown" rather than
omitting the line). A later failed use of an already-recorded
dependency overwrites its status to `"failed"`, so a failure is never
hidden by an earlier success in the same run; repeated uses (a 20-ligand
Meeko batch) collapse into one entry with a use count, never one
citation line per invocation.

### Scope, deliberately bounded

This instruments the dependencies DD-062B's own installed-package scan
already claimed to detect, plus the one already-captured-but-unrendered
ACPYPE/CGenFF gap. It does **not**:

- Touch `simulation_engine.py`, `mdp_generator.py`, any `*.mdp.j2`,
  `restraint_generation.py`, `execution_policy.py`,
  `protocol_identity*.py`, or `md_resume.py` — CLAUDE.md §5's frozen
  set, untouched by this checkpoint; `md_stage.gromacs_version`/
  `commands_executed` were already real execution evidence written by
  those files before this checkpoint and needed no change.
- Instrument every MDAnalysis call site. `structural_analysis.py`'s
  `_load_universe` covers RMSD/RMSF/Rg/SASA (the RunEngine/md_run
  analysis path this project's own MDAnalysis-2.10-vs-GROMACS-2026.3
  TPX finding concerned). `dynamics_analysis.py`, `clustering_
  analysis.py`, `trajectory_interactions.py`, `ligand_dynamics.py`, and
  `dssp_analysis.py` each import MDAnalysis independently and are
  **not yet instrumented** — a known, open gap, not a silent omission.
- Build a universal event bus for every future dependency. The registry
  and recorder are generic; wiring a new dependency in means one
  `record_use()` call at its real invocation site, matching the pattern
  above — not a prerequisite framework change.
- Change ProLIF, GNINA's own scoring provenance (`gold_scoring_
  function`/GOLD fields — GOLD is never invoked by Dock2MD, see
  `gold_parser.py`), or anything already execution-evidence-based.

### Tests

`tests/unit/test_dd172_dependency_tracking.py` (new): recorder
contract (installed-but-unrecorded is absent, conditional branches,
failed-but-used, batch dedup, missing-registry-entry visibility,
`record_external_use` never re-probes importlib) plus end-to-end
recorder → manifest → `CITATION.txt` checks (PLIP omitted when unused,
ACPYPE rendered when the MD run actually used it, Meeko never cited for
a pure-GROMACS run, unprobeable-but-used version rendered visibly).

`tests/unit/test_dd062b_publication_provenance.py`: three pre-existing
tests asserted the OLD installed-package-scan behavior directly
(`test_capture_run_provenance_detects_rdkit`/`_detects_mdanalysis`,
and a test patching the now-removed `_installed_version` name in
`run_manifest`) — rewritten to assert the corrected behavior, per this
project's "stale tests pin superseded decisions" discipline, not left
passing on cross-test state leakage (verified: run in isolation, all
three failed against pre-fix code and pass now). Added an autouse
`reset_dependency_tracking()` fixture to the whole file, since the
recorder is process-global and this file's tests share a process.

Regression run: `pytest -m "not slow"` on the touched suites (ligand
preparer, docking runner, PLIP regression, ADMET backend/prediction
pipeline, run manifest, publication provenance, MD provenance) — all
pass with the worktree's own `PYTHONPATH` and the `dock2md` conda env's
`obabel`/`mk_prepare_ligand.py` on `PATH` (three failures without the
activated env were a pre-existing PATH artifact of the test harness,
not a regression — confirmed by re-running under `conda run -n
dock2md`).

## DD-173 — [IMPLEMENTED] Package-wide dependency-use tracking: every feature, not just MD

### Scope correction

DD-172 fixed the "installed != used" defect for the dependencies its
own audit happened to find MD/docking touching: RDKit (ligand
preparer's path only), PLIP, Open Babel, Meeko, ADMET-AI, MDAnalysis
(`structural_analysis.py`'s path only), plus ACPYPE/CGenFF citation
surfacing. It explicitly left five MDAnalysis call sites and one
second, separate RDKit call site uninstrumented, and only two commands
(`run`, `md run`) ever wrote a `CITATION.txt`/`PROVENANCE.md` at all.
The centralized recorder (`dependency_tracking.py`) was already
feature-agnostic; what was missing was calling it from everywhere
Dock2MD actually invokes a citable dependency, and giving every command
— not just the two master workflows — a way to surface what it used.

### Gaps found and fixed

**A second RDKit boundary DD-172 missed entirely.** `ligand_preparer.
py`'s RDKit use (docking/MD ligand prep) was instrumented; `ligand_
chemistry_restoration.py`'s `restore_ligand_chemistry_from_complex`
(RDKit's `AllChem.AssignBondOrdersFromTemplate`, the mechanism `build`,
`batch`, `prepare-complex`, and `validate-docking`'s reference-ligand
mode all share) was not. `engine.py`'s `BuildEngine._reconstruct_md`
(the `AtomMapper`/`CoordinateTransfer`/`HydrogenOptimizer` path) is a
third RDKit-backed complex-generation boundary and is now instrumented
too — the visualization-mode path (`_reconstruct_visualization`) does
not touch RDKit and correctly records nothing.

**The five MDAnalysis gaps DD-172 named as open**: `dynamics_analysis.
_aligned_universe`, `clustering_analysis.ClusteringAnalyzer.run` and
`write_representative_frames_pdb`, `trajectory_interactions.
TrajectoryInteractionAnalyzer.run`, `ligand_dynamics.LigandCOMAnalyzer.
run`, `dssp_analysis.DSSPAnalyzer.run` — each now calls `record_use
("mdanalysis", ...)` at its own `mda.Universe(...)` construction, the
same boundary `structural_analysis._load_universe` already used.

**ProLIF**: not integrated anywhere in the codebase (confirmed by
search, not assumed) — genuinely out of scope, nothing to instrument.
**GNINA scoring**: already execution-evidence-based via the existing
docking-engine identity mechanism (`run_stage.engine`/`engine_version`
from `DockingRunner.get_version_info`), predating DD-172 and unchanged
by this checkpoint — not a gap.

### CLI-only commands: one generic reporting choke point

`dependency_tracking.format_used_dependencies_summary()` — a new,
standalone one-line formatter (`"Dependencies used (please cite): ..."`,
or `None` when nothing was recorded) that needs no `RunManifest`, for
commands with no citation-report infra of their own.

`CLI.run()`'s dispatcher (`cli.py`) now calls `reset_dependency_
tracking()` before every command and, after a successful handler
return, prints this summary for every command EXCEPT `run`/`md`/`dock`
(all three build on `RunEngine.run()`, which already writes
`CITATION.txt` and logs its own richer summary) and `interactions`/
`screen` (which now write their own — see below). This is the single
place `build`, `batch`, `compare`, `fingerprint`, `rank`,
`validate-docking`, `chembl`, and `prepare-complex` ever report
dependency use — silent (no line at all) for commands that touched
nothing scientifically citable (e.g. `rank`, `fingerprint` reading
already-computed CSVs, `compare`'s pure-geometry RMSD, `chembl`'s data
retrieval), never a fabricated line.

### YAML-driven, non-MD workflows: the same CITATION.txt/PROVENANCE.md

`interactions --config` and `screen` are YAML-drivable workflows that
built a `RunManifest` (opt-in, via `--run-manifest`/an output
directory) but never called `capture_run_provenance()` or wrote a
citation report — the exact "provenance and citation must independently
agree" requirement DD-172 established for `run`/`md run` did not extend
to them. Both engines now:

- populate `RunManifest.provenance` via `capture_run_provenance()`
  (`interactions_engine.py`'s `_write_run_manifest`; `fingerprint_
  engine.py`'s manifest construction, since `screen`'s combined
  manifest is built by composing the interactions- and fingerprint-
  stage manifests — `combine_screen_manifest` now carries `provenance`
  through from whichever sub-manifest has it, preferring the later
  fingerprint-stage snapshot since dependency tracking is process-
  lifetime, not per-sub-engine, and the later snapshot is a superset),
- write `CITATION.txt`/`PROVENANCE.md` next to `run_manifest.json`
  from the SAME `write_citation_file`/`write_provenance_markdown`/
  `format_dependency_summary_lines` functions `run`/`md run` already
  use — never a second report format,
- log and print their own one-line summary, matching `run`'s.

When `--run-manifest` is not given, both engines still print the
standalone `format_used_dependencies_summary()` line — no manifest, no
report file, but the concise CLI line is not gated behind an opt-in
flag that exists for a different (structured-provenance) purpose.
`fingerprint` and `rank` (no `--config`/YAML-workflow shape of their
own, and no external dependency in the ordinary case) rely on the
generic `CLI()`-level print instead — correctly silent for the common
case, and not silent if a future capability gives `fingerprint` a real
dependency to report.

### Deliberately out of scope

- **`chembl`**: retrieves data from an external database, not software
  a user runs and could cite as "executed" — a different provenance
  concept (data source, not software dependency) than this checkpoint
  addresses. Confirmed it touches no RDKit/PLIP/etc. directly.
- **A universal "new dependency must register" lint/CI guardrail**:
  considered and rejected as impractical to make non-flaky (a reliable
  version would need to parse every `subprocess.run`/`Popen` call site
  across the package and distinguish "invokes an external scientific
  tool" from "invokes `git`/`find`/an internal helper" — a real static-
  analysis project, not a checkpoint-sized addition). The discipline is
  documented instead — see `dependency_tracking.py`'s own module
  docstring and this entry: any new feature that invokes a citable
  external dependency calls `record_use`/`record_external_use` at its
  own real invocation boundary, the same pattern every site above
  follows. A future contributor who skips this produces a silent
  under-citation, not a crash — this is a real, acknowledged limit of
  the current mechanism, not a solved problem.
- Building a second, richer manifest schema for `build`/`batch`/
  `compare`/`prepare-complex`. These commands' outputs (a directory of
  complex PDBs, an RMSD number) have no existing `RunManifest` concept
  to hang a full report on, and inventing one only for citation
  purposes would be exactly the "second, competing citation mechanism"
  this checkpoint's brief explicitly rejected. The concise CLI line is
  the complete, correct answer for these commands' shape.

### Verification: can a user always find out what to cite?

**Yes, with one named limit.** For every command that invokes a real,
citable external dependency, the answer reaches the user either as a
CLI line (`build`, `batch`, `compare`, `prepare-complex`,
`validate-docking`) or as a CLI line + full `CITATION.txt`/
`PROVENANCE.md` (`run`, `md run`, `dock`, `interactions --config`,
`screen` with `--run-manifest`). The one named limit: `interactions`/
`screen` without `--run-manifest` get the concise CLI line only, not a
report file — matching those commands' own existing opt-in-manifest
design rather than changing it. A user who wants the full report from
those two commands must pass `--run-manifest`, same as they already
must to get `run_manifest.json` at all.

### Coverage matrix

| Feature (command) | Dependency | Invoked? | Runtime event | CLI report | YAML report file | Citation metadata |
|---|---|---|---|---|---|---|
| `build`/`batch` | RDKit (AtomMapper/AssignBondOrdersFromTemplate) | when reconciling a separate reference ligand | ✓ (new) | ✓ (new, generic) | — (no YAML shape) | ✓ |
| `prepare-complex` | RDKit (AssignBondOrdersFromTemplate) | always | ✓ (new) | ✓ (new, generic) | — | ✓ |
| `compare` | none (pure RDKit-free geometry) | never | n/a | silent | — | n/a |
| `validate-docking` | RDKit, Open Babel, Meeko, docking engine | per input mode | ✓ (via reused boundaries) | ✓ (new, generic) | — | ✓ |
| `dock` | Meeko, docking engine (Vina/Smina/GNINA/AutoDock4/rDock) | always | ✓ (DD-172) | ✓ (DD-172, `RunEngine`) | ✓ (DD-172) | ✓ |
| `run` | Meeko, docking engine, RDKit (ligand prep) | per config | ✓ (DD-172) | ✓ (DD-172) | ✓ (DD-172) | ✓ |
| `interactions` | PLIP, RDKit, Meeko/Open Babel (reconstruction) | always (PLIP), per mode (rest) | ✓ (DD-172 boundaries) | ✓ (new) | ✓ (new, `--run-manifest`) | ✓ |
| `screen` | PLIP + everything `interactions` uses | same as `interactions` | ✓ | ✓ (new) | ✓ (new, `--run-manifest`) | ✓ |
| `fingerprint` | none in the ordinary case (reads CSVs) | never | n/a | silent (generic fallback) | — | n/a |
| `rank` | none (reads CSVs) | never | n/a | silent (generic fallback) | — | n/a |
| `md run` | GROMACS, ACPYPE/CGenFF, RDKit, MDAnalysis (analysis), PLIP (interaction analysis) | per config | ✓ (DD-172 + this checkpoint's 5 analysis modules) | ✓ (DD-172) | ✓ (DD-172) | ✓ |
| `chembl` | none (data retrieval, not software execution) | never | n/a | n/a (different provenance concept) | — | n/a |
| ADMET prediction (any command) | ADMET-AI | when requested | ✓ (DD-172) | inherits caller's report | inherits caller's report | ✓ |
| Trajectory analysis (dynamics/clustering/interaction-persistence/COM/DSSP) | MDAnalysis | when that analysis runs | ✓ (new, this checkpoint) | inherits `md run`'s report | inherits `md run`'s report | ✓ |

### Tests

`tests/unit/test_dd173_package_wide_dependency_tracking.py` (new, 11
tests): `format_used_dependencies_summary`'s silent-when-empty/failed-
marker contract; the second RDKit boundary (`restore_ligand_chemistry_
from_complex`, exercised against the real CID-3152 fixture pair, not
mocked); all five MDAnalysis-consuming analysis modules record
`"mdanalysis"` at their real `Universe`-construction boundary before
failing naturally on a nonexistent trajectory (the same "real
execution, fails for an unrelated reason" pattern `test_clustering_
analysis.py` already establishes — no synthetic trajectory fixture
needed to prove the recording boundary is reached); a structural guard
on `CLI.run()`'s double-print exclusion set; and one real, unmocked
end-to-end `InteractionsEngine.run()` against the CID-3152 fixtures
with `--run-manifest`-equivalent config, asserting `CITATION.txt`
contains PLIP and omits MDAnalysis/ADMET-AI.

Regression run: `pytest -m "not slow"` on `tests/unit`/`tests/regression`
with the worktree's own `PYTHONPATH` and the `dock2md` conda env's
`bin/` appended to `PATH` (never prepended, per this project's conda-
env-layout convention) — **3138 passed, 15 skipped, 1 deselected, 7
failed**. All 7 failures are the pre-existing VAL-014 asset-schema/
oracle-coverage debt already recorded in this file's own commit
history (`373577e`), unrelated to this checkpoint — confirmed by name
match against that record, and reproduced identically with and without
this checkpoint's changes applied.

### Frozen files respected

Nothing in this checkpoint touches CLAUDE.md §5's frozen set
(`simulation_engine.py`, `mdp_generator.py`, any `*.mdp.j2`,
`restraint_generation.py`, `execution_policy.py`,
`protocol_identity*.py`, `md_resume.py`, the DD-151 manifest, or the
campaign driver) — verified via `git diff --stat` before commit. No
instrumentation boundary in this checkpoint's scope required touching
any of them.

## DD-174 — [IMPLEMENTED] Two independent CHARMM-GUI job directories as input (receptor-only + ligand-only)

**Status: IMPLEMENTED, 2026-08-17.** Additive; new `input.charmm_gui_split`
mode alongside the existing `charmm_gui` mode. No default, schema, or
scientific behavior change to any existing input mode.

### The gap

`charmm_gui_project.py` (DD-090/117/122) resolves exactly one CHARMM-GUI
job directory, and requires it to already contain both the combined
complex PDB and a ligand subdirectory — true only when receptor and
ligand were submitted to CHARMM-GUI *together* as one job, with "Ligand
Reader & Modeler" run as CHARMM-GUI's own linked step on that same job.
Confirmed directly against the already-validated VAL-007 fixture
(`charmm-gui-8471736604`): its `step1_pdbreader.pdb` already carries the
`LIG` residue's atoms (as `ATOM` records, CHARMM-GUI's own convention),
because the complex was uploaded as one PDB.

A user who instead runs "PDB Reader & Manipulator" on the receptor alone
and "Ligand Reader & Modeler" on the ligand alone — two independent job
submissions with different job IDs — gets two directories CHARMM-GUI
itself never linked. Confirmed against two real samples: a receptor-only
job whose `step1_pdbreader.pdb` has zero ligand atoms, and a
ligand-only job with zero protein atoms at all. `resolve_charmm_gui_project`
has no path through this shape; pointing it at either directory alone
fails with a structured missing-files error.

### Why this can't be "point at two directories, get a system"

Neither directory carries any spatial relationship between receptor and
ligand — CHARMM-GUI never saw them together, so there is no pose to
recover. `topology_merge.py`'s coordinate-injection step and
`complex_preparation.py` both already require an existing, positioned
complex/pose as their starting point; nothing in the codebase places a
ligand into a receptor de novo. So `charmm_gui_split` requires a real,
externally-built complex pose (`pose:`) as a third, separate input —
same requirement `receptor_and_pose_cgenff` already has today, and for
the same reason.

### What already existed and was reused, not rebuilt

- `build_paramchem_stream` (`cgenff_backend.py`) — bridges CHARMM-GUI's
  split `.rtf`/`.prm` pair into the single `.str` stream `CGenFFBackend`
  consumes. Already used by `normalize_charmm_gui_for_gromacs` for the
  combined-directory mode; reused unchanged.
- `_find_ligand_directory`/`_resolve_ligand_directory_by_resname`
  (`charmm_gui_project.py`, DD-117/DD-122) — the per-ligand-subdirectory
  auto-detection, reused as-is for the standalone ligand job.
- The `family == "CHARMM"` config-loading branch and
  `normalize_charmm_gui_for_gromacs` orchestrator step — both reused
  unmodified for the split mode's resolved `CharmmGuiProject`, which is
  the same dataclass the combined mode already produces. No new
  `MDWorkflowConfig` fields, no new orchestrator branch, no eager `.str`
  file write at config-load time (the bridge happens exactly when the
  combined mode's own bridge already happens: in
  `normalize_charmm_gui_for_gromacs`, once `config.workspace` exists).

### What's genuinely new

`resolve_charmm_gui_split_project(receptor_directory, ligand_directory,
pose, reference, mol2, ligand_resname=None)` in `charmm_gui_project.py`.
Deliberately narrow about what is auto-discovered: only
`step1_pdbreader.pdb`, the base CGenFF `toppar/{top,par}_all36_cgenff.*`
pair, and the ligand's own `.rtf`/`.prm` follow CHARMM-GUI's fixed,
unambiguous per-job naming convention (proven by the existing resolver
against two real fixtures already). `pose`, `reference`, and `mol2` stay
explicit, user-supplied paths — never auto-picked — because a real
standalone ligand job's own directory can hold more than one plausible
candidate with no reliable way to rank them: confirmed directly, one real
sample's ligand job had **zero** `.sdf` files (only `.mol`) and **two**
distinct-content `.mol2` files at its top level (one further pair of
duplicates turned out to be a byte-identical browser-download rename,
confirmed by content hash, not a third candidate). DD-171 already
established Dock2MD never picks a chemistry source for the user; this
mode does not create a new exception to that.

New input mode `charmm_gui_split` in `md_workflow_config.py`
(`_INPUT_MODE_KEYS`/`_INPUT_MODE_REQUIRED`), new `charmm_gui:` section
keys (`receptor_directory`/`ligand_directory`/`pose`/`reference`/`mol2`,
mutually exclusive with `directory`, enforced together-or-not-at-all),
and the corresponding `charmm_gui_split:` block added as the **last**
entry in `input:` in `md_advanced.yaml` (placement per explicit user
instruction).

### Verification

- New unit tests in `tests/unit/test_charmm_gui_project.py` (placeholder
  fixtures, following the file's existing style) covering: full-layout
  resolution, missing-receptor-directory/missing-ligand-directory,
  missing `step1_pdbreader.pdb`, missing base toppar files, missing
  ligand `.rtf`/`.prm` directory entirely, missing `pose`/`reference`/
  `mol2` (all three named at once), and the `ligand_resname` override.
- One test runs the resolver against the two real sample directories
  this DD was designed against (skipped if unavailable, same pattern
  `test_ligand_resname_reads_the_real_resi_record` already uses for its
  own real fixture) — confirms `ligand_resname` reads `LIG` from the
  real `.rtf`'s `RESI` record and both `.rtf`/`.prm`/base-toppar paths
  resolve correctly against real CHARMM-GUI output, not just placeholders.
- Full config-load path exercised end-to-end (YAML → `load_md_workflow_config`)
  against the real sample directories: `force_field_family` resolves to
  `"CHARMM"`, `charmm_gui_project` is populated, and `receptor_path`/
  `docked_complex_path`/`reference_ligand_path` correctly stay `None` at
  config-load time (deferred to `normalize_charmm_gui_for_gromacs`,
  identically to the existing combined-directory mode).
- `pytest -m "not slow"` on `tests/unit/test_md_workflow_config.py` +
  `tests/unit/test_charmm_gui_project.py`: 109 passed, 2 skipped
  (pre-existing real-fixture skips, unrelated to this change).

### Addendum (2026-08-17): `pose:` accepts a raw `.pdbqt` directly; template split into `md_charmm.yaml`

**Shipped template split.** Per explicit user direction, `md_advanced.yaml`
is left untouched (reverted back to its pre-DD-174 content) and
`charmm_gui_split` instead ships in a new copy, `md_charmm.yaml`, as the
last `input:` mode — the user's own stated first step toward eventually
consolidating the whole CHARMM36/CGenFF route (WIP session's own A4 item)
into a dedicated template, separate from `md_advanced.yaml`.

**`pose:` now genuinely accepts a raw docking-engine `.pdbqt`** (single-
or multi-pose; the first pose is used, matching `dock2md build --pose 1`'s
own default), not just an already-built complex PDB — reversing this
entry's earlier "already handled, no new code" scope note, which was
correct only for the separate `dock2md build` command, not for `pose:`
itself. `normalize_charmm_gui_for_gromacs` (`md_run_orchestrator.py`)
detects a `.pdbqt` `project.complex_pdb` and merges it with
`project.directory`'s own `step1_pdbreader.pdb` via `BuildEngine` — the
identical reconstruction `dock2md build` runs, reused rather than
reimplemented. `resolve_charmm_gui_split_project` itself needed no
change (it only validated the file exists, regardless of suffix); the
combined `charmm_gui` mode's `complex_pdb` is never a `.pdbqt`, so this
branch never triggers there. GROMACS-only (mirrors the function's own
existing engine gate) — noted honestly in `md_charmm.yaml`'s `pose:`
comment rather than left silent for `engine: openmm`.

**Real, confirmed defect found and fixed along the way (own DD, see
DD-175 below), not folded into this entry**: attempting this against a
real CHARMM-GUI receptor surfaced that `dock2md build` itself failed
`AtomValidator`'s "Missing element" check on every receptor atom — a
pre-existing gap in `BuildEngine`'s own receptor loading, unrelated to
CHARMM-GUI specifically.

**A second, separate, NOT-fixed-here finding, worth tracking**: the
particular receptor sample this addendum was tested against
(`charmm-gui-8688884414`) is a genuine 3-chain complex (CHARMM segids
`PROA`/`PROB`/`PROC`) whose own real CHARMM-GUI `step1_pdbreader.pdb`
carries only **one** `TER` record for the whole 8154-atom file (segid
distinguishes chains; two of the three chain boundaries have no `TER`
at all). `gmx pdb2gmx` then misjudges the true C-terminal residue of one
internal chain (`PRO 258`, atom `OT1`/`OT2` — CHARMM's own C-terminal
patch naming, already correctly present and correctly preserved through
`BuildEngine`'s reconstruction) as a non-terminal atom and refuses:
`"Atom OT1 in residue PRO 258 was not found in rtp entry PRO with 14
atoms."` Confirmed NOT a `BuildEngine`/`ComplexWriter` fidelity loss —
the original file already has only one `TER`. This would affect ANY
input mode fed this same multi-chain, segid-only-delimited receptor, not
something specific to `charmm_gui_split` or the new `.pdbqt` path — out
of scope for DD-174, left as an open, separately trackable gap (real
segid-to-TER chain-boundary insertion, needed wherever a receptor PDB
uses CHARMM segids instead of `TER` to mark chain breaks).

**Verification.** New unit tests
`tests/unit/test_receptor_element_normalization.py::
test_build_engine_reads_an_elementless_receptor`/
`test_build_engine_leaves_a_receptor_with_elements_untouched` (synthetic,
always run) plus a new real-fixture-gated integration test
`tests/integration/test_charmm_gui_gromacs.py::
test_charmm_gui_split_pdbqt_pose_merges_via_build_engine` (skips outside
an environment with the real split job directories, the real multi-pose
PDBQT, and the CHARMM36/CGenFF toolchain — same discipline as this
file's existing real-fixture tests). Manually verified end-to-end,
outside the test suite, against the real 9-model
`Conformer3D_CID_3152_out.pdbqt`: pose selection, real `BuildEngine`
merge, real CGenFF ligand parameterization (including correct real
disulfide-bond detection) all succeeded; the run only stopped at the
separate multi-chain `pdb2gmx` finding above. `pytest -m "not slow"`:
full suite green (no regressions from the `engine.py`/
`md_run_orchestrator.py` changes).

## DD-175 — [IMPLEMENTED] `dock2md build`'s own receptor loading never normalized missing PDB element columns

**Status: IMPLEMENTED, 2026-08-17.** Bug fix, split out from DD-174 per
this project's own bug-fix-vs-feature separation discipline — found
while testing DD-174's `.pdbqt`-as-`pose` addendum, but a real,
independently reusable defect in `dock2md build` itself, unrelated to
CHARMM-GUI.

### The bug

`ensure_pdb_has_elements`/`_infer_pdb_element` (`docking_runner.py`,
DD-093, hardened for a real Discovery-Studio-written receptor by
DD-115) already solves "a receptor `.pdb`'s element column (cols 77-78)
is blank" correctly and generically — residue-name-aware (a monatomic
ion residue like `ZN`/`CA` resolves to its own two-letter element; every
other, polymer-context atom takes the first alphabetic character of its
name, so a protein alpha-carbon literally named `CA` stays carbon, never
calcium). It has two real callers: Meeko receptor preparation
(`_meeko_prepare_receptor_pdbqt`) and `RedockingValidator.run`. It was
never wired into `BuildEngine`'s own receptor loading
(`StructureLoader.load` → `ProteinParser.parse`, `engine.py`/`parser.py`)
— confirmed directly: `dock2md build -r <a real CHARMM-GUI
step1_pdbreader.pdb> -d <docking.pdbqt> --mode visualization` failed
`AtomValidator`'s "Missing element" check on every one of 8154 receptor
atoms, a hard, structured `ValueError`, never reaching reconstruction at
all.

### The fix

`BuildEngine._load_single` (`engine.py`) now calls
`ensure_pdb_has_elements(self.config.receptor, self.config.output_directory)`
before `StructureLoader.load`, `.pdb`-only (`ensure_pdb_has_elements`'s
fixed-column layout assumes standard PDB, not PDBQT's own shifted-charge
column — see `_extract_pdbqt_atom_type`'s docstring; a `.pdbqt` receptor
is left untouched, same scope its existing two callers already have).
Zero-cost when every element is already present — `ensure_pdb_has_elements`
returns the original path unchanged, no copy written, matching its own
established contract.

### Verification

`tests/unit/test_receptor_element_normalization.py`: two new tests,
`test_build_engine_reads_an_elementless_receptor` (a synthetic
elementless 2-residue receptor + the repo's own real
`tests/fixtures/pdbqt_reference/toy_ligand_out.pdbqt` — `BuildEngine.run()`
now succeeds and every receptor atom in the written complex carries a
real element) and `test_build_engine_leaves_a_receptor_with_elements_untouched`
(the zero-cost path: no `_elements.pdb` normalized copy is written when
none is needed). Manually re-verified against the real 8154-atom
CHARMM-GUI receptor that originally surfaced this: `dock2md build`
succeeds and writes a real reconstructed complex.

### Correction (2026-08-17, same day): `reference`/`mol2` were wrongly required — real user pushback, fixed

The first cut of `charmm_gui_split` required `reference`/`ligand_mol2`
as explicit, always-typed fields, on the reasoning that the one real
standalone ligand job sample available genuinely had more than one
plausible `.mol2` candidate. **That was the wrong default** — the
combined `charmm_gui` mode needs exactly one field (`directory:`)
because it auto-detects everything inside it, and `charmm_gui_split`
should follow the same philosophy: point at the two real job
directories, get a system, without pre-typing extra files "just in
case" one specific sample happens to be ambiguous. Corrected:

- `reference`/`mol2` (YAML: `ligand_mol2`) are now **optional
  overrides**, `None` by default. `resolve_charmm_gui_split_project`
  auto-detects both from `ligand_directory` — `.mol2` from the ligand
  subdirectory first (matching the combined mode's own convention),
  falling back to `ligand_directory`'s top level, byte-identical
  duplicates collapsed by content hash first (a real case: the one
  sample this was built against had the same `.mol2` twice under a
  browser-download-renamed name). `reference` prefers a real `.sdf` in
  either location, falling back to the resolved `.mol2` itself when
  none exists — the same "this may simply be your ligand.mol2"
  precedent `receptor_and_pose_cgenff`'s own template comment already
  documents.
- Auto-detection only ever raises — never silently guesses (DD-171) —
  when a directory genuinely holds more than one real, distinct-content
  candidate with no reliable way to rank them. Confirmed against the
  real sample used throughout this DD: it DOES hit this case (a
  `drawing_3D.mol2` alongside the real, dock2md-build-originated one),
  so an explicit `charmm_gui.mol2` override is still needed for that
  one specific sample — but that is now a one-time, targeted correction
  in response to a real structured error naming both candidates, not a
  field every user must fill in by default.
- `_INPUT_MODE_REQUIRED["charmm_gui_split"]` and the family-`CHARMM`
  resolution branch (`md_workflow_config.py`) updated to match: only
  `receptor_directory`/`ligand_directory`/`pose` are required together.
- `md_charmm.yaml`'s `charmm_gui_split.reference`/`ligand_mol2` now
  default to `null` (auto-detect), matching `ligand_resname: null`'s
  existing style, instead of a placeholder filename that would have
  been silently treated as an explicit override.

Re-verified end-to-end against the real fixtures: with `ligand_mol2`
supplied (resolving the one genuinely ambiguous sample), `reference`
auto-detects correctly (falls back to the same `.mol2`, no `.sdf`
existing anywhere in this sample) through the full `load_md_workflow_config`
path, not just the resolver in isolation.

### Second correction (2026-08-17, same day): `md_charmm.yaml` stripped to CHARMM36/CGenFF only

Per explicit user direction: this template exists specifically so the
CHARMM36/CGenFF route stops complicating `md_advanced.yaml` (WIP
session's own A4 item) — it should not also carry GAFF2/OpenFF options
that don't pair with anything else in the file. Removed `force_field.gaff2`/
`force_field.openff` (only `charmm36` remains, now the default `enabled:
true`) and the `input.complex`/`input.receptor_and_pose` modes (GAFF2/
OpenFF-only; `complex_cgenff` is now the default `enabled: true` input
mode instead). `md_advanced.yaml` itself is unaffected — those modes
still live there for GAFF2/OpenFF users.

## DD-176 — [IMPLEMENTED] Remove CHARMM36/CGenFF from `md_advanced.yaml` — the split is now complete

**Status: IMPLEMENTED, 2026-08-17.** Explicit user direction, completing
the migration DD-174's addendum started: once every CHARMM36/CGenFF
input shape had a real, tested home in `md_charmm.yaml`
(`complex_cgenff`/`receptor_and_pose_cgenff`/`charmm_gui`/
`charmm_gui_split`), `md_advanced.yaml` no longer needed to carry them
too — the user's own stated reason: the CHARMM input options were
making `md_advanced.yaml`'s own input-reading options harder to follow
for its real audience (GAFF2/OpenFF users), not simpler.

### What changed

`md_advanced.yaml`:
- `force_field:` — `charmm36` block removed. Only `gaff2`/`openff` remain.
- `input:` — `complex_cgenff`/`receptor_and_pose_cgenff`/`charmm_gui`
  removed (each paired only with `charmm36`, now gone from this file).
  `complex` (already `enabled: true`) and `receptor_and_pose` remain,
  unchanged.
- Header comment rewritten to point at `md_charmm.yaml` for CHARMM36/
  CGenFF, mirroring `md_charmm.yaml`'s own reciprocal pointer back to
  `md_advanced.yaml` for GAFF2/OpenFF (added in DD-174's addendum).

Nothing in `md_charmm.yaml` changed here — this DD only removes the
now-redundant copies from `md_advanced.yaml`; the authoritative,
current versions of all four CHARMM36/CGenFF input modes already live
in `md_charmm.yaml` (DD-174).

### Verification

`python3 -c "import yaml; ..."` confirms `md_advanced.yaml`'s
`force_field:`/`input:` keys are now exactly `{gaff2, openff}`/
`{complex, receptor_and_pose}`. `tests/unit/test_md_templates.py`: 33
passed, unaffected (no test asserted `md_advanced.yaml` carries a
`charmm36`/`complex_cgenff`/`receptor_and_pose_cgenff`/`charmm_gui`
key). Full `pytest -m "not slow"` re-run pending final commit, same as
every other change in this DD-174/175/176 sequence.

## DD-177 — [IMPLEMENTED] Remove `md_basic.yaml`/`md_quick_check.yaml`; `md_advanced.yaml` becomes the default, standard MD workflow

**Status: IMPLEMENTED, 2026-08-17.** Explicit user direction: with
CHARMM36/CGenFF now fully split into `md_charmm.yaml` (DD-174/DD-176),
the shipped MD template set was down to three real shapes doing
distinct jobs (GAFF2/OpenFF standard workflow, apo, CHARMM/CGenFF) plus
two smaller variants of the first (`md_basic.yaml`: a shorter first
run; `md_quick_check.yaml`: a deliberately-shortened install/demo
check) that no longer earned a separate file once `md_advanced.yaml`
itself could serve as the normal entry point.

### Audit finding: `md_advanced.yaml`'s defaults were already sound

Before removing anything, every parameter currently exposed in
`md_advanced.yaml` was checked against normal MD practice — the
concern raised was whether the "advanced" template secretly demanded
manual configuration for a plain run. It did not:

- EM (`em_nsteps: 50000`), NVT/NPT (`100 ps` each), production
  (`10.0 ns`), `timestep_fs: 2.0` + `constraints: h-bonds`,
  `temperature_k: 300.0`, `tcoupl: v-rescale`, `pcoupl: c-rescale`,
  `pcoupltype: isotropic`, box `distance_nm: 1.2` — all standard,
  textbook GROMACS choices already.
- `protocol.advanced:` already existed, already held exactly the
  parameters a normal user never needs to touch (`tau_t_ps`/`tau_p_ps`/
  `compressibility_bar`/`emtol_kj_mol_nm`/`energy_output_interval_ps`/
  `cutoff_nm`), already shown commented at their real defaults, already
  verified to no-op when entirely omitted
  (`test_advanced_block_with_every_key_commented_is_a_safe_no_op`).
- So `md_advanced.yaml = normal defaults + optional advanced
  customization` was already the file's actual shape — this DD's real
  work was removing the two now-redundant smaller siblings and making
  `md_advanced.yaml` the *default*, not restructuring its science.
- One open question, deliberately NOT decided unilaterally:
  `solvation.ions.concentration_m: 0.0` (neutralize only) vs. a
  physiological `0.15` default is a real, debated choice in the field
  -- left as-is pending the user's own call, not silently changed.
- `production_length_ns: 10.0` was kept exactly as-is, per explicit
  instruction not to shrink it toward `md_basic.yaml`'s `1.0` ns or
  `md_quick_check.yaml`'s `0.01` ns shortcuts -- it is already a
  meaningful normal MD duration and the one setting most users
  reasonably change per run.

### What changed

- `src/dock2md/templates/md_basic.yaml`/`md_quick_check.yaml` deleted.
- `src/dock2md/md_project_init.py`: `MD_TEMPLATE_BASIC`/`MD_TEMPLATE_QUICK`
  removed; new `MD_TEMPLATE_CHARMM = "charmm"` registered (it existed as
  a real file since DD-174 but was never wired into `dock2md md init`
  until now); `DEFAULT_MD_TEMPLATE` changed from `basic` to `advanced`.
- `src/dock2md/cli.py`: `md init --help`/`--template` text updated for
  the three-template set.
- `md_advanced.yaml`/`md_apo.yaml`/`md_charmm.yaml` header comments
  cross-reference each other correctly; no more references to the two
  removed files. `md_advanced.yaml`'s `force_field:` section header now
  states CHARMM36/CGenFF is supported via the separate `md_charmm.yaml`
  template, so a reader landing on the GAFF2/OpenFF-only file isn't left
  wondering where that route went.
- No internal, project-facing "fast smoke test" mechanism was
  reintroduced — a short validation run uses the project's own real
  validation tooling/experiment configs (already the established
  pattern in `experiments/`), never a second user-facing MD template
  competing with `md_advanced.yaml`.

### Repo-wide reference audit

Searched for `md_basic`/`md_quick_check`/`md_basic.yaml`/
`md_quick_check.yaml` across the whole tree. Updated: `CLAUDE.md`,
`README.md`, `Dock2MD Command Reference.md`, `docs/USAGE.md` (§8b0/8c),
`docs/MD_YAML_CAPABILITY_MATRIX.md`, `docs/VALIDATION_FRAMEWORK.md`,
`colab/build_notebook.py` (embedded a live `md_basic.yaml` read at
notebook-generation time — now reads `md_advanced.yaml`; regenerated
`colab/dock2md.ipynb`, byte-identical to what was already committed),
`tests/unit/test_md_project_init.py`, `tests/unit/test_md_templates.py`,
`tests/integration/test_md_cli_contract.py`.

**Deliberately left untouched**, real historical/evidence content, not
live documentation: `experiments/VAL-*/md_basic.yaml` and sibling
per-run configs (real, already-run experiment records — the file still
exists and the description is still accurate for what was run),
`docs/DESIGN_DECISIONS.md`/`docs/EVIDENCE_LEDGER.md` (append-only,
never retroactively edited), `docs/VALIDATION_CORPUS.md`'s evidence-ID
references, `docs/MD_INPUT_MODEL_PROPOSAL.md` (a closed historical
proposal). Two unrelated features that share vocabulary but are NOT
this template — never touched: "Quick MD CLI" (DD-077's `--complex`/
`--forcefield` flag-based invocation, unrelated to `md_quick_check.yaml`)
and `examples/protein-ligand-basic/` (the bundled docking example
directory, unrelated to `md_basic.yaml`).

### Test changes

`tests/unit/test_md_templates.py`: `md_basic`/`md_quick_check` test
functions removed; added `test_md_charmm_validates_against_the_real_schema`
(pins `md_charmm.yaml`'s default `complex_cgenff` mode, `force_field_
family == "CGenFF"`, and its protocol/solvation defaults); extended
five existing `md_advanced.yaml`/`md_apo.yaml`-parametrized tests to
also cover `md_charmm.yaml`. `_copy_with_placeholders` extended with
`pose.pdb`/`ligand.str`/`ligand.mol2`/a `ff_dir` placeholder directory
so `md_charmm.yaml`'s own default input mode has what it needs.
`tests/unit/test_md_project_init.py`: default-template and
template-name-set tests updated to `advanced`/`{advanced, apo, charmm}`;
per-template copy test now includes `charmm`. `tests/integration/
test_md_cli_contract.py`: real subprocess `dock2md md init` invocation
now asserts `md_advanced.yaml` is written by default.

### Verification

`pytest -m "not slow"` full suite (absolute `PYTHONPATH`, not relative
-- a relative `PYTHONPATH` broke the one real-subprocess CLI-contract
test that changes `cwd`, a pre-existing invocation trap unrelated to
this DD's own changes, confirmed by re-running with an absolute path).
`tests/integration/test_md_cli_contract.py -m "not slow"`: 11 passed.

---

