# Dock2MD Usage Guide

This guide documents the CLI as it actually behaves. Every flag listed
below was verified directly against `dock2md <subcommand> --help` and
the underlying argparse definitions in `src/dock2md/cli/` -- nothing
here is invented from memory. The synopses show the main flags only; run
`dock2md <subcommand> --help` for the complete list.

## 1. Core concepts

- **Receptor**: the fixed protein structure, as a PDBQT file.
- **Docking output**: one or more docked ligand poses for a compound,
  in the format matching `--engine` (Vina-compatible PDBQT by default,
  or rDock/rxDock SD/SDF -- see §2/§9a), as a single file or a
  directory of them.
- **Reference ligand**: a separate SDF structure for the same compound,
  supplying the full ligand chemistry (explicit hydrogens, bond
  orders, charges) that the docking PDBQT alone does not preserve. It
  is combined with the docking pose's coordinates during
  reconstruction.
- **Pose**: one specific docked conformation (by 1-based index, or a
  range like `1-3`, or `all`) within a docking file.
- **MD reconstruction mode**: reconstructs the ligand from the
  reference structure's chemistry at the docked pose's coordinates.
  Requires a reference ligand.
- **Visualization mode**: reconstructs using only the docking file's
  own (heavy-atom-only, lower-fidelity) atoms, with no reference
  ligand required or used.
- **Transient reconstruction**: a complex is built in memory for
  analysis (PLIP, fingerprinting) and then discarded -- nothing is
  written to disk unless you explicitly ask to keep it. Used by
  `interactions` and `screen`.
- **PLIP interaction records**: individual protein-ligand interactions
  (hydrogen bonds, hydrophobic contacts, pi-stacking, etc.) detected by
  PLIP for one reconstructed complex. Water-bridge and
  metal-coordination records require `--include-hetatm` (§13.H) --
  every other category is available under default settings.
- **Fingerprint**: the deduplicated set of
  `chain:residue:interaction_type` features for one compound/pose,
  derived from its interaction records.
- **Reference retention**: how much of a selected reference compound's
  fingerprint is reproduced by another compound/pose's fingerprint
  (exact-feature, residue-level, and per-interaction-type).

## 2. Input requirements

**Receptor**: `.pdb` or `.pdbqt` (`-r`/`--receptor`, dispatched by
file extension via `ProteinParser`) -- both are fully supported by
the reconstruction workflow, including PLIP interaction analysis.
Dock2MD expects an **already prepared** receptor and never prepares,
protonates, or minimizes one itself -- see "Preparing receptors for
Dock2MD" at the end of this section.

**Docking**: seven formats, selected via `--engine` (default `vina`,
never auto-detected) on `build`/`batch`/`interactions`/`screen`
(`build` does not support `glide`/`gold` -- see §9c/§9e):
- **`vina`** (default): Vina-compatible PDBQT.
- **`rdock`**: rDock/rxDock multi-record SD/SDF output. See
  §9a for its score-family detection, pose-ranking, identity, and
  native-chemistry-trust specifics.
- **`smina`**: Smina PDBQT output (same atom grammar as Vina). See §9b.
- **`gnina`**: GNINA PDBQT output (same atom grammar as Vina/Smina,
  three configurable score terms). See §9b.
- **`glide`**: Schrodinger Glide `_pv.maegz` (Maestro pose-viewer)
  output -- a multi-compound container, unlike every other engine. See
  §9c for its identity grouping, pose semantics, and native-chemistry-
  trust specifics.
- **`autodock4`**: AutoDock4 `.dlg` output -- one file per compound,
  N independent GA runs addressed as poses (never collapsed to only
  the clustered representatives). See §9d for its run-vs-cluster
  pose semantics and score-provenance specifics.
- **`gold`**: CCDC GOLD `gold_soln_*.sdf` output -- one pose per
  physical file, the mirror image of every other engine above. See
  §9e for its scoring-function discovery, cross-file ranking, and
  native-chemistry-trust specifics.

No other docking engine's output format is currently supported.

**Reference ligand**: an SDF structure, resolved one of three ways:
- explicit (`-l/--ligand`, a single file, applied to all poses of a
  single docking file),
- ligand-directory matched (`--ligand-dir`, for `batch`/`interactions`/
  `screen`, matched to each docking file by identifier), or
- PubChem-resolved, when a compound has no local match and CID policy
  permits it.

For `--engine rdock` specifically, a **fourth** resolution tier
exists: if none of the above resolve a reference, and the docked pose
itself carries validated native chemistry, Dock2MD reconstructs
directly from it (`ligand_source=docking_pose`,
`chemistry_basis=docking_engine_native_chemistry`) -- see §9a.

### Compound identity is dataset-native, not PubChem-CID-shaped

Dock2MD's compound identifier (`identifier` in every CSV output) is an
arbitrary **string**, dataset-native to whatever docking library you
provide -- never required to be numeric, never coerced to `int`, and
never inherently a PubChem CID. PubChem CID resolution
(`--fetch-pubchem`/`--identifier-source pubchem`, below) is a
separate, optional, explicit-opt-in mechanism layered on top of this
identity, not the identity itself.

Docking-output and reference-ligand files are matched by *normalized
dataset-native identity*:

- A **docking-output** filename has exactly one recognized, anchored
  suffix stripped from the end of its stem, if present: `_out`,
  `_docked`, `_dock`, `_vina`. An unrecognized suffix (or none) is
  never stripped -- the full stem is used as-is.
- A **reference-ligand** filename (`--ligand-dir`) always uses its
  complete stem as the identity -- it is never docking-suffix-stripped,
  even if it happens to contain similar-looking text.
- A CHEMBL/ZINC/CID-prefixed filename (e.g. `CID3152.pdbqt`,
  `ZINC000123.sdf`) is detected and normalized first, on both sides,
  exactly as before -- this is unchanged, existing behavior.

```
docking_results/rank_1_Mol_0_out.pdbqt
        ↔
Ligands/rank_1_Mol_0.pdbqt

normalized identifier: rank_1_Mol_0
```

Two docking files that normalize to the same identity are rejected
with a clear error, never silently merged. Two reference-ligand
candidates that normalize to the same identity (e.g. `compound.sdf`
and `compound.mol2`) are also rejected as ambiguous, never silently
resolved by an implicit format priority.

Without `-l`, `build --mode md` and `batch --mode md` (like
`interactions`) use the compound's own chemistry file. They look for it
beside its docking file and then in the `ligands/` folder that sits next
to the `poses/` folder: the `<ID>.sdf` that `dock2md run` and `dock2md
dock` write (DD-297; output from earlier versions, with the SDF beside
the pose or in a `chemistry/` sub-folder, is still found), or an
`<ID>.mol2` when there is no SDF. `.pdbqt` is never used as chemistry
here. So `dock` output goes straight to `batch -d <dock-out>/poses --mode
md` with no reference folder (DD-263). A compound with no such file is
skipped, and `batch` exits non-zero when it built nothing.

### `.pdbqt` reference ligands (e.g. `Ligands/`-style docking libraries)

A `.pdbqt` reference-ligand file (identity-matched exactly like SDF/
MOL2) is chemistry-aware **only if it carries a `REMARK SMILES` /
`REMARK SMILES IDX` annotation** -- the format ligand-preparation
tools such as Meeko write. When present:

- Bond order, aromaticity, and formal charge come from RDKit parsing
  the embedded SMILES directly -- genuine, tool-verified chemistry,
  **never inferred from the file's 3D coordinates** (blind geometry-
  based inference was evaluated separately and found unreliable:
  aromaticity almost entirely missed, ~40% of bond orders wrong,
  formal charge unrecoverable, on a real test compound).
- `REMARK SMILES IDX` gives an exact, file-provided correspondence
  between the SMILES's heavy atoms and the file's own heavy-atom
  serial numbers, used to align real reference coordinates onto the
  correct atoms -- never guessed.
- Hydrogens are regenerated by RDKit (`AddHs`) and then refined by the
  same heavy-atom-fixed optimization every other reference-chemistry
  source already goes through.
- This produces a distinct provenance value,
  `chemistry_basis=pdbqt_embedded_smiles`, in every CSV that carries
  `chemistry_basis` -- deliberately different from SDF/MOL2's
  `reference_chemistry`, since the chemistry source and mechanism
  differ even though both are equally real, non-inferred chemistry.

A `.pdbqt` reference file **without** an embedded SMILES annotation
cannot be used this way and is rejected with a clear error -- there is
no silent fallback to geometry-based inference.

Empirically validated (read-only survey, then live reconstruction/PLIP
runs) against a real 1,735-compound Vina-style docking library: every
one of the 1,557 identity-matched compounds had a parseable, fully
covering SMILES/SMILES-IDX annotation.

### The two PubChem CID policies -- not interchangeable

- **`--fetch-pubchem`**: allows PubChem retrieval, but only for
  compounds whose docking **filename** contains an explicit CID marker
  (`CID_1234`, `COMPOUND_CID_1234`, `PUBCHEM_CID_1234`,
  `PUBCHEM_1234`, or the glued form `CID1234`). A bare numeric filename
  with no such marker is **never** treated as a CID under this flag
  alone.
- **`--identifier-source pubchem`**: a looser, separate policy --
  treats a bare numeric docking identifier **directly** as a PubChem
  CID, with no marker required at all.

`--identifier-source` defaults to `auto`, under which only
`--fetch-pubchem`'s explicit-marker policy applies.

### Preparing receptors for Dock2MD

**Dock2MD intentionally consumes prepared receptors rather than
attempting to prepare them automatically.** This is a design decision,
not a missing feature -- see `docs/DESIGN_NOTES.md` DN-001 for the
evidence behind it.

Protein preparation is a scientific task with real judgement calls, and
it is already handled well by tools built for it: Schrodinger's Protein
Preparation Wizard, ChimeraX Dock Prep, PDBFixer, CHARMM-GUI, MOE,
Swiss-PdbViewer. Prepare your receptor there, then hand the result to
Dock2MD.

There is no `receptor_optimization` option, and no receptor
minimization anywhere in the docking path. Dock2MD docks into the
receptor you give it, unchanged.

**Know what your receptor has already been through.** Preparation tools
make decisions that cannot be reliably inferred from the saved file
afterwards, and some of them are irreversible:

- **protonation** and tautomer/ionization state assignment,
- **ion retention or removal**,
- **alternate-location selection**,
- **side-chain and loop rebuilding**,
- **water removal**.

Two of these deserve a specific warning, because the defaults are
surprising and the failure is silent:

- **Ions are deleted by default** by ChimeraX/Chimera Dock Prep
  (`delIons: true`). If your target is a metalloprotein, check that the
  metal survived preparation before docking or running `md run` --
  Dock2MD's metal-ion support (DD-111) cannot restore an ion that is
  no longer in the file, and the result will look plausible without it.
- **Alternate locations are collapsed by default** by the same tool
  (`delAltLocs: true`). For a `.pdb` receptor with alternate
  conformers, `run` and `dock` take conformer `A` (or the first code)
  and record the choice, with the per-residue occupancies, in
  `run_stage.receptor_preparation` of the run manifest (DD-121, #504);
  only `validate-docking --default-altloc` (DD-114) chooses another
  code. If you prepared upstream, the choice was already made silently
  and is not recorded.

Dock2MD records what it can about the receptor it was given, but it
does not attempt to reconstruct or reproduce the preparation that
produced it.

**If you do want a relaxed receptor**, do it explicitly and in the
right place -- a real solvated MD run in apo mode, not a vacuum
minimization hidden inside a docking config:

```
# 1. relax the receptor (protein-only, real MD -- see section 8c)
dock2md md run relax_receptor.yaml     # from md_apo.yaml, system.mode: apo

# 2. take the final structure (or a representative frame) as your
#    receptor, then dock into it as normal
dock2md run --config workflow.yaml
```

That keeps the relaxation an explicit, recorded, inspectable run with
its own manifest, rather than an invisible transformation of your
input.

## 3. `build`

```
dock2md build -r RECEPTOR -d DOCKING [-l LIGAND] [--pose POSE] [-o OUTPUT]
              [--mode {auto,md,visualization}] [--include-hetatm]
              [--overwrite] [--no-validate] [--quiet]
```

Generates one complex PDB file, written into the `-o` directory (default `.`) as
`<identifier>_pose<N>_complex.pdb`. `--pose` defaults to `1`. `-d`/`--docking`
is a single pose FILE, not a directory -- easy to confuse with the next
command's similarly-named `-d`/`--docking-dir`, which IS a directory.

```bash
dock2md build -r receptor.pdbqt -d docking_poses.pdbqt -l reference_ligand.sdf \
    --mode md --pose 1 -o out/
```

**Output behavior**: refuses to overwrite an existing output file
unless `--overwrite` is given.

**Mode** (`--mode`, default `auto`):
- `auto`: MD mode if a reference ligand was given, visualization mode
  otherwise.
- `md`: forces MD mode; **raises an error** if no reference ligand is
  available.
- `visualization`: forces visualization mode regardless of whether a
  reference ligand was given.

## 4. `batch`

```
dock2md batch [-r RECEPTOR] [-d DOCKING_DIR] [-l LIGAND_DIR]
              [--project-dir PROJECT_DIR] [--pose POSE] -o OUTPUT
              [--mode {auto,md,visualization}] [--include-hetatm]
              [--overwrite] [--no-validate] [--quiet]
```

Processes an entire docking directory. `--receptor`/`--docking-dir`/
`--ligand-dir` can each be auto-discovered from `--project-dir` if not
given explicitly. Reference ligands in `--ligand-dir` are matched to
docking files by identifier (the same matching logic `interactions`/
`screen`'s `--ligand-dir` use). `--overwrite` controls whether existing
per-compound output files are replaced or skipped; one compound's
failure does not stop the batch. `--pose` applies uniformly across the
batch (default `1`).

## 5. `compare`

```
dock2md compare reference target
```

Computes **heavy-atom RMSD** between the ligand residue in two
finished complex PDB files (e.g. Dock2MD's own output vs. a complex
built by another pipeline for the same compound/pocket). The ligand
residue in each file is auto-detected as the largest non-protein,
non-solvent HETATM group. Hydrogens are never included in the
comparison. This is a geometric RMSD only -- it does not itself assert
chemical equivalence between the two ligand representations being
compared. Atoms are paired by name when every name matches, otherwise
by connectivity perceived from the geometry (the printed `method`);
the value is **not** corrected for symmetry-equivalent atoms, so for a
symmetric ligand (for example swapped ortho carbons of a phenyl ring)
it is an upper bound. Use `validate-docking` for a symmetry-corrected
value (section on `validate-docking`).

## 6. `interactions`

```
dock2md interactions -r RECEPTOR -d DOCKING [-l LIGAND] [--ligand-dir LIGAND_DIR]
                      [--pose POSE] -o OUTPUT [--mode {auto,md,visualization}]
                      [--include-hetatm] [--no-validate]
                      [--fetch-pubchem] [--identifier-source {auto,pubchem}]
                      [--keep-complexes DIR] [--keep-plip-output DIR]
                      [--scores-input CSV] [--scores-output CSV]
                      [--score-cutoff FLOAT] [--top-percent FLOAT] [--top-n INT]
                      [--selection-unit {compound,pose}]
                      [--overwrite] [--quiet]
```

Reconstructs each compound/pose (transiently, by default) and analyzes
it with PLIP, streaming results to `<output>` (interactions.csv) and a
companion `<output-stem>.summary.csv`, one compound at a time.

**`--mode` accepts only `md` here.** Both `--mode auto` and `--mode
visualization` are rejected with an explanatory error -- `auto` is not
given a pass just because it happens to resolve to MD under today's
ligand-resolution architecture; the authoritative workflow requires an
explicit `md` so this can never depend on that resolution behavior
staying the same as docking-input support evolves. This is not because
PLIP is technically unable to analyze a heavy-atom-only complex -- Open
Babel infers its own bond orders/aromaticity/protonation from geometry
regardless of reconstruction mode. It is because empirical testing
found a real, silent divergence: for one real compound, MD and
visualization reconstruction of the identical pose produced different
hydrogen-bond partner assignments despite an equal total interaction
count (see §13, warning G). `interactions`/`screen` are Dock2MD's
authoritative interaction/fingerprint/retention workflow, so only the
reference-ligand-based MD reconstruction is accepted here. Use
`build`/`batch` for visualization- or auto-mode structural inspection
instead.

```bash
dock2md interactions -r receptor.pdbqt -d docking_dir/ --ligand-dir ligands/ \
    -o out/interactions.csv
```

- `--keep-complexes DIR` / `--keep-plip-output DIR`: opt in to
  permanently saving reconstructed complexes / PLIP's own generated
  artifacts, respectively. Default: both transient, nothing kept.
- `-o`/`--overwrite`: by default, `interactions` refuses to run if
  either the main CSV or its companion summary CSV already exists;
  `--overwrite` allows replacing both.

### Docking-score preselection flags

- `--scores-input CSV`: a precomputed score manifest (required
  columns: `identifier, docking_file, pose, score_value`; optional:
  `docking_engine, score_name, score_direction, score_units`, defaulting
  to `--engine`'s own identity when omitted). When given, docking
  output files are never scanned for scores -- only manifest-listed
  (identifier, pose) jobs are eligible.
- `--scores-output CSV`: writes the full selection/provenance audit CSV
  (every normalized score record surviving `--pose` restriction,
  selected and rejected alike).
- `--score-cutoff FLOAT` (also spelled `--score-threshold`, as on `dock`
  and `run`): keep candidates whose score satisfies the
  active engine's direction against the cutoff (`score_value <= cutoff`
  for `lower_is_better`, `score_value >= cutoff` for `higher_is_better`).
- `--top-percent FLOAT`: keep the best `ceil(N * percent / 100)`
  candidates, ranked per the active engine's score direction
  (`0 < percent <= 100`) -- e.g. 3 candidates at 20% keeps 1; 10
  candidates at 20% keeps 2; 11 candidates at 20% keeps 3.
- `--top-n INT`: keep exactly the best N candidates, ranked per the
  active engine's score direction; ties at the cutoff boundary are
  never expanded to include extras.
- `--selection-unit {compound,pose}` (default `compound`): whether an
  active selection policy ranks whole compounds (each represented by
  its single best-scoring eligible pose) or every pose independently.
  Only affects behavior when a policy is active.

`--score-cutoff`, `--top-percent`, and `--top-n` are **mutually
exclusive** with each other.

**Score direction semantics**: ranking/cutoff always read the active
`DockingScore.direction`, never a hardcoded assumption -- `vina` and
`smina` are always `lower_is_better` (more negative is better, Vina's
own convention); `rdock` is also `lower_is_better` (both the classic
`SCORE` and rxDock `rxdock.score` families, see §9a); `gnina` is
`lower_is_better` when `--gnina-score minimizedaffinity` is active, or
`higher_is_better` when `cnnscore`/`cnnaffinity` is active (the
default) -- see §9b; `glide` is also `lower_is_better` (Glide's own
`r_i_docking_score`/`r_i_glide_gscore` convention) -- see §9c;
`autodock4` is also `lower_is_better` (Estimated Free Energy of
Binding, `kcal/mol` printed literally in the real output) -- see §9d;
`gold` is `higher_is_better` (GOLD's fitness functions are GA-
maximized by construction, confirmed on real ChemPLP output) -- see
§9e.

### `--config` — existing-docking-analysis workflow YAML (DD-053)

`dock2md interactions --config workflow.yaml` builds the exact same
`InteractionsConfig` the flags above build, from a minimal YAML file
instead. When `--config` is given, every other flag except
`--overwrite`, `--overwrite-manifest` and `--quiet` is refused (the YAML supplies
those fields; set the value there). This is a deliberately separate,
smaller YAML surface from `dock2md run --config` (§8a) -- different
command, different config object, different top-level keys -- not an
extension of `run`'s schema. A ready-to-copy template ships at
`src/dock2md/templates/workflow_existing_docking.yaml` (also referenced
from the header of every `run` template) -- not yet wired into
`dock2md init`, so copy it by hand for now.

```yaml
receptor: receptor.pdbqt
docking: docking_dir/
ligand_dir: ligands/
engine: vina                      # vina|smina|gnina|autodock4|rdock|glide|gold -- read-only
                                   # output format, not an execution engine
pose: 1-3                        # same syntax as --pose, stricter validation (see below)
complex_generation:
  include_hetatm: false
  validate: true
selection:
  enabled: false                  # false == section absent
  top_percent: 20                # OR threshold / top_n -- mutually exclusive
  unit: compound
binding_requirements:              # same mechanism as run's, false == section absent
  enabled: false
  essential_residues: [{residue: A:ASP123, interaction: hydrogen_bond}]
ranking:                           # same canonical metrics/strategy as run's ranking:
  enabled: false
  strategy: weighted_rank_sum
  primary_metric: docking_score
  metrics:
    docking_score: {weight: 1.0}
output:
  interactions_csv: out/interactions.csv
  final_ranking_csv: out/final_ranking.csv   # required exactly when ranking is enabled
```

DD-166 (following DD-165's design language) exposes every field
`InteractionsConfig` already implements via the CLI flags above:
`engine`/`gnina_score`, `complex_generation.{include_hetatm,validate}`,
`identifier.{fetch_pubchem,source}`, `scores_input`, and
`output.{keep_complexes,keep_plip_output,scores_output,run_manifest}` --
all purely additive, none previously had any YAML spelling. `mode` is
deliberately never exposed: this command accepts only `mode: md`
(anything else is a hard error), so it is not a real configurable
choice. `selection.enabled` (default `true`, matching every other
`enabled:` section) lets a shipped example ship inert, the same
DD-127 policy `run`'s `score_gate:` already follows.

**Ranking and requirements (DD-166).** `ranking:`/`binding_requirements:`/
`complex_requirements:` reuse `workflow_config.py`'s own compile
functions directly (never a second implementation) -- the full metric
vocabulary `run --config`'s `ranking:` accepts (`docking_score`,
`docking_score_per_heavy_atom`, GNINA's `cnn_score`/`cnn_affinity`/
`minimized_affinity`, `hydrogen_bonds`, `important_residue_coverage`,
`binding_site_coverage`, `essential_residue_satisfaction`,
`interaction_similarity`) is identically available here. Reachable
only through the score-selection pre-pass -- `ranking.enabled: true`
routes there automatically even with no population `selection:` policy
active, since that pass is also where one ranking-representative pose
per compound is resolved (`ranking.select_pose_cohort`, the SAME
function `run`'s `poses_per_compound` uses) among the literal poses
`pose:` names. `interactions.csv` still holds every literal pose
selected; only `final_ranking.csv` collapses to one row per compound.
`binding_requirements`/`complex_requirements` gate ranking eligibility
exactly as they do on the live path -- an ineligible compound stays in
`final_ranking.csv` with no `final_rank`, never silently dropped.

**`pose:`** accepts `1`, `1-3`, `1,2,4`, or a mix like `1-3,7`. Omitted
entirely, it defaults to `1` -- the docking engine's own **first-ranked**
pose, exactly like every other Dock2MD command's `--pose 1` default.
Dock2MD does not judge which pose is biologically best; it only
follows whichever ranking the docking engine itself already produced.
Stricter than the CLI's own `--pose` (which silently drops out-of-range
values and dedupes): a descending range, a duplicate pose number
(directly repeated or produced by an overlapping range, e.g. `1-5,3-7`),
a zero/negative index, or any other malformed token is a hard,
path-aware error. Once validated, the same expression is handed
unchanged to the same pose-resolution logic `--pose` already uses --
this is a stricter front gate, not a different resolution mechanism.

**`selection:`** exposes the same `--score-cutoff`/`--top-percent`/
`--top-n`/`--selection-unit` policy as above, as `threshold`/
`top_percent`/`top_n`/`unit` -- mutually exclusive, identical range
rules, reusing the exact same shared validator `InteractionsConfig`'s
CLI path already uses.

**Why this doesn't exist on `dock2md run`:** population-aware selection
(`top_percent`/`top_n`) requires knowing every candidate's score before
selecting -- true here, since `interactions` reads a directory of
already-complete docking output, but never true for `run`'s per-
candidate streaming execution, which is exactly why `run`'s
`score_gate` stays absolute-threshold-only (DD-024, frozen).

## 7. `fingerprint`

```
dock2md fingerprint -i INTERACTIONS -s SUMMARY -o OUTPUT [--matrix MATRIX]
                     [--reference-id ID] [--reference-pose POSE]
                     [--comparison CSV] [--pairwise CSV]
                     [--screening CSV] [--retention-detail CSV]
                     [--interaction-types TYPE [TYPE ...]]
                     [--exclude-interaction-types TYPE [TYPE ...]]
                     [--residues CHAIN:RESNAME_RESNUM [...]]
                     [--exclude-residues CHAIN:RESNAME_RESNUM [...]]
                     [--require-features FEATURE [FEATURE ...]]
                     [--require-mode {all,any}]
                     [--overwrite] [--quiet]
```

Converts an existing `interactions.csv` + `interactions.summary.csv`
into deterministic, residue-level fingerprints -- one per compound/pose,
deduplicated by `chain:residue:interaction_type`. Does not re-run PLIP,
PubChem, or reconstruction; this is a downstream analysis step.

**Canonical feature identity**:

```
protein chain : protein residue : interaction type
```

Example: `A:PHE295:hydrogen_bond`

**Ligand atom identity is deliberately excluded** from this definition
-- a fingerprint records which receptor residue was engaged and how,
not which specific ligand atom did it.

- `-o`: sparse `fingerprints.csv` (always written).
- `--matrix`: optional dense binary feature-matrix CSV (opt-in).
- `--comparison`: every valid fingerprint's Jaccard similarity against
  a selected reference (`--reference-id`/`--reference-pose`, both
  required together with this flag).
- `--pairwise`: optional all-vs-all Jaccard matrix -- O(n^2), explicit
  opt-in, never run automatically.
- `--screening` / `--retention-detail`: compact / detailed
  reference-retention CSVs (require `--reference-id`/`--reference-pose`).

**Jaccard empty-set policy**: both fingerprints empty -> `1.0` (two
ligands with no detected interactions are identical by this metric,
not incomparable); exactly one empty -> `0.0`.

**Failed compounds are excluded, not represented as all-zero
fingerprints** -- a compound that failed reconstruction or PLIP
analysis simply has no fingerprint row, distinguishing it from a
compound that was successfully analyzed and genuinely found to have
zero interactions.

### Feature-policy filtering (interaction-type / residue selection)

By default, a fingerprint's feature universe is unrestricted: all 8
known interaction types, all residues -- this is a claim about which
types the *feature policy* permits, not which types actually appear
in `interactions.csv`. `water_bridge`/`metal_complex` rows only exist
upstream if `--include-hetatm` was passed during interaction detection
(§13.H); an unfiltered feature policy over a dataset built without
that flag simply has zero rows of those two types to include, not a
restriction. `--interaction-types`/
`--exclude-interaction-types` and `--residues`/`--exclude-residues`
narrow that universe -- restricting which rows of `interactions.csv`
contribute a feature to the fingerprint. **`fingerprint` and `screen`
expose identical flags**, sharing one internal `FeaturePolicy`
definition, so equivalent filter definitions on either command resolve
to the same result.

```bash
dock2md fingerprint -i interactions.csv -s interactions.summary.csv \
    -o fingerprints.csv \
    --interaction-types hydrogen_bond pi_stacking salt_bridge
```

- `--interaction-types` / `--exclude-interaction-types`: mutually
  exclusive; case-insensitive; each type must be one of the 8 known
  interaction types (§1). Duplicates are silently deduplicated;
  repeated flag invocation (`--interaction-types a --interaction-types b`)
  and space-separated multi-value (`--interaction-types a b`) behave
  identically.
- `--residues` / `--exclude-residues`: mutually exclusive;
  case-insensitive; each token is `chain:RESNAME_RESNUM` (e.g.
  `A:PHE295`, or `_:PHE100` for a blank chain) -- a residue name is
  required (`A:295` is rejected as ambiguous). A residue with a PDB
  insertion code is written with the code after the number, wherever a
  residue is named (here, `important_residue_coverage`, eligibility
  rules, a curated profile): `H:TRP60D`. The same spelling appears in
  `interactions.csv` (`protein_resnum` is `60D`) and in feature keys
  (`H:TRP60D:hydrophobic`). `docking.box.autobox_residues` is the
  exception: it selects by number only and takes residue 60 together
  with 60A, 60B and so on.
- **Filtering happens only inside fingerprint construction.**
  `interactions.csv`/`interactions.summary.csv` are never modified,
  and PLIP is never re-run -- a filtered fingerprint is always a
  cheap, downstream *view* over the same complete, unfiltered
  interaction dataset. Regenerating several different feature policies
  from one `interactions.csv` never repeats PLIP.
- **Provenance**: every fingerprint-derived CSV (`fingerprints.csv`,
  `comparison.csv`, `screening.csv`, `retention_detail.csv`) carries
  two new columns: `feature_policy_id` (a short, deterministic
  identifier) and `feature_policy` (the canonical, human-readable
  policy string, e.g. `types=hydrogen_bond,pi_stacking;residues=*`,
  or `types=*;residues=*` for the unrestricted default). Two
  fingerprints built under different feature policies are **never**
  silently compared -- `--comparison`/`--screening`/`--retention-detail`
  reject a mismatch, and `--pairwise` requires the entire fingerprint
  collection to share one policy (and one `chemistry_basis`) before
  computing anything.
- **No feature policy is scientifically "better" than another.**
  Restricting to a subset of interaction types or residues answers a
  different analysis question than the full, default fingerprint --
  neither is universally more biologically relevant. Choose a policy
  based on what the analysis is actually asking, and record which
  policy was used (the `feature_policy` column already does this
  automatically).
- **If a reference compound genuinely had zero PLIP interactions**,
  screening against it proceeds with the existing not-applicable
  retention semantics (unchanged). **If a reference compound *did*
  have real PLIP interactions but the active feature policy filters it
  down to zero**, `fingerprint`/`screen` reject the run with a clear
  error before writing any comparison/screening/retention-detail
  output -- an all-not-applicable screening result would otherwise be
  easy to mistake for a normal, successful screen.

### Required-feature screening (`--require-features`)

A separate, additive concept from feature-policy filtering above.
FeaturePolicy answers "which interactions are included in this
fingerprint at all?" `--require-features` answers a different
question: "which of those interactions must a query fingerprint
*retain* to satisfy a screening qualification?" It never changes which
features exist in a fingerprint -- it is a pure judgment layered on
top of an already-built comparison, evaluated independently per
`(identifier, pose)` row. **`fingerprint` and `screen` expose
identical flags**, sharing one internal `FeatureRequirement`
definition, exactly like feature-policy filtering above.

```bash
dock2md screen -r receptor.pdbqt -d docking_dir/ --ligand-dir ligands/ \
    --reference-id 1234 --reference-pose 1 -o out/ \
    --require-features A:PHE295:hydrogen_bond A:TRP286:pi_stacking \
    --require-mode all
```

- `--require-features FEATURE [FEATURE ...]`: one or more exact
  canonical features (e.g. `A:PHE295:hydrogen_bond`). Only has an
  effect together with `--screening`/`--retention-detail` (or, for
  `screen`, always -- both are always written). Default: no
  requirement configured.
- `--require-mode {all,any}` (default `all`): `all` means every listed
  feature must be present in the query fingerprint; `any` means at
  least one must be present.
- **v1 is exact-feature only.** Residue-level requirements (e.g. "any
  interaction at residue A:PHE295, regardless of type") and
  reference-derived requirements (e.g. "require every reference
  hydrogen bond, whatever they happen to be") are not implemented --
  see the design audit for why. A user wanting the reference-derived
  equivalent today can read the reference's own feature breakdown from
  `--comparison`/`--screening` output and pass those exact features
  explicitly.
- **A required feature must be representable inside the active
  feature policy.** If `--interaction-types`/`--residues` (etc.)
  would make a required feature impossible for *any* fingerprint to
  ever contain, this is rejected at startup, before any file is
  touched -- not a per-run screening outcome.
- **A required feature absent from the reference's own fingerprint
  produces a warning, not a rejection.** This is a real, if unusual,
  analysis question (testing an independent structural criterion
  rather than reference-retention) -- the run proceeds.
- **Every screened compound/pose is retained in the output, labeled
  pass/fail** -- rows are never silently dropped for failing a
  requirement. Evaluation is fully independent per pose: two poses of
  the same compound can pass/fail differently, and this is expected,
  real signal -- no compound-level aggregation is performed.
- **Provenance**: `screening.csv`/`retention_detail.csv` carry
  `requirement_policy_id`/`requirement_policy` (blank when no
  requirement is configured) plus `required_feature_count`/
  `matched_required_feature_count`/`missing_required_feature_count`/
  `required_feature_fraction`/`required_feature_pass` (`screening.csv`)
  and `matched_required_features`/`missing_required_features`
  (`retention_detail.csv`).
- **Terminology matters: `required_feature_pass` is not a "hit."**
  Dock2MD has no biological, pharmacological, or experimental basis to
  label any compound a hit, lead, or active. This column states only
  whether a specific, user-named, PLIP-derived interaction pattern was
  retained -- a syntactic/geometric fact about the fingerprint, never
  a claim about biological activity.

## 7a. `export-dataset` — a model-ready bundle (DD-362)

`export-dataset` takes a finished interaction dataset and writes one
folder that can be loaded straight into pandas, scikit-learn or a
pharmacophore tool. It joins what earlier commands already wrote. It
does not run docking or PLIP again, and it does not train anything.

```bash
dock2md export-dataset -i output/interactions.csv -o output/model_dataset \
    --actives   chembl_output/CHEMBL220_chembl_metadata.csv \
    --inactives chembl_output/CHEMBL220_chembl_inactives_metadata.csv
```

Only `-i` and `-o` are required. `interactions.summary.csv` must be next
to `interactions.csv`; `interactions.coordinates.csv` is used when it is
there.

**From the input files, with one template (DD-404).** Write a copy of
the template into your project folder, edit it, check it, and run it:

```bash
dock2md export-dataset --write-template model_dataset.yaml
dock2md validate-config model_dataset.yaml      # checks it; docks nothing
dock2md export-dataset --config model_dataset.yaml
```

That one file takes the work from the receptor and ligands to this
bundle. Like `md_batch.yaml`, each step is a set of options with an
`enabled:` switch. Only the enabled option is read, so the others can
keep their example values.

- **`docking`** — enable exactly one option:
  - `basic_settings` docks with the settings written in the file:
    receptor, ligands, engine, exhaustiveness, poses, box and workers. It
    ranks by docking score.
  - `workflow_template` docks with your own copy of
    `workflow_standard.yaml`, for a score
    gate, binding requirements, filters or a fused ranking. Your file is
    used as it is and never edited. Its paths are read the way
    `dock2md run` reads them, from the folder you run the command in; the
    run says so when that is not the workflow file's own folder.
  - `finished_run` docks nothing and reads an `interactions.csv` that
    `dock2md run` wrote earlier or elsewhere.
- **`md_simulation`** — enable at most one option; with none enabled, no
  MD is run:
  - `simulate` runs MD on pose 1 of the best `top` compounds, through
    `md batch`. Pose 1 is used because the pharmacophore is built from
    it. When `dataset.actives` is given, only compounds labelled active
    are candidates, because the pharmacophore is then built from the
    actives: MD annotates the features the query is made of, not those of
    a well-docked inactive. If fewer actives are ranked than `top`, the
    run says so and simulates those.
  - `finished_runs` reads MD you already ran on this docking run's
    complexes, as a folder or a CSV, the same input `--md-runs` takes.
- **`dataset`** holds this command's options: activity files (`actives`, `inactives`, optional `label_id_column`), a shared feature schema, and the opt-in pharmacophore settings (`pharmacophore: false` by default; pharmacophore query generation is experimental, DD-424/EV-BENCH-272).

**Changes made to your workflow, all printed before the run.** These
are the only changes made to a `workflow_template`, and none of them
changes a result:

- its three output paths move into the template's `output` folder;
- with MD, the complexes and 3-D structures that MD starts from are
  kept, even if your file says `false` (`workflow_standard.yaml` ships
  `keep_complexes: false`);
- with `simulate`, a workflow that has no `ranking:` section is ranked by
  docking score.

A workflow that switches ranking off while `simulate` is enabled is
refused rather than overridden.

**The MD template.** As in `md_batch.yaml`, this file decides *which*
runs happen (`top`, `replicas`), and the MD template named in
`md_setup` decides the science: force field, protocol and production
length.

- If `md_setup: md_standard.yaml` names a file next to
  `model_dataset.yaml`, that copy is used.
- If there is no copy there, the shipped `md_standard.yaml` (or
  `md_charmm.yaml`) is used, and the run says so.
- Each replica is its own MD run (DD-406). All replicas start from the
  same docked complex and settings, and each has its own recorded seed:
  `protocol.seed` in its setup file and in its run manifest. A seed the
  MD template declares gives replica k that seed + k − 1, as in
  DD-139; otherwise the seeds are drawn once and kept in
  `md/md_state.json`. Each run prepares its own system, so replicas
  differ in their initial velocities and in ion placement. The solvent
  placement is the same.
- `replicas` here replaces the MD template's `execution.replicas`, and
  the run says so too. The shipped templates set 1, and the dataset card
  asks for 3.
- The MD template is read before any docking starts, so a broken one is
  reported straight away.

Everything is written under the template's `output` folder:

- the docking outputs;
- `docking_workflow.yaml`, the exact workflow the docking ran from;
- `md/`, with `md_setup.yaml` (the settings every run shares), `setups/`
  (`run_NNN.yaml`, one per compound and replica), `md_batch.yaml` and the runs;
- `model_dataset/`, this bundle.

Relative paths in the template are read from its own folder.
`--overwrite` means "dock again", and `--quiet` can also be added. Any
other flag is refused alongside this file, because the file holds the
whole configuration.

**Cost.** MD takes hours per run on a GPU and days on a CPU. The defaults
are 3 compounds × 3 replicas × 10 ns, which is nine runs. That is the
lower end of what published MD re-scoring used; see "How much MD" below.

**Stopping and running again.** Run the same command again after a stop
or a failure:

- Docking that finished under the same docking configuration is not
  repeated. `output/end_to_end_state.json` records that configuration.
- Finished MD runs made with the same MD settings are skipped.
  `output/md/md_state.json` records those settings and the seeds.
- A larger `replicas` adds runs and keeps the finished ones with their
  seeds: 3 → 5 runs only replicas 4 and 5. Runs are ordered replica by
  replica, so new ones only append.
- The dataset is written again.

Changing only the dataset options never causes a new docking or MD run.
These cases are refused rather than mixed:

- The docking on disk came from another docking configuration, or from a
  run made without this file. Use a new `output` folder, `--overwrite`,
  or enable `finished_run`.
- The MD folder holds runs for a different top-N, or made with other MD
  settings, such as another production length or force field. Finished
  runs would otherwise be reused under the new settings.
- The MD folder holds more runs than this file asks for, from a smaller
  `replicas`. The dataset reads every run in the folder.
- The MD folder holds runs in DD-404's first layout, with all of a
  compound's replicas inside one run, which cannot be added to.
- The MD folder holds runs from an earlier docking when docking is about
  to run again.

For the MD cases, move the folder aside or use a new `output`. All steps
run on this machine.

**The older file (DD-402).** An `export_dataset.yaml` made from the
earlier template is still read. It has a `meta.version: 1` and an
`export_dataset:` block whose keys are this command's flags, and a flag
you type wins over the file. The manifest records whichever config file
was used, with its checksum. Unknown keys, wrong types and `***`
placeholders are refused in both formats.

The folder holds seven files. `compounds.csv` has one row per compound
and pose: its processing status, docking score, a SMILES, and the
activity label when an activity file was given. The SMILES is the
activity file's when it has one. Otherwise it is computed from the
docked ligand's `ligands/<identifier>.sdf`, which `run` keeps by default
whenever poses or complexes are kept. `smiles_source` says which.
`murcko_scaffold` is that SMILES's Bemis-Murcko scaffold, for splitting
train and test by scaffold. It is blank when the molecule has no ring.
`md_simulated` covers each compound/pose row (DD-407):

- It is 1 when that pose has at least one MD trajectory that was analysed
  and joined into the occupancy files, whatever the number of replicas.
- It is 0 for a pose that was not simulated, or whose runs were
  unfinished or failed and were skipped. Such a pose has no MD data,
  never zero occupancy.
- It is blank when the export was given no MD runs.
When activity files are given, the card also states the potency cutoffs
that defined active and inactive. They are read from the provenance JSON
that `dock2md chembl retrieve` writes beside them. Compounds between the
cutoffs are in neither class, so the labels cover a pre-selected range.
Every table is keyed by `identifier` and `pose`, so the matrix and the
labels join with one `pandas` index; the card shows how.
`features_binary.csv` and
`features_quality.csv` are the same matrix twice, rows being poses and
columns being `chain:residue:interaction_type` features: the first says
whether the interaction is present, the second grades it from 0 to 1 by
how well formed it is, from its distance (the grading ranking already
uses, DD-179). An interaction exactly at the detection cutoff is
present and still grades 0, so take presence from `features_binary.csv`
(DD-428). `feature_schema.csv` lists the columns. `pharmacophore_points.csv`
has one typed 3D point per interaction. `dataset_manifest.json` records
the inputs with their checksums and the counts, and `DATASET_CARD.md`
explains every column and states what the data cannot support. Read the
card before using the data.

**Activity labels.** The join is exact on the compound identifier:
`export-dataset` auto-detects `molecule_chembl_id` (from `dock2md chembl
retrieve`) and then `identifier`, or you can name any custom column via
`--label-id-column` (`dataset.label_id_column` in `model_dataset.yaml`).
A molecule's records are reduced to one row: `pchembl_median`, with
`pchembl_min`, `pchembl_max`, `n_pchembl_values`, `n_activity_records`,
`activity_types`, `n_assays` and `n_documents` beside it, so one number
is never shown without how many measurements it stands for. Only
numeric `pchembl_value` entries enter the median. A compound present in both
files is labelled `conflict`. If an activity file is given and matches no
compound at all, the command stops instead of writing an unlabelled
dataset.

**The same columns for a second dataset.** Feature columns are whatever
the dataset contains, so two exports generally differ. To give a test or
external set the columns of a training set, pass the training set's
schema:

```bash
dock2md export-dataset -i test_run/interactions.csv -o test_dataset \
    --feature-schema-input train_dataset/feature_schema.csv
```

A schema feature the second dataset never shows becomes an all-zero
column. A feature it shows that is outside the schema is left out and
listed in the manifest.

**Pharmacophore points.** `feature_type` is the ligand's role in the
interaction (`donor`, `acceptor`, `hydrophobic`, `aromatic`, `positive`,
`negative`, `halogen`, `metal`), `x/y/z` is where on the ligand it sits
and `partner_x/y/z` is the protein-side point, which gives a direction.
Points are in the frame of the docking output, so every compound docked
to the same receptor file can be overlaid without alignment. A dataset
written before Dock2MD kept interaction coordinates has no points file,
and the card says so.

**A pharmacophore query (`--pharmacophore`, DD-385).** Adds
`pharmacophore.json`, a query file for [Pharmit](https://pharmit.csb.pitt.edu)
(load it as a session), and `pharmacophore_features.csv`, the same
features as a table. The points of pose 1 of every compound labelled
active are grouped by class: points within 1.5 Å across compounds become
one feature. With no activity files, every compound in the matrix is
used. Pose 1 is the engine's first pose, which is not always the pose the
run ranked (`representative` in `compounds.csv`): GNINA ranked by
`minimizedAffinity`, for one, can rank another. A compound with no pose-1
rows (pose 1 not analysed, or analysed beside the representative with a
failed reconstruction or no PLIP interaction; the run's files do not say
which) is left out, and the export warns and names it in the manifest's
`population_rule` (DD-423). A feature is written when at least half of those compounds have it
(`--pharmacophore-min-support`). The five best supported are switched on
(`--pharmacophore-max-enabled`), because Pharmit requires every
switched-on feature to match and a query with too many finds nothing.
The rest are written switched off, so you can turn them on in Pharmit.
The table gives each feature's support, the residues behind it and, with
`--md-runs`, its MD occupancy. Halogen and metal points have no Pharmit
class and are counted, not written. The query is a hypothesis from docked
poses of one receptor and has not been validated by screening. A query
made from docked poses is strict against a library of generated
conformers: in one check (`EV-BENCH-268`), a five-feature query written
from one active's own pose was satisfied by that docked pose but by none
of the same compound's 50 RDKit conformers (two three-feature subsets of
it were matched by 1 and by 37 of the 50). If you screen a conformer
library, you may get few hits with five features; lower
`--pharmacophore-max-enabled`, or switch features off in Pharmit.

Pharmit does not perceive some of the query's points on the molecules
it searches (DD-420, DD-422; open findings, DD-428). A `Hydrophobic`
point sits on one ligand carbon, while Pharmit perceives hydrophobic
features at the centres of carbon groups. An `Aromatic` point can sit on
a planar ring that is not aromatic (an isatin, a lactam), where Pharmit
perceives none. In one check on AChE (`EV-BENCH-273`), single-compound
queries with a hydrophobic feature switched on retrieved the pose they
were built from in 13 of 85 cases. Switch such features off in Pharmit,
or test the query on known actives, before relying on its hits.

A correction that moved each hydrophobic point to its group's centre and
left the non-aromatic rings out was implemented and evaluated
(`EV-BENCH-272`, DD-424). It was not shipped: it failed its frozen
specificity criterion, and with it the default export of a realistic
one-target set refused, because the moved points no longer reached the
support the query needs. Nothing from it is in this version.

```bash
dock2md export-dataset -i output/interactions.csv -o output/model_dataset \
    --actives chembl_output/CHEMBL220_chembl_metadata.csv --pharmacophore
```

**MD occupancy (`--md-runs`, DD-384).** When some docked poses were also
simulated with `dock2md md run`, list them in a CSV:

```csv
identifier,pose,workspace
CHEMBL502,1,md/CHEMBL502_pose1
CHEMBL502,1,md/CHEMBL502_pose1_replica2
```

Each row is one MD workspace, or one replica folder, and the pose it
started from. Relative paths are read from the CSV's folder. Several
rows for one pose are replicas. The export then adds `md_occupancy.csv`,
one row per trajectory and feature, with frames present and analysed
and whether the docked pose made the contact. It also adds
`features_md_occupancy.csv`, the docking matrix's columns for the
simulated poses, holding the mean occupancy over their trajectories. 0
means the contact was never seen in a residue that is in the system. A
blank means the residue is not in the simulated system, so the contact
cannot be measured. A pose that was not simulated has no row. Which
workspace simulated which pose is your statement; the export refuses it
where the workspace contradicts it:

- the workspace records another compound of the dataset
- none of the docked pose's residues is in the simulated system, as in a
  workspace analysed before Dock2MD restored chain ids, which names
  every chain `X`
- its occupancy and frame files come from different analyses

Set `input.*.identifier` in the MD config to the docking identifier so
the check can confirm the mapping; otherwise the default `LIG` is
reported as unverified. Occupancy is per residue and interaction type,
over frames that start from the equilibrated system rather than the
docked pose.

**How much MD.** Simulate only the few compounds you want to look at
closely. Each one costs hours on a GPU and days on a CPU. Plan on at
least three replicas of at least 10 ns per pose. Published MD re-scoring
of docked poses ran three 100 ns replicas per complex, and 10 ns already
gave most of the gain (Guterres and Im, *J. Chem. Inf. Model.* 2020). The
export warns, and the dataset card says, when the runs are shorter or
fewer. They are still used, but read their occupancy as a smoke test.
A single short run cannot tell a right pose from a stable wrong one. In
EV-BENCH-267 a docked donepezil pose 8.8 Å from the crystal pose kept
its own hydrogen bond for the whole 1 ns run. The same paper found that
even 100 ns does not correct a pose more than 5 Å wrong. MD occupancy
annotates the pharmacophore features. It does not select or validate
them.

**MD covers a selection, so keep it out of ML features.** Only the
simulated compounds have MD data. They were chosen before MD:
`model_dataset.yaml` picks the top-ranked compounds, or with activity
labels the top-ranked actives, and the card says which. Runs you give
`--md-runs` were chosen by you. Either way, having MD data depends on
that choice and is not missing at random. A
model given MD occupancy across compounds can learn which compounds were
simulated rather than what separates actives from inactives. Train on the
docking features. Use MD occupancy to annotate the simulated poses, unless
every class was simulated comparably.

**Baselines.** In Dock2MD's own pre-specified test on one AChE set (DD-370,
`EV-BENCH-265`), adding these interaction features to ECFP4 gave no
evidence of a better ROC-AUC. The difference was -0.007, with a 95 %
interval of -0.026 to +0.013. That is one target and one setup, not a
result for every target. There, the interaction features alone were not
shown to beat heavy-atom count either. Compare any model with a
ligand-only baseline (for example ECFP4), a docking-score baseline and a
size baseline (`heavy_atom_count`), split by `murcko_scaffold`, before
crediting the interaction features.

**Pharmacophore settings are defaults.** Points are grouped within 1.5 Å,
and that radius is fixed. A feature is written when at least
`pharmacophore_min_support` of the compounds have it (default 0.5). The
`pharmacophore_max_enabled` best supported are switched on (default 5).
These are operational choices, not established values. Export again with
other values to see how much the query depends on them. Whether a query
retrieves actives needs a screening test of its own, against known
actives and inactives. Dock2MD's one such test (DD-409, on AChE) could
not answer the question: the default queries were searchable in only 8
of 25 splits (`EV-BENCH-269`).

A typical path is to dock with `--keep-complexes` and run `dock2md md run`
(or `md batch`) on the chosen complexes with the shipped `md_standard`
template, with `input.complex.identifier` set to the docking identifier.
The template's default production of 10 ns meets the length guidance,
and `execution.replicas: 3` gives the replicas. Then pass the folder
that holds the MD runs instead of a CSV:

```bash
dock2md export-dataset -i output/interactions.csv -o output/model_dataset \
    --md-runs md_runs/ --pharmacophore
```

**`--md-runs` with a folder (DD-401).** Each finished MD run under the
folder records the SHA-256 of the complex it started from, in its
`run_manifest.json`. The export hashes the complexes the docking run
kept in `complexes/`, next to `interactions.csv`, and matches the two.
That names the exact docked pose of every run, so no CSV is needed. A
replicated run gives one row per `replica_NN` folder. The mapping used
is written to `md_runs_resolved.csv`, with the matched complex and its
digest. The export refuses:

- a run that records no complex digest, because it ran before Dock2MD
  recorded input digests
- a run whose complex is none of this docking run's kept complexes
- a complex file name that does not name exactly one compound

Use a CSV for those. A folder that holds an MD ledger but no manifest
is an unfinished or failed run; it is skipped, with a warning. With a
CSV, list each `replica_NN` folder as its own row.

**What it does not do.** A docked pose is a prediction, and nothing in
the export checks it. Poses of one compound are not independent samples,
so split by `identifier`, never by row. Molecular dynamics results are
included only for the runs `--md-runs` names or finds.

## 8. `screen`

```
dock2md screen -r RECEPTOR -d DOCKING [-l LIGAND] [--ligand-dir LIGAND_DIR]
               [--pose POSE] [--mode {auto,md,visualization}] [--include-hetatm]
               [--no-validate] [--fetch-pubchem] [--identifier-source {auto,pubchem}]
               --reference-id ID --reference-pose POSE -o OUTPUT
               [--keep-complexes] [--keep-plip-output]
               [--scores-input CSV] [--scores-output]
               [--score-cutoff FLOAT] [--top-percent FLOAT] [--top-n INT]
               [--selection-unit {compound,pose}]
               [--interaction-types TYPE [TYPE ...]]
               [--exclude-interaction-types TYPE [TYPE ...]]
               [--residues CHAIN:RESNAME_RESNUM [...]]
               [--exclude-residues CHAIN:RESNAME_RESNUM [...]]
               [--require-features FEATURE [FEATURE ...]]
               [--require-mode {all,any}]
               [--overwrite] [--quiet]
```

Orchestrates `interactions` and `fingerprint` behind one command:
reconstruct + PLIP-analyze, then fingerprint and compare every
compound/pose against one explicitly selected reference. Introduces no
new scientific calculation -- everything is exactly what
`interactions`/`fingerprint` already compute.

**`--mode` follows the identical MD-only policy as `interactions`** (see
§6) -- only `md` is accepted; both `auto` and `visualization` are
rejected with the same explanatory error.

```bash
dock2md screen -r receptor.pdbqt -d docking_dir/ --ligand-dir ligands/ \
    --reference-id 1234 --reference-pose 1 -o out/
```

**`--reference-id`/`--reference-pose` are both required** -- a
reference is never auto-selected.

**Default output layout** (always exactly these 7 files inside
`<output>/`):

```
interactions.csv
interactions.summary.csv
interactions.coordinates.csv
fingerprints.csv
comparison.csv
screening.csv
retention_detail.csv
```

The dense feature matrix and the O(n^2) pairwise similarity matrix are
**not** produced by `screen` -- run `fingerprint` directly for those.

`--keep-complexes`/`--keep-plip-output` here are boolean flags (unlike
`interactions`' directory-valued versions) -- when given, they save
into fixed subdirectories `<output>/complexes/` and
`<output>/plip_output/<identifier>_pose<N>/` respectively.

`--scores-output` here is also boolean -- writes the audit CSV to the
fixed path `<output>/docking_scores.csv`.

**Mixed success/failure behavior**: one compound's failure does not
abort the run; it is recorded in `interactions.summary.csv` and simply
excluded from `fingerprints.csv`/`comparison.csv`/`screening.csv`.

**Docking-score preselection happens before reconstruction/PLIP** --
rejected candidates never reach the expensive reconstruction or PLIP
stage at all.

**Feature-policy filtering** (`--interaction-types`/
`--exclude-interaction-types`/`--residues`/`--exclude-residues`) is
identical to `fingerprint`'s (§7) -- see that section for the full
flag semantics, provenance columns, comparison-compatibility rules,
and the reference-policy-empty rejection behavior. `screen` and
standalone `fingerprint` resolve equivalent filter definitions to the
same `feature_policy`/`feature_policy_id`.

**Required-feature screening** (`--require-features`/`--require-mode`)
is likewise identical to `fingerprint`'s (§7) -- same flags, same
`requirement_policy`/`requirement_policy_id` provenance, same
FeaturePolicy-incompatibility hard-reject, same reference-absence
warning, same terminology discipline (`required_feature_pass` is never
a "hit").

## 8a. `run` — docking execution + master workflow (`--config`)

`dock2md run` prepares a raw ligand library, runs a **real docking
engine**, and streams normalized interactions — the execution
counterpart to `interactions` (which reads pre-existing docking output).
See DD-047/DD-048 for the execution/box architecture.

The workflow YAML (below) is specifically for this entry point:
receptor + ligand library, Dock2MD runs the docking itself. If you
already have docking output on disk, use `interactions`/`screen`
(§6/§8) instead; if you already have reconstructed complexes, use
`build`/`compare` (§3/§5) instead — neither has a YAML form today
(templates shipped by `dock2md init` say the same thing inline).

Two forms:

**1. Flag form (unchanged):**

```bash
dock2md run -r receptor.pdb --ligands library.sdf -o interactions.csv \
    --score-threshold -7.0 --engine vina --box-center 10 12 -4 --box-size 22 22 22
```

**Exit status and `--strict`.** By default `run` and `dock` exit 1 only when *every* compound
failed (DD-372); when some failed, or the score gate removed them all, the exit status is 0 and
the failures are WARNING lines, one closing warning naming the counts, and `failed` rows in the
summary CSV. A script that needs to know passes `--strict` (a command-line flag only, not a YAML key):
the run then exits 1 when any compound failed or when no compound passed the gate (including
when none was found). Every output is written either way. A resumed run is not judged.

**2. Master workflow form (`--config workflow.yaml`, DD-049/DD-050):**

```bash
dock2md run --config workflow.yaml
```

The master workflow adds **interaction eligibility** and **compound-level
ranking** on top of the docking run, producing `final_ranking.csv`. A
complete, commented template ships as `workflow_standard.yaml` (via
`dock2md init --template standard`, or in `src/dock2md/templates/`); copy
it and delete any section you don't need — the YAML is modular. A smaller
starting point is `workflow_minimal.yaml`.

`docs/examples/workflow_legacy_v1.yaml` is retained as the reference
example of the superseded schema v1 vocabulary, which the parser still
accepts. Use it when maintaining an older workflow, not when writing a
new one (DD-127).

### Docking only: `dock` (the standalone docking capability, DD-089)

`run` is the whole pipeline fused into one command. When you want
docking as a *separate stage* — to save the raw poses and reconstruct,
analyze, or rank them later, on their own schedule — use `dock2md dock`:

```bash
dock2md dock -r receptor.pdb --ligands library.sdf -o poses/ \
    --score-threshold -7.0 --engine vina --box-center 10 12 -4 --box-size 22 22 22
```

`dock` prepares the library, runs the engine, applies the same absolute
score gate (DD-024), and writes the raw poses to the `-o` directory (one
subdirectory per compound, plus a `docking_summary.csv` of what docked).
Re-running into the same `-o` needs `--overwrite`, which replaces the
previous run's pose subdirectories (see Retained-output layout).
It stops there — **no reconstruction, PLIP, or ranking**. Those are the
separate `batch`, `interactions`, and `rank` capabilities, which consume
these poses:

```
dock  →  batch  →  interactions  →  rank  →  md run
```

`dock` accepts the same docking inputs `run` does (receptor, ligand
library, box/autobox, engine, flexible side chains, `--config` for a
docking-only workflow YAML), and it is the *same* docking implementation
— internally it is `run` with docking-only execution, so a pose docked
via `dock` is identical to the same pose inside a fused `run`. Everything
downstream (`batch -d poses/`, `interactions -d poses/`) discovers the
saved poses recursively, so you can start a project from `dock` output —
or from any docking output you bring yourself — without re-docking.

**What `--ligands` accepts (shared by `dock` and `run`).** A single
library file (multi-record `.sdf`, `.mol2`, `.smi`/`.smiles`, or a
`.csv`/`.tsv`/`.xlsx` table), an annotated ligand `.pdbqt` (DD-043), a
literal SMILES string, or — DD-091 — a **folder of per-molecule ligand
files** loaded as one combined library. The folder form is for the
common "one molecule per file" layout: Dock2MD reads every `.sdf`/`.sd`/
`.mol2`/`.smi`/`.smiles` file in the folder (filename-sorted, non-ligand
files ignored) and docks them together. A file with no name inside it
docks under its **filename** (so `100003687_uff.sdf` becomes compound
`100003687_uff`), while a name declared inside the file always wins.
Tables are *not* collected from a folder (a folder of spreadsheets is
not a library) — point `--ligands` at the single file.

**Docking-ready PDBQT ligands (DD-092).** For `dock` (and any
docking-only run), an already-prepared ligand `.pdbqt` — e.g. from PyRx
or AutoDockTools — is docked **as-is**: no re-embedding, no
re-optimization, no Meeko round-trip ("already minimized, don't
re-process it"). A single `.pdbqt` file, or a **folder** of them, both
work. This deliberately relaxes DD-043 (which rejects a bare PDBQT as a
*reconstruction* source) only for docking, where no reconstructed
chemistry is needed — Vina/Smina/GNINA consume the PDBQT natively. The
full `run` pipeline still requires real chemistry (an annotated PDBQT, a
companion SDF/MOL2 via `--ligand-reference`, or an SDF/SMILES library),
because it reconstructs and analyzes interactions.

**PDB ligands (DD-094).** A small-molecule `.pdb` — a co-crystal ligand
exported to PDB, a PyRx PDB ligand — is accepted as a ligand (single file
or a folder of them). Because a PDB has no bond orders, they are perceived
from the real geometry via Open Babel (the same approach PyRx uses), and
explicit hydrogens are added; the molecule docks under its filename.
Perception is only as good as the input geometry — for guaranteed
chemistry, provide SDF/MOL2/SMILES. (A `.pdb`/`.pdbqt` file also works as
the `--autobox-ligand` binding-box reference.)

**Element-less receptor PDBs (DD-093).** A receptor `.pdb` that omits the
element column (columns 77-78) — common for GROMACS-minimized structures
— is normalized automatically before engine preparation (elements
inferred from atom names), so it no longer crashes Meeko with
`Element '' not found`. No flag or manual fix needed; a well-formed
receptor is passed through untouched.

### Ligand-library ingestion flags

Only relevant when `--ligands` points at a CSV/TSV/XLSX table or an
unannotated PDBQT. Each has a CLI flag and a YAML key (`ligand_preparation:` for the first three, the top-level `ligand_reference:` for `--ligand-reference`):

- `--smiles-column NAME`: explicit SMILES column name for a table
  input. Auto-detected only from `{smiles, canonical_smiles,
  isomeric_smiles}` (case-insensitive, exact match) when omitted —
  ambiguous or absent auto-detection is a hard error, never a guess
  (DD-044).
- `--id-column NAME`: explicit identifier column name for a table
  input. Auto-detected only from `{id, cid, compound_id}` when
  omitted; a table with no identifiable ID column falls back to a
  synthetic `row_<n>` identity (DD-044), never a guessed column.
- `--sheet NAME`: explicit sheet name for a multi-sheet XLSX
  workbook — required if the workbook has more than one sheet.
- `--ligand-reference PATH`: companion SDF/MOL2 chemistry source for
  an **unannotated** ligand PDBQT `--ligands` input (DD-043). The
  PDBQT supplies real, docking-ready geometry/atom-types; this file
  supplies trusted chemistry (bond order/aromaticity/stereochemistry),
  reconciled through the same `AtomMapper`/coordinate-transfer
  machinery reconstruction already uses. Ignored for every other
  `--ligands` input type. An already-`REMARK SMILES`-annotated PDBQT
  needs no reference at all; an unannotated PDBQT given with no
  reference is rejected outright.

### Chemistry/embedding flags

- `--n-conformers N`: ETKDGv3 conformer count for SMILES/no-3D ligand
  input (DD-041). Default: 15. Ignored for input that already carries
  valid 3D coordinates (preserved by default — see
  `--optimize-existing-3d` below).
- `--embedding-seed N`: random seed for ETKDGv3 conformer embedding.
  **Default: 42 (deterministic)** — unlike GROMACS's own `gen-seed`
  (§8c), this one already defaults to a fixed, reproducible value
  rather than a randomize-per-run sentinel, so no explicit action is
  needed for reproducible ligand-embedding results.
- `--optimize-existing-3d`: opt-in. Re-optimizes (MMFF94/UFF) a
  ligand's already-valid input 3D conformer in place, instead of
  preserving it as-is (the default, DD-039). Off by default because a
  real benchmark found this moves heavy atoms ~0.4 Å even when nothing
  was wrong with the input.
- `--allow-salts`: opt-in. Accepts a multi-fragment (salt)
  SMILES/structure and keeps only its largest fragment. Default:
  rejected outright (DD-045) — Dock2MD never silently auto-desalts.
- `--undefined-stereo {warn,refuse}`: policy for 2-D/SMILES inputs that
  leave one or more stereocentres or E/Z double bonds unspecified before
  3-D embedding (DD-500). Default: `warn` (preserves DD-480's warning and
  `stereochemistry_source=arbitrarily_assigned_during_embedding` flag).
  `refuse` rejects those inputs with `LigandPreparationError` before
  ETKDGv3 embedding while still accepting valid 3-D structures and fully
  specified/achiral SMILES.

### Modular YAML sections

| Section | Required? | Purpose |
|---|---|---|
| `meta.schema_version` | optional section; required *iff* `meta:` present | document/schema metadata (DD-052/DD-052B-1) |
| `receptor`, `ligands`, `output.interactions_csv` | required | inputs/outputs |
| `ligand_reference` | optional | companion SDF/MOL2 chemistry source for an unannotated PDBQT `ligands` input (DD-043; same as `--ligand-reference`) |
| `ligand_chemistry` | optional | DD-227 alias for `ligand_reference` — the same chemistry authority, named for what it supplies rather than for the file that supplies it. Never both in one document; the run manifest records the resolved path under `ligand_reference` either way. |
| `output.final_ranking_csv` | required *iff* `ranking:` present | ranked output |
| `output.run_manifest` | optional | structured run provenance (DD-050 §2) |
| `output.keep_complexes` | optional | permanently save each reconstructed complex. `true` writes to a fixed subdirectory of the run's output; an explicit path still works (DD-052C/DD-131; same as `--keep-complexes`) |
| `output.keep_raw_docking_output` | optional | permanently save each candidate's raw docking-engine pose, in `poses/`. `true` or an explicit path, as above (DD-052C/DD-131; same as `--keep-raw-docking-output`) |
| `output.keep_ligand_structures` | optional | save the 3-D SDF of every docked ligand, in `ligands/` -- what a pose needs to be re-analysed or handed to MD. **On by default whenever poses or complexes are kept**; `false` turns it off (DD-297; same as `--keep-ligand-structures`) |
| `output.keep_prepared_inputs` | optional | save what each ligand was docked from, in `docking_inputs/`, plus the prepared receptor, beside the results (DD-165; same as `--keep-prepared-inputs`) |
| `docking.engine` + tuning + `box` | optional (defaults) | which engine, box (DD-048) |
| `score_gate.threshold` | optional | DD-024 absolute streaming gate. Its sign must match the engine's score: Vina-family kcal/mol scores are lower-is-better (use a negative value such as -7.0), gnina `cnnscore`/`cnnaffinity` are higher-is-better. A threshold with the wrong sign passes almost every pose; `run`, `dock` and `validate-config` print a warning for it (the sign only, never the magnitude); it is not refused, because positive scores exist |
| `interactions.enabled` | optional (default true) | `false` = dock-only: stop after docking, no reconstruction/PLIP (DD-141); requires `output.keep_raw_docking_output`; a `ranking:` section may use docking-derived metrics only (DD-468) |
| `ligand_preparation` | optional | how the library is read and prepared — `smiles_column`, `id_column`, `sheet`, `allow_salts`, `undefined_stereo`, `optimize_existing_3d`, `n_conformers`, `embedding_seed` (DD-141, DD-500) |
| `complex_reconstruction` | optional | `include_hetatm`, `validate` (DD-141) |
| `interactions.poses_per_compound` | optional (default 1) | analyze more than one pose per compound (DD-134); see "Analyzing more than one pose per compound" below |
| `binding_requirements` / `complex_requirements` (or, deprecated, `eligibility`) | optional | hard biological gate — see "Ranking-configuration vocabulary" below for the two spellings |
| `ranking` | optional | compound ranking → `final_ranking.csv` |
| `flexible_docking` | optional | named side-chain-flexible residues (DD-054); vina/smina/gnina only (DD-054B) |
| `property_filter` | optional | remove compounds before docking, by RDKit descriptor thresholds (DD-055/DD-055A) |
| `admet_filter` | optional | remove compounds before docking, by ADMET-AI predicted probability (DD-056/DD-056A through DD-056E; 11 endpoints). Formerly `admet_prediction`, which still works with a deprecation warning (DD-142) |
| `execution.workers` / `execution.resume` | optional | parallel execution (DD-058C/DD-058D) + checkpoint/resume across compounds (DD-058E/DD-133); see "Parallel execution" and "Checkpoint and resume" below |

Unknown keys are a **hard error** (a typo never silently degrades a run).

`property_filter` and `admet_filter` can also be written in their own file and
loaded alongside the workflow YAML with `--filter-config`, instead of inline
here — see "Splitting filtering into its own file" below (DD-160).

### Ranking-configuration vocabulary: new vs. old (DD-074)

Dock2MD's binding-requirements/ranking sections have two vocabularies
today. Both work; the new one is recommended for anything you write
from now on, and is what `dock2md init --template standard` generates.

**New vocabulary** (biological-intent names, requires `meta.schema_version: 2`):
`binding_requirements` (flat "all of these residues matter" list — the
common case), `complex_requirements` (the AND/OR-tree escape hatch, for
genuine "this OR that" logic), `important_residues`, `reference_compound`,
and the nested `ranking.metrics: {name: {weight: N}}` form. See
`docs/RANKING_REDESIGN_PROPOSAL.md` for the full design rationale and
mathematical description.

**Old vocabulary** (deprecated, not removed — still fully supported):
`eligibility`, `key_contacts`, `fingerprint_reference`, and the parallel
`ranking.metrics: [...]` / `ranking.weights: [...]` list form. Using any
of these emits a one-line `Warning: '<key>' is deprecated...` when you run
`dock2md run --config ...` — never a failure, and never printed more than
once per section regardless of how many entries it contains.

**You must use exactly one vocabulary per document, not a mix.** Combining
`eligibility` with `binding_requirements` (or `key_contacts` with
`important_residues`, or list-form `metrics` with the nested-dict form) in
the same file is a hard config error — pick one. `ranking.binding_site`
(backing the `binding_site_coverage` metric) and the purely-new metrics
`hydrogen_bonds`/`binding_site_coverage` are the one exception: they have
no old-vocabulary equivalent to conflict with, so they work in either an
old-vocabulary or a new-vocabulary document, and never require
`meta.schema_version: 2` on their own.

**Terminology mapping**, for updating an existing workflow YAML:

| Old term | New term | Notes |
|---|---|---|
| `eligibility` | `binding_requirements` (flat) / `complex_requirements` (AND/OR tree) | see §2 above for which one you need |
| `eligibility.mandatory` | `binding_requirements.essential_residues` / `complex_requirements.mandatory` | same split |
| `key_contacts` | `important_residues` | identical shape, same `weight`/`residue` fields |
| `key_contact_satisfaction` | `important_residue_coverage` | same real formula — this is a rename, not a behavior change |
| `fingerprint_reference` | `reference_compound` | identical shape (`interactions_csv`/`identifier`/`pose`) |
| `fingerprint_similarity` | `interaction_similarity` | same computation (Jaccard overlap of interaction features — not an RDKit/cheminformatics molecular fingerprint) |
| list-form `metrics: [...]` / `weights: [...]` | nested `metrics: {name: {weight: N}}` | removes a real error class (reordering one list without the other used to silently mis-assign weights) |
| `interaction_type` (leaf key, in `eligibility`/`key_contacts` only) | `interaction` (leaf key, in every new-vocabulary section) | old sections keep `interaction_type` forever; new sections always use `interaction` |

**Two genuinely new capabilities**, not renames of anything: `hydrogen_bonds`
(a real count of hydrogen-bond interactions the pose forms — a specific,
literature-characterized interaction type, distinct from a generic
"more interactions is better" count, which Dock2MD still does not
support) and `binding_site_coverage` (the fraction of a declared
`ranking.binding_site.residues` list the pose actually engages, any
interaction type, unweighted). Also new: `binding_requirements.mode:
penalize` — instead of excluding a compound that fails an essential
residue (`mode: filter`, the default), it keeps the compound ranked and
adds `essential_residue_satisfaction` (matched essential residues ÷ total
declared, the same real weighted-satisfaction formula as
`important_residue_coverage`/`key_contact_satisfaction`) as an ordinary
ranking metric.

**Migration timeline**: old vocabulary is accepted with a deprecation
warning as of this release; it will be removed at Dock2MD's next major
release. There is no forced deadline before then — migrate whenever is
convenient, using the table above.

### Docking box: explicit center/size vs. autobox (external file or receptor-embedded) (DD-048, DD-054D)

Three mutually exclusive ways to define the docking search space —
`docking.box` in YAML, or `--box-center`/`--box-size`/
`--autobox-ligand`/`--autobox-receptor`/`--box-padding` on the CLI.
Getting the autobox forms wrong is an easy, silent mistake, so this
section is deliberately explicit about what is and isn't verified to
work today.

**Explicit box** — `docking.box.center`/`docking.box.size`
(`--box-center`/`--box-size`). A plain Cartesian center + size in
Angstrom. `size` defaults to 20×20×20 Å; the center has no default. A
run that defines no box (none of the four modes below, or a `size` alone) is
refused with an error naming them (DD-464, #502). Dock2MD no longer falls
back to a box at the receptor centroid, which on the corpus receptors
enclosed hundreds of receptor atoms and held the whole crystal ligand in
one of eight. The run manifest records the box mode for every box
(`box_provenance.mode`, `explicit` for a plain center and size).

**Reference-ligand autobox (external file)** —
`docking.box.autobox_ligand`/`docking.box.padding`
(`--autobox-ligand`/`--box-padding`). Computes the box directly from a
real ligand structure's own 3D coordinates: center is the per-axis
coordinate-extrema midpoint, size is the per-axis extent plus
`2 × padding` (default 4.0 Å) — confirmed to numerically match real
Smina `--autobox_ligand`/`--autobox_add` and Meeko `--box_enveloping`
output. Every atom present in the file counts, hydrogens included
(DD-048): the same ligand written with explicit hydrogens gives a
slightly larger box than a heavy-atom-only file, and `dock2md box
--complex` likewise uses every HETATM atom of the ligand residue (a
crystal PDB normally has no hydrogens, so its box is heavy-atom-only by
that fact, not by a separate rule).

**Every box must overlap the receptor (DD-256).** Whatever its source,
the resolved box is refused before receptor preparation if it encloses
fewer than 5 receptor heavy atoms. The error gives the box, the
receptor's extent and where the box came from. The usual cause is an
`--autobox-ligand` file that has a 3D conformer but no *pose*: an RCSB
"ideal"/CCD SDF or an embedded conformer sits near the origin, not in
the binding site. Use the co-crystallized ligand from the same PDB
entry, `--autobox-receptor`, `autobox_residues`, or an explicit
`--box-center`. `dock` has no bypass. `validate-docking` applies the
same check to `--crystal-ligand`; `--allow-unaligned-reference`
bypasses it there.

**Receptor-embedded autobox (DD-054D)** —
`docking.box.autobox_receptor`/`docking.box.autobox_receptor_ligand`/
`docking.box.padding` (`--autobox-receptor`/
`--autobox-receptor-ligand`/`--box-padding`). Automatically identifies
the co-crystallized ligand still present inside the receptor PDB file
itself, computes the box from its coordinates (same extrema-midpoint +
padding formula as above), removes *only* that ligand, and prepares the
cleaned receptor for docking — all in one step, with no separate
reference file needed. See "Receptor-embedded autobox in detail" below.

**Binding-site residue autobox (DD-128)** —
`docking.box.autobox_residues`/`docking.box.padding`. Computes the box
from the heavy atoms of named binding-site residues, for the common case
where the active site is known by residue but there is no reference
ligand and no co-crystallized ligand to point at:

```yaml
docking:
  box:
    autobox_residues: [A:41, A:145, A:166]
    padding: 4.0
```

A residue is identified by its number **and its PDB insertion code**
(DD-352): `H:60` is the residue numbered 60 with a blank code, and
`H:TRP60D` (or `H:60D`) is the residue numbered 60 with code D. A bare
number never selects the insertion-coded residues that share it.

Residue tokens are **chain-qualified** (`A:41` or `A:HIS41`), or a
chainless residue *name* that exists in exactly one chain (`HIS41`,
resolved against the receptor, DD-128A). A bare residue number is
rejected rather than guessed at, since the same number usually exists in
every chain, and a chainless name found in several chains is refused
with every match listed. A residue absent from the receptor is refused
before anything is docked. The box encloses the selected residues'
coordinate extrema plus padding — never a centroid, which would place
residues at the edge of the selection outside the search box. The chosen
residues are recorded in the run manifest's box provenance.

The same mode is available on the CLI for `dock` and `run`, with or
without `--config`:

```bash
dock2md dock -r receptor.pdb --ligands lib.sdf -o poses --score-threshold -6 \
  --autobox-residues A:41 A:145 A:166 --box-padding 4
```

Like the other box modes, it is mutually exclusive with `--box-center`,
`--autobox-ligand` and `--autobox-receptor`. Combined with a YAML
`docking.box`, it is refused as a conflict rather than merged.

**What external-file autobox requires — verified against the current
code (`reference_box.py`), not assumed:**

- The reference must be a **separate file**, passed explicitly via
  `--autobox-ligand`/`docking.box.autobox_ligand`. This mode never
  reads the receptor itself — for that, use `--autobox-receptor`
  instead (DD-054D, above).
- Accepted formats: **SDF, MOL2, PDB, PDBQT** (including an unannotated
  PDBQT — coordinates only, no chemistry needed). **SMILES/`.smi` is
  rejected outright** — a freshly-embedded 2D→3D conformer has no
  relationship to a real physical binding site and Dock2MD never
  generates one to "rescue" a coordinate-less reference.
- Also rejected outright: more than one structure/record in the file,
  a disconnected/multi-fragment (salt) reference, and missing or
  non-finite coordinates.
- **Pointing `--autobox-ligand` at the full receptor file does not work
  as a substitute** for a real standalone ligand file — it fails with a
  clear error (the whole-protein bounding box exceeds `DockingBox`'s
  scientifically-plausible size bound, `[8, 50]` Å per axis). If your
  ligand is still inside the receptor file, use `--autobox-receptor`
  (DD-054D) instead of trying to point `--autobox-ligand` at the
  receptor.

**No cross-check exists between an external reference ligand and the
receptor.** `compute_reference_autobox` computes the box purely from
the reference file's own coordinates — it never checks that those
coordinates are anywhere near, or even in the same coordinate frame as,
the receptor. A reference ligand from the wrong coordinate system
produces a confidently-wrong box with no warning. (This risk does not
apply to `--autobox-receptor`, since the coordinates come from the
receptor file itself by construction.)

#### Receptor-embedded autobox in detail (DD-054D)

**Automatic detection policy.** Given a receptor PDB that still
contains its co-crystallized ligand, Dock2MD scans every HETATM group
and excludes, in order: waters (`HOH`/`WAT`/`DOD`/`H2O`), any group
covalently bonded to the protein backbone (detected via real `LINK` and
`CONECT` records — this covers modified residues like `SEP`/`TPO`,
glycans like `NAG`/`FUC`, coordinated cofactors like `HEM`, and
covalent inhibitors alike), metal ions and PLIP's curated
crystallization-artifact list (`biolip_list`: buffer components, ions,
cryoprotectants), and finally rejects disconnected/multi-fragment
groups (salts) or groups with missing/non-finite coordinates. Whatever
survives is the candidate. This policy was verified against a survey of
12 real PDB depositions (typical inhibitor complexes, ATP/ADP, NAD/FAD,
heme, metal ions, glycans, multi-ligand structures, covalent inhibitors)
— not designed around a single structure.

- **Exactly one survivor** → used automatically, no extra input needed.
  Every other excluded HETATM group is logged at INFO level with its
  exclusion reason, so a real ligand that happened to be excluded (e.g.
  a genuine covalent inhibitor) is never silently invisible.
- **Zero survivors or multiple survivors** → Dock2MD stops with a clear
  error listing every remaining candidate (chain, residue name, residue
  number, heavy-atom count). This is common in real depositions (e.g. a
  ligand present at two positions in the asymmetric unit) — resolve it
  with `--autobox-receptor-ligand`/`docking.box.autobox_receptor_ligand`
  (see below).
- **Multiple MODEL records** (NMR-style multi-model files) are rejected
  outright with a clear error — v1 does not guess which model to use.

**⚠️ "No automatic ligand candidate found" doesn't always mean your
receptor has no ligand.** Dock2MD intentionally excludes crystallization
additives and other `biolip_list`-listed artifacts during automatic
detection, and some of those HETIDs are also real, genuine ligands in
other structures (confirmed for real: `BEN`/benzamidine in a real
downloaded trypsin structure is both a common crystallization additive
*and* the actual bound inhibitor). If you can see your intended ligand
in PyMOL/Chimera but detection reports zero candidates, check the audit
log first — it names every excluded HETATM group and why — then specify
it explicitly with `--autobox-receptor-ligand`/
`docking.box.autobox_receptor_ligand` (the fully-qualified
`CHAIN:RESNAME:RESNUM` form, since the bare-name form only searches
already-surviving candidates and can't recover an excluded one either).

**Disambiguating explicitly.** `--autobox-receptor-ligand`/
`docking.box.autobox_receptor_ligand` accepts two forms:

- **A bare residue name** (e.g. `E20`) — the convenient form for the
  common case. Matched only against candidates that already survived
  the automatic exclusion policy above (i.e. the same pool "exactly one
  survivor" auto-selection draws from). If exactly one surviving
  candidate has that residue name, it's selected automatically; if more
  than one does (real depositions commonly place the same ligand at two
  positions in the asymmetric unit, e.g. `A:E20:604` and `B:E20:605`),
  Dock2MD stops with a clear error listing every fully-qualified choice;
  if none does, a "not found" error.
- **The fully-qualified `CHAIN:RESNAME:RESNUM`** (e.g. `A:E20:604`, or
  chainless `RESNAME:RESNUM` if unambiguous) — an explicit override that
  bypasses the water/biolip_list/metal-ion auto-exclusion entirely (so
  it also works for a real inhibitor that happens to share a HETID with
  a common crystallization additive).

The colon-delimited form is checked when the configuration is **read**
(DD-295), so `dock2md validate-config` and `run --config` refuse a
malformed one before anything is prepared. A two-part token is always
`RESNAME:RESNUM`, so `A:SB2` — a chain and a residue name with the number
left off — is refused with "residue number 'SB2' is not an integer"; write
`A:SB2:800`. The same grammar applies to the MD `ligand.resname` key.

Either form still refuses a covalently-linked group, since removing it
would leave a broken bond in the receptor — that is a structural safety
check, not a heuristic, and applies regardless of how the group was
selected. Note the fully-qualified form is a **different,
colon-delimited format** (`CHAIN:RESNAME:RESNUM`) from the
`CHAIN:RESNAMENUM` grammar used elsewhere (`flexible_docking`,
`eligibility`, `key_contacts`) — that grammar is genuinely ambiguous
for ligand HETIDs ending in a digit (e.g. `E20604` cannot be split back
into `E20` + `604` without a delimiter), so DD-054D intentionally uses
its own unambiguous format instead of reusing it.

**Output.** The cleaned receptor (co-crystallized ligand removed,
everything else — protein, waters, ions, other cofactors — preserved
byte-for-byte) is always written to `<output-dir>/receptor_autobox_cleaned.pdb`,
regardless of `--keep-*` retention flags — this file is preprocessing
provenance, not an optional docking artifact, since it's what was
actually prepared and docked. The original receptor file passed in is
never modified. Run manifests (`output.run_manifest`) record which
HETATM group was selected under `run_stage.box_provenance.receptor_ligand_id`
(e.g. `"A:E20:604"`), and the cleaned receptor's path under
`run_stage.output_paths.cleaned_receptor`.

**Known limitations.**
- Covalent-bond detection follows one hop from the candidate HETATM
  group; it does not recursively trace multi-residue glycan chains or
  branched covalent networks beyond directly-linked groups.
- Receptor files exported by some tools (observed with a real
  Discovery-Studio/SwissPDBViewer export) omit the element column
  (PDB columns 77-78) from every `ATOM` record. This is unrelated to
  autobox itself — it also blocks Meeko receptor preparation for the
  *explicit-box* and *external-file-autobox* workflows on the same
  file — but it's worth checking for if receptor preparation fails
  right after a successful "automatically identified receptor-embedded
  ligand" log line. Re-export with element columns populated, or fill
  them in yourself, before retrying.

#### Which option should I use?

**Workflow A — recommended.**

1. Download the original co-crystal receptor from the PDB.
2. Leave the co-crystal ligand inside the receptor — don't strip it.
3. Enable `--autobox-receptor`/`docking.box.autobox_receptor: true`.
4. Dock2MD will identify the reference ligand, compute the docking box
   from it, remove only that ligand, write
   `receptor_autobox_cleaned.pdb`, and prepare the cleaned receptor for
   docking — all automatically, no separate export step.

**Workflow B — alternative, for full manual control.** If you'd rather
inspect, edit, or independently verify the reference ligand yourself,
export the co-crystal ligand from the same structure (Discovery Studio/
Chimera/ChimeraX/PyMOL) as its own SDF/MOL2/PDB/PDBQT file and use the
existing `--autobox-ligand`/`docking.box.autobox_ligand` workflow. Both
are fully supported; Workflow A is simply the more convenient default
when the co-crystal ligand is already available in the receptor file.

**⚠️ Important — arbitrary downloaded ligands are not valid autobox
references.** A ligand SDF/MOL2 pulled from PubChem, ChEMBL, ZINC, or
similar is a standalone structure with its own arbitrary coordinate
frame (often a freshly-generated or idealized conformer) that has no
relationship to your receptor's crystal coordinates. `--autobox-ligand`
has no way to detect this — it will compute a box from those
coordinates without complaint, and that box will not correspond to any
real binding site on your receptor. Only use a downloaded ligand as an
`--autobox-ligand` reference if you have independently aligned/docked
it into the receptor's coordinate frame first; otherwise, use
`--autobox-receptor` (if the real bound ligand is available) or an
explicit `--box-center`/`--box-size` instead.

**Practical guidance:**

- If your receptor still has the bound ligand's HETATM records in it,
  `--autobox-receptor` is the simplest path — no extra export step,
  and the cleaned receptor it produces is exactly what gets docked.
- If you've already exported the ligand separately (or need to inspect/
  edit it first), use `--autobox-ligand` pointing at that file.
- If you'd rather not deal with either, an explicit
  `--box-center`/`--box-size` is always available and requires no
  reference file.
- Never point `--autobox-ligand` at a database-downloaded structure
  unless you have already positioned it correctly relative to the
  receptor — there is no automatic check that will catch a misaligned
  reference for you.

### CLI and YAML agree (DD-142)

Every scientifically meaningful workflow option is expressible from both
YAML and the CLI, unless it is deliberately excluded — and the exclusions
are listed below rather than left as absences.

`--autobox-residues`, `--workers` and `--poses-per-compound` complete the
CLI side. Under `--config`, every shared flag overrides its YAML
counterpart on the usual CLI > YAML > default precedence; a flag you do
not pass never overrides the file, including `store_true` flags, whose
unset `false` is not a request. `dock` refuses `--poses-per-compound`
above 1: a dock-only run reconstructs and analyzes no pose, so the value
could only be silently ignored. Use `run` for pose-level analysis.

**YAML-only, deliberately.** Structured configuration a flag cannot
express without inventing a mini-language: `ranking`,
`eligibility`/`binding_requirements`/`complex_requirements`,
`property_filter.descriptors`, `admet_filter`'s endpoints, and
`flexible_docking.residues`. Engine-specific tuning (`ga_run`,
`ga_num_evals`, `n_runs`, `cnn_scoring`, `timeout`) and the DD-060B
binary-path overrides.

**CLI-only, deliberately.** `--prepare-batch-size` (byte-identical output
at every value, bar one case: with `docking.timeout` set, the batched ligand
preparation shares one budget across a chunk, so a ligand close to the timeout
can pass in a large chunk and fail alone; a YAML key would ask you to configure
something that does not change your results), and the flags that
describe this invocation rather than the experiment: `--config`,
`--overwrite`, `--quiet`, `--output`.

### `admet_prediction` is now `admet_filter`

The section was renamed to sit beside `property_filter`, which it is the
direct analogue of — both remove compounds before docking, one by
computed descriptors and one by predicted endpoints:

```yaml
admet_filter:
  enabled: true
  bbb: {enabled: true, probability_min: 0.70}
```

`admet_prediction` keeps working indefinitely and prints a deprecation
warning. Declaring both is an error. The two spellings are normalized
before any configuration object exists, so they are genuinely
interchangeable: a run written with one resumes against the identical run
written with the other, and the manifest records the same thing either
way.

### Scientific policy in the workflow file (DD-141)

Six parameters decide what a run actually computes, and until DD-141 they
could only be given on the command line — so a version-controlled workflow
file could not state the run it described. They are now YAML keys, split
across the two pipeline stages that own them:

```yaml
ligand_preparation:
  smiles_column: SMILES     # CSV/TSV/XLSX only; auto-detected otherwise
  id_column: Name           # CSV/TSV/XLSX only; auto-detected otherwise
  sheet: Sheet1             # XLSX only; first sheet otherwise
  allow_salts: false        # true keeps only the largest fragment
  optimize_existing_3d: false
  n_conformers: 15          # ETKDGv3 conformers for inputs without 3D
  embedding_seed: 42        # any integer, including 0 and negatives

complex_reconstruction:
  include_hetatm: false     # true keeps waters/metals/cofactors
  validate: true            # false skips complex validation
```

Every key is optional, and the values above are the defaults — a workflow
omitting both sections behaves exactly as it did before. Each is
overridable by the matching CLI flag on the usual CLI > YAML > default
precedence; `--no-validate` corresponds to `validate: false`, the one
place where flag and key are spelled differently because the flag negates
and the key states.

All six were already recorded in `run_manifest.json`, and five of them
were already compared on resume, so exposing them changes neither the
manifest's shape nor checkpoint compatibility. What changes is that a
workflow file can now *cause* a resume to refuse, by setting a value the
original run did not — which is the fingerprint working as intended.

`smiles_column`/`id_column`/`sheet` are recorded in the manifest but
deliberately **not** compared on resume, and `ligands` itself is excluded
on the same grounds. The library is checked a different way (DD-481):
each finished compound is recorded with its identifier, and a resume is
refused if the compound now at that position has another identifier, or
the library is shorter. An edited structure under an unchanged identifier
is not detected, and neither is a reorder of a library whose identifiers
are synthetic (`row_<n>` for a table with no ID column, blank SDF names).

**Not exposed.** `top_n`/`top_percent` are rejected on the `run` path, not
merely omitted: `run` is a streaming pipeline (DD-024) that does not have
the whole population until it finishes, so a fraction-of-population
selector would either abandon streaming or silently apply to a partial
population. Use them on `screen`, where the population genuinely exists.
`prepare_batch_size` stays CLI-only because it produces byte-identical
output at every value. `keep_prepared_inputs` (DD-052C CLI-only) is now
also exposed as `output.keep_prepared_inputs` (DD-165) — same
true/false/path shape as `keep_complexes`/`keep_raw_docking_output`.

### Dock-only runs

`interactions.enabled: false` stops the run after docking — no complex
reconstruction, no PLIP, no ranking. It is the YAML spelling of
`--dock-only`, and the only one:

```yaml
interactions:
  enabled: false
output:
  keep_raw_docking_output: true   # required: the poses are the deliverable
```

Without `output.keep_raw_docking_output` a dock-only run is refused, because
there would be nowhere to write the poses that are its only output.

A `ranking:` section is allowed in a dock-only run (`interactions.enabled:
false`, or the `dock` command) as long as it ranks on docking-derived
metrics, for example `docking_score`, and writes `final_ranking.csv` as
usual (DD-468). The interaction columns and `heavy_atom_count` are empty.
Interaction-derived metrics (such as `hydrogen_bonds`), `eligibility` and
`binding_requirements` need the interaction analysis a dock-only run skips
and are refused by name, and so is `docking_score_per_heavy_atom`, whose
atom count comes from the reconstructed complex. This applies to `dock
--config` as well: a workflow file that ranks on `hydrogen_bonds`, such as
`workflow_standard.yaml`, needs `run`, or a ranking on the docking score
alone, to be used with `dock`.

### Reproducibility: what is and is not seeded

`run` and `dock` seed the ligand-conformer embedding (`--embedding-seed`, or `ligand_preparation.embedding_seed` in the YAML; default 42), so a ligand library is prepared the same way each time. They seed the docking engine only if you ask: `docking.seed` in the YAML (Vina, Smina and GNINA; there is no command-line flag for `run` or `dock`). With a seed, identical inputs gave byte-identical `interactions.csv` and `final_ranking.csv` on Vina, also when the same run used 1 worker and 3 (DD-413; one receptor, six ligands). Without one no seed reaches the engine: Vina, Smina and GNINA each choose their own, AutoDock4 is always run with `seed pid time`, and rDock with no `-s`, so two identical `run` commands can give different poses and scores, and the ranking can differ where scores are close. The seed is part of the resume check, so a run cannot be resumed under a different one. `validate-docking` has its own `--seed`. MD has its own statement of what its `protocol.seed` fixes (the initial velocities, not the run; see §8c).

### Docking-engine search-effort keys

Set directly under `docking:`, alongside `engine:`. Each is valid only
for the engines that own it — an unrelated engine's key is a hard error,
not a silently ignored one:

| Key | Engines | Meaning |
|---|---|---|
| `exhaustiveness` | `vina`, `smina`, `gnina` | search effort per ligand |
| `num_modes` | `vina`, `smina`, `gnina` | how many poses the engine reports |
| `seed` | `vina`, `smina`, `gnina` | the engine's random seed, an integer from 0 to 2147483647 (DD-413). Omitted: the engine chooses its own and two identical runs can differ |
| `ga_run` | `autodock4` | number of genetic-algorithm runs |
| `ga_num_evals` | `autodock4` | energy evaluations per GA run |
| `n_runs` | `rdock` | number of independent runs |
| `cnn_scoring` | `gnina` | CNN rescoring mode (a runner passthrough — distinct from `gnina_score`, which selects *which* score the gate applies to) |
| `timeout` | all | per-compound subprocess timeout in seconds (DD-058B) |

`num_modes` matters more than it looks once
`interactions.poses_per_compound` is in use: it bounds how many poses
exist to be analyzed in the first place, so asking for five poses per
compound from an engine configured to report three yields three.

### Docking reliability flags (`vina`, `smina`, `gnina`; DD-298)

Vina is a good pose predictor for drug-like ligands and an unreliable one for
very flexible or very large ones, and it says nothing when that happens: a run
redocked a 1314 Da lipid (64 rotatable bonds) at 5.41 A RMSD without a word.
`run` and `dock` now flag such ligands. Nothing is refused and no score or pose
changes; the pose is still a real search output, just a less trustworthy one.

Each docked compound gets three extra columns in `interactions.summary.csv`:

| Column | Meaning |
|---|---|
| `torsdof` | Meeko's active torsions, read from the PDBQT the engine was given (not RDKit's rotatable-bond count, which differs) |
| `ligand_span_a` | longest heavy-atom distance of the prepared conformer, Angstrom |
| `docking_reliability_flags` | `;`-separated, blank = none |

| Flag | When | Basis |
|---|---|---|
| `flexible_ligand` | `torsdof` > 10 | on the PDBbind v2012 core set Vina's mean rotatable bonds were 7.3 among successes and 10.8 among failures (Li et al. 2014). A trend, not a cliff |
| `outside_benchmarked_torsions` | `torsdof` > 32 | a judgement: AutoDock4's hard limit and the top of the original Vina test set. Not a measured failure point |
| `ligand_exceeds_box` | span > the box's largest edge | a judgement; a ligand can fold, so this is conservative |
| `broken_bond_pose` | the reported pose has a bond of its own molecule longer than 2.5 A | a judgement with a wide margin: a closed ring stays near 1.6 A, a ring-opened macrocycle pose was 19 to 26 A (DD-478, see Macrocycle ligands) |

There is no molecular-weight rule: the literature gives no basis for one. The
run log carries one warning with the counts, and `run_manifest.json` records
`docking_reliability_flag_counts` (absent when nothing was flagged). Both count
the whole summary file, so a resumed run includes what an earlier invocation
docked.

What to do about a flagged ligand: raise `exhaustiveness` (the Vina 1.2 paper
found it the most important factor for macrocycles of about 20 rotatable bonds),
treat the score as indicative, and for a redocking check score the crystal pose
(`vina --score_only`) against the best docked score: a better crystal score means
the search failed, a worse one means the scoring function does not suit that
ligand and no setting will fix it. `final_ranking.csv` does not carry the flags;
join on `compound_id` with the summary file. `autodock4`, `rdock` and the
rest are not assessed.

### Macrocycle ligands (DD-470)

Dock2MD prepares ligands for `vina`, `smina`, `gnina` and `autodock4` with
Meeko's defaults, and Meeko's default treats a macrocycle as flexible: it breaks
one ring bond and writes two extra atom types, `CG0` and `G0`, into the
prepared PDBQT. The engine then samples the open ring freely, and a docked pose
can come back with the ring still open. In one measured case (rapamycin,
Meeko 0.7.1, Vina 1.2.5, seed 101, first pose) the two closure carbons were
1.51 A apart in the prepared ligand and 24.81 A in the docked pose
(EV-BENCH-290, issue #523).

`run` and `dock` log one warning per
ligand when the molecule has a ring of 12 or more atoms or when Meeko wrote
`CG<n>` or `G<n>` atom types, naming which of the two applies. The warning
changes no preparation, pose, score or outcome. Dock2MD does not pass Meeko's
macrocycle options (for example `--rigid_macrocycles`), so a macrocycle cannot
be docked rigid from here.

What happens to an open-ring pose differs between the two commands. `run`
reconstructs each pose against the ligand's own chemistry, and a pose whose ring
is open does not match it: in a rapamycin run (`dock2md run`, Meeko 0.7.1,
Vina 1.2.5, default seed, measured 2026-11-09) the compound failed at the
`reconstruction` stage with a `MissingHeavyAtomError`, no complex was written and
no interactions row was produced. Since DD-476 that message names the macrocycle
as a likely reason when the reference ligand has a ring of 12 or more atoms. `dock`
does not reconstruct poses (the raw pose is kept and analysis is skipped), so
nothing refuses an open-ring pose there. Since DD-478 it is flagged `broken_bond_pose` in
`docking_reliability_flags` and a warning names the longest bond, because the check reads
the molecule from the PDBQT's own `REMARK SMILES` and needs no reference. The pose still
keeps its docking score and takes part in a score-based ranking, so treat a flagged
compound's score and interactions as unreliable. In a measured case (rapamycin, three
seeds, nine poses each) all 27 default poses were open and all 27 poses prepared with
Meeko's `--rigid_macrocycles` were closed; that option is not passed because its pose
quality has not been compared (DD-478).

To check a protocol on a macrocycle with a known crystal pose, use
`dock2md validate-docking`: it reconstructs each docked pose against the
reference ligand and refuses a pose that contradicts it, which is how the
rapamycin case was caught. It needs a reference ligand; a screening run has none,
so for a library that contains macrocycles, inspect the poses of those compounds
before relying on their rank. Only the representative pose is checked, and only for
engines whose PDBQT output keeps Meeko's remarks (measured for `vina`).

### Docking-engine binary overrides (DD-060B)

By default every docking-engine binary is resolved from `PATH` (via
`shutil.which`). If your real engine binary lives somewhere `PATH`
doesn't reach — a separate conda environment, a hand-compiled build in
a non-standard location, anything Dock2MD's own install docs don't
assume — set an explicit override under `docking:`, YAML-only (no CLI
flag, matching every other engine-tuning knob in this section):

```yaml
docking:
  engine: vina
  vina_bin: /opt/vina/bin/vina
```

One key per real executable, valid only for the `engine:` that owns
it (an unrelated engine's key is rejected the same way an unrelated
engine's `exhaustiveness`/`ga_run`/`n_runs` already is):

| Engine | Key(s) |
|---|---|
| `vina` | `vina_bin` |
| `smina` | `smina_bin` |
| `gnina` | `gnina_bin` |
| `autodock4` | `autodock4_bin`, `autogrid4_bin`, `mk_prepare_receptor_bin` |
| `rdock` | `rbcavity_bin`, `rbdock_bin`, `obabel_bin` |

Each value must be a non-empty string — either a bare name (searched
on `PATH`, same as the default, just naming a different binary) or a
path (absolute, relative to the current working directory, or a
symlink — all resolve the same way). A path that exists but lacks the
execute bit produces a clear "exists but is not executable" error
naming the exact `chmod` fix, rather than the raw, unhandled
`PermissionError` an earlier version of this resolution would have
hit at actual docking time. A path that doesn't resolve to any
executable — missing entirely, or a bare name not found on `PATH` — is
rejected immediately at config-load time, before any receptor/ligand
preparation begins.

### `enabled: true`/`false` (DD-052C)

`score_gate`, `eligibility`, and `ranking` each accept an optional
`enabled:` key, exactly like `interactions.enabled` already did. If
present, `enabled: false` makes the section behave exactly as if it
were absent, regardless of any other keys still present in it (e.g.
`score_gate: {enabled: false, threshold: -7.0}` runs with no gate at
all -- `threshold` is simply ignored while disabled). This is purely
an additive, non-destructive alternative to deleting the section:
omitting `enabled` entirely (every workflow file written before
DD-052C) behaves exactly as before -- presence still means "on." CLI
flags (`--score-threshold`, etc.) still override YAML even when the
corresponding section is disabled, unchanged from the existing
CLI > YAML precedence.

`output.keep_complexes`, `output.keep_raw_docking_output`,
`output.keep_ligand_structures` and `output.keep_prepared_inputs` are four
independent switches, one per kind of per-compound file, each also on the
command line as `--keep-…` with an explicit `--no-keep-…` that turns off
what a `--config` file turned on (DD-297). Each accepts **either a boolean
or a path** (DD-131): `true` is the ordinary spelling and writes to a
fixed folder next to the results file, so everything the run produces
stays under one root.

```yaml
output:
  keep_complexes: true              # -> complexes/
  keep_raw_docking_output: true     # -> poses/
  keep_ligand_structures: true      # -> ligands/   (default: ON when poses or complexes are kept)
  keep_prepared_inputs: false       # -> docking_inputs/ (+ receptor.pdbqt in the main folder)
  # or an explicit path for any of them:  keep_raw_docking_output: results/my_poses
```

Nothing is kept unless you ask, apart from that one coupling. With a
switch off the file is still generated where it is needed (a structure is
needed to build a complex) in a temporary working folder and deleted when
the run finishes.

### `meta:` and `schema_version` (DD-052B-1)

`meta:` is entirely optional -- a workflow file with no `meta:` section
(every pre-existing workflow, including `docs/examples/workflow_legacy_v1.yaml`)
remains fully valid, unchanged. If `meta:` IS present, `schema_version`
is required inside it and must be a plain YAML integer (`schema_version:
1`) -- a quoted string, a float, `null`, or a boolean are all rejected
outright, never coerced. A `schema_version` newer than this Dock2MD
install supports, or older than the minimum still-supported version,
is a hard error naming both the file's version and what's currently
supported. `meta:`'s key vocabulary is CLOSED -- `schema_version` is
the only allowed key today; an unrecognized key (e.g. a plausible
future `author:`) is a hard error, exactly like any other section's
unknown-key rejection, never silently accepted. `schema_version` is
framework metadata: written by `dock2md init` (every template
generated today declares `meta: {schema_version: 1}`) and read by the
loader, not a field a
user should hand-edit to silence a validation error.

### Eligibility vs ranking (two separate stages, never merged)

- **Binding requirements** (`binding_requirements`/`complex_requirements`,
  or the deprecated `eligibility` — see "Ranking-configuration vocabulary"
  above) are a *hard gate* under the default `mode: filter`: mandatory
  biological requirements (`all_of`/`any_of`/`residue`/interaction type)
  compiled onto the existing requirement-expression engine. A compound
  that fails is kept in `final_ranking.csv` with
  `interaction_eligibility_pass=false` and a deterministic
  `interaction_eligibility_failure_reason`, but receives **no
  `final_rank`** and never competes in ranking. Under
  `binding_requirements.mode: penalize`, nothing is excluded — the
  compound stays ranked, and `essential_residue_satisfaction` becomes an
  ordinary ranking metric instead (see the migration section above).
- **Ranking** applies *only to the population that passed binding
  requirements* (all of it, under `mode: penalize`): named metrics
  combined by a named strategy — never one opaque invented score.

This `interaction_eligibility_*` naming is deliberately distinct from
`candidate_eligibility.py`'s reference-**chemistry** eligibility, which is
a different concept (DD-050 §3).

### Hard gates vs ranking metrics

- **Gates** (hard, drop-or-keep): the DD-024 `score_gate` (per-candidate,
  streaming, native score) and `binding_requirements`/`complex_requirements`/
  `eligibility` under `mode: filter` (interaction-based).
- **Ranking metrics** (soft, ordering): `docking_score`,
  `docking_score_per_heavy_atom`, `key_contact_satisfaction`/
  `important_residue_coverage`, `fingerprint_similarity`/
  `interaction_similarity`, `hydrogen_bonds`, `binding_site_coverage`,
  `essential_residue_satisfaction` (only reachable under `mode: penalize`),
  and the GNINA-only `cnn_score`/`cnn_affinity`/`minimized_affinity`.
  `--top-n`/`--top-percent` are **not** available on `run` (they need the
  full population upfront; they remain the DD-024 gate layer's own
  exclusion, not a ranking rule).

### Declaring the interactions you want — `reference_compound.profile_csv`

`interaction_similarity` scores a candidate against a reference. That
reference can be named three ways, and the third is the one to reach for
when no single real molecule makes every contact your project cares about.

A `pose:` reference reconstructs a known binder and runs PLIP on it; an
`interactions_csv:` reference reuses a stored Dock2MD dataset. **Both
describe one observed molecule**, so they answer "how much does this
candidate look like that one?" A `profile_csv:` reference is a small CSV
you write yourself, declaring the interactions a candidate *should* form.
It inverts the question into "does this candidate do what I actually
want?", and it needs no receptor, no reconstruction and no PLIP run — it
is resolved at config load from the file alone, so it works in entry
points that have no receptor at all.

```yaml
ranking:
  metrics:
    interaction_similarity:
      weight: 0.40
      reference_compound:
        profile_csv: interaction_profile.csv
```

`profile_csv` is standalone: it cannot be combined with `pose:` or
`interactions_csv:` in the same block, because two references would be
ambiguous about which one is authoritative. Configuring more than one is a
hard error at config load.

A curated profile is scored by **coverage** — the fraction of the
interactions you declared that the candidate actually forms — rather than
by the Jaccard overlap the other two forms use. Jaccard rewards forming
*extra* interactions, which is meaningful when the reference is a real
molecule and meaningless when it is a list of intentions: your profile
names what you want, and contacts beyond it are neither rewarded nor
punished.

#### Generating a starter profile

Hand-writing residue numbers is error-prone, so let the package do the
first draft from a structure you already trust:

```bash
# from a receptor plus a docked pose
dock2md profile-template --receptor receptor.pdb --docking poses.sdf \
    --ligand reference.sdf -o interaction_profile.csv

# or straight from a co-crystal / pre-built complex
dock2md profile-template --complex cocrystal.pdb -o interaction_profile.csv
```

This runs the same PLIP pipeline `dock2md interactions` uses — there is no
second interaction model — and writes every contact it found as a profile
row. **Then edit it.** Delete the rows you do not want to require, and add
rows for interactions the reference ligand happens not to make but a better
candidate should. The generated file is a starting point, not an answer.

#### Requiring a geometry, not just a contact

By default a row asks only that the interaction be present. Optional
`distance` and `angle` columns let you require it to be present *and* fall
within a range you choose:

```csv
chain , residue , interaction_type , distance , angle , comment
A     , ASP123  , hydrogen_bond    , <=3.2    ,       , catalytic acid
A     , HIS57   , hydrogen_bond    , 2.7-3.1  , >=140 , catalytic dyad
_     , PHE100  , hydrophobic      ,          ,       , presence only
```

| you write | it means |
|---|---|
| `<=3.2` | at or under 3.2 |
| `<3.2` | strictly under 3.2 |
| `>=140` | at or over 140 |
| `>2.5` | strictly over 2.5 |
| `2.7-3.1` | inside the range, inclusive |
| *(blank)* | require presence only |

Distances are ångströms, angles degrees. A band is an **acceptance
criterion** — what you will accept — not a claim that you measured
anything, which is why it is allowed on a profile at all. A row with a band
counts only if the candidate forms the interaction *and* its geometry falls
inside the band; a row without one counts on presence alone. Leaving a cell
blank, or deleting both columns outright, gives you the presence-only
behaviour unchanged.

Some bands cannot be satisfied by construction, and Dock2MD refuses those
when it reads your config rather than after a screen has already run:

| rule | why |
|---|---|
| a hydrogen bond's `distance` is **donor···acceptor** | every literature threshold is a D···A figure; PLIP's raw number is H···acceptor, about 0.8 Å shorter |
| `angle` only on `hydrogen_bond`, `water_bridge`, `pi_stacking`, `halogen_bond` | the other four record no angle, so an angle band could never match |
| no `distance` band on `hydrophobic` | hydrophobic association is driven by buried surface area, so there is no optimal C···C separation to constrain toward |
| `water_bridge` `distance` is the acceptor···water leg only | a water bridge is a two-distance, two-angle relay |
| a band beyond PLIP's own detection range is refused | every interaction PLIP reports is already inside its cutoff, so a band can only ever narrow it |

A band tighter than roughly 0.5 Å over-constrains a single docked pose,
whose coordinate precision is about that; widen it, or work from an
MD-averaged or crystal structure, before trusting a very tight one.

Note that `interaction_similarity`'s `geometry:` toggle is a **different
mechanism** — it grades a candidate against a *measured* reference's
geometry — and is refused on a curated profile, which has no measurements.
Bands need no toggle and are always in force. If you want a geometric
requirement on a curated profile, the columns above are the way to ask.

#### Layout is yours

The parser reads text, never layout. Column padding, blank lines, `#`
comment lines anywhere (above *or* below the rows), row order and the case
of `interaction_type` all leave the meaning unchanged — only the header
names, the commas, and the text inside each field are load-bearing. Format
the file however makes it readable to you and your reviewers.

One column is deliberately absent: per-interaction `weight` is not
implemented, and a populated `weight` cell is refused rather than silently
discarded, because a discarded weight would give you an unweighted ranking
that looks weighted. To emphasise an interaction, declare a tighter
geometric requirement for it instead of a larger number.

### Representative pose (one row per compound)

`final_ranking.csv` has **exactly one row per compound**, and stays that
way no matter how many poses are analyzed. The representative physical
pose is chosen by the ranking layer's declared `primary_metric` (default
`docking_score` → the native best pose, as before).

`primary_metric` must be score-based; interaction-derived metrics
(`hydrogen_bonds`, `key_contact_satisfaction`, `binding_site_coverage`
and the rest) cannot select a pose. Before DD-134 the reason was
mechanical — it would have required running PLIP on every pose. Multi-pose
analysis removes that obstacle, and the restriction stays anyway, for a
statistical reason: picking the pose with the best hydrogen-bond count out
of N and then *reporting* that count is optimizing over N draws and
reporting the maximum as an estimate. The number is biased upward by
construction, and the bias grows with N.

### Analyzing more than one pose per compound

By default Dock2MD reconstructs and analyzes one pose per compound — the
representative. `interactions.poses_per_compound` raises that:

```yaml
interactions:
  poses_per_compound: 5      # 1 (default) = representative pose only
```

The top N poses are selected by the *same* ordering that picks the
representative, so the representative is always among them, and
`poses_per_compound: 1` behaves exactly as every earlier release did.

**Only pose-level output grows.** `interactions.csv` gains a row set per
analyzed pose, each labelled with its own `pose` number, and
`--keep-complexes` exports every analyzed pose (the pose index is already
in the filename). `final_ranking.csv` keeps one row per compound, and the
compound's score, rank, eligibility and `summary.csv` row all continue to
describe the representative pose alone. For the same reason `dock2md rank --pose-level-ranking-csv`, which writes one row for every pose that has its own summary row, writes one row per compound on the output of such a run; `interactions --pose 1-N` and `screen` write a summary row per pose.

One consequence is worth stating so it does not look like a discrepancy:
with `poses_per_compound: 5`, `interactions.csv` legitimately holds more
rows than the `interaction_count` column of `summary.csv` totals. The
summary counts the representative's interactions; the interactions file
records every analyzed pose's.

Commands that read the finished run (DD-421) follow the same split.
`rank` and `fingerprint` describe each compound by its
representative pose, so `rank` reproduces `run`'s ranking, and they log how
many other poses they left out. `export-dataset` writes a row per analyzed
pose, with `representative = 1` on the representative's row in
`compounds.csv`; how to combine a compound's poses is left to you. A pose
other than the representative in which PLIP found no interaction leaves no
record in the run and has no row.

Cost is roughly linear in N — reconstruction and PLIP are the expensive
stage. Setting it above 1 while `interactions.enabled: false` is a hard
error, not a silent no-op. Changing it between a run and its `--resume`
is refused, since it would leave one file describing compounds analyzed
to two different depths.

### GNINA execution score vs ranking primary

For `engine: gnina`, `docking.gnina_score` is the **execution-time**
primary (governs how the engine numbers poses). The ranking layer's
`primary_metric` is independent: ranking by `cnn_affinity` when execution
used `CNNscore` selects the pose best by `cnn_affinity` — **not**
pose 1. Both are recorded separately in the run manifest and in
`final_ranking.csv` (`execution_primary_score` vs
`representative_pose_primary_metric`), so it is never ambiguous which pose
"the compound's score" refers to (DD-050 §8). `execution_primary_score` is
engine-neutral and filled for every engine with the native per-pose score
name (`vina_affinity`, `minimizedAffinity`, `CNNscore`, ...); before DD-293
it was named `gnina_execution_primary_score` and was blank for every
engine except GNINA. GNINA directions are source-verified (EV-RANK-001/003):
`cnn_score`/`cnn_affinity` are **higher-is-better**, `minimized_affinity`
is **lower-is-better**.

### Size-normalized docking score — caveat

`docking_score_per_heavy_atom = docking_score.value / heavy_atom_count`
is a **docking-derived, size-normalized** metric, **not** classical
experimental ligand efficiency (which uses experimental affinity Dock2MD
does not measure). Dividing by a positive heavy-atom count preserves the
native score's *direction* but **can and intentionally does change the
relative ordering** of ligands of different sizes — that reordering is
the whole point. Missing `heavy_atom_count` for one compound → the metric
is `null` for that row only; missing for the *entire* population when the
metric is requested → a hard startup error (never a silent all-null
column, DD-050 §1).

### Rank aggregation

- `single` — one metric, its own direction.
- `lexicographic([m1, m2, …])` — sort by `m1`; only *exact* ties on `m1`
  are broken by `m2`; etc. You must state the order.
- `rank_sum` — each metric is converted to **average/fractional ranks**
  over the eligible population (ties at positions 1,2,2,4 → 1,2.5,2.5,4),
  direction-corrected so rank 1 is best, then combined as a
  **normalized mean of the AVAILABLE component ranks** (DD-051 §1):
  `aggregate_rank_value = sum(available ranks) / count(available ranks)`;
  ascending wins. A missing metric value excludes that compound from
  *that metric's* pass only — contributing to neither the numerator nor
  the denominator (never imputed as rank 0 or worst rank). `compound_id`
  never perturbs a component rank — it is used *only* as the absolute
  final tie-break. **This is a normalized MEAN, not a raw sum** — for
  compounds with complete metric coverage the relative ORDERING is
  unaffected (every raw sum is divided by the same metric count), but the
  numeric `aggregate_rank_value` itself changes from any pre-DD-051 value
  you may have seen (ranks 1 and 2 now report `1.5`, not `3`).
- `weighted_rank_sum` — `Σ(weightᵢ·rankᵢ) / Σ(weightᵢ for available
  metrics)`; weights finite, non-negative, summing to 1.0. Because
  configured weights sum to 1.0, a compound with COMPLETE metric coverage
  has a denominator of exactly 1.0, so its numeric aggregate is unchanged
  from the prior (sum) behavior; a compound missing one or more metrics
  is renormalized over only its available weights. This is weighted
  **rank** aggregation — raw kcal/mol, [0,1] CNN scores, and unitless
  fractions are **never** summed together.

### Explainable `final_ranking.csv`

Columns include `final_rank`, `compound_id`, `representative_pose`,
`representative_pose_primary_metric`, `interaction_eligibility_pass`,
`interaction_eligibility_failure_reason`, `docking_engine`,
`execution_primary_score`, `heavy_atom_count`, `docking_score`,
`docking_score_direction`, `ranking_strategy`,
`ranking_metrics_requested_count`/`ranking_metrics_available_count`
(DD-051 §1 — coverage PROVENANCE only, two explicit integers, never
consulted for ordering or as a tie-break; `requested_count` is a
run-configuration constant present on every row, `available_count` is
populated only for eligible/ranked rows), each requested metric as its
own column (`key_contact_satisfaction`/`important_residue_coverage` and
`essential_residue_satisfaction`/`binding_site_coverage`, when requested,
are each immediately followed by their own `*_details` column — see
below), plus `<metric>_rank` component columns and `aggregate_rank_value`
for `rank_sum`/`weighted_rank_sum`, and `tie_break_reason`. There is **no
opaque synthetic "Dock2MD score" column** — every ranking component
stays inspectable.

**`key_contact_details`/`important_residue_coverage`'s own details
column**, **`essential_residue_satisfaction_details`** (`mode: penalize`
only), and **`binding_site_coverage_details`** (DD-051 §4, extended by
DD-074B/DD-074C) are each a compact JSON array, one object per
CONFIGURED residue/contact in declared order:
`{"contact": "residue A:ASP123 engaged", "weight": 1.0, "satisfied":
true}` — `"contact"` reuses the same YAML-vocabulary description used
throughout Dock2MD's output (never an internal Python class name). All
three reuse the identical real weighted-satisfaction formula and JSON
shape — only the source residue list differs (`key_contacts`/
`important_residues`, `binding_requirements.essential_residues`,
`ranking.binding_site.residues`, respectively). A valid fingerprint with
zero satisfied contacts correctly serializes every entry `"satisfied":
false` (a real biological result); a TECHNICAL fingerprint failure
(reconstruction/PLIP never produced one) serializes `""` (blank) instead
— never a false "every contact unsatisfied" array.

### Duplicate residue contacts are rejected (DD-051 §3)

Declaring the same scientific contact twice (identical residue + chain +
interaction type, after chain resolution — regardless of whether the two
declared `weight` values match) is a hard `WorkflowConfigError`, never
silently merged or summed — in `key_contacts`/`important_residues`,
`binding_requirements.essential_residues`, `complex_requirements`, and
`ranking.binding_site.residues` alike. Use the explicit `weight` field
(where the schema has one) to express relative importance instead of
repeating a contact. A generic residue contact (`{residue: A:ASP123}`)
and an interaction-type-specific contact for the SAME residue
(`{residue: A:ASP123, interaction_type: hydrogen_bond}`, or `interaction:`
in the new-vocabulary sections) are *not* exact duplicates and both
remain legal — detecting that overlap would require subsumption
analysis, deliberately out of scope for v1.

### `--config` + CLI flags (DD-051 §2)

`--engine`, `--gnina-score`, `--box-padding`, `--box-size`, and
`--n-conformers` all follow the same CLI-overrides-YAML precedence as
every other `--config`-compatible flag: an explicitly-given value
overrides its YAML counterpart (or the native default, for
`--n-conformers`, which has no YAML representation); an omitted flag
never overrides YAML. `dock2md run --config workflow.yaml --engine gnina`
now genuinely switches the effective engine (previously silently
ignored) — including downstream validation, e.g. a GNINA-only ranking
metric declared in the YAML under a different engine becomes legal once
`--engine gnina` overrides it.

### Manifest provenance

With `output.run_manifest`, a JSON manifest records the effective
configuration, engine + execution parameters, resolved box + box
provenance (DD-048), ranking strategy/metrics/directions, the GNINA
execution-vs-representative distinction, eligibility configuration, the
lifecycle funnel, and output paths — reusing the existing
`RunManifest`/stage-detail architecture (DD-050 §2).
`effective_configuration`'s `engine`/`gnina_score`/`n_conformers`/
`box_padding` fields are sourced from the constructed `RunConfig` (DD-051
§2), so they always show the actual resolved value, never a CLI parser
default.

### Splitting filtering into its own file (DD-160)

`property_filter`/`admet_filter` can be written directly in the workflow
YAML as shown below, or moved into a separate file and loaded alongside it:

```bash
dock2md run --config workflow.yaml --filter-config filtering.yaml
```

`filtering.yaml` uses the same fields under different top-level names —
`physicochemical` for `property_filter`, `admet` for `admet_filter` — and
`templates/filtering.yaml` ships as a documented starting point, the same
way `workflow_standard.yaml` does for the main workflow. `--filter-config`
is entirely optional and never auto-discovered: omit it and filtering is
either absent or configured inline, exactly as before this DD. It is only
accepted alongside `--config`, on `run` and `dock` (`rank` never reads
these sections). Defining the same section in both files — inline **and**
in `--filter-config` — is a hard error, not a merge: silent merging would
leave no clear record of which file actually governed a run.

### Property filter (DD-055/DD-055A)

`property_filter` removes compounds BEFORE ligand preparation or docking
ever runs, based on deterministic RDKit molecular descriptors computed
directly from each compound's raw chemistry (SMILES or an already-3D
`sdf_block`) — no 3D embedding, no force-field optimization, no docking
compute spent on a compound that was never going to pass:

```yaml
property_filter:
  enabled: false
  descriptors:
    molecular_weight: {max: 500}
    logp: {max: 5}
    heavy_atom_count: {min: 5, max: 50}
```

**Pipeline position.** Runs exactly once, immediately after the
existing duplicate-integrity check and before receptor preparation —
before any ligand preparation, embedding, or docking. Everything
downstream (receptor preparation, flexible docking, per-ligand
preparation, docking, reconstruction, PLIP, eligibility, ranking) is
completely unaffected except for operating on a smaller candidate list.

**Fields.** `enabled` (required whenever the section is present,
boolean only) and `descriptors` (required *iff* `enabled: true`, a
non-empty mapping). Each descriptor entry accepts `min`/`max`, both
optional but at least one required. Unknown descriptor names, unknown
per-descriptor keys, and `min` greater than `max` are all hard errors.

**Supported descriptors.**

| Key | Meaning |
|---|---|
| `molecular_weight` | molecular weight (Da) |
| `logp` | calculated octanol/water partition coefficient (Crippen) |
| `tpsa` | topological polar surface area (Å²) |
| `rotatable_bonds` | count of rotatable single bonds |
| `hbd` | hydrogen-bond donor count |
| `hba` | hydrogen-bond acceptor count |
| `heavy_atom_count` | non-hydrogen atom count |
| `formal_charge` | net formal charge |

**min/max semantics.** Every enabled descriptor AND-combines — a
compound must satisfy every configured threshold to pass; a single
violated descriptor is sufficient to reject it. There is no OR and no
inversion; express an exclusion directly (e.g. `heavy_atom_count:
{min: 5}` to drop fragments) rather than negating an inclusion.

**Reporting.** A filtered-out compound appears in `interactions.summary.csv`
exactly like every other rejected stage (`status: filtered`,
`failure_stage: property_filter`, with the specific descriptor, observed
value, and violated threshold in `message`) — never a silent drop.
`output.run_manifest`'s funnel gains a
`property_filter_rejected_compound_count` field.

`alerts` (PAINS/structural pattern matching) and `rules` (Lipinski/
Veber/Ghose named presets) are architecturally reserved (DD-055) but
not implemented — using either key is a hard "Unknown key" error today.

### ADMET prediction (DD-056/DD-056A through DD-056E)

`admet_prediction` removes compounds BEFORE ligand preparation or
docking ever runs, based on a predicted probability from
[ADMET-AI](https://github.com/swansonk14/admet_ai) (MIT-licensed code,
CC-BY-4.0-licensed weights, bundled inside its own package — no
separate model download):

```yaml
admet_prediction:
  enabled: false

  # CNS
  bbb:
    enabled: false
    probability_min: 0.70
  hia:
    enabled: false
    probability_min: 0.70

  # drug transporter
  pgp_inhibition:
    enabled: false
    probability_max: 0.30

  # CYP450
  cyp1a2:
    enabled: false
    probability_max: 0.30
  cyp2c19:
    enabled: false
    probability_max: 0.30
  cyp2c9:
    enabled: false
    probability_max: 0.30
  cyp2d6:
    enabled: false
    probability_max: 0.30
  cyp3a4:
    enabled: false
    probability_max: 0.30

  # cardiotoxicity
  herg:
    enabled: false
    probability_max: 0.30

  # toxicity
  ames:
    enabled: false
    probability_max: 0.30
  dili:
    enabled: false
    probability_max: 0.30
```

**Example threshold values only. Dock2MD does not recommend universal
ADMET probability cutoffs. Appropriate thresholds depend on the
screening objective and model calibration.** Pick values suited to
your program. `bbb` in particular is uncalibrated for kinase inhibitors:
a separate screening project reported that a hard 0.70 cut-off rejected
osimertinib (about 0.39) and erlotinib (about 0.43), both brain-exposed
(re-measured here: 0.387 and 0.428). For CNS kinase work set
`mode: flag` on the endpoint instead: `dock2md filter` then keeps the
compound, writes `<endpoint>_value` and `<endpoint>_pass` to `--summary`
and counts it as "flagged, not removed". `run`/`dock` refuse `mode: flag`
(their resume record does not store it). `mode` is not accepted under
`toxicity`.

ADMET-AI is given the neutralised largest fragment, so a salt or solvate
is scored as its parent; the written SMILES are unchanged. A missing or NaN ADMET value fails a hard threshold (it cannot be shown
to pass) and is kept, and counted as `no_prediction`, by a `flag`
endpoint. An unparseable SMILES passes every filter by design; the
funnel counts it as `invalid_smiles` and the `--summary` message says it
was not evaluated.

**Installing the optional extra.** `admet_prediction` requires the
`admet` extra, not installed by a plain `pip install dock2md`. It
depends on `admet-ai` (`>=2.0.1,<2.1` — a patch-range, not an exact
pin, since Dock2MD only calls it as a black-box inference engine and
never reproduces its published benchmarks), which requires Python
3.11+ — already satisfied by Dock2MD's own `>=3.12` requirement, so
this extra never reduces Dock2MD's supported Python versions:

```bash
pip install "dock2md[admet]"
```

If you installed Dock2MD via this project's own verified conda-forge
path (`pip install -e . --no-deps`, see docs/INSTALL.md), install
`admet-ai` as a fully standalone package instead, which never re-resolves
Dock2MD's own dependencies. Keep the `chemprop` cap: chemprop 2.3 pins
`rdkit==2026.03.6` and would replace the conda rdkit with a PyPI wheel
(DD-258). Neither command touches Open Babel or PLIP any more: no extra
declares them (DD-245). See docs/INSTALL.md section F.

```bash
pip install "admet-ai>=2.0.1,<2.1" "chemprop>=2.2.2,<2.3"
```

With `admet_prediction.enabled: true` and the extra not installed, the
run fails immediately with a clear error naming the install command —
never a raw traceback, and never silently treated as disabled.

**Pipeline position.** Runs exactly once, immediately after
`property_filter` and before receptor preparation — on
`property_filter`'s survivors only, before any ligand preparation,
embedding, or docking. Everything downstream is otherwise unaffected
except for operating on a smaller candidate list.

**Fields.** `enabled` (required whenever the section is present,
boolean only) is the master switch, checked independently of any
endpoint below it — even a config with every endpoint's own `enabled:
false` still requires the optional extra to be installed. At least one
endpoint must be present with `enabled: true` when
`admet_prediction.enabled: true` (a bbb-only config, as shipped in
DD-056B, still works unchanged — this is a generalization of "bbb
required," not a breaking change). Within each endpoint block:
`enabled` (required boolean) and `probability_min`/`probability_max`
(both optional, but at least one required when the endpoint is
enabled, and `probability_min` must not exceed `probability_max` if
both are given) — identical min/max language to `property_filter`'s
own `descriptors` blocks above, not a new convention. A compound is
filtered out if its predicted probability falls below
`probability_min` (when set) or above `probability_max` (when set); a
compound with both set must lie within that inclusive range to pass.

**Endpoints and what they mean.**

| Endpoint | Predicts | Direction |
|---|---|---|
| `bbb` | Blood-brain barrier permeability probability | `probability_min` — higher = more permeable, desirable for CNS programs |
| `hia` | Human intestinal absorption probability | `probability_min` — higher = better absorbed, desirable |
| `herg` | hERG channel-blocking probability | `probability_max` — higher = more cardiotoxicity liability, undesirable |
| `pgp_inhibition` | P-glycoprotein inhibition probability | `probability_max` — higher = more likely to inhibit the transporter, a drug-drug-interaction liability |
| `cyp1a2`/`cyp2c19`/`cyp2c9`/`cyp2d6`/`cyp3a4` | Inhibition probability for the named CYP450 isoform | `probability_max` — higher = more likely to inhibit that isoform, a metabolism/drug-drug-interaction liability, not a target |
| `ames` | Mutagenicity probability | `probability_max` — higher = more likely mutagenic, undesirable |
| `dili` | Drug-induced liver injury probability | `probability_max` — higher = more likely to cause liver injury, undesirable |

**Endpoint orientation — verified, not assumed.** Higher `bbb`/`hia`
probability is desirable, so they use `probability_min`. Every other
endpoint (`herg`, `pgp_inhibition`, all five CYP isoforms, `ames`,
`dili`) estimates a liability probability, where higher is undesirable,
hence `probability_max` throughout — for the CYP450 isoforms,
orientation follows the Veith CYP inhibition assay family used by
ADMET-AI, applied consistently across all five isoforms. `herg`'s
direction was confirmed against ADMET-AI's own `plot.py` source (its
radar-chart metric inverts `hERG` the same way it inverts
`BBB_Martins`/`ClinTox` to build its "safe" scores); `pgp_inhibition`,
`cyp3a4`, `ames`, and `dili` were all confirmed directly from TDC's own
dataset page text ("inhibitors of Pgp can be used to overcome multidrug
resistance"; CYP3A4 inhibition "would mean poor metabolism to this drug
and other drugs"; AMES "predict whether it is mutagenic (1) or not
mutagenic (0)"; DILI "predict whether it can cause liver injury (1) or
not (0)"). `cyp1a2`/`cyp2c19`/`cyp2c9`/`cyp2d6` are evaluated identically
to `cyp3a4` for consistency; see `admet_backend.py`'s own comments for
the underlying evidence tier per isoform if you need that level of
detail.

**One shared prediction, eleven exposed endpoints.** ADMET-AI's
underlying model predicts roughly 41 ADMET endpoints from a single
batched call. This project validates, filters, and reports on all
eleven endpoints originally scoped by the DD-056A architecture audit —
**BBB, HIA, hERG, P-gp inhibition, all five CYP450 isoform inhibitions,
Ames mutagenicity, and DILI** — the complete ADMET v1 endpoint set. Any
other endpoint name is a hard "Unknown key" error, exactly like
`property_filter`'s reserved `alerts`/`rules` keys — not silently
accepted without its own design decision.

**Reporting.** A filtered-out compound appears in
`interactions.summary.csv` exactly like a `property_filter` rejection
(`status: filtered`, `failure_stage: admet_prediction`, with the
observed probability and whichever configured threshold — minimum or
maximum — it violated, in `message`) — never a silent drop.
`output.run_manifest`'s funnel gains an
`admet_prediction_rejected_compound_count` field.

### Flexible docking (DD-054/DD-054B)

`flexible_docking` names which receptor side chains are treated as
flexible during docking:

```yaml
flexible_docking:
  enabled: false
  residues:
    - A:ARG132      # chain-qualified
    - PRO146        # chainless -- resolved against the receptor
```

**Purpose.** Declares the residue list used to split the receptor into
rigid and flexible parts before docking, for engines that support it.

**Fields.** `enabled` (required whenever the section is present, boolean
only) and `residues` (required *iff* `enabled: true`; a non-empty list
of residue-token strings; no automatic coercion of a non-string entry).
No other keys are accepted — this is deliberately only the two fields
DD-054 froze.

**Residue syntax and chain resolution.** Identical to
`eligibility`/`ranking.key_contacts` (DD-050 §5) — no new grammar:
`"A:ARG132"` (chain-qualified) is always accepted as-is; `"ARG132"`
(chainless) is resolved against the real receptor structure — exactly
one matching chain resolves automatically, zero matches or more than
one matching chain is a hard, explicit error naming the ambiguity.

**Supported engines.** `vina`, `smina`, and `gnina` — receptor
preparation uses Meeko's native `--flex` split-receptor mechanism
(`mk_prepare_receptor.py -p -f <chain:resnum>,...`), producing a rigid
receptor PDBQT and a separate flexible-residues PDBQT, both passed to
the engine (`--receptor`/`--flex`). This requires a `.pdb` receptor
input — an already-prepared `.pdbqt` receptor cannot be re-split into
rigid/flexible parts. If Meeko is not installed/on `PATH`, this fails
with a clear Dock2MD error naming the missing binary, never a raw
traceback.

**Where the generated files live.** Both files are written into the
same per-run temporary receptor workspace the (unchanged) rigid-only
path already uses, with deterministic names —
`<workspace>/receptor_rigid.pdbqt` and `<workspace>/receptor_flex.pdbqt`
— independent of residue count or order. That workspace is always
deleted when the run finishes (DD-294; it used to be left in the temp
directory when a `--keep-*` flag was passed). With `--keep-prepared-inputs`
its files are first copied into the results folder (AutoDock4's grid maps
excepted).

**`autodock4` and `rdock`.** `flexible_docking.enabled: true` is
rejected with a clear, engine-specific error for these two engines —
neither has a flexible-receptor implementation. Set `enabled: false`
(or remove the section), or use `vina`/`smina`/`gnina`, to run today.

### Parallel execution (`execution.workers`, DD-058C/DD-058D)

```yaml
execution:
  workers: 4   # default 1 -- fully sequential, today's historical behavior
```

**Purpose.** Docks multiple compounds concurrently, each in its own
worker process — for a real 10,000–1,000,000-compound library, this is
the difference between a run that finishes in a practical amount of
time and one that does not, since Dock2MD spends nearly all of its
runtime waiting on external docking-engine (and PLIP) subprocesses,
not on Python computation.

**`workers: 1` (or the section/key absent) is the default and is
fully backward compatible** — every compound is processed in-process,
in original discovery order, byte-for-byte the same as every Dock2MD
release before DD-058D. Parallel execution is strictly opt-in; setting
`workers` never changes *what* a run computes, only how fast it
computes it (see "Deterministic output ordering" below).

**CPU auto-throttling, automatic.** When `workers > 1` and the engine
is `vina`, `smina`, or `gnina`, Dock2MD automatically passes that
engine's native `--cpu` flag (`max(1, total cores / workers)`) to each
worker's docking subprocess, so the default configuration does not
oversubscribe the machine — without this, every worker's Vina process
would otherwise try to claim every core simultaneously. This is fully
automatic and needs no configuration. There is no workflow key or `run`
option for the engine's thread count (`validate-docking` has `--cpu`, also spelled `--threads`); with
`workers: 1` the engine uses every core. `autodock4` and
`rdock` are not throttled this way — neither parallelizes a single
docking run internally the same way Vina/Smina/GNINA do.

**Interaction with `docking.timeout` (DD-058B).** The two features
compose independently, with no special-casing needed: a docking
subprocess that exceeds `docking.timeout` inside a worker becomes an
ordinary per-compound failure (recorded in `interactions.summary.csv`
with `failure_stage=docking_execution`), exactly as it does in
sequential mode — it does not crash the worker process or affect any
other in-flight compound. A worker **process** crash (a genuine
Python-level process death, not an ordinary timeout or docking
failure) is handled separately: Dock2MD reconstructs the worker pool
once and resubmits whatever was still in flight; if that recurs, the
run aborts with a clear error rather than retrying indefinitely.

**Deterministic output ordering, regardless of worker count.**
Scientific results (which compounds pass, their scores, their ranks)
never depend on `workers` — verified empirically, not just by design,
against real Vina output. Row *order* in each output file follows a
fixed, documented rule:

| File | Ordering |
|---|---|
| `interactions.csv` | Original candidate-discovery order (the order compounds appear in your library file) |
| `interactions.summary.csv` | Same, original candidate-discovery order |
| `final_ranking.csv` — ranked/eligible rows | Ranking order (`final_rank` ascending) |
| `final_ranking.csv` — ineligible rows | Ascending `compound_id` |
| `run_manifest.json` | N/A — every field is a fixed configuration snapshot or a count, never a per-compound ordered list |

Progress logging ("Progress: N/M compound(s) complete") reflects
*completed* compounds, not submitted ones, and is always monotonically
increasing — it never depends on which worker happens to finish which
compound first.

### Checkpoint and resume (`execution.resume`, DD-058E/DD-133)

```yaml
execution:
  resume: auto   # auto (default) | always | never
```

A long screen can be interrupted — a crash, a killed job, a full disk,
a machine that rebooted. Dock2MD writes `interactions.summary.csv` one
compound at a time, so an interrupted run has already banked everything
it finished; `execution.resume` decides what a later invocation against
the same output paths does with that.

The three modes differ only in how they treat what they find:

| mode | nothing written yet | an interrupted run | a finished run, or a half-written location |
|---|---|---|---|
| `auto` (default) | starts fresh | continues it | refuses |
| `always` | refuses | continues it | refuses |
| `never` | starts fresh | starts over | starts over |

**`--overwrite` wins over `auto`:** it discards the interrupted run's checkpoint, so re-running the same command with `--overwrite` after an interruption restarts from zero. Omit it to continue.

**`auto` is the default and is what you want almost always.** Re-running
the same command after an interruption picks up where it stopped;
running it for the first time simply runs. You do not have to remember
which situation you are in, which is the entire point.

**`always` is for when you want to be told you are wrong.** It requires
something to continue from and fails if there is none — useful in a
script that is *supposed* to be resuming, where silently re-docking
50,000 compounds from scratch would be an expensive way to discover a
mistyped output path. The bare CLI flag `--resume` means `always` for
this reason: if you typed it, you are asserting there is something
there.

**`never` ignores checkpoints entirely** and starts over. Your existing
outputs are still protected by the ordinary "output already exists"
check, so `never` on its own will refuse to clobber them; combine it
with `--overwrite` when you genuinely want to replace them.

**What counts as something to continue from.** All of
`interactions.csv`, `interactions.summary.csv` and the
`interactions.run_provenance.json` snapshot written at the start of
every fresh run must be present, and the run must not have finished.
Anything else — one output file without the other, outputs with no
provenance snapshot to check against — is a location Dock2MD will not
continue from and will not silently overwrite either. It stops and says
which file is missing.

**A run that finished is not a checkpoint.** Dock2MD stamps
`completed_at` onto `interactions.run_provenance.json` only after a run
completes all of its real work, so that stamp is what distinguishes
"interrupted" from "done" (a `run_manifest.json` is still honoured as
proof of completion for runs finished by older versions). Resuming a
completed run would append to results that are already final, so `auto`
refuses rather than treating a finished directory as somewhere to
continue. This is what makes `auto` safe to have on by default.
Starting over with `--overwrite` removes the replaced run's
`run_manifest.json`, `PROVENANCE.md`, `CITATION.txt`,
`final_ranking.csv` and `ranking_state.jsonl` first (DD-493), so a new
run that is itself interrupted is a checkpoint, not "a finished run".

**A resume must be the same run.** The configuration snapshot is checked
against the current invocation, and a resume is refused if the Dock2MD
version or a compared setting (receptor path, box, engine tuning,
filters) has changed — there is no "best effort" resume across a
changed config. `dock` and `run` do not resume each other's checkpoints
either (DD-494): `dock` stops after docking and records `docked` rows,
`run` reconstructs and analyzes, and a dataset holding both would sit
under one manifest describing one of them. A checkpoint written by an
older version is judged by the statuses it already holds. The receptor is compared by path, not by file content,
and the eligibility/binding requirements and the ranking choices are not
part of the comparison: a resume under changed requirements or ranking
settings is not refused, so start those runs with `--resume never`. Execution-only settings are exempt on purpose: you may
resume with a different `workers` count, or different `--keep-*`
choices, because those never affect what a run computes.

**What is skipped, and what is retried.** Compounds that reached a
terminal outcome (analyzed, gated by the score threshold, filtered out
before docking, or analyzed with zero interactions) are skipped.
Compounds that genuinely *failed* are retried, on the theory that a
failure is more often a transient problem than a permanent one. If an
interrupted write left a truncated or unterminated last line in any
checkpoint file (the summary, the interactions or coordinates CSV, or
the ranking state), Dock2MD refuses to resume (DD-492): appending would
join the next row onto the fragment and lose both, and Dock2MD does not
edit your files in place to repair them. The message names the file and
its size; start over with `--resume never` and `--overwrite`, or use a
new output directory.

**Resume leaves a trace in the run's own provenance.**
`run_manifest.json` records `resume_mode` (what you asked for),
`checkpoint_state` (what was actually found), `resume_used` and
`resumed_compound_count`, so a completed run says whether it was one
invocation or several, and why — without needing the original command
line.

**On the CLI.** `--resume` alone means `always`; `--resume auto`,
`--resume always` and `--resume never` name a mode explicitly. As with
every other `--config`-compatible flag, an explicitly-given mode
overrides `execution.resume` in the YAML, and an omitted flag never
does. `dock` takes the same flag with the same meaning (before this it
could only be set through the YAML); a `dock` checkpoint is resumed by
`dock`, never by `run` (DD-494).

> `dock2md md run --resume` is a **different, unrelated** switch. The MD
> subsystem has its own per-stage ledger and its own resume semantics —
> see "Resume" under `md run` below. This section is only about the
> docking/interactions pipeline.

### Retained-output layout (`--keep-complexes`/`--keep-raw-docking-output`/`--keep-ligand-structures`/`--keep-prepared-inputs`, DD-058F2, DD-270, DD-297)

One folder per **kind** of file, holding **every compound's file of that
kind side by side**. There are no per-compound sub-folders, so moving,
opening or deleting all the complexes is one folder, not one per
compound. Anything that exists once per run stays in the main folder:

```text
output/
  final_ranking.csv  interactions.csv  interactions.summary.csv
  interactions.coordinates.csv
  run_manifest.json  interactions.run_provenance.json
  PROVENANCE.md  CITATION.txt  receptor_autobox_cleaned.pdb

  complexes/        <id>_pose<N>_complex.pdb     --keep-complexes
  poses/            <id>_out.pdbqt               --keep-raw-docking-output
  ligands/          <id>.sdf                     --keep-ligand-structures
  docking_inputs/   <id>.pdbqt                   --keep-prepared-inputs
  receptor.pdbqt    the engine-prepared receptor  --keep-prepared-inputs
```

A folder exists only if its switch is on. Each file keeps the compound's
identifier, case included, so one compound has one name in every folder.
`ligands/` follows poses and complexes unless you turn it off: a PDBQT
pose carries no bond orders or stereochemistry, so without the SDF it
cannot be re-analysed (`interactions -d poses/`, `batch`, `build --mode
md` find it in `ligands/` on their own). Turning it off while keeping poses
is allowed and logs one warning. It holds **every** docked compound,
including an SDF you supplied unchanged -- a multi-record library cannot be
matched to a compound by file name, so a gap would break `batch` for that
compound.

**File names.** The name is the identifier, made safe for a file system
(spaces and path characters become `_`, at most 80 characters). When two
compounds would get the same name -- the same identifier twice, identifiers
that differ only in case (`Abc`/`abc`, one file on a case-insensitive
drive), or identifiers that become equal once made safe -- **every** member
of that group gets `__<position in the library>` (`Abc__0`, `abc__1`), so
none keeps the bare name and nothing is overwritten. A library that would
still collide is refused before any docking. Re-analysing such poses
reports the file name (`Abc__0`) as the identifier.

For very large libraries `output.retention_layout: sharded` splits **each
kind folder** into buckets of 1000 (`poses/0000/`, `poses/0001/`, ...). Every
Dock2MD reader searches recursively, so both layouts read the same way. A
**resumed** run continues in the layout its folders already use, and refuses
a folder that holds both.

**`--overwrite`** replaces this run's retained files. A flat folder cannot
prove ownership by its shape, so ownership is the file **name**: Dock2MD
removes only files named the way it names them, and refuses, deleting
nothing, if a kind folder holds anything else (your notes, a `.DS_Store`,
a per-compound `<index>_<id>/` folder from an older version). The kind
folders must be separate: none may sit inside another, or be the results
folder itself.

**`dock -o DIR`** makes `DIR` the run folder: `DIR/poses/`, `DIR/ligands/`
and `DIR/docking_summary.csv`.

Nothing is kept unless you ask. Without a `--keep-*` option every
per-ligand and receptor working directory is deleted when the run
finishes, whether it succeeds or fails; with one, only that kind's files
are copied out, and the working directory is still deleted. Measured on
five 1A9U ligands (SMILES input, vina, all switches on): 5 files in each
of four folders, a one-off 270 KB receptor, 1.2 MB of complexes.

**Filenames are sanitized (DD-058H).**
DD-058H made the filename side safe as well --
`ComplexWriter`'s own `<identifier>_pose<N>_complex.pdb` construction
runs the identifier through the same sanitizer (spaces/slashes/reserved
characters replaced with `_`, capped at 80 characters; `run` keeps the case
so one compound has one name in every folder, DD-297) before building the filename, not just the directory
name. This applies to every command that writes a complex PDB
(`build`, `batch`, `interactions`, `screen`, `run`), not only
`--keep-complexes` output — an identifier containing `/` can no
longer silently create an unintended nested directory, and a
pathologically long identifier can no longer push a path past
Windows' `MAX_PATH`.

**Every per-compound engine workspace file is sanitized the same
way (DD-058H).** All five docking-engine adapters' ligand-preparation
step, and Dock2MD's own reference-ligand reconstruction step, build a
temporary SDF/PDBQT filename from the compound's identifier inside a
private, per-compound temp directory — this is unrelated to
`--keep-*` retention and applies to every run regardless of which
flags you pass. These now route through the same shared sanitizer.
This closed a real, more severe variant of the same bug: since the
temp-file writer never creates missing parent directories, an
identifier containing `../` segments could otherwise walk the written
file *outside* the intended temporary workspace entirely rather than
just failing or creating an unwanted subdirectory inside it.

**Worker-crash orphaned workspaces.** If a worker process crashes
outright (a genuine process death, not an ordinary per-compound
failure — see the parallel-execution section above), that one
compound's temporary working directory is not cleaned up, since the
worker never reaches its own cleanup step. This is bounded and
low-impact: DD-058C/D's pool-reconstruction policy allows at most one
such crash before a run aborts, so a worst case leaves one or two
stray directories in your OS temp directory holding only transient
intermediate files (never final outputs) — safe to delete manually, or
left for your OS's own temp-directory housekeeping.

## 8b0. Which template do I start from?

Every shipped template lives in `src/dock2md/templates/`. Two commands
scaffold from them, and they scaffold different shapes: `dock2md init`
creates a whole project directory (receptor/, ligands/, output/, a
README, a workflow YAML), while `dock2md md init` copies a single
self-contained MD file.

| Template | Start here when | Scaffold with |
|---|---|---|
| `workflow_minimal.yaml` | docking only, smallest working file | `dock2md init --template minimal` |
| `workflow_standard.yaml` | every stable docking capability, with starting defaults, including a weighted ranking (`weighted_rank_sum` over docking score and hydrogen bonds); the reference | `dock2md init --template standard` |
| `workflow_existing_docking.yaml` | you already have docking output from elsewhere | copy by hand |
| `md_standard.yaml` | the standard MD workflow (GAFF2/OpenFF) — sensible defaults, mainly change your inputs + production duration; also the living schema reference | `dock2md md init --template standard` (default) |
| `md_apo.yaml` | protein-only MD, no ligand | `dock2md md init --template apo` |
| `md_charmm.yaml` | the CHARMM36/CGenFF route, its own separate three-download workflow | `dock2md md init --template charmm` |
| `filtering.yaml` | property/ADMET/alert filtering, as a separate file | `--filter-config` |
| `chembl.yaml` | retrieving a bioactivity dataset from ChEMBL | `chembl retrieve` |
| `model_dataset.yaml` | a model-ready dataset (pharmacophore/ML/QSAR) from your inputs, a workflow of your own or a finished run, with optional MD on the top compounds (DD-404) | `dock2md export-dataset --write-template model_dataset.yaml` |
| `execution_local.yaml` / `execution_remote_ssh.yaml` / `execution_hpc_slurm.yaml` | choosing where a run executes | `--execution` |

The MD templates are mutually exclusive starting points, not layers: pick
the one matching the run you want and edit it, rather than combining them.

## 8b0a. Running somewhere else: execution profiles (`--execution`, DD-143)

An execution profile says **where and how** a run happens and holds no scientific parameter: the receptor, ligands, docking settings and analysis stay in the workflow file, which does not refer to the profile. `dock2md run` and `dock2md md run` both take `--execution PROFILE.yaml`, `--execution-dry-run` and `--detach`; the last two require `--execution`, and `--execution` requires a workflow or MD config file.

| Profile | Use it for |
|---|---|
| `execution_local.yaml` | this machine (the default without any profile); change it to use `--detach` and keep a long run alive after you close the terminal |
| `execution_remote_ssh.yaml` | another Linux machine over SSH: the project folder is uploaded, the ordinary command runs there, and results come back |
| `execution_hpc_slurm.yaml` | a cluster: SSH to the login node and submit through Slurm; `backend: local` with `scheduler: slurm` does the same from a login node you are already on |

No command copies these files (`dock2md init` offers only the `minimal` and `standard` workflow templates): take the profile from `src/dock2md/templates/` in the repository or from the `templates` folder of the installed package, and copy it next to your workflow file. The SSH and Slurm profiles ship with **example** values (`login.hpc.example.edu`, a `gpu` partition, `proj-1234`): the banner at the top of each lists what to change.

**Preview first.** `--execution-dry-run` prints the resolved plan (workspace, transfer filters, the exact command and, for SSH and Slurm, the generated job script) and exits. It connects to nothing, so it shows that the profile is well-formed but cannot show that the host, partition or account exist.

**Paths must stay inside the project folder.** What is uploaded is the directory that holds your workflow file, so every path in it must be relative and inside that directory. Dock2MD checks this before uploading and names the offending paths; it does not rewrite them. The shipped MD example (`examples/protein-ligand-basic/amber/project.yaml`) refers to `../receptor.pdb` and is therefore refused for SSH and Slurm until the inputs are placed inside the folder; running it locally needs no change.

**A detached run.** `--detach` submits the run, prints the job id and workspace, and exits. The job writes `dock2md_job.sh` (the script), `dock2md_job.out` (its log) and `dock2md_job.rc` (the exit code; 0 is success; the file appears only when the run ends) in its workspace. For a local profile the workspace is your project folder and the results are where the workflow file puts them. For SSH and Slurm the results are not fetched for you after `--detach`: copy them back once `dock2md_job.rc` exists. An attached run (no `--detach`) watches the job and brings the results back itself.

**What has been checked.** All three shipped profiles load (a CI test) and give a correct plan in a dry run for both commands (2026-11-11). The local profile with `--detach` was run end to end on a one-ligand docking (EV-BENCH-297). The SSH and Slurm profiles were also run against a real SSH host and a real single-node Slurm on a Linux VM, edited only as their banners say (EV-BENCH-298): attached and detached runs, a failed job that still downloads its log, and a `monitor.timeout` that cancels the job. They have **not** been run on a production cluster, so modules, partitions, accounts and shared filesystems at your site remain untested: treat your first real submission as the first test of your profile. This layer is frozen infrastructure.

## 8b. `init` — project scaffolding (DD-052A)

`dock2md init` creates a complete project skeleton in one command --
the fastest path to a first `dock2md run --config workflow.yaml`.
Performs no docking, reconstruction, or analysis; only writes files.

```bash
dock2md init [DIRECTORY] [--template minimal|standard] [--overwrite]
```


### Both supported invocation patterns

`DIRECTORY` is optional and positional -- three equivalent-in-spirit
forms, all supported:

```bash
dock2md init                # scaffold in the current directory (DIRECTORY omitted)
dock2md init .               # scaffold in the current directory (DIRECTORY explicit)
dock2md init my_project      # scaffold a new my_project/ directory (created if missing)
```

The first two are identical -- omitting `DIRECTORY` and passing `.`
both target the current directory. The third creates (or fills in) a
named sub-directory, useful for keeping one project per experiment
without first `mkdir`-ing and `cd`-ing yourself.

- `DIRECTORY` (optional, positional): where to create the project.
  Default: the current directory. Created if it doesn't exist.
- `--template`: which shipped `workflow.yaml` to start from. Default:
  `minimal`.
  - `minimal` -- docking only, no score gate, no eligibility, no ranking.
  - `standard` -- every STABLE, production-ready workflow-YAML
    capability, doubling as the living schema reference (supersedes
    hand-reading `docs/examples/workflow_legacy_v1.yaml` for this purpose).
    It ranks by an example weighted combination of docking score and
    hydrogen bonds (weights 0.40 and 0.20, marked as examples in the
    file); the score gate, filters and the metrics that need your target's
    biology ship switched off. A run prints the ranking it will apply
    before it starts, and the manifest records it. Formerly this file was
    called `advanced`; `--template advanced` now refuses and names
    `standard` (DD-465).
    Deliberately never auto-exposes an experimental/provisional
    capability just because it exists in the codebase -- e.g. GNINA
    execution itself remains provisional (see `--engine` in §8a); the
    template's GNINA-specific options are shown but explicitly
    caveated, not presented as equally solid as Vina/Smina/AutoDock4/
    rDock.
  - A fourth template, `workflow_property_ranking.yaml`, used to ship
    here as a hand-copied "scientific policy only" file. It was
    **removed** (DD-170): its two halves are now covered better
    elsewhere -- chemical policy by `filtering.yaml` via
    `--filter-config`, and ranking policy by `workflow_standard.yaml`
    (a fresh run) or `workflow_existing_docking.yaml` (docking output
    from elsewhere). Keeping a fourth overlapping workflow mainly made
    users ask which one they were supposed to use.
- `--overwrite`: required to replace an existing `workflow.yaml`/
  `README.md` in the target directory (same fail-before-writing
  convention as every other command's `--overwrite`, see
  `output_preflight.py`). The `receptor/`/`ligands/`/`output/`
  directories and anything already placed inside them are never
  touched by `init`, with or without `--overwrite` -- it's always safe
  to re-run `dock2md init` after adding your own files.

Generated layout:

```
DIRECTORY/
    workflow.yaml   # from the selected template
    receptor/       # empty -- place your receptor file(s) here
    ligands/        # empty -- place your ligand library here
    output/         # empty -- workflow.yaml's output paths point here
    README.md       # the four steps above, nothing more
```

The two templates are real, version-controlled package resources
(`src/dock2md/templates/`), not strings embedded in `cli.py` -- edit
`workflow.yaml` after generation exactly as you would any other file;
nothing about it is special-cased at `run` time.

## 8b. `rank` — standalone, re-runnable ranking (DD-089)

`dock2md rank` ranks a library from an **existing** `interactions.csv`
(as produced by `interactions` or `run`) into `final_ranking.csv`. It is
the standalone form of the ranking `run --config` does in-pipeline —
same ranking engine, same configuration grammar, **byte-equivalent
output** — but because it reads already-finished interaction analysis,
you can change the ranking criteria and re-rank *without* repeating
docking, complex reconstruction, or PLIP.

Two forms, mirroring `run`:

**1. Inline flags** — the common case:

```bash
dock2md rank --interactions interactions.csv -o final_ranking.csv \
    --strategy rank_sum \
    --metric docking_score --metric docking_score_per_heavy_atom
```

**2. `--config` YAML** — the same `ranking:` grammar as `run --config`
(§8a's ranking vocabulary applies verbatim, including `key_contacts`,
`important_residues`, `binding_site`, `weighted_rank_sum`, etc.):

```yaml
# rank.yaml
interactions_csv: interactions.csv
final_ranking_csv: final_ranking.csv
engine: vina
ranking:
  strategy: rank_sum
  metrics: {docking_score: {}, docking_score_per_heavy_atom: {}}
  primary_metric: docking_score
```

```bash
dock2md rank --config rank.yaml
# --interactions / -o override the YAML's paths if given
```

A `binding_requirements` or `complex_requirements` section in the same YAML
is applied as in `run --config` (DD-416): `mode: filter` and
`complex_requirements` report the compounds that fail them as ineligible
(with the reason) instead of ranking them, and `mode: penalize` feeds the
`essential_residue_satisfaction` metric. Both name receptor residues, so they
need `--receptor` (or `receptor:` in the YAML). Before DD-416 `rank` accepted
these sections and ignored them.

The companion `interactions.summary.csv` is found automatically next to
`--interactions` (override with `--summary`); `--receptor` is only needed
when a ranking metric references key contacts / important residues / a
binding site, or a requirements section is present (for chain-qualified
residue resolution). Pass `--overwrite`
to replace an existing `final_ranking.csv` — expected when re-ranking.

**How re-ranking stays free of upstream work.** `rank` rebuilds the same
per-compound ranking rows the fused pipeline builds in memory — the
docking score and interaction fingerprint come straight out of
`interactions.csv`, the heavy-atom count out of the summary CSV — and
drives the identical ranking engine. So `rank`'s output for a given spec
is the same bytes `run` would have written, and trying a different
`--strategy`/`--metric` re-reads the interaction dataset only, never the
docking engine or PLIP.

**Scope note.** `interactions.csv` carries a docking score only for
compounds that produced at least one interaction row. A compound that
docked and passed the gate but had zero interactions has no score
persisted there, so it is reported and excluded from ranking (a warning
names them). Including such compounds (via an authoritative scores CSV)
and eligibility-gated re-ranking are planned additions; for the common
case — rank the hits that formed interactions — the output is complete
and byte-equivalent to `run`.

## 8b. `filter` — standalone, receptor-free library triage

`dock2md filter` applies the pre-docking compound filters on their own,
with no receptor and no docking box:

```bash
dock2md filter --ligands library.sdf --filter-config filtering.yaml \
    -o survivors.smi --summary filter_report.csv
```

It is the same stage `run`/`dock` perform before docking — the same
`filtering.yaml`, the same descriptor/ADMET/structural-alert rules, the
same order (physicochemical and drug-likeness first, then ADMET-AI
endpoints on those survivors, then structural alerts on those) — reached
without having to name a target. That is what makes it useful early: a
vendor library can be cut down to the compounds worth docking *before*
the project has chosen a receptor, and the same file then feeds `run`
unchanged.

There is only one implementation of those rules. `filter` reads the
configuration through the identical parser the workflow loader calls and
executes the identical filter functions the pipeline executes; the
command itself contributes discovery, serialization and reporting and
nothing else. A change to what `molecular_weight: {max: 500}` or `pains`
means therefore lands in both places at once, by construction, rather
than by remembering to.

**Configuration** is `filtering.yaml` exactly as `--filter-config`
documents it for `run`/`dock` (§ Property filter / ADMET prediction):
`physicochemical`, `druglikeness`, `structural_alerts`, `toxicity` and
`admet` sections, each with its own `enabled`. Get a copy of the shipped,
fully-commented starting point with:

```bash
dock2md filter --write-example-config filtering.yaml
```

(`--overwrite` if one already exists at that path). Edit the result, then
pass it back in as `--filter-config`. A configuration that enables
nothing is refused rather than silently copying the library —
"everything passed" and "nothing was checked" must never look alike.

**Outputs.** `-o` chooses its own format by extension: `.smi`/`.smiles`
writes `SMILES<TAB>identifier` lines, `.csv` an `identifier,smiles`
table, and `.sdf` copies the surviving 3D records through with the
coordinates they arrived with. An `.sdf` output from a SMILES-only
library is refused, not satisfied by embedding conformers the input
never had.

**Reporting follows the same "never a silent drop" rule as the pipeline.**
`--summary` writes one row per *discovered* compound — not per reject —
with `candidate_index`, `identifier`, `original_format`, `status`
(`passed`/`filtered`), `failure_stage` and `message`. The
`failure_stage` values are the ones a run's `interactions.summary.csv`
already uses (`property_filter`, `admet_prediction`,
`structural_alert_filter`), and each rejection message names the
descriptor or endpoint, the observed value and the threshold it
violated. A funnel — discovered, rejected per stage, passed — is printed
at the end.

**A compound whose chemistry cannot be parsed passes through
unfiltered**, exactly as it does in the pipeline: that is a preparation
failure, reported per-compound by ligand preparation later, not a filter
rejection. Such a record can be carried into an `.sdf` output verbatim;
a `.smi`/`.csv` output refuses loudly rather than dropping it.

## 8c. `md run` — molecular dynamics workflow (DD-069)

> **Two spellings are valid, and this section documents the older one.**
> DD-167/DD-168 introduced an `input:`/`force_field:` vocabulary built
> from real `enabled: true/false` mode blocks, and that is what every
> shipped template now uses — so a reader who follows this section and
> then opens `md_standard.yaml` will see different key names for the same
> settings. Both parse, permanently; mixing them in one document is a
> hard error. The mapping:
>
> | This section (still valid) | Shipped templates |
> |---|---|
> | `complex:` | `input.complex.file` |
> | `ligand.identifier` / `.reference` / `.resname` | the same names under the enabled `input.<mode>` (identifier now optional) |
> | `receptor:` + `ligand.docked_complex` | `input.receptor_and_pose.receptor` + `.pose` |
> | `system.mode: apo` + `receptor:` | `input.apo` (`enabled`, `file`) |
> | `charmm_gui.directory` + `system.identifier` | `input.charmm_gui.directory` |
> | `force_field.family: GAFF2` + `acpype_bin` | `force_field.gaff2` |
> | `force_field.family: OpenFF` + `offxml` | `force_field.openff` |
> | `force_field.family: CGenFF` + `str_path`/`mol2_path` | `force_field.charmm36` + `input.<mode>_cgenff`'s `str`/`mol2` |
> | `force_field.family: CHARMM` | `force_field.charmm36` with `input.charmm_gui` enabled |
> | `force_field.resname` | `force_field.charmm36.ligand_name` |
>
> `CGenFF` and `CHARMM` were never two force fields — see DD-167. Full
> capability inventory, including which input form each force field and
> engine can consume: `docs/MD_YAML_CAPABILITY_MATRIX.md`.

```
dock2md md run project.yaml [--engine gromacs|openmm] [--resume] [--workspace DIR] [--gmx-bin PATH] [--threads N] [--device auto|cpu|gpu]
dock2md md run --complex complex.pdb --ligand ligand.sdf [--engine gromacs|openmm] [--forcefield gaff2|charmm36|openff] [--time NS] [--temperature K] [...]
```

Runs the full MD pipeline (DD-063/DD-065–068) for ONE receptor +
docked ligand: ligand parameterization (ACPYPE/GAFF2, CGenFF/
CHARMM36, or OpenFF/SMIRNOFF, DD-081) → system preparation (topology merge, solvation,
neutralization) → a validated execution plan → real molecular dynamics
(energy minimization, NVT/NPT equilibration, production MD) →
trajectory analysis (RMSD, RMSF, radius of gyration, SASA, PLIP
interaction persistence) → a `RunManifest` + a human-readable
`analysis/report.md`. The radius of gyration is that of the ligand when
the system has one and of the protein otherwise (DD-070); the report's
section and summary line name the selection, and `radius_of_gyration.csv`
holds only that one series. Unlike `run`, this is single-compound, not a
library workflow — see `examples/protein-ligand-basic/` for a complete,
real, runnable example (start there before writing your own config).

### Simulation engine (`engine:`/`--engine`, DD-079/DD-080/DD-088, Phase D.3/D.4)

`engine: gromacs|openmm` (YAML, top-level key) or `--engine` (CLI,
either mode, overrides the YAML) selects which `SimulationBackend`
conformer actually runs the MD stages. Default: `gromacs` — every
config written before this feature existed continues to mean exactly
what it means today. `openmm` supports both apo (protein-only) and
protein-ligand complex runs for **GAFF2 and OpenFF ligands** (DD-088,
via `openmmforcefields.generators.SystemGenerator`) — a complex-mode
config with `--engine openmm` and `force_field.family: CGenFF`
(CHARMM36's own GROMACS-ported `.str`/`.mol2` form) fails with a
clear, structured error at the preparation stage, not a silent
fallback to GROMACS or a guess at chemistry. CHARMM36/CGenFF
chemistry itself IS supported under `engine: openmm`, but via a
separate, independent mechanism — `force_field.family: CHARMM` plus a
real CHARMM-GUI project directory (DD-090); see the "Native
CHARMM/CGenFF" section below. Trajectory analysis is also not yet
available for OpenMM runs, for either mode — the pipeline reports this
plainly and skips that stage rather than attempting it. See
`docs/MD_FEATURE_INVENTORY.md`'s "Simulation engine backend" table for
the full, honest, capability-by-capability comparison — OpenMM is not
a feature-for-feature clone of the GROMACS path, and isn't meant to be
(DD-080's own governing principle: shared scientific intent,
backend-specific realization). `--threads` is GROMACS-specific.
`--device` applies to both engines: for OpenMM, `auto` picks the first
usable CUDA or HIP platform (probed with a tiny test context), then
OpenCL (announced as possibly a CPU OpenCL driver), and otherwise CPU,
printing why each GPU platform was passed over; `gpu` requires CUDA or
HIP and refuses before system preparation if neither works (OpenCL
alone is not accepted, since it can run on a CPU driver); `cpu` uses
the CPU platform. YAML `openmm.platform` overrides the choice, but a
contradiction (`openmm.platform: CPU` or `OpenCL` with `--device gpu`,
or a GPU platform with `--device cpu`) is refused, as is an
unregistered platform or an explicit GPU platform that cannot create a
context. The platform used is printed and recorded as
`md_stage.execution` in `run_manifest.json` (F-17, DD-261).

### Native CHARMM/CGenFF via a CHARMM-GUI project directory (DD-090, GROMACS or OpenMM)

**This path requires real CHARMM-GUI "PDB Reader & Manipulator" +
"Ligand Reader & Modeler" output — a plain, Dock2MD-reconstructed
`receptor.pdb`/`complex.pdb` will NOT work here.** CHARMM36's own
residue templates require explicit N-/C-terminal patches that only
CHARMM-GUI's PDB Reader applies; a plain receptor PDB fails template
matching with a "missing terminal capping group" error. This is a
genuine CHARMM36 scientific requirement, not a Dock2MD limitation —
confirmed directly before this feature was built (DD-090's own
Evidence section).

This is a second, independent way to get CHARMM36/CGenFF chemistry
into a run — distinct from the Quick MD CLI's `--forcefield charmm36`
path below, which takes CGenFF web-service `.str`/`.mol2` output plus
a local GROMACS force-field port directly (no CHARMM-GUI involved) and
only runs under `engine: gromacs`. The CHARMM-GUI path instead takes
one real CHARMM-GUI job directory and runs on **either** engine
(DD-090 for `engine: openmm`, DD-099 for `engine: gromacs`) — same
directory, same YAML shape, either way.

**How to obtain the directory** — this is CHARMM-GUI output, generated
once, by hand, at [charmm-gui.org](https://charmm-gui.org), not
something Dock2MD produces:
1. Run "PDB Reader & Manipulator" on the **complex.pdb Dock2MD already
   generated for you** (protein + docked ligand pose, from `build`/
   `dock2md md run`'s own `complex:` input) — not the receptor alone;
   CHARMM-GUI's job is one combined complex.
2. On the same job, run "Ligand Reader & Modeler" on the **same
   reference ligand file** you'd otherwise pass as `ligand.reference`
   (the SDF/MOL2 you docked from) — this is what gives the ligand its
   real bond orders/formal charges/CGenFF parameters.
3. Download the finished job and point `charmm_gui.directory` at its
   top level, unmodified.

```yaml
engine: gromacs                      # or: openmm — identical directory either way

system:
  identifier: LIG

charmm_gui:
  directory: ./charmm-gui-job/       # the CHARMM-GUI job directory, unmodified

force_field:
  family: CHARMM
  ff_dir: /path/to/charmm36-*.ff     # required for engine: gromacs only —
                                     # omit entirely for engine: openmm
                                     # (its own bundled charmm36.xml is used)
```

`receptor:`/`complex:`/`ligand:` are all forbidden in this mode (a
clear, structured config error names whichever were present) — the
CHARMM-GUI directory already supplies both the receptor structure
(CHARMM-GUI's own N-/C-terminal-patched PDB) and the ligand's
chemically-complete bond-order reference (its own SDF), and allowing
both would leave which one is authoritative ambiguous. Only the one
CHARMM-GUI layout above ("PDB Reader & Manipulator" + "Ligand Reader &
Modeler") is supported — other CHARMM-GUI modules (Solution Builder,
Membrane Builder, ...) produce a different directory layout and are
refused with a structured error naming every expected file that's
missing, not silently accepted. Everything downstream (solvation,
protocol, execution, manifest, checkpointing) works exactly as it does
for GAFF2/OpenFF runs on the same engine — CHARMM is not a special
case past preparation. See `docs/DESIGN_DECISIONS.md` DD-090/DD-099
for the full architecture and the real evidence behind these
constraints.

### Quick MD CLI — no YAML file required

For a standard protein-ligand complex run, a config file isn't
necessary at all:

```bash
dock2md md run --complex complex.pdb --ligand ligand.sdf --forcefield gaff2 --time 100
```

CHARMM36/CGenFF needs two more real, externally-obtained chemistry
files plus the local force-field port directory (see
`docs/MD_CHARMM36_CGENFF_WORKFLOW.md` for how to obtain them) —
`--ligand` is still required alongside them, since it serves a
different purpose (the bond-order/formal-charge extraction template,
not the CGenFF chemistry itself):

```bash
dock2md md run --complex complex.pdb --ligand ligand.sdf \
    --forcefield charmm36 --str ligand.str --mol2 ligand.mol2 \
    --ff-dir /path/to/charmm36-*.ff --time 100
```

OpenFF/SMIRNOFF (DD-081) is fully automated end to end, like GAFF2 —
no extra required files, with an optional `--offxml` to select a
specific SMIRNOFF force field generation (default: Dock2MD's own
currently-shipped `openff-2.2.0.offxml`, Sage):

```bash
dock2md md run --complex complex.pdb --ligand ligand.sdf \
    --forcefield openff --time 100
```

Every flag not passed gets the exact same real default a YAML config
with that key omitted would get (300 K, 10 ns production, ...) —
`ExecutionPolicy.build_plan`'s own defaults are the single source of
truth either way, so the two entry points can never drift apart.
`--resume`/`--workspace`/`--gmx-bin`/`--threads`/`--device` (below) work
identically in both modes. `--identifier` (default `LIG`) sets the
ligand's short, GROMACS-safe compound name.

This is intentionally not feature-complete — it covers the common
"I have a protein-ligand complex, run MD" case only. Apo (protein-only)
runs and per-capability analysis selection still require a YAML config
(`dock2md md init --template apo`). A config file and Quick MD CLI
flags cannot be combined in one invocation — pick one.

### Full workflow — YAML config

Three ready-to-copy config templates ship at `src/dock2md/templates/`
(same precedent as docking's own `workflow_minimal.yaml`/
`workflow_standard.yaml`). Copy one into a real directory with
`dock2md md init` (e.g. `dock2md md init --template apo .`) — open the
copied file in any text editor (VS Code, Notepad++, vim, ...):

- `md_standard.yaml` — the standard, default MD workflow (GAFF2/OpenFF):
  every real, currently-implemented complex-mode key (force_field,
  solvation, protocol, analysis, output, execution), already at sensible
  defaults for a normal run. A user mainly changes the input files and
  `protocol.production_length_ns`; rarely-tuned parameters live in
  `protocol.advanced:`. Doubles as a living schema reference, the MD
  equivalent of `workflow_standard.yaml` (DD-177).
- `md_apo.yaml` — a separate, standalone, fully live (not
  commented-out) protein-only (apo) MD template, same level of detail
  as `md_standard.yaml`. Protein-ligand-complex mode and apo mode are
  mutually exclusive at the schema level (an apo run rejects a
  `ligand:` section outright), so apo gets its own complete file rather
  than a partial variant of the complex-mode templates.
- `md_charmm.yaml` — the CHARMM36/CGenFF force field's own separate
  template (DD-174/DD-176/DD-177): its own four input modes
  (`charmm_gui`, `complex_cgenff`, `receptor_and_pose_cgenff`,
  `charmm_gui_split`), each needing real, separately-obtained downloads
  (docs/MD_CHARMM36_CGENFF_WORKFLOW.md §6) — split out of
  `md_standard.yaml` so that complexity doesn't leak into the standard
  GAFF2/OpenFF workflow.

### Config file (`project.yaml`)

`receptor` and `complex` are two real, mutually-exclusive input
SHAPES (DD-075) — supplying both is a hard config error. `complex` is
preferred: one real PDB (a receptor + docked ligand pose, e.g.
Dock2MD's own reconstruction output) serves both roles — Dock2MD
derives a clean, protein-only receptor from that same file's own
`ATOM` lines automatically (stripping every `HETATM` record: the
ligand, and any crystallographic waters/ions/cofactors), confirmed at
the byte level to lose no information a separately-supplied
`receptor.pdb` wasn't already required to omit. `receptor` (paired
with `ligand.docked_complex`, unchanged from every pre-DD-075 config)
remains fully supported for a receptor/pose pair that didn't come from
Dock2MD's own reconstruction:

```yaml
complex: complex.pdb            # receptor + docked ligand pose, ONE real PDB
                                 # (preferred -- see above). Alternative:
                                 #   receptor: receptor.pdb   # protein-only, pdb2gmx-ready PDB
                                 # paired with ligand.docked_complex below
                                 # (never both -- rejected as ambiguous)

ligand:
  identifier: JZ4                # your own short, GROMACS-safe compound name
  # docked_complex: complex.pdb  # ONLY used with the 'receptor:' alternative
                                  # above -- omitted when top-level 'complex:' is used
  reference: reference.sdf       # bond-order/formal-charge template for the ligand
  chemistry_basis: reference_chemistry   # optional, default shown
  ligand_source: docked                  # optional, default shown

force_field:
  family: GAFF2                  # or CGenFF, or OpenFF (DD-081)
  # GAFF2/ACPYPE:
  # acpype_bin: /path/to/acpype  # optional override -- unset searches PATH
  # OpenFF/SMIRNOFF (DD-081) -- fully automated end to end, like GAFF2:
  # offxml: openff-2.2.0.offxml  # optional -- unset uses Dock2MD's own default (Sage 2.2.0)
  # CGenFF (see docs/DESIGN_DECISIONS.md DD-064C for how to obtain these,
  # and docs/MD_CHARMM36_CGENFF_WORKFLOW.md for the full workflow):
  # str_path: ligand.str
  # mol2_path: ligand.mol2
  # resname: LIG
  # ff_dir: /path/to/charmm36-*.ff
  # cgenff_charmm2gmx_script: /path/to/cgenff_charmm2gmx.py
  #   ^ optional (DD-073) -- third-party software (Lemkul-Lab), never
  #     bundled/redistributed by Dock2MD. Resolved through the exact
  #     same PATH-lookup/override policy every other external tool
  #     (gmx/acpype/vina/...) uses: an explicit path here always wins;
  #     omitted, PATH is searched for a file literally named
  #     `cgenff_charmm2gmx.py`. Unlike a real standalone binary, this
  #     script does not need its own execute bit set (it is always
  #     invoked as `python cgenff_charmm2gmx.py ...`, never run
  #     directly) -- a plain `git clone`'s default file permissions
  #     already work.

protocol:                        # passed through to ExecutionPolicy --
  em_nsteps: 50000                # every key below is optional; the
  timestep_fs: 2.0                # value shown is the real default
  constraints: h-bonds            # used when a key is omitted.
  temperature_k: 300.0
  tcoupl: v-rescale
  pressure_bar: 1.0
  pcoupl: c-rescale
  pcoupltype: isotropic
  nvt_length_ps: 100.0
  npt_length_ps: 100.0
  production_length_ns: 1.0       # (10.0 if omitted -- shown here as
                                   # this project's own example choice)
  trajectory_interval_ps: 10.0
  # seed: 42                      # optional; integer only (Type A
                                   # refusal if fractional). Omitted ->
                                   # GROMACS's own -1 "randomize per
                                   # run" default, unchanged prior
                                   # behavior. A declared seed makes
                                   # NVT's initial velocity generation
                                   # reproducible. It does NOT make the
                                   # run reproducible: the v-rescale /
                                   # c-rescale coupling is reseeded on
                                   # every run by GROMACS's `ld-seed`,
                                   # which Dock2MD does not set (the
                                   # manifest records it as -1). Two
                                   # runs of one seed differ -- use
                                   # replicas, not a seed, to measure
                                   # that variation. With
                                   # engine: openmm the seed means
                                   # something else (DD-319) -- an
                                   # unset seed, or -1, is the fixed
                                   # seed 0 and the integrator is
                                   # never seeded; see the table below.

solvation:                        # optional -- entirely omittable, see
  box:                             # the "solvation:" reference below
    type: dodecahedron             # optional, default: cubic
    distance_nm: 1.2                # optional, default: 1.2
  ions:
    concentration_m: 0.15           # optional, default: 0.0 (neutralize-only)
    positive: NA                    # optional, default: NA
    negative: CL                    # optional, default: CL

analysis:
  capabilities: [rmsd, rmsf, radius_of_gyration, sasa, interaction_persistence,
                 thermodynamics, pca, covariance, dccm, ligand_com, ligand_rmsd, dssp]
  # the current DEFAULT_CAPABILITIES set (analysis_engine.py). Opt-in
  # capabilities (`clustering`, `reference_interactions`, and GROMACS-only
  # `water_site`) are off by default -- add them explicitly if wanted (see
  # the capability matrix and `analysis.water_site:` reference below);
  # `mmpbsa` remains DEFERRED (raises a clear error, not a silent no-op).
  # water_site:                  # required when `water_site` is enabled (GROMACS only, DD-224/DD-346)
  #   reference: "resname SOL and resid 900"
  #   site_atoms: "protein and resid 102 and name OG"  # optional; default auto-anchors within 0.50 nm
  #   cutoff_nm: 0.35                                  # optional; default 0.35 nm

output:
  workspace: run_output          # everything this run writes goes here

execution:
  resume: false                  # see below
  # gmx_bin: /path/to/gmx        # optional override
  # nt: 4                        # optional, illustrative value only -- YOUR
                                  # OWN machine's mdrun thread-count choice;
                                  # never a Dock2MD default (see below)
```

Every path in the YAML is resolved relative to the YAML file's own
directory, never the current working directory. Unknown keys anywhere
in the file are a hard error (same discipline as the docking
`workflow.yaml` schema).

### `protocol:` key reference

Every key is optional; the default is what `ExecutionPolicy` uses when
a key is omitted (`execution_policy.py`'s `_stage_settings`). Nothing
here is Dock2MD's own scientific opinion — every value is transcribed
exactly as declared (DD-063C Type B), never second-guessed, except the
two coupled-consistency/scope checks noted below.

**`engine: openmm` reads only some of these keys (DD-322).** OpenMM thermostats with a
`LangevinMiddleIntegrator`, couples pressure with an isotropic `MonteCarloBarostat` and minimises with
its own default tolerance, so `tcoupl`, `pcoupl`, `pcoupltype`, `tau_t_ps`, `tau_p_ps`,
`compressibility_bar`, `emtol_kj_mol_nm` and `energy_output_interval_ps` have no effect there. A config
that sets one of them to anything but its default (the values in the table, which the shipped
templates declare) is refused when it is read, with the key, the value and what OpenMM does instead; the
same config with `engine: gromacs` is accepted and honoured. `energy_output_interval_ps` has no default,
so any value is refused for OpenMM; use `openmm.state_report_interval_steps`. `tau_t_ps` is not
converted to `openmm.friction_per_ps`: they are different quantities. The `PROVENANCE.md` of an OpenMM
run says what it used (the "Coupling (OpenMM)" line: integrator, friction, barostat and its frequency,
minimiser) and does not list these keys as "preserved as declared". The keys OpenMM does read are
`temperature_k`, `pressure_bar`, `timestep_fs`, `constraints`, `seed`, the stage lengths,
`trajectory_interval_ps`, `em_nsteps` and `advanced.cutoff_nm`. What the `seed` does there is its own (DD-319): see the `seed` row in the table below.

| Key | Applies to | Default | Notes |
|---|---|---|---|
| `em_nsteps` | EM | `50000` | Max steepest-descent steps; EM stops earlier on real Fmax convergence. |
| `timestep_fs` | NVT/NPT/production | `2.0` | Paired with `constraints` — see "Coupled checks" below. |
| `constraints` | NVT/NPT/production | `h-bonds` | Any GROMACS-valid value (e.g. `none`, `h-bonds`, `all-bonds`) is passed through; only the `all-bonds` requirement above is enforced. |
| `temperature_k` | NVT/NPT/production | `300.0` | Reference temperature for both the thermostat and (if `gen-vel` applies) initial velocity generation. |
| `tcoupl` | NVT/NPT/production | `v-rescale` | Any GROMACS thermostat name. `berendsen` in the **production** stage specifically is disclosed as a Type C limitation (well-documented not to sample the correct ensemble — Basconi & Shirts, *J. Chem. Theory Comput.* 2013, 9, 2887–2899) but not refused; the same setting in EM/NVT/NPT equilibration is not flagged. |
| `pressure_bar` | NPT/production | `1.0` | Ignored unless `pcoupl` is also effectively active (both are always set together by `ExecutionPolicy` once a protocol reaches NPT/production, so this pairing is automatic — you don't need to remember to set both yourself). |
| `pcoupl` | NPT/production | `c-rescale` | Any GROMACS barostat name. |
| `pcoupltype` | NPT/production | `isotropic` | **`isotropic` is effectively the only supported value today** — `semiisotropic`/`surface-tension`/`anisotropic` are refused outright (Type D) as membrane-simulation concepts, outside Dock2MD's declared scope (protein + small-molecule ligand + explicit solvent + standard ions only). |
| `nvt_length_ps` | NVT | `100.0` | Also the NVT stage-progression duration (`stage_progression_criteria`) — the same number in both places, never independently drifting. |
| `npt_length_ps` | NPT | `100.0` | Same duration/progression-criteria consistency as `nvt_length_ps`. |
| `production_length_ns` | production | `10.0` | |
| `trajectory_interval_ps` | production | `10.0` | Drives `nstxout-compressed` — always set (real default, never silently 0/off), so production always writes an analyzable `.xtc` even if this key is omitted. |
| `seed` | NVT/NPT/production | `-1` | Integer only (a fractional seed is refused, Type A). **GROMACS:** the seed is `gen-seed`; `-1` is GROMACS's own "randomize per run" sentinel, and a declared value makes NVT's initial velocity generation reproducible, **not the run** — the stochastic thermostat/barostat is seeded separately by `ld-seed`, which Dock2MD leaves at `-1` (randomized per run), so two runs of one seed still differ. **`engine: openmm` (DD-319):** the seed reaches only `setVelocitiesToTemperature`, and an unset seed — or `-1`, which is *not* a randomize sentinel there — becomes the fixed seed 0, so every unseeded OpenMM run starts from identical velocities; the `LangevinMiddleIntegrator` is never seeded (`setRandomNumberSeed` is not called), so a declared seed does not make an OpenMM run reproducible either. See §8c's config example above for the GROMACS explanation. |

#### `execution.replicas:` (DD-139)

How many **independent simulations** to run from one prepared system. Default `1`.

Replicas share the topology, solvated box and ions, and differ in their initial velocities, generated from a per-replica seed. This is the standard minimum form of independence a single prepared system can express honestly; genuinely different starting *conformations* remain your decision, not a replica counter's.

JCIM's reporting guidelines require **at least three replicas** for a study to be publishable, with the statistical variance discussed. Dock2MD records what you ran and states the requirement here — it does not refuse a single-replica run, because exploratory and method-development runs are legitimate and enforcing a journal's submission policy at the tool level is not Dock2MD's authority.

**Seeds.** With `protocol.seed` set, replica *k* uses `seed + k - 1` — consecutive, so the relationship to your stated seed is obvious to anyone reproducing the work. Without `protocol.seed`, Dock2MD **draws the seeds itself and records them**, rather than handing each replica GROMACS's `-1` randomize sentinel. Independent replicas whose seeds nobody learns defeat the reason replicas were requested; drawn seeds make the set's *initial velocities* reproducible from `run_manifest.json` alone (not the trajectories: the thermostat is reseeded on every run, so re-running a replica with its recorded seed gives a different trajectory from the same initial velocities). Generated seeds are distinct by construction — two replicas sharing a seed would start from identical velocities while being reported as independent samples.

**Output layout.** One replica writes directly into `output.workspace`, exactly as it always has — no `replica_01/` appears, and every existing path and example stays valid. More than one writes `replica_01/`, `replica_02/`, … each with its own `sim/`, `analysis/` and ledger. `run_manifest.json`'s `md_stage` remains the first replica, with an added `replicas` table; `PROVENANCE.md` gains a **Replicas** section listing every seed. Runtime scales linearly with replica count.

#### `protocol.advanced:` (DD-138)

One nested block, six keys. You never need it: each is shown at the value Dock2MD already uses, so setting one to its default changes nothing. They exist so a run can **match a published protocol**.

| Key | Stages | Default | Notes |
|---|---|---|---|
| `tau_t_ps` | NVT/NPT/production | `0.1` | Thermostat coupling constant, ps. Applied to every temperature-coupling group — DD-136 couples `Protein` and `non-Protein` separately and both receive this value. |
| `tau_p_ps` | NPT/production | `2.0` | Barostat coupling constant, ps. Raise it if you select `pcoupl: Parrinello-Rahman` and see volume oscillations. |
| `compressibility_bar` | NPT/production | `4.5e-5` | Isothermal compressibility, bar⁻¹. The default is water's own value at 1 atm / 300 K — right for solvated systems at ambient conditions, wrong elsewhere. |
| `emtol_kj_mol_nm` | EM | `1000.0` | Minimization convergence criterion (max force). `em_nsteps` is only the step ceiling; this is the target. |
| `energy_output_interval_ps` | NVT/NPT/production | *none* | The only key here with no default. Dock2MD has never written `nstenergy`/`nstlog`, so runs inherit GROMACS's defaults (every 1000 steps); setting this fixes the `.edr`/`.log` cadence in ps, which also bounds the resolution of the `thermodynamics` analysis capability. |
| `cutoff_nm` | all | force-field-derived | Non-bonded cutoff — both `rvdw` and `rcoulomb`, never split. No fixed default: GAFF2/CGenFF/CHARMM 1.2, OpenFF 0.9 (DD-136). GAFF2's is deliberately *not* AMBER's own 0.8–1.0 nm convention — a seed-matched pair on VAL-006 measured 1.0 nm destroying a catalytic hydrogen bond that 1.2 nm keeps (DD-136's isolation section), so 1.2 nm is the conservative default and 1.0 nm is one line of YAML away. Override to reproduce a specific published protocol; the resulting cutoff is a scientific choice you then own. `engine: openmm` follows the same default since DD-330 (before it, OpenMM built every system at 1.0 nm and recorded no cutoff); the cutoff in effect and where it came from are in the run's `PROVENANCE.md`. |

Unlike the flat `protocol:` keys, this key set is **closed** — an unrecognized key is rejected rather than ignored, since every member maps to exactly one `.mdp` field and a typo would otherwise look like it worked. Values must be positive numbers. All six are recorded in `PROVENANCE.md`, attributed to you rather than to Dock2MD.

Deliberately *not* exposed here: `vdw_modifier`, `dispersion_correction`, `rvdw_switch_nm` and the water model (a coupled set that stays scientifically consistent only if chosen together, so Dock2MD chooses it per force-field family), and the auto-tuned or expert-only settings (`nstlist`, PME grid, LINCS order, COM removal). Those are **recorded** in `PROVENANCE.md` (DD-137) rather than exposed — readable without being adjustable.

**Coupled checks (the only two non-Type-B outcomes in this section):**
- `timestep_fs` beyond `2.0` requires `constraints: all-bonds` — pairing a longer timestep with `h-bonds`-only constraints is refused (Type A) as internally inconsistent, since `h-bonds`-only constraints don't remove the heavy-atom bond vibrations that make timesteps beyond ~2 fs numerically unstable.
- A timestep beyond `2.0` is also a **different physical model**, and Dock2MD applies no hydrogen mass repartitioning to make one safe: GROMACS is run without `-heavyh` and the OpenMM backend has no hydrogen-mass option, so neither engine lightens the hydrogens (DD-323). The run is accepted with `all-bonds` and completes normally — the 10-20 ps probe recorded in DD-323 saw no detectable effect — but protocol identity keeps a 4 fs run out of v1 evidence (DD-153), so it must not be archived or reported as a v1-equivalent result.
- `pcoupltype` values naming a membrane-simulation pressure-coupling scheme are refused (Type D), as above.

Every other key is preserved exactly as declared — Dock2MD applies no
scientific judgment to `temperature_k`, `tcoupl` (other than the
production/Berendsen disclosure), `pressure_bar`, `pcoupl`, or any
stage-length key.

#### `protocol.version:` — choosing v1 or v2 (DD-157/DD-200)

Dock2MD ships two protocols, differing in how the system is equilibrated
before production. **`v1` is the default**, and if you never touch
`version:` you get it, unchanged.

**v1** runs four stages — EM → NVT → NPT → production — with no position
restraints, so three equilibration stages precede production. It is the
baseline: every shipped template, every validated corpus system and every
published Dock2MD result to date used it. Keep v1 when you want
reproducibility, or when you are comparing against earlier Dock2MD work.

**v2** runs six stages — EM → solvent relaxation (at `min(100 K, target_T)`) →
thermalization (linear `100 K → target_T` annealing with `continuation = yes`,
`gen-vel = no`) → density relaxation → restraint release → production — so
five equilibration stages precede production. The solute is held by position
restraints that are stepped down a softened ladder (`1000 → 400 → 100 →
0 kJ/mol/nm²`, updated from `4000 → 2000 → 1000 → 0` in DD-511) before the
system runs free, so the solvent and box equilibrate around a solute that is
not yet free to drift, and stage 4 (`restraint_release_w3`) gates pose
persistence on a receptor-aligned, PBC-unwrapped ligand heavy-atom RMSD. Choose
it when you specifically want a validated restrained-equilibration pathway.

Those six are the *scientific* stages. GROMACS actually executes **eight**
`grompp`/`mdrun` invocations, because the restraint release is three
separate windows (`restraint_release_w1`/`w2`/`w3`), each its own `.tpr`
at the next force constant down the ladder. That is why the progress
output and the `sim/` directory show eight stages rather than six, and why
`restraint_release_window_ps` below sets the length of *each* window
rather than of the release as a whole.

**v2 is Stable (opt-in); v1 remains frozen and the default.** Historically,
an initial pre-refinement comparison (DD-151, evaluated 2026-10-07 against
pre-specified DD-348 thresholds, `EV-BENCH-247`) mixed runs with and without
`refcoord-scaling = com`, and a 22-run pre-refinement baseline (`VAL-013`,
`VAL-004`, `VAL-003`, `VAL-006`) surfaced three engineering flaws: `11/16`
false-positive `w3` RMSD gate flags (`V2_VAL003`: `1/3`, `V2_VAL004`: `5/5`,
`V2_VAL006`: `1/3`, `V2_VAL013`: `4/5`) from unaligned/wrapped frames, double
`gen-vel = yes` at `300 K` bypassing gradual warming, and an overly stiff
`4000 → 2000 → 1000 → 0` ladder. After resolving all three in DD-511 (PR #9,
`57677a32`), a 12-run Colab GPU validation across `VAL-013`, `VAL-004`,
`VAL-003`, and homodimer `VAL-006` (`EV-BENCH-321`) achieved `12/12` `rc = 0`
with `0/12` false `w3` flags, `12/12` verified `100 → 300 K` annealing ramps,
`2/4` DD-348 primary `supports` (`VAL-004` with 7× lower cross-replica spread,
`0.1197 ± 0.0157` vs `0.2095 ± 0.1082 nm`; `VAL-003` with 3.4× lower spread,
`0.1298 ± 0.0099` vs `0.1335 ± 0.0334 nm`), `0/4` `worse` (clearing `VAL-013`),
and `2/4` mechanistic `clearly_improves` (`VAL-013` and `VAL-004`).

v1 remains the frozen default and the protocol the v0.5.0 corpus claims rest on.
Restrained NPT stages enforce `refcoord-scaling = com` so the restraint reference
scales with the barostat instead of running away. Treat choosing `version: v2`
as an explicit, validated opt-in equilibration option that you report in your
methods.

**Requirements.** v2 needs `engine: gromacs` and a complex
(docked or co-crystallized) system. Apo runs are refused at config load,
not silently downgraded, so `md_apo.yaml` does not carry a `v2:` block.

**How selection works.** `protocol.version` is the **only** thing that
chooses a protocol. The `v2:` block is data, never a switch: its presence
does not activate v2, and under `version: v1` it is never read. That is
deliberate — it lets you prepare and review a v2 configuration while
still running v1.

```yaml
protocol:
  version: v1        # v1 (default) | v2

  v2:                # only read when version: v2
    opening_force_constant_kj_mol_nm2: 1000.0
    restraint_release_ks: [400.0, 100.0, 0.0]
    ...
```

`md_standard.yaml` and `md_charmm.yaml` ship this block live, at exactly
the defaults the code applies when a key is absent. So switching
`version: v1` → `v2` without editing anything else runs the standard v2
protocol, and `version: v2` with no `v2:` block at all behaves
identically. Nothing about v2 is force-field specific — it applies to
CHARMM36/CGenFF exactly as to GAFF2.

The trade-off to be aware of: because the block is inert under v1,
editing v2 values while `version` is still `v1` has no effect and raises
no error. The selector sits directly above the block for that reason.
Typos and scientifically invalid values inside the block *are* still hard
errors regardless of the selected version — an unknown key, or a release
ladder that is not monotonically decreasing, is rejected at config load.

**v2 keys.** All eight are optional; each default is what
`ExecutionPolicy.build_plan_v2` applies when the key is absent. v2 also
reads the flat `protocol:` keys above (`em_nsteps`, `timestep_fs`,
`constraints`, `temperature_k`, `tcoupl`, `pressure_bar`, `pcoupl`,
`pcoupltype`, `production_length_ns`, `trajectory_interval_ps`, `seed`)
and the whole `protocol.advanced:` block, so you configure those once and
they apply to either protocol. Only the eight below are v2-specific.

| Key | Default | Notes |
|---|---|---|
| `opening_force_constant_kj_mol_nm2` | `1000.0` | Restraint strength held through the first restrained stages (`DD-511` softened default replacing the earlier `4000.0` kJ/mol/nm² opening constant). |
| `restraint_release_ks` | `[400.0, 100.0, 0.0]` | The three release windows (`DD-511` softened ladder replacing `[2000.0, 1000.0, 0.0]`). Must be monotonically decreasing — an increasing ladder is refused. The final `0.0` is the free window. |
| `rmsd_tolerance_nm` | `[0.2, 0.3]` | `[min, max]` stage-progression gate. |
| `stage_sequence` | `6stage_canonical` | **Only `6stage_canonical` is currently executed.** `5stage_fallback` is accepted by the schema but not yet honoured by the planner (DN-012) — selecting it silently runs the six-stage sequence, so do not rely on it. |
| `solvent_relax_length_ps` | `250.0` | Stage 1 length. |
| `thermalize_length_ps` | `250.0` | Stage 2 length. |
| `density_relax_length_ps` | `500.0` | Stage 3 length — the restrained NPT stage. |
| `restraint_release_window_ps` | `200.0` | Length of **each** of the three release windows, not their total. |

Like `protocol.advanced:`, this key set is **closed**: an unrecognized key
is rejected rather than ignored.

### `solvation:` key reference (DD-071)

Entirely optional — omitting the whole section, or any individual key
inside it, reproduces exactly the same behavior Dock2MD has always had
(the defaults below are its real, previously-hardcoded values, now
exposed rather than changed). Validated by `solvation.
resolve_solvation_config` before any real GROMACS subprocess runs.

| Key | Default | Notes |
|---|---|---|
| `box.type` | `cubic` | One of `cubic`, `dodecahedron`, `octahedron`, `triclinic` — real GROMACS `editconf -bt` box shapes, refused otherwise. |
| `box.distance_nm` | `1.2` | Solute-to-box-edge margin. Must be positive. |
| `ions.concentration_m` | `0.0` | Target bulk ionic strength, added ON TOP OF charge neutralization via `gmx genion -conc` (never a Dock2MD reimplementation of that logic) — `0.0` reproduces today's neutralize-only behavior exactly. Must be non-negative. |
| `ions.positive` / `ions.negative` | `NA` / `CL` | The real `gmx genion -pname`/`-nname` ion names. Case-normalized to uppercase. Must be different from each other. Beyond that, Dock2MD does not pre-validate against a guessed ion whitelist — an unsupported ion name surfaces as a real, structured `gmx genion` error rather than a Dock2MD-invented one (authority-faithful orchestration, DD-063A). |

**Not exposed, on purpose: the water model.** All three real
`ParameterizationBackend` conformers' own output implicitly assumes
TIP3P — ACPYPE's `_GMX.itp`/`.gro`, CGenFF's own `.str` header, and
OpenFF's own `openff-2.2.0.offxml` (which bundles explicit TIP3P water
parameters as part of its own SMIRNOFF definition, confirmed by direct
inspection) all assume it (see `force_field_policy.py`). The water model is therefore a
real chemistry coupling to the ligand's own parameterization ecosystem,
not an independent scientific choice — exposing it as a free-form
override would let a YAML silently declare a receptor/ligand
water-model mismatch Dock2MD cannot detect at `grompp` time. Not a
current limitation waiting on an obvious fix; a deliberate scope
decision, investigated before this checkpoint began.

**Also not exposed yet:** mixed/multi-salt strategies, non-neutralizing
ion strategies, triclinic geometry tuning beyond the box-type/distance
choices above, and any other `genion`/`solvate` flag beyond what the
table above names. Kept out deliberately to keep this checkpoint
cohesive — real GROMACS capabilities, not invented ones, but not yet
wired through.

The **effective, resolved** solvation configuration actually used
(user-declared or Dock2MD's documented default alike, real measured ion
counts included) is always recorded in `run_manifest.json`'s
`md_stage.solvation` field and rendered in `PROVENANCE.md` — never
ambiguous about which value a given run actually used.

### CLI flags (all optional, override the YAML — CLI > YAML > defaults)

- `--workspace DIR`: overrides `output.workspace`.
- `--resume`: see "Resume" below. Same key also settable via
  `execution: {resume: true}` in the YAML.
- `--gmx-bin PATH`: overrides `execution.gmx_bin`.
- `--threads N`: overrides `execution.nt` — passed directly as GROMACS
  `mdrun`'s own `-nt` thread count. **This is your own machine's
  preference, never a Dock2MD default** — omit it entirely to let
  `mdrun` choose its own thread count. (If you've found a specific
  thread count works best on your own hardware, as this project's own
  developer has on theirs, pass it explicitly every time — Dock2MD
  will never guess it for you.) `--nt N` is a deprecated alias for the
  exact same value, kept only for backward compatibility — passing
  both `--threads` and `--nt` together is rejected as ambiguous.
  On a machine that is also running other work, letting `mdrun` use every
  core can be much slower than a smaller fixed count. Measured on the
  worked example (EV-BENCH-293): about 21 minutes with 8 threads, and
  about 2 hours when `mdrun` took all 14 cores of a busy 14-core host.
  If the machine is shared, pass a count that leaves cores free.

### Execution preferences: `--device` (DD-085)

`--device auto|cpu|gpu` (default `auto`) is a real execution
preference — CPU/GPU selection — **CLI-only, always**. It has no YAML
key, in the workflow config or anywhere else, and never will: which
device a run should use depends on the machine you're running on, not
the scientific protocol, so it stays out of the workflow YAML on
principle, the same way `--nt`/`--threads` are CLI-only in practice
today.

- `--device auto` (the default) passes **no** device flags to `gmx
  mdrun` at all. This is deliberate, not an omission: GROMACS's own
  `mdrun` already defaults every device-selection flag (`-nb`, `-pme`,
  `-pmefft`, `-bonded`, `-update`) to `auto`, and already picks GPU
  when one is available and the build supports it, with zero flags
  supplied. Dock2MD does not reimplement detection GROMACS already
  performs.
- `--device cpu` forces every GPU-eligible calculation type onto the
  CPU explicitly (`-nb cpu -pme cpu -bonded cpu -update cpu`).
- `--device gpu` requires a GPU-capable GROMACS build. Before invoking
  any `gmx mdrun` subprocess, Dock2MD checks the real, installed
  build's own `gmx --version` output (its `GPU support:` line) — if
  the build cannot support GPU execution, the run refuses cleanly with
  a Dock2MD error explaining why, rather than handing a GPU-only flag
  combination to a CPU-only build and surfacing a raw GROMACS failure.

**Dock2MD does not manage CUDA/GPU driver installation.** Installing
and configuring a GPU-enabled GROMACS build (CUDA/OpenCL/SYCL) remains
entirely your own responsibility — Dock2MD only expresses the
preference you asked for and reports, before the MD stage starts,
what it actually found:

```
Execution Environment
----------------------
Engine: GROMACS
GPU-capable build: No
Device preference: auto
Resolved execution: runtime-selected by GROMACS
Threads: 8
```

This is informational only and never gates execution beyond the
`--device gpu`-on-a-CPU-only-build refusal above. Note that for
`--device auto`, "Resolved execution" deliberately never claims "GPU"
or "CPU" outright — Dock2MD passes no flags in that mode, so it
genuinely does not know which device GROMACS chose at runtime without
scraping its log output, which this project has already established
(DD-069's own progress-reporting discipline) it will not do for
information it doesn't actually have.

For `engine: openmm`, `--device` selects the OpenMM platform instead,
and it is resolved before any system preparation, so a refusal costs
seconds rather than a prepared system (DD-261). Unlike GROMACS `auto`,
the resolved platform is known and printed (`Platform: CUDA (from
--device)`), together with the registered platforms and any GPU
platform that failed its probe; `run_manifest.json` records the same
under `md_stage.execution`. See the OpenMM section above for the full
rules.

### Resume

`--resume` reads the real, per-compound MD ledger (`md.ledger.csv`,
written incrementally as each stage completes) inside the same
`output.workspace`, and skips any of the four MD stages
(em/nvt/npt/production) already recorded as `completed` there —
continuing from the real coordinate/checkpoint files that stage
actually produced, never from a guessed file path. Refuses outright
(with a clear, structured error) if the current invocation's receptor/
ligand/force-field/protocol paths and settings don't match the interrupted run's own
recorded provenance (`md.ledger.run_provenance.json`) — never a silent
"best effort" resume across a changed config. File contents are not compared:
re-uploading a different file under the same name is not detected, although
SHA-256 digests are recorded in the provenance. If no prior output
exists yet, `--resume` behaves exactly like a fresh run.

Parameterization and system preparation are NOT resumed (they are
fast, deterministic, and simply re-run) — only the four expensive
GROMACS stages are ledger-resumable.

A stage is recorded `completed` only if the files it should leave (`.gro`,
`.log`, `.edr`, the `.cpt` checkpoint for every stage but minimization, and the
compressed trajectory when the stage's `.mdp` asks for one) exist and are not
empty; otherwise it is recorded `failed`, where it used to be `completed` with
a path to a file that was not there (DD-391, found by the 0142946
qualification). A `--resume` that still has stages to run refuses, before
running any command, if the files the next stage starts from are gone.

A run that is **not** a resume (`resume: false`, the default every template
ships) refuses to start in a workspace whose ledger already records a
completed stage, where it used to delete that ledger and start over without a
word (DD-392): continue the run with `--resume`, use a new `output.workspace`,
or, to start over on purpose, delete `md.ledger.csv` and
`md.ledger.run_provenance.json` in that workspace first. The same applies to
`md batch` run again on a root whose items finished (use `md batch --resume`,
or a new `--workspace-root`). A ledger with no completed stage (a first
attempt that failed at the start) is still replaced.

The run manifest and `PROVENANCE.md` also record a SHA-256 for each input file
the run was given (the complex, the reference ligand, the receptor and CGenFF
files, where they apply), not only for the receptor Dock2MD derives from the
complex (DD-393).

**A stage whose `dock2md md run` was itself interrupted mid-run (walltime
limit that kills the job, reboot, `Ctrl-C`, `kill` of the whole process
group) — including a long `production` run stopped partway to its target
length — resumes from its own last GROMACS checkpoint, not from its own
beginning (DD-076).** `mdrun` writes a
`.cpt` checkpoint periodically (GROMACS's own default, every 15
minutes) throughout every stage; `--resume` detects an interrupted
stage from the ledger's own `"running"` row (written before that
stage's `mdrun` starts, distinct from the terminal `"completed"`/
`"failed"` rows) and automatically attempts a real `gmx mdrun -cpi`
continuation against that stage's existing `.tpr`/`.cpt` pair —
appending to the same `.log`/`.xtc`/`.edr` in place (GROMACS's own
default append behavior; `-noappend` is never passed), so the resumed
stage is one continuous trajectory, not several files to stitch
together by hand. A run killed at 150 ns of a 200 ns `production`
target continues from ~150 ns, not 0 ns.

When only `mdrun` is killed by a signal and `dock2md` stays alive to see it
(an out-of-memory kill is `SIGKILL`), the ledger records the stage as `failed`
with a signal exit code (-9 for `SIGKILL`), and `--resume` treats it like an interrupted
stage: it continues from the stage's own checkpoint with `mdrun -cpi` (DD-396,
found as F-G4 by the 0142946 qualification, which saw it restart from step 0
and ignore a valid checkpoint). An exit code `mdrun` reports itself is still a
failure and restarts the stage: that includes the graceful stop `mdrun` makes
after a `SIGTERM` or `SIGINT`, which exits 1 and cannot be told from an error.
If there is no checkpoint, or `-cpi` fails, the stage restarts from its
beginning as before, and the old files are kept by GROMACS as `#name.N#`
backups.

If a checkpoint turns out unusable (rare — e.g. a torn write from a
kill mid-checkpoint-flush), `--resume` falls back automatically to a
full stage restart from the prior stage's final state — the same
behavior every stage has always had — rather than failing outright.
`run_manifest.json`'s `md_stage.continued_stages` records which stages,
if any, actually continued via `-cpi` versus ran fresh — real
provenance for whether a trajectory is one continuous run or was
restarted partway through. To force a full restart of an interrupted
stage on purpose instead of continuing it, delete that stage's `.cpt`
file from the workspace before resuming.

See `docs/DESIGN_DECISIONS.md` DD-076 for the full design record.

### Output layout

```
run_output/
    param/                  # ligand parameterization output
    prep/                   # merged/solvated/neutralized system
    sim/                    # em/nvt/npt/production .mdp/.tpr/.log/.gro/.cpt/.xtc
    md.ledger.csv           # per-stage completion ledger (resume source of truth)
    md.ledger.run_provenance.json
    analysis/
        rmsd.csv, rmsf.csv, radius_of_gyration.csv, sasa.csv
        frame_interactions.csv, retention.csv
        water_site.csv       # opt-in only (`water_site` capability, GROMACS only, DD-224/DD-346)
        water_trajectory/    # opt-in only: solvent-retaining `water_whole.gro`/`.xtc`
        figures/             # DD-313: one PNG per analysis CSV present (rmsd, ligand_rmsd,
                             # radius_of_gyration, sasa, rmsf, pca, dssp, interactions)
        report.md            # human-readable summary of everything above, with a Figures list
    run_manifest.json        # DD-067's MDStageDetail, same RunManifest shape docking uses
    PROVENANCE.md            # DD-098: human-readable, methods-section-ready run summary
    CITATION.txt             # DD-098: software + version + homepage list (GROMACS/OpenMM + dependencies)
```

**`PROVENANCE.md`/`CITATION.txt`** are the same two artifacts `run`'s
own master-workflow path already writes for docking (§9's
`PROVENANCE.md` reference), generalized to also cover `md run` (DD-098)
-- nothing here is a new capture step: every value shown is read
straight from `run_manifest.json`'s own `md_stage`/`provenance` fields
(force field, GROMACS/OpenMM version, ligand parameterization backend,
solvation, and each stage's declared vs. Dock2MD-derived settings,
including thermostat/barostat/timestep/temperature/pressure/duration).
`PROVENANCE.md` ends with an auto-generated "Methods summary"
paragraph -- a manuscript methods-section draft built entirely from
those same already-captured values, explicitly meant to be edited, not
used verbatim. Best-effort: a failure writing either file never turns
an otherwise-successful MD run into a failure (`run_manifest.json`
itself is unaffected either way).

### What you'll see while it runs

Real stage transitions and real elapsed wall time only — never a
fabricated progress percentage (GROMACS's own `mdrun` output is the
only real source of intra-stage progress, and this project deliberately
does not scrape it):

```
[1/6] Loading docked ligand pose... done (0.0s)
[2/6] Ligand parameterization (GAFF2)... done (2.5s)
[3/6] System preparation (topology merge, solvation, neutralization)... done (0.9s)
[4/6] Molecular dynamics (em/nvt/npt/production)... done (114.1s)
[5/6] Trajectory analysis... done (7.0s)
[6/6] Writing run manifest... done (0.0s)
```

A few informational lines from GROMACS/ACPYPE/MDAnalysis themselves
(e.g. a `netCDF4 is not available` notice, real PDB-attribute-guessing
warnings) may also appear — these are real, third-party library
output, not errors; PLIP's own much noisier per-frame logging is
suppressed by default so it doesn't drown out the stage lines above.

### Heteroatoms stripped from the receptor, and how to refuse instead (DD-475)

With a complex-only input (`input: complex:`, no separate receptor), `md run` and `md prepare`
derive the receptor from the complex and remove every non-water `HETATM` residue from it except
the ligand, the metal ions Dock2MD keeps (DD-111) and residues bonded into the protein chain
(DD-433). A named cofactor (`HEM`, `NAD`, `FAD`, `ATP` and the like) is logged at WARNING, any
other residue (`NAP`, a sugar, a buffer, glycerol) at INFO, and crystal waters in one line (DD-210).
The prepared system then does not represent the holo form of a cofactor-dependent protein, and the
run completes.

To stop instead, set one key in the MD workflow YAML:

```yaml
heteroatoms:
  policy: refuse     # default: strip
```

With `refuse`, the run stops at the start, before any ligand is loaded or parameterized, with an `UnsupportedHeteroatomError`
that lists each residue it would have stripped, labelled as a named cofactor or as other. The
rule is deliberately plain. It does not try to tell a cofactor from an additive by name, because
the list of cofactor names is short (13) and contains no `NAP`, `COA`, `NAG` or `SIN`: it refuses
on **any** non-water heteroatom residue that would be stripped, so a deposit that still carries
glycerol, sulfate or a sugar is refused too. Monatomic ions (a halide counter-ion, which is
re-added by neutralisation) and metal ions are not counted. A complex prepared for MD, holding
only the ligand, passes. To proceed anyway, remove the residues from the file or leave the key at
its default.

The key has no effect when a separate receptor file is supplied (Dock2MD strips nothing from it),
in apo mode, or on the CHARMM-GUI route. It is recorded in the resume fingerprint: resuming a
run with the other value is refused, and a run recorded before the key existed resumes as before.

### Severe ligand–protein steric clashes before parameterization (DD-498)

Before ligand hydrogen addition and parameterization, `md run` and `md prepare` check every
ligand–protein heavy-atom pair against `0.75 × (r_vdW_lig + r_vdW_prot)` (`STERIC_CLASH_VDW_RATIO = 0.75`,
calibrated over 652 evaluations). A non-covalent ligand severely embedded into the receptor stops
immediately with `StericClashError` (`DOCK2MD_OUTCOME: typed_error StericClashError`) rather than
entering ACPYPE/OpenFF/GROMACS and failing later during energy minimisation or running from a
distorted pose.

To acknowledge and proceed anyway, set one key in the MD workflow YAML:

```yaml
steric_clash:
  policy: acknowledge     # default: refuse
```

With `acknowledge`, the run logs a warning naming the worst clash and proceeds; under `md run`,
the acknowledged clashes and policy are recorded in `run_manifest.json` under
`md_stage.structure_triage` (`steric_clash_policy`, `steric_clashes_acknowledged`). `DD-432`
covalent-attachment refusals still fire first in complex mode and cannot be bypassed via
`steric_clash.policy`.

### Residues the force field cannot build (DD-471)

With `engine: gromacs`, `md run` and `md prepare` compare the residue names of the receptor
with the force field they are about to give to `gmx pdb2gmx`, and refuse before it runs if a
name has no building block there. The refusal is an `UnsupportedResidueError` (a
`PreparationError`; the `DOCK2MD_OUTCOME: typed_error` line carries the class name) and
lists each name with its kind, the number of residues and the first one, for example
`DT (nucleic acid, 13 residue(s), first E:1001)` or `SF4 (no entry, 1 residue(s), first A:107)`.

What is refused follows what `pdb2gmx` itself consults, read from the force field directory in
use: the residue names in its `*.rtp` and `*.r2b` files, and GROMACS's `residuetypes.dat`. Names
are read in columns 18 to 21 as `pdb2gmx` reads them (`CASN`, `POPC`), and a trailing `+` or `-`
is dropped for a second try, as `pdb2gmx` does for `K+`. A name typed `Water` or `Ion` in
`residuetypes.dat` (`HOH`, `NA`) is left to `pdb2gmx`. A name typed `Protein` is accepted when the
force field defines it, or when it is plain `HIS`, which `pdb2gmx` protonates itself. A
protein name the force field does not define is refused as a *variant name* (DD-474): `HSD`,
`HSE`, `HSP`, `LYSH`, `CYSH`, `NH2` or `DAB` on `amber14sb`, `HID`, `HIE` or `LYN` on the CHARMM36
port. Rename it to the force field's own name (`HID` for `HSD` on `amber14sb`), or to the plain
parent (`HIS`, `LYS`, `CYS`); Dock2MD does not guess a protonation state. The check never refuses
a name `pdb2gmx` would build (0 of 232 real `pdb2gmx` cases on `amber14sb` and CHARMM36), and it
does not catch every name `pdb2gmx` rejects (for example the water names `TIP` and `T3P`). A name
is refused when it is in none of those places
(iron-sulfur clusters such as `SF4`, lipids, sugars such as `NAG`, glycerol, modified residues
written as `HETATM` such as selenomethionine `MSE` or the phosphoresidues `TPO`, `SEP`, `PTR`),
or when `residuetypes.dat` types it as DNA or RNA and the force field has no building block for
it (`amber14sb` ships `aminoacids.rtp` only, so DNA is refused). This is the MD scope of
[`MD_OVERVIEW.md`](MD_OVERVIEW.md): a soluble protein with one small-molecule ligand, or none.

Dock2MD does not drop these residues for you. If the study does not depend on them, remove them
from the receptor file and run again; a modified residue can be converted to its parent residue
only as a deliberate choice of yours.

What the check does not do. It reads residue names only: a known residue with missing atoms (an
Asp without its side chain, as in 2RH1) still reaches `pdb2gmx` and is refused there with
GROMACS's own text. If GROMACS or the force field directory cannot be found, or
`residuetypes.dat` is missing, the check is skipped and `pdb2gmx` decides as before. It does not
run for `engine: openmm`. It is meant to change no accepted input: a receptor that `pdb2gmx`
accepts should pass it, which was checked on 15 receptors that earlier runs had prepared and on
62 constructed cases run through the real `pdb2gmx` (DD-471, "Evidence"), not proved.

### Protein-only (apo) mode (DD-070)

Set `system.mode: apo` to run the same real pipeline with no ligand at
all — for questions the receptor alone answers (intrinsic stability,
flexibility, conformational behavior). No `ligand:` section is allowed
in apo mode (unknown/misplaced-key error if present); `force_field:`
only needs `family` (plus `ff_dir` for CGenFF — no ligand-parameterization
keys apply). `GAFF2`, `CGenFF`, and `OpenFF` (DD-081) receptor force
fields all work identically in apo mode — apo is not an AMBER-only mode, only the
bundled runnable example is (`examples/protein-only-apo/`; CGenFF's own
files aren't freely redistributable, same reason
`examples/protein-ligand-basic/charmm/` is a documented walkthrough
only):

```yaml
system:
  mode: apo
  identifier: my_receptor_apo    # in apo mode, the run identifier lives
                                  # here (there is no ligand.identifier)

receptor: receptor.pdb

force_field:
  family: GAFF2                  # or: family: CGenFF / ff_dir: /path/to/charmm36-*.ff

protocol:                        # same schema as complex mode -- see
  temperature_k: 300.0           # the full "protocol: key reference"
  # ...                          # table above for every key/default

analysis:
  capabilities: [rmsd, rmsf, radius_of_gyration, thermodynamics, pca, covariance, dccm, dssp]
  # apo default (every capability that's scientifically defined without
  # a ligand) -- see the capability matrix below

output:
  workspace: run_output
```

**Capabilities**: apo mode is not a "reduced mode" — it runs every
capability that is scientifically defined without a ligand, and refuses
(a clear, structured error, at config-load time, before any real
GROMACS run) the ones that aren't. See the "Analysis capability
matrix" below (`analysis_engine.py`'s own capability-registry source of
truth, through DD-100 Slice 5).

Requesting `sasa`/`interaction_persistence`/`ligand_com` in apo mode
fails immediately at config load (`MDWorkflowConfigError`), not after a
real, potentially hours-long `mdrun`.

**Stage count**: apo mode skips ligand loading/parameterization, so
progress is reported as `[1/4]` system preparation, `[2/4]` MD,
`[3/4]` trajectory analysis, `[4/4]` manifest, instead of complex
mode's `[1/6]`–`[6/6]`. `--resume` works identically (per-stage,
ledger-driven); a resume attempt across a changed apo/complex mode is
refused, same as any other scientific-field mismatch.

See `examples/protein-only-apo/` for a complete, real, runnable
example (reuses the same verified receptor as
`examples/protein-ligand-basic/`).

### Analysis capability matrix (DD-100)

Source of truth: `analysis_engine.py`'s `DEFAULT_CAPABILITIES`/
`DEFAULT_APO_CAPABILITIES`/`LIGAND_REQUIRED_CAPABILITIES`/
`GROMACS_ONLY_CAPABILITIES`/`_OPT_IN_CAPABILITIES`/`_DEFERRED_CAPABILITIES` --
this table transcribes those sets, not an independent judgment.

**Engine column (DD-124, DD-346):** the trajectory-analysis stage now runs for
BOTH engines -- no PBC-rewrapping subprocess turned out to be needed
for OpenMM (its own `DCDReporter` already wraps by molecule at write
time for a periodic system, confirmed directly against real
trajectories). `thermodynamics`, `sasa`, and `water_site` all orchestrate a real
GROMACS subprocess directly (`gmx energy` against a real `.edr`;
`gmx sasa`/`gmx make_ndx` against the prepared structure; or `gmx make_ndx`/
`gmx trjconv` against the production `.tpr`/`.xtc` to build a solvent-retaining
companion trajectory for `water_site`) with no OpenMM-native equivalent yet --
requesting any of them under `engine: openmm` is refused with a clear,
structured error at config-load time (`GROMACS_ONLY_CAPABILITIES` is shared
between `analysis_engine.py` and `md_workflow_config.py`;
`DEFAULT_OPENMM_CAPABILITIES` excludes the default-on ones), never silently
skipped or attempted.

| Analysis | Apo | Protein–ligand | Engine | Default |
|---|:---:|:---:|:---:|:---:|
| RMSD | Yes | Yes | GROMACS + OpenMM | Yes |
| RMSF | Yes | Yes | GROMACS + OpenMM | Yes |
| Radius of gyration | Yes | Yes | GROMACS + OpenMM | Yes |
| PCA (essential dynamics) | Yes | Yes | GROMACS + OpenMM | Yes |
| Residue covariance | Yes | Yes | GROMACS + OpenMM | Yes |
| DCCM | Yes | Yes | GROMACS + OpenMM | Yes |
| DSSP (secondary structure) | Yes | Yes | GROMACS + OpenMM | Yes |
| Thermodynamics (`gmx energy`) | Yes | Yes | GROMACS only (needs a real `.edr`; OpenMM writes none) -- refused if requested under `engine: openmm` | Yes for `engine: gromacs`; excluded from the default set for `engine: openmm` |
| SASA (`gmx sasa`) | No — refused | Yes | GROMACS only -- refused if requested under `engine: openmm` | Yes for `engine: gromacs`; excluded from the default set for `engine: openmm` |
| Interaction persistence (PLIP) | No — refused | Yes | GROMACS + OpenMM | Yes |
| Interaction occupancy (derived) | No — refused | Yes | GROMACS + OpenMM | Yes (whenever interaction persistence runs) |
| Ligand COM displacement | No — refused | Yes | GROMACS + OpenMM | Yes |
| Ligand RMSD (receptor-aligned) | No — refused | Yes | GROMACS + OpenMM | Yes |
| Hierarchical RMSD clustering | Yes | Yes | GROMACS + OpenMM | **No — opt-in** (`rmsd_cutoff` has no universal default; add `clustering` explicitly) |
| Reference interactions (`reference_interactions`) | No — refused | Yes | GROMACS + OpenMM | **No — opt-in** (requires `interaction_persistence` and `analysis.expected_interactions`, DD-204) |
| Structured water site (`water_site`) | Yes | Yes | GROMACS only (builds solvent-retaining `.gro`/`.xtc` from production `.tpr`/`.xtc`) -- refused at config load under `engine: openmm` (DD-346) | **No — opt-in** (requires `analysis.water_site.reference`; builds a second, solvent-retaining trajectory, DD-224) |
| Ligand dihedral evolution | No | No | — | **Not implemented** — deferred to DD-101 (chemistry-aware ligand analyses; a provenance/atom-correspondence gap, not a scheduling delay) |
| MM/PBSA | — | — | — | **Deferred**, out of DD-100's scope entirely (own future DD) |

"No — refused" means requesting that capability against an apo
trajectory fails immediately and clearly (`AnalysisError`/
`MDWorkflowConfigError`) rather than silently skipping or producing an
undefined result. The same applies to requesting `thermodynamics`/
`sasa`/`water_site` under `engine: openmm`.

#### Structured-water site analysis (`analysis.water_site`, DD-224, DD-346)

A structured water is tracked as a **protein-anchored site**, not as a single
water molecule: bulk solvent exchanges freely, so `water_site` reports
**site occupancy** (whether *any* water oxygen is within `cutoff_nm` of the site
centre) separately from **reference-water retention** (whether the *original*
molecule is still present), alongside `occupant_resid` and exchange counts.

Because the standard prepared trajectory (`analysis/trajectory/whole.{gro,xtc}`)
strips solvent, `water_site` is **opt-in** and builds a separate
solvent-retaining companion trajectory only when requested.

```yaml
analysis:
  capabilities: [rmsd, rmsf, radius_of_gyration, thermodynamics, pca, covariance, dccm, dssp, water_site]
  water_site:
    reference: "resname SOL and resid 900"         # required when `water_site` is enabled
    site_atoms: "protein and resid 102 and name OG"  # optional; see default below
    cutoff_nm: 0.35                                  # optional; default 0.35 nm
```

**`analysis.water_site:` key reference** (closed key set; unknown keys such as
`cutoff:` are refused at config-load time with `MDWorkflowConfigError`):

| Key | Requirement | Type / Default | Behavior and validation |
|---|---|---|---|
| `reference` | **Required** when `water_site` is in `analysis.capabilities` | Non-empty string (MDAnalysis selection); **no default** | Must identify **exactly one** water residue with **exactly one** oxygen atom (`name OW or name O`), e.g. `"resname HOH and resid 900"` or `"resname SOL and resid 900"`. Omitting `reference` when `water_site` is enabled is refused at config-load time (`MDWorkflowConfigError`). Matching 0 or >1 residues (or !=1 oxygen atom) is refused at analysis time (`AnalysisError`). |
| `site_atoms` | Optional | Non-empty string (MDAnalysis selection); default `None` (auto-anchored) | Solute atoms whose center of geometry moves with the protein as the site centre. When omitted, Dock2MD auto-anchors the site in frame 0 to all solute heavy atoms matching `(protein or nucleic) and not name H*` within `0.50 nm` (`DEFAULT_ANCHOR_CUTOFF_NM = 0.50`) of the reference water oxygen. Refused with `AnalysisError` if the selection (or automatic 0.50 nm shell) matches no atoms. |
| `cutoff_nm` | Optional | Positive number (nm); default `0.35` (`DEFAULT_SITE_CUTOFF_NM`) | Distance cutoff from the site centre within which a water oxygen (`name OW or (resname HOH SOL WAT TIP3 and name O)`) counts as occupying the site. Non-numeric or `<= 0` values are refused at config-load time (`MDWorkflowConfigError`). |

**Inert block and engine behavior (DD-346):**

- **Block without capability:** declaring `analysis.water_site:` without
  including `water_site` in `analysis.capabilities` is accepted and inert — no
  solvent-retaining trajectory is built and `WaterSiteAnalyzer` does not run
  (its keys are still type-checked when the YAML is read).
- **Apo and complex modes:** `water_site` works in both `system.mode: apo` and
  `system.mode: complex` whenever the system was simulated with explicit solvent
  (a system without a GROMACS `SOL`/`Water` index group is refused with
  `AnalysisError`).
- **GROMACS only (`engine: openmm` refused):** `water_site` is in
  `GROMACS_ONLY_CAPABILITIES` because `prepare_water_trajectory` builds its
  solvent-retaining trajectory from GROMACS's production `.tpr` and `.xtc` via
  `gmx make_ndx` and `gmx trjconv` (`-pbc cluster` on the solute, then
  `-pbc mol -ur compact -center` outputting solute + water). Requesting
  `water_site` with `engine: openmm` is refused at config-load time with
  `MDWorkflowConfigError` (and guarded independently in `AnalysisEngine.run`
  with `AnalysisError`). If an OpenMM config enables `water_site` without
  `analysis.water_site.reference`, the missing-reference refusal fires first.

**Outputs written when `water_site` is enabled:**

- `<workspace>/analysis/water_trajectory/water_whole.gro` and
  `<workspace>/analysis/water_trajectory/water_whole.xtc` — PBC-corrected
  companion trajectory retaining solute + water (the standard
  `analysis/trajectory/whole.{gro,xtc}` stays solvent-stripped).
- `<workspace>/analysis/water_site.csv` — one row per frame with columns:
  `time_ps`, `site_occupied` (`0`/`1`), `occupant_resid` (residue ID of the
  nearest occupying water, empty when unoccupied), `occupant_distance_nm`,
  `reference_present` (`0`/`1`), and `reference_distance_nm`.
- `<workspace>/analysis/report.md` — observational summary line under
  `## Summary` and a `## Structured Water Site (DD-224)` section reporting site
  occupancy, reference-water retention, distinct occupants, exchange events, and
  nearest/reference distance statistics.

## 8c2. `md batch` — several MD runs from one file (DD-085)

`md run` describes and runs **one** simulation. `md batch` decides **which**
simulations to run, in what order, and what to do when one fails.

```bash
dock2md md batch md_batch.yaml
```

The batch file never carries simulation science — no force field, no
temperature, no timestep. That all stays in the MD setup file(s) it points
at. The file only decides *which* simulations run.

**Exactly one** of four modes must have `enabled: true`:

| Mode | Use when | Derives items from |
|---|---|---|
| `multiple_ligands` | the same system, several ligands | one shared `md_setup:` + a `ligands:` list |
| `parameter_sweep` | the same inputs, varied settings | one shared `md_setup:` + a `runs:` list |
| `custom_per_run_settings` | per-run inputs *and* settings | one shared `md_setup:` + a `runs:` list |
| `multiple_simulations` | fully independent, already-complete setup files | a `simulations:` list of whole MD setup files |

Start from the shipped `src/dock2md/templates/md_batch.yaml`, which is a
commented working example of all four.

**Top-level keys:** `on_failure` (`stop` — the safe default — or
`continue`), `resume` (re-running the file skips finished simulations),
`workspace_root` (default: `batch_output/` beside the file), and
`combined_results` (writes a `combined/` publication-style comparison plus
`tiff`/`svg` figures).

Each item runs into its own isolated `item_NN/` workspace, and completion is
recorded in that item's `run_manifest.json`. Execution is **strictly
sequential** — there is no parallelism; use the execution/dispatch layer
(`docs/EXECUTION.md`) to run independent *targets* concurrently instead.

| Flag | Description |
|---|---|
| `config` | Batch specification YAML (see `templates/md_batch.yaml`). |
| `--workspace-root` | Override the batch output root. Default: `<md_batch.yaml dir>/batch_output`. |
| `--resume` | Resume: skip completed items and continue interrupted ones. |
| `--on-failure {stop,continue}` | Override the file's `on_failure` policy. |
| `--device {auto,cpu,gpu}` | Execution device preference, passed to each run. |

---

## 8d. `validate-docking` — redocking protocol validation (DD-097, DD-113)

```
# Mode 1 -- automatic (minimum input)
dock2md validate-docking --complex COMPLEX

# Mode 2 -- semi-automatic
dock2md validate-docking --complex COMPLEX --reference-ligand REFERENCE

# Mode 3 -- expert (original DD-097 interface)
dock2md validate-docking --receptor RECEPTOR --crystal-ligand CRYSTAL --dock-ligand DOCK

# any mode, plus:
                          [--engine ENGINE]
                          [--exhaustiveness N] [--num-modes N] [--seed N] [--cpu N]
                          [--default-altloc CODE]
                          [-o OUTPUT] [--keep-pose-complexes] [--figure]
                          [--overwrite] [--quiet]
```

Before trusting a docking protocol against a real target, the standard
sanity check is to dock the crystallographic ligand back into its own
binding site and see how close the poses land to where it actually
sits. `validate-docking` runs that whole check in one command: it
computes an autobox from the crystal ligand's own coordinates (the same
algorithm `--autobox-ligand` uses elsewhere), docks it into the
receptor with a real docking engine, reconstructs every returned pose,
and reports heavy-atom RMSD against the crystal pose for each one.

**Three input modes, minimum to maximum.** In practice almost everyone
starts from a single downloaded crystal complex, not a pre-split
receptor/ligand pair -- DD-113 automates the extraction steps that
workflow otherwise requires by hand:

1. **Automatic** (`--complex` only). The bound ligand is auto-detected,
   the receptor is extracted from the complex (ligand and waters
   stripped, DD-111-supported metal ions kept), and the ligand's
   chemistry (bond orders/aromaticity/formal charges) is INFERRED
   AUTOMATICALLY FROM THE EXTRACTED CRYSTAL LIGAND, using the standard
   ligand-preparation pipeline's geometry-based perception (Open Babel)
   -- no second chemistry file needed at all. This is the recommended
   default for a first pass.

   | You provide | Receptor | Ligand chemistry | Crystal coordinates |
   |---|---|---|---|
   | `--complex` only | Auto-extracted | Auto-inferred (geometry) | From the complex |
   | `--complex` + `--reference-ligand` | Auto-extracted | From `--reference-ligand` | From the complex |
   | `--receptor` + `--crystal-ligand` + `--dock-ligand` | You supply it | You supply it | You supply it |

   (An explicit `--receptor`, given alongside `--complex` in either of
   the first two rows, always overrides auto-extraction -- see below.)
2. **Semi-automatic** (`--complex` + `--reference-ligand`). Same
   automatic receptor extraction, but ligand chemistry now comes from
   `--reference-ligand` -- a bond-order/formal-charge template matched
   onto the complex's own coordinates (`AssignBondOrdersFromTemplate`),
   the original DD-106 mechanism. Use this whenever precise
   protonation state, stereochemistry, or tautomer selection matters
   more than convenience -- geometry perception is reliable for a real,
   well-resolved pose, but it cannot see the electronic/chemical
   context a curated reference file (e.g. an RCSB Chemical Component
   Dictionary "ideal" SDF) already encodes explicitly.
3. **Expert** (`--receptor` + `--crystal-ligand` + `--dock-ligand`, no
   `--complex` at all). The original DD-097 interface, completely
   unchanged: each ligand is an already chemically-complete,
   single-molecule file, and `--crystal-ligand`/`--dock-ligand` don't
   have to be the same compound (a real cross-docking check). This mode
   requires `--receptor` explicitly -- there's no complex to derive one
   from.

An explicit `--receptor`, given in ANY mode, always wins over automatic
extraction -- pass it alongside `--complex` to keep automatic ligand
handling while supplying your own already-prepared receptor.

**How favourable this check is.** With `--complex`, the molecule that is
docked is the crystal ligand's own extracted file
(`redocking_validation.py`, `config.dock_ligand = config.crystal_ligand`),
so the engine starts from the deposited bond lengths, angles and ring
conformation, and the box is centred on and sized to the crystal ligand.
Both favour a pass. A pass shows that the protocol can reproduce a known
pose under the most favourable conditions; it does not estimate a
success rate for a new ligand. The verdict is judged on the top-scored
pose, and the default run is unseeded (`--seed` unset), so record the
seed and exhaustiveness you used, and note that a result close to the
2.0 Å threshold can change with the seed. Rebuilding the ligand from
its SMILES and displacing it, or a larger box, are not options of this
command.

**Why geometry-based chemistry perception is trustworthy for a real
crystal pose -- and the bounds of that claim.** A bare PDB `HETATM`
ligand carries no bond orders at all -- RDKit's own PDB reader would
flatten every aromatic/double bond to a single bond. Automatic mode
instead perceives them from the real 3D geometry (Open Babel, the same
mechanism DD-102's `--engine generic` PDB-pose input already relies
on), then re-parses the result through the normal ligand-preparation
pipeline. This was verified directly, not assumed: extracting `ETS`
from a real 1CIL complex and `JZ4` from a real 3HTB complex, geometry
perception recovered the EXACT canonical SMILES (including `ETS`'s two
stereocenters) each entry's own RCSB CCD "ideal" reference SDF encodes.

**That validation covers two representative, drug-like, fully-organic
ligands from two independent PDB structures -- it is evidence the
mechanism works for the common case, not a universal guarantee.**
Automatic chemistry perception may still fail or silently produce
subtly wrong chemistry for uncommon cases geometry alone cannot
resolve: organometallic ligands, covalent inhibitors (a bond to the
protein itself, not just the free ligand), highly symmetric or
otherwise ambiguous ring systems, a poor-resolution structure, or an
ambiguous protonation/tautomer state. In every one of those cases,
`--reference-ligand` (mode 2) remains available and is the recommended
path whenever that level of assurance matters more than not needing a
second input file.

**Automatic receptor extraction and metal ions.** When `--receptor` is
omitted, the complex's own protein atoms (with the detected ligand and
crystallographic waters/non-metal cofactors stripped) become the
receptor -- the SAME `derive_protein_only_receptor`/DD-111 logic `md
run`'s complex mode already uses. Real, force-field-supported metal
ions (`ZN`/`MG`/`MN`/`CA`/`FE`/etc.) are KEPT, not stripped, even
though this receptor is headed for a docking engine rather than MD:
confirmed directly that `mk_prepare_receptor.py`/Meeko already assigns
a preserved ion a real AutoDock atom type (e.g. `Zn`, formal charge
+2.000) rather than erroring or silently dropping it, so omitting a
structurally/electrostatically load-bearing ion would be LESS
physically realistic than keeping it. Vina/AutoDock's own real,
documented limitation is the absence of a dedicated metal-chelation
SCORING bonus term -- not an inability to place the atom in the
receptor at all. Preserved/unsupported ions are reported via INFO/
WARNING log lines exactly as `md run` already reports them.

This isn't just atom-type bookkeeping -- confirmed with a direct,
controlled A/B docking run (real 1CIL, identical ligand/box/seed/
exhaustiveness, the ONLY difference being the Zn2+ HETATM's presence in
the receptor PDBQT): -7.130 kcal/mol top-scored affinity with Zn2+
present vs. -7.297 without it, and the returned pose's own coordinates
differed too. Under these controlled conditions, retaining Zn2+ altered
both the reported affinity and the resulting pose relative to an
otherwise identical receptor lacking the ion, indicating that the
docking engine incorporates the preserved metal into the search/
scoring process, not merely occupying space inertly in the receptor
file.

**`--default-altloc` (DD-114, auto-defaulted since DD-121).** A real
crystal structure often carries alternate-location ('altLoc')
conformers on some residues -- 3HTB (T4 lysozyme L99A, one of the most
common docking benchmarks) has ten, all at tied 50/50 occupancy in the
deposited structure. Receptor preparation (Meeko's
`mk_prepare_receptor.py`, used by every `vina`/`smina`/`gnina`
receptor) refuses to proceed at all when it finds an altloc residue
UNLESS told which conformer to use. When you don't pass
`--default-altloc` yourself, Dock2MD now auto-defaults to `'A'` --
checked directly against real structures (3HTB, 1D3H), these conformer
pairs are overwhelmingly recorded at tied occupancy, so there is
typically no scientifically-preferable choice being silently withheld;
picking the conventional first-listed conformer is a deterministic
tie-break, not a guess. This is always logged (a `WARNING` naming every
affected residue and the code chosen), never silent -- pass
`--default-altloc` yourself whenever you have real occupancy-informed
reason to prefer a different conformer. Only valid with `--engine
vina/smina/gnina`, same rejection policy as `--exhaustiveness`.

For a plain redocking check the crystal ligand and the dock ligand are
normally the same compound -- in modes 1/2 this is automatic (both are
derived from the same complex); in mode 3, `--dock-ligand` and
`--crystal-ligand` are kept as separate inputs specifically so a
cross-docking check (a different ligand into the same crystal site)
works through the identical command.

**In expert mode (3), `--crystal-ligand` must be the real,
experimentally observed binding pose -- its own atom coordinates are
trusted directly, both for the autobox and for the RMSD reference**
(modes 1/2 can't get this wrong the same way, since the crystal ligand
there is always derived from the complex's own real coordinates). A
ligand file that carries
correct chemistry (bonds/formal charges) but arbitrary or
freshly-embedded coordinates -- for example, a reference-chemistry
template centered near the coordinate origin rather than extracted from
the real complex -- is not suitable here, even though it's perfectly
fine as `--dock-ligand` (docking searches the whole autobox freely, so
`--dock-ligand`'s own starting coordinates don't need to already be
correct). Feeding a non-crystallographic file into `--crystal-ligand`
doesn't fail loudly -- the box just gets computed around the wrong
point in space, producing a real docking run against the wrong region
of the receptor, a poor score, and a large, honestly-reported RMSD
(this is Dock2MD behaving correctly given a bad input, not a bug: it
never rescues a mismatched reference into a falsely good-looking
result). If you're extracting a ligand pose from an existing complex
PDB rather than starting from a deposited crystal structure, confirm
its coordinates actually fall inside the receptor's own coordinate
range before trusting the result.

This is deliberately its own standalone command, not a mode of `run` or
a section of the workflow YAML. Redocking validation is something you
do occasionally, to build confidence in a protocol before running it at
scale -- it doesn't belong in the everyday screening pipeline, and
requiring a YAML file for a single one-off redocking job would be
needless ceremony.

Only the parameters people actually reach for are exposed:
`--engine` (`vina`/`smina`/`gnina`/`autodock4`/`rdock` -- the same
executable-engine set `dock`/`run` support; `glide`/`gold` are
read-only-output elsewhere in Dock2MD and cannot be run here either),
and `--exhaustiveness`/`--num-modes`/`--seed`/`--cpu`, which only mean
something for Vina/Smina/GNINA and are rejected outright if given
alongside `--engine autodock4`/`rdock` rather than silently ignored.

**Reading the RMSD table and the status verdict.** Every returned pose
gets its own RMSD to the crystal pose, but the PASS/FAIL verdict is
judged from the **top-scored pose's** RMSD only -- never the lowest
RMSD across the whole pose set. That distinction matters: in an actual
screen you never get to peek at the crystal structure and cherry-pick
whichever pose happens to land closest to it, you only get the engine's
own top-ranked pose. Grading against the best-scored pose is what
answers the real question ("does this protocol, run the way I'll
actually run it, recover the native binding mode?"); grading against
the best-*RMSD* pose would make every protocol look better than it
actually performs. The report still surfaces the lowest-RMSD pose
(`best_rmsd`/`best_rmsd_pose`), but purely as an informational
best-case figure, clearly separated from the status line.

Status uses the RMSD convention most of the docking-validation
literature already uses: below 1.0 Å is "excellent" pose recovery,
below 2.0 Å is "acceptable" (both count as PASS), and 2.0 Å or above is
"poor" (FAIL). These thresholds live in one place
(`constants.py`'s `REDOCKING_RMSD_EXCELLENT_A`/`REDOCKING_RMSD_ACCEPTABLE_A`)
if you ever need to see or change them.

**Three decoupled verdicts (Validation G), and the legacy line kept for
compatibility.** A single PASS/FAIL conflates two different questions:
did the engine *sample* a near-native pose anywhere in the pose set,
and did it *rank* one at the top? Both matter and they fail
independently -- an engine can sample well but rank badly (the native
pose is in the set but not top-scored) or rank well from a lucky
single pose. The report therefore now prints all three, per run:

```
Validation status: VALID       -- the run itself was well-formed
Sampling status:   SUCCESS     -- Endpoint A: best RMSD in the pose set < 2.0 A
Ranking status:    SUCCESS     -- Endpoint B: the TOP-SCORED pose's RMSD < 2.0 A
Legacy status:     PASS (excellent)  -- the old single verdict, unchanged
```

`Sampling status` grades the lowest-RMSD pose in the returned set;
`Ranking status` grades the top-scored pose, exactly as the PASS/FAIL
verdict always did. The legacy `status` field is computed and serialized
unchanged, so existing scripts that read the JSON report keep working;
`validation_status`/`sampling_status`/`ranking_status` are additive
columns. The distinction matters when attributing a failure: a
`Sampling status: SUCCESS / Ranking status: FAILURE` result is a
docking-engine *ranking* problem, not a protocol or preparation problem
-- and Dock2MD should not be blamed for behavior that belongs to the
engine.

**A pose that cannot be reconstructed (DD-444).** A docking engine can
emit a strained pose, for example a flexible chain folded onto its ring,
whose hydrogens cannot be placed soundly, and the hydrogen-geometry check
refuses it. That pose is left out and listed in the report (`failed_poses`
in the JSON, "Poses left out" in the text, `Number of poses: 8 of 9
docked`), and the poses that did reconstruct are still graded. The verdict
is the top-scored pose's, so a top-scored pose that cannot be
reconstructed still stops the run. `Sampling status` is taken over the
reconstructed poses: a `SUCCESS` stands, but a `FAILURE` is reported as
`INCOMPLETE`, because a pose that was left out might have been the one
near the crystal pose.

**RMSD and molecular symmetry.** The reported RMSD is symmetry-corrected
(DD-214): when both ligands are available as RDKit molecules, the
heavy-atom RMSD is minimised over the ligand's graph automorphisms (a
carboxylate's two oxygens, a symmetric aromatic ring), using the
optional `spyrmsd` library (`dock2md doctor` lists it; without it the
command refuses and names the remedy, it never falls back to a
different basis silently). The uncorrected, index-paired value is
recorded beside it as `raw_rmsd`, and every recorded RMSD carries its
`rmsd_basis` (`symmetry_corrected`, or `index_paired` when an RDKit
molecule is unavailable). The atom correspondence the two values start
from is the `AtomMapper` one `build`/`batch` use (name-based matching
first, geometry-perceived connectivity as a fallback). Validation
reports written before DD-214 have neither field and hold the
index-paired value only. Note that `compare` (§5) does **not** apply
this correction.

**Output** (written to `--output`, default `validation/`):

| File | Contents |
|---|---|
| `docking_results.sdf` | One SD record per returned pose, tagged with its pose number, docking score, and RMSD. |
| `complex_all_poses.pdb` | Receptor + crystal ligand (residue `REF`) + every docked pose (residues `P01`, `P02`, ...) as one file -- opens directly in PyMOL/ChimeraX/VMD with each pose independently hide/show-able by residue name, no manual editing. **The crystal ligand and the docked poses sit on different ligand chains** (not just different residue names): several common viewers' structure-tree panels (e.g. Discovery Studio Visualizer's "Ligand Groups") label each HETATM group by chain first and only reveal the residue name on hover/expand, so with everything on one chain a 9-pose file used to render as ten indistinguishable rows with no visual cue for which one is the real crystal pose. A separate chain for `REF` fixes that at a glance, with no extra steps. |
| `validation_report.txt` | Human-readable summary: engine, autobox, the full pose/score/RMSD table, the top-scored-pose verdict, and the informational lowest-RMSD pose. |
| `validation_report.json` | The same information, machine-readable. |
| `docking_validation_overlay.png` (or `_top_scored.png` + `_best_rmsd.png`) | Crystal ligand (yellow sticks) superimposed on a docked pose (cyan sticks), with receptor pocket residues (within 4.5 Å) shown as thin lines for context, at publication resolution (3000x2250 px, 300 dpi). One figure if the top-scored pose and the lowest-RMSD pose are the same pose (`docking_validation_overlay.png`); two, clearly named, if they differ (`_top_scored.png` for the top-scored pose, `_best_rmsd.png` for the lowest-RMSD one) -- never a redundant duplicate. Ready to drop into a manuscript or report without a manual PyMOL/Discovery Studio session. |

Pass `--keep-pose-complexes` to additionally write one complex PDB per
pose to `<output>/complexes/` (the same `ComplexWriter` `build`/`batch`
already use) -- off by default, since the files above are already the
complete validation record for most uses.

**Figures are on by default (DD-118)** -- pass `--no-figure` to skip
them. Rendering needs PyMOL (`pip install pymol-open-source`, or `pip
install "dock2md[figure]"`); if it isn't installed, figures are
silently skipped (one INFO log line, never an error) -- every other
output above needs no PyMOL at all and is completely unaffected either
way. This is a deliberate exception to this project's usual "fail
loudly" policy: a figure is a convenience output, not a result your
actual scientific conclusion depends on. Each figure is a real
ray-traced render, tuned for a good speed/quality balance (antialiasing
and shadow settings chosen after direct, measured comparison -- see
DD-118's own notes) -- a real end-to-end run (docking + reconstruction
+ both figures) against a mid-sized receptor completes in well under a
minute; a log line ("Rendering ...-pose overlay figure...") appears
immediately before each render so a slower one (a very large receptor,
a loaded machine) never looks like a hang. `--no-figure` skips
rendering, and the PyMOL check, entirely.

Strict by construction: an unparsable or multi-molecule
`--crystal-ligand`/`--dock-ligand`, a disconnected/salt reference, a
docking run that returns zero poses, or an atom-mapping failure between
the crystal and dock ligands all fail loudly and immediately -- RMSD is
never silently skipped or approximated.

## 8e. Smaller commands

These commands are shorter than the ones above, so each is described here by its own `--help`, which is the authority for its flags and defaults (the descriptions below are that text, kept in step by `tests/unit/test_dd387_docs_name_every_command_and_flag.py`). The [Command Reference](../Dock2MD%20Command%20Reference.md) has examples for each.

### `dock2md box`

Auto-identify the receptor-embedded ligand in a bound complex (same detection used by `run`/`md run`/`prepare-complex`'s autobox_receptor mode -- HETATM scan, water/metal/BioLiP-artifact/covalent-link exclusion, loud ambiguity errors) and print the box its coordinates imply: center = per-axis extrema midpoint, size = extent + 2*padding, matched against real Smina/Meeko autobox behavior. No files are written; this only prints numbers.

- `--complex` -- Bound complex PDB file (receptor + co-crystallized ligand).
- `--padding` (also `--box-padding`) -- Padding added to each side of each axis, Angstrom (default 4.0).
- `--ligand-resname` -- Disambiguate when more than one ligand candidate survives auto-detection: a bare residue name (e.g. 'E20') or a fully-qualified CHAIN:RESNAME:RESNUM (e.g. 'A:E20:604').
- `--format` -- Output format. 'plain': human-readable. 'vina': Vina config-file syntax ('center_x = ...' etc, one per line), pasteable directly into a --config file; the exclusion audit trail goes to stderr so stdout stays a clean config. 'json': machine-readable, audit trail included as the 'audit' array.

### `dock2md detect-ligand`

Run the same receptor-embedded ligand detector `run`/`md run`/`prepare-complex`'s autobox_receptor mode uses (HETATM scan, water/metal/BioLiP-artifact/covalent-link exclusion) and print the selected residue plus every other HETATM group considered and why it was excluded. Zero or multiple surviving candidates is a loud error naming the choices, never a silent guess.

- `complex_path` -- Bound complex PDB file.
- `--ligand-resname` -- Disambiguate when more than one ligand candidate survives auto-detection: a bare residue name (e.g. 'E20') or a fully-qualified CHAIN:RESNAME:RESNUM (e.g. 'A:E20:604').

### `dock2md prepare-complex`

Restores trustworthy ligand chemistry (bond order, aromaticity, explicit hydrogens) onto an existing protein-ligand complex's own real coordinates, from a reference ligand file -- for complexes that already have a correct binding pose (a co-crystal structure, a manually built model, another tool's output) and only need chemically complete ligand chemistry, not pose reconstruction. Uses RDKit's AssignBondOrdersFromTemplate (the same mechanism 'dock2md md run' already uses internally for its complex mode) -- NOT the AtomMapper reconciliation 'build' uses, and does not invoke or require a docking engine.

- `-c, --complex` -- Existing protein-ligand complex PDB (protein + ligand in one file).
- `-l, --reference-ligand` -- Chemically complete reference ligand (SDF) -- same compound as the complex's own ligand, supplies bond orders/formal charges.
- `-o, --output` -- Path to write the prepared, MD-standard complex PDB. Unlike `build`/`batch`/`dock`, this always overwrites an existing file at this path -- there is no --overwrite flag and no refuse-by-default collision check.
- `--write-ligand` -- Also write the reconstructed LIGAND on its own to this path (.sdf recommended). The same molecule that goes into the complex, for external parameterization -- so what you parameterize and what you simulate cannot diverge.
- `--ligand-resname` -- The complex's ligand residue name. Default: auto-detected -- the complex's one non-water, non-standard-residue HETATM residue, if exactly one exists (waters/amino acids/common metals/cofactors are excluded automatically). Required when auto-detection finds none or more than one candidate, or when the ligand is written as plain ATOM records instead of HETATM (e.g. a CHARMM-GUI PDB Reader export, which auto-detection does not scan for).

### `dock2md expand-assembly`

Applies a structure's own REMARK 350 BIOMT operators to build its biological assembly, giving every generated copy a unique chain ID, and keeps only the chains you name. For entries whose biological unit is load-bearing -- an active site at a protomer interface, an obligate oligomer -- where building from the asymmetric unit would silently produce a different system. Nothing here is automatic: the assembly is named and the chains are listed, never inferred from proximity to a ligand.

- `-r, --receptor` -- Deposited structure (the plain entry, NOT a downloaded '-assembly'/'.pdb1' file -- those are already expanded and reuse one chain ID across copies).
- `-o, --output` -- Path to write the expanded assembly PDB.
- `--keep-chains` -- Comma-separated generated chain IDs to keep, e.g. 'A,B'. Default: every generated chain. Run without it once to see the chain map the structure produces.
- `--assembly-id` -- Which BIOMOLECULE to build. Required only when the entry declares more than one -- never guessed.

### `dock2md reconstruct-ligand`

Restores trustworthy ligand chemistry (bond order, aromaticity, formal charge, explicit hydrogens) onto a real ligand pose -- either inside a complex PDB (`-c`) OR directly from a single- or multi-pose docking file (`-d` / `--pose-file`, DD-504) without needing a protein receptor -- and writes the LIGAND BY ITSELF for external parameterization (CGenFF, CHARMM-GUI, ACPYPE, OpenFF servers, or outside MD workflows). Nothing is inferred from 3D geometry, so the protonation state is whatever the reference file declares.

- `-c, --complex` -- Protein-ligand complex PDB supplying the ligand's real pose (mutually exclusive with `-d/--docking/--pose-file`).
- `-d, --docking`, `--pose-file` -- Single- or multi-pose docked ligand file (`.pdbqt`, `.sdf/.sd`, `.mol`, `.mol2`, `.pdb`, `.dlg`) supplying pose coordinates directly without a complex PDB (DD-504; mutually exclusive with `-c/--complex`).
- `-l, --reference-ligand` -- Chemically complete reference ligand (`.sdf`/`.mol`/`.mol2`/`.pdbqt`) -- supplies bond orders, formal charges, and stereochemistry.
- `-o, --output` -- Where to write the reconstructed ligand. Use `.sdf` (recommended -- keeps bond orders and formal charges), `.mol`, or `.pdb` for inspection only.
- `--pose` -- Only with `-d/--docking/--pose-file`: 1-based pose index to reconstruct from a multi-pose file (default: `1`).
- `--engine` -- Only with `-d/--docking/--pose-file`: docking format parser (`auto`, `vina`, `smina`, `gnina`, `autodock4`, `rdock`, `gold`, `generic`; default: `auto`).
- `--ligand-resname` -- Only with `-c/--complex`: the complex's ligand residue name. Default: auto-detected, same rule as `prepare-complex`.

### `dock2md chembl retrieve`

Runs DD-161's full acquisition/curation pipeline from a 'chembl.yaml' config: fetch the named target (refusing if its organism/target_type don't match the config's own 'target.organism'/'target.target_type'), page through every matching activity record, evaluate each one's standard_type/standard_relation/standard_value/pchembl_value and any configured 'activity.quality'/'assay' filters (DD-162; optional, off by default) against the configured eligibility rule (never aggregated -- every qualifying activity for a retained molecule is preserved as its own evidence row), fetch structures for every retained molecule, then run them through Dock2MD's existing ligand-preparation pipeline (RDKit standardization/3D embedding, DD-045 duplicate-integrity checks) -- never a second chemistry implementation. Writes a docking-ready multi-molecule SDF, a per-activity metadata CSV, and a full provenance JSON (query, ChEMBL release, retrieval timestamp, funnel counts) into 'output.directory'. Requires network access to https://www.ebi.ac.uk/chembl/ -- no other Dock2MD command needs it.

- `config` -- chembl.yaml (see templates/chembl.yaml).
- `--out-dir` (also `-o` / `--output`) -- Override the config's 'output.directory'.

### `dock2md chembl resolve-target`

Prints every ChEMBL target record matching the given UniProt accession -- target_chembl_id, preferred name, target_type, organism. Purely informational: this command NEVER selects a target automatically and its output never feeds directly into 'chembl retrieve'. A UniProt accession can back several target records (a single protein, a complex it participates in, a family) -- copy the exact target_chembl_id you intend into your own chembl.yaml's 'target.chembl_id' after reviewing the candidates yourself.

- `--uniprot` -- UniProt accession, e.g. 'P00533'.

### `dock2md md prepare`

Runs the SAME parameterization -> topology-merge -> solvation -> neutralization pipeline `dock2md md run` does, then stops -- no execution plan, no `gmx mdrun`, no analysis. Emits a ready-to-simulate topology (.top) and solvated/neutralized coordinates (.gro) under '<workspace>/prep/', for users who want Dock2MD's parameterization discipline but run production MD themselves (their own HPC cluster, their own mdrun invocation) -- the local, offline, scriptable equivalent of what CHARMM-GUI offers only as a queued web service. Accepts the exact same inputs as `md run`: a YAML config, or the Quick MD CLI (--complex/--ligand/--forcefield). 'apo' (protein-only, YAML 'system.mode: apo') is supported; CHARMM-GUI-via-OpenMM is not yet -- use `md run` for that combination. Example: dock2md md prepare --complex complex.pdb --ligand ligand.sdf --forcefield gaff2 --workspace prepared/

- `config` -- MD workflow YAML config. Omit this and pass --complex/--ligand instead for the Quick MD CLI.
- `--complex` -- Quick MD CLI: receptor+ligand complex PDB. Required if 'config' is omitted.
- `--ligand` -- Quick MD CLI: ligand reference chemistry file (bond-order/formal-charge template). Required if 'config' is omitted.
- `--forcefield` -- Quick MD CLI: 'gaff2' (default), 'charmm36' (needs --str/--mol2/--ff-dir too), or 'openff' (optional --offxml).
- `--str` -- Quick MD CLI, --forcefield charmm36 only: CGenFF web-service .str output.
- `--mol2` -- Quick MD CLI, --forcefield charmm36 only: CGenFF web-service .mol2 output.
- `--ff-dir` -- Quick MD CLI, --forcefield charmm36 only: local CHARMM36+CGenFF GROMACS force-field port directory.
- `--offxml` -- Quick MD CLI, --forcefield openff only: requested SMIRNOFF force field identifier.
- `--identifier` -- Quick MD CLI: short, GROMACS-safe compound name. Default: 'LIG'.
- `--ligand-resname` -- Quick MD CLI: explicit override for which residue in --complex is the ligand.
- `--workspace` -- Override output.workspace from the YAML, or (Quick MD CLI) the output directory. Default in Quick MD CLI mode: 'run_output'.
- `--engine` -- Preparation backend -- overrides 'engine:' from the YAML, or (Quick MD CLI) Dock2MD's own default ('gromacs').
- `--gmx-bin` -- Override execution.gmx_bin from the YAML (an explicit gmx binary path).
- `--quiet` -- Suppress the per-stage progress lines and INFO messages. Warnings, errors and the final manifest/report/provenance paths are always printed.

### `dock2md md progress`

DD-069 amendment (2026-08-10): reports intra-stage progress (current simulation time / step vs. the stage's own planned extent) and an honest, confidence-labeled ETA, read directly from the workspace's existing `sim/*.log` and `sim/*.mdp` files. Out-of-process and read-only -- does not start, stop, resume, or otherwise interact with any running simulation, and is safe to run against a workspace another `dock2md md run` invocation is actively writing to. Works for both Protocol v1 and v2 workspaces (stage names differ; detected automatically unless --v2 is passed explicitly). GROMACS runs only: an OpenMM workspace (engine: openmm), which writes no `.log`/`.mdp`, is refused with exit 1 and pointed at md.ledger.csv and sim/<stage>.state.csv (DD-418).

- `workspace` -- An `md run` output workspace (the directory containing 'sim/').
- `--v2` -- Force Protocol v2 stage-name detection instead of auto-detecting (auto-detection tries v2's stage names first, then v1's).
- `--pid` -- Optional mdrun/dock2md process ID to check liveness against (stdlib-only check, no new dependency). Omit to skip the check.

### `dock2md md plot`

Writes the same publication-style comparison figure `md batch`'s combined_results uses, from CSVs you already have -- one trajectory or several overlaid. Recognized input filenames (rmsd.csv / ligand_rmsd.csv / rmsf.csv / radius_of_gyration.csv / sasa.csv) auto-detect the metric; anything else needs --metric. Not a generic CSV plotter: input files must match the corresponding Dock2MD analysis CSV schema.

- `files` -- Analysis CSV file(s) to plot (each becomes one series, labeled by filename).
- `--series FILE=LABEL` -- Add one labeled series explicitly (repeatable). '=' separates file from label -- not ':', which collides with Windows drive paths.
- `--config` -- A {metric, plots: [{label, file}, ...]} YAML spec, for larger comparisons.
- `--metric` -- Force the metric instead of inferring it from the filename; required for unrecognized filenames.
- `--label` -- Series label, for a single input file/series only.
- `--out` (also `-o` / `--output`) -- Output directory for the comparison CSV + figure files.
- `--figure` -- Comma-separated figure format(s) to write: tiff | svg | png. Default: tiff,svg.

### `dock2md doctor`

Read-only environment check: reports OK/MISSING for each Python package and external binary Dock2MD can use, with a fix hint per missing item. Installs nothing.

- `--verbose` -- Show the fix hint for every check, not just missing ones.
- `--profile` -- Check only what one install profile needs (docking, md-gromacs, md-openmm); the exit code then ignores everything else. Default 'all' checks every tool and exits 1 if any is missing.

## 9. Docking-score selection

Available on both `interactions` and `screen`, with identical
semantics:

- **Score cutoff** (`--score-cutoff`): absolute score threshold,
  interpreted per the active engine's `score_direction` (see below).
- **Top N** (`--top-n`): exactly the best N candidates.
- **Top percent** (`--top-percent`): `ceil(N * percent / 100)`
  candidates.
- **Pose-level vs. compound-level** (`--selection-unit`): `pose` ranks
  every pose independently; `compound` (default) ranks each compound
  by its single best-scoring eligible pose only.
- **External score manifest** (`--scores-input`): supply scores from a
  CSV instead of scanning the docking output directly (columns:
  `identifier, docking_file, pose, score_value`, plus optional
  `docking_engine`/`score_name`/`score_direction`/`score_units` --
  see below).
- **Docking-score audit CSV** (`--scores-output`): every candidate
  considered, selected or rejected, with a `selection_reason`.
- **Deterministic tie-breaking**: ties are always broken by
  `(score, identifier, pose)` ordering -- never arbitrary or
  insertion-order-dependent.

```bash
dock2md interactions -r receptor.pdbqt -d docking_dir/ --ligand-dir ligands/ \
    -o out/interactions.csv --top-n 50 --selection-unit compound \
    --scores-output out/docking_scores.csv
```

### Generic score-provenance schema

Every docking score is normalized to a `DockingScore` (engine, score
name, value, direction, units), and ranking/cutoff logic branches on
`direction` rather than hardcoding ascending order. This is reflected
in every score-carrying CSV column set as five explicit columns --
`docking_engine`, `score_name`, `score_value`, `score_direction`,
`score_units` -- replacing the former Vina-only `vina_score` column
name (a schema migration completed once a second engine, rDock,
actually needed a different score name; `matrix.csv` keeps only
`score_value`, staying the minimal, mostly-numeric export it always
was). `docking_scores.csv`'s `--scores-input` manifest format follows
the same schema: `score_value` is required; the other four are
optional per-row overrides, defaulting to the active `--engine`'s own
identity if a plain hand-written manifest omits them (never silently
mislabeled as a different engine). An additive, optional sixth column,
`raw_scores` (a JSON object, blank when absent), preserves every other
raw score term an engine's own output exposed alongside the selected
primary score -- populated only by GNINA today (see §9b), audit-only,
never read by ranking/selection logic, and never added to
`DockingScore` itself (which stays a single-score object for every
engine).

### rDock/rxDock scores specifically

See §9a for the full rDock-specific format/identity/chemistry
documentation. For selection purposes: rDock's `SCORE`
(`docking_engine=rdock`) and rxDock's `rxdock.score`
(`docking_engine=rxdock`) are both `lower_is_better`, `score_units`
left blank (no official evidence justifies a physical-units claim for
this scoring function). `--scores-input`/`--scores-output`,
`--score-cutoff`/`--top-percent`/`--top-n`, and
`--selection-unit compound|pose` all work identically to Vina --
selection logic reads `score_direction` generically and never branches
on engine name.

### Smina/GNINA scores specifically

See §9b for the full Smina/GNINA-specific format/identity/chemistry
documentation. Smina's `minimizedAffinity` (`docking_engine=smina`) is
`lower_is_better`, kcal/mol, identical convention to Vina. GNINA
(`docking_engine=gnina`) exposes three real terms selectable via
`--gnina-score`: `minimizedAffinity` (`lower_is_better`, kcal/mol) or
`CNNscore`/`CNNaffinity` (`higher_is_better`, unitless, no official
units claim) -- whichever is selected becomes `score_name`/
`score_value`/`score_direction`, and the other two are preserved in
`raw_scores` (see above). `--scores-input`/`--scores-output`,
`--score-cutoff`/`--top-percent`/`--top-n`, and
`--selection-unit compound|pose` all work identically to Vina --
selection logic reads `score_direction` generically and never branches
on engine name.

### Glide scores specifically

See §9c for the full Glide-specific format/identity/chemistry
documentation. `r_i_docking_score` (`docking_engine=glide`, falling
back to `r_i_glide_gscore` if a real file ever omits it) is
`lower_is_better`, kcal/mol (asserted from Glide's own documented
convention, not derived from the file itself). `--score-cutoff`/
`--top-percent`/`--top-n` and `--selection-unit compound|pose` work
identically to every other engine -- selection logic reads
`score_direction` generically. `--scores-input`/`--scores-output`
round-tripping is NOT yet supported for Glide's container-entry
concept specifically -- a manifest row resolved via `--scores-input`
has no way to record which container entry it came from (see
`EV-LIMIT-034` in docs/EVIDENCE_LEDGER.md); only the direct (non-
manifest) scan-and-select path is validated for Glide.

### Candidate eligibility (automatic, before selection)

When a reference-chemistry mechanism is configured (`--ligand-dir`,
`-l`, `--fetch-pubchem`, or `--identifier-source pubchem`),
`--top-percent`/`--top-n`/`--score-cutoff` rank **only** compounds that
have a resolvable reference (a `--ligand-dir` match, or a PubChem CID
resolvable from the filename alone -- no network call at this stage).
A compound with no resolvable reference is excluded *before* ranking,
recorded as a `failure_stage=eligibility` row, and never consumes
selection quota it could never fulfill. This makes "top 20%" mean top
20% of the population that can actually proceed through
reconstruction/PLIP, not top 20% of every discovered file.

## 9a. rDock/rxDock docking-output support (`--engine rdock`)

Real-fixture-audited facts (real PDB 1YET/geldanamycin, real rDock
2013.1 self-run -- see docs/EVIDENCE_LEDGER.md's `EV-ADAPT-006`+
entries for the full evidence):

- **Output format**: one or more `.sd`/`.sdf` files, each an MDL SD
  file with one or more `$$$$`-delimited records.
- **Multi-pose**: one file may contain multiple poses of *one*
  compound (e.g. `rbdock -n 5` produces 5 records in one file). A file
  containing more than one distinct compound identity is rejected
  explicitly (see Identity below) -- not silently supported.
- **Pose rank**: **never** the raw record order in the file --
  confirmed empirically that raw order is not score order. Dock2MD
  parses every record's score first, sorts deterministically (best
  first, ties broken by original record index), and only then assigns
  `pose_number` 1..N. The `RI`/`rxdock.ri` SD property is a run/seed
  identifier, not a rank field, and is never used as one.
- **Score detection**: classic rDock (bioconda `rdock` 2013.1) writes
  a plain `SCORE` SD tag; the actively-maintained rxDock fork writes a
  namespaced `rxdock.score` tag instead. Dock2MD detects which family a
  file uses -- it never assumes one, and raises explicitly if neither
  is present, both are present at once, or the value is blank/
  non-numeric/non-finite. Both are `lower_is_better`; `score_units` is
  left blank (no official evidence justifies a physical-units claim).
- **Identity**: the molecule title (molblock header line) and/or an
  explicit `Name` SD property -- both were present and identical in
  the real audited fixture. If both are present and disagree, Dock2MD
  raises rather than silently preferring one. No fuzzy filename
  matching is used or planned for this engine.
- **Native chemistry trust boundary**: empirically validated on
  **one** real system (PDB 1YET/geldanamycin) -- the docked pose's own
  SD chemistry (bond order, aromaticity, formal charge) was confirmed
  identical to an independent reference ligand's chemistry (same
  canonical SMILES including stereodescriptors, same bond-order
  multiset, same formal charge, same heavy-atom count). When no
  external reference is resolved (no `-l`/`--ligand-dir`/PubChem
  match), Dock2MD reconstructs directly from this native chemistry
  (`ligand_source=docking_pose`,
  `chemistry_basis=docking_engine_native_chemistry`), skipping the
  `AtomMapper`/`CoordinateTransfer` reconciliation step that PDBQT
  reconstruction requires (there is no separate file to reconcile
  against). **This is not a general "SDF docking output is always
  trustworthy chemistry" claim** -- it is scoped to this adapter, on
  this one validated real system.
- **Explicit hydrogens**: rDock's own docked-ligand output carries
  **polar hydrogens only** (confirmed via the real run's own log
  output), never a complete all-hydrogen representation. Dock2MD adds
  the missing (nonpolar) hydrogens via RDKit `AddHs(addCoords=True)`
  -- which only fills in atoms the molecule is still missing to
  satisfy full valence, leaving every existing atom (heavy and the
  real polar hydrogens) at its exact docked coordinates -- then
  refines all hydrogen positions with `HydrogenOptimizer` (heavy atoms
  fixed), exactly as the Vina/PDBQT path already does.
- **Reconstruction/validation**: `ComplexValidator` and output-safety
  checks are never bypassed for a native-chemistry reconstruction --
  only the `AtomMapper`/`CoordinateTransfer` reference-reconciliation
  step is skipped, since there is no separate reference file for it to
  reconcile.

**Not supported via `build`/`batch`/`interactions`/`fingerprint`/`screen`**:
these commands only read pre-existing output; they never invoke
`rbcavity`/`rbdock` themselves. Real rDock/rxDock execution (including
native receptor preparation) is supported separately via
`dock2md run --engine rdock` -- see §8a.

```bash
dock2md interactions -r receptor.pdb -d rdock_output_dir/ \
    -o out/interactions.csv --engine rdock --pose 1-5
```

## 9b. Smina/GNINA docking-output support (`--engine smina`/`gnina`)

Real-fixture-audited facts (real Smina 2020.12.10 (conda-forge) and
real GNINA v1.1 (CPU-only), both self-run against the established real
CID 3152 fixture -- see docs/EVIDENCE_LEDGER.md's `EV-ADAPT-012`+
entries for the full evidence):

- **Output format**: PDBQT, confirmed empirically to share Vina's
  exact `MODEL`/`ATOM`/`HETATM`/`ENDMDL` grammar -- Dock2MD's existing
  Vina pose parser reads Smina/GNINA atom records unmodified. Only the
  score line(s) differ from Vina's `REMARK VINA RESULT:`.
- **Smina score**: one term, `REMARK minimizedAffinity <value>`
  (`lower_is_better`, kcal/mol). Raw `MODEL` order is confirmed
  empirically to already be rank order (same guarantee as Vina) -- no
  re-ranking is performed.
- **GNINA scores**: three real terms per pose, all confirmed present
  in real output: `REMARK minimizedAffinity <value>` (`lower_is_better`,
  kcal/mol), `REMARK CNNscore <value>` (`higher_is_better`, unitless),
  `REMARK CNNaffinity <value>` (`higher_is_better`, unitless -- no
  official evidence justifies a physical-units claim, same discipline
  as rDock's `SCORE`). `--gnina-score {cnnscore,cnnaffinity,
  minimizedaffinity}` (default `cnnscore`) selects which one Dock2MD
  ranks/selects on; the other two are still preserved, per candidate,
  in `--scores-output`'s `raw_scores` column (a JSON object), never
  discarded.
- **GNINA pose rank -- the critical empirical finding**: raw `MODEL`
  order matches `CNNscore`'s rank by GNINA's own default behavior, but
  is confirmed, empirically, to **not** match `minimizedAffinity`'s
  rank at all (a real 5-pose run: CNNscore descends monotonically
  0.957→0.838; the same file's minimizedAffinity values are NOT sorted:
  -11.94, -12.15, -11.26, -11.10, -11.06). Because which score is
  primary is a user choice, Dock2MD **never** trusts raw `MODEL` order
  for GNINA -- pose rank is always computed explicitly against
  whichever score `--gnina-score` selects, exactly mirroring rDock's
  approach. This keeps `--pose N`'s meaning ("Nth-best pose")
  consistent regardless of which `--gnina-score` is active, rather than
  silently depending on an unrelated flag. If CNN scoring was disabled
  when GNINA ran (`--cnn_scoring none`) and `--gnina-score` selects
  `cnnscore`/`cnnaffinity` anyway, Dock2MD raises explicitly rather than
  silently falling back to a different score.
- **Identity**: filename-based, identical to Vina (a redundant
  `REMARK  Name = <id>` line is also present in real Smina/GNINA
  output but is not used -- filename identity is already sufficient).
- **Chemistry**: PDBQT ATOM records carry no bond-order information for
  either engine, same as Vina -- `DockingPose.chemistry` is always
  `None`; a reference ligand (`-l`/`--ligand-dir`/PubChem) is always
  required, exactly as for Vina.

**Not supported via `build`/`batch`/`interactions`/`fingerprint`/`screen`**:
these commands only read pre-existing output; they never invoke the
Smina/GNINA binaries themselves. Real Smina/GNINA execution is
supported separately via `dock2md run --engine smina|gnina` -- see
§8a. Glide/GOLD execution remains unsupported in any form.

```bash
dock2md interactions -r receptor.pdbqt -d smina_output_dir/ \
    -o out/interactions.csv --engine smina --pose 1-5

dock2md interactions -r receptor.pdbqt -d gnina_output_dir/ \
    -o out/interactions.csv --engine gnina --gnina-score cnnaffinity --pose 1-5
```

## 9c. Glide docking-output support (`--engine glide`)

Real-fixture-audited facts (a real, authentic ~490,000-entry
Schrodinger Glide HTVS `_pv.maegz` production file, PDB 6WHA target,
obtained from another researcher with no redistribution restriction --
see docs/EVIDENCE_LEDGER.md's `EV-ADAPT-016`-`EV-ADAPT-018` entries for
the full evidence):

- **Output format**: Maestro (`_pv.maegz`/`.mae`), read via RDKit's
  `Chem.MaeMolSupplier`. Confirmed to be a genuine MULTI-COMPOUND
  CONTAINER -- unlike every other supported engine, one physical file
  holds one prepared-receptor block plus many thousands of ligand-pose
  blocks (the real fixture: ~490,000). `-d`/`--docking` may be a
  single container file (the common real case) or a directory of them
  -- every compound inside is discovered automatically; this never
  requires a pre-split-to-many-files workaround (see
  docs/DESIGN_DECISIONS.md DD-036/DD-037). The receptor block itself
  is never parsed by Dock2MD -- supply the receptor separately via
  `-r`, exactly as for every other engine.
- **Compound identity**: the file's own `s_m_title` property, verbatim
  (including any LigPrep protonation/stereo-state suffix, e.g.
  `.0`/`.1`/`.2`) -- never normalized/collapsed. A real, confirmed case
  showed the SAME title can legitimately cover chemically DIFFERENT
  structures in one real file, sometimes even at the SAME atom count
  (a dedicated full-file audit found 12,883 of 33,839 real
  same-title-same-atom-count groups, 38%, are chemically heterogeneous
  -- not rare). Identity is therefore grouped by `(title, atom_count,
  chemistry_signature)`, where the signature is a deterministic
  RDKit-derived value (stereochemistry perceived from the real docked
  3D conformer, never the file's embedded LigPrep input-parity tags,
  plus canonical isomeric SMILES) computed only for a (title,
  atom_count) pair that actually has 2+ real entries -- the common
  case (exactly one entry) never pays this cost. A title/atom-count
  pair covering more than one real chemistry variant gets a
  Dock2MD-assigned `#2`/`#3`/... suffix for every variant after the
  first (never a real Glide/LigPrep naming convention).
- **Pose semantics -- the critical empirical finding**: `i_i_glide_posenum`/
  `i_i_glide_confnum` are confirmed EMPIRICALLY NOT usable as a
  pose-rank field (no correlation with score rank or file position
  across a real 31-entry sample spanning the whole file);
  `i_i_glide_lignum` is confirmed a campaign-wide, not per-file,
  monotonic index, also not a rank. Dock2MD's `--pose N` therefore
  means the Nth OCCURRENCE of one resolved compound identity, in file
  order -- for the ~89% of real identities with exactly one occurrence
  this is indistinguishable from every other engine's "pose 1"; for
  the rest, real evidence shows repeated occurrences of one identity
  are typically exact duplicate re-submissions, not independently
  docked poses.
- **Score**: `r_i_docking_score` (falling back to `r_i_glide_gscore` if
  ever absent -- the two were identical in 31/31 real sampled entries),
  `lower_is_better`, `kcal/mol` (asserted from Glide's own published
  documentation convention -- no unit string exists anywhere inside a
  real `_pv.maegz` file itself).
- **Chemistry**: real Maestro ligand blocks carry complete bond order/
  formal charge/explicit hydrogens (confirmed via RDKit sanitization
  succeeding without `AddHs()`) -- trusted directly for reconstruction
  (`DockingPose.chemistry` is populated, same tier as rDock/rxDock's
  native chemistry), no external reference ligand required. This is
  validated via INTERNAL consistency only (correct real formula/charge/
  sanitization), not cross-validated against an independent reference
  the way rDock's native-chemistry trust was (see `EV-LIMIT-039`). A
  real RDKit valence error WAS found elsewhere in the real full file
  during broad sampling -- chemistry extraction is per-entry fault-
  isolated, never assumed universally clean.

**`build` is not supported for Glide** -- its output is never one
named compound, even as a single physical file; `build --engine glide`
raises an explicit, actionable error directing you to `interactions`/
`screen` instead, both of which discover every compound in the
container automatically. `batch` works normally (it already iterates
purely through discovery).

**Not supported**: Glide execution (Glide/Schrodinger is never invoked
by Dock2MD -- only pre-existing output is read), `build`, GOLD, and
round-tripping a specific container entry through a
`--scores-output`-then-`--scores-input` manifest workflow (the CSV
schema has no column for which container entry a row came from yet --
see `EV-LIMIT-034`).

```bash
dock2md interactions -r receptor.pdb -d glide_output_pv.maegz \
    -o out/interactions.csv --engine glide --pose 1

dock2md screen -r receptor.pdb -d glide_output_dir/ \
    -o out/ --engine glide --reference-id ZINCfc000001oqML --reference-pose 1
```

## 9d. AutoDock4 docking-output support (`--engine autodock4`)

Real-fixture-audited facts (real AutoDock4 4.2.6 + AutoGrid4 4.2.6,
self-run against the established real CID 3152 fixture -- 20
independent GA runs, `rmstol 2.0` clustering enabled -- see
docs/EVIDENCE_LEDGER.md's `EV-ADAPT-021` entry for the full evidence):

- **Output format**: `.dlg`, one file per compound. Every real docked
  atom/coordinate block is prefixed with the literal 8-character
  string `"DOCKED: "`; stripping it yields byte-identical Vina-style
  PDBQT, so the existing PDBQT pose parser is reused unmodified. A
  separate, later "LOWEST ENERGY DOCKED CONFORMATION from EACH
  CLUSTER" section duplicates coordinates for cluster representatives
  but is confirmed to overwrite its atom-type column with an RMSD
  value -- Dock2MD never reads that section for atoms or scores.
- **Pose semantics**: AutoDock4 genuinely distinguishes independent
  GA runs (`ga_run N` in the DPF) from clustered representative
  poses. Dock2MD's `--pose N` addresses ALL N real runs, ranked
  explicitly by score -- confirmed empirically that raw run order is
  **not** rank order. Cluster representatives are never used as the
  pose population (collapsing to them is lossy; a user who wants only
  cluster representatives can filter post-hoc using the preserved
  cluster metadata below).
- **Score**: "Estimated Free Energy of Binding", `lower_is_better`,
  `kcal/mol` -- confirmed printed literally in the real output text
  itself (the strongest evidentiary basis of any engine adapted so
  far). Secondary real terms (Ki, intermolecular/vdW+Hbond+desolv/
  electrostatic/internal/torsional/unbound energies) and real cluster
  metadata (rank/sub-rank/size/cluster-RMSD/reference-RMSD, when a
  clustering analysis was run) are preserved in `--scores-output`'s
  `raw_scores` column, mirroring GNINA's pattern. Ki's real printed
  unit varies (AutoDock4 auto-scales pM/nM/uM/mM) -- normalized to
  Molar (`ki_molar`) before storage.
- **Identity**: filename-based, identical to Vina.
- **Chemistry**: PDBQT ATOM records carry no bond-order information,
  same as Vina -- `DockingPose.chemistry` is always `None`; a
  reference ligand (`-l`/`--ligand-dir`/PubChem) is always required.

**Not supported via `build`/`batch`/`interactions`/`fingerprint`/`screen`**:
these commands only read pre-existing output; they never invoke
`autodock4`/`autogrid4` themselves. Real AutoDock4/AutoGrid4 execution
is supported separately via `dock2md run --engine autodock4` -- see
§8a. AutoDockTools/MGLTools-style ligand preparation specifically
remains unsupported/unexercised in either path (see `EV-LIMIT-042`).

```bash
dock2md interactions -r receptor.pdbqt -d autodock4_output_dir/ \
    -o out/interactions.csv --engine autodock4 --pose 1-20
```

## 9e. GOLD docking-output support (`--engine gold`)

Real-fixture-audited facts (real GOLD 5.3.0 self-run, PubChem CID
3152, `gold_fitfunc_path = plp`/ChemPLP -- see docs/DESIGN_DECISIONS.md
DD-096 for the full investigation and design):

- **Output format**: `gold_soln_<ligand>_m<N>_<solution>.sdf`, one
  pose per PHYSICAL FILE -- the mirror image of every other supported
  engine (Vina/Smina/GNINA/rDock/AutoDock4 hold every pose of a
  compound inside one file; Glide holds many compounds inside one
  file). `-d`/`--docking` may be a directory of these files, matching
  every non-Glide engine's convention. GOLD's own `.lnk` shortcut
  files (Windows binary shortcuts its GUI writes alongside the SDFs)
  are never matched by discovery and never depended on.
- **Scoring function**: never hardcoded to ChemPLP or any other
  function. Every pose SDF carries a self-describing SD property tag,
  `Gold.<X>.Fitness` (confirmed real: `Gold.PLP.Fitness = 38.8441`) --
  `X` is discovered by regex and becomes the score's name. This is the
  entire mechanism by which GoldScore/ChemScore/ASP output is expected
  to work with zero code changes, since CCDC's tag-naming convention
  is consistent -- **not yet independently verified against a real
  non-ChemPLP sample**; treat as expected-but-unconfirmed, not proven.
- **Pose ranking**: confirmed empirically that a solution file's own
  trailing filename index is GOLD's ORIGINAL GA-run number, not its
  final rank (real example: solution 4 is actually rank 2 by score;
  solution 1 landing on rank 1 is coincidental, not structural, cross-
  checked against the real `.rnk` file's own out-of-numeric-order Mol
  No column). Dock2MD always computes rank by sorting each compound's
  sibling solution files on their own `Gold.<X>.Fitness` score --
  filename order, directory listing order, and `.lnk` shortcuts are
  never trusted, the same discipline already established for GNINA/
  AutoDock4.
- **Score**: the discovered `Gold.<X>.Fitness` value, `higher_is_better`
  (GOLD's fitness functions are GA-maximized by construction), no
  physical units. Decomposition sub-terms of the primary score (e.g.
  `Gold.PLP.part.hbond`, `Gold.PLP.Chemscore.Hbond`) are preserved in
  `--scores-output`'s `raw_scores` column as bare `<prefix>.<term>`
  keys. A genuinely different, complete scoring function reported
  alongside the primary (GOLD's separate rescoring feature -- real,
  but no sample of it exists yet) would land in the same column under
  an `alt_score:<name>` key, discovered by the same unmodified
  mechanism, not a hardcoded special case.
- **Identity**: filename-based (`CompoundIdentity.from_docking_filename`
  applied to the part of the stem before `_m<N>_<solution>`), the same
  mechanism every other engine uses. Multi-molecule GOLD ligand-data-
  file batches (molecule index other than 1) are not supported --
  refused with a clear error, matching this project's existing single-
  compound-per-run scope (e.g. DD-090's CHARMM-GUI multi-ligand
  refusal).
- **Chemistry**: GOLD's own SDF pose output is a real, complete,
  all-hydrogen SD molblock (confirmed on the real fixture: atom count
  matches the original PubChem input's explicit-hydrogen conformer
  exactly) -- trusted directly for reconstruction, same tier as
  rDock/Glide; no reference ligand is required.

**Not supported via `dock`/`run`**: GOLD is licensed, GUI-oriented
CCDC software; Dock2MD reads its pre-existing output only, never
invokes a GOLD binary itself. `build` is not supported for GOLD either
-- like Glide, use `interactions`/`screen`/`rank` on pre-existing
output. Only GOLD 5.3.0's own real output shape has been validated;
a materially different future GOLD release changing this shape is not
guarded against automatically.

```bash
dock2md interactions -r receptor.pdb -d gold_output_dir/ \
    -o out/interactions.csv --engine gold --pose 1-10
```

## 10. Output files

Identifier + pose is the principal join key across every file below
(joined with `reference_identifier`/`reference_pose` where a reference
comparison is involved).

**Chemistry provenance.** `interactions.csv`, `interactions.summary.csv`,
`fingerprints.csv`, `comparison.csv`, `screening.csv`, and
`retention_detail.csv` all carry a `chemistry_basis` column: either
`reference_chemistry` -- the ligand's real chemistry (bond order,
formal charge, protonation state) came from an explicit SDF/MOL2 file,
`--ligand-dir` match, or PubChem -- or `pdbqt_embedded_smiles` -- the
reference was a `.pdbqt` file whose chemistry came from its own
embedded `REMARK SMILES` annotation (see above). Both are equally real,
non-inferred chemistry; the value simply records which mechanism
produced it. This field exists to keep future analysis tiers (e.g. a
future geometry-only heavy-atom tier) scientifically distinguishable
from today's. `ligand_source` records *how* the reference file itself
was resolved -- `explicit_ligand`, `ligand_directory`, or `pubchem` --
independent of `chemistry_basis`. Comparison-based
files (`comparison.csv`/`screening.csv`/`retention_detail.csv`) also
carry `reference_chemistry_basis`/`reference_ligand_source` for the
selected reference itself, alongside the query's own two columns.
`matrix.csv`/`pairwise.csv` do not carry chemistry/feature-policy
provenance columns -- they are pure, mostly-numeric exports
(`pairwise.csv` still *requires* a homogeneous `chemistry_basis`/
feature policy across every fingerprint it compares -- see below -- it
simply doesn't write that fact as a column). `matrix.csv` does keep
one identity/value column, `score_value` (not the full 5-column
`docking_engine`/`score_name`/`score_direction`/`score_units` set
`fingerprints.csv` carries), for the same minimal-export reason.

**Feature-policy provenance.** `fingerprints.csv`, `comparison.csv`,
`screening.csv`, and `retention_detail.csv` also carry
`feature_policy_id` (a short, deterministic identifier) and
`feature_policy` (the canonical, human-readable policy string -- see
§7). Comparison-based files carry the reference's own
`reference_feature_policy_id`/`reference_feature_policy` alongside the
query's two columns, mirroring the chemistry-provenance pattern above.
Comparing fingerprints built under different feature policies is
rejected the same way a chemistry-basis mismatch is.

**Required-feature provenance.** `screening.csv`/`retention_detail.csv`
also carry `requirement_policy_id`/`requirement_policy` (blank when no
requirement was configured -- see §7). These are not persisted on
`InteractionFingerprint` itself and carry no comparison-compatibility
gate of their own: a required-feature policy is a single, run-level
parameter applied uniformly when the CSV is written, not per-fingerprint
state two fingerprints could disagree about.

**`interactions.csv`**: one row per individual PLIP interaction record
-- identifier, pose, `docking_engine`/`score_name`/`score_value`/
`score_direction`/`score_units`, protein/ligand chain-residue
identity, interaction_type, atom IDs, distance, angle, source,
ligand_source, details, chemistry_basis.

**`interactions.summary.csv`**: one row per compound/pose actually
processed, with `status` one of `ok` (interactions found),
`zero_interactions` (a valid PLIP run that legitimately found none --
**distinct from `failed`**), `failed` (with `failure_stage`,
`exception_type`, `message`), or, in `run` and `dock`, `gated` (rejected by the score gate), `filtered` (removed before docking by a property or ADMET filter) and `docked` (the `dock` stop point, before interaction analysis).

**`interactions.coordinates.csv`**: where each interaction is. One row
per `interactions.csv` row, in the same order, repeating the columns that
identify the interaction (identifier, pose, protein and ligand residue,
interaction_type, atom IDs) and adding `ligand_feature` (the ligand's
role: donor, acceptor, hydrophobic, aromatic, positive, negative,
halogen or metal), `ligand_x/y/z`, `protein_x/y/z`
and `water_x/y/z` in Angstrom. Each point is the one PLIP measured the
interaction between: the atom itself for a hydrogen bond (donor or
acceptor heavy atom), hydrophobic contact, halogen bond or metal
complex, and the centre of the group for a ring or a charged group.
`water_*` is filled only for a water bridge. The coordinates are in the
frame of the complex that was analysed, which for docking output is the
receptor's frame, so points from different compounds docked to the same
receptor can be compared directly. A resumed run whose earlier part was
written before this file existed does not start one, because it would
lack the compounds already processed.

**`fingerprints.csv`**: one row per successfully-analyzed compound/pose
-- identifier, pose, `docking_engine`/`score_name`/`score_value`/
`score_direction`/`score_units`, feature_count, the semicolon-
delimited feature list itself, chemistry provenance, and feature-policy
provenance (`feature_policy_id`/`feature_policy` -- see §7).

**`comparison.csv`**: one row per valid fingerprint's Jaccard
similarity against the selected reference -- intersection/union
counts, feature counts, `jaccard_similarity`, and the shared/query-only/
reference-only feature lists. Comparing fingerprints built on different
chemistry bases is rejected with a clear error; different `ligand_source`
values never block a comparison.

**`screening.csv`**: compact scalar retention metrics per
compound/pose against the reference -- exact-feature, residue-level,
and per-interaction-type counts/retention fractions. **A blank
retention cell means "not applicable"** (the reference had zero
features in that category), which is distinct from a real `0.0` (the
reference had features in that category and the query lost all of
them). Also carries the required-feature columns (§7) when
`--require-features` is given: `required_feature_count`,
`matched_required_feature_count`, `missing_required_feature_count`,
`required_feature_fraction`, `required_feature_pass` -- all blank when
no requirement is configured, exactly the same not-applicable
convention as the retention-fraction columns.

**`retention_detail.csv`**: the same rows as `screening.csv`, plus the
actual shared/lost/gained feature and residue lists explaining each
comparison, and (when a requirement is active) `matched_required_features`/
`missing_required_features`.

**`docking_scores.csv`**: the full score-selection audit -- every
candidate considered, `docking_engine`/`score_name`/`score_value`/
`score_direction`/`score_units`, `raw_scores` (JSON, blank unless the
engine exposes more than one score term -- GNINA only, see §9b),
`selected` (bool) and `selection_reason`. Note `score_value` may be
blank where no score was available for a candidate.

## 10a. Feature schema, generic analysis, and run manifest

**Fixed/frozen feature-schema mode** (`fingerprint`/`screen`):
`--feature-schema-output` derives this run's *observed* feature
vocabulary (the sorted union of every feature actually present) and
saves it as `feature_schema.csv` -- a deterministic ordering plus a
stable `feature_schema_id` (a hash of the feature set alone, never of
file/construction order). `--feature-schema-input` applies a
previously-saved schema as `--matrix`'s *fixed* column set instead: a
schema feature absent from the current dataset still gets an explicit
zero-valued column (never omitted); a feature observed in the current
dataset but outside the schema is excluded from the matrix -- the
frozen vocabulary is never silently widened -- and reported in the
log/run-manifest instead. A schema incompatible with the active
`FeaturePolicy` (a feature whose type/residue that policy could never
produce) is rejected before any output is written. This is what makes
an ML feature vector comparable across training/validation/external
datasets: apply the *same* saved schema to each.

**Generic fingerprint analysis bundle** (`fingerprint`/`screen`,
`--summary-bundle DIR`): writes `fingerprint_summary.csv` (feature-count
distribution, pairwise Jaccard summary -- computed in memory, without
requiring the separate O(n²) `--pairwise` dense CSV), `feature_prevalence.csv`,
`residue_prevalence.csv` (residue *engagement*, independent of
interaction type), and `interaction_type_prevalence.csv`. Entirely
generic -- no residue name or biological interpretation is ever
hard-coded; study-specific rules belong in external/downstream analysis
or the requirement layer, not here.

**Run manifest** (`interactions`/`fingerprint`/`screen`,
`--run-manifest`): writes a structured `run_manifest.json` --
discovered/eligible/selected/reconstruction/PLIP counts, chemistry-
basis distribution, failure-reason counts, feature-policy/schema
provenance, and stage timings (measured via monotonic
`time.perf_counter()`, never invented for a stage that wasn't actually
timed). Opt-in on all three commands -- no new file is written unless
requested. `screen` combines both stages into one manifest.

## 11. Large-library workflow

Recommended practical workflow for a large docking library:

A. **Score preselection** -- `--score-cutoff`/`--top-n`/`--top-percent`
   to reject poor candidates before any expensive work runs.
B. **Transient reconstruction** -- `interactions`/`screen`'s default
   behavior; nothing is written to disk per-compound unless you opt in
   with `--keep-complexes`.
C. **PLIP interaction extraction** -- via `interactions`/`screen`.
D. **Fingerprint generation** -- via `fingerprint`/`screen`.
E. **Reference-retention screening** -- against one known reference
   compound/pose.
F. **Shortlist** the top-retention candidates for downstream MD
   preparation (outside Dock2MD).

Transient reconstruction saves disk space by never writing intermediate
complex files for compounds you don't ultimately keep. It does **not**
reduce the CPU cost of running PLIP itself -- PLIP analysis still runs
in full for every candidate that reaches that stage.

## 12. Troubleshooting

- **`command not found: dock2md`** -- the console script isn't on
  `PATH`; confirm the `dock2md` conda environment is activated and
  `pip install -e . --no-deps` completed successfully (see
  [INSTALL.md](INSTALL.md)).
- **PLIP not installed in the active environment** -- `import plip`
  fails; confirm you activated the `dock2md` environment created from
  `environment.yml`, not a different one.
- **No matching reference ligand** -- a compound has no local ligand
  match (by identifier, in `--ligand-dir`) and no PubChem policy
  applies; it is recorded as `failed` in the summary CSV rather than
  silently skipped.
- **PubChem CID cannot be resolved** -- under `--fetch-pubchem`, the
  docking filename lacks a recognized CID marker; under
  `--identifier-source pubchem`, the identifier isn't purely numeric.
- **PubChem network/HTTP failure** -- a real network error during
  retrieval; the affected compound is recorded as `failed`, other
  compounds are unaffected.
- **Requested pose does not exist** -- e.g. `--pose 5` on a 3-pose
  docking file; that job fails cleanly, isolated from other jobs.
- **Output file already exists** -- `build`/`batch`/`interactions`/
  `fingerprint`/`screen` all refuse to overwrite existing outputs
  unless `--overwrite` is given.
- **Output path collision** -- two requested output roles resolving to
  the same path always fails, regardless of `--overwrite`.
- **Malformed/reversed pose range** -- e.g. `--pose 5-1` (start greater
  than end) is rejected with an explicit argument error.
- **Invalid score manifest** -- a malformed `--scores-input` CSV
  invalidates the whole manifest immediately (never partially trusted).
- **`zero_interactions` vs. `failed`** -- `zero_interactions` is a
  successful PLIP run that legitimately found nothing; `failed` means
  the job did not complete. They are never conflated.
- **Open Babel version-string discrepancy** -- `obabel -V` may report
  a different patch version than `conda list openbabel`; this is Open
  Babel's own behavior, not a Dock2MD bug (see
  [INSTALL.md](INSTALL.md)).
- **`engine: openmm` MD run is far slower than expected, especially
  `nvt`/`npt`/`production` stages taking hours** -- OpenMM's `CPU`
  platform (the only one available without a CUDA/OpenCL-capable GPU)
  is inherently much slower than GROMACS on the same hardware, and
  Dock2MD does not restrict its thread count anywhere (it defaults to
  every core the machine reports). Measured directly, isolating
  hardware from Dock2MD entirely: a plain OpenMM CPU simulation with no
  Dock2MD code involved (AMBER14/TIP3P-FB water box, ~21,400 atoms) ran
  at **18.3 ms/step (9.4 ns/day)** on a 14-thread laptop-class CPU under
  WSL2, against OpenMM's own published ~1.1 ms/step (160 ns/day) on a
  16-thread *desktop* CPU for a similarly-sized system -- roughly a 17x
  gap from CPU class and virtualization overhead alone, before any
  force field is chosen. On top of that hardware floor, a real
  protein+ligand system costs another ~2-3x over a plain water box
  (more bonded/nonbonded terms), and CHARMM36 costs a further ~3x over
  GAFF2/AMBER specifically on OpenMM's CPU platform (attributed to
  CHARMM36's CMAP torsion correction; not yet verified against an
  external CHARMM36-specific CPU benchmark). These factors compound:
  CHARMM36-via-OpenMM-CPU on ordinary laptop hardware is the slowest
  combination this project supports, and is expected to be exactly
  that slow, not a Dock2MD defect. A GPU-capable OpenMM platform build
  (`CUDA`/`OpenCL`) removes this bottleneck entirely but is outside
  Dock2MD's own scope to install or configure (same boundary as the
  GROMACS `--device gpu` note above). If GROMACS runs on the same
  system are also unexpectedly slow, that is a different, genuine
  anomaly worth investigating -- this entry covers OpenMM's CPU
  platform specifically.

### 12a. Behaviour you will meet that comes from your environment, not from Dock2MD

These are not bugs in Dock2MD: they follow from how conda, the docking engines,
the operating system or a cloud image work, and Dock2MD cannot change them. Each
entry gives the symptom, the cause and what to do. Where Dock2MD *could* do better
it says so and names the issue.

- **`'vina' was not found on PATH` (or `smina`, `gnina`, `rbdock`, `autodock4`,
  `gmx`, `acpype`).** Dock2MD does not install docking engines, GROMACS or
  AmberTools; it runs the ones it finds. The message names the binary. Install it,
  activate the conda environment that provides it, or pass `--<name>-bin
  /path/to/binary`. Binaries are often spread over several conda environments, so
  check the environment you are in before concluding the tool is missing.
- **An environment on `PATH` is not an activated environment.** Putting
  `<env>/bin` first on `PATH` (in a container, a cron job, a scheduler script, an
  SSH or Slurm job) finds the executables but does not set `CONDA_PREFIX`, and
  anything that asks conda about "the active environment" then looks at `base`.
  Use `conda activate <env>` (or `conda run -n <env> ...`) in such scripts. The
  ACPYPE backend used to lose the AmberTools version this way and record
  `unknown` without saying why; since the fix for issue #563 it reads the version
  from the environment that owns `acpype` and, if it still cannot, logs the exact
  reason. Runs made before that fix may show `unknown` in their provenance; the
  parameters themselves were not affected.
- **`doctor` says `pymol2` is missing on a headless machine.** PyMOL needs the
  system library `libGL` even when it draws nothing. `doctor` now imports `pymol2`
  to find out, so the report is correct; install `libgl1` (Debian/Ubuntu) or the
  equivalent. Without it, features that need PyMOL are unavailable.
- **A brand-new cloud VM cannot install anything for the first minutes.** Some
  images are not able to resolve names right after boot, so the first `apt` or
  `conda` command fails. Wait a minute and retry; nothing is wrong with the
  package. The provisioning scripts in `validation/dispatch_live_check/` retry for
  this reason.
- **`remote_workdir: ~/...` on an SSH profile.** The remote shell, not Dock2MD,
  decides what `~` means. Dock2MD leaves a leading `~` for the remote shell to
  expand (DD-483); a path that does not start with `~` is used exactly as written.
- **`Meeko receptor preparation failed ... has no template for: HEM (A:143, ...)`.** Receptor
  preparation uses Meeko, which prepares standard residues and a few known components. A receptor
  that carries a heme or other cofactor, a glycan, a covalently bound group or some crystallisation
  additives is refused with a typed error naming the residues; it is not a crash. In the
  2026-11-12 redocking study 17 of the 85 Astex Diverse complexes were refused this way (EV-BENCH-300).
  Remove those residues from the receptor file, or prepare the receptor yourself. Removing a
  cofactor from the binding site changes the docking problem, so decide that on scientific
  grounds. Two limits to know: Meeko's hydrogen placement for residues it builds itself can fail
  intermittently on the same input (issue #569; Dock2MD repeats that one failure in a fresh process, up to three attempts in all, logging each failed attempt, DD-489; if all fail a rerun may still succeed; the message then says
  "failed while placing hydrogens ... intermittent" and names the residues Meeko was building a
  template for, which Meeko manages on most runs, so a cofactor named there is not by itself the
  cause), and an element without a covalent radius (for example Hg or V) is refused.
  A receptor with a residue Meeko has no stored template for also needs network access: Meeko
  downloads the definition from files.rcsb.org at run time (issue #591). Offline, or behind a firewall,
  the refusal says that the download failed, not that the residue is unsupported; Meeko's
  `--cache_templates` and `--add_templates` options keep templates for offline use.
- **The slow test tier takes hours, and times out on a busy machine.** `pytest -m
  slow` runs real GROMACS and ACPYPE: 2 to 5 hours with GROMACS installed, about
  40 minutes without it (those tests then skip). A real `mdrun` or `acpype` inside
  a test has a 300-second limit; on a machine that is also running a docking or MD
  job those tests can time out and pass when re-run alone. The 300 seconds is set by
  those tests, not by a default of `dock2md run`.
  Say which tests ran and which skipped whenever you quote a result.

## 13. Scientific-use warnings

**A. Docking score is not binding free energy.** Every engine's
docking score is a scoring-function value, not an experimentally
comparable binding affinity -- true even for engines reporting
`kcal/mol` (Vina/Smina/AutoDock4/Glide/GNINA's minimizedAffinity),
whose units resemble free energy but are not directly comparable to
experimental K_i/K_d. This is stated more sharply for GOLD: its
`Gold.<X>.Fitness` score (ChemPLP/GoldScore/ChemScore, `higher_is_
better`) is not even unit-comparable to a free-energy quantity -- it is
a GA-maximized fitness value on the scoring function's own arbitrary
scale, `units=None` throughout Dock2MD's own data model precisely to
avoid implying an affinity that isn't there. Never sum or directly
compare raw score values across engines; `docking_engine`/
`docking_score_direction` in `final_ranking.csv` exist so a reader can
tell which convention any one row's `docking_score` follows.

**B. Interaction retention / Jaccard are pattern-similarity metrics,
not energetic scores.** They describe how much of a reference's
interaction *pattern* is reproduced, not binding strength.

**C. A reconstructed complex is not automatically MD-ready.** Force
field parameterization, topology generation, solvation, ionization,
energy minimization, equilibration, and production MD remain separate
steps outside Dock2MD.

**D. Check PubChem reference chemistry** against your intended
experimental/docking ligand for protonation state, tautomer,
stereochemistry, and charge state before relying on it -- PubChem's
canonical record may not match the specific form you intended to dock.

**E. PLIP interaction results depend on the analyzed structural
representation and on PLIP's own geometric detection rules** -- they
are not an independent ground truth.

**F. Current fingerprint identity is residue-level and
interaction-type-aware; it does not preserve ligand atom identity.**
Two chemically different ligand poses engaging the same residue the
same way produce the same fingerprint feature -- including two
distinct poses of a symmetric ligand, or two distinct binding modes in
a symmetric/pseudo-symmetric pocket, if both happen to contact the
same residue set with the same interaction types. This is an inherent
consequence of the chosen granularity (`chain:residue:interaction_type`),
not a bug -- but fingerprint similarity alone cannot discriminate
between such poses. If pose-level (not residue-level) discrimination
matters for your analysis, compare docking-score-selected poses
directly, or inspect the underlying PLIP interaction records rather
than relying on fingerprint identity alone.

**G. MD and visualization reconstruction are not always
interaction-equivalent.** PLIP (via Open Babel) infers bond orders,
aromaticity, and protonation from geometry regardless of reconstruction
mode -- it does not strictly require Dock2MD's explicit-hydrogen MD
reconstruction to run. But empirical testing across several real
compounds found that while most produced identical PLIP results under
both modes, one real compound's hydrogen-bond partner assignment
differed between MD and visualization reconstruction of the identical
pose, despite an equal total interaction count. This is why
`interactions`/`screen` accept MD reconstruction only: visualization
mode remains fully supported on `build`/`batch` for structural
inspection, just not as input to authoritative interaction/fingerprint/
retention analysis.

**H. Water-bridge and metal-coordination interactions require
`--include-hetatm`; they are structurally impossible to detect under
default settings.** By default, Dock2MD's receptor parser discards
every `HETATM` record -- including crystallographic waters, metal
ions, and cofactors -- before the complex ever reaches PLIP. PLIP is
therefore never given the atoms it would need to detect a
`water_bridge` or `metal_complex` interaction; these two categories
report zero results by construction, not because none are physically
present in the structure. Pass `--include-hetatm` (available on
`build`/`batch`/`interactions`/`screen`/`run`) to retain these records.
The other six PLIP categories (hydrogen bonds, hydrophobic contacts,
pi-stacking, pi-cation, salt bridges, halogen bonds) are unaffected
either way.

**I. Alternate-location (altloc) atoms are parsed and preserved, not
filtered, in the reconstruction and interaction steps.** A receptor with
alternate-conformation side chains (common in higher-resolution crystal
structures) passes every physical altloc copy through `build`, `batch`,
`interactions` and PLIP unfiltered -- those steps do not select a single
representative altloc or drop duplicates. The one place a conformer is
chosen is receptor preparation for Vina-family docking in `run` and `dock`,
which takes conformer `A` (logged, and recorded in the run manifest with the
per-residue occupancies; see the README and `docs/FEATURES.md`, issue #504). If your receptor has altloc records, verify
this does not introduce unintended duplicate near-identical atoms in
your specific binding site before relying on interaction counts there.
