# Dock2MD — Command Reference

A practical, copy-paste guide to **every Dock2MD command**, what it does, and the flags you'll actually use. Dock2MD is a modular pipeline: each stage is its own command, so you can start anywhere (raw ligands, existing docking output, a finished complex, or a ready-to-simulate system) and stop anywhere.

> **Two ways to run everything.** Most commands accept either individual CLI flags **or** a version-controllable YAML config (`--config …` for docking commands, a positional file for `md run`). When both are given, an explicit CLI flag wins. Use `dock2md init` / `dock2md md init` to get a working YAML to edit rather than writing one from scratch.

Every command supports `-h/--help` — e.g. `dock2md dock --help` — which is always the ground truth for your installed version.

---

## Contents

1. [The pipeline at a glance](#1-the-pipeline-at-a-glance)
2. [Command index](#2-command-index)
3. [Conventions & common flags](#3-conventions--common-flags)
4. [Project setup — `init`, `md init`](#4-project-setup)
   - 4a. [Pre-target library triage — `filter`](#4a-pre-target-library-triage--filter)
   - 4b. [Acquiring actives from ChEMBL — `chembl retrieve`, `chembl resolve-target`](#4b-acquiring-actives-from-chembl--chembl-retrieve-chembl-resolve-target)
5. [Docking — `dock`](#5-docking--dock)
   - 5a. [Finding the ligand and its box — `detect-ligand`, `box`](#5a-finding-the-ligand-and-its-box--detect-ligand-box)
6. [Docking validation (redocking) — `validate-docking`](#6-docking-validation-redocking--validate-docking)
7. [Complex generation — `build`, `batch`](#7-complex-generation--build-batch)
   - 7a. [Restoring chemistry on an existing complex — `prepare-complex`](#7a-restoring-chemistry-on-an-existing-complex--prepare-complex)
   - 7b. [Building the biological assembly — `expand-assembly`](#7b-building-the-biological-assembly--expand-assembly)
   - 7c. [Writing the reconstructed ligand alone — `reconstruct-ligand`](#7c-writing-the-reconstructed-ligand-alone--reconstruct-ligand)
8. [Interaction analysis — `interactions`](#8-interaction-analysis--interactions)
9. [Fingerprinting — `fingerprint`](#9-fingerprinting--fingerprint)
   - 9a. [Curated interaction profile — `profile-template`](#9a-curated-interaction-profile--profile-template)
10. [Ranking — `rank`](#10-ranking--rank)
11. [Retention screening — `screen`](#11-retention-screening--screen)
12. [Full fused pipeline — `run`](#12-full-fused-pipeline--run)
   - 12a. [Checking a workflow or MD config — `validate-config`](#12a-checking-a-workflow-or-md-config--validate-config)
   - 12b. [Checking the install — `doctor`](#12b-checking-the-install--doctor)
13. [Compare two complexes — `compare`](#13-compare-two-complexes--compare)
14. [Molecular dynamics — `md run`](#14-molecular-dynamics--md-run)
    - 14a. [Model-ready dataset export — `export-dataset`](#14a-model-ready-dataset-export--export-dataset)
15. [End-to-end recipes](#15-end-to-end-recipes)
16. [Engine & force-field support matrices](#16-engine--force-field-support-matrices)

---

## 1. The pipeline at a glance

```
                    ┌─────────────────────────────────────────────────────────┐
                    │                    dock2md run  (fused)                  │
                    └─────────────────────────────────────────────────────────┘
 ligand library ──► dock ──► batch ──► interactions ──► rank            (independent capability commands)
   + receptor       │          │            │             │
                    │          │            │             └─► final_ranking.csv
                    │          │            └─► interactions.csv ─► fingerprint ─► fingerprints / matrix / comparison
                    │          └─► MD-ready complexes ──────────────► md run ─► trajectory + analysis
                    └─► raw poses

 QC side-track:  validate-docking  (redock a crystal ligand, measure pose RMSD)
 Utility:        compare  (ligand RMSD between two finished complexes)
```

- **`run`** does docking → reconstruction → PLIP → ranking in one command (a virtual screen).
- The **independent commands** (`dock`, `batch`, `interactions`, `rank`, `fingerprint`) do exactly one stage each, so you can enter/exit anywhere and re-run a late stage cheaply.
- **`md run`** takes a complex (or an apo protein) all the way through a real GROMACS or OpenMM simulation.

---

## 2. Command index

| Command | One-line purpose | Typical in → out |
|---|---|---|
| `init` | Scaffold a docking project (YAML + folders) | — → `workflow.yaml`, `receptor/`, `ligands/`, `output/` |
| `md init` | Copy a runnable MD YAML template | — → `md_*.yaml` |
| `filter` | **Library triage** — descriptors/ADMET/structural alerts, no receptor | library + `filtering.yaml` → survivors + rejection report |
| `chembl retrieve` | **Acquire actives** for one ChEMBL target, curated and docking-ready | `chembl.yaml` → SDF + per-activity metadata CSV + provenance JSON |
| `chembl resolve-target` | List the ChEMBL targets behind a UniProt accession (informational) | UniProt ID → candidate target records |
| `dock` | **Docking only** — prepare library, run engine, save poses | library + receptor → raw poses |
| `detect-ligand` | Show which HETATM group the ligand detector picks, and why the others were excluded | complex PDB → report |
| `box` | Print the docking box a bound complex's ligand implies | complex PDB → box (plain / Vina config / JSON) |
| `validate-docking` | **Redocking QC** — recover a known pose, report RMSD | complex (or receptor + crystal ligand) → RMSD report |
| `build` | Reconstruct **one** MD-ready complex from a pose | pose + receptor → 1 complex PDB |
| `batch` | Reconstruct an **entire folder** of poses | poses dir + receptor → complexes dir |
| `prepare-complex` | Restore ligand chemistry on an **existing complex** (no docking, no pose reconstruction) | complex + reference ligand → 1 complex PDB |
| `expand-assembly` | Build a structure's **biological assembly** from its own BIOMT operators, keeping named chains | deposited PDB → 1 assembly PDB |
| `interactions` | Reconstruct + **PLIP** analysis → interactions CSV | poses + receptor → `interactions.csv` |
| `fingerprint` | Residue-level interaction **fingerprints** | `interactions.csv` → fingerprints / matrix / comparison |
| `profile-template` | Starter **curated interaction profile** CSV — declare the interactions a candidate *should* form | receptor + pose, or a complex → `interaction_profile.csv` |
| `rank` | **Rank** compounds from an interactions CSV | `interactions.csv` → `final_ranking.csv` |
| `screen` | `interactions` + `fingerprint` vs a **reference**, one command | poses + reference → screening bundle |
| `run` | **Full fused pipeline** (dock → PLIP → rank) | library + receptor → `interactions.csv` + `final_ranking.csv` |
| `validate-config` | Check a `run --config` or `md run` YAML without running it (plus one PLIP call on a pose reference) | workflow or MD YAML → report |
| `compare` | Ligand **RMSD** between two finished complexes | 2 complex PDBs → RMSD |
| `md run` | **Molecular dynamics** (GROMACS or OpenMM) | complex/apo → trajectory + analysis |
| `md extend` | **Extend a completed MD trajectory** (GROMACS v1/v2 or OpenMM), or export manual continuation files | workspace + `+NS`/`--by`/`--to` → extended trajectory + refreshed analysis |
| `md batch` | **Several MD runs, one after another**, from one YAML | `md_batch.yaml` + setup file(s) → `batch_output/` |
| `md prepare` | Parameterize and prepare an MD system, then **stop** (no simulation) | complex or YAML → ready-to-simulate system |
| `md progress` | Read-only progress and ETA of a running or finished `md run` | workspace → stage, progress, ETA |
| `md plot` | Comparison figure from analysis CSVs you already have | `rmsd.csv` etc. → figure + comparison CSV |
| `export-dataset` | Join a finished interaction dataset (and ChEMBL or custom assay labels) into a model-ready bundle | interaction dataset → labels, feature matrices, pharmacophore points, dataset card |
| `doctor` | Check which Python packages and external tools are installed | — → OK / MISSING per tool, with fix hints |

---

## 3. Conventions & common flags

**Reading the tables:** `X Y Z` means three space-separated numbers; `CHAIN:RESNAME_RESNUM` means e.g. `A:PHE295`.

These flags appear on **many** commands with the same meaning:

| Flag | Meaning |
|---|---|
| `--config FILE` | Drive the command from a YAML file; explicit CLI flags still override individual YAML values. Paths in a **workflow** YAML (`run`, `dock`) are relative to the current working directory, so run from the project folder; paths in an **MD** YAML (`md run`) are relative to the YAML file itself. |
| `--engine …` | Which docking engine's **output format** to read, or (for `dock`/`run`/`validate-docking`) which engine to **execute**. See the [matrix](#16-engine--force-field-support-matrices). `build`/`batch` additionally accept `--engine generic` (DD-102) for a pose with no docking-tool provenance at all — not valid on any other command. |
| `--mode {auto,md,visualization}` | Reconstruction fidelity: `md` = full reference chemistry (H's, bond orders); `visualization` = heavy-atoms only; `auto` = `md` if a reference ligand is given. |
| `--gnina-score {cnnscore,cnnaffinity,minimizedaffinity}` | Which GNINA score term to rank/select on (only with `--engine gnina`). |
| `--include-hetatm` | Keep crystallographic waters / metal ions (required for PLIP **water-bridge** / **metal** interactions; off by default). |
| `--no-validate` | Skip post-reconstruction complex validation (debugging only). |
| `--overwrite` | Replace existing output instead of refusing to run. |
| `--quiet` | Suppress INFO logs (warnings/errors still shown). |

**Residue / feature grammar** (used by `fingerprint`, `screen`, and YAML eligibility/ranking):
- Residue: `CHAIN:RESNAME + RESNUM` → `A:PHE295` (a residue **name** is required; `A:295` is rejected as ambiguous).
- Feature: `CHAIN:RESNAME:interaction_type` → `A:PHE295:hydrogen_bond`.

---

## 4. Project setup

### `dock2md init` — scaffold a docking project

Creates `workflow.yaml` (from a template), empty `receptor/ ligands/ output/` folders, and a `README.md`. Does no science.

```bash
dock2md init                          # scaffold in the current directory
dock2md init my_project               # create & scaffold my_project/
dock2md init --template standard .    # start from the recommended template
```

| Flag | Description |
|---|---|
| `directory` | Project dir to create/fill (default: `.`). |
| `--template {minimal,standard}` | `minimal` = docking only; `standard` = every stable capability + living schema reference (**recommended once you outgrow minimal**; formerly `advanced`). Default: `minimal`. |
| `--overwrite` | Replace an existing `workflow.yaml`/`README.md` (your `receptor/ligands/output` files are never touched). |

> Two more templates ship inside the package but aren't wired into `--template` (copy them by hand): an analyze-existing-docking template (`workflow_existing_docking.yaml`); see USAGE §8b0 for the full template list.

### `dock2md md init` — copy an MD template

```bash
dock2md md init                       # md_standard.yaml here -- the standard MD workflow
dock2md md init --template apo .       # protein-only template
dock2md md init --template charmm      # CHARMM36/CGenFF route
```

| Flag | Description |
|---|---|
| `directory` | Where to write the template (default: `.`). |
| `--template {standard,apo,charmm}` | `standard` (standard MD workflow, GAFF2/OpenFF; sensible defaults + living schema reference — recommended start), `apo` (protein-only), `charmm` (CHARMM36/CGenFF, its own separate route). Default: `standard`. |
| `--overwrite` | Replace an existing copy. |

---

## 4a. Pre-target library triage — `filter`

Cut a library down by descriptors, ADMET-AI endpoints and structural alerts **before** a target is chosen — the same filters `run`/`dock` apply before docking, reached without a receptor or a box.

```bash
# Trim a vendor library, keeping a full audit trail of what was dropped
dock2md filter --ligands vendor_library.sdf --filter-config filtering.yaml \
  -o survivors.smi --summary filter_report.csv

# The survivors feed the pipeline unchanged
dock2md run --config workflow.yaml --ligands survivors.smi ...
```

| Flag | Description |
|---|---|
| `--ligands` | Library source: SDF, MOL2, `.smi/.smiles`, CSV/TSV/XLSX table, **a folder** of per-molecule files, or a literal SMILES string. |
| `--filter-config` | `filtering.yaml` — the same file `run`/`dock` take via `--filter-config`. The shipped `templates/filtering.yaml` is a fully-commented starting point. A config that enables nothing is refused. |
| `-o, --output` | Survivors. Format from the extension: `.smi/.smiles` (`SMILES<TAB>id`), `.csv` (`identifier,smiles`), `.sdf` (original 3D records, coordinates preserved — refused for a SMILES-only library rather than embedding invented conformers). |
| `--summary` | Per-compound report CSV: one row per **discovered** compound with `status`, `failure_stage` and the observed-value-vs-threshold `message`. Strongly recommended. |
| `--smiles-column` / `--id-column` / `--sheet` | Table column/sheet resolution, as for `dock`. |
| `--overwrite` | Allow replacing existing outputs. |

Stage order matches the pipeline exactly — physicochemical/drug-likeness, then ADMET-AI on those survivors, then structural alerts — and `failure_stage` uses the same vocabulary a run's `interactions.summary.csv` uses (`property_filter`, `admet_prediction`, `structural_alert_filter`), so triage counts and run counts are directly comparable. ADMET endpoints need the optional extra: `pip install "dock2md[admet]"`.

---

## 4b. Acquiring actives from ChEMBL — `chembl retrieve`, `chembl resolve-target`

The only commands that need network access (https://www.ebi.ac.uk/chembl/). They produce a docking library; they do not rank or validate anything.

```bash
dock2md chembl resolve-target --uniprot P00533     # which ChEMBL target records exist?
dock2md chembl retrieve chembl.yaml                 # acquire + curate the one you chose
```

`resolve-target` prints every ChEMBL target record behind a UniProt accession (target_chembl_id, preferred name, target_type, organism). It **never selects a target for you** and its output never feeds `retrieve` directly — one accession can back a single protein, a complex and a family, so copy the exact `target_chembl_id` you mean into your own `chembl.yaml`.

`retrieve` runs the DD-161 acquisition/curation pipeline from that config: it refuses a target whose organism/target_type do not match the config, pages through every matching activity, applies the configured eligibility rule and optional `activity.quality`/`assay` filters (DD-162, off by default), fetches structures, and prepares them through the package's normal ligand pipeline (RDKit standardization/embedding, DD-045 duplicate checks). Activities are **never aggregated** — every qualifying measurement stays its own evidence row.

| Flag | Description |
|---|---|
| `config` | `chembl.yaml` (start from `templates/chembl.yaml`). **Required** (`retrieve`). |
| `--out-dir` (or `-o` / `--output`) | Override the config's `output.directory` (`retrieve`). |
| `--uniprot` | UniProt accession, e.g. `P00533`. **Required** (`resolve-target`). |

Outputs (`retrieve`): a multi-molecule docking-ready SDF, a per-activity metadata CSV, and a provenance JSON (query, ChEMBL release, retrieval timestamp, funnel counts).

---

## 5. Docking — `dock`

**Docking only:** prepare a ligand library → run a real engine → apply an absolute score gate → write raw poses. No reconstruction/PLIP/ranking (those are `batch`/`interactions`/`rank`). Runnable engines: `vina` (default), `smina`, `gnina`, `autodock4`, `rdock`. `glide`/`gold` cannot be executed.

```bash
# Minimal: one receptor, an SDF library, an explicit box
dock2md dock -r receptor.pdb --ligands library.sdf \
  --box-center 11 -0.5 23 --box-size 22 22 22 \
  --score-threshold -7 -o poses/

# Autobox from a reference ligand file + padding, from a SMILES table
dock2md dock -r receptor.pdb --ligands compounds.csv --smiles-column smiles \
  --autobox-ligand crystal_ligand.sdf --box-padding 4 \
  --score-threshold -7 -o poses/

# Everything from a YAML (recommended for reproducibility)
dock2md dock --config workflow.yaml -o poses/ --overwrite
```

**Inputs**

| Flag | Description |
|---|---|
| `-r, --receptor` | Receptor PDB/PDBQT (required unless `--config` supplies it). Element-less PDBs (e.g. GROMACS-minimized) are normalized automatically. |
| `--ligands` | Library source: SDF, MOL2, `.smi/.smiles`, CSV/TSV/XLSX table, an annotated PDBQT, **a folder** of per-molecule files, or a literal SMILES string. |
| `--smiles-column` / `--id-column` | Column names for a table (auto-detected only from a safe allowlist; ambiguity is a hard error). |
| `--sheet` | Sheet name for a multi-sheet XLSX. |
| `--ligand-reference` | Chemistry (SDF/MOL2) companion for an **unannotated** ligand PDBQT. |

**Docking box** (exactly one of the four modes is required: `--box-center`, `--autobox-ligand`, `--autobox-receptor` or `--autobox-residues`)

| Flag | Description |
|---|---|
| `--box-center X Y Z` | Explicit box center (Å). There is no default center: a run with no box mode is refused (DD-464). |
| `--box-size X Y Z` | Explicit box size (Å). Default: `20 20 20`. |
| `--autobox-ligand FILE` | Compute the box from a reference ligand's own coordinates (SDF/MOL2/PDB/PDBQT). |
| `--autobox-receptor` | Compute the box from the receptor's own **co-crystallized** ligand; auto-identifies, removes only that ligand, writes a cleaned receptor. |
| `--autobox-residues CHAIN:RESNUM ...` | Compute the box from the listed receptor residues (for example `A:41 A:145 A:166`). |
| `--autobox-receptor-ligand` | Disambiguate which embedded ligand (`E20` or `A:E20:604`) when several are found. |
| `--box-padding` | Å added per side for autobox modes. Default: `4.0` (Smina's `--autobox_add`). |

Whatever the source, a box enclosing fewer than 5 receptor heavy atoms is refused before receptor preparation, naming the box, the receptor's extent and the box source (DD-256). An RCSB "ideal"/CCD SDF is centred near the origin and is not a valid `--autobox-ligand`. `dock` has no bypass; `validate-docking` applies the same check to `--crystal-ligand`, bypassed by `--allow-unaligned-reference`.

**Engine, gate & prep**

| Flag | Description |
|---|---|
| `--engine {vina,rdock,smina,gnina,autodock4}` | Engine to run. Default: `vina`. |
| `--gnina-score …` | GNINA score term (only with `--engine gnina`). |
| `--score-threshold` (or `--score-cutoff`) | Absolute engine-aware score cutoff a candidate's best pose must satisfy (required unless `--config` is given; with `--config` and no active `score_gate`, every pose passes). The two spellings are one flag, as on `interactions` and `screen`. |
| `--n-conformers` | ETKDGv3 conformer count for SMILES/no-3D input. Default: `15`. |
| `--embedding-seed` | Seed for conformer embedding (deterministic by default). |
| `--optimize-existing-3d` | Re-optimize an already-valid 3D conformer (off by default — it moves atoms). |
| `--allow-salts` | Accept a multi-fragment SMILES and keep the largest fragment (off by default). |
| `--undefined-stereo {warn\|refuse}` | Policy when a ligand leaves tetrahedral centres or double bonds unspecified (`warn` default, `DD-480`; `refuse` stops that compound with `LigandPreparationError`, `DD-500`; YAML: `ligand_preparation.undefined_stereo`). |
| `--strict` | Exit 1 on any failed compound or when none pass, with one closing warning on partial failure (`DD-486`). Default exit codes are unchanged. |
| `-o, --output` | Output **directory** (the run folder): `poses/` (raw poses), `ligands/` (each ligand's 3-D SDF) and `docking_summary.csv` (required unless YAML supplies `output.keep_raw_docking_output`). |
| `--overwrite` | Re-dock into an existing `-o`: a previous run's `<index>_<id>/` pose directories (flat, or `NNNN/<index>_<id>/` with `output.retention_layout: sharded`) are removed first, anything else there is left alone, and an unrecognised entry refuses before anything is deleted (DD-255, DD-270). |
| `--resume [auto\|always\|never]` | How to treat an interrupted `dock` run's outputs at the same paths, the same switch as on `run`. `auto` (default) continues a resumable checkpoint, or starts fresh if nothing was written yet; `always` (what the bare flag means) requires a checkpoint to continue; `never` ignores checkpoints. A `dock` checkpoint is only resumed by `dock`, never by `run` (DD-494). With `--config`, an explicit flag wins over `execution.resume`. |

*Speed on limited CPUs:* exhaustiveness is the dominant cost dial — set it (and `num_modes`) in the YAML's `docking:` section, and use `execution: {workers: N}` to dock several ligands concurrently. See §12.

---

> **Reproducibility & input provenance.** `--embedding-seed` fixes ligand-conformer embedding. For `dock` and `run`, set `docking: {seed: N}` in the YAML (`0..2^31-1`, DD-413) to seed Vina/Smina/GNINA (AutoDock4 and rDock cannot be seeded; `validate-docking` takes `--seed` directly on the CLI). Both `dock` and `run` record `user_inputs` SHA-256 digests (`receptor`, `ligands`, and any explicit reference) in `run_manifest.json` and `PROVENANCE.md` (`DD-501`). Tripos `.mol2` references preserve tetrahedral stereochemistry (`DD-479`) and `@<TRIPOS>UNITY_ATOM_ATTR` integer formal charges (`DD-495`).

## 5a. Finding the ligand and its box — `detect-ligand`, `box`

Both run the same receptor-embedded ligand detector that `run`, `md run` and `prepare-complex`'s `autobox_receptor` mode use (HETATM scan; water, metal, BioLiP-artifact and covalent-link exclusion). Zero or several surviving candidates is a loud error naming the choices, never a guess. Neither writes files.

```bash
dock2md detect-ligand complex.pdb
dock2md box --complex complex.pdb --padding 4 --format vina > box.txt
```

`detect-ligand` prints the selected residue and every other HETATM group it considered, with the reason each was excluded. `box` prints the box the selected ligand implies: center = per-axis extrema midpoint, size = extent + 2 × padding (matched against real Smina/Meeko autobox behaviour).

| Flag | Description |
|---|---|
| `complex_path` / `--complex` | Bound complex PDB (receptor + co-crystallized ligand). **Required.** |
| `--ligand-resname` | Disambiguate several candidates: a bare residue name (`E20`) or `CHAIN:RESNAME:RESNUM` (`A:E20:604`). |
| `--padding` (or `--box-padding`) | `box` only. Å added to each side of each axis (default 4.0). `--box-padding` is the spelling the docking commands use. |
| `--format` | `box` only. `plain` (human-readable), `vina` (config-file lines for `--config`; the exclusion audit goes to stderr so stdout stays clean), or `json` (with the audit as an `audit` array). |

---

## 6. Docking validation (redocking) — `validate-docking`

Redock a **crystallographic** ligand into its own site and measure how well the protocol recovers the known pose (heavy-atom RMSD). The verdict is read from the **top-scored** pose (what a real screen would pick), not the closest pose. **PASS < 2.0 Å**, *excellent* < 1.0 Å. Writes `docking_results.sdf`, `complex_all_poses.pdb`, `validation_report.txt`, `validation_report.json`, plus a publication-resolution overlay PNG (or two — see `--no-figure` below) by default. Takes **no `--config`** — it's a one-off QC task.

The report prints **three decoupled verdicts** alongside the legacy one — because a single PASS/FAIL conflates two independent questions:

```
Validation status: VALID            # the run itself was well-formed
Sampling status:   SUCCESS / FAILURE  # did ANY pose land < 2.0 A from crystal?  (engine sampling)
Ranking status:    SUCCESS / FAILURE  # did the TOP-SCORED pose land < 2.0 A?     (engine ranking)
Legacy status:     PASS (acceptable) # the old single verdict — unchanged, same rule as Ranking
```

The split matters for attribution: `Sampling: SUCCESS / Ranking: FAILURE` means the engine *found* the native pose but didn't put it on top — an engine-ranking limitation, not a protocol or preparation problem, and Dock2MD should not be blamed for it. `Sampling: FAILURE` means the pose set never got close — that *is* a protocol problem (box, receptor preparation, protonation). The legacy `status` field is serialized unchanged in the JSON, so existing scripts keep working.

**Three input modes, minimum to maximum (DD-113).** In practice most people start from one downloaded crystal complex, not a pre-split receptor/ligand pair:

```bash
# Mode 1 — automatic: just a complex. Receptor extracted, ligand chemistry
# perceived from its own geometry (Open Babel) — no template file needed.
dock2md validate-docking --complex complex.pdb -o validation/

# Mode 2 — semi-automatic: receptor still auto-extracted, but ligand chemistry
# comes from an authoritative bond-order template instead of geometry perception.
dock2md validate-docking --complex complex.pdb --reference-ligand reference.sdf -o validation/

# Mode 3 — expert (original interface): every input supplied explicitly,
# --crystal-ligand and --dock-ligand don't have to be the same compound (cross-docking).
dock2md validate-docking \
  --receptor receptor.pdb \
  --crystal-ligand native_pose.sdf \
  --dock-ligand native_pose.sdf \
  --engine vina --exhaustiveness 8 -o validation/ --overwrite
```

An explicit `--receptor`, in **any** mode, always wins over automatic extraction — pass it alongside `--complex` to keep automatic ligand handling while supplying your own already-prepared receptor.

| You provide | Receptor | Ligand chemistry | Crystal coordinates |
|---|---|---|---|
| `--complex` only | Auto-extracted | Auto-inferred (Open Babel geometry) | From the complex |
| `--complex` + `--reference-ligand` | Auto-extracted | From `--reference-ligand` | From the complex |
| `--receptor` + `--crystal-ligand` + `--dock-ligand` | You supply it | You supply it | You supply it |

| Flag | Description |
|---|---|
| `--receptor` | Prepared receptor (PDB/PDBQT). **Always required unless `--complex` is given** (then optional — omit to auto-extract a protein-only receptor from the complex, ligand/waters stripped, metal ions kept). |
| `--crystal-ligand` | The experimentally observed pose — its coordinates are trusted as ground truth and define the autobox + RMSD reference. **Required unless `--complex` is given instead** (cannot combine with `--complex`). |
| `--dock-ligand` | Ligand to dock (usually identical to `--crystal-ligand`; different ⇒ cross-docking). **Required unless `--complex` is given instead** (cannot combine with `--complex`). |
| `--complex` | An existing protein-ligand complex PDB, as an alternative to pre-preparing `--receptor`/`--crystal-ligand` yourself — same starting point as `prepare-complex`. Crystal/dock ligand always derived from the complex's own coordinates — via `--reference-ligand`'s bond orders if given, otherwise via Open Babel geometry perception (reliable for a real, well-resolved pose; not guaranteed for organometallics, covalent inhibitors, or ambiguous protonation/stereochemistry — see `docs/USAGE.md`). Cannot combine with `--crystal-ligand`/`--dock-ligand`. |
| `--reference-ligand` | Only with `--complex`: bond-order/formal-charge template for the complex's own ligand. **Optional** — omit for fully-automatic geometry perception; supply it whenever precise protonation/stereochemistry/tautomer control matters. |
| `--ligand-resname` | Only with `--complex`: override the auto-detected ligand residue — required only when the complex has more than one non-water, non-standard-residue `HETATM` candidate. Also selects which residue gets stripped when auto-extracting the receptor. |
| `--engine {vina,rdock,smina,gnina,autodock4}` | Engine to run. Default: `vina`. (`glide`/`gold` not valid here.) |
| `--exhaustiveness` / `--num-modes` / `--seed` / `--cpu` (or `--threads`) | Vina/Smina/GNINA search controls (rejected for autodock4/rdock). Defaults: 8 / 9 / engine default / auto. |
| `--default-altloc` | Single-character alternate-location code (e.g. `A`) for a receptor with more than one crystallographic conformer on some residues — relayed to Meeko. **Auto-defaults to `A` if omitted** (real occupancy data shows these are typically tied 50/50, logged via a `WARNING` naming every affected residue — never silent); pass this to choose a different one. Vina/Smina/GNINA only. |
| `-o, --output` | Output directory. Default: `validation/`. |
| `--keep-pose-complexes` | Also write one complex PDB per pose to `<output>/complexes/`. |
| `--no-figure` | Skip the overlay figure(s). **On by default otherwise (DD-118):** crystal ligand vs. top-scored pose (`docking_validation_overlay.png`), plus a second figure for the best-RMSD pose if it's a different pose (`_top_scored.png`/`_best_rmsd.png` instead). Publication resolution (3000x2250 px, 300 dpi). Requires PyMOL (`pip install pymol-open-source` or `pip install "dock2md[figure]"`) — if missing, figures are silently skipped (INFO log, never an error); every other output is unaffected. |
| `--overwrite`, `--quiet` | Standard. |

---

## 7. Complex generation — `build`, `batch`

Turn raw docking poses (heavy atoms only) into **chemistry-faithful, MD-ready complexes**. `build` = one; `batch` = a whole folder. Readable engines: `vina` (default), `rdock`, `smina`, `gnina`, `glide`, `autodock4`, `gold`.

```bash
# One complex, using the reference SDF's full chemistry (md mode)
dock2md build -r receptor.pdb -d pose.pdbqt -l reference.sdf -o complexes/ --overwrite

# A whole docking folder → a folder of complexes
dock2md batch -r receptor.pdb -d poses/ -l ligands/ --engine vina -o complexes/ --overwrite

# Auto-discover receptor/docking/ligands from one project root
dock2md batch --project-dir my_project/ -o complexes/ --overwrite
```

**`build`**

| Flag | Description |
|---|---|
| `-r, --receptor` | Receptor PDB/PDBQT. **Required.** |
| `-d, --docking` | A file `--engine` can read. **Two different kinds of input, not one** — pick `--engine` to match which you have: (1) real output from a docking tool (`vina`/`smina`/`gnina`/`autodock4` PDBQT, `rdock`/`gold` SD) — format is dictated by that tool, not by what extension looks reasonable; or (2) `--engine generic` (DD-102) for a pose with NO docking-tool provenance at all — a co-crystallized ligand, a PyMOL/ChimeraX/MOE/Maestro export, an MD snapshot: `.pdb`/`.sdf`/`.mol2`, real chemistry used directly if present, otherwise pair with `-l`. **Required.** |
| `-l, --ligand` | Reference ligand chemistry. Recommended for `md` mode with a docking-tool engine; effectively REQUIRED for `--engine generic` with a `.pdb` pose or a bonds-but-no-hydrogens `.sdf`/`.mol2` pose (both are coordinates-only). |
| `--pose` | Pose selector: `1`, `1-3`, `1,2,4`, `1-3,7`. `--engine generic` supports only pose `1` (no multi-record selection yet). |
| `-o, --output` | Output **directory** (default `.`; created if missing). The complex is written as `<dir>/<identifier>_pose<N>_complex.pdb`. |
| `--ligand-resname` | DD-109: only used with `--engine generic`'s `.pdb` pose path. Default: auto-detect (the complex's one non-water/non-standard-residue/non-BioLiP-artifact HETATM residue, if exactly one exists). Required when detection finds none or more than one candidate. **If the intended ligand is itself in PLIP's `biolip_list`** (e.g. folic acid — both a common crystallization additive elsewhere and a real validation ligand in PDB 1RA2), a bare resname will NOT match it — use the fully-qualified `CHAIN:RESNAME:RESNUM` form instead (e.g. `A:FOL:161`), same override grammar `--autobox-receptor-ligand` uses. |
| `--mode`, `--engine`, `--gnina-score`, `--include-hetatm`, `--overwrite`, `--no-validate`, `--quiet` | See §3. `--engine generic` is valid here and for `batch` only — not `interactions`/`screen`/`rank`/`dock` (a generic pose has no score to rank or gate on). |

**`batch`** (adds folder/auto-discovery inputs)

| Flag | Description |
|---|---|
| `-r, --receptor` | Receptor (auto-discovered from `--project-dir` if omitted). |
| `-d, --docking-dir` | Directory of docking-output files (or generic poses, with `--engine generic`). |
| `-l, --ligand-dir` | **Directory** of reference ligands named `<ID>.sdf`/`<ID>.mol2`, matched to each docking file's identifier (searched recursively). A single file is refused — use `build -l` for one compound. With `--mode md` and no `-l`, each compound's own `<ID>.sdf`/`.mol2` beside its docking file (what `dock` writes) is used (DD-263). |
| `--project-dir` | Root to auto-discover receptor / docking / ligand dirs from. |
| `-o, --output` | Output **directory** (required). |
| *(shared)* | `--pose`, `--mode`, `--engine`, `--gnina-score`, `--include-hetatm`, `--overwrite`, `--no-validate`, `--quiet`. |

`batch` prints `batch: N of M job(s) built (S skipped, F failed)` and lists
each skipped or failed file with its reason. It exits **1** when it builds
no complex at all (DD-263, DD-278) and 0 when it builds at least one,
including a partial build.

---

## 7a. Restoring chemistry on an existing complex — `prepare-complex`

For a different starting point than `build`/`batch`: you already have a **complete protein-ligand complex** with a correct binding pose (a real co-crystal structure, a manually built model, another tool's output) and just need chemically complete ligand chemistry (bond order, aromaticity, explicit hydrogens) restored from a reference ligand — no docking engine, no pose reconstruction. Uses RDKit's template-based bond-order assignment (the same mechanism `dock2md md run`'s complex mode already relies on internally) — **not** `build`'s `AtomMapper` reconciliation, and it does not invoke or require a docking engine (DD-104).

```bash
dock2md prepare-complex \
    -c complex.pdb \
    -l reference_ligand.sdf \
    -o prepared_complex.pdb
```

| Flag | Description |
|---|---|
| `-c, --complex` | Existing protein-ligand complex PDB (protein + ligand in one file). **Required.** |
| `-l, --reference-ligand` | Chemically complete reference ligand (SDF) — same compound as the complex's own ligand, supplies bond orders/formal charges. **Required.** |
| `-o, --output` | Path to write the prepared, MD-standard complex PDB. **Required.** |
| `--ligand-resname` | The complex's ligand residue name. Default: auto-detected (DD-105) — the complex's one non-water, non-standard-residue `HETATM` residue, if exactly one exists (waters/amino acids/common metals/cofactors excluded automatically); prints e.g. `Detected ligand residue: JZ4 (chain A, residue 167)`. Required when detection finds none or more than one candidate (the error lists them), or when the ligand is written as plain `ATOM` records instead of `HETATM` (e.g. a CHARMM-GUI PDB Reader export, which detection does not scan for). |

---

## 7b. Building the biological assembly — `expand-assembly`

An asymmetric unit is not always the biological unit. When the biological unit is load-bearing — an active site at a **protomer interface**, an obligate oligomer — building from the deposited asymmetric unit produces a *different system*, and every downstream number is then computed faithfully on the wrong model. This command applies a structure's own `REMARK 350` BIOMT operators to build the assembly, gives every generated copy a **unique chain ID**, and keeps only the chains you name (DD-203).

Feed it the **plain deposited entry**, not a downloaded `-assembly` / `.pdb1` file. Those are already expanded and reuse one chain ID across every copy, so a `CHAIN:RESNAME:RESNUM` selector would match several different residues; `dock2md` refuses them for exactly that reason, and this command exists so the correct system can be built without relaxing that refusal.

```bash
# See the chain map a structure produces (keeps everything)
dock2md expand-assembly -r 4N3M.pdb -o assembly.pdb

# Keep just the interfacial dimer
dock2md expand-assembly -r 4N3M.pdb -o dimer.pdb --keep-chains A,B
```

```
Assembly 1 of 4N3M.pdb
  chain map: A = chain A under BIOMT 1, B = chain A under BIOMT 2, ...
  kept: A, B
```

| Flag | Description |
|---|---|
| `-r, --receptor` | Deposited structure. **Required.** |
| `-o, --output` | Path to write the expanded assembly PDB. **Required.** |
| `--keep-chains` | Comma-separated generated chain IDs to keep, e.g. `A,B`. Default: every generated chain. Naming a chain the structure does not produce is an error listing what it does. |
| `--assembly-id` | Which `BIOMOLECULE` to build. Required only when the entry declares more than one — never guessed. |

Two behaviours are deliberate. **Nothing is automatic**: no run expands a structure as a side effect, because a structure silently expanded is as wrong as one silently not. And **chain selection is never inferred** — there is no proximity rule and no interface detection, because which protomers constitute the model is a scientific claim that belongs in the record, made by a person rather than a distance cutoff.

The identity operator keeps the deposited chain IDs, so a selector written against the original entry still resolves afterwards. Every other copy draws the next unused ID from a fixed alphabet, walking operators in ascending BIOMT serial — deterministic, and therefore quotable in a pre-registration. The written file records where each chain came from, including the ones that were **dropped**.

### Declaring the assembly in YAML

The workflow config can assert which assembly the receptor is, and the loader verifies that claim against the file on disk:

```yaml
receptor: dimer.pdb
receptor_assembly:
  assembly_id: "1"      # optional; only needed if the entry declares several
  keep_chains: [A, B]   # required whenever the block is present
```

This is a **declaration, not an instruction** — expansion still happens upstream via `expand-assembly`. What the block adds is a gate: a config that says "chains A and B of assembly 1" while the receptor on disk is a monomer is refused, rather than producing a confident, fully-reported run on the wrong system. `keep_chains` has no default, because a default would turn a scientific choice into an accident.

## 7c. Writing the reconstructed ligand alone — `reconstruct-ligand`

The inverse doorway out of the pipeline: chemistry-aware ligand reconstruction uses Dock2MD's exact `AtomMapper` → `CoordinateTransfer` → `HydrogenOptimizer` (`DD-242`/`DD-479`/`DD-495`) mechanism so what you need is **the ligand by itself** — to hand to an external parameterization service (CGenFF web upload, CHARMM-GUI Ligand Reader, ACPYPE, or outside MD workflows), inspect the restored chemistry, or compare against a conventionally prepared state. Supply either an already-built complex PDB (`-c`) OR a standalone single/multi-pose docking output file (`-d` / `--pose-file`, `DD-504`) without needing a protein receptor. Writes `.sdf` (recommended), `.mol`, or `.pdb` (viewing only).

```bash
# From a complex PDB
dock2md reconstruct-ligand \
    -c complex.pdb -l reference_ligand.sdf \
    -o reconstructed_ligand.sdf --ligand-resname AZ1

# Standalone from a single- or multi-pose docking file (DD-504, no complex PDB required)
dock2md reconstruct-ligand \
    -d docked_poses.pdbqt --pose 2 --engine auto \
    -l reference_ligand.sdf -o reconstructed_pose2.sdf
```

| Flag | Description |
|---|---|
| `-c, --complex` | Complex PDB containing the ligand pose to reconstruct (mutually exclusive with `-d/--docking/--pose-file`). |
| `-d, --docking`, `--pose-file` | Standalone single- or multi-pose docked ligand file (`.pdbqt`, `.sdf/.sd`, `.mol`, `.mol2`, `.pdb`, `.dlg`) supplying pose coordinates directly without needing a receptor complex (`DD-504`). |
| `-l, --reference-ligand` | Chemically complete 3D reference ligand (`.sdf`/`.mol`/`.mol2`/`.pdbqt`) — the chemistry template. **Required.** |
| `-o, --output` | Output ligand path (`.sdf`, `.mol`, or viewing-only `.pdb`). **Required.** |
| `--pose` | Only with `-d/--docking/--pose-file`: 1-based pose index to reconstruct from a multi-pose file (default `1`). |
| `--engine` | Only with `-d/--docking/--pose-file`: docking format parser (`auto`, `vina`, `smina`, `gnina`, `autodock4`, `rdock`, `gold`, `generic`; default `auto`). |
| `--ligand-resname` | Only with `-c/--complex`: ligand residue name in the complex; auto-detected when omitted, same detector as `prepare-complex`. |

The same capability exists as `prepare-complex --write-ligand` — the two share one hydrogen-completion step, so what you parameterize externally cannot drift from what the package would simulate itself. That shared step is deliberate: a benchmark arm whose ligand came from the package and a comparator arm built by hand must not differ in anything but the chemistry under test.

---

## 8. Interaction analysis — `interactions`

Reconstruct each pose and run **PLIP** → `interactions.csv` (+ a companion `.summary.csv`). Complexes are transient unless you keep them. Also supports population-aware pose/score selection (this command reads *finished* docking output, so it can see the whole population).

```bash
# Analyze a docking folder against a reference-ligand folder
dock2md interactions -r receptor.pdb -d poses/ --ligand-dir ligands/ \
  --engine vina -o interactions.csv --overwrite

# Keep only the top 10% by score, keep the reconstructed complexes
dock2md interactions -r receptor.pdb -d poses/ --ligand-dir ligands/ \
  --top-percent 10 --keep-complexes kept_complexes/ -o interactions.csv --overwrite

# Drive from a minimal existing-docking YAML
dock2md interactions --config analyze.yaml --overwrite
```

**Core**

| Flag | Description |
|---|---|
| `--config` | Minimal existing-docking-analysis YAML (receptor/docking/ligand/pose/output/selection). |
| `-r, --receptor` / `-d, --docking` | Receptor; a docking file **or directory**. |
| `-l, --ligand` / `--ligand-dir` | Reference ligand (single) / directory (matched by identifier). |
| `--pose` | Pose expression (`1`, `1-3`, `1,2,4`). |
| `-o, --output` | Master interactions CSV (companion `.summary.csv` written alongside). |
| `--mode` | Only `md` is accepted here (see §3). |
| `--complex-dir DIR` | A directory of already-reconstructed complex PDBs (one file per compound, filename stem = identifier): skips reconstruction, still runs PLIP on each file. An alternative to `--docking`; it cannot be combined with ranking. |
| `--ligand-resname` | With `--complex-dir` only: the ligand's residue name in each file, needed only when a file holds several non-protein residues and detection is ambiguous. |
| `--interactions-csv-input FILE` | An already-finished `interactions.csv` (with its `.summary.csv`): skips reconstruction **and** PLIP, validates it and copies it to `--output`. |
| `--engine`, `--gnina-score`, `--include-hetatm`, `--no-validate` | See §3. |

**Scores & selection**

| Flag | Description |
|---|---|
| `--score-cutoff` (or `--score-threshold`) | Keep `score ≤ cutoff` (mutually exclusive with the two below). |
| `--top-percent` | Keep the best *percent* by score. |
| `--top-n` | Keep exactly the best N. |
| `--selection-unit {compound,pose}` | Whether selection ranks whole compounds (default) or individual poses. |
| `--scores-input` / `--scores-output` | Precomputed score manifest in / provenance audit CSV out. |

**Identity & retention**

| Flag | Description |
|---|---|
| `--fetch-pubchem` | Allow PubChem lookup when a docking filename carries an explicit CID marker. |
| `--identifier-source {auto,pubchem}` | `pubchem` treats a bare numeric identifier as a CID. |
| `--keep-complexes DIR` / `--keep-plip-output DIR` | Persist reconstructed complexes / PLIP artifacts. |
| `--run-manifest FILE` | Write a structured provenance JSON. |
| `--overwrite`, `--quiet` | Standard. |

---

## 9. Fingerprinting — `fingerprint`

Convert a finished `interactions.csv` (+ its `.summary.csv`) into residue-level **interaction fingerprints**. No re-docking/PLIP. Three consistent output forms plus reference-retention screening.

```bash
# Sparse fingerprints + dense ML matrix
dock2md fingerprint -i interactions.csv -s interactions.summary.csv \
  -o fingerprints.csv --matrix feature_matrix.csv --overwrite

# Compare everything to a reference compound (Jaccard) + retention screening
dock2md fingerprint -i interactions.csv -s interactions.summary.csv \
  -o fingerprints.csv --reference-id CHEMBL25 --reference-pose 1 \
  --comparison comparison.csv --screening screening.csv --overwrite

# Restrict the feature universe to key residues, require a specific contact
dock2md fingerprint -i interactions.csv -s interactions.summary.csv -o fp.csv \
  --residues A:PHE295 A:TRP286 --require-features A:PHE295:hydrogen_bond \
  --reference-id REF --reference-pose 1 --screening screen.csv --overwrite
```

**Inputs / core outputs**

| Flag | Description |
|---|---|
| `-i, --interactions` / `-s, --summary` | The interactions CSV and its companion summary CSV. **Required.** |
| `-o, --output` | Sparse fingerprint CSV. **Required.** |
| `--matrix` | Dense binary (0/1) feature-matrix CSV (ML-ready). |
| `--reference-id` / `--reference-pose` | Select the reference compound/pose (needed for comparison/screening). |
| `--comparison` | Jaccard-similarity-to-reference CSV. |
| `--pairwise` | All-vs-all similarity matrix (O(n²), opt-in). |
| `--screening` / `--retention-detail` | Compact / detailed reference-retention CSV. |
| `--summary-bundle DIR` | Study-agnostic prevalence bundle (feature/residue/interaction-type). |
| `--run-manifest` | Provenance JSON. |

**Feature-universe filters**

| Flag | Description |
|---|---|
| `--interaction-types …` / `--exclude-interaction-types …` | Restrict / exclude interaction types (e.g. `hydrogen_bond pi_stacking`). |
| `--residues …` / `--exclude-residues …` | Restrict / exclude residues (e.g. `A:PHE295`). |
| `--require-features …` + `--require-mode {all,any}` | Feature(s) a fingerprint must retain (only affects `--screening`/`--retention-detail`). |
| `--feature-schema-output` / `--feature-schema-input` | Freeze / reuse a fixed feature vocabulary across datasets (stable columns). |
| `--overwrite`, `--quiet` | Standard. |

---

## 9a. Curated interaction profile — `profile-template`

Generate a starter **curated interaction profile** CSV from a structure you already trust, for use as the `profile_csv:` reference of `interaction_similarity`. A curated profile declares the interactions a candidate **should** form — authored intent — rather than inheriting whatever contacts one real ligand happens to make.

Runs the same PLIP pipeline as `dock2md interactions` (no second interaction model), then writes each detected contact as a profile row. **The output is a starting point, not an answer:** delete rows you do not want to require, and add rows for interactions the reference ligand does not make but a better candidate should.

```bash
# From a receptor + a docking pose
dock2md profile-template -r receptor.pdb -d poses.sdf -l reference.sdf \
  -o interaction_profile.csv --overwrite

# From an already-built complex (co-crystal) — no receptor needed
dock2md profile-template -c cocrystal.pdb -o interaction_profile.csv --overwrite
```

**Inputs / outputs**

| Flag | Description |
|---|---|
| `-r, --receptor` | Receptor PDB. Required with `--docking`; not needed with `--complex`. |
| `-d, --docking` | A single docking-output pose **file**. Mutually exclusive with `--complex`. |
| `-c, --complex` | An already-built protein-ligand complex PDB — skips reconstruction, runs PLIP directly. Mutually exclusive with `--docking`. |
| `-l, --ligand` | Reference ligand (SDF/MOL2) supplying trustworthy chemistry for receptor+docking mode. |
| `--pose` | Pose number to analyze (receptor+docking mode). |
| `--mode {auto,md,visualization}` | Reconstruction mode; `md` (default) is reference-ligand-based. |
| `--engine {vina,rdock,smina,gnina,glide,autodock4,gold,generic}` | Docking engine that produced the pose. |
| `--include-hetatm` | Keep HETATM records from the receptor. |
| `-o, --output` | Profile CSV to write. **Required.** |
| `--overwrite`, `--quiet` | Standard. |

**Using the result**

```yaml
ranking:
  metrics:
    interaction_similarity:
      weight: 0.40
      reference_compound:
        profile_csv: interaction_profile.csv
```

Scored by **coverage** (how many declared interactions the candidate forms), not Jaccard — extras are neither rewarded nor punished. `profile_csv` is standalone and cannot be combined with `pose:` or `interactions_csv:`.

Optional `distance` / `angle` columns turn a row from "this contact must be present" into "present **and** within this range" — write `<=3.2`, `<3.2`, `>=140`, `>2.5`, or a range `2.7-3.1`; blank, or no column at all, means presence only. Bands are acceptance criteria, not measurements. Combinations that could never be satisfied (an angle on an interaction type that records none, a distance on `hydrophobic`, a band beyond PLIP's detection range) are refused when the config is read, not after a screen has run.

Layout is free — padding, blank lines, `#` comments above or below the rows, row order and case never change the meaning. See **Declaring the interactions you want** in `docs/USAGE.md` for the full treatment.

---

## 10. Ranking — `rank`

Rank compounds from a finished `interactions.csv` → `final_ranking.csv`, using the **same** ranking engine as `run`. Because it reads finished analysis, you can **re-rank with new criteria without re-docking**.

`final_ranking.csv` is always **exactly one row per compound** (DD-186): on a multi-pose `interactions.csv`, each compound's poses are reduced to one representative via the same `primary_metric`-based selection `run` already uses, before ranking. Nothing is silently discarded — pass `--pose-level-ranking-csv` to also write the unreduced ranking (every pose that has its own row in the summary CSV, independently ranked, one row per compound+pose) as a separate file. `interactions --pose 1-N` and `screen` write a summary row per pose; a `run` with `poses_per_compound` above 1 writes one per compound (the representative pose), so on its output the pose-level file has one row per compound.

```bash
# Inline: rank by score + ligand efficiency, rank-sum
dock2md rank --interactions interactions.csv -o final_ranking.csv \
  --strategy rank_sum \
  --metric docking_score --metric docking_score_per_heavy_atom \
  --primary-metric docking_score --overwrite

# Re-rank the same data with different criteria (cheap)
dock2md rank --interactions interactions.csv -o ranking_v2.csv \
  --strategy single --metric docking_score --overwrite

# From a YAML ranking: section
dock2md rank --config workflow.yaml --overwrite
```

| Flag | Description |
|---|---|
| `--config` | YAML supplying paths + a `ranking:` section (same grammar as `run`). |
| `--interactions` | `interactions.csv` to rank (companion `.summary.csv` found automatically). Required unless `--config`. |
| `--summary` | Override the companion summary path. |
| `-o, --output` | Output `final_ranking.csv`. Required unless `--config`. |
| `--pose-level-ranking-csv` | DD-186: also write the pose-level ranking (every pose that has its own summary row, independently ranked; one row per compound on the output of a multi-pose `run`) to this path. Omit to skip it entirely — `final_ranking.csv` alone is always produced, always one row per compound. |
| `--strategy {lexicographic,rank_sum,single,weighted_rank_sum}` | Ranking strategy (multi-metric strategies need ≥2 `--metric`). |
| `--metric` | A ranking metric (repeatable): e.g. `docking_score`, `docking_score_per_heavy_atom`, key-contact / fingerprint-similarity / GNINA CNN metrics. |
| `--primary-metric` | Representative-pose selector (default: `docking_score`). |
| `--engine {vina,rdock,smina,gnina,glide,autodock4,gold}` | Engine that produced the scores (gates the GNINA-only metrics; score direction is read from each compound's persisted `score_direction`). |
| `--receptor` | Needed only when a metric references residues/key contacts. |
| `--overwrite`, `--quiet` | Standard. |

---

## 11. Retention screening — `screen`

One command that runs `interactions` **and** `fingerprint` against an existing docking set and compares every compound to one **reference**. Writes a fixed bundle into one directory: `interactions.csv`, `interactions.summary.csv`, `fingerprints.csv`, `comparison.csv`, `screening.csv`, `retention_detail.csv`.

```bash
dock2md screen -r receptor.pdb -d poses/ --ligand-dir ligands/ \
  --engine vina --reference-id CHEMBL25 --reference-pose 1 \
  -o screen_out/ --overwrite
```

`screen` accepts the union of the `interactions` inputs (receptor/docking/ligand/pose/engine/scores/selection/pubchem — §8) and the `fingerprint` filters (interaction-types/residues/require-features/feature-schema — §9), plus:

| Flag | Description |
|---|---|
| `--reference-id` / `--reference-pose` | Reference compound/pose (**required** — never auto-selected). |
| `-o, --output` | Output **directory** for the bundle. |
| `--keep-complexes` / `--keep-plip-output` | Persist complexes / PLIP artifacts under `<output>/`. |
| `--summary-bundle` / `--feature-schema-output` / `--run-manifest` | Write the extra analysis bundle / feature schema / provenance under `<output>/`. |

---

## 12. Full fused pipeline — `run`

The virtual-screen command: ligand prep → engine → score gate → reconstruction → PLIP → `interactions.csv`, streamed one ligand at a time; add a `ranking:` section for `final_ranking.csv`. One ligand's failure never aborts the run. Runnable engines only (`glide`/`gold` not supported here).

```bash
# From a YAML (the usual way — filtering, box, gate, ranking all in one file)
dock2md run --config workflow.yaml -o interactions.csv --overwrite

# Inline, no YAML
dock2md run -r receptor.pdb --ligands library.sdf \
  --autobox-ligand crystal_ligand.sdf --score-threshold -7 \
  -o interactions.csv --overwrite

# Resume an interrupted large-library run
dock2md run --config workflow.yaml -o interactions.csv --resume
```

`run` takes the **same** inputs/box/engine/prep flags as [`dock`](#5-docking--dock) (`-r`, `--ligands`, `--smiles-column`, box/autobox, `--engine`, `--score-threshold`, `--n-conformers`, …), plus:

| Flag | Description |
|---|---|
| `-o, --output` | Master interactions CSV (companion `.summary.csv` alongside). |
| `--keep-complexes [DIR]` / `--no-keep-complexes` | Persist reconstructed complexes, one file each in one folder (needed to feed `md run` later). Bare flag: `<results dir>/complexes/`. |
| `--keep-raw-docking-output [DIR]` / `--no-keep-raw-docking-output` | Persist raw docking poses in one folder (bare: `poses/`). |
| `--keep-ligand-structures [DIR]` / `--no-keep-ligand-structures` | Persist each docked ligand's 3-D SDF (bare: `ligands/`). On by default when poses or complexes are kept: a pose cannot be re-analysed without it. |
| `--keep-prepared-inputs [DIR]` / `--no-keep-prepared-inputs` | Persist what each ligand was docked from (bare: `docking_inputs/`) and the prepared receptor (in the results folder). |
| `--resume [auto\|always\|never]` | How to treat an interrupted run at the same outputs. `auto` (default) continues it, or starts fresh if nothing was written yet; `always` (what the bare flag means) requires something to continue; `never` ignores checkpoints. Completed compounds are skipped, and a run that finished is never treated as a checkpoint. |

**Running somewhere else.** `--execution PROFILE.yaml` runs the workflow where an execution profile says (a remote host, a scheduler). `--execution-dry-run` prints the resolved plan (workspace, upload and download filters, the exact command, the generated job script) and exits without connecting to anything or running the workflow; use it to debug a cluster profile without spending a queue slot. `--detach` submits the run and exits, printing the job id and workspace; results are **not** retrieved automatically, so fetch them once the job finishes. `--execution-dry-run` and `--detach` both require `--execution`, and `--execution` requires a workflow file (`--config`). `md run` takes the same three flags.

**Large-library controls** are available in the YAML and on the CLI: `execution: {workers: N, resume: auto|always|never}` (CLI: `--workers N`, `--resume [auto|always|never]`), `--poses-per-compound N`, `--overwrite` and `--overwrite-manifest`. Beyond those, set per-engine binary overrides, `docking: {exhaustiveness: N, num_modes: N, timeout: …}`, and the upstream `property_filter:` / `admet_prediction:` sections. Start from `dock2md init --template standard` to see them all.

---

## 12a. Checking a workflow or MD config — `validate-config`

Checks a `run --config` YAML **without running the workflow**. It never docks.

```bash
dock2md validate-config workflow.yaml
```

Two tiers, reported together: (1) the same PLIP-free validation `run --config` does at load time — schema, strategy/metric compatibility, weights, GNINA-only metrics, output-path collisions, receptor-residue resolution; (2) if that passes **and** a `reference_compound.pose` reference is configured, one real PLIP call against that pose, proving it resolves to a non-empty fingerprint. `run` and `interactions --config` call the same tier-2 function automatically before docking and cache the result, so a normal run never pays for it twice — this command is for checking a config on its own.

| Flag | Description |
|---|---|
| `config` | The workflow, MD, MD-batch or existing-docking YAML to check. **Required.** |
| `--kind` | `auto` (default), `workflow`, `md`, `md-batch` or `interactions`. `auto` decides from the top-level keys and refuses if they fit more than one kind or none. |
| `--quiet` | Suppress INFO-level messages. |

An **MD YAML** (`md run --config`) gets the same load-time check `md run` makes first: every section's keys, types, input files, force-field and engine compatibility, and analysis capability names. Nothing is built or run. Since DD-249 this catches a misspelt `protocol:` key, which used to be dropped silently.

```bash
dock2md validate-config md_standard.yaml
```

An **MD-batch YAML** (`md batch`) is checked the way `md batch` reads it: the document, the shared `md_setup`, and every item it would run, so a bad value in the second run of a `parameter_sweep` is reported as `item #2 'name': ...` before any item starts. An **existing-docking YAML** (`interactions --config`, `--kind interactions`) is checked with the loader that command uses. The filtering, ChEMBL and execution-profile YAML have no kind here; `auto` names them as such and says which command checks them when it reads them.

---

## 12b. Checking the install — `doctor`

```bash
dock2md doctor
dock2md doctor --profile docking
```

Read-only: reports OK or MISSING for each Python package and external binary Dock2MD can use (a few rows report another state, such as BROKEN for a package shadowed by a PyPI wheel, or DIFFERS for an Open Babel backend of another version), with a fix hint for each missing one. It installs nothing.

| Flag | Description |
|---|---|
| `--verbose` | Show the fix hint for every check, not only the missing ones. |
| `--profile {all,docking,md-gromacs,md-openmm}` | Check only what one install profile needs; the exit code then ignores everything else. `all` (default) checks every tool and exits 1 if any is missing, so a complete single-profile install exits 1 under it by design. |

---

## 13. Compare two complexes — `compare`

Heavy-atom **ligand RMSD** between two finished complex PDBs (e.g. Dock2MD's output vs. another pipeline's, or a docked vs. crystal complex). The ligand residue is auto-detected in each.

```bash
dock2md compare reference_complex.pdb target_complex.pdb
```

| Argument | Description |
|---|---|
| `reference` | Reference complex PDB. |
| `target` | Target complex PDB. |

---

## 14. Molecular dynamics — `md run`

Take a complex (or apo protein) through a real MD run — parameterization → system prep → EM/NVT/NPT/production → analysis (RMSD/RMSF/Rg/SASA, PLIP interaction persistence) → manifest + report. Two engines: **GROMACS** or **OpenMM**.

**Quick MD CLI** (no YAML needed for a standard complex run):

```bash
# GAFF2, fully automated, 100 ns
dock2md md run --complex complex.pdb --ligand reference.sdf \
  --forcefield gaff2 --time 100 --workspace run_out/

# OpenFF (Sage), on the OpenMM engine
dock2md md run --complex complex.pdb --ligand reference.sdf \
  --forcefield openff --engine openmm --workspace run_out/

# CHARMM36 / CGenFF (needs your own CGenFF web-service output)
dock2md md run --complex complex.pdb --ligand reference.sdf \
  --forcefield charmm36 --str ligand.str --mol2 ligand.mol2 --ff-dir charmm36-ff/ \
  --workspace run_out/

# Full control (apo runs, per-analysis selection, CHARMM-via-CHARMM-GUI) → YAML
dock2md md run project.yaml
```

**Quick MD CLI flags**

| Flag | Description |
|---|---|
| `config` (positional) | MD workflow YAML. Omit it to use the Quick CLI flags below. |
| `--complex` | Receptor+ligand complex PDB (required if no `config`). |
| `--ligand` | Ligand reference chemistry (bond orders/charges) — the SDF you docked from. |
| `--forcefield {charmm36,gaff2,openff}` | `gaff2` (default, automated), `charmm36` (needs `--str/--mol2/--ff-dir`), `openff` (automated, optional `--offxml`). |
| `--str` / `--mol2` / `--ff-dir` | CGenFF `.str` / `.mol2` / local CHARMM36+CGenFF GROMACS force-field dir (charmm36 only). |
| `--offxml` | SMIRNOFF force-field id (openff only), e.g. `openff-2.2.0.offxml`. |
| `--identifier` | GROMACS-safe compound name (default `LIG`). |
| `--time` | Production length, ns (default `10.0`). |
| `--temperature` | Temperature, K (default `300.0`). |
| `--workspace` | Output directory. |

**Engine / execution**

| Flag | Description |
|---|---|
| `--engine {gromacs,openmm}` | Simulation engine (default `gromacs`). On OpenMM: GAFF2/OpenFF via the Quick CLI; `--forcefield charmm36` is **refused** — CHARMM on OpenMM needs a CHARMM-GUI project directory via YAML (see the [matrix](#16-engine--force-field-support-matrices)). |
| `--gmx-bin` | Explicit `gmx` binary path (GROMACS). |
| `--threads` / `--nt` | GROMACS mdrun `-nt` thread count (`--nt` is the deprecated alias). Omit to let mdrun choose. |
| `--device {auto,cpu,gpu}` | Device preference (default `auto`). `gpu` requires a GPU-capable GROMACS build; OpenMM uses its own GPU platforms. |
| `--resume` | Resume an interrupted run against the same workspace; completed stages (em/nvt/npt/production) are skipped, and a mid-stage interruption continues from its own checkpoint. |

> **Apo (protein-only) runs and per-analysis selection require a YAML config** (`system.mode: apo`) — use `dock2md md init --template apo`. In apo mode there's no ligand parameterization, and ligand-dependent analyses (SASA, interaction persistence) are automatically dropped.

**Extending a completed simulation — `md extend`:**

```bash
dock2md md extend +50                              # add 50 ns in current directory
dock2md md extend +50 run_out/                     # add 50 ns to run_out/
dock2md md extend --to 100 run_out/                # extend to 100 ns total
dock2md md extend +50 --replicas 1,3 multi_out/    # extend selected replicas
dock2md md extend --resume run_out/                # finish an interrupted extension
dock2md md extend +50 --export-handoff handoff/ run_out/  # standalone HPC/Colab bundle
```

Extends completed GROMACS (Protocol v1 and v2) and OpenMM runs in place without re-equilibrating, backs up checkpoints before appending, leaves `sim/<stage>.mdp` and `md.ledger.run_provenance.json` byte-for-byte untouched, atomically re-runs trajectory analysis, and records every continuation leg in `md.extensions.json`, `sim/CONTINUATION.json`, `run_manifest.json`, and `PROVENANCE.md` (DD-512). Bare unsigned durations (`dock2md md extend 50`) are refused with a hint (`+50` / `--by 50` vs `--to 100`).

| Flag | Description |
|---|---|
| `[+NS] [WORKSPACE]` | Optional `+NS` additive duration and/or workspace path (defaults to `.`; also works inside `sim/`, on multi-replica roots, or on `md batch` roots). |
| `--by NS` / `--to NS` | Explicit additive nanoseconds (`--by`) or target total nanoseconds (`--to`). |
| `--resume` | Continue an interrupted or failed extension leg from its checkpoint. |
| `--replicas LIST` / `--items LIST` | Select specific replicas (`1,3`) or batch items to extend. |
| `--no-analyze` / `--analyze-only` | Skip re-analysis after extending, or re-run analysis/manifest/provenance only. |
| `--dry-run` / `--print-commands` | Preview target length and exact manual commands without modifying files. |
| `--export-handoff DIR` | Copy minimal continuation files + `CONTINUATION.json` + standalone `extend_manual.sh` / `extend_manual.py` + `EXTEND_README.md` into `DIR`. |
| `--device {auto,cpu,gpu}` / `--threads` / `--gmx-bin` / `--quiet` | Execution preferences matching `md run`. |

**Checking a run without touching it — `md progress`:**

```bash
dock2md md progress run_out/
```

Read-only and out-of-process by design (DD-069 amendment): it reads the workspace's own `sim/*.log` and `sim/*.mdp` files to report the currently active stage, its progress, and an ETA (GROMACS runs only; an OpenMM workspace is refused) — for a live *or* completed run. It never writes anything and never attaches to the running simulation, so it is always safe on a multi-day campaign.

**Preparing without simulating — `md prepare`:**

```bash
dock2md md prepare --complex complex.pdb --ligand ligand.sdf --forcefield gaff2 --workspace prepared/
```

Runs the same parameterization, pre-solvation steric overlap check (`DD-498`, refusing ligand–protein heavy-atom distances `< 0.75` of the vdW-radius sum, `STERIC_CLASH_VDW_RATIO = 0.75`), topology merge, solvation and neutralization as `md run`, then stops: no execution plan, no `mdrun`, no analysis. Writes `prepared.json` (`schema: dd324-v2`, `DD-499`) recording `dock2md_version`, parameterization backend tool version, `source_inputs` SHA-256 digests, and `command_line`. Non-metal receptor heteroatoms follow `heteroatoms: {policy: strip|refuse}` in YAML (`strip` default with logging, `DD-475`). Takes the same inputs as `md run` (a YAML, or the Quick MD flags `--complex`, `--ligand`, `--forcefield {charmm36,gaff2,openff}`, `--str`/`--mol2`/`--ff-dir` for CHARMM36, `--offxml` for OpenFF, `--identifier`, `--ligand-resname`) plus `--workspace`, `--engine {gromacs,openmm}`, `--gmx-bin` and `--quiet`. Apo (protein-only) is supported.

**`md progress` options.** `--v2` forces Protocol v2 stage-name detection (by default it tries v2's stage names, then v1's). `--pid PID` checks that an `mdrun` or `dock2md` process is alive (a standard-library check; omit it to skip).

**Plotting existing results — `md plot`:**

```bash
dock2md md plot run_a/analysis/rmsd.csv run_b/analysis/rmsd.csv --out comparison/
dock2md md plot --series run_a/rmsd.csv=wild-type --series run_b/rmsd.csv=mutant --out comparison/ --figure png
```

Writes the same comparison figure `md batch` uses, from CSVs you already have, one series per file.

| Flag | Description |
|---|---|
| `files` | Analysis CSV(s) to plot; each is one series, labelled by file name. |
| `--series FILE=LABEL` | Add one labelled series (repeatable). `=` separates file from label, not `:`, which collides with Windows drive paths. |
| `--label LABEL` | Series label, for a single input file or series only. |
| `--config FILE` | A `{metric, plots: [{label, file}, ...]}` YAML for larger comparisons. |
| `--metric {ligand_rmsd,radius_of_gyration,rmsd,rmsf,sasa}` | Force the metric instead of inferring it from the file name; required for unrecognized names. |
| `--out DIR` (or `-o` / `--output`) | Output directory for the comparison CSV and figure files (required). |
| `--figure FORMATS` | Comma-separated formats: `tiff`, `svg`, `png` (default `tiff,svg`). |

**Several simulations from one file — `md batch`:**

```bash
dock2md md batch md_batch.yaml
```

`md run` describes and runs ONE simulation; `md batch` decides WHICH
simulations to run, in what order, and what to do if one fails. The batch
file never carries simulation science (no force field, temperature or
timestep) — that stays in the MD setup file(s) it points at. Exactly one
of `multiple_ligands` / `parameter_sweep` / `custom_per_run_settings`
(deriving items from one shared `md_setup:` file with per-item overrides)
or `multiple_simulations` (independent, already-complete setup files) must
be `enabled: true`. Each item runs into its own isolated `item_NN/`
workspace; completion is recorded in that item's `run_manifest.json`.

| Flag | Description |
|---|---|
| `config` | Batch specification YAML (see `templates/md_batch.yaml`). |
| `--workspace-root` | Override the batch output root. Default: `<md_batch.yaml dir>/batch_output`. |
| `--resume` | Skip completed items, continue interrupted ones. |
| `--on-failure {stop,continue}` | Override the file's `on_failure` policy (default from the file). |
| `--device {auto,cpu,gpu}` | Device preference (default `auto`). |

Strictly sequential — there is no parallelism. `md plot` turns existing
analysis CSVs into comparison figures without re-running anything.

---

## 14a. Model-ready dataset export — `export-dataset`

Join an already-finished `interactions.csv` (+ companion `.summary.csv` and, when present, `.coordinates.csv`), optional activity/decoy CSVs, optional shared feature schema, and optional MD runs into one reproducible, checksum-verified bundle (`compounds.csv`, `features_binary.csv`, `features_quality.csv`, `feature_schema.csv`, `dataset_manifest.json`, `DATASET_CARD.md`, and optional `pharmacophore_points.csv` / `md_occupancy.csv` / `features_md_occupancy.csv` / `md_runs_resolved.csv`). `dataset_manifest.json` records `labels.id_column` as a string, per-role mapping (`{"actives": ..., "inactives": ...}`) when auto-detection resolves different columns, or `null` when no labels are given. Does not re-run docking or PLIP, and does not train or select a model.

```bash
dock2md export-dataset -i output/interactions.csv -o output/model_dataset \
  --actives chembl_output/CHEMBL220_chembl_metadata.csv \
  --inactives chembl_output/CHEMBL220_chembl_inactives_metadata.csv
```

Or run end-to-end from a YAML project template (docking → optional MD on top poses → bundle export):

```bash
dock2md export-dataset --write-template model_dataset.yaml
dock2md validate-config model_dataset.yaml
dock2md export-dataset --config model_dataset.yaml
```

| Flag | Description |
|---|---|
| `-i FILE`, `--interactions FILE` | Path to `interactions.csv` (required on CLI or in `--config`). Reads sibling `<name>.summary.csv` and optional `<name>.coordinates.csv`. |
| `-o DIR`, `--output DIR` | Output directory for the bundle (required on CLI or in `--config`). |
| `--config FILE` | Run from a `model_dataset.yaml` v2 project file (`--overwrite` and `--quiet` only) or a v1 `export_dataset.yaml` file (CLI flags override file values). |
| `--write-template PATH` | Write a copy of the shipped `model_dataset.yaml` template to `PATH` and exit. Use `--overwrite` to replace an existing file. |
| `--actives FILE` | CSV of active compounds (`*_chembl_metadata.csv` or custom CSV). Joined on identifier (`molecule_chembl_id`, `identifier`, or `--label-id-column`). |
| `--inactives FILE` | CSV of inactive compounds (`*_chembl_inactives_metadata.csv` or custom CSV). Compounds appearing in both files are labelled `conflict`. |
| `--label-id-column COL` | Column name holding compound identifiers in `--actives` / `--inactives` (default: auto-detect `molecule_chembl_id`, then `identifier`). |
| `--feature-schema-input FILE` | Align matrix columns to an existing `feature_schema.csv` (e.g. from a training export or another docking engine). Missing schema features become zero columns; observed features outside the schema are omitted and listed in `dataset_manifest.json`. |
| `--md-runs PATH` | Join MD interaction occupancy from a `identifier,pose,workspace` CSV or an `md batch` output folder (matched by input complex SHA-256). Writes `md_occupancy.csv` and `features_md_occupancy.csv`. |
| `--pharmacophore` | *(Experimental; DD-424/EV-BENCH-272)* Also write `pharmacophore.json` (Pharmit session query from pose 1) and `pharmacophore_features.csv`. Requires `interactions.coordinates.csv`; `model_dataset.yaml` ships `pharmacophore: false` by default. |
| `--pharmacophore-min-support X` | Minimum fraction in `(0, 1]` of population compounds sharing a feature to include in `pharmacophore.json` (default `0.5`). |
| `--pharmacophore-max-enabled N` | Maximum best-supported query features switched on in `pharmacophore.json` (default `5`). |
| `--overwrite` | Replace existing bundle files (or re-dock when combined with `model_dataset.yaml`). |
| `--quiet` | Suppress INFO log lines; warnings and errors remain visible. |

> `export-dataset` is a deterministic data-preparation engine with input SHA-256 manifests and scaffold/split caveats (`DATASET_CARD.md`). Whether exported features improve downstream predictive performance depends on the target, pose quality, and modelling design (on AChE, `EV-BENCH-265` found no gain over ligand-only ECFP4).

---

## 15. End-to-end recipes

**A. Staged virtual screen (full control, each stage inspectable):**

```bash
dock2md dock         -r receptor.pdb --ligands library.sdf \
                     --autobox-ligand ref.sdf --score-threshold -7 -o poses/ --overwrite
dock2md batch        -r receptor.pdb -d poses/ -l ligands/ -o complexes/ --overwrite
dock2md interactions -r receptor.pdb -d poses/ --ligand-dir ligands/ -o interactions.csv --overwrite
dock2md rank         --interactions interactions.csv -o final_ranking.csv \
                     --strategy rank_sum --metric docking_score --metric docking_score_per_heavy_atom --overwrite
```

**B. Same thing in one command:**

```bash
dock2md run --config workflow.yaml -o interactions.csv --keep-complexes complexes/ --overwrite
```

**C. Start from docking you already have (skip docking):**

```bash
dock2md interactions -r receptor.pdb -d existing_poses/ --ligand-dir ligands/ \
  --engine glide -o interactions.csv --overwrite          # e.g. Glide output
dock2md rank --interactions interactions.csv -o final_ranking.csv --strategy single --metric docking_score --overwrite
```

**D. Validate the protocol before trusting the screen:**

```bash
# From a downloaded crystal complex — receptor + ligand chemistry both automatic
dock2md validate-docking --complex complex.pdb -o validation/ --overwrite

# Or fully explicit (cross-docking, or a pre-split receptor/ligand pair)
dock2md validate-docking --receptor receptor.pdb \
  --crystal-ligand native.sdf --dock-ligand native.sdf -o validation/ --overwrite
```

**E. Simulate the top hit:**

```bash
# build its complex (if you didn't --keep-complexes), then run MD
dock2md build -r receptor.pdb -d poses/tophit.pdbqt -l ligands/tophit.sdf -o complexes/ --overwrite
dock2md md run --complex complexes/tophit_pose1_complex.pdb --ligand ligands/tophit.sdf --forcefield gaff2 --time 100 --workspace md_tophit/
```

---

## 16. Engine & force-field support matrices

**Docking engines** — which commands can *run* vs *read* each:

| Engine | `dock` / `run` / `validate-docking` (execute) | `build` / `batch` / `interactions` / `screen` / `rank` (read output) |
|---|:---:|:---:|
| AutoDock Vina | ✅ | ✅ |
| AutoDock4 | ✅ | ✅ |
| Smina | ✅ | ✅ |
| GNINA | ✅ | ✅ |
| rDock / RxDock | ✅ | ✅ |
| Schrödinger Glide | ❌ (commercial) | ✅ read-only |
| CCDC GOLD | ❌ (commercial) | ✅ read-only |

**MD engines × force fields** (`md run`):

| Force field | GROMACS engine | OpenMM engine |
|---|:---:|:---:|
| AMBER / GAFF2 | ✅ (ACPYPE) | ✅ (openmmforcefields) |
| OpenFF (Sage) | ✅ | ✅ |
| CHARMM36 / CGenFF *(`--str`/`--mol2`/`--ff-dir`)* | ✅ | ❌ (refused) |
| CHARMM via a **CHARMM-GUI project directory** *(YAML only)* | ✅ (complex mode, requires `force_field.ff_dir`) | ✅ (complex mode) |

- Quick MD CLI `--forcefield` values: `gaff2`, `charmm36`, `openff`. The YAML `force_field.family` values are `GAFF2`, `OpenFF`, `CGenFF`, and `CHARMM` (CHARMM-GUI).
- Each force field targets the engine where its parameterization path is authoritative; Dock2MD refuses a mismatched pairing with a clear message rather than guessing.

---

*Generated for the current Dock2MD CLI. `dock2md <command> --help` is always authoritative for your installed version. For the full scientific rationale and YAML schema details, see `docs/USAGE.md` and the templates from `dock2md init --template standard` / `dock2md md init --template standard`.*
