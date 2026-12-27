# Dock2MD features

What Dock2MD can do, how mature each capability is, and where the evidence for it lives. This is the feature inventory for the whole package; `docs/MD_FEATURE_INVENTORY.md` is the detailed inventory of the MD subsystem, and `docs/USAGE.md` and `Dock2MD Command Reference.md` document every command and flag. The live `dock2md --help` is the authority on the command surface (23 top-level commands).

**How to read the status column.**

- **Stable** — implemented, covered by tests, and used in the project's own validation or examples.
- **Experimental** — implemented, but its evidence is limited or its behaviour may change; read the note before relying on it.
- **Read-only** — Dock2MD parses this program's output but cannot run the program.
- **Evidence** — a design decision (`DD-n`, `docs/DESIGN_DECISIONS.md`) or an evidence-ledger entry (`EV-…`, `docs/EVIDENCE_LEDGER.md`). A capability with no evidence id is exercised by tests only. Evidence is never a claim of general correctness: each ledger entry states its scope and limits.

The unifying idea: docking produces poses, not chemistry. Dock2MD takes ligand **coordinates** from the pose and ligand **chemistry** (bond orders, formal charges, stereochemistry) from an authoritative reference, refuses when the two contradict, and records every step. The rest of the package is the workflow around that hand-off: acquiring and triaging compounds, docking them, analysing and ranking the results, and simulating the chosen complexes. Every stage reads the previous stage's files, so each can be used on its own, and each follows the discipline described in section 8.

![Dock2MD workflow: acquire and prepare, dock, reconstruct, analyse and rank, simulate](images/dock2md_workflow.png)

Features are grouped below by the same five stages: acquisition and preparation (section 5 and 2), docking (2), reconstruction (1), analysis and ranking (3), simulation (4).

## 1. Chemistry-preserving reconstruction (the core)

| Feature | Commands | Status | Evidence / notes |
|---|---|---|---|
| Reconstruct a protein–ligand complex from a docked pose plus a reference ligand (SDF or MOL2, or a PDBQT with an embedded `REMARK SMILES`) | `build`, `batch` | Stable | DD-242, DD-217, DD-479, DD-495 (`UNITY_ATOM_ATTR` formal charges); EV-BENCH-222, -228, -279, -308, -311 |
| Strict MD mode: refuses, with an actionable error, when pose and reference chemistry cannot be reconciled | `build --mode md` | Stable | DD-242 (stereochemistry and E/Z checked on the **output** geometry; tetrahedral centres and double bonds only); DD-498 pre-solvation steric overlap refusal in `md prepare`/`md run` (EV-BENCH-313). The gate runs on the reference-chemistry path; a pose from an engine with native chemistry (rDock/rxDock, GOLD) built with no separate reference skips it, and no check is possible there (DN-042); pass the docked molecule as `-l` to get the gate |
| Restore ligand chemistry on an existing complex; write the ligand alone | `prepare-complex`, `reconstruct-ligand` | Stable | DD-217; EV-BENCH-222 |
| Co-crystallised ligand detection and a single selector grammar (`CHAIN:RESNAME:RESNUM`) | `detect-ligand`, `--ligand-resname` | Stable | DD-102..110, DD-295 |
| Biological assembly expansion (REMARK 350) | `expand-assembly` | Stable | DD-203 |
| Chain-gap detection before `pdb2gmx` bridges a gap | `md run`, `md prepare` | Stable | DD-311 |
| Metal handling: listed ions kept as non-bonded ions; coordination the model cannot represent is refused unless acknowledged; unparameterised single-atom metals are refused (complex-mode MD) | `md run`, `md prepare` | Stable, limited | DD-111, DD-201, DD-456, DD-472 (a supported ion under an unrecognised residue name such as `ZN2`, or a metal-symbol residue with a blank element column, is refused) |

## 2. Docking

| Engine | Read output | Run the engine | Evidence / notes |
|---|---|---|---|
| AutoDock Vina | Stable | Stable | Used at scale in Validation A (`docs/BENCHMARK_DESIGN.md`) |
| Smina | Stable | Stable | EV-ADAPT-014 (real end-to-end) |
| GNINA | Stable | Stable | Reading: EV-ADAPT-014. Running: EV-RUN-009 (real v1.1 CPU run end to end; v1.3.3 CUDA on a GPU, DD-195). GNINA's CNN was trained on data that contain every benchmark target (EV-LIMIT-050) |
| AutoDock4 | Stable | Stable | EV-ADAPT-021 (one real fixture) |
| rDock / rxDock | Stable | Stable | EV-ADAPT-010 |
| Glide (`_pv.maegz`) | Read-only | — | EV-ADAPT-016..020 (real 490,000-entry file); `build` is not supported for Glide |
| GOLD (`gold_soln_*.sdf`) | Read-only | — | EV-ADAPT-022, DD-096 |

Also: ligand-library preparation with batched Meeko (`dock`, `run`), reference-ligand autobox (`box`), redocking validation with symmetry-corrected RMSD (`validate-docking`), per-compound fault isolation and resume. Per-engine input details: `docs/DOCKING_INPUT_SUPPORT.md`. New docking engines are not being added.

## 3. Interactions, screening and ranking

| Feature | Commands | Status | Evidence / notes |
|---|---|---|---|
| PLIP interaction analysis, transient (nothing written per pose) or persistent | `interactions`, `screen`, `run` | Stable | DD-271..276; EV-PLIP-001..007; water bridges and metal coordination need `--include-hetatm` |
| Residue-level interaction fingerprints, reference-retention scoring, required-feature gates (ALL/ANY) | `fingerprint`, `screen` | Stable | EV-REQ, EV-POLICY (mechanism); EV-LIMIT-021 (required-feature screening rests on one real fixture) |
| Explainable multi-metric ranking (named metrics, named strategy, eligibility separate from ranking), re-runnable without repeating docking | `rank`, `run --config`, `validate-config` | Stable | Enrichment benefit is **not** claimed: see `docs/validation/D0_D4_VALIDATION_SYNTHESIS.md` and EV-BENCH-258, -262 |
| One-command pipeline from a raw receptor and ligand library to a ranking | `run`, `init` | Stable | Operational scale: Validation A |
| Library triage by descriptors, structural alerts and an optional ADMET-AI backend | `filter` | Stable (ADMET is a third-party model; no validity claim) | DD-056, DD-160 |

## 4. Molecular dynamics

| Feature | Commands | Status | Evidence / notes |
|---|---|---|---|
| Parameterisation: GAFF2 (ACPYPE/AmberTools), CHARMM36/CGenFF (including CHARMM-GUI project directories), OpenFF/SMIRNOFF | `md run`, `md prepare` | Stable | EV-BENCH-230/231 (GAFF2 route), EV-UOX-001 (CGenFF hazard) |
| GROMACS engine: preparation, EM/NVT/NPT/production, analysis | `md run` | Stable | Corpus runs (`validation/corpus.yaml`); EV-BENCH-276 |
| OpenMM engine | `md run --engine openmm` | Stable | DD-510; EV-BENCH-233, EV-BENCH-320 (25-run Colab GPU parity across VAL-002/004/006 GAFF2, VAL-007 CHARMM36 4-arm fix restoring P:GLN102 to 0.9800 vs GROMACS v1 0.9802, p = 0.7609, VAL-002 OpenFF 0.9 nm, VAL-001 apo, and CUDA SIGTERM resume; PR #7/#8) |
| Execution policy refuses setups that violate documented scientific constraints before simulation | `md run` | Stable | DD-063A onward; membrane pressure coupling and covalent linkage are refused; other out-of-scope setups are documented but not all verified as refusals |
| Ledger-based resume with refusal on a configuration mismatch; independent replicas; batches; read-only progress | `md run --resume`, `md batch`, `md progress` | Stable | DD-133, DD-139 |
| Trajectory continuation for completed MD runs (GROMACS v1/v2 and OpenMM), automatic `sim/CONTINUATION.json`, and standalone manual HPC/Colab handoff export | `md extend` | Stable | DD-512 (zero-fallback checkpoint append, portable OpenMM `state.xml` fallback, atomic re-analysis, frozen protocol-identity preservation) |
| Analysis: RMSD, RMSF, radius of gyration, SASA, secondary structure, per-frame interaction occupancy, clustering, PCA/covariance, report and figures | `md run`, `md plot` | Stable | EV-BENCH-276, EV-UOX-009 |
| Protocol v1 (default) | — | Stable, frozen | Frozen-area list in `CONTRIBUTING.md` |
| Protocol v2 (restrained staged equilibration) | `protocol.version: v2` | Stable (opt-in) | DD-511; EV-BENCH-247 (pre-refinement baseline), EV-BENCH-321 (refined PR #9: 0/12 false w3 flags, 12/12 100→300 K annealing, 2/4 DD-348 supports, 0/4 worse, 2/4 mechanistic clearly_improves); Protocol v1 remains the frozen shipped default |

## 5. Data, provenance and execution

| Feature | Commands | Status | Evidence / notes |
|---|---|---|---|
| Run manifests (funnel counts, stage timings, `user_inputs` SHA-256 digests on `run`/`dock`/`md run` and `prepared.json` `dd324-v2` on `md prepare`), `PROVENANCE.md` and `CITATION.txt` listing the software a run actually used (written by `run`, `dock`, `md run` and, given a manifest path, `interactions` and `screen`); other commands print a short dependency-use summary | all commands | Stable | DD-062B, DD-098, DD-172, DD-173, DD-494, DD-496, DD-499, DD-501; EV-BENCH-309, -311, -313 |
| ChEMBL acquisition and curation with provenance | `chembl` | Stable | EV-BENCH-264, EV-BENCH-316; ChEMBL data are CC BY-SA 3.0 |
| Model-dataset export (labels, feature matrices, dataset card, optional MD occupancy join) | `export-dataset` | Stable as a feature (export engine) | DD-503; EV-BENCH-264, EV-BENCH-267, EV-BENCH-314 (105 exports across 21 DEKOIS targets × 2 engines, `23.28M` cells verified with 0 mismatches, 42/42 byte-identical repeats), EV-BENCH-316 (end-to-end modern `CHEMBL244` FXa + `CHEMBL2083` FABP4 + `CHEMBL220` AChE MD re-verify); downstream predictive value is user/target-dependent (`EV-BENCH-265`, `EV-BENCH-316`: no predictive benefit over ECFP4 shown on AChE, FXa, or FABP4) |
| Pharmacophore-point export | `export-dataset` | Experimental | A proposed correction (DD-424) failed its pre-specified acceptance test and was not shipped (EV-BENCH-272, DN-039) |
| Local and SSH transports with an optional Slurm scheduler, from one configuration | `--execution PROFILE.yaml` (templates `execution_local`, `execution_remote_ssh`, `execution_hpc_slurm`) | Stable, limited (infrastructure frozen) | DD-143, EV-BENCH-297, EV-BENCH-298 (local `--detach` run, and SSH and Slurm on a Linux VM with a single-node Slurm, verified; no production cluster, GPU or multi-node run) |
| Shipped templates, project scaffolding, environment check | `md init`, `init`, `doctor` | Stable | 13 YAML templates, 1 `interaction_profile.csv`, and a README (15 tracked files) in `src/dock2md/templates/` |
| Colab notebook | `colab/dock2md.ipynb` | Stable on `main` | Tracks `main` / `v0.5.1` (see `colab/README.md`) |

## 6. Not provided

Glide or GOLD execution; membrane, nucleic-acid, covalent-ligand, QM/MM, replica-exchange or free-energy simulations; metal coordination modelling; pH-dependent protonation (Dock2MD reproduces the reference's protonation state: DN-002); binding-affinity prediction; ProLIF integration; new docking engines.

## 6a. Known limits in 0.5.0 (disclosed, not closed)

These are behaviours a user can meet that were examined before the 0.5.0 tag and deliberately left as they are. Each names where it is recorded.

- **Stereochemistry scope.** The strict gate checks tetrahedral centres and E/Z double bonds. Axial and planar chirality (allenes, atropisomers) are not checked (DD-242 limits). The CCD ideal SDF can also contradict the CCD's own descriptor for axial stereo: in `9VMC_A1ESS` the deposit agrees with the descriptor and not with the ideal SDF (EV-BENCH-291).
- **Macrocycles.** Meeko's default opens a macrocycle ring and a docked pose can come back with the ring open. `run` and `dock` warn once per ligand and flag a pose whose molecule is broken as `broken_bond_pose` (DD-470, DD-478, issue #523); `validate-docking` with a reference ligand refuses it.
- **Metals.** A supported ion under an unrecognised residue name (`ZN2`, `CAL`) and a metal-symbol residue with a blank element column are refused by default since DD-472 (they were dropped silently under DD-456). Since DD-477 the nine three-letter CHARMM ion names (`SOD`, `POT`, `CAL`, `CES`, `LIT`, `RUB`, `BAR`, `ZN2`, `CD2`) give their element when the element column is blank, so the same ion is refused with or without that column (this includes `SOD`/`POT`, as it already did when the element was written: rename them to `NA`/`K`, remove them, or acknowledge; ions written as `ATOM` records, the CHARMM-GUI convention, are not seen by this scanner). Four-character CHARMM names (`CU1P`, `FE2P`) are still stripped with only an INFO line.
- **Exit codes.** A refusal and a crash both exit with code 1. The last line `DOCK2MD_OUTCOME: typed_error <Class>` or `unexpected_error <Class>` on stderr tells them apart (DD-462); a tally of outcomes must classify from that line or the message, not from the exit code.
- **Negative controls.** All eleven registered negative controls have a probe since DD-473, but NEG-011 ("membrane protein or nucleic-acid complex") is probed for its nucleic-acid half only; the membrane half is not. With GROMACS on `PATH` all eleven refuse correctly (measured 2026-11-09); without it NEG-005 and NEG-011 are reported as not observed. Every NEG entry is still a candidate in `validation/corpus.yaml`.
- **MD scope.** Soluble protein with one small-molecule ligand, or none. Non-metal cofactors and other non-water heteroatom residues are stripped from a derived receptor and logged (DD-210); `heteroatoms: {policy: refuse}` stops the run instead (DD-475, default `strip`). A receptor residue the force field cannot build is refused by name before `pdb2gmx` (DD-471); a known residue with missing atoms still reaches `pdb2gmx`. `md prepare` writes no run manifest, so what it removed appears only in the console output. The apo path passes crystal waters to `pdb2gmx` without a message, while the complex path strips and logs them. With automatic ligand detection, a different ligand than the one you meant can be chosen (in 1RX2 NADP rather than folate): name it with `--ligand-resname`. A heme reference cannot be supplied from the CCD ideal SDF, which RDKit rejects (1A6M). A glycan on an asparagine is removed with its link and the side chain is not rebuilt. Measured in EV-BENCH-292.

## 7. Validation at a glance

Validation studies, their cohorts, results and limits are recorded in `docs/EVIDENCE_LEDGER.md` (`EV-BENCH-*`), `docs/BENCHMARK_DESIGN.md` and `docs/validation/`. In short: chemistry-fidelity of the build on two cohorts of deposited structures and a registry of real reference conflicts (EV-BENCH-222, -228, -279, -308, -311); a comparison with conventional and template-aware ligand preparation (EV-BENCH-230, -231, -277, -281); external Astex redocking and multi-worker resume (EV-BENCH-307, -309, -310); short MD runs and a urate-oxidase case study (EV-BENCH-276, EV-UOX-009); malformed-input, failure-injection, and autonomous-agent crossover studies (EV-BENCH-278, -282, -306, -312, -313, -315); and multi-target `export-dataset` operational and end-to-end modern pipeline verifications (EV-BENCH-314, -316). Each entry states what it does not show. Where `docs/BENCHMARK_DESIGN.md` section 1 disagrees with a ledger entry (it still describes Validation D as designed but not run and carries superseded Validation G figures), the ledger entry governs.

## 8. Design discipline, and the automatic choices that are exceptions

Across the five stages Dock2MD refuses unknown configuration keys and missing science-relevant declarations (for example the ChEMBL inactivity relation, which has no default, and the MD water-site reference, which is never defaulted), refuses ambiguous ligand and residue selections, defaults the MD metal-site policy to refusing, ships its filters and score gate disabled, prints the ranking recipe a run will apply (the standard template's is an example weighting of docking score and hydrogen bonds), and records the resolved configuration of each run. It is not true that every decision is declared or that nothing is guessed. The automatic choices known today:

| Choice | Where | How visible | Note |
|---|---|---|---|
| Alternate-location conformer `A` (or the first code) | receptor preparation for Vina-family engines | warning in the log; code, residues and per-residue occupancies recorded in `run_stage.receptor_preparation` of the manifest (not for a `.pdbqt` receptor or the flexible-residue path) | a deterministic tie-break, not an occupancy-informed choice (DD-121 assumed tied occupancies; the record lets that be checked per run); `run` and `dock` have no option to choose another code; issue #504 |
| Ranking weights renormalised over the enabled metrics | `run`, `rank` | effective weights printed in the `Ranking:` line by `run`/`dock`; a warning only when no metric is switched off and the written weights do not sum to 1 (a switched-off metric's share is redistributed silently) | by design (`docs/USAGE.md`, ranking) |
| Docking reliability flags | `run`, `dock` | CSV columns and one log warning; nothing is refused and no score or pose changes | DD-298 |
| Versions of the software a run invoked | all commands that write a manifest | best effort: a failed probe leaves the field empty | `PROVENANCE.md` and `CITATION.txt` list what was captured |

---

# Appendices: detail moved from the former README

The sections below are the detailed text that used to be in the README (feature list, scientific rationale, workflow diagrams and output-schema notes). They are kept unchanged except for headings. The tables above are the maintained summary.

## A. Detailed feature list (formerly "Key capabilities")

- MD-oriented protein-ligand complex reconstruction, and a separate
  visualization-only mode
- Batch processing over an entire docking directory
- Flexible ligand-library input: a CSV/TSV/XLSX table, SDF, MOL2,
  `.smi`, a small-molecule PDB (bond orders perceived from geometry,
  as PyRx does), or a **folder** of any of these; plus PyRx/AutoDock
  `.pdbqt` ligands docked as-is for pure docking (no re-processing).
  Element-less (e.g. GROMACS-minimized) receptor PDBs are normalized
  automatically before engine preparation. See
  [docs/USAGE.md](USAGE.md) and DD-091..094.
- Transient (in-memory, nothing written to disk) complex
  reconstruction for large-scale analysis
- PLIP protein-ligand interaction analysis (MD reconstruction only --
  see [docs/USAGE.md](USAGE.md) for why); water-bridge and
  metal-coordination detection require `--include-hetatm` and are not
  available under default settings (§13 of docs/USAGE.md)
- PubChem reference-ligand retrieval, under two explicit, distinct
  identifier policies
- Deterministic, residue-level interaction fingerprints, with optional
  interaction-type/residue filtering (see [docs/USAGE.md](USAGE.md))
  -- filtering is analysis-question-dependent, not a claim that any one
  feature policy is scientifically superior
- Reference-interaction retention scoring (exact-feature, residue-level,
  and per-interaction-type)
- Optional required-feature screening: qualify candidates by whether
  they retain specific, user-named interactions (ALL/ANY mode) -- a
  syntactic/geometric pass/fail judgment about interaction retention,
  not a biological or pharmacological "hit" claim
- Docking-score preselection (cutoff / top-N / top-percent, pose- or
  compound-level) before any expensive reconstruction or PLIP work runs
- End-to-end screening orchestration tying all of the above together
  behind one command
- Deterministic CSV outputs, streamed incrementally rather than held in
  memory
- Fault isolation across a docking library: one compound's failure
  never aborts the run or corrupts other compounds' results
- Dataset-native string compound identifiers (e.g. `rank_1_Mol_0`),
  matched to reference ligands by normalized identity -- a compound
  identifier is never required to be numeric and is not inherently a
  PubChem CID; CID resolution remains a separate, optional,
  explicit-opt-in mechanism (see [docs/USAGE.md](USAGE.md))
- Chemistry-aware `.pdbqt` reference-ligand support: bond order,
  aromaticity, and formal charge parsed from a ligand-preparation
  tool's own embedded `REMARK SMILES` annotation (never inferred from
  3D geometry), with a distinct, explicit `chemistry_basis` provenance
  value (see [docs/USAGE.md](USAGE.md))
- Candidate-eligibility stage: `--top-percent`/`--top-n` rank only
  compounds with a resolvable reference-chemistry source, so the
  selection denominator is always the chemistry-eligible population,
  never silently biased by compounds that could never proceed past
  reconstruction
- Fixed/frozen feature-schema mode (`--feature-schema-input`/
  `--feature-schema-output`) for reusing an identical, deterministic
  feature vocabulary across training/validation/external datasets --
  the default remains today's per-dataset observed vocabulary
- Generic, study-agnostic fingerprint descriptive statistics
  (`--summary-bundle`): feature-count distribution, canonical-feature/
  residue/interaction-type prevalence, and a pairwise-similarity
  summary computable without writing the O(n²) dense pairwise CSV --
  never hard-codes any residue or biological interpretation
- Optional structured run-manifest/stage-timing output
  (`--run-manifest`) for auditing a run's discover → match → eligible
  → select → reconstruct → PLIP → fingerprint funnel
- Real docking-engine execution (`dock2md dock` / `dock2md run`): prepares a
  raw ligand library and runs a real Vina, Smina, GNINA, AutoDock4, or rDock
  binary itself. `dock` is the standalone docking capability -- it produces raw
  poses and stops there, so docking is an independent stage you can resume from
  later; `run` is the same execution fused with reconstruction, PLIP, and
  ranking (see [docs/USAGE.md](USAGE.md) §8a)
- Standalone, re-runnable ranking (`dock2md rank`): rank a library from an
  existing `interactions.csv` into `final_ranking.csv` using the same ranking
  engine and configuration grammar `run` uses (byte-equivalent output), so you
  can change ranking criteria and re-rank *without* repeating docking, complex
  reconstruction, or PLIP
- Reference-ligand autobox: derive the docking box from a reference
  ligand's own geometry instead of an explicit center/size, including a
  native site-mapper mode for rDock
- A master workflow YAML (`dock2md run --config workflow.yaml`) layering
  an absolute-threshold streaming score gate, a hard interaction-
  eligibility gate, and explainable, multi-metric compound ranking
  (named metrics + named strategy, never one opaque score) on top of a
  docking run, producing one ranked row per compound in
  `final_ranking.csv`
- Full molecular dynamics automation (`dock2md md run`): ligand
  parameterization (ACPYPE/GAFF2, CGenFF/CHARMM36, or OpenFF/SMIRNOFF),
  system preparation (topology merge, solvation, neutralization), a
  scientifically validated execution plan, real GROMACS energy
  minimization/NVT/NPT/production MD, and trajectory analysis (RMSD,
  RMSF, radius of gyration, SASA, PLIP interaction persistence over the
  trajectory) -- one command, one YAML config, real ledger-backed
  `--resume` support. See
  [examples/protein-ligand-basic/](../examples/protein-ligand-basic/) for
  a complete, runnable example, `src/dock2md/templates/md_standard.yaml`/
  `md_apo.yaml`/`md_charmm.yaml` for copy-paste config starting
  points (apo is a separate, standalone protein-only template; charmm
  is the CHARMM36/CGenFF route's own template), and
  [docs/USAGE.md](USAGE.md) §8c for every option.

## B. Scientific rationale (formerly "Scientific rationale")

Vina/PDBQT docking output is reliable for ligand *pose* coordinates,
but does not necessarily preserve the complete chemical representation
(explicit hydrogens, correct bond orders, formal charges) needed to
build an MD-ready ligand topology later. This is not a claim that a
PDBQT pose is chemically invalid -- it is simply a different, more
minimal representation than full MD preparation needs.

For Vina/PDBQT, Dock2MD addresses this by combining two independent
inputs:

- the **docking pose coordinates** (from the Vina-compatible PDBQT), and
- a **reference ligand structure** (a local SDF file, or one resolved
  from PubChem),

and reconstructing the ligand using the reference structure's chemistry
while preserving the docked pose's coordinates.

For rDock/rxDock, empirical validation on one real system (PDB 1YET,
geldanamycin bound to Hsp90) found the docked pose's own SD chemistry
(bond order, aromaticity, formal charge) identical to an independent
reference ligand's chemistry -- so when no separate reference is
supplied, Dock2MD reconstructs directly from that native chemistry
instead. This is validated on one real system, not a general "SDF
docking output is always trustworthy chemistry" claim -- see
docs/USAGE.md and docs/EVIDENCE_LEDGER.md for the exact scope.

The reconstructed complex is not itself simulation-ready, but taking it
the rest of the way -- force field parameterization, topology
generation, solvation, ionization, energy minimization, equilibration,
and production MD -- is exactly what `dock2md md run` automates against
a real GROMACS installation; see "Key capabilities" above and
[docs/USAGE.md](USAGE.md) §8c.

## C. Workflow overview (formerly "Workflow overview")

The full library-to-MD workflow as independent, orderable capabilities -- each
consumes the previous one's on-disk output, so any stage can be run on its own,
resumed later, or re-run in isolation:

```
raw ligand library
        |
        v
dock          -> raw docking poses          (real engine; score gate; stops here)
        |
        v
batch         -> reconstructed complexes     (poses -> protein-ligand PDBs)
        |
        v
interactions  -> interactions.csv            (reconstruct + PLIP)
        |
        v
rank          -> final_ranking.csv           (re-run with new criteria anytime)
        |
        v
md run        -> parameterize -> simulate -> analyze
```

`run` fuses `dock` -> reconstruct -> PLIP -> `rank` into one command for the
common end-to-end case (see below).

Reading pre-existing docking output (`build`/`batch`/`interactions`/`fingerprint`/`screen`):

```
docking output (--engine vina|rdock|smina|gnina|glide|autodock4|gold)
        +
reference ligand SDF / PubChem, OR
validated native docking-engine chemistry (rdock/glide/gold)
        |
        v
pose-preserving reconstruction
        |
        v
transient or persistent complex
        |
        v
PLIP interaction analysis
        |
        v
interaction fingerprint
        |
        v
reference retention / screening
```

Executing a real docking engine (`dock2md run`, see [docs/USAGE.md](USAGE.md) §8a):

```
raw ligand library
        |
        v
real docking engine (vina|smina|gnina|autodock4|rdock)
        |
        v
absolute score gate (DD-024, per-candidate, streaming)
        |
        v
reconstruction + PLIP
        |
        v
interaction eligibility (hard biological gate)
        |
        v
compound-level ranking (named metrics + named strategy)
        |
        v
final_ranking.csv
```

Running MD (`dock2md md run`, see [docs/USAGE.md](USAGE.md) §8c):

```
receptor+ligand complex (or separate receptor + docked complex) + reference ligand chemistry
        |
        v
ligand parameterization (ACPYPE/GAFF2, CGenFF/CHARMM36, or OpenFF/SMIRNOFF)
        |
        v
system preparation (topology merge, solvation, neutralization)
        |
        v
validated execution plan (scientific consistency checks)
        |
        v
real GROMACS: energy minimization -> NVT -> NPT -> production
        |
        v
trajectory analysis (RMSD/RMSF/Rg/SASA, PLIP interaction persistence)
        |
        v
run_manifest.json + analysis/report.md
```

## D. Output-schema notes (formerly "Project status")

**Pre-1.0.** The current version is in `CITATION.cff` and `CHANGELOG.md`
(`dock2md --version`). This is a substantial, well-tested tool, but its
API/output schemas may still evolve. In particular, some current output fields retain
Vina-specific naming (e.g. `vina_score`) because current docking input
support is Vina-specific; this naming may be generalized in a future
schema revision as broader docking-engine support is considered. This
is a known, intentional naming choice reflecting current scope -- not
a defect. Interaction/fingerprint output also carries a `chemistry_basis`
column that records where the ligand chemistry came from:
`reference_chemistry` (a reference SDF/MOL2 file), `pdbqt_embedded_smiles` (a
`.pdbqt` reference with an embedded `REMARK SMILES`) or
`docking_engine_native_chemistry` (the docking pose's own output carried the
chemistry, as for rDock/rxDock, Glide and GOLD). A fourth value, `heavy_atom`,
is reserved and not produced by any public command. It keeps scientific
provenance distinguishable between these routes.
Fingerprint output also carries `feature_policy`/`feature_policy_id`
columns recording which interaction-type/residue filter (if any) was
active -- `types=*;residues=*` for the unrestricted default. `screening.csv`/
`retention_detail.csv` additionally carry `requirement_policy`/
`requirement_policy_id`/`required_feature_pass` columns (blank unless
`--require-features` was given) -- `required_feature_pass` is a plain
boolean about whether specific, named interactions were retained; it
is never a biological or pharmacological "hit" claim.
