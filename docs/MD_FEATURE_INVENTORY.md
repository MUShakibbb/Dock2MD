# Dock2MD MD Subsystem — Feature Inventory

**Status: reference document, not a design decision.** A complete
capability inventory of the MD module (`DESIGN_DECISIONS.md` DD-063A
onward, currently through DD-101), for advanced-user investigation, developer onboarding,
and v1.0 release scoping. Every capability below is marked
**Implemented**, **Partially implemented**, or **Deferred**. "Deferred"
items are real, already-named scope decisions recorded in DD entries —
not gaps discovered while writing this document.

For the package-wide overview (docking, interactions, ranking, data and provenance as well as MD), with each feature's maturity and evidence, see [`FEATURES.md`](FEATURES.md). This file remains the detailed MD inventory and may lag later decisions (for example DD-311 now refuses receptor chain gaps and DD-456 refuses unparameterised metals in complex-mode MD).

---

## Simulation engine backend (GROMACS / OpenMM)

Since DD-079/DD-080 (Phase D), Dock2MD supports two independent
`SimulationBackend`/`PreparationBackend` conformers, selected via
`engine: gromacs|openmm` in the workflow YAML or `--engine` on the CLI
(default: `gromacs`, so every config written before this table's own
checkpoint continues to mean exactly what it means today). Every other
section below describes GROMACS-path capability unless noted otherwise
-- this table is the honest, capability-by-capability comparison, not
an aspiration that OpenMM matches GROMACS feature-for-feature (DD-080's
own governing principle: shared scientific intent, backend-specific
realization -- functional parity is the goal, not identical
implementation).

| Capability | GROMACS | OpenMM |
|---|---|---|
| Apo (protein-only) MD, all four stages | ✅ | ✅ |
| Protein-ligand complex MD | ✅ GAFF2/CGenFF(manual)/OpenFF, plus ✅ CHARMM/CGenFF via a real CHARMM-GUI project directory (DD-099, same `charmm_gui.directory` schema as OpenMM's, requires `force_field.ff_dir` in addition -- the local GROMACS CHARMM36 port) | ✅ GAFF2/OpenFF, real end-to-end (DD-088, `openmmforcefields.generators.SystemGenerator`) -- ligand parameterized twice on this path (once by `ACPYPEBackend`/`OpenFFBackend` for provenance, again by `SystemGenerator` for the actual `System`), a known, accepted cost, not silently hidden. ✅ CHARMM/CGenFF too, via a real, independent mechanism (DD-090, `charmm_gui.directory` + `force_field.family: CHARMM`) -- requires a real CHARMM-GUI "PDB Reader & Manipulator" + "Ligand Reader & Modeler" job directory, not a plain Dock2MD receptor/complex PDB |
| Checkpointing | ✅ `mdrun -cpi`/`.cpt` | ✅ `Simulation.saveCheckpoint()`/`loadCheckpoint()` (DD-080's chosen continuation-fidelity mechanism, real RNG-state preservation verified) |
| Resume after interruption (`--resume`) | ✅ | ✅ (D.5) Periodic mid-stage checkpointing (`checkpoint_interval_steps`) + `Simulation.currentStep`, restored by `loadCheckpoint()` itself, confirmed empirically to reproduce an uninterrupted run's own final positions to floating-point precision. `em` has no checkpoint (matches GROMACS) and is never continuation-eligible -- an interrupted EM always restarts fully |
| GAFF2/AMBER ligand parameterization | ✅ | ✅ Real, via `SystemGenerator(small_molecule_forcefield="gaff-2.2.20")` |
| OpenFF/SMIRNOFF ligand parameterization | ✅ | ✅ Real, via `SystemGenerator`. `small_molecule_forcefield` (D.5) is derived from the SAME offxml version `OpenFFBackend` already recorded for this ligand's own provenance, not a separately-hardcoded default -- fixes a real mismatch D.4 introduced (hardcoded `"openff-2.2.1"` independently of `OpenFFBackend`'s own real default, `openff-2.2.0.offxml`). Explicitly overridable per family via `OpenMMPreparationBackend(small_molecule_forcefield_overrides={...})` |
| CGenFF/CHARMM36 ligand parameterization | ✅ | ✅ (DD-090) Native CGenFF `.str`/`.mol2` is still not `SystemGenerator`-consumable (DD-088's own conclusion stands unchanged), but a real, independent mechanism now exists: a CHARMM-GUI project directory's own `lig.rtf`/`lig.prm` converted via ParmEd (`CharmmParameterSet` → `OpenMMParameterSet` ffxml) and combined with `openmmforcefields`'s bundled `charmm/charmm36.xml` -- see `charmm_gui.directory` above |
| Receptor structural gaps (missing loop residues, `REMARK 465`) | ❌ **Refused** (DD-311): the chain, residues and distance are named before `pdb2gmx` runs. It used to bridge the gap silently with a stretched peptide bond and exit 0 (DD-154; VAL-010's archived runs carry two). A `TER` record between fragments is accepted | ❌ **Refused** (DD-303): the chain and residues are named and nothing is built. Missing atoms (`REMARK 470`) are refused the same way (DD-302); a missing C-terminal `OXT` is added (DD-299). Superseded text: this row used to say OpenMM "needs `PDBFixer`" -- the refusal is what exists today |
| EM convergence checking | ✅ Fmax-threshold log parsing | ❌ `minimizeEnergy(maxIterations=...)` always reports success -- no equivalent yet |
| Production trajectory output | ✅ `.xtc` | ✅ (D.5) `production.dcd` via `DCDReporter`, a real, standard, MDAnalysis-native format |
| Trajectory analysis (RMSD/RMSF/Rg/PLIP/PCA/covariance/DCCM/ligand_com/DSSP/clustering) | ✅ | ✅ (DD-124) `AnalysisEngine` runs for OpenMM too -- no PBC-rewrapping subprocess is actually needed (OpenMM's own `DCDReporter` already wraps by molecule at write time for a periodic system, confirmed directly); `sasa`/`thermodynamics` (`gmx sasa`/`gmx energy`) remain GROMACS-only, refused with a clear error rather than silently skipped if requested for `engine: openmm` |
| Run manifest / provenance | ✅ Full (`user_declared`/`dock2md_derived` split, ligand parameterization, solvation) | 🚧 Real, real `ligand_parameterization`/`checkpoint_lineage` (D.5, from `PreparedSystem.provenance.ligand_topology`/`SimulationRun.checkpoint_lineage`) -- but no derived-parameters split (`derived_parameters`); `solvation` records the full resolved config (same keys as GROMACS) plus the `openmm_*` realisation and real `ions_added` (DD-267); `triclinic` and non-Na/K/Cl ions are refused on OpenMM |
| Intra-stage thermodynamic logging | ✅ `.edr` (energy/temperature/pressure/density time series, every stage) | 🚧 (D.6a) `StateDataReporter` CSV (energy/temperature/volume/density time series, nvt/npt/production) -- no pressure (OpenMM's `StateDataReporter` has no `pressure` field at all, confirmed via `inspect.signature`; would need a real virial-based calculation) |
| Scientific validation vs. GROMACS (density/RMSD/temperature) | -- (reference) | 🔍 Real, evidence-based, not yet fully resolved. Apo (3x, short + long protocol) + one protein-ligand complex (JZ4/GAFF2), same receptor/protocol both backends: protein RMSD/Rg/temperature agree well (e.g. apo RMSD 0.070 vs. 0.070 nm mean, complex RMSD 0.070 vs. 0.070 nm mean). A reproducible ~1.2-1.5% OpenMM-denser-than-GROMACS density discrepancy was found across all 5 runs, attributed at the time to neither box-size mismatch (D.6a) nor under-equilibration (persisted unchanged after a real 4-5x protocol extension with no within-stage trend in either backend). Recorded as an open, documented backend-level observation, not chased to root cause this checkpoint -- see `EVIDENCE_LEDGER.md` EV-MD-029 and its 2026-09-27 amendment: DD-267 found those runs confounded (OpenMM at 0.15 M NaCl vs GROMACS 0.0 M, and D.6a's padding = d still gave a ~30% smaller box), so the gap needs a post-DD-267 re-run before it is cited. A second protein system (to test whether the gap generalizes) is named future validation work, not yet scheduled. |
| CLI (`dock2md md run --engine openmm`) | ✅ | ✅ |
| Quick MD CLI (`--engine openmm`, no YAML) | ✅ | ✅ |
| YAML (`engine: openmm`) | ✅ (default) | ✅ |
| YAML backend-specific runtime config | ✅ `execution.gmx_bin`/`execution.nt` | ✅ new optional `openmm:` section (execution platform, integrator friction, checkpoint/state-report cadence, force-field XML selection) -- one engine-neutral schema either way (DD-078/079/080), never a second parallel YAML file |
| `--device`/`--threads` execution control | ✅ (DD-085) | 🚧 `--device` ✅ -- selects the OpenMM platform (`auto` / `cpu` / `gpu` = CUDA or HIP) and contradictions with `openmm.platform` are refused (DD-261). `--threads` ❌ -- a GROMACS `mdrun` flag, skipped for OpenMM, not silently mismapped |
| Notebook/Colab backend selection | ✅ | ✅ (Stage 6 `md-openmm` tier in `colab/dock2md.ipynb`) |

---

## Parameterization

| Capability | Status | Notes |
|---|---|---|
| GAFF2/AMBER parameterization (via ACPYPE) | Implemented | `ACPYPEBackend` (DD-064A-R); wraps real `acpype`/AmberTools, AM1-BCC charges |
| CGenFF/CHARMM36 parameterization | Implemented | `CGenFFBackend` (DD-064D); `ParameterSource.PROVIDED`-only, consumes researcher-obtained `.str`/`.mol2` |
| OpenFF/SMIRNOFF parameterization | Implemented | `OpenFFBackend` (DD-081); wraps real `openff.toolkit`/`openff.interchange`, AM1-BCC charges, Amber-native `prmtop`/`inpcrd` intermediate |
| LigParGen parameterization | Deferred | Named in DD-063A's original architecture sketch as a possible fourth ecosystem; never investigated or implemented |
| Backend-neutral typed handoff (`NativeLigandParameters` → `GromacsLigandTopology`) | Implemented | `parameterization_backend.py`; identical shape across all implemented backends |
| Provenance: tool identity/version, force-field version, charge method | Implemented | Required constructor fields, never `Optional` defaults, both backends |
| Parameter-quality/penalty-score disclosure | Implemented | Verbatim capture, both ecosystems; no Dock2MD-invented confidence scale |
| Docked-pose coordinate injection (backend-neutral) | Implemented | `topology_merge.inject_ligand_coordinates`; position+element validated |

## Preparation

| Capability | Status | Notes |
|---|---|---|
| Receptor + ligand topology/coordinate merge | Implemented | `PreparationEngine.prepare()` |
| Protein-only (apo) preparation, no ligand | Implemented | `PreparationEngine.prepare_apo()` (DD-070) |
| Box construction | Implemented | `solvation.build_box` — `gmx editconf -d 1.2 -bt cubic` |
| Explicit solvation | Implemented | `solvation.solvate` — `gmx solvate`, `spc216.gro` template |
| Ion neutralization | Implemented | `solvation.neutralize` — `gmx genion`, NA/CL |
| Final-system `grompp` validation gate | Implemented | `solvation.validate_with_grompp`; refuses to proceed on failure |
| Force-field-family receptor policy table | Implemented | `force_field_policy.py`; GAFF2→amber14sb, CGenFF→local CHARMM36 port, OpenFF→amber14sb (DD-081, flagged for future review) |
| Receptor cleaning (waters/heteroatoms/co-crystallized ligand removal) | Implemented (complex derived-receptor path) | Co-crystallized ligand and crystal waters stripped and logged in derived-receptor complex mode (DD-210); non-metal heteroatoms governed by `heteroatoms: {policy: strip\|refuse}` (DD-475, default `strip` with logging); apo path passes crystal waters directly |
| Pre-solvation ligand–protein steric overlap gate | Implemented | `steric_clash.py` (DD-498, EV-BENCH-313); refuses heavy-atom distances `< 0.75` of the sum of vdW radii (`STERIC_CLASH_VDW_RATIO = 0.75`) before solvation |
| Preparation provenance (`prepared.json` `dd324-v2`) | Implemented | `md prepare` writes `dock2md_version`, backend tool version, `source_inputs` SHA-256 digests, and `command_line` (DD-499, EV-BENCH-313) |
| Multi-ligand / cofactor systems | Deferred | Not represented anywhere in `PreparedSystem`; single-ligand-or-none only |
| Membrane systems | Deferred, out of scope | DD-063A explicit scope exclusion |
| Covalent ligands | Deferred, out of scope | DD-063A explicit scope exclusion |
| Nucleic acids | Deferred, out of scope | DD-063A explicit scope exclusion |

## Validation

| Capability | Status | Notes |
|---|---|---|
| Four-type validation taxonomy (A refuse / B preserve / C disclose / D refuse-scope) | Implemented | `execution_policy.py`, `ValidationType`/`ValidationAuthority`/`ValidationOutcome` |
| Structural citation-gate enforcement for Type C | Implemented | `ValidationOutcome.__post_init__` — unconstructable without a citation for Type C, or with one for any other type |
| Timestep/constraint consistency check (Type A) | Implemented | e.g. 4fs timestep + h-bonds-only constraints refused |
| Thermostat/barostat disclosure (Type C) | Implemented | Berendsen in production stage, cited (Basconi & Shirts 2013) |
| Pressure-coupling scope boundary (Type D) | Implemented | Semi-isotropic/surface-tension/anisotropic refused as membrane-only concepts |
| Force-field-family non-bonded policy | Implemented | GAFF2: plain cutoff + `DispCorr=EnerPres`; CGenFF: force-switch, cited (Huang & MacKerell 2013); OpenFF: potential-switch, derived from Sage's own real `vdW` handler values (DD-081) |
| Stage-progression gating (EM convergence, NVT/NPT/production duration) | Implemented | `_stage_progression_criteria`; EM: Fmax threshold; others: duration-based |
| Ensemble/replica method validation (REMD, FEP, umbrella sampling) | Deferred, out of scope | DD-063A/C explicit scope exclusion — single-trajectory classical MD only |

## Execution

| Capability | Status | Notes |
|---|---|---|
| Real `grompp`/`mdrun` orchestration, staged (em/nvt/npt/production) | Implemented | `SimulationEngine.run_all_stages` |
| Stage-appropriate authoritative-state handoff (coordinates-only vs. coordinates+checkpoint) | Implemented | `AuthoritativeState`; reflects real, confirmed GROMACS EM-produces-no-checkpoint behavior |
| Per-compound stage-transition ledger | Implemented | `md_ledger.py`, `md.ledger.csv`, crash-safe (flushed per row) |
| Ledger-driven resume | Implemented | `ResumePoint`, `build_resume_point`; real subprocess skipping confirmed for completed stages only |
| Resume-compatibility provenance check | Implemented | `md_resume.py`, `MDRunProvenance`; refuses resume across changed mode/receptor/force-field/protocol |
| Thread-count control (`-nt`) | Implemented | `nt_override`, never Dock2MD-defaulted, passed through only if user-supplied |
| GPU acceleration | Implemented | `--device auto\|cpu\|gpu` on GROMACS and OpenMM (DD-085, DD-261); verified on L4 and Colab T4 GPUs |
| HPC/SLURM job-array scheduling | Partially implemented | Declarative local/SSH/Slurm single-node dispatch via `--execution` profiles (DD-143/DD-144, EV-BENCH-298); multi-node/array scheduling unbenchmarked |
| Long-running-job CI strategy | Deferred | DD-063E explicit deferral, engineering problem not yet addressed |

## Analysis

| Capability | Status | Notes |
|---|---|---|
| Trajectory preparation (PBC-whole, solvent/ion-stripped) | Implemented | `trajectory_preparation.prepare_trajectory`; apo and complex both supported |
| RMSD | Implemented | `RMSDAnalyzer`, MDAnalysis `rms.RMSD` |
| RMSF (with mandatory pre-alignment) | Implemented | `RMSFAnalyzer`, MDAnalysis `align.AlignTraj` + `rms.RMSF` |
| Radius of gyration | Implemented | `RadiusOfGyrationAnalyzer`; ligand selection by default, falls back to whole protein for apo |
| SASA (ligand + complex) | Implemented, ligand-required | `SASAAnalyzer`, real `gmx sasa`; refuses on apo trajectories |
| Per-frame PLIP interaction persistence | Implemented, ligand-required | `TrajectoryInteractionAnalyzer`; unmodified `PLIPRunner` reused per-frame; refuses on apo trajectories |
| Capability-based, opt-in orchestration | Implemented | `AnalysisEngine.run(capabilities=...)`; only requested analyses run |
| Apo-mode default capability set (ligand-independent only) | Implemented | `DEFAULT_APO_CAPABILITIES`, derived (`DEFAULT_CAPABILITIES - _LIGAND_REQUIRED_CAPABILITIES`), single source of truth |
| Thermodynamics (energy/temperature/volume/density) | Implemented (DD-100 Slice 1) | `ThermodynamicsAnalyzer`, real `gmx energy`; GROMACS engine only, default-on |
| PCA (essential dynamics) | Implemented (DD-100 Slice 2) | `PCAAnalyzer`; ligand-independent, default-on |
| Residue covariance | Implemented (DD-100 Slice 2) | `ResidueCovarianceAnalyzer`; ligand-independent, default-on |
| Dynamic cross-correlation (DCCM) | Implemented (DD-100 Slice 2) | `DCCMAnalyzer`; ligand-independent, default-on |
| Ligand center-of-mass displacement | Implemented, ligand-required (DD-100 Slice 3a) | `LigandCOMAnalyzer`; refuses on apo trajectories |
| DSSP secondary-structure evolution | Implemented (DD-100 Slice 4) | `DSSPAnalyzer`; `MDAnalysis`'s own vendored DSSP, no new dependency; ligand-independent, default-on |
| Per-residue interaction occupancy | Implemented (DD-100 Tier B) | `compute_interaction_occupancy`; auto-derived from `interaction_persistence`'s own per-frame fingerprints, no separate capability toggle |
| Hierarchical RMSD clustering | Implemented, opt-in only (DD-100 Slice 5) | `ClusteringAnalyzer`, `scipy.cluster.hierarchy`; NOT in `DEFAULT_CAPABILITIES` (no universal RMSD cutoff, DD-063D) — must be requested explicitly |
| Ligand dihedral evolution | Deferred to DD-101 | A provenance/atom-correspondence problem, not a scheduling delay — see DD-101 |
| MM/PBSA free-energy estimation | Deferred | Named explicitly in `_DEFERRED_CAPABILITIES`; DD-063D notes it carries materially heavier provenance requirements than the rest of this blueprint |
| Hydrogen-bond analysis | Deferred | Named in DD-063D's authorship-domain survey; no implementation |
| Block-averaging / time-correlated uncertainty estimation | Deferred | DD-063D explicit finding: should be wrapped from an established external methodology (e.g. `pymbar`), not originated by Dock2MD — not yet wrapped |

## Provenance

| Capability | Status | Notes |
|---|---|---|
| `RunManifest.md_stage` (`MDStageDetail`) — run-level MD provenance | Implemented | Single canonical manifest, DD-067's controlled revision of DD-063E's original plan |
| Validation history serialization | Implemented | `ExecutionPlan.validation_outcomes` serialized verbatim into `MDStageDetail.validation_history` |
| Derived-vs-declared parameter separation | Implemented | `derived_parameters: {"user_declared": {...}, "dock2md_derived": {...}}` per stage |
| Command-execution audit trail | Implemented | `commands_executed`: every real `grompp`/`mdrun` invocation, exit code, wall time |
| Checkpoint lineage | Implemented | `checkpoint_lineage`; tracks which `.cpt` was authoritative at each stage transition |
| Per-compound stage-transition detail (separate from run-level manifest) | Implemented | `md.ledger.csv`, deliberately not folded into `RunManifest` |
| Net-charge declared-vs-actual reporting | Implemented | `declared_net_charge`/`actual_net_charge` on both `PreparedSystem` and `MDStageDetail` |
| Publication-provenance package integration | Implemented (DD-098) | `PROVENANCE.md`/`CITATION.txt` (methods-section-ready summary + software/version/homepage list), generalized from the docking `run` command's existing `publication_provenance.py` renderer rather than a second, parallel format. New "## Molecular Dynamics" section in `write_provenance_markdown`, guarded on `manifest.md_stage is not None`; written alongside `run_manifest.json`, best-effort (a write failure here never fails an otherwise-successful MD run) |
| Automatic run-fact capture in `PROVENANCE.md` | Implemented (DD-137) | System composition (realized box vectors/volume, total atoms, water and solute molecule counts) read from the solvated `.gro`/`.top`; effective per-stage `.mdp` settings read from `gmx grompp`'s own `mdout.mdp`, which captures the GROMACS defaults Dock2MD never writes explicitly (`fourierspacing`, `pme-order`, `lincs-order`, `nstcomm`, `nstenergy`, ...); starting-structure path + SHA-256 + resolved receptor force field; equilibration/production split with production frame count. Capture only — adds no configuration surface, and degrades to omitting a section rather than failing a completed run |
| `EVIDENCE_LEDGER.md` EV-entries for MD subsystem | Implemented | Backfilled in `docs/EVIDENCE_LEDGER.md`: `EV-MD-001`–`EV-MD-031` (`docs/evidence/EVIDENCE_LEDGER_part3.md`, see `docs/MD_VALIDATION_EVIDENCE.md` §6), plus MD benchmark/validation entries including `EV-BENCH-276` (`part4`), `EV-BENCH-320`, and `EV-BENCH-321` (`part5`) |

## Reporting

| Capability | Status | Notes |
|---|---|---|
| Structured-data-first analysis output | Implemented | `AnalysisResult`; six real CSVs written directly by `AnalysisEngine.run()` |
| Human-readable Markdown analysis report | Implemented | `analysis_report.py`, `render_analysis_report`/`write_analysis_report_markdown`; restates only already-computed quantities, never introduces interpretation (DD-063D captioning invariant) |
| Apo-aware report rendering (no ligand section) | Implemented | Guarded on `ligand_residue_name is not None` (DD-070) |
| Native 2D interaction diagrams | Deferred | Named in `ENGINEERING_ROADMAP.md` (moved out of this repository 2026-10-01) as a separate, larger future checkpoint; not MD-specific |

## CLI

| Capability | Status | Notes |
|---|---|---|
| `dock2md md run <config.yaml>` | Implemented | `cli.py`, nested `md` subcommand group (DD-069) |
| `dock2md md run --complex ... --ligand ...` (Quick MD CLI, no YAML) | Implemented | DD-077/DD-081: builds a real `MDWorkflowConfig` directly from curated flags; every unset value gets the same real default `ExecutionPolicy.build_plan` already applies for YAML runs — one execution path, not a second one. GAFF2, CHARMM36/CGenFF, and OpenFF/SMIRNOFF all supported; apo mode and per-capability analysis selection remain YAML-only |
| `dock2md md init` | Implemented | Copies a shipped MD workflow template (`basic`/`advanced`/`apo`) into a real directory — parallels docking's own `dock2md init`, but for one self-contained MD YAML file needing no project-directory scaffold |
| `--workspace`/`--resume`/`--gmx-bin`/`--nt` overrides | Implemented | CLI > YAML > default precedence; work identically in Quick MD CLI mode |
| Stage-transition progress reporting | Implemented | Real stage announcements + elapsed time, never a fabricated intra-stage progress bar (deliberate DD-069 scope decision) |
| A dedicated `md status`/resume-inspection subcommand | Deferred | DD-069 kept the `resume_from` API narrow specifically to allow this later without another signature change; not built |
| `md prepare`/`md batch`/`md progress`/`md plot` subcommands | Implemented | `md prepare` (DD-324/DD-499), `md batch` (4 modes), `md progress`, and `md plot` shipped alongside `md run`; separate `md simulate`/`md analyze` remain deferred |

## YAML

The key names in this section are the pre-DD-167 spelling, which still
parses permanently. DD-167/DD-168 restructured the public vocabulary into
`input:`/`force_field:` mode blocks with real `enabled: true/false`
switches, and merged `CGenFF`/`CHARMM` into one `charmm36` family — see
`docs/MD_YAML_CAPABILITY_MATRIX.md` for the mapping and for which input
form each force field and engine can consume.

| Capability | Status | Notes |
|---|---|---|
| `input:` mode blocks with `enabled: true/false` | Implemented | DD-167/DD-168; five complex-mode file sets plus a single fixed apo input. Old spellings below keep parsing; mixing the two in one document is a hard error |
| `system.mode: complex \| apo` | Implemented | DD-070; default `"complex"`, fully backward compatible |
| `complex:` (single receptor+ligand-pose file input) | Implemented | DD-075: alternative, preferred to the separate `receptor:`+`ligand.docked_complex:` pair; a protein-only receptor is derived automatically. Mutually exclusive with `receptor:` — supplying both is a hard config error |
| `force_field.family: GAFF2 \| CGenFF \| OpenFF` | Implemented | Orthogonal to `system.mode` |
| Structured `Expected:`/`Found:`/`Suggestion:` error format | Implemented | New optional `Dock2MDError` fields, backward compatible with ~50 pre-existing raise sites |
| Config-load-time capability/mode consistency checks | Implemented | e.g. requesting `sasa` in apo mode fails in under a second, before any `mdrun` |
| YAML schema versioning | Deferred | No `schema_version` key exists in the MD YAML config today (distinct from `RunManifest.schema_version`, which does exist) |

## Reproducibility

| Capability | Status | Notes |
|---|---|---|
| Ledger-driven, per-stage resume | Implemented | Never inferred from output-file existence |
| Version/config-mismatch resume refusal | Implemented | `MDRunProvenance.check_compatible` |
| Exact-pinned scientific dependencies | Implemented | `MDAnalysis==2.10.0`, `meeko==0.7.1` (pip), `plip=3.0.0` (conda only, DD-245) — real, tested reliance on version-specific behavior, not loose ranges |
| Real, bundled, executed example (GAFF2) | Implemented | `examples/protein-ligand-basic/amber/`, includes full real `run_output/` |
| Real, bundled, executed apo example (GAFF2) | Implemented | `examples/protein-only-apo/`, includes full real `run_output/` |
| Documented (non-bundled) CHARMM36/CGenFF walkthrough | Implemented | `examples/protein-ligand-basic/charmm/README.md` — licensing prevents bundling output, not a capability gap |
| Mid-stage `.cpt` continuation (finer-grained than per-stage resume) | Implemented | DD-076: `mdrun -cpi` against the interrupted stage's own `.tpr`, automatic when `dock2md` itself was interrupted (the ledger row is `running`) or when only `mdrun` was killed by a signal (the row is `failed` with a negative exit code, e.g. -9 from an out-of-memory kill; DD-396), with disclosed fallback to a full stage restart if the checkpoint is missing or unusable; real-verified with a killed-mid-production integration test and a SIGKILL of `mdrun` followed by `--resume`. A failure `mdrun` reports itself (positive exit code, including its graceful stop after SIGTERM) restarts the stage |
| `EVIDENCE_LEDGER.md` backfill for MD subsystem | Implemented | Backfilled in `docs/EVIDENCE_LEDGER.md` (`EV-MD-001`–`EV-MD-031` in `part3`, plus `EV-BENCH-276` in `part4` and `EV-BENCH-320`/`EV-BENCH-321` in `part5`; see `docs/MD_VALIDATION_EVIDENCE.md` §6) |

---

## Evidence trail

This inventory is derived directly from `docs/DESIGN_DECISIONS.md`
DD-063A through DD-070 and the current source tree under
`src/dock2md/{parameterization_backend,acpype_backend,cgenff_backend,
force_field_policy,preparation_engine,solvation,topology_merge,
execution_policy,mdp_generator,simulation_engine,md_ledger,
trajectory_preparation,structural_analysis,trajectory_interactions,
analysis_engine,analysis_report,md_workflow_config,
md_run_orchestrator,md_resume,run_manifest,cli}.py`. See
`docs/MD_ARCHITECTURE.md` for how these capabilities fit together
structurally, and `docs/MD_VALIDATION_EVIDENCE.md` for what has been
empirically verified versus designed.
