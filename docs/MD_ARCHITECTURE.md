# MD Pipeline Architecture in Dock2MD

**The complete pipeline from a docked ligand pose (or a bare receptor)
to a finished, analyzed molecular dynamics run.** This document
describes the architecture Dock2MD's MD module implements — the
responsibility of each component, why those responsibilities are
separated the way they are, and what crosses each boundary — for
future software-paper writing, reviewer responses, advanced-user
investigation, and long-term maintenance. It does not describe how to
invoke `dock2md md run` (CLI flags, YAML schema, `--resume` usage);
that is `docs/USAGE.md` §8c and the apo-mode subsection that follows
it. It also does not argue *why* the CHARMM36/CGenFF and AMBER/GAFF2
pathways are scientifically equivalent to conventional manual
practice — that is `docs/MD_CHARMM36_CGENFF_WORKFLOW.md` and
`docs/MD_AMBER_GAFF2_WORKFLOW.md`.

---

## 1. The governing invariant

Every component described below answers to one frozen rule, stated in
DD-063A and restated at each subsequent layer's own scope:

> *"Dock2MD does not compete with chemistry engines, docking engines, or
> force-field parameterization software, and does not claim authority
> over the scientific validity of their search algorithms, scoring
> functions, or parameter values. Its guarantee is narrower and
> non-negotiable: once molecular chemistry has been reconstructed and
> validated, that representation is never re-perceived. Every downstream
> stage consumes that chemically validated representation directly.
> Dock2MD becomes scientifically responsible for a derived artifact
> only at the moment it authors that artifact, not merely upon
> receiving external input."*

"Responsibility begins at authorship, not consumption" is the single
idea that explains why the pipeline is shaped the way it is: each
layer below owns exactly the artifacts it *writes*, never claims
authority over an artifact it only *reads*, and — the corollary DD-063B
through DD-063D each independently confirmed at their own layer — never
duplicates a validation that an upstream authoritative tool (GROMACS,
ACPYPE, CGenFF, MDAnalysis, PLIP) already performs correctly.

The declared scientific scope this architecture targets is protein +
small-molecule ligand (or protein alone, DD-070) + explicit solvent +
standard ions, single-trajectory classical MD only. Membranes, covalent
ligands, nucleic acids, QM/MM, coarse-grain, and ensemble/replica
sampling methods (replica exchange, FEP, umbrella sampling) are
explicit, out-of-scope exclusions (DD-063A, sharpened by DD-063C's own
falsification testing) — requests for any of these fail loudly, never
silently degrade.

---

## 2. The six-stage architecture

```
ParameterSource
        │           (GENERATED or PROVIDED — orthogonal to backend identity)
        ▼
 ParameterizationBackend        (GAFF2/ACPYPE, CGenFF/CHARMM36, or
        │                        research-only OpenFF/SMIRNOFF)
        ▼
   PreparationEngine            (receptor+ligand merge, box, solvate,
        │                        neutralize, grompp-validate)
        ▼
   ExecutionPolicy               (scientific gatekeeper — never touches
        │                        GROMACS; produces a validated plan)
        ▼
   SimulationEngine              (real grompp/mdrun, stage by stage,
        │                        em → nvt → npt → production)
        ▼
   AnalysisEngine                (trajectory prep, RMSD/RMSF/Rg/SASA,
                                  PLIP interaction persistence, report)
```

Frozen in DD-063A–E, implemented in DD-064A through DD-068, exposed
through the CLI/YAML surface in DD-069, and extended to protein-only
(apo) systems in DD-070. This mirrors the codebase's existing
`DockingEngineAdapter`/`DockingRunner` narrow-protocol-never-merged
shape rather than introducing a new architectural pattern for MD.

### 2.1 `ParameterizationBackend` — why parameterization is its own layer

**Responsibility.** Assign force-field atom types, partial charges, and
bonded/non-bonded parameters to a ligand, and export the result to a
GROMACS-ready topology. Nothing about receptor merging, solvation, or
simulation belongs here.

**Why separated from `PreparationEngine`.** An early draft (during
DD-064A's implementation) conflated parameter generation and system
preparation into a single `ForceFieldPreparer`-style entity, then split
it — mirroring the codebase's existing preference for narrow, never-
merged protocols over one leaky abstraction. The two are genuinely
different scientific claims with different failure modes: "did I
assign force-field parameters correctly" (a chemistry question, owned
by ACPYPE/CGenFF) versus "did I correctly translate that into a
GROMACS-consumable file and merge it with a receptor" (an engineering
question, owned by Dock2MD).

`src/dock2md/parameterization_backend.py` defines the boundary as one
`Protocol`: `parameterize(rdkit_mol, workspace) -> NativeLigandParameters`
plus `to_gromacs_topology(native) -> GromacsLigandTopology`, with two
frozen, immutable dataclasses crossing it — `NativeLigandParameters`
(backend-native, never GROMACS-shaped) and `GromacsLigandTopology`
(GROMACS-ready, nesting the native parameters rather than flattening
them, keeping the full provenance chain traceable). Every provenance
field on both is a *required* constructor argument, never an `Optional`
default — a deliberate discipline motivated by DD-058F1's own history
(`dock2md_version` was left silently unpopulated at three construction
sites before that checkpoint closed the gap).

Two real conformers implement this Protocol: `ACPYPEBackend`
(`acpype_backend.py`, GAFF2/AmberTools via ACPYPE, DD-064A-R) and
`CGenFFBackend` (`cgenff_backend.py`, CGenFF/CHARMM36,
`ParameterSource.PROVIDED`-only, DD-064D). A third, OpenFF/SMIRNOFF, is
research-complete (DD-064B) but not implemented. `PreparationEngine`
never branches on which backend produced a topology — confirmed by
direct inspection, it dispatches purely on `force_field_family` — so
adding a same-family backend requires zero downstream change.

### 2.2 `PreparationEngine` — why receptor/ligand assembly is its own layer

**Responsibility.** Turn a validated receptor and (optionally) a
validated ligand topology into one solvated, neutralized, GROMACS-
`grompp`-validated system: `receptor.pdb` (+ ligand) → merged `.top`/
`.gro` → boxed → solvated → neutralized → validated.

**Why separated from parameterization and from execution.**
`PreparationEngine` is the sole authorized author of `PreparedSystem`
— DD-063B's own scope guard states this explicitly: this layer defines
engine-independent scientific invariants and the architecture that
enforces them, and is deliberately *not* where multi-engine support or
simulation execution is designed. It owns exactly six scientific
invariants (DD-063B): force-field compatibility, parameter-identity
preservation (never re-derives ligand chemistry), parameter-provenance
integrity, reproducibility/stochastic provenance, topology-coordinate
correspondence, and charge/composition consistency.

`src/dock2md/preparation_engine.py`'s `prepare()` runs the real pipeline:
`gmx pdb2gmx` (receptor) → `topology_merge.inject_ligand_coordinates`
(backend-neutral coordinate injection, position+element validated,
never trusting either parameterization backend's own coordinate
passthrough behavior — see §5 for why this step exists) →
`solvation.ensure_gro` (format normalization) → `topology_merge.
merge_topology`/`merge_coordinates` → `solvation.build_box` (`gmx
editconf -d 1.2 -bt cubic`) → `solvation.solvate` (`gmx solvate -cs
spc216.gro`) → `solvation.neutralize` (`gmx grompp` + `gmx genion`) →
`solvation.validate_with_grompp` (a real, decisive `gmx grompp` gate —
a system that fails this never proceeds). `prepare_apo()` (DD-070) runs
the identical sequence minus every ligand-merge step, directly on the
receptor's own `.top`/`.gro`.

`force_field_policy.py` holds the one shared lookup table (GAFF2 →
`amber14sb`/tip3p; CGenFF → the local `charmm36-feb2026_cgenff-5.0.ff`
port/tip3p) that both `PreparationEngine` and `ExecutionPolicy` read —
one source of truth for which receptor force field and non-bonded
convention corresponds to which ligand force-field family, not two
independently maintained tables.

`PreparedSystem` (`topology_path`, `coordinate_path`,
`force_field_family`, `water_model`, `declared_net_charge`,
`actual_net_charge`, `provenance`) is a **frozen dataclass, authored
exactly once.** Nothing downstream mutates it — the same discipline
`ComplexWriter`'s finished chemistry already follows elsewhere in the
codebase. `PreparedSystem.has_ligand` (a derived property:
`provenance.ligand_topology is not None`, DD-070) is the single source
of truth every downstream layer queries for ligand presence — see §6.

### 2.3 `ExecutionPolicy` — why scientific validation is its own layer, never touching GROMACS

**Responsibility.** Decide whether a proposed simulation protocol is
scientifically executable, and produce the resolved `.mdp`-level
settings for each stage — without ever invoking GROMACS itself.

**Why this is a separate layer from `SimulationEngine`.** DD-063C
generalizes DD-063B's authorship principle from single-artifact objects
(a `.top` file) to composite ones (a `.tpr`, which mixes contributions
from multiple authorities): `PreparationEngine` owns the
system-definition contribution, `ExecutionPolicy` owns the
execution-policy contribution, and GROMACS owns the compiled-execution-
state contribution. Confirmed directly by inspection: neither
`execution_policy.py` nor `mdp_generator.py` imports `subprocess` at
all — this is a structural fact, not a documentation claim. Every real
`.mdp` file the checkpoint's own verification produced was validated
against real `gmx grompp` runs made by the *verification script*, not
by `ExecutionPolicy` itself.

`.mdp`-level content is itself a mix of three kinds of value, never
conflated: (a) transcribed user judgment (temperature, timestep,
production length — preserved, never second-guessed); (b) Dock2MD-
authored, force-field-family-derived consistency settings (vdW
treatment, dispersion correction, PME grid — reusing §2.2's shared
policy table); (c) never GROMACS's own late-stage preprocessing
decisions.

**The four-type validation taxonomy (DD-063C).** Every validation
outcome carries an explicit, structurally-attributed authority field,
not merely a pass/fail status:

| Type | Meaning | Response | Authority | Real example |
|---|---|---|---|---|
| A | Internally inconsistent within supported science | Refuse | Dock2MD's own consistency rules | 4 fs timestep paired with `h-bonds`-only constraints |
| B | User's own declared scientific judgment | Preserve | The user's declared protocol | Temperature target, timestep (when consistent) |
| C | Supported, but with a well-established, field-consensus limitation | Disclose | Published scientific consensus | Berendsen thermostat/barostat specifically in the production stage — cited (Basconi & Shirts, *J. Chem. Theory Comput.* 2013, 9, 2887–2899) |
| D | Outside Dock2MD's declared scientific scope entirely | Refuse | Dock2MD's own published scope boundary | Semi-isotropic/surface-tension/anisotropic pressure coupling — membrane-simulation concepts, out of scope |

Type C is structurally citation-gated, not just defined in prose:
`ValidationOutcome.__post_init__` raises `ExecutionPolicyError` if a
Type C outcome lacks a citation, or if any other type carries one — a
classification with no citable, stable, field-level-consensus source
cannot be Type C at all; it falls back to Type B (possibly with a
literature-informed default) instead. This makes "stable consensus"
testable rather than a matter of individual judgment, and is enforced
the same way `DockingBox`'s "unconstructable until valid" discipline
already works elsewhere in the codebase.

Non-bonded treatment follows each force-field family's own documented
convention, read from the same shared policy table §2.2 uses: GAFF2/
AMBER gets a plain cutoff with `DispCorr=EnerPres`; CGenFF/CHARMM36
gets `vdw-modifier=Force-switch`, `rvdw-switch=1.0 nm`, `DispCorr=no`
(Huang & MacKerell, *J. Comput. Chem.* 2013, 34, 2135–2145) — not one
Dock2MD-invented default applied to both.

`ExecutionPolicy.build_plan(prepared_system, protocol) -> ExecutionPlan`
produces the frozen `ExecutionPlan` (`per_stage_mdp_settings`,
`validation_outcomes`, `stage_progression_criteria`) that
`SimulationEngine` consumes next.

### 2.4 `SimulationEngine` — why real GROMACS execution is its own layer

**Responsibility.** Actually run `gmx grompp`/`gmx mdrun`, one stage at
a time (em → nvt → npt → production), gated by the plan §2.3 produced.

**What it actually authors (DD-063C, four items, deliberately
narrower than "everything simulation-related").** (1) The stage-
transition/orchestration provenance record. (2) Checkpoint/workflow-
identity lineage — explicitly separated from GROMACS's own checkpoint
binary semantics and built-in checksums; `SimulationEngine` wraps
GROMACS's native `.cpt` consistency checking, never reimplements it.
(3) Scientific stage-progression-gating criteria — GROMACS itself
enforces nothing about whether NVT may start from an unconverged EM;
this is a genuine Dock2MD judgment call. (4) The "current authoritative
state" pointer across stage handoffs.

**A real, non-uniform finding about (4), confirmed empirically before
being designed around.** A real `integrator=steep` (EM) run, budgeted
too tight to converge, produced **no `.cpt` file at all**, even after
completing — while a real `integrator=md` (NVT) run did produce one.
This is genuine GROMACS behavior, not a Dock2MD limitation, and it has
a direct architectural consequence: `AuthoritativeState`
(`coordinate_path`, optional `checkpoint_path`) models EM→NVT as a
coordinates-only handoff, while NVT→NPT and NPT→production hand off
coordinates *and* checkpoint jointly (`.gro`+`.cpt`, non-redundant —
the checkpoint carries full-precision velocity/thermostat-barostat
state the `.gro` lacks).

`SimulationEngine.run_all_stages` (`simulation_engine.py`) iterates
`("em", "nvt", "npt", "production")`. Per stage, in the normal
(non-continuation) path: `mdp_generator.generate_mdp` writes
`<stage>.mdp` from `plan.per_stage_mdp_settings`; `gmx grompp -f
<stage>.mdp -c <prior_state.coordinate_path> -p <topology_path> -o
<stage>.tpr` (adding `-t <checkpoint>` when one exists); `gmx mdrun
-deffnm <stage>` (adding `-nt` only if the caller supplied one — never
Dock2MD-defaulted); the stage's own `.log` file (not stdout) is parsed
for EM convergence (`"...converged to Fmax < 1000..."`) or halted with
`SimulationError` if not converged, stopping the whole run rather than
silently proceeding past a failed stage.

**DD-076: a stage resuming into an interrupted attempt takes a
different, real path** — when the resumed stage's own `.tpr`/`.cpt`
already exist on disk (left behind by the interrupted attempt), `gmx
mdrun -deffnm <stage> -cpi <stage>.cpt` runs against that SAME `.tpr`,
skipping `grompp` entirely; a `SimulationError` from that attempt (a
torn/unusable checkpoint) falls back automatically to the normal path
above. `md_ledger.py`'s `MDLedgerWriter` writes a `"running"` row
BEFORE a stage's `mdrun` starts (not just a terminal row at
completion/failure) — the real signal an external kill leaves behind,
and the trigger `md_resume.build_resume_point` uses to populate
`ResumePoint.interrupted_stage`. A stage may therefore accumulate more
than one row across repeated interruptions before its terminal
`"completed"`/`"failed"` row is written — see §4.

### 2.5 `AnalysisEngine` — why trajectory analysis is its own layer

**Responsibility.** Turn a completed production trajectory into
structured, reproducible metrics and a human-readable report, without
ever originating new scientific computation the underlying tools don't
already provide.

**Authorship split confirmed across five independent domains (DD-063D):
PLIP interaction persistence, DSSP secondary-structure evolution,
RMSD/RMSF/Rg/SASA, PCA, and clustering all decompose identically** — the
upstream tool (MDAnalysis, PLIP) owns the actual computation/
classification algorithm; Dock2MD owns selection/fitting-frame
declaration and its defaults, consistency validation between declared
choices, aggregation (persistence percentage, cluster population), and
provenance (including tool/variant identity). Of these five domains,
RMSD/RMSF/Rg/SASA and PLIP interaction persistence are implemented;
DSSP, PCA, clustering, and MM/PBSA are explicitly deferred (`analysis_
engine.py`'s `_DEFERRED_CAPABILITIES` — requesting one raises
`AnalysisError`, never a silent no-op).

**The captioning invariant (DD-063D), a second, distinct authorship
boundary from the "never originate new computation" rule above.**
*"Automatically generated descriptions may restate quantities explicitly
computed by the underlying method or directly implied by its documented
outputs, but may not introduce biological, mechanistic, or functional
interpretations not established by that method."* `analysis_report.py`
enforces this by construction — it only restates fields already present
on `AnalysisResult`, never asserting an interpretation ("binding is
stable") the data doesn't establish.

**Shared prerequisite (`trajectory_preparation.py`).** Every analyzer
first calls `prepare_trajectory`, which locates the real production
`.tpr`/`.xtc`, resolves ligand residue identity (or skips this for apo,
DD-070), and runs `gmx trjconv -pbc mol -center` to produce one
PBC-whole, solvent/ion-stripped structure+trajectory pair
(`PreparedTrajectory`). Two real environment-specific findings shaped
this step: MDAnalysis 2.10.0 cannot parse this project's real `.tpr`
files (GROMACS 2026.3's tpx version 138 raises `NotImplementedError` in
MDAnalysis's `TPRParser`, though GROMACS's own tools read the identical
file fine) — so every MDAnalysis `Universe` downstream is built from
`.gro`+`.xtc`, never `.tpr`; and this GROMACS 2026.3 build's selection
DSL cannot combine the `protein` keyword with any boolean operator, so
combined protein+ligand index groups are built via `gmx make_ndx`'s `|`
merge and referenced by number, never via a `protein and ...` string.
(Full problem/root-cause/fix/validation detail for both, and several
related findings, is in `docs/MD_PROBLEMS_SOLVED.md`.)

`structural_analysis.py` implements `RMSDAnalyzer`, `RMSFAnalyzer`
(always aligns the trajectory first — a real, measured ~0.048 nm
maximum difference vs. skipping alignment), `RadiusOfGyrationAnalyzer`
(defaults to the ligand selection, falls back to `"protein"` with no
ligand), and `SASAAnalyzer` (wraps real `gmx sasa`, since MDAnalysis
2.10.0 has no SASA analyzer of its own; refuses outright on an apo
trajectory, where ligand SASA is undefined). `trajectory_interactions.
py`'s `TrajectoryInteractionAnalyzer` reuses `PLIPRunner.analyze()`
completely unmodified, once per frame, against a temporary per-frame
complex PDB — never adapting PLIP for trajectory input, per the
"upstream tool owns the algorithm" split above.

`AnalysisEngine.run(capabilities=...)` (`analysis_engine.py`) is
capability-based and opt-in — only requested analyses run, each
writing its own CSV directly. `_LIGAND_REQUIRED_CAPABILITIES =
{"sasa", "interaction_persistence"}` and `DEFAULT_APO_CAPABILITIES =
DEFAULT_CAPABILITIES - _LIGAND_REQUIRED_CAPABILITIES` (DD-070) — a
single derived source of truth, not two independently maintained
capability lists.

---

## 3. Data flow

### 3.1 The typed-object chain

Each boundary above is crossed by exactly one typed, purpose-built
object — never a bare file path passed implicitly:

```
RDKit Mol (docked pose, reconstructed via AssignBondOrdersFromTemplate)
        │
        ▼  ParameterizationBackend.parameterize()
NativeLigandParameters       (backend-native: prmtop/inpcrd, or str/mol2)
        │
        ▼  ParameterizationBackend.to_gromacs_topology()
GromacsLigandTopology         (.itp + coordinate file, nests the native params)
        │
        ▼  PreparationEngine.prepare() / prepare_apo()
PreparedSystem  ◄──────────────┐   (frozen; .topology_path, .coordinate_path,
        │                      │    .declared_net_charge, .actual_net_charge,
        │                      │    .provenance, .has_ligand)
        │         ExecutionPolicy.build_plan()
        │                      │
        │                 ExecutionPlan  (per_stage_mdp_settings,
        │                      │          validation_outcomes,
        │                      │          stage_progression_criteria)
        ▼                      ▼
              SimulationEngine.run_all_stages()
                       │
                       ▼
                 SimulationRun          (authoritative_state, stage_status,
                       │                 commands_executed, checkpoint_lineage)
                       ▼  trajectory_preparation.prepare_trajectory()
                 PreparedTrajectory     (structure_path, trajectory_path,
                       │                 ligand_residue_name | None)
                       ▼  AnalysisEngine.run()
                 AnalysisResult         (rmsd, rmsf, radius_of_gyration,
                       │                 sasa | None, interactions | None)
                       ▼
        MDStageDetail  →  RunManifest  →  run_manifest.json
```

### 3.2 Files produced at each stage

| Stage | Directory | Real files produced |
|---|---|---|
| Parameterization | `workspace/param/` | ACPYPE: `ligand.sdf`, `ligand_AC.prmtop`/`.inpcrd`, `acpype.log`, `leap.log`, `ligand_GMX.itp`/`.gro`. CGenFF: `ligand.str`/`ligand.mol2`, then `<resname>.itp`/`_ini.pdb`/`.top`/`.prm` |
| Preparation | `workspace/prep/` | `receptor_processed.gro`, `receptor.top`, merged `.top`/`.gro`, `system_box.gro`, `system_solv.gro`, `prepare.mdp`, `ions.tpr`, `system_ions.gro`, `system_em.tpr` |
| Simulation | `workspace/sim/` | Per stage: `<stage>.mdp`, `.tpr`, `.gro`, `.log`, `.edr`, `.trr`; nvt/npt/production also `.cpt`; production also `.xtc` |
| Ledger/provenance | `workspace/` | `md.ledger.csv`, `md.ledger.run_provenance.json` |
| Analysis | `workspace/analysis/` | `trajectory/whole.xtc`, `trajectory/whole.gro`, `rmsd.csv`, `rmsf.csv`, `radius_of_gyration.csv`, `sasa.csv`, `frame_interactions.csv`, `retention.csv`, `report.md` |
| Manifest | `workspace/` | `run_manifest.json` (contains `md_stage: MDStageDetail`) |

### 3.3 Typed-object graph (mermaid)

```mermaid
flowchart TD
    A[RDKit Mol<br/>docked pose] -->|ParameterizationBackend.parameterize| B[NativeLigandParameters]
    B -->|to_gromacs_topology| C[GromacsLigandTopology]
    R[Receptor PDB] --> D
    C -->|PreparationEngine.prepare| D[PreparedSystem]
    D -.apo, no ligand.->|PreparationEngine.prepare_apo| D
    D -->|ExecutionPolicy.build_plan| E[ExecutionPlan]
    D --> F
    E -->|SimulationEngine.run_all_stages| F[SimulationRun]
    F -->|trajectory_preparation.prepare_trajectory| G[PreparedTrajectory]
    G -->|AnalysisEngine.run| H[AnalysisResult]
    F -->|build_md_stage_detail| I[MDStageDetail]
    E --> I
    D --> I
    I -->|RunManifest.md_stage| J[run_manifest.json]
    H --> K[analysis/report.md]
```

---

## 4. Provenance flow

`RunManifest` remains Dock2MD's **single canonical provenance object**
for MD runs, extended with an `MDStageDetail` field rather than
replaced or duplicated by a parallel manifest class — a deliberate,
project-owner-directed **controlled revision** made during DD-067, not
silent drift. DD-063E's original architecture-freeze decision had
already leaned this direction ("extend `RunManifest` for run-level
aggregates, add a new per-compound ledger for detail, not a second
manifest class"), reached by checking `RunManifest`'s actual field
structure rather than choosing abstractly: it was already a large,
additively-populated dataclass (nearly every field `Optional[...] =
None`), with different pipeline stages already contributing their own
optional field clusters. During DD-067, a richer "Reproducibility
Package" design (effectively a parallel `SimulationManifest`/directory-
tree architecture) was proposed and explicitly rejected in favor of
this simpler, already-frozen shape — recorded honestly as a revision
under real design pressure, not treated as though the richer design had
never been considered.

**Why two provenance artifacts exist rather than one.** Every existing
`RunManifest` field is a *run-level aggregate* — total wall-clock time,
completion/failure counts. Per-compound *detail* — which `.gro`/`.cpt`
pair is currently authoritative for a given compound, which stages it
has completed — already lived elsewhere in the codebase's docking
side, in `interactions.summary.csv` (DD-058E's resume ledger). MD's
equivalent, `md_ledger.py`'s `md.ledger.csv`, follows that existing
shape rather than being forced into `RunManifest` or built as a wholly
separate manifest class duplicating provenance philosophy Dock2MD
already had right. `MDLedgerWriter` appends a row per (compound_id,
stage) transition immediately (never buffers a whole run in memory,
crash-safe by construction) — a `"running"` row at a stage's own start
plus its eventual terminal `"completed"`/`"failed"` row under normal
operation, or more than one `"running"` row if a stage was interrupted
and resumed repeatedly before finally resolving (DD-076: the ledger
models logical stage progress across attempts, not one row per
process execution). `md_resume.py`'s `MDRunProvenance`
snapshots the scientifically load-bearing subset of the run
configuration (`mode`, `receptor_path`, `identifier`, ligand paths,
`force_field_family`, `protocol` — deliberately excluding fields like
`resume`/`gmx_bin`/`nt`, which are legitimately allowed to differ across
a resume) and refuses resume outright on any mismatch.

`MDStageDetail` (`run_manifest.py`) itself carries: `force_field_family`,
`gromacs_version` (probed fresh via `gmx --version` at manifest-build
time), `stage_status`, `stage_wall_seconds`, `validation_history`
(`ExecutionPlan.validation_outcomes` serialized verbatim — nothing
re-derived), `derived_parameters` (split per stage into
`user_declared` vs. `dock2md_derived`), `commands_executed` (every real
subprocess invoked, its exit code, its wall time), `checkpoint_lineage`,
and `declared_net_charge`/`actual_net_charge`. `run_manifest.py` itself
imports nothing from any other Dock2MD module — confirmed directly by
inspection — so the glue logic that assembles `MDStageDetail` from a
real `PreparedSystem`/`ExecutionPlan`/`SimulationRun` lives in
`simulation_engine.py`'s `build_md_stage_detail`, not in `run_manifest.py`.

---

## 5. Coordinate injection: a cross-cutting design note

One mechanism deserves its own explanation because it is not obvious
from any single layer's description above: `PreparationEngine` never
trusts either parameterization backend's own coordinate output to
represent the real docked pose. This is confirmed, not assumed —
`ACPYPEBackend` follows whatever RDKit conformer it is given (so it
*can* carry the docked pose, if handed one), while `CGenFFBackend`'s
coordinate output is sourced entirely from a pre-obtained `.mol2` and
does not track the caller's conformer at all, even when handed the
docked-pose molecule directly. Because this behavior is backend-
specific and not guaranteed, `PreparationEngine.prepare()` applies one
uniform, backend-neutral step, `topology_merge.inject_ligand_coordinates`
— position-indexed, cross-validated by element identity at each
position (never atom name, since real docked-pose atom names and
parameterization-backend atom names routinely disagree even for the
identical ligand) — confirmed, via a real AST-based test, never to
branch on `backend_identity` anywhere in `preparation_engine.py`. Getting
this step wrong has a measured, non-trivial consequence: an early
manual pass that skipped correct injection produced a solvated system
~15% larger than necessary, because the bounding box had to span the
distance between the receptor and a wrongly-placed ligand (see
`docs/MD_PROBLEMS_SOLVED.md` for the full account).

---

## Evidence trail

This document synthesizes `docs/DESIGN_DECISIONS.md` DD-063A (scientific
philosophy, governing invariant), DD-063B (preparation invariants),
DD-063C (simulation architecture, validation taxonomy), DD-063D
(analysis architecture, captioning invariant), DD-063E (implementation
blueprint, typed handoff objects), DD-064A/A-R/B/C/D
(`ParameterizationBackend` and its three ecosystems), DD-065
(`PreparationEngine`), DD-066 (`ExecutionPolicy`), DD-067
(`SimulationEngine`, the `RunManifest` provenance revision), DD-068
(`AnalysisEngine`), DD-069 (CLI/YAML exposure), and DD-070 (apo-mode
extension, `PreparedSystem.has_ligand`). Source files: `src/dock2md/
{parameterization_backend,acpype_backend,cgenff_backend,
force_field_policy,preparation_engine,solvation,topology_merge,
execution_policy,mdp_generator,simulation_engine,md_ledger,
trajectory_preparation,structural_analysis,trajectory_interactions,
analysis_engine,analysis_report,md_workflow_config,
md_run_orchestrator,md_resume,run_manifest}.py`. See
`docs/MD_PROBLEMS_SOLVED.md` for the real implementation-time defects
this architecture's own real-tool verification found and fixed, and
`docs/MD_VALIDATION_EVIDENCE.md` for what has been empirically verified
versus designed.
