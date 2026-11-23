# Cross-Ecosystem Consistency Experiment

**Status: real, completed experiment.** Run 2026-07-20. Referenced by
`docs/EVIDENCE_LEDGER.md` (`EV-MD-023`, `EV-MD-024`) and
`docs/PUBLICATION_READINESS.md`'s own roadmap (item 3; that file was moved
out of this repository on 2026-10-01, recover it with
`git show 0e6c22c:docs/PUBLICATION_READINESS.md`). This document
is the durable methods/results record; raw run outputs (trajectories,
checkpoints, logs) are real but not committed to this repository (see
Reproducibility below).

## Objective

Not "do GAFF2, CGenFF, and OpenFF produce identical parameterizations"
-- they don't, and shouldn't; that would be the wrong question to ask
of three independently-developed force-field ecosystems. The actual
question:

> Does Dock2MD faithfully orchestrate three independent ligand-
> parameterization ecosystems, on the same real system, without
> introducing chemistry inconsistencies or workflow-specific artifacts
> of its own?

This experiment supports a claim about **orchestration fidelity**, not
about force-field accuracy or cross-force-field equivalence.

## System

One real receptor and one real ligand, held identical across all three
runs:

- **Receptor**: a real, 542-residue, single-chain protein-only
  structure (`Final_receptor.pdb`) -- the project's own long-used
  internal development/validation fixture, the same receptor DD-064C's
  original CGenFF backend testing was performed against. Not the
  public `examples/protein-ligand-basic/` (T4 lysozyme/JZ4) fixture --
  deliberately a different, independent system from the one already
  exercised throughout the DD-063-070 architecture work.
- **Ligand**: donepezil (PubChem CID 3152, C24H29NO3, 57 atoms
  including explicit hydrogens), in a real docked pose
  (`test_md_3152/3152_pose1_complex.pdb`, byte-identical to the
  already-tracked `tests/fixtures/cid3152/expected_complex.pdb`) and a
  real reference-chemistry SDF (PubChem's own "ideal" 3D conformer,
  byte-identical to the already-tracked
  `tests/fixtures/cid3152/cid3152_ligand.sdf`).

Neither file is new to this repository's evidentiary record -- both
already back `tests/fixtures/cid3152/`'s existing test coverage; this
experiment is the first time they were run through the complete
`dock2md md run` pipeline end to end, for all three ecosystems.

## Method

Three YAML configs (`experiments/cross_ecosystem_donepezil/{gaff2,
cgenff,openff}.yaml`), identical in every field except `force_field.*`:
same receptor, same docked complex, same reference SDF, same protocol
(300 K, 1 bar, 2 fs timestep, h-bonds constraints, v-rescale/c-rescale
coupling, 5000-step EM, 20 ps NVT, 20 ps NPT, 50 ps production, 2 ps
trajectory interval, TIP3P, 1.2 nm cubic box), same analysis
capabilities (RMSD, RMSF, radius of gyration, SASA, PLIP interaction
persistence). Each run through the real CLI: `dock2md md run
<config>.yaml --nt 8`.

One config-authoring note for anyone reproducing this: unlike
`str_path`/`mol2_path`/`ff_dir` (real data-file paths, resolved
relative to the YAML's own directory), `force_field.
cgenff_charmm2gmx_script` is a `resolve_binary()`-style override --
resolved relative to the process's working directory at invocation
time, the same convention `--gmx-bin`/`acpype_bin` already use. In
`cgenff.yaml` it is therefore given as an absolute path rather than a
config-relative one; this is expected, documented behavior, not a
defect (confirmed directly against `md_workflow_config.py` and
`docking_runner.resolve_binary`'s own DD-073 docstring).

Protocol length is deliberately short -- this is a sanity check, not a
converged-thermodynamics production run (see Limitations).

## A real bug found and fixed before any comparison ran (DD-087)

The very first attempt (GAFF2) failed at ligand loading:
`AtomValenceException`. Root cause, confirmed directly: `_load_docked_
mol` assumed a docked complex's HETATM block never carries explicit
hydrogens (true for the public JZ4 example, X-ray-derived) -- false
for this docked pose, which carries all 29 of donepezil's explicit
hydrogens. Fixed (`md_run_orchestrator.py`, commit `564a295`,
DD-087 in `docs/DESIGN_DECISIONS.md`) and covered by a new, real
regression test (`tests/unit/test_load_docked_mol.py`) before this
experiment resumed. See `EV-MD-023` for the full evidentiary record.

This is exactly the kind of finding the experiment was designed to be
capable of catching, even though it turned out to be a preprocessing
defect rather than a cross-ecosystem inconsistency -- real-world input
variation (a hydrogen-inclusive docked pose) exercised an assumption
none of the prior fixtures had ever violated.

One unrelated, non-code fix was also needed: `cgenff_charmm2gmx.py`
lacked its execute bit in the local checkout (a filesystem/permissions
issue, not a Dock2MD defect) -- `chmod +x` resolved it.

## Results

All three runs completed all four MD stages (`em`/`nvt`/`npt`/
`production`: `completed`) with `--nt 8` on the same machine.

### Preparation-level consistency

| | GAFF2/ACPYPE | CHARMM36/CGenFF | OpenFF/SMIRNOFF |
|---|---|---|---|
| Ligand atom count (heavy+H) | 57 | 57 | 57 |
| Ligand net charge (sum of partial charges) | ~0 (9.7e-17) | ~0 (-2.8e-15) | ~0 (-1.2e-11) |
| Full solvated system atom count | 8,212 | 8,212 | 8,212 |
| Declared net charge (system) | -9.0 | -9.0 | -9.0 |
| Actual net charge (post-neutralization) | 0.0 | 0.0 | 0.0 |
| Ions added | NA: 9, CL: 0 | NA: 9, CL: 0 | NA: 9, CL: 0 |
| GROMACS version | 2026.3 | 2026.3 | 2026.3 |
| Charge method | AM1-BCC (ACPYPE/sqm) | CGenFF bond-charge-increment | AM1BCC (OpenFF) |

Ligand identity (atom count, net charge, and the downstream solvated
system size that follows from it) is identical across all three
ecosystems to the precision available. The differing charge *methods*
are correct and expected -- each ecosystem's own established charge
scheme, not a Dock2MD choice.

### System construction

All three: real `gmx grompp`/`mdrun` succeeded for every stage, no
GROMACS `WARNING`s in any stage log beyond the same three benign,
identical, expected notes in all three runs (thread count vs. logical
CPU count; dynamic load balancing disabled for the EM integrator; a
routine GROMACS future-version notice) -- none attributable to
Dock2MD, none differing between ecosystems.

Each ecosystem's own nonbonded-treatment defaults differ as expected,
and correctly so -- this is Dock2MD applying force-field-appropriate
conventions, not a one-size-fits-all default:

| | GAFF2 | CGenFF | OpenFF |
|---|---|---|---|
| vdW modifier | Potential-shift-Verlet | Force-switch | Potential-switch |
| Dispersion correction | EnerPres | none | none |
| Cutoff (`rvdw` = `rcoulomb`) | 1.0 nm | 1.2 nm | 0.9 nm |
| rvdw_switch | -- | 1.0 nm | 0.8 nm |

The cutoff row is force-field-specific as of DD-136. The MD sanity-check
numbers below predate that change and were produced with a uniform
1.2 nm cutoff and single-group temperature coupling; they are retained
as the historical cross-ecosystem comparison they were, not restated as
current output. DD-136's own before/after evidence covers the change.

### MD sanity check

| | GAFF2 | CGenFF | OpenFF |
|---|---|---|---|
| RMSD, protein backbone (mean, nm) | 0.072 | 0.073 | 0.078 |
| RMSF, protein Cα (mean, nm) | 0.046 | 0.048 | 0.048 |
| Radius of gyration, ligand (mean, nm) | 0.542 | 0.550 | 0.550 |
| SASA, complex (mean, nm²) | 204.9 | 209.8 | 203.9 |
| SASA, ligand (mean, nm²) | 0.998 | 0.821 | 0.890 |
| PLIP reference interactions (frame 0) | 8 | 6 | 10 |
| PLIP retention fraction (mean) | 0.692 | 0.917 | 0.669 |
| Total wall time (param+prep+MD+analysis) | ~40.6 min | ~52.6 min | ~41.8 min |

No system exploded, no parameterization failed, no stage was skipped.
Protein-backbone RMSD and Cα RMSF agree closely (within ~0.006 nm and
~0.002 nm respectively) across all three ecosystems -- strong,
consistent evidence of stable, comparable protein dynamics regardless
of which ligand-parameterization ecosystem processed the ligand.
Ligand radius of gyration likewise agrees closely (within 0.008 nm).

Ligand SASA and PLIP interaction-persistence show real, larger relative
spread -- see Limitations for why this should not be over-read.

CGenFF's system-preparation stage took substantially longer (210.8s
vs. 2.6-4.2s for the other two) -- real, attributable to the
`cgenff_charmm2gmx.py` conversion and CHARMM-specific topology merge
work, an expected engineering-time cost of that ecosystem, not a
chemistry concern.

Ligand residue naming differs by backend as designed and expected
(`MOL` for ACPYPE, `DPZ` per this run's configured CGenFF resname,
`MOL0` for OpenFF/Interchange) -- the analysis engine correctly
discovered and used each backend's own actual resname rather than
assuming a fixed name, itself a small piece of real orchestration-
consistency evidence.

## Interpretation

**Supports**: Dock2MD's multi-ecosystem parameterization layer
preserves ligand chemistry (atom count, net charge) identically across
all three backends, produces solvated systems of identical size,
completes real GROMACS execution with no Dock2MD-attributable warnings
in any ecosystem, and produces protein-dynamics observables (backbone
RMSD, Cα RMSF, ligand radius of gyration) that agree closely across
ecosystems. This is real, direct evidence for the orchestration-
fidelity claim this experiment set out to test.

**Does not, and was never intended to, support**: any claim that
GAFF2, CGenFF, and OpenFF produce equivalent or interchangeable
physics. The differing nonbonded-treatment defaults, charge methods,
and force-field parameters are real, expected, and correctly force-
field-specific.

**Should not be over-read**: the ligand SASA and PLIP interaction-
persistence spread across ecosystems. With only 26 analyzed frames per
run (50 ps production, 2 ps trajectory interval) and an unseeded
(GROMACS-generated random) initial velocity distribution per run
(`seed: -1` for every stage in every ecosystem, confirmed in each
run's own manifest), some of this spread is expected stochastic run-
to-run variation, confounded with genuine force-field differences --
this experiment cannot separate the two with a single run per
ecosystem. PLIP's interaction count in particular is sensitive to
small geometric differences and small feature counts (6-10 total)
mean a single interaction gained or lost swings the retention fraction
substantially.

## Limitations

- **One receptor, one ligand, one system.** This demonstrates cross-
  ecosystem consistency for this specific system, not universal
  equivalence.
- **One run per ecosystem, no replicates.** Combined with the
  unseeded initial velocities noted above, this experiment cannot
  distinguish genuine force-field-driven differences from ordinary
  run-to-run stochastic variation in any of the more sensitive
  observables (ligand SASA, PLIP retention).
- **Short protocol (90 ps total dynamics).** Deliberately a sanity
  check, not a converged-thermodynamics production run -- see
  Objective. Real per-picosecond timing from this experiment (~20.3 s/
  ps of dynamics at `--nt 8` on this ~8,200-atom system) is available
  for anyone planning a longer follow-up.
- **CPU-only.** No GPU-capable GROMACS build was available in this
  environment (confirmed in every run's own execution-environment
  summary: `GPU-capable build: No`).

## Reproducibility

The three YAML configs live in this repository
(`experiments/cross_ecosystem_donepezil/`). The receptor/docked-pose/
reference-chemistry inputs they point to are real, externally-sourced
project data (PubChem, the project owner's own prior real-system
testing) that predates this repository's public-example policy and is
not committed here, matching this project's existing, established
`tests/fixtures/cid3152/` precedent for what *is* committed (the
docked-complex and reference-SDF fixtures the CID 3152 test suite
already uses are exactly the ones this experiment used). The CGenFF
leg additionally needs a real CGenFF web-app submission and a real
CHARMM36+CGenFF GROMACS force-field port -- neither redistributable,
same licensing note as `examples/protein-ligand-basic/charmm/README.md`.
**This repository contains the configuration files required to
reproduce the experiment.** The generated simulation outputs
(trajectories, checkpoints, energy files, per-run `analysis/
report.md`) are not version-controlled, because of their size, and
remain archived locally on the project owner's own machine.
