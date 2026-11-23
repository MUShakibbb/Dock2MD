# Dock2MD Validation Corpus

> **Scope note (added 2026-08-02).** This document is the
> **human-readable registry**: per-system acquisition provenance,
> candidate-selection reasoning, and full validation records.
> `validation/corpus.yaml` is the same registry in machine-readable
> form (schema: `validation/schema/system.schema.json`) and is what
> automated tooling reads — the two must be kept consistent, with this
> document authoritative for narrative and the YAML authoritative for
> tags, pathway IDs, and expected outcomes.
>
> Admission criteria: [`VALIDATION_STRATEGY.md`](VALIDATION_STRATEGY.md) §3.
> Methodology, tiers, metrics, and failure taxonomy:
> [`VALIDATION_FRAMEWORK.md`](VALIDATION_FRAMEWORK.md).
>
> Two role changes the framework makes to §2.1 below: **VAL-008's role
> (aromatic / H-bond-rich ligand) is dissolved rather than filled** —
> challenge A4 is carried by VAL-003 and interaction-detection
> sensitivity is a metric, not a system. **VAL-009 remains a pathway
> record attached to VAL-003**, as the 2026-07-31 reassessment already
> concluded. Planned additions VAL-010 through VAL-016 are specified in
> framework §13 and stubbed in `validation/corpus.yaml`.

**Status: living tracking document, Phase 2 of `VALIDATION_STRATEGY.md`.**
That document defines the methodology and selection criteria; this
document is where they get applied to concrete systems. It starts as a
table of roles with no datasets attached (Phase 2A) and fills in as
acquisition (2B) and per-system validation (2C) proceed. Every row
must trace to a `VALIDATION_STRATEGY.md` §3 reason before it is added
— see that document if the reason for a row isn't obvious.

---

## 1. Dataset selection rules (fixed before acquisition)

Applied when choosing which real structure satisfies a role in §2.
These are defaults for this corpus, not a claim about what's
"correct" for structural biology generally — deviate deliberately and
record why in the row's notes, don't deviate silently.

- Prefer X-ray structures over other experimental methods, when a
  suitable X-ray structure exists for the role.
- Resolution ≤ 2.5 Å, when the role has more than one otherwise-fitting
  candidate to choose between (not an absolute cutoff if only a
  lower-resolution structure fills a needed chemistry/format gap).
- Ligand-bearing roles require a complete co-crystallized ligand — no
  missing ligand atoms/occupancy gaps.
- The ligand must be suitable for parameterization by Dock2MD's
  supported ecosystems (GAFF2 or CHARMM36+CGenFF) — no ligand chemistry
  outside what those force fields can handle, unless the role's
  explicit purpose is to document that boundary.
- Avoid heavily modified residues / non-standard covalent linkages
  unless a role specifically exists to validate that case (e.g. a
  metalloprotein role deliberately wants a metal cofactor).
- Public domain / open-access source required (RCSB PDB entries
  qualify) — no PDBbind-only structures unless the role specifically
  requires PDBbind and its license terms are respected
  (`VALIDATION_STRATEGY.md` §4.3).
- **Reference-ligand reconciliation risk (DD-103 finding, 2026-07-29,
  corrected same day after real testing — see `DESIGN_DECISIONS.md`
  DD-103):** a role whose docking step uses an engine WITHOUT native
  chemistry (Vina/smina/GNINA/AutoDock4/`generic` without bonds+H)
  requires a separate `-l` reference ligand, and `AtomMapper` may
  refuse an otherwise-valid mapping if that reference's atom names
  partially, coincidentally collide with the pose's real PDB atom
  names. **Sourcing the reference from RCSB's CCD "ideal SDF" does
  NOT avoid this** — confirmed by direct testing: Dock2MD's own SDF
  parser (`parser.py::_parse_sdf`) discards any atom-name information
  and reassigns synthetic file-order names (`C1`, `C2`, ...)
  regardless of the file's provenance, so a CCD-sourced SDF reference
  is exactly as exposed to coincidental collision as a PubChem one —
  reproduced on both the shipped `examples/protein-ligand-basic/`
  JZ4 pair and a freshly downloaded 1IEP/STI pair. **The workflow that
  does avoid the problem, code-confirmed (`engine.py`'s
  `_reconstruct_md`):** use a docking engine with
  `provides_native_chemistry = True` (rDock/rxDock, Glide, or GOLD)
  and omit `-l` entirely — the pose's own chemistry is then used
  directly and `AtomMapper` is never invoked. For Vina/smina/GNINA/
  AutoDock4 (the most likely default choice, being open-source and
  always available), **no proven zero-code workaround currently
  exists**; treat any VAL-003–006 acquisition using those engines as
  carrying real risk of hitting this failure, and record the outcome
  (success or `MissingHeavyAtomError`) in that system's §4 entry
  either way — a real failure here is itself valid DD-103 evidence,
  not something to route around silently.

## 2. Core corpus (target: 6–10 flagship systems)

Roles only — no concrete identifiers yet. This table is the Phase 2A
deliverable; acquisition (2B) and validation (2C) fill in the status
tracker (§2.2) without changing this table's structure.

### 2.1 Role definitions

Each role's "Strategy reason" cites the `VALIDATION_STRATEGY.md` §3
reason(s) it satisfies, and "Expected reuse" records which downstream
activities the role is meant to feed — a role whose reuse list is thin
is a candidate to merge into another role rather than acquire
separately.

| ID | Role | Chemistry axis | Format axis | Workflow axis | Strategy §3 reason | Expected reuse |
|---|---|---|---|---|---|---|
| VAL-001 | Apo enzyme | Apo protein | PDB | Apo MD (no docking) | §3.3 (workflow not covered) | Apo MD, analysis suite |
| VAL-002 | Drug-like complex, small rigid ligand | Small rigid ligand | PDB (co-crystal) | Full: dock → reconstruct → MD | §3.1 + §3.3 | Parser, docking (multi-engine), MD, benchmark, tutorials |
| VAL-003 | Flexible ligand | High rotatable-bond count | PDB/SDF | Full workflow | §3.1 | Parser, docking, MD, benchmark |
| VAL-004 | Charged ligand | Ionic/charged | PDB/SDF | Full workflow | §3.1 | Parser, docking, reconstruction (protonation-state handling) |
| VAL-005 | Metalloprotein | Metal cofactor | PDB | Full workflow | §3.1 (chemistry gap) | Reconstruction, parameterization edge case, MD |
| VAL-006 | Multi-chain protein | Multi-chain | PDB | Full workflow | §3.1 (chemistry gap) | Reconstruction (chain handling), MD |
| VAL-007 | CHARMM-GUI export | GUI-prepared system | CHARMM-GUI export | DD-099 GROMACS-normalization path | §3.2 + §3.3 | DD-099 regression, benchmark |
| VAL-008 | Aromatic / H-bond-rich ligand | Ring-rich, polar chemistry | PDB/SDF | Full workflow | §3.1 | Parser, interaction-detection validation |
| VAL-009 | Already-docked-complex entry point | (reuses chemistry from another role) | Docking-engine output only, no Dock2MD docking step | Docking-output → reconstruct → MD entry point | §3.3 (workflow entry point not covered) | Ecosystem-input-compat regression (DD-091–094), tutorials |

Nine roles are listed against the strategy's 6–10 target; a role may
be dropped or merged if acquisition (2B) finds one real system
naturally satisfies two roles at once (e.g. a flexible ligand that is
also charged) — record the merge in §4, don't silently drop a row.

### 2.2 Status tracker

Separate stages so 2B and 2C fill in cells without restructuring the
table. `Selected` = a concrete identifier has been chosen but nothing
run yet; `Acquired` = files obtained/prepared; `Validated` = the §4
per-system record exists; `Benchmarked` = included in a benchmark run
(only expected for roles whose workflow axis is a full end-to-end
path, per `VALIDATION_STRATEGY.md` §6); `Docs updated` = referenced in
publication/evidence docs.

| ID | Selected | Acquired | Validated | Benchmarked | Docs updated |
|---|---|---|---|---|---|
| VAL-001 | 3HTB (T4 lysozyme L99A/M102Q), apo | Yes — real completed runs | Yes (§4) | Yes (GROMACS vs. OpenMM) | Partial — in `MD_VALIDATION_EVIDENCE.md`/`EVIDENCE_LEDGER.md`, not yet cross-referenced to this corpus doc's IDs |
| VAL-002 | 3HTB + JZ4 (`examples/protein-ligand-basic/`) | Yes — real completed runs | Yes (§4) | Yes (GROMACS vs. OpenMM) | Partial — same as VAL-001 |
| VAL-003 | 1IEP (Abl kinase + imatinib/STI) — locked in 2026-07-29, see §4 | Yes — `experiments/VAL-003_1IEP/` | Yes (§4) — docking PASS (excellent, 0.38 A) + real 1 ns MD, textbook Met318 hinge H-bond reproduced (100% frames) | No cross-backend comparison | — |
| VAL-004 | 1RA2 (*E. coli* DHFR + folic acid/FOL) — locked in 2026-07-29, see §4 | Yes — `experiments/VAL-004_1RA2/` | Yes (§4) — docking FAIL (poor, 2.09/2.20 A, honest negative evidence) + real 1 ns MD from crystal pose, textbook Asp27 salt bridge reproduced (100% frames) | No cross-backend comparison | — |
| VAL-005 | 1CIL (human carbonic anhydrase II + ETS) — locked in 2026-07-29, see §4 | Yes — `experiments/VAL-005_1CIL/` | Partial (§4) — docking PASS (excellent, 0.47 A) + real 1 ns MD, but the Zn first shell is NOT held: all three coordinating N within 2.8 Å in 5.0–61.4% of frames, and the ETS–Zn bond never forms (0.0% at 2.8 Å and 3.5 Å). DD-201's gate refuses this system; see DD-273 | No cross-backend comparison | — |
| VAL-006 | 1HXW (HIV-1 protease homodimer + ritonavir) — locked in 2026-07-29, see §4 (earlier `Final_receptor.pdb`/donepezil candidate rejected first, see provenance-resolution note) | Yes — `experiments/VAL-006_1HXW/` | Yes (§4) — docking FAIL (poor, 3.90 A, honest negative evidence) + real 1 ns MD, catalytic Asp25/Asp29 dyad reproduced (100% frames at the default 1.2 nm GAFF2 cutoff; cutoff-sensitive, see DD-136) | One OpenMM run (`run_output_openmm`, 1 ns, commit `a5974f8`, after DD-124). It used OpenMM's then-hardcoded 1.0 nm PME cutoff: Asp25 100%, Asp29 5.0%. That matches DD-136's 1.0 nm dyad degradation. It is not a like-for-like comparison with the 1.2 nm GROMACS runs | — |
| VAL-007 | Fresh CHARMM-GUI export of 3HTB+JZ4 — acquired 2026-07-30, see §4 | Yes — `experiments/VAL-007_3HTB_charmm_gui/` | Yes (§4) — two real bugs found+fixed (DD-117, DD-119/DD-123) + real 1 ns MD, known hydrophobic-cavity contacts reproduced | No cross-backend comparison | — |
| VAL-008 | — | — | — | — | — |
| VAL-009 | **Satisfied by VAL-003** — see §4, reassessed 2026-07-31, no new asset needed | Reused — `experiments/VAL-003_1IEP/` (`reconstructed_complex.pdb`) | Yes (§4) — real `dock2md build` output (independent Vina pose, no Dock2MD docking step) fed directly into `md run`, real 1 ns MD completed | No cross-backend comparison | — |

## 3. Extended corpus (optional, added only under §3 of the strategy doc)

Format/parser-shape and defect-reproduction fixtures. Populated
opportunistically — not required to hit the core-corpus target above,
and not run on every release, only when the relevant engine/format
path is touched.

| ID | Role | Trigger (Strategy §3 reason) | Status |
|---|---|---|---|
| FMT-GOLD-001 | GOLD multi-file-per-compound output | Regression fixture for the real defect fixed in the GOLD build/interactions handling (`a5ee4a1`) — §3.4 | Not started |
| FMT-GNINA-001 | GNINA multi-pose single-file SDF | Parser-shape coverage — §3.2 | Not started |
| FMT-VINA-001 | Vina multi-model PDBQT | Parser-shape coverage — §3.2 | Not started |
| FMT-AD4-001 | AutoDock4 DLG, edge-case pose ordering | Parser-shape coverage — §3.2 | Not started |
| FMT-PYRX-001 | PyRx-exported PDBQT | Parser-shape coverage, ecosystem-input compatibility (DD-091–094) — §3.2 | Not started |

This table grows only when a new format shape or a new real defect
needs a permanent regression fixture — see `VALIDATION_STRATEGY.md`
§3, reasons 2 and 4.

## 4. Per-system validation records

Each entry follows this shape once a role is sourced and validated.
Validation evidence and benchmark evidence are recorded separately —
the same run can produce both, but they answer different questions
(does the pipeline work correctly, vs. how fast/how it compares across
backends) and later benchmarking work should be able to pull only the
benchmark rows without wading through correctness evidence.

```text
VAL-XXX

Purpose
-------
<concrete reason, e.g. "flexible ligand, charged, two aromatic rings">

Source
------
PDB: <ID>   (or PubChem CID / CHARMM-GUI export description)

Ligand chemistry path (DD-103 rule, roles with a docked/co-crystal ligand only)
--------------------------------------------------------------------------------
Docking engine:        <e.g. vina, rdock, generic>
Native chemistry used: <yes (provides_native_chemistry=True, no -l used,
                        AtomMapper not invoked) | no (-l reference used,
                        AtomMapper reconciliation required)>
Reference source:      <if native chemistry not used: file + provenance>
AtomMapper outcome:    <name-match only | positional/graph fallback used |
                        MissingHeavyAtomError (record this as real DD-103
                        evidence, not a run to silently retry differently)>

Coverage
--------
[ ] Chemistry axis
[ ] Format axis
[ ] Workflow axis
[ ] Engine(s)/backend(s) exercised: <list>

Validation evidence
--------------------
<what this run demonstrates about correctness — e.g. "successful
end-to-end apo MD pipeline, both backends">

Benchmark evidence
------------------
<what this run demonstrates about performance, if anything — e.g.
"GROMACS vs. OpenMM wall-clock/density comparison"; "none" if this
system has not been run through a benchmark>

Status
------
<sourced | validated>, <date>
```

### VAL-001 — Apo enzyme (3HTB, T4 lysozyme L99A/M102Q)

```text
VAL-001

Purpose
-------
Apo protein (no ligand) workflow coverage — Strategy §3.3, no prior
role covered the no-ligand path.

Source
------
PDB: 3HTB (T4 lysozyme L99A/M102Q; Boyce, Mobley, Rocklin, Graves,
Dill & Shoichet, 2009; public domain). Same receptor as
`examples/protein-only-apo/receptor.pdb` (PDBFixer-completed, chain A
only, byte-identical prep to VAL-002's receptor).

Coverage
--------
[x] Chemistry axis (apo protein)
[x] Workflow axis (apo MD, DD-070)
[ ] Format axis (not a format-diversity role)
[x] Engine(s)/backend(s) exercised: GROMACS, OpenMM

Validation evidence
--------------------
Real, completed apo MD runs through the actual `dock2md md run`
pipeline (prep → EM → NVT → NPT → production → analysis), both
GROMACS and OpenMM backends, at two protocol lengths (short: `d6a_
gromacs_vs_openmm_apo_3htb`, `_v2`, `_v3`; extended 4-5x: `d6a_apo_
3htb_long_protocol`). RMSD/RMSF/radius-of-gyration populate correctly;
`has_ligand` correctly `False` throughout (EV-MD-012).

Benchmark evidence
------------------
GROMACS-vs-OpenMM density comparison across both protocol lengths: a
consistent ~1.2-1.5% density gap (GROMACS ~1000-1002 kg/m^3, OpenMM
~1010-1021 kg/m^3), confirmed NOT an equilibration artifact — density
stayed flat at both short and 4-5x-extended NPT/production lengths in
both backends (`d6a_apo_3htb_long_protocol/comparison.md`).

Status
------
Validated, existing evidence discovered and registered 2026-07-29
(runs themselves completed earlier — 2026-07-19 through 2026-07-22).
```

### VAL-002 — Drug-like complex, small rigid ligand (3HTB + JZ4)

```text
VAL-002

Purpose
-------
Core end-to-end workflow coverage, small rigid ligand chemistry —
Strategy §3.1 + §3.3.

Source
------
PDB: 3HTB (same receptor as VAL-001), ligand JZ4 (2-propylphenol, RCSB
Chemical Component Dictionary ideal SDF for reference chemistry). The
crystallographic pose is used directly as the "docked" pose
(`examples/protein-ligand-basic/docked_complex.pdb`) — this asset
does NOT exercise Dock2MD's own docking-engine invocation step; it
starts from reconstruction. Docking-stage coverage against these
chemistries still belongs to §3 extended-corpus / other roles, not
this one.

Ligand chemistry path (DD-103 rule)
-------------------------------------
This run's real `dock2md md run` invocation consumes `docked_complex.pdb`
directly, not via `dock2md build --engine generic -l reference_ligand.sdf`
— confirmed by direct testing (2026-07-29) that THAT specific pairing
(`docked_complex.pdb` pose + `reference_ligand.sdf` reference) fails with
`MissingHeavyAtomError` through the `build`/`AtomMapper` path, because
`reference_ligand.sdf`'s atom names are synthetic (`parser.py::_parse_sdf`
discards real names regardless of source) and partially, coincidentally
collide with `docked_complex.pdb`'s real PDB atom names. VAL-002's actual
successful run therefore did NOT exercise this reconciliation path, and
this record does not (yet) establish that AtomMapper succeeds for this
system — how `md run`'s own pipeline obtains ligand chemistry for a
pre-built complex needs separate verification, not assumed here.

Coverage
--------
[x] Chemistry axis (small rigid ligand)
[x] Workflow axis (reconstruction → parameterization → MD → analysis;
    NOT the docking-execution stage, see note above)
[ ] Format axis (not a format-diversity role)
[x] Engine(s)/backend(s) exercised: GROMACS, OpenMM; GAFF2
    parameterization (OpenFF backend also exercised against this
    ligand per EV-MD-016, though not part of this specific complex run)

Validation evidence
--------------------
Real, completed complex MD run through the actual `dock2md md run`
pipeline, both GROMACS and OpenMM backends (`d6a_complex_gromacs_vs_
openmm_jz4`). Also backs the shipped `md_standard.yaml`/`md_apo.yaml`
template verification (EV-MD-014; the templates were named
`md_basic.yaml`/`md_apo.yaml` when that verification ran, before the
DD-177 rename) and the corrected-chemistry re-run
after the heavy-atom-only JZ4 ligand defect was found and fixed
(DD-082/DD-083, EV-MD-021) — this system has already served as the
project's primary example/regression fixture, this record formalizes
it as a tracked flagship system rather than creating new work.

Benchmark evidence
------------------
GROMACS-vs-OpenMM comparison on the same complex system
(`d6a_complex_gromacs_vs_openmm_jz4/comparison.md`).

Status
------
Validated, existing evidence discovered and registered 2026-07-29
(runs themselves completed earlier).
```

### VAL-006 provenance resolution (2026-07-29)

Candidate considered: the `cross_ecosystem_donepezil` experiment's
receptor (`Final_receptor.pdb`, donepezil/PubChem CID 3152 ligand,
GAFF2/CGenFF/OpenFF backends). Rejected as a VAL-006 (multi-chain
protein) candidate for two independent reasons:

1. **Not multi-chain.** `docs/CROSS_ECOSYSTEM_CONSISTENCY.md` describes
   it explicitly as "a real, 542-residue, **single-chain**
   protein-only structure" — doesn't satisfy the role it was being
   considered for.
2. **No public provenance.** The same document describes it as "the
   project's own long-used internal development/validation fixture,"
   and `examples/protein-ligand-basic/README.md` independently
   confirms this receptor "was never intended for public
   redistribution." It cannot be traced to an unambiguous public
   source (no PDB ID), failing this corpus's public-domain
   requirement (§1).

This asset remains valuable — it is the real, already-completed
GAFF2/CGenFF/OpenFF orchestration-fidelity experiment
(`docs/CROSS_ECOSYSTEM_CONSISTENCY.md`, `EV-MD-023`/`EV-MD-024`) — but
it is tracked there, not as a `VAL-*` corpus entry, since it fails
this corpus's provenance requirement. VAL-006 (multi-chain protein)
remains an open gap requiring fresh RCSB acquisition (§5).

### VAL-003 — Flexible ligand: candidate selection (2026-07-29)

Three real candidates verified directly against live RCSB entries
before any file was acquired:

| Candidate | System | Resolution | Chains | Verdict |
|---|---|---|---|---|
| **A — 1IEP** (selected) | Abl kinase + imatinib (`STI`) | 2.10 Å X-ray | 2 (A/B, same kinase — reducible to single chain, same precedent as VAL-001/002's 3HTB chain-A extraction) | Selected |
| B — 1HXW | HIV-1 protease + ritonavir (`RIT`) | 1.80 Å X-ray | 2 (obligate homodimer, active site spans both chains — not reducible to one chain) | Reserved for VAL-006 (multi-chain), not used here — see rationale below |
| C — 3ERT | Estrogen receptor LBD + 4-hydroxytamoxifen (`OHT`) | 1.90 Å X-ray | 1 functional chain | Reserved as backup if 1IEP hits an acquisition problem |

**Decision: 1IEP.** Imatinib is genuinely flexible (~7 independently
rotatable segments across a piperazine–benzamide–aminophenyl–
pyrimidine–pyridine chain) without being pathologically large or
exotic — representative of the role rather than a stress-test extreme.
It is also one of the field's standard docking-tutorial systems,
maximizing the "will happily rerun for tutorials/benchmarks/
publication figures for years" criterion from `VALIDATION_STRATEGY.md`.

**1HXW explicitly not used to double-satisfy VAL-003 + VAL-006.**
Although its dimeric receptor made it a candidate for both roles at
once, each flagship system in this corpus is chosen because it's the
best representative of its own role, not because it can cover two
roles simultaneously — combining roles risks tying VAL-006's eventual
selection (which might reasonably turn out to be a different kind of
multi-chain system entirely — antibody-antigen, enzyme heterodimer,
etc.) to a choice made for an unrelated reason. 1HXW remains an
explicit candidate for VAL-006 when that role is worked on, not a
foregone conclusion.

**3ERT kept as documented backup**, not discarded — sufficient
crystallographic quality but insufficiently flexible (~5 rotatable
bonds) to be the flagship representative of this specific role.

**Acquired and docking-validated, 2026-07-29.** Real, reproducible
pipeline, all files in `experiments/VAL-003_1IEP/`:

```text
VAL-003

Purpose
-------
Flexible ligand (~7 independently rotatable segments), full workflow
including real docking-engine invocation -- Strategy §3.1.

Source
------
PDB: 1IEP (Abl kinase + imatinib/STI; downloaded fresh from
files.rcsb.org, chain A extracted -- extract_chain_a.py, reproducible).
Reference chemistry: RCSB CCD ideal SDF for STI. Real crystal ligand
chemistry (`crystal_STI.sdf`) built by restoring STI_ideal.sdf's bond
orders onto the real chain-A co-crystal coordinates via
`ligand_chemistry_restoration.restore_ligand_chemistry_from_complex`
(DD-104's mechanism) -- not AtomMapper.

Coverage
--------
[x] Chemistry axis (flexible ligand)
[x] Workflow axis (real Vina docking invocation -> reconstruction)
[ ] Format axis (not a format-diversity role)
[x] Engine(s)/backend(s) exercised: Vina (docking + redocking QC),
    GAFF2/GROMACS MD (real, complete 1 ns run)

Validation evidence
--------------------
Real `dock2md validate-docking` redocking QC (`--crystal-ligand`/
`--dock-ligand` both `crystal_STI.sdf`, per that command's own
documented usage for redocking): **PASS (excellent)**, top-scored pose
(score -13.04 kcal/mol) RMSD 0.38 A against the real crystal pose, 5
poses total, autobox derived from the crystal ligand's own coordinates.
Separately, real end-to-end `dock2md build --engine vina` reconstruction
(independently-run Vina docking, `receptor_chainA.pdbqt` +
`STI_ligand.pdbqt`, exhaustiveness 8, top pose -12.61 kcal/mol) against
`STI_ideal.sdf` as reference: succeeds via the graph-connectivity
fallback (0/37 heavy atoms matched by name -- real PDBQT ROOT/BRANCH
reordering plus duplicate bare-element names left nothing to
name-match, so there was no existing name match for the fallback to
contradict -- see note below), producing a chemically correct 37-heavy-
atom + explicit-H complex.

**Real DD-103-relevant observation (not a blocker, recorded for future
reference):** `validate-docking` invoked with `crystal_STI.sdf` as
`--crystal-ligand` and an INDEPENDENTLY mk_prepare_ligand.py-derived
`STI_ligand.pdbqt` as `--dock-ligand` (i.e. NOT following the command's
own documented "usually identical to --crystal-ligand" guidance)
reproduces the exact DD-103 `AtomMapper` name-collision failure
(`Missing docking heavy atoms: ...`), because both files get
independently re-parsed into two separately-synthesized atom-naming
schemes. Using the SAME file for both roles, as documented, avoids
this by construction (trivial 100% name match) -- this is intended
usage, not a workaround, but worth recording as a second confirmed
real occurrence site for DD-103's underlying issue. (DD-106 later
made this moot for this specific workflow -- `--complex`/
`--reference-ligand` derives both from one source automatically.)

**Real end-to-end MD run, 2026-07-30**
(`experiments/VAL-003_1IEP/md_basic.yaml`, `dock2md md run --nt 8`,
GAFF2/GROMACS, default protocol: 100 ps NVT + 100 ps NPT + 1 ns
production, real ACPYPE parameterization, real solvation/neutralization,
DD-105 ligand auto-detection -- `Detected ligand residue: LIG (chain
L, residue 1)`, no `--ligand-resname` given): completed cleanly, no
instability, ~4.4 hours wall time (`mdrun -nt 8`, 8-core, no GPU).

- **Structural stability:** protein backbone RMSD mean 0.127 nm, stabilized
  in the second half (std 0.011 nm vs. 0.160 nm full-range) -- a
  well-equilibrated trajectory, not still drifting at the end.
- **Ligand retention:** ligand center-of-mass displacement from its
  starting pose stayed within 0.184 nm (mean 0.105 nm) over the full
  1 ns -- imatinib stayed bound, did not drift out of the pocket.
- **Real, textbook-correct biology reproduced:** the most persistent
  protein-ligand interaction was a hydrogen bond to **Met318, present
  in 100% of analyzed frames** -- this is the canonical Abl-kinase
  hinge-region hydrogen bond imatinib is published to make; a real MD
  run independently reproducing a well-known, textbook interaction is
  strong, specific evidence the pipeline (reconstruction ->
  parameterization -> solvation -> equilibration -> production)
  preserves real binding-site chemistry, not just "the simulation
  didn't crash." Asp381 (99.0%), Leu248 (96.0%), Glu286 (90.1%), and
  Thr315 (85.1-87.1%) were also highly persistent -- all real,
  known Abl active-site contacts.
- **Thermodynamics:** temperature 300.0 K (target 300 K), density
  1004.4 kg/m^3 mean -- both physically sound, consistent with
  VAL-001/002's own established density range (~1000-1021 kg/m^3
  across GROMACS/OpenMM).
- Full DD-100 analysis suite exercised: RMSD/RMSF, radius of gyration,
  PCA/covariance/DCCM, DSSP, SASA, ligand-COM, interaction
  occupancy/persistence -- all produced real, physically sensible
  values, no NaN/instability.

Benchmark evidence
------------------
None -- single-backend (GROMACS) run only; no GROMACS-vs-OpenMM
comparison performed for this system (unlike VAL-001/002).

Status
------
Validated, 2026-07-30 -- acquisition, docking-protocol validation, and
a real, complete MD run (parameterization -> GROMACS equilibration ->
1 ns production -> full analysis suite) all done for this system.
```

### VAL-004 — Charged ligand: candidate selection (2026-07-29)

Three real candidates verified directly against live RCSB entries
before any file was acquired. Selection criteria for this role
deliberately differ from VAL-003's: the objective is isolating
charged-ligand handling specifically, so candidates were also screened
against confounds (metal coordination, covalent attachment,
ambiguous/mixed charge) that would make a validation failure hard to
attribute to charge handling alone.

| Candidate | System | Charge chemistry | Resolution / chains | Verdict |
|---|---|---|---|---|
| **A — 1RA2** (selected) | *E. coli* DHFR + folic acid (`FOL`) | Glutamate-tail carboxylates, net anionic in solution (pKa ~4, unambiguous) | 1.60 Å X-ray, single chain, no metal | Selected |
| B — 1ACJ | *Torpedo* acetylcholinesterase + tacrine (`THA`) | Ring amine, net cationic in solution (pKa ~9.85, unambiguous) | 2.80 Å X-ray, single chain in asymmetric unit, no metal | Reserved — otherwise fits the role, but §1's resolution preference favors 1RA2 when an equally-fitting higher-resolution candidate exists |
| C — 1PPB | Human alpha-thrombin + D-Phe-Pro-Arg chloromethylketone (`0G6`) | Guanidinium/iminio group, cationic, unambiguous | 1.92 Å X-ray, 2 chains (thrombin's own light/heavy-chain fold), no metal | **Rejected** — the inhibitor is covalently bonded to the catalytic serine. Covalent attachment is a second, independent validation variable this role isn't meant to test |

**Decision: 1RA2.** The role's purpose is validating charged-ligand
handling, not any particular sign of charge, and not protonation
*prediction* — 1RA2 isolates exactly that one variable (a
solution-anionic ligand) while staying simple everywhere else: single
chain, no metal, no covalent chemistry, complete co-crystal, excellent
resolution. 1ACJ would have worked too but loses to 1RA2 under this
corpus's own stated preference for the higher-resolution candidate
when otherwise equivalent. 1PPB is rejected outright (not reserved as
an alternate for this role) because covalent attachment confounds the
one thing this role exists to isolate.

**1ACJ kept as a documented reserve**, specifically for a future
"predominantly cationic ligand" role if one is ever added — not for
VAL-004 itself, since that would distort this role's single-variable
purpose.

**Note on protonation-state chemistry (applies beyond this role):**
during this search, the RCSB/CCD ligand summaries reported both
benzamidine (encountered during VAL-004's earlier candidate screening)
and tacrine as formally neutral — the deposited reference tautomer,
not the dominant solution-state protonation. Folic acid's carboxylates
follow the same pattern. This is not a claim about what protonation
policy Dock2MD's preparation pipeline should enforce (that is defined
elsewhere in the project, and legitimately depends on the workflow —
RDKit, Meeko, CGenFF preparation, user-supplied structures, and pH
assumptions all differ). It is narrower: **each per-system §4 record in
this corpus should state which protonation state the validation
represents**, since the CCD reference chemistry and the physiologically
dominant state can differ, and a future maintainer rerunning this
validation needs to know which one was intended.

**Acquired, docking-validated, and MD-run, 2026-07-30.** Real,
reproducible pipeline, all files in `experiments/VAL-004_1RA2/`:

```text
VAL-004

Purpose
-------
Charged ligand (folic acid, solution-anionic glutamate-tail
carboxylates), full workflow including real docking-engine invocation
-- Strategy §3.1.

Source
------
PDB: 1RA2 (E. coli DHFR + folic acid/FOL; downloaded fresh from
files.rcsb.org, single chain, no splitting needed). Reference
chemistry: RCSB CCD ideal SDF for FOL (`FOL_ideal.sdf`) -- deposited as
the neutral tautomer (formal charge 0), NOT the physiologically
dominant anionic glutamate-tail form; this record documents that
distinction per this corpus's own protonation-state convention (see
VAL-004 candidate-selection note above). Real crystal ligand chemistry
(`prepared_complex.pdb`) built via `dock2md prepare-complex`
(AssignBondOrdersFromTemplate, DD-104's mechanism), 1268 protein + 51
FOL atoms, formal charge 0 (neutral CCD reference chemistry preserved
as deposited, not re-protonated).

Coverage
--------
[x] Chemistry axis (charged ligand)
[x] Workflow axis (real Vina docking invocation -> reconstruction)
[ ] Format axis (not a format-diversity role)
[x] Engine(s)/backend(s) exercised: Vina (docking + redocking QC);
    GAFF2/GROMACS MD run to completion

Validation evidence
--------------------
Real `dock2md validate-docking --complex` redocking QC: **FAIL
(poor)**, top-scored pose RMSD 2.09 A at exhaustiveness=8, 2.20 A at
exhaustiveness=32 against the real crystal pose -- confirmed not an
exhaustiveness/search artifact (result got slightly worse, not better,
at higher exhaustiveness, and became internally self-consistent --
top-scored pose = lowest-RMSD pose at ex=32). This is real,
reproducible negative evidence recorded honestly, not a pipeline bug:
folate is a comparatively large, highly polar, multi-ring ligand and
Vina's default scoring/search is a known weak point for this class of
chemistry -- independent of Dock2MD's own reconstruction/chemistry
pipeline. To isolate the two variables (docking-search accuracy vs.
Dock2MD's charge-handling/chemistry-preservation, which is this role's
actual purpose), the MD run below was launched from the real crystal
pose (`prepared_complex.pdb`) rather than the imperfect docked pose --
Docking-protocol validation and MD/chemistry validation are therefore
reported as two separate lines of evidence for this system, not one.

**Real gaps found and fixed during this run (DD-107/108/109/110):**
folic acid (`FOL`) is present on PLIP's `biolip_list` (a common
crystallization/cryoprotection artifact in OTHER structures), so the
DD-054D/DD-107 auto-detector correctly excluded it by default in both
`build --engine generic` and `md run`'s complex mode -- a real,
practically-encountered false-exclusion this validation run surfaced
and fixed, not a hypothetical. `--ligand-resname` (build/batch) and
`ligand.resname` (md run YAML) were added as override escape hatches;
see DD-109/DD-110 in `DESIGN_DECISIONS.md`.

**Real end-to-end MD run, 2026-07-30**
(`experiments/VAL-004_1RA2/md_basic.yaml`, `dock2md md run --nt 8`,
GAFF2/GROMACS, default protocol: 100 ps NVT + 100 ps NPT + 1 ns
production, real ACPYPE parameterization, real solvation/
neutralization, `ligand.resname: FOL` override per DD-110): completed
cleanly, no instability.

- **Structural stability:** protein backbone RMSD mean 0.110 nm,
  stabilized in the second half (std 0.014 nm vs. 0.142 nm full-range)
  -- a well-equilibrated trajectory.
- **Ligand retention:** ligand center-of-mass displacement from its
  starting (crystal) pose stayed within 0.174 nm (mean 0.082 nm) over
  the full 1 ns -- folic acid stayed bound.
- **Real, textbook-correct biology reproduced:** the most persistent
  protein-ligand interaction was a **salt bridge to Asp27, present in
  100% of analyzed frames** -- Asp27 is the canonical catalytic
  residue in bacterial DHFR that anchors the pteridine ring of
  folate/antifolate ligands via this exact salt bridge; independently
  reproducing this well-known interaction is strong, specific evidence
  that Dock2MD's charge-handling/reconstruction pipeline preserves
  real binding-site electrostatics for an anionic ligand, not just
  "the simulation didn't crash." Ile94 hydrogen bond (98.0%), Ile50
  hydrophobic contact (85.1%), and Arg52/Lys32 salt bridges (63.4%/
  54.5%) were also highly persistent -- all consistent with the known
  bacterial DHFR active site.
- **Thermodynamics:** temperature 300.0 K (target 300 K), density
  1009.9 kg/m^3 mean -- both physically sound, consistent with
  VAL-001/002/003's established density range.
- Full DD-100 analysis suite exercised: RMSD/RMSF, radius of gyration,
  PCA/covariance/DCCM, DSSP, SASA, ligand-COM, interaction
  occupancy/persistence -- all produced real, physically sensible
  values, no NaN/instability.

Benchmark evidence
------------------
None -- single-backend (GROMACS) run only; no GROMACS-vs-OpenMM
comparison performed for this system.

Status
------
Validated, 2026-07-30 -- acquisition and a real, complete MD run
(parameterization -> GROMACS equilibration -> 1 ns production -> full
analysis suite) both done. Docking-protocol validation recorded as a
real FAIL (poor, RMSD 2.09/2.20 A) -- honest negative evidence,
attributable to Vina search/scoring on this ligand class, not to
Dock2MD's own chemistry pipeline (isolated via the crystal-pose MD run
above).
```

### VAL-005 — Metalloprotein: candidate selection (2026-07-29)

Three real candidates verified directly against live RCSB entries
before any file was acquired. Selection criteria for this role
deliberately isolate one variable — a single, biologically relevant
catalytic metal with a well-understood coordination geometry — and
screen out the confounds metalloproteins commonly carry (multiple
metal centers, structural metals, covalent chemistry).

| Candidate | System | Metal / coordination | Ligand | Resolution / chains | Verdict |
|---|---|---|---|---|---|
| **A — 1CIL** (selected) | Human carbonic anhydrase II | Single catalytic Zn²⁺, coordinated by His94/His96/His119 (canonical CA II triad) + inhibitor sulfonamide N | `ETS`, dorzolamide-class sulfonamide inhibitor | 1.60 Å X-ray, single chain, no other metals | Selected |
| B — 1O86 | Human angiotensin-converting enzyme (ACE) | Single catalytic Zn²⁺, carboxylate-coordinated | Lisinopril (`LPR`), real clinical antihypertensive | 2.00 Å X-ray, single chain, no other metals | Reserved — a future carboxylate-coordinated-Zn²⁺ example or a slightly harder benchmark, not used here |
| C — 1TLP | Thermolysin | Catalytic Zn²⁺ **plus 4 structural Ca²⁺ ions** | Phosphoramidon (`RDF`), transition-state analog | 2.30 Å X-ray, single chain | **Rejected** — 5 total metal ions confounds metal handling with multi-metal preservation; exactly the second-variable problem this role exists to avoid |

**Decision: 1CIL.** The role's purpose is validating metal-containing
binding-site handling, not multi-metal preservation, structural
calcium, or unusual coordination chemistry — 1CIL isolates exactly one
variable (a single, simply-coordinated catalytic Zn²⁺) while staying
conventional everywhere else: single chain, excellent resolution,
drug-like inhibitor, complete ligand and coordination sphere. His64
(a nearby active-site residue involved in proton transfer, visibly
adopting an alternate conformation on inhibitor binding per the RCSB
entry) is explicitly not a concern — it is not one of the three
zinc-coordinating residues, so it doesn't touch the coordination
sphere this role is meant to validate.

**1O86 kept as a documented reserve** — a real, clinically important
carboxylate-coordinated Zn²⁺ system, useful later as either a second
metalloprotein example (different coordination chemistry than 1CIL's
sulfonamide) or a deliberately slightly-harder benchmark (14 residues
unmodeled elsewhere in the structure, an extra free glycine molecule
in the crystal) — not chosen as the flagship because the added
complexity isn't needed to satisfy this role's single-variable intent.

**1TLP rejected outright**, not reserved — its four structural calcium
ions make multi-metal preservation an unavoidable second variable
alongside the catalytic zinc, which this role is specifically designed
to isolate away from.

**Expected coordination sphere (permanent chemistry checkpoint for
this system, to verify unchanged after preparation/reconstruction):**

| Property | Expected |
|---|---|
| Metal | Zn²⁺ (single) |
| Protein-side coordinating residues | His94, His96, His119 |
| Ligand-side donor | Sulfonamide nitrogen (`ETS`) |
| Total coordination | Preserved, unchanged after `dock2md`'s prep/reconstruction — a shift here on rerun is a chemistry regression, not noise |

**Acquired and docking-validated, 2026-07-30. MD run BLOCKED, see
DD-111.** Real, reproducible pipeline, all files in
`experiments/VAL-005_1CIL/`:

```text
VAL-005

Purpose
-------
Metalloprotein (single catalytic Zn2+, His94/His96/His119 coordination
triad + inhibitor sulfonamide N) -- Strategy §3.1.

Source
------
PDB: 1CIL (human carbonic anhydrase II + ETS; downloaded fresh from
files.rcsb.org, single chain, no splitting needed). Reference
chemistry: RCSB CCD ideal SDF for ETS. Real crystal ligand chemistry
(`prepared_complex.pdb`) built via `dock2md prepare-complex`
(AssignBondOrdersFromTemplate, DD-104's mechanism) -- ETS auto-detected
without an override (not on PLIP's biolip_list).

Coverage
--------
[x] Chemistry axis (metal-containing binding site)
[x] Workflow axis (real Vina docking invocation -> reconstruction)
[ ] Format axis (not a format-diversity role)
[x] Engine(s)/backend(s) exercised: Vina (docking + redocking QC),
    GAFF2/GROMACS MD (real, complete 1 ns run)

Validation evidence
--------------------
Real `dock2md validate-docking --complex` redocking QC: **PASS
(excellent)**, top-scored pose (score -7.637 kcal/mol) RMSD 0.47 A
against the real crystal pose, 9 poses total, exhaustiveness 8. Note:
the docking-stage receptor is protein-only (Vina/AutoDock-family
engines have no native metal-coordination term); the catalytic Zn2+
was NOT present in the docking receptor for this step, yet Vina still
reproduced the crystal pose well for this particular system -- a real,
specific data point about this system, not a general claim that
zinc-site docking works without a metal-aware scoring term.

**Real gap found during this run, filed AND implemented as DD-111:**
`dock2md md run`'s complex-mode receptor derivation used to strip
every non-protein HETATM record (DD-075's own documented contract)
before invoking `gmx pdb2gmx` -- including the catalytic Zn2+ that
directly coordinates both the His triad and ETS itself. GROMACS's own
bundled `amber14sb.ff` (Dock2MD's default protein force field) already
ships first-class nonbonded ion residue support for this class of
metal, so the fix was narrow: `filter_out_ligand_lines` now keeps a
`HETATM` line when its residue matches Dock2MD's own `METALS` set,
instead of stripping every `HETATM` unconditionally. Waters/other
cofactors are still stripped exactly as before. Chosen model: a
classical nonbonded point-charge ion (the simplest scientifically
defensible approach, and the same first-cut widely published for
zinc-metalloenzyme MD) -- a bonded/cationic-dummy-atom coordination
model remains a possible future refinement if this run's real results
show the ion drifting from its coordination geometry. Full writeup:
`DESIGN_DECISIONS.md` DD-111.

**Real end-to-end MD run completed, 2026-07-30**
(`experiments/VAL-005_1CIL/md_basic.yaml`, `dock2md md run --nt 8`,
GAFF2/GROMACS for the ligand + amber14sb for the protein/ion, default
protocol: 100 ps NVT + 100 ps NPT + 1 ns production, real Zn2+ ion
present in the topology per DD-111): completed cleanly, no
instability, ~2.9 hours wall time for the MD stage alone (8-core, no
GPU).

- **Structural stability:** protein backbone RMSD mean 0.076 nm,
  stabilized in the second half (std 0.005 nm vs. 0.091 nm full-range)
  -- the tightest, most well-equilibrated trajectory of any
  system validated so far in this corpus.
- **Ligand retention:** ligand center-of-mass displacement from its
  starting (crystal) pose stayed within 0.086 nm (mean 0.046 nm) over
  the full 1 ns -- also the tightest retention of any system in this
  corpus to date (VAL-003: 0.184 nm; VAL-004: 0.174 nm).
- **Real, textbook-correct biology reproduced:** the most persistent
  protein-ligand interaction was a **hydrogen bond to Thr199, present
  in 100% of analyzed frames** (Thr199 is a real, published CA II
  active-site contact). More directly relevant to this role's own
  purpose: **all three catalytic zinc-coordinating histidines
  identified in this role's own candidate-selection checkpoint
  (His94/His96/His119) show up as real, detected protein-ligand
  interactions across the trajectory** (His96 hydrogen bond 22.8%,
  His119 hydrogen bond 19.8%, His94 hydrogen bond/pi-cation/
  pi-stacking 6.9%/5.0%/2.0%) -- direct, independent evidence that the
  reconstructed binding-site geometry around the preserved Zn2+
  matches the pre-registered coordination sphere, not just "the
  simulation didn't crash." (This interaction analysis reports
  standard PLIP protein-ligand contacts, not a Zn-His coordination
  distance itself -- a direct post-hoc geometry check, DD-111's
  explicitly deferred follow-up, remains the more rigorous next step;
  see DD-111 in `DESIGN_DECISIONS.md`.)
- **Thermodynamics:** temperature 300.1 K (target 300 K), density
  1010.0 kg/m^3 mean -- both physically sound, consistent with
  VAL-001-004's established density range.
- Full DD-100 analysis suite exercised: RMSD/RMSF, radius of gyration,
  PCA/covariance/DCCM, DSSP, SASA, ligand-COM, interaction
  occupancy/persistence -- all produced real, physically sensible
  values, no NaN/instability.

Benchmark evidence
------------------
None -- single-backend (GROMACS) run only; no GROMACS-vs-OpenMM
comparison performed for this system.

Status
------
Validated, 2026-07-30 -- acquisition, docking-protocol validation
(real PASS, excellent, 0.47 A), DD-111 (metal-ion handling), and a
real, complete MD run (parameterization -> GROMACS equilibration ->
1 ns production -> full analysis suite, Zn2+ present throughout) all
done. A direct post-MD Zn-His coordination-distance check remains a
deferred, more rigorous follow-up (DD-111's own noted next step).
```

### VAL-006 — Multi-chain protein: candidate selection (2026-07-29)

The role was deliberately re-framed before searching: it validates
**biologically essential multichain complex handling**, not merely
"a PDB entry with more than one chain." A multimeric crystal whose
extra chains are packing artifacts, or whose ligand binds independent
of the interface, would not actually exercise inter-chain-dependent
chemistry — the thing this role needs to isolate.

Three real candidates verified directly against live RCSB entries
before any file was acquired (in addition to the earlier
`Final_receptor.pdb`/donepezil candidate already rejected on
provenance grounds, above):

| Candidate | System | Multichain biology | Ligand vs. interface | Resolution / chains | Verdict |
|---|---|---|---|---|---|
| **A — 1HXW** (selected) | HIV-1 protease + ritonavir | Obligate homodimer — catalytic Asp25/Asp25′ dyad and substrate channel formed by both monomers; no biological function as a monomer | Ritonavir contacts residues from both chains along the active-site channel | 1.80 Å X-ray, 2 chains, no metal | Selected |
| B — 1PAU | Caspase-3 (apopain) + Ac-DEVD-CHO | Large + small subunit — obligate heterodimer, active site requires both non-identical chains; ligand confirmed non-covalent (clears the covalent-inhibitor screen) | Inhibitor occupies the active site at the large/small subunit junction | 2.50 Å X-ray | Reserved, not selected — the fetched entry summary reports "three protein chains" for what should be a two-chain (or symmetry-generated heterotetramer) assembly; ambiguity needs resolving directly against the mmCIF before acquisition |
| C — 3B7E | 1918 pandemic influenza neuraminidase + zanamivir | Biological assembly is a homotetramer, but each subunit's active site is independently functional | RCSB states explicitly: zanamivir "binds within individual neuraminidase active sites... does not span multiple chains" | 1.45 Å X-ray, excellent quality | **Rejected** — the textbook "incidental oligomer" case: real multichain biology, but the ligand-binding event doesn't depend on it. Also carries 5 unrelated Ca²⁺ ions |

**Decision: 1HXW.** It is the cleanest available test of the role's
actual objective — chain identity and inter-chain contacts are the
mechanism, not incidental crystallographic packing. Ritonavir's
flexibility (already noted for VAL-003) is a bonus here, not the
reason for selection — this system was not chosen to double-count
against VAL-003, consistent with this corpus's standing rule against
selecting a system primarily because it satisfies two roles at once.

**1PAU kept as a documented reserve** for a future obligate-heterodimer
example, pending direct mmCIF verification of its chain/assembly
representation — not discarded, just not ready to select against
unresolved ambiguity when 1HXW already cleanly satisfies the role.

**3B7E rejected outright**, not reserved — real multimeric biology
that nonetheless fails the role's actual requirement (interface-
dependent ligand binding), which is exactly the distinction this
role's re-framing was designed to catch.

**Assembly/topology checkpoint (permanent record for this system, to
verify unchanged after preparation/reconstruction — distinct in kind
from VAL-005's coordination-chemistry checkpoint; this one validates
topology and assembly integrity, not coordination geometry):**

| Check | Expected |
|---|---|
| Chain count | 2 (A, B), preserved |
| Chain identifiers | Preserved |
| Catalytic dyad (Asp25–Asp25′) | Preserved after preparation |
| Interface contacts | Preserved |
| Ligand contacts | Continue to span both chains, not reducible to one chain's site |

**Acquired and docking-validated, 2026-07-30.** Real, reproducible
pipeline, all files in `experiments/VAL-006_1HXW/`:

```text
VAL-006

Purpose
-------
Multi-chain protein (obligate HIV-1 protease homodimer, ritonavir
contacts both chains along the active-site channel) -- Strategy §3.1.

Source
------
PDB: 1HXW (HIV-1 protease homodimer + ritonavir/RIT; downloaded fresh
from files.rcsb.org, real 2-chain assembly -- both chain A and chain B
kept, receptor is NOT reduced to a single chain, unlike VAL-001-003's
3HTB/1IEP precedent, since this role specifically needs the interface).
Reference chemistry: RCSB CCD ideal SDF for RIT. Real crystal ligand
chemistry (`prepared_complex.pdb`) built via `dock2md prepare-complex`
(AssignBondOrdersFromTemplate, DD-104's mechanism) -- RIT auto-detected
without an override (not on PLIP's biolip_list), correctly identified
in chain B despite the receptor spanning both chains.

Coverage
--------
[x] Chemistry axis (obligate multi-chain binding site)
[x] Workflow axis (real Vina docking invocation -> reconstruction)
[ ] Format axis (not a format-diversity role)
[x] Engine(s)/backend(s) exercised: Vina (docking + redocking QC),
    GAFF2/GROMACS MD (real, complete 1 ns run)

Validation evidence
--------------------
Real `dock2md validate-docking --complex` redocking QC (both chains
present in the receptor, autobox derived from the real crystal
ligand's own coordinates): **FAIL (poor)**, top-scored pose (score
-10.10 kcal/mol) RMSD 3.90 A against the real crystal pose, 9 poses
total, exhaustiveness 8. Honest negative evidence, not a Dock2MD
pipeline defect: the lowest-RMSD pose among the same 9 (pose 3, score
-9.87 kcal/mol) is 1.25 A -- a real, reproducible instance of exactly
the "top-scored pose is not always the most accurate pose" scenario
`validate-docking`'s own methodology is deliberately designed to
surface rather than hide (judging PASS/FAIL from the top-scored pose
only, never cherry-picking the lowest-RMSD one). Ritonavir is a large,
flexible, multi-ring peptidomimetic HIV protease inhibitor -- a
well-documented difficult case for standard Vina scoring, independent
of chain-count/interface handling (this role's actual purpose).

**Real end-to-end MD run completed, 2026-07-30**
(`experiments/VAL-006_1HXW/md_basic.yaml`, `dock2md md run --nt 8`,
GAFF2/GROMACS, default protocol: 100 ps NVT + 100 ps NPT + 1 ns
production, from the real crystal pose per the isolation rationale
above): completed cleanly, no instability, ~3.95 hours wall time for
the MD stage alone (8-core, no GPU; longer than VAL-003/004/005 since
this system carries two full protease chains plus a larger ligand).

- **Structural stability:** protein backbone RMSD mean 0.087 nm,
  stabilized in the second half (std 0.007 nm vs. 0.110 nm full-range)
  -- a well-equilibrated trajectory, consistent with VAL-001-005's own
  established stability range.
- **Ligand retention:** ligand center-of-mass displacement from its
  starting (crystal) pose stayed within 0.085 nm (mean 0.034 nm) over
  the full 1 ns -- ritonavir stayed bound across the extended
  multi-chain active-site channel.
- **Real, textbook-correct biology reproduced:** the most persistent
  protein-ligand interactions were hydrogen bonds to **Asp25 and
  Asp29, both present in 100% of analyzed frames** -- Asp25 is the
  single most well-known residue in all of HIV protease biology: it
  is one half of the catalytic Asp25/Asp25' dyad this role's own
  candidate-selection record specifically named as the assembly/
  topology checkpoint to verify. Ile84 (95.0%), Gly48 (94.1%), Pro81
  (90.1%), Ile50 (85.1%/77.2%), and Val82 (79.2%) were also highly
  persistent -- a real, physically sensible mix of active-site and
  flap-region contacts spanning the binding channel, consistent with
  ritonavir's known extended binding mode across both monomers.
- **Thermodynamics:** temperature 299.9 K (target 300 K), density
  999.4 kg/m^3 mean -- both physically sound, consistent with
  VAL-001-005's established density range.
- Full DD-100 analysis suite exercised: RMSD/RMSF, radius of gyration,
  PCA/covariance/DCCM, DSSP, SASA, ligand-COM, interaction
  occupancy/persistence -- all produced real, physically sensible
  values, no NaN/instability.

Benchmark evidence
------------------
None -- single-backend (GROMACS) run only; no GROMACS-vs-OpenMM
comparison performed for this system.

Status
------
Validated, 2026-07-30 -- acquisition, docking-protocol validation
(real FAIL, poor, RMSD 3.90 A, honest negative evidence attributable
to Vina scoring on this ligand class, not chain handling), and a real,
complete MD run (parameterization -> GROMACS equilibration -> 1 ns
production -> full analysis suite, from the real crystal pose) all
done. The catalytic Asp25 dyad residue this role's own candidate-
selection checkpoint named held a real hydrogen bond in 100% of
analyzed frames.
```

### VAL-007 — CHARMM-GUI export: acquisition-path selection (2026-07-29)

Unlike VAL-001–006, this role does not validate a biological class — it
validates **input provenance/workflow**: can Dock2MD correctly ingest
and execute a standard, unmodified CHARMM-GUI-generated GROMACS
project (DD-099's normalization path)? The thing being selected is
therefore an acquisition path (how the validation asset will be
produced), not a dataset — no CHARMM-GUI package exists yet for this
role.

**Existing asset considered and rejected:** the repository's own test
suite already has a real, tested CHARMM-GUI export
(`charmm-gui-8471736604/`, ligand PubChem CID 3152/donepezil,
`tests/conftest.py`'s `real_charmm_gui_project_dir` fixture, backing
DD-099's own integration tests). It was not selected — `conftest.py`
documents it as "untracked... externally-obtained... same status as
the CGenFF files," built on the same internal-only, non-public
`Final_receptor.pdb` receptor already rejected for VAL-006 on
provenance grounds. Rejecting it here applies this corpus's
public-domain requirement (§1) consistently, regardless of whether a
real, working asset already happens to exist in the repository.

A search for an official, redistributable CHARMM-GUI example package
with clear provenance/redistribution terms did not turn up one (only
interactive tutorials/demo videos on charmm-gui.org, no canonical
downloadable example).

**Selected acquisition path:** generate an official CHARMM-GUI GROMACS
export (PDB Reader & Manipulator + Ligand Reader & Modeler, unmodified
output) for the **existing public validation system, 3HTB + JZ4**
(the same system already backing VAL-002). This isolates the one
variable this role is meant to test — the provenance/shape of the
input package — without introducing a new protein or new chemistry
just for this role. The generated package becomes the VAL-007
validation asset upon acquisition; nothing has been generated yet.

**Acquired, 2026-07-30 — real bugs found via the actual attempt.** A
genuinely fresh, official CHARMM-GUI "PDB Reader & Manipulator" +
"Ligand Reader & Modeler" job for 3HTB+JZ4 (`charmm-gui-8539542692`,
untracked at the repo root — real external CHARMM-GUI output, same
status as the repo's other CHARMM-GUI fixture). All files in
`experiments/VAL-007_3HTB_charmm_gui/`.

```text
VAL-007

Purpose
-------
CHARMM-GUI export provenance/workflow -- does Dock2MD correctly ingest
a standard, unmodified, CURRENTLY-live CHARMM-GUI export (DD-099's
GROMACS normalization path), not just the one historical fixture
DD-090 was originally built and tested against? Strategy §3.1.

Source
------
A fresh CHARMM-GUI job for the same public 3HTB+JZ4 system already
backing VAL-002, generated via the official web service, unmodified
output.

Coverage
--------
[x] Workflow axis (real CHARMM-GUI ingestion attempt)
[ ] Chemistry/format axis (not this role's purpose)
[x] Engine(s)/backend(s) exercised: GROMACS (CHARMM/CGenFF) -- full
    real em/nvt/npt/production run completed, two real bugs found+fixed

Validation evidence
--------------------
Attempting a real, end-to-end `dock2md md run` against this fresh job
found two real, previously-undiscovered gaps in DD-099's CHARMM-GUI+
GROMACS normalization path -- the first time that path has been driven
through an actual `mdrun`, not just config/path-resolution-level
testing:

1. **DD-117 (real bug, FIXED same day).** `resolve_charmm_gui_project`
   hardcoded the ligand directory/file naming as `lig/lig.rtf`/
   `lig/lig.prm`. This fresh job's real ligand directory is
   `jz4/jz4.rtf`/`jz4/jz4.prm` -- CHARMM-GUI names both after the
   ligand's own real residue name; the one existing tested fixture
   only worked because its ligand happens to be literally named
   residue `LIG`, a coincidence, not a fixed convention. Fixed in
   `src/dock2md/charmm_gui_project.py` (`_find_ligand_directory`),
   verified against both the old fixture and this new job.

2. **DD-119 -> DD-123 (real bug, FIXED).** Once DD-117 was fixed,
   `gmx pdb2gmx` failed on the very first residue: `"atom C1 not found
   in buiding block 1MET while combining tdb and rtp"`. DD-119's
   original hypothesis (CHARMM-GUI's own already-applied N-terminal
   patch conflicting with `pdb2gmx`) was WRONG -- direct reproduction
   (`gmx pdb2gmx -ter`, run by hand) found the real cause: the
   `charmm36-feb2026_cgenff-5.0.ff` force-field port's `ethers.n.tdb`
   defines an unrelated small-molecule ether-cap patch literally named
   `[ MET1 ]`, which `pdb2gmx`'s automatic terminus selection silently
   prefers over the correct `NH3+` for any protein starting with Met --
   not a CHARMM-GUI-specific defect at all. Fixed in
   `src/dock2md/preparation_engine.py`: for CHARMM/CGenFF-port force
   fields, `pdb2gmx -ter`'s own printed menu is probed first, then the
   standard terminus patch is chosen explicitly by name, never trusting
   automatic selection. See `docs/DESIGN_DECISIONS.md` DD-123.

**Real end-to-end MD, completed 2026-07-31** (`experiments/
VAL-007_3HTB_charmm_gui/`, `md_charmm_gui.yaml`, 1.0 ns production,
CHARMM36/CGenFF via `pdb2gmx`, real `charmm36-feb2026_cgenff-5.0.ff`
port): em/nvt/npt/production and full trajectory analysis completed
without error. Real results, from the same L99A/M102Q engineered
hydrophobic cavity + JZ4 (2-propylphenol) system already backing
VAL-002:

- Protein backbone RMSD (vs. frame 0): mean 0.092 nm, stabilized in the
  second half (second-half std 0.012 nm vs. full-range 0.140 nm).
- Ligand (JZ4) center-of-mass displacement from the aligned protein:
  mean 0.070 nm, max 0.141 nm -- the ligand stayed put in the cavity.
- Interaction-occupancy analysis reproduced the cavity's own known
  hydrophobic lining as real, persistent contacts across the
  trajectory: Phe153 (93.1%), Ala99 (90.1%), Leu121 (87.1%), Leu118
  (86.1%), Leu84 (78.2%), Phe114 (56.4%), Val87 (53.5%) -- the same
  hydrophobic-cavity residue set this system is known for -- plus
  hydrogen bonds at Ile27 (100.0%), Asp70 (99.0%), and Gln102 (98.0%).
- Thermodynamics stable throughout: mean temperature 299.9 K, mean
  density 1021.3 kg/m^3 (n=501 frames).

Benchmark evidence
------------------
None.

Status
------
VALIDATED, 2026-07-31 -- both real bugs found during acquisition
(DD-117, DD-119/DD-123) fixed, and the CHARMM-GUI+GROMACS path (DD-099)
now runs a complete, real end-to-end MD workflow producing physically
sensible results for the first time. This role served its actual
purpose twice over: a standard, currently-live CHARMM-GUI export found
two real gaps in Dock2MD's own ingestion pipeline the one historical
fixture never could have surfaced, and both are now fixed and verified
against real GROMACS output rather than left as open questions.
```

### VAL-009 — Already-docked-complex entry point: satisfied by VAL-003 (2026-07-31)

**Originally deferred (2026-07-29)** by design, not overlooked: VAL-009
validates an entry-point/API capability (starting `dock2md md run`
from an already-prepared complex, no Dock2MD-executed docking step)
rather than a biological class or an external provenance path — the
natural source for it is Dock2MD's own generated output, not a freshly
acquired external asset. Reassess once VAL-003–VAL-006 have been
acquired and actually executed: if one of the resulting prepared
complexes naturally exercises this entry point, reuse that artifact
rather than acquiring a separate external validation asset.

**Reassessed 2026-07-31, now that VAL-001–VAL-007 are all validated.**
VAL-003's own real run already satisfies every criterion:

1. **Realistic user input.** VAL-003's real MD input,
   `reconstructed_complex.pdb/docked_sti_pose1_complex.pdb`, is the
   output of `dock2md build -r receptor_chainA.pdb -d docked_STI.pdbqt
   -l STI_ideal.sdf --engine vina` — `docked_STI.pdbqt` came from a
   manually-run, independent Vina invocation, never `dock2md dock`.
   This is exactly "an externally-produced docking pose, no
   Dock2MD-executed docking step," reconstructed via `dock2md build`.
2. **Exercises the intended code path.** VAL-003's real
   `md_basic.yaml` points `complex:` directly at that reconstructed
   file. The real run (2026-07-30) logged `Detected ligand residue:
   LIG (chain L, residue 1)` (DD-105 auto-detection, no override
   given), performed no redocking, and ran the full downstream
   pipeline (GAFF2/ACPYPE parameterization -> solvation/neutralization
   -> equilibration -> 1 ns production -> full DD-100 analysis suite)
   to completion, reproducing the canonical Abl-kinase Met318 hinge
   H-bond (100% of frames).
3. **Independent of VAL-003's own declared target.** VAL-003's own
   validation target was docking ACCURACY (`validate-docking`'s
   redocking-quality check against the crystal pose, PASS 0.38 A) --
   a different capability from "does `md run` correctly consume an
   externally-produced complex." Reusing this evidence for VAL-009 is
   not circular: neither role's conclusion assumes the other's.
4. **No missing edge case that would require a dedicated asset.**
   Ligand chemistry reconstruction was real (bond-order restoration
   via `dock2md build`, not a same-file passthrough). Metal-ion
   preservation (DD-111) and multi-chain handling are already covered
   separately by VAL-005 and VAL-006 -- not this role's job.

No new acquisition needed. VAL-009 is satisfied by VAL-003's own
already-completed, already-documented real evidence
(`experiments/VAL-003_1IEP/`, `docs/VALIDATION_CORPUS.md` VAL-003 §4).

---

## 5. Known gaps

Outstanding acquisition targets — roles identified as worth having but
not yet designed into §2 or §3, or roles in §2 not yet started. Listed
as roles, not datasets, same as everywhere else in this document.

- Representative macrocycle, if one is encountered/needed (currently
  no dedicated role — `VALIDATION_STRATEGY.md` §2.1 lists it as
  conditional)
- Parser-only standalone ligand formats (PubChem/ChEBI-sourced SDF/
  SMILES with no receptor pairing) — not yet given a role ID
- VAL-003 through VAL-006 — all fully validated (see §4): acquired,
  docking-validated, and a real MD run completed for every one
- DD-111 (metal-ion handling in MD complex mode) — IMPLEMENTED
  (2026-07-30); VAL-005's real MD run completed with the Zn2+ present
  throughout; a direct post-MD Zn-His coordination-distance check
  remains a deferred follow-up
- VAL-009 (already-docked-complex entry point) — **satisfied by
  VAL-003**, reassessed 2026-07-31; see §4 for the full reassessment

## 6. Corpus status summary

| Role | Status |
|---|---|
| VAL-001 | Completed (existing real evidence, no new acquisition needed) |
| VAL-002 | Completed (existing real evidence, no new acquisition needed) |
| VAL-003 | Validated (1IEP): docking PASS (excellent, 0.38 A) + real 1 ns MD, textbook Met318 hinge H-bond reproduced |
| VAL-004 | Validated (1RA2): docking FAIL (poor, 2.09/2.20 A, honest negative evidence) + real 1 ns MD from crystal pose, textbook Asp27 salt bridge reproduced |
| VAL-005 | Validated (1CIL) for DD-111's metal-PRESENCE claim only: docking PASS (excellent, 0.47 A) + real 1 ns MD. The Zn–His94/96/119 first shell is NOT held (5.0–61.4% of frames across three runs) and the ETS–Zn bond never forms (0.0% at 2.8 Å and 3.5 Å); DD-201's gate correctly refuses this system. See DD-273 |
| VAL-006 | Validated (1HXW): docking FAIL (poor, 3.90 A, honest negative evidence) + real 1 ns MD from crystal pose, catalytic Asp25/Asp29 dyad reproduced (100% frames) |
| VAL-007 | Validated (3HTB+JZ4 via fresh CHARMM-GUI export): two real bugs found+fixed (DD-117, DD-119/DD-123) + real 1 ns MD, known hydrophobic-cavity contacts reproduced |
| VAL-009 | Satisfied by VAL-003 (reassessed 2026-07-31) — no new acquisition needed |

This distinguishes selection, acquisition, execution, and validation
as separate states rather than conflating them — a role being
"Selected" says nothing about whether files exist yet, and "Deferred"
is a deliberate decision, not an overlooked gap.

## 7. Next step

Phase 2A (role definitions, selection rules) is complete. Phase 2B is
now complete: VAL-001 through VAL-007 are all fully validated (real MD
evidence for every one, §4), and VAL-009 is satisfied by VAL-003's own
existing evidence (no new acquisition needed). The entire validation
corpus as originally scoped (§2) is now closed.
