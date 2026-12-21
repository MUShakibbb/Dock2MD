# Documentation Index

A navigation aid, not new documentation. This repository's `docs/`
directory has grown large enough that "which file actually answers my
question" is no longer obvious from filenames alone. This index
answers three things for each document: what it's for, when to read
it, and whether it's **normative** (governs how the code must behave —
diverging from it without deliberately revisiting it is a bug) or
**informative** (explains, records, or plans, but doesn't itself
constrain the code).

## Start here, by reason for reading

- **What Dock2MD is, why it exists and what it can and cannot do** →
  [`../README.md`](../README.md) (the problem, the stages, the design
  discipline, scope and limits), then [`FEATURES.md`](FEATURES.md) (every
  capability with its maturity and evidence, and the automatic choices
  that are exceptions to the discipline, section 8).
- **Installing/using Dock2MD for the first time** →
  [`INSTALL.md`](INSTALL.md), then [`QUICKSTART.md`](QUICKSTART.md).
- **Using Dock2MD from AI coding agents or automated pipelines** →
  [`../AI_AGENT_GUIDE.md`](../AI_AGENT_GUIDE.md) (single-file technical
  manual: workflow decision trees, force-field × engine × OS matrix,
  all 29 commands, all 13 YAML templates, output schemas, error/remediation
  table, and validated recipes).
- **Learning the full CLI/YAML surface** → [`USAGE.md`](USAGE.md).
- **Contributing code** → [`../CONTRIBUTING.md`](../CONTRIBUTING.md)
  first, then [`DESIGN_DECISIONS.md`](DESIGN_DECISIONS.md) for the
  module you're touching.
- **Understanding the MD module specifically** →
  [`MD_OVERVIEW.md`](MD_OVERVIEW.md) (single-document walkthrough),
  then [`MD_ARCHITECTURE.md`](MD_ARCHITECTURE.md) for the full pipeline
  detail.
- **Understanding complex/chemistry reconstruction** →
  [`COMPLEX_GENERATION.md`](COMPLEX_GENERATION.md).
- **Checking what's actually been verified vs. claimed** →
  [`EVIDENCE_LEDGER.md`](EVIDENCE_LEDGER.md).
- **Preparing a publication or manuscript** → the publication-planning
  documents are no longer kept in this repository; see "Removed
  documents" below. Trace every number to
  [`EVIDENCE_LEDGER.md`](EVIDENCE_LEDGER.md).

## Normative

Governs how the code must behave. If you're changing something these
documents describe, either match what's already decided or add a new
entry that deliberately revisits it — don't silently diverge.

| Document | What it's for |
|---|---|
| [`DESIGN_DECISIONS.md`](DESIGN_DECISIONS.md) | The authoritative record of *why* Dock2MD is built the way it is — every non-obvious architectural choice, what was rejected, and why. Numbered `DD-NNN`. |
| [`EVIDENCE_LEDGER.md`](EVIDENCE_LEDGER.md) | The authoritative record of *what has been verified*, and how. Numbered `EV-*`. This path is an index; the entries are in five parts (`part1`–`part5`) under `docs/evidence/`. Companion to `DESIGN_DECISIONS.md` — decisions cite evidence, evidence doesn't repeat decisions. |
| [`DESIGN_NOTES.md`](DESIGN_NOTES.md) | Investigated design questions answered *no*, and questions not yet ready for a DD number. Numbered `DN-NNN`. Keeps `DESIGN_DECISIONS.md` from filling up with entries that only record a refusal; a note is promoted to a DD if the question keeps coming back or the answer changes. |
| [`USAGE.md`](USAGE.md) | The CLI/YAML reference, verified directly against the actual `argparse` definitions — treat any divergence from real CLI behavior as a documentation bug, not the other way around. Companion root-level guides: [`../Dock2MD Command Reference.md`](../Dock2MD%20Command%20Reference.md) and [`../Dock2MD Getting Started Guide.md`](../Dock2MD%20Getting%20Started%20Guide.md). |

## MD module reference

Describe an already-frozen architecture (`DESIGN_DECISIONS.md`
DD-063A through DD-070/DD-087) in more readable/topical form.
Informative — the DDs are the source of truth if these ever disagree.

| Document | What it's for |
|---|---|
| [`MD_OVERVIEW.md`](MD_OVERVIEW.md) | Single-document walkthrough of the whole MD module — read this first if you only read one. |
| [`MD_ARCHITECTURE.md`](MD_ARCHITECTURE.md) | Full pipeline detail: every component, its responsibility, and the typed data flow between them. |
| [`MD_AMBER_GAFF2_WORKFLOW.md`](MD_AMBER_GAFF2_WORKFLOW.md) / [`MD_CHARMM36_CGENFF_WORKFLOW.md`](MD_CHARMM36_CGENFF_WORKFLOW.md) | Per-ecosystem: is Dock2MD's automated parameterization equivalent to the conventional manual workflow it replaces? |
| [`MD_PROBLEMS_SOLVED.md`](MD_PROBLEMS_SOLVED.md) | Troubleshooting/postmortem catalog — real bugs found during MD development, root cause, fix. |
| [`MD_VALIDATION_EVIDENCE.md`](MD_VALIDATION_EVIDENCE.md) | What's been verified vs. assumed in the MD module, organized by claim — feeds `EVIDENCE_LEDGER.md`'s `EV-MD-*` entries. |
| [`FEATURES.md`](FEATURES.md) | Package-wide feature inventory: what Dock2MD can do, how mature each feature is (stable / experimental / read-only), and which decision or evidence entry backs it. Also holds the detailed feature text, scientific rationale and workflow diagrams that used to be in the README. |
| [`DOCKING_INPUT_SUPPORT.md`](DOCKING_INPUT_SUPPORT.md) | Per-engine details of how pre-existing docking output is read (Vina, rDock, Smina, GNINA, Glide, AutoDock4, GOLD). |
| [`MD_FEATURE_INVENTORY.md`](MD_FEATURE_INVENTORY.md) | Complete capability list of the MD subsystem: implemented / partially implemented / deferred. For the package-wide overview see `FEATURES.md`. |
| [`MD_YAML_CAPABILITY_MATRIX.md`](MD_YAML_CAPABILITY_MATRIX.md) | Key-by-key inventory of the `md run` YAML schema: what the parser accepts (and how strictly), what actually consumes it, and which shipped template documents it. **The authority on MD input**: carries the input-form × force-field × engine support matrix, the DD-167 old→new vocabulary mapping, the ligand-resname policy across all three entry points, the open validation defects, and the method used to prove the DD-167/DD-168 redesign changed no behavior. Companion to `YAML_DESIGN_PRINCIPLES.md`, which says *how* to redesign a template. |
| [`COMPLEX_GENERATION.md`](COMPLEX_GENERATION.md) | Dock2MD's core scientific differentiator — chemistry-faithful complex reconstruction, the layer everything else feeds from or into. |

## Methodology (governs process, not code behavior)

Defines *how* a project activity is carried out — not a
`DESIGN_DECISIONS.md` entry because it doesn't change what the
software does.

| Document | What it's for |
|---|---|
| [`VALIDATION_FRAMEWORK.md`](VALIDATION_FRAMEWORK.md) | **Read first of the three.** Why Dock2MD is validated the way it is: the conservation claim, reconstruction validation as a discipline distinct from docking/scoring/MD validation, the two truth regimes, evidence strength levels E1–E5, the Transformation Ledger, the T0–T3 tier architecture, metrics, failure taxonomy, and the corpus roadmap. |
| [`VALIDATION_STRATEGY.md`](VALIDATION_STRATEGY.md) | The policy layer: selection criteria for admitting a system to the corpus, external vs. generated asset split, record-keeping and maintenance rules. Flagship systems are chosen against this document's criteria, not before it. |
| [`VALIDATION_CORPUS.md`](VALIDATION_CORPUS.md) | The human-readable registry: per-system acquisition provenance, candidate-selection reasoning, and validation records. Machine-readable twin is `validation/corpus.yaml`. |
| [`PHARMACOPHORE_FEATURE_FIX_ACCEPTANCE_CRITERIA.md`](PHARMACOPHORE_FEATURE_FIX_ACCEPTANCE_CRITERIA.md) | Frozen before implementation (2026-10-22): intended behaviour and gating criteria G0–G8 for the combined run-time correction of DD-420 (hydrophobic points) and DD-422 (aromatic points on non-aromatic rings). It may be tightened by addenda, never loosened. |

## UOX chemistry-fidelity benchmark campaign (2026-09, closed)

The two-arm 4 × 100 ns production benchmark on urate oxidase / 8-azaxanthine,
closed on 2026-10-01 (`EV-UOX-009`). The pre-registration is the frozen
authority; everything else is subordinate to it by its own terms.

| Document | What it's for |
|---|---|
| [`UOX_BENCHMARK_PREREGISTRATION.md`](UOX_BENCHMARK_PREREGISTRATION.md) | **The authority.** Design, endpoints, thresholds, stopping rules — frozen before anything ran; amendments may only tighten. |
| [`UOX_CAMPAIGN.md`](UOX_CAMPAIGN.md) | **The one document describing the whole run**: what it asked and found, then eight parts in order — the pre-registered interaction set, the chloride decision, construction qualification, the 25 ns gate and the PBC defect, the frozen analysis plan, the production runbook, and the handover. A table at its top maps each former file name to its part. |

## Historical proposals (implemented, kept as design record)

Were the actual pre-implementation design document for a now-shipped
feature. Read for *why* a shipped feature looks the way it does; the
corresponding `DESIGN_DECISIONS.md` entry is still the normative
record of the decision itself.

| Document | Status |
|---|---|
| [`RANKING_REDESIGN_PROPOSAL.md`](RANKING_REDESIGN_PROPOSAL.md) | **Architecturally frozen, implementation still in progress** — check current state before assuming this reflects shipped behavior. |

## Design research (cited background for a frozen DD)

Research input that a `DESIGN_DECISIONS.md` entry cites as evidence.
Informative — `DESIGN_DECISIONS.md` is the normative record; this is
its background research, kept as its own document rather than
inlined.

| Document | What it's for |
|---|---|
| [`BACKEND_ABSTRACTION_AUDIT.md`](BACKEND_ABSTRACTION_AUDIT.md) | Source-level audit of OpenMMDL/BioBB's (lack of) multi-engine abstraction — cited evidence for DD-080 (engine-independent protocol vocabulary), frozen 2026-07-20. |

## Completed experiment record

The publication-planning and strategy documents that used to be listed
under "Publication / positioning" were moved out of this repository on
2026-10-01; see "Removed documents" below. One experiment record stays
here because the evidence ledger defers to it for its exact results.

| Document | What it's for |
|---|---|
| [`CROSS_ECOSYSTEM_CONSISTENCY.md`](CROSS_ECOSYSTEM_CONSISTENCY.md) | Real, completed experiment: GAFF2/CGenFF/OpenFF orchestration-consistency validation. The exact results behind `EV-MD-023` and `EV-MD-024`. |

## Onboarding

| Document | What it's for |
|---|---|
| [`../AI_AGENT_GUIDE.md`](../AI_AGENT_GUIDE.md) | Single-file AI-agent & pipeline manual: workflow decision trees, force-field × engine × OS compatibility matrix, complete CLI/YAML/output/error reference, and validated recipes. |
| [`INSTALL.md`](INSTALL.md) | Verified install steps, platform support, dev/test setup. |
| [`QUICKSTART.md`](QUICKSTART.md) | First docking run and first real MD run, ~5 minutes to ~25 minutes respectively. |

## Removed documents

These files were removed on 2026-10-01 because the repository no longer needs
them. Eight of them are internal publication-planning or strategy documents
and were *moved* to the owner's private manuscript repository rather than
discarded (marked "moved" below). Eight UOX documents were *merged* into
[`UOX_CAMPAIGN.md`](UOX_CAMPAIGN.md) (marked "merged"); the rest were deleted.
The decision and evidence ledgers (and a few frozen documents) still mention
them by name; those mentions are historical and are not rewritten. The pre-`v0.5.0`
development archive holding those removed documents is retained privately and is
available to editors and reviewers upon request.

| Removed file | What it was |
|---|---|
| `AGENT_CONTEXT.md` | Pointer to the maintainers' agent instructions (kept outside the repository since 2026-11-01). |
| `MD_CHECKPOINT_CONTINUATION_PROPOSAL.md` | Design proposal for checkpoint continuation; implemented as DD-076. |
| `MD_INPUT_MODEL_PROPOSAL.md` | Design proposal for the simplified MD input model; implemented as DD-075, later restructured by DD-167/DD-168. |
| `UOX_CHARMM_GUI_INSTRUCTIONS.md` | Run sheet for the CHARMM-GUI route, superseded 2026-09-03 by the AMBER14SB + GAFF2 route. |
| `UOX_PRODUCTION_READINESS.md` | Storage inventory and launch blockers before the UOX production campaign. |
| `INTERFACE_CONSISTENCY_AUDIT_2026Q3.md` | Q3 audit of CLI/YAML/manifest consistency for docking and screening. |
| `V1_RELEASE_CRITERIA.md` | Moved. Draft v1.0 checklist, last refreshed 2026-07-20. |
| `VALIDATION_COVERAGE_MATRIX.md` | Which corpus systems exercise which validation dimension. |
| `FRAMING_NOTES.md` | Moved. Append-only scrapbook of framing sentences. |
| `PUBLICATION_READINESS.md` | Moved. Master pre-publication assessment: contributions, weaknesses, evidence strength, missing experiments, standing non-goals. |
| `COMPETITIVE_LANDSCAPE.md` | Moved. BioBB / OpenMMDL / PMX capability comparison and a draft contribution statement. |
| `PUBLICATION_SCOPE.md` | Moved. Scope freeze for the first manuscript: primary claim, claim matrix with evidence anchors, explicit exclusions. |
| `PUBLICATION_ARGUMENT_CHEMISTRY_FIDELITY.md` | Moved. The chemistry-fidelity argument in manuscript order, no new measurement. |
| `ENGINEERING_ROADMAP.md` | Moved. Strategic engineering roadmap: positioning, non-goals, open owner decisions. Last refreshed 2026-07-22. |
| `MD_SCIENTIFIC_CONTRIBUTION.md` | Moved. What the MD module contributes relative to manual practice, plus publication-oriented notes and limitations. |
| `UOX_EXPECTED_INTERACTION_SET.md` | Merged into `UOX_CAMPAIGN.md`, Part 1. |
| `UOX_OPEN3_CHLORIDE_RESOLUTION.md` | Merged into `UOX_CAMPAIGN.md`, Part 2. |
| `UOX_CONSTRUCTION_QUALIFICATION.md` | Merged into `UOX_CAMPAIGN.md`, Part 3. |
| `UOX_GATE_DIAGNOSTIC_REPORT.md` | Merged into `UOX_CAMPAIGN.md`, Part 4. |
| `UOX_PBC_ROOT_CAUSE_REPORT.md` | Merged into `UOX_CAMPAIGN.md`, Part 5. |
| `UOX_ANALYSIS_PLAN.md` | Merged into `UOX_CAMPAIGN.md`, Part 6. |
| `UOX_PRODUCTION_RUNBOOK.md` | Merged into `UOX_CAMPAIGN.md`, Part 7. |
| `UOX_PRODUCTION_HANDOVER.md` | Merged into `UOX_CAMPAIGN.md`, Part 8 (excerpt; the rest was superseded by Part 7). |
| `DHODH_TOP20_BENCHMARK.md` | Deleted, not moved. Record of a single 312-compound library-scale run (294/312 reconstructed, 433 compounds/min). `EV-PLIP-102` summarises it (archived in the pre-`v0.5.0` development history). |
| `AI_GIT_POLICY.md` | Moved outside the repository (2026-11-23). Maintainer-internal AI Git operating policy; public contributor rules live in [`../CONTRIBUTING.md`](../CONTRIBUTING.md). |
| `GCP_VM_DECOMMISSION_AND_REBUILD.md` | Moved outside the repository (2026-11-23). Internal cloud-VM decommission and private archive record from the 2026-09 UOX campaign. |
| `DISCOVERABILITY_AUDIT_2026Q3.md` | Deleted (2026-11-23). Q3 internal CLI discoverability audit (sibling of `INTERFACE_CONSISTENCY_AUDIT_2026Q3.md`). |

---

Keeping this index accurate is part of the same discipline
`DESIGN_DECISIONS.md`/`EVIDENCE_LEDGER.md` already follow: when a
document's status changes (a proposal ships, a working document
becomes public-ready, a new document is added), update its row here in
the same change, not as a later cleanup pass.
