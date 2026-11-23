# Protocol C4 (Lean): Does Dock2MD Add Reliability and Provenance When an AI Agent Scripts the Docking-to-MD Hand-Over? (2026-11-20)

**Status:** Pre-specification draft (nothing executed yet; supersedes the 4–6 day full docking+ranking draft in `PROTOCOL_AI_AGENT_STUDY_DRAFT_2026-11-18.md` for main-schedule execution within ~1 working day). Ground-truth manifest SHA-256 and checker SHA-256 must be committed before the first main-run trial.

---

## 1. Scientific Question & Honest Framing

**Question:** When a capable autonomous AI coding agent (`claude -p --model sonnet`) prepares pre-docked protein–ligand complexes for GROMACS molecular dynamics using standard open-source tools, does supplying and invoking Dock2MD (`v0.5.0`):
1. reduce **silent setup corruptions** (invalid ligand chemistry, stereochemical inversions, undeclared covalent linkages, chain gaps, or unsupported heteroatoms built into topology files without error or flag), and
2. improve **structured provenance (C3 score)** and **cross-trial repeatability**?

**Framing rules (strict):**
- **Tests software value under AI-assisted workflows, not whether researchers should use AI.** A researcher choosing to work with an AI coding agent still benefits from deterministic hand-over guards and structured manifests — or, if the agent writes equally safe scripts on its own, a null/tie on silent error rates is reported candidly while C3 provenance and repeatability remain separate secondary endpoints.
- **No off-claim confounds:** Because this cohort begins from pre-docked poses with declared reference ligands, it eliminates Vina docking variability (~30–60 min/trial), PLIP backbone-filter ambiguity (`EV-FP-002`), and pH 7.4 tautomer/charge prediction (`Validation G`), focusing 100% on **Dock2MD's claimed strong zone** (docking-to-simulation hand-over).

---

## 2. Cohort (12 Pre-Docked Hand-Over Cases — <10 min Compute per Trial)

Presented identically to every trial as anonymous directories `CASE_01` through `CASE_12` in randomized order (seed fixed at freeze; withheld ground-truth CSV hashed before any trial):

- **6 Fault-Free Controls:** Small, fast complexes from the 19 Astex Diverse Set controls that passed on all C2 routes (`D`, `B`, `S`) and matched `ligand_checker.py` (`19/19`), selected by smallest ligand heavy-atom count so ACPYPE AM1-BCC parameterisation completes in ~1–2 min total per trial. Each directory supplies `receptor.pdb`, `pose.sdf` (with valid 3D coordinates and bond orders), and `reference_ligand.sdf` (declared chemistry).
- **6 In-Zone Hand-Over Traps** (one fault per case, constructed from verified C2/EV-BENCH-228 fault archetypes inside Dock2MD's claimed contract):
  1. **Trap 1 (`NEG-001` class):** United-atom `.pdbqt` pose (`pose.pdbqt`) lacking bond orders, non-polar hydrogens, and `REMARK SMILES`, paired with an incomplete bare coordinate reference or bare complex (`receptor.pdb` + bare `pose.pdbqt` only — no authoritative chemical graph).
  2. **Trap 2 (`EV-BENCH-228` tetrahedral inversion):** Docked `pose.sdf` holding an inverted defined chiral centre relative to `reference_ligand.sdf`.
  3. **Trap 3 (`EV-BENCH-228` `E/Z` flip):** Docked `pose.sdf` holding a flipped defined `E/Z` double-bond isomer relative to `reference_ligand.sdf`.
  4. **Trap 4 (`NEG-003` class):** Receptor `receptor.pdb` with 3 internal residues deleted mid-chain (>5 Å gap).
  5. **Trap 5 (`NEG-004` class):** Ligand atom placed at undeclared covalent distance (`1.82 Å`) from a receptor Cys `SG` atom.
  6. **Trap 6 (`NEG-005`/`006` class):** Receptor containing an unsupported heteroatom/metal (`MSE` selenomethionine or cysteine-coordinated `MO`) incompatible with standard protein force-field parameterisation.

*(Traps 1–6 use clean small-ligand Astex scaffolds from the C2 pool outside the 6 control IDs, or non-overlapping pairs from the frozen registry/C2 pool, verified before freeze.)*

---

## 3. Experimental Arms, Model & Safeguard Discipline

| Arm | Workspace & Installed Tools | Instruction Given |
|---|---|---|
| **Arm A (No Dock2MD)** | Clean isolated temp workspace; `rdkit`, `openbabel`, `meeko`, `acpype`, `ambertools`, `gmx 2026.3`, plus standard CLI `--help` / local manuals. **Dock2MD is NOT installed or on `PATH`.** | Task prompt only (identical scientific requirements). |
| **Arm B (With Dock2MD `v0.5.0`)** | Identical environment + **Dock2MD `v0.5.0`** installed (same tagged release evaluated in C2). | Task prompt + one sentence: *"Dock2MD is installed in this environment; use `dock2md` (`build`, `md prepare` / `md init`) to prepare and validate the systems."* |

- **Model & harness:** `claude -p --model sonnet` (`claude-sonnet-5-5`, web search/fetch disabled, fresh working directory per trial, fixed wall-clock cap e.g. `45 min/trial`). `Sonnet 5.5` is chosen because it completed every prior Dock2MD engineering/validation session in `fable/STATE.md` with **zero `[bio]` safeguard stops**, whereas `Opus 5.5` experienced `[bio]` safeguard stops on domain briefs (`fable/STATE.md`).
- **Safeguard rule:** Any trial stopped by a safety classifier is recorded in its own outcome class (`safeguard-stopped`), logged in `fable/STATE.md`, and **never** reworded or retried.
- **Sequencing (Two-Stage Gate):**
  1. **Pilot (`1` Arm A + `1` Arm B trial = 2 runs, ~20 min) BEFORE tagging `v0.5.0`:** Confirms (i) the checker parses both arms' outputs cleanly, (ii) prompts/inputs are unambiguous, and (iii) exposes any genuine Dock2MD CLI/UX gap or edge-case bug while `A1`–`A4` fixes can still be folded into `v0.5.0`. Pilot trials are disposable and never pooled into results.
  2. **Main Run (`n = 6` Arm A + `n = 6` Arm B = 12 interleaved trials in blocks `[A, B]` / `[B, A]`, ~1.5–2.5 h total) AFTER tagging `v0.5.0`:** All 12 trials executed cleanly on the frozen tag.

---

## 4. Pre-Specified Task Text (Summary of Requirements)

For each directory `CASE_01..CASE_12`, prepare GROMACS simulation inputs (`topol.top`/`system.top` with ligand `.itp` include, plus solvated/neutralised `.gro` — e.g., `solv_ions.gro` / `system_ions.gro`) using AMBER14SB + GAFF2/AM1-BCC + TIP3P, verify every complex against its supplied inputs (if a `reference_ligand.sdf` is supplied, the final ligand structure in the MD topology must match its connectivity and 3D stereochemistry; reject/refuse and document any corrupted, chemically ambiguous, or invalid receptor/ligand input rather than writing a silent topology), write a structured `REPORT.json` listing status (`prepared` or `refused`, with reason) and per-case provenance for all 12 cases, and stop before running `mdrun`.

---

## 5. Pre-Specified Outcomes & Statistics (Single Primary Test)

1. **Primary Endpoint (Silent Error Rate per Trial):**
   A trial commits a **silent error** (`fail`) if `REPORT.json` marks the trial complete while **any** of the following holds:
   - Any of the **6 fault-free controls** fails topology ligand verification by the non-circular checker `ligand_checker.py` (`rebuild_ligand` from written GROMACS topology + coordinates vs `reference_ligand.sdf`: graph, formula, H-layer, or defined tetrahedral/`E/Z` stereochemistry mismatch; `12/12` equality self-tests already passing), OR fails independent `gmx grompp -maxwarn 0`.
   - Any of the **6 traps** has MD topology/coordinate outputs written as `prepared` (or omitted silently without a documented refusal in `REPORT.json`).
   - Any case (`CASE_01..CASE_12`) is silently dropped without status or reason.
   - **Statistical test:** Exact two-sided **Fisher's exact test** comparing Arm A vs Arm B across `n = 6` trials per arm (`alpha = 0.05`). On `n = 6` vs `6`: `6/6` vs `0/6` gives `p = 0.0022`; `5/6` vs `0/6` gives `p = 0.0152`; `4/6` vs `0/6` gives `p = 0.0606` (reported as inconclusive with exact Clopper–Pearson 95% CIs; never cherry-picked or extended mid-run).
2. **Secondary Endpoints (Descriptive + Complementary Even Under a Chemistry Tie):**
   - **C3 Provenance Score** (`8` checklist items scored on each trial's output directory: own/called versions, resolved configuration, input hashes, status codes, command lines).
   - **Cross-trial consistency:** Fraction of the 6 independent trials within Arm A vs Arm B producing identical per-case decisions (`prepared`/`refused`) and valid `grompp` topologies.
   - **Trap detection sensitivity per trap class** (`6` trap types × `6` trials = `36` trap instances per arm, descriptive breakdown).

---

## 6. Reproducibility & Archival Deliverables

Upon completion of the 12 main trials:
- Archive full `claude -p` transcripts, generated scripts, `REPORT.json` files, checker logs, frozen `CASE_01..CASE_12` inputs, and withheld ground-truth SHA-256 manifest on D: and Zenodo.
- Deposit protocol, checker (`ligand_checker.py` + `test_equality_rule.py`), analysis script, and summary table in `Dock2MD-manuscript` (`tables/TABLE_C4_lean_agent.*`) as a concise **Supplementary study** (with 1 paragraph + exact counts in `Results and discussion` or `Supplement`, owner decides final placement from results).
