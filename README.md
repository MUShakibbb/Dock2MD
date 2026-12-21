# Dock2MD

**A modular, auditable workflow for structure-based computer-aided drug design: from compound acquisition and docking through interaction analysis and ranking to molecular dynamics, with the ligand's chemistry kept under explicit control.**

![Dock2MD workflow: acquire and prepare, dock, reconstruct, analyse and rank, simulate](docs/images/dock2md_workflow.png)

## Website & live workbench

[https://dock2md.pages.dev](https://dock2md.pages.dev) hosts documentation, step-by-step tutorials, and three stateless browser workbenches running the real `dock2md` CLI with 3Dmol.js (no installation; uploads purged automatically).

- **[Interactions & Ranking](https://dock2md.pages.dev/playground/existing-docking/).** Upload docked poses, pre-built complexes, or `interactions.csv` (up to 150 poses) for PLIP 3.0.0 profiling, active-site ranking, and 3D interaction PNG export.
- **[Ligand Reconstruction](https://dock2md.pages.dev/playground/reconstruct/) & [Complex Generation](https://dock2md.pages.dev/playground/complex/).** Turn bond-lossy `.pdbqt`/`.pdb` poses into verified MD-ready `.sdf` ligands (ACPYPE/CGenFF/CHARMM-GUI/OpenFF) and `complex.pdb` files (GROMACS/OpenMM/PLIP), or trigger a live stereochemical refusal.
- **AI coding agents.** [AI_AGENT_GUIDE.md](AI_AGENT_GUIDE.md) (in this repository; mirrored on the website at [`/llms.txt`](https://dock2md.pages.dev/llms.txt) and [`/llms-full.txt`](https://dock2md.pages.dev/llms-full.txt)) provides a single-file workflow decision tree, force-field compatibility matrix, and complete CLI, YAML, output-schema, and exception reference.
- **No hosted docking or MD execution.** Use Colab or the local CLI for full runs.

## Colab notebook

[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/MUShakibbb/Dock2MD/blob/main/colab/dock2md.ipynb)

Dock2MD is designed for the command line, which has every feature and runs on your own hardware. The notebook is for trying it out and for people with little computing power: it runs in a browser with no installation, but it does not offer the full feature set. [`colab/dock2md.ipynb`](colab/dock2md.ipynb) takes a receptor and a ligand library (or one complex, or a ChEMBL target) through filtering, docking, redocking validation, complexes, interaction analysis and ranking, a GROMACS or OpenMM run, MD analysis and dataset export. Setup, runtimes and what was tested are in [colab/README.md](colab/README.md).

- **A front end to the command-line tool.** Each stage is a form that runs the matching `dock2md` command, and a refusal is shown as the package gives it.
- **Not every feature.** The forms expose a subset of the options, and standalone `fingerprint` and `md batch` remain command-line only (while `detect-ligand`, `expand-assembly`, and multi-replica MD are wired into the notebook stage forms). Use the command line for production work and long simulations.
- **Temporary and a step behind.** A Colab runtime ends, so download your results first. The notebook runs from `main` and can lag the command-line tool.

## Why Dock2MD exists

A structure-based study passes each ligand through several programs. A docked pose keeps a ligand's coordinates, but a Vina-family PDBQT file does not keep its bond orders, so every later step has to reconstruct the ligand's chemistry: by inference from its geometry, by a fixed protonation rule, or from a reference. When that reconstruction is wrong, the later steps still run. The simulation completes and the analysis looks normal.

The effect is measurable. In a registry of 138 real cases where a ligand's reference definition and its deposited coordinates disagree on stereochemistry, a tag-based check passed 11 outputs that carried the other stereoisomer, and one more whose geometry supported neither, all with exit code 0 (`EV-BENCH-228`; a selected set, not a rate). Checking the output geometry instead refuses all 12 (DD-242).

Dock2MD exists to make that hand-off, and the others around it, explicit and auditable. It takes ligand **coordinates from the pose** and ligand **chemistry from a reference you supply**, **refuses with an actionable error when the two contradict**, and records every step. It orchestrates established tools (docking engines, Meeko, PLIP, ACPYPE/AmberTools, GROMACS or OpenMM) rather than reimplementing them.

Every stage reads the previous stage's files, so you can start or stop at any stage. `dock2md run` fuses stages 1 to 4 for a library; `dock2md md run` is stage 5.

| Stage | Does | Commands |
|---|---|---|
| **1 Acquire and prepare** | fetch actives from ChEMBL; triage a library by descriptors, structural alerts, ADMET; prepare ligands | `chembl`, `filter` (preparation runs inside `dock` / `run`) |
| **2 Dock** | run Vina, Smina, GNINA, AutoDock4 or rDock; read Glide and GOLD output; find the site; check a protocol by redocking | `dock`, `run`, `box`, `detect-ligand`, `expand-assembly`, `validate-docking` |
| **3 Reconstruct** | pose + reference chemistry to a complex; stereo and E/Z gate on the output geometry; refuse on contradiction | `build`, `batch`, `prepare-complex`, `reconstruct-ligand`, `compare` |
| **4 Analyse and rank** | PLIP interactions per pose without storing per-pose complexes; fingerprints; required-feature gates; explainable ranking; dataset export | `interactions`, `fingerprint`, `screen`, `rank`, `export-dataset`, `profile-template` |
| **5 Simulate** | parameterise (GAFF2, CHARMM36/CGenFF, OpenFF); EM, NVT, NPT, production on GROMACS and OpenMM; analysis and report; resume | `md run`, `md prepare`, `md batch`, `md progress`, `md plot` |
| **Project** | scaffold, validate configuration, check the environment | `init`, `validate-config`, `doctor` |

## Design discipline

- **Declared, not guessed.** A run is described by version-controlled YAML. Unknown keys, missing scientific declarations (for example the ChEMBL inactivity relation, or the MD water-site reference) and ambiguous ligand or residue selections are refused with an actionable error. The metal-site policy defaults to refusing.
- **Starters do not alter results unasked.** Filters and the score gate ship disabled. The standard template ranks by an example weighted combination of docking score and hydrogen bonds; the weights are marked as examples in the file, and the ranking a run will apply is printed when it starts and recorded in the run manifest.
- **A refusal is a result, not a crash.** A condition Dock2MD anticipates stops the run with an explanatory message, and the `DOCK2MD_OUTCOME:` line on stderr tells a typed refusal from an unexpected error (DD-462). In a library run a failing compound is logged with its stage and the run continues.
- **Every run records itself.** The resolved configuration, funnel counts and, on a best-effort basis, the versions of the software the run invoked are written to `run_manifest.json`, `PROVENANCE.md` and `CITATION.txt`.

Where Dock2MD does choose for you, it says so in the documentation or the log; the known cases are listed under Scope and limits.

## Install

```bash
conda env create -f environment.yml
conda activate dock2md
pip install -e . --no-deps
```

`--no-deps` is intentional: scientific dependencies come from conda, and PLIP and Open Babel (GPL-2.0-only) are installed by the conda environment (`environment.yml`) and deliberately left out of the pip metadata. Verified on Linux (`Ubuntu 24.04`, native and WSL2; primary full-stack platform), macOS Apple Silicon (`macos-15`, experimental full-stack including CPU GROMACS/OpenMM MD), and native Windows CLI (`environment-windows.yml` in PowerShell/`cmd.exe`, experimental — docking, reconstruction, PLIP interaction analysis, ranking, dataset export, and OpenMM apo MD; use WSL2 on Windows for ACPYPE/GAFF2, GROMACS MD, and OpenMM complex MD). Python 3.12 or newer; docking engines (`vina`, `smina`, `gnina`, `autodock4`, `rdock`) and GROMACS are installed separately. Check with `dock2md doctor`. Details: [docs/INSTALL.md](docs/INSTALL.md).

## Quick start

```bash
# a library, end to end
dock2md init my_project          # then add receptor/ and ligands/, edit workflow.yaml
cd my_project                    # workflow-YAML paths are relative to the current directory
dock2md run --config workflow.yaml

# one complex from a pose and a reference ligand
dock2md build -r receptor.pdbqt -d poses.pdbqt -l reference_ligand.sdf --mode md --pose 1 -o out/

# a complete MD run on the bundled T4 lysozyme example
dock2md md run examples/protein-ligand-basic/amber/project.yaml

# MD on your own complex
dock2md md run --complex complex.pdb --ligand ligand.sdf --forcefield gaff2 --time 100
```

`dock2md --help` lists 23 top-level commands (`md` and `chembl` have sub-actions); `dock2md <command> --help` shows every flag with its default. Thread and device choices (`--threads`, `--device`) are command-line options; the device is never part of a YAML file, and the older `execution.nt` key still sets the thread count there. `examples/` is in the repository and the source distribution but not in the wheel, so clone the repository to follow the bundled example.

## Scope and limits

- The stereo gate checks tetrahedral centres and E/Z double bonds on the output geometry; other chirality is not judged.
- The stereo gate runs on the reference-chemistry path (a reference ligand supplied with `build -l`, `batch`, `prepare-complex` or `reconstruct-ligand`). A pose from an engine that carries its own chemistry (rDock/rxDock, GOLD) built without a separate reference skips atom mapping, coordinate transfer and this gate, and only hydrogen optimisation runs. No check is possible there because the pose's stereochemistry is read from its own coordinates (DN-042); pass the molecule that was docked as the reference (`-l`) to get the gate.
- The ligand keeps the protonation state of the reference you supply; no pH-dependent ionisation is assigned.
- Metal sites are detected and refused or acknowledged, not modelled. Membranes, nucleic acids, covalent ligands and free-energy methods are out of scope.
- Glide and GOLD are read-only; MD Protocol v2 is opt-in (Protocol v1 remains the frozen default); pharmacophore-point export is experimental.
- Ranking is explainable and configurable; no claim is made that it improves virtual-screening enrichment.
- A few choices are automatic, documented or logged rather than refused. Alternate-location residues take conformer `A` (logged, and recorded in the manifest with the per-residue occupancies; `run` and `dock` cannot choose another conformer; issue #504). Ranking weights are renormalised over the enabled metrics; `run` and `dock` print the effective weights in their `Ranking:` line, and a warning appears only when no metric is switched off and the weights you wrote still do not sum to 1 (switching a metric off redistributes its share silently, by design). Recording the versions of the software a run invoked is best effort, so a field can be empty.

Every design decision (`DD-n`) and measured result (`EV-…`) is recorded with its scope and limits in [docs/DESIGN_DECISIONS.md](docs/DESIGN_DECISIONS.md) and [docs/EVIDENCE_LEDGER.md](docs/EVIDENCE_LEDGER.md).

## Documentation

| | |
|---|---|
| [AI_AGENT_GUIDE.md](AI_AGENT_GUIDE.md) | single-file AI-agent & automation manual: decision trees, force-field matrix, all 29 commands, 13 YAMLs, outputs, errors, and recipes |
| [docs/FEATURES.md](docs/FEATURES.md) | every feature with its maturity and evidence |
| [docs/QUICKSTART.md](docs/QUICKSTART.md), [docs/INSTALL.md](docs/INSTALL.md) | first run, installation |
| [docs/USAGE.md](docs/USAGE.md), [Dock2MD Command Reference.md](Dock2MD%20Command%20Reference.md) | every command, flag and output |
| [docs/DOCKING_INPUT_SUPPORT.md](docs/DOCKING_INPUT_SUPPORT.md) | per-engine input details |
| [docs/MD_OVERVIEW.md](docs/MD_OVERVIEW.md), [docs/COMPLEX_GENERATION.md](docs/COMPLEX_GENERATION.md) | the MD workflow; how a complex is reconstructed |
| [colab/README.md](colab/README.md) | the Colab notebook: setup, tiers, what was tested |
| [docs/DOC_INDEX.md](docs/DOC_INDEX.md), [CONTRIBUTING.md](CONTRIBUTING.md) | all documents; contributing |

## How this software was developed

Dock2MD has one author, who developed it with AI coding assistants (Anthropic's Claude, through an ordinary subscription, in sessions the author directed and reviewed; it was not an unattended, autonomous process).

- **The author decided.** The aims, the designs and every decision are the author's. Options and suggestions were gathered from several sources, literature and AI suggestions among them, and the author chose. The choices are kept as numbered, dated records in [docs/DESIGN_DECISIONS.md](docs/DESIGN_DECISIONS.md).
- **The assistants did much of the work.** They wrote most of the code and tests, fetched structures, ran the docking and molecular dynamics checks, and often proposed protocols and designs. The author reviewed each proposal and approved it before it was adopted. Commits made with an assistant's help carry a `Co-Authored-By` trailer.
- **The record is meant to expose problems.** The working rules say that a defect found while doing other work is recorded and fixed, not worked around, and that a failing or refused result is reported as such. What was measured is in [docs/EVIDENCE_LEDGER.md](docs/EVIDENCE_LEDGER.md); results that failed their criteria are kept there (for example the correction that was evaluated and not shipped, DD-424), and mistakes found later are recorded as corrections, not overwritten.

In the author's experience the assistants reported failures and their own errors openly and did not make claims they knew to be false. AI assistance still does not guarantee correctness: errors that did occur were unintentional, and they were found by checking, which is why these controls exist, as they would for a person. [CONTRIBUTING.md](CONTRIBUTING.md) records the repository conventions and review rules.

## Testing, status, citation

`python -m pytest -m "not slow"` runs the fast suite used in CI; a bare `pytest tests/` also runs the slow tier, which invokes real GROMACS and ACPYPE and takes hours. Pre-1.0: the API and output schemas may still change. MIT licence ([LICENSE](LICENSE)); PLIP and Open Babel are installed separately, so read [THIRD_PARTY_LICENSES.md](THIRD_PARTY_LICENSES.md) before redistributing an environment that bundles them.

Cite Dock2MD via [CITATION.cff](CITATION.cff) or the companion Research Square preprint ([doi:10.21203/rs.3.rs-11917977/v1](https://doi.org/10.21203/rs.3.rs-11917977/v1)); software releases are archived on Zenodo ([Concept DOI: 10.5281/zenodo.24650807](https://doi.org/10.5281/zenodo.24650807), frozen `v0.5.0` manuscript archive: [10.5281/zenodo.24650808](https://doi.org/10.5281/zenodo.24650808)). Each run also writes a `CITATION.txt` listing the external software it used.

```bibtex
@article{shakib_dock2md_2026,
  author  = {Shakib, Md Misbah Uddin},
  title   = {Dock2MD: a declarative workflow enforcing chemical contracts across molecular docking, interaction triage, molecular dynamics, and dataset export},
  journal = {Research Square},
  year    = {2026},
  month   = dec,
  doi     = {10.21203/rs.3.rs-11917977/v1},
  url     = {https://doi.org/10.21203/rs.3.rs-11917977/v1},
  note    = {Preprint}
}
```
