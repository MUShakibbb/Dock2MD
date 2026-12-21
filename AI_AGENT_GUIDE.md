# Dock2MD — Complete Technical Operating Manual for AI Agents & Automated Pipelines

> **Authoritative Source Verified:** `https://github.com/MUShakibbb/Dock2MD` at `origin/main` (`4207c7a`, `v0.5.1` + PRs `#4`–`#10`; frozen `v0.5.0` manuscript code archive = `https://doi.org/10.5281/zenodo.24650808`).
> **Author:** Md Misbah Uddin Shakib (ORCID: `0009-0007-6921-2211`, `https://orcid.org/0009-0007-6921-2211`), Department of Biochemistry and Molecular Biology, Mawlana Bhashani Science and Technology University.
> **Primary Citation (Preprint, `2026-12-01`):** Research Square — `https://doi.org/10.21203/rs.3.rs-11917977/v1` (*Dock2MD: a declarative workflow enforcing chemical contracts across molecular docking, interaction triage, molecular dynamics, and dataset export*).
> **Zenodo Archives:** Software Concept DOI (all versions) `https://doi.org/10.5281/zenodo.24650807`; Frozen `v0.5.0` manuscript code archive `https://doi.org/10.5281/zenodo.24650808`; Benchmarks & tables archive `https://doi.org/10.5281/zenodo.24582762`; UOX `4 x 100 ns` MD trajectories `https://doi.org/10.5281/zenodo.24614485`.
> **Post-`v0.5.0` Verified Deltas on `main`:**
> - `v0.5.1` (`DD-509`, `EV-BENCH-319`, PR `#1`): Experimental Apple Silicon macOS (`arm64`) and native Windows (`win-64`) CLI support + 3-OS CI with zero scientific or Protocol v1 changes.
> - `DD-510` (`EV-BENCH-320`, PRs `#7`/`#8`/`#10`): OpenMM CHARMM36 nonbonded/solvation fixes + stale XTC offset cleanup; **OpenMM promoted to Stable**.
> - `DD-511` (`EV-BENCH-321`, PRs `#9`/`#10`): Refined MD Protocol v2 (receptor-aligned PBC-unwrapped `w3` RMSD gate, `100 -> target_T` linear annealing, softened `1000 -> 400 -> 100 -> 0 kJ/mol/nm²` ladder); **Protocol v2 promoted to Stable (opt-in)** while **MD Protocol v1 remains strictly frozen and the default**.
> **License:** MIT (Python core, notebook, templates). External GPL-2.0-only tools (`PLIP 3.0.0`, `Open Babel 3.1.1`) are user-installed via `conda-forge` (`environment.yml` / `environment-windows.yml`) and excluded from pip metadata (`DD-245`, `THIRD_PARTY_LICENSES.md`).
> **Companion Website & Stateless Playgrounds:** `https://dock2md.pages.dev` (human docs, `/llms.txt`, `/llms-full.txt`, and live `dock2md 0.5.1` browser workbenches; does not alter `v0.5.0` Table 1 row `L9`).

---

## 0. Critical Operating Rules for AI Coding Agents

1. **Invocation:** Always invoke `dock2md <command> ...` or `python -m dock2md <command> ...`. **Never** invoke `python -c "from dock2md.cli import main; main()"` — discarding `main()`'s integer return value turns exit-1 refusals into shell exit `0`.
2. **Validate before compute:** Run `dock2md validate-config <file.yaml>` before executing `run`, `dock`, `interactions --config`, `md run`, `md batch`, or `export-dataset --config` (`--kind auto` auto-detects `model_dataset.yaml`).
3. **Parse `DOCK2MD_OUTCOME:` on stderr:** Every non-zero exit writes exactly one `DOCK2MD_OUTCOME: ...` line directly to `stderr` (unaffected by `--quiet`). Distinguish `typed_error <Class>` (expected scientific/config refusal) from `unexpected_error <Class>` (real bug/traceback).
4. **Never coerce past a refusal:** Never mutate `MSE -> MET`, insert synthetic `TER` records across missing loops, delete `LINK`/`CONECT` records on covalent adducts, strip stereochemistry, pass `--no-validate`, silently set `policy: acknowledge`, or edit checkpoint CSVs / `md.ledger.csv` in place.
5. **Respect two known template-comment vs runtime details:**
   - `ranking.primary_metric` selects each compound's representative pose / pose cohort (`select_pose_cohort`, intra-compound ties break by lowest pose number). **Compound-level ranking ties** in `rank_compounds` break deterministically by ascending **`compound_id`** (`_assign_ranks_by_key`), never by `primary_metric`.
   - `dock2md profile-template` uses **`-d/--docking <pose_file>`** + **`--pose <1-based-index>`** (default `"1"`) or **`-c/--complex <cocrystal.pdb>`** (ignore the legacy comment `--pose binder.pdb` in `templates/interaction_profile.csv`).
6. **Honest scientific boundaries:** Never claim Dock2MD predicts ligand protonation/pKa/tautomers (user supplies the target biological microstate in `-l`) or improves retrospective virtual-screening BEDROC/AUC or Murcko-CV QSAR accuracy over standalone docking or ECFP4. Keep **MD Protocol v1** (`gromacs`) as default; **OpenMM** (`DD-510`) and **refined Protocol v2** (`DD-511`, GROMACS complex opt-in) are **Stable** on `main`; treat **`export-dataset --pharmacophore`**, single-VM Slurm/SSH remote dispatch (`L52`), and **`v0.5.1` macOS/Windows native CLI** as **Experimental**.

---

## 1. Workflow Decision Trees ("Which Command / Template Should I Run?")

Use these deterministic trees to pick the exact command and template from the files you already have.

### 1.1 Compound Acquisition & Docking Decision Tree
```text
Start: What do you need to do with a ligand library or receptor?
├─ Need bioactivity-filtered ligands from ChEMBL?
│   ├─ Have UniProt ID only?       -> dock2md chembl resolve-target --uniprot <ID>
│   └─ Have ChEMBL target ID?      -> dock2md chembl retrieve chembl.yaml -o chembl_out/
├─ Need physicochemical / PAINS / ADMET-AI triage before docking?
│   └─ dock2md filter --ligands lib.smi --filter-config filtering.yaml -o filtered.csv
├─ Need to inspect receptor geometry or expand biological assembly (REMARK 350)?
│   ├─ Multi-chain / biological unit -> dock2md expand-assembly -r raw.pdb -o bio.pdb
│   ├─ Identify co-crystal ligand    -> dock2md detect-ligand complex.pdb
│   └─ Compute docking search box    -> dock2md box --complex complex.pdb --format vina
├─ Need to validate a docking protocol by cognate redocking (symmetry-corrected RMSD + PNG)?
│   └─ dock2md validate-docking --complex cocrystal.pdb [-r / --reference-ligand] -o val/
├─ Need docking ONLY (no PLIP interactions or ranking yet)?
│   └─ dock2md dock --config workflow_minimal.yaml  (or CLI flags + --score-threshold)
└─ Need end-to-end docking + PLIP 3.0.0 + active-site filtering + multi-metric ranking?
    └─ dock2md init proj --template standard -> edit workflow.yaml
       -> dock2md validate-config workflow.yaml
       -> dock2md run --config workflow.yaml
```

### 1.2 Ligand & Complex Reconstruction Decision Tree
```text
Start: You have a 3D pose (e.g. .pdbqt / .pdb / .dlg) + a chemistry reference (-l .sdf / .mol2)
├─ Need ONLY a chemically verified, explicit-H ligand .sdf for external MD parameterization
│  (ACPYPE/GAFF2, CGenFF, CHARMM-GUI Ligand Reader, OpenFF)?
│   └─ dock2md reconstruct-ligand -d pose.pdbqt -l ref.sdf --pose 1 -o ligand_ready.sdf
│      (or -c complex.pdb -l ref.sdf -o ligand_ready.sdf for an existing complex PDB)
├─ Need ONE verified protein-ligand complex.pdb ready for GROMACS / OpenMM / CHARMM-GUI / PLIP?
│   ├─ Separate receptor + docked pose -> dock2md build -r rec.pdb -d pose.pdbqt -l ref.sdf --mode md -o out/
│   └─ Already-merged complex.pdb needing restored ligand chemistry -> dock2md prepare-complex -c raw.pdb -l ref.sdf -o clean.pdb
├─ Need MANY complexes reconstructed from a docking directory + reference directory?
│   └─ dock2md batch -r rec.pdb -d docking_dir/ -l ref_dir/ --mode md -o complexes/
└─ Need direct heavy-atom ligand RMSD between two aligned complex PDBs (non-symmetry-corrected)?
    └─ dock2md compare ref_complex.pdb target_complex.pdb
```

### 1.3 Existing-Docking Interactions, Active-Site Ranking & ML Dataset Decision Tree
```text
Start: You already have docked poses, pre-built complexes, or interactions.csv
├─ Have docked poses (Vina/Smina/GNINA/AD4/rDock/Glide/GOLD), pre-built complexes, OR interactions.csv
│  and want PLIP 3.0.0 profiling + Boolean active-site rules + multi-metric ranking?
│   ├─ Optional curated target CSV -> dock2md profile-template -c cocrystal.pdb -o profile.csv
│   └─ Edit workflow_existing_docking.yaml (enable EXACTLY ONE of: docking | complexes | interactions_csv)
│      -> dock2md validate-config --kind interactions workflow_existing_docking.yaml
│      -> dock2md interactions --config workflow_existing_docking.yaml
├─ Already have interactions.csv + summary.csv and ONLY want fast (<1 s) re-ranking?
│   └─ dock2md rank --config workflow_existing_docking.yaml (or --interactions / --summary / --strategy / --metric)
├─ Want reference-ligand interaction retention screening on existing poses?
│   ├─ One step -> dock2md screen -r rec.pdb -d docking/ --reference-id REF --reference-pose 1 -o screen_out/
│   └─ From existing interactions.csv -> dock2md fingerprint -i interactions.csv -s interactions.summary.csv -o fp.csv
└─ Want an ML/QSAR feature bundle (binary/quality matrices, Murcko scaffolds, optional MD occupancy)?
    ├─ From existing interactions.csv -> dock2md export-dataset -i interactions.csv -o ml_dataset/ [--actives ...] [--md-runs ...]
    └─ Declarative pipeline (docking + optional MD + export) -> dock2md export-dataset --write-template model_dataset.yaml
       -> dock2md validate-config --kind auto model_dataset.yaml -> dock2md export-dataset --config model_dataset.yaml
```

### 1.4 Molecular Dynamics Decision Tree
```text
Start: What MD system and scale do you need?
├─ Protein-only (apo) simulation?
│   └─ dock2md md init --template apo -> edit md_apo.yaml
│      -> dock2md validate-config --kind md md_apo.yaml -> dock2md md run md_apo.yaml
├─ Single protein-ligand complex with GAFF2 (ACPYPE/AmberTools) or OpenFF (Sage)?
│   ├─ Declarative (recommended) -> dock2md md init --template standard -> edit md_standard.yaml
│   │   -> dock2md validate-config --kind md md_standard.yaml -> dock2md md run md_standard.yaml
│   └─ Quick 1-liner -> dock2md md run --complex complex.pdb --ligand ref.sdf --forcefield gaff2 --time 10
├─ Single protein-ligand complex with CHARMM36 / CGenFF / CHARMM-GUI?
│   └─ dock2md md init --template charmm -> edit md_charmm.yaml (pick 1 of 4 input modes)
│      -> dock2md validate-config --kind md md_charmm.yaml -> dock2md md run md_charmm.yaml
├─ Want ONLY pre-MD checks, parameterization, solvation, and prep/prepared.json (no MD execution)?
│   └─ dock2md md prepare <md_config.yaml>
├─ Interrupted MD run (SIGTERM / SIGINT / Colab timeout)?
│   └─ dock2md md run <exact_same_config.yaml> --resume [--threads N] [--device auto|cpu|gpu]
├─ Multiple ligands, multiple systems, or parameter sweep?
│   └─ Edit md_batch.yaml -> dock2md validate-config --kind md-batch md_batch.yaml -> dock2md md batch md_batch.yaml
├─ Monitor a live GROMACS run (not supported on OpenMM)?
│   └─ dock2md md progress <workspace> [--v2]
└─ Plot / overlay trajectory CSV metrics across runs or replicas?
    └─ dock2md md plot --series run1/analysis/rmsd.csv=LigA --series run2/analysis/rmsd.csv=LigB --metric rmsd -o plots/
```

---

## 2. Force-Field × Engine × Input × OS Compatibility & Parameterization Matrix

Use this matrix before authoring any MD YAML — invalid combinations are **refused at config load**.

| Force Field & Template | Parameterization Tool / External Inputs Required | Default Cutoff / Nonbonded Policy | Supported Engines (`engine:`) | Supported `input:` Modes | Protocol Support | OS Support |
|---|---|---|---|---|---|---|
| **GAFF2 / AMBER14SB** (`md_standard.yaml`) | Automated via `ACPYPE` (`2023.10.27`) + `AmberTools` (`24.8`, `antechamber`/AM1-BCC); requires `-l` / `reference` with target protonation & explicit H | `1.2 nm` (default overrideable via `protocol.advanced.cutoff_nm`, `DD-136`) | `gromacs` (**Stable**), `openmm` (**Stable**, `DD-510`) | `complex`, `receptor_and_pose` | `v1` (frozen default, both engines); `v2` (Stable opt-in, **GROMACS only**) | Linux/WSL2 full; macOS arm64 CPU (`--device cpu`); **Windows native: use WSL2** (no AmberTools/ACPYPE) |
| **OpenFF / SMIRNOFF** (`md_standard.yaml`) | Automated via `openff-toolkit` (`0.18.1`) + `openff-interchange` (`0.5.3`, default `openff-2.2.0.offxml`) + `openmmforcefields`; requires `reference` | `0.9 nm` (declared by `.offxml`) | `gromacs` (**Stable**), `openmm` (**Stable**, `DD-510`) | `complex`, `receptor_and_pose` | `v1` (both engines); `v2` (**GROMACS only**) | Linux/WSL2 full; macOS arm64 CPU; **Windows native: use WSL2** |
| **CHARMM36 / CGenFF (user files)** (`md_charmm.yaml`) | User-supplied MacKerell `charmm36-*.ff` (`ff_dir`), CGenFF `.str` + `.mol2`, and `Lemkul-Lab/cgenff_charmm2gmx` (`networkx>=3.4.2`, `numpy>=2.2.6`); Dock2MD never submits to external servers | `1.2 nm` (`1.0–1.2 nm` force-switch, `DispCorr=no`) | **`gromacs` ONLY** (`ff_dir`/`cgenff_charmm2gmx_script` refused on OpenMM) | `complex_cgenff`, `receptor_and_pose_cgenff` | `v1` (default); `v2` (Stable opt-in) | Linux/WSL2 full; macOS arm64 CPU; **Windows native: use WSL2** |
| **CHARMM36 / CHARMM-GUI** (`md_charmm.yaml`) | User-supplied CHARMM-GUI project dir(s) (`.psf`/`.crd`/`.pdb`/`.rtf`/`.prm`/`.str` or `gromacs/` subdir) | `1.2 nm` (`1.0–1.2 nm` LJ switch, `DispCorr=no`; OpenMM hydrated vdW radii + ffxml dedup, `DD-510`) | `gromacs` (**Stable**), `openmm` (**Stable**, `DD-510`) | `charmm_gui` (both engines), `charmm_gui_split` (`.pdb` both; **`.pdbqt` GROMACS only**) | `v1` (both engines); `v2` (**GROMACS only**) | Linux/WSL2 full; macOS arm64 CPU; **Windows native: use WSL2** |
| **Apo (Protein-Only)** (`md_apo.yaml`) | Protein FF only (`gaff2` = AMBER14SB, `openff`, or `charmm36` with `ff_dir`); all ligand-param keys refused | FF-owned (`1.2 nm` AMBER/CHARMM36, `0.9 nm` OpenFF) | `gromacs` (all 3 FFs); `openmm` (`gaff2`/`openff` — **`charmm36` refused in `md_apo.yaml` on OpenMM**) | `apo` | **`v1` ONLY** (`v2` refused on apo) | Linux/WSL2 full; macOS arm64 CPU; **Windows native: OpenMM `8.5.2` apo + resume works natively** (`EV-BENCH-319`) |

**Engine & Mode Analysis Exclusions (load-time refused if kept in `analysis:`):**
- Under **`engine: openmm`**: MUST remove GROMACS-only `sasa`, `thermodynamics`, and `water_site` from `analysis:`; non-default GROMACS-only thermostat/barostat/`protocol.advanced` keys and `solvation.box.type: triclinic` are also refused. OpenMM ion names must be in `{NA, SOD, K, POT}` / `{CL, CLA}`.
- Under **`md_apo.yaml` (apo mode)**: MUST exclude ligand-dependent `sasa`, `interaction_persistence`, `ligand_com`, `ligand_rmsd`, and `reference_interactions`.
- Across **all engines**: `mmpbsa` is refused at load (deferred / out of scope).

---

## 3. Core Architectural Thesis & Three Contract Surfaces

Dock2MD prevents silent exit-0 chemical and structural corruption across format-lossy SBDD boundaries (`Acquire -> Dock -> Reconstruct -> Analyse/Rank/Export -> Simulate`) via **three fail-loud contract surfaces**:

1. **Surface 1 — Load-Time Declarative Configuration Contracts:** Schema, active `"***"` placeholders, receptor residue existence/unambiguity, engine-to-metric compatibility, empty search boxes (`< 5` receptor heavy atoms), invalid MD timestep/constraint/frame counts, and Tier-2 one-pose PLIP reference preflight are checked before compute starts (`0.46–0.63 s`).
2. **Surface 2 — Authority Separation & Realised-Geometry Gates:**
   - **Coordinate authority:** 3D heavy-atom positions come strictly from the pose (`.pdbqt`, `.pdb`, `.sdf`, `.mol2`, `.dlg`).
   - **Chemistry authority:** Connectivity, bond orders, formal charge, protonation state, and declared stereocentres (`R/S`, `E/Z`) come strictly from the user-supplied reference ligand (`-l`).
   - **Realised-3D verification:** After connectivity-first heavy-atom transfer (`DD-460`) and constrained MMFF94 explicit-hydrogen placement, Dock2MD perceives stereochemistry back from the **realised 3D output coordinates**, refusing chiral/`E/Z` inversions (`ChiralInversionError`), planar centres `|v_norm| < 0.10` or twisted double bonds `60° < torsion < 120°` (`StereochemicalAmbiguityError`), element-aware stretched/collapsed X–H bonds outside `0.9 < d(X-H) < max(1.45, r_cov(X) + 0.56)` Å (`DD-506`) or non-bonded H `< 1.6 Å` (`CoordinateTransferError`), and multi-`MODEL`/altLoc/covalent-link (`d <= 1.15 * sum(r_cov)`) inputs (`LigandAdmissibilityError`).
3. **Surface 3 — Pre-MD Receptor Integrity & Creation-Time Provenance:** Refuses backbone peptide-bond gaps (`C(i)–N(i+1) > 0.2 nm`), severe ligand–protein steric clashes (`d < 0.75 * sum(r_vdW)`), unsupported/coordinating metals (`<= 3.0–3.4 Å`), unsupported residues (`MSE`, DNA/RNA, foreign FF protonation names), opt-in strippable heteroatoms (`heteroatoms.policy: refuse`), and PLIP version drift (`plip != 3.0.0`). Writes creation-time checksummed provenance (`prep/prepared.json` `dd324-v2` from `md prepare`; `run_manifest.json`, `PROVENANCE.md`, and `CITATION.txt` from `run`/`dock`/`md run`).

---

## 4. Complete 3-OS Setup, Colab Tiers, Playgrounds, Bundled `examples/` & Licensing

### 4.1 Pinned Scientific Baseline (`environment.yml`)
Python `3.12`, RDKit `2025.09.5`, **PLIP `3.0.0`** (conda-only, `DD-245`), **Open Babel `3.1.1`** (conda-only; `obabel -V` harmlessly reports `3.1.0`), ACPYPE `2023.10.27`, AmberTools `24.8`, OpenFF Toolkit `0.18.1`, OpenFF Interchange `0.5.3`, OpenMM `8.5.2`, openmmforcefields `0.16.0`, ParmEd `4.3.1`, PyTorch `>=2.8`, pip `meeko==0.7.1`, `scipy==1.18.0`, `gemmi==0.7.5`, `openpyxl==3.1.5`, `MDAnalysis==2.10.0`, `spyrmsd>=0.9.0,<0.10`, `jsonschema>=4.18`, `pymol-open-source`, `admet-ai>=2.0.1,<2.1`, `chemprop>=2.2.2,<2.3` (`<2.3` avoids `cuik_molmaker` binary conflict against conda-forge RDKit, `DD-258`).

**Critical rules:** Never run `pip install plip` or `pip install openbabel` inside a Conda env. Always install Dock2MD with `pip install -e . --no-deps`. Always **append** external engine `bin/` dirs to `PATH` (never prepend, or active Python is shadowed).

### 4.2 Linux & WSL2 (`Ubuntu 24.04 LTS` — Primary Full-Stack Platform)
```bash
git clone https://github.com/MUShakibbb/Dock2MD.git && cd Dock2MD
# Or source tarball: tar xzf dock2md-0.5.1.tar.gz && cd dock2md-0.5.1

conda env create -f environment.yml
conda activate dock2md
pip install -e . --no-deps

# External binaries (install only what you invoke):
conda install -c conda-forge vina        # default docking engine
conda install -c conda-forge gromacs     # GROMACS 2026.3 for md run
dock2md doctor --profile docking         # or: all | md-gromacs | md-openmm
```
- **Smaller Profile YAMLs:** `environment-core.yml` (`dock2md-core`), `environment-docking.yml` (`pip install -e ".[docking]"`), `environment-md-gromacs.yml` (`pip install -e ".[md-gromacs]"`), `environment-md-openmm.yml` (`pip install -e ".[md-openmm]"`; if CUDA PTX fails, run `conda install cuda-version=<driver_version_or_lower>`).
- **Exact `linux-64` CI Lock Rebuild (`locks/README.md`, 217 conda + 54 pip pkgs):**
  ```bash
  conda create -n dock2md-locked --file locks/conda-linux-64.explicit.txt
  PYTHONNOUSERSITE=1 conda run -n dock2md-locked python -s -m pip install --no-deps -r locks/pip.txt
  pip install --no-deps -e .
  ```
- **Optional ADMET install (for smaller profile envs):** `pip install "admet-ai>=2.0.1,<2.1" "chemprop>=2.2.2,<2.3"` (or `pip install "dock2md[admet]"` outside conda).
- **Unit/contract tests:** `pip install pytest` (never `pip install ".[test]"`) then `python -m pytest -m "not slow"`.

### 4.3 macOS Apple Silicon (`arm64`, Experimental Full-Stack CPU — Verified macOS `15.8.2`)
```bash
conda env create -f environment.yml && conda activate dock2md
pip install -e . --no-deps
conda create -y -n dock2md-docking -c conda-forge --override-channels vina=1.2.5 smina=2020.12.10
conda create -y -n dock2md-gromacs -c conda-forge --override-channels gromacs=2026.3
export PATH="$PATH:$CONDA_PREFIX/../dock2md-docking/bin:$CONDA_PREFIX/../dock2md-gromacs/bin"
dock2md doctor --profile docking && dock2md doctor --profile md-gromacs && dock2md doctor --profile md-openmm
```
- **Limits:** Pass `--device cpu` explicitly (OpenMM `--device auto` probes `OpenCL` before `CPU`; GROMACS `2026.3` uses `ARM_NEON_ASIMD` CPU). No NVIDIA/CUDA GPU or `gnina`; Intel Macs (`osx-64`), AutoDock4, and rDock are unverified.

### 4.4 Native Windows (`win-64`, Experimental CLI — PowerShell & `cmd.exe`)
```powershell
conda env create -f environment-windows.yml
conda activate dock2md
pip install -e . --no-deps

# Smina must stay isolated (libboost 1.82 vs RDKit's 1.86):
conda create -y -n dock2md-smina -c conda-forge --override-channels smina

# Official AutoDock Vina Windows binary:
New-Item -ItemType Directory -Force -Path C:\dock2md-tools | Out-Null
Invoke-WebRequest -Uri "https://github.com/forlilab/AutoDock-Vina/releases/download/v1.2.5/vina_1.2.5_win.exe" `
  -OutFile C:\dock2md-tools\vina.exe

$sminaRoot = Join-Path (Split-Path $env:CONDA_PREFIX -Parent) "dock2md-smina"
$env:PATH = "$env:PATH;$sminaRoot\Library\bin;$sminaRoot\Scripts;$sminaRoot;C:\dock2md-tools"
dock2md doctor --profile docking
```
- **`cmd.exe`:** Append the same dirs with `set "PATH=%PATH%;..."` (quoted to prevent trailing spaces).
- **Capability boundary:** `environment-windows.yml` omits only upstream AmberTools-blocked `ambertools`, `acpype`, and `openmmforcefields`. Supports Vina/Smina docking, chemistry-preserving reconstruction, PLIP `3.0.0` + OB `3.1.1`, ranking, filtering, ChEMBL, ADMET-AI, PyMOL figures, MDAnalysis, and **OpenMM `8.5.2` apo MD + resume**. Use **WSL2 (`Ubuntu 24.04`)** on Windows for ACPYPE/GAFF2, GROMACS MD, OpenMM complex-mode preparation, and `gnina`/`autodock4`/`rdock`.

### 4.5 Google Colab Companion & Live 3D Playgrounds
- **Colab (`colab/dock2md.ipynb`, `v3.12`):** `https://colab.research.google.com/github/MUShakibbb/Dock2MD/blob/main/colab/dock2md.ipynb`
  - **3 tiers:** `docking-analysis` (`colab/environment-colab-docking-only.yml`), `md-openmm` (`colab/environment-colab-md-openmm.yml`), `md-gromacs` (`colab/environment-colab-full.yml`, `gromacs=2026.3=nompi_cuda*` on T4 GPU).
  - **Wired stages:** Setup §§1–7b + Stage 2 (Filter/ChEMBL), Stage 3 (Docking), Stage 3b (`validate-docking`), Stage 3c (GNINA rescoring of any engine's poses — CUDA `1.3.3` on T4 / `1.1` CPU; writes `gnina_rescored_poses.csv`, `gnina_best_per_file.csv`, `gnina_rescored_poses.sdf`), Stage 4 (Complex generation), Stage 4b (standalone `reconstruct-ligand`), Stage 5 (Interactions & ranking), Stage 6 (MD `md run`/`md prepare` including multi-replica MD; measured T4 speeds: GROMACS `~92.7 ns/day`, OpenMM `~75 ns/day`, 2-CPU `~1.7 ns/day`), Stage 7 (MD analysis/plots/3D), Stage 8 (`export-dataset`), Stage 9 (Download ZIP + Reproducibility Card). Standalone `fingerprint` and `md batch` remain CLI-only.
  - **Python 3.13 / Open Babel `3.2.1` caveat (`EV-BENCH-232`):** Colab Python 3.13 installs `openbabel=3.2.1` (`doctor` flags `[DIFFERS]` vs `3.1.1`). Measured divergence: `67/512` coordinate-only PDBs without `CONECT` (`0/115` with `CONECT`), and `2/9` MD trajectory systems (up to `0.13` occupancy shift on zinc-site histidine H-bonds).
- **Stateless Live Browser Playgrounds (`https://dock2md.pages.dev/playground/`, real `dock2md 0.5.1` CLI, ephemeral purge):**
  1. `/playground/reconstruct/` — `dock2md reconstruct-ligand` (`-d`/`-c` + `-l`) -> MD-ready explicit-H `.sdf` + stereo gate + 3Dmol.js.
  2. `/playground/complex/` — `dock2md build --mode md` (single) & `dock2md batch` (bulk, up to 60 files / 100 complexes / 25 MB) -> MD-ready SHA-256-verified `complex.pdb` + `.zip` + 3Dmol.js.
  3. `/playground/existing-docking/` — All 3 `workflow_existing_docking.yaml` input modes (`docking:`, `complexes:`, `interactions_csv:`), visual + raw YAML editor, live `/api/validate-config`, async batch PLIP `3.0.0` up to 150 poses (`25 MB` batch / `4 MB` single upload cap), and publication-grade 3D interaction PNG export with legend footer.

### 4.6 Bundled `examples/` (Git Repo & Source Tarball Only — Omitted From Wheels)
1. **`examples/protein-ligand-basic/`** — T4 lysozyme `3HTB` (chain A, 163 res, PDBFixer `OXT`) + `JZ4` (`reference_ligand.sdf` origin-centered — not for `--autobox-ligand`):
   - `amber/project.yaml`: runnable 50 ps installation smoke demo (`dock2md md run examples/protein-ligand-basic/amber/project.yaml`, ~17–24 min on 8 CPU threads; NOT production sampling).
   - `charmm/project.yaml.template`: requires user-obtained CGenFF `.str`/`.mol2`, MacKerell `charmm36-*-cgenff-*.ff`, and `cgenff_charmm2gmx.py`.
2. **`examples/protein-only-apo/`** — Same `3HTB` receptor; runnable via `dock2md md run examples/protein-only-apo/project.yaml` (50 ps apo smoke test).
3. **`examples/stereo-gate-registry-cases/`** — ~45 s live demo testing 12 genuine wwPDB/CCD stereo discrepancy cases + 2 passing controls (`7U9D`, `7X4T`): `python examples/stereo-gate-registry-cases/run_example.py --work-dir <NEW_EMPTY_DIR>` (requires network).

### 4.7 Third-Party License & Redistribution Boundary (`THIRD_PARTY_LICENSES.md`, `DD-354`)
- **Allowed under MIT:** Source archives, wheels/sdists, `colab/dock2md.ipynb`, and `environment*.yml` / `locks/*.txt` text files.
- **Prohibited under MIT:** Redistributing prebuilt environments, Docker/Singularity containers, VM images, or `conda-pack` archives bundling Dock2MD with `GPL-2.0-only` `PLIP` or `Open Babel` (any such bundle must comply with GPL-2.0-only as a whole, including corresponding source).
- **External data:** ChEMBL bioactivity data are **CC BY-SA 3.0**; wwPDB / RCSB CCD files are **CC0 1.0**. No CHARMM36/CGenFF files are bundled.

---

## 5. Complete CLI Command & Flag Reference (23 Top-Level / 29 Leaf Subcommands)

Invocation: `dock2md [--version] <command> [args...]` or `python -m dock2md ...` (`--version` prints `dock2md 0.5.1` and exits `0`; bare `dock2md` prints help and exits `1`).

### 5.1 Choice Constants & Shared Flag Groups

| Constant | Allowed Values |
|---|---|
| `EXECUTION_ENGINES` | `vina`, `rdock`, `smina`, `gnina`, `autodock4` |
| `SUPPORTED_ENGINES` | `vina`, `rdock`, `smina`, `gnina`, `glide`, `autodock4`, `gold` |
| `POSE_SOURCE_ENGINES` | `vina`, `rdock`, `smina`, `gnina`, `glide`, `autodock4`, `gold`, `generic` |
| `SUPPORTED_POSE_ENGINES` (`reconstruct-ligand`) | `auto`, `vina`, `smina`, `gnina`, `autodock4`, `rdock`, `gold`, `generic` |
| `GNINA_SCORE_CHOICES` | `cnnscore`, `cnnaffinity`, `minimizedaffinity` |
| `RESUME_MODES` | `auto`, `always`, `never` |
| `TEMPLATE_NAMES` (`init`) | `minimal` (default), `standard` (`advanced` retired with error) |
| `MD_TEMPLATE_NAMES` (`md init`) | `standard` (default), `apo`, `charmm` |
| `PROFILES` (`doctor`) | `all` (default), `docking`, `md-gromacs`, `md-openmm` |
| `METRIC_REGISTRY` (`md plot`) | `ligand_rmsd`, `radius_of_gyration`, `rmsd`, `rmsf`, `sasa` |
| `RANKING_STRATEGIES` (`rank`) | `lexicographic`, `rank_sum`, `single`, `weighted_rank_sum` |
| `CONFIG_KINDS` (`validate-config`) | `auto` (default), `workflow`, `md`, `md-batch`, `interactions` |

- **`[FEATURE_POLICY]`** (`fingerprint`, `screen`): `--interaction-types TYPE [...]` (mutually exclusive with `--exclude-interaction-types TYPE [...]`), `--residues CHAIN:RESNAME_RESNUM [...]`, `--exclude-residues CHAIN:RESNAME_RESNUM [...]`.
- **`[REQUIREMENTS]`** (`fingerprint`, `screen`): `--require-features FEATURE [...]` (e.g. `A:PHE295:hydrogen_bond`), `--require-mode {all,any}` (default `all`).
- **`[DOCKING_TARGET]`** (`dock`, `run`): `-r, --receptor PATH`, `--ligands STR`, `--smiles-column STR`, `--id-column STR`, `--sheet STR`, `--ligand-reference PATH`, plus **one required box mode**: `--box-center X Y Z` (+ `--box-size X Y Z`, default `20 20 20`), `--autobox-ligand PATH`, `--autobox-receptor` (+ optional `--autobox-receptor-ligand RESNAME|CHAIN:RESNAME:RESNUM`), or `--autobox-residues CHAIN:RESIDUE [...]`; `--box-padding FLOAT` (default `4.0` Å).
- **`[DOCKING_ENGINE]`** (`dock`, `run`): `--engine EXECUTION_ENGINES` (default `vina`), `--workers INT`, `--poses-per-compound INT` (`run` only; default `1`), `--gnina-score GNINA_SCORE_CHOICES` (default `cnnscore`), `--n-conformers INT` (default `15`), `--embedding-seed INT` (default `42`), `--optimize-existing-3d`, `--allow-salts`, `--undefined-stereo {warn,refuse}` (default `warn`), `--include-hetatm`, `--no-validate`.
- **`[EXECUTION]`** (`run`, `md run`): `--execution PROFILE.yaml`, `--execution-dry-run` (prints plan, exits `0`), `--detach` (submit remote job without waiting; requires `--execution`).

### 5.2 Complete Per-Command Specification (All 29 Leaf Subcommands)

1. **`dock2md init [DIR]`** *(default `.`)* — `--template {minimal,standard}` (default `minimal`), `--overwrite`. Refuses existing `workflow.yaml`/`README.md` unless `--overwrite`.
2. **`dock2md doctor`** — `--verbose`, `--profile {all,docking,md-gromacs,md-openmm}` (default `all`). Read-only; exits `0` iff all required checks pass, else `1` (`reported_failure`).
3. **`dock2md chembl retrieve <chembl.yaml>`** — `-o, --output, --out-dir PATH`. **Always overwrites** files in output dir (no `--overwrite` flag).
4. **`dock2md chembl resolve-target`** — `--uniprot STR` (**required**). Read-only.
5. **`dock2md filter`** — `--write-example-config PATH`, `--ligands STR`, `--filter-config PATH`, `-o, --output PATH` (`.smi`/`.smiles`/`.csv`/`.sdf`), `--summary PATH`, `--smiles-column STR`, `--id-column STR`, `--sheet STR`, `--overwrite`, `--quiet`. Refuses existing outputs unless `--overwrite`.
6. **`dock2md detect-ligand <complex.pdb>`** — `--ligand-resname STR`. Read-only.
7. **`dock2md expand-assembly`** — `-r, --receptor PATH` (**req**), `-o, --output PATH` (**req**), `--keep-chains STR` (comma-separated), `--assembly-id STR`. **Always overwrites `-o` directly.**
8. **`dock2md box`** — `--complex PATH` (**req**), `--padding, --box-padding FLOAT` (default `4.0`), `--ligand-resname STR`, `--format {plain,vina,json}` (default `plain`). Read-only.
9. **`dock2md dock`** — `--config PATH`, `--filter-config PATH` (requires `--config`), `[DOCKING_TARGET]`, `--score-threshold, --score-cutoff FLOAT` (req unless `--config`), `-o, --output PATH` (dir), `[DOCKING_ENGINE]` (rejects `--poses-per-compound`), `--overwrite`, `--overwrite-manifest`, `--strict`, `--resume [auto|always|never]` (flag bare = `always`; default `auto`), `--quiet`.
10. **`dock2md validate-docking`** *(never takes `--config`)* — Automatic (`--complex`), Semi-Automatic (`--complex` + `--reference-ligand`), or Expert (`--receptor` + `--crystal-ligand` + `--dock-ligand`); `--ligand-resname STR`, `--engine EXECUTION_ENGINES` (default `vina`), `--exhaustiveness INT`, `--num-modes INT` (default `9`), `--seed INT`, `--cpu, --threads INT`, `--default-altloc STR`, `-o, --output PATH` (default `validation`), `--keep-pose-complexes`, `--figure` (default on) / `--no-figure`, `--overwrite`, `--allow-unaligned-reference`, `--quiet`.
11. **`dock2md reconstruct-ligand`** — (`-c, --complex PATH` XOR `-d, --docking, --pose-file PATH`) (**req**), `-l, --reference-ligand PATH` (**req**), `-o, --output PATH` (**req**: `.sdf` recommended, `.mol`, `.pdb`), `--pose INT` (with `-d`, default `1`), `--engine SUPPORTED_POSE_ENGINES` (with `-d`, default `auto`), `--ligand-resname STR` (with `-c`). **Always overwrites `-o` directly.**
12. **`dock2md prepare-complex`** — `-c, --complex PATH` (**req**), `-l, --reference-ligand PATH` (**req**), `-o, --output PATH` (**req**), `--write-ligand PATH`, `--ligand-resname STR`. **Always overwrites `-o` and `--write-ligand` directly.**
13. **`dock2md build`** — `-r, --receptor PATH` (**req**), `-d, --docking PATH` (**req**, single file), `-l, --ligand PATH`, `--pose STR` (default `'1'`), `-o, --output PATH` (default `.`), `--mode {auto,md,visualization}` (default `auto`), `--engine POSE_SOURCE_ENGINES` (default `vina`; **`glide` refused**), `--gnina-score GNINA_SCORE_CHOICES`, `--ligand-resname STR`, `--include-hetatm`, `--overwrite`, `--no-validate`, `--quiet`. Refuses existing PDB unless `--overwrite`.
14. **`dock2md batch`** — `-r, --receptor PATH`, `-d, --docking-dir PATH`, `-l, --ligand-dir PATH` (dir only), `--project-dir PATH`, `-o, --output PATH` (**req**), `--pose STR` (default `'1'`), `--mode {auto,md,visualization}` (default `auto`), `--engine POSE_SOURCE_ENGINES`, `--gnina-score GNINA_SCORE_CHOICES`, `--ligand-resname STR`, `--include-hetatm`, `--overwrite`, `--no-validate`, `--quiet`. Without `--overwrite`, existing outputs fail per job (exits `1` if `0` built overall).
15. **`dock2md compare <reference.pdb> <target.pdb>`** — Heavy-atom ligand RMSD (**not** symmetry-corrected). Read-only.
16. **`dock2md profile-template`** — (`-c, --complex PATH` XOR `-d, --docking PATH` with `-r, --receptor PATH`), `-l, --ligand PATH`, `--pose STR` (default `'1'`), `--mode {auto,md,visualization}` (default `md`), `--engine POSE_SOURCE_ENGINES` (default `vina`), `--include-hetatm`, `-o, --output PATH` (**req**), `--overwrite`, `--quiet`.
17. **`dock2md validate-config <config.yaml>`** — `--kind {auto,workflow,md,md-batch,interactions}` (default `auto`; `--kind auto` also validates `model_dataset.yaml`), `--quiet`. Read-only; exits `0` or `1` (`reported_failure`).
18. **`dock2md interactions`** — `--config PATH` (only `--overwrite`, `--overwrite-manifest`, `--quiet` allowed alongside `--config`), OR CLI inputs: (`-d, --docking PATH` + `-r, --receptor PATH`) XOR `--complex-dir PATH` (+ `--ligand-resname STR`) XOR `--interactions-csv-input PATH`; `-l, --ligand PATH`, `--ligand-dir PATH`, `--pose STR` (default `'1'`), `-o, --output PATH` (`.csv`; derives `.summary.csv` & `.coordinates.csv`), `--mode {auto,md,visualization}` (default `md`; `auto`/`visualization` refused), `--engine SUPPORTED_ENGINES`, `--gnina-score GNINA_SCORE_CHOICES`, `--include-hetatm`, `--no-validate`, `--fetch-pubchem`, `--identifier-source {auto,pubchem}`, `--keep-complexes PATH`, `--keep-plip-output PATH`, `--scores-input PATH`, `--scores-output PATH`, mutually exclusive selection (`--score-cutoff/--score-threshold FLOAT`, `--top-percent FLOAT`, `--top-n INT`, `--selection-unit {compound,pose}`), `--run-manifest PATH`, `--overwrite`, `--overwrite-manifest`, `--quiet`.
19. **`dock2md rank`** — `--config PATH`, `--interactions PATH`, `--summary PATH`, `-o, --output PATH` (`final_ranking.csv`), `--pose-level-ranking-csv PATH`, `--strategy RANKING_STRATEGIES`, `--metric STR` (repeatable), `--primary-metric STR` (default `docking_score`), `--engine SUPPORTED_ENGINES` (default `vina`), `--receptor PATH`, `--overwrite`, `--quiet`.
20. **`dock2md fingerprint`** — `-i, --interactions PATH` (**req**), `-s, --summary PATH` (**req**), `-o, --output PATH` (**req**, sparse CSV), `--matrix PATH`, `--reference-id STR`, `--reference-pose INT`, `--comparison PATH`, `--pairwise PATH`, `--screening PATH`, `--retention-detail PATH`, `--feature-schema-input PATH`, `--feature-schema-output PATH`, `--summary-bundle PATH`, `--run-manifest PATH`, `[FEATURE_POLICY]`, `[REQUIREMENTS]`, `--overwrite`, `--quiet`.
21. **`dock2md screen`** *(runs `interactions` + `fingerprint` + retention on **existing** docking outputs; does NOT run docking)* — `-r, --receptor PATH` (**req**), `-d, --docking PATH` (**req**), `--reference-id STR` (**req**), `--reference-pose INT` (**req**), `-o, --output PATH` (**req**, dir), `-l, --ligand PATH`, `--ligand-dir PATH`, `--pose STR` (default `'1'`), `--mode {auto,md,visualization}` (only `md` accepted), `--engine SUPPORTED_ENGINES`, `--gnina-score GNINA_SCORE_CHOICES`, `--include-hetatm`, `--no-validate`, `--fetch-pubchem`, `--identifier-source {auto,pubchem}`, `--keep-complexes`, `--keep-plip-output`, `--scores-input PATH`, `--scores-output`, selection flags, `[FEATURE_POLICY]`, `[REQUIREMENTS]`, `--feature-schema-input PATH`, `--feature-schema-output`, `--summary-bundle`, `--run-manifest`, `--overwrite`, `--quiet`.
22. **`dock2md export-dataset`** — `--config PATH` (only `--overwrite`, `--quiet` allowed alongside `--config`), `--write-template PATH`, OR standalone `-i, --interactions PATH` (**req**) + `-o, --output PATH` (**req**, dir), `--actives PATH`, `--inactives PATH`, `--label-id-column STR`, `--feature-schema-input PATH`, `--md-runs PATH`, `--pharmacophore` *(experimental)*, `--pharmacophore-min-support FLOAT` (default `0.5`), `--pharmacophore-max-enabled INT` (default `5`), `--overwrite`, `--quiet`.
23. **`dock2md run`** — `--config PATH`, `--filter-config PATH` (requires `--config`), `[DOCKING_TARGET]`, `--score-threshold, --score-cutoff FLOAT` (req unless `--config`), `-o, --output PATH` (`.csv` **file**, not dir), `[DOCKING_ENGINE]`, retention toggles (`--keep-complexes [DIR]` / `--no-keep-complexes`, `--keep-raw-docking-output [DIR]` / `--no-keep-raw-docking-output`, `--keep-ligand-structures [DIR]` / `--no-keep-ligand-structures`, `--keep-prepared-inputs [DIR]` / `--no-keep-prepared-inputs`), `--overwrite`, `--overwrite-manifest`, `--strict`, `--resume [auto|always|never]`, `--quiet`, `[EXECUTION]`.
24. **`dock2md md init [DIR]`** — `--template {standard,apo,charmm}` (default `standard`), `--overwrite`.
25. **`dock2md md prepare [CONFIG]`** — `CONFIG` XOR Quick MD flags (`--complex`, `--ligand`, `--forcefield {charmm36,gaff2,openff}` [default `gaff2`], `--str`, `--mol2`, `--ff-dir`, `--offxml`, `--identifier` [default `LIG`], `--ligand-resname`), `--workspace STR`, `--engine {gromacs,openmm}` (default `gromacs`), `--gmx-bin STR`, `--quiet`. **Always overwrites `param/` and `prep/`** (reuses intact `prep/prepared.json` when fingerprint/SHA-256 match).
26. **`dock2md md run [CONFIG]`** — `CONFIG` XOR Quick MD flags (above + `--time FLOAT` [default `10.0` ns], `--temperature FLOAT` [default `300.0` K]), `--workspace STR` (Quick default `run_output`), `--resume`, `--engine {gromacs,openmm}` (default `gromacs`), `--gmx-bin STR`, `--threads INT` (or deprecated `--nt INT`, never both), `--device {auto,cpu,gpu}` (default `auto`), `--quiet`, `[EXECUTION]`. No `--overwrite` flag; ledger-guarded (`MDResumeError`).
27. **`dock2md md progress <workspace>`** — `--v2`, `--pid INT`. Read-only; refuses OpenMM workspaces (`reported_failure`).
28. **`dock2md md batch <md_batch.yaml>`** — `--workspace-root PATH`, `--resume`, `--on-failure {stop,continue}`, `--device {auto,cpu,gpu}` (default `auto`). Exits `1` (`reported_failure`) if any item fails.
29. **`dock2md md plot [FILES...]`** — `--series FILE=LABEL` (repeatable), `--config PATH`, `--metric {ligand_rmsd,radius_of_gyration,rmsd,rmsf,sasa}`, `--label STR`, `-o, --output, --out PATH` (**req**), `--figure STR` (default `'tiff,svg'`, comma-separated `tiff|svg|png`). **Always overwrites outputs in `-o`.**

### 5.3 Overwrite Semantics Summary
- **Always overwrites directly (no `--overwrite` flag):** `prepare-complex`, `reconstruct-ligand`, `expand-assembly`, `chembl retrieve`, `md prepare`, `md plot`.
- **Refuses existing outputs unless `--overwrite`:** `build`, `profile-template`, `interactions`, `fingerprint`, `export-dataset` (standalone & `--write-template`), `screen`, `rank`, `dock`, `run`, `validate-docking`, `filter`, `init`, `md init`.
- **Per-job refusal without `--overwrite`:** `batch` (fails exit `1` if `0` built overall).
- **Ledger/manifest guarded (no `--overwrite`; use `--resume` or new workspace):** `md run`, `md batch`.
- **Read-only:** `box`, `detect-ligand`, `compare`, `validate-config`, `chembl resolve-target`, `md progress`, `doctor`, `--version`.

---

## 6. Complete 13 YAML Templates & `interaction_profile.csv` Schemas

### 6.1 Validation Routing & Placeholder Contract
- `dock2md validate-config <file> [--kind auto|workflow|md|md-batch|interactions]`:
  - `workflow` (`workflow_minimal.yaml`, `workflow_standard.yaml`) & `interactions` (`workflow_existing_docking.yaml`): schema + receptor-residue + weight checks + Tier-2 live PLIP check if `reference_compound.pose` is set.
  - `md` (`md_standard.yaml`, `md_apo.yaml`, `md_charmm.yaml`): full `load_md_workflow_config`.
  - `md-batch` (`md_batch.yaml`): batch spec + every expanded `md_setup`.
  - `model_dataset.yaml` (top-level `model_dataset:`): validated via **`--kind auto` only** (reports `model-dataset`).
  - **Command-load validated only** (not accepted by `validate-config`): `chembl.yaml`, `filtering.yaml`, `execution_*.yaml`, legacy v1 `export_dataset:`.
- **Placeholder guard:** Any literal `"***"` inside an enabled section raises `TemplatePlaceholderError`; disabled (`enabled: false`) subtrees are inert.

### 6.2 `chembl.yaml` (`dock2md chembl retrieve chembl.yaml`)
- `meta: {version: 1}` (req); `source: {database: chembl}` (opt).
- `target` (req): `chembl_id` (req), `organism` (opt), `target_type` (opt).
- `activity` (req): `enabled: true` (`false` refused), `types: [IC50, Ki]` (non-empty), `relation: {allowed: ["=", "<", "<="]}` (`>`/`>=` refused), `threshold: {value: >0, unit: pM|nM|uM|mM|M}`, `pchembl: {minimum: float}` (opt; **refused alongside `<`/`<=`** because ChEMBL computes pChEMBL only for `=`).
- `quality` (opt; alias `activity.quality`, never both): `enabled`, `exclude_invalid: true`, `exclude_potential_duplicates: true`, `require_standard_flag: true`.
- `assay` (opt): `enabled: false`, `types: [...]`, `confidence_score_min: float` (at least one required when enabled).
- `inactivity` (opt): `enabled: false`, `relation: {allowed: subset of [">", ">=", "="]}` (`<`/`<=` refused), `threshold: {value, unit}` (must be `>= activity.threshold` in nM), `discordant: exclude_from_inactives | exclude_from_both` (req), `output: {format: subset of [sdf, csv]}` (`[csv]` skips 3D embedding).
- `structure` (req): `require_structure: true|false` (req), `allow_salts: false`, `undefined_stereo: warn | refuse` (default `warn`).
- `output` (req): `directory: ./chembl_output`, `format: subset of [sdf, csv]` (`[csv]` skips 3D embedding).

### 6.3 `filtering.yaml` (`dock2md filter` / `--filter-config`)
Every category ships `enabled: false`. Cannot duplicate categories also set inline in workflow YAML.
- `meta: {version: 1}`
- `physicochemical`: `enabled: false`, plus any of **12 descriptors** (`min` and/or `max`, `min <= max`): `molecular_weight`, `logp`, `tpsa`, `rotatable_bonds`, `hbd`, `hba`, `heavy_atom_count`, `formal_charge`, `fraction_csp3`, `ring_count`, `aromatic_ring_count`, `stereocenter_count` (plus optional `qed` if not in `druglikeness`).
- `druglikeness`: `enabled: false`, `qed: {min, max}`.
- `structural_alerts`: `enabled: false`, 4 RDKit catalogs (`pains`, `brenk`, `nih`, `zinc`, each `{enabled: true|false}`).
- `toxicity` *(ADMET-AI)*: `enabled: false`, 3 endpoints (`herg`, `ames`, `dili`, each `{enabled, probability_min?, probability_max?}` in `[0, 1]`; `mode: flag` refused here).
- `admet` *(ADMET-AI)*: `enabled: false`, 8 endpoints (`bbb`, `hia`, `pgp_inhibition`, `cyp1a2`, `cyp2c19`, `cyp2c9`, `cyp2d6`, `cyp3a4`, each `{enabled, probability_min?, probability_max?, mode?: hard|flag}`; **`mode: flag` valid only in `dock2md filter`**, refused in `run`/`dock`).
- `dock2md filter -o out.sdf` refuses if any surviving compound lacks a 3D record (never invents coordinates).

### 6.4 `workflow_minimal.yaml` & `workflow_standard.yaml` (`dock2md run|dock --config`)
- `meta: {schema_version: 2}` (`1 | 2`; new vocabulary requires `2`).
- `receptor` (req), `ligands` (req), `ligand_reference` (or exclusive alias `ligand_chemistry`), `receptor_assembly: {assembly_id?, keep_chains: [...]}` (opt, verified against PDB on disk).
- `ligand_preparation`: `{enabled: false, smiles_column?, id_column?, sheet?, allow_salts: false, undefined_stereo: warn|refuse, optimize_existing_3d: false, n_conformers: 15, embedding_seed: 42}`.
- `docking` (req):
  - `engine`: `vina | smina | gnina | autodock4 | rdock` (read-only engines refused).
  - `gnina_score` (`gnina` only): `cnnscore` (default) `| cnnaffinity | minimizedaffinity`.
  - Per-engine blocks (illegal for other engines -> load error): `vina`/`smina` (`exhaustiveness`, `num_modes`, `seed`, `timeout`, `*_bin`); `gnina` (+ `cnn_scoring: none|rescore|refinement|metrorescore|metrorefine|all`); `autodock4` (`ga_run`, `ga_num_evals`, `timeout`, `*_bin`); `rdock` (`n_runs`, `timeout`, `*_bin`).
  - `box` (**REQUIRED** — exactly ONE mode enabled): `center: {enabled, coordinates: [x,y,z], size: [dx,dy,dz]}` (or flat `center`/`size`), `autobox_ligand: {enabled, file}`, `autobox_receptor: {enabled, ligand?: "A:E20:604"}`, `autobox_residues: {enabled, residues: [A:HIS41, ...]}`, plus `padding: 4.0` (modes 2–4). Must enclose `>= 5` receptor heavy atoms.
- `flexible_docking` (`vina|smina|gnina` + `.pdb` receptor only): `{enabled, residues: [...]}`.
- `complex_generation`: `{enabled: true (false refused), poses_per_compound: 1 (refused under dock), score_gate: {enabled: false, threshold: -7.0}, reconstruction: {include_hetatm: false, validate: true}}`.
- `interactions`: `{enabled: true}` (`false` = dock-only mode; requires `output.keep_raw_docking_output` and forbids interaction metrics/requirements).
- `binding_requirements` / `complex_requirements` (mutually exclusive when enabled; refused under `dock` or `interactions.enabled: false`).
- `ranking`: `{enabled, strategy, primary_metric, metrics: {...}}` (requires `output.final_ranking_csv` when enabled).
- `output` (req): `interactions_csv` (req for `run`), `final_ranking_csv` (req iff `ranking.enabled: true`), `run_manifest`, tri-state retention switches (`false | true | <dir_path>`: `keep_complexes`, `keep_raw_docking_output`, `keep_prepared_inputs`, `keep_ligand_structures` [auto-ON whenever complexes or poses kept]), `retention_layout: flat | sharded` (`<kind>/NNNN/` per 1,000 candidates).
- `execution`: `{workers: 1, resume: auto | always | never}`.

### 6.5 `workflow_existing_docking.yaml` (`dock2md interactions --config`)
- **Input (EXACTLY ONE enabled):**
  1. `docking: {enabled: true, receptor (req), path (req), ligand?, ligand_dir?}` (`ligand` and `ligand_dir` mutually exclusive).
  2. `complexes: {enabled: false, path (req), ligand_resname?: str}` — skips reconstruction, runs PLIP directly. Supports interaction-only `ranking:` and active-site requirements (add top-level `receptor:` for residue rules); **score-based metrics (`docking_score`, `docking_score_per_heavy_atom`, GNINA terms) are REFUSED** because complex PDBs have no docking score.
  3. `interactions_csv: {enabled: false, path (req)}` — skips reconstruction & PLIP; sub-second re-ranking & eligibility evaluation.
- `receptor` (optional top-level fallback for residue-referencing rules/metrics in `complexes`/`interactions_csv` mode).
- `identifier: {fetch_pubchem: false, source: auto | pubchem}`, `scores_input: null | <csv>`.
- `engine`: `vina | smina | gnina | autodock4 | rdock | glide | gold` (default `vina`), `gnina_score: cnnscore | cnnaffinity | minimizedaffinity`, `pose: "1"` (literal on-disk pose range, e.g. `1-3`, `1,2,4`).
- `complex_generation: {include_hetatm: false, validate: true}` (no `mode:` key — supplying `mode:` raises `AnalysisWorkflowConfigError`).
- `selection` (at most ONE criterion enabled): `{enabled: false, score_threshold: {enabled, threshold}, top_percent: {enabled, value}, top_n: {enabled, value}, unit: compound | pose}`.
- `binding_requirements`, `complex_requirements`, `ranking` (same schema/compiler as `workflow_standard.yaml`).
- `output`: `interactions_csv` (req), `final_ranking_csv` (req iff `ranking.enabled: true`), `keep_complexes` (**ONLY a folder path or `null`/`false` — boolean `true` is REFUSED**), `keep_plip_output`, `scores_output`, `run_manifest`.

### 6.6 `model_dataset.yaml` (`dock2md export-dataset --config`)
- `meta: {version: 2}` + top-level `model_dataset:`:
  - `output: output`
  - `docking` (exactly ONE enabled): `basic_settings: {enabled, receptor, ligands, engine, exhaustiveness, num_modes, box, workers: 1}` | `workflow_template: {enabled, file}` | `finished_run: {enabled, interactions}`.
  - `md_simulation` (at most ONE enabled): `simulate: {enabled, md_setup, top: 3, replicas: 3, on_failure: continue|stop}` | `finished_runs: {enabled, runs}`. Short trajectories (`< 10 ns` or `< 3` replicas) are flagged `below_guidance: true`.
  - `dataset`: `{actives: null, inactives: null, label_id_column: null (auto-detects molecule_chembl_id or identifier), feature_schema_input: null, pharmacophore: false (experimental), pharmacophore_min_support: 0.5, pharmacophore_max_enabled: 5}`.

### 6.7 MD Templates: `md_standard.yaml`, `md_apo.yaml`, `md_charmm.yaml`
- `engine: gromacs` (default, **Stable**) `| openmm` (**Stable**, `DD-510`).
- `force_field` (exactly ONE enabled — see Section 2 compatibility matrix):
  - `md_standard.yaml`: `gaff2: {enabled: true, acpype_bin: null}` | `openff: {enabled: false, offxml: openff-2.2.0.offxml}`.
  - `md_apo.yaml`: `gaff2: {enabled: true}` | `charmm36: {enabled: false, ff_dir}` (GROMACS-only; OpenMM refused) | `openff: {enabled: false}`. All ligand-param keys refused in apo mode.
  - `md_charmm.yaml`: `charmm36: {enabled: true, ff_dir, ligand_name: LIG, cgenff_charmm2gmx_script: null, err_path: null}` (`ff_dir`/`cgenff_charmm2gmx_script` refused on OpenMM).
- `input` (exactly ONE enabled; exclusive alias `ligand_chemistry` for `reference`):
  - `md_standard.yaml`: `complex: {enabled, file, reference (req), resname?, identifier?}` | `receptor_and_pose: {enabled, receptor, pose, reference (req), resname?, identifier?}`.
  - `md_apo.yaml`: `apo: {file (or receptor), identifier?}`.
  - `md_charmm.yaml` (**4 modes**):
    1. `charmm_gui: {enabled, directory, ligand_resname?, identifier?}` (`gromacs`, `openmm`)
    2. `complex_cgenff: {enabled, file, reference (REQ, may point to .mol2), str, mol2, resname?, identifier?}` (`gromacs` only)
    3. `receptor_and_pose_cgenff: {enabled, receptor, pose, reference (REQ), str, mol2, resname?, identifier?}` (`gromacs` only)
    4. `charmm_gui_split: {enabled, receptor_directory, ligand_directory, pose (.pdb both; .pdbqt gromacs only), reference?, ligand_mol2?, ligand_resname?, identifier?}` (`gromacs`, `openmm`)
- **Optional top-level safety policies:** `metal_site: {policy: refuse|acknowledge}`, `heteroatoms: {policy: strip|refuse}`, `steric_clash: {policy: refuse|acknowledge}`.
- `solvation`: `box: {type: cubic|dodecahedron|octahedron|triclinic (triclinic GROMACS-only), distance_nm: 1.2}`, `ions: {concentration_m: 0.0, positive: NA (OpenMM: NA|SOD|K|POT), negative: CL (OpenMM: CL|CLA)}`.
- `protocol` (**closed flat 14-key set — NEVER nest `protocol.production.length_ns`!**):
  `em_nsteps: 50000`, `timestep_fs: 2.0` (`> 2.0` requires `constraints: all-bonds`), `constraints: h-bonds`, `temperature_k: 300.0`, `tcoupl: v-rescale`, `pressure_bar: 1.0`, `pcoupl: c-rescale`, `pcoupltype: isotropic`, `nvt_length_ps: 100.0`, `npt_length_ps: 100.0`, **`production_length_ns: 10.0`**, `trajectory_interval_ps: 10.0` (must yield `>= 2` frames after `t=0`), `seed: null`, `version: v1 | v2` (`v1` frozen default; `v2` **Stable opt-in** per `DD-511`, GROMACS complex only — refused on OpenMM and apo).
  - `protocol.advanced` (closed 6-key set): `tau_t_ps: 0.1`, `tau_p_ps: 2.0`, `compressibility_bar: 4.5e-5`, `emtol_kj_mol_nm: 1000.0`, `energy_output_interval_ps`, `cutoff_nm` (FF defaults: CHARMM36 `1.2`, GAFF2 `1.2`, OpenFF `0.9`). Non-default GROMACS-only thermostat/barostat/advanced keys are refused under `engine: openmm`.
  - `protocol.v2` *(Stable opt-in per `DD-511`, read only when `version: v2`)*: `opening_force_constant_kj_mol_nm2: 1000.0`, `restraint_release_ks: [400.0, 100.0, 0.0]`, `rmsd_tolerance_nm: [0.2, 0.3]`, `stage_sequence: 6stage_canonical | 5stage_fallback`, `solvent_relax_length_ps: 250.0` (held at `min(100.0, temperature_k)` K with `gen-vel=yes`, `continuation=no`), `thermalize_length_ps: 250.0` (3-point linear annealing `100 -> temperature_k` over 80% + 20% plateau, `continuation=yes`, `gen-vel=no`), `density_relax_length_ps: 500.0`, `restraint_release_window_ps: 200.0` (receptor-aligned, PBC-unwrapped `w3` RMSD gate).
- `analysis`:
  - 12 default complex capabilities: `rmsd`, `rmsf`, `radius_of_gyration`, `sasa`, `interaction_persistence`, `thermodynamics`, `pca`, `covariance`, `dccm`, `ligand_com`, `ligand_rmsd`, `dssp`.
  - 8 default apo capabilities: excludes ligand-required (`sasa`, `interaction_persistence`, `ligand_com`, `ligand_rmsd`, `reference_interactions` — refused in apo).
  - 3 opt-in capabilities: `clustering`, `reference_interactions` (requires `analysis.expected_interactions: <yaml>`), `water_site` (GROMACS-only; requires `analysis.water_site: {reference: "<MDAnalysis sel>", site_atoms?, cutoff_nm?: 0.35}`).
  - GROMACS-only (`thermodynamics`, `sasa`, `water_site`) refused under `engine: openmm`; `mmpbsa` refused at load (deferred).
- `output: {workspace: run_output}`, `execution: {resume: false, replicas: 1, gmx_bin: null, nt: null}`.
- `openmm` *(only with `engine: openmm`; empty `openmm:` heading refused)*: `platform: CPU|CUDA|OpenCL|HIP`, `friction_per_ps: 1.0`, `checkpoint_interval_steps: 5000`, `state_report_interval_steps: 500`, `small_molecule_forcefield`, `protein_forcefield_files`.

### 6.8 `md_batch.yaml` (`dock2md md batch`)
Exactly ONE of 4 modes enabled:
1. `multiple_ligands: {enabled, md_setup, ligands: [...]}` — ONE consistent shape across enabled rows: Shape 1 (`name, enabled, prepared_complex, reference_ligand, ligand_name?`), Shape 2 (`name, enabled, charmm_gui_output, ligand_name?`), or Shape 3 (`name, enabled, protein, docked_ligand, reference_ligand, ligand_name?`).
2. `multiple_simulations: {enabled, simulations: [{name, enabled, md_setup}, ...]}`.
3. `parameter_sweep: {enabled, md_setup, runs: [{name, enabled, protocol: {...}}, ...]}`.
4. `custom_per_run_settings: {enabled, md_setup, runs: [{name, enabled, settings: {...}}, ...]}`.
Shared keys: `on_failure: stop | continue`, `resume: false | true`, `workspace_root`, `combined_results: {enabled: true, figure: [tiff, svg]}` (Option 1 only; **combined RMSF is generated ONLY for Shape 3 when every ligand shares the same `protein:` path**; multi-replica `replica_NN/analysis/` CSVs auto-resolved per `DD-508`).

### 6.9 Execution Profiles (`execution_local.yaml`, `execution_hpc_slurm.yaml`, `execution_remote_ssh.yaml`)
- `meta: {schema_version: 1}`, `backend: local | ssh | slurm` (`slurm` = `ssh` + `scheduler: slurm`), `scheduler: none | slurm`.
- `connection` (`ssh` only; refused on `local`): `host` (req), `username`, `port`, `identity_file`, `ssh_options`; `remote_workdir` (`ssh` only).
- `environment`: `modules`, `conda_env`, `prelude`.
- `transfer`: `method: rsync | tar` (**`scp` refused**), `upload: {exclude: [...]}`, `download: {results: true, trajectories: null, logs: true, on_failure: true}`.
- `resources` (**refused when `scheduler: none`**): `cpus`, `memory`, `gpus`, `walltime` (quoted), `partition`, `account`, `extra_directives`.
- `monitor`: `poll_interval: 30`, `stream_logs: true`, `timeout: null`; `cleanup: keep | remove` (`remove` + `download.results: false` refused).
- **Remote path rule:** Every path in the workflow YAML must be relative and remain inside the workflow file's directory (validated pre-upload).

### 6.10 `interaction_profile.csv`
- Generate starter: `dock2md profile-template -c cocrystal.pdb -o profile.csv` or `dock2md profile-template -r rec.pdb -d pose.sdf [-l ref.sdf] [--pose 1] -o profile.csv`.
- Columns: required `chain` (blank or `_` = any-chain wildcard, `DD-507`), `residue` (`ASP123`, `TRP60D`, or inline `A:ASP123`), `interaction_type` (one of 8 PLIP types); optional `distance` (Å), `angle` (°), `comment`. Non-empty `weight` column is **refused**.
- Band syntax: `<=X`, `<X`, `>=X`, `>X`, or closed `LO-HI` (`lo <= hi`). Blank cell = presence-only.
- Scoring: desired coverage `satisfied / len(declared)` (`chemistry_basis: "curated_profile"`). Pairing `profile_csv` with `interaction_similarity.geometry.enabled: true` is **refused**.

---

## 7. PLIP 3.0.0, Active-Site Rules & Multi-Metric Ranking Contract

### 7.1 All 8 PLIP 3.0.0 Interaction Types & Geometry Grading Constants
Canonical feature key: `"{chain}:{RESNAME}{resnum}:{interaction_type}"` (blank chain -> `_`).

| `interaction_type` | Graded Distance Quantity | Angle Recorded? | `profile_csv` Dist Band (PLIP Ceiling) | `profile_csv` Angle Band | Path B Cosine-Plateau `(optimum, cutoff)` Å | Grading Class |
|---|---|---|---|---|---|---|
| `hydrogen_bond` | **`details["dist_d_a"]` (D···A)** (NOT H···A) | Yes (`don_angle`) | Yes (`4.1` Å) | Yes | `(3.1, 4.1)` | Distance-graded |
| `salt_bridge` | `distance` | No | Yes (`5.5` Å) | No (refused) | `(4.0, 5.5)` | Distance-graded |
| `pi_cation` | `distance` | No | Yes (`6.0` Å) | No (refused) | `(4.5, 6.0)` | Distance-graded |
| `halogen_bond` | `distance` | Yes (`don_angle`) | Yes (`4.0` Å) | Yes | `(3.3, 4.0)` | Distance-graded |
| `metal_complex` | `distance` | No | Yes (`3.0` Å) | No (refused) | `(2.4, 3.0)` | Distance-graded |
| `hydrophobic` | *(none)* | No | **No (refused)** (`4.0` Å) | No (refused) | *(flat `1.0`)* | Presence-only |
| `pi_stacking` | `centdist` | Yes (`angle`) | Yes (`5.5` Å) | Yes | *(flat `1.0`)* | Ungraded |
| `water_bridge` | `dist_aw` | Yes (`don_angle`) | Yes (unchecked) | Yes | *(flat `1.0`)* | Ungraded |

- **Path B (`important_residue_coverage.geometry: {enabled: true}`):** `q = 1.0` for `d <= optimum`; `q = 0.5 * (1 + cos(pi * (d - optimum) / (cutoff - optimum)))` for `optimum < d < cutoff`; `q = 0.0` for `d >= cutoff`. Missing/ungraded -> `1.0`. Multiple contacts on one key take `max`.
- **Path A (`interaction_similarity.geometry: {enabled: true}` with `pose:`/`interactions_csv:`):** `q = exp(-(d_cand - d_ref)^2 / (2 * 1.5^2))` (fallback Path B if ref lacks geometry); similarity = `sum(q(f) for f in Q ∩ R) / |Q ∪ R|`.

### 7.2 Active-Site Rules (`binding_requirements` vs `complex_requirements`)
At most ONE requirement block may be enabled (requires `interactions.enabled: true`):
- `binding_requirements`: flat list `essential_residues: [{residue: A:ASP123, interaction?: hydrogen_bond}, ...]`; `mode: filter` gates eligibility (`AllOf`); `mode: penalize` keeps all compounds eligible and feeds metric `essential_residue_satisfaction`.
- `complex_requirements`: arbitrary nested Boolean tree under `mandatory:` using `all_of: [...]` and `any_of: [...]` over leaf nodes `{residue: <token>, interaction?: <type>}`; gates eligibility before ranking.
- Ineligible compounds stay in `final_ranking.csv` with `interaction_eligibility_pass=false`, failure reason, and blank `final_rank`.

### 7.3 All 4 Ranking Strategies & All 10 YAML Metrics
- **Strategies:** `single` (exactly 1 metric; emits `dscore`), `lexicographic` (`>= 2` metrics; **no `dscore`**), `rank_sum` (`>= 2` metrics; fractional average ranks, missing-data-neutral mean, emits `dscore`), `weighted_rank_sum` (`>= 2` metrics + non-negative weights with `>= 1` positive; normalized weighted mean over available metrics; emits `dscore`).
- **`dscore` (`0–100`):** `100.0 * (N - r) / (N - 1)` (`N` eligible, `r` 1-based fractional rank; `N=1 -> 100.0`).
- **Relative weights:** Disabling a metric (`enabled: false`) silently drops it and renormalizes remaining enabled weights to `1.0` (both written and effective weights logged in `run_manifest.json`).
- **10 YAML-configurable metrics** (direction overrides are **refused**; mixed engine directions across rows are **refused**; all-null metrics raise `RankingError`):
  1. `docking_score` *(engine-owned; pose-selectable)*
  2. `docking_score_per_heavy_atom` *(engine-owned; pose-selectable)*
  3. `cnn_score` *(GNINA only; `higher_is_better`; pose-selectable)*
  4. `cnn_affinity` *(GNINA only; `higher_is_better`; pose-selectable)*
  5. `minimized_affinity` *(GNINA only; `lower_is_better`; pose-selectable)*
  6. `hydrogen_bonds` *(`higher_is_better`)*
  7. `important_residue_coverage` *(v1 alias `key_contact_satisfaction`; `higher_is_better`; `residues:` weighted + optional `geometry:`)*
  8. `binding_site_coverage` *(`higher_is_better`; `residues:` unweighted, any interaction type)*
  9. `interaction_similarity` *(v1 alias `fingerprint_similarity`; `higher_is_better`; `reference_compound:` `pose` | `interactions_csv` | `profile_csv` + optional `geometry:`)*
  10. `essential_residue_satisfaction` *(`higher_is_better`; **requires `binding_requirements.mode: penalize`**)*
  - *(Python-API-only: `curated_site_contact_score` is **refused in workflow YAML**, `DD-507`.)*
- **Tie-breaking:** `primary_metric` (score-based only) selects representative pose per compound (intra-compound ties -> lowest pose number). Compound-level ranking ties break deterministically by ascending **`compound_id`**.

---

## 8. 7-Engine Docking & Import Matrix + Reliability Flags

| Engine (`--engine`) | Execute? | Import? | File Format | Native Score & Direction | Native Chemistry? |
|---|---|---|---|---|---|
| `vina` *(default)* | Yes | Yes | `.pdbqt` | `vina_affinity` (`lower_is_better`, kcal/mol) | No (needs `-l` / `REMARK SMILES`) |
| `smina` | Yes | Yes | `.pdbqt` | `minimizedAffinity` (`lower_is_better`, kcal/mol) | No |
| `gnina` | Yes | Yes | `.pdbqt` | `CNNscore` (`higher`, default) / `CNNaffinity` (`higher`) / `minimizedAffinity` (`lower`) | No |
| `autodock4` | Yes | Yes | `.dlg` | Estimated Free Energy (`lower_is_better`, kcal/mol; sorted across all GA runs) | No |
| `rdock` | Yes | Yes | `.sd`, `.sdf` | `SCORE` / `rxdock.score` (`lower_is_better`, sorted by score) | Yes |
| `glide` | **Read-only** | `interactions`/`screen`/`rank` (**`build` refused**) | `.maegz`, `.mae` | `r_i_docking_score` / `r_i_glide_gscore` (`lower_is_better`, kcal/mol) | Yes (multi-compound container) |
| `gold` | **Read-only** | `interactions`/`screen`/`rank` | `gold_soln_<stem>_m<m>_<s>.sdf` | `Gold.<X>.Fitness` (`higher_is_better`, grouped by `<stem>`) | Yes (1 pose/file) |
| `generic` | No | `build`/`batch` only | `.pdb`, `.sdf`, `.sd`, `.mol2` | None | Per-file |

- **`docking_reliability_flags`** (diagnostic only — logged in `interactions.summary.csv`, never refused): `flexible_ligand` (`TORSDOF > 10`), `outside_benchmarked_torsions` (`TORSDOF > 32`), `ligand_exceeds_box` (span > largest box edge), `broken_bond_pose` (covalent bond `> 2.5 Å`, catches Meeko macrocycle ring-opening).

---

## 9. Complete Exit-Code, Exception & Safe Agent Remediation Matrix

### 9.1 Exit Codes & `DOCK2MD_OUTCOME:` Stderr Markers
- `0` -> *(no marker)*: Success (or `run` partial failure without `--strict` when `>= 1` succeeded).
- `1` -> `DOCK2MD_OUTCOME: typed_error <ClassName>`: Any `Dock2MDError` subclass (expected refusal, external-tool failure, `SimulationInterrupted`, `--strict` / all-failed).
- `1` -> `DOCK2MD_OUTCOME: unexpected_error <ClassName>`: Unanticipated non-`Dock2MDError` crash (full traceback).
- `1` -> `DOCK2MD_OUTCOME: reported_failure exit_code=1`: Clean structured failure (`validate-config`, `doctor`, `dock` 0 selected, `md progress` on OpenMM/missing `sim/`, `md batch` item failures, bare `dock2md`).
- `2` -> `DOCK2MD_OUTCOME: exit_requested exit_code=2`: CLI argparse error or parser-wrapped `WorkflowConfigError` / `AnalysisWorkflowConfigError` / `ChemblConfigError`.
- `130` -> `DOCK2MD_OUTCOME: interrupted`: `SIGINT` / Ctrl-C (`run`/`dock`).
- `143` -> `DOCK2MD_OUTCOME: exit_requested exit_code=143`: `SIGTERM` during `run`/`dock` (`RunTerminated`).

### 9.2 Complete Exception & Remediation Table (All 3 Surfaces)

| Exception Class | Surface | Exact Trigger / Numeric Threshold | Safe Agent Action (DO / NEVER DO) |
|---|---|---|---|
| `TemplatePlaceholderError` | 1 | Active `"***"` placeholder in enabled YAML subtree | **DO:** Replace placeholder or set `enabled: false`. |
| `WorkflowConfigError` / `AnalysisWorkflowConfigError` / `MDWorkflowConfigError` / `BatchConfigError` / `ChemblConfigError` / `InteractionsConfigError` / `BuildConfigError` | 1 | Schema error, unknown key, box missing/duplicated, invalid mode/metric, `--mode auto|visualization` on `interactions`/`screen`, `keep_complexes: true` in `workflow_existing_docking.yaml`, score metrics in `ranking:` with `complexes:`, GROMACS-only analysis keys under `engine: openmm` | **DO:** Run `dock2md validate-config <file>` and fix reported keys/modes. |
| `ChiralInversionError` | 2 | Realised 3D coords invert a declared `R/S` tetrahedral centre or flip a declared `E/Z` double bond vs `-l` | **DO:** Check whether `-l` or the pose has the wrong isomer; fix `-l` or re-dock. **NEVER:** Bypass via `obabel` or `--mode visualization`. |
| `StereochemicalAmbiguityError` | 2 | Tetrahedral centre near-planar (`\|v_norm\| < 0.10`) or `E/Z` double-bond torsion `60.0° < torsion < 120.0°` | **DO:** Re-dock or supply undistorted 3D conformer. **NEVER:** Strip stereo or pass `--no-validate`. |
| `CoordinateTransferError` | 2 | Any X–H bond outside `0.9 < d < max(1.45, r_cov(X) + 0.56)` Å (`DD-506`), any H `< 1.6 Å` from non-bonded heavy atom, or RDKit 3D stereo failure | **DO:** Inspect collapsed pose geometry / protonation template. **NEVER:** Drop hydrogens before MD. |
| `LigandAdmissibilityError` | 2 | `> 1` PDB `MODEL`, multiple ligand `altLoc`, PDB `LINK`/distance-backed `CONECT` to protein, or unrecorded covalent contact `d <= 1.15 * (r_cov_1 + r_cov_2)` | **DO:** Split single `MODEL`; select one `altLoc`; if covalent adduct, stop (out of scope). **NEVER:** Delete `LINK`/`CONECT` on covalent ligands. |
| `LigandPreparationError` | 2 | Bad SMILES, multi-fragment salt without `--allow-salts`, bonded disallowed metal (`Z in {12,20,25..30,42,44..48,78..80}`), bare PDBQT without `--ligand-reference`, missing SMILES column, or unspecified stereo under `--undefined-stereo refuse` | **DO:** Pass explicit `--smiles-column`/`--ligand-reference`, fix stereo, or opt into `--allow-salts` if intended. |
| `MappingError` / `DuplicateAtomNameError` / `MissingAtomError` / `MissingHeavyAtomError` / `AtomMismatchError` | 2 | Heavy-atom graph mismatch between `-l` and pose (includes macrocycle `>= 12`-ring hint if Meeko wrote `CG0/G0`) | **DO:** Verify `-l` matches exact heavy-atom graph; inspect macrocycles for ring opening. |
| `LigandDetectionError` / `LigandSelectorSyntaxError` | 2 | 0 or `> 1` ligand HETATM candidates, or malformed `CHAIN:RESNAME:RESNUM` | **DO:** Run `dock2md detect-ligand <pdb>` and pass `--ligand-resname CHAIN:RESNAME:RESNUM`. |
| `ValidationError` / `AtomCountMismatchError` / `AtomOrderMismatchError` / `CoordinateMismatchError` / `ChemistryMismatchError` / `ComplexPreparationError` / `GeometryOptimizationError` | 2 | Post-reconstruction invariant violated, or redocking ligand `> 25 Å` from receptor (`< 5` atoms in box) | **DO:** Verify receptor and ligand share coordinate frame; never mask with `--no-validate` or `--allow-unaligned-reference`. |
| `StericClashError` | 3 | Non-covalent ligand–protein heavy-atom pair `d < 0.75 * (r_vdW_1 + r_vdW_2)` | **DO:** Re-dock or choose non-clashing pose; only use `steric_clash.policy: acknowledge` with explicit user sign-off. |
| `PreparationError` | 3 | Backbone chain gap `C(i)–N(i+1) > 0.2 nm` (`2.0 Å`) within a chain, or `pdb2gmx`/solvation/`genion` failure | **DO:** Model missing loop externally or add explicit `TER` / caps if intentional break. **NEVER:** Let `pdb2gmx` bridge missing loops. |
| `MetalCoordinationError` / `UnsupportedMetalError` | 3 | Ligand donor (`N,O,S,SE,F,CL,BR,I`) within `<= 3.0 Å` (`NA/CA <= 3.2`, `K <= 3.4`) of metal, or ion outside 56 Amber14SB ions (blank-element scanner recognizes 9 3-letter CHARMM ions: `SOD,POT,CAL,CES,LIT,RUB,BAR,ZN2,CD2`; 4-char `CU1P`/`FE2P` outside PDB cols 18–20) | **DO:** Stop and report limitation; rename standard CHARMM 3-letter ion if appropriate; never delete catalytic metals. |
| `UnsupportedResidueError` | 3 | Residue absent from target FF `.rtp`/`.r2b` (DNA/RNA, foreign FF protonation names `HSD`/`LYSH`, modified `MSE`) | **DO:** Report out-of-scope or rename foreign FF variant with user sign-off. **NEVER:** Mutate `MSE -> MET` silently. |
| `UnsupportedHeteroatomError` | 3 | Non-water/non-ion HETATM (13 named cofactors `HEM,NAD,NDP,FAD,FMN,SAM,SAH,ATP,ADP,AMP,GDP,GTP,PLP` + others) when `heteroatoms.policy: refuse` | **DO:** Report cofactor out-of-scope (external FF/CHARMM-GUI required) or remove verified buffer additive. |
| `PLIPContractViolation` / `PLIPError` / `PLIPAtomIdError` / `PLIPSiteSelectionError` | 3 | `plip != 3.0.0`, PLIP run failure, atom-ID mismatch, or multi-ligand complex needing `--ligand-resname` | **DO:** Install `plip=3.0.0` via conda-forge; pass `--ligand-resname` if cofactors present. |
| `ParameterizationError` / `ParameterExportError` / `CharmmGuiProjectError` / `ReceptorExtractionError` | 3 | ACPYPE/CGenFF/OpenFF failure or malformed CHARMM-GUI directory | **DO:** Verify ligand net formal charge, explicit H, and `.str`/`.mol2` atom order / CHARMM-GUI folder layout. |
| `ExecutionPolicyError` / `ExecutionPolicyV2ScopeError` | 3 | `dt > 2 fs` without `all-bonds`, membrane pressure coupling (`semiisotropic`/`surface-tension`/`anisotropic`), or `v2` requested on OpenMM/apo | **DO:** Use `dt <= 2 fs` with `h-bonds` (or `all-bonds`), isotropic coupling, and Protocol `v1` (or `v2` on GROMACS complex). |
| `SimulationInterrupted` / `SimulationError` | 3 | `SIGINT`/`SIGTERM` forwarded cleanly to `mdrun` (writes `.cpt`) OR `grompp`/`mdrun`/OpenMM failure | **DO:** On `SimulationInterrupted`, resume via `dock2md md run ... --resume`. On `SimulationError`, inspect `sim/<stage>.log` & `md.ledger.csv`. |
| `WriterError` | 3 | Existing output without `--overwrite`; foreign `run_manifest.json` without `--overwrite-manifest`; truncated/unterminated checkpoint tail; interactions/summary or coordinates row mismatch; library changed since checkpoint; `dock` vs `run` cross-mode resume; PDB coordinate overflow outside `[-999.999, 9999.999]` or 62-chain exhaustion | **DO:** Use fresh output dir, `--overwrite` / `--overwrite-manifest` as appropriate, or resume with exact identical command/config/library. **NEVER:** Hand-edit checkpoint CSVs. |
| `MDResumeError` | 3 | Fresh `md run` on workspace with existing completed/unreadable `md.ledger.csv`; `--resume` config/version mismatch; switching `replicas=1 <-> >1` | **DO:** Pass `--resume` with identical scientific config/replica layout, or use a fresh `--workspace`. **NEVER:** Delete/edit `md.ledger.csv` or `md.ledger.run_provenance.json`. |
| `DockingRunnerError` / `ReaderError` / `ParserError` / `RankingError` / `ModelDatasetError` / `EndToEndError` / `DispatchError` / `DependencyMissingError` | 3 | Box outside `[8, 50] Å` or `< 5` atoms; binary missing; `--resume always` + `--overwrite` conflict; `--strict`/all-failed; bad input file; SSH/Slurm dispatch failure; missing tool | **DO:** Run `dock2md doctor`, `dock2md box`, or `--execution-dry-run`; follow `Expected / Found / Suggestion`. |

---

## 10. Exact Output File Trees & CSV/JSON Schemas

### 10.1 Interaction & Ranking CSVs
- **`interactions.csv` (22 cols):** `identifier`, `pose`, `docking_engine`, `score_name`, `score_value`, `score_direction`, `score_units`, `protein_chain`, `protein_resname`, `protein_resnum`, `ligand_chain`, `ligand_resname`, `ligand_resnum`, `interaction_type`, `protein_atom_ids`, `ligand_atom_ids`, `distance`, `angle`, `source`, `ligand_source`, `details`, `chemistry_basis`.
- **`interactions.summary.csv` / `docking_summary.csv` (21 cols):** `identifier`, `pose`, `cid`, `ligand_source`, `status` (terminal: `ok`, `zero_interactions`, `gated`, `filtered`, `docked`; retried on resume: `failed`), `interaction_count`, `failure_stage`, `exception_type`, `message`, `chemistry_basis`, `heavy_atom_count`, `candidate_index`, `docking_engine`, `score_name`, `score_value`, `score_direction`, `score_units`, `raw_scores_json`, `torsdof`, `ligand_span_a`, `docking_reliability_flags`.
- **`interactions.coordinates.csv` (21 cols, 1:1 row-aligned with `interactions.csv`):** `identifier`, `pose`, `protein_chain`, `protein_resname`, `protein_resnum`, `ligand_chain`, `ligand_resname`, `ligand_resnum`, `interaction_type`, `protein_atom_ids`, `ligand_atom_ids`, `ligand_feature`, `ligand_x`, `ligand_y`, `ligand_z`, `protein_x`, `protein_y`, `protein_z`, `water_x`, `water_y`, `water_z`.
- **`final_ranking.csv`:** 15 fixed base cols (`final_rank`, `compound_id`, `representative_pose`, `representative_pose_primary_metric`, `interaction_eligibility_pass`, `interaction_eligibility_failure_reason`, `docking_engine`, `execution_primary_score`, `heavy_atom_count`, `docking_score`, `docking_score_direction`, `ranking_strategy`, `ranking_metrics_requested_count`, `ranking_metrics_available_count`, `is_reference_compound`) + dynamic metric & `*_details` cols + (`rank_sum`/`weighted_rank_sum`) `<metric>_rank` & `aggregate_rank_value` + `dscore` (omitted for `lexicographic`) + `tie_break_reason`.

### 10.2 Provenance Files (`run_manifest.json`, `PROVENANCE.md`, `CITATION.txt`, `prep/prepared.json`)
- **`run_manifest.json`** (atomic `.tmp` + `os.replace`, `sort_keys=True`, `None` omitted): top-level `schema_version` (`1`), `dock2md_version`, `command`, `owner`, `total_wall_seconds`, `funnel` (18 counts), `provenance` (`python_version`, `platform`, `machine`, `cpu_count`, `dock2md_git_commit`, `dependency_versions` [invoked-only tools; unprobeable = `"unknown"` here, suppressed in `PROVENANCE.md`/`CITATION.txt`], `command_line`, `working_directory`), plus stage detail (`run_stage` incl. `input_provenance.user_inputs` SHA-256s & written/effective `ranking_weights`; `md_stage` incl. `effective_mdp`, `equilibration_evidence`, `protonation_states`, `pbc_state`, `system_composition`, `input_provenance`, `replicas`, `resume`; `interactions_stage`; `fingerprint_stage`).
- **`PROVENANCE.md` & `CITATION.txt`:** Rendered directly from `run_manifest.json` (`CITATION.txt` lists invoked software, detected versions, and homepages — no bundled BibTeX).
- **`prep/prepared.json` (`schema: "dd324-v2"`, written by `md prepare` / `md run`):** 19 always-present keys (`schema`, `dock2md_version`, `python_version`, `created_at_utc`, `input_fingerprint`, `topology`, `coordinates`, `force_field_family`, `water_model`, `declared_net_charge`, `actual_net_charge`, `receptor_force_field`, `ions_added`, `gmx_version`, `resolved_solvation`, `ligand_parameterization` [separating `ACPYPE` & `AmberTools` versions], `inputs`, `files`) + optional `source_inputs`, `command_line`. `md prepare` intentionally writes no `run_manifest.json`.

### 10.3 MD Workspace Tree & `md.ledger.csv`
- **`md.ledger.csv` (8 cols):** `compound_id`, `stage`, `status` (`running|completed|failed`), `coordinate_path`, `checkpoint_path`, `wall_seconds`, `exit_code` (`-signum` on signal interrupt), `timestamp_utc`.
- **Workspace layout:**
  ```text
  <workspace>/
  ├── param/                         # Complex mode only (ACPYPE / OpenFF / CGenFF ligand artifacts)
  ├── prep/
  │   ├── derived_receptor.pdb
  │   ├── prepared.json              # Schema dd324-v2 (SHA-256 digests + provenance)
  │   └── ... (.top / .gro / .xml)
  ├── md.ledger.csv                  # Single-replica root (or inside replica_01/..replica_NN/)
  ├── md.ledger.run_provenance.json
  ├── sim/                           # Stage trajectories, checkpoints, logs (.xtc/.cpt/.edr/.log/.dcd)
  ├── analysis/                      # report.md, figures/, rmsd.csv, ligand_rmsd.csv, rmsf.csv,
  │                                  # radius_of_gyration.csv, sasa.csv, thermodynamics.csv, pca_*.csv,
  │                                  # covariance.csv, dccm.csv, ligand_com.csv, dssp*.csv, cluster_*.csv,
  │                                  # water_site.csv, frame_interactions.csv, retention.csv,
  │                                  # interaction_occupancy.csv, reference_occupancy.csv
  ├── run_manifest.json
  ├── PROVENANCE.md
  └── CITATION.txt
  ```

### 10.4 `export-dataset` Bundle
- `compounds.csv` (28 cols: `identifier`, `pose`, `status`, `in_feature_matrix`, `interaction_count`, `feature_count`, `heavy_atom_count`, `docking_engine`, `score_name`, `score_value`, `score_direction`, `score_units`, `chemistry_basis`, `ligand_source`, `activity_class`, `canonical_smiles`, `pchembl_median`, `pchembl_min`, `pchembl_max`, `n_activity_records`, `n_pchembl_values`, `activity_types`, `n_assays`, `n_documents`, `smiles_source`, `murcko_scaffold`, `md_simulated`, `representative`).
- `features_binary.csv` (`identifier, pose, *vocabulary`), `features_quality.csv` (4-decimal quality), `feature_schema.csv` (`order_index, feature_key`), `pharmacophore_points.csv` (16 cols when `.coordinates.csv` exists), `dataset_manifest.json` (`decision: "DD-362"` + SHA-256s + counts), `DATASET_CARD.md`.
- Optional `--md-runs`: `md_occupancy.csv` (13 cols), `features_md_occupancy.csv`, `md_runs_resolved.csv`.
- Optional `--pharmacophore` *(experimental)*: `pharmacophore.json` (Pharmit format, `>= 3` enabled points) & `pharmacophore_features.csv` (17 cols).

---

## 11. Resume, Interruption & Process-Safety Contracts

### 11.1 `run` / `dock` Resume Decision Matrix (`resolve_resume_decision`)

| `--resume` | `--overwrite` | Checkpoint `ABSENT` | Checkpoint `RESUMABLE` | `COMPLETE` / `UNUSABLE` |
|---|---|---|---|---|
| `auto` (default) | `False` | Start fresh | **Resume** | Refuse (`DockingRunnerError`) |
| `auto` | `True` | Start fresh | Overwrite (clears prior shards/manifests) | Overwrite |
| `always` | `False` | Refuse (`DockingRunnerError`) | **Resume** | Refuse (`DockingRunnerError`) |
| `always` | `True` | Refuse (contradiction) | Refuse | Refuse |
| `never` | `False` | Start fresh | Refuse (`WriterError`) | Refuse (`WriterError`) |
| `never` | `True` | Start fresh | Overwrite | Overwrite |

- **Integrity checks (zero bytes modified before refusal):** Last byte of every checkpoint CSV/JSONL must be `\n`, all rows parse cleanly (`WriterError` on truncated tail); no `interactions.csv` row without `.summary.csv` row; `interactions.csv` and `.coordinates.csv` row counts match; positional `candidate_index -> identifier` matches unchanged library; `dock` (`docked`) and `run` (`ok`/`zero_interactions`) refuse cross-mode resume (`WriterError`); foreign `run_manifest.json` `owner` requires explicit `--overwrite-manifest`.
- **Signals:** `SIGINT` on `run`/`dock` exits `130` (`DOCK2MD_OUTCOME: interrupted`); `SIGTERM` kills spawned descendants after 5 s grace and exits `143` (`exit_requested exit_code=143`); `SIGINT`/`SIGTERM` during `md run` forwards signal once to `mdrun` for clean `.cpt`, logs `exit_code=-signum` in `md.ledger.csv`, and raises `SimulationInterrupted` (`typed_error SimulationInterrupted`, exit `1`, halting `md batch` even under `on_failure: continue`). Stale MDAnalysis `.xtc` offset caches are cleared automatically before regenerating trajectories (`DD-510`, PR `#7`).
- **Windows (`win32`, `v0.5.1`):** `reconfigure(errors="replace")` keeps active console encoding safe for `Å`/`—`; subprocess captures use `encoding="utf-8", errors="replace"`; process-tree cleanup uses stdlib `ctypes` `kernel32` Toolhelp32; CHARMM36 FF linking falls back from `symlink_to(..., target_is_directory=True)` to `shutil.copytree`.

---

## 12. Verified Copy-Pasteable Agent Recipes (All YAMLs Validated via `validate-config`)

### Recipe A: Reconstruct MD-Ready Ligand `.sdf` & Complex `.pdb` From Docked `.pdbqt`
```bash
# 1. MD-ready ligand SDF (direct input for ACPYPE/GAFF2, CGenFF, CHARMM-GUI Ligand Reader, OpenFF)
dock2md reconstruct-ligand -d poses/donepezil.pdbqt -l refs/donepezil.sdf --pose 1 -o donepezil_pose1.sdf

# 2. MD-ready complex PDB (direct input for GROMACS md run / pdb2gmx, CHARMM-GUI, OpenMM, PLIP)
dock2md build -r receptor.pdb -d poses/donepezil.pdbqt -l refs/donepezil.sdf --mode md --pose 1 -o complexes/
```

### Recipe B: Single-Config Existing-Docking PLIP `3.0.0` + Boolean Filter + Multi-Metric Ranking
```yaml
# Save as existing_triage.yaml; validate with: dock2md validate-config --kind interactions existing_triage.yaml
docking:
  enabled: true
  receptor: receptor.pdb
  path: docking/
  ligand_dir: ligands/
engine: vina
pose: "1"
complex_generation:
  include_hetatm: false
  validate: true
complex_requirements:
  enabled: true
  mandatory:
    all_of:
      - {residue: A:PHE295, interaction: hydrogen_bond}
      - any_of:
          - {residue: A:TRP86, interaction: pi_stacking}
          - {residue: A:TRP286, interaction: hydrophobic}
ranking:
  enabled: true
  strategy: weighted_rank_sum
  primary_metric: docking_score
  metrics:
    docking_score: {enabled: true, weight: 0.50}
    important_residue_coverage:
      enabled: true
      weight: 0.50
      geometry: {enabled: true}
      residues:
        - {residue: A:PHE295, interaction: hydrogen_bond}
        - {residue: A:TRP286, interaction: hydrophobic}
output:
  interactions_csv: output/interactions.csv
  final_ranking_csv: output/final_ranking.csv
  keep_complexes: output/complexes
  run_manifest: output/run_manifest.json
```
```bash
dock2md validate-config --kind interactions existing_triage.yaml
dock2md interactions --config existing_triage.yaml
```

### Recipe C: Verified GROMACS Protocol v1 MD (`md_standard.yaml`)
```yaml
# Save as md_standard.yaml; validate with: dock2md validate-config --kind md md_standard.yaml
engine: gromacs
force_field:
  gaff2:
    enabled: true
input:
  complex:
    enabled: true
    file: complexes/donepezil_pose1_complex.pdb
    reference: refs/donepezil.sdf
    resname: null
protocol:
  version: v1             # Frozen default; set version: v2 for opt-in restrained equilibration (DD-511)
  production_length_ns: 10.0
output:
  workspace: run_output
```
```bash
dock2md validate-config --kind md md_standard.yaml
dock2md md prepare md_standard.yaml
dock2md md run md_standard.yaml --threads 8 --device auto
dock2md md progress run_output/
# If interrupted:
dock2md md run md_standard.yaml --resume --threads 8 --device auto
```

### Recipe D: Verified OpenMM GAFF2 MD (`md_openmm.yaml`, omitting GROMACS-only `sasa`/`thermodynamics`)
```yaml
# Save as md_openmm.yaml; validate with: dock2md validate-config --kind md md_openmm.yaml
engine: openmm
force_field:
  gaff2:
    enabled: true
input:
  complex:
    enabled: true
    file: complexes/donepezil_pose1_complex.pdb
    reference: refs/donepezil.sdf
    resname: null
protocol:
  version: v1
  production_length_ns: 10.0
analysis:
  capabilities:
    - rmsd
    - rmsf
    - radius_of_gyration
    - interaction_persistence
    - pca
    - covariance
    - dccm
    - ligand_com
    - ligand_rmsd
    - dssp
output:
  workspace: run_output_openmm
```
```bash
dock2md validate-config --kind md md_openmm.yaml
dock2md md run md_openmm.yaml --device auto
```

### Recipe E: End-to-End ChEMBL -> Filter -> Dock/Rank -> ML Dataset Export -> Remote Slurm Dry-Run
```bash
dock2md chembl retrieve chembl.yaml -o chembl_out/
dock2md validate-config workflow_standard.yaml
dock2md run --config workflow_standard.yaml --filter-config filtering.yaml --undefined-stereo refuse --execution execution_hpc_slurm.yaml --execution-dry-run
dock2md export-dataset -i output/interactions.csv -o ml_dataset/ --actives chembl_out/actives.csv --inactives chembl_out/inactives.csv --label-id-column molecule_chembl_id
```

---

## 13. Measured Validation Evidence & Explicit Scope Boundaries

### 13.1 Frozen `v0.5.0` Manuscript Baseline (`doi:10.5281/zenodo.24650808`)
- **Fast test suite:** `7,883` passing non-slow unit/contract tests (`0` failed, `27` skipped; `1,246` config/template/ranking/batch contract tests across `37` modules).
- **wwPDB Cohorts (`N = 1,210`):** `0` unhandled tracebacks across Pop B (`600`), Reference-Discrepancy Registry (`138`, `12/12` genuine conflicts refused), and 2026 temporal holdout Pop C (`472`, `6/6` observed conflicts + `1` twisted double bond refused).
- **Synthetic Inversion Stress Test (`5,371` CLI runs):** `3,026/3,026` inversions refused; `0/2,339` stereochemical false positives (`36/2,339` non-stereo typed refusals).
- **Explicit Wrong-Face Hydrogen Audit:** Reduced wrong-face H from `304/460` (`66.1%`) Pop B and `1,664/4,201` (`39.61%`) across 22 DEKOIS Vina dirs to `0/447` and `0/4,183` (`0.00%`); `98/100` H-flips caught vs `0/96` default PoseBusters.
- **Astex Diverse External Redocking:** `85` complexes x `3` seeds (`255` runs): `68/85` completed, `17/85` deterministic Meeko cofactor/glycan refusals, `0` unhandled tracebacks.
- **Controlled Single-Fault MD-Prep Matrix (`26` Astex x `10` faults):** `190/190` named stops on completed controls (vs `5/10` fault classes silently passing on unguarded tutorials / StreaMD).
- **Load-Time Config Contracts & Throughput (`EV-BENCH-248`, `EV-BENCH-285`):** `14/14` primary + `4/4` supplemental YAML/CSV faults refused in `0.46–0.63 s` (`3/3` controls passed); flat `0.27–0.29 s/pose` streaming PLIP throughput across `36x` pose-count range (`115 s` for 401 top-1 thrombin poses vs `16,385 s` Vina docking); `490,243`-pose Glide `.maegz` scan with `0` parser failures; `6/6` algebraic/determinism ranking invariants (`0.37–0.78 s`/re-rank).
- **DEKOIS 2.0 Export Audit (`21` targets, `8,420` poses):** Meeko macrocycle fix recovered `332/333` failures; `105/105` export bundles verified `23,284,872/23,284,872` exact matrix cells (`0` mismatches).
- **UOX (`4N3M` + 8-azaxanthine) `4 x 100 ns` Audit:** Illustrates imposed fixed-protonation structural auditability; raw solvated `.xtc` archived (`doi:10.5281/zenodo.24614485`).
- **Cross-Model AI Agent Crossover (`36` blocks, `6` traps; Claude Sonnet 5.5 + Gemini 4 Carbon):** Generic prompt + `dock2md` CLI matched oracle explicit-rules prompt (`72/72` trap refusals, `8/8` provenance, zero retained ad-hoc validator scripts).

### 13.2 Post-`v0.5.0` Verified Deltas (`DD-509`, `DD-510`, `DD-511`)
- **`v0.5.1` 3-OS Portability (`DD-509`, `EV-BENCH-319`, PR `#1`, commit `785eb0c4`):**
  - **Linux (`ubuntu-24.04`, run `46303630609`):** `7,860 passed, 68 skipped, 0 failed`.
  - **macOS Apple Silicon (`macos-15`, `arm64`, run `46303630646`):** fast suite `7,863 passed, 65 skipped, 0 failed`; real Vina/Smina/`spawn` docking `14 passed`; real ACPYPE/GROMACS-prep/OpenMM `8.5.2` `19 passed`; end-to-end CPU GROMACS `2026.3` apo + GAFF2 complex MD `exit 0`.
  - **Native Windows (`windows-latest`, `win-64`, run `46303630723`):** `environment-windows.yml`, PowerShell + `cmd.exe` `doctor --profile docking` green; fast suite `7,815 passed, 111 skipped, 0 failed`; real Vina/Smina/`spawn` docking `14 passed`; real OpenMM `8.5.2` apo MD + resume `3 passed`.
- **OpenMM Stable Promotion (`DD-510`, `EV-BENCH-320`, PRs `#7`/`#8`/`#10`):** `25/25` Colab T4 CUDA runs `rc = 0` across `VAL-002`/`004`/`006` GAFF2, `VAL-007` CHARMM36 4-arm causal fix (restoring `P:GLN102` occupancy to `0.9800` vs GROMACS v1 `0.9802`, `p = 0.7609`), `VAL-002` OpenFF (`0.9 nm`), `VAL-001` apo, and CUDA SIGTERM resume.
- **Refined Protocol v2 Stable Opt-In Promotion (`DD-511`, `EV-BENCH-321`, PRs `#9`/`#10`):** `12/12` refined Colab T4 runs across `VAL-003`, `VAL-004`, `VAL-006`, `VAL-013` achieved `0/12` false-positive `w3` RMSD gate flags (vs `11/16` pre-refinement), `12/12` verified `100 -> 300 K` thermalize annealing, and DD-348 shift `primary_supports 0/4 -> 2/4`, `primary_worse 1/4 -> 0/4`, `mechanistic_clearly_improves 0/4 -> 2/4`. Frozen Protocol v1 remains the shipped default.

### 13.3 Explicit Scope Boundaries & Non-Goals
- **No automatic protonation/tautomer prediction:** Preserves user-supplied `-l` microstate verbatim (under post hoc pH 7.4 `V2b`, neutral CCD references invert against OB pH 7.4 on charged stratum S4: `3/20` vs `15/20`).
- **No claims of superior VS enrichment or QSAR uplift:** Across 20 evaluable DEKOIS 2.0 targets, Vina+PLIP `+0.065` median delta-BEDROC (`p = 0.027` vs Bonferroni `alpha = 0.025`), GNINA `-0.004` (`p = 0.52`), Curated-Site `+0.006` (`p = 0.18`), and post hoc ECFP4 outperformed Vina+PLIP; Murcko-scaffold CV `LI - L` was null (`p > 0.48`).
- **Out of scope:** Membrane protein bilayers, nucleic-acid receptors, covalent inhibitors, metal-site parameterization (refused/acknowledged only), axial/planar chirality, symmetric phosphates/phosphonates/sulfonates, labile nitrogens, and free-energy methods (FEP/TI/MM-GBSA/MM-PBSA).
- **Remaining experimental opt-ins:** `export-dataset --pharmacophore`, single-VM Slurm/SSH remote dispatch (`L52`), and `v0.5.1` macOS/Windows native CLI.

---

## 14. Citation & Permanent Archives

- **Author:** Md Misbah Uddin Shakib (ORCID: `0009-0007-6921-2211`, `https://orcid.org/0009-0007-6921-2211`), Department of Biochemistry and Molecular Biology, Mawlana Bhashani Science and Technology University
- **Primary Preprint (`2026-12-01`, Research Square):** `https://doi.org/10.21203/rs.3.rs-11917977/v1`
- **Zenodo Software Concept DOI (all versions):** `https://doi.org/10.5281/zenodo.24650807`
- **Zenodo Frozen `v0.5.0` Manuscript Code Archive:** `https://doi.org/10.5281/zenodo.24650808`
- **Zenodo Benchmarks & Tables Archive:** `https://doi.org/10.5281/zenodo.24582762`
- **Zenodo UOX `4 x 100 ns` MD Trajectories:** `https://doi.org/10.5281/zenodo.24614485`

```bibtex
@article{shakib_dock2md_2026,
  author       = {Shakib, Md Misbah Uddin},
  title        = {Dock2MD: a declarative workflow enforcing chemical contracts across molecular docking, interaction triage, molecular dynamics, and dataset export},
  journal      = {Research Square},
  year         = {2026},
  month        = dec,
  note         = {Preprint},
  doi          = {10.21203/rs.3.rs-11917977/v1},
  url          = {https://doi.org/10.21203/rs.3.rs-11917977/v1}
}
```
