# Installing Dock2MD

## A. Verified platforms

Dock2MD is verified across three operating systems (`DD-509`, `DD-513`,
`EV-BENCH-319`, `EV-BENCH-322`):

- **Linux (`Ubuntu 24.04 LTS`, native and WSL2) — primary full-stack
  platform.** All benchmark campaigns, validation studies, CUDA GPU runs,
  and release regression tests run here via `environment.yml`.
- **macOS (Apple Silicon `arm64`, verified on macOS 15.8.2) —
  experimental full-stack support.** Verified with `environment.yml`
  (including PyMOL docking overlay figures), separate conda-forge
  `vina=1.2.5`, `smina=2020.12.10`, and `gromacs=2026.3`
  (`ARM_NEON_ASIMD`), covering the full fast test suite, multi-worker
  `spawn` docking, chemistry-preserving reconstruction, PLIP interaction
  analysis, ACPYPE/GAFF2 parameterization, and CPU MD with both GROMACS
  and OpenMM (`8.5.2`). **Limits:** no NVIDIA/CUDA GPU (GROMACS
  conda-forge builds run on CPU; OpenMM `--device auto` probes `OpenCL`
  before `CPU`, so pass `--device cpu` to force CPU explicitly), no
  `gnina` binary, and Intel Macs (`osx-64`), AutoDock4, and rDock are
  unverified.
- **Native Windows (`win-64`, PowerShell 5.1+ and `cmd.exe`, verified on
  physical Windows 11 Pro and `windows-latest`) — verified native Windows
  CLI support (scoped to the `win-64` boundary; `DD-509`, `DD-513`,
  `EV-BENCH-319`, `EV-BENCH-322`).** Verified as a standard non-admin
  user with `environment-windows.yml`, separate conda-forge
  `smina=2020.12.10`, and the official AutoDock Vina 1.2.5 Windows
  executable (`vina.exe`), covering the full fast test suite,
  multi-worker `spawn` docking and interrupt/resume, chemistry-preserving
  reconstruction, PLIP 3.0.0 + Open Babel 3.1.1 interaction analysis,
  ranking, filtering, ChEMBL, ADMET-AI, PyMOL figures, dataset export,
  MDAnalysis trajectory analysis, and OpenMM 8.5.2 apo MD on CPU and
  OpenCL (`--device auto`). **Boundary:** upstream AmberTools has no
  `win-64` conda-forge build, so `ambertools`, `acpype`, and
  `openmmforcefields` (as well as `gmx`, `gnina`, `autodock4`, and
  `rdock`) are omitted from `environment-windows.yml`. For GAFF2/ACPYPE
  parameterization, OpenFF AM1-BCC ligand parameterization, GROMACS MD,
  OpenMM complex-mode preparation, or CUDA GPU MD on Windows, use **WSL2
  (Ubuntu 24.04)** with `environment.yml`.

Other Linux distributions may work since the scientific stack resolves
through conda-forge, but Ubuntu 24.04 is the verified baseline.

## B. Prerequisites

- Git (only for the clone in section C; not needed if you start from the
  source package)
- Conda or Miniconda. If you have neither, install Miniforge or Miniconda
  (download the installer for your platform). Two things to expect: the
  installer asks you to accept Anaconda's licence terms, and recent
  conda versions may refuse `conda env create` until you accept the
  terms of service of Anaconda's own channels (`CondaToSNonInteractiveError`;
  conda prints the exact `conda tos accept ...` commands to run). Both are
  conda's own steps, not Dock2MD's: `environment.yml` uses conda-forge only.
  After installing, run `conda init bash` (or your shell) once and open a
  new terminal, otherwise `conda activate` is not found.
- Internet access, to create the conda environment (package downloads)
- Internet access **only at runtime**, and only if you use PubChem
  reference-ligand retrieval (`--fetch-pubchem` / `--identifier-source
  pubchem`). Everything else runs fully offline.

## C. Clone the repository

```bash
git clone https://github.com/MUShakibbb/Dock2MD.git
cd Dock2MD
```

If you received the source package instead (`dock2md-0.5.1.tar.gz`), unpack
it and work from the folder it creates; the rest of this guide is the same:

```bash
tar xzf dock2md-0.5.1.tar.gz
cd dock2md-0.5.1
```

## D. Create the environment

```bash
conda env create -f environment.yml
conda activate dock2md
```

`environment.yml` pins the exact, empirically-verified scientific stack
this codebase has been tested against:

- Python 3.12
- RDKit 2025.09.5
- PLIP 3.0.0
- Open Babel (conda package) 3.1.1

### D.1 Programs Dock2MD runs but does not install

`environment.yml` provides the Python libraries and the parameterization
programs (ACPYPE and AmberTools), but not a docking engine or GROMACS.
Dock2MD runs these external programs but never installs them; each must be
on `PATH` (`dock2md doctor` shows which are missing and what to do):

- **A docking engine**, for `dock` / `run`: AutoDock Vina is the default.
  `conda install -c conda-forge vina` provides a `vina` command (this was
  the route used in the fresh-install test of 2026-11-12; its output
  reports the version string `AutoDock Vina 36dd023-mod`). smina, GNINA,
  AutoDock4 and rDock are alternatives; `dock2md doctor` prints their
  install hints. A docking-only user needs one engine and none of the
  MD tools below.
- **GROMACS**, for `dock2md md run` only. `conda install -c conda-forge
  gromacs` gave GROMACS 2026.3 (the version used in that same test; the
  shipped MD example ran to completion with it), or build GROMACS from
  <https://manual.gromacs.org/current/install-guide/index.html>. Check with
  `gmx --version`. It is not needed for docking or interaction analysis.

Putting an engine into a *separate* conda environment is fine as long as
its `bin/` directory is on `PATH` when you run Dock2MD (append it, do not
put it before the Dock2MD environment's own).

### D.2 macOS (Apple Silicon `arm64`, experimental)

Install [Miniforge](https://github.com/conda-forge/miniforge) for
`MacOSX-arm64`, then create the full environment and separate engine
environments:

```bash
conda env create -f environment.yml
conda activate dock2md
pip install -e . --no-deps

# Separate engine environments (append their bin/ dirs to PATH, never prepend):
conda create -y -n dock2md-docking -c conda-forge --override-channels vina=1.2.5 smina=2020.12.10
conda create -y -n dock2md-gromacs -c conda-forge --override-channels gromacs=2026.3
export PATH="$PATH:$CONDA_PREFIX/../dock2md-docking/bin:$CONDA_PREFIX/../dock2md-gromacs/bin"

dock2md doctor --profile docking
dock2md doctor --profile md-gromacs
dock2md doctor --profile md-openmm
```

Because macOS has no NVIDIA GPU, pass `--device cpu` to run GROMACS and
OpenMM explicitly on CPU (OpenMM `--device auto` probes `OpenCL` before
falling back to `CPU`; conda-forge GROMACS runs on CPU).

### D.3 Native Windows CLI (PowerShell 5.1+ / Command Prompt, verified within `win-64` scope)

Install [Miniforge](https://github.com/conda-forge/miniforge) for
`Windows-x86_64`, clone the repo (with LF line endings preserved via
`.gitattributes`), and create `environment-windows.yml`. If Windows
PowerShell blocks the conda profile hook on first launch
(`ExecutionPolicy`), enable local profile scripts once with
`Set-ExecutionPolicy -Scope CurrentUser RemoteSigned`, or run from
**Miniforge Prompt** (`cmd.exe`) / `conda run -n dock2md ...`:

```powershell
conda env create -f environment-windows.yml
conda activate dock2md
pip install -e . --no-deps

# Smina (must stay in a separate env: libboost 1.82 vs RDKit's 1.86):
conda create -y -n dock2md-smina -c conda-forge --override-channels smina

# AutoDock Vina (official Windows release executable):
New-Item -ItemType Directory -Force -Path C:\dock2md-tools | Out-Null
Invoke-WebRequest -Uri "https://github.com/forlilab/AutoDock-Vina/releases/download/v1.2.5/vina_1.2.5_win.exe" `
  -OutFile C:\dock2md-tools\vina.exe

# Append engine directories to PATH (PowerShell):
$sminaRoot = Join-Path (Split-Path $env:CONDA_PREFIX -Parent) "dock2md-smina"
$env:PATH = "$env:PATH;$sminaRoot\Library\bin;$sminaRoot\Scripts;$sminaRoot;C:\dock2md-tools"

dock2md doctor --profile docking
```

In `cmd.exe`, append the same directories with `set "PATH=%PATH%;..."`
(using quotes so no trailing space is added to `PATH`). Native Windows
supports docking, chemistry-preserving reconstruction, PLIP interaction
analysis, ranking, filtering, ChEMBL, ADMET-AI, PyMOL figures, dataset
export, MDAnalysis trajectory analysis, and OpenMM apo MD on CPU and
OpenCL (`--device auto`, falling back cleanly to CPU when no GPU OpenCL
device is available; pass `--device cpu` to force CPU explicitly). For
ACPYPE/GAFF2 parameterization, OpenFF AM1-BCC ligand parameterization,
GROMACS MD, OpenMM complex-mode preparation, or CUDA GPU MD, run inside
**WSL2 (Ubuntu 24.04)** with `environment.yml`.

## E. Install Dock2MD

```bash
pip install -e . --no-deps
```

`--no-deps` is intentional, not an oversight: `environment.yml`
already contains every package Dock2MD needs, so `--no-deps` installs
Dock2MD itself only and leaves the conda-resolved scientific stack
exactly as `environment.yml` created it.

### E.1 Smaller profile environments and the pip extras

If you only need part of Dock2MD, create one of the profile
environments instead of `environment.yml`, then install Dock2MD with
the matching pip extra:

```bash
conda env create -f environment-docking.yml    # or -md-gromacs / -md-openmm
conda activate dock2md-docking
pip install -e ".[docking]"                     # or [md-gromacs] / [md-openmm]
```

**PLIP and Open Babel come from conda only (DD-245).** Every
`environment*.yml` pins `plip=3.0.0` and `openbabel=3.1.1`. The pip
extras (`docking`, `md-gromacs`, `md-openmm`, `validation`, `admet`)
deliberately contain pure-pip packages only, so installing them on top
of a conda environment never replaces PLIP or Open Babel. They used to
list `plip==3.0.0`, which broke conda environments in two ways. First,
PLIP's pip metadata requires `openbabel`, and conda-forge's Open Babel
is invisible to pip, so pip installed PyPI's Open Babel wheel over the
conda one, replacing both the Python bindings and the `obabel` binary
with an untested version. Second, PyPI has no wheel for PLIP 3.0.0, and
building its sdist compiles Open Babel from source, which fails.

For the same reason, never run `pip install plip` or `pip install
openbabel` inside a conda environment. `dock2md doctor` reports an
Open Babel that pip has installed over a conda one.

**Without conda:** the extras do not install PLIP. Install PLIP 3.0.0
and Open Babel 3.1.1 yourself before using any PLIP-backed feature
(interaction analysis, reference-interaction ranking, MD trajectory
interactions, receptor-embedded autobox ligand auto-detection -- whose
water/metal-ion/BioLiP exclusion lists come from PLIP's own curated
data, DD-054D). The one exception: naming that ligand fully-qualified
(`CHAIN:RESNAME:RESNUM`) matches the receptor's own HETATM records
directly, bypassing the heuristic, and needs no PLIP. In that
PLIP-free form the audit explicitly notes that PLIP-derived
metal-ion/BioLiP/unsupported-species exclusions were not assessed;
structural safety checks still apply. conda-forge is the only route
this project has verified. `dock2md doctor` shows what is still
missing.

**OpenMM on a GPU: match the CUDA toolkit to the driver (DD-304).**
`environment-md-openmm.yml` does not constrain `cuda-version`, so on a GPU host
conda can pick a CUDA toolkit newer than your driver supports. OpenMM then lists
the CUDA platform but cannot create a context
(`CUDA_ERROR_UNSUPPORTED_PTX_VERSION`), and `--device gpu` is refused. `dock2md
doctor` now creates a real context and shows `[BROKEN] openmm: GPU platform` with
the fix: look at the CUDA version in `nvidia-smi`, then run `conda install
cuda-version=<that version or lower>` in the environment (`cuda-version=12.9`
worked for a CUDA 13.0 driver). `--device cpu` works regardless.

## F. Optional: ADMET prediction extra (DD-056/DD-056A through DD-056E)

`admet_prediction` (11 endpoints — BBB, HIA, hERG, P-gp inhibition, all
five CYP450 isoform inhibitions, Ames, DILI; see docs/USAGE.md for the
full list) is an OPTIONAL capability, not installed by section E above.
It depends on
the third-party `admet-ai` package (MIT code, CC-BY-4.0 weights,
bundled inside its own ~14 MB PyPI package — no separate model
download, fully offline after install). Requires Python 3.11+
(`admet-ai`'s own floor) — already satisfied by this project's own
`>=3.12` requirement, so this extra never reduces Dock2MD's supported
Python versions.

**If you did NOT use `--no-deps` above** (i.e. you are not on this
project's verified conda-forge path), the plain extras command works:

```bash
pip install "dock2md[admet]"
```

**If you DID use `--no-deps` above** (the verified path in section E),
install `admet-ai` as a fully standalone package instead, which never
re-resolves Dock2MD's own dependencies. `admet-ai` requires
`rdkit>=2025.9.5`, and pip would upgrade `rdkit` from PyPI if your
conda-forge `rdkit` predates that version. (Before DD-245 this route
also made pip replace conda's Open Babel. That no longer happens,
because no extra declares PLIP any more.) Keep `chemprop` below 2.3:
chemprop 2.3 pulls `cuik_molmaker`, which only loads with the PyPI rdkit
wheel, so `admet-ai` fails to import on conda-forge rdkit (DD-258):

```bash
pip install "admet-ai>=2.0.1,<2.1" "chemprop>=2.2.2,<2.3"
```

Verify:

```bash
python -c "from admet_ai import ADMETModel; print('ADMET-AI OK')"
```

With `admet_prediction.enabled: true` in a workflow YAML and this extra
NOT installed, `dock2md run --config ...` fails immediately with a
clear error naming the install command above -- never a raw traceback,
and never silently treated as disabled.

## G. Verify the installation

```bash
python --version
python -c "import rdkit; print(rdkit.__version__)"
python -c "from plip.structure.preparation import PDBComplex; print('PLIP OK')"
conda list openbabel
obabel -V
python -c "import MDAnalysis; print(MDAnalysis.__version__)"
python -c "import dock2md; print(dock2md.__version__)"
dock2md doctor                      # or: --profile docking | md-gromacs | md-openmm
dock2md --help
python -m dock2md --help
gmx --version
```

`gmx --version` is only needed for the MD workflow (`dock2md md run`,
DD-069) -- GROMACS itself is not a conda/pip dependency of this
project (same "orchestrate the authoritative external tool, don't
vendor it" policy as PLIP/ACPYPE/CGenFF's own external tooling); a
working `gmx` on `PATH` is a real prerequisite for `md run` only, not
for docking/interaction-analysis commands.

**CHARMM36/CGenFF path only:** `cgenff_charmm2gmx.py` (Lemkul-Lab) is
also never installed by this project -- it is real, third-party
software Dock2MD orchestrates but never vendors or redistributes,
exactly like GROMACS/ACPYPE above. Obtain it yourself (see
`docs/MD_CHARMM36_CGENFF_WORKFLOW.md` for the full workflow), then
either point `force_field.cgenff_charmm2gmx_script` at it explicitly
in your MD workflow YAML, or place it somewhere on `PATH` -- Dock2MD
resolves it (DD-073) through the exact same PATH-lookup/override
policy `gmx`/`acpype`/every docking engine binary already uses. No
special CGenFF-only configuration mechanism exists. This step is only
needed for the CHARMM36/CGenFF force-field path; the GAFF2/ACPYPE path
needs nothing beyond section D-E above.

**Known, harmless discrepancy:** `conda list openbabel` reports the
conda package version (`3.1.1`), while `obabel -V` may self-report a
slightly different string (observed: `3.1.0`). This is Open Babel's own
version-string reporting, not a Dock2MD bug -- the conda package is
what Dock2MD actually depends on and has been tested against.

## H. Development / test installation

The verified test-dependency install is a plain, standalone `pytest`
install -- **not** `pip install ".[test]"`, which would re-invoke pip's
dependency resolver for Dock2MD's own base dependencies too, the thing
`--no-deps` above exists to avoid:

```bash
pip install pytest
```

Then run the full suite:

```bash
python -m pytest -m "not slow"
```

Use `-m "not slow"`: a bare `python -m pytest tests/` also runs the
`slow`-marked tests, which call real GROMACS and ACPYPE and take hours.
The fast tier is several thousand tests (the count grows with each
release, so none is quoted here; CI runs it on every pull request).
Expect 0 failures **in a git checkout**. Some tests read files that exist
only there (`validation/`, `benchmark/`, `experiments/`, `.github/`); in the
source package (`dock2md-<version>.tar.gz`) those test modules are not
collected, and the first lines of the pytest output say how many ("requires
a git checkout: N test modules not collected"). A handful of other
tests skip automatically depending on installed extras and real binaries
(e.g. the optional `admet` extra, section F — real ADMET-AI inference
smoke tests) — that is expected behavior, not a broken install.

## I. Updating the environment

Do not casually run, inside the verified Dock2MD environment:

```bash
pip install -U plip
pip install -U openbabel
```

PLIP 3.0.0 (conda-forge) is the only version this codebase has ever
been tested against. Newer PLIP versions are not known to be
incompatible -- they are simply **unverified**. If you need a newer
version, verify it in a separate disposable environment first.

**Open Babel 3.2.1 was measured and is not equivalent (2026-09-29,
DN-014 option (a), `EV-BENCH-232`).** This matters most on Python
3.13, including Colab, where conda-forge offers only 3.2.1. There,
`dock2md doctor` reports PLIP's backend as DIFFERS (DD-280). Against the
declared 3.1.1:
- MOL2 splitting, rDock conversions, and PLIP on crystal complexes gave
  identical results.
- Perceiving a ligand from a **coordinate-only PDB** (no CONECT records)
  gave different hydrogen placement or bond orders in 67 of 512 cases.
  A PDB that carries CONECT bond records was unaffected (0 of 115).
- PLIP contact occupancies over MD frames differed in 2 of 9 systems, by
  up to 0.13 (zinc-site histidine hydrogen bonds).

The per-input lists are in
`validation/data/reports/dn014_option_a_*.json`. The declared pin stays
at `openbabel=3.1.1`.

## J. Uninstallation

```bash
pip uninstall dock2md
```

and, if desired, remove the whole environment:

```bash
conda env remove -n dock2md
```

## K. Next steps

Installed and verified (section G)? Start here:

- `dock2md --help` (or `dock2md <command> --help`, e.g. `dock2md md run
  --help`) -- every command's own real, current flags and defaults,
  without leaving the terminal.
- `dock2md init` -- scaffold a new docking project (`workflow.yaml` +
  `receptor/`/`ligands/`/`output/`) in one command.
- `dock2md md init` -- copy a runnable MD workflow YAML template
  (`standard`/`apo`/`charmm`) into a directory; open it in any text
  editor (VS Code, Notepad++, vim, ...).
- [docs/USAGE.md](USAGE.md) -- the complete written reference: every
  CLI flag, every YAML key, every output file, worked examples for
  docking and MD alike. This is the one document to read for learning
  the product beyond the Quick Start in [README.md](../README.md).
