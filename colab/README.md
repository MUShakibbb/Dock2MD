# Dock2MD on Google Colab

A single Colab notebook that takes a receptor and a ligand library (or one complex PDB, or a ChEMBL target) from
docking to a documented MD run in a browser, with no local install. Each stage is a form whose results fill in
the next: filter (2), dock (3), validate the docking setup by redocking a crystal ligand (3b), rescore poses from any docking program with GNINA (3c), build complexes (4), reconstruct one docked ligand for MD (4b),
interactions and ranking (5), MD (6), MD results (7), a model-ready dataset (8), download with a Reproducibility Card (9).

## Files

| File | What it is |
|---|---|
| `dock2md.ipynb` | The notebook users open. Generated; never edit the JSON. |
| `build_notebook.py` | The generator for the notebook. Edit this, then run it. |
| `environment-colab-docking-only.yml` | §4 tier `docking-analysis`: docking, PLIP and ranking, no GPU. |
| `environment-colab-full.yml` | §4 tier `md-gromacs`: the above plus CUDA GROMACS, ACPYPE/AmberTools and OpenFF. |
| `environment-colab-md-openmm.yml` | §4 tier `md-openmm`: the first tier plus OpenMM, openmmforcefields and OpenFF. |
| `dev/devtools.py` | Helpers for driving the notebook on a live runtime (not part of the notebook). |

## Regenerating

```
python colab/build_notebook.py     # writes colab/dock2md.ipynb
```

`NOTEBOOK_VERSION` in the builder is recorded in the Reproducibility Card. Bump it whenever the notebook changes. Styling (fonts, colours) goes through one shared helper near the top of the builder, so
a style change is one edit. Lists of engines, force fields and complex types are constants at the top of the builder;
a new engine usually means editing one constant and regenerating.

`RELEASE_REF` in the builder is the ref §3 clones. It is `main` while the notebook is being developed. In the commit
that is tagged, set it to the tag name (`v0.5.1`; the name can be written before the tag exists), so the notebook
installs what it was tested with. Never pin an older tag: `v0.4.0` predates the `md-openmm` fixes (F-33, F-34) and the
ranking and progress fixes (DD-416, DD-418).

## How the notebook is built to stay correct

- Widget state lives inside each stage's function, so running a later stage never changes an earlier form.
- Every form builds a workflow YAML, shows it on request, and runs the matching `dock2md` command. Nothing is
  re-implemented in the notebook: if the package refuses something, the notebook shows its message.
- Package defects are recorded in `FINDINGS.md` in the private Colab repository (`Dock2MD-colab`), not in this one, and fixed in the package, not worked around here. Comments that cite `colab/FINDINGS.md F-n` refer to that file.
- Output paths follow the package's layout: `docking/poses`, `docking/ligands` and `docking/docking_summary.csv`
  from `dock -o docking`, which Stages 4 and 5 read without a reference-ligand argument.

## Stage 3c · GNINA rescoring

Scores poses that another program made (AutoDock Vina, Smina, rDock, GOLD, Glide, AutoDock4, or anything else that writes
3D ligand coordinates) with GNINA's convolutional neural network, without docking again. It is meant for the split
workflow: dock on a laptop CPU, where Vina is fast, then upload the poses to a Colab GPU runtime, where the network scores
a whole library in minutes. It does not call the Dock2MD package; it runs the `gnina` program on the poses and writes
tables, so nothing in the other stages depends on it.

**What it needs**

- A receptor, and one or more pose files. Any format Open Babel can read works, SDF, MOL2, PDBQT, PDB and XYZ among them,
  also gzipped, and `.zip` or `.tar.gz` archives are opened. The cell asks Open Babel which formats it reads rather than
  keeping its own list; a file with an extension it does not know is recognised by its content. A file may hold one pose
  or many (a multi-model PDBQT is split into its poses). Output of the usual docking programs reads as it is: Vina and
  Smina PDBQT (multi-model), AutoDock4 `.dlg` logs, rDock and GNINA SDF, GOLD SDF or MOL2 (one pose per file is fine), and
  Glide pose-viewer `.maegz` or `.mae` files, where the receptor entry is dropped and the ligand poses are kept. The
  program's own score travels with each pose as an `in_` column (`in_vina_result`, `in_dlg_free_energy`,
  `in_Gold.PLP.Fitness`, `in_r_i_docking_score`). A file that holds no molecule, such as a manifest CSV in the
  same folder, is listed as skipped.
- Several receptors in one go: give a folder or archive of receptors. Each pose file is scored against the receptor whose
  file name its own name starts with (`3W2S_EGFR.pdb` for `3W2S_EGFR__run1.sdf`; the longest match wins). A pose file
  that matches no receptor is listed and not scored; the cell never guesses a receptor.
- A GPU runtime (Runtime, Change runtime type, T4 GPU). On a CPU runtime GNINA still runs, but its network is slow.
- GNINA itself. If it is missing, the cell installs it on first use and says so: the 1.3.3 CUDA build (about 2 GB) on a
  GPU runtime, the 1.1 CPU build otherwise. Ticking `INSTALL_GNINA` in §4b does the same ahead of time.

**Modes.** *Score only* keeps every pose exactly as given and reports GNINA's scores for it. *Minimize, then score*
relaxes each pose in the pocket first (the search box is the box around all the poses of that receptor plus 4 Å), and
*minimize with the CNN* does that with the network in the loop, which is slowest.

**Output** (default `outputs/gnina_rescoring/`): `gnina_rescored_poses.csv` (every pose with `CNNscore`, `CNNaffinity`,
`CNNaffinity_variance`, `CNN_VS`, `minimizedAffinity`, its rank within its file, and any numeric score the input already carried, as
`in_...` columns, e.g. `in_vina_result` from a Vina PDBQT or `in_vina_score` from an SDF field), `gnina_best_per_file.csv`, `gnina_rescored_poses.sdf` and
`gnina_run.log`. Poses are ranked by the score chosen on the form: CNN score and CNN affinity are higher-is-better,
minimized affinity is lower-is-better. If GNINA stops on one pose, the cell scores file by file and names the file
GNINA refused.

## Testing

The notebook is driven live through the Colab connection, stage by stage, on a fresh runtime, and its widget code is
also run headless in Jupyter against the package. The last full pass was on 2026-11-10 (Dock2MD main, a CPU runtime and
a T4): Stage 3b passed, then docking, complexes, interactions and ranking ran, then GROMACS (CPU and CUDA), OpenMM
(CUDA) and Stage 7. Measured speed for a protein with one small ligand: 1.7 ns/day on the 2-CPU runtime, 92.7 ns/day
with GROMACS on a T4 and about 75 ns/day with OpenMM. Those figures feed the run-time estimate in Stage 6.

Notebook 3.9 (2026-11-10) was run on a fresh CPU runtime (mirror commit `55252a79`, `docking-analysis`, Vina, PyMOL),
with each stage cell's code run in the kernel through its form. §4 said to go to §4b with no engine installed and
reported the installed engine after a second run; §6 printed the RDKit note. Stage 3b: a PDB ID typed into the new
field downloaded 1IEP; a malformed ID was refused without touching the field, and an ID with no PDB file left the field
as it was. Validation of 1IEP then needed `A:STI:201` as the ligand (the entry holds two imatinib copies, and the
package said so twice before accepting it); the top pose was 0.99 Å from the crystal pose, score −12.54. Stage 3 with
the placeholder box `0 0 0` was refused by the package ("encloses 0 receptor heavy atom(s) (minimum 5)"). Stage 6 showed
about 5.9 days for the default 10 ns and about 85 minutes for 0.1 ns. Not run on a Colab runtime: the GPU branch of that estimate (executed locally with stand-in widgets only), and three
wording edits made after the run (the message for an unknown ID, the Ligand resname hint, and the Stage 6 advice line,
now shown only for runs of a day or more), which were built and, for the advice line, run locally.

Stage 3c (2026-11-12, a fresh T4 runtime, GNINA 1.3.3 installed by the cell itself): a package of 2 receptors and 6 SDF pose
files (284 poses) was scored in one GNINA run per receptor, every pose paired with the right receptor. A mixed folder (PDBQT,
gzipped MOL2, an SDF with an unknown extension, a zip, a CSV, a text file) scored the same pose identically from every format
in score-only and in minimize mode, and listed the CSV and the text file as skipped. A pose file whose name matched no
receptor was listed and not scored. A real Glide pose-viewer file (`tests/fixtures/glide/pc1_chunk_subset_pv.maegz`, 10 poses) scored against its 6WHA receptor and kept
Glide's own scores as `in_r_i_glide_*` columns; with the whole extracted package given as Poses, the two receptor PDB files were
skipped as macromolecules instead of being scored as poses. On a runtime without a GPU the cell installed the GNINA 1.1 CPU build
and warned that the network is slow there. AutoDock4 `.dlg`, Vina PDBQT and GOLD-style MOL2 were read and checked locally, not
scored on Colab. Not run: the CNN-refinement mode, a real GOLD output file, and a library of more than a few hundred poses. The GNINA 1.3.3 GPU binary needs CUDA 12
libraries that a CUDA 13 runtime does not have on its library path; `install_gnina()` registers the ones in pip's `nvidia`
packages (and installs them if absent), which also covers GNINA when §4b installs it.

Not covered by that pass: Stages 2, 8 and 9, the CHARMM36 routes, and a public repository (while the repository is
private, §3 needs the Colab secret `GITHUB_TOKEN`). Colab renders the `#@param` fields and markdown itself, so layout
is only checked by looking at it. Per-version test history is in the git log of this file.

## Access

The notebook clones the Dock2MD repository in §3. While the repository is private, §3 uses a read-only token from a
Colab Secret; once it is public, no token is needed.
