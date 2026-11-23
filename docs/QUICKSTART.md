# Quickstart

Five minutes of setup for your first docking run; the MD example after
it is real, complete GROMACS molecular dynamics, so expect it to take
real wall-clock time (~20-25 minutes at this repository's own default
example protocol — see `examples/protein-ligand-basic/README.md` for
the exact, measured figure). For everything not covered here, see
`docs/INSTALL.md` (full install) and `docs/USAGE.md` (every command,
every flag).

## 1. Install

```bash
git clone https://github.com/MUShakibbb/Dock2MD.git
cd Dock2MD          # or, from the source package: tar xzf dock2md-0.5.0.tar.gz && cd dock2md-0.5.0
conda env create -f environment.yml
conda activate dock2md
pip install -e . --no-deps
```

You need conda first (see `docs/INSTALL.md` section B, including the licence
prompts), and a docking engine on `PATH` to run section 2 (the default is
AutoDock Vina; `docs/INSTALL.md` section D.1). The MD example in section 3
also needs GROMACS (same section). A docking-only user needs no GROMACS.
Run `dock2md doctor` to see what is missing.

Full detail, troubleshooting, and the ADMET-prediction optional extra:
`docs/INSTALL.md`.

## 2. Your first docking run

```bash
dock2md init my_project
cd my_project
```

This creates:

```
my_project/
    workflow.yaml   # edit this: point receptor/ligands/output at your own files
    receptor/       # put your receptor PDB/PDBQT here (element-less GROMACS PDBs are OK)
    ligands/        # ligand library: SDF/MOL2/SMILES/CSV/PDB, a ready .pdbqt, or a FOLDER of them
    output/
    README.md
```

Edit `workflow.yaml`'s `receptor`/`ligands`/`output` paths (they are
relative to the folder you run the command from), and give the search box
under `docking:` in the form the template shows, for example:

```yaml
docking:
  box:
    center: [22.71, -25.26, -3.28]   # x, y, z in angstrom: the pocket centre
    size: [22, 22, 22]               # edge lengths in angstrom
```

A run with no box is refused with a message naming the box options.
Then:

```bash
dock2md run --config workflow.yaml
```

produces `output/interactions.csv` (every real protein-ligand
interaction PLIP found, one row per interaction, with the compound's
docking score repeated on each of its rows), `output/interactions.summary.csv`
(one row per compound, including a `status` column for compounds that
failed) and, if ranking is configured, `output/final_ranking.csv`. See `docs/USAGE.md` §8a for
every `run`/`workflow.yaml` option.

Two things to expect. The scores are in `output/interactions.summary.csv`
(for Vina, `vina_affinity` in kcal/mol, lower is better). And docking is not
seeded unless you ask (`docking.seed` in the YAML), so running the same command
twice can give scores that differ in the third decimal and, for some
compounds, a different pose with a slightly different number of interactions;
this is documented under "Reproducibility" in `docs/USAGE.md`. The columns
`chemistry_basis`, `ligand_span_a`, `torsdof`, `docking_reliability_flags`
and the rest are explained there too (search for "Docking reliability flags"
and "chemistry_basis").

## 3. Your first MD run

No receptor/ligand of your own needed yet — `examples/protein-ligand-basic/`
is a complete, real, already-verified example (T4 lysozyme L99A/M102Q,
PDB `3HTB`, with its own bound ligand JZ4/2-propylphenol; see that
directory's own `README.md` for exactly why this system was chosen).

```bash
dock2md md run examples/protein-ligand-basic/amber/project.yaml
```

`examples/` is in the repository and the source distribution but not in the
wheel, so a wheel install does not have this path: clone the repository (or
unpack the sdist) and run the command from there.

(GROMACS picks its own `mdrun` thread count by default. If you know a
specific thread count works best on your machine, add `--threads N`
explicitly -- Dock2MD never guesses one for you.)

This runs the full pipeline — ligand parameterization, system
preparation, energy minimization, NVT/NPT equilibration, production MD,
and trajectory analysis — printing real stage-by-stage progress as it
goes, and writes everything to
`examples/protein-ligand-basic/amber/run_output/`, including a
human-readable `analysis/report.md` summary. See
`examples/protein-ligand-basic/README.md` for expected runtime and the
full output layout, and `docs/USAGE.md` §8c for every `md run` option
(including `--resume`, for continuing an interrupted run).

Once you're ready to run MD on your own receptor/ligand: copy
`examples/protein-ligand-basic/amber/project.yaml`, point `receptor`/
`ligand.docked_complex`/`ligand.reference` at your own files (a docked
complex from step 2's `dock2md run` output works directly), and adjust
`protocol`/`analysis` as needed.

## Where to go next

- `docs/USAGE.md` — every command and flag, in depth.
- `docs/USAGE.md` §8d, `dock2md validate-docking` — before trusting a
  protocol against a real target, redock its crystallographic ligand
  and check the RMSD.
- `docs/DESIGN_DECISIONS.md` — why Dock2MD is built the way it is (each
  entry cites the real evidence behind it).
- `examples/protein-ligand-basic/charmm/README.md` — running the same
  MD example with CHARMM36/CGenFF instead of GAFF2/ACPYPE.
