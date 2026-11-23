# Example: T4 lysozyme L99A/M102Q + JZ4 (PDB 3HTB)

A complete, real, runnable Dock2MD MD workflow example.

## What this is

- **Receptor**: T4 lysozyme L99A/M102Q, a well-known engineered
  double mutant that creates a buried, purely hydrophobic internal
  cavity (the L99A mutation removes a bulky side chain; M102Q was
  added to eliminate a second, unwanted cavity) — a real, deliberately
  simple, single-domain, 163-residue protein.
- **Ligand**: JZ4 (2-propylphenol, PDB ligand code `JZ4`), a small,
  simple molecule bound in that engineered cavity in the real
  crystal structure.
- **Source**: [RCSB PDB entry 3HTB](https://doi.org/10.2210/pdb3HTB/pdb)
  (Boyce, Mobley, Rocklin, Graves, Dill & Shoichet, deposited 2009).
  PDB coordinate data is public domain; `receptor.pdb` and
  `docked_complex.pdb` here are derived directly from the real,
  downloaded `3HTB.pdb` file (protein chain A only, one alternate
  location resolved to a single conformer, waters/phosphate/
  beta-mercaptoethanol crystallization additives removed — everything
  else byte-identical to the real deposited coordinates, **except** the
  one added C-terminal `OXT` atom described in "C-terminal OXT" below).
  `reference_ligand.sdf` is JZ4's real RCSB Chemical Component
  Dictionary "ideal" SDF (bond orders/formal charges — the reference
  chemistry `PreparationEngine` needs; see `docs/DESIGN_DECISIONS.md`
  DD-065 for why a separate reference is needed at all).
  It carries ideal coordinates centred near the origin, **not** the
  ligand's pose in 3HTB, so it is not a valid `--autobox-ligand` input
  for `receptor.pdb`; `dock` refuses that box (DD-256). For a pocket
  box, use `--autobox-receptor` on the deposited structure or the JZ4
  coordinates in `docked_complex.pdb`.

## C-terminal OXT (added 2026-09-30, DD-283)

3HTB's deposited coordinates end at `ASN A 163 ND2` with no `OXT`, so
`receptor.pdb` originally had no C-terminal oxygen. GROMACS `pdb2gmx`
adds terminal atoms itself, so the GROMACS path never noticed; the
OpenMM engine matches residues against templates and stopped in
preparation with `No template found for residue 162 (ASN) ... missing 1 C
atom` (Colab finding F-16).

The example data was repaired, not the package (DN-001: Dock2MD does not
silently "fix" user receptors). Exactly one atom was added to **both**
`receptor.pdb` and the protein half of `docked_complex.pdb`, with
identical text, and the `TER` serial moved from 1365 to 1366. No other
atom was moved or renamed; the ligand's serials (which start at 1376)
did not change.

The `OXT` position was computed by PDBFixer 1.12.0, not by hand:

```python
from pdbfixer import PDBFixer
fixer = PDBFixer(filename="receptor.pdb")
fixer.findMissingResidues()
fixer.missingResidues = {}      # add no residues
fixer.findMissingAtoms()        # reports only {('A','ASN','163'): ['OXT']}
fixer.addMissingAtoms()         # no hydrogens are added
# OXT ASN 163  ->  5.680  -8.538  -0.586 (Å)
```

Only that one coordinate was taken from PDBFixer's output; the line was
spliced into the existing files so every other line stays byte-identical.
The occupancy (0.50) is the residue's own, and the B-factor (24.32) is
that of the residue's backbone `C`, the atom `OXT` is bonded to.

Any result recorded before 2026-09-30 that names this example was
measured on the receptor without `OXT`.

## Why this system, not this project's own internal test data

This project's own development/testing has used a different,
untracked real receptor+ligand pair throughout DD-064–068 (see
`docs/DESIGN_DECISIONS.md`) — that data is the project owner's own
research material, was never intended for public redistribution, and
is explicitly excluded from this example. 3HTB/JZ4 was chosen instead
because it is:

- **Unambiguously public domain** (RCSB PDB structure data, confirmed
  directly against the real RCSB entry before use).
- **Small and fast** (163 residues, single chain, no unusual chemistry)
  — a real, complete MD run finishes in minutes, not hours.
- **Well known** — the same protein/ligand pairing Justin Lemkul's own,
  widely used GROMACS protein-ligand MD tutorial uses (Lemkul is also
  the author of `cgenff_charmm2gmx`, already a real dependency of this
  project's CGenFF path) — a system many MD practitioners already
  recognize, not an arbitrary or unfamiliar choice.
- **Scientifically real, not a toy** — the L99A/M102Q engineered
  hydrophobic cavity is itself a genuine, published free-energy-methods
  benchmark system (see the real citation embedded in `receptor.pdb`'s
  own header).

## Run it

```bash
dock2md md run amber/project.yaml
```

(from this directory. GROMACS picks its own `mdrun` thread count by
default -- add `--threads N` if you want a specific one; Dock2MD never
guesses this for you.)

**Approximate runtime**: roughly 17 to 24 minutes end-to-end, from two
recorded runs on one machine (8 threads, no GPU) —
parameterization + preparation together
under 10s; trajectory analysis ~4s; essentially all of the real time
is the GROMACS MD stages themselves (20ps NVT + 20ps NPT
equilibration + 50ps production, at this protocol's default lengths).
Your own real time will vary with CPU/thread count and whatever else
is running on your machine at the time — shorten
`protocol.nvt_length_ps`/`npt_length_ps`/`production_length_ns` in
`amber/project.yaml` for a faster (but less scientifically meaningful)
run.

## What you'll get

The repository does not include a finished run: the output is produced
on your machine (about 64 MB for this system, including the trajectory
and the analysis figures). A fresh run on 2026-11-01 (GROMACS 2026.3,
8 threads, no GPU) took about 20 minutes end to end, and its
`CITATION.txt` listed ACPYPE as the ligand parameterization tool.

```
amber/run_output/
    param/           # ACPYPE/GAFF2 ligand parameterization
    prep/            # merged, solvated, neutralized system
    sim/             # em/nvt/npt/production .mdp/.tpr/.log/.gro/.cpt/.xtc
    md.ledger.csv    # per-stage completion record (--resume source of truth)
    analysis/
        rmsd.csv, rmsf.csv, radius_of_gyration.csv, sasa.csv
        frame_interactions.csv, retention.csv
        report.md    # human-readable summary
    run_manifest.json
```

`analysis/report.md` summarizes real RMSD/RMSF/radius-of-gyration/SASA
statistics and PLIP interaction-persistence over the trajectory. One
real, worth-knowing detail this example's own real run surfaced: JZ4
sits fully buried in T4 lysozyme's engineered cavity, so its own SASA
is genuinely ~0 nm² throughout — not a bug, a real, physically
expected property of this specific system (the whole point of the
engineered cavity).

## Try `--resume`

Interrupt a real run partway (e.g. `Ctrl-C` during production) and
re-run the exact same command with `--resume` added — already-completed
stages (read from `run_output/md.ledger.csv`) are skipped, and the run
continues from the last real completed stage's own output, never from
scratch.

## CHARMM/CGenFF variant

See `../charmm/README.md` for the same example run with CHARMM36/CGenFF
instead of GAFF2/ACPYPE — it requires you to obtain your own CGenFF
output first (CGenFF's licensing means it can't be bundled here), with
a full walkthrough of exactly how.
