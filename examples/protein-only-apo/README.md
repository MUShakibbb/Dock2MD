# Example: protein-only (apo) simulation -- T4 lysozyme L99A/M102Q (PDB 3HTB)

A complete, real, runnable Dock2MD apo (no-ligand) MD workflow example
(DD-070).

## What apo mode is

`dock2md md run` normally simulates a receptor + docked ligand
together ("complex" mode, `examples/protein-ligand-basic/`). Setting
`system.mode: apo` in the YAML runs the exact same real pipeline --
box, solvation, neutralization, a validated execution plan, real
GROMACS em/nvt/npt/production, trajectory analysis -- with no ligand at
all: no ligand section in the config, no parameterization stage, no
ligand-dependent analysis. This is for questions the ligand-free
receptor itself answers: intrinsic stability, flexibility, and
conformational behavior of the protein on its own.

## Capabilities: apo vs. complex

Apo mode is not a "reduced mode" with arbitrary features turned off --
it runs every capability that is scientifically defined without a
ligand, and refuses (with a clear, structured error, at config-load
time -- before any real GROMACS run) the two that require one:

| Capability                | Requires a ligand? | Available in apo mode |
|----------------------------|:---:|:---:|
| RMSD                       | No  | Yes |
| RMSF                       | No  | Yes |
| Radius of gyration         | No  | Yes (defaults to the whole protein, not a ligand) |
| SASA (ligand-vs-complex)   | Yes | No  |
| Interaction persistence (PLIP) | Yes | No |

## Force field: apo mode is not AMBER-only

`force_field.family` (`GAFF2` or `CGenFF`) is orthogonal to whether a
ligand is present -- apo mode supports both receptor force-field
families identically to complex mode:

```yaml
force_field:
  family: GAFF2      # amber14sb, GROMACS-bundled -- what this example runs
```
```yaml
force_field:
  family: CGenFF      # the local CHARMM36 port, plus ff_dir:
  ff_dir: /path/to/charmm36-*.ff
```

Only the *bundled, runnable* example here uses GAFF2. CGenFF's own
force-field-port files aren't freely redistributable (the same real
constraint documented in `examples/protein-ligand-basic/charmm/`), so
there is no bundled CGenFF apo example -- but the code path, schema,
and receptor force-field selection all work identically for CGenFF in
apo mode; only a second bundled example is intentionally not shipped.

## Why this receptor

This example reuses the exact same, already-verified `receptor.pdb`
(T4 lysozyme L99A/M102Q, RCSB PDB entry 3HTB, public domain -- see
`examples/protein-ligand-basic/README.md` for the full provenance and
license verification) rather than a second dataset -- there's no
scientific or licensing reason to verify a different receptor just to
demonstrate that no ligand is needed.

Since 2026-09-30 (DD-284) this file, like the ligand-basic one, carries
one added C-terminal `OXT` atom that the deposited 3HTB coordinates lack;
see "C-terminal OXT" in `../protein-ligand-basic/README.md` for the
PDBFixer command and the reasoning. Any result recorded before that date
was measured on the receptor without it. The two `receptor.pdb` files are
kept byte-identical.

## Run it

```bash
dock2md md run project.yaml
```

(from this directory. GROMACS picks its own `mdrun` thread count by
default -- add `--nt N` if you want a specific one; Dock2MD never
guesses this for you.)

**Approximate runtime**: close to the complex example's own ~24
minutes (same protocol lengths, same receptor) minus the ligand
parameterization/merge stages, which the complex example already
measured at under 10s combined -- essentially all real time is still
the GROMACS MD stages themselves.

## What you'll get

```
run_output/
    prep/            # receptor box, solvated, neutralized system (no ligand merge)
    sim/             # em/nvt/npt/production .mdp/.tpr/.log/.gro/.cpt/.xtc
    md.ledger.csv    # per-stage completion record (--resume source of truth)
    analysis/
        rmsd.csv, rmsf.csv, radius_of_gyration.csv
        report.md    # human-readable summary (no ligand/SASA/interaction sections)
    run_manifest.json
```

## Try `--resume`

Same real, ledger-driven resume as the complex example: interrupt a
real run partway and re-run the exact same command with `--resume`
added -- already-completed stages are skipped, never re-run from
scratch.
