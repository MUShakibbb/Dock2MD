# CHARMM/CGenFF variant of this example

The `amber/` variant next to this directory is fully self-contained and
runnable as-is (GAFF2, via ACPYPE, needs no external account or
license). This CHARMM/CGenFF variant is **not** — CGenFF's own
parameter/topology output for a novel ligand (`.str`/`.mol2`) is not
freely redistributable: obtaining it requires an academic (or
licensed commercial) `app.cgenff.com` account and a manual, per-ligand
web submission (see `docs/DESIGN_DECISIONS.md` DD-064C for the full,
empirically-verified licensing picture). Dock2MD never submits to
ParamChem/CGenFF's web service on your behalf, and this repository
does not bundle anyone's CGenFF output as a "free" example.

This does **not** reduce what Dock2MD can do with CGenFF/CHARMM36 --
`dock2md md run` automates the entire rest of the workflow (system
preparation, solvation, energy minimization, equilibration, production
MD, and analysis) exactly the same way for CGenFF as it does for GAFF2
once you supply the two files CGenFF itself requires. Dock2MD is
validating and automating the standard CGenFF workflow here, not
attempting to replace or bypass CGenFF.

## Steps

1. **Obtain a CGenFF account.** Register (free for academic/
   not-for-profit use) at <https://app.cgenff.com>.

2. **Submit JZ4's `.mol2`.** The same ligand this example's `amber/`
   variant uses -- 2-propylphenol, PDB ligand code `JZ4`, from PDB
   entry `3HTB`. You can generate a `.mol2` for it directly from
   `../reference_ligand.sdf` (e.g. `obabel reference_ligand.sdf -O
   jz4.mol2`), or from RCSB's own Chemical Component Dictionary entry
   for `JZ4`. Submit that `.mol2` to the CGenFF web app.

3. **Download the real output.** CGenFF returns a `.str` file (the
   per-ligand parameters/topology) alongside your submitted `.mol2`
   (with any charge/geometry adjustments CGenFF itself made).

4. **Obtain the CHARMM36 GROMACS force-field port and the
   `cgenff_charmm2gmx` conversion script** -- both real, separately
   maintained, freely available tools (not part of Dock2MD): the
   `charmm36-*-cgenff-*.ff` GROMACS force-field directory (built via
   `charmm2gmx`, Wacha & Lemkul, *J. Chem. Inf. Model.* 2023) and
   `cgenff_charmm2gmx.py` (Lemkul-Lab, actively maintained on GitHub).
   See `docs/DESIGN_DECISIONS.md` DD-064C for exactly how this project
   verified and used both.

5. **Fill in `project.yaml.template`** in this directory (copy it to
   `project.yaml` first) with the real paths to your own `.str`/
   `.mol2` files, the force-field directory, and the conversion
   script -- everything else (receptor, docked pose, protocol,
   analysis) is identical to the `amber/` variant.

6. **Run it** exactly like the GAFF2 example:
   ```
   dock2md md run examples/protein-ligand-basic/charmm/project.yaml
   ```
   (GROMACS picks its own `mdrun` thread count by default -- add
   `--nt N` if you want a specific one.)

   From this point on, Dock2MD's own real pipeline (system preparation
   through production MD and analysis) runs identically to the GAFF2
   path -- the only difference is the force-field family and the two
   externally-obtained input files.
