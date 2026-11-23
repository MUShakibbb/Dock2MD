Dock2MD project

1. Place receptor files in receptor/
2. Place ligand files in ligands/
3. Edit workflow.yaml
4. Execute:

   dock2md run --config workflow.yaml

See docs/USAGE.md (section 8a) for the full workflow YAML reference.

Molecular dynamics is configured separately, as one self-contained file:

   dock2md md init                    # md_standard.yaml, the standard MD workflow
   dock2md md init --template apo     # md_apo.yaml, protein-only (no ligand)
   dock2md md init --template charmm  # md_charmm.yaml, the CHARMM36/CGenFF route
   dock2md md run <that file>

These three are the only accepted --template values; see docs/USAGE.md 8b0.
