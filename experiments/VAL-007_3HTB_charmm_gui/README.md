# VAL-007 — 3HTB + JZ4 via a fresh CHARMM-GUI export, provenance/workflow role

Real acquisition + real end-to-end MD attempt for
`docs/VALIDATION_CORPUS.md`'s VAL-007 role. See that document's
VAL-007 §4 record for the full writeup; this README only orients the
files.

## Files

- `md_charmm_gui.yaml` — real MD config, `engine: gromacs`,
  `force_field.family: CHARMM`, pointing at the real, unmodified
  CHARMM-GUI job in `../../3HTB_charmm-gui/charmm-gui-8539542692/`
  (untracked — real external CHARMM-GUI output, same status as the
  repo's other CHARMM-GUI fixture, `charmm-gui/charmm-gui-8471736604/`)
  and the real local `charmm36-feb2026_cgenff-5.0.ff` force field
  directory. Requires `cgenff_charmm2gmx.py` on `PATH` (third-party,
  never bundled — see `docs/INSTALL.md`).
- `run_output/` — symlink to
  `<data-root>/experiments/VAL-007_3HTB_charmm_gui/run_output`
  (not committed; the real run did not get far enough to produce a
  meaningful trajectory — see Status below).

## Status

Acquisition succeeded: a genuinely fresh CHARMM-GUI "PDB Reader &
Manipulator" + "Ligand Reader & Modeler" job for 3HTB+JZ4 (the same
public system backing VAL-002). Attempting to run it end-to-end found
two real, previously-undiscovered bugs in Dock2MD's DD-099
CHARMM-GUI+GROMACS normalization path — the first time that path has
been driven through a real `mdrun`, not just config/path-resolution
tests:

1. **DD-117 (fixed, `be3e207`):** the ligand directory/file naming was
   hardcoded as `lig/lig.rtf`/`lig/lig.prm`; a real, current CHARMM-GUI
   job actually names both after the ligand's real residue name
   (`jz4/jz4.rtf`). Fixed in `src/dock2md/charmm_gui_project.py`.
2. **DD-119 → DD-123 (fixed):** once DD-117 was fixed, `gmx pdb2gmx`
   failed on the very first residue with `"atom C1 not found in
   buiding block 1MET while combining tdb and rtp"`. DD-119's original
   hypothesis (CHARMM-GUI's own already-applied N-terminal patch
   conflicting with `pdb2gmx`) turned out to be WRONG — direct
   reproduction found the real cause is a force-field-port naming
   collision: `charmm36-feb2026_cgenff-5.0.ff`'s `ethers.n.tdb` defines
   an unrelated small-molecule ether-cap patch literally named `MET1`,
   which `pdb2gmx`'s automatic terminus selection silently prefers over
   the correct, standard `NH3+` for any protein starting with Met.
   Fixed in `src/dock2md/preparation_engine.py`: never trust automatic
   selection for CHARMM/CGenFF-port force fields — probe `pdb2gmx -ter`'s
   own menu first, then explicitly choose the standard patch by name.
   See `docs/DESIGN_DECISIONS.md` DD-123.

VAL-007 status: **VALIDATED, 2026-07-31.** Two real bugs found+fixed
(DD-117, DD-119/DD-123). The full, real, corpus-standard 1.0 ns
production MD run (`dock2md md run md_charmm_gui.yaml --nt 8`)
completed end to end — see `run_output/analysis/report.md` for the
full trajectory analysis. Real results: protein backbone RMSD
stabilized (mean 0.092 nm), ligand stayed in the cavity (COM
displacement mean 0.070 nm), and interaction-occupancy analysis
reproduced the known hydrophobic-cavity lining (Phe153/Ala99/Leu121/
Leu118/Leu84/Phe114/Val87) plus H-bonds at Ile27 (100%)/Asp70 (99%)/
Gln102 (98%) — the same system already validated in VAL-002, now
reproduced via a completely different acquisition path (a fresh,
official CHARMM-GUI export) and force field (CHARMM36/CGenFF instead
of GAFF2). See `docs/VALIDATION_CORPUS.md` VAL-007 §4 for the full
writeup.

**DD-122 follow-up:** reviewing DD-117's directory auto-detection found
it had no explicit override (unlike every other ligand-resname
auto-detection entry point in the codebase). Added `charmm_gui.
ligand_resname` as a YAML override for the CHARMM-GUI ligand-directory
lookup, and separately closed the same gap for Quick MD CLI's
`--complex`/`--ligand` input mode (new `--ligand-resname` flag) --
neither VAL-007-specific, but found while working this role. See
`docs/DESIGN_DECISIONS.md` DD-122.
