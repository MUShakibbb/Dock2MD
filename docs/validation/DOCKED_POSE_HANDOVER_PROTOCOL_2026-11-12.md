# Docked-pose hand-over: protocol, 2026-11-12

Pre-specified protocol, written and committed **before any output of this study exists**. It addresses the limit recorded in the manuscript's registers that the headline chemistry-fidelity studies start from crystal coordinates while the claim concerns docking-derived coordinates (T7 / "P-dock arm" in the earlier rerun plans). It reuses the poses of the 2026-11-12 external redocking study (`REDOCKING_EXTERNAL_PROTOCOL_2026-11-12.md`, `EV-BENCH-300`).

## 1. Question

For Vina poses of the Astex Diverse Set, how often does each route that turns a docked pose into a ligand molecule return the declared ligand: same atoms, bonds, charges and hydrogens, and the same stereochemistry in the pose's own coordinates? Routes:

- **R1, Dock2MD:** `build` (pose plus receptor plus reference ligand), then `reconstruct-ligand` on the built complex, both through the shipped command line.
- **R2, Meeko export:** `mk_export.py` on the docking PDBQT (the route the Vina manual recommends).
- **R3, Open Babel:** `obabel` conversion of the docking PDBQT to SDF (bond orders perceived from geometry).

Under two ligand-preparation conditions for the docking run: **P1** a ligand prepared by Meeko (its PDBQT carries a SMILES and an index map); **P2** a ligand prepared by Open Babel (`obabel -isdf -opdbqt`, no such record), the common situation for PDBQT files made by other tools.

Not asked: docking accuracy (done in `EV-BENCH-300`); which route is better in general; any rate for ligands unlike the Astex set.

## 2. What is expected, stated before the data

R1 takes its chemistry from the reference, so it should reproduce it whenever it builds; what R1 can fail on is a refusal (the hydrogen guard or the stereochemical gate) or an error, and those are counted. R2 is documented to restore bond orders only for Meeko-prepared PDBQT, so it should be correct under P1 and unable to restore them under P2. R3 perceives bond orders from geometry and may be wrong under both. A result in which R2 equals R1 under P1 is a likely and reportable outcome: it means the Meeko route is as good as Dock2MD on Meeko-prepared poses, and that Dock2MD's value is the reference, the refusal and the provenance, and PDBQT from other tools. **No outcome is dropped.**

## 3. Data and conditions

- **Systems:** the 32 Astex systems for which the standalone arm B of `EV-BENCH-300` completed at seed 101 (list read from `runs/B/seed101/*/result.json`); their prepared receptors (`rec.pdbqt`) and boxes from that study are reused. No system is added or removed.
- **P1 poses:** the `out.pdbqt` of arm B, seed 101 (9 poses per system), unchanged.
- **P2 poses:** new Vina runs with the same receptor, box, exhaustiveness 8, 9 modes, seed 101, `--cpu 6`, from a ligand PDBQT made by `obabel start_conf.sdf -O lig_ob.pdbqt` (Open Babel 3.1.0). A system for which this preparation or run fails is recorded and counted, not replaced.
- **Reference chemistry:** the crystal ligand SDF of each complex (`<ID>_ligand.sdf`) supplies R1's reference and is the target of every comparison.
- **Poses:** all 9 per system and condition (at most 576).

## 4. Outcome definition (fixed now)

For each pose, route and condition, the route's output ligand is converted to a standard InChI after removing hydrogens (RDKit `MolToInchi`, stereo perceived from the pose's own 3D coordinates) and compared layer by layer with the standard InChI of the reference ligand (formula, connectivity `c`, hydrogens `h`, charge `q`/`p`, double-bond stereo `b`, tetrahedral stereo `t`/`m`/`s`).

- **identical:** all layers equal.
- **differs:** at least one layer differs; the differing layers are recorded (for example `h`, `q`, `b`, `t`).
- **refused:** the route returned a typed error (R1: a Dock2MD typed error; R2 and R3: a non-zero exit with a message that names the cause). Counted apart from crashes.
- **failed:** a crash, an unreadable output, a missing pose, or a timeout of 300 s.

Counts per condition and route are the endpoint, with the per-pose and per-system tables. No statistical test, no rate beyond counts of poses.

## 5. Rules

- Package code is not changed by this study; a package defect found is root-caused and filed (CLAUDE.md rule 0.1), not worked around.
- Invocation: `python -m dock2md` only; `PYTHONNOUSERSITE=1`, `PYTHONPATH=<worktree>/src`; the driver checks the import path. Tools: Vina 1.2.5 (`/usr/bin/vina` first on `PATH`), Meeko 0.7.1, Open Babel 3.1.0, RDKit 2026.03.6. Threads at most 6.
- Heavy outputs: `/mnt/d/Research_works/Dock2MD/Claude/docked_pose_handover_2026-11-12/`.
- Deviations (a driver fix after a smoke test on `1VCJ_IBA`, whose outputs are discarded and re-run) are recorded in the results with their commit.

## 6. What it will and will not support

It can support statements of the form "on N Vina poses of 32 Astex complexes prepared by Meeko / by Open Babel, route X returned the declared ligand in k, differed in m (layers listed), was refused in r". It cannot support claims about ligands outside the Astex set, other engines, or stereochemical errors introduced by an engine (Vina preserves the input chirality, so inverted poses are not expected here; the stereo gate is exercised by the 12 registry cases of `EV-BENCH-291`, not by this study).
