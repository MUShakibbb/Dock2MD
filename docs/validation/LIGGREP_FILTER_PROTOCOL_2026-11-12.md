# Interaction-based pose filtering against LigGrep: protocol, 2026-11-12

Pre-specified protocol, written and committed **before any output of this study exists**. The owner approved this comparison on 2026-11-12 as the one tool-versus-tool measurement for the interaction-filtering feature.

## 1. Question

Dock2MD lets a user require named interactions of a docked pose (`screen --require-features CHAIN:RESNAME_NUM:hydrogen_bond`), judged per pose from PLIP's interaction analysis. LigGrep (Durrant lab, J Cheminformatics 2020) filters docked poses by user-written distance tests between a ligand substructure and a receptor atom or a 3D point. For the same docked poses and a requirement derived from the same crystal contact:

1. **Agreement:** do the two tools pass and reject the same poses?
2. **Behaviour against the crystal:** what fraction of near-native poses (RMSD at most 2 A from the crystal pose) and of clearly wrong poses (RMSD above 4 A) does each tool pass?

Not asked: which tool is better in general; any claim about interaction types other than hydrogen bonds; screening performance (enrichment); tools other than these two.

**A difference in kind is stated before the data.** LigGrep has no typed interaction filters (verified from its README and paper, 2026-11-12): a hydrogen bond is written as a proximity test (ligand N or O within a cutoff of a named receptor atom), with no angle test and no donor/acceptor role. Dock2MD asks PLIP for a hydrogen bond with a residue (distance and angle criteria, donor and acceptor roles). Disagreement is therefore expected where geometry is borderline, and it is reported, not corrected.

## 2. Data

- **Systems:** the 32 Astex Diverse systems of `DOCKED_POSE_HANDOVER_PROTOCOL_2026-11-12.md`; **poses:** the Vina poses of condition P1 (ligand prepared by Meeko; `out.pdbqt` of arm B of `EV-BENCH-300`, seed 101), 250 poses that exist. The receptor of each system is its `<ID>_protein.pdb`; the reference ligand is `<ID>_ligand.sdf` (crystal pose and chemistry).
- **Pose RMSD:** heavy-atom, symmetry-corrected (`spyrmsd`) against the crystal ligand, for every pose.

## 3. Tests (derived from the crystal, fixed now)

A **test** is a receptor residue that, in the crystal complex, has a nitrogen or oxygen atom within **3.5 A** of a ligand nitrogen or oxygen atom (heavy atoms, simple distance, no angle). The rule is deliberately tool-neutral: it uses neither PLIP nor LigGrep. For each test the partner receptor atoms of that residue are recorded (chain, residue number, atom name). Every test of every system is run; none is chosen after seeing results. A system with no such residue contributes no test.

## 4. The two arms

- **Dock2MD (D):** one `python -m dock2md screen` run per system with the poses and the crystal ligand as reference chemistry (`-r <protein>`, `-d <docking dir with the pose file>`, `--ligand-dir <dir with the crystal SDF>`, `--reference-id <ID> --reference-pose 1`, `--engine vina`, all of the system's tests listed in `--require-features CHAIN:RESNAME_NUM:hydrogen_bond`), reading per pose which required features were matched (`retention_detail.csv`). A test passes for a pose if its feature is matched.
- **LigGrep (L):** one filter per partner atom of the test: `ligandSubstructSMARTS "[#7,#8]"`, `distance` d, `receptorAtom {chain, resid, atomname}`; the poses are split into one PDBQT file each; mode NONE (the SMARTS is an element query, so bond orders are not used). A test passes for a pose if **any** of its partner atoms passes (LigGrep combines filters by AND only, so the atoms are run separately and joined by OR in the analysis). Primary cutoff d = **3.5 A** (the cutoff that defined the test); secondary d = **4.1 A** (PLIP's hydrogen-bond donor-acceptor limit), reported as a sensitivity analysis. Source: LigGrep at the commit recorded by the driver, cloned into a scratch directory, run with the existing environment's Python (RDKit, NumPy, SciPy), and deleted afterwards; nothing is installed.

## 5. Outcomes (fixed now)

Per (test, pose): D pass/fail, L pass/fail at each cutoff, and the pose's RMSD class (near-native at most 2 A; wrong above 4 A; the rest intermediate and excluded from the sensitivity measures).

1. **Agreement:** the 2 x 2 table of D against L (3.5 A), the percentage of (test, pose) rows with the same outcome, and the rows that differ listed by system, residue and pose, each traced (distance of the closest ligand N or O, PLIP's reported hydrogen-bond distance and angle where available).
2. **Behaviour:** for each tool, the pass fraction in near-native poses and in wrong poses (counts and fractions, with Wilson 95 % intervals, descriptive; rows are not independent, since poses of one system share receptors and tests).
3. **Failures:** any run of either tool that errors or cannot parse an input, counted per system, never dropped silently; a tool failure is reported as such.

No test of significance and no ranking of the tools.

## 6. Rules

- Package code is not changed by this study; a package defect found is root-caused and filed (CLAUDE.md rule 0.1). A LigGrep problem is reported, not patched in LigGrep.
- Invocation: `python -m dock2md`; `PYTHONNOUSERSITE=1`, `PYTHONPATH=<worktree>/src`; the driver checks the import path. Threads at most 6.
- Heavy outputs: `/mnt/d/Research_works/Dock2MD/Claude/liggrep_comparison_2026-11-12/`.
- A driver error found by the smoke test (system `1VCJ_IBA`, outputs discarded) is fixed and the whole study then run once; deviations are recorded.

## 7. What it will and will not support

It can support "for hydrogen-bond requirements derived from the crystal contacts of 32 Astex systems, Dock2MD and LigGrep passed the same poses in N % of (test, pose) pairs; Dock2MD passed a of b near-native and c of d wrong poses, LigGrep (3.5 A / 4.1 A) passed ...; the differences concentrate in ...". It cannot support claims about other interaction types, other target classes, enrichment, speed, or that either tool is more accurate in general.
