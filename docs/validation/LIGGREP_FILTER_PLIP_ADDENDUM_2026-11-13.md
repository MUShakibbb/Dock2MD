# Interaction-based pose filtering against LigGrep, PLIP-defined tests: protocol addendum, 2026-11-13

Pre-specified addendum to `LIGGREP_FILTER_PROTOCOL_2026-11-12.md` (EV-BENCH-302). Written and committed **before any output of this arm exists**. The owner asked on 2026-11-13 that the arm be made fully ready first, so that it is run once; a pre-run check on one system (`1VCJ_IBA`, outputs discarded) has already been done and is described in section 6.

## 1. Why this arm

EV-BENCH-302 defined its tests by a plain N/O distance in the crystal, which is LigGrep's own kind of test, so its figures favour LigGrep by construction. Of the 219 rows LigGrep passed and Dock2MD rejected, PLIP reported nothing at that residue in 164 and only other interaction types in 55. This arm defines the tests by **what PLIP reports in the crystal complex**, which is Dock2MD's own kind of test. It therefore favours Dock2MD by construction, in the opposite direction. Read together, the two arms bracket the question; neither gives an accuracy ranking, and no ranking is claimed.

## 2. Unchanged from the main protocol

Systems (the 32 of EV-BENCH-301), poses (the Vina poses of arm B, seed 101, those that exist), pose RMSD (symmetry-corrected, `spyrmsd`), the two LigGrep cutoffs (3.5 A primary, 4.1 A sensitivity), the LigGrep commit (4902aad4, scratch clone, throwaway Python 3.10 environment, both deleted afterwards), the near-native (at most 2 A) and wrong (above 4 A) classes, the Wilson intervals, no significance test, `python -m dock2md` with `PYTHONNOUSERSITE=1` and `PYTHONPATH=<worktree>/src`, package code unchanged.

## 3. What changes: the tests and the requirements

- **Tests (fixed now):** run `dock2md interactions --complex-dir` once per system on the crystal complex (the system's protein file plus its crystal ligand, as residue `LIG`, chain `L`, hydrogens kept). Every hydrogen-bond row PLIP reports there gives one test: the receptor residue and the receptor atom PLIP names (found by matching PLIP's reported protein-atom coordinates to the protein file, tolerance 0.05 A). A residue with several hydrogen bonds is one test with several partner atoms. Residues with an insertion code are dropped and counted (LigGrep cannot name them). A system with no PLIP hydrogen bond in the crystal contributes no test.
- **Dock2MD hydrogen-bond requirement (D):** one `screen --require-features CHAIN:RESNAME_NUM:hydrogen_bond` run per system with all its tests, as in the main protocol; a test passes for a pose if the feature is matched.
- **Dock2MD residue-only variant (Dres):** read from the interactions file of the same `screen` run: a test passes for a pose if PLIP reports **any** interaction type at that residue in that pose. This is the residue-presence rule behind `binding_requirements`, applied here to the `interactions.csv` the package wrote; it is a variant that asks how much of the difference between the tools is only the interaction type.
- **LigGrep (L):** one filter per partner atom PLIP named, `ligandSubstructSMARTS "[#7,#8]"`, `distance` d, `receptorAtom {chain, resid, atomname}`, run separately per atom and cutoff, joined by OR across a test's atoms. Only the PLIP-named atom is tested (not every N/O of the residue), so the LigGrep test is the closest distance-only reading of the same contact.

## 4. Outcomes (fixed now)

Computed by `validation/liggrep_comparison/analyse_liggrep_plip.py`, committed with this addendum:

1. Agreement tables, same-outcome percentage: D against L at 3.5 A (primary), D against L at 4.1 A (sensitivity), Dres against L at 3.5 A (variant).
2. Pass fractions in near-native and wrong poses for D, Dres, L (3.5 A) and L (4.1 A), with counts and Wilson 95 % intervals (descriptive; rows are not independent).
3. The rows where D and L (3.5 A) differ, each with the closest ligand N/O to the partner atom and what PLIP reports at the residue in that pose (types, hydrogen-bond distance and angle); and, for the rows LigGrep passes and Dock2MD rejects, the split into: PLIP reports nothing, only other types, or a hydrogen bond at another atom.
4. Counts of everything dropped or failed: insertion-code residues, PLIP contacts whose protein atom cannot be matched, rows with a missing tool result, per-system tool problems. A tool failure is reported as a failure, never dropped silently, and a refusal is not pooled with a crash.

## 5. Rules for the single run

- The run is made once, on the final tree (the commit that contains this file), over all 32 systems, with the committed scripts and no edits between start and finish. Resumable by system if interrupted; a resumed run is stated in the results.
- If the run exposes a defect in the **package**, it is root-caused and filed (CLAUDE.md rule 0.1) and reported; it is not worked around and the run is not repeated until the fix is merged and the repeat is recorded as a second run with the first kept. If it exposes a defect in the **driver or analysis**, the fix is committed, the whole arm is rerun from empty, and the first run is kept and reported as superseded with the reason.
- The results, the analysis text, the list of differing rows and the raw outputs go to `/mnt/d/Research_works/Dock2MD/Claude/liggrep_comparison_plip_2026-11-13/`.

## 6. The pre-run check, and the limits that are stated now

- One system (`1VCJ_IBA`) was run through the whole pipeline (crystal PLIP, `screen`, LigGrep at both cutoffs, analysis script) into a scratch directory. It found four tests, no tool problem, the feature names accepted by `screen`, and both analysis tables filled. Its outputs were discarded and are not data of this study. Nothing in the drivers was changed after it.
- The test is a crystal contact and a docked pose can bind elsewhere; a pose that loses a crystal hydrogen bond is not necessarily wrong. These are counts of agreement and pass fractions, not a measure of pose quality.
- Dock2MD's and LigGrep's tests are not the same contact definition by design (angle and roles against distance only); disagreement is reported, not corrected.
- Tests defined by PLIP favour Dock2MD by construction, as stated in section 1.

## 7. What it will and will not support

It can support "for hydrogen-bond requirements derived from PLIP's report on the crystal complex of 32 Astex systems, Dock2MD and LigGrep passed the same poses in N % of (test, pose) pairs; the residue-only variant changes this to M %; pass fractions in near-native and wrong poses were ...; the differences concentrate in ...", alongside EV-BENCH-302. It cannot support claims about other interaction types, other target classes, enrichment, speed, or that either tool is more accurate.

## 8. Amendment, 2026-11-13, after the first run (driver defect, rerun from empty)

The first full run (tree `2fb56aad`) completed on 32 of 32 systems but its LigGrep parser counted a **tool failure as a rejection**: LigGrep cannot read the poses of `1U4D_DBQ` (Vina writes the macrocycle closure atom types `CG0` and `G0`; every pose gives "Could not create RDKit molecule object" in LigGrep's output), and the driver recorded those rows as "LigGrep rejects". Found by tracing nine rows where LigGrep rejected a pose whose ligand N/O lay 2.8 to 3.3 A from the partner atom, all in that system. Section 4, point 4 requires a tool failure to be reported as a failure. The driver now marks poses LigGrep could not read as missing (excluded, counted, named in the system's note), and the whole arm is rerun from empty on the fixed tree. The first run's outputs are kept in `liggrep_comparison_plip_2026-11-13_run1_superseded/` and are not data of this study. The same defect affects `EV-BENCH-302` (45 rows of `1U4D_DBQ` counted as LigGrep rejections); that is corrected by a labelled re-analysis of its saved outputs, not by editing them.
