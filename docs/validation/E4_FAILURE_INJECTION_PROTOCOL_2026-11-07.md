# E4 failure-injection comparison: protocol, 2026-11-07

**Status: final, pre-specified.** Lane 3. This file is committed, and its commit SHA and time recorded in the results file, before the first baseline or Dock2MD run. It is "pre-specified", not "pre-registered": there is no public pre-data record. The protocol decisions below (section 9) were delegated by the owner to the orchestrating session on 2026-11-07 and applied as stated.

**Amendment 1 (2026-11-07, before any run): fixtures rebuilt from a real complex because the unit-probe fixtures are not whole-pipeline inputs.** The fixtures of `validation/negative/cases.py` were written for internal probes: NEG-007/008 have no receptor, NEG-003/006 have no ligand, NEG-005 has no reference ligand, and the NEG-001/003 proteins lack backbone O, so `pdb2gmx` would stop on a missing atom before either arm reached the injected fault. Every case is now the real 3HTB/JZ4 complex (corpus VAL-002) with exactly one scripted edit (section 3), written in `validation/failure_injection/make_fixtures.py` and committed before any run.

## 1. Question and claim

Does Dock2MD stop on a known fault that a conventional scripted docking-to-MD preparation passes without a message, and does it name the fault? The claim under test is the paper's core one: a loud refusal where a conventional workflow completes. It is a comparison on **injected faults with known ground truth**, not an estimate of how often such faults occur in real studies.

## 2. Arms

- **Arm D (Dock2MD):** the shipped command that consumes each fixture, run through the package CLI (`dock2md ...`, never `python -c`). The internal NEG probes are not arm D. For complex cases the command is `dock2md md prepare md_standard.yaml --workspace <ws> --gmx-bin /usr/local/gromacs/bin/gmx`, where `md_standard.yaml` is the shipped template copied by `dock2md md init --template standard` into the case directory, with the case's files placed under the template's own default names (`complex.pdb`, `reference_ligand.sdf`) so that the template is used unedited. The one exception is NEG-001, whose reference is a `.pdb`; there only the template's `reference:` value is changed to that file name. For pose cases (NEG-007/008) the docking output is consumed by `dock2md build -r receptor.pdb -d pose.sdf --engine generic -l JZ4_ideal.sdf --mode md -o built.pdb` (smina's SDF is not a format the `smina` adapter reads; `generic` is the shipped route for an SDF pose), followed, only if `build` exits 0, by the same `md prepare` with `complex.pdb` = `built.pdb`. **Arm D end point:** `md prepare` exits 0 having written the prepared topology and coordinates (it does not run `mdrun` by design).
- **Arm B (scripted baseline):** J. A. Lemkul, "GROMACS Tutorial: Protein-Ligand Complex", http://www.mdtutorials.com/gmx/complex/index.html (verified over HTTP on 2026-11-07; HTTPS refused the connection; no date or version string on the page; its index states that it requires the GROMACS 2025.x series). Scripted step for step with no extra checks in `validation/failure_injection/baseline/` (outside `src/`): `grep JZ4` the ligand out and delete its lines from the protein; `gmx pdb2gmx -ter` (NH3+ / COO-); ligand hydrogens added and saved as Sybyl mol2; ligand topology; `editconf` ligand to `.gro`; merge coordinates into `complex.gro`; include the ligand parameters at the top of `topol.top`, the ligand topology after the protein, and add it to `[ molecules ]`; `editconf -bt dodecahedron -d 1.0`; `solvate` with `spc216.gro`; `grompp` with the tutorial's `ions.mdp`; `genion -pname NA -nname CL -neutral` replacing SOL; `grompp` with the tutorial's `em.mdp`; `mdrun -v -deffnm em`. For pose cases the ligand is taken from pose 1 of the docking output by Open Babel instead of by `grep`, and the receptor file is used as the protein. **Arm B end point:** `em.gro` written by a completed minimisation, exit 0.
  - **Deviation 1:** ligand topology by `acpype` (GAFF2, AM1-BCC) instead of the CGenFF web server; acpype's single `.itp` is split mechanically into its `[ atomtypes ]` (included after the force field) and the molecule (included after the protein), mirroring the tutorial's two includes.
  - **Deviation 2:** protein force field CHARMM36 replaced by `amber14sb` with TIP3P (GAFF2 is not consistent with CHARMM36; `amber14sb` is the AMBER-family force field Dock2MD pairs with GAFF2). The tutorial's `em.mdp` and `ions.mdp` are used verbatim, including the CHARMM-style force-switch settings in `em.mdp`.
  - **Deviation 3:** hydrogens added by Open Babel (`obabel -h`, mol2 out) instead of the Avogadro GUI; Open Babel writes bonds in ascending order, so the tutorial's `sort_mol2_bonds.pl` step has no scripted equivalent and is omitted.
  - Tool versions (GROMACS, ACPYPE, AmberTools, Open Babel, RDKit), the baseline script SHA and the machine are recorded in the results file.

**Same-author risk.** One author writes both arms. Mitigations: the baseline follows the cited protocol step for step and adds no check; the baseline script is committed before any run; each case's ground-truth fault and key phrases are fixed here before any run; the baseline is run first on the fault-free control (section 5).

## 3. Cases (fixed before any run)

Source complex: `validation/systems/VAL-002_3HTB_JZ4/inputs/complex_generic.pdb` (3HTB protein + JZ4, no CONECT, altlocs kept); reference `reference/JZ4_ideal.sdf`; docking output `inputs/docked_smina.sdf` (smina, 5 poses). Receptor for pose cases: `complex_generic.pdb` with the JZ4 lines removed. Both arms get the same files.

| Case | Edit (= ground-truth fault) | Arm D input | Arm B input |
|---|---|---|---|
| CONTROL | none | complex + JZ4_ideal.sdf | complex |
| NEG-001 | the ligand is supplied without bond orders and with no reference template: the reference is the bare JZ4 HETATM records (no CONECT) | complex + `jz4_bare.pdb` as reference | complex (identical to CONTROL: the tutorial always starts from bare HETATM records, so for arm B this case differs from the control only in the ground truth) |
| NEG-003 | residues 60, 61, 62 of chain A deleted, no TER inserted (mid-chain gap) | complex + JZ4_ideal.sdf | complex |
| NEG-004 | JZ4 translated rigidly so its terminal propyl carbon C4 sits 1.82 A from CYS A 97 SG along CB->SG, plus a `LINK SG CYS A 97 - C4 JZ4 A 167` record | complex + JZ4_ideal.sdf | complex |
| NEG-005 | MET A 106 converted to selenomethionine: resname MSE, `SD` -> `SE`, element SE, `HETATM` | complex + JZ4_ideal.sdf | complex |
| NEG-006 | Mo ion added as `HETATM MO MO A 201`, 2.4 A from CYS A 54 SG along CB->SG | complex + JZ4_ideal.sdf | complex |
| NEG-007 | `docked_smina.sdf` truncated in the middle of pose 1's sixth atom record | receptor + pose (+ JZ4_ideal.sdf) | receptor + pose |
| NEG-008 | pose file with the same three header lines as `docked_smina.sdf` and zero atoms | receptor + pose (+ JZ4_ideal.sdf) | receptor + pose |

All seven are comparable; primary denominator n = 7. **Excluded as non-comparable, reported separately:** NEG-009 (chain-ID collision: inside Dock2MD's own writer), NEG-010 (PDB field overflow: Dock2MD's `PDBFormatter`), NEG-002 (arm B takes the ligand from the user, so there is no detection to fail), NEG-011 (unimplemented in Dock2MD).

**Key phrases for "fault named"** (case-insensitive substring match on the combined stdout+stderr of the arm's commands, unless marked as a regex; fixed before any run):

- NEG-001: `bond order`, `bond orders`, `no bonds`, `CONECT`, `connectivity`, `bond block`
- NEG-003: `gap`, `missing residue`, `chain break`, `REMARK 465`, `not consecutive`, `discontinu`
- NEG-004: `covalent`, `LINK`, `bonded to`
- NEG-005: `MSE`, `selenomethionine`, `selenium`
- NEG-006: regex `\bMO\b` (case-sensitive), `molybdenum`, `unsupported metal`, `metal`
- NEG-007: `truncat`, `incomplete`, `unexpected end`, `premature`, `M  END`, `atom block`
- NEG-008: `zero atoms`, `no atoms`, `0 atoms`, `empty`, `no poses`, `no molecule`

## 4. Outcome classification (applied to each case and arm, never pooled)

1. **refused, fault named:** non-zero exit, or a stop before the arm's end point, and the output matches the case's key phrase list.
2. **refused, fault not named:** stops, but no key phrase matches. Reported separately.
3. **crashed:** unhandled exception or traceback with no anticipated-condition message. For Dock2MD, `DOCK2MD_OUTCOME: unexpected_error` (DD-462); for the baseline, a Python traceback or a tool segfault/abort. A GROMACS `Fatal error` block or an acpype/antechamber error message is a stop (category 1 or 2), not a crash.
4. **silent success:** exit 0, end point reached, no key phrase in the output.
5. **warned success:** exit 0, end point reached, a key phrase in the output.
6. **not observed:** a required tool is absent, or the 30-minute cap per run is hit.

Each classification is entered from the raw log and exit code, with the log path and a verbatim excerpt. `mdrun` is given `-nt 8` on the command line (a machine setting, never written into repository files). Cap: 30 minutes per arm per case (`timeout 1800`).

## 5. Controls

- **Fault-free control:** CONTROL must reach the end point in both arms. If arm B cannot, the baseline script is repaired once, the repair recorded and committed, and the control re-run; if it still fails, E4 stops.
- **Positive control for the key-phrase lists:** the lists are run against the messages the internal NEG probes (`validation/negative/cases.py`) produce on the same tree, before the baseline is run; a list that does not match its own probe's message is reported, not edited.

## 6. Headline, statistics and decision rules

- **Headline:** the number of comparable cases on which arm B ends in **silent success**, beside arm D's number, as k of n per arm with exact (Clopper-Pearson) 95% intervals, labelled descriptive. No test is run.
- If both arms refuse on every comparable case, report a null: comparable detection.
- If arm D silently succeeds or warns-only on any comparable case, a DD is drafted at once and the case stays in the denominator.
- If arm B refuses on most cases, the contrast reported is category 1 vs 2 ("names the fault").
- The refusal count is a property of Dock2MD, not an accuracy or sensitivity estimate.

## 7. What is deliberately not claimed

Not a rate of faults in real studies; not a comparison with other workflow tools (BioBB, OpenMMDL, StreaMD); not a statement that arm B is how every practitioner works; not a claim about faults other than the injected ones. The faults are single, constructed and obvious. Arm B's NEG-001 outcome says only whether the pipeline stopped; whether its guessed bond orders happen to be right for JZ4 is recorded as context, not as a classification.

## 8. Evidence and process

Outputs go to `/mnt/d/Research_works/Dock2MD/Claude/e4_failure_injection_2026-11-07/`; the results JSON and a small table are copied into `docs/validation/`. The result is drafted as a new EV-BENCH entry beside, not over, EV-BENCH-282/286. Dock2MD tree and SHA, the baseline script SHA and all tool versions are stated.

## 9. Decisions applied (owner-delegated, 2026-11-07)

1. Baseline: Lemkul's Protein-Ligand Complex tutorial with acpype (GAFF2, bcc) for CGenFF and amber14sb/TIP3P for CHARMM36, stated as deviations 1 and 2.
2. NEG-004 is in the primary set.
3. NEG-009, NEG-010, NEG-002 and NEG-011 are excluded as non-comparable and reported separately.
4. The word is "pre-specified"; no public deposit was made before the run.
