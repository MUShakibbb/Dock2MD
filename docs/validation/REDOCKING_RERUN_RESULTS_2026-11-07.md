# Redocking re-measurement: results, 2026-11-07

Protocol: `docs/validation/REDOCKING_RERUN_PROTOCOL_2026-11-07.md`, committed at `7bd42381` before the first docking output and amended twice after refusals (`dde77eb3`, `ad23cebe`; both amendments are part of the record). Tree: Dock2MD `origin/main` `225c1409`, `dock2md` 0.5.0 invoked as `python -m dock2md validate-docking`. Engine AutoDock Vina 1.2.5 (`/usr/bin/vina`; the `dock2md` conda env's own `vina` is a broken symlink, a machine defect), exhaustiveness 8, 9 modes, seeds 101, 202, 303, 404, 505, `--cpu 8`. Heavy outputs: `/mnt/d/Research_works/Dock2MD/Claude/redocking_rerun_2026-11-07/` (`runs.jsonl`, `runs_armA.jsonl`, per-run `validation_report.json`).

**Status: results table complete; the study was stopped by its agent at a cost limit and finished by the orchestrator** (summary table, independent RMSD check, negative-control summary). Not a pre-specified success-rate estimate: N is 8 distinct protein-ligand pairs.

Arm A is the tool's default: the crystal ligand's own conformer docked into a box built from its coordinates. Arm B rebuilds the ligand from the CCD SMILES with torsions randomised and displaced. Verdict per system: majority of the 5 seeds with top-scored, symmetry-corrected, heavy-atom RMSD below 2.0 A.

| System | Arm A top-1 median (range) | A seeds passing | Arm B top-1 median (range) | B seeds passing |
|---|---|---|---|---|
| VAL-002 (3HTB, JZ4) | 0.35 (0.33-0.35) | 5/5 | 0.50 (0.41-0.63) | 5/5 |
| VAL-003 | 0.35 (0.34-0.42) | 5/5 | 1.79 (0.72-2.20) | 4/5 |
| VAL-004 | 1.85 (1.84-1.88) | 5/5 | 9.08 (1.99-9.81) | 1/5 |
| VAL-005 | 0.95 (0.94-0.96) | 5/5 | 3.56 (2.75-6.10) | 0/5 |
| VAL-006 | 2.00 (1.92-3.81) | 2/5 | 3.92 (1.69-5.43) | 1/5 |
| VAL-010 | 0.34 (0.32-0.36) | 5/5 | 1.12 (0.88-9.01) | 3/5 |
| VAL-011 | 0.24 (0.22-0.28) | 5/5 | 0.88 (0.81-0.94) | 5/5 |
| VAL-013 | 5.94 (5.92-5.95); best-of-N 0.52 | 0/5 | 7.75 (6.41-8.19) | 0/5 |
| VAL-015 (PDB-REDO 3HTB, same complex as VAL-002) | 0.38 (0.38-0.39) | 5/5 | 0.42 (0.38-0.65) | 5/5 |
| VAL-012 (rapamycin) | refused, 5 of 5 runs | | refused, 5 of 5 runs | |

Distinct pairs with a verdict (VAL-015 duplicates VAL-002; VAL-012 refused): arm A 6 of 8, Wilson 95% about 0.41-0.93; arm B 4 of 8, about 0.22-0.78. Refusals are counted separately and are not failures. Read as a protocol-integrity result.

**Deviation from the protocol's denominator (added after review, 2026-11-08).** The protocol fixes the primary denominator as R1-R8 (R7 = VAL-012), excludes refused systems from numerator and denominator, and keeps VAL-011 (`status: candidate`) outside it as a declared stratum. VAL-012 refused, so the rule gives **7 pairs**: arm A **5 of 7** (VAL-002, 003, 004, 005, 010), Wilson 95% 0.36-0.92, Clopper-Pearson 0.29-0.96; arm B **3 of 7** (VAL-002, 003, 010), Wilson 0.16-0.75, Clopper-Pearson 0.10-0.82. The 6 of 8 and 4 of 8 above add VAL-011 (passes in both arms) to those 7; that is an extension made when the table was assembled, not a pre-specified count, and no decision recording it was found. Their Clopper-Pearson intervals are 0.35-0.97 and 0.16-0.84. The all-seeds sensitivity rule (5 of 5 seeds), from the table: arm A 5 of 7 (6 of 8 with VAL-011), arm B 1 of 7 (2 of 8). The 1.0 A band pre-specified in the protocol was not computed. Use the 7-pair figures as the protocol-conforming result.

**Independent RMSD check.** For all 90 successful runs (45 per arm) the top-scored pose from `docking_results.sdf` was compared with the crystal ligand using RDKit `rdMolAlign.CalcRMS` (no alignment, best over symmetry matches, heavy atoms). The largest difference from the reported spyrmsd value is 0.0000 A at 4 decimals; no run differs by more than 0.05 A.

**Negative control.** VAL-002 with the box displaced: top-1 RMSD 8.67, 8.65 and 8.64 A on seeds 101, 202 and 303, status `FAIL (poor)` each time. The harness can fail.

**Default `--complex` path.** 8 of 14 runs refused: four on alternate locations (VAL-002, 010, 012, 015; fixed since by PR #520, issue #518), VAL-004 because FOL was excluded as a BioLiP crystallisation artifact, VAL-013 because NAP and STR are ambiguous. The last two are by-design refusals with an actionable message.

*Correction (2026-11-09), added; the paragraph above is unchanged.* The raw records hold 10 default-path runs, of which 6 refused and 4 succeeded; "8 of 14" most likely adds four repeated runs from an aborted first driver. The causes listed above are the six. See the addendum to `EV-BENCH-290` in `docs/evidence/EVIDENCE_LEDGER_part4.md`.

**VAL-012 (rapamycin): the refusal is correct.** Both arms refuse at pose reconstruction: "65 heavy atoms and ... 65 ... so 0 reference atom(s) could not be placed", the all-atoms `partial` case now worded correctly by DN-046. Root cause, checked separately (Meeko 0.7.1 default, Vina 1.2.5, seed 101, the same receptor and box centre, run by hand and not through `validate-docking`): Meeko opens rapamycin's macrocycle and writes glue atoms (`G0`, paired `CG0` atoms). The two closure carbons are 1.51 A apart in the prepared ligand and 24.81 A apart in docked pose 1, so the docked molecule is a ring-opened rapamycin. The distance-based perception in the identity gate cannot find the missing bond, and refusing is the right outcome. Consequence for the paper: macrocycle docking with the default Meeko ring handling can return physically broken poses, and Dock2MD stops on them; it does not repair them. Only pose 1 of one manual run was measured.

**Chemistry control (protocol item).** For the nine systems that ran, the ligand extracted from the complex and docked has a full standard InChI identical to the wwPDB ideal SDF it is checked against (9 of 9; connectivity, stereochemistry and protonation layers all equal), so a chemistry error cannot be mistaken for a pose error.

**What it shows (descriptive).** (1) Rebuilding and displacing the ligand lowers the pass count from 6 to 4 of 8 and widens the seed spread, so the self-docking default is favourable (stated in `docs/USAGE.md`). (2) VAL-006 is seed-sensitive at the threshold. (3) VAL-013 is sampled (best-of-N 0.52) but not ranked first, consistent with the stripped NADP cofactor; that cause was not tested. (4) The stored pre-DD-214 VAL-004 FAIL (2.09 and 2.20 A, one unseeded run, index-paired) is a PASS here (1.85 A, 5 of 5 seeds), but the metric and seed policy differ, so it is not a before-and-after of the docking. (5) Symmetry correction lowered the RMSD by up to 0.63 A (VAL-010).

**Not done.** No larger-box arm, no external set (Astex or PoseBusters). N of 8 cannot separate arms or rank settings.

## Draft evidence-ledger entry (not appended; the number comes from the CLAUDE.md s4 scan)

> EV-BENCH-2xx: redocking re-measurement of `validate-docking` on the corpus, 2026-11-07, tree 225c1409, Vina 1.2.5, exhaustiveness 8, five seeds. Protocol committed before the first run (`7bd42381`), amended twice after refusals. Arm A (crystal-ligand conformer, default): 5 of 7 distinct protein-ligand pairs pass at top-1 symmetry-corrected RMSD below 2.0 A (majority of seeds; the protocol's denominator, VAL-012 refused and VAL-011 a candidate outside it); arm B (rebuilt, displaced ligand): 3 of 7. Counting VAL-011 as well, which the protocol did not pre-specify: 6 of 8 and 4 of 8. VAL-012 (rapamycin) refused in both arms; a manual dock shows Meeko's ring-opening left the macrocycle closure 24.8 A apart in pose 1 (1.5 A in the input), so the refusal is correct. Chemistry control: docked-ligand InChI equals the CCD ideal for all 9 systems that ran. Independent RDKit check agrees with the reported RMSD on all 90 runs. A displaced-box control fails on all three seeds. Descriptive; N of 7 (8 with VAL-011); not a success-rate estimate. Supersedes nothing: the five stored pre-DD-214 reports of EV-BENCH-284 stay as recorded.
